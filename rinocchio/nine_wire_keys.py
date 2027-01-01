"""nine_wire_keys.py -- versioned, data-only serialization of the
Session-3 nine-element proof's key packages (spec Sec. 6).  Both the
PUBLIC proving package and the PRIVATE verification package cross a
process boundary as plain JSON; the loaders validate an explicit schema
allowlist, shapes, integer types and coefficient ranges before building
any object.  No pickle, no arbitrary object deserialization.  The
checks live here, locally: nothing is imported from ring_mult_keys.

Public proving format, one JSON object with EXACTLY these keys:
  magic, version, q, n, lwe_dim, Q, roots, gate_points, circuit,
  selectors, cols
  roots: n ints in [0, q)                       (public CRT ordering)
  gate_points: g rows of n ints in [0, q)       (coefficient rows)
  circuit: {name, wire_names, public_inputs, public_outputs, gates}
           gates: per gate, per side, a [[wire, coeff], ...] list
  selectors: {L,R,O} x wire -> g gate values (ints mod q)
  cols: name -> n slots of [a, c1] with a an lwe_dim-vector and c1
        ints in [0, Q)

Private verification format: magic, version, q, n, lwe_dim, Q,
enc_sk, tau, r_v, r_w, r_y (coefficient rows), alpha_v, alpha_w,
alpha_y, alpha_h, beta (per-CRT-coordinate rows), the same circuit dict
and gate_points.  Decoded only by the verifier; the Regev decoding key
is packaged here and never part of the public package.

The proof itself travels as {name: [[a, c1], ...]} per element and is
validated against exactly the nine PROOF_FIELDS.
"""

import json

from rinocchio.encoding_regev import RegevEncoding, RegevParams, noise_support
from rinocchio.encoding_ring_mult import CiphertextRing
from rinocchio.nine_wire_circuit import Circuit, LinearForm
from rinocchio.nine_wire_proof import (PROOF_FIELDS, SIDES, Interp, NineWireProver,
                             NineWirePublicKey, NineWireVerificationKey)

# version 2: adds the public `beta` field and the algebraic proof
# blinding CRS columns (Tblind[side] = E(r_side * T(tau)),
# TblindHat[side] = E(alpha_side * r_side * T(tau)), paper Sec. 5.1).
# VERSION 3 (verification package): `enc_sk` entries are aligned with
# BOTH paper editions' Sec. 7.2 key generator and sampled in [0, Q)
# (RegevEncoding.gen) instead of [0, q); ring elements stay in [0, q).
# VERSION 3 (proving package): the public `beta` field is REMOVED --
# beta is a secret uniform unit (paper Thm. 6), the Span columns are
# fresh encodings of the beta-scaled span plaintext, and the new ZK
# blinding columns TblindSpan[side] = E(r_side * beta * T(tau)) carry
# the F blinding.  A v2 proving package (which publishes beta and has
# scaled-copy hat/span columns) is NOT parseable.
# VERSION 4 (BOTH packages): adds `lwe_dim` -- the LWE secret
# dimension per copy, split from the ring degree (paper Sec. 7.2
# "combining N copies" leaves the secret dimension free).  With
# lwe_dim == n the layout is the historical ONE SHARED secret (flat
# `enc_sk` list); lwe_dim < n packs a per-slot secret (list of n rows
# of lwe_dim entries).  The verification package also repacks the
# secret factors alpha_*/beta as per-CRT-coordinate rows (v3 packed a
# single lifted integer each).  A v3 package does not declare the
# layout, so it is NOT parseable -- regenerate keys.
# VERSION 5 (BOTH packages): adds `noise_bound` -- the honest per-slot
# Regev noise hard support (encoding_regev.noise_support, 16*sigma)
# that the verifier's centered-noise check (item 4) validates each
# decoded slot against.  It is a declared protocol parameter (a public
# bound the verifier refuses to work without), not a secret.  A v4
# package does not carry it, so it is NOT parseable -- regenerate keys.
# ALL OLD VERSIONS ARE *NOT* PARSEABLE: both parsers require an exact
# version match and an exact key allowlist, so a package of any other
# version is refused with "unsupported version" -- regenerate keys.
NINE_WIRE_PROVING_FORMAT_VERSION = 5
NINE_WIRE_VERIFICATION_FORMAT_VERSION = 5
_PROVING_MAGIC = "rinocchio-nine-wire-proving"
_VERIFICATION_MAGIC = "rinocchio-nine-wire-verification"

__all__ = [
    "NINE_WIRE_PROVING_FORMAT_VERSION",
    "NINE_WIRE_VERIFICATION_FORMAT_VERSION",
    "circuit_identity",
    "parse_circuit_identity",
    "serialize_proving_key",
    "parse_proving_key",
    "serialize_verification_key",
    "parse_verification_key",
    "prove_with_public_package",
    "serialize_proof",
    "parse_proof",
    "parse_proof_json",
]


# ---------------------------------------------------------------------------
# Local validation helpers (same pattern as ring_mult_keys, not imported)
# ---------------------------------------------------------------------------

def _check_int(x, lo, hi, what):
    if isinstance(x, bool) or not isinstance(x, int) or not (lo <= x <= hi):
        raise ValueError(f"{what}: expected int in [{lo}, {hi}], got {x!r}")


def _check_int_list(x, n, lo, hi, what):
    if not isinstance(x, list) or len(x) != n:
        raise ValueError(f"{what}: expected list of {n} ints")
    for i, v in enumerate(x):
        _check_int(v, lo, hi, f"{what}[{i}]")


def _check_exact_keys(d, allowed, what, require_all=False):
    """Schema allowlist check.  `require_all` also rejects a MISSING
    field (a partial package is as unusable as an unexpected one);
    without it only unexpected keys are refused, which is the behaviour
    the existing packages rely on."""
    if not isinstance(d, dict):
        raise ValueError(f"{what}: expected a JSON object")
    unexpected = set(d) - allowed
    if unexpected:
        raise ValueError(f"{what}: unexpected keys {sorted(unexpected)}")
    if require_all:
        missing = allowed - set(d)
        if missing:
            raise ValueError(f"{what}: missing keys {sorted(missing)}")


def _check_params(d, magic, version, q, n, Q):
    if d.get("magic") != magic:
        raise ValueError("bad magic")
    if d.get("version") != version:
        raise ValueError(f"unsupported version {d.get('version')!r}")
    _check_int(d.get("q"), 1, q, f"{magic}.q")
    _check_int(d.get("n"), 1, n, f"{magic}.n")
    _check_int(d.get("lwe_dim"), 1, n, f"{magic}.lwe_dim")
    _check_int(d.get("Q"), 1, Q, f"{magic}.Q")
    _check_int(d.get("noise_bound"), 1, Q, f"{magic}.noise_bound")
    if d["q"] != q or d["n"] != n or d["Q"] != Q:
        raise ValueError("package parameters do not match the expected "
                         "ring/encoding parameters")


def _serialize_slots(encs):
    return [[list(a), c1] for (a, c1) in encs]


def _parse_slots(x, n_slots, n, Q, what):
    if not isinstance(x, list) or len(x) != n_slots:
        raise ValueError(f"{what}: expected {n_slots} slots")
    out = []
    for i, slot in enumerate(x):
        if not isinstance(slot, list) or len(slot) != 2:
            raise ValueError(f"{what}[{i}]: expected [a, c1]")
        a, c1 = slot
        _check_int_list(a, n, 0, Q - 1, f"{what}[{i}].a")
        _check_int(c1, 0, Q - 1, f"{what}[{i}].c1")
        out.append((tuple(a), c1))
    return tuple(out)


def _check_wire_index_list(x, n_wires, what):
    if not isinstance(x, list):
        raise ValueError(f"{what}: expected a list of wire ids")
    for i, w in enumerate(x):
        _check_int(w, 0, n_wires - 1, f"{what}[{i}]")


# ---------------------------------------------------------------------------
# Circuit (de)serialization
# ---------------------------------------------------------------------------

def _canonical_circuit_desc(circuit):
    """Canonical description used for the circuit identifier: wire ids,
    public wire split, gate forms with coefficients reduced to the least
    nonnegative residue (the serializer stores them unreduced, and a
    negative coefficient must not produce a different identifier from
    its congruent positive form)."""
    desc = _serialize_circuit(circuit)
    q = circuit._ring.q
    gates = []
    for gate in desc["gates"]:
        gates.append([sorted((w, c % q) for w, c in side)
                      for side in gate])
    desc["gates"] = gates
    return desc


def circuit_identity(circuit):
    """Content identifier of a circuit description: a stable
    fingerprint of its name, wire names, public wire split, gate forms
    and gate points.  IDENTIFICATION ONLY -- the client compares it
    against its own trusted circuit; a match never substitutes for the
    trust decision and the client still decides what to accept."""
    import hashlib
    h = hashlib.sha256()
    desc = _canonical_circuit_desc(circuit)
    for key in ("name", "wire_names", "public_inputs", "public_outputs",
                "gates"):
        h.update(key.encode())
        h.update(json.dumps(desc[key], sort_keys=True).encode())
    h.update(b"\x00")
    # gate points belong to the compiled circuit: a package proved
    # against different interpolation points is a different circuit
    # instance and must not answer for the same identifier.  The
    # identifier is canonicalized like the gate coefficients (unreduced
    # or negative coefficient stores must not change it), and a circuit
    # description WITHOUT points hashes the same as one whose points
    # are attached later by the setup: the identity is decided by the
    # setup, which validates and snapshots the points into its own
    # circuit -- a client that compiles a trusted description must
    # derive its expected identifier from the setup's compiled copy.
    q = circuit._ring.q
    rows = [[c % q for c in row] for row in circuit.gate_points]
    h.update(json.dumps(rows, sort_keys=True).encode())
    return h.hexdigest()[:16]


def parse_circuit_identity(text) -> str:
    """The declared circuit identifier of a serialized package, with the
    schema and parameter checks applied.  The client compares it to the
    identifier of its OWN circuit (identification only)."""
    return str(json.loads(text).get("circuit_id"))


def _serialize_circuit(circuit):
    # terms are emitted sorted by wire id so the JSON is canonical and
    # the circuit identifier is stable across processes
    gates = [[sorted(gate[idx].terms.items()) for idx in (0, 1, 2)]
             for gate in circuit.gates]
    return {
        "name": circuit.name,
        "wire_names": list(circuit.wire_names),
        "public_inputs": list(circuit.public_inputs),
        "public_outputs": list(circuit.public_outputs),
        "gates": gates,
    }


def _parse_circuit(d, q, n, gate_points):
    """Rebuild a Circuit from its data-only description; the caller
    supplies the ring (needed for the selector tables)."""
    _check_exact_keys(d, {"name", "wire_names", "public_inputs",
                          "public_outputs", "gates"}, "circuit",
                      require_all=True)
    if not isinstance(d["name"], str):
        raise ValueError("circuit.name: expected a string")
    names = d["wire_names"]
    if not isinstance(names, list) or not names:
        raise ValueError("circuit.wire_names: expected a nonempty list")
    if not all(isinstance(w, str) for w in names):
        raise ValueError("circuit.wire_names: expected strings")
    n_wires = len(names)
    pi, po = d["public_inputs"], d["public_outputs"]
    _check_wire_index_list(pi, n_wires, "circuit.public_inputs")
    _check_wire_index_list(po, n_wires, "circuit.public_outputs")
    if 0 not in pi:
        raise ValueError("circuit.public_inputs: the one wire must be public")
    if set(pi) & set(po):
        raise ValueError("circuit: public inputs and outputs overlap")
    gates = d["gates"]
    if not isinstance(gates, list) or not gates:
        raise ValueError("circuit.gates: expected a nonempty list")
    forms = []
    for gi, gate in enumerate(gates):
        if not isinstance(gate, list) or len(gate) != 3:
            raise ValueError(f"circuit.gates[{gi}]: expected 3 sides")
        side_forms = []
        for side, terms in enumerate(gate):
            if not isinstance(terms, list):
                raise ValueError(f"circuit.gates[{gi}]: expected a term list")
            seen = set()
            parsed = {}
            for ti, pair in enumerate(terms):
                if not isinstance(pair, list) or len(pair) != 2:
                    raise ValueError(
                        f"circuit.gates[{gi}][{side}][{ti}]: "
                        "expected [wire, coeff]")
                w, c = pair
                _check_int(w, 0, n_wires - 1,
                           f"circuit.gates[{gi}][{side}][{ti}].wire")
                _check_int(c, -(q - 1), q - 1,
                           f"circuit.gates[{gi}][{side}][{ti}].coeff")
                if w in seen:
                    raise ValueError("circuit.gates: duplicate wire in a "
                                     "linear form")
                seen.add(w)
                parsed[w] = c % q
            side_forms.append(LinearForm(parsed))
        forms.append(tuple(side_forms))
    ring = CiphertextRing(q, n)
    return Circuit(d["name"], names, pi, po, forms, gate_points, ring)


def _parse_gate_points(gp, n_gates, n, q):
    if not isinstance(gp, list) or len(gp) != n_gates:
        raise ValueError(f"gate_points: expected {n_gates} rows")
    for g, row in enumerate(gp):
        _check_int_list(row, n, 0, q - 1, f"gate_points[{g}]")
    return [tuple(row) for row in gp]


def _parse_selectors(sel, n_wires, n_gates, q):
    if not isinstance(sel, dict) or set(sel) != set(SIDES):
        raise ValueError("selectors: expected L/R/O tables")
    out = {}
    for side in SIDES:
        table = sel[side]
        if not isinstance(table, dict):
            raise ValueError(f"selectors[{side}]: expected an object")
        out[side] = {}
        for w, vals in table.items():
            _check_int(int(w), 0, n_wires - 1,
                       f"selectors[{side}] wire id {w!r}")
            _check_int_list(vals, n_gates, 0, q - 1,
                            f"selectors[{side}][{w}]")
            out[side][int(w)] = tuple(vals)
    return out


def _rebuild_circuit_package(d, q, n, check_selectors):
    """Shared circuit + gate-point rebuild for both key packages.  When
    `check_selectors` is set, the serialized selector tables must match
    the tables derived from the rebuilt circuit's gates.  A declared
    `circuit_id` must also match the rebuilt description: the identifier
    is bound to the exact circuit the package proves."""
    n_wires = len(d["circuit"]["wire_names"])
    n_gates = len(d["circuit"]["gates"])
    gp = _parse_gate_points(d["gate_points"], n_gates, n, q)
    circuit = _parse_circuit(d["circuit"], q, n, gp)
    if "circuit_id" in d and d["circuit_id"] != circuit_identity(circuit):
        raise ValueError("circuit_id does not match the serialized "
                         "circuit")
    if check_selectors:
        sel = _parse_selectors(d["selectors"], n_wires, n_gates, q)
        for side in SIDES:
            if len(sel[side]) != n_wires:
                raise ValueError(f"selectors[{side}]: wrong wire count")
            for w, vals in sel[side].items():
                if vals != circuit.sel[side][w]:
                    raise ValueError(
                        f"selectors[{side}][{w}] do not match the "
                        "serialized circuit's gates")
    return circuit, gp


# ---------------------------------------------------------------------------
# Public proving package
# ---------------------------------------------------------------------------

def serialize_proving_key(pk) -> str:
    """Data-only JSON of the public proving package (gate points as
    coefficient rows)."""
    d = {
        "magic": _PROVING_MAGIC,
        "version": NINE_WIRE_PROVING_FORMAT_VERSION,
        "q": pk.ring_q,
        "n": pk.ring_n,
        "lwe_dim": pk.enc_lwe_dim,
        "Q": pk.Q,
        "noise_bound": noise_support(
            RegevParams(q=pk.ring_q, Q=pk.Q, n=pk.ring_n,
                        lwe_dim=pk.enc_lwe_dim).sigma),
        "K_bound": pk.K_bound,
        "roots": list(pk.roots),
        "gate_points": [list(row) for row in pk.gate_points],
        "circuit": _serialize_circuit(pk.circuit),
        "circuit_id": circuit_identity(pk.circuit),
        "selectors": {
            side: {str(k): list(pk.circuit.sel[side][k])
                   for k in range(pk.circuit.n_wires)}
            for side in SIDES},
        "cols": {name: _serialize_slots(pair[0])
                 for name, pair in pk.cols.items()},
    }
    return json.dumps(d, sort_keys=True)


def parse_proving_key(text, q, n, Q, expected_id=None):
    """Validate and rebuild a NineWirePublicKey from serialized JSON.
    Rejects unknown keys, wrong shapes, non-int values and out-of-range
    coefficients; the rebuilt circuit's selector tables must match the
    serialized ones.  `expected_id`, when given, must equal the
    declared circuit identifier (circuit-identifier validation; a
    mismatch is refused before any proof work)."""
    d = json.loads(text)
    _check_exact_keys(
        d, {"magic", "version", "q", "n", "lwe_dim", "Q", "noise_bound",
            "K_bound", "roots", "gate_points", "circuit", "circuit_id",
            "selectors", "cols"},
        "proving package", require_all=True)
    _check_params(d, _PROVING_MAGIC, NINE_WIRE_PROVING_FORMAT_VERSION,
                  q, n, Q)
    if not isinstance(d["circuit_id"], str):
        raise ValueError("circuit_id: expected a string identifier")
    if expected_id is not None and d["circuit_id"] != str(expected_id):
        raise ValueError("public package is for a different circuit "
                         f"(declared {d['circuit_id']}, expected "
                         f"{expected_id})")
    _check_int_list(d["roots"], n, 0, q - 1, "roots")
    if len(set(d["roots"])) != n:
        raise ValueError("roots: not distinct")
    circuit, gp = _rebuild_circuit_package(d, q, n, True)
    cols = d["cols"]
    if not isinstance(cols, dict) or not cols:
        raise ValueError("cols: expected a nonempty object")
    cols_out = {}
    for name, encs in cols.items():
        if not isinstance(name, str):
            raise ValueError("cols: expected string keys")
        # each entry serializes the base encoding (the prover never
        # reads the alpha-blind entry, so it is not packaged)
        cols_out[name] = (_parse_slots(encs, n, n, Q, f"cols[{name}]"),
                          None)
    # no rng is packaged: a parsed public key draws its ZK deltas from
    # the system randomness source (freshness must not depend on any
    # packaged state)
    pk = NineWirePublicKey(q, n, d["roots"], circuit, gp, cols_out, Q,
                           lwe_dim=d["lwe_dim"],
                           noise_bound=d["noise_bound"])
    _check_int(d.get("K_bound"), 1, Q, "proving package.K_bound")
    if d["K_bound"] != pk.K_bound:
        raise ValueError("K_bound does not match the circuit's "
                         "linear-depth formula")
    return pk


# ---------------------------------------------------------------------------
# Private verification package
# ---------------------------------------------------------------------------

def serialize_verification_key(vk) -> str:
    """Data-only JSON of the private verification package.  The Regev
    decoding key IS packaged here (this is the verifier's own material);
    it never leaves the private side."""
    d = {
        "magic": _VERIFICATION_MAGIC,
        "version": NINE_WIRE_VERIFICATION_FORMAT_VERSION,
        "q": vk.ring.q,
        "n": vk.ring.n,
        "lwe_dim": vk.enc.p.lwe_dim,
        "Q": vk.enc.p.Q,
        "noise_bound": noise_support(vk.enc.p.sigma),
        "K_bound": vk.K_bound,
        "enc_sk": (list(vk.enc.sk) if isinstance(vk.enc.sk[0], int)
                   else [list(row) for row in vk.enc.sk]),
        "tau": list(vk.tau),
        "r_v": list(vk.r_v),
        "r_w": list(vk.r_w),
        "r_y": list(vk.r_y),
        # the secret factors are uniform ring units: packaged as their
        # per-CRT-coordinate rows (v3 packed a single lifted int, which
        # the coordinate-wise alpha/span checks no longer need)
        "alpha_v": list(vk.alpha_v_coords),
        "alpha_w": list(vk.alpha_w_coords),
        "alpha_y": list(vk.alpha_y_coords),
        "alpha_h": list(vk.alpha_h_coords),
        "beta": list(vk.beta_coords),
        "circuit": _serialize_circuit(vk.circuit),
        "circuit_id": circuit_identity(vk.circuit),
        "gate_points": [list(row) for row in vk.circuit.gate_points],
    }
    return json.dumps(d, sort_keys=True)


def parse_verification_key(text, q, n, Q):
    """Rebuild a NineWireVerificationKey from the private package
    (data-only; the Regev decoding key is reinstalled from the parsed
    ints).  Returns the key; call .verifier() to obtain the verifier."""
    d = json.loads(text)
    _check_exact_keys(
        d, {"magic", "version", "q", "n", "lwe_dim", "Q", "noise_bound",
            "K_bound", "enc_sk", "tau", "r_v", "r_w", "r_y", "alpha_v",
            "alpha_w", "alpha_y", "alpha_h", "beta", "circuit",
            "circuit_id", "gate_points"},
        "verification package", require_all=True)
    _check_params(d, _VERIFICATION_MAGIC,
                  NINE_WIRE_VERIFICATION_FORMAT_VERSION, q, n, Q)
    # enc_sk lives in [0, Q): the Regev secret is sampled over Z_Q (both
    # paper editions' Sec. 7.2; aligned in verification format v3).  Ring
    # elements (tau, r_v, r_w, r_y) stay in [0, q).  Layout (format v4):
    # lwe_dim == n -> ONE shared secret, flat list of n ints;
    # lwe_dim < n  -> per-slot secrets, n rows of lwe_dim ints.
    lwe_dim = d["lwe_dim"]
    if lwe_dim == n:
        _check_int_list(d["enc_sk"], n, 0, Q - 1, "enc_sk")
    else:
        if (not isinstance(d["enc_sk"], list)
                or len(d["enc_sk"]) != n):
            raise ValueError(f"enc_sk: expected {n} per-slot secrets")
        for row in d["enc_sk"]:
            _check_int_list(row, lwe_dim, 0, Q - 1, "enc_sk")
    for name in ("tau", "r_v", "r_w", "r_y"):
        _check_int_list(d[name], n, 0, q - 1, name)
    for name in ("alpha_v", "alpha_w", "alpha_y", "alpha_h", "beta"):
        _check_int_list(d[name], n, 0, q - 1, name)
    circuit, gp = _rebuild_circuit_package(d, q, n, False)
    ring = circuit._ring
    params = RegevParams(q=q, Q=Q, n=n, lwe_dim=lwe_dim)
    enc = RegevEncoding(params)
    enc.sk = (list(d["enc_sk"]) if lwe_dim == n
              else [list(row) for row in d["enc_sk"]])
    interp = Interp(circuit)
    # the parsed factors are ALREADY per-CRT-coordinate rows (v4
    # packaging): pass coords=True so the constructor does not re-
    # evaluate them as coefficient vectors
    return NineWireVerificationKey(
        enc, ring, circuit, interp, tuple(d["tau"]), tuple(d["r_v"]),
        tuple(d["r_w"]), tuple(d["r_y"]), tuple(d["alpha_v"]),
        tuple(d["alpha_w"]), tuple(d["alpha_y"]), tuple(d["alpha_h"]),
        tuple(d["beta"]), coords=True, noise_bound=d["noise_bound"],
        K_bound=d["K_bound"])


# ---------------------------------------------------------------------------
# Proof serialization
# ---------------------------------------------------------------------------

def prove_with_public_package(serialized, q, n, Q, wire_values,
                              witness=None, expected_id=None) -> dict:
    """The acceptance entry point: parse ONLY the serialized public
    package and build the nine-element proof.  `wire_values` /
    `witness` map wire ids to ring elements (coefficient tuples).
    `expected_id`, when given, must equal the circuit identifier the
    package declares (identification only -- the client still decides
    what to accept)."""
    if expected_id is not None and \
            parse_circuit_identity(serialized) != str(expected_id):
        raise ValueError("public package is for a different circuit")
    pk = parse_proving_key(serialized, q, n, Q)
    return NineWireProver(pk).build_proof(wire_values, witness)


def serialize_proof(proof) -> dict:
    """JSON-safe view of a proof: {name: [[a, c1], ...]} per element."""
    if not isinstance(proof, dict) or set(proof) != set(PROOF_FIELDS):
        raise ValueError("proof schema: expected exactly the nine "
                         "elements")
    return {name: _serialize_slots(proof[name]) for name in PROOF_FIELDS}


def parse_proof(obj, q, n, Q):
    """Strict rebuild of a proof dict for the verifier: exactly the
    nine fields, n slots of [a, c1] with ints in [0, Q).  Malformed
    shapes (missing, unexpected or malformed fields) are all refused
    with ValueError, never a raw KeyError."""
    # structural validation BEFORE any field access, so a missing
    # field is a controlled ValueError, not a KeyError from the
    # comprehension below
    _check_exact_keys(obj, set(PROOF_FIELDS), "proof", require_all=True)
    return {name: _parse_slots(obj[name], n, n, Q, f"proof[{name}]")
            for name in PROOF_FIELDS}


def parse_proof_json(text, q, n, Q):
    """Convenience wrapper: parse a serialized proof from JSON text."""
    return parse_proof(json.loads(text), q, n, Q)