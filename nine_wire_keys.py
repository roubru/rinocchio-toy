"""nine_wire_keys.py -- versioned, data-only serialization of the
Session-3 nine-element proof's key packages (spec Sec. 6).  Both the
PUBLIC proving package and the PRIVATE verification package cross a
process boundary as plain JSON; the loaders validate an explicit schema
allowlist, shapes, integer types and coefficient ranges before building
any object.  No pickle, no arbitrary object deserialization.  The
checks live here, locally: nothing is imported from ring_mult_keys.

Public proving format (version 1), one JSON object with EXACTLY these
keys:
  magic, version, q, n, Q, roots, gate_points, circuit, selectors, cols
  roots: n ints in [0, q)                       (public CRT ordering)
  gate_points: g rows of n ints in [0, q)       (coefficient rows)
  circuit: {name, wire_names, public_inputs, public_outputs, gates}
           gates: per gate, per side, a [[wire, coeff], ...] list
  selectors: {L,R,O} x wire -> g gate values (ints mod q)
  cols: name -> n slots of [a, c1] with a an n-vector and c1 ints
        in [0, Q)

Private verification format (version 1): magic, version, q, n, Q,
enc_sk, tau, r_v, r_w, r_y (coefficient rows), alpha_v, alpha_w,
alpha_y, alpha_h, beta (ints), the same circuit dict and gate_points.
Decoded only by the verifier; the Regev decoding key is packaged here
and never part of the public package.

The proof itself travels as {name: [[a, c1], ...]} per element and is
validated against exactly the nine PROOF_FIELDS.
"""

import json

from encoding_regev import RegevEncoding, RegevParams
from encoding_ring_mult import CiphertextRing
from nine_wire_circuit import Circuit, LinearForm
from nine_wire_proof import (PROOF_FIELDS, SIDES, Interp, NineWireProver,
                             NineWirePublicKey, NineWireVerificationKey)

NINE_WIRE_PROVING_FORMAT_VERSION = 1
NINE_WIRE_VERIFICATION_FORMAT_VERSION = 1
_PROVING_MAGIC = "rinocchio-nine-wire-proving"
_VERIFICATION_MAGIC = "rinocchio-nine-wire-verification"

__all__ = [
    "NINE_WIRE_PROVING_FORMAT_VERSION",
    "NINE_WIRE_VERIFICATION_FORMAT_VERSION",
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


def _check_exact_keys(d, allowed, what):
    if not isinstance(d, dict):
        raise ValueError(f"{what}: expected a JSON object")
    unexpected = set(d) - allowed
    if unexpected:
        raise ValueError(f"{what}: unexpected keys {sorted(unexpected)}")


def _check_params(d, magic, version, q, n, Q):
    if d.get("magic") != magic:
        raise ValueError("bad magic")
    if d.get("version") != version:
        raise ValueError(f"unsupported version {d.get('version')!r}")
    _check_int(d.get("q"), 1, q, f"{magic}.q")
    _check_int(d.get("n"), 1, n, f"{magic}.n")
    _check_int(d.get("Q"), 1, Q, f"{magic}.Q")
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

def _serialize_circuit(circuit):
    gates = [[list(gate[idx].terms.items()) for idx in (0, 1, 2)]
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
                          "public_outputs", "gates"}, "circuit")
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
    the tables derived from the rebuilt circuit's gates."""
    n_wires = len(d["circuit"]["wire_names"])
    n_gates = len(d["circuit"]["gates"])
    gp = _parse_gate_points(d["gate_points"], n_gates, n, q)
    circuit = _parse_circuit(d["circuit"], q, n, gp)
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
        "Q": pk.Q,
        "roots": list(pk.roots),
        "gate_points": [list(row) for row in pk.gate_points],
        "circuit": _serialize_circuit(pk.circuit),
        "selectors": {
            side: {str(k): list(pk.circuit.sel[side][k])
                   for k in range(pk.circuit.n_wires)}
            for side in SIDES},
        "cols": {name: _serialize_slots(pair[0])
                 for name, pair in pk.cols.items()},
    }
    return json.dumps(d, sort_keys=True)


def parse_proving_key(text, q, n, Q):
    """Validate and rebuild a NineWirePublicKey from serialized JSON.
    Rejects unknown keys, wrong shapes, non-int values and out-of-range
    coefficients; the rebuilt circuit's selector tables must match the
    serialized ones."""
    d = json.loads(text)
    _check_exact_keys(
        d, {"magic", "version", "q", "n", "Q", "roots", "gate_points",
            "circuit", "selectors", "cols"}, "proving package")
    _check_params(d, _PROVING_MAGIC, NINE_WIRE_PROVING_FORMAT_VERSION,
                  q, n, Q)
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
    return NineWirePublicKey(q, n, d["roots"], circuit, gp, cols_out, Q)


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
        "Q": vk.enc.p.Q,
        "enc_sk": list(vk.enc.sk),
        "tau": list(vk.tau),
        "r_v": list(vk.r_v),
        "r_w": list(vk.r_w),
        "r_y": list(vk.r_y),
        "alpha_v": vk.alpha_v,
        "alpha_w": vk.alpha_w,
        "alpha_y": vk.alpha_y,
        "alpha_h": vk.alpha_h,
        "beta": vk.beta,
        "circuit": _serialize_circuit(vk.circuit),
        "gate_points": [list(row) for row in vk.circuit.gate_points],
    }
    return json.dumps(d, sort_keys=True)


def parse_verification_key(text, q, n, Q):
    """Rebuild a NineWireVerificationKey from the private package
    (data-only; the Regev decoding key is reinstalled from the parsed
    ints).  Returns the key; call .verifier() to obtain the verifier."""
    d = json.loads(text)
    _check_exact_keys(
        d, {"magic", "version", "q", "n", "Q", "enc_sk", "tau", "r_v",
            "r_w", "r_y", "alpha_v", "alpha_w", "alpha_y", "alpha_h",
            "beta", "circuit", "gate_points"}, "verification package")
    _check_params(d, _VERIFICATION_MAGIC,
                  NINE_WIRE_VERIFICATION_FORMAT_VERSION, q, n, Q)
    for name in ("enc_sk", "tau", "r_v", "r_w", "r_y"):
        _check_int_list(d[name], n, 0, q - 1, name)
    for name in ("alpha_v", "alpha_w", "alpha_y", "alpha_h", "beta"):
        _check_int(d[name], 0, q - 1, name)
    circuit, gp = _rebuild_circuit_package(d, q, n, False)
    ring = circuit._ring
    params = RegevParams(q=q, Q=Q, n=n)
    enc = RegevEncoding(params)
    enc.sk = list(d["enc_sk"])
    interp = Interp(circuit)
    return NineWireVerificationKey(
        enc, ring, circuit, interp, tuple(d["tau"]), tuple(d["r_v"]),
        tuple(d["r_w"]), tuple(d["r_y"]), d["alpha_v"], d["alpha_w"],
        d["alpha_y"], d["alpha_h"], d["beta"])


# ---------------------------------------------------------------------------
# Proof serialization
# ---------------------------------------------------------------------------

def prove_with_public_package(serialized, q, n, Q, wire_values,
                              witness=None) -> dict:
    """The acceptance entry point: parse ONLY the serialized public
    package and build the nine-element proof.  `wire_values` /
    `witness` map wire ids to ring elements (coefficient tuples)."""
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
    nine fields, n slots of [a, c1] with ints in [0, Q)."""
    _check_exact_keys(obj, set(PROOF_FIELDS), "proof")
    return {name: _parse_slots(obj[name], n, n, Q, f"proof[{name}]")
            for name in PROOF_FIELDS}


def parse_proof_json(text, q, n, Q):
    """Convenience wrapper: parse a serialized proof from JSON text."""
    return parse_proof(json.loads(text), q, n, Q)