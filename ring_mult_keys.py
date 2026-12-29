"""ring_mult_keys.py -- versioned, data-only serialization of the Stage-A
key packages (spec Section 4).  The PUBLIC proving package crosses a
process boundary as plain JSON; the loader validates an explicit schema
allowlist, shapes, integer types and coefficient ranges before building
any object.  No pickle, no arbitrary object deserialization.

Public format (version 1), one JSON object with EXACTLY these keys:
  magic, version, q, n, Q, roots, gate_points, selectors, cols,
  fhat_twins
  roots: n ints in [0, q)                      (public CRT ordering)
  gate_points: 4 rows of n ints in [0, q)
  selectors: {L,R,O} x wire -> 4 gate values (ints mod q)
  cols: allowlisted name -> [base, blinded], each n slots of [a, c1]
        with a n ints in [0, Q) and c1 in [0, Q)
  fhat_twins: same slot shape per allowlisted name

Private format (version 1): magic, version, q, n, Q, enc_sk, s, r_v,
r_w, r_y (each n ints), alpha, beta (ints mod q), and sigma_evals
(n rows of 4 ints).  Decoded only by the verifier; the BGV secret is
never part of either package.

The Circuit fingerprint is identification only -- the trust decision
stays with the client.
"""

import json

from encoding_ring_mult import (CiphertextRing, RingMultQRP,
                                PrivateVerificationKey, PublicProvingKey,
                                SplitRingMultProver)

PROVING_FORMAT_VERSION = 1
VERIFICATION_FORMAT_VERSION = 1
_PROVING_MAGIC = "rinocchio-stage-a-proving"
_VERIFICATION_MAGIC = "rinocchio-stage-a-verification"
_SIDES = ("L", "R", "O")


def _allowlisted_column_names(n_gates):
    """Explicit allowlist of top-level CRS column names."""
    names = ["s0", "s1", "s2"]
    names += [f"{side}_{g}" for g in range(n_gates) for side in _SIDES]
    names += [f"beta_{g}" for g in range(n_gates)]
    return names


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


def _check_params(d, magic, version, q, n, Q):
    if d.get("magic") != magic:
        raise ValueError("bad magic")
    if d.get("version") != version:
        raise ValueError(f"unsupported version {d.get('version')!r}")
    if d["q"] != q or d["n"] != n or d["Q"] != Q:
        raise ValueError("package parameters do not match the expected "
                         "ring/encoding parameters")


def _root_powers_table(roots, q, n):
    out = []
    for r in roots:
        row = [1] * n
        for i in range(1, n):
            row[i] = row[i - 1] * r % q
        out.append(row)
    return out


class _PublicRingStub:
    """Ring facade for the public package: just enough surface for
    RingMultQRP's constructor (is_unit, eval_at over the packaged
    roots).  The prover itself uses PublicProvingKey's own root tables."""

    def __init__(self, q, n):
        self.q = q
        self.n = n
        self.roots = None
        self.POWT = None

    def crt_coords(self, el):
        return [sum(c * self.POWT[k][i] for i, c in enumerate(el)) % self.q
                for k in range(self.n)]

    def add(self, f, g):
        return tuple((a + b) % self.q for a, b in zip(f, g))

    def sub(self, f, g):
        return tuple((a - b) % self.q for a, b in zip(f, g))

    def is_unit(self, el):
        return all(v != 0 for v in self.crt_coords(el))

    def eval_at(self, el, coord):
        return self.crt_coords(el)[coord]


# ---------------------------------------------------------------------------
# Public proving package
# ---------------------------------------------------------------------------

def serialize_proving_key(pk: PublicProvingKey) -> str:
    """Data-only JSON of the public package (gate-point COEFFICIENT rows
    come from the QRP's stored public rows)."""
    gp = getattr(pk.qrp, "_gate_pts_coords", None)
    if gp is None:
        raise ValueError("public QRP carries no gate-point rows")
    d = {
        "magic": _PROVING_MAGIC,
        "version": PROVING_FORMAT_VERSION,
        "q": pk.ring_q,
        "n": pk.ring_n,
        "Q": pk.Q,
        "roots": list(pk.roots),
        "gate_points": [list(row) for row in gp],
        "selectors": {
            side: {str(w): [pk.qrp.sel_value(side, w, g)
                            for g in range(pk.qrp.N_GATES)]
                   for w in range(pk.qrp.N_WIRES)}
            for side in _SIDES},
        "cols": {name: [_serialize_slots(pair[0]), _serialize_slots(pair[1])]
                 for name, pair in pk.cols.items()},
        "fhat_twins": {name: _serialize_slots(tw)
                       for name, tw in pk.fhat_twins.items()},
    }
    return json.dumps(d, sort_keys=True)


def parse_proving_key(text, q, n, Q) -> PublicProvingKey:
    """Validate and rebuild a PublicProvingKey from serialized JSON.
    Rejects unknown keys, non-allowlisted columns, wrong shapes, non-int
    values and out-of-range coefficients."""
    d = json.loads(text)
    _check_exact_keys(
        d, {"magic", "version", "q", "n", "Q", "roots", "gate_points",
            "selectors", "cols", "fhat_twins"}, "proving package")
    _check_params(d, _PROVING_MAGIC, PROVING_FORMAT_VERSION, q, n, Q)
    _check_int_list(d["roots"], n, 0, q - 1, "roots")
    if len(set(d["roots"])) != n:
        raise ValueError("roots: not distinct")
    gp = d["gate_points"]
    if not isinstance(gp, list) or len(gp) != 4:
        raise ValueError("gate_points: expected 4 rows")
    for g, row in enumerate(gp):
        _check_int_list(row, n, 0, q - 1, f"gate_points[{g}]")
    allowed = set(_allowlisted_column_names(4))
    cols = d["cols"]
    if not isinstance(cols, dict):
        raise ValueError("cols: expected an object")
    if set(cols) != allowed:
        raise ValueError(
            "cols not on the explicit allowlist: "
            f"unexpected={sorted(set(cols) - allowed)}, "
            f"missing={sorted(allowed - set(cols))}")
    for name, pair in cols.items():
        if not isinstance(pair, list) or len(pair) != 2:
            raise ValueError(f"cols[{name}]: expected [base, blinded]")
        for which, encs in enumerate(pair):
            _parse_slots(encs, n, n, Q, f"cols[{name}][{which}]")
    tw = d["fhat_twins"]
    if not isinstance(tw, dict):
        raise ValueError("fhat_twins: expected an object")
    for name, encs in tw.items():
        if name not in allowed:
            raise ValueError(f"fhat_twins key {name!r} not allowlisted")
        _parse_slots(encs, n, n, Q, f"fhat_twins[{name}]")
    sel = d["selectors"]
    if not isinstance(sel, dict) or set(sel) != set(_SIDES):
        raise ValueError("selectors: expected L/R/O tables")
    ring = _PublicRingStub(q, n)
    ring.roots = d["roots"]
    ring.POWT = _root_powers_table(d["roots"], q, n)
    qrp = RingMultQRP(ring, [tuple(row) for row in gp])
    qrp._gate_pts_coords = [tuple(row) for row in gp]
    for side in _SIDES:
        table = sel[side]
        if not isinstance(table, dict):
            raise ValueError(f"selectors[{side}]: expected an object")
        for w in range(qrp.N_WIRES):
            vals = table[str(w)]
            _check_int_list(vals, qrp.N_GATES, 0, q - 1,
                            f"selectors[{side}][{w}]")
            qrp._sel[side][w] = tuple(vals)
    cols_out = {name: (_parse_slots(pair[0], n, n, Q, f"cols[{name}].base"),
                       _parse_slots(pair[1], n, n, Q, f"cols[{name}].blind"))
                for name, pair in cols.items()}
    twins_out = {name: _parse_slots(encs, n, n, Q, f"fhat_twins[{name}]")
                 for name, encs in tw.items()}
    return PublicProvingKey(q, n, d["roots"], cols_out, qrp, Q,
                            fhat_twins=twins_out)


def prove_with_public_package(serialized, q, n, Q, ct, ctp,
                              witness_w=None):
    """The acceptance entry point: parse ONLY the serialized public
    package and build the proof from the two ciphertexts."""
    pk = parse_proving_key(serialized, q, n, Q)
    prover = SplitRingMultProver(pk)
    return prover.build_proof(ct, ctp, witness_w=witness_w)


# ---------------------------------------------------------------------------
# Private verification package
# ---------------------------------------------------------------------------

def serialize_verification_key(vk: PrivateVerificationKey,
                               gate_points) -> str:
    """Data-only JSON of the private package.  `gate_points` are the
    public gate points as ring elements (they are public data, packaged
    so the parsed verifier can rebuild T without the original setup)."""
    d = {
        "magic": _VERIFICATION_MAGIC,
        "version": VERIFICATION_FORMAT_VERSION,
        "q": vk.ring.q,
        "n": vk.ring.n,
        "Q": vk.enc.p.Q,
        "enc_sk": list(vk.enc.sk),
        "s": list(vk.s),
        "r_v": list(vk.r_v),
        "r_w": list(vk.r_w),
        "r_y": list(vk.r_y),
        "alpha": vk.alpha,
        "beta": vk.beta,
        "gate_points": [list(g) for g in gate_points],
        "sigma_evals": [[vk._sigma_eval(c, g)
                         for g in range(vk.qrp.N_GATES)]
                        for c in range(vk.ring.n)],
    }
    return json.dumps(d, sort_keys=True)


def parse_verification_key(text, q, n, Q):
    """Rebuild the verifier from the private package (data-only; the
    Regev secret key is reinstalled from the parsed ints).  Returns a
    RingMultVerifier-like object exposing verify(ct, ctp, d0, d1, d2,
    proof)."""
    from encoding_regev import RegevParams, RegevEncoding
    from encoding_ring_mult import RingMultVerifier

    d = json.loads(text)
    _check_exact_keys(
        d, {"magic", "version", "q", "n", "Q", "enc_sk", "s", "r_v",
            "r_w", "r_y", "alpha", "beta", "gate_points", "sigma_evals"},
        "verification package")
    _check_params(d, _VERIFICATION_MAGIC, VERIFICATION_FORMAT_VERSION,
                  q, n, Q)
    for name in ("enc_sk", "s", "r_v", "r_w", "r_y"):
        _check_int_list(d[name], n, 0, q - 1, name)
    for name in ("alpha", "beta"):
        _check_int(d[name], 0, q - 1, name)
    gp = d["gate_points"]
    if not isinstance(gp, list) or len(gp) != 4:
        raise ValueError("gate_points: expected 4 rows")
    for g, row in enumerate(gp):
        _check_int_list(row, n, 0, q - 1, f"gate_points[{g}]")
    sig = d["sigma_evals"]
    if not isinstance(sig, list) or len(sig) != n:
        raise ValueError("sigma_evals: expected n rows")
    for c, row in enumerate(sig):
        _check_int_list(row, 4, 0, q - 1, f"sigma_evals[{c}]")
    ring = CiphertextRing(q, n)
    qrp = RingMultQRP(ring, [tuple(row) for row in gp])
    params = RegevParams(q=q, Q=Q, n=n)
    enc = RegevEncoding(params)
    enc.sk = d["enc_sk"]
    v = RingMultVerifier.__new__(RingMultVerifier)
    v.enc = enc
    # the legacy verifier reads everything through self.setup; expose the
    # parsed private state through a plain namespace facade
    class _VKey:
        pass

    facade = _VKey()
    facade.ring = ring
    facade.qrp = qrp
    facade.s = tuple(d["s"])
    facade.r_v = tuple(d["r_v"])
    facade.r_w = tuple(d["r_w"])
    facade.r_y = tuple(d["r_y"])
    v.setup = facade
    v.ring = ring
    v.qrp = qrp
    v.s = tuple(d["s"])
    v.r_v = tuple(d["r_v"])
    v.r_w = tuple(d["r_w"])
    v.r_y = tuple(d["r_y"])
    v.alpha = d["alpha"]
    v.beta = d["beta"]
    sigma_table = {c: tuple(row) for c, row in enumerate(sig)}

    def _sigma_eval(coord, g):
        return sigma_table[coord][g]

    v._sigma_eval = _sigma_eval
    facade._sigma_eval = _sigma_eval
    return v