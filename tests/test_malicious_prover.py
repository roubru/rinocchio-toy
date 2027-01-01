"""Malicious-prover regressions converted from review_attacks/.

Each test replays one of the review's public-package-only attacks and
asserts that the FIXED implementation REFUSES it (the attack scripts in
review_attacks/ asserted the opposite against the broken build).  Two
tests are DOCUMENTED EXPECTED-TO-SUCCEED cases for inherent
limitations at the toy parameters: the zk a-part linear solve (the
encoding adds no fresh randomness) and the toy LWE key-recovery attack
(the shipped encoding size is outside any hard LWE regime); both are
deliberately kept passing while SUCCEEDING, and both are slow-marked.

Run from the repository root:

    python3 -m pytest -q tests/test_malicious_prover.py
"""
import json
import math
import random

import pytest

from rinocchio.encoding_regev import RegevEncoding, RegevParams
from rinocchio.encoding_ring_mult import CiphertextRing, find_qb
from rinocchio.nine_wire_circuit import three_side_circuit
from rinocchio.nine_wire_keys import (parse_proving_key,
                                      serialize_proving_key,
                                      serialize_verification_key)
from rinocchio.nine_wire_proof import NineWireProver, NineWireSetup, NineWireSession

SIDES = ("L", "R", "O")


# ---------------------------------------------------------------------------
# Forgery helpers (from review_attacks/forge_lib.py)
# ---------------------------------------------------------------------------

def forged_quotient(pk, side_coords):
    """side_coords[side][wire] -> list of CRT coordinates.  Returns the
    per-coordinate quotient coefficients H for an (arbitrary) per-side
    wire assignment."""
    from rinocchio.encoding_ring_mult import poly_mul

    circuit, interp, q = pk.circuit, pk.interp, pk.ring_q
    g = circuit.n_gates
    out = []
    for c in range(pk.ring_n):
        vals = {}
        for side in SIDES:
            gv = [0] * g
            for gi in range(g):
                acc = 0
                for k in range(circuit.n_wires):
                    s = circuit.sel_value(side, k, gi)
                    if s:
                        acc += s * side_coords[side][k][c]
                gv[gi] = acc % q
            poly = [0] * g
            for gi in range(g):
                for i, b in enumerate(interp.basis[c][gi]):
                    poly[i] = (poly[i] + gv[gi] * b) % q
            vals[side] = poly
        VW = poly_mul(vals["L"], vals["R"], q)
        P = [((VW[i] if i < len(VW) else 0)
              - (vals["O"][i] if i < len(vals["O"]) else 0)) % q
             for i in range(max(len(VW), len(vals["O"])))]
        while len(P) > 1 and P[-1] == 0:
            P.pop()
        t = interp.target[c]
        dh = max(len(P) - len(t), 0)
        h = [0] * (dh + 1)
        rem = list(P)
        for i in range(len(P) - len(t), -1, -1):
            lead = rem[i + len(t) - 1]
            h[i] = lead
            for j, tj in enumerate(t):
                rem[i + j] = (rem[i + j] - lead * tj) % q
        if any(rem):
            raise ValueError("per-side assignment does not satisfy gates")
        out.append(h)
    return out


def forge_proof(pk, statement, side_mid):
    """Forge a nine-element proof for a FALSE statement from the public
    package alone, with independent per-side intermediate assignments."""
    q, n = pk.ring_q, pk.ring_n
    circuit = pk.circuit
    side_coords = {}
    for side in SIDES:
        d = {w: pk.crt_coords(el) for w, el in statement.items()}
        for w in circuit.mid_wires:
            d[w] = pk.crt_coords(side_mid[side][w])
        side_coords[side] = d
    H = forged_quotient(pk, side_coords)
    proof = {}
    for name, side in (("A", "L"), ("B", "R"), ("C", "O")):
        rows = [[side_coords[side][k][c] for c in range(n)]
                for k in circuit.mid_wires]
        proof[name] = pk.eval_combo(
            [pk.cols[f"{side}col[{k}]"][0] for k in circuit.mid_wires],
            rows)
        proof[name + "_hat"] = pk.eval_combo(
            [pk.cols[f"{side}hat[{k}]"][0] for k in circuit.mid_wires],
            rows)
    # the forger cannot know the secret span factor; the fixed verifier
    # must reject F regardless of what the forger sends here
    proof["F"] = proof["A"]
    deg = circuit.power_degree() + 1
    for name, col in (("D", "Power"), ("D_hat", "PowerHat")):
        proof[name] = tuple(
            pk.evaluator.eval_linear(
                [pk.cols[f"{col}[{i}]"][0][c] for i in range(deg)],
                [H[c][i] if i < len(H[c]) else 0 for i in range(deg)])
            for c in range(n))
    return {k: proof[k] for k in ("A", "A_hat", "B", "B_hat", "C",
                                  "C_hat", "D", "D_hat", "F")}


# ---------------------------------------------------------------------------
# Shared fixture: three-side circuit at the attack parameters
# ---------------------------------------------------------------------------

Q4 = find_qb(n=4, bits=20)
ENCQ = (1 << 80) + 27


@pytest.fixture(scope="module")
def three_side():
    rng = random.Random(1)
    ring = CiphertextRing(q=Q4, n=4, rng=rng)
    gp = ring.sample_gate_points(2)
    setup = NineWireSetup(ring, three_side_circuit(ring, gp),
                          RegevParams(q=Q4, Q=ENCQ, n=4, depth=3,
                                      sigma=1, lin_coeffs=Q4), rng,
                          gate_points=gp)
    vk = setup.verification_key()
    # the forger gets ONLY the serialized public package
    pk = parse_proving_key(serialize_proving_key(setup.public_key()),
                           Q4, 4, ENCQ)
    return setup, vk, pk


def test_three_side_forgery_rejected(three_side):
    """review_attacks/attack_three_side.py: ANY public output z was
    accepted with independent per-side witness assignments; the fixed
    verifier must reject every such proof."""
    _, vk, pk = three_side
    one = (1, 0, 0, 0)

    def const(x):
        return (x % Q4, 0, 0, 0)

    u, v = 3, 5
    for z_false in (999, 0, 123456):
        st = {0: one, 1: const(u), 2: const(v), 3: const(z_false)}
        side_mid = {"L": {4: const(1)},          # m as left factor of gate 1
                    "R": {4: const(z_false)},    # m as right factor of gate 1
                    "O": {4: const(u * v)}}      # m as output of gate 0
        proof = forge_proof(pk, st, side_mid)
        assert NineWireSession(vk, st).verify(proof) is False, \
            f"verifier accepted a forged proof (z={z_false})"


def test_span_factor_not_public(three_side):
    """The public proving package must not publish the secret span
    factor: no serialized field named beta/alpha/tau/r_* may exist and
    no column may be a scaled copy of another (the old Span columns
    were public scalar multiples of an encoding)."""
    _, vk, pk = three_side
    d = json.loads(serialize_proving_key(pk))
    for name in ("beta", "alpha_v", "alpha_w", "alpha_y", "alpha_h",
                 "tau", "r_v", "r_w", "r_y", "enc_sk"):
        assert name not in d, f"public package publishes {name!r}"
    q = pk.ring_q
    Q = pk.Q

    def coords_of(col):
        return [vk.enc.decode(slot) for slot in pk.cols[col][0]]

    for k in pk.circuit.mid_wires:
        base = coords_of(f"Span[{k}]")
        l = coords_of(f"Lcol[{k}]")
        r = coords_of(f"Rcol[{k}]")
        o = coords_of(f"Ocol[{k}]")
        # no single ring-element scalar may reproduce Span from any
        # fixed combination of the side columns: the SAME scalar must
        # hold in every coordinate (a per-coordinate coincidence with a
        # zero coordinate proves nothing)
        for name, vec in (("L", l), ("R", r), ("O", o),
                          ("L+R+O", [(x + y + z) % q
                                     for x, y, z in zip(l, r, o)])):
            candidates = {s for s in range(1, q)
                          if all((b - s * x) % q == 0
                                 for b, x in zip(base, vec))}
            assert not candidates, \
                f"Span[{k}] is a public scalar multiple via side {name}"


def test_alpha_factors_not_recoverable(three_side):
    """review_attacks/forge_lib.py::recover_alphas: the hat columns were
    public integer multiples of the base columns, so every alpha factor
    fell out of the public package by one modular division.  With fresh
    encodings no such relation exists (checked on the true columns via
    the verifier key)."""
    setup, vk, pk = three_side
    q, Q = vk.ring.q, vk.enc.p.Q
    n = pk.ring_n
    k = pk.circuit.mid_wires[0]
    pairs = ((f"Lcol[{k}]", f"Lhat[{k}]"),
             (f"Rcol[{k}]", f"Rhat[{k}]"),
             (f"Ocol[{k}]", f"Ohat[{k}]"),
             ("Power[0]", "PowerHat[0]"),
             (f"Span[{k}]", f"Lcol[{k}]"))  # beta-scaled span copy too
    for base_name, hat_name in pairs:
        bases = pk.cols[base_name][0]
        hats = pk.cols[hat_name][0]
        # recover s from the inner (c1) parts: with the buggy scaled
        # columns hat = s * base slotwise, so every slot agrees on s
        # and on the a-vector relation
        s = None
        for (a_b, c_b), (a_h, c_h) in zip(bases, hats):
            # each slot is (a-vector, inner value): the relation to
            # check is on the inner (c1) part
            if c_b % Q == 0:
                continue
            cand = c_h * pow(c_b, -1, Q) % Q
            if s is None:
                s = cand
            elif s != cand:
                s = None  # inconsistent: not a single scalar multiple
                break
        assert s is None, \
            (f"{hat_name} is a public scalar multiple of {base_name} "
             f"(s = {s})")


# ---------------------------------------------------------------------------
# Zero-knowledge mode must not leak the witness
# ---------------------------------------------------------------------------

@pytest.mark.slow
def test_zk_a_part_solve_expected_to_succeed():
    """review_attacks/attack_zk_leak.py: the a-part of a blinded proof
    slot is an EXACT linear combination of the public CRS columns'
    a-vectors (Eval is linear-only and adds no randomness), so an
    observer can solve for the wire coefficient AND the blinding delta
    from the public package plus one proof.

    This test is DELIBERATELY expected to succeed and documents a
    LIMITATION that is NOT fixed: the linear-only evaluator cannot
    re-randomize a proof slot without the decoding key, so the ZK
    mode's blinding randomizes the DECODED side values but does not
    hide the encoded transcript from a linear-algebra attack.  See
    docs/zero_knowledge.md ("Documented limitation: the a-part
    solve").  The test asserts the attack still works AND that the
    proof verifies, so a future fix (a keyless Refresh) will flip this
    test to an expected-FAILURE and the doc with it."""
    n = 8
    q = find_qb(n=n, bits=20)
    Q = (1 << 100) + 277
    rng = random.Random(3)
    ring = CiphertextRing(q=q, n=n, rng=rng)
    gp = ring.sample_gate_points(2)
    setup = NineWireSetup(ring, three_side_circuit(ring, gp),
                          RegevParams(q=q, Q=Q, n=n, depth=3, sigma=1,
                                      lin_coeffs=q), rng, gate_points=gp)
    pk = setup.public_key()
    u, v = ring.sample_unit(), ring.sample_unit()
    m = ring.mul(u, v)                        # the private intermediate
    z = ring.mul(m, m)
    st = {0: (1,) + (0,) * (n - 1), 1: u, 2: v, 3: z}
    proof = NineWireProver(pk).build_proof(st, {4: m}, zero_knowledge=True)
    assert NineWireSession(setup.verification_key(), st).verify(proof) \
        is True, "the ZK proof must verify"
    # observer: same 2x2 solve as the attack, on the wire-4 columns
    recovered = []
    for c in range(n):
        a_pf = proof["A"][c][0]
        a1 = pk.cols[f"Lcol[4]"][0][c][0]
        a2 = pk.cols[f"Tblind[L]"][0][c][0]
        det = (a1[0] * a2[1] - a1[1] * a2[0]) % Q
        if det % Q == 0:
            recovered.append(None)
            continue
        inv = pow(det, -1, Q)
        x = (a_pf[0] * a2[1] - a_pf[1] * a2[0]) * inv % Q
        y = (a1[0] * a_pf[1] - a1[1] * a_pf[0]) * inv % Q
        ok = all((x * p + y * r - s) % Q == 0
                 for p, r, s in zip(a1, a2, a_pf))
        recovered.append(x if ok else None)
    assert recovered == ring.crt_coords(m), \
        "the documented a-part leak no longer reproduces -- if the " \
        "construction was fixed, move this test to expected-FAILURE " \
        "and update docs/zero_knowledge.md"


# ---------------------------------------------------------------------------
# The toy LWE attack: KEPT AS AN EXPECTED-TO-SUCCEED documented test
# ---------------------------------------------------------------------------

@pytest.mark.fpylll
def test_lwe_secret_recovery_expected_to_succeed():
    """review_attacks/attack_lwe_stage_a.py: at the shipped Demo-3
    encoding size (n = 32 LWE slots, noise ~2^61 inside Q ~ 2^190) an
    LLL key-recovery on the public CRS slots succeeds in seconds.  This
    test is DELIBERATELY expected to succeed: it documents that the
    shipped parameters are a toy, not a security claim.  Requires
    fpylll; skipped when it is not installed."""
    fpylll = pytest.importorskip("fpylll")

    from rinocchio.encoding_ring_mult import CiphertextRing
    from rinocchio.encoding_regev import RegevEncoding
    from rinocchio.nine_wire_stage_a import stage_a_setup

    qb, Q, n = 72057594037928897, (1 << 190) + 51, 32
    rng = random.Random(2027)
    ring = CiphertextRing(qb, n, rng=rng)
    params = RegevParams(q=qb, Q=Q, n=n, depth=3, sigma=1, lin_coeffs=qb)
    setup = stage_a_setup(ring, params, rng)
    vkey = setup.verification_key()
    pub = parse_proving_key(serialize_proving_key(setup.public_key()),
                            qb, n, Q)

    # ---- 1. LWE key recovery from public CRS slots -----------------------
    samples = []
    for name in ("Power[0]", "Power[1]", "Power[2]"):
        samples += list(pub.cols[name][0])
    samples = samples[:72]
    m = len(samples)
    K = 1 << 62
    rows = []
    for i in range(m):
        rows.append([Q if j == i else 0 for j in range(m)] + [0])
    for j in range(n):
        rows.append([samples[i][0][j] for i in range(m)] + [0])
    rows.append([samples[i][1] for i in range(m)] + [K])
    B = fpylll.IntegerMatrix.from_matrix(rows)
    fpylll.LLL.reduction(B)
    err = None
    for r in range(B.nrows):
        row = [B[r, c] for c in range(m + 1)]
        if abs(row[-1]) == K:
            err = [(-x if row[-1] < 0 else x) for x in row[:m]]
            break
    assert err is not None, "no embedding vector found"
    # solve A s = b - err (mod Q) by Gaussian elimination on 32 samples
    M = [[samples[i][0][j] % Q for j in range(n)]
         + [(samples[i][1] - err[i]) % Q] for i in range(m)]
    row = 0
    for col in range(n):
        p = next(r for r in range(row, m)
                 if math.gcd(M[r][col], Q) == 1)
        M[row], M[p] = M[p], M[row]
        inv = pow(M[row][col], -1, Q)
        M[row] = [x * inv % Q for x in M[row]]
        for r in range(m):
            if r != row and M[r][col]:
                f = M[r][col]
                M[r] = [(x - f * y) % Q for x, y in zip(M[r], M[row])]
        row += 1
    s = [M[i][n] for i in range(n)]
    assert s == list(vkey.enc.sk), "recovered secret differs"

    # ---- 2. decode the trapdoor with the stolen key -----------------------
    enc = RegevEncoding(params, rng=random.Random(5))
    enc.sk = s
    dec = lambda col: [enc.decode(sl) for sl in pub.cols[col][0]]
    tau = dec("Power[1]")
    T_tau = [pub.interp.target_at(c, tau[c]) for c in range(n)]
    r_v = [x * pow(T, -1, qb) % qb for x, T in zip(dec("Tblind[L]"), T_tau)]
    r_w = [x * pow(T, -1, qb) % qb for x, T in zip(dec("Tblind[R]"), T_tau)]
    assert tau == vkey.tau_coords
    assert r_v == vkey.r_v_coords
    assert r_w == vkey.r_w_coords
    # the alpha factors ride the same Tblind pair and fall out the same way
    alpha_y = dec("TblindHat[O]")[0] \
        * pow(dec("Tblind[O]")[0], -1, qb) % qb
    # the point of this documented test is that the ENCODING key is
    # broken at these sizes: the full attack script forges an accepted
    # proof of a wrong triple with exactly this material.
    # alpha factors are uniform ring units: compare the per-coordinate
    # CRT values, not the lifted representative
    assert alpha_y == vkey.alpha_y_coords[0]


# ---------------------------------------------------------------------------
# Stage B: the public-package-only server forgery (slow: full-size setup)
# ---------------------------------------------------------------------------

@pytest.mark.slow
def test_stage_b_public_package_forgery_rejected():
    """review_attacks/attack_stage_b.py: a key-less server holding only
    the public proving package returned an attacker-chosen ciphertext
    instead of the honest product; the client's acceptance path verified
    the forged proof.  The fixed verifier must reject the forged proof
    (checked here without the slow BGV round trip: the forgery itself
    plus the session check is the attack's decisive step)."""
    from rinocchio.encoding_bgv import BGVEncryption, BGVParams
    from rinocchio.encoding_ring_mult import CiphertextRing
    from rinocchio.stage_b_circuit import (StageBServer, W_U0, W_U1,
                                           stage_b_scalar_constraints,
                                           to_nine_wire_circuit,
                                           wire_index_lists)

    Q3, N3, M3 = 72057594037928897, 32, 57
    ENCQ3 = (1 << 190) + 51
    ring = CiphertextRing(Q3, N3, rng=random.Random(7))
    gates, _ = stage_b_scalar_constraints(ring, m=M3, q_host=Q3)
    c9 = to_nine_wire_circuit(ring, gates)
    setup = NineWireSetup(ring, c9,
                          RegevParams(q=Q3, Q=ENCQ3, n=N3, depth=3,
                                      sigma=1, lin_coeffs=Q3),
                          random.Random(8))
    vk = setup.verification_key()
    pk = parse_proving_key(serialize_proving_key(setup.public_key()),
                           Q3, N3, ENCQ3)

    client = BGVEncryption(BGVParams(t=1 << 16, q=Q3, n=N3))
    client.keygen()
    evk = client.relin_key()
    ct = client.encrypt(client.pk, 70)
    ctp = client.encrypt(client.pk, 72)

    server = StageBServer(pk, ring, ct, ctp, evk)
    trace = server.traced_evaluation()
    st = server.wire_statement(trace)
    wit = server.witness(trace)
    evil = client.encrypt(client.pk, 1234)
    st[W_U0], st[W_U1] = tuple(evil[0]), tuple(evil[1])
    ix = wire_index_lists()
    d0, d1 = ix["d0"], ix["d1"]
    side_mid = {s: dict(wit) for s in ("L", "R", "O")}
    side_mid["L"][d0] = ring.add(wit[d0], ring.sub(evil[0], trace["u"][0]))
    side_mid["L"][d1] = ring.add(wit[d1], ring.sub(evil[1], trace["u"][1]))
    proof = forge_proof(pk, st, side_mid)
    assert NineWireSession(vk, st).verify(proof) is False, \
        "client accepted a Stage B forgery from the public package"