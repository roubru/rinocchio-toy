"""Acceptance tests for the zero-knowledge MODE of the nine-element
Rinocchio proof (rinocchio/nine_wire_proof.py, paper Sec. 5.1
"Zero-knowledge" paragraph).

The blinded construction is checked against INDEPENDENTLY evaluated
expressions built only from PUBLIC circuit data (selector tables,
Lagrange basis, target polynomial T) plus the private key's decoding
material -- never the prover's code path.  Concretely, per ring
coordinate c, with the honest side polynomials V, W, Y (over every
wire), quotient H = (V*W - Y)/T and the full side-polynomial
evaluations at tau:

    blinded A/B/C plaintexts:
        a' = a + delta_v * r_v * T(tau)        (and analogously for
        b' = b + delta_w * r_w * T(tau),        B and C, each side's
        c' = c + delta_y * r_y * T(tau))        blinding rides in the
                                                CRS Tblind columns
    blinded quotient row (PLAINTEXT computation):
        H'(X) = H(X) + delta_v * W(X)
                  + delta_w * V(X)
                  + delta_v * delta_w * T(X) - delta_y
    so the verifier identity closes with T(tau) as a factor:
        (r_v V + a')(r_w W + b') - (r_y Y + c')
            = r_y * H'(tau) * T(tau)

Scope note: these are functional correctness and regression tests for
the toy, NOT a security proof -- the paper's ZK claim is computational
(Regev semantic security) against a designated verifier, and no test
here measures indistinguishability.
"""
import random
from types import SimpleNamespace

import pytest

from rinocchio.encoding_regev import RegevParams
from rinocchio.encoding_ring_mult import CiphertextRing, find_qb, poly_mul
from rinocchio.nine_wire_circuit import stage_a_circuit, three_side_circuit
from rinocchio.nine_wire_proof import (NineWireProver, NineWireSetup,
                             NineWireSession)

Q4 = find_qb(n=4, bits=20)
ENCQ = (1 << 80) + 27
N = 4
SEED = 20261229


def _params():
    return RegevParams(q=Q4, Q=ENCQ, n=N, depth=3, sigma=1,
                       lin_coeffs=Q4)


def _el(ring, *co):
    return ring.crt_coords(ring.lift_crt(co))


def _peval(coeffs, x, q):
    return sum(c * pow(x, i, q) for i, c in enumerate(coeffs)) % q


def _long_divide(num, den, q):
    """Monic-denominator long division; den's leading coefficient is 1."""
    rem = list(num)
    dh = len(rem) - len(den)
    h = [0] * (dh + 1)
    for i in range(dh, -1, -1):
        lead = rem[i + len(den) - 1] % q
        if lead == 0:
            continue
        h[i] = lead
        for j, tj in enumerate(den):
            rem[i + j] = (rem[i + j] - lead * tj) % q
    return h


def _stack_for(seed, circuit_factory, gate_count, wv_coords, wit_coords):
    rng = random.Random(seed)
    ring = CiphertextRing(q=Q4, n=N, rng=rng)
    gp = tuple(ring.sample_unit() for _ in range(gate_count))
    circuit = circuit_factory(ring, gp)
    setup = NineWireSetup(ring, circuit, _params(), rng, gate_points=gp)
    pk, vk = setup.public_key(), setup.verification_key()
    wv = {w: _el(ring, *co) for w, co in wv_coords.items()}
    wit = {w: _el(ring, *co) for w, co in wit_coords.items()}
    return SimpleNamespace(ring=ring, circuit=circuit, setup=setup,
                           pk=pk, vk=vk, wv=wv, wit=wit)


@pytest.fixture(scope="module")
def three():
    return _stack_for(
        SEED, three_side_circuit, 2,
        {0: (1, 0, 0, 0), 1: (3, 0, 0, 0), 2: (5, 0, 0, 0),
         3: (225, 0, 0, 0)},
        {4: (15, 0, 0, 0)})


@pytest.fixture(scope="module")
def stage_a():
    return _stack_for(
        SEED + 100, stage_a_circuit, 4,
        {0: (1, 0, 0, 0), 1: (2, 0, 0, 0), 2: (3, 0, 0, 0),
         3: (5, 0, 0, 0), 4: (7, 0, 0, 0), 5: (10, 0, 0, 0),
         6: (29, 0, 0, 0), 7: (21, 0, 0, 0)},
        {8: (14, 0, 0, 0)})


def _oracle_values(st, coords):
    """Independent per-coordinate honest side polys, quotient H, and
    the r-scaled T evaluations, from PUBLIC data only."""
    ring, circuit = st.ring, st.circuit
    pk, vk = st.pk, st.vk
    q = ring.q
    out = []
    for c in range(N):
        tau_c = ring.eval_at(vk.tau, c)
        V, W, Y = ([0] * circuit.n_gates for _ in range(3))
        for g in range(circuit.n_gates):
            Vg = Wg = Yg = 0
            for k in range(circuit.n_wires):
                ak = coords[k][c] % q
                if not ak:
                    continue
                Vg = (Vg + ak * circuit.sel_value("L", k, g)) % q
                Wg = (Wg + ak * circuit.sel_value("R", k, g)) % q
                Yg = (Yg + ak * circuit.sel_value("O", k, g)) % q
            for i, co in enumerate(pk.interp.basis[c][g]):
                V[i] = (V[i] + Vg * co) % q
                W[i] = (W[i] + Wg * co) % q
                Y[i] = (Y[i] + Yg * co) % q
        VW = poly_mul(V, W, q)
        P = [((VW[i] if i < len(VW) else 0)
              - (Y[i] if i < len(Y) else 0)) % q
             for i in range(max(len(VW), len(Y)))]
        h = _long_divide(P, pk.interp.target[c], q)
        rv = ring.eval_at(vk.r_v, c)
        rw = ring.eval_at(vk.r_w, c)
        ry = ring.eval_at(vk.r_y, c)
        t_tau = vk.target_at_tau[c]
        assert (rv * rw) % q == ry, "r_y must be r_v * r_w"
        out.append({"V": V, "W": W, "Y": Y, "H": h,
                    "V_tau": _peval(V, tau_c, q),
                    "W_tau": _peval(W, tau_c, q),
                    "Y_tau": _peval(Y, tau_c, q),
                    "H_tau": _peval(h, tau_c, q),
                    "rv": rv, "rw": rw, "ry": ry, "t_tau": t_tau})
    return out


# --- 1. ZK proofs verify, on both circuits ---------------------------

def test_zk_proof_verifies_three_side(three):
    st = three
    proof = NineWireProver(st.pk).build_proof(st.wv, st.wit,
                                              zero_knowledge=True)
    assert NineWireSession(st.vk, st.wv).verify(proof) is True


def test_zk_proof_verifies_stage_a(stage_a):
    st = stage_a
    proof = NineWireProver(st.pk).build_proof(st.wv, st.wit,
                                              zero_knowledge=True)
    assert NineWireSession(st.vk, st.wv).verify(proof) is True


# --- 2. Randomization: two ZK proofs of the SAME statement differ ---

def test_zk_proofs_are_randomized(three):
    st = three
    pr = NineWireProver(st.pk)
    p1 = pr.build_proof(st.wv, st.wit, zero_knowledge=True)
    p2 = pr.build_proof(st.wv, st.wit, zero_knowledge=True)
    assert p1 != p2
    # and each one still verifies
    assert NineWireSession(st.vk, st.wv).verify(p1) is True
    assert NineWireSession(st.vk, st.wv).verify(p2) is True


def test_zk_proof_differs_from_honest(three):
    st = three
    pr = NineWireProver(st.pk)
    honest = pr.build_proof(st.wv, st.wit)
    blinded = pr.build_proof(st.wv, st.wit, zero_knowledge=True)
    assert honest != blinded


# --- 3. The blinded plaintexts match the independent formula ---------

def _coords(st, coords_source):
    return {w: list(st.pk.crt_coords(el))
            for w, el in coords_source.items()}


def test_blinded_side_plaintexts(three, monkeypatch):
    """Decoded A', B', C' must equal the honest mid values plus
    delta_side * r_side * T(tau), with the deltas forced to known
    values."""
    st = three
    forced = {"L": [5, 7, 11, 13], "R": [17, 19, 23, 29],
              "O": [31, 37, 41, 43]}
    monkeypatch.setattr(NineWireProver, "_draw_zk_deltas",
                        lambda self: forced)
    pr = NineWireProver(st.pk)
    coords = _coords(st, {**st.wv, **st.wit})
    oracle = _oracle_values(st, coords)
    proof = pr.build_proof(st.wv, st.wit, zero_knowledge=True)
    vk, ring = st.vk, st.ring
    q = ring.q
    dec = {name: [vk.enc.decode(proof[name][c]) for c in range(N)]
           for name in ("A", "B", "C", "D")}
    for c in range(N):
        o = oracle[c]
        # honest mid plaintexts: sum over mid wires of coord * r_side
        # * sel_k(tau) -- public selector data, no prover code
        def mid(side, r):
            # honest mid plaintext: sum over mid wires of
            # coord_k * r_side * sel_k(tau)
            return sum(coords[k][c] * r * vk.interp.selector_eval(
                side, k, c, ring.eval_at(vk.tau, c))
                for k in st.circuit.mid_wires) % q
        r_side = {"A": o["rv"], "B": o["rw"], "C": o["ry"]}
        side = {"A": "L", "B": "R", "C": "O"}
        for name in ("A", "B", "C"):
            expected = (mid(side[name], r_side[name])
                        + forced[side[name]][c] * r_side[name]
                        * o["t_tau"]) % q
            assert dec[name][c] == expected, f"{name} coord {c}"
        # D: the blinded PLAINTEXT quotient row evaluated at tau
        dv, dw, dy = (forced["L"][c], forced["R"][c], forced["O"][c])
        Tc = st.pk.interp.target[c]
        deg = max(len(o["V"]), len(o["W"]), len(Tc))
        acc = [(dv * (o["W"][i] if i < len(o["W"]) else 0)
                + dw * (o["V"][i] if i < len(o["V"]) else 0)
                + dv * dw * (Tc[i] if i < len(Tc) else 0)) % q
               for i in range(deg)]
        acc[0] = (acc[0] - dy) % q
        h_prime = [((o["H"][i] if i < len(o["H"]) else 0) + acc[i]) % q
                   for i in range(deg)]
        expected_d = _peval(h_prime, ring.eval_at(vk.tau, c), q)
        assert dec["D"][c] == expected_d, f"D coord {c}"


def test_zk_verifier_identity_closes(three):
    """The verifier's scaled-quotient identity, checked with oracle
    values: (r_v V_io + a')(r_w W_io + b') - (r_y Y_io + c') must
    equal r_y * H'(tau) * T(tau) -- i.e. the blinded residual keeps
    its T(tau) factor (the paper's divisibility claim)."""
    st = three
    forced = {"L": [1, 2, 3, 4], "R": [5, 6, 7, 8], "O": [9, 10, 11, 12]}
    pr = NineWireProver(st.pk)
    coords = _coords(st, {**st.wv, **st.wit})
    oracle = _oracle_values(st, coords)
    q = st.ring.q
    for c in range(N):
        o = oracle[c]
        dv, dw, dy = forced["L"][c], forced["R"][c], forced["O"][c]
        rv, rw, ry, t = o["rv"], o["rw"], o["ry"], o["t_tau"]
        # paper's blinding on the FULL side polys; the r-scaling
        # cancels per coordinate because r_y = r_v * r_w
        lhs = ((rv * o["V_tau"] + dv * rv * t % q)
               * (rw * o["W_tau"] + dw * rw * t % q) % q
               - ry * (o["Y_tau"] + dy * t % q)) % q
        Tc = st.pk.interp.target[c]
        deg = max(len(o["V"]), len(o["W"]), len(Tc))
        acc = [(dv * (o["W"][i] if i < len(o["W"]) else 0)
                + dw * (o["V"][i] if i < len(o["V"]) else 0)
                + dv * dw * (Tc[i] if i < len(Tc) else 0)) % q
               for i in range(deg)]
        acc[0] = (acc[0] - dy) % q
        h_prime = [((o["H"][i] if i < len(o["H"]) else 0) + acc[i]) % q
                   for i in range(deg)]
        rhs = ry * _peval(h_prime, ring_tau := st.ring.eval_at(
            st.vk.tau, c), q) % q * t % q
        assert lhs == rhs, f"coord {c}"


# --- 4. Hats and the span equation stay consistent under blinding ----

def test_zk_hats_and_span(three):
    st = three
    proof = NineWireProver(st.pk).build_proof(st.wv, st.wit,
                                              zero_knowledge=True)
    vk = st.vk
    dec = {name: [vk.enc.decode(proof[name][c]) for c in range(N)]
           for name in ("A", "A_hat", "B", "B_hat", "C", "C_hat",
                        "D", "D_hat", "F")}
    for c in range(N):
        for name, alpha in (("A", vk.alpha_v_coords), ("B", vk.alpha_w_coords),
                            ("C", vk.alpha_y_coords), ("D", vk.alpha_h_coords)):
            assert dec[name + "_hat"][c] == alpha[c] * dec[name][c] % Q4
        span = (dec["A"][c] + dec["B"][c] + dec["C"][c]) % Q4
        assert dec["F"][c] == vk.beta_coords[c] * span % Q4


# --- 5. Zero deltas reproduce the honest proof -----------------------

def test_zero_deltas_reproduce_honest(three, monkeypatch):
    """The blinding map is the identity at delta = 0: every blinded
    plaintext must coincide with the honest one."""
    st = three
    monkeypatch.setattr(NineWireProver, "_draw_zk_deltas",
                        lambda self: {"L": [0] * N, "R": [0] * N,
                                      "O": [0] * N})
    pr = NineWireProver(st.pk)
    honest = pr.build_proof(st.wv, st.wit)
    blinded = pr.build_proof(st.wv, st.wit, zero_knowledge=True)
    for name in ("A", "A_hat", "B", "B_hat", "C", "C_hat", "D", "D_hat",
                 "F"):
        assert blinded[name] == honest[name], f"{name} differs at delta=0"


# --- 6. Wrong statement still rejected under ZK ----------------------

def test_zk_proof_rejects_wrong_statement(three):
    st = three
    proof = NineWireProver(st.pk).build_proof(st.wv, st.wit,
                                              zero_knowledge=True)
    bad_wv = dict(st.wv)
    bad_wv[3] = _el(st.ring, 226, 0, 0, 0)   # wrong public output
    assert NineWireSession(st.vk, bad_wv).verify(proof) is False