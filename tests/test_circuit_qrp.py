"""Focused unit tests for the generic circuit QRP (circuit_qrp.py).

Pure algebra: no encoding, no BGV.  Circuits of different gate counts
(g = 1, 2, 4) plus an irregular multi-wire circuit are checked against
direct coefficient-level evaluation, independently of the verification
machinery that later consumes these selectors.
"""
import random

import pytest

from rinocchio.circuit_qrp import (Circuit, GenericQRP, poly_divmod,
                         stage_a_tensor_circuit)
from rinocchio.encoding_ring_mult import CiphertextRing

N = 32
SEED = 20261229


def _is_zero_poly(poly):
    """A polynomial with tuple/list/scalar coefficients is zero iff all
    entries are zero."""
    for coef in poly:
        if isinstance(coef, (tuple, list)):
            if any(v for v in coef):
                return False
        elif coef:
            return False
    return True


def _one(ring):
    """Value of the constant-ONE wire: the ring identity 1 in the
    coefficient basis, so ring.mul(l, ONE) == l for every wire value."""
    return (1,) + (0,) * (ring.n - 1)


@pytest.fixture(scope="module")
def ring():
    # small prime with q = 1 (mod 64) so Y^32 + 1 splits fully over F_q
    q = 449
    assert q % 64 == 1
    from rinocchio.encoding_ring_mult import is_prime
    assert is_prime(q)
    return CiphertextRing(q, N, rng=random.Random(SEED))


def _rnd_ring(ring, nonzero=False):
    while True:
        el = tuple(ring.rng.randrange(ring.q) for _ in range(N))
        if nonzero or any(el):
            return el


def _check_qrp_relation(qrp, a):
    """Independent oracle: evaluate V, W, Y at every gate point by
    direct sparse-form evaluation, rebuild P by coefficient-level
    multiplication, divide by T, and compare with the quotient path."""
    ring = qrp.ring
    q = ring.q
    qrp.check_assignment(a)
    rows = qrp.assignment_rows(a)
    # V(r_j), W(r_j), Y(r_j) must equal the gate rows: selectors
    # interpolate form coefficients per wire and _combine reassembles
    # with the negacyclic ring product, so check the combined polynomials
    # against the rows directly.
    def ev_rx(rx, x):
        acc = (0,) * N
        for coef in reversed(rx):
            acc = tuple((u * x + v) % q for u, v in zip(acc, coef))
        return acc

    sel = qrp.wire_selectors(a)
    V = qrp._combine(sel, a, 0)
    W = qrp._combine(sel, a, 1)
    Y = qrp._combine(sel, a, 2)
    for j, rj in enumerate(qrp.points):
        assert ev_rx(V, rj) == rows[j][0]
        assert ev_rx(W, rj) == rows[j][1]
        assert ev_rx(Y, rj) == rows[j][2]
    # P coefficients equal the coefficient-level V*W - Y (ring product)
    P, (V2, W2, Y2) = qrp.build_p(a)
    assert (V2, W2, Y2) == (V, W, Y)
    prod = [None] * (len(V) + len(W) - 1)
    for i in range(len(prod)):
        prod[i] = (0,) * N
    for i, vi in enumerate(V):
        for j2, wj in enumerate(W):
            term = ring.mul(vi, wj)
            prod[i + j2] = tuple((x + y) % q
                                 for x, y in zip(prod[i + j2], term))
    for i in range(len(prod)):
        expect = tuple(
            (prod[i][c] - (Y[i][c] if i < len(Y) else 0)) % q
            for c in range(N))
        pc = P[i] if i < len(P) else (0,) * N
        assert tuple(pc) == expect
    # division: P == H*T + rem exactly, coefficient by coefficient
    H, rem, P2, _ = qrp.quotient(a)
    assert P2 == P
    assert _is_zero_poly(rem)
    assert _ht_rem_equals_P(H, rem, P, qrp)


def _ht_rem_equals_P(H, rem, P, qrp):
    q = qrp.ring.q
    N_ = qrp.ring.n
    for c in range(N_):
        acc = [0] * (len(H) + len(qrp.T) - 1)
        for i in range(len(H)):
            hi = H[i][c]
            if hi:
                for j2 in range(len(qrp.T)):
                    acc[i + j2] = (acc[i + j2] + hi * qrp.T[j2]) % q
        for i in range(len(rem)):
            acc[i] = (acc[i] + rem[i][c]) % q
        for i in range(len(acc)):
            pc = P[i][c] if i < len(P) else 0
            if acc[i] % q != pc % q:
                return False
    return True


# ---------------------------------------------------------------------------
# g = 1: one multiplication gate y = x * x'
# ---------------------------------------------------------------------------

def test_single_gate(ring):
    c = Circuit(ring, "one-gate")
    x = c.add_wire("input", "x")
    xp = c.add_wire("input", "xp")
    y = c.add_wire("output", "y")
    one = _one(ring)
    c.add_gate("mul", {x: one}, {xp: one}, {y: one})
    qrp = GenericQRP(ring, c)
    assert qrp.g == 1
    one = _one(ring)
    x, xp = _rnd_ring(ring, True), _rnd_ring(ring, True)
    # a[0] = ONE, a[x] = x, a[xp] = xp, a[y] = x*xp
    # wire ids: ONE=0, x=1, xp=2, y=3
    a = [None] * c.n_wires
    a[0], a[1], a[2] = one, x, xp
    a[3] = ring.mul(x, xp)
    qrp.check_assignment(a)
    H, rem, P, (V, W, Y) = qrp.quotient(a)
    assert _is_zero_poly(rem), "honest witness: zero remainder"
    assert len(P) <= 1, "g = 1: deg P <= 0, P must be constant"


def test_single_gate_rejects_bad_witness(ring):
    c = stage_a_tensor_circuit(ring)
    qrp = GenericQRP(ring, c)
    a = _stage_a_assignment(ring, bad=True)
    with pytest.raises(ValueError):
        qrp.check_assignment(a)


# ---------------------------------------------------------------------------
# g = 2: output side is a linear combination (wire reuse)
# ---------------------------------------------------------------------------

def test_two_gates_linear_output_side(ring):
    c = Circuit(ring, "two-gate")
    x = c.add_wire("input", "x")
    w = c.add_wire("witness", "w")
    y = c.add_wire("output", "y")
    one = _one(ring)
    n1 = (ring.q - 1,) * N
    c.add_gate("mul1", {x: one}, {x: one}, {w: one})       # w = x*x
    # lin: (w + x) * ONE = y  (the ONE wire pins the linear side; the
    # coefficient on the ONE wire is the ring identity 1*(1,...,1))
    c.add_gate("lin", {w: one, x: one}, {0: one}, {y: one})
    qrp = GenericQRP(ring, c)
    assert qrp.g == 2
    x = _rnd_ring(ring, True)
    wv = ring.mul(x, x)                  # honest witness w = x^2
    # wire ids: ONE=0, x=1, w=2, y=3
    a = [None] * c.n_wires
    a[0], a[1] = one, x
    a[2] = wv
    a[3] = tuple((u + v) % ring.q for u, v in zip(wv, x))  # y = w+x
    qrp.check_assignment(a)
    H, rem, P, _ = qrp.quotient(a)
    assert _is_zero_poly(rem)
    _check_qrp_relation(qrp, a)


# ---------------------------------------------------------------------------
# g = 4: the Stage A tensor fixture
# ---------------------------------------------------------------------------

def _stage_a_assignment(ring, bad=False, seed_off=0):
    n = ring.n
    one = _one(ring)
    c0 = _rnd_ring(ring, True)
    c1 = _rnd_ring(ring, True)
    c0p = _rnd_ring(ring, True)
    c1p = _rnd_ring(ring, True)
    d0 = ring.mul(c0, c0p)
    d2 = ring.mul(c1, c1p)
    w = ring.mul(c0, c1p)
    d1 = tuple((x + y) % ring.q
               for x, y in zip(ring.mul(c1, c0p), w))
    if bad:
        d0 = tuple((x + 1) % ring.q for x in d0)
    # creation order: ONE(0), c0(1), c1(2), c0p(3), c1p(4),
    #                 d0(5), d1(6), d2(7), w(8)
    return [one, c0, c1, c0p, c1p, d0, d1, d2, w]


def test_stage_a_four_gates(ring):
    c = stage_a_tensor_circuit(ring)
    assert c.gate_count() == 4
    assert c.input_wires() == [0, 1, 2, 3, 4]
    assert c.output_wires() == [5, 6, 7]
    assert c.witness_wires() == [8]
    qrp = GenericQRP(ring, c)
    assert qrp.g == 4
    # T = X (X-1) (X-2) (X-3) = X^4 - 6X^3 + 11X^2 - 6X (mod q)
    q = ring.q
    expect = [-0 % q, 6 * -1 % q, 11, -6, 1]
    expect = [0, (-6) % q, 11 % q, (-6) % q, 1]
    assert qrp.T == expect
    a = _stage_a_assignment(ring)
    qrp.check_assignment(a)
    H, rem, P, _ = qrp.quotient(a)
    assert _is_zero_poly(rem), "honest tensor: P divisible by T"
    assert len(H) <= qrp.g - 1
    _check_qrp_relation(qrp, a)


def test_stage_a_tampered_d1_fails(ring):
    c = stage_a_tensor_circuit(ring)
    qrp = GenericQRP(ring, c)
    a = _stage_a_assignment(ring)
    a[6] = tuple((x + 1) % ring.q for x in a[6])
    with pytest.raises(ValueError):
        qrp.check_assignment(a)


def test_stage_a_reusable_with_extension(ring):
    """Stage B reuse hook: the same tensor subcircuit gains extra
    constraints without touching the original four."""
    def extend(c):
        one = _one(ring)
        z = c.add_wire("witness", "z")
        c.add_gate("extra", {z: one}, {z: one}, {z: one})
    c = stage_a_tensor_circuit(ring, include_switch_blocks=extend)
    assert c.gate_count() == 5
    assert c.witness_wires() == [8, 9]


# ---------------------------------------------------------------------------
# irregular circuit: many wires, reuse, zero witness, linear equalities
# ---------------------------------------------------------------------------

def test_irregular_circuit(ring):
    c = Circuit(ring, "irregular")
    ws = [c.add_wire("witness", f"w{i}") for i in range(3)]
    xs = [c.add_wire("input", f"x{i}") for i in range(3)]
    ys = [c.add_wire("output", f"y{i}") for i in range(2)]
    one = _one(ring)
    n1 = (ring.q - 1,) + (0,) * (ring.n - 1)   # -ONE
    # w0 = x0*x0, w1 = w0*x1 (wire reuse), w2 = 0 (ZERO witness)
    c.add_gate("g0", {xs[0]: one}, {xs[0]: one}, {ws[0]: one})
    c.add_gate("g1", {ws[0]: one}, {xs[1]: one}, {ws[1]: one})
    zero = (0,) * ring.n
    c.add_gate("g2", {ws[2]: one}, {xs[2]: one}, {ws[2]: one})
    # linear: y0 = x0 + w1 + w2 (three-term form, ZERO wire reused),
    # encoded as the equality -y0 + x0 + w1 + w2 = 0
    c.add_linear("lin0", {xs[0]: one, ws[1]: one, ws[2]: one,
                          ys[0]: n1})
    # gate with negated output: x1 * x2 = y1, then y1 + 1 = 0 style
    c.add_gate("g3", {xs[1]: one}, {xs[2]: one}, {ys[1]: one})
    qrp = GenericQRP(ring, c)
    x0 = _rnd_ring(ring, True)
    x1 = _rnd_ring(ring, True)
    x2 = _rnd_ring(ring, True)
    w0 = ring.mul(x0, x0)
    w1 = ring.mul(w0, x1)
    w2 = zero                                  # zero witness wire
    y0 = tuple((u + v + z) % ring.q for u, v, z in
               zip(x0, w1, w2))                # y0 = x0 + w1 + w2
    y1 = ring.mul(x1, x2)
    # creation order: ONE(0), w0(1), w1(2), w2(3), x0(4), x1(5),
    #                 x2(6), y0(7), y1(8)
    a = [one, w0, w1, w2, x0, x1, x2, y0, y1]
    qrp.check_assignment(a)
    H, rem, P, _ = qrp.quotient(a)
    assert _is_zero_poly(rem)
    _check_qrp_relation(qrp, a)


# ---------------------------------------------------------------------------
# poly_divmod edge cases and power columns
# ---------------------------------------------------------------------------

def _mul_linear(f, r, q):
    """Multiply polynomial f by (X - r), coefficients low-to-high."""
    out = [0] * (len(f) + 1)
    for i, c in enumerate(f):
        out[i + 1] = (out[i + 1] + c) % q
        out[i] = (out[i] - c * r) % q
    return out


def test_divmod_edge_cases(ring):
    q = ring.q
    # monic target of degree 4: (X)(X-1)(X-2)(X-3)
    T = [1]
    for r in range(4):
        T = _mul_linear(T, -r % q, q)
    # zero polynomial
    quot, rem = poly_divmod([0] * 5, T, q)
    assert _is_zero_poly(rem)
    assert all(x == 0 for x in quot)
    # degree < deg T: remainder is the input itself
    f = [3, 4]
    quot, rem = poly_divmod(f, T, q)
    assert rem == f and all(x == 0 for x in quot)
    # exact division round trip: H*T + 0 == P
    H = [7, 2]
    P = [0] * (len(H) + len(T) - 1)
    for i, h in enumerate(H):
        for j, t in enumerate(T):
            P[i + j] = (P[i + j] + h * t) % q
    quot, rem = poly_divmod(P, T, q)
    assert _is_zero_poly(rem)
    assert quot == H


def test_power_columns_and_tau(ring):
    c = stage_a_tensor_circuit(ring)
    qrp = GenericQRP(ring, c)
    # The ordinary quotient bound is derived: deg(V*W - Y) <= 2*(g-1)
    # and deg T = g, so a nonzero quotient has degree <= g - 2 (the
    # circuit_qrp.GenericQRP contract).
    assert qrp.max_h_degree == max(qrp.g - 2, 0)
    assert qrp.n_powers == qrp.max_h_degree + 2
    x = qrp.tau(rng=random.Random(7))
    assert x not in qrp.points
    assert qrp.T_at(x) != 0, "T(tau) must be a unit (scalar != any root)"
    evals = qrp.power_column_evals(x)
    assert evals[0] == 1 and evals[1] == x % ring.q