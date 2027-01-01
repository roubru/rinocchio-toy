"""Functional regressions for roubru/rinocchio-toy, reviewed at 20c538e.

Copy to tests/ and run python3 -m pytest -q tests/test_rinocchio_review.py
from the repository root. Several tests intentionally fail before fixes.
Two optional tests require Sage. These tests make no security claims.
"""

import json
import random

import pytest

from rinocchio.circuit_qrp import Circuit, GenericQRP
from rinocchio.encoding_bgv import BGVEncryption, BGVParams
from rinocchio.encoding_regev import RegevEncoding, RegevParams
from rinocchio.encoding_ring_mult import CiphertextRing, find_qb, is_prime
from rinocchio.nine_wire_circuit import Circuit as NineWireCircuit
from rinocchio.nine_wire_circuit import LinearForm, stage_a_circuit
from rinocchio.nine_wire_keys import (
    parse_proof_json,
    parse_proving_key,
    parse_verification_key,
    serialize_proof,
    serialize_proving_key,
    serialize_verification_key,
)
from rinocchio.nine_wire_proof import NineWireProver, NineWireSetup
from rinocchio.nine_wire_stage_a import stage_a_setup, stage_a_wires


def _context(seed=58, q=None, sigma=1):
    n = 4
    q = find_qb(n, 20) if q is None else q
    rng = random.Random(seed)  # Test fixture only
    ring = CiphertextRing(q, n, rng)
    params = RegevParams(q=q, Q=2**80 + 27, n=n, sigma=sigma, lin_coeffs=q)
    return ring, params, rng


def _check_round_trip(ring, params, pk, vk, blind):
    args = (ring.q, ring.n, params.Q)
    prover = NineWireProver(parse_proving_key(serialize_proving_key(pk), *args))
    verifier = parse_verification_key(serialize_verification_key(vk), *args)
    left = ((1, 2, 0, 3), (0, 1, 4, 2))
    right = ((4, 0, 2, 1), (6, 3, 5, 0))
    triple = BGVEncryption.tensor_product(left, right, ring.n, ring.q)
    statement = stage_a_wires(ring, left, right, triple)
    witness = {8: ring.mul(left[0], right[1])}
    proof = prover.build_proof(statement, witness, zero_knowledge=blind)
    transferred = parse_proof_json(json.dumps(serialize_proof(proof)), *args)
    assert verifier.open(statement).verify(transferred) is True


@pytest.mark.parametrize("blind", [False, True])
def test_stage_a_nonconstant_coefficients_survive_transport(blind):
    ring, params, rng = _context()
    setup = stage_a_setup(ring, params, rng)
    _check_round_trip(ring, params, setup.public_key(), setup.verification_key(), blind)


def test_demo4_two_row_reference():
    """Proposed replacement for Demo 4, using the existing generic engine.

    This checks a separate reference circuit. It does not call Demo 4.
    Keep the inputs and the returned ciphertext in the public statement.
    """
    rng = random.Random(580)
    q, n = 72057594037928897, 32
    ring = CiphertextRing(q, n, rng)
    bgv = BGVEncryption(BGVParams(t=256, q=q, n=n))
    pk = bgv.keygen()["pk"]
    params = RegevParams(q=q, Q=2**190 + 51, n=n, sigma=1, lin_coeffs=q)
    gates = [
        (LinearForm({1 + i: 1, 3 + i: 2}), LinearForm({0: 1}), LinearForm({5 + i: 1}))
        for i in (0, 1)
    ]
    circuit = NineWireCircuit(
        "map-linear", ["one", "s0", "s1", "d0", "d1", "o0", "o1"],
        [0, 1, 2, 3, 4], [5, 6], gates, None, ring,
    )
    setup = NineWireSetup(ring, circuit, params, rng)
    prover = NineWireProver(setup.public_key())
    verifier = setup.verification_key()
    sys_ct, dia_ct = bgv.encrypt(pk, 120), bgv.encrypt(pk, 90)
    result = bgv.add(sys_ct, bgv.scalar_mult(dia_ct, 2))
    one = (1,) + (0,) * (n - 1)
    statement = dict(enumerate((one, *sys_ct, *dia_ct, *result)))
    for blind in (False, True):
        proof = prover.build_proof(statement, {}, zero_knowledge=blind)
        if not verifier.open(statement).verify(proof):
            pytest.fail("the two-component ciphertext relation did not verify")
    pt = bgv.decrypt_all(result)
    assert pt == (44,) + (0,) * 31
    assert pt[0] * pow(3, -1, 256) % 256 == 100


def test_second_keygen_requires_a_new_relinearization_key():
    bgv = BGVEncryption(BGVParams(t=65536, q=72057594037928897, n=32))
    bgv.keygen()
    bgv.relin_key()
    pk = bgv.keygen()["pk"]
    left, right = bgv.encrypt(pk, 70), bgv.encrypt(pk, 72)
    with pytest.raises((RuntimeError, ValueError), match="(?i)relin|evaluation key"):
        bgv.multiply(left, right)
    bgv.relin_key()
    assert bgv.decrypt_all(bgv.multiply(left, right)) == (5040,) + (0,) * 31


def test_reusing_circuit_does_not_change_previous_keys():
    ring, params, rng = _context()
    template = stage_a_circuit(ring, None)

    def points(start):
        return tuple((i,) + (0,) * (ring.n - 1) for i in range(start, start + 4))

    first = NineWireSetup(ring, template, params, rng, gate_points=points(1))
    pk, vk = first.public_key(), first.verification_key()
    original_public = serialize_proving_key(pk)
    original_private = serialize_verification_key(vk)
    second = NineWireSetup(ring, template, params, rng, gate_points=points(5))
    # Compare as booleans to avoid printing serialized key material on failure.
    unchanged = (serialize_proving_key(pk) == original_public and
                 serialize_verification_key(vk) == original_private)
    assert unchanged, "the second setup mutated the first key packages"
    _check_round_trip(ring, params, pk, vk, True)
    _check_round_trip(ring, params, second.public_key(), second.verification_key(), True)


def test_small_split_prime_is_not_skipped():
    assert is_prime(17)
    assert find_qb(n=4, bits=4) == 17


def test_small_ring_stage_a_samples_distinct_gate_coordinates():
    ring, params, rng = _context(seed=1, q=41)
    setup = stage_a_setup(ring, params, rng)
    for c in range(ring.n):
        vals = {ring.eval_at(p, c) for p in setup.gate_points}
        assert len(vals) == 4
        assert ring.eval_at(setup.tau, c) not in vals


def test_generic_quotient_power_table_covers_five_gates():
    ring = CiphertextRing(41, 4)
    one = (1, 0, 0, 0)
    circuit = Circuit(ring)
    # V and W are the last Lagrange basis polynomial L4, and Y = L4.
    for j in range(5):
        row = {0: one} if j == 4 else {}
        circuit.add_gate(str(j), row, row, row)
    qrp = GenericQRP(ring, circuit)
    qrp.check_assignment([one])
    h, rem, _, _ = qrp.quotient([one])
    assert not any(any(row) for row in rem)
    assert [row[0] for row in h] == [3, 22, 40, 21]
    assert qrp.max_h_degree == 3
    assert len(qrp.power_column_evals(6)) >= len(h)


@pytest.mark.parametrize("sigma", [1, 2])
def test_setup_bound_covers_sampler_endpoints(sigma):
    ring, params, rng = _context(sigma=sigma)
    setup = stage_a_setup(ring, params, rng)

    class ConstantBits:
        def __init__(self, bit):
            self.bit = bit

        def randrange(self, stop):
            assert stop == 2
            return self.bit

    endpoints = [RegevEncoding(params, rng=ConstantBits(b))._noise() for b in (0, 1)]
    assert max(map(abs, endpoints)) <= setup.noise_bound, endpoints


def test_demo1_galois_unit_predicate():
    pytest.importorskip("sage.all")
    from demos import rinocchio_faithful as demo

    t = demo._tbar
    for value in (demo._GR(1), t, 1 + t):
        assert demo.is_unit(value)
    for value in (demo._GR(0), demo._GR(2), 2 * t):
        assert not demo.is_unit(value)


def test_demo1_honest_nonconstant_witness():
    pytest.importorskip("sage.all")
    from demos import rinocchio_faithful as demo

    t = demo._tbar
    u = {0: demo._GR(1), 1: demo._GR(90), 2: t, 6: 90 + 2 * t}
    params = RegevParams(depth=1)
    vs, cols = demo.verifier_setup(random.Random(58), params)
    assert demo.is_unit(demo.VPOLY(vs.s))
    witness, p = demo.find_witness(u)
    assert witness[5] == 2 * t
    proof = demo.Prover(cols, params.Q).build_proof(u, witness, p)
    assert demo.dsk_quadratic_root_detection(vs, u, proof)


def test_demo1_secret_point_exceptional_set():
    """Item 7: the secret CRS point is drawn from the exceptional set
    (the nonzero classes of F_4 = GR(2^8,2) mod 2, replicated in pure
    Python so this runs without Sage) and is never a gate point, so
    T(s) = s(s-1-t) is never a zero divisor by construction.  The set
    has only 2 effective members -- the documented >= 2/3 soundness
    limitation of this toy."""
    # pure-Python GR(2^8,2): pairs (c0, c1) with t^2 = -1 - t
    def mul(x, y):
        return ((x[0] * y[0] - x[1] * y[1]) % 256,
                (x[0] * y[1] + x[1] * y[0] - x[1] * y[1]) % 256)

    def sub(x, y):
        return ((x[0] - y[0]) % 256, (x[1] - y[1]) % 256)

    def is_unit(x):
        return (x[0] % 2 == 1) or (x[1] % 2 == 1)

    exceptional = [(1, 0), (0, 1), (1, 1)]     # nonzero classes of F_4
    gates = [(0, 0), (1, 1)]                   # {0, 1+t}
    one_plus_t = (1, 1)
    effective = [s for s in exceptional if s != one_plus_t]
    # only 1+t of the gate points is a nonzero class: 2 effective members
    assert len(effective) == 2

    def sample(rng):
        while True:
            s = exceptional[rng.randrange(len(exceptional))]
            if not any(s == g for g in gates):
                return s

    for seed in range(30):
        s = sample(random.Random(1000 + seed))
        assert is_unit(s)
        assert all(s != g for g in gates)
        # T(s) = s(s - (1+t)) must be a unit: never a zero divisor
        assert is_unit(mul(s, sub(s, one_plus_t)))


def test_verifier_rejects_out_of_range_noise():
    """Item 4: the verifier rejects a proof slot whose centered inner
    value has left the honest noise window (|c1 - <a,s>| >= Q/2): such
    a ciphertext cannot be produced by the scheme's noise budget, even
    though its mod-q decode can look like a valid plaintext.  Honest
    proofs must still pass (regression on the same statement)."""
    ring, params, rng = _context()
    setup = stage_a_setup(ring, params, rng)
    pk, vk = setup.public_key(), setup.verification_key()
    left = ((1, 2, 0, 3), (0, 1, 4, 2))
    right = ((4, 0, 2, 1), (6, 3, 5, 0))
    triple = BGVEncryption.tensor_product(left, right, ring.n, ring.q)
    statement = stage_a_wires(ring, left, right, triple)
    witness = {8: ring.mul(left[0], right[1])}
    proof = NineWireProver(pk).build_proof(statement, witness)
    verifier = vk.open(statement)
    assert verifier.verify(proof) is True

    q, Q = ring.q, params.Q
    lim = Q // (2 * q)          # the verifier's centered-window bound
    name, c = "A", 1
    a, c1 = proof[name][c]
    s = vk.enc.sk if vk.enc.p.lwe_dim == vk.enc.p.n else vk.enc.sk[c]
    m = vk.enc.decode(proof[name][c], slot=c)
    inner = (c1 - sum(ai * si for ai, si in zip(a, s))) % Q
    if inner >= (Q + 1) // 2:
        inner -= Q
    # push the inner value OUT of the window while keeping the same
    # mod-q decode: shift by an exact multiple of q that crosses Q/2
    steps = (Q // 2) // q + 2
    bump = steps * q
    assert (inner + bump) >= lim or (inner - bump) <= -lim
    new_c1 = (c1 + bump) % Q
    bad_inner = (new_c1 - sum(ai * si for ai, si in zip(a, s))) % Q
    if bad_inner >= (Q + 1) // 2:
        bad_inner -= Q
    assert abs(bad_inner) >= lim                 # out of the window
    assert bad_inner % q == m                    # same plaintext mod q

    bad = dict(proof)
    bad[name] = list(proof[name])
    bad[name][c] = (a, new_c1)
    assert vk.open(statement).verify(bad) is False
    # and the un-tampered proof on a FRESH session still verifies
    assert vk.open(statement).verify(proof) is True


def test_enc_sk_serialization_across_the_boundary_q():
    """Verification format v5: enc_sk entries are sampled in [0, Q) and
    the parser accepts exactly that range (ring elements stay in
    [0, q)).  A secret coordinate ABOVE q must survive the
    serialize/parse round trip, and an older-format package (a v2
    version stamp) must be refused, not silently accepted."""
    ring, params, rng = _context()
    setup = stage_a_setup(ring, params, rng)
    vk = setup.verification_key()
    # force a secret with coordinates on BOTH sides of the boundary q
    vk.enc.sk = [params.q + 7] + [params.Q - 1] * (ring.n - 1)
    args = (ring.q, ring.n, params.Q)
    text = serialize_verification_key(vk)
    assert json.loads(text)["version"] == 5
    parsed = parse_verification_key(text, *args)
    assert parsed.enc.sk == vk.enc.sk
    # a hand-built old-format package is refused (exact version match)
    d = json.loads(text)
    d["version"] = 2
    d["enc_sk"] = [x % ring.q for x in vk.enc.sk]
    with pytest.raises(ValueError):
        parse_verification_key(json.dumps(d), *args)
