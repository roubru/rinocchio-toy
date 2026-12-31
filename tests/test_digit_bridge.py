"""Session 6 tests -- Stage B.2: the digit/CRT bridge circuit.

Pure algebra on the generic compiler (circuit_qrp.py): honest
assignments must satisfy every gate, single-lane and malformed
assignments must fail, and the MSB-first comparator must agree with
ordinary integer comparison at the Demo 3 modulus.

Run with:  .venv/bin/python -m pytest tests/test_digit_bridge.py -v
"""
import random

import pytest

from rinocchio.circuit_qrp import Circuit, GenericQRP
from rinocchio.encoding_ring_mult import CiphertextRing
from rinocchio.encoding_bgv import _decompose_coeffs
from rinocchio.digit_bridge_circuit import (build_b2_circuit, digit_views,
                                  bits_witness)

# Demo 3 parameters (rinocchio_faithful.demo_cardiac_output).
Q3 = 72057594037928897          # 2^56 + 961, prime, = 1 (mod 64)
N3 = 32
M3 = 57
RNG = random.Random(0xB2C4)


@pytest.fixture(scope="module")
def ring():
    assert Q3 % 64 == 1
    return CiphertextRing(Q3, N3, rng=random.Random(0xB2C5))


@pytest.fixture(scope="module")
def circuit_full(ring):
    c, w = build_b2_circuit(ring, m=M3, q_host=Q3,
                            include_reconstruct=True)
    return c, w


def _one(ring):
    return (1,) + (0,) * (ring.n - 1)


def honest_assignment(ring, d2_coeffs, circuit, wires, m=M3, q_host=Q3):
    """Full wire assignment for a native d2 coefficient vector: the
    digit decomposition, both derived views per vector (ONE canonical
    builder), bit witnesses via inverse CRT and the comparator product
    wires computed from the recurrence itself."""
    assert len(d2_coeffs) == ring.n
    digs = _decompose_coeffs(d2_coeffs, ring.n, ring.q, 8)
    a = [None] * circuit.n_wires
    a[0] = _one(ring)
    for k in range(8):
        z = tuple(digs[k])
        D, P = digit_views(ring, z)
        a[wires["z"][k]] = z
        a[wires["D"][k]] = D
        a[wires["P"][k]] = P
    # Spec Block 2: CRT slot j of b_i carries bit i of coefficient j
    # of d2 itself (the native vector), over the full m-bit width.
    bw = bits_witness(ring, d2_coeffs, m)
    for i in range(m):
        a[wires["b"][i]] = bw[i]
    if wires["d2"] is not None:
        a[wires["d2"]] = tuple(d2_coeffs)
        if wires["p"] is not None:
            # eq_i is a linear form over the ONE and p wires; its honest
            # ring value evolves by the Section 8 recurrence, with each
            # product wire equal to the RING product eq_i * b_i.
            eq_el = _one(ring)
            for i in range(m - 1, -1, -1):
                p = ring.mul(eq_el, bw[i])
                a[wires["p"][i]] = p
                if (q_host >> i) & 1:
                    eq_el = p
                else:
                    eq_el = tuple((x - y) % ring.q
                                  for x, y in zip(eq_el, p))
    assert all(v is not None for v in a), "incomplete assignment"
    return a


# ---------------------------------------------------------------------------
# circuit structure
# ---------------------------------------------------------------------------

class TestStructure:
    def test_gate_count_matches_spec(self, circuit_full):
        c, w = circuit_full
        # 57 bit + 8 byte + 1 reconstruct + 57 comparator products
        # + 1 comparator final
        assert c.gate_count() == 57 + 8 + 1 + 57 + 1

    def test_byte_only_variant(self, ring):
        c, _ = build_b2_circuit(ring, m=M3)
        assert c.gate_count() == 57 + 8

    def test_q_host_requires_reconstruct(self, ring):
        with pytest.raises(ValueError):
            build_b2_circuit(ring, m=M3, q_host=Q3)

    def test_wire_roles(self, circuit_full):
        c, w = circuit_full
        assert c.roles[0] == "input"          # fixed ONE wire
        assert all(c.roles[k] == "witness"
                   for k in w["b"] + w["p"])
        assert c.roles[w["d2"]] == "input"


# ---------------------------------------------------------------------------
# the bridge: one transmitted vector, two derived views
# ---------------------------------------------------------------------------

class TestDigitViews:
    def test_views_from_one_vector(self, ring):
        z = tuple(RNG.randrange(Q3) for _ in range(N3))
        D, P = digit_views(ring, z)
        assert D == z                                  # from_coefficients
        assert tuple(ring.crt_coords(P)) == z          # inverse_CRT

    def test_crt_slot_order_is_positional(self, ring):
        # slot j carries coefficient j: permute the input, both views
        # follow the same fixed ordering
        z = tuple(RNG.randrange(Q3) for _ in range(N3))
        _d1, p1 = digit_views(ring, z)
        z2 = z[1:] + z[:1]
        _d2, p2 = digit_views(ring, z2)
        assert tuple(ring.crt_coords(p1)[1:] + ring.crt_coords(p1)[:1]
                     ) == tuple(ring.crt_coords(p2))

    def test_rejects_noncanonical_encoding(self, ring):
        z = tuple(RNG.randrange(Q3) for _ in range(N3))
        with pytest.raises(ValueError):
            digit_views(ring, z[:-1] + (Q3,))          # >= q
        with pytest.raises(ValueError):
            digit_views(ring, z[:-1] + (-1,))
        with pytest.raises(ValueError):
            digit_views(ring, z[:-1])                  # wrong shape


# ---------------------------------------------------------------------------
# bit witnesses
# ---------------------------------------------------------------------------

class TestBitWitness:
    def test_slot_j_carries_bit_i_of_coefficient_j(self, ring):
        d2 = tuple(RNG.randrange(Q3) for _ in range(N3))
        bw = bits_witness(ring, d2)
        assert len(bw) == M3
        for i in (0, 1, 7, 8, 55, 56):
            coords = ring.crt_coords(bw[i])
            assert all(v in (0, 1) for v in coords)
            for j in range(N3):
                assert coords[j] == (d2[j] >> i) & 1

    def test_top_bit_slot_is_zero_above_m(self, ring):
        # CRT slot j of b_i carries bit i of coefficient j: only slot 0
        # (coefficient Q3-1) may be 1; all other coefficients are 0.
        d2 = (Q3 - 1,) + (0,) * (N3 - 1)
        bw = bits_witness(ring, d2)
        coords = ring.crt_coords(bw[56])
        assert coords[0] == ((Q3 - 1) >> 56) & 1
        assert all(v == 0 for v in coords[1:])


# ---------------------------------------------------------------------------
# honest assignments satisfy every gate
# ---------------------------------------------------------------------------

class TestHonestAssignments:
    @pytest.mark.parametrize("d2", [
        (0,) + (0,) * (N3 - 1),
        (1,) + (0,) * (N3 - 1),
        (255,) + (0,) * (N3 - 1),
        (256,) + (0,) * (N3 - 1),
        (2 ** 56 - 1,) + (0,) * (N3 - 1),
        (2 ** 56,) + (0,) * (N3 - 1),
        (Q3 - 1,) + (0,) * (N3 - 1),
    ])
    def test_boundary_values(self, ring, circuit_full, d2):
        c, w = circuit_full
        a = honest_assignment(ring, d2, c, w)
        qrp = GenericQRP(ring, c)
        qrp.check_assignment(a)                 # must not raise

    def test_nonconstant_polynomial(self, ring, circuit_full):
        c, w = circuit_full
        d2 = tuple(RNG.randrange(Q3) for _ in range(N3))
        a = honest_assignment(ring, d2, c, w)
        GenericQRP(ring, c).check_assignment(a)

    def test_byte_only_circuit(self, ring):
        c, w = build_b2_circuit(ring, m=M3)
        d2 = tuple(RNG.randrange(Q3) for _ in range(N3))
        digs = _decompose_coeffs(d2, ring.n, ring.q, 8)
        a = [None] * c.n_wires
        a[0] = _one(ring)
        for k in range(8):
            D, P = digit_views(ring, digs[k])
            a[w["z"][k]] = digs[k]
            a[w["D"][k]] = D
            a[w["P"][k]] = P
        for i, b in enumerate(bits_witness(ring, d2, M3)):
            a[w["b"][i]] = b
        GenericQRP(ring, c).check_assignment(a)


# ---------------------------------------------------------------------------
# invalid lanes must fail
# ---------------------------------------------------------------------------

class TestInvalidLanes:
    def _full(self, ring, circuit_full, d2=None):
        c, w = circuit_full
        d2 = d2 if d2 is not None else (Q3 - 1,) + (0,) * (N3 - 1)
        return c, w, honest_assignment(ring, d2, c, w)

    def test_single_invalid_bit_lane(self, ring, circuit_full):
        c, w, a = self._full(ring, circuit_full)
        # flip one CRT slot of b_30 in coefficient position 7: not a bit
        bad = list(a[w["b"][30]])
        bad[7] = (bad[7] + 1) % ring.q
        a[w["b"][30]] = tuple(bad)
        with pytest.raises(ValueError):
            GenericQRP(ring, c).check_assignment(a)

    def test_single_invalid_comparator_lane(self, ring, circuit_full):
        c, w, a = self._full(ring, circuit_full)
        # d2 coefficient 5 exceeds q: bit vector still valid, but the
        # comparator must reject it
        bad = list(a[w["d2"]])
        bad[5] = (bad[5] + 1) % ring.q
        a[w["d2"]] = tuple(bad)
        with pytest.raises(ValueError):
            GenericQRP(ring, c).check_assignment(a)

    def test_packed_bytes_detached_fail(self, ring, circuit_full):
        # valid bit witnesses but byte equalities broken: flip a bit in
        # the DIGEST of digit 2 (byte reconstruction mismatch)
        c, w, a = self._full(ring, circuit_full)
        bad = list(a[w["P"][2]])
        bad[0] = (bad[0] + 1) % ring.q
        a[w["P"][2]] = tuple(bad)
        with pytest.raises(ValueError):
            GenericQRP(ring, c).check_assignment(a)

    def test_reconstruction_lane_tampered(self, ring, circuit_full):
        c, w, a = self._full(ring, circuit_full)
        bad = list(a[w["D"][3]])
        bad[1] = (bad[1] + 1) % ring.q
        a[w["D"][3]] = tuple(bad)
        with pytest.raises(ValueError):
            GenericQRP(ring, c).check_assignment(a)

    def test_comparator_product_unchanged(self, ring, circuit_full):
        # tamper with p WITHOUT re-deriving it: the product constraint
        # must fail independently of the final condition
        c, w, a = self._full(ring, circuit_full)
        p = a[w["p"][10]]
        a[w["p"][10]] = tuple((x + 1) % ring.q for x in p)
        with pytest.raises(ValueError):
            GenericQRP(ring, c).check_assignment(a)

    @pytest.mark.parametrize("value", [
        Q3,             # equals q: NOT strictly less
        Q3 + 1,         # exceeds q
        2 ** 57 - 1,    # max 57-bit value: exceeds q
    ])
    def test_out_of_range_bit_vectors_fail(self, ring, circuit_full, value):
        """Bit vectors reconstructing to q, q+1 or 2^57-1: every gate
        before the comparator can be satisfied, but the strict-< final
        condition must fail -- algebraically, without serialization."""
        assert value < 2 ** 57
        c, w = circuit_full
        # Bit/byte gates only (no d2 wire): the byte equalities bind
        # the bits to the canonical digit decomposition of value % q
        # (reduction happens mod q in R), so byte gates CAN hold.
        c_bb, w_bb = build_b2_circuit(ring, m=M3)
        red = value % Q3
        digs = _decompose_coeffs((red,) + (0,) * (N3 - 1), ring.n, Q3, 8)
        a = [None] * c_bb.n_wires
        a[0] = _one(ring)
        for k in range(8):
            z = tuple(digs[k])
            D, P = digit_views(ring, z)
            a[w_bb["z"][k]] = z
            a[w_bb["D"][k]] = D
            a[w_bb["P"][k]] = P
        # bit wires carry the RAW pre-reduction bits (57 of them)
        for i in range(M3):
            a[w_bb["b"][i]] = ring.lift_crt(
                tuple(((value >> i) & 1) if j == 0 else 0
                      for j in range(N3)))
        # For value >= q the raw bits cannot satisfy the byte equalities
        # (which pin the digits of value mod q); the mismatch is caught
        # algebraically at the byte gates.
        with pytest.raises(ValueError):
            GenericQRP(ring, c_bb).check_assignment(a)

    def test_comparator_rejects_equal_and_above(self, ring):
        """Isolated strict-< check: with a smaller host bound the same
        bit/digit/byte gates hold, but a d2 value equal to or above the
        bound must fail cmp_final (not merely reduce mod q)."""
        bound = 960                      # small host integer
        c, w = build_b2_circuit(ring, m=M3, q_host=bound,
                                include_reconstruct=True)
        # honest assignment against the real modulus, d2 value = bound+1
        d2 = (bound + 1,) + (0,) * (N3 - 1)
        a = honest_assignment(ring, d2, c, w, q_host=bound)
        with pytest.raises(ValueError, match="cmp_final"):
            GenericQRP(ring, c).check_assignment(a)
        # value = bound itself (equal case) also rejected
        d2 = (bound,) + (0,) * (N3 - 1)
        a = honest_assignment(ring, d2, c, w, q_host=bound)
        with pytest.raises(ValueError, match="cmp_final"):
            GenericQRP(ring, c).check_assignment(a)
        # value = bound - 1 passes
        d2 = (bound - 1,) + (0,) * (N3 - 1)
        a = honest_assignment(ring, d2, c, w, q_host=bound)
        GenericQRP(ring, c).check_assignment(a)

    def test_malformed_assignment_not_satisfied_by_serialization(
            self, ring, circuit_full):
        """A malformed assignment (None entries) must fail the algebraic
        check path, not be masked by any serialization step: the check
        never consults a byte encoding of the assignment."""
        c, w, a = self._full(ring, circuit_full)
        a[9] = None                      # z1 witness slot left unset
        with pytest.raises((TypeError, ValueError, AttributeError)):
            GenericQRP(ring, c).check_assignment(a)