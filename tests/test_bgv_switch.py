"""Session 6 tests -- Stage B.1: the public BGV switch.

The public evaluators (tensor_product / relin_switch) take parameters
and the PUBLIC evaluation key only; the secret square stays in keygen.
These tests check the exact-integer unsigned little-endian digit
convention at the Demo 3 parameters (n = 32, t = 2^16, q = 2^56 + 961,
base 256) with a fixed randomized key.

Run with:  .venv/bin/python -m pytest tests/test_bgv_switch.py -v
"""

import random

import pytest

from rinocchio.encoding_bgv import (BGVParams, BGVEncryption, relin_layout,
                              _decompose_coeffs)

# Demo 3 parameters (rinocchio_faithful.demo_cardiac_output).
T3 = 1 << 16
Q3 = 72057594037928897          # prime, 2^56 + 961, = 1 (mod 64)
N3 = 32
RNG = random.Random(0xB6A5)     # test-only seeded randomness for inputs


def demo3_params():
    return BGVParams(t=T3, q=Q3, n=N3)


@pytest.fixture(scope="module")
def demo3():
    """One keygen + ONE randomized evaluation key, shared by the whole
    module: the same key must be reused across both evaluation runs."""
    bgv = BGVEncryption(demo3_params())
    pk = bgv.keygen()["pk"]
    evk = bgv.relin_key()       # base 256 (default)
    return bgv, pk, evk


def _rand_poly(mod):
    return tuple(RNG.randrange(mod) for _ in range(N3))


class TestLayout:
    def test_demo3_layout(self):
        base, nd, m, covered = relin_layout(Q3, 8)
        assert (base, nd, m, covered) == (256, 8, 57, 64)

    def test_layout_matches_baseline_expression(self):
        for q in (1 << 32, Q3, (1 << 40) + 1):
            base, nd, _m, _c = relin_layout(q, 8)
            assert nd == (q - 1).bit_length() // 8 + 1

    def test_padding_slot_only_for_some_moduli(self):
        # Demo 3: 57 bits -> 7 full bytes + a one-bit top digit.
        _b, nd, m, _c = relin_layout(Q3, 8)
        assert nd == 8 and m == 57
        # A 32-bit modulus fits exactly in 4 bytes: no padding.
        _b, nd, m, cov = relin_layout(1 << 32, 8)
        assert nd == 5 and m == 32 and cov == 40


class TestDecomposition:
    """Exact integer reconstruction under the unsigned convention:
    _center(x, q) % q in [0, q), least-significant byte first."""

    @pytest.mark.parametrize("x", [0, 1, 255, 256, 2 ** 56 - 1,
                                   2 ** 56, Q3 - 2, Q3 - 1])
    def test_boundary_reconstructions(self, demo3, x):
        coeffs = (x,) + (0,) * (N3 - 1)
        digs = _decompose_coeffs(coeffs, N3, Q3, 8)
        assert len(digs) == 8
        recon = sum(digs[k][0] * 256 ** k for k in range(8))
        assert recon == x % Q3
        assert all(0 <= dg < 256 for vec in digs for dg in vec)

    def test_residue_convention_is_unsigned_not_centered(self, demo3):
        # A residue in the upper half: digits are the UNSIGNED bytes of
        # x mod q, NOT of the centered value x - q.
        x = Q3 - 1
        digs = _decompose_coeffs((x,) + (0,) * (N3 - 1), N3, Q3, 8)
        assert digs[6][0] == (x >> 48) & 0xFF
        assert digs[7][0] == x >> 56          # one-bit top digit = 1

    def test_random_and_nonconstant(self, demo3):
        bgv, _pk, evk = demo3
        for _ in range(20):
            coeffs = _rand_poly(Q3)
            digs = bgv._decompose(coeffs)
            for i in range(N3):
                v = coeffs[i] - Q3 if coeffs[i] >= (Q3 + 1) // 2 else coeffs[i]
                v %= Q3
                assert sum(digs[k][i] * 256 ** k for k in range(8)) == v

    def test_padding_slots_stay_zero(self, demo3):
        # Demo 3 covers 64 bits > 57: slot 7 has at most one bit, and no
        # coefficient can exceed q-1 < 2^57.
        bgv, _pk, _evk = demo3
        for _ in range(5):
            digs = bgv._decompose(_rand_poly(Q3))
            assert all(dv < 2 for dv in digs[7])


class TestPublicEvaluation:
    def test_public_evaluators_need_no_secret(self, demo3):
        bgv, pk, evk = demo3
        c1 = bgv.encrypt(pk, 3)
        c2 = bgv.encrypt(pk, 5)
        # Class-level call with parameters + public key only.
        d0, d1, d2 = BGVEncryption.tensor_product(c1, c2, N3, Q3)
        out = BGVEncryption.relin_switch(d0, d1, d2, evk, N3, Q3, 8)
        assert bgv.decrypt_all(out) == bgv.decrypt_all(bgv.multiply(c1, c2))

    def test_same_key_exact_pair(self, demo3):
        """The instance multiply and the public evaluators must produce
        the EXACT same ciphertext under the SAME randomized evk."""
        bgv, pk, evk = demo3
        m1 = _rand_poly(T3)
        m2 = _rand_poly(T3)
        c1 = bgv.encrypt(pk, m1)
        c2 = bgv.encrypt(pk, m2)
        via_instance = bgv.multiply(c1, c2)
        d0, d1, d2 = BGVEncryption.tensor_product(c1, c2, N3, Q3)
        via_public = BGVEncryption.relin_switch(d0, d1, d2, evk, N3, Q3, 8)
        assert via_public == via_instance

    def test_independent_switch_oracle_coefficientwise(self, demo3):
        """Pair output vs an independent switch oracle: recompute the
        switch from the digits with a separate Z_q negacyclic product
        implementation, coefficient for coefficient."""
        bgv, pk, evk = demo3
        c1 = bgv.encrypt(pk, 70)
        c2 = bgv.encrypt(pk, 72)
        got = bgv.multiply(c1, c2)
        d0, d1, d2 = BGVEncryption.tensor_product(c1, c2, N3, Q3)
        digs = _decompose_coeffs(d2, N3, Q3, 8)

        def oracle_pmul(f, g):
            # independent schoolbook negacyclic product
            acc = [0] * N3
            for i in range(N3):
                for j in range(N3):
                    k, s = i + j, f[i] * g[j]
                    if k < N3:
                        acc[k] = (acc[k] + s) % Q3
                    else:
                        acc[k - N3] = (acc[k - N3] - s) % Q3
            return acc

        c0o, c1o = list(d0), list(d1)
        for k in range(8):
            pa = oracle_pmul(digs[k], evk[k][0])
            pb = oracle_pmul(digs[k], evk[k][1])
            for i in range(N3):
                c0o[i] = (c0o[i] + pb[i]) % Q3
                c1o[i] = (c1o[i] - pa[i]) % Q3
        exp = (tuple(x % Q3 for x in c0o), tuple(x % Q3 for x in c1o))
        assert all(got[c][i] == exp[c][i]
                   for c in range(2) for i in range(N3))

    def test_pair_and_triple_decrypt_to_same_plaintext(self, demo3):
        """Full-polynomial decryption: the relinearized pair and the
        raw tensor triple must decrypt (all n coefficients, centered)
        to the same plaintext polynomial -- noise may differ, the
        plaintext must not."""
        bgv, pk, evk = demo3
        m1 = _rand_poly(T3)
        m2 = _rand_poly(T3)
        c1 = bgv.encrypt(pk, m1)
        c2 = bgv.encrypt(pk, m2)
        pair = bgv.multiply(c1, c2)
        d0, d1, d2 = BGVEncryption.tensor_product(c1, c2, N3, Q3)
        s = bgv.sk
        s2 = bgv._pmul(s, s)
        one = (1,) + (0,) * (N3 - 1)
        triple = tuple((d0[i] + bgv._pmul(d1, s)[i]
                        + bgv._pmul(d2, s2)[i]) % Q3
                       for i in range(N3))

        def centered(v):
            return v - Q3 if v >= (Q3 + 1) // 2 else v

        # The HE product is the NEGACYCLIC plaintext product mod t
        # (_pmul returns the Z_q lift; center and reduce to Z_t).
        want = tuple(centered(x) % T3 for x in bgv._pmul(m1, m2))
        dec_pair = bgv.decrypt_all(pair)
        dec_triple = tuple(centered(triple[i]) % T3 for i in range(N3))
        assert dec_pair == want
        assert dec_triple == want
        # same-key check: recompute via the public evaluators with the
        # SAME randomized evk (fixture-scoped, never regenerated).
        via_public = BGVEncryption.relin_switch(d0, d1, d2, evk, N3, Q3, 8)
        assert via_public == pair

    def test_cardiac_output_case_full_polynomial(self, demo3):
        bgv, pk, _evk = demo3
        m1 = tuple((17 * i + 3) % T3 for i in range(N3))   # nonconstant
        m2 = tuple((29 * i + 11) % T3 for i in range(N3))
        pair = bgv.multiply(bgv.encrypt(pk, m1), bgv.encrypt(pk, m2))
        # The HE layer computes the NEGACYCLIC product of the plaintexts
        # (R_t = Z_t[X]/(X^n+1)); pointwise is only for scalar messages.
        want = tuple((x - Q3 if x >= (Q3 + 1) // 2 else x) % T3
                     for x in bgv._pmul(m1, m2))
        assert bgv.decrypt_all(pair) == want