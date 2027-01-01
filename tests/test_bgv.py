"""Tests for encoding_bgv.BGVEncryption: asymmetric two-component BGV.

Run with:  python3 -m pytest tests/test_bgv.py -v
"""

import os
import random

import pytest

from rinocchio.encoding_bgv import BGVParams, BGVEncryption

# True randomness for tests (OS CSPRNG, seeded from osurandom).
TRNG = random.Random(int.from_bytes(os.urandom(32), "big"))


@pytest.fixture
def params():
    return BGVParams(t=256, q=1 << 32, n=32)


@pytest.fixture
def bgv(params):
    return BGVEncryption(params)


@pytest.fixture
def keys(bgv):
    return bgv.keygen()


class TestRoundtrip:
    def test_all_messages(self, bgv, keys):
        pk = keys["pk"]
        for m in range(256):
            ct = bgv.encrypt(pk, m)
            assert bgv.decrypt(ct)[0] == m, f"roundtrip failed for m={m}"

    def test_random_messages(self, bgv, keys):
        pk = keys["pk"]
        for _ in range(200):
            m = TRNG.randrange(256)
            ct = bgv.encrypt(pk, m)
            assert bgv.decrypt(ct)[0] == m

    def test_plaintext_must_be_in_range(self, bgv, keys):
        pk = keys["pk"]
        with pytest.raises(ValueError):
            bgv.encrypt(pk, 256)  # m >= t
        with pytest.raises(ValueError):
            bgv.encrypt(pk, -1)

    def test_ring_element_messages(self, bgv, keys, params):
        """Messages are arbitrary plaintext RING elements: a full
        polynomial encrypts coefficient-wise and decrypts exactly."""
        pk = keys["pk"]
        m = [TRNG.randrange(256) for _ in range(params.n)]
        ct = bgv.encrypt(pk, m)
        assert list(bgv.decrypt(ct)) == m

    def test_ring_element_mixed_with_scalars(self, bgv, keys, params):
        """Homomorphic ops on a polynomial message behave coefficient-wise:
        Enc(m) + Enc(m0) decrypts to m with only the constant term bumped."""
        pk = keys["pk"]
        m = [0] * params.n
        m[0] = 5
        m[1] = 7
        ct = bgv.encrypt(pk, m)
        s = bgv.add(ct, bgv.encrypt(pk, 9))
        d = list(bgv.decrypt(s))
        assert d == [14, 7] + [0] * (params.n - 2)

    def test_ring_element_message_out_of_range(self, bgv, keys):
        pk = keys["pk"]
        bad = [0] * 32
        bad[0] = 256
        with pytest.raises(ValueError):
            bgv.encrypt(pk, bad)


class TestKeyProperties:
    def test_sk_is_ternary(self, keys):
        # ternary {-1, 0, 1}: the usual HE secret choice (review item 9)
        assert all(b in (-1, 0, 1) for b in keys["sk"])

    def test_pk_shape(self, keys, params):
        pk0, pk1 = keys["pk"]
        assert len(pk0) == params.n
        assert len(pk1) == params.n
        assert all(isinstance(x, int) and 0 <= x < params.q for x in pk0)
        assert all(isinstance(x, int) and 0 <= x < params.q for x in pk1)

    def test_asymmetric_encrypt_uses_pk_only(self, bgv, keys):
        """encrypt() takes only the public key; sk is not needed."""
        pk = keys["pk"]
        ct = bgv.encrypt(pk, 42)
        assert bgv.decrypt(ct)[0] == 42

    def test_different_keys_differ(self, bgv, params):
        k1 = bgv.keygen()
        k2 = BGVEncryption(params).keygen()
        assert k1["sk"] != k2["sk"]
        assert k1["pk"][0] != k2["pk"][0]


class TestHomomorphicOps:
    def test_add_no_wrap(self, bgv, keys):
        pk = keys["pk"]
        for _ in range(100):
            m1, m2 = TRNG.randrange(128), TRNG.randrange(128)
            ct = bgv.add(bgv.encrypt(pk, m1), bgv.encrypt(pk, m2))
            assert bgv.decrypt(ct)[0] == (m1 + m2) % 256

    def test_add_with_wrap(self, bgv, keys):
        pk = keys["pk"]
        for _ in range(100):
            m1, m2 = TRNG.randrange(200, 256), TRNG.randrange(200, 256)
            ct = bgv.add(bgv.encrypt(pk, m1), bgv.encrypt(pk, m2))
            assert bgv.decrypt(ct)[0] == (m1 + m2) % 256

    def test_scalar_mult(self, bgv, keys):
        pk = keys["pk"]
        for _ in range(100):
            m = TRNG.randrange(128)  # keep k*m < 256 for k=2
            ct = bgv.scalar_mult(bgv.encrypt(pk, m), 2)
            assert bgv.decrypt(ct)[0] == (2 * m) % 256

    def test_depth2_chain_sys_2_dia(self, bgv, keys):
        """Sys + 2*Dia pattern: 4 ciphertexts, depth-2 chain, no wrap."""
        pk = keys["pk"]
        for _ in range(200):
            sys0 = TRNG.randrange(64)
            dia0 = TRNG.randrange(64)
            cs = [bgv.encrypt(pk, sys0),
                  bgv.encrypt(pk, 0),
                  bgv.encrypt(pk, dia0),
                  bgv.encrypt(pk, 0)]
            r = bgv.add(bgv.add(cs[0], bgv.scalar_mult(cs[1], 2)),
                        bgv.add(cs[2], cs[3]))
            expected = (sys0 + 2 * 0 + dia0 + 0) % 256
            assert bgv.decrypt(r)[0] == expected

    def test_noise_budget_depth2(self, bgv, keys, params):
        """Depth-2 chain noise stays well within q/2."""
        pk = keys["pk"]
        bound = 128 * params.t * params.n  # hard noise bound
        for _ in range(200):
            ms = [TRNG.randrange(64) for _ in range(4)]
            cs = [bgv.encrypt(pk, m) for m in ms]
            r = bgv.add(bgv.add(cs[0], bgv.scalar_mult(cs[1], 2)),
                        bgv.add(cs[2], cs[3]))
            ci = bgv.centered_inner(r)
            exp = (ms[0] + 2 * ms[1] + ms[2] + ms[3]) % 256
            assert abs(ci[0] - exp) <= bound, f"noise exceeded: {ci[0]} vs {exp}"


@pytest.fixture
def mul_bgv():
    """Multiply-capable instance: larger q so the relinearization noise
    budget (n*B*t*64 plus the tensor terms) fits with margin."""
    return BGVEncryption(BGVParams(t=1 << 8, q=1 << 56, n=32))


@pytest.fixture
def mul_keys(mul_bgv):
    keys = mul_bgv.keygen()
    mul_bgv.relin_key()          # public switch key, needed by multiply
    return keys


class TestMultiplication:
    def test_relin_key_shape(self, mul_bgv, mul_keys):
        # relin_key() is idempotent; the fixture already generated it.
        evk = mul_bgv.relin_key()
        assert len(evk) == 8          # (2^56-1)//2^8 + 1 digit slots
        for a_k, b_k in evk:
            assert len(a_k) == mul_bgv.p.n
            assert len(b_k) == mul_bgv.p.n
            assert all(0 <= x < mul_bgv.p.q for x in a_k + b_k)

    def test_multiply_requires_relin_key(self, mul_bgv, keys):
        # A fresh instance with keygen() only: no switch key -> no multiply.
        pk = keys["pk"]
        with pytest.raises((RuntimeError, ValueError)):
            mul_bgv.multiply(mul_bgv.encrypt(pk, 2), mul_bgv.encrypt(pk, 3))

    def test_multiply_roundtrip(self, mul_bgv, mul_keys):
        pk = mul_keys["pk"]
        for _ in range(20):
            x, y = TRNG.randrange(256), TRNG.randrange(256)
            ct = mul_bgv.multiply(mul_bgv.encrypt(pk, x),
                                  mul_bgv.encrypt(pk, y))
            assert mul_bgv.decrypt(ct)[0] == x * y % 256

    def test_cardiac_output_case(self, mul_bgv, mul_keys):
        """SV = 70, HR = 72: product 5040 wraps to 176 mod 256."""
        pk = mul_keys["pk"]
        ct = mul_bgv.multiply(mul_bgv.encrypt(pk, 70),
                              mul_bgv.encrypt(pk, 72))
        assert mul_bgv.decrypt(ct)[0] == 5040 % 256

    def test_multiply_nonzero_coefficients_stay_zero(self, mul_bgv, mul_keys):
        """Only the constant term carries the product message."""
        pk = mul_keys["pk"]
        ct = mul_bgv.multiply(mul_bgv.encrypt(pk, 70),
                              mul_bgv.encrypt(pk, 72))
        d = mul_bgv.decrypt_all(ct)
        assert d[0] == 5040 % 256
        assert not any(d[1:])

    def test_multiply_noise_within_budget(self, mul_bgv, mul_keys):
        """Every centered coefficient of the product stays far below q/2
        (empirical check of the relinearization noise budget)."""
        pk = mul_keys["pk"]
        q2 = mul_bgv.p.q // 2
        for _ in range(10):
            x, y = TRNG.randrange(256), TRNG.randrange(256)
            ct = mul_bgv.multiply(mul_bgv.encrypt(pk, x),
                                  mul_bgv.encrypt(pk, y))
            ci = mul_bgv.centered_inner(ct)
            assert all(abs(v) < q2 for v in ci)

    def test_multiply_depth2_chain(self, mul_bgv, mul_keys):
        """(3 * 5) * 7: two chained multiplications stay exact."""
        pk = mul_keys["pk"]
        ct = mul_bgv.encrypt(pk, 3)
        ct = mul_bgv.multiply(ct, mul_bgv.encrypt(pk, 5))
        ct = mul_bgv.multiply(ct, mul_bgv.encrypt(pk, 7))
        assert mul_bgv.decrypt(ct)[0] == 105

    def test_multiply_valid_ciphertext(self, mul_bgv, mul_keys):
        pk = mul_keys["pk"]
        ct = mul_bgv.multiply(mul_bgv.encrypt(pk, 11),
                              mul_bgv.encrypt(pk, 13))
        assert mul_bgv.is_valid_ciphertext(ct)


class TestCiphertextValidity:
    def test_valid_ciphertext(self, bgv, keys):
        ct = bgv.encrypt(keys["pk"], 5)
        assert bgv.is_valid_ciphertext(ct)

    def test_wrong_length(self, bgv, params):
        bad = (tuple([0] * (params.n - 1)), tuple([0] * params.n))
        assert not bgv.is_valid_ciphertext(bad)

    def test_out_of_range(self, bgv, params):
        bad = (tuple([params.q] * params.n), tuple([0] * params.n))
        assert not bgv.is_valid_ciphertext(bad)

    def test_not_tuple(self, bgv):
        assert not bgv.is_valid_ciphertext("not a ciphertext")
        assert not bgv.is_valid_ciphertext(42)
        assert not bgv.is_valid_ciphertext(None)


class TestParams:
    def test_q_gt_t(self):
        with pytest.raises(ValueError):
            BGVParams(t=256, q=128, n=32)

    def test_n_power_of_2(self):
        with pytest.raises(ValueError):
            BGVParams(t=256, q=1 << 32, n=20)

    def test_defaults(self):
        p = BGVParams()
        assert p.t == 256
        assert p.q == 1 << 32
        assert p.n == 32
        assert p.f == "X^32 + 1"