"""Tests for encoding_bgv.BGVEncryption: asymmetric two-component BGV.

Run with:  python3 -m pytest test_bgv.py -v
"""

import os
import random

import pytest

from encoding_bgv import BGVParams, BGVEncryption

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
            assert bgv.decrypt(ct) == m, f"roundtrip failed for m={m}"

    def test_random_messages(self, bgv, keys):
        pk = keys["pk"]
        for _ in range(200):
            m = TRNG.randrange(256)
            ct = bgv.encrypt(pk, m)
            assert bgv.decrypt(ct) == m

    def test_plaintext_must_be_in_range(self, bgv, keys):
        pk = keys["pk"]
        with pytest.raises(AssertionError):
            bgv.encrypt(pk, 256)  # m >= t
        with pytest.raises(AssertionError):
            bgv.encrypt(pk, -1)


class TestKeyProperties:
    def test_sk_is_binary(self, keys):
        assert all(b in (0, 1) for b in keys["sk"])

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
        assert bgv.decrypt(ct) == 42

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
            assert bgv.decrypt(ct) == (m1 + m2) % 256

    def test_add_with_wrap(self, bgv, keys):
        pk = keys["pk"]
        for _ in range(100):
            m1, m2 = TRNG.randrange(200, 256), TRNG.randrange(200, 256)
            ct = bgv.add(bgv.encrypt(pk, m1), bgv.encrypt(pk, m2))
            assert bgv.decrypt(ct) == (m1 + m2) % 256

    def test_scalar_mult(self, bgv, keys):
        pk = keys["pk"]
        for _ in range(100):
            m = TRNG.randrange(128)  # keep k*m < 256 for k=2
            ct = bgv.scalar_mult(bgv.encrypt(pk, m), 2)
            assert bgv.decrypt(ct) == (2 * m) % 256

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
            assert bgv.decrypt(r) == expected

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
            assert abs(ci - exp) <= bound, f"noise exceeded bound: {ci} vs {exp}"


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
        with pytest.raises(AssertionError):
            BGVParams(t=256, q=128, n=32)

    def test_n_power_of_2(self):
        with pytest.raises(AssertionError):
            BGVParams(t=256, q=1 << 32, n=20)

    def test_defaults(self):
        p = BGVParams()
        assert p.t == 256
        assert p.q == 1 << 32
        assert p.n == 64
        assert p.f == "X^64 + 1"