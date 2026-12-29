"""Acceptance tests for the Stage-A ring-multiplication SNARK
(encoding_ring_mult.py): a genuine Rinocchio proof (Fig. 2) of raw BGV
ciphertext multiplication.

The central test drives the REAL two-layer flow: BGV-encrypt SV = 70 and
HR = 72 under a BGV key over the QRP ring modulus, have the keyless
"server" compute the tensor product and prove it, then have the client
verify the proof BEFORE decrypting the verified three-component
ciphertext to 5040.

Scope note: these are functional correctness and regression tests for
the toy, NOT a cryptographic security proof.  Empirical tamper
rejection below says nothing about worst-case soundness.
"""
import random

import pytest

from encoding_bgv import BGVParams, BGVEncryption
from encoding_regev import RegevParams
from encoding_ring_mult import (CiphertextRing, RingMultQRP, RingMultSetup,
                                RingMultProver, RingMultVerifier)

N = 32
# QB is BOTH the BGV ciphertext modulus and the QRP ring modulus.  The
# raw tensor product decrypts as d0 + d1*s + d2*s^2 whose centered
# coefficients reach ~t^2 * 64 * 64 * n ~ 2^47, so QB must exceed
# 2^48 by a safety margin -- a 28-bit QB (the SNARK's only need was an
# exceptional set) makes the BGV layer inexact.  56 bits is the smallest
# find_qb output that decrypts every plaintext pair in the suite.
QB = 72057594037928897           # prime, 1 (mod 64): Y^32 + 1 splits fully
# Q must cover the prover's deepest blinded combination: alpha * K * q^2
# with K ~ 128 (alpha drawn up to Q // (8*128*q^2) in Setup), hence ~2^190.
Q = (1 << 190) + 51              # outer Regev encoding modulus
T = 1 << 16                       # BGV plaintext modulus
SEED = 20261228


def _setup():
    rng = random.Random(SEED)
    ring = CiphertextRing(QB, N, rng=rng)
    params = RegevParams(q=QB, Q=Q, n=N, depth=2, sigma=1, lin_coeffs=QB)
    setup = RingMultSetup(ring, params, rng)
    return rng, setup


def _elt(v, n=N):
    return tuple(v if i == 0 else 0 for i in range(n))


def _bgv_pair(a, b):
    """Encrypt two scalars with the REAL BGV layer over the QRP ring."""
    bgv_p = BGVParams(t=T, q=QB, n=N)
    bgv = BGVEncryption(bgv_p)
    pk = bgv.keygen()["pk"]
    return bgv, pk, bgv.encrypt(pk, a), bgv.encrypt(pk, b)


@pytest.fixture(scope="module")
def stack():
    rng, setup = _setup()
    prover = RingMultProver(setup)
    verifier = RingMultVerifier(setup)
    return rng, setup, prover, verifier


def _honest_proof(prover, stack_rng, stack_setup):
    ring = stack_setup.ring
    a, b = stack_rng.randrange(1, QB), stack_rng.randrange(1, QB)
    ct = (_elt(a), _elt(stack_rng.randrange(QB)))
    ctp = (_elt(b), _elt(stack_rng.randrange(QB)))
    proof, d0, d1, d2 = prover.build_proof(ct, ctp)
    return ct, ctp, proof, d0, d1, d2


# ---------------------------------------------------------------------------
# Honest end-to-end: encrypted cardiac output, verified before decryption
# ---------------------------------------------------------------------------

def test_encrypted_cardiac_output_verifies_and_decrypts(stack):
    """Stage A acceptance: the untrusted server computes Enc(70) *
    Enc(72) and returns (d0, d1, d2) + proof; the client verifies the
    Rinocchio proof and only then decrypts to 5040."""
    rng, setup, prover, verifier = stack
    ring = setup.ring
    bgv, pk, c_sv, c_hr = _bgv_pair(70, 72)

    # Server: keyless raw tensor product + genuine Rinocchio proof.
    proof, d0, d1, d2 = prover.build_proof(c_sv, c_hr)

    # Client: verify FIRST, decrypt only a verified product.
    assert verifier.verify(c_sv, c_hr, d0, d1, d2, proof)
    sk = bgv.sk
    d0s = ring.mul(d0, sk)
    d1s = ring.mul(d1, sk)
    d2s = ring.mul(d2, ring.mul(sk, sk))   # negacyclic s^2
    q = ring.q
    # Decrypt: sum the three component products modulo QB and center the
    # result into (-QB/2, QB/2].  Centering AFTER the modular sum is the
    # correct order: the true centered value of d0 + d1*s + d2*s^2 has
    # coefficients of magnitude ~t^2 * 2^20 (here < 2^47), far inside
    # the QB/2 ~ 2^55 window, while centering each product separately
    # would add three ~QB/2 wraps.  The centered coefficients are
    # m + t*E: the constant coefficient is 5040 modulo T, the others are
    # pure noise multiples of T.
    total = ring.add(ring.add(d0, d1s), d2s)
    centered = [x - QB if x >= (QB + 1) // 2 else x for x in total]
    assert centered[0] % T == 5040
    assert all(x % T == 0 for x in centered[1:]), \
        "non-constant coefficients must be pure noise (multiples of T)"


@pytest.mark.parametrize("a,b", [(70, 72), (3, 11), (1000, 2048),
                                 (65535, 2), (12345, 54321)])
def test_multiple_random_plaintext_pairs(stack, a, b):
    rng, setup, prover, verifier = stack
    ring = setup.ring
    bgv, pk, c_a, c_b = _bgv_pair(a, b)
    proof, d0, d1, d2 = prover.build_proof(c_a, c_b)
    assert verifier.verify(c_a, c_b, d0, d1, d2, proof)
    sk = bgv.sk
    total = ring.add(ring.add(d0, ring.mul(d1, sk)),
                     ring.mul(d2, ring.mul(sk, sk)))
    centered = [x - QB if x >= (QB + 1) // 2 else x for x in total]
    assert centered[0] % T == (a * b) % T
    assert all(x % T == 0 for x in centered[1:])


def test_random_component_pairs_verify(stack):
    rng, setup, prover, verifier = stack
    for _ in range(5):
        ct, ctp, proof, d0, d1, d2 = _honest_proof(prover, rng, setup)
        assert verifier.verify(ct, ctp, d0, d1, d2, proof)


# ---------------------------------------------------------------------------
# Tamper rejection: inputs, outputs, proof elements, witness
# ---------------------------------------------------------------------------

def _tamper_tuple(tup):
    (a, c1) = tup[0]
    return ((tuple((x + 1) % Q for x in a), c1),) + tup[1:]


def test_tampered_input_ciphertext_rejected(stack):
    rng, setup, prover, verifier = stack
    ring = setup.ring
    ct, ctp, proof, d0, d1, d2 = _honest_proof(prover, rng, setup)
    bad_ct = (ring.add(ct[0], _elt(1)), ct[1])
    assert not verifier.verify(bad_ct, ctp, d0, d1, d2, proof)


@pytest.mark.parametrize("which", [0, 1, 2])
def test_tampered_output_component_rejected(stack, which):
    rng, setup, prover, verifier = stack
    ring = setup.ring
    ct, ctp, proof, d0, d1, d2 = _honest_proof(prover, rng, setup)
    ds = [ring.add(d, _elt(1)) for d in (d0, d1, d2)]
    tampered = list((d0, d1, d2))
    tampered[which] = ds[which]
    assert not verifier.verify(ct, ctp, tampered[0], tampered[1],
                               tampered[2], proof)


def test_tampered_nonconstant_coefficient_rejected(stack):
    rng, setup, prover, verifier = stack
    ring = setup.ring
    ct, ctp, proof, d0, d1, d2 = _honest_proof(prover, rng, setup)
    # add 1 at coefficient 5 (non-constant) of d1: the gate equation
    # c1*c0' = d1 - w fails at every coordinate.
    bad = list(d1)
    bad[5] = (bad[5] + 1) % QB
    assert not verifier.verify(ct, ctp, d0, d1, tuple(bad), proof)


@pytest.mark.parametrize("name",
                         ["L", "L_hat", "R", "R_hat", "O", "O_hat",
                          "D", "D_hat", "F", "F_hat"])
def test_tampered_proof_element_rejected(stack, name):
    rng, setup, prover, verifier = stack
    ct, ctp, proof, d0, d1, d2 = _honest_proof(prover, rng, setup)
    bad = dict(proof)
    bad[name] = _tamper_tuple(bad[name])
    assert not verifier.verify(ct, ctp, d0, d1, d2, bad)


def test_inconsistent_witness_rejected(stack):
    rng, setup, prover, verifier = stack
    ring = setup.ring
    ct = (_elt(70), _elt(3))
    ctp = (_elt(72), _elt(5))
    bad_w = ring.sample_unit()
    with pytest.raises(ValueError):
        prover.build_proof(ct, ctp, witness_w=bad_w)


# ---------------------------------------------------------------------------
# The polynomial relation the proof establishes: V W - Y = h T
# ---------------------------------------------------------------------------

def test_polynomial_divisibility_relation(stack):
    """For the honest witness the QRP relation V(s)W(s) - Y(s) = h(s)T(s)
    holds exactly: the per-coordinate quotient divides without
    remainder.  A wire tamper breaks divisibility (the quotient raises)."""
    rng, setup, prover, verifier = stack
    qrp = setup.qrp
    ring = setup.ring
    ct = (_elt(70), _elt(3))
    ctp = (_elt(72), _elt(5))
    d0, d1, d2 = prover.tensor_product(ct, ctp)
    w = ring.mul(ct[0], ctp[1])
    wires = (ct[0], ct[1], ctp[0], ctp[1], d0, d1, d2, w)
    wire_coords = [ring.crt_coords(x) for x in wires]
    # honest: quotients exist in every coordinate
    rows = [[wire_coords[k][c] for k in range(8)] for c in range(N)]
    assert qrp.check_wire_values(rows) is not None
    # bogus output wire: divisibility fails
    bad = [list(row) for row in rows]
    bad[7][4] = (bad[7][4] + 1) % QB      # perturb d0 in coord 7
    assert qrp.check_wire_values(bad) is None


def test_prover_holds_no_secret_keys(stack):
    """Structural keyless-prover check: the prover object exposes no
    secret key of either layer, and verification succeeds against the
    shared setup (the CRS), not any prover-held material."""
    rng, setup, prover, verifier = stack
    for attr in ("sk", "sk_enc", "s", "secret_key", "priv"):
        assert not hasattr(prover, attr), f"prover exposes {attr}"
    ct, ctp, proof, d0, d1, d2 = _honest_proof(prover, rng, setup)
    assert verifier.verify(ct, ctp, d0, d1, d2, proof)


def test_proof_structure(stack):
    """Fig. 2's proof, materialised: the five encoded elements
    (L, R, O, D, F) plus their alpha-blind hat twins (10 slot-tuples),
    each an n-slot Regev encoding carrying one (a, c1) pair per CRT
    coordinate."""
    rng, setup, prover, verifier = stack
    ct, ctp, proof, d0, d1, d2 = _honest_proof(prover, rng, setup)
    assert set(proof) == {"L", "L_hat", "R", "R_hat", "O", "O_hat",
                          "D", "D_hat", "F", "F_hat"}
    for el in proof.values():
        assert len(el) == N
        for slot in el:
            assert len(slot) == 2          # (a, c1) Regev pair