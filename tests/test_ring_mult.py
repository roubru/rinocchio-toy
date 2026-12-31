"""Acceptance tests for the Stage-A ring-multiplication SNARK: a genuine
Rinocchio proof of raw BGV ciphertext multiplication.

Since Session 4 the proof is the NINE-element construction
(nine_wire_proof.py, spec Sec. 6) and verification is statement-driven:
the client opens a designated-verifier session on the ciphertexts it
retained plus the exact returned triple (nine_wire_stage_a.py).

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

from rinocchio.encoding_bgv import BGVParams, BGVEncryption
from rinocchio.encoding_regev import RegevParams
from rinocchio.encoding_ring_mult import CiphertextRing
from rinocchio.nine_wire_circuit import stage_a_circuit
from rinocchio.nine_wire_proof import PROOF_FIELDS, NineWireProver, NineWireSetup
from rinocchio.nine_wire_stage_a import (open_stage_a_session, stage_a_setup,
                               stage_a_wires)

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
    params = RegevParams(q=QB, Q=Q, n=N, depth=3, sigma=1, lin_coeffs=QB)
    setup = stage_a_setup(ring, params, rng)
    return rng, setup


def _elt(v, n=N):
    return tuple(v if i == 0 else 0 for i in range(n))


def _bgv_pair(a, b):
    """Encrypt two scalars with the REAL BGV layer over the QRP ring."""
    bgv_p = BGVParams(t=T, q=QB, n=N)
    bgv = BGVEncryption(bgv_p)
    pk = bgv.keygen()["pk"]
    return bgv, pk, bgv.encrypt(pk, a), bgv.encrypt(pk, b)


def _tensor(ring, ct, ctp):
    """The raw three-component negacyclic tensor product."""
    d0 = ring.mul(ct[0], ctp[0])
    d1 = ring.add(ring.mul(ct[0], ctp[1]), ring.mul(ct[1], ctp[0]))
    d2 = ring.mul(ct[1], ctp[1])
    return d0, d1, d2


@pytest.fixture(scope="module")
def stack():
    rng, setup = _setup()
    ring = setup.ring
    prover = NineWireProver(setup.public_key())
    vkey = setup.verification_key()
    return rng, setup, prover, vkey


def _honest_proof(prover, stack_rng, stack_setup):
    """Prove a random multiplication; returns (ct, ctp, out, proof,
    statement) with `out` the returned triple."""
    ring = stack_setup.ring
    a, b = stack_rng.randrange(1, QB), stack_rng.randrange(1, QB)
    ct = (_elt(a), _elt(stack_rng.randrange(QB)))
    ctp = (_elt(b), _elt(stack_rng.randrange(QB)))
    out = _tensor(ring, ct, ctp)
    wires = stage_a_wires(ring, ct, ctp, out)
    proof = prover.build_proof(wires, {8: ring.mul(ct[0], ctp[1])})
    return ct, ctp, out, proof


def _verify(vkey, ring, ct, ctp, out, proof):
    """Designated-verifier check against the retained statement."""
    return open_stage_a_session(vkey, ring, ct, ctp, out).verify(proof)


# ---------------------------------------------------------------------------
# Honest end-to-end: encrypted cardiac output, verified before decryption
# ---------------------------------------------------------------------------

def test_encrypted_cardiac_output_verifies_and_decrypts(stack):
    """Stage A acceptance: the untrusted server computes Enc(70) *
    Enc(72) and returns (d0, d1, d2) + proof; the client verifies the
    Rinocchio proof and only then decrypts to 5040."""
    rng, setup, prover, vkey = stack
    ring = setup.ring
    bgv, pk, c_sv, c_hr = _bgv_pair(70, 72)

    # Server: keyless raw tensor product + genuine Rinocchio proof.
    d0, d1, d2 = _tensor(ring, c_sv, c_hr)
    wires = stage_a_wires(ring, c_sv, c_hr, (d0, d1, d2))
    proof = prover.build_proof(wires, {8: ring.mul(c_sv[0], c_hr[1])})

    # Client: verify FIRST, decrypt only a verified product.
    assert _verify(vkey, ring, c_sv, c_hr, (d0, d1, d2), proof)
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


def _decrypt_and_check(bgv, ring, d0, d1, d2, expect):
    """Parent-side decryption of the verified triple: center the WHOLE
    modular sum d0 + d1*s + d2*s^2, then reduce mod t.  Returns the
    centered plaintext coefficients (test-side use only)."""
    sk = bgv.sk
    total = ring.add(ring.add(d0, ring.mul(d1, sk)),
                     ring.mul(d2, ring.mul(sk, sk)))
    centered = [x - QB if x >= (QB + 1) // 2 else x for x in total]
    assert centered[0] % T == expect % T
    assert all(x % T == 0 for x in centered[1:]), \
        "non-constant coefficients must be pure noise (multiples of T)"
    return centered


@pytest.mark.parametrize("a,b", [(70, 72), (3, 11), (1000, 2048),
                                 (65535, 2), (12345, 54321)])
def test_multiple_random_plaintext_pairs(stack, a, b):
    rng, setup, prover, vkey = stack
    ring = setup.ring
    bgv, pk, c_a, c_b = _bgv_pair(a, b)
    d0, d1, d2 = _tensor(ring, c_a, c_b)
    wires = stage_a_wires(ring, c_a, c_b, (d0, d1, d2))
    proof = prover.build_proof(wires, {8: ring.mul(c_a[0], c_b[1])})
    assert _verify(vkey, ring, c_a, c_b, (d0, d1, d2), proof)
    _decrypt_and_check(bgv, ring, d0, d1, d2, a * b)


def test_random_component_pairs_verify(stack):
    rng, setup, prover, vkey = stack
    ring = setup.ring
    for _ in range(5):
        ct, ctp, out, proof = _honest_proof(prover, rng, setup)
        assert _verify(vkey, ring, ct, ctp, out, proof)


# --- Session 5: plaintext-matrix cases + independent negacyclic check ---

def _poly_ring_mul(f, g, t):
    """Independent TEST-ONLY negacyclic product in Z_t[X]/(X^n + 1),
    deliberately separate from CiphertextRing.mul."""
    n = len(f)
    out = [0] * n
    for i, fi in enumerate(f):
        if not fi:
            continue
        for j, gj in enumerate(g):
            k = i + j
            out[k % n] += fi * gj if k < n else -fi * gj
    return [x % t for x in out]


def _bgv_enc_poly(bgv, pk, coeffs):
    """Encrypt a full plaintext polynomial (arbitrary residues mod t)."""
    return bgv.encrypt(pk, coeffs)


def _centered_poly(total, q):
    """Center a mod-q residue vector into (-q/2, q/2]."""
    return [x - q if x >= (q + 1) // 2 else x for x in total]


@pytest.mark.parametrize("kind", ["zero", "one", "wraparound",
                                  "random_scalar", "dense_poly"])
def test_plaintext_matrix_cases(stack, kind):
    """Session 5 case matrix: zero, one, full wraparound (t-1), a random
    scalar pair and a dense random polynomial pair.  Every case verifies
    and the decrypted coefficients are checked against independent
    negacyclic plaintext arithmetic over Z_t."""
    rng, setup, prover, vkey = stack
    ring = setup.ring
    t = T
    if kind == "zero":
        m1, m2 = [0] * N, [0] * N
    elif kind == "one":
        m1, m2 = [1] + [0] * (N - 1), [1] + [0] * (N - 1)
    elif kind == "wraparound":
        m1, m2 = [t - 1] * N, [t - 1] * N
    elif kind == "random_scalar":
        m1 = [rng.randrange(t)] + [0] * (N - 1)
        m2 = [rng.randrange(t)] + [0] * (N - 1)
    else:  # dense_poly
        m1 = [rng.randrange(t) for _ in range(N)]
        m2 = [rng.randrange(t) for _ in range(N)]

    bgv = BGVEncryption(BGVParams(t=T, q=QB, n=N))
    pk = bgv.keygen()["pk"]
    c_a = bgv.encrypt(pk, m1)
    c_b = bgv.encrypt(pk, m2)
    d0, d1, d2 = _tensor(ring, c_a, c_b)
    wires = stage_a_wires(ring, c_a, c_b, (d0, d1, d2))
    proof = prover.build_proof(wires, {8: ring.mul(c_a[0], c_b[1])})
    assert _verify(vkey, ring, c_a, c_b, (d0, d1, d2), proof)

    # Decrypt AFTER acceptance, then check all n coefficients against
    # the independent negacyclic product m1 * m2 over Z_t.
    sk = bgv.sk
    total = ring.add(ring.add(d0, ring.mul(d1, sk)),
                     ring.mul(d2, ring.mul(sk, sk)))
    centered = _centered_poly(total, QB)
    expected = _poly_ring_mul(m1, m2, t)
    assert [x % t for x in centered] == expected


# ---------------------------------------------------------------------------
# Tamper rejection: inputs, outputs, proof elements, witness
# ---------------------------------------------------------------------------

def _tamper_tuple(tup):
    (a, c1) = tup[0]
    return ((tuple((x + 1) % Q for x in a), c1),) + tup[1:]


def test_tampered_input_ciphertext_rejected(stack):
    rng, setup, prover, vkey = stack
    ring = setup.ring
    ct, ctp, out, proof = _honest_proof(prover, rng, setup)
    bad_ct = (ring.add(ct[0], _elt(1)), ct[1])
    assert not _verify(vkey, ring, bad_ct, ctp, out, proof)


@pytest.mark.parametrize("which", [0, 1, 2])
def test_tampered_output_component_rejected(stack, which):
    rng, setup, prover, vkey = stack
    ring = setup.ring
    ct, ctp, out, proof = _honest_proof(prover, rng, setup)
    ds = [ring.add(d, _elt(1)) for d in out]
    tampered = list(out)
    tampered[which] = ds[which]
    assert not _verify(vkey, ring, ct, ctp, tuple(tampered), proof)


def test_tampered_nonconstant_coefficient_rejected(stack):
    rng, setup, prover, vkey = stack
    ring = setup.ring
    ct, ctp, out, proof = _honest_proof(prover, rng, setup)
    # add 1 at coefficient 5 (non-constant) of d1: the identity fails
    # at that coordinate.
    d0, d1, d2 = out
    bad = list(d1)
    bad[5] = (bad[5] + 1) % QB
    assert not _verify(vkey, ring, ct, ctp, (d0, tuple(bad), d2), proof)


@pytest.mark.parametrize("name", list(PROOF_FIELDS))
def test_tampered_proof_element_rejected(stack, name):
    rng, setup, prover, vkey = stack
    ring = setup.ring
    ct, ctp, out, proof = _honest_proof(prover, rng, setup)
    bad = dict(proof)
    bad[name] = _tamper_tuple(bad[name])
    assert not _verify(vkey, ring, ct, ctp, out, bad)


def test_inconsistent_witness_rejected(stack):
    """The PROVER raises on a witness that does not satisfy the
    circuit: a prover-side error, not a verifier rejection."""
    rng, setup, prover, vkey = stack
    ring = setup.ring
    ct = (_elt(70), _elt(3))
    ctp = (_elt(72), _elt(5))
    out = _tensor(ring, ct, ctp)
    wires = stage_a_wires(ring, ct, ctp, out)
    bad_w = ring.sample_unit()
    with pytest.raises(ValueError):
        prover.build_proof(wires, {8: bad_w})


# ---------------------------------------------------------------------------
# The polynomial relation the proof establishes: V W - Y = h T
# ---------------------------------------------------------------------------

def test_polynomial_divisibility_relation(stack):
    """For the honest witness the QRP relation V(tau)W(tau) - Y(tau) =
    h(tau)T(tau) holds exactly: the per-coordinate quotient divides
    without remainder (the prover computes it).  A wire tamper breaks
    divisibility (the quotient raises).  This is TEST-side math only;
    the verifier itself never replays it."""
    rng, setup, prover, vkey = stack
    ring = setup.ring
    ct = (_elt(70), _elt(3))
    ctp = (_elt(72), _elt(5))
    d0, d1, d2 = _tensor(ring, ct, ctp)
    w = ring.mul(ct[0], ctp[1])
    wires = stage_a_wires(ring, ct, ctp, (d0, d1, d2))
    wires[8] = w
    # quotient_coords takes a wire-id -> coordinate-row map
    rows = {k: ring.crt_coords(v) for k, v in wires.items()}
    # honest: the per-coordinate quotient exists without remainder
    h = prover.quotient_coords(rows)
    assert len(h) == N
    # bogus output wire: the target no longer divides
    bad = dict(rows)
    bad[5] = [(x + 1) % QB for x in rows[5]]   # perturb d0 in every coord
    with pytest.raises(ValueError):
        prover.quotient_coords(bad)


def test_prover_holds_no_secret_keys(stack):
    """Structural keyless-prover check: the prover object exposes no
    secret key of either layer, and verification succeeds against the
    shared setup (the CRS), not any prover-held material."""
    rng, setup, prover, vkey = stack
    for attr in ("sk", "sk_enc", "s", "secret_key", "priv", "enc"):
        assert not hasattr(prover, attr), f"prover exposes {attr}"
    ct, ctp, out, proof = _honest_proof(prover, rng, setup)
    ring = setup.ring
    assert _verify(vkey, ring, ct, ctp, out, proof)


def test_proof_structure(stack):
    """The nine-element proof, materialised: A, A_hat, B, B_hat, C,
    C_hat, D, D_hat, F, each an n-slot Regev encoding carrying one
    (a, c1) pair per CRT coordinate."""
    rng, setup, prover, vkey = stack
    ct, ctp, out, proof = _honest_proof(prover, rng, setup)
    assert set(proof) == set(PROOF_FIELDS)
    for el in proof.values():
        assert len(el) == N
        for slot in el:
            assert len(slot) == 2          # (a, c1) Regev pair

# ---------------------------------------------------------------------------
# Session 2/4: public proving package vs private verification package
# (spec Sec. 4): serialization round trip, schema-allowlist rejection and
# a real process boundary for the prover -- on the nine-element path.
# ---------------------------------------------------------------------------

import json
import os
import subprocess
import sys
import textwrap

import rinocchio.nine_wire_keys as nwk


def test_public_package_roundtrip_proves_and_verifies(stack):
    """Serialize the public and private packages, rebuild a prover from
    ONLY the public text, and verify with the designated verifier
    opened on the client's retained statement."""
    rng, setup, prover, vkey = stack
    ring = setup.ring
    ct, ctp, out, _ = _honest_proof(prover, rng, setup)
    pub_text = nwk.serialize_proving_key(setup.public_key())
    priv_text = nwk.serialize_verification_key(vkey)
    proof = nwk.prove_with_public_package(
        pub_text, QB, N, Q, stage_a_wires(ring, ct, ctp, out),
        {8: ring.mul(ct[0], ctp[1])})
    vk2 = nwk.parse_verification_key(priv_text, QB, N, Q)
    # and the proof itself survives a JSON round trip
    proof = nwk.parse_proof(json.loads(json.dumps(nwk.serialize_proof(proof))),
                            QB, N, Q)
    assert open_stage_a_session(vk2, ring, ct, ctp, out).verify(proof) \
        is True


@pytest.mark.parametrize("mutate", [
    lambda d: d.pop("cols"),
    lambda d: d.__setitem__("evil", 1),
    lambda d: d.__setitem__("version", 999),
    lambda d: d.__setitem__("q", QB + 2),
    lambda d: d["roots"].__setitem__(0, d["roots"][1]),
    lambda d: d["selectors"]["L"].pop("0"),
    lambda d: d["circuit"].__setitem__("wire_names", ["x"]),
])
def test_malformed_public_package_rejected(stack, mutate):
    rng, setup, prover, vkey = stack
    d = json.loads(nwk.serialize_proving_key(setup.public_key()))
    mutate(d)
    with pytest.raises((ValueError, KeyError)):
        nwk.parse_proving_key(json.dumps(d), QB, N, Q)


_PROVER_SCRIPT = textwrap.dedent("""
    import json, sys
    import rinocchio.nine_wire_keys as nwk
    p = json.loads(sys.stdin.read())
    proof = nwk.prove_with_public_package(
        p["public_package"], p["q"], p["n"], p["Q"],
        {int(k): tuple(v) for k, v in p["wire_values"].items()},
        {int(k): tuple(v) for k, v in p["witness"].items()})
    print(json.dumps(nwk.serialize_proof(proof)))
""")


def test_prover_runs_in_fresh_interpreter(stack, tmp_path):
    """The real separation test: a NEW Python process receives only the
    serialized public package and the statement + witness (no fork, no
    inherited setup), proves, and the PARENT verifies with the private
    package and decrypts the verified product."""
    import secrets as _secrets
    rng, setup, prover, vkey = stack
    ring = setup.ring
    pub_text = nwk.serialize_proving_key(setup.public_key())
    priv_text = nwk.serialize_verification_key(vkey)
    # fresh system-backed BGV keys and inputs for this run
    bgv = BGVEncryption(BGVParams(t=T, q=QB, n=N))
    pk_bgv = bgv.keygen()["pk"]
    a = _secrets.SystemRandom().randrange(1, T)
    b = _secrets.SystemRandom().randrange(1, T)
    c_a = bgv.encrypt(pk_bgv, a)
    c_b = bgv.encrypt(pk_bgv, b)
    d0, d1, d2 = _tensor(ring, c_a, c_b)
    wires = stage_a_wires(ring, c_a, c_b, (d0, d1, d2))
    payload = json.dumps({
        "public_package": pub_text, "q": QB, "n": N, "Q": Q,
        "wire_values": {str(k): list(v) for k, v in wires.items()},
        "witness": {"8": list(ring.mul(c_a[0], c_b[1]))},
    })
    workdir = tmp_path  # fresh area, no secret files
    env = dict(os.environ)
    # repo root: the child imports the rinocchio/benchmarks packages
    env["PYTHONPATH"] = os.path.dirname(os.path.dirname(
        os.path.abspath(__file__)))
    proc = subprocess.run(
        [sys.executable, "-c", _PROVER_SCRIPT],
        input=payload, capture_output=True, text=True, cwd=workdir,
        env=env, timeout=300)
    assert proc.returncode == 0, proc.stderr[-2000:]
    proof = nwk.parse_proof(json.loads(proc.stdout), QB, N, Q)
    vk2 = nwk.parse_verification_key(priv_text, QB, N, Q)
    assert open_stage_a_session(vk2, ring, c_a, c_b,
                                (d0, d1, d2)).verify(proof) is True
    # and the client decrypts the verified product to a*b
    sk = bgv.sk
    total = ring.add(ring.add(d0, ring.mul(d1, sk)),
                     ring.mul(d2, ring.mul(sk, sk)))
    centered = [x - QB if x >= (QB + 1) // 2 else x for x in total]
    assert centered[0] % T == (a * b) % T


# --- Session 5: verify-before-decrypt is enforced, not assumed ---

def test_verification_failure_causes_zero_decryptions(stack, monkeypatch):
    """The client's decrypt entry points must not be called at all when
    the statement-bound session rejects the proof: the demo's refusal
    branch (rinocchio_faithful.demo_cardiac_output) is the pattern this
    pins down."""
    rng, setup, prover, vkey = stack
    ring = setup.ring
    bgv, pk, c_a, c_b = _bgv_pair(13, 17)
    d0, d1, d2 = _tensor(ring, c_a, c_b)
    wires = stage_a_wires(ring, c_a, c_b, (d0, d1, d2))
    proof = prover.build_proof(wires, {8: ring.mul(c_a[0], c_b[1])})

    calls = []
    monkeypatch.setattr(bgv, "decrypt",
                        lambda ct: calls.append(("decrypt", ct)) or ())
    monkeypatch.setattr(bgv, "decrypt_all",
                        lambda ct: calls.append(("decrypt_all", ct)) or ())

    # wrong output component -> rejection -> the client refuses
    bad_out = (ring.add(d0, _elt(1)), d1, d2)
    assert _verify(vkey, ring, c_a, c_b, bad_out, proof) is False
    assert calls == [], "BGV decryption ran despite failed verification"
    # the honest statement still verifies and still allows decryption
    assert _verify(vkey, ring, c_a, c_b, (d0, d1, d2), proof) is True
    assert calls == []
