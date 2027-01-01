"""Session 8 tests -- Stage B end-to-end integration and acceptance.

Covers spec Sec. 9 (Stage B.3): the ordinary BGV product compared
against the proved output OUTSIDE the verifier, acceptance over a
fresh interpreter that holds only the serialized public package, both
digit views recreated locally from one transmitted vector, the
message-case matrix, setup reuse, rejection of mismatched inputs
(changed data kept distinct from invalid witnesses), the
verify-before-decrypt gate under `python3 -O`, and an audit of the
verification path for inlined evaluator work.

Run with:  .venv/bin/python -m pytest tests/test_stage_b_integration.py -q
The two full-size cases are marked `slow`; `-m "not slow"` skips them.
"""
import json
import os
import random
import subprocess
import sys
import time
from types import SimpleNamespace

import pytest

from rinocchio.encoding_bgv import BGVEncryption, BGVParams, _decompose_coeffs, _pmul
from rinocchio.encoding_regev import RegevParams
from rinocchio.encoding_ring_mult import CiphertextRing
from rinocchio.nine_wire_proof import PROOF_FIELDS, NineWireSetup
from rinocchio.nine_wire_keys import (parse_circuit_identity, parse_proving_key,
                            serialize_proof, serialize_proving_key,
                            serialize_verification_key)
from rinocchio.stage_b_circuit import (StageBServer, build_stage_b_circuit,
                             open_stage_b_session,
                             stage_b_scalar_constraints,
                             to_nine_wire_circuit)
import rinocchio.stage_b_client as sbc

# Demo 3 parameters (rinocchio_faithful.demo_cardiac_output).
T3 = 1 << 16
Q3 = 72057594037928897          # prime, 2^56 + 961, = 1 (mod 64)
N3 = 32
M3 = 57
ENCQ = (1 << 190) + 51
SEED = 20261231
slow = pytest.mark.slow


@pytest.fixture(scope="module")
def ring():
    return CiphertextRing(Q3, N3, rng=random.Random(SEED + 1))


@pytest.fixture(scope="module")
def bgv():
    b = BGVEncryption(BGVParams(t=T3, q=Q3, n=N3))
    b.keygen()
    b.relin_key()
    return b


@pytest.fixture(scope="module")
def circuit(ring):
    c, wires = build_stage_b_circuit(ring, m=M3, q_host=Q3)
    return c, wires


def _setup_stack(ring, seed, gp_seed=None):
    """One circuit-specific setup (fresh gate points + CRS)."""
    rng = random.Random(seed)
    gates, _ix = stage_b_scalar_constraints(ring, m=M3, q_host=Q3)
    c9 = to_nine_wire_circuit(ring, gates)
    # shared ring-level sampler: pairwise unit differences per CRT
    # coordinate (plain per-coordinate sampling can collide for small q)
    gp = ring.sample_gate_points(c9.n_gates) if gp_seed is None else None
    params = RegevParams(q=Q3, Q=ENCQ, n=N3, depth=3, sigma=1,
                         lin_coeffs=Q3)
    setup = NineWireSetup(ring, c9, params, rng, gate_points=gp)
    return setup, c9


@pytest.fixture(scope="module")
def stack(ring):
    t0 = time.perf_counter()
    # deterministic gate points, so the compiled circuit -- and with it
    # the module-scoped `circuit` fixture -- agrees with this setup
    gates, _ix = stage_b_scalar_constraints(ring, m=M3, q_host=Q3)
    probe = to_nine_wire_circuit(ring, gates)
    gp = ring.sample_gate_points(probe.n_gates)
    setup, c9 = _setup_stack(ring, SEED, gp_seed=gp)
    bgv = BGVEncryption(BGVParams(t=T3, q=Q3, n=N3))
    bgv.keygen()
    evk = bgv.relin_key()
    return SimpleNamespace(setup=setup, c9=c9, pk=setup.public_key(),
                           vk=setup.verification_key(), bgv=bgv,
                           evk=evk, ring=ring,
                           seconds=time.perf_counter() - t0)


def _exec(ring, pk, bgv, evk, a=70, b=72):
    """One honest server execution: returns the ciphertexts, the
    server response and the server's wire statement as plain data.
    ONE traced evaluation serves the response, the witness and the
    diagnostic statement (same reuse the worker performs)."""
    ct = bgv.encrypt(bgv.pk, a)
    ctp = bgv.encrypt(bgv.pk, b)
    server = StageBServer(pk, ring, ct, ctp, evk)
    resp = server.response(with_trace=True)
    stmt = server.wire_statement(resp["trace"])
    return ct, ctp, resp, stmt


def _payload(stack, pub_text, ct, ctp, circuit_id, diagnostic=False):
    req = sbc.StageBClientRequest(pub_text, Q3, N3, ENCQ, M3, ct, ctp,
                                  stack.evk, circuit_id,
                                  diagnostic=diagnostic)
    return json.loads(req.to_json())


def _stmt_wire(stmt):
    """The server's wire statement as it travels: wire id -> list of
    n ring coefficients (JSON-safe, string keys)."""
    return {str(k): [int(x) for x in el]
            for k, el in sorted(stmt.items())}


def _response_dict(resp, stmt=None):
    """The server response as it would travel: JSON-safe, proof
    serialized, plus the server's wire statement (the client
    reconstructs the same statement locally and compares wire for
    wire)."""
    out = {"u": [list(resp["u"][0]), list(resp["u"][1])],
           "z": [list(z) for z in resp["z"]],
           "proof": serialize_proof(resp["proof"])}
    if stmt is not None:
        out["wire_statement"] = _stmt_wire(stmt)
    return out


def _accept(stack, ct, ctp, response, decryptor=None):
    return sbc.accept_stage_b(stack.vk, stack.ring, stack.bgv, ct, ctp,
                              stack.evk, response, decryptor)


def _decrypt_stage_a_triple(bgv, triple):
    """The existing Stage A triple decryption convention (the cardiac
    demo): sum the three component products d0 + d1*s + d2*s^2 modulo q
    FIRST, then center once -- centering each product separately would
    add three ~q/2 wraps.  Returns the full centered plaintext vector
    as residues mod t (all n coefficients)."""
    from rinocchio.encoding_bgv import _center
    q, t, sk = bgv.p.q, bgv.p.t, bgv.sk
    d0, d1, d2 = triple
    s2 = bgv._pmul(sk, sk)
    acc = [(x + y + z) % q for x, y, z in
           zip(d0, bgv._pmul(d1, sk), bgv._pmul(d2, s2))]
    centered = [x - q if x >= (q + 1) // 2 else x for x in acc]
    return tuple(x % t for x in centered)


# ---------------------------------------------------------------------------
# 1. Cross-process Stage B: fresh interpreter, public data only
# ---------------------------------------------------------------------------

@pytest.mark.slow
class TestCrossProcess:
    def test_fresh_interpreter_proves_and_parent_verifies(
            self, ring, stack, circuit, tmp_path):
        c, _w = circuit
        pub_text = serialize_proving_key(stack.pk)
        ct, ctp, resp, stmt = _exec(ring, stack.pk, stack.bgv,
                                    stack.evk)
        # the request carries the identity of the COMPILED proof
        # circuit from the client's OWN locally trusted setup
        payload = _payload(stack, pub_text, ct, ctp,
                           sbc.stage_b_circuit_id(stack.setup.circuit),
                           diagnostic=True)
        assert payload["public_package"] == pub_text
        env = dict(os.environ)
        # repo root: the child imports the rinocchio/benchmarks packages
        env["PYTHONPATH"] = os.path.dirname(os.path.dirname(
            os.path.abspath(__file__)))
        # a fresh temporary working area, no secret files
        workdir = tmp_path / "work"
        workdir.mkdir()
        assert sorted(os.listdir(workdir)) == []
        proc = subprocess.run(
            [sys.executable, "-m", "rinocchio.stage_b_client"],
            input=json.dumps(payload), capture_output=True, text=True,
            cwd=str(workdir), env=env, timeout=900)
        assert proc.returncode == 0, proc.stderr[-3000:]
        got = json.loads(proc.stdout)
        # the DIAGNOSTIC envelope: payload + transport metadata + the
        # diagnostic wire statement (opt-in, here explicitly on)
        assert set(got) == {"u", "z", "proof", "circuit_id",
                            "wire_statement"}
        # the server's wire statement travels as wire-id-keyed data
        # and equals the reference statement computed here
        assert got["wire_statement"] == _stmt_wire(stmt)
        # the parent verifies with its OWN ciphertexts and key
        out = _accept(stack, ct, ctp, got)
        assert out["accepted"] is True, out["reason"]
        assert out["decrypted"][0] == 70 * 72
        assert out["clean"] is True

    @pytest.mark.slow
    def test_normal_response_carries_no_diagnostic_statement(
            self, ring, stack, circuit, tmp_path):
        """Normal execution (no diagnostic flag) transmits ONLY the
        protocol payload and the required circuit-id metadata: the
        duplicate public wire statement stays home.  The client still
        accepts, because it reconstructs its own authoritative
        statement locally."""
        c, _w = circuit
        pub_text = serialize_proving_key(stack.pk)
        ct, ctp, resp, _stmt = _exec(ring, stack.pk, stack.bgv,
                                     stack.evk)
        payload = _payload(stack, pub_text, ct, ctp,
                           sbc.stage_b_circuit_id(stack.setup.circuit))
        assert payload["diagnostic"] is False
        env = dict(os.environ)
        # repo root: the child imports the rinocchio/benchmarks packages
        env["PYTHONPATH"] = os.path.dirname(os.path.dirname(
            os.path.abspath(__file__)))
        proc = subprocess.run(
            [sys.executable, "-m", "rinocchio.stage_b_client"],
            input=json.dumps(payload), capture_output=True, text=True,
            cwd=str(tmp_path), env=env, timeout=900)
        assert proc.returncode == 0, proc.stderr[-3000:]
        got = json.loads(proc.stdout)
        # the normal response envelope: exactly payload + transport id
        assert set(got) == {"u", "z", "proof", "circuit_id"}
        # the echoed identity is the client's own compiled identity
        assert got["circuit_id"] == sbc.stage_b_circuit_id(stack.setup.circuit)
        # acceptance succeeds without any diagnostic data: the client
        # builds its own authoritative statement from retained material
        out = _accept(stack, ct, ctp, got)
        assert out["accepted"] is True, out["reason"]
        assert out["decrypted"][0] == 70 * 72

    def test_two_digit_views_recreated_locally(self, ring, stack,
                                               circuit, tmp_path):
        """The single transmitted vector per digit yields BOTH ring
        views in the parent, and the statement binds them."""
        pub_text = serialize_proving_key(stack.pk)
        # the server response is produced BEFORE the subprocess run,
        # so the expensive proving happens once and outside it
        ct, ctp, resp, stmt = _exec(ring, stack.pk, stack.bgv,
                                    stack.evk)
        # diagnostic transmission is explicitly requested here
        payload = _payload(stack, pub_text, ct, ctp,
                           sbc.stage_b_circuit_id(stack.setup.circuit),
                           diagnostic=True)
        env = dict(os.environ)
        # repo root: the child imports the rinocchio/benchmarks packages
        env["PYTHONPATH"] = os.path.dirname(os.path.dirname(
            os.path.abspath(__file__)))
        proc = subprocess.run(
            [sys.executable, "-m", "rinocchio.stage_b_client"],
            input=json.dumps(payload), capture_output=True, text=True,
            cwd=str(tmp_path), env=env, timeout=900)
        assert proc.returncode == 0, proc.stderr[-3000:]
        got = json.loads(proc.stdout)
        z = got["z"]
        # exactly one vector per digit, n canonical field elements
        assert len(z) == 8 and all(len(v) == N3 for v in z)
        st = sbc.stage_b_statement(ring, ct, ctp, stack.evk, got["u"], z)
        ix = sbc.wire_index_lists()
        # the locally reconstructed statement agrees with the server's
        # wire statement wire for wire
        assert st == {int(k): tuple(v) for k, v in stmt.items()}
        for k in range(8):
            assert st[ix["z"][k]] == tuple(z[k])
            assert st[ix["D"][k]] == tuple(z[k])       # native view
            assert tuple(ring.crt_coords(st[ix["P"][k]])) == tuple(z[k])
        # the views are genuinely different ring elements for most
        # digits, so one vector cannot stand in for the other
        differ = sum(1 for k in range(8) if st[ix["D"][k]]
                     != st[ix["P"][k]])
        assert differ >= 6
        session = sbc.open_stage_b_client_session(
            stack.vk, ring, ct, ctp, stack.evk, got["u"], z)
        from rinocchio.nine_wire_keys import parse_proof
        assert session.verify(parse_proof(got["proof"], Q3, N3, ENCQ))

    def test_local_session_requires_derived_identifier(self, ring, stack):
        """LOCAL-parse path: a session may not be opened with a
        client-supplied circuit and no derived identifier (the
        identifier must come from the client's own compiled circuit);
        a matching (expected_id, circuit) pair is accepted."""
        ct = stack.bgv.encrypt(stack.bgv.pk, 70)
        ctp = stack.bgv.encrypt(stack.bgv.pk, 72)
        resp = StageBServer(stack.pk, ring, ct, ctp,
                            stack.evk).response(with_trace=True)
        own_id = sbc.stage_b_circuit_id(stack.setup.circuit)
        with pytest.raises(ValueError):
            sbc.open_stage_b_client_session(
                stack.vk, ring, ct, ctp, stack.evk,
                [list(resp["u"][0]), list(resp["u"][1])],
                [list(z) for z in resp["z"]],
                circuit=stack.setup.circuit)
        session = sbc.open_stage_b_client_session(
            stack.vk, ring, ct, ctp, stack.evk,
            [list(resp["u"][0]), list(resp["u"][1])],
            [list(z) for z in resp["z"]],
            circuit=stack.setup.circuit, expected_id=own_id)
        assert session is not None
        from rinocchio.nine_wire_circuit import stage_a_circuit
        other = stage_a_circuit(ring, None)
        other.gate_points = ring.sample_gate_points(other.n_gates)
        with pytest.raises(ValueError):
            sbc.open_stage_b_client_session(
                stack.vk, ring, ct, ctp, stack.evk,
                [list(resp["u"][0]), list(resp["u"][1])],
                [list(z) for z in resp["z"]],
                circuit=other, expected_id=own_id)


# ---------------------------------------------------------------------------
# 2. Ordinary product oracle, message cases, setup reuse
# ---------------------------------------------------------------------------

CASES = [
    ("cardiac", 70, 72),
    ("zero", 0, 72),
    ("one", 1, 5040 % T3),
    ("wraparound", (T3 - 1), (T3 - 1)),
    ("scalar7", 7, 11),
    ("scalar_big", 65535, 65535),
]


@pytest.mark.slow
class TestOrdinaryProduct:
    def test_pair_matches_ordinary_bgv_product(self, ring, stack):
        """The ordinary BGV product, computed independently of proof
        verification from the same inputs and the same evaluation key,
        equals the proved pair component by component."""
        ct = stack.bgv.encrypt(stack.bgv.pk, 70)
        ctp = stack.bgv.encrypt(stack.bgv.pk, 72)
        server = StageBServer(stack.pk, ring, ct, ctp, stack.evk)
        resp = server.response()
        ref = stack.bgv.multiply(ct, ctp)
        assert tuple(resp["u"][0]) == tuple(ref[0])
        assert tuple(resp["u"][1]) == tuple(ref[1])

    def test_traced_switch_matches_static_routine(self, ring, stack):
        ct = stack.bgv.encrypt(stack.bgv.pk, 70)
        ctp = stack.bgv.encrypt(stack.bgv.pk, 72)
        d0, d1, d2 = BGVEncryption.tensor_product(ct, ctp, N3, Q3)
        u0, u1 = BGVEncryption.relin_switch(d0, d1, d2, stack.evk, N3,
                                            Q3, 8)
        server = StageBServer(stack.pk, ring, ct, ctp, stack.evk)
        resp = server.response()
        assert tuple(resp["u"]) == (u0, u1)
        # and the auxiliary vectors are exactly the evaluator's digits
        assert [tuple(z) for z in resp["z"]] == \
            [tuple(d) for d in _decompose_coeffs(d2, N3, Q3, 8)]

    @pytest.mark.parametrize("name,a,b", CASES)
    def test_message_cases_accept_then_decrypt(self, ring, stack, name,
                                               a, b):
        # independent oracle computed BEFORE acceptance, from the
        # KNOWN plaintext inputs over ALL n coefficients of the
        # plaintext ring (acceptance itself decrypts nothing but the
        # returned pair, and only after verification)
        expected = (a * b % T3,) + (0,) * (N3 - 1)
        ct = stack.bgv.encrypt(stack.bgv.pk, a)
        ctp = stack.bgv.encrypt(stack.bgv.pk, b)
        server = StageBServer(stack.pk, ring, ct, ctp, stack.evk)
        resp = server.response()
        out = _accept(stack, ct, ctp, _response_dict(resp))
        assert out["accepted"] is True, (name, out["reason"])
        assert tuple(out["decrypted"]) == expected
        # scalar application check (separate from generic acceptance):
        # the cardiac cases carry a constant message, so the remaining
        # n-1 coefficients are all zero
        assert all(v == 0 for v in expected[1:]), name
        assert out["clean"] is True, name
        assert sbc.scalar_message_clean(out["decrypted"]) is True

    def test_ciphertext_oracle_outside_acceptance(self, ring, stack):
        """The independent ciphertext-decrypting oracle lives in the
        test infrastructure: it reproduces ALL n accepted plaintext
        coefficients, and production acceptance itself never decrypts
        the inputs."""
        a, b = 70, 72
        ct = stack.bgv.encrypt(stack.bgv.pk, a)
        ctp = stack.bgv.encrypt(stack.bgv.pk, b)
        server = StageBServer(stack.pk, ring, ct, ctp, stack.evk)
        resp = server.response()
        # the oracle runs OUTSIDE the acceptance call, on its own
        expected = sbc.bgv_expected_product(stack.bgv, ct, ctp)
        out = _accept(stack, ct, ctp, _response_dict(resp))
        assert out["accepted"] is True, out["reason"]
        assert tuple(out["decrypted"]) == expected

    def test_dense_and_sparse_polynomials(self, ring, stack):
        """Dense and sparse message polynomials: the accepted plaintext
        equals the full negacyclic product mod t over ALL n
        coefficients."""
        rng = random.Random(SEED + 7)
        dense = tuple(rng.randrange(T3) for _ in range(N3))
        sparse = tuple(1 if i in (0, 5, 17, 31) else 0 for i in range(N3))
        const = tuple(3 if i == 0 else 0 for i in range(N3))
        # (label, message m, constant-message flag): both message
        # polynomials here are inherently nonconstant except the
        # explicitly constant third case
        cases = (("dense", dense, False), ("sparse", sparse, False),
                 ("constant", const, True))
        for label, m, is_const in cases:
            ct = stack.bgv.encrypt(stack.bgv.pk, m)
            ctp = stack.bgv.encrypt(stack.bgv.pk, const)
            server = StageBServer(stack.pk, ring, ct, ctp, stack.evk)
            resp = server.response()
            out = _accept(stack, ct, ctp, _response_dict(resp))
            # independent oracle: the KNOWN message polynomials are
            # multiplied directly here in the test, over all n
            # coefficients, never during acceptance (the client holds
            # no plaintexts)
            expected = tuple(x % T3 for x in
                             _pmul(m, const, N3, T3))
            assert tuple(out["decrypted"]) == expected, label
            # generic protocol acceptance: verify-then-decrypt success
            # is a valid result for ANY plaintext polynomial
            assert out["accepted"] is True, (label, out["reason"])
            # the constant-only shape is the separate scalar
            # application check, not generic acceptance: only the
            # constant-message case has zero nonconstant coefficients
            assert out["clean"] is is_const, label
            if is_const:
                assert all(v == 0 for v in expected[1:])

    def test_prover_needs_no_client_state(self, ring, stack, circuit):
        """Setup reuse across fresh encrypted instances: one proving
        package serves many executions and a second, independently
        built server object proves again from the public package."""
        c, _w = circuit
        pub_text = serialize_proving_key(stack.pk)
        for i in range(2):
            ct = stack.bgv.encrypt(stack.bgv.pk, 70 + i)
            ctp = stack.bgv.encrypt(stack.bgv.pk, 72)
            pk2 = parse_proving_key(pub_text, Q3, N3, ENCQ)
            server = StageBServer(pk2, ring, ct, ctp, stack.evk)
            resp = server.response()
            out = _accept(stack, ct, ctp, _response_dict(resp))
            assert out["accepted"] is True
            assert out["decrypted"][0] % T3 == (70 + i) * 72 % T3

    def test_stage_a_and_b_on_same_encryption(self, ring, stack):
        """Stage A and Stage B over the SAME freshly encrypted inputs,
        each proof verified BEFORE its own decryption, then ALL n
        plaintext coefficients of the accepted Stage A triple, the
        accepted Stage B pair and the independent test-only plaintext
        product oracle compared coefficientwise (cardiac scalars)."""
        from rinocchio.nine_wire_stage_a import (WIRE_W, open_stage_a_session,
                                       stage_a_prover, stage_a_setup,
                                       stage_a_statement)
        rng = random.Random(SEED + 3)
        params = RegevParams(q=Q3, Q=ENCQ, n=N3, depth=3, sigma=1,
                             lin_coeffs=Q3)
        a_setup = stage_a_setup(ring, params, rng)
        # IDENTICAL encrypted inputs feed BOTH stages
        ct = stack.bgv.encrypt(stack.bgv.pk, 70)
        ctp = stack.bgv.encrypt(stack.bgv.pk, 72)
        d0, d1, d2 = BGVEncryption.tensor_product(ct, ctp, N3, Q3)
        triple = (d0, d1, d2)
        prover_a = stage_a_prover(a_setup.public_key())
        w_a = ring.mul(ct[0], ctp[1])
        proof_a = prover_a.build_proof(
            stage_a_statement(ct, ctp, triple, ring), {WIRE_W: w_a})
        session_a = open_stage_a_session(a_setup.verification_key(),
                                         ring, ct, ctp, triple)
        # verify the Stage A proof BEFORE any decryption
        assert session_a.verify(proof_a) is True
        # the existing Stage A triple decryption convention: sum the
        # component products mod q, then center once
        plain_a = _decrypt_stage_a_triple(stack.bgv, triple)
        # Stage B on the same pair; acceptance verifies the Stage B
        # proof before its own single decryption of the returned pair
        server = StageBServer(stack.pk, ring, ct, ctp, stack.evk)
        resp = server.response()
        out = _accept(stack, ct, ctp, _response_dict(resp))
        assert out["accepted"] is True, out["reason"]
        assert out["clean"] is True
        # independent plaintext oracle over ALL n coefficients, kept
        # OUTSIDE production acceptance: the known cardiac messages
        # 70 and 72 are multiplied here in the test
        expected = (70 * 72 % T3,) + (0,) * (N3 - 1)
        assert len(plain_a) == N3
        assert len(out["decrypted"]) == N3
        # all three agree coefficientwise over every plaintext
        # coefficient
        assert tuple(plain_a) == expected
        assert tuple(out["decrypted"]) == expected
        assert tuple(plain_a) == tuple(out["decrypted"])

    def test_stage_a_and_b_nonconstant_polynomials(self, ring, stack):
        """The same equivalence for a nonconstant message polynomial:
        both Stage A and Stage B are verified before their decryptions,
        and ALL n coefficients of the accepted plaintexts equal the
        independent negacyclic product oracle computed in the test."""
        from rinocchio.nine_wire_stage_a import (WIRE_W, open_stage_a_session,
                                       stage_a_prover, stage_a_setup,
                                       stage_a_statement)
        rng = random.Random(SEED + 11)
        params = RegevParams(q=Q3, Q=ENCQ, n=N3, depth=3, sigma=1,
                             lin_coeffs=Q3)
        a_setup = stage_a_setup(ring, params, rng)
        m = tuple(rng.randrange(T3) for _ in range(N3))
        m2 = tuple(rng.randrange(T3) for _ in range(N3))
        # identical encrypted inputs for both stages
        ct = stack.bgv.encrypt(stack.bgv.pk, m)
        ctp = stack.bgv.encrypt(stack.bgv.pk, m2)
        d0, d1, d2 = BGVEncryption.tensor_product(ct, ctp, N3, Q3)
        triple = (d0, d1, d2)
        prover_a = stage_a_prover(a_setup.public_key())
        w_a = ring.mul(ct[0], ctp[1])
        proof_a = prover_a.build_proof(
            stage_a_statement(ct, ctp, triple, ring), {WIRE_W: w_a})
        session_a = open_stage_a_session(a_setup.verification_key(),
                                         ring, ct, ctp, triple)
        assert session_a.verify(proof_a) is True
        plain_a = _decrypt_stage_a_triple(stack.bgv, triple)
        server = StageBServer(stack.pk, ring, ct, ctp, stack.evk)
        resp = server.response()
        out = _accept(stack, ct, ctp, _response_dict(resp))
        assert out["accepted"] is True, out["reason"]
        # independent negacyclic oracle over ALL n coefficients,
        # computed in the test -- never inside acceptance
        expected = tuple(x % T3 for x in _pmul(m, m2, N3, T3))
        assert len(plain_a) == N3 and len(out["decrypted"]) == N3
        assert tuple(plain_a) == expected
        assert tuple(out["decrypted"]) == expected
        assert tuple(plain_a) == tuple(out["decrypted"])

# ---------------------------------------------------------------------------
# 3. Rejection: changed data (regression) kept distinct from invalid
#    witnesses (malformed encodings / schema)
# ---------------------------------------------------------------------------

@pytest.mark.slow
class TestRejection:
    """Every case must stop the client BEFORE decryption: `accepted` is
    False and `decrypted` is None."""

    @pytest.fixture(scope="class")
    def base(self, ring, stack):
        ct = stack.bgv.encrypt(stack.bgv.pk, 70)
        ctp = stack.bgv.encrypt(stack.bgv.pk, 72)
        server = StageBServer(stack.pk, ring, ct, ctp, stack.evk)
        resp = server.response(with_trace=True)
        return ct, ctp, _response_dict(resp, server.wire_statement(
            resp["trace"]))

    def test_honest_control_accepted(self, ring, stack, base):
        ct, ctp, resp = base
        out = _accept(stack, ct, ctp, resp)
        assert out["accepted"] is True and out["decrypted"][0] == 5040

    @pytest.mark.parametrize("which", ["ct0", "ct1", "ctp0", "ctp1"])
    def test_changed_original_input(self, ring, stack, base, which):
        ct, ctp, resp = base
        ct = list(ct)
        ctp = list(ctp)
        idx = {"ct0": (0, 0), "ct1": (0, 1), "ctp0": (1, 0),
               "ctp1": (1, 1)}[which]
        (ct if idx[0] == 0 else ctp)[idx[1]] = tuple(
            (x + 1) % Q3 for x in (ct if idx[0] == 0 else ctp)[idx[1]])
        out = _accept(stack, tuple(ct), tuple(ctp), resp)
        assert out["accepted"] is False and out["decrypted"] is None

    @pytest.mark.parametrize("i", [0, 1])
    def test_changed_returned_component(self, ring, stack, base, i):
        ct, ctp, resp = base
        resp["u"][i] = tuple((x + 1) % Q3 for x in resp["u"][i])
        out = _accept(stack, ct, ctp, resp)
        assert out["accepted"] is False and out["decrypted"] is None

    @pytest.mark.parametrize("k", [0, 3, 7])
    def test_changed_aux_vector(self, ring, stack, base, k):
        ct, ctp, resp = base
        resp["z"][k] = tuple((x + 1) % Q3 for x in resp["z"][k])
        out = _accept(stack, ct, ctp, resp)
        assert out["accepted"] is False and out["decrypted"] is None

    def test_changed_nonconstant_coefficient(self, ring, stack, base):
        """One nonconstant coefficient of a returned component."""
        ct, ctp, resp = base
        u0 = list(resp["u"][0])
        u0[5] = (u0[5] + 1) % Q3
        resp["u"][0] = tuple(u0)
        out = _accept(stack, ct, ctp, resp)
        assert out["accepted"] is False and out["decrypted"] is None

    def test_changed_evaluation_key(self, ring, stack, base):
        ct, ctp, resp = base
        evk = [(tuple(a),
                tuple((x + 1) % Q3 for x in b) if k == 2 else b)
               for k, (a, b) in enumerate(stack.evk)]
        out = sbc.accept_stage_b(stack.vk, stack.ring, stack.bgv, ct,
                                 ctp, evk, resp)
        assert out["accepted"] is False and out["decrypted"] is None

    def test_changed_proof_field(self, ring, stack, base):
        ct, ctp, resp = base
        for name in PROOF_FIELDS:
            bad = json.loads(json.dumps(resp))
            slots = bad["proof"][name]
            slots[0][0][0] = (slots[0][0][0] + 1) % ENCQ
            bad_copy = _accept(stack, ct, ctp, bad)
            assert bad_copy["accepted"] is False, name
            assert bad_copy["decrypted"] is None

    def test_two_runs_responses_do_not_mix(self, ring, stack):
        ct_a = stack.bgv.encrypt(stack.bgv.pk, 70)
        ctp_a = stack.bgv.encrypt(stack.bgv.pk, 72)
        ct_b = stack.bgv.encrypt(stack.bgv.pk, 71)
        ctp_b = stack.bgv.encrypt(stack.bgv.pk, 72)
        r_a = _response_dict(StageBServer(stack.pk, ring, ct_a, ctp_a,
                                          stack.evk).response())
        r_b = _response_dict(StageBServer(stack.pk, ring, ct_b, ctp_b,
                                          stack.evk).response())
        for (ct, ctp, resp) in ((ct_a, ctp_a, r_b), (ct_b, ctp_b, r_a)):
            out = _accept(stack, ct, ctp, resp)
            assert out["accepted"] is False and out["decrypted"] is None

    # -- malformed shapes and noncanonical encodings -------------------------
    @pytest.mark.parametrize("mutate", [
        "missing_pair", "extra_pair", "missing_aux", "extra_aux",
        "short_vector", "long_vector", "out_of_range", "negative",
        "string_coeff", "bool_coeff", "float_coeff",
    ])
    def test_malformed_response_rejected(self, ring, stack, base,
                                         mutate):
        ct, ctp, resp = base
        bad = json.loads(json.dumps(resp))
        if mutate == "missing_pair":
            bad["u"] = bad["u"][:1]
        elif mutate == "extra_pair":
            bad["u"] = bad["u"] + [bad["u"][0]]
        elif mutate == "missing_aux":
            bad["z"] = bad["z"][:7]
        elif mutate == "extra_aux":
            bad["z"] = bad["z"] + [bad["z"][0]]
        elif mutate == "short_vector":
            bad["z"][1] = bad["z"][1][:-1]
        elif mutate == "long_vector":
            bad["z"][1] = bad["z"][1] + [0]
        elif mutate == "out_of_range":
            bad["z"][1][0] = Q3
        elif mutate == "negative":
            bad["z"][1][0] = -1
        elif mutate == "string_coeff":
            bad["u"][0] = ["x"] + list(bad["u"][0])[1:]
        elif mutate == "bool_coeff":
            bad["u"][0] = [True] + list(bad["u"][0])[1:]
        elif mutate == "float_coeff":
            bad["z"][1][0] = 1.5
        out = _accept(stack, ct, ctp, bad)
        assert out["accepted"] is False, mutate
        assert out["decrypted"] is None

    @pytest.mark.parametrize("mutate", [
        "missing_field", "extra_field", "short_slots", "long_slots",
        "truncated_a", "bad_c1", "not_a_list",
    ])
    def test_malformed_proof_rejected(self, ring, stack, base, mutate):
        ct, ctp, resp = base
        bad = json.loads(json.dumps(resp))
        if mutate == "missing_field":
            del bad["proof"]["F"]
        elif mutate == "extra_field":
            bad["proof"]["E"] = bad["proof"]["A"]
        elif mutate == "short_slots":
            bad["proof"]["A"] = bad["proof"]["A"][:N3 - 1]
        elif mutate == "long_slots":
            bad["proof"]["A"] = bad["proof"]["A"] + [bad["proof"]["A"][0]]
        elif mutate == "truncated_a":
            bad["proof"]["A"][0][0] = bad["proof"]["A"][0][0][:-1]
        elif mutate == "bad_c1":
            bad["proof"]["A"][0][1] = ENCQ
        elif mutate == "not_a_list":
            bad["proof"]["A"] = {"a": 1}
        out = _accept(stack, ct, ctp, bad)
        assert out["accepted"] is False, mutate
        assert out["decrypted"] is None

    def test_circuit_identifier_mismatch(self, ring, stack, base):
        """A response is refused when the client's own compiled-circuit
        identifier differs from the expected identity."""
        from rinocchio.nine_wire_circuit import stage_a_circuit
        ct, ctp, resp = base
        # the client's OWN trusted compiled circuit and its identity
        own = stack.setup.circuit
        own_id = sbc.stage_b_circuit_id(own)
        assert sbc.circuit_ids_match(own_id, own)
        # a different compiled circuit instance
        other = stage_a_circuit(ring, None)
        other.gate_points = ring.sample_gate_points(other.n_gates)
        assert not sbc.circuit_ids_match(own_id, other)
        out = sbc.accept_stage_b(stack.vk, stack.ring, stack.bgv, ct,
                                 ctp, stack.evk, resp,
                                 circuit=other,
                                 expected_id=own_id)
        assert out["accepted"] is False and out["decrypted"] is None

    def _base_with_id(self, ring, stack, base):
        """A NORMAL-format response (payload + transport circuit id,
        no diagnostic wire statement) that declares the client's OWN
        compiled circuit identity.  Rebuilt fresh here so it never
        disturbs the shared `base` fixture."""
        ct = stack.bgv.encrypt(stack.bgv.pk, 70)
        ctp = stack.bgv.encrypt(stack.bgv.pk, 72)
        resp = StageBServer(stack.pk, ring, ct, ctp,
                            stack.evk).response()
        got = _response_dict(resp)
        got["circuit_id"] = sbc.stage_b_circuit_id(stack.setup.circuit)
        return ct, ctp, got

    def test_response_envelope_circuit_id_accepted(self, ring, stack,
                                                   base):
        """The correct response-envelope identity (the client's own
        compiled circuit identity) passes the subprocess response
        contract and the response is accepted."""
        ct, ctp, got = self._base_with_id(ring, stack, base)
        # direct parse: the declared identity satisfies the contract
        u, z, _proof = sbc.parse_stage_b_response(
            got, ring, expected_id=sbc.stage_b_circuit_id(stack.setup.circuit))
        assert len(u) == 2 and len(z) == 8
        out = sbc.accept_stage_b(stack.vk, stack.ring, stack.bgv, ct,
                                 ctp, stack.evk, got,
                                 expected_id=sbc.stage_b_circuit_id(
                                     stack.setup.circuit))
        assert out["accepted"] is True, out["reason"]
        assert out["decrypted"][0] == 5040

    @pytest.mark.parametrize("declared", [
        "0123456789abcdef",              # well-formed, wrong circuit
        "0" * 16,                        # well-formed, all-zero
        "not-hex-string",                # malformed characters
        "ABCDEF0123456789",              # uppercase is not canonical
        "abc",                           # too short
        "abc0123456789abcdef0",          # too long
        12345,                           # not a string
        None,                            # present but not an identity
    ])
    def test_mismatched_envelope_circuit_id_rejected(self, ring, stack,
                                                     base, declared):
        """A response whose declared envelope identity does not match
        the client's locally established expected identity is refused
        before any proof verification or BGV decryption."""
        ct, ctp, got = self._base_with_id(ring, stack, base)
        got["circuit_id"] = declared
        out = sbc.accept_stage_b(stack.vk, stack.ring, stack.bgv, ct,
                                 ctp, stack.evk, got,
                                 expected_id=sbc.stage_b_circuit_id(
                                     stack.setup.circuit))
        assert out["accepted"] is False, declared
        assert out["decrypted"] is None
        assert "circuit" in out["reason"]

    def test_missing_envelope_circuit_id_rejected(self, ring, stack,
                                                  base):
        """With an expected identity supplied, a response that fails
        to DECLARE its envelope identity is refused: the subprocess
        response contract requires the declaration."""
        ct, ctp, _resp = base
        got, _env = sbc.split_stage_b_envelope(_resp)
        assert "circuit_id" not in got
        with pytest.raises(ValueError, match="missing"):
            sbc.parse_stage_b_response(
                got, ring,
                expected_id=sbc.stage_b_circuit_id(stack.setup.circuit))
        out = sbc.accept_stage_b(stack.vk, stack.ring, stack.bgv, ct,
                                 ctp, stack.evk, got,
                                 expected_id=sbc.stage_b_circuit_id(
                                     stack.setup.circuit))
        assert out["accepted"] is False and out["decrypted"] is None

    def test_envelope_identity_checked_without_circuit_argument(
            self, ring, stack, base):
        """The envelope identity is validated against the locally
        retained expected_id alone (no compiled circuit object
        needed); a mismatch is still refused before decryption."""
        ct, ctp, got = self._base_with_id(ring, stack, base)
        want = sbc.stage_b_circuit_id(stack.setup.circuit)
        out = sbc.accept_stage_b(stack.vk, stack.ring, stack.bgv, ct,
                                 ctp, stack.evk, got, expected_id=want)
        assert out["accepted"] is True, out["reason"]
        got["circuit_id"] = ("0" if want[0] != "0" else "1") + want[1:]
        out = sbc.accept_stage_b(stack.vk, stack.ring, stack.bgv, ct,
                                 ctp, stack.evk, got, expected_id=want)
        assert out["accepted"] is False and out["decrypted"] is None

    def test_expected_and_local_circuit_disagreement_refused(self,
                                                             ring,
                                                             stack,
                                                             base):
        """When the locally supplied pair (expected_id, circuit) is
        itself inconsistent, the response is refused regardless of
        the declared envelope identity."""
        ct, ctp, resp = base
        got = {k: resp[k] for k in ("u", "z", "proof")}
        # expected_id matches the response's declared identity, but the
        # client's OWN trusted compiled circuit is a different instance
        from rinocchio.nine_wire_circuit import stage_a_circuit
        other = stage_a_circuit(ring, None)
        other.gate_points = ring.sample_gate_points(other.n_gates)
        out = sbc.accept_stage_b(stack.vk, stack.ring, stack.bgv, ct,
                                 ctp, stack.evk, got,
                                 circuit=other,
                                 expected_id=sbc.stage_b_circuit_id(
                                     stack.setup.circuit))
        assert out["accepted"] is False and out["decrypted"] is None

    def test_abstract_fingerprint_still_available(self, circuit):
        """Circuit.fingerprint() remains available for abstract
        arithmetic-circuit identification (a different identifier
        scheme than the compiled proof-circuit identity)."""
        c, _w = circuit
        fid = c.fingerprint()
        assert isinstance(fid, str) and len(fid) == 16
        assert fid == c.fingerprint()

    def test_stage_b_circuit_id_rejects_abstract_circuit(self, ring,
                                                         circuit):
        """stage_b_circuit_id only accepts the COMPILED proof circuit;
        passing the abstract arithmetic circuit is refused."""
        c, _w = circuit
        with pytest.raises(ValueError):
            sbc.stage_b_circuit_id(c)

    def test_wrong_proving_package_rejected(self, ring, stack, base,
                                            tmp_path):
        """A package for a DIFFERENT circuit fails the identifier
        check before any proof work (parse_proving_key itself rejects
        a circuit_id that does not match the serialized circuit)."""
        from rinocchio.nine_wire_circuit import stage_a_circuit
        ct, ctp, resp = base
        c_a = stage_a_circuit(ring, None)
        c_a.gate_points = ring.sample_gate_points(c_a.n_gates)
        params = RegevParams(q=Q3, Q=ENCQ, n=N3, depth=3, sigma=1,
                             lin_coeffs=Q3)
        other = NineWireSetup(ring, c_a, params, random.Random(5))
        pub = serialize_proving_key(other.public_key())
        req = sbc.StageBClientRequest(pub, Q3, N3, ENCQ, M3, ct, ctp,
                                      stack.evk, "0" * 16)
        env = dict(os.environ)
        # repo root: the child imports the rinocchio/benchmarks packages
        env["PYTHONPATH"] = os.path.dirname(os.path.dirname(
            os.path.abspath(__file__)))
        proc = subprocess.run([sys.executable, "-m", "rinocchio.stage_b_client"],
                              input=req.to_json(), capture_output=True,
                              text=True, cwd=str(tmp_path), env=env,
                              timeout=300)
        assert proc.returncode != 0
        assert "different circuit" in proc.stderr


# ---------------------------------------------------------------------------
# 4. The verifier performs no evaluator work; failure blocks decryption
# ---------------------------------------------------------------------------

class TestVerifierPath:
    def _prepare(self, ring, stack):
        """Everything the acceptance call needs, built BEFORE any
        instrumentation is installed."""
        ct = stack.bgv.encrypt(stack.bgv.pk, 70)
        ctp = stack.bgv.encrypt(stack.bgv.pk, 72)
        resp = _response_dict(StageBServer(stack.pk, ring, ct, ctp,
                                           stack.evk).response())
        # the independent plaintext oracle over ALL n coefficients of
        # the plaintext ring, computed while nothing is patched, so
        # acceptance can never be observed through it
        expected = (70 * 72 % T3,) + (0,) * (ring.n - 1)
        return ct, ctp, resp, expected

    def _instrument(self, monkeypatch, events, decrypted_pairs):
        """Install transparent, behavior-preserving wrappers around
        the functions the acceptance path actually resolves:
        NineWireSession.verify (the real verifier), BGVEncryption
        .decrypt_all (the only BGV secret-key routine on the path) and
        digit_bridge_circuit.digit_views (the canonical view bridge,
        resolved through the module attribute by the statement
        builder).  Bans use strict monkeypatching on existing
        attributes only -- no raising=False."""
        from rinocchio.encoding_bgv import BGVEncryption as B

        def ban(label):
            def _boom(*a, **k):
                raise AssertionError(f"acceptance called {label}")
            return _boom

        real_decrypt = B.decrypt_all

        def traced_decrypt(self, ct, *a, **k):
            out = real_decrypt(self, ct, *a, **k)
            events.append(("BGVEncryption.decrypt_all", tuple(ct)))
            decrypted_pairs.append(ct)
            return out

        monkeypatch.setattr(B, "decrypt_all", traced_decrypt)

        for name in ("tensor_product", "relin_switch", "multiply",
                     "decrypt", "keygen", "relin_key"):
            monkeypatch.setattr(B, name, ban(f"BGVEncryption.{name}"))

        import rinocchio.digit_bridge_circuit as db
        real_views = db.digit_views

        def traced_views(r, z):
            out = real_views(r, z)
            events.append(("digit_views", len(z)))
            return out

        monkeypatch.setattr(db, "digit_views", traced_views)

        import rinocchio.nine_wire_proof as nwp
        real_verify = nwp.NineWireSession.verify

        def traced_verify(self, proof):
            result = real_verify(self, proof)
            # success is recorded only AFTER the verifier returns True
            events.append(("verify_success" if result is True else
                           "verify_failure", None))
            return result

        monkeypatch.setattr(nwp.NineWireSession, "verify",
                            traced_verify)
        monkeypatch.setattr(nwp.NineWireProver, "build_proof",
                            ban("NineWireProver.build_proof"))

    def test_acceptance_event_sequence_success(self, ring, stack,
                                               monkeypatch):
        """Successful acceptance performs EXACTLY:
            verify_success
            BGVEncryption.decrypt_all
        One verification, one decryption, applied to the returned
        pair, strictly after verification.  No evaluator, prover or
        input decryption anywhere on the path."""
        ct, ctp, resp, expected = self._prepare(ring, stack)
        events = []
        decrypted_pairs = []
        self._instrument(monkeypatch, events, decrypted_pairs)
        out = _accept(stack, ct, ctp, resp)
        assert out["accepted"] is True, out.get("reason")
        seq = [lbl for lbl, _x in events]
        assert seq == ["digit_views"] * 8 + ["verify_success",
                                             "BGVEncryption.decrypt_all"]
        # exactly one verification, exactly one decryption, and the
        # sole decryption is the actual returned ciphertext pair
        assert decrypted_pairs == [tuple(tuple(x) for x in resp["u"])]
        # and it matches the independent plaintext oracle over ALL n
        # coefficients of the plaintext ring
        assert tuple(out["decrypted"]) == expected

    def test_acceptance_event_sequence_failed_proof(self, ring, stack,
                                                    monkeypatch):
        """A failed proof performs exactly:
            verify_failure
        and ZERO BGV decryptions."""
        ct, ctp, resp, _expected = self._prepare(ring, stack)
        resp["u"][0] = tuple((x + 1) % Q3 for x in resp["u"][0])
        events = []
        decrypted_pairs = []
        self._instrument(monkeypatch, events, decrypted_pairs)
        out = _accept(stack, ct, ctp, resp)
        assert out["accepted"] is False
        assert out["decrypted"] is None
        assert [lbl for lbl, _x in events] == ["digit_views"] * 8 + \
            ["verify_failure"]
        assert decrypted_pairs == []

    def test_schema_rejection_zero_verify_zero_decrypt(self, ring,
                                                       stack,
                                                       monkeypatch):
        """An early schema rejection performs ZERO verification calls
        and ZERO BGV decryptions."""
        ct, ctp, resp, _expected = self._prepare(ring, stack)
        bad = json.loads(json.dumps(resp))
        del bad["z"]
        events = []
        decrypted_pairs = []
        self._instrument(monkeypatch, events, decrypted_pairs)
        out = _accept(stack, ct, ctp, bad)
        assert out["accepted"] is False
        assert out["decrypted"] is None
        assert "response schema" in out["reason"]
        assert events == []
        assert decrypted_pairs == []

    def test_statement_derives_views_without_second_input(self, ring,
                                                          stack, circuit):
        """One transmitted vector, two derived views; the builder
        rejects a vector that is not n canonical field elements."""
        ct = stack.bgv.encrypt(stack.bgv.pk, 70)
        ctp = stack.bgv.encrypt(stack.bgv.pk, 72)
        resp = _response_dict(StageBServer(stack.pk, ring, ct, ctp,
                                           stack.evk).response())
        u, z, _proof = sbc.parse_stage_b_response(resp, ring)
        st = sbc.stage_b_statement(ring, ct, ctp, stack.evk, u, z)
        ix = sbc.wire_index_lists()
        for k in range(8):
            assert st[ix["D"][k]] == tuple(z[k])
            assert tuple(ring.crt_coords(st[ix["P"][k]])) == tuple(z[k])
        with pytest.raises(ValueError):
            sbc.stage_b_statement(ring, ct, ctp, stack.evk, u,
                                  [list(v)[:-1] for v in z])

    def test_session_counters_show_no_gate_replay(self, ring, stack,
                                                  circuit):
        """The instrumented session reports zero gate replay, zero
        ciphertext products and only the aggregated identities."""
        from rinocchio.nine_wire_proof import NineWireSession
        from rinocchio.nine_wire_keys import parse_proof
        ct = stack.bgv.encrypt(stack.bgv.pk, 70)
        ctp = stack.bgv.encrypt(stack.bgv.pk, 72)
        resp = _response_dict(StageBServer(stack.pk, ring, ct, ctp,
                                           stack.evk).response())
        u, z, proof = sbc.parse_stage_b_response(resp, ring)
        st = sbc.stage_b_statement(ring, ct, ctp, stack.evk, u, z)
        # the client statement must equal the reference builder's wire
        # for wire: a divergence here means the counters or identities
        # below would be measuring a different statement
        ref = open_stage_b_session(stack.vk, ring, ct, ctp, stack.evk,
                                   u, z)
        assert dict(ref.wire_values) == dict(st)
        session = NineWireSession(stack.vk, st)
        assert session.verify(parse_proof(proof, Q3, N3, ENCQ)) is True
        assert session.calls["gate"] == 0
        assert session.calls["identity"] == N3
        assert session.calls["decode"] == 9 * N3

    def test_rejection_blocks_decryption(self, ring, stack):
        ct = stack.bgv.encrypt(stack.bgv.pk, 70)
        ctp = stack.bgv.encrypt(stack.bgv.pk, 72)
        resp = _response_dict(StageBServer(stack.pk, ring, ct, ctp,
                                           stack.evk).response())
        resp["u"][0] = tuple((x + 1) % Q3 for x in resp["u"][0])
        out = _accept(stack, ct, ctp, resp)
        assert out["accepted"] is False
        assert out["decrypted"] is None

    def test_one_response_invokes_traced_evaluation_once(
            self, ring, stack, monkeypatch):
        """ONE ordinary server request invokes traced_evaluation
        exactly once: response() reuses that single trace for the
        statement, the witness and the proof."""
        ct = stack.bgv.encrypt(stack.bgv.pk, 70)
        ctp = stack.bgv.encrypt(stack.bgv.pk, 72)
        server = StageBServer(stack.pk, ring, ct, ctp, stack.evk)
        events = []
        import rinocchio.stage_b_circuit as sbc_mod
        real_tev = sbc_mod.StageBServer.traced_evaluation

        def counted_tev(self):
            events.append("traced_evaluation")
            return real_tev(self)

        monkeypatch.setattr(sbc_mod.StageBServer,
                            "traced_evaluation", counted_tev)
        import rinocchio.nine_wire_proof as nwp_mod
        real_stmt = sbc_mod.StageBServer.wire_statement
        real_wit = sbc_mod.StageBServer.witness
        real_build = nwp_mod.NineWireProver.build_proof

        def counted_stmt(self, trace):
            events.append("wire_statement")
            return real_stmt(self, trace)

        def counted_wit(self, trace):
            events.append("witness")
            return real_wit(self, trace)

        def counted_build(self, statement, witness):
            events.append("build_proof")
            return real_build(self, statement, witness)

        monkeypatch.setattr(sbc_mod.StageBServer, "wire_statement",
                            counted_stmt)
        monkeypatch.setattr(sbc_mod.StageBServer, "witness",
                            counted_wit)
        monkeypatch.setattr(nwp_mod.NineWireProver, "build_proof",
                            counted_build)
        resp = server.response()
        # statement, witness and proof all derive from the SAME single
        # traced evaluation
        assert events == ["traced_evaluation", "wire_statement",
                          "witness", "build_proof"]
        # and the response carries no trace or witness material: just
        # the three protocol fields
        assert set(resp) == {"u", "z", "proof"}
        # the opt-in diagnostic trace key stays in memory only
        resp2 = server.response(with_trace=True)
        assert set(resp2) == {"u", "z", "proof", "trace"}
        assert resp2["u"] == resp["u"]


# ---------------------------------------------------------------------------
# 5. The acceptance path is assert-free: python3 -O behaves identically
# ---------------------------------------------------------------------------

def test_acceptance_path_is_optimization_safe():
    """The client acceptance path contains no `assert` statements, so
    `python3 -O` cannot silently skip its checks."""
    import ast
    import inspect
    # resolve the REAL production module behind the import, never a
    # forwarding wrapper at the repository root
    path = inspect.getsourcefile(sbc)
    with open(path) as fh:
        tree = ast.parse(fh.read())
    asserts = [n.lineno for n in ast.walk(tree)
               if isinstance(n, ast.Assert)]
    assert asserts == [], asserts


# ---------------------------------------------------------------------------
# 6. StageBClientRequest JSON round-trip (lightweight, no proof work)
# ---------------------------------------------------------------------------

def test_stage_b_request_json_round_trip():
    """to_json/from_obj preserve both ciphertext pairs exactly:
    same order, all n coefficients, plus circuit id and eval key."""
    r = CiphertextRing(Q3, N3, rng=random.Random(SEED + 7))

    def vec(seed):
        rng = random.Random(seed)
        return tuple((i * 37 + 11) ^ rng.randrange(1 << 20)
                     for i in range(N3))

    v0, v1, v2, v3 = vec(1), vec(2), vec(3), vec(4)
    assert len({v0, v1, v2, v3}) == 4
    ct = (v0, v1)
    ctp = (v2, v3)
    evk = tuple((vec(10 + i), vec(20 + i)) for i in range(3))
    circuit_id = "abc123"

    original = sbc.StageBClientRequest("pub", Q3, N3, ENCQ, M3,
                                       ct, ctp, evk, circuit_id)
    assert original.diagnostic is False
    wire = json.loads(original.to_json())
    assert len(wire["ciphertexts"]) == 2
    assert len(wire["ciphertexts"][0]) == 2
    assert len(wire["ciphertexts"][0][0]) == N3
    # serialized ciphertext shape is (2, 2, n): pair -> component -> coefficients
    assert tuple(sum(1 for _ in pair)
                 for pair in wire["ciphertexts"]) == (2, 2)
    assert all(len(c) == N3
               for pair in wire["ciphertexts"] for c in pair)

    reconstructed = sbc.StageBClientRequest.from_obj(wire)
    assert reconstructed.ct == original.ct
    assert reconstructed.ctp == original.ctp
    assert reconstructed.ct == ct
    assert reconstructed.ctp == ctp
    assert reconstructed.evk == original.evk
    assert reconstructed.circuit_id == circuit_id
    assert reconstructed.q == Q3 and reconstructed.n == N3
    assert reconstructed.Q == ENCQ and reconstructed.m == M3
    assert reconstructed.public_package == "pub"
    # the diagnostic flag defaults off and survives the round trip
    assert wire["diagnostic"] is False
    assert reconstructed.diagnostic is False
    diag = sbc.StageBClientRequest("pub", Q3, N3, ENCQ, M3, ct, ctp,
                                   evk, circuit_id, diagnostic=True)
    assert json.loads(diag.to_json())["diagnostic"] is True
    assert sbc.StageBClientRequest.from_obj(
        json.loads(diag.to_json())).diagnostic is True
    # a non-boolean diagnostic flag is refused
    bad = json.loads(diag.to_json())
    bad["diagnostic"] = "yes"
    with pytest.raises(ValueError, match="boolean"):
        sbc.StageBClientRequest.from_obj(bad)


# ---------------------------------------------------------------------------
# 7. Compiled-circuit identity consistency (lightweight, no proving)
# ---------------------------------------------------------------------------

def test_compiled_identity_matches_proving_package(stack):
    """The locally compiled circuit identity equals the identifier the
    corresponding serialized proving package declares."""
    import rinocchio.nine_wire_keys as nwk
    # the client derives its expected identifier from the setup's
    # COMPILED circuit (points attached, canonicalized)
    own = nwk.circuit_identity(stack.setup.circuit)
    assert own == parse_circuit_identity(serialize_proving_key(stack.pk))


def test_proving_and_verification_packages_agree(stack):
    """Both key packages from the same setup refer to the same
    compiled circuit instance."""
    import rinocchio.nine_wire_keys as nwk
    pid = parse_circuit_identity(serialize_proving_key(stack.pk))
    vid = parse_circuit_identity(serialize_verification_key(stack.vk))
    own = nwk.circuit_identity(stack.setup.circuit)
    assert pid == vid == own


def test_request_carries_compiled_identity_through_json(stack):
    """A valid request survives JSON serialization and retains the
    correct compiled circuit identity derived locally."""
    import rinocchio.nine_wire_keys as nwk
    ct = stack.bgv.encrypt(stack.bgv.pk, 3)
    ctp = stack.bgv.encrypt(stack.bgv.pk, 5)
    own = sbc.stage_b_circuit_id(stack.setup.circuit)
    assert own == nwk.circuit_identity(stack.setup.circuit)
    req = sbc.StageBClientRequest(serialize_proving_key(stack.pk), Q3,
                                  N3, ENCQ, M3, ct, ctp, stack.evk, own)
    got = sbc.StageBClientRequest.from_obj(json.loads(req.to_json()))
    assert got.circuit_id == own
    # the identifier the package declares equals the client's OWN
    # locally derived one
    assert parse_circuit_identity(got.public_package) == got.circuit_id


def test_package_mismatched_identity_rejected(stack):
    """A proving package whose declared identity does not match the
    client's expected identity is rejected by parse_proving_key."""
    import rinocchio.nine_wire_keys as nwk
    text = serialize_proving_key(stack.pk)
    real = nwk.circuit_identity(stack.setup.circuit)
    # a perturbed expected identity is refused ...
    wrong = ("f" if real[0] != "f" else "e") + real[1:]
    with pytest.raises(ValueError, match="different circuit"):
        nwk.parse_proving_key(text, Q3, N3, ENCQ, expected_id=wrong)
    # ... while the correct one passes the check
    nwk.parse_proving_key(text, Q3, N3, ENCQ, expected_id=real)


def test_unrelated_package_rejected_by_identity(stack):
    """An unrelated proving package (a different compiled circuit)
    carries a different identity than the client's own."""
    from rinocchio.nine_wire_circuit import stage_a_circuit
    import rinocchio.nine_wire_keys as nwk
    c_a = stage_a_circuit(stack.ring, None)
    params = RegevParams(q=Q3, Q=ENCQ, n=N3, depth=3, sigma=1,
                         lin_coeffs=Q3)
    # let the setup sample the points itself (it may reject and retry);
    # the identity is derived from the COMPILED circuit it snapshots
    other_setup = NineWireSetup(stack.ring, c_a, params,
                                random.Random(5))
    other_id = nwk.circuit_identity(other_setup.circuit)
    own_id = nwk.circuit_identity(stack.setup.circuit)
    assert other_id != own_id
    # the unrelated package is refused under the client's own identity
    pub = serialize_proving_key(other_setup.public_key())
    assert parse_circuit_identity(pub) == other_id
    with pytest.raises(ValueError, match="different circuit"):
        nwk.parse_proving_key(pub, Q3, N3, ENCQ, expected_id=own_id)


# ---------------------------------------------------------------------------
# 8. Response transport schema (lightweight, no setup material)
# ---------------------------------------------------------------------------

def _fake_proof():
    """A synthetic nine-element proof with distinct coefficients."""
    proof = {}
    for j, name in enumerate(PROOF_FIELDS):
        proof[name] = [([((i + j) % (Q3 - 1)) + 1 for i in range(N3)],
                        (i * 13 + j * 7) % ENCQ)
                       for i in range(N3)]
    return proof


def _fake_payload(u=None, z=None):
    u = u or ([[i + 1 for i in range(N3)], [2 * i + 1 for i in range(N3)]])
    z = z or ([[k + 1] * N3 for k in range(8)])
    return {"u": u, "z": z, "proof": serialize_proof(_fake_proof())}


def test_response_payload_round_trips_all_fields(ring):
    """All three payload fields and all nine proof elements survive
    serialization and strict parsing; the accepted-pair data is
    unchanged."""
    payload = _fake_payload()
    wire = json.loads(json.dumps(payload))
    u, z, proof = sbc.parse_stage_b_response(wire, ring)
    assert u == (tuple(payload["u"][0]), tuple(payload["u"][1]))
    assert z == tuple(tuple(v) for v in payload["z"])
    assert set(proof) == set(PROOF_FIELDS)
    for name in PROOF_FIELDS:
        assert len(proof[name]) == N3
        for a, c1 in proof[name]:
            assert len(a) == N3 and all(0 <= c < ring.q for c in a)
            assert 0 <= c1 < ring.q
    # the returned pair survives the round-trip coefficient for
    # coefficient (this is what the verifier decrypts)
    assert tuple(u[0]) == tuple(range(1, N3 + 1))


def test_envelope_split_keeps_payload_strict(ring):
    """The worker's transport envelope (echoed circuit id, diagnostic
    wire statement) is split off; the payload itself stays exactly the
    three protocol fields."""
    payload = _fake_payload()
    envelope = {"circuit_id": "0123456789abcdef",
                "wire_statement": {"3": [1, 2, 3]}}
    full = {**payload, **envelope}
    p, env = sbc.split_stage_b_envelope(full)
    assert set(p) == set(sbc.RESPONSE_FIELDS)
    assert env == envelope
    # parsing the full envelope object still validates the payload
    u, z, _proof = sbc.parse_stage_b_response(full, ring)
    assert len(u) == 2 and len(z) == 8


def test_missing_proof_rejected(ring):
    payload = _fake_payload()
    del payload["proof"]
    with pytest.raises(ValueError, match="missing"):
        sbc.parse_stage_b_response(payload, ring)


def test_unexpected_fields_rejected(ring):
    payload = _fake_payload()
    payload["extra"] = 1
    with pytest.raises(ValueError, match="unexpected fields"):
        sbc.parse_stage_b_response(payload, ring)


def test_envelope_circuit_id_consistency(stack):
    """The identifier the worker echoes is the client's OWN compiled
    identity, not something copied from an untrusted package."""
    import rinocchio.nine_wire_keys as nwk
    own = nwk.circuit_identity(stack.setup.circuit)
    pair = ((0, 0), (0, 0))
    evk = ((tuple([0] * N3), tuple([0] * N3)),
           (tuple([0] * N3), tuple([0] * N3)))
    req = sbc.StageBClientRequest("pub", Q3, N3, ENCQ, M3,
                                  pair, pair, evk, own)
    # worker echoes req.circuit_id; the client derives the same value
    # from its trusted compiled circuit
    assert req.circuit_id == own == sbc.stage_b_circuit_id(stack.setup.circuit)


# ---------------------------------------------------------------------------
# Session 9: lightweight regression tests for the benchmark's correctness
# machinery (benchmarks/benchmark_stages.py).  These reuse the module fixtures; no
# CRS rebuild -- only BGV key material and the benchmark's pure helpers.
# ---------------------------------------------------------------------------

def test_benchmark_direct_and_stage_b_pairs_identical(bgv, ring):
    """The benchmark's headline comparability claim: on one fresh input
    pair under one key set, the plain public multiply and the Stage B
    relin switch -- the two public routines the benchmark compares --
    produce the IDENTICAL relinearized ciphertext pair, and the
    benchmark's independent oracle validates the plaintext."""
    import benchmarks.benchmark_stages as bm
    from rinocchio.encoding_bgv import _center, _pmul

    ct = bgv.encrypt(bgv.pk, 70)
    ctp = bgv.encrypt(bgv.pk, 72)
    # the same input pair and evaluation key both paths use
    evk = bgv.relin_key()
    direct = bgv.multiply(ct, ctp)                      # instance API
    d0, d1, d2 = BGVEncryption.tensor_product(ct, ctp, bgv.p.n, bgv.p.q)
    stage_b = BGVEncryption.relin_switch(               # static API
        d0, d1, d2, evk, bgv.p.n, bgv.p.q, 8)
    assert tuple(tuple(x) for x in stage_b) == \
        tuple(tuple(x) for x in direct), \
        "direct BGV multiply and Stage B relin output differ"
    # the benchmark's independent oracle validates the plaintext
    decrypted = tuple(_center((direct[0][i] +
                               _pmul(direct[1], bgv.sk,
                                     bgv.p.n, bgv.p.q)[i]) % bgv.p.q,
                              bgv.p.q) % bgv.p.t
                      for i in range(bgv.p.n))
    bm._check_decrypted(bgv, ring, ct, ctp, decrypted, "identical-pair")


def test_benchmark_check_decrypted_rejects_mismatch(bgv, ring):
    """_check_decrypted raises explicitly (never passes silently), so
    benchmark correctness holds even under python -O."""
    import benchmarks.benchmark_stages as bm

    ct = bgv.encrypt(bgv.pk, 70)
    ctp = bgv.encrypt(bgv.pk, 72)
    with pytest.raises(bm.BenchmarkCheckError):
        bm._check_decrypted(bgv, ring, ct, ctp,
                            [0] * ring.n, "tampered")


def test_benchmark_expected_product_matches_scalar_message(bgv, ring):
    """The independent oracle reproduces the known scalar product."""
    import benchmarks.benchmark_stages as bm

    ct = bgv.encrypt(bgv.pk, 70)
    ctp = bgv.encrypt(bgv.pk, 72)
    expected = bm._expected_product(ring, bgv, ct, ctp)
    assert expected[0] == (70 * 72) % bgv.p.t


# ---------------------------------------------------------------------------
# Session 9: regression tests for the benchmark ORCHESTRATION itself
# (timer boundaries, shared inputs, diagnostic byte accounting).  No CRS
# is rebuilt: the Stage B path is exercised through a stub server whose
# response carries the same shape as the real one.
# ---------------------------------------------------------------------------

BENCH_Q = 72057594037928897
BENCH_EVCQ = (1 << 20) + 51
# one (a, c1) slot per coefficient: `a` is a ring element, `c1` a scalar
BENCH_PROOF = {name: [[tuple([1 % BENCH_EVCQ] * N3), 2 % BENCH_EVCQ]]
               * N3
               for name in
               ("A", "A_hat", "B", "B_hat", "C", "C_hat", "D", "D_hat",
                "F")}


_STUB_PAIR = None    # the fixed pair the stub server returns


def _stub_pair():
    """THE pair the stub server returns: one fixed ciphertext pair, so
    a test can pass the very same object as the benchmark's reference
    "direct" pair and still exercise the exact-identity check."""
    return _STUB_PAIR


class _FakeRing:
    """Minimal stand-in for CiphertextRing: the benchmark reads .q and
    .n off it and serializes/wire-formats coefficient tuples."""

    def __init__(self, q, n):
        self.q, self.n = q, n

    def mul(self, a, b):
        raise AssertionError("the stub path must not do ring work")

    def lift_crt(self, coords):
        return tuple(c % self.q for c in coords)


class _StubStageBServer:
    """Stage B server stub: one traced evaluation whose output shape
    matches the real `response(with_trace=True)` contract."""

    instances = []

    def __init__(self, pk, ring, ct, ctp, evk):
        self.ring, self.ct, self.ctp, self.evk = ring, ct, ctp, evk
        self.traces = []
        _StubStageBServer.instances.append(self)

    def traced_evaluation(self):
        raise AssertionError("the stub must not recompute the trace")

    def response(self, with_trace=False):
        # a pair the benchmark can actually decrypt: any encryption of
        # the constant message under the fixture key
        u = _stub_pair()
        trace = {"u": u, "z": [[3] * len(u[0])] * 8}
        self.traces.append(trace)
        out = {"u": u, "z": trace["z"], "proof": BENCH_PROOF}
        if with_trace:
            out["trace"] = trace
        return out

    def wire_statement(self, trace):
        return {0: tuple(trace["u"][0]), 1: tuple(trace["z"][0])}

    def witness(self, trace):
        return {}


@pytest.fixture
def bench_stack(ring, bgv, monkeypatch):
    """A benchmark stack without any CRS: real BGV keys, a real Stage A
    prover-free statement builder and stub Stage B server / client
    acceptance, so the orchestration can be observed cheaply."""
    import benchmarks.benchmark_stages as bm

    evk = bgv.relin_key()
    stub_ring = _FakeRing(bgv.p.q, bgv.p.n)
    global _STUB_PAIR
    _STUB_PAIR = bgv.encrypt(bgv.pk, 5040)
    stack = SimpleNamespace(
        bgv=bgv, evk=evk, ring=stub_ring,
        sa_vk=None, sb_vk=None, sa_prover=None,
        c_b=object(), sb_pk=None, timing={}, sizes={})
    fake_circuit_id = "0123456789abcdef"

    monkeypatch.setattr(bm.sbc, "StageBServer", _StubStageBServer)
    monkeypatch.setattr(bm.sbc_client, "stage_b_circuit_id",
                        lambda circuit: fake_circuit_id)

    def parse(obj, r, expected_id=None, circuit=None):
        assert expected_id == fake_circuit_id, \
            "the benchmark must parse with its trusted circuit identity"
        u = tuple(tuple(x) for x in obj["u"])
        z = tuple(tuple(x) for x in obj["z"])
        return u, z, obj["proof"]

    def statement(r, ct, ctp, evk_, u, z):
        return {"u": u, "z": z}

    def open_and_verify(vkey, statement_, parsed_proof):
        # the stub "verifier" records what it was asked to verify
        open_and_verify.calls.append((statement_, parsed_proof))
        return True

    open_and_verify.calls = []
    monkeypatch.setattr(bm.sbc_client, "parse_stage_b_response", parse)
    monkeypatch.setattr(bm.sbc_client, "stage_b_statement", statement)
    monkeypatch.setattr(bm, "session_open_and_verify", open_and_verify)

    def _check_ok(bgv_, ring_, ct, ctp, decrypted, what, expected=None):
        _check_ok.calls.append(what)
        return tuple(expected) if expected is not None else ()

    _check_ok.calls = []
    monkeypatch.setattr(bm, "_check_decrypted", _check_ok)
    return SimpleNamespace(stack=stack, ring=stub_ring, bgv=bgv,
                           open_and_verify=open_and_verify,
                           check_ok=_check_ok)


def test_benchmark_online_window_closes_before_post_processing(
        bench_stack):
    """The outer online timer must stop immediately after the output
    decryption: validation, noise measurement and size accounting all
    happen after it, and the timer is never stopped late by the
    caller."""
    import benchmarks.benchmark_stages as bm

    stack, ring = bench_stack.stack, bench_stack.ring
    a_poly, b_poly, expected = bm.shared_inputs()
    ct, ctp, _, _ = bm.fresh_pair(stack, ring, a_poly, b_poly)
    events = []
    res = bm.direct_once(stack, ring, ct, ctp, expected, events)
    assert events == ["online_start", "online_stop"], \
        "the direct path must open and close its own online window"
    # the online figure is exactly the sum of the timed phases, so no
    # post-processing time can be hidden inside it
    assert res["online_s"] == pytest.approx(
        res["evaluation_s"] + res["framing_s"] + res["client_parse_s"]
        + res["client_stmt_s"] + res["decrypt_after_accept_s"])
    # every path closes its window before any check runs: the stub
    # validator only sees calls after "online_stop"
    bench_stack.check_ok.calls.clear()
    sb_events = []
    res = bm.stage_b_once(stack, ring, ct, ctp, expected,
                          direct_pair=_stub_pair(),
                          events=sb_events)
    events = sb_events
    assert events == ["online_start", "online_stop"]
    assert bench_stack.check_ok.calls == ["stage_b"]
    assert res["online_s"] == pytest.approx(
        res["server_s"] + res["framing_s"] + res["client_parse_s"]
        + res["client_stmt_s"] + res["verify_s"]
        + res["decrypt_after_accept_s"])


def test_benchmark_validation_covers_all_n_coefficients(bgv, ring):
    """A plaintext that differs in a NON-CONSTANT coefficient is
    refused, and the fixed expected product has exactly one nonzero
    coefficient."""
    import benchmarks.benchmark_stages as bm

    ct = bgv.encrypt(bgv.pk, 70)
    ctp = bgv.encrypt(bgv.pk, 72)
    good = [5040] + [0] * (ring.n - 1)
    bm._check_decrypted(bgv, ring, ct, ctp, good, "fixed",
                        bm.EXPECTED_PRODUCT)
    assert bm.EXPECTED_PRODUCT == (5040,) + (0,) * (ring.n - 1)
    with pytest.raises(bm.BenchmarkCheckError):
        bm._check_decrypted(bgv, ring, ct, ctp,
                            [5040] + [1] + [0] * (ring.n - 2), "fixed",
                            bm.EXPECTED_PRODUCT)


def test_benchmark_shared_inputs_identical_across_paths(bench_stack):
    """All three paths measure the same operation: they encrypt the
    SAME message vectors, and the direct and Stage B paths share one
    input pair so their ciphertext outputs are comparable."""
    import benchmarks.benchmark_stages as bm

    stack, ring = bench_stack.stack, bench_stack.ring
    a_poly, b_poly, expected = bm.shared_inputs()
    assert a_poly == (70,) + (0,) * (ring.n - 1)
    assert b_poly == (72,) + (0,) * (ring.n - 1)
    assert expected == (5040,) + (0,) * (ring.n - 1)
    # the independent oracle agrees with the fixed expected product on
    # a fresh draw of the shared messages
    ct, ctp, messages, prod = bm.fresh_pair(stack, ring, a_poly, b_poly)
    assert messages == (a_poly, b_poly)
    assert prod == expected
    # Stage B runs exactly ONE traced evaluation per repetition
    _StubStageBServer.instances.clear()
    bm.stage_b_once(stack, ring, ct, ctp, expected,
                    direct_pair=_stub_pair())
    assert len(_StubStageBServer.instances) == 1
    assert len(_StubStageBServer.instances[0].traces) == 1


def test_benchmark_pair_identical_check_is_exact(bench_stack):
    """The direct-vs-Stage B identity claim is checked coefficient by
    coefficient and refuses any difference."""
    import benchmarks.benchmark_stages as bm

    n = bench_stack.ring.n
    pair = (tuple([1] * n), tuple([2] * n))
    bm._check_pair_identical(pair, (tuple([1] * n), tuple([2] * n)),
                             "same")
    with pytest.raises(bm.BenchmarkCheckError):
        bm._check_pair_identical(pair, (tuple([1] * n),
                                        tuple([3] * n)), "differs")


def test_benchmark_diagnostic_bytes_come_from_the_same_response(
        bench_stack, monkeypatch):
    """The diagnostic total and its increment are both measured from
    the SAME normal response, so the increment is exactly the
    difference between the two serializations of that one response."""
    import benchmarks.benchmark_stages as bm

    stack, ring = bench_stack.stack, bench_stack.ring
    ct, ctp, _, expected = bm.fresh_pair(stack, ring)

    class _PayloadSpy:
        """Captures the payload objects the benchmark serializes."""

        def __init__(self, real_dumps):
            self.seen = []
            self._real = real_dumps

        def __call__(self, obj, **kw):
            self.seen.append(obj)
            return self._real(obj, **kw)

    spy = _PayloadSpy(json.dumps)
    monkeypatch.setattr(bm.json, "dumps", spy)
    res = bm.stage_b_once(stack, ring, ct, ctp, expected,
                          with_diag_stmt=True,
                          direct_pair=_stub_pair())
    sizes = res["sizes"]
    normal = sizes["response_bytes_json"]
    diag = sizes["diagnostic_response_bytes_json"]
    assert diag > normal, "the diagnostic response must be larger"
    assert sizes["diagnostic_increment_bytes_json"] == diag - normal
    # the diagnostic statement is extra traffic: the normal response
    # must not carry it, and the increment must equal the diagnostic
    # payload's own contribution
    # exactly one payload carries the diagnostic statement, it is the
    # normal payload plus that one field, and the reported normal figure
    # is the size of the payload WITHOUT it (same response object)
    diag_payloads = [p for p in spy.seen if "wire_statement" in p]
    assert len(diag_payloads) == 1
    diag_payload = diag_payloads[0]
    normal_payload = {k: v for k, v in diag_payload.items()
                      if k != "wire_statement"}
    assert "wire_statement" not in normal_payload
    assert diag - normal == len(json.dumps(diag_payload,
                                           sort_keys=True).encode()) \
        - len(json.dumps(normal_payload, sort_keys=True).encode())
    assert normal == len(json.dumps(normal_payload,
                                    sort_keys=True).encode())
    # the diagnostic statement is diagnostic traffic only: the normal
    # response never carries it
    assert normal_payload.keys() == {"u", "z", "proof", "circuit_id"}
