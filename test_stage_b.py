"""Session 7 tests -- the composed Stage B relinearization circuit.

One circuit folds the Stage A tensor (intermediate d0/d1/d2), the
Session-6 digit bridge (bytes, native reconstruction, comparator) and
the switch under the client's expected evaluation key, proved with the
generic nine-element engine and verified with the generic verifier on
its own expected parameters and key.

Run with:  .venv/bin/python -m pytest test_stage_b.py -v
"""
import random
import time
from types import SimpleNamespace

import pytest

from circuit_qrp import GenericQRP
from digit_bridge_circuit import digit_views
from encoding_bgv import BGVEncryption, BGVParams, _decompose_coeffs
from encoding_regev import RegevParams
from encoding_ring_mult import CiphertextRing
from nine_wire_proof import PROOF_FIELDS, NineWireProver, NineWireSetup
from stage_b_circuit import (StageBServer, build_stage_b_circuit,
                             measure_stage_b_rows, open_stage_b_session,
                             stage_b_scalar_constraints,
                             to_nine_wire_circuit, wire_index_lists,
                             W_ONE)

# Demo 3 parameters (rinocchio_faithful.demo_cardiac_output).
T3 = 1 << 16
Q3 = 72057594037928897          # prime, 2^56 + 961, = 1 (mod 64)
M3 = 57
N3 = 32
ENCQ = (1 << 190) + 51          # outer Regev encoding modulus
SEED = 20270107
RNG = random.Random(0xB7A5)     # test-only seeded randomness


@pytest.fixture(scope="module")
def ring():
    return CiphertextRing(Q3, N3, rng=random.Random(SEED + 1))


@pytest.fixture(scope="module")
def circuit(ring):
    c, wires = build_stage_b_circuit(ring, m=M3, q_host=Q3)
    return c, wires


class TestStructure:
    def test_row_count_measured(self, circuit):
        c, _ = circuit
        total, groups = measure_stage_b_rows(c)
        # the spec's straightforward count, group by group
        assert total == 4 + 57 + 8 + 1 + 57 + 1 + 16 + 2
        assert groups["tensor"] == 4
        assert groups["bit"] == 57
        assert groups["byte"] == 8
        assert groups["reconstruct"] == 1
        assert groups["cmp_prefix"] == 57
        assert groups["cmp_final"] == 1
        assert groups["digit_key"] == 16
        assert groups["output_eq"] == 2
        assert not any(g.startswith("other") for g in groups)

    def test_wire_roles(self, circuit):
        c, w = circuit
        assert c.roles[0] == "input"              # fixed wire 0 = ONE
        assert all(c.roles[k] == "input"
                   for k in w["inputs"] + w["z"] + w["D"] + w["P"])
        assert all(c.roles[k] == "output" for k in w["u"])
        for name in ("w", "d0", "d1", "d2", "b", "p", "pb", "pa"):
            ids = w[name]
            assert all(c.roles[k] == "witness"
                       for k in ([ids] if isinstance(ids, int) else ids))

    def test_d2_shared_with_digit_gadget(self, circuit):
        # the SAME d2 wire feeds the tensor block and the reconstruction
        c, w = circuit
        hits = [name for name, l, r, o in c.constraints
                if w["d2"] in l or w["d2"] in r or w["d2"] in o]
        assert "g3_d2" in hits and "reconstruct" in hits

    def test_layout_stable(self):
        ix = wire_index_lists()
        assert ix["one"] == W_ONE
        assert ix["w"] == 47 and ix["pb"] == list(range(165, 173))


class TestHonestAssignment:
    def _full(self, ring, circuit, ct, ctp, evk):
        c, _w = circuit
        server = StageBServer(None, ring, ct, ctp, evk)
        trace = server.traced_evaluation()
        a = [None] * c.n_wires
        st = server.wire_statement(trace)
        for k, v in st.items():
            a[k] = v
        for k, v in server.witness(trace).items():
            a[k] = v
        assert all(v is not None for v in a)
        return a, trace, server

    def test_honest_satisfies_every_row(self, ring, circuit):
        c, _w = circuit
        bgv = BGVEncryption(BGVParams(t=T3, q=Q3, n=N3))
        bgv.keygen()
        evk = bgv.relin_key()
        ct = bgv.encrypt(bgv.pk, 70)
        ctp = bgv.encrypt(bgv.pk, 72)
        a, trace, _ = self._full(ring, circuit, ct, ctp, evk)
        GenericQRP(ring, c).check_assignment(a)

    def test_tensor_component_tamper_fails(self, ring, circuit):
        c, w = circuit
        bgv = BGVEncryption(BGVParams(t=T3, q=Q3, n=N3))
        bgv.keygen()
        evk = bgv.relin_key()
        ct = bgv.encrypt(bgv.pk, 70)
        ctp = bgv.encrypt(bgv.pk, 72)
        a, trace, _ = self._full(ring, circuit, ct, ctp, evk)
        bad = list(a)
        bad[w["d0"]] = tuple((x + 1) % ring.q for x in bad[w["d0"]])
        with pytest.raises(ValueError):
            GenericQRP(ring, c).check_assignment(bad)


class TestEndToEnd:
    """One full-size honest execution with the real encrypted inputs:
    verify BEFORE decrypting to 5040, and compare the output polynomials
    with the normal BGV evaluator under the same key."""

    @pytest.fixture(scope="class")
    def stack(self, ring):
        t0 = time.perf_counter()
        rng = random.Random(SEED)
        # circuit-specific setup: fresh gate points and CRS for the
        # composed circuit (Stage A keeps its own baseline)
        c, wires = build_stage_b_circuit(ring, m=M3, q_host=Q3)
        gates, _ix = stage_b_scalar_constraints(ring, m=M3, q_host=Q3)
        c9 = to_nine_wire_circuit(ring, gates)
        gp = tuple(ring.sample_unit() for _ in range(c9.n_gates))
        params = RegevParams(q=Q3, Q=ENCQ, n=N3, depth=3, sigma=1,
                             lin_coeffs=Q3)
        setup = NineWireSetup(ring, c9, params, rng, gate_points=gp)
        bgv = BGVEncryption(BGVParams(t=T3, q=Q3, n=N3))
        bgv.keygen()
        evk = bgv.relin_key()
        return SimpleNamespace(ring=ring, c=c, wires=wires, setup=setup,
                               pk=setup.public_key(),
                               vk=setup.verification_key(),
                               bgv=bgv, evk=evk,
                               setup_secs=time.perf_counter() - t0)

    def _client(self, stack, a=70, b=72):
        bgv = stack.bgv
        ct = bgv.encrypt(bgv.pk, a)
        ctp = bgv.encrypt(bgv.pk, b)
        server = StageBServer(stack.pk, stack.ring, ct, ctp, stack.evk)
        return server, ct, ctp

    def test_honest_full_size_verify_then_decrypt(self, stack):
        server, ct, ctp = self._client(stack)
        resp = server.response()
        u, z, proof = resp["u"], resp["z"], resp["proof"]
        assert set(proof) == set(PROOF_FIELDS)
        session = open_stage_b_session(stack.vk, stack.ring, ct, ctp,
                                       stack.evk, u, z)
        assert session.verify(proof) is True
        # no gate replay, no switch, no digit extraction in the verifier
        assert session.calls["gate"] == 0
        # decrypt ONLY after acceptance
        plain = stack.bgv.decrypt(u)
        assert plain[0] % T3 == 70 * 72 % T3
        assert all(v == 0 for v in plain[1:])

    def test_matches_normal_evaluator_same_key(self, stack):
        server, ct, ctp = self._client(stack)
        resp = server.response()
        # the ordinary BGV multiply under the SAME key
        ref = stack.bgv.multiply(ct, ctp)
        assert tuple(resp["u"][0]) == tuple(ref[0])
        assert tuple(resp["u"][1]) == tuple(ref[1])
        # and the traced switch agrees with the public static routine
        d0, d1, d2 = BGVEncryption.tensor_product(ct, ctp, N3, Q3)
        u0, u1 = BGVEncryption.relin_switch(d0, d1, d2, stack.evk,
                                            N3, Q3, 8)
        assert tuple(resp["u"]) == (u0, u1)

    def test_changed_output_component_rejected(self, stack):
        server, ct, ctp = self._client(stack)
        resp = server.response()
        z, proof = resp["z"], resp["proof"]
        for i in (0, 1):
            u = [resp["u"][0], resp["u"][1]]
            u[i] = tuple((x + 1) % Q3 for x in u[i])
            session = open_stage_b_session(stack.vk, stack.ring, ct, ctp,
                                           stack.evk, u, z)
            assert session.verify(proof) is False

    def test_changed_aux_vector_rejected(self, stack):
        server, ct, ctp = self._client(stack)
        resp = server.response()
        z = list(resp["z"])
        z[3] = tuple((x + 1) % Q3 for x in z[3])
        session = open_stage_b_session(stack.vk, stack.ring, ct, ctp,
                                       stack.evk, resp["u"], z)
        assert session.verify(resp["proof"]) is False

    def test_changed_key_rejected(self, stack):
        server, ct, ctp = self._client(stack)
        resp = server.response()
        evk = [list(p) for p in stack.evk]
        evk[5][0] = tuple((x + 1) % Q3 for x in evk[5][0])
        session = open_stage_b_session(stack.vk, stack.ring, ct, ctp,
                                       evk, resp["u"], resp["z"])
        assert session.verify(resp["proof"]) is False

    def test_changed_input_rejected(self, stack):
        server, ct, ctp = self._client(stack)
        resp = server.response()
        ct_bad = (tuple((x + 1) % Q3 for x in ct[0]), ct[1])
        session = open_stage_b_session(stack.vk, stack.ring, ct_bad, ctp,
                                       stack.evk, resp["u"], resp["z"])
        assert session.verify(resp["proof"]) is False

    def test_proof_field_tamper_rejected(self, stack):
        server, ct, ctp = self._client(stack)
        resp = server.response()
        for name in PROOF_FIELDS:
            bad = dict(resp["proof"])
            # proof[name] is the n-tuple of per-slot LWE encodings
            # ((a_0..a_{n-1}), inner); shift ONE slot's ciphertext into
            # the open range so the syntactic image check rejects it.
            slots = list(bad[name])
            s0 = list(slots[0])
            a = list(s0[0])
            a[0] = Q3                         # outside Z_Q (Q3 < Q)
            s0[0] = (tuple(a), s0[1])
            slots[0] = tuple(s0)
            bad[name] = tuple(slots)
            session = open_stage_b_session(stack.vk, stack.ring, ct, ctp,
                                           stack.evk, resp["u"], resp["z"])
            # rejected either by the syntactic image check (ValueError)
            # or by a failed identity (False); never accepted.
            try:
                ok = session.verify(bad)
            except ValueError:
                ok = False
            assert ok is False, name

    def test_cross_execution_mismatch_rejected(self, stack):
        """Accidental mismatch: the response of two different
        executions (different randomness) must not verify together."""
        s1, ct1, ctp1 = self._client(stack)
        r1 = s1.response()
        s2, ct2, ctp2 = self._client(stack)
        r2 = s2.response()
        session = open_stage_b_session(stack.vk, stack.ring, ct1, ctp1,
                                       stack.evk, r2["u"], r2["z"])
        assert session.verify(r1["proof"]) is False