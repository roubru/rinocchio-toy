"""Session 7 tests -- the composed Stage B relinearization circuit.

One circuit folds the Stage A tensor (intermediate d0/d1/d2), the
Session-6 digit bridge (bytes, native reconstruction, comparator) and
the switch under the client's expected evaluation key, proved with the
generic nine-element engine and verified with the generic verifier on
its own expected parameters and key.

Run with:  .venv/bin/python -m pytest tests/test_stage_b.py -v
"""
import random
import time
from types import SimpleNamespace

import pytest

from rinocchio.circuit_qrp import GenericQRP
from rinocchio.digit_bridge_circuit import digit_views
from rinocchio.encoding_bgv import BGVEncryption, BGVParams, _decompose_coeffs
from rinocchio.encoding_regev import RegevParams
from rinocchio.encoding_ring_mult import CiphertextRing
from rinocchio.nine_wire_proof import PROOF_FIELDS, NineWireProver, NineWireSetup
from rinocchio.stage_b_circuit import (N_WIRES, StageBServer, build_stage_b_circuit,
                             measure_stage_b_rows, open_stage_b_session,
                             ring_to_scalar_gates, stage_b_scalar_constraints,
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


@pytest.fixture(scope="module")
def compiled_pair(ring):
    """The canonical ring circuit together with its deterministically
    compiled scalar description and the engine circuit derived from it
    (Session 7.5 equivalence testing; no setup, no proofs)."""
    c, wires = build_stage_b_circuit(ring, m=M3, q_host=Q3)
    gates, ix = stage_b_scalar_constraints(ring, m=M3, q_host=Q3)
    c9 = to_nine_wire_circuit(ring, gates)
    return SimpleNamespace(c=c, wires=wires, gates=gates, ix=ix, c9=c9)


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


# ---------------------------------------------------------------------------
# Session 7.5: compiler equivalence -- the scalar-coefficient circuit
# consumed by the engine must be the DETERMINISTIC COMPILE of the
# canonical ring circuit, constraint for constraint.  These tests are
# lightweight: no setup, no proof generation.
# ---------------------------------------------------------------------------

class TestCompilerEquivalence:
    """The compiled scalar circuit is checked against the canonical
    ring circuit gate by gate: count, order, wires, roles, the fixed
    ONE wire, all three linear forms, coefficients mod q and the
    SEMANTIC equality of every row (both on the honest assignment and
    on assignments that must violate rows)."""

    @staticmethod
    def _ev_ring(ring, form, a):
        """A ring form over the assignment: sum of ring products
        coeff (*) wire (the canonical gate semantics)."""
        acc = None
        for w, coeff in form.items():
            prod = ring.mul(a[w], coeff)
            acc = prod if acc is None else tuple(
                (x + y) % ring.q for x, y in zip(acc, prod))
        return acc if acc is not None else (0,) * ring.n

    @staticmethod
    def _ev_scalar(form, a):
        """A compiled scalar form over the SAME assignment.  A wire's
        value is its full R element; the compiled coefficient is the
        scalar (slot-0) content of the ring coefficient, so the term
        contributes coeff * wire coefficientwise -- exactly the
        nine-wire selector arithmetic the engine performs on every CRT
        coordinate of slot 0."""
        acc = [0] * N3
        for w, v in form.items():
            acc = [(x + v * y) % Q3 for x, y in zip(acc, a[w])]
        return acc

    @staticmethod
    def _gate_residual_ring(ring, row, a):
        """l * r - o in R for one canonical row (ring product)."""
        name, L, R, O = row
        l = TestCompilerEquivalence._ev_ring(ring, L, a)
        r = TestCompilerEquivalence._ev_ring(ring, R, a)
        o = TestCompilerEquivalence._ev_ring(ring, O, a)
        return ring.sub(ring.mul(l, r), o)

    @staticmethod
    def _gate_residual_scalar(gate, a):
        """l * r - o coefficientwise for one compiled row."""
        name, L, R, O = gate
        l = TestCompilerEquivalence._ev_scalar(L, a)
        r = TestCompilerEquivalence._ev_scalar(R, a)
        o = TestCompilerEquivalence._ev_scalar(O, a)
        return [(x * y - z) % Q3 for x, y, z in zip(l, r, o)]

    def _violated(self, ring, c, gates, a):
        """(rows violated in the canonical ring circuit, rows violated
        in the compiled scalar circuit) for one assignment.  The two
        sets must be EQUAL for every assignment: that equality is the
        semantic preservation the Session 7.5 correction guarantees.

        Both references evaluate the SAME gate semantics: a form is a
        sum of products of wire values with coefficients, and a gate
        residual vanishes exactly when every product is the negacyclic
        ring product (as GenericQRP.check_assignment checks) and the
        compiled coefficient is the slot-0 scalar of the ring
        coefficient.  Equality of the violation sets is therefore the
        semantic-preservation statement itself."""
        vr = set()
        for row in c.constraints:
            if any(x % Q3 for x in self._gate_residual_ring(ring, row, a)):
                vr.add(row[0])
        coords = [ring.crt_coords(v) for v in a]
        vs = set()
        for gate in gates:
            if any(self._gate_residual_scalar(gate, coords)):
                vs.add(gate[0])
        return vr, vs

    def test_gate_count_and_order(self, compiled_pair):
        c, gates, c9 = compiled_pair.c, compiled_pair.gates, compiled_pair.c9
        assert len(gates) == c.gate_count() == c9.n_gates
        assert [g[0] for g in gates] == [r[0] for r in c.constraints]
        # every constraint group is covered by the comparison
        total, groups = measure_stage_b_rows(c)
        assert total == 146
        for group in ("tensor", "bit", "byte", "reconstruct",
                      "cmp_prefix", "cmp_final", "digit_key", "output_eq"):
            assert groups[group] > 0

    def test_wires_roles_and_one_wire(self, compiled_pair):
        c, w, c9 = compiled_pair.c, compiled_pair.wires, compiled_pair.c9
        # wire identifiers and numbering are preserved by the compile
        assert c9.n_wires == c.n_wires == N_WIRES
        assert c9.public_inputs == (0,) + tuple(
            w["inputs"]) + tuple(w["z"]) + tuple(w["D"]) + tuple(w["P"])
        assert tuple(c9.public_outputs) == tuple(w["u"])
        # roles: wire 0 is the fixed ONE wire in BOTH representations
        assert c.roles[0] == "input" and c.wire_names[0] == "ONE"
        assert c9.roles[0] == "one"
        for k in range(N_WIRES):
            if k == 0:
                continue
            ring_role = c.roles[k]
            engine_role = ("input" if ring_role == "input"
                           else "output" if ring_role == "output"
                           else "mid")
            assert c9.roles[k] == engine_role, \
                f"wire {k} role drift: {ring_role} vs {c9.roles[k]}"

    def test_linear_forms_coefficientwise(self, compiled_pair):
        """Every gate's left/right/output forms match after the
        deterministic scalar conversion: a ring coefficient contributes
        its slot-0 scalar, nonzero entries only, mod q."""
        c, _w, gates = (compiled_pair.c, compiled_pair.wires, compiled_pair.gates)
        for row, (name, L, R, O) in zip(c.constraints, gates):
            rname, rL, rR, rO = row
            assert rname == name
            for rform, sform in ((rL, L), (rR, R), (rO, O)):
                expect = {}
                for k, coeff in rform.items():
                    assert all(x == 0 for x in coeff[1:]), \
                        f"{name}: non-constant coefficient on wire {k}"
                    v = coeff[0] % Q3
                    if v:
                        expect[k] = v
                assert sform == expect, f"{name}: form drift"

    def test_honest_assignment_satisfies_both(self, compiled_pair, ring):
        """The traced honest assignment satisfies every row in the
        canonical ring circuit (the reference) and, with the SAME wire
        values, every compiled scalar row."""
        c, gates = compiled_pair.c, compiled_pair.gates
        bgv = BGVEncryption(BGVParams(t=T3, q=Q3, n=N3))
        bgv.keygen()
        evk = bgv.relin_key()
        ct = bgv.encrypt(bgv.pk, 70)
        ctp = bgv.encrypt(bgv.pk, 72)
        server = StageBServer(None, ring, ct, ctp, evk)
        trace = server.traced_evaluation()
        a = [None] * c.n_wires
        for k, v in server.wire_statement(trace).items():
            a[k] = v
        for k, v in server.witness(trace).items():
            a[k] = v
        GenericQRP(ring, c).check_assignment(a)     # canonical reference
        vr, vs = self._violated(ring, c, gates, a)
        assert not vr and not vs

    def test_equality_rows_semantically_enforced(self, compiled_pair, ring):
        """A wire value that breaks a linear equality must violate the
        COMPILED row too -- the compiled equality rows are genuine
        enforced gates (R = O = ONE), not vacuous forms.  Each group's
        rows are perturbed at one representative wire."""
        c, w, gates = (compiled_pair.c, compiled_pair.wires,
                       compiled_pair.gates)
        one = (1,) + (0,) * (N3 - 1)
        # honest assignment as the base
        bgv = BGVEncryption(BGVParams(t=T3, q=Q3, n=N3))
        bgv.keygen()
        ct = bgv.encrypt(bgv.pk, 70)
        ctp = bgv.encrypt(bgv.pk, 72)
        server = StageBServer(None, ring, ct, ctp, bgv.relin_key())
        trace = server.traced_evaluation()
        a = [None] * c.n_wires
        for k, v in server.wire_statement(trace).items():
            a[k] = v
        for k, v in server.witness(trace).items():
            a[k] = v
        # representative perturbations, one per equality-row group
        probes = {
            "byte": w["P"][0],
            "reconstruct": w["D"][3],
            "cmp_final": w["p"][9],
            "output_eq": w["u"][0],
            "tensor": w["d0"],
        }
        for group, wid in probes.items():
            bad = list(a)
            bad[wid] = tuple((x + 1) % Q3 for x in bad[wid])
            vr, vs = self._violated(ring, c, gates, bad)
            assert vr == vs and vr, \
                f"group {group}: ring/scalar violation sets differ"
        # the fixed ONE wire itself: a server-chosen ONE = 2 must break
        # EVERY equality row in BOTH representations identically -- the
        # add_linear rows get residual (ONE-1) and the bit rows get
        # -(ONE-1) from their right-side ONE coefficient.
        bad = list(a)
        bad[W_ONE] = (2,) + (0,) * (N3 - 1)
        vr, vs = self._violated(ring, c, gates, bad)
        assert vr == vs
        # every equality-row group must appear in the violated set:
        # add_linear groups through the +ONE residual and the bit rows
        # through their right-side ONE.
        violated_groups = set()
        for name in vr:
            for prefix in ("bit_", "byte_", "reconstruct", "cmp_final",
                           "out_"):
                if name.startswith(prefix):
                    violated_groups.add(prefix)
        assert {"bit_", "byte_", "reconstruct", "cmp_final",
                "out_"} <= violated_groups

    def test_scalar_conversion_of_ring_coefficients(self, compiled_pair):
        """The scalar content of negative ring scalars (q - 2^r,
        q - 256^k) is exactly the host scalar mod q, and the conversion
        drops zero contributions (no phantom terms)."""
        c, w, gates = (compiled_pair.c, compiled_pair.wires,
                       compiled_pair.gates)
        gd = dict((name, (L, R, O)) for name, L, R, O in gates)
        rd = dict((row[0], (row[1], row[2], row[3]))
                  for row in c.constraints)
        q = Q3   # ring circuit built with q_host = Q3
        # byte_0: the b wires carry -(2^r) for r = 0..7 (mod q)
        L, R, O = gd["byte_0"]
        for k in range(8):
            i = 8 * 0 + k
            if i >= M3:
                break
            rform = rd["byte_0"][0]
            assert rform[w["b"][i]][0] == (q - (1 << k)) % Q3
            assert L[w["b"][i]] == (q - (1 << k)) % Q3
        # reconstruct: D_k carries -(256^k)
        L, R, O = gd["reconstruct"]
        for k in range(8):
            wid = w["D"][k]
            assert L[wid] == (Q3 - 256 ** k % Q3) % Q3
        # wire 0 (fixed ONE): add_linear folds the compiler's +ONE into
        # the ONE-wire coefficient of the left form (L[0] == 1 here
        # because none of these rows had a wire-0 term before folding);
        # the right and output sides are the pure ONE.
        for name in ("byte_0", "reconstruct", "cmp_final", "out_u0",
                     "out_u1"):
            L, R, O = gd[name]
            assert L.get(0) == 1 and R == {0: 1} and O == {0: 1}, name
            assert rd[name][2] == {0: (1,) + (0,) * (N3 - 1)}
        # the bit rows keep their right-side ONE with value -1 (the
        # b*(b-1) form) and an EMPTY output form -- the conversion
        # must not silently invent an identity there
        L, R, O = gd["bit_0"]
        assert R == {w["b"][0]: 1, 0: Q3 - 1} and O == {}

    def test_derivation_is_deterministic(self, compiled_pair, ring):
        """stage_b_scalar_constraints is exactly ring_to_scalar_gates
        applied to the canonical circuit: rebuilding it cannot drift."""
        c, _w, gates = (compiled_pair.c, compiled_pair.wires, compiled_pair.gates)
        again = ring_to_scalar_gates(c)
        assert again == gates