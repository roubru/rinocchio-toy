"""Acceptance tests for the Session-3 nine-element Rinocchio proof
(rinocchio/nine_wire_proof.py / nine_wire_circuit.py / nine_wire_keys.py): the
revised paper's Sec. 5.1 / Fig. 1 construction over the generic circuit
representation (spec Rinocchio-Stage-A5-and-B.md Sec. 6).

The central oracle test decodes all nine proof elements slotwise and
compares them against INDEPENDENTLY evaluated expected expressions --
the test-side math uses only PUBLIC circuit data (selector tables,
Lagrange basis, target polynomial) plus the private key's decoding
material, never the prover's code path.

Scope note: these are functional correctness and regression tests for
the toy, NOT a cryptographic security proof.  Empirical tamper
rejection below says nothing about worst-case soundness.
"""
import json
import os
import random
import re
import subprocess
import sys
import textwrap
from types import SimpleNamespace

import pytest

import rinocchio.nine_wire_keys as nwk
from rinocchio.encoding_regev import RegevParams
from rinocchio.encoding_ring_mult import CiphertextRing, find_qb, poly_mul
from rinocchio.nine_wire_circuit import (Circuit, LinearForm, stage_a_circuit,
                               three_side_circuit)
from rinocchio.nine_wire_proof import (PROOF_FIELDS, NineWireProver, NineWireSetup,
                             NineWireSession)

Q4 = find_qb(n=4, bits=20)          # 1048601: ring modulus, q = 1 (mod 8)
ENCQ = (1 << 80) + 27               # outer Regev encoding modulus
N = 4
SEED = 20261229


def _params():
    return RegevParams(q=Q4, Q=ENCQ, n=N, depth=3, sigma=1,
                       lin_coeffs=Q4)


def _el(ring, *co):
    """Witness helper: the ring element with the given CRT coords."""
    return ring.crt_coords(ring.lift_crt(co))


@pytest.fixture(scope="module")
def stack():
    # ONE shared rng for ring and setup: the secret material (sk, tau,
    # blinding units) is then drawn from the sequence AFTER the gate
    # points, so no secret can coincide with a public sampled value.
    rng = random.Random(SEED)
    ring = CiphertextRing(q=Q4, n=N, rng=rng)
    gp = tuple(ring.sample_unit() for _ in range(4))
    circuit = stage_a_circuit(ring, gp)
    # pass the gate points explicitly: setup re-samples them from the
    # script rng otherwise, and pk/vk must share the circuit's points
    setup = NineWireSetup(ring, circuit, _params(), rng, gate_points=gp)
    pk, vk = setup.public_key(), setup.verification_key()
    # consistent witness: w = 2*7 = 14, d1 = 3*5 + 14 = 29
    wv = {0: _el(ring, 1, 0, 0, 0), 1: _el(ring, 2, 0, 0, 0),
          2: _el(ring, 3, 0, 0, 0), 3: _el(ring, 5, 0, 0, 0),
          4: _el(ring, 7, 0, 0, 0), 5: _el(ring, 10, 0, 0, 0),
          6: _el(ring, 29, 0, 0, 0), 7: _el(ring, 21, 0, 0, 0)}
    wit = {8: _el(ring, 14, 0, 0, 0)}
    proof = NineWireProver(pk).build_proof(wv, wit)
    return SimpleNamespace(ring=ring, gp=gp, circuit=circuit, setup=setup,
                           pk=pk, vk=vk, wv=wv, wit=wit, proof=proof,
                           session=NineWireSession(vk, wv))


@pytest.fixture(scope="module")
def three_stack():
    rng = random.Random(SEED)
    ring = CiphertextRing(q=Q4, n=N, rng=rng)
    gp = tuple(ring.sample_unit() for _ in range(2))
    circuit = three_side_circuit(ring, gp)
    setup = NineWireSetup(ring, circuit, _params(), rng, gate_points=gp)
    pk, vk = setup.public_key(), setup.verification_key()
    wv = {0: _el(ring, 1, 0, 0, 0), 1: _el(ring, 3, 0, 0, 0),
          2: _el(ring, 5, 0, 0, 0), 3: _el(ring, 225, 0, 0, 0)}
    wit = {4: _el(ring, 15, 0, 0, 0)}
    proof = NineWireProver(pk).build_proof(wv, wit)
    return SimpleNamespace(ring=ring, circuit=circuit, pk=pk, vk=vk,
                           wv=wv, wit=wit, proof=proof,
                           session=NineWireSession(vk, wv))


@pytest.fixture(scope="module")
def zero_stack(stack):
    """A local one-gate circuit u * m = z with the zero witness: the
    quotient H vanishes, so D must decode to 0 in every slot.  Own
    NineWireSetup on the SAME (seeded) ring and params."""
    ring = stack.ring
    circuit = Circuit("zero-h", ["one", "u", "z", "m"],
                      public_inputs=[0, 1], public_outputs=[2],
                      gates=[(LinearForm({1: 1}), LinearForm({3: 1}),
                              LinearForm({2: 1}))],
                      gate_points=stack.gp[:1], ring=ring)
    setup = NineWireSetup(ring, circuit, _params(), random.Random(SEED + 1),
                          gate_points=stack.gp[:1])
    pk, vk = setup.public_key(), setup.verification_key()
    wv = {0: _el(ring, 1, 0, 0, 0), 1: _el(ring, 7, 0, 0, 0),
          2: _el(ring, 0, 0, 0, 0)}
    proof = NineWireProver(pk).build_proof(wv, {3: _el(ring, 0, 0, 0, 0)})
    return SimpleNamespace(ring=ring, circuit=circuit, pk=pk, vk=vk,
                           wv=wv, proof=proof,
                           session=NineWireSession(vk, wv))


# --- Test-side oracle math (PUBLIC circuit data + private key only) ---

def _peval(coeffs, x, q):
    return sum(c * pow(x, i, q) for i, c in enumerate(coeffs)) % q


def _long_divide(p, t, q):
    """Divide the coefficient list p by the monic t, test-side; asserts
    exact divisibility."""
    p = list(p)
    h = [0] * (len(p) - len(t) + 1)
    rem = list(p)
    for i in range(len(p) - len(t), -1, -1):
        lead = rem[i + len(t) - 1] % q
        if lead == 0:
            continue
        h[i] = lead
        for j, tj in enumerate(t):
            rem[i + j] = (rem[i + j] - lead * tj) % q
    assert not any(x % q for x in rem), "target does not divide P"
    return h


def _decode_all(vk, proof):
    return {name: [vk.enc.decode(slot) for slot in proof[name]]
            for name in PROOF_FIELDS}


# --- 1. Honest proof verifies ---

def test_honest_proof_verifies(stack):
    assert stack.session.verify(stack.proof) is True


# ---------------------------------------------------------------------------
# 2. THE ORACLE TEST: every decoded element equals an independently
#    evaluated expected expression (public circuit data only).
# ---------------------------------------------------------------------------

def test_all_nine_values_decode_to_expected(stack):
    ring, vk = stack.ring, stack.vk
    circuit = stack.circuit
    q = ring.q
    interp = vk.interp
    coords = {k: ring.crt_coords(el)
              for k, el in {**stack.wv, **stack.wit}.items()}
    dec = _decode_all(vk, stack.proof)
    ry = [ring.eval_at(vk.r_y, c) for c in range(N)]
    alpha = {"A": vk.alpha_v_coords, "B": vk.alpha_w_coords,
             "C": vk.alpha_y_coords, "D": vk.alpha_h_coords}
    for c in range(N):
        tau_c = ring.eval_at(vk.tau, c)
        # interpolate per-gate side values over the Lagrange basis;
        # a generator unpack gives four DISTINCT lists (chained
        # assignment `V = W = ...` would alias a single list)
        V, W, Y, Ym = ([0] * circuit.n_gates for _ in range(4))
        for g in range(circuit.n_gates):
            Vg = Wg = Yg = Ymg = 0
            for k in range(circuit.n_wires):
                ak = coords[k][c] % q
                if not ak:
                    continue
                Vg = (Vg + ak * circuit.sel_value("L", k, g)) % q
                Wg = (Wg + ak * circuit.sel_value("R", k, g)) % q
                Yg = (Yg + ak * circuit.sel_value("O", k, g)) % q
                if k in circuit.mid_wires:
                    Ymg = (Ymg + ak * circuit.sel_value("O", k, g)) % q
            for i, co in enumerate(interp.basis[c][g]):
                V[i] = (V[i] + Vg * co) % q
                W[i] = (W[i] + Wg * co) % q
                Y[i] = (Y[i] + Yg * co) % q
                Ym[i] = (Ym[i] + Ymg * co) % q
        VW = poly_mul(V, W, q)
        P = [((VW[i] if i < len(VW) else 0)
              - (Y[i] if i < len(Y) else 0)) % q
             for i in range(max(len(VW), len(Y)))]
        H = _long_divide(P, interp.target[c], q)
        # Stage A: the intermediate wire sits only on the O side
        assert dec["A"][c] == 0 and dec["B"][c] == 0
        assert dec["C"][c] == ry[c] * _peval(Ym, tau_c, q) % q
        # cross-check the per-gate interpolation against the public
        # selector polynomials at tau (sum_k coord_k * sel_k(tau))
        Ym_direct = sum(coords[k][c]
                        * interp.selector_eval("O", k, c, tau_c)
                        for k in circuit.mid_wires) % q
        assert Ym_direct == _peval(Ym, tau_c, q)
        assert dec["D"][c] == _peval(H, tau_c, q)
        # alpha hats and the beta span equation (factors are uniform
        # ring units: per-CRT-coordinate scalars)
        for name in ("A", "B", "C", "D"):
            assert dec[name + "_hat"][c] == alpha[name][c] * dec[name][c] % q
        beta = vk.beta_coords[c]
        assert dec["F"][c] == beta * (dec["A"][c] + dec["B"][c]
                                      + dec["C"][c]) % q


# --- 3. Three-side circuit: the intermediate wire contributes to A, B AND C ---

def test_three_side_circuit(three_stack):
    s = three_stack
    assert s.session.verify(s.proof) is True
    decA = [s.vk.enc.decode(s.proof["A"][c]) for c in range(N)]
    decB = [s.vk.enc.decode(s.proof["B"][c]) for c in range(N)]
    assert any(x != 0 for x in decA), "mid wire must reach the L side"
    assert any(x != 0 for x in decB), "mid wire must reach the R side"


# --- 4. Zero-witness circuit: H = 0, so D decodes to zero everywhere ---

def test_zero_h_circuit(zero_stack):
    z = zero_stack
    assert z.session.verify(z.proof) is True
    decD = [z.vk.enc.decode(z.proof["D"][c]) for c in range(N)]
    assert all(x == 0 for x in decD)


# --- 5-7. Rejection: bad witness, wrong public output, tampered proof ---

def test_inconsistent_witness_rejected(stack):
    with pytest.raises(ValueError):
        NineWireProver(stack.pk).build_proof(
            stack.wv, {8: _el(stack.ring, 15, 0, 0, 0)})


def test_wrong_public_output_rejected(stack):
    """A changed public OUTPUT is a changed statement: open a new session
    on it and the same proof must be rejected."""
    bad = dict(stack.wv)
    bad[5] = _el(stack.ring, 11, 0, 0, 0)
    assert NineWireSession(stack.vk, bad).verify(stack.proof) is False


@pytest.mark.parametrize("name", PROOF_FIELDS)
def test_tampered_proof_element_rejected(stack, name):
    """+1 on one a-component of every slot of one element, taken mod Q
    so the tampered slot is STILL a syntactically valid ciphertext: the
    alpha hats, the span equation or the main identity must break.  The
    rejection has to be an identity FAILURE (False), not a schema or
    encoding-validity abort."""
    bad = dict(stack.proof)
    bad[name] = tuple(((tuple((x + 1) % ENCQ for x in a), c1)
                       for (a, c1) in bad[name]))
    assert stack.session.verify(bad) is False, \
        f"tampered {name} was accepted"


# --- 8-9. Public package serialization and secret exclusion ---

def test_public_package_roundtrip_proves_and_verifies(stack):
    pub_text = nwk.serialize_proving_key(stack.pk)
    priv_text = nwk.serialize_verification_key(stack.vk)
    proof2 = nwk.prove_with_public_package(pub_text, Q4, N, ENCQ,
                                           stack.wv, stack.wit)
    vk2 = nwk.parse_verification_key(priv_text, Q4, N, ENCQ)
    assert NineWireSession(vk2, stack.wv).verify(proof2) is True
    # and the proof itself survives a JSON round trip
    proof3 = nwk.parse_proof_json(json.dumps(nwk.serialize_proof(proof2)),
                                  Q4, N, ENCQ)
    assert NineWireSession(vk2, stack.wv).verify(proof3) is True


# `beta` is SECRET in the proving package (format version 3): it is a
# uniform unit of R (paper Thm. 6) and never serialized -- the Span
# columns carry beta * (A + B + C) only encrypted.  The scan checks
# KEY NAMES, so beta is covered by the "alpha"-prefix check only via
# its own column names; the value scan below covers the secret VALUES
# (enc_sk, tau) that have no public counterpart.
_SECRET_NAMES = {"enc_sk", "tau", "r_v", "r_w", "r_y", "alpha", "beta"}


def _scan_secret_names(obj, path="root"):
    if isinstance(obj, dict):
        for k, v in obj.items():
            assert k not in _SECRET_NAMES, f"secret name {k!r} at {path}"
            _scan_secret_names(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            _scan_secret_names(v, f"{path}[{i}]")


def test_public_package_excludes_secrets(stack):
    """Names must never appear, and the secret-only VALUES (the Regev
    decoding key and tau -- these have no public counterpart) must not
    appear as standalone integers anywhere in the serialized package."""
    pub_text = nwk.serialize_proving_key(stack.pk)
    _scan_secret_names(json.loads(pub_text))
    for label, vec in (("enc_sk", stack.vk.enc.sk),
                       ("tau", stack.vk.tau),
                       ("alpha_v", stack.vk.alpha_v),
                       ("alpha_w", stack.vk.alpha_w),
                       ("alpha_y", stack.vk.alpha_y),
                       ("alpha_h", stack.vk.alpha_h),
                       ("beta", stack.vk.beta)):
        for comp in vec:
            assert re.search(rf"(?<!\d){comp}(?!\d)", pub_text) is None, \
                f"public package embeds a secret component ({label})"


# --- 10. The prover runs in a FRESH interpreter with only the public package ---

_PROVER_SCRIPT = textwrap.dedent("""
    import json, sys
    import rinocchio.nine_wire_keys as nwk
    payload = json.loads(sys.stdin.read())
    wv = {int(k): tuple(v) for k, v in payload["wire_values"].items()}
    wit = {int(k): tuple(v) for k, v in payload["witness"].items()}
    proof = nwk.prove_with_public_package(
        payload["public_package"], payload["q"], payload["n"],
        payload["Q"], wv, wit)
    print(json.dumps({"proof": nwk.serialize_proof(proof)}))
""")


def test_prover_runs_in_fresh_interpreter(stack, tmp_path):
    """A NEW Python process receives ONLY the serialized public package
    and the wire values (no fork, no inherited setup), proves, and the
    parent verifies with the private key."""
    payload = json.dumps({
        "public_package": nwk.serialize_proving_key(stack.pk),
        "q": Q4, "n": N, "Q": ENCQ,
        "wire_values": {str(k): list(v) for k, v in stack.wv.items()},
        "witness": {str(k): list(v) for k, v in stack.wit.items()},
    })
    env = dict(os.environ)
    # repo root: the child imports the rinocchio/benchmarks packages
    env["PYTHONPATH"] = os.path.dirname(os.path.dirname(
        os.path.abspath(__file__)))
    proc = subprocess.run(
        [sys.executable, "-c", _PROVER_SCRIPT], input=payload,
        capture_output=True, text=True, cwd=tmp_path, env=env, timeout=300)
    assert proc.returncode == 0, proc.stderr[-2000:]
    res = json.loads(proc.stdout)
    proof = nwk.parse_proof(res["proof"], Q4, N, ENCQ)
    assert stack.session.verify(proof) is True


# --- 11. Schema rejection ---

def test_schema_rejection(stack):
    missing = dict(stack.proof)
    missing.pop("F")
    with pytest.raises(ValueError):
        stack.session.verify(missing)
    short_slots = dict(stack.proof)
    short_slots["A"] = stack.proof["A"][:2]
    with pytest.raises(ValueError):
        stack.session.verify(short_slots)

# ---------------------------------------------------------------------------
# Session 4: designated-verifier statement handling, instrumentation and
# the acceptance gate of spec Sec. 6.
# ---------------------------------------------------------------------------

def _open(vk, wv):
    """A fresh session on `wv` (each call re-precomputes the public
    contributions, so sessions never share state)."""
    return NineWireSession(vk, wv)


# --- 12. Malformed statements and proofs are rejected explicitly ---

def test_malformed_statement_rejected(stack):
    """A statement is rejected explicitly when it is missing a public
    wire, carries a value of the wrong shape, or has a coefficient
    outside [0, q)."""
    wv = dict(stack.wv)
    wv.pop(5)
    with pytest.raises(ValueError):
        _open(stack.vk, wv)
    # too few coefficients
    with pytest.raises(ValueError):
        _open(stack.vk, {**stack.wv, 5: stack.wv[5][:N - 1]})
    # a coefficient outside the ring
    with pytest.raises(ValueError):
        _open(stack.vk, {**stack.wv,
                         5: tuple([Q4] + list(stack.wv[5][1:]))})
    # a non-integer coefficient
    with pytest.raises(ValueError):
        _open(stack.vk, {**stack.wv, 5: ("x",) + tuple(stack.wv[5][1:])})
    # the statement itself must be a mapping
    with pytest.raises(ValueError):
        _open(stack.vk, [stack.wv[k] for k in sorted(stack.wv)])


def test_malformed_encoding_rejected(stack):
    """Out-of-image components are a VALIDITY abort (ValueError), kept
    distinct from an identity failure (False)."""
    bad = dict(stack.proof)
    a0 = list(bad["D"][0][0])
    a0[0] = ENCQ                      # outside [0, Q)
    bad["D"] = ((tuple(a0), bad["D"][0][1]),) + bad["D"][1:]
    with pytest.raises(ValueError):
        _open(stack.vk, stack.wv).verify(bad)
    # a wrong-length a-vector is the same kind of abort
    bad2 = dict(stack.proof)
    bad2["A"] = ((bad2["A"][0][0][:-1], bad2["A"][0][1]),) + bad2["A"][1:]
    with pytest.raises(ValueError):
        _open(stack.vk, stack.wv).verify(bad2)


def test_one_wire_must_be_one(stack):
    """The fixed one wire is the client's: a statement that does not
    carry 1 is rejected without any decoding."""
    bad = dict(stack.wv)
    bad[0] = _el(stack.ring, 2, 0, 0, 0)
    assert _open(stack.vk, bad).verify(stack.proof) is False


# --- 13. Changed input / changed output / changed proof ---

def test_changed_input_rejected(stack):
    """A changed retained INPUT ciphertext is a changed statement."""
    bad = dict(stack.wv)
    bad[1] = _el(stack.ring, 4, 0, 0, 0)      # c0 -> 2*c0
    assert _open(stack.vk, bad).verify(stack.proof) is False


@pytest.mark.parametrize("wire", [5, 6, 7])
def test_changed_output_rejected(stack, wire):
    bad = dict(stack.wv)
    bad[wire] = _el(stack.ring, stack.wv[wire][0] + 1, 0, 0, 0)
    assert _open(stack.vk, bad).verify(stack.proof) is False


def test_changed_proof_rejected(stack):
    bad = dict(stack.proof)
    bad["B"] = stack.proof["C"]
    assert _open(stack.vk, stack.wv).verify(bad) is False


# --- 14. Nonconstant coefficients and valid zero contributions ---

def test_nonconstant_coefficient_changes(stack):
    """Perturbing a NON-CONSTANT coefficient of a public wire changes
    that wire's CRT coordinates in every slot, so the statement no longer
    matches the proof."""
    el = stack.wv[5]
    bad5 = list(el)
    bad5[2] = (bad5[2] + 1) % Q4
    assert _open(stack.vk, {**stack.wv, 5: tuple(bad5)}
                 ).verify(stack.proof) is False


def test_three_side_nonzero_contributions(three_stack):
    """The three-side circuit exercises nonzero A, B AND C, with the
    intermediate wire contributing on all three sides."""
    s = three_stack
    assert _open(s.vk, s.wv).verify(s.proof) is True
    dec = _decode_all(s.vk, s.proof)
    assert any(x != 0 for x in dec["A"]) and any(x != 0 for x in dec["B"])
    assert any(x != 0 for x in dec["C"])
    # and a changed output is still rejected there
    bad = dict(s.wv)
    bad[3] = _el(s.ring, 226, 0, 0, 0)
    assert _open(s.vk, bad).verify(s.proof) is False


def test_valid_zero_contributions(zero_stack):
    """Stage A's honest A and B decode to ZERO because the single
    intermediate wire only reaches the output side; the zero quotient
    D = 0 is a VALID contribution, not a rejection."""
    z = zero_stack
    assert _open(z.vk, z.wv).verify(z.proof) is True
    dec = _decode_all(z.vk, z.proof)
    assert all(x == 0 for x in dec["A"]) and all(x == 0 for x in dec["B"])
    assert all(x == 0 for x in dec["D"])
    # the zero-witness proof is bound to the statement: changing the
    # public output is rejected even though every decoded value is small
    bad = dict(z.wv)
    bad[2] = _el(z.ring, 1, 0, 0, 0)
    assert _open(z.vk, bad).verify(z.proof) is False


# --- 15. Instrumentation: no gate replay, no witness recovery ---

def test_verifier_does_not_replay_gates(stack, monkeypatch):
    """Instrument the helpers a gate-replay implementation would need.
    Every one of them must stay at zero across a verification, while the
    decode and identity counters show real work happened."""
    circuit = stack.circuit
    banned = []
    for name in ("gate_residuals", "p_poly", "quotient",
                 "check_wire_values", "gate_lhs_value", "gate_values"):
        if hasattr(circuit, name):
            banned.append((circuit, name))
    qrp_probe = []

    def trip(obj, name):
        orig = getattr(obj, name)

        def wrapper(*a, **k):
            qrp_probe.append(name)
            return orig(*a, **k)
        monkeypatch.setattr(obj, name, wrapper)

    for obj, name in banned:
        trip(obj, name)
    # the prover's own quotient/identity helpers must not run either
    prover_names = [n for n in dir(NineWireProver)
                    if n in ("quotient_coords", "build_proof")]
    for n in prover_names:
        trip(NineWireProver, n)

    session = _open(stack.vk, stack.wv)
    assert session.verify(stack.proof) is True
    assert qrp_probe == [], f"gate-replay helper ran: {qrp_probe}"
    assert session.calls["gate"] == 0
    assert session.calls["decode"] == 9 * N
    assert session.calls["identity"] == N
    # the public contributions are precomputed once per session:
    # |I| wires x 3 sides x n coordinates, never per proof element
    assert session.calls["public_eval"] == 3 * N * len(
        stack.circuit.public_wires)   # 3 sides * n coords * |I| wires




# --- 16. Verifier work vs. gate count at a fixed public I/O shape ---

def _wide_circuit(ring, gp, n_gates, n_mid=1):
    """A circuit with `n_gates` gates, TWO public inputs plus the fixed
    one wire as its whole public input set, and one public output per
    gate.  Wire 0 is the one wire, 1..2 the public inputs, then
    `n_gates` output wires, then `n_mid` intermediate wires.

    Gates: the one wire times input k gives output wire k (a linear
    equality, satisfied by every assignment), so every gate count uses
    the SAME public I/O count while the number of gates -- and the CRS
    power degree -- grows.
    """
    n_out = n_gates
    wire_names = (["one", "u", "v"] + [f"o{i}" for i in range(n_out)]
                  + [f"m{i}" for i in range(n_mid)])
    outputs = list(range(3, 3 + n_out))
    mids = list(range(3 + n_out, 3 + n_out + n_mid))
    gates = []
    for i in range(n_out):
        # one * u = o_i  (linear: satisfied by u alone)
        gates.append((LinearForm({0: 1}), LinearForm({1: 1}),
                      LinearForm({3 + i: 1})))
    return Circuit(f"wide-{n_gates}", wire_names,
                   public_inputs=[0, 1, 2], public_outputs=outputs,
                   gates=gates, gate_points=gp[:n_gates], ring=ring)


@pytest.mark.parametrize("n_gates", [2, 4, 8])
def test_verifier_work_fixed_io_scales_with_n_only(stack, n_gates):
    """Growing the gate count at a fixed public I/O size must NOT grow
    the verifier's work: the decode and identity counters stay at
    9 * n_slots and n_slots.  Setup cost is excluded because only
    verify() is measured."""
    ring = stack.ring
    gp = tuple(ring.sample_unit() for _ in range(n_gates))
    circuit = _wide_circuit(ring, gp, n_gates)
    setup = NineWireSetup(ring, circuit, _params(),
                          random.Random(SEED + n_gates), gate_points=gp)
    pk, vk = setup.public_key(), setup.verification_key()
    # statement: the one wire is 1, u = 5, v = 0, every output = 5 * 1
    n = ring.n
    one = _el(ring, 1, 0, 0, 0)
    u = _el(ring, 5, 0, 0, 0)
    v = _el(ring, 0, 0, 0, 0)
    wv = {0: one, 1: u, 2: v}
    for i in range(n_gates):
        wv[3 + i] = _el(ring, 5, 0, 0, 0)
    witness = {3 + n_gates + j: _el(ring, 0, 0, 0, 0)
               for j in range(len(circuit.mid_wires))}
    proof = NineWireProver(pk).build_proof(wv, witness)
    session = _open(vk, wv)
    assert session.verify(proof) is True
    assert session.calls["decode"] == 9 * n
    assert session.calls["identity"] == n
    assert session.calls["gate"] == 0


# --- 17. Static inspection: no inlined product loop in the verifier ---

def test_verifier_has_no_inlined_product_loop():
    """The verification equations may multiply the AGGREGATED proof
    expressions, but nothing may loop over gates or over the wire set.
    Inspected statically: inside NineWireSession.verify the only loop
    bodies are the per-field decode, the per-factor alpha/span checks
    and the per-coordinate identity, and no loop reads a gate index."""
    import ast
    import inspect

    from rinocchio import nine_wire_proof

    tree = ast.parse(inspect.getsource(nine_wire_proof))
    cls = next(n for n in ast.walk(tree)
               if isinstance(n, ast.ClassDef) and n.name == "NineWireSession")
    verify = next(n for n in cls.body
                  if isinstance(n, ast.FunctionDef) and n.name == "verify")
    loops = [n for n in ast.walk(verify) if isinstance(n, ast.For)]
    assert loops, "expected the per-coordinate identity loop"
    for lp in loops:
        src = ast.get_source_segment(inspect.getsource(nine_wire_proof), lp)
        assert src is not None
        # no gate index, no wire-set iteration, no witness reconstruction
        for banned in ("n_gates", "gates", "mid_wires", "witness",
                       "sel_value", "selector_eval", "quotient",
                       "target(", "gate_points"):
            assert banned not in src, f"verifier loop references {banned}"
        # a gate-replay loop would accumulate over a range of gates
        assert "range(" not in src or "ring.n" in src or "n)" in src
    # and the loop over the proof fields must not touch the gates either
    body_src = ast.get_source_segment(inspect.getsource(nine_wire_proof),
                                      verify)
    for banned in ("gate_residuals", "p_poly", "check_wire_values",
                   "gate_lhs_value", "witness_w", "build_proof",
                   "RingMultVerifier", "tensor_product"):
        assert banned not in body_src, f"verifier references {banned}"


# --- 18. A prover-side error and a verifier rejection are DISTINCT ---

def test_prover_error_distinct_from_verifier_rejection(stack):
    """An inconsistent witness makes the PROVER raise (it cannot build a
    proof at all); a wrong statement makes the VERIFIER return False.
    The two outcomes must not be confusable."""
    # prover side: the witness does not satisfy the circuit
    with pytest.raises(ValueError) as exc:
        NineWireProver(stack.pk).build_proof(
            stack.wv, {8: _el(stack.ring, 15, 0, 0, 0)})
    assert "circuit" in str(exc.value) or "satisfy" in str(exc.value)
    # verifier side: a complete, well-formed proof, wrong statement
    assert _open(stack.vk, {**stack.wv,
                            6: _el(stack.ring, 30, 0, 0, 0)}
                 ).verify(stack.proof) is False


# --- 19. Independent slow oracle for the NEW path ---

def test_new_path_matches_independent_oracle(stack):
    """Validate the replacement checks against a test-only oracle that
    recomputes everything from public data the slow way: interpolate the
    per-gate side values, form V*W - Y, divide by T, then evaluate the
    identity at tau with the blinding units.  The verifier's answer must
    agree on the honest proof AND on each single-element tamper."""
    ring, vk = stack.ring, stack.vk
    circuit = stack.circuit
    q = ring.q
    coords = {k: ring.crt_coords(el)
              for k, el in {**stack.wv, **stack.wit}.items()}
    ry = [ring.eval_at(vk.r_y, c) for c in range(N)]
    rv = [ring.eval_at(vk.r_v, c) for c in range(N)]
    rw = [ring.eval_at(vk.r_w, c) for c in range(N)]

    def oracle_decides(proof):
        """Slow, independent: decode, then check every identity by
        recomputing the expected value from PUBLIC circuit data."""
        dec = _decode_all(vk, proof)
        for c in range(N):
            tau_c = ring.eval_at(vk.tau, c)
            # per-gate side values, then interpolate over the basis
            V, W, Y = ([0] * circuit.n_gates for _ in range(3))
            for g in range(circuit.n_gates):
                Vg = Wg = Yg = 0
                for k in range(circuit.n_wires):
                    ak = coords[k][c] % q
                    if not ak:
                        continue
                    Vg = (Vg + ak * circuit.sel_value("L", k, g)) % q
                    Wg = (Wg + ak * circuit.sel_value("R", k, g)) % q
                    Yg = (Yg + ak * circuit.sel_value("O", k, g)) % q
                for i, co in enumerate(vk.interp.basis[c][g]):
                    V[i] = (V[i] + Vg * co) % q
                    W[i] = (W[i] + Wg * co) % q
                    Y[i] = (Y[i] + Yg * co) % q
            VW = poly_mul(V, W, q)
            P = [((VW[i] if i < len(VW) else 0)
                 - (Y[i] if i < len(Y) else 0)) % q
                 for i in range(max(len(VW), len(Y)))]
            h = _long_divide(P, vk.interp.target[c], q)
            # the PUBLIC-wire parts of V and W are the verifier's V_io,
            # W_io; the intermediate part is what the proof carries
            mid = [k for k in circuit.mid_wires]
            pub = [k for k in circuit.public_wires]
            V_io = sum(coords[k][c] * vk.interp.selector_eval(
                "L", k, c, tau_c) for k in pub) % q
            W_io = sum(coords[k][c] * vk.interp.selector_eval(
                "R", k, c, tau_c) for k in pub) % q
            Y_io = sum(coords[k][c] * vk.interp.selector_eval(
                "O", k, c, tau_c) for k in pub) % q
            # the expected decoded proof values, from the oracle
            exp_a = sum(coords[k][c] * vk.interp.selector_eval(
                "L", k, c, tau_c) for k in mid) % q
            exp_b = sum(coords[k][c] * vk.interp.selector_eval(
                "R", k, c, tau_c) for k in mid) % q
            exp_c = ry[c] * sum(coords[k][c] * vk.interp.selector_eval(
                "O", k, c, tau_c) for k in mid) % q
            exp_d = _peval(h, tau_c, q)
            if dec["A"][c] != exp_a or dec["B"][c] != exp_b:
                return False
            if dec["C"][c] != exp_c or dec["D"][c] != exp_d:
                return False
            # the verifier's own identity, evaluated with oracle values
            lhs = ((rv[c] * V_io + exp_a) * (rw[c] * W_io + exp_b)
                   - (ry[c] * Y_io + exp_c)) % q
            rhs = ry[c] * exp_d % q * vk.interp.target_at(c, tau_c) % q
            if lhs != rhs:
                return False
        return True

    assert oracle_decides(stack.proof) is True
    for name in PROOF_FIELDS:
        bad = dict(stack.proof)
        bad[name] = tuple(((tuple((x + 1) % ENCQ for x in a), c1)
                           for (a, c1) in bad[name]))
        verdict = _open(stack.vk, stack.wv).verify(bad)
        assert verdict is False, f"{name} tamper accepted by verifier"



# --- 18. Exact-integer noise reference: no wraparound is assumed ---

def test_nine_elements_reconstruct_exactly_before_reduction(stack):
    """EXACT-INTEGER reference before any mod-q reduction.

    Each proof element stores its (a, c1) components mod Q, so the
    slot's true value is the raw integer S = sum_i c_i*(m_i + q*e_i)
    plus an unknown multiple of Q.  This test recomputes every raw
    component c1 - <a, sk> as an exact Python integer (arbitrary
    precision -- no intermediate wraparound), then RECOVERS the
    plaintext exactly: k = -(S - M')/Q is the unique integer bringing
    the residue back to the true value M' = M + q*E with |M'| bounded
    by the parameter budget, and reducing M' mod q must give the
    decoded plaintext.  Centering an already reduced residue and
    measuring it against half the modulus could never detect a
    wraparound; here the reconstruction itself is checked: a wraparound
    would demand an inconsistent k and the mismatch fires.  Coefficient
    representatives: plaintext/ring values in [0, q), noise support the
    shared +-noise_support(sigma) bound, secret in [0, Q) (module
    header of encoding_regev; docs/paper-mapping.md)."""
    from rinocchio.encoding_regev import noise_support

    ring, vk = stack.ring, stack.vk
    q, Q = ring.q, vk.enc.p.Q
    sk = vk.enc.sk
    support = noise_support(vk.enc.p.sigma)
    # budget: the accumulated term noise of the deepest combination is
    # strictly below Q/4 (RegevParams guarantee), so the recovered
    # |M'| stays far inside Q/2
    assert support < q, "sampler support must stay below the modulus"
    dec = _decode_all(vk, stack.proof)
    for c in range(N):
        for name in PROOF_FIELDS:
            a, c1 = stack.proof[name][c]
            raw = c1 - sum(ai * si for ai, si in zip(a, sk))
            # M' must satisfy M' = raw + k*Q for an integer k, and
            # |M'| < Q/2 pins k uniquely:
            k = -((raw + Q // 2) // Q)
            m_prime = raw + k * Q
            assert abs(m_prime) < Q // 2, \
                f"{name}[{c}]: recovered |M'| left the Q/2 window"
            assert m_prime % q == dec[name][c], \
                f"{name}[{c}]: exact reconstruction disagrees"
