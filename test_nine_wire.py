"""Acceptance tests for the Session-3 nine-element Rinocchio proof
(nine_wire_proof.py / nine_wire_circuit.py / nine_wire_keys.py): the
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

import nine_wire_keys as nwk
from encoding_ring_mult import (CiphertextRing, RegevParams, find_qb,
                                poly_mul)
from nine_wire_circuit import (Circuit, LinearForm, stage_a_circuit,
                               three_side_circuit)
from nine_wire_proof import (PROOF_FIELDS, NineWireProver, NineWireSetup,
                             NineWireVerifier)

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
                           verifier=NineWireVerifier(vk))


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
                           verifier=NineWireVerifier(vk))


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
                           wv=wv, proof=proof, verifier=NineWireVerifier(vk))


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
    assert stack.verifier.verify(stack.wv, stack.proof) is True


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
    alpha = {"A": vk.alpha_v, "B": vk.alpha_w, "C": vk.alpha_y,
             "D": vk.alpha_h}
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
        # alpha hats and the beta span equation
        for name in ("A", "B", "C", "D"):
            assert dec[name + "_hat"][c] == alpha[name] * dec[name][c] % q
        assert dec["F"][c] == vk.beta * (dec["A"][c] + dec["B"][c]
                                         + dec["C"][c]) % q


# --- 3. Three-side circuit: the intermediate wire contributes to A, B AND C ---

def test_three_side_circuit(three_stack):
    s = three_stack
    assert s.verifier.verify(s.wv, s.proof) is True
    decA = [s.vk.enc.decode(s.proof["A"][c]) for c in range(N)]
    decB = [s.vk.enc.decode(s.proof["B"][c]) for c in range(N)]
    assert any(x != 0 for x in decA), "mid wire must reach the L side"
    assert any(x != 0 for x in decB), "mid wire must reach the R side"


# --- 4. Zero-witness circuit: H = 0, so D decodes to zero everywhere ---

def test_zero_h_circuit(zero_stack):
    z = zero_stack
    assert z.verifier.verify(z.wv, z.proof) is True
    decD = [z.vk.enc.decode(z.proof["D"][c]) for c in range(N)]
    assert all(x == 0 for x in decD)


# --- 5-7. Rejection: bad witness, wrong public output, tampered proof ---

def test_inconsistent_witness_rejected(stack):
    with pytest.raises(ValueError):
        NineWireProver(stack.pk).build_proof(
            stack.wv, {8: _el(stack.ring, 15, 0, 0, 0)})


def test_wrong_public_output_rejected(stack):
    bad = dict(stack.wv)
    bad[5] = _el(stack.ring, 11, 0, 0, 0)
    assert stack.verifier.verify(bad, stack.proof) is False


@pytest.mark.parametrize("name", PROOF_FIELDS)
def test_tampered_proof_element_rejected(stack, name):
    """+1 on one a-component of every slot of one element: the alpha
    hats, the span equation or the main identity must break -- each
    parametrized case must be rejected (False or ValueError)."""
    bad = dict(stack.proof)
    bad[name] = tuple(((tuple(x + 1 for x in a), c1)
                       for (a, c1) in bad[name]))
    try:
        result = stack.verifier.verify(stack.wv, bad)
    except ValueError:
        return                      # rejected via schema/validation
    assert result is False, f"tampered {name} was accepted"


# --- 8-9. Public package serialization and secret exclusion ---

def test_public_package_roundtrip_proves_and_verifies(stack):
    pub_text = nwk.serialize_proving_key(stack.pk)
    priv_text = nwk.serialize_verification_key(stack.vk)
    proof2 = nwk.prove_with_public_package(pub_text, Q4, N, ENCQ,
                                           stack.wv, stack.wit)
    vk2 = nwk.parse_verification_key(priv_text, Q4, N, ENCQ)
    assert NineWireVerifier(vk2).verify(stack.wv, proof2) is True
    # and the proof itself survives a JSON round trip
    proof3 = nwk.parse_proof_json(json.dumps(nwk.serialize_proof(proof2)),
                                  Q4, N, ENCQ)
    assert NineWireVerifier(vk2).verify(stack.wv, proof3) is True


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
                       ("tau", stack.vk.tau)):
        for comp in vec:
            assert re.search(rf"(?<!\d){comp}(?!\d)", pub_text) is None, \
                f"public package embeds a secret component ({label})"


# --- 10. The prover runs in a FRESH interpreter with only the public package ---

_PROVER_SCRIPT = textwrap.dedent("""
    import json, sys
    import nine_wire_keys as nwk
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
    env["PYTHONPATH"] = os.path.dirname(os.path.abspath(__file__))
    proc = subprocess.run(
        [sys.executable, "-c", _PROVER_SCRIPT], input=payload,
        capture_output=True, text=True, cwd=tmp_path, env=env, timeout=300)
    assert proc.returncode == 0, proc.stderr[-2000:]
    res = json.loads(proc.stdout)
    proof = nwk.parse_proof(res["proof"], Q4, N, ENCQ)
    assert stack.verifier.verify(stack.wv, proof) is True


# --- 11. Schema rejection ---

def test_schema_rejection(stack):
    missing = dict(stack.proof)
    missing.pop("F")
    with pytest.raises(ValueError):
        stack.verifier.verify(stack.wv, missing)
    short_slots = dict(stack.proof)
    short_slots["A"] = stack.proof["A"][:2]
    with pytest.raises(ValueError):
        stack.verifier.verify(stack.wv, short_slots)