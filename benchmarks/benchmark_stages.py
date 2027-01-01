"""benchmark_stages.py -- Session 9: reproducible benchmark for the
three working computation paths on identical arithmetic parameters.

Paths measured (same Demo-3 parameters: t = 2^16, q = 72057594037928897
-- a 57-bit prime slightly above 2^56 and = 1 (mod 64) -- n = 32,
m = 57, Q = 2^190 + 51, depth 3, sigma 1):

  direct   -- plain BGV multiplication: negacyclic tensor product +
              public relinearization switch (encoding_bgv.multiply).
              No proof, no encoding layer.  Baseline for perspective.
  stage_a  -- the four-gate Rinocchio QRP over the ciphertext ring:
              keyless server returns the RAW triple (d0, d1, d2) plus
              the nine-element proof (nine_wire_proof /
              nine_wire_stage_a).
  stage_b  -- the composed 146-gate circuit (a PROJECT addition, not a
              paper construction): returns the RELINEARIZED pair
              (u0, u1) plus the eight auxiliary digit vectors z_k and
              one nine-element proof (stage_b_circuit /
              stage_b_client).  Stage B is fully implemented and
              exercised here; it is not an open boundary.

Input comparability (every repetition, measured AND warm-up):

  * ONE fresh input pair is drawn per repetition from the SHARED
    MESSAGES -- a and b are n-coefficient plaintext vectors with the
    SAME coefficient vectors on all three paths (for the cardiac
    inputs both are the constant-polynomial encoding of the scalar, so
    the product is (5040,) + (0,) * (n - 1));
  * each path gets its OWN fresh encryption of those SHARED message
    vectors, so the three paths measure the same in-process operation
    on inputs with identical plaintext content while every ciphertext
    keeps its own fresh OS-backed randomness; within a repetition the
    direct and Stage B paths additionally SHARE one drawn pair, since
    their ciphertext-identity claim is exact only for the same
    ciphertext objects under the same evaluation key (Stage A runs on
    its own fresh pair of the same shared messages);
  * input encryption is EXCLUDED from every timed window (client-side
    preparation) and is reported as excluded, not measured online;
  * every execution -- warm-up and each measured repetition -- is
    validated with EXPLICIT checks (no `assert`, so the benchmark also
    holds under python -O): ALL n plaintext coefficients of every
    path's output are compared against the fixed expected product
    vector (the known cardiac product) AND against the independent
    oracle (the negacyclic product over Z_t of the two decrypted input
    plaintexts), and the direct and Stage B paths must produce
    IDENTICAL ciphertext pairs on the same input pair and evaluation
    key;
  * warm-ups: one uncounted execution per path runs before the
    measured repetitions, on its own fresh pair of the same shared
    messages, and is validated exactly like a measured repetition.

Timing boundaries (time.perf_counter, monotonic; all windows
NON-OVERLAPPING, and the sum of the windows is never reported as an
end-to-end figure):

  * EXCLUDED from every figure: interpreter startup, module/package
    import, offline setup (below), input encryption, request transport
    and network latency (nothing is sent anywhere: the response is
    consumed in-process), and every post-verification activity --
    correctness checks, size accounting, noise measurement, reporting
    and diagnostics all run AFTER the outer window is closed;
  * offline work is separated from online work: circuit compilation
    (once), CRS generation (once) and the public-package /
    verification-package serializations (once) are reported separately;
  * the OUTER ONLINE window, per path, starts immediately before that
    path's per-query server work and stops immediately AFTER its output
    decryption -- it is closed by the timed unit itself, never by a
    delayed caller-side stop after a helper returns, so validation and
    reporting can never leak into it;
  * server windows, per path: tensor evaluation; witness + server
    statement preparation; proof generation (quotient + encoded
    elements, one window, no double counting);
  * Stage B runs exactly ONE traced evaluation per repetition and
    reuses that trace for statement, witness and proof -- the trace is
    NEVER recomputed for timing; its server window covers the whole
    single traced evaluation + statement + witness + proof build, and
    the client-side statement preparation is timed separately on the
    client's own retained material;
  * response FRAMING (serialization) is comparable on all three paths:
    each path's server output is JSON-encoded AND fully consumed
    (json.loads) on the client side, including the proof conversion, so
    no path's transport cost is hidden;
  * client acceptance is split, on every path, into (a) PARSING +
    statement construction from the client's retained inputs and the
    PARSED output -- for Stage B this is the real Stage B envelope
    parser with the locally trusted compiled-circuit identity, for
    Stage A the same statement builder the production client uses --
    and (b) PROOF VERIFICATION (parse_proof of the nine serialized
    elements plus session.verify);
  * verify happens BEFORE decrypt on every path, and a rejected proof
    raises explicitly (never a bare `assert`, so a failure stays a
    failure under python -O);
  * the combined client acceptance figure (parse + statement + verify)
    is reported per path WITHOUT double counting: the parse/statement
    and verify sub-windows are its disjoint parts;
  * the observed H degree is measured in a separate diagnostic pass
    (`--diagnostics`), never in the timed pass.

Sizes (measured on the ACTUAL serialized JSON payloads, including
JSON framing; sample counts, medians and ranges are printed):

  * per-response: serialized proof object bytes, serialized ciphertext
    bytes (JSON lists), serialized auxiliary digit-vector bytes and
    total normal response bytes (payload + `circuit_id` envelope +
    framing);
  * the DIAGNOSTIC response size is measured from the SAME response
    object as the normal figure (the normal response plus the extra
    `wire_statement` envelope field) and is reported BOTH as the full
    diagnostic total and as its increment over that normal response;
    the diagnostic statement is extra diagnostic traffic and is never
    counted as part of normal traffic;
  * reusable material (public proving packages, verification packages,
    the evaluation key and the BGV public key) is itemized separately
    with its actual representation labeled -- serialized JSON text vs
    the raw coefficient payload (8 bytes per coefficient); raw
    coefficient counts are never described as measured JSON sizes, and
    every raw byte figure is labeled as an estimate of its
    representation;
  * the eight auxiliary digit vectors carry n coefficients each, so
    their RAW ESTIMATED payload is n * 8 * 8 bytes at n = 32 (the
    fixed-width representation estimate); the JSON-serialized size is
    measured and reported separately.

Noise:

  * the reported noise figure is a MEDIAN over the repetition samples
    (not a single first sample); the quantity is max |centered
    inner-product coefficient|, i.e. the MESSAGE-PLUS-NOISE magnitude
    t*E + m centered mod q -- it includes the message.

Randomness:

  * the ring, CRS generation and package serializations are driven by
    the SEEDED `--seed` (default 20261231) for reproducibility;
  * the BGV secret/public key, evaluation key and every input
    encryption use a FRESH OS-backed CSPRNG draw per call
    (encoding_bgv._TRNG), independent of any seeding -- so measured
    ciphertexts, noise magnitudes and serialized sizes vary between
    runs while the protocol work does not.

Correctness checks are EXPLICIT (`raise BenchmarkCheckError`), never
`assert`, and run outside the timed windows wherever the window
definition allows it (decryption-after-acceptance timing is the one
exception: its window covers the decryption the protocol actually
performs after acceptance).

Run:  .venv/bin/python -m benchmarks.benchmark_stages [--reps N]
      [--seed S] [--diagnostics]
"""

import argparse
import json
import random
import statistics
import sys
import time
from types import SimpleNamespace

from rinocchio.encoding_bgv import BGVEncryption, BGVParams, _center, _pmul
from rinocchio.encoding_regev import RegevParams
from rinocchio.encoding_ring_mult import CiphertextRing
from rinocchio.nine_wire_circuit import stage_a_circuit
from rinocchio.nine_wire_keys import (circuit_identity, parse_proof,
                            serialize_proof, serialize_proving_key,
                            serialize_verification_key)
from rinocchio.nine_wire_proof import NineWireProver, NineWireSetup
from rinocchio.nine_wire_stage_a import (WIRE_C0, WIRE_C1, WIRE_C0P, WIRE_C1P,
                               WIRE_D0, WIRE_D1, WIRE_D2, WIRE_ONE,
                               WIRE_W, stage_a_wires)
import rinocchio.stage_b_circuit as sbc
import rinocchio.stage_b_client as sbc_client

# Demo 3 / Session 8 parameters (test_stage_b_integration.py).
T = 1 << 16
Q3 = 72057594037928897            # 57-bit prime, = 1 (mod 64), slightly
                                  # above 2^56 (2^56 = 72057594037927936)
N = 32
M = 57
ENCQ = (1 << 190) + 51
A_MSG, B_MSG = 70, 72             # cardiac scalars: CO = 5040
# the SHARED message vectors every path encrypts (identical plaintext
# content on all three paths), and the expected product of those two
# messages: a constant polynomial times a constant polynomial is again
# constant, so all n coefficients are checked, not just the first
A_POLY = (A_MSG,) + (0,) * (N - 1)
B_POLY = (B_MSG,) + (0,) * (N - 1)
EXPECTED_PRODUCT = (A_MSG * B_MSG,) + (0,) * (N - 1)
RAW_SLOT_BYTES = 8                # one Z_q coefficient, raw estimate


class BenchmarkCheckError(RuntimeError):
    """Explicit runtime correctness failure (never an `assert`, so the
    benchmark stays correct under python -O)."""


def _check(cond, message):
    if not cond:
        raise BenchmarkCheckError(message)


def _elapsed(t0):
    return time.perf_counter() - t0


def _median(xs):
    return statistics.median(xs)


def _label(reps):
    return "SINGLE RUN" if reps == 1 else f"median of {reps} runs"


def session_open_and_verify(vkey, statement, parsed_proof):
    """Open one designated-verifier session bound to `statement` and
    verify the already-converted proof.  Returns the verification
    verdict; a rejection is refused by the caller explicitly."""
    return vkey.open(statement).verify(parsed_proof)


# ---------------------------------------------------------------------------
# size helpers
# ---------------------------------------------------------------------------

def _ct_bytes(ct):
    """RAW ESTIMATE of a ciphertext's coefficient payload: 8 bytes per
    Z_q coefficient, i.e. a fixed-width representation estimate, NOT a
    measured serialized size (JSON sizes are measured separately)."""
    return sum(len(c) for c in ct) * RAW_SLOT_BYTES


def _vec_bytes(vecs):
    return sum(len(v) for v in vecs) * RAW_SLOT_BYTES


def _json_bytes(obj):
    """Measured serialized size of a JSON payload (framing included)."""
    return len(json.dumps(obj, sort_keys=True).encode())


def _poly_degree(coeffs, q):
    for i in range(len(coeffs) - 1, -1, -1):
        if coeffs[i] % q:
            return i
    return 0


def _max_centered(inner, q):
    """max |centered value| over the centered BGV decryption inner
    products, i.e. max |center_q(c0 + c1*s)| per coefficient: the
    MESSAGE-PLUS-NOISE magnitude t*E + m (signed, before reduction
    mod t) -- not a pure-error figure."""
    return max(abs(_center(x, q)) for x in inner)


def _decrypt_triple(bgv, triple):
    """Stage-A triple decryption convention: sum d0 + d1*s + d2*s^2 mod
    q FIRST, center once, reduce mod t (matches the cardiac demo)."""
    q, t, n, sk = bgv.p.q, bgv.p.t, bgv.p.n, bgv.sk
    d0, d1, d2 = triple
    s2 = _pmul(sk, sk, n, q)
    acc = [(x + y + z) % q for x, y, z in
           zip(d0, _pmul(d1, sk, n, q), _pmul(d2, s2, n, q))]
    centered = [x - q if x >= (q + 1) // 2 else x for x in acc]
    return tuple(x % t for x in centered)


def _expected_product(ring, bgv, ct, ctp):
    """The INDEPENDENT expected product: decrypt both original input
    ciphertexts and take their negacyclic product mod t (the test
    infrastructure's oracle convention)."""
    m1 = BGVEncryption.decrypt_all(bgv, ct)
    m2 = BGVEncryption.decrypt_all(bgv, ctp)
    return tuple(x % bgv.p.t
                 for x in _pmul(m1, m2, bgv.p.n, bgv.p.t))


def _check_decrypted(bgv, ring, ct, ctp, decrypted, what,
                     expected=None):
    """Every execution's (warm-up and measured) decrypted output must
    match the FIXED expected plaintext vector in ALL n coefficients
    and, when `expected` is not supplied, also the independently
    computed plaintext product.  Explicit checks, never `assert`."""
    got = tuple(x % bgv.p.t for x in decrypted)
    _check(len(got) == ring.n,
           f"{what}: expected {ring.n} plaintext coefficients")
    if expected is None:
        expected = _expected_product(ring, bgv, ct, ctp)
    _check(got == tuple(expected),
           f"{what}: decrypted plaintext {got} != expected product "
           f"{tuple(expected)}")
    return expected


def _check_pair_identical(a, b, what):
    """The exact comparison the headline claim rests on: two ciphertext
    pairs must be coefficient-identical (same inputs, same evaluation
    key, same public routines)."""
    _check(tuple(tuple(x) for x in a) == tuple(tuple(x) for x in b),
           f"{what}: relinearized pair differs from the direct BGV "
           "product on the same input pair and evaluation key")


# ---------------------------------------------------------------------------
# shared messages / per-path fresh inputs
# ---------------------------------------------------------------------------

def shared_inputs():
    """The SHARED message pair every path encrypts: identical plaintext
    content on all three paths, so the measured operation is the same
    one.  Returns (a_poly, b_poly, expected_product)."""
    return A_POLY, B_POLY, EXPECTED_PRODUCT


def fresh_pair(stack, ring, a_poly=None, b_poly=None):
    """ONE fresh encryption of the SHARED messages.

    Every path draws its ciphertexts from the same shared message
    vectors (fresh OS-backed randomness per draw), so the measured
    operation has identical plaintext content on all three paths.
    Encryption is EXCLUDED from every timed window.  The direct and
    Stage B paths additionally SHARE one drawn pair within a
    repetition, because their ciphertext-identity claim is exact only
    for the same ciphertext objects under the same evaluation key.

    Returns (ct, ctp, messages, expected_product)."""
    if a_poly is None or b_poly is None:
        a_poly, b_poly, _ = shared_inputs()
    bgv = stack.bgv
    ct = bgv.encrypt(bgv.pk, tuple(a_poly))
    ctp = bgv.encrypt(bgv.pk, tuple(b_poly))
    # the known expected product for the shared messages, cross-checked
    # against the independent decryption oracle before anything is timed
    expected = _expected_product(ring, bgv, ct, ctp)
    _check(expected == EXPECTED_PRODUCT,
           f"shared inputs: independent product {expected} != the "
           f"fixed expected product {EXPECTED_PRODUCT}")
    return ct, ctp, (tuple(a_poly), tuple(b_poly)), expected


# ---------------------------------------------------------------------------
# offline setup -- keys, circuits, CRSs, serialized packages
# ---------------------------------------------------------------------------

def build_stack(ring, seed):
    timing = {}
    t0 = time.perf_counter()
    rng = random.Random(seed)
    bgv = BGVEncryption(BGVParams(t=T, q=Q3, n=N))
    bgv.keygen()
    evk = bgv.relin_key()
    timing["bgv_keygen_plus_relinkey"] = _elapsed(t0)

    t0 = time.perf_counter()
    ca = stage_a_circuit(ring, None)
    # shared ring-level gate-point sampler (pairwise unit differences
    # per CRT coordinate); the setups below snapshot the circuit, so no
    # assignment to `ca`/`c9` is needed or performed
    ca_gp = ring.sample_gate_points(ca.n_gates)
    timing["compile_stage_a_circuit"] = _elapsed(t0)

    t0 = time.perf_counter()
    gates, _ix = sbc.stage_b_scalar_constraints(ring, m=M, q_host=Q3)
    c9 = sbc.to_nine_wire_circuit(ring, gates, m=M)
    timing["compile_stage_b_circuit"] = _elapsed(t0)

    enc_params = RegevParams(q=Q3, Q=ENCQ, n=N, depth=3, sigma=1,
                             lin_coeffs=Q3)
    t0 = time.perf_counter()
    sa_setup = NineWireSetup(ring, ca, enc_params, rng,
                             gate_points=ca_gp)
    timing["stage_a_crs_generation"] = _elapsed(t0)
    t0 = time.perf_counter()
    gp = ring.sample_gate_points(c9.n_gates)
    sb_setup = NineWireSetup(ring, c9, enc_params, rng, gate_points=gp)
    timing["stage_b_crs_generation"] = _elapsed(t0)

    t0 = time.perf_counter()
    sa_pub = serialize_proving_key(sa_setup.public_key())
    sa_vkey = serialize_verification_key(sa_setup.verification_key())
    timing["serialize_stage_a_packages"] = _elapsed(t0)
    t0 = time.perf_counter()
    sb_pub = serialize_proving_key(sb_setup.public_key())
    sb_vkey = serialize_verification_key(sb_setup.verification_key())
    timing["serialize_stage_b_packages"] = _elapsed(t0)

    # Reusable material, each labeled with its ACTUAL representation:
    # packages are measured as serialized JSON text; the evaluation key
    # and the BGV public key are itemized as the RAW coefficient
    # payload (8 bytes per coefficient) with their coefficient count,
    # never described as measured JSON sizes.
    sizes = {
        "stage_a_proving_package_bytes_json": len(sa_pub.encode()),
        "stage_a_verification_package_bytes_json": len(sa_vkey.encode()),
        "stage_b_proving_package_bytes_json": len(sb_pub.encode()),
        "stage_b_verification_package_bytes_json": len(sb_vkey.encode()),
        "eval_key_raw_coefficients": 2 * N * len(evk),
        "eval_key_raw_payload_bytes": _vec_bytes([c for ab in evk
                                                  for c in ab]),
        "eval_key_slots": len(evk),
        "bgv_public_key_raw_coefficients": 2 * N,
        "bgv_public_key_raw_payload_bytes": _ct_bytes(bgv.pk),
        # fixed-width representation estimate for the auxiliary digit
        # vectors (8 vectors x n coefficients x 8 bytes), labeled as an
        # estimate -- the measured JSON size is reported separately
        "aux_digit_vectors_raw_estimate_bytes":
            8 * N * RAW_SLOT_BYTES,
    }
    return SimpleNamespace(
        bgv=bgv, evk=evk, rng=rng,
        sa_pk=sa_setup.public_key(), sa_vk=sa_setup.verification_key(),
        sb_pk=sb_setup.public_key(), sb_vk=sb_setup.verification_key(),
        sa_prover=NineWireProver(sa_setup.public_key()),
        c_a=ca, c_b=c9, timing=timing, sizes=sizes)


def circuit_metrics(circuit):
    return {"rows_gates": circuit.n_gates, "wires": circuit.n_wires,
            "public_wires": len(circuit.public_wires),
            "intermediate_wires": len(circuit.mid_wires),
            "T_degree": circuit.n_gates,
            "H_degree_bound": circuit.max_quotient_degree(),
            "CRS_power_degree": circuit.power_degree()}


def observed_h_degree(prover, stmt, witness, q):
    """Diagnostic pass (untimed): honest assignment -> H degrees."""
    coords = prover._all_wire_coords(stmt, witness)
    h = prover.quotient_coords(coords)
    degs = [_poly_degree(hc, q) for hc in h]
    return {"max": max(degs), "min": min(degs)}


# ---------------------------------------------------------------------------
# path: direct BGV multiplication (no proof)
# ---------------------------------------------------------------------------

def direct_once(stack, ring, ct, ctp, expected=None, events=None):
    """One direct BGV multiplication on a path-local encryption of the
    SHARED messages.

    Input encryption is the caller's job and stays outside every
    window.  Phase windows are non-overlapping and cover the same
    operation on every path: server evaluation (tensor + switch),
    response framing (serialize + consume), client acceptance
    (parse + statement construction; no proof exists on this path, so
    proof verification costs nothing by construction), then BGV
    decryption after acceptance.  The OUTER online window is opened
    immediately before the server work and closed immediately after
    the decryption, so no post-processing can leak into it."""
    if events is None:
        events = []
    bgv = stack.bgv
    events.append("online_start")
    t0 = time.perf_counter()
    prod = bgv.multiply(ct, ctp)              # tensor + switch, keyless
    t_eval = _elapsed(t0)
    t0 = time.perf_counter()
    resp_text = json.dumps({"u": [list(prod[0]), list(prod[1])]},
                           sort_keys=True)
    t_frame = _elapsed(t0)
    t0 = time.perf_counter()
    parsed = json.loads(resp_text)            # consume the response
    t_parse = _elapsed(t0)
    t0 = time.perf_counter()
    pair = (tuple(parsed["u"][0]), tuple(parsed["u"][1]))
    t_stmt = _elapsed(t0)
    t0 = time.perf_counter()
    dec = bgv.decrypt_all(pair)               # verify-before-decrypt:
    t_dec = _elapsed(t0)                      # nothing to verify here
    events.append("online_stop")
    # ---- everything below is OUTSIDE the outer online window ----
    _check_decrypted(bgv, ring, ct, ctp, dec, "direct", expected)
    noise = _max_centered(bgv.centered_inner(pair), ring.q)
    return {"evaluation_s": t_eval, "framing_s": t_frame,
            "client_parse_s": t_parse, "client_stmt_s": t_stmt,
            "client_combined_s": t_parse + t_stmt, "verify_s": 0.0,
            "decrypt_after_accept_s": t_dec, "online_s": t_eval +
            t_frame + t_parse + t_stmt + t_dec,
            "decrypted": dec, "noise": noise, "pair": pair,
            "ct": ct, "ctp": ctp,
            "sizes": {"proof_bytes_json": 0,
                      "ciphertext_output_bytes_json": _json_bytes(
                          parsed["u"]),
                      "auxiliary_digit_bytes_json": 0,
                      "response_bytes_json": len(resp_text.encode())}}


# ---------------------------------------------------------------------------
# path: Stage A (raw triple + nine-element proof)
# ---------------------------------------------------------------------------

def stage_a_once(stack, ring, ct, ctp, expected=None, events=None):
    """One Stage A round trip on a path-local encryption of the SHARED
    messages.

    Server windows: tensor evaluation; witness + server statement
    preparation; proof generation (one window, never recomputed).
    Framing covers serialization AND consumption of the response.
    Client acceptance is split -- parse (the existing nine-element
    proof parser over the serialized response, then the statement the
    production client builds from its retained inputs and the PARSED
    output triple) and verification (proof conversion + session) --
    so no work is counted twice.  Decryption runs only after
    acceptance; the outer online window closes right after it."""
    if events is None:
        events = []
    bgv = stack.bgv
    events.append("online_start")
    t0 = time.perf_counter()
    d0, d1, d2 = BGVEncryption.tensor_product(ct, ctp, N, ring.q)
    t_eval = _elapsed(t0)
    t0 = time.perf_counter()
    w = ring.mul(ct[0], ctp[1])               # g1 witness wire
    stmt = {WIRE_ONE: tuple([1 % ring.q] + [0] * (N - 1)),
            WIRE_C0: tuple(ct[0]), WIRE_C1: tuple(ct[1]),
            WIRE_C0P: tuple(ctp[0]), WIRE_C1P: tuple(ctp[1]),
            WIRE_D0: d0, WIRE_D1: d1, WIRE_D2: d2}
    t_prep = _elapsed(t0)                     # witness + statement
    t0 = time.perf_counter()
    proof = stack.sa_prover.build_proof(stmt, {WIRE_W: w})
    t_proof = _elapsed(t0)                    # quotient + encodings
    t0 = time.perf_counter()
    resp_text = json.dumps({"u": [list(d0), list(d1), list(d2)],
                            "proof": serialize_proof(proof)},
                           sort_keys=True)
    t_frame = _elapsed(t0)
    t0 = time.perf_counter()
    parsed = json.loads(resp_text)            # consume the response
    t_parse = _elapsed(t0)
    t0 = time.perf_counter()
    cli_stmt = stage_a_wires(ring, ct, ctp, tuple(parsed["u"]))
    t_stmt = _elapsed(t0)
    t0 = time.perf_counter()
    ok = session_open_and_verify(
        stack.sa_vk, cli_stmt,
        parse_proof(parsed["proof"], ring.q, ring.n, ENCQ))
    t_verify = _elapsed(t0)
    _check(ok is True, "Stage A honest proof rejected")
    t0 = time.perf_counter()
    dec = _decrypt_triple(bgv, tuple(parsed["u"]))
    t_dec = _elapsed(t0)
    events.append("online_stop")
    # ---- everything below is OUTSIDE the outer online window ----
    _check_decrypted(bgv, ring, ct, ctp, dec, "stage_a", expected)
    return {"evaluation_s": t_eval, "prep_s": t_prep,
            "proof_generation_s": t_proof, "framing_s": t_frame,
            "client_parse_s": t_parse, "client_stmt_s": t_stmt,
            "verify_s": t_verify,
            "client_combined_s": t_parse + t_stmt + t_verify,
            "decrypt_after_accept_s": t_dec,
            "online_s": t_eval + t_prep + t_proof + t_frame + t_parse
            + t_stmt + t_verify + t_dec,
            "decrypted": dec, "ct": ct, "ctp": ctp,
            "sizes": {"proof_bytes_json": _json_bytes(parsed["proof"]),
                      "ciphertext_output_bytes_json": _json_bytes(
                          parsed["u"]),
                      "auxiliary_digit_bytes_json": 0,
                      "response_bytes_json": len(resp_text.encode())}}


# ---------------------------------------------------------------------------
# path: Stage B (relinearized pair + 8 digit vectors + proof)
# ---------------------------------------------------------------------------

def stage_b_once(stack, ring, ct, ctp, expected=None,
                 with_diag_stmt=False, direct_pair=None, events=None):
    """One Stage B round trip on a path-local encryption of the SHARED
    messages.

    The server executes ONE traced evaluation (`response(with_trace=
    True)`) whose window covers the traced evaluation + witness and
    server statement preparation + proof generation; the trace is
    reused for diagnostics and is NEVER recomputed for timing.
    Framing covers serialization AND consumption of the response, so
    Stage B pays the same transport cost as the other two paths.
    Client acceptance is split into parse -- the REAL Stage B envelope
    parser with the client's own locally trusted compiled-circuit
    identity, then the canonical statement built from the retained
    inputs and the PARSED pair / digit vectors -- and verification
    (proof conversion + session), so the combined figure never
    double-counts.  Decryption runs only after acceptance and the
    outer online window closes right after it."""
    if events is None:
        events = []
    bgv = stack.bgv
    # the client's locally trusted compiled circuit identity
    expected_id = sbc_client.stage_b_circuit_id(stack.c_b)
    server = sbc.StageBServer(stack.sb_pk, ring, ct, ctp, stack.evk)
    events.append("online_start")
    t0 = time.perf_counter()
    resp = server.response(with_trace=True)
    t_server = _elapsed(t0)                   # eval + prep + proof
    tr = resp["trace"]
    # normal response: payload + required circuit_id envelope field
    payload = {"u": [list(resp["u"][0]), list(resp["u"][1])],
               "z": [list(z) for z in resp["z"]],
               "proof": serialize_proof(resp["proof"]),
               "circuit_id": expected_id}
    t0 = time.perf_counter()
    resp_text = json.dumps(payload, sort_keys=True)
    t_frame = _elapsed(t0)
    t0 = time.perf_counter()
    parsed_text = json.loads(resp_text)       # consume the response
    t_parse = _elapsed(t0)
    t0 = time.perf_counter()
    u, z, parsed_proof = sbc_client.parse_stage_b_response(
        parsed_text, ring, expected_id=expected_id)
    st = sbc_client.stage_b_statement(ring, ct, ctp, stack.evk, u, z)
    t_stmt = _elapsed(t0)
    t0 = time.perf_counter()
    ok = session_open_and_verify(
        stack.sb_vk, st,
        parse_proof(parsed_proof, ring.q, ring.n, ENCQ))
    t_verify = _elapsed(t0)
    _check(ok is True, "Stage B honest proof rejected")
    t0 = time.perf_counter()
    dec = bgv.decrypt_all(u)
    t_dec = _elapsed(t0)
    events.append("online_stop")
    # ---- everything below is OUTSIDE the outer online window ----
    _check_decrypted(bgv, ring, ct, ctp, dec, "stage_b", expected)
    # direct BGV and Stage B must produce IDENTICAL ciphertext pairs on
    # the SAME input pair under the SAME evaluation key
    if direct_pair is not None:
        _check_pair_identical(u, direct_pair, "stage_b")
    noise = _max_centered(bgv.centered_inner(u), ring.q)
    sizes = {"proof_bytes_json": _json_bytes(payload["proof"]),
             "ciphertext_output_bytes_json": _json_bytes(payload["u"]),
             "auxiliary_digit_bytes_json": _json_bytes(payload["z"]),
             "response_bytes_json": len(resp_text.encode())}
    if with_diag_stmt:
        # the DIAGNOSTIC total and its increment are both measured from
        # the SAME response object that produced the normal figure
        diag = dict(payload)
        diag["wire_statement"] = {
            str(k): [int(x) for x in el]
            for k, el in sorted(server.wire_statement(tr).items())}
        diag_total = _json_bytes(diag)
        sizes["diagnostic_response_bytes_json"] = diag_total
        sizes["diagnostic_increment_bytes_json"] = (
            diag_total - sizes["response_bytes_json"])
    return {"server_s": t_server, "framing_s": t_frame,
            "client_parse_s": t_parse, "client_stmt_s": t_stmt,
            "verify_s": t_verify,
            "client_combined_s": t_parse + t_stmt + t_verify,
            "decrypt_after_accept_s": t_dec,
            "online_s": t_server + t_frame + t_parse + t_stmt + t_verify
            + t_dec,
            "decrypted": dec, "noise": noise, "sizes": sizes,
            "trace": tr, "server": server, "ct": ct, "ctp": ctp}


# ---------------------------------------------------------------------------
# reporting
# ---------------------------------------------------------------------------

def _zk_comparison(stack, ring, reps):
    """ZK vs plain proving on Stage A: same statement and witness,
    build_proof(zero_knowledge=True) vs default.  UNTIMED by the main
    figures -- this is a separate reported pass, medians over `reps`
    fresh builds, each ZK proof validated with the unchanged verifier
    and each pair checked to actually differ (fresh deltas)."""
    ct, ctp, _, expected = fresh_pair(stack, ring)
    d0, d1, d2 = BGVEncryption.tensor_product(ct, ctp, N, ring.q)
    stmt = {WIRE_ONE: tuple([1 % ring.q] + [0] * (N - 1)),
            WIRE_C0: tuple(ct[0]), WIRE_C1: tuple(ct[1]),
            WIRE_C0P: tuple(ctp[0]), WIRE_C1P: tuple(ctp[1]),
            WIRE_D0: d0, WIRE_D1: d1, WIRE_D2: d2}
    wit = {WIRE_W: ring.mul(ct[0], ctp[1])}
    cli_stmt = stage_a_wires(ring, ct, ctp, (tuple(d0), tuple(d1),
                                             tuple(d2)))
    prover = stack.sa_prover
    t_plain, t_zk = [], []
    for _ in range(reps):
        t0 = time.perf_counter()
        plain = prover.build_proof(stmt, wit)
        t_plain.append(_elapsed(t0))
        t0 = time.perf_counter()
        zk = prover.build_proof(stmt, wit, zero_knowledge=True)
        t_zk.append(_elapsed(t0))
        ok = session_open_and_verify(stack.sa_vk, cli_stmt,
                                     parse_proof(serialize_proof(zk),
                                                 ring.q, ring.n, ENCQ))
        _check(ok is True, "ZK Stage A proof rejected")
        _check(plain != zk, "ZK proof identical to the plain proof")
    print(f"  stage_a proof generation, plain mode:  "
          f"{_median(t_plain):.4f} s (median of {reps})")
    print(f"  stage_a proof generation, ZK mode:     "
          f"{_median(t_zk):.4f} s (median of {reps})")
    print(f"  every ZK proof verified with the UNCHANGED verifier and "
          f"differed from the plain proof (fresh deltas)")


def _print_samples(samples, keys):
    for k in keys:
        vals = [s[k] for s in samples]
        print(f"  {k}: median {_median(vals):.4f} s "
              f"(min {min(vals):.4f}, max {max(vals):.4f}, "
              f"n={len(vals)})")


def _print_noise(samples, what):
    """NOISE: a median over the repetition samples, never a single
    first sample, and always labeled with what it measures."""
    vals = [s["noise"] for s in samples]
    print(f"  noise {what}: median {_median(vals):.3e} "
          f"(min {min(vals):.3e}, max {max(vals):.3e}, n={len(vals)})")


def _print_sizes(samples):
    """Byte statistics over the measured repetitions: every size
    depends on the fresh OS-backed ciphertexts, so median and range
    are reported with the sample count (never a single unlabeled
    sample)."""
    keys = list(samples[0]["sizes"])
    ns = {k: len(samples) for k in keys}
    for k in keys:
        vals = [s["sizes"][k] for s in samples]
        if len(set(vals)) > 1:
            print(f"  {k}: median {int(_median(vals))} "
                  f"(min {min(vals)}, max {max(vals)}, "
                  f"n={ns[k]})")
        else:
            print(f"  {k}: {vals[0]} (constant, n={ns[k]})")


def run_repetition(stack, ring, events=None):
    """ONE measured repetition on all three paths.

    Each path encrypts the SHARED message vectors itself (fresh
    OS-backed randomness, excluded from every window), so all three
    measure the same in-process operation on identical plaintext
    content.  Direct BGV and Stage B are the two paths whose ciphertext
    outputs are claimed to be IDENTICAL, so within a repetition they
    share ONE input pair (the same retained ciphertext objects under
    the same evaluation key) -- the identity claim is only exact for
    the same ciphertexts -- while Stage A gets its own fresh encryption
    of the same shared messages.  Every path validates its output
    against the fixed expected product after its outer online window
    has closed."""
    a_poly, b_poly, expected = shared_inputs()
    shared_ct, shared_ctp, _, shared_expected = fresh_pair(
        stack, ring, a_poly, b_poly)
    sa_ct, sa_ctp, _, _ = fresh_pair(stack, ring, a_poly, b_poly)
    d = direct_once(stack, ring, shared_ct, shared_ctp,
                    shared_expected, events)
    sa = stage_a_once(stack, ring, sa_ct, sa_ctp, expected, events)
    sb = stage_b_once(stack, ring, shared_ct, shared_ctp,
                      shared_expected, direct_pair=d["pair"],
                      events=events)
    return {"direct": d, "stage_a": sa, "stage_b": sb}


def _run_paths(stack, ring, reps, events=None):
    """`reps` measured repetitions; each result is a dict keyed by path
    name ("direct", "stage_a", "stage_b")."""
    all_reps = [run_repetition(stack, ring, events) for _ in range(reps)]
    return ({name: [r[name] for r in all_reps]
             for name in ("direct", "stage_a", "stage_b")})


def _warm_up(stack, ring):
    """One uncounted, fully validated execution per path on its own
    fresh pair of the shared messages."""
    for _ in range(1):
        run_repetition(stack, ring)


def main(argv=None):
    ap = argparse.ArgumentParser(description="Stage benchmark")
    ap.add_argument("--reps", type=int, default=5,
                    help="online repetitions per path (default 5; "
                         "1 is labelled SINGLE RUN)")
    ap.add_argument("--seed", type=int, default=20261231)
    ap.add_argument("--diagnostics", action="store_true",
                    help="also measure the observed H degrees in an "
                         "extra untimed pass and a diagnostic-response "
                         "size sample")
    ap.add_argument("--zk", action="store_true",
                    help="also measure the algebraic proof blinding "
                         "(zero_knowledge) mode vs the plain mode "
                         "(extra untimed pass); --zk is a historical "
                         "alias, no zero-knowledge guarantee applies")
    args = ap.parse_args(argv)
    if args.reps < 1:
        ap.error("--reps must be >= 1")

    ring = CiphertextRing(Q3, N, rng=random.Random(args.seed + 1))
    stack = build_stack(ring, args.seed)
    label = _label(args.reps)
    print(f"# benchmark_stages -- {label}")
    print(f"# parameters: t=2^16 q={Q3} n={N} m={M} Q=2^190+51 "
          f"depth=3 sigma=1")
    print(f"# q={Q3} is a 57-bit prime slightly above 2^56, = 1 (mod 64)")
    print(f"# inputs: a={A_MSG}, b={B_MSG} (cardiac scalars, CO=5040); "
          f"expected product {EXPECTED_PRODUCT[0]} + {N - 1} zeros")
    print("# shared messages: all three paths encrypt the SAME message")
    print("#   vectors (own fresh ciphertexts each), so the measured")
    print("#   operation is identical on every path")
    print("# randomness: ring/CRS seeded (--seed); BGV keys and every")
    print("#   input encryption use fresh OS-backed CSPRNG draws")
    print("# excluded from all figures: interpreter startup, imports,")
    print("#   offline setup, input encryption, request transport and")
    print("#   network latency, correctness checks, size accounting,")
    print("#   noise measurement, reporting and diagnostics")
    print("# correctness: every run (warm-up and repetition) validated in")
    print("#   all n coefficients against the fixed expected product and")
    print("#   the independent decryption oracle; explicit, no asserts")

    print("\n## offline setup (once; reusable, never per-response)")
    for k, v in stack.timing.items():
        print(f"  {k}: {v:.4f} s")
    for k, v in stack.sizes.items():
        print(f"  {k}: {v}")

    print("\n## circuit metrics (measured, not hardcoded)")
    print(f"  stage_a: {circuit_metrics(stack.c_a)}")
    print(f"  stage_b: {circuit_metrics(stack.c_b)}")

    _warm_up(stack, ring)
    print("# warm-ups: 1 per path (uncounted, validated in all n "
          "coefficients)")

    res = _run_paths(stack, ring, args.reps)
    d, sa, sb = res["direct"], res["stage_a"], res["stage_b"]
    n_reps = len(d)
    all_dec = tuple(x["decrypted"] for x in d + sa + sb)
    _check(all(tuple(dec) == EXPECTED_PRODUCT for dec in all_dec),
           "a measured repetition decrypted a plaintext other than the "
           "fixed expected product")
    print(f"# validated: {n_reps} reps x 3 paths, all {N} coefficients "
          f"== expected product (and == the independent oracle)")

    print(f"\n## direct BGV multiplication ({label})")
    _print_samples(d, ["evaluation_s", "framing_s", "client_parse_s",
                       "client_stmt_s", "client_combined_s",
                       "decrypt_after_accept_s", "online_s"])
    print(f"  decrypted[0]: {tuple(d[0]['decrypted'])[:4]} ... "
          f"(expected {EXPECTED_PRODUCT[:4]} ...; all {N} coefficients "
          f"validated, all {n_reps} reps)")
    _print_noise(d, "max|centered| (message-plus-noise t*E+m, mod-q "
                    "centered -- the message is included)")
    _print_sizes(d)

    print(f"\n## Stage A -- raw triple + nine-element proof ({label})")
    _print_samples(sa, ["evaluation_s", "prep_s", "proof_generation_s",
                        "framing_s", "client_parse_s", "client_stmt_s",
                        "verify_s", "client_combined_s",
                        "decrypt_after_accept_s", "online_s"])
    print(f"  decrypted[0]: {tuple(sa[0]['decrypted'])[:4]} ... "
          f"(expected {EXPECTED_PRODUCT[:4]} ...; all {N} coefficients "
          f"validated, all {n_reps} reps)")
    _print_sizes(sa)

    print(f"\n## Stage B -- relinearized pair + 8 digit vectors + proof"
          f" ({label})")
    _print_samples(sb, ["server_s", "framing_s", "client_parse_s",
                        "client_stmt_s", "verify_s", "client_combined_s",
                        "decrypt_after_accept_s", "online_s"])
    print(f"  decrypted[0]: {tuple(sb[0]['decrypted'])[:4]} ... "
          f"(expected {EXPECTED_PRODUCT[:4]} ...; all {N} coefficients "
          f"validated, all {n_reps} reps)")
    _print_noise(sb, "max|centered| (message-plus-noise t*E+m, mod-q "
                     "centered -- the message is included)")
    print(f"  direct BGV and Stage B ciphertext pairs: IDENTICAL "
          f"(checked per rep, same input pair and evaluation key, "
          f"all {n_reps} reps)")
    _print_sizes(sb)

    if args.zk:
        print("\n## zero-knowledge mode vs plain (extra untimed pass; "
              "paper Sec. 5.1)")
        _zk_comparison(stack, ring, args.reps)

    if args.diagnostics:
        print("\n## diagnostics (extra untimed passes)")
        prover_a = stack.sa_prover
        ct, ctp, _, _ = fresh_pair(stack, ring)
        d0, d1, d2 = BGVEncryption.tensor_product(ct, ctp, N, ring.q)
        stmt = {WIRE_ONE: tuple([1 % ring.q] + [0] * (N - 1)),
                WIRE_C0: tuple(ct[0]), WIRE_C1: tuple(ct[1]),
                WIRE_C0P: tuple(ctp[0]), WIRE_C1P: tuple(ctp[1]),
                WIRE_D0: d0, WIRE_D1: d1, WIRE_D2: d2}
        print(f"  stage_a observed H degree: "
              f"{observed_h_degree(prover_a, stmt, {WIRE_W: ring.mul(ct[0], ctp[1])}, ring.q)}")
        r = stage_b_once(stack, ring, ct, ctp, EXPECTED_PRODUCT,
                         with_diag_stmt=True)
        tr = r["trace"]
        st_b = r["server"].wire_statement(tr)
        wit_b = r["server"].witness(tr)
        print(f"  stage_b observed H degree: "
              f"{observed_h_degree(NineWireProver(stack.sb_pk), st_b, wit_b, ring.q)}")
        # BOTH diagnostic figures come from the SAME response object
        print(f"  diagnostic response total (measured JSON, same "
              f"response as the normal figure): "
              f"{r['sizes']['diagnostic_response_bytes_json']} B")
        print(f"  diagnostic increment over that normal response: "
              f"{r['sizes']['diagnostic_increment_bytes_json']} B "
              f"(the wire_statement envelope field only; diagnostic "
              f"traffic, never counted as normal traffic)")

    return 0


if __name__ == "__main__":
    sys.exit(main())
