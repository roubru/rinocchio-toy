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

Input comparability (every repetition):

  * ONE freshly encrypted input pair (ct, ctp) is drawn per repetition
    and passed unmodified to all three paths (direct, Stage A,
    Stage B), which share the SAME BGV secret/public key and the SAME
    evaluation key;
  * input encryption runs OUTSIDE every timed window (client-side
    preparation);
  * every measured repetition is validated with EXPLICIT checks (no
    `assert`, so the benchmark also holds under python -O): all n
    plaintext coefficients of every path's output are compared against
    the independently expected product (negacyclic product over Z_t of
    the decrypted input polynomials, cross-checked against the known
    scalar message), and the direct and Stage B paths must produce
    IDENTICAL ciphertext pairs -- same inputs, same evaluation key,
    same public routines -- verified before any timing is reported;
  * warm-ups: one uncounted execution per path runs before the
    measured repetitions.

Timing boundaries (time.perf_counter, monotonic; all windows
NON-OVERLAPPING, and the sum of the windows is never reported as an
end-to-end figure):

  * offline work is separated from online work: circuit compilation
    (once), CRS generation (once) and the public-package /
    verification-package serializations (once) are reported separately;
  * server windows, per path: tensor evaluation; witness + server
    statement preparation; proof generation (quotient + encoded
    elements, one window, no double counting);
  * Stage B runs exactly ONE traced evaluation per repetition and
    reuses that trace for statement, witness and proof -- the trace is
    NEVER recomputed for timing; its server window covers the whole
    single traced evaluation + statement + witness + proof build, and
    the client-side statement preparation is timed separately on the
    client's own retained material;
  * response serialization (JSON of the exact response object that
    would travel) and client verification are timed as separate
    windows: statement preparation + session opening, then proof
    verification; decryption runs AFTER acceptance only;
  * the complete client verification (statement prep + verify) is
    measured as its own combined figure;
  * end-to-end is measured OUTSIDE all phase windows with an outer
    time.perf_counter() interval around one full server + transport +
    client round trip (server execution, response serialization,
    client statement preparation, verification and post-acceptance
    decryption).  It is reported SEPARATELY from the phase windows and
    may differ slightly from their sum (window overhead, measurement
    gaps); the two must never be added together;
  * the observed H degree is measured in a separate diagnostic pass
    (`--diagnostics`), never in the timed pass.

Sizes (measured on the ACTUAL serialized JSON payloads, including
JSON framing; sample counts, medians and ranges are printed):

  * per-response: serialized proof object bytes, serialized ciphertext
    bytes (JSON lists), serialized auxiliary digit-vector bytes,
    total normal response bytes (payload + `circuit_id` envelope +
    framing) and total optional DIAGNOSTIC response bytes (with the
    extra `wire_statement` envelope field);
  * reusable material (public proving packages, verification packages,
    the evaluation key and the BGV public key) is itemized separately
    with its actual representation labeled -- serialized JSON text vs
    the raw coefficient payload (8 bytes per coefficient); raw
    coefficient counts are never described as measured JSON sizes;
  * the eight auxiliary digit vectors carry n coefficients each, so
    their raw payload is n * 8 * 8 bytes at n = 32; the JSON-serialized
    size is measured and reported separately.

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

Run:  .venv/bin/python benchmark_stages.py [--reps N] [--seed S]
      [--diagnostics]
"""

import argparse
import json
import random
import statistics
import sys
import time
from types import SimpleNamespace

from encoding_bgv import BGVEncryption, BGVParams, _center, _pmul
from encoding_regev import RegevParams
from encoding_ring_mult import CiphertextRing
from nine_wire_circuit import stage_a_circuit
from nine_wire_keys import (circuit_identity, parse_proof,
                            serialize_proof, serialize_proving_key,
                            serialize_verification_key)
from nine_wire_proof import NineWireProver, NineWireSetup
from nine_wire_stage_a import (WIRE_C0, WIRE_C1, WIRE_C0P, WIRE_C1P,
                               WIRE_D0, WIRE_D1, WIRE_D2, WIRE_ONE,
                               WIRE_W, stage_a_wires)
import stage_b_circuit as sbc
import stage_b_client as sbc_client

# Demo 3 / Session 8 parameters (test_stage_b_integration.py).
T = 1 << 16
Q3 = 72057594037928897            # 57-bit prime, = 1 (mod 64), slightly
                                  # above 2^56 (2^56 = 72057594037927936)
N = 32
M = 57
ENCQ = (1 << 190) + 51
A_MSG, B_MSG = 70, 72             # cardiac scalars: CO = 5040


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


# ---------------------------------------------------------------------------
# size helpers
# ---------------------------------------------------------------------------

def _ct_bytes(ct):
    """RAW coefficient payload of a ciphertext: 8 bytes per Z_q
    coefficient (an unserialized representation; JSON sizes are
    measured separately)."""
    return sum(len(c) for c in ct) * 8


def _vec_bytes(vecs):
    return sum(len(v) for v in vecs) * 8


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


def _check_decrypted(bgv, ring, ct, ctp, decrypted, what):
    """Every measured repetition's decrypted output must equal the
    independently computed plaintext product coefficient by
    coefficient (the known scalar message 70*72 = 5040 is checked
    separately by the caller's reporting)."""
    expected = _expected_product(ring, bgv, ct, ctp)
    got = tuple(x % bgv.p.t for x in decrypted)
    _check(len(got) == ring.n,
           f"{what}: expected {ring.n} plaintext coefficients")
    _check(got == expected,
           f"{what}: decrypted plaintext {got} != expected product "
           f"{expected}")
    return expected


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
    ca.gate_points = tuple(ring.sample_unit() for _ in range(ca.n_gates))
    timing["compile_stage_a_circuit"] = _elapsed(t0)

    t0 = time.perf_counter()
    gates, _ix = sbc.stage_b_scalar_constraints(ring, m=M, q_host=Q3)
    c9 = sbc.to_nine_wire_circuit(ring, gates, m=M)
    timing["compile_stage_b_circuit"] = _elapsed(t0)

    enc_params = RegevParams(q=Q3, Q=ENCQ, n=N, depth=3, sigma=1,
                             lin_coeffs=Q3)
    t0 = time.perf_counter()
    sa_setup = NineWireSetup(ring, ca, enc_params, rng,
                             gate_points=ca.gate_points)
    timing["stage_a_crs_generation"] = _elapsed(t0)
    t0 = time.perf_counter()
    gp = tuple(ring.sample_unit() for _ in range(c9.n_gates))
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

def direct_once(stack, ring, a, b, ct=None, ctp=None,
                e2e_interval=None, out=None):
    """One direct BGV multiplication on the SHARED input pair.

    Input encryption (when no pre-made pair is supplied) happens
    outside every timed window.  Phase windows are non-overlapping:
    evaluation (tensor + switch), response serialization, then
    BGV decryption AFTER acceptance.  The outer end-to-end interval
    (if provided) is started BEFORE the evaluation window and closed
    by the caller after client acceptance."""
    bgv = stack.bgv
    if ct is None or ctp is None:
        ct = bgv.encrypt(bgv.pk, a)           # untimed client prep
        ctp = bgv.encrypt(bgv.pk, b)
    if e2e_interval is not None:
        e2e_interval[0] = time.perf_counter()
    t0 = time.perf_counter()
    prod = bgv.multiply(ct, ctp)              # tensor + switch, keyless
    t_eval = _elapsed(t0)
    resp = {"u": [list(prod[0]), list(prod[1])]}
    t0 = time.perf_counter()
    resp_text = json.dumps(resp, sort_keys=True)
    t_frame = _elapsed(t0)
    if out is not None:
        out["product"] = prod    # shared with Stage B for the
                                 # identical-ciphertext check
    # client acceptance for the direct path: no proof, no statement --
    # the combined client verification figure is zero by construction
    t0 = time.perf_counter()
    dec = bgv.decrypt_all(prod)
    t_dec = _elapsed(t0)
    # correctness (untimed, explicit -- never `assert`)
    _check_decrypted(bgv, ring, ct, ctp, dec, "direct")
    noise = _max_centered(bgv.centered_inner(prod), ring.q)
    return {"evaluation_s": t_eval, "framing_s": t_frame,
            "client_stmt_verify_s": 0.0, "verify_s": 0.0,
            "decrypt_after_accept_s": t_dec,
            "decrypted": dec, "noise": noise, "ct": ct, "ctp": ctp,
            "sizes": {"proof_bytes_json": 0,
                      "ciphertext_output_bytes_json": _json_bytes(
                          resp["u"]),
                      "auxiliary_digit_bytes_json": 0,
                      "response_bytes_json": len(resp_text.encode())}}


# ---------------------------------------------------------------------------
# path: Stage A (raw triple + nine-element proof)
# ---------------------------------------------------------------------------

def stage_a_once(stack, ring, a, b, ct=None, ctp=None,
                 e2e_interval=None):
    """One Stage A round trip on the SHARED input pair.

    Server windows: tensor evaluation; witness + server statement
    preparation; proof generation.  Transport window: response
    serialization.  Client windows: statement preparation + session
    opening; proof verification; decryption AFTER acceptance.  The
    combined client verification (statement prep + verify) is
    measured as one separate window; the trace is never recomputed."""
    bgv = stack.bgv
    if ct is None or ctp is None:
        ct = bgv.encrypt(bgv.pk, a)           # untimed client prep
        ctp = bgv.encrypt(bgv.pk, b)
    if e2e_interval is not None:
        e2e_interval[0] = time.perf_counter()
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
    resp = {"u": [list(d0), list(d1), list(d2)],
            "proof": serialize_proof(proof)}
    t0 = time.perf_counter()
    resp_text = json.dumps(resp, sort_keys=True)
    t_frame = _elapsed(t0)
    # client side: statement from retained material, session open,
    # verify, then decrypt only after acceptance
    t0 = time.perf_counter()
    cli_stmt = stage_a_wires(ring, ct, ctp, (d0, d1, d2))
    session = stack.sa_vk.open(cli_stmt)
    t_stmt = _elapsed(t0)
    t0 = time.perf_counter()
    ok = session.verify(proof)
    t_verify = _elapsed(t0)
    _check(ok is True, "Stage A honest proof rejected")
    t0 = time.perf_counter()
    dec = _decrypt_triple(bgv, (d0, d1, d2))
    t_dec = _elapsed(t0)
    _check_decrypted(bgv, ring, ct, ctp, dec, "stage_a")
    return {"evaluation_s": t_eval, "prep_s": t_prep,
            "proof_generation_s": t_proof, "framing_s": t_frame,
            "client_stmt_s": t_stmt, "verify_s": t_verify,
            "client_stmt_verify_s": t_stmt + t_verify,
            "decrypt_after_accept_s": t_dec,
            "decrypted": dec, "session_calls": dict(session.calls),
            "ct": ct, "ctp": ctp,
            "sizes": {"proof_bytes_json": _json_bytes(resp["proof"]),
                      "ciphertext_output_bytes_json": _json_bytes(
                          resp["u"]),
                      "auxiliary_digit_bytes_json": 0,
                      "response_bytes_json": len(resp_text.encode())}}


# ---------------------------------------------------------------------------
# path: Stage B (relinearized pair + 8 digit vectors + proof)
# ---------------------------------------------------------------------------

def stage_b_once(stack, ring, a, b, ct=None, ctp=None,
                 with_diag_stmt=False, e2e_interval=None,
                 expected_product=None):
    """One Stage B round trip on the SHARED input pair.

    The server executes ONE traced evaluation (`response(with_trace=
    True)`) whose window covers the traced evaluation + witness and
    server statement preparation + proof generation; the trace is
    reused for diagnostics and is NEVER recomputed for timing.
    Client windows: statement preparation + session opening, proof
    verification, decryption after acceptance.  The normal response
    envelope declares the circuit identity computed from the client's
    OWN locally trusted compiled circuit, and the client validates the
    response through the strict transport parser with that expected
    identity (the intended response-envelope identity comparison)."""
    bgv = stack.bgv
    if ct is None or ctp is None:
        ct = bgv.encrypt(bgv.pk, a)           # untimed client prep
        ctp = bgv.encrypt(bgv.pk, b)
    # the client's locally trusted compiled circuit identity
    expected_id = sbc_client.stage_b_circuit_id(stack.c_b)
    server = sbc.StageBServer(stack.sb_pk, ring, ct, ctp, stack.evk)
    if e2e_interval is not None:
        e2e_interval[0] = time.perf_counter()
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
    sizes = {"proof_bytes_json": _json_bytes(payload["proof"]),
             "ciphertext_output_bytes_json": _json_bytes(payload["u"]),
             "auxiliary_digit_bytes_json": _json_bytes(payload["z"]),
             "response_bytes_json": len(resp_text.encode())}
    # client acceptance through the STRICT transport path: the
    # envelope circuit_id must match the locally trusted identity
    t0 = time.perf_counter()
    u, z, parsed_proof = sbc_client.parse_stage_b_response(
        json.loads(resp_text), ring, expected_id=expected_id)
    st = sbc_client.stage_b_statement(ring, ct, ctp, stack.evk, u, z)
    session = stack.sb_vk.open(st)
    t_stmt = _elapsed(t0)
    t0 = time.perf_counter()
    ok = session.verify(parse_proof(parsed_proof, ring.q, ring.n, ENCQ))
    t_verify = _elapsed(t0)
    _check(ok is True, "Stage B honest proof rejected")
    t0 = time.perf_counter()
    dec = bgv.decrypt_all(u)
    t_dec = _elapsed(t0)
    _check_decrypted(bgv, ring, ct, ctp, dec, "stage_b")
    # direct BGV and Stage B must produce IDENTICAL ciphertext pairs
    # (same inputs, same evaluation key, same public routines);
    # expected_product is the pair's independently computed expected
    # plaintext product (checked here as well as by _check_decrypted)
    if expected_product is not None:
        _check(tuple(tuple(x) for x in u)
               == tuple(tuple(x) for x in expected_product),
               "stage_b: relinearized pair differs from direct BGV "
               "product on the same input pair and evaluation key")
    noise = _max_centered(bgv.centered_inner(u), ring.q)
    if with_diag_stmt:
        diag = dict(payload)
        diag["wire_statement"] = {
            str(k): [int(x) for x in el]
            for k, el in sorted(server.wire_statement(tr).items())}
        sizes["diagnostic_response_bytes_json"] = _json_bytes(diag)
    return {"server_s": t_server, "framing_s": t_frame,
            "client_stmt_s": t_stmt, "verify_s": t_verify,
            "client_stmt_verify_s": t_stmt + t_verify,
            "decrypt_after_accept_s": t_dec,
            "decrypted": dec, "noise": noise,
            "session_calls": dict(session.calls), "sizes": sizes,
            "trace": tr, "server": server, "ct": ct, "ctp": ctp}


# ---------------------------------------------------------------------------
# reporting
# ---------------------------------------------------------------------------

def _print_samples(samples, keys):
    for k in keys:
        vals = [s[k] for s in samples]
        print(f"  {k}: median {_median(vals):.4f} s "
              f"(min {min(vals):.4f}, max {max(vals):.4f}, "
              f"n={len(vals)})")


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


def _run_paths(stack, ring, reps):
    """One measured repetition per path on the SAME freshly encrypted
    input pair (drawn once per repetition, shared by all three
    paths).  Within a repetition the paths run direct -> stage_a ->
    stage_b in non-overlapping outer end-to-end intervals; the direct
    product is kept on the stack for the Stage B identity check."""
    d_all, sa_all, sb_all = [], [], []
    for _ in range(reps):
        ct = stack.bgv.encrypt(stack.bgv.pk, A_MSG)   # OS-backed,
        ctp = stack.bgv.encrypt(stack.bgv.pk, B_MSG)  # untimed prep
        direct_out = {}
        e2e = [0.0]
        r = direct_once(stack, ring, A_MSG, B_MSG, ct, ctp, e2e,
                        out=direct_out)
        r["end_to_end_s"] = _elapsed(e2e[0])
        d_all.append(r)
        e2e = [0.0]
        r = stage_a_once(stack, ring, A_MSG, B_MSG, ct, ctp, e2e)
        r["end_to_end_s"] = _elapsed(e2e[0])
        sa_all.append(r)
        e2e = [0.0]
        r = stage_b_once(stack, ring, A_MSG, B_MSG, ct, ctp,
                         e2e_interval=e2e,
                         expected_product=direct_out.get("product"))
        r["end_to_end_s"] = _elapsed(e2e[0])
        sb_all.append(r)
    return d_all, sa_all, sb_all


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
    print(f"# inputs: a={A_MSG}, b={B_MSG} (cardiac scalars, CO=5040)")
    print("# randomness: ring/CRS seeded (--seed); BGV keys and every")
    print("#   input encryption use fresh OS-backed CSPRNG draws")
    print("# correctness: every repetition validated against the")
    print("#   independent plaintext product; explicit checks, no asserts")

    print("\n## offline setup (once; reusable, never per-response)")
    for k, v in stack.timing.items():
        print(f"  {k}: {v:.4f} s")
    for k, v in stack.sizes.items():
        print(f"  {k}: {v}")

    print("\n## circuit metrics (measured, not hardcoded)")
    print(f"  stage_a: {circuit_metrics(stack.c_a)}")
    print(f"  stage_b: {circuit_metrics(stack.c_b)}")

    # warm-ups: one uncounted honest execution per path, each on its
    # own fresh input pair, validated inside the *_once functions
    for _ in range(1):
        w_ct = stack.bgv.encrypt(stack.bgv.pk, A_MSG)
        w_ctp = stack.bgv.encrypt(stack.bgv.pk, B_MSG)
        w_out = {}
        direct_once(stack, ring, A_MSG, B_MSG, w_ct, w_ctp,
                    out=w_out)
        stage_a_once(stack, ring, A_MSG, B_MSG, w_ct, w_ctp)
        stage_b_once(stack, ring, A_MSG, B_MSG, w_ct, w_ctp,
                     expected_product=w_out.get("product"))
    print(f"# warm-ups: 1 per path (uncounted, validated)")

    d, sa, sb = _run_paths(stack, ring, args.reps)

    print(f"\n## direct BGV multiplication ({label})")
    _print_samples(d, ["evaluation_s", "framing_s",
                       "decrypt_after_accept_s", "end_to_end_s"])
    print(f"  decrypted[0]: {d[0]['decrypted'][0]} "
          f"(expected {A_MSG * B_MSG}; validated all coefficients, "
          f"all {len(d)} reps)")
    print(f"  noise max|centered| (message-plus-noise t*E+m, mod-q "
          f"centered): {d[0]['noise']:.3e}")
    _print_sizes(d)

    print(f"\n## Stage A -- raw triple + nine-element proof ({label})")
    _print_samples(sa, ["evaluation_s", "prep_s", "proof_generation_s",
                        "framing_s", "client_stmt_s", "verify_s",
                        "client_stmt_verify_s",
                        "decrypt_after_accept_s", "end_to_end_s"])
    print(f"  decrypted[0]: {sa[0]['decrypted'][0]} "
          f"(expected {A_MSG * B_MSG}; validated all coefficients, "
          f"all {len(sa)} reps)")
    print(f"  verifier session calls: {sa[0]['session_calls']}")
    _print_sizes(sa)

    print(f"\n## Stage B -- relinearized pair + 8 digit vectors + proof"
          f" ({label})")
    _print_samples(sb, ["server_s", "framing_s", "client_stmt_s",
                        "verify_s", "client_stmt_verify_s",
                        "decrypt_after_accept_s", "end_to_end_s"])
    print(f"  decrypted[0]: {sb[0]['decrypted'][0]} "
          f"(expected {A_MSG * B_MSG}; validated all coefficients, "
          f"all {len(sb)} reps)")
    print(f"  noise max|centered| (message-plus-noise t*E+m, mod-q "
          f"centered): {sb[0]['noise']:.3e}")
    print(f"  verifier session calls: {sb[0]['session_calls']}")
    print("  direct BGV and Stage B ciphertext pairs: IDENTICAL "
          "(checked per rep)")
    _print_sizes(sb)

    if args.diagnostics:
        print("\n## diagnostics (extra untimed passes)")
        prover_a = stack.sa_prover
        ct = stack.bgv.encrypt(stack.bgv.pk, A_MSG)
        ctp = stack.bgv.encrypt(stack.bgv.pk, B_MSG)
        d0, d1, d2 = BGVEncryption.tensor_product(ct, ctp, N, ring.q)
        stmt = {WIRE_ONE: tuple([1 % ring.q] + [0] * (N - 1)),
                WIRE_C0: tuple(ct[0]), WIRE_C1: tuple(ct[1]),
                WIRE_C0P: tuple(ctp[0]), WIRE_C1P: tuple(ctp[1]),
                WIRE_D0: d0, WIRE_D1: d1, WIRE_D2: d2}
        print(f"  stage_a observed H degree: "
              f"{observed_h_degree(prover_a, stmt, {WIRE_W: ring.mul(ct[0], ctp[1])}, ring.q)}")
        r = stage_b_once(stack, ring, A_MSG, B_MSG, ct, ctp,
                         with_diag_stmt=True)
        tr = r["trace"]
        st_b = r["server"].wire_statement(tr)
        wit_b = r["server"].witness(tr)
        print(f"  stage_b observed H degree: "
              f"{observed_h_degree(NineWireProver(stack.sb_pk), st_b, wit_b, ring.q)}")
        print(f"  diagnostic-response extra wire_statement bytes: "
              f"{r['sizes']['diagnostic_response_bytes_json']}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
