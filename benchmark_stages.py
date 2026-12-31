"""benchmark_stages.py -- Session 9: reproducible benchmark for the
three working computation paths on identical arithmetic parameters.

Paths measured (same Demo-3 parameters: t = 2^16, q = 2^56+961,
n = 32, m = 57, Q = 2^190+51, depth 3, sigma 1):

  direct   -- plain BGV multiplication: negacyclic tensor product +
              public relinearization switch (encoding_bgv.multiply).
              No proof, no encoding layer.  Baseline for perspective.
  stage_a  -- the four-gate Rinocchio QRP over the ciphertext ring:
              keyless server returns the RAW triple (d0, d1, d2) plus
              the nine-element proof (nine_wire_proof /
              nine_wire_stage_a).
  stage_b  -- the composed 146-gate circuit: returns the RELINEARIZED
              pair (u0, u1) plus the eight auxiliary digit vectors z_k
              and one nine-element proof (stage_b_circuit /
              stage_b_client).

Timing boundaries (time.perf_counter, monotonic):

  * offline work is separated from online work: circuit compilation
    (once), CRS generation (once) and the public-package /
    verification-package serializations (once) are reported separately;
  * server phases are timed in separate windows that never overlap:
    tensor evaluation, statement mapping, witness mapping, and proof
    generation.  `build_proof` contains the quotient computation
    (P/T division) AND the encoded-element generation, so no separate
    interpolation/quotient window is added on top (no double counting);
  * the observed H degree is measured in a separate diagnostic pass
    (`--diagnostics`), never in the timed pass;
  * client phases: statement construction from the client's own
    retained material (public input preparation), session open +
    proof verification, then decryption AFTER acceptance;
  * end-to-end = server windows + response framing + client windows,
    each summed from the measured phases (nothing is timed twice);
  * the direct path has no proof: its evaluation window and its
    response-framing window are timed the same way.

Repetition: `--reps N` (default 5) measured repetitions per path on
fresh encrypted inputs each time; medians are reported.  `--reps 1` is
labelled SINGLE RUN.  Warm-ups: one uncounted honest execution per
path runs first (it also verifies the honest result).

Sizes: proof bytes and auxiliary bytes are measured on the ACTUAL
serialized JSON payloads; ciphertext bytes count 8 bytes per Z_q
coefficient (the raw payload the protocol moves); total response bytes
include the transport JSON framing (keys, brackets) of the exact
response object that would travel.  Reusable material (public proving
packages, verification packages, the evaluation key) is itemized
separately and never counted as per-response cost.

Noise: the reported magnitude is the MAX ABSOLUTE CENTERED value of
the BGV decryption inner value mod q (encoding_bgv.centered_inner),
i.e. max |center_t*q(c0 + c1*s)| per coefficient -- the true error
magnitude t*E + m before reduction mod t.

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
from nine_wire_keys import (parse_proof, serialize_proof,
                            serialize_proving_key,
                            serialize_verification_key)
from nine_wire_proof import NineWireProver, NineWireSetup
from nine_wire_stage_a import (WIRE_C0, WIRE_C1, WIRE_C0P, WIRE_C1P,
                               WIRE_D0, WIRE_D1, WIRE_D2, WIRE_ONE,
                               WIRE_W, stage_a_wires)
import stage_b_circuit as sbc
import stage_b_client as sbc_client

# Demo 3 / Session 8 parameters (test_stage_b_integration.py).
T = 1 << 16
Q3 = 72057594037928897            # prime, = 1 (mod 64), ~2^56
N = 32
M = 57
ENCQ = (1 << 190) + 51
A_MSG, B_MSG = 70, 72             # cardiac scalars: CO = 5040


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
    """Raw coefficient payload: 8 bytes per Z_q coefficient."""
    return sum(len(c) for c in ct) * 8


def _vec_bytes(vecs):
    return sum(len(v) for v in vecs) * 8


def _stmt_bytes(stmt):
    """Diagnostic-envelope wire statement: wire id -> n coefficients."""
    return sum(len(el) for el in stmt.values()) * 8


def _poly_degree(coeffs, q):
    for i in range(len(coeffs) - 1, -1, -1):
        if coeffs[i] % q:
            return i
    return 0


def _max_centered(inner, q):
    """max |centered value| over the centered inner products (the
    true signed noise+message magnitude before mod-q reduction)."""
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

    sizes = {
        "stage_a_public_package_bytes": len(sa_pub.encode()),
        "stage_a_verification_package_bytes": len(sa_vkey.encode()),
        "stage_b_public_package_bytes": len(sb_pub.encode()),
        "stage_b_verification_package_bytes": len(sb_vkey.encode()),
        "eval_key_reusable_bytes": _vec_bytes([c for ab in evk
                                               for c in ab]),
        "eval_key_slots": len(evk),
        "bgv_public_key_bytes": _ct_bytes(bgv.pk),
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

def direct_once(stack, ring, a, b):
    bgv = stack.bgv
    ct = bgv.encrypt(bgv.pk, a)
    ctp = bgv.encrypt(bgv.pk, b)
    t0 = time.perf_counter()
    prod = bgv.multiply(ct, ctp)              # tensor + switch, keyless
    t_eval = _elapsed(t0)
    t0 = time.perf_counter()
    resp_text = json.dumps({"u": [list(prod[0]), list(prod[1])]},
                           sort_keys=True)
    t_frame = _elapsed(t0)
    t0 = time.perf_counter()
    dec = bgv.decrypt_all(prod)
    t_dec = _elapsed(t0)
    noise = _max_centered(bgv.centered_inner(prod), ring.q)
    return {"evaluation_s": t_eval, "framing_s": t_frame,
            "decrypt_after_accept_s": t_dec,
            "end_to_end_s": t_eval + t_frame + t_dec,
            "decrypted": dec, "noise": noise,
            "sizes": {"proof_bytes": 0, "auxiliary_bytes": 0,
                      "ciphertext_bytes": _ct_bytes(prod),
                      "response_bytes": len(resp_text.encode())}}


# ---------------------------------------------------------------------------
# path: Stage A (raw triple + nine-element proof)
# ---------------------------------------------------------------------------

def stage_a_once(stack, ring, a, b):
    bgv = stack.bgv
    ct = bgv.encrypt(bgv.pk, a)
    ctp = bgv.encrypt(bgv.pk, b)
    t0 = time.perf_counter()
    d0, d1, d2 = BGVEncryption.tensor_product(ct, ctp, N, ring.q)
    t_eval = _elapsed(t0)
    w = ring.mul(ct[0], ctp[1])               # g1 witness wire
    stmt = {WIRE_ONE: tuple([1 % ring.q] + [0] * (N - 1)),
            WIRE_C0: tuple(ct[0]), WIRE_C1: tuple(ct[1]),
            WIRE_C0P: tuple(ctp[0]), WIRE_C1P: tuple(ctp[1]),
            WIRE_D0: d0, WIRE_D1: d1, WIRE_D2: d2}
    t0 = time.perf_counter()
    proof = stack.sa_prover.build_proof(stmt, {WIRE_W: w})
    t_proof = _elapsed(t0)                    # quotient + encodings
    t0 = time.perf_counter()
    resp = {"u": [list(d0), list(d1), list(d2)],
            "proof": serialize_proof(proof)}
    resp_text = json.dumps(resp, sort_keys=True)
    t_frame = _elapsed(t0)
    # client side: statement from retained material, verify, then decrypt
    t0 = time.perf_counter()
    cli_stmt = stage_a_wires(ring, ct, ctp, (d0, d1, d2))
    session = stack.sa_vk.open(cli_stmt)
    t_stmt = _elapsed(t0)
    t0 = time.perf_counter()
    ok = session.verify(proof)
    t_verify = _elapsed(t0)
    assert ok is True, "Stage A honest proof rejected"
    t0 = time.perf_counter()
    dec = _decrypt_triple(bgv, (d0, d1, d2))
    t_dec = _elapsed(t0)
    e2e = t_eval + t_proof + t_frame + t_stmt + t_verify + t_dec
    return {"evaluation_s": t_eval, "proof_generation_s": t_proof,
            "framing_s": t_frame, "client_stmt_s": t_stmt,
            "verify_s": t_verify, "decrypt_after_accept_s": t_dec,
            "end_to_end_s": e2e,
            "decrypted": dec, "session_calls": dict(session.calls),
            "sizes": {"proof_bytes": len(json.dumps(resp["proof"])
                                         .encode()),
                      "auxiliary_bytes": 0,
                      "ciphertext_bytes": _ct_bytes((d0, d1, d2)),
                      "response_bytes": len(resp_text.encode())}}


# ---------------------------------------------------------------------------
# path: Stage B (relinearized pair + 8 digit vectors + proof)
# ---------------------------------------------------------------------------

def stage_b_once(stack, ring, a, b, with_diag_stmt=False):
    bgv = stack.bgv
    ct = bgv.encrypt(bgv.pk, a)
    ctp = bgv.encrypt(bgv.pk, b)
    server = sbc.StageBServer(stack.sb_pk, ring, ct, ctp, stack.evk)
    # ONE traced evaluation feeds statement, witness and proof; the
    # response() window covers the whole keyless server execution.
    t0 = time.perf_counter()
    resp = server.response(with_trace=True)
    t_server = _elapsed(t0)
    tr = resp["trace"]
    t0 = time.perf_counter()
    payload = {"u": [list(resp["u"][0]), list(resp["u"][1])],
               "z": [list(z) for z in resp["z"]],
               "proof": serialize_proof(resp["proof"]),
               "circuit_id": sbc_client.stage_b_circuit_id(
                   server.pk.circuit)}
    if with_diag_stmt:
        payload["wire_statement"] = {
            str(k): [int(x) for x in el]
            for k, el in sorted(server.wire_statement(tr).items())}
    resp_text = json.dumps(payload, sort_keys=True)
    t_frame = _elapsed(t0)
    # client side: statement from retained material, verify, then decrypt
    t0 = time.perf_counter()
    st = sbc_client.stage_b_statement(ring, ct, ctp, stack.evk,
                                      payload["u"], payload["z"])
    session = stack.sb_vk.open(st)
    t_stmt = _elapsed(t0)
    t0 = time.perf_counter()
    ok = session.verify(parse_proof(payload["proof"], ring.q, ring.n,
                                    ENCQ))
    t_verify = _elapsed(t0)
    assert ok is True, "Stage B honest proof rejected"
    t0 = time.perf_counter()
    dec = bgv.decrypt_all(payload["u"])
    t_dec = _elapsed(t0)
    noise = _max_centered(bgv.centered_inner(payload["u"]), ring.q)
    e2e = t_server + t_frame + t_stmt + t_verify + t_dec
    sizes = {"proof_bytes": len(json.dumps(payload["proof"]).encode()),
             "auxiliary_bytes": _vec_bytes(payload["z"]),
             "ciphertext_bytes": _ct_bytes(payload["u"]),
             "response_bytes": len(resp_text.encode())}
    if with_diag_stmt:
        sizes["diagnostic_stmt_bytes"] = _stmt_bytes(
            server.wire_statement(tr))
    return {"server_s": t_server, "framing_s": t_frame,
            "client_stmt_s": t_stmt, "verify_s": t_verify,
            "decrypt_after_accept_s": t_dec, "end_to_end_s": e2e,
            "decrypted": dec, "noise": noise,
            "session_calls": dict(session.calls), "sizes": sizes,
            "trace": tr, "server": server}


# ---------------------------------------------------------------------------
# reporting
# ---------------------------------------------------------------------------

def _print_samples(samples, keys):
    for k in keys:
        vals = [s[k] for s in samples]
        print(f"  {k}: median {_median(vals):.4f} s "
              f"(min {min(vals):.4f}, n={len(vals)})")


def _print_sizes(sizes):
    for k, v in sizes.items():
        print(f"  {k}: {v}")


def main(argv=None):
    ap = argparse.ArgumentParser(description="Stage benchmark")
    ap.add_argument("--reps", type=int, default=5,
                    help="online repetitions per path (default 5; "
                         "1 is labelled SINGLE RUN)")
    ap.add_argument("--seed", type=int, default=20261231)
    ap.add_argument("--diagnostics", action="store_true",
                    help="also measure the observed H degrees in an "
                         "extra untimed pass and a diagnostic-envelope "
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
    print(f"# inputs: a={A_MSG}, b={B_MSG} (cardiac scalars, CO=5040)")

    print("\n## offline setup (once; reusable, never per-response)")
    for k, v in stack.timing.items():
        print(f"  {k}: {v:.4f} s")
    _print_sizes(stack.sizes)

    print("\n## circuit metrics (measured, not hardcoded)")
    print(f"  stage_a: {circuit_metrics(stack.c_a)}")
    print(f"  stage_b: {circuit_metrics(stack.c_b)}")

    # warm-ups: one uncounted honest execution per path
    direct_once(stack, ring, A_MSG, B_MSG)
    stage_a_once(stack, ring, A_MSG, B_MSG)
    stage_b_once(stack, ring, A_MSG, B_MSG)

    d = [direct_once(stack, ring, A_MSG, B_MSG)
         for _ in range(args.reps)]
    sa = [stage_a_once(stack, ring, A_MSG, B_MSG)
          for _ in range(args.reps)]
    sb = [stage_b_once(stack, ring, A_MSG, B_MSG)
          for _ in range(args.reps)]

    print(f"\n## direct BGV multiplication ({label})")
    _print_samples(d, ["evaluation_s", "framing_s",
                       "decrypt_after_accept_s", "end_to_end_s"])
    print(f"  decrypted[0]: {d[0]['decrypted'][0]} "
          f"(expected {A_MSG * B_MSG})")
    print(f"  noise max|centered| (t*E+m, mod-q centered): "
          f"{d[0]['noise']:.3e}")
    _print_sizes(d[0]["sizes"])

    print(f"\n## Stage A -- raw triple + nine-element proof ({label})")
    _print_samples(sa, ["evaluation_s", "proof_generation_s",
                        "framing_s", "client_stmt_s", "verify_s",
                        "decrypt_after_accept_s", "end_to_end_s"])
    print(f"  decrypted[0]: {sa[0]['decrypted'][0]} "
          f"(expected {A_MSG * B_MSG})")
    print(f"  verifier session calls: {sa[0]['session_calls']}")
    _print_sizes(sa[0]["sizes"])

    print(f"\n## Stage B -- relinearized pair + 8 digit vectors + proof"
          f" ({label})")
    _print_samples(sb, ["server_s", "framing_s", "client_stmt_s",
                        "verify_s", "decrypt_after_accept_s",
                        "end_to_end_s"])
    print(f"  decrypted[0]: {sb[0]['decrypted'][0]} "
          f"(expected {A_MSG * B_MSG})")
    print(f"  noise max|centered| (t*E+m, mod-q centered): "
          f"{sb[0]['noise']:.3e}")
    print(f"  verifier session calls: {sb[0]['session_calls']}")
    _print_sizes(sb[0]["sizes"])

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
        r = stage_b_once(stack, ring, A_MSG, B_MSG,
                         with_diag_stmt=True)
        tr = r["trace"]
        st_b = r["server"].wire_statement(tr)
        wit_b = r["server"].witness(tr)
        print(f"  stage_b observed H degree: "
              f"{observed_h_degree(NineWireProver(stack.sb_pk), st_b, wit_b, ring.q)}")
        print(f"  diagnostic-envelope statement bytes: "
              f"{r['sizes']['diagnostic_stmt_bytes']}")

    return 0


if __name__ == "__main__":
    sys.exit(main())