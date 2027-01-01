# Benchmarks

[← Root README](../README.md) · [← Docs index](../docs/README.md)

This is the single authoritative benchmark home for the three
computation paths (direct BGV, Stage A, Stage B). The measurements
below are one fresh run of the current command on the environment
below, taken at commit `c2dd37c` (2026-12-31). Reproduce with:

```bash
.venv/bin/python -m benchmarks.benchmark_stages --reps 5 --diagnostics
```

A root launcher keeps the old command line working with identical
arguments and output format:

```
.venv/bin/python benchmark_stages.py --reps 5 --diagnostics
```

(`--reps` defaults to 5; `--seed` defaults to 20261231 and controls the
QRP ring/CRS randomness only; `--diagnostics` adds an untimed observed
H-degree pass and one diagnostic-response size sample; `--zk` adds an
untimed pass comparing the zero-knowledge proving mode against the
plain mode on Stage A — every ZK proof is validated with the unchanged
verifier and checked to differ from the plain proof.)

## Environment

Python 3.13.5 (`.venv`), Linux 6.12 x86_64, Intel Core i7-4770 @ 3.40
GHz, no Sage installed. Medians of 5 runs, one warm-up per path,
n = 5 samples per measurement unless labeled otherwise.

Parameters (identical on all three paths): `t = 2¹⁶`,
`q = 72057594037928897` (57-bit prime slightly above `2⁵⁶`, `≡ 1 mod
64`), `n = 32`, `m = 57`, `Q = 2¹⁹⁰ + 51`, depth 3, σ = 1, inputs
`70 · 72 = 5040`.

## Randomness: seeded setup vs random inputs

- QRP ring/CRS randomness is **seeded** (`--seed`, default 20261231) so
  CRS-dependent sizes are reproducible.
- Every BGV key (sk/pk/evk) and every input encryption uses fresh
  **OS-backed** `secrets` draws and is *not* reproducible.
- All three paths encrypt the **same shared message vectors** (fresh
  ciphertext draws each), so the measured operation is identical
  everywhere. Within one repetition the direct and Stage B paths
  additionally **share one drawn ciphertext pair** (their
  ciphertext-identity check is exact only for the same ciphertext
  objects under the same evaluation key); Stage A draws its own fresh
  pair of the same messages.

## Timing scope and its limitations

- **Excluded from every figure**: interpreter startup, package imports,
  offline setup, input encryption, request transport and network
  latency, correctness checks, size accounting, noise measurement,
  reporting and diagnostics. Transport is *simulated in-process* by
  serializing and consuming the response — no socket is opened.
- The **outer online window** per path opens immediately before that
  path's per-query server work and closes immediately after its output
  decryption (verify-before-decrypt order preserved); it is closed by
  the timed unit itself, so no caller-side post-processing can leak in.
- **Framing is symmetric**: every window includes JSON serialization
  *and* consumption (`json.loads`) of the response, and proof
  conversion. Client acceptance splits into *parse* and *verify*
  (disjoint windows, no double counting). Stage B runs exactly one
  traced evaluation per repetition, reused for diagnostics.
- These are **timing limitations of the earlier methodology, kept
  because no re-measurement supersedes them**: the windows are
  in-process (no real network), on one machine, with one warm-up per
  path and n = 5 medians; single-sample items (offline setup, diagnostic
  sizes) are labeled as such.
- Correctness (explicit checks, never `assert`) runs on **every**
  execution — warm-up and all measured repetitions: all `n = 32`
  coefficients of every decrypted result are validated against the
  fixed expected product `(5040, 0, …, 0)` *and* the independent
  decryption oracle; direct BGV and Stage B produce identical
  ciphertext pairs on the same input pair and evaluation key (5/5
  reps).

## Offline setup (once, reusable across queries — excluded from online figures; single measurements)

| Item | Stage A | Stage B |
|---|---|---|
| circuit compile | 0.0008 s | 0.0092 s |
| CRS generation | 0.1316 s | 45.02 s |
| package serialization | 0.0489 s | 31.98 s |
| proving package (serialized JSON) | 1,447,552 B | 95,909,084 B |
| verification package (serialized JSON) | 6,101 B | 132,909 B |

Shared online keys (single samples): BGV evaluation key **4,096 B raw
payload** (512 coefficients across 8 slots, fixed-width; not JSON);
BGV public key **512 B raw payload** (64 coefficients). The eight
Stage B digit vectors would occupy **2,048 B raw** fixed-width — a
**raw estimate** (`8·n·8`), not a measured transfer size.

## Online, per query (medians, n = 5; phase windows disjoint; the sum is the outer online window)

| Phase | Direct BGV | Stage A | Stage B |
|---|---|---|---|
| server evaluation | 0.0050 s | 0.0013 s | 1.2382 s¹ |
| witness + statement prep (server) | — | 0.0002 s | (in ¹) |
| proof generation | — | 0.0078 s | (in ¹) |
| response framing (serialize + consume) | 0.0001 s | 0.0020 s | 0.0020 s |
| client parse (JSON + parser + statement) | 0.0000 s | 0.0026 s | 0.0053 s |
| verification (proof conversion + session) | — | 0.0084 s | 0.1723 s |
| *combined client work (parse + stmt + verify)* | *0.0000 s* | *0.0115 s* | *0.1777 s* |
| BGV decryption after acceptance | 0.0002 s | 0.0006 s | 0.0002 s |
| **outer online window (server → decryption)** | **0.0054 s** | **0.0234 s** | **1.4141 s** |

¹ Stage B: one window around the traced evaluation *including* the
server-side witness/statement build and proof generation
(`response(with_trace=True)`); diagnostics consume the same trace and
add no timed work. Stage B's **payload conversion** (assembling the
response dict and `serialize_proof` of the proof) runs between the
server window and the framing window — same scope as Stage A's split
phases, just reported inside its own single server-side interval
rather than as separate rows.

## Serialized sizes (medians, n = 5; measured JSON text, not raw buffers)

| Item | Direct BGV | Stage A | Stage B |
|---|---|---|---|
| proof bytes | — | 564,746 (564,686–564,876) | 564,756 (564,693–564,781) |
| ciphertext output bytes | 1,211 (1,208–1,214) | 1,813 (1,806–1,816) | 1,211 (1,208–1,214) |
| auxiliary digit-vector bytes | — | — | 1,140 (1,124–1,148)² |
| total server response | 1,218 (1,215–1,221) | 566,580 (566,510–566,707) | 567,152 (567,111–567,191) |
| diagnostic response total (with `wire_statement`) | — | — | 587,399 B (single sample)³ |
| diagnostic increment over that normal response | — | — | 20,299 B (single sample) |

² The raw fixed-width footprint of the eight digit vectors is
`8·32·8 = 2,048 B` (a **raw estimate**); the 1,124–1,148 B figure is
the **measured** serialized-JSON contribution, smaller because JSON
text compresses zeros and short decimal strings.

³ The diagnostic total and its increment are both measured from the
**same** diagnostic response object; the `wire_statement` field is
diagnostic traffic and is never counted as normal traffic.

## Noise (medians over the 5 reps)

Max |centered coefficient| of the decrypted ciphertext is the
**centered inner product `t·E + m`** — message *plus* noise, centered
once mod `q` (not a pure-error quantity): direct BGV 7.1·10¹³
(3.8·10¹³–9.0·10¹³), Stage B 7.1·10¹³ (3.8·10¹³–9.0·10¹³) — both far
below `q/2 ≈ 3.6·10¹⁶`.

## Circuit metrics (`--diagnostics`, untimed)

Stage A — 4 gates, 9 wires (8 public, 1 intermediate), T-degree 4,
H-degree bound 2, observed 2. Stage B — 146 gates, 181 wires (47
public, 134 intermediate), T-degree 146, H-degree bound 144, observed
144. Observed degrees are the top nonzero quotient-coefficient index.

## Interpretation

- **Proof size vs circuit size.** Both SNARK paths transmit the same
  ~564.8 KB nine-element proof regardless of circuit. A fixed proof
  count does **not** establish constant *total* verification work: the
  verifier still evaluates the statement over every wire (Stage A:
  288/32/768 decode/identity/public-eval session calls; Stage B:
  288/32/4,512) and the verification key scales with the circuit
  (6.1 KB vs 132.9 KB).
- **Offline setup and reusable material.** CRS generation +
  serialization dominate: ~0.18 s (Stage A) vs ~77.0 s (Stage B, ~96
  MB proving package). Once generated, packages are reusable across
  arbitrarily many queries; online figures cover per-query work only.
- **Online proving costs.** Stage A: ~8 ms proof generation plus ~1.3
  ms tensor evaluation. Stage B: the ~1.24 s traced relinearization
  evaluation dominates.
- **Statement construction vs proof verification.** Stage B's client
  statement + session opening/verification (~0.18 s combined) dwarfs
  Stage A's (~0.012 s); for Stage B most of the combined figure is the
  verification itself, for Stage A parsing dominates. Verification cost
  tracks the statement/wire structure, not the proof length.
- **Direct BGV vs verified computation.** Verified computation costs
  roughly 4.3× (Stage A) to ~262× (Stage B) the outer online window of
  the same multiplication done directly, and ~465× (Stage A) to ~466×
  (Stage B) the response bytes.
- **Auxiliary-data overhead.** The eight public digit vectors add ~1.1
  KB of JSON — under 0.2% of the response, which is proof-dominated.

The benchmark's orchestration itself (timer closure, all-n validation,
shared inputs, pair identity, diagnostic byte difference) is covered by
regression tests in
[../test_stage_b_integration.py](../tests/test_stage_b_integration.py) using
fake clocks and stub servers — no elapsed-time thresholds.