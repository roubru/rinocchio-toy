# Demos

[← Root README](../README.md) · [← Docs index](../docs/README.md)

All four demos live in one script,
[rinocchio_faithful.py](../demos/rinocchio_faithful.py) (canonical
module path `demos.rinocchio_faithful`). Demos 2–4 are
pure Python; only Demo 1 needs Sage (its circuit ring `GR(2⁸,2)` uses
Sage polynomial rings).

```bash
# Demo 1 + 2 + 3 + 4 (requires Sage for Demo 1)
python3 -m demos.rinocchio_faithful

# Demos 2-4 only; Demo 1 reported UNEXECUTED, still exits 0
python3 -m demos.rinocchio_faithful --no-fig2

# the root launchers forward to the same modules:
python3 rinocchio_faithful.py --no-fig2
```

Without `--no-fig2` on a Sage-less machine the script reports the
missing dependency and exits non-zero. `--no-fig2` is honored
independently of Sage availability. Exit code is 0 iff every demo that
actually ran passed.

## Demo 1 — the Fig. 2 SNARK over `GR(2⁸,2)` (optional, needs Sage)

A 7-wire toy circuit over `GR(2⁸,2) = (Z/256)[t]/(t²+t+1)`: the
key-less prover builds the proof from CRS columns, the designated
verifier runs both `D_sk` oracles (image + root/span/α checks), and an
adversary with the full CRS but no `sk` tries to forge.

Expected: honest proof accepted, one-flipped-unit tamper rejected, and
**0/200** forgeries accepted under both random and structured
linear-only attacks (`q = 256`, `Q = 2⁶¹ − 1`, `n = 64`, `depth = 1`).

## Demo 2 — BGV inputs in isolation

`demo_bgv_inputs` exercises the HE layer alone (no SNARK): encrypt the
words `u = {1, 90, 60, 210}` with `pk` only, decrypt, and evaluate
homomorphically (`t = 256`, `q = 2³²`, `n = 32`; `sk` is ternary over
`{-1, 0, 1}`).

Expected output (exact values, noise-dependent figures vary per run):

```text
decrypt roundtrip: [1, 90, 60, 210] == [1, 90, 60, 210]
homomorphic add: 2*1 + 90 = 92 (expected 92 mod 256)
scalar_mult: 3*1 = 3 (expected 3)
noise: centered inner = ..., bound = 1048576 (q/2 = 2147483648)
all ciphertexts pass syntactic validity check
```

## Demo 3 — cardiac output, Stage A (the core deliverable)

`demo_cardiac_output` is an **untrusted, key-less server** computing
the encrypted cardiac output `CO = SV · HR` and returning a genuine
Rinocchio proof of the ciphertext multiplication; the client verifies
**before** decrypting. This is the demo that exercises **Stage A** —
the raw three-component tensor product with the nine-element proof
(see [docs/protocol.md](../docs/protocol.md) for the statement layout and
the Stage A / Stage B distinction).

Run it as part of the full script (it is not separately selectable).
Expected output:

```text
client verifies the Rinocchio proof: OK
client decrypts the VERIFIED product: CO = 70 * 72 = 5040 (expected 5040 mod 65536)
noise: max|coef| = ... << q/2 = 36028797018964448
```

Parameters: `t = 2¹⁶`, `q = 72057594037928897` (57-bit prime,
`≡ 1 mod 64`), `n = 32`, `Q = 2¹⁹⁰ + 51`, `depth = 3`, `σ = 1`.
Tamper rejection and random-pair coverage for this path live in
[../tests/test_ring_mult.py](../tests/test_ring_mult.py),
[../tests/test_nine_wire.py](../tests/test_nine_wire.py) and
[smoke_nine_wire.py](../demos/smoke_nine_wire.py) — see
[tests/README.md](../tests/README.md).

**Stage B is not exercised by Demo 3.** The relinearized-product path
is covered by its own tests
([../tests/test_stage_b.py](../tests/test_stage_b.py),
[../tests/test_stage_b_integration.py](../tests/test_stage_b_integration.py)) and
the [benchmark](../benchmarks/README.md).

## Demo 4 — the two-layer VC protocol (paper Sec. 7)

`demo_vc_protocol` verifies `3·MAP = Sys + 2·Dia` over encrypted
inputs: the client BGV-encrypts **and** Regev-encodes its words (the
encoding `sk` is shared with the verifier); the server does BGV
homomorphic eval **and** a nine-element SNARK proof via `Eval` only;
the verifier runs the `D_sk` checks and unblinds the exact sum; the
client decrypts and multiplies by `3⁻¹ mod 256`.

Expected output: `3*MAP = 44` (`= 300 mod 256`) decrypted after the
proof verifies, and `MAP = 100` — the exact integer quotient since
`300` is divisible by 3. Parameters: BGV `t = 256`, `q =
72057594037928897` (the split prime, `q = 1 mod 64`), `n = 32`;
encoding `Q = 2¹⁹⁰ + 51`, `σ = 1`, `depth = 1`. The circuit has 2
multiplication-shaped gates, all wires public and the witness empty;
the CRS carries 17 blinded columns. The blinding factors are sampled
fresh uniform units per setup (no fixed toy constants). Note this demo
is NOT a succinctness demo: with every wire public, the verifier does
more work than recomputing the statement (`c_sys + 2·c_dia`) directly.

## Step-by-step example

Demo 3's printed output walks the full pipeline in order — a good
first read alongside the flow in
[docs/protocol.md](../docs/protocol.md):

```text
client keygen; SV = 70, HR = 72 (client-side values)
CRS: <n> blinded columns over 4 gate points (public package ... bytes; secrets stay verifier-side)
server computes the raw tensor product (d0, d1, d2) and a 9-element Rinocchio proof (no secret key)
client verifies the Rinocchio proof: OK
client decrypts the VERIFIED product: CO = 70 * 72 = 5040
```

Note on `python3 -O`: the verify-before-decrypt branch in Demo 3 uses
explicit `if not ok: raise SystemExit`, but the final demo assertions
(e.g. `CO == expected`) are `assert`-based and are stripped under
`-O`; the demos are therefore not claimed to be `-O`-safe end to end.
The Stage B acceptance path is `-O`-safe by design
([../stage_b_client.py](../rinocchio/stage_b_client.py)).