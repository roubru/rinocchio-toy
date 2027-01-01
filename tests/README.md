# Tests

[← Root README](../README.md) · [← Docs index](../docs/README.md)

Dependency: **pytest** (the repo pins nothing beyond it; `pytest.ini`
registers one marker, `slow` — "full-size (n = 32) end-to-end runs;
excluded with `-m "not slow"`"). Run everything from the repo root.

## Test groups

| File | Covers |
|---|---|
| [../tests/test_bgv.py](../tests/test_bgv.py) | BGV scheme: roundtrip over all 256 plaintexts, key separation, homomorphic ops incl. wrap, multiplicative roundtrip + noise budget, depth-2 chains, ciphertext validity |
| [../tests/test_bgv_switch.py](../tests/test_bgv_switch.py) | The public BGV switch (digit convention, key layout) at the integration parameters |
| [../tests/test_circuit_qrp.py](../tests/test_circuit_qrp.py) | Generic ring-compiler algebra (no encoding, no BGV) |
| [../tests/test_digit_bridge.py](../tests/test_digit_bridge.py) | Bridge circuit: bit conditions, packed byte equalities, reconstruction, comparator bound |
| [../tests/test_ring_mult.py](../tests/test_ring_mult.py) | Stage-A ring-multiplication proof: honest accept, decrypt to 5040, random plaintext pairs, tamper rejection (inputs, `d0`/`d1`/`d2`, coefficients, proof elements), bad witness, key-package validation |
| [../tests/test_nine_wire.py](../tests/test_nine_wire.py) | Nine-element proof: schema/encoding validation, per-coordinate identities, instrumentation vs an independent oracle, work scaling independent of gate count |
| [../tests/test_zero_knowledge.py](../tests/test_zero_knowledge.py) | Zero-knowledge mode (paper Sec. 5.1): blinded plaintexts vs an independent formula, randomized proofs, unchanged verifier, zero-delta identity, wrong-statement rejection |
| [../tests/test_stage_b.py](../tests/test_stage_b.py) | Stage B compiler equivalence (ring vs scalar representations, constraint-for-constraint) plus a full-size honest Stage B run |
| [../tests/test_stage_b_integration.py](../tests/test_stage_b_integration.py) | Stage B end-to-end acceptance: cross-process proof from the public package alone, digit-view recreation, verify-before-decrypt under `-O`, rejection matrix, benchmark-orchestration regression tests |

## Commands

Fast subset (skips the `slow` marker — 242 of 309 tests collected;
within `test_stage_b_integration.py` this keeps 27 of 91):

```bash
python3 -m pytest -q -m "not slow"
```

Full suite including the slow full-size Stage B cases (pass `-m ""`;
without it the `slow` tests are still collected and run — the marker
only exists so `-m "not slow"` can deselect them):

```bash
python3 -m pytest -q -m ""
```

Focused examples:

```bash
python3 -m pytest tests/test_stage_b_integration.py -q -m "not slow"
python3 -m pytest tests/test_stage_b.py -q
```

## Subprocess tests

`test_stage_b_integration.py` spawns `python -m rinocchio.stage_b_client` as a
subprocess (`sys.executable`) fed a data-only JSON request on stdin —
the cross-process prover-holds-only-the-public-package check and the
`-O` acceptance re-check. These runs are among the slowest tests.

## Smoke test (not pytest)

[smoke_nine_wire.py](../demos/smoke_nine_wire.py) is a manual Stage-A
harness: honest roundtrip, tamper rejections, bad-witness prover error
vs verifier rejection, and random pairs (seeded, 10/10 random pairs):

```bash
python3 -m demos.smoke_nine_wire    # expect exit 0
python3 smoke_nine_wire.py             # root launcher, same behavior
```

## Expected duration and caveats

- The slow full-size Stage B cases dominate: on the reference machine
  (Python 3.13, no Sage) the full suite `-m ""` took **~7–10 minutes**
  (historical runs: 428–551 s for 270–309 tests), and
  `test_stage_b_integration.py` alone ~6 minutes. The fast subset is
  much quicker, but individual Stage B setup fixtures are not instant —
  no test is claimed to finish "in seconds".
- **`python3 -O`**: five pre-existing `test_bgv.py` checks fail under
  `-O` because they rely on `assert` as the test mechanism (pre-existing
  and unrelated to the protocol). The Stage B acceptance path is
  assert-free and verified to pass unchanged under `-O`. Do not assume
  every test or demo is `-O`-safe: Demo 3's final checks are
  `assert`-based (see [demos/README.md](../demos/README.md)).
- No test requires Sage. Demo 1 (Sage-only) is exercised by the demo
  script, not the pytest suite.