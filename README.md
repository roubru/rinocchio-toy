# Rinocchio Toy — Regev-style Encoding + BGV-style FHE

An educational, **honest-prover**, **designated-verifier** toy
implementation of the Rinocchio SNARK from
*"Rinocchio: SNARKs for Ring Arithmetic"*
(Chaya Ganesh, Anca Nitulescu, Eduardo Soria-Vazquez — original
2021 Protocol Labs paper; revised edition IACR ePrint 2021/322; the
local `ganesh2021.pdf` is untracked), instantiated with the paper's
Section 7 building blocks: a linear-only Regev-style encoding plus an
asymmetric BGV-style FHE layer. The point is to show that a **key-less
server** can compute on encrypted data and attach a genuine Rinocchio
proof that a client verifies **before** decrypting.

The nine-element proof has an optional **algebraic proof blinding**
mode (paper Sec. 5.1: per-proof uniform deltas enter the side elements
and the quotient via the `Tblind` CRS columns; exposed as
`zero_knowledge=True` / the `--zk` flag, kept as an alias). It adds
algebraic randomization to the proof elements; this implementation
**establishes no zero-knowledge or soundness guarantee** — uniform
decoded side values under ideal draws and unit multipliers do not
establish simulation of the complete encoded transcript, and
designated verification alone does not determine the type of zero
knowledge. The revised paper's Theorem 4 gives a statistical
simulation argument under its construction, which is not reproduced or
verified here. The blinding mode IS enabled in Demo 4
(`demos/rinocchio_faithful.py`) and in `demos/smoke_nine_wire.py` — the
mode is exercised, but it hides nothing from anyone who sees the proof
and the public CRS (the a-part solve in
[tests/test_malicious_prover.py](tests/test_malicious_prover.py)::
test_zk_a_part_solve_expected_to_succeed documents this)
([docs/zero_knowledge.md](docs/zero_knowledge.md)).

**Scope limits, stated up front.** Designated-verifier: verification
needs the verifier's secret keys. The encoding's linear-only property
is NOT cryptographically secure at these parameters: at the default toy
parameters the encoding secret is recoverable from the public encoding
with an LLL lattice attack in seconds (demonstrated by
`test_lwe_secret_recovery_expected_to_succeed` in
[tests/test_malicious_prover.py](tests/test_malicious_prover.py),
marked expected-to-succeed because it documents an inherent limitation
rather than a bug). Prover-side attack tests live in the same file and
assert the verifier REJECTS the attacks it can check. **Toy parameters**:
the LWE secret dimension is a separate knob (`lwe_dim` in
`RegevParams` / `NineWirePublicKey`, split from the ring degree `slots`
— paper Sec. 7.2's "combining N copies" leaves it free; the demos run
it at small "toy" dimensions), but no `lwe_dim` value here was chosen
as a security estimate (no lattice-estimator run was done). This
demonstrates protocol
data flow, not production security or performance. Stage B's
relinearization circuit is a local design choice, not a paper
construction ([docs/paper-mapping.md](docs/paper-mapping.md)).

## Quick start (no Sage needed)

```bash
python3 -m demos.rinocchio_faithful --no-fig2
```
(A root forwarding launcher keeps the old command line working:
`python3 rinocchio_faithful.py --no-fig2` behaves identically.)

Demos 2–4 are pure Python. Demo 3 encrypts `SV = 70` and `HR = 72`,
has the key-less server compute the product with a Rinocchio proof,
and the client verifies before decrypting:

```text
client decrypts the VERIFIED product: CO = 70 * 72 = 5040
```

**Demo 1 (optional)** runs the paper's Fig. 2 SNARK over the
`GR(2⁸,2)` ring and needs Sage (`python3 -m demos.rinocchio_faithful`). On a
Sage-less machine without `--no-fig2` the script exits non-zero; with
`--no-fig2`, Demo 1 is reported UNEXECUTED and the run exits 0.

## What each path computes and proves

| | Direct BGV | Stage A | Stage B |
|---|---|---|---|
| Command | tests + [benchmark](benchmarks/README.md) | Demo 3 (`--no-fig2` above) | [tests](tests/README.md) + benchmark |
| Server computes | tensor product + relinearization switch (public `evk`) | raw tensor product `(d₀, d₁, d₂)` | relinearized pair `(u₀, u₁)` via the 146-gate circuit |
| Proof | none | 9-element proof of the 4 raw-product gates | 9-element proof of the composed circuit |
| Client receives | ciphertext pair | `(d₀, d₁, d₂)` + proof | `(u₀, u₁)` + 8 public digit vectors + proof |
| Client verifies, then decrypts | nothing / BGV-decrypts with `sk` | designated-verifier session on retained inputs + returned triple, then decrypts | envelope check against retained material + evaluation key, then decrypts the pair |
| Source | [rinocchio/encoding_bgv.py](rinocchio/encoding_bgv.py) | [rinocchio/nine_wire_proof.py](rinocchio/nine_wire_proof.py), [rinocchio/nine_wire_stage_a.py](rinocchio/nine_wire_stage_a.py) | [rinocchio/stage_b_circuit.py](rinocchio/stage_b_circuit.py), [rinocchio/stage_b_client.py](rinocchio/stage_b_client.py) |

Demo 2 exercises the BGV layer in isolation; Demo 4 runs the paper's
Section 7 two-layer VC protocol (`MAP = (Sys + 2·Dia)/3` over
encrypted inputs). Demo 3 is the end-to-end cardiac-output
deliverable.

## Guides

| Guide | Covers |
|---|---|
| [docs/README.md](docs/README.md) | Reading order, import-path migration |
| [rinocchio/README.md](rinocchio/README.md) | Module responsibilities (source map) |
| [docs/protocol.md](docs/protocol.md) | Schemes, roles, keys, three moduli, proof fields, Stage A/B statements |
| [docs/paper-mapping.md](docs/paper-mapping.md) | Paper sections → code, project choices, unverified references |
| [demos/README.md](demos/README.md) | The four demos, commands, expected outputs |
| [benchmarks/README.md](benchmarks/README.md) | The single authoritative benchmark table and methodology |
| [tests/README.md](tests/README.md) | Test groups, fast and full commands, caveats |

## Reference

Rinocchio paper: IACR ePrint 2021/322 — <https://eprint.iacr.org/2021/322>
(section numbers in this repo follow the supplied PDF; see
[docs/paper-mapping.md](docs/paper-mapping.md) for what is and is not
verified against it). Earlier exploratory implementations live in
`archive/` (historical, not part of the active paths).