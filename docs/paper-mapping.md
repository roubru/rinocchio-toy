# Paper Mapping

[← Root README](../README.md) · [← Docs index](README.md)

Primary reference: *"Rinocchio: SNARKs for Ring Arithmetic"* by Chaya
Ganesh, Anca Nitulescu, Eduardo Soria-Vazquez — original 2021
Protocol Labs paper; revised edition IACR ePrint 2021/322,
<https://eprint.iacr.org/2021/322>. The repo also references a locally
supplied PDF (`ganesh2021.pdf`, untracked). Citations below are given
PER EDITION: the original Protocol Labs paper's Fig. 2 and construction
discussion is Sec. 5.1 (Fig. 2); in the revised ePrint edition the
corresponding material is Sec. 5.1 (Fig. 1), the randomized
("zero-knowledge") variant is Sec. 5.3 (Fig. 2), the Regev encoding is
Sec. 7.2 (secret key sampled in `Z_Q^n`), the relinearization cost
discussion is Sec. 7.3, and the statistical simulation argument is
Theorem 4 of the revised edition. **Section numbers below follow the
supplied PDF unless an edition is named** — see "Unverified references"
below.

## Paper sections → implementation

| Paper (per supplied PDF) | What it defines | Where it lives |
|---|---|---|
| Sec. 3, Def. 1–2 | QRP / polynomial-commitment machinery | [../encoding_ring_mult.py](../rinocchio/encoding_ring_mult.py): `RingMultQRP` (interpolation points, target polynomial, gate set) |
| Sec. 5.1, Fig. 2 | The nine-element SNARK verification equations | [../rinocchio_faithful.py](../demos/rinocchio_faithful.py): prover/verifier for the 7-wire Demo 1; [../nine_wire_proof.py](../rinocchio/nine_wire_proof.py): `NineWireProver.build_proof` / `NineWireSession.verify` for the Stage-A ciphertext-multiplication statement |
| Sec. 7.2 | Regev-style encoding `Gen`/`E_sk`/`D_sk`/`Eval`, linear-only | [../encoding_regev.py](../rinocchio/encoding_regev.py): `RegevParams`, `RegevEncoding`, `LinearEvaluator` |
| Sec. 7.2 noise budget | encoding correctness window | [../encoding_regev.py](../rinocchio/encoding_regev.py): the `RegevParams` bound `depth·((q−1)+(q−1)·lin_coeffs)·n·q·σ < Q/4` |
| Sec. 7.3 | Two-layer architecture; ring match `q_enc = q_bgv`; multiplication via the ciphertext-component ring | Demo 4 (word-level match); Demo 3 / [../encoding_ring_mult.py](../rinocchio/encoding_ring_mult.py): `CiphertextRing` with `q` as both BGV ciphertext and QRP ring modulus |
| Sec. 7.3 + App. D | QRP for ciphertext multiplication (tensor-product gates) | [../encoding_ring_mult.py](../rinocchio/encoding_ring_mult.py): `RingMultQRP`; [../nine_wire_proof.py](../rinocchio/nine_wire_proof.py) + [../nine_wire_stage_a.py](../rinocchio/nine_wire_stage_a.py): setup CRS (`alpha`/`beta`), gate construction, per-coordinate identity + scaled-quotient checks |
| App. D/E (original); Sec. 7.3 (revised) | Relinearization / key-switching material outside this CRS construction; the revised edition's Sec. 7.3 discusses its COSTS rather than excluding it outright | Stage A stops at the raw tensor product; Stage B proves the switch itself as a **local design choice** (below) |
| Negacyclic ring `Z_q[X]/(Xⁿ+1)`, `q ≡ 1 mod 2n`, exceptional sets | ring prerequisites for the QRP | [../encoding_ring_mult.py](../rinocchio/encoding_ring_mult.py): `CiphertextRing`, `find_qb`, `is_prime` |

## Project-specific choices (not paper mechanisms)

- **Stage B relinearization circuit — local design choice.** The
  composed 146-gate circuit that proves the BGV relinearization switch
  itself ([../stage_b_circuit.py](../rinocchio/stage_b_circuit.py),
  [../stage_b_client.py](../rinocchio/stage_b_client.py)) is educational code,
  not a paper construction. The paper's protocol stops at the raw tensor
  product; a proof of the raw product must not be claimed to prove an
  independently relinearized ciphertext. The blanket "relinearization
  cannot be proved" reading is corrected by the revised edition's
  Sec. 7.3, which discusses relinearization COSTS rather than an
  exclusion; the specific circuit and its digit bridge remain this
  project's own design.
- **Digit/CRT bridge.** The eight public digit vectors and their two
  derived views are a toy-specific bridge connecting the switch to the
  QRP statement, not a mechanism from the paper
  ([../digit_bridge_circuit.py](../rinocchio/digit_bridge_circuit.py)).
- **Binary BGV secret** (`{0,1}^n`, not the ternary shorthand) and the
  centered-binomial stand-in for the Gaussian noise
  ([../encoding_bgv.py](../rinocchio/encoding_bgv.py)).
- **`D_sk`-based root detection and image verification.** Sec. 7.2
  explicitly allows implementing these oracles with `D_sk`; this
  encoding's `D_sk` is exact, and the prover side (the point of the
  exercise) is genuinely CRS + `Eval` only.

## What is NOT proved here

- **No zero-knowledge or soundness guarantee is established.** The
  blinding mode (original Sec. 5.1; revised Sec. 5.3) adds per-proof
  uniform algebraic deltas, but uniform decoded side values under
  ideal draws and unit multipliers do not establish simulation of the
  complete encoded transcript, and designated verification alone does
  not determine the type of zero knowledge. The revised edition's
  Theorem 4 gives a statistical simulation argument under ITS
  construction; this repo neither reproduces nor verifies it
  ([zero_knowledge.md](zero_knowledge.md)). The demos do not enable
  blinding by default.
- **Honest-prover only**: no malicious-prover soundness argument; the
  Demo 1 forgery counts (0/200) are empirical checks against
  linear-only attack attempts, not a proof, and no "negligible
  probability" is inferred from them.
- **No semantic-security claim** is made for the encoding or the BGV
  layer: toy experiments with toy distributions cannot establish
  indistinguishability, and nothing about the relative distribution of
  secret keys (e.g. the historical `Z_q^n` vs `Z_Q^n` deviation, closed
  in verification format v3) is claimed to be harmless or harmful from
  experiment alone.
- **Designated-verifier**: verification requires the verifier's secret
  keys; a public verifier would need a different proof system.
- **Consistency between BGV-encrypted and Regev-encoded words**: in
  the kept parallel-consistency demonstration this pairing is TRUSTED,
  not proven. The repaired Demo 4 does not encode plaintexts at all:
  it proves gates over the ciphertext components themselves.

## Unverified references and known discrepancies

- The **revised ePrint 2021/322 section numbering** (some notes cite
  "Sec. 7.2–7.4", "Fig. 1") differs from the supplied PDF's numbering
  (this repo cites "Sec. 7.1–7.3", "Fig. 2"). The mapping above is
  verified against the **supplied PDF only**; do not assume it
  transfers to the revision.
- The claim that relinearization cannot be proved is a statement about
  **this encoding's CRS and the paper's construction here** — the
  Appendix D/E discussion excludes key-switching material from the
  paper's CRS. It must **not** be read as a general prohibition on FHE
  key switching: the Stage B circuit demonstrates that a
  relinearization switch over an already-reduced fixed-modulus
  polynomial can be expressed as an ordinary QRP circuit. Whether other
  encodings or CRS designs admit it is out of scope of the available
  evidence.
- The `NineWireSetup` blinding window is an implemented parameter check
  (`alpha_max ≥ 1`, raised as an explicit `ValueError`), not a proof of
  a worst-case bound; the sampler's hard support is the shared
  `noise_support(sigma) = 16·sigma` for integer sigma (endpoints
  attained), shared with `RegevEncoding._noise` via
  [../encoding_regev.py](../rinocchio/encoding_regev.py). Both are
  documented in [protocol.md](protocol.md).

## Known deviations and format notes

- **Regev secret key domain (CLOSED, versioned migration)**: both paper
  editions' Sec. 7.2 sample the encoding secret in `Z_Q^n`. The original
  implementation used `Z_q^n`; a separate versioned change (verification
  package **format version 3**) aligned `RegevEncoding.gen()` and the
  `enc_sk` parser to `[0, Q)` while ring elements stay in `[0, q)`.
  Format migration: v2 verification packages are **not** parseable by
  the v3 parser (exact version match); regenerate keys and rerun the
  round-trip/budget tests. The boundary serialization case (`enc_sk`
  entries above `q`) is covered by
  [../tests/test_rinocchio_review.py](../tests/test_rinocchio_review.py).
  Remaining related deviation: the proving package (format v2) is
  unchanged — the `Z_q^n`-era `circuit_id`/column layout was never
  versioned against the paper's blinding-column set (next bullet).
- **v2 proving package**: publishes the scalar `beta`, omits the three
  `beta`-weighted blinding columns (`E(r_side·beta·t(s))`), restricts
  `alpha` and `beta` to bounded scalars, and derives some hat columns by
  scaling existing encodings instead of freshly encoded scaled
  plaintext columns. The paper keeps `beta` in the verification
  material.
- **Fixed-modulus BGV-style layer**: the demonstrated FHE operations
  are the fixed-modulus BGV-style add / scalar multiplication /
  relinearization switch implemented here, not a full variable-modulus
  BGV scheme.
- **Linear evaluator API vs extractability**: the paper's security
  argument assumes an extractability (linear-only) property of the
  evaluator; this repo offers the linear EVALUATOR API and shape
  checks, but the shape/schema checks enforce syntax only, not
  encoding validity under an extraction assumption.