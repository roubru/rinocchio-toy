# Paper Mapping

[← Root README](../README.md) · [← Docs index](README.md)

Primary reference: *"Rinocchio: SNARKs for Ring Arithmetic"* by Rayan
Ganesh, Andreea Nitulescu, Eleonora Soria-Vazquez — IACR ePrint
2021/322, <https://eprint.iacr.org/2021/322>. The repo also references
a locally supplied PDF (`ganesh2021.pdf`, untracked). **Section numbers
below follow the supplied PDF; the revised ePrint revision's section
numbering is NOT verified against it** — see "Unverified references"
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
| App. D/E | Relinearization / key switching excluded from the CRS | Stage A stops at the raw tensor product (the paper's boundary); Stage B is a **project extension** (below) |
| Negacyclic ring `Z_q[X]/(Xⁿ+1)`, `q ≡ 1 mod 2n`, exceptional sets | ring prerequisites for the QRP | [../encoding_ring_mult.py](../rinocchio/encoding_ring_mult.py): `CiphertextRing`, `find_qb`, `is_prime` |

## Project-specific choices (not paper mechanisms)

- **Stage B relinearization circuit — project extension.** The
  composed 146-gate circuit that proves the BGV relinearization switch
  itself ([../stage_b_circuit.py](../rinocchio/stage_b_circuit.py),
  [../stage_b_client.py](../rinocchio/stage_b_client.py)) is educational code,
  not a paper construction. The paper's protocol stops at the raw tensor
  product; a proof of the raw product must not be claimed to prove an
  independently relinearized ciphertext.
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

- **Zero-knowledge is computational, not statistical**: the ZK mode
  (Sec. 5.1) blinds the decoded plaintexts with per-proof uniform
  deltas, but the designated verifier decodes everything with `sk` and
  can always re-check the identity; indistinguishability holds only
  against adversaries WITHOUT the verification key, under the
  Regev encoding's semantic security
  ([zero_knowledge.md](zero_knowledge.md)). The demos do not enable
  ZK by default.
- **Honest-prover only**: no malicious-prover soundness argument; the
  Demo 1 forgery counts (0/200) are empirical checks against
  linear-only attack attempts, not a proof.
- **Designated-verifier**: verification requires the verifier's secret
  keys; a public verifier would need a different proof system.
- **Consistency between BGV-encrypted and Regev-encoded words** (Demo 4)
  is trusted, not proven.
- **Toy parameters and distributions**: small `n`, toy noise; no
  security or performance claim.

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
  (`alpha_max ≥ 1` assertion), not a proof of a worst-case bound; and
  the sampler's noise reach exceeds the documented `noise_bound = 4`
  (measured up to 7 at the Demo 3 parameters). Both are documented in
  [protocol.md](protocol.md) and flagged for separate review.