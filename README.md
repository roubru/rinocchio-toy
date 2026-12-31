# Rinocchio Toy — Regev-style Encoding + BGV-style FHE

A faithful educational toy of the **Rinocchio SNARK** from
*"Rinocchio: SNARKs for Ring Arithmetic"* (Ganesh, Nitulescu,
Soria-Vazquez), instantiated with the paper's Section 7 building
blocks — **no zero-knowledge**, honest-prover scheme only.

The goal: instantiate the paper's actual encoding machinery and show
that the three functions of Def. 6 (l-linear homomorphism, quadratic
root detection, image verification) genuinely carry the protocol — and
that the SNARK prover needs **no secret key at all**, only the CRS and
`Eval`.

**What is this in one paragraph?** A SNARK lets a *key-less* prover
convince a verifier that it computed the right function on inputs it
never decrypted. This repo demonstrates exactly that with the paper's
actual encoding scheme: everything below runs out of the box in a
couple of seconds, including an end-to-end example where a server
computes a patient's MAP from BGV-encrypted blood-pressure values and
proves the computation with a Rinocchio SNARK — without ever seeing a
secret key.

Suggested reading order: **Running** → **Demo 3** (the end-to-end
pipeline table is the best single entry point) → the two encoding
scheme tables → **Parameters at a glance**.

## Repository layout

| File | Role |
|---|---|
| [rinocchio_faithful.py](rinocchio_faithful.py) | Main demo: the Fig. 2 SNARK (7-wire GR(2⁸,2) circuit, honest proof / tamper rejection / open-set forgery), the standalone BGV demo, the **Stage-A cardiac-output demo** (encrypted CO = SV·HR with a genuine Rinocchio proof of the ciphertext multiplication), and the two-layer VC protocol (MAP over encrypted inputs) |
| [encoding_regev.py](encoding_regev.py) | The Regev-style encoding of Sec. 7.2: keyed LWE encoding with exact `q`-scaled decoding, `l`-linear `Eval`, `Dsk` oracles (decode, image check). Deliberately **no** homomorphic multiplication (linear-only) |
| [encoding_bgv.py](encoding_bgv.py) | Asymmetric two-component BGV-style FHE (Bitdefender-2023 notation) over `Z_q[X]/(Xⁿ+1)`: `KeyGen`/`Enc`/`Dec`/`Eval` with `add` + `scalar_mult` + relinearized `multiply`; messages are arbitrary plaintext ring elements (integers = constant polynomial); true uniform randomness via a fresh per-draw CSPRNG (`secrets.SystemRandom`) for all fresh secrets, small centered-binomial noise |
| [encoding_ring_mult.py](encoding_ring_mult.py) | **Stage A** shared algebra (paper Sec. 5 + 7.3 + App. D) — `CiphertextRing` (negacyclic `Z_q[X]/(Xⁿ+1)` ops, `find_qb`), `RingMultQRP` (gate points, target polynomial) and the plain-polynomial helpers |
| [nine_wire_proof.py](nine_wire_proof.py) | The nine-element Stage-A proof: `NineWireSetup`/`NineWirePublicKey`/`NineWireProver` and the designated-verifier `NineWireSession` — statement-bound (input ciphertexts + returned triple), decode/identity/scaled-quotient checks per ring coordinate, no gate recomputation |
| [nine_wire_stage_a.py](nine_wire_stage_a.py) | Stage-A statement adapter: `stage_a_setup`, `stage_a_wires`, `open_stage_a_session` — builds the circuit instance from `(ct, ctp, out)` and opens the verifying session |
| [nine_wire_keys.py](nine_wire_keys.py) | Explicit public proving package / private verification package (JSON) for the nine-wire proof, with strict validation on parse |
| [circuit_qrp.py](circuit_qrp.py) | Generic ring-circuit compiler used by the Stage B bridge and composed circuit (`Circuit`, linear-equality compilation through the fixed one wire) |
| [digit_bridge_circuit.py](digit_bridge_circuit.py) | Stage B.2 bridge: byte-range bit conditions, native digit reconstruction, canonical bound comparator and the single canonical builder `digit_views` (both ring views of one transmitted digit vector) |
| [stage_b_circuit.py](stage_b_circuit.py) | The composed Stage B circuit (146 gates): raw tensor + digit gadget + comparator + relinearization switch; `StageBServer` (keyless), `open_stage_b_session`; the deterministic scalar conversion `stage_b_scalar_constraints` / `to_nine_wire_circuit` |
| [stage_b_client.py](stage_b_client.py) | Stage B client side: canonical statement builder, compiled-circuit identity checks, the data-only request/worker transport, and `accept_stage_b` (verify BEFORE decrypt, explicit branching, `-O`-safe) |
| [test_stage_b.py](test_stage_b.py) | Compiler-equivalence tests (ring vs scalar representations, constraint-for-constraint) plus a full-size honest Stage B run |
| [test_stage_b_integration.py](test_stage_b_integration.py) | Stage B end-to-end acceptance: cross-process proof from the public package alone, digit-view recreation, verify-before-decrypt under `-O`, rejection matrix |
| [test_digit_bridge.py](test_digit_bridge.py) | Bridge-circuit tests: bit conditions, packed byte equalities, reconstruction, comparator bound |
| [test_circuit_qrp.py](test_circuit_qrp.py) | Generic ring-compiler tests |
| [test_bgv_switch.py](test_bgv_switch.py) | Unproved BGV switch tests at the integration parameters |
| [benchmark_stages.py](benchmark_stages.py) | Reproducible benchmark: direct BGV vs Stage A vs Stage B on identical parameters (`--reps`, medians, measured sizes; see the Benchmark section) |
| [test_bgv.py](test_bgv.py) | pytest suite for the BGV scheme (roundtrip over all 256 plaintexts, key separation, homomorphic ops incl. wrap, multiplicative roundtrip + noise budget, depth-2 chains, ciphertext validity) |
| [test_ring_mult.py](test_ring_mult.py) | pytest suite for the Stage-A ring-multiplication proof (honest accept, decrypt to 5040, random plaintext pairs, tamper rejection on inputs/`d0`/`d1`/`d2`/coefficients/proof elements, bad witness, key-package validation) on the nine-wire path |
| [test_nine_wire.py](test_nine_wire.py) | pytest suite for the nine-wire statement-bound proof (schema/encoding validation, per-coordinate identities, instrumentation vs an independent oracle, work scaling independent of gate count) |
| [smoke_nine_wire.py](smoke_nine_wire.py) | Manual harness for the nine-wire proof: honest roundtrip, tamper rejections, bad-witness prover error vs verifier rejection, random pairs |
| [archive/](archive/) | Earlier exploratory implementations kept for history (superseded by the files above) |

## Running

```bash
# demos (Demo 1 needs Sage — the circuit ring GR(2^8,2) uses Sage
# polynomial rings; on a Sage-less machine, --no-fig2 runs Demos 2-4)
python3 rinocchio_faithful.py
python3 rinocchio_faithful.py --no-fig2

# unit tests
python3 -m pytest test_bgv.py test_circuit_qrp.py test_ring_mult.py test_nine_wire.py -v

# manual Stage-A harness (honest roundtrip + tamper rejections + random pairs)
python3 smoke_nine_wire.py

# full test suite incl. the slow full-size Stage B cases (~8-10 min)
python3 -m pytest -m "" -q

# Stage B acceptance only (fast subset; add -m "" or drop for slow)
python3 -m pytest test_stage_b_integration.py -q -m "not slow"
python3 -m pytest test_stage_b.py -q

# benchmark: direct BGV vs Stage A vs Stage B (default 5 reps, medians)
python3 benchmark_stages.py --reps 5 --diagnostics
```

Environment notes (this machine): Python 3.13, no Sage installed, so
the Sage-dependent Fig. 2 demo ring `GR(2⁸,2)` (Demo 1) cannot run
here; every other demo and all test files above are pure Python.
`python3 -O` runs the acceptance path unchanged (no `assert` on it);
five pre-existing `test_bgv.py` checks fail under `-O` (they rely on
`assert` as a test mechanism) and are unrelated to the protocol.

## The two encoding schemes and their three Def. 6 functions

**Regev-style encoding** (`encoding_regev.py`), parameters
`Γ = (q, Q, n, alpha)`:

| Function | Definition | Notes |
|---|---|---|
| `Gen` | `s ←$ Z_q^n` | secret key, verifier only |
| `Esk(m)` | `a ←$ Z_Q^n`, `e ←$ chi`; `C = (a, <a,s> + q·e + m)` over `Z_Q` | `q`-scaled noise keeps the plaintext in a unit-width window, so decoding is exact |
| `Dsk(C)` | `m = (c1 − <a,s>) mod q` | exact recovery, no rounding |
| `Eval` | `sum_i c_i · C_i = Enc(sum_i c_i · m_i)`, `c_i ∈ Z_q` | the `l`-linear homomorphism; multiplication deliberately absent (linear-only) |

The three Def. 6 functions map onto the protocol as follows:

1. **l-linear homomorphism** — used by the *prover* to build every proof
   element from CRS columns alone.
2. **Quadratic root detection** (`Dsk`) — *verifier only*: decodes proof
   ciphertexts and checks the Fig. 2 verification equations.
3. **Image verification** (`Dsk`) — *verifier only*: syntactic validity of
   every proof ciphertext.

**BGV-style FHE** (`encoding_bgv.py`):

| Function | Definition | Notes |
|---|---|---|
| `KeyGen` | `s ←$ {0,1}^n`, `a ←$ Z_q`, `e ←$ chi`; `pk = (a·s + t·e, −a)` | binary secret, uniform public part, small noise; asymmetric — encryption needs only `pk` |
| `Enc(m)` | `m(X) ← R_t` any plaintext ring element (an integer is the constant polynomial); `u ←$ {0,1}^n`, `e0, e1 ←$ chi`; `c0 = pk0·u + t·e0 + m`, `c1 = pk1·u + t·e1` | prover-blind: a key-less server learns nothing about `m` |
| `Dec(c)` | `m' = (c0 + c1·s) mod t`, all coefficients | requires the secret key; plaintext window `t` |
| `Eval` | `add`: componentwise; `scalar_mult`: scale both components; `multiply`: negacyclic tensor product + relinearization via a public key `evk` | add/scalar noise grows linearly; multiplication folds the 3-component tensor product back to 2 components with a public switch key (no secret needed at the server) |

## Parameters at a glance

**Main demo — Fig. 2 SNARK over `GR(2⁸,2)`:**

| Parameter | Value | Meaning |
|---|---|---|
| `q` | `256` | encoding plaintext modulus (= `GR(2⁸,2)` coefficient ring) |
| `Q` | `2⁶¹ − 1` | encoding ciphertext modulus (prime, `gcd(q,Q)=1`) |
| `n` | `64` | LWE dimension |
| `depth` | `1` | number of homomorphic `Eval` levels the prover uses |
| `sigma` | auto | noise scale; constructor asserts `sigma·(q−1)^depth·n < Q/4` |

**Demo 2 — standalone BGV:** `t = 256` (plaintext), `q = 2³²`
(ciphertext), `n = 32`.

**Demo 3 — cardiac output, Stage A (verified encrypted multiplication):**

| Parameter | Value | Meaning |
|---|---|---|
| BGV/QRP plaintext `t` | `2¹⁶` | `SV`, `HR`, `CO` all fit; plaintext window |
| BGV/QRP ciphertext `q` | `72057594037928897` (`find_qb(32, 56)`; a **57-bit** prime slightly above `2⁵⁶`, ≡ 1 mod 64) | doubles as the QRP ring modulus |
| Ring `n` | `32` | negacyclic length |
| Encoding `Q` | `2¹⁹⁰ + 51` | Regev ciphertext modulus; the window for the blinding combinations |
| Encoding `depth` / `sigma` | `3` / `1` | explicit small noise; budget asserted by `RegevParams` |
| `alpha` | random `< Q/(8·K·q²)`, `K = 128` | window-safe blinding scalar (see Demo 3 below) |

Three distinct moduli, kept separate throughout: `t = 2¹⁶` (BGV
plaintext), `q` slightly above `2⁵⁶` — the 57-bit prime above (BGV
ciphertext = QRP ring), `Q ≈ 2¹⁹⁰` (outer Regev encoding ciphertext).

**Demo 4 — two-layer VC protocol:**

| Parameter | Value | Meaning |
|---|---|---|
| BGV `t` | `256` | BGV plaintext modulus (the mod-256 MAP window) |
| BGV `q` | `2³²` | BGV ciphertext modulus |
| BGV `n` | `32` | BGV vector length |
| encoding `q_enc` | `2³²` | encoding plaintext modulus = BGV ciphertext ring (Sec. 7.3 ring match) |
| encoding `Q` | `2¹²⁷ − 1` | encoding ciphertext modulus (Mersenne prime, `gcd(q_enc, Q)=1`) |
| encoding `n` | `32` | LWE dimension |
| encoding `depth` | `1` | one `Eval` level per proof element |
| encoding `sigma` | `auto` | `Q / (4·(q_enc−1)²·n)` = `16777216`; noise scale leaving a factor-4 margin. The `(q_enc−1)²` is because each operand's noise is `q·e` and a coefficient `< q` scales the whole ciphertext — budget `sigma·(q_enc−1)²·n < Q/4` holds by construction |
| inputs | `sys=120`, `dia=90` | blood-pressure words; `3·MAP = 300` (divisible by 3) |
| toy CRS units | `s=7`, `rv=13`, `rw=17`, `β=3` | secret point, blinding units, span factor (demo values) |

## Demo 1 — the Fig. 2 SNARK (main demo)

> Requires Sage (the `GR(2⁸,2)` ring). On a Sage-less machine, run
> `python rinocchio_faithful.py --no-fig2` for Demos 2–4 only: Demo 1
> is reported as UNEXECUTED and the process still exits 0. Without
> `--no-fig2` on a Sage-less machine the demo reports the missing
> dependency and exits non-zero.

Circuit: a 7-wire toy circuit over `GR(2⁸,2) = (Z/256)[t]/(t²+t+1)`
(Lagrange-basis wire selectors; IO wires {0,1,2,6}, mid wires {3,4,5},
gate points {0, 1+t}, `V(X) = X² − (1+t)X`).

| Role | Holds | Does |
|---|---|---|
| Prover | CRS + `Eval` only | builds the proof from CRS columns; never sees `sk`, never decrypts |
| Verifier | `sk`, secret CRS point `s`, blinding units | runs both `Dsk` oracles (image + root/span/alpha checks) |
| Adversary | full CRS, no `sk`, no witness | `Eval` is its only tool |

Verified: honest proof accepted, one-flipped-unit tamper rejected, and
**0/200** forgeries accepted under both random and structured
linear-only attacks (parameters above, "Main demo" table).

## Demo 2 — BGV inputs in isolation

`demo_bgv_inputs` (`rinocchio_faithful.py`) exercises the HE layer
alone (parameters above, "Demo 2" rows): the client's four input words
`u = {1, 90, 60, 210}` are encrypted with `pk` only, then decrypted and
evaluated homomorphically — no SNARK layer involved:

| Step | Operation | Demo values |
|---|---|---|
| `KeyGen` | binary `sk`, asymmetric `pk = (pk0, pk1)` | `sk` binary ✓, `pk0, pk1 ∈ Z_q³²` |
| `Enc` | encrypt input words with `pk` only | `[1, 90, 60, 210]` |
| `Dec` | decrypt roundtrip | `[1, 90, 60, 210]` ✓ |
| `Eval` (`add`) | homomorphic `2·m₀ + m₁` | `2·1 + 90 = 92 (mod 256)` ✓ |
| `Eval` (`scalar_mult`) | homomorphic `3·m₀` | `3·1 = 3` ✓ |
| Noise check | centered inner value vs. depth-1 bound | `≈ −2.5·10⁴`, bound `2²⁰` ≪ `q/2 = 2³¹` ✓ |
| Validity | `is_valid_ciphertext` on all ciphertexts | all pass ✓ |

## Demo 3 — cardiac output, Stage A: encrypted multiplication with a genuine Rinocchio proof

`demo_cardiac_output` ([rinocchio_faithful.py](rinocchio_faithful.py),
proof machinery in [nine_wire_proof.py](nine_wire_proof.py) +
[nine_wire_stage_a.py](nine_wire_stage_a.py)) is
the project's core deliverable: an **untrusted server** computes the
encrypted cardiac output **CO = SV · HR** and returns a genuine
Rinocchio proof of the ciphertext multiplication, which the client
verifies **before** decrypting. Cardiac output is the motivating
non-linear quantity: the Regev encoding layer is linear-only and can
never compute it directly — the paper's route (Sec. 7.3 + Appendix D)
is a QRP over the **ciphertext-component ring** `R_q`, whose own
multiplication gates do the arithmetic while the encoding stays
linear-only. That route is what Stage A implements.

```text
client:   keygen (sk, pk); BGV-encrypt SV, HR with pk; NineWireSetup
          produces the CRS (blind Regev columns at a secret unit point)
server:   keyless: d = C · C' = (d0, d1, d2)  (raw negacyclic tensor
          product) + 9-element Fig.-2-style proof built with Eval only
client:   NineWireSession.verify against the ORIGINAL ciphertexts and
          the returned (d0, d1, d2); only then decrypt:
              m = center_q(d0 + d1·s + d2·s²) mod t
```

The public statement binds the actual input ciphertexts and the
claimed output; an intermediate witness wire `w` (prover-only) splits
the cross term, giving four multiplication gates over `R_q`:

| Gate | Constraint |
|---|---|
| 1 | `c0 · c0' = d0` |
| 2 | `c0 · c1' = w` |
| 3 | `c1 · c0' = d1 − w` |
| 4 | `c1 · c1' = d2` |

Verification decodes the nine proof elements, checks each `alpha`-
blinded identity (`Â = α_v·A`, `B̂ = α_w·B`, `Ĉ = α_y·C`, `D̂ = α_h·D`,
`F = β·(A+B+C)`) and the scaled quotient identity in every ring
coordinate, using precomputed selector evaluations at the secret
point. The verifier multiplies the aggregated proof expressions but
NEVER recomputes the four gates. The server never holds the BGV `sk`,
the encoding `sk`, or the secret evaluation point.

| Step | Operation | Demo values |
|---|---|---|
| Setup | BGV `KeyGen`; `NineWireSetup` (CRS + `alpha`, `beta`) | `q = 72057594037928897`, `Q = 2¹⁹⁰+51`, `n = 32`, `depth = 3`, `sigma = 1` |
| `Enc` | encrypt inputs with `pk` only | `SV = 70`, `HR = 72` (`t = 2¹⁶`) |
| Server | raw tensor product `C · C'` + proof (9 elements `{A, Â, B, B̂, C, Ĉ, D, D̂, F}`) | no secret key anywhere at the server |
| Verify | Rinocchio verification against original inputs + returned product | accept ✓; tamper variants rejected (`test_ring_mult.py`, `test_nine_wire.py`, `smoke_nine_wire.py`) |
| `Dec` | client decrypts the VERIFIED product, center-after-sum | `CO = 5040` (= `70·72`) ✓, noise `≈ 5.5·10¹³` ≪ `q/2 = 3.6·10¹⁶` ✓ |

**Why `q ≈ 2⁵⁶` and `Q ≈ 2¹⁹⁰`** (the two noise windows):

* **BGV window**: the raw-tensor decryption sums three products,
  `d₀ + d₁·s + d₂·s² = m·m′ + (e₀ + e₁·s + e₂·s²)` — the identity
  carries **both** the message term `m·m′` and the input-noise terms,
  each product coefficient of which has true magnitude `~t²·2²⁰ <
  2⁴⁷` for the input noise alone; centering must land inside `q/2`,
  so `q` needs `> 2⁴⁸` with margin — a 28-bit `q` makes the BGV layer
  inexact (a 57-bit `q` gives ~200× margin).
* **Encoding window**: the setup's blinding scalar must satisfy
  `alpha·K·q²·8 < Q` with `K = 128` covering the prover's deepest
  blinded combination, because a Z_Q scalar times an operand carrying
  `q·e` noise consumes `Q`-scale window. At `q ≈ 2⁵⁶` (57-bit
  magnitude) this forces
  `Q ≈ 2¹⁹⁰` — merely increasing `Q` at a small `q` does not fix the
  QRP ring compatibility; the 57-bit prime `q ≡ 1 mod 64` (with
  `find_qb`) provides the exceptional set and invertible interpolation
  denominators.

**Proof boundary**: the proof covers the **raw tensor product** only.
A proof of the raw product does not automatically prove an
independently relinearized ciphertext. Stage B closes this gap:
[stage_b_circuit.py](stage_b_circuit.py) +
[stage_b_client.py](stage_b_client.py) implement the project's extra
QRP circuit that proves the relinearization switch itself (146 gates,
see [Benchmark](#benchmark) below); the paper's protocol stops at the
raw tensor product. Here in Demo 3 the client still decrypts the
verified three-component ciphertext directly — no relinearization
needed — so Stage B is exercised by its own test suites and the
benchmark, not by Demo 3.

## Demo 4 — the two-layer VC protocol (paper Sec. 7)

Verified computation over encrypted data for
**3·MAP = Sys + 2·Dia** (MAP = mean arterial pressure), following the
paper's client/server/designated-verifier flow:

```text
client:   pick sys, dia -> BGV-encrypt (pk only) AND Regev-encode
          -> send ciphertexts + encodings to the server
server:   BGV homomorphic eval (add, scalar_mult)  AND
          9-element SNARK proof via Eval only — knows NO secret key
verifier: Dsk checks (image, root, span, alpha); unblinds the exact sum
client:   BGV-decrypt -> multiply by 3^-1 mod 256 -> MAP
```

Architecture (Sec. 7.3's ring match, realized at the constant level):
the encoding is a **separate scheme** from the HE scheme; the encoding's
plaintext ring `Z_{q_enc}` equals the BGV ciphertext ring `Z_{q_bgv}`,
so an input word is a valid element of the ring the encoding encodes
over. Because the Regev encoding is keyed, the encoding `sk` is shared
between client (encodes inputs) and verifier (CRS + `Dsk`); the BGV `sk`
is the client's alone. Consistency between the BGV-encrypted and
Regev-encoded words is trusted, not proven (out of scope). This demo's
circuit is linear (see the honesty notes at the bottom for the
multiplication-gate route) — so the quotient `h = 0` and the root check
exercises `D = Enc(0)`.

Division by 3: 3 is a unit mod 256 (`3·171 = 513 ≡ 1`), so the client's
`×3⁻¹` step is one more linear coefficient — no multiplication machinery
needed. When `Sys + 2·Dia` is divisible by 3 this recovers the **exact
integer quotient**; otherwise the exact solution of the congruence
`3x ≡ Sys + 2·Dia (mod 256)`.

### Full parameters and pipeline (demo 4 defaults)

| Step | Paper (Ganesh et al.) | Our implementation (high level) | Example values |
|---|---|---|---|
| 0. Setup | HE scheme + encoding layer; pick the encoding ring to match the HE ciphertext space (Sec. 7.3) | Two separate schemes; encoding plaintext ring **equals** BGV ciphertext ring | BGV: `t=256`, `q=2³²`, `n=32` · Encoding: `q=2³²`, `Q=2¹²⁷−1`, `n=32`, `depth=1`, `sigma=16777216` (auto, = `Q/(4·(q−1)²·n)`), budget `sigma·(q−1)²·n < Q/4` holds by construction |
| 1. HE KeyGen | `KeyGen -> (pk, sk)` | Asymmetric BGV: `s <- {0,1}ⁿ`, `a <- U Z_q`, `e` binomial; client keeps `sk`, publishes `pk=(pk0,pk1)` | `sk ∈ {0,1}³²`; `pk0, pk1` are 32-vectors over `Z_{2³²}` |
| 2. Client inputs | Client picks plaintexts | `sys=120`, `dia=90`; client BGV-encrypts (pk only) **and** Regev-encodes (shared encoding `sk` with verifier) | `E(120)`, `E(90)` over `Z_{2³²}`; `ct_sys`, `ct_dia` over `Z_{2³²}` |
| 3. Verifier CRS | Verifier setup, secret point `s`, blinded columns | CRS = `E(rv)`, `E(rw)`, `E(ry=rv·rw)`, α-hats, span column `E(β(rv+rw+ry))`, `E(s)`, `E(s²)` | toy units `s=7`, `rv=13`, `rw=17`, `β=3` |
| 4. Server eval | Homomorphic evaluation + SNARK proof | BGV: `ct_sys + 2·ct_dia` · SNARK: 9 Fig.-2 elements via **`Eval` only** (l-linear homomorphism) — server knows **no** `sk` | `A=Enc(13·300)=3900`, `B=5100`, `C=66300`, `D=0`, `F=225900` |
| 5. Verify | `Dsk`: quadratic root detection + image verification | Verifier decodes with `sk_enc`: image ✓, root (`D=0`, linear circuit) ✓, span `F=β(A+B+C)` ✓, α-consistency ✓; unblinds `o=300` exactly | decoded `o = 300` over `Z_{2³²}` (exact, no wrap) |
| 6. Client decrypt + divide | `Dec`, then divide | BGV-decrypt -> mod-256 window -> `×3⁻¹` | `300 mod 256 = 44`; `3⁻¹ mod 256 = 171`; `MAP = 44·171 mod 256 = 100` — **exact integer quotient** (300 divisible by 3) |
| — (Demo 1) | Fig. 2 over `GR(2⁸,2)` | Unchanged 7-wire demo | `q=256`, `Q=2⁶¹−1`, `n=64`, `depth=1`; honest ✓, tamper ✗, forgeries 0/200 |

Note on the wrap: `300 -> 44` is BGV **plaintext-space** (`t=256`)
semantics only — the SNARK layer verifies the sum `300` exactly over
`Z_{2³²}`, and since `300` is divisible by 3 the mod-256 quotient still
coincides with the true integer quotient `MAP = 100`.

## Honesty notes (deviations from the paper)

* No zero-knowledge randomization: the (sk-holding) designated verifier
  learns all nine proof plaintexts.
* The verifier decodes proof elements with `sk` before the algebraic
  checks — Sec. 7.2 explicitly allows implementing root detection and
  image verification "using `Dsk`"; under this encoding `Dsk` is
  exact, and the prover side (the point of the exercise) is genuinely
  CRS + `Eval` only.
* The linear-only encoding scaling of Demos 1/4 (plaintext modulus =
  the small message modulus `q`) supports linear gates only.
  Multiplication is covered the way Sec. 7.3 + Appendix D prescribe:
  **Demo 3 / Stage A** runs the QRP over the **ciphertext-component
  ring** `R_q` (encoding plaintext modulus = `q_bgv`, `Q ≈ 2¹⁹⁰`),
  with the QRP's own multiplication gates on the ciphertext-ring
  elements. The **relinearization switch itself stays outside the
  proved circuit** (the paper likewise excludes key-switching /
  secret-key encryptions from the CRS — Appendix D/E discussion): the
  Stage-A proof covers the raw tensor product, and a proof of the raw
  product must not be claimed to prove an independently relinearized
  ciphertext. Stage B closes this gap with the project's extra
  circuit: [stage_b_circuit.py](stage_b_circuit.py) proves the
  relinearization digit decomposition and its relation to the folded
  ciphertext (implemented and benchmarked below — not an open item).
* The 7-wire demo keeps the secret CRS point `s` verifier-only (the
  paper's setup draws it secretly; a public-`s` variant would weaken
  the blinding).

## Paper sections and equations → repository functions

| Paper (Ganesh, Nitulescu, Soria-Vazquez 2021) | What it defines | Where it lives |
|---|---|---|
| Sec. 3, Def. 1–2 | QRP / polynomial commitment machinery | [encoding_ring_mult.py](encoding_ring_mult.py): `RingMultQRP` (interpolation points, target polynomial `T`, gate set) |
| Sec. 5.1, Fig. 2 | The 9-element SNARK verification equations | [rinocchio_faithful.py](rinocchio_faithful.py): prover/verifier for the 7-wire demo; [nine_wire_proof.py](nine_wire_proof.py): `NineWireProver.build_proof` / `NineWireSession.verify` for the Stage-A ciphertext-multiplication statement |
| Sec. 7.2 | Regev-style encoding, `Gen`/`Esk`/`Dsk`/`Eval`, linear-only | [encoding_regev.py](encoding_regev.py): `RegevParams`, `RegevEncoding` (`gen`, `encode`, `decode`, `eval_linear`, image/root oracles) |
| Sec. 7.2 noise budget | encoding correctness window | [encoding_regev.py](encoding_regev.py): `RegevParams` bound `depth·((q−1)+(q−1)·lin_coeffs)·n·q·sigma < Q/4` |
| Sec. 7.3 | Two-layer architecture; ring match `q_enc = q_bgv`; multiplication via the ciphertext-component ring | Demo 4 (word-level match) and Demo 3 / [encoding_ring_mult.py](encoding_ring_mult.py): `CiphertextRing` with `q` as both BGV ciphertext modulus and QRP ring modulus |
| Sec. 7.3 + App. D | QRP for ciphertext multiplication (tensor-product gates) | [encoding_ring_mult.py](encoding_ring_mult.py): `RingMultQRP` (gate points, target polynomial); [nine_wire_proof.py](nine_wire_proof.py) + [nine_wire_stage_a.py](nine_wire_stage_a.py): setup CRS (`alpha`/`beta`), gate construction, per-coordinate identity + scaled quotient checks |
| Sec. 7.1–7.3 | Two-layer construction: HE layer + encoding layer; designated-verifier decode; multiplication via the ciphertext-component ring | Demo 4; [encoding_regev.py](encoding_regev.py) + [encoding_bgv.py](encoding_bgv.py): `eval_linear` + `BGVEncryption.multiply` under the ring match `q_bgv = q` |
| App. D/E | Relinearization / key switching excluded from the CRS | not covered by the paper's proof (Stage A boundary); the project's extra Stage B circuit (below) closes this: [stage_b_circuit.py](stage_b_circuit.py) proves `BGVEncryption.multiply` + `evk` relinearization |
| Negacyclic ring `Z_q[X]/(Xⁿ+1)`, `q ≡ 1 mod 2n`, exceptional sets | ring prerequisites for the QRP | [encoding_ring_mult.py](encoding_ring_mult.py): `CiphertextRing`, `find_qb`, `is_prime` |

## Design note (Stage A and Stage B)

**Public-only proving.** All three SNARK provers (`Prover` in
rinocchio_faithful.py, `NineWireProver`, `StageBServer`) hold only the
public CRS, public evaluation keys and ciphertexts. Neither the BGV
secret key nor the encoding secret key `E_sk` ever reaches a prover;
decoding is a designated-verifier oracle (`D_sk`, verifier-side only —
`E_sk` encodes, `D_sk` decodes).

**The three moduli.** (1) plaintext modulus `t` (Demo 3: `t = 2¹⁶`);
(2) BGV ciphertext modulus `q` (Demo 3: the 57-bit prime
`72057594037928897`, slightly above `2⁵⁶`, `≡ 1 mod 64`;
double use as the QRP ring modulus, Sec. 7.3); (3) encoding modulus
`Q` (Demo 3: `Q = 2¹⁹⁰ + 51`), chosen against the Def. 6 / Sec. 7.2
noise budget `depth·((q−1) + (q−1)·lin_coeffs)·n·q·σ < Q/4`.

**Nine encoded elements (Stage A).** The verified relation covers the
raw tensor product `(d₀, d₁, d₂)` of two encryptions. Nine *proof*
elements `{A, Â, B, B̂, C, Ĉ, D, D̂, F}` are transmitted — matching
Fig. 2's verification equations. This count is fixed by the proof
layout and is **independent of the circuit's wire count**: a Stage A
circuit happens to encode its nine wires (`WIRE_ONE`, the two
ciphertext-component pairs `(c₀,c₁)`, `(c₀′,c₁′)`, the three product
shares `d₀,d₁,d₂`, and the intermediate cross-term wire `w` —
see `WIRE_*` constants in [nine_wire_stage_a.py](nine_wire_stage_a.py)),
but Stage B's 181-wire circuit carries the same nine proof elements.
In the proof algebra, `w` is an intermediate cross-term *witness* and
`H` is the *quotient polynomial* (`H = P/T`; in the paper's notation
`h(x)`, with `D = E(h(s))`) — neither is one of the nine elements.

**Stage A triple vs Stage B pair.** Stage A's honest output is the
triple `(d₀, d₁, d₂)` with the identity `d₀ + d₁·s + d₂·s² =
m·m′ (mod q)`; the client decrypts by summing the shares mod `q`
first, centering once, then reducing mod `t`. Stage B instead proves
the *relinearized* ciphertext: a **pair** `(e₀, e₁)` plus **eight
public digit vectors** (the 8-slot evaluation-key output decomposition;
2,048 B raw fixed-width estimate, 1,124–1,148 B measured as serialized
JSON in the benchmark — the benchmark reports the JSON text, not raw
buffers). The Stage B
circuit's public
inputs include all eight digit vectors, so the statement covers exactly
what the client receives.

**Two derived digit views, one data.** For each of the eight
transmitted digit vectors `z_k`, the circuit checks both a
coefficient view `D_k = from_coefficients(z_k)` and a CRT view
`P_k = lift_crt(z_k)`. Both are derived from the *same* `z_k` by one
canonical builder (`digit_bridge_circuit.digit_views`), so
`CRT(P_k)[j] = z_k[j]` holds by construction — the verifier never
accepts two independent views and performs no digit division (this is
the cross-check exercised in `test_stage_b.py`). Disclosure/communication
cost: the eight digit vectors are **public inputs** (2,048 B raw
fixed-width estimate; measured serialized-JSON contribution of
1,124–1,148 B in the benchmark total). They expose
information equivalent to the raw `d₂` component — the setting is
non-ZK, and `d₂` is a deterministic function of the public inputs.
This bridge is a toy-specific design choice, not a paper mechanism.

**Paper protocol vs project's extra circuit.** The paper (Ganesh,
Nitulescu, Soria-Vazquez, `ganesh2021.pdf` — Sec. 5.1 and 7.2–7.3;
the revised ePrint 2021/322 section numbering is *not* verified
against the supplied PDF) proves the encoding layer over
the raw tensor product only. The Stage B circuit
([stage_b_circuit.py](stage_b_circuit.py), 146 gates, 181 wires) is a
**project addition** that additionally proves the BGV relinearization
switch; it is educational code, not a paper construction.

## Benchmark

Reproduce with:

```bash
.venv/bin/python benchmark_stages.py --reps 5 --diagnostics
```

**Environment / methodology for the tables below** (all figures are
one fresh run of that command on the machine below; medians of 5 runs,
one warm-up per path, n = 5 samples per measurement unless labeled
otherwise):

* Python 3.13.5 (`.venv`), Linux 6.12 x86_64, Intel Core i7-4770 @ 3.40
  GHz, no Sage installed.
* Parameters: `t = 2¹⁶`, `q = 72057594037928897` (57-bit prime slightly
  above `2⁵⁶`, ≡ 1 mod 64), `n = 32`, `m = 57`, `Q = 2¹⁹⁰ + 51`,
  depth 3, σ = 1, inputs 70·72 = 5040.
* Randomness: the QRP ring/CRS randomness is **seeded** (`--seed`,
  default 20261231) so CRS-dependent sizes are reproducible; every BGV
  key (sk/pk/evk) and every input encryption uses fresh **OS-backed**
  `secrets` draws and is *not* reproducible.
* Comparability: all three paths encrypt the **same shared message
  vectors** (fresh ciphertext draws each), so the measured operation is
  identical on every path. Within one repetition the direct and Stage B
  paths additionally **share one drawn ciphertext pair**, because the
  ciphertext-identity check between them is exact only for the same
  ciphertext objects under the same evaluation key; Stage A draws its
  own fresh pair of the same messages.
* **Excluded from every figure**: interpreter startup, package imports,
  offline setup, input encryption, request transport and network
  latency, correctness checks, size accounting, noise measurement,
  reporting and diagnostics. (Transport is *simulated in-process* by
  serializing and consuming the response — no socket is opened.)
* The **outer online window** per path opens immediately before that
  path's per-query server work and closes immediately after its output
  decryption (verify-before-decrypt order preserved). The window is
  closed by the timed unit itself; no caller-side stop can leak
  post-processing into it. Validation, size accounting, noise and
  diagnostics all run strictly outside the window.
* **Framing is symmetric**: on every path the window includes JSON
  serialization *and* consumption (`json.loads`) of the response, and
  proof conversion where a proof exists. Client acceptance is split
  into *parse* (the existing nine-element proof parser for Stage A;
  the real Stage B envelope parser with the client's own locally
  trusted compiled-circuit identity, then the client statement built
  from retained inputs and the **parsed** outputs) and *verify*
  (session opening / proof verification) — disjoint windows, so the
  combined client figure never double-counts. Stage B runs exactly one
  traced evaluation per repetition, reused for the diagnostics.
* Correctness (explicit checks, never `assert`): **every run —
  warm-up and every measured repetition** — validates **all n = 32
  coefficients** of the decrypted result against the fixed expected
  product `(5040, 0, …, 0)` *and* the independent decryption oracle,
  and direct BGV vs Stage B produce **identical ciphertext pairs** on
  the same input pair and evaluation key (all 5 reps: identical ✓).

Offline setup (once, reusable across all repetitions — **excluded**
from online figures; each item a single measurement):

| Item | Stage A | Stage B |
|---|---|---|
| circuit compile | 0.0008 s | 0.0092 s |
| CRS generation | 0.1316 s | 45.02 s |
| package serialization | 0.0489 s | 31.98 s |
| proving package (serialized JSON) | 1,447,552 B | 95,909,084 B |
| verification package (serialized JSON) | 6,101 B | 132,909 B |

Shared online keys (single samples, sizes labeled with their actual
representation): BGV evaluation key **4,096 B raw payload** (512
coefficients across 8 slots, fixed-width; not JSON); BGV public key
**512 B raw payload** (64 coefficients). The eight Stage B digit
vectors would occupy **2,048 B raw** fixed-width — a **RAW ESTIMATE**
(`8·n·8`), not a measured transfer size.

Online, per query (medians, n = 5; the phase windows are disjoint and
their sum is the outer online window; Stage A splits witness +
statement preparation into its own window):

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
(`response(with_trace=True)`); the diagnostics consume the same trace
and add no timed work.

Serialized sizes (medians, n = 5; **measured JSON text, not raw
buffers**; ranges in parentheses):

| Item | Direct BGV | Stage A | Stage B |
|---|---|---|---|
| proof bytes | — | 564,746 (564,686–564,876) | 564,756 (564,693–564,781) |
| ciphertext output bytes | 1,211 (1,208–1,214) | 1,813 (1,806–1,816) | 1,211 (1,208–1,214) |
| auxiliary digit-vector bytes | — | — | 1,140 (1,124–1,148)² |
| total server response | 1,218 (1,215–1,221) | 566,580 (566,510–566,707) | 567,152 (567,111–567,191) |
| diagnostic response total (with `wire_statement`) | — | — | 587,399 B (single sample)³ |
| diagnostic increment over that normal response | — | — | 20,299 B (single sample) |

² raw fixed-width the eight digit vectors would occupy is 8·32·8 =
2,048 B (a **raw estimate**); the 1,124–1,148 B figure is the
**measured** serialized-JSON contribution, which is smaller because
JSON text compresses zeros and short decimal strings.

³ The diagnostic total and its increment are both measured from the
**same** diagnostic response object; the `wire_statement` field is
diagnostic traffic and is never counted as normal traffic.

Circuit metrics: Stage A — 4 gates, 9 wires (8 public, 1 intermediate),
T-degree 4, H-degree bound 2, observed 2. Stage B — 146 gates, 181 wires
(47 public, 134 intermediate), T-degree 146, H-degree bound 144,
observed 144. Observed degrees measured as the top nonzero quotient
coefficient index (`--diagnostics`, untimed).

Noise measured (medians over the 5 reps): max |centered coefficient| of
the decrypted ciphertext is the **centered inner product `t·E + m`** —
message *plus* noise, centered once mod `q` (not a pure-error
quantity): direct BGV 7.1·10¹³ (3.8·10¹³–9.0·10¹³), Stage B 7.1·10¹³
(3.8·10¹³–9.0·10¹³) — both far below `q/2 ≈ 3.6·10¹⁶`.

**Interpretation.**

* **Proof size vs circuit size.** Both SNARK paths transmit the same
  ~564.8 KB nine-element proof regardless of circuit: Stage B's
  146-gate circuit produces a proof the same size as Stage A's
  4-gate circuit. A fixed proof-element count does **not** establish
  constant *total* verification work: the verifier still evaluates the
  statement over every wire (Stage A: 288/32/768 decode/identity/
  public-eval session calls; Stage B: 288/32/4,512) and the
  verification key scales with the circuit (6.1 KB vs 132.9 KB).
* **Offline setup and reusable material.** CRS generation +
  serialization dominate: ~0.18 s for Stage A vs ~77.0 s for Stage B
  (~96 MB proving package). Once generated, the packages are reusable
  across arbitrarily many queries.
* **Online proving costs.** Stage A's online proving is ~8 ms
  (proof generation) plus ~1.3 ms tensor evaluation. Stage B's traced
  relinearization evaluation is ~1.24 s — the dominant online cost.
* **Public statement construction vs proof verification.** For Stage
  B the client's statement construction + session opening/verification
  (~0.18 s combined) dwarfs the actual proof verification for Stage A
  (~0.012 s combined) — and for Stage B most of that combined figure
  (~0.17 s) is the verification itself; for Stage A parsing dominates.
  Verification cost tracks the statement/wire structure, not the proof
  length.
* **Direct BGV vs verified computation.** Verified computation costs
  roughly 4.3× (Stage A) to ~262× (Stage B) the outer online window of
  the same multiplication done directly, and ~465× (Stage A) to
  ~466× (Stage B) the response bytes.
* **Auxiliary-data communication overhead.** The relinearization
  proof's extra public digit vectors add ~1.1 KB of JSON — under 0.2%
  of the response, which is already proof-dominated.

Correctness (untimed, outside every online window): every run — one
warm-up plus all 5 repetitions of all three paths — validates **all 32
plaintext coefficients** against the fixed expected product
`(5040, 0, …, 0)` *and* the independent decryption oracle; direct BGV
and Stage B ciphertext pairs are identical per rep (same input pair,
same evaluation key); Stage B responses are accepted through the real
client envelope parser with the locally trusted compiled-circuit
identity. The benchmark's orchestration itself (timer closure,
all-n validation, shared inputs, pair identity, diagnostic byte
difference) is covered by cheap regression tests in
[test_stage_b_integration.py](test_stage_b_integration.py) using fake
clocks and stub servers — no elapsed-time thresholds.

Test status: see the session status file for the latest regression
counts. Demos 2–4 run on this Sage-less machine; Demo 1 requires Sage
and is reported as UNEXECUTED by `--no-fig2` (exit 0). Deviations from
the paper are listed in the honesty notes above.