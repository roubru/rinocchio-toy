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
| [rinocchio_faithful.py](rinocchio_faithful.py) | Main demo: the Fig. 2 SNARK (7-wire GR(2⁸,2) circuit, honest proof / tamper rejection / open-set forgery), the standalone BGV demo, and the two-layer VC protocol (MAP over encrypted inputs) |
| [encoding_regev.py](encoding_regev.py) | The Regev-style encoding of Sec. 7.2: keyed LWE encoding with exact `q`-scaled decoding, `l`-linear `Eval`, `Dsk` oracles (decode, image check). Deliberately **no** homomorphic multiplication (linear-only) |
| [encoding_bgv.py](encoding_bgv.py) | Asymmetric two-component BGV-style FHE (Bitdefender-2023 notation): `KeyGen`/`Enc`/`Dec`/`Eval` with `add` + `scalar_mult`; true uniform randomness via the OS CSPRNG for all fresh secrets, small centered-binomial noise |
| [test_bgv.py](test_bgv.py) | pytest suite for the BGV scheme (roundtrip over all 256 plaintexts, key separation, homomorphic ops incl. wrap, noise budget, ciphertext validity) |
| `archive/` | Earlier exploratory implementations kept for history (superseded by the files above) |

## Running

```bash
# demos (needs Sage — the circuit ring GR(2^8,2) uses Sage polynomial rings)
python3 rinocchio_faithful.py

# BGV unit tests
python3 -m pytest test_bgv.py -v
```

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
| `Enc(m)` | `u ←$ {0,1}^n`, `e0, e1 ←$ chi`; `c0 = pk0·u + t·e0 + m`, `c1 = pk1·u + t·e1` | prover-blind: a key-less server learns nothing about `m` |
| `Dec(c)` | `m' = (c0 + c1·s) mod t` | requires the secret key; plaintext window `t` |
| `Eval` | `add`: componentwise; `scalar_mult`: scale both components | noise grows linearly; multiplication intentionally absent (needs relinearization + modulus switching, unused by the linear demo circuits) |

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

**Demo 3 — two-layer VC protocol:**

| Parameter | Value | Meaning |
|---|---|---|
| BGV `t` | `256` | BGV plaintext modulus (the mod-256 MAP window) |
| BGV `q` | `2³²` | BGV ciphertext modulus |
| BGV `n` | `32` | BGV vector length |
| encoding `q_enc` | `2³²` | encoding plaintext modulus = BGV ciphertext ring (Sec. 7.3 ring match) |
| encoding `Q` | `2¹²⁷ − 1` | encoding ciphertext modulus (Mersenne prime, `gcd(q_enc, Q)=1`) |
| encoding `n` | `32` | LWE dimension |
| encoding `depth` | `1` | one `Eval` level per proof element |
| encoding `sigma` | `auto` | `Q / (4·(q_enc−1)·n)` = `309485009893402662779486208`; noise scale leaving a factor-4 margin, budget `sigma·(q_enc−1)·n < Q/4` holds by construction |
| inputs | `sys=120`, `dia=90` | blood-pressure words; `3·MAP = 300` (divisible by 3) |
| toy CRS units | `s=7`, `rv=13`, `rw=17`, `β=3` | secret point, blinding units, span factor (demo values) |

## Demo 1 — the Fig. 2 SNARK (main demo)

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

## Demo 3 — the two-layer VC protocol (paper Sec. 7)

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
Regev-encoded words is trusted, not proven (out of scope). Multiplication
gates are out of scope (linear-only conjecture; the Torus instantiation
would be the faithful route) — the demo circuit is linear, so the
quotient `h = 0` and the root check exercises `D = Enc(0)`.

Division by 3: 3 is a unit mod 256 (`3·171 = 513 ≡ 1`), so the client's
`×3⁻¹` step is one more linear coefficient — no multiplication machinery
needed. When `Sys + 2·Dia` is divisible by 3 this recovers the **exact
integer quotient**; otherwise the exact solution of the congruence
`3x ≡ Sys + 2·Dia (mod 256)`.

### Full parameters and pipeline (demo 3 defaults)

| Step | Paper (Ganesh et al.) | Our implementation (high level) | Example values |
|---|---|---|---|
| 0. Setup | HE scheme + encoding layer; pick the encoding ring to match the HE ciphertext space (Sec. 7.3) | Two separate schemes; encoding plaintext ring **equals** BGV ciphertext ring | BGV: `t=256`, `q=2³²`, `n=32` · Encoding: `q=2³²`, `Q=2¹²⁷−1`, `n=32`, `depth=1`, `sigma=309485009893402662779486208` (auto, = `Q/(4·(q−1)·n)`), budget `sigma·(q−1)·n < Q/4` holds by construction |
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
* Linear circuits only (no multiplication gates): `Enc·Enc` is ruled out
  by the linear-only property; Sec. 7's Torus encoding would be the
  faithful route to multiplication.
* The 7-wire demo keeps the secret CRS point `s` verifier-only (the
  paper's setup draws it secretly; a public-`s` variant would weaken
  the blinding).