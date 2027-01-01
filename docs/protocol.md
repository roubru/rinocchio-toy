# Protocol Guide

[← Root README](../README.md) · [← Docs index](README.md)

This guide describes what the code actually implements, in the order a
first-time reader needs it: the two schemes and who holds which keys,
the three moduli, the Stage-A proof layout, the Stage-B extension, and
the verification-before-decryption rule.

## The two schemes

### Regev-style encoding (linear-only)

Parameters `Γ = (q, Q, n)`, per
[../encoding_regev.py](../rinocchio/encoding_regev.py):

| Function | Definition |
|---|---|
| `Gen` | `s ←$ Z_Q^n` — the secret key, verifier only (both paper editions' §7.2; the original `Z_q^n` variant was closed in verification format v3) |
| `E_sk(m)` | `a ←$ Z_Q^n`, `e ←$ chi`; `C = (a, <a,s> + q·e + m)` over `Z_Q` |
| `D_sk(C)` | `m = (c1 − <a,s>) mod q` — exact, no rounding |
| `Eval` | `Σ_i c_i·C_i = Enc(Σ_i c_i·m_i)` for plain `c_i ∈ Z_Q` — the l-linear homomorphism; **no multiplication of two encodings exists** |

The `q`-scaling of the noise keeps the plaintext in a unit-width window,
so decoding is exact as long as accumulated noise stays below `Q/2`.
`RegevParams` asserts the budget
`depth·((q−1) + (q−1)·lin_coeffs)·n·q·σ < Q/4`
(`σ` defaults to `Q/(4·bound·q)`, a factor-4 margin; explicit-σ paths
must satisfy the same bound).

The three Def. 6 roles: the **l-linear homomorphism** is used by the
*prover* to build every proof element from CRS columns alone; **quadratic
root detection** and **image verification** are *verifier-only* `D_sk`
checks.

### BGV-style FHE

Per [../encoding_bgv.py](../rinocchio/encoding_bgv.py): `sk = s ←$ {-1,0,1}^n`
(ternary, the usual HE choice), `pk = (a·s + t·e, −a)`,
messages are arbitrary plaintext ring elements of `R_t` (an integer is
the constant polynomial). `Eval` offers `add`, `scalar_mult` and a
relinearized `multiply` against the public switch key `evk` (8 digit
slots, base 256, `relin_key(base_bits=8)`). Every fresh secret uses a
fresh OS-backed `secrets.SystemRandom` draw; noise is a centered
binomial with hard bound `|e| ≤ 64`.

## Roles and key ownership

| Role | Holds | Never holds |
|---|---|---|
| Client | BGV `sk`; BGV `pk`, `evk` (public); the encoding `sk` in the Demo 4 two-layer flow (it encodes its own inputs) | — |
| Server | public ciphertexts, `pk`, `evk`, CRS, public proving package | BGV `sk`, encoding `sk`, secret evaluation point `tau` |
| Verifier | encoding `sk`, secret point `tau`, blinding units, private verification package | — |

All three SNARK provers (`Prover` in
[../rinocchio_faithful.py](../demos/rinocchio_faithful.py), `NineWireProver`,
`StageBServer`) are **key-less**: public CRS and public keys only. In
Demo 4 the encoding `sk` is shared between client and verifier (the
client encodes its own inputs); consistency between the BGV-encrypted
and Regev-encoded words is trusted, not proven.

## The three moduli (Stage A / Demo 3 parameters)

| Symbol | Value | Meaning |
|---|---|---|
| `t` | `2¹⁶` | BGV plaintext modulus — `SV`, `HR`, `CO` all fit |
| `q` | `72057594037928897` | BGV ciphertext modulus; a 57-bit prime slightly above `2⁵⁶`, `≡ 1 mod 64`; doubles as the QRP ring modulus (Sec. 7.3 ring match) |
| `Q` | `2¹⁹⁰ + 51` | Regev encoding ciphertext modulus — the window for the blinding combinations |

Demo 4 instead uses `t = 256`, `q = q_enc = 72057594037928897`
(the same split prime as Stage A), `Q = 2¹⁹⁰ + 51`,
`n = 32`, `depth = 1` (its circuit is linear).

## Stage A: the nine-element proof over the ciphertext ring

### Proof fields vs circuit wires

The verified relation covers the **raw tensor product** of two BGV
ciphertexts. The Stage-A circuit has 9 wires — the fixed `ONE` wire,
the two ciphertext-component pairs `(c₀,c₁)`, `(c₀′,c₁′)`, the three
product shares `d₀,d₁,d₂`, and the intermediate cross-term wire `w`
(`WIRE_*` constants in
[../nine_wire_stage_a.py](../rinocchio/nine_wire_stage_a.py)) — with 4
multiplication gates:

| Gate | Constraint |
|---|---|
| 1 | `c0 · c0' = d0` |
| 2 | `c0 · c1' = w` |
| 3 | `c1 · c0' = d1 − w` |
| 4 | `c1 · c1' = d2` |

Exactly **nine proof elements** `{A, Â, B, B̂, C, Ĉ, D, D̂, F}`
(`PROOF_FIELDS` in
[../rinocchio/nine_wire_proof.py](../rinocchio/nine_wire_proof.py)) are transmitted — this
count is fixed by the proof layout and **independent of the circuit's
wire count**: Stage A's 9-wire circuit and Stage B's 181-wire circuit
both carry nine. `w` is a prover-only *witness* (it splits the cross
term `d₁`); `H = P/T` is the *quotient polynomial* (`D = E(H(tau))`);
neither is one of the nine elements.

Verification decodes the nine elements with `D_sk` and checks, per ring
coordinate, the α-blinded identities (`Â = α_v·A`, `B̂ = α_w·B`,
`Ĉ = α_y·C`, `D̂ = α_h·D`, `F = β·(A+B+C)`) and the scaled-quotient
identity `(r_v·V_io + a)(r_w·W_io + b) − (r_y·Y_io + c) = r_y·d·T(tau)`.
The verifier multiplies the aggregated proof expressions but **never
recomputes the gates** (`NineWireSession.calls["gate"]` stays 0 — the
tests instrument this).

The prover also has an optional **zero-knowledge mode**
(`build_proof(..., zero_knowledge=True)`, paper Sec. 5.1): per-proof
uniform deltas blind `A`, `B`, `C` and `F` through the `Tblind[side]`
CRS columns and shift the plaintext quotient `H` to
`H + δv·W + δw·V + δv·δw·T − δy`. The verifier equations are
unchanged. This mode establishes NO zero-knowledge guarantee: a proof
slot's a-vector is an exact linear combination of the public CRS
columns' a-vectors (the linear-only `Eval` adds no fresh randomness),
so an observer can solve for the blinding deltas and the wire
coefficients from the proof and public package alone
(zero_knowledge.md; the regression test
`tests/test_malicious_prover.py::test_zk_a_part_solve_expected_to_succeed`
demonstrates the leak).

### What the raw triple actually decrypts to

The decrypted input ciphertexts each carry message plus noise:
`c ≈ m + tE` and `c' ≈ m' + tE'` over `Z_q`. The raw tensor inner
product is therefore

```text
d0 + d1·s + d2·s² = (m + tE)·(m' + tE')  (mod q)
                 = m·m' + t·(m·E' + m'·E + t·E·E')  (mod q)
```

— **not** bare `m·m' mod q`. The client recovers the message product by
summing the three shares modulo `q` **first**, centering the **whole sum
once** into `q/2`, then reducing mod `t`; this is exact under the
correctness bound: with input noise magnitudes bounded so the true
centered value of `(m + tE)(m' + tE')` stays inside `q/2` (measured
examples: max |centered coefficient| ≈ 3·10¹³ for Demo 3, ≈ 7·10¹³ in
the benchmark, vs `q/2 ≈ 3.6·10¹⁶`; the benchmark's noise figure is the
centered inner product `t·E + m` — message plus noise, not a pure-error
quantity). Centering each product separately instead would add three
independent `~q/2` wraps. The noise-bound estimates in the source
docstrings are worst-case budgets, not measurements — the measured
figures above come from actual runs.

### The K bound and a documented parameter mismatch

`NineWireSetup` sizes the blinding factors as
`alpha·beta < Q / (2·K·q²·(q·E + q))` with

```text
K = len(circuit.mid_wires) + 1 + circuit.power_degree() + 5
```

where `power_degree() = max(g − 2, 2g − 1)` (`g` = number of gates) —
for every toy gate count in use the `2g − 1` branch is the maximum
(computed from the circuit, never hardcoded — there is **no** fixed
`K = 128`), and the `+5` slack covers the three zero-knowledge blinder
columns (one `Tblind[side]` per side, coefficient `δ_side < q`) plus the
previous `+2` headroom. Verified values on the current checkout:
**K = 14** for the 4-gate Stage-A circuit and **K = 431** for the
146-gate Stage-B circuit (134 intermediate wires, `power_degree` 291).
This is an implemented parameter check (the constructor asserts
`alpha_max ≥ 1`), **not a proof of a worst-case bound** on every prover
combination.

Noise-budget note (updated with the sampler fixes): the Regev sampler
is a two-binomial stand-in whose HARD support is
`noise_support(σ) = 16·σ` for integer σ (its std is `√2·σ`, so std-
based budgets would be wrong; the support is what every budget uses).
`RegevParams` now asserts the support-based window
`16·σ·bound·q < Q/4` and picks the default `σ = Q/(128·bound·q)`, a
factor-8 margin. The verifier additionally rejects any decoded proof
slot whose centered inner value leaves the `Q/2` centering window
(a tighter per-slot noise bound is documented as not implementable in
`NineWireSession.verify`).

## Stage B: the relinearized pair (project extension)

Stage A's proof covers the raw triple only; it does **not** prove an
independently relinearized ciphertext. Stage B
([../stage_b_circuit.py](../rinocchio/stage_b_circuit.py),
[../stage_b_client.py](../rinocchio/stage_b_client.py)) closes this with the
project's own 146-gate circuit (181 wires: 47 public, 134
intermediate) that proves the BGV relinearization switch itself: the
raw tensor block, the base-256 byte-range bit conditions, native digit
reconstruction, a canonical comparator, and the digit×key switch against
the client's expected `evk`.

**Public inputs** include the **eight digit vectors** `z_k` — the
8-slot evaluation-key output decomposition. The client receives the
pair `(u₀, u₁)`, the eight `z_k`, and one nine-element proof; the
statement covers exactly that. (Raw fixed-width footprint `8·n·8 =
2,048 B`; the measured serialized-JSON contribution is 1,124–1,148 B —
see [../benchmarks/README.md](../benchmarks/README.md).)

**Two derived views, one data.** For each transmitted `z_k` the circuit
checks both a coefficient view `D_k = from_coefficients(z_k)` and a CRT
view `P_k = lift_crt(z_k)`. Both are derived from the *same* `z_k` by
one canonical builder (`digit_bridge_circuit.digit_views`), so
`CRT(P_k)[j] = z_k[j]` holds by construction — the verifier never
accepts two independent views and performs no digit division. The
digit vectors are public, exposing information equivalent to the raw
`d₂` component; this is consistent with the non-ZK setting (`d₂` is a
deterministic function of public inputs). This bridge is a toy-specific
design choice, not a paper mechanism.

## Verification before output decryption

Every acceptance path verifies the proof **before** decrypting the
server's output, with explicit branching (no bare `assert` on the
acceptance path, so behavior is unchanged under `python3 -O`):

- Demo 3: `open_stage_a_session(...).verify(proof)` then decrypt
  ([../rinocchio_faithful.py](../demos/rinocchio_faithful.py)).
- Stage B: `accept_stage_b` — strict schema, circuit identity against
  the client's own locally trusted compiled circuit, one proof
  verification, then exactly one BGV decryption of the returned pair;
  a rejected proof causes zero decryptions
  ([../stage_b_client.py](../rinocchio/stage_b_client.py)).

Flow for the Stage-A path:

```mermaid
sequenceDiagram
    participant C as Client (sk, pk)
    participant S as Server (keyless)
    participant V as Verifier (D_sk, tau)
    C->>S: ciphertexts (c0,c1),(c0',c1')
    S->>C: (d0,d1,d2) + 9-element proof
    C->>V: open session on retained inputs + returned triple
    V-->>C: verify identities (no gate replay)
    C->>C: decrypt verified triple -> CO = 5040
```

## Parameter tables

Stage A / Demo 3 (cardiac output, also the benchmark parameters):

| Parameter | Value | Meaning |
|---|---|---|
| BGV/QRP `t` | `2¹⁶` | plaintext window |
| BGV/QRP `q` | `72057594037928897` | 57-bit prime, `≡ 1 mod 64`; BGV ciphertext = QRP ring modulus |
| Ring `n` | `32` | negacyclic length |
| Encoding `Q` | `2¹⁹⁰ + 51` | Regev ciphertext modulus |
| Encoding `depth` / `σ` | `3` / `1` | explicit small noise; budget asserted by `RegevParams` |
| Blinding | `alpha·beta < Q/(2·K·q²·(q·E + q))` | `K` from the circuit (14 here), see above |

Demo 4 (two-layer VC, linear circuit): `t = 256`, `q = q_enc =
72057594037928897`, `n = 32`, `Q = 2¹⁹⁰ + 51`, `depth = 1`, `σ = 1`
(auto, `Q/(128·bound·q)`); inputs `sys=120`, `dia=90` (`3·MAP = 300`,
divisible by 3); the CRS blinding factors are sampled fresh uniform
units (the old toy constants `s=7`, `rv=13`, `rw=17`, `β=3` are gone);
the CRS carries 17 blinded columns on the current checkout.  With every
wire public the proof has no witness content and the verifier does more
work than recomputing `c_sys + 2·c_dia` itself — this demo is not a
succinctness demo.

Demo 1 (Fig. 2 over `GR(2⁸,2)`): `q = 256`, `Q = 2⁶¹ − 1`, `n = 64`,
`depth = 1`; requires Sage.

Demo 2 (BGV in isolation): `t = 256`, `q = 2³²`, `n = 32`.