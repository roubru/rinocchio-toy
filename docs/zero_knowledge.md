# Optional algebraic proof blinding of the nine-element Rinocchio proof

This document describes the optional **algebraic proof blinding** mode
of the nine-element SNARK in
[../rinocchio/nine_wire_proof.py](../rinocchio/nine_wire_proof.py)
(`build_proof(..., zero_knowledge=True)`; the `zero_knowledge` keyword
and the `--zk` flag are kept as an alias of the blinding name), how it
maps to Sec. 5.1 of the paper (ePrint 2021/322, Fig. 2), and what its
security level actually is on this toy parameter set.

**This implementation establishes no zero-knowledge or soundness
guarantee.** The blinding adds algebraic randomization to the proof
elements; uniform decoded side values under ideal draws and unit
multipliers do not establish simulation of the complete encoded
transcript, and designated verification alone does not determine the
type of zero knowledge. The revised paper's Theorem 4 gives a
statistical simulation argument under its construction; that argument
is not reproduced or verified here.

Scope reminder: toy parameters (`n = 4` CRT coordinates, small `q`,
small noise). Nothing here is a security proof or a performance
claim.

## The construction (paper Sec. 5.1, "Zero-knowledge")

The paper: "the prover chooses random
δv, δw, δy ← R, and adds δv·t(s) inside the encoding to v_mid(s);
δw·t(s) to w_mid(s); and δy·t(s) to y_mid(s). It is easy to see that
the modified value of p(x) remains divisible by t(x)."

Written out with this repo's **full** side polynomials over every wire
(public + intermediate),

```text
V(X) = sum_k a_k v_k(X),   W(X) = sum_k a_k w_k(X),   Y(X) = sum_k a_k y_k(X),
```

the blinded assignment `(V + δv·T)(W + δw·T) − (Y + δy·T)` expands to

```text
p'(X) = p(X) + T(X) · H''(X)
H''(X) = δv·W(X) + δw·V(X) + δv·δw·T(X) − δy
```

so the modified quotient is the plaintext polynomial

```text
H'(X) = H(X) + δv·W(X) + δw·V(X) + δv·δw·T(X) − δy.
```

Notes on the algebra:

- The cross term `δv·δw·T(X)` is **asymmetric**: it appears once, not
  squared, because the paper's Fig. 2 identity scales `V` by `r_v` and
  `W` by `r_w` with `r_y = r_v·r_w`. That makes the `r`-scaling cancel
  per CRT coordinate, so the whole identity holds coordinate-wise with
  scalar deltas:
  `(r_v V + δv r_v T)(r_w W + δw r_w T) − r_y (Y + δy T)
   = r_y T · [δv W + δw V + δv δw T − δy] + r_y T · H`.
- `− δy` is a constant shift, so it lands on the degree-0 coefficient
  of the blinded quotient row only.
- `H'` needs only the wire values, the public selector polynomials and
  the coefficients of `T`, so the prover computes it **in full
  plaintext** — no extra CRS column beyond the ordinary `Power[i]`
  columns is required for `D`.

## How the blinding enters the nine elements

| Element | Honest plaintext | Blinded plaintext | Carrier |
|---|---|---|---|
| `A` | `r_v · V_mid(tau)` | `+ δv · r_v · T(tau)` | CRS column `Tblind[L]` |
| `B` | `r_w · W_mid(tau)` | `+ δw · r_w · T(tau)` | CRS column `Tblind[R]` |
| `C` | `r_y · Y_mid(tau)` | `+ δy · r_y · T(tau)` | CRS column `Tblind[O]` |
| `Â,B̂,Ĉ` | `α_side · (A,B,C)` | scaled by `δ_side` | CRS column `TblindHat[side]` |
| `D` | `H(tau)` | `H'(tau)` (plaintext) | `Power[i]` columns |
| `D̂` | `α_h · H(tau)` | `α_h · H'(tau)` | `PowerHat[i]` columns |
| `F` | `β·(A+B+C)` | `+ β·Σ_side δ_side·r_side·T(tau)` | `TblindSpan[side]`, coeff `δ_side` |

CRS extension (setup,
`NineWireSetup._build_columns`): one column family per side,

```text
Tblind[side]     = E(r_side · T(tau))
TblindHat[side]  = E(alpha_side · r_side · T(tau))
TblindSpan[side] = E(r_side · beta · T(tau))
```

These are the paper's own `E(r_side·t(s))`,
`E(alpha_side·r_side·t(s))` and `E(r_side·β·t(s))` families.
`T(tau)`, `r_side` and `β` are **never** seen by the prover in the
clear; the prover only ever scales these encodings by its plaintext
deltas through the linear evaluator.  `β` is a secret uniform unit of
`R` (paper Thm. 6) that never appears in the proving package
(format version 3 of
[../rinocchio/nine_wire_keys.py](../rinocchio/nine_wire_keys.py)
dropped the old public `beta` field), so `F`'s blinding must ride in
its own `TblindSpan[side]` family scaled by the SAME plaintext
deltas as the side's own columns.

The deltas themselves are drawn fresh and uniformly from the whole
ring `R` per proof (`_draw_zk_deltas`), never reused.

## Documented deviations from the paper

1. **`H''` is computed in plaintext, not via `Tblind` columns.** The
   paper adds `δ_side·t(s)` "inside the encoding" of each side and
   lets the prover "compute the new values in π using the terms in the
   crs". Since the prover already knows every wire value and every
   selector polynomial is public, `H'` is an exact plaintext
   computation — simpler and identical in outcome, with no additional
   secret-dependent CRS term.

Both deviations keep the verifier **unchanged** and keep every added
term carrying the `T(tau)` factor, i.e. the paper's divisibility claim
holds verbatim.

## Security level: no guarantee is established here

Because `T(tau)` is a **unit** in every coordinate (`tau` avoids every
gate point, so `T(tau) ≠ 0` mod `q`), each blinded side plaintext
honest + `δ_side · r_side · T(tau)` is a **uniform** independent ring
element for uniform `δ_side`. That observation covers the decoded side
values only: it does NOT establish simulation of the complete encoded
transcript (the LWE samples inside the encodings, the interaction with
the other proof elements and the CRS-derived terms), and no semantic-
security claim about the toy encoding is inferred from small toy
experiments.

The designated verifier holds `sk`, `tau`, and `T(tau)`, and can always
re-check the scaled quotient identity; designated verification alone
does not determine the type of zero knowledge. Whether any
indistinguishability or simulation property holds for this
construction on these parameters is **not analyzed here**. The revised
paper's Theorem 4 gives a statistical simulation argument under its
construction; this repo neither reproduces nor verifies it, and the
name `zero_knowledge` in the API is a historical alias of the
blinding flag, not a security claim.

## Parameter note (`K_bound`)

`NineWireSetup` sizes the blinding factors against a linear-combination
depth bound

```text
K = len(circuit.mid_wires) + 1 + circuit.power_degree() + 5
```

The `+5` slack covers the blinder columns (up to three per side:
`Tblind`, `TblindHat` and `TblindSpan`, each with coefficient
`δ_side < q`) plus the previous `+2` headroom.  The bound is enforced
identically for both ZK and non-ZK modes — no parameter weakening when
ZK is enabled.

## Documented limitation: the a-part solve

`Eval` is linear-only: a proof slot's `a`-part is the SAME linear
combination of the CRS columns' `a`-vectors, with no fresh randomness.
An observer holding only the public package and one proof can therefore
solve a small linear system over the `a`-parts.  Whether the solve
recovers anything depends on how many columns the element combines:

* For the blinded side elements the system combines the side's wire
  columns PLUS the blinder columns, so a 2-column solve (e.g.
  `Lcol[k]` and `Tblind[L]`) is under-determined by the wire columns
  alone -- but with the blinder column included it is exactly
  determined, and the solve recovers the wire coefficient AND the
  delta (this is `review_attacks/attack_zk_leak.py`, kept as
  [../tests/test_malicious_prover.py](../tests/test_malicious_prover.py)::test_zk_a_part_solve_expected_to_succeed
  with the attack's own parameters).  **The witness is NOT hidden from
  an a-part solver on this construction.**  Fresh per-column encoding
  randomness (the fix for the scaled-column bugs) does not help here:
  the leak is in the LINEAR SPAN of the public a-vectors, not in
  correlated randomness.
* Closing this gap would require re-randomizing each proof slot with
  fresh encoding noise (a keyless `Refresh`), which this linear-only
  evaluator cannot do without the decoding key.  That is a real
  deviation from the paper's security argument and is left
  **unfixed and documented** rather than claimed.

The blinding therefore randomizes the DECODED side values (uniform
under uniform deltas), which is what the paper's divisibility argument
uses; it does not hide the encoded transcript from a linear algebra
attack on the public CRS.

## Tests

[../tests/test_zero_knowledge.py](../tests/test_zero_knowledge.py)
checks, against independently evaluated expressions built only from
public circuit data:

- ZK proofs verify on both the three-side circuit and Stage A.
- Two ZK proofs of the same statement differ (fresh deltas).
- Decoded `A'/B'/C'` equal the honest mid values plus
  `δ_side·r_side·T(tau)`, and `D` equals the plaintext `H'(tau)` —
  with deltas forced to known values.
- The verifier's scaled-quotient identity closes with `T(tau)` as a
  factor (the paper's divisibility claim), evaluated with oracle
  values.
- Hats (`α`-consistency) and the span equation `F = β(A+B+C)` hold
  under blinding.
- Zero deltas reproduce the honest proof exactly.
- A wrong statement is still rejected under ZK.