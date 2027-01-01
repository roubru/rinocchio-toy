# Changelog

## Review repair: soundness and faithfulness (unreleased)

Repairs the flaws found by the external review of the toy Rinocchio
implementation. One entry per review item, with the test that covers
it. Key format versions were bumped wherever key contents changed
(proving and verification packages; old versions are refused): v3
(secret beta, fresh Span encodings), v4 (`lwe_dim`), v5 (noise-bound
metadata for the verifier wrap check).

1. **CRITICAL — `beta` is now secret.** `beta` was published in the
   proving key, so a prover could compute `F = beta*(A+B+C)` from any
   side assignment and forge the three-side circuit and Stage B. `beta`
   was removed from `NineWirePublicKey`, the proving-key
   serialization/parser and every prover path; it lives only in the
   verification key. The ZK F-blinding uses the paper's CRS family
   `TblindSpan[side] = E(r_side * beta * T(tau))` as fresh encodings.
   Tests: `tests/test_malicious_prover.py::test_three_side_forgery_rejected`,
   `::test_span_factor_not_public`, `::test_stage_b_public_package_forgery_rejected`.

2. **HIGH — alpha factors no longer recoverable.** The hat columns
   (`Lhat/Rhat/Ohat[k]`, `PowerHat[i]`) and `Span[k]` were integer
   multiples of public base columns, exposing every alpha by one modular
   division. They are now FRESH encodings of the scaled plaintexts
   (the `TblindHat` pattern), and alpha_v/alpha_w/alpha_y/alpha_h/beta
   are sampled as uniform units per CRT coordinate; the window-bound
   integer-factor logic was removed and Q/noise budget re-derived.
   Test: `tests/test_malicious_prover.py::test_alpha_factors_not_recoverable`.

3. **HIGH — encoding parameter split and honest LWE statement.**
   `lwe_dim` (LWE secret dimension per copy) is split from `slots`
   (ring degree) and threaded through `RegevParams`, `RegevEncoding`,
   `LinearEvaluator`, `NineWirePublicKey`, key serialization and slot
   checks (key format v4). No default `lwe_dim` is claimed as a
   security estimate (no lattice-estimator run). The shipped toy
   dimensions remain LLL-breakable; this is documented in README and
   `docs/protocol.md` and kept as a documented expected-to-succeed
   test: `tests/test_malicious_prover.py::test_lwe_secret_recovery_expected_to_succeed`
   (slow-marked, needs fpylll).

4. **MEDIUM — verifier noise check.** The verifier now computes the
   centered inner value `c1 - <a, s>` per proof slot and rejects any
   slot outside the `Q/(2q)` centering window before decoding
   (`RegevEncoding.centered_inner`). A tighter per-slot bound was shown
   infeasible with the current alpha scaling (honest hat-slot noise
   reaches ~2.6e6 with E=16); the scope note in `NineWireSession.verify`
   says so. Key packages bumped to v5 carrying `noise_bound` and
   `K_bound`; the proving parser validates `K_bound` against the
   recomputed formula. Test:
   `tests/test_rinocchio_review.py::test_verifier_rejects_out_of_range_noise`.

5. **MEDIUM — "zero-knowledge" claims removed.** The blinding mode's
   a-part is an exact linear combination of public CRS a-vectors, so an
   observer can solve for the deltas: the mode hides nothing from a
   witness-reading observer. All docs (README, docs/README.md,
   docs/protocol.md, docs/zero_knowledge.md) now state this plainly
   instead of claiming computational ZK; the "not enabled in the demos
   by default" claim was replaced (Demo 4 and `demos/smoke_nine_wire.py`
   do enable it). The attack is kept as a documented expected-to-succeed
   test: `tests/test_malicious_prover.py::test_zk_a_part_solve_expected_to_succeed`.

6. **MEDIUM — noise sampler and budget fixed.** The sampler's std is
   `sqrt(2)*sigma`; docstrings and all budgets now use the HARD support
   `noise_support(sigma) = 16*sigma`. `RegevParams` asserts the
   support-based window `16*sigma*bound*q < Q/4` (the old assertion
   allowed an 8x Q/2 overflow with default sigma). Covered by
   `tests/test_rinocchio_review.py::test_setup_bound_covers_sampler_endpoints`
   (parametrized over sigma) and the shared-support check in
   `tests/test_nine_wire.py`.

7. **MEDIUM — Demo 1 GR soundness stated honestly.** `verifier_setup`
   now samples the secret point `s` from the nonzero classes of the
   residue field F_4 (rejecting gate points), and the docs/printouts
   state the resulting soundness bound: the toy exceptional set has 2
   effective members, so the soundness error is >= 2/3; Sec. 6.3
   amplification and GR(2^8,d) are NOT implemented; "0/200 forgeries"
   is evidence about the attacks tried only. Test:
   `tests/test_rinocchio_review.py::test_demo1_secret_point_exceptional_set`
   (pure Python, runs without Sage).

8. **LOW — CRS power table.** `Circuit.power_degree()` now states the
   actual reach `max(g-2, 2g-1)` with the honest/ZK degree analysis in
   its docstring (the previous formula relied on an arithmetic
   coincidence). Note: the review asked to shrink the table for the
   honest-only case; the shipped CRS keeps the ZK reach because the
   blinding mode (item 5's algebra) still needs `i <= 2g-1` columns —
   shrinking it would break the ZK prover, so the table size is
   documented instead of changed. `K_bound` (v5) reflects the formula.
   Covered by `tests/test_rinocchio_review.py::test_generic_quotient_power_table_covers_five_gates`.

9. **LOW — BGV claims corrected.** The secret key is now ternary
   `{-1,0,1}^n` (the old "binary is stronger" rationale was backwards);
   `relin_key`'s `n < t` restriction was removed (the key-switch
   message is never decrypted mod t; the fold identity holds over
   Z_q) with the justification in the code; the key-switch noise
   figure is corrected to `nd*n*B*t*64` per total (8 digit slots, not
   2^29); `demo_cardiac_output`'s "~2^47 worst case" was replaced with
   the honest statement that the worst case (~2^61) exceeds q/2, so
   correctness is probabilistic (observed ~2^45). Tests:
   `tests/test_bgv.py::test_sk_is_ternary`, `tests/test_bgv_switch.py`.

10. **Docs de-staled.** `docs/paper-mapping.md`: the QRP definition
    citation (Sec. 3, Def. 5, edition flagged unverified), Appendix D
    (the paper DOES give the D.1/D.2 gates; Stage B follows the spirit
    of D.1 with the project's own layout), removed the self-
    contradicting "blanket reading is corrected" text. Figure
    references unified on the supplied 2021 PDF edition (Sec. 5.1,
    Fig. 2). `docs/protocol.md`: the stale `|e| <= 4` noise paragraph
    replaced with the support-based budget and the wrap check, `K = 10`
    fixed to 14, Demo 4 parameter text updated to the split prime /
    Q = 2^190 + 51 / fresh units / 17 blinded columns, and Demo 4's
    non-succinctness (all wires public, verifier does more work than
    recomputing `c_sys + 2*c_dia`) stated. `demos/README.md`,
    `tests/README.md` (counts: 309 collected) and the module docstring
    of `demos/rinocchio_faithful.py` updated to match. `review_attacks/`
    kept as historical evidence with a status table pointing at
    `tests/test_malicious_prover.py`.

11. **Acceptance.** `python3 -m pytest -q -m ""` passes: 307 passed,
    2 skipped (Sage-only), 0 failed. The inconsistent-assignment
    forgeries (item 1) and alpha recovery (item 2) are rejected; the
    LWE toy attack and the ZK a-part solve are kept as documented
    expected-to-succeed tests.