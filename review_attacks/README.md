# Attack scripts from the review

Run from any folder, with the repo on PYTHONPATH:

    PYTHONPATH=/path/to/rinocchio-toy:. python3 attack_three_side.py   # beta public -> any z accepted; alphas recovered
    PYTHONPATH=/path/to/rinocchio-toy:. python3 attack_stage_b.py      # Stage B client decrypts attacker's Enc(1234) (~75 s)
    PYTHONPATH=/path/to/rinocchio-toy:. python3 attack_lwe_stage_a.py  # needs fpylll; LLL recovers encoding key, Demo 3 forged (~20 s)
    PYTHONPATH=/path/to/rinocchio-toy:. python3 attack_zk_leak.py      # witness recovered from a zero_knowledge=True proof

Each exits 0 when the attack succeeds (checked at commit 10781ea).

**STATUS after the review repairs:** these scripts target the build at
commit 10781ea and several reference public-key fields that have since
been removed (`beta` was made secret in v3 of the key format; the
scaled hat columns were replaced with fresh encodings), so most no
longer run against the current checkout. They are KEPT as the review's
original evidence. The live regressions live in
[../tests/test_malicious_prover.py](../tests/test_malicious_prover.py):

| script | current regression test | current status |
|---|---|---|
| `attack_three_side.py` | `test_three_side_forgery_rejected`, `test_span_factor_not_public`, `test_alpha_factors_not_recoverable` | attack rejected by the verifier |
| `attack_zk_leak.py` | `test_zk_a_part_solve_expected_to_succeed` | INHERENT LIMITATION, still succeeds (slow-marked, expected-to-succeed) |
| `attack_lwe_stage_a.py` | `test_lwe_secret_recovery_expected_to_succeed` | INHERENT LIMITATION at toy parameters, still succeeds (slow-marked, expected-to-succeed) |
| `attack_stage_b.py` | `test_stage_b_public_package_forgery_rejected` | attack rejected by the verifier |
