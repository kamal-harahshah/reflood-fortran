# Reviewer index

## Reading order

1. `README.md`: summary, what is and is not verified, quick start, post-audit disclosure.
2. `docs/v2_audit_addendum.md`: the post-audit criteria A1-A5 (SHA-256 recorded in `docs/v2_prereg_hashes.md`).
3. `docs/v2_audit_amendment_r1.md`: the one post-result threshold amendment (`A3b-scale E`), with the measured evidence.
4. `docs/model.md`: V1 equations, assumptions, the derived energy-audit bound.
5. `docs/test_catalogue.md`: V1 checks, criteria, measured values and margins.
6. `docs/v2_test_catalogue.md`: V2 checks (58 families), generated from the test output.
7. `LEARNING_LOG.md`: session record, including every disclosed change of a criterion and the audit findings.

Also: `docs/v2_errata.md` (corrections to earlier wording), `docs/v2_prereg_hashes.md` (frozen-document hashes).

## How to reproduce every number

```bash
make clean && make test          # release build and all tests (test_conduction, test_fin1d, test_quench)
make test-debug                  # clean rebuild with -fcheck=all, backtrace, FPE traps; same tests
sha256sum src/analytical.f90 docs/v2_numerical_design.md docs/v2_criteria_track1.md \
  docs/v2_model.md docs/v2_criteria_track2.md docs/v2_audit_addendum.md docs/v2_audit_amendment_r1.md
make quench && ./build/reflood_quench    # quench demo and the 13 grid runs
python3 scripts/plot_v2.py               # regenerate docs/figures/v2_quench_front.png
```

Expected `[PASS]` lines: `test_conduction` 202, `test_fin1d` 144, `test_quench` 133. V1 has 40 further energy-table rows
(242 checks in total, `docs/test_catalogue.md`). The catalogues are regenerated with `tools/gen_catalogue.py` and
`tools/gen_catalogue_v2.py` from saved test outputs. A different gfortran version could change a last digit of a printed value.
