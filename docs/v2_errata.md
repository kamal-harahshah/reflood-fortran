# V2 Errata (post-audit)

Written after the independent audit (`docs/v2_audit_addendum.md`). The files below are historical and are **not edited**;
this document states what must be read differently. Frozen pre-registration documents are untouched.

## E1. `docs/v2_test_catalogue.md` titles of `Q3a` and `Q3b`
- Row titles say "across 13-case grid" / "(13 cases)". Correct reading: **13 runs covering 4 independent `Phi` values
  `{2, 3, 5, 7}`** (the normalised problem depends only on `Phi`, `dx/l_fin`, `C_f`). It is not a Biot-number coverage test.
  The rows were left as they are (historical); the catalogue was regenerated with `tools/gen_catalogue_v2.py` only to add the
  post-audit families (marked "Post-audit") and refresh line numbers and source hashes.

## E2. `reflood-fortran_reports/v2_report.md` line 210
- It says the solver matches Eq. (8) "across a 13-case grid (`Bi in [0.05, 54.22]`)". Correct reading: 13 runs, 4 independent
  `Phi` values, no Biot-number coverage claim; 0 of the 13 runs satisfy all the paper's assumptions at once (thin wall
  `Bi << 1` AND `h_fb` within the fitted Eq. (11) range). Experimental validation was not performed.

## E3. Earlier report wording on test counts and inputs
- "`Q3e-val` and `Q5a` complete input validation" is superseded by `A4` (NaN/Inf cases and state preservation were missing).
- "State untouched on failed `fin_init`" was false for an already-initialised object (`intent(out)`) before `b8b9e8f`.

## E4. Amended threshold
- `A3b-scale E` threshold `1.0e-12` -> `1.0e-10`: see `docs/v2_audit_amendment_r1.md` (post-result, disclosed).
  The original failure (`P=7.3: 2.035E-12 vs 1.0e-12: FAILED`) stays on record.
