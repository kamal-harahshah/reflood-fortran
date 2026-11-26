# Learning Log

## 2026-11-24 — Session 1: environment and skeleton

**Implemented by Claude (AI-assisted):** environment check; git repository
initialised; directory layout; `src/kinds.f90` (real64 `dp`);
`src/main.f90` (hello world + machine epsilon); `Makefile` (release/debug/clean);
README, docs/model.md, this log.

**Problems:** `make` defaults `FC` to `f77`; fixed by overriding when `FC` is not user-set.

**Owner's review/learning:** pending — owner has not yet reviewed this session's work.

**Next:** V1 — 1D transient conduction (explicit/implicit) with analytical verification.

## 2026-11-24 — Session 1 (cont.): V1 implementation

**Implemented by Claude (AI-assisted):** `src/conduction.f90` (finite-volume
slab/cylinder, theta scheme, Thomas solver, stability limit, energy balance),
`src/analytical.f90` (Carslaw-Jaeger slab series, steady cylinder solution),
`src/io.f90` (namelist input, CSV), `src/main.f90` driver, `tests/test_conduction.f90`,
cases `cases/v1_*.in`, `scripts/plot_v1.py`, Makefile `test` target, docs.

**Problems and fixes:**
- Steady-state tests first failed (1e-8) because the run was too short (about
  17 slowest-mode e-foldings); the same mistake made the first cylinder plot
  non-steady. Fixed by running longer. Not a code bug.
- Energy-balance tolerance first set at 1e-12; observed 1e-12..6e-12 from
  round-off amplification (stored-energy change is small next to total energy).
  Tolerance set to 1e-10.

**Owner's review/learning:** pending — not yet reviewed.

**Next:** owner review of V1; then V2 (quench front). Before coding V2, the
Yamanouchi (1968) formula and assumptions must be checked in the paper itself.

## 2026-11-24/25 - Session 1 (cont.): review and closure of `src/conduction.f90`

**Implemented by Claude (AI-assisted), on the owner's review requests:** frozen
energy-residual bound and its module `src/energy_audit.f90`; input validation with
status codes; h = 0 support and geometry cleanup; stability and monotonicity tests;
documentation. Details and numbers: `docs/model.md`; reports in `reflood-fortran_reports/`.

**What the review found, stated plainly:**
- The first energy tolerance (c = 10 with factor N + n) was chosen after seeing results and
  was not derived; it was violated by three cases of an extended sweep. It was replaced by a
  bound derived from a line-by-line rounding count, frozen (hash recorded) before it was
  run once on a pre-registered 252-case grid (all pass, max ratio 0.12).
- The claim that `make debug test` ran the tests with run-time checks was false (the test
  programs were compiled with release flags). Fixed with the `test-debug` target.
- The a priori model |R| <= c (N + n) eps S for the residual was falsified by measurement
  (Steps 1b and 1c: its form did not match the measured scaling, and the candidate mechanisms
  I predicted were not all confirmed); the bound was re-derived from the code line by line.
- The kappa-based tolerance in the time-marching steady-state test was replaced by a
  backward-error check and a contraction check, with N chosen so the second one is not vacuous.
- One test setup error of mine was found in Phase 5 (a non-homogeneous problem in the
  threshold test); fixed without changing any criterion.
- Energy-balance tests cannot see consistent errors in conductance or heat capacity.

**Owner's review/learning:** pending - owner has not yet reviewed this session's work.

**Next:** owner review of V1 and of the commit plan; then `src/analytical.f90` review; then V2.

## 2026-11-26 — V2 Track 1 (`fin1d` and `fin1d_audit`)

**Implemented:** `src/fin1d.f90`, `src/fin1d_audit.f90`, `tests/test_fin1d.f90`, `tools/gen_catalogue_v2.py`,
`docs/v2_numerical_design.md`, `docs/v2_criteria_track1.md`, `docs/v2_test_catalogue.md`.

**Disclosed wording correction (design summary table):**
- In `docs/v2_numerical_design.md` Section 8 (`L106`), the summary table wrote `12.25 - theta_k` while the
  derived frozen bound in `docs/v2_criteria_track1.md` and `src/fin1d_audit.f90` uses `12.25 - 1.25 * theta_k`.

**Defects caught on first T1-B test run and fixed (no criterion edited or loosened):**
- `Q5a` failed on `fin_max_stable_dt(theta=0.5)` and `fin_max_monotone_dt(theta=1.0)`: `fin_dmax_compute` in
  `src/fin1d.f90` declared `intent(out), optional :: status` without setting `status = fin_ok` on entry,
  making the caller's `status` undefined on success. Fixed by assigning `if (present(status)) status = fin_ok`
  at entry of `fin_dmax_compute`.
- `Q2-M4b` failed on first run (`|R|/bound = 1.067E-03` < `100`): the test harness mutant `mut_mode == 4` passed
  already `dt`-scaled `qg_step, ql_step` to `fin_audit_step` while changing only `dt_base`, leaving `R ~ 0`.
  Fixed the mutant harness to scale step fluxes by `dt_base / dt` (new measured ratio `6.131E+09 >= 100`).
- Eliminated 4 `-Wcompare-reals` warnings in `src/fin1d.f90` and 1 unused-variable warning in `tests/test_fin1d.f90`.
