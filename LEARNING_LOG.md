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
