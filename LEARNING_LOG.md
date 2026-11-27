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
## 2026-11-26 — V2 Track 2 (Yamanouchi 1968 quench front)

**Implemented:** `src/quench.f90`, `src/main_quench.f90`, `tests/test_quench.f90`, `scripts/plot_v2.py`,
`docs/v2_model.md`, `docs/v2_criteria_track2.md`, `docs/v2_test_catalogue.md`, `docs/figures/v2_quench_front.png`.

**Paper bibliographic and print checks (`yamanouchi_1968.pdf`):**
- Verified against page 1 (p. 547): author is **Atsuo YAMANOUCHI** (*J. Nucl. Sci. Technol.*, Vol. 5, No. 11,
  pp. 547-558, Nov. 1968), correcting the prompt's tentative *T. Yamanouchi* initial.
- Documented two print typos in the paper (`docs/v2_model.md` Section 6): Eq. (8)' prints its closing parenthesis
  and radical overbar short of `+ 1`, while algebra from Eq. (8) proves `sqrt(Phi*(Phi + 1))`; Nomenclature
  tables (pp. 11-12) contain inconsistent units (`A`, `u`, `V`) and duplicate `G_H` / `l` symbols.
- Documented physical scope caveat: empirical Eq. (11) `h_fb` gives `Bi = 9.39..54.22`, so Track 2 verifies
  numerical convergence to 1D PDE Eq. (6)/Eq. (8) rather than physical 1D thin-wall validity at high Bi.

**Pre-registration and test outcomes:**
- All 52 Track 2 checks passed on first execution in both release and `test-debug` with `0` compiler warnings
  and `0` criterion modifications (`Q3a` max error `0.582% < 5.0%`; `Q3-ref` order `1.135..1.158`; `Q3b` max
  window diff `0.0415% < 1.5%`; `Q3c` `0` bit mismatches; `Q3d` `|R|/bound <= 1.24e-2`).
- Two local T2-D demo/plot fixes: removed erroneous `status=st` keywords from `fin_audit_*` calls in `src/main_quench.f90`
  (caught on initial compile), and moved the Panel (c) legend in `scripts/plot_v2.py` to `upper right` (`ylim=(0.22, 35.0)`)
  after visual inspection showed overlap with the `Low-Bi = 0.05` data marker.
- Unified V2 catalogue (`docs/v2_test_catalogue.md`): 39 families, 158 checks, 0 failing; V1 `test_conduction` remains
  bit-identical to `v1.0` (`phase8_release_test.txt`).

## 2026-11-27 — V2 independent audit (post-audit criteria A1-A5)

An independent audit of commit `a64fab3` was handled with criteria written, hashed and committed **before** any fix or
test (`docs/v2_audit_addendum.md`, SHA-256 `bdfe50f0...3d515`; post-audit, **not** pre-registered). The five frozen V2
pre-registration documents were not edited.

| Finding | Handling |
| --- | --- |
| D1: `quench_step` crash after a rejected `quench_init` (partial allocation) | Fixed at `604b474` (validate before allocating; `quench_step` guard). Regression test A1 (all rejection reasons, release and `-fcheck=all -ffpe-trap`). |
| B: no absolute front-position test (a constant offset would pass the slope-only tests) | Test A2: exact travelling-wave initial condition, `\|xf - (x_seed + u_an t)\| <= 0.025 u_an t + 1.5 dx`; monotone refinement; interpolation unit test exact to `10 eps`. Mutation (one-cell shift) detected. |
| C: `perimeter != 1` never tested | Tests A3a (`fin1d`) and A3b (quench) at `P in {0.5, 2, 7.3}`. Mutations "drop perimeter globally" and "drop perimeter in `area_lat` only" detected with margin `>= 5e9` against the final threshold. |
| Validation gaps (`Q3e-val`, `Q5a`) | Test A4 (NaN/Inf/zero/negative inputs, exact status codes, state bitwise unchanged after failed init). |
| Overclaim: "13 cases covering Bi 0.05..54.22" | The normalised problem depends on `Phi`, `dx/l_fin`, `C_f` only: 4 independent `Phi` values; 0 of 13 runs satisfy all paper assumptions at once. README corrected, `docs/v2_errata.md` written; A5 table (informational) shows error grows with `dx/l_fin` (0.29% .. 16.6%). |
| `theta` scope | `quench_step` accepts `theta in [0,1]`; the justification holds for `theta = 1` only. Stated in README. |

**Two further real code defects found by A4 (fixed, `b8b9e8f`):**
1. `fin_init` / `fin_init_uniform` declared `intent(out) :: fin`, which deallocates an already-initialised object on entry, so a
   *rejected* call destroyed valid state (violating `docs/v2_criteria_track1.md:165`). Now `intent(inout)`, deallocation deferred
   until after validation.
2. `quench_init` combined `ieee_is_finite` with an ordered comparison in one condition; with NaN input the comparison raised
   SIGFPE under `-ffpe-trap=invalid`. The finiteness checks are now separate and come first.

**Failed criterion, kept on record:** `A3b-scale E P=7.3: measured 2.035E-12 vs pre-registered 1.0e-12: FAILED`.
Decision (user, option A): threshold changed to `1.0e-10` in a **post-result amendment, disclosed**
(`docs/v2_audit_amendment_r1.md`, SHA-256 `60c16f7d...b8fb`, committed at `303dab4` before the test was edited). Evidence re-measured
independently: double `+3.0e-12` at peak vs real128 `-9e-30` (18 orders lower), identical switching history, so the residual
is rounding noise, not a perimeter-scaling defect. The explanation that the error accumulates mainly in the dry region (which
shrinks as the front advances) is supported by the data, not proven. The proposals `4*N_steps*eps` (invalid: `|E|/(k eps)`
exceeds 4 at early steps) and an unsupported `1e-10` were not used. Honest note: the sibling check `A3b-scale Qloss` passes its
`1e-10` with only margin 2.98 (measured `3.35e-11`).

Lessons: (i) `intent(out)` on derived types with allocatable components is a silent state-destroyer on error paths; (ii) a
single compound condition with NaN can trap before the guard is evaluated; (iii) a threshold derived without a measurement of the
noise floor will fail, so thresholds for rounding-level checks should be derived from a two-precision measurement.
