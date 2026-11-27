# Reflood Thermal-Hydraulics Solver (Fortran)

Modular Fortran code for reflood heat transfer, built in versions V1–V5
(see `PROMPT.md` for the roadmap). Motivation: develop and demonstrate
model-development skills (closure models added as modules to an existing
solver, as in TRACE) relevant to droplet behaviour in PWR reflood.

**Status:** V1 closed (`v1.0`, 242 checks) and V2 implemented and verified across Track 1 (`fin1d`, 106 checks) and Track 2 (Yamanouchi 1968 quench front `quench`, 52 checks; 158 V2 checks / 400 checks total in `make test` and `make test-debug`). V3-V5 not started. Analytical verification only; no experimental validation yet.

## Environment (checked 2026-11-24, WSL2 Ubuntu)

| Tool | Version | Note |
| --- | --- | --- |
| gfortran | 15.2.0 | OK |
| git | 2.53.0 | OK |
| GNU make | 4.4.1 | OK |
| Python | 3.14.4 | OK |
| numpy / matplotlib | 2.3.5 / 3.10.7 | OK |
| fpm | not installed | optional; Makefile is used instead |

## Build and run

```bash
make            # release build (-O2 -ffp-contract=off, strict warnings, -std=f2018)
make run        # build and run
make test       # build and run all tests in tests/ (release flags)
make test-debug # clean, then build and run all tests with -fcheck=all, backtrace and FPE traps
make quench     # build V2 Track 2 quench-front demonstration driver (build/reflood_quench)
make debug      # clean + build the program with the debug flags
make clean      # remove build/
```

Run V1 and V2 cases (CSV output goes to `results/`, plots to `docs/figures/`):

```bash
./build/reflood cases/v1_slab_bi1.in
./build/reflood cases/v1_cyl_source.in
python3 scripts/plot_v1.py        # writes docs/figures/v1_verification.png
./build/reflood_quench            # runs 3 Yamanouchi demo cases + 13 grid runs (4 independent Phi values)
python3 scripts/plot_v2.py        # writes docs/figures/v2_quench_front.png
```

## V1 results

1D conduction, finite volume, theta-method (explicit / implicit / Crank-Nicolson).
Equations and sources: `docs/model.md`.

![V1 verification](docs/figures/v1_verification.png)

Verification (all pass, `make test` and `make test-debug`): transient slab vs the classical series
(error <= 3e-6), steady cylinder with generation (2e-5), spatial order 2.00,
temporal order 1 / 1 / 2, explicit stability limit reproduced, insulated-rod
(h = 0) analytical and eigenmode tests, stability and monotonicity tests.
Energy balance: the residual R = dE - (Q_gen - Q_loss) is checked against a derived
rounding-error bound with no tunable constant (`docs/model.md`); it passed on a
252-case pre-registered grid with |R|/bound <= 0.12 and in the tests with
|R|/bound <= 5.4e-2. The energy tests cannot detect consistent errors in
conductance or heat capacity; the analytical and eigenmode tests do.
This is *verification* only; no validation against data.

## Layout

`src/` Fortran modules · `tests/` verification and regression tests ·
`cases/` input files · `data/` public experimental data (with sources) ·
`scripts/` Python plotting/Monte Carlo · `docs/model.md` equations, sources,
assumptions · `learning/` exercises · `LEARNING_LOG.md` session record.

## Assumptions and limitations

V1: constant properties, uniform source, uniform grid, no cladding/gap. h and T_inf are fixed at initialisation (time-dependent values are V2 work). Cylinder transient with h > 0 has no analytical reference (only the insulated cylinder is checked against a Bessel-mode solution).

## V2 results: axial fin solver (Track 1) and Yamanouchi (1968) quench front (Track 2)

V2 is implemented on branch `v2-dev` in two strictly pre-registered tracks (all criteria hashed in
`reflood-fortran_reports/v2_prereg.md` before code existed; combined catalogue in `docs/v2_test_catalogue.md`:
39 families, 158 V2 checks, 0 failing in `make test` and `make test-debug`, plus all 242 V1 checks bit-identical to `v1.0`):

### Track 1: generic 1D axial fin conduction (`src/fin1d.f90`, `src/fin1d_audit.f90`)
Lifts all six V1 limits (`docs/v2_numerical_design.md`, `docs/v2_criteria_track1.md`):
- Time- and space-varying `h_sink(1:n) >= 0`, `qvol(1:n)`, and time-varying coolant `t_f` passed per step;
- Variable `dt` and variable `theta` per step, non-uniform grids `dx(1:n)` with bitwise conductance symmetry
  `g_e(i) == g_w(i+1)`, and independent insulated/Dirichlet boundary conditions at both axial ends;
- Derived variable-`dt` Kahan energy audit (`|R| <= eps * bound`, frozen a-priori bound): verified across a
  216-case frozen grid (`|R|/bound <= 1.50e-2`, bitwise parity with independent oracle), quad-precision residual
  difference (`<= 6.83e-4` of bound), backward error (`<= 8.16e-2`), and four mutation detectors (`>= 5.85e6` x bound);
- Analytical steady fin solutions (`err <= 1.24e-5`), discrete eigenmodes (`|T - Tex|/tol <= 7.42e-4`),
  MMS spatial order (`2.00` uniform / `1.978` stretched) and temporal order (`1.00` / `0.998` / `2.00` / `2.004`),
  and integer-exponent magnitude pre-checks across 40,000 random samples with `0` FPE traps under `test-debug`.

### Track 2: Yamanouchi (1968) quench front (`src/quench.f90`, `src/main_quench.f90`)
Layers the wet/dry switching law of Atsuo Yamanouchi (*J. Nucl. Sci. Technol.* 5(11), pp. 547-558, Nov. 1968)
onto Track 1 (`docs/v2_model.md`, `docs/v2_criteria_track2.md`), using lagged previous-step cell temperatures `T_i^k`
and backward Euler (`theta = 1`) for an unconditionally monotone M-matrix step operator:

![V2 quench front verification](docs/figures/v2_quench_front.png)

- **Closed-form speed & validation (`Q3e`):** `quench_yamanouchi_speed` satisfies Yamanouchi Eq. (7) to `<= 8.53e-16`
  and matches Eq. (9) at `Phi = 1000` within `5.00e-4`; invalid inputs return explicit `quench_err_*` / `fin_err_*` codes.
- **13 runs, 4 independent `Phi` values (`Q3a`, `Q3b`):** `Phi in {2, 3, 5, 7}` x `G_H in {1.8, 10, 60} kg/hr`
  plus a `Bi = 0.05` run, all at `dx/l_fin = 0.04, C_f = 0.10`. Because cell spacing is scaled by `l_fin`, the normalised
  Eq. (6) problem depends only on `Phi`, `dx/l_fin` and `C_f`: the 13 runs are **not** a Biot-number coverage test and contain
  only 4 independent `Phi` values. **0 of the 13 runs satisfy all of the paper's assumptions at once** (thin wall `Bi << 1`
  AND `h_fb` inside the paper's fitted Eq. (11) range). Computed quench speed matches Yamanouchi Eq. (8) within `0.582%`
  (criterion `< 5.0%`) with window independence `<= 4.15e-4` (criterion `< 1.5%`).
- **Spatial refinement (`Q3-ref`) & audits (`Q3c`, `Q3d`):** error decreases monotonically across `dx/l_fin in {0.16, 0.08, 0.04}`
  with observed first-order convergence `p = 1.135..1.158` inside `(0.75, 1.30)`; switching `h_fb = 0` matches Track 1 `fin1d`
  bitwise (`0` bit mismatches); moving quench fronts satisfy the Track 1 energy bound (`|R|/bound <= 1.24e-2`).

### Independent audit of V2 (post-audit criteria A1-A5, `docs/v2_audit_addendum.md`)
An independent audit of commit `a64fab3` found one crash hazard (D1), test gaps (absolute front position, `perimeter != 1`,
incomplete validation) and documentation overclaims. The criteria for the fixes were written, hashed and committed before the
fixes and tests; they are **post-audit, not pre-registered** (`docs/v2_prereg_hashes.md`). Outcome: D1 fixed; `A4` exposed two more
real defects, both fixed (`fin_init`/`fin_init_uniform` destroyed an already-initialised object on a rejected call;
`quench_init` trapped SIGFPE on NaN input). One post-audit criterion **failed**: `A3b-scale E P=7.3: measured 2.035E-12 vs
pre-registered 1.0e-12: FAILED`. The threshold was then changed to `1.0e-10` in a disclosed post-result amendment
(`docs/v2_audit_amendment_r1.md`, with real128 evidence that the residual is rounding noise).
Corrections to earlier wording are listed in `docs/v2_errata.md`.

**A5 (informational, no pass/fail): fixed physical `dx = 1e-4 m`, `Phi = 3`, `theta = 1`, `C_f = 0.10`**

| `Bi` | `dx/l_fin` | `n` | `u_num/u_an` | rel. error |
| --- | --- | --- | --- | --- |
| 0.05 | 0.0224 | 3047 | 0.99710 | 0.29% |
| 1.00 | 0.1000 | 682 | 0.98492 | 1.51% |
| 9.39 | 0.3064 | 223 | 0.94083 | 5.92% |
| 54.22 | 0.7363 | 93 | 0.83373 | 16.63% |

The error grows with `dx/l_fin` at fixed physical mesh: this is discretisation error (the finer `l_fin` at high `Bi` is
under-resolved), not physics.

**`theta` scope:** `quench_step` accepts any `theta in [0, 1]`, but the pre-registered justification (monotone M-matrix step,
`O(dx)` order budget) holds for `theta = 1` only; all Track 2 verification uses `theta = 1`.

### Not verified / open limits (V2)
- **Analytical verification only:** Track 2 verifies numerical solution of 1D PDE Eq. (6) against Eq. (8); experimental
  curves in Yamanouchi Figs. 9-11 and system codes (RELAP/TRACE) are NOT digitised or compared here.
- **Model simplifications:** constant wall `k`, `rho`, `cp`, `delta`, `perimeter`; Eq. (6)/(8) assume `h_dry = 0`, `q''' = 0`,
  and a radially lumped thin wall (`Bi << 1`), whereas the fitted Eq. (11) `h_fb` used in the grid runs reaches `Bi = 9.39..54.22` (the solver verifies the
  1D PDE, not 2D radial conduction validity at high Bi); lagged explicit switch yields `O(dx)` convergence order.
- **Reference items (`REFERENCE NEEDED`):** calorie conversion `1 kcal_IT = 4186.8 J` (`docs/v2_model.md`), rounding-error model
  constants (`docs/v2_criteria_track1.md`), and frozen V1 references (`docs/model.md`, `src/analytical.f90` unchanged).

## AI assistance and verification

The design decisions, acceptance criteria and review gates of this project were set and reviewed by the author (Kamal Harahshah).
The code was written with AI coding assistants (Claude Code, Anthropic) under that review.
Acceptance criteria were fixed before test runs; every later change of a criterion is disclosed (see LEARNING_LOG.md and docs/test_catalogue.md).
All numbers quoted in the documentation are reproducible with `make test` and `make test-debug`.
