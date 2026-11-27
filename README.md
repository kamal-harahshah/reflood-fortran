# Reflood Thermal-Hydraulics Solver (Fortran)

A verification-first 1D transient heat-conduction solver for rods/slabs (V1, finite volume, theta-method), written in Fortran 2008 (gfortran).
V2 adds a generic axial fin solver (`fin1d`) with a variable-time-step energy audit, and a quench-front model after Yamanouchi (1968).
Every acceptance criterion was written down and hashed before the code or tests it governs were run; changes after the fact are disclosed.
All verification is against analytical solutions, manufactured solutions and exact discrete identities. **There is no experimental validation.**
Mutation tests and a derived a-priori rounding-error bound check that the tests can actually fail.
Build with `make`, test with `make test` and `make test-debug` (strict warnings, `-std=f2018`, FP traps in the debug build).

## What is verified, and what is NOT

Limitations first.

| Not verified / not claimed | Detail |
| --- | --- |
| Experimental validation | None. Yamanouchi Figs. 9-11 and system codes (RELAP/TRACE) are not digitised or compared. |
| Biot-number coverage of the quench model | The 13 quench grid runs are only **4 independent `Phi` values** (2, 3, 5, 7): the normalised problem depends on `Phi`, `dx/l_fin`, `C_f` only. |
| Paper assumptions | **0 of the 13 runs satisfy all the paper's assumptions at once** (thin wall `Bi << 1` AND `h` inside the paper's fitted Eq. (11) range). |
| Thin-wall validity at high `Bi` | Grid runs reach `Bi = 9.39..54.22`; the solver verifies the 1D PDE (Eq. 6), not radial conduction. |
| `theta` in `quench_step` | Not restricted in code; the pre-registered justification holds for `theta = 1` only. |
| V1 scope | Constant properties, uniform source, uniform grid, no cladding/gap; transient cylinder with `h > 0` has no analytical reference. |
| Post-audit criteria A1-A5 | Written after the independent audit and before the tests (not before the initial V2 code); one threshold amended post-result (below). |
| Open references | Items marked `REFERENCE NEEDED`: `docs/v2_model.md` (calorie conversion), `docs/v2_criteria_track1.md` (rounding-error model constants), `docs/model.md`. |

| Verified | Evidence |
| --- | --- |
| V1 conduction vs analytical | Slab transient error <= 3e-6, steady cylinder with source 2e-5, spatial order 2.00, temporal order 1 / 1 / 2 (`docs/model.md`). |
| V1 energy audit | Residual vs derived bound with no tunable constant: \|R\|/bound <= 0.12 on the 252-case grid. |
| `fin1d` | Analytical steady fins (err <= 1.24e-5), MMS orders, 216-case energy audit \|R\|/bound <= 1.50e-2, four mutation detectors >= 5.85e6 x bound. |
| Quench front | Speed vs Yamanouchi Eq. (8) within 0.582% (criterion 5%), first-order refinement p = 1.135..1.158. |
| Test counts | `make test` and `make test-debug`: 519 checks = V1 242 (202 `[PASS]` lines + 40 energy-table rows) + `fin1d` 144 + quench 133; 479 are `[PASS]` lines. 0 failing. |

## Quick start

```bash
make clean && make test        # release: -O2 -ffp-contract=off, -std=f2018, strict warnings
make test-debug                # clean rebuild with -fcheck=all, backtrace, FPE traps
make quench && ./build/reflood_quench     # V2 demo cases + 13 grid runs
python3 scripts/plot_v2.py     # writes docs/figures/v2_quench_front.png
```

Tested environment: WSL2 Ubuntu, gfortran 15.2.0, GNU make 4.4.1, Python 3.14.4 (numpy 2.3.5 / matplotlib 3.10.7 for plots only).
A different gfortran version could change the last digit of a printed value.

## Repository map

| Path | Content |
| --- | --- |
| `src/` | Fortran modules: V1 `conduction`, `energy_audit`, `analytical`; V2 `fin1d`, `fin1d_audit`, `quench` |
| `tests/` | `test_conduction`, `test_fin1d`, `test_quench` |
| `docs/` | Models, pre-registered criteria, hashes (`v2_prereg_hashes.md`), catalogues, errata; start at `docs/INDEX.md` |
| `cases/`, `scripts/`, `tools/` | Input files, plotting scripts, catalogue generators |
| `LEARNING_LOG.md` | Session record including every disclosed criterion change |

## Verification strategy

- **Analytical references:** closed-form solutions (slab series, Bessel modes, fin solutions, Yamanouchi Eq. 7/8/9) and manufactured solutions for convergence orders.
- **Criteria hashed before code:** acceptance criteria are frozen documents whose SHA-256 values are recorded (`docs/v2_prereg_hashes.md`) and committed before the code they judge.
- **Mutation tests:** deliberately wrong variants (wrong theta weight, perturbed `h_sink`, wrong `dt`, dropped perimeter, shifted front interpolation) must be detected with a stated margin.
- **Energy audit with a-priori bound:** the residual `R = dE - (Q_gen - Q_loss)` is compared with a rounding-error bound derived before measuring (`docs/model.md`, `docs/v2_criteria_track1.md`).
- **FP-trap debug build:** `make test-debug` runs with `-fcheck=all` and traps on invalid, zero-divide and overflow.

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


## V2 results: axial fin solver (Track 1) and Yamanouchi (1968) quench front (Track 2)

V2 (tag `v2.0`) was implemented in two pre-registered tracks (criteria documents hashed before the code existed; hashes in
`docs/v2_prereg_hashes.md`; combined catalogue in `docs/v2_test_catalogue.md`). The catalogue also contains the post-audit
criteria A1-A5 described below. V1 output is bit-identical to `v1.0`.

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
incomplete validation) and documentation overclaims. The post-audit criteria A1-A5 were **pre-registered after the independent audit and
before the tests were written** (addendum SHA-256 `bdfe50f0f538e4296c2e7f93047d8b3348a886ca6ea665ab06f1bf02a643d515`, committed before the tests);
they were not pre-registered before the initial V2 code. D1 was fixed, and `A4` exposed two more real defects, both fixed
(`fin_init`/`fin_init_uniform` destroyed an already-initialised object on a rejected call; `quench_init` trapped SIGFPE on NaN input).

**Failed and amended criterion:** `A3b-scale E P=7.3: measured 2.035E-12 vs pre-registered 1.0e-12: FAILED; threshold amended post-result to 1.0e-10 (docs/v2_audit_amendment_r1.md)`.
The amendment is disclosed as post-result and carries real128 evidence that the residual is rounding noise. The sibling check
`A3b-scale Qloss` passes its `1e-10` with a narrow margin (2.98). Corrections to earlier wording are in `docs/v2_errata.md`.

**A5 (informational, no pass/fail): fixed physical `dx = 1e-4 m`, `Phi = 3`, `theta = 1`, `C_f = 0.10`**

| `Bi` | `dx/l_fin` | `n` | `u_num/u_an` | rel. error |
| --- | --- | --- | --- | --- |
| 0.05 | 0.0224 | 3047 | 0.99710 | 0.29% |
| 1.00 | 0.1000 | 682 | 0.98492 | 1.51% |
| 9.39 | 0.3064 | 223 | 0.94083 | 5.92% |
| 54.22 | 0.7363 | 93 | 0.83373 | 16.63% |

The 13 quench runs cover only 4 independent `Phi` values (2, 3, 5, 7), and none satisfies all the paper's assumptions at once
(thin wall AND `h` inside the fitted range). The error growth with `dx/l_fin` is discretisation error at fixed physical mesh, not physics.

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

## Citation and references

- A. Yamanouchi, "Effect of core spray cooling in transient state after loss of coolant accident", *J. Nucl. Sci. Technol.* 5(11), 547-558 (1968), DOI 10.3327/jnst.5.547.
- Items still marked `REFERENCE NEEDED` are listed in `docs/v2_model.md`, `docs/v2_criteria_track1.md` and `docs/model.md`.
- To cite this software see `CITATION.cff`; licence: MIT (`LICENSE`).

![V2 quench front verification](docs/figures/v2_quench_front.png)

## AI assistance and verification

The design decisions, acceptance criteria and review gates of this project were set and reviewed by the author (Kamal Harahshah).
The code was written with AI coding assistants (Claude Code, Anthropic) under that review.
Acceptance criteria were fixed before test runs; every later change of a criterion is disclosed (see LEARNING_LOG.md and docs/test_catalogue.md).
All numbers quoted in the documentation are reproducible with `make test` and `make test-debug`.
