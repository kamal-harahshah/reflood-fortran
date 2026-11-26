# Reflood Thermal-Hydraulics Solver (Fortran)

Modular Fortran code for reflood heat transfer, built in versions V1–V5
(see `PROMPT.md` for the roadmap). Motivation: develop and demonstrate
model-development skills (closure models added as modules to an existing
solver, as in TRACE) relevant to droplet behaviour in PWR reflood.

**Status:** V1 implemented and verified (analytical, eigenmode, energy-balance and stability tests; awaiting owner review). V2-V5 not started. No experimental validation yet.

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
make debug      # clean + build the program with the debug flags
make clean      # remove build/
```

Run a case (output goes to `results/`) and plot:

```bash
./build/reflood cases/v1_slab_bi1.in
./build/reflood cases/v1_cyl_source.in
python3 scripts/plot_v1.py        # writes docs/figures/v1_verification.png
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

## V2 Track 1: 1D axial fin conduction (`fin1d`)

Generic 1D axial finite-volume solver (`src/fin1d.f90`, `src/fin1d_audit.f90`) lifting all six V1 limits
(design: `docs/v2_numerical_design.md`; pre-registered criteria: `docs/v2_criteria_track1.md`;
catalogue: `docs/v2_test_catalogue.md`):
- Time- and space-varying `h_sink(1:n) >= 0`, `qvol(1:n)`, and time-varying `t_f` passed per step;
- Variable `dt` and variable `theta` per step, non-uniform grids `dx(1:n)` with bitwise `g_e(i) == g_w(i+1)`,
  and independent insulated/Dirichlet boundary conditions at both ends;
- Variable-`dt` Kahan energy audit with a frozen a-priori rounding bound (`12.5 + sum_k [6.5 + (12.25 - 1.25*theta_k)*L_k]`),
  verified on a 216-case grid (`|R|/bound <= 1.50e-2`, bitwise oracle parity) and quad-precision checks;
- Run both V1 and V2 Track 1 test suites with `make test` and `make test-debug` (0 warnings, all checks pass,
  including 40,000-sample exception sweep with 0 FPE traps and V1 output bit-identical to `v1.0`).
- **Not verified / limitations (Track 1):** constant wall `k`, `rho`, `cp`, `delta`, `perimeter`; no wet/dry quench
  switching law (handled in Track 2); no validation against experimental data.

## AI assistance and verification

The design decisions, acceptance criteria and review gates of this project were set and reviewed by the author (Kamal Harahshah).
The code was written with AI coding assistants (Claude Code, Anthropic) under that review.
Acceptance criteria were fixed before test runs; every later change of a criterion is disclosed (see LEARNING_LOG.md and docs/test_catalogue.md).
All numbers quoted in the documentation are reproducible with `make test` and `make test-debug`.
