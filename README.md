# Reflood Thermal-Hydraulics Solver (Fortran)

Modular Fortran code for reflood heat transfer, built in versions V1–V5
(see `PROMPT.md` for the roadmap). Motivation: develop and demonstrate
model-development skills (closure models added as modules to an existing
solver, as in TRACE) relevant to droplet behaviour in PWR reflood.

**Status:** V1 implemented and verified against analytical solutions (see below, awaiting owner review). V2-V5 not started. No experimental validation yet.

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
make          # release build (-O2, strict warnings, -std=f2018)
make run      # build and run
make test     # build and run all tests in tests/
make debug    # clean + build with -fcheck=all, backtrace, FPE traps
make clean    # remove build/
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

Verification (all pass, `make test`): transient slab vs the classical series
(error <= 3e-6), steady cylinder with generation (2e-5), spatial order 2.00,
temporal order 1 / 1 / 2, energy balance closed to ~1e-12, explicit stability
limit reproduced. This is *verification* only; no validation against data.

## Layout

`src/` Fortran modules · `tests/` verification and regression tests ·
`cases/` input files · `data/` public experimental data (with sources) ·
`scripts/` Python plotting/Monte Carlo · `docs/model.md` equations, sources,
assumptions · `learning/` exercises · `LEARNING_LOG.md` session record.

## Assumptions and limitations

V1: constant properties, uniform source, fixed h and T_inf, uniform grid, no cladding/gap. Cylinder transient not compared to a Bessel-series solution.
