# Reflood Thermal-Hydraulics Solver (Fortran)

A verification-first 1D transient heat-conduction and quench-front solver written in modern Fortran (Fortran 2018 standard, `gfortran`). Version V1 solves 1D radial/planar transient conduction with an a-priori Kahan energy-balance audit; Version V2 adds a generic axial fin solver (`fin1d`) with variable time steps and grids, plus a conduction-controlled quench-front module implementing the Yamanouchi (1968) moving-front model. All checks verify the numerical solver against analytical solutions, manufactured solutions, and exact discrete identities rather than experimental data.

![V2 quench front](docs/figures/v2_quench_front.png)

## Physics and numerics overview

- **V1 — 1D transient conduction (`src/conduction.f90`, `src/energy_audit.f90`):** Solves $\rho c_p \frac{\partial T}{\partial t} = \frac{1}{r^m} \frac{\partial}{\partial r}\left(r^m k \frac{\partial T}{\partial r}\right) + q'''$ for a slab ($m = 0$) or cylindrical rod ($m = 1$) on a uniform cell-centred finite-volume grid, with an insulated centreline ($r = 0$) and convective cooling $-k \frac{\partial T}{\partial r} = h (T - T_\infty)$ at $r = R$ (including $h = 0$). Time integration uses the $\theta$-method ($\theta = 0$ explicit, $0.5$ Crank-Nicolson, $1$ backward Euler) solved via the Thomas tridiagonal algorithm, paired with an a-priori rounding-error bound $|R| \le \varepsilon S \{N[6.5 + (9.5 - \theta)L] + 0.5 n + 10\}$ on the Kahan-summed discrete energy residual $R = \Delta E - (Q_{\text{gen}} - Q_{\text{loss}})$.
- **V2 Track 1 — Generic 1D axial fin solver (`src/fin1d.f90`, `src/fin1d_audit.f90`):** Lifts V1's fixed-parameter limits by supporting arbitrary positive cell widths `dx(1:n)` with bitwise face-conductance symmetry `g_e(i) == g_w(i+1)`, independent insulated/Dirichlet end boundaries, time- and space-varying `h_sink(1:n) >= 0`, `qvol(1:n)`, `T_f(t)`, variable `dt` and `theta` per step, integer-exponent overflow/underflow pre-checks, and a variable-step Kahan energy audit.
- **V2 Track 2 — Yamanouchi (1968) quench front (`src/quench.f90`):** Layers Yamanouchi's two-region wet/dry switching law onto `fin1d`, solving $\gamma_s C_s \delta \frac{\partial T}{\partial t} = \lambda_s \delta \frac{\partial^2 T}{\partial x^2} - h(T)(T - T_{\text{sat}})$ with $h(T) = h_{fb}$ for $T \le T_0$ and $h(T) = 0$ for $T > T_0$ (using lagged previous-step cell temperatures $T_i^k$ and backward Euler $\theta = 1$ for an unconditionally monotone M-matrix step). Exact moving-frame analytical speeds (Eqs. 7-9) and front position interpolation are provided for verification.

## Repository layout

```text
.
├── .github/workflows/ci.yml   # GitHub Actions build and make test workflow
├── CITATION.cff               # Software citation metadata (version 2.0)
├── LEARNING_LOG.md            # Session log and disclosed criterion history
├── LICENSE                    # MIT License
├── Makefile                   # Release/debug builds, test targets, and quench demo
├── README.md                  # Project overview, verification summary, and build guide
├── cases/                     # V1 sample input decks (slab and cylinder)
├── data/                      # Reference data folder (public experimental data placeholder)
├── docs/                      # Derivations, frozen pre-reg criteria, catalogues, errata, figures
├── learning/                  # Placeholder (empty)
├── results/                   # Runtime CSV output directory (gitignored)
├── scripts/                   # Python plotting scripts for V1 and V2 figures
├── src/                       # Fortran modules and CLI drivers (reflood, reflood_quench)
├── tests/                     # Verification suites: test_conduction, test_fin1d, test_quench
└── tools/                     # Automated Markdown test-catalogue generators
```

## Requirements

- **Fortran compiler:** `gfortran` supporting `-std=f2018` (tested with GNU Fortran `15.2.0` on Ubuntu 26.04.1 LTS / WSL2)
- **Build tool:** GNU `make` (tested with `4.4.1`)
- **Optional (figures/catalogues only):** Python 3 with `numpy` and `matplotlib` (for `scripts/plot_v1.py`, `scripts/plot_v2.py`, and `tools/gen_catalogue*.py`)

## Build and run

```bash
# Release build (-O2 -ffp-contract=off -std=f2018 -Wall -Wextra -pedantic -Wconversion -Wimplicit-interface)
make clean && make

# Run full verification suite in release mode (V1 conduction + V2 fin1d + V2 quench)
make test

# Clean rebuild and run full verification suite with runtime & FPE checks
# (-O0 -g -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow)
make test-debug

# Build and run the V2 Yamanouchi quench demonstration driver (3 demos + 13 grid runs)
make quench && ./build/reflood_quench

# Run V1 sample cases (writes CSV files to results/)
./build/reflood cases/v1_slab_bi1.in
./build/reflood cases/v1_cyl_source.in

# Optional: verify V1 output bit-identity against the saved baseline
diff <(./build/test_conduction) <(tail -n +9 docs/reference_outputs/phase8_release_test.txt)
```

## Verification results

All tests below were executed in both release (`make test`) and debug (`make test-debug`, with `-fcheck=all` and FPE traps) on the current tree with `0` compiler warnings (`519` total checks: `479` `[PASS]` lines + `40` V1 energy-table rows; `0` failing). Exact details per family are in `docs/test_catalogue.md` and `docs/v2_test_catalogue.md`.

| Case | What it verifies | Reference (analytical / benchmark) | Metric | Result | Tolerance | Pass |
| --- | --- | --- | --- | --- | --- | --- |
| V1-a, V1-b (slab transient) | 1D slab conduction at Bi=1 and Bi=10 | Classical Fourier series (`src/analytical.f90`) | `max \|T - T_ex\|` | `7.93e-7` (Bi=1), `2.66e-6` (Bi=10) | `< 1e-5`, `< 1e-4` | PASS (2) |
| V1-c (cylinder steady) | Steady cylinder with internal heat source | Exact closed-form radial profile | Relative error | `2.02e-5` | `< 1e-4` | PASS (1) |
| V1-d, V1-e (convergence) | Spatial and temporal accuracy (explicit, implicit, CN) | Grid/step refinement ratios | Observed order `p` | `2.00` (space); `1.037..2.003` (time) | `1.8..2.3` (space/CN); `0.9..1.2` | PASS (4) |
| V1 E1/E2/E6 & E4 (energy audit) | Discrete conservation & 6 loss-weight mutants | A-priori Kahan rounding bound (`docs/model.md`) | `\|R\| / bound` | `0.0534` (runs), `>= 1.89e5` (mutants) | `<= 1` (runs), `>= 100` (mutants) | PASS (40) |
| V1 I1-I6 & S2/S4 | `h = 0` relaxation/modes ($J_0$), sharp explicit stability, conductance symmetry | Exact Bessel $J_0$ root, discrete modes, bitwise checks | Various (max root err, violations) | `7.51e-12` ($J_0$ root), `0` violations | `< 1e-9` root, `0` violations | PASS (43) |
| `fin1d` Q1a (steady fins) | Steady analytical profiles (dir/ins, dir/dir, ins+source; unif & stretched) | Exact fin analytical solutions | Relative error | `<= 1.24e-5` (dir/ins, dir/dir); `1.02` x `eps*Tex` (src) | `< 1e-4` (`< 2e-4` stretch); `<= 100*eps` | PASS (8) |
| `fin1d` Q4 (MMS convergence) | Manufactured-solution space & time orders (incl. variable `dt`) | Continuous MMS solution | Observed order `p` | `2.00` unif, `1.978` stretch; `0.998..2.004` time | `1.90..2.10` / `1.85..2.15` / `0.90..1.15` | PASS (6) |
| `fin1d` Q2a-Q2d (variable-`dt` audit) | 216-case energy audit, quad residual, backward error, 4 mutants | A-priori variable-`dt` bound (`docs/v2_criteria_track1.md`) | `\|R\| / bound` | `0.015` (runs); `>= 5.85e6` (mutants) | `<= 1` (runs); `>= 100` (mutants) | PASS (26) |
| `fin1d` Q5a-Q5d & A4-fin (robustness) | Validation status codes, FP env invariance, 40,000 random samples, state kept on failed init | IEEE-754 env & bitwise state comparisons | FPE traps / violations | `0` FPE traps, `0` violations | `0` traps / `0` violations | PASS (72) |
| `fin1d` A3a (post-audit perimeter) | Non-unit perimeter $P_w \in \lbrace 0.5, 2.0, 7.3 \rbrace$ on temperature, `E_exact(P_w)`, `q_gen`, `q_loss` | Analytical extensive fin expressions | Relative error | `<= 1.24e-5` (`T`), `<= 3.19e-6` (`E`), `<= 0.655` (`src`) | `< 1e-4`, `<= 100*eps` | PASS (18) |
| `quench` Q3a, Q3b (speed grid) | Front speed & window difference across 13 runs (4 independent $\Phi$ values) | Yamanouchi Eq. (8) closed-form velocity | `\|u_num - u_an\| / u_an` | `0.00582` (speed), `0.000415` (window) | `< 0.05`, `< 0.015` | PASS (26) |
| `quench` Q3-ref, Q3c, Q3d, Q3e | Spatial refinement order, `h_fb = 0` bitwise parity, moving energy audit, Eq. (7)/(9) | Eq. (7)/(8)/(9), Track 1 `fin1d`, frozen bound | Order / rel. err / `\|R\|/bound` | `p = 1.135..1.158`, `0` bit diffs, `\|R\|/bound = 0.0124` | `0.75..1.30`, `0`, `<= 1` | PASS (26) |
| `quench` A1, A2, A4-q (post-audit) | Rejection crash safety (D1), absolute front position `x_f(t)`, interpolation unit tests, NaN/Inf validation | Exact moving-wave $x_{\text{seed}} + u_{\text{an}} t$ & exact crossing profiles | Ratio to bound / violations | `0.238` (`A2a`), `0` (`A2b`), `0` crashes | `<= 1` (`0.025 u t + 1.5 dx`), `0` violations | PASS (66) |
| `quench` A3b (post-audit perimeter) | Non-unit perimeter scaling of speed, `E`, and `Q_loss` ($P_w \in \lbrace 0.5, 2.0, 7.3 \rbrace$) | Linear extensive scaling $E(P_w)/P_w = E(1)$ | Relative diff | `2.035e-12` (`E`, amended), `3.35e-11` (`Q_loss`) | `<= 1e-10` (amended post-result for `E`) | PASS (15) |
| Tag `v1.0` worktree check | Historical `v1.0` build & full V1 verification after rewrite | Clean build in detached `v1.0` worktree | Check pass count | `202` `[PASS]` + `40` energy rows = `242` | `0` failures (release & debug) | PASS (242) |

- **Disclosed post-result amendment (`docs/v2_audit_amendment_r1.md`):** On the initial run of post-audit check `A3b-scale E`, `P = 7.3` measured `2.035e-12` against the pre-set addendum bound `1.0e-12` (**FAILED**). Quad-precision (`real128`) runs reduced the residual by 18 orders of magnitude (`5.98e-30`) with zero switching differences (`switch_diffs = 0`), confirming IEEE-754 dry-region rounding noise. The `A3b-scale E` threshold was amended post-result to `1.0e-10` (matching sibling `A3b-scale Qloss`); perimeter-drop mutations remain detected at `>= 4.9e9 x` above the `1e-10` bound.
- **Informational Biot-number sweep (`A5`, no pass/fail):** With a fixed physical mesh `dx = 1.0e-4 m` at `Phi = 3.0`, `theta = 1`, `C_f = 0.10`, `u_num / u_an` drops from `0.99710` (`Bi = 0.05`, `dx/l_fin = 0.0224`, rel. err `0.29%`) through `0.98492` (`Bi = 1.00`, `0.1000`, `1.51%`) and `0.94083` (`Bi = 9.39`, `0.3064`, `5.92%`) to `0.83373` (`Bi = 54.22`, `0.7363`, `16.63%`), isolating mesh-resolution error vs `dx/l_fin`.

## Limitations and planned work

- **No experimental validation:** Only analytical, manufactured-solution, and discrete identity verification has been performed. Yamanouchi Figs. 9-11 and system codes (RELAP/TRACE) are not compared or digitised here.
- **Scope of the 13 quench grid runs:** Because Track 2 scales cell spacing by `l_fin`, the normalised 1D Eq. (6) system depends only on `Phi`, `dx/l_fin`, and `C_f`. The 13 grid runs therefore test only **4 independent `Phi` values** (`2, 3, 5, 7`) and are not a physical Biot-number sweep. **0 of 13 runs** simultaneously satisfy both Yamanouchi assumptions (thin-wall `Bi << 1` and fitted Eq. 11 `h_fb`, which gives `Bi in [9.39, 54.22]`). The solver verifies the 1D PDE (Eq. 6), not 2D radial conduction validity at high `Bi`.
- **`theta` scope in `quench_step`:** `quench_step` accepts any `theta in [0, 1]`, while the pre-registered monotonicity and $O(\Delta x)$ justification holds for `theta = 1` only.
- **V1 model limits:** Constant wall properties, uniform internal heat generation, no cladding/gap; transient cylinder with `h > 0` has no analytical reference; `rod_step` and `rod_max_stable_dt` lack the integer-exponent overflow pre-check used in `rod_init`.
- **Open references (`REFERENCE NEEDED`):** Explicit items noted in `docs/model.md`, `docs/v2_criteria_track1.md`, and `docs/v2_model.md` (including $1\text{ kcal}_{\text{IT}} = 4186.8\text{ J}$ and rounding-model coefficient citations).
- **Planned roadmap (not started):** V3 dispersed-flow vapour energy & droplet evaporation module; V4 spacer-grid droplet breakup closure; V5 comparison against public reflood experimental datasets (e.g. RBHT / FLECHT-SEASET) and Monte Carlo sensitivity analysis.

## Use of AI tools

This code was developed by Kamal Harahshah with substantial assistance from Anthropic's Claude (via Claude Code) for code generation, refactoring and review. All modelling choices, verification cases and acceptance decisions were made and checked by the author, and every stage was reviewed before being accepted. The verification results above were produced by running the code, not by the AI tool.

## Author and contact

- **Kamal Harahshah**
- GitHub: [https://github.com/kamal-harahshah](https://github.com/kamal-harahshah)

## License

MIT License — see [LICENSE](LICENSE).
