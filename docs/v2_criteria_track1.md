# V2 Track 1 Pre-Registered Verification Criteria

Status: **PRE-REGISTERED AND FROZEN BEFORE TRACK 1 CODE EXISTS.**
Target modules: `src/fin1d.f90`, `src/fin1d_audit.f90` (test driver: `tests/test_fin1d.f90`).
Compiler rules: `-std=f2018 -ffp-contract=off -Wall -Wextra -pedantic -Wconversion -Wimplicit-interface` (and `-fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow` under `make test-debug`).

---

## Q1: Analytical Reductions

### Q1a-1: Steady Fin (Dirichlet Left, Insulated Right, Zero Source, Constant Sink)

#### Derivation
For steady conduction (`dT/dt = 0`, `q''' = 0`) with constant `k, delta, h > 0` and uniform width/perimeter:
    k * delta * d^2T/dx^2 - h * (T - T_f) = 0,   0 < x < L
Setting `Theta(x) = T(x) - T_f` and `m = sqrt(h / (k * delta))` [m^-1]:
    Theta''(x) - m^2 Theta(x) = 0,   Theta(0) = T_L - T_f,   Theta'(L) = 0.
The general solution is `Theta(x) = A cosh(m(L - x)) + B sinh(m(L - x))`. Applying `Theta'(L) = -m B = 0` yields `B = 0`, and `Theta(0) = A cosh(mL) = T_L - T_f` gives:
    T(x) = T_f + (T_L - T_f) * cosh(m*(L - x)) / cosh(m*L).

On a uniform cell-centred finite-volume grid of `n` cells (`dx = L/n`, `x_i = (i - 0.5)*dx`) with half-cell left Dirichlet conductance `2 k P_w delta / dx` and right adiabatic face, the discrete interior scheme satisfies:
    -(Theta_{i-1} - 2 Theta_i + Theta_{i+1}) + (m * dx)^2 Theta_i = 0,
whose exact discrete mode is `cosh(mu * (L - x_i))` with `2 sinh(mu * dx / 2) = m * dx`, so `mu = m * (1 - (m*dx)^2/24 + ...)`. At `i = 1`, the half-cell ghost relation `Theta_0 + Theta_1 = 2 Theta(0)` introduces an `O(dx^2)` boundary truncation error `((m*dx)^2 / 8) * (T_L - T_f)`. Thus global convergence order is strictly **2** in `dx`.

#### Test Parameters and Criteria
- Parameters: `L = 1.0` m, `k = 20.0` W/(m*K), `delta = 1.0e-3` m, `P_w = 1.0` m, `rho = 8100.0` kg/m^3, `cp = 500.0` J/(kg*K), `h = 0.08` W/(m^2*K) (`m = 2.0` m^-1, `m*L = 2.0`), `T_L = 500.0` K, `T_f = 300.0` K, `T_init = 300.0` K.
- Steady solve via one backward-Euler step `theta = 1.0`, `dt = 1.0e20` s (since `cap/dt ~ 4e-17` vs `g ~ 4000`).
- **Q1a-1a**: Uniform grid `n = 200`: `max_i |T_i - T(x_i)| / |T_L - T_f| < 1.0e-4` (expected analytical discretisation error `~1.3e-5`, margin `~8x`).
- **Q1a-1b**: Uniform spatial order on `n in {25, 50, 100, 200}` (finest pair `100 -> 200`): `1.90 < p < 2.10`.
- **Q1a-1c**: Smoothly stretched grid `x_{j+1/2} = L * (exp(1.5*j/n) - 1) / (exp(1.5) - 1)`, `n = 200`: `max_i |T_i - T(x_i)| / |T_L - T_f| < 2.0e-4`, and finest-pair spatial order `1.85 < p < 2.15`.

### Q1a-2: Steady Fin (Dirichlet Both Ends, Zero Source, Constant Sink)

#### Derivation
With `Theta(0) = Theta_L = T_L - T_f` and `Theta(L) = Theta_R = T_R - T_f`, writing `Theta(x) = C_1 sinh(m*(L - x)) + C_2 sinh(m*x)` and evaluating at `x = 0` and `x = L` gives `C_1 = Theta_L / sinh(mL)` and `C_2 = Theta_R / sinh(mL)`:
    T(x) = T_f + [ (T_L - T_f)*sinh(m*(L - x)) + (T_R - T_f)*sinh(m*x) ] / sinh(m*L).

#### Test Parameters and Criteria
- Parameters as in Q1a-1, with `bc_left = fin_bc_dirichlet` (`T_L = 500.0` K) and `bc_right = fin_bc_dirichlet` (`T_R = 400.0` K).
- **Q1a-2a**: Uniform grid `n = 200`: `max_i |T_i - T(x_i)| / |T_L - T_f| < 1.0e-4`.
- **Q1a-2b**: Uniform spatial order on `n in {25, 50, 100, 200}`: `1.90 < p < 2.10`.

### Q1a-3: Steady Insulated Fin with Uniform Source and Constant Sink
- Derivation: with `dT/dx = 0` at both ends and uniform `T(x) = const`, flux divergence vanishes identically, leaving `h * (T - T_f) = q''' * delta`, hence `T_exact = T_f + q''' * delta / h`.
- Parameters: `L = 1.0`, `k = 20.0`, `delta = 1.0e-3`, `h = 500.0`, `q''' = 1.0e8` W/m^3, `T_f = 300.0` K (`T_exact = 500.0` K), `n = 50` (both uniform and stretched grids), `theta = 1.0`, `dt = 1.0e20` s.
- **Q1a-3**: `max_i |T_i - T_exact| <= 100 * eps * T_exact`.

### Q1b: Exact Discrete Cosine Eigenmode with Constant Sink (Insulated Ends)

#### Derivation of Exact Discrete Eigenmode
On a uniform grid of `n = 50` cells with insulated ends (`g_bl = g_br = 0`), `q''' = 0`, constant `T_f = 300.0` K and constant `h = 500.0` W/(m^2*K) (`k = 20, rho = 8100, cp = 500, delta = 1e-3, L = 1.0`), let `v_i = cos(p * pi * (i - 0.5) / n)` for mode `p in {1, 3}`.
Because `v_0 = cos(-p*pi/(2n)) = v_1` and `v_{n+1} = v_n`, `(G v)_i = (4 k P_w delta / dx * sin^2(p*pi/(2n)) + h P_w dx) v_i` for ALL `i = 1..n`. Dividing by `C_i = rho*cp*P_w*delta*dx`:
    lambda_{d,p} = (4 * k / (rho * cp * dx^2)) * sin^2(p * pi / (2*n)) + h / (rho * cp * delta).
Starting from `T_i^0 = T_f + A * v_i` (`A = 100.0` K), advancing `N` steps with `(dt_k, theta_k)` yields the exact discrete solution:
    T_i^N = T_f + A * ( prod_{k=1}^N (1 - (1 - theta_k)*lambda_{d,p}*dt_k) / (1 + theta_k*lambda_{d,p}*dt_k) ) * v_i.

#### Rounding-Operation-Count Tolerance Derivation (analogous to V1 "The constant 20")
Under the first-order IEEE rounding model `fl(x o y) = (x o y)(1 + e)`, `|e| <= u = eps/2` (`REFERENCE NEEDED`) and stability `(1 - theta_k) * L_k <= 2` (`L_k = lambda_G * dt_k`, giving `L_k <= 2 + 2*theta_k*L_k` and `(1 - theta_k)*L_k <= 2 + theta_k*L_k`):
- Column-sum defect of `(lo, di, up)`: `|delta_j| <= u * (2*cap_j/dt_k + 5*theta_k*G_jj)` -> `dt_k * sum_j |delta_j T'_j| <= (2 + 5*theta_k*L_k) * u * S_max`.
- RHS assembly defect `beta_i`: counting `qv`, `gs*t_f`, `s_loc - gdiag*T`, `g_w*T_{i-1}`, `g_e*T_{i+1}`, and `(cap/dt)*T + (1-theta)*lexp + theta*s_loc` gives per-step error `<= [4 + 18*(1-theta_k)*L_k + 6*(1-theta_k)*L_k + 3.5*theta_k*L_k] * u * S_max <= (52 + 27.5*theta_k*L_k) * u * S_max`.
- Thomas solve backward error (`c_b = 7u`, `REFERENCE NEEDED`): `<= (7 + 7*theta_k*L_k) * u * S_max`.
- Total per-step backward residual in max-norm (`||e_{k+1}||_inf <= ||e_k||_inf + dt_k max_i |rho_tot,i|/cap_i` under M-matrix stability):
  `<= (61 + 39.5 * theta_k * L_k) * u * T_max = (30.5 + 19.75 * theta_k * L_k) * eps * T_max`.
- Evaluating the reference `T_f + A * prod g_k * v_i` adds `~4 * N * eps * T_max`.
- Choosing pre-registered `c_b = 35` gives `35 * (2 + theta_k * L_k) = (70 + 35 * theta_k * L_k) * eps * T_max` (margin `>= 70 / 30.5 = 2.29x` over the counted worst case):
    **Criterion Q1b**: `max_i |T_i^N - T_{exact,i}^N| <= ( sum_{k=1}^N 35*(2 + theta_k*L_k) + 4*N + 10 ) * eps * T_max`, with `T_max = T_f + A`.
- Cases tested (`N = 100` steps each):
  - Fixed `(theta, L)` for mode `p = 1`: `(0.0, 1.5)`, `(0.5, 0.2)`, `(0.5, 3.8)`, `(1.0, 0.1)`, `(1.0, 100.0)`;
  - Mode `p = 3` at `(0.5, 3.8)`;
  - Variable `dt` and variable `theta` (alternating `theta_k = 0.5, 1.0` and `L_k = 0.5, 3.0`) on mode `p = 1`.

---

## Q2: Global Energy Audit and Frozen A-Priori Rounding Bound

### Exact Residual Identity
Define:
- `dE = ksum_i cap_i * (T_i(N) - T_i(0))`
- `Q_gen = ksum_k (dt_k * ksum_i qvol_i^(k) * vol_i)`
- `Q_gen_abs = ksum_k (dt_k * ksum_i |qvol_i^(k)| * vol_i)`
- `Q_loss = ksum_k (dt_k * ksum_m loss_term_m^(k))`
- `R = dE - (Q_gen - Q_loss)`
- `T_ref^(k) = max(|T_f^(k)|, [bc_L=dir]|T_L|, [bc_R=dir]|T_R|)`
- `S_fp = max_{k=0..N} sum_i cap_i * max(|T_i^(k)|, T_ref^(k))`
- `S_phys = max(|dE|, |Q_gen|, Q_gen_abs, |Q_loss|)`
- `S = max(S_fp, S_phys)`
- `L_k = lambda_G^(k) * dt_k`, where `lambda_G^(k) = max_i 2 * (g_e(i) + g_w(i) + gs_i^(k) + gb_i) / cap_i`.

At each step `k`, exact algebra gives `R_k = dt_k * (-sum_j delta_j T'_j + sum_i beta_i + sum_i rho_i)` plus step-bookkeeping errors.

### Line-by-Line Rounding Count (units of `eps * S`, `u = eps/2`)
1. **Matrix column-sum defect `delta_j`**:
   - `cap_j/dt_k`: `2u` (division + final add) -> `1.0 * eps * S`.
   - Each conductance entry (`g_e, g_w, gs, g_bl, g_br`) inside `gdiag` (`(g_e+g_w)+gs` + boundary additions) enters with at most `4u` in `di` + `1u` in `lo/up` = `5u * theta_k * G_jj <= 2.5u * theta_k * L_k * cap_j` -> `1.25 * theta_k * L_k * eps * S`.
   - Subtotal (`delta`): `1.0 + 1.25 * theta_k * L_k`.
2. **RHS assembly defect `beta_i`**:
   - `(cap_i/dt_k) * T_i` with outer additions: `4u` -> `2.0 * eps * S`.
   - `G_ii * T_i` and `g_e, g_w` couplings in `(1 - theta_k) * lexp`: max `11u` on `G_ii|T_i|`, `7u` on `g_w|T_{i-1}|` + `6u` on `g_e|T_{i+1}|`, paired across faces using `g_e(i) == g_w(i+1)` bitwise -> `18u * (1 - theta_k) * sum_i G_ii |T_i| <= 9u * (1 - theta_k) * L_k * S = 4.5 * (1 - theta_k) * L_k * eps * S`.
   - Sink/boundary temperatures `gs_i |T_f| + gb_L |T_L| + gb_R |T_R| <= G_ii T_ref^(k)`: roundings are `12u` in `(1 - theta_k)*lexp` and `7u` in `theta_k*s_loc` -> `(12 - 5*theta_k) * u * (0.5 * L_k * S) = (3.0 - 1.25 * theta_k) * L_k * eps * S`.
   - Source term `|qvol_i * vol_i|` in `(1 - theta_k)*lexp + theta_k*s_loc`: max `11u` (at `theta_k = 0`) summed over all `N` steps gives `<= 11u * Q_gen_abs <= 5.5 * eps * S` (run-independent).
   - Subtotal (`beta`): `2.0 + (7.5 - 5.75 * theta_k) * L_k` per step, plus `5.5` run-independent.
3. **Thomas backward error `rho_i`** (`c_b = 7u`, `REFERENCE NEEDED`):
   - `dt_k * sum_i |rho_i| <= 3.5 * (1.0 + theta_k * L_k) * eps * S`.
4. **Bookkeeping (`Q_gen`, `Q_loss`, `dE`)**:
   - `Q_gen = ksum_k(dt_k * ksum_i(qv_i))`: `1u` (`qv`) + `2u` (`ksum`) + `1u` (`dt*`) + `2u` (`kadd`) = `6u * Q_gen_abs <= 3.0 * eps * S` (run-independent, valid for all `n >= 1` because Kahan `ksum` removes V1's `0.5*n` recursive-sum term).
   - `Q_loss = ksum_k(dt_k * ksum_m(gs_m * (theta_k*T'_m + (1-theta_k)*T_m - T_ref_m)))`: worst-case per-term roundings inside product (`5u*theta_k |T'| + 6u*(1-theta_k)|T| + 3u*|T_ref|`) plus `5u` (`ksum` + `dt*` + `kadd`) = `[10u*theta_k |T'| + 11u*(1-theta_k)|T| + 8u*T_ref]` summed with `G_ii <= 0.5*lambda_G*cap_i`: `<= (4.75 - 0.25*theta_k) * L_k * eps * S` per step.
   - `dE = ksum_i cap_i * (T_i(N) - T_i(0))`: `4u * sum_i cap_i * (|T_i(N)| + |T_i(0)|) <= 8u * S = 4.0 * eps * S` (run-independent).

### Frozen Energy Bound Formula (Track 1)
Summing all terms (valid for ALL `n >= 1`, ALL `theta_k in [0, 1]`, ALL `dt_k > 0`, uniform or non-uniform grid, IEEE double round-to-nearest, `-ffp-contract=off`):
    **bound = eps * S * { sum_{k=1}^N [ 6.5 + (12.25 - 1.25 * theta_k) * L_k ] + 12.5 }**

### Q2 Acceptance Criteria
- **Q2a (216-case frozen grid)**:
  All combinations of:
  - 2 grids (`n = 30`: uniform `L = 1.0`, stretched `x_{j+1/2} = (exp(1.5*j/n)-1)/(exp(1.5)-1)`);
  - 3 BC pairs `(ins/ins, dir/ins, dir/dir)` with `T_L = 500` K, `T_R = 400` K;
  - 3 `theta` schedules (`theta = 0.0` [when stable], `theta = 0.5`, alternating `0.5 / 1.0` per step);
  - 2 variable-`dt` schedules (`dt_k = dt_base * (0.7 + 0.6*mod(k,3)/2)`, at low stiffness `L ~ 0.1` and high stiffness `L ~ 1.5` for `theta=0` or `L ~ 50` for `theta>=0.5`);
  - 3 physics regimes: (1) smooth space-time `h_sink(x,t)`, `t_f(t)`, `qvol(x,t)`; (2) moving steep front in `h_sink` (`h = 5e5` behind front, `30` ahead); (3) heating from high `t_f = 900` K (`t_f > max T`) with sign-changing `qvol`;
  - 2 step counts `N in {60, 150}`.
  Criteria:
  - **Q2a-1**: ALL `216` runs satisfy `|R| / bound <= 1.0`.
  - **Q2a-2**: Library `fin1d_audit` matches an independent reference implementation of the bound/residual in `test_fin1d.f90` **bitwise** (`0` mismatches across all 216 runs).
- **Q2b (`n = 1` boundary audit)**: `6` variable-`dt` runs with `n = 1` covering all 3 BC pairs and `theta in {0.5, 1.0}` satisfy `|R| / bound <= 1.0`.
- **Q2c (Quad-precision audit verification)**: For `6` representative runs (`uniform`/`stretched` x `3` regimes), evaluate `R_qp` in IEEE binary128 (`selected_real_kind(33, 4931)`):
  - **Q2c-1**: `|R_dp - R_qp| / bound <= 1.0`;
  - **Q2c-2**: Last-step matrix residual in quad `max_i |rho_i| / (10 * eps * ((|A||T'|)_i + |b_i|)) <= 1.0`.
- **Q2d (4 Mutation Tests — MUST discriminate with `|R|/bound >= 100.0`)**:
  - **Q2-M1**: Wrong `theta` weight in step loss (`theta_w = theta +/- 0.5`) -> `|R| / bound >= 100.0`.
  - **Q2-M2**: Perturbed `h_sink` (`h_sink * (1 + 1e-4)` in solver, original `h_sink` in loss/audit) -> `|R| / bound >= 100.0`.
  - **Q2-M3**: Sink evaluated at wrong time level (`h_sink` at `t_k + theta*dt` in solver, `h_sink` at `t_k` shifted by `0.5*dt` in loss on oscillating `h_sink(t)`) -> `|R| / bound >= 100.0`.
  - **Q2-M4**: Wrong `dt` passed to audit (both `dt * (1 + 1e-4)` and constant `dt_0` during variable-`dt` run) -> `|R| / bound >= 100.0`.
- **Q2e (Bitwise conductance symmetry)**: `g_e(i) == g_w(i+1)` bitwise for all `i = 1..n-1` on both uniform and stretched grids (`0` violations).

---

## Q4: Space and Time Convergence on Smooth Problem with Time/Space-Varying Sink

### Manufactured Smooth Problem (MMS)
Domain `[0, L]` with `L = 1.0` m, `k = 1.0` W/(m*K), `rho = 1.0` kg/m^3, `cp = 1.0` J/(kg*K), `delta = 1.0` m, `P_w = 1.0` m (`alpha = 1.0` m^2/s), insulated at both ends (`bc_left = bc_right = fin_bc_insulated`).
Exact temperature:
    T_ex(x, t) = 300.0 + 100.0 * exp(-t) * cos(pi * x / L),
which satisfies `dT_ex/dx = 0` at `x = 0` and `x = L` identically.
Smooth time- and space-varying sink and coolant temperature:
    h(x, t) = 2.0 * (1.0 + 0.4 * sin(2 * pi * t)) * (1.0 + 0.5 * x / L),
    T_f(t)  = 280.0 + 40.0 * cos(pi * t).
Exact manufactured source at cell centre `x_i` and evaluation time `t`:
    q'''(x_i, t) = rho*cp * (-100*exp(-t)*cos(pi*x_i/L))
                 + k * (100*(pi/L)^2*exp(-t)*cos(pi*x_i/L))
                 + (h(x_i, t) / delta) * (T_ex(x_i, t) - T_f(t)).

### Pre-Registered Convergence Criteria
- **Q4-space-unif**: Crank-Nicolson (`theta = 0.5`), midpoint evaluation `t_k + 0.5*dt`, `dt = 5.0e-5` s, `t_end = 0.2` s, uniform `n in {20, 40, 80, 160}` vs cell-centre `T_ex(x_i, t_end)`: expected order 2 -> `1.90 < p < 2.10` (finest pair `80 -> 160`).
- **Q4-space-stretch**: Same as above on smoothly stretched grid `x_{j+1/2} = L * (exp(1.5*j/n) - 1)/(exp(1.5) - 1)`: expected order 2 -> `1.85 < p < 2.15`.
- **Q4-time-exp**: Fixed uniform `n = 40`, self-convergence vs `dt_ref = 1.0e-5` s at `t_end = 0.2` s, explicit `theta = 0.0`, stable `dt in {2.0e-4, 1.0e-4, 5.0e-5}`: expected order 1 -> `0.90 < p < 1.15`.
- **Q4-time-imp**: Fixed uniform `n = 40`, implicit `theta = 1.0`, `dt in {4.0e-3, 2.0e-3, 1.0e-3}` vs `dt_ref = 1.0e-5`: expected order 1 -> `0.90 < p < 1.15`.
- **Q4-time-cn**: Fixed uniform `n = 40`, Crank-Nicolson `theta = 0.5` (midpoint evaluation), `dt in {4.0e-3, 2.0e-3, 1.0e-3}` vs `dt_ref = 1.0e-5`: expected order 2 -> `1.90 < p < 2.10`.
- **Q4-time-var**: Fixed uniform `n = 40`, Crank-Nicolson `theta = 0.5` with **variable `dt`** alternating `(0.75*dt_bar, 1.25*dt_bar)` for `dt_bar in {4.0e-3, 2.0e-3, 1.0e-3}` vs `dt_ref = 1.0e-5`: expected order 2 -> `1.90 < p < 2.10`.

---

## Q5: Robustness, Input Validation, Magnitude Pre-Checks, and Randomised Sweep

- **Q5a (Input validation)**: Every invalid path and boundary on `fin_init`, `fin_step`, `fin_max_stable_dt`, `fin_max_monotone_dt`, `fin_lambda_g` (`n < 1`, `dx <= 0 / NaN / Inf`, `k/rho/cp/delta/perimeter <= 0 / NaN / Inf`, invalid `bc`, `NaN/Inf` `t_left/t_right` when Dirichlet, `NaN/Inf` `t_init`, uninitialised `fin_t`, array size mismatch `fin_err_size`, `dt <= 0 / NaN / Inf`, `theta` outside `[0, 1] / NaN`, `h_sink < 0 / NaN / Inf`, `NaN/Inf` `t_f` or `qvol`) returns the exact `fin_err_*` status code and leaves `fin%t` untouched.
- **Q5b (FP environment untouched)**: Across valid and overflow/underflow-rejected calls to **both** `fin_init` and `fin_step`, IEEE flags (`ieee_overflow`, `ieee_invalid`, `ieee_divide_by_zero`) remain clear and halting modes remain unchanged (`0` violations).
- **Q5c (Acceptance region)**: All combinations of `L, k, rho, cp, delta, perimeter in {1e-10, 1, 1e10}` (with `n in {1, 100}`, `h in {0, 1e-10, 1, 1e10}`, all 3 BC pairs) are accepted by `fin_init` and produce finite positive `cap`, `vol`, `area_lat`, and `g_e/g_w` (`0` violations).
- **Q5d (Frozen 40,000-sample randomised sweep)**:
  - Generator: Park-Miller LCG `state = mod(state * 16807_int64, 2147483647_int64)`.
  - Part 1 (`fin_init`): `20,000` samples, initial seed `54321_int64` (`10,000` wide exponents `[-300, 300]` + `10,000` mid exponents `[-80, 80]`), random `n in 1..20`, non-uniform `dx(1:n)`, random `k, rho, cp, delta, perimeter`, random BCs.
  - Part 2 (`fin_step`): `20,000` samples, initial seed `98765_int64` (`10,000` wide exponents `[-300, 300]` + `10,000` mid exponents `[-80, 80]`), valid baseline `fin` plus random `dt, theta, h_sink(1:n), t_f, qvol(1:n)`.
  - Criterion: under `-ffpe-trap=invalid,zero,overflow`, **0** FP exceptions occur; **0** violations (every accepted `fin` has finite `cap > 0, dx > 0, g_e/g_w > 0`; every accepted `fin_step` leaves finite `fin%t`, `q_gen_step`, `q_loss_step`, `q_gen_abs_step`; every rejected call returns `fin_err_range` and leaves `fin%t` bitwise unchanged).

---

## Q6: V1 Regression

- **Q6-1**: All `242` checks of V1 (`tests/test_conduction.f90`) pass with `0` compiler warnings in both `make test` and `make test-debug`.
- **Q6-2**: Printed output of `./build/test_conduction` in release mode matches `tail -n +9 reflood-fortran_reports/phase8_release_test.txt` with **empty `diff`** (bit-identical).
- **Q6-3**: `sha256sum src/analytical.f90` remains `5ce26b3d2fb3aadefe9086f2604d0dc10fbb9123ae368f62eb119d944c83a1d4`.

---

## References Marked REFERENCE NEEDED
1. First-order IEEE rounding model `fl(x o y) = (x o y)(1 + e)`, `|e| <= u`, and Kahan summation bound `2u + O(n u^2)`.
2. Backward stability of tridiagonal Thomas solve: `|dA| <= c_b |L||U|` with `c_b = 7u` (`2 + 2 + 3` roundings).
3. Gershgorin eigenvalue upper bound `lambda_max <= lambda_G` and M-matrix non-negativity.
4. `gfortran -O2 -ffp-contract=off` behaviour (no FMA contraction, no operation re-association).
