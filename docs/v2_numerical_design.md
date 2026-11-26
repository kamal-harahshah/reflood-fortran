# V2 Track 1 Numerical Design: 1D Fin-Type Conduction (`fin1d` and `fin1d_audit`)

## 1. Purpose and Scope

Track 1 provides a generic, verified 1D axial finite-volume transient heat-conduction solver (`src/fin1d.f90`) paired with a global Kahan energy-balance auditor (`src/fin1d_audit.f90`). It lifts every V1 architectural limit listed in `docs/model.md` ("V1 limits that V2 must lift") while keeping all V1 modules (`src/kinds.f90`, `src/analytical.f90`, `src/conduction.f90`, `src/energy_audit.f90`, `src/io.f90`, `src/main.f90`) and V1 tests untouched.

In Track 1, the cell-wise sink heat-transfer coefficient `h_sink(1:n) >= 0`, coolant temperature `t_f`, and volumetric heat source `qvol(1:n)` are caller-supplied inputs at each step. Physical wet/dry switching laws (Yamanouchi 1968 quench front) belong to Track 2 (`src/quench.f90`), which layers on top of `fin1d`.

## 2. Governing Equation and Spatial Discretisation

On an axial domain `[0, L]` partitioned into `n >= 1` control volumes of (possibly non-uniform) widths `dx(i) > 0` (`L = sum_{i=1}^n dx(i)`), with uniform wall thickness `delta > 0` [m], wetted perimeter factor `perimeter > 0` [m] (default `1.0` m for unit-width strip, or `pi*D` for a tube/rod sheath), and constant wall properties `k > 0`, `rho > 0`, `cp > 0`:

    rho * cp * delta * P_w * dx_i * dT_i/dt
        = [ k * delta * P_w * dT/dx ]_{x_{i-1/2}}^{x_{i+1/2}}
          - h_i(t) * P_w * dx_i * (T_i - T_f(t))
          + q'''_i(t) * delta * P_w * dx_i

Geometric and thermal cell quantities computed once in `fin_init`:
- Cell face positions: `x_f(0) = 0`, `x_f(i) = x_f(i-1) + dx(i)`, cell centres `x_cell(i) = x_f(i-1) + 0.5*dx(i)`.
- Lateral surface area: `area_lat(i) = perimeter * dx(i)` [m^2].
- Cell volume: `vol(i) = delta * area_lat(i)` [m^3].
- Cell heat capacity: `cap(i) = (rho * cp) * vol(i)` [J/K].
- Internal face conductances (`i = 1 .. n-1`): the distance between adjacent cell centres `x_cell(i)` and `x_cell(i+1)` is `0.5 * (dx(i) + dx(i+1))`, giving
  `g_face = (2.0 * k * perimeter * delta) / (dx(i) + dx(i+1))`.
  Both `g_e(i)` and `g_w(i+1)` are assigned the exact same stored value `g_face`, and `g_w(1) = 0`, `g_e(n) = 0`. Hence `g_e(i) == g_w(i+1)` **bitwise** on both uniform and non-uniform grids.

## 3. Axial Boundary Conditions

Both ends (`x = 0` and `x = L`) independently support two boundary condition types:
- `fin_bc_insulated = 0`: adiabatic end (`dT/dx = 0`), boundary conductance `g_bl = 0` (at `x = 0`) or `g_br = 0` (at `x = L`).
- `fin_bc_dirichlet = 1`: fixed boundary temperature (`T = t_left` at `x = 0` or `T = t_right` at `x = L`). Half-cell conduction from boundary face to cell centre (`distance = dx(1)/2` or `dx(n)/2`) gives:
  `g_bl = (2.0 * k * perimeter * delta) / dx(1)` (if left Dirichlet),
  `g_br = (2.0 * k * perimeter * delta) / dx(n)` (if right Dirichlet).

For `n = 1`, cell `1` carries both left and right axial boundary terms simultaneously.

## 4. Time Integration, Time Level of Sink/Coolant/Source, and Step Bookkeeping

Time integration uses the theta method (`0 <= theta <= 1`: `0` explicit forward Euler, `0.5` Crank-Nicolson, `1` backward Euler) with variable step size `dt > 0` and variable `theta` permitted on every call to `fin_step`.

### Time level within a theta step
For a step from `t_k` to `t_k + dt_k` with parameter `theta_k`:
- The solver treats `h_sink(1:n)`, `t_f`, and `qvol(1:n)` passed to `fin_step` as step-effective constants representing the interval `[t_k, t_k + dt_k]`.
- For smooth time-varying inputs `h(x, t)`, `T_f(t)`, `q'''(x, t)`, the caller evaluates them at the theta-weighted time level:
  `t_eval = t_k + theta_k * dt_k`.
  For Crank-Nicolson (`theta = 0.5`), this midpoint evaluation `t_k + 0.5*dt_k` preserves second-order `O(dt^2)` temporal accuracy. For explicit (`theta = 0`), `t_eval = t_k`; for backward Euler (`theta = 1`), `t_eval = t_{k+1}`.
- For piecewise-constant switching (Track 2 wet/dry front), the chosen switching time level (`t_k`, i.e., lagged previous-step temperature) is passed directly as a constant `h_sink` for that backward-Euler step and documented in `docs/v2_criteria_track2.md`.

### Discrete step equations (exact evaluation order)
For each cell `i = 1 .. n`:
1. `gs(i) = h_sink(i) * area_lat(i)`
2. `qv(i) = qvol(i) * vol(i)`
3. `gdiag(i) = (g_e(i) + g_w(i)) + gs(i)`; if `i == 1` and left Dirichlet, `gdiag(i) = gdiag(i) + g_bl`; if `i == n` and right Dirichlet, `gdiag(i) = gdiag(i) + g_br`.
4. `s_loc = qv(i) + gs(i) * t_f`; add `g_bl * t_left` if `i == 1` and left Dirichlet; add `g_br * t_right` if `i == n` and right Dirichlet.
5. `lexp = s_loc - gdiag(i) * t_old(i)`; if `i > 1`, `lexp = lexp + g_w(i) * t_old(i-1)`; if `i < n`, `lexp = lexp + g_e(i) * t_old(i+1)`.
6. Matrix & RHS:
   - `di(i) = cap(i) / dt + theta * gdiag(i)`
   - `lo(i) = -theta * g_w(i)`
   - `up(i) = -theta * g_e(i)`
   - `rhs(i) = (cap(i) / dt) * t_old(i) + (1.0 - theta) * lexp + theta * s_loc`
7. Solve the tridiagonal M-matrix system `(lo, di, up) * T_new = rhs` with the Thomas algorithm (no pivoting needed since `di(i) > 0`, `lo(i) <= 0`, `up(i) <= 0`, and `di(i) >= |lo(i)| + |up(i)|` with strict inequality whenever `cap(i)/dt + theta*(gs(i)+gb) > 0`).
8. Step energy totals using Kahan summation (`ksum` from `energy_audit`):
   - `q_gen_step = dt * ksum(qv)` [J]
   - `q_gen_abs_step = dt * ksum(abs(qv))` [J]
   - `loss_terms(1:n) = gs(i) * (theta * t_new(i) + (1.0 - theta) * t_old(i) - t_f)` plus boundary loss term(s) `g_bl * (theta*t_new(1) + (1.0 - theta)*t_old(1) - t_left)` (if left Dirichlet) and `g_br * (theta*t_new(n) + (1.0 - theta)*t_old(n) - t_right)` (if right Dirichlet).
   - `q_loss_step = dt * ksum(loss_terms)` [J].

## 5. Variable `dt` and Variable `theta` Stability & Monotonicity Limits

At step `k` with sink array `h_sink(1:n)`, let `G_ii^(k) = g_e(i) + g_w(i) + gs(i) + gb_i`, `d_max^(k) = max_i (G_ii^(k) / cap(i))`, and Gershgorin upper bound `lambda_G^(k) = 2 * d_max^(k)`:
- `fin_max_stable_dt(fin, h_sink, theta, status) = 2.0 / (lambda_G^(k) * (1.0 - 2.0*theta))` for `theta < 0.5`, else `huge(1.0_dp)`.
- `fin_max_monotone_dt(fin, h_sink, theta, status) = 1.0 / ((1.0 - theta) * d_max^(k))` when `(1.0 - theta) * d_max^(k) > tiny`, else `huge(1.0_dp)`.

## 6. Storage Layout and Public API (`src/fin1d.f90`, `src/fin1d_audit.f90`)

### `module fin1d` (`src/fin1d.f90`)
- Constants: `fin_bc_insulated = 0`, `fin_bc_dirichlet = 1`, status codes `fin_ok = 0` .. `fin_err_size = 18` (`fin_err_n=1`, `fin_err_dx=2`, `fin_err_k=3`, `fin_err_rho=4`, `fin_err_cp=5`, `fin_err_delta=6`, `fin_err_perim=7`, `fin_err_bc=8`, `fin_err_tb=9`, `fin_err_tinit=10`, `fin_err_range=11`, `fin_err_uninit=12`, `fin_err_dt=13`, `fin_err_theta=14`, `fin_err_hsink=15`, `fin_err_tf=16`, `fin_err_qvol=17`, `fin_err_size=18`).
- Type `fin_t`: stores `n`, scalar properties (`k, rho, cp, delta, perimeter, length`), BCs (`bc_left, bc_right, t_left, t_right, g_bl, g_br`), and allocatables `dx(:), x_face(:), x_cell(:), area_lat(:), vol(:), cap(:), g_w(:), g_e(:), t(:)`. Note `x_face(1:n)` stores right face coordinates `x_{i+1/2}` (with `x_{1/2} = 0`).
- Routines:
  - `fin_init(fin, n, dx, k, rho, cp, delta, perimeter, bc_left, t_left, bc_right, t_right, t_init, status)`
  - `fin_init_uniform(fin, n, length, k, rho, cp, delta, perimeter, bc_left, t_left, bc_right, t_right, t_init, status)`
  - `fin_step(fin, dt, theta, h_sink, t_f, qvol, q_gen_step, q_loss_step, q_gen_abs_step, status)`
  - `fin_energy(fin)` (Kahan-summed `sum_i cap_i T_i`)
  - `fin_lambda_g(fin, h_sink, lam, status)`
  - `fin_max_stable_dt(fin, h_sink, theta, status)`
  - `fin_max_monotone_dt(fin, h_sink, theta, status)`
  - `fin_status_text(code)`

### `module fin1d_audit` (`src/fin1d_audit.f90`)
- Type `fin_audit_t`: `nsteps`, `n`, `q_gen, c_gen`, `q_loss, c_loss`, `q_gen_abs, c_gen_abs`, `s_fp`, `sum_step_coeff`, `t0(:)`.
- Routines: `fin_audit_start(a, fin)`, `fin_audit_step(a, fin, dt, theta, h_sink, t_f, q_gen_step, q_loss_step, q_gen_abs_step)`, `fin_audit_result(a, fin, r, s, bound, ratio)`.
- Uses `kadd` and `ksum` from V1 `energy_audit`. Never touches the floating-point environment.

## 7. Integer-Exponent Magnitude Pre-Checks (No Global FP-Environment Modification)

Just as `derived_in_range` in V1 `conduction.f90`, `fin1d` validates magnitudes purely via integer arithmetic on `exponent(...)` **before** executing any floating-point arithmetic that could overflow or divide by zero, leaving IEEE exception flags and halting modes completely untouched:
- `fin_derived_in_range` (in `fin_init`): ensures `dx`, `area_lat`, `vol`, `cap`, `g_e`, `g_w`, `g_bl`, `g_br`, and `length` remain finite and normal (`> 0`).
- `fin_dt_in_range` (in `fin_max_stable_dt` / `fin_max_monotone_dt`): ensures `gs(i)`, `G_ii`, `d_max`, `lambda_G`, and returned `dtmax` do not overflow or divide by zero.
- `fin_step_in_range` (in `fin_step`): ensures `gs`, `qv`, `gdiag`, `s_loc`, `lexp`, `di`, `rhs`, Thomas intermediate `w/d/x`, `loss_rate`, `q_gen_step`, `q_loss_step`, and `q_gen_abs_step` cannot overflow (`<= 2^(maxexponent-3)`) and `w_i` cannot underflow to zero (rejecting with `fin_err_range` and leaving `fin%t` untouched).

## 8. How Each V1 Limit Is Lifted

| V1 limit (`docs/model.md#L141-L149`) | Where V1 had it | How V2 Track 1 (`fin1d` / `fin1d_audit`) lifts it |
| --- | --- | --- |
| `h` and `t_inf` fixed at `rod_init` | `rod%u`, `rod%g_b`, `rod%t_inf` stored once | `h_sink(1:n)` and `t_f` (plus `qvol(1:n)`) passed per step to `fin_step`; `gs`, `gdiag`, `s_loc`, `loss` assembled per step |
| Constant `dt` required by `audit_step` | `audit_step` calls `error stop` if `dt` changes | `fin_audit_step` accepts arbitrary `dt_k > 0` per step and accumulates `sum_k [6.5 + (12.25 - theta_k) * L_k]` |
| Constant coefficients in frozen bound | Single `L = lambda_G * dt` and single `t_inf` | Per-step `lambda_G^(k)`, `L_k`, `T_ref^(k)`, and `Q_gen_abs = sum_k dt_k sum_i \|qvol_i V_i\|` |
| Uniform grid only | `dr = radius/n`, `rod%dr` in `u` and `Ts` | Arbitrary `dx(1:n) > 0`; internal face conductance `2 k P_w delta / (dx_i + dx_{i+1})` preserves `g_e(i) == g_w(i+1)` bitwise |
| Single `theta` per run | `audit_start(a, rod, theta)` stored once | `theta` passed per step to `fin_step` and `fin_audit_step` |
| No magnitude pre-check in `rod_step` / `rod_max_stable_dt` | Only `rod_init` had `derived_in_range` | `fin_step_in_range` in `fin_step` and `fin_dt_in_range` in `fin_max_stable_dt` / `fin_max_monotone_dt` |
