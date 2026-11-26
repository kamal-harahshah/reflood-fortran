# V2 Post-Audit Addendum: Audit Findings and Verification Criteria

> **STATUS: POST-AUDIT ADDENDUM (NOT PRE-REGISTERED BEFORE INITIAL V2 CODE).**
> This document was written, SHA-256-hashed, and committed on branch `v2-dev` **after** an independent
> audit of commit `a64fab3`, and **before** any audit code fix (`src/quench.f90`, `src/fin1d.f90`) or
> post-audit test (`tests/test_fin1d.f90`, `tests/test_quench.f90`) exists. No existing V1 or V2
> criterion or threshold is altered here.

---

## 1. Independent Audit Findings (Assessed at `a64fab3`)

1. **D1 (Partial initialisation crash hazard in `src/quench.f90`):** `quench_init` calls `fin_init(q%fin, ...)`
   at lines 69–70 before validating `x_seed in (0, length)` at line 74 and before allocating `q%h_sink`
   at line 82. A rejected `x_seed` leaves `q%fin%t` allocated and `q%h_sink` unallocated. Because
   `quench_step` (line 135) only checks `allocated(q%fin%t)`, calling `quench_step` on that rejected object
   attempts to index/assign unallocated `q%h_sink` (crashing under `-fcheck=all` / segfaulting).
2. **B (Lack of absolute front-position verification):** Existing Track 2 tests check only OLS velocity
   `quench_fit_speed` over windows `W_1`/`W_2`. A constant spatial offset bug inside `quench_front_position`
   would leave the slope unchanged and pass `Q3a`/`Q3b`/`Q3-ref` undetected.
3. **C (Untested non-unit `perimeter`):** Every Track 1 and Track 2 test in `a64fab3` passed
   `perimeter = 1.0_dp`, leaving extensive perimeter scaling of `area_lat`, `vol`, `cap`, `g_face`,
   `g_bl`/`g_br`, `fin_energy`, `q_gen_step`, and `q_loss_step` unexercised.
4. **Input validation gaps (`Q3e-val` and `Q5a`):**
   - `Q3e-val` omitted `NaN`/`+/-Inf` cases for `t_0`, `t_inf`, `h_fb`, `t_sat` (`Inf`), `x_seed <= 0`,
     `quench_step` `dt = 0 / NaN / +Inf / -Inf`, `theta`, `qvol`, and state-unchanged verification on failed
     `quench_init` / `quench_init_uniform`.
   - `Q5a` omitted `t_f = +/-Inf`, `qvol = NaN/-Inf`, explicit `dt = 0 / NaN`, `fin_lambda_g` validation,
     and state-unchanged verification on an **already-initialised** `fin_t` after failed `fin_init` /
     `fin_init_uniform` (both declare `intent(out) :: fin`, which deallocates prior state on entry in
     Fortran despite the state-preservation requirement in `docs/v2_criteria_track1.md:165`).
5. **Dimensionless grid interpretation (`Bi` vs `Phi`) and `theta` scope:**
   - Because Track 2 scales cell spacing by $\ell_{\text{fin}} = \sqrt{\lambda_s \delta / h_{fb}}$
     ($\Delta x / \ell_{\text{fin}} = 0.04$, $C_f = 0.10$), the normalised 1D Eq. (6) system depends
     only on $\Phi$, $\Delta x/\ell_{\text{fin}}$, and $C_f$. Therefore the 13 grid runs evaluate **4
     independent $\Phi$ values** ($\{2, 3, 5, 7\}$) rather than verifying genuine Biot-number physics.
   - Furthermore, **0 of the 13 runs** simultaneously satisfy both Yamanouchi assumptions (thin-wall
     1D lumped condition $\text{Bi} \ll 1$ AND Eq. (11) fitted $h_{fb}$ range yielding
     $\text{Bi} \in [9.39, 54.22]$).
   - `quench_step` accepts any `theta in [0, 1]`, whereas the pre-registered monotonicity and
     discretisation-order justification in `docs/v2_criteria_track2.md:11-25` holds strictly for `theta = 1`.

---

## 2. Post-Audit Verification Criteria (Fixed Thresholds Before Code/Tests Exist)

### A1 (D1 Regression and Partial-Allocation Safety — `tests/test_quench.f90`)
Starting from an uninitialised `type(quench_t) :: q`, for each rejection reason applied via `quench_init` or
`quench_init_uniform`:
- `x_seed = 0.0`, `x_seed = -0.1`, `x_seed = length`, `x_seed = 1.5*length`, `x_seed = NaN`, `x_seed = +Inf`,
  `h_fb = -1.0`, `t_sat = NaN`, `t_0 <= t_sat`, `t_inf <= t_0`, `n = 0`, `k = -1.0`, and `fin_err_range`
  overflow (`length = 1.0e308, n = 1`):
1. The init call returns a non-ok status code (`/= quench_ok`).
2. Calling `quench_step(q, 0.01_dp, 1.0_dp, qv, qg, ql, qga, status=st_step)` on that **same object**
   (plus `dt = -0.01` and `dt = NaN` after `x_seed` rejections) returns `st_step == quench_err_uninit`
   without crashing under release or `-fcheck=all -ffpe-trap=invalid,zero,overflow`, and
   `quench_front_position(q, xf, found)` returns `found == .false.`.
3. `quench_step` on a fresh uninitialised `q` returns `quench_err_uninit`, and on a valid `q` with
   `dt in {0.0, -0.01, NaN, +Inf}` returns `fin_err_dt` with `q%fin%t` bitwise unchanged.

### A2 (B: Absolute Quench-Front Position and Interpolation — `tests/test_quench.f90`)

#### Derivation of Exact Travelling-Wave Initial Condition and Position Bound (`A2a`)
To measure absolute front position without the discontinuous step-IC startup offset, initialise `q%fin%t`
using the exact steady moving-frame solution $T_{\text{wave}}(z)$ of Yamanouchi Eq. (6) with
$z = x - x_{\text{seed}}$:
$$T_{\text{wave}}(z) = \begin{cases}
T_{\text{sat}} + (T_0 - T_{\text{sat}}) \exp\!\left(\dfrac{z}{\ell_{\text{wet}}}\right), & z \le 0, \\
T_\infty - (T_\infty - T_0) \exp\!\left(-\dfrac{z}{\ell_{\text{dry}}}\right), & z > 0.
\end{cases}$$
At $z = 0$, $T_{\text{wave}}(0^-) = T_{\text{wave}}(0^+) = T_0$, and since
$\ell_{\text{dry}} / \ell_{\text{wet}} = \sqrt{\Phi(\Phi+1)} / \sqrt{1 + 1/\Phi} = \Phi = (T_\infty - T_0)/(T_0 - T_{\text{sat}})$,
both slopes equal $(T_0 - T_{\text{sat}})/\ell_{\text{wet}}$ identically.
With left margin $x_{\text{seed}} = 8\,\ell_{\text{wet}}$ and total domain $L = x_{\text{seed}} + 14\,\ell_{\text{dry}}$
(front sampled only up to $x_{\text{seed}} + 6\,\ell_{\text{dry}}$, preserving $\ge 8\,\ell_{\text{dry}}$ dry margin),
finite-domain boundary leakage is $< e^{-8} \approx 3.35 \times 10^{-4}$.

For uniform resolution $\Delta x / \ell_{\text{fin}} = 0.04$, fixed front Courant number $C_f = u_{\text{an}} \Delta t / \Delta x = 0.10$,
and backward Euler ($\theta = 1$), `docs/v2_criteria_track2.md:20-25` establishes an $O(\Delta x)$ velocity error
budget $\le 2.5\%$ (`0.025`). Adding $\le 0.5\,\Delta x$ for discrete wet/dry cell-switching quantisation and
$\le 1.0\,\Delta x$ for continuous-to-cell-centre projection of the initial kink yields the pre-set tolerance:
$$|x_{f,\text{num}}(t_m) - (x_{\text{seed}} + u_{\text{an}} t_m)| \le 0.025 \cdot (u_{\text{an}} t_m) + 1.5\,\Delta x.$$
Discretisation error is $O(\Delta x^1)$, so refining $\Delta x / \ell_{\text{fin}} \in \{0.16, 0.08, 0.04\}$ at fixed $C_f = 0.10$
must decrease $|x_f(t_m) - (x_{\text{seed}} + u_{\text{an}} t_m)|$ monotonically.

#### Criteria `A2`
- **A2a (Absolute front position at fixed step counts):** Across 4 cases (`Phi in {2.0, 3.0, 5.0}` at
  `G_H = 6.0 kg/hr`, plus `Bi = 0.05, Phi = 3.0`) evaluated at 3 fixed times $t_m = k_m \Delta t$ with
  $k_m = \text{nint}(c_m \ell_{\text{dry}} / (u_{\text{an}} \Delta t))$ for $c_m \in \{2.0, 4.0, 6.0\}$ (12 checks):
  `|xf_num(t_m) - (x_seed + u_an*t_m)| / (0.025*u_an*t_m + 1.5*dx) <= 1.0`.
- **A2-ref (Monotone spatial refinement of absolute position):** For `(Phi = 3.0, G_H = 6.0 kg/hr)` at
  $c = 4.0$ across $\Delta x/\ell_{\text{fin}} \in \{0.16, 0.08, 0.04\}$ ($C_f = 0.10$), absolute position error
  decreases monotonically: `e_abs(0.16) > e_abs(0.08) > e_abs(0.04)`.
- **A2b (Unit test of `quench_front_position` on hand-computed profiles):** 3 profiles (`T_0 = 150.0` K):
  1. Uniform grid (`n=6, dx=1.0`), `t = [100, 120, 140, 180, 190, 200]`: exact crossing `x_exact = 2.75`.
  2. Non-uniform grid (`n=4, dx=[0.5, 1.0, 2.0, 0.5]`), `t = [100, 130, 190, 200]`: exact crossing `x_exact = 1.5`.
  3. Exact cell-centre hit (`n=5, dx=1.0`), `t = [100, 120, 150, 200, 220]`: exact `x_exact = 2.5`.
  Criterion: `found` and `|xf - x_exact| / (10.0 * eps * max(1.0_dp, x_exact)) <= 1.0`.
- **Required Mutation `M-A2`:** Shifting `quench_front_position` in a scratch copy by one cell (`x_cell(i+1)`
  instead of `x_cell(i)`) must be detected by `A2b` with ratio `>= 100.0` (expected `~4.5e13`).

### A3 (C: Non-Unit Perimeter Verification — `tests/test_fin1d.f90` and `tests/test_quench.f90`)

#### Analytical Extensive Energy Derivation
For Track 1 steady Q1a-1 (`dir/ins`, $T_f = 300$, $T_L = 500$, $m = \sqrt{h/(k\delta)}$), integrating
$T(x) = T_f + (T_L - T_f)\frac{\cosh(m(L-x))}{\cosh(mL)}$ over $[0, L]$ gives exact stored thermal energy:
$$E_{\text{exact}}(P_w) = P_w \rho c_p \delta \left[ L T_f + (T_L - T_f)\frac{\tanh(mL)}{m} \right].$$
For steady Q1a-3 (`ins/ins` + uniform source $q'''$ initialised at $T_{\text{ex}} = T_f + q''' \delta / h$),
in one step $\Delta t$:
$$Q_{\text{exact}}(P_w) = \Delta t\, P_w \delta L q''', \qquad q_{\text{gen,step}} = q_{\text{loss,step}} = Q_{\text{exact}}(P_w).$$
For Track 2 active quench propagation, $T(x)$ and front speed $u$ are invariant to $P_w$, while
`fin_energy(q%fin)` and cumulative `Q_loss` scale strictly linearly with $P_w$.

#### Criteria `A3` (`perimeter in {0.5_dp, 2.0_dp, 7.3_dp}`)
- **A3a (`tests/test_fin1d.f90`):** For each `P_w in {0.5, 2.0, 7.3}`:
  - Q1a-1 (`dir/ins`, `n=200`): `max_i |T_i - Tex_i|/|T_L - T_f| < 1.0e-4` AND extensive stored energy
    `|fin_energy(fin) - E_exact(P_w)| / E_exact(P_w) < 1.0e-4`.
  - Q1a-2 (`dir/dir`, `n=200`): `max_i |T_i - Tex_i|/|T_L - T_f| < 1.0e-4`.
  - Q1a-3 (`ins/ins` + source, `n=50`, `dt=1.0`, from steady $T_{\text{ex}}$):
    `max|T - Tex|/(eps*Tex) <= 100.0`, `|q_gen_step - Q_ex(P_w)|/(eps*Q_ex(P_w)) <= 100.0`, and
    `|q_loss_step - Q_ex(P_w)|/(eps*Q_ex(P_w)) <= 100.0`.
- **A3b (`tests/test_quench.f90`):** For each `P_w in {0.5, 2.0, 7.3}` at `(Phi = 3.0, G_H = 6.0 kg/hr, dx/l_fin = 0.04, C_f = 0.10)`:
  `|u_num - u_Eq8|/u_Eq8 < 0.05`, `|u_W1 - u_W2|/u_W2 < 0.015`, `|R|/bound <= 1.0`,
  `|E(P_w)/(P_w * E(1)) - 1.0| <= 1.0e-12`, and `|Q_loss(P_w)/(P_w * Q_loss(1)) - 1.0| <= 1.0e-10`.
- **Required Mutations `M-A3` (tested on scratch copies):**
  1. Dropping `perimeter` globally in `fin_init` (`perimeter -> 1.0_dp`): detected by `A3a` (`E_exact`, `Q_ex`)
     and `A3b` (`E(P_w)`, `Q_loss(P_w)`) with margin `>= 100x`.
  2. Dropping `perimeter` selectively in `area_lat(i) = dx(i)`: detected by `A3a` steady temperature / `Q_ex`
     and `A3b` front speed & energy scaling with margin `>= 100x`.

### A4 (Completing `Q3e-val` and `Q5a` Input Validation and State Preservation)
- **A4-quench (`tests/test_quench.f90`):**
  - Rejections returning exact `quench_err_*` codes: `t_sat in {+Inf, -Inf}` (`quench_err_tsat`);
    `t_0 in {t_sat, NaN, +Inf, -Inf}` (`quench_err_t0`); `t_inf in {t_0, NaN, +Inf, -Inf}` (`quench_err_tinf`);
    `h_fb in {-1.0, NaN, +Inf, -Inf}` (`quench_err_hfb`); `x_seed in {0.0, -0.1, length, NaN, +Inf, -Inf}` (`quench_err_xseed`).
  - `quench_step` validation: `dt in {0.0, -0.01, NaN, +Inf, -Inf}` (`fin_err_dt`); `theta in {-0.1, 1.1, NaN}` (`fin_err_theta`);
    `qvol` bad element `{NaN, +Inf, -Inf}` (`fin_err_qvol`); wrong `size(qvol)` (`fin_err_size`) — all leaving `q%fin%t` bitwise untouched.
  - Before/after state invariance on BOTH uninitialised AND already-initialised `q` when `quench_init` or
    `quench_init_uniform` fails across every rejection reason (`q%fin%t`, `q%h_sink`, scalars bitwise identical to saved copy).
- **A4-fin (`tests/test_fin1d.f90`):**
  - `fin_step` missing boundary/NaN/Inf cases: `t_f in {+Inf, -Inf}` (`fin_err_tf`), `qvol` `{NaN, -Inf}` (`fin_err_qvol`),
    explicit `dt in {0.0, NaN}` leaving `fin%t` untouched.
  - `fin_lambda_g` validation: uninitialised `fin` (`fin_err_uninit`), wrong `size(h_sink)` (`fin_err_size`),
    `h_sink in {-1.0, NaN, +Inf, -Inf}` (`fin_err_hsink`), overflow `fin_err_range`, and valid parity against
    `2.0 / fin_max_stable_dt(fin, h_sink, 0.0)` within `10.0 * eps`.
  - Before/after state invariance on BOTH uninitialised AND already-initialised `fin` across every rejection reason
    of `fin_init` and `fin_init_uniform` (`fin%t` bitwise identical to pre-call values, `fin%n` unchanged).

### A5 (Informational Only, No Pass/Fail — Fixed Physical `dx` Sweep vs `Bi`)
Run `(Phi = 3.0, T_inf = 573.15 K, SUS-27 wall baseline, C_f = 0.10, theta = 1)` at a **fixed physical mesh spacing**
`dx_phys = 1.0e-4 m` (`0.10 mm`, not scaled by $\ell_{\text{fin}}$) across `Bi in {0.05, 1.0, 9.39, 54.22}`
(`h_fb = Bi * k / delta`), with domain `n = max(20, ceiling((5*l_wet + 18*l_dry)/dx_phys))`, `L = n * dx_phys`,
and identical travel windows $W_1/W_2$.
- **Pre-run expected behaviour:** Since $\Delta x_{\text{phys}} / \ell_{\text{fin}} = (\Delta x_{\text{phys}}/\delta)\sqrt{\text{Bi}} = 0.1\sqrt{\text{Bi}}$
  grows from `0.0224` (`Bi = 0.05`) through `0.100` (`Bi = 1.0`) and `0.306` (`Bi = 9.39`) to `0.736` (`Bi = 54.22`),
  the discrete quench speed slows relative to Eq. (8) and $|u_{\text{num}} - u_{\text{an}}|/u_{\text{an}}$ grows
  monotonically with $\text{Bi}$ (predicted $\sim 0.3\%$ at $\text{Bi}=0.05$, $\sim 1.3\%$ at $\text{Bi}=1$,
  $\sim 4\text{--}8\%$ at $\text{Bi}=9.39$, and $\sim 10\text{--}25\%$ at $\text{Bi}=54.22$). This quantifies the
  physical Biot-number resolution sensitivity hidden by the $\ell_{\text{fin}}$-scaled 13-case grid.
