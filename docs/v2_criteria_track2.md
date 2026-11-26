# V2 Track 2 Pre-Registered Verification Criteria

Status: **PRE-REGISTERED AND FROZEN BEFORE TRACK 2 CODE EXISTS.**
Target module: `src/quench.f90` (test driver: `tests/test_quench.f90`), layered directly on top of Track 1 `src/fin1d.f90` and `src/fin1d_audit.f90`.

---

## 1. Switching Time Level and Discretisation Error Analysis

### Time-level choice
At each step `k` ($t_k \to t_k + \Delta t$), `quench_step` sets the cell-wise sink coefficient from the **lagged previous-step temperature** `fin%t(i)`:
$$h_i^{(k)} = \begin{cases} h_{fb}, & T_i^k \le T_0 \\ 0, & T_i^k > T_0 \end{cases}$$
and advances one backward-Euler step ($\theta = 1.0$) via a single call to `fin_step`.

**Justification:**
1. Backward Euler ($\theta = 1$) guarantees an M-matrix step operator that is unconditionally monotone (`fin_max_monotone_dt = huge`), preventing spurious non-physical oscillations around the discontinuous jump in $h(T)$ at $T = T_0$.
2. Evaluating $h_i^{(k)}$ explicitly from $T^k$ requires exactly one linear tridiagonal solve per step (no nonlinear inner iteration) and keeps step-constant $h_i^{(k)}$ compatible with Track 1 `fin_audit_step`.
3. When $h_{fb} = 0$, $h_i^{(k)} = 0$ identically everywhere, ensuring exact equivalence with uncooled Track 1 `fin1d`.

### Honest Discretisation Order and Error Estimate (Derived Before Running)
With a uniform cell size $\Delta x$ and constant front Courant number $C_f = u_{\text{an}} \Delta t / \Delta x$:
1. **Discontinuous switch quadrature + cell offset:** cell $i$ stays dry until $T_i^k \le T_0$ and then activates $h_{fb}$ over the whole cell width $[x_{i-1/2}, x_{i+1/2}]$ (half-cell jump across the $[T''] = (T_0 - T_{\text{sat}})/\ell_{\text{fin}}^2$ kink).
2. **Temporal lag & backward-Euler truncation:** because $\Delta t = (C_f / u_{\text{an}}) \Delta x \propto \Delta x$, both the lagged switch delay ($\sim \frac{1}{2} u \Delta t = \frac{1}{2} C_f \Delta x$) and backward-Euler time truncation error scale as **$O(\Delta x^1)$**.
3. Therefore, under simultaneous refinement ($\Delta x \to 0$ at fixed $C_f$), the observed spatial convergence order of front velocity $u_{\text{num}}$ is **first order ($p \approx 1$)**, NOT second order.
4. At $\Delta x / \ell_{\text{fin}} = 0.04$ and $C_f = 0.10$, leading-order lag + step-jump + backward-Euler error is bounded analytically at $O(C_f \Delta x/\ell_{\text{fin}} + \Delta x/\ell_{\text{fin}}) \approx 0.4\text{--}2.5\%$. Pre-registering a **5.0%** relative-error bound provides a margin of $\sim 2\times$ over the analytical estimate without loosening to absorb a broken solver.

### Domain Sizing and Window Definition
For each dimensional case ($\ell_{\text{fin}} = \sqrt{\lambda_s \delta / h_{fb}}$, $\ell_{\text{wet}} = \ell_{\text{fin}}\sqrt{1 + 1/\Phi}$, $\ell_{\text{dry}} = \ell_{\text{fin}}\sqrt{\Phi(\Phi+1)}$):
- Initial condition: step profile $T(x, 0) = T_{\text{sat}}$ for $x \le x_{\text{seed}}$, $T(x, 0) = T_\infty$ for $x > x_{\text{seed}}$; Dirichlet boundaries $T(0) = T_{\text{sat}}$, $T(L) = T_\infty$.
- **Seed zone:** $x_{\text{seed}} = 5 \ell_{\text{wet}}$ (wet boundary loss $< e^{-5} \approx 0.67\%$).
- **Startup travel:** $d_{\text{wait}} = 8 \ell_{\text{dry}}$ (moving-frame continuous spectrum perturbation decays as $(d/\ell_{\text{dry}})^{-3/2} e^{-d/(4\ell_{\text{dry}})} \approx 0.6\%$ at $d = 8\ell_{\text{dry}}$).
- **Measurement region:** $W = 4 \ell_{\text{dry}}$, split into two consecutive windows:
  - $W_1$: $x_f \in [x_{\text{seed}} + 8\ell_{\text{dry}},\; x_{\text{seed}} + 10\ell_{\text{dry}}]$;
  - $W_2$: $x_f \in [x_{\text{seed}} + 10\ell_{\text{dry}},\; x_{\text{seed}} + 12\ell_{\text{dry}}]$;
  - Combined speed $u_{\text{num}}$: OLS slope of $(t_k, x_{f,k})$ over $x_f \in [x_{\text{seed}} + 8\ell_{\text{dry}},\; x_{\text{seed}} + 12\ell_{\text{dry}}]$.
- **Right dry margin:** $6 \ell_{\text{dry}}$ beyond the end of $W_2$ ($L = x_{\text{seed}} + 18 \ell_{\text{dry}}$, giving right-BC perturbation $< e^{-6} \approx 0.25\%$).

---

## Q3a: Front Speed vs Yamanouchi Eq. (8) Across Frozen 13-Case Dimensionless Grid

Wall baseline (Yamanouchi 1968 p. 8, SI via `4186.8 J/kcal`): $\gamma_s = 8100.0\text{ kg/m}^3$, $C_s = 502.416\text{ J/(kg}\cdot\text{K)}$, $\lambda_s = 23.26\text{ W/(m}\cdot\text{K)}$, $\delta = 1.0\times 10^{-3}\text{ m}$, $T_{\text{sat}} = 373.15\text{ K}$ ($100^\circ\text{C}$), $T_0 = 423.15\text{ K}$ ($150^\circ\text{C}$).
13 frozen cases:
- **Cases 1--12 (Yamanouchi empirical $G_H$ range):**
  - $\Phi \in \{2.0, 3.0, 5.0, 7.0\}$ ($T_\infty = 523.15, 573.15, 673.15, 773.15\text{ K}$, i.e. $250, 300, 400, 500^\circ\text{C}$) $\times$
  - $G_H \in \{1.8, 10.0, 60.0\}\text{ kg/hr}$ ($h_{fb} = 1.6282\times 10^5 G_H^{0.5}\text{ W/(m}^2\cdot\text{K)}$, giving $\text{Bi} \in \{9.39, 22.14, 54.22\}$).
- **Case 13 (thin-wall low-$\text{Bi}$ regime):** $\text{Bi} = 0.05$ ($h_{fb} = 1163.0\text{ W/(m}^2\cdot\text{K)}$), $\Phi = 3.0$ ($T_\infty = 573.15\text{ K}$).

Resolution: uniform $\Delta x / \ell_{\text{fin}} = 0.04$, $C_f = u_{\text{Eq.(8)}} \Delta t / \Delta x = 0.10$.
- **Criterion Q3a:** For ALL 13 cases, $|u_{\text{num}} - u_{\text{Eq.(8)}}| / u_{\text{Eq.(8)}} < 0.05$ (`5.0%`).

---

## Q3-ref: Spatial Refinement Convergence Order

Two cases at $(\Phi = 3.0, G_H = 6.0\text{ kg/hr})$ and $(\Phi = 5.0, G_H = 6.0\text{ kg/hr})$, refined across $\Delta x / \ell_{\text{fin}} \in \{0.16, 0.08, 0.04\}$ at fixed $C_f = 0.10$:
- **Criterion Q3-ref-mon:** Relative error decreases monotonically: $e(0.16) > e(0.08) > e(0.04)$ for both cases.
- **Criterion Q3-ref-ord:** Observed convergence order on finest pair ($0.08 \to 0.04$), $p = \log_2(e(0.08)/e(0.04))$, satisfies $0.75 < p < 1.30$ (honest first-order window).
- **Criterion Q3-ref-fin:** Finest-level error $e(0.04) < 0.05$ (`5.0%`) for both cases.

---

## Q3b: Measurement Window Independence

Across ALL 13 grid cases in Q3a, compare $u_{W1}$ (OLS on $W_1$) against $u_{W2}$ (OLS on $W_2$):
- **Criterion Q3b:** $|u_{W1} - u_{W2}| / u_{W2} < 0.015$ (`1.5%`) for all 13 cases.

---

## Q3c: Mapping Check (`h_fb = 0` Reproduces Track 1 `fin1d` Bit-Identically)

Run 200 steps on BOTH a uniform grid ($n = 40$) and a smoothly stretched grid ($n = 40$) with varying $\Delta t_k$ and $q'''_i \neq 0$ using `quench_step` with $h_{fb} = 0$ vs calling Track 1 `fin_step` (`h_sink = 0`) directly, audited with `fin_audit`:
- **Criterion Q3c:** Final temperature vector `T(1:n)`, cumulative `Q_gen`, `Q_loss`, residual `R`, scale `S`, and `bound` match **bitwise** (`0` bit mismatches).

---

## Q3d: Energy Balance of Active Moving Quench Front

Run 4 active quench cases ($\Phi \in \{2.0, 3.0, 5.0, 7.0\}$ at $G_H = 6.0\text{ kg/hr}$, $\Delta x / \ell_{\text{fin}} = 0.04$, $C_f = 0.10$) through full window $W_2$ while auditing every step with Track 1 `fin1d_audit`:
- **Criterion Q3d:** All 4 runs satisfy $|R| / \text{bound} \le 1.0$.

---

## Q3e: Analytical Helpers and Input Validation

- **Q3e-an:** `quench_yamanouchi_speed` satisfies Yamanouchi Eq. (7) to relative difference $\le 10 \varepsilon$ across $\Phi \in \{0.1, 1.0, 3.0, 7.0, 100.0\}$, and at $\Phi = 1000.0$ agrees with `quench_yamanouchi_speed_asymp` (Eq. 9) within $1/(2\Phi) + 10^{-4} = 6.0 \times 10^{-4}$.
- **Q3e-val:** `quench_init` and `quench_step` reject invalid inputs (`t_inf <= t_0`, `t_0 <= t_sat`, `h_fb < 0`, NaN/Inf temperatures or `h_fb`, `x_seed` out of `(0, L)`, uninitialised state, bad `dt`) with explicit `quench_err_*` / `fin_err_*` status codes without modifying state.
