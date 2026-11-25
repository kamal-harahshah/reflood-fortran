# Model documentation

## V1 - 1D transient conduction (slab or cylindrical rod)

### Governing equation
rho cp dT/dt = (1/r^m) d/dr ( r^m k dT/dr ) + qvol,  m = 0 (slab), 1 (cylinder)

BC: dT/dr = 0 at r = 0; -k dT/dr = h (T - t_inf) at r = R (h = 0 is allowed: insulated
surface). Initial T uniform (`t_init`). Source `qvol` uniform and constant.
Reference for the heat-conduction equation: REFERENCE NEEDED (an earlier version of this
file cited Incropera & DeWitt, Ch. 2-3, from memory; not verified).

### Discretisation (`src/conduction.f90`, variable names as in the code)
- Cell-centred finite volume, `n` uniform cells of width `dr = radius/n`, cell centres `r_cell`.
- Cell volume `vol(i) = fac (rf_hi^(m+1) - rf_lo^(m+1))/(m+1)`, `fac` = 1 (slab) or 2 pi (cylinder, per metre);
  heat capacity `cap(i) = rho cp vol(i)`.
- Face conductances `g_e(i) = fac k rf_hi^m / dr`, `g_w(i) = fac k rf_lo^m / dr`; `g_w(1) = g_e(n) = 0`.
  For the uniform grid `g_e(i) == g_w(i+1)` bitwise (test S4).
- Surface: half-cell conduction in series with convection,
  `u = h/(1 + h dr/(2k))` (= 1/(dr/(2k) + 1/h) for h > 0, = 0 for h = 0), `area = fac` (slab) or `fac*radius`
  (cylinder), `g_b = area*u`. These (`fac`, `dr`, `area`, `u`) are stored once in `rod_t` by `rod_init`.
- Surface temperature: `Ts = T_n - (u dr/(2k)) (T_n - t_inf)`; exactly `T_n` for h = 0.
- Time: theta method. With `s_i = qvol vol_i (+ g_b t_inf for i = n)` and
  `lexp_i = s_i - (g_e+g_w+gb)_i T_i + g_w,i T_(i-1) + g_e,i T_(i+1)`:
  `(cap_i/dt + theta (g_e+g_w+gb)_i) T'_i - theta g_w,i T'_(i-1) - theta g_e,i T'_(i+1)
   = cap_i/dt T_i + (1-theta) lexp_i + theta s_i`.
  theta = 0 explicit, 1 backward Euler, 0.5 Crank-Nicolson (CN); tridiagonal system by the Thomas algorithm.
- Heat lost to the fluid in a step: `loss = dt g_b (theta T'_n + (1-theta) T_n - t_inf)`.
- Input checks: `rod_init`, `rod_step`, `rod_max_stable_dt`, `rod_max_monotone_dt` take an optional `status`
  (named constants `rod_ok`, `rod_err_*`); without it a failure prints the offending value and stops.
  `input_validate` (io) checks dt, t_end, t_end/dt integer within 4 eps max(1, t_end/dt), 1 <= nsteps < huge(0)
  (checked before `nint`), output_every >= 1.

### Energy residual and its frozen bound (`src/energy_audit.f90`)
Definitions: `R = dE - (Q_gen - Q_loss)`, `dE = sum_i cap_i (T_i(N) - T_i(0))`, `Q_gen = sum_k dt P`,
`Q_loss = sum_k loss_k`, all Kahan-summed. `S_fp = max_k sum_i cap_i max(|T_i,k|, |t_inf|)` (k = 0..N),
`S_phys = max(|dE|, |Q_gen|, |Q_loss|)`, `S = max(S_fp, S_phys)`, `L = lambda_G dt`,
`lambda_G = 2/rod_max_stable_dt(rod, 0)`.

    |R| <= eps S { N [6.5 + (9.5 - theta) L] + 0.5 n + 10 }          eps = epsilon(1.0_dp)

Derivation summary (full: `reflood-fortran_reports/step1d.md` A, `step1e_bound.md`): R_k = dt(-sum_j delta_j T'_j +
sum_i beta_i + sum_i rho_i) exactly, with delta = column-sum defect of the assembled matrix, beta = defect of the
assembled right-hand side, rho = backward error of the Thomas solve. Counting the rounding operations line by line gives
per step 1 + theta L (delta), 2 + (6.25 - 5.25 theta) L (beta), 3.5 (1 + theta L) (rho, c_b = 7u) and
(3.25 - 0.25 theta) L (loss bookkeeping), in units of eps S; the stability condition (1-2 theta) L <= 2 converts the
(1-theta) L terms; Q_gen, dE and the final-state terms give 0.5 n + 10. Redefining S_fp with max(|T|,|t_inf|) removes
the former assumption |t_inf| <= max |T_n| without changing any coefficient.
There is no tunable constant; the bound was frozen (`step1e_bound.sha256`) before the 252-case grid was run.

Validity domain: constant coefficients and constant dt during the run (checked for dt by `audit_step`), uniform grid,
IEEE double with round-to-nearest, no FMA contraction (`-ffp-contract=off` in the Makefile) and no fast-math,
0 <= theta <= 1, stable dt for theta < 0.5, summation order as in the code.

Grid results (252 pre-registered cases: slab/cylinder x n 20/50/200 x L 0.1/10/1000 x theta 0/0.5/1 x N 200/800 x
3 parameter sets, run once, `step1e_grid_results.md`): 252/252 satisfy the bound, |R|/bound: min 2.9e-8,
median 1.0e-3, 90th percentile 2.1e-2, 99th 7.9e-2, max 0.120 (the same maximum for the double Kahan audit).
Test suite: all audited runs have |R|/bound <= 5.4e-2 (n = 1 runs <= 3.1e-2); the 6 mutants with a wrong theta weight in
the loss reach |R|/bound = 1.9e5 .. 3.9e5.

Energy-balance tests do not detect consistent errors in conductance or heat capacity (errors that preserve the discrete conservation identity); only the independent analytical and eigenmode tests detect them.

### Stability, monotonicity (non-oscillation)
`rod_max_stable_dt(rod, theta)` = 2/(lambda_G (1 - 2 theta)) for theta < 1/2, huge otherwise, with
lambda_G = max_i 2 (g_e+g_w+gb)_i/cap_i.
Proof that it is safe and conservative by at most a factor 2: with d_i = (g_e+g_w+gb)_i/cap_i and S = C^-1/2 G C^-1/2
(symmetric), S_ii = d_i, so lambda_exact >= d_max (a symmetric matrix's largest eigenvalue is at least its largest
diagonal entry); Gershgorin on C^-1 G (centre d_i, radius <= d_i) gives lambda_exact <= 2 d_max = lambda_G <= 2 lambda_exact.
Measured (test S1, 2 geometries x n = 3..100 x h = 0..1e6): d_max <= lambda_exact <= lambda_G <= 2 lambda_exact always;
lambda_G/lambda_exact between 1.000 and 1.61. Test S2 confirms the threshold sharply: starting from the top eigenvector,
dt = 0.98 x and 1.02 x the exact limit decay and grow, for theta = 0 and 0.25.

Stability is not non-oscillation. `rod_max_monotone_dt(rod, theta)` = 1/((1-theta) d_max) (huge for theta = 1) is the
largest dt for which the step matrix `A^-1 B` is entrywise >= 0 (A = cap/dt + theta G is an M-matrix, B = cap/dt - (1-theta) G).
CN is stable for any dt but monotone only up to 2/d_max: at 10 x that limit the step matrix has an entry of
-0.56 (slab) / -0.70 (cylinder) (test S3b); backward Euler has no negative entry at 1000 x the explicit limit (S3c).
`main` prints a warning, not an error, when dt exceeds the monotone limit (the supplied slab CN case does).

### h = 0 (insulated surface)
`u = 0`, `g_b = 0`, `loss = 0` exactly, `Ts = T_n`. Checked by: I1 uniform T unchanged; I2 non-uniform T relaxes to
sum(cap T0)/sum(cap) with energy conserved under the frozen bound; I3 uniform source gives T0 + qvol t/(rho cp) for
any dt and theta; I4 linearity (I2 plus the source shift); I5 slab cosine mode (exact discrete eigenvector: numerical
= Tm + A g^N v to round-off, temporal orders 1.00/1.00/2.00, spatial order 2.00 against the continuous solution);
I6 insulated cylinder J0 mode (spatial order 2.00); B7 surface temperature; B8 old/new formulas agree to 4.4e-16;
small-h continuity (D = max |T_h - T_0| = 0.4617 h for h = 1e-6, 1e-8, 1e-10).
I6 covers only the insulated cylinder; the transient cylinder with h > 0 still has no analytical reference (gap C8).

### Assumptions / limitations (V1)
- Constant properties; uniform source; uniform grid; **h and t_inf are fixed at `rod_init` and constant in time: the
  energy bound, `audit_step` and the coefficient assembly assume this. Time-dependent h or t_inf is a V2 item and needs
  the bound re-derived (sum over steps of the per-step coefficients).**
- Per unit area (slab) or per unit length (cylinder). No gap, cladding or temperature-dependent properties.
- Analytical reference for the transient slab: Carslaw-Jaeger / Incropera series (roots of zeta tan zeta = Bi,
  200 terms), REFERENCE NEEDED (cited from memory in an earlier version); the cylinder with h > 0 is checked
  against the steady solution only.

### Verification results (`make test` and `make test-debug`, 2026-11-25; every row PASS)
| Check | Result |
| --- | --- |
| Slab transient vs series, Bi=1, Fo=0.3, N=200 | max err 7.9e-7 |
| Slab transient vs series, Bi=10, Fo=0.3, N=200 | max err 2.7e-6 |
| Cylinder steady with source (N=100) | rel. err 2.0e-5 |
| Spatial order (CN) | 2.00 |
| Temporal order explicit / implicit / CN | 1.04 / 1.04 / 2.00 |
| Explicit limit vs 0.5 dr^2/alpha | agrees to 1.3e-15 |
| Explicit stable at 0.9 dt_max, unstable at 1.1 dt_max | confirmed |
| Energy audit, 28 runs (E1, E2) | |R|/bound <= 5.4e-2; module == independent oracle bitwise |
| Mutation E4 (wrong theta weight) | |R|/bound >= 1.9e5 |
| E3a steady balance | |flux - P|/bound = 3.1e-7 (slab), 3.7e-5 (cyl); mutants F2a/F2c at 198/396 (slab), 185/742 (cyl) x bound |
| E3b last-step backward error (quad residual) | 3.2e-2 (slab), 6.2e-2 (cyl) of 10 eps; contraction 0.98 / 0.97 of its bound |
| Kahan, 1e6 x 0.1 | error 0.25 eps; plain sum 6e4 eps |
| Input validation | every rejection path: 63 checks (rod_init, rod_step, rod_max_stable_dt) + 17 (run parameters), plus n = 1 energy runs |
| S1-S4 stability | see above |

Temporal orders of the first rows are measured against the same scheme on the same grid with
dt = 1e-5 (self-convergence), so spatial error cancels.

### Open items
- Gap C8: transient cylinder with h > 0 has no analytical reference.
- Open note (not investigated): in Step 1c case 6 (cylinder, theta = 1, N = 4000), the experiment V4 showed a systematic
  drift (statistic -25.8) despite exact assembly and solve; unexplained.
- V2: h and t_inf are fixed at `rod_init`; the energy bound would need extending for time-dependent coefficients.
- The coefficient c_b = 7u of the Thomas backward error, the first-order rounding model and all rounding-summation
  rules below are not verified against literature.

### REFERENCE NEEDED (collected)
1. Heat-conduction equation (Incropera & DeWitt, Ch. 2-3, cited from memory earlier).
2. Slab transient series, roots of zeta tan zeta = Bi (Carslaw & Jaeger / Incropera, cited from memory earlier).
3. Rounding model fl(x o y) = (x o y)(1+e), |e| <= u, and first-order gamma_k.
4. Recursive summation bound (n-1)u.
5. Kahan summation bound 2u + O(n u^2).
6. Backward stability of tridiagonal LU / Thomas: |dA| <= c_b |L||U|, c_b = 7u (2 + 2 + 3).
7. Gershgorin circle theorem; lambda_max >= largest diagonal entry of a symmetric matrix.
8. gfortran behaviour at -O2: no re-association, no FMA contraction with -ffp-contract=off.
9. Non-negativity of the inverse of an M-matrix (used in the monotonicity argument).
10. Behaviour of Crank-Nicolson (stable, not monotone beyond 2/d_max).
11. Eigenvalues of the cell-centred Neumann Laplacian, lambda_d = (4 alpha/dr^2) sin^2(m pi dr/(2R)) (derivation not included).
12. Separation-of-variables solution of the insulated cylinder with J0(zeta r/R), J1(zeta) = 0 (zeta = 3.8317...; the
    root is verified numerically in the tests, the solution form is not referenced).
13. Backward-Euler slowest-mode factor 1/(1 + lambda_min dt) and contraction of successive differences (derived in the
    test header, no reference).
