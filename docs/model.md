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
- `rod_init` never touches the floating-point environment (flags, halting modes, traps). After the finite/sign checks it
  calls `derived_in_range`, a magnitude pre-check in integer arithmetic on binary exponents (`exponent`), BEFORE any
  floating-point operation that could overflow. It rejects (code `rod_err_cap`) every input for which dr, vol, cap,
  g_e, g_w, u or g_b would overflow, or dr, rho*cp, vol(1), cap(1) or (n >= 2) a conductance would not be a normal
  number (zero cap or zero conductance would silently disconnect cells). Every bound is an exponent sum
  (value < 2^U, value >= 2^L, constants 2 pi < 2^3, limit maxexponent - 2), so it is conservative by a small number
  of binary orders at most per factor and never raises an exception itself. Verified by tests P8-1 (flags and halting
  modes unchanged, 10 cases), P8-2 (all 1296 combinations of {1e-30, 1, 1e30} accepted), P8-3 (40000 random sets over
  up to 628 decades: no exception under test-debug traps, every accepted rod is finite with cap > 0, dr > 0) and P8-6
  (no conductance underflowed to zero). Limit: `rod_step` and `rod_max_stable_dt` have no such pre-check; extreme dt or
  extreme (but accepted) parameters can still overflow there (open item).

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

### The constant 20 in tests I1-I5
The tolerances of I1-I5 contain `c_b = 20` (in units of eps = 2u, u = eps/2 the unit roundoff). Here it is derived by
counting the rounding operations of one `rod_step` (lines 223-243 of `src/conduction.f90`, `thomas`), first-order model
`fl(x o y) = (x o y)(1+e)`, `|e| <= u` (REFERENCE NEEDED); n u^2 terms are dropped. The stored `cap`, `g_e`, `g_w`, `g_b`,
`qvol vol` define the discrete operator and are treated as exact data. Notation: `c = cap_j/dt`, `S3 = g_e+g_w+gb`.

| Part | Operations (per row j) | Roundings | Relative bound |
| --- | --- | --- | --- |
| A: `di = c + theta S3` | `cap/dt` (1); `g_e+g_w` (1); `+gb` (1); `theta*` (1); final sum of non-negative terms (1) | 5 | 4u di (operands 1u and 3u, plus 1u) |
| A: `lo = -theta g_w`, `up = -theta g_e` | product (1) each, negation exact | 1 | u |
| b: `a = (cap/dt) T_j` | division, product | 2 | 2u |
| b: `lexp = ((s - S3 T_j) + g_w T_(j-1)) + g_e T_(j+1)` | `S3 T`: 2 sums + 1 product (3); `g_w T` (1); `g_e T` (1); `s = qvol vol` (1; 2 for j = n); 3 additions | 5 products + 3 additions | 3u per term + 3u of the sum = 6u of `Sigma_L = abs(s) + S3 abs(T_j) + g_w abs(T_(j-1)) + g_e abs(T_(j+1))` |
| b: `(1-theta) lexp`, `theta s` | `1-theta` (1) and product (1); `theta s` (1) | 3 | adds 2u (1-theta) Sigma_L and 3u theta abs(s) with the term errors above |
| b: final sums | 2 additions | 2 | 2u of (abs(a) + (1-theta) Sigma_L + theta abs(s)) |
| Thomas solve | LU (2) + forward substitution (2) + back substitution (3), `abs(L) abs(U) = abs(A)` for these M-matrices | 7 | 7u abs(A) (REFERENCE NEEDED; measured maximum 1.495 eps = 3u, `step1d.md`) |

Totals per row (u c Tmax as unit, `abs(T) <= Tmax`):
`abs(rho_j) <= (4 + 7) u (abs(A) abs(T'))_j + abs(Delta b_j)`, `abs(Delta b_j) <= u [4 abs(a) + 10 (1-theta) Sigma_L + 5 theta abs(s)]`.
With `S3 <= lambda_G cap/2` (Gershgorin, see stability section) one gets `(abs(A) 1)_j <= c (1 + theta L)`,
`abs(a) <= c Tmax`, `Sigma_L <= abs(s) + L c Tmax`, hence per step, in units of `u c Tmax`:

| Case | Derived worst case | Under the test condition `(1-theta) L <= 2` | Tolerance coefficient (`20 eps = 40u`) | Margin (min over theta, L) |
| --- | --- | --- | --- | --- |
| no source (I1, I2, I5, I4 run 1) | `15 + 10 (1-theta) L + 11 theta L` | `<= 35 + 11 theta L` | `40 (2 + theta L) = 80 + 40 theta L` | 2.29 (theta = 0, L = 2) |
| uniform source, `abs(s) dt/cap <= Tmax` (I3, I4 run 2) | `25 + 10 (1-theta) L + 11 theta L` | `<= 45 + 11 theta L` | `40 (3 + theta L) = 120 + 40 theta L` | 2.67 (theta = 0, L = 2) |
| I5(i) additionally evaluates `g^N` with `g = (1-(1-theta)x)/(1+theta x)`: 6 roundings, `6u` per factor | `<= 41 + 11 theta L` | | `80 + 40 theta L + 4` (the `2N eps` term) | 2.05 |

The error recursion is `e_(k+1) = A^-1 (B e_k + rho_k)` with `A^-1 >= 0`, `A^-1 (cap/dt) = 1` and
`norm_inf(A^-1 B) <= 1` when `(1-theta) L <= 2`, so `norm(e_N) <= N max_j (abs(rho_j) dt/cap_j)`: this is why the
per-step coefficient is multiplied by N and why the units are `abs(rho_j) dt/cap_j`. Conclusion: the derivation justifies
`c_b = 20` (40u) with a margin of at least 2.0 over the counted worst case; it is a budget, not a measurement (measured
errors are 1e-5 .. 1e-2 of the tolerance because the worst case never occurs). I1-I5 detect O(1) errors (e.g. a
leaking `g_b`, a wrong weight) but not a relative error of 1e-10.

Relation to `c_b = 7u` of the energy bound: 7u is only the Thomas part (2 + 2 + 3 roundings), 3.5 eps in the `rho` term of
the frozen bound. The constant 20 eps = 40u is the budget of the WHOLE step in the max-norm error recursion: assembly of
A (4u), assembly of b (4u .. 10u scaled by the explicit part) and the solve (7u), with a margin of about 2. The F1a
criterion of E3b uses `10 eps = 20u`: for an implicit step with `T, s >= 0` the same count gives
`(4+7) u (abs(A) abs(T)) + 5u abs(b) <= 11u (abs(A)abs(T) + abs(b))`, i.e. 5.5 eps against 10 eps (margin 1.8). The
frozen energy bound does not use 20 at all; its coefficients (6.5, 9.5, 0.5, 10) come from the column-sum identity in
`step1d.md` A.

### V1 limits that V2 must lift
| Limit in V1 | Where it is built in | What V2 must change |
| --- | --- | --- |
| h and t_inf fixed at `rod_init`, constant in time | `rod%u`, `rod%g_b`, `rod%t_inf` stored once; `rod_step` assembles `gb`, `g_b t_inf` from them; `rod_surface_temperature` | time-dependent (or per-step) h(t), t_inf(t): per-step assembly of `g_b`, `u`; re-derive the bound with per-step coefficients |
| constant dt per audited run | `audit_step` does `error stop` when dt changes; the bound uses one `L = lambda_G dt` for all N steps | variable dt: sum of per-step terms `N [6.5 + (9.5-theta) L]` -> `sum_k [6.5 + (9.5-theta) L_k]`, and the same for lambda_G if g_b varies |
| constant coefficients in the bound | `lambda_G = 2/rod_max_stable_dt(rod, 0)` evaluated once; `S_fp` with a single `t_inf`; `qvol` constant | recompute lambda_G (or an upper bound) over the run; `S_fp` with max over time of `abs(t_inf(t))`; time-dependent source |
| uniform grid and constant properties | `dr = radius/n`, `fac k rf^m/dr`, `rod%dr` in `u` and `Ts`; bitwise `g_e(i) = g_w(i+1)` (S4); eigenmode references (I5, I6) assume a uniform grid | non-uniform `dr_i`, variable k(T), rho(T), cp(T): conductance and capacity assembled per step; eigenmode tests need new references |
| one theta per run | `audit_start(a, rod, theta)` stores theta | theta schedule: per-step coefficient `(9.5 - theta_k)` |
| no magnitude pre-check in `rod_step` / `rod_max_stable_dt` | only `rod_init` has `derived_in_range` | the same exponent pre-check for dt and for per-step rebuilt coefficients |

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
| `rod_init` and the floating-point environment (P8-1, P8-2, P8-3, P8-6) | flags and halting modes unchanged in 10 cases; all 1296 realistic combinations accepted; 40000 random sets (up to 628 decades) with 0 violations under test-debug traps (25003 accepted, 14997 rejected) |
| `lambda_min` of E3b (P8-5) | converged to a relative change <= 1e-13 in 8 (slab) / 11 (cyl) iterations; 200 further iterations change it by <= 1.4e-14; the old 400-iteration value agreed to 0 / 4.5e-15 |
| S1-S4 stability | see above |

Temporal orders of the first rows are measured against the same scheme on the same grid with
dt = 1e-5 (self-convergence), so spatial error cancels.

### Open items
- Gap C8: transient cylinder with h > 0 has no analytical reference.
- Open note (not investigated): in Step 1c case 6 (cylinder, theta = 1, N = 4000), the experiment V4 showed a systematic
  drift (statistic -25.8) despite exact assembly and solve; unexplained.
- V2: see "V1 limits that V2 must lift" (fixed h and t_inf, constant dt, constant coefficients in the bound, uniform grid).
- `rod_step` and `rod_max_stable_dt` do not pre-check magnitudes (only `rod_init` does).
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

## Oracle (analytical.f90) review

- Scope: src/analytical.f90 (66 lines, unchanged since backup_v1, SHA-256 5ce26b3d...) contains slab_eigenvalue (lines 17-38), slab_transient (43-56), cylinder_steady_source (60-64). The insulated-rod cases (I5, I6) use their own references inside tests/test_conduction.f90 (discrete cosine mode; bessel_j0/bessel_j1 of gfortran).
- Formulas implemented: slab_eigenvalue returns the n-th positive root zeta_n of zeta*tan(zeta)=Bi, found by 200 bisection steps on g(zeta)=zeta*sin(zeta)-Bi*cos(zeta) in ((n-1)pi, (n-1)pi+pi/2); slab_transient returns sum_n C_n exp(-zeta_n^2 Fo) cos(zeta_n x/L) with C_n = 4 sin(zeta_n)/(2 zeta_n + sin(2 zeta_n)); cylinder_steady_source returns T = T_inf + qR/(2h) + q(R^2-r^2)/(4k).
- Independent check (method): comparison against a 50-digit bisection of the same equation written by the reviewer (independent of the Fortran code and of floating-point arithmetic; NOT independent of the equation itself). Result: relative difference <= 1.5e-16 for Bi in {1e-8,1e-4,1e-2,1,10,1e4,1e8,1e300}, n=1..3, and n=50, n=200 at Bi=1; slab_transient with N=200 matches the 50-digit series to 1.2e-16 for Bi in {1,10,1e8}, Fo in {0.2,0.3}, x/L in {0,0.5,1}. bessel_j1(3.8317059702075123) = -6.1e-17 and bessel_j0(2.404825557695773) = -6.1e-17 (zeros agree with scipy.special.jn_zeros 1.18.1 to printed digits). Bi->0 limit zeta_1/sqrt(Bi)=0.9999999983 at Bi=1e-8; Bi->infinity: series equals the Dirichlet limit to 3e-9 at Bi=1e8 (order 1/Bi).
- Domain of validity as used by the tests: Bi in {1, 10, 1e8}; n <= 200; Fo in {0.2, 0.3}; N = 200; x/L in [0,1]; h>0, k>0, 0<=r<=R. Inside this domain all values match the independent reference as stated above.
- Findings outside that domain (none is exercised by any test; the file has no status codes and no error stop):

| # | Case | Behaviour | Class |
| --- | --- | --- | --- |
| 1 | Bi very small with large n (Bi=1e-12, n=200; also 1e-14); condition Bi <~ 4e-16*(n-1)^2 | returns the wrong root silently (relative error 2.5e-3 on zeta_200 ~ 625: the other end of the bracket); cause: rounded pi makes sin((n-1)pi) ~ (n-1)*1.2e-16, so lo*sin(lo) dominates Bi*cos(lo) in the sign of g(lo); Bi >= 1e-10 is correct at n=200 | latent defect (outside tested domain) |
| 2 | Bi < 0 (e.g. -1) | returns bracket ends (pi/2, 3pi/2, ...), not roots | risk |
| 3 | n < 1 | returns -pi/2, -3pi/2 | risk |
| 4 | Bi = NaN or Inf | NaN gives pi/2 (wrong); Inf gives pi/2 (correct by coincidence) | risk |
| 5 | nterms < 1 | returns 0 | risk |
| 6 | Fo < 0 | returns about -3.7e151 (exponent blows up; may trap under test-debug overflow trap) | risk |
| 7 | x/L outside [-1,1] | returns the continued series value (-0.756 at x=3) | risk |
| 8 | cylinder: h=0 or k=0 | returns Infinity (division by zero; traps under test-debug) | risk |
| 9 | cylinder: r > R | returns a value without physical meaning (299.75 at r=2R) | risk |
| 10 | Bi < ~1e-100 | zeta_1 loses relative accuracy (absolute resolution ~1e-60): Bi=1e-100 gives 1.00000000000492e-50 instead of 1e-50; Bi <= 1e-150 gives 4.9e-61 (floor) | note |

- Truncation: the routine does not compute a neglected-term bound; N is chosen by the caller. Estimated tail after N=200 terms is below exp(-(199 pi)^2 Fo), below 1e-16 for Fo >= 9.5e-5. At Fo=0 the series is a Fourier series of a step function and converges slowly (N=10: 0.99889; N=200: 0.9999974543; N=2000: 0.99999997466).
- Policy: analytical.f90 is NOT changed in V1 (frozen by hash). Any fix (analytic sign selection for g(lo), upper bound on n given Bi, input validation with status codes) goes into a NEW module in V2.
- REFERENCE NEEDED (not verified against a source by the reviewer): Carslaw-Jaeger and Incropera citations in the header of analytical.f90; the tabulated first root zeta_1=0.8603 for Bi=1 (Incropera Table 5.1, to be checked by the author); the Bi->0 and Bi->infinity limit formulas (derived by the reviewer).

## V2 cross-reference

- **Track 1 (generic 1D axial fin solver):** The six V1 limits listed in "V1 limits that V2 must lift" above are
  lifted by `src/fin1d.f90` and `src/fin1d_audit.f90`, documented in `docs/v2_numerical_design.md`,
  `docs/v2_criteria_track1.md`, and `docs/v2_test_catalogue.md`.
- **Track 2 (Yamanouchi 1968 quench front):** Layered on top of Track 1 in `src/quench.f90` and `src/main_quench.f90`,
  documented in `docs/v2_model.md`, `docs/v2_criteria_track2.md`, `docs/v2_test_catalogue.md`, and plotted in
  `docs/figures/v2_quench_front.png`.
