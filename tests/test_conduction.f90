!> V1 verification tests: analytical comparison, grid/time convergence,
!> energy balance and explicit stability limit. Exit code /= 0 on failure.
program test_conduction
  use, intrinsic :: iso_fortran_env, only: int64
  use kinds, only: dp
  use conduction
  use analytical
  use ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_is_finite, &
                             ieee_flag_type, ieee_get_flag, ieee_set_flag, ieee_get_halting_mode, &
                             ieee_overflow, ieee_invalid, ieee_divide_by_zero
  use io, only: input_t, input_validate, io_ok, io_err_dt, io_err_t_end, io_err_ratio, &
                io_err_nsteps, io_err_output_every
  ! Library energy audit (the code under test). The test keeps its OWN audit
  ! implementation (kadd/ksum/audit_run below) as an oracle.
  use energy_audit, only: audit_t, audit_start, audit_step, audit_result, audit_lambda_dt, &
                          kadd_lib => kadd, ksum_lib => ksum
  implicit none

  integer :: nfail = 0

  !=====================================================================
  ! ENERGY-AUDIT ACCEPTANCE CRITERIA
  ! Fixed BEFORE the first run of the Step-1-final tests. They must never be
  ! changed after seeing a result: a failure is to be investigated, not loosened.
  !
  ! Residual (decision D1):
  !   R = sum_i cap(i)*(T_i(N) - T_i(0)) - (Q_gen - Q_loss)
  !   Q_gen = sum over steps of dt*rod_source_power, Q_loss = sum of `loss`;
  !   both Kahan-summed; the sum over cells is Kahan-summed too.
  !
  ! Scales (decision D2, with the redefinition of step1e_bound.md):
  !   S_fp   = max over steps k = 0..N of sum_i cap(i)*max(|T_i,k|, |t_inf|)
  !   S_phys = max(|dE|, |Q_gen|, |Q_loss|),   S = max(S_fp, S_phys)
  !
  ! Frozen bound (derived in step1d.md section A, frozen in step1e_bound.md,
  ! validated once on the pre-registered 252-case grid; no tunable constant):
  !   |R| <= eps*S*{ N*[6.5 + (9.5 - theta)*L] + 0.5*n + 10 }
  !   L = lambda_G*dt,  lambda_G = 2/rod_max_stable_dt(rod, 0)   (Gershgorin bound)
  ! Acceptance: ratio = |R|/bound <= 1.
  !
  ! The oracle uses rod_max_stable_dt for lambda_G (it is part of the DEFINITION of
  ! the bound); lambda_G itself is verified independently by the stability tests.
  !
  ! Module-vs-oracle (test E5): the library module energy_audit and the oracle in
  !   this file must give bit-identical (R, S, bound) for every non-mutated audit
  !   run (a superset of E1a, E2a, E2b, both geometries, all theta). Kahan unit
  !   test: 1e6 additions of 0.1 against a quad reference, requiring
  !   |err| <= eps*|ref| (= 2u, the Kahan bound 2u + O(n u^2), n u^2 ~ 1e-26 is
  !   negligible), and the plain recursive sum must be at least 100 eps off (so
  !   the test can discriminate).
  !
  ! Mutation test E4: the loss recomputed from the stored T before/after each
  !   step using a WRONG theta weight theta_w = theta + 0.5 if that is <= 1, else
  !   theta - 0.5. The test passes only if ratio >= mutation_factor = 100.
  !
  ! E3a (direct steady solution) criterion, unchanged from the first version:
  !   |g_b*(T_n - t_inf) - P| <= c*n*eps*S_ss, c = 10, S_ss = sum of the magnitudes
  !   of all terms of the global steady balance.
  !   F2 mutations, run on the same case; each must be DETECTED:
  !     (a) g_e(50) multiplied by (1 + 1e-6), nothing else changed;
  !     (c) the solver's qvol multiplied by (1 + 1e-6) while the audit uses the
  !         original P.
  !   Criterion: |flux - P| >= 10 * (E3a bound). (Measured margins in step1d: 185-198
  !   for (a), 396-742 for (c); they are NOT the criterion.)
  !   DOCUMENTED LIMIT: energy-balance tests do not detect consistent errors in
  !   conductance or heat capacity (errors that preserve the discrete conservation
  !   identity); only the independent analytical and eigenmode tests detect them.
  !
  ! E3b (time marching to the steady state), criterion F1 (step1d.md section E1):
  !   with lambda_min the smallest eigenvalue of C^-1 G (inverse iteration, 400
  !   iterations), x = lambda_min*dt, r1 = 1/(1+x) the slowest backward-Euler
  !   factor, N = 1 + ceil(ln(1e-6)/ln(r1)) steps (so that r1**(N-1) = ~1e-6 and
  !   the second check is not vacuous), dT_k = T_k - T_(k-1):
  !   F1a (backward error of the LAST implicit step, residual in quad):
  !       |rho_i| <= 10*eps*( (|A||T_N|)_i + |b_i| )  for every i, with
  !       A T_N = b the exact backward-Euler system of that step (cap/dt + G),
  !       b_i = cap_i/dt*T_(N-1),i + qvol*vol_i + [i=n] g_b*t_inf.
  !       (c_b = 10: the Thomas factor 7u = 3.5 eps plus a margin for the assembly
  !       defects; REFERENCE NEEDED for the 7u rule.)
  !   F1b (contraction): ||dT_N||_C <= r1**(N-1) * ||dT_1||_C, ||v||_C^2 = sum cap v^2
  !       (exact arithmetic: dT_(k+1) = (I + dt C^-1 G)^-1 dT_k, constant source).
  !   Non-vacuity: r1**(N-1)*||dT_1||_C >= 1e3*eps*||T_N||_C.
  !   Afterwards one more AUDITED step (theta = 1, dt = 1) must have ratio <= 1.
  !
  ! INPUT VALIDATION (Phase 3). Every rejection path is exercised through the optional
  !   `status` argument; the expected code of each case is written below BEFORE the
  !   implementation exists. A rejected call must leave rod (rod_init) or the state (rod_step)
  !   untouched. Accepted boundary values: theta = 0, theta = 1, n = 1. NaN/Inf are rejected.
  !   An n = 1 run must satisfy the frozen energy bound (ratio <= 1; the 0.5 n term of the
  !   bound was derived for n >= 2, so this is a test of the bound, not an assumption).
  !   (Phase 3 rejected h = 0; since Phase 4 it is accepted.)
  !
  ! STABILITY TESTS (Phase 5). Criteria fixed before rod_max_monotone_dt exists.
  !   Notation: d_i = (g_e+g_w+gb)_i/cap_i, d_max = max d_i, S = C^-1/2 G C^-1/2 (symmetric, PSD),
  !   lambda_exact = largest eigenvalue of S (= of C^-1 G), lambda_G = 2/rod_max_stable_dt(rod,0) = 2 d_max.
  !   PROOF that the stability bound is safe and conservative by at most 2: S_ii = d_i and a symmetric
  !   matrix has lambda_max >= its largest diagonal entry, so d_max <= lambda_exact; Gershgorin on C^-1 G
  !   (row i: centre d_i, radius (g_e+g_w)_i/cap_i <= d_i) gives lambda_exact <= 2 d_max = lambda_G <= 2 lambda_exact.
  !   S1  for both geometries, n in {3,10,30,100}, h in {0,1e-3,1,1e2,1e6}: power iteration on S (start vector
  !       alternating sign, 50000 iterations): d_max <= lambda_est (1+1e-12), lambda_est <= lambda_G (1+1e-12),
  !       lambda_G <= 2 lambda_est (1+1e-12).  (The Rayleigh quotient of a power iteration started at
  !       alternating signs is a lower bound of lambda_exact that converges from below.)
  !   S2  sharp threshold: start from the top eigenvector (of the converged power iteration), theta in {0, 0.25},
  !       dt = 0.98 and 1.02 times 2/((1-2 theta) lambda_est); 3000 steps (|g| = 0.96^3000 ~ 1e-53 against
  !       1.04^3000 ~ 1e51 for theta = 0, 0.98^3000 against 1.02^3000 for theta = 0.25, from the amplification factor
  !       g = (1-(1-theta)x)/(1+theta x)): at 0.98 the C-norm must have fallen to <= 1e-6 of the initial one, at 1.02
  !       it must have grown to >= 1e6 times the initial one. Cases: both geometries, n in {30,100}, h in {0,1e2}.
  !       The problem must be HOMOGENEOUS (t_inf = 0, no source) so that the equilibrium is T = 0; the first
  !       run of this test used t_inf = 300, for which the state relaxes to 300 instead of 0 (a flaw of the test
  !       setup, not of the solver; the criteria and constants were not changed).
  !   S3  monotonicity: with dt_m = rod_max_monotone_dt(rod,theta) = 1/((1-theta) d_max), B = cap/dt - (1-theta) G >= 0
  !       entrywise and A^-1 >= 0, hence the step matrix M = A^-1 B >= 0 (no spurious oscillation / negative
  !       temperatures from a non-negative state). M is built column by column with rod_step (unit vectors,
  !       qvol = 0, h = 0).
  !       S3a theta in {0,0.5,1}: all entries >= -20 eps at dt = dt_m (theta = 1: dt = 1e6 s) and at dt = dt_m/2;
  !       S3b Crank-Nicolson at 10 dt_m has an entry < -1e-2 (known behaviour; the test asserts that it exists);
  !       S3c theta = 1 at 1000 x rod_max_monotone_dt(rod, 0): all entries >= -20 eps.
  !       Stability is NOT non-oscillation: CN is unconditionally stable and not monotone beyond dt_m.
  !   S4  symmetry: g_e(i) == g_w(i+1) bitwise for n = 1..200, radii {1e-3, 0.0095, 1, 123.456}, both geometries.
  !
  ! INSULATED / h = 0 TESTS (Phase 4). Criteria fixed before the implementation exists.
  !   Common error model (derivation): with h = 0 the matrix A = cap/dt + theta*G has row sums
  !   cap/dt, so A^-1 >= 0 and A^-1 (cap/dt) = 1. If the explicit matrix B = cap/dt - (1-theta) G is
  !   entrywise >= 0, i.e. (1-theta)*L <= 2 (L = lambda_G*dt), then B 1 = cap/dt and
  !   ||A^-1 B||_inf <= 1, so the error of a uniform state obeys e_(k+1) = A^-1 (B e_k + rho_k),
  !   |rho_j| <= c_b*eps*((|A||T'|)_j + (|B||T|)_j [+ |s_j|]), c_b = 20 (the F1 value 10 doubled
  !   to cover the extra roundings of the explicit part). Using (|A| 1)_j = cap_j/dt + 2 theta (g_e+g_w)_j,
  !   (|B| 1)_j = cap_j/dt and (g_e+g_w)_j <= lambda_G cap_j/2:
  !     |rho_j| dt/cap_j <= 20 eps Tmax (2 + theta L)                 (no source)
  !     |rho_j| dt/cap_j <= 20 eps Tmax (3 + theta L)                 (uniform source, |s_j| dt/cap_j <= Tmax)
  !   and after N steps  max_i |T_i - T_exact,i| <= N*20*eps*Tmax*(2 or 3 + theta L)  (+ 4 eps Tmax for the
  !   evaluation of the exact value). All insulated cases below satisfy (1-theta) L <= 2.
  !   I1  uniform T, no source: max|T - T0| <= N*20*eps*T0*(2+theta L) and loss == 0 exactly (g_b = 0).
  !   I2  non-uniform T, no source, theta = 1, dt = 1, N = 100: max|T - T_mean| <= decay + rounding,
  !       decay = r1^N ||T0 - T_mean||_C / sqrt(min cap), r1 = 1/(1+lambda_2 dt), lambda_2 = smallest NONZERO
  !       eigenvalue of C^-1 G (shifted, deflated inverse iteration, 400 iterations),
  !       rounding = N*20*eps*Tmax*(2+L) + 2 eps Tmax; and the frozen energy bound must hold (ratio <= 1).
  !   I3  uniform T with source: |T - (T0 + qvol t/(rho cp))| <= (N*20*(3+theta L) + 4) eps Tmax, loss == 0.
  !   I4  non-uniform with source minus the same run without source equals qvol t/(rho cp) uniformly:
  !       tolerance 2*(N*20*(3+theta L) + 4) eps Tmax (two independent runs).
  !   I5  insulated slab, T_i = Tm + A cos(pi x_i/R) with x_i the cell centres (an EXACT eigenvector of the
  !       discrete operator, eigenvalue lambda_d = (4 alpha/dr^2) sin^2(pi dr/(2R))):
  !       (i) the numerical result equals Tm + A g^N v_i, g = (1-(1-theta)x)/(1+theta x), x = lambda_d dt,
  !           to (N*20*(2+theta L) + 2N + 10) eps (Tm+A); temporal order against exp(-lambda_d t) is 1, 1, 2
  !           (windows [0.9,1.2], [0.9,1.2], [1.8,2.3] on the finest pair of dt, dt0/2^j, j = 0..2);
  !       (ii) against the continuous solution Tm + A exp(-alpha pi^2 t/R^2) cos(pi x/R): spatial order on
  !           n = 10, 20, 40, 80 with Crank-Nicolson and a tiny dt, finest pair in [1.9, 2.1].
  !   I6  insulated cylinder, T = Tm + A J0(zeta r/R), zeta = first positive root of J1 (bisection on the
  !       intrinsic bessel_j1): spatial order, finest pair, in [1.8, 2.3] (Crank-Nicolson, tiny dt).
  !       I6 covers ONLY the insulated cylinder: the transient cylinder with h > 0 still has no
  !       analytical reference (open gap C8).
  !   B7  surface temperature ts = T_n - (u dr/(2k)) (T_n - t_inf): h = 0 gives ts == T_n bitwise, no NaN;
  !       h = 1e12 gives |ts - t_inf| <= 2|T_n - t_inf|/beta + 4 eps max(|T_n|,|t_inf|), beta = h dr/(2k);
  !       intermediate h (unit rod, T_n = 1, t_inf = 0): |u (T_n - t_inf) - h (ts - t_inf)| <= 1e-14 u|T_n - t_inf|.
  !   B8  old u, ts formulas versus new ones, h > 0: |g_b,new/g_b,old - 1| <= 1e-14 and
  !       |ts_new - ts_old| <= 1e-14 max(|T_n|,|t_inf|), over h in {1e-3..1e6}, k, dr, both geometries.
  !   Small h: D(h) = max|T_h - T_0| (T_0 = the h = 0 run) is linear in h: for h = 1e-8 and 1e-10,
  !       |D(h)/h - D(1e-6)/1e-6| <= 1% of D(1e-6)/1e-6.
  !   rod_init now ACCEPTS h = 0 (the Phase 3 rejection test is replaced by an acceptance test).
  !
  ! PHASE 8 CRITERIA (written BEFORE the first run of the new tests; never edited afterwards)
  !   P8-1  rod_init must not change the global floating-point environment. Cases (label -> expected status):
  !         valid slab/cylinder, h = 0 cylinder, slab with radius 1e160 -> rod_ok;
  !         rho = cp = 1e200, cylinder with radius 1e160 (2 pi R^2 overflows), slab k = 1e307 (k/dr overflows),
  !         slab h = 1.7e308 with radius 1e4 (h*dr overflows), radius 1e-320 (dr denormal), rho = cp = 1e200 with
  !         radius 1e-300 and n = 1 -> rod_err_cap. Before each call the overflow, invalid and divide-by-zero
  !         flags are cleared and the three halting modes are recorded; after the call all three flags must
  !         still be clear and the three halting modes unchanged. (In test-debug the traps are on, so any
  !         arithmetic exception inside rod_init aborts the program with SIGFPE = failure.)
  !         Underflow/inexact are ordinary IEEE side effects and are not part of the criterion.
  !   P8-2  acceptance region: all combinations radius, k, rho, cp in {1e-30, 1, 1e30}, h in {0, 1e-30, 1, 1e30},
  !         n in {1, 1000}, both geometries (1296 cases) must return rod_ok, with all derived arrays finite, cap > 0
  !         and dr > 0 (i.e. the magnitude pre-check does not reject any realistic input).
  !         NOTE (disclosed): the header first said "2592 cases"; the set defined in words has
  !         2*2*3^4*4 = 1296 members. The count was corrected after the first run (arithmetic slip in
  !         the criterion text; the set, and the requirement that none is rejected, are unchanged).
  !   P8-3  exception sweep: 40000 pseudo-random parameter sets (Park-Miller generator, seed 12345; log10 of
  !         radius, k, rho, cp, h uniform in [-320, 308] for 20000 sets and in [-120, 120] for 20000 sets;
  !         h = 0 with probability 1/8; n in 1..20; random geometry). Every call must return rod_ok or
  !         rod_err_cap (all inputs are individually valid); every rod_ok result must have finite cap, g_e, g_w,
  !         vol, g_b, u, cap > 0 and dr > 0. Violations allowed: 0. In test-debug any FP exception aborts.
  !   P8-4  the existing R1/R2 rejection tests are unchanged and must give the same codes.
  !   P8-6  (added after the first P8-3 run showed that intermediate underflow gave cap = 0 in 717 of the 40000
  !         accepted-by-the-first-draft samples; written before the fix and before the first run of this check)
  !         in the same 40000-set sweep, every ACCEPTED rod with n >= 2 must have g_e(1:n-1) > 0 and
  !         g_w(2:n) > 0 (no cell silently disconnected by underflow of a conductance). Violations allowed: 0.
  !   P8-5  lambda_min used by E3b: inverse iteration repeated until the relative change of the Rayleigh quotient
  !         between successive iterates is <= 1e-13 (maximum 20000 iterations). Criteria, both geometries:
  !         (a) converged within 20000 iterations with the last relative change <= 1e-13;
  !         (b) 200 further iterations change the value by <= 1e-13 relative (a plateau, not a stall).
  !         The E3b inequality and the formula for N are NOT changed; the old 400-iteration estimate is printed
  !         for comparison only.
  !   8.3   the constant 20 in I1-I5 is derived in docs/model.md (section "The constant 20 in tests I1-I5")
  !         by counting the rounding operations of rod_step; the derived worst-case coefficient per step is
  !         (35 + 11 theta L) u without and (45 + 11 theta L) u with a source, against the tolerance coefficient
  !         u (80 + 40 theta L) resp. u (120 + 40 theta L), i.e. a margin of at least 2.29 resp. 2.67.
  !         This is a documentation statement: no test criterion depends on it.
  !=====================================================================
  real(dp), parameter :: eps = epsilon(1.0_dp)
  real(dp), parameter :: c_energy = 10.0_dp          ! E3a only
  real(dp), parameter :: mutation_factor = 100.0_dp
  integer, parameter :: qp = selected_real_kind(33, 4931)

  ! physical parameters shared by the audit cases
  real(dp), parameter :: a_radius = 0.005_dp, a_k = 3.0_dp, a_rho = 1.0e4_dp
  real(dp), parameter :: a_cp = 300.0_dp, a_tinf = 300.0_dp

  type :: result_t
    real(dp) :: r = 0.0_dp, s = 0.0_dp, ratio = 0.0_dp, bound = 0.0_dp, l = 0.0_dp
    real(dp) :: de = 0.0_dp, qg = 0.0_dp, ql = 0.0_dp
    logical  :: has_mod = .false.
    real(dp) :: rm = 0.0_dp, sm = 0.0_dp, bm = 0.0_dp   ! results of the library module
  end type result_t

  integer :: n_mod_cases = 0, n_mod_mismatch = 0

  call test_slab_vs_analytic()
  call test_cylinder_steady()
  call test_spatial_order()
  call test_temporal_order()
  call test_kahan()
  call test_input_validation()
  call test_init_fp_environment()
  call test_init_range()
  call test_io_validation()
  call test_insulated_uniform()
  call test_insulated_relax()
  call test_insulated_slab_mode()
  call test_insulated_cylinder_mode()
  call test_surface_temperature()
  call test_small_h()
  call test_stability_eigen()
  call test_monotone()
  call test_symmetry()
  call test_energy_audit()
  call test_steady_direct()
  call test_steady_march()
  call test_explicit_stability()


  print '(a)', repeat('-', 60)
  if (nfail == 0) then
    print '(a)', 'ALL TESTS PASSED'
  else
    print '(a,i0,a)', 'FAILED: ', nfail, ' check(s)'
    error stop 1
  end if

contains

  subroutine check(name, ok, detail)
    character(len=*), intent(in) :: name
    logical, intent(in) :: ok
    real(dp), intent(in) :: detail
    if (ok) then
      print '(a,a,es10.3)', '[PASS] ', name // ' : ', detail
    else
      print '(a,a,es10.3)', '[FAIL] ', name // ' : ', detail
      nfail = nfail + 1
    end if
  end subroutine check

  !> Unit slab (R = alpha = 1), no source, run to t_end.
  subroutine run_slab(n, theta, dt, t_end, bi, rod)
    integer, intent(in) :: n
    real(dp), intent(in) :: theta, dt, t_end, bi
    type(rod_t), intent(out) :: rod
    real(dp) :: loss
    integer :: i, ns
    call rod_init(rod, geom_slab, n, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, bi, 0.0_dp, 0.0_dp, 1.0_dp)
    ns = nint(t_end / dt)
    do i = 1, ns
      call rod_step(rod, dt, theta, loss)
    end do
  end subroutine run_slab

  !> max |T_num - T_exact| over cell centres, slab.
  function slab_error(rod, fo, bi) result(err)
    type(rod_t), intent(in) :: rod
    real(dp), intent(in) :: fo, bi
    real(dp) :: err
    integer :: i
    err = 0.0_dp
    do i = 1, rod%n
      err = max(err, abs(rod%t(i) - slab_transient(rod%r_cell(i), fo, bi, 200)))
    end do
  end function slab_error

  subroutine test_slab_vs_analytic()
    type(rod_t) :: rod
    real(dp) :: err
    call run_slab(200, 0.5_dp, 1.0e-4_dp, 0.3_dp, 1.0_dp, rod)
    err = slab_error(rod, 0.3_dp, 1.0_dp)
    call check('slab transient vs series (Bi=1, Fo=0.3, N=200)', err < 1.0e-5_dp, err)
    call run_slab(200, 0.5_dp, 1.0e-4_dp, 0.3_dp, 10.0_dp, rod)
    err = slab_error(rod, 0.3_dp, 10.0_dp)
    call check('slab transient vs series (Bi=10, Fo=0.3, N=200)', err < 1.0e-4_dp, err)
  end subroutine test_slab_vs_analytic

  subroutine test_cylinder_steady()
    type(rod_t) :: rod
    real(dp) :: loss, err, scale, t_ex
    integer :: i
    real(dp), parameter :: r0 = 0.005_dp, k = 3.0_dp, h = 5000.0_dp, tinf = 300.0_dp, q = 3.0e8_dp
    call rod_init(rod, geom_cylinder, 100, r0, k, 1.0e4_dp, 300.0_dp, h, tinf, q, tinf)
    ! slowest decay time ~ 6 s; 400 s = ~70 e-folds
    do i = 1, 400
      call rod_step(rod, 1.0_dp, 1.0_dp, loss)
    end do
    err = 0.0_dp
    do i = 1, rod%n
      t_ex = cylinder_steady_source(rod%r_cell(i), r0, k, h, tinf, q)
      err = max(err, abs(rod%t(i) - t_ex))
    end do
    scale = cylinder_steady_source(0.0_dp, r0, k, h, tinf, q) - tinf
    call check('cylinder steady with source, rel. error', err / scale < 1.0e-4_dp, err / scale)
  end subroutine test_cylinder_steady

  !> Observed order from successive error ratios.
  function order(e_coarse, e_fine) result(p)
    real(dp), intent(in) :: e_coarse, e_fine
    real(dp) :: p
    p = log(e_coarse / e_fine) / log(2.0_dp)
  end function order

  subroutine test_spatial_order()
    type(rod_t) :: rod
    real(dp) :: e(4), p
    integer :: i, n
    print '(a)', 'Spatial convergence (Crank-Nicolson, dt = 2e-4, Bi=1, Fo=0.2):'
    do i = 1, 4
      n = 10 * 2**(i - 1)
      call run_slab(n, 0.5_dp, 2.0e-4_dp, 0.2_dp, 1.0_dp, rod)
      e(i) = slab_error(rod, 0.2_dp, 1.0_dp)
      print '(a,i4,a,es11.4)', '   N = ', n, '  max error = ', e(i)
    end do
    p = order(e(3), e(4))
    call check('spatial order (finest pair), expect ~2', p > 1.8_dp .and. p < 2.3_dp, p)
  end subroutine test_spatial_order

  subroutine test_temporal_order()
    type(rod_t) :: ref, rod
    real(dp) :: e(3), dt, p
    integer :: i, j, th
    real(dp) :: theta
    character(len=24) :: lbl
    real(dp), parameter :: tend = 0.2_dp
    ! Self-convergence on a fixed grid (N=20): compare against the same
    ! scheme with a very small dt so spatial error cancels.
    do th = 1, 3
      select case (th)
      case (1); theta = 0.0_dp; lbl = 'explicit'
      case (2); theta = 1.0_dp; lbl = 'implicit'
      case default; theta = 0.5_dp; lbl = 'Crank-Nicolson'
      end select
      call run_slab(20, theta, 1.0e-5_dp, tend, 1.0_dp, ref)
      print '(a,a)', 'Temporal convergence: ', trim(lbl)
      do i = 1, 3
        dt = 8.0e-4_dp / 2.0_dp**(i - 1)   ! 8e-4, 4e-4, 2e-4 (below explicit limit)
        j = i
        call run_slab(20, theta, dt, tend, 1.0_dp, rod)
        e(j) = maxval(abs(rod%t - ref%t))
        print '(a,es9.2,a,es11.4)', '   dt = ', dt, '  max diff = ', e(j)
      end do
      p = order(e(2), e(3))
      if (th == 3) then
        call check('temporal order ' // trim(lbl) // ', expect ~2', p > 1.8_dp .and. p < 2.3_dp, p)
      else
        call check('temporal order ' // trim(lbl) // ', expect ~1', p > 0.9_dp .and. p < 1.2_dp, p)
      end if
    end do
  end subroutine test_temporal_order

  !-------------------------------------------------------------------
  ! Kahan (compensated) summation helpers: the ORACLE copy (independent of the library)
  !-------------------------------------------------------------------
  subroutine kadd(sum_, comp, x)
    real(dp), intent(inout) :: sum_, comp
    real(dp), intent(in) :: x
    real(dp) :: y, t
    y = x - comp
    t = sum_ + y
    comp = (t - sum_) - y
    sum_ = t
  end subroutine kadd

  function ksum(x) result(sum_)
    real(dp), intent(in) :: x(:)
    real(dp) :: sum_, comp
    integer :: i
    sum_ = 0.0_dp
    comp = 0.0_dp
    do i = 1, size(x)
      call kadd(sum_, comp, x(i))
    end do
  end function ksum

  !> Bitwise equality of two doubles (avoids == on reals).
  function same_bits(x, y) result(same)
    real(dp), intent(in) :: x, y
    logical :: same
    same = transfer(x, 0_int64) == transfer(y, 0_int64)
  end function same_bits

  !> Kahan unit test: 1e6 additions of 0.1 against a quad reference.
  subroutine test_kahan()
    integer, parameter :: m = 1000000
    real(dp), allocatable :: x(:)
    real(dp) :: s, c, naive
    real(qp) :: ref
    integer :: i
    allocate(x(m))
    x = 0.1_dp
    s = 0.0_dp; c = 0.0_dp; naive = 0.0_dp
    do i = 1, m
      call kadd_lib(s, c, x(i))
      naive = naive + x(i)
    end do
    ref = real(m, qp) * real(0.1_dp, qp)          ! exact in quad
    call check('Kahan 1e6 x 0.1: |err|/(eps*ref) <= 1', &
               abs(real(s, qp) - ref) <= real(eps, qp) * ref, real(abs(real(s, qp) - ref) / (real(eps, qp) * ref), dp))
    call check('plain sum is >= 100 eps off (test discriminates)', &
               abs(real(naive, qp) - ref) >= 100.0_qp * real(eps, qp) * ref, &
               real(abs(real(naive, qp) - ref) / (real(eps, qp) * ref), dp))
    call check('ksum equals the kadd loop bitwise', same_bits(ksum_lib(x), s), 0.0_dp)
    call check('library kadd equals oracle kadd bitwise', same_bits(ksum(x), s), 0.0_dp)
  end subroutine test_kahan

  !> Frozen bound (oracle copy of the formula).
  function oracle_bound(theta, nsteps, n, l, s) result(b)
    real(dp), intent(in) :: theta, l, s
    integer, intent(in) :: nsteps, n
    real(dp) :: b
    b = eps * s * (real(nsteps, dp) * (6.5_dp + (9.5_dp - theta) * l) &
                   + 0.5_dp * real(n, dp) + 10.0_dp)
  end function oracle_bound

  !> Run one audited case and return the residual and scales (oracle), and the
  !> library module's results in parallel (not for mutated runs).
  !> presolve: first jump to the discrete steady state with one implicit step
  !> (theta = 1, dt = 1e30); that step is NOT audited.
  !> mutate: replace the loss by the wrong-theta-weight loss (test E4).
  subroutine audit_run(geom, theta, n, nsteps, dt, h, qvol, tinit, presolve, mutate, res)
    integer,  intent(in) :: geom, n, nsteps
    real(dp), intent(in) :: theta, dt, h, qvol, tinit
    logical,  intent(in) :: presolve, mutate
    type(result_t), intent(out) :: res
    type(rod_t) :: rod
    type(audit_t) :: aud
    real(dp), allocatable :: t0(:)
    real(dp) :: qg, cg, ql, cl, s_fp, loss, theta_w, tn_old, de, s_phys, lam, ratio_m, dt_lim
    integer :: i

    call rod_init(rod, geom, n, a_radius, a_k, a_rho, a_cp, h, a_tinf, qvol, tinit)
    dt_lim = rod_max_stable_dt(rod, theta)
    if (theta < 0.5_dp .and. dt > dt_lim) error stop 'audit_run: dt above the explicit stability limit'
    if (presolve) call rod_step(rod, 1.0e30_dp, 1.0_dp, loss)
    t0 = rod%t
    call audit_start(aud, rod, theta)
    qg = 0.0_dp; cg = 0.0_dp; ql = 0.0_dp; cl = 0.0_dp
    s_fp = sum(rod%cap * max(abs(rod%t), abs(rod%t_inf)))
    if (theta + 0.5_dp <= 1.0_dp) then
      theta_w = theta + 0.5_dp
    else
      theta_w = theta - 0.5_dp
    end if

    do i = 1, nsteps
      tn_old = rod%t(n)
      call rod_step(rod, dt, theta, loss)
      call audit_step(aud, rod, dt, loss)
      if (mutate) loss = dt * rod%g_b * (theta_w * rod%t(n) + (1.0_dp - theta_w) * tn_old - rod%t_inf)
      call kadd(qg, cg, dt * rod_source_power(rod))
      call kadd(ql, cl, loss)
      s_fp = max(s_fp, sum(rod%cap * max(abs(rod%t), abs(rod%t_inf))))
    end do

    de = ksum(rod%cap * (rod%t - t0))
    s_phys = max(abs(de), abs(qg), abs(ql))
    lam = 2.0_dp / rod_max_stable_dt(rod, 0.0_dp)
    res%l = lam * dt
    res%de = de
    res%qg = qg
    res%ql = ql
    res%r = de - (qg - ql)
    res%s = max(s_fp, s_phys)
    res%bound = oracle_bound(theta, nsteps, n, res%l, res%s)
    res%ratio = abs(res%r) / res%bound
    if (.not. mutate) then
      res%has_mod = .true.
      call audit_result(aud, rod, res%rm, res%sm, res%bm, ratio_m)
      n_mod_cases = n_mod_cases + 1
      if (.not. (same_bits(res%r, res%rm) .and. same_bits(res%s, res%sm) .and. same_bits(res%bound, res%bm))) &
        n_mod_mismatch = n_mod_mismatch + 1
    end if
  end subroutine audit_run

  subroutine table_header()
    print '(a)', 'case       theta geom     N    n     L       |R| [J]       S [J]     bound [J]    ratio  result'
  end subroutine table_header

  subroutine table_row(tag, geom, theta, n, nsteps, res, ok)
    character(len=*), intent(in) :: tag
    integer, intent(in) :: geom, n, nsteps
    real(dp), intent(in) :: theta
    type(result_t), intent(in) :: res
    logical, intent(in) :: ok
    character(len=5) :: gname
    character(len=4) :: verdict
    gname = merge('slab ', 'cyl  ', geom == geom_slab)
    verdict = merge('PASS', 'FAIL', ok)
    if (.not. ok) nfail = nfail + 1
    print '(a10,1x,f4.2,1x,a5,1x,i5,1x,i4,1x,es9.2,1x,es12.3,1x,es11.3,1x,es11.3,1x,es9.2,2x,a)', &
      tag, theta, gname, nsteps, n, res%l, abs(res%r), res%s, res%bound, res%ratio, verdict
  end subroutine table_row

  !> E1 (source, h > 0), E2 (dE ~ 0 cases), E4 (mutation), E5 (module vs oracle).
  subroutine test_energy_audit()
    type(result_t) :: res
    integer :: ig, it, geom
    real(dp) :: th(3)
    th = [0.0_dp, 0.5_dp, 1.0_dp]
    n_mod_cases = 0; n_mod_mismatch = 0

    print '(a)', 'Energy audit  ratio = |R| / frozen bound <= 1'
    call table_header()
    do ig = 1, 2
      geom = ig - 1
      do it = 1, 3
        ! E1a / E1b: heat source, convective surface, real dE
        call audit_run(geom, th(it), 30, 500, 1.0e-4_dp, 2000.0_dp, 1.0e8_dp, 400.0_dp, .false., .false., res)
        call table_row('E1a', geom, th(it), 30, 500, res, res%ratio <= 1.0_dp)
        call audit_run(geom, th(it), 100, 2000, 1.0e-4_dp, 2000.0_dp, 1.0e8_dp, 400.0_dp, .false., .false., res)
        call table_row('E1b', geom, th(it), 100, 2000, res, res%ratio <= 1.0_dp)
        ! E1c: t_inf (300) LARGER than the initial temperature (200): the fluid heats the rod
        call audit_run(geom, th(it), 30, 500, 1.0e-4_dp, 2000.0_dp, 1.0e8_dp, 200.0_dp, .false., .false., res)
        call table_row('E1c', geom, th(it), 30, 500, res, res%ratio <= 1.0_dp)
        ! E2a: uniform equilibrium T = t_inf, no source -> dE ~ 0, Q ~ 0
        call audit_run(geom, th(it), 30, 500, 1.0e-4_dp, 2000.0_dp, 0.0_dp, a_tinf, .false., .false., res)
        call table_row('E2a', geom, th(it), 30, 500, res, res%ratio <= 1.0_dp)
      end do
      ! E2b: discrete steady state with source (dE ~ 0 while Q_gen = Q_loss is large)
      call audit_run(geom, 0.5_dp, 30, 200, 1.0_dp, 2000.0_dp, 1.0e8_dp, a_tinf, .true., .false., res)
      call table_row('E2b', geom, 0.5_dp, 30, 200, res, res%ratio <= 1.0_dp)
      call audit_run(geom, 1.0_dp, 30, 200, 1.0_dp, 2000.0_dp, 1.0e8_dp, a_tinf, .true., .false., res)
      call table_row('E2b', geom, 1.0_dp, 30, 200, res, res%ratio <= 1.0_dp)
    end do
    call check('E5 module == oracle bitwise (R, S, bound), mismatching cases', n_mod_mismatch == 0, &
               real(n_mod_mismatch, dp))
    print '(a,i0,a)', '   (E5 compared ', n_mod_cases, ' audited runs)'

    print '(a)', 'Mutation test E4: wrong theta weight in the loss must give ratio >= 100'
    call table_header()
    do ig = 1, 2
      geom = ig - 1
      do it = 1, 3
        call audit_run(geom, th(it), 30, 500, 1.0e-4_dp, 2000.0_dp, 1.0e8_dp, 400.0_dp, .false., .true., res)
        call table_row('E4 mutant', geom, th(it), 30, 500, res, res%ratio >= mutation_factor)
      end do
    end do
  end subroutine test_energy_audit

  !-------------------------------------------------------------------
  ! Helpers for the steady-state tests
  !-------------------------------------------------------------------

  !> G*v for the symmetric conductance matrix of the rod.
  function g_times(rod, v) result(gv)
    type(rod_t), intent(in) :: rod
    real(dp), intent(in) :: v(:)
    real(dp) :: gv(size(v))
    integer :: n
    n = rod%n
    gv = (rod%g_e + rod%g_w) * v
    gv(n) = gv(n) + rod%g_b * v(n)
    gv(2:n) = gv(2:n) - rod%g_w(2:n) * v(1:n - 1)
    gv(1:n - 1) = gv(1:n - 1) - rod%g_e(1:n - 1) * v(2:n)
  end function g_times

  !> Solve G x = b (own Thomas implementation, independent of the library).
  subroutine solve_g(rod, b, x)
    type(rod_t), intent(in) :: rod
    real(dp), intent(in) :: b(:)
    real(dp), intent(out) :: x(:)
    real(dp) :: c(size(b)), d(size(b)), di, lo, w
    integer :: i, n
    n = rod%n
    di = rod%g_e(1) + rod%g_w(1)
    if (n == 1) di = di + rod%g_b
    c(1) = -rod%g_e(1) / di
    d(1) = b(1) / di
    do i = 2, n
      di = rod%g_e(i) + rod%g_w(i)
      if (i == n) di = di + rod%g_b
      lo = -rod%g_w(i)
      w = di - lo * c(i - 1)
      c(i) = -rod%g_e(i) / w
      d(i) = (b(i) - lo * d(i - 1)) / w
    end do
    x(n) = d(n)
    do i = n - 1, 1, -1
      x(i) = d(i) - c(i) * x(i + 1)
    end do
  end subroutine solve_g

  !> (Phase 7 estimate, kept for comparison only.) Smallest eigenvalue of C^-1 G by inverse iteration with the C-inner
  !> product (the Rayleigh quotient is >= the true lambda_min, and the
  !> iteration is run far past convergence: 400 iterations).
  function lambda_min_400(rod) result(lam)
    type(rod_t), intent(in) :: rod
    real(dp) :: lam
    real(dp) :: v(rod%n), x(rod%n), gv(rod%n)
    integer :: it
    v = 1.0_dp
    do it = 1, 400
      call solve_g(rod, rod%cap * v, x)
      v = x / sqrt(sum(rod%cap * x * x))
    end do
    gv = g_times(rod, v)
    lam = sum(v * gv) / sum(rod%cap * v * v)
  end function lambda_min_400

  !> One inverse-iteration step in the C-inner product; v is normalised (||v||_C = 1), lam = Rayleigh quotient.
  subroutine inv_step(rod, v, lam)
    type(rod_t), intent(in) :: rod
    real(dp), intent(inout) :: v(:)
    real(dp), intent(out) :: lam
    real(dp) :: x(rod%n), gv(rod%n)
    call solve_g(rod, rod%cap * v, x)
    v = x / sqrt(sum(rod%cap * x * x))
    gv = g_times(rod, v)
    lam = sum(v * gv) / sum(rod%cap * v * v)
  end subroutine inv_step

  !> Phase 8.2: smallest eigenvalue of C^-1 G by inverse iteration, repeated until the relative change of the
  !> Rayleigh quotient between successive iterates is <= tol (at most maxit iterations).
  !> iters = iterations used, relchg = last relative change, lam_ext = value after 200 further iterations.
  subroutine lambda_min_conv(rod, tol, maxit, lam, iters, relchg, lam_ext)
    type(rod_t), intent(in) :: rod
    real(dp), intent(in) :: tol
    integer, intent(in) :: maxit
    real(dp), intent(out) :: lam, relchg, lam_ext
    integer, intent(out) :: iters
    real(dp) :: v(rod%n), lam_old
    integer :: it
    v = 1.0_dp
    lam = 0.0_dp
    lam_old = 0.0_dp
    relchg = huge(1.0_dp)
    iters = maxit
    do it = 1, maxit
      call inv_step(rod, v, lam)
      if (it > 1) then
        relchg = abs(lam - lam_old) / abs(lam)
        if (relchg <= tol) then
          iters = it
          exit
        end if
      end if
      lam_old = lam
    end do
    lam_ext = lam
    do it = 1, 200
      call inv_step(rod, v, lam_ext)
    end do
  end subroutine lambda_min_conv

  !> sum of the magnitudes of all terms of the global steady balance
  function steady_scale(rod) result(s)
    type(rod_t), intent(in) :: rod
    real(dp) :: s
    real(dp) :: gsum(rod%n)
    gsum = rod%g_e + rod%g_w
    gsum(rod%n) = gsum(rod%n) + rod%g_b
    s = sum(gsum * abs(rod%t)) + abs(rod_source_power(rod)) + rod%g_b * abs(rod%t_inf)
  end function steady_scale


  !-------------------------------------------------------------------
  ! E3a  Direct steady solution by ONE implicit step (theta = 1, dt = 1e30)
  !   The step then solves G*T = s (cap/dt ~ 1e-30 is far below eps relative
  !   to G). Summing the n discrete equations, the internal fluxes cancel and
  !   g_b*(T_n - t_inf) = qvol*sum(vol) must hold up to rounding.
  !   Criterion: see the header (| flux - P | <= c*n*eps*S_ss) and the F2 mutations.
  !-------------------------------------------------------------------
  !> mut = 0 none; 1: g_e(50)*(1+1e-6); 2: solver qvol*(1+1e-6), audit with original P.
  subroutine e3a_case(geom, mut, dflux, bound, s_ss)
    integer, intent(in) :: geom, mut
    real(dp), intent(out) :: dflux, bound, s_ss
    type(rod_t) :: rod
    real(dp) :: loss, p, flux
    call rod_init(rod, geom, 100, a_radius, a_k, a_rho, a_cp, 5000.0_dp, a_tinf, 3.0e8_dp, a_tinf)
    p = rod_source_power(rod)
    if (mut == 1) rod%g_e(50) = rod%g_e(50) * (1.0_dp + 1.0e-6_dp)
    if (mut == 2) rod%qvol = rod%qvol * (1.0_dp + 1.0e-6_dp)
    call rod_step(rod, 1.0e30_dp, 1.0_dp, loss)
    flux = rod%g_b * (rod%t(rod%n) - rod%t_inf)
    s_ss = steady_scale(rod)
    bound = c_energy * real(rod%n, dp) * eps * s_ss
    dflux = abs(flux - p)
  end subroutine e3a_case

  subroutine test_steady_direct()
    real(dp) :: dflux, bound, s_ss
    integer :: geom, mut
    character(len=4) :: g
    character(len=26) :: lbl(2)
    lbl(1) = 'F2a g_e(50)*(1+1e-6)     '
    lbl(2) = 'F2c solver qvol*(1+1e-6) '
    print '(a)', 'E3a direct steady solution: |g_b(T_n-T_inf) - P| <= 10*n*eps*S_ss'
    do geom = 0, 1
      g = merge('slab', 'cyl ', geom == 0)
      call e3a_case(geom, 0, dflux, bound, s_ss)
      print '(a,a4,a,es10.3,a,es10.3,a,es10.3)', '  geom ', g, ' |flux-P| [W] = ', dflux, '  S_ss = ', s_ss, &
        '  bound = ', bound
      call check('E3a steady balance, ' // g, dflux <= bound, dflux / bound)
      do mut = 1, 2
        call e3a_case(geom, mut, dflux, bound, s_ss)
        call check('E3a mutant ' // lbl(mut) // g // ' detected (|flux-P|/bound >= 10)', &
                   dflux >= 10.0_dp * bound, dflux / bound)
      end do
    end do
  end subroutine test_steady_direct

  !> C-weighted 2-norm.
  function norm_c(rod, v) result(nr)
    type(rod_t), intent(in) :: rod
    real(dp), intent(in) :: v(:)
    real(dp) :: nr
    nr = sqrt(sum(rod%cap * v * v))
  end function norm_c

  !> max_i |rho_i| / (10 eps ((|A||T_new|)_i + |b_i|)) for one backward-Euler step
  !> from t_old to t_new, residual evaluated in quad.
  function f1a_ratio(rod, dt, t_old, t_new) result(rmax)
    type(rod_t), intent(in) :: rod
    real(dp), intent(in) :: dt, t_old(:), t_new(:)
    real(dp) :: rmax
    real(qp) :: d, west, east, bsrc, av, ax, bv, rho, tq(0:size(t_new) + 1)
    integer :: i, n
    n = rod%n
    tq = 0.0_qp                       ! padded with zeros: g_w(1) = g_e(n) = 0
    tq(1:n) = real(t_new, qp)
    rmax = 0.0_dp
    do i = 1, n
      d = real(rod%cap(i), qp) / real(dt, qp) + real(rod%g_e(i), qp) + real(rod%g_w(i), qp)
      bsrc = real(rod%qvol, qp) * real(rod%vol(i), qp)
      if (i == n) then
        d = d + real(rod%g_b, qp)
        bsrc = bsrc + real(rod%g_b, qp) * real(rod%t_inf, qp)
      end if
      west = real(rod%g_w(i), qp) * tq(i - 1)
      east = real(rod%g_e(i), qp) * tq(i + 1)
      av = d * real(t_new(i), qp) - west - east
      bv = real(rod%cap(i), qp) / real(dt, qp) * real(t_old(i), qp) + bsrc
      rho = av - bv
      ax = abs(d * real(t_new(i), qp)) + abs(west) + abs(east)
      rmax = max(rmax, real(abs(rho) / (10.0_qp * real(eps, qp) * (ax + abs(bv))), dp))
    end do
  end function f1a_ratio

  !-------------------------------------------------------------------
  ! E3b  Time marching to the steady state (backward Euler, dt = 1), criterion F1
  !   (see the header).
  !-------------------------------------------------------------------
  subroutine test_steady_march()
    type(rod_t) :: rod
    type(audit_t) :: aud
    real(dp) :: loss, lam, x, r1, n1, nn, bnd, nonvac, rr, ss, bb, ratio, f1a
    real(dp) :: lam400, relchg, lam_ext
    real(dp), allocatable :: t_prev(:), dt1(:)
    integer :: geom, k, nsteps, iters, n400
    real(dp), parameter :: dt = 1.0_dp

    print '(a)', 'E3b time-marched steady state (backward Euler, dt=1), criterion F1'
    do geom = 0, 1
      call rod_init(rod, geom, 100, a_radius, a_k, a_rho, a_cp, 5000.0_dp, a_tinf, 3.0e8_dp, a_tinf)
      call lambda_min_conv(rod, 1.0e-13_dp, 20000, lam, iters, relchg, lam_ext)
      lam400 = lambda_min_400(rod)
      n400 = 1 + ceiling(log(1.0e-6_dp) / log(1.0_dp / (1.0_dp + lam400 * dt)))
      print '(a,a5,a,es22.15,a,i0,a,es9.2,a,es22.15,a,i0)', '  geom ', merge('slab ', 'cyl  ', geom == 0), &
        ' lambda_min(converged) = ', lam, '  iterations = ', iters, '  last rel. change = ', relchg, &
        '  | old 400-it. value = ', lam400, '  N(old) = ', n400
      call check('P8-5a lambda_min converged (rel. change <= 1e-13 within 20000 it.), ' // merge('slab', 'cyl ', geom == 0), &
                 iters < 20000 .and. relchg <= 1.0e-13_dp, real(iters, dp))
      call check('P8-5b lambda_min plateau (200 further it. change <= 1e-13), ' // merge('slab', 'cyl ', geom == 0), &
                 abs(lam_ext - lam) <= 1.0e-13_dp * lam, abs(lam_ext - lam) / lam)
      x = lam * dt
      r1 = 1.0_dp / (1.0_dp + x)
      nsteps = 1 + ceiling(log(1.0e-6_dp) / log(r1))
      t_prev = rod%t
      dt1 = rod%t
      do k = 1, nsteps
        t_prev = rod%t
        call rod_step(rod, dt, 1.0_dp, loss)
        if (k == 1) dt1 = rod%t - t_prev
      end do
      n1 = norm_c(rod, dt1)
      nn = norm_c(rod, rod%t - t_prev)
      bnd = r1**(nsteps - 1) * n1
      nonvac = bnd / (eps * norm_c(rod, rod%t))
      f1a = f1a_ratio(rod, dt, t_prev, rod%t)
      print '(a,a5,a,i0,a,es10.3,a,es10.3,a,es10.3)', '  geom ', merge('slab ', 'cyl  ', geom == 0), &
        ' N = ', nsteps, '  lambda_min = ', lam, '  r1^(N-1) = ', r1**(nsteps - 1), '  F1a max ratio = ', f1a
      call check('E3b F1a last-step backward error <= 10 eps, ' // merge('slab', 'cyl ', geom == 0), f1a <= 1.0_dp, f1a)
      call check('E3b F1b contraction ||dT_N|| <= r1^(N-1)||dT_1||, ' // merge('slab', 'cyl ', geom == 0), &
                 nn <= bnd, nn / bnd)
      call check('E3b F1b is not vacuous (bound >= 1e3 eps ||T||), ' // merge('slab', 'cyl ', geom == 0), &
                 nonvac >= 1.0e3_dp, nonvac)

      ! one extra audited step at (numerical) steady state
      call audit_start(aud, rod, 1.0_dp)
      call rod_step(rod, dt, 1.0_dp, loss)
      call audit_step(aud, rod, dt, loss)
      call audit_result(aud, rod, rr, ss, bb, ratio)
      print '(a,es10.3,a,es10.3,a,es10.3)', '      audited step at steady state: |R| = ', abs(rr), &
        '  S = ', ss, '  bound = ', bb
      call check('E3b audited step at steady state, ' // merge('slab', 'cyl ', geom == 0), ratio <= 1.0_dp, ratio)
    end do
  end subroutine test_steady_march



  !-------------------------------------------------------------------
  ! Phase 3: input validation
  !-------------------------------------------------------------------
  function arrays_same_bits(a, b) result(same)
    real(dp), intent(in) :: a(:), b(:)
    logical :: same
    same = size(a) == size(b)
    if (same) same = all(transfer(a, [0_int64]) == transfer(b, [0_int64]))
  end function arrays_same_bits

  !> rod_init with the 8 real parameters p = [radius, k, rho, cp, h, t_inf, qvol, t_init].
  subroutine try_init(label, geom, n, p, expect)
    character(len=*), intent(in) :: label
    integer, intent(in) :: geom, n, expect
    real(dp), intent(in) :: p(8)
    type(rod_t) :: rod
    integer :: st
    st = -999
    call rod_init(rod, geom, n, p(1), p(2), p(3), p(4), p(5), p(6), p(7), p(8), status=st)
    call check('rod_init ' // label // ' -> status ' // merge('ok ', 'err', expect == rod_ok), &
               st == expect .and. (allocated(rod%t) .eqv. (expect == rod_ok)), real(st, dp))
  end subroutine try_init

  subroutine test_input_validation()
    type(rod_t) :: rod, r0
    real(dp) :: nan, inf, base(8), p(8), loss, dtm, t_save(10), bad_dt(4), bad_th(5)
    real(dp) :: bad_pos(5), bad_fin(3)
    integer :: expect_pos(5), expect_fin(3), i, j, st
    character(len=8) :: pname(8)
    type(result_t) :: res
    integer :: ig, it
    real(dp) :: th(3)

    nan = ieee_value(1.0_dp, ieee_quiet_nan)
    inf = ieee_value(1.0_dp, ieee_positive_inf)
    base = [0.01_dp, 3.0_dp, 1.0e4_dp, 300.0_dp, 100.0_dp, 300.0_dp, 1.0e6_dp, 310.0_dp]
    pname = ['radius  ', 'k       ', 'rho     ', 'cp      ', 'h       ', 't_inf   ', 'qvol    ', 't_init  ']

    print '(a)', 'Input validation (rod_init / rod_step / rod_max_stable_dt through status)'
    call try_init('valid slab n=10', geom_slab, 10, base, rod_ok)
    call try_init('valid cylinder n=10', geom_cylinder, 10, base, rod_ok)
    call try_init('boundary n=1 (slab)', geom_slab, 1, base, rod_ok)
    call try_init('boundary n=1 (cylinder)', geom_cylinder, 1, base, rod_ok)
    call try_init('geometry=2', 2, 10, base, rod_err_geometry)
    call try_init('geometry=-1', -1, 10, base, rod_err_geometry)
    call try_init('n=0', geom_slab, 0, base, rod_err_n)
    call try_init('n=-3', geom_slab, -3, base, rod_err_n)

    ! strictly positive parameters: radius, k, rho, cp; h is >= 0 (h = 0 accepted since Phase 4)
    bad_pos = [0.0_dp, -1.0_dp, nan, inf, -inf]
    expect_pos = [rod_err_radius, rod_err_k, rod_err_rho, rod_err_cp, rod_err_h]
    do i = 1, 5
      do j = 1, 5
        if (i == 5 .and. j == 1) cycle          ! h = 0 is legal
        p = base
        p(i) = bad_pos(j)
        call try_init(trim(pname(i)) // ' bad value #' // char(ichar('0') + j), geom_slab, 10, p, expect_pos(i))
      end do
    end do
    ! finite-only parameters: t_inf, qvol, t_init
    bad_fin = [nan, inf, -inf]
    expect_fin = [rod_err_tinf, rod_err_qvol, rod_err_tinit]
    do i = 6, 8
      do j = 1, 3
        p = base
        p(i) = bad_fin(j)
        call try_init(trim(pname(i)) // ' bad value #' // char(ichar('0') + j), geom_cylinder, 10, p, expect_fin(i - 5))
      end do
    end do
    p = base; p(5) = 0.0_dp
    call try_init('h = 0 accepted (slab)', geom_slab, 10, p, rod_ok)
    call try_init('h = 0 accepted (cylinder)', geom_cylinder, 10, p, rod_ok)
    ! negative t_inf, qvol, t_init are legal numbers
    p = base; p(6) = -50.0_dp; p(7) = -1.0e6_dp; p(8) = -10.0_dp
    call try_init('negative t_inf, qvol, t_init accepted', geom_slab, 10, p, rod_ok)
    ! cap must be finite and > 0 after construction
    p = base; p(1) = 1.0e-200_dp; p(3) = 1.0e-200_dp
    call try_init('cap underflows to 0', geom_slab, 10, p, rod_err_cap)
    p = base; p(3) = 1.0e200_dp; p(4) = 1.0e200_dp
    call try_init('cap overflows to Inf', geom_slab, 10, p, rod_err_cap)

    ! rod_step
    call rod_step(r0, 1.0e-3_dp, 0.5_dp, loss, status=st)
    call check('rod_step on an uninitialised rod -> rod_err_uninit', st == rod_err_uninit, real(st, dp))
    call rod_init(rod, geom_slab, 10, base(1), base(2), base(3), base(4), base(5), base(6), base(7), base(8), status=st)
    t_save = rod%t
    bad_dt = [0.0_dp, -1.0_dp, nan, inf]
    bad_th = [-0.1_dp, 1.1_dp, nan, inf, -inf]
    do j = 1, 4
      call rod_step(rod, bad_dt(j), 0.5_dp, loss, status=st)
      call check('rod_step bad dt #' // char(ichar('0') + j) // ' -> rod_err_dt, state untouched', &
                 st == rod_err_dt .and. arrays_same_bits(rod%t, t_save), real(st, dp))
    end do
    do j = 1, 5
      call rod_step(rod, 1.0e-3_dp, bad_th(j), loss, status=st)
      call check('rod_step bad theta #' // char(ichar('0') + j) // ' -> rod_err_theta, state untouched', &
                 st == rod_err_theta .and. arrays_same_bits(rod%t, t_save), real(st, dp))
    end do
    call rod_step(rod, 1.0e-4_dp, 0.0_dp, loss, status=st)
    call check('rod_step theta = 0 accepted, state advanced', st == rod_ok .and. .not. arrays_same_bits(rod%t, t_save), &
               real(st, dp))
    t_save = rod%t
    call rod_step(rod, 1.0e-3_dp, 1.0_dp, loss, status=st)
    call check('rod_step theta = 1 accepted, state advanced', st == rod_ok .and. .not. arrays_same_bits(rod%t, t_save), &
               real(st, dp))
    dtm = rod_max_stable_dt(rod, nan, status=st)
    call check('rod_max_stable_dt theta=NaN -> rod_err_theta', st == rod_err_theta, real(st, dp))
    dtm = rod_max_stable_dt(rod, -0.1_dp, status=st)
    call check('rod_max_stable_dt theta=-0.1 -> rod_err_theta', st == rod_err_theta, real(st, dp))
    dtm = rod_max_stable_dt(rod, 1.1_dp, status=st)
    call check('rod_max_stable_dt theta=1.1 -> rod_err_theta', st == rod_err_theta, real(st, dp))
    dtm = rod_max_stable_dt(rod, 0.5_dp, status=st)
    call check('rod_max_stable_dt theta=0.5 accepted, huge', st == rod_ok .and. dtm >= huge(1.0_dp), real(st, dp))
    dtm = rod_max_stable_dt(rod, 0.0_dp, status=st)
    call check('rod_max_stable_dt theta=0 accepted, finite positive', st == rod_ok .and. dtm > 0.0_dp .and. dtm < huge(1.0_dp), dtm)

    ! n = 1 run under the frozen energy bound
    th = [0.0_dp, 0.5_dp, 1.0_dp]
    print '(a)', 'n = 1 energy audit (frozen bound, ratio <= 1)'
    call table_header()
    do ig = 1, 2
      do it = 1, 3
        call audit_run(ig - 1, th(it), 1, 500, 1.0e-4_dp, 2000.0_dp, 1.0e8_dp, 400.0_dp, .false., .false., res)
        call table_row('E6 n=1', ig - 1, th(it), 1, 500, res, res%ratio <= 1.0_dp)
      end do
    end do
  end subroutine test_input_validation

  !> input_validate: run-length checks of main/io.
  !-------------------------------------------------------------------
  ! Phase 8.1: rod_init and the floating-point environment (criteria P8-1..P8-3 in the header)
  !-------------------------------------------------------------------
  subroutine env_case(label, geom, n, p, expect)
    character(len=*), intent(in) :: label
    integer, intent(in) :: geom, n, expect
    real(dp), intent(in) :: p(8)
    type(ieee_flag_type), parameter :: fl(3) = [ieee_overflow, ieee_invalid, ieee_divide_by_zero]
    type(rod_t) :: rod
    logical :: h0(3), h1(3), f1(3)
    integer :: st, j
    do j = 1, 3
      call ieee_set_flag(fl(j), .false.)
      call ieee_get_halting_mode(fl(j), h0(j))
    end do
    st = -999
    call rod_init(rod, geom, n, p(1), p(2), p(3), p(4), p(5), p(6), p(7), p(8), status=st)
    do j = 1, 3
      call ieee_get_flag(fl(j), f1(j))
      call ieee_get_halting_mode(fl(j), h1(j))
    end do
    call check('P8-1 ' // label // ': status, flags clear, halting modes unchanged', &
               st == expect .and. .not. any(f1) .and. all(h0 .eqv. h1), real(st, dp))
  end subroutine env_case

  subroutine test_init_fp_environment()
    real(dp) :: base(8), p(8)
    base = [0.01_dp, 3.0_dp, 1.0e4_dp, 300.0_dp, 100.0_dp, 300.0_dp, 1.0e6_dp, 310.0_dp]
    print '(a)', 'rod_init leaves the floating-point environment untouched (P8-1)'
    call env_case('valid slab', geom_slab, 10, base, rod_ok)
    call env_case('valid cylinder', geom_cylinder, 10, base, rod_ok)
    p = base; p(5) = 0.0_dp
    call env_case('h = 0 cylinder', geom_cylinder, 10, p, rod_ok)
    p = base; p(1) = 1.0e160_dp
    call env_case('slab radius 1e160 (accepted)', geom_slab, 10, p, rod_ok)
    p = base; p(3) = 1.0e200_dp; p(4) = 1.0e200_dp
    call env_case('rho = cp = 1e200', geom_slab, 10, p, rod_err_cap)
    p = base; p(1) = 1.0e160_dp
    call env_case('cylinder radius 1e160 (2 pi R^2 overflows)', geom_cylinder, 10, p, rod_err_cap)
    p = base; p(2) = 1.0e307_dp
    call env_case('slab k = 1e307 (k/dr overflows)', geom_slab, 10, p, rod_err_cap)
    p = base; p(1) = 1.0e4_dp; p(5) = 1.7e308_dp
    call env_case('slab h = 1.7e308, radius 1e4 (h*dr overflows)', geom_slab, 10, p, rod_err_cap)
    p = base; p(1) = 1.0e-320_dp
    call env_case('radius 1e-320 (dr denormal)', geom_slab, 10, p, rod_err_cap)
    p = base; p(1) = 1.0e-300_dp; p(3) = 1.0e200_dp; p(4) = 1.0e200_dp
    call env_case('rho = cp = 1e200, radius 1e-300, n = 1', geom_slab, 1, p, rod_err_cap)
  end subroutine test_init_fp_environment

  !> All derived quantities of an accepted rod are finite, cap > 0, dr > 0.
  function derived_sane(rod) result(ok)
    type(rod_t), intent(in) :: rod
    logical :: ok
    ok = all(ieee_is_finite(rod%cap)) .and. all(ieee_is_finite(rod%g_e)) .and. all(ieee_is_finite(rod%g_w)) &
         .and. all(ieee_is_finite(rod%vol)) .and. ieee_is_finite(rod%g_b) .and. ieee_is_finite(rod%u) &
         .and. ieee_is_finite(rod%dr)
    if (ok) ok = all(rod%cap > 0.0_dp) .and. rod%dr > 0.0_dp
  end function derived_sane

  !> Park-Miller minimal-standard generator, uniform in (0,1).
  function lcg_uniform(state) result(u)
    integer(int64), intent(inout) :: state
    real(dp) :: u
    state = mod(state * 16807_int64, 2147483647_int64)
    u = real(state, dp) / 2147483647.0_dp
  end function lcg_uniform

  subroutine test_init_range()
    type(rod_t) :: rod
    real(dp) :: p(8), vals(3), hv(4), x
    integer :: ia, ib, ic, id, ie, in_, ig, st, nbad, ncase, nvio, nacc, nrej, isweep, j, nsamp, nn(2), ndis
    real(dp) :: lo_e, hi_e
    integer(int64) :: state
    vals = [1.0e-30_dp, 1.0_dp, 1.0e30_dp]
    hv = [0.0_dp, 1.0e-30_dp, 1.0_dp, 1.0e30_dp]
    nn = [1, 1000]
    print '(a)', 'rod_init acceptance region and exception sweep (P8-2, P8-3)'
    ncase = 0; nbad = 0
    do ig = 0, 1
      do in_ = 1, 2
        do ia = 1, 3; do ib = 1, 3; do ic = 1, 3; do id = 1, 3; do ie = 1, 4
          p = [vals(ia), vals(ib), vals(ic), vals(id), hv(ie), 300.0_dp, 1.0e6_dp, 310.0_dp]
          call rod_init(rod, ig, nn(in_), p(1), p(2), p(3), p(4), p(5), p(6), p(7), p(8), status=st)
          ncase = ncase + 1
          if (st /= rod_ok) then
            nbad = nbad + 1
          else if (.not. derived_sane(rod)) then
            nbad = nbad + 1
          end if
        end do; end do; end do; end do; end do
      end do
    end do
    call check('P8-2 acceptance region (1296 cases): none rejected, all derived quantities sane', &
               nbad == 0 .and. ncase == 1296, real(nbad, dp))

    state = 12345_int64
    nvio = 0; nacc = 0; nrej = 0; nsamp = 0; ndis = 0
    do isweep = 1, 2
      lo_e = merge(-320.0_dp, -120.0_dp, isweep == 1)
      hi_e = merge(308.0_dp, 120.0_dp, isweep == 1)
      do j = 1, 20000
        do ia = 1, 5
          x = lcg_uniform(state)
          p(ia) = 10.0_dp**(lo_e + (hi_e - lo_e) * x)
        end do
        x = lcg_uniform(state)
        if (x < 0.125_dp) p(5) = 0.0_dp
        p(6) = 300.0_dp; p(7) = 1.0e6_dp; p(8) = 310.0_dp
        x = lcg_uniform(state)
        in_ = 1 + int(20.0_dp * x)
        x = lcg_uniform(state)
        ig = int(2.0_dp * x)
        call rod_init(rod, ig, in_, p(1), p(2), p(3), p(4), p(5), p(6), p(7), p(8), status=st)
        nsamp = nsamp + 1
        if (st == rod_ok) then
          nacc = nacc + 1
          if (.not. derived_sane(rod)) nvio = nvio + 1
          if (rod%n >= 2) then
            if (.not. (all(rod%g_e(1:rod%n - 1) > 0.0_dp) .and. all(rod%g_w(2:rod%n) > 0.0_dp))) ndis = ndis + 1
          end if
        else if (st == rod_err_cap) then
          nrej = nrej + 1
        else
          nvio = nvio + 1
        end if
      end do
    end do
    print '(a,i0,a,i0,a,i0)', '  sweep samples = ', nsamp, '  accepted = ', nacc, '  rejected (rod_err_cap) = ', nrej
    call check('P8-3 exception sweep (40000 sets): violations = 0', nvio == 0 .and. nsamp == 40000, real(nvio, dp))
    call check('P8-6 no accepted rod has a conductance underflowed to 0: violations = 0', ndis == 0, real(ndis, dp))
  end subroutine test_init_range

  subroutine test_io_validation()
    type(input_t) :: inp
    integer :: ns, st
    real(dp) :: nan, inf

    nan = ieee_value(1.0_dp, ieee_quiet_nan)
    inf = ieee_value(1.0_dp, ieee_positive_inf)
    print '(a)', 'Run-parameter validation (io)'
    inp = input_t(); inp%dt = 1.0e-3_dp; inp%t_end = 0.5_dp
    call input_validate(inp, ns, status=st)
    call check('t_end/dt = 500 accepted', st == io_ok .and. ns == 500, real(ns, dp))
    inp%dt = 0.1_dp; inp%t_end = 0.3_dp
    call input_validate(inp, ns, status=st)
    call check('t_end=0.3, dt=0.1 (ratio 2.9999999999999996) accepted -> 3', st == io_ok .and. ns == 3, real(ns, dp))
    inp%dt = 1.0_dp; inp%t_end = 1.0_dp
    call input_validate(inp, ns, status=st)
    call check('nsteps = 1 boundary accepted', st == io_ok .and. ns == 1, real(ns, dp))
    inp%dt = 1.0e-3_dp; inp%t_end = 0.5004_dp
    call input_validate(inp, ns, status=st)
    call check('t_end/dt = 500.4 rejected', st == io_err_ratio, real(st, dp))
    inp%dt = 1.0_dp; inp%t_end = 0.4_dp
    call input_validate(inp, ns, status=st)
    call check('t_end/dt = 0.4 (nint = 0) rejected', st == io_err_ratio .or. st == io_err_nsteps, real(st, dp))
    inp%dt = 1.0_dp; inp%t_end = 0.0_dp
    call input_validate(inp, ns, status=st)
    call check('t_end = 0 rejected', st == io_err_t_end, real(st, dp))
    inp%t_end = -1.0_dp
    call input_validate(inp, ns, status=st)
    call check('t_end < 0 rejected', st == io_err_t_end, real(st, dp))
    inp%t_end = nan
    call input_validate(inp, ns, status=st)
    call check('t_end = NaN rejected', st == io_err_t_end, real(st, dp))
    inp%t_end = inf
    call input_validate(inp, ns, status=st)
    call check('t_end = Inf rejected', st == io_err_t_end, real(st, dp))
    inp%t_end = 1.0_dp
    inp%dt = 0.0_dp
    call input_validate(inp, ns, status=st)
    call check('dt = 0 rejected', st == io_err_dt, real(st, dp))
    inp%dt = nan
    call input_validate(inp, ns, status=st)
    call check('dt = NaN rejected', st == io_err_dt, real(st, dp))
    inp%dt = -1.0_dp
    call input_validate(inp, ns, status=st)
    call check('dt < 0 rejected', st == io_err_dt, real(st, dp))
    inp%dt = 1.0_dp; inp%t_end = 1.0e10_dp
    call input_validate(inp, ns, status=st)
    call check('nsteps = 1e10 > huge(0) rejected (before nint)', st == io_err_nsteps, real(st, dp))
    inp%dt = 1.0e-300_dp; inp%t_end = 1.0e300_dp
    call input_validate(inp, ns, status=st)
    call check('t_end/dt overflowing double rejected without trap', st == io_err_nsteps, real(st, dp))
    inp%dt = 1.0_dp; inp%t_end = 10.0_dp; inp%output_every = 0
    call input_validate(inp, ns, status=st)
    call check('output_every = 0 rejected', st == io_err_output_every, real(st, dp))
    inp%output_every = -5
    call input_validate(inp, ns, status=st)
    call check('output_every < 0 rejected', st == io_err_output_every, real(st, dp))
    inp%output_every = 1
    call input_validate(inp, ns, status=st)
    call check('output_every = 1 boundary accepted', st == io_ok .and. ns == 10, real(ns, dp))
  end subroutine test_io_validation


  !-------------------------------------------------------------------
  ! Phase 4 helpers
  !-------------------------------------------------------------------
  !> dt for a target L = lambda_G*dt.
  function dt_for_l(rod, l) result(dt)
    type(rod_t), intent(in) :: rod
    real(dp), intent(in) :: l
    real(dp) :: dt
    dt = l / (2.0_dp / rod_max_stable_dt(rod, 0.0_dp))
  end function dt_for_l

  function lbl(prefix, geom, theta, l) result(str)
    character(len=*), intent(in) :: prefix
    integer, intent(in) :: geom
    real(dp), intent(in) :: theta, l
    character(len=80) :: str
    write(str, '(a,a,a,f4.2,a,es8.1)') prefix, merge(' slab', ' cyl ', geom == 0), ' theta=', theta, ' L=', l
  end function lbl

  !> I1 and I3: insulated rod, uniform T, without and with a uniform source.
  subroutine test_insulated_uniform()
    integer :: geom, ic, k, ns
    real(dp) :: thc(5), lc(5), theta, dt, loss, maxdev, maxloss, t0, tex, tmax, tol, lam, qv
    type(rod_t) :: rod
    integer, parameter :: nsteps = 200
    thc = [0.0_dp, 0.5_dp, 0.5_dp, 1.0_dp, 1.0_dp]
    lc  = [1.9_dp, 0.1_dp, 3.9_dp, 1.0e-2_dp, 1.0e3_dp]
    t0 = 400.0_dp
    qv = 1.0e8_dp
    print '(a)', 'I1/I3 insulated rod (h = 0), uniform temperature, without / with uniform source'
    do ns = 1, 2
      do geom = 0, 1
        do ic = 1, 5
          theta = thc(ic)
          call rod_init(rod, geom, 50, a_radius, a_k, a_rho, a_cp, 0.0_dp, 1.0e3_dp, &
                        merge(0.0_dp, qv, ns == 1), t0)
          dt = dt_for_l(rod, lc(ic))
          lam = 2.0_dp / rod_max_stable_dt(rod, 0.0_dp)
          maxloss = 0.0_dp
          do k = 1, nsteps
            call rod_step(rod, dt, theta, loss)
            if (abs(loss) > maxloss) maxloss = abs(loss)
          end do
          tex = t0 + rod%qvol * (real(nsteps, dp) * dt) / (a_rho * a_cp)
          tmax = max(t0, tex)
          maxdev = maxval(abs(rod%t - tex))
          if (ns == 1) then
            tol = real(nsteps, dp) * 20.0_dp * eps * tmax * (2.0_dp + theta * lam * dt)
          else
            tol = (real(nsteps, dp) * 20.0_dp * (3.0_dp + theta * lam * dt) + 4.0_dp) * eps * tmax
          end if
          call check(trim(lbl(merge('I1', 'I3', ns == 1), geom, theta, lc(ic))) // ' max|T-Texact|/tol', &
                     maxdev <= tol .and. .not. (maxloss > 0.0_dp), maxdev / tol)
        end do
      end do
    end do
  end subroutine test_insulated_uniform

  !> Smallest nonzero eigenvalue lambda_2 of C^-1 G of an insulated rod: inverse iteration on
  !> (G + sigma C), deflating the uniform mode at every iteration (400 iterations).
  function lambda_two(rod) result(lam)
    type(rod_t), intent(in) :: rod
    real(dp) :: lam
    real(dp) :: v(rod%n), x(rod%n), gv(rod%n), sigma, c(rod%n), d(rod%n), di, lo, w
    integer :: it, i, n
    n = rod%n
    sigma = 1.0e-2_dp
    do i = 1, n
      v(i) = cos(2.3_dp * real(i, dp)) + 0.3_dp * sin(7.1_dp * real(i, dp))
    end do
    do it = 1, 400
      v = v - sum(rod%cap * v) / sum(rod%cap)
      ! solve (G + sigma C) x = C v with an independent Thomas
      di = rod%g_e(1) + rod%g_w(1) + sigma * rod%cap(1)
      c(1) = -rod%g_e(1) / di
      d(1) = rod%cap(1) * v(1) / di
      do i = 2, n
        di = rod%g_e(i) + rod%g_w(i) + sigma * rod%cap(i)
        if (i == n) di = di + rod%g_b
        lo = -rod%g_w(i)
        w = di - lo * c(i - 1)
        c(i) = -rod%g_e(i) / w
        d(i) = (rod%cap(i) * v(i) - lo * d(i - 1)) / w
      end do
      x(n) = d(n)
      do i = n - 1, 1, -1
        x(i) = d(i) - c(i) * x(i + 1)
      end do
      x = x - sum(rod%cap * x) / sum(rod%cap)
      v = x / sqrt(sum(rod%cap * x * x))
    end do
    gv = g_times(rod, v)
    lam = sum(v * gv) / sum(rod%cap * v * v)
  end function lambda_two

  !> I2 and I4: insulated rod relaxing from a non-uniform state.
  subroutine test_insulated_relax()
    integer, parameter :: n = 50, nsteps = 100
    integer :: geom, i, k, ic
    type(rod_t) :: ra, rb
    type(audit_t) :: aud
    real(dp) :: t0(n), tmean, loss, dt, lam2, r1, e0, decay, tmax, tol, dev, lam, l, ss, bb, rr, ratio
    real(dp) :: thc(3), lc(3), theta, tex_shift
    real(dp), parameter :: qv = 1.0e8_dp
    do i = 1, n
      t0(i) = 350.0_dp + 50.0_dp * cos(2.3_dp * real(i, dp)) + 20.0_dp * sin(5.1_dp * real(i, dp))
    end do
    print '(a)', 'I2 insulated, non-uniform, no source, theta = 1, dt = 1, 100 steps -> uniform mean temperature'
    do geom = 0, 1
      call rod_init(ra, geom, n, a_radius, a_k, a_rho, a_cp, 0.0_dp, 1.0e3_dp, 0.0_dp, 300.0_dp)
      ra%t = t0
      tmean = ksum(ra%cap * t0) / ksum(ra%cap)
      lam2 = lambda_two(ra)
      r1 = 1.0_dp / (1.0_dp + lam2 * 1.0_dp)
      e0 = norm_c(ra, t0 - tmean)
      tmax = maxval(t0)
      lam = 2.0_dp / rod_max_stable_dt(ra, 0.0_dp)
      call audit_start(aud, ra, 1.0_dp)
      do k = 1, nsteps
        call rod_step(ra, 1.0_dp, 1.0_dp, loss)
        call audit_step(aud, ra, 1.0_dp, loss)
      end do
      decay = r1**nsteps * e0 / sqrt(minval(ra%cap))
      tol = decay + real(nsteps, dp) * 20.0_dp * eps * tmax * (2.0_dp + lam) + 2.0_dp * eps * tmax
      dev = maxval(abs(ra%t - tmean))
      call audit_result(aud, ra, rr, ss, bb, ratio)
      print '(a,a5,a,es10.3,a,es10.3,a,es10.3,a,es10.3)', '  geom ', merge('slab ', 'cyl  ', geom == 0), &
        ' lambda_2 = ', lam2, '  max|T-Tmean| = ', dev, '  tol = ', tol, '  energy ratio = ', ratio
      call check('I2 relaxation to the mean, ' // merge('slab', 'cyl ', geom == 0), dev <= tol, dev / tol)
      call check('I2 energy conserved under the frozen bound, ' // merge('slab', 'cyl ', geom == 0), ratio <= 1.0_dp, ratio)
    end do

    print '(a)', 'I4 insulated, non-uniform, with source = run without source + qvol t/(rho cp)'
    thc = [0.0_dp, 0.5_dp, 1.0_dp]
    lc = [1.9_dp, 3.9_dp, 50.0_dp]
    do geom = 0, 1
      do ic = 1, 3
        theta = thc(ic)
        call rod_init(ra, geom, n, a_radius, a_k, a_rho, a_cp, 0.0_dp, 1.0e3_dp, 0.0_dp, 300.0_dp)
        call rod_init(rb, geom, n, a_radius, a_k, a_rho, a_cp, 0.0_dp, 1.0e3_dp, qv, 300.0_dp)
        ra%t = t0
        rb%t = t0
        dt = dt_for_l(ra, lc(ic))
        lam = 2.0_dp / rod_max_stable_dt(ra, 0.0_dp)
        l = lam * dt
        do k = 1, nsteps
          call rod_step(ra, dt, theta, loss)
          call rod_step(rb, dt, theta, loss)
        end do
        tex_shift = qv * (real(nsteps, dp) * dt) / (a_rho * a_cp)
        tmax = maxval(rb%t)
        dev = maxval(abs(rb%t - ra%t - tex_shift))
        tol = 2.0_dp * (real(nsteps, dp) * 20.0_dp * (3.0_dp + theta * l) + 4.0_dp) * eps * tmax
        call check(trim(lbl('I4', geom, theta, lc(ic))) // ' max|dT - qt/(rho cp)|/tol', dev <= tol, dev / tol)
      end do
    end do
  end subroutine test_insulated_relax

  !> I5: insulated slab, cosine mode.
  subroutine test_insulated_slab_mode()
    integer :: i, k, ith, n, nsteps
    type(rod_t) :: rod
    real(dp) :: theta, dt, x, g, lam_d, a, tm, t_end, dr, loss, err, tol, e(3), p, lam, tmax
    real(dp), allocatable :: tref(:), v(:), tcont(:)
    real(dp), parameter :: pi_ = 3.14159265358979323846_dp
    character(len=16) :: nm
    real(dp) :: lo_p(3), hi_p(3)
    tm = 2.0_dp; a = 1.0_dp
    lo_p = [0.9_dp, 0.9_dp, 1.8_dp]
    hi_p = [1.2_dp, 1.2_dp, 2.3_dp]
    n = 40
    t_end = 0.192_dp
    print '(a)', 'I5 insulated slab, T = Tm + A cos(pi x/R): discrete-eigenvalue reference (temporal part isolated)'
    do ith = 1, 3
      select case (ith)
      case (1); theta = 0.0_dp; nm = 'explicit'
      case (2); theta = 1.0_dp; nm = 'implicit'
      case default; theta = 0.5_dp; nm = 'Crank-Nicolson'
      end select
      do k = 1, 3
        dt = 2.4e-4_dp / 2.0_dp**(k - 1)
        nsteps = nint(t_end / dt)
        call rod_init(rod, geom_slab, n, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp)
        dr = 1.0_dp / real(n, dp)
        allocate(v(n), tref(n))
        v = cos(pi_ * rod%r_cell)
        rod%t = tm + a * v
        do i = 1, nsteps
          call rod_step(rod, dt, theta, loss)
        end do
        lam_d = 4.0_dp / dr**2 * sin(pi_ * dr / 2.0_dp)**2
        tref = tm + a * exp(-lam_d * real(nsteps, dp) * dt) * v
        e(k) = maxval(abs(rod%t - tref))
        if (k == 1) then
          ! (i) exact amplification factor
          x = lam_d * dt
          g = (1.0_dp - (1.0_dp - theta) * x) / (1.0_dp + theta * x)
          tref = tm + a * g**nsteps * v
          err = maxval(abs(rod%t - tref))
          lam = 2.0_dp / rod_max_stable_dt(rod, 0.0_dp)
          tmax = tm + a
          tol = (real(nsteps, dp) * 20.0_dp * (2.0_dp + theta * lam * dt) + 2.0_dp * real(nsteps, dp) + 10.0_dp) * eps * tmax
          call check('I5(i) ' // trim(nm) // ': numerical = Tm + A g^N v (round-off only), err/tol', err <= tol, err / tol)
        end if
        deallocate(v, tref)
      end do
      p = order(e(2), e(3))
      call check('I5 temporal order ' // trim(nm) // ' (vs exp(-lambda_d t)), finest pair', &
                 p > lo_p(ith) .and. p < hi_p(ith), p)
    end do

    print '(a)', 'I5(ii) spatial order against the continuous solution (Crank-Nicolson, dt = 1e-5, t = 0.1)'
    block
      real(dp) :: es(4)
      integer :: nn
      do i = 1, 4
        nn = 10 * 2**(i - 1)
        call rod_init(rod, geom_slab, nn, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp)
        rod%t = tm + a * cos(pi_ * rod%r_cell)
        dt = 1.0e-5_dp
        nsteps = nint(0.1_dp / dt)
        do k = 1, nsteps
          call rod_step(rod, dt, 0.5_dp, loss)
        end do
        tcont = tm + a * exp(-pi_**2 * real(nsteps, dp) * dt) * cos(pi_ * rod%r_cell)
        es(i) = maxval(abs(rod%t - tcont))
        print '(a,i4,a,es11.4)', '   n = ', nn, '  max error = ', es(i)
      end do
      p = order(es(3), es(4))
      call check('I5(ii) spatial order vs continuous solution, finest pair in [1.9, 2.1]', p > 1.9_dp .and. p < 2.1_dp, p)
    end block
  end subroutine test_insulated_slab_mode

  !> I6: insulated cylinder, J0 mode (analytical formulas live here, not in analytical.f90).
  subroutine test_insulated_cylinder_mode()
    integer :: i, k, nn, nsteps
    type(rod_t) :: rod
    real(dp) :: lo, hi, mid, zeta, es(4), dt, loss, p, tm, a
    real(dp), allocatable :: tcont(:)
    tm = 2.0_dp; a = 1.0_dp
    lo = 3.0_dp; hi = 4.5_dp                      ! J1(3) > 0 > J1(4.5)
    do i = 1, 200
      mid = 0.5_dp * (lo + hi)
      if (bessel_j1(mid) > 0.0_dp) then
        lo = mid
      else
        hi = mid
      end if
    end do
    zeta = 0.5_dp * (lo + hi)
    call check('I6 first positive root of J1 (3.8317...), |zeta - 3.8317059702| ', abs(zeta - 3.8317059702_dp) < 1.0e-9_dp, &
               abs(zeta - 3.8317059702_dp))
    print '(a)', 'I6 insulated cylinder, T = Tm + A J0(zeta r/R) (Crank-Nicolson, dt = 1e-5, t = 0.05); ' // &
                 'covers ONLY the insulated cylinder (gap C8: transient cylinder with h > 0 has no reference)'
    do i = 1, 4
      nn = 10 * 2**(i - 1)
      call rod_init(rod, geom_cylinder, nn, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp)
      do k = 1, nn
        rod%t(k) = tm + a * bessel_j0(zeta * rod%r_cell(k))
      end do
      dt = 1.0e-5_dp
      nsteps = nint(0.05_dp / dt)
      do k = 1, nsteps
        call rod_step(rod, dt, 0.5_dp, loss)
      end do
      allocate(tcont(nn))
      do k = 1, nn
        tcont(k) = tm + a * exp(-zeta**2 * real(nsteps, dp) * dt) * bessel_j0(zeta * rod%r_cell(k))
      end do
      es(i) = maxval(abs(rod%t - tcont))
      deallocate(tcont)
      print '(a,i4,a,es11.4)', '   n = ', nn, '  max error = ', es(i)
    end do
    p = order(es(3), es(4))
    call check('I6 spatial order vs J0 solution, finest pair in [1.8, 2.3]', p > 1.8_dp .and. p < 2.3_dp, p)
  end subroutine test_insulated_cylinder_mode

  !> B7 and B8: surface temperature and regression against the old formulas.
  subroutine test_surface_temperature()
    type(rod_t) :: rod
    real(dp) :: ts, beta, tn, tinf, area, u_old, g_old, ts_old, e_flux, hh(4), worst_g, worst_ts, fac, dr, kk(3)
    integer :: geom, i, j, n
    real(dp), parameter :: pi_ = 3.14159265358979323846_dp
    ! B7
    do geom = 0, 1
      call rod_init(rod, geom, 20, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 5.0_dp, 0.0_dp, 7.0_dp)
      rod%t(20) = 7.25_dp
      ts = rod_surface_temperature(rod)
      call check('B7 h = 0: ts == T_n bitwise, no NaN, ' // merge('slab', 'cyl ', geom == 0), &
                 same_bits(ts, rod%t(20)), ts)
      call rod_init(rod, geom, 20, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0e12_dp, 5.0_dp, 0.0_dp, 7.0_dp)
      ts = rod_surface_temperature(rod)
      tn = rod%t(20); tinf = rod%t_inf
      beta = rod%h * rod%dr / (2.0_dp * rod%k)
      call check('B7 h = 1e12: ts -> t_inf, ' // merge('slab', 'cyl ', geom == 0), &
                 abs(ts - tinf) <= 2.0_dp * abs(tn - tinf) / beta + 4.0_dp * eps * max(abs(tn), abs(tinf)), &
                 abs(ts - tinf))
      hh = [0.1_dp, 1.0_dp, 10.0_dp, 100.0_dp]
      do i = 1, 4
        call rod_init(rod, geom, 10, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, hh(i), 0.0_dp, 0.0_dp, 1.0_dp)
        ts = rod_surface_temperature(rod)
        e_flux = abs(rod%u * (1.0_dp - 0.0_dp) - rod%h * (ts - 0.0_dp)) / (rod%u * 1.0_dp)
        call check('B7 flux balance u(Tn-Tinf) = h(ts-Tinf), ' // merge('slab', 'cyl ', geom == 0) // ' h=' // &
                   trim(adjustl(fmt_h(hh(i)))), e_flux <= 1.0e-14_dp, e_flux)
      end do
    end do
    ! B8: old formulas, evaluated here, against the new ones
    worst_g = 0.0_dp; worst_ts = 0.0_dp
    kk = [0.5_dp, 3.0_dp, 40.0_dp]
    do geom = 0, 1
      fac = merge(1.0_dp, 2.0_dp * pi_, geom == 0)
      do j = 1, 3
        do n = 5, 200, 45
          do i = 1, 10
            call rod_init(rod, geom, n, 0.01_dp, kk(j), 7000.0_dp, 500.0_dp, 10.0_dp**(i - 4), 300.0_dp, 0.0_dp, 450.0_dp)
            dr = 0.01_dp / real(n, dp)
            area = fac * merge(1.0_dp, 0.01_dp, geom == 0)
            u_old = 1.0_dp / (0.5_dp * dr / kk(j) + 1.0_dp / rod%h)
            g_old = area * u_old
            ts_old = rod%t_inf + (g_old / area / rod%h) * (rod%t(n) - rod%t_inf)
            worst_g = max(worst_g, abs(rod%g_b / g_old - 1.0_dp))
            worst_ts = max(worst_ts, abs(rod_surface_temperature(rod) - ts_old) / max(abs(rod%t(n)), abs(rod%t_inf)))
          end do
        end do
      end do
    end do
    call check('B8 old vs new g_b, max relative difference <= 1e-14', worst_g <= 1.0e-14_dp, worst_g)
    call check('B8 old vs new ts, max difference / max(|T_n|,|t_inf|) <= 1e-14', worst_ts <= 1.0e-14_dp, worst_ts)
  end subroutine test_surface_temperature

  function fmt_h(h) result(str)
    real(dp), intent(in) :: h
    character(len=12) :: str
    write(str, '(es9.2)') h
  end function fmt_h

  !> Small-h continuity: linear approach to the h = 0 solution.
  subroutine test_small_h()
    integer, parameter :: n = 20, nsteps = 200
    real(dp) :: hs(3), d(3), tref(n), loss, dt
    type(rod_t) :: r0, rh
    integer :: i, k
    real(dp), parameter :: pi_ = 3.14159265358979323846_dp
    hs = [1.0e-6_dp, 1.0e-8_dp, 1.0e-10_dp]
    dt = 1.0e-3_dp
    call rod_init(r0, geom_slab, n, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp)
    r0%t = 1.0_dp + 0.5_dp * cos(pi_ * r0%r_cell) + 0.2_dp * r0%r_cell
    tref = r0%t
    do k = 1, nsteps
      call rod_step(r0, dt, 0.5_dp, loss)
    end do
    do i = 1, 3
      call rod_init(rh, geom_slab, n, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, hs(i), 0.0_dp, 0.0_dp, 1.0_dp)
      rh%t = tref
      do k = 1, nsteps
        call rod_step(rh, dt, 0.5_dp, loss)
      end do
      d(i) = maxval(abs(rh%t - r0%t))
      print '(a,es9.2,a,es11.4,a,es11.4)', '   h = ', hs(i), '  D = max|T_h - T_0| = ', d(i), '  D/h = ', d(i) / hs(i)
    end do
    call check('small h: D(1e-8)/h within 1% of D(1e-6)/h (linear)', &
               abs(d(2) / hs(2) - d(1) / hs(1)) <= 0.01_dp * d(1) / hs(1), abs(d(2) / hs(2) / (d(1) / hs(1)) - 1.0_dp))
    call check('small h: D(1e-10)/h within 1% of D(1e-6)/h (linear)', &
               abs(d(3) / hs(3) - d(1) / hs(1)) <= 0.01_dp * d(1) / hs(1), abs(d(3) / hs(3) / (d(1) / hs(1)) - 1.0_dp))
  end subroutine test_small_h


  !-------------------------------------------------------------------
  ! Phase 5: stability tests
  !-------------------------------------------------------------------
  !> Power iteration on S = C^-1/2 G C^-1/2; returns the Rayleigh quotient and the
  !> eigenvector in temperature space (v_T = C^-1/2 v_S).
  subroutine top_eigen(rod, lam, vt)
    type(rod_t), intent(in) :: rod
    real(dp), intent(out) :: lam, vt(:)
    real(dp) :: v(rod%n), w(rod%n), sc(rod%n)
    integer :: it, i
    sc = sqrt(rod%cap)
    do i = 1, rod%n
      v(i) = merge(1.0_dp, -1.0_dp, mod(i, 2) == 0) + 0.1_dp * sin(real(i, dp))
    end do
    v = v / sqrt(sum(v * v))
    lam = 0.0_dp
    do it = 1, 50000
      w = g_times(rod, v / sc) / sc
      lam = sum(v * w)
      v = w / sqrt(sum(w * w))
    end do
    vt = v / sc
  end subroutine top_eigen

  subroutine test_stability_eigen()
    integer :: ig, in_, ih, n, k, ic, ithc, nn(4), j
    real(dp) :: hs(5), lam, dmax, lam_g, vt(100), dt, th(2), fac(2), norm0, normn, loss
    integer, parameter :: nsteps = 3000
    type(rod_t) :: rod
    logical :: ok1, ok2, ok3
    integer :: nbad
    real(dp) :: worst_lo, worst_hi, worst_g
    nn = [3, 10, 30, 100]
    hs = [0.0_dp, 1.0e-3_dp, 1.0_dp, 1.0e2_dp, 1.0e6_dp]
    nbad = 0
    worst_lo = huge(1.0_dp); worst_hi = 0.0_dp; worst_g = huge(1.0_dp)
    print '(a)', 'S1 lambda bounds: d_max <= lambda_exact <= lambda_G <= 2 lambda_exact'
    do ig = 0, 1
      do in_ = 1, 4
        do ih = 1, 5
          n = nn(in_)
          call rod_init(rod, ig, n, a_radius, a_k, a_rho, a_cp, hs(ih), a_tinf, 0.0_dp, a_tinf)
          call top_eigen(rod, lam, vt(1:n))
          dmax = maxval(((rod%g_e + rod%g_w) + merge(rod%g_b, 0.0_dp, [(j == n, j = 1, n)])) / rod%cap)
          lam_g = 2.0_dp / rod_max_stable_dt(rod, 0.0_dp)
          ok1 = dmax <= lam * (1.0_dp + 1.0e-12_dp)
          ok2 = lam <= lam_g * (1.0_dp + 1.0e-12_dp)
          ok3 = lam_g <= 2.0_dp * lam * (1.0_dp + 1.0e-12_dp)
          if (.not. (ok1 .and. ok2 .and. ok3)) then
            nbad = nbad + 1
            print '(a,i0,a,i0,a,es9.2,a,3es12.4)', '   VIOLATION geom ', ig, ' n ', n, ' h ', hs(ih), &
              ' d_max, lam, lam_G =', dmax, lam, lam_g
          end if
          worst_lo = min(worst_lo, lam / dmax)
          worst_hi = max(worst_hi, lam / lam_g)
          worst_g = min(worst_g, lam_g / lam)
        end do
      end do
    end do
    call check('S1 all 2x4x5 cases satisfy d_max <= lambda <= lambda_G <= 2 lambda (violations)', nbad == 0, real(nbad, dp))
    print '(a,es10.3,a,es10.3,a,es10.3)', '   min lambda/d_max = ', worst_lo, '   max lambda/lambda_G = ', worst_hi, &
      '   min lambda_G/lambda = ', worst_g

    ! S2 sharp threshold
    th = [0.0_dp, 0.25_dp]
    fac = [0.98_dp, 1.02_dp]
    print '(a)', 'S2 sharp stability threshold from the top eigenvector (3000 steps)'
    nbad = 0
    do ig = 0, 1
      do in_ = 3, 4
        do ih = 1, 2
          n = nn(in_)
          do ithc = 1, 2
            call rod_init(rod, ig, n, a_radius, a_k, a_rho, a_cp, merge(0.0_dp, 1.0e2_dp, ih == 1), 0.0_dp, 0.0_dp, 0.0_dp)
            call top_eigen(rod, lam, vt(1:n))
            do ic = 1, 2
              rod%t = vt(1:n)
              norm0 = norm_c(rod, rod%t)
              dt = fac(ic) * 2.0_dp / ((1.0_dp - 2.0_dp * th(ithc)) * lam)
              do k = 1, nsteps
                call rod_step(rod, dt, th(ithc), loss)
              end do
              normn = norm_c(rod, rod%t)
              if (ic == 1) then
                ok1 = normn <= 1.0e-6_dp * norm0
              else
                ok1 = normn >= 1.0e6_dp * norm0
              end if
              if (.not. ok1) then
                nbad = nbad + 1
                print '(a,i0,a,i0,a,i0,a,f5.2,a,f5.2,a,es10.3)', '   FAIL geom ', ig, ' n ', n, ' h-case ', ih, ' theta ', &
                  th(ithc), ' dt/dt* ', fac(ic), ' norm ratio ', normn / norm0
              end if
            end do
          end do
        end do
      end do
    end do
    call check('S2 decays at 0.98 dt*, grows at 1.02 dt* (failing cases of 64)', nbad == 0, real(nbad, dp))
  end subroutine test_stability_eigen

  !> Step matrix M (column j = rod_step applied to the unit vector e_j), no source, h = 0.
  function step_matrix(geom, n, theta, dt_in, scale_rule) result(m)
    integer, intent(in) :: geom, n, scale_rule
    real(dp), intent(in) :: theta, dt_in
    real(dp) :: m(n, n)
    type(rod_t) :: rod
    real(dp) :: loss, dt
    integer :: j
    call rod_init(rod, geom, n, a_radius, a_k, a_rho, a_cp, 0.0_dp, a_tinf, 0.0_dp, 0.0_dp)
    dt = dt_in
    if (scale_rule == 1) dt = dt_in * rod_max_monotone_dt(rod, theta)          ! multiple of dt_m(theta)
    if (scale_rule == 2) dt = dt_in * rod_max_monotone_dt(rod, 0.0_dp)         ! multiple of dt_m(0)
    do j = 1, n
      rod%t = 0.0_dp
      rod%t(j) = 1.0_dp
      call rod_step(rod, dt, theta, loss)
      m(:, j) = rod%t
    end do
  end function step_matrix

  subroutine test_monotone()
    integer :: ig, it
    real(dp) :: th(3), mn, dtm
    type(rod_t) :: rod
    integer, parameter :: n = 20
    th = [0.0_dp, 0.5_dp, 1.0_dp]
    print '(a)', 'S3 monotonicity (step matrix entries >= 0), h = 0'
    do ig = 0, 1
      do it = 1, 3
        if (it < 3) then
          mn = minval(step_matrix(ig, n, th(it), 1.0_dp, 1))
          call check('S3a ' // trim(lbl('', ig, th(it), 1.0_dp)) // ' dt = dt_m, min entry >= -20 eps', mn >= -20.0_dp * eps, mn)
          mn = minval(step_matrix(ig, n, th(it), 0.5_dp, 1))
          call check('S3a ' // trim(lbl('', ig, th(it), 0.5_dp)) // ' dt = dt_m/2, min entry >= -20 eps', mn >= -20.0_dp * eps, mn)
        else
          mn = minval(step_matrix(ig, n, 1.0_dp, 1.0e6_dp, 0))
          call check('S3a ' // trim(lbl('', ig, 1.0_dp, 1.0_dp)) // ' dt = 1e6 s, min entry >= -20 eps', mn >= -20.0_dp * eps, mn)
        end if
      end do
      mn = minval(step_matrix(ig, n, 0.5_dp, 10.0_dp, 1))
      call check('S3b Crank-Nicolson at 10 dt_m has a negative entry < -1e-2 (known behaviour), ' // &
                 merge('slab', 'cyl ', ig == 0), mn < -1.0e-2_dp, mn)
      mn = minval(step_matrix(ig, n, 1.0_dp, 1000.0_dp, 2))
      call check('S3c theta = 1 at 1000 x dt_m(0): min entry >= -20 eps, ' // merge('slab', 'cyl ', ig == 0), &
                 mn >= -20.0_dp * eps, mn)
      call rod_init(rod, ig, n, a_radius, a_k, a_rho, a_cp, 0.0_dp, a_tinf, 0.0_dp, 0.0_dp)
      dtm = rod_max_monotone_dt(rod, 1.0_dp)
      call check('rod_max_monotone_dt(theta = 1) is huge, ' // merge('slab', 'cyl ', ig == 0), dtm >= huge(1.0_dp), 0.0_dp)
      dtm = rod_max_monotone_dt(rod, 0.5_dp) / rod_max_monotone_dt(rod, 0.0_dp)
      call check('rod_max_monotone_dt(0.5) = 2 rod_max_monotone_dt(0) (within 4 eps), ' // merge('slab', 'cyl ', ig == 0), &
                 abs(dtm - 2.0_dp) <= 8.0_dp * eps, dtm - 2.0_dp)
    end do
  end subroutine test_monotone

  subroutine test_symmetry()
    integer :: ig, n, i, ir, nbad
    real(dp) :: radii(4)
    type(rod_t) :: rod
    radii = [1.0e-3_dp, 0.0095_dp, 1.0_dp, 123.456_dp]
    nbad = 0
    do ig = 0, 1
      do ir = 1, 4
        do n = 1, 200
          call rod_init(rod, ig, n, radii(ir), a_k, a_rho, a_cp, 10.0_dp, a_tinf, 0.0_dp, a_tinf)
          do i = 1, n - 1
            if (.not. same_bits(rod%g_e(i), rod%g_w(i + 1))) nbad = nbad + 1
          end do
          if (abs(rod%g_e(n)) > 0.0_dp .or. abs(rod%g_w(1)) > 0.0_dp) nbad = nbad + 1
        end do
      end do
    end do
    call check('S4 g_e(i) == g_w(i+1) bitwise, n = 1..200, 4 radii, both geometries (violations)', nbad == 0, real(nbad, dp))
  end subroutine test_symmetry

  subroutine test_explicit_stability()
    type(rod_t) :: rod
    real(dp) :: dtmax, loss, t_end_max
    integer :: i
    call rod_init(rod, geom_slab, 20, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp)
    dtmax = rod_max_stable_dt(rod, 0.0_dp)
    ! 1D slab: Fo = alpha dt/dr^2 <= 0.5  ->  dt <= 0.5 dr^2
    call check('explicit dt limit equals 0.5 dr^2/alpha, rel. diff', &
               abs(dtmax / (0.5_dp * (1.0_dp/20.0_dp)**2) - 1.0_dp) < 1.0e-9_dp, &
               dtmax / (0.5_dp * (1.0_dp/20.0_dp)**2) - 1.0_dp)
    ! Starting with a checkerboard (worst-case mode)
    do i = 1, rod%n
      rod%t(i) = merge(1.0_dp, -1.0_dp, mod(i, 2) == 0)
    end do
    do i = 1, 400
      call rod_step(rod, 0.9_dp * dtmax, 0.0_dp, loss)
    end do
    t_end_max = maxval(abs(rod%t))
    call check('explicit at 0.9 dt_max stays bounded', t_end_max < 1.0_dp, t_end_max)
    do i = 1, rod%n
      rod%t(i) = merge(1.0_dp, -1.0_dp, mod(i, 2) == 0)
    end do
    do i = 1, 400
      call rod_step(rod, 1.1_dp * dtmax, 0.0_dp, loss)
    end do
    t_end_max = maxval(abs(rod%t))
    call check('explicit at 1.1 dt_max blows up', t_end_max > 1.0e3_dp, t_end_max)
  end subroutine test_explicit_stability

end program test_conduction
