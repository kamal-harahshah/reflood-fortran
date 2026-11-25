!> V1 verification tests: analytical comparison, grid/time convergence,
!> energy balance and explicit stability limit. Exit code /= 0 on failure.
program test_conduction
  use, intrinsic :: iso_fortran_env, only: int64
  use kinds, only: dp
  use conduction
  use analytical
  use ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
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
  !   rod_init currently rejects h = 0 (unsupported until Phase 4).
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
  call test_io_validation()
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

  !> Smallest eigenvalue of C^-1 G by inverse iteration with the C-inner
  !> product (the Rayleigh quotient is >= the true lambda_min, and the
  !> iteration is run far past convergence: 400 iterations).
  function lambda_min(rod) result(lam)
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
  end function lambda_min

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
    real(dp), allocatable :: t_prev(:), dt1(:)
    integer :: geom, k, nsteps
    real(dp), parameter :: dt = 1.0_dp

    print '(a)', 'E3b time-marched steady state (backward Euler, dt=1), criterion F1'
    do geom = 0, 1
      call rod_init(rod, geom, 100, a_radius, a_k, a_rho, a_cp, 5000.0_dp, a_tinf, 3.0e8_dp, a_tinf)
      lam = lambda_min(rod)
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

    ! strictly positive parameters: radius, k, rho, cp, h (h = 0 unsupported in Phase 3)
    bad_pos = [0.0_dp, -1.0_dp, nan, inf, -inf]
    expect_pos = [rod_err_radius, rod_err_k, rod_err_rho, rod_err_cp, rod_err_h]
    do i = 1, 5
      do j = 1, 5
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
