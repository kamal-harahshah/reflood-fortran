!> V2 Track 1 verification and robustness suite for src/fin1d.f90 and src/fin1d_audit.f90.
!>
!> PRE-REGISTERED CRITERIA (docs/v2_criteria_track1.md, frozen before code execution):
!>   Q1a-1a : steady Dirichlet-left / insulated-right, uniform n=200: rel err < 1.0e-4
!>   Q1a-1b : steady Dirichlet-left / insulated-right, uniform order: 1.90 < p < 2.10
!>   Q1a-1c : steady Dirichlet-left / insulated-right, stretched n=200: rel err < 2.0e-4; order 1.85 < p < 2.15
!>   Q1a-2a : steady Dirichlet-both, uniform n=200: rel err < 1.0e-4
!>   Q1a-2b : steady Dirichlet-both, uniform order: 1.90 < p < 2.10
!>   Q1a-3  : steady insulated + uniform source (uniform/stretched): max|T - T_ex| <= 100*eps*T_ex
!>   Q1b    : exact discrete cosine eigenmode (p=1,3; constant/variable dt,theta): max|T - T_ex|/tol <= 1.0,
!>            tol = (sum_k 35*(2 + theta_k*L_k) + 4*N + 10) * eps * T_max (margin >= 2.29x)
!>   Q2a    : 216-case frozen grid (2 grids x 3 BCs x 3 theta x 2 dt x 3 regimes x 2 N):
!>            all |R|/bound <= 1.0; library fin1d_audit == independent oracle bitwise (0 mismatches)
!>   Q2b    : n=1 boundary audit (6 variable-dt runs across 3 BCs x 2 theta): |R|/bound <= 1.0
!>   Q2c    : quad-precision audit (6 runs): |R_dp - R_qp|/bound <= 1.0; last-step backward err <= 1.0
!>   Q2d    : 4 mutation tests (Q2-M1..M4: wrong theta weight, perturbed h_sink, wrong h time level, wrong dt):
!>            detected with |R|/bound >= 100.0
!>   Q2e    : bitwise symmetry g_e(i) == g_w(i+1) on uniform and stretched grids (0 violations)
!>   Q4     : MMS convergence with smooth space/time h(x,t), T_f(t):
!>            Q4-space-unif 1.90 < p < 2.10; Q4-space-stretch 1.85 < p < 2.15;
!>            Q4-time-exp 0.90 < p < 1.15; Q4-time-imp 0.90 < p < 1.15;
!>            Q4-time-cn 1.90 < p < 2.10; Q4-time-var 1.90 < p < 2.10
!>   Q5a    : input validation (every error path and boundary, state untouched on failure)
!>   Q5b    : FP environment untouched across valid and rejected calls in fin_init and fin_step
!>   Q5c    : acceptance region across {1e-10, 1, 1e10} (17496 checks, 0 violations)
!>   Q5d    : 40000-sample randomised sweep (20k fin_init + 20k fin_step), 0 exceptions, 0 violations
!>
!> POST-AUDIT CRITERIA (docs/v2_audit_addendum.md, added after independent audit at a64fab3; NOT pre-registered):
!>   A3a : non-unit perimeter in {0.5, 2.0, 7.3} on Q1a steady dir/ins (T & E_exact), dir/dir (T), ins+src (T, q_gen, q_loss)
!>   A4  : complete Q5a validation (t_f +/-Inf, qvol NaN/-Inf, explicit dt=0/NaN, fin_lambda_g, state untouched on failed init)
program test_fin1d
  use, intrinsic :: iso_fortran_env, only: int64
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_is_finite
  use, intrinsic :: ieee_exceptions, only: ieee_flag_type, ieee_overflow, ieee_invalid, &
       ieee_divide_by_zero, ieee_set_flag, ieee_get_flag, ieee_get_halting_mode
  use kinds, only: dp
  use energy_audit, only: kadd, ksum
  use fin1d
  use fin1d_audit
  implicit none

  integer, parameter :: qp = selected_real_kind(33, 4931)
  real(dp), parameter :: eps = epsilon(1.0_dp)
  real(dp), parameter :: pi = 3.14159265358979323846_dp
  real(dp), parameter :: mut_thr = 100.0_dp

  integer :: nfail = 0

  call test_q1a_steady()
  call test_q1b_eigenmode()
  call test_q2_audit_and_mutations()
  call test_q2e_symmetry()
  call test_q4_mms_convergence()
  call test_q5a_validation()
  call test_q5b_fp_environment()
  call test_q5c_acceptance_region()
  call test_q5d_random_sweep()
  call test_a3_perimeter()
  call test_a4_fin_validation()

  print '(a)', '------------------------------------------------------------'
  if (nfail == 0) then
    print '(a)', 'ALL TESTS PASSED'
  else
    print '(a,i0,a)', 'FAILED: ', nfail, ' test(s)'
    error stop 1
  end if

contains

  subroutine check(label, cond, detail)
    character(len=*), intent(in) :: label
    logical, intent(in) :: cond
    real(dp), intent(in) :: detail
    if (cond) then
      print '(a,a,a,es11.3)', '[PASS] ', label, ' : ', detail
    else
      print '(a,a,a,es11.3)', '[FAIL] ', label, ' : ', detail
      nfail = nfail + 1
    end if
  end subroutine check

  pure function same_bits(a, b) result(eq)
    real(dp), intent(in) :: a, b
    logical :: eq
    eq = transfer(a, 0_int64) == transfer(b, 0_int64)
  end function same_bits

  pure function all_same_bits(a, b) result(eq)
    real(dp), intent(in) :: a(:), b(:)
    logical :: eq
    integer :: k
    eq = size(a) == size(b)
    do k = 1, min(size(a), size(b))
      if (.not. same_bits(a(k), b(k))) eq = .false.
    end do
  end function all_same_bits

  subroutine make_stretched_dx(n, length, alpha, dx)
    integer, intent(in) :: n
    real(dp), intent(in) :: length, alpha
    real(dp), intent(out) :: dx(n)
    integer :: i
    real(dp) :: x0, x1, denom
    denom = exp(alpha) - 1.0_dp
    x0 = 0.0_dp
    do i = 1, n
      x1 = length * (exp(alpha * real(i, dp) / real(n, dp)) - 1.0_dp) / denom
      dx(i) = x1 - x0
      x0 = x1
    end do
  end subroutine make_stretched_dx

  subroutine test_q1a_steady()
    type(fin_t) :: fin
    integer, parameter :: nsizes = 4
    integer :: sizes(nsizes), k_s, i, n
    real(dp) :: length, k_val, rho, cp, delta, perim, h_val, t_l, t_r, t_f
    real(dp) :: m_par, err_u(nsizes), err_s(nsizes), err_d(nsizes), ord
    real(dp) :: qg, ql, qga, tex, maxerr, t_ex_const
    real(dp), allocatable :: dx(:), hs(:), qv(:)

    sizes = [25, 50, 100, 200]
    length = 1.0_dp; k_val = 20.0_dp; rho = 8100.0_dp; cp = 500.0_dp
    delta = 1.0e-3_dp; perim = 1.0_dp; h_val = 0.08_dp
    t_l = 500.0_dp; t_r = 400.0_dp; t_f = 300.0_dp
    m_par = sqrt(h_val / (k_val * delta))

    print '(a)', 'Q1a steady analytical reductions'
    do k_s = 1, nsizes
      n = sizes(k_s)
      allocate(dx(n), hs(n), qv(n))
      hs = h_val; qv = 0.0_dp

      ! Q1a-1 uniform: Dirichlet left, insulated right
      call fin_init_uniform(fin, n, length, k_val, rho, cp, delta, perim, &
                            fin_bc_dirichlet, t_l, fin_bc_insulated, 0.0_dp, t_f)
      call fin_step(fin, 1.0e20_dp, 1.0_dp, hs, t_f, qv, qg, ql, qga)
      maxerr = 0.0_dp
      do i = 1, n
        tex = t_f + (t_l - t_f) * cosh(m_par * (length - fin%x_cell(i))) / cosh(m_par * length)
        maxerr = max(maxerr, abs(fin%t(i) - tex) / abs(t_l - t_f))
      end do
      err_u(k_s) = maxerr

      ! Q1a-1 stretched: Dirichlet left, insulated right
      call make_stretched_dx(n, length, 1.5_dp, dx)
      call fin_init(fin, n, dx, k_val, rho, cp, delta, perim, &
                    fin_bc_dirichlet, t_l, fin_bc_insulated, 0.0_dp, t_f)
      call fin_step(fin, 1.0e20_dp, 1.0_dp, hs, t_f, qv, qg, ql, qga)
      maxerr = 0.0_dp
      do i = 1, n
        tex = t_f + (t_l - t_f) * cosh(m_par * (length - fin%x_cell(i))) / cosh(m_par * length)
        maxerr = max(maxerr, abs(fin%t(i) - tex) / abs(t_l - t_f))
      end do
      err_s(k_s) = maxerr

      ! Q1a-2 uniform: Dirichlet both ends
      call fin_init_uniform(fin, n, length, k_val, rho, cp, delta, perim, &
                            fin_bc_dirichlet, t_l, fin_bc_dirichlet, t_r, t_f)
      call fin_step(fin, 1.0e20_dp, 1.0_dp, hs, t_f, qv, qg, ql, qga)
      maxerr = 0.0_dp
      do i = 1, n
        tex = t_f + ((t_l - t_f) * sinh(m_par * (length - fin%x_cell(i))) + &
                     (t_r - t_f) * sinh(m_par * fin%x_cell(i))) / sinh(m_par * length)
        maxerr = max(maxerr, abs(fin%t(i) - tex) / abs(t_l - t_f))
      end do
      err_d(k_s) = maxerr

      deallocate(dx, hs, qv)
    end do

    call check('Q1a-1a steady dir/ins uniform n=200 rel err < 1e-4', err_u(4) < 1.0e-4_dp, err_u(4))
    ord = log(err_u(3) / err_u(4)) / log(2.0_dp)
    call check('Q1a-1b steady dir/ins uniform order in (1.90, 2.10)', ord > 1.90_dp .and. ord < 2.10_dp, ord)
    call check('Q1a-1c-err steady dir/ins stretched n=200 rel err < 2e-4', err_s(4) < 2.0e-4_dp, err_s(4))
    ord = log(err_s(3) / err_s(4)) / log(2.0_dp)
    call check('Q1a-1c-ord steady dir/ins stretched order in (1.85, 2.15)', ord > 1.85_dp .and. ord < 2.15_dp, ord)
    call check('Q1a-2a steady dir/dir uniform n=200 rel err < 1e-4', err_d(4) < 1.0e-4_dp, err_d(4))
    ord = log(err_d(3) / err_d(4)) / log(2.0_dp)
    call check('Q1a-2b steady dir/dir uniform order in (1.90, 2.10)', ord > 1.90_dp .and. ord < 2.10_dp, ord)

    ! Q1a-3: insulated both ends with uniform source
    n = 50
    allocate(dx(n), hs(n), qv(n))
    hs = 500.0_dp; qv = 1.0e8_dp
    t_ex_const = t_f + qv(1) * delta / hs(1)
    call fin_init_uniform(fin, n, length, k_val, rho, cp, delta, perim, &
                          fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, t_f)
    call fin_step(fin, 1.0e20_dp, 1.0_dp, hs, t_f, qv, qg, ql, qga)
    maxerr = maxval(abs(fin%t - t_ex_const))
    call check('Q1a-3 uniform steady insulated + source exact <= 100*eps*Tex', &
               maxerr <= 100.0_dp * eps * t_ex_const, maxerr / (eps * t_ex_const))

    call make_stretched_dx(n, length, 1.5_dp, dx)
    call fin_init(fin, n, dx, k_val, rho, cp, delta, perim, &
                  fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, t_f)
    call fin_step(fin, 1.0e20_dp, 1.0_dp, hs, t_f, qv, qg, ql, qga)
    maxerr = maxval(abs(fin%t - t_ex_const))
    call check('Q1a-3 stretched steady insulated + source exact <= 100*eps*Tex', &
               maxerr <= 100.0_dp * eps * t_ex_const, maxerr / (eps * t_ex_const))
    deallocate(dx, hs, qv)
  end subroutine test_q1a_steady

  subroutine test_q1b_eigenmode()
    integer, parameter :: n = 50, nsteps = 100
    type(fin_t) :: fin
    real(dp) :: length, k_val, rho, cp, delta, perim, h_val, t_f, amp, tmax
    real(dp) :: hs(n), qv(n), v(n), lam_d, lam_g, dt, theta, amp_g, sum_budget
    real(dp) :: qg, ql, qga, tex(n), maxdev, tol
    real(dp) :: th_list(6), l_list(6)
    integer :: p_list(6), ic, i, k, p_mode
    character(len=64) :: tag

    length = 1.0_dp; k_val = 20.0_dp; rho = 8100.0_dp; cp = 500.0_dp
    delta = 1.0e-3_dp; perim = 1.0_dp; h_val = 500.0_dp; t_f = 300.0_dp; amp = 100.0_dp
    tmax = t_f + amp
    hs = h_val; qv = 0.0_dp

    th_list = [0.0_dp, 0.5_dp, 0.5_dp, 1.0_dp, 1.0_dp, 0.5_dp]
    l_list  = [1.5_dp, 0.2_dp, 3.8_dp, 0.1_dp, 100.0_dp, 3.8_dp]
    p_list  = [1, 1, 1, 1, 1, 3]

    print '(a)', 'Q1b exact discrete cosine eigenmode with constant sink'
    do ic = 1, 6
      p_mode = p_list(ic)
      theta = th_list(ic)
      call fin_init_uniform(fin, n, length, k_val, rho, cp, delta, perim, &
                            fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, t_f)
      do i = 1, n
        v(i) = cos(real(p_mode, dp) * pi * (real(i, dp) - 0.5_dp) / real(n, dp))
      end do
      fin%t = t_f + amp * v
      call fin_lambda_g(fin, hs, lam_g)
      dt = l_list(ic) / lam_g
      lam_d = (4.0_dp * k_val / (rho * cp * fin%dx(1)**2)) * &
              sin(real(p_mode, dp) * pi / (2.0_dp * real(n, dp)))**2 + h_val / (rho * cp * delta)
      amp_g = 1.0_dp
      do k = 1, nsteps
        call fin_step(fin, dt, theta, hs, t_f, qv, qg, ql, qga)
        amp_g = amp_g * ((1.0_dp - (1.0_dp - theta) * lam_d * dt) / (1.0_dp + theta * lam_d * dt))
      end do
      tex = t_f + amp * amp_g * v
      maxdev = maxval(abs(fin%t - tex))
      tol = (real(nsteps, dp) * 35.0_dp * (2.0_dp + theta * l_list(ic)) + 4.0_dp * real(nsteps, dp) + 10.0_dp) &
            * eps * tmax
      write(tag, '(a,i0,a,f4.2,a,es7.1)') 'Q1b mode p=', p_mode, ' theta=', theta, ' L=', l_list(ic)
      call check(trim(tag) // ' |T-Tex|/tol <= 1', maxdev <= tol, maxdev / tol)
    end do

    ! Variable dt and variable theta eigenmode run (p=1)
    call fin_init_uniform(fin, n, length, k_val, rho, cp, delta, perim, &
                          fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, t_f)
    do i = 1, n
      v(i) = cos(pi * (real(i, dp) - 0.5_dp) / real(n, dp))
    end do
    fin%t = t_f + amp * v
    call fin_lambda_g(fin, hs, lam_g)
    lam_d = (4.0_dp * k_val / (rho * cp * fin%dx(1)**2)) * sin(pi / (2.0_dp * real(n, dp)))**2 + &
            h_val / (rho * cp * delta)
    amp_g = 1.0_dp
    sum_budget = 0.0_dp
    do k = 1, nsteps
      theta = merge(0.5_dp, 1.0_dp, mod(k, 2) == 1)
      dt = merge(0.5_dp, 3.0_dp, mod(k, 2) == 1) / lam_g
      call fin_step(fin, dt, theta, hs, t_f, qv, qg, ql, qga)
      amp_g = amp_g * ((1.0_dp - (1.0_dp - theta) * lam_d * dt) / (1.0_dp + theta * lam_d * dt))
      sum_budget = sum_budget + 35.0_dp * (2.0_dp + theta * (lam_g * dt))
    end do
    tex = t_f + amp * amp_g * v
    maxdev = maxval(abs(fin%t - tex))
    tol = (sum_budget + 4.0_dp * real(nsteps, dp) + 10.0_dp) * eps * tmax
    call check('Q1b var-dt/var-theta mode p=1 |T-Tex|/tol <= 1', maxdev <= tol, maxdev / tol)
  end subroutine test_q1b_eigenmode

  subroutine oracle_audit_run(igrid, ibc, ith, istiff, ireg, nsteps, n_cells, mut_mode, &
                              ratio_lib, mismatch, r_dp, r_qp, bound_out, f1a_last)
    integer, intent(in) :: igrid, ibc, ith, istiff, ireg, nsteps, n_cells, mut_mode
    real(dp), intent(out) :: ratio_lib, r_dp, r_qp, bound_out, f1a_last
    logical, intent(out) :: mismatch

    type(fin_t) :: fin
    type(fin_audit_t) :: aud
    integer :: bcl, bcr, k, i, nloss, idx
    real(dp) :: dx(n_cells), hs(n_cells), qv(n_cells), t_old(n_cells)
    real(dp) :: length, k_val, rho, cp, delta, perim, t_l, t_r, t_init, t_f, t_cur
    real(dp) :: theta, dt, dt_base, lam_max, l_base
    real(dp) :: qg_step, ql_step, qga_step, qg_aud, ql_aud, qga_aud
    real(dp) :: r_lib, s_lib, b_lib
    real(dp) :: o_qg, o_cg, o_ql, o_cl, o_qga, o_cga, o_sfp, o_sc, o_cc, o_t0(n_cells)
    real(dp) :: o_tref, o_lam, o_de, o_sphys, o_s, o_r, o_b, o_ratio
    real(dp) :: h_ref(n_cells), h_mut(n_cells), loss_t, t_wtd
    real(dp), allocatable :: lterms(:)
    real(qp) :: q_de, q_qg, q_ql, qq_step, qv_q, gs_q, tw_q, q_d, q_west, q_east
    real(qp) :: q_av, q_ax, q_bv, q_rho, q_s_loc, q_gdiag, q_tq(0:n_cells + 1), q_told(n_cells)

    length = 1.0_dp; k_val = 20.0_dp; rho = 8100.0_dp; cp = 500.0_dp
    delta = 1.0e-3_dp; perim = 1.0_dp; t_l = 500.0_dp; t_r = 400.0_dp
    select case (ibc)
    case (1); bcl = fin_bc_insulated; bcr = fin_bc_insulated
    case (2); bcl = fin_bc_dirichlet; bcr = fin_bc_insulated
    case default; bcl = fin_bc_dirichlet; bcr = fin_bc_dirichlet
    end select
    t_init = merge(300.0_dp, 350.0_dp, ireg == 3)
    if (igrid == 1) then
      dx = length / real(n_cells, dp)
    else
      call make_stretched_dx(n_cells, length, 1.5_dp, dx)
    end if
    call fin_init(fin, n_cells, dx, k_val, rho, cp, delta, perim, bcl, t_l, bcr, t_r, t_init)

    ! Reference max h_sink for safe dt scaling
    h_ref = merge(5.0e5_dp, 800.0_dp, ireg == 2)
    call fin_lambda_g(fin, h_ref, lam_max)
    if (ith == 1) then
      l_base = merge(0.1_dp, 1.5_dp, istiff == 1)
    else
      l_base = merge(0.1_dp, 40.0_dp, istiff == 1)
    end if
    dt_base = l_base / lam_max

    call fin_audit_start(aud, fin)
    o_t0 = fin%t
    o_qg = 0.0_dp; o_cg = 0.0_dp; o_ql = 0.0_dp; o_cl = 0.0_dp
    o_qga = 0.0_dp; o_cga = 0.0_dp; o_sc = 0.0_dp; o_cc = 0.0_dp
    o_tref = 0.0_dp
    if (bcl == fin_bc_dirichlet) o_tref = max(o_tref, abs(fin%t_left))
    if (bcr == fin_bc_dirichlet) o_tref = max(o_tref, abs(fin%t_right))
    o_sfp = ksum(fin%cap * max(abs(fin%t), o_tref))

    q_qg = 0.0_qp; q_ql = 0.0_qp
    t_cur = 0.0_dp
    do k = 1, nsteps
      if (ith == 1) then
        theta = 0.0_dp
      else if (ith == 2) then
        theta = 0.5_dp
      else
        theta = merge(0.5_dp, 1.0_dp, mod(k, 2) == 1)
      end if
      dt = dt_base * (0.7_dp + 0.6_dp * real(mod(k, 3), dp) / 2.0_dp)

      call eval_regime(ireg, k, nsteps, t_cur + theta * dt, fin%x_cell, hs, t_f, qv)
      t_old = fin%t
      call fin_step(fin, dt, theta, hs, t_f, qv, qg_step, ql_step, qga_step)

      qg_aud = qg_step; ql_aud = ql_step; qga_aud = qga_step
      h_mut = hs
      if (mut_mode == 1) then
        ! Wrong theta weight in loss
        nloss = n_cells + merge(1, 0, bcl == fin_bc_dirichlet) + merge(1, 0, bcr == fin_bc_dirichlet)
        allocate(lterms(nloss))
        loss_t = merge(theta + 0.5_dp, theta - 0.5_dp, theta + 0.5_dp <= 1.0_dp)
        do i = 1, n_cells
          t_wtd = loss_t * fin%t(i) + (1.0_dp - loss_t) * t_old(i)
          lterms(i) = (hs(i) * fin%area_lat(i)) * (t_wtd - t_f)
        end do
        idx = n_cells
        if (bcl == fin_bc_dirichlet) then
          idx = idx + 1
          lterms(idx) = fin%g_bl * (loss_t * fin%t(1) + (1.0_dp - loss_t) * t_old(1) - fin%t_left)
        end if
        if (bcr == fin_bc_dirichlet) then
          idx = idx + 1
          lterms(idx) = fin%g_br * (loss_t * fin%t(n_cells) + (1.0_dp - loss_t) * t_old(n_cells) - fin%t_right)
        end if
        ql_aud = dt * ksum(lterms)
        deallocate(lterms)
      else if (mut_mode == 2) then
        ! Perturbed h_sink in loss/audit relative to solver
        h_mut = hs * (1.0_dp + 1.0e-4_dp)
        ql_aud = ql_step * (1.0_dp + 1.0e-4_dp)
      else if (mut_mode == 3) then
        ! Wrong time level of h_sink in loss (evaluated at t_cur - 0.5*dt instead of t_cur + theta*dt)
        call eval_regime(ireg, k, nsteps, t_cur - 0.5_dp * dt, fin%x_cell, h_mut, t_f, qv)
        nloss = n_cells + merge(1, 0, bcl == fin_bc_dirichlet) + merge(1, 0, bcr == fin_bc_dirichlet)
        allocate(lterms(nloss))
        do i = 1, n_cells
          t_wtd = theta * fin%t(i) + (1.0_dp - theta) * t_old(i)
          lterms(i) = (h_mut(i) * fin%area_lat(i)) * (t_wtd - t_f)
        end do
        idx = n_cells
        if (bcl == fin_bc_dirichlet) then
          idx = idx + 1
          lterms(idx) = fin%g_bl * (theta * fin%t(1) + (1.0_dp - theta) * t_old(1) - fin%t_left)
        end if
        if (bcr == fin_bc_dirichlet) then
          idx = idx + 1
          lterms(idx) = fin%g_br * (theta * fin%t(n_cells) + (1.0_dp - theta) * t_old(n_cells) - fin%t_right)
        end if
        ql_aud = dt * ksum(lterms)
        deallocate(lterms)
      else if (mut_mode == 4) then
        ! Wrong dt in audit (constant dt_base instead of variable dt)
        call fin_audit_step(aud, fin, dt_base, theta, hs, t_f, &
                            qg_step * (dt_base / dt), ql_step * (dt_base / dt), qga_step * (dt_base / dt))
        t_cur = t_cur + dt
        cycle
      else if (mut_mode == 5) then
        ! Perturbed dt in audit: dt * (1 + 1e-4)
        call fin_audit_step(aud, fin, dt * (1.0_dp + 1.0e-4_dp), theta, hs, t_f, &
                            qg_step * (1.0_dp + 1.0e-4_dp), ql_step * (1.0_dp + 1.0e-4_dp), qga_step)
        t_cur = t_cur + dt
        cycle
      end if

      call fin_audit_step(aud, fin, dt, theta, h_mut, t_f, qg_aud, ql_aud, qga_aud)

      ! Independent oracle double precision
      call fin_lambda_g(fin, h_mut, o_lam)
      call kadd(o_sc, o_cc, 6.5_dp + (12.25_dp - 1.25_dp * theta) * (o_lam * dt))
      call kadd(o_qg, o_cg, qg_aud)
      call kadd(o_ql, o_cl, ql_aud)
      call kadd(o_qga, o_cga, qga_aud)
      o_tref = abs(t_f)
      if (bcl == fin_bc_dirichlet) o_tref = max(o_tref, abs(fin%t_left))
      if (bcr == fin_bc_dirichlet) o_tref = max(o_tref, abs(fin%t_right))
      o_sfp = max(o_sfp, ksum(fin%cap * max(abs(fin%t), o_tref)))

      ! Quad-precision reference audit
      qq_step = 0.0_qp
      do i = 1, n_cells
        qq_step = qq_step + real(qv(i), qp) * real(fin%vol(i), qp)
      end do
      q_qg = q_qg + real(dt, qp) * qq_step
      qq_step = 0.0_qp
      do i = 1, n_cells
        gs_q = real(hs(i), qp) * real(fin%area_lat(i), qp)
        tw_q = real(theta, qp) * real(fin%t(i), qp) + (1.0_qp - real(theta, qp)) * real(t_old(i), qp)
        qq_step = qq_step + gs_q * (tw_q - real(t_f, qp))
      end do
      if (bcl == fin_bc_dirichlet) then
        tw_q = real(theta, qp) * real(fin%t(1), qp) + (1.0_qp - real(theta, qp)) * real(t_old(1), qp)
        qq_step = qq_step + real(fin%g_bl, qp) * (tw_q - real(fin%t_left, qp))
      end if
      if (bcr == fin_bc_dirichlet) then
        tw_q = real(theta, qp) * real(fin%t(n_cells), qp) + (1.0_qp - real(theta, qp)) * real(t_old(n_cells), qp)
        qq_step = qq_step + real(fin%g_br, qp) * (tw_q - real(fin%t_right, qp))
      end if
      q_ql = q_ql + real(dt, qp) * qq_step

      t_cur = t_cur + dt
    end do

    call fin_audit_result(aud, fin, r_lib, s_lib, b_lib, ratio_lib)
    r_dp = r_lib
    bound_out = b_lib

    o_de = ksum(fin%cap * (fin%t - o_t0))
    o_sphys = max(abs(o_de), abs(o_qg), o_qga, abs(o_ql))
    o_s = max(o_sfp, o_sphys)
    o_r = o_de - (o_qg - o_ql)
    o_b = eps * o_s * (o_sc + 12.5_dp)
    o_ratio = abs(o_r) / o_b
    mismatch = .not. (same_bits(r_lib, o_r) .and. same_bits(s_lib, o_s) .and. same_bits(b_lib, o_b))

    q_de = 0.0_qp
    do i = 1, n_cells
      q_de = q_de + real(fin%cap(i), qp) * (real(fin%t(i), qp) - real(o_t0(i), qp))
    end do
    r_qp = real(q_de - (q_qg - q_ql), dp)

    ! Last-step backward error in quad
    q_tq = 0.0_qp
    q_tq(1:n_cells) = real(fin%t, qp)
    q_told = real(t_old, qp)
    f1a_last = 0.0_dp
    do i = 1, n_cells
      gs_q = real(hs(i), qp) * real(fin%area_lat(i), qp)
      qv_q = real(qv(i), qp) * real(fin%vol(i), qp)
      q_gdiag = real(fin%g_e(i), qp) + real(fin%g_w(i), qp) + gs_q
      q_s_loc = qv_q + gs_q * real(t_f, qp)
      if (i == 1 .and. bcl == fin_bc_dirichlet) then
        q_gdiag = q_gdiag + real(fin%g_bl, qp)
        q_s_loc = q_s_loc + real(fin%g_bl, qp) * real(fin%t_left, qp)
      end if
      if (i == n_cells .and. bcr == fin_bc_dirichlet) then
        q_gdiag = q_gdiag + real(fin%g_br, qp)
        q_s_loc = q_s_loc + real(fin%g_br, qp) * real(fin%t_right, qp)
      end if
      q_d = real(fin%cap(i), qp) / real(dt, qp) + real(theta, qp) * q_gdiag
      q_west = real(theta, qp) * real(fin%g_w(i), qp) * q_tq(i - 1)
      q_east = real(theta, qp) * real(fin%g_e(i), qp) * q_tq(i + 1)
      q_av = q_d * q_tq(i) - q_west - q_east
      q_bv = (real(fin%cap(i), qp) / real(dt, qp)) * q_told(i) + &
             (1.0_qp - real(theta, qp)) * (q_s_loc - q_gdiag * q_told(i) + &
             real(fin%g_w(i), qp) * merge(q_told(max(i-1,1)), 0.0_qp, i > 1) + &
             real(fin%g_e(i), qp) * merge(q_told(min(i+1,n_cells)), 0.0_qp, i < n_cells)) + &
             real(theta, qp) * q_s_loc
      q_rho = q_av - q_bv
      q_ax = abs(q_d * q_tq(i)) + abs(q_west) + abs(q_east)
      f1a_last = max(f1a_last, real(abs(q_rho) / (10.0_qp * real(eps, qp) * (q_ax + abs(q_bv))), dp))
    end do
  end subroutine oracle_audit_run

  subroutine eval_regime(ireg, k, nsteps, t_eval, x_cell, hs, t_f, qv)
    integer, intent(in) :: ireg, k, nsteps
    real(dp), intent(in) :: t_eval, x_cell(:)
    real(dp), intent(out) :: hs(:), t_f, qv(:)
    real(dp) :: x_front
    integer :: i, n
    n = size(x_cell)
    select case (ireg)
    case (1)
      t_f = 300.0_dp + 30.0_dp * cos(8.0_dp * t_eval)
      do i = 1, n
        hs(i) = 200.0_dp * (1.0_dp + 0.5_dp * sin(10.0_dp * t_eval)) * (1.0_dp + 0.4_dp * x_cell(i))
        qv(i) = 1.0e7_dp * (1.0_dp + 0.5_dp * cos(6.0_dp * t_eval) * (1.0_dp - 2.0_dp * x_cell(i)))
      end do
    case (2)
      x_front = 0.2_dp + 0.6_dp * real(k, dp) / real(nsteps, dp)
      t_f = 373.15_dp
      do i = 1, n
        hs(i) = merge(5.0e5_dp, 30.0_dp, x_cell(i) <= x_front)
        qv(i) = 0.0_dp
      end do
    case default
      t_f = 900.0_dp
      do i = 1, n
        hs(i) = 500.0_dp + 300.0_dp * x_cell(i)
        qv(i) = 5.0e7_dp * sin(2.0_dp * pi * real(k, dp) / real(nsteps, dp))
      end do
    end select
  end subroutine eval_regime

  subroutine test_q2_audit_and_mutations()
    integer :: ig, ibc, ith, ist, ireg, in_s, nsteps, n_tot, n_mis, n_fail_grid
    integer :: ns_list(2), idx_q, b1_ibc, b1_ith
    real(dp) :: ratio, r_dp, r_qp, bnd, f1a, worst_all, worst_grp, max_qp_diff, max_f1a
    logical :: mis
    type(fin_t) :: fm
    type(fin_audit_t) :: am
    real(dp) :: dx_m(30), hs_m(30), qv_m(30), t_f_m, qg_m, ql_m, qga_m, r_m, s_m, b_m, rat_m
    real(dp) :: t_old_m(30), dt_m, th_m, t_m
    integer :: k_m
    character(len=64) :: glbl

    ns_list = [60, 150]
    n_tot = 0; n_mis = 0; n_fail_grid = 0; worst_all = 0.0_dp
    print '(a)', 'Q2a 216-case energy audit (variable dt/theta, non-uniform grid, space/time sink)'
    do ig = 1, 2
      do ireg = 1, 3
        worst_grp = 0.0_dp
        do ibc = 1, 3
          do ith = 1, 3
            do ist = 1, 2
              do in_s = 1, 2
                nsteps = ns_list(in_s)
                call oracle_audit_run(ig, ibc, ith, ist, ireg, nsteps, 30, 0, &
                                      ratio, mis, r_dp, r_qp, bnd, f1a)
                n_tot = n_tot + 1
                if (mis) n_mis = n_mis + 1
                if (ratio > 1.0_dp) n_fail_grid = n_fail_grid + 1
                worst_grp = max(worst_grp, ratio)
                worst_all = max(worst_all, ratio)
              end do
            end do
          end do
        end do
        write(glbl, '(a,a,a,i0)') 'Q2a ', merge('unif   ', 'stretch', ig == 1), ' reg=', ireg
        call check(trim(glbl) // ' (36 cases) max |R|/bound <= 1', worst_grp <= 1.0_dp, worst_grp)
      end do
    end do
    call check('Q2a-1 all 216 runs satisfy frozen bound (worst ratio)', n_fail_grid == 0 .and. n_tot == 216, worst_all)
    call check('Q2a-2 fin1d_audit == independent oracle bitwise (216 runs)', n_mis == 0, real(n_mis, dp))

    ! Q2b: n=1 boundary runs
    print '(a)', 'Q2b n=1 boundary energy audit'
    do b1_ibc = 1, 3
      do b1_ith = 2, 3
        call oracle_audit_run(1, b1_ibc, b1_ith, 2, 1, 80, 1, 0, ratio, mis, r_dp, r_qp, bnd, f1a)
        write(glbl, '(a,i0,a,i0)') 'Q2b n=1 bc=', b1_ibc, ' sched=', b1_ith
        call check(trim(glbl) // ' |R|/bound <= 1', ratio <= 1.0_dp .and. .not. mis, ratio)
      end do
    end do

    ! Q2c: quad-precision audit verification (6 cases)
    print '(a)', 'Q2c quad-precision audit and backward-error checks'
    max_qp_diff = 0.0_dp; max_f1a = 0.0_dp
    idx_q = 0
    do ig = 1, 2
      do ireg = 1, 3
        idx_q = idx_q + 1
        call oracle_audit_run(ig, 2, 3, 2, ireg, 60, 30, 0, ratio, mis, r_dp, r_qp, bnd, f1a)
        max_qp_diff = abs(r_dp - r_qp) / bnd
        max_f1a = f1a
        write(glbl, '(a,i0)') 'Q2c-1 quad residual diff |Rdp-Rqp|/bound case ', idx_q
        call check(trim(glbl), max_qp_diff <= 1.0_dp, max_qp_diff)
        write(glbl, '(a,i0)') 'Q2c-2 quad last-step backward error case ', idx_q
        call check(trim(glbl), max_f1a <= 1.0_dp, max_f1a)
      end do
    end do

    ! Q2d: 4 mutation tests
    print '(a)', 'Q2d mutation tests (must detect |R|/bound >= 100)'
    call oracle_audit_run(1, 2, 2, 1, 1, 100, 30, 1, ratio, mis, r_dp, r_qp, bnd, f1a)
    call check('Q2-M1 wrong theta weight in loss detected', ratio >= mut_thr, ratio)
    call oracle_audit_run(1, 2, 2, 1, 1, 100, 30, 2, ratio, mis, r_dp, r_qp, bnd, f1a)
    call check('Q2-M2 perturbed h_sink detected', ratio >= mut_thr, ratio)

    ! Q2-M3: oscillating h_sink(t), loss evaluated at wrong time level
    dx_m = 1.0_dp / 30.0_dp
    call fin_init(fm, 30, dx_m, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                  fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, 500.0_dp)
    call fin_audit_start(am, fm)
    dt_m = 0.02_dp; th_m = 0.5_dp; t_f_m = 300.0_dp; qv_m = 0.0_dp; t_m = 0.0_dp
    do k_m = 1, 100
      hs_m = 2000.0_dp * (1.0_dp + 0.5_dp * sin(20.0_dp * (t_m + th_m * dt_m)))
      t_old_m = fm%t
      call fin_step(fm, dt_m, th_m, hs_m, t_f_m, qv_m, qg_m, ql_m, qga_m)
      ! Mutated loss uses wrong time level t_m instead of t_m + th_m*dt_m
      hs_m = 2000.0_dp * (1.0_dp + 0.5_dp * sin(20.0_dp * t_m))
      ql_m = dt_m * ksum((hs_m * fm%area_lat) * (th_m * fm%t + (1.0_dp - th_m) * t_old_m - t_f_m))
      call fin_audit_step(am, fm, dt_m, th_m, hs_m, t_f_m, qg_m, ql_m, qga_m)
      t_m = t_m + dt_m
    end do
    call fin_audit_result(am, fm, r_m, s_m, b_m, rat_m)
    call check('Q2-M3 sink at wrong time level detected', rat_m >= mut_thr, rat_m)

    ! Q2-M4: wrong dt passed to audit (perturbed dt and constant dt on variable-dt run)
    call oracle_audit_run(1, 2, 2, 1, 1, 100, 30, 5, ratio, mis, r_dp, r_qp, bnd, f1a)
    call check('Q2-M4a perturbed dt in audit detected', ratio >= mut_thr, ratio)
    call oracle_audit_run(1, 2, 2, 1, 1, 100, 30, 4, ratio, mis, r_dp, r_qp, bnd, f1a)
    call check('Q2-M4b wrong constant dt during variable-dt run detected', ratio >= mut_thr, ratio)
  end subroutine test_q2_audit_and_mutations

  subroutine test_q2e_symmetry()
    type(fin_t) :: fin
    integer, parameter :: n = 60
    real(dp) :: dx(n)
    integer :: i, nvio

    print '(a)', 'Q2e bitwise conductance symmetry g_e(i) == g_w(i+1)'
    call fin_init_uniform(fin, n, 1.0_dp, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                          fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, 300.0_dp)
    nvio = 0
    do i = 1, n - 1
      if (.not. same_bits(fin%g_e(i), fin%g_w(i + 1))) nvio = nvio + 1
    end do
    call check('Q2e uniform g_e(i) == g_w(i+1) bitwise', nvio == 0, real(nvio, dp))

    call make_stretched_dx(n, 1.0_dp, 1.5_dp, dx)
    call fin_init(fin, n, dx, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                  fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, 300.0_dp)
    nvio = 0
    do i = 1, n - 1
      if (.not. same_bits(fin%g_e(i), fin%g_w(i + 1))) nvio = nvio + 1
    end do
    call check('Q2e stretched g_e(i) == g_w(i+1) bitwise', nvio == 0, real(nvio, dp))
  end subroutine test_q2e_symmetry

  subroutine mms_eval(x, t, hs, t_f, qv, tex)
    real(dp), intent(in) :: x(:), t
    real(dp), intent(out) :: hs(:), t_f, qv(:), tex(:)
    integer :: i
    real(dp) :: cx, tx, dtdt, d2tdx2
    t_f = 280.0_dp + 40.0_dp * cos(pi * t)
    do i = 1, size(x)
      cx = cos(pi * x(i))
      tx = 300.0_dp + 100.0_dp * exp(-t) * cx
      dtdt = -100.0_dp * exp(-t) * cx
      d2tdx2 = -100.0_dp * (pi**2) * exp(-t) * cx
      hs(i) = 2.0_dp * (1.0_dp + 0.4_dp * sin(2.0_dp * pi * t)) * (1.0_dp + 0.5_dp * x(i))
      qv(i) = dtdt - d2tdx2 + hs(i) * (tx - t_f)
      tex(i) = tx
    end do
  end subroutine mms_eval

  subroutine run_mms_fixed(n, stretched, theta, dt, t_end, t_out, x_out)
    integer, intent(in) :: n
    logical, intent(in) :: stretched
    real(dp), intent(in) :: theta, dt, t_end
    real(dp), intent(out) :: t_out(n), x_out(n)
    type(fin_t) :: fin
    real(dp) :: dx(n), hs(n), qv(n), tex(n), t_f, qg, ql, qga, t_cur
    integer :: nsteps, k

    if (stretched) then
      call make_stretched_dx(n, 1.0_dp, 1.5_dp, dx)
    else
      dx = 1.0_dp / real(n, dp)
    end if
    call fin_init(fin, n, dx, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, &
                  fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, 300.0_dp)
    call mms_eval(fin%x_cell, 0.0_dp, hs, t_f, qv, tex)
    fin%t = tex
    nsteps = nint(t_end / dt)
    do k = 1, nsteps
      t_cur = real(k - 1, dp) * dt
      call mms_eval(fin%x_cell, t_cur + theta * dt, hs, t_f, qv, tex)
      call fin_step(fin, dt, theta, hs, t_f, qv, qg, ql, qga)
    end do
    t_out = fin%t
    x_out = fin%x_cell
  end subroutine run_mms_fixed

  subroutine run_mms_var_dt(n, dt_bar, t_end, t_out)
    integer, intent(in) :: n
    real(dp), intent(in) :: dt_bar, t_end
    real(dp), intent(out) :: t_out(n)
    type(fin_t) :: fin
    real(dp) :: hs(n), qv(n), tex(n), t_f, qg, ql, qga, t_cur, dt_k
    integer :: npairs, k

    call fin_init_uniform(fin, n, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, &
                          fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, 300.0_dp)
    call mms_eval(fin%x_cell, 0.0_dp, hs, t_f, qv, tex)
    fin%t = tex
    npairs = nint(t_end / (2.0_dp * dt_bar))
    t_cur = 0.0_dp
    do k = 1, 2 * npairs
      dt_k = merge(0.75_dp, 1.25_dp, mod(k, 2) == 1) * dt_bar
      call mms_eval(fin%x_cell, t_cur + 0.5_dp * dt_k, hs, t_f, qv, tex)
      call fin_step(fin, dt_k, 0.5_dp, hs, t_f, qv, qg, ql, qga)
      t_cur = t_cur + dt_k
    end do
    t_out = fin%t
  end subroutine run_mms_var_dt

  subroutine test_q4_mms_convergence()
    integer, parameter :: nsp(4) = [20, 40, 80, 160], n_t = 40
    real(dp), parameter :: t_end = 0.2_dp
    real(dp) :: err_sp(4), err_tm(3), ord
    real(dp), allocatable :: t_sol(:), x_sol(:), hs(:), qv(:), tex(:)
    real(dp) :: t_f, t_ref(n_t), x_ref(n_t), dt_exp(3), dt_imp(3)
    integer :: j, n

    print '(a)', 'Q4 space and time convergence on smooth MMS problem with varying sink and T_f'
    ! Spatial convergence: uniform
    do j = 1, 4
      n = nsp(j)
      allocate(t_sol(n), x_sol(n), hs(n), qv(n), tex(n))
      call run_mms_fixed(n, .false., 0.5_dp, 5.0e-5_dp, t_end, t_sol, x_sol)
      call mms_eval(x_sol, t_end, hs, t_f, qv, tex)
      err_sp(j) = maxval(abs(t_sol - tex))
      deallocate(t_sol, x_sol, hs, qv, tex)
    end do
    ord = log(err_sp(3) / err_sp(4)) / log(2.0_dp)
    call check('Q4-space-unif order in (1.90, 2.10)', ord > 1.90_dp .and. ord < 2.10_dp, ord)

    ! Spatial convergence: stretched
    do j = 1, 4
      n = nsp(j)
      allocate(t_sol(n), x_sol(n), hs(n), qv(n), tex(n))
      call run_mms_fixed(n, .true., 0.5_dp, 5.0e-5_dp, t_end, t_sol, x_sol)
      call mms_eval(x_sol, t_end, hs, t_f, qv, tex)
      err_sp(j) = maxval(abs(t_sol - tex))
      deallocate(t_sol, x_sol, hs, qv, tex)
    end do
    ord = log(err_sp(3) / err_sp(4)) / log(2.0_dp)
    call check('Q4-space-stretch order in (1.85, 2.15)', ord > 1.85_dp .and. ord < 2.15_dp, ord)

    ! Temporal convergence (self-convergence on n=40 vs dt_ref = 1e-5 CN)
    call run_mms_fixed(n_t, .false., 0.5_dp, 1.0e-5_dp, t_end, t_ref, x_ref)
    allocate(t_sol(n_t), x_sol(n_t))

    dt_exp = [2.0e-4_dp, 1.0e-4_dp, 5.0e-5_dp]
    do j = 1, 3
      call run_mms_fixed(n_t, .false., 0.0_dp, dt_exp(j), t_end, t_sol, x_sol)
      err_tm(j) = maxval(abs(t_sol - t_ref))
    end do
    ord = log(err_tm(2) / err_tm(3)) / log(2.0_dp)
    call check('Q4-time-exp order in (0.90, 1.15)', ord > 0.90_dp .and. ord < 1.15_dp, ord)

    dt_imp = [4.0e-3_dp, 2.0e-3_dp, 1.0e-3_dp]
    do j = 1, 3
      call run_mms_fixed(n_t, .false., 1.0_dp, dt_imp(j), t_end, t_sol, x_sol)
      err_tm(j) = maxval(abs(t_sol - t_ref))
    end do
    ord = log(err_tm(2) / err_tm(3)) / log(2.0_dp)
    call check('Q4-time-imp order in (0.90, 1.15)', ord > 0.90_dp .and. ord < 1.15_dp, ord)

    do j = 1, 3
      call run_mms_fixed(n_t, .false., 0.5_dp, dt_imp(j), t_end, t_sol, x_sol)
      err_tm(j) = maxval(abs(t_sol - t_ref))
    end do
    ord = log(err_tm(2) / err_tm(3)) / log(2.0_dp)
    call check('Q4-time-cn order in (1.90, 2.10)', ord > 1.90_dp .and. ord < 2.10_dp, ord)

    do j = 1, 3
      call run_mms_var_dt(n_t, dt_imp(j), t_end, t_sol)
      err_tm(j) = maxval(abs(t_sol - t_ref))
    end do
    ord = log(err_tm(2) / err_tm(3)) / log(2.0_dp)
    call check('Q4-time-var variable-dt CN order in (1.90, 2.10)', ord > 1.90_dp .and. ord < 2.10_dp, ord)

    deallocate(t_sol, x_sol)
  end subroutine test_q4_mms_convergence

  subroutine test_q5a_validation()
    type(fin_t) :: fin, fin_uninit
    real(dp) :: dx(5), hs(5), qv(5), t_saved(5), qg, ql, qga, nan, pinf, ninf, dtmax
    real(dp) :: hs_bad(4), qv_bad(4), badv(5)
    integer :: st, j

    nan = ieee_value(1.0_dp, ieee_quiet_nan)
    pinf = ieee_value(1.0_dp, ieee_positive_inf)
    ninf = -pinf
    badv = [0.0_dp, -1.0_dp, nan, pinf, ninf]
    dx = 0.2_dp; hs = 100.0_dp; qv = 0.0_dp; hs_bad = 100.0_dp; qv_bad = 0.0_dp

    print '(a)', 'Q5a input validation across fin_init, fin_step, fin_max_stable_dt, fin_max_monotone_dt'
    call fin_init(fin, 0, dx, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                  fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, 300.0_dp, status=st)
    call check('Q5a fin_init n=0 -> fin_err_n', st == fin_err_n, real(st, dp))
    call fin_init(fin, 5, dx(1:4), 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                  fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, 300.0_dp, status=st)
    call check('Q5a fin_init size(dx)/=n -> fin_err_size', st == fin_err_size, real(st, dp))
    do j = 1, 5
      dx = 0.2_dp; dx(3) = badv(j)
      call fin_init(fin, 5, dx, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                    fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, 300.0_dp, status=st)
      call check('Q5a fin_init bad dx -> fin_err_dx', st == fin_err_dx, real(st, dp))
    end do
    dx = 0.2_dp
    call fin_init(fin, 5, dx, 0.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                  fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, 300.0_dp, status=st)
    call check('Q5a fin_init k=0 -> fin_err_k', st == fin_err_k, real(st, dp))
    call fin_init(fin, 5, dx, 20.0_dp, -1.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                  fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, 300.0_dp, status=st)
    call check('Q5a fin_init rho<0 -> fin_err_rho', st == fin_err_rho, real(st, dp))
    call fin_init(fin, 5, dx, 20.0_dp, 8100.0_dp, nan, 1.0e-3_dp, 1.0_dp, &
                  fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, 300.0_dp, status=st)
    call check('Q5a fin_init cp=NaN -> fin_err_cp', st == fin_err_cp, real(st, dp))
    call fin_init(fin, 5, dx, 20.0_dp, 8100.0_dp, 500.0_dp, 0.0_dp, 1.0_dp, &
                  fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, 300.0_dp, status=st)
    call check('Q5a fin_init delta=0 -> fin_err_delta', st == fin_err_delta, real(st, dp))
    call fin_init(fin, 5, dx, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, pinf, &
                  fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, 300.0_dp, status=st)
    call check('Q5a fin_init perimeter=Inf -> fin_err_perim', st == fin_err_perim, real(st, dp))
    call fin_init(fin, 5, dx, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                  2, 0.0_dp, fin_bc_insulated, 0.0_dp, 300.0_dp, status=st)
    call check('Q5a fin_init bc_left=2 -> fin_err_bc', st == fin_err_bc, real(st, dp))
    call fin_init(fin, 5, dx, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                  fin_bc_insulated, 0.0_dp, -1, 0.0_dp, 300.0_dp, status=st)
    call check('Q5a fin_init bc_right=-1 -> fin_err_bc', st == fin_err_bc, real(st, dp))
    call fin_init(fin, 5, dx, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                  fin_bc_dirichlet, nan, fin_bc_insulated, 0.0_dp, 300.0_dp, status=st)
    call check('Q5a fin_init t_left=NaN -> fin_err_tb', st == fin_err_tb, real(st, dp))
    call fin_init(fin, 5, dx, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                  fin_bc_insulated, 0.0_dp, fin_bc_dirichlet, pinf, 300.0_dp, status=st)
    call check('Q5a fin_init t_right=Inf -> fin_err_tb', st == fin_err_tb, real(st, dp))
    call fin_init(fin, 5, dx, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                  fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, ninf, status=st)
    call check('Q5a fin_init t_init=-Inf -> fin_err_tinit', st == fin_err_tinit, real(st, dp))
    call fin_init(fin, 5, dx, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                  fin_bc_insulated, nan, fin_bc_insulated, 0.0_dp, 300.0_dp, status=st)
    call check('Q5a fin_init unused t_left=NaN with insulated BC -> fin_ok', st == fin_ok, real(st, dp))

    ! Step / dt validation and untouched state check
    call fin_step(fin_uninit, 1.0_dp, 0.5_dp, hs, 300.0_dp, qv, qg, ql, qga, status=st)
    call check('Q5a fin_step uninitialised -> fin_err_uninit', st == fin_err_uninit, real(st, dp))

    call fin_init_uniform(fin, 5, 1.0_dp, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                          fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, 350.0_dp, status=st)
    t_saved = fin%t
    call fin_step(fin, 1.0_dp, 0.5_dp, hs_bad, 300.0_dp, qv, qg, ql, qga, status=st)
    call check('Q5a fin_step bad h_sink size -> fin_err_size, untouched', &
               st == fin_err_size .and. all_same_bits(fin%t, t_saved), real(st, dp))
    call fin_step(fin, 1.0_dp, 0.5_dp, hs, 300.0_dp, qv_bad, qg, ql, qga, status=st)
    call check('Q5a fin_step bad qvol size -> fin_err_size, untouched', &
               st == fin_err_size .and. all_same_bits(fin%t, t_saved), real(st, dp))
    do j = 1, 5
      call fin_step(fin, badv(j), 0.5_dp, hs, 300.0_dp, qv, qg, ql, qga, status=st)
      call check('Q5a fin_step bad dt -> fin_err_dt, untouched', &
                 st == fin_err_dt .and. all_same_bits(fin%t, t_saved), real(st, dp))
    end do
    do j = 1, 4
      hs = 100.0_dp; hs(2) = badv(j + 1)
      call fin_step(fin, 1.0_dp, 0.5_dp, hs, 300.0_dp, qv, qg, ql, qga, status=st)
      call check('Q5a fin_step bad h_sink -> fin_err_hsink, untouched', &
                 st == fin_err_hsink .and. all_same_bits(fin%t, t_saved), real(st, dp))
    end do
    hs = 100.0_dp
    call fin_step(fin, 1.0_dp, -0.01_dp, hs, 300.0_dp, qv, qg, ql, qga, status=st)
    call check('Q5a fin_step theta<0 -> fin_err_theta, untouched', &
               st == fin_err_theta .and. all_same_bits(fin%t, t_saved), real(st, dp))
    call fin_step(fin, 1.0_dp, 1.01_dp, hs, 300.0_dp, qv, qg, ql, qga, status=st)
    call check('Q5a fin_step theta>1 -> fin_err_theta, untouched', &
               st == fin_err_theta .and. all_same_bits(fin%t, t_saved), real(st, dp))
    call fin_step(fin, 1.0_dp, nan, hs, 300.0_dp, qv, qg, ql, qga, status=st)
    call check('Q5a fin_step theta=NaN -> fin_err_theta, untouched', &
               st == fin_err_theta .and. all_same_bits(fin%t, t_saved), real(st, dp))
    call fin_step(fin, 1.0_dp, 0.5_dp, hs, nan, qv, qg, ql, qga, status=st)
    call check('Q5a fin_step t_f=NaN -> fin_err_tf, untouched', &
               st == fin_err_tf .and. all_same_bits(fin%t, t_saved), real(st, dp))
    qv(4) = pinf
    call fin_step(fin, 1.0_dp, 0.5_dp, hs, 300.0_dp, qv, qg, ql, qga, status=st)
    call check('Q5a fin_step qvol=Inf -> fin_err_qvol, untouched', &
               st == fin_err_qvol .and. all_same_bits(fin%t, t_saved), real(st, dp))

    dtmax = fin_max_stable_dt(fin, hs, 1.1_dp, status=st)
    call check('Q5a fin_max_stable_dt theta=1.1 -> fin_err_theta', st == fin_err_theta, real(st, dp))
    dtmax = fin_max_monotone_dt(fin, hs, -0.1_dp, status=st)
    call check('Q5a fin_max_monotone_dt theta=-0.1 -> fin_err_theta', st == fin_err_theta, real(st, dp))
    dtmax = fin_max_stable_dt(fin, hs, 0.5_dp, status=st)
    call check('Q5a fin_max_stable_dt theta=0.5 -> fin_ok, huge', &
               st == fin_ok .and. same_bits(dtmax, huge(1.0_dp)), dtmax)
    dtmax = fin_max_monotone_dt(fin, hs, 1.0_dp, status=st)
    call check('Q5a fin_max_monotone_dt theta=1.0 -> fin_ok, huge', &
               st == fin_ok .and. same_bits(dtmax, huge(1.0_dp)), dtmax)
  end subroutine test_q5a_validation

  subroutine fp_init_case(label, n, dx, k, rho, cp, delta, perim, bcl, bcr, expect)
    character(len=*), intent(in) :: label
    integer, intent(in) :: n, bcl, bcr, expect
    real(dp), intent(in) :: dx(:), k, rho, cp, delta, perim
    type(ieee_flag_type), parameter :: fl(3) = [ieee_overflow, ieee_invalid, ieee_divide_by_zero]
    type(fin_t) :: fin
    logical :: h0(3), h1(3), f1(3)
    integer :: st, j
    do j = 1, 3
      call ieee_set_flag(fl(j), .false.)
      call ieee_get_halting_mode(fl(j), h0(j))
    end do
    st = -999
    call fin_init(fin, n, dx, k, rho, cp, delta, perim, bcl, 500.0_dp, bcr, 400.0_dp, 300.0_dp, status=st)
    do j = 1, 3
      call ieee_get_flag(fl(j), f1(j))
      call ieee_get_halting_mode(fl(j), h1(j))
    end do
    call check('Q5b-init ' // label, st == expect .and. .not. any(f1) .and. all(h0 .eqv. h1), real(st, dp))
  end subroutine fp_init_case

  subroutine fp_step_case(label, fin, dt, theta, hs, t_f, qv, expect)
    character(len=*), intent(in) :: label
    type(fin_t), intent(inout) :: fin
    real(dp), intent(in) :: dt, theta, hs(:), t_f, qv(:)
    integer, intent(in) :: expect
    type(ieee_flag_type), parameter :: fl(3) = [ieee_overflow, ieee_invalid, ieee_divide_by_zero]
    logical :: h0(3), h1(3), f1(3)
    real(dp) :: qg, ql, qga
    integer :: st, j
    do j = 1, 3
      call ieee_set_flag(fl(j), .false.)
      call ieee_get_halting_mode(fl(j), h0(j))
    end do
    st = -999
    call fin_step(fin, dt, theta, hs, t_f, qv, qg, ql, qga, status=st)
    do j = 1, 3
      call ieee_get_flag(fl(j), f1(j))
      call ieee_get_halting_mode(fl(j), h1(j))
    end do
    call check('Q5b-step ' // label, st == expect .and. .not. any(f1) .and. all(h0 .eqv. h1), real(st, dp))
  end subroutine fp_step_case

  subroutine test_q5b_fp_environment()
    type(fin_t) :: fin
    real(dp) :: dx(10), hs(10), qv(10)
    integer :: st

    print '(a)', 'Q5b fin_init and fin_step leave IEEE FP flags and halting modes untouched'
    dx = 0.1_dp
    call fp_init_case('valid fin', 10, dx, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                      fin_bc_dirichlet, fin_bc_insulated, fin_ok)
    call fp_init_case('rho*cp overflows', 10, dx, 20.0_dp, 1.0e200_dp, 1.0e200_dp, 1.0e-3_dp, 1.0_dp, &
                      fin_bc_insulated, fin_bc_insulated, fin_err_range)
    call fp_init_case('k/dx overflows', 10, dx, 1.0e307_dp, 8100.0_dp, 500.0_dp, 1.0_dp, 1.0_dp, &
                      fin_bc_insulated, fin_bc_insulated, fin_err_range)
    dx = 1.0e-320_dp
    call fp_init_case('dx denormal underflow', 10, dx, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                      fin_bc_insulated, fin_bc_insulated, fin_err_range)
    dx = 1.0e160_dp
    call fp_init_case('k*perim*delta overflows', 10, dx, 1.0e150_dp, 1.0_dp, 1.0_dp, 1.0e100_dp, 1.0e100_dp, &
                      fin_bc_insulated, fin_bc_insulated, fin_err_range)

    call fin_init_uniform(fin, 10, 1.0_dp, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                          fin_bc_dirichlet, 500.0_dp, fin_bc_insulated, 0.0_dp, 300.0_dp, status=st)
    hs = 100.0_dp; qv = 1.0e5_dp
    call fp_step_case('valid step', fin, 1.0e-2_dp, 0.5_dp, hs, 300.0_dp, qv, fin_ok)
    hs = 1.0e308_dp
    call fp_step_case('gs overflows', fin, 1.0e-2_dp, 0.5_dp, hs, 300.0_dp, qv, fin_err_range)
    hs = 100.0_dp; qv = 1.0e308_dp
    call fp_step_case('qv overflows', fin, 1.0e-2_dp, 0.5_dp, hs, 300.0_dp, qv, fin_err_range)
    qv = 0.0_dp
    call fp_step_case('cap/dt overflows (tiny dt)', fin, 1.0e-308_dp, 0.5_dp, hs, 300.0_dp, qv, fin_err_range)
    call fp_step_case('dt*loss overflows (huge dt)', fin, 1.0e307_dp, 1.0_dp, hs, 300.0_dp, qv, fin_err_range)
  end subroutine test_q5b_fp_environment

  function fin_sane(fin) result(ok)
    type(fin_t), intent(in) :: fin
    logical :: ok
    ok = all(ieee_is_finite(fin%dx)) .and. all(ieee_is_finite(fin%area_lat)) .and. &
         all(ieee_is_finite(fin%vol)) .and. all(ieee_is_finite(fin%cap)) .and. &
         all(ieee_is_finite(fin%g_e)) .and. all(ieee_is_finite(fin%g_w)) .and. &
         ieee_is_finite(fin%g_bl) .and. ieee_is_finite(fin%g_br) .and. ieee_is_finite(fin%length)
    if (ok) then
      ok = all(fin%dx > 0.0_dp) .and. all(fin%area_lat > 0.0_dp) .and. &
           all(fin%vol > 0.0_dp) .and. all(fin%cap > 0.0_dp) .and. fin%length > 0.0_dp
      if (fin%n >= 2) then
        ok = ok .and. all(fin%g_e(1:fin%n - 1) > 0.0_dp) .and. all(fin%g_w(2:fin%n) > 0.0_dp)
      end if
    end if
  end function fin_sane

  subroutine test_q5c_acceptance_region()
    type(fin_t) :: fin
    real(dp) :: vals(3), hvals(4), hs(100), dtm
    integer :: nn(2), bcl_list(3), bcr_list(3)
    integer :: il, ik, ir, ic, id, ip, in_, ibc, ih, st, ncase, nbad, n

    vals = [1.0e-10_dp, 1.0_dp, 1.0e10_dp]
    hvals = [0.0_dp, 1.0e-10_dp, 1.0_dp, 1.0e10_dp]
    nn = [1, 100]
    bcl_list = [fin_bc_insulated, fin_bc_dirichlet, fin_bc_dirichlet]
    bcr_list = [fin_bc_insulated, fin_bc_insulated, fin_bc_dirichlet]

    print '(a)', 'Q5c acceptance region across {1e-10, 1, 1e10}'
    ncase = 0; nbad = 0
    do il = 1, 3; do ik = 1, 3; do ir = 1, 3; do ic = 1, 3; do id = 1, 3; do ip = 1, 3
      do in_ = 1, 2
        n = nn(in_)
        do ibc = 1, 3
          call fin_init_uniform(fin, n, vals(il), vals(ik), vals(ir), vals(ic), vals(id), vals(ip), &
                                bcl_list(ibc), 500.0_dp, bcr_list(ibc), 400.0_dp, 300.0_dp, status=st)
          if (st /= fin_ok .or. .not. fin_sane(fin)) then
            nbad = nbad + 4
            ncase = ncase + 4
          else
            do ih = 1, 4
              hs(1:n) = hvals(ih)
              dtm = fin_max_stable_dt(fin, hs(1:n), 0.0_dp, status=st)
              ncase = ncase + 1
              if (st /= fin_ok .or. .not. (dtm > 0.0_dp)) nbad = nbad + 1
            end do
          end if
        end do
      end do
    end do; end do; end do; end do; end do; end do
    call check('Q5c acceptance region (17496 checks): 0 violations', nbad == 0 .and. ncase == 17496, real(nbad, dp))
  end subroutine test_q5c_acceptance_region

  function lcg_uniform(state) result(u)
    integer(int64), intent(inout) :: state
    real(dp) :: u
    state = mod(state * 16807_int64, 2147483647_int64)
    u = real(state, dp) / 2147483647.0_dp
  end function lcg_uniform

  subroutine test_q5d_random_sweep()
    type(fin_t) :: fin
    integer(int64) :: state
    integer :: isweep, j, i, n, bcl, bcr, st, nsamp, nacc, nrej, nvio
    real(dp) :: lo_e, hi_e, x, p(5), dx(20), hs(20), qv(20), t_saved(20)
    real(dp) :: dt, theta, t_f, qg, ql, qga, tl, tr, ti

    print '(a)', 'Q5d frozen 40000-sample randomised exception sweep (20k fin_init + 20k fin_step)'
    ! Part 1: 20000 fin_init samples (seed 54321)
    state = 54321_int64
    nsamp = 0; nacc = 0; nrej = 0; nvio = 0
    do isweep = 1, 2
      lo_e = merge(-300.0_dp, -80.0_dp, isweep == 1)
      hi_e = merge(300.0_dp, 80.0_dp, isweep == 1)
      do j = 1, 10000
        n = 1 + int(20.0_dp * lcg_uniform(state))
        do i = 1, n
          x = lcg_uniform(state)
          dx(i) = 10.0_dp**(lo_e + (hi_e - lo_e) * x)
        end do
        do i = 1, 5
          x = lcg_uniform(state)
          p(i) = 10.0_dp**(lo_e + (hi_e - lo_e) * x)
        end do
        bcl = merge(fin_bc_dirichlet, fin_bc_insulated, lcg_uniform(state) < 0.5_dp)
        bcr = merge(fin_bc_dirichlet, fin_bc_insulated, lcg_uniform(state) < 0.5_dp)
        tl = 500.0_dp; tr = 400.0_dp; ti = 300.0_dp
        call fin_init(fin, n, dx(1:n), p(1), p(2), p(3), p(4), p(5), bcl, tl, bcr, tr, ti, status=st)
        nsamp = nsamp + 1
        if (st == fin_ok) then
          nacc = nacc + 1
          if (.not. fin_sane(fin)) nvio = nvio + 1
        else if (st == fin_err_range) then
          nrej = nrej + 1
        else
          nvio = nvio + 1
        end if
      end do
    end do
    print '(a,i0,a,i0,a,i0)', '  Q5d-init samples=', nsamp, ' accepted=', nacc, ' rejected=', nrej
    call check('Q5d-init 20000 fin_init sweep: 0 violations', nvio == 0 .and. nsamp == 20000, real(nvio, dp))

    ! Part 2: 20000 fin_step samples (seed 98765)
    call fin_init_uniform(fin, 10, 1.0_dp, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                          fin_bc_dirichlet, 500.0_dp, fin_bc_insulated, 0.0_dp, 350.0_dp, status=st)
    state = 98765_int64
    nsamp = 0; nacc = 0; nrej = 0; nvio = 0
    do isweep = 1, 2
      lo_e = merge(-300.0_dp, -80.0_dp, isweep == 1)
      hi_e = merge(300.0_dp, 80.0_dp, isweep == 1)
      do j = 1, 10000
        fin%t = 350.0_dp
        t_saved(1:10) = fin%t
        dt = 10.0_dp**(lo_e + (hi_e - lo_e) * lcg_uniform(state))
        theta = lcg_uniform(state)
        do i = 1, 10
          x = lcg_uniform(state)
          hs(i) = merge(0.0_dp, 10.0_dp**(lo_e + (hi_e - lo_e) * lcg_uniform(state)), x < 0.2_dp)
          x = lcg_uniform(state)
          qv(i) = merge(0.0_dp, 10.0_dp**(lo_e + (hi_e - lo_e) * lcg_uniform(state)) * &
                                merge(-1.0_dp, 1.0_dp, lcg_uniform(state) < 0.5_dp), x < 0.2_dp)
        end do
        x = lcg_uniform(state)
        t_f = merge(0.0_dp, 10.0_dp**(lo_e + (hi_e - lo_e) * lcg_uniform(state)), x < 0.2_dp)
        call fin_step(fin, dt, theta, hs(1:10), t_f, qv(1:10), qg, ql, qga, status=st)
        nsamp = nsamp + 1
        if (st == fin_ok) then
          nacc = nacc + 1
          if (.not. (all(ieee_is_finite(fin%t)) .and. ieee_is_finite(qg) .and. &
                     ieee_is_finite(ql) .and. ieee_is_finite(qga))) nvio = nvio + 1
        else if (st == fin_err_range) then
          nrej = nrej + 1
          do i = 1, 10
            if (.not. same_bits(fin%t(i), t_saved(i))) nvio = nvio + 1
          end do
        else
          nvio = nvio + 1
        end if
      end do
    end do
    print '(a,i0,a,i0,a,i0)', '  Q5d-step samples=', nsamp, ' accepted=', nacc, ' rejected=', nrej
    call check('Q5d-step 20000 fin_step sweep: 0 violations', nvio == 0 .and. nsamp == 20000, real(nvio, dp))
  end subroutine test_q5d_random_sweep

  !> Added after independent audit (docs/v2_audit_addendum.md, criterion A3a):
  !> verify non-unit perimeter scaling in steady analytical T, fin_energy, q_gen_step, and q_loss_step.
  subroutine test_a3_perimeter()
    type(fin_t) :: fin
    integer :: ip, i, n
    real(dp) :: perims(3), length, k_val, rho, cp, delta, h_val, t_l, t_r, t_f
    real(dp) :: m_par, maxerr, tex, e_num, e_ex, e_rel, qg, ql, qga, q_ex
    real(dp) :: err_t, err_qg, err_ql, t_ex_const
    real(dp), allocatable :: hs(:), qv(:)
    character(len=16) :: lbl

    perims = [0.5_dp, 2.0_dp, 7.3_dp]
    length = 1.0_dp; k_val = 20.0_dp; rho = 8100.0_dp; cp = 500.0_dp
    delta = 1.0e-3_dp; h_val = 0.08_dp
    t_l = 500.0_dp; t_r = 400.0_dp; t_f = 300.0_dp
    m_par = sqrt(h_val / (k_val * delta))

    print '(a)', 'A3a (post-audit) non-unit perimeter in {0.5, 2.0, 7.3}'
    do ip = 1, 3
      write(lbl, '(f4.1)') perims(ip)

      n = 200
      allocate(hs(n), qv(n))
      hs = h_val; qv = 0.0_dp

      ! Steady dir/ins: temperature and extensive stored energy E_exact(perimeter)
      call fin_init_uniform(fin, n, length, k_val, rho, cp, delta, perims(ip), &
                            fin_bc_dirichlet, t_l, fin_bc_insulated, 0.0_dp, t_f)
      call fin_step(fin, 1.0e20_dp, 1.0_dp, hs, t_f, qv, qg, ql, qga)
      maxerr = 0.0_dp
      do i = 1, n
        tex = t_f + (t_l - t_f) * cosh(m_par * (length - fin%x_cell(i))) / cosh(m_par * length)
        maxerr = max(maxerr, abs(fin%t(i) - tex) / abs(t_l - t_f))
      end do
      call check('A3a-temp dir/ins P=' // trim(lbl) // ' rel err < 1e-4', maxerr < 1.0e-4_dp, maxerr)

      e_num = fin_energy(fin)
      e_ex = perims(ip) * rho * cp * delta * (length * t_f + (t_l - t_f) * tanh(m_par * length) / m_par)
      e_rel = abs(e_num - e_ex) / e_ex
      call check('A3a-en dir/ins P=' // trim(lbl) // ' rel err < 1e-4', e_rel < 1.0e-4_dp, e_rel)

      ! Steady dir/dir: temperature
      call fin_init_uniform(fin, n, length, k_val, rho, cp, delta, perims(ip), &
                            fin_bc_dirichlet, t_l, fin_bc_dirichlet, t_r, t_f)
      call fin_step(fin, 1.0e20_dp, 1.0_dp, hs, t_f, qv, qg, ql, qga)
      maxerr = 0.0_dp
      do i = 1, n
        tex = t_f + ((t_l - t_f) * sinh(m_par * (length - fin%x_cell(i))) + &
                     (t_r - t_f) * sinh(m_par * fin%x_cell(i))) / sinh(m_par * length)
        maxerr = max(maxerr, abs(fin%t(i) - tex) / abs(t_l - t_f))
      end do
      call check('A3a-temp dir/dir P=' // trim(lbl) // ' rel err < 1e-4', maxerr < 1.0e-4_dp, maxerr)
      deallocate(hs, qv)

      ! Steady insulated + uniform source starting from steady T_ex: checks T, q_gen, and q_loss
      n = 50
      allocate(hs(n), qv(n))
      hs = 500.0_dp; qv = 1.0e8_dp
      t_ex_const = t_f + qv(1) * delta / hs(1)
      q_ex = 1.0_dp * perims(ip) * delta * length * qv(1)
      call fin_init_uniform(fin, n, length, k_val, rho, cp, delta, perims(ip), &
                            fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, t_ex_const)
      call fin_step(fin, 1.0_dp, 1.0_dp, hs, t_f, qv, qg, ql, qga)
      err_t = maxval(abs(fin%t - t_ex_const)) / (eps * t_ex_const)
      err_qg = abs(qg - q_ex) / (eps * q_ex)
      err_ql = abs(ql - q_ex) / (eps * q_ex)
      call check('A3a-src T P=' // trim(lbl) // ' <= 100*eps*Tex', err_t <= 100.0_dp, err_t)
      call check('A3a-src q_gen P=' // trim(lbl) // ' <= 100*eps*Q', err_qg <= 100.0_dp, err_qg)
      call check('A3a-src q_loss P=' // trim(lbl) // ' <= 100*eps*Q', err_ql <= 100.0_dp, err_ql)
      deallocate(hs, qv)
    end do
  end subroutine test_a3_perimeter

  !> Added after independent audit (docs/v2_audit_addendum.md, criterion A4-fin):
  !> complete missing Q5a NaN/Inf/dt=0 checks, fin_lambda_g validation, and state preservation on failed init.
  subroutine a4_check_fin_kept(label, fin_obj, exp_st, got_st, n_sav, k_sav, t_sav)
    character(len=*), intent(in) :: label
    type(fin_t), intent(in) :: fin_obj
    integer, intent(in) :: exp_st, got_st, n_sav
    real(dp), intent(in) :: k_sav, t_sav(:)
    logical :: kept
    kept = .false.
    if (allocated(fin_obj%t)) then
      if (size(fin_obj%t) == size(t_sav)) then
        kept = (got_st == exp_st) .and. (fin_obj%n == n_sav) .and. &
               same_bits(fin_obj%k, k_sav) .and. all_same_bits(fin_obj%t, t_sav)
      end if
    end if
    call check(label, kept, real(got_st, dp))
  end subroutine a4_check_fin_kept

  subroutine test_a4_fin_validation()
    type(fin_t) :: fin, fin_uninit, fin_valid
    real(dp) :: dx(5), dx_bad(4), hs(5), hs_bad(4), qv(5), t_saved(5)
    real(dp) :: qg, ql, qga, nan, pinf, ninf, lam, dtm, k_saved
    integer :: st, n_saved

    nan = ieee_value(1.0_dp, ieee_quiet_nan)
    pinf = ieee_value(1.0_dp, ieee_positive_inf)
    ninf = -pinf
    dx = 0.2_dp; dx_bad = 0.25_dp; hs = 500.0_dp; hs_bad = 500.0_dp; qv = 0.0_dp

    print '(a)', 'A4-fin (post-audit) complete Q5a validation, fin_lambda_g, and failed-init state preservation'
    call fin_init_uniform(fin, 5, 1.0_dp, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                          fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, 350.0_dp, status=st)
    t_saved = fin%t

    ! Missing fin_step boundary/NaN/Inf checks
    call fin_step(fin, 1.0_dp, 0.5_dp, hs, pinf, qv, qg, ql, qga, status=st)
    call check('A4 fin_step t_f=+Inf -> fin_err_tf', st == fin_err_tf .and. all_same_bits(fin%t, t_saved), real(st, dp))
    call fin_step(fin, 1.0_dp, 0.5_dp, hs, ninf, qv, qg, ql, qga, status=st)
    call check('A4 fin_step t_f=-Inf -> fin_err_tf', st == fin_err_tf .and. all_same_bits(fin%t, t_saved), real(st, dp))
    qv = 0.0_dp; qv(2) = nan
    call fin_step(fin, 1.0_dp, 0.5_dp, hs, 300.0_dp, qv, qg, ql, qga, status=st)
    call check('A4 fin_step qvol=NaN -> fin_err_qvol', st == fin_err_qvol .and. all_same_bits(fin%t, t_saved), real(st, dp))
    qv(2) = ninf
    call fin_step(fin, 1.0_dp, 0.5_dp, hs, 300.0_dp, qv, qg, ql, qga, status=st)
    call check('A4 fin_step qvol=-Inf -> fin_err_qvol', st == fin_err_qvol .and. all_same_bits(fin%t, t_saved), real(st, dp))
    qv = 0.0_dp
    call fin_step(fin, 0.0_dp, 0.0_dp, hs, 300.0_dp, qv, qg, ql, qga, status=st)
    call check('A4 fin_step explicit dt=0 -> fin_err_dt', st == fin_err_dt .and. all_same_bits(fin%t, t_saved), real(st, dp))
    call fin_step(fin, nan, 0.0_dp, hs, 300.0_dp, qv, qg, ql, qga, status=st)
    call check('A4 fin_step explicit dt=NaN -> fin_err_dt', st == fin_err_dt .and. all_same_bits(fin%t, t_saved), real(st, dp))

    ! fin_lambda_g validation & parity with fin_max_stable_dt
    call fin_lambda_g(fin_uninit, hs, lam, status=st)
    call check('A4 fin_lambda_g uninit -> fin_err_uninit', st == fin_err_uninit, real(st, dp))
    call fin_lambda_g(fin, hs_bad, lam, status=st)
    call check('A4 fin_lambda_g size -> fin_err_size', st == fin_err_size, real(st, dp))
    hs(3) = -1.0_dp
    call fin_lambda_g(fin, hs, lam, status=st)
    call check('A4 fin_lambda_g h<0 -> fin_err_hsink', st == fin_err_hsink, real(st, dp))
    hs(3) = nan
    call fin_lambda_g(fin, hs, lam, status=st)
    call check('A4 fin_lambda_g h=NaN -> fin_err_hsink', st == fin_err_hsink, real(st, dp))
    hs(3) = pinf
    call fin_lambda_g(fin, hs, lam, status=st)
    call check('A4 fin_lambda_g h=+Inf -> fin_err_hsink', st == fin_err_hsink, real(st, dp))
    hs = 1.0e308_dp
    call fin_lambda_g(fin, hs, lam, status=st)
    call check('A4 fin_lambda_g overflow -> fin_err_range', st == fin_err_range, real(st, dp))
    hs = 500.0_dp
    call fin_lambda_g(fin, hs, lam, status=st)
    dtm = fin_max_stable_dt(fin, hs, 0.0_dp)
    call check('A4 fin_lambda_g parity == 2/dtmax', &
               st == fin_ok .and. abs(lam - 2.0_dp / dtm) <= 10.0_dp * eps * lam, abs(lam - 2.0_dp / dtm) / lam)

    ! State untouched before/after failed fin_init / fin_init_uniform on already-initialised fin_valid
    call fin_init_uniform(fin_valid, 5, 1.0_dp, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                          fin_bc_dirichlet, 500.0_dp, fin_bc_insulated, 0.0_dp, 350.0_dp, status=st)
    n_saved = fin_valid%n
    k_saved = fin_valid%k
    t_saved = fin_valid%t

    call fin_init(fin_valid, 0, dx, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                  fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, 300.0_dp, status=st)
    call a4_check_fin_kept('A4 fin_init failed (n=0) preserves valid state', fin_valid, fin_err_n, st, n_saved, k_saved, t_saved)

    call fin_init(fin_valid, 5, dx_bad, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                  fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, 300.0_dp, status=st)
    call a4_check_fin_kept('A4 fin_init failed (size) preserves valid state', &
                           fin_valid, fin_err_size, st, n_saved, k_saved, t_saved)

    call fin_init(fin_valid, 5, dx, 0.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                  fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, 300.0_dp, status=st)
    call a4_check_fin_kept('A4 fin_init failed (k=0) preserves valid state', fin_valid, fin_err_k, st, n_saved, k_saved, t_saved)

    call fin_init(fin_valid, 5, dx, 20.0_dp, 1.0e200_dp, 1.0e200_dp, 1.0e-3_dp, 1.0_dp, &
                  fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, 300.0_dp, status=st)
    call a4_check_fin_kept('A4 fin_init failed (range) preserves valid state', &
                           fin_valid, fin_err_range, st, n_saved, k_saved, t_saved)

    call fin_init_uniform(fin_valid, 5, 0.0_dp, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                          fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, 300.0_dp, status=st)
    call a4_check_fin_kept('A4 fin_init_uniform failed (length=0) preserves valid state', &
                           fin_valid, fin_err_dx, st, n_saved, k_saved, t_saved)

    call fin_init_uniform(fin_valid, 1, 1.0e308_dp, 20.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                          fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, 300.0_dp, status=st)
    call a4_check_fin_kept('A4 fin_init_uniform failed (range) preserves valid state', &
                           fin_valid, fin_err_range, st, n_saved, k_saved, t_saved)

    ! Uninitialised target remains unallocated on failed fin_init
    call fin_init(fin_uninit, 5, dx, -1.0_dp, 8100.0_dp, 500.0_dp, 1.0e-3_dp, 1.0_dp, &
                  fin_bc_insulated, 0.0_dp, fin_bc_insulated, 0.0_dp, 300.0_dp, status=st)
    call check('A4 fin_init failed on uninit stays unallocated', &
               st == fin_err_k .and. (.not. allocated(fin_uninit%t)), real(st, dp))
  end subroutine test_a4_fin_validation

end program test_fin1d
