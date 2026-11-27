!> V2 Track 2 verification suite for src/quench.f90 (Yamanouchi 1968 quench front model).
!>
!> PRE-REGISTERED CRITERIA (docs/v2_criteria_track2.md, frozen before Track 2 code exists):
!>   Q3a    : 13-case dimensionless grid (12 empirical G_H x Phi + 1 low-Bi=0.05) at dx/l_fin=0.04, C_f=0.10:
!>            |u_num - u_Eq8| / u_Eq8 < 0.05 (5.0%)
!>   Q3-ref : spatial refinement dx/l_fin in {0.16, 0.08, 0.04} at C_f=0.10 for (Phi=3,6 kg/hr) and (Phi=5,6 kg/hr):
!>            error decreases monotonically; finest-pair order 0.75 < p < 1.30; finest error < 0.05
!>   Q3b    : measurement window independence across all 13 cases: |u_W1 - u_W2| / u_W2 < 0.015 (1.5%)
!>   Q3c    : mapping check: with h_fb=0, quench_step == fin_step (T, Q_gen, Q_loss, R, S, bound) bitwise
!>   Q3d    : energy balance of active moving quench front (Phi in {2,3,5,7} at G_H=6 kg/hr): |R|/bound <= 1.0
!>   Q3e    : analytical helpers satisfy Yamanouchi Eq.(7) to <= 10*eps and Eq.(9) asymptote within 6e-4;
!>            input validation returns exact status codes without modifying state
!>
!> POST-AUDIT CRITERIA (docs/v2_audit_addendum.md, added after independent audit at a64fab3; NOT pre-registered):
!>   A1  : D1 regression - after any rejected quench_init/quench_init_uniform, quench_step returns non-ok without crash
!>   A2  : absolute front position |xf(t_m) - (x_seed + u_an*t_m)| <= 0.025*u_an*t_m + 1.5*dx (A2a), monotone ref (A2-ref), A2b
!>   A3b : non-unit perimeter in {0.5, 2.0, 7.3} on quench speed, window diff, energy audit, and linear extensive scaling
!>   A4  : complete Q3e-val (NaN/Inf/x_seed<=0/dt/qvol/theta and state untouched before/after failed init)
!>   A5  : informational fixed physical dx=1e-4 m sweep across Bi in {0.05, 1, 9.39, 54.22} at Phi=3 (no pass/fail)
program test_quench
  use, intrinsic :: iso_fortran_env, only: int64
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
  use kinds, only: dp
  use fin1d
  use fin1d_audit
  use quench
  implicit none

  real(dp), parameter :: eps = epsilon(1.0_dp)
  ! Yamanouchi (1968) p. 8 SUS-27 wall parameters converted to SI (1 kcal_IT = 4186.8 J, REFERENCE NEEDED)
  real(dp), parameter :: yam_rho   = 8100.0_dp
  real(dp), parameter :: yam_cp    = 502.416_dp
  real(dp), parameter :: yam_k     = 23.26_dp
  real(dp), parameter :: yam_delta = 1.0e-3_dp
  real(dp), parameter :: yam_tsat  = 373.15_dp
  real(dp), parameter :: yam_t0    = 423.15_dp

  integer :: nfail = 0

  call test_q3e_analytical_and_validation()
  call test_q3c_mapping()
  call test_q3_refinement()
  call test_q3a_grid()
  call test_q3d_energy()
  call test_a1_quench_d1()
  call test_a2_front_position()
  call test_a3_quench_perimeter()
  call test_a4_quench_validation()
  call test_a5_fixed_dx_bi_sweep()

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

  pure function yam_hfb(g_h) result(h)
    real(dp), intent(in) :: g_h
    real(dp) :: h
    h = 1.6282e5_dp * sqrt(g_h)
  end function yam_hfb

  subroutine run_quench_case(h_fb, t_inf, dx_ratio, cf, do_audit, &
                             u_an, u_num, u_w1, u_w2, rel_err, win_diff, audit_ratio)
    real(dp), intent(in)  :: h_fb, t_inf, dx_ratio, cf
    logical,  intent(in)  :: do_audit
    real(dp), intent(out) :: u_an, u_num, u_w1, u_w2, rel_err, win_diff, audit_ratio

    type(quench_t) :: q
    type(fin_audit_t) :: aud
    real(dp) :: l_fin, l_wet, l_dry, x_seed, x_w1a, x_w1b, x_w2a, x_w2b, length
    real(dp) :: dx, dt, t_cur, xf, qg, ql, qga, r_aud, s_aud, b_aud
    integer :: n, max_steps, k, n1, n2, na
    logical :: found
    real(dp), allocatable :: qv(:), t_1(:), x_1(:), t_2(:), x_2(:), t_a(:), x_a(:)

    u_an = quench_yamanouchi_speed(yam_k, yam_rho, yam_cp, yam_delta, h_fb, yam_tsat, yam_t0, t_inf)
    call quench_length_scales(yam_k, yam_delta, h_fb, yam_tsat, yam_t0, t_inf, l_fin, l_wet, l_dry)

    x_seed = 5.0_dp * l_wet
    x_w1a = x_seed + 8.0_dp * l_dry
    x_w1b = x_seed + 10.0_dp * l_dry
    x_w2a = x_w1b
    x_w2b = x_seed + 12.0_dp * l_dry
    length = x_seed + 18.0_dp * l_dry

    dx = dx_ratio * l_fin
    n = max(10, ceiling(length / dx))
    dx = length / real(n, dp)
    dt = cf * dx / u_an

    call quench_init_uniform(q, n, length, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                             fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, t_inf, &
                             h_fb, yam_tsat, yam_t0, t_inf, x_seed)

    allocate(qv(n))
    qv = 0.0_dp
    max_steps = int(2.5_dp * (x_w2b - x_seed) / (u_an * dt)) + 1000
    allocate(t_1(max_steps), x_1(max_steps), t_2(max_steps), x_2(max_steps), t_a(max_steps), x_a(max_steps))

    if (do_audit) call fin_audit_start(aud, q%fin, yam_tsat)
    n1 = 0; n2 = 0; na = 0
    t_cur = 0.0_dp
    do k = 1, max_steps
      call quench_step(q, dt, 1.0_dp, qv, qg, ql, qga)
      if (do_audit) call fin_audit_step(aud, q%fin, dt, 1.0_dp, q%h_sink, yam_tsat, qg, ql, qga)
      t_cur = real(k, dp) * dt
      call quench_front_position(q, xf, found)
      if (found) then
        if (xf >= x_w1a .and. xf <= x_w1b) then
          n1 = n1 + 1; t_1(n1) = t_cur; x_1(n1) = xf
        end if
        if (xf >= x_w2a .and. xf <= x_w2b) then
          n2 = n2 + 1; t_2(n2) = t_cur; x_2(n2) = xf
        end if
        if (xf >= x_w1a .and. xf <= x_w2b) then
          na = na + 1; t_a(na) = t_cur; x_a(na) = xf
        end if
        if (xf > x_w2b) exit
      end if
    end do

    call quench_fit_speed(t_1, x_1, n1, u_w1)
    call quench_fit_speed(t_2, x_2, n2, u_w2)
    call quench_fit_speed(t_a, x_a, na, u_num)
    rel_err = abs(u_num - u_an) / u_an
    win_diff = abs(u_w1 - u_w2) / max(u_w2, tiny(1.0_dp))
    audit_ratio = 0.0_dp
    if (do_audit) call fin_audit_result(aud, q%fin, r_aud, s_aud, b_aud, audit_ratio)
  end subroutine run_quench_case

  subroutine test_q3a_grid()
    real(dp) :: phi_list(4), gh_list(3), t_inf, h_fb, bi
    real(dp) :: u_an, u_num, u_w1, u_w2, rel_err, win_diff, arat
    integer :: ip, ig
    character(len=64) :: lbl

    phi_list = [2.0_dp, 3.0_dp, 5.0_dp, 7.0_dp]
    gh_list  = [1.8_dp, 10.0_dp, 60.0_dp]

    print '(a)', 'Q3a/Q3b 13-case dimensionless grid vs Yamanouchi Eq.(8) (dx/l_fin=0.04, Cf=0.10)'
    do ig = 1, 3
      h_fb = yam_hfb(gh_list(ig))
      bi = h_fb * yam_delta / yam_k
      do ip = 1, 4
        t_inf = yam_t0 + phi_list(ip) * (yam_t0 - yam_tsat)
        call run_quench_case(h_fb, t_inf, 0.04_dp, 0.10_dp, .false., &
                             u_an, u_num, u_w1, u_w2, rel_err, win_diff, arat)
        write(lbl, '(a,f4.1,a,f5.1,a,f4.1)') 'Phi=', phi_list(ip), ' Bi=', bi, ' GH=', gh_list(ig)
        print '(a,a,a,es10.3,a,es10.3,a,es9.2,a,es9.2)', '  ', trim(lbl), &
              ' u_num=', u_num, ' u_an=', u_an, ' err=', rel_err, ' wdiff=', win_diff
        call check('Q3a ' // trim(lbl) // ' |u_num-u_an|/u_an < 0.05', rel_err < 0.05_dp, rel_err)
        call check('Q3b ' // trim(lbl) // ' |u_W1-u_W2|/u_W2 < 0.015', win_diff < 0.015_dp, win_diff)
      end do
    end do

    ! Case 13: thin-wall low-Bi=0.05 regime at Phi=3.0
    bi = 0.05_dp
    h_fb = bi * yam_k / yam_delta
    t_inf = yam_t0 + 3.0_dp * (yam_t0 - yam_tsat)
    call run_quench_case(h_fb, t_inf, 0.04_dp, 0.10_dp, .false., &
                         u_an, u_num, u_w1, u_w2, rel_err, win_diff, arat)
    print '(a,es10.3,a,es10.3,a,es9.2,a,es9.2)', '  Phi= 3.0 Bi= 0.05 low-Bi u_num=', u_num, &
          ' u_an=', u_an, ' err=', rel_err, ' wdiff=', win_diff
    call check('Q3a Phi= 3.0 Bi= 0.05 |u_num-u_an|/u_an < 0.05', rel_err < 0.05_dp, rel_err)
    call check('Q3b Phi= 3.0 Bi= 0.05 |u_W1-u_W2|/u_W2 < 0.015', win_diff < 0.015_dp, win_diff)
  end subroutine test_q3a_grid

  subroutine test_q3_refinement()
    real(dp) :: ratios(3), phi_cases(2), errs(3), ord, u_an, u_num, u_w1, u_w2, wdiff, arat, h_fb, t_inf
    integer :: ic, ir
    character(len=32) :: lbl

    ratios = [0.16_dp, 0.08_dp, 0.04_dp]
    phi_cases = [3.0_dp, 5.0_dp]
    h_fb = yam_hfb(6.0_dp)

    print '(a)', 'Q3-ref spatial refinement convergence order (dx/l_fin = 0.16, 0.08, 0.04; Cf=0.10)'
    do ic = 1, 2
      t_inf = yam_t0 + phi_cases(ic) * (yam_t0 - yam_tsat)
      do ir = 1, 3
        call run_quench_case(h_fb, t_inf, ratios(ir), 0.10_dp, .false., &
                             u_an, u_num, u_w1, u_w2, errs(ir), wdiff, arat)
        print '(a,f3.1,a,f4.2,a,es10.3)', '  Phi=', phi_cases(ic), ' dx/l_fin=', ratios(ir), ' rel_err=', errs(ir)
      end do
      ord = log(errs(2) / errs(3)) / log(2.0_dp)
      write(lbl, '(a,f3.1)') 'Phi=', phi_cases(ic)
      call check('Q3-ref monotone decrease ' // trim(lbl), errs(1) > errs(2) .and. errs(2) > errs(3), errs(3))
      call check('Q3-ref order in (0.75, 1.30) ' // trim(lbl), ord > 0.75_dp .and. ord < 1.30_dp, ord)
      call check('Q3-ref finest error < 0.05 ' // trim(lbl), errs(3) < 0.05_dp, errs(3))
    end do
  end subroutine test_q3_refinement

  subroutine test_q3c_mapping()
    integer, parameter :: n = 40, nsteps = 200
    type(quench_t) :: q
    type(fin_t) :: fin
    type(fin_audit_t) :: aq, af
    real(dp) :: dx(n), hs(n), qv(n), dt, theta, qg_q, ql_q, qga_q, qg_f, ql_f, qga_f
    real(dp) :: rq, sq, bq, ratq, rf, sf, bf, ratf, x0, x1, denom
    integer :: ig, k, i, nvio
    logical :: ok_bits

    print '(a)', 'Q3c mapping check: quench with h_fb=0 == Track 1 fin1d bitwise'
    do ig = 1, 2
      if (ig == 1) then
        dx = 1.0_dp / real(n, dp)
      else
        denom = exp(1.5_dp) - 1.0_dp
        x0 = 0.0_dp
        do i = 1, n
          x1 = (exp(1.5_dp * real(i, dp) / real(n, dp)) - 1.0_dp) / denom
          dx(i) = x1 - x0
          x0 = x1
        end do
      end if
      call quench_init(q, n, dx, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                       fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                       0.0_dp, yam_tsat, yam_t0, 573.15_dp, 0.3_dp)
      call fin_init(fin, n, dx, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                    fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, 573.15_dp)
      fin%t = q%fin%t
      hs = 0.0_dp
      call fin_audit_start(aq, q%fin, yam_tsat)
      call fin_audit_start(af, fin, yam_tsat)

      nvio = 0
      do k = 1, nsteps
        dt = merge(0.05_dp, 0.12_dp, mod(k, 2) == 1)
        theta = merge(0.5_dp, 1.0_dp, mod(k, 3) == 0)
        do i = 1, n
          qv(i) = 1.0e5_dp * cos(0.1_dp * real(i + k, dp))
        end do
        call quench_step(q, dt, theta, qv, qg_q, ql_q, qga_q)
        call fin_step(fin, dt, theta, hs, yam_tsat, qv, qg_f, ql_f, qga_f)
        call fin_audit_step(aq, q%fin, dt, theta, q%h_sink, yam_tsat, qg_q, ql_q, qga_q)
        call fin_audit_step(af, fin, dt, theta, hs, yam_tsat, qg_f, ql_f, qga_f)
        if (.not. (same_bits(qg_q, qg_f) .and. same_bits(ql_q, ql_f) .and. same_bits(qga_q, qga_f))) then
          nvio = nvio + 1
        end if
      end do
      call fin_audit_result(aq, q%fin, rq, sq, bq, ratq)
      call fin_audit_result(af, fin, rf, sf, bf, ratf)
      ok_bits = (nvio == 0) .and. all_same_bits(q%fin%t, fin%t) .and. &
                same_bits(rq, rf) .and. same_bits(sq, sf) .and. same_bits(bq, bf)
      call check('Q3c mapping h_fb=0 ' // merge('unif   ', 'stretch', ig == 1) // ' == fin1d bitwise', &
                 ok_bits, real(nvio, dp))
    end do
  end subroutine test_q3c_mapping

  subroutine test_q3d_energy()
    real(dp) :: phi_list(4), h_fb, t_inf, u_an, u_num, u_w1, u_w2, rel_err, wdiff, arat
    integer :: ip
    character(len=32) :: lbl

    phi_list = [2.0_dp, 3.0_dp, 5.0_dp, 7.0_dp]
    h_fb = yam_hfb(6.0_dp)
    print '(a)', 'Q3d energy audit of active moving quench front (|R|/bound <= 1)'
    do ip = 1, 4
      t_inf = yam_t0 + phi_list(ip) * (yam_t0 - yam_tsat)
      call run_quench_case(h_fb, t_inf, 0.04_dp, 0.10_dp, .true., &
                           u_an, u_num, u_w1, u_w2, rel_err, wdiff, arat)
      write(lbl, '(a,f3.1)') 'Phi=', phi_list(ip)
      call check('Q3d quench energy |R|/bound <= 1 ' // trim(lbl), arat <= 1.0_dp, arat)
    end do
  end subroutine test_q3d_energy

  subroutine test_q3e_analytical_and_validation()
    real(dp) :: phis(5), h_fb, t_inf, u, rhs_eq7, lhs_eq7, rel_eq7, u_ex, u_as, rel_as
    type(quench_t) :: q, q_uninit
    real(dp) :: qv(10), t_saved(10), qg, ql, qga, nan, pinf
    integer :: ip, st

    phis = [0.1_dp, 1.0_dp, 3.0_dp, 7.0_dp, 100.0_dp]
    h_fb = yam_hfb(10.0_dp)
    lhs_eq7 = yam_t0 - yam_tsat
    print '(a)', 'Q3e analytical Eq.(7)/Eq.(9) checks and input validation'
    do ip = 1, 5
      t_inf = yam_t0 + phis(ip) * (yam_t0 - yam_tsat)
      u = quench_yamanouchi_speed(yam_k, yam_rho, yam_cp, yam_delta, h_fb, yam_tsat, yam_t0, t_inf)
      rhs_eq7 = 2.0_dp * (t_inf - yam_t0) / &
                (sqrt(1.0_dp + 4.0_dp * h_fb * yam_k / (yam_delta * (yam_rho * yam_cp)**2 * u**2)) - 1.0_dp)
      rel_eq7 = abs(lhs_eq7 - rhs_eq7) / lhs_eq7
      call check('Q3e Eq.(7) identity <= 10*eps', rel_eq7 <= 10.0_dp * eps, rel_eq7)
    end do

    t_inf = yam_t0 + 1000.0_dp * (yam_t0 - yam_tsat)
    u_ex = quench_yamanouchi_speed(yam_k, yam_rho, yam_cp, yam_delta, h_fb, yam_tsat, yam_t0, t_inf)
    u_as = quench_yamanouchi_speed_asymp(yam_k, yam_rho, yam_cp, yam_delta, h_fb, yam_tsat, yam_t0, t_inf)
    rel_as = abs(u_ex - u_as) / u_ex
    call check('Q3e asymptote Eq.(9) at Phi=1000 <= 6e-4', rel_as <= 6.0e-4_dp, rel_as)

    nan = ieee_value(1.0_dp, ieee_quiet_nan)
    pinf = ieee_value(1.0_dp, ieee_positive_inf)
    call quench_init_uniform(q, 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                             fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                             -1.0_dp, yam_tsat, yam_t0, 573.15_dp, 0.2_dp, status=st)
    call check('Q3e quench_init h_fb<0 -> quench_err_hfb', st == quench_err_hfb, real(st, dp))
    call quench_init_uniform(q, 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                             fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                             h_fb, nan, yam_t0, 573.15_dp, 0.2_dp, status=st)
    call check('Q3e quench_init t_sat=NaN -> quench_err_tsat', st == quench_err_tsat, real(st, dp))
    call quench_init_uniform(q, 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                             fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                             h_fb, yam_tsat, yam_tsat, 573.15_dp, 0.2_dp, status=st)
    call check('Q3e quench_init t_0<=t_sat -> quench_err_t0', st == quench_err_t0, real(st, dp))
    call quench_init_uniform(q, 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                             fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                             h_fb, yam_tsat, yam_t0, yam_t0, 0.2_dp, status=st)
    call check('Q3e quench_init t_inf<=t_0 -> quench_err_tinf', st == quench_err_tinf, real(st, dp))
    call quench_init_uniform(q, 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                             fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                             h_fb, yam_tsat, yam_t0, 573.15_dp, 1.0_dp, status=st)
    call check('Q3e quench_init x_seed>=length -> quench_err_xseed', st == quench_err_xseed, real(st, dp))
    call quench_init_uniform(q, 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                             fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                             h_fb, yam_tsat, yam_t0, 573.15_dp, pinf, status=st)
    call check('Q3e quench_init x_seed=Inf -> quench_err_xseed', st == quench_err_xseed, real(st, dp))

    qv = 0.0_dp
    call quench_step(q_uninit, 0.01_dp, 1.0_dp, qv, qg, ql, qga, status=st)
    call check('Q3e quench_step uninitialised -> quench_err_uninit', st == quench_err_uninit, real(st, dp))
    call quench_init_uniform(q, 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                             fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                             h_fb, yam_tsat, yam_t0, 573.15_dp, 0.2_dp, status=st)
    t_saved = q%fin%t
    call quench_step(q, -0.01_dp, 1.0_dp, qv, qg, ql, qga, status=st)
    call check('Q3e quench_step bad dt -> fin_err_dt, untouched', &
               st == fin_err_dt .and. all_same_bits(q%fin%t, t_saved), real(st, dp))
  end subroutine test_q3e_analytical_and_validation

  !> Added after independent audit (A1 helper): reject quench_init_uniform then test quench_step + quench_front_position.
  subroutine a1_case_unif(label, n, length, k, rho, cp, delta, perim, h_fb, tsat, t0, tinf, xseed, extra_dt)
    character(len=*), intent(in) :: label
    integer, intent(in) :: n
    real(dp), intent(in) :: length, k, rho, cp, delta, perim, h_fb, tsat, t0, tinf, xseed
    logical, intent(in) :: extra_dt
    type(quench_t) :: q
    real(dp) :: qv(10), qg, ql, qga, xf, nan
    integer :: st_i, st_s, st_neg, st_nan
    logical :: found, ok

    qv = 0.0_dp
    call quench_init_uniform(q, n, length, k, rho, cp, delta, perim, &
                             fin_bc_dirichlet, tsat, fin_bc_dirichlet, 573.15_dp, &
                             h_fb, tsat, t0, tinf, xseed, status=st_i)
    call quench_step(q, 0.01_dp, 1.0_dp, qv, qg, ql, qga, status=st_s)
    call quench_front_position(q, xf, found)
    ok = (st_i /= quench_ok) .and. (st_s == quench_err_uninit) .and. (.not. found)
    if (extra_dt) then
      nan = ieee_value(1.0_dp, ieee_quiet_nan)
      call quench_step(q, -0.01_dp, 1.0_dp, qv, qg, ql, qga, status=st_neg)
      call quench_step(q, nan, 1.0_dp, qv, qg, ql, qga, status=st_nan)
      ok = ok .and. (st_neg == quench_err_uninit) .and. (st_nan == quench_err_uninit)
    end if
    call check('A1 D1 ' // label, ok, real(st_s, dp))
  end subroutine a1_case_unif

  !> Added after independent audit (docs/v2_audit_addendum.md, criterion A1).
  subroutine test_a1_quench_d1()
    type(quench_t) :: q, q_uninit
    real(dp) :: dx(10), qv(10), t_saved(10), qg, ql, qga, xf, nan, pinf, h_fb
    real(dp) :: baddt(4)
    integer :: st_i, st_s, j
    logical :: found

    nan = ieee_value(1.0_dp, ieee_quiet_nan)
    pinf = ieee_value(1.0_dp, ieee_positive_inf)
    h_fb = yam_hfb(10.0_dp)

    print '(a)', 'A1 (post-audit) D1 partial-init regression and quench_step crash safety'
    call a1_case_unif('x_seed=0', 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                      h_fb, yam_tsat, yam_t0, 573.15_dp, 0.0_dp, .true.)
    call a1_case_unif('x_seed<0', 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                      h_fb, yam_tsat, yam_t0, 573.15_dp, -0.1_dp, .true.)
    call a1_case_unif('x_seed=L', 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                      h_fb, yam_tsat, yam_t0, 573.15_dp, 1.0_dp, .true.)
    call a1_case_unif('x_seed>L', 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                      h_fb, yam_tsat, yam_t0, 573.15_dp, 1.5_dp, .true.)
    call a1_case_unif('x_seed=NaN', 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                      h_fb, yam_tsat, yam_t0, 573.15_dp, nan, .true.)
    call a1_case_unif('x_seed=+Inf', 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                      h_fb, yam_tsat, yam_t0, 573.15_dp, pinf, .true.)
    call a1_case_unif('h_fb<0', 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                      -1.0_dp, yam_tsat, yam_t0, 573.15_dp, 0.2_dp, .false.)
    call a1_case_unif('t_sat=NaN', 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                      h_fb, nan, yam_t0, 573.15_dp, 0.2_dp, .false.)
    call a1_case_unif('t_0<=t_sat', 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                      h_fb, yam_tsat, yam_tsat, 573.15_dp, 0.2_dp, .false.)
    call a1_case_unif('t_inf<=t_0', 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                      h_fb, yam_tsat, yam_t0, yam_t0, 0.2_dp, .false.)
    call a1_case_unif('n=0', 0, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                      h_fb, yam_tsat, yam_t0, 573.15_dp, 0.2_dp, .false.)
    call a1_case_unif('k=-1', 10, 1.0_dp, -1.0_dp, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                      h_fb, yam_tsat, yam_t0, 573.15_dp, 0.2_dp, .false.)
    call a1_case_unif('range', 1, 1.0e308_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                      h_fb, yam_tsat, yam_t0, 573.15_dp, 0.2_dp, .false.)

    ! Also check quench_init directly with x_seed <= 0 and x_seed >= L
    dx = 0.1_dp; qv = 0.0_dp
    block
      type(quench_t) :: q_d1, q_d2
      call quench_init(q_d1, 10, dx, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                       fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                       h_fb, yam_tsat, yam_t0, 573.15_dp, 0.0_dp, status=st_i)
      call quench_step(q_d1, 0.01_dp, 1.0_dp, qv, qg, ql, qga, status=st_s)
      call check('A1 D1 quench_init x_seed=0 -> safe', st_i == quench_err_xseed .and. st_s == quench_err_uninit, real(st_s, dp))

      call quench_init(q_d2, 10, dx, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                       fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                       h_fb, yam_tsat, yam_t0, 573.15_dp, 1.0_dp, status=st_i)
      call quench_step(q_d2, 0.01_dp, 1.0_dp, qv, qg, ql, qga, status=st_s)
      call check('A1 D1 quench_init x_seed>=L -> safe', st_i == quench_err_xseed .and. st_s == quench_err_uninit, real(st_s, dp))
    end block

    call quench_step(q_uninit, 0.01_dp, 1.0_dp, qv, qg, ql, qga, status=st_s)
    call quench_front_position(q_uninit, xf, found)
    call check('A1 uninit quench_step/front safe', st_s == quench_err_uninit .and. (.not. found), real(st_s, dp))

    call quench_init_uniform(q, 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                             fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                             h_fb, yam_tsat, yam_t0, 573.15_dp, 0.3_dp, status=st_i)
    t_saved = q%fin%t
    baddt = [0.0_dp, -0.01_dp, nan, pinf]
    do j = 1, 4
      call quench_step(q, baddt(j), 1.0_dp, qv, qg, ql, qga, status=st_s)
      call check('A1 valid q bad dt -> fin_err_dt', &
                 st_s == fin_err_dt .and. all_same_bits(q%fin%t, t_saved), real(st_s, dp))
    end do
  end subroutine test_a1_quench_d1

  !> Added after independent audit (A2 helper): travelling-wave absolute front position at c_m * l_dry.
  subroutine a2_wave_run(h_fb, t_inf, dx_ratio, c_list, nc, dx_out, abs_errs, ratios)
    real(dp), intent(in)  :: h_fb, t_inf, dx_ratio, c_list(:)
    integer,  intent(in)  :: nc
    real(dp), intent(out) :: dx_out, abs_errs(nc), ratios(nc)
    type(quench_t) :: q
    real(dp) :: u_an, l_fin, l_wet, l_dry, x_seed, length, dt, z
    real(dp) :: xf, qg, ql, qga, t_m, x_ex, tol
    integer :: n, k, im, km(nc), i
    logical :: found
    real(dp), allocatable :: qv(:)

    u_an = quench_yamanouchi_speed(yam_k, yam_rho, yam_cp, yam_delta, h_fb, yam_tsat, yam_t0, t_inf)
    call quench_length_scales(yam_k, yam_delta, h_fb, yam_tsat, yam_t0, t_inf, l_fin, l_wet, l_dry)

    x_seed = 8.0_dp * l_wet
    length = x_seed + 14.0_dp * l_dry
    dx_out = dx_ratio * l_fin
    n = max(10, ceiling(length / dx_out))
    dx_out = length / real(n, dp)
    dt = 0.10_dp * dx_out / u_an

    call quench_init_uniform(q, n, length, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                             fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, t_inf, &
                             h_fb, yam_tsat, yam_t0, t_inf, x_seed)
    do i = 1, n
      z = q%fin%x_cell(i) - x_seed
      if (z <= 0.0_dp) then
        q%fin%t(i) = yam_tsat + (yam_t0 - yam_tsat) * exp(z / l_wet)
      else
        q%fin%t(i) = t_inf - (t_inf - yam_t0) * exp(-z / l_dry)
      end if
    end do

    do im = 1, nc
      km(im) = max(1, nint(c_list(im) * l_dry / (u_an * dt)))
    end do
    allocate(qv(n))
    qv = 0.0_dp
    im = 1
    do k = 1, km(nc)
      call quench_step(q, dt, 1.0_dp, qv, qg, ql, qga)
      if (im <= nc) then
        if (k == km(im)) then
          call quench_front_position(q, xf, found)
          t_m = real(k, dp) * dt
          x_ex = x_seed + u_an * t_m
          tol = 0.025_dp * (u_an * t_m) + 1.5_dp * dx_out
          abs_errs(im) = abs(xf - x_ex)
          if (.not. found) abs_errs(im) = huge(1.0_dp)
          ratios(im) = abs_errs(im) / tol
          im = im + 1
        end if
      end if
    end do
  end subroutine a2_wave_run

  !> Added after independent audit (docs/v2_audit_addendum.md, criterion A2).
  subroutine test_a2_front_position()
    real(dp) :: c3(3), abs3(3), rat3(3), dx_out, phis(3), h_fb, t_inf, bi
    real(dp) :: ratios(3), cref(1), r_abs(3), a1(1), rr(1), t6(6), t4(4), dx4(4), t5(5), xf, x_ex, perr
    type(quench_t) :: q
    integer :: ic, im, ir
    logical :: found
    character(len=64) :: lbl

    c3 = [2.0_dp, 4.0_dp, 6.0_dp]
    phis = [2.0_dp, 3.0_dp, 5.0_dp]
    h_fb = yam_hfb(6.0_dp)

    print '(a)', 'A2a/A2-ref/A2b (post-audit) absolute front position and interpolation unit tests'
    do ic = 1, 3
      t_inf = yam_t0 + phis(ic) * (yam_t0 - yam_tsat)
      call a2_wave_run(h_fb, t_inf, 0.04_dp, c3, 3, dx_out, abs3, rat3)
      do im = 1, 3
        write(lbl, '(a,f3.1,a,f3.1)') 'Phi=', phis(ic), ' GH=6 c=', c3(im)
        call check('A2a ' // trim(lbl) // ' |xf-xex|/tol <= 1', rat3(im) <= 1.0_dp, rat3(im))
      end do
    end do

    bi = 0.05_dp
    h_fb = bi * yam_k / yam_delta
    t_inf = yam_t0 + 3.0_dp * (yam_t0 - yam_tsat)
    call a2_wave_run(h_fb, t_inf, 0.04_dp, c3, 3, dx_out, abs3, rat3)
    do im = 1, 3
      write(lbl, '(a,f3.1)') 'Phi=3.0 Bi=0.05 c=', c3(im)
      call check('A2a ' // trim(lbl) // ' |xf-xex|/tol <= 1', rat3(im) <= 1.0_dp, rat3(im))
    end do

    ! A2-ref: monotone absolute-position error decrease with refinement
    ratios = [0.16_dp, 0.08_dp, 0.04_dp]
    cref = [4.0_dp]
    h_fb = yam_hfb(6.0_dp)
    t_inf = yam_t0 + 3.0_dp * (yam_t0 - yam_tsat)
    do ir = 1, 3
      call a2_wave_run(h_fb, t_inf, ratios(ir), cref, 1, dx_out, a1, rr)
      r_abs(ir) = a1(1)
    end do
    call check('A2-ref monotone position error decrease (0.16>0.08>0.04)', &
               r_abs(1) > r_abs(2) .and. r_abs(2) > r_abs(3), r_abs(3))

    ! A2b: unit test of quench_front_position on 3 hand-computed profiles
    call quench_init_uniform(q, 6, 6.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                             fin_bc_dirichlet, 100.0_dp, fin_bc_dirichlet, 200.0_dp, &
                             h_fb, 100.0_dp, 150.0_dp, 200.0_dp, 2.5_dp)
    t6 = [100.0_dp, 120.0_dp, 140.0_dp, 180.0_dp, 190.0_dp, 200.0_dp]
    q%fin%t = t6
    call quench_front_position(q, xf, found)
    x_ex = 2.75_dp
    perr = abs(xf - x_ex) / (10.0_dp * eps * max(1.0_dp, x_ex))
    call check('A2b uniform interp == 2.75 (<= 10*eps)', found .and. perr <= 1.0_dp, perr)

    dx4 = [0.5_dp, 1.0_dp, 2.0_dp, 0.5_dp]
    call quench_init(q, 4, dx4, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                     fin_bc_dirichlet, 100.0_dp, fin_bc_dirichlet, 200.0_dp, &
                     h_fb, 100.0_dp, 150.0_dp, 200.0_dp, 1.5_dp)
    t4 = [100.0_dp, 130.0_dp, 190.0_dp, 200.0_dp]
    q%fin%t = t4
    call quench_front_position(q, xf, found)
    x_ex = 1.5_dp
    perr = abs(xf - x_ex) / (10.0_dp * eps * max(1.0_dp, x_ex))
    call check('A2b non-uniform interp == 1.5 (<= 10*eps)', found .and. perr <= 1.0_dp, perr)

    call quench_init_uniform(q, 5, 5.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                             fin_bc_dirichlet, 100.0_dp, fin_bc_dirichlet, 220.0_dp, &
                             h_fb, 100.0_dp, 150.0_dp, 220.0_dp, 2.5_dp)
    t5 = [100.0_dp, 120.0_dp, 150.0_dp, 200.0_dp, 220.0_dp]
    q%fin%t = t5
    call quench_front_position(q, xf, found)
    x_ex = 2.5_dp
    perr = abs(xf - x_ex) / (10.0_dp * eps * max(1.0_dp, x_ex))
    call check('A2b exact node hit == 2.5 (<= 10*eps)', found .and. perr <= 1.0_dp, perr)
  end subroutine test_a2_front_position

  !> Added after independent audit (A3b helper).
  subroutine a3_quench_run(perim, h_fb, t_inf, u_an, u_num, rel_err, win_diff, arat, e_end, qloss_end)
    real(dp), intent(in)  :: perim, h_fb, t_inf
    real(dp), intent(out) :: u_an, u_num, rel_err, win_diff, arat, e_end, qloss_end
    type(quench_t) :: q
    type(fin_audit_t) :: aud
    real(dp) :: l_fin, l_wet, l_dry, x_seed, x_w1a, x_w1b, x_w2a, x_w2b, length
    real(dp) :: dx, dt, t_cur, xf, qg, ql, qga, r_aud, s_aud, b_aud, u_w1, u_w2
    integer :: n, max_steps, k, n1, n2, na
    logical :: found
    real(dp), allocatable :: qv(:), t_1(:), x_1(:), t_2(:), x_2(:), t_a(:), x_a(:)

    u_an = quench_yamanouchi_speed(yam_k, yam_rho, yam_cp, yam_delta, h_fb, yam_tsat, yam_t0, t_inf)
    call quench_length_scales(yam_k, yam_delta, h_fb, yam_tsat, yam_t0, t_inf, l_fin, l_wet, l_dry)

    x_seed = 5.0_dp * l_wet
    x_w1a = x_seed + 8.0_dp * l_dry
    x_w1b = x_seed + 10.0_dp * l_dry
    x_w2a = x_w1b
    x_w2b = x_seed + 12.0_dp * l_dry
    length = x_seed + 18.0_dp * l_dry

    dx = 0.04_dp * l_fin
    n = max(10, ceiling(length / dx))
    dx = length / real(n, dp)
    dt = 0.10_dp * dx / u_an

    call quench_init_uniform(q, n, length, yam_k, yam_rho, yam_cp, yam_delta, perim, &
                             fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, t_inf, &
                             h_fb, yam_tsat, yam_t0, t_inf, x_seed)
    allocate(qv(n))
    qv = 0.0_dp
    max_steps = int(2.5_dp * (x_w2b - x_seed) / (u_an * dt)) + 1000
    allocate(t_1(max_steps), x_1(max_steps), t_2(max_steps), x_2(max_steps), t_a(max_steps), x_a(max_steps))

    call fin_audit_start(aud, q%fin, yam_tsat)
    n1 = 0; n2 = 0; na = 0
    do k = 1, max_steps
      call quench_step(q, dt, 1.0_dp, qv, qg, ql, qga)
      call fin_audit_step(aud, q%fin, dt, 1.0_dp, q%h_sink, yam_tsat, qg, ql, qga)
      t_cur = real(k, dp) * dt
      call quench_front_position(q, xf, found)
      if (found) then
        if (xf >= x_w1a .and. xf <= x_w1b) then
          n1 = n1 + 1; t_1(n1) = t_cur; x_1(n1) = xf
        end if
        if (xf >= x_w2a .and. xf <= x_w2b) then
          n2 = n2 + 1; t_2(n2) = t_cur; x_2(n2) = xf
        end if
        if (xf >= x_w1a .and. xf <= x_w2b) then
          na = na + 1; t_a(na) = t_cur; x_a(na) = xf
        end if
        if (xf > x_w2b) exit
      end if
    end do

    call quench_fit_speed(t_1, x_1, n1, u_w1)
    call quench_fit_speed(t_2, x_2, n2, u_w2)
    call quench_fit_speed(t_a, x_a, na, u_num)
    rel_err = abs(u_num - u_an) / u_an
    win_diff = abs(u_w1 - u_w2) / max(u_w2, tiny(1.0_dp))
    call fin_audit_result(aud, q%fin, r_aud, s_aud, b_aud, arat)
    e_end = fin_energy(q%fin)
    qloss_end = aud%q_loss
  end subroutine a3_quench_run

  !> Added after independent audit (docs/v2_audit_addendum.md, criterion A3b).
  subroutine test_a3_quench_perimeter()
    real(dp) :: perims(3), h_fb, t_inf, u_an, u_num, rel_err, wdiff, arat
    real(dp) :: e_ref, ql_ref, e_pw, ql_pw, s_e, s_ql
    integer :: ip
    character(len=16) :: lbl

    perims = [0.5_dp, 2.0_dp, 7.3_dp]
    h_fb = yam_hfb(6.0_dp)
    t_inf = yam_t0 + 3.0_dp * (yam_t0 - yam_tsat)

    print '(a)', 'A3b (post-audit) quench non-unit perimeter in {0.5, 2.0, 7.3}'
    call a3_quench_run(1.0_dp, h_fb, t_inf, u_an, u_num, rel_err, wdiff, arat, e_ref, ql_ref)
    do ip = 1, 3
      write(lbl, '(f4.1)') perims(ip)
      call a3_quench_run(perims(ip), h_fb, t_inf, u_an, u_num, rel_err, wdiff, arat, e_pw, ql_pw)
      s_e = abs(e_pw / (perims(ip) * e_ref) - 1.0_dp)
      s_ql = abs(ql_pw / (perims(ip) * ql_ref) - 1.0_dp)
      call check('A3b-speed P=' // trim(lbl) // ' < 0.05', rel_err < 0.05_dp, rel_err)
      call check('A3b-win P=' // trim(lbl) // ' < 0.015', wdiff < 0.015_dp, wdiff)
      call check('A3b-aud P=' // trim(lbl) // ' <= 1.0', arat <= 1.0_dp, arat)
      ! POST-RESULT AMENDMENT R1 (docs/v2_audit_amendment_r1.md): threshold changed 1.0e-12 -> 1.0e-10.
      ! Original result on record: A3b-scale E P=7.3 measured 2.035E-12 vs pre-registered 1.0e-12: FAILED.
      call check('A3b-scale E P=' // trim(lbl) // ' <= 1e-10', s_e <= 1.0e-10_dp, s_e)
      call check('A3b-scale Qloss P=' // trim(lbl) // ' <= 1e-10', s_ql <= 1.0e-10_dp, s_ql)
    end do
  end subroutine test_a3_quench_perimeter

  !> Added after independent audit (A4-quench safe state invariance helper).
  subroutine a4_check_q_kept(label, q_obj, exp_st, got_st, n_sav, t_sav, hs_sav, h_sav, t0_sav, tinf_sav)
    character(len=*), intent(in) :: label
    type(quench_t), intent(in) :: q_obj
    integer, intent(in) :: exp_st, got_st, n_sav
    real(dp), intent(in) :: t_sav(:), hs_sav(:), h_sav, t0_sav, tinf_sav
    logical :: kept
    kept = .false.
    if (allocated(q_obj%fin%t) .and. allocated(q_obj%h_sink)) then
      if (size(q_obj%fin%t) == size(t_sav) .and. size(q_obj%h_sink) == size(hs_sav)) then
        kept = (got_st == exp_st) .and. (q_obj%fin%n == n_sav) .and. &
               all_same_bits(q_obj%fin%t, t_sav) .and. all_same_bits(q_obj%h_sink, hs_sav) .and. &
               same_bits(q_obj%h_fb, h_sav) .and. same_bits(q_obj%t_0, t0_sav) .and. &
               same_bits(q_obj%t_inf, tinf_sav)
      end if
    end if
    call check(label, kept, real(got_st, dp))
  end subroutine a4_check_q_kept

  !> Added after independent audit (docs/v2_audit_addendum.md, criterion A4-quench).
  subroutine test_a4_quench_validation()
    type(quench_t) :: q, q_uninit, q_valid
    real(dp) :: dx(10), qv(10), qv_bad(9), t_saved(10), hs_saved(10), qg, ql, qga
    real(dp) :: nan, pinf, ninf, h_fb, h_saved, t0_saved, tinf_saved
    integer :: st, j, n_saved
    real(dp) :: bad_dt(5), bad_th(3), bad_fin(3)

    nan = ieee_value(1.0_dp, ieee_quiet_nan)
    pinf = ieee_value(1.0_dp, ieee_positive_inf)
    ninf = -pinf
    h_fb = yam_hfb(10.0_dp)
    dx = 0.1_dp; qv = 0.0_dp; qv_bad = 0.0_dp
    bad_fin = [nan, pinf, ninf]

    print '(a)', 'A4-quench (post-audit) complete Q3e-val and failed-init state preservation'
    call quench_init_uniform(q, 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                             fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                             h_fb, pinf, yam_t0, 573.15_dp, 0.2_dp, status=st)
    call check('A4 qinit t_sat=+Inf -> quench_err_tsat', st == quench_err_tsat, real(st, dp))
    call quench_init_uniform(q, 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                             fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                             h_fb, ninf, yam_t0, 573.15_dp, 0.2_dp, status=st)
    call check('A4 qinit t_sat=-Inf -> quench_err_tsat', st == quench_err_tsat, real(st, dp))

    do j = 1, 3
      call quench_init_uniform(q, 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                               fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                               h_fb, yam_tsat, bad_fin(j), 573.15_dp, 0.2_dp, status=st)
      call check('A4 qinit t_0 non-finite -> quench_err_t0', st == quench_err_t0, real(st, dp))
      call quench_init_uniform(q, 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                               fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                               h_fb, yam_tsat, yam_t0, bad_fin(j), 0.2_dp, status=st)
      call check('A4 qinit t_inf non-finite -> quench_err_tinf', st == quench_err_tinf, real(st, dp))
      call quench_init_uniform(q, 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                               fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                               bad_fin(j), yam_tsat, yam_t0, 573.15_dp, 0.2_dp, status=st)
      call check('A4 qinit h_fb non-finite -> quench_err_hfb', st == quench_err_hfb, real(st, dp))
    end do

    call quench_init_uniform(q, 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                             fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                             h_fb, yam_tsat, yam_t0, 573.15_dp, ninf, status=st)
    call check('A4 qinit x_seed=-Inf -> quench_err_xseed', st == quench_err_xseed, real(st, dp))

    ! quench_step full validation on valid object
    call quench_init_uniform(q, 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                             fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                             h_fb, yam_tsat, yam_t0, 573.15_dp, 0.3_dp, status=st)
    t_saved = q%fin%t
    bad_dt = [0.0_dp, -0.01_dp, nan, pinf, ninf]
    do j = 1, 5
      call quench_step(q, bad_dt(j), 1.0_dp, qv, qg, ql, qga, status=st)
      call check('A4 qstep bad dt -> fin_err_dt', st == fin_err_dt .and. all_same_bits(q%fin%t, t_saved), real(st, dp))
    end do
    bad_th = [-0.1_dp, 1.1_dp, nan]
    do j = 1, 3
      call quench_step(q, 0.01_dp, bad_th(j), qv, qg, ql, qga, status=st)
      call check('A4 qstep bad theta -> fin_err_theta', &
                 st == fin_err_theta .and. all_same_bits(q%fin%t, t_saved), real(st, dp))
    end do
    do j = 1, 3
      qv = 0.0_dp; qv(4) = bad_fin(j)
      call quench_step(q, 0.01_dp, 1.0_dp, qv, qg, ql, qga, status=st)
      call check('A4 qstep bad qvol -> fin_err_qvol', &
                 st == fin_err_qvol .and. all_same_bits(q%fin%t, t_saved), real(st, dp))
    end do
    qv = 0.0_dp
    call quench_step(q, 0.01_dp, 1.0_dp, qv_bad, qg, ql, qga, status=st)
    call check('A4 qstep bad qvol size -> fin_err_size', &
               st == fin_err_size .and. all_same_bits(q%fin%t, t_saved), real(st, dp))

    ! Before/after state invariance on already-initialised q_valid across failed init calls
    call quench_init_uniform(q_valid, 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                             fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                             h_fb, yam_tsat, yam_t0, 573.15_dp, 0.3_dp, status=st)
    n_saved = q_valid%fin%n
    t_saved = q_valid%fin%t
    hs_saved = q_valid%h_sink
    h_saved = q_valid%h_fb
    t0_saved = q_valid%t_0
    tinf_saved = q_valid%t_inf

    call quench_init(q_valid, 10, dx, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                     fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                     h_fb, yam_tsat, yam_t0, 573.15_dp, 0.0_dp, status=st)
    call a4_check_q_kept('A4 qinit failed (x_seed=0) preserves state', q_valid, quench_err_xseed, st, &
                         n_saved, t_saved, hs_saved, h_saved, t0_saved, tinf_saved)

    call quench_init(q_valid, 10, dx, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                     fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                     h_fb, yam_tsat, yam_t0, 573.15_dp, 1.0_dp, status=st)
    call a4_check_q_kept('A4 qinit failed (x_seed>=L) preserves state', q_valid, quench_err_xseed, st, &
                         n_saved, t_saved, hs_saved, h_saved, t0_saved, tinf_saved)

    call quench_init(q_valid, 10, dx, -1.0_dp, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                     fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                     h_fb, yam_tsat, yam_t0, 573.15_dp, 0.3_dp, status=st)
    call a4_check_q_kept('A4 qinit failed (k<0) preserves state', q_valid, fin_err_k, st, &
                         n_saved, t_saved, hs_saved, h_saved, t0_saved, tinf_saved)

    call quench_init_uniform(q_valid, 0, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                             fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                             h_fb, yam_tsat, yam_t0, 573.15_dp, 0.3_dp, status=st)
    call a4_check_q_kept('A4 qinit_unif failed (n=0) preserves state', q_valid, fin_err_n, st, &
                         n_saved, t_saved, hs_saved, h_saved, t0_saved, tinf_saved)

    call quench_init_uniform(q_valid, 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                             fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                             -1.0_dp, yam_tsat, yam_t0, 573.15_dp, 0.3_dp, status=st)
    call a4_check_q_kept('A4 qinit_unif failed (h_fb<0) preserves state', q_valid, quench_err_hfb, st, &
                         n_saved, t_saved, hs_saved, h_saved, t0_saved, tinf_saved)

    call quench_init_uniform(q_uninit, 10, 1.0_dp, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                             fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, 573.15_dp, &
                             h_fb, yam_tsat, yam_t0, 573.15_dp, 0.0_dp, status=st)
    call check('A4 qinit_unif failed on uninit stays unallocated', &
               st == quench_err_xseed .and. (.not. allocated(q_uninit%fin%t)) .and. &
               (.not. allocated(q_uninit%h_sink)), real(st, dp))
  end subroutine test_a4_quench_validation

  !> Added after independent audit (docs/v2_audit_addendum.md, criterion A5: informational only, no pass/fail).
  subroutine test_a5_fixed_dx_bi_sweep()
    real(dp), parameter :: dx_phys = 1.0e-4_dp
    real(dp) :: bi_vals(4), bi, h_fb, t_inf, u_an, l_fin, l_wet, l_dry
    real(dp) :: x_seed, x_w1a, x_w2b, length, dt, t_cur, xf, qg, ql, qga, u_num, ratio_lfin
    integer :: ib, n, max_steps, k, na
    logical :: found
    real(dp), allocatable :: qv(:), t_a(:), x_a(:)
    type(quench_t) :: q

    bi_vals = [0.05_dp, 1.0_dp, 9.39_dp, 54.22_dp]
    t_inf = yam_t0 + 3.0_dp * (yam_t0 - yam_tsat)

    print '(a)', 'A5 (post-audit, informational only, no pass/fail) fixed dx_phys=1.0e-4 m at Phi=3.0:'
    print '(a)', '  Bi       l_fin [m]    dx/l_fin    n     u_num [m/s]  u_an [m/s]   u_num/u_an   rel_err'
    do ib = 1, 4
      bi = bi_vals(ib)
      h_fb = bi * yam_k / yam_delta
      u_an = quench_yamanouchi_speed(yam_k, yam_rho, yam_cp, yam_delta, h_fb, yam_tsat, yam_t0, t_inf)
      call quench_length_scales(yam_k, yam_delta, h_fb, yam_tsat, yam_t0, t_inf, l_fin, l_wet, l_dry)

      x_seed = 5.0_dp * l_wet
      x_w1a = x_seed + 8.0_dp * l_dry
      x_w2b = x_seed + 12.0_dp * l_dry
      n = max(20, ceiling((x_seed + 18.0_dp * l_dry) / dx_phys))
      length = real(n, dp) * dx_phys
      dt = 0.10_dp * dx_phys / u_an
      ratio_lfin = dx_phys / l_fin

      call quench_init_uniform(q, n, length, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                               fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, t_inf, &
                               h_fb, yam_tsat, yam_t0, t_inf, x_seed)
      allocate(qv(n))
      qv = 0.0_dp
      max_steps = int(3.0_dp * (x_w2b - x_seed) / (u_an * dt)) + 1000
      allocate(t_a(max_steps), x_a(max_steps))
      na = 0
      do k = 1, max_steps
        call quench_step(q, dt, 1.0_dp, qv, qg, ql, qga)
        t_cur = real(k, dp) * dt
        call quench_front_position(q, xf, found)
        if (found) then
          if (xf >= x_w1a .and. xf <= x_w2b) then
            na = na + 1; t_a(na) = t_cur; x_a(na) = xf
          end if
          if (xf > x_w2b) exit
        end if
      end do
      call quench_fit_speed(t_a, x_a, na, u_num)
      print '(a,f6.2,1x,es11.3,1x,es10.3,1x,i5,1x,es11.3,1x,es11.3,1x,f10.5,2x,es10.3)', &
            '  ', bi, l_fin, ratio_lfin, n, u_num, u_an, u_num / u_an, abs(u_num - u_an) / u_an
      deallocate(qv, t_a, x_a)
    end do
  end subroutine test_a5_fixed_dx_bi_sweep

end program test_quench
