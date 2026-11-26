!> V2 Track 2 demonstration driver: 1D thin-wall quench-front propagation (Yamanouchi 1968).
!>
!> Scope & honesty notes:
!>   - Uses SUS-27 heater-sheath properties from Yamanouchi (1968) p. 8 / p. 554:
!>     rho = 8100 kg/m^3, cp = 502.416 J/(kg.K), k = 23.26 W/(m.K), delta = 1e-3 m,
!>     T_sat = 373.15 K (100 C), T_0 = 423.15 K (150 C), h_fb = 1.6282e5 * sqrt(G_H).
!>   - Unit conversion 1 kcal_IT = 4186.8 J is labelled REFERENCE NEEDED (docs/v2_model.md).
!>   - Mesh/time parameters (dx/l_fin = 0.04, C_f = 0.10, seed 5*l_wet, length x_seed + 18*l_dry)
!>     are illustrative numerical demonstration choices, not physical 2D thin-wall claims.
!>   - Compares numerical simulation strictly against analytical Yamanouchi Eq. (8);
!>     experimental data curves (Figs. 9-11) are NOT digitised or claimed validated here.
program main_quench
  use kinds, only: dp
  use fin1d, only: fin_bc_dirichlet, fin_ok
  use fin1d_audit, only: fin_audit_t, fin_audit_start, fin_audit_step, fin_audit_result
  use quench, only: quench_t, quench_init_uniform, quench_step, quench_front_position, &
                    quench_fit_speed, quench_yamanouchi_speed, quench_length_scales
  implicit none

  ! Yamanouchi (1968) p. 8 SUS-27 SI baseline (1 kcal_IT = 4186.8 J, REFERENCE NEEDED)
  real(dp), parameter :: yam_rho   = 8100.0_dp
  real(dp), parameter :: yam_cp    = 502.416_dp
  real(dp), parameter :: yam_k     = 23.26_dp
  real(dp), parameter :: yam_delta = 1.0e-3_dp
  real(dp), parameter :: yam_tsat  = 373.15_dp
  real(dp), parameter :: yam_t0    = 423.15_dp
  real(dp), parameter :: k_to_c    = 273.15_dp

  integer :: iu_grid, ig, ip, case_id
  real(dp) :: phi_list(4), gh_list(3), h_fb, bi, t_inf
  real(dp) :: u_num, u_an, u_w1, u_w2, rel_err, win_diff, arat

  ! 3 illustrative demonstration runs (Fig. 9 parameter range: T_inf = 300/500 C, G_H = 6/24 kg/hr)
  call run_demo_case(1, 573.15_dp,  6.0_dp, 'results/v2_quench_case1_front.csv', .false., '')
  call run_demo_case(2, 773.15_dp,  6.0_dp, 'results/v2_quench_case2_front.csv', .true., &
                     'results/v2_quench_case2_profiles.csv')
  call run_demo_case(3, 773.15_dp, 24.0_dp, 'results/v2_quench_case3_front.csv', .false., '')

  ! 13-case dimensionless grid CSV (mirrors Track 2 Q3a/Q3b/Q3-lowBi grid for plot_v2.py)
  phi_list = [2.0_dp, 3.0_dp, 5.0_dp, 7.0_dp]
  gh_list  = [1.8_dp, 10.0_dp, 60.0_dp]
  open(newunit=iu_grid, file='results/v2_quench_velocity_grid.csv', status='replace', action='write')
  write(iu_grid, '(a)') 'case_id,Phi,G_H_kghr,Bi,h_fb_Wm2K,u_num_mps,u_eq8_mps,rel_err,win_diff,audit_ratio'

  case_id = 0
  do ig = 1, 3
    h_fb = yam_hfb(gh_list(ig))
    bi = h_fb * yam_delta / yam_k
    do ip = 1, 4
      case_id = case_id + 1
      t_inf = yam_t0 + phi_list(ip) * (yam_t0 - yam_tsat)
      call simulate_quench(h_fb, t_inf, 0.04_dp, 0.10_dp, .true., '', .false., '', &
                           u_an, u_num, u_w1, u_w2, rel_err, win_diff, arat)
      write(iu_grid, '(i0,9(",",es16.8))') case_id, phi_list(ip), gh_list(ig), bi, h_fb, &
                                           u_num, u_an, rel_err, win_diff, arat
    end do
  end do

  ! Case 13: thin-wall low-Bi=0.05 regime at Phi=3.0
  case_id = 13
  bi = 0.05_dp
  h_fb = bi * yam_k / yam_delta
  t_inf = yam_t0 + 3.0_dp * (yam_t0 - yam_tsat)
  call simulate_quench(h_fb, t_inf, 0.04_dp, 0.10_dp, .true., '', .false., '', &
                       u_an, u_num, u_w1, u_w2, rel_err, win_diff, arat)
  write(iu_grid, '(i0,9(",",es16.8))') case_id, 3.0_dp, 0.0_dp, bi, h_fb, &
                                       u_num, u_an, rel_err, win_diff, arat
  close(iu_grid)
  print '(a)', 'Wrote results/v2_quench_velocity_grid.csv (13 cases).'

contains

  pure function yam_hfb(g_h) result(h)
    real(dp), intent(in) :: g_h
    real(dp) :: h
    h = 1.6282e5_dp * sqrt(g_h)
  end function yam_hfb

  subroutine run_demo_case(cid, t_inf_k, g_h, front_csv, write_prof, prof_csv)
    integer, intent(in) :: cid
    real(dp), intent(in) :: t_inf_k, g_h
    character(len=*), intent(in) :: front_csv, prof_csv
    logical, intent(in) :: write_prof

    real(dp) :: h_fb, bi, phi, c_u_an, c_u_num, c_u_w1, c_u_w2, c_rel_err, c_win_diff, c_arat

    h_fb = yam_hfb(g_h)
    bi = h_fb * yam_delta / yam_k
    phi = (t_inf_k - yam_t0) / (yam_t0 - yam_tsat)
    call simulate_quench(h_fb, t_inf_k, 0.04_dp, 0.10_dp, .false., front_csv, write_prof, prof_csv, &
                         c_u_an, c_u_num, c_u_w1, c_u_w2, c_rel_err, c_win_diff, c_arat)
    print '(a,i0,a,f5.1,a,f4.1,a,f4.1,a,f6.2,a,es10.3,a,es10.3,a,es9.2,a,es9.2,a,es9.2)', &
          'Demo ', cid, ': T_inf=', t_inf_k - k_to_c, 'C G_H=', g_h, ' Phi=', phi, ' Bi=', bi, &
          ' | u_num=', c_u_num, ' u_Eq8=', c_u_an, ' err=', c_rel_err, &
          ' wdiff=', c_win_diff, ' |R|/bnd=', c_arat
  end subroutine run_demo_case

  subroutine simulate_quench(h_fb, t_inf_k, dx_ratio, cf, skip_front_csv, front_csv, &
                             write_prof, prof_csv, u_an, u_num, u_w1, u_w2, rel_err, win_diff, audit_ratio)
    real(dp), intent(in)  :: h_fb, t_inf_k, dx_ratio, cf
    logical,  intent(in)  :: skip_front_csv, write_prof
    character(len=*), intent(in) :: front_csv, prof_csv
    real(dp), intent(out) :: u_an, u_num, u_w1, u_w2, rel_err, win_diff, audit_ratio

    type(quench_t) :: q
    type(fin_audit_t) :: aud
    real(dp) :: l_fin, l_wet, l_dry, x_seed, x_w1a, x_w1b, x_w2a, x_w2b, length
    real(dp) :: dx, dt, t_cur, xf, qg, ql, qga, r_aud, s_aud, b_aud
    integer :: n, max_steps, est_steps, k, n1, n2, na, stride, st
    integer :: iu_f, iu_p, snap_id, i, next_snap
    logical :: found
    real(dp), allocatable :: qv(:), t_1(:), x_1(:), t_2(:), x_2(:), t_a(:), x_a(:)
    integer :: snap_targets(4)

    u_an = quench_yamanouchi_speed(yam_k, yam_rho, yam_cp, yam_delta, h_fb, yam_tsat, yam_t0, t_inf_k)
    call quench_length_scales(yam_k, yam_delta, h_fb, yam_tsat, yam_t0, t_inf_k, l_fin, l_wet, l_dry)

    x_seed = 5.0_dp * l_wet
    x_w1a  = x_seed + 8.0_dp * l_dry
    x_w1b  = x_seed + 10.0_dp * l_dry
    x_w2a  = x_w1b
    x_w2b  = x_seed + 12.0_dp * l_dry
    length = x_seed + 18.0_dp * l_dry

    dx = dx_ratio * l_fin
    n = max(10, ceiling(length / dx))
    dx = length / real(n, dp)
    dt = cf * dx / u_an

    call quench_init_uniform(q, n, length, yam_k, yam_rho, yam_cp, yam_delta, 1.0_dp, &
                             fin_bc_dirichlet, yam_tsat, fin_bc_dirichlet, t_inf_k, &
                             h_fb, yam_tsat, yam_t0, t_inf_k, x_seed, status=st)
    if (st /= fin_ok) error stop 'quench_init_uniform failed in main_quench'

    allocate(qv(n))
    qv = 0.0_dp
    est_steps = int((x_w2b - x_seed) / (u_an * dt))
    max_steps = int(2.5_dp * (x_w2b - x_seed) / (u_an * dt)) + 1000
    stride = max(1, est_steps / 250)
    allocate(t_1(max_steps), x_1(max_steps), t_2(max_steps), x_2(max_steps), t_a(max_steps), x_a(max_steps))

    call fin_audit_start(aud, q%fin, yam_tsat)

    iu_f = 0; iu_p = 0
    snap_id = 0; next_snap = 1; snap_targets = 0
    if (.not. skip_front_csv) then
      open(newunit=iu_f, file=trim(front_csv), status='replace', action='write')
      write(iu_f, '(a)') 'step,t_s,xf_m,xseed_m,u_eq8_mps,l_fin_m,l_dry_m'
      call quench_front_position(q, xf, found)
      if (found) write(iu_f, '(i0,6(",",es16.8))') 0, 0.0_dp, xf, x_seed, u_an, l_fin, l_dry
    end if

    if (write_prof) then
      open(newunit=iu_p, file=trim(prof_csv), status='replace', action='write')
      write(iu_p, '(a)') 'snap_id,t_s,xf_m,x_m,T_C'
      call quench_front_position(q, xf, found)
      if (.not. found) xf = x_seed
      do i = 1, n
        write(iu_p, '(i0,4(",",es16.8))') 1, 0.0_dp, xf, q%fin%x_cell(i), q%fin%t(i) - k_to_c
      end do
      snap_targets = [ max(1, est_steps / 4), max(2, est_steps / 2), &
                       max(3, (3 * est_steps) / 4), max(4, (95 * est_steps) / 100) ]
      snap_id = 1
      next_snap = 1
    end if

    n1 = 0; n2 = 0; na = 0
    do k = 1, max_steps
      call quench_step(q, dt, 1.0_dp, qv, qg, ql, qga, status=st)
      if (st /= fin_ok) error stop 'quench_step failed'
      call fin_audit_step(aud, q%fin, dt, 1.0_dp, q%h_sink, yam_tsat, qg, ql, qga)
      t_cur = real(k, dp) * dt
      call quench_front_position(q, xf, found)

      if (.not. skip_front_csv) then
        if (found .and. (mod(k, stride) == 0 .or. xf > x_w2b)) then
          write(iu_f, '(i0,6(",",es16.8))') k, t_cur, xf, x_seed, u_an, l_fin, l_dry
        end if
      end if

      if (write_prof .and. next_snap <= 4) then
        if (k == snap_targets(next_snap)) then
          snap_id = snap_id + 1
          if (.not. found) xf = x_seed
          do i = 1, n
            write(iu_p, '(i0,4(",",es16.8))') snap_id, t_cur, xf, q%fin%x_cell(i), q%fin%t(i) - k_to_c
          end do
          next_snap = next_snap + 1
        end if
      end if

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

    if (.not. skip_front_csv) close(iu_f)
    if (write_prof) close(iu_p)

    call quench_fit_speed(t_1, x_1, n1, u_w1)
    call quench_fit_speed(t_2, x_2, n2, u_w2)
    call quench_fit_speed(t_a, x_a, na, u_num)
    rel_err = abs(u_num - u_an) / u_an
    win_diff = abs(u_w1 - u_w2) / max(u_w2, tiny(1.0_dp))
    call fin_audit_result(aud, q%fin, r_aud, s_aud, b_aud, audit_ratio)
  end subroutine simulate_quench

end program main_quench
