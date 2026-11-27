!> 1D quench front model (Yamanouchi 1968, J. Nucl. Sci. Technol. 5(11), 547-558),
!> layered directly on top of the V2 Track 1 solver (src/fin1d.f90).
!>
!> Switching law (lagged previous-step temperature, backward Euler theta = 1):
!>   h_sink(i) = h_fb   if T(i) <= T_0
!>   h_sink(i) = 0      if T(i) >  T_0
module quench
  use, intrinsic :: iso_fortran_env, only: error_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use kinds, only: dp
  use fin1d, only: fin_t, fin_ok, fin_err_n, fin_err_dx, fin_err_range, &
       fin_bc_insulated, fin_bc_dirichlet, fin_init, fin_step, fin_status_text
  implicit none
  private

  integer, parameter, public :: quench_ok = 0
  integer, parameter, public :: quench_err_uninit = 201
  integer, parameter, public :: quench_err_tsat = 202
  integer, parameter, public :: quench_err_t0 = 203
  integer, parameter, public :: quench_err_tinf = 204
  integer, parameter, public :: quench_err_hfb = 205
  integer, parameter, public :: quench_err_xseed = 206

  type, public :: quench_t
    type(fin_t) :: fin
    real(dp) :: h_fb = 0.0_dp
    real(dp) :: t_sat = 0.0_dp
    real(dp) :: t_0 = 0.0_dp
    real(dp) :: t_inf = 0.0_dp
    real(dp), allocatable :: h_sink(:)
  end type quench_t

  public :: quench_init, quench_init_uniform, quench_step
  public :: quench_front_position, quench_fit_speed
  public :: quench_yamanouchi_speed, quench_yamanouchi_speed_asymp, quench_length_scales
  public :: quench_status_text

contains

  !> Initialise a quench problem on an arbitrary grid dx(1:n) with step initial condition
  !> T = t_sat for x_cell <= x_seed and T = t_inf for x_cell > x_seed.
  subroutine quench_init(q, n, dx, k, rho, cp, delta, perimeter, bc_left, t_left, &
                         bc_right, t_right, h_fb, t_sat, t_0, t_inf, x_seed, status)
    type(quench_t), intent(inout) :: q
    integer,  intent(in) :: n, bc_left, bc_right
    real(dp), intent(in) :: dx(:), k, rho, cp, delta, perimeter
    real(dp), intent(in) :: t_left, t_right, h_fb, t_sat, t_0, t_inf, x_seed
    integer,  intent(out), optional :: status

    type(fin_t) :: tmp_fin
    integer :: st, i

    if (present(status)) status = quench_ok
    if (.not. is_nonnegative(h_fb)) then
      call reject('quench_init', quench_err_hfb, status); return
    end if
    if (.not. ieee_is_finite(t_sat)) then
      call reject('quench_init', quench_err_tsat, status); return
    end if
    if (.not. ieee_is_finite(t_0)) then
      call reject('quench_init', quench_err_t0, status); return
    end if
    if (.not. (t_0 > t_sat)) then
      call reject('quench_init', quench_err_t0, status); return
    end if
    if (.not. ieee_is_finite(t_inf)) then
      call reject('quench_init', quench_err_tinf, status); return
    end if
    if (.not. (t_inf > t_0)) then
      call reject('quench_init', quench_err_tinf, status); return
    end if
    if (.not. is_positive(x_seed)) then
      call reject('quench_init', quench_err_xseed, status); return
    end if

    call fin_init(tmp_fin, n, dx, k, rho, cp, delta, perimeter, bc_left, t_left, &
                  bc_right, t_right, t_inf, status=st)
    if (st /= fin_ok) then
      call reject('quench_init', st, status); return
    end if
    if (.not. (x_seed > 0.0_dp .and. x_seed < tmp_fin%length)) then
      call reject('quench_init', quench_err_xseed, status); return
    end if

    q%fin = tmp_fin
    q%h_fb = h_fb
    q%t_sat = t_sat
    q%t_0 = t_0
    q%t_inf = t_inf
    if (allocated(q%h_sink)) deallocate(q%h_sink)
    allocate(q%h_sink(n))
    do i = 1, n
      q%fin%t(i) = merge(t_sat, t_inf, q%fin%x_cell(i) <= x_seed)
    end do
    call update_hsink(q)
  end subroutine quench_init

  !> Uniform-grid wrapper for quench_init.
  subroutine quench_init_uniform(q, n, length, k, rho, cp, delta, perimeter, bc_left, t_left, &
                                 bc_right, t_right, h_fb, t_sat, t_0, t_inf, x_seed, status)
    type(quench_t), intent(inout) :: q
    integer,  intent(in) :: n, bc_left, bc_right
    real(dp), intent(in) :: length, k, rho, cp, delta, perimeter
    real(dp), intent(in) :: t_left, t_right, h_fb, t_sat, t_0, t_inf, x_seed
    integer,  intent(out), optional :: status

    real(dp), allocatable :: dx(:)
    real(dp) :: dx_val
    integer :: edr, emin, elim

    if (present(status)) status = quench_ok
    if (n < 1) then
      call reject('quench_init_uniform', fin_err_n, status); return
    end if
    if (.not. is_positive(length)) then
      call reject('quench_init_uniform', fin_err_dx, status); return
    end if
    elim = maxexponent(1.0_dp) - 3
    emin = minexponent(1.0_dp)
    edr = exponent(length) - exponent(real(n, dp))
    if (edr < emin + 1 .or. edr > elim) then
      call reject('quench_init_uniform', fin_err_range, status); return
    end if
    dx_val = length / real(n, dp)
    allocate(dx(n))
    dx = dx_val
    call quench_init(q, n, dx, k, rho, cp, delta, perimeter, bc_left, t_left, &
                     bc_right, t_right, h_fb, t_sat, t_0, t_inf, x_seed, status)
  end subroutine quench_init_uniform

  !> Advance one step dt with theta method using lagged wet/dry switching from T^k.
  !> qvol(1:n) is passed directly to fin_step (0 for Yamanouchi Eq. 6).
  subroutine quench_step(q, dt, theta, qvol, q_gen_step, q_loss_step, q_gen_abs_step, status)
    type(quench_t), intent(inout) :: q
    real(dp), intent(in)  :: dt, theta, qvol(:)
    real(dp), intent(out) :: q_gen_step, q_loss_step, q_gen_abs_step
    integer,  intent(out), optional :: status
    integer :: st

    q_gen_step = 0.0_dp
    q_loss_step = 0.0_dp
    q_gen_abs_step = 0.0_dp
    if (present(status)) status = quench_ok
    if (.not. allocated(q%fin%t) .or. .not. allocated(q%h_sink) .or. .not. allocated(q%fin%cap)) then
      call reject('quench_step', quench_err_uninit, status); return
    end if
    if (size(q%h_sink) /= q%fin%n) then
      call reject('quench_step', quench_err_uninit, status); return
    end if
    call update_hsink(q)
    call fin_step(q%fin, dt, theta, q%h_sink, q%t_sat, qvol, q_gen_step, q_loss_step, &
                  q_gen_abs_step, status=st)
    if (st /= fin_ok) then
      call reject('quench_step', st, status); return
    end if
  end subroutine quench_step

  subroutine update_hsink(q)
    type(quench_t), intent(inout) :: q
    integer :: i
    if (q%h_fb <= 0.0_dp) then
      q%h_sink = 0.0_dp
    else
      do i = 1, q%fin%n
        q%h_sink(i) = merge(q%h_fb, 0.0_dp, q%fin%t(i) <= q%t_0)
      end do
    end if
  end subroutine update_hsink

  !> Locate quench front x_f where T = t_0 by linear interpolation between adjacent cells.
  pure subroutine quench_front_position(q, xf, found)
    type(quench_t), intent(in) :: q
    real(dp), intent(out) :: xf
    logical,  intent(out) :: found
    integer :: i
    real(dp) :: t1, t2, frac

    xf = 0.0_dp
    found = .false.
    if (.not. allocated(q%fin%t) .or. .not. allocated(q%fin%x_cell) .or. .not. allocated(q%h_sink)) return
    do i = 1, q%fin%n - 1
      t1 = q%fin%t(i)
      t2 = q%fin%t(i + 1)
      if (t1 <= q%t_0 .and. t2 > q%t_0) then
        frac = (q%t_0 - t1) / (t2 - t1)
        xf = q%fin%x_cell(i) + frac * (q%fin%x_cell(i + 1) - q%fin%x_cell(i))
        found = .true.
        return
      end if
    end do
  end subroutine quench_front_position

  !> Ordinary least-squares front velocity dx_f/dt over npts samples.
  pure subroutine quench_fit_speed(t_arr, x_arr, npts, u_fit)
    real(dp), intent(in) :: t_arr(:), x_arr(:)
    integer,  intent(in) :: npts
    real(dp), intent(out) :: u_fit
    real(dp) :: tm, xm, sxx, sxy, dt_v
    integer :: i

    u_fit = 0.0_dp
    if (npts < 2) return
    tm = sum(t_arr(1:npts)) / real(npts, dp)
    xm = sum(x_arr(1:npts)) / real(npts, dp)
    sxx = 0.0_dp
    sxy = 0.0_dp
    do i = 1, npts
      dt_v = t_arr(i) - tm
      sxx = sxx + dt_v * dt_v
      sxy = sxy + dt_v * (x_arr(i) - xm)
    end do
    if (sxx > 0.0_dp) u_fit = sxy / sxx
  end subroutine quench_fit_speed

  !> Exact Yamanouchi (1968) Eq. (8) quench front speed [m/s].
  pure function quench_yamanouchi_speed(k, rho, cp, delta, h_fb, t_sat, t_0, t_inf) result(u)
    real(dp), intent(in) :: k, rho, cp, delta, h_fb, t_sat, t_0, t_inf
    real(dp) :: u, phi, u_inv
    phi = (t_inf - t_0) / (t_0 - t_sat)
    u_inv = (rho * cp) * sqrt(delta / (h_fb * k)) * sqrt(phi * (phi + 1.0_dp))
    u = 1.0_dp / u_inv
  end function quench_yamanouchi_speed

  !> High-T_inf asymptotic Yamanouchi (1968) Eq. (9) quench front speed [m/s].
  pure function quench_yamanouchi_speed_asymp(k, rho, cp, delta, h_fb, t_sat, t_0, t_inf) result(u)
    real(dp), intent(in) :: k, rho, cp, delta, h_fb, t_sat, t_0, t_inf
    real(dp) :: u, phi, u_inv
    phi = (t_inf - t_0) / (t_0 - t_sat)
    u_inv = (rho * cp) * sqrt(delta / (h_fb * k)) * phi
    u = 1.0_dp / u_inv
  end function quench_yamanouchi_speed_asymp

  !> Derived 1D characteristic axial length scales l_fin, l_wet, l_dry [m].
  pure subroutine quench_length_scales(k, delta, h_fb, t_sat, t_0, t_inf, l_fin, l_wet, l_dry)
    real(dp), intent(in)  :: k, delta, h_fb, t_sat, t_0, t_inf
    real(dp), intent(out) :: l_fin, l_wet, l_dry
    real(dp) :: phi
    phi = (t_inf - t_0) / (t_0 - t_sat)
    l_fin = sqrt(k * delta / h_fb)
    l_wet = l_fin * sqrt(1.0_dp + 1.0_dp / phi)
    l_dry = l_fin * sqrt(phi * (phi + 1.0_dp))
  end subroutine quench_length_scales

  pure function is_positive(x) result(ok)
    real(dp), intent(in) :: x
    logical :: ok
    ok = .false.
    if (ieee_is_finite(x)) ok = x > 0.0_dp
  end function is_positive

  pure function is_nonnegative(x) result(ok)
    real(dp), intent(in) :: x
    logical :: ok
    ok = .false.
    if (ieee_is_finite(x)) ok = x >= 0.0_dp
  end function is_nonnegative

  function quench_status_text(code) result(text)
    integer, intent(in) :: code
    character(len=:), allocatable :: text
    select case (code)
    case (quench_ok);         text = 'ok'
    case (quench_err_uninit); text = 'quench state is not initialised'
    case (quench_err_tsat);   text = 't_sat must be finite'
    case (quench_err_t0);     text = 't_0 must be finite and > t_sat'
    case (quench_err_tinf);   text = 't_inf must be finite and > t_0'
    case (quench_err_hfb);    text = 'h_fb must be finite and >= 0'
    case (quench_err_xseed);  text = 'x_seed must be finite and strictly inside (0, length)'
    case default;             text = fin_status_text(code)
    end select
  end function quench_status_text

  subroutine reject(where, code, status)
    character(len=*), intent(in) :: where
    integer, intent(in) :: code
    integer, intent(out), optional :: status
    if (present(status)) then
      status = code
      return
    end if
    write(error_unit, '(a)') trim(where) // ': ' // quench_status_text(code)
    error stop 1
  end subroutine reject

end module quench
