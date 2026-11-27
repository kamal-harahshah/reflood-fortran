!> 1D axial finite-volume transient conduction solver with time- and space-varying
!> sink coefficient h_sink(1:n) >= 0, coolant temperature T_f(t), and source qvol(1:n).
!> Supports uniform and non-uniform grids, variable dt and theta, insulated or
!> fixed-temperature (Dirichlet) axial boundaries, and pure integer-exponent pre-checks.
module fin1d
  use, intrinsic :: iso_fortran_env, only: error_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use kinds, only: dp
  use energy_audit, only: ksum
  implicit none
  private

  integer, parameter, public :: fin_bc_insulated = 0
  integer, parameter, public :: fin_bc_dirichlet = 1

  integer, parameter, public :: fin_ok = 0
  integer, parameter, public :: fin_err_n = 1
  integer, parameter, public :: fin_err_dx = 2
  integer, parameter, public :: fin_err_k = 3
  integer, parameter, public :: fin_err_rho = 4
  integer, parameter, public :: fin_err_cp = 5
  integer, parameter, public :: fin_err_delta = 6
  integer, parameter, public :: fin_err_perim = 7
  integer, parameter, public :: fin_err_bc = 8
  integer, parameter, public :: fin_err_tb = 9
  integer, parameter, public :: fin_err_tinit = 10
  integer, parameter, public :: fin_err_range = 11
  integer, parameter, public :: fin_err_uninit = 12
  integer, parameter, public :: fin_err_dt = 13
  integer, parameter, public :: fin_err_theta = 14
  integer, parameter, public :: fin_err_hsink = 15
  integer, parameter, public :: fin_err_tf = 16
  integer, parameter, public :: fin_err_qvol = 17
  integer, parameter, public :: fin_err_size = 18

  integer, parameter :: no_exp = -1000000

  type, public :: fin_t
    integer  :: n = 0
    real(dp) :: k = 0.0_dp
    real(dp) :: rho = 0.0_dp
    real(dp) :: cp = 0.0_dp
    real(dp) :: delta = 0.0_dp
    real(dp) :: perimeter = 1.0_dp
    real(dp) :: length = 0.0_dp
    integer  :: bc_left = fin_bc_insulated
    integer  :: bc_right = fin_bc_insulated
    real(dp) :: t_left = 0.0_dp
    real(dp) :: t_right = 0.0_dp
    real(dp) :: g_bl = 0.0_dp
    real(dp) :: g_br = 0.0_dp
    real(dp), allocatable :: dx(:)
    real(dp), allocatable :: x_face(:)
    real(dp), allocatable :: x_cell(:)
    real(dp), allocatable :: area_lat(:)
    real(dp), allocatable :: vol(:)
    real(dp), allocatable :: cap(:)
    real(dp), allocatable :: g_w(:)
    real(dp), allocatable :: g_e(:)
    real(dp), allocatable :: t(:)
  end type fin_t

  public :: fin_init, fin_init_uniform, fin_step, fin_energy
  public :: fin_lambda_g, fin_max_stable_dt, fin_max_monotone_dt, fin_status_text

contains

  !> Initialise a 1D fin grid with arbitrary positive cell widths dx(1:n).
  subroutine fin_init(fin, n, dx, k, rho, cp, delta, perimeter, bc_left, t_left, &
                      bc_right, t_right, t_init, status)
    type(fin_t), intent(inout) :: fin
    integer,  intent(in) :: n, bc_left, bc_right
    real(dp), intent(in) :: dx(:), k, rho, cp, delta, perimeter
    real(dp), intent(in) :: t_left, t_right, t_init
    integer,  intent(out), optional :: status

    integer :: i
    real(dp) :: num, g_face, x_acc

    if (present(status)) status = fin_ok
    if (n < 1) then
      call reject('fin_init', fin_err_n, fmt_i(n), status); return
    end if
    if (size(dx) /= n) then
      call reject('fin_init', fin_err_size, fmt_i(size(dx)), status); return
    end if
    do i = 1, n
      if (.not. is_positive(dx(i))) then
        call reject('fin_init', fin_err_dx, fmt_r(dx(i)), status); return
      end if
    end do
    if (.not. is_positive(k)) then
      call reject('fin_init', fin_err_k, fmt_r(k), status); return
    end if
    if (.not. is_positive(rho)) then
      call reject('fin_init', fin_err_rho, fmt_r(rho), status); return
    end if
    if (.not. is_positive(cp)) then
      call reject('fin_init', fin_err_cp, fmt_r(cp), status); return
    end if
    if (.not. is_positive(delta)) then
      call reject('fin_init', fin_err_delta, fmt_r(delta), status); return
    end if
    if (.not. is_positive(perimeter)) then
      call reject('fin_init', fin_err_perim, fmt_r(perimeter), status); return
    end if
    if (bc_left /= fin_bc_insulated .and. bc_left /= fin_bc_dirichlet) then
      call reject('fin_init', fin_err_bc, fmt_i(bc_left), status); return
    end if
    if (bc_right /= fin_bc_insulated .and. bc_right /= fin_bc_dirichlet) then
      call reject('fin_init', fin_err_bc, fmt_i(bc_right), status); return
    end if
    if (bc_left == fin_bc_dirichlet .and. .not. ieee_is_finite(t_left)) then
      call reject('fin_init', fin_err_tb, fmt_r(t_left), status); return
    end if
    if (bc_right == fin_bc_dirichlet .and. .not. ieee_is_finite(t_right)) then
      call reject('fin_init', fin_err_tb, fmt_r(t_right), status); return
    end if
    if (.not. ieee_is_finite(t_init)) then
      call reject('fin_init', fin_err_tinit, fmt_r(t_init), status); return
    end if

    if (.not. fin_derived_in_range(n, dx, k, rho, cp, delta, perimeter, bc_left, bc_right)) then
      call reject('fin_init', fin_err_range, 'derived fin quantities out of range', status); return
    end if

    fin%n = n
    fin%k = k
    fin%rho = rho
    fin%cp = cp
    fin%delta = delta
    fin%perimeter = perimeter
    fin%bc_left = bc_left
    fin%bc_right = bc_right
    fin%t_left = merge(t_left, 0.0_dp, bc_left == fin_bc_dirichlet)
    fin%t_right = merge(t_right, 0.0_dp, bc_right == fin_bc_dirichlet)

    if (allocated(fin%dx)) deallocate(fin%dx, fin%x_face, fin%x_cell, fin%area_lat, &
                                      fin%vol, fin%cap, fin%g_w, fin%g_e, fin%t)
    allocate(fin%dx(n), fin%x_face(n), fin%x_cell(n), fin%area_lat(n), &
             fin%vol(n), fin%cap(n), fin%g_w(n), fin%g_e(n), fin%t(n))

    fin%dx = dx
    x_acc = 0.0_dp
    do i = 1, n
      fin%x_cell(i) = x_acc + 0.5_dp * dx(i)
      x_acc = x_acc + dx(i)
      fin%x_face(i) = x_acc
      fin%area_lat(i) = perimeter * dx(i)
      fin%vol(i) = delta * fin%area_lat(i)
      fin%cap(i) = (rho * cp) * fin%vol(i)
    end do
    fin%length = x_acc

    num = 2.0_dp * k * perimeter * delta
    fin%g_w = 0.0_dp
    fin%g_e = 0.0_dp
    do i = 1, n - 1
      g_face = num / (dx(i) + dx(i + 1))
      fin%g_e(i) = g_face
      fin%g_w(i + 1) = g_face
    end do

    fin%g_bl = 0.0_dp
    fin%g_br = 0.0_dp
    if (bc_left == fin_bc_dirichlet) fin%g_bl = num / dx(1)
    if (bc_right == fin_bc_dirichlet) fin%g_br = num / dx(n)
    fin%t = t_init
  end subroutine fin_init

  !> Convenience wrapper for a uniform grid of n cells on [0, length].
  subroutine fin_init_uniform(fin, n, length, k, rho, cp, delta, perimeter, bc_left, t_left, &
                              bc_right, t_right, t_init, status)
    type(fin_t), intent(inout) :: fin
    integer,  intent(in) :: n, bc_left, bc_right
    real(dp), intent(in) :: length, k, rho, cp, delta, perimeter
    real(dp), intent(in) :: t_left, t_right, t_init
    integer,  intent(out), optional :: status

    real(dp), allocatable :: dx(:)
    real(dp) :: dx_val
    integer :: edr, emin, elim

    if (present(status)) status = fin_ok
    if (n < 1) then
      call reject('fin_init_uniform', fin_err_n, fmt_i(n), status); return
    end if
    if (.not. is_positive(length)) then
      call reject('fin_init_uniform', fin_err_dx, fmt_r(length), status); return
    end if

    elim = maxexponent(1.0_dp) - 3
    emin = minexponent(1.0_dp)
    edr = exponent(length) - exponent(real(n, dp))
    if (edr < emin + 1 .or. edr > elim) then
      call reject('fin_init_uniform', fin_err_range, fmt_r(length), status); return
    end if
    dx_val = length / real(n, dp)
    allocate(dx(n))
    dx = dx_val
    call fin_init(fin, n, dx, k, rho, cp, delta, perimeter, bc_left, t_left, &
                  bc_right, t_right, t_init, status)
  end subroutine fin_init_uniform

  !> Advance one step dt with theta method and step-constant h_sink(1:n), t_f, qvol(1:n).
  !> On failure, fin%t is untouched and step energies are 0.
  subroutine fin_step(fin, dt, theta, h_sink, t_f, qvol, q_gen_step, q_loss_step, &
                      q_gen_abs_step, status)
    type(fin_t), intent(inout) :: fin
    real(dp), intent(in)  :: dt, theta, h_sink(:), t_f, qvol(:)
    real(dp), intent(out) :: q_gen_step, q_loss_step, q_gen_abs_step
    integer,  intent(out), optional :: status

    integer :: i, n, nloss, idx
    real(dp) :: s_loc, lexp, t_wtd
    real(dp), allocatable :: gs(:), qv(:), gdiag(:), lo(:), di(:), up(:), rhs(:), t_old(:)
    real(dp), allocatable :: loss_terms(:)

    q_gen_step = 0.0_dp
    q_loss_step = 0.0_dp
    q_gen_abs_step = 0.0_dp
    if (present(status)) status = fin_ok

    if (.not. allocated(fin%t)) then
      call reject('fin_step', fin_err_uninit, 'fin not initialised', status); return
    end if
    n = fin%n
    if (size(h_sink) /= n) then
      call reject('fin_step', fin_err_size, fmt_i(size(h_sink)), status); return
    end if
    if (size(qvol) /= n) then
      call reject('fin_step', fin_err_size, fmt_i(size(qvol)), status); return
    end if
    if (.not. is_positive(dt)) then
      call reject('fin_step', fin_err_dt, fmt_r(dt), status); return
    end if
    if (.not. is_unit_interval(theta)) then
      call reject('fin_step', fin_err_theta, fmt_r(theta), status); return
    end if
    do i = 1, n
      if (.not. is_nonnegative(h_sink(i))) then
        call reject('fin_step', fin_err_hsink, fmt_r(h_sink(i)), status); return
      end if
    end do
    if (.not. ieee_is_finite(t_f)) then
      call reject('fin_step', fin_err_tf, fmt_r(t_f), status); return
    end if
    do i = 1, n
      if (.not. ieee_is_finite(qvol(i))) then
        call reject('fin_step', fin_err_qvol, fmt_r(qvol(i)), status); return
      end if
    end do

    if (.not. fin_step_in_range(fin, dt, theta, h_sink, t_f, qvol)) then
      call reject('fin_step', fin_err_range, 'step arithmetic out of safe range', status); return
    end if

    allocate(gs(n), qv(n), gdiag(n), lo(n), di(n), up(n), rhs(n), t_old(n))
    t_old = fin%t

    do i = 1, n
      gs(i) = h_sink(i) * fin%area_lat(i)
      qv(i) = qvol(i) * fin%vol(i)
      gdiag(i) = (fin%g_e(i) + fin%g_w(i)) + gs(i)
      if (i == 1 .and. fin%bc_left == fin_bc_dirichlet) gdiag(i) = gdiag(i) + fin%g_bl
      if (i == n .and. fin%bc_right == fin_bc_dirichlet) gdiag(i) = gdiag(i) + fin%g_br

      s_loc = qv(i) + gs(i) * t_f
      if (i == 1 .and. fin%bc_left == fin_bc_dirichlet) s_loc = s_loc + fin%g_bl * fin%t_left
      if (i == n .and. fin%bc_right == fin_bc_dirichlet) s_loc = s_loc + fin%g_br * fin%t_right

      lexp = s_loc - gdiag(i) * t_old(i)
      if (i > 1) lexp = lexp + fin%g_w(i) * t_old(i - 1)
      if (i < n) lexp = lexp + fin%g_e(i) * t_old(i + 1)

      di(i) = fin%cap(i) / dt + theta * gdiag(i)
      lo(i) = -theta * fin%g_w(i)
      up(i) = -theta * fin%g_e(i)
      rhs(i) = (fin%cap(i) / dt) * t_old(i) + (1.0_dp - theta) * lexp + theta * s_loc
    end do

    call thomas(lo, di, up, rhs, fin%t)

    q_gen_step = dt * ksum(qv)
    q_gen_abs_step = dt * ksum(abs(qv))

    nloss = n
    if (fin%bc_left == fin_bc_dirichlet) nloss = nloss + 1
    if (fin%bc_right == fin_bc_dirichlet) nloss = nloss + 1
    allocate(loss_terms(nloss))
    do i = 1, n
      t_wtd = theta * fin%t(i) + (1.0_dp - theta) * t_old(i)
      loss_terms(i) = gs(i) * (t_wtd - t_f)
    end do
    idx = n
    if (fin%bc_left == fin_bc_dirichlet) then
      idx = idx + 1
      t_wtd = theta * fin%t(1) + (1.0_dp - theta) * t_old(1)
      loss_terms(idx) = fin%g_bl * (t_wtd - fin%t_left)
    end if
    if (fin%bc_right == fin_bc_dirichlet) then
      idx = idx + 1
      t_wtd = theta * fin%t(n) + (1.0_dp - theta) * t_old(n)
      loss_terms(idx) = fin%g_br * (t_wtd - fin%t_right)
    end if
    q_loss_step = dt * ksum(loss_terms)
  end subroutine fin_step

  subroutine thomas(lo, di, up, rhs, x)
    real(dp), intent(in)  :: lo(:), di(:), up(:), rhs(:)
    real(dp), intent(out) :: x(:)
    integer :: i, n
    real(dp) :: w
    real(dp), allocatable :: c(:), d(:)

    n = size(di)
    allocate(c(n), d(n))
    c(1) = up(1) / di(1)
    d(1) = rhs(1) / di(1)
    do i = 2, n
      w = di(i) - lo(i) * c(i - 1)
      c(i) = up(i) / w
      d(i) = (rhs(i) - lo(i) * d(i - 1)) / w
    end do
    x(n) = d(n)
    do i = n - 1, 1, -1
      x(i) = d(i) - c(i) * x(i + 1)
    end do
  end subroutine thomas

  !> Total stored energy sum_i cap(i) * T(i) via Kahan summation.
  function fin_energy(fin) result(e)
    type(fin_t), intent(in) :: fin
    real(dp) :: e
    e = ksum(fin%cap * fin%t)
  end function fin_energy

  !> Compute Gershgorin bound lambda_G^(k) = max_i 2 G_ii^(k) / cap_i.
  subroutine fin_lambda_g(fin, h_sink, lam, status)
    type(fin_t), intent(in)  :: fin
    real(dp), intent(in)  :: h_sink(:)
    real(dp), intent(out) :: lam
    integer,  intent(out), optional :: status
    real(dp) :: dmax

    lam = 0.0_dp
    if (present(status)) status = fin_ok
    if (.not. fin_dmax_compute(fin, h_sink, 'fin_lambda_g', dmax, status)) return
    if (dmax > 0.0_dp) then
      if (exponent(dmax) + 1 > maxexponent(1.0_dp) - 2) then
        call reject('fin_lambda_g', fin_err_range, 'lambda_G overflows', status); return
      end if
      lam = 2.0_dp * dmax
    end if
  end subroutine fin_lambda_g

  !> Largest stable dt at step k for given h_sink and theta.
  function fin_max_stable_dt(fin, h_sink, theta, status) result(dtmax)
    type(fin_t), intent(in) :: fin
    real(dp), intent(in) :: h_sink(:), theta
    integer,  intent(out), optional :: status
    real(dp) :: dtmax, dmax, fac
    integer :: edmax, efac, lim, emin

    dtmax = 0.0_dp
    if (present(status)) status = fin_ok
    if (.not. fin_dmax_compute(fin, h_sink, 'fin_max_stable_dt', dmax, status)) return
    if (.not. is_unit_interval(theta)) then
      call reject('fin_max_stable_dt', fin_err_theta, fmt_r(theta), status); return
    end if
    if (theta >= 0.5_dp .or. dmax <= 0.0_dp) then
      dtmax = huge(1.0_dp)
      return
    end if
    fac = 1.0_dp - 2.0_dp * theta
    lim = maxexponent(1.0_dp) - 3
    emin = minexponent(1.0_dp)
    edmax = exponent(dmax)
    efac = exponent(fac)
    if (edmax + 1 > lim) then
      call reject('fin_max_stable_dt', fin_err_range, 'lambda_G overflows', status); return
    end if
    if (edmax + 1 + efac < emin + 2 .or. 1 - (edmax + 1 + efac) > lim) then
      call reject('fin_max_stable_dt', fin_err_range, 'dt_max out of range', status); return
    end if
    dtmax = 2.0_dp / ((2.0_dp * dmax) * fac)
  end function fin_max_stable_dt

  !> Largest monotone (non-oscillatory) dt at step k for given h_sink and theta.
  function fin_max_monotone_dt(fin, h_sink, theta, status) result(dtmax)
    type(fin_t), intent(in) :: fin
    real(dp), intent(in) :: h_sink(:), theta
    integer,  intent(out), optional :: status
    real(dp) :: dtmax, dmax, fac
    integer :: edmax, efac, lim, emin

    dtmax = 0.0_dp
    if (present(status)) status = fin_ok
    if (.not. fin_dmax_compute(fin, h_sink, 'fin_max_monotone_dt', dmax, status)) return
    if (.not. is_unit_interval(theta)) then
      call reject('fin_max_monotone_dt', fin_err_theta, fmt_r(theta), status); return
    end if
    if (theta >= 1.0_dp .or. dmax <= 0.0_dp) then
      dtmax = huge(1.0_dp)
      return
    end if
    fac = 1.0_dp - theta
    lim = maxexponent(1.0_dp) - 3
    emin = minexponent(1.0_dp)
    edmax = exponent(dmax)
    efac = exponent(fac)
    if (edmax + efac < emin + 2 .or. -(edmax + efac) > lim) then
      call reject('fin_max_monotone_dt', fin_err_range, 'dt_mono out of range', status); return
    end if
    dtmax = 1.0_dp / (dmax * fac)
  end function fin_max_monotone_dt

  !-------------------------------------------------------------------
  ! Magnitude pre-checks and validation helpers (pure integer exponents)
  !-------------------------------------------------------------------

  function fin_dmax_compute(fin, h_sink, where, dmax, status) result(ok)
    type(fin_t), intent(in) :: fin
    real(dp), intent(in) :: h_sink(:)
    character(len=*), intent(in) :: where
    real(dp), intent(out) :: dmax
    integer, intent(out), optional :: status
    logical :: ok
    integer :: i, n, lim, eh, earea, eg, egdiag, ecap
    real(dp) :: gs_i, gdiag_i

    ok = .false.
    dmax = 0.0_dp
    if (present(status)) status = fin_ok
    if (.not. allocated(fin%t)) then
      call reject(where, fin_err_uninit, 'fin not initialised', status); return
    end if
    n = fin%n
    if (size(h_sink) /= n) then
      call reject(where, fin_err_size, fmt_i(size(h_sink)), status); return
    end if
    do i = 1, n
      if (.not. is_nonnegative(h_sink(i))) then
        call reject(where, fin_err_hsink, fmt_r(h_sink(i)), status); return
      end if
    end do

    lim = maxexponent(1.0_dp) - 3
    do i = 1, n
      eh = safe_exp(h_sink(i))
      earea = exponent(fin%area_lat(i))
      if (eh > no_exp .and. eh + earea > lim) then
        call reject(where, fin_err_range, 'gs overflows', status); return
      end if
      eg = max(safe_exp(fin%g_e(i)), safe_exp(fin%g_w(i)))
      if (eh > no_exp) eg = max(eg, eh + earea)
      if (i == 1 .and. fin%bc_left == fin_bc_dirichlet) eg = max(eg, exponent(fin%g_bl))
      if (i == n .and. fin%bc_right == fin_bc_dirichlet) eg = max(eg, exponent(fin%g_br))
      if (eg > no_exp) then
        egdiag = eg + 2
        if (egdiag > lim) then
          call reject(where, fin_err_range, 'gdiag overflows', status); return
        end if
        ecap = exponent(fin%cap(i))
        if (egdiag - ecap + 1 > lim) then
          call reject(where, fin_err_range, 'G_ii/cap_i overflows', status); return
        end if
      end if
    end do

    do i = 1, n
      gs_i = h_sink(i) * fin%area_lat(i)
      gdiag_i = (fin%g_e(i) + fin%g_w(i)) + gs_i
      if (i == 1 .and. fin%bc_left == fin_bc_dirichlet) gdiag_i = gdiag_i + fin%g_bl
      if (i == n .and. fin%bc_right == fin_bc_dirichlet) gdiag_i = gdiag_i + fin%g_br
      dmax = max(dmax, gdiag_i / fin%cap(i))
    end do
    ok = .true.
  end function fin_dmax_compute

  pure function fin_derived_in_range(n, dx, k, rho, cp, delta, perimeter, bc_left, bc_right) result(ok)
    integer, intent(in) :: n, bc_left, bc_right
    real(dp), intent(in) :: dx(:), k, rho, cp, delta, perimeter
    logical :: ok
    integer, parameter :: lim = maxexponent(1.0_dp) - 3
    integer, parameter :: emin = minexponent(1.0_dp)
    integer :: i, edxmin, edxmax, ek, erho, ecp, ed, ep, en, edx1, edxn

    edxmin = exponent(dx(1))
    edxmax = edxmin
    do i = 2, n
      edxmin = min(edxmin, exponent(dx(i)))
      edxmax = max(edxmax, exponent(dx(i)))
    end do
    ek = exponent(k)
    erho = exponent(rho)
    ecp = exponent(cp)
    ed = exponent(delta)
    ep = exponent(perimeter)
    en = exponent(real(n, dp))

    ok = (edxmax + en <= lim)
    ok = ok .and. (ep + edxmax <= lim) .and. (ep + edxmin - 2 >= emin)
    ok = ok .and. (ed + ep + edxmax <= lim) .and. (ed + ep + edxmin - 3 >= emin)
    ok = ok .and. (erho + ecp <= lim) .and. (erho + ecp - 2 >= emin)
    ok = ok .and. (erho + ecp + ed + ep + edxmax <= lim)
    ok = ok .and. (erho + ecp + ed + ep + edxmin - 5 >= emin)

    ! num = 2 * k * perimeter * delta
    ok = ok .and. (1 + ek <= lim) .and. (1 + ek + ep <= lim) .and. (1 + ek + ep + ed <= lim)
    ok = ok .and. (ek + ep - 1 >= emin) .and. (ek + ep + ed - 2 >= emin)

    if (n >= 2) then
      ok = ok .and. (edxmax + 1 <= lim)
      ok = ok .and. (1 + ek + ep + ed - edxmin + 1 <= lim)
      ok = ok .and. (ek + ep + ed - edxmax - 3 >= emin)
    end if
    if (bc_left == fin_bc_dirichlet) then
      edx1 = exponent(dx(1))
      ok = ok .and. (1 + ek + ep + ed - edx1 + 1 <= lim)
      ok = ok .and. (ek + ep + ed - edx1 - 2 >= emin)
    end if
    if (bc_right == fin_bc_dirichlet) then
      edxn = exponent(dx(n))
      ok = ok .and. (1 + ek + ep + ed - edxn + 1 <= lim)
      ok = ok .and. (ek + ep + ed - edxn - 2 >= emin)
    end if
  end function fin_derived_in_range

  pure function fin_step_in_range(fin, dt, theta, h_sink, t_f, qvol) result(ok)
    type(fin_t), intent(in) :: fin
    real(dp), intent(in) :: dt, theta, h_sink(:), t_f, qvol(:)
    logical :: ok
    integer, parameter :: lim = maxexponent(1.0_dp) - 3
    integer, parameter :: emin = minexponent(1.0_dp)
    integer :: i, n, edt, etheta, e1mth, en
    integer :: earea, evol, ecap, eh, eqv, eg, egs, eqvol, egb_cell
    integer :: etold, etf, etl, etr, eg_max, egs_max, eqv_max, et_max
    integer :: es_loc, elexp, edi, erhs, ew_cell, ew_min, erhs_max, ex_max
    integer :: e_loss_coef, e_loss_span

    ok = .true.
    n = fin%n
    edt = exponent(dt)
    etheta = safe_exp(theta)
    e1mth = safe_exp(1.0_dp - theta)
    en = exponent(real(n, dp))
    etf = safe_exp(t_f)
    etl = merge(safe_exp(fin%t_left), no_exp, fin%bc_left == fin_bc_dirichlet)
    etr = merge(safe_exp(fin%t_right), no_exp, fin%bc_right == fin_bc_dirichlet)

    eg_max = no_exp
    egs_max = no_exp
    eqv_max = no_exp
    et_max = no_exp
    erhs_max = no_exp
    ew_min = 1000000

    do i = 1, n
      earea = exponent(fin%area_lat(i))
      evol = exponent(fin%vol(i))
      ecap = exponent(fin%cap(i))
      eh = safe_exp(h_sink(i))
      eqv = safe_exp(qvol(i))
      etold = safe_exp(fin%t(i))
      if (etold > et_max) et_max = etold

      ! gs(i) = h_sink(i) * area_lat(i)
      if (eh > no_exp) then
        if (eh + earea > lim) then; ok = .false.; return; end if
        egs = eh + earea
      else
        egs = no_exp
      end if
      if (egs > egs_max) egs_max = egs

      ! qv(i) = qvol(i) * vol(i)
      if (eqv > no_exp) then
        if (eqv + evol > lim) then; ok = .false.; return; end if
        eqvol = eqv + evol
      else
        eqvol = no_exp
      end if
      if (eqvol > eqv_max) eqv_max = eqvol

      ! gdiag(i)
      eg = max(safe_exp(fin%g_e(i)), safe_exp(fin%g_w(i)), egs)
      egb_cell = no_exp
      if (i == 1 .and. fin%bc_left == fin_bc_dirichlet) egb_cell = max(egb_cell, exponent(fin%g_bl))
      if (i == n .and. fin%bc_right == fin_bc_dirichlet) egb_cell = max(egb_cell, exponent(fin%g_br))
      eg = max(eg, egb_cell)
      if (eg > no_exp) then
        eg = eg + 2
        if (eg > lim) then; ok = .false.; return; end if
      end if
      if (eg > eg_max) eg_max = eg

      ! s_loc = qv + gs*t_f + g_bl*t_l + g_br*t_r
      es_loc = eqvol
      if (egs > no_exp .and. etf > no_exp) then
        if (egs + etf > lim) then; ok = .false.; return; end if
        es_loc = max(es_loc, egs + etf)
      end if
      if (i == 1 .and. fin%bc_left == fin_bc_dirichlet .and. etl > no_exp) then
        if (exponent(fin%g_bl) + etl > lim) then; ok = .false.; return; end if
        es_loc = max(es_loc, exponent(fin%g_bl) + etl)
      end if
      if (i == n .and. fin%bc_right == fin_bc_dirichlet .and. etr > no_exp) then
        if (exponent(fin%g_br) + etr > lim) then; ok = .false.; return; end if
        es_loc = max(es_loc, exponent(fin%g_br) + etr)
      end if
      if (es_loc > no_exp) then
        es_loc = es_loc + 3
        if (es_loc > lim) then; ok = .false.; return; end if
      end if

      ! lexp bounds using neighbours
      elexp = es_loc
      if (eg > no_exp .and. etold > no_exp) then
        if (eg + etold > lim) then; ok = .false.; return; end if
        elexp = max(elexp, eg + etold)
      end if
      if (i > 1) then
        if (safe_exp(fin%g_w(i)) > no_exp .and. safe_exp(fin%t(i - 1)) > no_exp) then
          if (exponent(fin%g_w(i)) + exponent(fin%t(i - 1)) > lim) then; ok = .false.; return; end if
          elexp = max(elexp, exponent(fin%g_w(i)) + exponent(fin%t(i - 1)))
        end if
      end if
      if (i < n) then
        if (safe_exp(fin%g_e(i)) > no_exp .and. safe_exp(fin%t(i + 1)) > no_exp) then
          if (exponent(fin%g_e(i)) + exponent(fin%t(i + 1)) > lim) then; ok = .false.; return; end if
          elexp = max(elexp, exponent(fin%g_e(i)) + exponent(fin%t(i + 1)))
        end if
      end if
      if (elexp > no_exp) then
        elexp = elexp + 3
        if (elexp > lim) then; ok = .false.; return; end if
      end if

      ! cap/dt and di
      if (ecap - edt > lim) then; ok = .false.; return; end if
      if (etold > no_exp .and. (ecap - edt + etold > lim)) then; ok = .false.; return; end if

      edi = ecap - edt
      if (etheta > no_exp .and. eg > no_exp) then
        if (etheta + eg > lim) then; ok = .false.; return; end if
        edi = max(edi, etheta + eg)
      end if
      if (edi + 1 > lim) then; ok = .false.; return; end if

      ! rhs
      erhs = no_exp
      if (etold > no_exp) erhs = max(erhs, ecap - edt + etold)
      if (e1mth > no_exp .and. elexp > no_exp) then
        if (e1mth + elexp > lim) then; ok = .false.; return; end if
        erhs = max(erhs, e1mth + elexp)
      end if
      if (etheta > no_exp .and. es_loc > no_exp) then
        if (etheta + es_loc > lim) then; ok = .false.; return; end if
        erhs = max(erhs, etheta + es_loc)
      end if
      if (erhs > no_exp) then
        erhs = erhs + 2
        if (erhs > lim) then; ok = .false.; return; end if
      end if
      if (erhs > erhs_max) erhs_max = erhs

      ! lower bound on Thomas pivot w_i >= max(cap_i/dt, theta * (gs_i + gb_i + g_e(i)))
      ! (conservative: requires positive normal pivot so division by w_i never traps on zero)
      ew_cell = ecap - edt - 1
      if (etheta > no_exp) then
        if (egs > no_exp) ew_cell = max(ew_cell, etheta + egs - 2)
        if (egb_cell > no_exp) ew_cell = max(ew_cell, etheta + egb_cell - 2)
        if (i < n .and. safe_exp(fin%g_e(i)) > no_exp) then
          ew_cell = max(ew_cell, etheta + exponent(fin%g_e(i)) - 2)
        end if
      end if
      if (ew_cell < emin + 2) then; ok = .false.; return; end if
      if (ew_cell < ew_min) ew_min = ew_cell
    end do

    ! Bound Thomas solution x and forward-sweep d against overflow
    ex_max = et_max
    if (erhs_max > no_exp) then
      if (erhs_max - ew_min + 2 * en + 4 > lim) then; ok = .false.; return; end if
      ex_max = max(ex_max, erhs_max - ew_min + 2 * en + 4)
    end if

    ! Bound q_gen_step / q_gen_abs_step
    if (eqv_max > no_exp) then
      if (edt + eqv_max + en + 3 > lim) then; ok = .false.; return; end if
    end if

    ! Bound q_loss_step = dt * ksum(loss_terms)
    e_loss_coef = egs_max
    if (fin%bc_left == fin_bc_dirichlet) e_loss_coef = max(e_loss_coef, exponent(fin%g_bl))
    if (fin%bc_right == fin_bc_dirichlet) e_loss_coef = max(e_loss_coef, exponent(fin%g_br))
    e_loss_span = max(ex_max, et_max, etf, etl, etr)
    if (e_loss_coef > no_exp .and. e_loss_span > no_exp) then
      e_loss_span = e_loss_span + 2
      if (e_loss_coef + e_loss_span > lim) then; ok = .false.; return; end if
      if (edt + e_loss_coef + e_loss_span + en + 4 > lim) then; ok = .false.; return; end if
    end if
  end function fin_step_in_range

  pure function safe_exp(x) result(e)
    real(dp), intent(in) :: x
    integer :: e
    if (abs(x) <= 0.0_dp) then
      e = no_exp
    else
      e = exponent(x)
    end if
  end function safe_exp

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

  pure function is_unit_interval(x) result(ok)
    real(dp), intent(in) :: x
    logical :: ok
    ok = .false.
    if (ieee_is_finite(x)) ok = x >= 0.0_dp .and. x <= 1.0_dp
  end function is_unit_interval

  pure function fmt_r(x) result(str)
    real(dp), intent(in) :: x
    character(len=24) :: str
    write(str, '(es24.16e3)') x
  end function fmt_r

  pure function fmt_i(i) result(str)
    integer, intent(in) :: i
    character(len=24) :: str
    write(str, '(i0)') i
  end function fmt_i

  function fin_status_text(code) result(text)
    integer, intent(in) :: code
    character(len=:), allocatable :: text
    select case (code)
    case (fin_ok);         text = 'ok'
    case (fin_err_n);      text = 'n must be >= 1'
    case (fin_err_dx);     text = 'all dx and length must be finite and > 0'
    case (fin_err_k);      text = 'k must be finite and > 0'
    case (fin_err_rho);    text = 'rho must be finite and > 0'
    case (fin_err_cp);     text = 'cp must be finite and > 0'
    case (fin_err_delta);  text = 'delta must be finite and > 0'
    case (fin_err_perim);  text = 'perimeter must be finite and > 0'
    case (fin_err_bc);     text = 'boundary condition must be insulated (0) or dirichlet (1)'
    case (fin_err_tb);     text = 'dirichlet boundary temperature must be finite'
    case (fin_err_tinit);  text = 't_init must be finite'
    case (fin_err_range);  text = 'derived quantity or step arithmetic out of safe floating-point range'
    case (fin_err_uninit); text = 'fin is not initialised'
    case (fin_err_dt);     text = 'dt must be finite and > 0'
    case (fin_err_theta);  text = 'theta must be finite and within [0, 1]'
    case (fin_err_hsink);  text = 'h_sink must be finite and >= 0'
    case (fin_err_tf);     text = 't_f must be finite'
    case (fin_err_qvol);   text = 'qvol must be finite'
    case (fin_err_size);   text = 'array size does not match fin%n'
    case default;          text = 'unknown status'
    end select
  end function fin_status_text

  subroutine reject(where, code, got, status)
    character(len=*), intent(in) :: where, got
    integer, intent(in) :: code
    integer, intent(out), optional :: status
    if (present(status)) then
      status = code
      return
    end if
    write(error_unit, '(a)') trim(where) // ': ' // fin_status_text(code) // '; got ' // trim(adjustl(got))
    error stop 1
  end subroutine reject

end module fin1d
