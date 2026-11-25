!> 1D transient heat conduction in a slab or a cylindrical rod (V1).
!>
!> Finite-volume discretisation, constant properties, uniform volumetric
!> heat source, symmetry at r = 0 (or slab mid-plane) and a convective
!> boundary (h, T_inf) at r = R.  Time integration uses the theta method:
!>   theta = 0   explicit (forward Euler, FTCS)
!>   theta = 1   implicit (backward Euler)
!>   theta = 0.5 Crank-Nicolson
!> Quantities are per m^2 of face (slab) or per metre of length (cylinder).
module conduction
  use, intrinsic :: iso_fortran_env, only: error_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use kinds, only: dp
  implicit none
  private

  real(dp), parameter :: pi = 3.14159265358979323846_dp

  integer, parameter, public :: geom_slab = 0       !< half-thickness R, planar
  integer, parameter, public :: geom_cylinder = 1   !< solid cylinder of radius R

  !> Status codes of rod_init / rod_step / rod_max_stable_dt (optional argument `status`).
  !> Without `status` a failure prints a message with the offending value and stops.
  integer, parameter, public :: rod_ok = 0
  integer, parameter, public :: rod_err_geometry = 1  !< geometry not 0 or 1
  integer, parameter, public :: rod_err_n = 2         !< n < 1
  integer, parameter, public :: rod_err_radius = 3    !< radius not finite or <= 0
  integer, parameter, public :: rod_err_k = 4         !< k not finite or <= 0
  integer, parameter, public :: rod_err_rho = 5       !< rho not finite or <= 0
  integer, parameter, public :: rod_err_cp = 6        !< cp not finite or <= 0
  integer, parameter, public :: rod_err_h = 7         !< h not finite or < 0 (h = 0 is allowed: insulated surface)
  integer, parameter, public :: rod_err_tinf = 8      !< t_inf not finite
  integer, parameter, public :: rod_err_qvol = 9      !< qvol not finite
  integer, parameter, public :: rod_err_tinit = 10    !< t_init not finite
  integer, parameter, public :: rod_err_cap = 11      !< derived cap not finite/positive, or conductance not finite
  integer, parameter, public :: rod_err_uninit = 12   !< rod not initialised
  integer, parameter, public :: rod_err_dt = 13       !< dt not finite or <= 0
  integer, parameter, public :: rod_err_theta = 14    !< theta not finite or outside [0, 1]

  type, public :: rod_t
    integer  :: geometry = geom_slab
    integer  :: n = 0
    real(dp) :: radius = 0.0_dp
    real(dp) :: k = 0.0_dp      !< conductivity [W/m/K]
    real(dp) :: rho = 0.0_dp    !< density [kg/m3]
    real(dp) :: cp = 0.0_dp     !< specific heat [J/kg/K]
    real(dp) :: h = 0.0_dp      !< surface heat transfer coefficient [W/m2/K]
    real(dp) :: t_inf = 0.0_dp  !< fluid temperature [K]
    real(dp) :: qvol = 0.0_dp   !< volumetric heat source [W/m3]
    real(dp) :: g_b = 0.0_dp    !< cell-n-to-fluid conductance [W/K]
    real(dp) :: fac = 1.0_dp    !< geometric factor: 1 (slab) or 2*pi (cylinder, per metre)
    real(dp) :: dr = 0.0_dp     !< cell width [m]
    real(dp) :: area = 0.0_dp   !< surface area at r = R: fac (slab) or fac*radius (cylinder)
    real(dp) :: u = 0.0_dp      !< overall surface conductance h/(1 + h dr/(2k)) [W/m2/K]; 0 for h = 0
    real(dp), allocatable :: r_cell(:)  !< cell-centre radius
    real(dp), allocatable :: cap(:)     !< heat capacity of each cell [J/K]
    real(dp), allocatable :: g_w(:)     !< conductance to west neighbour [W/K]
    real(dp), allocatable :: g_e(:)     !< conductance to east neighbour [W/K]
    real(dp), allocatable :: t(:)       !< cell temperatures [K]
    real(dp), allocatable :: vol(:)     !< cell volumes (per unit length/area)
  end type rod_t

  public :: rod_init, rod_step, rod_energy, rod_source_power
  public :: rod_max_stable_dt, rod_max_monotone_dt, rod_surface_temperature, rod_status_text

contains

  !> Build the grid and conductances, and set a uniform initial temperature.
  !> `status` (optional): rod_ok or a rod_err_* code; on failure rod is left uninitialised.
  subroutine rod_init(rod, geometry, n, radius, k, rho, cp, h, t_inf, qvol, t_init, status)
    type(rod_t), intent(out) :: rod
    integer,  intent(in) :: geometry, n
    real(dp), intent(in) :: radius, k, rho, cp, h, t_inf, qvol, t_init
    integer,  intent(out), optional :: status

    integer  :: i, m
    real(dp) :: dr, fac, rf_lo, rf_hi, u

    if (present(status)) status = rod_ok
    if (geometry /= geom_slab .and. geometry /= geom_cylinder) then
      call reject('rod_init', rod_err_geometry, fmt_i(geometry), status); return
    end if
    if (n < 1) then
      call reject('rod_init', rod_err_n, fmt_i(n), status); return
    end if
    if (.not. is_positive(radius)) then
      call reject('rod_init', rod_err_radius, fmt_r(radius), status); return
    end if
    if (.not. is_positive(k)) then
      call reject('rod_init', rod_err_k, fmt_r(k), status); return
    end if
    if (.not. is_positive(rho)) then
      call reject('rod_init', rod_err_rho, fmt_r(rho), status); return
    end if
    if (.not. is_positive(cp)) then
      call reject('rod_init', rod_err_cp, fmt_r(cp), status); return
    end if
    if (.not. is_nonnegative(h)) then
      call reject('rod_init', rod_err_h, fmt_r(h), status); return
    end if
    if (.not. ieee_is_finite(t_inf)) then
      call reject('rod_init', rod_err_tinf, fmt_r(t_inf), status); return
    end if
    if (.not. ieee_is_finite(qvol)) then
      call reject('rod_init', rod_err_qvol, fmt_r(qvol), status); return
    end if
    if (.not. ieee_is_finite(t_init)) then
      call reject('rod_init', rod_err_tinit, fmt_r(t_init), status); return
    end if

    ! Extreme but finite inputs could overflow (or lose dr to underflow) while the derived quantities are
    ! built. Reject them by magnitude BEFORE any such arithmetic; the floating-point environment is never touched.
    if (.not. derived_in_range(geometry, n, radius, k, rho, cp, h)) then
      call reject('rod_init', rod_err_cap, 'derived dr/cap/conductance/u out of range', status); return
    end if

    rod%geometry = geometry
    rod%n = n
    rod%radius = radius
    rod%k = k
    rod%rho = rho
    rod%cp = cp
    rod%h = h
    rod%t_inf = t_inf
    rod%qvol = qvol
    allocate(rod%r_cell(n), rod%cap(n), rod%g_w(n), rod%g_e(n), rod%t(n), rod%vol(n))

    m = geometry
    fac = 1.0_dp
    if (geometry == geom_cylinder) fac = 2.0_dp * pi
    dr = radius / real(n, dp)

    do i = 1, n
      rf_lo = real(i - 1, dp) * dr
      rf_hi = real(i, dp) * dr
      rod%r_cell(i) = 0.5_dp * (rf_lo + rf_hi)
      rod%vol(i) = fac * (rf_hi**(m + 1) - rf_lo**(m + 1)) / real(m + 1, dp)
      rod%cap(i) = rho * cp * rod%vol(i)
      ! east face of cell i sits at radius rf_hi, west face at rf_lo
      if (i < n) then
        rod%g_e(i) = fac * k * rf_hi**m / dr
      else
        rod%g_e(i) = 0.0_dp
      end if
      if (i > 1) then
        rod%g_w(i) = fac * k * rf_lo**m / dr
      else
        rod%g_w(i) = 0.0_dp          ! symmetry: no flux through r = 0
      end if
    end do

    ! half-cell conduction in series with surface convection:
    ! u = 1/(dr/(2k) + 1/h) = h/(1 + h dr/(2k)); u = 0 (insulated) for h = 0
    u = h / (1.0_dp + h * dr / (2.0_dp * k))
    select case (geometry)
    case (geom_slab)
      rod%area = fac
    case (geom_cylinder)
      rod%area = fac * radius
    end select
    rod%fac = fac
    rod%dr = dr
    rod%u = u
    rod%g_b = rod%area * u
    rod%t = t_init

  end subroutine rod_init

  !> Advance one time step dt with the theta method.
  !> loss = heat lost to the fluid during the step [J] (theta-weighted).
  !> `status` (optional): rod_ok, rod_err_uninit, rod_err_dt or rod_err_theta; on failure the
  !> state is untouched and loss = 0.
  subroutine rod_step(rod, dt, theta, loss, status)
    type(rod_t), intent(inout) :: rod
    real(dp), intent(in)  :: dt, theta
    real(dp), intent(out) :: loss
    integer, intent(out), optional :: status

    integer  :: i, n
    real(dp) :: gb, s, lexp, t_old_n
    real(dp), allocatable :: lo(:), di(:), up(:), rhs(:)

    loss = 0.0_dp
    if (present(status)) status = rod_ok
    if (.not. allocated(rod%t)) then
      call reject('rod_step', rod_err_uninit, 'rod not initialised', status); return
    end if
    if (.not. is_positive(dt)) then
      call reject('rod_step', rod_err_dt, fmt_r(dt), status); return
    end if
    if (.not. is_unit_interval(theta)) then
      call reject('rod_step', rod_err_theta, fmt_r(theta), status); return
    end if

    n = rod%n
    allocate(lo(n), di(n), up(n), rhs(n))
    t_old_n = rod%t(n)

    do i = 1, n
      gb = 0.0_dp
      s = rod%qvol * rod%vol(i)
      if (i == n) then
        gb = rod%g_b
        s = s + rod%g_b * rod%t_inf
      end if
      ! explicit operator L(T^n) = sum of fluxes into the cell + source
      lexp = s - (rod%g_e(i) + rod%g_w(i) + gb) * rod%t(i)
      if (i > 1) lexp = lexp + rod%g_w(i) * rod%t(i - 1)
      if (i < n) lexp = lexp + rod%g_e(i) * rod%t(i + 1)

      di(i)  = rod%cap(i) / dt + theta * (rod%g_e(i) + rod%g_w(i) + gb)
      lo(i)  = -theta * rod%g_w(i)
      up(i)  = -theta * rod%g_e(i)
      rhs(i) = rod%cap(i) / dt * rod%t(i) + (1.0_dp - theta) * lexp + theta * s
    end do

    call thomas(lo, di, up, rhs, rod%t)

    loss = dt * rod%g_b * (theta * rod%t(n) + (1.0_dp - theta) * t_old_n - rod%t_inf)
  end subroutine rod_step

  !> Solve a tridiagonal system (Thomas algorithm). lo(1) and up(n) unused.
  subroutine thomas(lo, di, up, rhs, x)
    real(dp), intent(in)  :: lo(:), di(:), up(:), rhs(:)
    real(dp), intent(out) :: x(:)
    integer  :: i, n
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

  !> Total stored energy sum(C_i T_i) [J] (reference temperature 0 K).
  pure function rod_energy(rod) result(e)
    type(rod_t), intent(in) :: rod
    real(dp) :: e
    e = sum(rod%cap * rod%t)
  end function rod_energy

  !> Total heat generation rate [W].
  pure function rod_source_power(rod) result(p)
    type(rod_t), intent(in) :: rod
    real(dp) :: p
    p = rod%qvol * sum(rod%vol)
  end function rod_source_power

  !> Largest stable dt for the theta method (Gershgorin bound on the
  !> eigenvalues of C^-1 G).  Returns huge() when theta >= 0.5 (unconditionally stable).
  function rod_max_stable_dt(rod, theta, status) result(dtmax)
    type(rod_t), intent(in) :: rod
    real(dp), intent(in) :: theta
    integer, intent(out), optional :: status
    real(dp) :: dtmax
    real(dp) :: lam, gb
    integer :: i

    dtmax = 0.0_dp
    if (present(status)) status = rod_ok
    if (.not. allocated(rod%t)) then
      call reject('rod_max_stable_dt', rod_err_uninit, 'rod not initialised', status); return
    end if
    if (.not. is_unit_interval(theta)) then
      call reject('rod_max_stable_dt', rod_err_theta, fmt_r(theta), status); return
    end if
    if (theta >= 0.5_dp) then
      dtmax = huge(1.0_dp)
      return
    end if
    lam = 0.0_dp
    do i = 1, rod%n
      gb = 0.0_dp
      if (i == rod%n) gb = rod%g_b
      lam = max(lam, 2.0_dp * (rod%g_e(i) + rod%g_w(i) + gb) / rod%cap(i))
    end do
    ! amplification factor (1-(1-theta) x)/(1+theta x) >= -1  <=>  x (1-2 theta) <= 2, x = dt*lambda
    dtmax = 2.0_dp / (lam * (1.0_dp - 2.0_dp * theta))
  end function rod_max_stable_dt

  !> Largest dt for which the step matrix of the theta method is entrywise >= 0 (no spurious
  !> oscillation): B = cap/dt - (1-theta) G >= 0  <=>  dt <= 1/((1-theta) d_max),
  !> d_max = max_i (g_e+g_w+gb)_i/cap_i  (A = cap/dt + theta G is an M-matrix, so A^-1 >= 0).
  !> Returns huge() for theta = 1. This is stricter than stability for theta >= 1/2 (e.g. Crank-Nicolson
  !> is stable for every dt but monotone only up to 2/d_max).
  function rod_max_monotone_dt(rod, theta, status) result(dtmax)
    type(rod_t), intent(in) :: rod
    real(dp), intent(in) :: theta
    integer, intent(out), optional :: status
    real(dp) :: dtmax
    real(dp) :: dmax, gb, den
    integer :: i

    dtmax = 0.0_dp
    if (present(status)) status = rod_ok
    if (.not. allocated(rod%t)) then
      call reject('rod_max_monotone_dt', rod_err_uninit, 'rod not initialised', status); return
    end if
    if (.not. is_unit_interval(theta)) then
      call reject('rod_max_monotone_dt', rod_err_theta, fmt_r(theta), status); return
    end if
    dmax = 0.0_dp
    do i = 1, rod%n
      gb = 0.0_dp
      if (i == rod%n) gb = rod%g_b
      dmax = max(dmax, (rod%g_e(i) + rod%g_w(i) + gb) / rod%cap(i))
    end do
    den = (1.0_dp - theta) * dmax
    if (den <= tiny(1.0_dp)) then
      dtmax = huge(1.0_dp)
    else
      dtmax = 1.0_dp / den
    end if
  end function rod_max_monotone_dt

  !> Surface temperature from the flux balance u (T_n - T_inf) = h (Ts - T_inf) = k (T_n - Ts)/(dr/2):
  !> Ts = T_n - (u dr/(2k)) (T_n - T_inf).  For h = 0 (u = 0) this is exactly T_n.
  pure function rod_surface_temperature(rod) result(ts)
    type(rod_t), intent(in) :: rod
    real(dp) :: ts
    ts = rod%t(rod%n) - (rod%u * rod%dr / (2.0_dp * rod%k)) * (rod%t(rod%n) - rod%t_inf)
  end function rod_surface_temperature

  !-------------------------------------------------------------------
  ! validation helpers
  !-------------------------------------------------------------------

  !> Magnitude pre-check for rod_init (all inputs already known to be finite, radius,k,rho,cp > 0, h >= 0, n >= 1).
  !> Returns .false. if building dr, vol, cap, g_e, g_w, u or g_b could overflow, or if dr or cap(1) could
  !> be subnormal/zero. Pure integer arithmetic on binary exponents, so it cannot itself raise an
  !> exception and needs no change of the floating-point environment.
  !> Notation: E(x) = exponent(x), i.e. 2^(E-1) <= x < 2^E.  U(.) is an exponent such that the quantity is
  !> < 2^U, L(.) an exponent such that it is >= 2^L; constants 2*pi < 2^3.  Every intermediate of the
  !> expressions in rod_init is bounded, in the order in which it is evaluated.  lim = maxexponent - 2
  !> leaves a factor 4 of slack for the rounding of the last operation.
  !>   dr = radius/n                : L(dr) = E(r)-1-E(n),  U(dr) = E(r)-E(n)+1; dr normal <=> L(dr) >= emin-1
  !>   rf <= radius(1+eps)          : U(rf) = E(r)+1
  !>   vol <= fac rf^(m+1)          : U(vol) = (m+1) U(rf) + 3m ;  vol(1) >= 2^((m+1) L(dr))
  !>   cap = (rho cp) vol           : E(rho)+E(cp) <= lim and E(rho)+E(cp)+U(vol) <= lim ; cap(1) normal
  !>   g = (fac k) rf^m / dr        : intermediate U = E(k)+3m+m U(rf), result U - L(dr); for n >= 2 also
  !>                                  k, k/dr (slab) resp. (2 pi k) dr (cylinder) normal, so g > 0
  !>   u = h/(1 + (h dr)/(2k))      : U(h dr) = E(h)+U(dr), quotient U(h dr)-E(k), u <= h
  !>   g_b = area u                 : U = E(h) + m (E(r)+3)
  pure function derived_in_range(geometry, n, radius, k, rho, cp, h) result(ok)
    integer, intent(in) :: geometry, n
    real(dp), intent(in) :: radius, k, rho, cp, h
    logical :: ok
    integer, parameter :: lim = maxexponent(1.0_dp) - 2
    integer, parameter :: emin = minexponent(1.0_dp)
    integer :: m, er, ek, erho, ecp, en, eh, l_dr, u_dr, u_rf, u_vol, l_vol1, u_int, u_hdr

    m = geometry                         ! 0 = slab, 1 = cylinder
    er = exponent(radius)
    ek = exponent(k)
    erho = exponent(rho)
    ecp = exponent(cp)
    en = exponent(real(n, dp))
    l_dr = er - 1 - en
    u_dr = er - en + 1
    u_rf = er + 1
    u_vol = (m + 1) * u_rf + 3 * m
    l_vol1 = (m + 1) * l_dr
    u_int = ek + 3 * m + m * u_rf

    ok = er - en >= emin                                  ! dr >= tiny: no zero divisor, no lost dr
    ok = ok .and. u_vol <= lim                            ! vol
    ok = ok .and. erho + ecp <= lim .and. erho + ecp + u_vol <= lim   ! rho*cp, then cap
    ! no intermediate may underflow either (a zero rho*cp or vol(1) would give cap = 0 whatever the other factor is)
    ok = ok .and. erho + ecp - 2 >= emin .and. l_vol1 >= emin .and. erho + ecp - 2 + l_vol1 >= emin
    ok = ok .and. u_int <= lim .and. u_int - l_dr <= lim  ! conductances: intermediate and result
    if (n >= 2) then                                      ! conductances stay normal (no cell disconnected by underflow)
      ok = ok .and. ek >= emin
      if (m == 0) then
        ok = ok .and. ek - u_dr >= emin                   ! k/dr
      else
        ok = ok .and. ek + 1 + l_dr >= emin               ! (2 pi k) rf with rf >= dr
      end if
    end if
    if (h > 0.0_dp) then
      eh = exponent(h)
      u_hdr = eh + u_dr
      ok = ok .and. u_hdr <= lim .and. ek + 1 <= lim .and. u_hdr - ek <= lim   ! h*dr, 2k, quotient
      ok = ok .and. eh + m * (er + 3) <= lim                                    ! g_b = area*u
    end if
  end function derived_in_range

  !> True for a finite x > 0 (NaN and Inf give .false.; no comparison is done on a NaN).
  pure function is_positive(x) result(ok)
    real(dp), intent(in) :: x
    logical :: ok
    ok = .false.
    if (ieee_is_finite(x)) ok = x > 0.0_dp
  end function is_positive

  !> True for a finite x >= 0.
  pure function is_nonnegative(x) result(ok)
    real(dp), intent(in) :: x
    logical :: ok
    ok = .false.
    if (ieee_is_finite(x)) ok = x >= 0.0_dp
  end function is_nonnegative

  !> True for a finite x with 0 <= x <= 1.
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

  !> Short description of a status code.
  function rod_status_text(code) result(text)
    integer, intent(in) :: code
    character(len=:), allocatable :: text
    select case (code)
    case (rod_ok);           text = 'ok'
    case (rod_err_geometry); text = 'geometry must be 0 (slab) or 1 (cylinder)'
    case (rod_err_n);        text = 'n must be >= 1'
    case (rod_err_radius);   text = 'radius must be finite and > 0'
    case (rod_err_k);        text = 'k must be finite and > 0'
    case (rod_err_rho);      text = 'rho must be finite and > 0'
    case (rod_err_cp);       text = 'cp must be finite and > 0'
    case (rod_err_h);        text = 'h must be finite and >= 0'
    case (rod_err_tinf);     text = 't_inf must be finite'
    case (rod_err_qvol);     text = 'qvol must be finite'
    case (rod_err_tinit);    text = 't_init must be finite'
    case (rod_err_cap);      text = 'derived heat capacity or conductance not finite/positive'
    case (rod_err_uninit);   text = 'rod is not initialised'
    case (rod_err_dt);       text = 'dt must be finite and > 0'
    case (rod_err_theta);    text = 'theta must be finite and within [0, 1]'
    case default;            text = 'unknown status'
    end select
  end function rod_status_text

  !> Report a failure: set status when present, otherwise print a message and stop.
  subroutine reject(where, code, got, status)
    character(len=*), intent(in) :: where, got
    integer, intent(in) :: code
    integer, intent(out), optional :: status
    if (present(status)) then
      status = code
      return
    end if
    write(error_unit, '(a)') trim(where) // ': ' // rod_status_text(code) // '; got ' // trim(adjustl(got))
    error stop 1
  end subroutine reject

end module conduction
