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
  use kinds, only: dp
  implicit none
  private

  real(dp), parameter :: pi = 3.14159265358979323846_dp

  integer, parameter, public :: geom_slab = 0       !< half-thickness R, planar
  integer, parameter, public :: geom_cylinder = 1   !< solid cylinder of radius R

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
    real(dp), allocatable :: r_cell(:)  !< cell-centre radius
    real(dp), allocatable :: cap(:)     !< heat capacity of each cell [J/K]
    real(dp), allocatable :: g_w(:)     !< conductance to west neighbour [W/K]
    real(dp), allocatable :: g_e(:)     !< conductance to east neighbour [W/K]
    real(dp), allocatable :: t(:)       !< cell temperatures [K]
    real(dp), allocatable :: vol(:)     !< cell volumes (per unit length/area)
  end type rod_t

  public :: rod_init, rod_step, rod_energy, rod_source_power
  public :: rod_max_stable_dt, rod_surface_temperature

contains

  !> Build the grid and conductances, and set a uniform initial temperature.
  subroutine rod_init(rod, geometry, n, radius, k, rho, cp, h, t_inf, qvol, t_init)
    type(rod_t), intent(out) :: rod
    integer,  intent(in) :: geometry, n
    real(dp), intent(in) :: radius, k, rho, cp, h, t_inf, qvol, t_init

    integer  :: i, m
    real(dp) :: dr, fac, rf_lo, rf_hi, u

    if (n < 2) error stop 'rod_init: need at least 2 cells'
    if (geometry /= geom_slab .and. geometry /= geom_cylinder) &
      error stop 'rod_init: unknown geometry'
    if (radius <= 0.0_dp .or. k <= 0.0_dp .or. rho <= 0.0_dp .or. &
        cp <= 0.0_dp .or. h <= 0.0_dp) error stop 'rod_init: non-positive parameter'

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

    ! half-cell conduction in series with surface convection
    u = 1.0_dp / (0.5_dp * dr / k + 1.0_dp / h)
    rod%g_b = fac * radius**m * u
    rod%t = t_init
  end subroutine rod_init

  !> Advance one time step dt with the theta method.
  !> loss = heat lost to the fluid during the step [J] (theta-weighted).
  subroutine rod_step(rod, dt, theta, loss)
    type(rod_t), intent(inout) :: rod
    real(dp), intent(in)  :: dt, theta
    real(dp), intent(out) :: loss

    integer  :: i, n
    real(dp) :: gb, s, lexp, t_old_n
    real(dp), allocatable :: lo(:), di(:), up(:), rhs(:)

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
  pure function rod_max_stable_dt(rod, theta) result(dtmax)
    type(rod_t), intent(in) :: rod
    real(dp), intent(in) :: theta
    real(dp) :: dtmax
    real(dp) :: lam, gb
    integer :: i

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

  !> Surface temperature from the flux balance h (Ts - T_inf) = g_b/A (T_n - T_inf).
  pure function rod_surface_temperature(rod) result(ts)
    type(rod_t), intent(in) :: rod
    real(dp) :: ts
    real(dp) :: fac, area, u
    fac = 1.0_dp
    if (rod%geometry == geom_cylinder) fac = 2.0_dp * pi
    area = fac * rod%radius**rod%geometry
    u = rod%g_b / area
    ts = rod%t_inf + (u / rod%h) * (rod%t(rod%n) - rod%t_inf)
  end function rod_surface_temperature

end module conduction
