!> Closed-form reference solutions used for verification (V1).
!> Sources: Carslaw & Jaeger, "Conduction of Heat in Solids", 2nd ed. (1959),
!> slab with convective boundary; Incropera & DeWitt, "Fundamentals of Heat and
!> Mass Transfer" (plane wall, Sec. 5.5; solid cylinder with generation, Sec. 3.5).
module analytical
  use kinds, only: dp
  implicit none
  private
  real(dp), parameter :: pi = 3.14159265358979323846_dp
  public :: slab_eigenvalue, slab_transient, cylinder_steady_source

contains

  !> n-th positive root of  zeta*tan(zeta) = Bi  (found by bisection on
  !> g = zeta*sin(zeta) - Bi*cos(zeta), which has one root in each interval
  !> ((n-1) pi, (n-1) pi + pi/2)).
  function slab_eigenvalue(n, bi) result(zeta)
    integer,  intent(in) :: n
    real(dp), intent(in) :: bi
    real(dp) :: zeta
    real(dp) :: lo, hi, mid, glo, gmid
    integer :: it

    lo = real(n - 1, dp) * pi
    hi = lo + 0.5_dp * pi
    glo = lo * sin(lo) - bi * cos(lo)
    do it = 1, 200
      mid = 0.5_dp * (lo + hi)
      gmid = mid * sin(mid) - bi * cos(mid)
      if (glo * gmid <= 0.0_dp) then
        hi = mid
      else
        lo = mid
        glo = gmid
      end if
    end do
    zeta = 0.5_dp * (lo + hi)
  end function slab_eigenvalue

  !> Dimensionless temperature (T - T_inf)/(T_0 - T_inf) in a slab of
  !> half-thickness L, symmetric about x = 0, initially uniform at T_0,
  !> convective boundary at x = L.  xl = x/L, fo = alpha t / L^2.
  function slab_transient(xl, fo, bi, nterms) result(theta)
    real(dp), intent(in) :: xl, fo, bi
    integer,  intent(in) :: nterms
    real(dp) :: theta
    real(dp) :: z, c
    integer :: n

    theta = 0.0_dp
    do n = 1, nterms
      z = slab_eigenvalue(n, bi)
      c = 4.0_dp * sin(z) / (2.0_dp * z + sin(2.0_dp * z))
      theta = theta + c * exp(-z * z * fo) * cos(z * xl)
    end do
  end function slab_transient

  !> Steady temperature in a solid cylinder with uniform generation q''' and
  !> convective boundary:  T(r) = T_inf + q R/(2h) + q (R^2 - r^2)/(4k).
  pure function cylinder_steady_source(r, radius, k, h, t_inf, qvol) result(t)
    real(dp), intent(in) :: r, radius, k, h, t_inf, qvol
    real(dp) :: t
    t = t_inf + qvol * radius / (2.0_dp * h) + qvol * (radius**2 - r**2) / (4.0_dp * k)
  end function cylinder_steady_source

end module analytical
