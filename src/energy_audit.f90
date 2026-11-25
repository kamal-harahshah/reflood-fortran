!> Global energy audit of a run of the conduction solver, with the frozen
!> rounding-error bound (reflood-fortran_reports/step1e_bound.md).
!>
!> Definitions (decisions D1-D3):
!>   R      = dE - (Q_gen - Q_loss),  dE = sum_i cap_i (T_i - T_i(0)),
!>            Q_gen = sum_k dt*P, Q_loss = sum_k loss_k  (Kahan sums)
!>   S_fp   = max over steps k = 0..N of sum_i cap_i max(|T_i,k|, |t_inf|)
!>   S_phys = max(|dE|, |Q_gen|, |Q_loss|),   S = max(S_fp, S_phys)
!>   L      = lambda_G*dt,  lambda_G = 2/rod_max_stable_dt(rod, 0)
!>   bound  = eps*S*{ N*[6.5 + (9.5 - theta)*L] + 0.5*n + 10 }
!> Validity domain of the bound: constant coefficients and constant dt during the
!> run (checked here for dt), uniform grid, IEEE double with round-to-nearest, no
!> FMA contraction and no fast-math, 0 <= theta <= 1, stable dt for theta < 0.5.
!> This module is the only place in the library where the bound is implemented.
module energy_audit
  use kinds, only: dp
  use conduction, only: rod_t, rod_source_power, rod_max_stable_dt
  implicit none
  private

  real(dp), parameter :: eps = epsilon(1.0_dp)

  type, public :: audit_t
    integer  :: nsteps = 0
    integer  :: n = 0
    real(dp) :: theta = 0.0_dp
    real(dp) :: dt = 0.0_dp          !< time step of the audited run (constant)
    real(dp) :: q_gen = 0.0_dp, c_gen = 0.0_dp
    real(dp) :: q_loss = 0.0_dp, c_loss = 0.0_dp
    real(dp) :: s_fp = 0.0_dp
    real(dp), allocatable :: t0(:)   !< initial temperatures
  end type audit_t

  public :: kadd, ksum, audit_start, audit_step, audit_result, audit_lambda_dt

contains

  !> Kahan (compensated) addition: sum_ += x.
  subroutine kadd(sum_, comp, x)
    real(dp), intent(inout) :: sum_, comp
    real(dp), intent(in) :: x
    real(dp) :: y, t
    y = x - comp
    t = sum_ + y
    comp = (t - sum_) - y
    sum_ = t
  end subroutine kadd

  !> Kahan sum of an array.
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

  !> Begin an audit at the current state of the rod; theta is the weight used by rod_step.
  subroutine audit_start(a, rod, theta)
    type(audit_t), intent(out) :: a
    type(rod_t), intent(in) :: rod
    real(dp), intent(in) :: theta
    a%n = rod%n
    a%theta = theta
    a%t0 = rod%t
    a%s_fp = sum(rod%cap * max(abs(rod%t), abs(rod%t_inf)))
  end subroutine audit_start

  !> Record one step already taken (rod holds the new state; loss is returned by rod_step).
  subroutine audit_step(a, rod, dt, loss)
    type(audit_t), intent(inout) :: a
    type(rod_t), intent(in) :: rod
    real(dp), intent(in) :: dt, loss
    if (a%nsteps == 0) then
      a%dt = dt
    else if (abs(dt - a%dt) > 0.0_dp) then
      error stop 'audit_step: dt changed during the run (outside the validity domain of the bound)'
    end if
    a%nsteps = a%nsteps + 1
    call kadd(a%q_gen, a%c_gen, dt * rod_source_power(rod))
    call kadd(a%q_loss, a%c_loss, loss)
    a%s_fp = max(a%s_fp, sum(rod%cap * max(abs(rod%t), abs(rod%t_inf))))
  end subroutine audit_step

  !> L = lambda_G*dt for the audited run (0 before the first step).
  function audit_lambda_dt(a, rod) result(l)
    type(audit_t), intent(in) :: a
    type(rod_t), intent(in) :: rod
    real(dp) :: l, lam
    lam = 2.0_dp / rod_max_stable_dt(rod, 0.0_dp)
    l = lam * a%dt
  end function audit_lambda_dt

  !> Signed residual R, scale S, frozen bound and ratio |R|/bound for the run so far.
  subroutine audit_result(a, rod, r, s, bound, ratio)
    type(audit_t), intent(in) :: a
    type(rod_t), intent(in) :: rod
    real(dp), intent(out) :: r, s, bound, ratio
    real(dp) :: de, s_phys, l
    de = ksum(rod%cap * (rod%t - a%t0))
    s_phys = max(abs(de), abs(a%q_gen), abs(a%q_loss))
    s = max(a%s_fp, s_phys)
    r = de - (a%q_gen - a%q_loss)
    l = audit_lambda_dt(a, rod)
    bound = eps * s * (real(a%nsteps, dp) * (6.5_dp + (9.5_dp - a%theta) * l) &
                       + 0.5_dp * real(a%n, dp) + 10.0_dp)
    if (bound > 0.0_dp) then
      ratio = abs(r) / bound
    else
      ratio = merge(huge(1.0_dp), 0.0_dp, abs(r) > 0.0_dp)
    end if
  end subroutine audit_result

end module energy_audit
