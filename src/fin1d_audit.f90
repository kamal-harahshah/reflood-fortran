!> Global energy audit for V2 fin1d solver supporting variable dt, variable theta,
!> space/time-varying sink h_sink(1:n), varying source qvol(1:n), varying coolant T_f,
!> and non-uniform grids (docs/v2_criteria_track1.md).
!>
!> Pre-registered frozen bound (valid for all n >= 1, all theta_k in [0, 1], all dt_k > 0):
!>   R     = dE - (Q_gen - Q_loss)
!>   bound = eps * S * { sum_{k=1}^N [ 6.5 + (12.25 - 1.25 * theta_k) * L_k ] + 12.5 }
module fin1d_audit
  use kinds, only: dp
  use energy_audit, only: kadd, ksum
  use fin1d, only: fin_t, fin_bc_dirichlet, fin_lambda_g
  implicit none
  private

  real(dp), parameter :: eps = epsilon(1.0_dp)

  type, public :: fin_audit_t
    integer  :: nsteps = 0
    integer  :: n = 0
    real(dp) :: q_gen = 0.0_dp, c_gen = 0.0_dp
    real(dp) :: q_loss = 0.0_dp, c_loss = 0.0_dp
    real(dp) :: q_gen_abs = 0.0_dp, c_gen_abs = 0.0_dp
    real(dp) :: s_fp = 0.0_dp
    real(dp) :: sum_step_coeff = 0.0_dp
    real(dp) :: c_step_coeff = 0.0_dp
    real(dp), allocatable :: t0(:)
  end type fin_audit_t

  public :: fin_audit_start, fin_audit_step, fin_audit_result

contains

  !> Begin an audit at the initial state of `fin`.
  subroutine fin_audit_start(a, fin, t_f_init)
    type(fin_audit_t), intent(out) :: a
    type(fin_t), intent(in) :: fin
    real(dp), intent(in), optional :: t_f_init
    real(dp) :: tref

    a%n = fin%n
    a%t0 = fin%t
    tref = 0.0_dp
    if (present(t_f_init)) tref = max(tref, abs(t_f_init))
    if (fin%bc_left == fin_bc_dirichlet) tref = max(tref, abs(fin%t_left))
    if (fin%bc_right == fin_bc_dirichlet) tref = max(tref, abs(fin%t_right))
    a%s_fp = ksum(fin%cap * max(abs(fin%t), tref))
  end subroutine fin_audit_start

  !> Record one completed step (fin holds T_new; energies returned by fin_step).
  subroutine fin_audit_step(a, fin, dt, theta, h_sink, t_f, q_gen_step, q_loss_step, q_gen_abs_step)
    type(fin_audit_t), intent(inout) :: a
    type(fin_t), intent(in) :: fin
    real(dp), intent(in) :: dt, theta, h_sink(:), t_f
    real(dp), intent(in) :: q_gen_step, q_loss_step, q_gen_abs_step
    real(dp) :: lam_g, lk, tref, s_step, term

    call fin_lambda_g(fin, h_sink, lam_g)
    lk = lam_g * dt
    term = 6.5_dp + (12.25_dp - 1.25_dp * theta) * lk
    call kadd(a%sum_step_coeff, a%c_step_coeff, term)

    a%nsteps = a%nsteps + 1
    call kadd(a%q_gen, a%c_gen, q_gen_step)
    call kadd(a%q_loss, a%c_loss, q_loss_step)
    call kadd(a%q_gen_abs, a%c_gen_abs, q_gen_abs_step)

    tref = abs(t_f)
    if (fin%bc_left == fin_bc_dirichlet) tref = max(tref, abs(fin%t_left))
    if (fin%bc_right == fin_bc_dirichlet) tref = max(tref, abs(fin%t_right))
    s_step = ksum(fin%cap * max(abs(fin%t), tref))
    a%s_fp = max(a%s_fp, s_step)
  end subroutine fin_audit_step

  !> Evaluate residual R, scale S, frozen bound, and ratio |R|/bound.
  subroutine fin_audit_result(a, fin, r, s, bound, ratio)
    type(fin_audit_t), intent(in) :: a
    type(fin_t), intent(in) :: fin
    real(dp), intent(out) :: r, s, bound, ratio
    real(dp) :: de, s_phys

    de = ksum(fin%cap * (fin%t - a%t0))
    s_phys = max(abs(de), abs(a%q_gen), a%q_gen_abs, abs(a%q_loss))
    s = max(a%s_fp, s_phys)
    r = de - (a%q_gen - a%q_loss)
    bound = eps * s * (a%sum_step_coeff + 12.5_dp)
    if (bound > 0.0_dp) then
      ratio = abs(r) / bound
    else
      ratio = merge(huge(1.0_dp), 0.0_dp, abs(r) > 0.0_dp)
    end if
  end subroutine fin_audit_result

end module fin1d_audit
