!> Input (namelist) and CSV output for the V1 conduction solver.
module io
  use, intrinsic :: iso_fortran_env, only: error_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use kinds, only: dp
  use conduction, only: rod_t, rod_surface_temperature
  implicit none
  private

  type, public :: input_t
    integer  :: geometry = 0          !< 0 slab, 1 cylinder
    integer  :: n = 50                !< number of cells
    real(dp) :: radius = 1.0_dp       !< R or half-thickness [m]
    real(dp) :: k = 1.0_dp
    real(dp) :: rho = 1.0_dp
    real(dp) :: cp = 1.0_dp
    real(dp) :: h = 1.0_dp
    real(dp) :: t_inf = 0.0_dp
    real(dp) :: t_init = 1.0_dp
    real(dp) :: qvol = 0.0_dp
    real(dp) :: theta = 0.5_dp        !< 0 explicit, 1 implicit, 0.5 Crank-Nicolson
    real(dp) :: dt = 1.0e-3_dp
    real(dp) :: t_end = 1.0_dp
    integer  :: output_every = 10
    logical  :: allow_unstable = .false.
    character(len=256) :: out_prefix = 'results/run'
  end type input_t

  !> Status codes of input_validate.
  integer, parameter, public :: io_ok = 0
  integer, parameter, public :: io_err_dt = 101            !< dt not finite or <= 0
  integer, parameter, public :: io_err_t_end = 102         !< t_end not finite or <= 0
  integer, parameter, public :: io_err_ratio = 103         !< t_end/dt not an integer (within 4 eps max(1, t_end/dt))
  integer, parameter, public :: io_err_nsteps = 104        !< number of steps < 1 or >= huge(0)
  integer, parameter, public :: io_err_output_every = 105  !< output_every < 1

  public :: read_input, write_profile, input_validate

contains

  subroutine read_input(filename, inp)
    character(len=*), intent(in)  :: filename
    type(input_t),    intent(out) :: inp

    integer  :: geometry, n, output_every, u, ios
    real(dp) :: radius, k, rho, cp, h, t_inf, t_init, qvol, theta, dt, t_end
    logical  :: allow_unstable
    character(len=256) :: out_prefix
    namelist /input/ geometry, n, radius, k, rho, cp, h, t_inf, t_init, qvol, &
                     theta, dt, t_end, output_every, allow_unstable, out_prefix

    ! defaults come from the type definition
    geometry = inp%geometry; n = inp%n; radius = inp%radius; k = inp%k
    rho = inp%rho; cp = inp%cp; h = inp%h; t_inf = inp%t_inf; t_init = inp%t_init
    qvol = inp%qvol; theta = inp%theta; dt = inp%dt; t_end = inp%t_end
    output_every = inp%output_every; allow_unstable = inp%allow_unstable
    out_prefix = inp%out_prefix

    open(newunit=u, file=filename, status='old', action='read', iostat=ios)
    if (ios /= 0) error stop 'read_input: cannot open input file'
    read(u, nml=input, iostat=ios)
    close(u)
    if (ios /= 0) error stop 'read_input: error reading namelist /input/'

    inp = input_t(geometry, n, radius, k, rho, cp, h, t_inf, t_init, qvol, &
                  theta, dt, t_end, output_every, allow_unstable, out_prefix)
  end subroutine read_input

  !> Check the run-length parameters and return the number of steps nsteps = t_end/dt.
  !> Without `status` a failure prints a message with the offending value and stops.
  subroutine input_validate(inp, nsteps, status)
    type(input_t), intent(in) :: inp
    integer, intent(out) :: nsteps
    integer, intent(out), optional :: status

    real(dp) :: ratio
    real(dp), parameter :: eps = epsilon(1.0_dp)

    nsteps = 0
    if (present(status)) status = io_ok
    if (.not. positive_finite(inp%dt)) then
      call fail(io_err_dt, 'dt must be finite and > 0', inp%dt, status); return
    end if
    if (.not. positive_finite(inp%t_end)) then
      call fail(io_err_t_end, 't_end must be finite and > 0', inp%t_end, status); return
    end if
    ! Decide on the size BEFORE forming the ratio (it could overflow) and before nint.
    if (exponent(inp%t_end) - exponent(inp%dt) > 32) then
      call fail(io_err_nsteps, 'number of steps t_end/dt is not below huge(0)', inp%t_end / 2.0_dp**31, status); return
    end if
    ratio = inp%t_end / inp%dt
    if (ratio >= real(huge(0), dp)) then
      call fail(io_err_nsteps, 'number of steps t_end/dt is not below huge(0)', ratio, status); return
    end if
    if (ratio < 0.5_dp) then
      call fail(io_err_nsteps, 'number of steps t_end/dt rounds to less than 1', ratio, status); return
    end if
    nsteps = nint(ratio)
    if (abs(ratio - real(nsteps, dp)) > 4.0_dp * eps * max(1.0_dp, ratio)) then
      call fail(io_err_ratio, 't_end/dt must be an integer', ratio, status)
      nsteps = 0
      return
    end if
    if (inp%output_every < 1) then
      call fail(io_err_output_every, 'output_every must be >= 1', real(inp%output_every, dp), status)
      nsteps = 0
      return
    end if
  end subroutine input_validate

  pure function positive_finite(x) result(ok)
    real(dp), intent(in) :: x
    logical :: ok
    ok = .false.
    if (ieee_is_finite(x)) ok = x > 0.0_dp
  end function positive_finite

  subroutine fail(code, msg, value, status)
    integer, intent(in) :: code
    character(len=*), intent(in) :: msg
    real(dp), intent(in) :: value
    integer, intent(out), optional :: status
    character(len=32) :: buf
    if (present(status)) then
      status = code
      return
    end if
    write(buf, '(es24.16e3)') value
    write(error_unit, '(a)') 'input: ' // msg // '; got ' // trim(adjustl(buf))
    error stop 1
  end subroutine fail

  !> Write the radial temperature profile as CSV: r, T.
  subroutine write_profile(filename, rod)
    character(len=*), intent(in) :: filename
    type(rod_t),      intent(in) :: rod
    integer :: u, i
    open(newunit=u, file=filename, status='replace', action='write')
    write(u, '(a)') 'r_m,T_K'
    do i = 1, rod%n
      write(u, '(es23.15e3,",",es23.15e3)') rod%r_cell(i), rod%t(i)
    end do
    close(u)
  end subroutine write_profile

end module io
