!> Input (namelist) and CSV output for the V1 conduction solver.
module io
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

  public :: read_input, write_profile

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
