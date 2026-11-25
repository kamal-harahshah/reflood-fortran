!> V1 driver: 1D transient conduction in a slab/rod. Usage: reflood [input_file]
program main
  use kinds, only: dp
  use conduction
  use io
  implicit none

  type(input_t) :: inp
  type(rod_t)   :: rod
  character(len=256) :: infile
  integer  :: nsteps, istep, u
  integer  :: nstep_done = 0
  real(dp) :: time, loss, dtmax
  ! Energy audit (same definition as tests/test_conduction.f90, decisions D1-D3):
  !   R = sum_i cap_i (T_i - T_i(0)) - (Q_gen - Q_loss), Kahan-summed;
  !   S = max(S_fp, S_phys);  accept if |R| <= c (N + n) eps S, c = 10.
  real(dp), parameter :: eps = epsilon(1.0_dp), c_energy = 10.0_dp
  real(dp) :: q_gen, c_gen, q_loss, c_loss, s_fp, de, s_phys, s_tot, resid, bound
  real(dp), allocatable :: t0(:)

  infile = 'cases/v1_slab_bi1.in'
  if (command_argument_count() >= 1) call get_command_argument(1, infile)

  call read_input(trim(infile), inp)
  call rod_init(rod, inp%geometry, inp%n, inp%radius, inp%k, inp%rho, inp%cp, &
                inp%h, inp%t_inf, inp%qvol, inp%t_init)

  dtmax = rod_max_stable_dt(rod, inp%theta)
  print '(a,a)',      'input file     : ', trim(infile)
  print '(a,i0,a,f5.2)', 'cells / theta  : ', inp%n, ' / ', inp%theta
  print '(a,es10.3)', 'dt             : ', inp%dt
  if (inp%theta < 0.5_dp) print '(a,es10.3)', 'stability limit: ', dtmax
  if (inp%dt > dtmax .and. .not. inp%allow_unstable) &
    error stop 'dt exceeds explicit stability limit (set allow_unstable=.true. to override)'

  nsteps = nint(inp%t_end / inp%dt)
  t0 = rod%t
  s_fp = sum(rod%cap * abs(rod%t))
  q_gen = 0.0_dp; c_gen = 0.0_dp; q_loss = 0.0_dp; c_loss = 0.0_dp
  time = 0.0_dp

  open(newunit=u, file=trim(inp%out_prefix)//'_history.csv', status='replace', &
       action='write', iostat=istep)
  if (istep /= 0) error stop 'cannot open history file (does the output directory exist?)'
  write(u, '(a)') 'time_s,T_first_cell_K,T_surface_K,stored_dE_J,cum_loss_J,balance_residual_J'
  call write_row()

  do istep = 1, nsteps
    call rod_step(rod, inp%dt, inp%theta, loss)
    nstep_done = istep
    call kadd(q_gen, c_gen, inp%dt * rod_source_power(rod))
    call kadd(q_loss, c_loss, loss)
    s_fp = max(s_fp, sum(rod%cap * abs(rod%t)))
    time = real(istep, dp) * inp%dt
    if (mod(istep, max(inp%output_every, 1)) == 0 .or. istep == nsteps) call write_row()
  end do
  close(u)

  call write_profile(trim(inp%out_prefix)//'_profile.csv', rod)
  call audit(resid, s_tot, bound)
  print '(a,es10.3)', 'final time [s] : ', time
  print '(a)',        'energy audit (R = dE - (Q_gen - Q_loss)):'
  print '(a,es12.4)', '  |R| [J]                 : ', abs(resid)
  print '(a,es12.4)', '  S [J]                   : ', s_tot
  print '(a,es12.4)', '  rho = |R|/(eps*S)       : ', abs(resid) / (eps * s_tot)
  print '(a,es12.4)', '  bound 10(N+n) eps S [J] : ', bound
  print '(a,a)',      '  result                  : ', merge('PASS', 'FAIL', abs(resid) <= bound)
  print '(a,es12.4)', '  |R|/S_phys (informational only) : ', abs(resid) / max(s_phys, tiny(1.0_dp))

contains

  subroutine kadd(sum_, comp, x)
    real(dp), intent(inout) :: sum_, comp
    real(dp), intent(in) :: x
    real(dp) :: y, t
    y = x - comp
    t = sum_ + y
    comp = (t - sum_) - y
    sum_ = t
  end subroutine kadd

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

  !> Energy-audit residual, scale and acceptance bound for the run so far.
  subroutine audit(r, s, bnd)
    real(dp), intent(out) :: r, s, bnd
    de = ksum(rod%cap * (rod%t - t0))
    s_phys = max(abs(de), abs(q_gen), abs(q_loss))
    s = max(s_fp, s_phys)
    r = de - (q_gen - q_loss)
    bnd = c_energy * real(nstep_done + rod%n, dp) * eps * s
  end subroutine audit

  subroutine write_row()
    real(dp) :: r, sc, bd
    call audit(r, sc, bd)
    write(u, '(es15.7e3,5(",",es23.15e3))') time, rod%t(1), rod_surface_temperature(rod), &
      de, q_loss, r
  end subroutine write_row

end program main
