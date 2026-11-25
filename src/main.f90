!> V1 driver: 1D transient conduction in a slab/rod. Usage: reflood [input_file]
program main
  use kinds, only: dp
  use conduction
  use io
  use energy_audit
  implicit none

  type(input_t) :: inp
  type(rod_t)   :: rod
  character(len=256) :: infile
  integer  :: nsteps, istep, u
  real(dp) :: time, loss, dtmax, dtmono
  ! Energy audit: definitions and the frozen bound live in module energy_audit.
  real(dp), parameter :: eps = epsilon(1.0_dp)
  type(audit_t) :: aud
  real(dp) :: resid, s_tot, bound, ratio, ldt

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
  dtmono = rod_max_monotone_dt(rod, inp%theta)
  if (inp%dt > dtmono) then
    print '(a,es10.3,a)', 'WARNING: dt exceeds the non-oscillation limit ', dtmono, &
      ' (stable, but the solution may oscillate or go non-monotone)'
  end if

  call input_validate(inp, nsteps)
  call audit_start(aud, rod, inp%theta)
  time = 0.0_dp

  open(newunit=u, file=trim(inp%out_prefix)//'_history.csv', status='replace', &
       action='write', iostat=istep)
  if (istep /= 0) error stop 'cannot open history file (does the output directory exist?)'
  write(u, '(a)') 'time_s,T_first_cell_K,T_surface_K,stored_dE_J,cum_loss_J,balance_residual_J'
  call write_row()

  do istep = 1, nsteps
    call rod_step(rod, inp%dt, inp%theta, loss)
    call audit_step(aud, rod, inp%dt, loss)
    time = real(istep, dp) * inp%dt
    if (mod(istep, max(inp%output_every, 1)) == 0 .or. istep == nsteps) call write_row()
  end do
  close(u)

  call write_profile(trim(inp%out_prefix)//'_profile.csv', rod)
  call audit_result(aud, rod, resid, s_tot, bound, ratio)
  ldt = audit_lambda_dt(aud, rod)
  print '(a,es10.3)', 'final time [s] : ', time
  print '(a)',        'energy audit (R = dE - (Q_gen - Q_loss)):'
  print '(a,es12.4)', '  |R| [J]                 : ', abs(resid)
  print '(a,es12.4)', '  S [J]                   : ', s_tot
  print '(a,es12.4)', '  rho = |R|/(eps*S)       : ', abs(resid) / (eps * s_tot)
  print '(a,es12.4)', '  L = lambda_G*dt         : ', ldt
  print '(a,es12.4)', '  frozen bound [J]        : ', bound
  print '(a,es12.4)', '  ratio |R|/bound         : ', ratio
  print '(a,a)',      '  result                  : ', merge('PASS', 'FAIL', ratio <= 1.0_dp)

contains

  subroutine write_row()
    real(dp) :: r, sc, bd, rt, de
    call audit_result(aud, rod, r, sc, bd, rt)
    de = ksum(rod%cap * (rod%t - aud%t0))
    write(u, '(es15.7e3,5(",",es23.15e3))') time, rod%t(1), rod_surface_temperature(rod), &
      de, aud%q_loss, r
  end subroutine write_row

end program main
