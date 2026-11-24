!> Minimal "Hello, World!" program used to verify the toolchain.
program main
  use kinds, only: dp
  implicit none

  real(dp) :: eps

  eps = epsilon(1.0_dp)
  print '(a)', 'Reflood solver: toolchain check'
  print '(a)', 'Hello, World!'
  print '(a,es12.4)', 'Machine epsilon for real(dp) = ', eps
  print '(a,i0)',     'Decimal digits of real(dp)   = ', precision(1.0_dp)
end program main
