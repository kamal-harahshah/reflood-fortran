!> Numeric kind parameters shared by the whole code.
module kinds
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  private
  !> Double precision real kind (64 bit).
  integer, parameter, public :: dp = real64
end module kinds
