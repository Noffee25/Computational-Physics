!=======================================================================
! rng_class.f90 -- use the ORIGINAL class generator RANDM (linked from
! class/fermi_RANDM.f, verbatim) for everything, including the driver.
! The LCG IX <- 6539*IX mod 2^31 has period <= 2^29 (~5.4e8 numbers).
!=======================================================================
subroutine rng_seed(seed)
  implicit none
  integer, intent(in) :: seed
  integer :: ix
  common ix
  ix = seed
end subroutine rng_seed

function urand() result(u)
  implicit none
  double precision :: u
  real :: r
  call RANDM(r)
  u = dble(r)
end function urand

function rng_raw64() result(r)
  use iso_fortran_env, only: int64
  implicit none
  integer(int64) :: r
  integer :: ix
  real :: x
  common ix
  call RANDM(x)
  r = int(ix, int64)
end function rng_raw64

subroutine rng_name(name)
  character(len=*), intent(out) :: name
  name = 'class RANDM (LCG 6539, mod 2^31)'
end subroutine rng_name
