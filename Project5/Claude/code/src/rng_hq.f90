!=======================================================================
! rng_hq.f90 -- high-quality random numbers for production runs.
!
! xoshiro256** (Blackman & Vigna 2018, period 2^256-1) seeded via
! splitmix64. It provides a drop-in replacement for the class routine
! RANDM(RN1) (same interface, so the unmodified class routines ENERGY,
! ELOSS and EULER transparently use it), plus a double-precision
! URAND() for the driver.  Compile with -fwrapv (wrap-around integer
! multiplication modulo 2^64 is required).
!=======================================================================
module xoshiro
  use iso_fortran_env, only: int64
  implicit none
  integer(int64), save :: st(4) = [1_int64, 2_int64, 3_int64, 4_int64]
  integer(int64), parameter :: SM1 = -7046029254386353131_int64  ! 0x9E3779B97F4A7C15
  integer(int64), parameter :: SM2 = -4658895280553007687_int64  ! 0xBF58476D1CE4E5B9
  integer(int64), parameter :: SM3 = -7723592293110705685_int64  ! 0x94D049BB133111EB
contains
  function splitmix64(x) result(z)
    integer(int64), intent(inout) :: x
    integer(int64) :: z
    x = x + SM1
    z = x
    z = ieor(z, ishft(z, -30)) * SM2
    z = ieor(z, ishft(z, -27)) * SM3
    z = ieor(z, ishft(z, -31))
  end function splitmix64

  function next64() result(r)
    integer(int64) :: r, t
    r = ishftc(st(2) * 5_int64, 7) * 9_int64
    t = ishft(st(2), 17)
    st(3) = ieor(st(3), st(1))
    st(4) = ieor(st(4), st(2))
    st(2) = ieor(st(2), st(3))
    st(1) = ieor(st(1), st(4))
    st(3) = ieor(st(3), t)
    st(4) = ishftc(st(4), 45)
  end function next64
end module xoshiro

!-----------------------------------------------------------------------
subroutine rng_seed(seed)
  use xoshiro
  implicit none
  integer, intent(in) :: seed
  integer(int64) :: x
  integer :: i
  x = int(seed, int64)
  do i = 1, 4
    st(i) = splitmix64(x)
  end do
end subroutine rng_seed

!-----------------------------------------------------------------------
! Same interface as the class RANDM: returns a REAL in (0,1).
! 23-bit resolution; the top is kept below 1-2e-6 because the class ELOSS
! evaluates ACOS(SQRT(x)) with x = RN1*(1+O(10 ulp)) in single precision,
! which would give NaN if RN1 were within ~1e-6 of 1.
subroutine RANDM(RN1)
  use xoshiro
  implicit none
  real, intent(out) :: RN1
  RN1 = real((real(ishft(next64(), -41), kind=8) + 0.5d0) / (8388608.0d0 + 16.0d0))
end subroutine RANDM

!-----------------------------------------------------------------------
! Double-precision uniform deviate in the open interval (0,1).
function urand() result(u)
  use xoshiro
  implicit none
  double precision :: u
  u = (real(ishft(next64(), -12), kind=8) + 0.5d0) * 2.0d0**(-52)   ! max 1-2^-53 < 1
end function urand

!-----------------------------------------------------------------------
! Diagnostic: raw 64-bit output (used by the unit test vs. reference C).
function rng_raw64() result(r)
  use xoshiro
  implicit none
  integer(int64) :: r
  r = next64()
end function rng_raw64

!-----------------------------------------------------------------------
subroutine rng_name(name)
  character(len=*), intent(out) :: name
  name = 'xoshiro256** (splitmix64-seeded)'
end subroutine rng_name
