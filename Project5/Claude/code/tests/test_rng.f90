! prints the first raw xoshiro256** outputs for seed 12345 (compare with tests/xoshiro_ref.py)
program test_rng
  use iso_fortran_env, only: int64
  implicit none
  interface
    function rng_raw64() result(r)
      import int64
      integer(int64) :: r
    end function
    function urand() result(u)
      double precision :: u
    end function
    subroutine rng_seed(s)
      integer, intent(in) :: s
    end subroutine
  end interface
  integer :: i
  real :: r
  double precision :: s1, s2, x
  call rng_seed(12345)
  do i = 1, 5
    write(*, '(i21)') rng_raw64()
  end do
  ! moments of urand and RANDM
  s1 = 0; s2 = 0
  do i = 1, 10000000
    x = urand(); s1 = s1 + x; s2 = s2 + x*x
  end do
  write(*, '(a,2f12.8)') 'urand mean, var*12: ', s1/1d7, (s2/1d7 - (s1/1d7)**2)*12
  s1 = 0; s2 = 0
  do i = 1, 10000000
    call RANDM(r); x = r; s1 = s1 + x; s2 = s2 + x*x
    if (r <= 0.0 .or. r >= 0.999999) stop 'RANDM out of range'
  end do
  write(*, '(a,2f12.8)') 'RANDM mean, var*12: ', s1/1d7, (s2/1d7 - (s1/1d7)**2)*12
end program
