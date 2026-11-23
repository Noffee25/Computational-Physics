!=======================================================================
! mechanism.f90 -- why "y < g(x)" and "y <= g(x)" differ in REAL*4
!
! Writes, for a few consecutive grid abscissae x_k = k 2^-24, the exact
! boundary sqrt(1-x^2) and the REAL*4 value g(x) = sqrt(1.0-x*x), both
! in units of the grid step h = 2^-24 relative to a reference level.
! Where g(x) >= 1/2 the REAL*4 spacing equals h, so the rounded boundary
! always sits ON a grid value of y: that dart is a hit for '<=' and a
! miss for '<'.  Below 1/2 the spacing is h/2 and only about half of the
! rounded boundaries coincide with a grid value.
!
! output: data/mechanism.dat
!=======================================================================
program mechanism
  use, intrinsic :: iso_fortran_env, only: int64, real32, real64
  implicit none
  integer(int64) :: k, k0(2), lref
  integer :: w, u, j
  real(real32) :: x4, g4
  real(real64) :: x, ge, h
  h = 2.0d0**(-24)
  k0 = [nint(0.6d0/h, int64), nint(0.95d0/h, int64)]
  open(newunit=u, file='data/mechanism.dat', status='replace')
  write(u,'(a)') '# window  k  x  lref  (exact g)/h-lref  (REAL*4 g)/h-lref  on_grid'
  do w = 1, 2
     x = real(k0(w), real64)*h
     lref = floor(sqrt(1.0d0 - x*x)/h, int64)
     do j = 0, 9
        k = k0(w) + j
        x4 = real(k, real32) * 2.0_real32**(-24)
        x  = real(x4, real64)
        ge = sqrt(1.0d0 - x*x)
        g4 = sqrt(1.0_real32 - x4*x4)
        write(u,'(i2,1x,i9,1x,f18.15,1x,i9,2(1x,f12.6),1x,i2)') w, k, x, lref, &
             ge/h - real(lref, real64), real(g4, real64)/h - real(lref, real64), &
             merge(1, 0, real(g4, real64)/h == aint(real(g4, real64)/h))
     end do
  end do
  close(u)
end program mechanism
