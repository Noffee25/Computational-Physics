!=======================================================================
! fpemul.f90 -- emulation of binary floating point with a p-bit
!               significand (round to nearest, ties to even)
!
! rnd(v, p) rounds a non-negative double v to p significant bits.  For
! p <= 24 the products, sums and square roots needed here are computed
! exactly (or, for sqrt, with enough guard bits: 53 >= 2p+2) in double
! precision and then rounded once, so the emulated arithmetic is the
! correctly rounded IEEE-style arithmetic of a p-bit format.  With p=24
! it reproduces REAL*4 bit for bit (checked in validate.f90).
!
! The "hit test" kernels below evaluate the two programmatic questions
! of the class slide in p-bit arithmetic:
!     slide test :  y  (<= or <)  g(x) = sqrt(1 - x*x)
!     radius test:  x*x + y*y  (<= or <)  1
! each "unfused" (every operation rounded, as gfortran -O0 compiles it)
! or "fused" (1 - x*x and x*x + (y*y) evaluated as one FMA, as gfortran
! -O2 compiles it on Apple silicon: fmsub / fmadd).
!=======================================================================
module fpemul
  use, intrinsic :: iso_fortran_env, only: int64, real64
  implicit none
  private
  public :: rnd, g_slide, s_radius

contains

  elemental function rnd(v, p) result(r)
    real(real64), intent(in) :: v
    integer,      intent(in) :: p
    real(real64) :: r, m, f
    integer :: e
    if (v == 0.0d0) then
       r = 0.0d0
       return
    end if
    e = exponent(v)                    ! v = fraction(v) * 2**e,  fraction in [1/2,1)
    m = scale(fraction(v), p)          ! exact, in [2^(p-1), 2^p)
    f = aint(m)
    if (m - f > 0.5d0) then
       f = f + 1.0d0
    else if (m - f == 0.5d0) then
       if (mod(f, 2.0d0) == 1.0d0) f = f + 1.0d0
    end if
    r = scale(f, e - p)
  end function rnd

  ! boundary g(x) of the slide test in p-bit arithmetic
  elemental function g_slide(x, p, fused) result(g)
    real(real64), intent(in) :: x
    integer,      intent(in) :: p
    logical,      intent(in) :: fused
    real(real64) :: g, u
    if (fused) then
       u = rnd(1.0d0 - x*x, p)                 ! fmsub: one rounding
    else
       u = rnd(1.0d0 - rnd(x*x, p), p)         ! fmul then fsub
    end if
    g = rnd(sqrt(u), p)                        ! fsqrt (correctly rounded)
  end function g_slide

  ! left-hand side x*x + y*y of the radius test in p-bit arithmetic
  elemental function s_radius(x, y, p, fused) result(s)
    real(real64), intent(in) :: x, y
    integer,      intent(in) :: p
    logical,      intent(in) :: fused
    real(real64) :: s
    if (fused) then
       s = rnd(x*x + rnd(y*y, p), p)           ! fmul y*y, then fmadd x*x+.
    else
       s = rnd(rnd(x*x, p) + rnd(y*y, p), p)   ! fmul, fmul, fadd
    end if
  end function s_radius

end module fpemul
