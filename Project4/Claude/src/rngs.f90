!=======================================================================
! rngs.f90 -- random number generators used in Project 4
!
! Every generator is implemented with explicit 64-bit integer arithmetic
! so that it is exact and portable.  validate.f90 checks each one
! against the original code it imitates.
!
!   xoshiro256**  the algorithm behind gfortran's RANDOM_NUMBER (GCC>=9)
!                 real(4) output = top 24 bits * 2^-24   (grid 2^-24)
!                 real(8) output = top 53 bits * 2^-53   (grid 2^-53)
!                 exactly as libgfortran converts them.
!   RANDM         course generator (example3.f): k <- 6539 k  mod 2^31
!   RANDU         IBM RANDU (randu.pdf):          k <- 65539 k mod 2^31
!   MINSTD        Park & Miller:                  k <- 16807 k mod (2^31-1)
!   RAND          gfortran RAND() intrinsic = MINSTD, output truncated
!                 to 22 bits: ((k-1) AND NOT 511) * 2^-31
!   MCNP5         LANL MCNP5 (LA-UR-04-8817): k <- 5^19 k + 1 mod 2^63
!   Halton        quasi-random (base 2, base 3) radical inverses
!
! Compile with -fwrapv: xoshiro256** and MCNP5 rely on wrap-around
! (mod 2^64) integer multiplication.
!=======================================================================
module rngs
  use, intrinsic :: iso_fortran_env, only: int32, int64, real32, real64
  implicit none
  private

  ! ---- xoshiro256** / SplitMix64 ------------------------------------
  public :: xoshiro_t, splitmix64, xo_seed, xo_next, xo_jump
  public :: xo_from_gfortran_put, u24, u53
  ! ---- linear congruential generators ------------------------------
  public :: randm_step, randu_step, minstd_step, mcnp5_step
  public :: rand_out, randm_out_sp, randu_out_sp
  ! ---- quasi-random ---------------------------------------------------
  public :: halton_t, halton_next

  type :: xoshiro_t
     integer(int64) :: s(0:3) = 0_int64
  end type xoshiro_t

  ! 0x9E3779B97F4A7C15, 0xBF58476D1CE4E5B9, 0x94D049BB133111EB
  integer(int64), parameter :: GOLDEN = -7046029254386353131_int64
  integer(int64), parameter :: SM_M1  = -4658895280553007687_int64
  integer(int64), parameter :: SM_M2  = -7723592293110705685_int64
  ! xoshiro256** jump polynomial (advances the state by 2^128 steps)
  integer(int64), parameter :: JUMPC(0:3) = [ 1733541517147835066_int64, &
       -3051731464161248980_int64, -6244198995065845334_int64,  4155657270789760540_int64 ]
  ! libgfortran's seed scrambling keys (random.c, xor_keys[])
  integer(int64), parameter :: XKEYS(0:3) = [ -4824380571461165239_int64, &
       -3143405005619208392_int64, -4949652464462711484_int64,  1245905266060733753_int64 ]

  integer(int64), parameter :: M31 = 2147483647_int64        ! 2^31 - 1 (mask / modulus)
  integer(int64), parameter :: M63 = huge(1_int64)             ! 2^63 - 1 (mask)
  integer(int64), parameter :: MCNP_G = 19073486328125_int64   ! 5^19

  real(real32), parameter :: TWO_M24 = 5.9604644775390625e-8_real32     ! 2^-24
  real(real64), parameter :: TWO_M53 = 1.1102230246251565404d-16        ! 2^-53

  ! ---- Halton sequence state (fixed-width reversed digits) ------------
  integer, parameter :: H2D = 44                 ! base-2 digits (i < 2^44)
  integer, parameter :: H3D = 27                 ! base-3 digits (i < 3^27)
  integer :: hj_
  ! digit weights of the reversed integers, b^(D-1-j) (compile-time constants)
  integer(int64), parameter :: W2(0:H2D-1) = [(2_int64**(H2D-1-hj_), hj_ = 0, H2D-1)]
  integer(int64), parameter :: W3(0:H3D-1) = [(3_int64**(H3D-1-hj_), hj_ = 0, H3D-1)]
  type :: halton_t
     integer(int64) :: i = 0_int64
     integer        :: d2(0:H2D-1) = 0, d3(0:H3D-1) = 0
     integer(int64) :: r2 = 0_int64, r3 = 0_int64   ! digit-reversed integers
  end type halton_t

contains

  ! ===================================================================
  !  SplitMix64 (Vigna): used only to turn a seed into a 256-bit state
  ! ===================================================================
  function splitmix64(x) result(z)
    integer(int64), intent(inout) :: x
    integer(int64) :: z
    x = x + GOLDEN
    z = x
    z = ieor(z, shiftr(z, 30)) * SM_M1
    z = ieor(z, shiftr(z, 27)) * SM_M2
    z = ieor(z, shiftr(z, 31))
  end function splitmix64

  subroutine xo_seed(st, seed)
    type(xoshiro_t), intent(out) :: st
    integer(int64),  intent(in)  :: seed
    integer(int64) :: x
    integer :: i
    x = seed
    do i = 0, 3
       st%s(i) = splitmix64(x)
    end do
  end subroutine xo_seed

  ! Same state that libgfortran builds from RANDOM_SEED(PUT=put) with an
  ! 8-element default-integer array (GCC >= 9): the 32-bit words are read
  ! in reverse order, packed little-endian into four 64-bit words, and
  ! XORed with xor_keys[].  The master thread then starts from this state.
  subroutine xo_from_gfortran_put(st, put)
    type(xoshiro_t), intent(out) :: st
    integer(int32),  intent(in)  :: put(8)
    integer :: j
    integer(int64) :: lo, hi
    do j = 0, 3
       lo = iand(int(put(8 - 2*j), int64), 4294967295_int64)
       hi = iand(int(put(7 - 2*j), int64), 4294967295_int64)
       st%s(j) = ieor(ior(lo, shiftl(hi, 32)), XKEYS(j))
    end do
  end subroutine xo_from_gfortran_put

  ! xoshiro256** (Blackman & Vigna 2018): one 64-bit output
  function xo_next(st) result(r)
    type(xoshiro_t), intent(inout) :: st
    integer(int64) :: r, t
    r = ishftc(st%s(1) * 5_int64, 7) * 9_int64
    t = shiftl(st%s(1), 17)
    st%s(2) = ieor(st%s(2), st%s(0))
    st%s(3) = ieor(st%s(3), st%s(1))
    st%s(1) = ieor(st%s(1), st%s(2))
    st%s(0) = ieor(st%s(0), st%s(3))
    st%s(2) = ieor(st%s(2), t)
    st%s(3) = ishftc(st%s(3), 45)
  end function xo_next

  ! advance by 2^128 outputs (non-overlapping parallel streams)
  subroutine xo_jump(st)
    type(xoshiro_t), intent(inout) :: st
    integer(int64) :: a(0:3), r
    integer :: i, b
    a = 0_int64
    do i = 0, 3
       do b = 0, 63
          if (btest(JUMPC(i), b)) a = ieor(a, st%s)
          r = xo_next(st)
       end do
    end do
    st%s = a
  end subroutine xo_jump

  ! libgfortran conversions (random.c: rnumber_4 / rnumber_8)
  elemental function u24(r) result(x)
    integer(int64), intent(in) :: r
    real(real32) :: x
    x = real(shiftr(r, 40), real32) * TWO_M24
  end function u24

  elemental function u53(r) result(x)
    integer(int64), intent(in) :: r
    real(real64) :: x
    x = real(shiftr(r, 11), real64) * TWO_M53
  end function u53

  ! ===================================================================
  !  Linear congruential generators (state held in int64, exact)
  ! ===================================================================
  elemental subroutine randm_step(k)          ! example3.f: IY = IX*6539 (mod 2^31)
    integer(int64), intent(inout) :: k
    k = iand(6539_int64 * k, M31)
  end subroutine randm_step

  elemental subroutine randu_step(k)          ! randu.pdf: iseed*65539 (mod 2^31)
    integer(int64), intent(inout) :: k
    k = iand(65539_int64 * k, M31)
  end subroutine randu_step

  elemental subroutine minstd_step(k)         ! Park-Miller "minimal standard"
    integer(int64), intent(inout) :: k
    k = mod(16807_int64 * k, M31)
  end subroutine minstd_step

  elemental subroutine mcnp5_step(k)          ! MCNP5: 5^19 k + 1 (mod 2^63)
    integer(int64), intent(inout) :: k
    k = iand(MCNP_G * k + 1_int64, M63)
  end subroutine mcnp5_step

  ! gfortran RAND(): libgfortran rand.c, ((irand-1) & ~511) * 0x1p-31
  elemental function rand_out(k) result(x)
    integer(int64), intent(in) :: k            ! MINSTD state after the step
    real(real32) :: x
    x = real(iand(k - 1_int64, not(511_int64)), real32) * 4.656612873077392578e-10_real32
  end function rand_out

  ! Single-precision outputs exactly as the course codes compute them:
  ! example3.f: RN1=IY ; RN1=RN1*.4656613E-9   (REAL*4 throughout)
  elemental function randm_out_sp(k) result(x)
    integer(int64), intent(in) :: k
    real(real32) :: x
    x = real(k, real32) * 0.4656613e-9_real32
  end function randm_out_sp

  ! randu.pdf: randu = iseed * XMAX_INV, XMAX_INV = 1./IMAX (REAL*4)
  elemental function randu_out_sp(k) result(x)
    integer(int64), intent(in) :: k
    real(real32) :: x
    real(real32), parameter :: XMAX_INV = 1.0_real32 / real(2147483647_int64, real32)
    x = real(k, real32) * XMAX_INV
  end function randu_out_sp

  ! ===================================================================
  !  Halton points (x, y) = (phi_2(i), phi_3(i)), i = 1, 2, ...
  !  The digit-reversed integers are updated incrementally (amortized
  !  O(1) per point); x = r2 / 2^H2D and y = r3 / 3^H3D are each a
  !  single rounding of an exact rational.
  ! ===================================================================
  subroutine halton_next(h, x, y)
    type(halton_t), intent(inout) :: h
    real(real64),   intent(out)   :: x, y
    integer :: j
    h%i = h%i + 1_int64
    j = 0                                        ! base 2: add one with carry
    do
       h%d2(j) = h%d2(j) + 1
       h%r2 = h%r2 + W2(j)
       if (h%d2(j) < 2) exit
       h%d2(j) = 0
       h%r2 = h%r2 - 2_int64 * W2(j)
       j = j + 1
    end do
    j = 0                                        ! base 3
    do
       h%d3(j) = h%d3(j) + 1
       h%r3 = h%r3 + W3(j)
       if (h%d3(j) < 3) exit
       h%d3(j) = 0
       h%r3 = h%r3 - 3_int64 * W3(j)
       j = j + 1
    end do
    x = real(h%r2, real64) / (2.0d0 * real(W2(0), real64))
    y = real(h%r3, real64) / (3.0d0 * real(W3(0), real64))
  end subroutine halton_next

end module rngs
