!=======================================================================
! validate.f90 -- checks every generator and the emulated arithmetic
!                 against the code it is supposed to reproduce
!
!  1. xoshiro256** == gfortran RANDOM_NUMBER, bit for bit (REAL*4, REAL*8)
!  2. RAND() emulation == gfortran RAND() intrinsic, bit for bit
!  3. RANDM (int64)  == course example3.f subroutine (32-bit overflow)
!  4. RANDU (int64)  == randu.pdf function, incl. its printed triplets
!  5. MINSTD          == Park & Miller's published check value
!  6. Halton          == first points (1/2,1/3), (1/4,2/3), (3/4,1/9)
!  7. rnd(v,24)       == conversion to REAL*4, for random doubles
! Compile with -fwrapv (the course generators rely on 32-bit wrap-around).
!=======================================================================
program validate
  use, intrinsic :: iso_fortran_env, only: int32, int64, real32, real64
  use rngs
  use fpemul
  implicit none
  integer :: nfail = 0

  call check_rannum()
  call check_rand()
  call check_randm()
  call check_randu()
  call check_minstd()
  call check_halton()
  call check_rnd()
  if (nfail == 0) then
     write(*,'(a)') 'ALL VALIDATION CHECKS PASSED'
  else
     write(*,'(a,i0,a)') 'VALIDATION: ', nfail, ' check(s) FAILED'
     stop 1
  end if

contains

  subroutine report(name, bad, n)
    character(*), intent(in) :: name
    integer(int64), intent(in) :: bad, n
    if (bad == 0) then
       write(*,'(a,a,i0,a)') '[pass] ', name, n, ' values identical'
    else
       write(*,'(a,a,i0,a,i0)') '[FAIL] ', name, bad, ' mismatches out of ', n
       nfail = nfail + 1
    end if
  end subroutine report

  ! 1 ---------------------------------------------------------------
  subroutine check_rannum()
    integer :: n, i
    integer(int32), allocatable :: put(:)
    type(xoshiro_t) :: st
    real(real32) :: a4
    real(real64) :: a8
    integer(int64) :: j, bad4, bad8
    integer(int64), parameter :: NT = 10000000_int64
    call random_seed(size=n)
    if (n /= 8) then
       write(*,'(a,i0)') '[FAIL] RANDOM_SEED size is not 8: ', n
       nfail = nfail + 1
       return
    end if
    allocate(put(n))
    put = [(int(1103515245_int64*i + 12345_int64, int32), i = 1, n)]
    call random_seed(put=put)
    call xo_from_gfortran_put(st, put)
    bad4 = 0
    do j = 1, NT
       call random_number(a4)
       if (a4 /= u24(xo_next(st))) bad4 = bad4 + 1
    end do
    bad8 = 0
    do j = 1, NT
       call random_number(a8)
       if (a8 /= u53(xo_next(st))) bad8 = bad8 + 1
    end do
    call report('xoshiro256** vs RANDOM_NUMBER REAL*4: ', bad4, NT)
    call report('xoshiro256** vs RANDOM_NUMBER REAL*8: ', bad8, NT)
  end subroutine check_rannum

  ! 2 ---------------------------------------------------------------
  subroutine check_rand()
    integer(int64) :: k, j, bad
    integer(int64), parameter :: NT = 20000000_int64
    real(real32) :: r
    call srand(77977)                      ! example4.f
    k = 77977_int64
    bad = 0
    do j = 1, NT
       r = rand()
       call minstd_step(k)
       if (r /= rand_out(k)) bad = bad + 1
    end do
    call report('RAND() emulation vs intrinsic RAND(): ', bad, NT)
  end subroutine check_rand

  ! 3 ---------------------------------------------------------------
  subroutine randm_course(ix, rn1)            ! example3.f, verbatim logic
    integer(int32), intent(inout) :: ix
    real(real32), intent(out) :: rn1
    integer(int32) :: iy
    iy = ix*6539
    if (iy < 0) iy = iy + 2147483647 + 1
    rn1 = real(iy, real32)
    rn1 = rn1*.4656613E-9
    ix = iy
  end subroutine randm_course

  subroutine check_randm()
    integer(int32) :: ix
    integer(int64) :: k, j, bad, seeds(2)
    integer :: s
    real(real32) :: rn
    integer(int64), parameter :: NT = 20000000_int64
    seeds = [77777_int64, 65536_int64]
    do s = 1, 2
       ix = int(seeds(s), int32); k = seeds(s); bad = 0
       do j = 1, NT
          call randm_course(ix, rn)
          call randm_step(k)
          if (int(ix, int64) /= k .or. rn /= randm_out_sp(k)) bad = bad + 1
       end do
       call report('RANDM int64 vs example3.f (seed '//trim(itoa(seeds(s)))//'): ', bad, NT)
    end do
  end subroutine check_randm

  ! 4 ---------------------------------------------------------------
  function randu_course(iseed) result(r)       ! randu.pdf, verbatim logic
    integer(int32), intent(inout) :: iseed
    real(real32) :: r
    integer(int32), parameter :: IMAX = 2147483647
    real(real32), parameter :: XMAX_INV = 1./IMAX
    iseed = iseed * 65539
    if (iseed < 0) iseed = iseed + IMAX + 1
    r = iseed * XMAX_INV
  end function randu_course

  subroutine check_randu()
    integer(int32) :: is
    integer(int64) :: k, j, bad
    real(real32) :: r, x(3)
    real(real64) :: tri(3)
    integer :: i
    integer(int64), parameter :: NT = 20000000_int64
    is = 314159; k = 314159_int64; bad = 0
    do j = 1, NT
       r = randu_course(is)
       call randu_step(k)
       if (int(is, int64) /= k .or. r /= randu_out_sp(k)) bad = bad + 1
    end do
    call report('RANDU int64 vs randu.pdf (seed 314159): ', bad, NT)
    ! randu.pdf prints the first three triplets from seed 314159
    k = 314159_int64
    write(*,'(a)') '       randu.pdf triplets (x, y, z, 9x-6y+z) from seed 314159:'
    do i = 1, 3
       do j = 1, 3
          call randu_step(k)
          tri(j) = real(k, real64) / 2147483648.0d0
          x(j) = real(tri(j), real32)
       end do
       write(*,'(7x,3f9.5,f10.5)') x, 9*tri(1) - 6*tri(2) + tri(3)
    end do
  end subroutine check_randu

  ! 5 ---------------------------------------------------------------
  subroutine check_minstd()
    integer(int64) :: k, j
    k = 1_int64
    do j = 1, 10000
       call minstd_step(k)
    end do
    if (k == 1043618065_int64) then
       write(*,'(a)') '[pass] MINSTD: x_10000 = 1043618065 (Park & Miller 1988 check value)'
    else
       write(*,'(a,i0)') '[FAIL] MINSTD x_10000 = ', k
       nfail = nfail + 1
    end if
  end subroutine check_minstd

  ! 6 ---------------------------------------------------------------
  subroutine check_halton()
    type(halton_t) :: h
    real(real64) :: x(3), y(3)
    integer :: i
    do i = 1, 3
       call halton_next(h, x(i), y(i))
    end do
    if (all(abs(x - [0.5d0, 0.25d0, 0.75d0]) < 1d-15) .and. &
        all(abs(y - [1d0/3d0, 2d0/3d0, 1d0/9d0]) < 1d-15)) then
       write(*,'(a)') '[pass] Halton (2,3): first points (1/2,1/3), (1/4,2/3), (3/4,1/9)'
    else
       write(*,'(a,6f10.6)') '[FAIL] Halton first points ', x, y
       nfail = nfail + 1
    end if
  end subroutine check_halton

  ! 7 ---------------------------------------------------------------
  subroutine check_rnd()
    type(xoshiro_t) :: st
    integer(int64) :: j, bad
    real(real64) :: v
    integer(int64), parameter :: NT = 20000000_int64
    call xo_seed(st, 7_int64)
    bad = 0
    do j = 1, NT
       v = u53(xo_next(st)) * 2.0d0**(int(mod(j, 60_int64)) - 30)
       if (rnd(v, 24) /= real(real(v, real32), real64)) bad = bad + 1
    end do
    call report('rnd(v,24) vs REAL*4 conversion: ', bad, NT)
  end subroutine check_rnd

  function itoa(i) result(s)
    integer(int64), intent(in) :: i
    character(len=24) :: s
    write(s,'(i0)') i
  end function itoa

end program validate
