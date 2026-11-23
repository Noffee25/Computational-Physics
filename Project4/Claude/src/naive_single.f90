!=======================================================================
! naive_single.f90 -- "use single precision variables only":
!                     what happens to the BOOKKEEPING at very large N
!
! One stream of REAL*4 darts from the RANDOM_NUMBER intrinsic and the
! class-slide question y <= sqrt(1-x*x).  The same hits are accumulated
! in six different ways:
!   A  REAL*4 counters            nhit = nhit + 1.0, ntry = ntry + 1.0
!   B  INTEGER*4 hit counter      (32-bit two's complement wrap-around)
!   C  REAL*4 running mean        pi = pi + (4*hit - pi)/n
!   D  INTEGER*8 counters, REAL*4 division   4.0*real(nhit)/real(n)
!   E  Kahan-compensated REAL*4 counters (still single precision only)
!   F  INTEGER*8 counters, REAL*8 division   (the reference)
! The trial index is INTEGER*8 in every case (an INTEGER*4 DO index
! cannot exceed 2^31-1 = 2.1e9).
!
! usage: naive_single <Nmax>     (writes data/naive_single.dat)
! Compile with -ffp-contract=off -fwrapv.
!=======================================================================
program naive_single
  use, intrinsic :: iso_fortran_env, only: int32, int64, real32, real64
  implicit none
  real(real64), parameter :: PI = 3.14159265358979323846d0
  integer, parameter :: CH = 1048576
  character(len=24) :: arg
  integer(int64) :: nmax, n, nhit8, next_cp, j, i0
  integer(int32) :: nhit4
  real(real32) :: x(CH), y(CH), g
  real(real32) :: hitA, tryA, piC, sh, ch_, st, ct, yk, tk
  real(real64) :: cps(2000)
  integer :: u, ncp, icp, i, hit
  integer, allocatable :: put(:)

  call get_command_argument(1, arg); read(arg,*) nmax

  ! fixed seed for reproducibility
  call random_seed(size=i)
  allocate(put(i))
  put = [(1013904223 + 1664525*i, i = 1, size(put))]
  call random_seed(put=put)

  ! checkpoints: 40 per decade plus the interesting thresholds
  ncp = 0
  do j = 0, 400
     if (10.0d0**(j/40.0d0) > real(nmax, real64)) exit
     ncp = ncp + 1; cps(ncp) = anint(10.0d0**(j/40.0d0))
  end do
  cps(ncp+1:ncp+12) = [16777216d0, 16777217d0, 2.0d7, 2.1d7, 2.2d7, 2.5d7, &
                       2.6d7, 3.0d7, 2.73d9, 2.74d9, 2.75d9, real(nmax, real64)]
  ncp = ncp + 12
  call sort(cps(1:ncp))

  open(newunit=u, file='data/naive_single.dat', status='replace')
  write(u,'(a)') '# N  A:REAL4-counters  B:INT4-hits  C:REAL4-running-mean  D:INT8+REAL4-div  E:Kahan-REAL4  F:INT8+REAL8'
  write(u,'(a)') '# (values are the pi estimates; tryA and hitA are the REAL*4 counters of A)'

  hitA = 0; tryA = 0; nhit4 = 0; nhit8 = 0; piC = 0
  sh = 0; ch_ = 0; st = 0; ct = 0
  n = 0; icp = 1
  do while (icp <= ncp .and. cps(icp) < 1.0d0)
     icp = icp + 1
  end do
  next_cp = nint(cps(icp), int64)
  outer: do
     call random_number(x)
     call random_number(y)
     i0 = n
     do i = 1, CH
        n = i0 + i
        g = sqrt(1.0_real32 - x(i)*x(i))
        hit = merge(1, 0, y(i) <= g)
        ! A: single precision counters
        tryA = tryA + 1.0_real32
        if (hit == 1) hitA = hitA + 1.0_real32
        ! B: 32-bit integer hits (wraps at 2^31)
        nhit4 = nhit4 + hit
        ! C: single precision running mean
        piC = piC + (4.0_real32*real(hit, real32) - piC) / real(n, real32)
        ! E: Kahan compensated single precision counters
        yk = real(hit, real32) - ch_; tk = sh + yk; ch_ = (tk - sh) - yk; sh = tk
        yk = 1.0_real32 - ct;         tk = st + yk; ct = (tk - st) - yk; st = tk
        ! D, F: 64-bit integer counter
        nhit8 = nhit8 + hit
        if (n == next_cp) then
           write(u,'(i14,6(1x,f17.12),2(1x,es14.7))') n, 4.0_real32*hitA/tryA, &
                4.0d0*real(nhit4, real64)/real(n, real64), piC, &
                4.0_real32*real(nhit8, real32)/real(n, real32), &
                4.0_real32*(sh - ch_)/(st - ct), 4.0d0*real(nhit8, real64)/real(n, real64), &
                tryA, hitA
           do while (icp <= ncp)
              icp = icp + 1
              if (icp > ncp) exit outer
              if (nint(cps(icp), int64) > n) exit
           end do
           next_cp = nint(cps(icp), int64)
        end if
     end do
     if (n >= nmax) exit
  end do outer
  close(u)
  write(*,'(a,i0,a)') 'naive_single: ', n, ' trials done'

contains

  subroutine sort(a)
    real(real64), intent(inout) :: a(:)
    integer :: i, j
    real(real64) :: t
    do i = 2, size(a)
       t = a(i); j = i - 1
       do while (j >= 1)
          if (a(j) <= t) exit
          a(j+1) = a(j); j = j - 1
       end do
       a(j+1) = t
    end do
  end subroutine sort

end program naive_single
