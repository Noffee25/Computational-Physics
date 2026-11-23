!=======================================================================
! mc_paired.f90 -- very-large-N hit-or-miss Monte Carlo with PAIRED
!                  counters: every programmatic question is asked of the
!                  same random points, so differences between questions
!                  are measured with tiny (Poisson) noise.
!
! usage:  mc_paired 32 <nblocks> <blocksize> <seed>   single precision
!         mc_paired 64 <nblocks> <blocksize> <seed>   double precision
!         mc_paired check <nblocks> <blocksize> <seed> fast vs full kernel
!
! Random numbers: xoshiro256** (bit-identical to gfortran RANDOM_NUMBER,
! see validate.f90).  Block b uses the base stream advanced by b jumps of
! 2^128, so blocks are non-overlapping pieces of one stream and can be
! processed in any order by OpenMP threads.
!
! REAL*4 mode: x = k 2^-24, y = l 2^-24 (k,l = top 24 bits).  The exact
! answer "k^2 + l^2 <= 2^48" is counted for every point.  The eight
! floating-point questions
!     1 y <= g   2 y < g        g = sqrt(1-x*x), every op rounded
!     3 y <= gf  4 y < gf       gf: 1-x*x fused (one rounding)
!     5 s <= 1   6 s < 1        s = x*x + y*y, every op rounded
!     7 sf <= 1  8 sf < 1       sf = fma(x,x,y*y)
! can disagree with the exact answer only within |x^2+y^2-1| < 2^-21
! (rounding errors are below 2^-22.4), so they are evaluated only there:
! counter c_v = c_exact + (#v says in, exact out) - (#exact in, v out).
! The "check" mode evaluates all eight for every point and verifies that
! both kernels give identical counters.
!
! Compile with -ffp-contract=off (no silent FMA) and -fwrapv.
!=======================================================================
program mc_paired
  use, intrinsic :: iso_fortran_env, only: int64, real32, real64
  use omp_lib
  use rngs
  implicit none

  integer, parameter :: NV = 8, NC = 2*NV + 2       ! counters per block
  integer(int64), parameter :: TWO48 = 281474976710656_int64
  integer(int64), parameter :: THR   = 134217728_int64       ! 2^27 (units of 2^-48)
  real(real64),   parameter :: PI = 3.14159265358979323846d0
  real(real64),   parameter :: VAR1 = PI*(4.0d0 - PI)       ! N * Var(pi_hat)

  character(len=16) :: arg
  character(len=8)  :: mode
  integer(int64) :: nblocks, bsize, seed, b, done
  type(xoshiro_t), allocatable :: st(:)
  integer(int64), allocatable :: bc(:,:)
  real(real64) :: t0, t1

  call get_command_argument(1, mode)
  call get_command_argument(2, arg); read(arg,*) nblocks
  call get_command_argument(3, arg); read(arg,*) bsize
  call get_command_argument(4, arg); read(arg,*) seed

  ! ---- block start states: base stream, then successive 2^128 jumps ----
  allocate(st(0:nblocks-1))
  call xo_seed(st(0), seed)
  do b = 1, nblocks - 1
     st(b) = st(b-1)
     call xo_jump(st(b))
  end do

  select case (trim(mode))
  case ('32')
     call run32()
  case ('64')
     call run64()
  case ('check')
     call check()
  case default
     stop 'mode must be 32, 64 or check'
  end select

contains

  ! ====================================================================
  !  xoshiro256** step on scalar state (inlined by the compiler)
  ! ====================================================================
  pure subroutine step(s0, s1, s2, s3, r)
    integer(int64), intent(inout) :: s0, s1, s2, s3
    integer(int64), intent(out)   :: r
    integer(int64) :: t
    r  = ishftc(s1 * 5_int64, 7) * 9_int64
    t  = shiftl(s1, 17)
    s2 = ieor(s2, s0)
    s3 = ieor(s3, s1)
    s1 = ieor(s1, s2)
    s0 = ieor(s0, s3)
    s2 = ieor(s2, t)
    s3 = ishftc(s3, 45)
  end subroutine step

  ! all eight floating-point questions for one REAL*4 point
  pure subroutine questions(k, l, q)
    integer(int64), intent(in) :: k, l
    logical, intent(out) :: q(NV)
    real(real32) :: x, y, t, g, gf, s, sf, yy
    real(real64) :: xx
    x  = real(k, real32) * 2.0_real32**(-24)
    y  = real(l, real32) * 2.0_real32**(-24)
    t  = x*x                                   ! rounded
    g  = sqrt(1.0_real32 - t)                  ! rounded sub, rounded sqrt
    xx = real(k*k, real64) * 2.0d0**(-48)      ! exact x^2
    gf = sqrt(real(1.0d0 - xx, real32))        ! fused 1-x*x
    yy = y*y                                   ! rounded
    s  = t + yy                                ! rounded add
    sf = real(xx + real(yy, real64), real32)   ! fused x*x + (y*y)
    q(1) = y <= g ;  q(2) = y < g
    q(3) = y <= gf;  q(4) = y < gf
    q(5) = s <= 1.0_real32 ;  q(6) = s < 1.0_real32
    q(7) = sf <= 1.0_real32;  q(8) = sf < 1.0_real32
  end subroutine questions

  subroutine tally(ex, q, c)
    logical, intent(in) :: ex, q(NV)
    integer(int64), intent(inout) :: c(NC)
    integer :: v
    do v = 1, NV
       if (q(v) .and. .not. ex) c(2*v)   = c(2*v)   + 1
       if (ex .and. .not. q(v)) c(2*v+1) = c(2*v+1) + 1
    end do
  end subroutine tally

  ! fast kernel: exact test for every point, questions near the boundary
  subroutine kernel32(s, n, c)
    type(xoshiro_t), intent(inout) :: s
    integer(int64),  intent(in)    :: n
    integer(int64),  intent(inout) :: c(NC)
    integer(int64) :: s0, s1, s2, s3, r1, r2, k, l, d, i, nin
    logical :: q(NV)
    s0 = s%s(0); s1 = s%s(1); s2 = s%s(2); s3 = s%s(3)
    nin = 0
    do i = 1, n
       call step(s0, s1, s2, s3, r1)
       call step(s0, s1, s2, s3, r2)
       k = shiftr(r1, 40)
       l = shiftr(r2, 40)
       d = k*k + l*l - TWO48
       if (d <= 0) nin = nin + 1
       if (abs(d) <= THR) then
          call questions(k, l, q)
          call tally(d <= 0, q, c)
          c(NC) = c(NC) + 1
       end if
    end do
    c(1) = c(1) + nin
    s%s(0) = s0; s%s(1) = s1; s%s(2) = s2; s%s(3) = s3
  end subroutine kernel32

  ! reference kernel: every question for every point
  subroutine kernel32_full(s, n, c)
    type(xoshiro_t), intent(inout) :: s
    integer(int64),  intent(in)    :: n
    integer(int64),  intent(inout) :: c(NC)
    integer(int64) :: s0, s1, s2, s3, r1, r2, k, l, d, i
    logical :: q(NV)
    s0 = s%s(0); s1 = s%s(1); s2 = s%s(2); s3 = s%s(3)
    do i = 1, n
       call step(s0, s1, s2, s3, r1)
       call step(s0, s1, s2, s3, r2)
       k = shiftr(r1, 40)
       l = shiftr(r2, 40)
       d = k*k + l*l - TWO48
       if (d <= 0) c(1) = c(1) + 1
       call questions(k, l, q)
       call tally(d <= 0, q, c)
       if (abs(d) <= THR) c(NC) = c(NC) + 1
    end do
    s%s(0) = s0; s%s(1) = s1; s%s(2) = s2; s%s(3) = s3
  end subroutine kernel32_full

  ! double precision: x, y = top 53 bits * 2^-53, every op rounded
  subroutine kernel64(s, n, c)
    type(xoshiro_t), intent(inout) :: s
    integer(int64),  intent(in)    :: n
    integer(int64),  intent(inout) :: c(NC)
    integer(int64) :: s0, s1, s2, s3, r1, r2, i, nle, nlt, nrle, nrlt
    real(real64) :: x, y, g, rr
    s0 = s%s(0); s1 = s%s(1); s2 = s%s(2); s3 = s%s(3)
    nle = 0; nlt = 0; nrle = 0; nrlt = 0
    do i = 1, n
       call step(s0, s1, s2, s3, r1)
       call step(s0, s1, s2, s3, r2)
       x = real(shiftr(r1, 11), real64) * 2.0d0**(-53)
       y = real(shiftr(r2, 11), real64) * 2.0d0**(-53)
       g = sqrt(1.0d0 - x*x)
       rr = x*x + y*y
       if (y <= g) nle = nle + 1
       if (y <  g) nlt = nlt + 1
       if (rr <= 1.0d0) nrle = nrle + 1
       if (rr <  1.0d0) nrlt = nrlt + 1
    end do
    c(1) = c(1) + nle; c(2) = c(2) + nlt; c(3) = c(3) + nrle; c(4) = c(4) + nrlt
    s%s(0) = s0; s%s(1) = s1; s%s(2) = s2; s%s(3) = s3
  end subroutine kernel64

  ! ====================================================================
  !  block 0 in sub-chunks (fine checkpoints), then all blocks in parallel
  ! ====================================================================
  subroutine run_blocks(prec, fine_n, fine_c, nfine)
    integer, intent(in) :: prec
    integer(int64), intent(out) :: fine_n(:), fine_c(:,:)
    integer, intent(out) :: nfine
    integer(int64) :: c(NC), last, ncp, j
    type(xoshiro_t) :: s
    allocate(bc(NC, 0:nblocks-1))
    bc = 0
    ! -- block 0, checkpoints 10^(j/10) points (distinct integers) --
    s = st(0); c = 0; last = 0; nfine = 0
    do j = 0, 200
       ncp = nint(10.0d0**(real(j, real64)/10.0d0), int64)
       if (ncp > bsize) exit
       if (ncp <= last) cycle
       if (prec == 32) then
          call kernel32(s, ncp - last, c)
       else
          call kernel64(s, ncp - last, c)
       end if
       last = ncp
       nfine = nfine + 1
       fine_n(nfine) = ncp
       fine_c(:, nfine) = c
    end do
    if (last < bsize) then
       if (prec == 32) then
          call kernel32(s, bsize - last, c)
       else
          call kernel64(s, bsize - last, c)
       end if
    end if
    bc(:, 0) = c
    ! -- remaining blocks --
    done = 1
    t0 = omp_get_wtime()
    !$omp parallel do schedule(dynamic, 1) private(s, c)
    do b = 1, nblocks - 1
       s = st(b); c = 0
       if (prec == 32) then
          call kernel32(s, bsize, c)
       else
          call kernel64(s, bsize, c)
       end if
       bc(:, b) = c
       !$omp atomic
       done = done + 1
       if (mod(b, max(1_int64, nblocks/20)) == 0) then
          !$omp critical
          write(*,'(a,i8,a,i8,a,f9.1,a)') '  blocks ', done, ' / ', nblocks, '   t = ', &
               omp_get_wtime() - t0, ' s'
          flush(6)
          !$omp end critical
       end if
    end do
    !$omp end parallel do
    t1 = omp_get_wtime()
    write(*,'(a,es10.3,a,f9.1,a,es10.3,a,i0,a)') 'N = ', real(nblocks*bsize, real64), &
         ' points in ', t1 - t0, ' s  (', real((nblocks-1)*bsize, real64)/(t1 - t0), &
         ' points/s, ', omp_get_max_threads(), ' threads)'
  end subroutine run_blocks

  ! cumulative checkpoints at N = m*bsize for log-spaced m
  subroutine write_checkpoints(u, prec, fine_n, fine_c, nfine)
    integer, intent(in) :: u, prec, nfine
    integer(int64), intent(in) :: fine_n(:), fine_c(:,:)
    integer(int64) :: tot(NC), m, mlast, j
    integer :: i
    do i = 1, nfine
       call emit(u, prec, fine_n(i), fine_c(:, i))
    end do
    tot = 0; mlast = 0
    do j = 0, 400
       m = nint(10.0d0**(real(j, real64)/20.0d0), int64)
       if (m > nblocks) exit
       if (m <= mlast) cycle
       tot = tot + sum(bc(:, mlast:m-1), dim=2)
       mlast = m
       call emit(u, prec, m*bsize, tot)
    end do
    if (mlast < nblocks) then
       tot = tot + sum(bc(:, mlast:nblocks-1), dim=2)
       call emit(u, prec, nblocks*bsize, tot)
    end if
  end subroutine write_checkpoints

  subroutine emit(u, prec, n, c)
    integer, intent(in) :: u, prec
    integer(int64), intent(in) :: n, c(NC)
    integer(int64) :: cv(NV)
    integer :: v
    if (prec == 32) then
       do v = 1, NV
          cv(v) = c(1) + c(2*v) - c(2*v+1)
       end do
       write(u,'(i15,1x,i15,8(1x,i15),16(1x,i9),1x,i10)') n, c(1), cv, c(2:2*NV+1), c(NC)
    else
       write(u,'(i15,4(1x,i15))') n, c(1:4)
    end if
  end subroutine emit

  ! per-block z-scores: the precision of every question is binomial
  subroutine block_stats(u, prec)
    integer, intent(in) :: u, prec
    integer, parameter :: NB = 40
    real(real64) :: z, sig, m1, m2, m3, m4, est
    integer(int64) :: hist(NB), cnt
    integer :: v, ib, nvar
    character(len=16) :: names(5)
    sig = sqrt(VAR1 / real(bsize, real64))
    if (prec == 32) then
       nvar = 5
       names = [character(16) :: 'exact', 'slide_le', 'slide_lt', 'radius_le', 'radius_lt']
    else
       nvar = 4
       names = [character(16) :: 'slide_le', 'slide_lt', 'radius_le', 'radius_lt', '']
    end if
    write(u,'(a,i0,a,es12.5)') '# block z-scores, blocks of N = ', bsize, ' ; sigma_N = ', sig
    write(u,'(a)') '# question  nblocks  mean(z)  std(z)  skew  exkurt  then histogram of z in [-5,5) (40 bins)'
    do v = 1, nvar
       m1 = 0; m2 = 0; m3 = 0; m4 = 0; hist = 0
       do b = 0, nblocks - 1
          if (prec == 32) then
             select case (v)
             case (1); cnt = bc(1, b)
             case (2); cnt = bc(1, b) + bc(2, b) - bc(3, b)          ! slide_le unfused
             case (3); cnt = bc(1, b) + bc(4, b) - bc(5, b)          ! slide_lt unfused
             case (4); cnt = bc(1, b) + bc(10, b) - bc(11, b)        ! radius_le unfused
             case default; cnt = bc(1, b) + bc(12, b) - bc(13, b)    ! radius_lt unfused
             end select
          else
             cnt = bc(v, b)
          end if
          est = 4.0d0 * real(cnt, real64) / real(bsize, real64)
          z = (est - PI) / sig
          m1 = m1 + z; m2 = m2 + z*z; m3 = m3 + z**3; m4 = m4 + z**4
          ib = floor((z + 5.0d0) / 0.25d0) + 1
          if (ib >= 1 .and. ib <= NB) hist(ib) = hist(ib) + 1
       end do
       m1 = m1/nblocks; m2 = m2/nblocks - m1**2; m3 = m3/nblocks; m4 = m4/nblocks
       write(u,'(a12,1x,i8,4(1x,f10.5),40(1x,i7))') names(v), nblocks, m1, sqrt(m2), &
            (m3 - 3*m1*(m2 + m1**2) + 2*m1**3)/m2**1.5d0, &
            (m4 - 4*m1*m3 + 6*m1**2*(m2 + m1**2) - 3*m1**4)/m2**2 - 3.0d0, hist
    end do
  end subroutine block_stats

  subroutine run32()
    integer(int64) :: fine_n(100), fine_c(NC, 100)
    integer :: nfine, u
    call run_blocks(32, fine_n, fine_c, nfine)
    open(newunit=u, file='data/mc32_checkpoints.dat', status='replace')
    write(u,'(a)') '# paired REAL*4 hit-or-miss, xoshiro256** (= RANDOM_NUMBER), grid 2^-24'
    write(u,'(a)') '# N  c_exact  c[1..8]  (dplus,dminus)[1..8]  n_near_boundary'
    write(u,'(a)') '# 1 slide<= 2 slide< 3 slideF<= 4 slideF< 5 radius<= 6 radius< 7 radiusF<= 8 radiusF<'
    call write_checkpoints(u, 32, fine_n, fine_c, nfine)
    close(u)
    open(newunit=u, file='data/mc32_blocks.dat', status='replace')
    call block_stats(u, 32)
    close(u)
  end subroutine run32

  subroutine run64()
    integer(int64) :: fine_n(100), fine_c(NC, 100)
    integer :: nfine, u
    call run_blocks(64, fine_n, fine_c, nfine)
    open(newunit=u, file='data/mc64_checkpoints.dat', status='replace')
    write(u,'(a)') '# paired REAL*8 hit-or-miss, xoshiro256** (= RANDOM_NUMBER), grid 2^-53'
    write(u,'(a)') '# N  c(y<=g)  c(y<g)  c(x*x+y*y<=1)  c(x*x+y*y<1)'
    call write_checkpoints(u, 64, fine_n, fine_c, nfine)
    close(u)
    open(newunit=u, file='data/mc64_blocks.dat', status='replace')
    call block_stats(u, 64)
    close(u)
  end subroutine run64

  subroutine check()
    integer(int64) :: cf(NC), cs(NC), c(NC)
    type(xoshiro_t) :: s
    cf = 0; cs = 0
    t0 = omp_get_wtime()
    !$omp parallel do schedule(dynamic,1) private(s, c) reduction(+:cs)
    do b = 0, nblocks - 1
       s = st(b); c = 0
       call kernel32(s, bsize, c)
       cs = cs + c
    end do
    !$omp end parallel do
    !$omp parallel do schedule(dynamic,1) private(s, c) reduction(+:cf)
    do b = 0, nblocks - 1
       s = st(b); c = 0
       call kernel32_full(s, bsize, c)
       cf = cf + c
    end do
    !$omp end parallel do
    t1 = omp_get_wtime()
    write(*,'(a,es10.3,a,f8.1,a)') 'check: N = ', real(nblocks*bsize, real64), ' (', t1-t0, ' s)'
    write(*,'(a,18i12)') ' fast:', cs
    write(*,'(a,18i12)') ' full:', cf
    if (all(cs == cf)) then
       write(*,'(a)') ' fast and full kernels agree exactly'
    else
       stop ' MISMATCH between fast and full kernels'
    end if
  end subroutine check

end program mc_paired
