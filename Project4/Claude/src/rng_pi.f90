!=======================================================================
! rng_pi.f90 -- does the choice of random number generator change the
!               quality of the hit-or-miss prediction for pi?
!
! Generators (see rngs.f90; validated in validate.f90):
!   RANNUM  xoshiro256**  (= gfortran RANDOM_NUMBER), REAL*8 output
!   MCNP5   5^19 k + 1 mod 2^63           (LANL production LCG)
!   MINSTD  16807 k mod 2^31-1            (Park & Miller)
!   RAND    gfortran RAND(): MINSTD on a 2^-22 output grid
!   RANDU   65539 k mod 2^31              (randu.pdf, seed 314159)
!   RANDM   6539 k mod 2^31               (example3.f, seed 77777)
!   RANDM0  RANDM with the even seed 65536 of rnd_test.f (period 8192)
!   HALTON  quasi-random (base 2, base 3) points
! Darts are consecutive pairs (x,y) = (r_{2i-1}, r_{2i}) and the question
! is the class slide's  y <= sqrt(1-x*x)  in double precision, so only
! the generator differs between runs.
!
! Part 1  one long stream per generator, error versus N
! Part 2  exact full-period values (the N -> infinity limit of an LCG),
!         including the REAL*4 '<' versus '<=' difference
! Part 3  ensembles of independent seeds: is the spread sigma_N?
!=======================================================================
program rng_pi
  use, intrinsic :: iso_fortran_env, only: int64, real32, real64
  use omp_lib
  use rngs
  implicit none

  real(real64), parameter :: PI = 3.14159265358979323846d0
  real(real64), parameter :: VAR1 = PI*(4.0d0 - PI)
  integer, parameter :: G_RANNUM = 1, G_MCNP5 = 2, G_MINSTD = 3, G_RAND = 4, &
       G_RANDU = 5, G_RANDM = 6, G_RANDM0 = 7, G_HALTON = 8, NG = 8
  character(len=6), parameter :: GNAME(NG) = [character(6) :: 'RANNUM', 'MCNP5', &
       'MINSTD', 'RAND', 'RANDU', 'RANDM', 'RANDM0', 'HALTON']

  type :: gen_t
     integer :: id = 0
     integer(int64) :: k = 1
     type(xoshiro_t) :: xo
     type(halton_t) :: ha
     real(real64) :: shift(2) = 0.0d0
  end type gen_t

  character(len=16) :: arg
  integer :: part
  real(real64) :: t0

  call get_command_argument(1, arg); read(arg,*) part
  t0 = omp_get_wtime()
  select case (part)
  case (1); call streams()
  case (2); call full_periods()
  case (3); call ensembles()
  case (4); call replicate()
  case (5); call lag_structure()
  case default; stop 'usage: rng_pi 1|2|3|4|5'
  end select
  write(*,'(a,i0,a,f8.1,a)') 'rng_pi part ', part, ' done in ', omp_get_wtime() - t0, ' s'

contains

  ! ------------------------------------------------------------------
  subroutine gen_init(g, id, seed)
    type(gen_t), intent(out) :: g
    integer, intent(in) :: id
    integer(int64), intent(in) :: seed
    g%id = id
    select case (id)
    case (G_RANNUM); call xo_seed(g%xo, seed)
    case (G_MCNP5);  g%k = iand(seed, huge(seed))
    case (G_MINSTD, G_RAND)
       g%k = 1_int64 + modulo(seed, 2147483646_int64)        ! 1 .. 2^31-2
    case (G_RANDU, G_RANDM, G_RANDM0)
       g%k = seed                                            ! caller supplies the seed
    case (G_HALTON)
       continue
    end select
  end subroutine gen_init

  ! one uniform number in [0,1) (double precision path)
  function gen_u(g) result(u)
    type(gen_t), intent(inout) :: g
    real(real64) :: u
    select case (g%id)
    case (G_RANNUM)
       u = u53(xo_next(g%xo))
    case (G_MCNP5)
       call mcnp5_step(g%k); u = real(shiftr(g%k, 10), real64) * 2.0d0**(-53)
    case (G_MINSTD)
       call minstd_step(g%k); u = real(g%k, real64) / 2147483647.0d0
    case (G_RAND)
       call minstd_step(g%k); u = real(rand_out(g%k), real64)
    case (G_RANDU)
       call randu_step(g%k); u = real(g%k, real64) * 2.0d0**(-31)
    case default        ! RANDM, RANDM0
       call randm_step(g%k); u = real(g%k, real64) * 2.0d0**(-31)
    end select
  end function gen_u

  subroutine gen_pair(g, x, y)
    type(gen_t), intent(inout) :: g
    real(real64), intent(out) :: x, y
    if (g%id == G_HALTON) then
       call halton_next(g%ha, x, y)
       x = modulo(x + g%shift(1), 1.0d0)
       y = modulo(y + g%shift(2), 1.0d0)
    else
       x = gen_u(g)
       y = gen_u(g)
    end if
  end subroutine gen_pair

  ! hits among n darts (double-precision slide question)
  function hits(g, n) result(c)
    type(gen_t), intent(inout) :: g
    integer(int64), intent(in) :: n
    integer(int64) :: c, i
    real(real64) :: x, y
    c = 0
    do i = 1, n
       call gen_pair(g, x, y)
       if (y <= sqrt(1.0d0 - x*x)) c = c + 1
    end do
  end function hits

  ! the default seed of each generator in the course codes
  function default_seed(id) result(s)
    integer, intent(in) :: id
    integer(int64) :: s
    select case (id)
    case (G_RANDU);  s = 314159_int64       ! randu.pdf
    case (G_RANDM);  s = 77777_int64        ! example3.f
    case (G_RANDM0); s = 65536_int64        ! rnd_test.f (Project 1)
    case (G_RAND);   s = 77977_int64        ! example4.f
    case default;    s = 20261122_int64
    end select
  end function default_seed

  ! number of pairs in one period of the pair sequence (0 = no period)
  function pair_period(id) result(pp)
    integer, intent(in) :: id
    integer(int64) :: pp
    select case (id)
    case (G_RANDU, G_RANDM); pp = 2_int64**28              ! 2^29 numbers
    case (G_RANDM0);         pp = 4096_int64               ! 2^13 numbers
    case (G_MINSTD, G_RAND); pp = 1073741823_int64         ! (2^31-2)/2
    case default;            pp = 0_int64
    end select
  end function pair_period

  ! ==================================================================
  ! Part 1: one stream per generator, 20 checkpoints per decade (and the
  ! exact period of every LCG), all generators in parallel
  ! ==================================================================
  subroutine streams()
    integer(int64), parameter :: NMAX(NG) = 10000000000_int64      ! 10^10 pairs each
    integer :: id
    !$omp parallel do schedule(dynamic,1)
    do id = 1, NG
       call one_stream(id, NMAX(id))
    end do
    !$omp end parallel do
  end subroutine streams

  subroutine one_stream(id, nmax)
    integer, intent(in) :: id
    integer(int64), intent(in) :: nmax
    type(gen_t) :: g
    integer(int64) :: cps(700), n, c, pp, m
    integer :: ncp, j, u
    real(real64) :: est
    ncp = 0
    do j = 0, 600
       m = nint(10.0d0**(j/20.0d0), int64)
       if (m > nmax) exit
       if (ncp > 0) then
          if (m <= cps(ncp)) cycle
       end if
       ncp = ncp + 1; cps(ncp) = m
    end do
    pp = pair_period(id)
    if (pp > 0) then                       ! add 1, 2, 4, 8, ... periods
       m = 1
       do while (m*pp <= nmax)
          ncp = ncp + 1; cps(ncp) = m*pp
          m = 2*m
       end do
    end if
    ncp = ncp + 1; cps(ncp) = nmax
    call isort(cps(1:ncp))
    call gen_init(g, id, default_seed(id))
    open(newunit=u, file='data/rng_stream_'//trim(GNAME(id))//'.dat', status='replace')
    write(u,'(a,a,a,i0)') '# ', trim(GNAME(id)), ' single stream; pair period = ', pp
    write(u,'(a)') '# N(pairs)  hits  pi_hat  pi_hat-pi  (pi_hat-pi)/sigma_N'
    n = 0; c = 0
    do j = 1, ncp
       if (cps(j) <= n) cycle
       c = c + hits(g, cps(j) - n)
       n = cps(j)
       est = 4.0d0 * real(c, real64) / real(n, real64)
       write(u,'(i14,1x,i14,1x,f18.15,1x,es14.6,1x,f10.4)') n, c, est, est - PI, &
            (est - PI) / sqrt(VAR1 / real(n, real64))
    end do
    close(u)
  end subroutine one_stream

  ! ==================================================================
  ! Part 2: exact values over one full period (deterministic numbers)
  ! In addition to the double-precision count, the darts are formed in
  ! REAL*4 exactly as the course codes store them and both questions
  ! y <= g and y < g are asked in single precision.
  ! ==================================================================
  subroutine full_periods()
    integer, parameter :: LIST(5) = [G_RANDU, G_RANDM, G_RANDM0, G_MINSTD, G_RAND]
    integer(int64) :: res(5, 6)
    integer :: i, u
    !$omp parallel do schedule(dynamic,1)
    do i = 1, 5
       call period_counts(LIST(i), res(i, :))
    end do
    !$omp end parallel do
    open(newunit=u, file='data/rng_fullperiod.dat', status='replace')
    write(u,'(a)') '# exact values over one full period of the pair sequence (course seeds)'
    write(u,'(a)') '# gen  pairs  hits(double)  pi_P  pi_P-pi  hits_le(REAL4)  hits_lt(REAL4)  ties  pi_le-pi  pi_lt-pi  n_x>=1  n_y>=1'
    do i = 1, 5
       call wrow(u, GNAME(LIST(i)), res(i, :))
    end do
    close(u)
  end subroutine full_periods

  subroutine wrow(u, name, r)
    integer, intent(in) :: u
    character(*), intent(in) :: name
    integer(int64), intent(in) :: r(6)
    real(real64) :: np
    np = real(r(1), real64)
    write(u,'(a7,1x,i11,1x,i11,1x,f17.14,1x,es13.5,2(1x,i11),1x,i8,2(1x,es13.5),2(1x,i6))') &
         name, r(1), r(2), 4*r(2)/np, 4*r(2)/np - PI, r(3), r(4), r(3) - r(4), &
         4*r(3)/np - PI, 4*r(4)/np - PI, r(5), r(6)
  end subroutine wrow

  subroutine period_counts(id, r)
    integer, intent(in) :: id
    integer(int64), intent(out) :: r(6)
    type(gen_t) :: g
    integer(int64) :: pp, i, k1, k2, chd, cle, clt, nx1, ny1
    real(real64) :: x, y
    real(real32) :: x4, y4, g4
    pp = pair_period(id)
    call gen_init(g, id, default_seed(id))
    chd = 0; cle = 0; clt = 0; nx1 = 0; ny1 = 0
    do i = 1, pp
       ! advance the integer state twice, keep both states
       call advance(g, k1); call advance(g, k2)
       call to_double(id, k1, x); call to_double(id, k2, y)
       if (y <= sqrt(1.0d0 - x*x)) chd = chd + 1
       call to_single(id, k1, x4); call to_single(id, k2, y4)
       if (x4 >= 1.0_real32) nx1 = nx1 + 1
       if (y4 >= 1.0_real32) ny1 = ny1 + 1
       g4 = sqrt(1.0_real32 - x4*x4)                 ! NaN if x4 > 1: counts as a miss
       if (y4 <= g4) cle = cle + 1
       if (y4 <  g4) clt = clt + 1
    end do
    r = [pp, chd, cle, clt, nx1, ny1]
  end subroutine period_counts

  subroutine advance(g, k)
    type(gen_t), intent(inout) :: g
    integer(int64), intent(out) :: k
    select case (g%id)
    case (G_RANDU); call randu_step(g%k)
    case (G_MINSTD, G_RAND); call minstd_step(g%k)
    case default; call randm_step(g%k)
    end select
    k = g%k
  end subroutine advance

  subroutine to_double(id, k, u)
    integer, intent(in) :: id
    integer(int64), intent(in) :: k
    real(real64), intent(out) :: u
    select case (id)
    case (G_MINSTD); u = real(k, real64) / 2147483647.0d0
    case (G_RAND);   u = real(rand_out(k), real64)
    case default;    u = real(k, real64) * 2.0d0**(-31)
    end select
  end subroutine to_double

  ! REAL*4 values as the course codes produce them
  subroutine to_single(id, k, u)
    integer, intent(in) :: id
    integer(int64), intent(in) :: k
    real(real32), intent(out) :: u
    select case (id)
    case (G_RANDU);  u = randu_out_sp(k)                       ! randu.pdf
    case (G_MINSTD); u = real(k, real32) / 2147483647.0_real32 ! typical REAL code
    case (G_RAND);   u = rand_out(k)                           ! intrinsic RAND()
    case default;    u = randm_out_sp(k)                       ! example3.f
    end select
  end subroutine to_single

  ! ==================================================================
  ! Part 3: ensembles.  M independent runs of N darts each, with seeds
  ! drawn from SplitMix64.  For a correct generator z = (pi_hat-pi)/sigma_N
  ! is N(0,1).  Near an LCG's period the runs overlap and z shrinks by the
  ! finite-population factor sqrt(1 - N/P).  Halton runs use random
  ! Cranley-Patterson shifts (randomized quasi-Monte Carlo).
  ! ==================================================================
  subroutine ensembles()
    integer, parameter :: NE = 14
    integer :: eg(NE)
    integer(int64) :: en(NE), em(NE)
    integer :: e, u
    real(real64) :: stats(NE, 6)
    !          generator  N (pairs)            M runs
    eg = [G_RANNUM, G_MCNP5, G_MINSTD, G_RAND, G_RANDU, G_RANDM, G_HALTON, &
          G_RANDU,  G_RANDM, G_MINSTD, G_RAND, G_RANNUM, G_HALTON, G_HALTON]
    en = [1048576_int64, 1048576_int64, 1048576_int64, 1048576_int64, 1048576_int64, &
          1048576_int64, 1048576_int64, &
          134217728_int64, 134217728_int64, 536870912_int64, 536870912_int64, &
          134217728_int64, 16384_int64, 134217728_int64]
    em = [2000_int64, 2000_int64, 2000_int64, 2000_int64, 2000_int64, 2000_int64, 2000_int64, &
          200_int64, 200_int64, 100_int64, 100_int64, 200_int64, 2000_int64, 100_int64]
    !$omp parallel do schedule(dynamic,1)
    do e = 1, NE
       call one_ensemble(eg(e), en(e), em(e), 1000_int64*e, stats(e, :))
    end do
    !$omp end parallel do
    open(newunit=u, file='data/rng_ensemble.dat', status='replace')
    write(u,'(a)') '# ensembles of independent runs; z = (pi_hat - pi)/sigma_N'
    write(u,'(a)') '# gen  N  M  N/P  mean(z)  std(z)  err(std)  KS_D  KS_p  rms(pi_hat-pi)'
    do e = 1, NE
       write(u,'(a7,1x,i11,1x,i6,1x,f8.5,1x,f9.4,1x,f9.4,1x,f8.4,1x,f8.4,1x,es10.3,1x,es11.4)') &
            GNAME(eg(e)), en(e), em(e), stats(e, 1), stats(e, 2), stats(e, 3), &
            stats(e, 3)/sqrt(2.0d0*real(em(e), real64)), stats(e, 4), stats(e, 5), stats(e, 6)
    end do
    close(u)
  end subroutine ensembles

  subroutine one_ensemble(id, n, m, salt, st)
    integer, intent(in) :: id
    integer(int64), intent(in) :: n, m, salt
    real(real64), intent(out) :: st(6)
    type(gen_t) :: g
    real(real64), allocatable :: z(:)
    real(real64) :: sig, d, x, rms
    integer(int64) :: j, sm, seed, pp
    integer :: i
    allocate(z(m))
    sig = sqrt(VAR1 / real(n, real64))
    sm = 987654321_int64 + salt
    rms = 0.0d0
    do j = 1, m
       seed = splitmix64(sm)
       select case (id)
       case (G_RANDU, G_RANDM)
          seed = 2_int64*iand(shiftr(seed, 2), 1073741823_int64) + 1_int64   ! odd, < 2^31
       end select
       call gen_init(g, id, seed)
       if (id == G_HALTON) then
          g%shift(1) = u53(splitmix64(sm)); g%shift(2) = u53(splitmix64(sm))
       end if
       x = 4.0d0 * real(hits(g, n), real64) / real(n, real64)
       z(j) = (x - PI) / sig
       rms = rms + (x - PI)**2
    end do
    pp = pair_period(id)
    st(1) = 0.0d0
    if (pp > 0) st(1) = real(n, real64) / real(pp, real64)
    st(2) = sum(z) / m
    st(3) = sqrt(sum((z - st(2))**2) / (m - 1))
    call isort_r(z)
    d = 0.0d0
    do i = 1, int(m)
       x = 0.5d0 * erfc(-z(i) / sqrt(2.0d0))
       d = max(d, abs(real(i, real64)/m - x), abs(x - real(i - 1, real64)/m))
    end do
    st(4) = d
    st(5) = ks_p(d, int(m))
    st(6) = sqrt(rms / m)
  end subroutine one_ensemble

  ! ==================================================================
  ! Part 4: replication of Part 3 with independent seeds and 4x more
  ! runs, parallelized over the runs of each case
  ! ==================================================================
  subroutine replicate()
    integer, parameter :: NR = 9
    integer :: rg(NR), r, u
    integer(int64) :: rn(NR), rm(NR)
    real(real64) :: st(6)
    rg = [G_RANNUM, G_MCNP5, G_MINSTD, G_RAND, G_RANDU, G_RANDM, G_RANNUM, G_RANDU, G_RANDM]
    rn = [1048576_int64, 1048576_int64, 1048576_int64, 1048576_int64, 1048576_int64, &
          1048576_int64, 134217728_int64, 134217728_int64, 134217728_int64]
    rm = [8000_int64, 8000_int64, 8000_int64, 8000_int64, 8000_int64, 8000_int64, &
          800_int64, 400_int64, 400_int64]
    open(newunit=u, file='data/rng_replicate.dat', status='replace')
    write(u,'(a)') '# replication of the ensembles with new seeds; z = (pi_hat - pi)/sigma_N'
    write(u,'(a)') '# gen  N  M  N/P  mean(z)  std(z)  err(std)  KS_D  KS_p  rms(pi_hat-pi)'
    do r = 1, NR
       call par_ensemble(rg(r), rn(r), rm(r), 777000_int64 + 1000_int64*r, st)
       write(u,'(a7,1x,i11,1x,i6,1x,f8.5,1x,f9.4,1x,f9.4,1x,f8.4,1x,f8.4,1x,es10.3,1x,es11.4)') &
            GNAME(rg(r)), rn(r), rm(r), st(1), st(2), st(3), st(3)/sqrt(2.0d0*real(rm(r), real64)), &
            st(4), st(5), st(6)
       flush(u)
    end do
    close(u)
  end subroutine replicate

  subroutine par_ensemble(id, n, m, salt, st)
    integer, intent(in) :: id
    integer(int64), intent(in) :: n, m, salt
    real(real64), intent(out) :: st(6)
    integer(int64), allocatable :: seeds(:)
    real(real64), allocatable :: z(:)
    type(gen_t) :: g
    real(real64) :: sig, d, x
    integer(int64) :: j, sm, pp
    integer :: i
    allocate(seeds(m), z(m))
    sig = sqrt(VAR1 / real(n, real64))
    sm = 123456789_int64 + salt
    do j = 1, m                                  ! seeds drawn serially: reproducible
       seeds(j) = splitmix64(sm)
       if (id == G_RANDU .or. id == G_RANDM) &
            seeds(j) = 2_int64*iand(shiftr(seeds(j), 2), 1073741823_int64) + 1_int64
    end do
    !$omp parallel do schedule(dynamic,1) private(g, x)
    do j = 1, m
       call gen_init(g, id, seeds(j))
       x = 4.0d0 * real(hits(g, n), real64) / real(n, real64)
       z(j) = (x - PI) / sig
    end do
    !$omp end parallel do
    pp = pair_period(id)
    st(1) = 0.0d0
    if (pp > 0) st(1) = real(n, real64) / real(pp, real64)
    st(2) = sum(z) / m
    st(3) = sqrt(sum((z - st(2))**2) / (m - 1))
    st(6) = sqrt(sum((z*sig)**2) / m)
    call isort_r(z)
    d = 0.0d0
    do i = 1, int(m)
       x = 0.5d0 * erfc(-z(i) / sqrt(2.0d0))
       d = max(d, abs(real(i, real64)/m - x), abs(x - real(i - 1, real64)/m))
    end do
    st(4) = d
    st(5) = ks_p(d, int(m))
  end subroutine par_ensemble

  ! ==================================================================
  ! Part 5: why MINSTD estimates are "too precise".
  ! (a) variance ratio R(B) = Var(hits in B consecutive darts)/(B p(1-p))
  !     along one full MINSTD period, with RANNUM as a control;
  ! (b) 2D spectral test of every lag: shortest vector of the lattice
  !     {(s,t): s + t a^k = 0 mod m} for k = 1..8192 (Gauss reduction);
  ! (c) covariance of the hit indicators of two darts whose coordinates
  !     are linked by u' = frac(c u), by quadrature.
  ! ==================================================================
  subroutine lag_structure()
    integer, parameter :: KMIN = 4, KMAX = 20, NLAG = 8192, NTOP = 8
    integer(int64), parameter :: NPAIR = 1073741823_int64
    real(real64) :: r(KMIN:KMAX, 2), ln(NLAG), cv(2)
    integer(int64) :: cpow, vs(2, NLAG), k
    integer :: gsel, u, j, order(NLAG), kb
    !$omp parallel do schedule(static,1)
    do gsel = 1, 2
       call block_ratio(gsel, r(:, gsel))
    end do
    !$omp end parallel do
    cpow = 1_int64
    do k = 1, NLAG
       cpow = mod(16807_int64 * cpow, 2147483647_int64)
       call gauss_shortest(cpow, 2147483647_int64, vs(:, k), ln(k))
    end do
    do j = 1, NLAG
       order(j) = j
    end do
    call sort_idx(ln, order)
    cv(1) = hit_cov(-116.0d0); cv(2) = hit_cov(116.0d0)
    open(newunit=u, file='data/rng_lagstructure.dat', status='replace')
    write(u,'(a,i0,a)') '# (a) R(B) along one MINSTD period (', NPAIR, ' darts)   B   R_MINSTD   R_RANNUM   +-'
    do kb = KMIN, KMAX
       write(u,'(i10,2(1x,f9.5),1x,f8.5)') 2_int64**kb, r(kb, 1), r(kb, 2), &
            sqrt(2.0d0 / real(NPAIR / 2_int64**kb, real64))
    end do
    write(u,'(a)') '# (b) shortest lattice vectors of a^k mod m, k <= 8192 (random c: ~sqrt(m) = 46341)'
    write(u,'(a)') '#   lag k   a^k mod m    s    t   length'
    do j = 1, NTOP
       k = order(j)
       cpow = powmod(16807_int64, k, 2147483647_int64)
       write(u,'(a,i6,1x,i11,2(1x,i7),1x,f10.1)') '#', k, cpow, vs(1, k), vs(2, k), ln(k)
    end do
    write(u,'(a,es13.5,a,es13.5)') '# (c) Cov for u''=frac(-116u): ', cv(1), '   for +116: ', cv(2)
    write(u,'(a,f9.5)') '#     implied R(B >> 656) - 1 from the two linked darts: ', &
         4.0d0*cv(1) / (PI/4*(1 - PI/4))
    close(u)
  end subroutine lag_structure

  subroutine block_ratio(gsel, rr)
    integer, intent(in) :: gsel
    real(real64), intent(out) :: rr(4:20)
    integer(int64), parameter :: NPAIR = 1073741823_int64, BIG = 1048576_int64
    integer(int64) :: i, h(4:20), nb(4:20), k
    real(real64) :: s1(4:20), s2(4:20), x, y, p, d
    type(xoshiro_t) :: xs
    integer :: kb
    k = default_seed(G_MINSTD)
    call xo_seed(xs, 99_int64)
    p = PI/4; h = 0; s1 = 0; s2 = 0; nb = 0
    do i = 1, (NPAIR/BIG)*BIG
       if (gsel == 1) then
          call minstd_step(k); x = real(k, real64)/2147483647.0d0
          call minstd_step(k); y = real(k, real64)/2147483647.0d0
       else
          x = u53(xo_next(xs)); y = u53(xo_next(xs))
       end if
       if (y <= sqrt(1.0d0 - x*x)) h = h + 1
       do kb = 4, 20
          if (iand(i, 2_int64**kb - 1) == 0) then
             d = real(h(kb), real64) - p*2.0d0**kb
             s1(kb) = s1(kb) + d; s2(kb) = s2(kb) + d*d; nb(kb) = nb(kb) + 1; h(kb) = 0
          end if
       end do
    end do
    do kb = 4, 20
       rr(kb) = (s2(kb)/nb(kb) - (s1(kb)/nb(kb))**2) / (2.0d0**kb * p*(1.0d0 - p))
    end do
  end subroutine block_ratio

  ! Gauss (Lagrange) reduction of the 2D lattice {(s,t): s + c t = 0 mod m}
  subroutine gauss_shortest(c, m, v, len)
    integer(int64), intent(in) :: c, m
    integer(int64), intent(out) :: v(2)
    real(real64), intent(out) :: len
    integer(int64) :: b1(2), b2(2), t(2), mu
    b1 = [m, 0_int64]
    b2 = [modulo(-c, m), 1_int64]
    if (b2(1) > m/2) b2(1) = b2(1) - m
    do
       if (n2(b1) < n2(b2)) then
          t = b1; b1 = b2; b2 = t
       end if
       mu = nint(real(dot_product(b1, b2), real64) / real(n2(b2), real64), int64)
       b1 = b1 - mu*b2
       if (n2(b1) >= n2(b2)) exit
    end do
    v = b2; len = sqrt(real(n2(b2), real64))
  end subroutine gauss_shortest

  pure integer(int64) function n2(a)          ! squared length of an integer 2-vector
    integer(int64), intent(in) :: a(2)
    n2 = a(1)*a(1) + a(2)*a(2)
  end function n2

  function powmod(a, e, m) result(r)
    integer(int64), intent(in) :: a, e, m
    integer(int64) :: r, b, x
    r = 1; b = a; x = e
    do while (x > 0)
       if (iand(x, 1_int64) == 1) r = mod(r*b, m)
       b = mod(b*b, m); x = shiftr(x, 1)
    end do
  end function powmod

  ! Cov[1(y<=g(x)), 1(y'<=g(x'))] for darts with y' = frac(c x) (or x' = frac(c y))
  function hit_cov(c) result(cv)
    real(real64), intent(in) :: c
    real(real64) :: cv, uu, w, acc
    integer(int64) :: i
    integer(int64), parameter :: NQ = 200000000_int64
    acc = 0.0d0
    do i = 1, NQ
       uu = (real(i, real64) - 0.5d0) / real(NQ, real64)
       w = modulo(c*uu, 1.0d0)
       acc = acc + sqrt(1.0d0 - uu*uu) * sqrt(max(0.0d0, 1.0d0 - w*w))
    end do
    cv = acc / real(NQ, real64) - (PI/4)**2
  end function hit_cov

  subroutine sort_idx(a, idx)
    real(real64), intent(in) :: a(:)
    integer, intent(inout) :: idx(:)
    integer :: i, j, t
    do i = 2, size(idx)
       t = idx(i); j = i - 1
       do while (j >= 1)
          if (a(idx(j)) <= a(t)) exit
          idx(j+1) = idx(j); j = j - 1
       end do
       idx(j+1) = t
    end do
  end subroutine sort_idx

  ! asymptotic Kolmogorov-Smirnov p-value (Stephens' small-sample correction)
  function ks_p(d, m) result(p)
    real(real64), intent(in) :: d
    integer, intent(in) :: m
    real(real64) :: p, lam, term
    integer :: j
    lam = (sqrt(real(m, real64)) + 0.12d0 + 0.11d0/sqrt(real(m, real64))) * d
    p = 0.0d0
    do j = 1, 100
       term = 2.0d0 * (-1.0d0)**(j-1) * exp(-2.0d0 * j*j * lam*lam)
       p = p + term
       if (abs(term) < 1d-12) exit
    end do
    p = max(0.0d0, min(1.0d0, p))
  end function ks_p

  subroutine isort(a)
    integer(int64), intent(inout) :: a(:)
    integer :: i, j
    integer(int64) :: t
    do i = 2, size(a)
       t = a(i); j = i - 1
       do while (j >= 1)
          if (a(j) <= t) exit
          a(j+1) = a(j); j = j - 1
       end do
       a(j+1) = t
    end do
  end subroutine isort

  subroutine isort_r(a)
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
  end subroutine isort_r

end program rng_pi
