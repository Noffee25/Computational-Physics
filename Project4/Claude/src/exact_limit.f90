!=======================================================================
! exact_limit.f90 -- the N -> infinity limit of hit-or-miss Monte Carlo
!                    computed EXACTLY by enumerating the random grid
!
! A generator that returns REAL*4 numbers can only produce the 2^q grid
! values x_k = k h  (h = 2^-q; q = 24 for RANDOM_NUMBER, 22 for RAND()).
! For an ideal generator every pair (x_k, y_l) is equally likely, so as
! N -> infinity the estimate converges to
!
!        pi_inf = 4 * C / 4^q,     C = #{ (k,l) : the hit test says "in" }
!
! which we count exactly (C < 2^48 fits in int64):
!   * slide test  y <= g(x) / y < g(x):  for each k the count over l is a
!     closed formula in v = g(x_k)/h:   n_le = floor(v)+1,  n_lt = ceil(v)
!   * radius test x*x+y*y <= 1 / < 1:    monotone in l, found by bracketed
!     bisection around the exact integer threshold
!   * exact lattice  k^2 + l^2 <= 4^q:   integer square roots
! All floating-point tests are evaluated with fpemul (p-bit IEEE-style
! arithmetic), cross-checked against native REAL*4 for p = 24.
!
! Output:  data/exact_limits.dat   (q=24 RANDOM_NUMBER, q=22 RAND(),
!                                   and the (0,1] convention)
!          data/precision_scan.dat (p = q = 8..24)
!=======================================================================
program exact_limit
  use, intrinsic :: iso_fortran_env, only: int64, real32, real64
  use fpemul
  implicit none

  real(real64), parameter :: PI = 3.14159265358979323846d0
  integer :: u, p
  real(real64) :: t0, t1

  ! ---- module-like state for the radius-test predicate ----
  real(real64) :: px          ! current x
  integer      :: pp          ! arithmetic precision
  integer      :: pq          ! grid bits
  logical      :: pfused, pstrict, pconvA

  call cpu_time(t0)
  call native_crosscheck()

  open(newunit=u, file='data/exact_limits.dat', status='replace', action='write')
  write(u,'(a)') '# Exact N->infinity limits of the hit-or-miss estimator on a finite random grid'
  write(u,'(a)') '# config: grid=2^-q, p-bit arithmetic, convention A: x=k*h in [0,1), B: x=(k+1)*h in (0,1]'
  write(u,'(a)') '# columns: config  variant  count  pi_inf  bias=pi_inf-pi  bias/h  ties(=C_le-C_lt)'
  call do_config(u, 'RANNUM_r4_[0,1)', 24, 24, .true.)
  call do_config(u, 'RANNUM_r4_(0,1]', 24, 24, .false.)
  call do_config(u, 'RAND()_[0,1)',    22, 24, .true.)
  close(u)

  open(newunit=u, file='data/precision_scan.dat', status='replace', action='write')
  write(u,'(a)') '# precision scan: grid 2^-p and p-bit arithmetic, convention A [0,1)'
  write(u,'(a)') '# all biases in units of h = 2^-p ; qon = fraction of x whose rounded g(x) lies on the y grid'
  write(u,'(a)') '#  p  slide_le  slide_lt  slideF_le  slideF_lt  exact  radius_le  radius_lt'// &
                 '  radiusF_le  radiusF_lt  qon_unf  qon_fus  B_slide_le  B_slide_lt'
  do p = 8, 24
     call scan_row(u, p)
  end do
  close(u)

  call cpu_time(t1)
  write(*,'(a,f8.1,a)') 'exact_limit finished in ', t1 - t0, ' s'

contains

  ! ------------------------------------------------------------------
  subroutine do_config(u, name, q, p, convA)
    integer, intent(in) :: u, q, p
    character(*), intent(in) :: name
    logical, intent(in) :: convA
    integer(int64) :: cle, clt, cfle, cflt, cdle, cdlt, cex, rle, rlt, rfle, rflt
    real(real64) :: h
    h = 2.0d0**(-q)
    call slide_counts(q, p, convA, 0, cle, clt)
    call slide_counts(q, p, convA, 1, cfle, cflt)
    call slide_counts(q, p, convA, 2, cdle, cdlt)
    cex = exact_count(q, convA)
    rle  = radius_count(q, p, convA, .false., .false.)
    rlt  = radius_count(q, p, convA, .false., .true.)
    rfle = radius_count(q, p, convA, .true.,  .false.)
    rflt = radius_count(q, p, convA, .true.,  .true.)
    call row(u, name, 'slide_le_unfused',  cle,  q, cle - clt)
    call row(u, name, 'slide_lt_unfused',  clt,  q, cle - clt)
    call row(u, name, 'slide_tiesplit_unf', 0.5d0*real(cle + clt, real64), q, -1_int64)
    call row(u, name, 'slide_le_fused',    cfle, q, cfle - cflt)
    call row(u, name, 'slide_lt_fused',    cflt, q, cfle - cflt)
    call row(u, name, 'slide_le_double',   cdle, q, cdle - cdlt)
    call row(u, name, 'slide_lt_double',   cdlt, q, cdle - cdlt)
    call row(u, name, 'radius_le_unfused', rle,  q, rle - rlt)
    call row(u, name, 'radius_lt_unfused', rlt,  q, rle - rlt)
    call row(u, name, 'radius_le_fused',   rfle, q, rfle - rflt)
    call row(u, name, 'radius_lt_fused',   rflt, q, rfle - rflt)
    call row(u, name, 'exact_lattice',     cex,  q, 0_int64)
    flush(u)
    write(*,'(a,a)') 'done config ', name
  end subroutine do_config

  subroutine row(u, cfg, var, c, q, ties)
    integer, intent(in) :: u, q
    character(*), intent(in) :: cfg, var
    class(*), intent(in) :: c                         ! int64 count or real64 (half-integer)
    integer(int64), intent(in) :: ties
    real(real64) :: piinf, h, cr
    select type (c)
    type is (integer(int64)); cr = real(c, real64)
    type is (real(real64));   cr = c
    end select
    h = 2.0d0**(-q)
    piinf = 4.0d0 * cr * h * h                       ! exact in double (count < 2^48)
    write(u,'(a18,1x,a20,1x,f18.1,1x,f19.15,1x,es15.7,1x,f12.5,1x,i12)') &
         cfg, var, cr, piinf, piinf - PI, (piinf - PI)/h, ties
  end subroutine row

  ! ------------------------------------------------------------------
  ! slide test counts.  mode 0: p-bit unfused, 1: p-bit fused,
  ! 2: double-precision arithmetic on the (single-precision) grid
  subroutine slide_counts(q, p, convA, mode, cle, clt)
    integer, intent(in) :: q, p, mode
    logical, intent(in) :: convA
    integer(int64), intent(out) :: cle, clt
    integer(int64) :: k, nq, nle, nlt
    real(real64) :: h, x, g, v
    nq = 2_int64**q
    h = 2.0d0**(-q)
    cle = 0; clt = 0
    do k = 0, nq - 1
       if (convA) then
          x = real(k, real64) * h
       else
          x = real(k + 1, real64) * h
       end if
       select case (mode)
       case (0); g = g_slide(x, p, .false.)
       case (1); g = g_slide(x, p, .true.)
       case default; g = sqrt(1.0d0 - x*x)
       end select
       v = g * real(nq, real64)                        ! exact (power-of-two scaling)
       call grid_count(v, nq, convA, nle, nlt)
       cle = cle + nle
       clt = clt + nlt
    end do
  end subroutine slide_counts

  ! number of grid values y_l with y_l <= g (nle) and y_l < g (nlt), v = g/h
  pure subroutine grid_count(v, nq, convA, nle, nlt)
    real(real64), intent(in) :: v
    integer(int64), intent(in) :: nq
    logical, intent(in) :: convA
    integer(int64), intent(out) :: nle, nlt
    if (convA) then                                    ! y_l = l h, l = 0..nq-1
       nle = min(nq, int(floor(v), int64) + 1_int64)
       nlt = min(nq, int(ceiling(v), int64))
    else                                               ! y_l = (l+1) h
       nle = min(nq, int(floor(v), int64))
       nlt = min(nq, max(0_int64, int(ceiling(v), int64) - 1_int64))
    end if
  end subroutine grid_count

  ! ------------------------------------------------------------------
  pure function isqrt(n) result(r)
    integer(int64), intent(in) :: n
    integer(int64) :: r
    r = int(sqrt(real(n, real64)), int64)
    do while (r*r > n)
       r = r - 1
    end do
    do while ((r+1)*(r+1) <= n)
       r = r + 1
    end do
  end function isqrt

  function exact_count(q, convA) result(c)
    integer, intent(in) :: q
    logical, intent(in) :: convA
    integer(int64) :: c, k, nq, n2
    nq = 2_int64**q
    n2 = nq*nq
    c = 0
    do k = 0, nq - 1
       if (convA) then
          c = c + min(nq, isqrt(n2 - k*k) + 1_int64)
       else
          c = c + min(nq, isqrt(n2 - (k+1)*(k+1)))
       end if
    end do
  end function exact_count

  ! ------------------------------------------------------------------
  ! radius test: predicate in l for the current (px, pp, pq, flags)
  logical function pred(l)
    integer(int64), intent(in) :: l
    real(real64) :: y, s
    if (pconvA) then
       y = real(l, real64) * 2.0d0**(-pq)
    else
       y = real(l + 1, real64) * 2.0d0**(-pq)
    end if
    s = s_radius(px, y, pp, pfused)
    if (pstrict) then
       pred = s < 1.0d0
    else
       pred = s <= 1.0d0
    end if
  end function pred

  function radius_count(q, p, convA, fused, strict) result(c)
    integer, intent(in) :: q, p
    logical, intent(in) :: convA, fused, strict
    integer(int64) :: c, k, nq, n2, l0, lo, hi, d, mid, xk
    nq = 2_int64**q
    n2 = nq*nq
    pq = q; pp = p; pfused = fused; pstrict = strict; pconvA = convA
    c = 0
    do k = 0, nq - 1
       if (convA) then
          xk = k
       else
          xk = k + 1
       end if
       px = real(xk, real64) * 2.0d0**(-q)
       ! exact threshold index as the starting guess
       if (convA) then
          l0 = min(nq - 1, isqrt(n2 - xk*xk))
       else
          l0 = min(nq - 1, max(0_int64, isqrt(n2 - xk*xk) - 1))
       end if
       if (.not. pred(0_int64)) cycle                  ! no hit for this x
       if (pred(nq - 1)) then
          c = c + nq
          cycle
       end if
       ! bracket: pred(lo) true, pred(hi) false
       lo = l0; d = 1
       do while (.not. pred(lo))
          lo = max(0_int64, lo - d); d = 2*d
       end do
       hi = max(lo + 1, l0); d = 1
       do while (pred(hi))
          lo = hi
          hi = min(nq - 1, hi + d); d = 2*d
       end do
       do while (hi - lo > 1)
          mid = (lo + hi) / 2
          if (pred(mid)) then
             lo = mid
          else
             hi = mid
          end if
       end do
       c = c + lo + 1
    end do
  end function radius_count

  ! ------------------------------------------------------------------
  subroutine scan_row(u, p)
    integer, intent(in) :: u, p
    integer(int64) :: cle, clt, cfle, cflt, cex, rle, rlt, rfle, rflt, ble, blt, dum1, dum2
    real(real64) :: h, sc
    h = 2.0d0**(-p)
    sc = 4.0d0 * h * h
    call slide_counts(p, p, .true., 0, cle, clt)
    call slide_counts(p, p, .true., 1, cfle, cflt)
    call slide_counts(p, p, .false., 0, ble, blt)
    cex  = exact_count(p, .true.)
    rle  = radius_count(p, p, .true., .false., .false.)
    rlt  = radius_count(p, p, .true., .false., .true.)
    rfle = radius_count(p, p, .true., .true.,  .false.)
    rflt = radius_count(p, p, .true., .true.,  .true.)
    dum1 = cle - clt; dum2 = cfle - cflt
    write(u,'(i4,13(1x,f11.6))') p, (sc*cle - PI)/h, (sc*clt - PI)/h, (sc*cfle - PI)/h, &
         (sc*cflt - PI)/h, (sc*cex - PI)/h, (sc*rle - PI)/h, (sc*rlt - PI)/h, &
         (sc*rfle - PI)/h, (sc*rflt - PI)/h, real(dum1, real64)*h, real(dum2, real64)*h, &
         (sc*ble - PI)/h, (sc*blt - PI)/h
    flush(u)
    write(*,'(a,i3)') 'scan p =', p
  end subroutine scan_row

  ! ------------------------------------------------------------------
  ! the emulated arithmetic must agree bit for bit with native REAL*4
  ! (this file is compiled with -ffp-contract=off, so x*x, 1-t, t+y*y
  ! are separately rounded; the fused forms are built explicitly)
  subroutine native_crosscheck()
    integer(int64) :: k, bad_u, bad_f, bad_r, bad_rf, i
    real(real32) :: x4, y4, g4, gf4, s4, sf4
    real(real64) :: x, y
    integer(int64) :: st
    bad_u = 0; bad_f = 0
    do k = 0, 2_int64**24 - 1
       x4 = real(k, real32) * 2.0_real32**(-24)
       x  = real(x4, real64)
       g4  = sqrt(1.0_real32 - x4*x4)
       gf4 = sqrt(real(1.0d0 - x*x, real32))
       if (real(g4, real64)  /= g_slide(x, 24, .false.)) bad_u = bad_u + 1
       if (real(gf4, real64) /= g_slide(x, 24, .true.))  bad_f = bad_f + 1
    end do
    bad_r = 0; bad_rf = 0
    st = 12345_int64
    do i = 1, 20000000_int64                  ! random (k,l) pairs from an LCG
       st = iand(6364136223846793005_int64*st + 1442695040888963407_int64, huge(st))
       x4 = real(shiftr(st, 39), real32) * 2.0_real32**(-24)
       st = iand(6364136223846793005_int64*st + 1442695040888963407_int64, huge(st))
       y4 = real(shiftr(st, 39), real32) * 2.0_real32**(-24)
       x = real(x4, real64); y = real(y4, real64)
       s4  = x4*x4 + y4*y4
       sf4 = real(x*x + real(y4*y4, real64), real32)
       if (real(s4, real64)  /= s_radius(x, y, 24, .false.)) bad_r = bad_r + 1
       if (real(sf4, real64) /= s_radius(x, y, 24, .true.))  bad_rf = bad_rf + 1
    end do
    write(*,'(a,4i8)') 'native REAL*4 vs emulated p=24 mismatches (slide unf/fus, radius unf/fus):', &
         bad_u, bad_f, bad_r, bad_rf
    if (bad_u + bad_f + bad_r + bad_rf /= 0) stop 'emulation does not match REAL*4'
  end subroutine native_crosscheck

end program exact_limit
