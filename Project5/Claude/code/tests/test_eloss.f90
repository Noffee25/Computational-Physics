!=======================================================================
! test_eloss.f90 -- sample the lab scattering angle returned by the class
! routine ELOSS and by ELOSSF (ATAN -> ATAN2) and compare with exact
! two-body kinematics for isotropic CM scattering:
!     <mu_lab> = 2/(3A),   E'/E = [1 + 2 A mu_cm + A^2]/(A+1)^2,
!     cos(theta_lab) = (1 + A mu_cm)/sqrt(1 + 2 A mu_cm + A^2)
! The EULER routine is applied to a fixed incoming direction so that the
! *effective* deflection (what the transport sees) is measured.
! Output: build/eloss_hist_A<A>.txt (histograms of mu_lab) + summary.
!=======================================================================
program test_eloss
  implicit none
  interface
    function urand() result(u)
      double precision :: u
    end function urand
    subroutine rng_seed(s)
      integer, intent(in) :: s
    end subroutine rng_seed
  end interface
  external :: ELOSS, ELOSSF, EULER, SET_ANUMBE
  integer, parameter :: NB = 40, NS = 4000000
  real :: alist(3) = [12.0, 16.0, 238.0]
  integer :: ia, i, ib, k, u
  real :: e, ang, eaft, ex, ey, ez, sx, sy, sz, a
  double precision :: mu, h(NB, 3), smu(3), sfr(3), sback(3), mucm, mul, frac
  character(len=64) :: fname
  call rng_seed(31415)
  write(*, '(a)') '     A | <mu_lab>: class    ATAN2  exactMC   2/(3A) | P(back): class  ATAN2  exact | <E''/E>: class   ATAN2   exact'
  do ia = 1, 3
    a = alist(ia)
    call SET_ANUMBE(a)
    h = 0; smu = 0; sfr = 0; sback = 0
    do i = 1, NS
      e = 1.0
      ! class ELOSS + EULER on direction +z
      call ELOSS(e, ang, eaft)
      ex = 0.0; ey = 0.0; ez = 1.0
      call EULER(ex, ey, ez, ang, sx, sy, sz)
      mu = sz
      call acc(1, mu, dble(eaft))
      ! corrected ELOSSF + EULER
      call ELOSSF(e, ang, eaft)
      ex = 0.0; ey = 0.0; ez = 1.0
      call EULER(ex, ey, ez, ang, sx, sy, sz)
      mu = sz
      call acc(2, mu, dble(eaft))
      ! exact kinematics, isotropic CM
      mucm = 2.0d0*urand() - 1.0d0
      mul = (1.0d0 + a*mucm)/sqrt(1.0d0 + 2.0d0*a*mucm + a*a)
      frac = (1.0d0 + 2.0d0*a*mucm + a*a)/(1.0d0 + a)**2
      call acc(3, mul, frac)
    end do
    write(*, '(f6.0,a,4f9.5,a,3f7.4,a,3f8.5)') a, ' |', smu/NS, 2.0d0/(3.0d0*a), '  |', sback/NS, '  |', sfr/NS
    write(fname, '(a,i0,a)') 'build/eloss_hist_A', nint(a), '.txt'
    open(newunit=u, file=trim(fname), status='replace')
    write(u, '(a)') '# mu_lab bin centre, pdf: class ELOSS, ELOSSF (ATAN2), exact isotropic-CM'
    do ib = 1, NB
      write(u, '(f9.4,3f11.5)') -1.0d0 + (ib - 0.5d0)*2.0d0/NB, (h(ib, k)/NS/(2.0d0/NB), k = 1, 3)
    end do
    close(u)
  end do
contains
  subroutine acc(k, m, f)
    integer, intent(in) :: k
    double precision, intent(in) :: m, f
    integer :: j
    j = int((m + 1.0d0)/2.0d0*NB) + 1
    j = max(1, min(NB, j))
    h(j, k) = h(j, k) + 1.0d0
    smu(k) = smu(k) + m
    sfr(k) = sfr(k) + f
    if (m < 0.0d0) sback(k) = sback(k) + 1.0d0
  end subroutine acc
end program test_eloss
