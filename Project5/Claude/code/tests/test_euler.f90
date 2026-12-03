!=======================================================================
! test_euler.f90 -- does the class EULER routine rotate an ARBITRARY
! incoming direction by exactly the requested polar angle?  For each of
! NS random isotropic incoming directions e and a fixed angle theta,
! compare  e . s  with cos(theta); also check |s| = 1 and that the
! azimuth is uniform.  Then: isotropic-lab scattering chains (ANGL =
! acos(2 rn - 1), as ELOSS does below 0.1 eV) must give <cos> between
! successive flight directions = 0 and an isotropic direction field.
!=======================================================================
program test_euler
  implicit none
  interface
    function urand() result(u)
      double precision :: u
    end function urand
    subroutine rng_seed(s)
      integer, intent(in) :: s
    end subroutine rng_seed
  end interface
  external :: EULER
  integer, parameter :: NS = 2000000
  real :: ex, ey, ez, sx, sy, sz, ang
  double precision :: mu, ph, s, dot, sdot, sdot2, maxerr, th(5), snorm, cnt(8), oct
  double precision :: m1, m2, mz, mxx
  integer :: i, it, nbad, io
  th = [0.3d0, 1.0d0, 1.5707963d0, 2.2d0, 3.0d0]
  call rng_seed(777)
  write(*, '(a)') ' theta   cos(theta)   <e.s>        rms(e.s - cos)  max|e.s-cos|  n(|err|>1e-3)  <|s|>'
  do it = 1, 5
    sdot = 0; sdot2 = 0; maxerr = 0; nbad = 0; snorm = 0
    do i = 1, NS
      mu = 2.0d0*urand() - 1.0d0; ph = 6.283185307179586d0*urand(); s = sqrt(1.0d0 - mu*mu)
      ex = real(s*cos(ph)); ey = real(s*sin(ph)); ez = real(mu)
      ang = real(th(it))
      call EULER(ex, ey, ez, ang, sx, sy, sz)
      dot = (dble(ex)*sx + dble(ey)*sy + dble(ez)*sz)/sqrt(dble(sx)**2 + dble(sy)**2 + dble(sz)**2)
      snorm = snorm + sqrt(dble(sx)**2 + dble(sy)**2 + dble(sz)**2)
      sdot = sdot + dot; sdot2 = sdot2 + (dot - cos(th(it)))**2
      maxerr = max(maxerr, abs(dot - cos(th(it))))
      if (abs(dot - cos(th(it))) > 1.0d-3) nbad = nbad + 1
    end do
    write(*, '(f6.3,2f12.6,2es14.4,i10,f10.6)') th(it), cos(th(it)), sdot/NS, sqrt(sdot2/NS), maxerr, nbad, snorm/NS
  end do
  ! chain of isotropic-lab scatters: direction statistics
  ex = 0.0; ey = 0.0; ez = 1.0
  m1 = 0; m2 = 0; mz = 0; mxx = 0; cnt = 0
  do i = 1, NS
    ang = acos(2.0*real(urand()) - 1.0)
    call EULER(ex, ey, ez, ang, sx, sy, sz)
    dot = (dble(ex)*sx + dble(ey)*sy + dble(ez)*sz)
    m1 = m1 + dot
    mz = mz + sz; mxx = mxx + dble(sx)**2
    io = 1 + merge(1, 0, sx > 0) + 2*merge(1, 0, sy > 0) + 4*merge(1, 0, sz > 0)
    cnt(io) = cnt(io) + 1
    s = sqrt(dble(sx)**2 + dble(sy)**2 + dble(sz)**2)
    ex = real(sx/s); ey = real(sy/s); ez = real(sz/s)
  end do
  write(*, '(a,f10.6,a)') ' isotropic chain: <cos(e_i, e_i+1)> = ', m1/NS, '   (expect 0)'
  write(*, '(a,f10.6,a,f10.6,a)') ' <s_z> = ', mz/NS, '  <s_x^2> = ', mxx/NS, '  (expect 0, 1/3)'
  write(*, '(a,8f8.4)') ' octant fractions (expect 0.125):', cnt/NS
end program test_euler
