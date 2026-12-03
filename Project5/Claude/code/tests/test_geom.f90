!=======================================================================
! test_geom.f90 -- unit tests of the periodic-lattice geometry routines
!   1. track-length fractions along long free flights (with face wrapping)
!      must equal the region volume fractions (sphere and rod cells)
!   2. mean chord length through the fuel sphere = 4R/3 (Cauchy)
!   3. the unwrapped (absolute) position after many wraps equals the
!      straight-line position p0 + L u
! Build: make tests/test_geom ; run: build/test_geom
!=======================================================================
program test_geom
  use mc_kinds
  use mc_params, only: geom
  use mc_geom
  implicit none
  interface
    function urand() result(u)
      double precision :: u
    end function urand
    subroutine rng_seed(s)
      integer, intent(in) :: s
    end subroutine rng_seed
  end interface
  integer :: nfail = 0
  call rng_seed(2718)

  geom = 'sphere'
  call set_geometry(20.955_dp, 4.375_dp, 0.0_dp, 0.0_dp)
  call fractions_test('sphere P=20.955 R=4.375', 3)
  call set_geometry(9.0_dp, 4.375_dp, 0.0_dp, 0.0_dp)
  call fractions_test('sphere P=9.0 R=4.375 (tight)', 3)

  geom = 'rod'
  call set_geometry(1.26_dp, 0.4096_dp, 0.418_dp, 0.475_dp)
  call fractions_test('rod P=1.26 pellet/gap/clad', 2)
  call set_geometry(0.96_dp, 0.4096_dp, 0.418_dp, 0.475_dp)
  call fractions_test('rod P=0.96 (tight)', 2)

  if (nfail == 0) then
    write(*, '(a)') 'ALL GEOMETRY TESTS PASSED'
  else
    write(*, '(a,i3,a)') 'GEOMETRY TESTS: ', nfail, ' FAILURES'
    stop 1
  end if

contains

  subroutine iso(u)
    real(dp), intent(out) :: u(3)
    real(dp) :: mu, ph, s
    mu = 2.0_dp*urand() - 1.0_dp; ph = 2.0_dp*PI*urand(); s = sqrt(1.0_dp - mu*mu)
    u = [s*cos(ph), s*sin(ph), mu]
  end subroutine iso

  subroutine fractions_test(label, naxes)
    character(len=*), intent(in) :: label
    integer, intent(in) :: naxes
    integer :: ray, reg, iface, ncell(3), nchord, nray, i, prev
    real(dp) :: p(3), u(3), p0(3), d, ltot, lreg(4), lmax, chord, schord, err, pabs(3), maxdev
    real(dp) :: vf(4), frac(4), tol
    nray = 400; lmax = 4000.0_dp
    lreg = 0.0_dp; ltot = 0.0_dp; schord = 0.0_dp; nchord = 0; maxdev = 0.0_dp
    do ray = 1, nray
      do i = 1, 3
        p(i) = (2.0_dp*urand() - 1.0_dp)*h
      end do
      if (naxes == 2) p(3) = 0.0_dp
      call iso(u)
      p0 = p; ncell = 0
      reg = region_of(p)
      d = 0.0_dp; chord = 0.0_dp; prev = reg
      block
        real(dp) :: l
        l = 0.0_dp
        do while (l < lmax)
          call dist_bound(p, u, reg, d, iface)
          if (d >= BIG) stop 'no boundary found'
          l = l + d; ltot = ltot + d; lreg(reg) = lreg(reg) + d
          if (reg == 1) chord = chord + d
          p = p + d*u
          if (iface /= 0) then
            call wrap(p, iface, ncell)
          else
            p = p + NUDGE*u
            prev = reg
            reg = region_of(p)
            if (prev == 1 .and. reg /= 1) then
              schord = schord + chord; nchord = nchord + 1; chord = 0.0_dp
            end if
            if (prev /= 1 .and. reg == 1) chord = 0.0_dp
          end if
        end do
        ! absolute position check: unwrapped coordinates vs straight line
        pabs = p + 2.0_dp*h*real(ncell, dp)
        if (naxes == 2) pabs(3) = p0(3) + l*u(3)
        maxdev = max(maxdev, sqrt(sum((pabs - (p0 + l*u))**2)))
      end block
    end do
    frac = lreg/ltot
    if (naxes == 3) then
      vf(1) = 4.0_dp/3.0_dp*PI*r1**3/(2.0_dp*h)**3; vf(2:3) = 0.0_dp; vf(4) = 1.0_dp - vf(1)
    else
      vf(1) = PI*r1**2/(2.0_dp*h)**2
      vf(2) = PI*(r2**2 - r1**2)/(2.0_dp*h)**2
      vf(3) = PI*(r3**2 - r2**2)/(2.0_dp*h)**2
      vf(4) = 1.0_dp - PI*r3**2/(2.0_dp*h)**2
    end if
    write(*, '(a)') '--- '//label
    write(*, '(a,4f10.6)') '   track fractions :', frac
    write(*, '(a,4f10.6)') '   volume fractions:', vf
    tol = 0.01_dp
    do i = 1, 4
      if (vf(i) > 0.0_dp) then
        err = abs(frac(i) - vf(i))/vf(i)
        if (err > tol) then
          write(*, '(a,i2,a,f8.4)') '   FAIL region', i, ' rel err', err; nfail = nfail + 1
        end if
      end if
    end do
    if (naxes == 3) then
      write(*, '(a,f10.5,a,f10.5,a,i8)') '   mean chord:', schord/max(nchord, 1), '   4R/3 =', 4.0_dp*r1/3.0_dp, &
           '  chords:', nchord
      if (abs(schord/max(nchord, 1) - 4.0_dp*r1/3.0_dp)/(4.0_dp*r1/3.0_dp) > 0.01_dp) then
        write(*, '(a)') '   FAIL chord'; nfail = nfail + 1
      end if
    end if
    write(*, '(a,es10.2,a)') '   max |unwrapped - straight line| =', maxdev, ' cm'
    if (maxdev > 1.0e-5_dp*lmax) then
      write(*, '(a)') '   FAIL unwrap'; nfail = nfail + 1
    end if
  end subroutine fractions_test
end program test_geom
