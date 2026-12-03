!=======================================================================
!  lattice.f90  --  Monte Carlo neutron transport in reactor lattices
!
!  PHYS250 Homework 5, "Unleashing the Claude".
!
!  Re-uses the class subroutines, linked verbatim from class/*.f :
!     ENERGY  fission-neutron energy (Maxwellian, T = 1.4 MeV)
!     ELOSS   elastic-scattering kinematics (isotropic CM)
!     EULER   rotation of the flight direction by the scattering angle
!     XSECT   carbon elastic + absorption cross sections
!     RANDM   random numbers (class LCG, or a drop-in xoshiro256**)
!  plus ELOSSF (= ELOSS with ATAN -> ATAN2, see glue.f).
!
!  Modes (namelist &run in the file named on the command line):
!   'slab'    the original Part-1 slab problem, for validation
!   'course'  MODEL A: periodic lattice of BLACK fuel lumps (spheres or
!             long rods) in a moderator; class physics only.  A neutron
!             is born on a lump surface and is scored by its energy when
!             it next reaches ANY lump (the lattice analogue of the slab
!             "exit" tallies), or lost if captured in the moderator.
!   'keff'    MODEL B: full-physics infinite lattice (U-235, U-238, O-16,
!             H-1 from ENDF/B-VIII.0 tables; carbon from XSECT), power
!             iteration for k-infinity and the four factors.
!   'migrate' point fission source in an infinite homogeneous moderator:
!             Fermi age and thermal diffusion length.
!
!  Units: lengths cm, energies MeV (class convention), cross sections b.
!=======================================================================
module mc_kinds
  implicit none
  integer, parameter :: dp = kind(1.0d0)
  real(dp), parameter :: PI   = 3.14159265358979323846_dp
  real(dp), parameter :: AVOG = 6.02214076e23_dp
  real(dp), parameter :: BIG  = 1.0e30_dp
  real(dp), parameter :: ETH_CLASS = 1.0e-7_dp     ! ELOSS thermal cutoff (0.1 eV)
  real(dp), parameter :: VFAC = 1.3831e7_dp        ! v[m/s] = VFAC*sqrt(E[MeV])
end module mc_kinds

!=======================================================================
module mc_params
  use mc_kinds
  implicit none
  character(len=16)  :: mode = 'course'       ! slab | course | keff | migrate
  character(len=16)  :: geom = 'sphere'       ! sphere | rod | slab | homog
  character(len=16)  :: moderator = 'graphite'! graphite | water | none
  character(len=16)  :: water_xs = 'auto'     ! water xs: auto (course->analytic, else endf) | analytic | endf
  character(len=16)  :: fuel = 'UO2'          ! UO2 | Umetal
  character(len=16)  :: clad = 'none'         ! none | Zr
  character(len=16)  :: tfuel = '293.6'       ! temperature tag of U xs files
  character(len=16)  :: tmod  = '293.6'       ! temperature tag of H/O xs files
  character(len=256) :: datadir = '../data/xs'
  character(len=256) :: u235file = '../../u235fission.in'
  character(len=256) :: outprefix = 'run'
  real(dp) :: pitch = 20.955_dp               ! lattice pitch (cm)
  real(dp) :: pitch_list(1000) = -1.0_dp      ! course mode: pitches to scan
  real(dp) :: rfuel = 4.375_dp                ! fuel sphere / pellet radius (cm)
  real(dp) :: rgap  = 0.0_dp                  ! outer radius of gap (0 = none)
  real(dp) :: rclad = 0.0_dp                  ! outer radius of clad (0 = none)
  real(dp) :: rho_mod  = 1.62_dp              ! moderator density (g/cm3)
  real(dp) :: rho_fuel = 6.1_dp               ! fuel density (g/cm3)
  real(dp) :: rho_clad = 6.56_dp              ! clad density (g/cm3)
  real(dp) :: enrich = 0.00711_dp             ! U-235 WEIGHT fraction in U
  real(dp) :: amass_c = 12.0_dp               ! carbon atomic mass (class uses 12)
  real(dp) :: slabD(1000) = -1.0_dp           ! slab mode: thicknesses
  real(dp) :: ecut_th = 0.625e-6_dp           ! thermal group boundary (MeV)
  real(dp) :: ecut_fast = 0.1_dp              ! fast group boundary (MeV)
  real(dp) :: ecut_good = 5.0e-4_dp           ! course "good" threshold (500 eV)
  real(dp) :: homog_frac = -1.0_dp            ! homog: fuel volume fraction
                                              ! (<0: from the cell below)
  character(len=16) :: homog_cell = 'sphere'  ! homog: cell to smear (sphere|rod)
  integer  :: nhist = 10000                   ! course/slab/migrate histories
  integer  :: npercycle = 10000               ! keff: neutrons per cycle
  integer  :: ninactive = 20, nactive = 100   ! keff: cycles
  integer  :: seed = 12345
  integer  :: ntraj = 0                       ! histories to dump (trajectories)
  integer  :: nmesh = 48                      ! voxel mesh per axis (keff)
  integer  :: maxcoll = 2000000               ! safety cap per history
  logical  :: eloss_fix = .false.             ! use ELOSSF (ATAN2) instead of ELOSS
  logical  :: lambert = .false.               ! course: cosine-law surface source
  logical  :: tallies = .true.                ! keff: spectra / maps
  ! ---- finite pile (CP-1): sphere lattice inside a truncated ellipsoid
  logical  :: pile = .false.
  real(dp) :: pile_a = 388.0_dp, pile_c = 309.0_dp   ! semi-axes (cm)
  real(dp) :: pile_zc = 0.0_dp                ! z of the ellipsoid centre (lattice frame)
  real(dp) :: pile_ztop = 1.0e30_dp           ! truncation plane (top of the last layer)
  real(dp) :: pile_skin = 0.0_dp              ! lump-free graphite thickness at the surface
  real(dp) :: pile_rmetal = 0.0_dp            ! cells with |centre| < rmetal hold metal lumps
  real(dp) :: rmetal_lump = 3.296_dp          ! metal-lump radius (cm)
  real(dp) :: rho_metal = 18.0_dp             ! metal-lump density (g/cm3)
  ! ---- CP-1 as built: 13-ft sphere resting on the floor, sides cut by the
  !      24 ft 2 in square, top flattened (Fermi 1952, Fig. 1); convex body
  character(len=16) :: pile_shape = 'ellipsoid' ! ellipsoid | cp1
  real(dp) :: pile_zbot = -15.71625_dp        ! cp1: floor; lump layers centred at z = 0, a, 2a, ...
  integer  :: pile_layers = 57                ! cp1: completed layers (z_top = zbot + layers*a/2)
  real(dp) :: pile_r0 = 396.24_dp             ! cp1: planned sphere radius (13 ft)
  real(dp) :: pile_half = 368.30_dp           ! cp1: half-side of the square (24 ft 2 in / 2)
  integer  :: prof_n = 0                      ! cp1: knots of the flattened-top profile R(z)
  real(dp) :: prof_z(16) = 0.0_dp, prof_r(16) = 0.0_dp
  real(dp) :: pile_mz = 0.0_dp                ! z of the centre of the metal-lump region
  ! ---- thermal neutrons: 'class' = ELOSS convention (E -> 0.02 eV below 0.1 eV),
  !      'maxwell' = re-sample E from a Maxwellian flux spectrum at t_thermal
  character(len=16) :: thermal = 'class'
  real(dp) :: t_thermal = 293.6_dp            ! K
  ! ---- graphite impurity: extra 1/v absorption per carbon atom (mb at 0.0253 eV),
  !      e.g. 0.63 mb turns class carbon (3.97 mb) into CP-1 AGOT (about 4.6 mb)
  real(dp) :: c_impurity_mb = 0.0_dp
  ! ---- explicit number densities (atoms/b-cm) override rho/enrich if > 0
  real(dp) :: nd_u235 = -1.0_dp, nd_u238 = -1.0_dp, nd_ofuel = -1.0_dp
  real(dp) :: nd_h = -1.0_dp, nd_ow = -1.0_dp, nd_zr = -1.0_dp, nd_c = -1.0_dp
  namelist /run/ mode, geom, moderator, water_xs, fuel, clad, tfuel, tmod,   &
       datadir, u235file, outprefix, pitch, pitch_list, rfuel, rgap, rclad,   &
       rho_mod, rho_fuel, rho_clad, enrich, amass_c, slabD, ecut_th,          &
       ecut_fast, ecut_good, homog_frac, nhist, npercycle, ninactive,         &
       nactive, seed, ntraj, nmesh, maxcoll, eloss_fix, lambert, tallies, homog_cell, &
       pile, pile_a, pile_c, pile_zc, pile_ztop, pile_skin, pile_rmetal, rmetal_lump, rho_metal, &
       nd_u235, nd_u238, nd_ofuel, nd_h, nd_ow, nd_zr, nd_c, &
       pile_shape, pile_zbot, pile_layers, pile_r0, pile_half, prof_n, prof_z, prof_r, pile_mz, &
       thermal, t_thermal, c_impurity_mb
end module mc_params

!=======================================================================
!  Random numbers / class-routine interfaces
!=======================================================================
module mc_ext
  use mc_kinds
  implicit none
  interface
    function urand() result(u)
      double precision :: u
    end function urand
    subroutine rng_seed(s)
      integer, intent(in) :: s
    end subroutine rng_seed
    subroutine rng_name(name)
      character(len=*), intent(out) :: name
    end subroutine rng_name
  end interface
  external :: ENERGY, ELOSS, ELOSSF, EULER, XSECT, RANDM, SET_ANUMBE
  logical  :: th_maxwell = .false.     ! thermal = 'maxwell'
  real(dp) :: kt_th = 2.53e-8_dp       ! kT of the thermal Maxwellian (MeV)
contains
  ! fission-spectrum energy from the class routine ENERGY
  function sample_fission_energy() result(e)
    real(dp) :: e
    real :: es
    call ENERGY(es)
    e = real(es, dp)
  end function sample_fission_energy

  ! isotropic unit vector
  subroutine iso_dir(u)
    real(dp), intent(out) :: u(3)
    real(dp) :: mu, ph, s
    mu = 2.0_dp*urand() - 1.0_dp
    ph = 2.0_dp*PI*urand()
    s = sqrt(max(0.0_dp, 1.0_dp - mu*mu))
    u = [s*cos(ph), s*sin(ph), mu]
  end subroutine iso_dir

  ! rotate direction u by polar angle th (random azimuth) with class EULER
  subroutine euler_rotate(u, th)
    real(dp), intent(inout) :: u(3)
    real(dp), intent(in) :: th
    real :: ex, ey, ez, ang, sx, sy, sz
    real(dp) :: n
    n = sqrt(sum(u*u)); u = u/n
    ex = real(u(1)); ey = real(u(2)); ez = real(u(3)); ang = real(th)
    call EULER(ex, ey, ez, ang, sx, sy, sz)
    u = [real(sx, dp), real(sy, dp), real(sz, dp)]
    n = sqrt(sum(u*u)); u = u/n
  end subroutine euler_rotate

  ! elastic scatter on a target of mass number a with the class routines:
  ! ELOSS (or ELOSSF) for the energy and lab angle, EULER for the direction
  subroutine class_scatter(a, e, u, fix)
    real(dp), intent(in) :: a
    real(dp), intent(inout) :: e, u(3)
    logical, intent(in) :: fix
    real :: es, angl, eaft
    call SET_ANUMBE(real(a))
    es = real(e)
    if (fix) then
      call ELOSSF(es, angl, eaft)
    else
      call ELOSS(es, angl, eaft)
    end if
    ! single-precision edge case (RN1 -> 1 gives ACOS(1+ulp)=NaN): the
    ! limit is a head-on collision, theta_CM = pi
    if (angl /= angl) angl = merge(real(PI), 0.0, fix)
    e = real(eaft, dp)
    ! optional: thermal neutrons in equilibrium with the moderator (flux
    ! spectrum E exp(-E/kT), i.e. a Gamma(2,kT) variate) instead of 0.02 eV
    if (th_maxwell .and. es < 1.0e-7) e = -kt_th*log(urand()*urand())
    call euler_rotate(u, real(angl, dp))
  end subroutine class_scatter
end module mc_ext

!=======================================================================
!  Cross sections
!=======================================================================
module mc_xs
  use mc_kinds
  use mc_ext
  implicit none
  integer, parameter :: K_TABLE = 0, K_CLASSC = 1, K_WATERH = 2, K_WATERO = 3, K_CONST = 4
  type nuclide_t
    character(len=8) :: name = ''
    integer  :: kind = K_TABLE
    real(dp) :: a = 1.0_dp          ! mass number used in ELOSS (class convention)
    real(dp) :: awr = 1.0_dp        ! mass ratio for inelastic kinematics
    integer  :: n = 0
    real(dp), allocatable :: e(:), st(:), sel(:), sc(:), sf(:), so(:)
    integer  :: nnu = 0
    real(dp), allocatable :: enu(:), nu(:)
    integer  :: nlev = 0, ninel = 0, nth = 0
    real(dp), allocatable :: qlev(:), einel(:), sinel(:,:), eth(:), theta(:)
    real(dp) :: c_el = 0.0_dp, c_ab = 0.0_dp   ! K_CONST: elastic, 1/v absorption at 0.0253 eV
  end type nuclide_t
  integer, parameter :: MAXNUC = 12
  type(nuclide_t), target :: nucs(MAXNUC)
  integer :: nnuc = 0
  ! course-mode U-235 fission table
  integer :: nu235 = 0
  real(dp), allocatable :: eu235(:), su235(:)
contains

  integer function locate(x, n, v) result(i)
    ! largest i with x(i) <= v (1 <= i <= n-1), x ascending
    integer, intent(in) :: n
    real(dp), intent(in) :: x(n), v
    integer :: lo, hi, mid
    if (v <= x(1)) then; i = 1; return; end if
    if (v >= x(n)) then; i = n - 1; return; end if
    lo = 1; hi = n
    do while (hi - lo > 1)
      mid = (lo + hi)/2
      if (x(mid) <= v) then; lo = mid; else; hi = mid; end if
    end do
    i = lo
  end function locate

  real(dp) function interp(x, y, n, v)
    integer, intent(in) :: n
    real(dp), intent(in) :: x(n), y(n), v
    integer :: i
    real(dp) :: f
    i = locate(x, n, v)
    f = (v - x(i))/(x(i+1) - x(i))
    f = min(1.0_dp, max(0.0_dp, f))
    interp = y(i) + f*(y(i+1) - y(i))
  end function interp

  logical function file_exists(path)
    character(len=*), intent(in) :: path
    inquire(file=trim(path), exist=file_exists)
  end function file_exists

  ! count data lines (non-blank, not starting with '#')
  integer function count_data_lines(path) result(n)
    character(len=*), intent(in) :: path
    character(len=1024) :: line
    integer :: u, ios
    n = 0
    open(newunit=u, file=trim(path), status='old', action='read')
    do
      read(u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      line = adjustl(line)
      if (len_trim(line) == 0) cycle
      if (line(1:1) == '#') cycle
      n = n + 1
    end do
    close(u)
  end function count_data_lines

  integer function add_nuclide(name, kind, a, awr) result(k)
    character(len=*), intent(in) :: name
    integer, intent(in) :: kind
    real(dp), intent(in) :: a, awr
    nnuc = nnuc + 1
    if (nnuc > MAXNUC) stop 'too many nuclides'
    k = nnuc
    nucs(k)%name = name; nucs(k)%kind = kind; nucs(k)%a = a; nucs(k)%awr = awr
  end function add_nuclide

  ! load xs_<NUC>_<T>K.dat (6 columns: E total elastic capture fission other)
  subroutine load_table(k, path)
    integer, intent(in) :: k
    character(len=*), intent(in) :: path
    character(len=1024) :: line
    integer :: u, ios, n, i
    real(dp) :: v(6)
    if (.not. file_exists(path)) then
      write(*,*) 'missing cross-section file: ', trim(path); stop 1
    end if
    n = count_data_lines(path)
    associate (q => nucs(k))
      q%n = n
      allocate(q%e(n), q%st(n), q%sel(n), q%sc(n), q%sf(n), q%so(n))
      open(newunit=u, file=trim(path), status='old', action='read')
      i = 0
      do
        read(u, '(a)', iostat=ios) line
        if (ios /= 0) exit
        line = adjustl(line)
        if (len_trim(line) == 0) cycle
        if (line(1:1) == '#') cycle
        read(line, *) v
        i = i + 1
        q%e(i) = v(1); q%st(i) = v(2); q%sel(i) = v(3)
        q%sc(i) = v(4); q%sf(i) = v(5); q%so(i) = v(6)
      end do
      close(u)
      ! enforce total = sum of partials (tables are built that way)
      q%st = q%sel + q%sc + q%sf + q%so
      do i = 2, n
        if (q%e(i) <= q%e(i-1)) then
          write(*,*) 'non-ascending energy grid in ', trim(path), i; stop 1
        end if
      end do
    end associate
  end subroutine load_table

  subroutine load_nubar(k, path)
    integer, intent(in) :: k
    character(len=*), intent(in) :: path
    character(len=1024) :: line
    integer :: u, ios, n, i
    if (.not. file_exists(path)) return
    n = count_data_lines(path)
    allocate(nucs(k)%enu(n), nucs(k)%nu(n)); nucs(k)%nnu = n
    open(newunit=u, file=trim(path), status='old', action='read')
    i = 0
    do
      read(u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      line = adjustl(line)
      if (len_trim(line) == 0) cycle
      if (line(1:1) == '#') cycle
      i = i + 1
      read(line, *) nucs(k)%enu(i), nucs(k)%nu(i)
    end do
    close(u)
  end subroutine load_nubar

  ! inelastic level file (see data/README.md):  NLEV n / Q q... CONT / E s...
  subroutine load_inel(k, path, path91)
    integer, intent(in) :: k
    character(len=*), intent(in) :: path, path91
    character(len=4096) :: line
    character(len=16) :: tag
    integer :: u, ios, n, i, nl, nrow
    if (.not. file_exists(path)) return
    open(newunit=u, file=trim(path), status='old', action='read')
    nl = -1; nrow = 0
    do
      read(u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      line = adjustl(line)
      if (len_trim(line) == 0) cycle
      if (line(1:1) == '#') cycle
      if (line(1:4) == 'NLEV') then
        read(line, *) tag, nl
      else if (line(1:1) == 'Q') then
        cycle
      else
        nrow = nrow + 1
      end if
    end do
    close(u)
    if (nl < 0 .or. nrow < 2) return
    associate (q => nucs(k))
      q%nlev = nl; q%ninel = nrow
      allocate(q%qlev(nl), q%einel(nrow), q%sinel(nrow, nl+1))
      open(newunit=u, file=trim(path), status='old', action='read')
      i = 0
      do
        read(u, '(a)', iostat=ios) line
        if (ios /= 0) exit
        line = adjustl(line)
        if (len_trim(line) == 0) cycle
        if (line(1:1) == '#') cycle
        if (line(1:4) == 'NLEV') cycle
        if (line(1:1) == 'Q') then
          read(line(2:), *) q%qlev
          cycle
        end if
        i = i + 1
        read(line, *) q%einel(i), q%sinel(i, :)
      end do
      close(u)
    end associate
    if (.not. file_exists(path91)) return
    n = count_data_lines(path91)
    allocate(nucs(k)%eth(n), nucs(k)%theta(n)); nucs(k)%nth = n
    open(newunit=u, file=trim(path91), status='old', action='read')
    i = 0
    do
      read(u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      line = adjustl(line)
      if (len_trim(line) == 0) cycle
      if (line(1:1) == '#') cycle
      i = i + 1
      read(line, *) nucs(k)%eth(i), nucs(k)%theta(i)
    end do
    close(u)
  end subroutine load_inel

  real(dp) function nubar(k, e)
    integer, intent(in) :: k
    real(dp), intent(in) :: e
    if (nucs(k)%nnu > 1) then
      nubar = interp(nucs(k)%enu, nucs(k)%nu, nucs(k)%nnu, e)
    else if (nucs(k)%name(1:4) == 'U238') then
      nubar = 2.30_dp + 0.15_dp*e
    else
      nubar = 2.43_dp + 0.1_dp*e
    end if
  end function nubar

  ! microscopic cross sections (barns) of nuclide k at energy e (MeV)
  subroutine micro(k, e, st, sel, sc, sf, so)
    integer, intent(in) :: k
    real(dp), intent(in) :: e
    real(dp), intent(out) :: st, sel, sc, sf, so
    real :: es, xel, xab
    integer :: i
    real(dp) :: f
    select case (nucs(k)%kind)
    case (K_TABLE)
      associate (q => nucs(k))
        i = locate(q%e, q%n, e)
        f = (e - q%e(i))/(q%e(i+1) - q%e(i))
        f = min(1.0_dp, max(0.0_dp, f))
        sel = q%sel(i) + f*(q%sel(i+1) - q%sel(i))
        sc  = q%sc(i)  + f*(q%sc(i+1)  - q%sc(i))
        sf  = q%sf(i)  + f*(q%sf(i+1)  - q%sf(i))
        so  = q%so(i)  + f*(q%so(i+1)  - q%so(i))
      end associate
    case (K_CLASSC)
      es = real(e)
      call XSECT(es, xel, xab)
      sel = real(xel, dp)*1.0e24_dp; sc = real(xab, dp)*1.0e24_dp
      sf = 0.0_dp; so = 0.0_dp
    case (K_WATERH)
      call water_h_analytic(e, sel, sc); sf = 0.0_dp; so = 0.0_dp
    case (K_WATERO)
      call water_o_analytic(e, sel, sc); sf = 0.0_dp; so = 0.0_dp
    case (K_CONST)
      sel = nucs(k)%c_el
      sc = nucs(k)%c_ab*sqrt(2.53e-8_dp/max(e, 1.0e-12_dp))
      sf = 0.0_dp; so = 0.0_dp
    end select
    st = sel + sc + sf + so
  end subroutine micro

  ! ---- course-mode water: free-atom n-p scattering from effective-range
  !      theory (singlet + triplet), 1/v capture (0.332 b at 2200 m/s)
  subroutine water_h_analytic(e, sel, sc)
    real(dp), intent(in) :: e
    real(dp), intent(out) :: sel, sc
    real(dp), parameter :: at = 5.424_dp, rt = 1.759_dp, as = -23.74_dp, rs = 2.75_dp
    real(dp) :: k2, dt, ds
    k2 = 0.012065_dp*e          ! CM wavenumber^2 in fm^-2 (E in MeV)
    dt = -1.0_dp/at + 0.5_dp*rt*k2
    ds = -1.0_dp/as + 0.5_dp*rs*k2
    sel = (3.0_dp*PI/(k2 + dt*dt) + PI/(k2 + ds*ds))*0.01_dp   ! fm^2 -> b
    sc = 0.332_dp*sqrt(2.53e-8_dp/max(e, 1.0e-12_dp))
  end subroutine water_h_analytic

  ! ---- course-mode oxygen: 3.8 b below 0.4 MeV, smooth fall-off above
  !      (an average through the MeV resonances), 1/v capture 0.19 mb
  subroutine water_o_analytic(e, sel, sc)
    real(dp), intent(in) :: e
    real(dp), intent(out) :: sel, sc
    if (e < 0.4_dp) then
      sel = 3.8_dp
    else
      sel = 3.8_dp*(e/0.4_dp)**(-0.45_dp)
    end if
    sc = 1.9e-4_dp*sqrt(2.53e-8_dp/max(e, 1.0e-12_dp))
  end subroutine water_o_analytic

  ! ---- the course U-235 fission table (u235fission.in), lin-lin interp
  subroutine load_u235_course(path)
    character(len=*), intent(in) :: path
    integer :: u, ios, n, i
    real(dp) :: a, b
    if (.not. file_exists(path)) then
      write(*,*) 'missing ', trim(path); stop 1
    end if
    n = 0
    open(newunit=u, file=trim(path), status='old', action='read')
    do
      read(u, *, iostat=ios) a, b
      if (ios /= 0) exit
      n = n + 1
    end do
    close(u)
    allocate(eu235(n), su235(n)); nu235 = n
    open(newunit=u, file=trim(path), status='old', action='read')
    do i = 1, n
      read(u, *) eu235(i), su235(i)
    end do
    close(u)
  end subroutine load_u235_course

  real(dp) function sigf_course(e)
    real(dp), intent(in) :: e
    sigf_course = interp(eu235, su235, nu235, e)
  end function sigf_course
end module mc_xs

!=======================================================================
!  Materials: region 1 fuel, 2 gap, 3 clad, 4 moderator
!=======================================================================
module mc_mat
  use mc_kinds
  use mc_xs
  implicit none
  integer, parameter :: NREG = 4
  type material_t
    integer :: n = 0
    integer :: inuc(8) = 0
    real(dp) :: dens(8) = 0.0_dp     ! atoms / (barn cm)
  end type material_t
  type(material_t) :: mats(NREG)
  integer :: iU235 = 0, iU238 = 0, iO16 = 0, iH1 = 0, iC = 0, iZr = 0, iOw = 0
  ! cache for the current macroscopic evaluation
  integer :: c_reg = -1
  real(dp) :: c_e = -1.0_dp, c_sigt = 0.0_dp, c_sigc = 0.0_dp
  real(dp) :: c_mst(8), c_msel(8), c_msc(8), c_msf(8), c_mso(8)
contains
  subroutine mat_add(r, k, d)
    integer, intent(in) :: r, k
    real(dp), intent(in) :: d
    integer :: i
    do i = 1, mats(r)%n
      if (mats(r)%inuc(i) == k) then
        mats(r)%dens(i) = mats(r)%dens(i) + d; return
      end if
    end do
    mats(r)%n = mats(r)%n + 1
    mats(r)%inuc(mats(r)%n) = k; mats(r)%dens(mats(r)%n) = d
  end subroutine mat_add

  ! macroscopic cross sections of region r at energy e (cached)
  subroutine macro(r, e)
    integer, intent(in) :: r
    real(dp), intent(in) :: e
    integer :: i
    real(dp) :: d
    if (r == c_reg .and. e == c_e) return
    c_reg = r; c_e = e; c_sigt = 0.0_dp; c_sigc = 0.0_dp
    do i = 1, mats(r)%n
      call micro(mats(r)%inuc(i), e, c_mst(i), c_msel(i), c_msc(i), c_msf(i), c_mso(i))
      d = mats(r)%dens(i)
      c_sigt = c_sigt + d*c_mst(i)
      c_sigc = c_sigc + d*(c_msc(i) + c_msf(i))
    end do
  end subroutine macro

  subroutine invalidate_cache()
    c_reg = -1; c_e = -1.0_dp
  end subroutine invalidate_cache
end module mc_mat

!=======================================================================
!  Geometry (cell-local coordinates, cell = [-h,h]^3 or [-h,h]^2 x R)
!=======================================================================
module mc_geom
  use mc_kinds
  use mc_params, only: geom, pile, pile_a, pile_c, pile_zc, pile_ztop, pile_skin, &
       pile_rmetal, rmetal_lump, pile_shape, pile_zbot, pile_layers, pile_r0, pile_half, &
       prof_n, prof_z, prof_r, pile_mz
  implicit none
  logical  :: cp1shape = .false.
  real(dp) :: p_ztop = 1.0e30_dp, p_sz = 0.0_dp
  integer :: gcell(3) = 0               ! current lattice cell (finite-pile mode)
  integer, parameter :: G_SPHERE = 1, G_ROD = 2, G_SLAB = 3, G_HOMOG = 4
  integer :: igeom = G_SPHERE
  real(dp) :: h = 10.0_dp               ! half pitch
  real(dp) :: r1 = 4.375_dp, r2 = 4.375_dp, r3 = 4.375_dp  ! fuel, gap, clad radii
  real(dp), parameter :: NUDGE = 1.0e-9_dp
contains
  subroutine set_geometry(pitch, rf, rg, rc)
    real(dp), intent(in) :: pitch, rf, rg, rc
    select case (trim(geom))
    case ('sphere'); igeom = G_SPHERE
    case ('rod');    igeom = G_ROD
    case ('slab');   igeom = G_SLAB
    case ('homog');  igeom = G_HOMOG
    case default; stop 'unknown geom'
    end select
    h = 0.5_dp*pitch
    r1 = rf
    r2 = max(rg, r1)
    r3 = max(rc, r2)
    if ((igeom == G_SPHERE .or. igeom == G_ROD) .and. 2.0_dp*r3 >= pitch) &
      stop 'lump does not fit in the cell (2r >= pitch)'
  end subroutine set_geometry

  ! finite pile set-up (call after set_geometry)
  subroutine set_pile()
    cp1shape = trim(pile_shape) == 'cp1'
    if (cp1shape) then
      p_ztop = pile_zbot + real(pile_layers, dp)*h
      p_sz = pile_zbot + pile_r0
    else
      p_ztop = pile_ztop
    end if
  end subroutine set_pile

  ! cp1 shape: radius of the horizontal section at height z = min(sphere, cap)
  real(dp) function rprof(z)
    real(dp), intent(in) :: z
    real(dp) :: rs, rc, t
    integer :: i
    rs = pile_r0**2 - (z - p_sz)**2
    rprof = 0.0_dp
    if (rs > 0.0_dp) rprof = sqrt(rs)
    if (prof_n >= 2) then
      i = 1
      do while (i < prof_n - 1 .and. z > prof_z(i + 1))
        i = i + 1
      end do
      t = (z - prof_z(i))/(prof_z(i + 1) - prof_z(i))
      rc = prof_r(i) + t*(prof_r(i + 1) - prof_r(i))
      rprof = max(0.0_dp, min(rprof, rc))
    end if
  end function rprof

  ! cp1 shape: is q inside the body shrunk horizontally by skin?
  logical function in_body(q, skin)
    real(dp), intent(in) :: q(3), skin
    in_body = .false.
    if (q(3) <= pile_zbot .or. q(3) >= p_ztop) return
    if (max(abs(q(1)), abs(q(2))) >= pile_half - skin) return
    if (sqrt(q(1)**2 + q(2)**2) >= rprof(q(3)) - skin) return
    in_body = .true.
  end function in_body

  ! finite pile: 0 = graphite only, 1 = oxide lump, 2 = metal lump
  integer function celltype(nc)
    integer, intent(in) :: nc(3)
    real(dp) :: c(3), a, cc
    c = 2.0_dp*h*real(nc, dp)
    if (cp1shape) then
      celltype = 0
      ! the lump-bearing layer [c-h/2, c+h/2] must be above the floor and completed
      if (c(3) - 0.5_dp*h < pile_zbot - 1.0e-9_dp) return
      if (c(3) + 0.5_dp*h > p_ztop + 1.0e-9_dp) return
      if (.not. in_body(c, pile_skin)) return
      celltype = 1
      if (sqrt(c(1)**2 + c(2)**2 + (c(3) - pile_mz)**2) < pile_rmetal) celltype = 2
      return
    end if
    c(3) = c(3) - pile_zc
    a = pile_a - pile_skin; cc = pile_c - pile_skin
    celltype = 0
    if ((c(1)**2 + c(2)**2)/a**2 + c(3)**2/cc**2 >= 1.0_dp) return
    if (c(3) + pile_zc > pile_ztop - pile_skin - h) return
    celltype = 1
    if (sqrt(sum(c*c)) < pile_rmetal) celltype = 2
  end function celltype

  logical function inside_pile(pa)
    real(dp), intent(in) :: pa(3)
    real(dp) :: z
    if (cp1shape) then
      inside_pile = in_body(pa, 0.0_dp)
      return
    end if
    z = pa(3) - pile_zc
    inside_pile = (pa(1)**2 + pa(2)**2)/pile_a**2 + z**2/pile_c**2 < 1.0_dp .and. pa(3) < pile_ztop
  end function inside_pile

  ! finite pile: number of oxide (n1) and metal (n2) lumps
  subroutine count_cells(n1, n2)
    integer, intent(out) :: n1, n2
    integer :: ix, iy, iz, nxy, iz0, iz1, t
    real(dp) :: zlo, zhi
    n1 = 0; n2 = 0
    if (cp1shape) then
      nxy = ceiling(pile_half/(2.0_dp*h)) + 1; zlo = pile_zbot; zhi = p_ztop
    else
      nxy = ceiling(pile_a/(2.0_dp*h)) + 1; zlo = pile_zc - pile_c; zhi = min(pile_zc + pile_c, pile_ztop)
    end if
    iz0 = floor(zlo/(2.0_dp*h)) - 1; iz1 = ceiling(zhi/(2.0_dp*h)) + 1
    do iz = iz0, iz1
      do iy = -nxy, nxy
        do ix = -nxy, nxy
          t = celltype([ix, iy, iz])
          if (t == 1) n1 = n1 + 1
          if (t == 2) n2 = n2 + 1
        end do
      end do
    end do
  end subroutine count_cells

  real(dp) function lump_radius(t)
    integer, intent(in) :: t
    select case (t)
    case (1); lump_radius = r1
    case (2); lump_radius = rmetal_lump
    case default; lump_radius = 0.0_dp
    end select
  end function lump_radius

  integer function region_of(p)
    real(dp), intent(in) :: p(3)
    real(dp) :: q, rl
    integer :: t
    select case (igeom)
    case (G_SPHERE)
      q = p(1)**2 + p(2)**2 + p(3)**2
      if (pile) then
        t = celltype(gcell); rl = lump_radius(t)
        region_of = 4
        if (t > 0 .and. q < rl*rl) region_of = t
        return
      end if
      if (q < r1*r1) then; region_of = 1; else; region_of = 4; end if
    case (G_ROD)
      q = p(1)**2 + p(2)**2
      if (q < r1*r1) then; region_of = 1
      else if (q < r2*r2) then; region_of = 2
      else if (q < r3*r3) then; region_of = 3
      else; region_of = 4; end if
    case default
      region_of = 4
    end select
  end function region_of

  ! distance to a sphere (radius r, centred at origin) along u
  real(dp) function dsphere(p, u, r, inside)
    real(dp), intent(in) :: p(3), u(3), r
    logical, intent(in) :: inside
    real(dp) :: b, c, disc
    b = p(1)*u(1) + p(2)*u(2) + p(3)*u(3)
    c = p(1)**2 + p(2)**2 + p(3)**2 - r*r
    disc = b*b - c
    dsphere = BIG
    if (inside) then
      dsphere = -b + sqrt(max(disc, 0.0_dp))
    else if (b < 0.0_dp .and. disc > 0.0_dp) then
      dsphere = -b - sqrt(disc)
      if (dsphere < 0.0_dp) dsphere = 0.0_dp
    end if
  end function dsphere

  ! distance to an infinite z-cylinder of radius r along u
  real(dp) function dcyl(p, u, r, inside)
    real(dp), intent(in) :: p(3), u(3), r
    logical, intent(in) :: inside
    real(dp) :: a, b, c, disc
    dcyl = BIG
    a = u(1)**2 + u(2)**2
    if (a < 1.0e-14_dp) return
    b = p(1)*u(1) + p(2)*u(2)
    c = p(1)**2 + p(2)**2 - r*r
    disc = b*b - a*c
    if (inside) then
      dcyl = (-b + sqrt(max(disc, 0.0_dp)))/a
    else if (b < 0.0_dp .and. disc > 0.0_dp) then
      dcyl = (-b - sqrt(disc))/a
      if (dcyl < 0.0_dp) dcyl = 0.0_dp
    end if
  end function dcyl

  ! distance to the cell faces; iface = +-axis of the face that is hit
  subroutine dfaces(p, u, naxes, d, iface)
    real(dp), intent(in) :: p(3), u(3)
    integer, intent(in) :: naxes
    real(dp), intent(out) :: d
    integer, intent(out) :: iface
    integer :: i
    real(dp) :: t
    d = BIG; iface = 0
    do i = 1, naxes
      if (u(i) > 0.0_dp) then
        t = (h - p(i))/u(i)
      else if (u(i) < 0.0_dp) then
        t = (-h - p(i))/u(i)
      else
        cycle
      end if
      t = max(t, 0.0_dp)
      if (t < d) then
        d = t; iface = int(sign(1.0_dp, u(i)))*i
      end if
    end do
  end subroutine dfaces

  ! distance to the next boundary of region reg; iface /= 0 => cell face
  subroutine dist_bound(p, u, reg, d, iface)
    real(dp), intent(in) :: p(3), u(3)
    integer, intent(in) :: reg
    real(dp), intent(out) :: d
    integer, intent(out) :: iface
    real(dp) :: df
    integer :: jf, t
    d = BIG; iface = 0
    select case (igeom)
    case (G_SPHERE)
      if (pile) then
        if (reg == 1 .or. reg == 2) then
          d = dsphere(p, u, lump_radius(reg), .true.)
        else
          t = celltype(gcell)
          if (t > 0) d = dsphere(p, u, lump_radius(t), .false.)
          call dfaces(p, u, 3, df, jf)
          if (df < d) then; d = df; iface = jf; end if
        end if
        return
      end if
      if (reg == 1) then
        d = dsphere(p, u, r1, .true.)
      else
        d = dsphere(p, u, r1, .false.)
        call dfaces(p, u, 3, df, jf)
        if (df < d) then; d = df; iface = jf; end if
      end if
    case (G_ROD)
      select case (reg)
      case (1)
        d = dcyl(p, u, r1, .true.)
      case (2)
        d = min(dcyl(p, u, r2, .true.), dcyl(p, u, r1, .false.))
      case (3)
        d = min(dcyl(p, u, r3, .true.), dcyl(p, u, r2, .false.))
      case default
        d = dcyl(p, u, r3, .false.)
        call dfaces(p, u, 2, df, jf)
        if (df < d) then; d = df; iface = jf; end if
      end select
    case default
      d = BIG
    end select
  end subroutine dist_bound

  ! the neutron reached cell face iface: re-enter through the opposite face
  subroutine wrap(p, iface, ncell)
    real(dp), intent(inout) :: p(3)
    integer, intent(in) :: iface
    integer, intent(inout) :: ncell(3)
    integer :: ax
    ax = abs(iface)
    if (iface > 0) then
      p(ax) = -h; ncell(ax) = ncell(ax) + 1
    else
      p(ax) = h;  ncell(ax) = ncell(ax) - 1
    end if
    gcell = ncell
  end subroutine wrap

  ! cell volume and fuel volume fraction of the unit cell
  real(dp) function vcell()
    select case (igeom)
    case (G_SPHERE); vcell = (2.0_dp*h)**3
    case (G_ROD);    vcell = (2.0_dp*h)**2        ! per unit length
    case default;    vcell = 1.0_dp
    end select
  end function vcell

  real(dp) function vregion(r)
    integer, intent(in) :: r
    select case (igeom)
    case (G_SPHERE)
      select case (r)
      case (1); vregion = 4.0_dp/3.0_dp*PI*r1**3
      case (4); vregion = vcell() - 4.0_dp/3.0_dp*PI*r1**3
      case default; vregion = 0.0_dp
      end select
    case (G_ROD)
      select case (r)
      case (1); vregion = PI*r1**2
      case (2); vregion = PI*(r2**2 - r1**2)
      case (3); vregion = PI*(r3**2 - r2**2)
      case default; vregion = vcell() - PI*r3**2
      end select
    case default
      vregion = merge(1.0_dp, 0.0_dp, r == 4)
    end select
  end function vregion
end module mc_geom

!=======================================================================
!  Tallies for keff mode
!=======================================================================
module mc_tally
  use mc_kinds
  implicit none
  integer, parameter :: NEB = 1200                 ! energy bins (log)
  real(dp), parameter :: EBMIN = 1.0e-11_dp, EBMAX = 20.0_dp
  real(dp) :: spec(NEB, 4) = 0.0_dp                ! track length per region
  integer, parameter :: NRB = 120                  ! radial bins
  real(dp) :: radial(NRB, 3) = 0.0_dp              ! collision estimator: thermal/epi/fast
  real(dp) :: rvol(NRB) = 0.0_dp                   ! bin volumes inside the cell
  real(dp) :: rmax_tally = 1.0_dp
  real(dp), allocatable :: vox(:,:,:,:)            ! (nm,nm,nm,3)
  integer, parameter :: NPM = 48                   ! finite pile: (rho, z) map
  real(dp) :: pmap(NPM, NPM, 3) = 0.0_dp, pm_rmax = 400.0_dp, pm_zmin = -320.0_dp, pm_zmax = 320.0_dp
  integer :: nm = 48
contains
  integer function ebin(e)
    real(dp), intent(in) :: e
    ebin = int(log(e/EBMIN)/log(EBMAX/EBMIN)*NEB) + 1
    ebin = max(1, min(NEB, ebin))
  end function ebin
end module mc_tally

!=======================================================================
!  Transport
!=======================================================================
module mc_transport
  use mc_kinds
  use mc_params
  use mc_ext
  use mc_xs
  use mc_mat
  use mc_geom
  use mc_tally
  implicit none
  ! per-cycle (keff) counters
  real(dp) :: t_nuf, t_nuf_th, t_abs_th, t_abs_th_fuel, t_abs_fuel
  real(dp) :: t_cap238, t_cap238_res, t_cap235, t_fis235, t_fis238, t_abs_mod, t_abs_clad
  real(dp) :: t_abs235_th, t_nuf235_th
  real(dp) :: t_r2_sd, t_r2_th, t_r2_tot, t_nsd, t_nth, t_leak, t_leak_th
  integer  :: t_killed
  integer, allocatable :: bank_n(:)
  real(dp), allocatable :: bank(:,:)
  integer :: nbank = 0, maxbank = 0
  integer :: utraj = -1, ntraj_left = 0
  logical :: traj_open = .false.      ! newunit= returns NEGATIVE unit numbers
contains

  !---------------------------------------------------------------------
  ! inelastic scattering ("other" channel): discrete level or continuum
  subroutine inelastic(k, e, u)
    integer, intent(in) :: k
    real(dp), intent(inout) :: e, u(3)
    real(dp) :: s(256), stot, x, acc, a, ecm_out, en_cm, ev, mu, eout, th, emax
    integer :: i, j, nl, il
    a = nucs(k)%awr
    nl = nucs(k)%nlev
    if (nl > 0 .and. nucs(k)%ninel > 1 .and. nl+1 <= 256) then
      j = locate(nucs(k)%einel, nucs(k)%ninel, e)
      x = (e - nucs(k)%einel(j))/(nucs(k)%einel(j+1) - nucs(k)%einel(j))
      x = min(1.0_dp, max(0.0_dp, x))
      stot = 0.0_dp
      do i = 1, nl + 1
        s(i) = nucs(k)%sinel(j, i) + x*(nucs(k)%sinel(j+1, i) - nucs(k)%sinel(j, i))
        s(i) = max(s(i), 0.0_dp)
        ! closed channels (below threshold) cannot be selected
        if (i <= nl) then
          if (e*a/(a + 1.0_dp) + nucs(k)%qlev(i) <= 0.0_dp) s(i) = 0.0_dp
        end if
        stot = stot + s(i)
      end do
      il = nl + 1
      if (stot > 0.0_dp) then
        x = urand()*stot; acc = 0.0_dp
        do i = 1, nl + 1
          acc = acc + s(i)
          if (x < acc) then; il = i; exit; end if
        end do
      end if
      if (il <= nl) then
        ! two-body kinematics, isotropic in the CM frame
        ecm_out = e*a/(a + 1.0_dp) + nucs(k)%qlev(il)      ! CM kinetic energy after
        en_cm = ecm_out*a/(a + 1.0_dp)                       ! neutron share
        ev = e/(a + 1.0_dp)**2                               ! CM-motion energy
        mu = 2.0_dp*urand() - 1.0_dp
        eout = en_cm + ev + 2.0_dp*mu*sqrt(en_cm*ev)
        th = acos(max(-1.0_dp, min(1.0_dp, (sqrt(en_cm)*mu + sqrt(ev))/sqrt(max(eout, 1.0e-30_dp)))))
        e = max(eout, 1.0e-11_dp)
        call euler_rotate(u, th)
        return
      end if
      ! continuum: evaporation spectrum with tabulated temperature
      if (nucs(k)%nth > 1) then
        th = interp(nucs(k)%eth, nucs(k)%theta, nucs(k)%nth, e)
      else
        th = sqrt(e/(a/8.0_dp))
      end if
    else
      th = sqrt(e/(a/8.0_dp))
    end if
    emax = e
    do i = 1, 1000
      eout = -th*log(urand()*urand())
      if (eout < emax) exit
    end do
    if (eout >= emax) eout = 0.5_dp*emax
    e = max(eout, 1.0e-11_dp)
    call iso_dir(u)
  end subroutine inelastic

  !---------------------------------------------------------------------
  subroutine traj_write(pa, e, reg, code)
    real(dp), intent(in) :: pa(3), e
    integer, intent(in) :: reg, code
    if (.not. traj_open) return
    write(utraj, '(3es14.6,es12.4,2i3)') pa, e, reg, code
  end subroutine traj_write

  !---------------------------------------------------------------------
  ! One full-physics history (keff / migrate).  Banks fission sites.
  subroutine history_full(p0, e0, dumptraj)
    real(dp), intent(in) :: p0(3), e0
    logical, intent(in) :: dumptraj
    real(dp) :: p(3), u(3), e, tau, dcol, dsurf, d, pa(3), pb(3), pth(3), xi, acc
    real(dp) :: snu, sst, ssel, ssc, ssf, sso, rr, ep
    integer :: reg, iface, ncell(3), k, i, kk, ncol, nnew, ib, nsurf
    logical :: thermal_seen, sd_seen, fix
    fix = eloss_fix
    p = p0; e = e0; ncell = 0
    if (pile) then
      ncell = nint(p0/(2.0_dp*h)); p = p0 - 2.0_dp*h*real(ncell, dp)
    end if
    gcell = ncell
    call iso_dir(u)
    reg = region_of(p)
    ! birth point in absolute coordinates (in pile mode p is relative to cell ncell)
    pb = p + 2.0_dp*h*real(ncell, dp); thermal_seen = .false.; sd_seen = .false.; pth = pb
    if (dumptraj) call traj_write(pb, e, reg, 0)
    tau = -log(urand())
    ncol = 0; nsurf = 0
    do
      call macro(reg, e)
      if (c_sigt > 0.0_dp) then
        dcol = tau/c_sigt
      else
        dcol = BIG
      end if
      call dist_bound(p, u, reg, dsurf, iface)
      d = min(dcol, dsurf)
      if (tallies .and. d < BIG) then
        ib = ebin(e); spec(ib, reg) = spec(ib, reg) + d
      end if
      if (dcol < dsurf) then
        !------------------------------------------------ collision
        p = p + dcol*u
        ncol = ncol + 1
        if (pile) then
          pa = p + 2.0_dp*h*real(ncell, dp)
          if (.not. inside_pile(pa)) then
            t_leak = t_leak + 1.0_dp
            if (e < ecut_th) t_leak_th = t_leak_th + 1.0_dp
            if (dumptraj) call traj_write(pa, e, reg, 5)
            exit
          end if
          if (tallies) call pile_tally(pa, e)
        end if
        if (tallies) call collision_tally(p, e)
        xi = urand()*c_sigt; acc = 0.0_dp; kk = mats(reg)%n
        do i = 1, mats(reg)%n
          acc = acc + mats(reg)%dens(i)*c_mst(i)
          if (xi < acc) then; kk = i; exit; end if
        end do
        k = mats(reg)%inuc(kk)
        sst = c_mst(kk); ssel = c_msel(kk); ssc = c_msc(kk); ssf = c_msf(kk); sso = c_mso(kk)
        xi = urand()*sst
        if (xi < ssc + ssf) then
          !-------------------------------------------- absorption
          pa = p + 2.0_dp*h*real(ncell, dp)
          call score_absorption(k, reg, e, xi < ssc)
          if (xi >= ssc) then
            snu = nubar(k, e)
            t_nuf = t_nuf + snu
            if (e < ecut_th) t_nuf_th = t_nuf_th + snu
            if (e < ecut_th .and. k == iU235) t_nuf235_th = t_nuf235_th + snu
            nnew = int(snu + urand())
            do i = 1, nnew
              if (nbank < maxbank) then
                nbank = nbank + 1
                if (pile) then
                  bank(:, nbank) = p + 2.0_dp*h*real(ncell, dp)
                else
                  bank(:, nbank) = p
                end if
              end if
            end do
          end if
          ! migration statistics (absolute coordinates)
          rr = sum((pa - pb)**2); t_r2_tot = t_r2_tot + rr
          if (thermal_seen) then
            t_r2_th = t_r2_th + sum((pa - pth)**2); t_nth = t_nth + 1.0_dp
          end if
          if (dumptraj) call traj_write(pa, e, reg, merge(2, 3, xi < ssc))
          exit
        end if
        ep = e
        if (xi < ssc + ssf + sso) then
          call inelastic(k, e, u)
        else
          call class_scatter(nucs(k)%a, e, u, fix)
        end if
        pa = p + 2.0_dp*h*real(ncell, dp)
        if (.not. sd_seen .and. e < ecut_th) then
          sd_seen = .true.
          t_r2_sd = t_r2_sd + sum((pa - pb)**2); t_nsd = t_nsd + 1.0_dp
        end if
        if (.not. thermal_seen .and. e < ETH_CLASS) then
          thermal_seen = .true.; pth = pa
        end if
        if (dumptraj) call traj_write(pa, e, reg, 1)
        tau = -log(urand())
        if (ncol > maxcoll) then
          t_killed = t_killed + 1; exit
        end if
      else
        !------------------------------------------------ boundary
        nsurf = nsurf + 1
        if (nsurf > 50*maxcoll) then
          t_killed = t_killed + 1; exit
        end if
        p = p + dsurf*u
        tau = tau - c_sigt*dsurf
        if (pile) then
          pa = p + 2.0_dp*h*real(ncell, dp)
          if (.not. inside_pile(pa)) then
            t_leak = t_leak + 1.0_dp
            if (e < ecut_th) t_leak_th = t_leak_th + 1.0_dp
            if (dumptraj) call traj_write(pa, e, reg, 5)
            exit
          end if
        end if
        if (iface /= 0) then
          call wrap(p, iface, ncell)
        else
          p = p + NUDGE*u
          reg = region_of(p)
          if (dumptraj) then
            pa = p + 2.0_dp*h*real(ncell, dp); call traj_write(pa, e, reg, 4)
          end if
        end if
      end if
    end do
  end subroutine history_full

  !---------------------------------------------------------------------
  subroutine score_absorption(k, reg, e, is_capture)
    integer, intent(in) :: k, reg
    real(dp), intent(in) :: e
    logical, intent(in) :: is_capture
    logical :: th
    th = e < ecut_th
    if (reg == 1 .or. (reg == 2 .and. igeom == G_SPHERE)) t_abs_fuel = t_abs_fuel + 1.0_dp
    if (reg == 3) t_abs_clad = t_abs_clad + 1.0_dp
    if (reg == 4 .and. igeom /= G_HOMOG) t_abs_mod = t_abs_mod + 1.0_dp
    if (th) then
      t_abs_th = t_abs_th + 1.0_dp
      if (igeom == G_HOMOG) then
        ! homogeneous mixture: "fuel" = the uranium nuclides
        if (k == iU235 .or. k == iU238) t_abs_th_fuel = t_abs_th_fuel + 1.0_dp
      else
        if (reg == 1 .or. (reg == 2 .and. igeom == G_SPHERE)) t_abs_th_fuel = t_abs_th_fuel + 1.0_dp
      end if
      if (k == iU235) t_abs235_th = t_abs235_th + 1.0_dp
    end if
    if (k == iU238) then
      if (is_capture) then
        t_cap238 = t_cap238 + 1.0_dp
        if (e >= ecut_th .and. e < 0.1_dp) t_cap238_res = t_cap238_res + 1.0_dp
      else
        t_fis238 = t_fis238 + 1.0_dp
      end if
    end if
    if (k == iU235) then
      if (is_capture) then; t_cap235 = t_cap235 + 1.0_dp
      else; t_fis235 = t_fis235 + 1.0_dp; end if
    end if
  end subroutine score_absorption

  !---------------------------------------------------------------------
  subroutine collision_tally(p, e)
    real(dp), intent(in) :: p(3), e
    integer :: g, ib, ix, iy, iz
    real(dp) :: r, w
    if (c_sigt <= 0.0_dp) return
    w = 1.0_dp/c_sigt
    if (e < ecut_th) then; g = 1
    else if (e < ecut_fast) then; g = 2
    else; g = 3; end if
    select case (igeom)
    case (G_SPHERE); r = sqrt(sum(p*p))
    case (G_ROD);    r = sqrt(p(1)**2 + p(2)**2)
    case default;    return
    end select
    ib = int(r/rmax_tally*NRB) + 1
    if (ib >= 1 .and. ib <= NRB) radial(ib, g) = radial(ib, g) + w
    if (allocated(vox)) then
      ix = int((p(1) + h)/(2.0_dp*h)*nm) + 1
      iy = int((p(2) + h)/(2.0_dp*h)*nm) + 1
      iz = int((p(3) + h)/(2.0_dp*h)*nm) + 1
      if (igeom == G_ROD) iz = 1
      ix = max(1, min(nm, ix)); iy = max(1, min(nm, iy)); iz = max(1, min(nm, iz))
      vox(ix, iy, iz, g) = vox(ix, iy, iz, g) + w
    end if
  end subroutine collision_tally

  !---------------------------------------------------------------------
  subroutine pile_tally(pa, e)
    real(dp), intent(in) :: pa(3), e
    integer :: g, ir, iz
    if (c_sigt <= 0.0_dp) return
    if (e < ecut_th) then; g = 1
    else if (e < ecut_fast) then; g = 2
    else; g = 3; end if
    ir = int(sqrt(pa(1)**2 + pa(2)**2)/pm_rmax*NPM) + 1
    iz = int((pa(3) - pm_zmin)/(pm_zmax - pm_zmin)*NPM) + 1
    if (ir >= 1 .and. ir <= NPM .and. iz >= 1 .and. iz <= NPM) &
      pmap(ir, iz, g) = pmap(ir, iz, g) + 1.0_dp/c_sigt
  end subroutine pile_tally

  ! finite pile: uniform point inside a randomly chosen loaded lump
  subroutine sample_in_pile(pa)
    real(dp), intent(out) :: pa(3)
    integer :: it, nc(3), t
    real(dp) :: q(3), rl
    do it = 1, 10000000
      if (cp1shape) then
        q = [(2.0_dp*urand() - 1.0_dp)*pile_half, (2.0_dp*urand() - 1.0_dp)*pile_half, &
             pile_zbot + urand()*(p_ztop - pile_zbot)]
      else
        q = [(2.0_dp*urand() - 1.0_dp)*pile_a, (2.0_dp*urand() - 1.0_dp)*pile_a, &
             pile_zc + (2.0_dp*urand() - 1.0_dp)*pile_c]
      end if
      if (.not. inside_pile(q)) cycle
      nc = nint(q/(2.0_dp*h))
      t = celltype(nc)
      if (t == 0) cycle
      rl = lump_radius(t)
      do
        q = [2.0_dp*urand() - 1.0_dp, 2.0_dp*urand() - 1.0_dp, 2.0_dp*urand() - 1.0_dp]*rl
        if (sum(q*q) < rl*rl) exit
      end do
      pa = 2.0_dp*h*real(nc, dp) + q
      return
    end do
    stop 'sample_in_pile: no loaded cell found'
  end subroutine sample_in_pile

  !---------------------------------------------------------------------
  subroutine reset_cycle()
    t_nuf = 0; t_nuf_th = 0; t_abs_th = 0; t_abs_th_fuel = 0; t_abs_fuel = 0
    t_cap238 = 0; t_cap238_res = 0; t_cap235 = 0; t_fis235 = 0; t_fis238 = 0
    t_abs_mod = 0; t_abs_clad = 0; t_abs235_th = 0; t_nuf235_th = 0
    t_r2_sd = 0; t_r2_th = 0; t_r2_tot = 0; t_nsd = 0; t_nth = 0; t_leak = 0; t_leak_th = 0
    t_killed = 0
  end subroutine reset_cycle

  !---------------------------------------------------------------------
  ! uniform point in the fuel region
  subroutine sample_in_fuel(p)
    real(dp), intent(out) :: p(3)
    integer :: it
    select case (igeom)
    case (G_SPHERE)
      do it = 1, 100000
        p = [2.0_dp*urand() - 1.0_dp, 2.0_dp*urand() - 1.0_dp, 2.0_dp*urand() - 1.0_dp]*r1
        if (sum(p*p) < r1*r1) exit
      end do
    case (G_ROD)
      do it = 1, 100000
        p(1:2) = [2.0_dp*urand() - 1.0_dp, 2.0_dp*urand() - 1.0_dp]*r1
        if (p(1)**2 + p(2)**2 < r1*r1) exit
      end do
      p(3) = 0.0_dp
    case default
      p = 0.0_dp
    end select
  end subroutine sample_in_fuel

  !---------------------------------------------------------------------
  ! MODEL B: power iteration for k-infinity
  subroutine run_keff()
    real(dp), allocatable :: src(:,:)
    real(dp), allocatable :: kc(:), fc(:,:)
    integer :: icyc, j, ncyc, nact, u, i, jj
    real(dp) :: kcyc, eta, f, pp, eps, mk, sk, m(18), s(18), x(18)
    character(len=64) :: rname
    logical :: dump
    ncyc = ninactive + nactive
    allocate(src(3, npercycle), kc(ncyc), fc(18, ncyc))
    maxbank = 6*npercycle
    allocate(bank(3, maxbank))
    if (tallies .and. igeom /= G_HOMOG) then
      nm = nmesh
      allocate(vox(nm, nm, merge(1, nm, igeom == G_ROD), 3)); vox = 0.0_dp
      select case (igeom)
      case (G_SPHERE); rmax_tally = sqrt(3.0_dp)*h
      case default;    rmax_tally = sqrt(2.0_dp)*h
      end select
      call radial_volumes()
    end if
    do j = 1, npercycle
      if (pile) then
        call sample_in_pile(src(:, j))
      else
        call sample_in_fuel(src(:, j))
      end if
    end do
    if (ntraj > 0) then
      open(newunit=utraj, file=trim(outprefix)//'_traj.txt', status='replace')
      traj_open = .true.
      write(utraj, '(a)') '# x y z (absolute, cm)  E (MeV)  region  event(0 born,1 scatter,2 capture,3 fission,4 surface)'
    end if
    do icyc = 1, ncyc
      call reset_cycle()
      nbank = 0
      if (icyc == ninactive + 1) then
        spec = 0.0_dp; radial = 0.0_dp; pmap = 0.0_dp
        if (allocated(vox)) vox = 0.0_dp
      end if
      do j = 1, npercycle
        dump = (icyc == ninactive + 1 .and. j <= ntraj)
        if (dump) write(utraj, '(a,i6)') '# history ', j
        call history_full(src(:, j), sample_fission_energy(), dump)
      end do
      kcyc = t_nuf/real(npercycle, dp)
      kc(icyc) = kcyc
      ! four-factor decomposition (no leakage):  k = eps * p * f * eta
      eta = t_nuf_th/max(t_abs_th_fuel, 1.0_dp)
      f   = t_abs_th_fuel/max(t_abs_th, 1.0_dp)
      pp  = t_abs_th/real(npercycle, dp)
      eps = t_nuf/max(t_nuf_th, 1.0e-30_dp)
      fc(:, icyc) = 0.0_dp
      fc(1:18, icyc) = [kcyc, eta, f, pp, eps,                                     &
           t_cap238/real(npercycle, dp), t_cap238_res/real(npercycle, dp),        &
           t_fis235/real(npercycle, dp), t_fis238/real(npercycle, dp),            &
           t_abs_mod/real(npercycle, dp), t_cap235/real(npercycle, dp),           &
           t_abs_clad/real(npercycle, dp),                                        &
           t_r2_sd/max(t_nsd, 1.0_dp)/6.0_dp, t_r2_th/max(t_nth, 1.0_dp)/6.0_dp,  &
           t_r2_tot/real(npercycle, dp)/6.0_dp, real(t_killed, dp), &
           t_leak/real(npercycle, dp), t_leak_th/real(npercycle, dp)]
      if (mod(icyc, 10) == 0 .or. icyc == ncyc) &
        write(*, '(a,i5,a,f9.5,a,i9)') ' cycle', icyc, '  k =', kcyc, '  bank =', nbank
      if (nbank == 0) stop 'fission bank empty'
      ! next-cycle source: sample npercycle sites from the bank
      do j = 1, npercycle
        jj = 1 + int(urand()*nbank); jj = min(jj, nbank)
        src(:, j) = bank(:, jj)
      end do
    end do
    if (traj_open) then
      close(utraj); traj_open = .false.
    end if
    ! statistics over active cycles
    nact = nactive
    m = 0.0_dp; s = 0.0_dp
    do icyc = ninactive + 1, ncyc
      m = m + fc(:, icyc)
    end do
    m = m/real(nact, dp)
    do icyc = ninactive + 1, ncyc
      s = s + (fc(:, icyc) - m)**2
    end do
    s = sqrt(s/real(nact - 1, dp)/real(nact, dp))
    call rng_name(rname)
    open(newunit=u, file=trim(outprefix)//'_summary.txt', status='replace')
    write(u, '(a)') '# lattice.f90 keff summary (mean and standard error over active cycles)'
    write(u, '(a,a)') 'rng          = ', trim(rname)
    write(u, '(a,a)') 'geom         = ', trim(geom)
    write(u, '(a,a)') 'moderator    = ', trim(moderator)
    write(u, '(a,a)') 'fuel         = ', trim(fuel)
    write(u, '(a,a)') 'tfuel        = ', trim(tfuel)
    write(u, '(a,es16.8)') 'pitch        = ', 2.0_dp*h
    write(u, '(a,3es16.8)') 'radii        = ', r1, r2, r3
    write(u, '(a,es16.8)') 'rho_mod      = ', rho_mod
    write(u, '(a,es16.8)') 'rho_fuel     = ', rho_fuel
    write(u, '(a,es16.8)') 'enrich_wt    = ', enrich
    write(u, '(a,l2)') 'eloss_fix    = ', eloss_fix
    write(u, '(a,i10)') 'npercycle    = ', npercycle
    write(u, '(a,2i6)') 'cycles       = ', ninactive, nactive
    write(u, '(a,es16.8)') 'vfuel_frac   = ', vregion(1)/vcell()
    write(u, '(a,es16.8)') 'vmod_frac    = ', vregion(4)/vcell()
    write(u, '(a,a)') 'thermal      = ', trim(thermal)
    if (pile) then
      block
        integer :: n1, n2
        call count_cells(n1, n2)
        write(u, '(a,a)') 'pile_shape   = ', trim(pile_shape)
        write(u, '(a,2i9)') 'pile_cells   = ', n1, n2
        write(u, '(a,es16.8)') 'pile_ztop    = ', p_ztop
        write(u, '(a,i6)') 'pile_layers  = ', pile_layers
      end block
    end if
    block
      character(len=14) :: names(18)
      names = [character(len=14) :: 'kinf', 'eta', 'f', 'p', 'eps', 'cap238', 'cap238_res', &
           'fis235', 'fis238', 'abs_mod', 'cap235', 'abs_clad', 'tau_th', 'L2_th', 'M2_tot', 'killed', &
           'leak', 'leak_th']
      do i = 1, 18
        write(u, '(a14,a,2es16.8)') names(i), ' = ', m(i), s(i)
      end do
    end block
    close(u)
    open(newunit=u, file=trim(outprefix)//'_cycles.txt', status='replace')
    write(u, '(a)') '# cycle k eta f p eps'
    do icyc = 1, ncyc
      write(u, '(i6,5es16.8)') icyc, fc(1:5, icyc)
    end do
    close(u)
    if (tallies) call write_tallies(real(npercycle, dp)*real(nact, dp))
    write(*, '(a,f9.5,a,f8.5)') ' k-inf =', m(1), ' +-', s(1)
  end subroutine run_keff

  !---------------------------------------------------------------------
  subroutine radial_volumes()
    integer :: i, ib, nsamp
    real(dp) :: q(3), r
    nsamp = 4000000
    rvol = 0.0_dp
    do i = 1, nsamp
      q = [2.0_dp*urand() - 1.0_dp, 2.0_dp*urand() - 1.0_dp, 2.0_dp*urand() - 1.0_dp]*h
      if (igeom == G_ROD) then
        r = sqrt(q(1)**2 + q(2)**2)
      else
        r = sqrt(sum(q*q))
      end if
      ib = int(r/rmax_tally*NRB) + 1
      if (ib >= 1 .and. ib <= NRB) rvol(ib) = rvol(ib) + 1.0_dp
    end do
    rvol = rvol/real(nsamp, dp)*vcell()
    ! re-seed nothing: the RNG stream simply continues
  end subroutine radial_volumes

  !---------------------------------------------------------------------
  subroutine write_tallies(nsrc)
    real(dp), intent(in) :: nsrc
    integer :: u, i, ix, iy, iz, nz
    real(dp) :: elo, ehi
    open(newunit=u, file=trim(outprefix)//'_spectrum.txt', status='replace')
    write(u, '(a)') '# track-length flux per source neutron per unit lethargy, per region volume-integrated'
    write(u, '(a)') '# E_lo E_hi  phi_fuel phi_gap phi_clad phi_mod   (sum of track length / nsrc / du)'
    do i = 1, NEB
      elo = EBMIN*(EBMAX/EBMIN)**(real(i - 1, dp)/NEB)
      ehi = EBMIN*(EBMAX/EBMIN)**(real(i, dp)/NEB)
      write(u, '(6es14.6)') elo, ehi, spec(i, :)/nsrc/log(ehi/elo)
    end do
    close(u)
    if (igeom == G_HOMOG) return
    if (pile) then
      open(newunit=u, file=trim(outprefix)//'_pilemap.txt', status='replace')
      write(u, '(a,3es14.6,i5)') '# pile (rho,z) map: rmax zmin zmax n =', pm_rmax, pm_zmin, pm_zmax, NPM
      write(u, '(a)') '# ir iz  flux_th flux_epi flux_fast  (collision estimator per source neutron per cm^3)'
      do iz = 1, NPM
        do ix = 1, NPM
          block
            real(dp) :: rlo, rhi, vol
            rlo = (ix - 1)*pm_rmax/NPM; rhi = ix*pm_rmax/NPM
            vol = PI*(rhi**2 - rlo**2)*(pm_zmax - pm_zmin)/NPM
            write(u, '(2i5,3es13.5)') ix, iz, pmap(ix, iz, :)/nsrc/vol
          end block
        end do
      end do
      close(u)
      return
    end if
    open(newunit=u, file=trim(outprefix)//'_radial.txt', status='replace')
    write(u, '(a)') '# r_lo r_hi  flux(thermal) flux(epithermal) flux(fast)  per source neutron per cm^3 (collision estimator); bin volume'
    do i = 1, NRB
      if (rvol(i) > 0.0_dp) then
        write(u, '(6es14.6)') (i - 1)*rmax_tally/NRB, i*rmax_tally/NRB, radial(i, :)/nsrc/rvol(i), rvol(i)
      end if
    end do
    close(u)
    if (.not. allocated(vox)) return
    nz = size(vox, 3)
    open(newunit=u, file=trim(outprefix)//'_voxel.txt', status='replace')
    write(u, '(a,3i5,es16.8)') '# nx ny nz pitch:', nm, nm, nz, 2.0_dp*h
    write(u, '(a)') '# ix iy iz  flux_thermal flux_epi flux_fast (per source neutron per cm^3)'
    do iz = 1, nz
      do iy = 1, nm
        do ix = 1, nm
          write(u, '(3i5,3es13.5)') ix, iy, iz, vox(ix, iy, iz, :)/nsrc/ &
               ((2.0_dp*h/nm)**2*merge(1.0_dp, 2.0_dp*h/nm, igeom == G_ROD))
        end do
      end do
    end do
    close(u)
  end subroutine write_tallies

  !---------------------------------------------------------------------
  ! MODEL A ("course" model): black lumps, class physics, scan of pitches
  subroutine run_course()
    integer :: ip, j, u, ncol, iface, ncell(3), it, nsp
    real(dp) :: p(3), u3(3), nrm(3), e, tau, sigt, siga, sh, sh_el, sh_c, so_el, so_c
    real(dp) :: dcol, dsurf, mu, ph, th, rs, nh, no, nc, pathl
    real(dp) :: c_hit, c_th, c_good, c_abs, c_sf, c_sf2, c_vsf, c_vsf2, c_col, c_path, sf, vsf
    real(dp) :: hist(240)
    real(dp) :: xel, xab, d1, d2, c_th2
    logical :: fix, ishit, dump, topen
    integer :: ib, uhs, ut
    character(len=64) :: rname
    fix = eloss_fix
    ut = -1; topen = .false.
    if (ntraj > 0) then
      open(newunit=ut, file=trim(outprefix)//'_traj.txt', status='replace')
      topen = .true.
      write(ut, '(a)') '# x y z (absolute, cm)  E (MeV)  event (0 born, 1 scatter, 2 captured in moderator, 6 reached a lump)'
    end if
    call load_u235_course(u235file)
    nc = rho_mod*AVOG/amass_c*1.0e-24_dp              ! atoms / (b cm)
    nh = 2.0_dp*rho_mod*AVOG/18.0153_dp*1.0e-24_dp
    no = rho_mod*AVOG/18.0153_dp*1.0e-24_dp
    call rng_name(rname)
    open(newunit=u, file=trim(outprefix)//'_course.txt', status='replace')
    write(u, '(a)') '# MODEL A (course model): black lumps in a periodic lattice, class physics'
    write(u, '(a,a,a,a,a,a)') '# geom=', trim(geom), ' moderator=', trim(moderator), '  rng=', trim(rname)
    write(u, '(a,f10.4,a,f10.4,a,f8.4,a,l2,a,l2)') '# lump radius =', r3_lump(), ' cm  rho_mod =', rho_mod, &
         '  ecut_good(MeV)=', ecut_good*1.0e3_dp, 'e-3  eloss_fix=', eloss_fix, '  lambert=', lambert
    write(u, '(a)') '# pitch  gap(=pitch-2r)  N  P_hit  P_hit_thermal(<0.1eV)  P_hit_good(<ecut_good)  P_absmod  ' // &
         '<sigf>(b)  err  <v*sigf>(m/s*b)  err  <ncoll>  <path>(cm)  P_hit_1eV-1keV  P_hit>0.1MeV  P_hit<0.0253eV'
    open(newunit=uhs, file=trim(outprefix)//'_hitspec.txt', status='replace')
    write(uhs, '(a)') '# pitch  log10(E_lo/MeV) log10(E_hi/MeV)  counts  (energies of neutrons reaching a lump; nhist per pitch)'
    do ip = 1, size(pitch_list)
      if (pitch_list(ip) <= 0.0_dp) exit
      call set_geometry(pitch_list(ip), rfuel, rgap, rclad)
      rs = r3
      c_hit = 0; c_th = 0; c_good = 0; c_abs = 0; c_sf = 0; c_sf2 = 0; c_vsf = 0; c_vsf2 = 0
      c_col = 0; c_path = 0; hist = 0; c_th2 = 0
      do j = 1, nhist
        ! --- birth on the lump surface
        if (igeom == G_SPHERE) then
          call iso_dir(nrm)
        else
          ph = 2.0_dp*PI*urand(); nrm = [cos(ph), sin(ph), 0.0_dp]
        end if
        p = (rs + NUDGE)*nrm
        ! --- direction: angle theta to the outward normal with cos(theta)
        !     uniform on (0,1] as in Part 1 (theta = acos(rn)); or Lambert
        if (lambert) then
          th = acos(sqrt(urand()))
        else
          th = acos(urand())
        end if
        u3 = nrm
        call euler_rotate(u3, th)
        e = sample_fission_energy()
        ncell = 0; ncol = 0; pathl = 0.0_dp
        tau = -log(urand())
        ishit = .false.
        dump = (topen .and. ip == 1 .and. j <= ntraj)
        if (dump) then
          write(ut, '(a,i6)') '# history ', j
          write(ut, '(3es14.6,es12.4,i3)') p, e, 0
        end if
        do
          ! moderator cross sections
          select case (trim(moderator))
          case ('graphite')
            call micro(iC, e, sigt, xel, xab, d1, d2)
            sigt = nc*(xel + xab); siga = nc*xab
          case ('water')
            call micro(iH1, e, sh, sh_el, sh_c, xel, xab)
            call micro(iOw, e, sh, so_el, so_c, xel, xab)
            sigt = nh*(sh_el + sh_c) + no*(so_el + so_c)
            siga = nh*sh_c + no*so_c
          case default
            stop 'course mode: moderator must be graphite or water'
          end select
          dcol = tau/sigt
          call dist_course(p, u3, dsurf, iface)
          if (dcol < dsurf) then
            p = p + dcol*u3; pathl = pathl + dcol
            if (urand() < siga/sigt) then
              c_abs = c_abs + 1.0_dp
              if (dump) write(ut, '(3es14.6,es12.4,i3)') p + 2.0_dp*h*real(ncell, dp), e, 2
              exit
            end if
            if (trim(moderator) == 'graphite') then
              call class_scatter(12.0_dp, e, u3, fix)
            else
              if (urand()*(nh*sh_el + no*so_el) < nh*sh_el) then
                call class_scatter(1.0_dp, e, u3, fix)
              else
                call class_scatter(16.0_dp, e, u3, fix)
              end if
            end if
            ncol = ncol + 1
            if (dump) write(ut, '(3es14.6,es12.4,i3)') p + 2.0_dp*h*real(ncell, dp), e, 1
            tau = -log(urand())
            if (ncol > maxcoll) exit
          else
            p = p + dsurf*u3; pathl = pathl + dsurf
            tau = tau - sigt*dsurf
            if (iface == 0) then
              ishit = .true.
              if (dump) write(ut, '(3es14.6,es12.4,i3)') p + 2.0_dp*h*real(ncell, dp), e, 6
              exit
            end if
            call wrap(p, iface, ncell)
          end if
        end do
        c_col = c_col + ncol; c_path = c_path + pathl
        if (ishit) then
          c_hit = c_hit + 1.0_dp
          if (e < ETH_CLASS) c_th = c_th + 1.0_dp
          if (e < 2.53e-8_dp) c_th2 = c_th2 + 1.0_dp
          if (e < ecut_good) c_good = c_good + 1.0_dp
          sf = sigf_course(e); vsf = VFAC*sqrt(e)*sf
          c_sf = c_sf + sf; c_sf2 = c_sf2 + sf*sf
          c_vsf = c_vsf + vsf; c_vsf2 = c_vsf2 + vsf*vsf
          ib = int((log10(e) + 11.0_dp)*20.0_dp) + 1
          ib = max(1, min(240, ib)); hist(ib) = hist(ib) + 1.0_dp
        end if
      end do
      block
        real(dp) :: n, msf, mvsf, esf, evsf
        n = real(nhist, dp)
        msf = c_sf/n; mvsf = c_vsf/n
        esf = sqrt(max(c_sf2/n - msf**2, 0.0_dp)/n)
        evsf = sqrt(max(c_vsf2/n - mvsf**2, 0.0_dp)/n)
        write(u, '(f9.3,f9.3,i9,4f10.6,2es13.5,2es13.5,2es13.5,3f10.6)') 2.0_dp*h, 2.0_dp*h - 2.0_dp*rs, nhist, &
             c_hit/n, c_th/n, c_good/n, c_abs/n, msf, esf, mvsf, evsf, c_col/n, c_path/n, &
             sum(hist(101:160))/n, sum(hist(201:240))/n, c_th2/n
        flush(u)
        write(*, '(a,f8.3,a,f8.5,a,f8.5,a,f8.5,a,f9.3)') ' pitch', 2.0_dp*h, '  Pth', c_th/n, &
             '  Pgood', c_good/n, '  Pabs', c_abs/n, '  <sf>', msf
      end block
      ! hit-energy histogram for this pitch
      block
        integer :: i
        do i = 1, 240
          if (hist(i) > 0.0_dp) write(uhs, '(f9.3,2f9.3,f12.1)') 2.0_dp*h, &
               -11.0_dp + (i - 1)/20.0_dp, -11.0_dp + i/20.0_dp, hist(i)
        end do
        flush(uhs)
      end block
    end do
    close(u); close(uhs)
    if (topen) close(ut)
  contains
    real(dp) function r3_lump()
      r3_lump = max(rfuel, rgap, rclad)
    end function r3_lump
  end subroutine run_course

  ! course model: distance to the black lump (outer surface) or a cell face
  subroutine dist_course(p, u, d, iface)
    real(dp), intent(in) :: p(3), u(3)
    real(dp), intent(out) :: d
    integer, intent(out) :: iface
    real(dp) :: df
    integer :: jf
    iface = 0
    if (igeom == G_SPHERE) then
      d = dsphere(p, u, r3, .false.)
      call dfaces(p, u, 3, df, jf)
    else
      d = dcyl(p, u, r3, .false.)
      call dfaces(p, u, 2, df, jf)
    end if
    if (df < d) then; d = df; iface = jf; end if
  end subroutine dist_course

  !---------------------------------------------------------------------
  ! the Part-1 slab, with the class algorithm (collision-point test)
  subroutine run_slab()
    integer :: id, j, u
    real(dp) :: d, e, x(3), v(3), th, ph, sigt, siga, xel, xab, dn, nc, d1, d2
    real(dp) :: nb, nt, na, ng
    logical :: fix
    real(dp) :: sumsf
    fix = eloss_fix
    call load_u235_course(u235file)
    nc = rho_mod*AVOG/amass_c*1.0e-24_dp
    open(newunit=u, file=trim(outprefix)//'_slab.txt', status='replace')
    write(u, '(a)') '# slab: D  Pback Pabsorb Ptrans Pgood(<ecut_good, back+trans)  Pthermal(<0.1 eV)  <sigf>(b)  Pthermal(<0.0253 eV)'
    do id = 1, size(slabD)
      d = slabD(id)
      if (d <= 0.0_dp) exit
      nb = 0; nt = 0; na = 0; ng = 0; sumsf = 0
      block
        real(dp) :: nth, nth2
        nth = 0; nth2 = 0
        do j = 1, nhist
          x = 0.0_dp
          e = sample_fission_energy()
          ph = 2.0_dp*PI*urand(); th = acos(urand())
          v = [sin(th)*cos(ph), sin(th)*sin(ph), cos(th)]
          do
            call micro(iC, e, sigt, xel, xab, d1, d2)
            sigt = xel + xab
            dn = -log(urand())/(sigt*nc)
            x = x + v*dn
            if (x(3) < 0.0_dp .or. x(3) > d) then
              if (x(3) < 0.0_dp) then; nb = nb + 1; else; nt = nt + 1; end if
              if (e < ecut_good) ng = ng + 1
              if (e < ETH_CLASS) nth = nth + 1
              if (e < 2.53e-8_dp) nth2 = nth2 + 1
              sumsf = sumsf + sigf_course(e)
              exit
            end if
            if (urand() < xab/sigt) then
              na = na + 1; exit
            end if
            call class_scatter(12.0_dp, e, v, fix)
          end do
        end do
        write(u, '(f9.3,5f11.6,es14.6,f11.6)') d, nb/nhist, na/nhist, nt/nhist, ng/nhist, nth/nhist, sumsf/nhist, nth2/nhist
        flush(u)
      end block
    end do
    close(u)
  end subroutine run_slab

  !---------------------------------------------------------------------
  ! point source in an infinite homogeneous medium: age & diffusion length
  subroutine run_migrate()
    integer :: j, u, i, nc_e
    real(dp), parameter :: ecuts(4) = [1.0e-3_dp, 1.46e-6_dp, 0.625e-6_dp, 1.0e-7_dp]
    real(dp) :: r2cut(4), n2cut(4), r4cut(4)
    real(dp) :: p(3), uu(3), e, tau, pth(3), xi, acc, sst, ssel, ssc, ssf, sso, rr
    real(dp) :: r2th, r2abs, nthm, r4th
    integer :: reg, k, kk, ncol
    logical :: seen(4), thseen
    character(len=64) :: rname
    r2cut = 0; n2cut = 0; r4cut = 0; r2th = 0; r2abs = 0; nthm = 0; r4th = 0
    reg = 4
    do j = 1, nhist
      p = 0.0_dp; e = sample_fission_energy(); call iso_dir(uu)
      seen = .false.; thseen = .false.; ncol = 0
      do
        call macro(reg, e)
        tau = -log(urand())
        p = p + tau/c_sigt*uu
        ncol = ncol + 1
        xi = urand()*c_sigt; acc = 0.0_dp; kk = mats(reg)%n
        do i = 1, mats(reg)%n
          acc = acc + mats(reg)%dens(i)*c_mst(i)
          if (xi < acc) then; kk = i; exit; end if
        end do
        k = mats(reg)%inuc(kk)
        sst = c_mst(kk); ssel = c_msel(kk); ssc = c_msc(kk); ssf = c_msf(kk); sso = c_mso(kk)
        xi = urand()*sst
        if (xi < ssc + ssf) then
          rr = sum(p*p); r2abs = r2abs + rr
          if (thseen) then
            r2th = r2th + sum((p - pth)**2); r4th = r4th + sum((p - pth)**2)**2; nthm = nthm + 1
          end if
          exit
        end if
        if (xi < ssc + ssf + sso) then
          call inelastic(k, e, uu)
        else
          call class_scatter(nucs(k)%a, e, uu, eloss_fix)
        end if
        do i = 1, 4
          if (.not. seen(i) .and. e < ecuts(i)) then
            seen(i) = .true.; rr = sum(p*p)
            r2cut(i) = r2cut(i) + rr; r4cut(i) = r4cut(i) + rr*rr; n2cut(i) = n2cut(i) + 1
          end if
        end do
        if (.not. thseen .and. e < ETH_CLASS) then
          thseen = .true.; pth = p
        end if
        if (ncol > maxcoll) exit
      end do
    end do
    call rng_name(rname)
    open(newunit=u, file=trim(outprefix)//'_migrate.txt', status='replace')
    write(u, '(a)') '# migration in an infinite homogeneous medium; rng = '//trim(rname)
    write(u, '(a,l2)') '# eloss_fix =', eloss_fix
    write(u, '(a)') '# quantity  value  std_error   (tau(E) = <r^2>/6 at first collision below E)'
    do i = 1, 4
      block
        real(dp) :: m2, v2
        m2 = r2cut(i)/max(n2cut(i), 1.0_dp)
        v2 = r4cut(i)/max(n2cut(i), 1.0_dp) - m2*m2
        write(u, '(a,es10.3,a,2es14.6,a,f10.6)') 'tau_to_', ecuts(i), ' = ', m2/6.0_dp, &
             sqrt(max(v2, 0.0_dp)/max(n2cut(i), 1.0_dp))/6.0_dp, '   fraction reaching:', n2cut(i)/nhist
      end block
    end do
    block
      real(dp) :: m2, v2
      m2 = r2th/max(nthm, 1.0_dp); v2 = r4th/max(nthm, 1.0_dp) - m2*m2
      write(u, '(a,2es14.6,a,f10.6)') 'L2_thermal = ', m2/6.0_dp, sqrt(max(v2, 0.0_dp)/max(nthm, 1.0_dp))/6.0_dp, &
           '   fraction:', nthm/nhist
    end block
    write(u, '(a,es14.6)') 'M2_total   = ', r2abs/nhist/6.0_dp
    close(u)
  end subroutine run_migrate
end module mc_transport

