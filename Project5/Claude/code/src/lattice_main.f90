!=======================================================================
program lattice
  use mc_kinds
  use mc_params
  use mc_ext
  use mc_xs
  use mc_mat
  use mc_geom
  use mc_transport
  use mc_tally, only: pm_rmax, pm_zmin, pm_zmax
  implicit none
  character(len=512) :: nmlfile
  integer :: u, ios
  real(dp) :: a235, mu, nfu, nmod, vf, vm, vc, fvol
  integer :: iImp = 0
  character(len=512) :: dd

  if (command_argument_count() < 1) stop 'usage: lattice <input.nml>'
  call get_command_argument(1, nmlfile)
  open(newunit=u, file=trim(nmlfile), status='old', action='read')
  read(u, nml=run, iostat=ios)
  if (ios /= 0) then
    write(*,*) 'error reading namelist, iostat=', ios
    stop 1
  end if
  close(u)
  call rng_seed(seed)
  dd = trim(datadir)//'/'

  ! ------------------------------------------------------------ nuclides
  iC = add_nuclide('C', K_CLASSC, 12.0_dp, 11.8969_dp)
  if (trim(water_xs) == 'auto') then
    water_xs = merge('analytic', 'endf    ', trim(mode) == 'course')
  end if
  if (trim(mode) == 'course' .and. trim(moderator) == 'water') then
    if (trim(water_xs) == 'endf') then
      iH1 = add_nuclide('H1', K_TABLE, 1.0_dp, 0.999167_dp)
      call load_table(iH1, trim(dd)//'xs_H1_'//trim(tmod)//'K.dat')
      iOw = add_nuclide('O16', K_TABLE, 16.0_dp, 15.8575_dp)
      call load_table(iOw, trim(dd)//'xs_O16_'//trim(tmod)//'K.dat')
    else
      iH1 = add_nuclide('H1', K_WATERH, 1.0_dp, 0.999167_dp)
      iOw = add_nuclide('O16', K_WATERO, 16.0_dp, 15.8575_dp)
    end if
  end if
  if (trim(mode) == 'keff' .or. trim(mode) == 'migrate') then
    if (trim(fuel) /= 'none') then
      iU235 = add_nuclide('U235', K_TABLE, 235.0_dp, 233.0248_dp)
      call load_table(iU235, trim(dd)//'xs_U235_'//trim(tfuel)//'K.dat')
      call load_nubar(iU235, trim(dd)//'nubar_U235.dat')
      call load_inel(iU235, trim(dd)//'inel_U235.dat', trim(dd)//'inel_U235_mt91.dat')
      iU238 = add_nuclide('U238', K_TABLE, 238.0_dp, 236.0058_dp)
      call load_table(iU238, trim(dd)//'xs_U238_'//trim(tfuel)//'K.dat')
      call load_nubar(iU238, trim(dd)//'nubar_U238.dat')
      call load_inel(iU238, trim(dd)//'inel_U238.dat', trim(dd)//'inel_U238_mt91.dat')
    end if
    if (trim(moderator) == 'water' .and. trim(water_xs) == 'analytic') then
      ! course-model water (effective-range n-p + smooth O), e.g. for migration runs
      iH1 = add_nuclide('H1', K_WATERH, 1.0_dp, 0.999167_dp)
      iOw = add_nuclide('O16w', K_WATERO, 16.0_dp, 15.8575_dp)
      if (trim(fuel) == 'UO2') then
        iO16 = add_nuclide('O16', K_TABLE, 16.0_dp, 15.8575_dp)
        call load_table(iO16, trim(dd)//'xs_O16_'//trim(tmod)//'K.dat')
      end if
    else
      if (trim(fuel) == 'UO2' .or. trim(moderator) == 'water') then
        iO16 = add_nuclide('O16', K_TABLE, 16.0_dp, 15.8575_dp)
        call load_table(iO16, trim(dd)//'xs_O16_'//trim(tmod)//'K.dat')
        iOw = iO16
      end if
      if (trim(moderator) == 'water') then
        iH1 = add_nuclide('H1', K_TABLE, 1.0_dp, 0.999167_dp)
        call load_table(iH1, trim(dd)//'xs_H1_'//trim(tmod)//'K.dat')
      end if
    end if
    if (trim(clad) == 'Zr') then
      if (file_exists(trim(dd)//'xs_Zr_293.6K.dat')) then
        iZr = add_nuclide('Zr', K_TABLE, 91.0_dp, 90.44_dp)
        call load_table(iZr, trim(dd)//'xs_Zr_293.6K.dat')
      else
        iZr = add_nuclide('Zr', K_CONST, 91.0_dp, 90.44_dp)
        nucs(iZr)%c_el = 6.4_dp; nucs(iZr)%c_ab = 0.185_dp
      end if
    end if
  end if

  ! ------------------------------------------------------------ geometry
  select case (trim(mode))
  case ('course')
    if (pitch_list(1) <= 0.0_dp) pitch_list(1) = pitch
    call set_geometry(pitch_list(1), rfuel, rgap, rclad)
  case ('slab', 'migrate')
    call set_geometry(1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp)
  case default
    call set_geometry(pitch, rfuel, rgap, rclad)
  end select
  if (pile) then
    call set_pile()
    if (cp1shape) then
      pm_rmax = 400.0_dp; pm_zmin = pile_zbot; pm_zmax = p_ztop
    else
      pm_rmax = pile_a; pm_zmin = pile_zc - pile_c; pm_zmax = min(pile_zc + pile_c, pile_ztop)
    end if
    block
      integer :: n1, n2
      call count_cells(n1, n2)
      write(*, '(a,a,a,2i8,a,f9.2)') ' pile (', trim(pile_shape), '): oxide, metal lumps =', n1, n2, &
           '   z_top =', p_ztop
    end block
  end if
  th_maxwell = trim(thermal) == 'maxwell'
  kt_th = 8.617333262e-11_dp*t_thermal

  ! ------------------------------------------------------------ materials
  if (trim(mode) == 'keff' .or. trim(mode) == 'migrate') then
    ! fuel (region 1)
    a235 = (enrich/235.0439_dp)/(enrich/235.0439_dp + (1.0_dp - enrich)/238.0508_dp)
    mu = a235*235.0439_dp + (1.0_dp - a235)*238.0508_dp          ! g/mol of U
    select case (trim(fuel))
    case ('UO2')
      nfu = rho_fuel*AVOG/(mu + 2.0_dp*15.9994_dp)*1.0e-24_dp
      call mat_add(1, iU235, a235*nfu); call mat_add(1, iU238, (1.0_dp - a235)*nfu)
      call mat_add(1, iO16, 2.0_dp*nfu)
    case ('Umetal')
      nfu = rho_fuel*AVOG/mu*1.0e-24_dp
      call mat_add(1, iU235, a235*nfu); call mat_add(1, iU238, (1.0_dp - a235)*nfu)
    case ('none')
    case default
      stop 'unknown fuel'
    end select
    ! finite pile: region 2 = metal lumps (natural U metal)
    if (pile) then
      nfu = rho_metal*AVOG/mu*1.0e-24_dp
      call mat_add(2, iU235, a235*nfu); call mat_add(2, iU238, (1.0_dp - a235)*nfu)
    end if
    ! clad (region 3)
    if (iZr > 0) call mat_add(3, iZr, rho_clad*AVOG/91.224_dp*1.0e-24_dp)
    ! moderator (region 4)
    select case (trim(moderator))
    case ('graphite')
      call mat_add(4, iC, rho_mod*AVOG/amass_c*1.0e-24_dp)
      if (c_impurity_mb > 0.0_dp) then
        ! boron-like 1/v absorber riding on the carbon atoms (no scattering)
        iImp = add_nuclide('Cimp', K_CONST, 10.0_dp, 9.93_dp)
        nucs(iImp)%c_el = 0.0_dp; nucs(iImp)%c_ab = c_impurity_mb*1.0e-3_dp
        call mat_add(4, iImp, rho_mod*AVOG/amass_c*1.0e-24_dp)
      end if
    case ('water')
      nmod = rho_mod*AVOG/18.0153_dp*1.0e-24_dp
      call mat_add(4, iH1, 2.0_dp*nmod); call mat_add(4, iOw, nmod)
    case ('none')
    end select
    ! explicit number densities (benchmarks) override the derived ones
    call override(1, iU235, nd_u235); call override(1, iU238, nd_u238); call override(1, iO16, nd_ofuel)
    call override(3, iZr, nd_zr); call override(4, iH1, nd_h); call override(4, iOw, nd_ow)
    call override(4, iC, nd_c)
    ! homogenized cell: smear fuel + clad into the moderator region
    if (igeom == G_HOMOG .and. trim(mode) == 'keff') then
      if (homog_frac >= 0.0_dp) then
        fvol = homog_frac
        vf = fvol; vc = 0.0_dp; vm = 1.0_dp - fvol
      else
        ! volume fractions of the heterogeneous cell being homogenized
        if (trim(homog_cell) == 'rod') then
          vf = PI*rfuel**2/pitch**2
          vc = PI*(max(rclad, rgap, rfuel)**2 - max(rgap, rfuel)**2)/pitch**2
          vm = 1.0_dp - PI*max(rclad, rgap, rfuel)**2/pitch**2
        else
          vf = 4.0_dp/3.0_dp*PI*rfuel**3/pitch**3; vc = 0.0_dp; vm = 1.0_dp - vf
        end if
      end if
      block
        type(material_t) :: mix
        integer :: i
        do i = 1, mats(4)%n
          call mat_add_to(mix, mats(4)%inuc(i), vm*mats(4)%dens(i))
        end do
        do i = 1, mats(1)%n
          call mat_add_to(mix, mats(1)%inuc(i), vf*mats(1)%dens(i))
        end do
        do i = 1, mats(3)%n
          call mat_add_to(mix, mats(3)%inuc(i), vc*mats(3)%dens(i))
        end do
        mats(4) = mix
        mats(1)%n = 0; mats(3)%n = 0
      end block
    end if
  end if

  if (trim(mode) == 'keff') then
    block
      integer :: r, i
      do r = 1, NREG
        do i = 1, mats(r)%n
          write(*, '(a,i2,2x,a8,es14.6)') ' region', r, nucs(mats(r)%inuc(i))%name, mats(r)%dens(i)
        end do
      end do
    end block
  end if
  select case (trim(mode))
  case ('slab');    call run_slab()
  case ('course');  call run_course()
  case ('keff');    call run_keff()
  case ('migrate'); call run_migrate()
  case default;     stop 'unknown mode'
  end select

contains
  subroutine override(r, k, d)
    integer, intent(in) :: r, k
    real(dp), intent(in) :: d
    integer :: i
    if (d <= 0.0_dp .or. k <= 0) return
    do i = 1, mats(r)%n
      if (mats(r)%inuc(i) == k) then
        mats(r)%dens(i) = d; return
      end if
    end do
    call mat_add(r, k, d)
  end subroutine override

  subroutine mat_add_to(m, k, d)
    type(material_t), intent(inout) :: m
    integer, intent(in) :: k
    real(dp), intent(in) :: d
    integer :: i
    do i = 1, m%n
      if (m%inuc(i) == k) then
        m%dens(i) = m%dens(i) + d; return
      end if
    end do
    m%n = m%n + 1; m%inuc(m%n) = k; m%dens(m%n) = d
  end subroutine mat_add_to
end program lattice
