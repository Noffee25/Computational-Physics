!=======================================================================
! test_pile.f90 -- CP-1 as-built shape: lump counts, volume, effective
! radius versus the dead-graphite skin and the number of layers.
! Fermi (1952) Table IX: 19,480 uranium lumps in the pile (2060 metal);
! pile volume assumed by Fermi: 1.95e8 cm^3 (equivalent ellipsoid 388/309 cm).
!=======================================================================
program test_pile
  use mc_kinds
  use mc_params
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
  integer :: n1, n2, i, k, nin, ns, il
  real(dp) :: skins(6) = [0.0_dp, 15.0_dp, 25.0_dp, 30.48_dp, 35.0_dp, 45.0_dp]
  real(dp) :: q(3), vbox, vol
  integer :: layers(14) = [15, 19, 23, 25, 29, 33, 36, 41, 45, 47, 51, 54, 57, 75]
  call rng_seed(4242)
  pile = .true.; pile_shape = 'cp1'; geom = 'sphere'
  prof_n = 4
  prof_z(1:4) = pile_zbot + [41.0_dp, 44.5_dp, 51.0_dp, 55.5_dp]*10.4775_dp
  prof_r(1:4) = [12.1_dp, 11.7_dp, 9.3_dp, 6.8_dp]*30.48_dp
  call set_geometry(20.955_dp, 4.375_dp, 0.0_dp, 0.0_dp)
  pile_layers = 57; call set_pile()
  write(*, '(a)') ' skin(cm)   oxide   metal(r=0)'
  do i = 1, 6
    pile_skin = skins(i); pile_rmetal = 0.0_dp
    call count_cells(n1, n2)
    write(*, '(f8.2,2i8)') skins(i), n1, n2
  end do
  ! volume and z-extent at 57 layers
  ns = 4000000; nin = 0
  vbox = (2.0_dp*pile_half)**2*(p_ztop - pile_zbot)
  do k = 1, ns
    q = [(2.0_dp*urand() - 1.0_dp)*pile_half, (2.0_dp*urand() - 1.0_dp)*pile_half, &
         pile_zbot + urand()*(p_ztop - pile_zbot)]
    if (inside_pile(q)) nin = nin + 1
  end do
  vol = vbox*real(nin, dp)/real(ns, dp)
  write(*, '(a,es12.4,a)') ' volume at 57 layers = ', vol, ' cm^3 (Fermi: 1.95e8)'
  write(*, '(a,f9.2,a,f9.2)') ' z_top = ', p_ztop, '   height above floor = ', p_ztop - pile_zbot
  ! lumps versus layers for skin = 30.48 cm
  pile_skin = 30.48_dp
  write(*, '(a)') ' layers  z_top   oxide(skin 1 ft)  volume(cm^3)'
  do il = 1, size(layers)
    pile_layers = layers(il); call set_pile()
    call count_cells(n1, n2)
    nin = 0
    vbox = (2.0_dp*pile_half)**2*(p_ztop - pile_zbot)
    do k = 1, 400000
      q = [(2.0_dp*urand() - 1.0_dp)*pile_half, (2.0_dp*urand() - 1.0_dp)*pile_half, &
           pile_zbot + urand()*(p_ztop - pile_zbot)]
      if (inside_pile(q)) nin = nin + 1
    end do
    write(*, '(i6,f9.2,i10,es14.4)') layers(il), p_ztop, n1, vbox*real(nin, dp)/400000.0_dp
  end do
  ! metal region size for 2060 metal lumps, centred at mid-height of the planned sphere
  pile_layers = 57; call set_pile(); pile_skin = 30.48_dp
  write(*, '(a)') ' metal-centre z   r_metal  n_metal'
  do i = 0, 8
    pile_mz = p_sz - 40.0_dp*real(i, dp)/2.0_dp
    do k = 140, 190, 2
      pile_rmetal = real(k, dp)
      call count_cells(n1, n2)
      if (n2 >= 2060) exit
    end do
    write(*, '(f12.2,f10.1,i8)') pile_mz, pile_rmetal, n2
  end do
end program test_pile
