! skin calibration (total lumps = 19,480) and metal-region radius (2060 lumps)
program test_pile2
  use mc_kinds
  use mc_params
  use mc_geom
  implicit none
  integer :: n1, n2, i, k
  real(dp) :: sk
  pile = .true.; pile_shape = 'cp1'; geom = 'sphere'
  prof_n = 4
  prof_z(1:4) = pile_zbot + [41.0_dp, 44.5_dp, 51.0_dp, 55.5_dp]*10.4775_dp
  prof_r(1:4) = [12.1_dp, 11.7_dp, 9.3_dp, 6.8_dp]*30.48_dp
  call set_geometry(20.955_dp, 4.375_dp, 0.0_dp, 0.0_dp)
  pile_layers = 57; call set_pile()
  do i = 0, 24
    sk = 6.0_dp + 0.25_dp*i
    pile_skin = sk; pile_rmetal = 0.0_dp
    call count_cells(n1, n2)
    write(*, '(a,f7.2,a,i7)') ' skin', sk, '  lumps', n1 + n2
  end do
  pile_skin = 9.0_dp; pile_mz = pile_zbot + 309.0_dp
  do k = 150, 180, 2
    pile_rmetal = real(k, dp)
    call count_cells(n1, n2)
    write(*, '(a,f7.1,a,f8.2,a,2i7)') ' rmetal', pile_rmetal, '  mz', pile_mz, '  oxide/metal', n1, n2
  end do
end program test_pile2
