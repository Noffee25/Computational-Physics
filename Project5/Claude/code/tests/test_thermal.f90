!=======================================================================
! test_thermal.f90 -- thermal random walk in class graphite, by hand:
! start at E = 0.02 eV, scatter with class_scatter until absorbed;
! L^2 = <r^2>/6 must equal 1/(3 Sigma_a Sigma_t) for isotropic scattering.
!=======================================================================
program test_thermal
  use mc_kinds
  use mc_params
  use mc_ext
  use mc_xs
  use mc_mat
  implicit none
  integer :: kc, j, nh, ncol
  real(dp) :: p(3), u(3), e, tau, r2, sncol, st, sel, sc, sf, so, l2an
  real(dp) :: m1
  call rng_seed(99)
  kc = add_nuclide('C', K_CLASSC, 12.0_dp, 11.8969_dp)
  call mat_add(4, kc, 1.62_dp*AVOG/12.0_dp*1.0e-24_dp)
  call micro(kc, 2.0e-8_dp, st, sel, sc, sf, so)
  write(*, '(a,4es14.6)') ' micro at 0.02 eV: st sel sc =', st, sel, sc
  call macro(4, 2.0e-8_dp)
  write(*, '(a,2es14.6)') ' macro: Sigma_t, Sigma_c =', c_sigt, c_sigc
  l2an = 1.0_dp/(3.0_dp*c_sigc*c_sigt)
  write(*, '(a,f10.2)') ' analytic L^2 = 1/(3 Sa St) = ', l2an
  nh = 100000; r2 = 0; sncol = 0; m1 = 0
  do j = 1, nh
    p = 0; e = 2.0e-8_dp; call iso_dir(u); ncol = 0
    do
      call macro(4, e)
      tau = -log(urand())
      p = p + tau/c_sigt*u
      ncol = ncol + 1
      if (urand()*c_sigt < c_sigc) exit
      call class_scatter(12.0_dp, e, u, .true.)
    end do
    r2 = r2 + sum(p*p); sncol = sncol + ncol
  end do
  write(*, '(a,f10.2,a,f10.2)') ' MC L^2 = ', r2/nh/6.0_dp, '   <ncol> = ', sncol/nh
  write(*, '(a,f10.2)') ' expected <ncol> = St/Sa = ', c_sigt/c_sigc
end program test_thermal
