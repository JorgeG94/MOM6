! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the near-boundary horizontal diffusion parameterization.
!!
!! These are the tests of the routines that calculate the fluxes between one pair of columns.  The flux limiters and
!! the linear transition at the base of the boundary layer are off here; they are tested at the level of the driver,
!! on the model grid, in MOM_hor_bnd_diffusion_init_tests.
module MOM_hor_bnd_diffusion_tests

use MOM_error_handler, only : MOM_error, FATAL
use MOM_hor_bnd_diffusion, only : boundary_k_range, fluxes_layer_method, merge_interfaces, sort, unique
use MOM_hor_bnd_diffusion, only : hbd_CS, hor_bnd_diffusion_end, SURFACE, BOTTOM
use MOM_remapping, only : initialize_remapping, extract_member_remapping_CS
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, check_real, check_real_array

implicit none ; private

public :: collect_tests, collect_bottom_zeta_tests

contains

!> Collect the near-boundary horizontal diffusion tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("boundary k range", test_boundary_k_range), &
    new_unittest("sort and unique", test_sort_unique), &
    new_unittest("merge interfaces", test_merge_interfaces), &
    new_unittest("layer fluxes", test_layer_fluxes), &
    new_unittest("layer fluxes without OM4 sub-cells", test_layer_fluxes_no_subcells) ]
end subroutine collect_tests

!> Collect the test of a bottom boundary layer of zero thickness, which is expected to fail until
!! #269 is fixed, and so is run by its own driver.
subroutine collect_bottom_zeta_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("bottom boundary layer of zero thickness (#269)", test_bottom_zeta_zero) ]
end subroutine collect_bottom_zeta_tests

!> Check the indices and fractional positions returned by boundary_k_range for one case.
subroutine check_k_range(boundary, h, hbl, k_top_ans, zeta_top_ans, k_bot_ans, zeta_bot_ans, label, error)
  integer,          intent(in) :: boundary     !< Which boundary layer, SURFACE or BOTTOM [nondim]
  real,             intent(in) :: h(2)         !< Layer thicknesses [m]
  real,             intent(in) :: hbl          !< Boundary layer depth [m]
  integer,          intent(in) :: k_top_ans    !< Expected index of the cell containing the top of the boundary
  real,             intent(in) :: zeta_top_ans !< Expected fractional position of the top of the boundary [nondim]
  integer,          intent(in) :: k_bot_ans    !< Expected index of the cell containing the bottom of the boundary
  real,             intent(in) :: zeta_bot_ans !< Expected fractional position of the bottom of the boundary [nondim]
  character(len=*), intent(in) :: label        !< Description of this case
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  ! Local variables
  integer :: k_top    ! Index of cell containing top of boundary
  real    :: zeta_top ! Fractional position in the cell of the top [nondim]
  integer :: k_bot    ! Index of cell containing bottom of boundary
  real    :: zeta_bot ! Fractional position in the cell of the bottom [nondim]

  call boundary_k_range(boundary, 2, h, hbl, k_top, zeta_top, k_bot, zeta_bot)

  call check(error, k_top, k_top_ans, more=label//": k_top")
  call check_real(error, zeta_top, zeta_top_ans, more=label//": zeta_top", thr=0.)
  call check(error, k_bot, k_bot_ans, more=label//": k_bot")
  call check_real(error, zeta_bot, zeta_bot_ans, more=label//": zeta_bot", thr=0.)
end subroutine check_k_range

!> Check the range of layers and fractional positions spanned by a boundary layer.
!!
!! For a surface boundary layer, zeta_bot is the fraction of layer k_bot that is within the boundary layer,
!! measured from the top of the layer, as documented.  For a bottom boundary layer the routine mirrors this:
!! zeta_top is the fraction of layer k_top that is within the boundary layer, measured from the bottom of the layer
!! (so 0.75 when the top of the boundary layer is a quarter of the way down the layer), and zeta_bot is 0.  This is
!! not the convention of the documentation of zeta_top in boundary_k_range ("0 at top, 1 at bottom"), but it is
!! the one of the original tests of the module, which these cases reproduce, and of the formula for every nonzero
!! depth.  Nothing in the model uses the bottom boundary layer yet (fluxes_layer_method has a TODO for it).
!! With hbl = 0, the early return gives zeta_top = 1 rather than 0, the same result as a boundary layer that
!! fills the bottom layer (#269), so that value is checked by test_bottom_zeta_zero only.
subroutine test_boundary_k_range(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer :: k_top    ! Index of cell containing top of boundary
  real    :: zeta_top ! Fractional position in the cell of the top [nondim]
  integer :: k_bot    ! Index of cell containing bottom of boundary
  real    :: zeta_bot ! Fractional position in the cell of the bottom [nondim]

  call check_k_range(SURFACE, (/5.,5./), 0., 1, 0., 1, 0., "Surface boundary layer of zero thickness", error)
  call check_k_range(SURFACE, (/5.,5./), 5., 1, 0., 1, 1., "Surface boundary spans the entire top cell", error)
  call check_k_range(SURFACE, (/5.,5./), 10., 1, 0., 2, 1., "Surface boundary spans the entire column", error)
  call check_k_range(BOTTOM, (/5.,5./), 5., 2, 1., 2, 0., "Bottom boundary spans the entire bottom cell", error)
  call check_k_range(BOTTOM, (/5.,5./), 10., 1, 1., 2, 0., "Bottom boundary spans the entire column", error)
  call check_k_range(SURFACE, (/10.,10./), 17.5, 1, 0., 2, 0.75, "Surface boundary intersects second layer", error)
  call check_k_range(SURFACE, (/10.,10./), 2.5, 1, 0., 1, 0.25, "Surface boundary intersects first layer", error)
  call check_k_range(SURFACE, (/10.,10./), 21.0, 1, 0., 2, 1., &
                     "Surface boundary is deeper than column thickness", error)
  call check_k_range(BOTTOM, (/10.,10./), 17.5, 1, 0.75, 2, 0., "Bottom boundary intersects first layer", error)
  call check_k_range(BOTTOM, (/10.,10./), 2.5, 2, 0.25, 2, 0., "Bottom boundary intersects second layer", error)
  call check_k_range(BOTTOM, (/10.,10./), 20.0, 1, 1., 2, 0., "Bottom boundary is the column thickness", error)

  ! A bottom boundary layer of zero thickness is in the bottom layer; zeta_top is checked in test_bottom_zeta_zero.
  call boundary_k_range(BOTTOM, 2, (/5.,5./), 0., k_top, zeta_top, k_bot, zeta_bot)
  call check(error, k_top, 2, more="Bottom boundary layer of zero thickness: k_top")
  call check(error, k_bot, 2, more="Bottom boundary layer of zero thickness: k_bot")
  call check_real(error, zeta_bot, 0., more="Bottom boundary layer of zero thickness: zeta_bot", thr=0.)
end subroutine test_boundary_k_range

!> A bottom boundary layer of zero thickness has none of the bottom layer in it, so zeta_top should be 0, which is
!! also the limit of the result for a boundary layer that is thinner and thinner.  The early return for hbl = 0 in
!! boundary_k_range gives 1, the same result as for a boundary layer that fills the bottom layer, so the two cannot
!! be told apart.  This test is expected to fail until #269 is fixed.
subroutine test_bottom_zeta_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer :: k_top    ! Index of cell containing top of boundary
  real    :: zeta_top ! Fractional position in the cell of the top [nondim]
  integer :: k_bot    ! Index of cell containing bottom of boundary
  real    :: zeta_bot ! Fractional position in the cell of the bottom [nondim]

  ! The result for a very thin boundary layer, which is the limit for a boundary layer of zero thickness
  call boundary_k_range(BOTTOM, 2, (/5.,5./), 5.0e-10, k_top, zeta_top, k_bot, zeta_bot)
  call check(error, k_top, 2, more="Bottom boundary layer of 5e-10: k_top")
  call check_real(error, zeta_top, 0., thr=1.0e-9, more="Bottom boundary layer of 5e-10: zeta_top")
  call boundary_k_range(BOTTOM, 2, (/5.,5./), 0., k_top, zeta_top, k_bot, zeta_bot)
  call check(error, k_top, 2, more="Bottom boundary layer of zero thickness: k_top")
  call check_real(error, zeta_top, 0., thr=0., &
                  more="Bottom boundary layer of zero thickness: zeta_top (#269)")
end subroutine test_bottom_zeta_zero

!> Check sorting an array and finding the unique values in an array.
subroutine test_sort_unique(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: eta1(3) ! Interface positions to be sorted [m]
  real, allocatable :: h1(:) ! The unique values [m]

  eta1 = (/1., 0., 0.1/)
  call sort(eta1, 3)
  call check_real_array(error, eta1, (/0., 0.1, 1./), more="Sorting array", thr=0.)

  call unique((/0., 1., 1., 2./), 4, h1)
  call check_real_array(error, h1, (/0., 1., 2./), more="Unique values", thr=0.)
  deallocate(h1)

  call unique((/0., 1., 1., 2., 3./), 5, h1, 2.)
  call check_real_array(error, h1, (/0., 1., 2./), more="Unique values with maximum depth", thr=0.)
  deallocate(h1)
end subroutine test_sort_unique

!> Check the merging of the interfaces of two columns and their boundary layer depths.
subroutine test_merge_interfaces(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, parameter :: H_subroundoff = 1.0E-20 ! A negligible thickness [m]
  real, allocatable :: h1(:) ! The merged layer thicknesses [m]

  call merge_interfaces(2, (/1., 2./), (/1., 2./), 1.5, 1.5, H_subroundoff, h1)
  call check_real_array(error, h1, (/1., 0.5/), more="h_L = h_R and BLD_L = BLD_R", thr=0.)
  deallocate(h1)

  call merge_interfaces(2, (/1., 2./), (/1., 2./), 0.5, 1.5, H_subroundoff, h1)
  call check_real_array(error, h1, (/0.5, 0.5, 0.5/), more="h_L = h_R and BLD_L /= BLD_R", thr=0.)
  deallocate(h1)

  call merge_interfaces(2, (/1., 3./), (/2., 2./), 1.5, 1.5, H_subroundoff, h1)
  call check_real_array(error, h1, (/1., 0.5/), more="h_L /= h_R and BLD_L = BLD_R", thr=0.)
  deallocate(h1)

  call merge_interfaces(2, (/1., 3./), (/2., 2./), 0.5, 1.5, H_subroundoff, h1)
  call check_real_array(error, h1, (/0.5, 0.5, 0.5/), more="h_L /= h_R and BLD_L /= BLD_R", thr=0.)
  deallocate(h1)

  call merge_interfaces(2, (/2., 3./), (/2., 2./), 1.0, 2.0, H_subroundoff, h1)
  call check_real_array(error, h1, (/1., 1./), more="Left deeper than right, h_L /= h_R and BLD_L /= BLD_R", thr=0.)
  deallocate(h1)

  call merge_interfaces(2, (/4., 0./), (/2., 2./), 2.0, 2.0, H_subroundoff, h1)
  call check_real_array(error, h1, (/2./), more="Left has zero thickness, h_L /= h_R and BLD_L = BLD_R", thr=0.)
  deallocate(h1)

  call merge_interfaces(2, (/4., 0./), (/2., 2./), 1.0, 2.0, H_subroundoff, h1)
  call check_real_array(error, h1, (/1., 1./), more="Left has zero thickness, h_L /= h_R and BLD_L /= BLD_R", thr=0.)
  deallocate(h1)

  call merge_interfaces(2, (/2., 2./), (/0., 4./), 2.0, 2.0, H_subroundoff, h1)
  call check_real_array(error, h1, (/2./), more="Right has zero thickness, h_L /= h_R and BLD_L = BLD_R", thr=0.)
  deallocate(h1)

  call merge_interfaces(2, (/2., 2./), (/0., 4./), 1.0, 2.0, H_subroundoff, h1)
  call check_real_array(error, h1, (/1., 1./), more="Right has zero thickness, h_L /= h_R and BLD_L /= BLD_R", thr=0.)
  deallocate(h1)

  call merge_interfaces(3, (/2., 2., 0./), (/2., 2., 1./), 4., 4., H_subroundoff, h1)
  call check_real_array(error, h1, (/2., 2./), more="Right deeper than left, h_L /= h_R and BLD_L = BLD_R", thr=0.)
  deallocate(h1)

  call merge_interfaces(4, (/2., 2., 1., 1./), (/1., 1., .5, .5/), 3., 3., H_subroundoff, h1)
  call check_real_array(error, h1, (/1., 1., .5, .5/), &
                        more="Right and left small values at bottom, h_L /= h_R and BLD_L = BLD_R", thr=0.)
  deallocate(h1)
end subroutine test_merge_interfaces

!> Set up a horizontal boundary diffusion control structure with two HBD-grid points and a PLM remapping.
subroutine setup_hbd_CS(CS, om4_subcells)
  type(hbd_CS), pointer :: CS !< Horizontal boundary diffusion control structure to set up
  logical, intent(in)   :: om4_subcells !< If true, use the OM4 remapping via sub-cells

  allocate(CS)
  CS%linear = .false.
  CS%H_subroundoff = 1.0E-20
  CS%debug = .false.
  CS%limiter = .false.
  CS%limiter_remap = .false.
  CS%hbd_nk = 2 + (2*2)
  call initialize_remapping( CS%remap_CS, 'PLM', boundary_extrapolation=.true., &
                             om4_remap_via_sub_cells=om4_subcells, & ! See the case marked below.
                             check_reconstruction=.true., check_remapping=.true., &
                             h_neglect=CS%H_subroundoff, h_neglect_edge=CS%H_subroundoff)
  call extract_member_remapping_CS(CS%remap_CS, degree=CS%deg)
  allocate(CS%hbd_grd_u(1,1,CS%hbd_nk), source=0.0)
  allocate(CS%hbd_u_kmax(1,1), source=0)
end subroutine setup_hbd_CS

!> Set the HBD grid in the control structure and calculate the layer fluxes for one case, and check them.
subroutine check_flux_case(hbl_L, hbl_R, h_L, h_R, phi_L, phi_R, khtr_u, F_ans, label, CS, error)
  real,             intent(in) :: hbl_L      !< Depth of the boundary layer, left [m]
  real,             intent(in) :: hbl_R      !< Depth of the boundary layer, right [m]
  real,             intent(in) :: h_L(2)     !< Layer thicknesses, left [m]
  real,             intent(in) :: h_R(2)     !< Layer thicknesses, right [m]
  real,             intent(in) :: phi_L(2)   !< Tracer values, left [conc]
  real,             intent(in) :: phi_R(2)   !< Tracer values, right [conc]
  real,             intent(in) :: khtr_u(3)  !< Horizontal diffusivities at the U-point and interfaces [m2 s-1]
  real,             intent(in) :: F_ans(2)   !< Expected diffusive flux within each layer [conc m3 s-1]
  character(len=*), intent(in) :: label      !< Description of this case
  type(hbd_CS),     pointer    :: CS         !< Horizontal boundary diffusion control structure
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  ! Local variables
  real, allocatable :: dz_top(:) ! The HBD grid thicknesses from merge_interfaces [m]
  real :: F_layer(2) ! Diffusive flux within each layer at the U-point [conc m3 s-1]
  integer :: nk_hbd ! The number of layers in the HBD grid

  ! Set the HBD grid in the same way as hbd_grid does, but for a single column pair.
  CS%hbd_grd_u(1,1,:) = 0.0
  CS%hbd_u_kmax(1,1)  = 0
  call merge_interfaces(2, h_L, h_R, hbl_L, hbl_R, CS%H_subroundoff, dz_top)
  nk_hbd = size(dz_top)
  if (nk_hbd > CS%hbd_nk) &
    call MOM_error(FATAL, "MOM_hor_bnd_diffusion_tests: check_flux_case, nk cannot be > CS%hbd_nk")
  CS%hbd_u_kmax(1,1) = nk_hbd
  CS%hbd_grd_u(1,1,1:nk_hbd) = dz_top(1:nk_hbd)
  deallocate(dz_top)

  call fluxes_layer_method(SURFACE, 2, hbl_L, hbl_R, h_L, h_R, phi_L, phi_R, &
                           khtr_u, F_layer, 1., 1., CS%hbd_u_kmax(1,1), CS%hbd_grd_u(1,1,:), CS)
  call check_real_array(error, F_layer, F_ans, more=label, thr=1.0e-14*max(1.0, maxval(abs(F_ans))))
end subroutine check_flux_case

!> Check the diffusive fluxes calculated with the layer by layer method.
subroutine test_layer_fluxes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hbd_CS), pointer :: CS => NULL() ! Horizontal boundary diffusion control structure

  call setup_hbd_CS(CS, om4_subcells=.true.)

  ! All cases in this section have hbl which are equal to the column thicknesses
  call check_flux_case(2., 2., (/2.,2./), (/2.,2./), (/0.,0./), (/1.,1./), (/1.,1.,1./), (/-2.0,0.0/), &
                       "Equal hbl and same layer thicknesses (gradient from right to left)", CS, error)
  call check_flux_case(2., 2., (/2.,2./), (/2.,2./), (/2.,1./), (/1.,1./), (/0.5,0.5,0.5/), (/1.0,0.0/), &
                       "Equal hbl and same layer thicknesses (gradient from left to right)", CS, error)
  ! The next case pins the OM4 remapping via sub-cells (the default of HBD_REMAPPING_USE_OM4_SUBCELLS).  With
  ! PLM and boundary extrapolation, layer 2 of the right column goes linearly from 1 to 3, and the second layer of
  ! the HBD grid is its top half, whose mean is 1.5, but the OM4 algorithm gives the mean of the whole layer, 2,
  ! when the target column is shorter than the source column, so the flux is -2 * 2 rather than -2 * 1.5.  The
  ! same case with the remapping that is recommended instead is in test_layer_fluxes_no_subcells.
  call check_flux_case(2., 2., (/1.,2./), (/1.,2./), (/0.,0./), (/0.5,2./), (/2.,2.,2./), (/-1.0,-4.0/), &
                       "hbl < column thickness, hbl same, linear profile right, khtr=2", CS, error)
  call check_flux_case(12., 20., (/6.,6./), (/10.,10./), (/1.,1./), (/1.,1./), (/1.,1.,1./), (/0.,0./), &
                       "Different hbl and different column thicknesses (zero gradient)", CS, error)
  call check_flux_case(15., 10., (/10.,5./), (/10.,0./), (/1.,1./), (/0.,0./), (/1.,1.,1./), (/10.,0.0/), &
                       "Different hbl and different column thicknesses (gradient from left to right)", CS, error)

  ! The diffusivity in a layer is the mean of the values at its interfaces, 1.5 and 2.5 here, times the thickness
  ! of 2 and the difference of 1.
  call check_flux_case(4., 4., (/2.,2./), (/2.,2./), (/0.,0./), (/1.,1./), (/1.,2.,3./), (/-3.0,-5.0/), &
                       "Diffusivity that increases with depth", CS, error)
  ! With different boundary layer depths on the same grid, the HBD grid is (1, 1, 1) and the flux is in the HBD
  ! layers above the shallower boundary layer (the first only), which is within the first native layer.
  call check_flux_case(1., 3., (/2.,2./), (/2.,2./), (/0.,0./), (/1.,1./), (/1.,1.,1./), (/-1.0,0.0/), &
                       "Different hbl on the same grid, the flux is above the shallower hbl", CS, error)
  ! There is no flux in a native layer whose center is below the shallower boundary layer, even if there is a flux
  ! on the HBD grid in the part of it that is above the boundary layer.
  call check_flux_case(0.5, 3., (/2.,2./), (/2.,2./), (/0.,0./), (/1.,1./), (/1.,1.,1./), (/0.0,0.0/), &
                       "Different hbl, the center of the first layer is below the shallower hbl", CS, error)
  ! The thickness at the velocity point is the harmonic mean of the two thicknesses, 1.5 for the two layers here.
  ! The HBD grid is (1, 1) and the flux of -1 per unit thickness fills the first layer, of 1.5, and part of the
  ! second, whose center is below the boundary layers.
  call check_flux_case(2., 2., (/1.,3./), (/3.,1./), (/0.,0./), (/1.,1./), (/1.,1.,1./), (/-1.5,0.0/), &
                       "Different layer thicknesses, the harmonic mean thickness", CS, error)
  ! A layer is below the boundary layer if the deeper of its centers in the two columns (1.5 here) is below it.
  call check_flux_case(1., 1., (/1.,3./), (/3.,1./), (/0.,0./), (/1.,1./), (/1.,1.,1./), (/0.0,0.0/), &
                       "Different layer thicknesses, the deeper center is below hbl", CS, error)
  ! There is no flux if either boundary layer has no thickness.  This is only distinguished from the cut of the
  ! layers below the shallower boundary layer with the linear transition, which cuts below the deeper one instead.
  CS%linear = .true.
  call check_flux_case(0., 2., (/2.,2./), (/2.,2./), (/0.,0./), (/1.,1./), (/1.,1.,1./), (/0.0,0.0/), &
                       "One boundary layer of zero thickness, with the linear transition", CS, error)
  CS%linear = .false.

  call hor_bnd_diffusion_end(CS)
end subroutine test_layer_fluxes

!> Check the diffusive fluxes with the remapping that does not use the OM4 sub-cells, which is recommended.
subroutine test_layer_fluxes_no_subcells(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hbd_CS), pointer :: CS => NULL() ! Horizontal boundary diffusion control structure

  call setup_hbd_CS(CS, om4_subcells=.false.)
  ! This is the case of test_layer_fluxes that depends on the remapping: layer 2 of the right column goes linearly
  ! from 1 to 3, and the mean of its top half, which is the second layer of the HBD grid, is 1.5.
  call check_flux_case(2., 2., (/1.,2./), (/1.,2./), (/0.,0./), (/0.5,2./), (/2.,2.,2./), (/-1.0,-3.0/), &
                       "hbl < column thickness, hbl same, linear profile right, khtr=2, no sub-cells", CS, error)
  call check_flux_case(2., 2., (/2.,2./), (/2.,2./), (/0.,0./), (/1.,1./), (/1.,1.,1./), (/-2.0,0.0/), &
                       "Equal hbl and same layer thicknesses, no sub-cells", CS, error)
  call hor_bnd_diffusion_end(CS)
end subroutine test_layer_fluxes_no_subcells

end module MOM_hor_bnd_diffusion_tests
