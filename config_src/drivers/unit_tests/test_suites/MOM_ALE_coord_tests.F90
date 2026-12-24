! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the column builders of the z*, sigma and rho vertical coordinates.
!!
!! The routines tested here work in internal thickness units [H ~> m or kg m-2] or [Z ~> m].  With
!! all unit-conversion factors set to 1 these are numerically the same as meters, which is what is
!! assumed in the comments below.  Interface positions are heights, positive upward, so the
!! sea floor is at -depth and the sea surface is at eta = totalThickness - depth.
module MOM_ALE_coord_tests

use coord_zlike,    only : zlike_CS, init_coord_zlike, set_zlike_params, build_zstar_column, end_coord_zlike
use coord_sigma,    only : sigma_CS, init_coord_sigma, set_sigma_params, build_sigma_column, end_coord_sigma
use coord_rho,      only : rho_CS, init_coord_rho, set_rho_params, build_rho_column, end_coord_rho
use coord_rho,      only : old_inflate_layers_1d, copy_finite_thicknesses, build_rho_column_iteratively
use MOM_remapping,  only : remapping_CS, initialize_remapping, end_remapping
use regrid_interp,  only : interp_CS_type, set_interp_scheme, set_interp_extrap, set_interp_answer_date
use MOM_EOS,        only : EOS_type, EOS_manual_init, EOS_LINEAR
use regrid_consts,  only : coordinateMode, coordinateUnits, state_dependent
use regrid_consts,  only : REGRIDDING_LAYER, REGRIDDING_ZSTAR, REGRIDDING_RHO, REGRIDDING_SIGMA, REGRIDDING_HYCOM1
use regrid_consts,  only : REGRIDDING_SIGMA_SHELF_ZSTAR, REGRIDDING_ADAPTIVE, REGRIDDING_HYBGEN, REGRIDDING_ARBITRARY
use testdrive,      only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, check_real, check_real_array

implicit none ; private

public :: collect_tests

contains

!> Collect the ALE coordinate column builder tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("zlike lifecycle", test_zlike_lifecycle), &
    new_unittest("zstar flat surface reproduces resolution", test_zstar_flat), &
    new_unittest("zstar stretches with positive eta", test_zstar_stretch_up), &
    new_unittest("zstar compresses with negative eta", test_zstar_stretch_down), &
    new_unittest("zstar thickness conserved and monotonic", test_zstar_conserved), &
    new_unittest("zstar bottom layers squeezed in shallow water", test_zstar_shallow), &
    new_unittest("zstar min_thickness capped at mean thickness", test_zstar_min_cap), &
    new_unittest("zstar zScale and eta_orig", test_zstar_zscale_eta), &
    new_unittest("zstar rigid top at zero matches default", test_zstar_rigid_zero), &
    new_unittest("zstar rigid top below surface", test_zstar_rigid_below), &
    new_unittest("zstar rigid top and sea floor clamps", test_zstar_rigid_clamps), &
    new_unittest("sigma lifecycle", test_sigma_lifecycle), &
    new_unittest("sigma layers are fractions of the column", test_sigma_fractions), &
    new_unittest("sigma flat surface and uniform fractions", test_sigma_uniform), &
    new_unittest("sigma inflates thin layers", test_sigma_inflate), &
    new_unittest("rho lifecycle", test_rho_lifecycle), &
    new_unittest("rho linear stratification places target densities", test_rho_linear), &
    new_unittest("rho densities at the reference pressure", test_rho_ref_pressure), &
    new_unittest("rho rigid top is ignored", test_rho_rigid_top), &
    new_unittest("rho integrating downward", test_rho_downward), &
    new_unittest("rho out-of-range targets inflate vanished layers", test_rho_out_of_range), &
    new_unittest("rho single massive layer", test_rho_single_layer), &
    new_unittest("rho shorter column keeps its thickness", test_rho_short_column), &
    new_unittest("rho column from the iterative builder", test_rho_iterative), &
    new_unittest("copy_finite_thicknesses", test_copy_finite_thicknesses), &
    new_unittest("old_inflate_layers_1d", test_old_inflate_layers), &
    new_unittest("coordinate modes, units and state dependence", test_regrid_consts) ]
end subroutine collect_tests

!> Check that the zlike control structure can be initialized and deallocated.
subroutine test_zlike_lifecycle(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(zlike_CS), pointer :: CS ! The z-like coordinate control structure
  real :: zi(3) ! Interface positions [m]

  nullify(CS)
  call init_coord_zlike(CS, 2, [10., 20.])
  call check(error, associated(CS), .true., more="associated after init")
  call set_zlike_params(CS, min_thickness=0.5)
  ! The minimum thickness of 0.5 does not bind for the 10 m and 20 m layers of a 30 m column.
  call build_zstar_column(CS, 30., 30., zi)
  call check_real_array(error, zi, [0., -10., -30.], more="column built from initialized CS", thr=0.)
  call end_coord_zlike(CS)
  call check(error, associated(CS), .false., more="associated after end")
end subroutine test_zlike_lifecycle

!> With a flat free surface (eta=0) a z* column reproduces the target resolution exactly.
subroutine test_zstar_flat(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(zlike_CS), pointer :: CS ! The z-like coordinate control structure
  real :: zi(5) ! Interface positions [m]

  nullify(CS)
  call init_coord_zlike(CS, 4, [10., 20., 30., 40.])
  call set_zlike_params(CS, min_thickness=0.1)
  ! The depth equals the total thickness, so eta=0 and the stretching is exactly 1.
  call build_zstar_column(CS, 100., 100., zi)
  call check_real_array(error, zi, [0., -10., -30., -60., -100.], &
                        more="interfaces equal the cumulative resolution", thr=0.)
  call end_coord_zlike(CS)
end subroutine test_zstar_flat

!> A column with the surface raised by eta is stretched by (H+eta)/H.
subroutine test_zstar_stretch_up(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(zlike_CS), pointer :: CS ! The z-like coordinate control structure
  real :: zi(5) ! Interface positions [m]
  real :: s     ! The stretching factor [nondim]

  nullify(CS)
  call init_coord_zlike(CS, 4, [10., 20., 30., 40.])
  call set_zlike_params(CS, min_thickness=0.1)
  s = 110. / 100.
  ! eta = +10 m, so layer thicknesses are s*[10,20,30,40] and the top is at eta=10.  The tolerance
  ! allows for a few roundoff errors on values of order 100.
  call build_zstar_column(CS, 100., 110., zi)
  call check_real_array(error, zi, [10., 10. - 10.*s, 10. - 30.*s, 10. - 60.*s, -100.], &
                        more="stretched interfaces", thr=1.e-12)
  call check_real(error, zi(1), 10., more="top is at eta", thr=0.)
  call check_real(error, zi(5), -100., more="bottom is at -depth", thr=0.)
  call end_coord_zlike(CS)
end subroutine test_zstar_stretch_up

!> A column with the surface lowered by eta is compressed by (H+eta)/H.
subroutine test_zstar_stretch_down(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(zlike_CS), pointer :: CS ! The z-like coordinate control structure
  real :: zi(5) ! Interface positions [m]
  real :: s     ! The stretching factor [nondim]

  nullify(CS)
  call init_coord_zlike(CS, 4, [10., 20., 30., 40.])
  call set_zlike_params(CS, min_thickness=0.1)
  s = 80. / 100.
  call build_zstar_column(CS, 100., 80., zi)
  call check_real_array(error, zi, [-20., -20. - 10.*s, -20. - 30.*s, -20. - 60.*s, -100.], &
                        more="compressed interfaces for eta=-20", thr=1.e-12)
  call end_coord_zlike(CS)
end subroutine test_zstar_stretch_down

!> The interfaces span exactly [-depth, eta] and are monotonic for a range of free surface heights, and in
!! columns shallower than the target resolution the deepest layers are inflated to the minimum thickness.
subroutine test_zstar_conserved(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(zlike_CS), pointer :: CS ! The z-like coordinate control structure
  real :: zi(6)     ! Interface positions [m]
  real :: depth(6)  ! Depths of the sea floor [m]
  real :: eta(6)    ! Free surface heights [m]
  real :: h_min     ! The smallest layer thickness [m]
  integer :: n, k

  nullify(CS)
  call init_coord_zlike(CS, 5, [5., 10., 15., 20., 25.])
  call set_zlike_params(CS, min_thickness=0.01)
  ! In the first four columns the 75 m of target resolution fit in the column, so no layer is inflated.  In the
  ! last two the sea floor at -20 m is above the notional levels at about -30 and -50 m, so the two deepest
  ! layers are inflated to the minimum thickness, which then binds.
  depth = [75., 75., 75., 75., 20., 20.]
  eta = [-30., -1., 0., 40., 0., -1.]
  do n = 1, size(eta)
    call build_zstar_column(CS, depth(n), depth(n) + eta(n), zi)
    call check_real(error, zi(1), eta(n), more="top is at eta", thr=0.)
    call check_real(error, zi(6), -depth(n), more="bottom is at -depth", thr=0.)
    h_min = huge(h_min)
    do k = 1, 5 ; h_min = min(h_min, zi(k) - zi(k+1)) ; enddo
    ! The tolerance allows for the roundoff in the differences of interface heights of order 20 m.
    call check(error, h_min >= 0.01 - 1.e-12, .true., more="all layers at least min_thickness")
    if (depth(n) < 75.) then
      call check_real(error, h_min, 0.01, more="the minimum thickness binds in a shallow column", thr=1.e-12)
      call check_real_array(error, zi(4:5) - zi(5:6), [0.01, 0.01], &
                            more="the two deepest layers are inflated", thr=1.e-12)
    endif
  enddo
  call end_coord_zlike(CS)
end subroutine test_zstar_conserved

!> If the depth is less than the sum of the target resolution, the deepest layers are squeezed to
!! the minimum thickness and the layers above are not disturbed.
subroutine test_zstar_shallow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(zlike_CS), pointer :: CS ! The z-like coordinate control structure
  real :: zi(5) ! Interface positions [m]

  nullify(CS)
  call init_coord_zlike(CS, 4, [10., 20., 30., 40.])
  call set_zlike_params(CS, min_thickness=0.5)
  ! The notional bottom of layer 4 is at -100 but the sea floor is at -50, so layer 4 is squeezed to
  ! 0.5 m, while the interfaces above it are undisturbed.
  call build_zstar_column(CS, 50., 50., zi)
  call check_real_array(error, zi, [0., -10., -30., -49.5, -50.], more="shallow column", thr=0.)
  call end_coord_zlike(CS)
end subroutine test_zstar_shallow

!> The minimum thickness is limited to the mean layer thickness, so that all layers can fit.
subroutine test_zstar_min_cap(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(zlike_CS), pointer :: CS ! The z-like coordinate control structure
  real :: zi(5) ! Interface positions [m]

  nullify(CS)
  call init_coord_zlike(CS, 4, [10., 20., 30., 40.])
  call set_zlike_params(CS, min_thickness=100.)
  ! With a 40 m column the effective minimum thickness is 40/4 = 10 m, giving uniform layers.
  call build_zstar_column(CS, 40., 40., zi)
  call check_real_array(error, zi, [0., -10., -20., -30., -40.], more="uniform layers", thr=0.)
  call end_coord_zlike(CS)
end subroutine test_zstar_min_cap

!> The zScale argument converts the resolution to the units of the interfaces, and eta_orig sets
!! the position of the top interface.
subroutine test_zstar_zscale_eta(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(zlike_CS), pointer :: CS ! The z-like coordinate control structure
  real :: zi(3) ! Interface positions [m]

  nullify(CS)
  call init_coord_zlike(CS, 2, [5., 5.])
  call set_zlike_params(CS, min_thickness=0.1)
  ! The resolution is scaled by 2, giving 10 m layers in a 20 m column.
  call build_zstar_column(CS, 20., 20., zi, zScale=2.)
  call check_real_array(error, zi, [0., -10., -20.], more="zScale=2", thr=0.)
  ! The stretching is still based on the total thickness, but the top is placed at eta_orig.
  call build_zstar_column(CS, 20., 20., zi, eta_orig=3.)
  call check_real_array(error, zi, [3., -2., -20.], more="eta_orig=3", thr=0.)
  call end_coord_zlike(CS)
end subroutine test_zstar_zscale_eta

!> With a rigid top at z=0 the new z* definition gives the same column as the default.
subroutine test_zstar_rigid_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(zlike_CS), pointer :: CS ! The z-like coordinate control structure
  real :: zi(5), zi_rigid(5) ! Interface positions [m]
  real :: eta(3) ! Free surface heights [m]
  integer :: n

  nullify(CS)
  call init_coord_zlike(CS, 4, [10., 20., 30., 40.])
  call set_zlike_params(CS, min_thickness=0.1)
  ! A positive eta would be clamped to the rigid top at z=0, so only non-positive values are used.
  eta = [0., -20., -5.]
  do n = 1, size(eta)
    call build_zstar_column(CS, 100., 100. + eta(n), zi)
    call build_zstar_column(CS, 100., 100. + eta(n), zi_rigid, z_rigid_top=0., eta_orig=eta(n))
    ! The expressions are algebraically identical, but the order of operations differs slightly.
    call check_real_array(error, zi_rigid(2:5), zi(2:5), more="rigid top at 0 matches default", thr=1.e-12)
  enddo
  call end_coord_zlike(CS)
end subroutine test_zstar_rigid_zero

!> With a rigid top below the surface the column starts at the rigid top, the first layer is squeezed to
!! the minimum thickness and the notional z* levels are measured from the rigid top.
subroutine test_zstar_rigid_below(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(zlike_CS), pointer :: CS ! The z-like coordinate control structure
  real :: zi(5) ! Interface positions [m]

  nullify(CS)
  call init_coord_zlike(CS, 4, [10., 10., 10., 10.])
  call set_zlike_params(CS, min_thickness=0.1)
  ! The rigid top is at -10 m and the total thickness is 90 m in 100 m of water, so eta=-10 and the
  ! stretching is 90/(100-10)=1.  The notional level z*=-10 is at the rigid top, so the first layer
  ! has only the minimum thickness, while the next levels at z*=-20 and -30 are at -20 and -30.
  call build_zstar_column(CS, 100., 90., zi, z_rigid_top=-10., eta_orig=-10.)
  call check_real_array(error, zi, [-10., -10.1, -20., -30., -100.], more="rigid top at -10", thr=1.e-12)
  call end_coord_zlike(CS)
end subroutine test_zstar_rigid_below

!> With a rigid top the interfaces below the top of the column are kept at or below the rigid top, and at or above
!! the sea floor plus the minimum thicknesses of the layers below them.
subroutine test_zstar_rigid_clamps(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(zlike_CS), pointer :: CS ! The z-like coordinate control structure
  real :: zi(5) ! Interface positions [m]

  nullify(CS)
  call init_coord_zlike(CS, 4, [10., 10., 10., 10.])
  call set_zlike_params(CS, min_thickness=0.1)
  ! The surface is at 20 m, above a rigid top at 0, and the stretching is 120/100 = 1.2.  The notional level
  ! z*=-10 would be at 20 - 1.2*10 = 8, above the rigid top, so it is clamped to the rigid top at 0, while the
  ! levels z*=-20 and -30 are at 20 - 24 = -4 and 20 - 36 = -16.
  call build_zstar_column(CS, 100., 120., zi, z_rigid_top=0., eta_orig=20.)
  call check_real_array(error, zi, [20., 0., -4., -16., -100.], more="interfaces clamped to the rigid top", &
                        thr=1.e-12)
  ! In a 10 m column the notional levels at -10, -20 and -30 are at or below the sea floor, so they are raised
  ! to leave the minimum thickness of 0.1 m for each layer below them.
  call build_zstar_column(CS, 10., 10., zi, z_rigid_top=0., eta_orig=0.)
  call check_real_array(error, zi, [0., -9.7, -9.8, -9.9, -10.], more="interfaces clamped above the sea floor", &
                        thr=1.e-12)
  call end_coord_zlike(CS)
end subroutine test_zstar_rigid_clamps

!> Check that the sigma control structure can be initialized and deallocated.
subroutine test_sigma_lifecycle(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(sigma_CS), pointer :: CS => null() ! The sigma coordinate control structure
  real :: zi(3) ! Interface positions [m]

  call init_coord_sigma(CS, 2, [0.25, 0.75])
  call check(error, associated(CS), .true., more="associated after init")
  call set_sigma_params(CS, min_thickness=0.)
  call build_sigma_column(CS, 8., 8., zi)
  call check_real_array(error, zi, [0., -2., -8.], more="column built from initialized CS", thr=0.)
  call end_coord_sigma(CS)
  call check(error, associated(CS), .false., more="associated after end")
end subroutine test_sigma_lifecycle

!> Sigma layers are the given fractions of the total thickness, with the bottom at -depth.
subroutine test_sigma_fractions(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(sigma_CS), pointer :: CS => null() ! The sigma coordinate control structure
  real :: zi(5) ! Interface positions [m]

  call init_coord_sigma(CS, 4, [0.1, 0.2, 0.3, 0.4])
  call set_sigma_params(CS, min_thickness=0.)
  ! The surface is 20 m above the flat-surface level, so the layers are 12, 24, 36 and 48 m thick.
  ! The expected values are exact apart from the rounding of the fractions, e.g. 0.1*120.
  call build_sigma_column(CS, 100., 120., zi)
  call check_real_array(error, zi, [20., 8., -16., -52., -100.], more="eta=20", thr=1.e-12)
  call check_real(error, zi(1), 20., more="top is at eta", thr=1.e-12)
  call end_coord_sigma(CS)
end subroutine test_sigma_fractions

!> With equal fractions the sigma layers are uniform and the top is at the surface.
subroutine test_sigma_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(sigma_CS), pointer :: CS => null() ! The sigma coordinate control structure
  real :: zi(6) ! Interface positions [m]

  call init_coord_sigma(CS, 5, [0.2, 0.2, 0.2, 0.2, 0.2])
  call set_sigma_params(CS, min_thickness=1.e-3)
  ! Fractions of 0.2 of 100 m give 20 m layers.
  call build_sigma_column(CS, 100., 100., zi)
  call check_real_array(error, zi, [0., -20., -40., -60., -80., -100.], more="flat surface", thr=1.e-12)
  call end_coord_sigma(CS)
end subroutine test_sigma_uniform

!> Thin layers are inflated to the minimum thickness, working up from the bottom so that the
!! interface above each inflated layer moves and the layers below it are unchanged.
subroutine test_sigma_inflate(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(sigma_CS), pointer :: CS => null() ! The sigma coordinate control structure
  real :: zi(5) ! Interface positions [m]
  integer :: k

  call init_coord_sigma(CS, 4, [0.4, 0.4, 0.1, 0.1])
  call set_sigma_params(CS, min_thickness=15.)
  ! The two 10 m bottom layers are inflated to 15 m, so the 40 m layers above them are not
  ! affected but sit 10 m higher than for a column that conserves the total thickness.
  call build_sigma_column(CS, 100., 100., zi)
  call check_real_array(error, zi, [10., -30., -70., -85., -100.], more="inflated bottom layers", thr=1.e-12)
  do k = 1, 4
    call check(error, (zi(k) - zi(k+1)) >= 15. - 1.e-12, .true., more="layer at least min_thickness")
  enddo
  call end_coord_sigma(CS)
end subroutine test_sigma_inflate

!> Check that the rho control structure can be initialized and deallocated.
subroutine test_rho_lifecycle(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(rho_CS), pointer :: CS => null() ! The rho coordinate control structure
  type(interp_CS_type) :: interp_CS ! Interpolation controls

  call set_interp_scheme(interp_CS, "PLM")
  call init_coord_rho(CS, 3, 0., [1020., 1025., 1030., 1035.], interp_CS)
  call check(error, associated(CS), .true., more="associated after init")
  call set_rho_params(CS, min_thickness=0.1, integrate_downward_for_e=.true., ref_pressure=0.)
  call end_coord_rho(CS)
  call check(error, associated(CS), .false., more="associated after end")
end subroutine test_rho_lifecycle

!> Set up a linear equation of state and a source column of four 10 m layers whose density increases
!! linearly with depth.
!!
!! The equation of state is rho = 1000 - 0.2*T, with T = 20 - 0.1*z' where z' is the depth below the
!! surface, so the density is 996 + 0.02*z' at layer centers.  The top of the column has density 996.0
!! and the bottom 996.8.  If dRho_dp is present, dRho_dp times the pressure is added to the density.
subroutine linear_column(EOS, interp_CS, T, S, dRho_dp)
  type(EOS_type),       intent(out) :: EOS       !< Linear equation of state
  type(interp_CS_type), intent(out) :: interp_CS !< Interpolation controls
  real,                 intent(out) :: T(4)      !< Temperature [degC]
  real,                 intent(out) :: S(4)      !< Salinity [ppt]
  real,       optional, intent(in)  :: dRho_dp   !< The partial derivative of density with pressure [s2 m-2]
  integer :: k

  call EOS_manual_init(EOS, form_of_EOS=EOS_LINEAR, Rho_T0_S0=1000., dRho_dT=-0.2, dRho_dS=0.8, dRho_dp=dRho_dp)
  ! PLM with boundary extrapolation reproduces a linear profile exactly.
  call set_interp_scheme(interp_CS, "PLM")
  call set_interp_extrap(interp_CS, .true.)
  call set_interp_answer_date(interp_CS, 99991231)
  do k = 1, 4 ; T(k) = 20. - 0.1*(10.*(real(k) - 0.5)) ; enddo
  S(:) = 0.
end subroutine linear_column

!> In a linearly stratified column the interfaces are found at the heights of the target densities.
subroutine test_rho_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(rho_CS), pointer :: CS => null() ! The rho coordinate control structure
  type(EOS_type) :: EOS ! Linear equation of state
  type(interp_CS_type) :: interp_CS ! Interpolation controls
  real :: T(4), S(4) ! The source column properties [degC], [ppt]
  real :: h(4) ! Source layer thicknesses [m]
  real :: zi(5) ! Interface positions [m]
  real :: tol   ! The tolerance for interface positions [m]

  call linear_column(EOS, interp_CS, T, S)
  h(:) = 10.
  ! The first and last targets are not used.  The others are the densities at depths of 5, 20 and 35 m,
  ! so the new layers are 5, 15, 15 and 5 m thick.
  call init_coord_rho(CS, 4, 0., [995., 996.1, 996.4, 996.7, 997.], interp_CS)
  call set_rho_params(CS, min_thickness=1.e-3)
  call build_rho_column(CS, 4, 40., h, T, S, EOS, zi, h_neglect=1.e-30)
  ! The interface heights are linear in density, so they are found to roughly the Newton-Raphson
  ! tolerance of 1e-12 of a layer thickness, with some roundoff on the densities near 1000.
  tol = 1.e-8
  call check_real_array(error, zi, [0., -5., -20., -35., -40.], more="interfaces at target densities", thr=tol)
  call check_real(error, zi(5), -40., more="bottom is at -depth", thr=0.)
  call end_coord_rho(CS)

  ! Targets that reproduce the source layers give back the source grid.
  call init_coord_rho(CS, 4, 0., [995., 996.2, 996.4, 996.6, 997.], interp_CS)
  call set_rho_params(CS, min_thickness=1.e-3)
  call build_rho_column(CS, 4, 40., h, T, S, EOS, zi, h_neglect=1.e-30)
  call check_real_array(error, zi, [0., -10., -20., -30., -40.], more="targets at source interfaces", thr=tol)
  call end_coord_rho(CS)
end subroutine test_rho_linear

!> The densities of the source column are found at the reference pressure.  With a linear equation of state whose
!! density increases with pressure, targets that are raised by dRho_dp times the reference pressure give the
!! interfaces of the incompressible column in test_rho_linear, while without the reference pressure they do not.
subroutine test_rho_ref_pressure(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(rho_CS), pointer :: CS => null() ! The rho coordinate control structure
  type(EOS_type) :: EOS ! Linear equation of state
  type(interp_CS_type) :: interp_CS ! Interpolation controls
  real :: T(4), S(4) ! The source column properties [degC], [ppt]
  real :: h(4)       ! Source layer thicknesses [m]
  real :: zi(5)      ! Interface positions [m]
  real :: dRho_dp    ! The partial derivative of density with pressure [s2 m-2]
  real :: p_ref      ! The reference pressure [Pa]
  real :: rho_shift  ! The increase in density at the reference pressure [kg m-3]

  dRho_dp = 4.e-7 ; p_ref = 2.e7
  rho_shift = dRho_dp * p_ref  ! This is 8 kg m-3.
  call linear_column(EOS, interp_CS, T, S, dRho_dp=dRho_dp)
  h(:) = 10.
  call init_coord_rho(CS, 4, p_ref, [995. + rho_shift, 996.1 + rho_shift, 996.4 + rho_shift, &
                                     996.7 + rho_shift, 997. + rho_shift], interp_CS)
  call set_rho_params(CS, min_thickness=1.e-3)
  call build_rho_column(CS, 4, 40., h, T, S, EOS, zi, h_neglect=1.e-30)
  ! With gfortran the interfaces are found exactly (the measured error is 0), as for test_rho_linear.  The tolerance
  ! allows for a few hundred roundoff errors on values of order 40 m with other compilers.
  call check_real_array(error, zi, [0., -5., -20., -35., -40.], more="interfaces at the shifted target densities", &
                        thr=1.e-12)
  ! At zero pressure every density in the column is about 8 kg m-3 lighter than the targets, so the layers above
  ! the deepest target collapse at the bottom (the second interface is measured at -39.997 m, 35 m below -5 m).
  call set_rho_params(CS, ref_pressure=0.)
  call build_rho_column(CS, 4, 40., h, T, S, EOS, zi, h_neglect=1.e-30)
  call check(error, abs(zi(2) + 5.) > 1., .true., more="the interfaces depend on the reference pressure")
  call end_coord_rho(CS)
end subroutine test_rho_ref_pressure

!> build_rho_column accepts the height of a rigid top and the original height of the top of the column, which
!! build_rho_grid passes under an ice shelf, but does not use them, so the interfaces are the same as without
!! them.  This test documents that behavior; it is not a statement that a rigid top should be ignored.
subroutine test_rho_rigid_top(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(rho_CS), pointer :: CS => null() ! The rho coordinate control structure
  type(EOS_type) :: EOS ! Linear equation of state
  type(interp_CS_type) :: interp_CS ! Interpolation controls
  real :: T(4), S(4) ! The source column properties [degC], [ppt]
  real :: h(4)       ! Source layer thicknesses [m]
  real :: zi(5)      ! Interface positions with a rigid top [m]
  real :: zd(5)      ! Interface positions without a rigid top [m]

  call linear_column(EOS, interp_CS, T, S)
  h(:) = 10.
  call init_coord_rho(CS, 4, 0., [995., 996.1, 996.4, 996.7, 997.], interp_CS)
  call set_rho_params(CS, min_thickness=1.e-3)
  ! The 40 m column sits on a sea floor at -50 m, so its top is at -10 m, under a rigid top at -10 m.
  call build_rho_column(CS, 4, 50., h, T, S, EOS, zd, h_neglect=1.e-30)
  call build_rho_column(CS, 4, 50., h, T, S, EOS, zi, z_rigid_top=-10., eta_orig=-10., h_neglect=1.e-30)
  call check_real_array(error, zi, zd, more="a rigid top at the top of the column is ignored", thr=0.)
  ! A rigid top at -20 m, below the top of the column, is also ignored.
  call build_rho_column(CS, 4, 50., h, T, S, EOS, zi, z_rigid_top=-20., eta_orig=-10., h_neglect=1.e-30)
  call check_real_array(error, zi, zd, more="a rigid top below the top of the column is ignored", thr=0.)
  call check_real_array(error, zd, [-10., -15., -30., -45., -50.], more="column without a rigid top", thr=1.e-8)
  call end_coord_rho(CS)
end subroutine test_rho_rigid_top

!> The iterative builder of the rho grid, which production code does not call, finds the same grid as the
!! direct builder for a linear stratification (the interfaces at the target densities), measures the heights
!! upward from the bottom or downward from the surface, copies a column with one massive layer, and accepts the
!! optional tolerance on the deviation of the grid.
subroutine test_rho_iterative(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(rho_CS), pointer :: CS => null() ! The rho coordinate control structure
  type(EOS_type) :: EOS ! Linear equation of state
  type(interp_CS_type) :: interp_CS ! Interpolation controls
  type(remapping_CS) :: remapCS ! The remapping control structure
  real :: T(4), S(4) ! The source column properties [degC], [ppt]
  real :: h(4) ! Source layer thicknesses [m]
  real :: zi(5), zd(5) ! Interface positions of the iterative and direct builders [m]
  integer :: icase

  call linear_column(EOS, interp_CS, T, S)
  call initialize_remapping(remapCS, "PLM", answer_date=99991231)
  h(:) = 10.
  do icase = 1, 2
    call init_coord_rho(CS, 4, 0., [995., 996.1, 996.4, 996.7, 997.], interp_CS)
    call set_rho_params(CS, min_thickness=1.e-3, integrate_downward_for_e=(icase == 2))
    zi(:) = 0.0
    call build_rho_column_iteratively(CS, remapCS, 4, 40., h, T, S, EOS, zi, h_neglect=1.e-30)
    call build_rho_column(CS, 4, 40., h, T, S, EOS, zd, h_neglect=1.e-30)
    call check_real_array(error, zi, [0., -5., -20., -35., -40.], more="iterative interfaces at target densities", &
                          thr=1.e-8)
    call check_real_array(error, zi, zd, more="iterative and direct builders agree", thr=1.e-8)
    call end_coord_rho(CS)
  enddo

  ! A column with one massive layer is copied.
  h(:) = [40., 0., 0., 0.]
  call init_coord_rho(CS, 4, 0., [995., 996.1, 996.4, 996.7, 997.], interp_CS)
  call set_rho_params(CS, min_thickness=1.e-3)
  call build_rho_column_iteratively(CS, remapCS, 4, 40., h, T, S, EOS, zi, h_neglect=1.e-30)
  call check_real_array(error, zi, [0., -40., -40., -40., -40.], more="iterative builder, one massive layer", thr=0.)
  call end_coord_rho(CS)

  ! This case only checks that the optional tolerance on the deviation is accepted.  The number of iterations is
  ! fixed at 1 in build_rho_column_iteratively, and leaving the loop early after the only pass gives the same
  ! grid as finishing it, so the result cannot depend on the tolerance.  The grid is also already at the target.
  h(:) = 10.
  call init_coord_rho(CS, 4, 0., [995., 996.2, 996.4, 996.6, 997.], interp_CS)
  call set_rho_params(CS, min_thickness=1.e-3)
  call build_rho_column_iteratively(CS, remapCS, 4, 40., h, T, S, EOS, zi, h_neglect=1.e-30, dev_tol=1.0)
  call check_real_array(error, zi, [0., -10., -20., -30., -40.], more="iterative builder, targets at the source", &
                        thr=1.e-8)
  call end_coord_rho(CS)
  call end_remapping(remapCS)
end subroutine test_rho_iterative

!> When integrating downward the interface positions start from zero at the top.
subroutine test_rho_downward(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(rho_CS), pointer :: CS => null() ! The rho coordinate control structure
  type(EOS_type) :: EOS ! Linear equation of state
  type(interp_CS_type) :: interp_CS ! Interpolation controls
  real :: T(4), S(4) ! The source column properties [degC], [ppt]
  real :: h(4) ! Source layer thicknesses [m]
  real :: zi(5) ! Interface positions [m]

  call linear_column(EOS, interp_CS, T, S)
  h(:) = 10.
  call init_coord_rho(CS, 4, 0., [995., 996.1, 996.4, 996.7, 997.], interp_CS)
  call set_rho_params(CS, min_thickness=1.e-3, integrate_downward_for_e=.true.)
  ! The depth is not used in this case, so the bottom is at -(sum of the layer thicknesses), not at -depth.
  call build_rho_column(CS, 4, 1000., h, T, S, EOS, zi, h_neglect=1.e-30)
  call check_real_array(error, zi, [0., -5., -20., -35., -40.], more="downward integration", thr=1.e-8)
  call end_coord_rho(CS)
end subroutine test_rho_downward

!> If targets are lighter than anything in the column, the top layers vanish and are then inflated to
!! the minimum thickness, taking the volume from the thickest layer.
subroutine test_rho_out_of_range(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(rho_CS), pointer :: CS => null() ! The rho coordinate control structure
  type(EOS_type) :: EOS ! Linear equation of state
  type(interp_CS_type) :: interp_CS ! Interpolation controls
  real :: T(4), S(4) ! The source column properties [degC], [ppt]
  real :: h(4) ! Source layer thicknesses [m]
  real :: zi(5) ! Interface positions [m]

  call linear_column(EOS, interp_CS, T, S)
  h(:) = 10.
  call init_coord_rho(CS, 4, 0., [990., 990., 990., 996.4, 997.], interp_CS)
  call set_rho_params(CS, min_thickness=1.)
  call build_rho_column(CS, 4, 40., h, T, S, EOS, zi, h_neglect=1.e-30)
  ! The interfaces for the two lightest targets are at the top, giving layers of 0, 0, 20 and 20 m.
  ! Inflating the two empty layers to 1 m takes 2 m from layer 3, the first of the thickest layers.
  call check_real_array(error, zi, [0., -1., -2., -20., -40.], more="inflated layers", thr=1.e-8)
  call end_coord_rho(CS)
end subroutine test_rho_out_of_range

!> If only one layer of the source column is massive, the layer thicknesses are copied.  If the source column
!! has fewer layers than the target grid and its first layer is the only massive one, that layer is copied and
!! the other layers are empty.
subroutine test_rho_single_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(rho_CS), pointer :: CS => null() ! The rho coordinate control structure
  type(EOS_type) :: EOS ! Linear equation of state
  type(interp_CS_type) :: interp_CS ! Interpolation controls
  real :: T(4), S(4) ! The source column properties [degC], [ppt]
  real :: h(4) ! Source layer thicknesses [m]
  real :: zi(5) ! Interface positions [m]

  call linear_column(EOS, interp_CS, T, S)
  h(:) = [40., 0., 0., 0.]
  call init_coord_rho(CS, 4, 0., [995., 996.1, 996.4, 996.7, 997.], interp_CS)
  call set_rho_params(CS, min_thickness=1.e-3)
  call build_rho_column(CS, 4, 40., h, T, S, EOS, zi, h_neglect=1.e-30)
  call check_real_array(error, zi, [0., -40., -40., -40., -40.], more="one massive layer", thr=0.)
  ! The interfaces of all 4 target layers are returned for a source column of 3 layers.
  call build_rho_column(CS, 3, 30., [30., 0., 0.], T(1:3), S(1:3), EOS, zi, h_neglect=1.e-30)
  call check_real_array(error, zi, [0., -30., -30., -30., -30.], more="one massive layer of a shorter column", thr=0.)
  call end_coord_rho(CS)
end subroutine test_rho_single_layer

!> A source column with fewer layers than the target grid and at most one layer thicker than the minimum
!! thickness should keep its total thickness, so that the top interface stays at the top of the column.
!!
!! Known bug #165: in this case build_rho_column copies only the first source layer into the first new layer
!! and drops the thicknesses of the others, so the checks below fail until the bug is fixed.  This path can be
!! reached from diag_remap_update, where the source column has GV%ke layers and the diagnostic grid has its own
!! number of layers, although there the minimum thickness is 0, so only if no more than one layer has a nonzero
!! thickness.  The checks are on the total thickness only, so they do not depend on how a fix distributes it.
subroutine test_rho_short_column(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(rho_CS), pointer :: CS => null() ! The rho coordinate control structure
  type(EOS_type) :: EOS ! Linear equation of state
  type(interp_CS_type) :: interp_CS ! Interpolation controls
  real :: T(4), S(4) ! The source column properties [degC], [ppt]
  real :: h(3)       ! Source layer thicknesses [m]
  real :: h_tot      ! The total thickness of the source column [m]
  real :: zi(5)      ! Interface positions [m]

  call linear_column(EOS, interp_CS, T, S)
  call init_coord_rho(CS, 4, 0., [995., 996.1, 996.4, 996.7, 997.], interp_CS)
  call set_rho_params(CS, min_thickness=1.e-3)
  ! The only massive layer is the second, so the new layers should add up to 30 m, with the bottom at -30 m and
  ! the top at 0.  Without the fix all interfaces are at -30 m.
  call build_rho_column(CS, 3, 30., [0., 30., 0.], T(1:3), S(1:3), EOS, zi, h_neglect=1.e-30)
  call check_real(error, zi(5), -30., more="the bottom of a shorter column is at -depth", thr=0.)
  call check_real(error, zi(1) - zi(5), 30., thr=0., &
                  more="a shorter column whose second layer is massive keeps its thickness (bug #165)")
  ! All three 0.5 mm layers are thinner than the minimum thickness of 1 mm, so this 1.5 mm column is also copied,
  ! and its new layers should add up to 1.5 mm.  Without the fix only the first 0.5 mm layer is kept.  The tolerance
  ! allows for the roundoff in the sum of the thicknesses.
  h(:) = 0.5e-3
  h_tot = (h(1) + h(2)) + h(3)
  call build_rho_column(CS, 3, h_tot, h, T(1:3), S(1:3), EOS, zi, h_neglect=1.e-30)
  call check_real(error, zi(1) - zi(5), h_tot, thr=1.e-15, &
                  more="a shorter column of vanished layers keeps its thickness (bug #165)")
  call end_coord_rho(CS)
end subroutine test_rho_short_column

!> Vanished layers are removed from a column and their thickness is added to the thickest layer.
subroutine test_copy_finite_thicknesses(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: h_out(6)  ! The thicknesses of the non-vanished layers [m]
  integer :: mapping(6) ! The source index of each output layer
  integer :: nout   ! The number of non-vanished layers

  ! Layers 2, 4 and 5 are at or below the threshold of 1 m.  Their 0.5+1.0+0.25 m are added to layer 3.
  call copy_finite_thicknesses(6, [5., 0.5, 8., 1., 0.25, 2.], 1., nout, h_out, mapping)
  call check(error, nout, 3, more="number of massive layers")
  call check_real_array(error, h_out, [5., 8. + 1.75, 2., 0., 0., 0.], more="output thicknesses", thr=0.)
  call check(error, mapping(1), 1, more="mapping of output layer 1")
  call check(error, mapping(2), 3, more="mapping of output layer 2")
  call check(error, mapping(3), 6, more="mapping of output layer 3")

  ! With no vanished layers the column is returned unchanged.
  call copy_finite_thicknesses(3, [2., 3., 4.], 1., nout, h_out(1:3), mapping(1:3))
  call check(error, nout, 3, more="no vanished layers")
  call check_real_array(error, h_out(1:3), [2., 3., 4.], more="unchanged thicknesses", thr=0.)
end subroutine test_copy_finite_thicknesses

!> Vanished layers are inflated to the minimum thickness, with the volume taken from the thickest layer.
subroutine test_old_inflate_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: h(4) ! Layer thicknesses [m]

  ! All layers are thicker than the minimum, so nothing changes.
  h = [2., 3., 4., 5.]
  call old_inflate_layers_1d(1., 4, h)
  call check_real_array(error, h, [2., 3., 4., 5.], more="no thin layers", thr=0.)

  ! All layers are empty, so they all become the minimum thickness.
  h = 0.
  call old_inflate_layers_1d(0.5, 4, h)
  call check_real_array(error, h, [0.5, 0.5, 0.5, 0.5], more="all empty", thr=0.)

  ! Layers 1 and 3 are inflated by 1 and 0.5 m, which are removed from layer 4, the thickest.
  h = [0., 3., 0.5, 5.]
  call old_inflate_layers_1d(1., 4, h)
  call check_real_array(error, h, [1., 3., 1., 5. - 1.5], more="thin layers inflated", thr=0.)
  call check_real(error, sum(h), 8.5, more="total thickness conserved", thr=0.)
end subroutine test_old_inflate_layers

!> Check the names, units and state dependence of the coordinate modes: each mode name (in upper or lower case, and
!! with the legacy name of z*) gives its enumerated value, the units are those of a density for the density
!! coordinates, meters for the height-like coordinates and nondimensional for sigma, and only the z* and sigma
!! coordinates are independent of the state.
subroutine test_regrid_consts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: modes(9) = [ REGRIDDING_LAYER, REGRIDDING_ZSTAR, REGRIDDING_RHO, REGRIDDING_SIGMA, &
      REGRIDDING_HYCOM1, REGRIDDING_SIGMA_SHELF_ZSTAR, REGRIDDING_ADAPTIVE, REGRIDDING_HYBGEN, &
      REGRIDDING_ARBITRARY ] ! The modes that are checked [nondim]
  character(len=18), parameter :: names(9) = [ character(len=18) :: "LAYER", "ZSTAR", "RHO", "SIGMA", "HYCOM1", &
      "SIGMA_SHELF_ZSTAR", "ADAPTIVE", "HYBGEN", "ARB" ] ! The names of the modes
  character(len=16), parameter :: units(8) = [ character(len=16) :: "kg m^-3", "m", "kg m^-3", "Non-dimensional", &
      "m", "m", "m", "m" ] ! The units of the modes other than the arbitrary one
  logical, parameter :: dep(8) = [ .true., .false., .true., .false., .true., .false., .true., .true. ]
                                      ! True for modes that depend on the state
  integer :: n

  call check(error, coordinateMode("z*") == REGRIDDING_ZSTAR, .true., more="legacy name of z*")
  do n=1,9
    call check(error, coordinateMode(trim(names(n))) == modes(n), .true., more="mode of "//trim(names(n)))
    call check(error, coordinateMode(lowercase_name(names(n))) == modes(n), .true., &
               more="mode of the lower case "//trim(names(n)))
  enddo
  do n=1,8
    call check(error, trim(coordinateUnits(modes(n))) == trim(units(n)), .true., &
               more="units of "//trim(names(n))//" by number")
    call check(error, trim(coordinateUnits(trim(names(n)))) == trim(units(n)), .true., &
               more="units of "//trim(names(n))//" by name")
    call check(error, state_dependent(modes(n)), dep(n), more="state dependence of "//trim(names(n))//" by number")
    call check(error, state_dependent(trim(names(n))), dep(n), more="state dependence of "//trim(names(n))//" by name")
  enddo

contains

  !> Return a copy of a name in lower case
  function lowercase_name(str) result(low)
    character(len=*), intent(in) :: str !< The name
    character(len=len(str)) :: low !< The name in lower case
    integer :: i

    low = str
    do i=1,len(str)
      if ((str(i:i) >= "A") .and. (str(i:i) <= "Z")) low(i:i) = achar(iachar(str(i:i)) + 32)
    enddo
  end function lowercase_name
end subroutine test_regrid_consts

end module MOM_ALE_coord_tests
