! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the global means and integrals of fields, in arbitrary and rescaled units.
!!
!! Fields are defined in MKS units (degC, m, kg) at each point of the computational domain by simple formulas, then
!! converted to the internal units of the model.  Expected values are sums over the computational domain done here
!! with the grid cell areas and masks read from the grid, so that they are in MKS units, and every function is
!! called with the rescaling factors that convert its output to MKS units.  The test is run with and without
!! dimensional rescaling, which tests that the factors are used correctly.  Most tests make the cell areas unequal,
!! so that an area-weighted mean differs from a plain mean, and mask one cell out of the tracer-point mask to check
!! the use of the mask.  A field with 2**60, 1 and -2**60 in three cells checks that the sums are reproducing sums.
!!
!! collect_known_bug_tests has a test that checks the correct behavior where global_j_mean has the known bug #68,
!! and so fails on purpose until it is fixed.
module MOM_spatial_means_tests

use MOM_coms, only : EFP_type, EFP_to_real
use MOM_grid, only : ocean_grid_type
use MOM_spatial_means, only : global_area_mean, global_area_mean_u, global_area_mean_v, global_layer_mean
use MOM_spatial_means, only : global_area_integral, global_volume_mean, global_mass_integral, global_mass_int_EFP
use MOM_spatial_means, only : global_i_mean, global_j_mean, adjust_area_mean_to_zero, array_global_min_max
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_known_bug_tests

real, parameter :: rel = 1.0e-12 !< The relative tolerance for sums that differ only in the order of the terms [nondim]

!> The cell areas and global ocean area of the shared grid, which a test that makes the areas unequal saves here and
!! gives back, as restore_shared_grid in MOM_test_fixture does not restore them.
type :: area_copy
  real, allocatable :: areaT(:,:)   !< The saved cell areas [L2 ~> m2]
  real :: areaT_global = 0.0        !< The saved global ocean area [L2 ~> m2]
  real :: IareaT_global = 0.0       !< The saved inverse of the global ocean area [L-2 ~> m-2]
end type area_copy

contains

!> Collect the tests of the spatial means
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
      new_unittest("area mean and integral", test_area_mean), &
      new_unittest("area means on faces", test_area_mean_faces), &
      new_unittest("layer and volume means", test_layer_volume_means), &
      new_unittest("mass integrals", test_mass_integral), &
      new_unittest("reproducing sums", test_reproducing_sums), &
      new_unittest("i- and j-means", test_ij_means), &
      new_unittest("adjust area mean to zero", test_adjust_to_zero), &
      new_unittest("global minima and maxima", test_min_max), &
      new_unittest("ties of the global extrema for rotated grids", test_min_max_turns) ]
end subroutine collect_tests

!> Collect the tests that check the correct behavior where the code has a known bug, and so fail on purpose until it
!! is fixed: #68, global_j_mean without a mask returns twice the mean.
subroutine collect_known_bug_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("unmasked j-mean is the column average (#68)", test_j_mean_unmasked_bug68) ]
end subroutine collect_known_bug_tests

!> Make the cell areas of the shared grid unequal, by multiplying them by 1 + 0.2 i + 0.3 j**2 with i and j counted
!! from 1 at the start of the computational domain, and set the global ocean area and its inverse to match, as the
!! model does, from the areas of the cells that mask2dT has as ocean.  G%IareaT is left alone, as the routines tested
!! here do not use it.  restore_areas gives back the saved values.
subroutine set_unequal_areas(G, saved)
  type(ocean_grid_type), intent(inout) :: G     !< The shared grid, whose areas are changed
  type(area_copy),       intent(inout) :: saved !< The saved areas
  ! Local variables
  real :: area_sum ! The sum of the areas of the ocean cells [L2 ~> m2]
  integer :: i, j

  saved%areaT = G%areaT ; saved%areaT_global = G%areaT_global ; saved%IareaT_global = G%IareaT_global
  do j=G%jsd,G%jed ; do i=G%isd,G%ied
    G%areaT(i,j) = saved%areaT(i,j) * (1.0 + 0.2*real(i-G%isc+1) + 0.3*real(j-G%jsc+1)**2)
  enddo ; enddo
  area_sum = 0.0
  do j=G%jsc,G%jec ; do i=G%isc,G%iec
    area_sum = area_sum + G%areaT(i,j) * G%mask2dT(i,j)
  enddo ; enddo
  G%areaT_global = area_sum ; G%IareaT_global = 1.0 / area_sum
end subroutine set_unequal_areas

!> Give the shared grid back the areas that set_unequal_areas saved.
subroutine restore_areas(G, saved)
  type(ocean_grid_type), intent(inout) :: G     !< The shared grid, whose areas are restored
  type(area_copy),       intent(inout) :: saved !< The saved areas, released on return

  G%areaT(:,:) = saved%areaT(:,:)
  G%areaT_global = saved%areaT_global ; G%IareaT_global = saved%IareaT_global
  deallocate(saved%areaT)
end subroutine restore_areas

!> Area means and integrals of a temperature field agree with sums computed here, for each of the rescaling arguments,
!! with unequal cell areas and a cell masked out.
subroutine test_area_mean(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(area_copy) :: saved ! The areas of the shared grid
  real, allocatable :: T(:,:), alt_area(:,:) ! Temperature [C ~> degC] and an alternate area [L2 ~> m2]
  real :: s1 ! The sum of T*area*mask over the computational domain [degC m2]
  real :: sa ! The sum of T*alt_area [degC m2]
  real :: A_m2 ! The area of a cell [m2]
  real :: area_glob ! The global ocean area that the means are divided by [m2]
  real :: mean_ref ! The expected mean [degC]
  real :: mask_save ! The saved value of the mask at the changed point [nondim]
  integer :: i, j, isd, ied, jsd, jed

  call test_fixture_init(fx, "spatial_area_mean")
  call check_real(error, 1.0 / (fx%G%IareaT_global * fx%US%L_to_m**(-2)), 12.0 * (1.0e5)**2, rel=.true., thr=rel, &
                  more="the global area of the shared grid is 12 cells of 100 km by 100 km [m2]")
  call set_unequal_areas(fx%G, saved)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  allocate(T(isd:ied,jsd:jed), alt_area(isd:ied,jsd:jed))
  mask_save = fx%G%mask2dT(fx%G%isc+1,fx%G%jsc)
  fx%G%mask2dT(fx%G%isc+1,fx%G%jsc) = 0.0
  s1 = 0.0 ; sa = 0.0
  do j=jsd,jed ; do i=isd,ied
    T(i,j) = (5.0 + 0.3*real(i) + 0.7*real(j)**2) * fx%US%degC_to_C
    alt_area(i,j) = fx%G%areaT(i,j) * (1.0 + 0.1*real(i))
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    A_m2 = fx%G%areaT(i,j) * fx%US%L_to_m**2
    s1 = s1 + (T(i,j)*fx%US%C_to_degC) * A_m2 * fx%G%mask2dT(i,j)
    sa = sa + (T(i,j)*fx%US%C_to_degC) * (alt_area(i,j) * fx%US%L_to_m**2)
  enddo ; enddo
  ! The mean is divided by the global ocean area that was found when the grid was set up.  In the model
  ! IareaT_global is the inverse of the area of the cells that mask2dT has as ocean.  set_unequal_areas set it in the
  ! same way for the unequal areas, before one cell was masked out here, so the mean is divided by the area of all 12
  ! cells, although only 11 of them are in the sum.
  area_glob = 1.0 / (fx%G%IareaT_global * fx%US%L_to_m**(-2))
  mean_ref = s1 / area_glob

  call check_real(error, global_area_mean(T, fx%G, scale=fx%US%C_to_degC), mean_ref, rel=.true., thr=rel, &
                  more="area mean with scale, in degC")
  call check_real(error, global_area_mean(T, fx%G, unscale=fx%US%C_to_degC), mean_ref, rel=.true., thr=rel, &
                  more="area mean with unscale, in degC")
  call check_real(error, global_area_mean(T, fx%G, scale=1.0e3, unscale=fx%US%C_to_degC), mean_ref, rel=.true., &
                  thr=rel, more="unscale takes precedence over scale")
  call check_real(error, global_area_mean(T, fx%G, tmp_scale=fx%US%C_to_degC) * fx%US%C_to_degC, mean_ref, &
                  rel=.true., thr=rel, more="area mean with tmp_scale stays in the units of the field")
  call check_real(error, global_area_mean(T, fx%G, unscale=2.0*fx%US%C_to_degC, tmp_scale=3.0), 2.0 * mean_ref, &
                  rel=.true., thr=rel, more="tmp_scale does not change the value, whatever its size")
  call check_real(error, global_area_mean(T, fx%G) * fx%US%C_to_degC, mean_ref, rel=.true., thr=rel, &
                  more="area mean without rescaling arguments")

  call check_real(error, global_area_integral(T, fx%G, scale=fx%US%C_to_degC), s1, rel=.true., thr=rel, &
                  more="area integral with scale, in degC m2")
  call check_real(error, global_area_integral(T, fx%G, unscale=fx%US%C_to_degC), s1, rel=.true., thr=rel, &
                  more="area integral with unscale, in degC m2")
  call check_real(error, global_area_integral(T, fx%G, scale=1.0e3, unscale=fx%US%C_to_degC), s1, rel=.true., &
                  thr=rel, more="area integral: unscale takes precedence over scale")
  call check_real(error, global_area_integral(T, fx%G, tmp_scale=fx%US%C_to_degC) * fx%US%C_to_degC * &
                  fx%US%L_to_m**2, s1, rel=.true., thr=rel, more="area integral with tmp_scale, in C L2")
  call check_real(error, global_area_integral(T, fx%G, unscale=fx%US%C_to_degC, tmp_scale=2.0) * fx%US%L_to_m**2, &
                  s1, rel=.true., thr=rel, more="area integral with unscale and tmp_scale, in degC L2")
  call check_real(error, global_area_integral(T, fx%G, scale=fx%US%C_to_degC, area=alt_area), sa, rel=.true., &
                  thr=rel, more="area integral with an alternate area, with no mask")
  fx%G%mask2dT(fx%G%isc+1,fx%G%jsc) = mask_save
  call restore_areas(fx%G, saved)
  deallocate(T, alt_area)
  call test_fixture_end(fx)
end subroutine test_area_mean

!> Area means on u and v faces average the open faces on either side of each cell, ignoring those masked as land, with
!! unequal cell areas.  A cell with both faces closed contributes zero to the mean, but its area is still part of the
!! global area that the mean is divided by.
subroutine test_area_mean_faces(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(area_copy) :: saved ! The areas of the shared grid
  real, allocatable :: u(:,:), v(:,:) ! Test velocities [L T-1 ~> m s-1]
  real, allocatable :: mask_u_save(:,:), mask_v_save(:,:) ! The saved face masks [nondim]
  real :: p(0:4) ! The values of u on the five faces in a row [m s-1]
  real :: q0, q1 ! The values of v on the two faces in a column that are open in most columns [m s-1]
  real :: closed_val ! The value of the velocity on the faces that are closed in the test [m s-1]
  real :: cell_val ! The expected mean over the open faces of a cell [m s-1]
  real :: n_open ! The number of open faces of a cell [nondim]
  real :: s_vel ! The area integral of the cell values [m3 s-1]
  real :: area_glob ! The global ocean area [m2]
  integer :: i, j, isc, iec, jsc, jec

  call test_fixture_init(fx, "spatial_area_mean_faces")
  isc = fx%G%isc ; iec = fx%G%iec ; jsc = fx%G%jsc ; jec = fx%G%jec
  allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB))
  call check_real(error, fx%G%mask2dCv(isc,jsc-1) + fx%G%mask2dCv(isc,jec), 0.0, thr=0.0, &
                  more="the fixture has closed v-faces on the south and north walls")
  call check_real(error, minval(fx%G%mask2dCu(isc-1:iec,jsc:jec)), 1.0, thr=0.0, &
                  more="the fixture has open u-faces everywhere, as it is reentrant in x")
  call set_unequal_areas(fx%G, saved)
  allocate(mask_u_save, source=fx%G%mask2dCu) ; allocate(mask_v_save, source=fx%G%mask2dCv)
  area_glob = 1.0 / (fx%G%IareaT_global * fx%US%L_to_m**(-2))
  closed_val = 1000.0

  ! Two adjacent u-faces in the middle row are closed, so that the cell between them has no open u-face, which is the
  ! case that the max(1.e-20, ...) in the denominator of global_area_mean_u protects from a division by zero, and the
  ! cells on either side of it have one open face each.  The closed faces have a large velocity that would change the
  ! mean if they were used.
  fx%G%mask2dCu(isc,jsc+1) = 0.0 ; fx%G%mask2dCu(isc+1,jsc+1) = 0.0
  p(:) = [1.0, 2.0, 4.0, 8.0, 1.0]
  u(:,:) = 1.0e6
  do j=fx%G%jsd,fx%G%jed ; do I=isc-1,isc+3
    u(I,j) = p(I-isc+1) * fx%US%m_s_to_L_T
  enddo ; enddo
  u(isc,jsc+1) = closed_val * fx%US%m_s_to_L_T ; u(isc+1,jsc+1) = closed_val * fx%US%m_s_to_L_T
  s_vel = 0.0
  do j=jsc,jec ; do i=isc,iec
    cell_val = 0.0 ; n_open = 0.0
    if (fx%G%mask2dCu(I-1,j) > 0.5) then
      cell_val = cell_val + u(I-1,j)*fx%US%L_T_to_m_s ; n_open = n_open + 1.0
    endif
    if (fx%G%mask2dCu(I,j) > 0.5) then
      cell_val = cell_val + u(I,j)*fx%US%L_T_to_m_s ; n_open = n_open + 1.0
    endif
    if (n_open > 0.0) cell_val = cell_val / n_open
    s_vel = s_vel + cell_val * (fx%G%areaT(i,j) * fx%US%L_to_m**2)
  enddo ; enddo
  call check_real(error, global_area_mean_u(u, fx%G, tmp_scale=fx%US%L_T_to_m_s) * fx%US%L_T_to_m_s, &
                  s_vel / area_glob, rel=.true., thr=rel, &
                  more="area mean of u over the open faces of the cells, with a cell with no open face")
  call check_real(error, global_area_mean_u(u, fx%G) * fx%US%L_T_to_m_s, s_vel / area_glob, rel=.true., thr=rel, &
                  more="mean of u without tmp_scale")

  ! The faces on the south and north walls are masked, and the face north of a cell on the southern wall is also
  ! closed here, so that the cell has no open v-face.
  fx%G%mask2dCv(isc+2,jsc) = 0.0
  q0 = 3.0 ; q1 = 7.0
  v(:,:) = 1.0e6
  do i=fx%G%isd,fx%G%ied
    v(i,jsc) = q0 * fx%US%m_s_to_L_T ; v(i,jsc+1) = q1 * fx%US%m_s_to_L_T
  enddo
  v(isc+2,jsc) = closed_val * fx%US%m_s_to_L_T
  s_vel = 0.0
  do j=jsc,jec ; do i=isc,iec
    cell_val = 0.0 ; n_open = 0.0
    if (fx%G%mask2dCv(i,J-1) > 0.5) then
      cell_val = cell_val + v(i,J-1)*fx%US%L_T_to_m_s ; n_open = n_open + 1.0
    endif
    if (fx%G%mask2dCv(i,J) > 0.5) then
      cell_val = cell_val + v(i,J)*fx%US%L_T_to_m_s ; n_open = n_open + 1.0
    endif
    if (n_open > 0.0) cell_val = cell_val / n_open
    s_vel = s_vel + cell_val * (fx%G%areaT(i,j) * fx%US%L_to_m**2)
  enddo ; enddo
  call check_real(error, global_area_mean_v(v, fx%G, tmp_scale=fx%US%L_T_to_m_s) * fx%US%L_T_to_m_s, &
                  s_vel / area_glob, rel=.true., thr=rel, &
                  more="area mean of v ignores the closed faces, with a cell with no open face")
  call check_real(error, global_area_mean_v(v, fx%G) * fx%US%L_T_to_m_s, s_vel / area_glob, rel=.true., thr=rel, &
                  more="mean of v without tmp_scale")

  fx%G%mask2dCu(:,:) = mask_u_save(:,:) ; fx%G%mask2dCv(:,:) = mask_v_save(:,:)
  call restore_areas(fx%G, saved)
  deallocate(u, v, mask_u_save, mask_v_save)
  call test_fixture_end(fx)
end subroutine test_area_mean_faces

!> Layer-by-layer and whole-volume thickness weighted means agree with sums done here, with unequal cell areas.
subroutine test_layer_volume_means(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(area_copy) :: saved ! The areas of the shared grid
  real, allocatable :: T(:,:,:), h(:,:,:) ! Temperature [C ~> degC] and thickness [H ~> m or kg m-2]
  real :: num(5), den(5) ! The layer sums of weight times temperature [degC kg or degC m3] and of weight
  real :: lay_ref(5) ! The expected layer means [degC]
  real :: w ! The weight of a cell, its mass or volume [kg or m3]
  real :: vol_ref ! The expected volume mean [degC]
  real :: mask_save ! The saved value of the mask at the changed point [nondim]
  integer :: i, j, k, isd, ied, jsd, jed

  call test_fixture_init(fx, "spatial_layer_means")
  call set_unequal_areas(fx%G, saved)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  allocate(T(isd:ied,jsd:jed,5), h(isd:ied,jsd:jed,5))
  mask_save = fx%G%mask2dT(fx%G%isc+2,fx%G%jsc+1)
  fx%G%mask2dT(fx%G%isc+2,fx%G%jsc+1) = 0.0
  do k=1,5 ; do j=jsd,jed ; do i=isd,ied
    T(i,j,k) = (5.0 + 0.3*real(i) + 0.7*real(j) + 1.1*real(k)**2) * fx%US%degC_to_C
    h(i,j,k) = (10.0 + real(i) + 2.0*real(j) + 3.0*real(k)) * fx%GV%m_to_H
  enddo ; enddo ; enddo
  num(:) = 0.0 ; den(:) = 0.0
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    w = (h(i,j,k) * fx%GV%H_to_MKS) * (fx%G%areaT(i,j) * fx%US%L_to_m**2 * fx%G%mask2dT(i,j))
    num(k) = num(k) + w * (T(i,j,k) * fx%US%C_to_degC) ; den(k) = den(k) + w
  enddo ; enddo ; enddo
  lay_ref(:) = num(:) / den(:)
  vol_ref = sum(num) / sum(den)

  call check_real_array(error, global_layer_mean(T, h, fx%G, fx%GV, scale=fx%US%C_to_degC), lay_ref, &
                        thr=rel*maxval(lay_ref), more="layer means with scale, in degC")
  call check_real_array(error, global_layer_mean(T, h, fx%G, fx%GV, unscale=fx%US%C_to_degC), lay_ref, &
                        thr=rel*maxval(lay_ref), more="layer means with unscale")
  call check_real_array(error, global_layer_mean(T, h, fx%G, fx%GV, scale=1.0e3, unscale=fx%US%C_to_degC), lay_ref, &
                        thr=rel*maxval(lay_ref), more="layer means: unscale takes precedence over scale")
  call check_real_array(error, global_layer_mean(T, h, fx%G, fx%GV, tmp_scale=fx%US%C_to_degC) * fx%US%C_to_degC, &
                        lay_ref, thr=rel*maxval(lay_ref), more="layer means with tmp_scale stay in the field units")
  call check_real_array(error, global_layer_mean(T, h, fx%G, fx%GV, unscale=2.0*fx%US%C_to_degC, tmp_scale=3.0), &
                        2.0 * lay_ref, thr=rel*maxval(lay_ref), more="layer means with unscale and tmp_scale")
  call check_real(error, global_volume_mean(T, h, fx%G, fx%GV, scale=fx%US%C_to_degC), vol_ref, rel=.true., &
                  thr=rel, more="volume mean with scale, in degC")
  call check_real(error, global_volume_mean(T, h, fx%G, fx%GV, unscale=fx%US%C_to_degC), vol_ref, rel=.true., &
                  thr=rel, more="volume mean with unscale")
  call check_real(error, global_volume_mean(T, h, fx%G, fx%GV, scale=1.0e3, unscale=fx%US%C_to_degC), vol_ref, &
                  rel=.true., thr=rel, more="volume mean: unscale takes precedence over scale")
  call check_real(error, global_volume_mean(T, h, fx%G, fx%GV, tmp_scale=fx%US%C_to_degC) * fx%US%C_to_degC, &
                  vol_ref, rel=.true., thr=rel, more="volume mean with tmp_scale")
  call check_real(error, global_volume_mean(T, h, fx%G, fx%GV) * fx%US%C_to_degC, vol_ref, rel=.true., thr=rel, &
                  more="volume mean without rescaling arguments")
  call check(error, maxval(abs(global_layer_mean(T, h, fx%G, fx%GV, scale=fx%US%C_to_degC) - vol_ref)) > 0.1, &
             .true., more="the layer means differ from the volume mean when the field varies with depth")
  fx%G%mask2dT(fx%G%isc+2,fx%G%jsc+1) = mask_save
  call restore_areas(fx%G, saved)
  deallocate(T, h)
  call test_fixture_end(fx)
end subroutine test_layer_volume_means

!> Mass integrals, with and without a variable, in the global and single-PE forms, and the reproducing form, with
!! unequal cell areas.
subroutine test_mass_integral(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(area_copy) :: saved ! The areas of the shared grid
  type(EFP_type) :: efp ! A reproducing sum
  real, allocatable :: T(:,:,:), h(:,:,:) ! Temperature [C ~> degC] and thickness [H ~> m or kg m-2]
  real :: mass_ref, TM_ref ! The expected mass [kg] and temperature-weighted mass [degC kg]
  real :: m ! The mass of a cell [kg]
  real :: mask_save ! The saved value of the mask at the changed point [nondim]
  integer :: i, j, k, isd, ied, jsd, jed

  call test_fixture_init(fx, "spatial_mass_integral")
  call set_unequal_areas(fx%G, saved)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  allocate(T(isd:ied,jsd:jed,5), h(isd:ied,jsd:jed,5))
  mask_save = fx%G%mask2dT(fx%G%iec,fx%G%jec)
  fx%G%mask2dT(fx%G%iec,fx%G%jec) = 0.0
  do k=1,5 ; do j=jsd,jed ; do i=isd,ied
    T(i,j,k) = (5.0 + 0.3*real(i) + 0.7*real(j) + 1.1*real(k)**2) * fx%US%degC_to_C
    h(i,j,k) = (10.0 + real(i) + 2.0*real(j) + 3.0*real(k)) * fx%GV%m_to_H
  enddo ; enddo ; enddo
  mass_ref = 0.0 ; TM_ref = 0.0
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    m = (h(i,j,k) * fx%GV%H_to_kg_m2) * (fx%G%areaT(i,j) * fx%US%L_to_m**2 * fx%G%mask2dT(i,j))
    mass_ref = mass_ref + m ; TM_ref = TM_ref + m * (T(i,j,k) * fx%US%C_to_degC)
  enddo ; enddo ; enddo

  call check_real(error, global_mass_integral(h, fx%G, fx%GV), mass_ref, rel=.true., thr=rel, &
                  more="the mass of the ocean in kg")
  call check_real(error, global_mass_integral(h, fx%G, fx%GV, on_PE_only=.true.), mass_ref, rel=.true., thr=rel, &
                  more="the mass on this PE, which is the whole domain here")
  call check_real(error, global_mass_integral(h, fx%G, fx%GV, on_PE_only=.false.), mass_ref, rel=.true., thr=rel, &
                  more="the global mass when on_PE_only is false")
  call check_real(error, global_mass_integral(h, fx%G, fx%GV, tmp_scale=1.0) * fx%US%RZL2_to_kg, mass_ref, &
                  rel=.true., thr=rel, more="the mass with tmp_scale in internal units")
  call check_real(error, global_mass_integral(h, fx%G, fx%GV, scale=1.0e3), mass_ref, rel=.true., thr=rel, &
                  more="scale is ignored when there is no variable")
  call check_real(error, global_mass_integral(h, fx%G, fx%GV, var=T, scale=fx%US%C_to_degC), TM_ref, rel=.true., &
                  thr=rel, more="the temperature-weighted mass with scale in degC kg")
  call check_real(error, global_mass_integral(h, fx%G, fx%GV, var=T, unscale=fx%US%C_to_degC, on_PE_only=.true.), &
                  TM_ref, rel=.true., thr=rel, more="the temperature-weighted mass with unscale on one PE")
  call check_real(error, global_mass_integral(h, fx%G, fx%GV, var=T, scale=1.0e3, unscale=fx%US%C_to_degC), &
                  TM_ref, rel=.true., thr=rel, more="temperature-weighted mass: unscale takes precedence over scale")
  call check_real(error, global_mass_integral(h, fx%G, fx%GV, var=T, tmp_scale=fx%US%C_to_degC) * &
                  fx%US%C_to_degC * fx%US%RZL2_to_kg, TM_ref, rel=.true., thr=rel, &
                  more="the temperature-weighted mass with tmp_scale in C kg")
  efp = global_mass_int_EFP(h, fx%G, fx%GV)
  call check_real(error, EFP_to_real(efp), mass_ref, rel=.true., thr=rel, more="the reproducing sum of the mass")
  efp = global_mass_int_EFP(h, fx%G, fx%GV, var=T, unscale=fx%US%C_to_degC)
  call check_real(error, EFP_to_real(efp), TM_ref, rel=.true., thr=rel, &
                  more="the reproducing sum of the temperature-weighted mass, with unscale")
  efp = global_mass_int_EFP(h, fx%G, fx%GV, var=T, scale=fx%US%C_to_degC, on_PE_only=.true.)
  call check_real(error, EFP_to_real(efp), TM_ref, rel=.true., thr=rel, &
                  more="the reproducing sum of the temperature-weighted mass, with scale on one PE")
  efp = global_mass_int_EFP(h, fx%G, fx%GV, var=T, scale=1.0e3, unscale=fx%US%C_to_degC)
  call check_real(error, EFP_to_real(efp), TM_ref, rel=.true., thr=rel, &
                  more="the reproducing sum of the temperature-weighted mass: unscale takes precedence over scale")
  ! Unlike global_mass_integral, global_mass_int_EFP applies scale or unscale to the mass when there is no variable.
  ! No model code calls it that way, and its documentation does not say which is intended, so that case is not
  ! tested here.
  fx%G%mask2dT(fx%G%iec,fx%G%jec) = mask_save
  call restore_areas(fx%G, saved)
  deallocate(T, h)
  call test_fixture_end(fx)
end subroutine test_mass_integral

!> The sums are reproducing sums, which are exact whatever the order of the terms.  A field with 2**60, 1 and -2**60 in
!! three cells of a row, which have the same area and thickness, and 0 elsewhere, has a sum of exactly the area (or
!! volume or mass) of the cell with 1, while a floating point sum in the order of the cells loses the 1 and gives 0.
!! With 12 ocean cells of equal area and 5 layers of equal thickness, the area mean is 1/12 and the volume mean 1/60.
subroutine test_reproducing_sums(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(EFP_type) :: efp ! A reproducing sum
  real, allocatable :: T2(:,:), T3(:,:,:) ! 2-d and 3-d temperatures [C ~> degC]
  real, allocatable :: Tc(:,:) ! A temperature with the large values in a column [C ~> degC]
  real, allocatable :: h(:,:,:) ! Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: ones(:,:) ! A mask of ones [nondim]
  real, allocatable :: im(:), jm(:) ! Means along i and along j [degC]
  real :: big ! The large value, 2**60 [nondim]
  real :: lay_ref(5) ! The expected layer means [degC]
  real :: ref_i(3) ! The expected i-means [degC]
  real :: A_m2 ! The area of the cell with the 1 [m2]
  real :: m_one ! The mass of the cell with the 1 in the top layer [kg]
  integer :: isd, ied, jsd, jed, isc, iec, jsc, jec, nz

  call test_fixture_init(fx, "spatial_reproducing_sums")
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  isc = fx%G%isc ; iec = fx%G%iec ; jsc = fx%G%jsc ; jec = fx%G%jec ; nz = fx%GV%ke
  call check_real(error, sum(fx%G%mask2dT(isc:iec,jsc:jec)), 12.0, thr=0.0, more="the grid has 12 ocean cells")
  call check_real(error, maxval(fx%G%areaT(isc:iec,jsc:jec)) - minval(fx%G%areaT(isc:iec,jsc:jec)), 0.0, thr=0.0, &
                  more="the cells of the shared grid have equal areas, so the large terms cancel exactly")
  call check(error, nz, 5, more="the grid has 5 layers")
  allocate(T2(isd:ied,jsd:jed), Tc(isd:ied,jsd:jed), T3(isd:ied,jsd:jed,nz), h(isd:ied,jsd:jed,nz))
  allocate(ones(isd:ied,jsd:jed), im(jsd:jed), jm(isd:ied))
  big = 2.0**60
  T2(:,:) = 0.0
  T2(isc,jsc) = big * fx%US%degC_to_C ; T2(isc+1,jsc) = 1.0 * fx%US%degC_to_C ; T2(isc+2,jsc) = -big * fx%US%degC_to_C
  Tc(:,:) = 0.0
  Tc(isc+1,jsc) = big * fx%US%degC_to_C ; Tc(isc+1,jsc+1) = 1.0 * fx%US%degC_to_C
  Tc(isc+1,jsc+2) = -big * fx%US%degC_to_C
  T3(:,:,:) = 0.0 ; T3(:,:,1) = T2(:,:)
  h(:,:,:) = 10.0 * fx%GV%m_to_H
  ones(:,:) = 1.0
  A_m2 = fx%G%areaT(isc+1,jsc) * fx%US%L_to_m**2
  m_one = (h(isc+1,jsc,1) * fx%GV%H_to_kg_m2) * A_m2

  call check_real(error, global_area_mean(T2, fx%G, unscale=fx%US%C_to_degC), 1.0/12.0, rel=.true., thr=rel, &
                  more="reproducing area mean, which is 1/12")
  call check_real(error, global_area_integral(T2, fx%G, unscale=fx%US%C_to_degC), A_m2, rel=.true., thr=rel, &
                  more="reproducing area integral, which is the area of one cell")
  call check_real(error, global_volume_mean(T3, h, fx%G, fx%GV, unscale=fx%US%C_to_degC), 1.0/60.0, rel=.true., &
                  thr=rel, more="reproducing volume mean, which is 1/60")
  lay_ref(:) = 0.0 ; lay_ref(1) = 1.0/12.0
  call check_real_array(error, global_layer_mean(T3, h, fx%G, fx%GV, unscale=fx%US%C_to_degC), lay_ref, &
                        thr=rel/12.0, more="reproducing layer means, which are 1/12 in the top layer")
  call check_real(error, global_mass_integral(h, fx%G, fx%GV, var=T3, unscale=fx%US%C_to_degC), m_one, rel=.true., &
                  thr=rel, more="reproducing mass integral, which is the mass of one cell")
  efp = global_mass_int_EFP(h, fx%G, fx%GV, var=T3, unscale=fx%US%C_to_degC)
  call check_real(error, EFP_to_real(efp), m_one, rel=.true., thr=rel, &
                  more="reproducing EFP mass integral, which is the mass of one cell")
  ref_i(:) = 0.0 ; ref_i(1) = 0.25
  im(:) = -99.0
  call global_i_mean(T2, im, fx%G, unscale=fx%US%C_to_degC)
  call check_real_array(error, im(jsc:jec), ref_i, thr=rel, more="reproducing unmasked i-mean, 1/4 in the first row")
  im(:) = -99.0
  call global_i_mean(T2, im, fx%G, mask=ones, unscale=fx%US%C_to_degC)
  call check_real_array(error, im(jsc:jec), ref_i, thr=rel, more="reproducing masked i-mean, 1/4 in the first row")
  ! The unmasked j-mean is not checked here, as it is twice the mean (#68).
  jm(:) = -99.0
  call global_j_mean(Tc, jm, fx%G, mask=ones, unscale=fx%US%C_to_degC)
  call check_real(error, jm(isc+1), 1.0/3.0, rel=.true., thr=rel, more="reproducing masked j-mean, 1/3 in a column")
  deallocate(T2, Tc, T3, h, ones, im, jm)
  call test_fixture_end(fx)
end subroutine test_reproducing_sums

!> Means along the i- and j-directions, with and without masks.
subroutine test_ij_means(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: T(:,:), msk(:,:) ! A temperature field [C ~> degC] and a weight [nondim]
  real, allocatable :: jm2(:) ! A second set of j-means [degC]
  real, allocatable :: im(:), jm(:) ! The means along i and along j [C ~> degC] or [degC]
  real :: ref_i(3), ref_j(4) ! Expected means along i for each j and along j for each i [degC]
  real :: ratio(4) ! The ratios of the unmasked j-means to the column averages [nondim]
  real :: sn, sd ! The weighted sum and the sum of the weights [degC] and [nondim]
  integer :: i, j, isd, ied, jsd, jed, isc, iec, jsc, jec

  call test_fixture_init(fx, "spatial_ij_means")
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  isc = fx%G%isc ; iec = fx%G%iec ; jsc = fx%G%jsc ; jec = fx%G%jec
  allocate(T(isd:ied,jsd:jed), msk(isd:ied,jsd:jed), im(jsd:jed), jm(isd:ied), jm2(isd:ied))
  do j=jsd,jed ; do i=isd,ied
    T(i,j) = (5.0 + 0.3*real(i) + 0.7*real(j)**2) * fx%US%degC_to_C
    msk(i,j) = 0.5 + 0.25 * real(modulo(i + 2*j, 3))
  enddo ; enddo
  msk(iec,jsc+1) = 0.0 ; msk(isc:iec,jec) = 0.0 ; msk(isc,jsc:jec) = 0.0 ; msk(isc+1,jsc:jec) = 0.0

  ! Without a mask the mean is the plain average over the row or column.
  im(:) = -99.0
  call global_i_mean(T, im, fx%G, scale=fx%US%C_to_degC)
  do j=jsc,jec ; ref_i(j-jsc+1) = sum([(5.0 + 0.3*real(i) + 0.7*real(j)**2, i=isc,iec)]) / real(iec-isc+1) ; enddo
  call check_real_array(error, im(jsc:jec), ref_i, thr=rel*maxval(ref_i), more="i-mean without a mask, in degC")
  im(:) = -99.0
  call global_i_mean(T, im, fx%G, unscale=fx%US%C_to_degC, tmp_scale=2.0)
  call check_real_array(error, im(jsc:jec), ref_i, thr=rel*maxval(ref_i), &
                        more="i-mean with unscale, and tmp_scale, which is reversed in the result")
  im(:) = -99.0
  call global_i_mean(T, im, fx%G, tmp_scale=fx%US%C_to_degC)
  call check_real_array(error, im(jsc:jec) * fx%US%C_to_degC, ref_i, thr=rel*maxval(ref_i), &
                        more="i-mean with tmp_scale only stays in field units")
  im(:) = -99.0
  call global_i_mean(T, im, fx%G, scale=1.0e3, unscale=fx%US%C_to_degC)
  call check_real_array(error, im(jsc:jec), ref_i, thr=rel*maxval(ref_i), &
                        more="i-mean: unscale takes precedence over scale")
  im(:) = -99.0
  call global_i_mean(T, im, fx%G, scale=fx%US%C_to_degC, tmp_scale=0.0)
  call check_real_array(error, im(jsc:jec), ref_i, thr=rel*maxval(ref_i), &
                        more="i-mean ignores a tmp_scale of zero")

  ! With a mask, the mean is weighted by the mask, and is zero in a row in which the mask is zero everywhere.
  im(:) = -99.0
  call global_i_mean(T, im, fx%G, mask=msk, scale=fx%US%C_to_degC)
  do j=jsc,jec
    sn = 0.0 ; sd = 0.0
    do i=isc,iec
      sn = sn + msk(i,j) * (5.0 + 0.3*real(i) + 0.7*real(j)**2) ; sd = sd + msk(i,j)
    enddo
    ref_i(j-jsc+1) = 0.0 ; if (sd > 0.0) ref_i(j-jsc+1) = sn / sd
  enddo
  call check_real_array(error, im(jsc:jec), ref_i, thr=rel*maxval(ref_i), more="i-mean weighted by a mask")
  call check_real(error, ref_i(3), 0.0, more="the test mask is zero everywhere on the last row")
  msk(isc:iec,jec) = 1.0
  msk(isc:iec,jsc) = 0.0
  call global_i_mean(T, im, fx%G, mask=msk, scale=fx%US%C_to_degC)
  call check_real(error, im(jsc), 0.0, more="i-mean is zero in a row where the mask sum is zero")

  jm(:) = -99.0
  call global_j_mean(T, jm, fx%G, mask=msk, scale=fx%US%C_to_degC)
  do i=isc,iec
    sn = 0.0 ; sd = 0.0
    do j=jsc,jec
      sn = sn + msk(i,j) * (5.0 + 0.3*real(i) + 0.7*real(j)**2) ; sd = sd + msk(i,j)
    enddo
    ref_j(i-isc+1) = 0.0 ; if (sd > 0.0) ref_j(i-isc+1) = sn / sd
  enddo
  call check_real_array(error, jm(isc:iec), ref_j, thr=rel*maxval(ref_j), more="j-mean weighted by a mask")
  msk(isc,jsc:jec) = 0.0
  call global_j_mean(T, jm, fx%G, mask=msk, unscale=fx%US%C_to_degC, tmp_scale=2.0)
  call check_real(error, jm(isc), 0.0, more="j-mean is zero in a column where the mask sum is zero")
  call check_real(error, jm(isc+1), ref_j(2), rel=.true., thr=rel, more="j-mean with unscale and tmp_scale")

  ! The unmasked j-mean is twice the average of the column (#68), as global_j_mean accumulates the column sums twice
  ! in the case with no mask.  It is compared with the plain average in test_j_mean_unmasked_bug68, in the driver for
  ! the known bugs.  Here only checks that hold before and after the fix are made: it is proportional to the scale
  ! factor, and to the column average, with the same factor in every column.
  jm(:) = -99.0
  call global_j_mean(T, jm, fx%G, scale=fx%US%C_to_degC)
  jm2(:) = -99.0
  call global_j_mean(T, jm2, fx%G, scale=2.0*fx%US%C_to_degC, tmp_scale=4.0)
  call check_real_array(error, jm2(isc:iec), 2.0 * jm(isc:iec), thr=rel*maxval(abs(jm)), &
                        more="the unmasked j-mean is proportional to the scale factor")
  do i=isc,iec
    ratio(i-isc+1) = jm(i) / (sum([(5.0 + 0.3*real(i) + 0.7*real(j)**2, j=jsc,jec)]) / real(jec-jsc+1))
  enddo
  call check_real_array(error, ratio, spread(ratio(1), 1, 4), thr=rel, &
                        more="the unmasked j-mean is the column average times the same factor in every column")
  deallocate(T, msk, im, jm, jm2)
  call test_fixture_end(fx)
end subroutine test_ij_means

!> The unmasked j-mean is the plain average of each column, as the unmasked i-mean is for each row.  This fails on
!! purpose while global_j_mean accumulates the column sums twice in the case with no mask, and so returns twice the
!! average (#68).
subroutine test_j_mean_unmasked_bug68(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: T(:,:) ! A temperature field [C ~> degC]
  real, allocatable :: jm(:) ! The means along j [degC]
  real :: ref_j(4) ! The expected means along j for each i [degC]
  integer :: i, j, isc, iec, jsc, jec

  call test_fixture_init(fx, "spatial_j_mean_bug68")
  isc = fx%G%isc ; iec = fx%G%iec ; jsc = fx%G%jsc ; jec = fx%G%jec
  allocate(T(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), jm(fx%G%isd:fx%G%ied))
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    T(i,j) = (5.0 + 0.3*real(i) + 0.7*real(j)**2) * fx%US%degC_to_C
  enddo ; enddo
  do i=isc,iec ; ref_j(i-isc+1) = sum([(5.0 + 0.3*real(i) + 0.7*real(j)**2, j=jsc,jec)]) / real(jec-jsc+1) ; enddo
  jm(:) = -99.0
  call global_j_mean(T, jm, fx%G, scale=fx%US%C_to_degC)
  call check_real_array(error, jm(isc:iec), ref_j, thr=rel*maxval(ref_j), &
                        more="the unmasked j-mean is the plain column average, in degC (#68)")
  jm(:) = -99.0
  call global_j_mean(T, jm, fx%G, unscale=fx%US%C_to_degC, tmp_scale=2.0)
  call check_real_array(error, jm(isc:iec), ref_j, thr=rel*maxval(ref_j), &
                        more="the unmasked j-mean with unscale and tmp_scale is the column average (#68)")
  deallocate(T, jm)
  call test_fixture_end(fx)
end subroutine test_j_mean_unmasked_bug68

!> After the adjustment the area integral is zero, the larger sign is scaled down, and nothing is done if
!! there is only one sign.  The cell areas are unequal, so the scaling depends on the areas.
subroutine test_adjust_to_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(area_copy) :: saved ! The areas of the shared grid
  real, allocatable :: a(:,:), a0(:,:) ! A field with both signs, and a copy of the original [A ~> a]
  real, allocatable :: A_m2(:,:) ! The cell areas [m2]
  real :: scaling ! The scaling that was applied [nondim]
  real :: pos, neg ! The area integrals of the positive and negative parts [a m2]
  real :: tot, tot_abs ! The area integral of the adjusted field and of its absolute value [a m2]
  real :: fac ! The expected factor by which the values of one sign are scaled down [nondim]
  integer :: i, j, isc, iec, jsc, jec

  call test_fixture_init(fx, "spatial_adjust")
  call set_unequal_areas(fx%G, saved)
  isc = fx%G%isc ; iec = fx%G%iec ; jsc = fx%G%jsc ; jec = fx%G%jec
  allocate(a(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), a0(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  allocate(A_m2(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  A_m2(:,:) = fx%G%areaT(:,:) * fx%US%L_to_m**2
  a(:,:) = 0.0
  ! The positive part, 6 and 3 times the areas of their cells, is larger than the negative part, -1 and -2 times the
  ! areas of theirs, so the positive part is scaled down by the ratio of the two.
  a(isc,jsc) = 6.0 * fx%US%m_to_L ; a(isc+1,jsc) = 3.0 * fx%US%m_to_L
  a(isc+2,jsc+1) = -1.0 * fx%US%m_to_L ; a(isc+3,jsc+2) = -2.0 * fx%US%m_to_L
  pos = 6.0 * A_m2(isc,jsc) + 3.0 * A_m2(isc+1,jsc)
  neg = -1.0 * A_m2(isc+2,jsc+1) - 2.0 * A_m2(isc+3,jsc+2)
  fac = -neg / pos
  call check(error, abs(fac - 1.0/3.0) > 0.1, .true., more="the scaling differs from that with equal areas")
  a0(:,:) = a(:,:)
  call adjust_area_mean_to_zero(a, fx%G, scaling, unscale=fx%US%L_to_m)
  call check_real(error, scaling, fac, rel=.true., thr=rel, more="positive values are scaled by -neg/pos")
  call check_real(error, a(isc,jsc) * fx%US%L_to_m, 6.0 * fac, rel=.true., thr=rel, more="positive value scaled down")
  call check_real(error, a(isc+1,jsc) * fx%US%L_to_m, 3.0 * fac, rel=.true., thr=rel, &
                  more="second positive value scaled down")
  call check_real(error, a(isc+2,jsc+1) * fx%US%L_to_m, -1.0, rel=.true., thr=rel, more="negative value is unchanged")
  tot = 0.0 ; tot_abs = 0.0
  do j=jsc,jec ; do i=isc,iec
    tot = tot + (a(i,j) * fx%US%L_to_m) * A_m2(i,j) ; tot_abs = tot_abs + abs(a0(i,j) * fx%US%L_to_m) * A_m2(i,j)
  enddo ; enddo
  call check_real(error, tot, 0.0, thr=1.0e-12 * tot_abs, more="the area integral is zero after the adjustment, in m3")

  ! If the negative values are larger the negative values are scaled down, and the scaling is the negative of the
  ! factor used.
  a(:,:) = 0.0
  a(isc,jsc) = 1.0 ; a(isc+1,jsc) = 1.0 ; a(isc+2,jsc+1) = -4.0 ; a(isc+3,jsc+2) = -4.0
  fac = (A_m2(isc,jsc) + A_m2(isc+1,jsc)) / (4.0 * (A_m2(isc+2,jsc+1) + A_m2(isc+3,jsc+2)))
  call adjust_area_mean_to_zero(a, fx%G, scaling, unit_scale=1.0)
  call check_real(error, scaling, -fac, rel=.true., thr=rel, &
                  more="negative values are scaled by pos/neg, reported as a negative number")
  call check_real(error, a(isc+2,jsc+1), -4.0 * fac, rel=.true., thr=rel, more="negative value scaled down")
  call check_real(error, a(isc,jsc), 1.0, rel=.true., thr=rel, more="positive value is unchanged")

  ! Equal positive and negative integrals need no change.  The values in the two cells are each a power of 2 times
  ! the area of the other cell, so that the products with their own areas are exactly opposite.
  a(:,:) = 0.0
  a(isc,jsc) = 2.0**(-30) * fx%G%areaT(isc+1,jsc) ; a(isc+1,jsc) = -2.0**(-30) * fx%G%areaT(isc,jsc)
  a0(:,:) = a(:,:)
  call adjust_area_mean_to_zero(a, fx%G, scaling)
  call check_real(error, scaling, 0.0, more="no change is made if the integral is already zero")
  call check_real(error, sum(abs(a - a0)), 0.0, thr=0.0, more="the array is unchanged if the integral is zero")

  ! A field of only positive values cannot be adjusted.
  a(:,:) = 1.0 ; a0(:,:) = a(:,:)
  call adjust_area_mean_to_zero(a, fx%G)
  call check_real(error, sum(abs(a - a0)), 0.0, thr=0.0, more="a field with one sign is left alone")
  call restore_areas(fx%G, saved)
  deallocate(a, a0, A_m2)
  call test_fixture_end(fx)
end subroutine test_adjust_to_zero

!> The global minimum and maximum of a 3-d field, their positions, the use of masks and the unscaling.
subroutine test_min_max(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: T(:,:,:) ! A 3-d field [C ~> degC]
  real :: gmin, gmax ! The global extrema [C ~> degC] or [degC]
  real :: xmin, ymin, xmax, ymax ! The horizontal positions of the extrema [km]
  real :: zmin, zmax ! The layers of the extrema [layer]
  real :: mask_save ! The saved value of the mask at the changed point [nondim]
  integer :: isc, jsc

  call test_fixture_init(fx, "spatial_min_max")
  isc = fx%G%isc ; jsc = fx%G%jsc
  allocate(T(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,5))
  T(:,:,:) = 10.0 * fx%US%degC_to_C
  T(isc+1,jsc,2) = 25.0 * fx%US%degC_to_C ; T(isc+2,jsc+2,4) = -5.0 * fx%US%degC_to_C
  T(isc-1,jsc,1) = 99.0 * fx%US%degC_to_C ! In the halo, so ignored

  call array_global_min_max(T, fx%G, 5, gmin, gmax)
  call check_real(error, gmin * fx%US%C_to_degC, -5.0, thr=1.0e-12, more="minimum without positions or unscale")
  call check_real(error, gmax * fx%US%C_to_degC, 25.0, thr=1.0e-12, more="maximum, with a larger value in the halo")
  call array_global_min_max(T, fx%G, 5, gmin, gmax, unscale=fx%US%C_to_degC)
  call check_real(error, gmin, -5.0, thr=1.0e-12, more="minimum with unscale, in degC")
  call check_real(error, gmax, 25.0, thr=1.0e-12, more="maximum with unscale, in degC")
  call array_global_min_max(T, fx%G, 5, gmin, gmax, xmin, ymin, zmin, xmax, ymax, zmax, unscale=fx%US%C_to_degC)
  call check_real(error, gmin, -5.0, thr=1.0e-12, more="minimum with positions")
  call check_real(error, gmax, 25.0, thr=1.0e-12, more="maximum with positions")
  call check_real(error, xmin, fx%G%geoLonT(isc+2,jsc+2), thr=1.0e-9*abs(xmin), more="x of the minimum")
  call check_real(error, ymin, fx%G%geoLatT(isc+2,jsc+2), thr=1.0e-9*abs(ymin), more="y of the minimum")
  call check_real(error, zmin, 4.0, more="layer of the minimum")
  call check_real(error, xmax, fx%G%geoLonT(isc+1,jsc), thr=1.0e-9*abs(xmax), more="x of the maximum")
  call check_real(error, ymax, fx%G%geoLatT(isc+1,jsc), thr=1.0e-9*abs(ymax), more="y of the maximum")
  call check_real(error, zmax, 2.0, more="layer of the maximum")

  ! Equal values: the one in the uppermost layer is reported, and within a layer the one with the highest position
  ! in the global encoding of ijk_loc, which for an unrotated grid is the one with the larger j, and then the larger i.
  T(isc+3,jsc+1,2) = 25.0 * fx%US%degC_to_C
  call array_global_min_max(T, fx%G, 5, gmin, gmax, xgmax=xmax, ygmax=ymax, zgmax=zmax)
  call check_real(error, zmax, 2.0, more="layer of the maximum with a tie")
  call check_real(error, xmax, fx%G%geoLonT(isc+3,jsc+1), thr=1.0e-9*abs(xmax), &
                  more="x of the tied maximum: the larger j wins")
  T(isc,jsc+2,1) = 25.0 * fx%US%degC_to_C
  call array_global_min_max(T, fx%G, 5, gmin, gmax, xgmax=xmax, ygmax=ymax, zgmax=zmax)
  call check_real(error, zmax, 1.0, more="layer of the maximum with a tie: the upper layer wins")
  T(isc+2,jsc,4) = -5.0 * fx%US%degC_to_C
  call array_global_min_max(T, fx%G, 5, gmin, gmax, xgmin=xmin, ygmin=ymin, zgmin=zmin)
  call check_real(error, zmin, 4.0, more="layer of the tied minimum")
  call check_real(error, ymin, fx%G%geoLatT(isc+2,jsc+2), thr=1.0e-9*abs(ymin), more="y of the tied minimum")

  ! A masked point is ignored, and if all are masked the result is zero.
  mask_save = fx%G%mask2dT(isc+1,jsc)
  T(isc+1,jsc,2) = 1000.0 * fx%US%degC_to_C ; fx%G%mask2dT(isc+1,jsc) = 0.0
  call array_global_min_max(T, fx%G, 5, gmin, gmax, unscale=fx%US%C_to_degC)
  call check_real(error, gmax, 25.0, thr=1.0e-12, more="a masked point is ignored")
  fx%G%mask2dT(isc+1,jsc) = mask_save
  call array_global_min_max(T, fx%G, 5, gmin, gmax, unscale=fx%US%C_to_degC)
  call check_real(error, gmax, 1000.0, thr=1.0e-12, more="the point is used when it is not masked")
  T(isc+1,jsc,2) = 25.0 * fx%US%degC_to_C
  call array_global_min_max(T, fx%G, 2, gmin, gmax, unscale=fx%US%C_to_degC)
  call check_real(error, gmin, 10.0, thr=1.0e-12, more="only the upper nk levels are searched (minimum)")
  fx%G%mask2dT(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) = 0.0
  call array_global_min_max(T, fx%G, 5, gmin, gmax, xmin, ymin, zmin, xmax, ymax, zmax)
  call check_real(error, (abs(gmin) + abs(gmax)) + ((abs(xmin) + abs(ymin) + abs(zmin)) + &
                          (abs(xmax) + abs(ymax) + abs(zmax))), &
                  0.0, thr=0.0, more="everything is zero when all points are masked")
  call array_global_min_max(T, fx%G, 5, gmin, gmax)
  call check_real(error, abs(gmin) + abs(gmax), 0.0, thr=0.0, more="the extrema are zero when all points are masked")
  fx%G%mask2dT(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) = 1.0
  ! Only the points the shared grid has as ocean are restored: they were all ocean.
  deallocate(T)
  call test_fixture_end(fx)
end subroutine test_min_max

!> The cell that is reported for an extremum that is shared by two cells depends on the encoding of the global
!! position by ijk_loc, which is made independent of the rotation of the grid by undoing the quarter turns that the
!! model has been rotated by, so that the logically northernmost and then easternmost cell of the unrotated grid is
!! reported.  With the counterclockwise quarter turns of rotate_array, the unrotated north is the model's west for
!! one turn, south for two and east for three, and the unrotated east is the model's north, west and south.
!!
!! Two cells at (isc+1,jsc+2) and (isc+3,jsc), which differ in both indices, have the same maximum in one field.  With
!! no turns the larger j, so the first cell, wins, for one turn the smaller i, the first cell, for two turns the
!! smaller j, the second cell, and for three turns the larger i, the second cell.  In a second field two cells in a row
!! have the same maximum and two cells in a column have the same minimum.  In the row the eastern cell is reported
!! for 0 and 3 turns and the western one for 1 and 2 turns, and in the column the northern cell is reported for 0 and
!! 1 turns and the southern one for 2 and 3 turns.  Four turns are the same as none.
!!
!! ijk_loc uses default integers, and its values reach a little more than niglobal*njglobal*nk, which is above 2**31
!! for grids such as 7200 x 5600 x 75, so the positions of tied extrema could be wrong for very large grids
!! (#312).  That is not tested here, as what happens on an integer overflow depends on the compiler.
subroutine test_min_max_turns(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: T(:,:,:), T2(:,:,:) ! Two 3-d fields [C ~> degC]
  real :: gmin, gmax ! The extrema [C ~> degC]
  real :: xmin, ymin, xmax, ymax ! The horizontal positions of the extrema [km]
  real :: zmin, zmax ! The layers of the extrema [layer]
  integer :: turns_save, nt, isc, jsc, i_max, j_min
  logical :: first_wins(0:4) ! True if the cell of the diagonal pair with the larger j and the smaller i is reported
  logical :: east_wins(0:4)  ! True if the eastern of the two maxima in a row is reported
  logical :: north_wins(0:4) ! True if the northern of the two minima in a column is reported
  character(len=2) :: lab

  call test_fixture_init(fx, "spatial_min_max_turns")
  isc = fx%G%isc ; jsc = fx%G%jsc
  allocate(T(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,2), T2(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,2))
  T(:,:,:) = 10.0 * fx%US%degC_to_C
  T(isc+1,jsc+2,1) = 30.0 * fx%US%degC_to_C ; T(isc+3,jsc,1) = 30.0 * fx%US%degC_to_C
  T2(:,:,:) = 10.0 * fx%US%degC_to_C
  T2(isc,jsc+1,1) = 40.0 * fx%US%degC_to_C ; T2(isc+2,jsc+1,1) = 40.0 * fx%US%degC_to_C
  T2(isc+3,jsc,1) = -5.0 * fx%US%degC_to_C ; T2(isc+3,jsc+2,1) = -5.0 * fx%US%degC_to_C
  first_wins(:) = [.true., .true., .false., .false., .true.]
  east_wins(:) = [.true., .false., .false., .true., .true.]
  north_wins(:) = [.true., .true., .false., .false., .true.]
  turns_save = fx%G%HI%turns
  do nt=0,4
    fx%G%HI%turns = nt
    write(lab, '(i1)') nt
    call array_global_min_max(T, fx%G, 2, gmin, gmax, xgmax=xmax, ygmax=ymax, zgmax=zmax)
    call check_real(error, gmax * fx%US%C_to_degC, 30.0, thr=1.0e-12, more="maximum with "//lab//" turns")
    call check_real(error, xmax, merge(fx%G%geoLonT(isc+1,jsc+2), fx%G%geoLonT(isc+3,jsc), first_wins(nt)), &
                    thr=1.0e-9*abs(xmax), more="x of the diagonal tied maximum with "//lab//" turns")
    call check_real(error, ymax, merge(fx%G%geoLatT(isc+1,jsc+2), fx%G%geoLatT(isc+3,jsc), first_wins(nt)), &
                    thr=1.0e-9*abs(ymax), more="y of the diagonal tied maximum with "//lab//" turns")

    call array_global_min_max(T2, fx%G, 2, gmin, gmax, xmin, ymin, zmin, xmax, ymax, zmax)
    call check_real(error, gmax * fx%US%C_to_degC, 40.0, thr=1.0e-12, more="row maximum with "//lab//" turns")
    call check_real(error, gmin * fx%US%C_to_degC, -5.0, thr=1.0e-12, more="column minimum with "//lab//" turns")
    i_max = isc ; if (east_wins(nt)) i_max = isc+2
    call check_real(error, xmax, fx%G%geoLonT(i_max,jsc+1), thr=1.0e-9*abs(xmax), &
                    more="x of the maximum tied in a row with "//lab//" turns")
    call check_real(error, ymax, fx%G%geoLatT(i_max,jsc+1), thr=1.0e-9*abs(ymax), &
                    more="y of the maximum tied in a row with "//lab//" turns")
    call check_real(error, zmax, 1.0, more="layer of the maximum tied in a row with "//lab//" turns")
    j_min = jsc ; if (north_wins(nt)) j_min = jsc+2
    call check_real(error, xmin, fx%G%geoLonT(isc+3,j_min), thr=1.0e-9*abs(xmin), &
                    more="x of the minimum tied in a column with "//lab//" turns")
    call check_real(error, ymin, fx%G%geoLatT(isc+3,j_min), thr=1.0e-9*abs(ymin), &
                    more="y of the minimum tied in a column with "//lab//" turns")
    call check_real(error, zmin, 1.0, more="layer of the minimum tied in a column with "//lab//" turns")
  enddo
  fx%G%HI%turns = turns_save
  deallocate(T, T2)
  call test_fixture_end(fx)
end subroutine test_min_max_turns

end module MOM_spatial_means_tests
