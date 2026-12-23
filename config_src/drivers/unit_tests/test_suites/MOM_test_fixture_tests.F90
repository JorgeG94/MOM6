! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Unit tests of the small model setup that other unit tests use
module MOM_test_fixture_tests

use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, check_real
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid, set_test_fplane
use MOM_file_parser, only : get_param
use MOM_diag_mediator, only : register_diag_field, post_data

implicit none ; private

public :: collect_tests, collect_rescaled_tests

contains

!> Collect the tests of the test fixture, for a driver with no rescaling
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("default grid", test_default_grid), &
      new_unittest("test parameters", test_overrides), &
      new_unittest("physical values", test_rescaling), &
      new_unittest("requested diagnostics", test_diagnostics), &
      new_unittest("saving and restoring the shared grids", test_save_restore), &
      new_unittest("no dimensional rescaling by default", test_no_scaling) &
      ]
end subroutine collect_tests

!> Collect the tests of the test fixture, for a driver that asks for the standard rescaling
subroutine collect_rescaled_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("default grid", test_default_grid), &
      new_unittest("test parameters", test_overrides), &
      new_unittest("physical values", test_rescaling), &
      new_unittest("requested diagnostics", test_diagnostics), &
      new_unittest("saving and restoring the shared grids", test_save_restore), &
      new_unittest("the standard dimensional rescaling", test_standard_scaling) &
      ]
end subroutine collect_rescaled_tests

!> The default fixture is a flat 4 x 3 x 5 Cartesian grid, 1000 m deep, with 100 km cells, that is reentrant in x
!! and has walls at the north and south.  Its latitudes start at 0 and it has no rotation, from the defaults of
!! SOUTHLAT and ROTATION, which is a beta plane with F_0 and BETA of 0.
subroutine test_default_grid(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  integer :: i, j ! Grid indices

  call test_fixture_init(fx, "default_grid")
  call check(error, fx%G%iec - fx%G%isc + 1, 4, more="computational domain i-size")
  call check(error, fx%G%jec - fx%G%jsc + 1, 3, more="computational domain j-size")
  call check(error, fx%GV%ke, 5, more="number of layers")
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc, fx%G%iec
    call check_real(error, fx%G%bathyT(i,j) * fx%US%Z_to_m, 1000.0, more="flat bottom depth [m]")
    call check_real(error, fx%G%dxT(i,j) * fx%US%L_to_m, 1.0e5, more="zonal cell width [m]")
    call check_real(error, fx%G%dyT(i,j) * fx%US%L_to_m, 1.0e5, more="meridional cell width [m]")
    call check_real(error, fx%G%mask2dT(i,j), 1.0, more="land mask")
    call check_real(error, fx%G%geoLatT(i,j), 50.0 + 100.0*real(j - fx%G%jsc), &
                    more="latitude of the cell centers from SOUTHLAT [km]")
  enddo ; enddo
  ! The grid is reentrant in x, so every u-face is open, including those at the western and eastern edges.
  do j = fx%G%jsc, fx%G%jec ; do i = fx%G%isc-1, fx%G%iec
    call check_real(error, fx%G%mask2dCu(i,j), 1.0, more="open u-faces in a zonally reentrant grid")
  enddo ; enddo
  ! There are walls at the southern and northern edges.
  do j = fx%G%jsc-1, fx%G%jec ; do i = fx%G%isc, fx%G%iec
    call check_real(error, fx%G%mask2dCv(i,j), merge(0.0, 1.0, (j == fx%G%jsc-1) .or. (j == fx%G%jec)), &
                    more="v-faces with walls at the south and north")
  enddo ; enddo
  do j = fx%G%jsc-1, fx%G%jec ; do i = fx%G%isc-1, fx%G%iec
    call check_real(error, fx%G%CoriolisBu(i,j), 0.0, more="no rotation by default")
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_default_grid

!> Parameters given by a test are in its parameter file, together with the grid parameters, and replace any
!! defaults, but they do not change the shared grids.  They are not in the parameter file of a later test.
subroutine test_overrides(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real :: kd ! A parameter read back from the file [m2 s-1]
  integer :: nk ! The number of layers in the parameter file
  integer :: ni ! The number of grid points in x in the parameter file

  ! The leading blanks do not stop this line from replacing the default.  The fixture warns that the line does not
  ! change the shared vertical grid.
  call test_fixture_init(fx, "overrides", [character(len=40) :: 'KD = 2.5e-5', '  NK = 7'])
  call get_param(fx%PF, "MOM_test_fixture_tests", "KD", kd, units="m2 s-1", default=0.0, do_not_log=.true.)
  call check_real(error, kd, 2.5e-5, more="a test-specific parameter")
  call get_param(fx%PF, "MOM_test_fixture_tests", "NK", nk, default=0, do_not_log=.true.)
  call check(error, nk, 7, more="a parameter set by a test replaces the default")
  call check(error, fx%GV%ke, 5, more="a grid parameter set by a test does not change the shared grid")
  call get_param(fx%PF, "MOM_test_fixture_tests", "NIGLOBAL", ni, default=0, do_not_log=.true.)
  call check(error, ni, 4, more="the grid parameters are in the test's parameter file")
  call test_fixture_end(fx)
  call check(error, associated(fx%G) .or. associated(fx%GV) .or. associated(fx%US) .or. associated(fx%diag), &
             .false., more="the fixture no longer points at the shared structures once it has ended")

  call test_fixture_init(fx, "overrides_after")
  call get_param(fx%PF, "MOM_test_fixture_tests", "NK", nk, default=0, do_not_log=.true.)
  call check(error, nk, 5, more="the parameters of an earlier test are not in the file of a later one")
  call get_param(fx%PF, "MOM_test_fixture_tests", "KD", kd, units="m2 s-1", default=-1.0, do_not_log=.true.)
  call check_real(error, kd, -1.0, more="a parameter of an earlier test is not set for a later one")
  call test_fixture_end(fx)
end subroutine test_overrides

!> Physical values found from the grid do not depend on the dimensional rescaling, which is set by
!! the driver
subroutine test_rescaling(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup

  call test_fixture_init(fx, "rescaling")
  call check_real(error, fx%G%bathyT(fx%G%isc,fx%G%jsc) * fx%US%Z_to_m, 1000.0, more="depth [m]")
  call check_real(error, fx%G%areaT(fx%G%isc,fx%G%jsc) * fx%US%L_to_m**2, 1.0e10, more="cell area [m2]")
  if (fx%GV%Boussinesq) &
    call check_real(error, fx%GV%H_to_Z * fx%US%Z_to_m, fx%GV%H_to_m, rel=.true., &
                    more="thickness units are consistent with the depth units")
  call test_fixture_end(fx)
end subroutine test_rescaling

!> A diagnostic requested by the driver is registered with a positive id, and one that is not
!! requested is not registered
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: field(:,:) ! A field to post [arbitrary]
  integer :: id, id_other ! Diagnostic ids

  call test_fixture_init(fx, "diagnostics")
  allocate(field(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1.0)
  id = register_diag_field('ocean_model', 'fixture_test_field', fx%diag%axesT1, fx%Time, &
                           'A field requested by the test driver', 'nondim')
  call check(error, id > 0, more="a requested diagnostic has a positive id")
  if (id > 0) call post_data(id, field, fx%diag)
  id_other = register_diag_field('ocean_model', 'fixture_unrequested_field', fx%diag%axesT1, fx%Time, &
                                 'A field that is not requested', 'nondim')
  call check(error, id_other <= 0, more="a diagnostic that is not requested has no positive id")
  call test_fixture_end(fx)
end subroutine test_diagnostics

!> restore_shared_grid gives back every field that it restores, from the copy that save_shared_grid took, and
!! set_test_fplane sets a constant Coriolis parameter and its square.  Every restored field is changed, and the grids
!! are restored and compared with a second copy that was taken at the same time.
subroutine test_save_restore(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: copy1, copy2 ! Two copies of the grids
  real, pointer :: mask_ptr(:,:) ! The land mask of the grid before the changes [nondim]
  real :: f ! A Coriolis parameter [T-1 ~> s-1]

  call test_fixture_init(fx, "save_restore")
  mask_ptr => fx%G%mask2dT
  call save_shared_grid(fx, copy1)
  call save_shared_grid(fx, copy2)

  f = 1.0e-4 * fx%US%T_to_s
  call set_test_fplane(fx, f)
  call check(error, all(fx%G%CoriolisBu(:,:) == f), .true., more="set_test_fplane sets CoriolisBu everywhere")
  call check(error, all(fx%G%Coriolis2Bu(:,:) == f**2), .true., more="set_test_fplane sets Coriolis2Bu everywhere")

  ! Change every field that restore_shared_grid restores.
  fx%G%mask2dT(:,:) = 1.0 - fx%G%mask2dT(:,:) ; fx%G%mask2dCu(:,:) = 1.0 - fx%G%mask2dCu(:,:)
  fx%G%mask2dCv(:,:) = 1.0 - fx%G%mask2dCv(:,:) ; fx%G%mask2dBu(:,:) = 1.0 - fx%G%mask2dBu(:,:)
  fx%G%OBCmaskCu(:,:) = 1.0 - fx%G%OBCmaskCu(:,:) ; fx%G%OBCmaskCv(:,:) = 1.0 - fx%G%OBCmaskCv(:,:)
  fx%G%IdxCu_OBCmask(:,:) = 2.0*fx%G%IdxCu_OBCmask(:,:) + 1.0
  fx%G%IdyCv_OBCmask(:,:) = 2.0*fx%G%IdyCv_OBCmask(:,:) + 1.0
  fx%G%dxT(:,:) = 2.0*fx%G%dxT(:,:) + 1.0 ; fx%G%IdxT(:,:) = 2.0*fx%G%IdxT(:,:) + 1.0
  fx%G%dyT(:,:) = 2.0*fx%G%dyT(:,:) + 1.0 ; fx%G%IdyT(:,:) = 2.0*fx%G%IdyT(:,:) + 1.0
  fx%G%dxCu(:,:) = 2.0*fx%G%dxCu(:,:) + 1.0 ; fx%G%IdxCu(:,:) = 2.0*fx%G%IdxCu(:,:) + 1.0
  fx%G%dyCu(:,:) = 2.0*fx%G%dyCu(:,:) + 1.0 ; fx%G%IdyCu(:,:) = 2.0*fx%G%IdyCu(:,:) + 1.0
  fx%G%dxCv(:,:) = 2.0*fx%G%dxCv(:,:) + 1.0 ; fx%G%IdxCv(:,:) = 2.0*fx%G%IdxCv(:,:) + 1.0
  fx%G%dyCv(:,:) = 2.0*fx%G%dyCv(:,:) + 1.0 ; fx%G%IdyCv(:,:) = 2.0*fx%G%IdyCv(:,:) + 1.0
  fx%G%dxBu(:,:) = 2.0*fx%G%dxBu(:,:) + 1.0 ; fx%G%IdxBu(:,:) = 2.0*fx%G%IdxBu(:,:) + 1.0
  fx%G%dyBu(:,:) = 2.0*fx%G%dyBu(:,:) + 1.0 ; fx%G%IdyBu(:,:) = 2.0*fx%G%IdyBu(:,:) + 1.0
  fx%G%dy_Cu(:,:) = 2.0*fx%G%dy_Cu(:,:) + 1.0 ; fx%G%dx_Cv(:,:) = 2.0*fx%G%dx_Cv(:,:) + 1.0
  fx%G%areaT(:,:) = 2.0*fx%G%areaT(:,:) + 1.0 ; fx%G%IareaT(:,:) = 2.0*fx%G%IareaT(:,:) + 1.0
  fx%G%areaCu(:,:) = 2.0*fx%G%areaCu(:,:) + 1.0 ; fx%G%IareaCu(:,:) = 2.0*fx%G%IareaCu(:,:) + 1.0
  fx%G%areaCv(:,:) = 2.0*fx%G%areaCv(:,:) + 1.0 ; fx%G%IareaCv(:,:) = 2.0*fx%G%IareaCv(:,:) + 1.0
  fx%G%areaBu(:,:) = 2.0*fx%G%areaBu(:,:) + 1.0 ; fx%G%IareaBu(:,:) = 2.0*fx%G%IareaBu(:,:) + 1.0
  fx%G%areaT_global = 2.0*fx%G%areaT_global + 1.0 ; fx%G%IareaT_global = 2.0*fx%G%IareaT_global + 1.0
  fx%G%bathyT(:,:) = 2.0*fx%G%bathyT(:,:) + 1.0 ; fx%G%meanSL(:,:) = 2.0*fx%G%meanSL(:,:) + 1.0
  fx%G%porous_DminU(:,:) = fx%G%porous_DminU(:,:) + 1.0 ; fx%G%porous_DminV(:,:) = fx%G%porous_DminV(:,:) + 1.0
  fx%G%porous_DmaxU(:,:) = fx%G%porous_DmaxU(:,:) + 1.0 ; fx%G%porous_DmaxV(:,:) = fx%G%porous_DmaxV(:,:) + 1.0
  fx%G%porous_DavgU(:,:) = fx%G%porous_DavgU(:,:) + 1.0 ; fx%G%porous_DavgV(:,:) = fx%G%porous_DavgV(:,:) + 1.0
  fx%G%df_dx(:,:) = fx%G%df_dx(:,:) + 1.0 ; fx%G%df_dy(:,:) = fx%G%df_dy(:,:) + 1.0
  fx%G%sin_rot(:,:) = fx%G%sin_rot(:,:) + 0.5 ; fx%G%cos_rot(:,:) = fx%G%cos_rot(:,:) - 0.5
  fx%G%geoLonT(:,:) = fx%G%geoLonT(:,:) + 1.0 ; fx%G%geoLatT(:,:) = fx%G%geoLatT(:,:) + 1.0
  fx%G%geoLonCu(:,:) = fx%G%geoLonCu(:,:) + 1.0 ; fx%G%geoLatCu(:,:) = fx%G%geoLatCu(:,:) + 1.0
  fx%G%geoLonCv(:,:) = fx%G%geoLonCv(:,:) + 1.0 ; fx%G%geoLatCv(:,:) = fx%G%geoLatCv(:,:) + 1.0
  fx%G%geoLonBu(:,:) = fx%G%geoLonBu(:,:) + 1.0 ; fx%G%geoLatBu(:,:) = fx%G%geoLatBu(:,:) + 1.0
  fx%G%first_direction = fx%G%first_direction + 1 ; fx%G%nonblocking_updates = .not.fx%G%nonblocking_updates
  fx%G%max_depth = 2.0*fx%G%max_depth ; fx%G%Z_ref = fx%G%Z_ref + 1.0
  fx%G%south_lat = fx%G%south_lat + 1.0 ; fx%G%len_lat = fx%G%len_lat + 1.0
  fx%G%west_lon = fx%G%west_lon + 1.0 ; fx%G%len_lon = fx%G%len_lon + 1.0
  fx%G%Rad_Earth_L = 2.0*fx%G%Rad_Earth_L ; fx%G%grid_unit_to_L = 2.0*fx%G%grid_unit_to_L + 1.0
  fx%GV%Rlay(:) = fx%GV%Rlay(:) + 1.0 ; fx%GV%g_prime(:) = 2.0*fx%GV%g_prime(:)
  fx%GV%Boussinesq = .not.fx%GV%Boussinesq ; fx%GV%Angstrom_H = 2.0*fx%GV%Angstrom_H
  fx%GV%H_to_Z = 2.0*fx%GV%H_to_Z ; fx%GV%max_depth = 2.0*fx%GV%max_depth

  call restore_shared_grid(fx, copy1)
  call check(error, allocated(copy1%G) .or. allocated(copy1%GV), .false., more="the copy is released")
  call check(error, associated(mask_ptr, fx%G%mask2dT), .true., &
             more="the arrays that the diagnostic masks point into keep their addresses")
  call check(error, associated(fx%diag%mask2dT, fx%G%mask2dT), .true., &
             more="the diagnostic land mask still points into the grid")

  call check(error, same(fx%G%mask2dT, copy2%G%mask2dT), more="mask2dT is restored")
  call check(error, same(fx%G%mask2dCu, copy2%G%mask2dCu), more="mask2dCu is restored")
  call check(error, same(fx%G%mask2dCv, copy2%G%mask2dCv), more="mask2dCv is restored")
  call check(error, same(fx%G%mask2dBu, copy2%G%mask2dBu), more="mask2dBu is restored")
  call check(error, same(fx%G%OBCmaskCu, copy2%G%OBCmaskCu), more="OBCmaskCu is restored")
  call check(error, same(fx%G%OBCmaskCv, copy2%G%OBCmaskCv), more="OBCmaskCv is restored")
  call check(error, same(fx%G%IdxCu_OBCmask, copy2%G%IdxCu_OBCmask), more="IdxCu_OBCmask is restored")
  call check(error, same(fx%G%IdyCv_OBCmask, copy2%G%IdyCv_OBCmask), more="IdyCv_OBCmask is restored")
  call check(error, same(fx%G%dxT, copy2%G%dxT), more="dxT is restored")
  call check(error, same(fx%G%IdxT, copy2%G%IdxT), more="IdxT is restored")
  call check(error, same(fx%G%dyT, copy2%G%dyT), more="dyT is restored")
  call check(error, same(fx%G%IdyT, copy2%G%IdyT), more="IdyT is restored")
  call check(error, same(fx%G%dxCu, copy2%G%dxCu), more="dxCu is restored")
  call check(error, same(fx%G%IdxCu, copy2%G%IdxCu), more="IdxCu is restored")
  call check(error, same(fx%G%dyCu, copy2%G%dyCu), more="dyCu is restored")
  call check(error, same(fx%G%IdyCu, copy2%G%IdyCu), more="IdyCu is restored")
  call check(error, same(fx%G%dxCv, copy2%G%dxCv), more="dxCv is restored")
  call check(error, same(fx%G%IdxCv, copy2%G%IdxCv), more="IdxCv is restored")
  call check(error, same(fx%G%dyCv, copy2%G%dyCv), more="dyCv is restored")
  call check(error, same(fx%G%IdyCv, copy2%G%IdyCv), more="IdyCv is restored")
  call check(error, same(fx%G%dxBu, copy2%G%dxBu), more="dxBu is restored")
  call check(error, same(fx%G%IdxBu, copy2%G%IdxBu), more="IdxBu is restored")
  call check(error, same(fx%G%dyBu, copy2%G%dyBu), more="dyBu is restored")
  call check(error, same(fx%G%IdyBu, copy2%G%IdyBu), more="IdyBu is restored")
  call check(error, same(fx%G%dy_Cu, copy2%G%dy_Cu), more="dy_Cu is restored")
  call check(error, same(fx%G%dx_Cv, copy2%G%dx_Cv), more="dx_Cv is restored")
  call check(error, same(fx%G%areaT, copy2%G%areaT), more="areaT is restored")
  call check(error, same(fx%G%IareaT, copy2%G%IareaT), more="IareaT is restored")
  call check(error, same(fx%G%areaCu, copy2%G%areaCu), more="areaCu is restored")
  call check(error, same(fx%G%IareaCu, copy2%G%IareaCu), more="IareaCu is restored")
  call check(error, same(fx%G%areaCv, copy2%G%areaCv), more="areaCv is restored")
  call check(error, same(fx%G%IareaCv, copy2%G%IareaCv), more="IareaCv is restored")
  call check(error, same(fx%G%areaBu, copy2%G%areaBu), more="areaBu is restored")
  call check(error, same(fx%G%IareaBu, copy2%G%IareaBu), more="IareaBu is restored")
  call check(error, (fx%G%areaT_global == copy2%G%areaT_global) .and. &
             (fx%G%IareaT_global == copy2%G%IareaT_global), .true., more="the global areas are restored")
  call check(error, same(fx%G%bathyT, copy2%G%bathyT), more="bathyT is restored")
  call check(error, same(fx%G%meanSL, copy2%G%meanSL), more="meanSL is restored")
  call check(error, same(fx%G%porous_DminU, copy2%G%porous_DminU), more="porous_DminU is restored")
  call check(error, same(fx%G%porous_DminV, copy2%G%porous_DminV), more="porous_DminV is restored")
  call check(error, same(fx%G%porous_DmaxU, copy2%G%porous_DmaxU), more="porous_DmaxU is restored")
  call check(error, same(fx%G%porous_DmaxV, copy2%G%porous_DmaxV), more="porous_DmaxV is restored")
  call check(error, same(fx%G%porous_DavgU, copy2%G%porous_DavgU), more="porous_DavgU is restored")
  call check(error, same(fx%G%porous_DavgV, copy2%G%porous_DavgV), more="porous_DavgV is restored")
  call check(error, same(fx%G%CoriolisBu, copy2%G%CoriolisBu), more="CoriolisBu is restored")
  call check(error, same(fx%G%Coriolis2Bu, copy2%G%Coriolis2Bu), more="Coriolis2Bu is restored")
  call check(error, same(fx%G%df_dx, copy2%G%df_dx), more="df_dx is restored")
  call check(error, same(fx%G%df_dy, copy2%G%df_dy), more="df_dy is restored")
  call check(error, same(fx%G%sin_rot, copy2%G%sin_rot), more="sin_rot is restored")
  call check(error, same(fx%G%cos_rot, copy2%G%cos_rot), more="cos_rot is restored")
  call check(error, same(fx%G%geoLonT, copy2%G%geoLonT), more="geoLonT is restored")
  call check(error, same(fx%G%geoLatT, copy2%G%geoLatT), more="geoLatT is restored")
  call check(error, same(fx%G%geoLonCu, copy2%G%geoLonCu), more="geoLonCu is restored")
  call check(error, same(fx%G%geoLatCu, copy2%G%geoLatCu), more="geoLatCu is restored")
  call check(error, same(fx%G%geoLonCv, copy2%G%geoLonCv), more="geoLonCv is restored")
  call check(error, same(fx%G%geoLatCv, copy2%G%geoLatCv), more="geoLatCv is restored")
  call check(error, same(fx%G%geoLonBu, copy2%G%geoLonBu), more="geoLonBu is restored")
  call check(error, same(fx%G%geoLatBu, copy2%G%geoLatBu), more="geoLatBu is restored")
  call check(error, fx%G%first_direction, copy2%G%first_direction, more="first_direction is restored")
  call check(error, fx%G%nonblocking_updates .eqv. copy2%G%nonblocking_updates, .true., &
             more="nonblocking_updates is restored")
  call check(error, (fx%G%max_depth == copy2%G%max_depth) .and. (fx%G%Z_ref == copy2%G%Z_ref), .true., &
             more="max_depth and Z_ref are restored")
  call check(error, (fx%G%south_lat == copy2%G%south_lat) .and. (fx%G%len_lat == copy2%G%len_lat) .and. &
             (fx%G%west_lon == copy2%G%west_lon) .and. (fx%G%len_lon == copy2%G%len_lon), .true., &
             more="the extents of the grid are restored")
  call check(error, (fx%G%Rad_Earth_L == copy2%G%Rad_Earth_L) .and. &
             (fx%G%grid_unit_to_L == copy2%G%grid_unit_to_L), .true., &
             more="Rad_Earth_L and grid_unit_to_L are restored")
  call check(error, all(fx%GV%Rlay(:) == copy2%GV%Rlay(:)) .and. all(fx%GV%g_prime(:) == copy2%GV%g_prime(:)), &
             .true., more="the layer densities and reduced gravities are restored")
  call check(error, (fx%GV%Boussinesq .eqv. copy2%GV%Boussinesq) .and. (fx%GV%Angstrom_H == copy2%GV%Angstrom_H) &
             .and. (fx%GV%H_to_Z == copy2%GV%H_to_Z) .and. (fx%GV%max_depth == copy2%GV%max_depth), .true., &
             more="the scalars of the vertical grid are restored")
  ! The second copy is released by restoring it, which changes nothing.
  call restore_shared_grid(fx, copy2)
  call test_fixture_end(fx)
end subroutine test_save_restore

!> Return true if two arrays are the same in every element
logical function same(a, b)
  real, intent(in) :: a(:,:) !< The first array [arbitrary]
  real, intent(in) :: b(:,:) !< The second array [arbitrary]
  same = all(a == b)
end function same

!> Without rescaling, every dimension has a scaling factor of 1.
subroutine test_no_scaling(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup

  call test_fixture_init(fx, "no_scaling")
  call check(error, all([fx%US%Z_to_m, fx%US%L_to_m, fx%US%T_to_s, fx%GV%H_to_m, fx%US%R_to_kg_m3, &
                         fx%US%Q_to_J_kg, fx%US%C_to_degC, fx%US%S_to_ppt] == 1.0), more="no dimension is rescaled")
  call test_fixture_end(fx)
end subroutine test_no_scaling

!> With the standard rescaling, each dimension is rescaled by the power of 2 in standard_rescaling in
!! MOM_test_fixture.F90.  These numbers have to follow that list.
subroutine test_standard_scaling(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup

  call test_fixture_init(fx, "standard_scaling")
  call check_real(error, fx%US%Z_to_m, 2.0**11, more="Z rescaling")
  call check_real(error, fx%US%L_to_m, 2.0**(-7), more="L rescaling")
  call check_real(error, fx%US%T_to_s, 2.0**5, more="T rescaling")
  call check(error, fx%GV%Boussinesq, .true., more="the thickness rescaling is checked in the Boussinesq equations")
  call check_real(error, fx%GV%H_to_m, 2.0**(-3), more="H rescaling")
  call check_real(error, fx%US%R_to_kg_m3, 2.0**7, more="R rescaling")
  call check_real(error, fx%US%Q_to_J_kg, 2.0**3, more="Q rescaling")
  call check_real(error, fx%US%C_to_degC, 2.0**2, more="C rescaling")
  call check_real(error, fx%US%S_to_ppt, 2.0**(-4), more="S rescaling")
  call test_fixture_end(fx)
end subroutine test_standard_scaling

end module MOM_test_fixture_tests
