! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the initialization of tracers from depth-space files, in MOM_tracer_Z_init: reading the vertical
!! coordinate of a file, mapping a depth-space profile onto the model layers, and finding the temperatures and
!! salinities that give layers their target densities.
!!
!! The tests use the shared grid of the test fixture (flat 4 x 3 x 5 Cartesian, 1000 m deep) with layers that are
!! each 200 m thick, and small netCDF files that the tests write on the model's horizontal grid.  The expected
!! values come from hand calculations: profiles that are linear in depth are mapped exactly by the interpolation
!! between cell centers, whole input cells that fill a layer are averaged with the weights of their thicknesses, and
!! the partial cells at the top of the data and the slopes within cells are worked through from the definitions of
!! the weights and of the limited slope.  All comparisons are in MKS units, so that a run with dimensional
!! rescaling tests the consistency of the units.
!!
!! The tests with interface values ("edges") avoid layers that extend past both ends of the data and layers whose
!! bottom is inside the deepest data cell (or they have the same value as the deepest cell there), so they pass
!! whether or not the known problems #61 and #62 in tracer_Z_init are fixed, and do not pin them.
!!
!! Tests in collect_known_bug_tests check the intended behavior where the code has known bugs, so they fail on
!! purpose until the bugs are fixed: #340 (tracer_z_init_array drops the slope in a layer that starts in
!! the cell where the previous layer ended), #341 (tracer_z_init_array gives 0 to a layer whose top is
!! at the bottom of the valid data) and #342 (tracer_Z_init uses the missing values of a file as data
!! unless missing_val is passed).  The test driver test_MOM_tracer_Z_init_known_bugs runs them.
module MOM_tracer_Z_init_tests

use MOM_EOS, only : EOS_type, EOS_init, calculate_density
use MOM_init_test_files, only : write_lonlatz_file
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_tracer_Z_init, only : tracer_Z_init, read_Z_edges, tracer_Z_init_array, determine_temperature
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_tests, collect_known_bug_tests

real, parameter :: missing = -1.0e20 !< The missing value in the files [conc]
real, parameter :: lon(4) = [1., 2., 3., 4.] !< The longitudes of the columns of the files [degrees_E]
real, parameter :: lat(3) = [1., 2., 3.] !< The latitudes of the rows of the files [degrees_N]
character(len=60), parameter :: eos_lines(4) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8'] !< The parameters of the linear equation of state

contains

!> Collect the tests of the initialization of tracers from depth-space files
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("read_Z_edges without interface values", test_edges_centers), &
    new_unittest("read_Z_edges with interface values and signs", test_edges_interfaces), &
    new_unittest("tracer_Z_init interpolates between level centers", test_init_centers), &
    new_unittest("tracer_Z_init averages cells that fill layers", test_init_edges_whole), &
    new_unittest("tracer_Z_init with a partial cell at the top", test_init_edges_partial), &
    new_unittest("tracer_Z_init of a uniform profile", test_init_uniform), &
    new_unittest("tracer_Z_init between level centers that start below the surface", test_init_centers_partial), &
    new_unittest("tracer_Z_init with data, depths and thicknesses that differ between columns", test_init_columns), &
    new_unittest("tracer_Z_init with layers that cut uneven cells and z* dilation", test_init_cut_cells), &
    new_unittest("tracer_Z_init uses the limited slope within a cell", test_init_limited_slope), &
    new_unittest("tracer_Z_init fills missing levels between level centers", test_init_centers_missing), &
    new_unittest("tracer_Z_init_array maps columns onto layers", test_init_array), &
    new_unittest("tracer_Z_init_array handles missing levels and land", test_init_array_special), &
    new_unittest("tracer_Z_init_array with layers above the data, over three cells and vanished", &
                 test_init_array_layers), &
    new_unittest("determine_temperature fits the layer densities", test_determine_temperature), &
    new_unittest("determine_temperature fits T and S together", test_determine_together), &
    new_unittest("determine_temperature limits the changes in one iteration", test_determine_one_iteration), &
    new_unittest("determine_temperature keeps T and S within their limits", test_determine_limits), &
    new_unittest("determine_temperature fits densities at the reference pressure", test_determine_pressure) &
    ]
end subroutine collect_tests

!> Collect the tests that check the intended behavior where the code has known bugs, which fail on purpose until
!! the bugs are fixed
subroutine collect_known_bug_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("tracer_z_init_array keeps the slope of a cell that the previous layer cut (#340)", &
                 test_bug_array_slope), &
    new_unittest("tracer_z_init_array with a layer that starts at the bottom of the data (#341)", &
                 test_bug_array_bottom), &
    new_unittest("tracer_Z_init fills the missing values of the file (#342)", test_bug_missing) &
    ]
end subroutine collect_known_bug_tests

!> Allocate a thickness array in which each layer is 200 m thick, in the units of the model
subroutine uniform_h(fx, h, dz_m)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  real, allocatable, intent(out) :: h(:,:,:) !< The layer thicknesses [H ~> m or kg m-2]
  real, intent(in) :: dz_m !< The thickness of each layer [m]

  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=dz_m * fx%GV%m_to_H)
end subroutine uniform_h

!> A file in which the vertical axis has no interface values gives the depths of the data levels with the signs of
!! heights, converted to the units of the model, and the missing value of the variable
subroutine test_edges_centers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: z_edges(:) ! The heights of the data levels [Z ~> m]
  real :: data(2,2,3,1) ! The data in the file [conc]
  real :: miss ! The missing value that was found [conc]
  integer :: nz_out ! The number of levels in the file
  logical :: has_edges, use_missing ! True if the file has interface values, and if a missing value was found

  call test_fixture_init(fx, "z_edges_centers")
  data(:,:,:,:) = 1.0
  call write_lonlatz_file("z_edges_centers.nc", [1., 2.], [1., 2.], [0., 10., 30.], [character(len=8) :: "tr"], &
                          data, missing)
  use_missing = .false. ; miss = 0.0
  call read_Z_edges("z_edges_centers.nc", "tr", z_edges, nz_out, has_edges, use_missing, miss, &
                    scale=fx%US%m_to_Z, missing_scale=2.0)
  call check(error, nz_out, 3, more="number of levels in the file")
  call check(error, has_edges, .false., more="the file has no interface values")
  call check(error, size(z_edges), 3, more="the levels are the centers, so there is no extra value")
  call check_real_array(error, z_edges * fx%US%Z_to_m, [0., -10., -30.], thr=1.0e-12, &
                        more="depths that are positive down become heights that decrease")
  call check(error, use_missing, .true., more="the missing value attribute of the variable is found")
  call check_real(error, miss, 2.0*missing, rel=.true., thr=1.0e-12, more="the missing value is scaled")

  ! If the caller supplies the missing value, it is kept
  use_missing = .true. ; miss = 5.0
  call read_Z_edges("z_edges_centers.nc", "tr", z_edges, nz_out, has_edges, use_missing, miss, &
                    scale=fx%US%m_to_Z, missing_scale=2.0)
  call check_real(error, miss, 5.0, more="a supplied missing value is not replaced")
  call test_fixture_end(fx)
end subroutine test_edges_centers

!> A depth axis with an "edges" attribute gives one more value than there are levels, and the sign is chosen so that
!! the heights decrease whether the file gives depths that are positive down or heights.  The warning for a depth axis
!! that is not monotonic is not tested, as its text includes a string that is never set (#343).
subroutine test_edges_interfaces(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: z_edges(:) ! The heights of the interfaces of the data cells [Z ~> m]
  real :: data(2,2,2,1) ! The data in the file [conc]
  real :: miss ! The missing value that was found [conc]
  integer :: nz_out ! The number of levels in the file
  logical :: has_edges, use_missing ! True if the file has interface values, and if a missing value was found

  call test_fixture_init(fx, "z_edges_interfaces")
  data(:,:,:,:) = 1.0
  call write_lonlatz_file("z_edges_down.nc", [1., 2.], [1., 2.], [5., 20.], [character(len=8) :: "tr"], &
                          data, missing, z_edges=[0., 10., 30.])
  use_missing = .false. ; miss = 0.0
  call read_Z_edges("z_edges_down.nc", "tr", z_edges, nz_out, has_edges, use_missing, miss, &
                    scale=1.0, missing_scale=1.0)
  call check(error, nz_out, 2, more="number of levels in the file with interfaces")
  call check(error, has_edges, .true., more="the file has interface values")
  call check(error, size(z_edges), 3, more="one more interface than levels")
  call check_real_array(error, z_edges, [0., -10., -30.], thr=1.0e-12, &
                        more="interface depths that are positive down are negated")

  ! Interfaces that are already heights that decrease are not changed.
  call write_lonlatz_file("z_edges_up.nc", [1., 2.], [1., 2.], [-5., -20.], [character(len=8) :: "tr"], &
                          data, missing, z_edges=[0., -10., -30.])
  use_missing = .false. ; miss = 0.0
  call read_Z_edges("z_edges_up.nc", "tr", z_edges, nz_out, has_edges, use_missing, miss, &
                    scale=1.0, missing_scale=1.0)
  call check_real_array(error, z_edges, [0., -10., -30.], thr=1.0e-12, &
                        more="interface heights that decrease are kept")
  call test_fixture_end(fx)
end subroutine test_edges_interfaces

!> Write a file on the horizontal grid of the model with the given depths of levels and data that depend only on level
subroutine write_profile_on_grid(filename, z, v, z_edges, v2)
  character(len=*), intent(in) :: filename !< The name of the file
  real,             intent(in) :: z(:) !< The depths of the levels, positive down [m]
  real,             intent(in) :: v(:) !< The values of the variable "tr" at the levels [conc]
  real, optional,   intent(in) :: z_edges(:) !< The depths of the interfaces of the levels [m]
  real, optional,   intent(in) :: v2(:) !< The values of a second variable "tr2" at the levels, which are
                                          !! scaled by the east-west index of the column [conc]
  ! Local variables
  real :: data(4,3,size(z),2) ! The data in the file [conc]
  integer :: i, k ! Loop indices

  do k=1,size(z) ; do i=1,4
    data(i,:,k,1) = v(k)
    data(i,:,k,2) = v(k)
    if (present(v2)) data(i,:,k,2) = v2(k) * real(i)
  enddo ; enddo
  call write_lonlatz_file(filename, lon, lat, z, [character(len=8) :: "tr", "tr2"], data, missing, z_edges=z_edges)
end subroutine write_profile_on_grid

!> A profile that is linear in depth, given at the depths of cell centers, is reproduced exactly at the mid-depths of
!! the layers.  A column whose thicknesses are 80% of the depth is dilated to the full depth first, so it gives the
!! same values.  Land points take the land value, and the output is scaled.
subroutine test_init_centers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: tr(:,:,:) ! The initialized tracer [conc]
  real :: z(6) ! The depths of the levels in the file [m]
  real :: expect(5) ! The expected values of the layers [conc]
  real :: mask_save ! The land mask that is replaced during the test [nondim]
  integer :: i, j, k, is, ie, js, je
  logical :: ok ! True if the initialization worked

  call test_fixture_init(fx, "init_centers")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  z = [0., 250., 500., 750., 1000., 1250.]
  call write_profile_on_grid("init_centers.nc", z, 20.0 - 0.01*z)
  call uniform_h(fx, h, 200.0)
  allocate(tr(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=-7.0)
  ! The mean over the layer k of a linear profile is its value at the mid-depth of the layer, 200k-100 m.
  expect = [(20.0 - 0.01*(200.0*real(k) - 100.0), k=1,5)]

  ok = tracer_Z_init(tr, h, "init_centers.nc", "tr", fx%G, fx%GV, fx%US)
  call check(error, ok, .true., more="initialization from a file with level centers succeeds")
  do j=js,je ; do i=is,ie
    call check_real_array(error, tr(i,j,:), expect, thr=1.0e-10, more="linear profile at layer mid-depths")
  enddo ; enddo

  ! The output scale factor multiplies the values that are read.
  ok = tracer_Z_init(tr, h, "init_centers.nc", "tr", fx%G, fx%GV, fx%US, scale=2.0)
  call check_real_array(error, tr(is,js,:), 2.0*expect, thr=1.0e-10, more="scaled linear profile")

  ! Thicknesses that sum to 800 m in a column over a 1000 m depth are dilated to z* heights
  h(is+1,js+1,:) = 160.0 * fx%GV%m_to_H
  ok = tracer_Z_init(tr, h, "init_centers.nc", "tr", fx%G, fx%GV, fx%US)
  call check_real_array(error, tr(is+1,js+1,:), expect, thr=1.0e-10, more="thin column is dilated to the depth")

  ! A land point is filled with the land value, even if the data there is missing.
  mask_save = fx%G%mask2dT(is,js)
  fx%G%mask2dT(is,js) = 0.0
  ok = tracer_Z_init(tr, h, "init_centers.nc", "tr", fx%G, fx%GV, fx%US, missing_val=missing, land_val=99.0)
  call check_real_array(error, tr(is,js,:), [99., 99., 99., 99., 99.], thr=0.0, more="land point takes land_val")
  call check_real_array(error, tr(is+1,js,:), expect, thr=1.0e-10, more="ocean point next to land is unaffected")
  fx%G%mask2dT(is,js) = mask_save
  call test_fixture_end(fx)
end subroutine test_init_centers

!> If the data cells have interface values and fill whole layers, the layer values are the averages of the cells,
!! weighted by their thicknesses.  A level that is missing takes the value of the level above it.
subroutine test_init_edges_whole(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: tr(:,:,:) ! The initialized tracer [conc]
  real :: z(12), ze(13) ! The depths of the centers and interfaces of the data cells [m]
  real :: v(12) ! The data values at the levels [conc]
  real :: expect(5) ! The expected values of the layers [conc]
  integer :: i, j, k, is, ie, js, je
  logical :: ok ! True if the initialization worked

  call test_fixture_init(fx, "init_edges_whole")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  ze = [(100.0*real(k), k=0,12)]
  z = [(100.0*real(k) - 50.0, k=1,12)]
  v = [(real(k)**2, k=1,12)]
  call write_profile_on_grid("init_edges_whole.nc", z, v, z_edges=ze)
  call uniform_h(fx, h, 200.0)
  allocate(tr(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=-7.0)
  ! Layer k contains the data cells 2k-1 and 2k, which are each half of it, and the slopes in a whole cell cancel.
  expect = [(0.5*(v(2*k-1) + v(2*k)), k=1,5)]

  ok = tracer_Z_init(tr, h, "init_edges_whole.nc", "tr", fx%G, fx%GV, fx%US)
  call check(error, ok, .true., more="initialization from a file with interface values succeeds")
  do j=js,je ; do i=is,ie
    call check_real_array(error, tr(i,j,:), expect, thr=1.0e-10, more="mean of whole data cells in each layer")
  enddo ; enddo

  ! Where layers of different thicknesses coincide with data cells, the data are recovered.
  h(is,js,:) = [100., 100., 300., 200., 300.] * fx%GV%m_to_H
  ok = tracer_Z_init(tr, h, "init_edges_whole.nc", "tr", fx%G, fx%GV, fx%US)
  call check_real_array(error, tr(is,js,:), [v(1), v(2), (v(3)+v(4)+v(5))/3., (v(6)+v(7))/2., &
                        (v(8)+v(9)+v(10))/3.], thr=1.0e-10, more="layers of unequal thickness that fill data cells")

  ! A missing value below the surface is replaced by the value of the level above.  Level 10 is in layer 5.
  v(10) = missing
  call write_profile_on_grid("init_edges_missing.nc", z, v, z_edges=ze)
  ok = tracer_Z_init(tr, h, "init_edges_missing.nc", "tr", fx%G, fx%GV, fx%US, missing_val=missing)
  call check_real_array(error, tr(is+1,js,:), [expect(1:4), 0.5*(81.0 + 81.0)], thr=1.0e-10, &
                        more="a missing level takes the value above it")
  call test_fixture_end(fx)
end subroutine test_init_edges_whole

!> If the data start 50 m below the surface, the layer that includes the surface has the topmost value in its top
!! 50 m, and the rest of it is the weighted mean of the data in the 150 m below that, including the slope in the second
!! cell.  Layers that lie below the data take the value of the lowest cell.  No layer here extends past both ends of
!! the data, and the layers whose bottoms are below the top of the deepest cell also extend below the data or above
!! it, so this test passes whether or not #61 and #62 are fixed, and does not pin them.
subroutine test_init_edges_partial(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: tr(:,:,:) ! The initialized tracer [conc]
  real :: z(3), ze(4) ! The depths of the centers and interfaces of the data cells [m]
  real :: expect1 ! The expected value of the top layer [conc]
  integer :: k
  logical :: ok ! True if the initialization worked

  call test_fixture_init(fx, "init_edges_partial")
  ! Cells of 100 m from 50 m to 350 m, with values 1, 4 and 9.
  ze = [50., 150., 250., 350.]
  z = [100., 200., 300.]
  call write_profile_on_grid("init_edges_partial.nc", z, [1., 4., 9.], z_edges=ze)
  call uniform_h(fx, h, 200.0)
  allocate(tr(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=-7.0)
  ok = tracer_Z_init(tr, h, "init_edges_partial.nc", "tr", fx%G, fx%GV, fx%US)
  call check(error, ok, .true., more="initialization from data that start below the surface succeeds")
  ! In the layer from 0 to 200 m, the data cell from 50 to 150 m (value 1) has 100 m of overlap, and the cell from
  ! 150 to 250 m (value 4) has 50 m, so the weights are 2/3 and 1/3.  The limited slope of the second cell is
  ! min(|(9-1)/2|, 2*(9-4), 2*(4-1)) = 4, and the average of the linear profile over the upper quarter of the cell
  ! (-1/2 to 0 of the cell's thickness from its center) is 4 + 4 * (-1/4) = 3, so the mean of the data in the
  ! layer is (2/3)*1 + (1/3)*3 = 5/3.  The top 50 m of the layer is above the data and has the value 1, so the
  ! layer value is (50*1 + 150*(5/3)) / 200 = 1.5.
  expect1 = 1.5
  call check_real(error, tr(fx%G%isc,fx%G%jsc,1), expect1, thr=1.0e-10, more="layer that is partly above the data")
  call check_real(error, tr(fx%G%isc,fx%G%jsc,2), 8.0, thr=1.0e-10, more="layer that extends below the data")
  ! The cells end at 350 m, so the layers that start below 400 m take the value of the last cell.
  do k=3,5
    call check_real(error, tr(fx%G%isc,fx%G%jsc,k), 9.0, thr=1.0e-10, more="layer below the data takes the last value")
  enddo

  ! Layers that are above the first interface of the data take its value, and those below the last take the last.
  call write_profile_on_grid("init_edges_above.nc", [300., 400.], [5., 6.], z_edges=[250., 350., 450.])
  ok = tracer_Z_init(tr, h, "init_edges_above.nc", "tr", fx%G, fx%GV, fx%US)
  call check_real(error, tr(fx%G%isc,fx%G%jsc,1), 5.0, thr=1.0e-10, more="layer above the data takes the first value")
  call check_real_array(error, tr(fx%G%isc,fx%G%jsc,3:5), [6.0, 6.0, 6.0], thr=1.0e-10, &
                        more="layers at and below the last cell take the last value")
  call test_fixture_end(fx)
end subroutine test_init_edges_partial


!> Without interface values the data are interpolated linearly between the level centers, with the first and last
!! values extended above and below.  Layers above the first center, across the first center and below the last
!! center are handled separately.
subroutine test_init_centers_partial(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: tr(:,:,:) ! The initialized tracer [conc]
  logical :: ok ! True if the initialization worked

  call test_fixture_init(fx, "init_centers_partial")
  ! Levels at 250, 450 and 650 m with values 1, 2 and 3, so that the profile is constant at 1 above 250 m, linear
  ! from 1 to 2 between 250 and 450 m, linear from 2 to 3 between 450 and 650 m, and constant at 3 below that.
  call write_profile_on_grid("init_centers_partial.nc", [250., 450., 650.], [1., 2., 3.])
  call uniform_h(fx, h, 200.0)
  allocate(tr(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=-7.0)
  ok = tracer_Z_init(tr, h, "init_centers_partial.nc", "tr", fx%G, fx%GV, fx%US)
  call check(error, ok, .true., more="initialization from a file with centers that start below the surface")
  ! Layer 1 (0-200 m) is above the first center.  Layer 2 (200-400 m) has 50 m at the value 1 and 150 m on the
  ! linear segment, from 1 at 250 m to 1.75 at 400 m, with a mean of 1.375.  Layer 3 (400-600 m) has 50 m from 1.75 to
  ! 2 (mean 1.875) and 150 m from 2 to 2.75 (mean 2.375).  Layer 4 (600-800 m) has 50 m from 2.75 to 3 (mean 2.875)
  ! and 150 m at 3, and layer 5 is below the last center.
  call check_real_array(error, tr(fx%G%isc,fx%G%jsc,:), [1.0, (50.0*1.0 + 150.0*1.375)/200.0, &
                        (50.0*1.875 + 150.0*2.375)/200.0, (50.0*2.875 + 150.0*3.0)/200.0, 3.0], thr=1.0e-10, &
                        more="layers that are above, across and below the data between level centers")
  call test_fixture_end(fx)
end subroutine test_init_centers_partial

!> A profile that has the same value at every level gives that value in every layer
subroutine test_init_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: tr(:,:,:) ! The initialized tracer [conc]
  logical :: ok ! True if the initialization worked

  call test_fixture_init(fx, "init_uniform")
  call write_profile_on_grid("init_uniform.nc", [10.0, 20.0], [3.5, 3.5])
  call uniform_h(fx, h, 200.0)
  allocate(tr(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=-7.0)
  ok = tracer_Z_init(tr, h, "init_uniform.nc", "tr", fx%G, fx%GV, fx%US)
  call check(error, ok, .true., more="a uniform two-level profile is read")
  call check_real_array(error, tr(fx%G%isc,fx%G%jsc,:), [3.5, 3.5, 3.5, 3.5, 3.5], thr=1.0e-10, &
                        more="a uniform profile is uniform in every layer")
  call test_fixture_end(fx)
end subroutine test_init_uniform

!> The data, the depth of the ocean and the total thickness of the layers differ between columns, and each column is
!! mapped with its own.  The variable "tr2" of the files is a profile that is linear in depth, 20 - 0.01 z, times the
!! east-west index of the column.  The depths of the columns are between 500 and 950 m, the layers of each column have
!! their own shares of the depth, and the thicknesses sum to 60% to 90% of the depth, so the layers are dilated to the
!! depth of their column and their means are the values of the profile at their dilated mid-depths.  This is done for
!! a file with level centers and for one with interface values, whose cells of 100 m start 100 m above the surface and
!! end 100 m below the deepest column, so that every layer is in cells that have neighbors on both sides and the
!! limited slopes of the cells reproduce the linear profile.
subroutine test_init_columns(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(shared_grid_copy) :: grid_copy ! A copy of the shared grid, whose depths are changed
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: tr(:,:,:) ! The initialized tracer [conc]
  real :: ze(13), zc(12) ! The depths of the interfaces and centers of the cells of the file with interface values [m]
  real :: frac(5) ! The shares of the depth of a column in each of its layers [nondim]
  real :: depth ! The depth of a column [m]
  real :: z_top ! The depth of the top of a dilated layer [m]
  real :: expect(5) ! The expected values of the layers [conc]
  character(len=32) :: files(2) ! The names of the files
  integer :: i, j, k, n, is, ie, js, je
  logical :: ok ! True if the initialization worked

  call test_fixture_init(fx, "init_columns")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  call save_shared_grid(fx, grid_copy)
  files = [character(len=32) :: "init_columns_centers.nc", "init_columns_edges.nc"]
  call write_profile_on_grid(files(1), [(250.0*real(k), k=0,5)], [(0.0, k=0,5)], &
                             v2=[(20.0 - 2.5*real(k), k=0,5)])
  ze = [(100.0*real(k) - 100.0, k=0,12)] ; zc = [(100.0*real(k) - 150.0, k=1,12)]
  call write_profile_on_grid(files(2), zc, 0.0*zc, z_edges=ze, v2=20.0 - 0.01*zc)
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(tr(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=-7.0)
  do j=js,je ; do i=is,ie
    call column_layout(i-is, j-js, depth, frac)
    fx%G%bathyT(i,j) = depth * fx%US%m_to_Z
    h(i,j,:) = ((0.6 + 0.1*real(i-is)) * depth) * frac(:) * fx%GV%m_to_H
  enddo ; enddo

  do n=1,2
    ok = tracer_Z_init(tr, h, trim(files(n)), "tr2", fx%G, fx%GV, fx%US)
    call check(error, ok, .true., more="initialization of columns that differ from "//trim(files(n)))
    do j=js,je ; do i=is,ie
      call column_layout(i-is, j-js, depth, frac)
      z_top = 0.0
      do k=1,5
        expect(k) = real(i-is+1) * (20.0 - 0.01*(z_top + 0.5*frac(k)*depth))
        z_top = z_top + frac(k)*depth
      enddo
      call check_real_array(error, tr(i,j,:), expect, thr=1.0e-9, &
                            more="a column with its own data, depth and thicknesses from "//trim(files(n)))
    enddo ; enddo
  enddo
  call restore_shared_grid(fx, grid_copy)
  call test_fixture_end(fx)
end subroutine test_init_columns

!> The depth of a column and the shares of that depth in each of its layers, which differ between columns
subroutine column_layout(ioff, joff, depth, frac)
  integer, intent(in)  :: ioff     !< The offset of the column from the first column of the computational domain
  integer, intent(in)  :: joff     !< The offset of the column from the first row of the computational domain
  real,    intent(out) :: depth    !< The depth of the column [m]
  real,    intent(out) :: frac(5)  !< The shares of the depth in each layer [nondim]

  depth = 500.0 + 100.0*real(ioff) + 50.0*real(joff)
  frac(:) = cshift([0.1, 0.3, 0.15, 0.25, 0.2], ioff + joff)
end subroutine column_layout

!> A profile that is linear in depth, 5 + 0.02 z, in cells of uneven thickness is mapped exactly onto layers of 150,
!! 70, 100, 230 and 450 m that cut the cells, as the limited slope of a cell inside a linear profile is the change of
!! the profile across the cell.  The second and third layers start in the cell where the layer above them ends, and the
!! second layer is inside that cell.  The cells start 150 m above the surface and end 100 m below the bottom, so that
!! every layer is in cells that have neighbors on both sides.  The same profile at the centers of the cells, without
!! interface values, is interpolated exactly between the centers, with whole segments between centers inside the
!! thicker layers.  A column whose thicknesses sum to 80% of the depth is dilated to the full depth first, so it has
!! the same values with both files.
subroutine test_init_cut_cells(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: tr(:,:,:) ! The initialized tracer [conc]
  real :: ze(10), zc(9) ! The depths of the interfaces and centers of the data cells [m]
  real :: dz(5) ! The thicknesses of the layers [m]
  real :: expect(5) ! The expected values of the layers [conc]
  character(len=32) :: files(2) ! The names of the files
  integer :: i, j, k, n, is, ie, js, je
  logical :: ok ! True if the initialization worked

  call test_fixture_init(fx, "init_cut_cells")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  ze = [-150., -50., 40., 130., 300., 360., 520., 800., 1010., 1100.]
  zc(:) = 0.5*(ze(1:9) + ze(2:10))
  files = [character(len=32) :: "init_cut_cells_edges.nc", "init_cut_cells_centers.nc"]
  call write_profile_on_grid(files(1), zc, 5.0 + 0.02*zc, z_edges=ze)
  call write_profile_on_grid(files(2), zc, 5.0 + 0.02*zc)
  dz = [150., 70., 100., 230., 450.]
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(tr(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=-7.0)
  do k=1,5 ; h(:,:,k) = dz(k) * fx%GV%m_to_H ; enddo
  h(is+1,js+1,:) = 0.8*dz(:) * fx%GV%m_to_H
  ! The mid-depths of the layers are 75, 185, 270, 435 and 775 m.
  expect = 5.0 + 0.02*[75., 185., 270., 435., 775.]

  do n=1,2
    ok = tracer_Z_init(tr, h, trim(files(n)), "tr", fx%G, fx%GV, fx%US)
    call check(error, ok, .true., more="initialization with layers that cut cells from "//trim(files(n)))
    do j=js,je ; do i=is,ie
      call check_real_array(error, tr(i,j,:), expect, thr=1.0e-10, &
                            more="layers that cut uneven cells of a linear profile from "//trim(files(n)))
    enddo ; enddo
    call check_real_array(error, tr(is+1,js+1,:), expect, thr=1.0e-10, &
                          more="a column with 80% of the depth is dilated, with "//trim(files(n)))
  enddo
  call test_fixture_end(fx)
end subroutine test_init_cut_cells

!> In a layer that cuts a cell, the profile in the cell has the limited slope of a piecewise linear reconstruction.
!! The data are in three cells, from 0 to 500 m, 500 to 600 m and 600 to 1000 m, so the distances between the center
!! of the middle cell and those of the cells above and below are d1 = 300 m and d2 = 250 m, and the slope of the
!! middle cell before it is limited is (d1**2 * (v3-v2) + d2**2 * (v2-v1)) * 100 m / (d1 * d2 * (d1 + d2)), which is
!! (36*(v3-v2) + 25*(v2-v1)) / 165.  It is limited to twice the differences to the largest and smallest of the three
!! values.  The profiles 0, 1, 10; 0, 9, 10 and 10, 9, 0 give 349/165, limited to 2 by the difference below the
!! middle value; 261/165 = 87/55, which is not limited; and -349/165, limited to -2 by the difference above it.  The
!! layers of 50 m that cut the middle cell in halves have the value of the cell minus and plus a quarter of the slope,
!! and the other layers take the values of the first and last cells, which have no slope.  The layers below 600 m have
!! their bottoms in the deepest cell (#62), but they have its value either way.
subroutine test_init_limited_slope(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: tr(:,:,:) ! The initialized tracer [conc]
  real :: prof(3,3) ! The values of the three cells in each of the profiles [conc]
  real :: slope(3) ! The expected limited slopes of the middle cell for each profile [conc]
  character(len=20) :: filename ! The name of a file
  integer :: k, n
  logical :: ok ! True if the initialization worked

  call test_fixture_init(fx, "init_limited_slope")
  prof = reshape([0., 1., 10., 0., 9., 10., 10., 9., 0.], [3,3])
  slope = [2.0, 87.0/55.0, -2.0]
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(tr(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=-7.0)
  h(:,:,1) = 500.0 * fx%GV%m_to_H ; h(:,:,2) = 50.0 * fx%GV%m_to_H ; h(:,:,3) = 50.0 * fx%GV%m_to_H
  h(:,:,4) = 200.0 * fx%GV%m_to_H ; h(:,:,5) = 200.0 * fx%GV%m_to_H
  do n=1,3
    write(filename, '("init_slope_",I0,".nc")') n
    call write_profile_on_grid(trim(filename), [250., 550., 800.], prof(:,n), z_edges=[0., 500., 600., 1000.])
    ok = tracer_Z_init(tr, h, trim(filename), "tr", fx%G, fx%GV, fx%US)
    call check(error, ok, .true., more="initialization from three cells in "//trim(filename))
    call check_real_array(error, tr(fx%G%isc,fx%G%jsc,:), [prof(1,n), prof(2,n) - 0.25*slope(n), &
                          prof(2,n) + 0.25*slope(n), (prof(3,n), k=4,5)], thr=1.0e-10, &
                          more="halves of a cell with the limited slope, from "//trim(filename))
  enddo
  call test_fixture_end(fx)
end subroutine test_init_limited_slope

!> A missing value below the surface in a file with level centers takes the value of the level above.  The levels at
!! 50, 300, 500, 700 and 900 m have the values 1, 2, 3 and two missing values, so the profile is 1 above 50 m, linear
!! from 1 to 2 and from 2 to 3 between the first three levels, and 3 below 500 m.
subroutine test_init_centers_missing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: tr(:,:,:) ! The initialized tracer [conc]
  logical :: ok ! True if the initialization worked

  call test_fixture_init(fx, "init_centers_missing")
  call write_profile_on_grid("init_centers_missing.nc", [50., 300., 500., 700., 900.], [1., 2., 3., missing, missing])
  call uniform_h(fx, h, 200.0)
  allocate(tr(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=-7.0)
  ok = tracer_Z_init(tr, h, "init_centers_missing.nc", "tr", fx%G, fx%GV, fx%US, missing_val=missing)
  call check(error, ok, .true., more="initialization from level centers with missing values")
  call check_real_array(error, tr(fx%G%isc,fx%G%jsc,:), centers_missing_expect(), thr=1.0e-10, &
                        more="missing levels between level centers take the value above")
  call test_fixture_end(fx)
end subroutine test_init_centers_missing

!> The expected layer values for the file of test_init_centers_missing, in layers of 200 m, with the missing levels
!! filled with the value of the level above them
function centers_missing_expect() result(expect)
  real :: expect(5) !< The expected values of the layers [conc]

  ! Layer 1 has 50 m at 1 and 150 m from 1 to 1.6 (mean 1.3).  Layer 2 has 100 m from 1.6 to 2 (mean 1.8) and 100 m
  ! from 2 to 2.5 (mean 2.25).  Layer 3 has 100 m from 2.5 to 3 (mean 2.75) and 100 m at 3, and the others are at 3.
  expect = [(50.0*1.0 + 150.0*1.3)/200.0, (1.8 + 2.25)/2.0, (2.75 + 3.0)/2.0, 3.0, 3.0]
end function centers_missing_expect

!> Map profiles of data onto layers with tracer_Z_init_array.  Layers that are made of whole cells have the means of
!! the cells, layers that cut cells use the limited slope, and the scale factor multiplies the values.
subroutine test_init_array(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: tr_in(:,:,:), e(:,:,:), tr(:,:,:) ! Data, layer interface heights and the result [conc], [m]
  integer, allocatable :: nlevs(:,:) ! The number of valid levels in each column
  real :: z_edges(5) ! The heights of the interfaces of the data cells [m]
  real :: expect2 ! The expected value of the first layer, with a slope in the second cell [conc]
  integer :: is, ie, js, je, isd, ied, jsd, jed

  call test_fixture_init(fx, "init_array")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  z_edges = [0., -100., -300., -600., -1000.]
  allocate(tr_in(isd:ied,jsd:jed,4), source=0.0)
  allocate(nlevs(isd:ied,jsd:jed), source=0)
  tr_in(:,:,1) = 1.0 ; tr_in(:,:,2) = 2.0 ; tr_in(:,:,3) = 3.0 ; tr_in(:,:,4) = 4.0
  nlevs(:,:) = 4
  allocate(e(isd:ied,jsd:jed,4), tr(isd:ied,jsd:jed,3), source=0.0)

  ! Layers that are whole cells recover the values of the cells.
  e(:,:,1) = 0.0 ; e(:,:,2) = -300.0 ; e(:,:,3) = -600.0 ; e(:,:,4) = -1000.0
  call tracer_z_init_array(tr_in, z_edges, 4, e, -9.0, fx%G, 3, nlevs, 1.0e-3, tr)
  call check_real_array(error, tr(is,js,:), [5.0/3.0, 3.0, 4.0], thr=1.0e-12, &
                        more="layers that are whole data cells")
  call tracer_z_init_array(tr_in, z_edges, 4, e, -9.0, fx%G, 3, nlevs, 1.0e-3, tr, scale=2.0)
  call check_real_array(error, tr(ie,je,:), [10.0/3.0, 6.0, 8.0], thr=1.0e-12, more="scale multiplies the values")

  ! The layers of the first call have the cells 1 and 2 with weights 1/3 and 2/3 (their thicknesses are 100 and 200 m),
  ! and the other layers are cells 3 and 4.  A layer from 0 to 150 m has 100 m of the first cell and 50 m of the
  ! second.  The limited slope of the second cell is
  ! ((d1**2) * (3-2) + (d2**2) * (2-1)) * 200 / (d1 * d2 * (d1 + d2)) with d1 = 150 m and d2 = 250 m (the distances
  ! between the centers of the cells on either side), which is 17/15 and is below its limits (2 and 2).
  ! The top 50 m of the second cell are the part from -1/2 to -1/4 of its thickness, so its mean is
  ! 2 + (17/15)*(-3/8).  The weights are 2/3 and 1/3.
  e(:,:,1) = 0.0 ; e(:,:,2) = -150.0 ; e(:,:,3) = -450.0 ; e(:,:,4) = -1000.0
  call tracer_z_init_array(tr_in, z_edges, 4, e, -9.0, fx%G, 3, nlevs, 1.0e-3, tr)
  expect2 = (2.0/3.0)*1.0 + (1.0/3.0)*(2.0 + 0.5*(17.0/15.0)*(-0.75))
  call check_real(error, tr(is,js,1), expect2, thr=1.0e-12, more="layer with a part of a cell uses the slope")
  ! The second layer (150 to 450 m) starts in the second cell, where the first layer ended, and the third layer
  ! (450 to 1000 m) starts in the third cell, where the second ended.  tracer_z_init_array drops the slope of those
  ! cells (#340), so these layers are checked in test_bug_array_slope, which fails on purpose until the
  ! bug is fixed.  Their values are not pinned here.
  call test_fixture_end(fx)
end subroutine test_init_array

!> Columns with no valid data or on land are filled with the land value, layers below the valid data take the value of
!! the last valid level, and layers that have vanished take the value of the layer above
subroutine test_init_array_special(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: tr_in(:,:,:), e(:,:,:), tr(:,:,:) ! Data, layer interface heights and the result [conc], [m]
  integer, allocatable :: nlevs(:,:) ! The number of valid levels in each column
  real :: z_edges(5) ! The heights of the interfaces of the data cells [m]
  real :: mask_save ! The land mask that is replaced during the test [nondim]
  integer :: is, ie, js, je, isd, ied, jsd, jed

  call test_fixture_init(fx, "init_array_special")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  z_edges = [0., -100., -300., -600., -1000.]
  allocate(tr_in(isd:ied,jsd:jed,4), source=0.0)
  allocate(nlevs(isd:ied,jsd:jed), source=0)
  tr_in(:,:,1) = 1.0 ; tr_in(:,:,2) = 2.0 ; tr_in(:,:,3) = 3.0 ; tr_in(:,:,4) = 4.0
  nlevs(:,:) = 4
  allocate(e(isd:ied,jsd:jed,5), tr(isd:ied,jsd:jed,4), source=0.0)
  ! The layers are 0-100 m, 100-100 m (which has vanished), 100-600 m and 600-1000 m.
  e(:,:,1) = 0.0 ; e(:,:,2) = -100.0 ; e(:,:,3) = -100.0 ; e(:,:,4) = -600.0 ; e(:,:,5) = -1000.0

  nlevs(is,js) = 0 ; nlevs(ie,je) = 2
  mask_save = fx%G%mask2dT(is+1,js)
  fx%G%mask2dT(is+1,js) = 0.0
  call tracer_z_init_array(tr_in, z_edges, 4, e, -9.0, fx%G, 4, nlevs, 1.0e-3, tr)
  call check_real_array(error, tr(is,js,:), [-9., -9., -9., -9.], thr=0.0, more="a column with no data takes land_fill")
  call check_real_array(error, tr(is+1,js,:), [-9., -9., -9., -9.], thr=0.0, more="a land column takes land_fill")
  ! The vanished layer takes the value of the layer above it, and the others are means of whole cells: the cell of
  ! 0-100 m, the cells of 100-300 m and 300-600 m with the weights 200/500 and 300/500, and the cell of 600-1000 m.
  call check_real_array(error, tr(is,js+1,:), [1.0, 1.0, 0.4*2.0 + 0.6*3.0, 4.0], thr=1.0e-12, &
                        more="whole cells with a vanished layer")
  ! With only two valid levels, the layer from 100 to 600 m has only the cell from 100 to 300 m, and the layer
  ! below the valid data takes the value of the second level.
  call check_real_array(error, tr(ie,je,3:4), [2.0, 2.0], thr=1.0e-12, more="layers below the valid data")
  fx%G%mask2dT(is+1,js) = mask_save
  call test_fixture_end(fx)
end subroutine test_init_array_special

!> tracer_z_init_array gives a layer that is above the data the value of the first level, averages a layer that is
!! over three cells with the whole middle cell and the slope of the lowest cell, and gives a layer that is thinner than
!! eps_z (here 0.5 mm) the value of the layer above it.  The data start 100 m below the surface, in cells of 100,
!! 200, 300 and 300 m with the values 1, 2, 4 and 7, times the east-west index of the column, and the depth of the
!! layer over three cells differs between the columns.
subroutine test_init_array_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: tr_in(:,:,:), e(:,:,:), tr(:,:,:) ! Data, layer interface heights and the result [conc], [m]
  integer, allocatable :: nlevs(:,:) ! The number of valid levels in each column
  real :: z_edges(5) ! The heights of the interfaces of the data cells [m]
  real :: z_bot ! The depth of the bottom of the layer over three cells [m]
  real :: slope ! The limited slope of the third cell, for the data of the first column [conc]
  real :: expect3 ! The expected value of the layer over three cells, for the data of the first column [conc]
  integer :: i, j, is, ie, js, je, isd, ied, jsd, jed

  call test_fixture_init(fx, "init_array_layers")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  z_edges = [-100., -200., -400., -700., -1000.]
  allocate(tr_in(isd:ied,jsd:jed,4), source=0.0)
  allocate(nlevs(isd:ied,jsd:jed), source=4)
  allocate(e(isd:ied,jsd:jed,5), tr(isd:ied,jsd:jed,4), source=0.0)
  ! The layers are 0-60 m (above the data), 60-100 m (above the data, down to its top), 100 m to z_bot (the first
  ! two cells and the upper part of the third, with z_bot from 500 to 650 m) and z_bot to z_bot + 0.5 mm.
  do i=isd,ied
    tr_in(i,:,1) = 1.0*real(i-is+1) ; tr_in(i,:,2) = 2.0*real(i-is+1)
    tr_in(i,:,3) = 4.0*real(i-is+1) ; tr_in(i,:,4) = 7.0*real(i-is+1)
    z_bot = 500.0 + 50.0*real(i-is)
    e(i,:,1) = 0.0 ; e(i,:,2) = -60.0 ; e(i,:,3) = -100.0 ; e(i,:,4) = -z_bot ; e(i,:,5) = -(z_bot + 0.0005)
  enddo
  call tracer_z_init_array(tr_in, z_edges, 4, e, -9.0, fx%G, 4, nlevs, 1.0e-3, tr)
  ! The third cell (400 to 700 m) has centers 250 m above and 300 m below its own, so its slope is
  ! (250**2 * (7-4) + 300**2 * (4-2)) * 300 / (250 * 300 * 550) = 147/55, below its limits of 6 and 4.  The part of
  ! the cell from 400 m to z_bot is from -1/2 to (z_bot - 550 m) / 300 m of its thickness from its center, so its mean
  ! is 4 + 0.5*slope*(-1/2 + (z_bot - 550 m) / 300 m), which is 4 - 49/55 for z_bot = 500 m, and the cells have
  ! 100 m, 200 m and z_bot - 400 m of the layer.  All the values are proportional to the data.
  slope = 147.0 / 55.0
  do j=js,je ; do i=is,ie
    z_bot = 500.0 + 50.0*real(i-is)
    expect3 = (100.0*1.0 + 200.0*2.0 + (z_bot - 400.0)*(4.0 + 0.5*slope*(-0.5 + (z_bot - 550.0)/300.0))) / &
              (z_bot - 100.0)
    call check_real_array(error, tr(i,j,:), real(i-is+1)*[1.0, 1.0, expect3, expect3], thr=1.0e-12, &
                          more="layers above the data, over three cells and thinner than eps_z")
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_init_array_layers

!> The temperatures and salinities that determine_temperature finds give the layers their target densities, within the
!! tolerance of the iteration, for layers from k_start down, and do not change the layers above
subroutine test_determine_temperature(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(EOS_type) :: EOS ! The equation of state
  real, allocatable :: T(:,:,:), S(:,:,:) ! The temperature and salinity [C ~> degC] and [S ~> ppt]
  real :: R_tgt(5) ! The target densities of the layers [R ~> kg m-3]
  real :: rho ! The density of a layer [R ~> kg m-3]
  integer :: i, j, k, nz

  call test_fixture_init(fx, "determine_temperature", eos_lines)
  call EOS_init(fx%PF, EOS, fx%US)
  nz = fx%GV%ke
  call uniform_ts(fx, T, S, 10.0, 35.0)
  R_tgt = fx%US%kg_m3_to_R * [1020., 1021., 1022., 1023., 1024.]
  ! Layer 1 is left alone as k_start is 2.  Layers 2 to 5 have densities that are less than that of the initial
  ! state (1026 kg m-3), which needs temperatures that are above the initial 10 degC: 30, 25 and 20 degC for layers
  ! 3, 4 and 5.  Layer 2 would need 35 degC, which is above the maximum of 31 degC, so it also adjusts its salinity.
  ! The temperatures change by up to 21 degC although DETERMINE_TEMP_T_ADJ_RANGE is 1 degC, as it limits the change
  ! in each iteration, not the change from the initial temperature that its description gives (#343).
  call determine_temperature(T, S, R_tgt, EOS, 0.0, 100, 2, fx%G, fx%GV, fx%US, fx%PF, just_read=.false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, T(i,j,1) * fx%US%C_to_degC, 10.0, thr=0.0, more="layer above k_start keeps its temperature")
    call check_real(error, S(i,j,1) * fx%US%S_to_ppt, 35.0, thr=0.0, more="layer above k_start keeps its salinity")
    do k=2,nz
      call calculate_density(T(i,j,k), S(i,j,k), 0.0, rho, EOS)
      call check_real(error, rho * fx%US%R_to_kg_m3, R_tgt(k) * fx%US%R_to_kg_m3, thr=2.0e-4, &
                      more="density of a fitted layer")
      call check(error, T(i,j,k) * fx%US%C_to_degC <= 31.0 + 1.0e-9, .true., more="temperature is at most its maximum")
    enddo
  enddo ; enddo
  ! Layer 5 has the density that a temperature of 20 degC gives with the unchanged salinity of 35 ppt.
  call check_real(error, T(fx%G%isc,fx%G%jsc,5) * fx%US%C_to_degC, 20.0, thr=1.0e-3, more="temperature of layer 5")
  call check_real(error, S(fx%G%isc,fx%G%jsc,5) * fx%US%S_to_ppt, 35.0, thr=1.0e-12, more="salinity of layer 5")
  ! Layer 2 needs more than 31 degC, so it is at the maximum and the salinity is 1021 = 1000 - 6.2 + 0.8 S.
  call check_real(error, T(fx%G%isc,fx%G%jsc,2) * fx%US%C_to_degC, 31.0, thr=1.0e-12, more="layer 2 is at T_max")
  call check_real(error, S(fx%G%isc,fx%G%jsc,2) * fx%US%S_to_ppt, (1021.0 - 1000.0 + 6.2) / 0.8, thr=1.0e-3, &
                  more="salinity of layer 2")

  ! The parameters are only read if just_read is true, so the profile is unchanged.
  call uniform_ts(fx, T, S, 10.0, 35.0)
  call determine_temperature(T, S, R_tgt, EOS, 0.0, 100, 1, fx%G, fx%GV, fx%US, fx%PF, just_read=.true.)
  call check_real(error, maxval(T) * fx%US%C_to_degC, 10.0, thr=0.0, more="just_read does not change T")
  call check_real(error, minval(S) * fx%US%S_to_ppt, 35.0, thr=0.0, more="just_read does not change S")
  call test_fixture_end(fx)
end subroutine test_determine_temperature

!> With DETERMINE_TEMP_ADJUST_T_AND_S the temperature and salinity change together along the density gradient, which
!! converges to the target densities with the changes limited by the allowed ranges
subroutine test_determine_together(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(EOS_type) :: EOS ! The equation of state
  real, allocatable :: T(:,:,:), S(:,:,:) ! The temperature and salinity [C ~> degC] and [S ~> ppt]
  real :: R_tgt(5) ! The target densities of the layers [R ~> kg m-3]
  real :: rho ! The density of a layer [R ~> kg m-3]
  integer :: k

  call test_fixture_init(fx, "determine_together", ([character(len=60) :: eos_lines, &
                         'DETERMINE_TEMP_ADJUST_T_AND_S = True', 'DETERMINE_TEMP_DT_DS_WEIGHT = 5.0']))
  call EOS_init(fx%PF, EOS, fx%US)
  call uniform_ts(fx, T, S, 10.0, 35.0)
  R_tgt = fx%US%kg_m3_to_R * [1025.0, 1025.5, 1026.0, 1026.5, 1027.0]
  call determine_temperature(T, S, R_tgt, EOS, 0.0, 100, 1, fx%G, fx%GV, fx%US, fx%PF, just_read=.false.)
  do k=1,fx%GV%ke
    call calculate_density(T(fx%G%isc,fx%G%jsc,k), S(fx%G%isc,fx%G%jsc,k), 0.0, rho, EOS)
    call check_real(error, rho * fx%US%R_to_kg_m3, R_tgt(k) * fx%US%R_to_kg_m3, thr=2.0e-4, &
                    more="density of a layer fitted with T and S together")
  enddo
  ! The state moves along the gradient of density in (T, S) space with a ratio of 5 degC to 1 ppt, so
  ! for a small change the temperature changes by drho_dT * g**2 / (drho_dS**2 + g**2 * drho_dT**2) * drho, with g = 5.
  ! Layer 3 has density 1026 kg m-3, which is the density of the initial state, so it is unchanged.
  call check_real(error, T(fx%G%isc,fx%G%jsc,3) * fx%US%C_to_degC, 10.0, thr=1.0e-9, more="layer already at its target")
  call check_real(error, S(fx%G%isc,fx%G%jsc,3) * fx%US%S_to_ppt, 35.0, thr=1.0e-9, more="layer already at its target")
  ! Layer 5 has a density that is 1 kg m-3 greater, so dT = (-0.2)*25*1 / (0.64 + 25*0.04) and dS = 0.8*1 / 1.64.
  call check_real(error, T(fx%G%isc,fx%G%jsc,5) * fx%US%C_to_degC, 10.0 - 0.2*25.0/1.64, thr=1.0e-6, &
                  more="temperature change along the density gradient")
  call check_real(error, S(fx%G%isc,fx%G%jsc,5) * fx%US%S_to_ppt, 35.0 + 0.8/1.64, thr=1.0e-6, &
                  more="salinity change along the density gradient")
  call test_fixture_end(fx)
end subroutine test_determine_together

!> With a single iteration, determine_temperature changes the temperatures by at most DETERMINE_TEMP_T_ADJ_RANGE
!! (1 degC by default) and then the salinities by at most DETERMINE_TEMP_S_ADJ_RANGE (0.5 ppt by default), towards
!! targets of 990 and 1060 kg m-3 that the initial state (1026 kg m-3) is far from.  A layer that is at its target
!! does not change.
subroutine test_determine_one_iteration(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(EOS_type) :: EOS ! The equation of state
  real, allocatable :: T(:,:,:), S(:,:,:) ! The temperature and salinity [C ~> degC] and [S ~> ppt]
  real :: R_tgt(5) ! The target densities of the layers [R ~> kg m-3]
  integer :: i, j

  call test_fixture_init(fx, "determine_one_iteration", eos_lines)
  call EOS_init(fx%PF, EOS, fx%US)
  call uniform_ts(fx, T, S, 10.0, 35.0)
  R_tgt = fx%US%kg_m3_to_R * [990., 1060., 1026., 990., 1060.]
  call determine_temperature(T, S, R_tgt, EOS, 0.0, 1, 1, fx%G, fx%GV, fx%US, fx%PF, just_read=.false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, T(i,j,:) * fx%US%C_to_degC, [11., 9., 10., 11., 9.], thr=1.0e-12, &
                          more="temperatures change by at most 1 degC in one iteration")
    call check_real_array(error, S(i,j,:) * fx%US%S_to_ppt, [34.5, 35.5, 35., 34.5, 35.5], thr=1.0e-12, &
                          more="salinities change by at most 0.5 ppt in one iteration")
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_determine_one_iteration

!> With ranges of adjustment that do not limit the changes, a single iteration for targets of 990 and 1060 kg m-3
!! gives the temperatures and salinities at the limits DETERMINE_TEMP_T_MAX and S_MIN, or T_MIN and S_MAX.  For 990
!! kg m-3, the temperature would be 190 degC and is 25 degC, which gives 1023 kg m-3, and the salinity would be
!! 35 - 33/0.8 = -6.25 ppt and is 20 ppt.  For 1060 kg m-3, the temperature would be -160 degC and is -1 degC, which
!! gives 1028.2 kg m-3, and the salinity would be 35 + 31.8/0.8 = 74.75 ppt and is 40 ppt.
subroutine test_determine_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(EOS_type) :: EOS ! The equation of state
  real, allocatable :: T(:,:,:), S(:,:,:) ! The temperature and salinity [C ~> degC] and [S ~> ppt]
  real :: R_tgt(5) ! The target densities of the layers [R ~> kg m-3]

  call test_fixture_init(fx, "determine_limits", ([character(len=60) :: eos_lines, &
                         'DETERMINE_TEMP_T_MIN = -1.0', 'DETERMINE_TEMP_T_MAX = 25.0', 'DETERMINE_TEMP_S_MIN = 20.0', &
                         'DETERMINE_TEMP_S_MAX = 40.0', 'DETERMINE_TEMP_T_ADJ_RANGE = 1000.0', &
                         'DETERMINE_TEMP_S_ADJ_RANGE = 1000.0']))
  call EOS_init(fx%PF, EOS, fx%US)
  call uniform_ts(fx, T, S, 10.0, 35.0)
  R_tgt = fx%US%kg_m3_to_R * [990., 1060., 1026., 990., 1060.]
  call determine_temperature(T, S, R_tgt, EOS, 0.0, 1, 1, fx%G, fx%GV, fx%US, fx%PF, just_read=.false.)
  call check_real_array(error, T(fx%G%isc,fx%G%jsc,:) * fx%US%C_to_degC, [25., -1., 10., 25., -1.], thr=1.0e-12, &
                        more="temperatures are limited to DETERMINE_TEMP_T_MIN and T_MAX")
  call check_real_array(error, S(fx%G%isc,fx%G%jsc,:) * fx%US%S_to_ppt, [20., 40., 35., 20., 40.], thr=1.0e-12, &
                        more="salinities are limited to DETERMINE_TEMP_S_MIN and S_MAX")
  call test_fixture_end(fx)
end subroutine test_determine_limits

!> The densities that determine_temperature fits are those at the reference pressure.  With the full Wright equation
!! of state at 2e7 Pa, where the density is about 9 kg m-3 above that at the surface, the targets are the density of
!! the initial state at that pressure plus -1 to 1 kg m-3, which only the temperature needs to change for.
subroutine test_determine_pressure(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(EOS_type) :: EOS ! The equation of state
  real, allocatable :: T(:,:,:), S(:,:,:) ! The temperature and salinity [C ~> degC] and [S ~> ppt]
  real :: R_tgt(5) ! The target densities of the layers [R ~> kg m-3]
  real :: rho ! The density of a layer at the reference pressure [R ~> kg m-3]
  real :: rho_surf ! The density of the initial state at the surface [R ~> kg m-3]
  real :: p_ref ! The reference pressure [R L2 T-2 ~> Pa]
  integer :: k, is, js

  call test_fixture_init(fx, "determine_pressure", [character(len=40) :: 'EQN_OF_STATE = "WRIGHT_FULL"'])
  call EOS_init(fx%PF, EOS, fx%US)
  is = fx%G%isc ; js = fx%G%jsc
  p_ref = 2.0e7 * fx%US%Pa_to_RL2_T2
  call uniform_ts(fx, T, S, 10.0, 35.0)
  call calculate_density(T(is,js,1), S(is,js,1), p_ref, rho, EOS)
  call calculate_density(T(is,js,1), S(is,js,1), 0.0, rho_surf, EOS)
  call check(error, (rho - rho_surf) * fx%US%R_to_kg_m3 > 5.0, .true., &
             more="the density at 2e7 Pa is well above that at the surface")
  R_tgt = rho + fx%US%kg_m3_to_R * [-1.0, -0.5, 0.0, 0.5, 1.0]
  call determine_temperature(T, S, R_tgt, EOS, p_ref, 100, 1, fx%G, fx%GV, fx%US, fx%PF, just_read=.false.)
  do k=1,fx%GV%ke
    call calculate_density(T(is,js,k), S(is,js,k), p_ref, rho, EOS)
    call check_real(error, rho * fx%US%R_to_kg_m3, R_tgt(k) * fx%US%R_to_kg_m3, thr=2.0e-4, &
                    more="density at the reference pressure of a fitted layer")
  enddo
  call check_real_array(error, S(is,js,:) * fx%US%S_to_ppt, [35., 35., 35., 35., 35.], thr=0.0, &
                        more="the salinity does not change if the temperature reaches the targets")
  call test_fixture_end(fx)
end subroutine test_determine_pressure

!> A layer that starts in the cell where the layer above it ended uses the limited slope of that cell, as in
!! tracer_Z_init, so that the layers of a column together hold the same amount of the tracer as the data.
!! tracer_z_init_array sets the slope to 0 in such a layer (#340), so this test fails until that is fixed.
subroutine test_bug_array_slope(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: tr_in(:,:,:), e(:,:,:), tr(:,:,:) ! Data, layer interface heights and the result [conc], [m]
  integer, allocatable :: nlevs(:,:) ! The number of valid levels in each column
  real :: s2, s3 ! The limited slopes of the second and third cells of the second case [conc]
  real :: total ! The amount of tracer in the column, per unit area [conc m]
  integer :: is, js, isd, ied, jsd, jed

  call test_fixture_init(fx, "bug_array_slope")
  is = fx%G%isc ; js = fx%G%jsc
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  ! Three cells of 100 m with the values 1, 2 and 3, which are a linear profile, so the slope of the middle cell is 1.
  ! The layers of 100, 25, 25, 50 and 100 m have the means of the linear profile, 1, 1.625, 1.875, 2.25 and 3, and
  ! the column holds 600 m times the tracer, as the data do.
  allocate(tr_in(isd:ied,jsd:jed,3), nlevs(isd:ied,jsd:jed), e(isd:ied,jsd:jed,6), tr(isd:ied,jsd:jed,5))
  tr_in(:,:,1) = 1.0 ; tr_in(:,:,2) = 2.0 ; tr_in(:,:,3) = 3.0 ; nlevs(:,:) = 3
  e(:,:,1) = 0.0 ; e(:,:,2) = -100.0 ; e(:,:,3) = -125.0 ; e(:,:,4) = -150.0 ; e(:,:,5) = -200.0
  e(:,:,6) = -300.0
  call tracer_z_init_array(tr_in, [0., -100., -200., -300.], 3, e, -9.0, fx%G, 5, nlevs, 1.0e-3, tr)
  call check_real_array(error, tr(is,js,:), [1.0, 1.625, 1.875, 2.25, 3.0], thr=1.0e-12, &
                        more="layers that start in the cell where the layer above ended keep its slope")
  total = (((100.0*tr(is,js,1) + 25.0*tr(is,js,2)) + 25.0*tr(is,js,3)) + 50.0*tr(is,js,4)) + 100.0*tr(is,js,5)
  call check_real(error, total, 600.0, thr=1.0e-9, more="the layers hold as much tracer as the data")
  deallocate(tr_in, nlevs, e, tr)

  ! The layers 150-450 m and 450-1000 m of test_init_array, in cells of 0-100, 100-300, 300-600 and 600-1000 m with
  ! the values 1 to 4.  The second cell has the slope 17/15 (see test_init_array), and the third has
  ! (250**2 * (4-3) + 350**2 * (3-2)) * 300 / (250 * 350 * 600) = 37/35, below its limits of 2.  The layer 150-450 m
  ! has the lower three quarters of the second cell, with the mean 2 + 0.5*(17/15)*(1/4), and the upper half of the
  ! third, with the mean 3 - (37/35)/4, with the same weights.  The layer 450-1000 m has 150 m of the lower half of the
  ! third cell, with the mean 3 + (37/35)/4, and 400 m of the last cell.
  allocate(tr_in(isd:ied,jsd:jed,4), nlevs(isd:ied,jsd:jed), e(isd:ied,jsd:jed,4), tr(isd:ied,jsd:jed,3))
  tr_in(:,:,1) = 1.0 ; tr_in(:,:,2) = 2.0 ; tr_in(:,:,3) = 3.0 ; tr_in(:,:,4) = 4.0 ; nlevs(:,:) = 4
  e(:,:,1) = 0.0 ; e(:,:,2) = -150.0 ; e(:,:,3) = -450.0 ; e(:,:,4) = -1000.0
  call tracer_z_init_array(tr_in, [0., -100., -300., -600., -1000.], 4, e, -9.0, fx%G, 3, nlevs, 1.0e-3, tr)
  s2 = 17.0/15.0 ; s3 = 37.0/35.0
  call check_real(error, tr(is,js,2), 0.5*(2.0 + 0.125*s2) + 0.5*(3.0 - 0.25*s3), thr=1.0e-12, &
                  more="the second layer of test_init_array keeps the slope of the second cell")
  call check_real(error, tr(is,js,3), (150.0*(3.0 + 0.25*s3) + 400.0*4.0) / 550.0, thr=1.0e-12, &
                  more="the third layer of test_init_array keeps the slope of the third cell")
  call test_fixture_end(fx)
end subroutine test_bug_array_slope

!> A layer whose top is at the bottom of the valid data is below the data, so it takes the value of the deepest valid
!! level, as the layers below it do.  tracer_z_init_array gives it 0 (#341), as it is not treated as
!! below the data and find_overlap finds no data for it, so this test fails until that is fixed.
subroutine test_bug_array_bottom(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: tr_in(:,:,:), e(:,:,:), tr(:,:,:) ! Data, layer interface heights and the result [conc], [m]
  integer, allocatable :: nlevs(:,:) ! The number of valid levels in each column
  integer :: is, js, isd, ied, jsd, jed

  call test_fixture_init(fx, "bug_array_bottom")
  is = fx%G%isc ; js = fx%G%jsc
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  ! Three cells of 100 m with the values 1, 2 and 3, and layers of 100 m from the surface down to 400 m.  In the first
  ! column only the first two levels are valid, so the third layer starts at the bottom of the valid data, and in the
  ! second column all three are valid, so the fourth layer does.
  allocate(tr_in(isd:ied,jsd:jed,3), nlevs(isd:ied,jsd:jed), e(isd:ied,jsd:jed,5), tr(isd:ied,jsd:jed,4))
  tr_in(:,:,1) = 1.0 ; tr_in(:,:,2) = 2.0 ; tr_in(:,:,3) = 3.0
  nlevs(:,:) = 3 ; nlevs(is,js) = 2
  e(:,:,1) = 0.0 ; e(:,:,2) = -100.0 ; e(:,:,3) = -200.0 ; e(:,:,4) = -300.0 ; e(:,:,5) = -400.0
  call tracer_z_init_array(tr_in, [0., -100., -200., -300.], 3, e, -9.0, fx%G, 4, nlevs, 1.0e-3, tr)
  call check_real_array(error, tr(is,js,:), [1.0, 2.0, 2.0, 2.0], thr=1.0e-12, &
                        more="a layer that starts at the bottom of two valid levels takes the second value")
  call check_real_array(error, tr(is+1,js,:), [1.0, 2.0, 3.0, 3.0], thr=1.0e-12, &
                        more="a layer that starts at the bottom of the data takes the last value")
  call test_fixture_end(fx)
end subroutine test_bug_array_bottom

!> tracer_Z_init finds the missing value of the variable in the file with read_Z_edges, so the missing levels take
!! the value of the level above them whether or not missing_val is passed, as in test_init_centers_missing.  The
!! missing levels are only filled if missing_val is present, and otherwise the missing values are used as data
!! (#342), so this test fails until that is fixed.
subroutine test_bug_missing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: tr(:,:,:) ! The initialized tracer [conc]
  logical :: ok ! True if the initialization worked

  call test_fixture_init(fx, "bug_missing")
  call write_profile_on_grid("bug_missing.nc", [50., 300., 500., 700., 900.], [1., 2., 3., missing, missing])
  call uniform_h(fx, h, 200.0)
  allocate(tr(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=-7.0)
  ok = tracer_Z_init(tr, h, "bug_missing.nc", "tr", fx%G, fx%GV, fx%US)
  call check(error, ok, .true., more="initialization from level centers with missing values")
  call check_real_array(error, tr(fx%G%isc,fx%G%jsc,:), centers_missing_expect(), thr=1.0e-10, &
                        more="missing levels take the value above without missing_val")
  call test_fixture_end(fx)
end subroutine test_bug_missing

!> Allocate uniform temperature and salinity arrays on the model's grid
subroutine uniform_ts(fx, T, S, T_degC, S_ppt)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  real, allocatable, intent(out) :: T(:,:,:) !< The temperature [C ~> degC]
  real, allocatable, intent(out) :: S(:,:,:) !< The salinity [S ~> ppt]
  real, intent(in) :: T_degC !< The temperature [degC]
  real, intent(in) :: S_ppt  !< The salinity [ppt]

  allocate(T(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=T_degC * fx%US%degC_to_C)
  allocate(S(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=S_ppt * fx%US%ppt_to_S)
end subroutine uniform_ts

end module MOM_tracer_Z_init_tests
