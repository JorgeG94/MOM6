! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the horizontal interpolation and extrapolation of data from a longitude, latitude and depth file onto the
!! model grid, in MOM_horizontal_regridding: the interpolation of a field that is linear in space, the filling of
!! missing values, the reading of data that are already on the model grid, the Laplacian filling of gaps, and the
!! homogenization of a field.
!!
!! The tests use the shared grid of the test fixture, which the driver sets to be a spherical grid of 4 x 3 cells that
!! are 10 degrees in size, in longitude 0 to 40 degrees E and latitude 10 to 40 degrees N, with a flat bottom that is
!! 1000 m deep.  The expected values come from the exactness of bilinear interpolation for a field that is linear
!! in longitude and latitude, and from hand calculations of the averages and of the steady solutions of the
!! smoothing that fills gaps.  The depths and the data are compared in MKS units, so that a run with dimensional
!! rescaling tests the consistency of the units.
module MOM_horizontal_regridding_tests

use MOM_time_manager, only : set_calendar_type, get_calendar_type, GREGORIAN
use MOM_interpolate, only : init_external_field, time_interp_external_init
use MOM_interp_infra, only : external_field
use MOM_horizontal_regridding, only : horiz_interp_and_extrap_tracer, homogenize_field, fill_miss_2d, myStats
use MOM_init_test_files, only : write_lonlatz_file
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_domains, only : pass_var
use MOM_testdrive_utils, only : check, check_real, check_real_array, remove_file, remove_files, to_string
use MOM_error_handler, only : stdout
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_tests

real, parameter :: missing = -1.0e20 !< The missing value in the files [conc]
integer, parameter :: nlon_in = 36 !< The number of longitudes in the input data that are not on the model grid
integer, parameter :: nlat_in = 9  !< The number of latitudes in the input data that are not on the model grid

contains

!> Collect the tests of the horizontal regridding
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("interpolation of a field that is linear in longitude and latitude", test_linear_field), &
    new_unittest("interpolated data with a scale factor and a flat result", test_scale_homogenize), &
    new_unittest("data that reach the north pole are not extended to it", test_to_pole), &
    new_unittest("data that stop south of the model points are extended to the north pole", test_extend_to_pole), &
    new_unittest("missing input data are filled where they are needed", test_missing_fill), &
    new_unittest("a wet region that no valid data can reach", test_isolated_region), &
    new_unittest("data that are on the model grid", test_ongrid), &
    new_unittest("time-interpolated fields are regridded like the records of files", test_external_field), &
    new_unittest("fill_miss_2d fills a single gap with the mean of its neighbors", test_fill_single), &
    new_unittest("fill_miss_2d fills adjacent gaps with a harmonic solution", test_fill_pair), &
    new_unittest("fill_miss_2d with no valid data uses the previous values", test_fill_prev), &
    new_unittest("homogenize_field gives the weighted mean", test_homogenize), &
    new_unittest("myStats writes the extremes of the valid values", test_mystats) &
    ]
end subroutine collect_tests

!> The input data: a field that is linear in longitude and latitude, on a grid of 10 degrees whose points are
!! 3 degrees to the east and north of the centers of the model cells, so that each model cell center is closest to
!! the north-eastern corner of the cell of the input grid that it is in, with a different offset at each of the levels
subroutine write_linear_file(filename, z, missing_point, with_time, to_pole, n_lat, missing_lons, missing_north)
  character(len=*), intent(in) :: filename !< The name of the file to write
  real,             intent(in) :: z(:) !< The depths of the levels [m]
  logical,          intent(in) :: missing_point !< If true, the input point at 18 E and 28 N is missing at every level
  logical, optional, intent(in) :: with_time !< If true, the file has a time axis
  logical, optional, intent(in) :: to_pole !< If true, the latitudes go from 2 S to the north pole
  integer, optional, intent(in) :: n_lat !< The number of latitudes, from 2 S every 10 degrees, if not nlat_in
  integer, optional, intent(in) :: missing_lons(:) !< The indices of longitudes at which all of the data are missing
  integer, optional, intent(in) :: missing_north !< The index of a longitude at which the data in the northernmost
                                                 !! row are missing
  ! Local variables
  real :: lon(nlon_in) ! The longitudes of the data [degrees_E]
  real, allocatable :: lat(:) ! The latitudes of the data [degrees_N]
  real, allocatable :: data(:,:,:,:) ! The data in the file [conc]
  integer :: nlat ! The number of latitudes
  integer :: i, j, k ! Loop indices

  nlat = nlat_in ; if (present(n_lat)) nlat = n_lat
  allocate(lat(nlat))
  lon = [(10.0*real(i-1) - 2.0, i=1,nlon_in)]
  lat = [(10.0*real(j-1) - 2.0, j=1,nlat)]
  if (present(to_pole)) then ; if (to_pole) lat = [(-2.0 + (92.0/real(nlat-1))*real(j-1), j=1,nlat)] ; endif
  allocate(data(nlon_in, nlat, size(z), 1))
  do k=1,size(z) ; do j=1,nlat ; do i=1,nlon_in
    data(i,j,k,1) = linear_value(lon(i), lat(j), k)
  enddo ; enddo ; enddo
  if (missing_point) data(3,4,:,1) = missing
  if (present(missing_lons)) then ; do i=1,size(missing_lons)
    data(missing_lons(i),:,:,1) = missing
  enddo ; endif
  if (present(missing_north)) data(missing_north,nlat,:,1) = missing
  call write_lonlatz_file(filename, lon, lat, z, [character(len=8) :: "tr"], data, missing, with_time=with_time)
end subroutine write_linear_file

!> The linear field at a longitude, latitude and level
function linear_value(lon, lat, k) result(v)
  real,    intent(in) :: lon !< Longitude [degrees_E]
  real,    intent(in) :: lat !< Latitude [degrees_N]
  integer, intent(in) :: k   !< The level
  real :: v !< The value of the field [conc]

  v = 2.0 + 0.1*lon + 0.2*lat + real(k)
end function linear_value

!> Data with latitudes that reach the north pole are not extended to it, and the field that is linear in longitude
!! and latitude is still reproduced at the model points
subroutine test_to_pole(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: tr_z(:,:,:), mask_z(:,:,:), z_in(:), z_edges_in(:) ! Outputs of the interpolation
  real :: miss_out ! The missing value that is returned [conc]
  integer :: i, j, k

  call remove_files([character(len=60) :: "hregrid_pole.nc"])
  call test_fixture_init(fx, "hregrid_pole")
  call write_linear_file("hregrid_pole.nc", [0., 100., 200.], .false., to_pole=.true.)
  call horiz_interp_and_extrap_tracer("hregrid_pole.nc", "tr", 1, fx%G, tr_z, mask_z, z_in, z_edges_in, miss_out, &
                                      scale=1.0, m_to_Z=fx%US%m_to_Z, answer_date=20230101)
  call check(error, size(tr_z, 3), 3, more="number of levels returned from data to the pole")
  do k=1,3 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, tr_z(i,j,k), linear_value(fx%G%geoLonT(i,j), fx%G%geoLatT(i,j), k), thr=1.0e-9, &
                    more="interpolated value of a linear field from data to the pole")
    call check_real(error, mask_z(i,j,k), 1.0, thr=0.0, more="valid data everywhere from data to the pole")
  enddo ; enddo ; enddo
  call test_fixture_end(fx)
  call remove_files([character(len=60) :: "hregrid_pole.nc"])
end subroutine test_to_pole

!> Data whose latitudes stop at 28 N, south of the northernmost model points at 35 N, are extended with a row at the
!! north pole that has the mean of the valid points of the last row, leaving out the point that is missing there.
!! The points at 35 N are then interpolated between the row at 28 N and the row at the pole, both in the record of a
!! file and in a time-interpolated field.
subroutine test_extend_to_pole(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(external_field) :: field ! The time-interpolated field
  real, allocatable :: tr_z(:,:,:), mask_z(:,:,:), z_in(:), z_edges_in(:) ! Outputs of the interpolation
  real :: miss_out ! The missing value that is returned [conc]
  real :: pole(2) ! The value at the north pole at each level, the mean of the valid points at 28 N [conc]
  real :: t_pole ! The weight of the pole in the interpolation to 35 N [nondim]
  real :: expect ! The expected value [conc]
  integer, parameter :: i_miss = 19 ! The index of the longitude (178 E) that is missing in the row at 28 N
  integer :: i, j, k, n, n_valid
  integer :: cal_save ! The calendar type before the test
  character(len=24) :: path ! A description of the path through the code

  cal_save = get_calendar_type()
  call set_calendar_type(GREGORIAN)
  call remove_files([character(len=60) :: "hregrid_np.nc", "hregrid_np_time.nc"])
  call test_fixture_init(fx, "hregrid_np")
  call time_interp_external_init()
  ! The rows are at 2 S, 8 N, 18 N and 28 N, so the points at 15 N and 25 N are inside the data, and those at 35 N
  ! are between the row at 28 N and the row that is added at 90 N.  The point at 178 E and 28 N, which is not a
  ! corner of any model point, is missing, and so is left out of the mean at the pole.
  call write_linear_file("hregrid_np.nc", [0., 100.], .false., n_lat=4, missing_north=i_miss)
  call write_linear_file("hregrid_np_time.nc", [0., 100.], .false., with_time=.true., n_lat=4, missing_north=i_miss)
  do k=1,2
    pole(k) = 0.0 ; n_valid = 0
    do i=1,nlon_in ; if (i /= i_miss) then
      pole(k) = pole(k) + linear_value(10.0*real(i-1) - 2.0, 28.0, k) ; n_valid = n_valid + 1
    endif ; enddo
    pole(k) = pole(k) / real(n_valid)
  enddo
  t_pole = 7.0 / 62.0  ! (35 - 28) / (90 - 28)
  do n=1,2
    if (n == 1) then
      path = "record of a file"
      call horiz_interp_and_extrap_tracer("hregrid_np.nc", "tr", 1, fx%G, tr_z, mask_z, z_in, z_edges_in, miss_out, &
                                          scale=1.0, m_to_Z=fx%US%m_to_Z, answer_date=20230101)
    else
      path = "time-interpolated field"
      field = init_external_field("hregrid_np_time.nc", "tr")
      call horiz_interp_and_extrap_tracer(field, fx%Time, fx%G, tr_z, mask_z, z_in, z_edges_in, miss_out, &
                                          scale=1.0, m_to_Z=fx%US%m_to_Z, answer_date=20230101)
    endif
    do k=1,2 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      if (fx%G%geoLatT(i,j) > 28.0) then
        expect = (1.0 - t_pole) * linear_value(fx%G%geoLonT(i,j), 28.0, k) + t_pole * pole(k)
      else
        expect = linear_value(fx%G%geoLonT(i,j), fx%G%geoLatT(i,j), k)
      endif
      call check_real(error, tr_z(i,j,k), expect, thr=1.0e-9, &
                      more="value with data extended to the north pole, "//trim(path))
      call check_real(error, mask_z(i,j,k), 1.0, thr=0.0, &
                      more="valid data with data extended to the north pole, "//trim(path))
    enddo ; enddo ; enddo
  enddo
  call set_calendar_type(cal_save)
  call test_fixture_end(fx)
  call remove_files([character(len=60) :: "hregrid_np.nc", "hregrid_np_time.nc"])
end subroutine test_extend_to_pole

!> Bilinear interpolation reproduces a field that is linear in longitude and latitude at the centers of the model cells,
!! the depths of the levels and the interfaces between them are returned in the units of the model, and the mask of
!! valid data is 1 everywhere
subroutine test_linear_field(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: tr_z(:,:,:), mask_z(:,:,:), z_in(:), z_edges_in(:) ! Outputs of the interpolation
  real :: miss_out ! The missing value that is returned [conc]
  integer :: i, j, k

  call remove_files([character(len=60) :: "hregrid_linear.nc"])
  call test_fixture_init(fx, "hregrid_linear")
  call write_linear_file("hregrid_linear.nc", [0., 100., 200.], .false.)
  call horiz_interp_and_extrap_tracer("hregrid_linear.nc", "tr", 1, fx%G, tr_z, mask_z, z_in, z_edges_in, miss_out, &
                                      scale=1.0, m_to_Z=fx%US%m_to_Z, answer_date=20230101)
  call check(error, size(tr_z, 3), 3, more="number of levels returned")
  do k=1,3 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, tr_z(i,j,k), linear_value(fx%G%geoLonT(i,j), fx%G%geoLatT(i,j), k), thr=1.0e-9, &
                    more="interpolated value of a linear field")
    call check_real(error, mask_z(i,j,k), 1.0, thr=0.0, more="valid data everywhere")
  enddo ; enddo ; enddo
  call check_real(error, miss_out, missing, rel=.true., thr=1.0e-12, more="missing value that is returned")
  call check_real_array(error, z_in * fx%US%Z_to_m, [0., 100., 200.], thr=1.0e-9, more="depths of the levels")
  ! The edges are halfway between the levels, 0 at the top, and at least as deep as the bottom of the ocean.
  call check_real_array(error, z_edges_in * fx%US%Z_to_m, [0., 50., 150., 1000.], thr=1.0e-9, &
                        more="depths of the interfaces of the levels")
  call test_fixture_end(fx)
  call remove_files([character(len=60) :: "hregrid_linear.nc"])
end subroutine test_linear_field

!> The scale factor multiplies the data, and homogenizing the result sets every point to the mean of the values on
!! the model grid
subroutine test_scale_homogenize(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: tr_z(:,:,:), mask_z(:,:,:), z_in(:), z_edges_in(:) ! Outputs of the interpolation
  real :: miss_out ! The missing value that is returned [conc]
  real :: mean(2) ! The mean of the field over the model grid at two levels [conc]
  integer :: i, j, k, n

  call remove_files([character(len=60) :: "hregrid_scale.nc"])
  call test_fixture_init(fx, "hregrid_scale")
  call write_linear_file("hregrid_scale.nc", [0., 100.], .false.)
  call horiz_interp_and_extrap_tracer("hregrid_scale.nc", "tr", 1, fx%G, tr_z, mask_z, z_in, z_edges_in, miss_out, &
                                      scale=2.5, m_to_Z=fx%US%m_to_Z, answers_2018=.false.)
  do k=1,2 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, tr_z(i,j,k), 2.5*linear_value(fx%G%geoLonT(i,j), fx%G%geoLatT(i,j), k), thr=1.0e-9, &
                    more="scaled interpolated value")
  enddo ; enddo ; enddo
  call check_real(error, miss_out, 2.5*missing, rel=.true., thr=1.0e-12, more="scaled missing value")

  mean(:) = 0.0
  do k=1,2 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    mean(k) = mean(k) + linear_value(fx%G%geoLonT(i,j), fx%G%geoLatT(i,j), k) / 12.0
  enddo ; enddo ; enddo
  do n=1,2
    call horiz_interp_and_extrap_tracer("hregrid_scale.nc", "tr", 1, fx%G, tr_z, mask_z, z_in, z_edges_in, miss_out, &
                                        scale=1.0, m_to_Z=fx%US%m_to_Z, homogenize=.true., &
                                        answer_date=merge(20230101, 20181231, n == 1))
    do k=1,2 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real(error, tr_z(i,j,k), mean(k), thr=1.0e-9, more="homogenized field is its mean")
    enddo ; enddo ; enddo
  enddo
  call test_fixture_end(fx)
  call remove_files([character(len=60) :: "hregrid_scale.nc"])
end subroutine test_scale_homogenize

!> A missing value of the input data at the corner of the interpolation cell that is nearest to a model point makes the
!! interpolated value at that point missing.  The point is filled with the mean of its four neighbors if the level lies
!! within the ocean, and is left missing, with a zero mask, if the level is below the bottom.  The three other model
!! points that have the missing input point as a corner are interpolated from the valid corners, by the scheme that
!! the bilinear interpolation of FMS uses for missing corners (with new_missing_handle, as MOM_interp_infra sets).
!!
!! That scheme splits the input cell into four quarters and interpolates bilinearly within the quarter that holds the
!! model point, whose corners are the input point nearest to the model point, the midpoints of the two edges of the
!! cell that meet there and the center of the cell.  The center is the mean of the two corners on the diagonal that
!! has no missing point, and a midpoint whose far end is missing takes the value of the nearest input point.  Each
!! model point here is 3/10 of a cell from the north-eastern corner of its input cell, so 6/10 of a quarter from it.
!! For a field f = c + 0.1 lon + 0.2 lat, with the missing point at 18 E and 28 N:
!!  - At 25 E, 25 N the missing point is the north-western corner, so the north-western corner of the quarter (23 E,
!!    28 N) takes the value at 28 E, 28 N, which is 0.5 too large.  Its weight is 0.6*0.4 = 0.24, so the result is
!!    0.12 too large.
!!  - At 15 E, 35 N the missing point is the south-eastern corner, so the south-eastern corner of the quarter (18 E,
!!    33 N) takes the value at 18 E, 38 N, which is 1.0 too large, with a weight of 0.4*0.6 = 0.24, so the result is
!!    0.24 too large.
!!  - At 25 E, 35 N the missing point is the south-western corner, which is not a corner of the quarter, and the
!!    center of the cell is the mean of the two corners on the other diagonal, so the result is exact.
!! The filled point at 15 E, 25 N is the mean of its four neighbors, two of which are exact, and so is
!! (0.12 + 0.24) / 4 = 0.09 larger than the linear field there.
subroutine test_missing_fill(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: tr_z(:,:,:), mask_z(:,:,:), z_in(:), z_edges_in(:) ! Outputs of the interpolation
  real :: miss_out ! The missing value that is returned [conc]
  real :: expect ! The expected value [conc]
  real :: offset ! The difference between the interpolated value and the linear field [conc]
  integer :: i, j, k, ig, jg

  call remove_files([character(len=60) :: "hregrid_missing.nc"])
  call test_fixture_init(fx, "hregrid_missing")
  ! The levels have interface depths of 0, 250, 1250 and then 2*2000 - 500 = 3500 m, so the third level starts below
  ! the 1000 m bottom.
  call write_linear_file("hregrid_missing.nc", [0., 500., 2000.], .true.)
  call horiz_interp_and_extrap_tracer("hregrid_missing.nc", "tr", 1, fx%G, tr_z, mask_z, z_in, z_edges_in, miss_out, &
                                      scale=1.0, m_to_Z=fx%US%m_to_Z, answer_date=20230101, tr_iter_tol=1.0e-12)
  ! The input point at 18 E and 28 N is the corner that is nearest to the model point at 15 E and 25 N.
  ig = fx%G%isc + 1 ; jg = fx%G%jsc + 1
  do k=1,3 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    expect = linear_value(fx%G%geoLonT(i,j), fx%G%geoLatT(i,j), k)
    if ((i == ig) .and. (j == jg)) then
      if (k < 3) then
        ! The filled value is compared with the expected values of the neighbors, not with what was returned there.
        call check_real(error, tr_z(i,j,k), expect + 0.25*(0.12 + 0.24), thr=1.0e-9, &
                        more="filled point is the mean of its four neighbors")
        call check_real(error, mask_z(i,j,k), 1.0, thr=0.0, more="mask where the data are filled")
      else
        call check_real(error, mask_z(i,j,k), 0.0, thr=0.0, more="mask where the level is below the bottom")
        call check_real(error, tr_z(i,j,k), miss_out, thr=0.0, more="missing value below the bottom")
      endif
    elseif ((i < ig) .or. (i > ig + 1) .or. (j < jg) .or. (j > jg + 1)) then
      call check_real(error, tr_z(i,j,k), expect, thr=1.0e-9, more="data away from the missing point")
      call check_real(error, mask_z(i,j,k), 1.0, thr=0.0, more="mask away from the missing point")
    else
      offset = 0.0
      if ((i == ig + 1) .and. (j == jg)) offset = 0.12
      if ((i == ig) .and. (j == jg + 1)) offset = 0.24
      call check_real(error, tr_z(i,j,k), expect + offset, thr=1.0e-9, &
                      more="data next to the missing point, "//to_string(i-ig)//" east and "//to_string(j-jg)//" north")
      ! These points have valid data at every level, including the one below the bottom.
      call check_real(error, mask_z(i,j,k), 1.0, thr=0.0, more="mask next to the missing point")
    endif
  enddo ; enddo ; enddo
  call test_fixture_end(fx)
  call remove_files([character(len=60) :: "hregrid_missing.nc"])
end subroutine test_missing_fill

!> A wet region that is cut off by land from every valid point at the top level cannot be filled from valid data.
!! The model columns at 15 E and 35 E are land, and as the grid is reentrant in longitude, the columns at 5 E and 25 E
!! are each surrounded by land.  The input data are missing at 18 E, 28 E and 38 E, so the column at 5 E has valid
!! data and the column at 25 E has none.  fill_miss_2d gives the points that it cannot reach the first guess that it is
!! passed, which for the top level is the interpolated field, holding the missing value there.  The mask that is
!! returned is the sum of the masks of the valid points and of the points to fill, which fill_miss_2d is passed with
!! intent(in), so these points have a mask of 1.  The points below them take the values of the level above, and so
!! also hold the missing value with a mask of 1.  The callers treat a positive mask as valid data.
!!
!! A point with a mask of 1 should not hold the missing value, whether the fix is to give such points a mask of 0 or
!! a documented fallback value.  That check fails at the top level, in both the record path and the time-interpolated
!! path, which return the missing value (-1e20) with a mask of 1 at all three points of the isolated column
!! (bug #170).
subroutine test_isolated_region(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(shared_grid_copy) :: gcopy ! A copy of the shared grids
  type(external_field) :: field ! The time-interpolated field
  real, allocatable :: tr_z(:,:,:), mask_z(:,:,:), z_in(:), z_edges_in(:) ! Outputs of the interpolation
  real :: miss_out ! The missing value that is returned [conc]
  integer :: i, j, k, n, ic
  integer :: cal_save ! The calendar type before the test
  character(len=24) :: path ! A description of the path through the code

  cal_save = get_calendar_type()
  call set_calendar_type(GREGORIAN)
  call remove_files([character(len=60) :: "hregrid_isolated.nc", "hregrid_isolated_time.nc"])
  call test_fixture_init(fx, "hregrid_isolated")
  call time_interp_external_init()
  call save_shared_grid(fx, gcopy)
  do j=fx%G%jsd,fx%G%jed
    fx%G%mask2dT(fx%G%isc+1,j) = 0.0 ; fx%G%mask2dT(fx%G%isc+3,j) = 0.0
  enddo
  call pass_var(fx%G%mask2dT, fx%G%Domain)
  call write_linear_file("hregrid_isolated.nc", [0., 100.], .false., missing_lons=[3, 4, 5])
  call write_linear_file("hregrid_isolated_time.nc", [0., 100.], .false., with_time=.true., missing_lons=[3, 4, 5])
  ic = fx%G%isc + 2  ! The isolated column, at 25 E
  do n=1,2
    if (n == 1) then
      path = "record of a file"
      call horiz_interp_and_extrap_tracer("hregrid_isolated.nc", "tr", 1, fx%G, tr_z, mask_z, z_in, z_edges_in, &
                                          miss_out, scale=1.0, m_to_Z=fx%US%m_to_Z, answer_date=20230101, &
                                          tr_iter_tol=1.0e-12)
    else
      path = "time-interpolated field"
      field = init_external_field("hregrid_isolated_time.nc", "tr")
      call horiz_interp_and_extrap_tracer(field, fx%Time, fx%G, tr_z, mask_z, z_in, z_edges_in, miss_out, &
                                          scale=1.0, m_to_Z=fx%US%m_to_Z, answer_date=20230101, tr_iter_tol=1.0e-12)
    endif
    do k=1,2 ; do j=fx%G%jsc,fx%G%jec
      i = fx%G%isc
      call check_real(error, tr_z(i,j,k), linear_value(fx%G%geoLonT(i,j), fx%G%geoLatT(i,j), k), thr=1.0e-9, &
                      more="value in the column with valid data, "//trim(path))
      call check_real(error, mask_z(i,j,k), 1.0, thr=0.0, more="mask in the column with valid data, "//trim(path))
      do i=fx%G%isc+1,fx%G%isc+3,2
        call check_real(error, tr_z(i,j,k), 0.0, thr=0.0, more="value on land, "//trim(path))
        call check_real(error, mask_z(i,j,k), 0.0, thr=0.0, more="mask on land, "//trim(path))
      enddo
    enddo ; enddo
    do j=fx%G%jsc,fx%G%jec
      call check(error, (mask_z(ic,j,1) == 1.0) .and. (abs(tr_z(ic,j,1) - miss_out) <= abs(1.0e-6*miss_out)), &
                 .false., more="a point of the isolated region with a mask of 1 holds the missing value, "// &
                 trim(path)//" (bug #170)")
    enddo
  enddo
  call restore_shared_grid(fx, gcopy)
  call set_calendar_type(cal_save)
  call test_fixture_end(fx)
  call remove_files([character(len=60) :: "hregrid_isolated.nc", "hregrid_isolated_time.nc"])
end subroutine test_isolated_region

!> Data that are already on the model grid are returned as they are, apart from a missing value, which is replaced by
!! the mean of the four neighbors
subroutine test_ongrid(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: tr_z(:,:,:), mask_z(:,:,:), z_in(:), z_edges_in(:) ! Outputs of the interpolation
  real :: data(4,3,2,1) ! The data in the file [conc]
  real :: miss_out ! The missing value that is returned [conc]
  real :: expect ! The expected value [conc]
  integer :: i, j, k, n

  call remove_files([character(len=60) :: "hregrid_ongrid.nc"])
  call test_fixture_init(fx, "hregrid_ongrid")
  do k=1,2 ; do j=1,3 ; do i=1,4
    data(i,j,k,1) = real(i*i) + 3.0*real(j) + 0.5*real(k)
  enddo ; enddo ; enddo
  data(2,2,1,1) = missing
  call write_lonlatz_file("hregrid_ongrid.nc", [5., 15., 25., 35.], [15., 25., 35.], [0., 100.], &
                          [character(len=8) :: "tr"], data, missing)
  do n=1,2
    call horiz_interp_and_extrap_tracer("hregrid_ongrid.nc", "tr", 1, fx%G, tr_z, mask_z, z_in, z_edges_in, miss_out, &
                                        scale=1.0, m_to_Z=fx%US%m_to_Z, ongrid=.true., tr_iter_tol=1.0e-12, &
                                        answer_date=merge(20230101, 20181231, n == 1))
    do k=1,2 ; do j=1,3 ; do i=1,4
      expect = data(i,j,k,1)
      ! The missing point has the mean of the four points that are next to it: (1,2), (3,2), (2,1) and (2,3), which
      ! is (1 + 9 + 4 + 4) / 4 for the i-dependence and the mean of 3 j + 0.5 k.
      if ((i == 2) .and. (j == 2) .and. (k == 1)) expect = 0.25*(1.0 + 9.0 + 2.0*4.0) + 3.0*2.0 + 0.5
      call check_real(error, tr_z(fx%G%isc+i-1, fx%G%jsc+j-1, k), expect, thr=1.0e-9, &
                      more="value of data that are on the model grid")
      call check_real(error, mask_z(fx%G%isc+i-1, fx%G%jsc+j-1, k), 1.0, thr=0.0, more="mask of data on the grid")
    enddo ; enddo ; enddo
  enddo
  call test_fixture_end(fx)
  call remove_files([character(len=60) :: "hregrid_ongrid.nc"])
end subroutine test_ongrid

!> A field that is opened as an external, time-interpolated field is regridded in the same way as a record of a file,
!! with the same levels and values for the file with one record in time, and with missing values handled in the same
!! way, and data that are on the model grid are only scaled.
subroutine test_external_field(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(external_field) :: field ! The time-interpolated field
  real, allocatable :: tr_z(:,:,:), mask_z(:,:,:), z_in(:), z_edges_in(:) ! Outputs of the interpolation
  real, allocatable :: tr_rec(:,:,:), mask_rec(:,:,:), z_rec(:), edges_rec(:) ! Outputs for the file record
  real :: miss_out, miss_rec ! The missing values that are returned [conc]
  real :: data(4,3,2,1) ! The data on the model grid [conc]
  real :: expect ! The expected mask [nondim]
  integer :: i, j, k, n
  integer :: cal_save ! The calendar type before the test

  cal_save = get_calendar_type()
  call set_calendar_type(GREGORIAN)
  call remove_files([character(len=60) :: "hregrid_external.nc", &
                    "hregrid_external_grid.nc", "hregrid_external_rec.nc"])
  call test_fixture_init(fx, "hregrid_external")
  call time_interp_external_init()
  call write_linear_file("hregrid_external.nc", [0., 500., 2000.], .true., with_time=.true.)
  call write_linear_file("hregrid_external_rec.nc", [0., 500., 2000.], .true.)
  field = init_external_field("hregrid_external.nc", "tr")
  call horiz_interp_and_extrap_tracer(field, fx%Time, fx%G, tr_z, mask_z, z_in, z_edges_in, miss_out, &
                                      scale=1.0, m_to_Z=fx%US%m_to_Z, answer_date=20230101, tr_iter_tol=1.0e-12)
  call horiz_interp_and_extrap_tracer("hregrid_external_rec.nc", "tr", 1, fx%G, tr_rec, mask_rec, z_rec, edges_rec, &
                                      miss_rec, scale=1.0, m_to_Z=fx%US%m_to_Z, answer_date=20230101, &
                                      tr_iter_tol=1.0e-12)
  call check(error, size(tr_z, 3), 3, more="number of levels of the time-interpolated field")
  call check_real_array(error, z_in * fx%US%Z_to_m, [0., 500., 2000.], thr=1.0e-9, more="levels of the field")
  call check_real_array(error, z_edges_in * fx%US%Z_to_m, [0., 250., 1250., 3500.], thr=1.0e-9, &
                        more="interfaces of the levels, the last being twice the last level less the one above")
  call check_real(error, miss_out, miss_rec, thr=0.0, more="missing value of the field")
  ! The values are also those of the linear field at the model points that are away from the missing input point.
  do k=1,3
    call check_real(error, tr_z(fx%G%isc,fx%G%jsc,k), linear_value(fx%G%geoLonT(fx%G%isc,fx%G%jsc), &
                    fx%G%geoLatT(fx%G%isc,fx%G%jsc), k), thr=1.0e-9, &
                    more="time-interpolated value of a linear field, level "//to_string(k))
  enddo
  do k=1,3 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, tr_z(i,j,k), tr_rec(i,j,k), thr=1.0e-12, more="time-interpolated and record values agree")
    call check_real(error, mask_z(i,j,k), mask_rec(i,j,k), thr=0.0, more="time-interpolated and record masks agree")
  enddo ; enddo ; enddo

  ! Data that are on the model grid are only scaled, and are not interpolated, filled or homogenized.  With a date
  ! before 2019 the mask is not set, and a missing value always has a zero mask.  Note that homogenize is ignored here
  ! (MOM_horizontal_regridding.F90 does not homogenize the data in the on-grid branch of the time-interpolated
  ! routine), while the routine for a record of a file does homogenize data that are on the model grid when asked to.
  ! This test records the current behavior of the time-interpolated routine, not a documented intent.
  do k=1,2 ; do j=1,3 ; do i=1,4
    data(i,j,k,1) = real(i*i) + 3.0*real(j) + 0.5*real(k)
  enddo ; enddo ; enddo
  data(2,2,2,1) = missing
  call write_lonlatz_file("hregrid_external_grid.nc", [5., 15., 25., 35.], [15., 25., 35.], [0., 100.], &
                          [character(len=8) :: "tr"], data, missing, with_time=.true.)
  field = init_external_field("hregrid_external_grid.nc", "tr", MOM_domain=fx%G%Domain)
  do n=1,2
    call horiz_interp_and_extrap_tracer(field, fx%Time, fx%G, tr_z, mask_z, z_in, z_edges_in, miss_out, &
                                        scale=2.0, spongeOngrid=.true., m_to_Z=fx%US%m_to_Z, &
                                        answer_date=merge(20230101, 20181231, n == 1), homogenize=.true.)
    do k=1,2 ; do j=1,3 ; do i=1,4
      call check_real(error, tr_z(fx%G%isc+i-1, fx%G%jsc+j-1, k), 2.0*data(i,j,k,1), thr=1.0e-12, rel=.true., &
                      more="scaled values of a time-interpolated field on the model grid")
      expect = merge(1.0, 0.0, (n == 1) .and. (data(i,j,k,1) /= missing))
      call check_real(error, mask_z(fx%G%isc+i-1, fx%G%jsc+j-1, k), expect, thr=0.0, &
                      more="mask of a time-interpolated field on the model grid")
    enddo ; enddo ; enddo
  enddo
  call set_calendar_type(cal_save)
  call test_fixture_end(fx)
  call remove_files([character(len=60) :: "hregrid_external.nc", &
                    "hregrid_external_grid.nc", "hregrid_external_rec.nc"])
end subroutine test_external_field

!> A single point that is missing in the middle of the domain is filled with the mean of its four neighbors, and
!! the other points are not changed
subroutine test_fill_single(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: aout(:,:), good(:,:), fill(:,:), prev(:,:), orig(:,:) ! Fields on the model grid [conc]
  integer :: i, j, n, ig, jg

  call test_fixture_init(fx, "fill_single")
  call fill_arrays(fx, aout, good, fill, prev, orig)
  ig = fx%G%isc + 1 ; jg = fx%G%jsc + 1
  good(ig,jg) = 0.0 ; fill(ig,jg) = 1.0 ; aout(ig,jg) = -999.0
  do n=1,2
    aout(ig,jg) = -999.0
    call fill_miss_2d(aout, good, fill, prev, fx%G, 1.0e-13, answer_date=merge(20230101, 20181231, n == 1))
    ! For the field i**2 + j, the mean of the four neighbors is i**2 + 1/2 + j.
    call check_real(error, aout(ig,jg), real(ig*ig) + 0.5 + real(jg), thr=1.0e-12, &
                    more="single gap is the mean of neighbors")
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      if ((i /= ig) .or. (j /= jg)) call check_real(error, aout(i,j), orig(i,j), thr=0.0, more="valid points are kept")
    enddo ; enddo
  enddo
  call test_fixture_end(fx)
end subroutine test_fill_single

!> Two neighboring missing points are first filled with the means of their other three neighbors, and then smoothed to
!! the steady solution in which each is the mean of its four neighbors, which is a pair of linear equations
subroutine test_fill_pair(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: aout(:,:), good(:,:), fill(:,:), prev(:,:), orig(:,:) ! Fields on the model grid [conc]
  real :: g_sum, h_sum ! The sums of the three valid neighbors of the first and second missing points [conc]
  integer :: n, ig, jg

  call test_fixture_init(fx, "fill_pair")
  call fill_arrays(fx, aout, good, fill, prev, orig)
  ig = fx%G%isc + 1 ; jg = fx%G%jsc + 1
  good(ig:ig+1,jg) = 0.0 ; fill(ig:ig+1,jg) = 1.0
  g_sum = orig(ig-1,jg) + orig(ig,jg-1) + orig(ig,jg+1)
  h_sum = orig(ig+2,jg) + orig(ig+1,jg-1) + orig(ig+1,jg+1)
  do n=1,2
    aout(:,:) = orig(:,:)
    aout(ig:ig+1,jg) = -999.0
    call fill_miss_2d(aout, good, fill, prev, fx%G, 1.0e-14, answer_date=merge(20230101, 20181231, n == 1))
    ! The steady solution has 4 a1 = g_sum + a2 and 4 a2 = h_sum + a1.
    call check_real(error, aout(ig,jg), (4.0*g_sum + h_sum) / 15.0, thr=1.0e-10, more="first of a pair of gaps")
    call check_real(error, aout(ig+1,jg), (4.0*h_sum + g_sum) / 15.0, thr=1.0e-10, more="second of a pair of gaps")
  enddo
  call test_fixture_end(fx)
end subroutine test_fill_pair

!> Points that no valid point can reach take the previous values, which are then smoothed along with the other filled
!! points, for at most num_pass passes with the relaxation coefficient relc.
!!
!! In the first case no point is valid and the previous value is uniform, so the smoothing changes nothing.  In the
!! second, the first column (i = isc) is valid apart from its middle point, the second and fourth columns are neither
!! valid nor to be filled, which cuts off the third column, as the grid is reentrant in longitude, and every point of
!! the third column is to be filled.  The middle point of the first column is filled from its valid neighbors to the
!! north and south (in the first pass of the flood fill, so the previous values are only used in the second), and the
!! smoothing does not change it, as it is their mean.  The third column takes the previous values p = (1, 4, 10) from
!! south to north, and is smoothed as a column with no flux through its ends (the points beyond it are neither valid
!! nor filled), with a change of relc times the sum of the differences from its neighbors in each pass:
!!  - after the first pass with relc = 0.1: (1.3, 4.3, 9.4)
!!  - after the second: (1.3 + 0.1*3.0, 4.3 + 0.1*(1.3 + 9.4 - 8.6), 9.4 + 0.1*(4.3 - 9.4)) = (1.6, 4.51, 8.89)
!! With the default of 10000 passes and a tolerance of 1e-13, the column would instead converge to its mean of 5.
subroutine test_fill_prev(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: aout(:,:), good(:,:), fill(:,:), prev(:,:), orig(:,:) ! Fields on the model grid [conc]
  real :: expect(3) ! The expected values in the isolated column [conc]
  integer :: i, j, is, js

  call test_fixture_init(fx, "fill_prev")
  is = fx%G%isc ; js = fx%G%jsc
  call fill_arrays(fx, aout, good, fill, prev, orig)
  good(:,:) = 0.0 ; fill(:,:) = 0.0
  fill(fx%G%isc:fx%G%iec, fx%G%jsc:fx%G%jec) = 1.0
  prev(:,:) = 7.0 ; aout(:,:) = -999.0
  call fill_miss_2d(aout, good, fill, prev, fx%G, 1.0e-13, num_pass=50, relc=0.1, debug=.false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, aout(i,j), 7.0, thr=1.0e-12, more="points with no valid neighbors take the previous value")
  enddo ; enddo

  call fill_arrays(fx, aout, good, fill, prev, orig)
  ! The masks are set on the whole data domain, with the halos in longitude being copies of the reentrant columns
  ! and those beyond the northern and southern walls being neither valid nor filled.
  good(:,:) = 0.0 ; fill(:,:) = 0.0
  do j=js,js+2
    good(is,j) = 1.0 ; good(is+4,j) = 1.0
    fill(is+2,j) = 1.0 ; fill(is-2,j) = 1.0
  enddo
  good(is,js+1) = 0.0 ; good(is+4,js+1) = 0.0
  fill(is,js+1) = 1.0 ; fill(is+4,js+1) = 1.0
  aout(is,js+1) = -999.0 ; aout(is+2,js:js+2) = -999.0
  prev(:,:) = -1.0 ; prev(is+2,js:js+2) = [1.0, 4.0, 10.0]
  call fill_miss_2d(aout, good, fill, prev, fx%G, 1.0e-13, num_pass=2, relc=0.1, answer_date=20230101)
  expect(:) = [1.6, 4.51, 8.89]
  do j=js,js+2
    call check_real(error, aout(is+2,j), expect(j-js+1), thr=1.0e-12, &
                    more="isolated point that takes the previous value and is smoothed, "//to_string(j-js+1))
    if (j /= js+1) call check_real(error, aout(is,j), orig(is,j), thr=0.0, more="valid point is kept")
  enddo
  call check_real(error, aout(is,js+1), 0.5*(orig(is,js) + orig(is,js+2)), thr=1.0e-12, &
                  more="point filled from its valid neighbors to the north and south")
  do j=js,js+2
    call check_real(error, aout(is+1,j), orig(is+1,j), thr=0.0, more="point that is neither valid nor filled")
    call check_real(error, aout(is+3,j), orig(is+3,j), thr=0.0, more="point that is neither valid nor filled")
  enddo
  call test_fixture_end(fx)
end subroutine test_fill_prev

!> Allocate fields on the model grid with the values i**2 + j, to be used by the tests of filling
subroutine fill_arrays(fx, aout, good, fill, prev, orig)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  real, allocatable, intent(out) :: aout(:,:) !< The field to fill [conc]
  real, allocatable, intent(out) :: good(:,:) !< The mask of valid points [nondim]
  real, allocatable, intent(out) :: fill(:,:) !< The mask of points to fill [nondim]
  real, allocatable, intent(out) :: prev(:,:) !< The values to use if no neighbor is valid [conc]
  real, allocatable, intent(out) :: orig(:,:) !< A copy of the values in the field before filling [conc]
  integer :: i, j

  allocate(aout(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(good(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1.0)
  allocate(fill(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(prev(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0)
  allocate(orig(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    aout(i,j) = real(i*i) + real(j)
  enddo ; enddo
  orig(:,:) = aout(:,:)
end subroutine fill_arrays

!> The weighted mean replaces every point, with the weights of the grid mask if none are given, the sums being
!! non-reproducing before 2023 and reproducing after, and a temporary scale factor of zero gives zero.
!!
!! The reproducing sums are taken of the field and weights after undoing their scaling with tmp_scale and wt_unscale,
!! and the scaling is restored in the result, so the mean does not depend on these factors as long as the scaled and
!! unscaled values are within the range of the extended fixed-point numbers of the reproducing sums, whose smallest
!! unit is 2**-138.  A field and weights that are 2**-150 times the values above have their products (of order
!! 2**-300) and weights rounded to 0 if they are summed without unscaling them by 2**150 each, so that the mean would
!! be 0, but they are summed exactly once they are unscaled.
subroutine test_homogenize(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: field(:,:), orig(:,:), wts(:,:) ! A field [conc] and weights [nondim]
  real, allocatable :: tiny_wts(:,:) ! Weights in rescaled units [B ~> 1]
  real :: wsum, fsum ! The sums of the weights [nondim] and of the weighted field [conc]
  real :: tiny_scale ! The factor that the field and the weights are rescaled by [A conc-1 ~> 1] and [B ~> 1]
  real :: big_scale  ! The factor that undoes the rescaling of the field and the weights [conc A-1 ~> 1] and [B-1 ~> 1]
  integer :: i, j, n

  call test_fixture_init(fx, "homogenize")
  allocate(orig(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(wts(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(field(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  wsum = 0.0 ; fsum = 0.0
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    orig(i,j) = real(i) + 10.0*real(j)
    if (i <= fx%G%isc + 1) wts(i,j) = 1.0 + real(j - fx%G%jsc)
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    wsum = wsum + wts(i,j) ; fsum = fsum + wts(i,j)*orig(i,j)
  enddo ; enddo
  do n=1,2
    field(:,:) = orig(:,:)
    call homogenize_field(field, fx%G, weights=wts, answer_date=merge(20230101, 20181231, n == 1))
    call check_real(error, field(fx%G%isc,fx%G%jsc), fsum / wsum, thr=1.0e-10, more="weighted mean")
    call check_real(error, field(fx%G%iec,fx%G%jec), fsum / wsum, thr=1.0e-10, more="every point has the mean")
  enddo

  ! A temporary scale of 0.5 with reproducing sums gives the same mean, as the unscaling is undone in the result.  This
  ! alone does not show that the unscaling is applied, which the next case does.
  field(:,:) = orig(:,:)
  call homogenize_field(field, fx%G, tmp_scale=0.5, weights=wts, answer_date=20230101)
  call check_real(error, field(fx%G%isc,fx%G%jsc), fsum / wsum, thr=1.0e-10, more="weighted mean with a scale of 0.5")

  ! The scaling of the field and weights is undone before the reproducing sums are taken.
  tiny_scale = 2.0**(-150) ; big_scale = 2.0**150
  allocate(tiny_wts(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  tiny_wts(:,:) = tiny_scale * wts(:,:)
  field(:,:) = tiny_scale * orig(:,:)
  call homogenize_field(field, fx%G, tmp_scale=big_scale, weights=tiny_wts, answer_date=20230101, &
                        wt_unscale=big_scale)
  call check_real(error, field(fx%G%isc,fx%G%jsc), tiny_scale * (fsum / wsum), rel=.true., thr=1.0e-14, &
                  more="weighted mean of a field and weights that are too small to sum without unscaling them")
  call check_real(error, field(fx%G%iec,fx%G%jec), tiny_scale * (fsum / wsum), rel=.true., thr=1.0e-14, &
                  more="every point has the weighted mean of the rescaled field")

  ! The grid mask is the weight if none are given.  All of the points in the grid are ocean points.
  field(:,:) = orig(:,:)
  call homogenize_field(field, fx%G)
  fsum = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec ; fsum = fsum + orig(i,j) ; enddo ; enddo
  call check_real(error, field(fx%G%isc,fx%G%jsc), fsum / 12.0, thr=1.0e-10, more="mean with the grid mask")

  ! A temporary scale of zero, which is a request to reverse a scaling by zero, gives zero.
  field(:,:) = orig(:,:)
  call homogenize_field(field, fx%G, tmp_scale=0.0, weights=wts, answer_date=20230101)
  call check_real(error, field(fx%G%isc,fx%G%jsc), 0.0, thr=0.0, more="zero temporary scale")
  call test_fixture_end(fx)
end subroutine test_homogenize

!> The statistics routine writes the minimum and maximum of the values that are not missing, on the computational
!! domain or on the whole array, in the units given by unscale.  It only writes a message, through the standard output
!! unit, so the test connects that unit to a scratch file while the routine runs, reads the line back, and then
!! connects the unit to the standard output again.
subroutine test_mystats(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: field(:,:) ! A field [conc]
  character(len=200) :: line ! The line that is written
  integer :: i, j

  call test_fixture_init(fx, "mystats")
  ! The halo has a valid value that is below every value in the computational domain, and the point with the largest
  ! value of i + j in the computational domain is missing.
  allocate(field(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-50.0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec ; field(i,j) = real(i + j) ; enddo ; enddo
  field(fx%G%iec,fx%G%jec) = missing

  call mystats_line(field, missing, fx, 1, "unit test", line, unscale=2.0, full_halo=.false.)
  call check(error, index(line, "Level=1 unit test") > 0, .true., more="the level and the label are written")
  ! The extremes of i + j on the computational domain, leaving out the missing point, times the unscaling factor.
  call check_real(error, number_after(line, "min="), 2.0*real(fx%G%isc + fx%G%jsc), thr=1.0e-12, &
                  more="minimum on the computational domain, unscaled")
  call check_real(error, number_after(line, "max="), 2.0*real(fx%G%iec + fx%G%jec - 1), thr=1.0e-12, &
                  more="maximum on the computational domain without the missing point, unscaled")

  call mystats_line(field, missing, fx, 2, "unit test with the halos", line, full_halo=.true.)
  call check(error, index(line, "Level=2 unit test with the halos") > 0, .true., more="the level and the label")
  call check_real(error, number_after(line, "min="), -50.0, thr=1.0e-12, more="minimum including the halos")
  call check_real(error, number_after(line, "max="), real(fx%G%iec + fx%G%jec - 1), thr=1.0e-12, &
                  more="maximum including the halos")
  call test_fixture_end(fx)
end subroutine test_mystats

!> Call myStats with the standard output unit connected to a scratch file, and return the last line that it writes
subroutine mystats_line(field, miss, fx, k, mesg, line, unscale, full_halo)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  real,              intent(in)  :: field(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed) !< A field [conc]
  real,              intent(in)  :: miss !< The missing value [conc]
  integer,           intent(in)  :: k    !< The level to report
  character(len=*),  intent(in)  :: mesg !< The label of the message
  character(len=*),  intent(out) :: line !< The last line that is written
  real,    optional, intent(in)  :: unscale !< The unscaling factor for the output [nondim]
  logical, optional, intent(in)  :: full_halo !< If true, use the whole array
  ! Local variables
  character(len=*), parameter :: filename = "hregrid_mystats.out" ! The scratch file
  character(len=256) :: out_name ! The file that the output unit was connected to
  character(len=200) :: buffer ! A line that is read
  logical :: named ! True if the output unit has a name
  logical :: exists ! True if the name of the output unit is that of a file
  integer :: out_unit, unit, ios

  out_unit = stdout()
  out_name = ''
  inquire(unit=out_unit, named=named)
  if (named) inquire(unit=out_unit, name=out_name)
  flush(out_unit)
  close(out_unit)
  call remove_file(filename)
  open(unit=out_unit, file=filename, status='replace', action='write')
  call myStats(field, miss, fx%G, k, mesg, unscale=unscale, full_halo=full_halo)
  close(out_unit)
  ! The unit is reconnected to the file that it was connected to, and it appends to it so that output that was
  ! redirected to a file is not overwritten.  A pipe cannot be positioned, so it is reconnected as it is.
  ! A preconnected unit may have a name that is not that of a file, such as "stdout".
  exists = .false. ; if (len_trim(out_name) > 0) inquire(file=trim(out_name), exist=exists)
  if (.not.exists) out_name = '/dev/stdout'
  open(unit=out_unit, file=trim(out_name), status='old', action='write', position='append', iostat=ios)
  if (ios /= 0) open(unit=out_unit, file=trim(out_name), status='old', action='write')
  line = ''
  open(newunit=unit, file=filename, status='old', action='read')
  do
    read(unit, '(a)', iostat=ios) buffer
    if (ios /= 0) exit
    line = buffer
  enddo
  close(unit, status='delete')
end subroutine mystats_line

!> Return the first number that follows a label on a line of output, or a very large number if there is none
real function number_after(line, label)
  character(len=*), intent(in) :: line  !< A line of output
  character(len=*), intent(in) :: label !< The text that precedes the number
  integer :: p, ios

  number_after = huge(1.0)
  p = index(line, label)
  if (p == 0) return
  read(line(p+len(label):), *, iostat=ios) number_after
  if (ios /= 0) number_after = huge(1.0)
end function number_after

end module MOM_horizontal_regridding_tests
