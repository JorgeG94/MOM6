! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the initialization of a tracer from a file in depth space, in MOM_tracer_initialization_from_Z.
!!
!! The grid is a spherical one with 4 x 3 cells of 10 degrees, centered at longitudes 5, 15, 25 and 35 degrees and at
!! latitudes 15, 25 and 35 degrees, with 5 layers in a column of 1000 m.  Most files have 100 m levels with their
!! centers at 50 m, 150 m and so on, and a tracer whose value is v = 20 - 0.01 z, with z the depth of the center of
!! the level in m.  The levels of a file are the cells between the midpoints of the depths of its levels, from the
!! surface down to the bottom of the ocean, where the last one that reaches it is cut.  The remapping drops the
!! cells below the bottom, so the last level that is left is the bottom cell of the reconstruction.
!!
!! With layers of 200 m, which fit two levels each, the value of a layer is the mean of the values of its two levels,
!! whatever the reconstruction.  The layers of 50, 80, 340, 480 and 50 m, with interfaces at 50, 130, 470 and 950 m,
!! cut the levels, so their values depend on the reconstruction.  For PCM, the value of a layer is the mean of the
!! values of the levels weighted by their overlap with the layer.  PLM reproduces the linear profile, except in the
!! first and the last levels, which are the boundary cells and are constant, as there is no extrapolation at the
!! boundaries.  For the profile above, with levels between 0, 100, ..., 900 and 1000 m, PLM gives the layers
!! 19.5 (in the first level), (50 * 19.5 + 30 * 18.85) / 80 (the profile at 115 m from 100 to 130 m),
!! 17.0 (the profile at 300 m), (430 * 13.15 + 50 * 10.5) / 480 (the profile at 685 m from 470 to 900 m)
!! and 10.5 (in the last level).
module MOM_tracer_initialization_from_Z_tests

use MOM_init_test_files, only : write_lonlatz_file
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real, remove_files, nc_check
use MOM_tracer_initialization_from_Z, only : MOM_initialize_tracer_from_Z
use netcdf, only : nf90_open, nf90_inq_varid, nf90_put_var, nf90_close, NF90_WRITE
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_record_tests

real, parameter :: missing = -1.0e20 !< The missing value of the files [conc]
!> The thicknesses of the layers that cut the levels in a column of 1000 m [m]
real, parameter :: h_cut(5) = [50.0, 80.0, 340.0, 480.0, 50.0]
!> The values of the profile of the files with 100 m levels in the layers of h_cut with PLM [conc]
real, parameter :: plm_cut(5) = [19.5, (50.0*19.5 + 30.0*18.85) / 80.0, 17.0, (430.0*13.15 + 50.0*10.5) / 480.0, &
                                 10.5]

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("without remapping the missing values with the unit conversion are replaced", test_no_remap), &
    new_unittest("a tracer is remapped to layers that cut the levels, with the scheme that is asked", test_remap), &
    new_unittest("a tracer is remapped to layers whose thickness is in height units", test_remap_z_units), &
    new_unittest("a file that is deeper than the ocean is cut at the bottom of each column", test_deep_file), &
    new_unittest("a file that is shallower than the ocean is extended with its last value", test_shallow_file), &
    new_unittest("columns with different depths and tracers use their own levels", test_columns), &
    new_unittest("a tracer on the model grid is homogenized to its mean if asked", test_homogenize), &
    new_unittest("Z_INIT_HOMOGENIZE homogenizes the tracer unless homogenize is false", test_homogenize_param), &
    new_unittest("missing data are filled in the ocean and land is set to zero", test_missing) ]
end subroutine collect_tests

!> Collect the tests of the record that is read, which fail until the record is read (#358)
subroutine collect_record_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("the record src_var_record of the file is read", test_record) ]
end subroutine collect_record_tests

!> The value of the profile of the files, 20 - 0.01 z, at the depth z [conc]
real function profile(z)
  real, intent(in) :: z !< The depth [m]

  profile = 20.0 - 0.01*z
end function profile

!> The mean over the depths from top to bot of a piecewise constant profile, with the value vals(l) between the
!! depths edges(l) and edges(l+1), which is the value of a layer remapped with PCM [conc]
real function overlap_mean(edges, vals, top, bot)
  real, intent(in) :: edges(:) !< The depths of the edges of the cells, one more than the values [m]
  real, intent(in) :: vals(:)  !< The values of the cells [conc]
  real, intent(in) :: top      !< The depth of the top of the layer [m]
  real, intent(in) :: bot      !< The depth of the bottom of the layer [m]
  real :: sum_val ! The integral of the profile over the layer [conc m]
  integer :: l

  sum_val = 0.0
  do l=1,size(vals)
    sum_val = sum_val + max(0.0, min(bot, edges(l+1)) - max(top, edges(l))) * vals(l)
  enddo
  overlap_mean = sum_val / (bot - top)
end function overlap_mean

!> The values of the profile of the files with 100 m levels in the layers of thicknesses h_lay remapped with PCM,
!! with the last level cut at the bottom of the column [conc]
function pcm_layers(h_lay) result(vals)
  real, intent(in) :: h_lay(:) !< The thicknesses of the layers [m]
  real :: vals(size(h_lay))    ! The values of the layers [conc]
  real :: edges(11)  ! The depths of the edges of the levels to 1000 m [m]
  real :: lev(10)    ! The values of the levels [conc]
  real :: top        ! The depth of the top of a layer [m]
  integer :: k

  edges = [(100.0*real(k-1), k=1,11)]
  lev = [(profile(100.0*real(k) - 50.0), k=1,10)]
  top = 0.0
  do k=1,size(h_lay)
    vals(k) = overlap_mean(edges, lev, top, top + h_lay(k))
    top = top + h_lay(k)
  enddo
end function pcm_layers

!> Write a file with a tracer "tr" on levels that are 100 m thick, with the values 20 - 0.01 z + amp (i - 1)
!! + amp_j (j - 1) for the level whose center is at z, and the i-th longitude and j-th latitude of the file.  The file
!! is on the horizontal grid of the model if on_grid is true, and otherwise has 6 x 9 points at -2, 8, ..., 48
!! degrees east and -2, 8, ..., 78 degrees north.
subroutine write_tracer_file(filename, nlev, on_grid, amp, amp_j)
  character(len=*), intent(in) :: filename !< The name of the file to write
  integer,          intent(in) :: nlev     !< The number of levels
  logical,          intent(in) :: on_grid  !< If true, the horizontal grid is that of the model
  real,             intent(in) :: amp      !< The increase of the tracer per point to the east [conc]
  real,   optional, intent(in) :: amp_j    !< The increase of the tracer per point to the north [conc]
  ! Local variables
  real :: lon(6), lat(9) ! The longitudes and latitudes of the data [degrees_E] and [degrees_N]
  real :: z(nlev) ! The depths of the levels [m]
  real :: dv_j    ! The increase of the tracer per point to the north [conc]
  real, allocatable :: data(:,:,:,:) ! The data in the file [conc]
  integer :: i, j, k, ni, nj

  call remove_files([filename])
  dv_j = 0.0 ; if (present(amp_j)) dv_j = amp_j
  z = [(100.0*real(k) - 50.0, k=1,nlev)]
  if (on_grid) then
    ni = 4 ; nj = 3
    lon(1:4) = [5., 15., 25., 35.] ; lat(1:3) = [15., 25., 35.]
  else
    ni = 6 ; nj = 9
    lon = [(10.0*real(i-1) - 2.0, i=1,6)]
    lat = [(10.0*real(j-1) - 2.0, j=1,9)]
  endif
  allocate(data(ni, nj, nlev, 1))
  do k=1,nlev ; do j=1,nj ; do i=1,ni
    data(i,j,k,1) = profile(z(k)) + (amp*real(i-1) + dv_j*real(j-1))
  enddo ; enddo ; enddo
  call write_lonlatz_file(filename, lon(1:ni), lat(1:nj), z, [character(len=8) :: "tr"], data, missing)
end subroutine write_tracer_file

!> Check that every column of the tracer has the values want, except at a land point, where it is zero.
subroutine check_columns(error, fx, tr, want, land_i, land_j, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type), intent(in) :: fx   !< The test fixture
  real,                    intent(in) :: tr(fx%G%isd:,fx%G%jsd:,:) !< The tracer [conc]
  real,                    intent(in) :: want(:) !< The expected values of the layers [conc]
  integer,                 intent(in) :: land_i !< The i-index of a land point, or 0
  integer,                 intent(in) :: land_j !< The j-index of a land point, or 0
  character(len=*),        intent(in) :: label  !< A description of the case
  integer :: i, j, k

  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if ((i == land_i) .and. (j == land_j)) then
      call check_real(error, tr(i,j,k), 0.0, thr=0.0, more=label//": the tracer over land is zero [conc]")
    else
      call check_real(error, tr(i,j,k), want(k), rel=.true., thr=1.0e-12, more=label//" [conc]")
    endif
  enddo ; enddo ; enddo
end subroutine check_columns

!> With Z_INIT_ALE_REMAPPING = False the tracer is not remapped, and the points of the tracer that have the missing
!! value of the file, times the unit conversion, are set to zero.  What else is done with the tracer is not
!! documented: it is now left as it was, but whether it should be, or whether this should give a warning or an
!! error, is a question (#360), so the other points are only checked to not have been remapped.
subroutine test_no_remap(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable, target :: tr_arr(:,:,:) ! The tracer [conc]
  real, pointer :: tr(:,:,:) => NULL() ! A pointer to the tracer [conc]
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  integer :: i, j, k

  call test_fixture_init(fx, "tracer_Z_no_remap", [character(len=60) :: 'Z_INIT_ALE_REMAPPING = False'])
  call write_tracer_file("trZ_tracer.nc", 10, .false., 0.0)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    allocate(h(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=200.0*GV%m_to_H)
    allocate(tr_arr(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=3.0)
    tr_arr(G%isc,G%jsc,2) = 2.0*missing
    tr => tr_arr
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr", src_var_unit_conversion=2.0)
    do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      if ((i == G%isc) .and. (j == G%jsc) .and. (k == 2)) then
        call check_real(error, tr(i,j,k), 0.0, thr=0.0, &
                        more="the missing value times the unit conversion is replaced by zero [conc]")
      else
        call check(error, abs(tr(i,j,k) - 2.0*profile(200.0*real(k) - 100.0)) > 1.0, &
                   "a tracer is not remapped with Z_INIT_ALE_REMAPPING = False")
      endif
    enddo ; enddo ; enddo
  end associate
  call test_fixture_end(fx)
  call remove_files(["trZ_tracer.nc"])
end subroutine test_no_remap

!> The tracer is remapped to the layers of h_cut with PLM, which is set in the parameter file, with a unit
!! conversion of 2 and with a point of land, which is set to zero, then with PCM, which the remappingScheme
!! argument asks for in place of PLM.  Last, useALEremapping=.false. overrides Z_INIT_ALE_REMAPPING = True.
!! useALEremapping=.true. with Z_INIT_ALE_REMAPPING = False is not used, because the remapping settings are then not
!! set (#359).
subroutine test_remap(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  real, allocatable, target :: tr_arr(:,:,:) ! The tracer [conc]
  real, pointer :: tr(:,:,:) => NULL() ! A pointer to the tracer [conc]
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real :: pcm(5) ! The expected values of the layers with PCM [conc]
  integer :: i, j, k

  call test_fixture_init(fx, "tracer_Z_remap", [character(len=60) :: 'Z_INIT_ALE_REMAPPING = True', &
                         'Z_INIT_REMAPPING_SCHEME = "PLM"'])
  call save_shared_grid(fx, copy)
  call write_tracer_file("trZ_tracer.nc", 10, .false., 0.0)
  pcm = pcm_layers(h_cut)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    G%mask2dT(G%isc+1,G%jsc) = 0.0
    allocate(h(G%isd:G%ied, G%jsd:G%jed, GV%ke))
    do k=1,GV%ke ; h(:,:,k) = h_cut(k)*GV%m_to_H ; enddo
    allocate(tr_arr(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=-5.0)
    tr => tr_arr
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr", src_var_unit_conversion=2.0)
    call check_columns(error, fx, tr_arr, 2.0*plm_cut, G%isc+1, G%jsc, &
                       "remapped with PLM and converted, the layers are 2 (19.5, 19.256, 17, 12.874, 10.5)")
    tr_arr(:,:,:) = -5.0
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr", remappingScheme="PCM")
    call check_columns(error, fx, tr_arr, pcm, G%isc+1, G%jsc, &
                       "remapped with PCM, the layers are the means of the levels weighted by their overlap")
    ! The values of PCM differ from those of PLM in the second and fourth layers, so the checks tell them apart.
    call check(error, abs(pcm(2) - plm_cut(2)) > 1.0e-3, "the second layer differs with PCM and PLM")
    call check(error, abs(pcm(4) - plm_cut(4)) > 1.0e-3, "the fourth layer differs with PCM and PLM")
    tr_arr(:,:,:) = -5.0
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr", useALEremapping=.false.)
    do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      if (G%mask2dT(i,j) > 0.0) &
        call check(error, abs(tr(i,j,k) - plm_cut(k)) > 1.0, &
                   "useALEremapping=.false. overrides Z_INIT_ALE_REMAPPING = True")
    enddo ; enddo ; enddo
  end associate
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
  call remove_files(["trZ_tracer.nc"])
end subroutine test_remap

!> The remapping to layers of 200 m when the layer thicknesses are given in height units, which are converted with
!! the vertical grid of the file.  Then ongrid=.true. with a file of 6 x 9 points whose coordinates are not those
!! of the model grid, and whose tracer increases by 0.1 per point to the east and by 1 per point to the north:
!! the first 4 x 3 points of the file are taken as the values of the 4 x 3 cells of the model, without
!! interpolation, which would give an increase of 0.07 + 1.7 in the first cell.
subroutine test_remap_z_units(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable, target :: tr_arr(:,:,:) ! The tracer [conc]
  real, pointer :: tr(:,:,:) => NULL() ! A pointer to the tracer [conc]
  real, allocatable :: h(:,:,:) ! The layer thicknesses in height units [Z ~> m]
  real :: want(5) ! The expected values of the layers [conc]
  integer :: i, j, k

  call test_fixture_init(fx, "tracer_Z_remap_z", [character(len=60) :: 'Z_INIT_ALE_REMAPPING = True', &
                         'Z_INIT_REMAPPING_USE_OM4_SUBCELLS = False'])
  call write_tracer_file("trZ_tracer.nc", 10, .false., 0.0)
  want = [(profile(200.0*real(k) - 100.0), k=1,5)]
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    allocate(h(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=200.0*US%m_to_Z)
    allocate(tr_arr(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=-5.0)
    tr => tr_arr
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr", h_in_Z_units=.true.)
    call check_columns(error, fx, tr_arr, want, 0, 0, "layers in height units have the profile at their centers")
    call write_tracer_file("trZ_tracer.nc", 10, .false., 0.1, amp_j=1.0)
    tr_arr(:,:,:) = -5.0
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr", h_in_Z_units=.true., &
                                      ongrid=.true.)
    do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      call check_real(error, tr(i,j,k), want(k) + (0.1*real(i - G%isc) + 1.0*real(j - G%jsc)), rel=.true., &
                      thr=1.0e-12, more="with ongrid the points of the file are those of the model [conc]")
    enddo ; enddo ; enddo
  end associate
  call test_fixture_end(fx)
  call remove_files(["trZ_tracer.nc"])
end subroutine test_remap_z_units

!> A file that is deeper than the ocean, with 15 levels to 1500 m, is cut at the bottom of each column.  In the
!! columns of 1000 m, with the layers of h_cut, the level from 900 to 1000 m is the last one, so it is constant and
!! the last layer is 10.5 (it would be 10.25, the profile at 975 m, if the levels below were not cut).  Every second
!! column is 870 m deep, with layers of 50, 80, 340, 350 and 50 m, and its last level is the one from 800 to 870 m,
!! whose value is 11.5, so that its last two layers are (330 * 13.65 + 20 * 11.5) / 350 and 11.5.
subroutine test_deep_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  real, allocatable, target :: tr_arr(:,:,:) ! The tracer [conc]
  real, pointer :: tr(:,:,:) => NULL() ! A pointer to the tracer [conc]
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real :: h_870(5) ! The layer thicknesses in the columns of 870 m [m]
  real :: want_870(5) ! The expected values of the layers in the columns of 870 m [conc]
  integer :: i, j, k

  call test_fixture_init(fx, "tracer_Z_deep", [character(len=60) :: 'Z_INIT_ALE_REMAPPING = True', &
                         'Z_INIT_REMAPPING_SCHEME = "PLM"'])
  call save_shared_grid(fx, copy)
  call write_tracer_file("trZ_tracer.nc", 15, .false., 0.0)
  h_870 = [50.0, 80.0, 340.0, 350.0, 50.0]
  want_870 = [plm_cut(1), plm_cut(2), plm_cut(3), (330.0*13.65 + 20.0*11.5) / 350.0, 11.5]
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    allocate(h(G%isd:G%ied, G%jsd:G%jed, GV%ke))
    do k=1,GV%ke ; h(:,:,k) = h_cut(k)*GV%m_to_H ; enddo
    do j=G%jsc,G%jec ; do i=G%isc,G%iec ; if (mod(i + j, 2) == 1) then
      G%bathyT(i,j) = 870.0*US%m_to_Z - G%Z_ref
      do k=1,GV%ke ; h(i,j,k) = h_870(k)*GV%m_to_H ; enddo
    endif ; enddo ; enddo
    allocate(tr_arr(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=-5.0)
    tr => tr_arr
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr")
    do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      if (mod(i + j, 2) == 1) then
        call check_real(error, tr(i,j,k), want_870(k), rel=.true., thr=1.0e-12, &
                        more="a column of 870 m is cut at 870 m [conc]")
      else
        call check_real(error, tr(i,j,k), plm_cut(k), rel=.true., thr=1.0e-12, &
                        more="a column of 1000 m is cut at 1000 m [conc]")
      endif
    enddo ; enddo ; enddo
  end associate
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
  call remove_files(["trZ_tracer.nc"])
end subroutine test_deep_file

!> A file with 6 levels, to a depth of 600 m, is extended to the bottom of the ocean with the value of its last
!! level, which is 20 - 0.01 * 550 = 14.5 with PCM remapping.  The layers above 600 m are the means of their
!! two levels, 19.0, 17.0 and 15.0 for the first three layers, with the third layer between 400 and 600 m.
subroutine test_shallow_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable, target :: tr_arr(:,:,:) ! The tracer [conc]
  real, pointer :: tr(:,:,:) => NULL() ! A pointer to the tracer [conc]
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]

  call test_fixture_init(fx, "tracer_Z_shallow", [character(len=60) :: 'Z_INIT_ALE_REMAPPING = True', &
                         'Z_INIT_REMAPPING_SCHEME = "PCM"'])
  call write_tracer_file("trZ_tracer.nc", 6, .false., 0.0)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    allocate(h(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=200.0*GV%m_to_H)
    allocate(tr_arr(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=-5.0)
    tr => tr_arr
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr")
    call check_columns(error, fx, tr_arr, [19.0, 17.0, 15.0, 14.5, 14.5], 0, 0, &
                       "a file shallower than the ocean has the value of its last level below it")
  end associate
  call test_fixture_end(fx)
  call remove_files(["trZ_tracer.nc"])
end subroutine test_shallow_file

!> Columns that differ in every way, with PCM set in the parameter file.  The file has 7 uneven levels whose
!! centers are at 15, 45, 155, 285, 515, 785 and 1015 m, so that the edges between them are at 30, 100, 220, 400,
!! 650 and 900 m, with values c(l) that are not linear in depth, plus 0.01 lon + 0.02 lat, which the bilinear
!! interpolation from the 6 x 9 points of the file gives exactly.  The reference height G%Z_ref is 50 m and the
!! depth of the column (i,j), G%bathyT + G%Z_ref, is D = 500 + 100 (i - 1) + 60 (j - 1) m, between 500 and 920 m,
!! so that the levels are cut at different depths.  The layers are 0.1, 0.15, 0.2, 0.25 and 0.3 of D thick.  With
!! PCM, the value of a layer is the mean of the c(l) weighted by the overlaps of the layer with the levels that are
!! cut at D, plus the horizontal variation.
subroutine test_columns(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  real, allocatable, target :: tr_arr(:,:,:) ! The tracer [conc]
  real, pointer :: tr(:,:,:) => NULL() ! A pointer to the tracer [conc]
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real :: lon(6), lat(9) ! The longitudes and latitudes of the data [degrees_E] and [degrees_N]
  real :: z(7)     ! The depths of the centers of the levels [m]
  real :: edges(8) ! The depths of the edges of the levels, cut at the bottom of a column [m]
  real :: c(7)     ! The values of the levels without the horizontal variation [conc]
  real :: frac(5)  ! The thicknesses of the layers as fractions of the depth [nondim]
  real :: data(6,9,7,1) ! The data in the file [conc]
  real :: depth    ! The depth of a column [m]
  real :: top      ! The depth of the top of a layer [m]
  real :: want     ! The expected value of a layer [conc]
  integer :: i, j, k, l

  call test_fixture_init(fx, "tracer_Z_columns", [character(len=60) :: 'Z_INIT_ALE_REMAPPING = True', &
                         'Z_INIT_REMAPPING_SCHEME = "PCM"'])
  call save_shared_grid(fx, copy)
  lon = [(10.0*real(i-1) - 2.0, i=1,6)]
  lat = [(10.0*real(j-1) - 2.0, j=1,9)]
  z = [15.0, 45.0, 155.0, 285.0, 515.0, 785.0, 1015.0]
  c = [20.0, 19.0, 17.5, 16.0, 12.0, 9.0, 8.0]
  frac = [0.1, 0.15, 0.2, 0.25, 0.3]
  do l=1,7 ; do j=1,9 ; do i=1,6
    data(i,j,l,1) = c(l) + (0.01*lon(i) + 0.02*lat(j))
  enddo ; enddo ; enddo
  call write_lonlatz_file("trZ_tracer.nc", lon, lat, z, [character(len=8) :: "tr"], data, missing)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    G%Z_ref = 50.0*US%m_to_Z
    allocate(h(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=0.0)
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      depth = 500.0 + 100.0*real(i - G%isc) + 60.0*real(j - G%jsc)
      G%bathyT(i,j) = depth*US%m_to_Z - G%Z_ref
      do k=1,GV%ke ; h(i,j,k) = (frac(k)*depth)*GV%m_to_H ; enddo
    enddo ; enddo
    allocate(tr_arr(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=-5.0)
    tr => tr_arr
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr")
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      depth = 500.0 + 100.0*real(i - G%isc) + 60.0*real(j - G%jsc)
      edges = min([0.0, 30.0, 100.0, 220.0, 400.0, 650.0, 900.0, 1245.0], depth)
      top = 0.0
      do k=1,GV%ke
        want = overlap_mean(edges, c, top, top + frac(k)*depth) + &
               (0.01*G%geoLonT(i,j) + 0.02*G%geoLatT(i,j))
        call check_real(error, tr(i,j,k), want, rel=.true., thr=1.0e-12, &
                        more="each column is remapped with PCM from its own levels [conc]")
        top = top + frac(k)*depth
      enddo
    enddo ; enddo
  end associate
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
  call remove_files(["trZ_tracer.nc"])
end subroutine test_columns

!> With a file on the model grid whose tracer increases by 0.1 per cell to the east, the tracer keeps that increase
!! without homogenizing, and homogenize=.true. sets every column to the mean, which is the profile plus 0.15.
subroutine test_homogenize(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable, target :: tr_arr(:,:,:) ! The tracer [conc]
  real, pointer :: tr(:,:,:) => NULL() ! A pointer to the tracer [conc]
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  integer :: i, j, k

  call test_fixture_init(fx, "tracer_Z_homog", [character(len=60) :: 'Z_INIT_ALE_REMAPPING = True', &
                         'Z_INIT_HOMOGENIZE = False'])
  call write_tracer_file("trZ_tracer.nc", 10, .true., 0.1)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    allocate(h(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=200.0*GV%m_to_H)
    allocate(tr_arr(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=-5.0)
    tr => tr_arr
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr", ongrid=.true.)
    do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      call check_real(error, tr(i,j,k), profile(200.0*real(k) - 100.0) + 0.1*real(i - G%isc), rel=.true., &
                      thr=1.0e-12, more="without homogenizing the tracer keeps its variation to the east [conc]")
    enddo ; enddo ; enddo
    tr_arr(:,:,:) = -5.0
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr", ongrid=.true., &
                                      homogenize=.true.)
    call check_columns(error, fx, tr_arr, [(profile(200.0*real(k) - 100.0) + 0.15, k=1,5)], 0, 0, &
                       "homogenize=.true. sets the tracer to its mean over the domain")
  end associate
  call test_fixture_end(fx)
  call remove_files(["trZ_tracer.nc"])
end subroutine test_homogenize

!> With Z_INIT_HOMOGENIZE = True and a file on the model grid whose tracer increases by 0.1 per cell to the east
!! and by 1 per cell to the north, the tracer is set to its mean, the profile plus 0.15 + 1.  The mean is a plain
!! mean over the points with data, as the mask of the data is used as the weights, and not weighted by the area of
!! the cells, which is smaller to the north and would give about 0.945 in place of 1.  homogenize=.false. overrides
!! the parameter, so that the tracer keeps its variations.
subroutine test_homogenize_param(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable, target :: tr_arr(:,:,:) ! The tracer [conc]
  real, pointer :: tr(:,:,:) => NULL() ! A pointer to the tracer [conc]
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  integer :: i, j, k

  call test_fixture_init(fx, "tracer_Z_homog_param", [character(len=60) :: 'Z_INIT_ALE_REMAPPING = True', &
                         'Z_INIT_HOMOGENIZE = True'])
  call write_tracer_file("trZ_tracer.nc", 10, .true., 0.1, amp_j=1.0)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    allocate(h(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=200.0*GV%m_to_H)
    allocate(tr_arr(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=-5.0)
    tr => tr_arr
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr", ongrid=.true.)
    call check_columns(error, fx, tr_arr, [(profile(200.0*real(k) - 100.0) + 1.15, k=1,5)], 0, 0, &
                       "Z_INIT_HOMOGENIZE = True sets the tracer to its plain mean over the domain")
    tr_arr(:,:,:) = -5.0
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr", ongrid=.true., &
                                      homogenize=.false.)
    do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      call check_real(error, tr(i,j,k), profile(200.0*real(k) - 100.0) + (0.1*real(i - G%isc) + &
                      1.0*real(j - G%jsc)), rel=.true., thr=1.0e-12, &
                      more="homogenize=.false. overrides Z_INIT_HOMOGENIZE = True [conc]")
    enddo ; enddo ; enddo
  end associate
  call test_fixture_end(fx)
  call remove_files(["trZ_tracer.nc"])
end subroutine test_homogenize_param

!> A file on the model grid with the profile everywhere, except that it has no data below 300 m at a point in the
!! ocean, which is filled from its neighbors and so gets the profile too, and no data at all at a point of land,
!! where the tracer is set to zero.
subroutine test_missing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  real, allocatable, target :: tr_arr(:,:,:) ! The tracer [conc]
  real, pointer :: tr(:,:,:) => NULL() ! A pointer to the tracer [conc]
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real :: data(4,3,10,1) ! The data in the file [conc]
  real :: z(10)  ! The depths of the levels [m]
  integer :: i, j, k

  call test_fixture_init(fx, "tracer_Z_missing", [character(len=60) :: 'Z_INIT_ALE_REMAPPING = True', &
                         'Z_INIT_REMAPPING_SCHEME = "PLM"'])
  call save_shared_grid(fx, copy)
  z = [(100.0*real(k) - 50.0, k=1,10)]
  do k=1,10 ; data(:,:,k,1) = profile(z(k)) ; enddo
  data(3,2,4:10,1) = missing  ! No data below 300 m at the third point of the second row
  data(1,1,:,1) = missing     ! No data at the first point, which is land
  call write_lonlatz_file("trZ_tracer.nc", [5., 15., 25., 35.], [15., 25., 35.], z, [character(len=8) :: "tr"], &
                          data, missing)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    G%mask2dT(G%isc,G%jsc) = 0.0
    allocate(h(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=200.0*GV%m_to_H)
    allocate(tr_arr(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=-5.0)
    tr => tr_arr
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_tracer.nc", "tr", ongrid=.true.)
    call check_columns(error, fx, tr_arr, [(profile(200.0*real(k) - 100.0), k=1,5)], G%isc, G%jsc, &
                       "a point without data below 300 m is filled from its neighbors")
  end associate
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
  call remove_files(["trZ_tracer.nc"])
end subroutine test_missing

!> A file with two records of the profile, the second of which is 100 more than the first: src_var_record=2 should
!! give the second record, both with a file that is interpolated and with one on the model grid.  It gives the first
!! one, as the record is not used in horiz_interp_and_extrap_tracer (#358), so this test fails on
!! purpose until that is fixed.
subroutine test_record(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable, target :: tr_arr(:,:,:) ! The tracer [conc]
  real, pointer :: tr(:,:,:) => NULL() ! A pointer to the tracer [conc]
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  integer :: k

  call test_fixture_init(fx, "tracer_Z_record", [character(len=60) :: 'Z_INIT_ALE_REMAPPING = True'])
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    allocate(h(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=200.0*GV%m_to_H)
    allocate(tr_arr(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=-5.0)
    tr => tr_arr
    call write_record_file("trZ_record.nc", .false.)
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_record.nc", "tr", src_var_record=2)
    call check_columns(error, fx, tr_arr, [(profile(200.0*real(k) - 100.0) + 100.0, k=1,5)], 0, 0, &
                       "src_var_record=2 reads the second record of an interpolated file")
    call write_record_file("trZ_record.nc", .true.)
    tr_arr(:,:,:) = -5.0
    call MOM_initialize_tracer_from_Z(h, tr, G, GV, US, fx%PF, "trZ_record.nc", "tr", src_var_record=2, &
                                      ongrid=.true.)
    call check_columns(error, fx, tr_arr, [(profile(200.0*real(k) - 100.0) + 100.0, k=1,5)], 0, 0, &
                       "src_var_record=2 reads the second record of a file on the model grid")
  end associate
  call test_fixture_end(fx)
  call remove_files(["trZ_record.nc"])
end subroutine test_record

!> Write a file with 10 levels of 100 m and two records of a tracer "tr", the first with the profile and the
!! second with the profile plus 100.
subroutine write_record_file(filename, on_grid)
  character(len=*), intent(in) :: filename !< The name of the file to write
  logical,          intent(in) :: on_grid  !< If true, the horizontal grid is that of the model
  ! Local variables
  real :: lon(6), lat(9) ! The longitudes and latitudes of the data [degrees_E] and [degrees_N]
  real :: z(10) ! The depths of the levels [m]
  real, allocatable :: data(:,:,:,:) ! The data in the file [conc]
  integer :: ncid, var_tr, var_t ! The identifiers of the file and its variables
  integer :: i, j, k, ni, nj

  z = [(100.0*real(k) - 50.0, k=1,10)]
  if (on_grid) then
    ni = 4 ; nj = 3
    lon(1:4) = [5., 15., 25., 35.] ; lat(1:3) = [15., 25., 35.]
  else
    ni = 6 ; nj = 9
    lon = [(10.0*real(i-1) - 2.0, i=1,6)]
    lat = [(10.0*real(j-1) - 2.0, j=1,9)]
  endif
  allocate(data(ni, nj, 10, 1))
  do k=1,10 ; data(:,:,k,1) = profile(z(k)) ; enddo
  call write_lonlatz_file(filename, lon(1:ni), lat(1:nj), z, [character(len=8) :: "tr"], data, missing, &
                          with_time=.true.)
  call nc_check(nf90_open(filename, NF90_WRITE, ncid), context=filename)
  call nc_check(nf90_inq_varid(ncid, "tr", var_tr), context=filename)
  call nc_check(nf90_inq_varid(ncid, "Time", var_t), context=filename)
  call nc_check(nf90_put_var(ncid, var_t, [1.0], start=[2], count=[1]), context=filename)
  call nc_check(nf90_put_var(ncid, var_tr, data(:,:,:,1) + 100.0, start=[1, 1, 1, 2], count=[ni, nj, 10, 1]), &
                context=filename)
  call nc_check(nf90_close(ncid), context=filename)
end subroutine write_record_file

end module MOM_tracer_initialization_from_Z_tests
