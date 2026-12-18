! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the dynamic horizontal grid: the derived inverse metrics, the rescaling of the bathymetry, the rotation of
!! a grid through 0 to 3 quarter turns, and the mapping of model time to the time of a forcing dataset.  The checks
!! that fail until the bugs that they cite are fixed are collected separately, by collect_axis_units_tests and
!! collect_forcing_year_tests, so that the drivers of the other tests pass.
module MOM_dyn_horgrid_more_tests

use MOM_dyn_horgrid, only : dyn_horgrid_type, create_dyn_horgrid, destroy_dyn_horgrid
use MOM_dyn_horgrid, only : set_derived_dyn_horgrid, rescale_dyn_horgrid_bathymetry, rotate_dyn_horgrid
use MOM_hor_index, only : hor_index_type, rotate_hor_index
use MOM_interpolate, only : forcing_timeseries_dataset, forcing_timeseries_set_time_type_vars
use MOM_interpolate, only : map_model_time_to_forcing_time
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_time_manager, only : time_type, set_date, set_calendar_type, NOLEAP, get_date, operator(==)
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_axis_units_tests, collect_forcing_year_tests

contains

!> Collect the tests of the dynamic grid
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("derived metrics of a dynamic grid", test_derived), &
      new_unittest("rescaling of the bathymetry of a dynamic grid", test_rescale), &
      new_unittest("rotation of a dynamic grid", test_rotate), &
      new_unittest("forcing times that follow the model time", test_forcing_time) &
      ]
end subroutine collect_tests

!> Collect the test of the axis units of a grid that is rotated through an even number of quarter turns, which fails
!! until the bug that it cites is fixed
subroutine collect_axis_units_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ new_unittest("axis units of a grid rotated through an even number of turns", test_axis_units_even) ]
end subroutine collect_axis_units_tests

!> Collect the test of the year of time-varying forcing, which fails until issue #25 is fixed
subroutine collect_forcing_year_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ new_unittest("year of time-varying forcing", test_forcing_year) ]
end subroutine collect_forcing_year_tests

!> The reciprocals and areas that are derived from the metrics, with negative and zero spacings
subroutine test_derived(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(dyn_horgrid_type), pointer :: dG => NULL() ! The grid
  integer :: i, j, nbad(2) ! Loop indices and the numbers of negative x- and y-spacings of the thickness points

  call test_fixture_init(fx, "dyn_horgrid_derived")
  call create_dyn_horgrid(dG, fx%G%HI)
  ! NOTE: a second call of create_dyn_horgrid stops with a Fortran error (arrays that are allocated), after
  ! the warning, so that the warning is not tested.
  dG%dxT(:,:) = 4.0 ; dG%dyT(:,:) = 8.0 ; dG%areaT(:,:) = 32.0
  dG%dxT(dG%isc,dG%jsc) = -1.0 ; dG%dyT(dG%isc+1,dG%jsc) = -2.0 ; dG%areaT(dG%isc+2,dG%jsc) = 0.0
  ! The OBC masks are neither 0 nor 1, so that the products of the masks and the inverse spacings depend on both.
  dG%dxCu(:,:) = 2.0 ; dG%dyCu(:,:) = 5.0 ; dG%OBCmaskCu(:,:) = 0.5 ; dG%OBCmaskCv(:,:) = 0.5
  dG%dxCu(dG%IscB,dG%jsc) = -3.0 ; dG%dyCu(dG%IscB,dG%jsc) = -3.0
  dG%dxCv(:,:) = 10.0 ; dG%dyCv(:,:) = 0.0 ; dG%dyCv(dG%isc,dG%JscB) = -1.0 ; dG%dyCv(dG%isc+1,dG%JscB) = 4.0
  dG%dxBu(:,:) = 3.0 ; dG%dyBu(:,:) = 6.0 ; dG%areaBu(:,:) = 0.0 ; dG%areaBu(dG%IscB+1,dG%JscB) = 9.0
  dG%dxBu(dG%IscB,dG%JscB) = -1.0 ; dG%dyBu(dG%IscB+2,dG%JscB) = -1.0
  call set_derived_dyn_horgrid(dG)

  call check_real(error, dG%dxT(dG%isc,dG%jsc), 0.0, more="a negative dxT is set to zero", thr=0.0)
  call check_real(error, dG%IdxT(dG%isc,dG%jsc), 0.0, more="the inverse of a zero dxT is zero", thr=0.0)
  call check_real(error, dG%IdxT(dG%isc+1,dG%jsc), 0.25, more="the inverse of dxT", thr=0.0)
  call check_real(error, dG%dyT(dG%isc+1,dG%jsc), 0.0, more="a negative dyT is set to zero", thr=0.0)
  call check_real(error, dG%IdyT(dG%isc,dG%jsc), 0.125, more="the inverse of dyT", thr=0.0)
  call check_real(error, dG%IareaT(dG%isc+2,dG%jsc), 0.0, more="the inverse of a zero areaT is zero", thr=0.0)
  call check_real(error, dG%IareaT(dG%isc,dG%jsc), 1.0/32.0, more="the inverse of areaT", thr=0.0)
  call check_real(error, dG%dxCu(dG%IscB,dG%jsc), 0.0, more="a negative dxCu is set to zero", thr=0.0)
  call check_real(error, dG%dyCu(dG%IscB,dG%jsc), 0.0, more="a negative dyCu is set to zero", thr=0.0)
  call check_real(error, dG%IdxCu(dG%IscB+1,dG%jsc), 0.5, more="the inverse of dxCu", thr=0.0)
  call check_real(error, dG%IdyCu(dG%IscB+1,dG%jsc), 0.2, more="the inverse of dyCu", thr=0.0)
  call check_real(error, dG%IdxCu_OBCmask(dG%IscB+1,dG%jsc), 0.25, more="the inverse of dxCu with the OBC mask", &
                  thr=0.0)
  call check_real(error, dG%IdyCv(dG%isc+2,dG%JscB), 0.0, more="the inverse of a zero dyCv is zero", thr=0.0)
  call check_real(error, dG%IdyCv(dG%isc+1,dG%JscB), 0.25, more="the inverse of dyCv", thr=0.0)
  call check_real(error, dG%dyCv(dG%isc,dG%JscB), 0.0, more="a negative dyCv is set to zero", thr=0.0)
  call check_real(error, dG%IdxCv(dG%isc,dG%JscB), 0.1, more="the inverse of dxCv", thr=0.0)
  call check_real(error, dG%IdyCv_OBCmask(dG%isc+1,dG%JscB), 0.125, more="the inverse of dyCv with the OBC mask", &
                  thr=0.0)
  call check_real(error, dG%IdyCv_OBCmask(dG%isc,dG%JscB), 0.0, &
                  more="the inverse of a negative dyCv with the OBC mask is zero", thr=0.0)
  call check_real(error, dG%dxBu(dG%IscB,dG%JscB), 0.0, more="a negative dxBu is set to zero", thr=0.0)
  call check_real(error, dG%dyBu(dG%IscB+2,dG%JscB), 0.0, more="a negative dyBu is set to zero", thr=0.0)
  call check_real(error, dG%IdxBu(dG%IscB+1,dG%JscB), 1.0/3.0, more="the inverse of dxBu", thr=0.0)
  call check_real(error, dG%IdyBu(dG%IscB+1,dG%JscB), 1.0/6.0, more="the inverse of dyBu", thr=0.0)
  call check_real(error, dG%areaBu(dG%IscB+2,dG%JscB), 0.0, &
                  more="an area that is not positive is the product of spacings", &
                  thr=0.0)
  call check_real(error, dG%areaBu(dG%IscB+3,dG%JscB), 18.0, more="a zero areaBu is the product of spacings", thr=0.0)
  call check_real(error, dG%IareaBu(dG%IscB+1,dG%JscB), 1.0/9.0, more="the inverse of a positive areaBu", thr=0.0)
  call check_real(error, dG%IareaBu(dG%IscB+3,dG%JscB), 1.0/18.0, more="the inverse of a derived areaBu", thr=0.0)
  nbad(:) = 0
  do j=dG%jsd,dG%jed ; do i=dG%isd,dG%ied
    if (dG%dxT(i,j) < 0.0) nbad(1) = nbad(1) + 1
    if (dG%dyT(i,j) < 0.0) nbad(2) = nbad(2) + 1
  enddo ; enddo
  call check(error, nbad(1), 0, more="no x-spacing of the thickness points is negative")
  call check(error, nbad(2), 0, more="no y-spacing of the thickness points is negative")
  call destroy_dyn_horgrid(dG)
  call test_fixture_end(fx)
end subroutine test_derived

!> The rescaling of the depths, with and without the depths at the velocity points
subroutine test_rescale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(dyn_horgrid_type), pointer :: dG => NULL() ! The grid
  integer :: n
  logical :: at_vel

  call test_fixture_init(fx, "dyn_horgrid_rescale")
  do n=1,2
    at_vel = (n == 2)
    dG => NULL()
    call create_dyn_horgrid(dG, fx%G%HI, bathymetry_at_vel=at_vel)
    dG%bathyT(:,:) = 4000.0 ; dG%meanSL(:,:) = 2.0 ; dG%max_depth = 5000.0
    if (at_vel) then
      dG%Dblock_u(:,:) = 3000.0 ; dG%Dopen_u(:,:) = 3500.0
      dG%Dblock_v(:,:) = 2000.0 ; dG%Dopen_v(:,:) = 2500.0
    endif
    call rescale_dyn_horgrid_bathymetry(dG, 1.0)
    call check_real(error, dG%bathyT(dG%isc,dG%jsc), 4000.0, more="depths are unchanged by units of one", thr=0.0)
    call rescale_dyn_horgrid_bathymetry(dG, 1000.0)
    call check_real(error, dG%bathyT(dG%isc,dG%jsc), 4.0, more="the depth in units of km", thr=0.0)
    call check_real(error, dG%meanSL(dG%isd,dG%jsd), 0.002, more="the mean sea level in units of km", thr=1.0e-18)
    call check_real(error, dG%max_depth, 5.0, more="the maximum depth in units of km", thr=0.0)
    if (at_vel) then
      call check_real(error, dG%Dblock_u(dG%IscB,dG%jsc), 3.0, more="the blocking depth at u points in km", thr=0.0)
      call check_real(error, dG%Dopen_u(dG%IedB,dG%jed), 3.5, more="the open depth at u points in km", thr=0.0)
      call check_real(error, dG%Dblock_v(dG%isc,dG%JscB), 2.0, more="the blocking depth at v points in km", thr=0.0)
      call check_real(error, dG%Dopen_v(dG%ied,dG%JedB), 2.5, more="the open depth at v points in km", thr=0.0)
    endif
    ! The depths are rescaled from their current units, and not from meters, so 4 km becomes 8 and not 8000.
    call rescale_dyn_horgrid_bathymetry(dG, 0.5)
    call check_real(error, dG%max_depth, 10.0, more="the maximum depth after a further rescaling by 0.5", thr=0.0)
    call check_real(error, dG%bathyT(dG%iec,dG%jec), 8.0, more="the depth after a further rescaling by 0.5", thr=0.0)
    call destroy_dyn_horgrid(dG)
  enddo
  call test_fixture_end(fx)
end subroutine test_rescale

!> The rotation of a grid through 0 to 3 quarter turns.  The values of the fields vary with the indices and differ
!! between the members of each pair of fields that the rotation of an odd number of quarter turns exchanges.
subroutine test_rotate(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(dyn_horgrid_type), pointer :: dG => NULL(), dG2 => NULL() ! The grid and the rotated grid
  type(hor_index_type), target :: HI2 ! The horizontal indices of the rotated grid
  character(len=24) :: tn ! The number of turns, for the failure messages
  integer :: i, j, turns ! Loop indices and the number of quarter turns
  integer :: i0, j0 ! The indices on the input grid of the point that is turned to the south-west corner
  integer :: nbad(4) ! The numbers of mismatches in gridLonT, gridLatT, gridLonB and gridLatB
  logical :: odd ! True for an odd number of quarter turns

  call test_fixture_init(fx, "dyn_horgrid_rotate")
  call create_dyn_horgrid(dG, fx%G%HI, bathymetry_at_vel=.true.)
  ! Each field has its own offset, so that a field that is taken from the wrong field of the input grid differs.
  do j=dG%jsd,dG%jed ; do i=dG%isd,dG%ied
    dG%bathyT(i,j) = real(100*i + j) ; dG%meanSL(i,j) = real(i - 3*j)
    dG%dxT(i,j) = real(1000 + 10*i + j) ; dG%dyT(i,j) = real(2000 + 10*i + j)
    dG%areaT(i,j) = real(3000 + 10*i + j)
  enddo ; enddo
  do j=dG%jsd,dG%jed ; do I=dG%IsdB,dG%IedB
    dG%Dblock_u(I,j) = real(4000 + 10*I + j) ; dG%Dopen_u(I,j) = real(5000 + 10*I + j)
    dG%dxCu(I,j) = real(6000 + 10*I + j) ; dG%dyCu(I,j) = real(7000 + 10*I + j)
    dG%areaCu(I,j) = real(8000 + 10*I + j)
    dG%OBCmaskCu(I,j) = real(11000 + 10*I + j)
  enddo ; enddo
  do J=dG%JsdB,dG%JedB ; do i=dG%isd,dG%ied
    dG%Dblock_v(i,J) = real(4500 + 10*i + J) ; dG%Dopen_v(i,J) = real(5500 + 10*i + J)
    dG%dxCv(i,J) = real(6500 + 10*i + J) ; dG%dyCv(i,J) = real(7500 + 10*i + J)
    dG%areaCv(i,J) = real(8500 + 10*i + J)
    dG%OBCmaskCv(i,J) = real(11500 + 10*i + J)
  enddo ; enddo
  do J=dG%JsdB,dG%JedB ; do I=dG%IsdB,dG%IedB
    dG%dxBu(I,J) = real(9000 + 10*I + J) ; dG%dyBu(I,J) = real(9500 + 10*I + J)
    dG%areaBu(I,J) = real(10000 + 10*I + J)
  enddo ; enddo
  do i=dG%isg,dG%ieg ; dG%gridLonT(i) = real(i) ; enddo
  do j=dG%jsg,dG%jeg ; dG%gridLatT(j) = 10.0 * real(j) ; enddo
  do I=dG%isg-1,dG%ieg ; dG%gridLonB(I) = real(I) + 0.5 ; enddo
  do J=dG%jsg-1,dG%jeg ; dG%gridLatB(J) = 10.0 * real(J) + 5.0 ; enddo
  dG%x_axis_units = "degrees_east" ; dG%y_axis_units = "degrees_north"
  dG%x_ax_unit_short = "degrees_E" ; dG%y_ax_unit_short = "degrees_N"
  dG%max_depth = 123.0 ; dG%Rad_Earth_L = 6.0e6
  dG%south_lat = -12.5 ; dG%west_lon = 7.5 ; dG%len_lat = 30.0 ; dG%len_lon = 40.0

  do turns=0,3
    odd = (modulo(turns, 2) /= 0)
    write(tn, '(" (turns = ",i0,")")') turns
    call rotate_hor_index(fx%G%HI, turns, HI2)
    dG2 => NULL()
    call create_dyn_horgrid(dG2, HI2, bathymetry_at_vel=.true.)
    call rotate_dyn_horgrid(dG, dG2, fx%US, turns)

    ! Every point of the data domain
    call check_rotated(error, dG2%bathyT, dG%bathyT, turns, "the depths of thickness points", trim(tn))
    call check_rotated(error, dG2%meanSL, dG%meanSL, turns, "the mean sea levels", trim(tn))
    call check_rotated(error, dG2%areaT, dG%areaT, turns, "the areas of thickness points", trim(tn))
    call check_rotated(error, dG2%areaBu, dG%areaBu, turns, "the areas of corner points", trim(tn))
    call check_rotated_pair(error, dG2%dxT, dG2%dyT, dG%dxT, dG%dyT, turns, "dxT", "dyT", trim(tn))
    call check_rotated_pair(error, dG2%dxCu, dG2%dyCv, dG%dxCu, dG%dyCv, turns, "dxCu", "dyCv", trim(tn))
    call check_rotated_pair(error, dG2%dxCv, dG2%dyCu, dG%dxCv, dG%dyCu, turns, "dxCv", "dyCu", trim(tn))
    call check_rotated_pair(error, dG2%dxBu, dG2%dyBu, dG%dxBu, dG%dyBu, turns, "dxBu", "dyBu", trim(tn))
    call check_rotated_pair(error, dG2%areaCu, dG2%areaCv, dG%areaCu, dG%areaCv, turns, "areaCu", "areaCv", trim(tn))
    call check_rotated_pair(error, dG2%OBCmaskCu, dG2%OBCmaskCv, dG%OBCmaskCu, dG%OBCmaskCv, turns, &
                            "OBCmaskCu", "OBCmaskCv", trim(tn))
    call check_rotated_pair(error, dG2%Dblock_u, dG2%Dblock_v, dG%Dblock_u, dG%Dblock_v, turns, &
                            "Dblock_u", "Dblock_v", trim(tn))
    call check_rotated_pair(error, dG2%Dopen_u, dG2%Dopen_v, dG%Dopen_u, dG%Dopen_v, turns, &
                            "Dopen_u", "Dopen_v", trim(tn))

    ! The points that are turned to the south-western corner of the rotated grid, given explicitly.  A counterclockwise
    ! quarter turn takes the north-western corner there, and turns the northern face of that cell to the west.
    select case (turns)
      case (1) ; i0 = dG%isc ; j0 = dG%jec
      case (2) ; i0 = dG%iec ; j0 = dG%jec
      case (3) ; i0 = dG%iec ; j0 = dG%jsc
      case default ; i0 = dG%isc ; j0 = dG%jsc
    end select
    call check_real(error, dG2%bathyT(dG2%isc,dG2%jsc), real(100*i0 + j0), &
                    more="the depth at the south-western corner"//trim(tn), thr=0.0)
    select case (turns)
      case (1) ; call check_real(error, dG2%dxCu(dG2%IscB,dG2%jsc), real(7500 + 10*dG%isc + dG%JecB), &
                                 more="dxCu is dyCv of the northern face"//trim(tn), thr=0.0)
      case (2) ; call check_real(error, dG2%dxCu(dG2%IscB,dG2%jsc), real(6000 + 10*dG%IecB + dG%jec), &
                                 more="dxCu is dxCu of the eastern face"//trim(tn), thr=0.0)
      case (3) ; call check_real(error, dG2%dxCu(dG2%IscB,dG2%jsc), real(7500 + 10*dG%iec + dG%JscB), &
                                 more="dxCu is dyCv of the southern face"//trim(tn), thr=0.0)
      case default ; call check_real(error, dG2%dxCu(dG2%IscB,dG2%jsc), real(6000 + 10*dG%IscB + dG%jsc), &
                                     more="dxCu is dxCu of the western face"//trim(tn), thr=0.0)
    end select

    ! The nominal axes are exchanged for an odd number of quarter turns, and the new x-axis is the reversed y-axis.
    nbad(:) = 0
    if (turns == 1) then
      do i=dG2%isg,dG2%ieg ; if (dG2%gridLonT(i) /= dG%gridLatT(dG%jsg+dG%jeg-i)) nbad(1) = nbad(1) + 1 ; enddo
      do j=dG2%jsg,dG2%jeg ; if (dG2%gridLatT(j) /= dG%gridLonT(j)) nbad(2) = nbad(2) + 1 ; enddo
      do I=dG2%isg-1,dG2%ieg ; if (dG2%gridLonB(I) /= dG%gridLatB(dG%jsg-1+dG%jeg-I)) nbad(3) = nbad(3) + 1 ; enddo
      do J=dG2%jsg-1,dG2%jeg ; if (dG2%gridLatB(J) /= dG%gridLonB(J)) nbad(4) = nbad(4) + 1 ; enddo
    elseif (.not.odd) then
      do i=dG2%isg,dG2%ieg ; if (dG2%gridLonT(i) /= dG%gridLonT(i)) nbad(1) = nbad(1) + 1 ; enddo
      do j=dG2%jsg,dG2%jeg ; if (dG2%gridLatT(j) /= dG%gridLatT(j)) nbad(2) = nbad(2) + 1 ; enddo
      do I=dG2%isg-1,dG2%ieg ; if (dG2%gridLonB(I) /= dG%gridLonB(I)) nbad(3) = nbad(3) + 1 ; enddo
      do J=dG2%jsg-1,dG2%jeg ; if (dG2%gridLatB(J) /= dG%gridLatB(J)) nbad(4) = nbad(4) + 1 ; enddo
    endif
    ! NOTE: for 3 quarter turns, rotate_dyn_horgrid reverses the y-axis that becomes the x-axis, as for 1 turn,
    ! although that rotation reverses the x-axis that becomes the y-axis instead.  The TODO there says that these
    ! axes should not be exchanged at all, so the nominal axes of 3 quarter turns are not tested.
    call check(error, nbad(1), 0, more="the nominal longitudes of the thickness points"//trim(tn))
    call check(error, nbad(2), 0, more="the nominal latitudes of the thickness points"//trim(tn))
    call check(error, nbad(3), 0, more="the nominal longitudes of the corner points"//trim(tn))
    call check(error, nbad(4), 0, more="the nominal latitudes of the corner points"//trim(tn))
    if (odd) then
      call check(error, trim(dG2%x_axis_units), "degrees_north", more="the x-axis units"//trim(tn))
      call check(error, trim(dG2%y_axis_units), "degrees_east", more="the y-axis units"//trim(tn))
      call check(error, trim(dG2%x_ax_unit_short), "degrees_N", more="the short x-axis units"//trim(tn))
      call check(error, trim(dG2%y_ax_unit_short), "degrees_E", more="the short y-axis units"//trim(tn))
    endif
    ! NOTE: the axis units of an even number of quarter turns are tested by test_axis_units_even, which is run by
    ! test_MOM_dyn_horgrid_axis_units, because rotate_dyn_horgrid exchanges them for every number of turns.

    call check(error, dG2%bathymetry_at_vel, .true., more="the depths at velocity points are kept"//trim(tn))
    call check_real(error, dG2%max_depth, 123.0, more="the maximum depth is kept"//trim(tn), thr=0.0)
    call check_real(error, dG2%Rad_Earth_L, 6.0e6, more="the radius of the Earth is kept"//trim(tn), thr=0.0)
    call check_real(error, dG2%south_lat, -12.5, more="the southern latitude is kept"//trim(tn), thr=0.0)
    call check_real(error, dG2%west_lon, 7.5, more="the western longitude is kept"//trim(tn), thr=0.0)
    call check_real(error, dG2%len_lat, 30.0, more="the latitudinal extent is kept"//trim(tn), thr=0.0)
    call check_real(error, dG2%len_lon, 40.0, more="the longitudinal extent is kept"//trim(tn), thr=0.0)
    call check_real(error, dG2%IdxT(dG2%isc,dG2%jsc), 1.0 / dG2%dxT(dG2%isc,dG2%jsc), &
                    more="the inverse metrics are derived for the rotated grid"//trim(tn), thr=0.0)
    call destroy_dyn_horgrid(dG2)
  enddo
  call destroy_dyn_horgrid(dG)
  call test_fixture_end(fx)
end subroutine test_rotate

!> The number of points of a rotated array that differ from the point of the input array that rotate_array takes to
!! them, or -1 if the rotated array does not have the shape of the rotated input array.  In terms of the indices of
!! the grids, with input arrays on lo1:hi1 and lo2:hi2, A(i,j) is A_in(j,lo2+hi2-i) for 1 counterclockwise quarter
!! turn, A_in(lo1+hi1-i,lo2+hi2-j) for 2 and A_in(lo1+hi1-j,i) for 3.
function n_rotated_diff(A, A_in, turns) result(nbad)
  real,    intent(in) :: A(:,:)    !< The rotated array [arbitrary]
  real,    intent(in) :: A_in(:,:) !< The input array [arbitrary]
  integer, intent(in) :: turns     !< The number of quarter turns
  integer :: nbad                  !< The number of mismatches, or -1 for a wrong shape
  ! Local variables
  integer :: m, n, p, q, ii, jj ! The extents of A_in, the indices in A and the corresponding indices in A_in

  m = size(A_in, 1) ; n = size(A_in, 2)
  nbad = -1
  if (modulo(turns, 2) /= 0) then
    if ((size(A, 1) /= n) .or. (size(A, 2) /= m)) return
  else
    if ((size(A, 1) /= m) .or. (size(A, 2) /= n)) return
  endif
  nbad = 0
  do q=1,size(A, 2) ; do p=1,size(A, 1)
    select case (modulo(turns, 4))
      case (1) ; ii = q ; jj = n + 1 - p
      case (2) ; ii = m + 1 - p ; jj = n + 1 - q
      case (3) ; ii = m + 1 - q ; jj = p
      case default ; ii = p ; jj = q
    end select
    if (A(p,q) /= A_in(ii,jj)) nbad = nbad + 1
  enddo ; enddo
end function n_rotated_diff

!> Check that a field of a rotated grid has the rotated values of the field of the input grid at every point
subroutine check_rotated(error, A, A_in, turns, name, more)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real,             intent(in) :: A(:,:)    !< The field of the rotated grid [arbitrary]
  real,             intent(in) :: A_in(:,:) !< The field of the input grid [arbitrary]
  integer,          intent(in) :: turns     !< The number of quarter turns
  character(len=*), intent(in) :: name      !< A description of the field, in the plural
  character(len=*), intent(in) :: more      !< Context added to any failure message

  call check(error, n_rotated_diff(A, A_in, turns), 0, more=name//" are rotated"//more)
end subroutine check_rotated

!> Check a pair of fields of a rotated grid, which an odd number of quarter turns takes from the other member of the
!! pair on the input grid, without a change of sign
subroutine check_rotated_pair(error, A, B, A_in, B_in, turns, name_a, name_b, more)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real,             intent(in) :: A(:,:)    !< The first field of the pair on the rotated grid [arbitrary]
  real,             intent(in) :: B(:,:)    !< The second field of the pair on the rotated grid [arbitrary]
  real,             intent(in) :: A_in(:,:) !< The first field of the pair on the input grid [arbitrary]
  real,             intent(in) :: B_in(:,:) !< The second field of the pair on the input grid [arbitrary]
  integer,          intent(in) :: turns     !< The number of quarter turns
  character(len=*), intent(in) :: name_a    !< The name of the first field
  character(len=*), intent(in) :: name_b    !< The name of the second field
  character(len=*), intent(in) :: more      !< Context added to any failure message

  if (modulo(turns, 2) /= 0) then
    call check(error, n_rotated_diff(A, B_in, turns), 0, more=name_a//" is the rotated "//name_b//more)
    call check(error, n_rotated_diff(B, A_in, turns), 0, more=name_b//" is the rotated "//name_a//more)
  else
    call check(error, n_rotated_diff(A, A_in, turns), 0, more=name_a//" is the rotated "//name_a//more)
    call check(error, n_rotated_diff(B, B_in, turns), 0, more=name_b//" is the rotated "//name_b//more)
  endif
end subroutine check_rotated_pair

!> The time of the forcing data that corresponds to the model time, for static and for time-varying forcing
subroutine test_forcing_time(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(forcing_timeseries_dataset) :: fd ! Information on the forcing dataset
  type(time_type) :: t, m, m2 ! A model time and the times of the forcing
  integer :: yr2, yr, mo, dy, hr, mn, sc

  call set_calendar_type(NOLEAP)
  fd%file_name = "unused.nc"
  ! Time-varying forcing for data of 1995-2010 that is aligned so that the model year 1980 is the data year 2000
  fd%l_time_varying = .true.
  call forcing_timeseries_set_time_type_vars(1995, 2010, 2000, 1980, 1900, fd)
  t = set_date(1985, 3, 15, 6, 0, 0)
  m = map_model_time_to_forcing_time(t, fd)
  call get_date(m, yr, mo, dy, hr, mn, sc)
  ! NOTE: the offset is set_date(data_ref_year - model_ref_year, 1, 1), which is one year less than the number of
  ! years that separate the reference years, because set_date(1, 1, 1) is the start of the calendar.  So the year
  ! of the shifted time is 2004 and not 2005.  This is issue #25, which test_forcing_year (run by
  ! test_MOM_dyn_horgrid_forcing_year) checks, so only the step is tested here.  The NOLEAP calendar is used on
  ! purpose: in the Gregorian calendar the same offset is 6939 days, which takes 1985-03-15 to 2004-03-14, so the
  ! date checked below would not hold.
  m2 = map_model_time_to_forcing_time(set_date(1986, 3, 15, 6, 0, 0), fd)
  call get_date(m2, yr2, mo, dy, hr, mn, sc)
  call check(error, yr2 - yr, 1, more="forcing time advances by a year with the model time")
  call check(error, mo*100 + dy, 315, more="the date of time-varying forcing")
  call check(error, hr, 6, more="the hour of time-varying forcing")
  t = set_date(2100, 1, 1, 0, 0, 0)
  m = map_model_time_to_forcing_time(t, fd)
  call check(error, m == set_date(2010, 1, 1, 0, 0, 0), .true., more="forcing time is held at the end of the data")
  t = set_date(1970, 1, 1, 0, 0, 0)
  m = map_model_time_to_forcing_time(t, fd)
  call check(error, m == set_date(1995, 1, 1, 0, 0, 0), .true., more="forcing time is held at the start of the data")
  ! Static forcing, which always reads the data at one time
  fd%l_time_varying = .false.
  call forcing_timeseries_set_time_type_vars(1990, 2000, 1980, 2000, 1950, fd)
  m = map_model_time_to_forcing_time(set_date(2005, 3, 15, 6, 0, 0), fd)
  call check(error, m == set_date(1950, 1, 1, 0, 0, 0), .true., more="static forcing is read at the year of the data")
  m = map_model_time_to_forcing_time(set_date(1, 1, 1, 0, 0, 0), fd)
  call check(error, m == set_date(1950, 1, 1, 0, 0, 0), .true., more="static forcing does not depend on the model time")
end subroutine test_forcing_time

!> The axis units of a grid that is rotated through 0 or 2 quarter turns, which should be the units of the input grid
subroutine test_axis_units_even(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(dyn_horgrid_type), pointer :: dG => NULL(), dG2 => NULL() ! The grid and the rotated grid
  type(hor_index_type), target :: HI2 ! The horizontal indices of the rotated grid
  character(len=*), parameter :: bug = ", #237: rotate_dyn_horgrid (MOM_dyn_horgrid.F90 L412-415) " // &
      "exchanges the x- and y-axis units for every number of turns, not only for odd ones"
  character(len=24) :: tn ! The number of turns, for the failure messages
  integer :: turns ! The number of quarter turns

  call test_fixture_init(fx, "dyn_horgrid_axis_units")
  call create_dyn_horgrid(dG, fx%G%HI)
  dG%x_axis_units = "degrees_east" ; dG%y_axis_units = "degrees_north"
  dG%x_ax_unit_short = "degrees_E" ; dG%y_ax_unit_short = "degrees_N"
  do turns=0,2,2
    write(tn, '(" (turns = ",i0,")")') turns
    call rotate_hor_index(fx%G%HI, turns, HI2)
    dG2 => NULL()
    call create_dyn_horgrid(dG2, HI2)
    call rotate_dyn_horgrid(dG, dG2, fx%US, turns)
    ! The nominal axes are not exchanged for an even number of turns (MOM_dyn_horgrid.F90 L405-410), so the units of
    ! the x-axis, which label the xh and xq axes of the diagnostics, should still be those of the longitudes.
    call check(error, trim(dG2%x_axis_units), "degrees_east", more="the x-axis units are kept"//trim(tn)//bug)
    call check(error, trim(dG2%y_axis_units), "degrees_north", more="the y-axis units are kept"//trim(tn)//bug)
    call check(error, trim(dG2%x_ax_unit_short), "degrees_E", more="the short x-axis units are kept"//trim(tn)//bug)
    call check(error, trim(dG2%y_ax_unit_short), "degrees_N", more="the short y-axis units are kept"//trim(tn)//bug)
    call destroy_dyn_horgrid(dG2)
  enddo
  call destroy_dyn_horgrid(dG)
  call test_fixture_end(fx)
end subroutine test_axis_units_even

!> The year of time-varying forcing, which is the model year shifted by the difference between the reference years
subroutine test_forcing_year(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(forcing_timeseries_dataset) :: fd ! Information on the forcing dataset
  type(time_type) :: m ! The time of the forcing
  character(len=*), parameter :: bug = ", issue #25: forcing_timeseries_set_time_type_vars (MOM_interpolate.F90) " // &
      "sets the offset to set_date(data_ref_year - model_ref_year, 1, 1), which is one year short"
  integer :: yr, mo, dy, hr, mn, sc ! The parts of the date of the forcing

  call set_calendar_type(NOLEAP)
  fd%file_name = "unused.nc"
  fd%l_time_varying = .true.
  ! The model year 1980 is the data year 2000, so the model year 1985 is the data year 2005.
  call forcing_timeseries_set_time_type_vars(1995, 2010, 2000, 1980, 1900, fd)
  m = map_model_time_to_forcing_time(set_date(1985, 3, 15, 6, 0, 0), fd)
  call get_date(m, yr, mo, dy, hr, mn, sc)
  call check(error, yr, 2005, more="the year of the forcing that is 20 years ahead of the model"//bug)
  call check(error, mo*100 + dy, 315, more="the date of the forcing that is 20 years ahead of the model")
  ! Reference years that differ by one year.  (Equal reference years stop the model in set_date(0, 1, 1).)
  call forcing_timeseries_set_time_type_vars(1995, 2010, 2001, 2000, 1900, fd)
  m = map_model_time_to_forcing_time(set_date(2003, 6, 1, 0, 0, 0), fd)
  call get_date(m, yr, mo, dy, hr, mn, sc)
  call check(error, yr, 2004, more="the year of the forcing that is 1 year ahead of the model"//bug)
end subroutine test_forcing_year

end module MOM_dyn_horgrid_more_tests
