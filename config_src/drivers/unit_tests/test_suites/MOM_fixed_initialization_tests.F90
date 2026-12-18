! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the set-up of the fixed fields of the model grid in MOM_fixed_initialization, which selects the
!! topography, masks, face lengths and Coriolis parameter from the runtime parameters.
!!
!! Each test builds a dynamic horizontal grid on the index space of the shared 4 x 3 test grid from its own
!! parameters and checks the resulting fields, in MKS units, without changing the shared grid.
module MOM_fixed_initialization_tests

use MOM_dyn_horgrid, only : dyn_horgrid_type
use MOM_fixed_initialization, only : MOM_initialize_topography
use MOM_init_test_utils, only : build_dyn_grid, release_dyn_grid, write_h_file
use MOM_open_boundary, only : ocean_OBC_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, check_real, remove_file

implicit none ; private

public :: collect_tests, collect_maxdepth_tests

real, parameter :: pi = 4.0*atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]

contains

!> Collect the tests of the fixed field set-up
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("analytic topography choices", test_topography_choices), &
      new_unittest("Phillips topography", test_phillips), &
      new_unittest("maximum depth diagnosed from the topography", test_diagnosed_max_depth), &
      new_unittest("open boundaries set the masks", test_obc_masks), &
      new_unittest("debugging checksums do not change the fields", test_debug), &
      new_unittest("direct calls to MOM_initialize_topography use its maximum depth", test_direct_topography) &
      ]
end subroutine collect_tests

!> Collect the tests of direct calls to MOM_initialize_topography for the seamount and dumbbell topographies,
!! which use the maximum depth of the grid instead of their max_depth argument and fail until #242
!! is fixed
subroutine collect_maxdepth_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("direct calls to MOM_initialize_topography for the seamount and dumbbell", &
                   test_direct_topography_maxdepth) &
      ]
end subroutine collect_maxdepth_tests

!> Each of the idealized topographies of the model gives depths between 0 and the maximum depth, with at least
!! some ocean, and the maximum depth of the grid is the parameter MAXIMUM_DEPTH.  Two cells of each topography
!! have the depths that the formula of its routine in src/user gives on the default grid, 400 km by 300 km with
!! cells at x = 50, 150, 250 and 350 km and y = 50, 150 and 250 km, so that each choice of TOPO_CONFIG is seen
!! to call its own routine.  The sloshing basin is flat, the dumbbell is either land or the maximum depth, and
!! the seamount, with a Gaussian height of delta = 0.4 and a length scale of 200 km in x (half the width of the
!! domain), is symmetric in x with a minimum depth of (1-delta) of the maximum.
subroutine test_topography_choices(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  character(len=60) :: configs(9) ! The lines of parameters selecting each topography
  character(len=60) :: extra(9)   ! Extra parameters to use with each topography, or a harmless default
  character(len=60) :: extra2(9)  ! A second extra parameter for each topography, or a blank line
  integer :: fp_cell(4,9)  ! The i and j indices of the first and then the second fingerprint cell of each
                           ! topography, counted from the southwest corner of the domain
  real :: fp_depth(2,9)    ! The depths at the two fingerprint cells of each topography [m]
  real :: depth_m ! The depth of a cell [m]
  integer :: n, m, i, j, i0, j0, n_wet ! Indices and a count of wet cells

  configs = [character(len=60) :: 'TOPO_CONFIG = "sloshing"', 'TOPO_CONFIG = "seamount"', &
             'TOPO_CONFIG = "Phillips"', 'TOPO_CONFIG = "benchmark"', 'TOPO_CONFIG = "DOME2D"', &
             'TOPO_CONFIG = "dumbbell"', 'TOPO_CONFIG = "dense"', 'TOPO_CONFIG = "Neverworld"', &
             'TOPO_CONFIG = "Kelvin"']
  extra = [character(len=60) :: 'MINIMUM_DEPTH = 0.0', 'SEAMOUNT_DELTA = 0.4', 'PHILLIPS_HTOP = 300.0', &
           'MINIMUM_DEPTH = 0.0', 'MINIMUM_DEPTH = 0.0', 'DUMBBELL_FRACTION = 0.5', &
           'DENSE_WATER_DOMAIN_PARAMS = 0.3, 0.2, 0.1, 0.2, 0.2', 'NL_ROUGHNESS_AMP = 0.0', &
           'ROTATED_COAST_ANGLE = 30.0']
  extra2 = [character(len=60) :: '', 'SEAMOUNT_X_LENGTH_SCALE = 200.0', '', '', '', '', '', '', '']
  ! The fingerprint depths were found from the formulas in src/user independently of the model, as follows:
  !  sloshing: flat at the maximum depth.
  !  seamount: 1000 (1 - 0.4 exp(-(2 x)^2)) with x = -0.375 and -0.125, the normalized distances of columns 1
  !    and 2 from the center (seamount_initialization.F90).
  !  Phillips: 1000 - 300 sin^2(pi/10) at (1,1), outside the meridional range of the ridge, and
  !    1000 - 200 sin^2(pi 76.8/150) sin^2(pi 45/150) at (3,2) on the second ridge (as in test_phillips).
  !  benchmark: -2000 (y (1 + 0.6 cos(4 pi x)) + 0.75 exp(-6 y) + 0.05 cos(10 pi x) - 0.7) with x = 1/8 and
  !    y = 1/6 at (1,1), or x = 3/8 and y = 1/2 at (2,2); row 3 is above sea level, so it is land.
  !  DOME2D: a shelf at 0.2 of the maximum depth for x < 0.1 and a slope to the maximum depth at x = 0.7, so
  !    200 + 800 (x - 0.1)/0.6 at x = 1/8 and x = 5/8.
  !  dumbbell: land where |x| <= 0.25 DUMBBELL_LEN (600 km) and y >= 0.5*DUMBBELL_FRACTION of the domain, as
  !    at (1,2), and the maximum depth elsewhere, as at (3,2).
  !  dense: the downslope from 1000 m at x = 0.3 to 200 m at x = 0.5, 700 m at x = 3/8, and the upslope from
  !    200 m at x = 0.6 to 400 m at x = 0.8, 225 m at x = 5/8.
  !  Neverworld: 1000 (1 - 0.5 cosbell(x - 0.16, 0.05) cosbell(y - 0.18, 0.13)^0.4) at (1,1), on the eastern
  !    Scotia Arc, where the other features and the walls vanish, and the maximum depth at (2,1).
  !  Kelvin: with a coast angle of 30 degrees, both coasts cut off the corners of the domain, so (3,1) and (1,3)
  !    are land and (2,2) is at the maximum depth.  The default angle of 11.3 degrees leaves this grid flat.
  fp_cell = reshape([ 1,1, 4,3, &  ! sloshing
                      1,1, 2,1, &  ! seamount
                      1,1, 3,2, &  ! Phillips
                      1,1, 2,2, &  ! benchmark
                      1,1, 3,1, &  ! DOME2D
                      1,2, 3,2, &  ! dumbbell
                      2,1, 3,1, &  ! dense
                      1,1, 2,1, &  ! Neverworld
                      3,1, 1,3  &  ! Kelvin
                    ], [4,9])
  fp_depth = reshape([ 1000.0, 1000.0, &                  ! sloshing
                       772.0868701076, 624.2347748746, &  ! seamount
                       971.3525491562, 869.2842529546, &  ! Phillips
                       585.5581830282, 254.6087193295, &  ! benchmark
                       233.3333333333, 900.0, &           ! DOME2D
                       0.0, 1000.0, &                     ! dumbbell
                       700.0, 225.0, &                    ! dense
                       898.0153173626, 1000.0, &          ! Neverworld
                       0.0, 0.0 &                         ! Kelvin
                     ], [2,9])
  do n=1,size(configs)
    call test_fixture_init(fx, "topo_choice", ([character(len=60) :: configs(n), extra(n), extra2(n), &
                                                'MAXIMUM_DEPTH = 1000.0']))
    call build_dyn_grid(fx, dG)
    i0 = dG%isc - 1 ; j0 = dG%jsc - 1
    n_wet = 0
    do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec
      depth_m = dG%bathyT(i,j)*fx%US%Z_to_m
      call check(error, (depth_m >= 0.0) .and. (depth_m <= 1000.0*(1.0 + 1.0e-12)), .true., &
                 more=trim(configs(n))//": depth within 0 to MAXIMUM_DEPTH")
      if (dG%mask2dT(i,j) > 0.0) n_wet = n_wet + 1
    enddo ; enddo
    call check(error, n_wet > 0, .true., more=trim(configs(n))//": some ocean cells")
    call check_real(error, dG%max_depth*fx%US%Z_to_m, 1000.0, more=trim(configs(n))//": maximum depth", thr=1.0e-12, &
                    rel=.true.)
    ! The expected depths are given to 10 decimal places, and the depths are found with a few operations in double
    ! precision, so 1e-6 m (1e-9 of the maximum depth) allows for both, while the topographies differ by meters.
    do m=1,2
      call check_real(error, dG%bathyT(i0+fp_cell(2*m-1,n),j0+fp_cell(2*m,n))*fx%US%Z_to_m, fp_depth(m,n), &
                      more=trim(configs(n))//": depth at a fingerprint cell", thr=1.0e-6)
    enddo
    if (n == 1) then
      do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec
        call check_real(error, dG%bathyT(i,j)*fx%US%Z_to_m, 1000.0, more="sloshing topography is flat", &
                        thr=1.0e-12, rel=.true.)
      enddo ; enddo
    elseif (n == 6) then
      ! The dumbbell is either land or the maximum depth.
      do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec
        call check(error, (dG%bathyT(i,j) == 0.0) .or. (abs(dG%bathyT(i,j)*fx%US%Z_to_m - 1000.0) < 1.0e-9), .true., &
                   more="dumbbell depth is 0 or the maximum depth")
      enddo ; enddo
    elseif (n == 2) then
      ! The seamount is uniform in y, as its length scale in y is 0 by default.
      do j=1,3
        call check_real(error, dG%bathyT(i0+1,j0+j), dG%bathyT(i0+4,j0+j), more="seamount symmetry in x, outer", &
                        thr=1.0e-12*dG%bathyT(i0+1,j0+j))
        call check_real(error, dG%bathyT(i0+2,j0+j), dG%bathyT(i0+3,j0+j), more="seamount symmetry in x, inner", &
                        thr=1.0e-12*dG%bathyT(i0+2,j0+j))
        call check_real(error, dG%bathyT(i0+1,j0+j)*fx%US%Z_to_m, 772.0868701076, thr=1.0e-6, &
                        more="seamount depth in column 1")
        call check_real(error, dG%bathyT(i0+2,j0+j)*fx%US%Z_to_m, 624.2347748746, thr=1.0e-6, &
                        more="seamount depth in column 2, nearest the summit")
      enddo
      call check(error, minval(dG%bathyT(dG%isc:dG%iec,dG%jsc:dG%jec))*fx%US%Z_to_m >= 600.0*(1.0 - 1.0e-12), .true., &
                 more="seamount is no higher than delta times the maximum depth")
    endif
    call release_dyn_grid(dG)
    call test_fixture_end(fx)
  enddo
end subroutine test_topography_choices

!> The Phillips topography is the maximum depth minus the height of two ridges.  On the default grid, 400 km by 300 km
!! with cells at x = 50, 150, 250 and 350 km and y = 50, 150 and 250 km, the first ridge spans x from 40 to 140 km
!! and has a height of Htop sin^2(pi (x - 40)/100), reduced in y from 105 to 255 km by 1 - sin^2(pi (y - 105)/150), and
!! the second ridge, from x = 173.2 to 323.2 km and y = 105 to 255 km, has a height of
!! (2/3) Htop sin^2(pi (x - 173.2)/150) sin^2(pi (y - 105)/150).
subroutine test_phillips(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  real :: x, y ! The coordinates of a cell [km]
  real :: height ! The expected height of the topography above the maximum depth [m]
  integer :: i, j, i0, j0 ! Indices

  call test_fixture_init(fx, "topo_phillips", [character(len=60) :: 'TOPO_CONFIG = "Phillips"', &
                         'PHILLIPS_HTOP = 300.0', 'MAXIMUM_DEPTH = 1000.0'])
  call build_dyn_grid(fx, dG)
  i0 = dG%isc - 1 ; j0 = dG%jsc - 1
  do j=1,3 ; do i=1,4
    x = 100.0*(real(i) - 0.5) ; y = 100.0*(real(j) - 0.5)
    height = 0.0
    if ((x > 40.0) .and. (x < 140.0)) then
      height = 300.0*sin(pi*(x - 40.0)/100.0)**2
      if ((y > 105.0) .and. (y < 255.0)) height = height*(1.0 - sin(pi*(y - 105.0)/150.0)**2)
    elseif ((x > 173.2) .and. (x < 323.2) .and. (y > 105.0) .and. (y < 255.0)) then
      height = (2.0/3.0)*300.0*sin(pi*(x - 173.2)/150.0)**2 * sin(pi*(y - 105.0)/150.0)**2
    endif
    call check_real(error, dG%bathyT(i0+i,j0+j)*fx%US%Z_to_m, 1000.0 - height, more="Phillips depth", thr=1.0e-9, &
                    rel=.true.)
  enddo ; enddo
  call release_dyn_grid(dG)
  call test_fixture_end(fx)
end subroutine test_phillips

!> If MAXIMUM_DEPTH is not set, it is diagnosed as the deepest depth in the topography that is read from a file,
!! and the topography is not limited by it.  The test fixture sets MAXIMUM_DEPTH to 1000 m by default, so here it
!! is set to the sentinel value -1.0e9, the default in MOM_initialize_topography, which treats it like unset.
subroutine test_diagnosed_max_depth(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  real :: depth(4,3) ! The depths in the file [m]
  integer :: i, j, i0, j0 ! Indices

  do j=1,3 ; do i=1,4 ; depth(i,j) = 100.0*real(i) + 10.0*real(j) ; enddo ; enddo
  depth(2,3) = 5000.0
  call remove_file("fixed_init_topog.nc")
  call write_h_file("fixed_init_topog.nc", "depth", depth)
  call test_fixture_init(fx, "fixed_diag_max", [character(len=60) :: 'TOPO_CONFIG = "file"', &
                         'TOPO_FILE = "fixed_init_topog.nc"', 'MAXIMUM_DEPTH = -1.0e9'])
  call build_dyn_grid(fx, dG)
  i0 = dG%isc - 1 ; j0 = dG%jsc - 1
  call check_real(error, dG%max_depth*fx%US%Z_to_m, 5000.0, more="diagnosed maximum depth", thr=1.0e-12, rel=.true.)
  do j=1,3 ; do i=1,4
    call check_real(error, dG%bathyT(i0+i,j0+j)*fx%US%Z_to_m, depth(i,j), more="depth is not limited", thr=1.0e-12, &
                    rel=.true.)
  enddo ; enddo
  call release_dyn_grid(dG)
  call test_fixture_end(fx)
  call remove_file("fixed_init_topog.nc")
end subroutine test_diagnosed_max_depth

!> An open boundary on a face lets flow through it even if the cell beyond it is land, so masks at faces with open
!! boundaries follow the interior cell.  Here an eastern boundary at the east of a land cell does so, and the
!! outcome is the same with and without the projection of the topography outward across the boundary.
!!
!! The grid that is tested is built on a copy of the domain of the shared grid, which is reentrant in x, so the
!! halo cell east of column 4 is column 1 (REENTRANT_X = False here only reaches the open boundary code, as the
!! domain is not set up again).  Column 1 is made land, so that the face masks at the boundary are 1 only through
!! the open boundary, and not through an ocean cell beyond it.
subroutine test_obc_masks(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is being tested
  type(ocean_OBC_type), pointer :: OBC => NULL() ! The open boundary structure
  real :: depth(4,3) ! The depths in the file [m]
  character(len=40) :: bug_line ! The setting of OBC_PROJECTION_BUG
  integer :: n, j, i0, j0 ! Indices

  depth(:,:) = 1000.0 ; depth(4,2) = 0.0 ; depth(1,:) = 0.0
  call remove_file("fixed_init_obc_topog.nc")
  call write_h_file("fixed_init_obc_topog.nc", "depth", depth)
  do n=1,2
    bug_line = 'OBC_PROJECTION_BUG = False'
    if (n == 2) bug_line = 'OBC_PROJECTION_BUG = True'
    call test_fixture_init(fx, "fixed_obc", ([character(len=60) :: 'TOPO_CONFIG = "file"', &
                           'TOPO_FILE = "fixed_init_obc_topog.nc"', 'MAXIMUM_DEPTH = 1000.0', bug_line, &
                           'REENTRANT_X = False', 'OBC_NUMBER_OF_SEGMENTS = 1', &
                           'OBC_SEGMENT_001 = "I=N,J=0:N,FLATHER"']))
    call build_dyn_grid(fx, dG, OBC=OBC)
    i0 = dG%isc - 1 ; j0 = dG%jsc - 1
    call check(error, associated(OBC), .true., more="open boundaries were set up")
    ! The eastern boundary is at the eastern face of column 4, where the face is on the edge of the domain.
    do j=1,3
      call check_real(error, dG%mask2dT(i0+5,j0+j), 0.0, more=trim(bug_line)//": the halo cell beyond the "//&
                      "boundary is land", thr=0.0)
      call check_real(error, dG%mask2dCu(i0+4,j0+j), dG%mask2dT(i0+4,j0+j), thr=0.0, &
                      more=trim(bug_line)//": eastern boundary u-face mask")
      ! The boundary is open on faces of ocean cells, with a positive direction for an eastern boundary, and
      ! is removed from the face of the land cell.
      if (j == 2) then
        call check(error, OBC%segnum_u(i0+4,j0+j), 0, more="no open boundary on the face of a land cell")
      else
        call check(error, OBC%segnum_u(i0+4,j0+j) > 0, .true., more="eastern boundary faces have a positive direction")
      endif
    enddo
    call check_real(error, dG%mask2dT(i0+4,j0+2), 0.0, more="land cell next to the boundary", thr=0.0)
    call check_real(error, dG%mask2dCu(i0+3,j0+2), 0.0, more="face between the ocean and land cells", thr=0.0)
    call release_dyn_grid(dG)
    call test_fixture_end(fx)
  enddo
  call remove_file("fixed_init_obc_topog.nc")
end subroutine test_obc_masks

!> The DEBUG option only writes checksums, so the fields are the same as without it
subroutine test_debug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx, fxd ! The model setups, without and with debugging
  type(dyn_horgrid_type), pointer :: dG, dGd ! The grids without and with debugging
  integer :: i, j ! Indices

  call test_fixture_init(fx, "fixed_nodebug", [character(len=60) :: 'TOPO_CONFIG = "halfpipe"'])
  call test_fixture_init(fxd, "fixed_debug", [character(len=60) :: 'TOPO_CONFIG = "halfpipe"', 'DEBUG = True'])
  call build_dyn_grid(fx, dG)
  call build_dyn_grid(fxd, dGd)
  do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec
    call check_real(error, dGd%bathyT(i,j), dG%bathyT(i,j), more="depth with debugging", thr=0.0)
    call check_real(error, dGd%CoriolisBu(i,j), dG%CoriolisBu(i,j), more="Coriolis parameter with debugging", thr=0.0)
    call check_real(error, dGd%mask2dBu(i,j), dG%mask2dBu(i,j), more="vertex mask with debugging", thr=0.0)
  enddo ; enddo
  call release_dyn_grid(dG) ; call release_dyn_grid(dGd)
  call test_fixture_end(fx) ; call test_fixture_end(fxd)
end subroutine test_debug

!> MOM_initialize_topography sets the depths and returns the maximum depth through its own arguments, so a caller
!! such as the ice shelf code can call it with a grid whose max_depth has not been set.  Here the maximum depth of
!! the grid is set to half of MAXIMUM_DEPTH before the direct calls, and the benchmark and DOME2D topographies
!! give the depths of test_topography_choices, from MAXIMUM_DEPTH, and leave the maximum depth of the grid alone.
subroutine test_direct_topography(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_direct_topography(error, [character(len=60) :: 'TOPO_CONFIG = "benchmark"'], [1,1, 2,2, 1,3], &
                               [585.5581830282, 254.6087193295, 0.0], "benchmark")
  call check_direct_topography(error, [character(len=60) :: 'TOPO_CONFIG = "DOME2D"'], [1,1, 2,1, 4,1], &
                               [233.3333333333, 566.6666666667, 1000.0], "DOME2D")
end subroutine test_direct_topography

!> Direct calls to MOM_initialize_topography for the seamount and dumbbell topographies should give the depths of
!! test_topography_choices, from MAXIMUM_DEPTH, whatever the maximum depth of the grid is.  The two routines
!! (seamount_initialization.F90 line 77 and dumbbell_initialization.F90 lines 77 and 87) use G%max_depth
!! instead of their max_depth argument, which works through MOM_initialize_fixed only because it passes
!! G%max_depth itself as the max_depth argument, so these checks fail until #242 is fixed.  The ice
!! shelf code calls MOM_initialize_topography with a new grid whose max_depth has not been set (MOM_ice_shelf.F90
!! lines 1701 and 1728), so there the depths of these two topographies come from an unset value.  (There, the
!! following copy_dyngrid_to_MOM_grid, at lines 1708 and 1735, also copies the unset dG%max_depth over the
!! maximum depth that MOM_initialize_topography returned, MOM_transcribe_grid.F90 line 146.  As that reads an
!! uninitialized value, it is noted here but not tested.)
subroutine test_direct_topography_maxdepth(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_direct_topography(error, [character(len=60) :: 'TOPO_CONFIG = "seamount"', 'SEAMOUNT_DELTA = 0.4', &
                               'SEAMOUNT_X_LENGTH_SCALE = 200.0'], [1,1, 2,1, 2,3], &
                               [772.0868701076, 624.2347748746, 624.2347748746], "seamount (#242)")
  call check_direct_topography(error, [character(len=60) :: 'TOPO_CONFIG = "dumbbell"', &
                               'DUMBBELL_FRACTION = 0.5'], [1,1, 1,2, 3,2], [1000.0, 0.0, 1000.0], &
                               "dumbbell (#242)")
end subroutine test_direct_topography_maxdepth

!> Build a grid for a topography, set its maximum depth to half of MAXIMUM_DEPTH (1000 m), call
!! MOM_initialize_topography directly with separate arrays for the depth and maximum depth, and check that the
!! maximum depth is MAXIMUM_DEPTH, that the depths at three cells are as expected, and that the maximum depth of
!! the grid is not changed.
subroutine check_direct_topography(error, params, cells, depths, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  character(len=60), intent(in) :: params(:) !< Lines of parameters selecting and setting up the topography
  integer,           intent(in) :: cells(6)  !< The i and j indices of the three cells to check, counted from
                                             !! the southwest corner of the domain
  real,              intent(in) :: depths(3) !< The expected depths at the three cells [m]
  character(len=*),  intent(in) :: label     !< A label for failure messages
  ! Local variables
  type(test_fixture_type) :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The grid that is used
  real, allocatable :: D(:,:) ! The depths from the direct call [Z ~> m]
  real :: max_depth ! The maximum depth from the direct call [Z ~> m]
  real :: grid_max_depth ! The maximum depth of the grid before the direct call [Z ~> m]
  integer :: m, i0, j0 ! Indices

  call test_fixture_init(fx, "topo_direct", ([character(len=60) :: params, 'MAXIMUM_DEPTH = 1000.0']))
  call build_dyn_grid(fx, dG)
  i0 = dG%isc - 1 ; j0 = dG%jsc - 1
  grid_max_depth = 500.0*fx%US%m_to_Z
  dG%max_depth = grid_max_depth
  allocate(D(dG%isd:dG%ied,dG%jsd:dG%jed), source=0.0)
  call MOM_initialize_topography(D, max_depth, dG, fx%PF, fx%US)
  call check_real(error, max_depth*fx%US%Z_to_m, 1000.0, more=label//": maximum depth from a direct call", &
                  thr=1.0e-12, rel=.true.)
  ! As in test_topography_choices, 1e-6 m allows for the rounding of the expected depths and of the formulas.
  do m=1,3
    call check_real(error, D(i0+cells(2*m-1),j0+cells(2*m))*fx%US%Z_to_m, depths(m), thr=1.0e-6, &
                    more=label//": depth from a direct call")
  enddo
  call check_real(error, dG%max_depth, grid_max_depth, more=label//": the maximum depth of the grid is unchanged", &
                  thr=0.0)
  deallocate(D)
  call release_dyn_grid(dG)
  call test_fixture_end(fx)
end subroutine check_direct_topography

end module MOM_fixed_initialization_tests
