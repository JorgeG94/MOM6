! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the topography routines of the idealized configurations in src/user.
!!
!! Each test builds a horizontal grid from its own parameters, calls the topography routine of one
!! configuration directly, and compares the depths with values derived by hand from the formula
!! documented in the routine, at points where the formula reduces to a simple number, or with the
!! documented limits (flat bottom, symmetry, bounds).  The expected depths are in meters, so that when
!! the tests are run with dimensional rescaling they check the unit conversions of the depths.
!!
!! The default grid has 4 x 3 cells of 100 km, so that the cell centers are at x = 50, 150, 250 and 350 km
!! and y = 50, 150 and 250 km, which are fractions 1/8, 3/8, 5/8 and 7/8 of the domain zonally and 1/6, 1/2
!! and 5/6 meridionally.
module MOM_user_topography_tests

use MOM_domains, only : clone_MOM_domain
use MOM_dyn_horgrid, only : dyn_horgrid_type, create_dyn_horgrid, destroy_dyn_horgrid
use MOM_fixed_initialization, only : MOM_initialize_fixed
use MOM_open_boundary, only : ocean_OBC_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, fail
use testdrive, only : error_type, new_unittest, unittest_type

use basin_builder, only : basin_builder_topography
use benchmark_initialization, only : benchmark_initialize_topography
use dense_water_initialization, only : dense_water_initialize_topography
use DOME_initialization, only : DOME_initialize_topography
use DOME2d_initialization, only : DOME2d_initialize_topography
use dumbbell_initialization, only : dumbbell_initialize_topography
use ISOMIP_initialization, only : ISOMIP_initialize_topography
use Kelvin_initialization, only : Kelvin_initialize_topography
use Neverworld_initialization, only : Neverworld_initialize_topography
use Phillips_initialization, only : Phillips_initialize_topography
use seamount_initialization, only : seamount_initialize_topography
use shelfwave_initialization, only : shelfwave_initialize_topography
use sloshing_initialization, only : sloshing_initialize_topography

implicit none ; private

public :: collect_tests, collect_known_bug_tests

real, parameter :: pi = 4.0*atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]

contains

!> Collect the topography tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("ISOMIP 3-d bedrock formula and bounds", test_isomip_3d), &
    new_unittest("ISOMIP 2-d bedrock is uniform across the channel", test_isomip_2d), &
    new_unittest("ISOMIP depths are limited by the maximum and minimum depths", test_isomip_limits), &
    new_unittest("ISOMIP trough, walls and lengths that are not the defaults", test_isomip_params), &
    new_unittest("Kelvin wave coasts cut by the rotated lines", test_kelvin), &
    new_unittest("DOME shelf, slope and inflow channel", test_dome), &
    new_unittest("DOME slope, shelf depth and inflow width that are not the defaults", test_dome_params), &
    new_unittest("DOME2d shelf, slope and basin", test_dome2d), &
    new_unittest("dumbbell reservoirs and channel, with and without rotation", test_dumbbell), &
    new_unittest("DOME and dumbbell depths do not depend on the axis units", test_axis_units_m), &
    new_unittest("Phillips ridge and mountain", test_phillips), &
    new_unittest("seamount depth is symmetric and follows a Gaussian", test_seamount), &
    new_unittest("dense water sections of the domain", test_dense_water), &
    new_unittest("benchmark basin depth formula and limits", test_benchmark), &
    new_unittest("Neverworld walls, continents and roughness", test_neverworld), &
    new_unittest("Neverworld South America, ridges, Scotia Arc and walls", test_neverworld_features), &
    new_unittest("sloshing and shelfwave depths", test_sloshing_shelfwave), &
    new_unittest("depths do not depend on the origin of the axes", test_origin), &
    new_unittest("basin builder coast functions", test_bbuilder_coasts), &
    new_unittest("basin builder ridge functions", test_bbuilder_ridges), &
    new_unittest("basin builder at points off the axes, the ends and the rings", test_bbuilder_general), &
    new_unittest("basin builder combines pieces by taking the shallowest", test_bbuilder_combine), &
    new_unittest("basin builder keeps the shallowest with each function second", test_bbuilder_second_piece), &
    new_unittest("basin builder through TOPO_CONFIG: land and full depth", test_bbuilder_model) ]
end subroutine collect_tests

!> Collect the tests that check the correct behavior where the code has a known bug, and so fail on purpose until it
!! is fixed: #405, the basin builder reads its shelf depths and ridge heights in m and divides
!! them by a maximum depth in [Z ~> m], so that its topography is wrong when depths are rescaled.  These tests pass
!! without rescaling, and are run by a driver that uses the standard rescaling.
subroutine collect_known_bug_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("basin builder through TOPO_CONFIG: shelf depth and ridge height (#405)", &
                 test_bbuilder_model_depths) ]
end subroutine collect_known_bug_tests

!> Set up the parameters of a test and build the horizontal grid from them, in the same way as initializing the
!! model.
subroutine begin_case(fx, name, params, dG)
  type(test_fixture_type), intent(inout) :: fx       !< The model setup
  character(len=*),        intent(in)    :: name     !< The name of the test
  character(len=*),        intent(in)    :: params(:) !< The parameter lines for the test
  type(dyn_horgrid_type),  pointer       :: dG       !< The horizontal grid that is built
  ! Local variables
  type(ocean_OBC_type), pointer :: OBC => NULL() ! No open boundaries

  call test_fixture_init(fx, name, params)
  dG => NULL()
  call create_dyn_horgrid(dG, fx%G%HI)
  call clone_MOM_domain(fx%G%Domain, dG%Domain)
  call MOM_initialize_fixed(dG, fx%US, OBC, fx%PF)
end subroutine begin_case

!> Release the structures of a test
subroutine end_case(fx, dG)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(dyn_horgrid_type),  pointer       :: dG !< The horizontal grid to release

  call destroy_dyn_horgrid(dG)
  call test_fixture_end(fx)
end subroutine end_case

!> Check the depths in the 4 x 3 computational domain against expected values [m]
subroutine check_depths(error, D, dG, want, tol, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(dyn_horgrid_type),        intent(in) :: dG   !< The horizontal grid
  real, dimension(dG%isd:dG%ied,dG%jsd:dG%jed), &
                                 intent(in) :: D    !< The depths that were set [m] (as the unscaled value)
  real,                          intent(in) :: want(4,3) !< The expected depths [m]
  real,                          intent(in) :: tol  !< The relative tolerance, applied to the larger of the
                                                    !! expected depth and 1 m [nondim]
  character(len=*),              intent(in) :: label !< The configuration, for failure messages
  integer :: i, j

  do j=1,3 ; do i=1,4
    call check_real(error, D(dG%isc+i-1, dG%jsc+j-1), want(i,j), thr=tol*max(1.0, abs(want(i,j))), &
                    more=trim(label)//": depth [m] at cell "//char(48+i)//","//char(48+j))
  enddo ; enddo
end subroutine check_depths

!> Move the first cells of the computational domain, counted along the rows, to the given positions, so that a
!! routine can be evaluated at chosen points.
subroutine place_points(dG, x, y)
  type(dyn_horgrid_type), intent(inout) :: dG  !< The horizontal grid whose cell positions are changed
  real,                   intent(in)    :: x(:) !< The x positions in the axis units of the grid [km]
  real,                   intent(in)    :: y(:) !< The y positions in the axis units of the grid [km]
  integer :: n

  do n=1,size(x)
    dG%geoLonT(dG%isc+mod(n-1,4), dG%jsc+(n-1)/4) = x(n)
    dG%geoLatT(dG%isc+mod(n-1,4), dG%jsc+(n-1)/4) = y(n)
  enddo
end subroutine place_points

!> Check the depths at the points that place_points moved the first cells to against expected values [m]
subroutine check_points(error, D, dG, want, tol, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(dyn_horgrid_type),        intent(in) :: dG   !< The horizontal grid
  real, dimension(dG%isd:dG%ied,dG%jsd:dG%jed), &
                                 intent(in) :: D    !< The depths that were set [m] (as the unscaled value)
  real,                          intent(in) :: want(:) !< The expected depths at the points [m]
  real,                          intent(in) :: tol  !< The relative tolerance, applied to the larger of the
                                                    !! expected depth and 1 m [nondim]
  character(len=*),              intent(in) :: label !< The configuration, for failure messages
  character(len=12) :: num ! The number of the point
  integer :: n

  do n=1,size(want)
    write(num, '(i0)') n
    call check_real(error, D(dG%isc+mod(n-1,4), dG%jsc+(n-1)/4), want(n), thr=tol*max(1.0, abs(want(n))), &
                    more=trim(label)//": depth [m] at point "//trim(num))
  enddo
end subroutine check_points

!> Return the ISOMIP bedrock depth from its polynomial in the along-flow position and the logistic trough
!! shape across the channel, for the default parameters or those given [m]
real function isomip_depth(lon_km, lat_km, bmax, is_2D, max_depth, min_depth, dc, fc, wc, ly, xbar)
  real,    intent(in) :: lon_km !< The longitude [km]
  real,    intent(in) :: lat_km !< The latitude [km]
  real,    intent(in) :: bmax   !< The maximum depth of the bedrock [m]
  logical, intent(in) :: is_2D  !< If true, use the 2-d setup
  real,    intent(in) :: max_depth !< The maximum depth of the ocean [m]
  real,    intent(in) :: min_depth !< The minimum depth of the ocean [m]
  real, optional, intent(in) :: dc   !< The trough depth, 500 m by default [m]
  real, optional, intent(in) :: fc   !< The side wall width, 4 km by default [m]
  real, optional, intent(in) :: wc   !< The trough half-width, 24 km by default [m]
  real, optional, intent(in) :: ly   !< The domain width, 80 km by default [m]
  real, optional, intent(in) :: xbar !< The along-flow length scale, 300 km by default [m]
  real :: x, bx, by ! The normalized along-flow position [nondim] and the along- and across-flow
                    ! contributions to the bathymetry [m]
  real :: dc_, fc_, wc_, ly_, xbar_ ! The trough depth [m], side wall scale [m], trough half-width [m],
                                    ! domain width [m] and along-flow length scale [m] that are used

  dc_ = 500.0 ; if (present(dc)) dc_ = dc
  fc_ = 4.0e3 ; if (present(fc)) fc_ = fc
  wc_ = 24.0e3 ; if (present(wc)) wc_ = wc
  ly_ = 80.0e3 ; if (present(ly)) ly_ = ly
  xbar_ = 300.0e3 ; if (present(xbar)) xbar_ = xbar
  x = lon_km*1.0e3 / xbar_
  bx = -150.0 - 728.8*x**2 + 343.91*x**4 - 50.57*x**6
  if (is_2D) then
    by = 2.0*dc_ / (1.0 + exp(2.0*wc_/fc_))
  else
    by = dc_ / (1.0 + exp(-2.0*(lat_km*1.0e3 - 0.5*ly_ - wc_)/fc_)) + &
         dc_ / (1.0 + exp(2.0*(lat_km*1.0e3 - 0.5*ly_ + wc_)/fc_))
  endif
  isomip_depth = min(-(bx + by), bmax)
  if (isomip_depth > max_depth) isomip_depth = max_depth
  if (isomip_depth < min_depth) isomip_depth = 0.5*min_depth
end function isomip_depth

!> The ISOMIP 3-d bedrock depth is minus the bedrock polynomial in the along-flow position plus a logistic
!! trough across the channel, limited to 720 m.  The bedrock is shallowest at the west (about 170 m at x=50 km)
!! and deepens to the east.
subroutine test_isomip_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]
  integer :: i, j

  call begin_case(fx, "user_topo_isomip3d", [character(len=60) :: 'MAXIMUM_DEPTH = 1000.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call ISOMIP_initialize_topography(D, dG, fx%PF, dG%max_depth, fx%US)
  do j=1,3 ; do i=1,4
    want(i,j) = isomip_depth(dG%geoLonT(dG%isc+i-1, dG%jsc+j-1), dG%geoLatT(dG%isc+i-1, dG%jsc+j-1), &
                             720.0, .false., 1000.0, 0.0)
  enddo ; enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-11, "ISOMIP 3d")
  ! Hand evaluation at x = 50 km, y = 50 km: xtil = 1/6 and bx = -150 - 728.8/36 + 343.91/1296 - 50.57/46656 = -169.980,
  ! and the trough term is 500 / (1 + exp(7)) = 0.456, so the depth is 169.980 - 0.456 = 169.524 m.
  call check_real(error, D(dG%isc,dG%jsc)*fx%US%Z_to_m, 169.524, thr=0.01, &
                  more="ISOMIP: depth at x=50 km, y=50 km by hand [m]")
  call check(error, all(D(dG%isc:dG%iec,dG%jsc:dG%jec)*fx%US%Z_to_m <= 720.0 + 1.0e-9), &
             more="ISOMIP: depths never exceed the bedrock limit")
  call check(error, D(dG%isc+3,dG%jsc+1) > D(dG%isc,dG%jsc+1), more="ISOMIP: the east is deeper than the west")
  call end_case(fx, dG)
end subroutine test_isomip_3d

!> In the 2-d setup the along-channel profile is taken through the middle of the channel so the depth
!! does not depend on y.
subroutine test_isomip_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]
  integer :: i, j

  call begin_case(fx, "user_topo_isomip2d", [character(len=60) :: 'ISOMIP_2D = True', &
                  'ISOMIP_MAX_BEDROCK = 650.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call ISOMIP_initialize_topography(D, dG, fx%PF, dG%max_depth, fx%US)
  do j=1,3 ; do i=1,4
    want(i,j) = isomip_depth(dG%geoLonT(dG%isc+i-1, dG%jsc+j-1), 0.0, 650.0, .true., 1000.0, 0.0)
  enddo ; enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-11, "ISOMIP 2d")
  do i=1,4
    call check_real(error, D(dG%isc+i-1,dG%jsc+2), D(dG%isc+i-1,dG%jsc), thr=0.0, &
                    more="ISOMIP 2d: depth does not vary across the channel")
  enddo
  ! At x = 350 km, xtil = 7/6 and bx = -150 - 728.8*1.3611 + 343.91*1.8526 - 50.57*2.5216 = -632.4 m, which is
  ! within the 650 m limit.
  call check_real(error, D(dG%isc+3,dG%jsc)*fx%US%Z_to_m, 632.4, thr=1.0, &
                  more="ISOMIP 2d: depth at x=350 km by hand [m]")
  call end_case(fx, dG)
end subroutine test_isomip_2d

!> The maximum depth argument caps the depth, and depths below the minimum depth are set to half of it.
subroutine test_isomip_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]
  integer :: i, j

  call begin_case(fx, "user_topo_isomip_lim", [character(len=60) :: 'MINIMUM_DEPTH = 400.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call ISOMIP_initialize_topography(D, dG, fx%PF, 600.0*fx%US%m_to_Z, fx%US)
  do j=1,3 ; do i=1,4
    want(i,j) = isomip_depth(dG%geoLonT(dG%isc+i-1, dG%jsc+j-1), dG%geoLatT(dG%isc+i-1, dG%jsc+j-1), &
                             720.0, .false., 600.0, 400.0)
  enddo ; enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-11, "ISOMIP limits")
  call check_real(error, D(dG%isc,dG%jsc)*fx%US%Z_to_m, 200.0, thr=1.0e-9, &
                  more="ISOMIP: the shallow west side is set to half of the minimum depth [m]")
  call check_real(error, D(dG%isc+3,dG%jsc)*fx%US%Z_to_m, 600.0, thr=1.0e-9, &
                  more="ISOMIP: the deep east side is capped at the maximum depth argument [m]")
  call end_case(fx, dG)
end subroutine test_isomip_limits

!> The trough depth and half-width, the side wall width, the domain width and the along-flow length scale of ISOMIP
!! are set to values that are not their defaults: 300 m, 20 km, 8 km, 90 km and 400 km.  With LENLAT = 80 km the rows
!! are at y = 13.3, 40 and 66.7 km, so that the first and last are on the side walls, which are at
!! 45 +- 20 km, and the middle one is in the trough.  The bedrock limit is raised to 2000 m so that it is not active.
!! At x = 50 km and y = 40 km, by hand, xtil = 1/8 and bx = -150 - 728.8/64 + 343.91/4096 - 50.57/262144 = -161.30 m,
!! and the trough term is 300 / (1 + exp(-2 (40 - 45 - 20) / 8)) + 300 / (1 + exp(2 (40 - 45 + 20) / 8)) =
!! 300 / (1 + exp(6.25)) + 300 / (1 + exp(3.75)) = 0.578 + 6.893 = 7.471 m, so the depth is 153.83 m.
!! The 2-d setup is limited by the maximum and minimum depths in the same way as the 3-d setup.
subroutine test_isomip_params(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]
  integer :: i, j

  call begin_case(fx, "user_topo_isomip_par", [character(len=60) :: 'LENLAT = 80.0', &
                  'ISOMIP_TROUGH_DEPTH = 300.0', 'ISOMIP_TROUGH_WIDTH = 20.0e3', 'ISOMIP_SIDE_WIDTH = 8.0e3', &
                  'ISOMIP_DOMAIN_WIDTH = 90.0e3', 'ISOMIP_BEDROCK_LENGTH = 400.0e3', 'ISOMIP_MAX_BEDROCK = 2000.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call ISOMIP_initialize_topography(D, dG, fx%PF, dG%max_depth, fx%US)
  do j=1,3 ; do i=1,4
    want(i,j) = isomip_depth(dG%geoLonT(dG%isc+i-1, dG%jsc+j-1), dG%geoLatT(dG%isc+i-1, dG%jsc+j-1), &
                             2000.0, .false., 1000.0, 0.0, dc=300.0, fc=8.0e3, wc=20.0e3, ly=90.0e3, xbar=400.0e3)
  enddo ; enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-11, "ISOMIP parameters")
  call check_real(error, D(dG%isc,dG%jsc+1)*fx%US%Z_to_m, 153.83, thr=0.01, &
                  more="ISOMIP parameters: depth at x=50 km, y=40 km by hand [m]")
  call check_real(error, dG%geoLatT(dG%isc,dG%jsc+1), 40.0, thr=1.0e-12, more="ISOMIP parameters: the middle row [km]")
  call end_case(fx, dG)

  ! In the 2-d setup the trough term is 2 dc / (1 + exp(2 wc / fc)), here 200 / (1 + exp(1)) = 53.79 m with a trough
  ! depth of 100 m, a half-width of 4 km and a side wall width of 8 km.  At x = 50 km the bedrock length of 400 km
  ! gives bx = -161.30 m as above, so the depth is 107.51 m.
  call begin_case(fx, "user_topo_isomip2d_par", [character(len=60) :: 'ISOMIP_2D = True', &
                  'ISOMIP_TROUGH_DEPTH = 100.0', 'ISOMIP_TROUGH_WIDTH = 4.0e3', 'ISOMIP_SIDE_WIDTH = 8.0e3', &
                  'ISOMIP_BEDROCK_LENGTH = 400.0e3'], dG)
  D(:,:) = -1.0
  call ISOMIP_initialize_topography(D, dG, fx%PF, dG%max_depth, fx%US)
  do j=1,3 ; do i=1,4
    want(i,j) = isomip_depth(dG%geoLonT(dG%isc+i-1, dG%jsc+j-1), 0.0, 720.0, .true., 1000.0, 0.0, &
                             dc=100.0, fc=8.0e3, wc=4.0e3, xbar=400.0e3)
  enddo ; enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-11, "ISOMIP 2d parameters")
  call check_real(error, D(dG%isc,dG%jsc)*fx%US%Z_to_m, 107.51, thr=0.01, &
                  more="ISOMIP 2d parameters: depth at x=50 km by hand [m]")
  call end_case(fx, dG)

  ! The 2-d setup with a minimum depth of 400 m and a maximum depth of 600 m: the bedrock depths are about 170, 312,
  ! 507 and 632 m at x = 50, 150, 250 and 350 km, so the first two are set to half of the minimum depth, the third is
  ! kept and the last is capped.
  call begin_case(fx, "user_topo_isomip2d_lim", [character(len=60) :: 'ISOMIP_2D = True', &
                  'MINIMUM_DEPTH = 400.0'], dG)
  D(:,:) = -1.0
  call ISOMIP_initialize_topography(D, dG, fx%PF, 600.0*fx%US%m_to_Z, fx%US)
  do j=1,3 ; do i=1,4
    want(i,j) = isomip_depth(dG%geoLonT(dG%isc+i-1, dG%jsc+j-1), 0.0, 720.0, .true., 600.0, 400.0)
  enddo ; enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-11, "ISOMIP 2d limits")
  do j=1,3
    want(:,j) = [200.0, 200.0, want(3,j), 600.0]
  enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-11, "ISOMIP 2d limits by hand")
  call check_real(error, D(dG%isc+2,dG%jsc)*fx%US%Z_to_m, 507.2, thr=0.1, &
                  more="ISOMIP 2d limits: depth at x=250 km by hand, between the limits [m]")
  call end_case(fx, dG)
end subroutine test_isomip_params

!> The Kelvin wave domain has two land wedges, cut by lines that leave the south and north walls at the
!! ROTATED_COAST_ANGLE.  With a 30 degree angle and no offset across the domain, a cell is land on the southern
!! side if it is east of x = 100 km and y / (x - 100 km) < tan(30 deg) = 0.577, which includes (250,50)
!! and (350,50), and not (150,50), (250,150) or (350,150).  On the north side the line is the mirror image about the
!! center of the domain, giving land at (50,250) and (150,250).
subroutine test_kelvin(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]

  call begin_case(fx, "user_topo_kelvin", [character(len=60) :: 'ROTATED_COAST_ANGLE = 30.0', &
                  'ROTATED_COAST_OFFSET_2 = 0.0', 'MINIMUM_DEPTH = 10.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call Kelvin_initialize_topography(D, dG, fx%PF, dG%max_depth, fx%US)
  want(:,:) = 1000.0
  want(3:4,1) = 5.0  ! Southern wedge, at y = 50 km: x = 250 and 350 km
  want(1:2,3) = 5.0  ! Northern wedge, at y = 250 km: x = 50 and 150 km
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "Kelvin")
  call end_case(fx, dG)

  ! The default offsets and angle leave a domain this small entirely open.
  call begin_case(fx, "user_topo_kelvin_def", [character(len=60) :: 'MAXIMUM_DEPTH = 1000.0'], dG)
  D(:,:) = -1.0
  call Kelvin_initialize_topography(D, dG, fx%PF, dG%max_depth, fx%US)
  want(:,:) = 1000.0
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "Kelvin default")
  call end_case(fx, dG)

  ! With both offsets set, the southern line leaves the point (20 km, -50 km), so a cell is land if x > 20 km and
  ! (y + 50 km) / (x - 20 km) < tan(35 deg) = 0.700: this is (250,50) at 0.435, (350,50) at 0.303 and (350,150) at
  ! 0.606, and not (150,50) at 0.769 or (250,150) at 0.870.  The northern line leaves (380 km, 350 km) and gives the
  ! mirror image, with land at (150,250), (50,250) and (50,150).  With either offset at 0 or at its default, or with
  ! the two offsets exchanged, some of these cells change.
  call begin_case(fx, "user_topo_kelvin_off", [character(len=60) :: 'ROTATED_COAST_ANGLE = 35.0', &
                  'ROTATED_COAST_OFFSET_1 = 20.0', 'ROTATED_COAST_OFFSET_2 = 50.0', 'MINIMUM_DEPTH = 10.0'], dG)
  D(:,:) = -1.0
  call Kelvin_initialize_topography(D, dG, fx%PF, dG%max_depth, fx%US)
  want(:,:) = 1000.0
  want(3:4,1) = 5.0 ; want(4,2) = 5.0 ! Southern wedge
  want(1:2,3) = 5.0 ; want(1,2) = 5.0 ! Northern wedge
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "Kelvin with offsets")
  call end_case(fx, dG)
end subroutine test_kelvin

!> DOME topography: on the shelf (north of the shelf edge, here y = 100 km) the depth is the shelf depth in the
!! inflow channel and the minimum depth elsewhere, and to the south the depth increases down the slope at
!! DOME_TOPOG_SLOPE, from the shelf depth, up to the maximum depth.
subroutine test_dome(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]

  call begin_case(fx, "user_topo_dome", [character(len=60) :: 'DOME_SHELF_EDGE_LAT = 100.0', &
                  'DOME_INFLOW_LON = 100.0', 'DOME_INFLOW_WIDTH = 100.0', 'MINIMUM_DEPTH = 10.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call DOME_initialize_topography(D, dG, fx%PF, 2000.0*fx%US%m_to_Z, fx%US)
  ! South of the edge, y = 50 km: 600 m + 0.01 * (100 - 50) km = 600 m + 500 m.
  want(:,1) = 1100.0
  ! North of the edge the channel (100 < x < 200 km) has the shelf depth, and the rest is land at half the
  ! minimum depth.
  want(:,2:3) = 5.0
  want(2,2:3) = 600.0
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "DOME")
  ! With a smaller maximum depth the slope is truncated.
  call DOME_initialize_topography(D, dG, fx%PF, 800.0*fx%US%m_to_Z, fx%US)
  call check_real(error, D(dG%isc,dG%jsc)*fx%US%Z_to_m, 800.0, thr=1.0e-9, &
                  more="DOME: the slope is truncated at the maximum depth [m]")
  call end_case(fx, dG)
end subroutine test_dome

!> DOME with a slope, a shelf depth and an inflow width that are not the defaults, and with shelf depths that are
!! deeper than the maximum depth or shallower than the minimum depth.
subroutine test_dome_params(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]

  ! A slope of 0.005 from a 300 m shelf gives 300 m + 0.005 * 50 km = 550 m at y = 50 km, and the 200 km wide inflow
  ! channel from x = 100 km includes the cells at x = 150 and 250 km.
  call begin_case(fx, "user_topo_dome_par", [character(len=60) :: 'DOME_SHELF_EDGE_LAT = 100.0', &
                  'DOME_INFLOW_LON = 100.0', 'DOME_INFLOW_WIDTH = 200.0', 'DOME_TOPOG_SLOPE = 0.005', &
                  'DOME_SHELF_DEPTH = 300.0', 'MINIMUM_DEPTH = 10.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call DOME_initialize_topography(D, dG, fx%PF, 2000.0*fx%US%m_to_Z, fx%US)
  want(:,1) = 550.0
  want(:,2:3) = 5.0
  want(2:3,2:3) = 300.0
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "DOME parameters")
  call end_case(fx, dG)

  ! A 1200 m shelf is deeper than the maximum depth of 1000 m, so the inflow channel and the slope are at 1000 m.
  call begin_case(fx, "user_topo_dome_deep", [character(len=60) :: 'DOME_SHELF_EDGE_LAT = 100.0', &
                  'DOME_INFLOW_LON = 100.0', 'DOME_SHELF_DEPTH = 1200.0', 'MINIMUM_DEPTH = 10.0'], dG)
  D(:,:) = -1.0
  call DOME_initialize_topography(D, dG, fx%PF, 1000.0*fx%US%m_to_Z, fx%US)
  want(:,1) = 1000.0
  want(:,2:3) = 5.0
  want(2,2:3) = 1000.0
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "DOME shelf deeper than the maximum depth")
  call end_case(fx, dG)

  ! An 8 m shelf is shallower than the minimum depth of 10 m, so the inflow channel is land at half of the minimum
  ! depth, while the slope south of the edge is 8 m + 0.01 * 50 km = 508 m.
  call begin_case(fx, "user_topo_dome_shallow", [character(len=60) :: 'DOME_SHELF_EDGE_LAT = 100.0', &
                  'DOME_INFLOW_LON = 100.0', 'DOME_SHELF_DEPTH = 8.0', 'MINIMUM_DEPTH = 10.0'], dG)
  D(:,:) = -1.0
  call DOME_initialize_topography(D, dG, fx%PF, 2000.0*fx%US%m_to_Z, fx%US)
  want(:,1) = 508.0
  want(:,2:3) = 5.0
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "DOME shelf shallower than the minimum depth")
  call end_case(fx, dG)
end subroutine test_dome_params

!> The 2-d DOME topography has a flat shelf of depth 0.2 of the maximum out to a fraction of 0.1 of the domain,
!! a linear slope to the full depth at 1 - 0.3 = 0.7 of the domain, and a flat basin beyond.  The cell centers are
!! at x/L = 0.125, 0.375, 0.625 and 0.875, so the depths are max * (0.2 + 0.8 (x - 0.1) / 0.6) = 0.2333,
!! 0.5667 and 0.9 times the maximum depth for the first three and the full depth for the last.
subroutine test_dome2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]
  integer :: j

  call begin_case(fx, "user_topo_dome2d", [character(len=60) :: 'MAXIMUM_DEPTH = 1000.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call DOME2d_initialize_topography(D, dG, fx%PF, dG%max_depth)
  do j=1,3
    want(:,j) = [1000.0*(0.2 + 0.8*0.025/0.6), 1000.0*(0.2 + 0.8*0.275/0.6), 1000.0*(0.2 + 0.8*0.525/0.6), 1000.0]
  enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "DOME2d")
  call end_case(fx, dG)

  ! A shelf that is 50% of the domain and 50% as deep, with a basin from 0.8 on, puts the first two cells on the
  ! flat shelf (x <= 0.5), the third on the slope and the fourth in the basin.
  call begin_case(fx, "user_topo_dome2d_b", [character(len=60) :: 'DOME2D_SHELF_WIDTH = 0.5', &
                  'DOME2D_BASIN_WIDTH = 0.2', 'DOME2D_SHELF_DEPTH = 0.5'], dG)
  D(:,:) = -1.0
  call DOME2d_initialize_topography(D, dG, fx%PF, dG%max_depth)
  ! x = 0.125 and 0.375 are on the shelf, x = 0.625 is on the slope (0.5 to 0.8) 0.125 / 0.3 = 5/12 of the way down,
  ! and 0.875 is in the basin.
  do j=1,3
    want(:,j) = [500.0, 500.0, 500.0 + 500.0*0.125/0.3, 1000.0]
  enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "DOME2d shelf")
  call end_case(fx, dG)
end subroutine test_dome2d

!> The dumbbell has two reservoirs at either end of a channel.  With DUMBBELL_LEN = 400 km and the domain centered on
!! the origin, the channel is |x| <= 0.25 * 400 = 100 km, and it is closed to the north and south of the
!! central fraction of the domain: with DUMBBELL_FRACTION = 0.5, y/L_y <= -0.25 or >= 0.25 is land.  The cell centers
!! are x = -150, -50, 50, 150 km and y = -100, 0, 100 km, so the four cells at x = +-50 km and y = +-100 km are land
!! and the others are at the maximum depth.  The rotated dumbbell exchanges the roles of the axes.
subroutine test_dumbbell(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]

  call begin_case(fx, "user_topo_dumbbell", [character(len=60) :: 'WESTLON = -200.0', 'SOUTHLAT = -150.0', &
                  'DUMBBELL_LEN = 400.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call dumbbell_initialize_topography(D, dG, fx%PF, dG%max_depth)
  want(:,:) = 1000.0
  want(2:3,1) = 0.0 ; want(2:3,3) = 0.0
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "dumbbell")
  call end_case(fx, dG)

  ! Rotated: |y| / 300 km <= 0.25 is the channel, which includes only y = 0 and, in x, the land is x/L_x <= -0.25
  ! or >= 0.25 with L_x = 400 km, which are x = -150 and 150 km.
  call begin_case(fx, "user_topo_dumbbell_rot", [character(len=60) :: 'WESTLON = -200.0', 'SOUTHLAT = -150.0', &
                  'DUMBBELL_LEN = 300.0', 'DUMBBELL_ROTATION = True'], dG)
  D(:,:) = -1.0
  call dumbbell_initialize_topography(D, dG, fx%PF, dG%max_depth)
  want(:,:) = 1000.0
  want(1,2) = 0.0 ; want(4,2) = 0.0
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "dumbbell rotated")
  call end_case(fx, dG)

  ! The cells at x = +-50 km are 50 km on either side of the edge of the channel at 0.25 DUMBBELL_LEN: inside it
  ! with DUMBBELL_LEN = 220 km (50 / 220 = 0.227) and outside of it with 180 km (50 / 180 = 0.278).
  call begin_case(fx, "user_topo_dumbbell_220", [character(len=60) :: 'WESTLON = -200.0', 'SOUTHLAT = -150.0', &
                  'DUMBBELL_LEN = 220.0'], dG)
  D(:,:) = -1.0
  call dumbbell_initialize_topography(D, dG, fx%PF, dG%max_depth)
  want(:,:) = 1000.0
  want(2:3,1) = 0.0 ; want(2:3,3) = 0.0
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "dumbbell, length 220 km")
  call end_case(fx, dG)
  call begin_case(fx, "user_topo_dumbbell_180", [character(len=60) :: 'WESTLON = -200.0', 'SOUTHLAT = -150.0', &
                  'DUMBBELL_LEN = 180.0'], dG)
  D(:,:) = -1.0
  call dumbbell_initialize_topography(D, dG, fx%PF, dG%max_depth)
  want(:,:) = 1000.0
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "dumbbell, length 180 km")
  call end_case(fx, dG)

  ! With DUMBBELL_FRACTION = 0.8 the channel is open for |y| / L_y < 0.4, which includes y = +-100 km (1/3).
  call begin_case(fx, "user_topo_dumbbell_frac", [character(len=60) :: 'WESTLON = -200.0', 'SOUTHLAT = -150.0', &
                  'DUMBBELL_LEN = 220.0', 'DUMBBELL_FRACTION = 0.8'], dG)
  D(:,:) = -1.0
  call dumbbell_initialize_topography(D, dG, fx%PF, dG%max_depth)
  want(:,:) = 1000.0
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "dumbbell, fraction 0.8")
  call end_case(fx, dG)

  ! Rotated with DUMBBELL_FRACTION = 0.2, the channel at y = 0 is closed for |x| / L_x >= 0.1, which includes all of its
  ! cells (|x| / L_x = 0.125 and 0.375).
  call begin_case(fx, "user_topo_dumbbell_rfrac", [character(len=60) :: 'WESTLON = -200.0', 'SOUTHLAT = -150.0', &
                  'DUMBBELL_LEN = 300.0', 'DUMBBELL_ROTATION = True', 'DUMBBELL_FRACTION = 0.2'], dG)
  D(:,:) = -1.0
  call dumbbell_initialize_topography(D, dG, fx%PF, dG%max_depth)
  want(:,:) = 1000.0
  want(:,2) = 0.0
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "dumbbell rotated, fraction 0.2")
  call end_case(fx, dG)
end subroutine test_dumbbell

!> DOME and the dumbbell convert their lengths to the axis units when AXIS_UNITS = "m", so the same setup with axes in
!! meters gives the same depths as with axes in km (the cases of test_dome and test_dumbbell).  DUMBBELL_LEN is still
!! given in km, although it is logged with the units of the axes (#406).
subroutine test_axis_units_m(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]

  call begin_case(fx, "user_topo_dome_m", [character(len=60) :: 'AXIS_UNITS = "m"', 'LENLON = 400.0e3', &
                  'LENLAT = 300.0e3', 'DOME_SHELF_EDGE_LAT = 100.0', 'DOME_INFLOW_LON = 100.0', &
                  'DOME_INFLOW_WIDTH = 100.0', 'MINIMUM_DEPTH = 10.0'], dG)
  call check_real(error, dG%geoLatT(dG%isc,dG%jsc+1), 150.0e3, thr=1.0e-12*150.0e3, more="DOME in m: the axes are in m")
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call DOME_initialize_topography(D, dG, fx%PF, 2000.0*fx%US%m_to_Z, fx%US)
  want(:,1) = 1100.0
  want(:,2:3) = 5.0
  want(2,2:3) = 600.0
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "DOME with axes in m")
  call end_case(fx, dG)

  call begin_case(fx, "user_topo_dumbbell_m", [character(len=60) :: 'AXIS_UNITS = "m"', 'LENLON = 400.0e3', &
                  'LENLAT = 300.0e3', 'WESTLON = -200.0e3', 'SOUTHLAT = -150.0e3', 'DUMBBELL_LEN = 400.0'], dG)
  D(:,:) = -1.0
  call dumbbell_initialize_topography(D, dG, fx%PF, dG%max_depth)
  want(:,:) = 1000.0
  want(2:3,1) = 0.0 ; want(2:3,3) = 0.0
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "dumbbell with axes in m")
  call end_case(fx, dG)

  call begin_case(fx, "user_topo_dumbbell_rot_m", [character(len=60) :: 'AXIS_UNITS = "m"', 'LENLON = 400.0e3', &
                  'LENLAT = 300.0e3', 'WESTLON = -200.0e3', 'SOUTHLAT = -150.0e3', 'DUMBBELL_LEN = 300.0', &
                  'DUMBBELL_ROTATION = True'], dG)
  D(:,:) = -1.0
  call dumbbell_initialize_topography(D, dG, fx%PF, dG%max_depth)
  want(:,:) = 1000.0
  want(1,2) = 0.0 ; want(4,2) = 0.0
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "dumbbell rotated with axes in m")
  call end_case(fx, dG)
end subroutine test_axis_units_m

!> The Phillips topography is the maximum depth minus a ridge of height HTOP and a mountain of height
!! 2/3 HTOP.  Here the domain is 400 x 300 km, so the ridge spans x1 = 40 to x2 = 140 km, with the Drake-like gap
!! from y1 = 105 to y2 = 255 km cutting a hole of 1 - sin^2 in it, and the mountain spans x3 = 173.2 to
!! x4 = 323.2 km within y1 < y < y2.
subroutine test_phillips(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]
  real :: ridge, hill ! Height fractions of the ridge and mountain [nondim]
  real, parameter :: htop = 200.0 ! The height of the topography [m]

  call begin_case(fx, "user_topo_phillips", [character(len=60) :: 'PHILLIPS_HTOP = 200.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call Phillips_initialize_topography(D, dG, fx%PF, dG%max_depth, fx%US)
  want(:,:) = 1000.0
  ! x = 50 km is within the ridge, at (50 - 40) / 100 of the way across
  ridge = sin(pi*0.1)**2
  want(1,1) = 1000.0 - htop*ridge ! y = 50 km is south of the gap in the ridge, so there is the full ridge
  want(1,2) = 1000.0 - htop*ridge*(1.0 - sin(pi*(150.0-105.0)/150.0)**2) ! y = 150 km is within the gap
  want(1,3) = 1000.0 - htop*ridge*(1.0 - sin(pi*(250.0-105.0)/150.0)**2)
  ! The mountain is only present at y = 150 and 250 km, and x = 250 km.
  hill = sin(pi*(250.0-173.2)/150.0)**2
  want(3,2) = 1000.0 - htop*2.0/3.0*hill*sin(pi*(150.0-105.0)/150.0)**2
  want(3,3) = 1000.0 - htop*2.0/3.0*hill*sin(pi*(250.0-105.0)/150.0)**2
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-11, "Phillips")
  call check(error, all(D(dG%isc:dG%iec,dG%jsc:dG%jec)*fx%US%Z_to_m <= 1000.0 + 1.0e-9), &
             more="Phillips: nowhere deeper than the maximum depth")
  call end_case(fx, dG)
end subroutine test_phillips

!> The seamount depth is the maximum depth times 1 - delta exp(-(x/Lx)^2 - (y/Ly)^2), with x and y measured
!! from the center of the domain as fractions of the domain.  It is symmetric about the center and independent of
!! y when Ly = 0.
subroutine test_seamount(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]
  real :: x(4), y(3) ! Normalized positions relative to the center of the domain [nondim]
  integer :: i, j

  call begin_case(fx, "user_topo_seamount", [character(len=60) :: 'SEAMOUNT_DELTA = 0.6', &
                  'SEAMOUNT_X_LENGTH_SCALE = 200.0', 'SEAMOUNT_Y_LENGTH_SCALE = 150.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call seamount_initialize_topography(D, dG, fx%PF, dG%max_depth)
  x = [-0.375, -0.125, 0.125, 0.375] ; y = [-1.0/3.0, 0.0, 1.0/3.0]
  do j=1,3 ; do i=1,4
    ! Lx = 200 / 400 = 0.5 and Ly = 150 / 300 = 0.5 of the domain
    want(i,j) = 1000.0 * (1.0 - 0.6*exp(-(x(i)/0.5)**2 - (y(j)/0.5)**2))
  enddo ; enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-11, "seamount")
  do j=1,3
    call check_real(error, D(dG%isc,dG%jsc+j-1), D(dG%isc+3,dG%jsc+j-1), thr=1.0e-12*1000.0*fx%US%m_to_Z, &
                    more="seamount: symmetric about the center in x")
  enddo
  call check(error, D(dG%isc+1,dG%jsc+1) < D(dG%isc,dG%jsc), more="seamount: shallowest near the center")
  call end_case(fx, dG)

  ! A zero length scale in y makes the seamount a ridge that is uniform in y.
  call begin_case(fx, "user_topo_seamount_y0", [character(len=60) :: 'SEAMOUNT_X_LENGTH_SCALE = 100.0'], dG)
  D(:,:) = -1.0
  call seamount_initialize_topography(D, dG, fx%PF, dG%max_depth)
  do i=1,4
    call check_real(error, D(dG%isc+i-1,dG%jsc+2), D(dG%isc+i-1,dG%jsc), thr=0.0, &
                    more="seamount: no dependence on y when the y length scale is zero")
    call check_real(error, D(dG%isc+i-1,dG%jsc)*fx%US%Z_to_m, 1000.0*(1.0 - 0.5*exp(-((x(i)/0.25)**2))), &
                    thr=1.0e-9, more="seamount: Gaussian ridge with default height 0.5 and Lx = 100 km")
  enddo
  call end_case(fx, dG)

  ! A zero length scale in x makes the seamount a ridge that is uniform in x, here with Ly = 150 / 300 = 0.5.
  call begin_case(fx, "user_topo_seamount_x0", [character(len=60) :: 'SEAMOUNT_X_LENGTH_SCALE = 0.0', &
                  'SEAMOUNT_Y_LENGTH_SCALE = 150.0'], dG)
  D(:,:) = -1.0
  call seamount_initialize_topography(D, dG, fx%PF, dG%max_depth)
  do j=1,3
    want(:,j) = 1000.0*(1.0 - 0.5*exp(-((y(j)/0.5)**2)))
  enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-11, "seamount with a zero x length scale")
  call end_case(fx, dG)
end subroutine test_seamount

!> The dense water domain is made of five sections, whose widths are DENSE_WATER_DOMAIN_PARAMS as fractions
!! of the domain.  With widths 0.1, 0.2, 0.3, 0.2 and 0.2 the sections end at 0.1, 0.3, 0.6, 0.8 and 1.0, so
!! the cell at x/L = 0.125 is on the downslope, 0.375 is on the sill, 0.625 is on the upslope and 0.875 is on the
!! shelf.  The depth goes linearly from the maximum depth to the sill depth across the downslope.
subroutine test_dense_water(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]
  integer :: j

  call begin_case(fx, "user_topo_dense", [character(len=60) :: 'DENSE_WATER_DOMAIN_PARAMS = 0.1, 0.2, 0.3, 0.2, 0.2', &
                  'DENSE_WATER_SILL_DEPTH = 0.3', 'DENSE_WATER_SHELF_DEPTH = 0.1'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call dense_water_initialize_topography(D, dG, fx%PF, dG%max_depth)
  do j=1,3
    ! Downslope: 1000 - 0.7*1000*(0.125 - 0.1)/0.2 = 912.5 m.  Sill: 0.3*1000.
    ! Upslope: 300 + (0.1 - 0.3)*1000*(0.625 - 0.6)/0.2 = 275 m.  Shelf: 0.1*1000.
    want(:,j) = [912.5, 300.0, 275.0, 100.0]
  enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "dense water")
  call end_case(fx, dG)

  ! With a 0.2 wide open ocean the first cell is at the maximum depth.  The default sill and shelf depths are
  ! 0.2 and 0.4 of the depth, so the cell at x/L = 0.375 (on the downslope that ends at 0.4) is
  ! 1000 - 0.8*1000*(0.375-0.2)/0.2 = 300 m.
  call begin_case(fx, "user_topo_dense_b", &
    [character(len=60) :: 'DENSE_WATER_DOMAIN_PARAMS = 0.2, 0.2, 0.2, 0.2, 0.2'], dG)
  D(:,:) = -1.0
  call dense_water_initialize_topography(D, dG, fx%PF, dG%max_depth)
  call check_real(error, D(dG%isc,dG%jsc)*fx%US%Z_to_m, 1000.0, thr=1.0e-9, more="dense water: open ocean depth [m]")
  call check_real(error, D(dG%isc+1,dG%jsc)*fx%US%Z_to_m, 300.0, thr=1.0e-9, &
                  more="dense water: downslope with the default sill depth [m]")
  call check_real(error, D(dG%isc+2,dG%jsc)*fx%US%Z_to_m, 200.0 + 200.0*0.025/0.2, thr=1.0e-9, &
                  more="dense water: upslope with the default shelf depth [m]")
  call check_real(error, D(dG%isc+3,dG%jsc)*fx%US%Z_to_m, 400.0, thr=1.0e-9, more="dense water: shelf depth [m]")
  call end_case(fx, dG)
end subroutine test_dense_water

!> The benchmark basin depth is -2 H_max (y (1 + 0.6 cos(4 pi x)) + 0.75 exp(-6 y) + 0.05 cos(10 pi x) - 0.7), limited
!! to H_max (700 m here, so that the scale factor is 1400 m), and set to zero where it is below the minimum depth,
!! where x and y are the fractions of the domain.  The limit to H_max is never active, as the formula reaches at
!! most 0.992 H_max anywhere in the domain, so no test can exercise it.  At the middle of the basin y = 1/2 and
!! x = 3/8 the cosine of 4 pi x is zero, so the unlimited depth is -1400 (0.5 + 0.75 exp(-3) + 0.05 cos(3.75 pi) - 0.7).
subroutine test_benchmark(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]
  real :: x, y ! Fractions of the domain [nondim]
  integer :: i, j

  call begin_case(fx, "user_topo_bench", [character(len=60) :: 'MINIMUM_DEPTH = 250.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call benchmark_initialize_topography(D, dG, fx%PF, 700.0*fx%US%m_to_Z, fx%US)
  do j=1,3 ; do i=1,4
    x = (real(i) - 0.5)/4.0 ; y = (real(j) - 0.5)/3.0
    want(i,j) = -1400.0*(y*(1.0 + 0.6*cos(4.0*pi*x)) + 0.75*exp(-6.0*y) + 0.05*cos(10.0*pi*x) - 0.7)
    if (want(i,j) > 700.0) want(i,j) = 700.0
    if (want(i,j) < 250.0) want(i,j) = 0.0
  enddo ; enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-11, "benchmark")
  ! By hand the unlimited depth at the center of the basin is 178.23 m, which is below the minimum depth of 250 m.
  call check_real(error, D(dG%isc+1,dG%jsc+1)*fx%US%Z_to_m, 0.0, thr=0.0, &
                  more="benchmark: a depth below the minimum depth is set to zero [m]")
  call check(error, any(want == 0.0) .and. any(want > 250.0), more="benchmark: the minimum depth limit is exercised")
  call end_case(fx, dG)
end subroutine test_benchmark

!> The Neverworld topography has walls at the north and south, continents, and a roughness.  Points are placed
!! directly in the grid, since the continents are narrow compared to the cells of the default grid.
!! Without continents or roughness it is flat at the maximum depth except in the walls, where 1 - 1.1 spike is
!! below zero and the depth is zero.  Africa is the term 1.2 spike(x - 0.5, 0.2) spike(min(0, y - 0.55), 0.2),
!! with spike(x, L) = 1 - sin(pi min(|x/L|, 0.5)), which at x = 0.5 and y = 0.5 is 1.2 (1 - sin(pi/4)) = 0.3515.
subroutine test_neverworld(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  integer :: i, j
  real :: x, y ! Fractions of the domain [nondim]
  real :: xs(4) ! The zonal positions of the cells as fractions of the domain [nondim]

  call begin_case(fx, "user_topo_never", [character(len=60) :: 'NL_ROUGHNESS_AMP = 0.0', 'NL_CONTINENT_AMP = 0.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  ! Put the first row of cells in the southern wall (y = 0), the second at the center line and the third in the
  ! northern wall (y = 1), at x = 0.5, 0.3, 0.6 and 0.9.
  xs = [0.5, 0.3, 0.6, 0.9]
  do i=1,4
    dG%geoLonT(dG%isc+i-1,dG%jsc:dG%jec) = dG%west_lon + dG%len_lon*xs(i)
  enddo
  dG%geoLatT(:,dG%jsc) = dG%south_lat ; dG%geoLatT(:,dG%jsc+1) = dG%south_lat + 0.5*dG%len_lat
  dG%geoLatT(:,dG%jsc+2) = dG%south_lat + dG%len_lat
  call Neverworld_initialize_topography(D, dG, fx%PF, dG%max_depth)
  do i=1,4
    call check_real(error, D(dG%isc+i-1,dG%jsc)*fx%US%Z_to_m, 0.0, thr=0.0, more="Neverworld: southern wall is land")
    call check_real(error, D(dG%isc+i-1,dG%jsc+1)*fx%US%Z_to_m, 1000.0, thr=1.0e-9, &
                    more="Neverworld: open ocean at the maximum depth without continents or roughness")
    call check_real(error, D(dG%isc+i-1,dG%jsc+2)*fx%US%Z_to_m, 0.0, thr=0.0, more="Neverworld: northern wall is land")
  enddo
  call end_case(fx, dG)

  ! With the continents, the value at the southern edge of Africa x = 0.5, y = 0.5.
  call begin_case(fx, "user_topo_never_c", [character(len=60) :: 'NL_ROUGHNESS_AMP = 0.0'], dG)
  D(:,:) = -1.0
  dG%geoLonT(:,:) = dG%west_lon + 0.5*dG%len_lon ; dG%geoLatT(:,:) = dG%south_lat + 0.5*dG%len_lat
  call Neverworld_initialize_topography(D, dG, fx%PF, dG%max_depth)
  call check_real(error, D(dG%isc,dG%jsc)*fx%US%Z_to_m, 1000.0*(1.0 - 1.2*(1.0 - sin(pi*0.25))), thr=1.0e-9, &
                  more="Neverworld: Africa at x = 0.5, y = 0.5 [m]")
  ! At x=0.5, y=0.55 Africa is 1.2 and the depth is clipped at zero
  dG%geoLatT(:,:) = dG%south_lat + 0.55*dG%len_lat
  call Neverworld_initialize_topography(D, dG, fx%PF, dG%max_depth)
  call check_real(error, D(dG%isc,dG%jsc)*fx%US%Z_to_m, 0.0, thr=0.0, &
    more="Neverworld: the continent is above sea level")
  call end_case(fx, dG)

  ! With the default roughness only, the depth has the wavy signal -0.05 cos(14 pi x) sin(14 pi y) -
  ! 0.05 cos(20 pi x) cos(20 pi y) added at points away from all of the features.
  call begin_case(fx, "user_topo_never_r", [character(len=60) :: 'NL_CONTINENT_AMP = 0.0'], dG)
  D(:,:) = -1.0
  do j=1,3 ; do i=1,4
    x = 0.2 + 0.1*real(i) ; y = 0.4 + 0.1*real(j)
    dG%geoLonT(dG%isc+i-1,dG%jsc+j-1) = dG%west_lon + x*dG%len_lon
    dG%geoLatT(dG%isc+i-1,dG%jsc+j-1) = dG%south_lat + y*dG%len_lat
  enddo ; enddo
  call Neverworld_initialize_topography(D, dG, fx%PF, dG%max_depth)
  do j=1,3 ; do i=1,4
    x = 0.2 + 0.1*real(i) ; y = 0.4 + 0.1*real(j)
    call check_real(error, D(dG%isc+i-1,dG%jsc+j-1)*fx%US%Z_to_m, &
                    1000.0*(1.0 - 0.05*cos(14.0*pi*x)*sin(14.0*pi*y) - 0.05*cos(20.0*pi*x)*cos(20.0*pi*y)), &
                    thr=1.0e-9, more="Neverworld: roughness signal [m]")
  enddo ; enddo
  call end_case(fx, dG)
end subroutine test_neverworld

!> The features of Neverworld at points where only one or two of them are not zero, with spike(x, L) =
!! 1 - sin(pi min(|x/L|, 0.5)) and cosbell(x, L) = (1 + cos(pi min(|x/L|, 1))) / 2.  With s = spike(L/4, L) =
!! 1 - sin(pi/4), the fractions of the maximum depth that are taken away are:
!!  - at (0.95, 0.45), South America 1.2 spike(x - 1, 0.2) = 1.2 s and the Drake Passage ridge
!!    0.1 cosbell(x - 1, 0.1) = 0.05;
!!  - at (0.95, 0.20), the ridge alone, 0.05, as South America is multiplied by spike(y - 0.3, 0.2) = 0;
!!  - at (0.16, 0.18), the crest of the Scotia Arc East, 0.5, and at (0.185, 0.115) on its flank,
!!    0.5 cosbell(0.025, 0.05) cosbell(0.065, 0.13)**0.4 = 0.25 * 0.5**0.4;
!!  - at (0.30, 0.03) and (0.30, 0.97), halfway into the southern and northern walls, 1.1 s;
!!  - at (0.97, 0.09), the Antarctic Peninsula 1.2 spike(x - 1, 0.12) spike(y - 0.06, 0.12) = 1.2 s**2 and the ridge
!!    0.1 cosbell(0.03, 0.1) = 0.05 (1 + cos(0.3 pi));
!!  - at (0.08, 0.10), the crest of the Scotia Arc South, 0.4, and the ridge, 0.05 (1 + cos(0.8 pi));
!!  - at (0.09, 0.26), the crest of the Scotia Arc North, 0.4, the ridge, 0.05 (1 + cos(0.9 pi)), and South America
!!    1.2 spike(0.09, 0.2) spike(-0.04, 0.2) = 1.2 (1 - sin(0.45 pi)) (1 - sin(0.2 pi)).
!! The amplitude of the continents NL_CONTINENT_AMP scales all of these but the walls.
subroutine test_neverworld_features(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: xs(9), ys(9) ! The positions as fractions of the domain [nondim]
  real :: frac(9)  ! The fractions of the maximum depth that are taken away [nondim]
  real :: s        ! The spike function at a quarter of its width [nondim]
  real :: amp      ! The amplitude of the continents [nondim]
  real :: want(9)  ! The expected depths [m]
  integer :: m

  s = 1.0 - sin(0.25*pi)
  xs = [0.95, 0.95, 0.16, 0.185, 0.30, 0.30, 0.97, 0.08, 0.09]
  ys = [0.45, 0.20, 0.18, 0.115, 0.03, 0.97, 0.09, 0.10, 0.26]
  frac = [1.2*s + 0.05, 0.05, 0.5, 0.25*0.5**0.4, 1.1*s, 1.1*s, 1.2*s**2 + 0.05*(1.0 + cos(0.3*pi)), &
          0.4 + 0.05*(1.0 + cos(0.8*pi)), &
          0.4 + 0.05*(1.0 + cos(0.9*pi)) + 1.2*(1.0 - sin(0.45*pi))*(1.0 - sin(0.2*pi))]
  do m=1,2
    amp = 1.0 ; if (m == 2) amp = 0.5
    if (m == 1) then
      call begin_case(fx, "user_topo_never_f", [character(len=60) :: 'NL_ROUGHNESS_AMP = 0.0'], dG)
    else
      call begin_case(fx, "user_topo_never_f2", [character(len=60) :: 'NL_ROUGHNESS_AMP = 0.0', &
                      'NL_CONTINENT_AMP = 0.5'], dG)
    endif
    allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
    call place_points(dG, dG%west_lon + xs*dG%len_lon, dG%south_lat + ys*dG%len_lat)
    call Neverworld_initialize_topography(D, dG, fx%PF, dG%max_depth)
    want = 1000.0*(1.0 - amp*frac)
    ! The walls do not depend on the amplitude of the continents.
    want(5:6) = 1000.0*(1.0 - frac(5:6))
    call check_points(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "Neverworld features, NL_CONTINENT_AMP = "// &
                      trim(merge("1.0", "0.5", m == 1)))
    deallocate(D)
    call end_case(fx, dG)
  enddo
end subroutine test_neverworld_features

!> The sloshing topography is flat, and the shelfwave depth is the minimum depth times exp(2 y / Ly), with y
!! measured from the southern boundary: at y = 50, 150 and 250 km with Ly = 100 km these are exp(1), exp(3) and
!! exp(5) times the minimum depth.
subroutine test_sloshing_shelfwave(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]
  integer :: j

  call begin_case(fx, "user_topo_slosh", [character(len=60) :: 'SHELFWAVE_Y_LENGTH_SCALE = 100.0', &
                  'MINIMUM_DEPTH = 20.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call sloshing_initialize_topography(D, dG, fx%PF, 123.0*fx%US%m_to_Z)
  want(:,:) = 123.0
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "sloshing")
  D(:,:) = -1.0
  call shelfwave_initialize_topography(D, dG, fx%PF, dG%max_depth, fx%US)
  do j=1,3
    want(:,j) = 20.0*exp(real(2*j - 1))
  enddo
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-11, "shelfwave")
  call end_case(fx, dG)

  ! A zero length scale in y makes the shelfwave depth uniform, at the minimum depth.
  call begin_case(fx, "user_topo_shelfwave_y0", [character(len=60) :: 'SHELFWAVE_Y_LENGTH_SCALE = 0.0', &
                  'MINIMUM_DEPTH = 20.0'], dG)
  D(:,:) = -1.0
  call shelfwave_initialize_topography(D, dG, fx%PF, dG%max_depth, fx%US)
  want(:,:) = 20.0
  call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, "shelfwave with a zero y length scale")
  call end_case(fx, dG)
end subroutine test_sloshing_shelfwave

!> Set the depths with one of the eight routines whose topography is placed relative to the origin of the axes:
!! 1 DOME2d, 2 dense water, 3 seamount, 4 benchmark, 5 Neverworld, 6 Phillips, 7 shelfwave and 8 Kelvin.
subroutine topography_by_number(n, D, dG, fx)
  integer,                 intent(in)    :: n  !< The number of the routine
  type(dyn_horgrid_type),  pointer       :: dG !< The horizontal grid
  real, dimension(dG%isd:dG%ied,dG%jsd:dG%jed), &
                           intent(out)   :: D  !< The depth [Z ~> m]
  type(test_fixture_type), intent(inout) :: fx !< The model setup

  select case (n)
    case (1) ; call DOME2d_initialize_topography(D, dG, fx%PF, dG%max_depth)
    case (2) ; call dense_water_initialize_topography(D, dG, fx%PF, dG%max_depth)
    case (3) ; call seamount_initialize_topography(D, dG, fx%PF, dG%max_depth)
    case (4) ; call benchmark_initialize_topography(D, dG, fx%PF, dG%max_depth, fx%US)
    case (5) ; call Neverworld_initialize_topography(D, dG, fx%PF, dG%max_depth)
    case (6) ; call Phillips_initialize_topography(D, dG, fx%PF, dG%max_depth, fx%US)
    case (7) ; call shelfwave_initialize_topography(D, dG, fx%PF, dG%max_depth, fx%US)
    case (8) ; call Kelvin_initialize_topography(D, dG, fx%PF, dG%max_depth, fx%US)
  end select
end subroutine topography_by_number

!> The topography of DOME2d, dense water, seamount, benchmark, Neverworld, Phillips, shelfwave and Kelvin is placed
!! relative to the western and southern edges of the domain, so moving the origin of the axes to WESTLON = 130 km and
!! SOUTHLAT = -70 km does not change the depths.  The parameters of each routine are chosen so that its depths vary
!! from cell to cell in the directions that it depends on.
subroutine test_origin(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The depths with the origin at zero [m]
  character(len=60) :: lines(4) ! The parameters of a routine
  character(len=12), parameter :: names(8) = [ character(len=12) :: "DOME2d", "dense water", "seamount", &
      "benchmark", "Neverworld", "Phillips", "shelfwave", "Kelvin" ] ! The names of the routines
  integer :: n

  do n=1,8
    lines(:) = '! No other parameters'
    select case (n)
      case (2) ; lines(1) = 'DENSE_WATER_DOMAIN_PARAMS = 0.1, 0.2, 0.3, 0.2, 0.2'
      case (3) ; lines(1) = 'SEAMOUNT_X_LENGTH_SCALE = 200.0' ; lines(2) = 'SEAMOUNT_Y_LENGTH_SCALE = 150.0'
      case (6) ; lines(1) = 'PHILLIPS_HTOP = 200.0'
      case (7) ; lines(1) = 'SHELFWAVE_Y_LENGTH_SCALE = 100.0' ; lines(2) = 'MINIMUM_DEPTH = 20.0'
      case (8) ; lines(1) = 'ROTATED_COAST_ANGLE = 35.0' ; lines(2) = 'ROTATED_COAST_OFFSET_1 = 20.0'
                 lines(3) = 'ROTATED_COAST_OFFSET_2 = 50.0' ; lines(4) = 'MINIMUM_DEPTH = 10.0'
    end select
    call begin_case(fx, "user_topo_origin0", lines, dG)
    allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
    call topography_by_number(n, D, dG, fx)
    want(:,:) = D(dG%isc:dG%iec,dG%jsc:dG%jec)*fx%US%Z_to_m
    call check(error, maxval(want) > minval(want) + 1.0, &
               more=trim(names(n))//": the depths vary across the domain, so that a shift would be seen")
    call end_case(fx, dG)

    call begin_case(fx, "user_topo_origin1", [character(len=60) :: lines, 'WESTLON = 130.0', 'SOUTHLAT = -70.0'], dG)
    D(:,:) = -1.0
    call topography_by_number(n, D, dG, fx)
    call check_real(error, dG%geoLonT(dG%isc,dG%jsc), 180.0, thr=1.0e-12*180.0, &
                    more=trim(names(n))//": the first cell is at x = 180 km with the origin moved")
    call check_depths(error, D*fx%US%Z_to_m, dG, want, 1.0e-12, trim(names(n))//" with the origin moved")
    deallocate(D)
    call end_case(fx, dG)
  enddo
end subroutine test_origin

!> Set up a basin builder case with one piece, whose parameters are given as the text after the "=" of its
!! BBUILDER_001_PARS parameter, and return the depths on the grid, with a maximum depth of 1000.  The basin builder
!! reads the shelf depths and ridge heights in m and takes them as being in the units of the maximum depth, so the
!! maximum depth is given in m here and the depths are in m whatever the rescaling of depths.  The model passes a
!! maximum depth in [Z ~> m] instead, which is wrong when depths are rescaled (#405); that is
!! tested through the model in test_bbuilder_model and test_bbuilder_model_depths.
subroutine one_piece(fx, name, func, pars, dG, D)
  type(test_fixture_type), intent(inout) :: fx      !< The model setup
  character(len=*),        intent(in)    :: name    !< The name of the test
  character(len=*),        intent(in)    :: func    !< The basin builder function
  character(len=*),        intent(in)    :: pars    !< The parameter list for the function
  type(dyn_horgrid_type),  pointer       :: dG      !< The horizontal grid that is built
  real, allocatable,       intent(out)   :: D(:,:)  !< The depth [m]

  call begin_case(fx, name, ([character(len=100) :: 'BBUILDER_N = 1', 'BBUILDER_001_FUNC = "'//func//'"', &
                  'BBUILDER_001_PARS = '//pars]), dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call basin_builder_topography(D, dG, fx%PF, 1000.0)
end subroutine one_piece

!> The coastal profile is zero on the coast, rises over a beach of 0.125 of the footprint radius to the shelf depth,
!! stays at the shelf depth over the shelf, rises over the continental slope in the outer half of the footprint
!! and reaches the full depth at the footprint radius.  So for a footprint of 100 km, the depth is the shelf depth
!! at a distance of 50 km from a coast, the full depth beyond 100 km, and half of the shelf depth at
!! 18.75 km, in the middle of the beach.
subroutine test_bbuilder_coasts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [m]
  real :: want(4,3) ! The expected depths [m]
  real :: s, sc ! A position across the coast profile and the slope contribution to the depth [nondim]

  ! A north-south coast at x = 50 km that spans y = 100 to 200 km, with a 100 km footprint and a 200 m shelf.
  call one_piece(fx, "user_topo_bb_ns", "NS_COAST", "50.0, 100.0, 200.0, 100.0, 200.0", dG, D)
  want(:,:) = 1000.0
  want(1,2) = 0.0              ! On the coast
  want(1,1) = 200.0 ; want(1,3) = 200.0 ! 50 km off the end of the coast, at half the footprint
  want(2,2) = 1000.0           ! 100 km from the coast, at the footprint radius
  call check_depths(error, D, dG, want, 1.0e-11, "basin builder NS_COAST")
  call end_case(fx, dG)

  ! A coast at x = 68.75 km puts the cell at x = 50 km at 18.75 km, in the middle of the beach, where the profile is
  ! half of the shelf depth.
  call one_piece(fx, "user_topo_bb_ns2", "NS_COAST", "68.75, 0.0, 300.0, 100.0, 200.0", dG, D)
  call check_real(error, D(dG%isc,dG%jsc+1), 100.0, thr=1.0e-9, more="basin builder NS_COAST: halfway up the beach [m]")
  call end_case(fx, dG)

  ! An east-west coast at y = 150 km that spans x = 100 to 300 km: the cell at x = 50 km is 50 km off its end.
  call one_piece(fx, "user_topo_bb_ew", "EW_COAST", "150.0, 100.0, 300.0, 100.0, 200.0", dG, D)
  want(:,:) = 1000.0
  want(2:3,2) = 0.0  ! The cells at x = 150 and 250 km are on the coast
  want(1,2) = 200.0 ; want(4,2) = 200.0 ! 50 km off either end
  call check_depths(error, D, dG, want, 1.0e-11, "basin builder EW_COAST")
  call end_case(fx, dG)

  ! An angled coast on the line x + y = 300 km (crossing the axes at 300 km) is land on the line, where the cell
  ! (150,150) is.  The distance of the cell from it is (x + y - 300) / sqrt(2) and it is land on its far side.
  call one_piece(fx, "user_topo_bb_angled", "ANGLED_COAST", "300.0, 300.0, 100.0, 200.0", dG, D)
  s = 100.0/sqrt(2.0)/100.0
  sc = (3.0 - 2.0*((s - 0.5)/0.5))*((s - 0.5)/0.5)**2
  call check_real(error, D(dG%isc+1,dG%jsc+1), 0.0, thr=1.0e-9, more="basin builder ANGLED_COAST: on the coast [m]")
  call check_real(error, D(dG%isc+2,dG%jsc+1), 1000.0*(0.2 + 0.8*sc), thr=1.0e-9, &
                  more="basin builder ANGLED_COAST: on the slope, 70.7 km from the coast [m]")
  call check_real(error, D(dG%isc+2,dG%jsc+2), 1000.0, thr=1.0e-9, &
                  more="basin builder ANGLED_COAST: beyond the footprint [m]")
  call check_real(error, D(dG%isc,dG%jsc), 0.0, thr=1.0e-9, more="basin builder ANGLED_COAST: land side [m]")
  call end_case(fx, dG)
end subroutine test_bbuilder_coasts

!> Ridges have the full depth outside of their footprint and a height at their crest: a conic ridge is a cone,
!! half of the height at half the footprint, and the S-curve ridge is smooth with also half of the height at half
!! of the footprint.  A ring ridge is centered on a circle, with its crest on the circle.
subroutine test_bbuilder_ridges(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [m]
  real :: want(4,3) ! The expected depths [m]

  ! A north-south ridge at x = 150 km, 400 m high with a 200 km footprint, spanning the full width of the domain.
  call one_piece(fx, "user_topo_bb_nsc", "NS_CONIC_RIDGE", "150.0, 0.0, 300.0, 200.0, 400.0", dG, D)
  want(:,:) = 1000.0
  want(2,:) = 600.0           ! On the crest
  want(1,:) = 800.0 ; want(3,:) = 800.0 ! At 100 km from the crest, which is half of the footprint
  call check_depths(error, D, dG, want, 1.0e-11, "basin builder NS_CONIC_RIDGE")
  call end_case(fx, dG)

  call one_piece(fx, "user_topo_bb_nss", "NS_SCURVE_RIDGE", "150.0, 0.0, 300.0, 200.0, 400.0", dG, D)
  want(:,:) = 1000.0
  want(2,:) = 600.0
  want(1,:) = 800.0 ; want(3,:) = 800.0 ! scurve(0.5) = 0.5
  call check_depths(error, D, dG, want, 1.0e-11, "basin builder NS_SCURVE_RIDGE")
  call end_case(fx, dG)

  ! The ridge is moved to x = 100 km so that the cells at x = 50, 150, 250 and 350 km are 50, 50, 150 and 250 km
  ! from it, which are 25% and 75% of the footprint of 200 km and outside of it, where the S-curve 3 s**2 - 2 s**3
  ! is 5/32 and 27/32, so that the depths are 1000 * (1 - 0.4 * (1 - 5/32)) = 662.5 m and 1000 * (1 - 0.4 * 5/32)
  ! = 937.5 m.  The conic ridge would have depths of 700 m and 900 m at these cells.
  call one_piece(fx, "user_topo_bb_nss2", "NS_SCURVE_RIDGE", "100.0, 0.0, 300.0, 200.0, 400.0", dG, D)
  want(:,:) = 1000.0
  want(1:2,:) = 662.5 ; want(3,:) = 937.5
  call check_depths(error, D, dG, want, 1.0e-11, "basin builder NS_SCURVE_RIDGE at 25% and 75% of the footprint")
  call end_case(fx, dG)

  ! A ring of radius 50 km centered at (200,150) with a footprint of 50 km: the cells at (150,150) and (250,150)
  ! are on the ring.  The ridge is clipped to its height of 400 m, and a ring of radius 25 km puts those cells
  ! 25 km off the ring.
  call one_piece(fx, "user_topo_bb_cc", "CIRC_CONIC_RIDGE", "200.0, 150.0, 50.0, 50.0, 400.0", dG, D)
  want(:,:) = 1000.0
  want(2:3,2) = 600.0
  call check_depths(error, D, dG, want, 1.0e-11, "basin builder CIRC_CONIC_RIDGE")
  call end_case(fx, dG)

  ! 25 km off the circle the cone is at 0.5, which is above the clip of 0.4, and so still 600 m.  At 40 km off it is
  ! 0.2, below the clip: 800 m.
  call one_piece(fx, "user_topo_bb_cc2", "CIRC_CONIC_RIDGE", "200.0, 150.0, 25.0, 50.0, 400.0", dG, D)
  call check_real(error, D(dG%isc+1,dG%jsc+1), 600.0, thr=1.0e-9, &
    more="basin builder CIRC_CONIC_RIDGE: clipped at the crest [m]")
  call end_case(fx, dG)
  call one_piece(fx, "user_topo_bb_cc3", "CIRC_CONIC_RIDGE", "200.0, 150.0, 10.0, 50.0, 400.0", dG, D)
  call check_real(error, D(dG%isc+1,dG%jsc+1), 800.0, thr=1.0e-9, &
    more="basin builder CIRC_CONIC_RIDGE: on the flank [m]")
  call end_case(fx, dG)

  call one_piece(fx, "user_topo_bb_cs", "CIRC_SCURVE_RIDGE", "200.0, 150.0, 50.0, 50.0, 400.0", dG, D)
  want(:,:) = 1000.0
  want(2:3,2) = 600.0
  call check_depths(error, D, dG, want, 1.0e-11, "basin builder CIRC_SCURVE_RIDGE")
  call end_case(fx, dG)
  call one_piece(fx, "user_topo_bb_cs2", "CIRC_SCURVE_RIDGE", "200.0, 150.0, 25.0, 50.0, 400.0", dG, D)
  call check_real(error, D(dG%isc+1,dG%jsc+1), 800.0, thr=1.0e-9, &
    more="basin builder CIRC_SCURVE_RIDGE: halfway up [m]")
  call end_case(fx, dG)
  ! The cell at (150,150) is 12.5 km and 37.5 km off rings of radius 37.5 km and 12.5 km, which is 25% and 75% of the
  ! footprint of 50 km, with depths of 662.5 m and 937.5 m (see above).
  call one_piece(fx, "user_topo_bb_cs3", "CIRC_SCURVE_RIDGE", "200.0, 150.0, 37.5, 50.0, 400.0", dG, D)
  call check_real(error, D(dG%isc+1,dG%jsc+1), 662.5, thr=1.0e-9, &
    more="basin builder CIRC_SCURVE_RIDGE: a quarter of the footprint off the ring [m]")
  call end_case(fx, dG)
  call one_piece(fx, "user_topo_bb_cs4", "CIRC_SCURVE_RIDGE", "200.0, 150.0, 12.5, 50.0, 400.0", dG, D)
  call check_real(error, D(dG%isc+1,dG%jsc+1), 937.5, thr=1.0e-9, &
    more="basin builder CIRC_SCURVE_RIDGE: three quarters of the footprint off the ring [m]")
  call end_case(fx, dG)
end subroutine test_bbuilder_ridges

!> Set up a basin builder case with one piece, as in one_piece, move the first cells to the given points and return the
!! depths in m, with a maximum depth of 1000.
subroutine one_piece_at(fx, name, func, pars, x, y, dG, D)
  type(test_fixture_type), intent(inout) :: fx      !< The model setup
  character(len=*),        intent(in)    :: name    !< The name of the test
  character(len=*),        intent(in)    :: func    !< The basin builder function
  character(len=*),        intent(in)    :: pars    !< The parameter list for the function
  real,                    intent(in)    :: x(:)    !< The x positions of the points [km]
  real,                    intent(in)    :: y(:)    !< The y positions of the points [km]
  type(dyn_horgrid_type),  pointer       :: dG      !< The horizontal grid that is built
  real, allocatable,       intent(out)   :: D(:,:)  !< The depth [m]

  call begin_case(fx, name, ([character(len=100) :: 'BBUILDER_N = 1', 'BBUILDER_001_FUNC = "'//func//'"', &
                  'BBUILDER_001_PARS = '//pars]), dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call place_points(dG, x, y)
  call basin_builder_topography(D, dG, fx%PF, 1000.0)
end subroutine one_piece_at

!> The basin builder at points that are off the axes of its lines and circles, beyond the ends of its lines, inside
!! its rings, and in the land part of its coasts, so that the distances are Euclidean distances and the ends of the
!! lines, the side of a ring and the land fraction of the coastal profile all matter.  The coastal profile with a
!! footprint of 100 km and a 200 m shelf is 0 up to 12.5 km from the coast, 100 m at 18.75 km, 200 m at 50 km, 600 m
!! at 75 km on the slope, where the S-curve is 1/2, and 1000 m beyond 100 km.
subroutine test_bbuilder_general(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [m]
  real :: ax, ay ! The components of the unit normal to the angled coast [nondim]
  real :: dist(7) ! Distances from the angled coast [km]

  ! A conic N-S ridge from y = 100 to 200 km at x = 150 km, with a 200 km footprint: (210,280) is 60 km east and 80 km
  ! north of the end, so 100 km from it, where the cone is 1/2 (with max(|dx|,|dy|) or |dx| + |dy| it would be 80 or
  ! 140 km); (150,250) and (150,50) are 50 km beyond the ends, where the cone is 3/4; and (250,150) is 100 km to the
  ! side.  The same ridge given from its northern end to its southern end gives the same depths.
  call one_piece_at(fx, "user_topo_bb_g_nsc", "NS_CONIC_RIDGE", "150.0, 100.0, 200.0, 200.0, 400.0", &
                    [210.0, 150.0, 150.0, 250.0], [280.0, 250.0, 50.0, 150.0], dG, D)
  call check_points(error, D, dG, [800.0, 700.0, 700.0, 800.0], 1.0e-12, "basin builder NS_CONIC_RIDGE ends")
  call end_case(fx, dG)
  call one_piece_at(fx, "user_topo_bb_g_nsc_r", "NS_CONIC_RIDGE", "150.0, 200.0, 100.0, 200.0, 400.0", &
                    [210.0, 150.0, 150.0, 250.0], [280.0, 250.0, 50.0, 150.0], dG, D)
  call check_points(error, D, dG, [800.0, 700.0, 700.0, 800.0], 1.0e-12, "basin builder NS_CONIC_RIDGE reversed")
  call end_case(fx, dG)

  ! The S-curve ridge is 1 - 0.4 (1 - 5/32) at 50 km beyond its end (a quarter of the footprint) and 1 - 0.4 / 2 at
  ! 100 km from its end.
  call one_piece_at(fx, "user_topo_bb_g_nss", "NS_SCURVE_RIDGE", "150.0, 100.0, 200.0, 200.0, 400.0", &
                    [150.0, 210.0, 90.0], [250.0, 280.0, 20.0], dG, D)
  call check_points(error, D, dG, [662.5, 800.0, 800.0], 1.0e-12, "basin builder NS_SCURVE_RIDGE ends")
  call end_case(fx, dG)

  ! A N-S coast at x = 50 km from y = 100 to 200 km: (95,260) and (95,40) are 45 km east and 60 km beyond the ends,
  ! 75 km from them; (60,150) and (68.75,150) are 10 km and 18.75 km from the coast, in the land part and halfway up
  ! the beach.
  call one_piece_at(fx, "user_topo_bb_g_ns", "NS_COAST", "50.0, 100.0, 200.0, 100.0, 200.0", &
                    [95.0, 95.0, 60.0, 68.75], [260.0, 40.0, 150.0, 150.0], dG, D)
  call check_points(error, D, dG, [600.0, 600.0, 0.0, 100.0], 1.0e-12, "basin builder NS_COAST off the axes")
  call end_case(fx, dG)

  ! An E-W coast at y = 150 km from x = 100 to 300 km, with the same distances as above.
  call one_piece_at(fx, "user_topo_bb_g_ew", "EW_COAST", "150.0, 100.0, 300.0, 100.0, 200.0", &
                    [345.0, 55.0, 200.0, 200.0], [210.0, 90.0, 160.0, 131.25], dG, D)
  call check_points(error, D, dG, [600.0, 600.0, 0.0, 100.0], 1.0e-12, "basin builder EW_COAST off the axes")
  call end_case(fx, dG)

  ! An angled coast that crosses the x axis at 400 km and the y axis at 200 km, on the line x / 400 + y / 200 = 1,
  ! whose unit normal toward the ocean is (1, 2) / sqrt(5).  The points are on the normal through (200,100) at
  ! distances of 0, 10, 18.75, 50, 75, -30 and 120 km, and on the normal through (360,20) at 75 km.  With the two
  ! intersections exchanged, (200,100) would be 44.7 km from the coast.
  ax = 1.0/sqrt(5.0) ; ay = 2.0/sqrt(5.0)
  dist = [0.0, 10.0, 18.75, 50.0, 75.0, -30.0, 120.0]
  call one_piece_at(fx, "user_topo_bb_g_ac", "ANGLED_COAST", "400.0, 200.0, 100.0, 200.0", &
                    [200.0 + ax*dist, 360.0 + ax*75.0], [100.0 + ay*dist, 20.0 + ay*75.0], dG, D)
  call check_points(error, D, dG, [0.0, 0.0, 100.0, 200.0, 600.0, 0.0, 1000.0, 600.0], 1.0e-11, &
                    "basin builder ANGLED_COAST with unequal intersections")
  call end_case(fx, dG)

  ! A conic ring of radius 50 km around (200,150) with a 50 km footprint, clipped at 0.4: (254,222) is 90 km from the
  ! center and (206,158) is 10 km from it, both 40 km off the ring, where the cone is 0.2; (230,190) is on the ring
  ! off the axes, and the center is 50 km off the ring.  With max(|dx|,|dy|) for the distance, these would be 22 km
  ! and 42 km off the ring.
  call one_piece_at(fx, "user_topo_bb_g_cc", "CIRC_CONIC_RIDGE", "200.0, 150.0, 50.0, 50.0, 400.0", &
                    [254.0, 206.0, 230.0, 200.0], [222.0, 158.0, 190.0, 150.0], dG, D)
  call check_points(error, D, dG, [800.0, 800.0, 600.0, 1000.0], 1.0e-12, "basin builder CIRC_CONIC_RIDGE off the axes")
  call end_case(fx, dG)

  ! The same ring with an S-curve profile: 40 km off the ring, inside or outside it, the height is 1 - scurve(0.8) =
  ! 1 - 0.896 = 0.104 of 400 m, and at (218,174), 30 km from the center and 20 km off the ring, it is
  ! 1 - scurve(0.4) = 1 - 0.352 = 0.648 of 400 m.
  call one_piece_at(fx, "user_topo_bb_g_cs", "CIRC_SCURVE_RIDGE", "200.0, 150.0, 50.0, 50.0, 400.0", &
                    [254.0, 206.0, 218.0, 230.0], [222.0, 158.0, 174.0, 190.0], dG, D)
  call check_points(error, D, dG, [958.4, 958.4, 740.8, 600.0], 1.0e-12, "basin builder CIRC_SCURVE_RIDGE off the axes")
  call end_case(fx, dG)
end subroutine test_bbuilder_general

!> When there is more than one piece, each cell takes the shallowest of the pieces.  Here an N-S ridge and an E-W coast
!! are combined, and an unknown function name is a fatal error that is not exercised here.
subroutine test_bbuilder_combine(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]

  call begin_case(fx, "user_topo_bb_two", [character(len=100) :: 'BBUILDER_N = 2', &
                  'BBUILDER_001_FUNC = "ns_conic_ridge"', 'BBUILDER_001_PARS = 150.0, 0.0, 300.0, 200.0, 400.0', &
                  'BBUILDER_002_FUNC = "EW_COAST"', 'BBUILDER_002_PARS = 150.0, 100.0, 300.0, 100.0, 200.0'], dG)
  allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
  call basin_builder_topography(D, dG, fx%PF, 1000.0) ! The maximum depth is in m, as in one_piece.
  want(:,:) = 1000.0
  want(1,:) = 800.0 ; want(3,:) = 800.0 ; want(2,:) = 600.0 ! The ridge, from piece 1
  want(2:3,2) = 0.0 ! The coast of piece 2 is on y = 150 km between x = 100 and 300 km, so the cells at x = 150, 250 km
  want(1,2) = 200.0 ! 50 km west of the coast, so the shelf depth, which is below the ridge flank (800 m)
  want(4,2) = 200.0 ! 50 km east of the end of the coast
  call check_depths(error, D, dG, want, 1.0e-11, "basin builder two pieces")
  call end_case(fx, dG)
end subroutine test_bbuilder_combine

!> Each function as the second of two pieces, with a conic N-S ridge at x = 350 km as the first piece, so that the
!! depths of the ridge (1000, 1000, 800 and 600 m at x = 50, 150, 250 and 350 km) are kept where the second piece is
!! deeper.  The second pieces are on the western side of the domain:
!!  - a N-S coast at x = 50 km with a 100 km footprint: land at x = 50 km and the full depth from x = 150 km;
!!  - an angled coast on x / 200 + y / 100 = 1 with a 10 km footprint: land at (50,50), which is behind it, and the
!!    full depth at the other cells, which are more than 10 km in front of it;
!!  - an S-curve N-S ridge at x = 50 km, with depths 600, 800 and 1000 m at 0, 100 and 200 km from it;
!!  - conic and S-curve rings of radius 100 km around (50,150) with a 40 km footprint: 600 m at (150,150), (50,50) and
!!    (50,250), which are on the ring, and the full depth at the other cells, which are at least 41 km off it.
subroutine test_bbuilder_second_piece(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real, allocatable :: D(:,:) ! The depth [Z ~> m]
  real :: want(4,3) ! The expected depths [m]
  character(len=40), parameter :: funcs(5) = [character(len=40) :: 'NS_COAST', 'ANGLED_COAST', 'NS_SCURVE_RIDGE', &
                                   'CIRC_CONIC_RIDGE', 'CIRC_SCURVE_RIDGE'] ! The second pieces
  character(len=60), parameter :: pars(5) = [character(len=60) :: '50.0, 0.0, 300.0, 100.0, 200.0', &
      '200.0, 100.0, 10.0, 200.0', '50.0, 0.0, 300.0, 200.0, 400.0', '50.0, 150.0, 100.0, 40.0, 400.0', &
      '50.0, 150.0, 100.0, 40.0, 400.0'] ! The parameters of the second pieces
  integer :: n, j

  do n=1,5
    call begin_case(fx, "user_topo_bb_second", [character(len=100) :: 'BBUILDER_N = 2', &
                    'BBUILDER_001_FUNC = "NS_CONIC_RIDGE"', 'BBUILDER_001_PARS = 350.0, 0.0, 300.0, 200.0, 400.0', &
                    'BBUILDER_002_FUNC = "'//trim(funcs(n))//'"', 'BBUILDER_002_PARS = '//trim(pars(n))], dG)
    allocate(D(dG%isd:dG%ied, dG%jsd:dG%jed), source=-1.0)
    call basin_builder_topography(D, dG, fx%PF, 1000.0)
    do j=1,3 ; want(:,j) = [1000.0, 1000.0, 800.0, 600.0] ; enddo
    select case (n)
      case (1) ; want(1,:) = 0.0
      case (2) ; want(1,1) = 0.0
      case (3) ; want(1,:) = 600.0 ; want(2,:) = 800.0
      case (4:5) ; want(2,2) = 600.0 ; want(1,1) = 600.0 ; want(1,3) = 600.0
    end select
    call check_depths(error, D, dG, want, 1.0e-12, "basin builder with "//trim(funcs(n))//" second")
    deallocate(D)
    call end_case(fx, dG)
  enddo
end subroutine test_bbuilder_second_piece

!> The basin builder as the model calls it, with TOPO_CONFIG = "bbuilder" and the maximum depth in [Z ~> m], for a N-S
!! coast at x = 350 km with a 100 km footprint.  The cell on the coast is land and the cells 100 km or more from it are
!! at the maximum depth whatever the shelf depth, so this does not depend on #405, while the
!! depths on the shelf and on a ridge are checked by test_bbuilder_model_depths.
subroutine test_bbuilder_model(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real :: want(4,3) ! The expected depths [m]

  call begin_case(fx, "user_topo_bb_model", [character(len=100) :: 'TOPO_CONFIG = "bbuilder"', 'BBUILDER_N = 1', &
                  'BBUILDER_001_FUNC = "NS_COAST"', 'BBUILDER_001_PARS = 350.0, 0.0, 300.0, 100.0, 200.0'], dG)
  want(:,:) = 1000.0
  want(4,:) = 0.0
  call check_depths(error, dG%bathyT*fx%US%Z_to_m, dG, want, 1.0e-11, "basin builder through TOPO_CONFIG")
  call check_real(error, dG%max_depth*fx%US%Z_to_m, 1000.0, thr=1.0e-9, &
                  more="basin builder through TOPO_CONFIG: the maximum depth [m]")
  call end_case(fx, dG)
end subroutine test_bbuilder_model

!> The basin builder as the model calls it, with TOPO_CONFIG = "bbuilder", a conic N-S ridge 400 m high at
!! x = 150 km with a 200 km footprint, and a N-S coast at x = 400 km with a 100 km footprint and a 200 m shelf.  The
!! depths are 800, 600 and 800 m on the ridge and 200 m on the shelf, 50 km from the coast.  This fails when depths
!! are rescaled, as the shelf depth and ridge height are read in m and divided by the maximum depth in
!! [Z ~> m] (#405): with Z_RESCALE_POWER = 11 the ridge becomes land and the shelf is at the
!! maximum depth.
subroutine test_bbuilder_model_depths(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dyn_horgrid_type), pointer :: dG ! The horizontal grid
  real :: want(4,3) ! The expected depths [m]
  integer :: j

  call begin_case(fx, "user_topo_bb_model2", [character(len=100) :: 'TOPO_CONFIG = "bbuilder"', 'BBUILDER_N = 2', &
                  'BBUILDER_001_FUNC = "NS_CONIC_RIDGE"', 'BBUILDER_001_PARS = 150.0, 0.0, 300.0, 200.0, 400.0', &
                  'BBUILDER_002_FUNC = "NS_COAST"', 'BBUILDER_002_PARS = 400.0, 0.0, 300.0, 100.0, 200.0'], dG)
  do j=1,3 ; want(:,j) = [800.0, 600.0, 800.0, 200.0] ; enddo
  call check_depths(error, dG%bathyT*fx%US%Z_to_m, dG, want, 1.0e-11, &
                    "basin builder through TOPO_CONFIG (#405)")
  call end_case(fx, dG)
end subroutine test_bbuilder_model_depths

end module MOM_user_topography_tests
