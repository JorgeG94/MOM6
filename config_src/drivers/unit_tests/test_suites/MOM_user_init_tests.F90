! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the layer thickness and temperature and salinity initialization of the DOME, DOME2d, dumbbell,
!! seamount, sloshing and dense water configurations in src/user.
!!
!! The grid of these tests is 400 x 300 km, with cell centers at x = -150, -50, 50 and 150 km and y = -100, 0 and
!! 100 km (set by the drivers), 5 layers and a maximum depth of 1000 m.  The bottom depth is different in every
!! column (set_depth), and the thicknesses given to the temperature and salinity routines are different in every
!! layer and column (set_uneven_h), so that a routine that uses the depth or thickness of another column or layer,
!! or the maximum depth in place of the local one, is noticed.  The parameters are set to values other than their
!! defaults, so that a parameter that is ignored is noticed.  Expected values are in MKS units, so that when the
!! tests are run with dimensional rescaling they check the unit conversions.
!!
!! Known problems that the tests leave out, so that they do not pin them:
!!  - In density coordinates the dumbbell and seamount columns are shorter than the depth if TS_RANGE_S_LIGHT is
!!    more than half a salinity step above INITIAL_SSS (#397); the tests here keep it below, and
!!    collect_known_bug_tests checks the case above.
!!  - Question: whether the seamount parabolic and exponential profiles are meant to span INITIAL_S_RANGE
!!    (#398); the tests check only the shapes of these profiles.
!!  - The seamount parabolic and exponential profiles are NaN in vanished layers (#399), checked
!!    by collect_known_bug_tests.
!!  - The seamount and dumbbell routines leave their output unset for coordinates that they do not know, and the
!!    seamount layer mode leaves the layers above GV%nk_rho_varies unset (#400); these are not checked.
!!  - The sloshing displacement is placed relative to axes that start at zero (#401, similar to
!!    #392); the tests here only check its vertical structure, and collect_known_bug_tests checks its shape.
!!  - The sloshing temperature with 2 or 3 layers is written out of bounds (#402); not tested.
!!  - The DOME2d T_REF and T_RANGE, the sloshing S_REF and the dumbbell INITIAL_DENSITY_PROFILE are read but not
!!    used (#403); the tests do not check the temperatures that T_REF and T_RANGE would set.
!!  - Dumbbell: #52 and #53 (sponges and just_read in layer mode), and the seamount and dumbbell topography use
!!    G%max_depth (#242); these routines are not tested here.
module MOM_user_init_tests

use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
use MOM_grid, only : ocean_grid_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_verticalGrid, only : verticalGrid_type
use testdrive, only : error_type, new_unittest, unittest_type

use dense_water_initialization, only : dense_water_initialize_TS
use DOME_initialization, only : DOME_initialize_thickness
use DOME2d_initialization, only : DOME2d_initialize_thickness, DOME2d_initialize_temperature_salinity
use dumbbell_initialization, only : dumbbell_initialize_thickness, dumbbell_initialize_temperature_salinity
use seamount_initialization, only : seamount_initialize_thickness, seamount_initialize_temperature_salinity
use sloshing_initialization, only : sloshing_initialize_thickness, sloshing_initialize_temperature_salinity

implicit none ; private

public :: collect_tests, collect_known_bug_tests

real, parameter :: pi = 4.0*atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: unset = -7.0e20 !< A value that the routines should overwrite in every compute-domain point [A]
real, parameter :: h_tol = 1.0e-11 !< The tolerance for thicknesses [m], a tenth of an Angstrom, so that a layer that
                                   !! is missing the Angstroms that the production code reserves for thin layers is
                                   !! detected.  This is 1e-14 of the 1000 m depth that the interface heights are
                                   !! computed from, about 90 times the spacing of floating point numbers there.

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("DOME thicknesses over an uneven bottom", test_dome_thickness), &
    new_unittest("DOME2d thicknesses in each vertical coordinate", test_dome2d_thickness), &
    new_unittest("DOME2d temperature and salinity in each vertical coordinate", test_dome2d_ts), &
    new_unittest("dumbbell thicknesses in layer mode, with and without rotation", test_dumbbell_layer), &
    new_unittest("dumbbell thicknesses in ALE modes", test_dumbbell_ale), &
    new_unittest("dumbbell temperature and salinity", test_dumbbell_ts), &
    new_unittest("seamount thicknesses in each vertical coordinate", test_seamount_thickness), &
    new_unittest("seamount salinity profiles in each vertical coordinate", test_seamount_ts), &
    new_unittest("seamount layer-mode temperature and salinity", test_seamount_ts_layer), &
    new_unittest("sloshing thicknesses and temperature and salinity", test_sloshing), &
    new_unittest("dense water salinity profile", test_dense_water_ts) ]
end subroutine collect_tests

!> Collect the tests that check the intended behavior where the code has known bugs.  These tests fail on purpose
!! until the bugs are fixed.
subroutine collect_known_bug_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("dumbbell and seamount columns fill the depth in density coordinates (known bug)", &
                 test_short_column), &
    new_unittest("seamount profiles are finite in vanished layers (known bug)", test_vanished_layers), &
    new_unittest("sloshing displacement is a half cosine across the domain (known bug)", test_sloshing_origin) ]
end subroutine collect_known_bug_tests

!> Allocate a 3-d array on the data domain of the grid and fill it with a value
subroutine alloc3(G, GV, a, val)
  type(ocean_grid_type),    intent(in)  :: G  !< The grid
  type(verticalGrid_type),  intent(in)  :: GV !< The vertical grid
  real, allocatable,        intent(out) :: a(:,:,:) !< The array [A]
  real,                     intent(in)  :: val !< The value [A]

  allocate(a(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=val)
end subroutine alloc3

!> Allocate thicknesses with a uniform value, and unset temperatures and salinities
subroutine alloc_hts(G, GV, h, T, S, hval)
  type(ocean_grid_type),    intent(in)  :: G  !< The grid
  type(verticalGrid_type),  intent(in)  :: GV !< The vertical grid
  real, allocatable,        intent(out) :: h(:,:,:) !< The layer thicknesses [Z ~> m]
  real, allocatable,        intent(out) :: T(:,:,:) !< The temperatures [C ~> degC]
  real, allocatable,        intent(out) :: S(:,:,:) !< The salinities [S ~> ppt]
  real,                     intent(in)  :: hval !< The layer thickness [Z ~> m]

  call alloc3(G, GV, h, hval) ; call alloc3(G, GV, T, unset) ; call alloc3(G, GV, S, unset)
end subroutine alloc_hts

!> The bottom depth of a column of the compute domain, which is different in every column: 1000 m less 75 m for
!! each column to the east and 230 m for each row to the north, from 1000 m in the southwest corner to 540 m in the
!! northwest corner and 315 m in the northeast corner.  None of these depths is at a resting interface height.
real function depth_m(G, i, j)
  type(ocean_grid_type), intent(in) :: G !< The grid
  integer,               intent(in) :: i !< The i-index of the column
  integer,               intent(in) :: j !< The j-index of the column

  depth_m = 1000.0 - (75.0*real(i-G%isc) + 230.0*real(j-G%jsc))
end function depth_m

!> Allocate the bottom depth on the data domain and set it to depth_m in the compute domain and 1000 m elsewhere
subroutine set_depth(fx, depth)
  type(test_fixture_type), intent(in)  :: fx !< The model setup
  real, allocatable,       intent(out) :: depth(:,:) !< The bottom depth [Z ~> m]
  integer :: i, j

  allocate(depth(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1000.0*fx%US%m_to_Z)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    depth(i,j) = depth_m(fx%G, i, j)*fx%US%m_to_Z
  enddo ; enddo
end subroutine set_depth

!> The thickness of layer k of a column of the compute domain in set_uneven_h, which is different in every layer and
!! column: k (30 + 5 i' + 6 j') m, with i' and j' the column and row counted from 0 in the southwest corner, so that
!! the columns are between 450 and 855 m thick.
real function hk_m(G, i, j, k)
  type(ocean_grid_type), intent(in) :: G !< The grid
  integer,               intent(in) :: i !< The i-index of the column
  integer,               intent(in) :: j !< The j-index of the column
  integer,               intent(in) :: k !< The layer index

  hk_m = real(k) * (30.0 + (5.0*real(i-G%isc) + 6.0*real(j-G%jsc)))
end function hk_m

!> Allocate layer thicknesses and set them to hk_m in the compute domain, and allocate unset temperatures and
!! salinities
subroutine set_uneven_h(fx, h, T, S)
  type(test_fixture_type), intent(in)  :: fx !< The model setup
  real, allocatable,       intent(out) :: h(:,:,:) !< The layer thicknesses [Z ~> m]
  real, allocatable,       intent(out) :: T(:,:,:) !< The temperatures [C ~> degC]
  real, allocatable,       intent(out) :: S(:,:,:) !< The salinities [S ~> ppt]
  integer :: i, j, k

  call alloc_hts(fx%G, fx%GV, h, T, S, 100.0*fx%US%m_to_Z)
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    h(i,j,k) = hk_m(fx%G, i, j, k)*fx%US%m_to_Z
  enddo ; enddo ; enddo
end subroutine set_uneven_h

!> The layer means of a profile that is linear in depth, from v0 at the surface to v0 + dv at 1000 m, over the
!! layers of set_uneven_h in a column
function linear_means(G, i, j, nz, v0, dv) result(want)
  type(ocean_grid_type), intent(in) :: G  !< The grid
  integer,               intent(in) :: i  !< The i-index of the column
  integer,               intent(in) :: j  !< The j-index of the column
  integer,               intent(in) :: nz !< The number of layers
  real,                  intent(in) :: v0 !< The value at the surface [a]
  real,                  intent(in) :: dv !< The change from the surface to 1000 m [a]
  real :: want(nz) !< The layer means [a]
  real :: z_top, z_bot ! The depths of the top and bottom of a layer [m]
  integer :: k

  z_top = 0.0
  do k=1,nz
    z_bot = z_top + hk_m(G, i, j, k)
    want(k) = v0 + dv * (0.5*(z_top + z_bot) / 1000.0)
    z_top = z_bot
  enddo
end function linear_means

!> The layer means of x**2 (for the parabolic profile, shape = 2) or exp(x / 0.8) (for the exponential profile,
!! shape = 3), with x the depth as a fraction of 1000 m, over the layers of set_uneven_h in a column
function shape_means(G, i, j, nz, shape) result(F)
  type(ocean_grid_type), intent(in) :: G  !< The grid
  integer,               intent(in) :: i  !< The i-index of the column
  integer,               intent(in) :: j  !< The j-index of the column
  integer,               intent(in) :: nz !< The number of layers
  integer,               intent(in) :: shape !< 2 for x**2 or 3 for exp(x / 0.8)
  real :: F(nz) !< The layer means [nondim]
  real :: x0, x1 ! The fractional depths of the top and bottom of a layer [nondim]
  integer :: k

  x0 = 0.0
  do k=1,nz
    x1 = x0 + hk_m(G, i, j, k) / 1000.0
    if (shape == 2) then
      F(k) = (x1**3 - x0**3) / (3.0*(x1 - x0))
    else
      F(k) = 0.8*(exp(x1/0.8) - exp(x0/0.8)) / (x1 - x0)
    endif
    x0 = x1
  enddo
end function shape_means

!> The thicknesses of a column whose interfaces are at the larger of their resting heights and the height that leaves
!! the layers below them a minimum thickness above the bottom.  This is how the routines fill shallow columns from
!! the bottom, as long as the resting layers are at least the minimum thickness.
function col_h(e0, depth, min_h) result(h)
  real, intent(in) :: e0(:) !< The resting heights of the interfaces above the bottom, from the top down [m]
  real, intent(in) :: depth !< The bottom depth [m]
  real, intent(in) :: min_h !< The minimum thickness [m]
  real :: h(size(e0)) !< The layer thicknesses [m]
  real :: eta(size(e0)+1) ! The interface heights [m]
  integer :: K, nz

  nz = size(e0)
  eta(nz+1) = -depth
  do K=1,nz
    eta(K) = max(e0(K), min_h*real(nz+1-K) - depth)
  enddo
  do K=1,nz ; h(K) = eta(K) - eta(K+1) ; enddo
end function col_h

!> A short label for a column of the compute domain, as "column i,j" counted from 1
function col_label(G, i, j) result(label)
  type(ocean_grid_type), intent(in) :: G !< The grid
  integer,               intent(in) :: i !< The i-index of the column
  integer,               intent(in) :: j !< The j-index of the column
  character(len=10) :: label !< The label

  label = "column "//char(48+i-G%isc+1)//","//char(48+j-G%jsc+1)
end function col_label

!> Check that a column of a 3-d field matches expected values, to within a tolerance relative to the larger of the
!! expected value and 1
subroutine check_col(error, a, G, i, j, want, scale, tol, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(ocean_grid_type),    intent(in) :: G      !< The grid
  real, dimension(G%isd:G%ied,G%jsd:G%jed,*), &
                            intent(in) :: a      !< The field [A]
  integer,                  intent(in) :: i      !< The i-index of the column
  integer,                  intent(in) :: j      !< The j-index of the column
  real,                     intent(in) :: want(:) !< The expected values in MKS units [a]
  real,                     intent(in) :: scale  !< The factor that converts the field to MKS units [a A-1]
  real,                     intent(in) :: tol    !< The tolerance, relative to the larger of the expected value and
                                                 !! 1 [nondim]
  character(len=*),         intent(in) :: label  !< The name of the test case, for failure messages
  integer :: k

  do k=1,size(want)
    call check_real(error, a(i,j,k)*scale, want(k), thr=tol*max(1.0, abs(want(k))), &
                    more=trim(label)//": layer "//char(48+k)//" in "//col_label(G, i, j))
  enddo
end subroutine check_col

!> Check that the thicknesses of a column match expected values to within h_tol, a tenth of an Angstrom
subroutine check_h(error, h, fx, i, j, want, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type),  intent(in) :: fx     !< The model setup
  real, dimension(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,*), &
                            intent(in) :: h      !< The thicknesses [Z ~> m]
  integer,                  intent(in) :: i      !< The i-index of the column
  integer,                  intent(in) :: j      !< The j-index of the column
  real,                     intent(in) :: want(:) !< The expected thicknesses [m]
  character(len=*),         intent(in) :: label  !< The name of the test case, for failure messages
  integer :: k

  do k=1,size(want)
    call check_real(error, h(i,j,k)*fx%US%Z_to_m, want(k), thr=h_tol, &
                    more=trim(label)//": thickness of layer "//char(48+k)//" in "//col_label(fx%G, i, j)//" [m]")
  enddo
end subroutine check_h

!> Check that the layers of every column of the compute domain add up to its depth
subroutine check_total(error, h, fx, depth, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type),  intent(in) :: fx     !< The model setup
  real, dimension(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), &
                            intent(in) :: h      !< The thicknesses [Z ~> m]
  real, dimension(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), &
                            intent(in) :: depth  !< The bottom depth [Z ~> m]
  character(len=*),         intent(in) :: label  !< The name of the test case, for failure messages
  real :: total ! The sum of the thicknesses [m]
  integer :: i, j, k

  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    total = 0.0
    do k=1,fx%GV%ke ; total = total + h(i,j,k)*fx%US%Z_to_m ; enddo
    call check_real(error, total, depth(i,j)*fx%US%Z_to_m, thr=h_tol, &
                    more=trim(label)//": the layers add up to the depth in "//col_label(fx%G, i, j)//" [m]")
  enddo ; enddo
end subroutine check_total

!> Check that the compute-domain values of a 3-d field are all unchanged from the unset value
logical function untouched(a, G, nz)
  type(ocean_grid_type), intent(in) :: G  !< The grid
  integer,               intent(in) :: nz !< The number of layers
  real, dimension(G%isd:G%ied,G%jsd:G%jed,nz), &
                         intent(in) :: a  !< The field [A]

  untouched = all(a(G%isc:G%iec,G%jsc:G%jec,:) == unset)
end function untouched

!> The DOME resting interface heights are at 0 and -H (K - 3/2) / (nz - 1) below, so with 5 layers and H = 1000 m
!! at 0, -125, -375, -625 and -875 m.  Shallower columns are filled from the bottom with layers of one Angstrom: in
!! the 315 m column the bottom three layers are an Angstrom thick, and the second layer is what remains of the 190 m
!! between 125 m and the bottom.  A column whose depth is at a resting interface keeps a bottom layer of one Angstrom.
subroutine test_dome_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: ang ! One Angstrom [m]
  integer :: i, j

  call test_fixture_init(fx, "user_init_dome")
  ang = fx%GV%Angstrom_Z * fx%US%Z_to_m
  call alloc3(fx%G, fx%GV, h, unset) ; call set_depth(fx, depth)

  call DOME_initialize_thickness(h, depth, fx%G, fx%GV, fx%PF, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="DOME: just_read leaves the thicknesses alone")
  call DOME_initialize_thickness(h, depth, fx%G, fx%GV, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_h(error, h, fx, i, j, col_h([0.0, -125.0, -375.0, -625.0, -875.0], depth_m(fx%G, i, j), ang), "DOME")
  enddo ; enddo
  call check_h(error, h, fx, fx%G%iec, fx%G%jec, [125.0, 190.0 - 3.0*ang, ang, ang, ang], "DOME 315 m by hand")
  call check_h(error, h, fx, fx%G%isc, fx%G%jsc, [125.0, 250.0, 250.0, 250.0, 125.0], "DOME 1000 m by hand")
  call check_total(error, h, fx, depth, "DOME")

  ! A column whose depth is at a resting interface, 875 m, keeps an Angstrom-thick bottom layer.
  depth(fx%G%isc,fx%G%jsc) = 875.0*fx%US%m_to_Z
  call DOME_initialize_thickness(h, depth, fx%G, fx%GV, fx%PF, .false.)
  call check_h(error, h, fx, fx%G%isc, fx%G%jsc, [125.0, 250.0, 250.0, 250.0 - ang, ang], &
               "DOME 875 m, at a resting interface")
  call test_fixture_end(fx)
end subroutine test_dome_thickness

!> The DOME2d thicknesses are in z*: 200 m each, with shallow columns that are filled from the bottom with layers of
!! MIN_THICKNESS; in sigma: a fifth of the depth each; and in layer or density coordinates the same as z* with
!! Angstrom thicknesses, except in the embayment (x <= DOME2D_SHELF_WIDTH of the domain, from its western edge),
!! where all but the bottom layer are one Angstrom thick and the bottom layer holds the shelf depth, which is
!! DOME2D_SHELF_DEPTH of the maximum depth.
subroutine test_dome2d_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: e0(5) ! The resting interface heights [m]
  real :: ang ! One Angstrom [m]
  real :: mt ! The minimum thickness [m]
  integer :: i, j

  e0 = [0.0, -200.0, -400.0, -600.0, -800.0]
  call test_fixture_init(fx, "user_init_dome2d_z", [character(len=60) :: 'REGRIDDING_COORDINATE_MODE = "ZSTAR"', &
                         'MIN_THICKNESS = 2.5'])
  ang = fx%GV%Angstrom_Z * fx%US%Z_to_m ; mt = 2.5
  call alloc3(fx%G, fx%GV, h, unset) ; call set_depth(fx, depth)
  call DOME2d_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="DOME2d: just_read leaves the thicknesses alone")
  call DOME2d_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_h(error, h, fx, i, j, col_h(e0, depth_m(fx%G, i, j), mt), "DOME2d z*")
  enddo ; enddo
  call check_h(error, h, fx, fx%G%iec, fx%G%jec, [200.0, 107.5, 2.5, 2.5, 2.5], "DOME2d z* 315 m by hand")
  call check_total(error, h, fx, depth, "DOME2d z*")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init_dome2d_s", [character(len=60) :: 'REGRIDDING_COORDINATE_MODE = "SIGMA"'])
  h(:,:,:) = unset
  call DOME2d_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_h(error, h, fx, i, j, spread(0.2*depth_m(fx%G, i, j), 1, 5), "DOME2d sigma")
  enddo ; enddo
  call test_fixture_end(fx)

  ! With an embayment that covers the first two columns (x = 1/8 and 3/8 of the domain, with a width of 0.4) and a
  ! shelf that is 0.3 of the maximum depth, layer and density coordinates are the same.
  call test_fixture_init(fx, "user_init_dome2d_r", [character(len=60) :: 'REGRIDDING_COORDINATE_MODE = "RHO"', &
                         'DOME2D_SHELF_WIDTH = 0.4', 'DOME2D_SHELF_DEPTH = 0.3'])
  h(:,:,:) = unset
  call DOME2d_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if (i <= fx%G%isc+1) then
      call check_h(error, h, fx, i, j, [ang, ang, ang, ang, 300.0 - 4.0*ang], "DOME2d RHO embayment")
    else
      call check_h(error, h, fx, i, j, col_h(e0, depth_m(fx%G, i, j), ang), "DOME2d RHO open")
    endif
  enddo ; enddo
  call check_h(error, h, fx, fx%G%iec, fx%G%jec, [200.0, 115.0 - 3.0*ang, ang, ang, ang], "DOME2d RHO 315 m by hand")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init_dome2d_l", [character(len=60) :: 'DOME2D_SHELF_WIDTH = 0.2'])
  h(:,:,:) = unset
  call DOME2d_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if (i == fx%G%isc) then
      call check_h(error, h, fx, i, j, [ang, ang, ang, ang, 200.0 - 4.0*ang], &
                   "DOME2d layer embayment, with the default shelf depth of 0.2")
    else
      call check_h(error, h, fx, i, j, col_h(e0, depth_m(fx%G, i, j), ang), "DOME2d layer open")
    endif
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_dome2d_thickness

!> In DOME2d, the salinity of a layer is the mean over it of S_surf + S_range z / H, with H = 1000 m the maximum
!! depth, here with S_surf = 33.5 and S_range = 3 and the uneven layers of set_uneven_h.  In the embayment (the first
!! two columns, with a width of 0.4) the top nint(DOME2D_SHELF_DEPTH * nz) layers are replaced by S_ref + S_range =
!! 39.5 and T_bay in z*, all layers in sigma, and the bottom layer by S_surf + S_range = 36.5 and T_bay in density
!! coordinates.  In layer mode the salinity increases from S_ref = 36.5 in even steps of S_range / (nz - 1).  The
!! temperature outside the embayment is only checked not to be T_bay: T_REF and T_RANGE are read but not used, and
!! it is 0 degC (#403).
subroutine test_dome2d_ts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real :: s_open(5) ! The salinity of the columns outside the embayment [ppt]
  character(len=60) :: base(6) ! Parameters that all of the cases share
  character(len=60) :: shelf(2) ! The shelf depths of the z* cases, 1.75 and 2.25 layers, which both round to 2
  logical :: bay ! True for a column in the embayment
  integer :: i, j, k, n

  base = [character(len=60) :: 'T_REF = 5.0', 'DOME2D_T_BAY = 1.5', 'DOME2D_SHELF_WIDTH = 0.4', &
          'S_REF = 36.5', 'S_RANGE = 3.0', 'INITIAL_SSS = 33.5']
  shelf = [character(len=60) :: 'DOME2D_SHELF_DEPTH = 0.35', 'DOME2D_SHELF_DEPTH = 0.45']

  do n=1,2
    call test_fixture_init(fx, "user_init_dome2d_ts_z", &
        ([character(len=60) :: base, 'REGRIDDING_COORDINATE_MODE = "ZSTAR"', shelf(n)]))
    call set_uneven_h(fx, h, T, S)
    call DOME2d_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .true.)
    call check(error, untouched(S, fx%G, fx%GV%ke) .and. untouched(T, fx%G, fx%GV%ke), &
               more="DOME2d: just_read leaves T and S alone")
    call DOME2d_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      s_open = linear_means(fx%G, i, j, 5, 33.5, 3.0)
      bay = (i <= fx%G%isc+1)
      if (bay) then
        call check_col(error, S, fx%G, i, j, [39.5, 39.5, s_open(3:5)], fx%US%S_to_ppt, 1.0e-12, &
                       "DOME2d z* embayment salinity, "//trim(shelf(n)))
        call check_col(error, T, fx%G, i, j, [1.5, 1.5], fx%US%C_to_degC, 1.0e-12, &
                       "DOME2d z* embayment temperature, "//trim(shelf(n)))
      else
        call check_col(error, S, fx%G, i, j, s_open, fx%US%S_to_ppt, 1.0e-12, "DOME2d z* salinity")
        call check(error, all(T(i,j,1:2) /= 1.5*fx%US%degC_to_C), &
                   more="DOME2d z*: the embayment temperature is not used in "//col_label(fx%G, i, j))
      endif
    enddo ; enddo
    call test_fixture_end(fx)
  enddo

  call test_fixture_init(fx, "user_init_dome2d_ts_s", &
      ([character(len=60) :: base, 'REGRIDDING_COORDINATE_MODE = "SIGMA"']))
  call set_uneven_h(fx, h, T, S)
  call DOME2d_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if (i <= fx%G%isc+1) then
      call check_col(error, S, fx%G, i, j, spread(39.5, 1, 5), fx%US%S_to_ppt, 1.0e-12, &
                     "DOME2d sigma embayment salinity")
      call check_col(error, T, fx%G, i, j, spread(1.5, 1, 5), fx%US%C_to_degC, 1.0e-12, &
                     "DOME2d sigma embayment temperature")
    else
      call check_col(error, S, fx%G, i, j, linear_means(fx%G, i, j, 5, 33.5, 3.0), fx%US%S_to_ppt, 1.0e-12, &
                     "DOME2d sigma salinity")
      call check(error, all(T(i,j,:) /= 1.5*fx%US%degC_to_C), &
                 more="DOME2d sigma: the embayment temperature is not used in "//col_label(fx%G, i, j))
    endif
  enddo ; enddo
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init_dome2d_ts_r", &
      ([character(len=60) :: base, 'REGRIDDING_COORDINATE_MODE = "RHO"']))
  call set_uneven_h(fx, h, T, S)
  call DOME2d_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    s_open = linear_means(fx%G, i, j, 5, 33.5, 3.0)
    if (i <= fx%G%isc+1) then
      call check_col(error, S, fx%G, i, j, [s_open(1:4), 36.5], fx%US%S_to_ppt, 1.0e-12, &
                     "DOME2d RHO embayment salinity, with the bottom layer at S_surf + S_range")
      call check_real(error, T(i,j,5)*fx%US%C_to_degC, 1.5, thr=1.0e-12, &
                      more="DOME2d RHO embayment bottom temperature in "//col_label(fx%G, i, j)//" [degC]")
    else
      call check_col(error, S, fx%G, i, j, s_open, fx%US%S_to_ppt, 1.0e-12, "DOME2d RHO salinity")
      call check(error, T(i,j,5) /= 1.5*fx%US%degC_to_C, &
                 more="DOME2d RHO: the embayment temperature is not used in "//col_label(fx%G, i, j))
    endif
  enddo ; enddo
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init_dome2d_ts_l", base)
  call set_uneven_h(fx, h, T, S)
  call DOME2d_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_col(error, S, fx%G, i, j, [(36.5 + 0.75*real(k-1), k=1,5)], fx%US%S_to_ppt, 1.0e-12, &
                   "DOME2d layer salinity")
    if (i <= fx%G%isc+1) then
      call check_real(error, T(i,j,5)*fx%US%C_to_degC, 1.5, thr=1.0e-12, &
                      more="DOME2d layer embayment bottom temperature in "//col_label(fx%G, i, j)//" [degC]")
    else
      call check(error, T(i,j,5) /= 1.5*fx%US%degC_to_C, &
                 more="DOME2d layer: the embayment temperature is not used in "//col_label(fx%G, i, j))
    endif
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_dome2d_ts

!> The dumbbell in layer mode has a single thick layer in the western reservoir (x < 0) at the top, with the other
!! layers MIN_THICKNESS thick, and in the eastern reservoir the opposite: thin layers at the top over a thick bottom
!! layer.  With DUMBBELL_ROTATION the north-south coordinate plays the role of x.
subroutine test_dumbbell_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: mt ! The minimum thickness [m]
  real :: D ! The depth of a column [m]
  integer :: i, j

  mt = 2.0
  call test_fixture_init(fx, "user_init_dumbbell_l", [character(len=60) :: 'MIN_THICKNESS = 2.0'])
  call alloc3(fx%G, fx%GV, h, unset) ; call set_depth(fx, depth)
  call dumbbell_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    D = depth_m(fx%G, i, j)
    if (i <= fx%G%isc+1) then ! x < 0
      call check_h(error, h, fx, i, j, [D - 4.0*mt, mt, mt, mt, mt], "dumbbell west reservoir")
    else
      call check_h(error, h, fx, i, j, [mt, mt, mt, mt, D - 4.0*mt], "dumbbell east reservoir")
    endif
  enddo ; enddo
  call test_fixture_end(fx)

  ! Rotated, with the south (y < 0) like the west.  The middle row is at y = 0, which is not tested.
  call test_fixture_init(fx, "user_init_dumbbell_lr", [character(len=60) :: 'DUMBBELL_ROTATION = True', &
                         'MIN_THICKNESS = 2.0'])
  h(:,:,:) = unset
  call dumbbell_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do i=fx%G%isc,fx%G%iec
    D = depth_m(fx%G, i, fx%G%jsc)
    call check_h(error, h, fx, i, fx%G%jsc, [D - 4.0*mt, mt, mt, mt, mt], "dumbbell rotated south reservoir")
    D = depth_m(fx%G, i, fx%G%jec)
    call check_h(error, h, fx, i, fx%G%jec, [mt, mt, mt, mt, D - 4.0*mt], "dumbbell rotated north reservoir")
  enddo
  call test_fixture_end(fx)
end subroutine test_dumbbell_layer

!> The resting interface heights of the dumbbell and seamount in density coordinates (and the seamount in layer
!! mode) are where the linear salinity profile S_surf + S_range z / H matches the salinity of the interface,
!! S_light + (K - 3/2) / (nz - 1) (S_dense - S_light), rounded to a multiple of 1 / INTERFACE_IC_QUANTA, and limited to
!! (1 - K) Angstrom at the surface.  With S_surf = 33.5, S_range = 3 and steps of 0.6 between layers, for two values
!! of S_light, with INTERFACE_IC_QUANTA = 0.1 (multiples of 10 m):
!!  - set 1, S_light = 33.7, 0.2 above S_surf (less than half a step): the interfaces are at 33.3, -166.7, -366.7,
!!    -566.7 and -766.7 m before rounding, so at 0, -170, -370, -570 and -770 m;
!!  - set 2, S_light = 32.2, 1.3 below S_surf: the interfaces are at 533.3, 333.3, 133.3, -66.7 and -266.7 m before
!!    rounding, so with two light layers that outcrop at the surface, at 0, -1, -2 Angstrom, -70 and -270 m.
subroutine ts_range_params(n, params, e0, ang)
  integer,           intent(in)  :: n         !< The parameter set, 1 or 2
  character(len=60), intent(out) :: params(5) !< The parameters
  real,              intent(out) :: e0(5)     !< The resting interface heights above the bottom one [m]
  real,              intent(in)  :: ang       !< One Angstrom [m]

  if (n == 1) then
    params = [character(len=60) :: 'INITIAL_SSS = 33.5', 'INITIAL_S_RANGE = 3.0', 'TS_RANGE_S_LIGHT = 33.7', &
              'TS_RANGE_S_DENSE = 36.1', 'INTERFACE_IC_QUANTA = 0.1']
    e0 = [0.0, -170.0, -370.0, -570.0, -770.0]
  else
    params = [character(len=60) :: 'INITIAL_SSS = 33.5', 'INITIAL_S_RANGE = 3.0', 'TS_RANGE_S_LIGHT = 32.2', &
              'TS_RANGE_S_DENSE = 34.6', 'INTERFACE_IC_QUANTA = 0.1']
    e0 = [0.0, -ang, -2.0*ang, -70.0, -270.0]
  endif
end subroutine ts_range_params

!> With regridding the dumbbell thicknesses are z* (200 m each, or MIN_THICKNESS near the bottom of shallow columns),
!! sigma (a fifth of the depth each) or, for RHO and HYCOM1, from the salinity settings as in ts_range_params.
subroutine test_dumbbell_ale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: ang, mt ! One Angstrom and the minimum thickness [m]
  real :: e0(5) ! The resting interface heights [m]
  character(len=60) :: params(5) ! The salinity settings that place the interfaces
  character(len=20) :: modes(2) ! The density coordinate modes
  integer :: i, j, m, n

  mt = 2.0
  call test_fixture_init(fx, "user_init_dumbbell_z", [character(len=60) :: 'USE_REGRIDDING = True', &
                         'REGRIDDING_COORDINATE_MODE = "ZSTAR"', 'MIN_THICKNESS = 2.0'])
  ang = fx%GV%Angstrom_Z * fx%US%Z_to_m
  call alloc3(fx%G, fx%GV, h, unset) ; call set_depth(fx, depth)
  call dumbbell_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_h(error, h, fx, i, j, col_h([0.0, -200.0, -400.0, -600.0, -800.0], depth_m(fx%G, i, j), mt), &
                 "dumbbell z*")
  enddo ; enddo
  call check_total(error, h, fx, depth, "dumbbell z*")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init_dumbbell_s", [character(len=60) :: 'USE_REGRIDDING = True', &
                         'REGRIDDING_COORDINATE_MODE = "SIGMA"'])
  h(:,:,:) = unset
  call dumbbell_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_h(error, h, fx, i, j, spread(0.2*depth_m(fx%G, i, j), 1, 5), "dumbbell sigma")
  enddo ; enddo
  call test_fixture_end(fx)

  ! The HYBGEN coordinate leaves the thicknesses unset (#400), so it is not tested.
  modes = [character(len=20) :: "RHO", "HYCOM1"]
  do m=1,2 ; do n=1,2
    call ts_range_params(n, params, e0, ang)
    call test_fixture_init(fx, "user_init_dumbbell_"//trim(modes(m)), ([character(len=60) :: &
                           'USE_REGRIDDING = True', 'REGRIDDING_COORDINATE_MODE = "'//trim(modes(m))//'"', params]))
    h(:,:,:) = unset
    call dumbbell_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .true.)
    call check(error, untouched(h, fx%G, fx%GV%ke), more="dumbbell "//trim(modes(m))// &
               ": just_read leaves the thicknesses alone")
    call dumbbell_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_h(error, h, fx, i, j, col_h(e0, depth_m(fx%G, i, j), ang), &
                   "dumbbell "//trim(modes(m))//", set "//char(48+n))
    enddo ; enddo
    call check_total(error, h, fx, depth, "dumbbell "//trim(modes(m)))
    if (n == 2) &
      call check_h(error, h, fx, fx%G%iec, fx%G%jec, [ang, ang, 70.0 - 2.0*ang, 200.0, 45.0], &
                   "dumbbell "//trim(modes(m))//" 315 m with outcropping light layers, by hand")
    call test_fixture_end(fx)
  enddo ; enddo
end subroutine test_dumbbell_ale

!> The dumbbell salinity is S_surf + S_range / 2 on the east (x >= 0) and S_surf - S_range / 2 on the west, and the
!! temperature is uniform, with north and south taking the roles of east and west if the domain is rotated.
subroutine test_dumbbell_ts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  integer :: i, j

  call test_fixture_init(fx, "user_init_dumbbell_ts", [character(len=60) :: 'USE_REGRIDDING = True', &
                         'DUMBBELL_SREF = 33.0', 'DUMBBELL_S_RANGE = 3.0', 'DUMBBELL_T_SURF = 12.0'])
  call set_uneven_h(fx, h, T, S)
  call dumbbell_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_col(error, T, fx%G, i, j, spread(12.0, 1, 5), fx%US%C_to_degC, 1.0e-12, "dumbbell temperature")
    if (i <= fx%G%isc+1) then
      call check_col(error, S, fx%G, i, j, spread(31.5, 1, 5), fx%US%S_to_ppt, 1.0e-12, "dumbbell west salinity")
    else
      call check_col(error, S, fx%G, i, j, spread(34.5, 1, 5), fx%US%S_to_ppt, 1.0e-12, "dumbbell east salinity")
    endif
  enddo ; enddo
  call test_fixture_end(fx)

  ! Rotated, with the default S_surf = 34 and S_range = 2.  The middle row is at y = 0, which is not tested.
  call test_fixture_init(fx, "user_init_dumbbell_ts_r", [character(len=60) :: 'USE_REGRIDDING = True', &
                         'DUMBBELL_ROTATION = True'])
  call dumbbell_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do i=fx%G%isc,fx%G%iec
    call check_col(error, S, fx%G, i, fx%G%jsc, spread(33.0, 1, 5), fx%US%S_to_ppt, 1.0e-12, &
                   "dumbbell rotated south salinity, 34 - 2/2")
    call check_col(error, S, fx%G, i, fx%G%jec, spread(35.0, 1, 5), fx%US%S_to_ppt, 1.0e-12, &
                   "dumbbell rotated north salinity, 34 + 2/2")
  enddo
  call test_fixture_end(fx)
end subroutine test_dumbbell_ts

!> The seamount thicknesses are, in density coordinates and layer mode, from the salinity settings as in
!! ts_range_params, in z* 200 m each with MIN_THICKNESS near the bottom of shallow columns and in sigma a fifth of the
!! depth.  The HYCOM1 coordinate leaves the thicknesses unset (#400), so it is not tested.
subroutine test_seamount_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: ang, mt ! One Angstrom and the minimum thickness [m]
  real :: e0(5) ! The resting interface heights [m]
  character(len=60) :: params(5) ! The salinity settings that place the interfaces
  character(len=20) :: modes(2) ! The coordinate modes
  integer :: i, j, m, n

  mt = 2.0
  modes = [character(len=20) :: "LAYER", "RHO"]
  call test_fixture_init(fx, "user_init_seamount_z", [character(len=60) :: 'REGRIDDING_COORDINATE_MODE = "ZSTAR"', &
                         'MIN_THICKNESS = 2.0'])
  ang = fx%GV%Angstrom_Z * fx%US%Z_to_m
  call alloc3(fx%G, fx%GV, h, unset) ; call set_depth(fx, depth)
  call seamount_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="seamount: just_read leaves the thicknesses alone")
  call seamount_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_h(error, h, fx, i, j, col_h([0.0, -200.0, -400.0, -600.0, -800.0], depth_m(fx%G, i, j), mt), &
                 "seamount z*")
  enddo ; enddo
  call check_h(error, h, fx, fx%G%iec, fx%G%jec, [200.0, 109.0, 2.0, 2.0, 2.0], "seamount z* 315 m by hand")
  call check_total(error, h, fx, depth, "seamount z*")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init_seamount_s", [character(len=60) :: 'REGRIDDING_COORDINATE_MODE = "SIGMA"'])
  h(:,:,:) = unset
  call seamount_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_h(error, h, fx, i, j, spread(0.2*depth_m(fx%G, i, j), 1, 5), "seamount sigma")
  enddo ; enddo
  call test_fixture_end(fx)

  do m=1,2 ; do n=1,2
    call ts_range_params(n, params, e0, ang)
    call test_fixture_init(fx, "user_init_seamount_"//trim(modes(m)), ([character(len=60) :: &
                           'MIN_THICKNESS = 2.0', 'REGRIDDING_COORDINATE_MODE = "'//trim(modes(m))//'"', params]))
    h(:,:,:) = unset
    call seamount_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .true.)
    call check(error, untouched(h, fx%G, fx%GV%ke), more="seamount "//trim(modes(m))// &
               ": just_read leaves the thicknesses alone")
    call seamount_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_h(error, h, fx, i, j, col_h(e0, depth_m(fx%G, i, j), ang), &
                   "seamount "//trim(modes(m))//", set "//char(48+n))
    enddo ; enddo
    call check_total(error, h, fx, depth, "seamount "//trim(modes(m)))
    if (n == 1) &
      call check_h(error, h, fx, fx%G%iec, fx%G%jec, [170.0, 145.0 - 3.0*ang, ang, ang, ang], &
                   "seamount "//trim(modes(m))//" 315 m, set 1, by hand")
    call test_fixture_end(fx)
  enddo ; enddo
end subroutine test_seamount_thickness

!> The seamount temperature and salinity in z*, sigma and density coordinates are the layer means of a profile in
!! x, the depth as a fraction of the maximum depth, here over the uneven layers of set_uneven_h with S_surf = 33,
!! S_range = 4, T_surf = 20 and T_range = -10.  For the linear profile S_surf + S_range x the layer means are
!! checked.  For the parabolic and exponential profiles only their shape is checked, as it is not clear whether their
!! amplitude is intended (#398): the layer means are an affine function of those of x**2 and
!! exp(x / 0.8), so (S_k - S_1) / (S_nz - S_1) is the same for the profile and for these shapes, and temperature
!! and salinity have the same shape, (T_k - T_1) / T_range = (S_k - S_1) / S_range.
subroutine test_seamount_ts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  character(len=12) :: profile(3) ! The initial density profiles
  character(len=20) :: modes(3) ! The coordinate modes
  real :: F(5) ! The layer means of the shape of the profile [nondim]
  real :: Sk(5), Tk(5) ! The salinities [ppt] and temperatures [degC] of a column
  character(len=40) :: label ! The case, for failure messages
  integer :: i, j, k, m, n

  profile = [character(len=12) :: "linear", "parabolic", "exponential"]
  modes = [character(len=20) :: "ZSTAR", "SIGMA", "RHO"]
  do m=1,3 ; do n=1,3
    label = "seamount "//trim(modes(m))//" "//trim(profile(n))
    call test_fixture_init(fx, "user_init_seamount_ts", ([character(len=60) :: 'INITIAL_SSS = 33.0', &
                           'REGRIDDING_COORDINATE_MODE = "'//trim(modes(m))//'"', &
                           'INITIAL_DENSITY_PROFILE = "'//trim(profile(n))//'"', &
                           'INITIAL_S_RANGE = 4.0', 'INITIAL_SST = 20.0', 'INITIAL_T_RANGE = -10.0']))
    call set_uneven_h(fx, h, T, S)
    call seamount_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .true.)
    call check(error, untouched(S, fx%G, fx%GV%ke) .and. untouched(T, fx%G, fx%GV%ke), &
               more=trim(label)//": just_read leaves T and S alone")
    call seamount_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      if (n == 1) then
        call check_col(error, S, fx%G, i, j, linear_means(fx%G, i, j, 5, 33.0, 4.0), fx%US%S_to_ppt, 1.0e-12, &
                       trim(label)//" salinity")
        call check_col(error, T, fx%G, i, j, linear_means(fx%G, i, j, 5, 20.0, -10.0), fx%US%C_to_degC, 1.0e-12, &
                       trim(label)//" temperature")
      else
        F = shape_means(fx%G, i, j, 5, n)
        do k=1,5 ; Sk(k) = S(i,j,k)*fx%US%S_to_ppt ; Tk(k) = T(i,j,k)*fx%US%C_to_degC ; enddo
        ! The differences between layers are about 0.1 to 10 ppt, so the ratios have errors of about 1e-13.
        do k=2,4
          call check_real(error, (Sk(k) - Sk(1)) / (Sk(5) - Sk(1)), (F(k) - F(1)) / (F(5) - F(1)), thr=1.0e-11, &
                          more=trim(label)//": shape of the salinity in layer "//char(48+k)//" in "// &
                          col_label(fx%G, i, j)//" [nondim]")
        enddo
        do k=2,5
          call check_real(error, (Tk(k) - Tk(1)) / (-10.0), (Sk(k) - Sk(1)) / 4.0, thr=1.0e-12, &
                          more=trim(label)//": temperature and salinity have the same shape, layer "// &
                          char(48+k)//" in "//col_label(fx%G, i, j)//" [nondim]")
        enddo
      endif
      do k=1,4
        call check(error, S(i,j,k+1) > S(i,j,k), more=trim(label)//": salinity increases downward in "// &
                   col_label(fx%G, i, j))
      enddo
    enddo ; enddo
    call test_fixture_end(fx)
  enddo ; enddo
end subroutine test_seamount_ts

!> In layer mode the seamount temperature and salinity go from the light to the dense value, with a fraction of the
!! way across the layers below the top GV%nk_rho_varies layers of a1 k' + (1 - a1) k'^2, where
!! k' = (k - k_light) / (nz - k_light), k_light = nk_rho_varies + 1 and a1 = 2 r / (1 + r) is set by the resolution
!! ratio r.  For r = 1 the values are linear in layer number and for r = 3, a1 = 3/2, and with nk_rho_varies = 0
!! k' = 1/4 (the second layer) has a fraction of 3/2 * 1/4 - 1/2 * 1/16 = 11/32.  The layers above k_light are left
!! unset (#400), so they are not checked.
subroutine test_seamount_ts_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real :: frac(5) ! The fraction of the way from light to dense [nondim]
  character(len=60) :: base(4) ! The light and dense values
  integer :: nk_rho_save ! The number of layers with a varying density of the shared vertical grid
  integer :: i, j, k

  base = [character(len=60) :: 'TS_RANGE_S_LIGHT = 34.0', 'TS_RANGE_S_DENSE = 36.0', 'TS_RANGE_T_LIGHT = 20.0', &
          'TS_RANGE_T_DENSE = 4.0']
  call test_fixture_init(fx, "user_init_seamount_tsl", base)
  call set_uneven_h(fx, h, T, S)
  call seamount_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(S, fx%G, fx%GV%ke) .and. untouched(T, fx%G, fx%GV%ke), &
             more="seamount layer: just_read leaves T and S alone")
  call seamount_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do k=1,5 ; frac(k) = real(k-1)/4.0 ; enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_col(error, S, fx%G, i, j, 34.0 + 2.0*frac, fx%US%S_to_ppt, 1.0e-12, &
                   "seamount layer salinity, linear in layer number")
    call check_col(error, T, fx%G, i, j, 20.0 - 16.0*frac, fx%US%C_to_degC, 1.0e-12, &
                   "seamount layer temperature, linear in layer number")
  enddo ; enddo
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init_seamount_tsl3", ([character(len=60) :: base, 'TS_RANGE_RESOLN_RATIO = 3.0']))
  T(:,:,:) = unset ; S(:,:,:) = unset
  call seamount_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do k=1,5 ; frac(k) = 1.5*(real(k-1)/4.0) - 0.5*(real(k-1)/4.0)**2 ; enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_col(error, S, fx%G, i, j, 34.0 + 2.0*frac, fx%US%S_to_ppt, 1.0e-12, &
                   "seamount layer salinity, with a resolution ratio of 3")
    call check_col(error, T, fx%G, i, j, 20.0 - 16.0*frac, fx%US%C_to_degC, 1.0e-12, &
                   "seamount layer temperature, with a resolution ratio of 3")
  enddo ; enddo
  call check_real(error, S(fx%G%isc,fx%G%jsc,2)*fx%US%S_to_ppt, 34.0 + 2.0*(11.0/32.0), thr=1.0e-12, &
                  more="seamount layer: the second layer fraction by hand, 3/2 (1/4) - 1/2 (1/16) [ppt]")

  ! With the top two layers of the shared vertical grid having a varying density, the light values are in the third
  ! layer, and the fourth is k' = 1/2 of the way, 3/2 * 1/2 - 1/2 * 1/4 = 5/8.
  nk_rho_save = fx%GV%nk_rho_varies
  fx%GV%nk_rho_varies = 2
  T(:,:,:) = unset ; S(:,:,:) = unset
  call seamount_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  fx%GV%nk_rho_varies = nk_rho_save
  frac(3:5) = [0.0, 0.625, 1.0]
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec ; do k=3,5
    call check_real(error, S(i,j,k)*fx%US%S_to_ppt, 34.0 + 2.0*frac(k), thr=1.0e-12*36.0, &
                    more="seamount layer salinity below 2 layers of varying density, layer "//char(48+k)// &
                    " in "//col_label(fx%G, i, j)//" [ppt]")
    call check_real(error, T(i,j,k)*fx%US%C_to_degC, 20.0 - 16.0*frac(k), thr=1.0e-12*20.0, &
                    more="seamount layer temperature below 2 layers of varying density, layer "//char(48+k)// &
                    " in "//col_label(fx%G, i, j)//" [degC]")
  enddo ; enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_seamount_ts_layer

!> The resting sloshing interfaces are uniformly spaced over the maximum depth, displaced by c w(K), with c the
!! displacement of the column and w(K) = 1 - 4 (z/H + 1/2)^2, which is zero at the surface and the maximum depth H.
!! The bottom interface is at the depth, and interfaces that are displaced below it rest on it, an Angstrom apart.
!! With 8 layers (set in the test; with 2 or 3 layers the temperature is written out of bounds, #402)
!! and an amplitude of 300 m the interfaces are up to 277 m from their resting heights and reach the bottom of the
!! shallower columns.  How c varies across the domain is checked by
!! collect_known_bug_tests (#401); here c is found from the top layer, and is checked to be the
!! same in every row, and its largest magnitude across the columns is that of a half cosine sampled at the cell
!! centers, a0 cos(pi / 8).  The salinity is the layer mean of a linear profile, and the temperature is T_REF plus
!! uniform steps of T_RANGE / (nz - 1), over-written by T_pert in the layers nz/2 - 1 to nz/2 + 2 (3 to 6).
subroutine test_sloshing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real, allocatable :: c_south(:) ! The displacement of the columns of the southern row [m]
  real :: e0(8) ! The displaced interface heights above the bottom one [m]
  real :: w(9) ! The vertical weights of the displacement [nondim]
  real :: c ! The displacement of a column [m]
  real :: c_max ! The largest magnitude of the displacement [m]
  real :: ang ! One Angstrom [m]
  integer :: nz_save ! The number of layers of the shared vertical grid
  integer :: i, j, K, nz

  call test_fixture_init(fx, "user_init_slosh", [character(len=60) :: 'SLOSHING_IC_AMPLITUDE = 300.0', &
                         'T_REF = 4.0', 'T_RANGE = 3.5', 'SLOSHING_T_PERT = 9.0', 'INITIAL_SSS = 33.0', &
                         'S_RANGE = 4.0'])
  ! The sloshing routines only use the number of layers and the Angstrom of the vertical grid.
  nz_save = fx%GV%ke ; nz = 8 ; fx%GV%ke = nz
  ang = fx%GV%Angstrom_Z * fx%US%Z_to_m
  call alloc3(fx%G, fx%GV, h, unset) ; call set_depth(fx, depth)
  allocate(c_south(fx%G%isc:fx%G%iec), source=0.0)
  call sloshing_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(h, fx%G, nz), more="sloshing: just_read leaves the thicknesses alone")
  call sloshing_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do K=1,nz+1 ; w(K) = 1.0 - 4.0*(0.5 - real(K-1)/real(nz))**2 ; enddo
  c_max = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    ! The second interface, at 125 m less up to 0.4375 * 300 m, is never near the bottom.
    c = (125.0 - h(i,j,1)*fx%US%Z_to_m) / w(2)
    if (j == fx%G%jsc) then
      c_south(i) = c
    else
      call check_real(error, c, c_south(i), thr=1.0e-10, &
                      more="sloshing: the displacement is the same in every row, "//col_label(fx%G, i, j)//" [m]")
    endif
    c_max = max(c_max, abs(c))
    e0(1) = 0.0
    do K=2,nz ; e0(K) = -125.0*real(K-1) + c*w(K) ; enddo
    call check_h(error, h, fx, i, j, col_h(e0, depth_m(fx%G, i, j), ang), "sloshing")
  enddo ; enddo
  call check_total(error, h, fx, depth, "sloshing")
  call check_real(error, c_max, 300.0*cos(pi/8.0), thr=1.0e-9, &
                  more="sloshing: the largest displacement is that of a half cosine at the cell centers [m]")
  call check_real(error, h(fx%G%iec,fx%G%jec,nz)*fx%US%Z_to_m, ang, thr=h_tol, &
                  more="sloshing: the bottom layer of the 315 m column is one Angstrom thick [m]")

  call alloc_hts(fx%G, fx%GV, h, T, S, 125.0*fx%US%m_to_Z)
  call sloshing_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(S, fx%G, nz) .and. untouched(T, fx%G, nz), &
             more="sloshing: just_read leaves T and S alone")
  call sloshing_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_col(error, S, fx%G, i, j, [(33.0 + 4.0*(real(K) - 0.5)/8.0, K=1,8)], fx%US%S_to_ppt, 1.0e-12, &
                   "sloshing salinity (33 + 4 x(mid) with x = 1/16, 3/16, ...)")
    ! The perturbed layers are 3 to 6, and the others are T_REF + 0.5 (k - 1).
    call check_col(error, T, fx%G, i, j, [4.0, 4.5, 9.0, 9.0, 9.0, 9.0, 7.0, 7.5], fx%US%C_to_degC, 1.0e-12, &
                   "sloshing temperature")
  enddo ; enddo
  fx%GV%ke = nz_save
  call test_fixture_end(fx)
end subroutine test_sloshing

!> The dense water salinity is S_ref in the unstratified mixed layer, which is DENSE_WATER_MLD of the maximum depth,
!! and increases linearly with depth below it to S_ref + S_range at the maximum depth.  A layer takes the value at
!! its middle, here for the uneven layers of set_uneven_h, with S_ref = 34.25 and S_range = 3, and a mixed layer
!! of 0.25 (the default) or 0.3 of the maximum depth.  The temperature is uniform.
subroutine test_dense_water_ts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real :: want(5) ! The expected salinities [ppt]
  real :: mld(2) ! The mixed layer depths as fractions of the maximum depth [nondim]
  real :: z_top, z_mid ! The depth of the top and middle of a layer as fractions of the maximum depth [nondim]
  character(len=60) :: mld_param(2) ! The mixed layer depth parameters
  integer :: i, j, k, n

  mld = [0.25, 0.3]
  mld_param = [character(len=60) :: '! The default mixed layer depth', 'DENSE_WATER_MLD = 0.3']
  do n=1,2
    call test_fixture_init(fx, "user_init_dense_ts", [character(len=60) :: 'T_REF = 3.0', 'S_REF = 34.25', &
                           'S_RANGE = 3.0', mld_param(n)])
    call set_uneven_h(fx, h, T, S)
    call dense_water_initialize_TS(fx%G, fx%GV, fx%US, fx%PF, T, S, h, .true.)
    call check(error, untouched(S, fx%G, fx%GV%ke) .and. untouched(T, fx%G, fx%GV%ke), &
               more="dense water: just_read leaves T and S alone")
    call dense_water_initialize_TS(fx%G, fx%GV, fx%US, fx%PF, T, S, h, .false.)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      z_top = 0.0
      do k=1,5
        z_mid = z_top + 0.5*hk_m(fx%G, i, j, k)/1000.0
        want(k) = 34.25
        if (z_mid >= mld(n)) want(k) = 34.25 + 3.0*(z_mid - mld(n))/(1.0 - mld(n))
        z_top = z_top + hk_m(fx%G, i, j, k)/1000.0
      enddo
      call check_col(error, S, fx%G, i, j, want, fx%US%S_to_ppt, 1.0e-12, "dense water salinity, "//trim(mld_param(n)))
      call check_col(error, T, fx%G, i, j, spread(3.0, 1, 5), fx%US%C_to_degC, 1.0e-12, &
                     "dense water temperature is uniform")
    enddo ; enddo
    ! In the southwest column the layers are 30, 60, 90, 120 and 150 m thick, with middles at 15, 60, 135, 240 and
    ! 375 m, so only the last is below a mixed layer of 250 m.
    if (n == 1) &
      call check_col(error, S, fx%G, fx%G%isc, fx%G%jsc, [34.25, 34.25, 34.25, 34.25, 34.25 + 3.0*0.125/0.75], &
                     fx%US%S_to_ppt, 1.0e-12, "dense water salinity by hand")
    call test_fixture_end(fx)
  enddo
end subroutine test_dense_water_ts

!> In density coordinates (and the seamount in layer mode) the layers of the dumbbell and the seamount should fill
!! the column, as those of DOME and DOME2d do.  With S_surf = 34, S_range = 2, S_light = 34.6 and S_dense = 36, the
!! light salinity is 0.6 above the surface salinity, more than half of a step of 0.35 between layers, so the top
!! interface is computed at -212.5 m and is only limited from above, and the layers add up to 212.5 m less than the
!! depth (#397).
subroutine test_short_column(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  character(len=60) :: params(4) ! The salinity settings that place the interfaces
  character(len=20) :: modes(2) ! The coordinate modes
  integer :: m

  params = [character(len=60) :: 'INITIAL_SSS = 34.0', 'INITIAL_S_RANGE = 2.0', 'TS_RANGE_S_LIGHT = 34.6', &
            'TS_RANGE_S_DENSE = 36.0']
  modes = [character(len=20) :: "RHO", "HYCOM1"]
  do m=1,2
    call test_fixture_init(fx, "user_init_short_dumbbell", ([character(len=60) :: 'USE_REGRIDDING = True', &
                           'REGRIDDING_COORDINATE_MODE = "'//trim(modes(m))//'"', params]))
    call alloc3(fx%G, fx%GV, h, unset) ; call set_depth(fx, depth)
    call dumbbell_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
    call check_total(error, h, fx, depth, "dumbbell "//trim(modes(m))//" with S_light - S_surf = 0.6")
    call test_fixture_end(fx)
  enddo
  modes = [character(len=20) :: "RHO", "LAYER"]
  do m=1,2
    call test_fixture_init(fx, "user_init_short_seamount", ([character(len=60) :: 'MIN_THICKNESS = 0.001', &
                           'REGRIDDING_COORDINATE_MODE = "'//trim(modes(m))//'"', params]))
    h(:,:,:) = unset
    call seamount_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
    call check_total(error, h, fx, depth, "seamount "//trim(modes(m))//" with S_light - S_surf = 0.6")
    call test_fixture_end(fx)
  enddo
end subroutine test_short_column

!> The seamount temperature and salinity are layer means of a profile, and for a layer without thickness they should
!! be finite (the value of the profile at its depth), and like the others increase downward.  In z* with
!! MIN_THICKNESS = 0 the layers below the bottom of the shallower columns have no thickness, and the parabolic and
!! exponential profiles divide 0 by 0 there (#399).
subroutine test_vanished_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  character(len=12) :: profile(2) ! The initial density profiles
  integer :: i, j, k, n

  profile = [character(len=12) :: "parabolic", "exponential"]
  do n=1,2
    call test_fixture_init(fx, "user_init_vanished", ([character(len=60) :: 'MIN_THICKNESS = 0.0', &
                           'REGRIDDING_COORDINATE_MODE = "ZSTAR"', &
                           'INITIAL_DENSITY_PROFILE = "'//trim(profile(n))//'"', &
                           'INITIAL_S_RANGE = 2.0', 'INITIAL_T_RANGE = 2.0']))
    call alloc_hts(fx%G, fx%GV, h, T, S, 0.0) ; call set_depth(fx, depth)
    call seamount_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
    call seamount_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec ; do k=1,fx%GV%ke
      call check(error, .not.(ieee_is_nan(S(i,j,k)) .or. ieee_is_nan(T(i,j,k))), &
                 more="seamount "//trim(profile(n))//": T and S are not NaN in layer "//char(48+k)//" in "// &
                 col_label(fx%G, i, j))
      if (k > 1) call check(error, S(i,j,k) >= S(i,j,k-1), more="seamount "//trim(profile(n))// &
                            ": salinity does not decrease downward to layer "//char(48+k)//" in "// &
                            col_label(fx%G, i, j))
    enddo ; enddo ; enddo
    call test_fixture_end(fx)
  enddo
end subroutine test_vanished_layers

!> The sloshing interfaces are displaced by a half-period cosine, with its largest value on the left (western) edge of
!! the domain and its smallest on the right, a0 cos(pi (x - x_west) / L_x) w(K), as the description of
!! sloshing_initialize_thickness says.  With 5 layers, a depth of 1000 m everywhere, and the axes of the drivers,
!! which start at x_west = -200 km, the columns at x - x_west = 50, 150, 250 and 350 km have displacements of
!! a0 cos(pi/8), a0 cos(3 pi/8), -a0 cos(3 pi/8) and -a0 cos(pi/8).  The displacement is measured from the axis origin
!! instead, so it is symmetric about the center (#401, similar to #392).
subroutine test_sloshing_origin(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: e0(5) ! The displaced interface heights above the bottom one [m]
  real :: c ! The displacement of a column [m]
  integer :: i, j, K

  call test_fixture_init(fx, "user_init_slosh_origin", [character(len=60) :: 'SLOSHING_IC_AMPLITUDE = 50.0'])
  call alloc3(fx%G, fx%GV, h, unset)
  allocate(depth(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1000.0*fx%US%m_to_Z)
  call sloshing_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    c = 50.0*cos(pi*(real(i-fx%G%isc) + 0.5)/4.0)
    e0(1) = 0.0
    do K=2,5 ; e0(K) = -200.0*real(K-1) + c*(1.0 - 4.0*(0.5 - real(K-1)/5.0)**2) ; enddo
    call check_h(error, h, fx, i, j, col_h(e0, 1000.0, 0.0), "sloshing displacement across the domain")
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_sloshing_origin

end module MOM_user_init_tests
