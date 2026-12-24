! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the layer thickness, temperature, salinity and velocity initialization of the ISOMIP, benchmark,
!! Phillips, Neverworld, lock exchange and external gravity wave configurations in src/user.
!!
!! The grid of these tests is 400 x 300 km, with cell centers at x = -150, -50, 50 and 150 km and y = -100, 0 and
!! 100 km (set by the drivers), and 5 layers.  Expected values are in MKS units, so that when the tests are run
!! with dimensional rescaling they check the unit conversions.  Where an equation of state is needed it is often
!! linear, with a density of 1000 + 0.8 S - 0.2 T [kg m-3], so that the profiles that fit the layer densities can
!! be checked exactly.  With the nonlinear WRIGHT_FULL equation of state the expected values come from the
!! equation of state itself (the densities of chosen temperatures), or from bisections, and not from the
!! iterations of the routines.  Some tests move the western or southern edge of the domain (G%west_lon or
!! G%south_lat) to put cells at particular positions relative to the features of a configuration; the routines
!! only use the positions relative to these edges, and the grid is restored afterwards.
!!
!! Tests in collect_known_bug_tests check the intended behavior where the code has known bugs, so they fail on
!! purpose until the bugs are fixed: #51 (Phillips_initialize_velocity never adds the jet with more than two
!! layers) and #436 (the Phillips jet with REENTRANT_Y is not in geostrophic balance and
!! has the units of an interface slope).  The test driver test_MOM_user_init2_known_bugs runs them.
module MOM_user_init2_tests

use MOM_EOS, only : EOS_type, EOS_init, calculate_density
use MOM_grid, only : ocean_grid_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid, set_test_fplane
use MOM_testdrive_utils, only : check, check_real, fail
use MOM_unit_scaling, only : unit_scale_type
use MOM_variables, only : thermo_var_ptrs
use MOM_verticalGrid, only : verticalGrid_type
use random_numbers_mod, only : initializeRandomNumberStream, getRandomNumbers, randomNumberStream
use testdrive, only : error_type, new_unittest, unittest_type

use benchmark_initialization, only : benchmark_initialize_thickness, benchmark_init_temperature_salinity
use external_gwave_initialization, only : external_gwave_initialize_thickness
use ISOMIP_initialization, only : ISOMIP_initialize_thickness, ISOMIP_initialize_temperature_salinity
use lock_exchange_initialization, only : lock_exchange_initialize_thickness
use Neverworld_initialization, only : Neverworld_initialize_thickness
use Phillips_initialization, only : Phillips_initialize_thickness, Phillips_initialize_velocity

implicit none ; private

public :: collect_tests, collect_known_bug_tests

real, parameter :: pi = 4.0*atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: unset = -7.0e20 !< A value that the routines should overwrite in every compute-domain point [A]
character(len=60), parameter :: eos_params(4) = [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8'] !< The parameters of the linear equation of state

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("ISOMIP thicknesses in z*, sigma-shelf-z* and sigma coordinates", test_isomip_zsigma), &
    new_unittest("ISOMIP thicknesses in layer coordinates follow the layer densities", test_isomip_layer), &
    new_unittest("ISOMIP layer and rho thicknesses with surface, bottom and out-of-range densities", &
                 test_isomip_layer_range), &
    new_unittest("ISOMIP z*, sigma, sigma-shelf-z* and rho temperature and salinity are linear in depth", &
                 test_isomip_ts_z), &
    new_unittest("ISOMIP layer temperature and salinity fit the layer densities", test_isomip_ts_layer), &
    new_unittest("ISOMIP layer fits with a nonlinear equation of state", test_isomip_ts_nonlinear), &
    new_unittest("benchmark temperature and salinity fit the layer densities", test_benchmark_ts), &
    new_unittest("benchmark thicknesses follow the thermocline profile", test_benchmark_thickness), &
    new_unittest("benchmark with a nonlinear equation of state, pressure and varying depths", &
                 test_benchmark_nonlinear), &
    new_unittest("Phillips thicknesses are displaced by a tanh jet", test_phillips_thickness), &
    new_unittest("Phillips thicknesses with a jet that is clipped and varying depths", test_phillips_thickness_clip), &
    new_unittest("Phillips velocity perturbation", test_phillips_velocity), &
    new_unittest("Phillips two-layer jet is in geostrophic balance", test_phillips_jet), &
    new_unittest("Neverworld thicknesses follow the profile and add up to the depth", test_neverworld_thickness), &
    new_unittest("Neverworld thickness perturbation inside the two spikes", test_neverworld_perturbation), &
    new_unittest("Neverworld thickness noise from the random number stream", test_neverworld_noise), &
    new_unittest("lock exchange thicknesses on either side of the front", test_lock_exchange), &
    new_unittest("lock exchange at the center and with a front deeper than the ocean", test_lock_exchange_center), &
    new_unittest("external gravity wave thicknesses are uniform with an SSH anomaly", test_external_gwave), &
    new_unittest("external gravity wave anomaly about a moved center, beyond its width", test_external_gwave_edge) ]
end subroutine collect_tests

!> Collect the tests of the intended behavior where the code has known bugs, which fail until the bugs are fixed
subroutine collect_known_bug_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("Phillips jet with five layers is in geostrophic balance (#51)", test_phillips_jet_5layers), &
    new_unittest("Phillips reentrant jet is in geostrophic balance (#436)", &
                 test_phillips_jet_reentrant) ]
end subroutine collect_known_bug_tests

!> Allocate a 3-d array on the data domain of the grid and fill it with a value
subroutine alloc3(G, GV, a, val)
  type(ocean_grid_type),    intent(in)  :: G  !< The grid
  type(verticalGrid_type),  intent(in)  :: GV !< The vertical grid
  real, allocatable,        intent(out) :: a(:,:,:) !< The array [A]
  real,                     intent(in)  :: val !< The value [A]

  allocate(a(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=val)
end subroutine alloc3

!> Allocate a 2-d array on the data domain of the grid and fill it with a value
subroutine alloc2(G, a, val)
  type(ocean_grid_type),    intent(in)  :: G  !< The grid
  real, allocatable,        intent(out) :: a(:,:) !< The array [A]
  real,                     intent(in)  :: val !< The value [A]

  allocate(a(G%isd:G%ied, G%jsd:G%jed), source=val)
end subroutine alloc2

!> Check that a column of a 3-d field matches expected values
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
                    more=trim(label)//": layer "//char(48+k)//" in column "//char(48+i-G%isc+1)//","// &
                    char(48+j-G%jsc+1))
  enddo
end subroutine check_col

!> Check that the compute-domain values of a 3-d field are all unchanged from the unset value
logical function untouched(a, G, nz)
  type(ocean_grid_type), intent(in) :: G  !< The grid
  integer,               intent(in) :: nz !< The number of layers
  real, dimension(G%isd:G%ied,G%jsd:G%jed,nz), &
                         intent(in) :: a  !< The field [A]

  untouched = all(a(G%isc:G%iec,G%jsc:G%jec,:) == unset)
end function untouched

!> Set the layer densities [kg m-3] of the grid, returning the previous ones
subroutine set_rlay(fx, rlay_mks, old)
  type(test_fixture_type), intent(in)  :: fx !< The model setup
  real,                    intent(in)  :: rlay_mks(:) !< The new layer densities [kg m-3]
  real, allocatable,       intent(out) :: old(:) !< The previous layer densities [R ~> kg m-3]

  old = fx%GV%Rlay(:)
  fx%GV%Rlay(:) = rlay_mks(:) * fx%US%kg_m3_to_R
end subroutine set_rlay

!> The thicknesses of the layers of a column whose interfaces are at target heights, except that every layer is
!! at least a minimum thickness: from the bottom up, an interface that would be less than the minimum thickness
!! above the interface below it is moved up to that height, and its layer then has the minimum thickness.
function stack_layers(eta, depth, h_min) result(h)
  real, intent(in) :: eta(:) !< The target heights of the interfaces from the top down, of which the last one,
                             !! at the bottom, is not used [m]
  real, intent(in) :: depth  !< The depth of the bottom [m]
  real, intent(in) :: h_min  !< The minimum thickness [m]
  real :: h(size(eta)-1)     ! The thicknesses of the layers [m]
  real :: e_below ! The height of the interface below a layer [m]
  integer :: k

  e_below = -depth
  do k=size(eta)-1,1,-1
    if (eta(k) < e_below + h_min) then
      h(k) = h_min ; e_below = e_below + h_min
    else
      h(k) = eta(k) - e_below ; e_below = eta(k)
    endif
  enddo
end function stack_layers

!> The shape of the spikes of the Neverworld perturbation, 1 - sin(pi min(r / w, 1/2)), which is 1 at r = 0 and
!! vanishes for r >= w / 2 [nondim]
real function nw_spike(r, w)
  real, intent(in) :: r !< A normalized distance from the center of the spike [nondim]
  real, intent(in) :: w !< The normalized width of the spike [nondim]

  nw_spike = 1.0 - sin(pi*min(abs(r/w), 0.5))
end function nw_spike

!> The height at which the benchmark thermocline profile a exp(z / L) + (1 - a) (z / D + 1), with a = 0.9,
!! equals t_frac, found by a bisection that does not depend on how the routine finds it [m]
real function bench_root(t_frac, scale, max_depth)
  real, intent(in) :: t_frac    !< The value of the profile to find [nondim]
  real, intent(in) :: scale     !< The e-folding scale of the thermocline L [m]
  real, intent(in) :: max_depth !< The maximum depth D [m]
  real :: z_lo, z_hi, z_mid ! Heights that bracket the root and their mean [m]
  integer :: n

  ! The profile increases with z, is below 0 at z_lo, as t_frac >= 0, and is larger than any t_frac here at z_hi.
  z_lo = -20.0*max_depth ; z_hi = 20.0*scale
  do n=1,200
    z_mid = 0.5*(z_lo + z_hi)
    if (0.9*exp(z_mid/scale) + 0.1*(z_mid/max_depth + 1.0) > t_frac) then
      z_hi = z_mid
    else
      z_lo = z_mid
    endif
  enddo
  bench_root = 0.5*(z_lo + z_hi)
end function bench_root

!> In z* (and in the z* part of sigma-shelf-z*) the ISOMIP layers are 200 m thick, and in a shallower column the
!! layers near the bottom are squeezed to a minimum thickness, MIN_THICKNESS, which is set to 0.01 m in z* and has
!! its default of 0.001 m in sigma-shelf-z*.  In sigma the layers are a fifth of the local depth.  The columns are
!! 1000, 500, 330 and 1000 m deep.
subroutine test_isomip_zsigma(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(thermo_var_ptrs) :: tv ! An empty thermodynamic state
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: h_min ! The minimum thickness [m]
  integer :: i, j, n
  character(len=60) :: mode_param, min_param ! The parameter lines for the coordinate and the minimum thickness

  do n=1,2
    if (n == 1) then
      mode_param = 'REGRIDDING_COORDINATE_MODE = "ZSTAR"' ; min_param = 'MIN_THICKNESS = 0.01' ; h_min = 0.01
    else
      ! The default of MIN_THICKNESS is 0.001 m.
      mode_param = 'REGRIDDING_COORDINATE_MODE = "SIGMA_SHELF_ZSTAR"' ; min_param = '' ; h_min = 0.001
    endif
    call test_fixture_init(fx, "user_init2_isomip_z", [character(len=60) :: mode_param, min_param])
    if (n == 1) then
      call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
      depth(fx%G%isc+1,:) = 500.0*fx%US%m_to_Z ; depth(fx%G%isc+2,:) = 330.0*fx%US%m_to_Z
    endif
    h(:,:,:) = unset
    call ISOMIP_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, tv, .true.)
    call check(error, untouched(h, fx%G, fx%GV%ke), more="ISOMIP "//trim(mode_param)//": just_read leaves h alone")
    call ISOMIP_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, tv, .false.)
    do j=fx%G%jsc,fx%G%jec
      call check_col(error, h, fx%G, fx%G%isc, j, spread(200.0, 1, 5), fx%US%Z_to_m, 1.0e-12, trim(mode_param))
      call check_col(error, h, fx%G, fx%G%isc+1, j, [200.0, 200.0, 100.0 - 2.0*h_min, h_min, h_min], fx%US%Z_to_m, &
                     1.0e-12, trim(mode_param)//" 500 m")
      call check_col(error, h, fx%G, fx%G%isc+2, j, [200.0, 130.0 - 3.0*h_min, h_min, h_min, h_min], fx%US%Z_to_m, &
                     1.0e-12, trim(mode_param)//" 330 m")
    enddo
    call test_fixture_end(fx)
  enddo

  call test_fixture_init(fx, "user_init2_isomip_s", [character(len=60) :: 'REGRIDDING_COORDINATE_MODE = "SIGMA"'])
  h(:,:,:) = unset
  call ISOMIP_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, tv, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_col(error, h, fx%G, i, j, spread(0.2*depth(i,j)*fx%US%Z_to_m, 1, 5), fx%US%Z_to_m, 1.0e-12, &
                   "ISOMIP sigma")
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_isomip_zsigma

!> In layer coordinates the ISOMIP interfaces are at the depths at which the profile between the surface and bottom
!! densities (here 1027.42 and 1028.02 kg m-3) reaches the mean of the two adjacent layer densities.  Layers with
!! densities at 0.1, 0.3, ... 0.9 of that range have interfaces at 0.2, 0.4, 0.6 and 0.8 of the maximum depth.  In a
!! shallower column the interfaces are pushed up from the bottom, leaving Angstrom thicknesses below the sea floor.
subroutine test_isomip_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state, with an equation of state
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real, allocatable :: rlay_old(:) ! The previous layer densities [R ~> kg m-3]
  real :: ang ! One Angstrom [m]
  integer :: j

  call test_fixture_init(fx, "user_init2_isomip_l", ([character(len=60) :: eos_params]))
  call EOS_init(fx%PF, EOS, fx%US) ; tv%eqn_of_state => EOS
  ang = fx%GV%Angstrom_Z * fx%US%Z_to_m
  call set_rlay(fx, 1027.42 + 0.6*[0.1, 0.3, 0.5, 0.7, 0.9], rlay_old)
  call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  depth(fx%G%isc+1,:) = 500.0*fx%US%m_to_Z
  call ISOMIP_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, tv, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="ISOMIP layer: just_read leaves the thicknesses alone")
  call ISOMIP_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, tv, .false.)
  do j=fx%G%jsc,fx%G%jec
    ! The tolerance of 1e-11 m in the Angstrom-thick layers detects a missing Angstrom.
    call check_col(error, h, fx%G, fx%G%isc, j, spread(200.0, 1, 5), fx%US%Z_to_m, 1.0e-11, "ISOMIP layer")
    call check_col(error, h, fx%G, fx%G%isc+1, j, [200.0, 200.0, 100.0 - 2.0*ang, ang, ang], fx%US%Z_to_m, 1.0e-11, &
                   "ISOMIP layer shallow")
  enddo
  fx%GV%Rlay(:) = rlay_old(:)
  call test_fixture_end(fx)
end subroutine test_isomip_layer

!> In layer and rho coordinates the ISOMIP surface and bottom densities come from ISOMIP_T_SUR, ISOMIP_S_SUR,
!! ISOMIP_T_BOT and ISOMIP_S_BOT, here 1.0 degC, 33.0 ppt, -1.0 degC and 34.5 ppt, which with the linear equation
!! of state give 1026.2 and 1027.8 kg m-3.  The layer densities, 1025.8, 1026.2, 1026.6, 1027.4 and 1028.6 kg m-3,
!! put interface 2 above the surface (at +125 m), where it is limited to the surface, interfaces 3 and 4 at 125 m
!! and 500 m, and interface 5 below the deepest point (at 1125 m), where it is limited to the maximum depth.  The
!! interfaces are then moved so that every layer is at least an Angstrom thick, in a full-depth column and in one
!! that is 400 m deep.
subroutine test_isomip_layer_range(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state, with an equation of state
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real, allocatable :: rlay_old(:) ! The previous layer densities [R ~> kg m-3]
  real :: ang ! One Angstrom [m]
  integer :: j, n
  character(len=60) :: mode_param ! The parameter line for the vertical coordinate

  do n=1,2
    mode_param = 'REGRIDDING_COORDINATE_MODE = "LAYER"'
    if (n == 2) mode_param = 'REGRIDDING_COORDINATE_MODE = "RHO"'
    call test_fixture_init(fx, "user_init2_isomip_lr", ([character(len=60) :: eos_params, mode_param, &
                           'ISOMIP_T_SUR = 1.0', 'ISOMIP_S_SUR = 33.0', 'ISOMIP_T_BOT = -1.0', 'ISOMIP_S_BOT = 34.5']))
    call EOS_init(fx%PF, EOS, fx%US) ; tv%eqn_of_state => EOS
    ang = fx%GV%Angstrom_Z * fx%US%Z_to_m
    call set_rlay(fx, [1025.8, 1026.2, 1026.6, 1027.4, 1028.6], rlay_old)
    call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
    depth(fx%G%isc+1,:) = 400.0*fx%US%m_to_Z
    call ISOMIP_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, tv, .false.)
    do j=fx%G%jsc,fx%G%jec
      ! The interfaces come from density differences of 0.2 kg m-3 or more, so they are accurate to about 1e-12 of the
      ! depth, and the tolerance of 1e-11 m in the Angstrom-thick layers detects a missing Angstrom.
      call check_col(error, h, fx%G, fx%G%isc, j, [ang, 125.0, 375.0, 500.0 - ang, ang], fx%US%Z_to_m, 1.0e-11, &
                     trim(mode_param)//" full depth")
      call check_col(error, h, fx%G, fx%G%isc+1, j, [ang, 125.0, 275.0 - 2.0*ang, ang, ang], fx%US%Z_to_m, 1.0e-11, &
                     trim(mode_param)//" 400 m")
    enddo
    fx%GV%Rlay(:) = rlay_old(:)
    deallocate(h, depth)
    call test_fixture_end(fx)
  enddo
end subroutine test_isomip_layer_range

!> In z*, sigma, sigma-shelf-z* and rho coordinates the ISOMIP temperature and salinity are linear in depth
!! between the surface and bottom values (here 1.0 degC and 33.0 ppt at the surface, and -1.0 degC and 34.5 ppt at
!! the maximum depth of 1000 m), evaluated at the middle of each layer.  The layers of the first column are 100,
!! 150, 250, 300 and 200 m thick, with their middles at 50, 175, 375, 650 and 900 m, and those of the second column,
!! which is 500 m deep, are 50, 100, 150, 100 and 100 m thick, with their middles at 25, 100, 225, 350 and 450 m.
subroutine test_isomip_ts_z(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real :: d_mid(5) ! The depths of the middles of the layers [m]
  real :: h_col(5) ! The thicknesses of the layers of a column [m]
  integer :: j, k, n
  character(len=60) :: mode_param ! The parameter line for the vertical coordinate
  character(len=17), parameter :: modes(4) = [character(len=17) :: 'ZSTAR', 'SIGMA', 'SIGMA_SHELF_ZSTAR', 'RHO']

  do n=1,4
    mode_param = 'REGRIDDING_COORDINATE_MODE = "'//trim(modes(n))//'"'
    call test_fixture_init(fx, "user_init2_isomip_tsz", ([character(len=60) :: eos_params, mode_param, &
                           'ISOMIP_T_SUR = 1.0', 'ISOMIP_S_SUR = 33.0', 'ISOMIP_T_BOT = -1.0', 'ISOMIP_S_BOT = 34.5']))
    call EOS_init(fx%PF, EOS, fx%US)
    call alloc3(fx%G, fx%GV, h, 200.0*fx%US%m_to_Z) ; call alloc3(fx%G, fx%GV, T, unset)
    call alloc3(fx%G, fx%GV, S, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
    h_col = [100.0, 150.0, 250.0, 300.0, 200.0]
    do k=1,5 ; h(fx%G%isc,:,k) = h_col(k) * fx%US%m_to_Z ; enddo
    h_col = [50.0, 100.0, 150.0, 100.0, 100.0]
    do k=1,5 ; h(fx%G%isc+1,:,k) = h_col(k) * fx%US%m_to_Z ; enddo
    depth(fx%G%isc+1,:) = 500.0*fx%US%m_to_Z
    if (n == 1) then
      call ISOMIP_initialize_temperature_salinity(T, S, h, depth, fx%G, fx%GV, fx%US, fx%PF, EOS, .true.)
      call check(error, untouched(T, fx%G, fx%GV%ke) .and. untouched(S, fx%G, fx%GV%ke), &
                 more="ISOMIP z*: just_read leaves T and S alone")
    endif
    call ISOMIP_initialize_temperature_salinity(T, S, h, depth, fx%G, fx%GV, fx%US, fx%PF, EOS, .false.)
    do j=fx%G%jsc,fx%G%jec
      d_mid = [50.0, 175.0, 375.0, 650.0, 900.0]
      call check_col(error, S, fx%G, fx%G%isc, j, 33.0 + 1.5*d_mid/1000.0, fx%US%S_to_ppt, 1.0e-12, &
                     trim(modes(n))//" salinity")
      call check_col(error, T, fx%G, fx%G%isc, j, 1.0 - 2.0*d_mid/1000.0, fx%US%C_to_degC, 1.0e-12, &
                     trim(modes(n))//" temperature")
      d_mid = [25.0, 100.0, 225.0, 350.0, 450.0]
      call check_col(error, S, fx%G, fx%G%isc+1, j, 33.0 + 1.5*d_mid/1000.0, fx%US%S_to_ppt, 1.0e-12, &
                     trim(modes(n))//" salinity, 500 m deep")
      call check_col(error, T, fx%G, fx%G%isc+1, j, 1.0 - 2.0*d_mid/1000.0, fx%US%C_to_degC, 1.0e-12, &
                     trim(modes(n))//" temperature, 500 m deep")
      d_mid = [100.0, 300.0, 500.0, 700.0, 900.0]
      call check_col(error, T, fx%G, fx%G%iec, j, 1.0 - 2.0*d_mid/1000.0, fx%US%C_to_degC, 1.0e-12, &
                     trim(modes(n))//" temperature, 200 m layers")
    enddo
    deallocate(h, T, S, depth)
    call test_fixture_end(fx)
  enddo
end subroutine test_isomip_ts_z

!> In layer coordinates the temperature (or the salinity, if FIT_SALINITY) of each layer is adjusted from the linear
!! profile so that the density of the layer is its target, and the other field keeps its linear profile.  With a
!! linear equation of state, the fit is exact.
subroutine test_isomip_ts_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real, allocatable :: rlay_old(:) ! The previous layer densities [R ~> kg m-3]
  real :: rlay(5) ! The target layer densities [kg m-3]
  real :: rho ! A density [R ~> kg m-3]
  real :: z_mid(5) ! The depths of the middle of the layers [m]
  integer :: k, n
  character(len=60) :: fit_param ! The parameter line that sets how the profiles are fit

  rlay = 1027.42 + 0.6*[0.1, 0.3, 0.5, 0.7, 0.9]
  z_mid = [100.0, 300.0, 500.0, 700.0, 900.0]
  ! T_REF is required in layer coordinates, although it is not used (#439).
  do n=1,2
    fit_param = 'FIT_SALINITY = False' ; if (n == 2) fit_param = 'FIT_SALINITY = True'
    call test_fixture_init(fx, "user_init2_isomip_tsl", ([character(len=60) :: eos_params, fit_param, &
                           'T_REF = 0.0', 'ISOMIP_T_BOT = -1.0', 'ISOMIP_S_BOT = 34.6']))
    call EOS_init(fx%PF, EOS, fx%US)
    call set_rlay(fx, rlay, rlay_old)
    call alloc3(fx%G, fx%GV, h, 200.0*fx%US%m_to_Z) ; call alloc3(fx%G, fx%GV, T, unset)
    call alloc3(fx%G, fx%GV, S, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
    call ISOMIP_initialize_temperature_salinity(T, S, h, depth, fx%G, fx%GV, fx%US, fx%PF, EOS, .true.)
    call check(error, untouched(T, fx%G, fx%GV%ke) .and. untouched(S, fx%G, fx%GV%ke), &
               more="ISOMIP layer: just_read leaves T and S alone")
    call ISOMIP_initialize_temperature_salinity(T, S, h, depth, fx%G, fx%GV, fx%US, fx%PF, EOS, .false.)
    do k=1,5
      call calculate_density(T(fx%G%isc,fx%G%jsc,k), S(fx%G%isc,fx%G%jsc,k), 0.0, rho, EOS)
      call check_real(error, rho*fx%US%R_to_kg_m3, rlay(k), thr=1.0e-9, &
                      more="ISOMIP layer: the density of each layer is its target [kg m-3]")
    enddo
    if (n == 1) then
      ! The salinity keeps its linear profile, 33.8 + 0.8 z / H.
      call check_col(error, S, fx%G, fx%G%isc+1, fx%G%jsc+1, 33.8 + 0.8*z_mid/1000.0, fx%US%S_to_ppt, 1.0e-12, &
                     "ISOMIP layer salinity profile, with the temperature fit")
    else
      ! The temperature keeps its linear profile, -1.9 + 0.9 z / H
      call check_col(error, T, fx%G, fx%G%isc+1, fx%G%jsc+1, -1.9 + 0.9*z_mid/1000.0, fx%US%C_to_degC, 1.0e-12, &
                     "ISOMIP layer temperature profile, with the salinity fit")
    endif
    fx%GV%Rlay(:) = rlay_old(:)
    call test_fixture_end(fx)
  enddo
end subroutine test_isomip_ts_layer

!> In layer coordinates, with the nonlinear WRIGHT_FULL equation of state, the fitted temperature or salinity of
!! each layer gives it its target density, and the other field keeps its linear profile, here 8.0 - 6.0 d / D degC
!! or 34.0 + 0.3 d / D ppt at the middle of the layer, d, with layers that are 100, 150, 250, 300 and 200 m thick.
!! The target densities are those of chosen temperatures (9, 7, 5, 4 and 3 degC) or salinities (34.1, 34.2, 34.3
!! and 34.5 ppt) with the linear profile of the other field, so these are the expected values, whatever iterations
!! find them.  The salinity, when it is fit, is at least 0, so the top layer, which is lighter than fresh water
!! (999 kg m-3), has a salinity of 0.  The salinity is fit with a fixed derivative of the density, DRHO_DS =
!! 0.8 kg m-3 ppt-1, close to that of the equation of state, with which the error of the first guess (up to
!! 0.75 ppt here) shrinks by a factor of about 50 in each iteration, so that the six iterations of the routine reach
!! 1e-10 ppt, and the temperature is fit with the derivative of the equation of state and converges to roundoff.
!! T_REF is required in layer coordinates, although it is not used (#439).
subroutine test_isomip_ts_nonlinear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real, allocatable :: rlay_old(:) ! The previous layer densities [R ~> kg m-3]
  real :: t_want(5), s_want(5) ! The expected temperatures [degC] and salinities [ppt]
  real :: rho ! A density [R ~> kg m-3]
  real :: d_mid(5) ! The depths of the middles of the layers [m]
  real :: h_col(5) ! The thicknesses of the layers [m]
  integer :: i, j, k, n
  character(len=60) :: fit_param ! The parameter line that sets how the profiles are fit

  d_mid = [50.0, 175.0, 375.0, 650.0, 900.0]
  h_col = [100.0, 150.0, 250.0, 300.0, 200.0]
  do n=1,2
    if (n == 1) then
      fit_param = 'FIT_SALINITY = False'
      t_want = [9.0, 7.0, 5.0, 4.0, 3.0] ; s_want = 34.0 + 0.3*d_mid/1000.0
    else
      fit_param = 'FIT_SALINITY = True'
      t_want = 8.0 - 6.0*d_mid/1000.0 ; s_want = [0.0, 34.1, 34.2, 34.3, 34.5]
    endif
    call test_fixture_init(fx, "user_init2_isomip_tsn", [character(len=60) :: 'EQN_OF_STATE = "WRIGHT_FULL"', &
                           'REGRIDDING_COORDINATE_MODE = "LAYER"', fit_param, 'DRHO_DT = -0.2', 'DRHO_DS = 0.8', &
                           'T_REF = 0.0', 'ISOMIP_T_SUR = 8.0', 'ISOMIP_S_SUR = 34.0', 'ISOMIP_T_BOT = 2.0', &
                           'ISOMIP_S_BOT = 34.3'])
    call EOS_init(fx%PF, EOS, fx%US)
    call set_rlay(fx, spread(999.0, 1, 5), rlay_old)
    do k=n,5
      call calculate_density(t_want(k)*fx%US%degC_to_C, s_want(k)*fx%US%ppt_to_S, 0.0, fx%GV%Rlay(k), EOS)
    enddo
    call alloc3(fx%G, fx%GV, h, unset) ; call alloc3(fx%G, fx%GV, T, unset)
    call alloc3(fx%G, fx%GV, S, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
    do k=1,5 ; h(:,:,k) = h_col(k) * fx%US%m_to_Z ; enddo
    call ISOMIP_initialize_temperature_salinity(T, S, h, depth, fx%G, fx%GV, fx%US, fx%PF, EOS, .false.)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_col(error, T, fx%G, i, j, t_want, fx%US%C_to_degC, 1.0e-11, "ISOMIP WRIGHT_FULL T, "//trim(fit_param))
      call check_col(error, S, fx%G, i, j, s_want, fx%US%S_to_ppt, 3.0e-12, "ISOMIP WRIGHT_FULL S, "//trim(fit_param))
      do k=n,5
        call calculate_density(T(i,j,k), S(i,j,k), 0.0, rho, EOS)
        call check_real(error, rho*fx%US%R_to_kg_m3, fx%GV%Rlay(k)*fx%US%R_to_kg_m3, thr=1.0e-10, &
                        more="ISOMIP WRIGHT_FULL: the density of each layer is its target [kg m-3], "//trim(fit_param))
      enddo
    enddo ; enddo
    fx%GV%Rlay(:) = rlay_old(:)
    deallocate(h, T, S, depth)
    call test_fixture_end(fx)
  enddo
end subroutine test_isomip_ts_nonlinear

!> The benchmark temperatures are those at which the density at a salinity of 35 ppt is each layer's target
!! density, starting from the temperature of the lightest layer with a varying density, T_LIGHT.  The temperature
!! of the layers above it is the sea surface temperature, which varies across the basin from
!! (T_light + T_bottom)/2 - 0.9 (T_light - T_bottom)/2 cos(pi y / L_y).
subroutine test_benchmark_ts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real, allocatable :: rlay_old(:) ! The previous layer densities [R ~> kg m-3]
  real :: rlay(5) ! The target layer densities [kg m-3]
  real :: rho, sst ! A density [R ~> kg m-3] and the sea surface temperature [degC]
  integer :: k, j, nk_old

  call test_fixture_init(fx, "user_init2_bench_ts", ([character(len=60) :: eos_params, 'BENCHMARK_T_LIGHT = 25.0']))
  call EOS_init(fx%PF, EOS, fx%US)
  ! Densities for T = 29, 27, 25, 23, 21 at a salinity of 35: 1000 - 0.2 T + 28.  The third layer, the lightest one
  ! whose density varies, has a temperature of BENCHMARK_T_LIGHT = 25.
  rlay = [1022.2, 1022.6, 1023.0, 1023.4, 1023.8]
  call set_rlay(fx, rlay, rlay_old)
  nk_old = fx%GV%nk_rho_varies ; fx%GV%nk_rho_varies = 2
  call alloc3(fx%G, fx%GV, T, unset) ; call alloc3(fx%G, fx%GV, S, unset)
  call benchmark_init_temperature_salinity(T, S, fx%G, fx%GV, fx%US, fx%PF, EOS, 0.0, .true.)
  call check(error, untouched(T, fx%G, fx%GV%ke) .and. untouched(S, fx%G, fx%GV%ke), &
             more="benchmark: just_read leaves T and S alone")
  call benchmark_init_temperature_salinity(T, S, fx%G, fx%GV, fx%US, fx%PF, EOS, 0.0, .false.)
  do j=fx%G%jsc,fx%G%jec
    ! The temperature of the lightest layer with varying density (the third) is 25, and the layers below it are
    ! 2 degC colder for each 0.4 kg m-3 of density, which is the temperature derivative of the linear EOS.
    call check_real(error, T(fx%G%isc,j,3)*fx%US%C_to_degC, 25.0, thr=1.0e-9, more="benchmark: T of layer k1 [degC]")
    call check_real(error, T(fx%G%isc,j,4)*fx%US%C_to_degC, 23.0, thr=1.0e-9, more="benchmark: T of layer 4 [degC]")
    call check_real(error, T(fx%G%isc,j,5)*fx%US%C_to_degC, 21.0, thr=1.0e-9, more="benchmark: T of layer 5 [degC]")
    sst = 0.5*(25.0 + 21.0) - 0.9*0.5*(25.0 - 21.0)*cos(pi*(fx%G%geoLatT(fx%G%isc,j) - fx%G%south_lat)/fx%G%len_lat)
    call check_real(error, T(fx%G%isc,j,1)*fx%US%C_to_degC, sst, thr=1.0e-9, &
      more="benchmark: the SST of layer 1 [degC]")
    call check_real(error, T(fx%G%isc+2,j,2)*fx%US%C_to_degC, sst, thr=1.0e-9, &
      more="benchmark: the SST of layer 2 [degC]")
    do k=3,5
      call calculate_density(T(fx%G%isc,j,k), S(fx%G%isc,j,k), 0.0, rho, EOS)
      call check_real(error, rho*fx%US%R_to_kg_m3, rlay(k), thr=1.0e-9, more="benchmark: layer densities [kg m-3]")
      call check_real(error, S(fx%G%isc,j,k)*fx%US%S_to_ppt, 35.0, thr=1.0e-12, more="benchmark: S is S_REF [ppt]")
    enddo
  enddo
  fx%GV%nk_rho_varies = nk_old ; fx%GV%Rlay(:) = rlay_old(:)
  call test_fixture_end(fx)
end subroutine test_benchmark_ts

!> The benchmark interface between layers k - 1 and k is placed where an exponential-plus-linear thermocline profile,
!! 0.9 exp(z / 500 m) + 0.1 (z / H + 1), equals the fraction of the way from the bottom to the surface temperature at
!! which the interface temperature (the mean of those of the two layers) lies.  The root is found by six Newton
!! iterations from z = 0, which is repeated here, and the interface is limited to be below the 50 m mixed layer and
!! at least one Angstrom above the interface below it.  With layer temperatures of 25, 23, 21, 19 and 17 degC and
!! an SST that varies with latitude, the thicknesses are checked, together with the layers adding up to the depth.
subroutine test_benchmark_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real, allocatable :: rlay_old(:) ! The previous layer densities [R ~> kg m-3]
  real :: t0(5), sst, t_int, t_frac ! Layer temperatures and the SST [degC], and a temperature fraction [nondim]
  real :: eta(6) ! The expected interface heights [m]
  real :: want(5) ! The expected thicknesses [m]
  real :: z, err, derr ! The depth of an interface [m], and the error in the profile and its derivative [nondim] [m-1]
  real :: ang ! One Angstrom [m]
  integer :: i, j, k, nk_old, itt, n_clipped ! Indices, the saved nk_rho_varies, and the number of clipped interfaces

  n_clipped = 0
  call test_fixture_init(fx, "user_init2_bench_h", ([character(len=60) :: eos_params, 'BENCHMARK_T_LIGHT = 25.0']))
  call EOS_init(fx%PF, EOS, fx%US)
  ang = fx%GV%Angstrom_Z * fx%US%Z_to_m
  call set_rlay(fx, [1023.0, 1023.4, 1023.8, 1024.2, 1024.6], rlay_old)
  nk_old = fx%GV%nk_rho_varies ; fx%GV%nk_rho_varies = 0
  call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  call benchmark_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, EOS, 0.0, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="benchmark: just_read leaves the thicknesses alone")
  call benchmark_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, EOS, 0.0, .false.)
  ! The layer temperatures are 25, 23, 21, 19 and 17 degC, from the linear equation of state.
  t0 = [25.0, 23.0, 21.0, 19.0, 17.0]
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    sst = 0.5*(t0(1) + t0(5)) - 0.9*0.5*(t0(1) - t0(5))*cos(pi*(fx%G%geoLatT(i,j) - fx%G%south_lat)/fx%G%len_lat)
    eta(6) = -1000.0
    do k=5,2,-1
      t_int = 0.5*(t0(k) + t0(k-1))
      t_frac = (t_int - t0(5)) / (sst - t0(5))
      z = 0.0
      do itt=1,6
        err = 0.9*exp(z/500.0) + 0.1*(z/1000.0 + 1.0) - t_frac
        derr = 0.9/500.0*exp(z/500.0) + 0.1/1000.0
        z = z - err/derr
      enddo
      eta(k) = z
      if (eta(k) > -50.0) then ; eta(k) = -50.0 ; n_clipped = n_clipped + 1 ; endif
      if (eta(k) < eta(k+1) + ang) eta(k) = eta(k+1) + ang
      want(k) = max(eta(k) - eta(k+1), ang)
    enddo
    want(1) = max(-eta(2), ang)
    call check_col(error, h, fx%G, i, j, want, fx%US%Z_to_m, 1.0e-9, "benchmark")
    call check(error, h(i,j,1)*fx%US%Z_to_m >= 50.0 - 1.0e-9, &
      more="benchmark: the top layer is at least the mixed layer")
    call check_real(error, sum(h(i,j,:))*fx%US%Z_to_m, 1000.0, thr=1.0e-9, &
      more="benchmark: the layers fill the column [m]")
  enddo ; enddo
  call check(error, n_clipped > 0, more="benchmark: the mixed layer limit is exercised at the warm interfaces")
  fx%GV%nk_rho_varies = nk_old ; fx%GV%Rlay(:) = rlay_old(:)
  call test_fixture_end(fx)
end subroutine test_benchmark_thickness

!> With the nonlinear WRIGHT_FULL equation of state, a reference pressure of 2e7 Pa, a salinity S_REF of 34 ppt and
!! two layers above the first one whose density varies, the layer densities are those of 27, 25, 22, 14 and 10 degC
!! at that salinity and pressure, so these are the temperatures of the layers, whatever iterations find them.  The
!! temperature of the top two layers is the SST, which goes from the temperature of layer 3 to that of layer 5.
!! The benchmark interfaces are where the thermocline profile with a scale of 300 m reaches the temperatures of the
!! interfaces, found here by bisection, limited to be below the 80 m mixed layer and at least an Angstrom above
!! the interface below.  The columns are 1000, 200, 40 and 0 m deep.
subroutine test_benchmark_nonlinear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real, allocatable :: rlay_old(:) ! The previous layer densities [R ~> kg m-3]
  real :: t_lay(5)   ! The temperatures of the layers [degC]
  real :: sst        ! The sea surface temperature [degC]
  real :: t_frac     ! The fraction of the way from the bottom to the surface temperature [nondim]
  real :: p_ref      ! The reference pressure [R L2 T-2 ~> Pa]
  real :: eta(6)     ! The target interface heights [m]
  real :: col_depth(4) ! The depths of the columns [m]
  real :: ang        ! One Angstrom [m]
  real :: tol        ! The tolerance of the thicknesses, relative to the larger of 1 m and the thickness [nondim]
  integer :: i, j, k, nk_old

  call test_fixture_init(fx, "user_init2_bench_nl", [character(len=60) :: 'EQN_OF_STATE = "WRIGHT_FULL"', &
                         'BENCHMARK_T_LIGHT = 24.0', 'S_REF = 34.0', 'BENCHMARK_ML_DEPTH_IC = 80.0', &
                         'BENCHMARK_THERMOCLINE_SCALE = 300.0'])
  call EOS_init(fx%PF, EOS, fx%US)
  ang = fx%GV%Angstrom_Z * fx%US%Z_to_m
  p_ref = 2.0e7 * fx%US%Pa_to_RL2_T2
  t_lay = [27.0, 25.0, 22.0, 14.0, 10.0]
  call set_rlay(fx, spread(0.0, 1, 5), rlay_old)
  do k=1,5
    call calculate_density(t_lay(k)*fx%US%degC_to_C, 34.0*fx%US%ppt_to_S, p_ref, fx%GV%Rlay(k), EOS)
  enddo
  nk_old = fx%GV%nk_rho_varies ; fx%GV%nk_rho_varies = 2
  call alloc3(fx%G, fx%GV, h, unset) ; call alloc3(fx%G, fx%GV, T, unset) ; call alloc3(fx%G, fx%GV, S, unset)
  call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  col_depth = [1000.0, 200.0, 40.0, 0.0]
  do i=fx%G%isc,fx%G%iec ; depth(i,:) = col_depth(i-fx%G%isc+1)*fx%US%m_to_Z ; enddo

  call benchmark_init_temperature_salinity(T, S, fx%G, fx%GV, fx%US, fx%PF, EOS, p_ref, .false.)
  call benchmark_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, EOS, p_ref, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    sst = 0.5*(t_lay(3) + t_lay(5)) - 0.9*0.5*(t_lay(3) - t_lay(5))*cos(pi*(fx%G%geoLatT(i,j) - fx%G%south_lat) / &
                                                                        fx%G%len_lat)
    call check_col(error, T, fx%G, i, j, [sst, sst, t_lay(3:5)], fx%US%C_to_degC, 1.0e-11, "benchmark WRIGHT_FULL T")
    call check_col(error, S, fx%G, i, j, spread(34.0, 1, 5), fx%US%S_to_ppt, 1.0e-12, "benchmark WRIGHT_FULL S")
    eta(1) = 0.0 ; eta(6) = -1000.0
    do k=5,2,-1
      t_frac = (0.5*(t_lay(k) + t_lay(k-1)) - t_lay(5)) / (sst - t_lay(5))
      eta(k) = min(bench_root(t_frac, 300.0, 1000.0), -80.0)
    enddo
    ! The interfaces of the routine agree with the bisection to 2e-11 m.  In the columns that are 40 and 0 m deep all
    ! interfaces are limited, so the thicknesses are checked more closely, to detect a missing Angstrom.
    tol = 1.0e-10 ; if (i > fx%G%isc+1) tol = 1.0e-12
    call check_col(error, h, fx%G, i, j, stack_layers(eta, col_depth(i-fx%G%isc+1), ang), fx%US%Z_to_m, tol, &
                   "benchmark WRIGHT_FULL thicknesses")
  enddo ; enddo
  fx%GV%nk_rho_varies = nk_old ; fx%GV%Rlay(:) = rlay_old(:)
  call test_fixture_end(fx)
end subroutine test_benchmark_nonlinear

!> The Phillips layers have resting interfaces at depths (5 layers, half-depth stratification at half the depth)
!! of 0, 200, 400, 600, 800 and 1000 m, displaced by a tanh jet of height J: eta_K = eta0_K + J tanh(y / W) for the
!! interior interfaces, so that the thicknesses are 200 - J tanh, 200, 200, 200 and 200 + J tanh.
!! The jet is antisymmetric about the middle of the domain.
subroutine test_phillips_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: jt ! The displacement of the interior interfaces [m]
  integer :: i, j

  call test_fixture_init(fx, "user_init2_phillips", [character(len=60) :: 'JET_WIDTH = 100.0', 'JET_HEIGHT = 100.0'])
  call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  call Phillips_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="Phillips: just_read leaves the thicknesses alone")
  call Phillips_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    ! y is measured from the middle of the domain, which is at lat = 0 for these grid parameters
    jt = 100.0*tanh(fx%G%geoLatT(i,j)/100.0)
    call check_col(error, h, fx%G, i, j, [200.0 - jt, 200.0, 200.0, 200.0, 200.0 + jt], fx%US%Z_to_m, 1.0e-12, &
                   "Phillips")
  enddo ; enddo
  call check_real(error, (h(fx%G%isc,fx%G%jsc,1) + h(fx%G%isc,fx%G%jec,1))*fx%US%Z_to_m, 400.0, thr=1.0e-9, &
                  more="Phillips: the jet is antisymmetric about the middle of the domain [m]")
  call check(error, h(fx%G%isc,fx%G%jec,1) < h(fx%G%isc,fx%G%jsc,1), &
             more="Phillips: the top layer is thinner where the jet displacement is positive")
  call test_fixture_end(fx)
end subroutine test_phillips_thickness

!> With HALF_STRAT_DEPTH = 0.3 the resting Phillips interfaces K = 2 to 1 + nz/2 are at -2 (0.3 D) (K - 1) / nz,
!! and those below are at -D + 2 (0.7 D) (nz + 1 - K) / nz, so -120, -240, -440 and -720 m for D = 1000 m.  A jet
!! with JET_HEIGHT = 800 m and JET_WIDTH = 240 km moves them by 800 tanh(y / 240 km) m, which is +-315 m at
!! y = +-100 km, so that two interfaces would be above the surface in the north and one below the maximum depth in
!! the south.  These are limited to the surface and to the maximum depth.  The interfaces are then moved up from
!! the bottom of columns that are 1000, 600, 300 and 0 m deep so that every layer is at least an Angstrom thick.
!! With REENTRANT_Y the jet is JET_HEIGHT sin(2 pi y / JET_WIDTH) instead.
subroutine test_phillips_thickness_clip(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: eta(6)  ! The target interface heights [m]
  real :: col_depth(4) ! The depths of the columns [m]
  real :: y       ! The distance from the middle of the channel [km]
  real :: ang     ! One Angstrom [m]
  integer :: i, j

  call test_fixture_init(fx, "user_init2_phillips_c", [character(len=60) :: 'JET_WIDTH = 240.0', &
                         'JET_HEIGHT = 800.0', 'HALF_STRAT_DEPTH = 0.3'])
  ang = fx%GV%Angstrom_Z * fx%US%Z_to_m
  call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  col_depth = [1000.0, 600.0, 300.0, 0.0]
  do i=fx%G%isc,fx%G%iec ; depth(i,:) = col_depth(i-fx%G%isc+1)*fx%US%m_to_Z ; enddo
  call Phillips_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    y = fx%G%geoLatT(i,j) - fx%G%south_lat - 0.5*fx%G%len_lat
    eta = [0.0, -120.0, -240.0, -440.0, -720.0, -1000.0]
    eta(2:5) = min(0.0, max(-1000.0, eta(2:5) + 800.0*tanh(y/240.0)))
    call check_col(error, h, fx%G, i, j, stack_layers(eta, col_depth(i-fx%G%isc+1), ang), fx%US%Z_to_m, 1.0e-12, &
                   "Phillips clipped jet")
  enddo ; enddo
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init2_phillips_r", [character(len=60) :: 'JET_WIDTH = 150.0', &
                         'JET_HEIGHT = 100.0', 'REENTRANT_Y = True'])
  depth(:,:) = 1000.0*fx%US%m_to_Z
  call Phillips_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    y = fx%G%geoLatT(i,j) - fx%G%south_lat - 0.5*fx%G%len_lat
    ! With the default HALF_STRAT_DEPTH of 0.5 the resting interfaces are at -200, -400, -600 and -800 m.
    eta = [0.0, -200.0, -400.0, -600.0, -800.0, -1000.0]
    eta(2:5) = eta(2:5) + 100.0*sin(2.0*pi*y/150.0)
    call check_col(error, h, fx%G, i, j, stack_layers(eta, 1000.0, ang), fx%US%Z_to_m, 1.0e-12, &
                   "Phillips reentrant jet")
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_phillips_thickness_clip

!> The Phillips velocity perturbation is proportional to its amplitude and increases with layer number as
!! (k - 1/2) / nz, with the spatial shape given by the formula in the routine.  The jet is tested separately, by
!! test_phillips_jet with two layers and by test_phillips_jet_5layers (#51) in collect_known_bug_tests.
subroutine test_phillips_velocity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: grid_copy ! The copy of the shared grids
  real, allocatable :: u(:,:,:), v(:,:,:) ! Velocities [L T-1 ~> m s-1]
  real, allocatable :: u2(:,:,:) ! Velocities with twice the amplitude [L T-1 ~> m s-1]
  real :: x2, y2, want ! Normalized positions relative to the domain center [nondim] and the expected velocity [m s-1]
  integer :: i, j, k, m

  ! The height of the jet is zero, so that only the perturbation is tested, whether or not the jet is added (#51).
  ! The jet is divided by the Coriolis parameter, which is zero on the shared grid, so that is set to 1e-4 s-1.
  call test_fixture_init(fx, "user_init2_phillips_v", [character(len=60) :: 'JET_WIDTH = 100.0', &
                         'JET_HEIGHT = 0.0', 'VELOCITY_IC_PERTURB_AMP = 0.002'])
  call save_shared_grid(fx, grid_copy)
  call set_test_fplane(fx, 1.0e-4 * fx%US%T_to_s)
  allocate(u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, fx%GV%ke), source=unset)
  allocate(u2(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, fx%GV%ke), source=unset)
  allocate(v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, fx%GV%ke), source=unset)
  call Phillips_initialize_velocity(u, v, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, all(u == unset) .and. all(v == unset), more="Phillips: just_read leaves the velocities alone")
  call Phillips_initialize_velocity(u, v, fx%G, fx%GV, fx%US, fx%PF, .false.)
  call check(error, all(v(fx%G%isc:fx%G%iec,fx%G%JscB:fx%G%JecB,:) == 0.0), more="Phillips: v is zero")
  ! All of the u-points from the western to the eastern edge of the domain are checked.
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do I=fx%G%isc-1,fx%G%iec
    if (I == fx%G%isc-1) then
      ! The domain is periodic in x, so its western edge is also its eastern edge, where x2 = 1/2.
      x2 = 0.5
    else
      x2 = (fx%G%geoLonCu(I,j) - fx%G%west_lon - 0.5*fx%G%len_lon) / fx%G%len_lon
    endif
    y2 = (fx%G%geoLatCu(I,j) - fx%G%south_lat - 0.5*fx%G%len_lat) / fx%G%len_lat
    want = 0.002*((real(k)-0.5)/5.0)*(0.5 - abs(2.0*x2) + 0.1*abs(cos(10.0*pi*x2)) - abs(sin(5.0*pi*y2)))
    do m=1,10
      want = want + 0.2*0.002*((real(k)-0.5)/5.0)*cos(2.0*m*pi*x2 + 2.0*m)*cos(6.0*pi*y2)
    enddo
    call check_real(error, u(I,j,k)*fx%US%L_T_to_m_s, want, thr=1.0e-12, more="Phillips: u perturbation [m s-1]")
  enddo ; enddo ; enddo
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init2_phillips_v2", [character(len=60) :: 'JET_WIDTH = 100.0', &
                         'JET_HEIGHT = 0.0', 'VELOCITY_IC_PERTURB_AMP = 0.004'])
  call Phillips_initialize_velocity(u2, v, fx%G, fx%GV, fx%US, fx%PF, .false.)
  call check_real(error, maxval(abs(u2(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,:))) * fx%US%L_T_to_m_s, &
                  2.0*maxval(abs(u(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,:))) * fx%US%L_T_to_m_s, thr=1.0e-12, &
                  more="Phillips: the velocity is proportional to the amplitude [m s-1]")
  call restore_shared_grid(fx, grid_copy)
  call test_fixture_end(fx)
end subroutine test_phillips_velocity

!> Set up a two-layer Phillips jet test: the vertical grid has two layers with a reduced gravity of 0.01 m s-2 at
!! the interface between them (or five layers with this reduced gravity at all interfaces), and the Coriolis
!! parameter is 1e-4 s-1 everywhere.  The grids are restored by end_phillips_jet.
subroutine start_phillips_jet(fx, grid_copy, name, params, nz, u, v)
  type(test_fixture_type), intent(inout) :: fx        !< The model setup
  type(shared_grid_copy),  intent(inout) :: grid_copy !< The copy of the shared grids
  character(len=*),        intent(in)    :: name      !< The name of the test
  character(len=*),        intent(in)    :: params(:) !< The parameters of the test
  integer,                 intent(in)    :: nz        !< The number of layers
  real, allocatable,       intent(out)   :: u(:,:,:)  !< The zonal velocity [L T-1 ~> m s-1]
  real, allocatable,       intent(out)   :: v(:,:,:)  !< The meridional velocity [L T-1 ~> m s-1]

  call test_fixture_init(fx, name, params)
  call save_shared_grid(fx, grid_copy)
  fx%GV%ke = nz
  fx%GV%g_prime(2:nz) = 0.01 * fx%US%m_s_to_L_T**2 * fx%US%Z_to_m
  call set_test_fplane(fx, 1.0e-4 * fx%US%T_to_s)
  allocate(u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, nz), source=unset)
  allocate(v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nz), source=unset)
end subroutine start_phillips_jet

!> Check the Phillips jet: the velocity of layer k is the sum over the interfaces below it of g' / f times the
!! slope of the interface, which is the same at every interface here, and the bottom layer and v are at rest.
subroutine check_phillips_jet(error, fx, u, v, slope, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx     !< The model setup
  real,                    intent(in) :: u(fx%G%IsdB:,fx%G%jsd:,:) !< The zonal velocity [L T-1 ~> m s-1]
  real,                    intent(in) :: v(fx%G%isd:,fx%G%JsdB:,:) !< The meridional velocity [L T-1 ~> m s-1]
  procedure(tanh_slope)               :: slope  !< The slope of the interfaces as a function of the distance from
                                                !! the middle of the channel in km [nondim]
  character(len=*),        intent(in) :: label  !< The name of the test case, for failure messages
  real :: y      ! The distance from the middle of the channel [km]
  real :: want   ! The expected velocity [m s-1]
  integer :: I, j, k, nz

  nz = size(u, 3)
  call check(error, all(v(fx%G%isc:fx%G%iec,fx%G%JscB:fx%G%JecB,:) == 0.0), more=trim(label)//": v is zero")
  do k=1,nz ; do j=fx%G%jsc,fx%G%jec ; do I=fx%G%isc-1,fx%G%iec
    y = fx%G%geoLatCu(I,j) - fx%G%south_lat - 0.5*fx%G%len_lat
    ! The thermal wind balance across an interface is f (u_above - u_below) = g' d eta / dy, here with
    ! g' / f = 0.01 m s-2 / 1e-4 s-1 = 100 m s-1.
    want = real(nz - k) * (100.0 * slope(y))
    call check_real(error, u(I,j,k)*fx%US%L_T_to_m_s, want, thr=1.0e-12*max(1.0, abs(want)), &
                    more=trim(label)//": u in layer "//char(48+k)//" [m s-1]")
  enddo ; enddo ; enddo
end subroutine check_phillips_jet

!> The slope of interfaces that are displaced by 100 tanh(y / 150 km) m, as a function of y in km [nondim]
real function tanh_slope(y)
  real, intent(in) :: y !< The distance from the middle of the channel [km]

  tanh_slope = (100.0 / 150.0e3) / cosh(y / 150.0)**2
end function tanh_slope

!> The slope of interfaces that are displaced by 100 sin(2 pi y / 150 km) m, as a function of y in km [nondim]
real function sin_slope(y)
  real, intent(in) :: y !< The distance from the middle of the channel [km]

  sin_slope = (2.0 * pi * 100.0 / 150.0e3) * cos(2.0 * pi * y / 150.0)
end function sin_slope

!> With two layers the Phillips jet of the thicknesses, an interface displaced by JET_HEIGHT tanh(y / JET_WIDTH), is
!! in geostrophic balance with the velocity of the upper layer, with the bottom layer at rest, for both
!! PHILLIPS_ANSWER_DATE settings.  The perturbation of the velocity is turned off.
subroutine test_phillips_jet(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: grid_copy ! The copy of the shared grids
  real, allocatable :: u(:,:,:), v(:,:,:) ! Velocities [L T-1 ~> m s-1]
  integer :: n
  character(len=60) :: date_param ! The parameter line for the answer date

  do n=1,2
    date_param = 'PHILLIPS_ANSWER_DATE = 20181231'
    if (n == 2) date_param = 'PHILLIPS_ANSWER_DATE = 20250101'
    call start_phillips_jet(fx, grid_copy, "user_init2_phillips_jet", [character(len=60) :: 'JET_WIDTH = 150.0', &
                            'JET_HEIGHT = 100.0', 'VELOCITY_IC_PERTURB_AMP = 0.0', date_param], 2, u, v)
    call Phillips_initialize_velocity(u, v, fx%G, fx%GV, fx%US, fx%PF, .false.)
    call check_phillips_jet(error, fx, u, v, tanh_slope, "Phillips two-layer jet, "//trim(date_param))
    call restore_shared_grid(fx, grid_copy)
    call test_fixture_end(fx)
  enddo
end subroutine test_phillips_jet

!> With five layers the Phillips jet, with all interfaces displaced by JET_HEIGHT tanh(y / JET_WIDTH), is in
!! geostrophic balance, with the bottom layer at rest.  This fails because the loop over layers that adds the jet
!! never runs with more than two layers (#51).
subroutine test_phillips_jet_5layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: grid_copy ! The copy of the shared grids
  real, allocatable :: u(:,:,:), v(:,:,:) ! Velocities [L T-1 ~> m s-1]
  integer :: n
  character(len=60) :: date_param ! The parameter line for the answer date

  do n=1,2
    date_param = 'PHILLIPS_ANSWER_DATE = 20181231'
    if (n == 2) date_param = 'PHILLIPS_ANSWER_DATE = 20250101'
    call start_phillips_jet(fx, grid_copy, "user_init2_phillips_j5", [character(len=60) :: 'JET_WIDTH = 150.0', &
                            'JET_HEIGHT = 100.0', 'VELOCITY_IC_PERTURB_AMP = 0.0', date_param], 5, u, v)
    call Phillips_initialize_velocity(u, v, fx%G, fx%GV, fx%US, fx%PF, .false.)
    call check_phillips_jet(error, fx, u, v, tanh_slope, "#51 Phillips five-layer jet, "//trim(date_param))
    call restore_shared_grid(fx, grid_copy)
    call test_fixture_end(fx)
  enddo
end subroutine test_phillips_jet_5layers

!> With REENTRANT_Y and two layers the Phillips interface is displaced by JET_HEIGHT sin(2 pi y / JET_WIDTH), and
!! the jet should be in geostrophic balance with it, as it is without REENTRANT_Y.  This fails because the jet
!! with REENTRANT_Y is the slope of the interface without the factor g' / f and without the 2 pi of the derivative
!! (#436).
subroutine test_phillips_jet_reentrant(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: grid_copy ! The copy of the shared grids
  real, allocatable :: u(:,:,:), v(:,:,:) ! Velocities [L T-1 ~> m s-1]
  integer :: n
  character(len=60) :: date_param ! The parameter line for the answer date

  do n=1,2
    date_param = 'PHILLIPS_ANSWER_DATE = 20181231'
    if (n == 2) date_param = 'PHILLIPS_ANSWER_DATE = 20250101'
    call start_phillips_jet(fx, grid_copy, "user_init2_phillips_jr", [character(len=60) :: 'JET_WIDTH = 150.0', &
                            'JET_HEIGHT = 100.0', 'VELOCITY_IC_PERTURB_AMP = 0.0', 'REENTRANT_Y = True', date_param], &
                            2, u, v)
    call Phillips_initialize_velocity(u, v, fx%G, fx%GV, fx%US, fx%PF, .false.)
    call check_phillips_jet(error, fx, u, v, sin_slope, &
                            "#436 Phillips reentrant jet, "//trim(date_param))
    call restore_shared_grid(fx, grid_copy)
    call test_fixture_end(fx)
  enddo
end subroutine test_phillips_jet_reentrant

!> The Neverworld layers have the thicknesses of INIT_THICKNESS_PROFILE in a column as deep as the profile, so that
!! the interface depths are the cumulative sum of it.  In a shallower column the layers are filled from the bottom
!! up: each layer extends from the actual interface below it to its nominal upper interface, but is at least one
!! Angstrom thick, and layer 1 takes whatever remains.
subroutine test_neverworld_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: ang ! One Angstrom [m]
  integer :: j

  call test_fixture_init(fx, "user_init2_never", [character(len=60) :: &
                         'INIT_THICKNESS_PROFILE = 100.0, 200.0, 300.0, 200.0, 200.0'])
  ang = fx%GV%Angstrom_Z * fx%US%Z_to_m
  call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  depth(fx%G%isc+1,:) = 500.0*fx%US%m_to_Z ; depth(fx%G%isc+2,:) = 750.0*fx%US%m_to_Z
  call Neverworld_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, 0.0)
  do j=fx%G%jsc,fx%G%jec
    call check_col(error, h, fx%G, fx%G%isc, j, [100.0, 200.0, 300.0, 200.0, 200.0], fx%US%Z_to_m, 1.0e-12, &
                   "Neverworld")
    ! The nominal interfaces are at 0, 100, 300, 600, 800 and 1000 m.  At 500 m the bottom two layers, whose nominal
    ! tops are at 800 and 600 m, are below the sea floor and have an Angstrom each, layer 3 goes from there to
    ! 300 m, and layers 2 and 1 have their nominal thicknesses.
    call check_col(error, h, fx%G, fx%G%isc+1, j, [100.0, 200.0, 200.0 - 2.0*ang, ang, ang], fx%US%Z_to_m, 1.0e-12, &
                   "Neverworld 500 m deep")
    ! At 750 m only the bottom layer, whose nominal top is at 800 m, is below the sea floor.
    call check_col(error, h, fx%G, fx%G%isc+2, j, [100.0, 200.0, 300.0, 150.0 - ang, ang], fx%US%Z_to_m, 1.0e-12, &
                   "Neverworld 750 m deep")
  enddo
  call test_fixture_end(fx)
end subroutine test_neverworld_thickness

!> The Neverworld perturbation adds NL_THICKNESS_PERT_AMP times the height of the nominal top of each layer above
!! the nominal bottom times s = spike(r1, 0.15) - spike(r2, 0.15), where r1 and r2 are the normalized distances
!! from (0.7, 0.2) and (0.3, 0.25) and spike(r, w) = 1 - sin(pi min(r / w, 1/2)).  In a column as deep as the
!! profile, layers 2 to nz are then (1 + 0.1 s) times their nominal thicknesses, and layer 1 takes the rest.  On the
!! grid of the drivers no cell center is within 0.075 of either spike, so the western edge is moved to -230 km, which
!! puts the cell at (0.7, 1/6) within the first spike, and then to -270 km with the southern edge at -165 km, which
!! puts the cell at (0.3, 0.2167) within the second.
subroutine test_neverworld_perturbation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: grid_copy ! The copy of the shared grids
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: profile(5) ! The nominal thicknesses [m]
  real :: x, y   ! The position normalized by the size of the domain [nondim]
  real :: s_pert ! The shape of the perturbation [nondim]
  real :: s_max  ! The largest magnitude of the shape of the perturbation [nondim]
  integer :: i, j, n

  profile = [100.0, 200.0, 300.0, 200.0, 200.0]
  do n=1,2
    call test_fixture_init(fx, "user_init2_never_p", [character(len=60) :: &
                           'INIT_THICKNESS_PROFILE = 100.0, 200.0, 300.0, 200.0, 200.0', 'NL_THICKNESS_PERT_AMP = 0.1'])
    call save_shared_grid(fx, grid_copy)
    if (n == 1) then
      fx%G%west_lon = -230.0
    else
      fx%G%west_lon = -270.0 ; fx%G%south_lat = -165.0
    endif
    call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
    call Neverworld_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, 0.0)
    s_max = 0.0
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      x = (fx%G%geoLonT(i,j) - fx%G%west_lon) / fx%G%len_lon
      y = (fx%G%geoLatT(i,j) - fx%G%south_lat) / fx%G%len_lat
      s_pert = nw_spike(sqrt((x - 0.7)**2 + (y - 0.2)**2), 0.15) - nw_spike(sqrt((x - 0.3)**2 + (y - 0.25)**2), 0.15)
      s_max = max(s_max, abs(s_pert))
      call check_col(error, h, fx%G, i, j, [100.0 - 0.1*s_pert*900.0, (1.0 + 0.1*s_pert)*profile(2:5)], &
                     fx%US%Z_to_m, 1.0e-12, "Neverworld perturbation")
    enddo ; enddo
    ! The spike that the cell is in is 1 - sin(2 pi / 9) = 0.357 there.
    call check(error, s_max > 0.35, more="Neverworld perturbation: a cell is within a spike")
    call restore_shared_grid(fx, grid_copy)
    call test_fixture_end(fx)
  enddo
end subroutine test_neverworld_perturbation

!> The Neverworld noise multiplies each nominal thickness, from the actual interface below the layer to its nominal
!! top, by 1 + NL_THICKNESS_NOISE_AMP (2 r - 1), where r is a number from the random number stream of FMS that is
!! seeded with int(4096 (x + y + 1)) at the normalized position (x, y) of the column.  Layer nz, the first one to be
!! perturbed, gets the first number of the stream, so it is checked exactly.  The layers above it are checked to be
!! within the amplitude of the noise of their nominal thicknesses, as whether they should have the same noise as
!! layer nz, as they do, is a question (#437).  Layer 1 takes whatever remains.
subroutine test_neverworld_noise(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(randomNumberStream) :: rns ! The random number stream of a column
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: e0(6)    ! The nominal interface heights [m]
  real :: x, y     ! The position normalized by the size of the domain [nondim]
  real :: r_num    ! A random number between 0 and 1 [nondim]
  real :: noise    ! The relative noise of a layer [nondim]
  real :: e_below  ! The height of the interface below a layer [m]
  integer :: i, j, k

  call test_fixture_init(fx, "user_init2_never_n", [character(len=60) :: &
                         'INIT_THICKNESS_PROFILE = 100.0, 200.0, 300.0, 200.0, 200.0', 'NL_THICKNESS_NOISE_AMP = 0.05'])
  call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  call Neverworld_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, 0.0)
  e0 = [0.0, -100.0, -300.0, -600.0, -800.0, -1000.0]
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    x = (fx%G%geoLonT(i,j) - fx%G%west_lon) / fx%G%len_lon
    y = (fx%G%geoLatT(i,j) - fx%G%south_lat) / fx%G%len_lat
    rns = initializeRandomNumberStream(int(4096.0*(x + (y + 1.0))))
    call getRandomNumbers(rns, r_num)
    call check_real(error, h(i,j,5)*fx%US%Z_to_m, 200.0*(1.0 + 0.05*(2.0*r_num - 1.0)), thr=1.0e-12*200.0, &
                    more="Neverworld noise: the bottom layer [m]")
    e_below = -1000.0 + h(i,j,5)*fx%US%Z_to_m
    do k=4,2,-1
      noise = h(i,j,k)*fx%US%Z_to_m / (e0(k) - e_below) - 1.0
      call check(error, abs(noise) <= 0.05*(1.0 + 1.0e-12), &
                 more="Neverworld noise: layer "//char(48+k)//" is within the amplitude of its nominal thickness")
      e_below = e_below + h(i,j,k)*fx%US%Z_to_m
    enddo
    call check_real(error, h(i,j,1)*fx%US%Z_to_m, -e_below, thr=1.0e-12*100.0, &
                    more="Neverworld noise: the top layer takes the rest [m]")
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_neverworld_noise

!> Check the interior interfaces (2 to nz) of a lock exchange column with a thermocline: they are evenly spaced,
!! centered on a given height, and span more than zero and at most THERMOCLINE_THICKNESS.  They span (nz - 2) / nz
!! of it, 120 m of 200 m here, and whether THERMOCLINE_THICKNESS is meant to be their full span is a question
!! (#438), so their exact spacing is not checked.
subroutine check_lock_thermocline(error, h, G, i, j, center, thickness, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(ocean_grid_type),    intent(in) :: G         !< The grid
  real, dimension(G%isd:G%ied,G%jsd:G%jed,5), &
                            intent(in) :: h         !< The layer thicknesses, here in [m]
  integer,                  intent(in) :: i         !< The i-index of the column
  integer,                  intent(in) :: j         !< The j-index of the column
  real,                     intent(in) :: center    !< The expected height of the middle of the thermocline [m]
  real,                     intent(in) :: thickness !< THERMOCLINE_THICKNESS [m]
  character(len=*),         intent(in) :: label     !< The name of the test case, for failure messages

  call check_real(error, h(i,j,3), h(i,j,2), thr=1.0e-12*thickness, more=trim(label)//": even spacing (3 vs 2) [m]")
  call check_real(error, h(i,j,4), h(i,j,2), thr=1.0e-12*thickness, more=trim(label)//": even spacing (4 vs 2) [m]")
  ! The middle of the thermocline is halfway between interfaces 2 and 5, at -(h1 + 1.5 h2).
  call check_real(error, -(h(i,j,1) + 1.5*h(i,j,2)), center, thr=1.0e-12*1000.0, &
                  more=trim(label)//": the middle of the thermocline [m]")
  call check_real(error, (h(i,j,1) + 3.0*h(i,j,2)) + h(i,j,5), 1000.0, thr=1.0e-12*1000.0, &
                  more=trim(label)//": the layers fill the column [m]")
  call check(error, (h(i,j,2) > 0.0) .and. (3.0*h(i,j,2) <= thickness*(1.0 + 1.0e-12)), &
             more=trim(label)//": the thermocline spans more than zero and at most THERMOCLINE_THICKNESS")
end subroutine check_lock_thermocline

!> The lock exchange has its interfaces displaced by half of FRONT_DISPLACEMENT at either side of the middle of
!! the domain, up on the west (so that the upper layer is thinner there...), with a thermocline of the given
!! thickness stretched about the middle of the column.  With a thermocline of zero thickness the interfaces are all at
!! the same depth, and the layers in between vanish to the Angstrom.
subroutine test_lock_exchange(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real :: ang ! One Angstrom [m]
  integer :: j

  call test_fixture_init(fx, "user_init2_lock", [character(len=60) :: 'FRONT_DISPLACEMENT = 100.0'])
  ang = fx%GV%Angstrom_Z * fx%US%Z_to_m
  call alloc3(fx%G, fx%GV, h, unset)
  call lock_exchange_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="lock exchange: just_read leaves the thicknesses alone")
  call lock_exchange_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec
    ! The tolerance is 5e-14 of the thickness (at most 3e-11 m), below an Angstrom, so that a missing Angstrom
    ! is detected.
    ! West: the interfaces are 50 m above the middle, at -450 m, with the three upper-middle interfaces at that depth
    call check_col(error, h, fx%G, fx%G%isc, j, [450.0 - 3.0*ang, ang, ang, ang, 550.0], fx%US%Z_to_m, 5.0e-14, &
                   "lock exchange west")
    call check_col(error, h, fx%G, fx%G%iec, j, [550.0 - 3.0*ang, ang, ang, ang, 450.0], fx%US%Z_to_m, 5.0e-14, &
                   "lock exchange east")
  enddo
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init2_lock2", [character(len=60) :: 'FRONT_DISPLACEMENT = 100.0', &
                         'THERMOCLINE_THICKNESS = 200.0'])
  call lock_exchange_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  ! The thermocline is centered 50 m above the middle of the column in the west and 50 m below it in the east.
  call check_lock_thermocline(error, h*fx%US%Z_to_m, fx%G, fx%G%isc, fx%G%jsc, -450.0, 200.0, &
                              "lock exchange west thermocline")
  call check_lock_thermocline(error, h*fx%US%Z_to_m, fx%G, fx%G%iec, fx%G%jsc, -550.0, 200.0, &
                              "lock exchange east thermocline")
  call test_fixture_end(fx)
end subroutine test_lock_exchange

!> With the western edge moved to -250 km, the columns are 100, 200, 300 and 400 km from it, so the second one is
!! at the middle of the 400 km wide domain, where the interfaces are not displaced, and the thermocline of 200 m
!! is centered at -500 m.  A FRONT_DISPLACEMENT of 2500 m, more than the depth, would put the interfaces 1250 m
!! above the surface in the west and 1250 m below the bottom in the east, so they are limited to an Angstrom apart
!! below the surface or above the bottom.
subroutine test_lock_exchange_center(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: grid_copy ! The copy of the shared grids
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real :: ang ! One Angstrom [m]
  integer :: j

  call test_fixture_init(fx, "user_init2_lock3", [character(len=60) :: 'FRONT_DISPLACEMENT = 2500.0', &
                         'THERMOCLINE_THICKNESS = 200.0'])
  call save_shared_grid(fx, grid_copy)
  fx%G%west_lon = -250.0
  ang = fx%GV%Angstrom_Z * fx%US%Z_to_m
  call alloc3(fx%G, fx%GV, h, unset)
  call lock_exchange_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec
    ! The tolerance of 1e-12 m in the Angstrom-thick layers is a hundredth of an Angstrom.
    call check_col(error, h, fx%G, fx%G%isc, j, [ang, ang, ang, ang, 1000.0 - 4.0*ang], fx%US%Z_to_m, 1.0e-12, &
                   "lock exchange west, interfaces limited by the surface")
    call check_lock_thermocline(error, h*fx%US%Z_to_m, fx%G, fx%G%isc+1, j, -500.0, 200.0, "lock exchange center")
    call check_col(error, h, fx%G, fx%G%isc+2, j, [1000.0 - 4.0*ang, ang, ang, ang, ang], fx%US%Z_to_m, 1.0e-12, &
                   "lock exchange east, interfaces limited by the bottom")
    call check_col(error, h, fx%G, fx%G%iec, j, [1000.0 - 4.0*ang, ang, ang, ang, ang], fx%US%Z_to_m, 1.0e-12, &
                   "lock exchange far east, interfaces limited by the bottom")
  enddo
  call restore_shared_grid(fx, grid_copy)
  call test_fixture_end(fx)
end subroutine test_lock_exchange_center

!> The external gravity wave test has an SSH anomaly shaped as a cosine bell of height SSH_ANOMALY_HEIGHT and
!! half-width SSH_ANOMALY_WIDTH about the center of the domain, and the interior interfaces are stretched uniformly
!! so that all the layers have a thickness of (H + eta) / nz.
subroutine test_external_gwave(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real :: xn, eta1 ! The normalized distance from the center [nondim] and the SSH anomaly [m]
  integer :: i, j

  call test_fixture_init(fx, "user_init2_gwave", [character(len=60) :: 'SSH_ANOMALY_HEIGHT = 2.0', &
                         'SSH_ANOMALY_WIDTH = 300.0'])
  call alloc3(fx%G, fx%GV, h, unset)
  call external_gwave_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="external gwave: just_read leaves the thicknesses alone")
  call external_gwave_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    xn = min(1.0, abs((fx%G%geoLonT(i,j) - fx%G%west_lon - 0.5*fx%G%len_lon)/300.0))
    eta1 = 2.0*0.5*(1.0 + cos(pi*xn))
    call check_col(error, h, fx%G, i, j, spread((1000.0 + eta1)/5.0, 1, 5), fx%US%Z_to_m, 1.0e-12, "external gwave")
  enddo ; enddo
  ! At x = -150 and 150 km the distance from the center is 150 km, half of the width, and the cosine is zero,
  ! so the SSH is half of the height: 1 m.
  call check_real(error, sum(h(fx%G%isc,fx%G%jsc,:))*fx%US%Z_to_m, 1001.0, thr=1.0e-9, &
                  more="external gwave: the SSH is half of the height at a distance of half of the width [m]")
  call test_fixture_end(fx)
end subroutine test_external_gwave

!> With the western edge moved to -250 km, the center of the domain is at x = -50 km, and the cosine bell of the
!! external gravity wave, with a height of 3 m and a half-width of 120 km, is 3 m high in the second column, 1.5 (1
!! + cos(5 pi / 6)) m in the first and third, which are 100 km away, and zero in the fourth, which is 200 km away,
!! beyond the half-width.
subroutine test_external_gwave_edge(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: grid_copy ! The copy of the shared grids
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real :: ssh(4) ! The SSH anomalies of the columns [m]
  integer :: i, j

  call test_fixture_init(fx, "user_init2_gwave2", [character(len=60) :: 'SSH_ANOMALY_HEIGHT = 3.0', &
                         'SSH_ANOMALY_WIDTH = 120.0'])
  call save_shared_grid(fx, grid_copy)
  fx%G%west_lon = -250.0
  call alloc3(fx%G, fx%GV, h, unset)
  call external_gwave_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  ssh = [1.5*(1.0 + cos(5.0*pi/6.0)), 3.0, 1.5*(1.0 + cos(5.0*pi/6.0)), 0.0]
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_col(error, h, fx%G, i, j, spread((1000.0 + ssh(i-fx%G%isc+1))/5.0, 1, 5), fx%US%Z_to_m, 1.0e-12, &
                   "external gwave with a moved center")
  enddo ; enddo
  call restore_shared_grid(fx, grid_copy)
  call test_fixture_end(fx)
end subroutine test_external_gwave_edge

end module MOM_user_init2_tests
