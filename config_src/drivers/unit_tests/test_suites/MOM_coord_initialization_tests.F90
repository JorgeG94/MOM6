! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the initialization of the layer densities and reduced gravities of the vertical grid, in
!! MOM_coord_initialization, with each of the COORD_CONFIG options that set them.
!!
!! The vertical grid has 5 layers.  The equation of state is linear, rho = 1000 - 0.2 T + 0.8 S [kg m-3], so that the
!! layer densities that follow from a temperature and a salinity are worked out by hand, except in one test that uses
!! a nonlinear equation of state at a nonzero reference pressure.  The reduced gravity across an interface is derived
!! from the densities of the layers above and below it, with a form that depends on the Boussinesq approximation:
!! the Boussinesq form is used with the Boussinesq or semi-Boussinesq equations and the non-Boussinesq form only with
!! the fully non-Boussinesq equations.  The Boussinesq, semi-Boussinesq and non-Boussinesq drivers of this suite use
!! each of these in turn.
module MOM_coord_initialization_tests

use MOM_coord_initialization, only : MOM_initialize_coord
use MOM_EOS, only : EOS_type, EOS_init, calculate_density
use MOM_init_test_files, only : write_profile_file
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real, remove_files
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

character(len=60), parameter :: eos_params(4) = [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8'] !< The parameters of the linear equation of state
real, parameter :: test_max_depth = 2345.0 !< The maximum depth that is passed to MOM_initialize_coord, which differs
                                           !! from that of the shared grid [m]
real, parameter :: p_ref_nonlin = 2.0e7    !< The reference pressure in the test of the nonlinear equation of state,
                                           !! which is that of about 2000 m of water [Pa]

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("layer densities from a reduced gravity across the interfaces", test_gprime), &
    new_unittest("layer densities from a range of densities", test_layer_ref), &
    new_unittest("layer densities that are linear in the interface index", test_linear), &
    new_unittest("layer densities from a reference temperature and salinity", test_ts_ref), &
    new_unittest("layer densities from a range of temperature and salinity", test_ts_range), &
    new_unittest("layer densities from profiles of temperature and salinity in a file", test_ts_profile), &
    new_unittest("layer densities from a file", test_file), &
    new_unittest("layer densities of the buoyancy-forced basin", test_BFB), &
    new_unittest("layer densities of the ALE configuration are the lightest density", test_none), &
    new_unittest("layer densities at the reference pressure with a nonlinear equation of state", test_nonlinear_eos) ]
end subroutine collect_tests

!> Set the layer densities and reduced gravities of the vertical grid of a fixture with the COORD_CONFIG option that
!! its parameters select, and its maximum depth to test_max_depth.  The vertical grid was saved before this by the
!! caller.  Every field of the vertical grid that MOM_initialize_coord sets is first given a value that no setting
!! gives it (a density and reduced gravity of -1 and a negative depth), so that a setting that leaves one of them
!! unset fails the checks, rather than passing with a value left there by the shared grid.
subroutine init_coord(fx, EOS, P_ref)
  type(test_fixture_type), intent(inout) :: fx  !< The fixture, whose vertical grid is changed
  type(EOS_type), target,  intent(inout) :: EOS !< The equation of state
  real,          optional, intent(in)    :: P_ref !< The coordinate reference pressure, 0 by default [Pa]
  ! Local variables
  type(thermo_var_ptrs) :: tv ! The thermodynamic variables, of which only the equation of state and the
                              ! reference pressure are used

  call EOS_init(fx%PF, EOS, fx%US)
  tv%eqn_of_state => EOS
  tv%P_Ref = 0.0 ; if (present(P_ref)) tv%P_Ref = P_ref * fx%US%Pa_to_RL2_T2
  fx%GV%Rlay(:) = -1.0 * fx%US%kg_m3_to_R
  fx%GV%g_prime(:) = -1.0 * (fx%US%m_s_to_L_T**2 * fx%US%Z_to_m)
  fx%GV%sLayer(:) = -1.0
  fx%GV%max_depth = -1.0 * fx%US%m_to_Z
  call MOM_initialize_coord(fx%GV, fx%US, fx%PF, tv, test_max_depth * fx%US%m_to_Z)
end subroutine init_coord

!> The reduced gravity across the interfaces that follows from the layer densities, in m s-2.  In the Boussinesq and
!! semi-Boussinesq equations it is g (rho(k) - rho(k-1)) / rho_0, and in the fully non-Boussinesq equations it is
!! g (rho(k) - rho(k-1)) over the mean of the two densities.
real function gp_from_rho(fx, rlay, k)
  type(test_fixture_type), intent(in) :: fx !< The fixture
  real,                    intent(in) :: rlay(:) !< The layer densities [kg m-3]
  integer,                 intent(in) :: k  !< The interface, between layers k-1 and k
  real :: g ! The gravitational acceleration [m s-2]
  real :: rho0 ! The reference density [kg m-3]

  g = fx%GV%g_Earth * (fx%US%L_T_to_m_s**2 * fx%US%m_to_Z)
  rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  if (fx%GV%Boussinesq .or. fx%GV%semi_Boussinesq) then
    gp_from_rho = g * (rlay(k) - rlay(k-1)) / rho0
  else
    gp_from_rho = g * (rlay(k) - rlay(k-1)) / (0.5 * (rlay(k) + rlay(k-1)))
  endif
end function gp_from_rho

!> Check the layer densities of the vertical grid of a fixture, the reduced gravities across its interfaces, the
!! layer coordinate of its diagnostic axes and its maximum depth.  The reduced gravity at the surface is the
!! free-surface value, and the one below the bottom is ten times the gravitational acceleration.
subroutine check_coord(error, fx, rlay, gfs, label, gp_note)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type), intent(in) :: fx   !< The fixture
  real,                    intent(in) :: rlay(:) !< The expected layer densities [kg m-3]
  real,                    intent(in) :: gfs  !< The expected reduced gravity at the free surface [m s-2]
  character(len=*),        intent(in) :: label !< A description of the case
  character(len=*), optional, intent(in) :: gp_note !< A note added to the end of the failure messages of the
                                              !! reduced gravities of the interior interfaces
  ! Local variables
  real :: g ! The gravitational acceleration [m s-2]
  character(len=:), allocatable :: note ! The note for the interior reduced gravities
  integer :: k

  note = "" ; if (present(gp_note)) note = gp_note
  g = fx%GV%g_Earth * (fx%US%L_T_to_m_s**2 * fx%US%m_to_Z)
  do k=1,size(rlay)
    call check_real(error, fx%GV%Rlay(k)*fx%US%R_to_kg_m3, rlay(k), rel=.true., thr=1.0e-12, &
                    more=label//": the density of layer "//digit(k)//" [kg m-3]")
    call check_real(error, fx%GV%sLayer(k), rlay(k), rel=.true., thr=1.0e-12, &
                    more=label//": the coordinate of layer "//digit(k)//" on the diagnostic axes [kg m-3]")
  enddo
  call check_real(error, fx%GV%g_prime(1)*(fx%US%L_T_to_m_s**2 * fx%US%m_to_Z), gfs, rel=.true., thr=1.0e-12, &
                  more=label//": the reduced gravity at the free surface [m s-2]")
  do k=2,size(rlay)
    call check_real(error, fx%GV%g_prime(k)*(fx%US%L_T_to_m_s**2 * fx%US%m_to_Z), gp_from_rho(fx, rlay, k), &
                    rel=.true., thr=1.0e-12, &
                    more=label//": the reduced gravity above layer "//digit(k)//" [m s-2]"//note)
  enddo
  call check_real(error, fx%GV%g_prime(size(rlay)+1)*(fx%US%L_T_to_m_s**2 * fx%US%m_to_Z), 10.0*g, rel=.true., &
                  thr=1.0e-12, more=label//": the reduced gravity below the bottom [m s-2]")
  call check_real(error, fx%GV%max_depth*fx%US%Z_to_m, test_max_depth, rel=.true., thr=1.0e-12, &
                  more=label//": the maximum depth is the one passed to MOM_initialize_coord [m]")
end subroutine check_coord

!> The layer densities that follow from the density of the lightest layer and the same reduced gravity across each
!! interior interface.  In the Boussinesq and semi-Boussinesq equations the density increases by gint rho_0 / g from
!! one layer to the next, and otherwise the density is multiplied by (g + gint/2) / (g - gint/2).
function rlay_from_gint(fx, rho1, gint) result(rlay)
  type(test_fixture_type), intent(in) :: fx   !< The fixture
  real,                    intent(in) :: rho1 !< The density of the lightest layer [kg m-3]
  real,                    intent(in) :: gint !< The reduced gravity across the interior interfaces [m s-2]
  real :: rlay(5) !< The layer densities [kg m-3]
  ! Local variables
  real :: g, rho0 ! The gravitational acceleration [m s-2] and the reference density [kg m-3]
  integer :: k

  g = fx%GV%g_Earth * (fx%US%L_T_to_m_s**2 * fx%US%m_to_Z) ; rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  rlay(1) = rho1
  do k=2,5
    if (fx%GV%Boussinesq .or. fx%GV%semi_Boussinesq) then
      rlay(k) = rlay(k-1) + gint * rho0 / g
    else
      rlay(k) = rlay(k-1) * (g + 0.5*gint) / (g - 0.5*gint)
    endif
  enddo
end function rlay_from_gint

!> The fraction of the way from the light end of the temperature and salinity range to the dense end of layer k with
!! COORD_CONFIG = "ts_range", a1 k' + (1 - a1) k'**2, where k' is the fraction of the way from the lightest layer to
!! the densest, and a1 = 2 r / (1 + r) for a ratio r of the resolutions in density space.
real function ts_range_frac(k, k_light, ratio)
  integer, intent(in) :: k       !< The layer
  integer, intent(in) :: k_light !< The lightest layer with a fixed density
  real,    intent(in) :: ratio   !< The ratio of the resolutions in density space [nondim]
  ! Local variables
  real :: a1, kf ! The linear coefficient and the fraction of the way through the layers [nondim]

  a1 = 2.0 * ratio / (1.0 + ratio)
  kf = real(k - k_light) / real(5 - k_light)
  ts_range_frac = a1 * kf + (1.0 - a1) * kf**2
end function ts_range_frac

!> The density from an equation of state, in kg m-3, of a temperature and salinity at a pressure that are in MKS
!! units, which are rescaled to the internal units of the model to call calculate_density.
real function eos_density(fx, EOS, T, S, P)
  type(test_fixture_type), intent(in) :: fx  !< The fixture
  type(EOS_type),          intent(in) :: EOS !< The equation of state
  real,                    intent(in) :: T   !< The potential temperature [degC]
  real,                    intent(in) :: S   !< The salinity [ppt]
  real,                    intent(in) :: P   !< The pressure [Pa]
  ! Local variables
  real :: rho ! The density [R ~> kg m-3]

  call calculate_density(T*fx%US%degC_to_C, S*fx%US%ppt_to_S, P*fx%US%Pa_to_RL2_T2, rho, EOS)
  eos_density = rho * fx%US%R_to_kg_m3
end function eos_density

!> A single digit as a string
function digit(k) result(str)
  integer, intent(in) :: k !< A number from 0 to 9
  character(len=1) :: str !< The digit

  write(str, '(I1)') k
end function digit

!> With COORD_CONFIG = "gprime" the interfaces below the surface have the same reduced gravity GINT, and the
!! lightest layer has the LIGHTEST_DENSITY.
subroutine test_gprime(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  type(EOS_type), target :: EOS ! The equation of state
  integer :: k

  call test_fixture_init(fx, "coord_gprime", ([character(len=60) :: eos_params, 'COORD_CONFIG = "gprime"', &
                         'GFS = 8.5', 'GINT = 0.02', 'LIGHTEST_DENSITY = 1020.0']))
  call save_shared_grid(fx, copy)
  call init_coord(fx, EOS)
  call check_coord(error, fx, rlay_from_gint(fx, 1020.0, 0.02), 8.5, "gprime")
  do k=2,5
    call check_real(error, fx%GV%g_prime(k)*(fx%US%L_T_to_m_s**2 * fx%US%m_to_Z), 0.02, rel=.true., thr=1.0e-12, &
                    more="gprime: the reduced gravity of each interface is GINT [m s-2]")
  enddo
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
end subroutine test_gprime

!> With COORD_CONFIG = "layer_ref" the layer densities increase in equal steps from the lightest density over
!! the DENSITY_RANGE, from the first layer to the last, and the reduced gravities follow from the densities.
subroutine test_layer_ref(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  type(EOS_type), target :: EOS ! The equation of state
  real :: rlay(5) ! The expected layer densities [kg m-3]
  integer :: k

  call test_fixture_init(fx, "coord_layer_ref", ([character(len=60) :: eos_params, 'COORD_CONFIG = "layer_ref"', &
                         'GFS = 7.5', 'LIGHTEST_DENSITY = 1021.0', 'DENSITY_RANGE = 3.0']))
  call save_shared_grid(fx, copy)
  call init_coord(fx, EOS)
  do k=1,5 ; rlay(k) = 1021.0 + 3.0 * real(k-1) / 4.0 ; enddo
  call check_coord(error, fx, rlay, 7.5, "layer_ref")
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
end subroutine test_layer_ref

!> With COORD_CONFIG = "linear" the densities of the interfaces are linear, from the lightest density to that plus
!! the DENSITY_RANGE, so that the layers are at the mid-points of five equal steps.
subroutine test_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  type(EOS_type), target :: EOS ! The equation of state
  real :: rlay(5) ! The expected layer densities [kg m-3]
  integer :: k

  call test_fixture_init(fx, "coord_linear", ([character(len=60) :: eos_params, 'COORD_CONFIG = "linear"', &
                         'GFS = 6.5', 'LIGHTEST_DENSITY = 1022.0', 'DENSITY_RANGE = 5.0']))
  call save_shared_grid(fx, copy)
  call init_coord(fx, EOS)
  do k=1,5 ; rlay(k) = 1022.0 + 5.0 * (real(k) - 0.5) / 5.0 ; enddo
  call check_coord(error, fx, rlay, 6.5, "linear")
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
end subroutine test_linear

!> With COORD_CONFIG = "ts_ref" the density of the lightest layer is that of the reference temperature and salinity
!! at the reference pressure, which is 1000 - 0.2 * 12 + 0.8 * 34 = 1024.8 kg m-3 here, and the next layers follow from
!! the reduced gravity GINT.
subroutine test_ts_ref(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  type(EOS_type), target :: EOS ! The equation of state
  real :: g ! The gravitational acceleration [m s-2]

  call test_fixture_init(fx, "coord_ts_ref", ([character(len=60) :: eos_params, 'COORD_CONFIG = "ts_ref"', &
                         'T_REF = 12.0', 'S_REF = 34.0', 'GINT = 0.015']))
  call save_shared_grid(fx, copy)
  call init_coord(fx, EOS)
  g = fx%GV%g_Earth * (fx%US%L_T_to_m_s**2 * fx%US%m_to_Z)
  call check_coord(error, fx, rlay_from_gint(fx, 1024.8, 0.015), g, "ts_ref")
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
end subroutine test_ts_ref

!> With COORD_CONFIG = "ts_range" the temperature and salinity of the layers go from the light values to the dense
!! values with the fraction of the range given by ts_range_frac.  The layers that have a variable density, above the
!! lightest one, have densities that are extrapolated linearly from the layers below.  With a ratio of the resolutions
!! of 2, the steps in density from one layer to the next get smaller with depth below the variable layers.
subroutine test_ts_range(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  type(EOS_type), target :: EOS ! The equation of state
  real :: rlay(5) ! The expected layer densities [kg m-3]
  real :: frac    ! The fraction of the way from the light end of the range to the dense end [nondim]
  real :: t, s    ! The temperature [degC] and salinity [ppt] of a layer
  real :: drho_above, drho_below ! The model's density steps above and below a layer [R ~> kg m-3]
  integer :: k, nkml, k_light

  do nkml=0,2,2
    call test_fixture_init(fx, "coord_ts_range", ([character(len=60) :: eos_params, 'COORD_CONFIG = "ts_range"', &
                           'TS_RANGE_T_LIGHT = 22.0', 'TS_RANGE_T_DENSE = 2.0', 'TS_RANGE_S_LIGHT = 34.0', &
                           'TS_RANGE_S_DENSE = 35.0', 'TS_RANGE_RESOLN_RATIO = 2.0', 'GFS = 9.0']))
    call save_shared_grid(fx, copy)
    fx%GV%nk_rho_varies = nkml
    k_light = nkml + 1
    call init_coord(fx, EOS)
    do k=k_light,5
      frac = ts_range_frac(k, k_light, 2.0)
      t = 22.0 + frac * (2.0 - 22.0) ; s = 34.0 + frac * (35.0 - 34.0)
      rlay(k) = (1000.0 - 0.2*t) + 0.8*s
    enddo
    do k=k_light-1,1,-1 ; rlay(k) = 2.0*rlay(k+1) - rlay(k+2) ; enddo
    call check_coord(error, fx, rlay, 9.0, "ts_range with "//digit(nkml)//" variable layers")
    call check(error, fx%GV%Rlay(5) > fx%GV%Rlay(k_light), &
               more="ts_range: the last layer is denser than the lightest fixed layer")
    do k=k_light+1,4
      drho_above = fx%GV%Rlay(k) - fx%GV%Rlay(k-1) ; drho_below = fx%GV%Rlay(k+1) - fx%GV%Rlay(k)
      call check(error, (drho_below > 0.0) .and. (drho_below < drho_above), &
                 more="ts_range: with a resolution ratio of 2 the density step below layer "//digit(k)// &
                      " is positive and smaller than the one above it")
    enddo
    call restore_shared_grid(fx, copy)
    call test_fixture_end(fx)
  enddo
end subroutine test_ts_range

!> With COORD_CONFIG = "ts_profile" the densities of the layers are those of the temperature and salinity of each
!! layer in a file, in the variables named by TEMP_COORD_VAR and SALT_COORD_VAR, which are PTEMP and SALT by default.
!! In the second case the file has other variables with the default names, with other values, so that the names that
!! are set must be used.
subroutine test_ts_profile(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  type(EOS_type), target :: EOS ! The equation of state
  real :: rlay(5) ! The expected layer densities [kg m-3]
  real :: prof(5,4) ! The temperature [degC] and salinity [ppt] of the layers in the variables with the names that
                    ! are used, and those in other variables with the default names
  integer :: k

  call remove_files(["coord_ts_profile.nc"])
  prof(:,1) = [20.0, 15.0, 10.0, 6.0, 3.0] ; prof(:,2) = [34.2, 34.4, 34.7, 34.9, 35.0]
  do k=1,5 ; rlay(k) = (1000.0 - 0.2*prof(k,1)) + 0.8*prof(k,2) ; enddo
  call write_profile_file("coord_ts_profile.nc", [1.0, 2.0, 3.0, 4.0, 5.0], [character(len=8) :: "PTEMP", "SALT"], &
                          prof(:,1:2))
  call test_fixture_init(fx, "coord_ts_profile", ([character(len=60) :: eos_params, 'COORD_CONFIG = "ts_profile"', &
                         'COORD_FILE = "coord_ts_profile.nc"', 'GFS = 9.5']))
  call save_shared_grid(fx, copy)
  call init_coord(fx, EOS)
  call check_coord(error, fx, rlay, 9.5, "ts_profile with the default variable names")
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
  call remove_files(["coord_ts_profile.nc"])

  ! The variables with the default names have temperatures that are 3 degC warmer and salinities that are 0.5 ppt
  ! fresher, each of which would change the densities.
  prof(:,3) = prof(:,1) + 3.0 ; prof(:,4) = prof(:,2) - 0.5
  call write_profile_file("coord_ts_profile.nc", [1.0, 2.0, 3.0, 4.0, 5.0], &
                          [character(len=8) :: "PTEMP", "SALT", "theta_c", "salt_c"], prof(:,[3,4,1,2]))
  call test_fixture_init(fx, "coord_ts_profile", ([character(len=60) :: eos_params, 'COORD_CONFIG = "ts_profile"', &
                         'COORD_FILE = "coord_ts_profile.nc"', 'GFS = 9.5', 'TEMP_COORD_VAR = "theta_c"', &
                         'SALT_COORD_VAR = "salt_c"']))
  call save_shared_grid(fx, copy)
  call init_coord(fx, EOS)
  call check_coord(error, fx, rlay, 9.5, "ts_profile with TEMP_COORD_VAR and SALT_COORD_VAR")
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
  call remove_files(["coord_ts_profile.nc"])
end subroutine test_ts_profile

!> With COORD_CONFIG = "file" the layer densities are read from the variable of a file named by COORD_VAR, which is
!! Layer by default.  In the second case the file also has a variable named Layer, with other densities, so that the
!! name that is set must be used.
subroutine test_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  type(EOS_type), target :: EOS ! The equation of state
  real :: dens(5,2) ! The densities in the variable that is used and in another variable named Layer [kg m-3]

  call remove_files(["coord_density.nc"])
  dens(:,1) = [1023.0, 1024.5, 1025.5, 1026.0, 1027.2] ; dens(:,2) = dens(:,1) + [1.0, 1.5, 2.0, 2.5, 3.0]
  call write_profile_file("coord_density.nc", [1.0, 2.0, 3.0, 4.0, 5.0], [character(len=8) :: "Layer"], dens(:,1:1))
  call test_fixture_init(fx, "coord_file", ([character(len=60) :: eos_params, 'COORD_CONFIG = "file"', &
                         'COORD_FILE = "coord_density.nc"', 'GFS = 9.25']))
  call save_shared_grid(fx, copy)
  call init_coord(fx, EOS)
  call check_coord(error, fx, dens(:,1), 9.25, "file with the default variable name")
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
  call remove_files(["coord_density.nc"])

  call write_profile_file("coord_density.nc", [1.0, 2.0, 3.0, 4.0, 5.0], [character(len=8) :: "Layer", "rho_crd"], &
                          dens(:,[2,1]))
  call test_fixture_init(fx, "coord_file", ([character(len=60) :: eos_params, 'COORD_CONFIG = "file"', &
                         'COORD_FILE = "coord_density.nc"', 'GFS = 9.25', 'COORD_VAR = "rho_crd"']))
  call save_shared_grid(fx, copy)
  call init_coord(fx, EOS)
  call check_coord(error, fx, dens(:,1), 9.25, "file with COORD_VAR")
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
  call remove_files(["coord_density.nc"])
end subroutine test_file

!> With COORD_CONFIG = "BFB" the layer densities are linear from the density at the sea surface temperature of the
!! southern edge of the basin to the density at the bottom temperature, which here are
!! 1000 - 0.2 * 18 + 0.8 * 35 = 1024.4 and 1000 - 0.2 * 4 + 0.8 * 35 = 1027.2 kg m-3.  The reduced gravity of the
!! surface is g, whatever GFS is (BFB_set_coord does not read GFS, unlike the other settings).
!!
!! The reduced gravities of the interior interfaces should have the same form as with every other setting, the
!! Boussinesq form whenever GV%Boussinesq or GV%semi_Boussinesq is true (MOM_coord_initialization.F90, e.g. lines 199,
!! 321, 422, 472 and 530), as the code that uses GV%g_prime with the semi-Boussinesq equations takes it to be
!! g (rho(k) - rho(k-1)) / rho_0 (e.g. I_Drho at MOM_set_diffusivity.F90 lines 2274-2275, and the potential energy at
!! MOM_sum_output.F90 lines 730-735).  BFB_set_coord (BFB_initialization.F90 lines 78-81) tests GV%Boussinesq alone, so
!! with the semi-Boussinesq equations it uses the non-Boussinesq form, which is wrong (bug #215).
subroutine test_BFB(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  type(EOS_type), target :: EOS ! The equation of state
  real :: rlay(5) ! The expected layer densities [kg m-3]
  real :: g ! The gravitational acceleration [m s-2]
  character(len=:), allocatable :: note ! A note of a known bug for the interior reduced gravities
  integer :: k

  call test_fixture_init(fx, "coord_BFB", ([character(len=60) :: eos_params, 'COORD_CONFIG = "BFB"', &
                         'SST_S = 18.0', 'T_BOT = 4.0', 'S_REF = 35.0']))
  call save_shared_grid(fx, copy)
  call init_coord(fx, EOS)
  g = fx%GV%g_Earth * (fx%US%L_T_to_m_s**2 * fx%US%m_to_Z)
  do k=1,5 ; rlay(k) = 1024.4 + (1027.2 - 1024.4) * real(k-1) / 4.0 ; enddo
  note = ""
  if (fx%GV%semi_Boussinesq .and. .not.fx%GV%Boussinesq) &
    note = ", which has the Boussinesq form with the semi-Boussinesq equations (bug #215)"
  call check_coord(error, fx, rlay, g, "BFB", gp_note=note)
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
end subroutine test_BFB

!> With COORD_CONFIG = "none" or "ALE", or by default, which is used in ALE mode, the layer densities are all the
!! LIGHTEST_DENSITY, the reduced gravity at the surface is GFS, and the reduced gravity of each interface below the
!! surface vanishes.  The values set here differ from the defaults, with which the shared grid was built.
subroutine test_none(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  type(EOS_type), target :: EOS ! The equation of state
  character(len=4), parameter :: spelling(3) = [character(len=4) :: "none", "ALE", ""] ! The settings, with a blank
                                                                                   ! one for the default
  character(len=:), allocatable :: label ! A description of the case
  integer :: n

  do n=1,3
    label = 'COORD_CONFIG = "'//trim(spelling(n))//'"'
    if (len_trim(spelling(n)) == 0) label = "the default COORD_CONFIG"
    if (len_trim(spelling(n)) > 0) then
      call test_fixture_init(fx, "coord_none", ([character(len=60) :: eos_params, &
                             'COORD_CONFIG = "'//trim(spelling(n))//'"', 'LIGHTEST_DENSITY = 1030.0', 'GFS = 7.0']))
    else
      call test_fixture_init(fx, "coord_none", ([character(len=60) :: eos_params, 'LIGHTEST_DENSITY = 1030.0', &
                             'GFS = 7.0']))
    endif
    call save_shared_grid(fx, copy)
    call init_coord(fx, EOS)
    call check_coord(error, fx, [1030.0, 1030.0, 1030.0, 1030.0, 1030.0], 7.0, label)
    call restore_shared_grid(fx, copy)
    call test_fixture_end(fx)
  enddo
end subroutine test_none

!> With a nonlinear equation of state, the densities that COORD_CONFIG = "ts_ref", "ts_profile" and "ts_range" set
!! are those at the reference pressure of the thermodynamic state, tv%P_Ref, here 2e7 Pa, which are 8 to 9 kg m-3
!! more than those at the surface.  The expected densities are worked out with the same equation of state.
subroutine test_nonlinear_eos(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The test fixture
  type(shared_grid_copy) :: copy ! The saved grids
  type(EOS_type), target :: EOS ! The equation of state
  character(len=60), parameter :: nonlin_eos(1) = [character(len=60) :: 'EQN_OF_STATE = "WRIGHT_FULL"'] ! The
                     ! parameter of the nonlinear equation of state
  real :: rlay(5) ! The expected layer densities [kg m-3]
  real :: prof(5,2) ! The temperature [degC] and salinity [ppt] of the layers
  real :: rho_p, rho_0 ! A density at the reference pressure and at the surface [kg m-3]
  real :: frac    ! The fraction of the way from the light end of the range to the dense end [nondim]
  real :: g ! The gravitational acceleration [m s-2]
  integer :: k

  ! ts_ref: the lightest layer has the density of T_REF and S_REF at the reference pressure.
  call test_fixture_init(fx, "coord_nonlin_ts_ref", ([character(len=60) :: nonlin_eos, 'COORD_CONFIG = "ts_ref"', &
                         'T_REF = 12.0', 'S_REF = 34.0', 'GINT = 0.015']))
  call save_shared_grid(fx, copy)
  call init_coord(fx, EOS, P_ref=p_ref_nonlin)
  g = fx%GV%g_Earth * (fx%US%L_T_to_m_s**2 * fx%US%m_to_Z)
  rho_p = eos_density(fx, EOS, 12.0, 34.0, p_ref_nonlin) ; rho_0 = eos_density(fx, EOS, 12.0, 34.0, 0.0)
  call check(error, rho_p - rho_0 > 5.0, more="nonlinear ts_ref: the reference pressure changes the density by "// &
             "more than 5 kg m-3, so that a density at another pressure fails")
  call check_coord(error, fx, rlay_from_gint(fx, rho_p, 0.015), g, "nonlinear ts_ref")
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)

  ! ts_profile: the density of each layer is that of its temperature and salinity at the reference pressure.
  call remove_files(["coord_nonlin_profile.nc"])
  prof(:,1) = [20.0, 15.0, 10.0, 6.0, 3.0] ; prof(:,2) = [34.2, 34.4, 34.7, 34.9, 35.0]
  call write_profile_file("coord_nonlin_profile.nc", [1.0, 2.0, 3.0, 4.0, 5.0], &
                          [character(len=8) :: "PTEMP", "SALT"], prof)
  call test_fixture_init(fx, "coord_nonlin_ts_profile", ([character(len=60) :: nonlin_eos, &
                         'COORD_CONFIG = "ts_profile"', 'COORD_FILE = "coord_nonlin_profile.nc"', 'GFS = 9.5']))
  call save_shared_grid(fx, copy)
  call init_coord(fx, EOS, P_ref=p_ref_nonlin)
  do k=1,5 ; rlay(k) = eos_density(fx, EOS, prof(k,1), prof(k,2), p_ref_nonlin) ; enddo
  call check_coord(error, fx, rlay, 9.5, "nonlinear ts_profile")
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
  call remove_files(["coord_nonlin_profile.nc"])

  ! ts_range: the density of each layer is that of its temperature and salinity at the reference pressure.
  call test_fixture_init(fx, "coord_nonlin_ts_range", ([character(len=60) :: nonlin_eos, &
                         'COORD_CONFIG = "ts_range"', 'TS_RANGE_T_LIGHT = 22.0', 'TS_RANGE_T_DENSE = 2.0', &
                         'TS_RANGE_S_LIGHT = 34.0', 'TS_RANGE_S_DENSE = 35.0', 'TS_RANGE_RESOLN_RATIO = 2.0', &
                         'GFS = 9.0']))
  call save_shared_grid(fx, copy)
  fx%GV%nk_rho_varies = 0
  call init_coord(fx, EOS, P_ref=p_ref_nonlin)
  do k=1,5
    frac = ts_range_frac(k, 1, 2.0)
    rlay(k) = eos_density(fx, EOS, 22.0 + frac * (2.0 - 22.0), 34.0 + frac * (35.0 - 34.0), p_ref_nonlin)
  enddo
  call check_coord(error, fx, rlay, 9.0, "nonlinear ts_range")
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
end subroutine test_nonlinear_eos

end module MOM_coord_initialization_tests
