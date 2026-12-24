! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the vertical grid: the unit conversion factors that verticalGridInit sets, the coordinate axes that
!! setVerticalGridAxes sets for layer mode, and the units of thicknesses and fluxes.
!!
!! The conversion factors are checked with each dimension rescaled by a different power of 2 (Z by 2^5, L by 2^7,
!! T by 2^11, R by 2^13 and H by 2^3), so that a factor that is missing, doubled or inverted gives a value that is
!! wrong by a power of 2 that shows which one it is.  The expected values are written out from the units of each
!! factor: a quantity that has the value v in MKS units has the value v / 2^(n_Z*5 + n_L*7 + ...) in units of
!! Z^n_Z L^n_L ..., and one unit of thickness is H_TO_M * 2^3 m or H_TO_KG_M2 * 2^3 kg m-2.
!!
!! A flux of a tracer through a surface is the transport of the fluid, in m3 s-1 if the fluid is Boussinesq and
!! kg s-1 if it is not, times the concentration.  get_tr_flux_units is given only the numerator of the
!! concentration: for a tracer in degC, its units degC, for one in kg m-3, the numerator kg of its concentration
!! per unit volume, and for one in g kg-1, the numerator g of its concentration per unit mass.  A concentration
!! per unit volume times a volume transport has the units of the tracer per second, and so does a concentration
!! per unit mass times a mass transport, but the other two pairs need the conversion factor of a density, in
!! kg m-3 or its inverse.
module MOM_verticalGrid_tests

use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real_array
use MOM_unit_scaling, only : unit_scale_type, unit_scaling_init, unit_scaling_end
use MOM_verticalGrid, only : verticalGrid_type, verticalGridInit, verticalGridEnd, setVerticalGridAxes
use MOM_verticalGrid, only : get_thickness_units, get_flux_units, get_tr_flux_units
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

!> The powers of 2 by which the depths (Z), horizontal lengths (L), times (T), densities (R) and thicknesses (H)
!! are rescaled in the tests of verticalGridInit
integer, parameter :: Zp = 5, Lp = 7, Tp = 11, Rp = 13, Hp = 3
!> The parameters of the tests of verticalGridInit that are the same in all of them
character(len=*), parameter :: common_params(8) = [ character(len=24) :: &
    'Z_RESCALE_POWER = 5', 'L_RESCALE_POWER = 7', 'T_RESCALE_POWER = 11', 'R_RESCALE_POWER = 13', &
    'H_RESCALE_POWER = 3', 'G_EARTH = 9.75', 'RHO_0 = 1030.0', 'NK = 3' ]
real, parameter :: g_mks = 9.75      !< The gravitational acceleration set by G_EARTH [m s-2]
real, parameter :: rho0_mks = 1030.0 !< The density set by RHO_0 [kg m-3]

contains

!> Collect all the tests in this suite
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("verticalGridInit conversion factors in a Boussinesq fluid", test_init_Boussinesq), &
    new_unittest("verticalGridInit conversion factors in a semi-Boussinesq fluid", test_init_semi_Boussinesq), &
    new_unittest("verticalGridInit conversion factors in a non-Boussinesq fluid", test_init_non_Boussinesq), &
    new_unittest("verticalGridInit subroundoff thicknesses with ANGSTROM = 0", test_init_zero_Angstrom), &
    new_unittest("verticalGridInit default parameters", test_init_defaults), &
    new_unittest("setVerticalGridAxes with several layers and with one", test_grid_axes), &
    new_unittest("units of thicknesses and their fluxes depend on the form of the fluid", test_thickness_units), &
    new_unittest("units of tracer fluxes depend on the form of the fluid", test_flux_units) ]
end subroutine collect_tests

!> Open the parameters of a test of verticalGridInit, which are the common parameters and params, and build a
!! unit scaling and a vertical grid from them.  These are not the shared ones, so the fixture warns that the
!! parameters of MOM_unit_scaling and MOM_verticalGrid differ from those of the shared grid.
subroutine init_vgrid(fx, GV, US, name, params)
  type(test_fixture_type),          intent(inout) :: fx   !< The fixture, which holds the parameters
  type(verticalGrid_type), pointer                :: GV   !< The vertical grid that is built
  type(unit_scale_type),   pointer                :: US   !< The unit scaling that is built
  character(len=*),                 intent(in)    :: name !< The name of the test
  character(len=*),                 intent(in)    :: params(:) !< The other parameters of the test

  call test_fixture_init(fx, name, [ character(len=40) :: common_params, params ])
  GV => NULL() ; US => NULL()
  call unit_scaling_init(fx%PF, US)
  call verticalGridInit(fx%PF, GV, US)
end subroutine init_vgrid

!> Release the vertical grid, unit scaling and parameters of a test of verticalGridInit
subroutine end_vgrid(fx, GV, US)
  type(test_fixture_type),          intent(inout) :: fx !< The fixture, which holds the parameters
  type(verticalGrid_type), pointer                :: GV !< The vertical grid that is released
  type(unit_scale_type),   pointer                :: US !< The unit scaling that is released

  call verticalGridEnd(GV)
  call unit_scaling_end(US)
  call test_fixture_end(fx)
end subroutine end_vgrid

!> Check the values that verticalGridInit sets in the same way for both forms of the fluid, given the value of
!! ANGSTROM in m
subroutine check_common(error, GV, Angstrom, label)
  type(error_type), allocatable, intent(inout) :: error    !< All failures, if any
  type(verticalGrid_type),       intent(in)    :: GV       !< The vertical grid that is checked
  real,                          intent(in)    :: Angstrom !< The value of ANGSTROM [m]
  character(len=*),              intent(in)    :: label    !< A description of the case

  call check(error, GV%ke, 3, more="ke, "//label)
  ! [L2 Z-1 T-2 ~> m s-2]
  call check(error, GV%g_Earth, g_mks * 2.0**(Zp + 2*Tp - 2*Lp), more="g_Earth, "//label)
  ! [Z T-2 ~> m s-2]
  call check(error, GV%g_Earth_Z_T2, g_mks * 2.0**(2*Tp - Zp), more="g_Earth_Z_T2, "//label)
  ! [R ~> kg m-3]
  call check(error, GV%Rho0, rho0_mks * 2.0**(-Rp), more="Rho0, "//label)
  ! [L2 R-1 Z-1 T-2 ~> m4 kg-1 s-2]
  call check(error, GV%g_Earth_rho_Bous, (g_mks / rho0_mks) * 2.0**(Rp + Zp + 2*Tp - 2*Lp), &
             more="g_Earth_rho_Bous, "//label)
  ! [Z ~> m] and [m]
  call check(error, GV%Angstrom_Z, Angstrom * 2.0**(-Zp), more="Angstrom_Z, "//label)
  call check(error, GV%Angstrom_m, Angstrom, more="Angstrom_m, "//label)
  ! 1e-20 times the larger of ANGSTROM and 1e-17 m [Z ~> m]
  call check(error, GV%dZ_subroundoff, 1.0e-20 * max(Angstrom, 1.0e-17) * 2.0**(-Zp), &
             more="dZ_subroundoff, "//label)
  ! The arrays are allocated for 3 layers and interfaces, and g_prime and Rlay are set to 0.
  call check(error, size(GV%sLayer), 3, more="size of sLayer, "//label)
  call check(error, size(GV%sInterface), 4, more="size of sInterface, "//label)
  call check_real_array(error, GV%Rlay, [ 0.0, 0.0, 0.0 ], more="Rlay, "//label)
  call check_real_array(error, GV%g_prime, [ 0.0, 0.0, 0.0, 0.0 ], more="g_prime, "//label)
end subroutine check_common

!> The conversion factors in a Boussinesq fluid with thicknesses in units of H_TO_M * 2^3 m = 4 m.
subroutine test_init_Boussinesq(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The parameters of the test
  type(verticalGrid_type), pointer :: GV ! The vertical grid that is tested
  type(unit_scale_type),   pointer :: US ! The unit scaling that it is built with
  real, parameter :: H_m = 0.5 * 2.0**Hp ! One unit of thickness, in m [m H-1]
  character(len=*), parameter :: label = "Boussinesq"

  call init_vgrid(fx, GV, US, "verticalGrid_Boussinesq", [ character(len=24) :: 'BOUSSINESQ = True', &
                  'H_TO_M = 0.5', 'ANGSTROM = 2.0e-10' ])
  call check_common(error, GV, 2.0e-10, label)
  call check(error, GV%Boussinesq, .true., more="Boussinesq, "//label)
  call check(error, GV%semi_Boussinesq, .true., more="semi_Boussinesq, "//label)
  ! [m H-1 ~> 1] and [H m-1 ~> 1]
  call check(error, GV%H_to_m, H_m, more="H_to_m, "//label)
  call check(error, GV%m_to_H, 1.0 / H_m, more="m_to_H, "//label)
  call check(error, GV%H_to_MKS, H_m, more="H_to_MKS, "//label)
  ! [kg m-2 H-1 ~> kg m-3] and [H m2 kg-1 ~> m3 kg-1]
  call check(error, GV%H_to_kg_m2, rho0_mks * H_m, more="H_to_kg_m2, "//label)
  call check(error, GV%kg_m2_to_H, 1.0 / (rho0_mks * H_m), more="kg_m2_to_H, "//label)
  ! [Z H-1 ~> 1] and [H Z-1 ~> 1]
  call check(error, GV%H_to_Z, H_m * 2.0**(-Zp), more="H_to_Z, "//label)
  call check(error, GV%Z_to_H, 2.0**Zp / H_m, more="Z_to_H, "//label)
  ! [R Z H-1 ~> kg m-3] and [H R-1 Z-1 ~> m3 kg-1]
  call check(error, GV%H_to_RZ, rho0_mks * H_m * 2.0**(-Rp - Zp), more="H_to_RZ, "//label)
  call check(error, GV%RZ_to_H, 2.0**(Rp + Zp) / (rho0_mks * H_m), more="RZ_to_H, "//label)
  ! [Pa H-1 ~> kg m-2 s-2]
  call check(error, GV%H_to_Pa, g_mks * rho0_mks * H_m, more="H_to_Pa, "//label)
  ! [H Z s T-1 m-2 ~> 1] and [T m2 H-1 Z-1 s-1 ~> 1]
  call check(error, GV%m2_s_to_HZ_T, 2.0**(Tp - Zp) / H_m, more="m2_s_to_HZ_T, "//label)
  call check(error, GV%HZ_T_to_m2_s, H_m * 2.0**(Zp - Tp), more="HZ_T_to_m2_s, "//label)
  call check(error, GV%HZ_T_to_MKS, H_m * 2.0**(Zp - Tp), more="HZ_T_to_MKS, "//label)
  ! [H ~> m]
  call check(error, GV%Angstrom_H, 2.0e-10 / H_m, more="Angstrom_H, "//label)
  call check(error, GV%H_subroundoff, 1.0e-20 * (2.0e-10 / H_m), more="H_subroundoff, "//label)
  call end_vgrid(fx, GV, US)
end subroutine test_init_Boussinesq

!> The conversion factors in a non-Boussinesq fluid with thicknesses in units of H_TO_KG_M2 * 2^3 kg m-2 = 12 kg m-2
!! and with RHO_KV_CONVERT set (fully non-Boussinesq) or not (semi-Boussinesq, where it is RHO_0).
subroutine check_non_Boussinesq(error, GV, semi, rho_Kv, label)
  type(error_type), allocatable, intent(inout) :: error  !< All failures, if any
  type(verticalGrid_type),       intent(in)    :: GV     !< The vertical grid that is checked
  logical,                       intent(in)    :: semi   !< The expected value of semi_Boussinesq
  real,                          intent(in)    :: rho_Kv !< The density that converts m to H [kg m-3]
  character(len=*),              intent(in)    :: label  !< A description of the case
  real, parameter :: H_kg = 1.5 * 2.0**Hp ! One unit of thickness, in kg m-2 [kg m-2 H-1]

  call check(error, GV%Boussinesq, .false., more="Boussinesq, "//label)
  call check(error, GV%semi_Boussinesq, semi, more="semi_Boussinesq, "//label)
  ! [kg m-2 H-1 ~> 1] and [H m2 kg-1 ~> 1]
  call check(error, GV%H_to_kg_m2, H_kg, more="H_to_kg_m2, "//label)
  call check(error, GV%kg_m2_to_H, 1.0 / H_kg, more="kg_m2_to_H, "//label)
  call check(error, GV%H_to_MKS, H_kg, more="H_to_MKS, "//label)
  ! A distance in m is converted with RHO_KV_CONVERT [H m-1 ~> kg m-3] and [m H-1 ~> m3 kg-1]
  call check(error, GV%m_to_H, rho_Kv / H_kg, more="m_to_H, "//label)
  call check(error, GV%H_to_m, H_kg / rho_Kv, more="H_to_m, "//label)
  ! A depth in Z is converted with RHO_0 [Z H-1 ~> m3 kg-1] and [H Z-1 ~> kg m-3]
  call check(error, GV%H_to_Z, (H_kg / rho0_mks) * 2.0**(-Zp), more="H_to_Z, "//label)
  call check(error, GV%Z_to_H, (rho0_mks / H_kg) * 2.0**Zp, more="Z_to_H, "//label)
  ! [R Z H-1 ~> 1] and [H R-1 Z-1 ~> 1]
  call check(error, GV%H_to_RZ, H_kg * 2.0**(-Rp - Zp), more="H_to_RZ, "//label)
  call check(error, GV%RZ_to_H, 2.0**(Rp + Zp) / H_kg, more="RZ_to_H, "//label)
  ! [Pa H-1 ~> m s-2]
  call check(error, GV%H_to_Pa, g_mks * H_kg, more="H_to_Pa, "//label)
  ! A kinematic viscosity of 1 m2 s-1 is a dynamic viscosity of RHO_KV_CONVERT Pa s
  ! [H Z s T-1 m-2 ~> kg m-3] and [T m2 H-1 Z-1 s-1 ~> m3 kg-1]
  call check(error, GV%m2_s_to_HZ_T, (rho_Kv / H_kg) * 2.0**(Tp - Zp), more="m2_s_to_HZ_T, "//label)
  call check(error, GV%HZ_T_to_m2_s, (H_kg / rho_Kv) * 2.0**(Zp - Tp), more="HZ_T_to_m2_s, "//label)
  ! [T Pa s H-1 Z-1 ~> 1]
  call check(error, GV%HZ_T_to_MKS, H_kg * 2.0**(Zp - Tp), more="HZ_T_to_MKS, "//label)
end subroutine check_non_Boussinesq

!> The conversion factors in a semi-Boussinesq fluid, where RHO_KV_CONVERT is RHO_0 by default.
subroutine test_init_semi_Boussinesq(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The parameters of the test
  type(verticalGrid_type), pointer :: GV ! The vertical grid that is tested
  type(unit_scale_type),   pointer :: US ! The unit scaling that it is built with
  real, parameter :: H_kg = 1.5 * 2.0**Hp ! One unit of thickness, in kg m-2 [kg m-2 H-1]
  character(len=*), parameter :: label = "semi-Boussinesq"

  call init_vgrid(fx, GV, US, "verticalGrid_semi_Boussinesq", [ character(len=24) :: 'BOUSSINESQ = False', &
                  'H_TO_KG_M2 = 1.5', 'ANGSTROM = 2.0e-10' ])
  call check_common(error, GV, 2.0e-10, label)
  call check_non_Boussinesq(error, GV, .true., rho0_mks, label)
  ! [H ~> kg m-2]
  call check(error, GV%Angstrom_H, 2.0e-10 * (rho0_mks / H_kg), more="Angstrom_H, "//label)
  call check(error, GV%H_subroundoff, 1.0e-20 * (2.0e-10 * (rho0_mks / H_kg)), more="H_subroundoff, "//label)
  call end_vgrid(fx, GV, US)
end subroutine test_init_semi_Boussinesq

!> The conversion factors in a fully non-Boussinesq fluid with RHO_KV_CONVERT different from RHO_0, so that the
!! factors that use each of them can be told apart.
subroutine test_init_non_Boussinesq(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The parameters of the test
  type(verticalGrid_type), pointer :: GV ! The vertical grid that is tested
  type(unit_scale_type),   pointer :: US ! The unit scaling that it is built with
  real, parameter :: H_kg = 1.5 * 2.0**Hp ! One unit of thickness, in kg m-2 [kg m-2 H-1]
  real, parameter :: rho_Kv = 1000.0 ! The value of RHO_KV_CONVERT [kg m-3]
  character(len=*), parameter :: label = "non-Boussinesq"

  call init_vgrid(fx, GV, US, "verticalGrid_non_Boussinesq", [ character(len=24) :: 'BOUSSINESQ = False', &
                  'SEMI_BOUSSINESQ = False', 'RHO_KV_CONVERT = 1000.0', 'H_TO_KG_M2 = 1.5', 'ANGSTROM = 2.0e-10' ])
  call check_common(error, GV, 2.0e-10, label)
  call check_non_Boussinesq(error, GV, .false., rho_Kv, label)
  ! ANGSTROM is a distance in m, so it is converted with RHO_KV_CONVERT [H ~> kg m-2]
  call check(error, GV%Angstrom_H, 2.0e-10 * (rho_Kv / H_kg), more="Angstrom_H, "//label)
  call check(error, GV%H_subroundoff, 1.0e-20 * (2.0e-10 * (rho_Kv / H_kg)), more="H_subroundoff, "//label)
  call end_vgrid(fx, GV, US)
end subroutine test_init_non_Boussinesq

!> With ANGSTROM = 0, the subroundoff thicknesses are 1e-20 times 1e-17 m, in each form of the fluid.
subroutine test_init_zero_Angstrom(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The parameters of the test
  type(verticalGrid_type), pointer :: GV ! The vertical grid that is tested
  type(unit_scale_type),   pointer :: US ! The unit scaling that it is built with
  real, parameter :: H_m = 0.5 * 2.0**Hp  ! One unit of thickness in the Boussinesq case, in m [m H-1]
  real, parameter :: H_kg = 1.5 * 2.0**Hp ! One unit of thickness in the non-Boussinesq case, in kg m-2 [kg m-2 H-1]
  real, parameter :: rho_Kv = 1000.0 ! The value of RHO_KV_CONVERT [kg m-3]

  call init_vgrid(fx, GV, US, "verticalGrid_zero_Angstrom_Bous", [ character(len=24) :: 'BOUSSINESQ = True', &
                  'H_TO_M = 0.5', 'ANGSTROM = 0.0' ])
  call check_common(error, GV, 0.0, "Boussinesq, ANGSTROM = 0")
  ! [H ~> m]
  call check(error, GV%Angstrom_H, 0.0, more="Angstrom_H, Boussinesq, ANGSTROM = 0")
  call check(error, GV%H_subroundoff, 1.0e-20 * (1.0e-17 / H_m), more="H_subroundoff, Boussinesq, ANGSTROM = 0")
  call end_vgrid(fx, GV, US)

  call init_vgrid(fx, GV, US, "verticalGrid_zero_Angstrom_nonBous", [ character(len=24) :: 'BOUSSINESQ = False', &
                  'SEMI_BOUSSINESQ = False', 'RHO_KV_CONVERT = 1000.0', 'H_TO_KG_M2 = 1.5', 'ANGSTROM = 0.0' ])
  call check_common(error, GV, 0.0, "non-Boussinesq, ANGSTROM = 0")
  ! 1e-17 m is converted with RHO_KV_CONVERT [H ~> kg m-2]
  call check(error, GV%Angstrom_H, 0.0, more="Angstrom_H, non-Boussinesq, ANGSTROM = 0")
  call check(error, GV%H_subroundoff, 1.0e-20 * (1.0e-17 * (rho_Kv / H_kg)), &
             more="H_subroundoff, non-Boussinesq, ANGSTROM = 0")
  call end_vgrid(fx, GV, US)
end subroutine test_init_zero_Angstrom

!> The default parameters give a Boussinesq fluid with G_EARTH = 9.80 m s-2, RHO_0 = 1035 kg m-3, ANGSTROM = 1e-10 m
!! and H_TO_M = 1, with the units still rescaled.  NK has no default and is 5 in the fixture's parameters.
subroutine test_init_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The parameters of the test
  type(verticalGrid_type), pointer :: GV ! The vertical grid that is tested
  type(unit_scale_type),   pointer :: US ! The unit scaling that it is built with

  call test_fixture_init(fx, "verticalGrid_defaults", common_params(1:5))
  GV => NULL() ; US => NULL()
  call unit_scaling_init(fx%PF, US)
  call verticalGridInit(fx%PF, GV, US)
  call check(error, GV%ke, 5, more="ke")
  call check(error, GV%Boussinesq, .true., more="Boussinesq")
  call check(error, GV%semi_Boussinesq, .true., more="semi_Boussinesq")
  ! [L2 Z-1 T-2 ~> m s-2], [R ~> kg m-3] and [Z ~> m]
  call check(error, GV%g_Earth, 9.80 * 2.0**(Zp + 2*Tp - 2*Lp), more="g_Earth")
  call check(error, GV%Rho0, 1035.0 * 2.0**(-Rp), more="Rho0")
  call check(error, GV%Angstrom_Z, 1.0e-10 * 2.0**(-Zp), more="Angstrom_Z")
  ! [m H-1 ~> 1]
  call check(error, GV%H_to_m, 2.0**Hp, more="H_to_m")
  call end_vgrid(fx, GV, US)
end subroutine test_init_defaults

!> The layer coordinates are the target densities times the scale, and the interfaces between layers are halfway
!! between them, with the outer interfaces as far outside the outer layers as the next interface is inside.  With
!! one layer, the interfaces are 0 and twice the coordinate of the layer.
subroutine test_grid_axes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(verticalGrid_type) :: GV ! A vertical grid with only the layer number and the coordinate arrays set
  real :: Rlay(4) ! The target densities of the layers [R ~> kg m-3]

  GV%ke = 4
  allocate(GV%sLayer(4), GV%sInterface(5))
  Rlay(:) = [ 10.0, 11.0, 13.0, 17.0 ]
  call setVerticalGridAxes(Rlay, GV, 4.0)
  call check(error, trim(GV%zAxisLongName), "Target Potential Density", more="long name of the axis")
  call check(error, trim(GV%zAxisUnits), "kg m-3", more="units of the axis")
  ! These values are exact, so they are compared exactly.
  call check_real_array(error, GV%sLayer, [ 40.0, 44.0, 52.0, 68.0 ], more="sLayer with 4 layers")
  call check_real_array(error, GV%sInterface, [ 38.0, 42.0, 48.0, 60.0, 76.0 ], more="sInterface with 4 layers")
  deallocate(GV%sLayer, GV%sInterface)

  GV%ke = 1
  allocate(GV%sLayer(1), GV%sInterface(2))
  call setVerticalGridAxes(Rlay(1:1), GV, 4.0)
  call check_real_array(error, GV%sLayer, [ 40.0 ], more="sLayer with 1 layer")
  call check_real_array(error, GV%sInterface, [ 0.0, 80.0 ], more="sInterface with 1 layer")
  deallocate(GV%sLayer, GV%sInterface)
end subroutine test_grid_axes

!> The units of thicknesses and of their fluxes for a Boussinesq and a non-Boussinesq fluid
subroutine test_thickness_units(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(verticalGrid_type) :: GV ! A vertical grid with only the form of the fluid set

  GV%Boussinesq = .true.
  call check(error, trim(get_thickness_units(GV)), "m", more="thickness units in a Boussinesq fluid")
  call check(error, trim(get_flux_units(GV)), "m3 s-1", more="flux units in a Boussinesq fluid")
  GV%Boussinesq = .false.
  call check(error, trim(get_thickness_units(GV)), "kg m-2", more="thickness units in a non-Boussinesq fluid")
  call check(error, trim(get_flux_units(GV)), "kg s-1", more="flux units in a non-Boussinesq fluid")
end subroutine test_thickness_units

!> The units of tracer fluxes for a Boussinesq and a non-Boussinesq fluid, for each of the three ways of giving the
!! units of the tracer: its units (degC), or the numerator of its concentration per unit volume (kg, for a tracer
!! in kg m-3) or per unit mass (g, for a tracer in g kg-1).  The comment of tr_mass_conc_units in MOM_verticalGrid
!! names tr_vol_conc_units in its example (#415), but the function uses the argument as the numerator.
subroutine test_flux_units(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(verticalGrid_type) :: GV ! A vertical grid with only the form of the fluid set

  GV%Boussinesq = .true.
  call check(error, trim(get_tr_flux_units(GV, tr_units="degC")), "degC m3 s-1", &
             more="tracer units in a Boussinesq fluid")
  call check(error, trim(get_tr_flux_units(GV, tr_vol_conc_units="kg")), "kg s-1", &
             more="volume concentration units in a Boussinesq fluid")
  call check(error, trim(get_tr_flux_units(GV, tr_mass_conc_units="g")), "g kg-1 m3 s-1", &
             more="mass concentration units in a Boussinesq fluid")
  GV%Boussinesq = .false.
  call check(error, trim(get_tr_flux_units(GV, tr_units="degC")), "degC kg s-1", &
             more="tracer units in a non-Boussinesq fluid")
  call check(error, trim(get_tr_flux_units(GV, tr_vol_conc_units="kg")), "kg m-3 kg s-1", &
             more="volume concentration units in a non-Boussinesq fluid")
  call check(error, trim(get_tr_flux_units(GV, tr_mass_conc_units="g")), "g s-1", &
             more="mass concentration units in a non-Boussinesq fluid")
end subroutine test_flux_units

end module MOM_verticalGrid_tests
