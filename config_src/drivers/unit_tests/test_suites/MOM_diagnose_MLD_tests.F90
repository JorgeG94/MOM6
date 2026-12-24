! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the mixed layer depth diagnostics, by density difference and by mixing energy.
!!
!! The tests use the shared grid of the test fixture (flat 4 x 3 x 5 Cartesian) with a linear equation of state,
!! rho = 1000 - 0.2 T + 0.8 S, and layers that all have the same height d.  The temperature falls by 2 degC per layer
!! from 20 degC at the top and the salinity is 35 ppt, so the density increases by 0.4 kg m-3 per layer, from
!! 1024 kg m-3 in the top layer.  The state has an array of specific volumes (1e-3 m3 kg-1, which differs from
!! 1/RHO_0), which the diagnostics use to find the heights of the layers in fully non-Boussinesq mode
!! (the driver test_MOM_diagnose_MLD_nonbous), while in Boussinesq mode the heights are H_to_Z times the thickness.
!! The expected depths are given in terms of d, which is found in the same way, so they hold for either form of the
!! thickness units and any rescaling.  test_dz_without_spv covers the heights from H_to_Z in non-Boussinesq mode.
!!
!! The energy routine is not given an energy of 0, as with it the mixed layer of the first layer depends on the sign
!! of a round-off difference: from the bottom (k_bounds = [5, 1]) PE_Mixed_TST - PE is +2.3e-10 [R Z2] for these
!! layers (1.3e-16 of PE), so the first layer is not mixed, MOM_diagnose_MLD.F90 line 490 divides 0 by 0 (a SIGFPE
!! with -ffpe-trap=invalid), and the depth that is returned is half of the first layer rather than all of it.
!! From the surface the difference is exactly 0 and the depth is the first layer.  See #232.
!!
!! The driver test_MOM_diagnose_MLD_reftop runs test_mld_reference_top, which checks a source bug (#231)
!! and fails until it is fixed, so it is kept apart from the checks that pass.
module MOM_diagnose_MLD_tests

use MOM_diagnose_MLD, only : diagnoseMLDbyDensityDifference, diagnoseMLDbyEnergy
use MOM_EOS, only : EOS_type, EOS_init, calculate_density
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real, to_string
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_reftop_tests

real, parameter :: delta_rho = 0.4  !< The density difference between layers [kg m-3]
real, parameter :: spv_mks = 1.0e-3 !< The specific volume of the state [m3 kg-1]
character(len=60), parameter :: eos_lines(4) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8'] !< The parameters of the linear equation of state
!> The parameters of a pressure-dependent equation of state
character(len=60), parameter :: wright_lines(1) = [ character(len=60) :: 'EQN_OF_STATE = "WRIGHT_FULL"' ]
!> The note for the check that the bug in the density difference of the top layer makes fail
character(len=*), parameter :: issue_reftop = " (#231: with " // &
    "a reference depth, MOM_diagnose_MLD.F90 line 145 starts the density difference of the top layer at 0 rather " // &
    "than at its difference from the reference density, so a base between the centers of layers 1 and 2 is " // &
    "interpolated from the wrong value)"

contains

!> Collect the tests of the mixed layer depth diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("density difference MLD from the surface density", test_mld_surface), &
    new_unittest("density difference MLD from a reference depth", test_mld_reference), &
    new_unittest("density difference MLD of a column that is mixed to the bottom", test_mld_bottom), &
    new_unittest("energy MLD of a linear stratification", test_energy_mld), &
    new_unittest("energy MLD of a bottom mixed layer", test_energy_bottom), &
    new_unittest("MLDs with the heights from the thicknesses without specific volumes", test_dz_without_spv), &
    new_unittest("MLDs of different columns and of a land point", test_columns), &
    new_unittest("MLDs of a column with a density inversion", test_inversion), &
    new_unittest("energy MLDs with a pressure-dependent equation of state", test_energy_pressure) ]
end subroutine collect_tests

!> Collect the test of a source bug, which fails until #231 is fixed
subroutine collect_reftop_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("density difference MLD between the top layer and a reference depth", &
                         test_mld_reference_top) ]
end subroutine collect_reftop_tests

!> Set up a state with thicknesses of 20 m (or the equivalent) and temperatures that fall by 2 degC per layer,
!! with an array of specific volumes unless use_SpV is false.  The height of the layers [m] is returned.
subroutine set_up(fx, EOS, h, tv, d, use_SpV)
  type(test_fixture_type), intent(in)  :: fx !< The model setup, with the parameters of the test
  type(EOS_type), target,  intent(out) :: EOS !< The equation of state
  real, allocatable,       intent(out) :: h(:,:,:) !< The layer thicknesses [H ~> m or kg m-2]
  type(thermo_var_ptrs),   intent(out) :: tv !< The thermodynamic state
  real,                    intent(out) :: d !< The height of each layer [m]
  logical,       optional, intent(in)  :: use_SpV !< If present and false, there is no array of specific volumes
  ! Local variables
  logical :: with_SpV ! True if the state has an array of specific volumes
  integer :: k, isd, ied, jsd, jed, nz

  with_SpV = .true. ; if (present(use_SpV)) with_SpV = use_SpV
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  call EOS_init(fx%PF, EOS, fx%US)
  allocate(h(isd:ied,jsd:jed,nz), source=20.0*fx%GV%m_to_H)
  allocate(tv%T(isd:ied,jsd:jed,nz), source=0.0)
  allocate(tv%S(isd:ied,jsd:jed,nz), source=35.0*fx%US%ppt_to_S)
  do k=1,nz ; tv%T(:,:,k) = (20.0 - 2.0*real(k-1)) * fx%US%degC_to_C ; enddo
  tv%eqn_of_state => EOS
  if (with_SpV) then
    allocate(tv%SpV_avg(isd:ied,jsd:jed,nz), source=spv_mks*fx%US%R_to_kg_m3)
    tv%valid_SpV_halo = min(fx%G%isc - isd, fx%G%jsc - jsd)
  endif
  ! This is the height of a layer that the diagnostics use: from the specific volume in fully non-Boussinesq mode
  ! when there is an array of them, and otherwise from H_to_Z.
  if (with_SpV .and. (.not.fx%GV%Boussinesq)) then
    d = ((fx%GV%H_to_RZ * (20.0*fx%GV%m_to_H)) * (spv_mks*fx%US%R_to_kg_m3)) * fx%US%Z_to_m
  else
    d = (20.0*fx%GV%m_to_H * fx%GV%H_to_Z) * fx%US%Z_to_m
  endif
end subroutine set_up

!> The gravitational acceleration [m s-2]
real function g_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  g_mks = fx%GV%g_Earth * (fx%US%L_to_m**2 * fx%US%s_to_T**2 / fx%US%Z_to_m)
end function g_mks

!> The energy to mix a homogeneous layer of height a with a height b of a layer below (or above, when mixing upward
!! from the bottom) that differs in density by drho, g drho a b / 2, in internal units [R Z3 T-2 ~> J m-2]
real function mixing_energy(fx, drho, a, b)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  real,                    intent(in) :: drho !< The density difference [kg m-3]
  real,                    intent(in) :: a    !< The height of the mixed layer [m]
  real,                    intent(in) :: b    !< The height of the water that is mixed into it [m]

  mixing_energy = (0.5 * g_mks(fx) * drho * a * b) * (fx%US%kg_m3_to_R * fx%US%m_to_Z**3 / fx%US%s_to_T**2)
end function mixing_energy

!> Check the depths at every point of the computational domain against the expected depths, skipping points
!! where the expected depth is negative.  If any depth differs by more than the relative tolerance, the first
!! that does is reported with its indices.
subroutine check_columns(error, fx, MLD, want, thr, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx       !< The model setup
  real,                    intent(in) :: MLD(fx%G%isd:,fx%G%jsd:)  !< The mixed layer depths [Z ~> m]
  real,                    intent(in) :: want(fx%G%isd:,fx%G%jsd:) !< The expected depths, or negative to skip [m]
  real,                    intent(in) :: thr      !< The relative tolerance [nondim]
  character(len=*),        intent(in) :: label    !< The context of a failure
  integer :: i, j, i_bad, j_bad

  i_bad = 0 ; j_bad = 0
  do j=fx%G%jec,fx%G%jsc,-1 ; do i=fx%G%iec,fx%G%isc,-1
    if (want(i,j) >= 0.0) then
      if (.not.(abs(MLD(i,j)*fx%US%Z_to_m - want(i,j)) <= thr*abs(want(i,j)))) then
        i_bad = i ; j_bad = j
      endif
    endif
  enddo ; enddo
  if (i_bad > 0) call check_real(error, MLD(i_bad,j_bad)*fx%US%Z_to_m, want(i_bad,j_bad), thr=thr, rel=.true., &
                   more=label//" at i = "//to_string(i_bad - fx%G%isc + 1)//", j = "// &
                   to_string(j_bad - fx%G%jsc + 1)//" [m]")
end subroutine check_columns

! ----------------------------------------------------------------------------------------------------------------
!  Density difference
! ----------------------------------------------------------------------------------------------------------------

!> With the reference density that of the top layer, the density difference of layer k is 0.4 (k-1), so for a
!! difference of 0.6 kg m-3 the criterion is crossed halfway between layers 2 and 3, whose centers are at 1.5d and 2.5d,
!! so the mixed layer depth is 2d.
subroutine test_mld_surface(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), MLD(:,:) ! The layer thicknesses [H ~> m or kg m-2] and the mixed layer depth [Z ~> m]
  real :: d ! The height of each layer [m]
  integer :: is, js

  call test_fixture_init(fx, "mld_surface", eos_lines)
  call set_up(fx, EOS, h, tv, d)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(MLD(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0)
  call diagnoseMLDbyDensityDifference(-1, h, tv, 0.6*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      0.0, -1, -1, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 2.0*d, thr=1.0e-10, rel=.true., &
                  more="the mixed layer depth is where the density difference reaches 0.6 [m]")
  call check_real(error, MLD(is+3,js+2) * fx%US%Z_to_m, 2.0*d, thr=1.0e-10, rel=.true., &
                  more="the mixed layer depth is the same in the last column [m]")
  ! A smaller difference of 0.2 is crossed halfway between layers 1 and 2, at the interface between them.
  call diagnoseMLDbyDensityDifference(-1, h, tv, 0.2*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      0.0, -1, -1, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, d, thr=1.0e-10, rel=.true., &
                  more="the mixed layer depth for a difference of 0.2 is the first interface [m]")
  call test_fixture_end(fx)
end subroutine test_mld_surface

!> With a reference depth of d, the reference density is the mean of the top two layers, which is 0.2 kg m-3
!! more than that of the top layer, so the density differences of layers 2 to 5 are 0.2, 0.6, 1.0 and 1.4 kg m-3.  A
!! difference of 0.8 is crossed halfway between layers 3 and 4, whose centers are at 2.5d and 3.5d, so the mixed layer
!! depth is 3d.
subroutine test_mld_reference(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), MLD(:,:) ! The layer thicknesses [H ~> m or kg m-2] and the mixed layer depth [Z ~> m]
  real :: d ! The height of each layer [m]
  integer :: is, js

  call test_fixture_init(fx, "mld_reference", eos_lines)
  call set_up(fx, EOS, h, tv, d)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(MLD(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0)
  call diagnoseMLDbyDensityDifference(-1, h, tv, 0.8*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      d*fx%US%m_to_Z, -1, -1, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 3.0*d, thr=1.0e-10, rel=.true., &
                  more="the mixed layer depth relative to a reference depth [m]")
  call test_fixture_end(fx)
end subroutine test_mld_reference

!> If the density difference is never reached, the mixed layer depth is the depth of the center of the bottom
!! layer, which is 4.5d.  With a reference depth that is below the center of the bottom layer, the density of the
!! top layer is the reference (MOM_diagnose_MLD.F90 lines 136-138), so a difference of 0.6 kg m-3 gives 2d, as in
!! test_mld_surface.  The density of layer 2 as the reference would give 3d, and that of the bottom layer 4.5d.
subroutine test_mld_bottom(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), MLD(:,:) ! The layer thicknesses [H ~> m or kg m-2] and the mixed layer depth [Z ~> m]
  real :: d ! The height of each layer [m]
  integer :: is, js

  call test_fixture_init(fx, "mld_bottom", eos_lines)
  call set_up(fx, EOS, h, tv, d)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(MLD(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0)
  call diagnoseMLDbyDensityDifference(-1, h, tv, 10.0*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      0.0, -1, -1, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 4.5*d, thr=1.0e-10, rel=.true., &
                  more="the mixed layer depth when the whole column is mixed [m]")
  call diagnoseMLDbyDensityDifference(-1, h, tv, 0.6*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      10.0*d*fx%US%m_to_Z, -1, -1, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 2.0*d, thr=1.0e-10, rel=.true., &
                  more="the surface density is used with a reference depth below the column [m]")
  call test_fixture_end(fx)
end subroutine test_mld_bottom

!> With a reference depth of 0.75d, a quarter of the way from the center of layer 1 to that of layer 2, the reference
!! density is 1024.1 kg m-3, interpolated linearly between the centers as in MOM_diagnose_MLD.F90 lines 128-134.  The
!! density 0.2 kg m-3 more than this, 1024.3 kg m-3, is found by the same interpolation at 1.25d, so that is the mixed
!! layer depth for a difference of 0.2 kg m-3.  This fails until #231 is fixed: the density difference
!! of the top layer is taken as 0 (line 145) rather than -0.1 kg m-3, so the depth is interpolated between 0 at the
!! center of layer 1 and 0.3 kg m-3 at the center of layer 2, which gives 7d/6.  For a difference that tends to 0 the
!! depth would tend to the center of the top layer, above the reference depth.
subroutine test_mld_reference_top(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), MLD(:,:) ! The layer thicknesses [H ~> m or kg m-2] and the mixed layer depth [Z ~> m]
  real :: d ! The height of each layer [m]
  integer :: is, js

  call test_fixture_init(fx, "mld_reference_top", eos_lines)
  call set_up(fx, EOS, h, tv, d)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(MLD(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0)
  call diagnoseMLDbyDensityDifference(-1, h, tv, 0.2*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      (0.75*d)*fx%US%m_to_Z, -1, -1, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 1.25*d, thr=1.0e-10, rel=.true., &
                  more="the base between the top layer and the reference depth [m]"//issue_reftop)
  call test_fixture_end(fx)
end subroutine test_mld_reference_top

! ----------------------------------------------------------------------------------------------------------------
!  Mixing energy
! ----------------------------------------------------------------------------------------------------------------

!> The energy to mix a layer of thickness a and density rho_u over a layer of thickness b and density rho_l is
!! g (rho_l - rho_u) a b / 2 (derived by comparing the potential energies before and after mixing), so the energy
!! to mix the top layer (a = d) with a part of the second layer (b = x) is 0.5 g delta d x.  With a fraction x/d of
!! 0.4, 0.9 or 0.1, the mixed layer depths are d + x = 1.4d, 1.9d and 1.1d, to within the tolerance of 0.01 percent
!! of the energy used in the iteration.
subroutine test_energy_mld(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), MLD(:,:) ! The layer thicknesses [H ~> m or kg m-2] and the mixed layer depth [Z ~> m]
  real :: d, g ! The height of each layer [m] and the gravitational acceleration [m s-2]
  real :: frac(3) ! The fraction of the second layer that is mixed in each case [nondim]
  real :: E(3) ! The mixing energies [R Z3 T-2 ~> J m-2]
  integer :: n, is, js

  call test_fixture_init(fx, "mld_energy", eos_lines)
  call set_up(fx, EOS, h, tv, d)
  is = fx%G%isc ; js = fx%G%jsc
  g = fx%GV%g_Earth * (fx%US%L_to_m**2 * fx%US%s_to_T**2 / fx%US%Z_to_m)
  allocate(MLD(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0)
  frac(:) = [0.4, 0.9, 0.1]
  do n=1,3
    ! The mixing energy in J m-2, converted to internal units
    E(:) = 0.0
    E(1) = (0.5 * g * delta_rho * d * (frac(n) * d)) * (fx%US%kg_m3_to_R * fx%US%m_to_Z**3 / fx%US%s_to_T**2)
    E(2) = 10.0 * E(1) ; E(3) = 100.0 * E(1)
    call diagnoseMLDbyEnergy([-1, -1, -1], h, tv, fx%G, fx%GV, fx%US, E, [1, 5], fx%diag, MLD_out=MLD)
    call check_real(error, MLD(is,js) * fx%US%Z_to_m, (1.0 + frac(n)) * d, thr=2.0e-4, rel=.true., &
                    more="the energy mixed layer depth [m]")
    call check_real(error, MLD(is+2,js+1) * fx%US%Z_to_m, (1.0 + frac(n)) * d, thr=2.0e-4, rel=.true., &
                    more="the energy mixed layer depth of another column [m]")
  enddo
  ! The legacy iteration gives the same depth
  call diagnoseMLDbyEnergy([-1, -1, -1], h, tv, fx%G, fx%GV, fx%US, E, [1, 5], fx%diag, OM4_iteration=.true., &
                           MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 1.1*d, thr=2.0e-4, rel=.true., &
                  more="the legacy iteration gives the same mixed layer depth [m]")
  ! With enough energy to mix the whole column, the mixed layer is the whole column.
  E(1) = 1.0e6 * (fx%US%kg_m3_to_R * fx%US%m_to_Z**3 / fx%US%s_to_T**2)
  call diagnoseMLDbyEnergy([-1, -1, -1], h, tv, fx%G, fx%GV, fx%US, E, [1, 5], fx%diag, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 5.0*d, thr=1.0e-10, rel=.true., &
                  more="the mixed layer is the whole column with plenty of energy [m]")
  call test_fixture_end(fx)
end subroutine test_energy_mld

!> The mixed layer that grows upward from the bottom has the same energy to mix a given thickness as the top layer
!! with the dense water below it, because the energy of mixing two layers is symmetric in them.  So the thicknesses are
!! the same as those from the surface: E1 mixes 0.4d of layer 4 (1.4d), 2 E1 mixes 0.8d of it (1.8d), and 4 E1 mixes
!! all of layer 4 (2.5 E1) and then, with the 2d mixed layer 0.6 kg m-3 denser than layer 3, 0.2d of layer 3 (2.2d).
!! The energy of mixing is linear in the distance mixed, so the Newton iteration lands on these to round-off.  Only
!! the depth of the first energy is returned, so the energies are reordered to check the other two, which are never
!! 0 (see the module description).
subroutine test_energy_bottom(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), MLD(:,:) ! The layer thicknesses [H ~> m or kg m-2] and the mixed layer depth [Z ~> m]
  real :: d ! The height of each layer [m]
  real :: E1 ! The energy to mix 0.4d of layer 4 into layer 5 [R Z3 T-2 ~> J m-2]
  integer :: is, js

  call test_fixture_init(fx, "mld_energy_bottom", eos_lines)
  call set_up(fx, EOS, h, tv, d)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(MLD(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0)
  E1 = mixing_energy(fx, delta_rho, d, 0.4*d)
  call diagnoseMLDbyEnergy([-1, -1, -1], h, tv, fx%G, fx%GV, fx%US, [E1, 2.0*E1, 4.0*E1], [5, 1], fx%diag, &
                           MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 1.4*d, thr=1.0e-9, rel=.true., &
                  more="the thickness of the bottom mixed layer [m]")
  call diagnoseMLDbyEnergy([-1, -1, -1], h, tv, fx%G, fx%GV, fx%US, [2.0*E1, E1, 4.0*E1], [5, 1], fx%diag, &
                           MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 1.8*d, thr=1.0e-9, rel=.true., &
                  more="the thickness of the bottom mixed layer with the second energy [m]")
  call diagnoseMLDbyEnergy([-1, -1, -1], h, tv, fx%G, fx%GV, fx%US, [4.0*E1, 2.0*E1, E1], [5, 1], fx%diag, &
                           MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 2.2*d, thr=1.0e-9, rel=.true., &
                  more="the thickness of the bottom mixed layer with the third energy, which reaches layer 3 [m]")
  ! With enough energy to mix the whole column, the bottom mixed layer is the whole column.
  call diagnoseMLDbyEnergy([-1, -1, -1], h, tv, fx%G, fx%GV, fx%US, [1.0e6*E1, E1, E1], [5, 1], fx%diag, &
                           MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 5.0*d, thr=1.0e-9, rel=.true., &
                  more="the bottom mixed layer is the whole column with plenty of energy [m]")
  call test_fixture_end(fx)
end subroutine test_energy_bottom

! ----------------------------------------------------------------------------------------------------------------
!  Other states
! ----------------------------------------------------------------------------------------------------------------

!> Without an array of specific volumes the heights of the layers are H_to_Z times the thicknesses, in fully
!! non-Boussinesq mode as well, and the depths are the same multiples of that height.  In fully non-Boussinesq mode
!! the heights from the specific volumes differ from these by more than the tolerance, so the two are told apart.
subroutine test_dz_without_spv(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), MLD(:,:) ! The layer thicknesses [H ~> m or kg m-2] and the mixed layer depth [Z ~> m]
  real :: d, d_spv ! The height of each layer without and with specific volumes [m]
  real :: E1 ! The energy to mix 0.4d of the second layer into the first [R Z3 T-2 ~> J m-2]
  integer :: is, js

  call test_fixture_init(fx, "mld_no_spv", eos_lines)
  call set_up(fx, EOS, h, tv, d_spv)
  call set_up(fx, EOS, h, tv, d, use_SpV=.false.)
  call check(error, .not.allocated(tv%SpV_avg), more="the state has no specific volumes")
  if (.not.fx%GV%Boussinesq) call check(error, abs(d_spv - d) > 1.0e-3*d, &
      more="in non-Boussinesq mode the heights from the specific volumes differ from those from H_to_Z")
  is = fx%G%isc ; js = fx%G%jsc
  allocate(MLD(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0)
  call diagnoseMLDbyDensityDifference(-1, h, tv, 0.6*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      0.0, -1, -1, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 2.0*d, thr=1.0e-10, rel=.true., &
                  more="the density difference depth from heights without specific volumes [m]")
  E1 = mixing_energy(fx, delta_rho, d, 0.4*d)
  call diagnoseMLDbyEnergy([-1, -1, -1], h, tv, fx%G, fx%GV, fx%US, [E1, E1, E1], [1, 5], fx%diag, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 1.4*d, thr=1.0e-9, rel=.true., &
                  more="the energy depth from heights without specific volumes [m]")
  call diagnoseMLDbyEnergy([-1, -1, -1], h, tv, fx%G, fx%GV, fx%US, [E1, E1, E1], [5, 1], fx%diag, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 1.4*d, thr=1.0e-9, rel=.true., &
                  more="the bottom energy depth from heights without specific volumes [m]")
  call test_fixture_end(fx)
end subroutine test_dz_without_spv

!> Two columns differ from the others and one point is land.  Column A (i = 3, j = 2) has layers twice as thick, of
!! height 2d, and column B (i = 2, j = 3) has a temperature that falls by 4 degC per layer, so its density increases by
!! 0.8 kg m-3 per layer.  The point i = 4, j = 1 is land, where the energy routine returns 0 (MOM_diagnose_MLD.F90
!! line 386); the density difference routine does not use the mask, so its depth there is not checked.  Every point
!! of the computational domain is checked, so a depth taken from the wrong column would be caught.
!!  - Density difference of 0.6 kg m-3 from the surface: 2d, A 4d (the centers are at d, 3d, 5d), B 1.25d (three
!!    quarters of the way from the center of layer 1 to that of layer 2).
!!  - Density difference of 0.7 kg m-3 from a reference depth of 0.9d: the reference density is 0.16 kg m-3 more
!!    than the top layer (0.32 in B), so the differences of layers 2 to 4 are 0.24, 0.64 and 1.04 (0.48 and 1.28 for
!!    layers 2 and 3 in B), and the depths are 2.65d and, for B, 1.775d.  In A the reference depth is above the center
!!    of the top layer, so the top layer is the reference and the depth is 4.5d.  In each case the base is below the
!!    center of layer 2, so the density difference of the top layer is not used (see test_mld_reference_top).
!!  - The energy E1 = g 0.4 d (0.4d) / 2, from the surface or the bottom: 1.4d, A 2.2d (0.2d of a layer of 2d), and
!!    B 1.2d (0.2d of a layer 0.8 kg m-3 denser).
subroutine test_columns(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the land point is added
  real, allocatable :: h(:,:,:), MLD(:,:) ! The layer thicknesses [H ~> m or kg m-2] and the mixed layer depth [Z ~> m]
  real, allocatable :: want(:,:) ! The expected depths, or -1 where they are not checked [m]
  real :: d ! The height of each layer [m]
  real :: E1 ! The energy to mix 0.4d of the second layer into the first [R Z3 T-2 ~> J m-2]
  integer :: k, is, js, ia, ja, ib, jb, il, jl

  call test_fixture_init(fx, "mld_columns", eos_lines)
  call set_up(fx, EOS, h, tv, d)
  is = fx%G%isc ; js = fx%G%jsc
  ia = is + 2 ; ja = js + 1 ; ib = is + 1 ; jb = js + 2 ; il = is + 3 ; jl = js
  h(ia,ja,:) = 40.0*fx%GV%m_to_H
  do k=1,fx%GV%ke ; tv%T(ib,jb,k) = (20.0 - 4.0*real(k-1)) * fx%US%degC_to_C ; enddo
  allocate(MLD(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0)
  allocate(want(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0)
  call save_shared_grid(fx, gcopy)
  fx%G%mask2dT(il,jl) = 0.0

  call diagnoseMLDbyDensityDifference(-1, h, tv, 0.6*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      0.0, -1, -1, MLD_out=MLD)
  want(:,:) = 2.0*d ; want(ia,ja) = 4.0*d ; want(ib,jb) = 1.25*d ; want(il,jl) = -1.0
  call check_columns(error, fx, MLD, want, 1.0e-10, "the density difference depth from the surface")
  call diagnoseMLDbyDensityDifference(-1, h, tv, 0.7*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      (0.9*d)*fx%US%m_to_Z, -1, -1, MLD_out=MLD)
  want(:,:) = 2.65*d ; want(ia,ja) = 4.5*d ; want(ib,jb) = 1.775*d ; want(il,jl) = -1.0
  call check_columns(error, fx, MLD, want, 1.0e-10, "the density difference depth from a reference depth")

  E1 = mixing_energy(fx, delta_rho, d, 0.4*d)
  want(:,:) = 1.4*d ; want(ia,ja) = 2.2*d ; want(ib,jb) = 1.2*d ; want(il,jl) = 0.0
  call diagnoseMLDbyEnergy([-1, -1, -1], h, tv, fx%G, fx%GV, fx%US, [E1, E1, E1], [1, 5], fx%diag, MLD_out=MLD)
  call check_columns(error, fx, MLD, want, 1.0e-9, "the energy depth from the surface")
  call check_real(error, MLD(il,jl), 0.0, thr=0.0, more="the energy depth from the surface at the land point [Z ~> m]")
  call diagnoseMLDbyEnergy([-1, -1, -1], h, tv, fx%G, fx%GV, fx%US, [E1, E1, E1], [5, 1], fx%diag, MLD_out=MLD)
  call check_columns(error, fx, MLD, want, 1.0e-9, "the energy depth from the bottom")
  call check_real(error, MLD(il,jl), 0.0, thr=0.0, more="the energy depth from the bottom at the land point [Z ~> m]")

  call restore_shared_grid(fx, gcopy)
  call test_fixture_end(fx)
end subroutine test_columns

!> With the temperatures of layers 2 and 3 swapped, the densities of the layers are 1024, 1024.8, 1024.4, 1025.2 and
!! 1025.6 kg m-3, so layer 3 is lighter than layer 2.
!!  - A density difference of 0.6 kg m-3 is first crossed between the centers of layers 1 and 2, at 1.25d.  The
!!    difference falls below 0.6 in layer 3 and is crossed again between layers 3 and 4 (at 2.75d), but the first
!!    crossing is kept.
!!  - A density difference of 1.0 kg m-3 is not crossed in layer 2 (0.8) or layer 3 (0.4), where the density falls,
!!    and is crossed three quarters of the way from the center of layer 3 to that of layer 4 (1.2), at 3.25d.
!!  - From the surface, mixing all of layers 1 and 2 (0.8 kg m-3 apart) takes g 0.8 d d / 2 = 0.4 g d^2, giving a
!!    mixed layer of 1024.4 kg m-3, the density of layer 3, which is mixed in without energy.  Mixing a distance x
!!    of layer 4, 0.8 kg m-3 denser, into the 3d mixed layer takes g 0.8 (3d) x / 2, so an energy of 0.7 g d^2 mixes
!!    x = d/4, to 3.25d.
subroutine test_inversion(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), MLD(:,:) ! The layer thicknesses [H ~> m or kg m-2] and the mixed layer depth [Z ~> m]
  real :: d ! The height of each layer [m]
  real :: E ! The mixing energy [R Z3 T-2 ~> J m-2]
  real :: T2 ! The temperature of layer 2 [C ~> degC]
  integer :: is, js

  call test_fixture_init(fx, "mld_inversion", eos_lines)
  call set_up(fx, EOS, h, tv, d)
  is = fx%G%isc ; js = fx%G%jsc
  T2 = tv%T(is,js,2)
  tv%T(:,:,2) = tv%T(:,:,3) ; tv%T(:,:,3) = T2
  allocate(MLD(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0)
  call diagnoseMLDbyDensityDifference(-1, h, tv, 0.6*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      0.0, -1, -1, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 1.25*d, thr=1.0e-10, rel=.true., &
                  more="the first crossing of the density difference is kept below an inversion [m]")
  call diagnoseMLDbyDensityDifference(-1, h, tv, 1.0*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      0.0, -1, -1, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 3.25*d, thr=1.0e-10, rel=.true., &
                  more="the density difference is crossed below the layer that is lighter than the one above [m]")
  E = mixing_energy(fx, 0.8, d, d) + mixing_energy(fx, 0.8, 3.0*d, 0.25*d)
  call diagnoseMLDbyEnergy([-1, -1, -1], h, tv, fx%G, fx%GV, fx%US, [E, E, E], [1, 5], fx%diag, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 3.25*d, thr=1.0e-9, rel=.true., &
                  more="the energy depth through a layer that is lighter than the one above [m]")
  call test_fixture_end(fx)
end subroutine test_inversion

!> With the WRIGHT_FULL equation of state, whose density depends on pressure, the energy routine finds the densities
!! at the surface pressure when the mixed layer grows from the surface, and at the bottom pressure, the weight of the
!! column, when it grows from the bottom (MOM_diagnose_MLD.F90 lines 372-379).  The energy to mix 0.4d of the layer
!! next to the boundary layer into it is set from the density difference of those two layers at that pressure, so
!! the expected depth is 1.4d in both directions.  At the other pressure the difference of the densities differs by
!! much more than the tolerance, so a wrong reference pressure would be caught.
subroutine test_energy_pressure(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), MLD(:,:) ! The layer thicknesses [H ~> m or kg m-2] and the mixed layer depth [Z ~> m]
  real :: d ! The height of each layer [m]
  real :: p_bot ! The pressure at the bottom, from the weight of the column [R L2 T-2 ~> Pa]
  real :: drho_top(2), drho_bot(2) ! The density differences of layers 2 and 1 and of layers 5 and 4 at the surface
                                   ! pressure (1) and at the bottom pressure (2) [kg m-3]
  real :: E ! The mixing energy [R Z3 T-2 ~> J m-2]
  integer :: is, js, nz

  call test_fixture_init(fx, "mld_energy_pressure", wright_lines)
  call set_up(fx, EOS, h, tv, d)
  is = fx%G%isc ; js = fx%G%jsc ; nz = fx%GV%ke
  allocate(MLD(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=-1.0)
  p_bot = fx%GV%g_Earth * (real(nz) * (h(is,js,1) * fx%GV%H_to_RZ))
  drho_top(1) = density_of(fx, tv, is, js, 2, 0.0) - density_of(fx, tv, is, js, 1, 0.0)
  drho_top(2) = density_of(fx, tv, is, js, 2, p_bot) - density_of(fx, tv, is, js, 1, p_bot)
  drho_bot(1) = density_of(fx, tv, is, js, nz, 0.0) - density_of(fx, tv, is, js, nz-1, 0.0)
  drho_bot(2) = density_of(fx, tv, is, js, nz, p_bot) - density_of(fx, tv, is, js, nz-1, p_bot)
  call check(error, abs(drho_top(2) - drho_top(1)) > 1.0e-6*drho_top(1), &
             more="the density difference of the top layers depends on pressure by more than the tolerance")
  call check(error, abs(drho_bot(2) - drho_bot(1)) > 1.0e-6*drho_bot(2), &
             more="the density difference of the bottom layers depends on pressure by more than the tolerance")

  E = mixing_energy(fx, drho_top(1), d, 0.4*d)
  call diagnoseMLDbyEnergy([-1, -1, -1], h, tv, fx%G, fx%GV, fx%US, [E, E, E], [1, 5], fx%diag, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 1.4*d, thr=1.0e-9, rel=.true., &
                  more="the energy depth from the surface with the densities at the surface pressure [m]")
  E = mixing_energy(fx, drho_bot(2), d, 0.4*d)
  call diagnoseMLDbyEnergy([-1, -1, -1], h, tv, fx%G, fx%GV, fx%US, [E, E, E], [5, 1], fx%diag, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 1.4*d, thr=1.0e-9, rel=.true., &
                  more="the energy depth from the bottom with the densities at the bottom pressure [m]")
  call check_real(error, MLD(fx%G%iec,fx%G%jec) * fx%US%Z_to_m, 1.4*d, thr=1.0e-9, rel=.true., &
                  more="the energy depth from the bottom pressure in another column [m]")
  call test_fixture_end(fx)
end subroutine test_energy_pressure

!> The density of the water of layer k at point (i,j) at a pressure [kg m-3]
real function density_of(fx, tv, i, j, k, p)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(thermo_var_ptrs),   intent(in) :: tv !< The thermodynamic state
  integer,                 intent(in) :: i  !< The i-index of the point
  integer,                 intent(in) :: j  !< The j-index of the point
  integer,                 intent(in) :: k  !< The layer
  real,                    intent(in) :: p  !< The pressure [R L2 T-2 ~> Pa]
  real :: rho ! The density [R ~> kg m-3]

  call calculate_density(tv%T(i,j,k), tv%S(i,j,k), p, rho, tv%eqn_of_state)
  density_of = rho * fx%US%R_to_kg_m3
end function density_of

end module MOM_diagnose_MLD_tests
