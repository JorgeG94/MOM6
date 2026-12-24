! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics that are posted by the mixed layer depth routines.
!!
!! The mixed layer depth routines do not register diagnostics, but are given the ids of diagnostics that are registered
!! by their callers, so these tests register diagnostics of their own, and the drivers that run them request them.
!! FMS stops a program that registers a requested diagnostic twice, and the posted values can only be read back from
!! the file that is written when the diagnostics manager is closed, so each driver has a single test that registers
!! diagnostics.  The driver test_MOM_diagnose_MLD_diags runs test_mld_diags, which posts the diagnostics without reading
!! them back and checks the mixed layer depths that are returned, and test_reference_pressure, which registers nothing.
!! The drivers test_MOM_diagnose_MLD_diags_readback, _bottom and _n2ref each run one test that posts each diagnostic
!! once, closes the diagnostics manager and reads the values back from the file (written in single precision), so the
!! posted values are checked to a relative tolerance of 1e-7.  The bottom and n2ref drivers check source bugs and fail
!! until those are fixed, so they are kept apart from the checks that pass.
!!
!! Most tests use 5 layers of the same height d (20 m) with the linear equation of state rho = 1000 - 0.2 T + 0.8 S,
!! a temperature that falls by 2 degC per layer from 20 degC at the top and a salinity of 35 ppt, so that the density
!! increases by 0.4 kg m-3 per layer from 1024 kg m-3 in the top layer.  The tests of the reference pressures use the
!! WRIGHT_FULL equation of state, whose density depends on pressure, with the same temperatures and salinity in layers
!! of 10, 40, 50, 60 and 80 m, and compare with values that are found from the definitions of the diagnostics with
!! calculate_density.  The single-column cases of MOM_diagnose_MLD_tests (the depth from the surface and from a
!! reference depth, a column that is mixed to the bottom, and the energy depth of the first energy) are not repeated
!! here except where a diagnostic is posted along with them.
!!
!! Some paths of diagnoseMLDbyDensityDifference read values that are never set, so they are not tested:
!!  - With one layer the k-loop does not run, so the squared depth (MLD2, set only at MOM_diagnose_MLD.F90 line 213)
!!    is posted without being set.
!!  - With a reference depth that is above the center of the top layer (lines 118-121) or below the center of the
!!    bottom layer (lines 136-138), H_subML is never set before line 182 adds to it, so the pressure of the
!!    stratification (line 221) is not set when id_N2subML is given.
!! In the branch where the reference depth is above the center of the top layer the reference depth diagnostic is 0
!! (line 107) while the density used is that of the top layer at the reference pressure.  Whether this should be the
!! reference depth, the center of the top layer or the surface is not clear from the code (0 is also posted when the
!! reference depth is below the column and the top layer is used), so the reference depth there is not checked.
module MOM_diagnose_MLD_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, register_diag_field, diag_mediator_end
use MOM_diag_mediator_tests, only : read_var, missing
use MOM_diagnose_MLD, only : diagnoseMLDbyDensityDifference, diagnoseMLDbyEnergy
use MOM_EOS, only : EOS_type, EOS_init, calculate_density
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real, fail
use MOM_time_manager, only : time_type, set_time
use MOM_variables, only : thermo_var_ptrs
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_readback_tests, collect_bottom_tests, collect_n2ref_tests
public :: readback_diagnostics, bottom_diagnostics, n2ref_diagnostics

character(len=60), parameter :: eos_lines(4) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8'] !< The parameters of the linear equation of state
!> The parameters of a pressure-dependent equation of state
character(len=60), parameter :: wright_lines(1) = [ character(len=60) :: 'EQN_OF_STATE = "WRIGHT_FULL"' ]
real, parameter :: wright_h(5) = [ 10.0, 40.0, 50.0, 60.0, 80.0 ] !< The thicknesses of the layers with the
                                                    !! WRIGHT_FULL equation of state [m]
real, parameter :: z_ref_w = 20.0 !< The reference depth with the WRIGHT_FULL equation of state, between the centers
                                  !! of layers 1 and 2 (5 m and 30 m) [m]
real, parameter :: drho_w = 0.4   !< The density difference with the WRIGHT_FULL equation of state [kg m-3]
real, parameter :: dz_N2_w = 50.0 !< The distance for the stratification with the WRIGHT_FULL equation of state [m]
integer, parameter :: land_i = 2  !< The i-index of the land point of the read-back test, from 1 at the first
                                  !! point of the computational domain
integer, parameter :: land_j = 2  !< The j-index of the land point of the read-back test, from 1 at the first
                                  !! point of the computational domain
!> The note for the check that the squared depth bug makes fail
character(len=*), parameter :: issue_mldsq = " (#229: MOM_diagnose_MLD.F90 sets MLD2 inside the k-loop at " // &
    "line 213, before the depth of a column that is mixed to the bottom is set at line 217, so it is posted as 0)"
!> The note for the check that the stratification pressure bug makes fail
character(len=*), parameter :: issue_n2pref = " (#230: with a reference depth, MOM_diagnose_MLD.F90 line " // &
    "135 starts H_subML at h(kref) rather than h(1) as line 164 does, so the pressure of the stratification at " // &
    "line 221 is too deep by h(kref) - h(1))"

contains

!> Collect the tests of the mixed layer depth diagnostics that do not read the posted values back
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("mixed layer depth diagnostics", test_mld_diags), &
            new_unittest("mixed layer depth at the pressure of a reference depth", test_reference_pressure) ]
end subroutine collect_tests

!> Collect the test that reads back the posted mixed layer depth diagnostics
subroutine collect_readback_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("read back the mixed layer depth diagnostics", test_readback) ]
end subroutine collect_readback_tests

!> Collect the test that reads back the squared depth of a column that is mixed to the bottom
subroutine collect_bottom_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("read back the squared depth of a column mixed to the bottom", test_bottom_mldsq) ]
end subroutine collect_bottom_tests

!> Collect the test that reads back the stratification below a mixed layer found from a reference depth
subroutine collect_n2ref_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("read back the stratification with a reference depth", test_n2_reference) ]
end subroutine collect_n2ref_tests

!> The diagnostics that the driver of test_readback requests
function readback_diagnostics() result(fields)
  character(len=60) :: fields(22) !< The diagnostics, as module:field

  fields(:) = [ character(len=60) :: 'ocean_model:MLD_lin', 'ocean_model:N2_lin', 'ocean_model:MLD_sq_lin', &
      'ocean_model:ref_rho_lin', 'ocean_model:MLD_lref', 'ocean_model:N2_lref', 'ocean_model:MLD_sq_lref', &
      'ocean_model:ref_z_lref', 'ocean_model:ref_rho_lref', 'ocean_model:MLD_en1', 'ocean_model:MLD_en2', &
      'ocean_model:MLD_en3', 'ocean_model:MLD_wsrf', 'ocean_model:N2_wsrf', 'ocean_model:MLD_sq_wsrf', &
      'ocean_model:ref_rho_wsrf', 'ocean_model:MLD_wref', 'ocean_model:MLD_sq_wref', 'ocean_model:ref_z_wref', &
      'ocean_model:ref_rho_wref', 'ocean_model:MLD_wtop', 'ocean_model:ref_rho_wtop' ]
end function readback_diagnostics

!> The diagnostics that the driver of test_bottom_mldsq requests
function bottom_diagnostics() result(fields)
  character(len=60) :: fields(2) !< The diagnostics, as module:field

  fields(:) = [ character(len=60) :: 'ocean_model:MLD_bot', 'ocean_model:MLD_sq_bot' ]
end function bottom_diagnostics

!> The diagnostics that the driver of test_n2_reference requests
function n2ref_diagnostics() result(fields)
  character(len=60) :: fields(2) !< The diagnostics, as module:field

  fields(:) = [ character(len=60) :: 'ocean_model:MLD_n2ref', 'ocean_model:N2_n2ref' ]
end function n2ref_diagnostics

!> Set up the state with 5 layers of 20 m (or the equivalent), the linear equation of state and temperatures that
!! fall by 2 degC per layer.  The height of the layers [m] is returned.
subroutine set_linear_state(fx, EOS, h, tv, d)
  type(test_fixture_type), intent(in)  :: fx  !< The model setup, with the linear equation of state
  type(EOS_type), target,  intent(out) :: EOS !< The equation of state
  real, allocatable,       intent(out) :: h(:,:,:) !< The layer thicknesses [H ~> m or kg m-2]
  type(thermo_var_ptrs),   intent(out) :: tv  !< The thermodynamic state
  real,                    intent(out) :: d   !< The height of each layer [m]
  integer :: k, isd, ied, jsd, jed

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  call EOS_init(fx%PF, EOS, fx%US)
  allocate(h(isd:ied,jsd:jed,5), source=20.0*fx%GV%m_to_H)
  allocate(tv%T(isd:ied,jsd:jed,5), source=0.0)
  allocate(tv%S(isd:ied,jsd:jed,5), source=35.0*fx%US%ppt_to_S)
  do k=1,5 ; tv%T(:,:,k) = (20.0 - 2.0*real(k-1)) * fx%US%degC_to_C ; enddo
  tv%eqn_of_state => EOS
  d = (20.0*fx%GV%m_to_H * fx%GV%H_to_Z) * fx%US%Z_to_m
end subroutine set_linear_state

!> Set up the state with the WRIGHT_FULL equation of state, the layer thicknesses wright_h, and the same temperatures
!! and salinity as the linear state.  The heights of the layers that the diagnostics use [m] are returned.
subroutine set_wright_state(fx, EOS, h, tv, hm)
  type(test_fixture_type), intent(in)  :: fx  !< The model setup, with the WRIGHT_FULL equation of state
  type(EOS_type), target,  intent(out) :: EOS !< The equation of state
  real, allocatable,       intent(out) :: h(:,:,:) !< The layer thicknesses [H ~> m or kg m-2]
  type(thermo_var_ptrs),   intent(out) :: tv  !< The thermodynamic state
  real,                    intent(out) :: hm(5) !< The heights of the layers [m]
  integer :: k, isd, ied, jsd, jed

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  call EOS_init(fx%PF, EOS, fx%US)
  allocate(h(isd:ied,jsd:jed,5), source=0.0)
  allocate(tv%T(isd:ied,jsd:jed,5), source=0.0)
  allocate(tv%S(isd:ied,jsd:jed,5), source=35.0*fx%US%ppt_to_S)
  do k=1,5
    h(:,:,k) = wright_h(k) * fx%GV%m_to_H
    tv%T(:,:,k) = (20.0 - 2.0*real(k-1)) * fx%US%degC_to_C
    hm(k) = (h(fx%G%isc,fx%G%jsc,k) * fx%GV%H_to_Z) * fx%US%Z_to_m
  enddo
  tv%eqn_of_state => EOS
end subroutine set_wright_state

!> The depths of the centers of the layers [m]
function layer_centers(hm) result(zc)
  real, intent(in) :: hm(:) !< The heights of the layers [m]
  real :: zc(size(hm))      !< The depths of the centers of the layers [m]
  integer :: k

  zc(1) = 0.5 * hm(1)
  do k=2,size(hm) ; zc(k) = zc(k-1) + 0.5 * (hm(k-1) + hm(k)) ; enddo
end function layer_centers

!> The pressure of the Boussinesq reference density at a depth [R L2 T-2 ~> Pa]
real function pressure_at(fx, z)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: z  !< The depth [m]

  pressure_at = fx%GV%Rho0 * (fx%GV%g_Earth * (z * fx%US%m_to_Z))
end function pressure_at

!> The density of the water of layer k at point (i,j) at a pressure [kg m-3]
real function density_at(fx, tv, i, j, k, p)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(thermo_var_ptrs),   intent(in) :: tv !< The thermodynamic state
  integer,                 intent(in) :: i  !< The i-index of the point
  integer,                 intent(in) :: j  !< The j-index of the point
  integer,                 intent(in) :: k  !< The layer
  real,                    intent(in) :: p  !< The pressure [R L2 T-2 ~> Pa]
  real :: rho ! The density [R ~> kg m-3]

  call calculate_density(tv%T(i,j,k), tv%S(i,j,k), p, rho, tv%eqn_of_state)
  density_at = rho * fx%US%R_to_kg_m3
end function density_at

!> The mixed layer depth from the definition of the density difference criterion: the depth at which the density,
!! interpolated linearly in depth between the centers of the layers, first exceeds the reference density by drho.  The
!! reference density is the density interpolated in the same way to the reference depth, or that of the top layer if
!! the reference depth is above the center of the top layer, and all of the densities are at the pressure p_ref.
subroutine definition_mld(fx, tv, i, j, hm, z_ref, p_ref, drho, mld, rho_ref, k_base)
  type(test_fixture_type), intent(in)  :: fx      !< The model setup
  type(thermo_var_ptrs),   intent(in)  :: tv      !< The thermodynamic state
  integer,                 intent(in)  :: i       !< The i-index of the column
  integer,                 intent(in)  :: j       !< The j-index of the column
  real,                    intent(in)  :: hm(:)   !< The heights of the layers [m]
  real,                    intent(in)  :: z_ref   !< The reference depth [m]
  real,                    intent(in)  :: p_ref   !< The reference pressure [R L2 T-2 ~> Pa]
  real,                    intent(in)  :: drho    !< The density difference [kg m-3]
  real,                    intent(out) :: mld     !< The mixed layer depth [m]
  real,                    intent(out) :: rho_ref !< The reference density [kg m-3]
  integer,                 intent(out) :: k_base  !< The layer whose center is the first below the base, or one more
                                                  !! than the number of layers if the criterion is not met
  real :: zc(size(hm)), rho(size(hm)) ! The depths of the layer centers [m] and the densities [kg m-3]
  integer :: k, nz

  nz = size(hm)
  zc(:) = layer_centers(hm)
  do k=1,nz ; rho(k) = density_at(fx, tv, i, j, k, p_ref) ; enddo
  rho_ref = rho(1)
  do k=2,nz ; if ((z_ref > zc(k-1)) .and. (z_ref <= zc(k))) &
    rho_ref = rho(k-1) + (rho(k) - rho(k-1)) * ((z_ref - zc(k-1)) / (zc(k) - zc(k-1)))
  enddo
  mld = zc(nz) ; k_base = nz + 1
  do k=2,nz
    if (rho(k) - rho_ref >= drho) then
      mld = zc(k-1) + (zc(k) - zc(k-1)) * ((drho - (rho(k-1) - rho_ref)) / (rho(k) - rho(k-1)))
      k_base = k
      exit
    endif
  enddo
end subroutine definition_mld

!> The stratification between the centers of layers k and k+1, from the difference of their densities at the
!! pressure of the depth halfway between those centers, with the Boussinesq reference density [s-2]
real function definition_N2(fx, tv, i, j, hm, k)
  type(test_fixture_type), intent(in) :: fx    !< The model setup
  type(thermo_var_ptrs),   intent(in) :: tv    !< The thermodynamic state
  integer,                 intent(in) :: i     !< The i-index of the column
  integer,                 intent(in) :: j     !< The j-index of the column
  real,                    intent(in) :: hm(:) !< The heights of the layers [m]
  integer,                 intent(in) :: k     !< The upper of the two layers
  real :: zc(size(hm)) ! The depths of the layer centers [m]
  real :: p_mid ! The pressure halfway between the centers [R L2 T-2 ~> Pa]
  real :: g, rho0 ! The gravitational acceleration [m s-2] and the reference density [kg m-3]

  zc(:) = layer_centers(hm)
  p_mid = pressure_at(fx, 0.5 * (zc(k) + zc(k+1)))
  g = fx%GV%g_Earth * (fx%US%L_to_m**2 * fx%US%s_to_T**2 / fx%US%Z_to_m)
  rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  definition_N2 = (g * (density_at(fx, tv, i, j, k+1, p_mid) - density_at(fx, tv, i, j, k, p_mid))) / &
                  (rho0 * (zc(k+1) - zc(k)))
end function definition_N2

!> The diagnostics are posted from every density difference branch and from the energy routine, and the depths that
!! are returned are checked (the posted values are read back in test_readback).
subroutine test_mld_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), MLD_on(:,:), MLD_off(:,:), MLD2(:,:) ! The layer thicknesses [H ~> m or kg m-2] and
                         ! the mixed layer depths with and without the diagnostics [Z ~> m]
  real :: d, g ! The height of each layer [m] and the gravitational acceleration [m s-2]
  real :: E(3) ! The mixing energies [R Z3 T-2 ~> J m-2]
  integer :: id_mld, id_n2, id_sq, id_rz, id_rr, id_e(3)
  integer :: isd, ied, jsd, jed, is, js

  call test_fixture_init(fx, "mld_diags", eos_lines)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; is = fx%G%isc ; js = fx%G%jsc
  call set_linear_state(fx, EOS, h, tv, d)
  g = fx%GV%g_Earth * (fx%US%L_to_m**2 * fx%US%s_to_T**2 / fx%US%Z_to_m)
  allocate(MLD_on(isd:ied,jsd:jed), source=-1.0)
  allocate(MLD_off(isd:ied,jsd:jed), source=-2.0)
  allocate(MLD2(isd:ied,jsd:jed), source=-3.0)

  id_mld = register_diag_field('ocean_model', 'MLD_t', fx%diag%axesT1, fx%Time, 'Test mixed layer depth', 'm', &
                               conversion=fx%US%Z_to_m)
  id_n2 = register_diag_field('ocean_model', 'N2_t', fx%diag%axesT1, fx%Time, 'Test stratification', 's-2', &
                              conversion=fx%US%s_to_T**2)
  id_sq = register_diag_field('ocean_model', 'MLD_sq_t', fx%diag%axesT1, fx%Time, 'Test squared depth', 'm2', &
                              conversion=fx%US%Z_to_m**2)
  id_rz = register_diag_field('ocean_model', 'ref_z_t', fx%diag%axesT1, fx%Time, 'Test reference depth', 'm', &
                              conversion=fx%US%Z_to_m)
  id_rr = register_diag_field('ocean_model', 'ref_rho_t', fx%diag%axesT1, fx%Time, 'Test reference density', &
                              'kg m-3', conversion=fx%US%R_to_kg_m3)
  id_e(1) = register_diag_field('ocean_model', 'MLD_e1_t', fx%diag%axesT1, fx%Time, 'Test energy depth 1', 'm', &
                                conversion=fx%US%Z_to_m)
  id_e(2) = register_diag_field('ocean_model', 'MLD_e2_t', fx%diag%axesT1, fx%Time, 'Test energy depth 2', 'm', &
                                conversion=fx%US%Z_to_m)
  id_e(3) = register_diag_field('ocean_model', 'MLD_e3_t', fx%diag%axesT1, fx%Time, 'Test energy depth 3', 'm', &
                                conversion=fx%US%Z_to_m)
  call check(error, (id_mld > 0) .and. (id_n2 > 0) .and. (id_sq > 0) .and. (id_rz > 0) .and. (id_rr > 0), &
             more="the density difference diagnostics are registered")
  call check(error, all(id_e > 0), more="the energy diagnostics are registered")

  call enable_averaging(1800.0*fx%US%s_to_T, fx%Time, fx%diag)
  ! The surface density is the reference.  The base of the mixed layer (2.0d) is found in layer 3, so the
  ! stratification is taken from the center of layer 4 over whole layers until at least 1.2d is spanned, which is
  ! between the centers of layers 4 and 5.
  call diagnoseMLDbyDensityDifference(id_mld, h, tv, 0.6*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      0.0, id_rz, id_rr, id_N2subML=id_n2, id_MLDsq=id_sq, &
                                      dz_subML=(1.2*d)*fx%US%m_to_Z, MLD_out=MLD_on)
  call check_real(error, MLD_on(is,js) * fx%US%Z_to_m, 2.0*d, thr=1.0e-10, rel=.true., &
                  more="the mixed layer depth with the diagnostics [m]")
  ! A regression guard: the diagnostics only gate the posts and the stratification, which does not feed the depth.
  call diagnoseMLDbyDensityDifference(-1, h, tv, 0.6*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      0.0, -1, -1, MLD_out=MLD_off)
  call check_real(error, MLD_off(is,js) * fx%US%Z_to_m, MLD_on(is,js) * fx%US%Z_to_m, thr=0.0, &
                  more="regression guard: the mixed layer depth is the same without the diagnostics [m]")
  ! A reference depth, with diagnostics of the reference depth and density.
  call diagnoseMLDbyDensityDifference(id_mld, h, tv, 0.8*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      d*fx%US%m_to_Z, id_rz, id_rr, id_N2subML=id_n2, id_MLDsq=id_sq, &
                                      dz_subML=(1.2*d)*fx%US%m_to_Z, MLD_out=MLD2)
  call check_real(error, MLD2(is,js) * fx%US%Z_to_m, 3.0*d, thr=1.0e-10, rel=.true., &
                  more="the mixed layer depth with a reference depth and diagnostics [m]")
  ! A distance for the stratification that is longer than the water below the mixed layer finds no stratification,
  ! but does not change the mixed layer depth.
  call diagnoseMLDbyDensityDifference(id_mld, h, tv, 0.6*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      0.0, id_rz, id_rr, id_N2subML=id_n2, dz_subML=(3.0*d)*fx%US%m_to_Z, &
                                      MLD_out=MLD2)
  call check_real(error, MLD2(is,js) * fx%US%Z_to_m, 2.0*d, thr=1.0e-10, rel=.true., &
                  more="the mixed layer depth with a long stratification distance [m]")
  ! A density difference larger than the contrast of the whole column (1.6 kg m-3) is never reached, so the depth is
  ! that of the center of the bottom layer, 4.5d.  The squared depth that is posted with it is read back in
  ! test_bottom_mldsq.
  call diagnoseMLDbyDensityDifference(id_mld, h, tv, 2.0*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      0.0, id_rz, id_rr, id_MLDsq=id_sq, MLD_out=MLD2)
  call check_real(error, MLD2(is,js) * fx%US%Z_to_m, 4.5*d, thr=1.0e-10, rel=.true., &
                  more="the mixed layer depth when mixing reaches the bottom layer [m]")
  ! A reference depth that is above the center of the top layer uses the density of the top layer.  The
  ! stratification is not requested, as H_subML is not set in this branch.
  call diagnoseMLDbyDensityDifference(-1, h, tv, 0.6*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      (0.25*d)*fx%US%m_to_Z, -1, -1, MLD_out=MLD2)
  call check_real(error, MLD2(is,js) * fx%US%Z_to_m, 2.0*d, thr=1.0e-10, rel=.true., &
                  more="a reference depth that is above the center of the top layer gives the surface density [m]")

  ! The energy diagnostics.  Mixing a homogeneous layer of thickness D1 with a distance X of a layer that is denser
  ! by drho raises the potential energy by g drho D1 X / 2, which is linear in X, so the Newton iteration lands on the
  ! answer to round-off.  E(1) mixes 0.4d of layer 2 (1.4d), E(2) = 2 E(1) mixes 0.8d of it (1.8d), and E(3) = 4 E(1)
  ! mixes all of layer 2 (2.5 E(1)) and then, with the 2d mixed layer 0.6 kg m-3 lighter than layer 3, 0.2d of
  ! layer 3 (2.2d).  Only the depth of the first energy is returned, so the energies are reordered.
  E(1) = (0.5 * g * 0.4 * d * (0.4 * d)) * (fx%US%kg_m3_to_R * fx%US%m_to_Z**3 / fx%US%s_to_T**2)
  E(2) = 2.0*E(1) ; E(3) = 4.0*E(1)
  call diagnoseMLDbyEnergy(id_e, h, tv, fx%G, fx%GV, fx%US, E, [1, 5], fx%diag, MLD_out=MLD_on)
  call check_real(error, MLD_on(is,js) * fx%US%Z_to_m, 1.4*d, thr=1.0e-10, rel=.true., &
                  more="the energy mixed layer depth with the diagnostics [m]")
  ! A regression guard: the diagnostics only gate the posts.
  call diagnoseMLDbyEnergy([-1, -1, -1], h, tv, fx%G, fx%GV, fx%US, E, [1, 5], fx%diag, MLD_out=MLD_off)
  call check_real(error, MLD_off(is,js) * fx%US%Z_to_m, MLD_on(is,js) * fx%US%Z_to_m, thr=0.0, &
                  more="regression guard: the energy mixed layer depth is the same without the diagnostics [m]")
  call diagnoseMLDbyEnergy([-1, -1, -1], h, tv, fx%G, fx%GV, fx%US, [E(2), E(1), E(3)], [1, 5], fx%diag, &
                           MLD_out=MLD2)
  call check_real(error, MLD2(is,js) * fx%US%Z_to_m, 1.8*d, thr=1.0e-10, rel=.true., &
                  more="the energy mixed layer depth of the second energy [m]")
  call diagnoseMLDbyEnergy([-1, -1, -1], h, tv, fx%G, fx%GV, fx%US, [E(3), E(2), E(1)], [1, 5], fx%diag, &
                           MLD_out=MLD2)
  call check_real(error, MLD2(is,js) * fx%US%Z_to_m, 2.2*d, thr=1.0e-10, rel=.true., &
                  more="the energy mixed layer depth of the third energy, which reaches the third layer [m]")
  call disable_averaging(fx%diag)

  deallocate(tv%T, tv%S)
  call test_fixture_end(fx)
end subroutine test_mld_diags

!> With the WRIGHT_FULL equation of state, whose density depends on pressure, and a reference depth of 20 m, all of
!! the densities are found at the pressure of the reference depth, so the mixed layer depth is checked against the
!! depth from the definition of the criterion at that pressure.  The expected depth changes with the reference
!! pressure by much more than the tolerance, so a wrong reference pressure would be caught.
subroutine test_reference_pressure(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), MLD(:,:) ! The layer thicknesses [H ~> m or kg m-2] and the mixed layer depth [Z ~> m]
  real :: hm(5) ! The heights of the layers [m]
  real :: mld_want, mld_surf, mld_deep ! The expected depths at the reference pressure, at the surface pressure and
                                       ! at the pressure of twice the reference depth [m]
  real :: rho_ref ! The reference density [kg m-3]
  integer :: is, js, k_base, k_tmp

  call test_fixture_init(fx, "mld_ref_pressure", wright_lines)
  is = fx%G%isc ; js = fx%G%jsc
  call set_wright_state(fx, EOS, h, tv, hm)
  allocate(MLD(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=-1.0)

  call definition_mld(fx, tv, is, js, hm, z_ref_w, pressure_at(fx, z_ref_w), drho_w, mld_want, rho_ref, k_base)
  call check(error, k_base == 3, more="the base of the mixed layer is between the centers of layers 2 and 3")
  call definition_mld(fx, tv, is, js, hm, z_ref_w, 0.0, drho_w, mld_surf, rho_ref, k_tmp)
  call definition_mld(fx, tv, is, js, hm, z_ref_w, pressure_at(fx, 2.0*z_ref_w), drho_w, mld_deep, rho_ref, k_tmp)
  call check(error, min(abs(mld_surf - mld_want), abs(mld_deep - mld_want)) > 1.0e-6*mld_want, &
             more="the expected depth changes with the reference pressure by more than the tolerance")

  call diagnoseMLDbyDensityDifference(-1, h, tv, drho_w*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      z_ref_w*fx%US%m_to_Z, -1, -1, MLD_out=MLD)
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, mld_want, thr=1.0e-10, rel=.true., &
                  more="the mixed layer depth from the densities at the pressure of the reference depth [m]")
  call check_real(error, MLD(fx%G%iec,fx%G%jec) * fx%US%Z_to_m, mld_want, thr=1.0e-10, rel=.true., &
                  more="the mixed layer depth from a reference depth in another column [m]")

  deallocate(tv%T, tv%S)
  call test_fixture_end(fx)
end subroutine test_reference_pressure

!> Register a diagnostic at tracer points without layers, for these tests
integer function register_t1(fx, name, units, conversion)
  type(test_fixture_type), intent(in) :: fx         !< The model setup
  character(len=*),        intent(in) :: name       !< The name of the diagnostic
  character(len=*),        intent(in) :: units      !< The units of the diagnostic
  real,                    intent(in) :: conversion !< The conversion to the units of the diagnostic [various]

  register_t1 = register_diag_field('ocean_model', name, fx%diag%axesT1, fx%Time, 'Test '//name, units, &
                                    conversion=conversion)
end function register_t1

!> Check the values of a diagnostic in the file against an expected value at every ocean point, and the missing value
!! at the land point if there is one, to the precision of the file (a relative 1e-7).  If any value differs, the
!! first that does is reported.
subroutine check_posted(error, ncid, fx, name, value, with_land, note)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,                    intent(in) :: ncid      !< The netCDF file
  type(test_fixture_type),    intent(in) :: fx        !< The model setup
  character(len=*),           intent(in) :: name      !< The name of the diagnostic
  real,                       intent(in) :: value     !< The expected value at the ocean points [a]
  logical,                    intent(in) :: with_land !< If true, the point (land_i, land_j) is land
  character(len=*), optional, intent(in) :: note      !< An addition to the failure message
  real, allocatable :: values(:), want(:) ! The values from the file and the expected values, in file order [a]
  character(len=:), allocatable :: label ! The context of a failure
  integer :: n, m, first_bad, ni, nj

  call read_var(ncid, name, values, n)
  if (n < 0) then
    call fail(error, "Diagnostic "//trim(name)//" is not in the output file or could not be read")
    return
  endif
  ni = fx%G%iec - fx%G%isc + 1 ; nj = fx%G%jec - fx%G%jsc + 1
  allocate(want(ni*nj), source=value)
  if (with_land) want(land_i + ni*(land_j-1)) = missing
  call check(error, n, ni*nj, more="the number of values of "//trim(name)//" in the file")
  if (n /= ni*nj) return
  first_bad = 0
  do m=ni*nj,1,-1
    if (.not.(abs(values(m) - want(m)) <= 1.0e-7*abs(want(m)))) first_bad = m
  enddo
  if (first_bad > 0) then
    label = "the value of "//trim(name)//" in the file"
    if (present(note)) label = label//note
    call check_real(error, values(first_bad), want(first_bad), thr=1.0e-7, rel=.true., more=label)
  endif
end subroutine check_posted

!> Post the diagnostics of the density difference and energy routines once each, close the diagnostics manager and
!! check the values in the file.  One point is land, where the posted values are masked (written as the missing
!! value) and the energy routine returns a depth of 0.  The stratification at the land point is not set by the
!! routine, but as it is masked it cannot be seen in the file.
!!
!! With the linear state: from the surface with 0.6 kg m-3 the depth is 2d, its square 4d^2, the reference density
!! 1024 kg m-3, and the stratification is taken between the centers of layers 4 and 5, so it is g 0.4 / (rho0 d).  With
!! a reference depth of d and 0.8 kg m-3 the depth is 3d, its square 9d^2, the reference depth d, the reference density
!! 1024.2 kg m-3, and the region of the stratification starts in layer 5, the last, so it is never complete and the
!! stratification is 0.  The energy depths are 1.4d, 1.8d and 2.2d (see test_mld_diags).
!!
!! With the WRIGHT_FULL state the expected values are found from the definitions with calculate_density: from the
!! surface, the stratification is taken between the centers of layers 3 and 4 at the pressure halfway between them,
!! with a reference depth of 20 m the reference depth and density are those at 20 m at its pressure, and with a
!! reference depth of 2 m, above the center of the top layer, the reference density is that of the top layer at 2 m.
subroutine test_readback(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx, fw ! The model setups with the linear and WRIGHT_FULL equations of state
  type(EOS_type), target :: EOS, EOS_w ! The linear and WRIGHT_FULL equations of state
  type(thermo_var_ptrs) :: tv, tv_w ! The linear and WRIGHT_FULL thermodynamic states
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the land point is added
  type(time_type) :: t_post ! The time of the posts
  real, allocatable :: h(:,:,:), h_w(:,:,:) ! The layer thicknesses of the two states [H ~> m or kg m-2]
  real, allocatable :: MLD(:,:) ! The returned mixed layer depth [Z ~> m]
  real :: hm(5) ! The heights of the layers of the WRIGHT_FULL state [m]
  real :: d, g, rho0 ! The height of the linear layers [m], the gravitational acceleration [m s-2] and the
                     ! reference density [kg m-3]
  real :: E(3) ! The mixing energies [R Z3 T-2 ~> J m-2]
  real :: mld_srf, mld_ref, mld_top ! The expected depths with the WRIGHT_FULL state [m]
  real :: rho_srf, rho_ref, rho_top ! The expected reference densities with the WRIGHT_FULL state [kg m-3]
  integer :: id(22) ! The ids of the diagnostics, in the order of readback_diagnostics
  integer :: is, js, il, jl, ncid, ierr, k_srf, k_ref, k_top

  call test_fixture_init(fw, "mld_readback_wright", wright_lines)
  call set_wright_state(fw, EOS_w, h_w, tv_w, hm)
  call test_fixture_end(fw)
  call test_fixture_init(fx, "mld_readback", eos_lines)
  is = fx%G%isc ; js = fx%G%jsc ; il = is + land_i - 1 ; jl = js + land_j - 1
  call set_linear_state(fx, EOS, h, tv, d)
  g = fx%GV%g_Earth * (fx%US%L_to_m**2 * fx%US%s_to_T**2 / fx%US%Z_to_m)
  rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  allocate(MLD(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=-1.0)

  id(1) = register_t1(fx, 'MLD_lin', 'm', fx%US%Z_to_m)
  id(2) = register_t1(fx, 'N2_lin', 's-2', fx%US%s_to_T**2)
  id(3) = register_t1(fx, 'MLD_sq_lin', 'm2', fx%US%Z_to_m**2)
  id(4) = register_t1(fx, 'ref_rho_lin', 'kg m-3', fx%US%R_to_kg_m3)
  id(5) = register_t1(fx, 'MLD_lref', 'm', fx%US%Z_to_m)
  id(6) = register_t1(fx, 'N2_lref', 's-2', fx%US%s_to_T**2)
  id(7) = register_t1(fx, 'MLD_sq_lref', 'm2', fx%US%Z_to_m**2)
  id(8) = register_t1(fx, 'ref_z_lref', 'm', fx%US%Z_to_m)
  id(9) = register_t1(fx, 'ref_rho_lref', 'kg m-3', fx%US%R_to_kg_m3)
  id(10) = register_t1(fx, 'MLD_en1', 'm', fx%US%Z_to_m)
  id(11) = register_t1(fx, 'MLD_en2', 'm', fx%US%Z_to_m)
  id(12) = register_t1(fx, 'MLD_en3', 'm', fx%US%Z_to_m)
  id(13) = register_t1(fx, 'MLD_wsrf', 'm', fx%US%Z_to_m)
  id(14) = register_t1(fx, 'N2_wsrf', 's-2', fx%US%s_to_T**2)
  id(15) = register_t1(fx, 'MLD_sq_wsrf', 'm2', fx%US%Z_to_m**2)
  id(16) = register_t1(fx, 'ref_rho_wsrf', 'kg m-3', fx%US%R_to_kg_m3)
  id(17) = register_t1(fx, 'MLD_wref', 'm', fx%US%Z_to_m)
  id(18) = register_t1(fx, 'MLD_sq_wref', 'm2', fx%US%Z_to_m**2)
  id(19) = register_t1(fx, 'ref_z_wref', 'm', fx%US%Z_to_m)
  id(20) = register_t1(fx, 'ref_rho_wref', 'kg m-3', fx%US%R_to_kg_m3)
  id(21) = register_t1(fx, 'MLD_wtop', 'm', fx%US%Z_to_m)
  id(22) = register_t1(fx, 'ref_rho_wtop', 'kg m-3', fx%US%R_to_kg_m3)
  call check(error, all(id > 0), more="the diagnostics are registered")

  ! The expected values with the WRIGHT_FULL state, and the layers that the stratification uses
  call definition_mld(fx, tv_w, is, js, hm, 0.0, 0.0, drho_w, mld_srf, rho_srf, k_srf)
  call check(error, k_srf == 2, more="from the surface the base is between the centers of layers 1 and 2")
  call definition_mld(fx, tv_w, is, js, hm, z_ref_w, pressure_at(fx, z_ref_w), drho_w, mld_ref, rho_ref, k_ref)
  call check(error, k_ref == 3, more="from 20 m the base is between the centers of layers 2 and 3")
  call definition_mld(fx, tv_w, is, js, hm, 2.0, pressure_at(fx, 2.0), drho_w, mld_top, rho_top, k_top)
  call check(error, k_top == 2, more="from 2 m the base is between the centers of layers 1 and 2")

  call save_shared_grid(fx, gcopy)
  fx%G%mask2dT(il,jl) = 0.0
  t_post = set_time(172800) ! The end of the first output interval
  call enable_averaging(1800.0*fx%US%s_to_T, t_post, fx%diag)
  call diagnoseMLDbyDensityDifference(id(1), h, tv, 0.6*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      0.0, -1, id(4), id_N2subML=id(2), id_MLDsq=id(3), &
                                      dz_subML=(1.2*d)*fx%US%m_to_Z)
  call diagnoseMLDbyDensityDifference(id(5), h, tv, 0.8*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      d*fx%US%m_to_Z, id(8), id(9), id_N2subML=id(6), id_MLDsq=id(7), &
                                      dz_subML=(1.2*d)*fx%US%m_to_Z)
  E(1) = (0.5 * g * 0.4 * d * (0.4 * d)) * (fx%US%kg_m3_to_R * fx%US%m_to_Z**3 / fx%US%s_to_T**2)
  E(2) = 2.0*E(1) ; E(3) = 4.0*E(1)
  call diagnoseMLDbyEnergy(id(10:12), h, tv, fx%G, fx%GV, fx%US, E, [1, 5], fx%diag, MLD_out=MLD)
  call check_real(error, MLD(il,jl), 0.0, thr=0.0, more="the energy depth at the land point is 0 [Z ~> m]")
  call check_real(error, MLD(is,js) * fx%US%Z_to_m, 1.4*d, thr=1.0e-10, rel=.true., &
                  more="the energy depth at an ocean point next to the land point [m]")
  call diagnoseMLDbyDensityDifference(id(13), h_w, tv_w, drho_w*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      0.0, -1, id(16), id_N2subML=id(14), id_MLDsq=id(15), &
                                      dz_subML=dz_N2_w*fx%US%m_to_Z)
  call diagnoseMLDbyDensityDifference(id(17), h_w, tv_w, drho_w*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      z_ref_w*fx%US%m_to_Z, id(19), id(20), id_MLDsq=id(18))
  call diagnoseMLDbyDensityDifference(id(21), h_w, tv_w, drho_w*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      2.0*fx%US%m_to_Z, -1, id(22))
  call disable_averaging(fx%diag)
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  call restore_shared_grid(fx, gcopy)

  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call check_posted(error, ncid, fx, 'MLD_lin', 2.0*d, .true.)
    call check_posted(error, ncid, fx, 'N2_lin', (g * 0.4) / (rho0 * d), .true.)
    call check_posted(error, ncid, fx, 'MLD_sq_lin', (2.0*d)**2, .true.)
    call check_posted(error, ncid, fx, 'ref_rho_lin', 1024.0, .true.)
    call check_posted(error, ncid, fx, 'MLD_lref', 3.0*d, .true.)
    call check_posted(error, ncid, fx, 'N2_lref', 0.0, .true.)
    call check_posted(error, ncid, fx, 'MLD_sq_lref', (3.0*d)**2, .true.)
    call check_posted(error, ncid, fx, 'ref_z_lref', d, .true.)
    call check_posted(error, ncid, fx, 'ref_rho_lref', 1024.2, .true.)
    call check_posted(error, ncid, fx, 'MLD_en1', 1.4*d, .true.)
    call check_posted(error, ncid, fx, 'MLD_en2', 1.8*d, .true.)
    call check_posted(error, ncid, fx, 'MLD_en3', 2.2*d, .true.)
    call check_posted(error, ncid, fx, 'MLD_wsrf', mld_srf, .true.)
    call check_posted(error, ncid, fx, 'N2_wsrf', definition_N2(fx, tv_w, is, js, hm, 3), .true.)
    call check_posted(error, ncid, fx, 'MLD_sq_wsrf', mld_srf**2, .true.)
    call check_posted(error, ncid, fx, 'ref_rho_wsrf', rho_srf, .true.)
    call check_posted(error, ncid, fx, 'MLD_wref', mld_ref, .true.)
    call check_posted(error, ncid, fx, 'MLD_sq_wref', mld_ref**2, .true.)
    call check_posted(error, ncid, fx, 'ref_z_wref', z_ref_w, .true.)
    call check_posted(error, ncid, fx, 'ref_rho_wref', rho_ref, .true.)
    call check_posted(error, ncid, fx, 'MLD_wtop', mld_top, .true.)
    call check_posted(error, ncid, fx, 'ref_rho_wtop', rho_top, .true.)
    ierr = nf90_close(ncid)
  endif

  deallocate(tv%T, tv%S, tv_w%T, tv_w%S)
  call test_fixture_end(fx)
end subroutine test_readback

!> With a density difference of 2 kg m-3, more than the contrast of the whole column (1.6 kg m-3), the mixed layer
!! reaches the bottom and its depth is that of the center of the bottom layer, 4.5d, so the squared depth that is
!! posted should be (4.5d)^2.  This fails until #229 is fixed, as the squared depth is set inside the k-loop
!! before the depth of a column that is mixed to the bottom is set after it, so it is posted as 0.
subroutine test_bottom_mldsq(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(time_type) :: t_post ! The time of the posts
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real :: d ! The height of each layer [m]
  integer :: id_mld, id_sq, ncid, ierr

  call test_fixture_init(fx, "mld_bottom_sq", eos_lines)
  call set_linear_state(fx, EOS, h, tv, d)
  id_mld = register_t1(fx, 'MLD_bot', 'm', fx%US%Z_to_m)
  id_sq = register_t1(fx, 'MLD_sq_bot', 'm2', fx%US%Z_to_m**2)
  call check(error, (id_mld > 0) .and. (id_sq > 0), more="the diagnostics are registered")
  t_post = set_time(172800) ! The end of the first output interval
  call enable_averaging(1800.0*fx%US%s_to_T, t_post, fx%diag)
  call diagnoseMLDbyDensityDifference(id_mld, h, tv, 2.0*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      0.0, -1, -1, id_MLDsq=id_sq)
  call disable_averaging(fx%diag)
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call check_posted(error, ncid, fx, 'MLD_bot', 4.5*d, .false.)
    call check_posted(error, ncid, fx, 'MLD_sq_bot', (4.5*d)**2, .false., issue_mldsq)
    ierr = nf90_close(ncid)
  endif
  deallocate(tv%T, tv%S)
  call test_fixture_end(fx)
end subroutine test_bottom_mldsq

!> With the WRIGHT_FULL state and a reference depth of 20 m (in the bracket of layers 1 and 2) the base of the mixed
!! layer is between the centers of layers 2 and 3, so the stratification is taken between the centers of layers 4
!! and 5 (at least 50 m apart).  As in the branch without a reference depth, where H_subML starts at h(1) (line 164),
!! the stratification should be found at the pressure halfway between those centers.  This fails until #230 is
!! fixed: H_subML starts at h(2) (line 135), so the pressure is that of a depth 30 m deeper, h(2) - h(1), and the
!! difference of the densities differs because the thermal expansion of the WRIGHT_FULL equation of state depends on
!! pressure.  The depth posted with it does not depend on the stratification, and passes.
subroutine test_n2_reference(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(time_type) :: t_post ! The time of the posts
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real :: hm(5) ! The heights of the layers [m]
  real :: mld_want, rho_ref ! The expected depth [m] and reference density [kg m-3]
  real :: N2_want, N2_off ! The expected stratification and that 30 m deeper [s-2]
  real :: zc(5) ! The depths of the layer centers [m]
  real :: g, rho0 ! The gravitational acceleration [m s-2] and the reference density [kg m-3]
  real :: p_off ! The pressure 30 m below the depth halfway between the centers of layers 4 and 5 [R L2 T-2 ~> Pa]
  integer :: id_mld, id_n2, ncid, ierr, is, js, k_base

  call test_fixture_init(fx, "mld_n2_ref", wright_lines)
  is = fx%G%isc ; js = fx%G%jsc
  call set_wright_state(fx, EOS, h, tv, hm)
  call definition_mld(fx, tv, is, js, hm, z_ref_w, pressure_at(fx, z_ref_w), drho_w, mld_want, rho_ref, k_base)
  call check(error, k_base == 3, more="the base of the mixed layer is between the centers of layers 2 and 3")
  N2_want = definition_N2(fx, tv, is, js, hm, 4)
  ! The stratification at the pressure that the source uses, to check that the test can tell them apart
  zc(:) = layer_centers(hm)
  p_off = pressure_at(fx, 0.5*(zc(4) + zc(5)) + (hm(2) - hm(1)))
  g = fx%GV%g_Earth * (fx%US%L_to_m**2 * fx%US%s_to_T**2 / fx%US%Z_to_m)
  rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  N2_off = (g * (density_at(fx, tv, is, js, 5, p_off) - density_at(fx, tv, is, js, 4, p_off))) / &
           (rho0 * (zc(5) - zc(4)))
  call check(error, abs(N2_off - N2_want) > 1.0e-5*abs(N2_want), &
             more="the stratification 30 m deeper differs by more than the tolerance")

  id_mld = register_t1(fx, 'MLD_n2ref', 'm', fx%US%Z_to_m)
  id_n2 = register_t1(fx, 'N2_n2ref', 's-2', fx%US%s_to_T**2)
  call check(error, (id_mld > 0) .and. (id_n2 > 0), more="the diagnostics are registered")
  t_post = set_time(172800) ! The end of the first output interval
  call enable_averaging(1800.0*fx%US%s_to_T, t_post, fx%diag)
  call diagnoseMLDbyDensityDifference(id_mld, h, tv, drho_w*fx%US%kg_m3_to_R, fx%G, fx%GV, fx%US, fx%diag, &
                                      z_ref_w*fx%US%m_to_Z, -1, -1, id_N2subML=id_n2, dz_subML=dz_N2_w*fx%US%m_to_Z)
  call disable_averaging(fx%diag)
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call check_posted(error, ncid, fx, 'MLD_n2ref', mld_want, .false.)
    call check_posted(error, ncid, fx, 'N2_n2ref', N2_want, .false., issue_n2pref)
    ierr = nf90_close(ncid)
  endif
  deallocate(tv%T, tv%S)
  call test_fixture_end(fx)
end subroutine test_n2_reference

end module MOM_diagnose_MLD_diags_tests
