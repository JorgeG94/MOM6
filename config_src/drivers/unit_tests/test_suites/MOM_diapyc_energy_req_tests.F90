! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diapycnal mixing energy requirement calculation in MOM_diapyc_energy_req.
!!
!! The tests use the shared grid of the test fixture (a flat 4 x 3 x 5 Cartesian grid), a linear equation of
!! state, rho = 1000 - 0.2 T + 0.8 S, and columns of five 100 m thick layers.  When the diffusivity is non-zero at
!! a single interior interface, the implicit diffusion mixes only the two layers next to that interface, and the
!! energy that is required has a closed form, which pair_energy in MOM_diapyc_energy_req_test_utils (shared with
!! the tests of a deeper column) finds by hand: with equal layer thicknesses h and
!! c = Kd dt / h**2, the temperatures change by -/+ f dT with f = c / (1 + 2 c), and the change in potential energy is
!! the sum over the two layers of the mass, times the pressure at the center of the layer, times the change in
!! specific volume.  When the diffusivity is non-zero at adjacent interfaces, or the layers differ in thickness, the
!! energy is compared with a direct solution of the tridiagonal equations of the implicit diffusion, tridiag_energy
!! in the same module.  The tests also check the limits of no mixing and no stratification.  Inputs are set in MKS
!! units and converted with the unit scaling and the vertical grid of the fixture, and results are compared in MKS
!! units, so that running the suite with dimensional rescaling tests dimensional consistency.
!!
!! The energy that the test driver, diapyc_energy_req_test, finds is not returned, so the test of the driver, which
!! runs in programs of its own, reads back the diagnostics that it posts for the column at the north-east corner of
!! the computational domain of the root PE: the top-down energy requirements, and in the run without dimensional
!! rescaling the diffusivity (which is written in the wrong units in a rescaled run, #235).  Another program checks
!! that posting all of the diagnostics of the module does not change the energy that is returned.  The diffusivities
!! are kept below the limit that the code puts on Kd dt / dz, 1000 times the thickness of the column, except in the
!! test of that limit, which runs in programs of its own as it fails in a rescaled run (#83).  In
!! the standard rescaling that limit falls to about 30 m, which Kd dt / dz also stays below in the other tests of
!! stratified columns (it is at most 18 m).
!!
!! Not tested here, or in MOM_diapyc_energy_req_deep_tests: non-Boussinesq columns, in which the masses use
!! GV%H_to_RZ and the test profile of diffusivity uses the ratio of the vertical distance to the thickness, and a
!! compressible equation of state (DRHO_DP /= 0), with which the layer pressures enter the specific volume
!! derivatives.
module MOM_diapyc_energy_req_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diapyc_energy_req, only : diapyc_energy_req_CS, diapyc_energy_req_init
use MOM_diapyc_energy_req, only : diapyc_energy_req_test, diapyc_energy_req_end
use MOM_diapyc_energy_req_test_utils, only : pair_energy, column_energy, tridiag_energy, read_diag_columns
use MOM_diapyc_energy_req_test_utils, only : dz_m, dt_s
use MOM_EOS, only : EOS_type, EOS_init
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_time_manager, only : time_type, set_time
use MOM_variables, only : thermo_var_ptrs
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests, collect_driver_tests, driver_diagnostics, collect_kddt_cap_tests

!> The reason that the test of the limit on Kd dt / dz fails in a rescaled run
character(len=*), parameter :: issue_kddt_cap = " (#83: MOM_diapyc_energy_req.F90 L354 " // &
    "limits Kddt_h, in [H ~> m or kg m-2], to 1e3*dztot, in [Z ~> m], so the limit in MKS units depends on the " // &
    "rescaling of H and Z)"

!> The state and equation of state of a test
type :: er_case
  type(diapyc_energy_req_CS), pointer :: CS => NULL() !< The control structure of the module
  type(EOS_type) :: EOS !< The equation of state
  type(thermo_var_ptrs) :: tv !< The thermodynamic state
  real, allocatable :: T3(:,:,:) !< Temperature, which tv points to [C ~> degC]
  real, allocatable :: S3(:,:,:) !< Salinity, which tv points to [S ~> ppt]
  real, allocatable :: h3(:,:,:) !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: Kd3(:,:,:) !< Interface diffusivities [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
end type er_case

contains

!> Collect the tests of the energy requirement calculation
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("init reads and rescales every parameter", test_init), &
    new_unittest("init with an associated control structure keeps it, and end deallocates it", test_init_twice), &
    new_unittest("no diffusivity requires no energy", test_zero_kd), &
    new_unittest("an unstratified column requires no energy", test_unstratified), &
    new_unittest("mixing across one interface matches the potential energy change by hand", test_two_layer), &
    new_unittest("the column height correction adds the scaled energy lost to gravity waves", test_col_ht), &
    new_unittest("mixing a statically unstable column releases energy", test_unstable), &
    new_unittest("salinity stratification contributes to the energy requirement", test_salinity), &
    new_unittest("mixing layers of unequal thickness matches a direct tridiagonal solution", test_unequal_layers) ]
end subroutine collect_tests

!> Collect the single test that requests all of the diagnostics of the module
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("posting the diagnostics leaves the energy requirement unchanged", test_diagnostics) ]
end subroutine collect_diag_tests

!> Collect the test that reads back the diagnostics of the test driver, which has to run in a program of its own,
!! as the diagnostics manager is closed to write the file that is read.
subroutine collect_driver_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("the test driver uses the scaled diffusivity that is given, or its test profile", &
                         test_driver) ]
end subroutine collect_driver_tests

!> The diagnostics that the test of the driver requests, as module:field.  The diffusivity is only requested if
!! with_Kd is true, as it is written in the wrong units in a rescaled run (#235).
function driver_diagnostics(with_Kd) result(fields)
  logical, intent(in) :: with_Kd !< If true, also request the diffusivity
  character(len=40), allocatable :: fields(:) !< The requested diagnostics

  if (with_Kd) then
    fields = [character(len=40) :: 'ocean_model:EnReqTest_ERt', 'ocean_model:EnReqTest_Kd']
  else
    fields = [character(len=40) :: 'ocean_model:EnReqTest_ERt']
  endif
end function driver_diagnostics

!> Collect the test of the limit on Kd dt / dz, which runs in programs of its own, as it fails in a rescaled run
!! (#83).
subroutine collect_kddt_cap_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("Kd dt / dz is limited to 1000 times the thickness of the column", test_kddt_cap) ]
end subroutine collect_kddt_cap_tests

!> Set up the module and the arrays of the state for a test, which has uniform layers of 100 m, a salinity
!! of 35 ppt and a temperature of 10 degC.
subroutine begin(fx, c, name, params)
  type(test_fixture_type), intent(inout) :: fx     !< The model setup, which gets the parameters of the test
  type(er_case), target,   intent(inout) :: c      !< The state and structures of the test
  character(len=*),        intent(in)    :: name   !< The name of the test
  character(len=*),        intent(in)    :: params(:) !< Parameters of the test, in MOM_input format
  integer :: isd, ied, jsd, jed, nz ! The array bounds

  call test_fixture_init(fx, name, ([character(len=60) :: 'EQN_OF_STATE = "LINEAR"', params]))
  nullify(c%CS)
  call diapyc_energy_req_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, c%CS)
  call EOS_init(fx%PF, c%EOS, fx%US)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  allocate(c%T3(isd:ied,jsd:jed,nz), c%S3(isd:ied,jsd:jed,nz), c%h3(isd:ied,jsd:jed,nz), source=0.0)
  allocate(c%Kd3(isd:ied,jsd:jed,nz+1), source=0.0)
  c%tv%eqn_of_state => c%EOS
  c%tv%T => c%T3 ; c%tv%S => c%S3
  c%h3(:,:,:) = dz_m * fx%GV%m_to_H
  c%T3(:,:,:) = 10.0 * fx%US%degC_to_C
  c%S3(:,:,:) = 35.0 * fx%US%ppt_to_S
end subroutine begin

!> Release the module and the parameters of a test
subroutine finish(fx, c)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(er_case),           intent(inout) :: c  !< The state and structures of the test

  call diapyc_energy_req_end(c%CS)
  deallocate(c%T3, c%S3, c%h3, c%Kd3)
  call test_fixture_end(fx)
end subroutine finish

!> Call the energy requirement calculation for a column of five layers of the test state, and return the
!! rate of energy use in MKS units [W m-2].  The diffusivity [m2 s-1] is given at the six interfaces.  If may_print
!! is present and true, the module posts its diagnostics of the column.
real function case_energy(fx, c, Kd_m2s, may_print)
  type(test_fixture_type), intent(in)    :: fx     !< The model setup
  type(er_case), target,   intent(inout) :: c      !< The state and structures of the test
  real,                    intent(in)    :: Kd_m2s(:) !< The diffusivity at the six interfaces [m2 s-1]
  logical,       optional, intent(in)    :: may_print !< If present and true, post the diagnostics
  integer :: i, j ! Indices of the column used

  i = fx%G%isc ; j = fx%G%jsc
  case_energy = column_energy(fx, c%EOS, c%CS, c%T3(i,j,:) * fx%US%C_to_degC, Kd_m2s, &
                              S_m=c%S3(i,j,:) * fx%US%S_to_ppt, may_print=may_print)
end function case_energy

!> Every parameter that is set in the parameter file is read, with its default when it is not.
subroutine test_init(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(er_case), target :: c ! The state and structures of the test

  call begin(fx, c, "er_init_defaults", [character(len=60) ::])
  call check(error, associated(c%CS), .true., more="the control structure is allocated")
  call check(error, associated(c%CS%diag), .true., more="the diagnostic handle is stored")
  call check_real(error, c%CS%test_Kh_scaling, 1.0, more="default ENERGY_REQ_KH_SCALING")
  call check_real(error, c%CS%ColHt_scaling, 1.0, more="default ENERGY_REQ_COL_HT_SCALING")
  call check(error, c%CS%use_test_Kh_profile, .false., more="default ENERGY_REQ_USE_TEST_PROFILE")
  call check_real(error, c%CS%VonKar, 0.41, more="default VON_KARMAN_CONST")
  call check(error, c%CS%id_ERt > 0, .false., more="no diagnostics are requested")
  call finish(fx, c)

  call begin(fx, c, "er_init_overrides", [character(len=60) :: 'ENERGY_REQ_KH_SCALING = 2.5', &
             'ENERGY_REQ_COL_HT_SCALING = 0.5', 'ENERGY_REQ_USE_TEST_PROFILE = True', 'VON_KARMAN_CONST = 0.4'])
  call check_real(error, c%CS%test_Kh_scaling, 2.5, more="ENERGY_REQ_KH_SCALING")
  call check_real(error, c%CS%ColHt_scaling, 0.5, more="ENERGY_REQ_COL_HT_SCALING")
  call check(error, c%CS%use_test_Kh_profile, .true., more="ENERGY_REQ_USE_TEST_PROFILE")
  call check_real(error, c%CS%VonKar, 0.4, more="VON_KARMAN_CONST")
  call finish(fx, c)
end subroutine test_init

!> A second call to the initialization with an associated control structure returns without changes, and the
!! end routine deallocates the control structure.
subroutine test_init_twice(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(er_case), target :: c ! The state and structures of the test
  type(diapyc_energy_req_CS), pointer :: first ! The control structure after the first call

  call begin(fx, c, "er_init_twice", [character(len=60) :: 'ENERGY_REQ_KH_SCALING = 3.0'])
  first => c%CS
  call diapyc_energy_req_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, c%CS)
  call check(error, associated(c%CS, first), .true., more="the control structure is not reallocated")
  call check_real(error, c%CS%test_Kh_scaling, 3.0, more="the parameters are unchanged by the second call")
  call diapyc_energy_req_end(c%CS)
  call check(error, associated(c%CS), .false., more="the control structure is deallocated by the end routine")
  call diapyc_energy_req_end(c%CS)
  call check(error, associated(c%CS), .false., more="ending an unallocated control structure is harmless")
  allocate(c%CS) ; c%CS%initialized = .true.
  call finish(fx, c)
end subroutine test_init_twice

!> With no diffusivity the layers are not mixed, so the energy requirement is zero for a stratified column.
subroutine test_zero_kd(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(er_case), target :: c ! The state and structures of the test
  integer :: k ! A layer index

  call begin(fx, c, "er_zero_kd", [character(len=60) ::])
  do k=1,fx%GV%ke ; c%T3(:,:,k) = (20.0 - 3.0 * real(k)) * fx%US%degC_to_C ; enddo
  call check_real(error, case_energy(fx, c, [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]), 0.0, thr=1.0e-30, &
                  more="a stratified column with no diffusivity needs no energy")
  call finish(fx, c)
end subroutine test_zero_kd

!> With uniform temperature and salinity, mixing changes nothing, so the energy requirement is zero for any
!! diffusivity.
subroutine test_unstratified(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(er_case), target :: c ! The state and structures of the test

  call begin(fx, c, "er_unstratified", [character(len=60) ::])
  call check_real(error, case_energy(fx, c, [0.0, 1.0e-2, 1.0, 1.0e-1, 5.0, 0.0]), 0.0, thr=1.0e-12, &
                  more="a uniform column needs no energy for any diffusivity")
  call finish(fx, c)
end subroutine test_unstratified

!> Diffusion across one interface of a stable column, with the column height correction turned off so that
!! the potential energy change is only the sum of the changes in specific volume times the layer pressures.
subroutine test_two_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(er_case), target :: c ! The state and structures of the test
  real :: Kds(4), E ! The diffusivities used [m2 s-1] and the energy requirement [W m-2]
  real :: E_prev ! The energy requirement for the previous diffusivity [W m-2]
  integer :: n ! A diffusivity index

  call begin(fx, c, "er_two_layer", [character(len=60) :: 'ENERGY_REQ_COL_HT_SCALING = 0.0'])
  c%T3(:,:,:) = 10.0 * fx%US%degC_to_C
  c%T3(:,:,3:5) = 6.0 * fx%US%degC_to_C
  Kds = [1.0e-4, 1.0e-2, 1.0e-1, 1.0]
  E_prev = 0.0
  do n=1,size(Kds)
    E = case_energy(fx, c, [0.0, 0.0, Kds(n), 0.0, 0.0, 0.0])
    call check_real(error, E, pair_energy(fx, 2, 10.0, 35.0, 6.0, 35.0, Kds(n), 0.0), rel=.true., thr=1.0e-8, &
                    more="two-layer mixing energy by hand, Kd index "//char(ichar('0') + n))
    call check(error, E > E_prev, .true., more="the energy requirement increases with diffusivity, Kd index "// &
               char(ichar('0') + n))
    E_prev = E
  enddo
  call finish(fx, c)
end subroutine test_two_layer

!> The energy that is radiated away by a decrease of the column height is added to the requirement, in
!! proportion to ENERGY_REQ_COL_HT_SCALING.  Mixing the cold, dense water below with the warm water above
!! decreases the column height.
subroutine test_col_ht(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(er_case), target :: c ! The state and structures of the test
  real :: E0, E1, E2 ! The energy requirements with scalings of 0, 1 and 2 [W m-2]
  integer :: n ! A scaling index
  real :: scale_n(3) ! The values of ENERGY_REQ_COL_HT_SCALING [nondim]
  real :: E(3) ! The energy requirements for each scaling [W m-2]

  scale_n = [0.0, 1.0, 2.0]
  do n=1,3
    call begin(fx, c, "er_col_ht", ([character(len=60) :: 'ENERGY_REQ_COL_HT_SCALING = '//trim(real_str(scale_n(n)))]))
    c%T3(:,:,1:2) = 12.0 * fx%US%degC_to_C
    c%T3(:,:,3:5) = 4.0 * fx%US%degC_to_C
    E(n) = case_energy(fx, c, [0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
    call check_real(error, E(n), pair_energy(fx, 2, 12.0, 35.0, 4.0, 35.0, 1.0, scale_n(n)), rel=.true., thr=1.0e-8, &
                    more="two-layer mixing energy with the column height scaling "//trim(real_str(scale_n(n))))
    call finish(fx, c)
  enddo
  E0 = E(1) ; E1 = E(2) ; E2 = E(3)
  call check(error, E1 > E0, .true., more="the column height correction increases the energy requirement")
  call check_real(error, E2 - E1, E1 - E0, rel=.true., thr=1.0e-8, &
                  more="the column height correction is linear in its scaling")
end subroutine test_col_ht

!> A string with a real number with one decimal
function real_str(x) result(s)
  real, intent(in) :: x !< A number [nondim]
  character(len=:), allocatable :: s !< The number as a string
  character(len=16) :: buf ! A buffer for the number

  write(buf, '(f6.1)') x
  s = trim(adjustl(buf))
end function real_str

!> Mixing a column with dense water above light water releases potential energy, so the requirement is negative.
subroutine test_unstable(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(er_case), target :: c ! The state and structures of the test
  real :: E ! The energy requirement [W m-2]

  call begin(fx, c, "er_unstable", [character(len=60) :: 'ENERGY_REQ_COL_HT_SCALING = 0.0'])
  c%T3(:,:,1:2) = 5.0 * fx%US%degC_to_C
  c%T3(:,:,3:5) = 9.0 * fx%US%degC_to_C
  E = case_energy(fx, c, [0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
  call check(error, E < 0.0, .true., more="mixing dense water over light water releases energy")
  call check_real(error, E, pair_energy(fx, 2, 5.0, 35.0, 9.0, 35.0, 1.0, 0.0), rel=.true., thr=1.0e-8, &
                  more="the energy released by mixing an unstable pair, by hand")
  call finish(fx, c)
end subroutine test_unstable

!> A salinity step contributes with its own specific volume derivative, and cancels a temperature step that has
!! the same effect on density.
subroutine test_salinity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(er_case), target :: c ! The state and structures of the test
  real :: E ! The energy requirement [W m-2]

  call begin(fx, c, "er_salinity", [character(len=60) :: 'ENERGY_REQ_COL_HT_SCALING = 0.0'])
  ! The layers below are saltier, and so denser, than those above, with the same temperature.
  c%S3(:,:,3:5) = 36.0 * fx%US%ppt_to_S
  E = case_energy(fx, c, [0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
  call check_real(error, E, pair_energy(fx, 2, 10.0, 35.0, 10.0, 36.0, 1.0, 0.0), rel=.true., thr=1.0e-8, &
                  more="salinity step mixing energy by hand")
  call check(error, E > 0.0, .true., more="mixing a salinity stratification needs energy")
  ! Warmer and saltier below, with a salinity increase that balances the density decrease from the warming, so
  ! the density is uniform: drho = -0.2 dT + 0.8 dS = 0 for dT = 4 dS.  The energy of the temperature change then
  ! cancels that of the salinity change, which is about 5.849 W m-2 as above, so the result is zero apart from
  ! roundoff.  The size of the roundoff depends on the order of the operations and on whether the compiler fuses
  ! them into multiply-adds (with FMA contraction it is about 1e-16 W m-2 instead of exactly 0), so the check is
  ! absolute, with a tolerance far below the size of the two contributions.
  c%T3(:,:,3:5) = 14.0 * fx%US%degC_to_C
  E = case_energy(fx, c, [0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
  call check_real(error, E, 0.0, thr=1.0e-12, &
                  more="mixing of layers with compensating temperature and salinity needs no energy [W m-2]")
  call finish(fx, c)
end subroutine test_salinity

!> Diffusion across adjacent interfaces of a column of layers of unequal thickness, in which the coupling at an
!! interface uses the distance between the centers of the layers next to it, matches a direct tridiagonal solution.
subroutine test_unequal_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(er_case), target :: c ! The state and structures of the test
  real :: h_m(5) ! The layer thicknesses [m]
  real :: T_m(5) ! The layer temperatures [degC]
  real :: Kd(6) ! The interface diffusivities [m2 s-1]
  real :: E ! The energy requirement [W m-2]

  call begin(fx, c, "er_unequal", [character(len=60) :: 'ENERGY_REQ_COL_HT_SCALING = 0.0'])
  h_m(:) = [10.0, 40.0, 150.0, 250.0, 50.0]
  T_m(:) = [14.0, 11.0, 9.0, 8.0, 5.0]
  Kd(:) = [0.0, 1.0e-2, 3.0e-3, 1.0e-2, 2.0e-3, 0.0]
  E = column_energy(fx, c%EOS, c%CS, T_m, Kd, h_m=h_m)
  call check_real(error, E, tridiag_energy(fx, T_m, Kd, h_m=h_m), rel=.true., thr=1.0e-10, &
                  more="the energy of mixing layers of unequal thickness from a tridiagonal solution [W m-2]")
  call check(error, abs(E - tridiag_energy(fx, T_m, Kd)) > 1.0e-2 * abs(E), .true., &
             more="the energy differs from that of a column of equal layers")
  call finish(fx, c)
end subroutine test_unequal_layers

!> With all of the diagnostics of the module requested, a call to the energy requirement calculation that posts
!! them returns the same energy, bit for bit, as one that does not, for a stable column with mixing at the four
!! adjacent interior interfaces.  That energy matches a direct tridiagonal solution of the implicit diffusion,
!! without the column height correction.
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(er_case), target :: c ! The state and structures of the test
  real :: T_m(5) ! The layer temperatures [degC]
  real :: Kd(6) ! The interface diffusivities [m2 s-1]
  real :: E_post ! The energy requirement from a call that posts the diagnostics [W m-2]
  real :: E ! The energy requirement from a call that does not post them [W m-2]
  integer :: k ! A layer index

  call begin(fx, c, "er_diagnostics", [character(len=60) :: 'ENERGY_REQ_COL_HT_SCALING = 0.0'])
  do k=1,5
    T_m(k) = 12.0 - 2.0 * real(k)
    c%T3(:,:,k) = T_m(k) * fx%US%degC_to_C
  enddo
  Kd(:) = [0.0, 1.0e-3, 1.0e-3, 1.0e-3, 1.0e-3, 0.0]
  call check(error, count([c%CS%id_ERt, c%CS%id_ERb, c%CS%id_ERc, c%CS%id_ERh, c%CS%id_Kddt, c%CS%id_Kd, &
                           c%CS%id_CHCt, c%CS%id_CHCb, c%CS%id_CHCc, c%CS%id_CHCh, c%CS%id_T0, c%CS%id_Tf, &
                           c%CS%id_S0, c%CS%id_Sf, c%CS%id_N2_0, c%CS%id_N2_f, c%CS%id_h, c%CS%id_zInt] > 0), 18, &
             more="all 18 diagnostics of the module are requested")
  call enable_averaging(dt_s, fx%Time, fx%diag)
  E_post = case_energy(fx, c, Kd, may_print=.true.)
  call disable_averaging(fx%diag)
  E = case_energy(fx, c, Kd)
  call check_real(error, E_post, E, thr=0.0, &
                  more="posting the diagnostics does not change the energy requirement [W m-2]")
  call check_real(error, E, tridiag_energy(fx, T_m, Kd), rel=.true., thr=1.0e-10, &
                  more="the energy of mixing at four adjacent interfaces from a tridiagonal solution [W m-2]")
  call check(error, E > 0.0, .true., more="a stable column with diffusivity needs energy")
  call finish(fx, c)
end subroutine test_diagnostics

!> The test driver, diapyc_energy_req_test, finds the energy requirement of every ocean column, with the diffusivity
!! that is given scaled by ENERGY_REQ_KH_SCALING, or with its test profile if no diffusivity is given or if
!! ENERGY_REQ_USE_TEST_PROFILE is true, and posts the diagnostics of the column at the north-east corner of the
!! computational domain of the root PE.  These are read back from three output times: with a diffusivity of
!! 1e-3 m2 s-1 that is given and doubled by the scaling, without a diffusivity, and with a diffusivity and the test
!! profile switched on.  The test profile with uniform layers in a Boussinesq column is
!!   Kd = s kappa ustar**2 d / (ustar + f d),  with d = z (D - z) / D,
!! at an interface at depth z in a column of depth D, with ustar = 0.01 m s-1, kappa = 0.41 (the default of
!! VON_KARMAN_CONST), the Coriolis parameter f = 1e-4 s-1 of the grid of the driver and the scaling s, and it is
!! zero at the surface and the bottom.  The sum over the interfaces of the top-down energy requirements from the file
!! is compared with the energy of a direct tridiagonal solution with the expected diffusivity, and the diffusivity
!! from the file, if it is requested, is compared with the expected one.  The file is written in single precision,
!! so the values agree to about 1e-7 relative.
subroutine test_driver(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(er_case), target :: c ! The state and structures of the test
  type(time_type) :: t_post(3) ! The times of the three posts
  real, allocatable :: T_col(:) ! The layer temperatures [degC]
  real, allocatable :: Kd_ref(:,:) ! The expected interface diffusivities of the three posts [m2 s-1]
  real, allocatable :: values(:,:) ! A diagnostic from the file for the three posts [J m-2] or [m2 s-1]
  real :: PE_ref(3) ! The changes in potential energy of the tridiagonal solutions in a time step [J m-2]
  real :: PE_sum ! The sum over the interfaces of the energy requirements from the file [J m-2]
  real :: PE_abs ! The sum over the interfaces of the magnitudes of the energy requirements [J m-2]
  real :: f_cor(4) ! The Coriolis parameter at the corners of the posted column [s-1]
  real :: z_int ! The depth of an interface [m]
  real :: d_int ! The depth of an interface times its height above the bottom over the depth of the column [m]
  real :: depth ! The depth of the column [m]
  real, parameter :: Kh_scale = 2.0 ! The value of ENERGY_REQ_KH_SCALING [nondim]
  real, parameter :: Kd_given = 1.0e-3 ! The diffusivity that is given [m2 s-1]
  real, parameter :: ustar = 0.01 ! The friction velocity of the test profile [m s-1]
  real, parameter :: von_Karman = 0.41 ! The von Karman constant [nondim]
  real, parameter :: f_0 = 1.0e-4 ! The Coriolis parameter of the grid [s-1]
  character(len=48) :: cases(3) ! Descriptions of the three posts
  integer :: i, j, k, m, nz ! Indices of the posted column, an interface index, a post index and the number of layers
  integer :: ncid, ierr ! The netCDF file and an error code
  logical :: found ! True if a diagnostic is in the file with the expected size

  cases = [character(len=48) :: "given diffusivity", "test profile without a diffusivity", &
           "test profile in place of a given diffusivity"]
  call begin(fx, c, "er_driver", [character(len=60) :: 'ENERGY_REQ_KH_SCALING = 2.0', &
                                  'ENERGY_REQ_COL_HT_SCALING = 0.0'])
  nz = fx%GV%ke ; i = fx%G%iec ; j = fx%G%jec
  call check(error, c%CS%id_ERt > 0, .true., more="the top-down energy requirement is requested")
  call check(error, fx%G%mask2dT(i,j) > 0.0, .true., more="the posted column is an ocean column")
  f_cor(:) = [fx%G%CoriolisBu(I-1,J-1), fx%G%CoriolisBu(I,J), fx%G%CoriolisBu(I-1,J), fx%G%CoriolisBu(I,J-1)]
  f_cor(:) = f_cor(:) * fx%US%s_to_T
  call check_real_array(error, f_cor, [f_0, f_0, f_0, f_0], thr=1.0e-12*f_0, &
                        more="the Coriolis parameter at the corners of the posted column [s-1]")

  allocate(T_col(nz), Kd_ref(nz+1,3), values(nz+1,3))
  do k=1,nz
    T_col(k) = 12.0 - 2.0 * real(k)
    c%T3(:,:,k) = T_col(k) * fx%US%degC_to_C
  enddo
  c%Kd3(:,:,:) = Kd_given * fx%GV%m2_s_to_HZ_T

  ! The expected diffusivities are the given one, scaled, and then the test profile twice.
  Kd_ref(:,1) = Kh_scale * Kd_given
  depth = real(nz) * dz_m
  Kd_ref(:,2) = 0.0
  do K=2,nz
    z_int = real(K-1) * dz_m
    d_int = (z_int * (depth - z_int)) / depth
    Kd_ref(K,2) = (Kh_scale * (von_Karman * ustar**2) * d_int) / (ustar + f_0 * d_int)
  enddo
  Kd_ref(:,3) = Kd_ref(:,2)

  do m=1,3
    t_post(m) = set_time(86400 * (m + 1)) ! A time that is written as output record m
    PE_ref(m) = tridiag_energy(fx, T_col, Kd_ref(:,m)) * dt_s
    if (m == 3) c%CS%use_test_Kh_profile = .true.
    call enable_averaging(dt_s, t_post(m), fx%diag)
    if (m == 2) then
      call diapyc_energy_req_test(c%h3, dt_s * fx%US%s_to_T, c%tv, fx%G, fx%GV, fx%US, c%CS)
    else
      call diapyc_energy_req_test(c%h3, dt_s * fx%US%s_to_T, c%tv, fx%G, fx%GV, fx%US, c%CS, c%Kd3)
    endif
    call disable_averaging(fx%diag)
  enddo
  call diag_mediator_end(t_post(3), fx%diag, end_diag_manager=.true.)

  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call read_diag_columns(error, ncid, 'EnReqTest_ERt', nz+1, 3, values, found)
    if (found) then
      do m=1,3
        PE_sum = 0.0 ; PE_abs = 0.0
        do K=1,nz+1
          PE_sum = PE_sum + values(K,m)
          PE_abs = PE_abs + abs(values(K,m))
        enddo
        call check_real(error, PE_sum, PE_ref(m), thr=1.0e-6*PE_abs, &
                        more="the sum of EnReqTest_ERt is the tridiagonal energy, "//trim(cases(m))//" [J m-2]")
      enddo
    endif
    if (c%CS%id_Kd > 0) then
      call read_diag_columns(error, ncid, 'EnReqTest_Kd', nz+1, 3, values, found)
      if (found) then
        do m=1,3
          call check_real_array(error, values(:,m), Kd_ref(:,m), thr=1.0e-6*maxval(Kd_ref(:,m)), &
                                more="EnReqTest_Kd, "//trim(cases(m))//" [m2 s-1]")
        enddo
      endif
    endif
    ierr = nf90_close(ncid)
  endif
  call finish(fx, c)
end subroutine test_driver

!> The coupling Kd dt / dz at an interface is limited to 1000 times the thickness of the column, which with five
!! 100 m layers is reached at Kd = 1000 * 500 m * 100 m / 1800 s, about 2.8e4 m2 s-1.  Below the limit, at
!! 10 m2 s-1, and ten times above it, the energy of mixing a pair of layers is that of the hand calculation with
!! the diffusivity that is given or with the limit.  The limit compares a thickness with a vertical distance, so in
!! a run in which H and Z are rescaled differently it is at a different value in MKS units, and these checks fail
!! (#83).
subroutine test_kddt_cap(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(er_case), target :: c ! The state and structures of the test
  real :: Kd_cap ! The diffusivity at which the coupling reaches its limit [m2 s-1]
  real :: E ! The energy requirement [W m-2]

  call begin(fx, c, "er_kddt_cap", [character(len=60) :: 'ENERGY_REQ_COL_HT_SCALING = 0.0'])
  c%T3(:,:,3:5) = 6.0 * fx%US%degC_to_C
  Kd_cap = (1.0e3 * (real(fx%GV%ke) * dz_m) * dz_m) / dt_s
  E = case_energy(fx, c, [0.0, 0.0, 10.0, 0.0, 0.0, 0.0])
  call check_real(error, E, pair_energy(fx, 2, 10.0, 35.0, 6.0, 35.0, 10.0, 0.0), rel=.true., thr=1.0e-8, &
                  more="mixing energy below the limit [W m-2]"//issue_kddt_cap)
  E = case_energy(fx, c, [0.0, 0.0, 10.0*Kd_cap, 0.0, 0.0, 0.0])
  call check_real(error, E, pair_energy(fx, 2, 10.0, 35.0, 6.0, 35.0, Kd_cap, 0.0), rel=.true., thr=1.0e-8, &
                  more="mixing energy above the limit is that at the limit [W m-2]"//issue_kddt_cap)
  call check(error, abs(pair_energy(fx, 2, 10.0, 35.0, 6.0, 35.0, 10.0*Kd_cap, 0.0) - &
                        pair_energy(fx, 2, 10.0, 35.0, 6.0, 35.0, Kd_cap, 0.0)) > 1.0e-5 * abs(E), .true., &
             more="the limit changes the energy by more than the tolerance")
  call finish(fx, c)
end subroutine test_kddt_cap

end module MOM_diapyc_energy_req_tests
