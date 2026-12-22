! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the initialization and the 3-d driver of the diapycnal diffusivity parameterizations in
!! MOM_set_diffusivity, and of the bottom boundary layer turbulence that drives some of them.
!!
!! The tests use the shared grid of the test fixture (a flat 4 x 3 x 5 Cartesian grid, with the Coriolis
!! parameter of 1e-4 s-1 that the drivers request with F_0), a linear equation of state,
!! rho = 1000 - 0.2 T + 0.8 S, and columns of layers that are 100 m thick, with a uniform stratification,
!! so that every quantity that the driver calculates has a simple closed form.  The expected values are
!! hand calculations from the documented formulas of each parameterization, or limiting cases such as a
!! diffusivity that is uniform in space.  Inputs are set in MKS units and converted with the unit scaling
!! and the vertical grid of the fixture, and results are compared in MKS units, so that running the suite
!! with dimensional rescaling tests dimensional consistency.
!!
!! Two known problems of the module have checks in separate programs that fail until they are fixed, so that the
!! programs of the main tests pass:
!!  - #301: with BBL_MIXING_AS_MAX = False, a layer that the bottom drag energy fills takes the
!!    excess energy over its limit instead of the energy that it can still use (collect_bbl_add_bug_tests, in
!!    test_MOM_set_diffusivity_bbl_add).
!!  - #302: with USE_CVMIX_DDIFF, the double diffusivities that are given to the buoyancy flux
!!    diagnostics are copied from arrays that only the other double diffusion scheme sets
!!    (collect_cvmix_vbf_bug_tests, in test_MOM_set_diffusivity_cvmix_vbf).
module MOM_set_diffusivity_tests

use MOM_CVMix_ddiff, only : compute_ddiff_coeffs
use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diagnose_KdWork, only : vbf_CS
use MOM_EOS, only : EOS_type, EOS_init
use MOM_forcing_type, only : forcing, optics_type
use MOM_internal_tides_tests, only : write_h2
use MOM_internal_tides, only : int_tide_CS, internal_tides_init, internal_tides_end, register_int_tide_restarts
use MOM_intrinsic_functions, only : invcosh
use MOM_kappa_shear, only : Kappa_shear_CS, kappa_shear_init, Calculate_kappa_shear
use MOM_open_boundary, only : ocean_OBC_type
use MOM_restart, only : MOM_restart_CS, restart_init, restart_end
use MOM_set_diffusivity, only : set_diffusivity, set_BBL_TKE, set_diffusivity_init, set_diffusivity_end
use MOM_set_diffusivity, only : set_diffusivity_CS
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail, remove_file
use MOM_time_manager, only : time_type, set_time
use MOM_variables, only : thermo_var_ptrs, vertvisc_type
use netcdf, only : nf90_open, nf90_close, nf90_inq_varid, nf90_inquire_variable, nf90_inquire_dimension
use netcdf, only : nf90_get_var, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests, collect_shear_tests, collect_nonbous_tests
public :: collect_bbl_add_bug_tests, collect_cvmix_vbf_bug_tests
public :: sd_case, begin, finish, set_stratified, run_driver, dt_s, dz_m, N2_ref, KD_ref, omega_s

real, parameter :: dt_s = 900.0 !< The time step used for the tests [s]
real, parameter :: dz_m = 100.0 !< The thickness of each layer [m]
real, parameter :: N2_ref = 1.0e-5 !< The squared buoyancy frequency of the default stratification [s-2]
real, parameter :: KD_ref = 2.0e-5 !< The background diffusivity KD of the tests [m2 s-1]
real, parameter :: KV_ref = 1.0e-4 !< The background viscosity KV of the tests [m2 s-1]
real, parameter :: omega_s = 7.2921e-5 !< The default rotation rate OMEGA [s-1]
real, parameter :: f_cor_mks = 1.0e-4 !< The Coriolis parameter of the grid, from F_0 in the drivers [s-1]
real, parameter :: cdrag = 0.003 !< The default bottom drag coefficient [nondim]
real, parameter :: effic = 0.2 !< The default efficiency of bottom drag mixing, BBL_EFFIC [nondim]

!> The model state and the arrays that the diffusivity driver uses, for one test
type :: sd_case
  type(set_diffusivity_CS), pointer :: CS => NULL() !< The control structure of the module
  type(int_tide_CS), pointer :: itCS => NULL() !< The internal tide control structure, which is only set up if
                                               !! requested
  type(MOM_restart_CS), pointer :: restart => NULL() !< The restart structure for the internal tides
  type(EOS_type) :: EOS !< The equation of state
  type(thermo_var_ptrs) :: tv !< The thermodynamic state
  type(forcing) :: fluxes !< The surface forcing
  type(vertvisc_type) :: visc !< The viscosities and bottom boundary layer properties
  type(vbf_CS), pointer :: VBF => NULL() !< The buoyancy flux diagnostic structure
  type(optics_type), pointer :: optics => NULL() !< The optical properties, which are not used
  real, allocatable :: h(:,:,:)    !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: u(:,:,:)    !< Zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)    !< Meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: u_h(:,:,:)  !< Zonal velocity at tracer points [L T-1 ~> m s-1]
  real, allocatable :: v_h(:,:,:)  !< Meridional velocity at tracer points [L T-1 ~> m s-1]
  real, allocatable :: T(:,:,:)    !< Temperature [C ~> degC]
  real, allocatable :: S(:,:,:)    !< Salinity [S ~> ppt]
  real, allocatable :: Kd_int(:,:,:) !< Interface diffusivity [H Z T-1 ~> m2 s-1]
  real, allocatable :: Kd_lay(:,:,:) !< Layer diffusivity [H Z T-1 ~> m2 s-1]
  real, allocatable :: KdT(:,:,:)  !< The extra diffusivity of temperature [H Z T-1 ~> m2 s-1]
  real, allocatable :: KdS(:,:,:)  !< The extra diffusivity of salinity [H Z T-1 ~> m2 s-1]
  integer :: halo_TS = -1          !< The halo size of tracers that is required, from the initialization
  logical :: double_diffuse = .false. !< True if double diffusion is used, from the initialization
end type sd_case

contains

!> Collect the tests of the diffusivity initialization and driver
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("init with default parameters", test_init_defaults), &
    new_unittest("init reads and rescales every parameter", test_init_overrides), &
    new_unittest("init flags for double diffusion, vertex shear and a second call", test_init_flags), &
    new_unittest("background-only diffusivity is uniform and set everywhere", test_background), &
    new_unittest("background elevated diffusivity in the surface layers", test_background_ml), &
    new_unittest("Henyey background diffusivity follows its latitude formula", test_henyey), &
    new_unittest("KD_ADD adds a uniform diffusivity", test_kd_add), &
    new_unittest("dissipation floor sets a minimum diffusivity", test_dissipation_floor), &
    new_unittest("double diffusion regimes match the documented formulas", test_double_diffusion), &
    new_unittest("double diffusion answer dates agree", test_double_diffusion_dates), &
    new_unittest("bottom drag mixing with layered energetics", test_bbl_layered), &
    new_unittest("bottom drag mixing with a simple TKE to Kd and KD_MAX", test_bbl_simple), &
    new_unittest("bottom drag mixing added to the background diffusivity", test_bbl_add), &
    new_unittest("bottom drag mixing answer dates and tidal dissipation", test_bbl_dates), &
    new_unittest("bottom drag mixing driven by Rayleigh drag", test_bbl_rayleigh), &
    new_unittest("bottom drag mixing is not applied on land", test_bbl_land), &
    new_unittest("law of the wall bottom boundary layer mixing", test_lotw), &
    new_unittest("law of the wall mixing driven by Rayleigh drag", test_lotw_rayleigh), &
    new_unittest("mixed layer radiation", test_ml_rad), &
    new_unittest("mixed layer radiation below a mixed layer of several layers", test_ml_rad_deep), &
    new_unittest("bottom drag mixing below a bulk mixed layer is limited by the entrainment", test_bulk_bbl), &
    new_unittest("user-specified diffusivity", test_user_change), &
    new_unittest("debugging output does not change results", test_debug), &
    new_unittest("bottom boundary layer TKE is zero without bottom drag mixing", test_bbl_tke_off), &
    new_unittest("bottom boundary layer TKE from a velocity profile", test_bbl_tke), &
    new_unittest("bottom drag mixing with the default maximum decay scale", test_bbl_max_decay), &
    new_unittest("tidal friction velocity and dissipation in bottom drag mixing", test_bbl_ustar_tidal), &
    new_unittest("tidal friction velocity and dissipation in the law of the wall", test_lotw_tidal), &
    new_unittest("law of the wall mixing in an unstratified column", test_lotw_unstratified), &
    new_unittest("bottom drag mixing in layers of different thicknesses", test_bbl_uneven), &
    new_unittest("bottom drag and background diffusivities for the buoyancy flux diagnostics", test_vbf_bbl_bkgnd), &
    new_unittest("double diffusion via CVMix", test_cvmix_ddiff) ]
end subroutine collect_tests

!> Collect the test of the bottom drag mixing that is added to the other diffusivities, for layers that the energy
!! fills.  It fails until #301 is fixed, so it is in a program of its own.
subroutine collect_bbl_add_bug_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("bottom drag mixing added to full layers is limited by KD_MAX (#301)", &
                         test_bbl_add_full) ]
end subroutine collect_bbl_add_bug_tests

!> Collect the test of the double diffusivities from CVMix that are given to the buoyancy flux diagnostics.  It fails
!! until #302 is fixed, so it is in a program of its own.
subroutine collect_cvmix_vbf_bug_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("CVMix double diffusivities for the buoyancy flux diagnostics (#302)", &
                         test_cvmix_vbf) ]
end subroutine collect_cvmix_vbf_bug_tests

!> Collect the tests for the non-Boussinesq mode, which are all of them except the test of the values that the
!! parameters are set to (the answer date is raised to the first one with the non-Boussinesq algorithms) and the test
!! of the limit of the entrainment below the bulk mixed layer, which derives the thicknesses for Boussinesq layers
subroutine collect_nonbous_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests
  type(unittest_type), allocatable :: all_tests(:) ! All of the tests

  call collect_tests(all_tests)
  tests = [ all_tests(1:1), all_tests(3:20), all_tests(22:) ]
end subroutine collect_nonbous_tests

!> Collect the single test of the diffusivity driver with kappa-shear mixing.  The kappa-shear
!! initialization can only be done once in a program, as the check for several shear-driven mixing schemes
!! counts the schemes in a variable that is saved between calls, so this is in its own program, and
!! the driver sets USE_JACKSON_PARAM and VERTEX_SHEAR.
subroutine collect_shear_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("kappa-shear mixing is added to the background", test_kappa_shear) ]
end subroutine collect_shear_tests

!> Collect the single test that requests the diagnostics of the diffusivity driver
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics of the diffusivity driver", test_diagnostics) ]
end subroutine collect_diag_tests

!> Set up the module and the arrays of the state for a test, which has a uniform state with
!! no velocity, a salinity of 35 ppt and a temperature of 20 degC.
subroutine begin(fx, c, name, params, physical_OBL, int_tides)
  type(test_fixture_type),  intent(inout) :: fx     !< The model setup, which gets the parameters of the test
  type(sd_case), target,    intent(inout) :: c      !< The state and structures of the test
  character(len=*),         intent(in)    :: name   !< The name of the test
  character(len=*),         intent(in)    :: params(:) !< Parameters of the test, in MOM_input format
  logical,        optional, intent(in)    :: int_tides !< If true, set up the internal tide module for the
                                                     !! low-mode diffusivities, which is false by default
  logical,        optional, intent(in)    :: physical_OBL !< If false, there is no physically based
                                                     !! surface boundary layer scheme, which is true by default
  integer :: isd, ied, jsd, jed, nz ! The array bounds
  logical :: phys_OBL ! True if the surface boundary layer is treated by another scheme

  ! KV and KD have defaults for the tests, unless the test sets them.
  if (any(index(params, 'KD =') == 1)) then
    call test_fixture_init(fx, name, ([character(len=60) :: 'KV = 1.0e-4', 'EQN_OF_STATE = "LINEAR"', params]))
  else
    call test_fixture_init(fx, name, ([character(len=60) :: 'KV = 1.0e-4', 'EQN_OF_STATE = "LINEAR"', &
                                      'KD = 2.0e-5', params]))
  endif
  phys_OBL = .true. ; if (present(physical_OBL)) phys_OBL = physical_OBL
  nullify(c%CS) ; nullify(c%itCS) ; nullify(c%restart)
  if (present(int_tides)) then ; if (int_tides) then
    call write_h2(fx, 400.0)
    call restart_init(fx%PF, c%restart)
    call register_int_tide_restarts(fx%G, fx%GV, fx%US, fx%PF, c%itCS, c%restart)
    call internal_tides_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, c%itCS)
  endif ; endif
  call set_diffusivity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, c%CS, c%itCS, c%halo_TS, &
                            c%double_diffuse, phys_OBL)
  call EOS_init(fx%PF, c%EOS, fx%US)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  allocate(c%h(isd:ied,jsd:jed,nz), c%T(isd:ied,jsd:jed,nz), c%S(isd:ied,jsd:jed,nz), source=0.0)
  allocate(c%u_h(isd:ied,jsd:jed,nz), c%v_h(isd:ied,jsd:jed,nz), source=0.0)
  allocate(c%u(fx%G%IsdB:fx%G%IedB,jsd:jed,nz), source=0.0)
  allocate(c%v(isd:ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  allocate(c%Kd_int(isd:ied,jsd:jed,nz+1), c%KdT(isd:ied,jsd:jed,nz+1), c%KdS(isd:ied,jsd:jed,nz+1), source=0.0)
  allocate(c%Kd_lay(isd:ied,jsd:jed,nz), source=0.0)
  allocate(c%visc%ustar_BBL(isd:ied,jsd:jed), c%visc%BBL_meanKE_loss(isd:ied,jsd:jed), &
           c%visc%BBL_meanKE_loss_sqrtCd(isd:ied,jsd:jed), source=0.0)
  allocate(c%visc%Kv_slow(isd:ied,jsd:jed,nz+1), source=0.0)
  allocate(c%VBF)
  c%tv%eqn_of_state => c%EOS
  c%tv%T => c%T ; c%tv%S => c%S
  ! The coordinate reference pressure is given to the equation of state by the user diffusivity and the bulk mixed
  ! layer code.  The linear equation of state does not depend on it, but it is set so that no undefined value is used.
  c%tv%P_Ref = 2.0e7 * fx%US%Pa_to_RL2_T2
  call set_stratified(fx, c, 0.0)
end subroutine begin

!> Release the module and the parameters of a test
subroutine finish(fx, c)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(sd_case),           intent(inout) :: c  !< The state and structures of the test

  call set_diffusivity_end(c%CS)
  deallocate(c%CS)
  if (associated(c%itCS)) call internal_tides_end(c%itCS)
  if (associated(c%restart)) then ; call restart_end(c%restart) ; call remove_file("internal_tides_h2.nc") ; endif
  deallocate(c%VBF)
  deallocate(c%visc%Kv_slow, c%visc%ustar_BBL, c%visc%BBL_meanKE_loss, c%visc%BBL_meanKE_loss_sqrtCd)
  deallocate(c%h, c%u, c%v, c%u_h, c%v_h, c%T, c%S, c%Kd_int, c%Kd_lay, c%KdT, c%KdS)
  call test_fixture_end(fx)
end subroutine finish

!> Set the layer thicknesses to 100 m and the temperature so that the stratification has a uniform
!! squared buoyancy frequency, with a uniform salinity.
subroutine set_stratified(fx, c, N2)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(sd_case),           intent(inout) :: c  !< The state and structures of the test
  real,                    intent(in)    :: N2 !< The squared buoyancy frequency [s-2]
  real :: g, rho0   ! The gravitational acceleration [m s-2] and Boussinesq reference density [kg m-3]
  real :: dbuoy_dT  ! The change in buoyancy with temperature, 0.2 g / rho0 [m s-2 degC-1]
  integer :: k

  g = fx%GV%g_Earth_Z_T2 * (fx%US%Z_to_m * fx%US%s_to_T**2)
  rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  dbuoy_dT = 0.2 * g / rho0
  do k=1,fx%GV%ke
    c%h(:,:,k) = dz_m * fx%GV%m_to_H
    c%T(:,:,k) = (20.0 - (N2 / dbuoy_dT) * ((real(k) - 0.5) * dz_m)) * fx%US%degC_to_C
    c%S(:,:,k) = 35.0 * fx%US%ppt_to_S
  enddo
end subroutine set_stratified

!> Call the diffusivity driver for a test
subroutine run_driver(fx, c)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(sd_case),           intent(inout) :: c  !< The state and structures of the test

  call set_diffusivity(c%u, c%v, c%h, c%u_h, c%v_h, c%tv, c%fluxes, c%optics, c%visc, dt_s*fx%US%s_to_T, &
                       c%Kd_int, fx%G, fx%GV, fx%US, c%CS, c%VBF, c%Kd_lay, c%KdT, c%KdS)
end subroutine run_driver

!> Set the bottom boundary layer friction velocity [m s-1] and the mean kinetic energy loss [m3 s-3] that
!! drive the bottom drag mixing, uniformly in the horizontal.
subroutine set_bbl_forcing(fx, c, ustar, loss)
  type(test_fixture_type), intent(in)    :: fx    !< The model setup
  type(sd_case),           intent(inout) :: c     !< The state and structures of the test
  real,                    intent(in)    :: ustar !< The friction velocity in the bottom boundary layer [m s-1]
  real,                    intent(in)    :: loss  !< The mean kinetic energy loss, with the drag
                                                  !! coefficient accounted for [m3 s-3]

  c%visc%ustar_BBL(:,:) = ustar * (fx%GV%m_to_H * fx%US%T_to_s)
  c%visc%BBL_meanKE_loss(:,:) = loss * (fx%GV%m_to_H * fx%US%m_to_L**2 * fx%US%T_to_s**3)
  c%visc%BBL_meanKE_loss_sqrtCd(:,:) = c%visc%BBL_meanKE_loss(:,:) / sqrt(cdrag)
end subroutine set_bbl_forcing

!> Check that every column of a 3-d field, in internal units, matches the expected profile in MKS units
subroutine check_columns(error, fx, field, factor, expected, label, rel)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: field(fx%G%isd:,fx%G%jsd:,:) !< The field, on the data domain [A]
  real,                    intent(in) :: factor      !< The factor that converts the field to MKS [a A-1]
  real,                    intent(in) :: expected(:) !< The expected profile in MKS units [a]
  character(len=*),        intent(in) :: label !< A description of the field
  real,                    intent(in) :: rel   !< The tolerance relative to the largest expected value [nondim]
  integer :: i, j ! Horizontal indices

  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, field(i,j,:) * factor, expected, thr=rel*maxval(abs(expected)), &
                          more=label//" at i,j = "//to_str(i)//","//to_str(j))
  enddo ; enddo
end subroutine check_columns

!> A string with an integer
function to_str(n) result(s)
  integer, intent(in) :: n !< An integer
  character(len=:), allocatable :: s !< The integer in a string
  character(len=12) :: buf ! A buffer for the number

  write(buf, '(i0)') n
  s = trim(buf)
end function to_str

!> The sum over the four faces of a tracer cell of the area of the face times the square of a velocity that
!! is uniform in the horizontal, divided by the area of the cell, with the zonal velocity on the zonal faces and the
!! meridional velocity on the meridional faces [m2 s-2].  This is the factor of the Rayleigh drag work that is
!! 0.5 sum(areaCu Ray u2 + areaCv Ray v2) IareaT / Ray.
real function face_weighted_u2(fx, i, j, Uf, Vf)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: i  !< The i-index of the tracer cell
  integer,                 intent(in) :: j  !< The j-index of the tracer cell
  real,                    intent(in) :: Uf !< The zonal velocity [m s-1]
  real,                    intent(in) :: Vf !< The meridional velocity [m s-1]

  face_weighted_u2 = 0.5 * ((fx%G%areaCu(i-1,j) + fx%G%areaCu(i,j)) * Uf**2 + &
                            (fx%G%areaCv(i,j-1) + fx%G%areaCv(i,j)) * Vf**2) / fx%G%areaT(i,j)
end function face_weighted_u2

!> Check the default values of the parameters, in MKS units
subroutine test_init_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  type(set_diffusivity_CS), pointer :: CS ! The control structure of the module
  real :: hz, kd ! The conversion from [H Z T-1] to [m2 s-1] and a diffusivity [m2 s-1]

  call begin(fx, c, "sd_init_defaults", [character(len=60) ::])
  CS => c%CS
  hz = fx%GV%HZ_T_to_m2_s
  call check(error, associated(CS), .true., more="the control structure is allocated")
  call check(error, CS%initialized, .true., more="the control structure is marked as initialized")
  call check(error, associated(CS%diag), .true., more="the diagnostic handle is stored")
  call check_real(error, CS%FluxRi_max, 0.2, more="default FLUX_RI_MAX")
  call check_real(error, CS%omega * fx%US%s_to_T, omega_s, more="default OMEGA [s-1]", thr=1.0e-12)
  call check(error, CS%answer_date, 99991231, more="default SET_DIFF_ANSWER_DATE")
  call check(error, CS%LOTW_BBL_answer_date, 99991231, more="default LOTW_BBL_ANSWER_DATE")
  call check(error, CS%drag_diff_answer_date, 99991231, more="default DRAG_DIFFUSIVITY_ANSWER_DATE")
  call check(error, CS%bottomdraglaw, .true., more="default BOTTOMDRAGLAW")
  call check_real(error, CS%cdrag, cdrag, more="default CDRAG")
  call check_real(error, CS%BBL_effic / fx%US%L_to_Z**2, effic, more="default BBL_EFFIC")
  call check_real(error, CS%IMax_decay * fx%GV%m_to_H, 1.0 / 200.0, more="default BBL_MIXING_MAX_DECAY [m-1]")
  call check(error, CS%BBL_mixing_as_max, .true., more="default BBL_MIXING_AS_MAX")
  call check(error, CS%use_LOTW_BBL_diffusivity, .false., more="default USE_LOTW_BBL_DIFFUSIVITY")
  call check_real(error, CS%dz_BBL_avg_min, 0.0, more="default DZ_BBL_AVG_MIN")
  call check(error, CS%simple_TKE_to_Kd, .false., more="default SIMPLE_TKE_TO_KD")
  call check(error, CS%use_int_tides, .false., more="default INTERNAL_TIDES")
  call check(error, CS%use_tidal_mixing, .false., more="tidal mixing is off by default")
  call check(error, CS%ML_radiation, .false., more="default ML_RADIATION")
  call check(error, CS%bulkmixedlayer, .false., more="no bulk mixed layer when the grid has no mixed layers")
  call check_real(error, CS%Kv * hz, KV_ref, more="KV [m2 s-1]", thr=1.0e-15)
  call check_real(error, CS%Kd * hz, KD_ref, more="KD [m2 s-1]", thr=1.0e-15)
  call check_real(error, CS%Kd_min * hz, 0.01 * KD_ref, more="default KD_MIN is 1% of KD [m2 s-1]", thr=1.0e-17)
  call check(error, CS%Kd_max < 0.0, .true., more="default KD_MAX is negative, for no limit")
  call check_real(error, CS%Kd_add, 0.0, more="default KD_ADD")
  call check_real(error, CS%Kd_smooth * hz, 1.0e-6, more="default KD_SMOOTH [m2 s-1]", thr=1.0e-18)
  call check(error, CS%debug, .false., more="default DEBUG")
  call check(error, CS%user_change_diff, .false., more="default USER_CHANGE_DIFFUSIVITY")
  call check_real(error, CS%dissip_min, 0.0, more="default DISSIPATION_MIN")
  call check_real(error, CS%dissip_N0, 0.0, more="default DISSIPATION_N0")
  call check_real(error, CS%dissip_N1, 0.0, more="default DISSIPATION_N1")
  call check_real(error, CS%dissip_Kd_min, 0.0, more="default DISSIPATION_KD_MIN")
  call check_real(error, CS%dissip_N2, 0.0, more="no N2-dependent dissipation floor by default")
  call check(error, CS%limit_dissipation, .false., more="no dissipation floor by default")
  call check(error, CS%double_diffusion, .false., more="default DOUBLE_DIFFUSION")
  call check(error, CS%use_CVMix_ddiff, .false., more="default USE_CVMIX_DDIFF")
  call check(error, CS%useKappaShear, .false., more="default USE_JACKSON_PARAM")
  call check(error, CS%use_CVMix_shear, .false., more="CVMix shear is off by default")
  call check(error, c%halo_TS, 0, more="no halo is needed for tracers without vertex shear")
  call check(error, c%double_diffuse, .false., more="no double diffusion by default")
  kd = CS%Kd * hz
  call check_real(error, kd, KD_ref, more="KD again [m2 s-1]", thr=1.0e-15)
  call finish(fx, c)
end subroutine test_init_defaults

!> Every parameter that is set in the parameter file is read, with the scaling of its units.
subroutine test_init_overrides(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  type(set_diffusivity_CS), pointer :: CS ! The control structure of the module
  real :: hz ! The conversion from [H Z T-1] to [m2 s-1]
  real :: w ! The conversion from [R Z3 T-3] to [W m-2], divided by the scaling of the distances [m W-1 m-2]

  ! USER_CHANGE_DIFFUSIVITY is given with a USER_KD_ADD and valid ranges because of #58: with USER_KD_ADD = 0
  ! (its default), user_change_diff_init does not read USER_KD_ADD_LAT_RANGE or USER_KD_ADD_RHO_RANGE, but still checks
  ! them, so the initialization stops with "bad latitude range" or not depending on what the memory holds.
  call begin(fx, c, "sd_init_overrides", [character(len=60) :: &
      'USER_KD_ADD = 1.0e-4', 'USER_KD_ADD_LAT_RANGE = -1.0e9, -1.0e8, 1.0e8, 1.0e9', &
      'USER_KD_ADD_RHO_RANGE = 900.0, 950.0, 1050.0, 1100.0', &
      'FLUX_RI_MAX = 0.15', 'OMEGA = 6.0e-5', 'SET_DIFF_ANSWER_DATE = 20230101', &
      'ML_RADIATION = True', 'ML_RAD_EFOLD_COEFF = 0.3', 'ML_RAD_BUG = True', 'ML_RAD_KD_MAX = 2.0e-3', &
      'ML_RAD_COEFF = 0.25', 'ML_RAD_APPLY_TKE_DECAY = False', 'MSTAR = 1.1', 'TKE_DECAY = 2.0', &
      'ML_OMEGA_FRAC = 0.3', 'CDRAG = 0.002', 'BBL_EFFIC = 0.15', 'BBL_MIXING_MAX_DECAY = 400.0', &
      'BBL_MIXING_AS_MAX = False', 'USE_LOTW_BBL_DIFFUSIVITY = True', 'LOTW_BBL_USE_OMEGA = False', &
      'VON_KARMAN_BBL = 0.38', 'LOTW_BBL_ANSWER_DATE = 20240101', 'DRAG_DIFFUSIVITY_ANSWER_DATE = 20250101', &
      'DZ_BBL_AVG_MIN = 5.0', 'SIMPLE_TKE_TO_KD = True', 'KD_MAX = 0.01', 'KD_ADD = 3.0e-6', &
      'KD_MIN = 1.0e-6', 'KD_SMOOTH = 2.0e-6', 'DEBUG = True', 'USER_CHANGE_DIFFUSIVITY = True', &
      'DISSIPATION_MIN = 1.0e-9', 'DISSIPATION_N0 = 2.0e-9', 'DISSIPATION_N1 = 3.0e-9', &
      'DISSIPATION_KD_MIN = 1.0e-5', 'DOUBLE_DIFFUSION = True', 'MAX_RRHO_SALT_FINGERS = 2.1', &
      'MAX_SALT_DIFF_SALT_FINGERS = 2.0e-4', 'KV_MOLECULAR = 2.0e-6', 'DOUBLE_DIFFUSION_ANSWER_DATE = 20270101'])
  CS => c%CS
  hz = fx%GV%HZ_T_to_m2_s
  w = fx%US%RZ3_T3_to_W_m2 * fx%US%m_to_Z
  call check_real(error, CS%FluxRi_max, 0.15, more="FLUX_RI_MAX")
  call check_real(error, CS%omega * fx%US%s_to_T, 6.0e-5, more="OMEGA [s-1]", thr=1.0e-12)
  call check(error, CS%answer_date, 20230101, more="SET_DIFF_ANSWER_DATE")
  call check(error, CS%ML_radiation, .true., more="ML_RADIATION")
  call check_real(error, CS%ML_rad_efold_coeff, 0.3, more="ML_RAD_EFOLD_COEFF")
  call check(error, CS%ML_rad_bug, .true., more="ML_RAD_BUG")
  call check_real(error, CS%ML_rad_kd_max * hz, 2.0e-3, more="ML_RAD_KD_MAX [m2 s-1]", thr=1.0e-15)
  call check_real(error, CS%ML_rad_coeff, 0.25, more="ML_RAD_COEFF")
  call check(error, CS%ML_rad_TKE_decay, .false., more="ML_RAD_APPLY_TKE_DECAY")
  call check_real(error, CS%mstar, 1.1, more="MSTAR")
  call check_real(error, CS%TKE_decay, 2.0, more="TKE_DECAY")
  call check_real(error, CS%ML_omega_frac, 0.3, more="ML_OMEGA_FRAC")
  call check_real(error, CS%ustar_min * (fx%US%Z_to_m * fx%US%s_to_T), 2.0e-4 * 6.0e-5 * &
                  ((fx%GV%Angstrom_Z + fx%GV%dZ_subroundoff) * fx%US%Z_to_m), rel=.true., thr=1.0e-10, &
                  more="the minimum ustar follows OMEGA and the smallest thickness [m s-1]")
  call check_real(error, CS%cdrag, 0.002, more="CDRAG")
  call check_real(error, CS%BBL_effic / fx%US%L_to_Z**2, 0.15, more="BBL_EFFIC")
  call check_real(error, CS%IMax_decay * fx%GV%m_to_H, 1.0 / 400.0, more="BBL_MIXING_MAX_DECAY [m-1]")
  call check(error, CS%BBL_mixing_as_max, .false., more="BBL_MIXING_AS_MAX")
  call check(error, CS%use_LOTW_BBL_diffusivity, .true., more="USE_LOTW_BBL_DIFFUSIVITY")
  call check(error, CS%LOTW_BBL_use_omega, .false., more="LOTW_BBL_USE_OMEGA")
  call check_real(error, CS%von_Karm, 0.38, more="VON_KARMAN_BBL")
  call check(error, CS%LOTW_BBL_answer_date, 20240101, more="LOTW_BBL_ANSWER_DATE")
  call check_real(error, CS%dz_BBL_avg_min * fx%US%Z_to_m, 5.0, more="DZ_BBL_AVG_MIN [m]")
  call check(error, CS%simple_TKE_to_Kd, .true., more="SIMPLE_TKE_TO_KD")
  call check_real(error, CS%Kd_max * hz, 0.01, more="KD_MAX [m2 s-1]", thr=1.0e-15)
  call check_real(error, CS%Kd_add * hz, 3.0e-6, more="KD_ADD [m2 s-1]", thr=1.0e-15)
  call check_real(error, CS%Kd_min * hz, 1.0e-6, more="KD_MIN [m2 s-1]", thr=1.0e-15)
  call check_real(error, CS%Kd_smooth * hz, 2.0e-6, more="KD_SMOOTH [m2 s-1]", thr=1.0e-15)
  call check(error, CS%debug, .true., more="DEBUG")
  call check(error, CS%user_change_diff, .true., more="USER_CHANGE_DIFFUSIVITY")
  call check_real(error, CS%dissip_min * w, 1.0e-9, more="DISSIPATION_MIN [W m-3]", thr=1.0e-18)
  call check_real(error, CS%dissip_N0 * w, 2.0e-9, more="DISSIPATION_N0 [W m-3]", thr=1.0e-18)
  call check_real(error, CS%dissip_N1 * w * fx%US%T_to_s, 3.0e-9, more="DISSIPATION_N1 [J m-3]", thr=1.0e-18)
  call check_real(error, CS%dissip_Kd_min * hz, 1.0e-5, more="DISSIPATION_KD_MIN [m2 s-1]", thr=1.0e-15)
  call check(error, CS%limit_dissipation, .true., more="a dissipation floor is set")
  call check_real(error, CS%dissip_N2, CS%dissip_Kd_min * fx%GV%H_to_RZ / 0.15, &
                  more="the N2 dissipation coefficient is DISSIPATION_KD_MIN * H_to_RZ / FLUX_RI_MAX", rel=.true., &
                  thr=1.0e-12)
  call check(error, CS%double_diffusion, .true., more="DOUBLE_DIFFUSION")
  call check_real(error, CS%Max_Rrho_salt_fingers, 2.1, more="MAX_RRHO_SALT_FINGERS")
  call check_real(error, CS%Max_salt_diff_salt_fingers * hz, 2.0e-4, more="MAX_SALT_DIFF_SALT_FINGERS [m2 s-1]", &
                  thr=1.0e-15)
  call check_real(error, CS%Kv_molecular * hz, 2.0e-6, more="KV_MOLECULAR [m2 s-1]", thr=1.0e-15)
  call check(error, CS%double_diff_answer_date, 20270101, more="DOUBLE_DIFFUSION_ANSWER_DATE")
  call check(error, c%double_diffuse, .true., more="double diffusion is reported to the caller")
  call finish(fx, c)
end subroutine test_init_overrides

!> Parameters that change the information returned by the initialization, and a second call to it
subroutine test_init_flags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  type(set_diffusivity_CS), pointer :: first ! The control structure after the first call
  integer :: halo, n ! The halo size argument of the second call, which it leaves undefined, and an answer date
  logical :: dd ! The double diffusion argument of the second call, which it leaves undefined

  call begin(fx, c, "sd_init_ml_omega", [character(len=60) :: 'ML_RADIATION = True', 'ML_USE_OMEGA = True'])
  call check(error, c%CS%useKappaShear, .false., more="kappa shear is not used by default")
  call check(error, c%halo_TS, 0, more="no tracer halo is needed without vertex shear")
  call check(error, c%double_diffuse, .false., more="no double diffusion without it being requested")
  call check_real(error, c%CS%ML_omega_frac, 1.0, more="the deprecated ML_USE_OMEGA sets the fraction to 1")
  ! A second call with an associated control structure only warns, and changes nothing.  Its halo_TS and
  ! double_diffuse arguments are intent(out), and the early return leaves them undefined (#272),
  ! so they cannot be checked: a value stored in them before the call need not survive it, and with
  ! optimization it does not.
  first => c%CS
  call set_diffusivity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, c%CS, c%itCS, halo, dd, .true.)
  call check(error, associated(c%CS, first), .true., more="a second call leaves the control structure alone")
  call finish(fx, c)

  call begin(fx, c, "sd_init_ddiff", [character(len=60) :: 'DOUBLE_DIFFUSION = True'])
  call check(error, c%double_diffuse, .true., more="DOUBLE_DIFFUSION is reported")
  call check_real(error, c%CS%Max_Rrho_salt_fingers, 1.9, more="default MAX_RRHO_SALT_FINGERS")
  call check_real(error, c%CS%Max_salt_diff_salt_fingers * fx%GV%HZ_T_to_m2_s, 1.0e-4, &
                  more="default MAX_SALT_DIFF_SALT_FINGERS [m2 s-1]", thr=1.0e-15)
  call check_real(error, c%CS%Kv_molecular * fx%GV%HZ_T_to_m2_s, 1.5e-6, more="default KV_MOLECULAR [m2 s-1]", &
                  thr=1.0e-15)
  call check(error, c%CS%double_diff_answer_date, 20261231, more="default DOUBLE_DIFFUSION_ANSWER_DATE")
  call finish(fx, c)

  call begin(fx, c, "sd_init_lotw", [character(len=60) :: 'USE_LOTW_BBL_DIFFUSIVITY = True', 'KD_MAX = 1.0e-2'])
  call check(error, c%CS%LOTW_BBL_use_omega, .true., more="default LOTW_BBL_USE_OMEGA")
  call check_real(error, c%CS%von_Karm, 0.41, more="default VON_KARMAN_BBL follows VON_KARMAN_CONST")
  n = c%CS%drag_diff_answer_date
  call check(error, n, 99991231, more="the drag diffusivity date is not used with law of the wall mixing")
  call finish(fx, c)

  ! Without bottom drag mixing, the law of the wall is not used even if it is requested.
  call begin(fx, c, "sd_init_nodrag", [character(len=60) :: 'BOTTOMDRAGLAW = False', &
                                       'USE_LOTW_BBL_DIFFUSIVITY = True'])
  call check(error, c%CS%use_LOTW_BBL_diffusivity, .false., more="law of the wall needs the drag law")
  call check_real(error, c%CS%BBL_effic, 0.0, more="no BBL mixing efficiency without the drag law")
  call finish(fx, c)
end subroutine test_init_flags

!> With only a constant background diffusivity, the diffusivity is KD in the interior, and the background
!! viscosity added to Kv_slow is KV plus the Prandtl number (1) times KD.
subroutine test_background(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real, allocatable :: kd_exp(:), kdl_exp(:), kv_exp(:) ! Expected profiles [m2 s-1]
  real, allocatable :: save_int(:,:,:) ! The interface diffusivity of the first call [H Z T-1 ~> m2 s-1]
  integer :: nz

  call begin(fx, c, "sd_background", [character(len=60) :: 'BOTTOMDRAGLAW = False'])
  nz = fx%GV%ke
  call set_stratified(fx, c, N2_ref)
  call run_driver(fx, c)
  ! Interfaces 2 to nz have KD, interface 1 copies the top layer and the bottom interface has none.
  allocate(kd_exp(nz+1), kdl_exp(nz), kv_exp(nz+1))
  kd_exp(:) = KD_ref ; kd_exp(nz+1) = 0.0
  kdl_exp(:) = KD_ref
  kv_exp(:) = KV_ref + KD_ref ; kv_exp(1) = KV_ref ; kv_exp(nz+1) = KV_ref
  call check_columns(error, fx, c%Kd_int, fx%GV%HZ_T_to_m2_s, kd_exp, "interface diffusivity", 1.0e-12)
  call check_columns(error, fx, c%Kd_lay, fx%GV%HZ_T_to_m2_s, kdl_exp, "layer diffusivity", 1.0e-12)
  call check_columns(error, fx, c%visc%Kv_slow, fx%GV%HZ_T_to_m2_s, kv_exp, "slow viscosity KV + Pr KD", 1.0e-12)
  call check_columns(error, fx, c%KdT, fx%GV%HZ_T_to_m2_s, 0.0 * kd_exp, "no extra temperature diffusivity", 0.0)
  call check_columns(error, fx, c%KdS, fx%GV%HZ_T_to_m2_s, 0.0 * kd_exp, "no extra salinity diffusivity", 0.0)
  ! The halos are filled with the background values, too.
  call check_real(error, c%Kd_int(fx%G%isd,fx%G%jsd,2) * fx%GV%HZ_T_to_m2_s, KD_ref, more="halo diffusivity [m2 s-1]", &
                  thr=1.0e-17)
  call check_real(error, c%visc%Kv_slow(fx%G%isd,fx%G%jsd,3) * fx%GV%HZ_T_to_m2_s, KV_ref, &
                  more="halo viscosity is KV [m2 s-1]", thr=1.0e-17)

  ! The interface diffusivity does not depend on whether the layer diffusivity is requested.
  allocate(save_int, mold=c%Kd_int) ; save_int(:,:,:) = c%Kd_int(:,:,:)
  c%Kd_int(:,:,:) = -1.0
  call set_diffusivity(c%u, c%v, c%h, c%u_h, c%v_h, c%tv, c%fluxes, c%optics, c%visc, dt_s*fx%US%s_to_T, &
                       c%Kd_int, fx%G, fx%GV, fx%US, c%CS, c%VBF)
  call check_columns(error, fx, c%Kd_int, fx%GV%HZ_T_to_m2_s, kd_exp, "interface diffusivity without Kd_lay", 1.0e-12)
  call check_real(error, maxval(abs(c%Kd_int(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:) - &
                                    save_int(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:))), 0.0, &
                  more="the interface diffusivity is the same without Kd_lay", thr=0.0)
  call finish(fx, c)
end subroutine test_background

!> Without a physically based surface boundary layer scheme, the diffusivity is KD_ML_TOT in the top
!! HMIX_FIXED of the water column, KD below twice HMIX_FIXED, and a linear ramp in between.
subroutine test_background_ml(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real :: kd_ml, hmix, zc ! KD_ML_TOT [m2 s-1], HMIX_FIXED [m] and the depth of the center of a layer [m]
  real, allocatable :: kdl_exp(:), kd_exp(:) ! Expected layer and interface diffusivities [m2 s-1]
  integer :: k, nz

  kd_ml = 1.0e-3 ; hmix = 180.0
  call begin(fx, c, "sd_background_ml", [character(len=60) :: 'BOTTOMDRAGLAW = False', 'KD_ML_TOT = 1.0e-3', &
                                         'HMIX_FIXED = 180.0'], physical_OBL=.false.)
  nz = fx%GV%ke
  allocate(kdl_exp(nz), kd_exp(nz+1))
  call set_stratified(fx, c, N2_ref)
  call run_driver(fx, c)
  do k=1,nz
    zc = (real(k) - 0.5) * dz_m
    if (zc <= hmix) then ; kdl_exp(k) = kd_ml
    elseif (zc >= 2.0*hmix) then ; kdl_exp(k) = KD_ref
    else ! A linear ramp from KD_ML_TOT at HMIX_FIXED to KD at twice HMIX_FIXED
      kdl_exp(k) = kd_ml + (KD_ref - kd_ml) * ((zc - hmix) / hmix)
    endif
  enddo
  kd_exp(1) = kdl_exp(1) ; kd_exp(nz+1) = 0.0
  do k=2,nz ; kd_exp(k) = 0.5 * (kdl_exp(k-1) + kdl_exp(k)) ; enddo
  call check_columns(error, fx, c%Kd_lay, fx%GV%HZ_T_to_m2_s, kdl_exp, "layer diffusivity ramp", 1.0e-10)
  call check_columns(error, fx, c%Kd_int, fx%GV%HZ_T_to_m2_s, kd_exp, "interface diffusivity ramp", 1.0e-10)
  call finish(fx, c)
end subroutine test_background_ml

!> The Henyey et al. latitude dependence, as described in Harrison and Hallberg (2008), scales the
!! background diffusivity by |sin(lat)| acosh(N0/(2 Omega |sin(lat)|)) / (sin(30 deg) acosh(N0/(2 Omega sin(30 deg)))),
!! with a floor of KD_MIN.
subroutine test_henyey(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real :: lat, s, ratio, kd_exp ! Latitude [degrees], its sine [nondim], the scaling [nondim] and Kd [m2 s-1]
  real :: pi_180 ! The conversion from degrees to radians [radians degree-1]
  integer :: i, j, nz

  call begin(fx, c, "sd_henyey", [character(len=60) :: 'BOTTOMDRAGLAW = False', 'HENYEY_IGW_BACKGROUND = True', &
                                  'HENYEY_MAX_LAT = 1.0e9', 'KD_MIN = 1.0e-6'])
  nz = fx%GV%ke
  pi_180 = atan(1.0) / 45.0
  call set_stratified(fx, c, N2_ref)
  call run_driver(fx, c)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    lat = fx%G%geoLatT(i,j)
    s = abs(sin(lat * pi_180))
    ratio = (s * invcosh(20.0 / max(1.0e-10, s))) * (2.0 / invcosh(40.0))
    kd_exp = max(1.0e-6, KD_ref * ratio)
    call check_real(error, c%Kd_lay(i,j,3) * fx%GV%HZ_T_to_m2_s, kd_exp, rel=.true., thr=1.0e-10, &
                    more="layer diffusivity follows the Henyey formula at j = "//to_str(j))
    call check_real(error, c%Kd_int(i,j,3) * fx%GV%HZ_T_to_m2_s, kd_exp, rel=.true., thr=1.0e-10, &
                    more="interface diffusivity follows the Henyey formula at j = "//to_str(j))
  enddo ; enddo
  call check(error, abs(c%Kd_lay(fx%G%isc,fx%G%jsc,3) - c%Kd_lay(fx%G%isc,fx%G%jec,3)) > 0.0, .true., &
             more="the diffusivity differs between latitudes")
  call finish(fx, c)
end subroutine test_henyey

!> KD_ADD is added at every interface (including the top and the bottom) and in every layer, and
!! its value is given to the buoyancy flux diagnostics.
subroutine test_kd_add(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real, allocatable :: kd_exp(:), kdl_exp(:) ! Expected profiles [m2 s-1]
  integer :: nz

  call begin(fx, c, "sd_kd_add", [character(len=60) :: 'BOTTOMDRAGLAW = False', 'KD_ADD = 3.0e-6'])
  nz = fx%GV%ke
  call set_stratified(fx, c, N2_ref)
  c%VBF%Kd_add = -1.0
  call run_driver(fx, c)
  allocate(kd_exp(nz+1), kdl_exp(nz))
  kd_exp(:) = KD_ref + 3.0e-6 ; kdl_exp(:) = KD_ref + 3.0e-6
  kd_exp(nz+1) = 3.0e-6 ! The bottom interface has no background diffusivity
  call check_columns(error, fx, c%Kd_int, fx%GV%HZ_T_to_m2_s, kd_exp, "interface diffusivity with KD_ADD", 1.0e-12)
  call check_columns(error, fx, c%Kd_lay, fx%GV%HZ_T_to_m2_s, kdl_exp, "layer diffusivity with KD_ADD", 1.0e-12)
  call check_real(error, c%VBF%Kd_add * fx%GV%HZ_T_to_m2_s, 3.0e-6, more="the added diffusivity for the diagnostics", &
                  thr=1.0e-17)
  call finish(fx, c)
end subroutine test_kd_add

!> A floor on the dissipation gives a floor on the diffusivity of Kd_min N2 / (N2 + Omega2)
!! at interfaces where the buoyancy frequency is N, because the flux Richardson number is Ri_f
!! N2/(N2+Omega2) and the dissipation floor is Kd_min N2 rho0 / Ri_f.
subroutine test_dissipation_floor(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real :: floor ! The expected floor on the diffusivity [m2 s-1]
  real, allocatable :: kd_exp(:), kdl_exp(:) ! Expected profiles [m2 s-1]
  integer :: nz

  call begin(fx, c, "sd_dissipation", [character(len=60) :: 'BOTTOMDRAGLAW = False', 'DISSIPATION_KD_MIN = 1.0e-3'])
  nz = fx%GV%ke
  call set_stratified(fx, c, N2_ref)
  call run_driver(fx, c)
  floor = 1.0e-3 * N2_ref / (N2_ref + omega_s**2)
  allocate(kd_exp(nz+1), kdl_exp(nz))
  kd_exp(:) = floor ; kd_exp(1) = KD_ref ; kd_exp(nz+1) = 0.0
  kdl_exp(:) = KD_ref ; kdl_exp(2:nz-1) = floor
  ! The interfaces are floored from 2 to nz, and the layers from 2 to nz-1.  The thickness filling
  ! changes the stratification at the ends of the column by a relative 1e-7, so the tolerance is looser.
  call check_columns(error, fx, c%Kd_int, fx%GV%HZ_T_to_m2_s, kd_exp, "interface diffusivity floor", 1.0e-5)
  call check_columns(error, fx, c%Kd_lay, fx%GV%HZ_T_to_m2_s, kdl_exp, "layer diffusivity floor", 1.0e-5)
  call finish(fx, c)

  ! A floor below the background diffusivity does nothing.
  call begin(fx, c, "sd_dissipation_low", [character(len=60) :: 'BOTTOMDRAGLAW = False', &
                                           'DISSIPATION_KD_MIN = 1.0e-6'])
  call set_stratified(fx, c, N2_ref)
  call run_driver(fx, c)
  kd_exp(:) = KD_ref ; kd_exp(nz+1) = 0.0
  call check_columns(error, fx, c%Kd_int, fx%GV%HZ_T_to_m2_s, kd_exp, "a low floor leaves KD", 1.0e-12)
  call finish(fx, c)

  ! The other forms of floor, a constant dissipation and one proportional to N, give Kd = eps Ri_f/(rho0 (N2+Omega2)).
  call begin(fx, c, "sd_dissipation_n", [character(len=60) :: 'BOTTOMDRAGLAW = False', &
                                         'DISSIPATION_MIN = 1.0e-8', 'DISSIPATION_N0 = 2.0e-8', &
                                         'DISSIPATION_N1 = 1.0e-3'])
  call set_stratified(fx, c, N2_ref)
  call run_driver(fx, c)
  ! The greatest of the three floors is N0 + N1 N = 2e-8 + 1e-3 * sqrt(1e-5) = 3.2e-6 W m-3.
  floor = (2.0e-8 + 1.0e-3 * sqrt(N2_ref)) * (0.2 / (fx%GV%Rho0 * fx%US%R_to_kg_m3 * (N2_ref + omega_s**2)))
  kd_exp(:) = floor ; kd_exp(1) = KD_ref ; kd_exp(nz+1) = 0.0
  call check_columns(error, fx, c%Kd_int, fx%GV%HZ_T_to_m2_s, kd_exp, &
        "interface diffusivity from the N-dependent floor", &
                     1.0e-5)
  ! The layers from 2 to nz-1 have the same floor, with the buoyancy frequency of the layers, which is the same.
  kdl_exp(:) = KD_ref ; kdl_exp(2:nz-1) = floor
  call check_columns(error, fx, c%Kd_lay, fx%GV%HZ_T_to_m2_s, kdl_exp, "layer diffusivity from the N-dependent floor", &
                     1.0e-5)
  call finish(fx, c)

  ! With a constant floor that is the largest of the three, DISSIPATION_MIN sets the floor, at the interfaces
  ! and in the layers.  The N-dependent floor is 1e-8 + 1e-4 * sqrt(1e-5) = 3.3e-7 W m-3.
  call begin(fx, c, "sd_dissipation_min", [character(len=60) :: 'BOTTOMDRAGLAW = False', &
                                           'DISSIPATION_MIN = 1.0e-5', 'DISSIPATION_N0 = 1.0e-8', &
                                           'DISSIPATION_N1 = 1.0e-4'])
  call set_stratified(fx, c, N2_ref)
  call run_driver(fx, c)
  floor = 1.0e-5 * (0.2 / (fx%GV%Rho0 * fx%US%R_to_kg_m3 * (N2_ref + omega_s**2)))
  call check(error, floor > 2.0 * KD_ref, .true., more="the constant floor is above the background")
  call check(error, 1.0e-5 > 2.0 * (1.0e-8 + 1.0e-4 * sqrt(N2_ref)), .true., &
             more="the constant floor is the largest of the three")
  kd_exp(:) = floor ; kd_exp(1) = KD_ref ; kd_exp(nz+1) = 0.0
  kdl_exp(:) = KD_ref ; kdl_exp(2:nz-1) = floor
  call check_columns(error, fx, c%Kd_int, fx%GV%HZ_T_to_m2_s, kd_exp, "interface diffusivity from DISSIPATION_MIN", &
                     1.0e-5)
  call check_columns(error, fx, c%Kd_lay, fx%GV%HZ_T_to_m2_s, kdl_exp, "layer diffusivity from DISSIPATION_MIN", &
                     1.0e-5)
  call finish(fx, c)
end subroutine test_dissipation_floor

!> Set the temperature and salinity of the columns, with the same linear profile in the vertical in each column
!! but different gradients in different columns: the jump in temperature [degC] and salinity [ppt] between a layer
!! and the one below it, positive when the upper layer is warmer or saltier.
subroutine set_ts_columns(fx, c, dT, dS)
  type(test_fixture_type), intent(in)    :: fx    !< The model setup
  type(sd_case),           intent(inout) :: c     !< The state and structures of the test
  real,                    intent(in)    :: dT(:) !< The temperature decrease downward in each column [degC]
  real,                    intent(in)    :: dS(:) !< The salinity decrease downward in each column [ppt]
  integer :: i, k, ii

  do i=fx%G%isd,fx%G%ied
    ii = min(max(i - fx%G%isc + 1, 1), size(dT))
    do k=1,fx%GV%ke
      c%T(i,:,k) = (20.0 - dT(ii) * real(k-1)) * fx%US%degC_to_C
      c%S(i,:,k) = (35.0 - dS(ii) * real(k-1)) * fx%US%ppt_to_S
    enddo
  enddo
end subroutine set_ts_columns

!> The double diffusivities of temperature and salinity of one column, with the same coefficients as the
!! linear equation of state of the tests: alpha dT = 0.2 dT and beta dS = 0.8 dS are the density differences from
!! the temperature and salinity differences between layers.
subroutine dd_expected(dT, dS, rmax, kdmax, kvmol, KT, KS)
  real, intent(in)  :: dT    !< The temperature decrease downward between layers [degC]
  real, intent(in)  :: dS    !< The salinity decrease downward between layers [ppt]
  real, intent(in)  :: rmax  !< The maximum density ratio for salt fingers [nondim]
  real, intent(in)  :: kdmax !< The maximum salt diffusivity of salt fingers [m2 s-1]
  real, intent(in)  :: kvmol !< The molecular viscosity [m2 s-1]
  real, intent(out) :: KT    !< The diffusivity of temperature [m2 s-1]
  real, intent(out) :: KS    !< The diffusivity of salinity [m2 s-1]
  real :: alpha, beta, R, kd, pr ! The density differences [kg m-3], their ratio, the diffusivity and the Prandtl number

  alpha = 0.2 * dT ; beta = 0.8 * dS
  KT = 0.0 ; KS = 0.0
  if ((alpha > beta) .and. (beta > 0.0)) then ! Salt fingers
    R = min(alpha / beta, rmax)
    kd = kdmax * (1.0 - (R - 1.0) / (rmax - 1.0))**3
    KT = 0.7 * kd ; KS = kd
  elseif ((alpha < 0.0) .and. (beta < 0.0) .and. (alpha > beta)) then ! Diffusive convection
    R = alpha / beta
    kd = kvmol * 0.909 * exp(4.6 * exp(-0.54 * (1.0 / R - 1.0)))
    if (R > 0.5) then ; pr = 1.85 * R - 0.85 ; else ; pr = 0.15 * R ; endif
    KT = kd ; KS = pr * kd
  endif
end subroutine dd_expected

!> Check the double diffusive regimes in four columns: salt fingers, a density ratio that is too large for fingering,
!! diffusive convection with a small density ratio, and diffusive convection with a larger density ratio.
subroutine test_double_diffusion(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real :: dT(4), dS(4) ! The decrease of temperature [degC] and salinity [ppt] downward in each column
  real :: KT, KS ! The expected diffusivities of temperature and salinity at interfaces [m2 s-1]
  real, allocatable :: kdl(:), kdi(:) ! The expected layer and interface diffusivities [m2 s-1]
  real, allocatable :: ket(:), kes(:) ! The expected extra diffusivities [m2 s-1]
  integer :: i, j, k, nz, n

  call begin(fx, c, "sd_double_diffusion", [character(len=60) :: 'BOTTOMDRAGLAW = False', 'DOUBLE_DIFFUSION = True'])
  nz = fx%GV%ke
  allocate(kdl(nz), kdi(nz+1), ket(nz+1), kes(nz+1))
  ! Column 1: alpha dT = 0.2 and beta dS = 0.16, so the ratio is 1.25 and there are salt fingers.
  ! Column 2: the ratio is 0.2/0.08 = 2.5, which is greater than the maximum ratio of 1.9, so fingering is shut off.
  ! Column 3: alpha dT = -0.1 and beta dS = -0.4, the ratio 0.25 is below 0.5 for diffusive convection.
  ! Column 4: alpha dT = -0.24 and beta dS = -0.4, the ratio 0.6 is above 0.5 for diffusive convection.
  dT = [1.0, 1.0, -0.5, -1.2] ; dS = [0.2, 0.1, -0.5, -0.5]
  call set_ts_columns(fx, c, dT, dS)
  ! The double diffusivities of temperature and salinity are also given to the buoyancy flux diagnostics.
  allocate(c%VBF%Kd_ddiff_T(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=-1.0)
  allocate(c%VBF%Kd_ddiff_S(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=-1.0)
  call run_driver(fx, c)
  do n=1,4
    i = fx%G%isc + n - 1
    call dd_expected(dT(n), dS(n), 1.9, 1.0e-4, 1.5e-6, KT, KS)
    ket(:) = 0.0 ; kes(:) = 0.0 ; ket(2:nz) = KT ; kes(2:nz) = KS
    do j=fx%G%jsc,fx%G%jec
      call check_real_array(error, c%VBF%Kd_ddiff_T(i,j,:) * fx%GV%HZ_T_to_m2_s, ket, &
                            thr=1.0e-5*max(maxval(ket), 1.0e-12), &
                            more="temperature double diffusivity for the diagnostics in column "//to_str(n))
      call check_real_array(error, c%VBF%Kd_ddiff_S(i,j,:) * fx%GV%HZ_T_to_m2_s, kes, &
                            thr=1.0e-5*max(maxval(kes), 1.0e-12), &
                            more="salinity double diffusivity for the diagnostics in column "//to_str(n))
    enddo
    ! Where salt fingers dominate, the extra diffusivity of salinity is KS - KT and the layers share KT between
    ! them; for diffusive convection, the extra diffusivity of temperature is KT - KS and the layers share KS.
    ket(:) = 0.0 ; kes(:) = 0.0
    kdl(:) = KD_ref
    if (KS > KT) then
      kes(2:nz) = KS - KT
      kdl(1) = KD_ref + 0.5 * KT ; kdl(nz) = KD_ref + 0.5 * KT ; kdl(2:nz-1) = KD_ref + KT
    elseif (KT > 0.0) then
      ket(2:nz) = KT - KS
      kdl(1) = KD_ref + 0.5 * KS ; kdl(nz) = KD_ref + 0.5 * KS ; kdl(2:nz-1) = KD_ref + KS
    endif
    kdi(1) = kdl(1) ; kdi(nz+1) = 0.0
    do k=2,nz ; kdi(k) = 0.5 * (kdl(k-1) + kdl(k)) ; enddo
    ! The temperature and salinity used are filled in vertically, which changes the ends of linear profiles
    ! by a relative 1e-7.
    do j=fx%G%jsc,fx%G%jec
      call check_real_array(error, c%Kd_lay(i,j,:) * fx%GV%HZ_T_to_m2_s, kdl, thr=1.0e-5*maxval(kdl), &
                            more="layer diffusivity in double diffusion column "//to_str(n))
      call check_real_array(error, c%Kd_int(i,j,:) * fx%GV%HZ_T_to_m2_s, kdi, thr=1.0e-5*maxval(kdi), &
                            more="interface diffusivity in double diffusion column "//to_str(n))
      call check_real_array(error, c%KdT(i,j,:) * fx%GV%HZ_T_to_m2_s, ket, thr=1.0e-5*max(maxval(ket), 1.0e-12), &
                            more="extra temperature diffusivity in double diffusion column "//to_str(n))
      call check_real_array(error, c%KdS(i,j,:) * fx%GV%HZ_T_to_m2_s, kes, thr=1.0e-5*max(maxval(kes), 1.0e-12), &
                            more="extra salinity diffusivity in double diffusion column "//to_str(n))
    enddo
  enddo
  ! Only salt fingers (column 1) and diffusive convection (columns 3 and 4) give any extra diffusivity.
  call check(error, maxval(abs(c%KdS(fx%G%isc+1,fx%G%jsc,:))) + maxval(abs(c%KdT(fx%G%isc+1,fx%G%jsc,:))) == 0.0, &
             .true., more="no extra diffusivity when the density ratio is too large for salt fingers")
  call check(error, maxval(c%KdS(fx%G%isc,fx%G%jsc,:)) > 0.0, .true., &
        more="salt fingers give extra salinity diffusivity")
  call check(error, maxval(c%KdT(fx%G%isc+2,fx%G%jsc,:)) > 0.0, .true., more="diffusive convection gives extra heat")
  deallocate(c%VBF%Kd_ddiff_T, c%VBF%Kd_ddiff_S)
  call finish(fx, c)

  ! A stable temperature gradient with unstable salinity (a negative density difference from salinity) is
  ! the other double diffusive regime that is not handled, as is a salinity that is uniform.
  call begin(fx, c, "sd_double_diffusion_off", [character(len=60) :: 'BOTTOMDRAGLAW = False', &
                                                'DOUBLE_DIFFUSION = False'])
  call set_ts_columns(fx, c, dT, dS)
  call run_driver(fx, c)
  call check_real(error, maxval(abs(c%KdT)) + maxval(abs(c%KdS)), 0.0, &
                  more="no extra diffusivities without DOUBLE_DIFFUSION", thr=0.0)
  call finish(fx, c)
end subroutine test_double_diffusion

!> The original and refactored forms of the double diffusivity, selected with DOUBLE_DIFFUSION_ANSWER_DATE, are
!! mathematically equivalent, including where the density ratio is more than the maximum for salt fingers.
subroutine test_double_diffusion_dates(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real, allocatable :: kdl_old(:,:,:), kes_old(:,:,:), ket_old(:,:,:) ! Results of the original expressions
  real :: dT(4), dS(4) ! The decrease of temperature [degC] and salinity [ppt] downward in each column
  integer :: n, i, j

  dT = [1.0, 1.0, -0.5, -1.2] ; dS = [0.2, 0.1, -0.5, -0.5]
  call begin(fx, c, "sd_dd_old", [character(len=60) :: 'BOTTOMDRAGLAW = False', 'DOUBLE_DIFFUSION = True', &
                                  'DOUBLE_DIFFUSION_ANSWER_DATE = 20261231'])
  call set_ts_columns(fx, c, dT, dS)
  call run_driver(fx, c)
  allocate(kdl_old, mold=c%Kd_lay) ; allocate(kes_old, mold=c%KdS) ; allocate(ket_old, mold=c%KdT)
  kdl_old(:,:,:) = c%Kd_lay(:,:,:) ; kes_old(:,:,:) = c%KdS(:,:,:) ; ket_old(:,:,:) = c%KdT(:,:,:)
  call finish(fx, c)

  call begin(fx, c, "sd_dd_new", [character(len=60) :: 'BOTTOMDRAGLAW = False', 'DOUBLE_DIFFUSION = True', &
                                  'DOUBLE_DIFFUSION_ANSWER_DATE = 20270101'])
  call set_ts_columns(fx, c, dT, dS)
  call run_driver(fx, c)
  do n=1,4
    i = fx%G%isc + n - 1 ; j = fx%G%jsc
    call check_real_array(error, c%Kd_lay(i,j,:) * fx%GV%HZ_T_to_m2_s, kdl_old(i,j,:) * fx%GV%HZ_T_to_m2_s, &
                          thr=1.0e-12*maxval(abs(kdl_old(i,j,:)*fx%GV%HZ_T_to_m2_s)), &
                          more="layer diffusivity with the refactored expressions in column "//to_str(n))
    call check_real_array(error, c%KdS(i,j,:) * fx%GV%HZ_T_to_m2_s, kes_old(i,j,:) * fx%GV%HZ_T_to_m2_s, &
                          thr=1.0e-12*1.0e-4, more="extra salinity diffusivity with the refactored expressions in "// &
                          "column "//to_str(n))
    call check_real_array(error, c%KdT(i,j,:) * fx%GV%HZ_T_to_m2_s, ket_old(i,j,:) * fx%GV%HZ_T_to_m2_s, &
                          thr=1.0e-12*1.0e-4, &
                                more="extra temperature diffusivity with the refactored expressions in "// &
                          "column "//to_str(n))
  enddo
  call check(error, maxval(c%KdS) > 0.0, .true., more="the comparison includes salt fingers")
  call finish(fx, c)

  ! A density ratio above the maximum shuts off salt fingers in the refactored expressions, too.
  call begin(fx, c, "sd_dd_max", [character(len=60) :: 'BOTTOMDRAGLAW = False', 'DOUBLE_DIFFUSION = True', &
                                  'DOUBLE_DIFFUSION_ANSWER_DATE = 20270101'])
  call set_ts_columns(fx, c, [1.0, 1.0, 1.0, 1.0], [0.1, 0.1, 0.1, 0.1])
  call run_driver(fx, c)
  call check_real(error, maxval(abs(c%KdS)) + maxval(abs(c%KdT)), 0.0, thr=0.0, &
                  more="no salt fingers when the density ratio exceeds the maximum")
  call finish(fx, c)
end subroutine test_double_diffusion_dates

!> The diffusivity from bottom drag mixing in a column with uniform layers, found by distributing the
!! energy input over the layers from the bottom up, as described in the documentation of the routine.
!! Layer nz is not mixed, the energy decays exponentially with the Coriolis parameter and the
!! friction velocity, and each layer takes the energy that gives a diffusivity of maxTKE ttk at most.
!! The energy decays as exp(-2 I2decay z), with I2decay = f / ustar, or 1 / (2 BBL_MIXING_MAX_DECAY) if that is
!! larger and the maximum decay scale is given as its inverse, imax_decay.
subroutine bbl_reference(nz, h, f, ustar, E_eff, ttk, cap, Kbg, Kd_lay, imax_decay)
  integer, intent(in)  :: nz       !< The number of layers
  real,    intent(in)  :: h        !< The thickness of the layers [m]
  real,    intent(in)  :: f        !< The Coriolis parameter [s-1]
  real,    intent(in)  :: ustar    !< The friction velocity in the bottom boundary layer [m s-1]
  real,    intent(in)  :: E_eff    !< The energy flux available for mixing, BBL_EFFIC times the loss [m3 s-3]
  real,    intent(in)  :: ttk(:)   !< The conversion from TKE to diffusivity in each layer [m2 s-1 m-3 s3 = s2 m-1]
  real,    intent(in)  :: cap(:)   !< The maximum TKE that each layer can use [m3 s-3]
  real,    intent(in)  :: Kbg      !< The background diffusivity of the layers [m2 s-1]
  real,    intent(out) :: Kd_lay(:) !< The resulting diffusivity of each layer [m2 s-1]
  real,  optional, intent(in) :: imax_decay !< The inverse of BBL_MIXING_MAX_DECAY, 0 by default [m-1]
  real :: I2decay ! The inverse of twice the decay scale of the energy [m-1]

  I2decay = 0.0
  if (ustar > 0.0) I2decay = f / ustar
  if (present(imax_decay)) I2decay = max(I2decay, 0.5 * imax_decay)
  call bbl_reference_h(nz, spread(h, 1, nz), I2decay, E_eff, ttk, cap, Kbg, Kd_lay)
end subroutine bbl_reference

!> The diffusivity from bottom drag mixing in a column of layers of any thickness, with the energy taking the maximum
!! of the background and its own diffusivity in each layer (BBL_MIXING_AS_MAX true): the energy decays by
!! exp(-I2decay h) across the bottom layer and by exp(-I2decay (h(k) + h(k+1))) between the centers of layers k+1 and
!! k, and layer k takes the energy that gives a diffusivity of cap(k) ttk(k) at most.
subroutine bbl_reference_h(nz, h, I2decay, E_eff, ttk, cap, Kbg, Kd_lay)
  integer, intent(in)  :: nz       !< The number of layers
  real,    intent(in)  :: h(:)     !< The thickness of the layers [m]
  real,    intent(in)  :: I2decay  !< The inverse of twice the decay scale of the energy [m-1]
  real,    intent(in)  :: E_eff    !< The energy flux available for mixing, BBL_EFFIC times the loss [m3 s-3]
  real,    intent(in)  :: ttk(:)   !< The conversion from TKE to diffusivity in each layer [m2 s-1 m-3 s3 = s2 m-1]
  real,    intent(in)  :: cap(:)   !< The maximum TKE that each layer can use [m3 s-3]
  real,    intent(in)  :: Kbg      !< The background diffusivity of the layers [m2 s-1]
  real,    intent(out) :: Kd_lay(:) !< The resulting diffusivity of each layer [m2 s-1]
  real :: tke, to_layer ! The remaining energy and the energy used in a layer [m3 s-3]
  integer :: k

  Kd_lay(:) = Kbg
  tke = E_eff * exp(-I2decay * h(nz))
  do k=nz-1,2,-1
    tke = tke * exp(-I2decay * (h(k) + h(k+1)))
    to_layer = min(tke, cap(k))
    if (to_layer > 0.0) then
      tke = tke - to_layer
      Kd_lay(k) = max(Kbg, to_layer * ttk(k))
    endif
    if (tke <= 0.0) exit
  enddo
end subroutine bbl_reference_h

!> The interface diffusivities from layer diffusivities that have a background, with each layer's increment
!! shared between the interfaces that bound it, but only for the layers 2 to nz-1.
subroutine bbl_interfaces(nz, Kbg, Kd_lay, Kd_int)
  integer, intent(in)  :: nz        !< The number of layers
  real,    intent(in)  :: Kbg       !< The background diffusivity [m2 s-1]
  real,    intent(in)  :: Kd_lay(:) !< The layer diffusivities [m2 s-1]
  real,    intent(out) :: Kd_int(:) !< The interface diffusivities [m2 s-1]
  integer :: k

  Kd_int(:) = Kbg ; Kd_int(nz+1) = 0.0
  do k=2,nz-1
    Kd_int(k) = Kd_int(k) + 0.5 * (Kd_lay(k) - Kbg)
    Kd_int(k+1) = Kd_int(k+1) + 0.5 * (Kd_lay(k) - Kbg)
  enddo
end subroutine bbl_interfaces

!> The energy that each layer can use for mixing, and the conversion from energy to diffusivity, for the
!! layered formulation of the energetics, in a column of uniform layers with uniform stratification N2 [s-2].
!! The entrainment limit of a layer is the thickness that it can entrain from above or below, so it
!! is 0, h, 3h, h, 0 in the five layers of the tests, and maxTKE = N2 dz (dz + 2 maxEnt) maxEnt / dt, where the
!! factor 2 is from the ratio of the coordinate density differences of adjacent interfaces being 1.
subroutine layered_limits(nz, N2, dt, ttk, cap)
  integer, intent(in)  :: nz     !< The number of layers
  real,    intent(in)  :: N2     !< The squared buoyancy frequency [s-2]
  real,    intent(in)  :: dt     !< The time step [s]
  real,    intent(out) :: ttk(:) !< The conversion from TKE to diffusivity in each layer [m-1 s2... m2 s-1 per m3 s-3]
  real,    intent(out) :: cap(:) !< The maximum TKE that each layer can use [m3 s-3]
  real :: maxEnt(nz) ! The maximum entrainment from below in each layer, in units of layer thickness [nondim]
  real :: htot ! The total thickness above or below, in layer thicknesses [nondim]
  integer :: k

  maxEnt(1) = 0.0 ; htot = 1.0
  do k=2,nz-1 ; maxEnt(k) = maxEnt(k-1) + htot ; htot = htot + 1.0 ; enddo
  maxEnt(nz) = 0.0 ; htot = 1.0
  do k=nz-1,2,-1 ; maxEnt(k) = min(maxEnt(k), maxEnt(k+1) + htot) ; htot = htot + 1.0 ; enddo
  do k=1,nz
    ttk(k) = 1.0 / (dz_m * (N2 + omega_s**2))
    cap(k) = N2 * dz_m * (dz_m + 2.0 * maxEnt(k) * dz_m) * (maxEnt(k) * dz_m) / dt
  enddo
end subroutine layered_limits

!> Bottom drag mixing with the energetics of layers: the energy of the bottom drag goes into the layer
!! above the bottom layer, up to the energy that is needed to entrain, and then to the layers above.
subroutine test_bbl_layered(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real, allocatable :: ttk(:), cap(:), kdl(:), kdi(:) ! Expected conversions, limits and diffusivities
  real :: E_eff, ustar ! The energy for mixing [m3 s-3] and the friction velocity [m s-1]
  real :: kd_small ! The diffusivity in the layer above the bottom for a small energy flux [m2 s-1]
  integer :: nz, n

  call begin(fx, c, "sd_bbl_layered", [character(len=60) :: 'BBL_MIXING_MAX_DECAY = 0.0'])
  nz = fx%GV%ke
  allocate(ttk(nz), cap(nz), kdl(nz), kdi(nz+1))
  call set_stratified(fx, c, N2_ref)
  call layered_limits(nz, N2_ref, dt_s, ttk, cap)
  ustar = 0.5
  do n=1,3
    ! A small energy flux that is all used in the first layer, one that fills it and spills into the next layer,
    ! and one that fills the first two layers.
    select case (n)
      case (1) ; E_eff = 1.0e-7
      case (2) ; E_eff = 1.5 * cap(nz-1)
      case default ; E_eff = cap(nz-1) + cap(nz-2) * 1.2
    end select
    call set_bbl_forcing(fx, c, ustar, E_eff / effic)
    call run_driver(fx, c)
    call bbl_reference(nz, dz_m, f_cor_mks, ustar, E_eff, ttk, cap, KD_ref, kdl)
    call bbl_interfaces(nz, KD_ref, kdl, kdi)
    call check_columns(error, fx, c%Kd_lay, fx%GV%HZ_T_to_m2_s, kdl, "layer diffusivity from bottom drag, case "// &
                       to_str(n), 1.0e-9)
    call check_columns(error, fx, c%Kd_int, fx%GV%HZ_T_to_m2_s, kdi, "interface diffusivity from bottom drag, case "// &
                       to_str(n), 1.0e-9)
    if (n == 1) then
      kd_small = c%Kd_lay(fx%G%isc,fx%G%jsc,nz-1) * fx%GV%HZ_T_to_m2_s
      ! Only the layer above the bottom layer is mixed when the energy is small, and no layer above it.
      call check(error, abs(c%Kd_lay(fx%G%isc,fx%G%jsc,nz) * fx%GV%HZ_T_to_m2_s - KD_ref) < 1.0e-15, .true., &
                 more="the bottom layer itself is not mixed by bottom drag")
      call check(error, maxval(abs(c%Kd_lay(fx%G%isc,fx%G%jsc,1:nz-2) * fx%GV%HZ_T_to_m2_s - KD_ref)) < 1.0e-15, &
                 .true., more="small bottom drag mixing is confined to the layer above the bottom layer")
      call check(error, kd_small > 2.0 * KD_ref, .true., more="the bottom drag mixing is larger than the background")
    endif
  enddo
  ! The diffusivity grows with the energy from the bottom drag.
  call set_bbl_forcing(fx, c, ustar, 2.0e-7 / effic)
  call run_driver(fx, c)
  call check_real(error, c%Kd_lay(fx%G%isc,fx%G%jsc,nz-1) * fx%GV%HZ_T_to_m2_s, 2.0 * kd_small, rel=.true., &
                  thr=1.0e-9, more="doubling the energy doubles the bottom drag diffusivity")
  call finish(fx, c)
end subroutine test_bbl_layered

!> Bottom drag mixing with the simple estimate of the diffusivity from the energy, for which the energy that
!! a layer can use gives exactly a diffusivity of KD_MAX.
subroutine test_bbl_simple(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real, allocatable :: ttk(:), cap(:), kdl(:), kdi(:) ! Expected conversions, limits and diffusivities
  real :: E_eff, ustar, kmax ! The energy for mixing [m3 s-3], the friction velocity [m s-1] and KD_MAX [m2 s-1]
  integer :: nz, n, k

  kmax = 1.0e-2
  call begin(fx, c, "sd_bbl_simple", [character(len=60) :: 'BBL_MIXING_MAX_DECAY = 0.0', 'SIMPLE_TKE_TO_KD = True', &
                                      'KD_MAX = 1.0e-2'])
  nz = fx%GV%ke
  allocate(ttk(nz), cap(nz), kdl(nz), kdi(nz+1))
  call set_stratified(fx, c, N2_ref)
  do k=1,nz
    ttk(k) = 1.0 / (dz_m * (N2_ref + omega_s**2))
    cap(k) = dz_m * (N2_ref + omega_s**2) * kmax
  enddo
  ustar = 0.5
  do n=1,3
    select case (n)
      case (1) ; E_eff = 0.4 * cap(nz-1)
      case (2) ; E_eff = 2.5 * cap(nz-1)
      case default ; E_eff = 20.0 * cap(nz-1)
    end select
    call set_bbl_forcing(fx, c, ustar, E_eff / effic)
    call run_driver(fx, c)
    call bbl_reference(nz, dz_m, f_cor_mks, ustar, E_eff, ttk, cap, KD_ref, kdl)
    call bbl_interfaces(nz, KD_ref, kdl, kdi)
    call check_columns(error, fx, c%Kd_lay, fx%GV%HZ_T_to_m2_s, kdl, &
          "layer diffusivity with simple TKE to Kd, case "// &
                       to_str(n), 1.0e-5)
    call check_columns(error, fx, c%Kd_int, fx%GV%HZ_T_to_m2_s, kdi, "interface diffusivity with simple TKE to Kd, "// &
                       "case "//to_str(n), 1.0e-5)
    ! No layer is mixed beyond KD_MAX, so the diffusivity is bounded by it.
    call check(error, maxval(c%Kd_lay) * fx%GV%HZ_T_to_m2_s <= kmax * (1.0 + 1.0e-9), .true., &
               more="the bottom drag diffusivity is limited by KD_MAX, case "//to_str(n))
  enddo
  ! With a large energy flux, the layers above the bottom layer are filled to KD_MAX.
  call check_real(error, c%Kd_lay(fx%G%isc,fx%G%jsc,nz-1) * fx%GV%HZ_T_to_m2_s, kmax, rel=.true., thr=1.0e-9, &
                  more="a layer that is filled by bottom drag mixing has a diffusivity of KD_MAX")
  call finish(fx, c)
end subroutine test_bbl_simple

!> When the bottom drag diffusivity is added to the other diffusivities (BBL_MIXING_AS_MAX false), it is
!! the sum of the background and the diffusivity of the energy, if the energy does not fill the layer.
subroutine test_bbl_add(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real :: E_eff, ustar, ttk, kmax, ex ! Energy [m3 s-3], friction velocity [m s-1], conversion, KD_MAX and expected Kd
  real :: cap ! The energy that a layer can use [m3 s-3]
  integer :: nz, k

  kmax = 1.0e-2
  ttk = 1.0 / (dz_m * (N2_ref + omega_s**2))
  cap = dz_m * (N2_ref + omega_s**2) * kmax
  ustar = 1000.0
  call begin(fx, c, "sd_bbl_add", [character(len=60) :: 'BBL_MIXING_MAX_DECAY = 0.0', 'SIMPLE_TKE_TO_KD = True', &
                                   'KD_MAX = 1.0e-2', 'BBL_MIXING_AS_MAX = False'])
  nz = fx%GV%ke
  call set_stratified(fx, c, N2_ref)
  E_eff = 0.3 * cap
  call set_bbl_forcing(fx, c, ustar, E_eff / effic)
  call run_driver(fx, c)
  ex = KD_ref + E_eff * ttk * exp(-(f_cor_mks / ustar) * dz_m) * exp(-(f_cor_mks / ustar) * 2.0 * dz_m)
  call check_real(error, c%Kd_lay(fx%G%isc,fx%G%jsc,nz-1) * fx%GV%HZ_T_to_m2_s, ex, rel=.true., thr=1.0e-5, &
                  more="the bottom drag diffusivity is added to the background diffusivity")
  do k=1,nz-2
    call check_real(error, c%Kd_lay(fx%G%isc,fx%G%jsc,k) * fx%GV%HZ_T_to_m2_s, KD_ref, rel=.true., thr=1.0e-12, &
                    more="no bottom drag mixing in layer "//to_str(k))
  enddo
  ! An energy that is just below what the layer can still use is all added, too.
  E_eff = 0.9 * cap
  call set_bbl_forcing(fx, c, ustar, E_eff / effic)
  call run_driver(fx, c)
  ex = KD_ref + E_eff * ttk * exp(-(f_cor_mks / ustar) * dz_m) * exp(-(f_cor_mks / ustar) * 2.0 * dz_m)
  call check(error, ex < kmax, .true., more="the energy of the second case does not fill the layer")
  call check_real(error, c%Kd_lay(fx%G%isc,fx%G%jsc,nz-1) * fx%GV%HZ_T_to_m2_s, ex, rel=.true., thr=1.0e-5, &
                  more="an energy just below the limit of the layer is all added to the background diffusivity")
  ! With a lot of energy, the increment of each layer is limited by KD_MAX.  The diffusivity of a layer that the
  ! energy fills is only bounded here, as #301 makes it much less than KD_MAX; the values that it should
  ! have are checked by test_bbl_add_full, in a program that fails until that is fixed.
  call set_bbl_forcing(fx, c, ustar, 50.0 * cap / effic)
  call run_driver(fx, c)
  do k=2,nz-1
    call check(error, (c%Kd_lay(fx%G%isc,fx%G%jsc,k) * fx%GV%HZ_T_to_m2_s - KD_ref) <= kmax * (1.0 + 1.0e-9), .true., &
               more="the increment of the bottom drag diffusivity is at most KD_MAX in layer "//to_str(k))
  enddo
  call check(error, c%Kd_lay(fx%G%isc,fx%G%jsc,nz-1) * fx%GV%HZ_T_to_m2_s > 2.0 * KD_ref, .true., &
             more="a large energy gives a large bottom drag diffusivity")
  call finish(fx, c)

  ! If the background diffusivity is already more than KD_MAX, no bottom drag diffusivity is added.
  call begin(fx, c, "sd_bbl_add_none", [character(len=60) :: 'BBL_MIXING_MAX_DECAY = 0.0', 'SIMPLE_TKE_TO_KD = True', &
                                        'KD = 2.0e-3', 'KD_MAX = 1.0e-3', 'BBL_MIXING_AS_MAX = False'])
  call set_stratified(fx, c, N2_ref)
  call set_bbl_forcing(fx, c, ustar, 50.0 * cap / effic)
  call run_driver(fx, c)
  call check_real(error, maxval(abs(c%Kd_lay(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:) * fx%GV%HZ_T_to_m2_s - 2.0e-3)), &
                  0.0, thr=1.0e-15, more="no bottom drag mixing where the background diffusivity is at the limit")
  call finish(fx, c)
end subroutine test_bbl_add

!> The older answers use the energy loss divided by the square root of the drag coefficient, and the
!! tidal dissipation at the bottom adds to the energy that is available in the same way as the mean kinetic energy.
subroutine test_bbl_dates(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real, allocatable :: kd_ref_run(:,:,:) ! The layer diffusivities of the reference run [H Z T-1 ~> m2 s-1]
  real :: E, ustar, rho0 ! The energy loss [m3 s-3], the friction velocity [m s-1] and the density [kg m-3]
  integer :: nz

  E = 4.0e-7 / effic ; ustar = 0.5
  call begin(fx, c, "sd_bbl_date_new", [character(len=60) :: 'BBL_MIXING_MAX_DECAY = 0.0'])
  nz = fx%GV%ke
  call set_stratified(fx, c, N2_ref)
  call set_bbl_forcing(fx, c, ustar, E)
  call run_driver(fx, c)
  kd_ref_run = c%Kd_lay
  call check(error, c%Kd_lay(fx%G%isc,fx%G%jsc,nz-1) * fx%GV%HZ_T_to_m2_s > 2.0 * KD_ref, .true., &
             more="the reference run has bottom drag mixing")
  call finish(fx, c)

  ! With the old date, the mean kinetic energy loss is not used, but the one divided by sqrt(CDRAG) is.
  call begin(fx, c, "sd_bbl_date_old", [character(len=60) :: 'BBL_MIXING_MAX_DECAY = 0.0', &
                                        'DRAG_DIFFUSIVITY_ANSWER_DATE = 20250301'])
  call set_stratified(fx, c, N2_ref)
  call set_bbl_forcing(fx, c, ustar, E)
  c%visc%BBL_meanKE_loss(:,:) = -1.0
  call run_driver(fx, c)
  call check_real(error, maxval(abs(c%Kd_lay - kd_ref_run)) * fx%GV%HZ_T_to_m2_s, 0.0, &
                  thr=1.0e-11 * maxval(kd_ref_run) * fx%GV%HZ_T_to_m2_s, &
                  more="the older expressions give the same diffusivity from the loss divided by sqrt(CDRAG)")
  call finish(fx, c)

  ! Half of the energy from the mean flow and the other half from tidal dissipation, which is in W m-2.
  call begin(fx, c, "sd_bbl_tidal", [character(len=60) :: 'BBL_MIXING_MAX_DECAY = 0.0'])
  call set_stratified(fx, c, N2_ref)
  call set_bbl_forcing(fx, c, ustar, 0.5 * E)
  rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  allocate(c%fluxes%BBL_tidal_dis(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  c%fluxes%BBL_tidal_dis(:,:) = (0.5 * E * rho0) * (fx%US%W_m2_to_RZ3_T3 * fx%US%Z_to_L**2)
  call run_driver(fx, c)
  call check_real(error, maxval(abs(c%Kd_lay - kd_ref_run)) * fx%GV%HZ_T_to_m2_s, 0.0, &
                  thr=1.0e-10 * maxval(kd_ref_run) * fx%GV%HZ_T_to_m2_s, &
                  more="tidal dissipation at the bottom acts like the same energy from the mean flow")
  deallocate(c%fluxes%BBL_tidal_dis)
  call finish(fx, c)
end subroutine test_bbl_dates

!> The energy that Rayleigh drag against the sides of the layers takes from the flow, 0.5 BBL_EFFIC IareaT
!! sum(areaCu Ray u2 + areaCv Ray v2), mixes every layer from the second to the next to last, even
!! with no energy from the bottom boundary layer.
subroutine test_bbl_rayleigh(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real :: Uf, Vf, Ray, E_ray, ttk, kd_exp ! Face velocities [m s-1], the drag velocity [m s-1], and expected values
  real :: kmax ! KD_MAX [m2 s-1]
  integer :: nz, k

  Uf = 0.1 ; Vf = 0.05 ; Ray = 1.0e-4 ; kmax = 1.0
  call begin(fx, c, "sd_bbl_rayleigh", [character(len=60) :: 'BBL_MIXING_MAX_DECAY = 0.0', &
                                        'SIMPLE_TKE_TO_KD = True', 'KD_MAX = 1.0'])
  nz = fx%GV%ke
  call set_stratified(fx, c, N2_ref)
  allocate(c%visc%Ray_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), &
        c%visc%Ray_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz))
  c%visc%Ray_u(:,:,:) = Ray * (fx%GV%m_to_H * fx%US%T_to_s) ; c%visc%Ray_v(:,:,:) = c%visc%Ray_u(1,1,1)
  c%u(:,:,:) = Uf * fx%US%m_s_to_L_T ; c%v(:,:,:) = Vf * fx%US%m_s_to_L_T
  call run_driver(fx, c)
  ! The energy is taken from the interior cell with all four faces, so the sum is the area-weighted one.
  E_ray = effic * Ray * face_weighted_u2(fx, fx%G%isc+1, fx%G%jsc+1, Uf, Vf)
  ttk = 1.0 / (dz_m * (N2_ref + omega_s**2))
  kd_exp = max(KD_ref, E_ray * ttk)
  call check(error, kd_exp > 2.0 * KD_ref, .true., more="the Rayleigh drag mixing of the test exceeds the background")
  do k=2,nz-1
    call check_real(error, c%Kd_lay(fx%G%isc+1,fx%G%jsc+1,k) * fx%GV%HZ_T_to_m2_s, kd_exp, rel=.true., thr=1.0e-5, &
                    more="Rayleigh drag diffusivity in layer "//to_str(k))
  enddo
  call check_real(error, c%Kd_lay(fx%G%isc+1,fx%G%jsc+1,1) * fx%GV%HZ_T_to_m2_s, KD_ref, rel=.true., thr=1.0e-12, &
                  more="the top layer is not mixed by Rayleigh drag")
  call check_real(error, c%Kd_lay(fx%G%isc+1,fx%G%jsc+1,nz) * fx%GV%HZ_T_to_m2_s, KD_ref, rel=.true., thr=1.0e-12, &
                  more="the bottom layer is not mixed by Rayleigh drag")
  ! With no velocity there is no Rayleigh drag energy and no mixing.
  c%u(:,:,:) = 0.0 ; c%v(:,:,:) = 0.0
  call run_driver(fx, c)
  call check_real(error, maxval(abs(c%Kd_lay(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:) * fx%GV%HZ_T_to_m2_s - KD_ref)), &
                  0.0, thr=1.0e-15, more="no mixing without velocity")
  deallocate(c%visc%Ray_u, c%visc%Ray_v)
  call finish(fx, c)
end subroutine test_bbl_rayleigh

!> Land points are not mixed by the bottom drag, even if there is a friction velocity there, while the points
!! next to them have the bottom drag mixing of a column of the same state.
subroutine test_bbl_land(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real, allocatable :: ttk(:), cap(:), kdl(:) ! Expected conversions, limits and diffusivities
  real :: ustar, E_eff, mask_save ! The friction velocity [m s-1], the energy [m3 s-3] and the saved mask value
  integer :: nz, il, jl

  call begin(fx, c, "sd_bbl_land", [character(len=60) :: 'BBL_MIXING_MAX_DECAY = 0.0'])
  il = fx%G%isc + 1 ; jl = fx%G%jsc
  nz = fx%GV%ke
  allocate(ttk(nz), cap(nz), kdl(nz))
  call set_stratified(fx, c, N2_ref)
  call layered_limits(nz, N2_ref, dt_s, ttk, cap)
  ustar = 0.5 ; E_eff = 1.0e-7
  call set_bbl_forcing(fx, c, ustar, E_eff / effic)
  mask_save = fx%G%mask2dT(il,jl)
  fx%G%mask2dT(il,jl) = 0.0
  call run_driver(fx, c)
  fx%G%mask2dT(il,jl) = mask_save
  call bbl_reference(nz, dz_m, f_cor_mks, ustar, E_eff, ttk, cap, KD_ref, kdl)
  call check_real_array(error, c%Kd_lay(il,jl,:) * fx%GV%HZ_T_to_m2_s, spread(KD_ref, 1, nz), thr=1.0e-15, &
                        more="the land column has only the background diffusivity")
  call check_real_array(error, c%Kd_lay(il-1,jl,:) * fx%GV%HZ_T_to_m2_s, kdl, thr=1.0e-9*maxval(kdl), &
                        more="the neighboring column has bottom drag mixing")
  call check_real_array(error, c%Kd_lay(il+1,jl,:) * fx%GV%HZ_T_to_m2_s, kdl, thr=1.0e-9*maxval(kdl), &
                        more="the other neighboring column has bottom drag mixing")
  call finish(fx, c)
end subroutine test_bbl_land

!> The Law of the Wall diffusivity at the interface K for an unconstrained energy flux, in a column of
!! uniform layers: kappa ustar^2 z (D - z) / (ustar D + f z (D - z)), where z is the distance
!! to the bottom, D is the depth of the water column and D - z is the distance from the surface.
real function lotw_kd(nz, K, ustar, f, vonkar)
  integer, intent(in) :: nz     !< The number of layers
  integer, intent(in) :: K      !< The index of the interface
  real,    intent(in) :: ustar  !< The friction velocity [m s-1]
  real,    intent(in) :: f      !< The Coriolis parameter [s-1]
  real,    intent(in) :: vonkar !< The von Karman constant [nondim]
  real :: z, D, Dz ! The height above the bottom [m], the total depth [m] and the depth of the interface [m]

  D = real(nz) * dz_m ; z = real(nz - K + 1) * dz_m ; Dz = D - z
  lotw_kd = (vonkar * ustar**2) * (z * Dz) / (ustar * D + f * (z * Dz))
end function lotw_kd

!> The bottom boundary layer diffusivity from the law of the wall: it is limited by the energy that the bottom
!! drag supplies, so that Kd N2 dz = the energy flux that remains at the interface, and it is the
!! law of the wall profile if there is enough energy.
subroutine test_lotw(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real :: ustar, E_eff, kw ! The friction velocity [m s-1], the energy for mixing [m3 s-3] and a diffusivity [m2 s-1]
  real, allocatable :: kdl(:), kdi(:), kwall(:) ! Expected diffusivities [m2 s-1]
  real, allocatable :: save_lay(:,:,:), save_int(:,:,:) ! The results of the first parameters
  real :: edecay ! The decay of energy over a layer [nondim]
  integer :: nz, k, n

  ustar = 0.01
  call begin(fx, c, "sd_lotw", [character(len=60) :: 'USE_LOTW_BBL_DIFFUSIVITY = True', 'KD_MAX = 0.1', &
                                'BBL_MIXING_MAX_DECAY = 0.0'])
  nz = fx%GV%ke
  allocate(kdl(nz), kdi(nz+1), kwall(nz+1))
  call set_stratified(fx, c, N2_ref)
  do n=1,2
    ! The first case has so little energy that the bottom interface uses all of it, and the second has so much
    ! that every interface has the unconstrained law of the wall diffusivity.
    if (n == 1) then ; E_eff = 1.0e-6 ; else ; E_eff = 1.0 ; endif
    call set_bbl_forcing(fx, c, ustar, E_eff / effic)
    call run_driver(fx, c)
    edecay = exp(-(f_cor_mks / ustar) * dz_m)
    kwall(:) = 0.0
    if (n == 1) then
      ! All of the energy that is left after the decay across the bottom layer is used by the bottom interface,
      ! kw dz N2 = E_eff exp(-f dz/ustar), because the interface N2 is the near-bottom N2 of the uniform profile.
      kwall(nz) = E_eff * edecay / (dz_m * max(N2_ref, omega_s**2))
      ! The unconstrained diffusivity would be much larger.
      call check(error, lotw_kd(nz, nz, ustar, f_cor_mks, 0.41) > 10.0 * kwall(nz), .true., &
                 more="the energy limits the diffusivity at the bottom interface in the first case")
    else
      do k=nz,2,-1
        kwall(k) = lotw_kd(nz, k, ustar, f_cor_mks, 0.41)
      enddo
      call check(error, E_eff * edecay**(nz) > 10.0 * kwall(2) * dz_m * N2_ref, .true., &
                 more="the energy does not limit the diffusivity in the second case")
    endif
    ! The interface diffusivities are the background plus the wall diffusivity, and the layers get the average
    ! of the interfaces at their top and bottom, but not the top layer.
    kdi(:) = KD_ref ; kdi(nz+1) = 0.0
    do k=2,nz ; kdi(k) = KD_ref + kwall(k) ; enddo
    kdl(:) = KD_ref
    do k=2,nz-1 ; kdl(k) = KD_ref + 0.5 * (kwall(k) + kwall(k+1)) ; enddo
    kdl(nz) = KD_ref + 0.5 * kwall(nz)
    call check_columns(error, fx, c%Kd_int, fx%GV%HZ_T_to_m2_s, kdi, &
          "interface diffusivity of the law of the wall, "// &
                       "case "//to_str(n), 2.0e-6)
    call check_columns(error, fx, c%Kd_lay, fx%GV%HZ_T_to_m2_s, kdl, "layer diffusivity of the law of the wall, "// &
                       "case "//to_str(n), 2.0e-6)
    if (n == 2) then
      allocate(save_lay, mold=c%Kd_lay) ; allocate(save_int, mold=c%Kd_int)
      save_lay(:,:,:) = c%Kd_lay(:,:,:) ; save_int(:,:,:) = c%Kd_int(:,:,:)
      kw = c%Kd_int(fx%G%isc,fx%G%jsc,nz) * fx%GV%HZ_T_to_m2_s - KD_ref
      call check(error, kw > 0.0, .true., more="the wall diffusivity is positive")
    endif
  enddo
  call finish(fx, c)

  ! The earlier expressions for the law of the wall give the same result to the accuracy of the distance
  ! from the surface that they omit.
  call begin(fx, c, "sd_lotw_old", [character(len=60) :: 'USE_LOTW_BBL_DIFFUSIVITY = True', 'KD_MAX = 0.1', &
                                    'BBL_MIXING_MAX_DECAY = 0.0', 'LOTW_BBL_ANSWER_DATE = 20240101'])
  call set_stratified(fx, c, N2_ref)
  call set_bbl_forcing(fx, c, ustar, 1.0 / effic)
  call run_driver(fx, c)
  call check_real(error, maxval(abs(c%Kd_int - save_int)) * fx%GV%HZ_T_to_m2_s, 0.0, &
                  thr=1.0e-6 * maxval(abs(save_int)) * fx%GV%HZ_T_to_m2_s, &
                  more="the older law of the wall expressions give the same interface diffusivity")
  call check_real(error, maxval(abs(c%Kd_lay - save_lay)) * fx%GV%HZ_T_to_m2_s, 0.0, &
                  thr=1.0e-6 * maxval(abs(save_lay)) * fx%GV%HZ_T_to_m2_s, &
                  more="the older law of the wall expressions give the same layer diffusivity")
  call finish(fx, c)
end subroutine test_lotw

!> The energy from Rayleigh drag is added at every interface in the law of the wall mixing, and each interface
!! uses all of it if it is small, so that Kd N2 dz = the energy input decayed over the layer.
subroutine test_lotw_rayleigh(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real :: Uf, Vf, Ray, ustar, E_ray, kw ! Velocities [m s-1], the drag velocity [m s-1], and expected values
  integer :: nz, k

  Uf = 0.1 ; Vf = 0.05 ; Ray = 1.0e-4 ; ustar = 0.01
  call begin(fx, c, "sd_lotw_rayleigh", [character(len=60) :: 'USE_LOTW_BBL_DIFFUSIVITY = True', 'KD_MAX = 0.1', &
                                         'BBL_MIXING_MAX_DECAY = 0.0'])
  nz = fx%GV%ke
  call set_stratified(fx, c, N2_ref)
  allocate(c%visc%Ray_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), &
        c%visc%Ray_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz))
  c%visc%Ray_u(:,:,:) = Ray * (fx%GV%m_to_H * fx%US%T_to_s) ; c%visc%Ray_v(:,:,:) = c%visc%Ray_u(1,1,1)
  c%u(:,:,:) = Uf * fx%US%m_s_to_L_T ; c%v(:,:,:) = Vf * fx%US%m_s_to_L_T
  call set_bbl_forcing(fx, c, ustar, 0.0)
  call run_driver(fx, c)
  E_ray = effic * Ray * face_weighted_u2(fx, fx%G%isc+1, fx%G%jsc+1, Uf, Vf)
  ! All of the energy that Rayleigh drag adds in a layer is used at the interface at its top, after the decay across
  ! the layer, because that is far less than the energy needed for the law of the wall diffusivity.
  kw = E_ray * exp(-(f_cor_mks / ustar) * dz_m) / (dz_m * N2_ref)
  do k=2,nz
    call check_real(error, c%Kd_int(fx%G%isc+1,fx%G%jsc+1,k) * fx%GV%HZ_T_to_m2_s, KD_ref + kw, rel=.true., &
          thr=1.0e-5, &
                    more="Rayleigh drag diffusivity at interface "//to_str(k))
  enddo
  call check(error, kw > KD_ref, .true., more="the Rayleigh drag diffusivity exceeds the background in the test")
  deallocate(c%visc%Ray_u, c%visc%Ray_v)
  call finish(fx, c)
end subroutine test_lotw_rayleigh

!> The turbulence that is radiated from the base of a surface mixed layer of no thickness mixes the top layer, with
!! a diffusivity that is the energy flux, mstar ML_RAD_COEFF ustar^3, times the conversion to diffusivity.
subroutine test_ml_rad(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real :: ustar, flux, ttk, kmlr ! The friction velocity [m s-1], the energy flux [m3 s-3] and conversion and Kd
  integer :: nz, n

  ustar = 0.01
  do n=1,2
    call begin(fx, c, "sd_ml_rad"//to_str(n), ([character(len=60) :: 'BOTTOMDRAGLAW = False', 'ML_RADIATION = True', &
                                               'SIMPLE_TKE_TO_KD = True', 'KD_MAX = 1.0', &
                                               merge('ML_RAD_KD_MAX = 1.0e-4', 'ML_RAD_KD_MAX = 1.0e-1', n == 1)]))
  nz = fx%GV%ke
    if (n == 1) call check(error, fx%GV%nkml, 0, more="the grid of the fixture has no mixed layers")
    call set_stratified(fx, c, N2_ref)
    allocate(c%fluxes%ustar(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
    c%fluxes%ustar(:,:) = ustar * fx%US%m_to_Z * fx%US%T_to_s
    call run_driver(fx, c)
    flux = (1.2 * 0.2) * ustar**3
    ! The energy flux is converted to a diffusivity in the top layer with the conversion for simple energetics, with
    ! half of the stratification of the interface below it, because it has no interface above it.
    ttk = 1.0 / (dz_m * (0.5 * N2_ref + omega_s**2))
    kmlr = min(flux * ttk, merge(1.0e-4, 1.0e-1, n == 1))
    call check_real(error, c%Kd_lay(fx%G%isc,fx%G%jsc,1) * fx%GV%HZ_T_to_m2_s, KD_ref + kmlr, rel=.true., thr=1.0e-5, &
                    more="the top layer is mixed by radiated turbulence, case "//to_str(n))
    call check_real(error, c%Kd_int(fx%G%isc,fx%G%jsc,2) * fx%GV%HZ_T_to_m2_s, KD_ref + 0.5 * kmlr, rel=.true., &
                    thr=1.0e-5, &
                          more="the interface below the top layer shares the radiated diffusivity, case "//to_str(n))
    call check_real(error, c%Kd_int(fx%G%isc,fx%G%jsc,1) * fx%GV%HZ_T_to_m2_s, KD_ref, rel=.true., thr=1.0e-12, &
                    more="the top interface is not changed by radiated turbulence, case "//to_str(n))
    call check_real(error, c%Kd_lay(fx%G%isc,fx%G%jsc,3) * fx%GV%HZ_T_to_m2_s, KD_ref, rel=.true., thr=1.0e-12, &
                    more="deeper layers are not mixed by radiated turbulence, case "//to_str(n))
    if (n == 1) call check_real(error, kmlr, 1.0e-4, more="the first case is limited by ML_RAD_KD_MAX", thr=1.0e-17)
    if (n == 2) call check(error, kmlr < 1.0e-1, .true., more="the second case is not limited by ML_RAD_KD_MAX")
    deallocate(c%fluxes%ustar)
    call finish(fx, c)
  enddo
end subroutine test_ml_rad

!> The turbulence that is radiated from the base of a mixed layer of two layers, with the energy flux
!! mstar ML_RAD_COEFF ustar^3, that decays through the mixed layer by exp(-h_ml sqrt(len2)) if ML_RAD_APPLY_TKE_DECAY
!! is true, with len2 = TKE_DECAY^2 f^2 / ustar^2 the inverse square of the decay length.  The deposition in each layer
!! below it is the energy flux times the conversion to diffusivity times 1 - exp(-z1), with z1 the thickness of the
!! layer times the inverse decay length I_decay = sqrt((len2 h_sq + 1) / h_sq), h_sq = (ML_RAD_EFOLD_COEFF h_ml)^2,
!! and the rest continues to the layer below.  The rotation used for f is the Coriolis parameter, the absolute
!! rotation 2 Omega, or a mix of them set by ML_OMEGA_FRAC.  Each layer is limited by ML_RAD_KD_MAX.  The case with
!! ML_RAD_BUG divides the deposition in the layers below the first by their thickness in meters.
subroutine test_ml_rad_deep(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real, parameter :: ustar = 0.01 ! The friction velocity [m s-1]
  real, parameter :: frac(5) = [0.0, 1.0, 0.5, 0.0, 0.0] ! ML_OMEGA_FRAC of each case [nondim]
  real, parameter :: kdmax(5) = [1.0e-3, 1.0e-3, 1.0e-3, 1.0e-3, 2.0e-5] ! ML_RAD_KD_MAX of each case [m2 s-1]
  real :: kdl(5), kdi(6) ! The expected layer and interface diffusivities [m2 s-1]
  real :: f_sq, flux, len2, h_ml, h_sq, i_decay, z1, ttk, kd_ml, kd_k ! Quantities of the formulas, in MKS units
  integer :: n, k, nz, nkml_save, nkmb_save
  character(len=60) :: lines(5) ! The parameters of each case

  do n=1,5
    lines(1) = 'BOTTOMDRAGLAW = False' ; lines(2) = 'ML_RADIATION = True'
    lines(3) = 'SIMPLE_TKE_TO_KD = True' ; lines(4) = 'KD_MAX = 1.0'
    lines(5) = 'ML_RAD_BUG = False'
    if (n == 4) lines(5) = 'ML_RAD_APPLY_TKE_DECAY = False'
    if (n == 5) lines(5) = 'ML_RAD_BUG = True'
    call begin(fx, c, "sd_ml_rad_deep"//to_str(n), ([character(len=60) :: lines, &
                                                   'ML_OMEGA_FRAC = '//to_real(frac(n)), &
                                                   'ML_RAD_KD_MAX = '//to_real(kdmax(n))]))
    nz = fx%GV%ke
    nkml_save = fx%GV%nkml ; nkmb_save = fx%GV%nk_rho_varies
    fx%GV%nkml = 2 ; fx%GV%nk_rho_varies = 3
    call set_stratified(fx, c, N2_ref)
    allocate(c%fluxes%ustar(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
    c%fluxes%ustar(:,:) = ustar * fx%US%m_to_Z * fx%US%T_to_s
    call run_driver(fx, c)
    ! The expected diffusivities, with the background of KD_ref everywhere
    f_sq = f_cor_mks**2
    if (frac(n) >= 1.0) then
      f_sq = 4.0 * omega_s**2
    else
      f_sq = frac(n) * 4.0 * omega_s**2 + (1.0 - frac(n)) * f_sq
    endif
    h_ml = 2.0 * dz_m
    flux = (1.2 * 0.2) * ustar**3
    len2 = 2.5**2 * f_sq / ustar**2
    if (n /= 4) flux = flux * exp(-h_ml * sqrt(len2))
    h_sq = (0.2 * h_ml)**2
    i_decay = sqrt((len2 * h_sq + 1.0) / h_sq)
    kdl(:) = KD_ref ; kdi(:) = KD_ref ; kdi(6) = 0.0
    z1 = dz_m * i_decay
    ttk = 1.0 / (dz_m * (N2_ref + omega_s**2))
    kd_ml = min(flux * ttk * (1.0 - exp(-z1)), kdmax(n))
    flux = flux * exp(-z1)
    kdl(1:3) = kdl(1:3) + kd_ml
    kdi(2:3) = kdi(2:3) + kd_ml
    kdi(4) = kdi(4) + 0.5 * kd_ml
    do k=4,nz-1
      kd_k = flux * ttk * (1.0 - exp(-z1))
      if (n == 5) kd_k = flux * ttk * ((1.0 - exp(-z1)) / dz_m)
      kd_k = min(kd_k, kdmax(n))
      kdl(k) = kdl(k) + kd_k
      kdi(k) = kdi(k) + 0.5 * kd_k ; kdi(k+1) = kdi(k+1) + 0.5 * kd_k
      flux = flux * exp(-z1)
    enddo
    call check_columns(error, fx, c%Kd_lay, fx%GV%HZ_T_to_m2_s, kdl, "layer diffusivity with a mixed layer of two "// &
                       "layers, case "//to_str(n), 1.0e-6)
    call check_columns(error, fx, c%Kd_int, fx%GV%HZ_T_to_m2_s, kdi, "interface diffusivity with a mixed layer of "// &
                       "two layers, case "//to_str(n), 1.0e-6)
    call check(error, kd_ml > 0.0, .true., more="the radiated diffusivity is positive, case "//to_str(n))
    call check(error, maxval(c%Kd_lay(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) * fx%GV%HZ_T_to_m2_s <= &
               KD_ref + kdmax(n) * (1.0 + 1.0e-9), .true., &
               more="no layer exceeds the maximum radiated diffusivity, case "//to_str(n))
    fx%GV%nkml = nkml_save ; fx%GV%nk_rho_varies = nkmb_save
    deallocate(c%fluxes%ustar)
    call finish(fx, c)
  enddo
end subroutine test_ml_rad_deep

!> With a bulk mixed layer of one mixed layer and one buffer layer, the layers below them in density coordinates are
!! the interior layers, from layer kb, and bottom drag mixing is limited by the entrainment that the stratification
!! allows: the diffusivity in the interior layers grows with the energy from bottom drag but saturates at a limit set by
!! the density difference to the layers around it.  The mixed and buffer layers have only the background diffusivity,
!! because they get no mixing from the bottom drag, and the diffusivity of the layer at the bottom is
!! the background one.
subroutine test_bulk_bbl(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real, parameter :: loss(5) = [1.0e-9, 1.0e-7, 1.0e-5, 1.0e-1, 1.0e3] ! The energy from the bottom drag [m3 s-3]
  real :: kd(5,5) ! The layer diffusivity for each energy, in each layer [m2 s-1]
  real :: Rlay_save(5) ! The saved target densities of the layers [R ~> kg m-3]
  real :: rho_k ! The density of a layer [kg m-3]
  integer :: n, k, nz, nkml_save, nkmb_save, i, j

  call begin(fx, c, "sd_bulk_bbl", [character(len=60) :: 'BBL_MIXING_MAX_DECAY = 0.0'])
  nz = fx%GV%ke
  nkml_save = fx%GV%nkml ; nkmb_save = fx%GV%nk_rho_varies
  fx%GV%nkml = 1 ; fx%GV%nk_rho_varies = 2
  c%CS%bulkmixedlayer = .true.
  call set_stratified(fx, c, N2_ref)
  Rlay_save(1:nz) = fx%GV%Rlay(1:nz)
  do k=1,nz ; fx%GV%Rlay(k) = (1035.0 + 0.5 * real(k-1)) * fx%US%kg_m3_to_R ; enddo
  do k=1,nz
    rho_k = fx%GV%Rlay(k) * fx%US%R_to_kg_m3
    if (k == 1) rho_k = 1034.0
    if (k == 2) rho_k = 1034.5
    c%T(:,:,k) = 10.0 * fx%US%degC_to_C
    c%S(:,:,k) = ((rho_k - (1000.0 - 0.2 * 10.0)) / 0.8) * fx%US%ppt_to_S
  enddo
  do n=1,5
    call set_bbl_forcing(fx, c, 0.5, loss(n))
    call run_driver(fx, c)
    do k=1,nz ; kd(k,n) = c%Kd_lay(fx%G%isc,fx%G%jsc,k) * fx%GV%HZ_T_to_m2_s ; enddo
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real_array(error, c%Kd_lay(i,j,:) * fx%GV%HZ_T_to_m2_s, kd(:,n), thr=1.0e-12, &
                            more="every column has the same diffusivity, energy case "//to_str(n))
    enddo ; enddo
    call check_real_array(error, kd(1:2,n), [KD_ref, KD_ref], thr=1.0e-12, &
                          more="the mixed and buffer layers have the background diffusivity, energy case "//to_str(n))
    call check_real(error, kd(nz,n), KD_ref, thr=1.0e-12, &
                    more="the bottom layer has the background diffusivity, energy case "//to_str(n))
    call check(error, minval(kd(:,n)) >= KD_ref * (1.0 - 1.0e-9), .true., &
               more="no layer has less than the background diffusivity, energy case "//to_str(n))
    if (n > 1) then
      do k=3,nz-1
        call check(error, kd(k,n) >= kd(k,n-1) * (1.0 - 1.0e-9), .true., &
                   more="the diffusivity of layer "//to_str(k)//" does not decrease with more energy, case "//to_str(n))
      enddo
    endif
  enddo
  call check(error, kd(nz-1,3) > 2.0 * KD_ref, .true., more="a moderate energy mixes the layer above the bottom layer")
  call check(error, kd(nz-1,3) > kd(nz-1,2), .true., more="more energy gives more mixing in the layer above the bottom")
  call check(error, kd(nz-1,4) > kd(nz-1,3), .true., more="much more energy gives still more mixing")
  ! The diffusivity is limited by the entrainment that the layer below it allows, the energy that is needed to
  ! entrain all of that layer, (h + dh_max) maxEnt / dt, with maxEnt = 100 m, the thickness of the layer
  ! below, and dh_max = maxEnt (1 + 1) because the layers are equally spaced in density.
  call check_real(error, kd(nz-1,5), 300.0 * 100.0 / dt_s, rel=.true., thr=1.0e-3, &
                  more="the layer above the bottom layer is limited by the entrainment from the layer below it")
  call check(error, maxval(kd(3:nz-1,5)) <= 300.0 * 100.0 / dt_s * (1.0 + 1.0e-3), .true., &
             more="no interior layer is mixed above the limit of the entrainment, at the largest energy")
  fx%GV%nkml = nkml_save ; fx%GV%nk_rho_varies = nkmb_save ; fx%GV%Rlay(1:nz) = Rlay_save(1:nz)
  call finish(fx, c)
end subroutine test_bulk_bbl

!> The text of a real number for a parameter file
function to_real(x) result(s)
  real, intent(in) :: x !< The number
  character(len=:), allocatable :: s !< Its text
  character(len=32) :: buf ! A buffer for the number

  write(buf, '(es14.6)') x
  s = trim(adjustl(buf))
end function to_real

!> Shear-driven mixing from the kappa-shear scheme is added to the background diffusivity, and the same
!! diffusivity is found by calling the kappa-shear driver directly.  Whether the shear is found at tracer points
!! or at vertices is set by the driver of the program, which also gives the tracer halo that is required.
subroutine test_kappa_shear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  type(Kappa_shear_CS), pointer :: KS_CS ! The kappa shear control structure used for the direct call
  real, allocatable :: Kd2(:,:,:), tke2(:,:,:), kv2(:,:,:), Kd_first(:,:,:) ! Results of other calls
  real :: kdl, kdi ! Expected diffusivities [m2 s-1]
  real :: shear ! The vertical shear of the zonal velocity [s-1]
  integer :: nz, i, j, k
  logical :: used, vertex ! True if kappa shear is used and if it is calculated at vertices

  shear = 1.0e-2
  call begin(fx, c, "sd_kappa", [character(len=60) :: 'BOTTOMDRAGLAW = False'])
  nz = fx%GV%ke
  vertex = c%CS%Vertex_shear
  call check(error, c%CS%useKappaShear, .true., more="USE_JACKSON_PARAM turns on kappa shear")
  call check(error, c%halo_TS, merge(1, 0, vertex), more="the tracer halo requested for kappa shear")
  call set_stratified(fx, c, 1.0e-6)
  do k=1,nz
    c%u_h(:,:,k) = shear * ((real(k) - 0.5) * dz_m) * fx%US%m_s_to_L_T
    c%u(:,:,k) = shear * ((real(k) - 0.5) * dz_m) * fx%US%m_s_to_L_T
  enddo
  allocate(c%visc%Kd_shear(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=0.0)
  allocate(c%visc%Kv_shear(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=0.0)
  if (vertex) then ! The turbulent kinetic energy is at vertices if the shear is found there.
    allocate(c%visc%TKE_turb(fx%G%IsdB:fx%G%IedB,fx%G%JsdB:fx%G%JedB,nz+1), source=0.0)
  else
    allocate(c%visc%TKE_turb(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=0.0)
  endif
  allocate(c%visc%Kv_shear_Bu(fx%G%IsdB:fx%G%IedB,fx%G%JsdB:fx%G%JedB,nz+1), source=0.0)
  call run_driver(fx, c)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    do k=2,nz
      kdi = KD_ref + c%visc%Kd_shear(i,j,k) * fx%GV%HZ_T_to_m2_s
      call check_real(error, c%Kd_int(i,j,k) * fx%GV%HZ_T_to_m2_s, kdi, rel=.true., thr=1.0e-12, &
                      more="interface diffusivity is the shear plus background diffusivity at interface "//to_str(k))
    enddo
    do k=1,nz
      kdl = KD_ref + 0.5 * (c%visc%Kd_shear(i,j,k) + c%visc%Kd_shear(i,j,k+1)) * fx%GV%HZ_T_to_m2_s
      call check_real(error, c%Kd_lay(i,j,k) * fx%GV%HZ_T_to_m2_s, kdl, rel=.true., thr=1.0e-12, &
                      more="layer diffusivity is the mean of the shear diffusivity plus the background in layer "// &
                      to_str(k))
    enddo
    call check_real(error, c%Kd_int(i,j,1) * fx%GV%HZ_T_to_m2_s, c%visc%Kd_shear(i,j,1) * fx%GV%HZ_T_to_m2_s, &
                    thr=1.0e-15, more="the top interface has only the shear diffusivity")
    call check_real(error, c%Kd_int(i,j,nz+1) * fx%GV%HZ_T_to_m2_s, 0.0, thr=0.0, &
                    more="the bottom interface has no diffusivity")
  enddo ; enddo
  call check(error, c%visc%Kd_shear(fx%G%isc,fx%G%jsc,3) * fx%GV%HZ_T_to_m2_s > 100.0 * KD_ref, .true., &
             more="strong shear gives a diffusivity far above the background")
  call check_real(error, c%visc%Kv_slow(fx%G%isc,fx%G%jsc,3) * fx%GV%HZ_T_to_m2_s, KV_ref + KD_ref, rel=.true., &
                  thr=1.0e-12, more="the slow viscosity only has the background")
  if (.not.vertex) then
    ! The same diffusivity from the kappa shear driver called directly.
    nullify(KS_CS)
    used = kappa_shear_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, KS_CS)
    call check(error, used, .true., more="the direct call uses kappa shear")
    allocate(Kd2, mold=c%visc%Kd_shear) ; allocate(tke2, mold=c%visc%TKE_turb) ; allocate(kv2, mold=c%visc%Kv_shear)
    Kd2(:,:,:) = 0.0 ; tke2(:,:,:) = 0.0 ; kv2(:,:,:) = 0.0
    call Calculate_kappa_shear(c%u_h, c%v_h, c%h, c%tv, c%fluxes%p_surf, Kd2, tke2, kv2, dt_s*fx%US%s_to_T, &
                               fx%G, fx%GV, fx%US, KS_CS)
    call check_real(error, maxval(abs(Kd2 - c%visc%Kd_shear)), 0.0, thr=0.0, &
                    more="the shear diffusivity is that of the kappa shear driver")
    deallocate(Kd2, tke2, kv2, KS_CS)
  endif

  ! Debugging output, with the viscosities of the bottom boundary layer for its checksums, does not change the result.
  allocate(Kd_first, mold=c%Kd_int) ; Kd_first(:,:,:) = c%Kd_int(:,:,:)
  allocate(c%visc%kv_bbl_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), &
        c%visc%bbl_thick_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), &
           source=1.0)
  allocate(c%visc%kv_bbl_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), &
        c%visc%bbl_thick_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), &
           source=1.0)
  allocate(c%visc%Ray_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=0.0)
  allocate(c%visc%Ray_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  c%CS%debug = .true.
  call run_driver(fx, c)
  call check_real(error, maxval(abs(c%Kd_int - Kd_first)), 0.0, thr=0.0, &
                  more="results with and without debugging are identical")
  deallocate(c%visc%Kd_shear, c%visc%Kv_shear, c%visc%TKE_turb, c%visc%Kv_shear_Bu, c%visc%kv_bbl_u, &
             c%visc%bbl_thick_u, c%visc%kv_bbl_v, c%visc%bbl_thick_v, c%visc%Ray_u, c%visc%Ray_v)
  call finish(fx, c)
end subroutine test_kappa_shear

!> The user-specified diffusivity is added over a range of latitudes and densities, with a smooth
!! cubic transition at the edges of the range, x^2 (3 - 2x).
subroutine test_user_change(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real :: rho, x, w, kdl, kdi ! A layer density [kg m-3], x of the transition, its weight and expected Kds [m2 s-1]
  real, allocatable :: rhok(:) ! The density of the layers [kg m-3]
  integer :: nz, k, n

  do n=1,3
    select case (n)
      case (1) ! The whole range of latitudes and the density where the weight is 1
        call begin(fx, c, "sd_user1", [character(len=60) :: 'BOTTOMDRAGLAW = False', 'USER_CHANGE_DIFFUSIVITY = True', &
                   'USER_KD_ADD = 1.0e-3', 'USER_KD_ADD_LAT_RANGE = -1.0e9, -1.0e8, 1.0e8, 1.0e9', &
                   'USER_KD_ADD_RHO_RANGE = 900.0, 950.0, 1050.0, 1100.0'])
  nz = fx%GV%ke
  allocate(rhok(nz))
      case (2) ! A density range with the transition at the layer densities
        call begin(fx, c, "sd_user2", [character(len=60) :: 'BOTTOMDRAGLAW = False', 'USER_CHANGE_DIFFUSIVITY = True', &
                   'USER_KD_ADD = 1.0e-3', 'USER_KD_ADD_LAT_RANGE = -1.0e9, -1.0e8, 1.0e8, 1.0e9', &
                   'USER_KD_ADD_RHO_RANGE = 900.0, 1100.0, 1200.0, 1300.0'])
      case default ! A range of latitudes that no point is within, using the absolute value of latitude
        call begin(fx, c, "sd_user3", [character(len=60) :: 'BOTTOMDRAGLAW = False', 'USER_CHANGE_DIFFUSIVITY = True', &
                   'USER_KD_ADD = 1.0e-3', 'USER_KD_ADD_LAT_RANGE = 1.0e8, 1.0e8, 1.0e9, 1.0e9', &
                   'USER_KD_ADD_RHO_RANGE = 900.0, 950.0, 1050.0, 1100.0', 'USER_KD_ADD_USE_ABS_LAT = True'])
    end select
    call set_stratified(fx, c, N2_ref)
    call run_driver(fx, c)
    do k=1,nz
      ! The density of the linear equation of state at the temperature and salinity of the layer.
      rhok(k) = 1000.0 - 0.2 * (c%T(fx%G%isc,fx%G%jsc,k) * fx%US%C_to_degC) + 0.8 * 35.0
    enddo
    do k=1,nz
      select case (n)
        case (1) ; w = 1.0
        case (2) ; x = (rhok(k) - 900.0) / 200.0 ; w = x**2 * (3.0 - 2.0 * x)
        case default ; w = 0.0
      end select
      kdl = KD_ref + 1.0e-3 * w
      call check_real(error, c%Kd_lay(fx%G%isc+1,fx%G%jsc+1,k) * fx%GV%HZ_T_to_m2_s, kdl, rel=.true., thr=1.0e-4, &
                      more="layer diffusivity with the user-specified addition, case "//to_str(n)//" layer "//to_str(k))
      if (k >= 2) then
        rho = 0.5 * (rhok(k-1) + rhok(k))
        select case (n)
          case (1) ; w = 1.0
          case (2) ; x = (rho - 900.0) / 200.0 ; w = x**2 * (3.0 - 2.0 * x)
          case default ; w = 0.0
        end select
        kdi = KD_ref + 1.0e-3 * w
        call check_real(error, c%Kd_int(fx%G%isc+1,fx%G%jsc+1,k) * fx%GV%HZ_T_to_m2_s, kdi, rel=.true., thr=1.0e-4, &
                        more="interface diffusivity with the user-specified addition, case "//to_str(n)// &
                        " interface "//to_str(k))
      endif
    enddo
    call finish(fx, c)
  enddo
end subroutine test_user_change

!> A diffusivity with debugging output has the same values as one without, in a configuration with several
!! parameterizations, including viscosities of the bottom boundary layer for the checksums.
subroutine test_debug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real, allocatable :: kd0(:,:,:), kl0(:,:,:), ks0(:,:,:) ! The results without debugging
  integer :: nz

  call begin(fx, c, "sd_debug", [character(len=60) :: 'DOUBLE_DIFFUSION = True', &
                                 'BBL_MIXING_MAX_DECAY = 0.0', 'USER_CHANGE_DIFFUSIVITY = True', &
                                 'USER_KD_ADD = 1.0e-4', 'USER_KD_ADD_LAT_RANGE = -1.0e9, -1.0e8, 1.0e8, 1.0e9', &
                                 'USER_KD_ADD_RHO_RANGE = 900.0, 950.0, 1050.0, 1100.0'])
  nz = fx%GV%ke
  call set_ts_columns(fx, c, [0.5, 0.5, 0.5, 0.5], [0.1, 0.1, 0.1, 0.1])
  allocate(c%visc%kv_bbl_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), &
        c%visc%bbl_thick_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), &
           source=1.0)
  allocate(c%visc%kv_bbl_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), &
        c%visc%bbl_thick_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), &
           source=1.0)
  allocate(c%visc%Ray_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=1.0e-6)
  allocate(c%visc%Ray_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=1.0e-6)
  c%u(:,:,:) = 0.05 * fx%US%m_s_to_L_T
  call set_bbl_forcing(fx, c, 0.01, 1.0e-6)
  call run_driver(fx, c)
  kd0 = c%Kd_int ; kl0 = c%Kd_lay ; ks0 = c%KdS
  call check(error, maxval(c%KdS) > 0.0, .true., more="the configuration includes double diffusion")
  c%CS%debug = .true.
  call run_driver(fx, c)
  call check_real(error, maxval(abs(c%Kd_int - kd0)) + maxval(abs(c%Kd_lay - kl0)) + maxval(abs(c%KdS - ks0)), 0.0, &
                  thr=0.0, more="results with and without debugging are identical")
  deallocate(c%visc%kv_bbl_u, c%visc%bbl_thick_u, c%visc%kv_bbl_v, c%visc%bbl_thick_v, c%visc%Ray_u, c%visc%Ray_v)
  call finish(fx, c)
end subroutine test_debug

!> Without bottom drag mixing, set_BBL_TKE zeroes the bottom boundary layer quantities.
subroutine test_bbl_tke_off(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  type(ocean_OBC_type), pointer :: OBC ! No open boundaries
  integer :: n

  nullify(OBC)
  do n=1,2
    if (n == 1) then
      call begin(fx, c, "sd_bbl_tke_off1", [character(len=60) :: 'BOTTOMDRAGLAW = False'])
    else
      call begin(fx, c, "sd_bbl_tke_off2", [character(len=60) :: 'BBL_EFFIC = 0.0'])
    endif
    c%visc%ustar_BBL(:,:) = 1.0 ; c%visc%BBL_meanKE_loss(:,:) = 2.0 ; c%visc%BBL_meanKE_loss_sqrtCd(:,:) = 3.0
    call set_BBL_TKE(c%u, c%v, c%h, c%tv, c%fluxes, c%visc, fx%G, fx%GV, fx%US, c%CS, OBC)
    call check_real(error, maxval(abs(c%visc%ustar_BBL(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec))), 0.0, thr=0.0, &
                    more="the BBL friction velocity is zeroed, case "//to_str(n))
    call check_real(error, maxval(abs(c%visc%BBL_meanKE_loss(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec))), 0.0, thr=0.0, &
                    more="the BBL energy loss is zeroed, case "//to_str(n))
    call check_real(error, maxval(abs(c%visc%BBL_meanKE_loss_sqrtCd(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec))), 0.0, &
          thr=0.0, &
                    more="the BBL energy loss over sqrt(CDRAG) is zeroed, case "//to_str(n))
    call finish(fx, c)
  enddo
end subroutine test_bbl_tke_off

!> The bottom boundary layer friction velocity and energy loss from velocity profiles.  On each face, the friction
!! velocity is Kv_bbl / (sqrt(CDRAG) bbl_thick), and the squared velocity is the square of the thickness-weighted
!! mean velocity within the bottom boundary layer.  A cell's friction velocity is the root of the
!! mean of the squares on its four faces, and its energy loss is sqrt(CDRAG) times the area-weighted sum
!! over its faces of the friction velocity times the squared velocity.
subroutine test_bbl_tke(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  type(ocean_OBC_type), pointer :: OBC ! No open boundaries
  real :: us_u, us_v, ubar, vbar ! Friction velocities [m s-1] and mean velocities in the BBL [m s-1] on the faces
  real :: ex_ustar, ex_loss ! Expected friction velocity [m s-1] and energy loss [m3 s-3]
  real :: ustar_conv, loss_conv ! The conversions of the results to MKS units
  real :: mask_save ! The saved value of a face mask [nondim]
  integer :: nz, ic, jc ! The number of layers and the indices of a cell that has open faces on all four sides
  integer :: i ! A zonal index

  nullify(OBC)
  call begin(fx, c, "sd_bbl_tke", [character(len=60) :: 'BOTTOMDRAGLAW = True'])
  nz = fx%GV%ke ; ic = fx%G%isc + 1 ; jc = fx%G%jsc + 1
  call set_stratified(fx, c, N2_ref)
  allocate(c%visc%kv_bbl_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), &
        c%visc%bbl_thick_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed))
  allocate(c%visc%kv_bbl_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), &
        c%visc%bbl_thick_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB))
  c%visc%kv_bbl_u(:,:) = 2.0e-3 * fx%GV%m2_s_to_HZ_T ; c%visc%bbl_thick_u(:,:) = 150.0 * fx%US%m_to_Z
  c%visc%kv_bbl_v(:,:) = 1.0e-3 * fx%GV%m2_s_to_HZ_T ; c%visc%bbl_thick_v(:,:) = 200.0 * fx%US%m_to_Z
  ! The zonal velocity is 0.2 m/s in the bottom layer and 0.5 m/s in the next, and the meridional velocity is 0.1 m/s
  ! and 0.3 m/s, with layers 100 m thick, so the mean over the 150 m of the bottom boundary layer is
  ! (100 * 0.2 + 50 * 0.5) / 150 = 0.3 m/s, and the mean of the meridional velocity over 200 m is (100 * 0.1 + 100
  ! * 0.3) / 200.
  c%u(:,:,:) = 0.9 * fx%US%m_s_to_L_T ; c%v(:,:,:) = 0.9 * fx%US%m_s_to_L_T
  c%u(:,:,nz) = 0.2 * fx%US%m_s_to_L_T ; c%u(:,:,nz-1) = 0.5 * fx%US%m_s_to_L_T
  c%v(:,:,nz) = 0.1 * fx%US%m_s_to_L_T ; c%v(:,:,nz-1) = 0.3 * fx%US%m_s_to_L_T
  us_u = 2.0e-3 / (sqrt(cdrag) * 150.0) ; us_v = 1.0e-3 / (sqrt(cdrag) * 200.0)
  ubar = 0.3 ; vbar = 0.2
  ustar_conv = fx%GV%H_to_m * fx%US%s_to_T
  loss_conv = fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T**3
  call check_real(error, (fx%G%areaCu(ic-1,jc) + fx%G%areaCu(ic,jc) + fx%G%areaCv(ic,jc-1) + fx%G%areaCv(ic,jc)) / &
                  (4.0 * fx%G%areaT(ic,jc)), 1.0, rel=.true., thr=1.0e-12, &
                  more="the cell faces have the area of the tracer cell on the uniform grid of the tests")
  call set_BBL_TKE(c%u, c%v, c%h, c%tv, c%fluxes, c%visc, fx%G, fx%GV, fx%US, c%CS, OBC)
  ex_ustar = sqrt(us_u**2 + us_v**2)
  ex_loss = sqrt(cdrag) * 2.0 * (us_u * ubar**2 + us_v * vbar**2)
  call check_real(error, c%visc%ustar_BBL(ic,jc) * ustar_conv, ex_ustar, rel=.true., thr=1.0e-10, &
                  more="BBL friction velocity [m s-1]")
  call check_real(error, c%visc%BBL_meanKE_loss(ic,jc) * loss_conv, ex_loss, rel=.true., thr=1.0e-10, &
                  more="BBL mean kinetic energy loss [m3 s-3]")
  call check_real(error, c%visc%BBL_meanKE_loss_sqrtCd(ic,jc) * loss_conv, ex_loss / sqrt(cdrag), &
                  rel=.true., thr=1.0e-10, more="BBL mean kinetic energy loss over sqrt(CDRAG)")
  call check_real(error, c%visc%ustar_BBL(ic+1,jc) * ustar_conv, ex_ustar, rel=.true., thr=1.0e-10, &
                  more="BBL friction velocity in the next cell, which is the same [m s-1]")

  ! If a face on the east side of a cell has no flow, the cell has the contributions of the other three faces.
  mask_save = fx%G%mask2dCu(ic,jc)
  fx%G%mask2dCu(ic,jc) = 0.0
  call set_BBL_TKE(c%u, c%v, c%h, c%tv, c%fluxes, c%visc, fx%G, fx%GV, fx%US, c%CS, OBC)
  fx%G%mask2dCu(ic,jc) = mask_save
  call check_real(error, c%visc%ustar_BBL(ic,jc) * ustar_conv, sqrt(0.5 * (us_u**2 + 2.0 * us_v**2)), &
                  rel=.true., thr=1.0e-10, more="BBL friction velocity with a closed face [m s-1]")
  call check_real(error, c%visc%BBL_meanKE_loss(ic,jc) * loss_conv, &
                  sqrt(cdrag) * (us_u * ubar**2 + 2.0 * us_v * vbar**2), rel=.true., thr=1.0e-10, &
                  more="BBL mean kinetic energy loss with a closed face [m3 s-3]")
  call check_real(error, c%visc%ustar_BBL(ic+1,jc) * ustar_conv, sqrt(0.5 * (us_u**2 + 2.0 * us_v**2)), &
                  rel=.true., thr=1.0e-10, more="the cell on the other side of the closed face has three open faces")

  ! A bottom boundary layer that is as thick as the cell has the velocity of the bottom layer only.
  c%visc%bbl_thick_u(:,:) = 90.0 * fx%US%m_to_Z
  call set_BBL_TKE(c%u, c%v, c%h, c%tv, c%fluxes, c%visc, fx%G, fx%GV, fx%US, c%CS, OBC)
  us_u = 2.0e-3 / (sqrt(cdrag) * 90.0)
  call check_real(error, c%visc%BBL_meanKE_loss(ic,jc) * loss_conv, &
                  sqrt(cdrag) * 2.0 * (us_u * 0.2**2 + us_v * vbar**2), rel=.true., thr=1.0e-10, &
                  more="BBL energy loss in a thin bottom boundary layer [m3 s-3]")

  ! The thickness of a layer at a zonal face is the average of the cells on either side of it.  The bottom layer is
  ! 100 m thick in the cell ic and every other column, and 60 m thick in the columns between them, so it is 80 m
  ! thick at both zonal faces of the cell, and the mean zonal velocity over the 150 m of the bottom boundary layer is
  ! (80 * 0.2 + 70 * 0.5) / 150 = 0.34 m/s.  The meridional faces of the cell have the thickness of the cell.
  do i=fx%G%isd,fx%G%ied
    if (mod(abs(i - ic), 2) == 1) c%h(i,:,nz) = 60.0 * fx%GV%m_to_H
  enddo
  c%visc%bbl_thick_u(:,:) = 150.0 * fx%US%m_to_Z
  us_u = 2.0e-3 / (sqrt(cdrag) * 150.0)
  call set_BBL_TKE(c%u, c%v, c%h, c%tv, c%fluxes, c%visc, fx%G, fx%GV, fx%US, c%CS, OBC)
  call check_real(error, c%visc%BBL_meanKE_loss(ic,jc) * loss_conv, &
                  sqrt(cdrag) * 2.0 * (us_u * 0.34**2 + us_v * vbar**2), rel=.true., thr=1.0e-10, &
                  more="BBL energy loss with the face thickness averaged from cells of different thicknesses")
  call check_real(error, c%visc%ustar_BBL(ic,jc) * ustar_conv, ex_ustar, rel=.true., thr=1.0e-10, &
                  more="BBL friction velocity does not depend on the thicknesses [m s-1]")
  deallocate(c%visc%kv_bbl_u, c%visc%bbl_thick_u, c%visc%kv_bbl_v, c%visc%bbl_thick_v)
  call finish(fx, c)
end subroutine test_bbl_tke

!> The diagnostics of the driver are requested by the driver of this test, so that the code that
!! stores and posts them runs.  The diffusivity is checked against the double diffusion, bottom drag and user
!! contributions that the diagnostics report on.  The driver is run once without bottom drag mixing and with
!! averaging off, so that nothing is posted, and then with bottom drag mixing and averaging on.  The diagnostic
!! manager is then closed, which writes the posted values to unit_test_diags.nc, and these are read back: the layer
!! diffusivity is the one returned, the background diffusivity and viscosity are KD at the interior interfaces, the
!! double diffusivities are those of the documented formulas, the user diffusivity is USER_KD_ADD at the interior
!! interfaces, and the bottom boundary layer diffusivity is the difference between the interface diffusivities of the
!! two runs.
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  integer, parameter :: post_secs = 172800 ! The time of the post, the end of the first output interval [s]
  real :: dT(4), dS(4) ! The decrease of temperature [degC] and salinity [ppt] downward in each column
  real :: E_eff, KT, KS ! The energy for mixing [m3 s-3] and the double diffusivities [m2 s-1]
  real :: hz ! The conversion from [H Z T-1] to [m2 s-1]
  real, allocatable :: kdl(:), kes(:) ! Expected diffusivities [m2 s-1]
  real, allocatable :: kd_nodrag(:,:,:) ! The interface diffusivity without bottom drag mixing [H Z T-1 ~> m2 s-1]
  real, allocatable :: ex_int(:,:,:)  ! An expected diagnostic at the interfaces of the computational domain [m2 s-1]
  real, allocatable :: ex_KT(:,:,:), ex_KS(:,:,:) ! The expected double diffusivities [m2 s-1]
  type(time_type) :: t_post ! The time at the end of the averaging interval
  integer :: nz, is, ie, js, je, i, n, ncid, ierr

  call begin(fx, c, "sd_diagnostics", [character(len=60) :: 'DOUBLE_DIFFUSION = True', 'BBL_MIXING_MAX_DECAY = 0.0', &
                                       'USER_CHANGE_DIFFUSIVITY = True', 'USER_KD_ADD = 1.0e-4', &
                                       'USER_KD_ADD_LAT_RANGE = -1.0e9, -1.0e8, 1.0e8, 1.0e9', &
                                       'USER_KD_ADD_RHO_RANGE = 900.0, 950.0, 1050.0, 1100.0'])
  nz = fx%GV%ke ; hz = fx%GV%HZ_T_to_m2_s
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  allocate(kdl(nz), kes(nz+1))
  call check(error, c%CS%id_Kd_BBL > 0, .true., more="the bottom boundary layer diffusivity is requested")
  call check(error, c%CS%id_Kd_bkgnd > 0, .true., more="the background diffusivity is requested")
  call check(error, c%CS%id_Kv_bkgnd > 0, .true., more="the background viscosity is requested")
  call check(error, c%CS%id_Kd_layer > 0, .true., more="the layer diffusivity is requested")
  call check(error, c%CS%id_KT_extra > 0, .true., more="the extra temperature diffusivity is requested")
  call check(error, c%CS%id_KS_extra > 0, .true., more="the extra salinity diffusivity is requested")
  call check(error, c%CS%id_Kd_user > 0, .true., more="the user diffusivity is requested")
  call check(error, c%CS%id_N2 > 0, .false., more="N2 is only registered with tidal mixing")
  call check(error, all(fx%G%mask2dT(is:ie,js:je) > 0.0), .true., more="every point of the grid is ocean")
  dT = [1.0, 1.0, -0.5, -1.2] ; dS = [0.2, 0.1, -0.5, -0.5]
  call set_ts_columns(fx, c, dT, dS)
  ! The run without bottom drag mixing, which posts nothing as averaging is off
  call set_bbl_forcing(fx, c, 0.5, 0.0)
  call run_driver(fx, c)
  allocate(kd_nodrag, mold=c%Kd_int) ; kd_nodrag(:,:,:) = c%Kd_int(:,:,:)
  ! The run with bottom drag mixing, whose diagnostics are posted
  E_eff = 1.0e-7
  call set_bbl_forcing(fx, c, 0.5, E_eff / effic)
  t_post = set_time(post_secs)
  call enable_averaging(dt_s, t_post, fx%diag)
  call run_driver(fx, c)
  call disable_averaging(fx%diag)
  ! The first column has salt fingers, which add to the extra diffusivity of salinity, and the layers share the
  ! diffusivity of temperature.  The mixing from bottom drag and the user addition (1e-4, as the density is in the
  ! range) are added to this.
  call dd_expected(dT(1), dS(1), 1.9, 1.0e-4, 1.5e-6, KT, KS)
  kdl(:) = KD_ref + 1.0e-4
  kdl(1) = kdl(1) + 0.5 * KT ; kdl(nz) = kdl(nz) + 0.5 * KT ; kdl(2:nz-1) = kdl(2:nz-1) + KT
  call check_real(error, c%Kd_lay(is,js,2) * hz, kdl(2), rel=.true., thr=1.0e-4, &
                  more="layer 2 has the background, double diffusion and user diffusivities")
  call check(error, c%Kd_lay(is,js,nz-1) * hz > kdl(nz-1), .true., &
             more="bottom drag mixing raises the diffusivity above that of the double diffusion")
  kes(:) = 0.0 ; kes(2:nz) = KS - KT
  call check_real_array(error, c%KdS(is,js,:) * hz, kes, thr=1.0e-5*(KS-KT), &
                        more="extra salinity diffusivity with all of the diagnostics requested")
  call check(error, c%Kd_int(is,js,nz+1) == 0.0, .true., more="the bottom interface has no diffusivity")
  call check(error, maxval(c%Kd_int(is:ie,js:je,:) - kd_nodrag(is:ie,js:je,:)) * hz > 1.0e-6, .true., &
             more="the bottom drag mixing changes the interface diffusivity")

  ! Close the diagnostics, which writes the posted values, and read them back.
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, .true., more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call check_file_field(error, ncid, "Kd_layer", c%Kd_lay(is:ie,js:je,:) * hz)
    allocate(ex_int(is:ie,js:je,nz+1), source=0.0)
    ex_int(:,:,2:nz) = KD_ref
    call check_file_field(error, ncid, "Kd_bkgnd", ex_int)
    call check_file_field(error, ncid, "Kv_bkgnd", ex_int)
    ex_int(:,:,:) = (c%visc%Kv_slow(is:ie,js:je,:) - fx%GV%m2_s_to_HZ_T * KV_ref) * hz
    call check_file_field(error, ncid, "Kv_bkgnd", ex_int, " (the slow viscosity less KV)")
    ex_int(:,:,:) = 0.0 ; ex_int(:,:,2:nz) = 1.0e-4
    call check_file_field(error, ncid, "Kd_user", ex_int)
    ex_int(:,:,:) = (c%Kd_int(is:ie,js:je,:) - kd_nodrag(is:ie,js:je,:)) * hz
    call check(error, maxval(ex_int) > 1.0e-6, .true., more="the expected bottom boundary layer diffusivity is not 0")
    call check_file_field(error, ncid, "Kd_BBL", ex_int)
    allocate(ex_KT(is:ie,js:je,nz+1), ex_KS(is:ie,js:je,nz+1), source=0.0)
    do n=1,4
      i = is + n - 1
      call dd_expected(dT(n), dS(n), 1.9, 1.0e-4, 1.5e-6, KT, KS)
      ex_KT(i,:,2:nz) = KT ; ex_KS(i,:,2:nz) = KS
    enddo
    ! The temperature and salinity used are filled in vertically, which changes the ends of linear profiles by a
    ! relative 1e-7.
    call check_file_field(error, ncid, "KT_extra", ex_KT, rtol=1.0e-5)
    call check_file_field(error, ncid, "KS_extra", ex_KS, rtol=1.0e-5)
    ierr = nf90_close(ncid)
  endif
  call remove_file("unit_test_diags.nc")
  call finish(fx, c)
end subroutine test_diagnostics

!> Check that a diagnostic of the computational domain in the output file, which is written in single precision,
!! has the expected values to within a tolerance relative to the largest expected value
subroutine check_file_field(error, ncid, name, want, note, rtol)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,                    intent(in) :: ncid      !< The netCDF file
  character(len=*),           intent(in) :: name      !< The name of the diagnostic
  real,                       intent(in) :: want(:,:,:) !< The expected values, in MKS units [a]
  character(len=*), optional, intent(in) :: note      !< A note for the failure messages
  real,             optional, intent(in) :: rtol      !< The relative tolerance, 1e-6 by default [nondim]
  real, allocatable :: vals(:), flat(:) ! The values in the file and the expected values as flat arrays [a]
  real :: tol ! The relative tolerance [nondim]
  integer :: vid, nd, d, n, ierr ! A variable id, its number of dimensions, a dimension, a size and a netCDF error
  integer :: dimids(8), lens(8) ! The dimensions of the variable and their lengths
  character(len=:), allocatable :: label ! The description of the field for the failure messages

  tol = 1.0e-6 ; if (present(rtol)) tol = rtol
  label = "the posted "//trim(name) ; if (present(note)) label = label//note
  ierr = nf90_inq_varid(ncid, name, vid)
  if (ierr /= nf90_noerr) then
    call fail(error, trim(name)//" is not in the diagnostic file")
    return
  endif
  ierr = nf90_inquire_variable(ncid, vid, ndims=nd, dimids=dimids)
  n = 1
  do d=1,nd
    ierr = nf90_inquire_dimension(ncid, dimids(d), len=lens(d))
    n = n * lens(d)
  enddo
  flat = pack(want, .true.)
  call check(error, n, size(flat), more="the number of values of "//label)
  if (n /= size(flat)) return
  allocate(vals(n), source=0.0)
  ierr = nf90_get_var(ncid, vid, vals, start=[(1, d=1,nd)], count=lens(1:nd))
  call check(error, ierr == nf90_noerr, .true., more=label//" can be read")
  call check_real_array(error, vals, flat, thr=tol*maxval(abs(flat)), more=label)
end subroutine check_file_field

!> With the default BBL_MIXING_MAX_DECAY of 200 m and a friction velocity of 0.5 m s-1, for which ustar / f is 5 km,
!! the decay of the bottom drag energy is set by the maximum decay scale: the energy decays as exp(-z / 400 m) in the
!! drag scheme, whose decay rate is half of the inverse of the maximum scale, and as exp(-z / 200 m) in the law of the
!! wall.
subroutine test_bbl_max_decay(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real, allocatable :: ttk(:), cap(:), kdl(:), kdi(:) ! Expected conversions [s2 m-1], limits [m3 s-3] and Kd [m2 s-1]
  real, allocatable :: kdl_f(:) ! The layer diffusivities if the decay were set by the rotation [m2 s-1]
  real :: E_eff, ustar, kw ! The energy for mixing [m3 s-3], the friction velocity [m s-1] and a diffusivity [m2 s-1]
  integer :: nz, n

  ustar = 0.5
  call begin(fx, c, "sd_bbl_max_decay", [character(len=60) :: 'BOTTOMDRAGLAW = True'])
  nz = fx%GV%ke
  allocate(ttk(nz), cap(nz), kdl(nz), kdi(nz+1), kdl_f(nz))
  call check_real(error, c%CS%IMax_decay * fx%GV%m_to_H, 1.0 / 200.0, more="the default maximum decay scale is 200 m")
  call check(error, f_cor_mks / ustar < 0.1 * (0.5 / 200.0), .true., &
             more="the decay of the test is set by the maximum decay scale")
  call set_stratified(fx, c, N2_ref)
  call layered_limits(nz, N2_ref, dt_s, ttk, cap)
  do n=1,2
    ! An energy that is all used in the layer above the bottom layer, and one that fills it and spills into the next
    if (n == 1) then ; E_eff = 1.0e-7 ; else ; E_eff = 3.0 * cap(nz-1) ; endif
    call set_bbl_forcing(fx, c, ustar, E_eff / effic)
    call run_driver(fx, c)
    call bbl_reference(nz, dz_m, f_cor_mks, ustar, E_eff, ttk, cap, KD_ref, kdl, imax_decay=1.0/200.0)
    call bbl_interfaces(nz, KD_ref, kdl, kdi)
    call check_columns(error, fx, c%Kd_lay, fx%GV%HZ_T_to_m2_s, kdl, "layer diffusivity with the maximum decay "// &
                       "scale, case "//to_str(n), 1.0e-9)
    call check_columns(error, fx, c%Kd_int, fx%GV%HZ_T_to_m2_s, kdi, "interface diffusivity with the maximum decay "// &
                       "scale, case "//to_str(n), 1.0e-9)
    ! The decay set by the rotation alone would give a clearly different diffusivity.
    call bbl_reference(nz, dz_m, f_cor_mks, ustar, E_eff, ttk, cap, KD_ref, kdl_f)
    call check(error, maxval(abs(kdl_f(:) - kdl(:))) > 0.1 * maxval(kdl(:) - KD_ref), .true., &
               more="the maximum decay scale changes the expected diffusivity, case "//to_str(n))
    if (n == 2) call check(error, kdl(nz-2) > 2.0 * KD_ref, .true., more="the second case mixes two layers")
  enddo
  call finish(fx, c)

  ! The law of the wall with an energy that is all used at the bottom interface, after the decay over the bottom layer
  call begin(fx, c, "sd_lotw_max_decay", [character(len=60) :: 'USE_LOTW_BBL_DIFFUSIVITY = True', 'KD_MAX = 0.1'])
  call set_stratified(fx, c, N2_ref)
  E_eff = 1.0e-6
  call set_bbl_forcing(fx, c, ustar, E_eff / effic)
  call run_driver(fx, c)
  kw = E_eff * exp(-dz_m / 200.0) / (dz_m * max(N2_ref, omega_s**2))
  call check(error, lotw_kd(nz, nz, ustar, f_cor_mks, 0.41) > 10.0 * kw, .true., &
             more="the energy limits the law of the wall diffusivity")
  kdi(:) = KD_ref ; kdi(nz) = KD_ref + kw ; kdi(nz+1) = 0.0
  kdl(:) = KD_ref ; kdl(nz-1:nz) = KD_ref + 0.5 * kw
  ! The diffusivity is inversely proportional to the stratification at the bottom interface, which the filling of
  ! the temperature changes by a relative 1e-7 at the ends of the column, so the tolerance is 1e-6.
  call check_columns(error, fx, c%Kd_int, fx%GV%HZ_T_to_m2_s, kdi, &
                     "interface diffusivity of the law of the wall with the maximum decay scale", 1.0e-6)
  call check_columns(error, fx, c%Kd_lay, fx%GV%HZ_T_to_m2_s, kdl, &
                     "layer diffusivity of the law of the wall with the maximum decay scale", 1.0e-6)
  call finish(fx, c)
end subroutine test_bbl_max_decay

!> The tidal friction velocity, fluxes%ustar_tidal, adds to the friction velocity of the bottom boundary layer in the
!! drag scheme, which sets the decay of the energy and the thickness of the boundary layer, so that friction velocities
!! of 0.3 m s-1 from the mean flow and 0.2 m s-1 from the tides give the diffusivity of 0.5 m s-1 from the mean flow.
subroutine test_bbl_ustar_tidal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real, allocatable :: ttk(:), cap(:), kdl(:), kdi(:) ! Expected conversions [s2 m-1], limits [m3 s-3] and Kd [m2 s-1]
  real, allocatable :: kdl_mean(:) ! The layer diffusivities with the mean flow friction velocity alone [m2 s-1]
  real :: E_eff ! The energy for mixing [m3 s-3]
  integer :: nz

  call begin(fx, c, "sd_bbl_ustar_tidal", [character(len=60) :: 'BBL_MIXING_MAX_DECAY = 0.0'])
  nz = fx%GV%ke
  allocate(ttk(nz), cap(nz), kdl(nz), kdi(nz+1), kdl_mean(nz))
  call set_stratified(fx, c, N2_ref)
  call layered_limits(nz, N2_ref, dt_s, ttk, cap)
  E_eff = 1.5 * cap(nz-1)
  call set_bbl_forcing(fx, c, 0.3, E_eff / effic)
  allocate(c%fluxes%ustar_tidal(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  c%fluxes%ustar_tidal(:,:) = 0.2 * fx%US%m_to_Z * fx%US%T_to_s
  call run_driver(fx, c)
  call bbl_reference(nz, dz_m, f_cor_mks, 0.5, E_eff, ttk, cap, KD_ref, kdl)
  call bbl_interfaces(nz, KD_ref, kdl, kdi)
  call check_columns(error, fx, c%Kd_lay, fx%GV%HZ_T_to_m2_s, kdl, "layer diffusivity with a tidal friction velocity", &
                     1.0e-9)
  call check_columns(error, fx, c%Kd_int, fx%GV%HZ_T_to_m2_s, kdi, &
                     "interface diffusivity with a tidal friction velocity", 1.0e-9)
  call bbl_reference(nz, dz_m, f_cor_mks, 0.3, E_eff, ttk, cap, KD_ref, kdl_mean)
  call check(error, maxval(abs(kdl_mean - kdl)) > 1.0e-3 * maxval(kdl), .true., &
             more="the tidal friction velocity changes the expected diffusivity")
  deallocate(c%fluxes%ustar_tidal)
  call finish(fx, c)
end subroutine test_bbl_ustar_tidal

!> The tidal friction velocity and the tidal dissipation at the bottom in the law of the wall mixing, with an energy
!! that is all used at the bottom interface: kw dz N2 = E exp(-f dz / ustar), where ustar is the sum of the friction
!! velocities of the mean flow, 0.006 m s-1, and of the tides, 0.004 m s-1, and the energy is the sum of half from the
!! mean flow and half from the tidal dissipation, which is in W m-2.
subroutine test_lotw_tidal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real, allocatable :: kdl(:), kdi(:) ! Expected diffusivities [m2 s-1]
  real :: E_eff, kw, rho0 ! The energy for mixing [m3 s-3], a diffusivity [m2 s-1] and the density [kg m-3]
  integer :: nz

  ! In add_LOTW_BBL_diffusivity, the square of the friction velocity in the numerator of the law of the wall
  ! diffusivity is taken before the tidal friction velocity is added, while the denominator includes it.  It is not
  ! clear whether that is intended, so the unconstrained law of the wall diffusivity with tides is not checked here;
  ! with the energy limiting the diffusivity, as here, only the decay of the energy depends on the friction velocity.
  call begin(fx, c, "sd_lotw_tidal", [character(len=60) :: 'USE_LOTW_BBL_DIFFUSIVITY = True', 'KD_MAX = 0.1', &
                                      'BBL_MIXING_MAX_DECAY = 0.0'])
  nz = fx%GV%ke
  allocate(kdl(nz), kdi(nz+1))
  call set_stratified(fx, c, N2_ref)
  E_eff = 1.0e-6
  rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  call set_bbl_forcing(fx, c, 0.006, 0.5 * E_eff / effic)
  allocate(c%fluxes%ustar_tidal(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  c%fluxes%ustar_tidal(:,:) = 0.004 * fx%US%m_to_Z * fx%US%T_to_s
  allocate(c%fluxes%BBL_tidal_dis(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  c%fluxes%BBL_tidal_dis(:,:) = (0.5 * (E_eff / effic) * rho0) * (fx%US%W_m2_to_RZ3_T3 * fx%US%Z_to_L**2)
  call run_driver(fx, c)
  kw = E_eff * exp(-(f_cor_mks / 0.01) * dz_m) / (dz_m * max(N2_ref, omega_s**2))
  call check(error, lotw_kd(nz, nz, 0.006, f_cor_mks, 0.41) > 10.0 * kw, .true., &
             more="the energy limits the law of the wall diffusivity")
  call check(error, abs(kw - E_eff * exp(-(f_cor_mks / 0.006) * dz_m) / (dz_m * N2_ref)) > 0.1 * kw, .true., &
             more="the tidal friction velocity changes the expected diffusivity")
  kdi(:) = KD_ref ; kdi(nz) = KD_ref + kw ; kdi(nz+1) = 0.0
  kdl(:) = KD_ref ; kdl(nz-1:nz) = KD_ref + 0.5 * kw
  ! The filling of the temperature changes the near-bottom stratification by a relative 1e-7.
  call check_columns(error, fx, c%Kd_int, fx%GV%HZ_T_to_m2_s, kdi, &
                     "interface diffusivity of the law of the wall with tides", 1.0e-6)
  call check_columns(error, fx, c%Kd_lay, fx%GV%HZ_T_to_m2_s, kdl, &
                     "layer diffusivity of the law of the wall with tides", 1.0e-6)
  deallocate(c%fluxes%ustar_tidal, c%fluxes%BBL_tidal_dis)
  call finish(fx, c)
end subroutine test_lotw_tidal

!> The law of the wall mixing in a column with no stratification.  With LOTW_BBL_USE_OMEGA (the default), the rotation
!! rate squared is used in place of N2, so a small energy is all used at the bottom interface, kw dz Omega2 =
!! E exp(-f dz / ustar).  Without it, the energy of a diffusivity is zero, so every interface where energy remains has
!! the diffusivity KD_MAX, and the energy is never used.  The column is very slightly unstable, with a temperature
!! that increases downward, so that N2 is exactly 0 at every interface, as the density differences are limited to be
!! non-negative; in a uniform column the vertical filling of the temperature leaves a stratification of the order of
!! round-off at some interfaces, which is enough for the law of the wall diffusivity to be used there.
subroutine test_lotw_unstratified(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real, allocatable :: kdl(:), kdi(:) ! Expected diffusivities [m2 s-1]
  real :: E_eff, ustar, kw ! The energy for mixing [m3 s-3], the friction velocity [m s-1] and a diffusivity [m2 s-1]
  integer :: nz, n

  ustar = 0.01 ; E_eff = 1.0e-9
  do n=1,2
    if (n == 1) then
      call begin(fx, c, "sd_lotw_unstrat1", [character(len=60) :: 'USE_LOTW_BBL_DIFFUSIVITY = True', &
                                             'KD_MAX = 0.1', 'BBL_MIXING_MAX_DECAY = 0.0'])
    else
      call begin(fx, c, "sd_lotw_unstrat2", [character(len=60) :: 'USE_LOTW_BBL_DIFFUSIVITY = True', &
                                             'KD_MAX = 0.1', 'BBL_MIXING_MAX_DECAY = 0.0', &
                                             'LOTW_BBL_USE_OMEGA = False'])
    endif
    nz = fx%GV%ke
    if (n == 1) allocate(kdl(nz), kdi(nz+1))
    call set_stratified(fx, c, -1.0e-8)
    call set_bbl_forcing(fx, c, ustar, E_eff / effic)
    call run_driver(fx, c)
    kdi(:) = KD_ref ; kdi(nz+1) = 0.0 ; kdl(:) = KD_ref
    if (n == 1) then
      kw = E_eff * exp(-(f_cor_mks / ustar) * dz_m) / (dz_m * omega_s**2)
      call check(error, lotw_kd(nz, nz, ustar, f_cor_mks, 0.41) > 10.0 * kw, .true., &
                 more="the energy limits the law of the wall diffusivity with Omega")
      kdi(nz) = KD_ref + kw ; kdl(nz-1:nz) = KD_ref + 0.5 * kw
    else
      kdi(2:nz) = KD_ref + 0.1
      kdl(2:nz-1) = KD_ref + 0.1 ; kdl(nz) = KD_ref + 0.05
    endif
    call check_columns(error, fx, c%Kd_int, fx%GV%HZ_T_to_m2_s, kdi, &
                       "interface diffusivity of the law of the wall without stratification, case "//to_str(n), 1.0e-9)
    call check_columns(error, fx, c%Kd_lay, fx%GV%HZ_T_to_m2_s, kdl, &
                       "layer diffusivity of the law of the wall without stratification, case "//to_str(n), 1.0e-9)
    call finish(fx, c)
  enddo
end subroutine test_lotw_unstratified

!> Set layers of the given thicknesses, uniformly in the horizontal, with a temperature that gives a uniform squared
!! buoyancy frequency at the interfaces, which are a distance 0.5 (h(k-1) + h(k)) apart, and a uniform salinity.
subroutine set_uneven(fx, c, hs, N2)
  type(test_fixture_type), intent(in)    :: fx    !< The model setup
  type(sd_case),           intent(inout) :: c     !< The state and structures of the test
  real,                    intent(in)    :: hs(:) !< The thickness of each layer [m]
  real,                    intent(in)    :: N2    !< The squared buoyancy frequency [s-2]
  real :: g, rho0   ! The gravitational acceleration [m s-2] and Boussinesq reference density [kg m-3]
  real :: dbuoy_dT  ! The change in buoyancy with temperature, 0.2 g / rho0 [m s-2 degC-1]
  real :: temp      ! The temperature of a layer [degC]
  integer :: k

  g = fx%GV%g_Earth_Z_T2 * (fx%US%Z_to_m * fx%US%s_to_T**2)
  rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  dbuoy_dT = 0.2 * g / rho0
  temp = 20.0
  do k=1,fx%GV%ke
    if (k > 1) temp = temp - (N2 / dbuoy_dT) * (0.5 * (hs(k-1) + hs(k)))
    c%h(:,:,k) = hs(k) * fx%GV%m_to_H
    c%T(:,:,k) = temp * fx%US%degC_to_C
    c%S(:,:,k) = 35.0 * fx%US%ppt_to_S
  enddo
end subroutine set_uneven

!> Bottom drag mixing with the simple estimate of the diffusivity from the energy, in layers of different thicknesses
!! with a uniform stratification at the interfaces.  The energy decays across half of the bottom layer and between the
!! centers of the layers, so by exp(-I2decay h(nz)) and then by exp(-I2decay (h(k) + h(k+1))), and the conversion of the
!! energy to diffusivity in a layer, 1 / (h (N2_lay + Omega2)), and the energy that it can use, h (N2_lay + Omega2)
!! KD_MAX, are those of its own thickness.  The layer above the bottom layer has the near-bottom N2, which is that of
!! the interfaces, and the layers above it have 0.25 N2 (h(k-1) + 2 h(k) + h(k+1)) / h(k), from the average of the
!! density differences of their interfaces divided by their thickness.
subroutine test_bbl_uneven(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real, parameter :: hs(5) = [50.0, 150.0, 80.0, 120.0, 60.0] ! The thicknesses of the layers [m]
  real, parameter :: kmax = 1.0e-2 ! KD_MAX [m2 s-1]
  real :: ttk(5), cap(5), kdl(5), kdi(6) ! Expected conversions [s2 m-1], limits [m3 s-3] and diffusivities [m2 s-1]
  real :: n2_lay(5) ! The squared buoyancy frequency of the layers [s-2]
  real :: E_eff, ustar ! The energy for mixing [m3 s-3] and the friction velocity [m s-1]
  integer :: nz, n, k

  call begin(fx, c, "sd_bbl_uneven", [character(len=60) :: 'BBL_MIXING_MAX_DECAY = 0.0', 'SIMPLE_TKE_TO_KD = True', &
                                      'KD_MAX = 1.0e-2'])
  nz = fx%GV%ke
  call check(error, nz, 5, more="the tests have five layers")
  if (nz /= 5) then ; call finish(fx, c) ; return ; endif
  call set_uneven(fx, c, hs, N2_ref)
  n2_lay(:) = N2_ref
  do k=2,nz-2 ; n2_lay(k) = 0.25 * N2_ref * ((hs(k-1) + 2.0 * hs(k)) + hs(k+1)) / hs(k) ; enddo
  do k=1,nz
    ttk(k) = 1.0 / (hs(k) * (n2_lay(k) + omega_s**2))
    cap(k) = hs(k) * (n2_lay(k) + omega_s**2) * kmax
  enddo
  ustar = 0.5
  do n=1,2
    ! An energy that is all used in the layer above the bottom layer, and one that fills it and spills into the next
    if (n == 1) then ; E_eff = 0.4 * cap(nz-1) ; else ; E_eff = 2.5 * cap(nz-1) ; endif
    call set_bbl_forcing(fx, c, ustar, E_eff / effic)
    call run_driver(fx, c)
    call bbl_reference_h(nz, hs, f_cor_mks / ustar, E_eff, ttk, cap, KD_ref, kdl)
    call bbl_interfaces(nz, KD_ref, kdl, kdi)
    call check_columns(error, fx, c%Kd_lay, fx%GV%HZ_T_to_m2_s, kdl, "layer diffusivity in uneven layers, case "// &
                       to_str(n), 1.0e-6)
    call check_columns(error, fx, c%Kd_int, fx%GV%HZ_T_to_m2_s, kdi, "interface diffusivity in uneven layers, case "// &
                       to_str(n), 1.0e-6)
    if (n == 2) then
      call check_real(error, kdl(nz-1), kmax, rel=.true., thr=1.0e-12, more="the second case fills the layer")
      call check(error, kdl(nz-2) > 2.0 * KD_ref, .true., more="the second case mixes the next layer up")
    endif
  enddo
  call finish(fx, c)
end subroutine test_bbl_uneven

!> The diffusivities that are given to the buoyancy flux diagnostics: the background diffusivity is KD at the interior
!! interfaces, and the bottom boundary layer diffusivity is the increment of the interface diffusivity from the bottom
!! drag mixing, so that the two add up to the interface diffusivity at the interior interfaces, with the drag scheme
!! and with the law of the wall, where it is the law of the wall diffusivity.
subroutine test_vbf_bbl_bkgnd(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real, allocatable :: ttk(:), cap(:), kdl(:), kdi(:) ! Expected conversions [s2 m-1], limits [m3 s-3] and Kd [m2 s-1]
  real, allocatable :: kbg(:), kbbl(:) ! The expected background and bottom boundary layer diffusivities [m2 s-1]
  real :: E_eff, ustar, hz ! The energy for mixing [m3 s-3], the friction velocity [m s-1] and [m2 s-1 H-1 Z-1 T]
  integer :: nz, i, j, k

  call begin(fx, c, "sd_vbf_drag", [character(len=60) :: 'BBL_MIXING_MAX_DECAY = 0.0'])
  nz = fx%GV%ke ; hz = fx%GV%HZ_T_to_m2_s
  allocate(ttk(nz), cap(nz), kdl(nz), kdi(nz+1), kbg(nz+1), kbbl(nz+1))
  allocate(c%VBF%Kd_BBL(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=-1.0)
  allocate(c%VBF%Kd_bkgnd(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=-1.0)
  call set_stratified(fx, c, N2_ref)
  call layered_limits(nz, N2_ref, dt_s, ttk, cap)
  ustar = 0.5 ; E_eff = cap(nz-1) + cap(nz-2) * 1.2
  call set_bbl_forcing(fx, c, ustar, E_eff / effic)
  call run_driver(fx, c)
  call bbl_reference(nz, dz_m, f_cor_mks, ustar, E_eff, ttk, cap, KD_ref, kdl)
  call bbl_interfaces(nz, KD_ref, kdl, kdi)
  kbg(:) = KD_ref ; kbg(1) = 0.0 ; kbg(nz+1) = 0.0
  kbbl(:) = 0.0 ; kbbl(2:nz) = kdi(2:nz) - KD_ref
  call check(error, maxval(kbbl) > 2.0 * KD_ref, .true., more="the drag case has bottom boundary layer mixing")
  call check_columns(error, fx, c%VBF%Kd_bkgnd, hz, kbg, "background diffusivity for the diagnostics", 1.0e-12)
  call check_columns(error, fx, c%VBF%Kd_BBL, hz, kbbl, "bottom drag diffusivity for the diagnostics", 1.0e-9)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec ; do K=2,nz
    call check_real(error, (c%VBF%Kd_bkgnd(i,j,K) + c%VBF%Kd_BBL(i,j,K)) * hz, c%Kd_int(i,j,K) * hz, &
                    rel=.true., thr=1.0e-12, more="the background and bottom drag diffusivities add up to the "// &
                    "interface diffusivity at interface "//to_str(K))
  enddo ; enddo ; enddo
  deallocate(c%VBF%Kd_BBL, c%VBF%Kd_bkgnd)
  call finish(fx, c)

  ! The law of the wall, with so much energy that every interior interface has the unconstrained diffusivity
  call begin(fx, c, "sd_vbf_lotw", [character(len=60) :: 'USE_LOTW_BBL_DIFFUSIVITY = True', 'KD_MAX = 0.1', &
                                    'BBL_MIXING_MAX_DECAY = 0.0'])
  allocate(c%VBF%Kd_BBL(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=-1.0)
  call set_stratified(fx, c, N2_ref)
  ustar = 0.01
  call set_bbl_forcing(fx, c, ustar, 1.0 / effic)
  call run_driver(fx, c)
  kbbl(:) = 0.0
  do K=2,nz ; kbbl(K) = lotw_kd(nz, K, ustar, f_cor_mks, 0.41) ; enddo
  call check_columns(error, fx, c%VBF%Kd_BBL, hz, kbbl, "law of the wall diffusivity for the diagnostics", 2.0e-6)
  deallocate(c%VBF%Kd_BBL)
  call finish(fx, c)
end subroutine test_vbf_bbl_bkgnd

!> Double diffusion via CVMix sets the extra diffusivities of temperature and salinity to those of the CVMix module,
!! for the columns of test_double_diffusion, and does not change the diffusivities of the layers and interfaces.
subroutine test_cvmix_ddiff(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real, allocatable :: KT2(:,:,:), KS2(:,:,:) ! The diffusivities from CVMix directly [H Z T-1 ~> m2 s-1]
  real, allocatable :: kdl(:), kdi(:) ! The expected layer and interface diffusivities [m2 s-1]
  integer :: nz, j

  call begin(fx, c, "sd_cvmix_ddiff", [character(len=60) :: 'BOTTOMDRAGLAW = False', 'USE_CVMIX_DDIFF = True'])
  nz = fx%GV%ke
  call check(error, c%CS%use_CVMix_ddiff, .true., more="USE_CVMIX_DDIFF turns on double diffusion via CVMix")
  call check(error, c%double_diffuse, .true., more="double diffusion via CVMix is reported to the caller")
  call set_ts_columns(fx, c, [1.0, 1.0, -0.5, -1.2], [0.2, 0.1, -0.5, -0.5])
  call run_driver(fx, c)
  allocate(KT2, mold=c%KdT) ; allocate(KS2, mold=c%KdS)
  KT2(:,:,:) = 0.0 ; KS2(:,:,:) = 0.0
  do j=fx%G%jsc,fx%G%jec
    call compute_ddiff_coeffs(c%h, c%tv, fx%G, fx%GV, fx%US, j, KT2, KS2, c%CS%CVMix_ddiff_csp)
  enddo
  call check(error, maxval(KS2) > 0.0, .true., more="CVMix gives a salinity double diffusivity for the columns")
  call check(error, maxval(KT2) > 0.0, .true., more="CVMix gives a temperature double diffusivity for the columns")
  call check_real(error, maxval(abs(c%KdT - KT2)), 0.0, thr=0.0, &
                  more="the extra temperature diffusivity is that of CVMix")
  call check_real(error, maxval(abs(c%KdS - KS2)), 0.0, thr=0.0, &
                  more="the extra salinity diffusivity is that of CVMix")
  allocate(kdl(nz), kdi(nz+1))
  kdl(:) = KD_ref ; kdi(:) = KD_ref ; kdi(nz+1) = 0.0
  call check_columns(error, fx, c%Kd_lay, fx%GV%HZ_T_to_m2_s, kdl, "layer diffusivity with CVMix double diffusion", &
                     1.0e-12)
  call check_columns(error, fx, c%Kd_int, fx%GV%HZ_T_to_m2_s, kdi, &
                     "interface diffusivity with CVMix double diffusion", 1.0e-12)
  call finish(fx, c)
end subroutine test_cvmix_ddiff

!> When the bottom drag diffusivity is added to the other diffusivities (BBL_MIXING_AS_MAX false), a layer can take
!! the energy that raises its diffusivity to maxTKE TKE_to_Kd, which is KD_MAX with the simple estimate of the
!! diffusivity from the energy, and the rest of the energy goes on to the layers above it.  So the diffusivity of the
!! layer above the bottom layer is min(KD + E ttk decay, KD_MAX) for an energy E that is 0.9, 1.1 and 1.5 times the
!! energy that gives KD_MAX, and the layer above it has the energy that is left, after its decay.  With 50 times that
!! energy, every layer from 2 to nz-1 is filled.
!!
!! #301: add_drag_diffusivity gives a full layer the excess energy over its limit,
!! (E + Kd_lay / TKE_to_Kd) - maxTKE, instead of the energy that it can still use, maxTKE - Kd_lay / TKE_to_Kd, and
!! takes the excess from the energy that goes on to the layers above.  The diffusivity of a layer drops from close to
!! KD_MAX to twice the background as the energy reaches the limit, so these checks fail until that is fixed.
subroutine test_bbl_add_full(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real, parameter :: frac(3) = [0.9, 1.1, 1.5] ! The energy relative to the energy that gives KD_MAX [nondim]
  real :: E_eff, ustar, ttk, kmax, ex, ex2 ! Energy [m3 s-3], friction velocity [m s-1], the conversion from energy to
                                           ! diffusivity [s2 m-1], KD_MAX and expected diffusivities [m2 s-1]
  real :: cap, decay, rest ! The energy that gives KD_MAX [m3 s-3], the decay to the layer above the bottom layer
                           ! [nondim] and the energy that is left after that layer [m3 s-3]
  integer :: nz, k, n

  kmax = 1.0e-2
  ttk = 1.0 / (dz_m * (N2_ref + omega_s**2))
  cap = dz_m * (N2_ref + omega_s**2) * kmax
  ustar = 1000.0
  decay = exp(-(f_cor_mks / ustar) * dz_m) * exp(-(f_cor_mks / ustar) * 2.0 * dz_m)
  call begin(fx, c, "sd_bbl_add_full", [character(len=60) :: 'BBL_MIXING_MAX_DECAY = 0.0', &
                                        'SIMPLE_TKE_TO_KD = True', 'KD_MAX = 1.0e-2', 'BBL_MIXING_AS_MAX = False'])
  nz = fx%GV%ke
  call set_stratified(fx, c, N2_ref)
  do n=1,3
    E_eff = frac(n) * cap
    call set_bbl_forcing(fx, c, ustar, E_eff / effic)
    call run_driver(fx, c)
    ex = min(KD_ref + E_eff * ttk * decay, kmax)
    rest = max(E_eff * decay - (cap - KD_ref / ttk), 0.0)
    ex2 = min(KD_ref + rest * exp(-(f_cor_mks / ustar) * 2.0 * dz_m) * ttk, kmax)
    call check_real(error, c%Kd_lay(fx%G%isc,fx%G%jsc,nz-1) * fx%GV%HZ_T_to_m2_s, ex, rel=.true., thr=1.0e-5, &
                    more="the diffusivity of the layer above the bottom layer with an energy of "// &
                    to_real(frac(n))//" times the limit (#301)")
    call check_real(error, c%Kd_lay(fx%G%isc,fx%G%jsc,nz-2) * fx%GV%HZ_T_to_m2_s, ex2, rel=.true., thr=1.0e-5, &
                    more="the diffusivity of the next layer up with an energy of "// &
                    to_real(frac(n))//" times the limit (#301)")
  enddo
  call set_bbl_forcing(fx, c, ustar, 50.0 * cap / effic)
  call run_driver(fx, c)
  do k=2,nz-1
    call check_real(error, c%Kd_lay(fx%G%isc,fx%G%jsc,k) * fx%GV%HZ_T_to_m2_s, kmax, rel=.true., thr=1.0e-5, &
                    more="layer "//to_str(k)//" is filled to KD_MAX by 50 times the energy (#301)")
  enddo
  call finish(fx, c)
end subroutine test_bbl_add_full

!> With double diffusion via CVMix, the double diffusivities of temperature and salinity that are given to the
!! buoyancy flux diagnostics, VBF%Kd_ddiff_T and VBF%Kd_ddiff_S, are those of CVMix, which set_diffusivity returns in
!! Kd_extra_T and Kd_extra_S.
!!
!! #302: set_diffusivity copies KT_extra and KS_extra into VBF%Kd_ddiff_T and VBF%Kd_ddiff_S in the
!! CVMix branch, but only the other double diffusion scheme (DOUBLE_DIFFUSION) sets those local arrays, so the
!! diagnostics get undefined values.  These checks fail until that is fixed.
subroutine test_cvmix_vbf(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real :: hz ! The conversion from [H Z T-1] to [m2 s-1]
  integer :: nz, i, j

  call begin(fx, c, "sd_cvmix_vbf", [character(len=60) :: 'BOTTOMDRAGLAW = False', 'USE_CVMIX_DDIFF = True'])
  nz = fx%GV%ke ; hz = fx%GV%HZ_T_to_m2_s
  allocate(c%VBF%Kd_ddiff_T(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=0.0)
  allocate(c%VBF%Kd_ddiff_S(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=0.0)
  call set_ts_columns(fx, c, [1.0, 1.0, -0.5, -1.2], [0.2, 0.1, -0.5, -0.5])
  call run_driver(fx, c)
  call check(error, maxval(c%KdS) > 0.0, .true., more="CVMix gives a salinity double diffusivity")
  call check(error, maxval(c%KdT) > 0.0, .true., more="CVMix gives a temperature double diffusivity")
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, c%VBF%Kd_ddiff_T(i,j,:) * hz, c%KdT(i,j,:) * hz, &
                          thr=1.0e-12*max(maxval(abs(c%KdT(i,j,:))) * hz, 1.0e-12), &
                          more="the temperature double diffusivity for the diagnostics is that of CVMix at i,j = "// &
                          to_str(i)//","//to_str(j)//" (#302)")
    call check_real_array(error, c%VBF%Kd_ddiff_S(i,j,:) * hz, c%KdS(i,j,:) * hz, &
                          thr=1.0e-12*max(maxval(abs(c%KdS(i,j,:))) * hz, 1.0e-12), &
                          more="the salinity double diffusivity for the diagnostics is that of CVMix at i,j = "// &
                          to_str(i)//","//to_str(j)//" (#302)")
  enddo ; enddo
  deallocate(c%VBF%Kd_ddiff_T, c%VBF%Kd_ddiff_S)
  call finish(fx, c)
end subroutine test_cvmix_vbf

end module MOM_set_diffusivity_tests
