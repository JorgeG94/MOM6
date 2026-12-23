! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the controlled forcing and the user-specified diffusivity in src/user.
!!
!! The grid of these tests is 400 x 300 km, with cell centers at x = -150, -50, 50 and 150 km and y = -100, 0 and
!! 100 km (set by the drivers), and 5 layers over a flat depth of 1000 m.  It is periodic in x, with walls to the
!! north and south.  Expected values are in MKS units, so that when the tests are run with dimensional rescaling they
!! check the unit conversions.  Some tests change the widths of the cells and put a land cell in the grid, and give
!! the shared grid back as it was when they are done.
!!
!! The cyclic controlled forcing is checked against a reference that is written here from the description of the
!! method: the anomalies are averaged in each of CTRL_FORCE_NUM_CYCLE bins of the year, while the time is in a bin
!! the correction at the end of the bin five bins earlier changes at a rate of rate * lambda times the change of the
!! average anomaly from that bin to the next one, and the corrective flux of a step is the time average over the
!! step of the linear interpolation between the corrections at the ends of the bins.  The reference is used where the
!! known bugs in the cyclic forcing have no effect.  collect_known_bug_tests has the cases where they do, which fail
!! on purpose until the bugs are fixed, and collect_diag_tests has a test of the diagnostics, which needs a driver
!! of its own.
!!
!! The controlled forcing is not called by any of the drivers of the model (the calls are commented out with
!! !#CTRL# in the solo and FMS_cap drivers), so the bugs that these tests find do not affect any current run.
module MOM_user_ctrl_tests

use MOM_EOS, only : EOS_type, EOS_init
use MOM_diag_mediator, only : diag_mediator_end
use MOM_grid, only : ocean_grid_type
use MOM_restart, only : MOM_restart_CS, restart_init, restart_end, set_initialized, query_initialized
use MOM_restart, only : copy_restart_var, save_restart
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real, remove_file
use MOM_time_manager, only : time_type, set_time, set_date, set_calendar_type, GREGORIAN, operator(+)
use MOM_variables, only : thermo_var_ptrs
use netcdf, only : nf90_open, nf90_close, nf90_inq_varid, nf90_inquire_variable, nf90_inquire_dimension
use netcdf, only : nf90_get_var, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

use MOM_controlled_forcing, only : apply_ctrl_forcing, register_ctrl_forcing_restarts, controlled_forcing_init
use MOM_controlled_forcing, only : controlled_forcing_end, ctrl_forcing_CS
use user_change_diffusivity, only : user_change_diff, user_change_diff_init, user_change_diff_end
use user_change_diffusivity, only : user_change_diff_CS

implicit none ; private

public :: collect_tests, collect_known_bug_tests, collect_diag_tests

character(len=60), parameter :: eos_params(4) = [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8'] !< The parameters of the linear equation of state

! The parameters of the runs that are compared with the reference, which are also written in ref_params
real, parameter :: heat_int_rate = 1.0e-7 !< CTRL_FORCE_HEAT_INT_RATE in the reference runs [s-1]
real, parameter :: prec_int_rate = 2.0e-7 !< CTRL_FORCE_PREC_INT_RATE in the reference runs [s-1]
real, parameter :: heat_cyc_rate = 1.0e-6 !< CTRL_FORCE_HEAT_CYC_RATE in the reference runs [s-1]
real, parameter :: prec_cyc_rate = 1.5e-6 !< CTRL_FORCE_PREC_CYC_RATE in the reference runs [s-1]
real, parameter :: lam_heat = 20.0        !< CTRL_FORCE_LAMDA_HEAT in the reference runs [W m-2 degC-1]
real, parameter :: lam_prec = 1.0e-4      !< CTRL_FORCE_LAMDA_PREC in the reference runs [kg m-2 s-1]
real, parameter :: lam_cyc_heat = 10.0    !< CTRL_FORCE_LAMDA_CYC_HEAT in the reference runs [W m-2 degC-1]
character(len=40), parameter :: ref_params(7) = [character(len=40) :: &
    'CTRL_FORCE_HEAT_INT_RATE = 1.0e-7', 'CTRL_FORCE_PREC_INT_RATE = 2.0e-7', &
    'CTRL_FORCE_HEAT_CYC_RATE = 1.0e-6', 'CTRL_FORCE_PREC_CYC_RATE = 1.5e-6', &
    'CTRL_FORCE_LAMDA_HEAT = 20.0', 'CTRL_FORCE_LAMDA_PREC = 1.0e-4', &
    'CTRL_FORCE_LAMDA_CYC_HEAT = 10.0'] !< The parameters of the reference runs, but for the number of cycles,
                                        !! the smoothing, CTRL_FORCE_INTEGRATED and CTRL_FORCE_LAMDA_CYC_PREC
!> The tolerance of the fluxes and restart fields of the runs that are compared with the reference, relative to
!! the largest magnitude of the expected values [nondim].  The differences are round-off, which accumulates over the
!! 830 steps of a run.
real, parameter :: ref_rtol = 1.0e-11
!> The widths of the four columns of cells in the tests with uneven cells, relative to 100 km [nondim]
real, parameter :: col_scale(0:3) = [1.0, 0.6, 1.5, 0.8]
!> The heights of the three rows of cells in the tests with uneven cells, relative to 100 km [nondim]
real, parameter :: row_scale(0:2) = [1.2, 0.7, 1.0]
integer, parameter :: land_i = 2 !< The column of the land cell in the tests with uneven cells, from 0
integer, parameter :: land_j = 1 !< The row of the land cell in the tests with uneven cells, from 0
integer, parameter :: diag_post_secs = 172800 !< The time of the last post in the test of the diagnostics [s]

!> The settings of a run of the cyclic and integrated controlled forcing that is compared with the reference
type :: ref_case
  character(len=40) :: name = "user_ctrl_ref" !< The name of the parameter file of the run
  character(len=60) :: label = ""   !< A prefix for the failure messages, such as the issue that a case shows
  integer :: ncyc = 73              !< The number of cycles (bins) per year
  integer :: nsteps = 830           !< The number of daily steps
  integer :: start_sec = 43200      !< The time of the first step after 2001-01-01 00:00 [s]
  logical :: integrated = .false.   !< If true, the integrated forcing is also on
  real :: smooth_len = 0.0          !< The smoothing length scale [m]
  real :: lam_cyc_prec = 1.0e-4     !< CTRL_FORCE_LAMDA_CYC_PREC [kg m-2 s-1]
  logical :: uneven = .false.       !< If true, the cells are uneven and one of them is land
  logical :: quiet_start = .true.   !< If true, there are no anomalies in the first 10 days, so the first two bins
                                    !! have the same averages
  logical :: check_restart = .false. !< If true, check the cyclic restart fields at the end
  logical :: check_avg_SSS = .false. !< If true, check the restart field avg_SSS at the end (#55)
end type ref_case

!> The state of the reference for the controlled forcing, on the 4 x 3 cells of the grid, in MKS units
type :: ctrl_ref
  integer :: ncyc = 0                !< The number of cycles (bins) per year
  logical :: integrated = .false.    !< If true, the integrated forcing is on
  real :: Len2 = 0.0                 !< The square of the smoothing length scale [m2]
  real :: lam_cyc_prec = 0.0         !< The constant of the cyclic precipitation [kg m-2 s-1]
  real :: dx(0:3) = 1.0e5            !< The widths of the columns of cells [m]
  real :: dy(0:2) = 1.0e5            !< The heights of the rows of cells [m]
  logical :: ocean(0:3,0:2) = .true. !< True for ocean cells, false for land
  real :: h0(0:3,0:2) = 0.0          !< The integrated corrective heat flux [W m-2]
  real :: p0(0:3,0:2) = 0.0          !< The integrated corrective precipitation [kg m-2 s-1]
  real, allocatable :: ch(:,:,:)     !< The cyclic heat flux corrections at the ends of the bins [W m-2]
  real, allocatable :: cp(:,:,:)     !< The cyclic precipitation corrections at the ends of the bins [kg m-2 s-1]
  real, allocatable :: sum_t(:,:,:)  !< The time integrals of the temperature anomalies in the bins [degC s]
  real, allocatable :: sum_s(:,:,:)  !< The time integrals of the salinity anomalies in the bins [ppt s]
  real, allocatable :: sum_m(:,:,:)  !< The time integrals of the mean salinity in the bins [ppt s]
  real, allocatable :: btime(:)      !< The time in the bins [s]
  integer, allocatable :: babs(:)    !< The number of the bin, counted from the start of 2001, whose integrals
                                     !! are stored for each bin of the year, or a negative value if none
  integer :: klast = -1              !< The number of the bin in which the last step started
end type ctrl_ref

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("added diffusivity is limited to the latitude and density ranges", test_change_diff), &
    new_unittest("added diffusivity with absolute latitude and filled temperature and salinity", &
        test_change_diff_abs), &
    new_unittest("added diffusivity with the full Wright equation of state at the reference pressure", &
        test_change_diff_wright), &
    new_unittest("controlled forcing registers its restart fields", test_ctrl_restarts), &
    new_unittest("the integrated restart fields hold the corrective fluxes", test_ctrl_restart_values), &
    new_unittest("integrated controlled forcing accumulates anomalies", test_ctrl_integrated), &
    new_unittest("integrated controlled forcing smooths the correction", test_ctrl_smoothing), &
    new_unittest("cyclic controlled forcing responds linearly to anomalies", test_ctrl_cyclic), &
    new_unittest("cyclic controlled forcing with 73 cycles matches the reference", test_ctrl_cyclic_reference), &
    new_unittest("integrated and cyclic forcing with smoothing on uneven cells and land match the reference", &
        test_ctrl_full_reference) ]
end subroutine collect_tests

!> Collect the tests that check the correct behavior where the cyclic controlled forcing has known bugs.  These tests
!! fail on purpose until the bugs are fixed.
subroutine collect_known_bug_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("cyclic precipitation uses CTRL_FORCE_LAMDA_CYC_PREC (#382)", &
        test_bug_lam_cyc_prec), &
    new_unittest("the second part of a step that crosses into a bin is applied for its own length "// &
        "(#383)", test_bug_uneven_split), &
    new_unittest("the first correction after a cold start is applied (#383)", &
        test_bug_first_update), &
    new_unittest("a step that starts on the boundary of a bin updates the correction of its own bin "// &
        "(#383)", test_bug_boundary_start), &
    new_unittest("the restart field avg_SSS holds the average mean salinity (#55)", test_bug_avg_SSS) ]
end subroutine collect_known_bug_tests

!> Collect the test of the diagnostics, which is run by a driver that requests them
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("the diagnostics Ctrl_heat and Ctrl_prec are the integrated corrective fluxes", &
                         test_ctrl_diagnostics) ]
end subroutine collect_diag_tests

!> The weight of a value in a range that rises from zero at the first of four values to one at the second, stays at one
!! to the third and falls to zero at the fourth, with cubic transitions x^2 (3 - 2 x) whose derivatives are zero at
!! their ends.
real function ramp4(val, r)
  real, intent(in) :: val  !< The value [a]
  real, intent(in) :: r(4) !< The four values that define the range [a]
  real :: x ! The fraction of the way through a transition [nondim]

  ramp4 = 0.0
  if ((val > r(1)) .and. (val < r(4))) then
    if (val < r(2)) then
      x = (val - r(1)) / (r(2) - r(1)) ; ramp4 = x**2 * (3.0 - 2.0*x)
    elseif (val > r(3)) then
      x = (r(4) - val) / (r(4) - r(3)) ; ramp4 = x**2 * (3.0 - 2.0*x)
    else
      ramp4 = 1.0
    endif
  endif
end function ramp4

!> The in-situ density of sea water from the full-range fit of Wright (1997, J. Atmos. Ocean. Tech., 14, 735-740),
!! (p + p0) / (lambda + alpha0 (p + p0)), with the coefficients of its Table 1 for potential temperature [kg m-3]
real function wright_full_density(T, S, p)
  real, intent(in) :: T !< The potential temperature [degC]
  real, intent(in) :: S !< The salinity [PSU]
  real, intent(in) :: p !< The pressure [Pa]
  real :: al0    ! The specific volume at zero lambda [m3 kg-1]
  real :: p0     ! The pressure offset [Pa]
  real :: lambda ! The sound speed squared at zero alpha [m2 s-2]

  al0 = 7.133718e-4 + 2.724670e-7*T - 1.646582e-7*S
  p0 = 5.613770e8 + 3.600337e6*T - 3.727194e4*T**2 + 1.660557e2*T**3 + 6.844158e5*S - 8.389457e3*T*S
  lambda = 1.609893e5 + 8.427815e2*T - 6.931554*T**2 + 3.869318e-2*T**3 - 1.664201e2*S - 2.765195*T*S
  wright_full_density = (p + p0) / (lambda + al0*(p + p0))
end function wright_full_density

!> The diffusivity added in a range of latitudes and densities, which is Kd_add times the product of the weight of
!! the latitude and that of the density.  Layers at densities of 1020 to 1028 kg m-3, at 2 kg m-3 intervals, and the
!! interfaces between them, which are at the mean densities, are limited to the density range 1019.5, 1021.5, 1026.5,
!! 1028.5, and latitudes of the 3 rows of cells, -100, 0 and 100 degrees (here km) are limited by the latitude range of
!! -120, -80, 20 and 80, so the row at 0 has the full latitude weight, that at -100 has 0.5, and that at 100 has none.
!! The top and bottom interfaces have no diffusivity changes, and the diffusivity that is stored for diagnostics
!! matches the interface change.
subroutine test_change_diff(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(user_change_diff_CS), pointer :: CS => NULL() ! The control structure
  type(user_change_diff_CS), pointer :: CS_kept => NULL() ! The control structure before initializing it again
  real, allocatable, target :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real, allocatable :: h(:,:,:) ! Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: Kd_lay(:,:,:), Kd_int(:,:,:) ! Diffusivities [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real, pointer :: Kd_add(:,:,:) => NULL() ! The added interface diffusivity [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real :: rho(5), lat_fn, rho_fn, want, to_mks ! Densities [kg m-3], weights [nondim], an expected diffusivity
                                               ! [m2 s-1] and the conversion to MKS [m2 s-1 T Z-1 H-1 ~> 1]
  integer :: i, j, k

  call test_fixture_init(fx, "user_ctrl_kd", ([character(len=60) :: eos_params, 'USER_KD_ADD = 0.5', &
                         'USER_KD_ADD_LAT_RANGE = -120.0, -80.0, 20.0, 80.0', &
                         'USER_KD_ADD_RHO_RANGE = 1019.5, 1021.5, 1026.5, 1028.5']))
  call EOS_init(fx%PF, EOS, fx%US) ; tv%eqn_of_state => EOS ; tv%P_Ref = 0.0
  allocate(T(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), S(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5))
  do k=1,5 ; T(:,:,k) = (40.0 - 10.0*real(k-1)) * fx%US%degC_to_C ; enddo
  S(:,:,:) = 35.0 * fx%US%ppt_to_S
  tv%T => T ; tv%S => S
  rho = [1020.0, 1022.0, 1024.0, 1026.0, 1028.0]
  to_mks = 1.0 / fx%GV%m2_s_to_HZ_T
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=200.0*fx%GV%m_to_H)
  allocate(Kd_lay(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.1*fx%GV%m2_s_to_HZ_T)
  allocate(Kd_int(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6), source=0.1*fx%GV%m2_s_to_HZ_T)
  allocate(Kd_add(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6), source=-1.0)
  call user_change_diff_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call user_change_diff(h, tv, fx%G, fx%GV, fx%US, CS, Kd_lay=Kd_lay, Kd_int=Kd_int, Kd_int_add=Kd_add)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    lat_fn = ramp4(fx%G%geoLatT(i,j), [-120.0, -80.0, 20.0, 80.0])
    do k=1,5
      rho_fn = ramp4(rho(k), [1019.5, 1021.5, 1026.5, 1028.5])
      want = 0.1 + 0.5*rho_fn*lat_fn
      call check_real(error, Kd_lay(i,j,k)*to_mks, want, thr=1.0e-12, rel=.true., &
                      more="Kd change: layer diffusivity is the sum of the original and added [m2 s-1]")
    enddo
    call check_real(error, Kd_int(i,j,1)*to_mks, 0.1, thr=1.0e-12, rel=.true., &
                    more="Kd change: the top interface is unchanged")
    call check_real(error, Kd_int(i,j,6)*to_mks, 0.1, thr=1.0e-12, rel=.true., &
                    more="Kd change: the bottom interface is unchanged")
    call check_real(error, Kd_add(i,j,1)*to_mks, 0.0, thr=0.0, more="Kd change: nothing is stored at the top")
    do k=2,5
      rho_fn = ramp4(0.5*(rho(k-1) + rho(k)), [1019.5, 1021.5, 1026.5, 1028.5])
      want = 0.5*rho_fn*lat_fn
      call check_real(error, Kd_int(i,j,k)*to_mks, 0.1 + want, thr=1.0e-12, rel=.true., &
                      more="Kd change: interface diffusivity is the sum of the original and added [m2 s-1]")
      call check_real(error, Kd_add(i,j,k)*to_mks, want, thr=1.0e-12*0.5, &
                      more="Kd change: the stored added diffusivity is the interface change [m2 s-1]")
    enddo
  enddo ; enddo
  ! The latitude weights of the rows are 0.5, 1 and 0.
  call check_real(error, Kd_add(fx%G%isc,fx%G%jsc+1,3)*to_mks, 0.5, thr=1.0e-12, rel=.true., &
                  more="Kd change: full diffusivity is added at the center row [m2 s-1]")
  call check_real(error, Kd_add(fx%G%isc,fx%G%jsc,3)*to_mks, 0.25, thr=1.0e-12, rel=.true., &
                  more="Kd change: half is added at the row on the edge of the ramp [m2 s-1]")
  call check_real(error, Kd_add(fx%G%isc,fx%G%jec,3)*to_mks, 0.0, thr=1.0e-12*0.5, &
                  more="Kd change: none is added outside of the range of latitudes [m2 s-1]")

  ! With only one of the diffusivities, only that one is changed.
  Kd_lay(:,:,:) = 0.0 ; Kd_int(:,:,:) = 0.0
  call user_change_diff(h, tv, fx%G, fx%GV, fx%US, CS, Kd_lay=Kd_lay)
  call check(error, all(Kd_int == 0.0) .and. (maxval(Kd_lay) > 0.0), &
      more="Kd change: only the layer diffusivity changes")
  Kd_lay(:,:,:) = 0.0
  call user_change_diff(h, tv, fx%G, fx%GV, fx%US, CS, Kd_int=Kd_int)
  call check(error, all(Kd_lay == 0.0) .and. (maxval(Kd_int) > 0.0), &
      more="Kd change: only the interface diffusivity changes")
  ! Initializing again with the control structure in place only warns and keeps the structure.  The warning names
  ! diabatic_entrain_init rather than user_change_diff_init (#385).
  CS_kept => CS
  call user_change_diff_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call check(error, associated(CS, CS_kept), more="Kd change: a second initialization keeps the control structure")
  call user_change_diff_end(CS)
  call check(error, associated(CS), .false., more="Kd change: the control structure is deallocated")
  call test_fixture_end(fx)
end subroutine test_change_diff

!> With the absolute value of latitude, the rows at -100 and 100 degrees are both inside the latitude range of 50, 80,
!! 120 and 150 degrees and have the full weight, and the center row has none.  When temperature and salinity with
!! massless layers filled in are given, the densities are calculated from them and not from the thermodynamic state, so
!! for temperatures in reverse order the diffusivity is also in reverse order.
subroutine test_change_diff_abs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(user_change_diff_CS), pointer :: CS => NULL() ! The control structure
  real, allocatable, target :: T(:,:,:), S(:,:,:), Tf(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real, allocatable :: h(:,:,:) ! Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: Kd_lay(:,:,:) ! Diffusivities [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real :: rho(5), want ! Densities [kg m-3] and an expected diffusivity [m2 s-1]
  integer :: j, k

  call test_fixture_init(fx, "user_ctrl_kd_abs", ([character(len=60) :: eos_params, 'USER_KD_ADD = 0.5', &
                         'USER_KD_ADD_LAT_RANGE = 50.0, 80.0, 120.0, 150.0', 'USER_KD_ADD_USE_ABS_LAT = True', &
                         'USER_KD_ADD_RHO_RANGE = 1019.5, 1021.5, 1026.5, 1028.5']))
  call EOS_init(fx%PF, EOS, fx%US) ; tv%eqn_of_state => EOS ; tv%P_Ref = 0.0
  allocate(T(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), S(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5))
  allocate(Tf(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5))
  do k=1,5
    T(:,:,k) = (40.0 - 10.0*real(k-1)) * fx%US%degC_to_C ; Tf(:,:,k) = 10.0*real(k-1) * fx%US%degC_to_C
  enddo
  S(:,:,:) = 35.0 * fx%US%ppt_to_S
  tv%T => T ; tv%S => S
  rho = [1020.0, 1022.0, 1024.0, 1026.0, 1028.0]
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=200.0*fx%GV%m_to_H)
  allocate(Kd_lay(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  call user_change_diff_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call user_change_diff(h, tv, fx%G, fx%GV, fx%US, CS, Kd_lay=Kd_lay)
  do j=fx%G%jsc,fx%G%jec ; do k=1,5
    want = 0.5 * ramp4(rho(k), [1019.5, 1021.5, 1026.5, 1028.5])
    if (j == fx%G%jsc+1) want = 0.0
    call check_real(error, Kd_lay(fx%G%isc,j,k)/fx%GV%m2_s_to_HZ_T, want, thr=1.0e-12*0.5, &
                    more="Kd change: with the absolute latitude, the outer rows have the full latitude weight [m2 s-1]")
  enddo ; enddo
  Kd_lay(:,:,:) = 0.0
  call user_change_diff(h, tv, fx%G, fx%GV, fx%US, CS, Kd_lay=Kd_lay, T_f=Tf, S_f=S)
  do k=1,5
    want = 0.5 * ramp4(rho(6-k), [1019.5, 1021.5, 1026.5, 1028.5])
    call check_real(error, Kd_lay(fx%G%isc,fx%G%jsc,k)/fx%GV%m2_s_to_HZ_T, want, thr=1.0e-12*0.5, &
                    more="Kd change: the densities are those of the filled temperature and salinity [m2 s-1]")
  enddo
  call user_change_diff_end(CS)
  call test_fixture_end(fx)
end subroutine test_change_diff_abs

!> With the full Wright equation of state the densities depend on the pressure, so the densities that the added
!! diffusivity depends on are those at the reference pressure, here 2e7 Pa, at which the densities of the layers,
!! 1031 to 1037 kg m-3, are about 9 kg m-3 above those at the surface, which are all outside of the density range of
!! 1031, 1033.5, 1035 and 1037 kg m-3.  The temperatures and salinities differ between the columns and the layers, and
!! the filled ones that are given differ from those of the thermodynamic state by 3 degC and -0.6 ppt, so each of
!! them selects its own density weight.  With the absolute latitude and the latitude range 80, 120, 130 and 160, the
!! rows at -100 and 100 have the weight 0.5 and the center row none, for the interfaces as well as for the layers.  The
!! expected densities are from the formula of Wright (1997), written here.
subroutine test_change_diff_wright(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(user_change_diff_CS), pointer :: CS => NULL() ! The control structure
  real, allocatable, target :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real, allocatable :: Tf(:,:,:), Sf(:,:,:) ! Filled temperature [C ~> degC] and salinity [S ~> ppt]
  real, allocatable :: h(:,:,:) ! Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: Kd_lay(:,:,:), Kd_int(:,:,:) ! Diffusivities [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real, pointer :: Kd_add(:,:,:) => NULL() ! The added interface diffusivity [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real :: rho_f(5), rho_s(5) ! The densities of the layers from the filled and state values [kg m-3]
  real :: t_f, s_f ! A filled temperature [degC] and salinity [ppt]
  real :: lat_fn, want, to_mks ! A latitude weight [nondim], an expected added diffusivity [m2 s-1] and the
                               ! conversion to MKS [m2 s-1 T Z-1 H-1 ~> 1]
  real, parameter :: p_ref = 2.0e7 ! The reference pressure [Pa]
  real, parameter :: rho_range(4) = [1031.0, 1033.5, 1035.0, 1037.0] ! The density range [kg m-3]
  real, parameter :: kd_scale = 0.3 ! USER_KD_ADD [m2 s-1]
  integer :: i, j, k, n_ramp

  call test_fixture_init(fx, "user_ctrl_kd_wright", ([character(len=60) :: 'EQN_OF_STATE = "WRIGHT_FULL"', &
                         'USER_KD_ADD = 0.3', 'USER_KD_ADD_LAT_RANGE = 80.0, 120.0, 130.0, 160.0', &
                         'USER_KD_ADD_USE_ABS_LAT = True', 'USER_KD_ADD_RHO_RANGE = 1031.0, 1033.5, 1035.0, 1037.0']))
  call EOS_init(fx%PF, EOS, fx%US) ; tv%eqn_of_state => EOS ; tv%P_Ref = p_ref * fx%US%Pa_to_RL2_T2
  associate (G => fx%G)
    allocate(T(G%isd:G%ied, G%jsd:G%jed, 5), S(G%isd:G%ied, G%jsd:G%jed, 5))
    allocate(Tf(G%isd:G%ied, G%jsd:G%jed, 5), Sf(G%isd:G%ied, G%jsd:G%jed, 5))
    do k=1,5 ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
      t_f = 25.0 - 5.0*real(k-1) - real(i - G%isc) ; s_f = 34.0 + 0.25*real(k-1) + 0.1*real(i - G%isc)
      Tf(i,j,k) = t_f * fx%US%degC_to_C ; Sf(i,j,k) = s_f * fx%US%ppt_to_S
      T(i,j,k) = (t_f + 3.0) * fx%US%degC_to_C ; S(i,j,k) = (s_f - 0.6) * fx%US%ppt_to_S
    enddo ; enddo ; enddo
    tv%T => T ; tv%S => S
    to_mks = 1.0 / fx%GV%m2_s_to_HZ_T
    allocate(h(G%isd:G%ied, G%jsd:G%jed, 5), source=200.0*fx%GV%m_to_H)
    allocate(Kd_lay(G%isd:G%ied, G%jsd:G%jed, 5), source=0.1*fx%GV%m2_s_to_HZ_T)
    allocate(Kd_int(G%isd:G%ied, G%jsd:G%jed, 6), source=0.1*fx%GV%m2_s_to_HZ_T)
    allocate(Kd_add(G%isd:G%ied, G%jsd:G%jed, 6), source=-1.0)
    call user_change_diff_init(fx%Time, G, fx%GV, fx%US, fx%PF, fx%diag, CS)
    call user_change_diff(h, tv, G, fx%GV, fx%US, CS, Kd_lay=Kd_lay, Kd_int=Kd_int, T_f=Tf, S_f=Sf, &
                          Kd_int_add=Kd_add)
    n_ramp = 0
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      lat_fn = ramp4(abs(G%geoLatT(i,j)), [80.0, 120.0, 130.0, 160.0])
      call check_real(error, lat_fn, merge(0.0, 0.5, j == G%jsc+1), thr=0.0, &
                      more="Kd Wright: the latitude weights of the rows are 0.5, 0 and 0.5")
      do k=1,5
        rho_f(k) = wright_full_density(25.0 - 5.0*real(k-1) - real(i - G%isc), &
                                       34.0 + 0.25*real(k-1) + 0.1*real(i - G%isc), p_ref)
        want = kd_scale * ramp4(rho_f(k), rho_range) * lat_fn
        if ((want > 0.0) .and. (want < kd_scale*lat_fn)) n_ramp = n_ramp + 1
        call check_real(error, Kd_lay(i,j,k)*to_mks, 0.1 + want, thr=1.0e-12, rel=.true., &
                        more="Kd Wright: the layer diffusivity is added for the filled densities at P_Ref [m2 s-1]")
      enddo
      call check_real(error, Kd_int(i,j,1)*to_mks, 0.1, thr=1.0e-12, rel=.true., &
                      more="Kd Wright: the top interface is unchanged")
      call check_real(error, Kd_int(i,j,6)*to_mks, 0.1, thr=1.0e-12, rel=.true., &
                      more="Kd Wright: the bottom interface is unchanged")
      do k=2,5
        want = kd_scale * ramp4(0.5*(rho_f(k-1) + rho_f(k)), rho_range) * lat_fn
        call check_real(error, Kd_int(i,j,k)*to_mks, 0.1 + want, thr=1.0e-12, rel=.true., &
                        more="Kd Wright: the interface diffusivity uses the absolute latitude and the mean "// &
                        "filled density at P_Ref [m2 s-1]")
        call check_real(error, Kd_add(i,j,k)*to_mks, want, thr=1.0e-12*kd_scale, &
                        more="Kd Wright: the stored added diffusivity is the interface change [m2 s-1]")
      enddo
    enddo ; enddo
    ! Some of the layers are on the ramps of the density range, so the weights depend on the exact densities.
    call check(error, n_ramp >= 8, more="Kd Wright: at least 8 layers have partial density weights")

    ! Without the filled temperature and salinity the densities are those of the thermodynamic state.
    Kd_int(:,:,:) = 0.0
    call user_change_diff(h, tv, G, fx%GV, fx%US, CS, Kd_int=Kd_int)
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      lat_fn = ramp4(abs(G%geoLatT(i,j)), [80.0, 120.0, 130.0, 160.0])
      do k=1,5
        rho_s(k) = wright_full_density(28.0 - 5.0*real(k-1) - real(i - G%isc), &
                                       33.4 + 0.25*real(k-1) + 0.1*real(i - G%isc), p_ref)
      enddo
      do k=2,5
        want = kd_scale * ramp4(0.5*(rho_s(k-1) + rho_s(k)), rho_range) * lat_fn
        call check_real(error, Kd_int(i,j,k)*to_mks, want, thr=1.0e-12*kd_scale, &
                        more="Kd Wright: the interface diffusivity uses the state densities at P_Ref [m2 s-1]")
      enddo
    enddo ; enddo
  end associate
  call user_change_diff_end(CS)
  call test_fixture_end(fx)
end subroutine test_change_diff_wright

!> The restart fields of the controlled forcing are registered when it is turned on, those of the integrated corrective
!! heat and precipitation when the integrated forcing is on, and the periodic ones, and an averaging time, when there
!! are cycles.  A field that is registered can be marked as initialized, which is not true of a name that is not in the
!! restart file.  Nothing is registered, and no control structure is allocated, when the controlled forcing is off.
!! The cyclic forcing does not work with fewer than 7 cycles (#384); the 4 cycles here are only
!! registered, and no values are computed with them.  The values of the restart fields are checked by
!! test_ctrl_restart_values and the tests that compare with the reference.
subroutine test_ctrl_restarts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ctrl_forcing_CS), pointer :: CS => NULL() ! The control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart control structure
  character(len=20) :: names(8) ! The names of the restart fields
  integer :: n, m

  names = [character(len=20) :: "Ctrl_heat", "Ctrl_precip", "Ctrl_heat_cycle", "Ctrl_precip_cycle", "avg_time", &
           "avg_SST_anom", "avg_SSS_anom", "avg_SSS"]
  do m=1,3
    select case (m)
      case (1)
        call test_fixture_init(fx, "user_ctrl_restart", [character(len=60) :: 'CONTROLLED_FORCING = True', &
                               'CTRL_FORCE_INTEGRATED = True', 'CTRL_FORCE_NUM_CYCLE = 4'])
      case (2)
        call test_fixture_init(fx, "user_ctrl_restart2", [character(len=60) :: 'CONTROLLED_FORCING = True', &
                               'CTRL_FORCE_INTEGRATED = True', 'CTRL_FORCE_NUM_CYCLE = 0'])
      case default
        call test_fixture_init(fx, "user_ctrl_restart3", [character(len=60) :: 'CONTROLLED_FORCING = False'])
    end select
    CS => NULL()
    call restart_init(fx%PF, restart_CS)
    call register_ctrl_forcing_restarts(fx%G, fx%US, fx%PF, CS, restart_CS)
    if (m == 3) then
      call check(error, associated(CS), .false., more="controlled forcing: no control structure when it is off")
    else
      call check(error, associated(CS), more="controlled forcing: a control structure when it is on")
    endif
    do n=1,8
      call check(error, query_initialized(trim(names(n)), restart_CS), .false., &
                 more="controlled forcing: "//trim(names(n))//" is not initialized before it is set")
      call set_initialized(trim(names(n)), restart_CS)
      select case (m)
        case (1) ; call check(error, query_initialized(trim(names(n)), restart_CS), .true., &
                              more="controlled forcing: "//trim(names(n))//" is registered with cycles and integration")
        case (2) ; call check(error, query_initialized(trim(names(n)), restart_CS), n <= 2, &
                              more="controlled forcing: only the integrated fields "//trim(names(n))//" are registered")
        case default ; call check(error, query_initialized(trim(names(n)), restart_CS), .false., &
                                  more="controlled forcing: nothing is registered when it is off")
      end select
    enddo
    if (m == 1) then
      call controlled_forcing_init(fx%Time, fx%G, fx%US, fx%PF, fx%diag, CS)
      call controlled_forcing_end(CS)
      call check(error, associated(CS), .false., more="controlled forcing: the control structure is deallocated")
    endif
    call restart_end(restart_CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_ctrl_restarts

!> Read a variable from a netCDF file into a flat array, or return an empty array if it can not be read
subroutine read_nc_var(filename, name, values)
  character(len=*),  intent(in)  :: filename  !< The name of the file
  character(len=*),  intent(in)  :: name      !< The name of the variable
  real, allocatable, intent(out) :: values(:) !< The values in the order of the file [a]
  integer :: ncid, vid, nd, d, n, ierr ! A file, a variable, its number of dimensions, a dimension, a size and an error
  integer :: dimids(8), lens(8) ! The dimensions of the variable and their sizes

  allocate(values(0))
  ierr = nf90_open(filename, nf90_nowrite, ncid)
  if (ierr /= nf90_noerr) return
  ierr = nf90_inq_varid(ncid, name, vid)
  if (ierr == nf90_noerr) ierr = nf90_inquire_variable(ncid, vid, ndims=nd, dimids=dimids)
  if (ierr == nf90_noerr) then
    n = 1
    do d=1,nd
      ierr = nf90_inquire_dimension(ncid, dimids(d), len=lens(d)) ; n = n * lens(d)
    enddo
    deallocate(values) ; allocate(values(n), source=0.0)
    ierr = nf90_get_var(ncid, vid, values, start=[(1, d=1,nd)], count=lens(1:nd))
    if (ierr /= nf90_noerr) then
      deallocate(values) ; allocate(values(0))
    endif
  endif
  ierr = nf90_close(ncid)
end subroutine read_nc_var

!> The restart fields Ctrl_heat and Ctrl_precip hold the integrated corrective heat flux and precipitation, which are
!! the fluxes that the integrated forcing returns when it is the only forcing, in W m-2 and kg m-2 s-1 in the file.
!! The fields are written with save_restart and read back from the file by name.  The cyclic restart fields can not be
!! written by save_restart with the FMS2 infrastructure (#155), so their values are checked in memory by
!! test_ctrl_cyclic_reference and test_ctrl_full_reference.
subroutine test_ctrl_restart_values(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ctrl_forcing_CS), pointer :: CS => NULL() ! The control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart control structure
  real, allocatable :: sst(:,:), sss(:,:), sss_mean(:,:), vheat(:,:), vprec(:,:) ! Anomalies, the mean salinity and
                              ! the virtual fluxes, in [C ~> degC], [S ~> ppt], [S ~> ppt], [Q R Z T-1 ~> W m-2] and
                              ! [R Z T-1 ~> kg m-2 s-1]
  real, allocatable :: want_h(:), want_p(:) ! The expected values in the file [W m-2] and [kg m-2 s-1]
  real, allocatable :: vals(:) ! The values in the file [W m-2] or [kg m-2 s-1]
  real :: dt ! The time step [T ~> s]
  integer :: i, j, n

  call test_fixture_init(fx, "user_ctrl_rst_vals", [character(len=60) :: 'CONTROLLED_FORCING = True', &
                         'CTRL_FORCE_INTEGRATED = True', 'CTRL_FORCE_NUM_CYCLE = 0', 'RESTARTFILE = user_ctrl_rst', &
                         'CTRL_FORCE_HEAT_INT_RATE = 1.0e-6', 'CTRL_FORCE_PREC_INT_RATE = 2.0e-6', &
                         'CTRL_FORCE_LAMDA_HEAT = 20.0', 'CTRL_FORCE_LAMDA_PREC = 1.0e-4'])
  call remove_file("user_ctrl_rst.nc")
  call restart_init(fx%PF, restart_CS)
  call register_ctrl_forcing_restarts(fx%G, fx%US, fx%PF, CS, restart_CS)
  call controlled_forcing_init(fx%Time, fx%G, fx%US, fx%PF, fx%diag, CS)
  associate (G => fx%G, US => fx%US)
    allocate(sst(G%isd:G%ied, G%jsd:G%jed), source=0.0) ; allocate(sss(G%isd:G%ied, G%jsd:G%jed), source=0.0)
    allocate(sss_mean(G%isd:G%ied, G%jsd:G%jed), source=0.0)
    allocate(vheat(G%isd:G%ied, G%jsd:G%jed), source=0.0) ; allocate(vprec(G%isd:G%ied, G%jsd:G%jed), source=0.0)
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      sst(i,j) = (0.3*real(i - G%isc) - 0.2*real(j - G%jsc)) * US%degC_to_C
      sss(i,j) = (0.1 + 0.2*real(j - G%jsc) - 0.05*real(i - G%isc)) * US%ppt_to_S
      sss_mean(i,j) = (34.0 + 0.5*real(i - G%isc)) * US%ppt_to_S
    enddo ; enddo
    dt = 1.0e4 * US%s_to_T
    do n=1,2
      call apply_ctrl_forcing(sst, sss, sss_mean, vheat, vprec, set_time(0), dt, G, US, CS)
    enddo
    call check(error, maxval(abs(vheat)) > 0.0, more="controlled forcing restart: the heat flux is not zero")
    call save_restart('./', set_time(0), G, restart_CS, GV=fx%GV)
    ! The file has the compute domain with i varying fastest.
    want_h = pack(vheat(G%isc:G%iec,G%jsc:G%jec) * US%QRZ_T_to_W_m2, .true.)
    want_p = pack(vprec(G%isc:G%iec,G%jsc:G%jec) * US%RZ_T_to_kg_m2s, .true.)
    call read_nc_var("user_ctrl_rst.nc", "Ctrl_heat", vals)
    call check(error, size(vals), size(want_h), more="controlled forcing restart: Ctrl_heat has the compute domain")
    if (size(vals) == size(want_h)) &
      call check_real(error, maxval(abs(vals - want_h)), 0.0, thr=1.0e-14*maxval(abs(want_h)), &
                      more="controlled forcing restart: Ctrl_heat holds the integrated heat flux [W m-2]")
    call read_nc_var("user_ctrl_rst.nc", "Ctrl_precip", vals)
    call check(error, size(vals), size(want_p), more="controlled forcing restart: Ctrl_precip has the compute domain")
    if (size(vals) == size(want_p)) &
      call check_real(error, maxval(abs(vals - want_p)), 0.0, thr=1.0e-14*maxval(abs(want_p)), &
                      more="controlled forcing restart: Ctrl_precip holds the integrated precipitation [kg m-2 s-1]")
  end associate
  call remove_file("user_ctrl_rst.nc")
  call controlled_forcing_end(CS)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_ctrl_restart_values

!> Set up the integrated controlled forcing, with the rates and the proportionality constants of the heat and
!! precipitation controls.  Without cycles, CTRL_FORCE_LAMDA_CYC_PREC is set to a value other than
!! CTRL_FORCE_LAMDA_PREC, which must not change the integrated precipitation.  With cycles, the two are the same, as
!! the cyclic precipitation uses CTRL_FORCE_LAMDA_PREC in place of CTRL_FORCE_LAMDA_CYC_PREC
!! (#382), so that the tests with cycles here do not depend on that bug.
subroutine setup_integrated(fx, name, CS, restart_CS, smooth_len, nstep_cycle)
  type(test_fixture_type), intent(inout) :: fx !< The model setup, which is opened here
  character(len=*),        intent(in)    :: name !< The name of the test
  type(ctrl_forcing_CS),   pointer       :: CS !< The control structure
  type(MOM_restart_CS),    pointer       :: restart_CS !< The restart control structure
  real,                    intent(in)    :: smooth_len !< The length scale of the smoothing [m]
  integer,                 intent(in)    :: nstep_cycle !< The number of cycles per year, or 0 for none
  character(len=60) :: smooth_line, cycle_line, int_line, cyc_prec_line

  write(smooth_line, '("CTRL_FORCE_SMOOTH_LENGTH = ",ES12.5)') smooth_len
  write(cycle_line, '("CTRL_FORCE_NUM_CYCLE = ",I0)') nstep_cycle
  int_line = 'CTRL_FORCE_INTEGRATED = True' ; if (nstep_cycle > 0) int_line = 'CTRL_FORCE_INTEGRATED = False'
  cyc_prec_line = 'CTRL_FORCE_LAMDA_CYC_PREC = 7.0e-4'
  if (nstep_cycle > 0) cyc_prec_line = 'CTRL_FORCE_LAMDA_CYC_PREC = 1.0e-4'
  call test_fixture_init(fx, name, ([character(len=60) :: 'CONTROLLED_FORCING = True', int_line, cycle_line, &
                         smooth_line, 'CTRL_FORCE_HEAT_INT_RATE = 1.0e-6', 'CTRL_FORCE_PREC_INT_RATE = 2.0e-6', &
                         'CTRL_FORCE_HEAT_CYC_RATE = 2.0e-7', 'CTRL_FORCE_PREC_CYC_RATE = 3.0e-7', &
                         'CTRL_FORCE_LAMDA_HEAT = 20.0', 'CTRL_FORCE_LAMDA_PREC = 1.0e-4', &
                         'CTRL_FORCE_LAMDA_CYC_HEAT = 10.0', cyc_prec_line]))
  CS => NULL() ; restart_CS => NULL()
  call restart_init(fx%PF, restart_CS)
  call register_ctrl_forcing_restarts(fx%G, fx%US, fx%PF, CS, restart_CS)
  call controlled_forcing_init(fx%Time, fx%G, fx%US, fx%PF, fx%diag, CS)
end subroutine setup_integrated

!> The integrated corrective fluxes are the time integral of the anomalies: the heat flux changes by
!! -dt rate_heat lambda_heat (SST anomaly) in each time step, and the precipitation by
!! dt rate_prec lambda_prec (SSS anomaly) / (mean SSS), so positive temperature anomalies lead to negative (cooling)
!! heat fluxes, and salinity anomalies to precipitation.  After three steps they have changed by three times as much.
!! Where there is no anomaly there is no flux, and with no anomalies the fluxes do not change.
subroutine test_ctrl_integrated(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ctrl_forcing_CS), pointer :: CS => NULL() ! The control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart control structure
  real, allocatable :: sst(:,:), sss(:,:), sss_mean(:,:), vheat(:,:), vprec(:,:) ! Anomalies, the mean salinity and
                              ! the virtual fluxes, in [C ~> degC], [S ~> ppt], [S ~> ppt], [Q R Z T-1 ~> W m-2] and
                              ! [R Z T-1 ~> kg m-2 s-1]
  real :: dt ! The time step [T ~> s]
  real :: hmax, pmax ! The largest expected heat flux [W m-2] and precipitation [kg m-2 s-1]
  integer :: i, j, n

  call setup_integrated(fx, "user_ctrl_int", CS, restart_CS, 0.0, 0)
  associate (G => fx%G, US => fx%US)
    allocate(sst(G%isd:G%ied, G%jsd:G%jed), source=0.0) ; allocate(sss(G%isd:G%ied, G%jsd:G%jed), source=0.0)
    allocate(sss_mean(G%isd:G%ied, G%jsd:G%jed), source=35.0*US%ppt_to_S)
    allocate(vheat(G%isd:G%ied, G%jsd:G%jed), source=-9.0) ; allocate(vprec(G%isd:G%ied, G%jsd:G%jed), source=-9.0)
    dt = 1.0e4 * US%s_to_T
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      sst(i,j) = 0.5 * real(i - G%isc) * US%degC_to_C   ! 0, 0.5, 1 and 1.5 degC in the 4 columns
      sss(i,j) = 0.7 * real(j - G%jsc) * US%ppt_to_S    ! 0, 0.7 and 1.4 ppt in the 3 rows
    enddo ; enddo
    do n=1,3
      call apply_ctrl_forcing(sst, sss, sss_mean, vheat, vprec, set_time(0), dt, G, US, CS)
      hmax = real(n)*1.0e4*1.0e-6*20.0*0.5*3.0 ; pmax = real(n)*1.0e4*2.0e-6*1.0e-4*0.7*2.0/35.0
      do j=G%jsc,G%jec ; do i=G%isc,G%iec
        call check_real(error, vheat(i,j)*US%QRZ_T_to_W_m2, -real(n)*1.0e4*1.0e-6*20.0*0.5*real(i - G%isc), &
                        thr=1.0e-13*hmax, &
                        more="controlled forcing: the heat flux integrates -rate lambda anomaly [W m-2]")
        call check_real(error, vprec(i,j)*US%RZ_T_to_kg_m2s, real(n)*1.0e4*2.0e-6*1.0e-4*0.7*real(j - G%jsc)/35.0, &
                        thr=1.0e-13*pmax, &
                        more="controlled forcing: the precipitation integrates rate lambda anomaly / S [kg/m2/s]")
      enddo ; enddo
    enddo
    sst(:,:) = 0.0 ; sss(:,:) = 0.0
    call apply_ctrl_forcing(sst, sss, sss_mean, vheat, vprec, set_time(0), dt, G, US, CS)
    call check_real(error, vheat(G%iec,G%jsc)*US%QRZ_T_to_W_m2, -3.0*1.0e4*1.0e-6*20.0*0.5*3.0, thr=1.0e-13, &
                    rel=.true., more="controlled forcing: the heat flux stays when there are no anomalies [W m-2]")
  end associate
  call controlled_forcing_end(CS)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_ctrl_integrated

!> With a smoothing length scale L, a corrective flux that is in one cell is spread to its neighbors with the diffusion
!! of a Laplacian filter, in a time step changing the flux in each of the 4 neighbors by dt rate L^2 F / A and the cell
!! itself by -4 dt rate L^2 F / A, where A is the cell area, which conserves the total.  With a rate of 1e-6, a time
!! step of 1e5 s, L = 50 km and cells of 1e10 m2 the fraction is 0.025, so the cell has 0.9 and the neighbors 0.025
!! of the flux.  The corners that are not neighbors do not change.
subroutine test_ctrl_smoothing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ctrl_forcing_CS), pointer :: CS => NULL() ! The control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart control structure
  real, allocatable :: sst(:,:), sss(:,:), sss_mean(:,:), vheat(:,:), vprec(:,:) ! Anomalies, the mean salinity and
                              ! the virtual fluxes, in [C ~> degC], [S ~> ppt], [S ~> ppt], [Q R Z T-1 ~> W m-2] and
                              ! [R Z T-1 ~> kg m-2 s-1]
  real :: dt, h0, p0, frac ! The time step [T ~> s], the heat and precipitation fluxes after the first step [W m-2],
                           ! [kg m-2 s-1] and the fraction of a flux that goes to a neighbor [nondim]
  integer :: i, j, ic, jc

  call setup_integrated(fx, "user_ctrl_smooth", CS, restart_CS, 50.0e3, 0)
  associate (G => fx%G, US => fx%US)
    allocate(sst(G%isd:G%ied, G%jsd:G%jed), source=0.0) ; allocate(sss(G%isd:G%ied, G%jsd:G%jed), source=0.0)
    allocate(sss_mean(G%isd:G%ied, G%jsd:G%jed), source=35.0*US%ppt_to_S)
    allocate(vheat(G%isd:G%ied, G%jsd:G%jed), source=-9.0) ; allocate(vprec(G%isd:G%ied, G%jsd:G%jed), source=-9.0)
    dt = 1.0e5 * US%s_to_T
    ic = G%isc + 1 ; jc = G%jsc + 1
    sst(ic,jc) = 2.0 * US%degC_to_C ; sss(ic,jc) = 3.5 * US%ppt_to_S
    ! The first step has the flux in one cell, without smoothing, as the flux was zero before.
    call apply_ctrl_forcing(sst, sss, sss_mean, vheat, vprec, set_time(0), dt, G, US, CS)
    h0 = -1.0e5*1.0e-6*20.0*2.0 ; p0 = 1.0e5*2.0e-6*1.0e-4*3.5/35.0
    call check_real(error, vheat(ic,jc)*US%QRZ_T_to_W_m2, h0, thr=1.0e-13, rel=.true., &
        more="controlled forcing: the first step flux")
    sst(:,:) = 0.0 ; sss(:,:) = 0.0
    call apply_ctrl_forcing(sst, sss, sss_mean, vheat, vprec, set_time(0), dt, G, US, CS)
    frac = 1.0e5 * 1.0e-6 * (50.0e3)**2 / (1.0e10)
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      if ((i == ic) .and. (j == jc)) then
        call check_real(error, vheat(i,j)*US%QRZ_T_to_W_m2, h0*(1.0 - 4.0*frac), thr=1.0e-13*abs(h0), &
                        more="controlled forcing: the heat flux in the center cell loses 4 fractions [W m-2]")
        call check_real(error, vprec(i,j)*US%RZ_T_to_kg_m2s, p0*(1.0 - 4.0*2.0*frac), thr=1.0e-13*abs(p0), &
                        more="controlled forcing: the precipitation in the center cell loses 4 fractions [kg m-2 s-1]")
      elseif (abs(i - ic) + abs(j - jc) == 1) then
        call check_real(error, vheat(i,j)*US%QRZ_T_to_W_m2, h0*frac, thr=1.0e-13*abs(h0), &
                        more="controlled forcing: each neighbor gains a fraction of the heat flux [W m-2]")
        call check_real(error, vprec(i,j)*US%RZ_T_to_kg_m2s, p0*2.0*frac, thr=1.0e-13*abs(p0), &
                        more="controlled forcing: each neighbor gains a fraction of the precipitation [kg m-2 s-1]")
      else
        call check_real(error, vheat(i,j)*US%QRZ_T_to_W_m2, 0.0, thr=1.0e-13*abs(h0), &
                        more="controlled forcing: points that are not neighbors do not change [W m-2]")
      endif
    enddo ; enddo
    call check_real(error, sum(vheat(G%isc:G%iec,G%jsc:G%jec))*US%QRZ_T_to_W_m2, h0, thr=1.0e-13, rel=.true., &
                    more="controlled forcing: the smoothing conserves the total heat flux [W m-2]")
  end associate
  call controlled_forcing_end(CS)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_ctrl_smoothing

!> Run the cyclic controlled forcing with 12 cycles per year from the first of October for 450 days of one day steps
!! with anomalies that grow at 0.01 degC and 0.002 ppt per day times a scale, and return the virtual fluxes at the end,
!! those after 330 days and the largest magnitudes before then.
subroutine run_cyclic(name, scale, vheat_early, vprec_early, vheat, vprec)
  character(len=*), intent(in) :: name !< The name of the test
  real,             intent(in) :: scale !< The scale of the anomalies [nondim]
  real, allocatable, intent(out) :: vheat_early(:,:), vprec_early(:,:) !< The largest magnitudes of the fluxes in
                                 !! the first 330 days, in [W m-2] and [kg m-2 s-1] on the compute domain
  real, allocatable, intent(out) :: vheat(:,:), vprec(:,:) !< The fluxes at the end, in [W m-2] and [kg m-2 s-1]
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(ctrl_forcing_CS), pointer :: CS => NULL() ! The control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart control structure
  real, allocatable :: sst(:,:), sss(:,:), sss_mean(:,:), vh(:,:), vp(:,:) ! Anomalies, the mean salinity and the
                              ! virtual fluxes, in [C ~> degC], [S ~> ppt], [S ~> ppt], [Q R Z T-1 ~> W m-2] and
                              ! [R Z T-1 ~> kg m-2 s-1]
  real :: dt ! The time step [T ~> s]
  integer :: n, i, j
  type(time_type) :: t0

  call setup_integrated(fx, name, CS, restart_CS, 0.0, 12)
  call set_calendar_type(GREGORIAN)
  associate (G => fx%G, US => fx%US)
    allocate(sst(G%isd:G%ied, G%jsd:G%jed), source=0.0) ; allocate(sss(G%isd:G%ied, G%jsd:G%jed), source=0.0)
    allocate(sss_mean(G%isd:G%ied, G%jsd:G%jed), source=35.0*US%ppt_to_S)
    allocate(vh(G%isd:G%ied, G%jsd:G%jed), source=-9.0) ; allocate(vp(G%isd:G%ied, G%jsd:G%jed), source=-9.0)
    allocate(vheat_early(G%isc:G%iec,G%jsc:G%jec), vprec_early(G%isc:G%iec,G%jsc:G%jec), source=0.0)
    dt = 86400.0 * US%s_to_T
    t0 = set_date(2000, 10, 1, 0, 0, 0)
    do n=0,449
      do j=G%jsc,G%jec ; do i=G%isc,G%iec
        ! The anomalies differ across the domain so that the smoothing-free response is not uniform.
        sst(i,j) = scale * 0.01*real(n) * (1.0 + 0.1*real(i - G%isc)) * US%degC_to_C
        sss(i,j) = scale * 0.002*real(n) * (1.0 + 0.1*real(j - G%jsc)) * US%ppt_to_S
      enddo ; enddo
      call apply_ctrl_forcing(sst, sss, sss_mean, vh, vp, t0 + set_time(86400*n), dt, G, US, CS)
      if (n < 330) then
        vheat_early(:,:) = max(vheat_early(:,:), abs(vh(G%isc:G%iec,G%jsc:G%jec))*US%QRZ_T_to_W_m2)
        vprec_early(:,:) = max(vprec_early(:,:), abs(vp(G%isc:G%iec,G%jsc:G%jec))*US%RZ_T_to_kg_m2s)
      endif
    enddo
    allocate(vheat(G%isc:G%iec,G%jsc:G%jec), vprec(G%isc:G%iec,G%jsc:G%jec))
    vheat(:,:) = vh(G%isc:G%iec,G%jsc:G%jec)*US%QRZ_T_to_W_m2
    vprec(:,:) = vp(G%isc:G%iec,G%jsc:G%jec)*US%RZ_T_to_kg_m2s
  end associate
  call controlled_forcing_end(CS)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine run_cyclic

!> The cyclic corrective fluxes are accumulated from the differences between the averages of the anomalies in
!! successive bins (here months).  The correction at the end of a bin is changed five bins later, but it is only used
!! when that bin comes round again, so the fluxes stay zero for almost a year: here, from the start on the first of
!! October 2000, which is at the end of the ninth bin of the year, until the ninth bin of 2001 starts on 1 September
!! 2001, 335 days later, so they are zero for the first 330 days.  At the end, after 15 months and across a new year,
!! with anomalies that grow in time, so the older averages are smaller than the newer ones, the heat flux is negative,
!! since a positive anomaly is a reason to cool, and the precipitation is positive.  The response is linear in the
!! anomalies, so doubling them doubles the fluxes, and without anomalies there are no fluxes.  The steps from
!! midnight with 12 cycles are split unevenly by the bins, so the values depend on known bugs
!! (#383), and only these properties, which do not, are checked here.
subroutine test_ctrl_cyclic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, allocatable :: h1e(:,:), p1e(:,:), h1(:,:), p1(:,:) ! The largest fluxes in the first 330 days and the fluxes
                                                           ! at the end for the anomalies [W m-2], [kg m-2 s-1]
  real, allocatable :: h2e(:,:), p2e(:,:), h2(:,:), p2(:,:) ! The same for twice the anomalies
  real, allocatable :: h0e(:,:), p0e(:,:), h0(:,:), p0(:,:) ! The same for no anomalies

  call run_cyclic("user_ctrl_cyc1", 1.0, h1e, p1e, h1, p1)
  call run_cyclic("user_ctrl_cyc2", 2.0, h2e, p2e, h2, p2)
  call run_cyclic("user_ctrl_cyc0", 0.0, h0e, p0e, h0, p0)
  call check(error, all(h1e == 0.0) .and. all(p1e == 0.0), &
      more="cyclic controlled forcing: no fluxes in the first 330 days")
  call check(error, all(h1 <= 0.0) .and. any(h1 < 0.0), more="cyclic controlled forcing: the heat flux cools")
  call check(error, all(p1 >= 0.0) .and. any(p1 > 0.0), more="cyclic controlled forcing: the precipitation is positive")
  call check(error, maxval(abs(h1 - 0.5*h2)) <= 1.0e-10*maxval(abs(h1)), &
      more="cyclic controlled forcing: the heat is linear")
  call check(error, maxval(abs(p1 - 0.5*p2)) <= 1.0e-10*maxval(abs(p1)), &
      more="cyclic controlled forcing: the rain is linear")
  call check(error, all(h0 == 0.0) .and. all(p0 == 0.0), more="cyclic controlled forcing: no anomalies, no fluxes")
end subroutine test_ctrl_cyclic

!> The anomalies of the runs that are compared with the reference, at a time t_d days after 2001-01-01 00:00.  They
!! vary in time with periods of 17 to 97 days, so the averages of the bins differ from one bin to the next, and they
!! differ between the cells.  If quiet is true, they are zero in the first 10 days, so the first two bins of 5 days
!! have the same averages.  The mean salinity differs between the cells and varies over the year.
subroutine ref_anomalies(ig, jg, t_d, quiet, sst, sss, smean)
  integer, intent(in)  :: ig    !< The column of the cell, from 0
  integer, intent(in)  :: jg    !< The row of the cell, from 0
  real,    intent(in)  :: t_d   !< The time [days]
  logical, intent(in)  :: quiet !< If true, there are no anomalies in the first 10 days
  real,    intent(out) :: sst   !< The temperature anomaly [degC]
  real,    intent(out) :: sss   !< The salinity anomaly [ppt]
  real,    intent(out) :: smean !< The mean salinity [ppt]
  real, parameter :: two_pi = 6.283185307179586 ! Two pi [nondim]
  real :: s ! The time after the first 10 days [days]

  s = t_d - 10.0
  if (quiet .and. (s < 0.0)) then
    sst = 0.0 ; sss = 0.0
  else
    sst = (0.5 + 0.2*real(ig) - 0.3*real(jg)) * sin(two_pi*s/97.0) + 0.3*cos(two_pi*s/23.0 + 0.7*real(ig))
    sss = (0.2 - 0.05*real(ig) + 0.1*real(jg)) * cos(two_pi*s/61.0) + 0.1*sin(two_pi*s/17.0 + 0.5*real(jg))
  endif
  smean = 34.0 + 0.5*real(ig) + 0.3*real(jg) + 0.2*sin(two_pi*t_d/365.0)
end subroutine ref_anomalies

!> The tendency of a field from the Laplacian smoothing of the reference, L^2 times the sum over the open faces of a
!! cell of the face length over the distance between the cell centers times the difference of the field across the
!! face, divided by the area of the cell.  Faces between ocean cells are open, and the grid is periodic in x with
!! walls to the north and south.
function ref_laplacian(rf, fld) result(lap)
  type(ctrl_ref), intent(in) :: rf  !< The reference, with its grid
  real,           intent(in) :: fld(0:3,0:2) !< The field [a]
  real :: lap(0:3,0:2) !< The smoothing tendency, to be multiplied by a rate [a]
  real :: flx ! The sum of the face terms [a]
  integer :: ig, jg, iw, ie

  lap(:,:) = 0.0
  do jg=0,2 ; do ig=0,3
    if (.not.rf%ocean(ig,jg)) cycle
    iw = modulo(ig-1, 4) ; ie = modulo(ig+1, 4)
    flx = 0.0
    if (rf%ocean(ie,jg)) flx = flx + rf%dy(jg) / (0.5*(rf%dx(ig) + rf%dx(ie))) * (fld(ie,jg) - fld(ig,jg))
    if (rf%ocean(iw,jg)) flx = flx + rf%dy(jg) / (0.5*(rf%dx(ig) + rf%dx(iw))) * (fld(iw,jg) - fld(ig,jg))
    if (jg < 2) then
      if (rf%ocean(ig,jg+1)) &
        flx = flx + rf%dx(ig) / (0.5*(rf%dy(jg) + rf%dy(jg+1))) * (fld(ig,jg+1) - fld(ig,jg))
    endif
    if (jg > 0) then
      if (rf%ocean(ig,jg-1)) &
        flx = flx + rf%dx(ig) / (0.5*(rf%dy(jg) + rf%dy(jg-1))) * (fld(ig,jg-1) - fld(ig,jg))
    endif
    lap(ig,jg) = rf%Len2 * flx / (rf%dx(ig) * rf%dy(jg))
  enddo ; enddo
end function ref_laplacian

!> The bin of the year (from 1) of bin number k counted from the start of 2001 (from 0), which is also the index of
!! the correction at the end of that bin
integer function ref_bin(rf, k)
  type(ctrl_ref), intent(in) :: rf !< The reference
  integer,        intent(in) :: k  !< The bin number from the start of 2001
  ref_bin = modulo(k, rf%ncyc) + 1
end function ref_bin

!> Advance the reference by a step from t_s to t_s + dt_s seconds after 2001-01-01, in a year of 365 days, and return
!! its corrective fluxes.  The integrated fluxes change by dt rate (-lambda anomaly + smoothing) and are those at the
!! end of the step.  The cyclic flux is the time average over the step of the linear interpolation between the
!! corrections at the ends of the bins, before they are changed in the step.  The part of a step in bin k adds its
!! anomalies to the averages of bin k, and changes the correction at the end of bin k-5 by its length times
!! rate (-lambda (A(k-4) - A(k-5)) + smoothing) for heat and rate (lambda (S'(k-4) - S'(k-5)) / mean S + smoothing) for
!! precipitation, where A and S' are the averages of the anomalies in the bins and mean S is the mean of the average
!! mean salinities of the two bins, if there are averages for both bins.
subroutine ref_step(rf, t_s, dt_s, sst, sss, smean, heat, prec, cyc_heat, cyc_prec)
  type(ctrl_ref), intent(inout) :: rf !< The reference
  real, intent(in)  :: t_s  !< The start time of the step [s]
  real, intent(in)  :: dt_s !< The length of the step [s]
  real, intent(in)  :: sst(0:3,0:2)   !< The temperature anomalies [degC]
  real, intent(in)  :: sss(0:3,0:2)   !< The salinity anomalies [ppt]
  real, intent(in)  :: smean(0:3,0:2) !< The mean salinities [ppt]
  real, intent(out) :: heat(0:3,0:2)  !< The corrective heat flux [W m-2]
  real, intent(out) :: prec(0:3,0:2)  !< The corrective precipitation [kg m-2 s-1]
  real, intent(out) :: cyc_heat(0:3,0:2) !< The cyclic part of the heat flux [W m-2]
  real, intent(out) :: cyc_prec(0:3,0:2) !< The cyclic part of the precipitation [kg m-2 s-1]
  real :: sst_m(0:3,0:2), sss_m(0:3,0:2) ! The masked anomalies [degC] and [ppt]
  real :: lap(0:3,0:2) ! A smoothing tendency [W m-2] or [kg m-2 s-1]
  real :: lb    ! The length of a bin [s]
  real :: x1, x2 ! The start and end of the step in bins [nondim]
  real :: xa(2), xb(2) ! The start and end of the parts of the step in bins [nondim]
  real :: f     ! The position of the middle of a part of the step in its bin [nondim]
  real :: tau   ! The length of a part of the step [s]
  integer :: kb(2) ! The bin numbers of the parts of the step
  integer :: np, p, b, i5, i4

  sst_m(:,:) = merge(sst, 0.0, rf%ocean) ; sss_m(:,:) = merge(sss, 0.0, rf%ocean)
  heat(:,:) = 0.0 ; prec(:,:) = 0.0 ; cyc_heat(:,:) = 0.0 ; cyc_prec(:,:) = 0.0
  if (rf%integrated) then
    lap = ref_laplacian(rf, rf%h0)
    rf%h0(:,:) = rf%h0(:,:) + dt_s * heat_int_rate * (-lam_heat * sst_m(:,:) + lap(:,:))
    lap = ref_laplacian(rf, rf%p0)
    rf%p0(:,:) = rf%p0(:,:) + dt_s * prec_int_rate * (lam_prec * (sss_m(:,:) / smean(:,:)) + lap(:,:))
    heat(:,:) = rf%h0(:,:) ; prec(:,:) = rf%p0(:,:)
  endif
  if (rf%ncyc <= 0) return

  lb = 365.0 * 86400.0 / real(rf%ncyc)
  x1 = t_s / lb ; x2 = (t_s + dt_s) / lb
  kb(1) = floor(x1) ; kb(2) = kb(1) + 1
  if (x2 > real(kb(2))) then
    np = 2 ; xa(:) = [x1, real(kb(2))] ; xb(:) = [real(kb(2)), x2]
  else
    np = 1 ; xa(1) = x1 ; xb(1) = x2
  endif
  rf%klast = kb(1)
  ! The fluxes are interpolated from the corrections before the step.
  do p=1,np
    f = 0.5*(xa(p) + xb(p)) - real(kb(p))
    cyc_heat(:,:) = cyc_heat(:,:) + ((xb(p) - xa(p)) / (x2 - x1)) * &
        ((1.0 - f) * rf%ch(:,:,ref_bin(rf, kb(p)-1)) + f * rf%ch(:,:,ref_bin(rf, kb(p))))
    cyc_prec(:,:) = cyc_prec(:,:) + ((xb(p) - xa(p)) / (x2 - x1)) * &
        ((1.0 - f) * rf%cp(:,:,ref_bin(rf, kb(p)-1)) + f * rf%cp(:,:,ref_bin(rf, kb(p))))
  enddo
  heat(:,:) = heat(:,:) + cyc_heat(:,:) ; prec(:,:) = prec(:,:) + cyc_prec(:,:)
  ! The parts of the step add to the averages of their bins, which start again when a bin comes round.
  do p=1,np
    b = ref_bin(rf, kb(p)) ; tau = (xb(p) - xa(p)) * lb
    if (rf%babs(b) /= kb(p)) then
      rf%babs(b) = kb(p) ; rf%btime(b) = 0.0
      rf%sum_t(:,:,b) = 0.0 ; rf%sum_s(:,:,b) = 0.0 ; rf%sum_m(:,:,b) = 0.0
    endif
    rf%btime(b) = rf%btime(b) + tau
    rf%sum_t(:,:,b) = rf%sum_t(:,:,b) + tau * sst_m(:,:)
    rf%sum_s(:,:,b) = rf%sum_s(:,:,b) + tau * sss_m(:,:)
    rf%sum_m(:,:,b) = rf%sum_m(:,:,b) + tau * smean(:,:)
  enddo
  ! The part of the step in bin k changes the correction at the end of bin k-5.
  do p=1,np
    tau = (xb(p) - xa(p)) * lb
    i5 = ref_bin(rf, kb(p)-5) ; i4 = ref_bin(rf, kb(p)-4)
    if ((rf%babs(i5) /= kb(p)-5) .or. (rf%babs(i4) /= kb(p)-4)) cycle
    lap = ref_laplacian(rf, rf%ch(:,:,i5))
    rf%ch(:,:,i5) = rf%ch(:,:,i5) + tau * heat_cyc_rate * (lap(:,:) - lam_cyc_heat * &
        (rf%sum_t(:,:,i4) / rf%btime(i4) - rf%sum_t(:,:,i5) / rf%btime(i5)))
    lap = ref_laplacian(rf, rf%cp(:,:,i5))
    rf%cp(:,:,i5) = rf%cp(:,:,i5) + tau * prec_cyc_rate * (lap(:,:) + rf%lam_cyc_prec * &
        (rf%sum_s(:,:,i4) / rf%btime(i4) - rf%sum_s(:,:,i5) / rf%btime(i5)) / &
        (0.5*(rf%sum_m(:,:,i4) / rf%btime(i4) + rf%sum_m(:,:,i5) / rf%btime(i5))))
  enddo
end subroutine ref_step

!> Make the cells of the shared grid uneven, with the widths of the columns and the heights of the rows scaled by
!! col_scale and row_scale, and the cell at land_i, land_j land, with closed faces.  The grid is periodic in x, so the
!! halo columns are copies of the columns at the other side.
subroutine set_uneven_cells(G)
  type(ocean_grid_type), intent(inout) :: G !< The shared grid, which the caller has saved
  real :: w ! The scale of the distance between the centers of two cells [nondim]
  integer :: i, j, ig, ig2, jg, jg2

  do j=G%jsd,G%jed ; do i=G%isd,G%ied
    ig = modulo(i - G%isc, 4) ; jg = min(max(j - G%jsc, 0), 2)
    G%dxT(i,j) = G%dxT(i,j) * col_scale(ig) ; G%IdxT(i,j) = G%IdxT(i,j) / col_scale(ig)
    G%dyT(i,j) = G%dyT(i,j) * row_scale(jg) ; G%IdyT(i,j) = G%IdyT(i,j) / row_scale(jg)
    G%areaT(i,j) = G%areaT(i,j) * (col_scale(ig) * row_scale(jg))
    G%IareaT(i,j) = G%IareaT(i,j) / (col_scale(ig) * row_scale(jg))
    if ((ig == land_i) .and. (j - G%jsc == land_j)) G%mask2dT(i,j) = 0.0
  enddo ; enddo
  do j=G%jsd,G%jed ; do I=G%IsdB,G%IedB
    ig = modulo(I - G%isc, 4) ; ig2 = modulo(ig + 1, 4) ; jg = min(max(j - G%jsc, 0), 2)
    w = 0.5*(col_scale(ig) + col_scale(ig2))
    G%dxCu(I,j) = G%dxCu(I,j) * w ; G%IdxCu(I,j) = G%IdxCu(I,j) / w
    G%dyCu(I,j) = G%dyCu(I,j) * row_scale(jg) ; G%IdyCu(I,j) = G%IdyCu(I,j) / row_scale(jg)
    G%dy_Cu(I,j) = G%dy_Cu(I,j) * row_scale(jg)
    if ((j - G%jsc == land_j) .and. ((ig == land_i) .or. (ig2 == land_i))) then
      G%mask2dCu(I,j) = 0.0 ; G%dy_Cu(I,j) = 0.0
    endif
  enddo ; enddo
  do J=G%JsdB,G%JedB ; do i=G%isd,G%ied
    ig = modulo(i - G%isc, 4) ; jg = min(max(J - G%jsc, 0), 2) ; jg2 = min(max(J + 1 - G%jsc, 0), 2)
    w = 0.5*(row_scale(jg) + row_scale(jg2))
    G%dyCv(i,J) = G%dyCv(i,J) * w ; G%IdyCv(i,J) = G%IdyCv(i,J) / w
    G%dxCv(i,J) = G%dxCv(i,J) * col_scale(ig) ; G%IdxCv(i,J) = G%IdxCv(i,J) / col_scale(ig)
    G%dx_Cv(i,J) = G%dx_Cv(i,J) * col_scale(ig)
    if ((ig == land_i) .and. ((J - G%jsc == land_j) .or. (J + 1 - G%jsc == land_j))) then
      G%mask2dCv(i,J) = 0.0 ; G%dx_Cv(i,J) = 0.0
    endif
  enddo ; enddo
end subroutine set_uneven_cells

!> Run the controlled forcing with daily steps from 2001-01-01 plus rc%start_sec, in years of 365 days, and compare
!! the fluxes of every step with those of the reference.  Optionally, compare the cyclic restart fields at the end
!! with the reference: the corrections, and the averages of the anomalies in the bins that are complete, which are
!! those that ended more than two bins before the bin in which the last step started (the others hold time integrals).
subroutine run_reference_case(error, rc)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(ref_case), intent(in) :: rc !< The settings of the run
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(ctrl_forcing_CS), pointer :: CS => NULL() ! The control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart control structure
  type(shared_grid_copy) :: grid_copy ! The shared grid before the cells are made uneven
  type(ctrl_ref) :: rf ! The reference
  type(time_type) :: t0 ! The start of 2001
  real, allocatable :: sst(:,:), sss(:,:), smean(:,:), vh(:,:), vp(:,:) ! Anomalies, the mean salinity and the
                              ! virtual fluxes, in [C ~> degC], [S ~> ppt], [S ~> ppt], [Q R Z T-1 ~> W m-2] and
                              ! [R Z T-1 ~> kg m-2 s-1]
  real, allocatable :: rst(:,:,:) ! A cyclic restart field [Q R Z T-1 ~> W m-2], [R Z T-1 ~> kg m-2 s-1],
                                  ! [C ~> degC] or [S ~> ppt]
  real :: a_sst(0:3,0:2), a_sss(0:3,0:2), a_mean(0:3,0:2) ! The anomalies and mean salinity [degC], [ppt], [ppt]
  real :: r_heat(0:3,0:2), r_prec(0:3,0:2) ! The fluxes of the reference [W m-2] and [kg m-2 s-1]
  real :: c_heat(0:3,0:2), c_prec(0:3,0:2) ! The cyclic parts of the fluxes of the reference [W m-2], [kg m-2 s-1]
  real :: m_heat(0:3,0:2), m_prec(0:3,0:2) ! The fluxes of the model [W m-2] and [kg m-2 s-1]
  real :: err_h, err_p, max_h, max_p ! The largest differences and fluxes [W m-2] and [kg m-2 s-1]
  real :: max_ch, max_cp ! The largest cyclic parts of the fluxes of the reference [W m-2] and [kg m-2 s-1]
  real :: dt ! The time step [T ~> s]
  real :: diff, big ! The largest difference and value of a restart field [various]
  character(len=60) :: lines(5) ! The parameters other than ref_params
  character(len=200) :: pre ! The start of the failure messages
  integer :: n, b, ig, jg, isc, jsc, nbin

  call set_calendar_type(GREGORIAN)
  pre = "controlled forcing reference:" ; if (len_trim(rc%label) > 0) pre = trim(rc%label)//":"
  lines(1) = 'CONTROLLED_FORCING = True'
  lines(2) = 'CTRL_FORCE_INTEGRATED = False' ; if (rc%integrated) lines(2) = 'CTRL_FORCE_INTEGRATED = True'
  write(lines(3), '("CTRL_FORCE_NUM_CYCLE = ",I0)') rc%ncyc
  write(lines(4), '("CTRL_FORCE_SMOOTH_LENGTH = ",ES12.5)') rc%smooth_len
  write(lines(5), '("CTRL_FORCE_LAMDA_CYC_PREC = ",ES12.5)') rc%lam_cyc_prec
  call test_fixture_init(fx, trim(rc%name), [character(len=60) :: lines, ref_params])
  call restart_init(fx%PF, restart_CS)
  call register_ctrl_forcing_restarts(fx%G, fx%US, fx%PF, CS, restart_CS)
  call controlled_forcing_init(fx%Time, fx%G, fx%US, fx%PF, fx%diag, CS)

  rf%ncyc = rc%ncyc ; rf%integrated = rc%integrated ; rf%Len2 = rc%smooth_len**2 ; rf%lam_cyc_prec = rc%lam_cyc_prec
  if (rc%uneven) then
    call save_shared_grid(fx, grid_copy)
    call set_uneven_cells(fx%G)
    rf%dx(:) = 1.0e5 * col_scale(:) ; rf%dy(:) = 1.0e5 * row_scale(:) ; rf%ocean(land_i,land_j) = .false.
  endif
  allocate(rf%ch(0:3,0:2,rc%ncyc), rf%cp(0:3,0:2,rc%ncyc), rf%sum_t(0:3,0:2,rc%ncyc), source=0.0)
  allocate(rf%sum_s(0:3,0:2,rc%ncyc), rf%sum_m(0:3,0:2,rc%ncyc), rf%btime(rc%ncyc), source=0.0)
  allocate(rf%babs(rc%ncyc), source=-1000)

  isc = fx%G%isc ; jsc = fx%G%jsc
  associate (G => fx%G, US => fx%US)
    allocate(sst(G%isd:G%ied, G%jsd:G%jed), sss(G%isd:G%ied, G%jsd:G%jed), source=0.0)
    allocate(smean(G%isd:G%ied, G%jsd:G%jed), source=34.0*US%ppt_to_S)
    allocate(vh(G%isd:G%ied, G%jsd:G%jed), vp(G%isd:G%ied, G%jsd:G%jed), source=-9.0)
    dt = 86400.0 * US%s_to_T
    t0 = set_date(2001, 1, 1, 0, 0, 0)
    err_h = 0.0 ; err_p = 0.0 ; max_h = 0.0 ; max_p = 0.0 ; max_ch = 0.0 ; max_cp = 0.0
    do n=0,rc%nsteps-1
      do jg=0,2 ; do ig=0,3
        call ref_anomalies(ig, jg, real(rc%start_sec + 86400*n) / 86400.0, rc%quiet_start, &
                           a_sst(ig,jg), a_sss(ig,jg), a_mean(ig,jg))
        sst(isc+ig,jsc+jg) = a_sst(ig,jg) * US%degC_to_C ; sss(isc+ig,jsc+jg) = a_sss(ig,jg) * US%ppt_to_S
        smean(isc+ig,jsc+jg) = a_mean(ig,jg) * US%ppt_to_S
      enddo ; enddo
      call apply_ctrl_forcing(sst, sss, smean, vh, vp, t0 + set_time(rc%start_sec + 86400*n), dt, G, US, CS)
      call ref_step(rf, real(rc%start_sec + 86400*n), 86400.0, a_sst, a_sss, a_mean, r_heat, r_prec, c_heat, c_prec)
      m_heat(:,:) = vh(isc:isc+3,jsc:jsc+2) * US%QRZ_T_to_W_m2
      m_prec(:,:) = vp(isc:isc+3,jsc:jsc+2) * US%RZ_T_to_kg_m2s
      err_h = max(err_h, maxval(abs(m_heat - r_heat))) ; err_p = max(err_p, maxval(abs(m_prec - r_prec)))
      max_h = max(max_h, maxval(abs(r_heat))) ; max_p = max(max_p, maxval(abs(r_prec)))
      max_ch = max(max_ch, maxval(abs(c_heat))) ; max_cp = max(max_cp, maxval(abs(c_prec)))
    enddo
    call check_real(error, err_h, 0.0, thr=ref_rtol*max_h, &
                    more=trim(pre)//" the heat fluxes of every step match the reference [W m-2]")
    call check_real(error, err_p, 0.0, thr=ref_rtol*max_p, &
                    more=trim(pre)//" the precipitation of every step matches the reference [kg m-2 s-1]")
    ! The cyclic parts of the fluxes are a large part of the fluxes, so they are checked to the same tolerance.
    call check(error, (max_ch > 0.2*max_h) .and. (max_cp > 0.2*max_p), &
               more=trim(pre)//" the cyclic fluxes are not negligible")

    if (rc%check_restart .or. rc%check_avg_SSS) allocate(rst(G%isd:G%ied, G%jsd:G%jed, rc%ncyc), source=0.0)
    if (rc%check_restart) then
      call set_initialized("Ctrl_heat_cycle", restart_CS) ; call copy_restart_var(rst, "Ctrl_heat_cycle", restart_CS)
      diff = maxval(abs(rst(isc:isc+3,jsc:jsc+2,:) * US%QRZ_T_to_W_m2 - rf%ch)) ; big = maxval(abs(rf%ch))
      call check_real(error, diff, 0.0, thr=ref_rtol*big, &
                      more=trim(pre)//" the restart field Ctrl_heat_cycle holds the heat flux corrections [W m-2]")
      call set_initialized("Ctrl_precip_cycle", restart_CS)
      call copy_restart_var(rst, "Ctrl_precip_cycle", restart_CS)
      diff = maxval(abs(rst(isc:isc+3,jsc:jsc+2,:) * US%RZ_T_to_kg_m2s - rf%cp)) ; big = maxval(abs(rf%cp))
      call check_real(error, diff, 0.0, thr=ref_rtol*big, &
                      more=trim(pre)//" the restart field Ctrl_precip_cycle holds the precipitation corrections")
      call set_initialized("avg_SST_anom", restart_CS) ; call copy_restart_var(rst, "avg_SST_anom", restart_CS)
      diff = 0.0 ; big = 0.0 ; nbin = 0
      do b=1,rc%ncyc ; if ((rf%babs(b) >= 0) .and. (rf%babs(b) <= rf%klast - 3)) then
        nbin = nbin + 1
        diff = max(diff, maxval(abs(rst(isc:isc+3,jsc:jsc+2,b) * US%C_to_degC - rf%sum_t(:,:,b) / rf%btime(b))))
        big = max(big, maxval(abs(rf%sum_t(:,:,b) / rf%btime(b))))
      endif ; enddo
      call check(error, nbin >= rc%ncyc - 4, more=trim(pre)//" all bins but the last three or four are complete")
      call check_real(error, diff, 0.0, thr=ref_rtol*big, &
                      more=trim(pre)//" the restart field avg_SST_anom holds the average anomalies [degC]")
      call set_initialized("avg_SSS_anom", restart_CS) ; call copy_restart_var(rst, "avg_SSS_anom", restart_CS)
      diff = 0.0 ; big = 0.0
      do b=1,rc%ncyc ; if ((rf%babs(b) >= 0) .and. (rf%babs(b) <= rf%klast - 3)) then
        diff = max(diff, maxval(abs(rst(isc:isc+3,jsc:jsc+2,b) * US%S_to_ppt - rf%sum_s(:,:,b) / rf%btime(b))))
        big = max(big, maxval(abs(rf%sum_s(:,:,b) / rf%btime(b))))
      endif ; enddo
      call check_real(error, diff, 0.0, thr=ref_rtol*big, &
                      more=trim(pre)//" the restart field avg_SSS_anom holds the average anomalies [ppt]")
      ! The restart field avg_SSS is registered with the array of avg_SSS_anom (#55), so its values are only checked
      ! by the test of known bugs.  avg_time is a 1-d field, which copy_restart_var can not copy, and the cyclic
      ! fields can not be written to a file (#155).
    endif
    if (rc%check_avg_SSS) then
      call set_initialized("avg_SSS", restart_CS) ; call copy_restart_var(rst, "avg_SSS", restart_CS)
      diff = 0.0 ; big = 0.0
      do b=1,rc%ncyc ; if ((rf%babs(b) >= 0) .and. (rf%babs(b) <= rf%klast - 3)) then
        diff = max(diff, maxval(abs(rst(isc:isc+3,jsc:jsc+2,b) * US%S_to_ppt - rf%sum_m(:,:,b) / rf%btime(b))))
        big = max(big, maxval(abs(rf%sum_m(:,:,b) / rf%btime(b))))
      endif ; enddo
      call check_real(error, diff, 0.0, thr=ref_rtol*big, &
                      more=trim(pre)//" the restart field avg_SSS holds the average mean salinities [ppt]")
    endif
  end associate

  call controlled_forcing_end(CS)
  call restart_end(restart_CS)
  if (rc%uneven) call restore_shared_grid(fx, grid_copy)
  call test_fixture_end(fx)
end subroutine run_reference_case

!> The cyclic forcing with 73 cycles in a year of 365 days, which gives bins of 5 days, matches the reference in
!! every step of 830 daily steps from noon on 1 January 2001, as do its restart fields at the end.  The fluxes are
!! zero for almost a year, until the corrections that are set from the second bin on are used, and then follow the
!! changes of the averages from one bin to the next.  The steps that cross the boundary of a bin are split into two
!! equal halves, so that the length of the second part, for which the first is used (#383), is right,
!! and no step starts on a boundary, which is not used to update its own correction (#383).  No
!! sequence of steps avoids both splits and starts on boundaries.  The anomalies are zero in the first two bins, so
!! that the update of the first correction, which is skipped after a cold start (#383), would not
!! change it.
!! CTRL_FORCE_LAMDA_CYC_PREC is CTRL_FORCE_LAMDA_PREC, which is used in its place (#382).
!! collect_known_bug_tests has the cases where these bugs change the results.
subroutine test_ctrl_cyclic_reference(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ref_case) :: rc ! The settings of the run

  rc%name = "user_ctrl_ref_cyc" ; rc%check_restart = .true.
  call run_reference_case(error, rc)
end subroutine test_ctrl_cyclic_reference

!> The integrated and cyclic forcing together, with a smoothing length of 50 km, on cells of uneven widths and heights
!! with a land cell and a mean salinity that differs between the cells, match the reference in every step, as do the
!! cyclic restart fields.  The anomalies and fluxes are not zero at the edges of the periodic domain, so the smoothing
!! uses the halo values of the integrated and cyclic fluxes.  The mean salinity is not zero on land, where the
!! salinity anomaly is divided by it (#385).  The steps are those of test_ctrl_cyclic_reference.
subroutine test_ctrl_full_reference(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ref_case) :: rc ! The settings of the run

  rc%name = "user_ctrl_ref_full" ; rc%integrated = .true. ; rc%smooth_len = 50.0e3 ; rc%uneven = .true.
  rc%check_restart = .true.
  call run_reference_case(error, rc)
end subroutine test_ctrl_full_reference

!> With CTRL_FORCE_LAMDA_CYC_PREC = 3e-4, three times CTRL_FORCE_LAMDA_PREC, the cyclic precipitation of the reference
!! is three times as large, but the forcing uses CTRL_FORCE_LAMDA_PREC (#382), so the precipitation
!! does not match the reference, while the heat flux does.  This test fails on purpose until the bug is fixed.
subroutine test_bug_lam_cyc_prec(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ref_case) :: rc ! The settings of the run

  rc%name = "user_ctrl_bug_lam" ; rc%lam_cyc_prec = 3.0e-4 ; rc%label = "#382"
  call run_reference_case(error, rc)
end subroutine test_bug_lam_cyc_prec

!> With daily steps from 06:00, a step that crosses the boundary of a bin at midnight has 3/4 of its length in the
!! first bin and 1/4 in the second, but the correction of the second bin is changed for 3/4 of the step
!! (#383), so the fluxes do not match the reference.  This test fails on purpose until the bug is
!! fixed.
subroutine test_bug_uneven_split(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ref_case) :: rc ! The settings of the run

  rc%name = "user_ctrl_bug_split" ; rc%start_sec = 21600 ; rc%label = "#383 (uneven split)"
  call run_reference_case(error, rc)
end subroutine test_bug_uneven_split

!> With anomalies from the start, the averages of the first two bins differ, and the change of the first correction
!! in the second half of the step that crosses into the sixth bin is skipped, as the condition for it checks the
!! average of the bin before the first, which has none (#383), so the fluxes in the second year do
!! not match the reference.  This test fails on purpose until the bug is fixed.
subroutine test_bug_first_update(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ref_case) :: rc ! The settings of the run

  rc%name = "user_ctrl_bug_first" ; rc%quiet_start = .false. ; rc%label = "#383 (first update)"
  call run_reference_case(error, rc)
end subroutine test_bug_first_update

!> With daily steps from midnight, every fifth step starts on the boundary of a bin.  The whole of such a step is
!! taken as the second part of a step that crosses into the bin, with a first part of zero length, whose length is
!! used for the update, so the correction is not changed in that step, and the fluxes do not match the reference.
!! The update is also made to the correction at the end of bin k-4 for a step in bin k, rather than k-5, one bin too
!! early (#383).  If only the length were fixed, the fluxes of a continuous run would match the
!! reference, as each correction would still get all of its updates before it is used, but the restart fields at the
!! end of the run, which is in a bin that started on the boundary of a step, would not.  This test fails on purpose
!! until the bugs are fixed.
subroutine test_bug_boundary_start(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ref_case) :: rc ! The settings of the run

  rc%name = "user_ctrl_bug_bound" ; rc%start_sec = 0 ; rc%label = "#383 (start on a boundary)"
  rc%check_restart = .true.
  call run_reference_case(error, rc)
end subroutine test_bug_boundary_start

!> The restart field avg_SSS is registered with the array of the average salinity anomalies (#55), so it holds those
!! and not the average mean salinities of the bins.  The run is that of test_ctrl_cyclic_reference, whose fluxes match
!! the reference.  This test fails on purpose until the bug is fixed.
subroutine test_bug_avg_SSS(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ref_case) :: rc ! The settings of the run

  rc%name = "user_ctrl_bug_sss" ; rc%check_avg_SSS = .true. ; rc%label = "#55"
  call run_reference_case(error, rc)
end subroutine test_bug_avg_SSS

!> The diagnostics Ctrl_heat and Ctrl_prec, which are posted in each step of the integrated forcing, are the integrated
!! corrective heat flux and precipitation, in W m-2 and kg m-2 s-1, which are the fluxes that are returned when there
!! are no cycles.  The last of three steps ends at the time at which the diagnostics are written, and the file is read
!! back once the diagnostics are closed.  The values in the file have single precision.
subroutine test_ctrl_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ctrl_forcing_CS), pointer :: CS => NULL() ! The control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart control structure
  real, allocatable :: sst(:,:), sss(:,:), sss_mean(:,:), vheat(:,:), vprec(:,:) ! Anomalies, the mean salinity and
                              ! the virtual fluxes, in [C ~> degC], [S ~> ppt], [S ~> ppt], [Q R Z T-1 ~> W m-2] and
                              ! [R Z T-1 ~> kg m-2 s-1]
  real, allocatable :: want(:), vals(:) ! The expected values and those in the file [W m-2] or [kg m-2 s-1]
  real :: dt ! The time step [T ~> s]
  integer :: i, j, n, npts

  call setup_integrated(fx, "user_ctrl_diag", CS, restart_CS, 50.0e3, 0)
  associate (G => fx%G, US => fx%US)
    allocate(sst(G%isd:G%ied, G%jsd:G%jed), source=0.0) ; allocate(sss(G%isd:G%ied, G%jsd:G%jed), source=0.0)
    allocate(sss_mean(G%isd:G%ied, G%jsd:G%jed), source=0.0)
    allocate(vheat(G%isd:G%ied, G%jsd:G%jed), source=0.0) ; allocate(vprec(G%isd:G%ied, G%jsd:G%jed), source=0.0)
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      sst(i,j) = (0.3*real(i - G%isc) - 0.2*real(j - G%jsc) + 0.1) * US%degC_to_C
      sss(i,j) = (0.1 + 0.2*real(j - G%jsc) - 0.05*real(i - G%isc)) * US%ppt_to_S
      sss_mean(i,j) = (34.0 + 0.5*real(i - G%isc)) * US%ppt_to_S
    enddo ; enddo
    dt = 1.0e4 * US%s_to_T
    do n=1,3
      call apply_ctrl_forcing(sst, sss, sss_mean, vheat, vprec, set_time(diag_post_secs - 10000*(4-n)), dt, &
                              G, US, CS)
    enddo
    call diag_mediator_end(set_time(diag_post_secs), fx%diag, end_diag_manager=.true.)
    npts = (G%iec - G%isc + 1) * (G%jec - G%jsc + 1)
    ! The last record in the file has the values of the last post, with i varying fastest.
    want = pack(vheat(G%isc:G%iec,G%jsc:G%jec) * US%QRZ_T_to_W_m2, .true.)
    call read_nc_var("unit_test_diags.nc", "Ctrl_heat", vals)
    call check(error, (size(vals) >= npts) .and. (mod(size(vals), npts) == 0), &
               more="controlled forcing diagnostics: Ctrl_heat is in the file")
    if ((size(vals) >= npts) .and. (mod(size(vals), npts) == 0)) &
      call check_real(error, maxval(abs(vals(size(vals)-npts+1:) - want)), 0.0, thr=1.0e-6*maxval(abs(want)), &
                      more="controlled forcing diagnostics: Ctrl_heat is the integrated heat flux [W m-2]")
    want = pack(vprec(G%isc:G%iec,G%jsc:G%jec) * US%RZ_T_to_kg_m2s, .true.)
    call read_nc_var("unit_test_diags.nc", "Ctrl_prec", vals)
    call check(error, (size(vals) >= npts) .and. (mod(size(vals), npts) == 0), &
               more="controlled forcing diagnostics: Ctrl_prec is in the file")
    if ((size(vals) >= npts) .and. (mod(size(vals), npts) == 0)) &
      call check_real(error, maxval(abs(vals(size(vals)-npts+1:) - want)), 0.0, thr=1.0e-6*maxval(abs(want)), &
                      more="controlled forcing diagnostics: Ctrl_prec is the integrated precipitation [kg m-2 s-1]")
  end associate
  call controlled_forcing_end(CS)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_ctrl_diagnostics

end module MOM_user_ctrl_tests
