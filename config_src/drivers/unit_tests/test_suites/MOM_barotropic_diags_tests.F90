! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the split-explicit barotropic solver.
!!
!! FMS stops a program that registers a requested diagnostic twice, so a driver that requests diagnostics of the
!! solver can initialize it only once, and has a single test that steps it.  The test closes the diagnostic manager,
!! which writes the posted values to the file unit_test_diags.nc, where they are read back and compared in MKS units
!! with the expected values (to the single precision of the file), which also tests the conversion factors of the
!! registrations in a driver with dimensional rescaling.  The diag_table of the test fixture asks for instantaneous
!! values, so a diagnostic that is posted at every barotropic step (the "hifreq" diagnostics) has the value of the
!! last step in the file.  The step is taken at the end of the first output interval of the diag_table.
!!
!! Most tests step a zonal wave that the pressure force drives: the sea surface is flat, and the height that the
!! baroclinic pressure force used is -A*cos(kx), so the barotropic pressure force sees an anomaly of A*cos(kx) while
!! the column thickness that a linear wave drag uses is the same at every face.  The solver then follows the 2 x 2
!! recurrence of MOM_barotropic_tests (with a constant fraction of the velocity that remains after each step with a
!! linear wave drag), from which the time-means of the pressure force and of the wave drag, the filtered velocity at
!! the end of the step and the values of the last barotropic step follow.  The tests and their drivers are:
!!  - test_MOM_barotropic_diags (and _rescaled): every diagnostic that the solver registers without open
!!    boundaries, with a BT_cont_type, ADJUST_BT_CONT, the default filter and a linear wave drag with a uniform rate
!!    (BT_LINEAR_WAVE_DRAG registers the wave drag diagnostics without a BT_WAVE_DRAG_FILE, with a drag of zero that
!!    the test replaces).  The step is taken once with averaging disabled and again, from the same state, with
!!    averaging enabled, and the results must be bitwise identical, so posting the diagnostics does not change the
!!    answers.  BTC_FA_u_rat0, BTC_FA_v_rat0 and BTC_FA_h_rat0 are not requested, because their registrations are
!!    commented out in MOM_barotropic.
!!  - test_MOM_barotropic_diags_old: the answers of BAROTROPIC_ANSWER_DATE = 20180101, in which the time-means of
!!    the accelerations are accumulated with weights that are not normalized and are divided by the sum of the
!!    weights only when the diagnostic is posted.  The non-Boussinesq solver raises the answer date to at least
!!    20230701, so this test is only meaningful in the Boussinesq equations.
!!  - test_MOM_barotropic_diags_old_drag: the wave drag diagnostics with the older answers, which are registered but
!!    never posted (bug #204), so this test fails on purpose.
!!  - test_MOM_barotropic_diags_proj: the high frequency diagnostics with BT_PROJECT_VELOCITY, in which the
!!    predicted height is the height itself.
!!  - test_MOM_barotropic_diags_obc_u and _obc_v: Flather boundaries with a sea surface height and an inflow
!!    velocity outside, which drive an inflow, so the diagnostics of the outer state and the transports are not
!!    zero.  A second test reads the units of the outer velocities, which are registered as 'm' instead of 'm s-1'
!!    (bug #205), so it fails on purpose.
!!  - test_MOM_barotropic_diags_avg, which requests no diagnostics: with GRADUAL_BT_ICS the solver stores its
!!    final velocity as the initial velocity of the next step only when averaging is enabled, which in a split RK2
!!    step happens in the corrector and not in the predictor, and the time-mean accelerations that are stored for
!!    the baroclinic solver (accel_diag_ptrs) are checked with the current and the older answers.  With the older
!!    answers, the stored pressure force and Coriolis accelerations are only divided by the sum of the weights if
!!    PFuBT or CoruBT are posted, and the wave drag never is (bug #203), so that test fails on purpose.
module MOM_barotropic_diags_tests

use MOM_barotropic_tests, only : bt_state, init_bt, start_bt, set_eta, step_bt, end_bt, build_bt_obc, free_bt_obc
use MOM_barotropic_tests, only : fill_BT_cont, wave_number, wave_recurrence, filter_weight, area_sum, eta_ref, iw
use MOM_barotropic_tests, only : dt_s, dtbt_s, amp_m
use MOM_diag_mediator, only : diag_mediator_end
use MOM_diag_mediator_tests, only : read_var, post_secs, missing
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real, remove_file
use MOM_time_manager, only : set_time
use netcdf, only : nf90_open, nf90_close, nf90_get_att, nf90_inq_varid, nf90_nowrite, nf90_noerr
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_old_tests, collect_old_drag_tests, collect_proj_tests
public :: collect_obc_u_tests, collect_obc_v_tests, collect_avg_tests

real, parameter :: be = 0.2          !< The value of BEBT in the tests [nondim]
real, parameter :: drag_mks = 0.1    !< The piston velocity of the linear wave drag of the tests [m s-1]
real, parameter :: file_rtol = 1.0e-6 !< The tolerance of the values in the file, which are single precision,
                                     !! relative to the largest expected value of a diagnostic [nondim]
real, parameter :: ssh_out_m = 0.2   !< The sea surface height outside the Flather boundaries [m]
real, parameter :: vel_out_mks = -0.02 !< The normal velocity outside the Flather boundaries, which flows into
                                     !! the domain [m s-1]

!> The amplitudes of a zonal wave that follow from the recurrence of the barotropic scheme, in MKS units.  The
!! heights are amplitudes of cos(kx) at the tracer points, and the velocities and accelerations are amplitudes of
!! sin(kx) at the zonal faces.
type :: wave_amps
  real :: eta_end = 0.0     !< The filtered sea surface height at the end of the step [m]
  real :: u_end = 0.0       !< The filtered velocity at the end of the step [m s-1]
  real :: uav = 0.0         !< The time-mean of the velocity that gives the transports [m s-1]
  real :: pf = 0.0          !< The time-mean pressure force acceleration [m s-2]
  real :: ld = 0.0          !< The time-mean linear wave drag acceleration [m s-2]
  real :: a_last = 0.0      !< The sea surface height after the last barotropic step [m]
  real :: a_pred_last = 0.0 !< The height that the pressure force of the last barotropic step used [m]
  real :: u_last = 0.0      !< The velocity after the last barotropic step [m s-1]
  real :: trans_last = 0.0  !< The velocity that gave the transport of the last barotropic step [m s-1]
end type wave_amps

!> A copy of the results of a barotropic step, to compare two steps bitwise
type :: step_copy
  real, allocatable :: eta_out(:,:) !< The final sea surface height [H ~> m or kg m-2]
  real, allocatable :: etaav(:,:)   !< The time-mean sea surface height [H ~> m or kg m-2]
  real, allocatable :: ubtav(:,:)   !< The time-mean zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: vbtav(:,:)   !< The time-mean meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: uhbtav(:,:)  !< The time-mean zonal transport [H L2 T-1 ~> m3 s-1 or kg s-1]
  real, allocatable :: vhbtav(:,:)  !< The time-mean meridional transport [H L2 T-1 ~> m3 s-1 or kg s-1]
  real, allocatable :: acc_u(:,:,:) !< The zonal layer accelerations [L T-2 ~> m s-2]
  real, allocatable :: acc_v(:,:,:) !< The meridional layer accelerations [L T-2 ~> m s-2]
end type step_copy

contains

!> Collect the test of the diagnostics of the solver without open boundaries
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("barotropic diagnostics are bitwise neutral and have the expected values", test_diags) ]
end subroutine collect_tests

!> Collect the test of the diagnostics with the older answers of the solver
subroutine collect_old_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics of the accelerations with the older answers", test_diags_old) ]
end subroutine collect_old_tests

!> Collect the test of the wave drag diagnostics with the older answers of the solver
subroutine collect_old_drag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("wave drag diagnostics with the older answers (bug #204)", test_diags_old_drag) ]
end subroutine collect_old_drag_tests

!> Collect the test of the high frequency diagnostics with the projection of the velocity
subroutine collect_proj_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("high frequency diagnostics with BT_PROJECT_VELOCITY", test_diags_proj) ]
end subroutine collect_proj_tests

!> Collect the tests of the diagnostics of open boundaries with zonal faces
subroutine collect_obc_u_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics of the inflow through zonal Flather boundaries", test_diags_obc_u), &
            new_unittest("units of the outer zonal velocity (bug #205)", test_units_obc_u) ]
end subroutine collect_obc_u_tests

!> Collect the tests of the diagnostics of open boundaries with meridional faces
subroutine collect_obc_v_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics of the inflow through meridional Flather boundaries", test_diags_obc_v), &
            new_unittest("units of the outer meridional velocity (bug #205)", test_units_obc_v) ]
end subroutine collect_obc_v_tests

!> Collect the tests of the dependence of the solver on whether averaging is enabled, with no diagnostics requested
subroutine collect_avg_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("GRADUAL_BT_ICS stores the velocity only when averaging", test_gradual_ics), &
    new_unittest("stored accelerations are time-means", test_adp_means), &
    new_unittest("stored accelerations with the older answers (bug #203)", test_adp_means_old) ]
end subroutine collect_avg_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> The position of a tracer point from the western edge of the computational domain [L ~> m]
real function x_t(fx, i)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: i  !< The i-index of the tracer point, possibly in the halo

  x_t = (real(iw(fx%G, i) - fx%G%isc) + 0.5) * fx%G%dxT(fx%G%isc,fx%G%jsc)
end function x_t

!> Set up the solver for a zonal wave that the pressure force drives, with a flat sea surface and a height of
!! -amp_m*cos(kx) for the baroclinic pressure force, with BEBT = 0.2 and a barotropic time step of 300 s.
subroutine setup_forced_wave(fx, st, name, extra, cont_mode, drag)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(bt_state),          intent(inout) :: st    !< The state, which is initialized here
  character(len=*),        intent(in)    :: name  !< A name for the test
  character(len=*),        intent(in)    :: extra(:) !< Lines of MOM_input text for the test
  integer,                 intent(in)    :: cont_mode !< 0 to find the face areas from the depths, 1 from a
                                                 !! BT_cont_type, or 2 from this type with reference transports
  logical,                 intent(in)    :: drag  !< If true, set a linear wave drag with the piston velocity
                                                 !! drag_mks, for which the lines must set BT_LINEAR_WAVE_DRAG
  ! Local variables
  character(len=60), allocatable :: lines(:)
  integer :: i, j

  allocate(lines(size(extra)+4))
  lines(1:2) = [character(len=60) :: 'USE_BT_CONT_TYPE = False', 'BT_THICK_SCHEME = ARITHMETIC']
  if (cont_mode > 0) lines(1:2) = [character(len=60) :: 'USE_BT_CONT_TYPE = True', 'BT_THICK_SCHEME = FROM_BT_CONT']
  lines(3:4) = [character(len=60) :: 'DTBT = 300.0', 'BEBT = 0.2']
  lines(5:) = extra
  call init_bt(fx, st, name, lines)
  call start_bt(fx, st)
  if (cont_mode > 0) call fill_BT_cont(fx, st, cont_mode == 2)
  call set_eta(fx, st, 0)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%eta_PF(i,j) = eta_ref(fx) - amp_m * fx%GV%m_to_H * cos(wave_number(fx%G) * x_t(fx, i))
  enddo ; enddo
  if (drag) then
    st%CS%lin_drag_u(:,:) = drag_mks * fx%GV%m_to_H * fx%US%T_to_s
    st%CS%lin_drag_v(:,:) = drag_mks * fx%GV%m_to_H * fx%US%T_to_s
  endif
  deallocate(lines)
end subroutine setup_forced_wave

!> Release the state of a test, with any reference transports that fill_BT_cont set up
subroutine finish_wave(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(bt_state),          intent(inout) :: st !< The state
  if (associated(st%uh0)) deallocate(st%uh0, st%vh0, st%u_uh0, st%v_vh0)
  call end_bt(fx, st)
end subroutine finish_wave

!> Find the amplitudes of a zonal wave from the recurrence of the scheme with BEBT = 0.2, with a uniform linear
!! wave drag and a pressure force that the height of the baroclinic pressure force offsets by a constant amount.
subroutine wave_means(fx, project, filtered, drag, a0, u0, apf, wa)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  logical,         intent(in)  :: project    !< The value of BT_PROJECT_VELOCITY
  logical,         intent(in)  :: filtered   !< If true, the filter of the default width is used
  real,            intent(in)  :: drag       !< The piston velocity of the linear wave drag [H T-1 ~> m s-1]
  real,            intent(in)  :: a0         !< The initial amplitude of the height [H ~> m or kg m-2]
  real,            intent(in)  :: u0         !< The initial amplitude of the velocity [L T-1 ~> m s-1]
  real,            intent(in)  :: apf        !< The amplitude of the height that the baroclinic pressure force
                                             !! used, or its equivalent for a uniform forcing [H ~> m or kg m-2]
  type(wave_amps), intent(out) :: wa         !< The amplitudes in MKS units
  ! Local variables
  real, allocatable :: a(:), U(:), a_pred(:) ! The amplitudes of the height [H ~> m or kg m-2] and velocity
                  ! [L T-1 ~> m s-1] at the ends of the steps, and the heights that the pressure force used [H]
  real, allocatable :: wt_eta(:), wt_accel(:) ! The raw weights of the time steps [nondim]
  real :: dx, K, D, g, dtbt, dt_filt ! The grid spacing [L ~> m], the discrete wave number [L-1 ~> m-1], the
                  ! thickness [H ~> m or kg m-2], gravity [L2 H-1 T-2 ~> m s-2], the barotropic time step [T ~> s]
                  ! and the half width of the filter [T ~> s]
  real :: q       ! The fraction of the velocity that remains after each step [nondim]
  real :: ray     ! The rate of the linear drag [T-1 ~> s-1]
  real :: trans   ! The velocity that gives the transport of a step [L T-1 ~> m s-1]
  real :: s_eta, s_acc ! The sums of the weights [nondim]
  real :: eta_end, etaav ! Weighted sums of heights [H ~> m or kg m-2]
  real :: u_end, uav ! Weighted sums of velocities [L T-1 ~> m s-1]
  real :: pf, ld  ! Weighted sums of accelerations [L T-2 ~> m s-2]
  integer :: n, nstep, nt, is, js

  is = fx%G%isc ; js = fx%G%jsc
  dx = fx%G%dxT(is,js) ; K = 2.0 * sin(0.5*wave_number(fx%G)*dx) / dx
  D = fx%G%bathyT(is,js) * fx%GV%Z_to_H ; g = fx%GV%g_Earth * fx%GV%H_to_Z
  nstep = nint(dt_s / dtbt_s) ; dtbt = dt_s * fx%US%s_to_T / real(nstep)
  dt_filt = 0.0 ; if (filtered) dt_filt = 0.125 * dt_s * fx%US%s_to_T
  nt = nstep + ceiling(dt_filt / dtbt)
  q = D / (D + drag * dtbt) ; ray = drag / D
  allocate(a(0:nt), U(0:nt), a_pred(nt), wt_eta(nt), wt_accel(nt+1))
  a(0) = a0 ; U(0) = u0
  call wave_recurrence(nt, nstep, dtbt, K, D, g, be, project, a, U, a_pred, apf, apf, 0.0, rem=q)
  ! The weights of the heights and of the end velocity are those of the filter, and the accelerations and the
  ! transports have the sums of the filter weights of the steps from each step to the end.
  do n=1,nt ; wt_eta(n) = filter_weight(n, nstep, dtbt, dt_filt) ; enddo
  wt_accel(nt+1) = 0.0
  do n=nt,1,-1 ; wt_accel(n) = wt_accel(n+1) + wt_eta(n) ; enddo
  s_eta = 0.0 ; s_acc = 0.0 ; eta_end = 0.0 ; etaav = 0.0 ; u_end = 0.0 ; uav = 0.0 ; pf = 0.0 ; ld = 0.0
  do n=1,nt
    if (project) then
      trans = (1.0+be) * U(n) - be * U(n-1)
    else
      trans = be * U(n) + (1.0-be) * U(n-1)
    endif
    s_eta = s_eta + wt_eta(n) ; s_acc = s_acc + wt_accel(n)
    eta_end = eta_end + wt_eta(n) * a(n)
    u_end = u_end + wt_eta(n) * U(n)
    uav = uav + wt_accel(n) * trans
    pf = pf + wt_accel(n) * (g * K * (a_pred(n) - apf))
    ld = ld - wt_accel(n) * (U(n) * ray)
  enddo
  wa%eta_end = (eta_end / s_eta) * fx%GV%H_to_m
  wa%u_end = (u_end / s_eta) * fx%US%L_T_to_m_s
  wa%uav = (uav / s_acc) * fx%US%L_T_to_m_s
  wa%pf = (pf / s_acc) * fx%US%L_T2_to_m_s2
  wa%ld = (ld / s_acc) * fx%US%L_T2_to_m_s2
  wa%a_last = a(nt) * fx%GV%H_to_m
  wa%a_pred_last = a_pred(nt) * fx%GV%H_to_m
  wa%u_last = U(nt) * fx%US%L_T_to_m_s
  if (project) then
    wa%trans_last = ((1.0+be) * U(nt) - be * U(nt-1)) * fx%US%L_T_to_m_s
  else
    wa%trans_last = (be * U(nt) + (1.0-be) * U(nt-1)) * fx%US%L_T_to_m_s
  endif
  deallocate(a, U, a_pred, wt_eta, wt_accel)
end subroutine wave_means

!> Check the final height, the time-mean velocity and transport and the layer accelerations of a wave against the
!! amplitudes from the recurrence, to a relative tolerance of 1e-9.
subroutine check_wave_state(error, fx, st, wa, acc)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  type(bt_state),          intent(in) :: st  !< The state after the step
  type(wave_amps),         intent(in) :: wa  !< The amplitudes from the recurrence
  real,                    intent(in) :: acc !< The amplitude of the layer accelerations [m s-2]
  ! Local variables
  real :: err_eta, err_u, err_uh, err_acc ! The largest differences [m], [m s-1], [m3 s-1] and [m s-2]
  real :: k0 ! The wave number [L-1 ~> m-1]
  real :: D_m, dy_m ! The depth [m] and the width of a face [m]
  real :: sn ! The sine of the phase of a face [nondim]
  integer :: i, j, k, is, ie, js, je

  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  k0 = wave_number(fx%G)
  D_m = fx%G%bathyT(is,js) * fx%US%Z_to_m ; dy_m = fx%G%dy_Cu(is,js) * fx%US%L_to_m
  err_eta = 0.0 ; err_u = 0.0 ; err_uh = 0.0 ; err_acc = 0.0
  do j=js,je ; do i=is,ie
    err_eta = max(err_eta, abs((st%eta_out(i,j) - eta_ref(fx)) * fx%GV%H_to_m - wa%eta_end * cos(k0*x_t(fx, i))))
  enddo ; enddo
  do j=js,je ; do i=is-1,ie
    sn = sin(k0 * real(i - is + 1) * fx%G%dxT(is,js))
    err_u = max(err_u, abs(st%CS%ubtav(i,j) * fx%US%L_T_to_m_s - wa%uav * sn))
    err_uh = max(err_uh, abs(st%uhbtav(i,j) * fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T - &
                             wa%uav * sn * D_m * dy_m))
    do k=1,fx%GV%ke
      err_acc = max(err_acc, abs(st%acc_u(i,j,k) * fx%US%L_T2_to_m_s2 - acc * sn))
    enddo
  enddo ; enddo
  call check_real(error, err_eta / abs(wa%eta_end), 0.0, thr=1.0e-9, &
                  more="final sea surface height of the wave, relative to its amplitude")
  call check_real(error, err_u / abs(wa%uav), 0.0, thr=1.0e-9, &
                  more="time-mean barotropic velocity of the wave, relative to its amplitude")
  call check_real(error, err_uh / abs(wa%uav * D_m * dy_m), 0.0, thr=1.0e-8, &
                  more="time-mean transport of the wave, relative to its amplitude")
  call check_real(error, err_acc / abs(acc), 0.0, thr=1.0e-9, &
                  more="layer accelerations of the wave, relative to their amplitude")
end subroutine check_wave_state

!> Copy the results of a step
subroutine save_step(st, cp)
  type(bt_state),  intent(in)    :: st !< The state after the step
  type(step_copy), intent(inout) :: cp !< The copy of the results
  cp%eta_out = st%eta_out ; cp%etaav = st%etaav
  cp%ubtav = st%CS%ubtav ; cp%vbtav = st%CS%vbtav
  cp%uhbtav = st%uhbtav ; cp%vhbtav = st%vhbtav
  cp%acc_u = st%acc_u ; cp%acc_v = st%acc_v
end subroutine save_step

!> Check that the results of a step are bitwise identical to a copy, on the computational domain
subroutine check_same_step(error, fx, st, cp, what)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(bt_state),          intent(in) :: st !< The state after the step
  type(step_copy),         intent(in) :: cp !< The copy of the results of the other step
  character(len=*),        intent(in) :: what !< A description of the two steps
  integer :: is, ie, js, je

  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  call check(error, count(st%eta_out(is:ie,js:je) /= cp%eta_out(is:ie,js:je)), 0, more="eta_out "//what)
  call check(error, count(st%etaav(is:ie,js:je) /= cp%etaav(is:ie,js:je)), 0, more="etaav "//what)
  call check(error, count(st%CS%ubtav(is-1:ie,js:je) /= cp%ubtav(is-1:ie,js:je)), 0, more="ubtav "//what)
  call check(error, count(st%CS%vbtav(is:ie,js-1:je) /= cp%vbtav(is:ie,js-1:je)), 0, more="vbtav "//what)
  call check(error, count(st%uhbtav(is-1:ie,js:je) /= cp%uhbtav(is-1:ie,js:je)), 0, more="uhbtav "//what)
  call check(error, count(st%vhbtav(is:ie,js-1:je) /= cp%vhbtav(is:ie,js-1:je)), 0, more="vhbtav "//what)
  call check(error, count(st%acc_u(is-1:ie,js:je,:) /= cp%acc_u(is-1:ie,js:je,:)), 0, more="acc_u "//what)
  call check(error, count(st%acc_v(is:ie,js-1:je,:) /= cp%acc_v(is:ie,js-1:je,:)), 0, more="acc_v "//what)
end subroutine check_same_step

!> The values at the tracer points of the computational domain of amp*cos(kx) [A]
function t_wave(fx, amp) result(f)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  real,                    intent(in) :: amp !< The amplitude [A]
  real, allocatable :: f(:,:,:) ! The values [A]
  integer :: i, j

  allocate(f(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,1))
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    f(i,j,1) = amp * cos(wave_number(fx%G) * x_t(fx, i))
  enddo ; enddo
end function t_wave

!> The values at the zonal faces of the computational domain of amp*sin(kx) [A]
function u_wave(fx, amp) result(f)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  real,                    intent(in) :: amp !< The amplitude [A]
  real, allocatable :: f(:,:,:) ! The values [A]
  integer :: i, j

  allocate(f(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,1))
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
    f(i,j,1) = amp * sin(wave_number(fx%G) * real(i - fx%G%isc + 1) * fx%G%dxT(fx%G%isc,fx%G%jsc))
  enddo ; enddo
end function u_wave

!> A uniform value at the tracer points of the computational domain [A]
function t_val(fx, val) result(f)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  real,                    intent(in) :: val !< The value [A]
  real, allocatable :: f(:,:,:) ! The values [A]

  allocate(f(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,1), source=val)
end function t_val

!> A uniform value at the zonal faces of the computational domain, in nk layers [A]
function u_val(fx, val, nk) result(f)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  real,                    intent(in) :: val !< The value [A]
  integer,                 intent(in) :: nk  !< The number of layers
  real, allocatable :: f(:,:,:) ! The values [A]

  allocate(f(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,nk), source=val)
end function u_val

!> A uniform value at the meridional faces of the computational domain, in nk layers [A]
function v_val(fx, val, nk) result(f)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  real,                    intent(in) :: val !< The value [A]
  integer,                 intent(in) :: nk  !< The number of layers
  real, allocatable :: f(:,:,:) ! The values [A]

  allocate(f(fx%G%isc:fx%G%iec,fx%G%JscB:fx%G%JecB,nk), source=val)
end function v_val

!> The values of an array at the tracer points of the computational domain, times a conversion factor [B]
function t_mem(fx, arr, conv) result(f)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  real,                    intent(in) :: arr(fx%G%isd:,fx%G%jsd:) !< The array [A]
  real,                    intent(in) :: conv !< The conversion factor [B A-1 ~> 1]
  real, allocatable :: f(:,:,:) ! The values [B]

  allocate(f(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,1))
  f(:,:,1) = arr(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) * conv
end function t_mem

!> The values of an array of layers at the zonal faces of the computational domain, times a conversion factor [B]
function u_mem(fx, arr, conv) result(f)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  real,                    intent(in) :: arr(fx%G%IsdB:,fx%G%jsd:,:) !< The array [A]
  real,                    intent(in) :: conv !< The conversion factor [B A-1 ~> 1]
  real, allocatable :: f(:,:,:) ! The values [B]

  allocate(f(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,size(arr,3)))
  f(:,:,:) = arr(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,:) * conv
end function u_mem

!> The values of an array of layers at the meridional faces of the computational domain, times a conversion
!! factor [B]
function v_mem(fx, arr, conv) result(f)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  real,                    intent(in) :: arr(fx%G%isd:,fx%G%JsdB:,:) !< The array [A]
  real,                    intent(in) :: conv !< The conversion factor [B A-1 ~> 1]
  real, allocatable :: f(:,:,:) ! The values [B]

  allocate(f(fx%G%isc:fx%G%iec,fx%G%JscB:fx%G%JecB,size(arr,3)))
  f(:,:,:) = arr(fx%G%isc:fx%G%iec,fx%G%JscB:fx%G%JecB,:) * conv
end function v_mem

!> The values of a 2-d array at the zonal faces of the computational domain, times a conversion factor [B]
function u_mem2(fx, arr, conv) result(f)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  real,                    intent(in) :: arr(fx%G%IsdB:,fx%G%jsd:) !< The array [A]
  real,                    intent(in) :: conv !< The conversion factor [B A-1 ~> 1]
  real, allocatable :: f(:,:,:) ! The values [B]

  allocate(f(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,1))
  f(:,:,1) = arr(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec) * conv
end function u_mem2

!> The values of a 2-d array at the meridional faces of the computational domain, times a conversion factor [B]
function v_mem2(fx, arr, conv) result(f)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  real,                    intent(in) :: arr(fx%G%isd:,fx%G%JsdB:) !< The array [A]
  real,                    intent(in) :: conv !< The conversion factor [B A-1 ~> 1]
  real, allocatable :: f(:,:,:) ! The values [B]

  allocate(f(fx%G%isc:fx%G%iec,fx%G%JscB:fx%G%JecB,1))
  f(:,:,1) = arr(fx%G%isc:fx%G%iec,fx%G%JscB:fx%G%JecB) * conv
end function v_mem2

!> Open the diagnostic file after the diagnostic manager has been closed, or fail
subroutine open_diag_file(error, ncid, ok)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer, intent(out) :: ncid !< The netCDF file
  logical, intent(out) :: ok   !< True if the file was opened
  integer :: ierr ! A netCDF error code

  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  ok = (ierr == nf90_noerr)
  call check(error, ok, more="the diagnostic file unit_test_diags.nc can be opened")
end subroutine open_diag_file

!> Check that a diagnostic in the output file has the expected values in MKS units at the points that are not
!! masked, to within file_rtol of a scale, and the missing value at the masked points.
subroutine check_diag(error, ncid, name, expected, wet, scale, note)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: name !< The name of the diagnostic
  real,             intent(in) :: expected(:,:,:) !< The expected values at the computational points [A]
  logical,          intent(in) :: wet(:,:) !< True at the points that are not masked
  real,   optional, intent(in) :: scale !< The scale of the tolerance, by default the largest expected magnitude,
                                        !! and if it is 0 the values must be exact [A]
  character(len=*), optional, intent(in) :: note !< Text added to the end of a failure message
  ! Local variables
  real, allocatable :: vals(:) ! The values in the file, in the order of the file [A]
  character(len=:), allocatable :: tail ! The text added to the end of a failure message
  real :: err   ! The largest difference from the expected values [A]
  real :: scl   ! The scale of the tolerance [A]
  real :: val   ! A value from the file [A]
  integer :: n  ! The number of values in the file
  integer :: ni, nj, nk ! The numbers of points of the field in each direction
  integer :: n_bad_mask ! The number of masked points that are not missing or wet points that are missing
  integer :: i, j, k

  tail = "" ; if (present(note)) tail = note
  ni = size(expected, 1) ; nj = size(expected, 2) ; nk = size(expected, 3)
  call read_var(ncid, name, vals, n)
  call check(error, n == ni*nj*nk, &
             more=trim(name)//" is in the file with one value at every computational point"//tail)
  if (n /= ni*nj*nk) return
  err = 0.0 ; scl = 0.0 ; n_bad_mask = 0
  do k=1,nk ; do j=1,nj ; do i=1,ni
    val = vals(i + ni*(j-1) + ni*nj*(k-1))
    if (wet(i,j)) then
      if (val > 0.5*missing) then
        n_bad_mask = n_bad_mask + 1
      else
        err = max(err, abs(val - expected(i,j,k)))
      endif
      scl = max(scl, abs(expected(i,j,k)))
    elseif (val < 0.5*missing) then
      n_bad_mask = n_bad_mask + 1
    endif
  enddo ; enddo ; enddo
  if (present(scale)) scl = scale
  call check(error, n_bad_mask, 0, more="the number of points of "//trim(name)//" in the file that are missing "//&
             "where they are not masked or not missing where they are masked"//tail)
  if (scl > 0.0) err = err / scl
  call check_real(error, err, 0.0, thr=file_rtol, &
                  more="the largest difference of "//trim(name)//" in the file from the expected values, "//&
                       "relative to the largest expected value if it is not zero"//tail)
end subroutine check_diag

!> Check the units attribute of a variable in the output file
subroutine check_units(error, ncid, name, expected, note)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: name !< The name of the variable
  character(len=*), intent(in) :: expected !< The expected units
  character(len=*), optional, intent(in) :: note !< Text added to the end of a failure message
  character(len=100) :: text ! The attribute that is read
  character(len=:), allocatable :: tail ! The text added to the end of a failure message
  integer :: ierr, vid ! A netCDF error code and variable id

  tail = "" ; if (present(note)) tail = note
  text = ""
  ierr = nf90_inq_varid(ncid, name, vid)
  if (ierr == nf90_noerr) ierr = nf90_get_att(ncid, vid, "units", text)
  call check(error, ierr == nf90_noerr, more="the units of "//trim(name)//" can be read")
  call check(error, trim(text), expected, more="the units of "//trim(name)//tail)
end subroutine check_units

!> The masks of the tracer points and the faces of the computational domain
subroutine wet_masks(fx, wet_t, wet_u, wet_v)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  logical, allocatable, intent(out) :: wet_t(:,:) !< True at tracer points that are not masked
  logical, allocatable, intent(out) :: wet_u(:,:) !< True at zonal faces that are not masked
  logical, allocatable, intent(out) :: wet_v(:,:) !< True at meridional faces that are not masked

  wet_t = (fx%G%mask2dT(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) > 0.0)
  wet_u = (fx%G%mask2dCu(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec) > 0.0)
  wet_v = (fx%G%mask2dCv(fx%G%isc:fx%G%iec,fx%G%JscB:fx%G%JecB) > 0.0)
end subroutine wet_masks

! ----------------------------------------------------------------------------------------------------------------
!  Tests
! ----------------------------------------------------------------------------------------------------------------

!> Step the wave with a BT_cont_type, ADJUST_BT_CONT, the default filter and a linear wave drag, first with averaging
!! disabled and then from the same state with averaging enabled, so that every requested diagnostic is posted.  The
!! two steps must be bitwise identical, the results must follow the recurrence, and the diagnostics in the file
!! must have the values of the step.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  type(step_copy) :: off ! The results of the step with averaging disabled
  type(wave_amps) :: wa ! The amplitudes of the wave from the recurrence
  real, allocatable :: ubtav0(:,:), vbtav0(:,:) ! The time-mean velocities before the steps [L T-1 ~> m s-1]
  logical, allocatable :: wet_t(:,:), wet_u(:,:), wet_v(:,:) ! True at the points that are not masked
  real :: H_mks   ! The conversion from thicknesses to MKS [m H-1 ~> 1]
  real :: Q_mks   ! The conversion from transports to MKS [m3 T H-1 L-2 s-1 ~> 1]
  real :: A_mks   ! The conversion from face areas to MKS [m2 H-1 L-1 ~> 1]
  real :: dt      ! The baroclinic time step [s]
  real :: g_mks   ! The gravitational acceleration [m s-2]
  real :: q_rem   ! The fraction of the velocity that remains after each step with the drag [nondim]
  real :: D_m, dy_m ! The depth and the width of a face [m]
  real :: u_ref   ! The scale of the reference transports [m3 s-1]
  real :: apf     ! The amplitude of the height of the baroclinic pressure force [H ~> m or kg m-2]
  integer :: ncid ! The netCDF file
  integer :: is, js, nz
  logical :: ok

  call setup_forced_wave(fx, st, "bt_diags", [character(len=60) :: 'BT_PROJECT_VELOCITY = False', &
                         'ADJUST_BT_CONT = True', 'BT_LINEAR_WAVE_DRAG = True'], 2, .true.)
  is = fx%G%isc ; js = fx%G%jsc ; nz = fx%GV%ke
  ! The diag_table of the driver requests these, so they are registered.
  call check(error, st%CS%id_PFu_bt > 0, more="PFuBT is registered")
  call check(error, st%CS%id_LDu_bt > 0, more="WaveDraguBT is registered with BT_LINEAR_WAVE_DRAG and no file")
  call check(error, st%CS%id_eta_hifreq > 0, more="eta_hifreq is registered")
  call check(error, st%CS%id_BTC_FA_u_EE > 0, more="BTC_FA_u_EE is registered with USE_BT_CONT_TYPE")
  call check(error, st%CS%id_uhbt0 > 0, more="uhbt0 is registered")
  call check(error, st%CS%id_frhatu1 > 0, more="frhatu1 is registered")

  ! The step with averaging disabled, which does not post, is repeated with averaging enabled from the same state.
  ! The solver changes only the time-mean velocities of the state that it is given, apart from frhatu1, which is
  ! only a diagnostic (with GRADUAL_BT_ICS, ubt_IC also changes, and with BOUND_BT_CORRECTION, eta_cor).
  fx%Time = set_time(post_secs)
  ubtav0 = st%CS%ubtav ; vbtav0 = st%CS%vbtav
  call step_bt(fx, st)
  call save_step(st, off)
  st%CS%ubtav(:,:) = ubtav0(:,:) ; st%CS%vbtav(:,:) = vbtav0(:,:)
  call step_bt(fx, st, averaging=.true.)
  call check_same_step(error, fx, st, off, "is bitwise identical with averaging disabled and enabled")

  apf = -amp_m * fx%GV%m_to_H
  call wave_means(fx, .false., .true., drag_mks * fx%GV%m_to_H * fx%US%T_to_s, 0.0, 0.0, apf, wa)
  call check(error, abs(wa%ld) > 0.1*abs(wa%pf), more="the wave drag is a substantial part of the acceleration")
  ! The layers have the barotropic acceleration, which is the sum of the pressure force and the wave drag.
  call check_wave_state(error, fx, st, wa, wa%pf + wa%ld)

  H_mks = fx%GV%H_to_m ; Q_mks = fx%GV%H_to_m * fx%US%L_to_m * fx%US%L_T_to_m_s
  A_mks = fx%US%L_to_m * fx%GV%H_to_m ; dt = dt_s
  g_mks = fx%GV%g_Earth * fx%US%L_T_to_m_s**2 * fx%US%m_to_Z
  D_m = fx%G%bathyT(is,js) * fx%US%Z_to_m ; dy_m = fx%G%dy_Cu(is,js) * fx%US%L_to_m
  q_rem = D_m / (D_m + drag_mks * dtbt_s)
  u_ref = 0.05 * D_m * dy_m
  call wet_masks(fx, wet_t, wet_u, wet_v)

  call diag_mediator_end(set_time(post_secs), fx%diag, end_diag_manager=.true.)
  call open_diag_file(error, ncid, ok)
  if (ok) then
    ! The time-mean accelerations, with no rotation and no forcing from the baroclinic solver
    call check_diag(error, ncid, "PFuBT", u_wave(fx, wa%pf), wet_u)
    call check_diag(error, ncid, "PFvBT", v_val(fx, 0.0, 1), wet_v)
    call check_diag(error, ncid, "CoruBT", u_val(fx, 0.0, 1), wet_u)
    call check_diag(error, ncid, "CorvBT", v_val(fx, 0.0, 1), wet_v)
    call check_diag(error, ncid, "WaveDraguBT", u_wave(fx, wa%ld), wet_u)
    call check_diag(error, ncid, "WaveDragvBT", v_val(fx, 0.0, 1), wet_v)
    call check_diag(error, ncid, "u_accel_bt", u_wave(fx, wa%pf + wa%ld), wet_u)
    call check_diag(error, ncid, "v_accel_bt", v_val(fx, 0.0, 1), wet_v, scale=abs(wa%pf))
    call check_diag(error, ncid, "ubtforce", u_val(fx, 0.0, 1), wet_u)
    call check_diag(error, ncid, "vbtforce", v_val(fx, 0.0, 1), wet_v)
    ! The anomaly that the layer accelerations use is found from the mean of the initial height and the height after
    ! the last barotropic step, not the filtered final height.
    call check_diag(error, ncid, "etaPF_anom", t_wave(fx, 0.5*wa%a_last + amp_m), wet_t)
    ! The filtered velocities at the end of the step, and their changes from the start of the step
    call check_diag(error, ncid, "ubt", u_wave(fx, wa%u_end), wet_u)
    call check_diag(error, ncid, "vbt", v_val(fx, 0.0, 1), wet_v, scale=abs(wa%u_end))
    call check_diag(error, ncid, "ubt_dt", u_wave(fx, wa%u_end / dt), wet_u)
    call check_diag(error, ncid, "vbt_dt", v_val(fx, 0.0, 1), wet_v, scale=abs(wa%u_end / dt))
    call check_diag(error, ncid, "eta_bt", t_mem(fx, st%eta_out, H_mks), wet_t)
    call check_diag(error, ncid, "eta_st", t_mem(fx, st%eta, H_mks), wet_t)
    call check_diag(error, ncid, "ubt_st", u_val(fx, 0.0, 1), wet_u)
    call check_diag(error, ncid, "vbt_st", v_val(fx, 0.0, 1), wet_v)
    ! The time-means that the solver returns
    call check_diag(error, ncid, "ubtav", u_mem2(fx, st%CS%ubtav, fx%US%L_T_to_m_s), wet_u)
    call check_diag(error, ncid, "vbtav", v_mem2(fx, st%CS%vbtav, fx%US%L_T_to_m_s), wet_v, scale=abs(wa%uav))
    call check_diag(error, ncid, "uhbt", u_mem2(fx, st%uhbtav, Q_mks), wet_u)
    call check_diag(error, ncid, "vhbt", v_mem2(fx, st%vhbtav, Q_mks), wet_v, scale=abs(wa%uav*D_m*dy_m))
    call check_diag(error, ncid, "eta_cor", t_val(fx, 0.0), wet_t)
    ! The weights and remnants, and the gravity of the faces of each cell, which is 0 for the walls
    call check_diag(error, ncid, "visc_rem_u", u_val(fx, 1.0, nz), wet_u)
    call check_diag(error, ncid, "visc_rem_v", v_val(fx, 1.0, nz), wet_v)
    call check_diag(error, ncid, "bt_rem_u", u_val(fx, q_rem, 1), wet_u)
    call check_diag(error, ncid, "bt_rem_v", v_val(fx, q_rem, 1), wet_v)
    call check_diag(error, ncid, "frhatu", u_val(fx, 1.0/real(nz), nz), wet_u)
    call check_diag(error, ncid, "frhatv", v_val(fx, 1.0/real(nz), nz), wet_v)
    ! The fractions of the predictor were stored by the step with averaging disabled.
    call check_diag(error, ncid, "frhatu1", u_val(fx, 1.0/real(nz), nz), wet_u)
    call check_diag(error, ncid, "frhatv1", v_val(fx, 1.0/real(nz), nz), wet_v)
    call check_diag(error, ncid, "gtot_e", t_val(fx, g_mks), wet_t)
    call check_diag(error, ncid, "gtot_w", t_val(fx, g_mks), wet_t)
    call check_diag(error, ncid, "gtot_n", gtot_ns(fx, g_mks, 0), wet_t)
    call check_diag(error, ncid, "gtot_s", gtot_ns(fx, g_mks, -1), wet_t)
    ! The values of the last barotropic step
    call check_diag(error, ncid, "eta_hifreq", t_wave(fx, wa%a_last), wet_t)
    call check_diag(error, ncid, "eta_pred_hifreq", t_wave(fx, wa%a_pred_last), wet_t)
    call check_diag(error, ncid, "etaPF_hifreq", t_wave(fx, wa%a_pred_last + amp_m), wet_t)
    call check_diag(error, ncid, "ubt_hifreq", u_wave(fx, wa%u_last), wet_u)
    call check_diag(error, ncid, "vbt_hifreq", v_val(fx, 0.0, 1), wet_v, scale=abs(wa%u_last))
    call check_diag(error, ncid, "uhbt_hifreq", u_wave(fx, wa%trans_last * D_m * dy_m), wet_u)
    call check_diag(error, ncid, "vhbt_hifreq", v_val(fx, 0.0, 1), wet_v, scale=abs(wa%trans_last*D_m*dy_m))
    ! The face areas and velocities of the BT_cont_type, and the differences from the reference transports,
    ! which ADJUST_BT_CONT fits exactly
    call check_diag(error, ncid, "BTC_FA_u_EE", u_mem2(fx, st%BT_cont%FA_u_EE, A_mks), wet_u)
    call check_diag(error, ncid, "BTC_FA_u_E0", u_mem2(fx, st%BT_cont%FA_u_E0, A_mks), wet_u)
    call check_diag(error, ncid, "BTC_FA_u_WW", u_mem2(fx, st%BT_cont%FA_u_WW, A_mks), wet_u)
    call check_diag(error, ncid, "BTC_FA_u_W0", u_mem2(fx, st%BT_cont%FA_u_W0, A_mks), wet_u)
    call check_diag(error, ncid, "BTC_ubt_EE", u_mem2(fx, st%BT_cont%uBT_EE, fx%US%L_T_to_m_s), wet_u)
    call check_diag(error, ncid, "BTC_ubt_WW", u_mem2(fx, st%BT_cont%uBT_WW, fx%US%L_T_to_m_s), wet_u)
    call check_diag(error, ncid, "BTC_FA_v_NN", v_mem2(fx, st%BT_cont%FA_v_NN, A_mks), wet_v)
    call check_diag(error, ncid, "BTC_FA_v_N0", v_mem2(fx, st%BT_cont%FA_v_N0, A_mks), wet_v)
    call check_diag(error, ncid, "BTC_FA_v_SS", v_mem2(fx, st%BT_cont%FA_v_SS, A_mks), wet_v)
    call check_diag(error, ncid, "BTC_FA_v_S0", v_mem2(fx, st%BT_cont%FA_v_S0, A_mks), wet_v)
    call check_diag(error, ncid, "BTC_vbt_NN", v_mem2(fx, st%BT_cont%vBT_NN, fx%US%L_T_to_m_s), wet_v)
    call check_diag(error, ncid, "BTC_vbt_SS", v_mem2(fx, st%BT_cont%vBT_SS, fx%US%L_T_to_m_s), wet_v)
    call check_diag(error, ncid, "uhbt0", u_val(fx, 0.0, 1), wet_u, scale=u_ref)
    call check_diag(error, ncid, "vhbt0", v_val(fx, 0.0, 1), wet_v, scale=u_ref)
    ok = (nf90_close(ncid) == nf90_noerr)
  endif
  call remove_file("unit_test_diags.nc")
  call finish_wave(fx, st)
end subroutine test_diags

!> The gravity of the northern (offset 0) or southern (offset -1) faces of the tracer points, which is 0 at walls
!! [m s-2]
function gtot_ns(fx, g_mks, offset) result(f)
  type(test_fixture_type), intent(in) :: fx    !< The model setup
  real,                    intent(in) :: g_mks !< The gravitational acceleration [m s-2]
  integer,                 intent(in) :: offset !< The offset of the face from the tracer point in j
  real, allocatable :: f(:,:,:) ! The values [m s-2]
  integer :: i, j

  allocate(f(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,1))
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    f(i,j,1) = g_mks * fx%G%mask2dCv(i,j+offset)
  enddo ; enddo
end function gtot_ns

!> With the answers of 2018 the time-mean pressure force and Coriolis accelerations are posted after they are divided
!! by the sum of the weights, and those that are stored for the baroclinic solver are then the same.
subroutine test_diags_old(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  type(wave_amps) :: wa ! The amplitudes of the wave from the recurrence
  logical, allocatable :: wet_t(:,:), wet_u(:,:), wet_v(:,:) ! True at the points that are not masked
  integer :: ncid ! The netCDF file
  logical :: ok

  call setup_forced_wave(fx, st, "bt_diags_old", [character(len=60) :: 'BT_PROJECT_VELOCITY = False', &
                         'BAROTROPIC_ANSWER_DATE = 20180101'], 0, .false.)
  call check(error, fx%GV%Boussinesq, more="the older answers are only used in the Boussinesq equations")
  call check(error, st%CS%answer_date < 20190101, more="the answers of 2018 are used")
  call alloc_adp(fx, st, .false.)
  fx%Time = set_time(post_secs)
  call step_bt(fx, st, averaging=.true.)
  call wave_means(fx, .false., .true., 0.0, 0.0, 0.0, -amp_m * fx%GV%m_to_H, wa)
  call check_wave_state(error, fx, st, wa, wa%pf)
  call check_adp(error, fx, st, wa, .false., "")
  call dealloc_adp(st)

  call wet_masks(fx, wet_t, wet_u, wet_v)
  call diag_mediator_end(set_time(post_secs), fx%diag, end_diag_manager=.true.)
  call open_diag_file(error, ncid, ok)
  if (ok) then
    call check_diag(error, ncid, "PFuBT", u_wave(fx, wa%pf), wet_u)
    call check_diag(error, ncid, "PFvBT", v_val(fx, 0.0, 1), wet_v)
    call check_diag(error, ncid, "CoruBT", u_val(fx, 0.0, 1), wet_u)
    call check_diag(error, ncid, "CorvBT", v_val(fx, 0.0, 1), wet_v)
    call check_diag(error, ncid, "etaPF_anom", t_wave(fx, 0.5*wa%a_last + amp_m), wet_t)
    ok = (nf90_close(ncid) == nf90_noerr)
  endif
  call remove_file("unit_test_diags.nc")
  call finish_wave(fx, st)
end subroutine test_diags_old

!> With the answers of 2018 and a linear wave drag, the time-mean drag acceleration should be posted, but the branch
!! of the older answers never posts WaveDraguBT or WaveDragvBT (bug #204), so this test fails.
subroutine test_diags_old_drag(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  type(wave_amps) :: wa ! The amplitudes of the wave from the recurrence
  logical, allocatable :: wet_t(:,:), wet_u(:,:), wet_v(:,:) ! True at the points that are not masked
  character(len=*), parameter :: note = " (bug #204: WaveDrag[uv]BT are never posted with the older answers)"
  integer :: ncid ! The netCDF file
  logical :: ok

  call setup_forced_wave(fx, st, "bt_diags_old_drag", [character(len=60) :: 'BT_PROJECT_VELOCITY = False', &
                         'BAROTROPIC_ANSWER_DATE = 20180101', 'BT_LINEAR_WAVE_DRAG = True'], 0, .true.)
  call check(error, st%CS%id_LDu_bt > 0, more="WaveDraguBT is registered")
  fx%Time = set_time(post_secs)
  call step_bt(fx, st, averaging=.true.)
  call wave_means(fx, .false., .true., drag_mks * fx%GV%m_to_H * fx%US%T_to_s, 0.0, 0.0, &
                  -amp_m * fx%GV%m_to_H, wa)
  call check_wave_state(error, fx, st, wa, wa%pf + wa%ld)

  call wet_masks(fx, wet_t, wet_u, wet_v)
  call diag_mediator_end(set_time(post_secs), fx%diag, end_diag_manager=.true.)
  call open_diag_file(error, ncid, ok)
  if (ok) then
    call check_diag(error, ncid, "eta_bt", t_mem(fx, st%eta_out, fx%GV%H_to_m), wet_t)
    ! Bug #204: the expected values are those of the time-mean drag, as with the current answers.
    call check_diag(error, ncid, "WaveDraguBT", u_wave(fx, wa%ld), wet_u, note=note)
    call check_diag(error, ncid, "WaveDragvBT", v_val(fx, 0.0, 1), wet_v, scale=abs(wa%ld), note=note)
    ok = (nf90_close(ncid) == nf90_noerr)
  endif
  call remove_file("unit_test_diags.nc")
  call finish_wave(fx, st)
end subroutine test_diags_old_drag

!> With BT_PROJECT_VELOCITY the pressure force of a barotropic step uses the height at the start of the step, so the
!! predicted height that is posted at the end of a step is the height itself, and the anomaly that is posted for
!! the pressure force is that of this height, which the pressure force of the next step uses.
subroutine test_diags_proj(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  type(wave_amps) :: wa ! The amplitudes of the wave from the recurrence
  logical, allocatable :: wet_t(:,:), wet_u(:,:), wet_v(:,:) ! True at the points that are not masked
  real :: D_m, dy_m ! The depth and the width of a face [m]
  integer :: ncid ! The netCDF file
  logical :: ok

  call setup_forced_wave(fx, st, "bt_diags_proj", [character(len=60) :: 'BT_PROJECT_VELOCITY = True'], 0, .false.)
  fx%Time = set_time(post_secs)
  call step_bt(fx, st, averaging=.true.)
  call wave_means(fx, .true., .true., 0.0, 0.0, 0.0, -amp_m * fx%GV%m_to_H, wa)
  call check_wave_state(error, fx, st, wa, wa%pf)
  call check(error, abs(wa%a_last - wa%a_pred_last) > 1.0e-3*abs(wa%a_last), &
             more="the height of the last step differs from the height that its pressure force used")
  D_m = fx%G%bathyT(fx%G%isc,fx%G%jsc) * fx%US%Z_to_m ; dy_m = fx%G%dy_Cu(fx%G%isc,fx%G%jsc) * fx%US%L_to_m

  call wet_masks(fx, wet_t, wet_u, wet_v)
  call diag_mediator_end(set_time(post_secs), fx%diag, end_diag_manager=.true.)
  call open_diag_file(error, ncid, ok)
  if (ok) then
    call check_diag(error, ncid, "eta_hifreq", t_wave(fx, wa%a_last), wet_t)
    call check_diag(error, ncid, "eta_pred_hifreq", t_wave(fx, wa%a_last), wet_t)
    call check_diag(error, ncid, "etaPF_hifreq", t_wave(fx, wa%a_last + amp_m), wet_t)
    call check_diag(error, ncid, "ubt_hifreq", u_wave(fx, wa%u_last), wet_u)
    call check_diag(error, ncid, "uhbt_hifreq", u_wave(fx, wa%trans_last * D_m * dy_m), wet_u)
    call check_diag(error, ncid, "eta_bt", t_mem(fx, st%eta_out, fx%GV%H_to_m), wet_t)
    call check_diag(error, ncid, "ubtav", u_wave(fx, wa%uav), wet_u)
    ok = (nf90_close(ncid) == nf90_noerr)
  endif
  call remove_file("unit_test_diags.nc")
  call finish_wave(fx, st)
end subroutine test_diags_proj

!> Flather boundaries on zonal faces with a higher sea surface and an inflow outside
subroutine test_diags_obc_u(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call obc_flather_diags(error, "bt_diags_obc_u", 3)
end subroutine test_diags_obc_u

!> Flather boundaries on meridional faces with a higher sea surface and an inflow outside
subroutine test_diags_obc_v(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call obc_flather_diags(error, "bt_diags_obc_v", 4)
end subroutine test_diags_obc_v

!> Step a fluid at rest with a flat sea surface, with an eastern (kind 3) or northern (kind 4) Flather boundary,
!! outside which the sea surface is higher by ssh_out_m and the velocity is vel_out_mks into the domain, and a
!! boundary with a zero gradient on the other side.  The inflow raises the volume of the domain by the time-mean
!! transports through the boundaries over the step, and the diagnostics of the outer state at the boundaries have
!! the values that were set, and zero at the other faces.
subroutine obc_flather_diags(error, name, kind)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: name !< A name for the test
  integer,          intent(in) :: kind !< The set of boundaries of build_bt_obc, which is 3 or 4
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  logical, allocatable :: wet_t(:,:), wet_u(:,:), wet_v(:,:) ! True at the points that are not masked
  real, allocatable :: ssh_exp(:,:,:), vel_exp(:,:,:) ! The expected outer height [m] and velocity [m s-1]
  real :: Q_mks   ! The conversion from transports to MKS [m3 T H-1 L-2 s-1 ~> 1]
  real :: t_flather, t_gradient ! The transports through the Flather and zero-gradient boundaries, positive to the
                  ! east or north [m3 s-1]
  real :: vol     ! The change in the volume of the domain [m3]
  integer :: ncid ! The netCDF file
  integer :: n, i, j, is, ie, js, je, f_flather, f_gradient
  logical :: ok

  call init_bt(fx, st, name, [character(len=60) :: 'USE_BT_CONT_TYPE = True', 'BT_THICK_SCHEME = FROM_BT_CONT', &
               'DTBT = 300.0', 'BEBT = 0.2'])
  call build_bt_obc(fx, st, kind)
  do n=1,st%OBC%number_of_segments ; if (st%OBC%segment(n)%Flather) then
    st%OBC%segment(n)%SSH(:,:) = ssh_out_m * fx%US%m_to_Z
    st%OBC%segment(n)%normal_vel_bt(:,:) = vel_out_mks * fx%US%m_s_to_L_T
  endif ; enddo
  call start_bt(fx, st)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  call fill_BT_cont(fx, st, .false.)
  call set_eta(fx, st, 0)
  if (kind == 3) then
    call check(error, (st%CS%id_SSH_u_OBC > 0) .and. (st%CS%id_ubt_OBC > 0), &
               more="the diagnostics of the outer zonal state are registered")
  else
    call check(error, (st%CS%id_SSH_v_OBC > 0) .and. (st%CS%id_vbt_OBC > 0), &
               more="the diagnostics of the outer meridional state are registered")
  endif
  fx%Time = set_time(post_secs)
  call step_bt(fx, st, averaging=.true.)

  ! The transports through the boundaries, with the eastern or northern Flather boundary at the face isc+2 or
  ! jsc+1 and the zero-gradient boundary at isc+5 or jsc+3
  Q_mks = fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T
  t_flather = 0.0 ; t_gradient = 0.0
  if (kind == 3) then
    f_flather = is + 2 ; f_gradient = is + 5
    do j=js,je
      t_flather = t_flather + st%uhbtav(f_flather,j) * Q_mks
      t_gradient = t_gradient + st%uhbtav(f_gradient,j) * Q_mks
    enddo
  else
    f_flather = js + 1 ; f_gradient = js + 3
    do i=is,ie
      t_flather = t_flather + st%vhbtav(i,f_flather) * Q_mks
      t_gradient = t_gradient + st%vhbtav(i,f_gradient) * Q_mks
    enddo
  endif
  vol = area_sum(fx%G, st%eta_out - eta_ref(fx)) * fx%GV%H_to_m * fx%US%L_to_m**2
  call check(error, t_flather < 0.0, more="the higher sea surface and the velocity outside drive an inflow")
  call check(error, abs(vol) > 0.0, more="the volume of the domain changes")
  call check_real(error, vol, dt_s * (t_gradient - t_flather), rel=.true., thr=1.0e-9, &
                  more="the volume of the domain changes by the time-mean transports through the boundaries")

  call wet_masks(fx, wet_t, wet_u, wet_v)
  call diag_mediator_end(set_time(post_secs), fx%diag, end_diag_manager=.true.)
  call open_diag_file(error, ncid, ok)
  if (ok) then
    call check_diag(error, ncid, "eta_bt", t_mem(fx, st%eta_out, fx%GV%H_to_m), wet_t)
    if (kind == 3) then
      ssh_exp = u_val(fx, 0.0, 1) ; vel_exp = u_val(fx, 0.0, 1)
      ssh_exp(f_flather-fx%G%IscB+1,:,1) = ssh_out_m ; vel_exp(f_flather-fx%G%IscB+1,:,1) = vel_out_mks
      call check_diag(error, ncid, "SSH_u_OBC", ssh_exp, wet_u)
      call check_diag(error, ncid, "ubt_OBC", vel_exp, wet_u)
      call check_diag(error, ncid, "uhbt", u_mem2(fx, st%uhbtav, Q_mks), wet_u)
      call check_diag(error, ncid, "ubtav", u_mem2(fx, st%CS%ubtav, fx%US%L_T_to_m_s), wet_u)
    else
      ssh_exp = v_val(fx, 0.0, 1) ; vel_exp = v_val(fx, 0.0, 1)
      ssh_exp(:,f_flather-fx%G%JscB+1,1) = ssh_out_m ; vel_exp(:,f_flather-fx%G%JscB+1,1) = vel_out_mks
      call check_diag(error, ncid, "SSH_v_OBC", ssh_exp, wet_v)
      call check_diag(error, ncid, "vbt_OBC", vel_exp, wet_v)
      call check_diag(error, ncid, "vhbt", v_mem2(fx, st%vhbtav, Q_mks), wet_v)
      call check_diag(error, ncid, "vbtav", v_mem2(fx, st%CS%vbtav, fx%US%L_T_to_m_s), wet_v)
    endif
    ok = (nf90_close(ncid) == nf90_noerr)
  endif
  ! The file is kept for the test of the units, which follows.
  call free_bt_obc(st)
  nullify(st%OBC)
  call end_bt(fx, st)
end subroutine obc_flather_diags

!> The units of the outer state at zonal open boundaries, in the file that the previous test wrote
subroutine test_units_obc_u(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call obc_units(error, "SSH_u_OBC", "ubt_OBC")
end subroutine test_units_obc_u

!> The units of the outer state at meridional open boundaries, in the file that the previous test wrote
subroutine test_units_obc_v(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call obc_units(error, "SSH_v_OBC", "vbt_OBC")
end subroutine test_units_obc_v

!> Check the units of the outer height and velocity in the diagnostic file, and remove the file.  The velocities are
!! registered with units of 'm' (bug #205), so this fails.
subroutine obc_units(error, ssh_name, vel_name)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: ssh_name !< The name of the outer height diagnostic
  character(len=*), intent(in) :: vel_name !< The name of the outer velocity diagnostic
  integer :: ncid ! The netCDF file
  logical :: ok

  call open_diag_file(error, ncid, ok)
  if (ok) then
    call check_units(error, ncid, ssh_name, "m")
    call check_units(error, ncid, vel_name, "m s-1", note=" (bug #205: registered with units of 'm')")
    ok = (nf90_close(ncid) == nf90_noerr)
  endif
  call remove_file("unit_test_diags.nc")
end subroutine obc_units

!> With GRADUAL_BT_ICS the solver starts from the velocity that it stored at the end of the previous step, and
!! applies the difference from the velocity of the layers as a uniform forcing over the step.  It stores the
!! filtered final velocity only when averaging is enabled, as in the corrector step of the split RK2 scheme and not in
!! its predictor.  So a step with averaging disabled does not change the next step, and a step with averaging
!! enabled stores its filtered final velocity, from which the next step starts.
subroutine test_gradual_ics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  type(step_copy) :: off ! The results of the step with averaging disabled
  type(wave_amps) :: wa1, wa3 ! The amplitudes of the waves of the first and third steps from the recurrence
  real :: dx, K, g ! The grid spacing [L ~> m], the discrete wave number [L-1 ~> m-1] and gravity
                   ! [L2 H-1 T-2 ~> m s-2]
  real :: u1      ! The amplitude of the stored velocity [L T-1 ~> m s-1]
  real :: apf     ! The amplitude of the height of the baroclinic pressure force [H ~> m or kg m-2]
  real :: apf_ic  ! The amplitude of the height whose pressure force is the forcing of the stored velocity
                  ! [H ~> m or kg m-2]
  real :: err     ! The largest difference of the stored velocity from its expected value [m s-1]
  integer :: i, j, is, ie, js, je

  call setup_forced_wave(fx, st, "bt_gradual", [character(len=60) :: 'BT_PROJECT_VELOCITY = False', &
                         'DT_BT_FILTER = 0.0', 'GRADUAL_BT_ICS = True'], 0, .false.)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  call check(error, maxval(abs(st%CS%ubt_IC(is-1:ie,js:je))), 0.0, more="the initial stored velocity is 0")

  ! A step with averaging disabled leaves the stored velocity alone, so the next step is the same.
  call step_bt(fx, st)
  call save_step(st, off)
  call check(error, count(st%CS%ubt_IC(is-1:ie,js:je) /= 0.0), 0, &
             more="a step with averaging disabled does not store the velocity")
  call step_bt(fx, st, averaging=.true.)
  call check_same_step(error, fx, st, off, "of the step after one with averaging disabled is unchanged")

  ! A step with averaging enabled stores the filtered final velocity, which is that of the last step here.
  apf = -amp_m * fx%GV%m_to_H
  call wave_means(fx, .false., .false., 0.0, 0.0, 0.0, apf, wa1)
  err = 0.0
  do j=js,je ; do i=is-1,ie
    err = max(err, abs(st%CS%ubt_IC(i,j) * fx%US%L_T_to_m_s - &
                       wa1%u_end * sin(wave_number(fx%G) * real(i - is + 1) * fx%G%dxT(is,js))))
  enddo ; enddo
  call check_real(error, err / abs(wa1%u_end), 0.0, thr=1.0e-9, &
                  more="a step with averaging enabled stores its filtered final velocity")

  ! The next step starts from the stored velocity, and the forcing -u1/dt is the pressure force of a height of
  ! u1/(dt*g*K) in the recurrence.
  call step_bt(fx, st, averaging=.true.)
  dx = fx%G%dxT(is,js) ; K = 2.0 * sin(0.5*wave_number(fx%G)*dx) / dx ; g = fx%GV%g_Earth * fx%GV%H_to_Z
  u1 = wa1%u_end * fx%US%m_s_to_L_T
  apf_ic = u1 / ((dt_s * fx%US%s_to_T) * g * K)
  call wave_means(fx, .false., .false., 0.0, 0.0, u1, apf + apf_ic, wa3)
  ! The layer accelerations are those of the pressure force, without the forcing of the stored velocity.
  call check_wave_state(error, fx, st, wa3, wa3%pf + wa1%u_end / dt_s)
  ! The final velocity of this step, which it stores, is very different from that of the step before.
  err = 0.0
  do j=js,je ; do i=is-1,ie
    err = max(err, abs(st%CS%ubt_IC(i,j) * fx%US%L_T_to_m_s - &
                       wa3%u_end * sin(wave_number(fx%G) * real(i - is + 1) * fx%G%dxT(is,js))))
  enddo ; enddo
  call check_real(error, err / abs(wa1%u_end), 0.0, thr=1.0e-9, &
                  more="the next step with averaging enabled stores its own filtered final velocity")
  call check(error, abs(wa3%u_end - wa1%u_end) > 0.5*abs(wa1%u_end), &
             more="the step after one with averaging enabled differs substantially")
  call end_bt(fx, st)
end subroutine test_gradual_ics

!> Allocate the time-mean accelerations that the solver stores for the baroclinic solver
subroutine alloc_adp(fx, st, drag)
  type(test_fixture_type), intent(in)    :: fx   !< The model setup
  type(bt_state),          intent(inout) :: st   !< The state
  logical,                 intent(in)    :: drag !< If true, also allocate the linear wave drag accelerations

  allocate(st%ADp%bt_pgf_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(st%ADp%bt_pgf_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
  allocate(st%ADp%bt_cor_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.0)
  allocate(st%ADp%bt_cor_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.0)
  if (drag) then
    allocate(st%ADp%bt_lwd_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.0)
    allocate(st%ADp%bt_lwd_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.0)
  endif
end subroutine alloc_adp

!> Deallocate the time-mean accelerations that the solver stores for the baroclinic solver
subroutine dealloc_adp(st)
  type(bt_state), intent(inout) :: st !< The state

  deallocate(st%ADp%bt_pgf_u, st%ADp%bt_pgf_v, st%ADp%bt_cor_u, st%ADp%bt_cor_v)
  if (associated(st%ADp%bt_lwd_u)) deallocate(st%ADp%bt_lwd_u, st%ADp%bt_lwd_v)
end subroutine dealloc_adp

!> Check the time-mean accelerations that are stored for the baroclinic solver against the amplitudes of the wave.
!! The pressure force of every layer is the barotropic one, as pbce is the same in every layer.
subroutine check_adp(error, fx, st, wa, drag, note)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  type(bt_state),          intent(in) :: st   !< The state after the step
  type(wave_amps),         intent(in) :: wa   !< The amplitudes from the recurrence
  logical,                 intent(in) :: drag !< If true, check the linear wave drag accelerations
  character(len=*),        intent(in) :: note !< Text added to the end of a failure message
  ! Local variables
  real :: err_pf, err_ld, sn ! The largest differences [m s-2] and the sine of the phase of a face [nondim]
  integer :: i, j, k, is, ie, js, je, i0

  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  err_pf = 0.0 ; err_ld = 0.0
  do j=js,je ; do i=is-1,ie
    sn = sin(wave_number(fx%G) * real(i - is + 1) * fx%G%dxT(is,js))
    do k=1,fx%GV%ke
      err_pf = max(err_pf, abs(st%ADp%bt_pgf_u(i,j,k) * fx%US%L_T2_to_m_s2 - wa%pf * sn))
    enddo
    if (drag) err_ld = max(err_ld, abs(st%ADp%bt_lwd_u(i,j) * fx%US%L_T2_to_m_s2 - wa%ld * sn))
  enddo ; enddo
  ! A face at a quarter of the wavelength, where the sine is 1, shows the ratio of a wrong normalization.
  i0 = is - 1 + (ie - is + 1) / 4
  call check_real(error, st%ADp%bt_pgf_u(i0,js,1) * fx%US%L_T2_to_m_s2, wa%pf, rel=.true., thr=1.0e-9, &
                  more="stored pressure force acceleration where sin(kx) = 1"//note)
  call check_real(error, err_pf / abs(wa%pf), 0.0, thr=1.0e-9, &
                  more="stored pressure force accelerations of the layers, relative to their amplitude"//note)
  if (drag) then
    call check_real(error, st%ADp%bt_lwd_u(i0,js) * fx%US%L_T2_to_m_s2, wa%ld, rel=.true., thr=1.0e-9, &
                    more="stored linear wave drag acceleration where sin(kx) = 1"//note)
    call check_real(error, err_ld / abs(wa%ld), 0.0, thr=1.0e-9, &
                    more="stored linear wave drag accelerations, relative to their amplitude"//note)
    call check_real(error, maxval(abs(st%ADp%bt_lwd_v(is:ie,js:je-1))), 0.0, &
                    more="no stored meridional wave drag acceleration")
  endif
  call check_real(error, maxval(abs(st%ADp%bt_cor_u(is-1:ie,js:je))), 0.0, &
                  more="no stored zonal Coriolis acceleration without rotation")
  call check_real(error, maxval(abs(st%ADp%bt_cor_v(is:ie,js:je-1))), 0.0, &
                  more="no stored meridional Coriolis acceleration without rotation")
  call check_real(error, maxval(abs(st%ADp%bt_pgf_v(is:ie,js:je-1,:))) * fx%US%L_T2_to_m_s2, 0.0, &
                  thr=1.0e-9*abs(wa%pf), more="no stored meridional pressure force acceleration of a zonal wave")
end subroutine check_adp

!> Step the wave with a linear wave drag and the default filter, with the time-mean accelerations stored for the
!! baroclinic solver, and with none of the diagnostics of the accelerations requested.
subroutine adp_means(error, name, extra, note)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: name     !< A name for the test
  character(len=*), intent(in) :: extra(:) !< Lines of MOM_input text for the test
  character(len=*), intent(in) :: note     !< Text added to the end of a failure message
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  type(wave_amps) :: wa ! The amplitudes of the wave from the recurrence

  call setup_forced_wave(fx, st, name, extra, 0, .true.)
  call check(error, (st%CS%id_PFu_bt <= 0) .and. (st%CS%id_LDu_bt <= 0) .and. (st%CS%id_Coru_bt <= 0), &
             more="the diagnostics of the accelerations are not requested")
  call alloc_adp(fx, st, .true.)
  call step_bt(fx, st, averaging=.true.)
  call wave_means(fx, .false., .true., drag_mks * fx%GV%m_to_H * fx%US%T_to_s, 0.0, 0.0, &
                  -amp_m * fx%GV%m_to_H, wa)
  call check_wave_state(error, fx, st, wa, wa%pf + wa%ld)
  call check_adp(error, fx, st, wa, .true., note)
  call dealloc_adp(st)
  call end_bt(fx, st)
end subroutine adp_means

!> The stored time-mean accelerations with the current answers
subroutine test_adp_means(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call adp_means(error, "bt_adp", [character(len=60) :: 'BT_PROJECT_VELOCITY = False', &
                 'BT_LINEAR_WAVE_DRAG = True'], "")
end subroutine test_adp_means

!> The stored time-mean accelerations with the answers of 2018.  These accumulate the accelerations with raw weights
!! whose sum is 35 with the default filter here, and divide by the sum only for PFuBT, PFvBT, CoruBT and CorvBT when
!! they are posted, so the stored pressure force and Coriolis accelerations are 35 times too large unless those
!! diagnostics are requested, and the wave drag always is (bug #203).  This test fails.
subroutine test_adp_means_old(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call adp_means(error, "bt_adp_old", [character(len=60) :: 'BT_PROJECT_VELOCITY = False', &
                 'BT_LINEAR_WAVE_DRAG = True', 'BAROTROPIC_ANSWER_DATE = 20180101'], &
                 " (bug #203: not divided by the sum of the weights with the older answers)")
end subroutine test_adp_means_old

end module MOM_barotropic_diags_tests
