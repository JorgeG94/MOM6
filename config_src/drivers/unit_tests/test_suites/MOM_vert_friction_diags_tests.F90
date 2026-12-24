! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the vertical viscosity.
!!
!! The driver that runs the main test requests all 40 of the diagnostics that the module registers, and the test reads
!! all of them back from the file that the diagnostic manager writes.  FMS stops a program that registers a requested
!! diagnostic twice, so each driver has a single test, and the module is initialized once.  The state varies from one
!! point to another (the velocities, stresses, thicknesses, Rayleigh drag, boundary layer depths and the fields that
!! the diagnostics are multiplied by), so a diagnostic that uses the values of a neighbouring point is detected.  The
!! expected values are found in MKS units by the test: the coupling coefficients and thicknesses from those of the
!! control structure, the accelerations and bottom stresses from a separate column solver, the products from the
!! arrays that the test fills, and the diagnostics of the nonlocal stress from their definitions, so a driver with
!! dimensional rescaling or the non-Boussinesq equations checks the conversion factors of the diagnostics.  The
!! velocities are also required to be bitwise identical when the diagnostics are turned off for a second run.
!!
!! The known-bug test is run by separate drivers, which fail on purpose until the bugs that they show are fixed:
!! KE_visc_gl90 is wrong unless another GL90 diagnostic of the vertical viscosity is also requested (#410),
!! uStk and vStk mix the units of depth and thickness (#411), and Omega_tau2s and Omega_tau2w are overwritten
!! at the last interior interface (#412).  The values that these bugs affect are not checked by the main
!! test.  Other problems that were found by reading the code and cannot be seen in the values are described in
!! #413: the units of HMLu_visc and HMLv_visc are given as kg m-2 in non-Boussinesq mode although they are
!! in m, the descriptions of uInc_h, vInc_h, uStk, vStk, h_du_dt_visc and h_dv_dt_visc do not match what is posted,
!! and Omega_w2x is posted with an id that is never registered.
module MOM_vert_friction_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end, diag_grid_storage
use MOM_diag_mediator_tests, only : read_var, missing
use MOM_diagnostics, only : diagnostics_CS, MOM_diagnostics_init, MOM_diagnostics_end, calculate_diagnostic_fields
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real
use MOM_time_manager, only : time_type, set_time
use MOM_variables, only : accel_diag_ptrs
use MOM_vert_friction, only : vertvisc, vertFPmix
use MOM_vert_friction_tests, only : vf_state, vf_setup, vf_finish, vf_fill, vf_coef, ref_solve, rho_ref, set_gprime
use MOM_wave_interface, only : wave_parameters_CS
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_known_bug_tests

real, parameter :: avg_s = 900.0  !< The averaging interval [s]
real, parameter :: dt_s = 600.0   !< The time step of the viscosity calculation [s]
real, parameter :: tau_x = 0.15   !< The zonal wind stress, before it is varied [Pa]
real, parameter :: tau_y = -0.1   !< The meridional wind stress, before it is varied [Pa]
real, parameter :: hmix_ds = 250.0 !< The depth over which the stress is spread with DIRECT_STRESS [m]
real, parameter :: cemp = 0.8     !< The coefficient of the nonlocal stress [nondim]
integer, parameter :: post_secs = 172800 !< The time at which the diagnostics are posted [s]
!> The parameters of the tests
character(len=40), parameter :: case_lines(7) = [ character(len=40) :: 'KV = 0.2', 'USE_GL90_IN_SSW = True', &
    'KD_GL90 = 2000.0', 'HBBL_GL90 = 500.0', 'DEBUG = True', 'DIRECT_STRESS = False', 'DYNAMIC_VISCOUS_ML = True' ]

contains

!> Collect the test of the diagnostics of the vertical viscosity
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("vertical viscosity diagnostics read back from the file", test_vf_diags) ]
end subroutine collect_tests

!> Collect the test of the diagnostics that known bugs make wrong.  It fails until the bugs are fixed.
subroutine collect_known_bug_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("vertical viscosity diagnostics with known bugs", test_vf_known_bugs) ]
end subroutine collect_known_bug_tests

!> A factor that varies from one point to another, as a function of the global indices of the point, with the zonal
!! index wrapped into the zonally reentrant domain so that the values in the halos are those of the points that they
!! copy, and the two zonal faces of the domain, which are the same face, have the same value [nondim]
real function pfac(fx, i, j, a, b)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: i  !< The local i-index of the point
  integer,                 intent(in) :: j  !< The local j-index of the point
  real,                    intent(in) :: a  !< The change of the factor per point in i [nondim]
  real,                    intent(in) :: b  !< The change of the factor per point in j [nondim]
  integer :: gi ! The wrapped global i-index

  gi = modulo(i + fx%G%idg_offset - fx%G%isg, fx%G%ieg - fx%G%isg + 1) + fx%G%isg
  pfac = 1.0 + (a*real(gi) + b*real(j + fx%G%jdg_offset))
end function pfac

!> Set up the vertical viscosity and a state that varies from one point to another, with the fields that are
!! multiplied by the accelerations in the diagnostics, the Rayleigh drag, the slow viscosity, the mixed layer
!! extent in layers, and the waves and boundary layer depth that the nonlocal stress uses.
subroutine setup_case(fx, st, Waves, hbl, name, gp_old)
  type(test_fixture_type), intent(inout) :: fx  !< The model setup
  type(vf_state),          intent(inout) :: st  !< The state
  type(wave_parameters_CS), pointer      :: Waves !< The waves, which are allocated here
  real, allocatable,       intent(inout) :: hbl(:,:) !< The boundary layer thickness [H ~> m or kg m-2]
  character(len=*),        intent(in)    :: name !< The name of the test, used for its parameter file
  real,                    intent(out)   :: gp_old(:) !< The reduced gravities of the grid [L2 Z-1 T-2 ~> m s-2]
  ! Local variables
  real :: hm(5)  ! The layer thicknesses before they are varied [m]
  real :: uo(5), vo(5) ! The velocities before they are varied [m s-1]
  real :: ray(5) ! The Rayleigh drag velocities before they are varied [m s-1]
  real :: usx(5), usy(5) ! The Stokes drift profiles before they are varied [m s-1]
  real :: gp(6)  ! The reduced gravities at the interfaces [m s-2]
  real :: f      ! A factor that varies from point to point [nondim]
  integer :: i, j, k, isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB, nz

  hm = [100., 300., 50., 150., 400.] ; uo = [0.5, -0.3, 0.2, 0.1, 0.6] ; vo = [-0.2, 0.4, 0.3, -0.5, 0.1]
  ray = [0.0, 0.0, 1.0e-4, 2.0e-4, 5.0e-4]
  usx = [0.06, 0.04, 0.03, 0.02, 0.01] ; usy = [-0.03, -0.02, -0.015, -0.01, -0.005]
  gp = [0.0, 0.02, 0.015, 0.01, 0.03, 0.0]
  call vf_setup(fx, st, name, case_lines, fpmix=.true.)
  call set_gprime(fx, gp, gp_old)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB

  ! The thicknesses are multiplied by a factor that depends on the point, and so are the velocities, stresses and
  ! Rayleigh drag, with other factors.  The velocities are zero at the closed faces of the domain.
  call vf_fill(fx, st, hm, vary=.true.)
  allocate(st%visc%Ray_u(IsdB:IedB,jsd:jed,nz), st%visc%Ray_v(isd:ied,JsdB:JedB,nz))
  do j=jsd,jed ; do i=IsdB,IedB
    f = pfac(fx, i, j, 0.15, -0.1)
    do k=1,nz
      st%u(i,j,k) = (uo(k) * f) * fx%US%m_s_to_L_T
      st%visc%Ray_u(i,j,k) = (ray(k) * pfac(fx, i, j, 0.1, 0.2)) * (fx%GV%m_to_H * fx%US%T_to_s)
    enddo
    st%forces%taux(i,j) = (tau_x * pfac(fx, i, j, 0.2, 0.1)) * fx%US%Pa_to_RLZ_T2
  enddo ; enddo
  do j=JsdB,JedB ; do i=isd,ied
    f = pfac(fx, i, j, -0.08, 0.12)
    do k=1,nz
      st%v(i,j,k) = (vo(k) * f) * fx%US%m_s_to_L_T
      if (fx%G%mask2dCv(i,j) == 0.0) st%v(i,j,k) = 0.0
      st%visc%Ray_v(i,j,k) = (ray(k) * pfac(fx, i, j, 0.05, 0.1)) * (fx%GV%m_to_H * fx%US%T_to_s)
    enddo
    st%forces%tauy(i,j) = (tau_y * pfac(fx, i, j, -0.1, 0.15)) * fx%US%Pa_to_RLZ_T2
  enddo ; enddo

  ! The slow viscosity, which is only posted, and the fractional number of layers in the dynamic viscous mixed layer.
  allocate(st%visc%Kv_slow(isd:ied,jsd:jed,nz+1))
  do k=1,nz+1 ; do j=jsd,jed ; do i=isd,ied
    st%visc%Kv_slow(i,j,k) = (1.0e-3 * (1.0 + 0.2*real(k)) * pfac(fx, i, j, 0.1, 0.3)) * fx%GV%m2_s_to_HZ_T
  enddo ; enddo ; enddo
  allocate(st%visc%nkml_visc_u(IsdB:IedB,jsd:jed), st%visc%nkml_visc_v(isd:ied,JsdB:JedB))
  do j=jsd,jed ; do i=IsdB,IedB ; st%visc%nkml_visc_u(i,j) = 0.3 + pfac(fx, i, j, 0.2, 0.1) ; enddo ; enddo
  do j=JsdB,JedB ; do i=isd,ied ; st%visc%nkml_visc_v(i,j) = 0.5 + pfac(fx, i, j, 0.1, 0.2) ; enddo ; enddo

  ! The fields that the accelerations are multiplied by in the diagnostics, which differ between layers and from
  ! each other, if they were allocated for the diagnostics that are requested.
  if (associated(st%ADp%diag_hu)) then ; do k=1,nz ; do j=jsd,jed ; do i=IsdB,IedB
    st%ADp%diag_hu(i,j,k) = ((10.0 + 15.0*real(k)) * pfac(fx, i, j, 0.05, 0.2)) * fx%GV%m_to_H
  enddo ; enddo ; enddo ; endif
  if (associated(st%ADp%diag_hv)) then ; do k=1,nz ; do j=JsdB,JedB ; do i=isd,ied
    st%ADp%diag_hv(i,j,k) = ((20.0 + 5.0*real(k)) * pfac(fx, i, j, 0.2, 0.05)) * fx%GV%m_to_H
  enddo ; enddo ; enddo ; endif
  if (associated(st%ADp%diag_hfrac_u)) then ; do k=1,nz ; do j=jsd,jed ; do i=IsdB,IedB
    st%ADp%diag_hfrac_u(i,j,k) = (0.05*real(k)) * pfac(fx, i, j, 0.1, -0.05)
  enddo ; enddo ; enddo ; endif
  if (associated(st%ADp%diag_hfrac_v)) then ; do k=1,nz ; do j=JsdB,JedB ; do i=isd,ied
    st%ADp%diag_hfrac_v(i,j,k) = (0.3 - 0.04*real(k)) * pfac(fx, i, j, -0.05, 0.1)
  enddo ; enddo ; enddo ; endif
  if (associated(st%ADp%visc_rem_u)) then ; do k=1,nz ; do j=jsd,jed ; do i=IsdB,IedB
    st%ADp%visc_rem_u(i,j,k) = (1.0 - 0.15*real(k)) * pfac(fx, i, j, -0.02, 0.03)
  enddo ; enddo ; enddo ; endif
  if (associated(st%ADp%visc_rem_v)) then ; do k=1,nz ; do j=JsdB,JedB ; do i=isd,ied
    st%ADp%visc_rem_v(i,j,k) = (0.95 - 0.1*real(k)) * pfac(fx, i, j, 0.03, -0.02)
  enddo ; enddo ; enddo ; endif

  ! The boundary layer depth, wind direction and waves of the nonlocal stress.  The boundary layer reaches the center
  ! of the fourth layer at some velocity points and not at others, so the stress differs from the shear at the last
  ! interior interface.  The two wave bands have different wavenumbers,
  ! which are small enough that the Stokes drift of both is significant over several layers.
  allocate(hbl(isd:ied,jsd:jed))
  allocate(st%forces%omega_w2x(isd:ied,jsd:jed))
  do j=jsd,jed ; do i=isd,ied
    hbl(i,j) = (350.0 + 150.0*(pfac(fx, i, j, 1.0, 0.0) - 1.0) + 10.0*(pfac(fx, i, j, 0.0, 1.0) - 1.0)) * fx%GV%m_to_H
    st%forces%omega_w2x(i,j) = 0.3 + 0.25*(pfac(fx, i, j, 1.0, 0.0) - 1.0) - 0.2*(pfac(fx, i, j, 0.0, 1.0) - 1.0)
  enddo ; enddo
  allocate(Waves)
  allocate(Waves%Us_x(IsdB:IedB,jsd:jed,nz), Waves%Us_y(isd:ied,JsdB:JedB,nz))
  do k=1,nz
    do j=jsd,jed ; do i=IsdB,IedB
      Waves%Us_x(i,j,k) = (usx(k) * pfac(fx, i, j, 0.1, -0.1)) * fx%US%m_s_to_L_T
    enddo ; enddo
    do j=JsdB,JedB ; do i=isd,ied
      Waves%Us_y(i,j,k) = (usy(k) * pfac(fx, i, j, -0.1, 0.2)) * fx%US%m_s_to_L_T
    enddo ; enddo
  enddo
  Waves%NumBands = 2
  allocate(Waves%WaveNum_Cen(2))
  Waves%WaveNum_Cen(1) = 0.002 * fx%US%Z_to_m ; Waves%WaveNum_Cen(2) = 0.012 * fx%US%Z_to_m
  allocate(Waves%UStk_Hb(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,2), Waves%VStk_Hb(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,2))
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    Waves%UStk_Hb(i,j,1) = (0.1 * pfac(fx, i, j, 0.1, 0.05)) * fx%US%m_s_to_L_T
    Waves%UStk_Hb(i,j,2) = (0.05 * pfac(fx, i, j, -0.05, 0.2)) * fx%US%m_s_to_L_T
    Waves%VStk_Hb(i,j,1) = (-0.04 * pfac(fx, i, j, 0.2, 0.1)) * fx%US%m_s_to_L_T
    Waves%VStk_Hb(i,j,2) = (0.03 * pfac(fx, i, j, 0.05, -0.1)) * fx%US%m_s_to_L_T
  enddo ; enddo
end subroutine setup_case

!> Release the waves and the state
subroutine finish_case(fx, st, Waves, gp_old)
  type(test_fixture_type), intent(inout) :: fx  !< The model setup
  type(vf_state),          intent(inout) :: st  !< The state
  type(wave_parameters_CS), pointer      :: Waves !< The waves, which are deallocated here
  real,                    intent(in)    :: gp_old(:) !< The reduced gravities of the grid [L2 Z-1 T-2 ~> m s-2]

  deallocate(Waves%Us_x, Waves%Us_y, Waves%WaveNum_Cen, Waves%UStk_Hb, Waves%VStk_Hb)
  deallocate(Waves)
  fx%GV%g_prime(1:size(gp_old)) = gp_old(:)
  call vf_finish(fx, st)
end subroutine finish_case

!> The accelerations and bottom stress that the vertical viscosity should find for a column, in MKS units, from the
!! separate column solver
subroutine column_accels(hm, am, agl, rm, uold, F, acc, acc_str, acc_gl, taub)
  real, intent(in)  :: hm(:)   !< The layer thicknesses [m]
  real, intent(in)  :: am(:)   !< The coupling coefficients, with the surface value first [m s-1]
  real, intent(in)  :: agl(:)  !< The GL90 coupling coefficients, with the surface value first [m s-1]
  real, intent(in)  :: rm(:)   !< The Rayleigh drag velocities [m s-1]
  real, intent(in)  :: uold(:) !< The velocities before viscosity [m s-1]
  real, intent(in)  :: F       !< The surface stress times the time step over the density [m2 s-1 s]
  real, intent(out) :: acc(:)     !< The acceleration from the viscosity and stress [m s-2]
  real, intent(out) :: acc_str(:) !< The acceleration from the stress alone [m s-2]
  real, intent(out) :: acc_gl(:)  !< The acceleration from the GL90 coupling alone [m s-2]
  real, intent(out) :: taub    !< The bottom stress divided by the density [m2 s-2]
  ! Local variables
  real :: unew(size(hm)) ! The velocities after viscosity [m s-1]
  real :: zero(size(hm)) ! Zero velocities or drag [m s-1]
  integer :: k

  zero(:) = 0.0
  call ref_solve(hm, am, rm, dt_s, F, uold, unew)
  acc(:) = (unew(:) - uold(:)) / dt_s
  taub = unew(size(hm)) * am(size(hm)+1)
  do k=1,size(hm) ; taub = taub + rm(k) * unew(k) ; enddo
  call ref_solve(hm, am, rm, dt_s, F, zero, unew)
  acc_str(:) = unew(:) / dt_s
  call ref_solve(hm, agl, zero, dt_s, 0.0, uold, unew)
  acc_gl(:) = (unew(:) - uold(:)) / dt_s
end subroutine column_accels

!> The acceleration from a stress that is spread as a body force over the top hmix_ds of the fluid (with
!! DIRECT_STRESS), and then redistributed by the viscosity, in MKS units
subroutine direct_stress_accel(hm, am, rm, ha, F, acc)
  real, intent(in)  :: hm(:)  !< The layer thicknesses at the velocity point [m]
  real, intent(in)  :: am(:)  !< The coupling coefficients, with the surface value first [m s-1]
  real, intent(in)  :: rm(:)  !< The Rayleigh drag velocities [m s-1]
  real, intent(in)  :: ha(:)  !< The mean thicknesses of the layers on either side of the velocity point [m]
  real, intent(in)  :: F      !< The surface stress times the time step over the density [m2 s-1 s]
  real, intent(out) :: acc(:) !< The acceleration from the stress [m s-2]
  ! Local variables
  real :: inc(size(hm))  ! The velocity increments from the body force [m s-1]
  real :: unew(size(hm)) ! The velocities after viscosity [m s-1]
  real :: ztop ! The depth of the top of a layer [m]
  integer :: k

  inc(:) = 0.0 ; ztop = 0.0
  do k=1,size(hm)
    inc(k) = (F / hmix_ds) * (max(0.0, min(hmix_ds, ztop + ha(k)) - ztop) / ha(k))
    ztop = ztop + ha(k)
  enddo
  call ref_solve(hm, am, rm, dt_s, 0.0, inc, unew)
  acc(:) = unew(:) / dt_s
end subroutine direct_stress_accel

!> The velocities that the nonlocal stress is applied to.  They are the Stokes drift plus an Eulerian velocity whose
!! differences between layers are similar to those of the increments from the nonlocal stress (and smaller between
!! the last two layers, where the increments are smallest), so that the angles between the stress and the shear are
!! not small.
subroutine fpmix_velocities(fx, Waves, u, v)
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  type(wave_parameters_CS), pointer    :: Waves !< The waves
  real,                    intent(out) :: u(fx%G%IsdB:,fx%G%jsd:,:) !< The zonal velocity [L T-1 ~> m s-1]
  real,                    intent(out) :: v(fx%G%isd:,fx%G%JsdB:,:) !< The meridional velocity [L T-1 ~> m s-1]
  ! Local variables
  real :: ue(5), ve(5) ! The Eulerian velocity profiles before they are varied [m s-1]
  integer :: i, j, k

  ue = [1.0e-4, -0.5e-4, 0.8e-4, 0.3e-4, 0.25e-4] ; ve = [-0.6e-4, 0.9e-4, 0.2e-4, -0.4e-4, -0.35e-4]
  do k=1,fx%GV%ke
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
      u(i,j,k) = Waves%Us_x(i,j,k) + (ue(k) * pfac(fx, i, j, -0.2, 0.3)) * fx%US%m_s_to_L_T
    enddo ; enddo
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      v(i,j,k) = Waves%Us_y(i,j,k) + (ve(k) * pfac(fx, i, j, 0.3, -0.1)) * fx%US%m_s_to_L_T
    enddo ; enddo
  enddo
end subroutine fpmix_velocities

!> The diagnostics of the nonlocal stress that vertFPmix should post, in MKS units at the tracer points, from the
!! velocities before and after vertFPmix and the waves.  The angles at the interfaces of a column are those between
!! the stress and the wind and between the stress and the shear, which are 0 at the surface and the bottom.
subroutine fpmix_expected(fx, st, Waves, ub, ua, vb, va, uE, vE, uI, vI, uS, vS, uS0, vS0, t2s, t2w)
  type(test_fixture_type), intent(in) :: fx       !< The model setup
  type(vf_state),          intent(in) :: st       !< The state
  type(wave_parameters_CS), pointer   :: Waves    !< The waves
  real, intent(in)  :: ub(fx%G%IsdB:,fx%G%jsd:,:) !< The zonal velocity before vertFPmix [L T-1 ~> m s-1]
  real, intent(in)  :: ua(fx%G%IsdB:,fx%G%jsd:,:) !< The zonal velocity after vertFPmix [L T-1 ~> m s-1]
  real, intent(in)  :: vb(fx%G%isd:,fx%G%JsdB:,:) !< The meridional velocity before vertFPmix [L T-1 ~> m s-1]
  real, intent(in)  :: va(fx%G%isd:,fx%G%JsdB:,:) !< The meridional velocity after vertFPmix [L T-1 ~> m s-1]
  real, intent(out) :: uE(fx%G%isc:,fx%G%jsc:,:)  !< The zonal Eulerian velocity [m s-1]
  real, intent(out) :: vE(fx%G%isc:,fx%G%jsc:,:)  !< The meridional Eulerian velocity [m s-1]
  real, intent(out) :: uI(fx%G%isc:,fx%G%jsc:,:)  !< The zonal increment [m s-1]
  real, intent(out) :: vI(fx%G%isc:,fx%G%jsc:,:)  !< The meridional increment [m s-1]
  real, intent(out) :: uS(fx%G%isc:,fx%G%jsc:,:)  !< The zonal Stokes drift [m s-1]
  real, intent(out) :: vS(fx%G%isc:,fx%G%jsc:,:)  !< The meridional Stokes drift [m s-1]
  real, intent(out) :: uS0(fx%G%isc:,fx%G%jsc:,:) !< The zonal surface Stokes drift [m s-1]
  real, intent(out) :: vS0(fx%G%isc:,fx%G%jsc:,:) !< The meridional surface Stokes drift [m s-1]
  real, intent(out) :: t2s(fx%G%isc:,fx%G%jsc:,:) !< The angle from the shear to the stress [rad]
  real, intent(out) :: t2w(fx%G%isc:,fx%G%jsc:,:) !< The angle from the wind to the stress [rad]
  ! Local variables
  real :: wu0, wu1, wv0, wv1 ! The weights of the velocity points on either side of a tracer point [nondim]
  real :: du, dv ! The differences of the Eulerian velocity across an interface [m s-1]
  real :: dui, dvi ! The differences of the increments across an interface [m s-1]
  real :: ztop   ! The depth of the top of a layer [m]
  real :: zc     ! The depth of the center of a layer [m]
  real :: ang_s, ang_t ! The angles of the shear and of the stress from the x-axis [rad]
  integer :: i, j, k, b, nz

  nz = fx%GV%ke
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    wu0 = fx%G%mask2dCu(i-1,j) / max(1.0, fx%G%mask2dCu(i-1,j) + fx%G%mask2dCu(i,j))
    wu1 = fx%G%mask2dCu(i,j) / max(1.0, fx%G%mask2dCu(i-1,j) + fx%G%mask2dCu(i,j))
    wv0 = fx%G%mask2dCv(i,j-1) / max(1.0, fx%G%mask2dCv(i,j-1) + fx%G%mask2dCv(i,j))
    wv1 = fx%G%mask2dCv(i,j) / max(1.0, fx%G%mask2dCv(i,j-1) + fx%G%mask2dCv(i,j))
    ztop = 0.0
    do k=1,nz
      uE(i,j,k) = (wu0 * (ub(i-1,j,k) - Waves%Us_x(i-1,j,k)) + wu1 * (ub(i,j,k) - Waves%Us_x(i,j,k))) &
                  * fx%US%L_T_to_m_s
      vE(i,j,k) = (wv0 * (vb(i,j-1,k) - Waves%Us_y(i,j-1,k)) + wv1 * (vb(i,j,k) - Waves%Us_y(i,j,k))) &
                  * fx%US%L_T_to_m_s
      uI(i,j,k) = (wu0 * (ua(i-1,j,k) - ub(i-1,j,k)) + wu1 * (ua(i,j,k) - ub(i,j,k))) * fx%US%L_T_to_m_s
      vI(i,j,k) = (wv0 * (va(i,j-1,k) - vb(i,j-1,k)) + wv1 * (va(i,j,k) - vb(i,j,k))) * fx%US%L_T_to_m_s
      ! The Stokes drift at the center of each layer, from the depth in m
      zc = ztop + 0.5 * st%dz(i,j,k) * fx%US%Z_to_m
      uS(i,j,k) = 0.0 ; vS(i,j,k) = 0.0
      do b=1,2
        uS(i,j,k) = uS(i,j,k) + Waves%UStk_Hb(i,j,b) * fx%US%L_T_to_m_s * &
                    exp(-2.0 * (Waves%WaveNum_Cen(b) * fx%US%m_to_Z) * zc)
        vS(i,j,k) = vS(i,j,k) + Waves%VStk_Hb(i,j,b) * fx%US%L_T_to_m_s * &
                    exp(-2.0 * (Waves%WaveNum_Cen(b) * fx%US%m_to_Z) * zc)
      enddo
      ztop = ztop + st%dz(i,j,k) * fx%US%Z_to_m
    enddo
    uS0(i,j,1) = (Waves%UStk_Hb(i,j,1) + Waves%UStk_Hb(i,j,2)) * fx%US%L_T_to_m_s
    vS0(i,j,1) = (Waves%VStk_Hb(i,j,1) + Waves%VStk_Hb(i,j,2)) * fx%US%L_T_to_m_s
  enddo ; enddo
  ! The angles at the interfaces between layers k and k+1, which are 0 at the surface and the bottom
  t2s(:,:,:) = 0.0 ; t2w(:,:,:) = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec ; do k=1,nz-1
    du = uE(i,j,k) - uE(i,j,k+1) ; dv = vE(i,j,k) - vE(i,j,k+1)
    dui = uI(i,j,k) - uI(i,j,k+1) ; dvi = vI(i,j,k) - vI(i,j,k+1)
    ang_s = atan2(dv, du)
    ang_t = atan2(dv + dvi, du + dui)
    t2w(i,j,k+1) = wrap_angle(ang_t - st%forces%omega_w2x(i,j))
    t2s(i,j,k+1) = wrap_angle(ang_t - ang_s)
  enddo ; enddo ; enddo
end subroutine fpmix_expected

!> An angle wrapped into the range -pi to pi [rad]
real function wrap_angle(ang)
  real, intent(in) :: ang !< An angle [rad]
  real :: pi ! The ratio of the circumference of a circle to its diameter [nondim]

  pi = 4.0 * atan(1.0)
  wrap_angle = ang - (2.0*pi) * real(nint(ang / (2.0*pi)))
end function wrap_angle

!> Check the values of a diagnostic in the file against the expected values at the unmasked points (to within a
!! relative tolerance of the largest expected value, as the file holds single-precision values), and that the masked
!! points have the missing value.  Angles are compared modulo 2 pi.
subroutine check_diag(error, ncid, name, expected, mask, label, angle, levels)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: name !< The name of the diagnostic
  real,             intent(in) :: expected(:,:,:) !< The expected values at the output points, in MKS units [a]
  real,             intent(in) :: mask(:,:) !< The mask of the output points [nondim]
  character(len=*), intent(in) :: label !< A description of the diagnostic
  logical, optional, intent(in) :: angle !< If present and true, the values are angles [rad]
  integer, optional, intent(in) :: levels(:) !< If present, only these levels are checked
  ! Local variables
  real, allocatable :: vals(:) ! The values in the file [a]
  real :: dmax  ! The largest difference at an unmasked point [a]
  real :: scale ! The largest expected value at an unmasked point [a]
  real :: d     ! A difference [a]
  real :: pi    ! The ratio of the circumference of a circle to its diameter [nondim]
  logical :: is_angle ! True if the values are angles
  logical, allocatable :: use_level(:) ! True for the levels that are checked
  integer :: n, n_bad, ni, nj, ii, jj, kk, m ! The number of values, of masked values that are not missing, and indices

  pi = 4.0 * atan(1.0)
  is_angle = .false. ; if (present(angle)) is_angle = angle
  allocate(use_level(size(expected, 3)), source=.true.)
  if (present(levels)) then
    use_level(:) = .false. ; use_level(levels) = .true.
  endif
  call read_var(ncid, name, vals, n)
  ni = size(expected, 1) ; nj = size(expected, 2)
  call check(error, n, size(expected), more="the number of values of "//name//" in the file")
  if (n /= size(expected)) return
  dmax = 0.0 ; scale = 0.0 ; n_bad = 0
  do kk=1,size(expected, 3) ; if (use_level(kk)) then ; do jj=1,nj ; do ii=1,ni
    m = ii + ni*(jj-1) + ni*nj*(kk-1)
    if (mask(ii,jj) > 0.0) then
      d = vals(m) - expected(ii,jj,kk)
      if (is_angle) d = d - (2.0*pi) * real(nint(d / (2.0*pi)))
      dmax = max(dmax, abs(d)) ; scale = max(scale, abs(expected(ii,jj,kk)))
    elseif (abs(vals(m) - missing) > 1.0e-6*missing) then
      n_bad = n_bad + 1
    endif
  enddo ; enddo ; endif ; enddo
  if (is_angle) scale = pi
  call check(error, n_bad, 0, more="the masked points of "//name//" have the missing value")
  call check(error, scale > 0.0, .true., more="the expected values of "//name//" are not all zero")
  call check_real(error, dmax, 0.0, thr=1.0e-6*scale, more=name//": "//label)
end subroutine check_diag

!> Run the vertical viscosity with all of its diagnostics, read them back and compare them with the values that are
!! expected, and compare the velocities with a run without the diagnostics
subroutine test_vf_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  type(accel_diag_ptrs) :: ADp0
  type(wave_parameters_CS), pointer :: Waves => NULL()
  type(time_type) :: t_post
  real, allocatable :: hbl(:,:)      ! The boundary layer thickness [H ~> m or kg m-2]
  real, allocatable :: u0(:,:,:), u1(:,:,:), ub(:,:,:), ua(:,:,:) ! Zonal velocities [L T-1 ~> m s-1]
  real, allocatable :: v0(:,:,:), v1(:,:,:), vb(:,:,:), va(:,:,:) ! Meridional velocities [L T-1 ~> m s-1]
  ! The expected values of the diagnostics at the output points, in MKS units
  real, allocatable :: au(:,:,:), av(:,:,:)     ! au_visc and av_visc [m s-1]
  real, allocatable :: agu(:,:,:), agv(:,:,:)   ! au_gl90_visc and av_gl90_visc [m s-1]
  real, allocatable :: hu(:,:,:), hv(:,:,:)     ! Hu_visc and Hv_visc [m or kg m-2]
  real, allocatable :: kvu(:,:,:), kvv(:,:,:)   ! Kv_u and Kv_v [m2 s-1]
  real, allocatable :: kvgu(:,:,:), kvgv(:,:,:) ! Kv_gl90_u and Kv_gl90_v [m2 s-1]
  real, allocatable :: hmlu(:,:,:), hmlv(:,:,:) ! HMLu_visc and HMLv_visc [m]
  real, allocatable :: accu(:,:,:), accv(:,:,:) ! du_dt_visc and dv_dt_visc [m s-2]
  real, allocatable :: stru(:,:,:), strv(:,:,:) ! The accelerations from the stress as a boundary condition [m s-2]
  real, allocatable :: dsu(:,:,:), dsv(:,:,:)   ! du_dt_str and dv_dt_str with DIRECT_STRESS [m s-2]
  real, allocatable :: glu(:,:,:), glv(:,:,:)   ! du_dt_visc_gl90 and dv_dt_visc_gl90 [m s-2]
  real, allocatable :: taubu(:,:,:), taubv(:,:,:) ! taux_bot and tauy_bot [Pa]
  real, allocatable :: hfu(:,:,:), hfv(:,:,:)   ! hf_du_dt_visc_2d and hf_dv_dt_visc_2d [m s-2]
  real, allocatable :: hdu(:,:,:), hdv(:,:,:)   ! h_du_dt_visc and h_dv_dt_visc [m2 s-2]
  real, allocatable :: hsu(:,:,:), hsv(:,:,:)   ! h_du_dt_str and h_dv_dt_str [m2 s-2]
  real, allocatable :: sru(:,:,:), srv(:,:,:)   ! du_dt_str_visc_rem and dv_dt_str_visc_rem [m s-2]
  real, allocatable :: kes_u(:,:,:), kes_v(:,:,:) ! Area integrals of the GL90 work at velocity points [m5 s-3]
  real, allocatable :: glw(:,:,:)               ! GLwork [m3 s-3]
  real, allocatable :: kvs(:,:,:)               ! Kv_slow [m2 s-1]
  real, allocatable :: uE(:,:,:), vE(:,:,:)     ! uE_h and vE_h [m s-1]
  real, allocatable :: uI(:,:,:), vI(:,:,:)     ! uInc_h and vInc_h [m s-1]
  real, allocatable :: uS(:,:,:), vS(:,:,:)     ! uStk and vStk [m s-1]
  real, allocatable :: uS0(:,:,:), vS0(:,:,:)   ! uStk0 and vStk0 [m s-1]
  real, allocatable :: t2s(:,:,:), t2w(:,:,:)   ! Omega_tau2s and Omega_tau2w [rad]
  real :: h5(5)  ! The thicknesses of a column [m]
  real :: a6(6), ag6(6) ! The total and GL90 coupling coefficients of a column [m s-1]
  real :: r5(5)  ! The Rayleigh drag velocities of a column [m s-1]
  real :: uo(5)  ! The velocities of a column before viscosity [m s-1]
  real :: ha(5)  ! The mean thicknesses of the layers on either side of a velocity point [m]
  real :: acc(5), acs(5), acg(5), acd(5) ! The accelerations of a column [m s-2]
  real :: taub ! The bottom stress over the density [m2 s-2]
  real :: F    ! The surface stress times the time step over the density [m2 s-1 s]
  real :: hmk  ! The fraction of a layer in the mixed layer [nondim]
  real :: dev(6), big(6) ! The largest differences of the accelerations in memory and the largest values [m s-2]
  real :: gp_old(6) ! The reduced gravities of the grid [L2 Z-1 T-2 ~> m s-2]
  real :: thick_mks ! The conversion of thicknesses to the MKS units of Hu_visc [m H-1 or kg m-2 H-1 ~> 1]
  integer :: i, j, k, is, ie, js, je, Isq, Ieq, Jsq, Jeq, nz, ncid, ierr, n_in, n_out
  integer :: id_str(2) ! The ids of du_dt_str and dv_dt_str

  call setup_case(fx, st, Waves, hbl, "vf_diags", gp_old)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  Isq = fx%G%IscB ; Ieq = fx%G%IecB ; Jsq = fx%G%JscB ; Jeq = fx%G%JecB
  allocate(u0, mold=st%u) ; allocate(v0, mold=st%v) ; allocate(u1, mold=st%u) ; allocate(v1, mold=st%v)
  u0(:,:,:) = st%u(:,:,:) ; v0(:,:,:) = st%v(:,:,:)
  t_post = set_time(post_secs)

  ! The run with the diagnostics, whose values are those that are written to the file, except for du_dt_str and
  ! dv_dt_str, which are posted again below with the stress applied as a body force.
  call enable_averaging(avg_s, t_post, fx%diag)
  call vf_coef(fx, st, dt_s)
  call vertvisc(st%u, st%v, st%h, st%forces, st%visc, dt_s*fx%US%s_to_T, st%OBC, st%ADp, st%CDp, fx%G, fx%GV, fx%US, &
                st%CS, taux_bot=st%taux_bot, tauy_bot=st%tauy_bot)
  u1(:,:,:) = st%u(:,:,:) ; v1(:,:,:) = st%v(:,:,:)

  ! The expected values at the u-points
  ! The expected values are left as zero at closed faces, where the diagnostics are masked.
  allocate(au(Isq:Ieq,js:je,nz+1), agu(Isq:Ieq,js:je,nz+1), source=0.0)
  allocate(hu(Isq:Ieq,js:je,nz), kvu(Isq:Ieq,js:je,nz), kvgu(Isq:Ieq,js:je,nz), source=0.0)
  allocate(accu(Isq:Ieq,js:je,nz), stru(Isq:Ieq,js:je,nz), glu(Isq:Ieq,js:je,nz), source=0.0)
  allocate(dsu(Isq:Ieq,js:je,nz), hdu(Isq:Ieq,js:je,nz), hsu(Isq:Ieq,js:je,nz), source=0.0)
  allocate(sru(Isq:Ieq,js:je,nz), kes_u(Isq:Ieq,js:je,nz), source=0.0)
  allocate(hmlu(Isq:Ieq,js:je,1), taubu(Isq:Ieq,js:je,1), hfu(Isq:Ieq,js:je,1), source=0.0)
  thick_mks = fx%GV%H_to_kg_m2 ; if (fx%GV%Boussinesq) thick_mks = 1.0 / fx%GV%m_to_H
  dev(:) = 0.0 ; big(:) = 0.0
  do j=js,je ; do i=Isq,Ieq ; if (fx%G%mask2dCu(i,j) > 0.0) then
    do k=1,nz+1
      au(i,j,k) = st%CS%a_u(i,j,k) * fx%US%s_to_T / fx%GV%m_to_H ; a6(k) = au(i,j,k)
      agu(i,j,k) = st%CS%a_u_gl90(i,j,k) * fx%US%s_to_T / fx%GV%m_to_H ; ag6(k) = agu(i,j,k)
    enddo
    hmlu(i,j,1) = 0.0
    do k=1,nz
      h5(k) = st%CS%h_u(i,j,k) / fx%GV%m_to_H ; hu(i,j,k) = st%CS%h_u(i,j,k) * thick_mks
      r5(k) = st%visc%Ray_u(i,j,k) * fx%US%s_to_T / fx%GV%m_to_H
      uo(k) = u0(i,j,k) * fx%US%L_T_to_m_s
      ha(k) = 0.5 * (st%h(i,j,k) + st%h(i+1,j,k)) / fx%GV%m_to_H
      kvu(i,j,k) = 0.5 * (a6(k) + a6(k+1)) * h5(k) ; kvgu(i,j,k) = 0.5 * (ag6(k) + ag6(k+1)) * h5(k)
      hmk = max(0.0, min(1.0, st%visc%nkml_visc_u(i,j) + 1.0 - real(k)))
      hmlu(i,j,1) = hmlu(i,j,1) + hmk * h5(k)
    enddo
    F = dt_s * (st%forces%taux(i,j) * fx%US%RLZ_T2_to_Pa) / rho_ref(fx)
    call column_accels(h5, a6, ag6, r5, uo, F, acc, acs, acg, taub)
    call direct_stress_accel(h5, a6, r5, ha, F, acd)
    accu(i,j,:) = acc(:) ; stru(i,j,:) = acs(:) ; glu(i,j,:) = acg(:) ; dsu(i,j,:) = acd(:)
    taubu(i,j,1) = rho_ref(fx) * taub
    hfu(i,j,1) = 0.0
    do k=1,nz
      hfu(i,j,1) = hfu(i,j,1) + acc(k) * st%ADp%diag_hfrac_u(i,j,k)
      hdu(i,j,k) = acc(k) * (st%ADp%diag_hu(i,j,k) / fx%GV%m_to_H)
      hsu(i,j,k) = acs(k) * (st%ADp%diag_hu(i,j,k) / fx%GV%m_to_H)
      sru(i,j,k) = acs(k) * st%ADp%visc_rem_u(i,j,k)
      kes_u(i,j,k) = uo(k) * h5(k) * (fx%G%areaCu(i,j) * fx%US%L_to_m**2) * acg(k)
      dev(1) = max(dev(1), abs(st%ADp%du_dt_visc(i,j,k) * fx%US%L_T2_to_m_s2 - acc(k)))
      dev(2) = max(dev(2), abs(st%ADp%du_dt_str(i,j,k) * fx%US%L_T2_to_m_s2 - acs(k)))
      dev(3) = max(dev(3), abs(st%ADp%du_dt_visc_gl90(i,j,k) * fx%US%L_T2_to_m_s2 - acg(k)))
      big(1) = max(big(1), abs(acc(k))) ; big(2) = max(big(2), abs(acs(k))) ; big(3) = max(big(3), abs(acg(k)))
    enddo
    dev(4) = max(dev(4), abs(st%taux_bot(i,j) * fx%US%RLZ_T2_to_Pa - taubu(i,j,1)))
    big(4) = max(big(4), abs(taubu(i,j,1)))
  endif ; enddo ; enddo
  call check_real(error, dev(1), 0.0, thr=1.0e-10*big(1), more="du_dt_visc is the change of the velocity over a step")
  call check_real(error, dev(2), 0.0, thr=1.0e-10*big(2), more="du_dt_str is the response to the stress alone")
  call check_real(error, dev(3), 0.0, thr=1.0e-10*big(3), more="du_dt_visc_gl90 is the change from the GL90 coupling")
  call check_real(error, dev(4), 0.0, thr=1.0e-10*big(4), more="the zonal bottom stress includes the Rayleigh drag")

  ! The expected values at the v-points
  allocate(av(is:ie,Jsq:Jeq,nz+1), agv(is:ie,Jsq:Jeq,nz+1), source=0.0)
  allocate(hv(is:ie,Jsq:Jeq,nz), kvv(is:ie,Jsq:Jeq,nz), kvgv(is:ie,Jsq:Jeq,nz), source=0.0)
  allocate(accv(is:ie,Jsq:Jeq,nz), strv(is:ie,Jsq:Jeq,nz), glv(is:ie,Jsq:Jeq,nz), source=0.0)
  allocate(dsv(is:ie,Jsq:Jeq,nz), hdv(is:ie,Jsq:Jeq,nz), hsv(is:ie,Jsq:Jeq,nz), source=0.0)
  allocate(srv(is:ie,Jsq:Jeq,nz), kes_v(is:ie,Jsq:Jeq,nz), source=0.0)
  allocate(hmlv(is:ie,Jsq:Jeq,1), taubv(is:ie,Jsq:Jeq,1), hfv(is:ie,Jsq:Jeq,1), source=0.0)
  dev(:) = 0.0 ; big(:) = 0.0
  do j=Jsq,Jeq ; do i=is,ie ; if (fx%G%mask2dCv(i,j) > 0.0) then
    do k=1,nz+1
      av(i,j,k) = st%CS%a_v(i,j,k) * fx%US%s_to_T / fx%GV%m_to_H ; a6(k) = av(i,j,k)
      agv(i,j,k) = st%CS%a_v_gl90(i,j,k) * fx%US%s_to_T / fx%GV%m_to_H ; ag6(k) = agv(i,j,k)
    enddo
    hmlv(i,j,1) = 0.0
    do k=1,nz
      h5(k) = st%CS%h_v(i,j,k) / fx%GV%m_to_H ; hv(i,j,k) = st%CS%h_v(i,j,k) * thick_mks
      r5(k) = st%visc%Ray_v(i,j,k) * fx%US%s_to_T / fx%GV%m_to_H
      uo(k) = v0(i,j,k) * fx%US%L_T_to_m_s
      ha(k) = 0.5 * (st%h(i,j,k) + st%h(i,j+1,k)) / fx%GV%m_to_H
      kvv(i,j,k) = 0.5 * (a6(k) + a6(k+1)) * h5(k) ; kvgv(i,j,k) = 0.5 * (ag6(k) + ag6(k+1)) * h5(k)
      hmk = max(0.0, min(1.0, st%visc%nkml_visc_v(i,j) + 1.0 - real(k)))
      hmlv(i,j,1) = hmlv(i,j,1) + hmk * h5(k)
    enddo
    F = dt_s * (st%forces%tauy(i,j) * fx%US%RLZ_T2_to_Pa) / rho_ref(fx)
    call column_accels(h5, a6, ag6, r5, uo, F, acc, acs, acg, taub)
    call direct_stress_accel(h5, a6, r5, ha, F, acd)
    accv(i,j,:) = acc(:) ; strv(i,j,:) = acs(:) ; glv(i,j,:) = acg(:) ; dsv(i,j,:) = acd(:)
    taubv(i,j,1) = rho_ref(fx) * taub
    hfv(i,j,1) = 0.0
    do k=1,nz
      hfv(i,j,1) = hfv(i,j,1) + acc(k) * st%ADp%diag_hfrac_v(i,j,k)
      hdv(i,j,k) = acc(k) * (st%ADp%diag_hv(i,j,k) / fx%GV%m_to_H)
      hsv(i,j,k) = acs(k) * (st%ADp%diag_hv(i,j,k) / fx%GV%m_to_H)
      srv(i,j,k) = acs(k) * st%ADp%visc_rem_v(i,j,k)
      kes_v(i,j,k) = uo(k) * h5(k) * (fx%G%areaCv(i,j) * fx%US%L_to_m**2) * acg(k)
      dev(1) = max(dev(1), abs(st%ADp%dv_dt_visc(i,j,k) * fx%US%L_T2_to_m_s2 - acc(k)))
      dev(2) = max(dev(2), abs(st%ADp%dv_dt_str(i,j,k) * fx%US%L_T2_to_m_s2 - acs(k)))
      dev(3) = max(dev(3), abs(st%ADp%dv_dt_visc_gl90(i,j,k) * fx%US%L_T2_to_m_s2 - acg(k)))
      big(1) = max(big(1), abs(acc(k))) ; big(2) = max(big(2), abs(acs(k))) ; big(3) = max(big(3), abs(acg(k)))
    enddo
    dev(4) = max(dev(4), abs(st%tauy_bot(i,j) * fx%US%RLZ_T2_to_Pa - taubv(i,j,1)))
    big(4) = max(big(4), abs(taubv(i,j,1)))
  endif ; enddo ; enddo
  call check_real(error, dev(1), 0.0, thr=1.0e-10*big(1), more="dv_dt_visc is the change of the velocity over a step")
  call check_real(error, dev(2), 0.0, thr=1.0e-10*big(2), more="dv_dt_str is the response to the stress alone")
  call check_real(error, dev(3), 0.0, thr=1.0e-10*big(3), more="dv_dt_visc_gl90 is the change from the GL90 coupling")
  call check_real(error, dev(4), 0.0, thr=1.0e-10*big(4), &
                  more="the meridional bottom stress includes the Rayleigh drag")
  call check(error, (maxval(abs(glu)) > 1.0e-3*maxval(abs(accu))) .and. (maxval(abs(glv)) > 1.0e-3*maxval(abs(accv))), &
             .true., more="the GL90 coupling has an effect in the test")

  ! The GL90 work at the tracer points is the mean of the area integrals at the faces divided by the area.
  allocate(glw(is:ie,js:je,nz))
  do k=1,nz ; do j=js,je ; do i=is,ie
    glw(i,j,k) = (0.5 / (fx%G%areaT(i,j) * fx%US%L_to_m**2)) * &
                 ((kes_u(i,j,k) + kes_u(i-1,j,k)) + (kes_v(i,j,k) + kes_v(i,j-1,k)))
  enddo ; enddo ; enddo

  ! A second call with the stress applied as a body force, which only posts du_dt_str and dv_dt_str.
  dev(:) = 0.0 ; big(:) = 0.0
  st%u(:,:,:) = u0(:,:,:) ; st%v(:,:,:) = v0(:,:,:)
  id_str(1) = st%CS%id_du_dt_str ; id_str(2) = st%CS%id_dv_dt_str
  call turn_off(st)
  st%CS%id_du_dt_str = id_str(1) ; st%CS%id_dv_dt_str = id_str(2)
  st%CS%direct_stress = .true. ; st%CS%Hmix_stress = hmix_ds * fx%GV%m_to_H
  call vertvisc(st%u, st%v, st%h, st%forces, st%visc, dt_s*fx%US%s_to_T, st%OBC, st%ADp, st%CDp, fx%G, fx%GV, fx%US, &
                st%CS)
  st%CS%direct_stress = .false.
  do k=1,nz
    do j=js,je ; do i=Isq,Ieq ; if (fx%G%mask2dCu(i,j) > 0.0) then
      dev(1) = max(dev(1), abs(st%ADp%du_dt_str(i,j,k) * fx%US%L_T2_to_m_s2 - dsu(i,j,k)))
      big(1) = max(big(1), abs(dsu(i,j,k)))
    endif ; enddo ; enddo
    do j=Jsq,Jeq ; do i=is,ie ; if (fx%G%mask2dCv(i,j) > 0.0) then
      dev(2) = max(dev(2), abs(st%ADp%dv_dt_str(i,j,k) * fx%US%L_T2_to_m_s2 - dsv(i,j,k)))
      big(2) = max(big(2), abs(dsv(i,j,k)))
    endif ; enddo ; enddo
  enddo
  call check_real(error, dev(1), 0.0, thr=1.0e-10*big(1), more="du_dt_str with the stress as a body force")
  call check_real(error, dev(2), 0.0, thr=1.0e-10*big(2), more="dv_dt_str with the stress as a body force")
  call check(error, maxval(abs(dsu(:,:,2))) > 0.0, .true., more="the body force reaches the second layer")
  call check(error, maxval(abs(dsu(:,:,2) - stru(:,:,2))) > 1.0e-3*maxval(abs(stru(:,:,2))), .true., &
             more="the stress as a body force differs from the stress as a boundary condition")

  ! The nonlocal stress, with its diagnostics.  The wave fields are always provided, since vertFPmix needs them (#48),
  ! and so is forces%omega_w2x, which the solo and FMS drivers do not allocate (#49).
  allocate(ub, mold=u1) ; allocate(ua, mold=u1) ; allocate(vb, mold=v1) ; allocate(va, mold=v1)
  call fpmix_velocities(fx, Waves, ub, vb)
  ua(:,:,:) = ub(:,:,:) ; va(:,:,:) = vb(:,:,:)
  call vertFPmix(ua, va, u0, v0, hbl, st%h, st%forces, dt_s*fx%US%s_to_T, .true., cemp, fx%G, fx%GV, fx%US, &
                 st%CS, st%OBC, Waves)
  call disable_averaging(fx%diag)
  allocate(uE(is:ie,js:je,nz), vE(is:ie,js:je,nz), uI(is:ie,js:je,nz), vI(is:ie,js:je,nz))
  allocate(uS(is:ie,js:je,nz), vS(is:ie,js:je,nz), uS0(is:ie,js:je,1), vS0(is:ie,js:je,1))
  allocate(t2s(is:ie,js:je,nz+1), t2w(is:ie,js:je,nz+1))
  call fpmix_expected(fx, st, Waves, ub, ua, vb, va, uE, vE, uI, vI, uS, vS, uS0, vS0, t2s, t2w)
  n_in = 0 ; n_out = 0
  do j=js,je ; do i=Isq,Ieq ; if (fx%G%mask2dCu(i,j) > 0.0) then
    if (ua(i,j,nz-1) /= ub(i,j,nz-1)) then ; n_in = n_in + 1 ; else ; n_out = n_out + 1 ; endif
  endif ; enddo ; enddo
  call check(error, (n_in > 0) .and. (n_out > 0), .true., &
             more="the nonlocal stress changes the fourth layer at some u-points and not at others")
  call check(error, maxval(abs(uS(:,:,1) - uS0(:,:,1))) > 0.1*maxval(abs(uS0)), .true., &
             more="the Stokes drift decays significantly in the first layer")

  ! The second run, with no diagnostics.
  st%u(:,:,:) = u0(:,:,:) ; st%v(:,:,:) = v0(:,:,:)
  call turn_off(st)
  call vertvisc(st%u, st%v, st%h, st%forces, st%visc, dt_s*fx%US%s_to_T, st%OBC, ADp0, st%CDp, fx%G, fx%GV, fx%US, &
                st%CS)
  call check_real(error, maxval(abs(st%u - u1)) + maxval(abs(st%v - v1)), 0.0, thr=0.0, &
                  more="the velocities are the same without the diagnostics")

  ! Close the diagnostics, which writes the file, and read them back.
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call check_u("Kv_u", kvu, "the total viscosity at u-points is the mean coupling times the thickness [m2 s-1]")
    call check_v("Kv_v", kvv, "the total viscosity at v-points is the mean coupling times the thickness [m2 s-1]")
    call check_u("Kv_gl90_u", kvgu, "the GL90 viscosity at u-points [m2 s-1]")
    call check_v("Kv_gl90_v", kvgv, "the GL90 viscosity at v-points [m2 s-1]")
    call check_u("au_visc", au, "the coupling coefficients at u-points [m s-1]")
    call check_v("av_visc", av, "the coupling coefficients at v-points [m s-1]")
    call check_u("au_gl90_visc", agu, "the GL90 coupling coefficients at u-points [m s-1]")
    call check_v("av_gl90_visc", agv, "the GL90 coupling coefficients at v-points [m s-1]")
    call check_u("Hu_visc", hu, "the thicknesses at u-points [m or kg m-2]")
    call check_v("Hv_visc", hv, "the thicknesses at v-points [m or kg m-2]")
    ! These are in m, although their units are given as kg m-2 in non-Boussinesq mode (#413).
    call check_u("HMLu_visc", hmlu, "the dynamic viscous mixed layer depth at u-points [m]")
    call check_v("HMLv_visc", hmlv, "the dynamic viscous mixed layer depth at v-points [m]")
    call check_u("du_dt_visc", accu, "the viscous acceleration at u-points [m s-2]")
    call check_v("dv_dt_visc", accv, "the viscous acceleration at v-points [m s-2]")
    call check_u("du_dt_visc_gl90", glu, "the GL90 acceleration at u-points [m s-2]")
    call check_v("dv_dt_visc_gl90", glv, "the GL90 acceleration at v-points [m s-2]")
    call check_u("du_dt_str", dsu, "the acceleration from the stress as a body force at u-points [m s-2]")
    call check_v("dv_dt_str", dsv, "the acceleration from the stress as a body force at v-points [m s-2]")
    call check_u("taux_bot", taubu, "the zonal bottom stress, with the Rayleigh drag [Pa]")
    call check_v("tauy_bot", taubv, "the meridional bottom stress, with the Rayleigh drag [Pa]")
    call check_u("hf_du_dt_visc_2d", hfu, "the sum of the fractional thicknesses times the acceleration [m s-2]")
    call check_v("hf_dv_dt_visc_2d", hfv, "the sum of the fractional thicknesses times the acceleration [m s-2]")
    call check_u("h_du_dt_visc", hdu, "the thickness times the viscous acceleration [m2 s-2]")
    call check_v("h_dv_dt_visc", hdv, "the thickness times the viscous acceleration [m2 s-2]")
    call check_u("h_du_dt_str", hsu, "the thickness times the acceleration from the stress [m2 s-2]")
    call check_v("h_dv_dt_str", hsv, "the thickness times the acceleration from the stress [m2 s-2]")
    call check_u("du_dt_str_visc_rem", sru, "the viscous remnant times the acceleration from the stress [m s-2]")
    call check_v("dv_dt_str_visc_rem", srv, "the viscous remnant times the acceleration from the stress [m s-2]")
    allocate(kvs(is:ie,js:je,nz+1))
    do k=1,nz+1 ; do j=js,je ; do i=is,ie
      kvs(i,j,k) = st%visc%Kv_slow(i,j,k) * fx%GV%HZ_T_to_m2_s
    enddo ; enddo ; enddo
    call check_h("Kv_slow", kvs, "the slow viscosity [m2 s-1]")
    call check_h("GLwork", glw, "the GL90 work, from the faces to the tracer points [m3 s-3]")
    call check_h("uE_h", uE, "the zonal Eulerian velocity at tracer points [m s-1]")
    call check_h("vE_h", vE, "the meridional Eulerian velocity at tracer points [m s-1]")
    call check_h("uInc_h", uI, "the zonal nonlocal increment at tracer points [m s-1]")
    call check_h("vInc_h", vI, "the meridional nonlocal increment at tracer points [m s-1]")
    call check_h("uStk0", uS0, "the zonal surface Stokes drift [m s-1]")
    call check_h("vStk0", vS0, "the meridional surface Stokes drift [m s-1]")
    if (fx%GV%H_to_Z == 1.0) then
      ! The Stokes drift is only right when the units of thickness and depth are the same (#411).  It is
      ! checked in every mode by the known-bug drivers.
      call check_h("uStk", uS, "the zonal Stokes drift at the centers of the layers [m s-1]")
      call check_h("vStk", vS, "the meridional Stokes drift at the centers of the layers [m s-1]")
    endif
    ! The angles at the last interior interface are overwritten (#412), and are checked by the
    ! known-bug drivers.  Those at the other interfaces are checked here.
    call check_diag(error, ncid, "Omega_tau2s", t2s, fx%G%mask2dT(is:ie,js:je), &
                    "the angle from the shear to the stress [rad]", angle=.true., levels=[1, 2, 3, 4, 6])
    call check_diag(error, ncid, "Omega_tau2w", t2w, fx%G%mask2dT(is:ie,js:je), &
                    "the angle from the wind to the stress [rad]", angle=.true., levels=[1, 2, 3, 4, 6])
    call check(error, (maxval(abs(t2s(:,:,2:4))) > 0.1) .and. (maxval(abs(t2w(:,:,2:4))) > 0.1), .true., &
               more="the angles of the stress are not small")
    ierr = nf90_close(ncid)
  endif

  call finish_case(fx, st, Waves, gp_old)

contains

  !> Check a diagnostic at the u-points
  subroutine check_u(name, expected, label)
    character(len=*), intent(in) :: name  !< The name of the diagnostic
    real,             intent(in) :: expected(:,:,:) !< The expected values, in MKS units [a]
    character(len=*), intent(in) :: label !< A description of the diagnostic
    call check_diag(error, ncid, name, expected, fx%G%mask2dCu(Isq:Ieq,js:je), label)
  end subroutine check_u

  !> Check a diagnostic at the v-points
  subroutine check_v(name, expected, label)
    character(len=*), intent(in) :: name  !< The name of the diagnostic
    real,             intent(in) :: expected(:,:,:) !< The expected values, in MKS units [a]
    character(len=*), intent(in) :: label !< A description of the diagnostic
    call check_diag(error, ncid, name, expected, fx%G%mask2dCv(is:ie,Jsq:Jeq), label)
  end subroutine check_v

  !> Check a diagnostic at the tracer points
  subroutine check_h(name, expected, label)
    character(len=*), intent(in) :: name  !< The name of the diagnostic
    real,             intent(in) :: expected(:,:,:) !< The expected values, in MKS units [a]
    character(len=*), intent(in) :: label !< A description of the diagnostic
    call check_diag(error, ncid, name, expected, fx%G%mask2dT(is:ie,js:je), label)
  end subroutine check_h
end subroutine test_vf_diags

!> Run the vertical viscosity with the diagnostics that known bugs make wrong, and check them.  This test is run by
!! drivers that request KE_visc_gl90 (which is registered by MOM_diagnostics) without the GL90 diagnostics of the
!! vertical viscosity, and the Stokes drift and the angles of the nonlocal stress.  It fails until the bugs are fixed.
subroutine test_vf_known_bugs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  type(diagnostics_CS) :: dCS
  type(diag_grid_storage) :: pre_sync
  type(wave_parameters_CS), pointer :: Waves => NULL()
  type(time_type) :: t_post
  real, dimension(:,:), pointer :: p_surf => NULL() ! The surface pressure, which is not used [R L2 T-2 ~> Pa]
  real, allocatable :: hbl(:,:)      ! The boundary layer thickness [H ~> m or kg m-2]
  real, allocatable :: u0(:,:,:), ub(:,:,:), ua(:,:,:) ! Zonal velocities [L T-1 ~> m s-1]
  real, allocatable :: v0(:,:,:), vb(:,:,:), va(:,:,:) ! Meridional velocities [L T-1 ~> m s-1]
  real, allocatable :: uh(:,:,:), vh(:,:,:) ! Transports [H L2 T-1 ~> m3 s-1 or kg s-1]
  real, allocatable :: keu(:,:,:), kev(:,:,:) ! Area integrals of the GL90 work at velocity points [m5 s-3]
  real, allocatable :: ke(:,:,:)    ! The expected KE_visc_gl90 [m3 s-3]
  real, allocatable :: uE(:,:,:), vE(:,:,:)     ! uE_h and vE_h [m s-1]
  real, allocatable :: uI(:,:,:), vI(:,:,:)     ! uInc_h and vInc_h [m s-1]
  real, allocatable :: uS(:,:,:), vS(:,:,:)     ! uStk and vStk [m s-1]
  real, allocatable :: uS0(:,:,:), vS0(:,:,:)   ! uStk0 and vStk0 [m s-1]
  real, allocatable :: t2s(:,:,:), t2w(:,:,:)   ! Omega_tau2s and Omega_tau2w [rad]
  real :: h5(5)  ! The thicknesses of a column [m]
  real :: a6(6), ag6(6) ! The total and GL90 coupling coefficients of a column [m s-1]
  real :: r5(5)  ! The Rayleigh drag velocities of a column [m s-1]
  real :: uo(5)  ! The velocities of a column before viscosity [m s-1]
  real :: acc(5), acs(5), acg(5) ! The accelerations of a column [m s-2]
  real :: taub ! The bottom stress over the density [m2 s-2]
  real :: trans ! A transport [m3 s-1]
  real :: dev, big ! The largest difference of the GL90 accelerations in memory and the largest value [m s-2]
  real :: gp_old(6) ! The reduced gravities of the grid [L2 Z-1 T-2 ~> m s-2]
  integer :: i, j, k, is, ie, js, je, Isq, Ieq, Jsq, Jeq, nz, ncid, ierr

  call setup_case(fx, st, Waves, hbl, "vf_diags_bugs", gp_old)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  Isq = fx%G%IscB ; Ieq = fx%G%IecB ; Jsq = fx%G%JscB ; Jeq = fx%G%JecB
  ! MOM_diagnostics allocates the GL90 accelerations for KE_visc_gl90, as it does in the model.
  call MOM_diagnostics_init(st%MIS, st%ADp, st%CDp, fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, dCS, st%tv)
  call check(error, associated(st%ADp%du_dt_visc_gl90) .and. associated(st%ADp%dv_dt_visc_gl90), .true., &
             more="the GL90 accelerations are allocated for KE_visc_gl90")
  allocate(u0, source=st%u) ; allocate(v0, source=st%v)
  ! Transports through the faces, which differ from one face and layer to another and are zero at closed faces
  allocate(uh, mold=st%u) ; allocate(vh, mold=st%v)
  do k=1,nz
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
      trans = 1.0e5 * (1.0 + 0.2*real(k)) * pfac(fx, i, j, 0.1, -0.2)
      uh(i,j,k) = (fx%G%mask2dCu(i,j) * trans) * (fx%GV%m_to_H * fx%US%m_to_L**2 * fx%US%T_to_s)
    enddo ; enddo
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      trans = -7.0e4 * (1.0 + 0.1*real(k)) * pfac(fx, i, j, -0.1, 0.1)
      vh(i,j,k) = (fx%G%mask2dCv(i,j) * trans) * (fx%GV%m_to_H * fx%US%m_to_L**2 * fx%US%T_to_s)
    enddo ; enddo
  enddo

  t_post = set_time(post_secs)
  call enable_averaging(avg_s, t_post, fx%diag)
  call vf_coef(fx, st, dt_s)
  call vertvisc(st%u, st%v, st%h, st%forces, st%visc, dt_s*fx%US%s_to_T, st%OBC, st%ADp, st%CDp, fx%G, fx%GV, fx%US, &
                st%CS)

  ! The expected GL90 accelerations, and the area integrals of the GL90 work that KE_visc_gl90 is found from
  allocate(keu(Isq:Ieq,js:je,nz), kev(is:ie,Jsq:Jeq,nz), source=0.0)
  dev = 0.0 ; big = 0.0
  if (.not.(associated(st%ADp%du_dt_visc_gl90) .and. associated(st%ADp%dv_dt_visc_gl90))) then
    call MOM_diagnostics_end(dCS, st%ADp, st%CDp)
    call finish_case(fx, st, Waves, gp_old)
    return
  endif
  do j=js,je ; do i=Isq,Ieq ; if (fx%G%mask2dCu(i,j) > 0.0) then
    do k=1,nz+1
      a6(k) = st%CS%a_u(i,j,k) * fx%US%s_to_T / fx%GV%m_to_H
      ag6(k) = st%CS%a_u_gl90(i,j,k) * fx%US%s_to_T / fx%GV%m_to_H
    enddo
    do k=1,nz
      h5(k) = st%CS%h_u(i,j,k) / fx%GV%m_to_H ; uo(k) = u0(i,j,k) * fx%US%L_T_to_m_s
      r5(k) = st%visc%Ray_u(i,j,k) * fx%US%s_to_T / fx%GV%m_to_H
    enddo
    call column_accels(h5, a6, ag6, r5, uo, 0.0, acc, acs, acg, taub)
    do k=1,nz
      keu(i,j,k) = (uh(i,j,k) * fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T) * &
                   (fx%G%dxCu(i,j) * fx%US%L_to_m) * acg(k)
      dev = max(dev, abs(st%ADp%du_dt_visc_gl90(i,j,k) * fx%US%L_T2_to_m_s2 - acg(k))) ; big = max(big, abs(acg(k)))
    enddo
  endif ; enddo ; enddo
  do j=Jsq,Jeq ; do i=is,ie ; if (fx%G%mask2dCv(i,j) > 0.0) then
    do k=1,nz+1
      a6(k) = st%CS%a_v(i,j,k) * fx%US%s_to_T / fx%GV%m_to_H
      ag6(k) = st%CS%a_v_gl90(i,j,k) * fx%US%s_to_T / fx%GV%m_to_H
    enddo
    do k=1,nz
      h5(k) = st%CS%h_v(i,j,k) / fx%GV%m_to_H ; uo(k) = v0(i,j,k) * fx%US%L_T_to_m_s
      r5(k) = st%visc%Ray_v(i,j,k) * fx%US%s_to_T / fx%GV%m_to_H
    enddo
    call column_accels(h5, a6, ag6, r5, uo, 0.0, acc, acs, acg, taub)
    do k=1,nz
      kev(i,j,k) = (vh(i,j,k) * fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T) * &
                   (fx%G%dyCv(i,j) * fx%US%L_to_m) * acg(k)
      dev = max(dev, abs(st%ADp%dv_dt_visc_gl90(i,j,k) * fx%US%L_T2_to_m_s2 - acg(k))) ; big = max(big, abs(acg(k)))
    enddo
  endif ; enddo ; enddo
  ! The GL90 accelerations are only found if du_dt_visc_gl90, dv_dt_visc_gl90 or GLwork is requested, and otherwise the
  ! arrays hold the velocities (#410).
  call check_real(error, dev, 0.0, thr=1.0e-10*big, &
                  more="the GL90 accelerations are found for KE_visc_gl90 alone (#410)")
  allocate(ke(is:ie,js:je,nz))
  do k=1,nz ; do j=js,je ; do i=is,ie
    ke(i,j,k) = (0.5 / (fx%G%areaT(i,j) * fx%US%L_to_m**2)) * &
                ((keu(i,j,k) + keu(i-1,j,k)) + (kev(i,j,k) + kev(i,j-1,k)))
  enddo ; enddo ; enddo

  ! The nonlocal stress, with its diagnostics, and the kinetic energy diagnostic
  allocate(ub, mold=st%u) ; allocate(ua, mold=st%u) ; allocate(vb, mold=st%v) ; allocate(va, mold=st%v)
  call fpmix_velocities(fx, Waves, ub, vb)
  ua(:,:,:) = ub(:,:,:) ; va(:,:,:) = vb(:,:,:)
  call vertFPmix(ua, va, u0, v0, hbl, st%h, st%forces, dt_s*fx%US%s_to_T, .true., cemp, fx%G, fx%GV, fx%US, &
                 st%CS, st%OBC, Waves)
  ! The fixture has no remapped diagnostic coordinates, so the grid storage holds only the thicknesses.  The energy
  ! diagnostics are only found with a positive time step.
  pre_sync%num_diag_coords = 0
  allocate(pre_sync%h_state, source=st%h)
  call calculate_diagnostic_fields(st%u, st%v, st%h, uh, vh, st%tv, st%ADp, st%CDp, p_surf, dt_s*fx%US%s_to_T, &
                                   pre_sync, fx%G, fx%GV, fx%US, dCS)
  call disable_averaging(fx%diag)
  allocate(uE(is:ie,js:je,nz), vE(is:ie,js:je,nz), uI(is:ie,js:je,nz), vI(is:ie,js:je,nz))
  allocate(uS(is:ie,js:je,nz), vS(is:ie,js:je,nz), uS0(is:ie,js:je,1), vS0(is:ie,js:je,1))
  allocate(t2s(is:ie,js:je,nz+1), t2w(is:ie,js:je,nz+1))
  call fpmix_expected(fx, st, Waves, ub, ua, vb, va, uE, vE, uI, vI, uS, vS, uS0, vS0, t2s, t2w)

  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call check_diag(error, ncid, "KE_visc_gl90", ke, fx%G%mask2dT(is:ie,js:je), &
                    "the GL90 kinetic energy source is found from the GL90 accelerations (#410) [m3 s-3]")
    ! The depths of the layers are in [H] and the wavenumbers in [Z-1] (#411), which is only right
    ! in a Boussinesq run without dimensional rescaling.
    call check_diag(error, ncid, "uStk", uS, fx%G%mask2dT(is:ie,js:je), &
                    "the zonal Stokes drift at the centers of the layers (#411) [m s-1]")
    call check_diag(error, ncid, "vStk", vS, fx%G%mask2dT(is:ie,js:je), &
                    "the meridional Stokes drift at the centers of the layers (#411) [m s-1]")
    ! The angles at the last interior interface are replaced by those for a shear of zero (#412).
    call check(error, (maxval(abs(t2s(:,:,nz))) > 0.1) .and. (maxval(abs(t2w(:,:,nz))) > 0.1), .true., &
               more="the angles at the last interior interface are not small")
    call check_diag(error, ncid, "Omega_tau2s", t2s, fx%G%mask2dT(is:ie,js:je), &
                    "the angle from the shear to the stress at the last interior interface (#412) [rad]", &
                    angle=.true., levels=[nz])
    call check_diag(error, ncid, "Omega_tau2w", t2w, fx%G%mask2dT(is:ie,js:je), &
                    "the angle from the wind to the stress at the last interior interface (#412) [rad]", &
                    angle=.true., levels=[nz])
    ierr = nf90_close(ncid)
  endif

  ! MOM_diagnostics_end does not deallocate the GL90 accelerations (#234).
  call MOM_diagnostics_end(dCS, st%ADp, st%CDp)
  call finish_case(fx, st, Waves, gp_old)
end subroutine test_vf_known_bugs

!> Turn off the diagnostics that the vertical viscosity registered
subroutine turn_off(st)
  type(vf_state), intent(inout) :: st !< The state, whose control structure has its diagnostics turned off

  st%CS%id_du_dt_visc = -1 ; st%CS%id_dv_dt_visc = -1 ; st%CS%id_du_dt_visc_gl90 = -1 ; st%CS%id_dv_dt_visc_gl90 = -1
  st%CS%id_GLwork = -1 ; st%CS%id_au_vv = -1 ; st%CS%id_av_vv = -1 ; st%CS%id_au_gl90_vv = -1
  st%CS%id_av_gl90_vv = -1 ; st%CS%id_du_dt_str = -1 ; st%CS%id_dv_dt_str = -1 ; st%CS%id_h_u = -1
  st%CS%id_h_v = -1 ; st%CS%id_hML_u = -1 ; st%CS%id_hML_v = -1 ; st%CS%id_taux_bot = -1
  st%CS%id_tauy_bot = -1 ; st%CS%id_Kv_slow = -1 ; st%CS%id_Kv_u = -1 ; st%CS%id_Kv_v = -1
  st%CS%id_Kv_gl90_u = -1 ; st%CS%id_Kv_gl90_v = -1 ; st%CS%id_h_du_dt_visc = -1 ; st%CS%id_h_dv_dt_visc = -1
  st%CS%id_hf_du_dt_visc_2d = -1 ; st%CS%id_hf_dv_dt_visc_2d = -1 ; st%CS%id_h_du_dt_str = -1
  st%CS%id_h_dv_dt_str = -1 ; st%CS%id_du_dt_str_visc_rem = -1 ; st%CS%id_dv_dt_str_visc_rem = -1
end subroutine turn_off

end module MOM_vert_friction_diags_tests
