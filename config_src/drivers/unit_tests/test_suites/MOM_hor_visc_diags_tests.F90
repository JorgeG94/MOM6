! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the horizontal viscosity.
!!
!! The drivers that run these tests request the diagnostics that the module registers, so that their registration
!! and posting are exercised.  FMS stops a program that registers a requested diagnostic twice, so each driver
!! has a single test, and the module is initialized once.  There is a collection of tests for each of the
!! configurations that register different sets of diagnostics: Laplacian and biharmonic Smagorinsky viscosities
!! with the acceleration diagnostics, the Leith+E viscosity, and the MEKE backscatter with its kill switch.
!! Averaging is enabled so that the diagnostics are sent to the diagnostic manager, which the test does not read back,
!! so these tests check that the ids are registered, that the results do not depend on whether the diagnostics are
!! requested (by turning the ids off for a second run), and that there is an acceleration.
!!
!! The values of the diagnostics are checked by the driver test_MOM_hor_visc_chksum_diags, which writes them as
!! checksums (DIAG_AS_CHKSUM), with their means, minima and maxima over the computational domain, for the MEKE
!! backscatter with the acceleration diagnostics.
module MOM_hor_visc_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_set_state_ptrs
use MOM_hor_visc, only : hor_visc_CS, horizontal_viscosity
use MOM_hor_visc_tests, only : hv_state, hv_setup, hv_run, hv_finish, set_random_flow
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real
use MOM_variables, only : accel_diag_ptrs, thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_leithy_tests, collect_ebt_tests, collect_chksum_tests

real, parameter :: avg_s = 900.0 !< The averaging interval [s]
real, parameter :: ku_ebt = -4.0e2 !< The MEKE viscosity of the backscatter tests [m2 s-1]
!> The parameters of the MEKE backscatter tests, with a kill switch that is set in some places and not in others
character(len=60), parameter :: ebt_lines(8) = [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = True', &
    'USE_MEKE = True', 'EY24_EBT_BS = True', 'KH = 1.0e3', 'AH = 1.0e16', 'KILL_SWITCH_COEF = 0.72', &
    'KILL_SWITCH_TIMESCALE = 80.0']
!> The file of checksums that test_MOM_hor_visc_chksum_diags names
character(len=*), parameter :: chksum_file = "hv_chksum_diag"

contains

!> Collect the test of the diagnostics of the Smagorinsky viscosities with the acceleration diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("Smagorinsky viscosity diagnostics", test_smag_diags) ]
end subroutine collect_tests

!> Collect the test of the diagnostics of the Leith+E viscosity
subroutine collect_leithy_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("Leith+E viscosity diagnostics", test_leithy_diags) ]
end subroutine collect_leithy_tests

!> Collect the test of the diagnostics of the MEKE backscatter
subroutine collect_ebt_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("MEKE backscatter diagnostics", test_ebt_diags) ]
end subroutine collect_ebt_tests

!> Collect the test of the values of the diagnostics, which are written as checksums
subroutine collect_chksum_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("values of the MEKE backscatter and acceleration diagnostics", test_chksum_diags) ]
end subroutine collect_chksum_tests

!> Run the viscosity twice, with the diagnostics that are requested and without them, and compare the results, which
!! have to be bitwise identical, and have to be nonzero.  The ids to turn off are those that the caller names in
!! the control structure before the second run, by the routine that is passed.
subroutine run_twice(error, fx, st, ADp, disable, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(inout) :: fx   !< The model setup
  type(hv_state),          intent(inout) :: st   !< The state
  type(accel_diag_ptrs),   intent(in)    :: ADp  !< The acceleration diagnostics
  interface
    subroutine disable(CS)
      import :: hor_visc_CS
      type(hor_visc_CS), intent(inout) :: CS !< The control structure whose diagnostics are turned off
    end subroutine disable
  end interface
  character(len=*),        intent(in)    :: label !< A label for failure messages
  real, allocatable :: u1(:,:,:), v1(:,:,:) ! The accelerations of the first run [L T-2 ~> m s-2]
  real, allocatable :: s1(:,:) ! The frictional work of the first run [R Z L2 T-3 ~> W m-2]
  real, allocatable :: b1(:,:) ! The biharmonic frictional work of the first run [R Z L2 T-3 ~> W m-2]
  integer :: ipass

  call set_random_flow(fx, st, .true.)
  do ipass=1,2
    if (ipass == 2) call disable(st%CS)
    call enable_averaging(avg_s, fx%Time, fx%diag)
    call hv_run(fx, st, ADp=ADp)
    call disable_averaging(fx%diag)
    if (ipass == 1) then
      allocate(u1, source=st%diffu) ; allocate(v1, source=st%diffv)
      if (allocated(st%MEKE%mom_src)) then
        allocate(s1, source=st%MEKE%mom_src)
      else
        allocate(s1(1,1), source=0.0)
      endif
      if (allocated(st%MEKE%mom_src_bh)) then
        allocate(b1, source=st%MEKE%mom_src_bh)
      else
        allocate(b1(1,1), source=0.0)
      endif
    endif
  enddo
  call check_real(error, maxval(abs(st%diffu - u1)), 0.0, thr=0.0, more=label//": diffu is unchanged by diagnostics")
  call check_real(error, maxval(abs(st%diffv - v1)), 0.0, thr=0.0, more=label//": diffv is unchanged by diagnostics")
  if (allocated(st%MEKE%mom_src)) then
    call check_real(error, maxval(abs(st%MEKE%mom_src - s1)), 0.0, thr=0.0, &
                    more=label//": the frictional work is unchanged by diagnostics")
    call check(error, maxval(abs(s1)) > 0.0, .true., more=label//": there is frictional work to compare")
  endif
  if (allocated(st%MEKE%mom_src_bh)) then
    call check_real(error, maxval(abs(st%MEKE%mom_src_bh - b1)), 0.0, thr=0.0, &
                    more=label//": the biharmonic frictional work is unchanged by diagnostics")
    call check(error, maxval(abs(b1)) > 0.0, .true., more=label//": there is biharmonic frictional work to compare")
  endif
  call check(error, maxval(abs(u1)) > 0.0, .true., more=label//": there is a zonal acceleration to compare")
  call check(error, maxval(abs(v1)) > 0.0, .true., more=label//": there is a meridional acceleration to compare")
end subroutine run_twice

!> Allocate the acceleration diagnostics that the viscosity fills and set them to nonzero values
subroutine set_adp(fx, ADp)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(accel_diag_ptrs),   intent(inout) :: ADp !< The acceleration diagnostics, whose arrays that the viscosity
                                                !! allocated are set to nonzero values

  if (associated(ADp%diag_hfrac_u)) ADp%diag_hfrac_u(:,:,:) = 0.2
  if (associated(ADp%diag_hfrac_v)) ADp%diag_hfrac_v(:,:,:) = 0.2
  if (associated(ADp%diag_hu)) ADp%diag_hu(:,:,:) = 100.0 * fx%GV%m_to_H
  if (associated(ADp%diag_hv)) ADp%diag_hv(:,:,:) = 100.0 * fx%GV%m_to_H
  if (associated(ADp%visc_rem_u)) ADp%visc_rem_u(:,:,:) = 0.7
  if (associated(ADp%visc_rem_v)) ADp%visc_rem_v(:,:,:) = 0.7
end subroutine set_adp

!> Turn off the diagnostics of the Smagorinsky configuration
subroutine disable_smag(CS)
  type(hor_visc_CS), intent(inout) :: CS !< The control structure whose diagnostics are turned off

  CS%id_normstress = -1 ; CS%id_shearstress = -1 ; CS%id_diffu = -1 ; CS%id_diffv = -1
  CS%id_hf_diffu_2d = -1 ; CS%id_hf_diffv_2d = -1 ; CS%id_h_diffu = -1 ; CS%id_h_diffv = -1
  CS%id_intz_diffu_2d = -1 ; CS%id_intz_diffv_2d = -1 ; CS%id_diffu_visc_rem = -1 ; CS%id_diffv_visc_rem = -1
  CS%id_Ah_h = -1 ; CS%id_Ah_q = -1 ; CS%id_grid_Re_Ah = -1 ; CS%id_Kh_h = -1 ; CS%id_Kh_q = -1
  CS%id_grid_Re_Kh = -1 ; CS%id_vort_xy_q = -1 ; CS%id_div_xx_h = -1 ; CS%id_sh_xy_q = -1 ; CS%id_sh_xx_h = -1
  CS%id_FrictWork = -1 ; CS%id_FrictWorkIntz = -1 ; CS%id_FrictWork_bh = -1 ; CS%id_FrictWorkIntz_bh = -1
end subroutine disable_smag

!> Turn off the diagnostics of the Leith+E configuration
subroutine disable_leithy(CS)
  type(hor_visc_CS), intent(inout) :: CS !< The control structure whose diagnostics are turned off

  CS%id_Ah_h = -1 ; CS%id_Ah_q = -1 ; CS%id_Kh_h = -1 ; CS%id_Kh_q = -1 ; CS%id_BS_coeff_h = -1
  CS%id_BS_coeff_q = -1 ; CS%id_FrictWork = -1 ; CS%id_vort_xy_q = -1
end subroutine disable_leithy

!> Turn off the diagnostics of the MEKE backscatter configuration
subroutine disable_ebt(CS)
  type(hor_visc_CS), intent(inout) :: CS !< The control structure whose diagnostics are turned off

  CS%id_visc_limit_h = -1 ; CS%id_visc_limit_q = -1 ; CS%id_visc_limit_h_frac = -1 ; CS%id_visc_limit_q_frac = -1
  CS%id_visc_limit_h_flag = -1 ; CS%id_visc_limit_q_flag = -1 ; CS%id_BS_coeff_h = -1 ; CS%id_BS_coeff_q = -1
  CS%id_Ah_h = -1 ; CS%id_Ah_q = -1 ; CS%id_Kh_h = -1 ; CS%id_Kh_q = -1
end subroutine disable_ebt

!> Laplacian and biharmonic Smagorinsky viscosities register and post all of the viscosity diagnostics
subroutine test_smag_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  type(accel_diag_ptrs) :: ADp

  call hv_setup(fx, st, "hv_diags_smag", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = True', &
                'SMAGORINSKY_KH = True', 'SMAG_LAP_CONST = 0.15', 'SMAGORINSKY_AH = True', 'SMAG_BI_CONST = 0.06', &
                'KH = 1.0e3', 'AH = 1.0e12'], ADp)
  associate (CS => st%CS)
  call check(error, CS%id_normstress > 0 .and. CS%id_shearstress > 0 .and. CS%id_diffu > 0 .and. CS%id_diffv > 0, &
             .true., more="stresses and accelerations are registered")
  call check(error, CS%id_hf_diffu_2d > 0 .and. CS%id_hf_diffv_2d > 0 .and. CS%id_h_diffu > 0 .and. &
             CS%id_h_diffv > 0, .true., more="thickness-weighted accelerations are registered")
  call check(error, CS%id_intz_diffu_2d > 0 .and. CS%id_intz_diffv_2d > 0 .and. CS%id_diffu_visc_rem > 0 .and. &
             CS%id_diffv_visc_rem > 0, .true., more="vertically summed accelerations are registered")
  call check(error, CS%id_Ah_h > 0 .and. CS%id_Ah_q > 0 .and. CS%id_grid_Re_Ah > 0, .true., &
             more="biharmonic viscosities are registered")
  call check(error, CS%id_Kh_h > 0 .and. CS%id_Kh_q > 0 .and. CS%id_grid_Re_Kh > 0, .true., &
             more="Laplacian viscosities are registered")
  call check(error, CS%id_vort_xy_q > 0 .and. CS%id_div_xx_h > 0 .and. CS%id_sh_xy_q > 0 .and. CS%id_sh_xx_h > 0, &
             .true., more="strains are registered")
  call check(error, CS%id_FrictWork > 0 .and. CS%id_FrictWorkIntz > 0 .and. CS%id_FrictWork_bh > 0 .and. &
             CS%id_FrictWorkIntz_bh > 0, .true., more="frictional work is registered")
  call check(error, associated(ADp%diag_hfrac_u) .and. associated(ADp%diag_hfrac_v), .true., &
             more="the fractional thicknesses of the acceleration diagnostics are allocated")
  call check(error, associated(ADp%diag_hu) .and. associated(ADp%diag_hv), .true., &
             more="the thicknesses of the acceleration diagnostics are allocated")
  call check(error, associated(ADp%visc_rem_u) .and. associated(ADp%visc_rem_v), .true., &
             more="the viscous remnants of the acceleration diagnostics are allocated")
  end associate
  call set_adp(fx, ADp)
  ! The frictional work is accumulated into the MEKE source, which is compared between the two runs.  The run without
  ! the diagnostics still finds the frictional work because the MEKE source is allocated.
  allocate(st%MEKE%mom_src(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
  allocate(st%MEKE%mom_src_bh(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
  call run_twice(error, fx, st, ADp, disable_smag, "Smagorinsky")
  call hv_finish(fx, st)
end subroutine test_smag_diags

!> The Leith+E viscosity registers its backscatter coefficients
subroutine test_leithy_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  type(accel_diag_ptrs) :: ADp

  call hv_setup(fx, st, "hv_diags_leithy", [character(len=60) :: 'LAPLACIAN = True', 'BIHARMONIC = True', &
                'USE_LEITHY = True', 'LEITH_BI_CONST = 1.0', 'AH = 1.0e5'], ADp)
  associate (CS => st%CS)
  call check(error, CS%id_BS_coeff_h > 0 .and. CS%id_BS_coeff_q > 0, .true., &
             more="backscatter coefficients are registered")
  call check(error, CS%id_Ah_h > 0 .and. CS%id_Ah_q > 0 .and. CS%id_Kh_h > 0 .and. CS%id_Kh_q > 0, .true., &
             more="viscosities are registered")
  call check(error, CS%id_vort_xy_q > 0 .and. CS%id_FrictWork > 0, .true., &
             more="vorticity and frictional work are registered")
  end associate
  call run_twice(error, fx, st, ADp, disable_leithy, "Leith+E")
  call hv_finish(fx, st)
end subroutine test_leithy_diags

!> The MEKE backscatter registers the diagnostics of its kill switch.  The biharmonic viscosity is capped at its
!! stability limit for the time step, and the kill switch is set where it reaches KILL_SWITCH_COEF times the limit for
!! KILL_SWITCH_TIMESCALE, so with a capped viscosity the fraction of that limit is KILL_SWITCH_TIMESCALE / (DT
!! KILL_SWITCH_COEF), here 0.8 / 0.72 = 1.11, and less where the viscosity is less than the cap.  The kill switch is
!! then set in some places and not in others (which test_MOM_hor_visc_chksum_diags checks), so that the backscatter
!! acts in both runs.  Removing the MEKE viscosity in a third run changes the acceleration, which it would not if the
!! kill switch were set everywhere.
!!
!! The fraction is found as 0/0 in the halo rows beyond the walls, where the limit is zero (#268).
!! Those values are not in the computational domain, so they are not compared or posted, but a build that traps
!! invalid operations stops in this test.
subroutine test_ebt_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  type(accel_diag_ptrs) :: ADp
  real, allocatable :: u_bs(:,:,:) ! The zonal acceleration with the backscatter [L T-2 ~> m s-2]

  call hv_setup(fx, st, "hv_diags_ebt", ebt_lines, ADp)
  associate (CS => st%CS)
  call check(error, CS%id_visc_limit_h > 0 .and. CS%id_visc_limit_q > 0 .and. CS%id_visc_limit_h_frac > 0 .and. &
             CS%id_visc_limit_q_frac > 0 .and. CS%id_visc_limit_h_flag > 0 .and. CS%id_visc_limit_q_flag > 0, &
             .true., more="kill switch diagnostics are registered")
  call check(error, CS%id_BS_coeff_h > 0 .and. CS%id_BS_coeff_q > 0, .true., &
             more="backscatter coefficients are registered")
  end associate
  allocate(st%MEKE%Ku(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=ku_ebt*fx%US%m_to_L**2*fx%US%T_to_s)
  call run_twice(error, fx, st, ADp, disable_ebt, "MEKE backscatter")
  allocate(u_bs, source=st%diffu)
  st%MEKE%Ku(:,:) = 0.0
  call hv_run(fx, st, ADp=ADp)
  ! The biharmonic viscosity dominates the acceleration: the backscatter of the MEKE viscosity changes it by about
  ! Ku k**2 / (Ah k**4), a few parts in 10**4 for the wavenumbers k of the flow, far more than roundoff.
  call check(error, maxval(abs(st%diffu - u_bs)) > 1.0e-6 * maxval(abs(u_bs)), .true., &
             more="the backscatter changes the acceleration where the kill switch is not set")
  call hv_finish(fx, st)
end subroutine test_ebt_diags

!> The diagnostics of the MEKE backscatter with the acceleration diagnostics are written as checksums, whose means,
!! minima and maxima over the computational domain are compared with those of the results of the viscosity.  The
!! accelerations are posted in MKS units, multiplied by the thicknesses (100 m), fractional thicknesses (0.2) and
!! viscous remnants (0.7) that set_adp gives, in each layer and summed over the layers.  The kill switch is set in
!! some places and not in others, and the backscatter coefficient is the MEKE viscosity where it is not set and zero
!! where it is, so its mean is the MEKE viscosity times the fraction of the cells where the kill switch is not set.
!! The diagnostics at u points (v points) are on the faces to the east (north) of the cells of the domain.
subroutine test_chksum_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hv_state), target :: st
  type(accel_diag_ptrs) :: ADp
  type(thermo_var_ptrs), target :: tv ! An empty thermodynamic state
  character(len=200), allocatable :: lines(:) ! The lines of the file of checksums
  real, allocatable :: du(:,:,:), dv(:,:,:) ! The accelerations at the points of the statistics [m s-2]
  real :: flag_mean, flag_min, flag_max ! The statistics of the flag of the kill switch at h points [nondim]
  real :: bs_mean, bs_min, bs_max ! The statistics of the backscatter coefficient at h points [m2 s-1]
  integer :: n, u, ios, is, ie, js, je, nz

  call hv_setup(fx, st, "hv_diags_chksum", ebt_lines, ADp)
  ! The fraction of the limit of the viscosity at q points is NaN at the vertices on the walls, where the limit is
  ! zero (#268), and those vertices are in the region whose checksums are written, which stops the
  ! program, so this diagnostic is not posted here.
  st%CS%id_visc_limit_q_frac = -1
  call set_adp(fx, ADp)
  allocate(st%MEKE%Ku(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=ku_ebt*fx%US%m_to_L**2*fx%US%T_to_s)
  call set_random_flow(fx, st, .true.)
  ! In checksum mode, the horizontal averages of the diagnostics are also written, which use the thicknesses.
  call diag_set_state_ptrs(st%h, tv, fx%diag)
  call enable_averaging(avg_s, fx%Time, fx%diag)
  call hv_run(fx, st, ADp=ADp)
  call disable_averaging(fx%diag)
  fx%diag%h => null() ; fx%diag%T => null() ; fx%diag%S => null() ; fx%diag%tv => null()
  fx%diag%eqn_of_state => null()

  ! The file is closed, as at the end of the diagnostics, so that it can be read.
  close(fx%diag%chksum_iounit) ; fx%diag%chksum_iounit = -3
  allocate(lines(2000)) ; n = 0
  open(newunit=u, file=chksum_file, status='old', action='read', iostat=ios)
  call check(error, ios, 0, more="the file of checksums can be opened")
  if (ios == 0) then
    do
      if (n == size(lines)) exit
      read(u, '(a)', iostat=ios) lines(n+1)
      if (ios /= 0) exit
      n = n + 1
    enddo
    close(u, status='delete')
  endif

  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  du = st%diffu(is:ie,js:je,:) * fx%US%L_T2_to_m_s2
  dv = st%diffv(is:ie,js:je,:) * fx%US%L_T2_to_m_s2
  call check_stats(error, lines, n, "ocean_model-diffu ", du)
  call check_stats(error, lines, n, "ocean_model-diffv ", dv)
  call check_stats(error, lines, n, "ocean_model-h_diffu ", 100.0 * du)
  call check_stats(error, lines, n, "ocean_model-h_diffv ", 100.0 * dv)
  call check_stats(error, lines, n, "ocean_model-diffu_visc_rem ", 0.7 * du)
  call check_stats(error, lines, n, "ocean_model-diffv_visc_rem ", 0.7 * dv)
  call check_stats(error, lines, n, "ocean_model-intz_diffu_2d ", reshape(100.0 * sum(du, dim=3), [ie-is+1,je-js+1,1]))
  call check_stats(error, lines, n, "ocean_model-intz_diffv_2d ", reshape(100.0 * sum(dv, dim=3), [ie-is+1,je-js+1,1]))
  call check_stats(error, lines, n, "ocean_model-hf_diffu_2d ", reshape(0.2 * sum(du, dim=3), [ie-is+1,je-js+1,1]))
  call check_stats(error, lines, n, "ocean_model-hf_diffv_2d ", reshape(0.2 * sum(dv, dim=3), [ie-is+1,je-js+1,1]))

  call read_stats(error, lines, n, "ocean_model-visc_limit_h_flag ", flag_mean, flag_min, flag_max)
  call check(error, (flag_min == 0.0) .and. (flag_max == 1.0), .true., &
             more="the kill switch is set at some h points and not at others")
  call read_stats(error, lines, n, "ocean_model-BS_coeff_h ", bs_mean, bs_min, bs_max)
  call check_real(error, bs_min, ku_ebt, thr=1.0e-12*abs(ku_ebt), &
                  more="the backscatter coefficient is the MEKE viscosity where the kill switch is not set")
  call check_real(error, bs_max, 0.0, thr=0.0, more="the backscatter coefficient is zero where the kill switch is set")
  call check_real(error, bs_mean, ku_ebt * (1.0 - flag_mean), thr=1.0e-12*abs(ku_ebt), &
                  more="the backscatter coefficient is zero just where the kill switch is set")
  call read_stats(error, lines, n, "ocean_model-visc_limit_q_flag ", flag_mean, flag_min, flag_max)
  call check(error, (flag_min == 0.0) .and. (flag_max == 1.0), .true., &
             more="the kill switch is set at some q points and not at others")
  call read_stats(error, lines, n, "ocean_model-Khh ", bs_mean, bs_min, bs_max)
  call check_real(error, bs_min, 1.0e3, thr=1.0e-12*1.0e3, more="the smallest Laplacian viscosity is KH")
  call check_real(error, bs_max, 1.0e3, thr=1.0e-12*1.0e3, more="the largest Laplacian viscosity is KH")
  call hv_finish(fx, st)
end subroutine test_chksum_diags

!> Read the mean, minimum and maximum of a diagnostic that is written once in the file of checksums
subroutine read_stats(error, lines, n, key, mean, vmin, vmax)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=200), intent(in)  :: lines(:) !< The lines of the file of checksums
  integer,            intent(in)  :: n        !< The number of lines
  character(len=*),   intent(in)  :: key      !< The module and name of the diagnostic, followed by a space
  real,               intent(out) :: mean     !< The mean in the file [a]
  real,               intent(out) :: vmin     !< The minimum in the file [a]
  real,               intent(out) :: vmax     !< The maximum in the file [a]
  integer :: m, ip, n_found, ios

  n_found = 0 ; mean = 0.0 ; vmin = 0.0 ; vmax = 0.0
  do m=1,n
    if (index(lines(m), key) == 0) cycle
    ip = index(lines(m), "mean=")
    if (ip == 0) cycle
    n_found = n_found + 1
    read(lines(m)(ip+5:), *, iostat=ios) mean
    ip = index(lines(m), "min=") ; if (ip > 0) read(lines(m)(ip+4:), *, iostat=ios) vmin
    ip = index(lines(m), "max=") ; if (ip > 0) read(lines(m)(ip+4:), *, iostat=ios) vmax
  enddo
  call check(error, n_found, 1, more=trim(key)//" is written once")
end subroutine read_stats

!> Check that a diagnostic is written once, with the mean, minimum and maximum of the expected values.  The
!! tolerance is relative to the largest of the expected values.
subroutine check_stats(error, lines, n, key, vals)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=200), intent(in) :: lines(:) !< The lines of the file of checksums
  integer,            intent(in) :: n        !< The number of lines
  character(len=*),   intent(in) :: key      !< The module and name of the diagnostic, followed by a space
  real,               intent(in) :: vals(:,:,:) !< The expected values in the region of the statistics [a]
  real :: mean, vmin, vmax ! The statistics in the file [a]
  real :: tol ! The tolerance [a]

  call read_stats(error, lines, n, key, mean, vmin, vmax)
  tol = 1.0e-12 * maxval(abs(vals))
  call check(error, tol > 0.0, .true., more="the expected values of "//trim(key)//" are not all zero")
  call check_real(error, mean, sum(vals) / real(size(vals)), thr=tol, more="mean of "//trim(key))
  call check_real(error, vmin, minval(vals), thr=tol, more="minimum of "//trim(key))
  call check_real(error, vmax, maxval(vals), thr=tol, more="maximum of "//trim(key))
end subroutine check_stats

end module MOM_hor_visc_diags_tests
