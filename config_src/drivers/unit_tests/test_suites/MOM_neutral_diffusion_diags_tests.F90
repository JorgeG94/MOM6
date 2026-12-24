! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of neutral diffusion of a tracer.
!!
!! The diagnostics of neutral diffusion are registered by the tracer registry for each tracer that uses it, and
!! posted by neutral_diffusion when their ids are positive.  The driver that runs this test requests all of them
!! for the tracer "tr".  FMS stops a program that registers a requested diagnostic twice, so the driver has a
!! single test.  The test checks that the ids are registered, that the tracer after a step of diffusion agrees with
!! the analytic change for an anomaly on flat neutral surfaces, which is that of the tests without diagnostics, and
!! that it does not depend on whether the diagnostics are requested, by turning the ids off for a second step from
!! the same state.  It then closes the diagnostics, so that FMS writes them to unit_test_diags.nc, and checks the
!! posted values, which have closed forms for this anomaly: the content tendency is the change of the tracer times
!! the thickness divided by the time step, the concentration tendency is the change of the tracer divided by the
!! time step, and the vertically summed transports are -Coef h / dt and +Coef h / dt (with Coef the diffusivity
!! times the time step) on the two faces of the anomaly in each direction, and zero elsewhere.  The vertical
!! structure of the diffusivity has its own way of summing the transports, and the transports of both drivers
!! must be the same with the uniform diffusivity and flat surfaces of this test.  A driver with dimensional
!! rescaling checks the conversions of the diagnostics.
!!
!! Only the registration of the diagnostics with diag_form = 1 is run, not the one with CMOR names, and the
!! tapering of the fluxes with diagnostics is not run.  The diagnostics id_uhEff_2d and id_vhEff_2d of the control
!! structure of neutral diffusion are never registered by the module (#153), so the blocks that post them are not
!! reachable and are not tested.
module MOM_neutral_diffusion_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : check_var, post_secs, missing
use MOM_neutral_diffusion_3d_tests, only : ndiff_case_type, case_init, case_step, case_end, set_state
use MOM_neutral_diffusion_3d_tests, only : bump_change, domain_values
use MOM_testdrive_utils, only : check, check_real_array
use MOM_time_manager, only : set_time
use MOM_tracer_registry, only : register_tracer_diagnostics
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_tests_vstruct

contains

!> Collect the test of the neutral diffusion diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("neutral diffusion diagnostics", test_diags) ]
end subroutine collect_tests

!> Collect the test of the diagnostics with a diffusivity that has a vertical structure
subroutine collect_tests_vstruct(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("neutral diffusion diagnostics with vertical structure", test_diags_vstruct) ]
end subroutine collect_tests_vstruct

!> The tracer diagnostics of neutral diffusion are registered with positive ids, and posting them does not
!! change the diffused tracer.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_diags(error, .false.)
end subroutine test_diags

!> The same test with the vertical structure of the diffusivity, which has its own way of summing the transports for
!! the two-dimensional diagnostics.
subroutine test_diags_vstruct(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_diags(error, .true.)
end subroutine test_diags_vstruct

!> Run the test of the diagnostics, with a uniform diffusivity or one with a vertical structure
subroutine run_diags(error, vstruct)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical, intent(in) :: vstruct !< If true, the diffusivity has a vertical structure
  type(ndiff_case_type), target :: nc ! The test case
  real, allocatable :: tr0(:,:,:), tr_on(:,:,:) ! The initial tracer and the tracer after a step with diagnostics [conc]
  real, allocatable :: expected(:,:,:) ! The expected tracer [conc]
  real, allocatable :: cont(:,:,:), cont_2d(:,:,:), conc(:,:,:) ! The expected content tendency [conc m s-1], its
                       ! vertical sum [conc m s-1] and the expected concentration tendency [conc s-1]
  real, allocatable :: diffx(:,:,:), diffy(:,:,:) ! The expected vertically summed transports [conc m3 s-1]
  character(len=60) :: line ! The parameter line that selects the vertical structure
  real :: dt_s   ! The time step [s]
  real :: trans  ! The magnitude of the transport on the faces of the anomaly [conc m3 s-1]
  logical :: ok ! The value returned by neutral_diffusion_init
  integer :: kb ! The layer of the anomaly
  integer :: i, j, k, i0, j0, is, ie, js, je, ncid, ierr

  kb = 2
  ! The parameter line is set in a variable first, as some compilers mishandle a typed array constructor around merge.
  line = merge('KHTR_USE_EBT_STRUCT = True ', 'KHTR_USE_EBT_STRUCT = False', vstruct)
  call case_init(nc, "ndiff_diags", 1, [line], ok)
  call check(error, allocated(nc%CS%Coef_h), vstruct, more="the diffusivity has the vertical structure that is asked")
  call check(error, ok, .true., more="neutral diffusion is used")
  nc%Reg%Tr(1)%registry_diags = .true.
  call register_tracer_diagnostics(nc%Reg, nc%h, nc%fx%Time, nc%fx%diag, nc%fx%G, nc%fx%GV, nc%fx%US, &
                                   use_ALE=.false., use_KPP=.false.)
  call check(error, nc%Reg%Tr(1)%id_dfx_2d > 0, more="tr_diffx_2d is registered")
  call check(error, nc%Reg%Tr(1)%id_dfy_2d > 0, more="tr_diffy_2d is registered")
  call check(error, nc%Reg%Tr(1)%id_dfxy_cont > 0, more="tr_dfxy_cont_tendency is registered")
  call check(error, nc%Reg%Tr(1)%id_dfxy_cont_2d > 0, more="tr_dfxy_cont_tendency_2d is registered")
  call check(error, nc%Reg%Tr(1)%id_dfxy_conc > 0, more="tr_dfxy_conc_tendency is registered")

  is = nc%fx%G%isc ; ie = nc%fx%G%iec ; js = nc%fx%G%jsc ; je = nc%fx%G%jec
  i0 = is + 1 ; j0 = js + 1
  call set_state(nc, 2, 1)
  nc%tr(i0, j0, kb) = 1.0
  tr0 = nc%tr
  expected = nc%tr + bump_change(nc, kb, [kb, kb, kb, kb])
  ! The diagnostics are posted at the end of the first output interval of the diag_table, and the averaging
  ! interval is the time step of the case.
  call enable_averaging(nc%dt, set_time(post_secs), nc%fx%diag)
  call case_step(nc)
  tr_on = nc%tr
  call check_real_array(error, domain_values(nc, tr_on), domain_values(nc, expected), thr=1.0e-12, &
                        more="tracer after diffusing an anomaly along flat surfaces, with diagnostics")

  nc%Reg%Tr(1)%id_dfx_2d = -1 ; nc%Reg%Tr(1)%id_dfy_2d = -1 ; nc%Reg%Tr(1)%id_dfxy_cont = -1
  nc%Reg%Tr(1)%id_dfxy_cont_2d = -1 ; nc%Reg%Tr(1)%id_dfxy_conc = -1
  nc%tr(:,:,:) = tr0(:,:,:)
  call case_step(nc)
  call disable_averaging(nc%fx%diag)
  call check_real_array(error, domain_values(nc, nc%tr), domain_values(nc, tr_on), thr=0.0, &
                        more="tracer is unchanged by the diagnostics")

  ! The expected values of the diagnostics, in MKS units, with the missing value at land points
  dt_s = nc%dt * nc%fx%US%T_to_s
  allocate(cont(is:ie,js:je,nc%fx%GV%ke), conc(is:ie,js:je,nc%fx%GV%ke), cont_2d(is:ie,js:je,1))
  do j=js,je ; do i=is,ie
    cont_2d(i,j,1) = 0.0
    do k=1,nc%fx%GV%ke
      cont(i,j,k) = ((tr_on(i,j,k) - tr0(i,j,k)) * (nc%h(i,j,k) * nc%fx%GV%H_to_m)) / dt_s
      conc(i,j,k) = (tr_on(i,j,k) - tr0(i,j,k)) / dt_s
      cont_2d(i,j,1) = cont_2d(i,j,1) + cont(i,j,k)
    enddo
    if (nc%fx%G%mask2dT(i,j) <= 0.0) then
      cont(i,j,:) = missing ; conc(i,j,:) = missing ; cont_2d(i,j,1) = missing
    endif
  enddo ; enddo
  ! The transports are downgradient, so away from the anomaly on its east and north faces and toward the west and
  ! south on the others.
  trans = (nc%Coef_m2 * (nc%h(i0,j0,kb) * nc%fx%GV%H_to_m)) / dt_s
  allocate(diffx(nc%fx%G%IscB:nc%fx%G%IecB,js:je,1), source=0.0)
  allocate(diffy(is:ie,nc%fx%G%JscB:nc%fx%G%JecB,1), source=0.0)
  diffx(i0-1,j0,1) = -trans ; diffx(i0,j0,1) = trans
  diffy(i0,j0-1,1) = -trans ; diffy(i0,j0,1) = trans
  do j=js,je ; do i=nc%fx%G%IscB,nc%fx%G%IecB
    if (nc%fx%G%mask2dCu(i,j) <= 0.0) diffx(i,j,1) = missing
  enddo ; enddo
  do j=nc%fx%G%JscB,nc%fx%G%JecB ; do i=is,ie
    if (nc%fx%G%mask2dCv(i,j) <= 0.0) diffy(i,j,1) = missing
  enddo ; enddo
  call check(error, abs(trans - 1.5e6) < 1.0e-6*1.5e6, &
             more="the transport on the faces of the anomaly is 1e8 m2 * 15 m / 1000 s for this case")

  ! Close the diagnostics, which writes the output, and read it back.
  call diag_mediator_end(set_time(post_secs), nc%fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call check_var(error, ncid, "tr_dfxy_cont_tendency", cont)
    call check_var(error, ncid, "tr_dfxy_cont_tendency_2d", cont_2d)
    call check_var(error, ncid, "tr_dfxy_conc_tendency", conc)
    call check_var(error, ncid, "tr_diffx_2d", diffx)
    call check_var(error, ncid, "tr_diffy_2d", diffy)
    ierr = nf90_close(ncid)
  endif
  call case_end(nc)
end subroutine run_diags

end module MOM_neutral_diffusion_diags_tests
