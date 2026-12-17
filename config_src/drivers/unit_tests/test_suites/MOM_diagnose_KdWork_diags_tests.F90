! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the work done by diapycnal diffusivities.
!!
!! FMS stops a program that registers a requested diagnostic twice, and the posted values are read back from the
!! file that is written when the diagnostics manager is closed, so each driver runs a single test.  The drivers of
!! test_kdwork_diags (with and without dimensional rescaling) request every diagnostic that KdWork_init registers,
!! and that test reads back the fluxes at the interfaces and the layer, column and global integrals of every
!! process, and so checks the sums over the layers, columns and globe that KdWork_Diagnostics does and their unit
!! conversions.  (The per-layer formula of diagnoseKdWork is also checked in MOM_diagnose_KdWork_tests.)  The driver
!! of test_kdwork_plain requests only the fluxes at the interfaces, and that of test_kdwork_subset requests a few
!! of the integrals of a few processes, so that only some of the diffusivities are allocated and only some of the
!! sums are done.  None of these drivers requests a layer, column or global integral of the total fluxes without
!! the others, as KdWork_Diagnostics then adds sums that are not set (#228, MOM_diagnose_KdWork.F90 lines 182, 184).
!!
!! In every test the stratification of salt is 2e-5 s-2 and of temperature is -1e-5 s-2, the diffusivity is
!! 1e-4 m2 s-1 for salt and 3e-4 m2 s-1 for temperature, the 5 layers are 20 m thick, and the 14 processes have
!! the diffusivities 1e-5 m2 s-1 times the number from 1 to 14, in the order of the structure.  The fluxes at the
!! interior interfaces are then -2e-9 m2 s-3 for salt and +3e-9 m2 s-3 for temperature, and so 1e-9 m2 s-3 for
!! the total.  For a process with a diffusivity K that applies to both, the flux is -(2e-5 - 1e-5) K = -1e-5 K, for
!! the double diffusion of heat (only of the temperature) it is 1e-5 K, and for that of salt it is -2e-5 K.  All of
!! the diagnostics are multiplied by the reference density, so the fluxes are in W m-3, their layer and column
!! integrals in W m-2 and their global integrals in W.
module MOM_diagnose_KdWork_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : read_var
use MOM_time_manager, only : time_type, set_time
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use MOM_diagnose_KdWork, only : vbf_CS, KdWork_Diagnostics, Allocate_VBF_CS, Deallocate_VBF_CS, KdWork_init, KdWork_end
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real_array, fail
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_plain_tests, collect_subset_tests, requested_diagnostics

!> The names of the processes in the diagnostics, in the order of their diffusivities in vbf_CS
character(len=*), parameter :: process(14) = [ character(len=10) :: 'BBL', 'ePBL', 'KS', 'bkgnd', 'ddiff_heat', &
    'ddiff_salt', 'leak', 'quad', 'itidal', 'Froude', 'slope', 'lowmode', 'Niku', 'itides' ]
!> The parts of the names of the diagnostics of the total, salt and temperature fluxes
character(len=*), parameter :: total_part(3) = [ character(len=5) :: '', 'salt_', 'temp_' ]
!> The total, salt and temperature fluxes at the interior interfaces [m2 s-3]
real, parameter :: total_flux(3) = [ 1.0e-9, -2.0e-9, 3.0e-9 ]
!> The area of the domain of the fixture, 400 km by 300 km, all of which is ocean [m2]
real, parameter :: domain_area = 400.0e3 * 300.0e3
!> The added note for the checks of the diagnostics at the interfaces that issue #105 makes fail
character(len=*), parameter :: issue_105 = " (issue #105: MOM_diagnose_KdWork.F90 line 681 posts the flux of " // &
    "Kd_Niku with id_Bdif_lowmode instead of id_Bdif_Niku)"

contains

!> Collect the test of the diagnostics of the work done by diffusivities
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("KdWork diagnostics", test_kdwork_diags) ]
end subroutine collect_tests

!> The diagnostics that the drivers of test_kdwork_diags request: every diagnostic that KdWork_init registers
function requested_diagnostics() result(fields)
  character(len=60) :: fields(68) !< The diagnostics, as module:field
  integer :: m, n ! Indices of the total fluxes and of the processes

  do m=1,3
    fields(4*m-3) = 'ocean_model:Bflx_'//trim(total_part(m))//'dia_diff'
    fields(4*m-2) = 'ocean_model:Bflx_'//trim(total_part(m))//'dia_diff_dz'
    fields(4*m-1) = 'ocean_model:Bflx_'//trim(total_part(m))//'dia_diff_idz'
    fields(4*m) = 'ocean_model:Bflx_'//trim(total_part(m))//'dia_diff_idV'
  enddo
  do n=1,14
    fields(12+4*n-3) = 'ocean_model:Bflx_dia_diff_'//trim(process(n))
    fields(12+4*n-2) = 'ocean_model:Bflx_dia_diff_dz_'//trim(process(n))
    fields(12+4*n-1) = 'ocean_model:Bflx_dia_diff_idz_'//trim(process(n))
    fields(12+4*n) = 'ocean_model:Bflx_dia_diff_idV_'//trim(process(n))
  enddo
end function requested_diagnostics

!> The buoyancy flux at the interior interfaces due to process n [m2 s-3]
real function process_flux(n)
  integer, intent(in) :: n !< The index of the process in the list of processes

  process_flux = -1.0e-5 * (n * 1.0e-5) ! The diffusivity times minus the total stratification
  if (process(n) == 'ddiff_heat') process_flux = 1.0e-5 * (n * 1.0e-5) ! Only the temperature
  if (process(n) == 'ddiff_salt') process_flux = -2.0e-5 * (n * 1.0e-5) ! Only the salt
end function process_flux

!> Register every diagnostic, allocate every diffusivity, post the diagnostics, read back the fluxes at the
!! interfaces and their layer, column and global integrals, and release everything.  For a process with the flux F
!! at the 4 interior interfaces (and none at the top and bottom), the layer integrals of half of the fluxes at the
!! interfaces above and below are 10 F, 20 F, 20 F, 20 F and 10 F m, the column integral is 80 F m and the global
!! integral is 80 F m times the area of the domain, all times the reference density.
subroutine test_kdwork_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(vbf_CS), pointer :: V => NULL() ! The buoyancy flux diagnostic structure
  type(time_type) :: t_post ! The time of the post
  real, allocatable :: N2s(:,:,:), N2t(:,:,:) ! Stratification at the interfaces [T-2 ~> s-2]
  real, allocatable :: Kds(:,:,:), Kdt(:,:,:) ! Diffusivities at the interfaces [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real, allocatable :: dz(:,:,:) ! Layer thicknesses [Z ~> m]
  character(len=:), allocatable :: note ! An addition to the failure messages
  logical :: used ! True if any of the diagnostics are on
  integer :: ncid, ierr, m, n

  call test_fixture_init(fx, "kdwork_diags")
  call KdWork_init(fx%Time, fx%G, fx%GV, fx%US, .true., fx%diag, V, used)
  call check(error, used, .true., more="the diagnostics are used with an equation of state")
  call check(error, V%do_bflx_salt .and. V%do_bflx_temp .and. V%do_bflx_salt_dz .and. V%do_bflx_temp_dz, .true., &
             more="all calculations are flagged when all diagnostics are requested")
  call check(error, all([V%id_Bdif, V%id_Bdif_dz, V%id_Bdif_idz, V%id_Bdif_idV, V%id_Bdif_salt, V%id_Bdif_salt_dz, &
                         V%id_Bdif_salt_idz, V%id_Bdif_salt_idV, V%id_Bdif_temp, V%id_Bdif_temp_dz, &
                         V%id_Bdif_temp_idz, V%id_Bdif_temp_idV] > 0), .true., more="total flux diagnostics registered")
  call check(error, all([V%id_Bdif_BBL, V%id_Bdif_dz_BBL, V%id_Bdif_idz_BBL, V%id_Bdif_idV_BBL, V%id_Bdif_ePBL, &
                         V%id_Bdif_dz_ePBL, V%id_Bdif_idz_ePBL, V%id_Bdif_idV_ePBL, V%id_Bdif_KS, V%id_Bdif_dz_KS, &
                         V%id_Bdif_idz_KS, V%id_Bdif_idV_KS, V%id_Bdif_bkgnd, V%id_Bdif_dz_bkgnd, &
                         V%id_Bdif_idz_bkgnd, V%id_Bdif_idV_bkgnd] > 0), .true., more="BBL, ePBL, KS, bkgnd registered")
  call check(error, all([V%id_Bdif_ddiff_temp, V%id_Bdif_dz_ddiff_temp, V%id_Bdif_idz_ddiff_temp, &
                         V%id_Bdif_idV_ddiff_temp, V%id_Bdif_ddiff_salt, V%id_Bdif_dz_ddiff_salt, &
                         V%id_Bdif_idz_ddiff_salt, V%id_Bdif_idV_ddiff_salt, V%id_Bdif_leak, V%id_Bdif_dz_leak, &
                         V%id_Bdif_idz_leak, V%id_Bdif_idV_leak, V%id_Bdif_quad, V%id_Bdif_dz_quad, &
                         V%id_Bdif_idz_quad, V%id_Bdif_idV_quad] > 0), .true., more="ddiff, leak, quad registered")
  call check(error, all([V%id_Bdif_itidal, V%id_Bdif_dz_itidal, V%id_Bdif_idz_itidal, V%id_Bdif_idV_itidal, &
                         V%id_Bdif_Froude, V%id_Bdif_dz_Froude, V%id_Bdif_idz_Froude, V%id_Bdif_idV_Froude, &
                         V%id_Bdif_slope, V%id_Bdif_dz_slope, V%id_Bdif_idz_slope, V%id_Bdif_idV_slope, &
                         V%id_Bdif_lowmode, V%id_Bdif_dz_lowmode, V%id_Bdif_idz_lowmode, V%id_Bdif_idV_lowmode, &
                         V%id_Bdif_Niku, V%id_Bdif_dz_Niku, V%id_Bdif_idz_Niku, V%id_Bdif_idV_Niku, &
                         V%id_Bdif_itides, V%id_Bdif_dz_itides, V%id_Bdif_idz_itides, V%id_Bdif_idV_itides] > 0), &
             .true., more="itidal, Froude, slope, lowmode, Niku, itides registered")

  call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check(error, associated(V%Kd_BBL) .and. associated(V%Kd_ePBL) .and. associated(V%Kd_KS) .and. &
             associated(V%Kd_bkgnd) .and. associated(V%Kd_ddiff_T) .and. associated(V%Kd_ddiff_S) .and. &
             associated(V%Kd_leak), .true., more="the first seven diffusivities are allocated")
  call check(error, associated(V%Kd_quad) .and. associated(V%Kd_itidal) .and. associated(V%Kd_Froude) .and. &
             associated(V%Kd_slope) .and. associated(V%Kd_lowmode) .and. associated(V%Kd_Niku) .and. &
             associated(V%Kd_itides), .true., more="the last seven diffusivities are allocated")
  call check_domain(error, fx)

  call set_inputs(fx, V, N2s, N2t, Kds, Kdt, dz)
  t_post = set_time(172800) ! The end of the first output interval
  call enable_averaging(1800.0*fx%US%s_to_T, t_post, fx%diag)
  call KdWork_Diagnostics(fx%G, fx%GV, fx%US, fx%diag, V, Kds, Kdt, N2s, N2t, dz)
  call disable_averaging(fx%diag)
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    do m=1,3
      call check_interfaces(error, ncid, fx, 'Bflx_'//trim(total_part(m))//'dia_diff', total_flux(m))
      call check_layers(error, ncid, fx, 'Bflx_'//trim(total_part(m))//'dia_diff_dz', total_flux(m))
      call check_column(error, ncid, fx, 'Bflx_'//trim(total_part(m))//'dia_diff_idz', total_flux(m))
      call check_global(error, ncid, fx, 'Bflx_'//trim(total_part(m))//'dia_diff_idV', total_flux(m))
    enddo
    do n=1,14
      note = ""
      if ((process(n) == 'lowmode') .or. (process(n) == 'Niku')) note = issue_105
      call check_interfaces(error, ncid, fx, 'Bflx_dia_diff_'//trim(process(n)), process_flux(n), note)
      call check_layers(error, ncid, fx, 'Bflx_dia_diff_dz_'//trim(process(n)), process_flux(n))
      call check_column(error, ncid, fx, 'Bflx_dia_diff_idz_'//trim(process(n)), process_flux(n))
      call check_global(error, ncid, fx, 'Bflx_dia_diff_idV_'//trim(process(n)), process_flux(n))
    enddo
    ierr = nf90_close(ncid)
  endif

  deallocate(N2s, N2t, Kds, Kdt, dz)
  call Deallocate_VBF_CS(V)
  call check(error, associated(V%Kd_BBL) .or. associated(V%Kd_itides), .false., more="the diffusivities are released")
  call KdWork_end(V)
  call test_fixture_end(fx)
end subroutine test_kdwork_diags

!> Collect the test of the diagnostics of the buoyancy fluxes at interfaces only, which has to run in a program of
!! its own, as the diagnostics manager is closed to write the file that is read.
subroutine collect_plain_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("KdWork diagnostics at interfaces", test_kdwork_plain) ]
end subroutine collect_plain_tests

!> The buoyancy flux at an interface, when only the diagnostics at the interfaces are requested (and not the layer
!! integrals), is minus the buoyancy frequency squared times the diffusivity, and is zero at the top and bottom
!! interfaces.  The fluxes are read from the file, and are scaled by the reference density (the units are W m-3).
subroutine test_kdwork_plain(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(vbf_CS), pointer :: V => NULL() ! The buoyancy flux diagnostic structure
  type(time_type) :: t_post ! The time of the post
  real, allocatable :: N2s(:,:,:), N2t(:,:,:) ! Stratification at the interfaces [T-2 ~> s-2]
  real, allocatable :: Kds(:,:,:), Kdt(:,:,:) ! Diffusivities at the interfaces [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real, allocatable :: dz(:,:,:) ! Layer thicknesses [Z ~> m]
  logical :: used ! True if any of the diagnostics are on
  integer :: ncid, ierr

  call test_fixture_init(fx, "kdwork_plain")
  call KdWork_init(fx%Time, fx%G, fx%GV, fx%US, .true., fx%diag, V, used)
  call check(error, used, .true., more="the diagnostics are used")
  call check(error, V%do_bflx_salt .and. V%do_bflx_temp, .true., more="the fluxes of salt and temperature are needed")
  call check(error, V%do_bflx_salt_dz .or. V%do_bflx_temp_dz, .false., more="the layer integrals are not needed")
  call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_domain(error, fx)
  call set_inputs(fx, V, N2s, N2t, Kds, Kdt, dz)
  t_post = set_time(172800) ! The end of the first output interval
  call enable_averaging(1800.0*fx%US%s_to_T, t_post, fx%diag)
  call KdWork_Diagnostics(fx%G, fx%GV, fx%US, fx%diag, V, Kds, Kdt, N2s, N2t, dz)
  call disable_averaging(fx%diag)
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call check_interfaces(error, ncid, fx, "Bflx_dia_diff", 1.0e-9)
    call check_interfaces(error, ncid, fx, "Bflx_salt_dia_diff", -2.0e-9)
    call check_interfaces(error, ncid, fx, "Bflx_temp_dia_diff", 3.0e-9)
    call check_interfaces(error, ncid, fx, "Bflx_dia_diff_BBL", -1.0e-5*1.0e-5)
    call check_interfaces(error, ncid, fx, "Bflx_dia_diff_ePBL", -1.0e-5*2.0e-5)
    call check_interfaces(error, ncid, fx, "Bflx_dia_diff_KS", -1.0e-5*3.0e-5)
    call check_interfaces(error, ncid, fx, "Bflx_dia_diff_bkgnd", -1.0e-5*4.0e-5)
    call check_interfaces(error, ncid, fx, "Bflx_dia_diff_ddiff_heat", 1.0e-5*5.0e-5)
    call check_interfaces(error, ncid, fx, "Bflx_dia_diff_ddiff_salt", -2.0e-5*6.0e-5)
    call check_interfaces(error, ncid, fx, "Bflx_dia_diff_leak", -1.0e-5*7.0e-5)
    call check_interfaces(error, ncid, fx, "Bflx_dia_diff_quad", -1.0e-5*8.0e-5)
    call check_interfaces(error, ncid, fx, "Bflx_dia_diff_itidal", -1.0e-5*9.0e-5)
    call check_interfaces(error, ncid, fx, "Bflx_dia_diff_Froude", -1.0e-5*10.0e-5)
    call check_interfaces(error, ncid, fx, "Bflx_dia_diff_slope", -1.0e-5*11.0e-5)
    ! These two fail until issue #105 is fixed: MOM_diagnose_KdWork.F90 line 681 posts the flux of Kd_Niku with
    ! id_Bdif_lowmode, so the lowmode diagnostic has the Niku flux and the Niku diagnostic is never posted.
    call check_interfaces(error, ncid, fx, "Bflx_dia_diff_lowmode", -1.0e-5*12.0e-5, issue_105)
    call check_interfaces(error, ncid, fx, "Bflx_dia_diff_Niku", -1.0e-5*13.0e-5, issue_105)
    call check_interfaces(error, ncid, fx, "Bflx_dia_diff_itides", -1.0e-5*14.0e-5)
    ierr = nf90_close(ncid)
  endif
  deallocate(N2s, N2t, Kds, Kdt, dz)
  call Deallocate_VBF_CS(V)
  call KdWork_end(V)
  call test_fixture_end(fx)
end subroutine test_kdwork_plain

!> Collect the test of a few of the diagnostics, which has to run in a program of its own, as the diagnostics
!! manager is closed to write the file that is read.
subroutine collect_subset_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("KdWork diagnostics of a few processes", test_kdwork_subset) ]
end subroutine collect_subset_tests

!> With the total fluxes requested only at the interfaces, and of the processes only the layer integral of BBL,
!! the column integral of KS, the global integral of bkgnd, the column integrals of the double diffusion of heat and
!! of salt, and the fluxes and layer integrals of itides, only the diffusivities of those processes are allocated,
!! and each of the integrals is done on its own.
subroutine test_kdwork_subset(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(vbf_CS), pointer :: V => NULL() ! The buoyancy flux diagnostic structure
  type(time_type) :: t_post ! The time of the post
  real, allocatable :: N2s(:,:,:), N2t(:,:,:) ! Stratification at the interfaces [T-2 ~> s-2]
  real, allocatable :: Kds(:,:,:), Kdt(:,:,:) ! Diffusivities at the interfaces [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real, allocatable :: dz(:,:,:) ! Layer thicknesses [Z ~> m]
  logical :: used ! True if any of the diagnostics are on
  integer :: ncid, ierr

  call test_fixture_init(fx, "kdwork_subset")
  call KdWork_init(fx%Time, fx%G, fx%GV, fx%US, .true., fx%diag, V, used)
  call check(error, used, .true., more="the diagnostics are used")
  call check(error, V%do_bflx_salt .and. V%do_bflx_temp .and. V%do_bflx_salt_dz .and. V%do_bflx_temp_dz, .true., &
             more="the fluxes and their layer integrals are needed for a few processes")
  call check(error, (V%id_Bdif_dz > 0) .or. (V%id_Bdif_idz > 0) .or. (V%id_Bdif_idV > 0), .false., &
             more="no integral of the total fluxes is registered")
  call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check(error, associated(V%Kd_BBL) .and. associated(V%Kd_KS) .and. associated(V%Kd_bkgnd) .and. &
             associated(V%Kd_ddiff_T) .and. associated(V%Kd_itides), .true., &
             more="the diffusivities of the processes with requested diagnostics are allocated")
  call check(error, associated(V%Kd_ddiff_S), .true., more="the diffusivity of the double diffusion of salt is "// &
             "allocated when only its column integral is requested (issue #69: Allocate_VBF_CS, "// &
             "MOM_diagnose_KdWork.F90 lines 787-788, tests id_Bdif_idV_ddiff_salt twice and not "// &
             "id_Bdif_idz_ddiff_salt)")
  ! KdWork_Diagnostics would use a diffusivity of these processes that is not allocated (as Kd_ddiff_S is not until
  ! issue #69 is fixed), so once the checks above have failed it is allocated here, and the rest of the test can run.
  call allocate_if_missing(V%Kd_BBL) ; call allocate_if_missing(V%Kd_KS) ; call allocate_if_missing(V%Kd_bkgnd)
  call allocate_if_missing(V%Kd_ddiff_T) ; call allocate_if_missing(V%Kd_ddiff_S)
  call allocate_if_missing(V%Kd_itides)
  call check(error, associated(V%Kd_ePBL) .or. associated(V%Kd_leak) .or. associated(V%Kd_quad) .or. &
             associated(V%Kd_itidal) .or. associated(V%Kd_Froude) .or. associated(V%Kd_slope) .or. &
             associated(V%Kd_lowmode) .or. associated(V%Kd_Niku), .false., &
             more="the diffusivities of the processes with no requested diagnostics are not allocated")
  call check_domain(error, fx)

  call set_inputs(fx, V, N2s, N2t, Kds, Kdt, dz)
  t_post = set_time(172800) ! The end of the first output interval
  call enable_averaging(1800.0*fx%US%s_to_T, t_post, fx%diag)
  call KdWork_Diagnostics(fx%G, fx%GV, fx%US, fx%diag, V, Kds, Kdt, N2s, N2t, dz)
  call disable_averaging(fx%diag)
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call check_interfaces(error, ncid, fx, "Bflx_dia_diff", 1.0e-9)
    call check_interfaces(error, ncid, fx, "Bflx_salt_dia_diff", -2.0e-9)
    call check_interfaces(error, ncid, fx, "Bflx_temp_dia_diff", 3.0e-9)
    call check_layers(error, ncid, fx, "Bflx_dia_diff_dz_BBL", -1.0e-5*1.0e-5)
    call check_column(error, ncid, fx, "Bflx_dia_diff_idz_KS", -1.0e-5*3.0e-5)
    call check_global(error, ncid, fx, "Bflx_dia_diff_idV_bkgnd", -1.0e-5*4.0e-5)
    call check_column(error, ncid, fx, "Bflx_dia_diff_idz_ddiff_heat", 1.0e-5*5.0e-5)
    call check_column(error, ncid, fx, "Bflx_dia_diff_idz_ddiff_salt", -2.0e-5*6.0e-5)
    call check_interfaces(error, ncid, fx, "Bflx_dia_diff_itides", -1.0e-5*14.0e-5)
    call check_layers(error, ncid, fx, "Bflx_dia_diff_dz_itides", -1.0e-5*14.0e-5)
    ierr = nf90_close(ncid)
  endif
  deallocate(N2s, N2t, Kds, Kdt, dz)
  call Deallocate_VBF_CS(V)
  call KdWork_end(V)
  call test_fixture_end(fx)

contains

  !> Allocate a diffusivity at the interfaces if it is not allocated
  subroutine allocate_if_missing(Kd)
    real, pointer, intent(inout) :: Kd(:,:,:) !< A diffusivity [H Z T-1 ~> m2 s-1 or kg m-1 s-1]

    if (.not.associated(Kd)) allocate(Kd(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke+1), source=0.0)
  end subroutine allocate_if_missing
end subroutine test_kdwork_subset

!> Check that the fixture has the 5 layers and the ocean domain of 400 km by 300 km that the expected values use
subroutine check_domain(error, fx)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type),       intent(in)    :: fx    !< The model setup
  real :: area ! The area of the ocean in the domain [m2]
  integer :: i, j

  call check(error, fx%GV%ke, 5, more="the tests have 5 layers")
  area = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    area = area + (fx%G%areaT(i,j) * fx%G%mask2dT(i,j)) * fx%US%L_to_m**2
  enddo ; enddo
  call check(error, area, domain_area, more="the ocean area of the domain in m2", thr=1.0e-12, rel=.true.)
end subroutine check_domain

!> Allocate and set the stratification, the diffusivities of salt and temperature and the layer thicknesses, and set
!! the diffusivity of every process whose diffusivity is allocated, with the values given in the module description.
subroutine set_inputs(fx, V, N2s, N2t, Kds, Kdt, dz)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(vbf_CS),            intent(inout) :: V  !< The buoyancy flux diagnostic structure
  real, allocatable,       intent(out)   :: N2s(:,:,:) !< Stratification due to salt [T-2 ~> s-2]
  real, allocatable,       intent(out)   :: N2t(:,:,:) !< Stratification due to temperature [T-2 ~> s-2]
  real, allocatable,       intent(out)   :: Kds(:,:,:) !< Diffusivity of salt [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real, allocatable,       intent(out)   :: Kdt(:,:,:) !< Diffusivity of temperature [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real, allocatable,       intent(out)   :: dz(:,:,:)  !< Layer thicknesses [Z ~> m]
  real :: Kd_unit ! A diffusivity of 1e-5 m2 s-1 [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  integer :: isd, ied, jsd, jed, nz

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  Kd_unit = 1.0e-5*fx%GV%m_to_H*fx%US%m_to_Z*fx%US%T_to_s
  allocate(N2s(isd:ied,jsd:jed,nz+1), source=2.0e-5*fx%US%T_to_s**2)
  allocate(N2t(isd:ied,jsd:jed,nz+1), source=-1.0e-5*fx%US%T_to_s**2)
  allocate(Kds(isd:ied,jsd:jed,nz+1), source=10.0*Kd_unit)
  allocate(Kdt(isd:ied,jsd:jed,nz+1), source=30.0*Kd_unit)
  allocate(dz(isd:ied,jsd:jed,nz), source=20.0*fx%US%m_to_Z)
  if (associated(V%Kd_BBL)) V%Kd_BBL(:,:,:) = 1.0 * Kd_unit
  if (associated(V%Kd_ePBL)) V%Kd_ePBL(:,:,:) = 2.0 * Kd_unit
  if (associated(V%Kd_KS)) V%Kd_KS(:,:,:) = 3.0 * Kd_unit
  if (associated(V%Kd_bkgnd)) V%Kd_bkgnd(:,:,:) = 4.0 * Kd_unit
  if (associated(V%Kd_ddiff_T)) V%Kd_ddiff_T(:,:,:) = 5.0 * Kd_unit
  if (associated(V%Kd_ddiff_S)) V%Kd_ddiff_S(:,:,:) = 6.0 * Kd_unit
  if (associated(V%Kd_leak)) V%Kd_leak(:,:,:) = 7.0 * Kd_unit
  if (associated(V%Kd_quad)) V%Kd_quad(:,:,:) = 8.0 * Kd_unit
  if (associated(V%Kd_itidal)) V%Kd_itidal(:,:,:) = 9.0 * Kd_unit
  if (associated(V%Kd_Froude)) V%Kd_Froude(:,:,:) = 10.0 * Kd_unit
  if (associated(V%Kd_slope)) V%Kd_slope(:,:,:) = 11.0 * Kd_unit
  if (associated(V%Kd_lowmode)) V%Kd_lowmode(:,:,:) = 12.0 * Kd_unit
  if (associated(V%Kd_Niku)) V%Kd_Niku(:,:,:) = 13.0 * Kd_unit
  if (associated(V%Kd_itides)) V%Kd_itides(:,:,:) = 14.0 * Kd_unit
end subroutine set_inputs

!> Check a diagnostic at the interfaces in the file: it is the flux times the reference density at the 4 interior
!! interfaces of every point, and zero at the top and bottom interfaces [W m-3].
subroutine check_interfaces(error, ncid, fx, name, flux, note)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,                    intent(in) :: ncid !< The netCDF file
  type(test_fixture_type),    intent(in) :: fx   !< The model setup
  character(len=*),           intent(in) :: name !< The name of the diagnostic
  real,                       intent(in) :: flux !< The flux at the interior interfaces [m2 s-3]
  character(len=*), optional, intent(in) :: note !< An addition to the failure message
  real, allocatable :: want(:,:,:) ! The expected values [W m-3]
  real :: rho0 ! The reference density [kg m-3]

  rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  allocate(want(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,6), source=flux*rho0)
  want(:,:,1) = 0.0 ; want(:,:,6) = 0.0
  call check_file(error, ncid, name, reshape(want, [size(want)]), 1.0e-6*abs(flux*rho0), note)
end subroutine check_interfaces

!> Check a layer integral in the file: half of the flux at the interfaces above and below times the thickness of
!! 20 m, so 10, 20, 20, 20 and 10 m times the flux at the interior interfaces, times the reference density [W m-2].
subroutine check_layers(error, ncid, fx, name, flux)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,                 intent(in) :: ncid !< The netCDF file
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  character(len=*),        intent(in) :: name !< The name of the diagnostic
  real,                    intent(in) :: flux !< The flux at the interior interfaces [m2 s-3]
  real, allocatable :: want(:,:,:) ! The expected values [W m-2]
  real :: rho0 ! The reference density [kg m-3]
  real, parameter :: thickness(5) = [ 10.0, 20.0, 20.0, 20.0, 10.0 ] ! The thicknesses with the flux [m]
  integer :: k

  rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  allocate(want(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,5))
  do k=1,5 ; want(:,:,k) = (thickness(k) * flux) * rho0 ; enddo
  call check_file(error, ncid, name, reshape(want, [size(want)]), 1.0e-6*abs(20.0*flux*rho0))
end subroutine check_layers

!> Check a column integral in the file: 80 m (the 4 interior interfaces each with 20 m of the column) times the
!! flux at the interior interfaces, times the reference density, at every point [W m-2].
subroutine check_column(error, ncid, fx, name, flux)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,                 intent(in) :: ncid !< The netCDF file
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  character(len=*),        intent(in) :: name !< The name of the diagnostic
  real,                    intent(in) :: flux !< The flux at the interior interfaces [m2 s-3]
  real, allocatable :: want(:,:) ! The expected values [W m-2]
  real :: rho0 ! The reference density [kg m-3]

  rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  allocate(want(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec), source=(80.0 * flux) * rho0)
  call check_file(error, ncid, name, reshape(want, [size(want)]), 1.0e-6*abs(80.0*flux*rho0))
end subroutine check_column

!> Check a global integral in the file: 80 m times the flux at the interior interfaces times the reference density,
!! times the area of the domain of 1.2e11 m2 [W].
subroutine check_global(error, ncid, fx, name, flux)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,                 intent(in) :: ncid !< The netCDF file
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  character(len=*),        intent(in) :: name !< The name of the diagnostic
  real,                    intent(in) :: flux !< The flux at the interior interfaces [m2 s-3]
  real :: want ! The expected value [W]

  want = (((80.0 * flux) * fx%GV%Rho0) * fx%US%R_to_kg_m3) * domain_area
  call check_file(error, ncid, name, [want], 1.0e-6*abs(want))
end subroutine check_global

!> Check that the values of a diagnostic in the file, in the order of the file, are the expected ones to within an
!! absolute tolerance.
subroutine check_file(error, ncid, name, want, tol, note)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,                    intent(in) :: ncid    !< The netCDF file
  character(len=*),           intent(in) :: name    !< The name of the diagnostic
  real,                       intent(in) :: want(:) !< The expected values [A]
  real,                       intent(in) :: tol     !< The tolerance of the values [A]
  character(len=*), optional, intent(in) :: note    !< An addition to the failure message
  real, allocatable :: values(:) ! The values from the file [A]
  integer :: n ! The number of values in the file

  call read_var(ncid, name, values, n)
  if (n < 0) then
    call fail(error, "Diagnostic "//trim(name)//" is not in the output file or could not be read")
    return
  endif
  if (present(note)) then
    call check_real_array(error, values, want, more="values of "//trim(name)//note, thr=tol)
  else
    call check_real_array(error, values, want, more="values of "//trim(name), thr=tol)
  endif
end subroutine check_file

end module MOM_diagnose_KdWork_diags_tests
