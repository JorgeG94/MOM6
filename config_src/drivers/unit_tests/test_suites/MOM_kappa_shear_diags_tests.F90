! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the Jackson, Hallberg and Legg (2008) shear-driven mixing parameterization.
!!
!! The driver that runs these tests requests every diagnostic that the module registers, so that the
!! registration and the posting of the diagnostics are exercised.  FMS stops a program that registers a
!! requested diagnostic twice, so each driver has a single test, and the module is initialized once.  The
!! diagnostics are registered at tracer points when VERTEX_SHEAR is false and at vertices otherwise, so there is
!! one collection of tests for each.  Averaging is enabled so that the diagnostics are sent to the diagnostic
!! manager.  With FMS the diagnostics are not written anywhere that the test reads back, so these tests check
!! that the ids are registered, that the results do not depend on whether the diagnostics are requested (by
!! turning the ids off, and turning on the debugging output, for further runs), and that they still agree with
!! the column kernel.  The columns have a massless layer, so that the interpolation of the diagnostics to the
!! interfaces of merged layers runs.
!!
!! The tests in collect_chksum_tests are run by drivers that set DIAG_AS_CHKSUM, so that every diagnostic is
!! registered without FMS and its mean, minimum and maximum over the computational domain, in MKS units, are
!! written to the file chksum_diag, which the tests read back and compare with the values from the column kernel.
module MOM_kappa_shear_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_kappa_shear, only : Kappa_shear_CS
use MOM_kappa_shear_driver_tests, only : set_up_state, set_profile, run_tracer_driver, run_vertex_driver
use MOM_kappa_shear_driver_tests, only : kernel_mapped, f2_tracer, dt_s, eos_lines
use MOM_EOS, only : EOS_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, to_string, unittest_type

implicit none ; private

public :: collect_tests, collect_vertex_tests, collect_chksum_tests

contains

!> Collect the test of the diagnostics at tracer points
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("tracer-point diagnostics", test_tracer_diags) ]
end subroutine collect_tests

!> Collect the test of the diagnostics at vertices
subroutine collect_vertex_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("vertex diagnostics", test_vertex_diags) ]
end subroutine collect_vertex_tests

!> Collect the tests of the values of the diagnostics, which need DIAG_AS_CHKSUM
subroutine collect_chksum_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("posted values of the tracer-point diagnostics", test_tracer_diags_chksum), &
            new_unittest("posted values of the vertex diagnostics", test_vertex_diags_chksum) ]
end subroutine collect_chksum_tests

!> The diagnostics of the tracer-point driver are registered and posted without changing the results.
!! Turning the ids off gives the run without diagnostics, which must be bitwise identical, and so must a run with
!! the debugging output, which fills the arrays of N2_shear_in and S2_shear_in even when their ids are off.
!! Layer 3 is massless, so that the diagnostics are interpolated to the interfaces of the merged layer.
subroutine test_tracer_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results with diagnostics [various]
  real, allocatable :: kappa0(:,:,:), tke0(:,:,:), kv0(:,:,:) ! Results without diagnostics [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:), kexp(:), texp(:) ! Profiles and expected values [various]
  logical, allocatable :: keep(:) ! True for layers with mass
  integer :: ids(6) ! The diagnostic ids of the control structure, to restore after the run without them
  integer :: i, j, nz, n

  call test_fixture_init(fx, "ks_tracer_diags", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  call check(error, CS%id_Kd_shear > 0, more="Kd_shear is registered")
  call check(error, CS%id_TKE > 0, more="TKE_shear is registered")
  call check(error, CS%id_N2_init > 0, more="N2_shear_in is registered")
  call check(error, CS%id_S2_init > 0, more="S2_shear_in is registered")
  call check(error, CS%id_N2_mean > 0, more="N2_shear_mean is registered")
  call check(error, CS%id_S2_mean > 0, more="S2_shear_mean is registered")
  call check(error, CS%id_Kd_vertex <= 0, more="Kd_shear_vertex is not registered at tracer points")
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz), kexp(nz+1), texp(nz+1), keep(nz))
  call massless_profile(fx, hk, uk, vk, Tk, Sk, keep)
  call enable_averaging(dt_s, fx%Time, fx%diag)
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)

  ids = [CS%id_Kd_shear, CS%id_TKE, CS%id_N2_init, CS%id_S2_init, CS%id_N2_mean, CS%id_S2_mean]
  do n=1,2
    CS%id_Kd_shear = -1 ; CS%id_TKE = -1 ; CS%id_N2_init = -1 ; CS%id_S2_init = -1
    CS%id_N2_mean = -1 ; CS%id_S2_mean = -1
    CS%debug = (n == 2)
    call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa0, tke0, kv0)
    CS%id_Kd_shear = ids(1) ; CS%id_TKE = ids(2) ; CS%id_N2_init = ids(3) ; CS%id_S2_init = ids(4)
    CS%id_N2_mean = ids(5) ; CS%id_S2_mean = ids(6) ; CS%debug = .false.
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real_array(error, kappa(i,j,:), kappa0(i,j,:), thr=0.0, more=trim(run_name(n))// &
                            ": diffusivity is unchanged, column "//to_string(i)//","//to_string(j))
      call check_real_array(error, tke(i,j,:), tke0(i,j,:), thr=0.0, more=trim(run_name(n))// &
                            ": TKE is unchanged, column "//to_string(i)//","//to_string(j))
      call check_real_array(error, kv(i,j,:), kv0(i,j,:), thr=0.0, more=trim(run_name(n))// &
                            ": viscosity is unchanged, column "//to_string(i)//","//to_string(j))
    enddo ; enddo
  enddo

  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call kernel_mapped(fx, CS, tv, hk, uk, vk, Tk, Sk, keep, f2_tracer(fx, i, j), 0.0, kexp, texp)
    call check_real_array(error, kappa(i,j,:), kexp, thr=1.0e-12*maxval(kexp), &
                          more="diffusivity with diagnostics matches the kernel, "//to_string(i)//","//to_string(j))
    call check_real_array(error, tke(i,j,:), texp, thr=1.0e-12*maxval(texp), &
                          more="TKE with diagnostics matches the kernel, "//to_string(i)//","//to_string(j))
  enddo ; enddo
  call disable_averaging(fx%diag)
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_tracer_diags

!> The name of the n-th run that is compared with the run with diagnostics
function run_name(n)
  integer, intent(in) :: n !< The number of the run
  character(len=40) :: run_name !< The name of the run
  run_name = "without diagnostics"
  if (n == 2) run_name = "without diagnostics, with debugging"
end function run_name

!> The name of the pass of a test of the values of the diagnostics
function pass_name(pass)
  integer, intent(in) :: pass !< The number of the pass
  character(len=40) :: pass_name !< The name of the pass
  pass_name = "columns without massless layers"
  if (pass == 2) pass_name = "columns with a massless layer"
end function pass_name

!> Set the profile of the tests, with Ri = 0.05, and with a massless layer 3 with implausible properties.
subroutine massless_profile(fx, hk, uk, vk, Tk, Sk, keep)
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  real,                    intent(out) :: hk(:) !< The layer thicknesses [H ~> m or kg m-2]
  real,                    intent(out) :: uk(:) !< The zonal velocity [L T-1 ~> m s-1]
  real,                    intent(out) :: vk(:) !< The meridional velocity [L T-1 ~> m s-1]
  real,                    intent(out) :: Tk(:) !< The temperature [C ~> degC]
  real,                    intent(out) :: Sk(:) !< The salinity [S ~> ppt]
  logical,                 intent(out) :: keep(:) !< True for the layers with mass

  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  keep(:) = .true. ; keep(3) = .false.
  hk(3) = 0.0 ; uk(3) = 7.0 * fx%US%m_s_to_L_T ; Tk(3) = 50.0 * fx%US%degC_to_C
end subroutine massless_profile

!> The diagnostics of the vertex driver, including the vertex diffusivity, are registered and posted without
!! changing the results, also with the debugging output.  Layer 3 is massless.
subroutine test_vertex_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results with diagnostics [various]
  real, allocatable :: kappa0(:,:,:), tke0(:,:,:), kv0(:,:,:) ! Results without diagnostics [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:), kexp(:), texp(:) ! Profiles and expected values [various]
  logical, allocatable :: keep(:) ! True for layers with mass
  integer :: ids(7) ! The diagnostic ids of the control structure, to restore after the run without them
  integer :: nz, i, j, I0, J0, n

  call test_fixture_init(fx, "ks_vertex_diags", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                 'VERTEX_SHEAR = True']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  call check(error, CS%KS_at_vertex, .true., more="vertex shear is on")
  call check(error, CS%id_Kd_shear > 0, more="Kd_shear is registered")
  call check(error, CS%id_Kd_vertex > 0, more="Kd_shear_vertex is registered")
  call check(error, CS%id_TKE > 0, more="TKE_shear is registered")
  call check(error, CS%id_N2_init > 0, more="N2_shear_in is registered")
  call check(error, CS%id_S2_init > 0, more="S2_shear_in is registered")
  call check(error, CS%id_N2_mean > 0, more="N2_shear_mean is registered")
  call check(error, CS%id_S2_mean > 0, more="S2_shear_mean is registered")
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz), kexp(nz+1), texp(nz+1), keep(nz))
  call massless_profile(fx, hk, uk, vk, Tk, Sk, keep)
  call enable_averaging(dt_s, fx%Time, fx%diag)
  call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)

  ids = [CS%id_Kd_shear, CS%id_TKE, CS%id_N2_init, CS%id_S2_init, CS%id_N2_mean, CS%id_S2_mean, CS%id_Kd_vertex]
  do n=1,2
    CS%id_Kd_shear = -1 ; CS%id_TKE = -1 ; CS%id_N2_init = -1 ; CS%id_S2_init = -1
    CS%id_N2_mean = -1 ; CS%id_S2_mean = -1 ; CS%id_Kd_vertex = -1
    CS%debug = (n == 2)
    call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa0, tke0, kv0)
    CS%id_Kd_shear = ids(1) ; CS%id_TKE = ids(2) ; CS%id_N2_init = ids(3) ; CS%id_S2_init = ids(4)
    CS%id_N2_mean = ids(5) ; CS%id_S2_mean = ids(6) ; CS%id_Kd_vertex = ids(7) ; CS%debug = .false.
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real_array(error, kappa(i,j,:), kappa0(i,j,:), thr=0.0, more=trim(run_name(n))// &
                            ": tracer-point diffusivity is unchanged, "//to_string(i)//","//to_string(j))
    enddo ; enddo
    ! The domain is reentrant in x, so the vertices at I = iec are ocean vertices too.
    do J0=fx%G%jsc,fx%G%jec-1 ; do I0=fx%G%isc,fx%G%iec
      call check_real_array(error, tke(I0,J0,:), tke0(I0,J0,:), thr=0.0, more=trim(run_name(n))// &
                            ": vertex TKE is unchanged, "//to_string(I0)//","//to_string(J0))
      call check_real_array(error, kv(I0,J0,:), kv0(I0,J0,:), thr=0.0, more=trim(run_name(n))// &
                            ": vertex viscosity is unchanged, "//to_string(I0)//","//to_string(J0))
    enddo ; enddo
  enddo
  do J0=fx%G%jsc,fx%G%jec-1 ; do I0=fx%G%isc,fx%G%iec
    call kernel_mapped(fx, CS, tv, hk, uk, vk, Tk, Sk, keep, fx%G%Coriolis2Bu(I0,J0), 0.0, kexp, texp)
    call check_real_array(error, kv(I0,J0,:), kexp, thr=1.0e-12*maxval(kexp), &
                          more="vertex viscosity with diagnostics matches kernel, "//to_string(I0)//","//to_string(J0))
    call check_real_array(error, tke(I0,J0,:), texp, thr=1.0e-12*maxval(texp), &
                          more="vertex TKE with diagnostics matches kernel, "//to_string(I0)//","//to_string(J0))
  enddo ; enddo
  call disable_averaging(fx%diag)
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_vertex_diags

!> Close the file of checksums, so that all that has been written to it can be read, read its lines, and open it
!! again to append to it, with a positive unit number, as the diagnostic mediator does, so that the later tests of
!! the program, which share the diagnostic mediator, can post their diagnostics.
subroutine read_chksum_file(error, fx, lines, n)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  character(len=200), allocatable, intent(out) :: lines(:) !< The lines of the file
  integer, intent(out) :: n !< The number of lines that were read
  integer :: unit, ios
  logical :: opened ! True if a unit number is in use

  if (fx%diag%chksum_iounit > 0) close(fx%diag%chksum_iounit)
  fx%diag%chksum_iounit = -3
  allocate(lines(4000)) ; n = 0
  open(newunit=unit, file="chksum_diag", status='old', action='read', iostat=ios)
  call check(error, ios, 0, more="the file of checksums can be opened")
  if (ios /= 0) return
  do
    if (n == size(lines)) exit
    read(unit, '(a)', iostat=ios) lines(n+1)
    if (ios /= 0) exit
    n = n + 1
  enddo
  close(unit)
  do unit=512,42,-1
    inquire(unit, opened=opened)
    if (.not.opened) exit
  enddo
  if (opened) return
  open(unit, file="chksum_diag", access='SEQUENTIAL', form='FORMATTED', action='WRITE', status='OLD', &
       position='APPEND', iostat=ios)
  if (ios == 0) fx%diag%chksum_iounit = unit
end subroutine read_chksum_file

!> Check the mean, minimum and maximum of the last post of a diagnostic in the file of checksums against those of
!! the expected values.  The posts of earlier tests in the same program come before it in the file.
subroutine check_posted(error, lines, key, expected, what)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  character(len=*), intent(in) :: lines(:) !< The lines of the file
  character(len=*), intent(in) :: key      !< The module and name of the diagnostic, followed by a space
  real,             intent(in) :: expected(:) !< The expected values at the points of the checksum [a]
  character(len=*), intent(in) :: what     !< A description of the diagnostic for the messages
  real :: stats(3) ! The mean, minimum and maximum of the post [a]
  real :: tol      ! The tolerance of the comparisons [a]
  integer :: m, ip, ios, last

  last = 0
  do m=1,size(lines)
    if ((index(lines(m), key) > 0) .and. (index(lines(m), "mean=") > 0)) last = m
  enddo
  call check(error, last > 0, .true., more=what//" is posted")
  if (last == 0) return
  ip = index(lines(last), "mean=")
  read(lines(last)(ip+5:), *, iostat=ios) stats(1)
  ip = index(lines(last), "min=")
  if ((ios == 0) .and. (ip > 0)) read(lines(last)(ip+4:), *, iostat=ios) stats(2)
  ip = index(lines(last), "max=")
  if ((ios == 0) .and. (ip > 0)) read(lines(last)(ip+4:), *, iostat=ios) stats(3)
  call check(error, ios, 0, more="the statistics of "//what//" can be read")
  if (ios /= 0) return
  tol = 1.0e-10 * maxval(abs(expected))
  call check_real(error, stats(1), sum(expected) / real(size(expected)), thr=tol, more="the mean of "//what)
  call check_real(error, stats(2), minval(expected), thr=tol, more="the minimum of "//what)
  call check_real(error, stats(3), maxval(expected), thr=tol, more="the maximum of "//what)
end subroutine check_posted

!> The posted diagnostics of the tracer-point driver have the values of the column kernel, in MKS units: the
!! diffusivity, the TKE, and the initial and time-averaged N2 and S2.  This is checked first for columns without
!! massless layers, and then for columns with a massless layer, for which the values of the kernel on the layers
!! with mass are mapped to the interfaces of the full columns.  The columns mix at all interfaces, so the time
!! averages of N2 and S2 are not affected by #285.
subroutine test_tracer_diags_chksum(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles [various]
  real, allocatable :: ek(:,:,:), et(:,:,:), en2i(:,:,:), es2i(:,:,:), en2m(:,:,:), es2m(:,:,:) ! Expected [various]
  character(len=200), allocatable :: lines(:) ! The lines of the file of checksums
  logical, allocatable :: keep(:) ! True for layers with mass
  integer :: nz, i, j, is, ie, js, je, n, pass

  call test_fixture_init(fx, "ks_tracer_diags_chksum", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  call check(error, (CS%id_Kd_shear > 0) .and. (CS%id_TKE > 0) .and. (CS%id_N2_init > 0) .and. &
             (CS%id_S2_init > 0) .and. (CS%id_N2_mean > 0) .and. (CS%id_S2_mean > 0), .true., &
             more="every diagnostic is registered with DIAG_AS_CHKSUM")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz), keep(nz))
  allocate(ek(is:ie,js:je,nz+1), et(is:ie,js:je,nz+1), en2i(is:ie,js:je,nz+1), es2i(is:ie,js:je,nz+1), &
           en2m(is:ie,js:je,nz+1), es2m(is:ie,js:je,nz+1))
  do pass=1,2
    call massless_profile(fx, hk, uk, vk, Tk, Sk, keep)
    if (pass == 1) then
      call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk) ; keep(:) = .true.
    endif
    call enable_averaging(dt_s, fx%Time, fx%diag)
    call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
    call disable_averaging(fx%diag)
    call read_chksum_file(error, fx, lines, n)
    do j=js,je ; do i=is,ie
      call kernel_mapped(fx, CS, tv, hk, uk, vk, Tk, Sk, keep, f2_tracer(fx, i, j), 0.0, ek(i,j,:), et(i,j,:), &
                         en2i(i,j,:), es2i(i,j,:), en2m(i,j,:), es2m(i,j,:))
    enddo ; enddo
    call check(error, minval(ek(:,:,2:nz)) > 0.0, .true., more=trim(pass_name(pass))// &
               ": the columns mix at every interior interface")
    call check_posted(error, lines(1:n), "ocean_model-Kd_shear ", reshape(ek, [size(ek)]), &
                      trim(pass_name(pass))//": Kd_shear")
    call check_posted(error, lines(1:n), "ocean_model-TKE_shear ", reshape(et, [size(et)]), &
                      trim(pass_name(pass))//": TKE_shear")
    call check_posted(error, lines(1:n), "ocean_model-N2_shear_in ", reshape(en2i, [size(en2i)]), &
                      trim(pass_name(pass))//": N2_shear_in")
    call check_posted(error, lines(1:n), "ocean_model-S2_shear_in ", reshape(es2i, [size(es2i)]), &
                      trim(pass_name(pass))//": S2_shear_in")
    call check_posted(error, lines(1:n), "ocean_model-N2_shear_mean ", reshape(en2m, [size(en2m)]), &
                      trim(pass_name(pass))//": N2_shear_mean")
    call check_posted(error, lines(1:n), "ocean_model-S2_shear_mean ", reshape(es2m, [size(es2m)]), &
                      trim(pass_name(pass))//": S2_shear_mean")
  enddo
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_tracer_diags_chksum

!> The posted diagnostics of the vertex driver have the values of the column kernel at the vertices of the
!! computational domain (whose columns are all the uniform column, with the Coriolis parameter of the vertex), and
!! the diffusivity at tracer points is the mean of the four vertex values.  This is checked for columns without and
!! with a massless layer.  The turbulent Prandtl number is set to 2, so that the diffusivity at vertices differs
!! from the viscosity.
subroutine test_vertex_diags_chksum(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles [various]
  real, allocatable :: kvx(:,:,:), et(:,:,:), en2i(:,:,:), es2i(:,:,:), en2m(:,:,:), es2m(:,:,:) ! Expected [various]
  real, allocatable :: ek(:,:,:) ! The expected tracer-point diffusivity [m2 s-1]
  character(len=200), allocatable :: lines(:) ! The lines of the file of checksums
  logical, allocatable :: keep(:) ! True for layers with mass
  integer :: nz, i, j, is, ie, js, je, n, pass

  call test_fixture_init(fx, "ks_vertex_diags_chksum", ([character(len=60) :: eos_lines, &
                         'USE_JACKSON_PARAM = True', 'VERTEX_SHEAR = True']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  CS%Prandtl_turb = 2.0
  call check(error, (CS%id_Kd_shear > 0) .and. (CS%id_TKE > 0) .and. (CS%id_N2_init > 0) .and. &
             (CS%id_S2_init > 0) .and. (CS%id_N2_mean > 0) .and. (CS%id_S2_mean > 0) .and. (CS%id_Kd_vertex > 0), &
             .true., more="every diagnostic is registered with DIAG_AS_CHKSUM")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz), keep(nz))
  ! The vertex values are needed at the vertices of the checksums, (is:ie,js:je), and at those to the south and
  ! west of them for the tracer-point means.
  allocate(kvx(is-1:ie,js-1:je,nz+1), et(is-1:ie,js-1:je,nz+1), en2i(is-1:ie,js-1:je,nz+1), &
           es2i(is-1:ie,js-1:je,nz+1), en2m(is-1:ie,js-1:je,nz+1), es2m(is-1:ie,js-1:je,nz+1))
  allocate(ek(is:ie,js:je,nz+1), source=0.0)
  do pass=1,2
    call massless_profile(fx, hk, uk, vk, Tk, Sk, keep)
    if (pass == 1) then
      call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk) ; keep(:) = .true.
    endif
    call enable_averaging(dt_s, fx%Time, fx%diag)
    call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
    call disable_averaging(fx%diag)
    call read_chksum_file(error, fx, lines, n)
    ! The vertices on the walls have an open face to the north or south, so they are calculated, with masked
    ! averages of the ocean cells next to them, which are the uniform column.
    do j=js-1,je ; do i=is-1,ie
      call kernel_mapped(fx, CS, tv, hk, uk, vk, Tk, Sk, keep, fx%G%Coriolis2Bu(i,j), 0.0, kvx(i,j,:), &
                         et(i,j,:), en2i(i,j,:), es2i(i,j,:), en2m(i,j,:), es2m(i,j,:))
    enddo ; enddo
    do j=js,je ; do i=is,ie
      ek(i,j,2:nz) = 0.25 * ((kvx(i-1,j-1,2:nz) + kvx(i,j,2:nz)) + (kvx(i-1,j,2:nz) + kvx(i,j-1,2:nz)))
    enddo ; enddo
    call check(error, minval(kvx(is:ie,js:je,2:nz)) > 0.0, .true., more=trim(pass_name(pass))// &
               ": the vertex columns mix at every interface")
    call check_posted(error, lines(1:n), "ocean_model-Kd_shear ", reshape(ek, [size(ek)]), &
                      trim(pass_name(pass))//": Kd_shear")
    call check_posted(error, lines(1:n), "ocean_model-Kd_shear_vertex ", reshape(kvx(is:ie,js:je,:), &
                      [size(ek)]), trim(pass_name(pass))//": Kd_shear_vertex")
    call check_posted(error, lines(1:n), "ocean_model-TKE_shear ", reshape(et(is:ie,js:je,:), [size(ek)]), &
                      trim(pass_name(pass))//": TKE_shear at vertices")
    call check_posted(error, lines(1:n), "ocean_model-N2_shear_in ", reshape(en2i(is:ie,js:je,:), &
                      [size(ek)]), trim(pass_name(pass))//": N2_shear_in at vertices")
    call check_posted(error, lines(1:n), "ocean_model-S2_shear_in ", reshape(es2i(is:ie,js:je,:), &
                      [size(ek)]), trim(pass_name(pass))//": S2_shear_in at vertices")
    call check_posted(error, lines(1:n), "ocean_model-N2_shear_mean ", reshape(en2m(is:ie,js:je,:), &
                      [size(ek)]), trim(pass_name(pass))//": N2_shear_mean at vertices")
    call check_posted(error, lines(1:n), "ocean_model-S2_shear_mean ", reshape(es2m(is:ie,js:je,:), &
                      [size(ek)]), trim(pass_name(pass))//": S2_shear_mean at vertices")
  enddo
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_vertex_diags_chksum

end module MOM_kappa_shear_diags_tests
