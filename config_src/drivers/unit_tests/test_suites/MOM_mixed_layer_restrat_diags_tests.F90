! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the mixed-layer restratification parameterization.
!!
!! The diagnostics are requested by the drivers of these tests, so they are registered and posted by the schemes.
!! FMS stops if a requested diagnostic is registered twice, so each program initializes the parameterization once,
!! and runs it once with time averaging enabled, as the model does.  The diagnostic manager is then closed, which
!! writes the posted values to the file unit_test_diags.nc, and these are read back and compared with the values that
!! follow from the formulas of each scheme, in MKS units.  The diag_table that the test fixture writes asks for
!! instantaneous values, so the file holds the values of the last post of each diagnostic, in single precision.
!! Some drivers run with dimensional rescaling, which tests the conversion factors of the diagnostics.
!!
!! The density of the mixed layer varies in both directions, as 1025 + drho (i**2 + j**2), so that the stream
!! functions are nonzero at both the zonal and the meridional faces.  The faces on the walls to the north and south
!! are masked in the file.
!!
!! With a bulk mixed layer, mixedlayer_restrat_BML posts both restratification timescales if either is requested
!! (MOM_mixed_layer_restrat.F90, mixedlayer_restrat_BML), and post_data does not check for an id of -1, so a model
!! that requests only one of MLu_restrat_time and MLv_restrat_time stops with a segmentation fault (#274).
!! The drivers here request both, so that they can run; a driver that requests only one would crash.  The same
!! routine posts MLD_restrat, ML_buoy_restrat, udml_restrat and vdml_restrat only if uhml or vhml is also
!! requested, which the drivers do.
!!
!! mixedlayer_restrat_OM4 posts MLu_restrat_time and MLv_restrat_time from the timescale of the second
!! application, for the slowly filtered mixed layer depth, which is zero with the default
!! FOX_KEMPER_ML_RESTRAT_COEF2 = 0 (#273).  test_om4 uses equal coefficients for the two
!! applications, so that the two timescales agree, and test_om4_timescale, which fails until this is fixed, checks the
!! timescale with only the first application.
module MOM_mixed_layer_restrat_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : read_var, post_secs, missing
use MOM_mixed_layer_restrat, only : mixedlayer_restrat_CS, mu, xi
use MOM_mixed_layer_restrat_driver_tests, only : mle_state, init_restrat, set_up_state, run_restrat, mks_flux
use MOM_mixed_layer_restrat_driver_tests, only : fk_psi, fk_tau, bodner_psi, zhang_psi, layer_shape, zhang_dxi
use MOM_mixed_layer_restrat_driver_tests, only : dt_s, layer_m, coef_fk, ustar_m_s, rel_tol, base_lines
use MOM_mixed_layer_restrat_driver_tests, only : set_non_boussinesq, g_over_rho0
use MOM_restart, only : MOM_restart_CS, restart_end
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_time_manager, only : time_type, set_time
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_om4_tests, collect_bml_tests, collect_bodner_tests, collect_bodner_nonbous_tests
public :: collect_zhang_tests, collect_om4_timescale_tests

real, parameter :: posted_rtol = 1.0e-6 !< The tolerance of the values in the file, which are written in single
                                        !! precision, relative to the largest expected value of a field [nondim]
real, parameter :: B0 = -1.0e-7         !< The convective surface buoyancy flux of the Bodner tests [m2 s-3]
real, parameter :: bld_m = 60.0         !< The boundary layer depth of the Bodner tests, which differs from the 40 m
                                        !! mixed layer thickness h_MLD [m]

!> The expected values of the diagnostics of a scheme, in MKS units, on the computational domain (and the faces around
!! it), with the masks of the points that are written
type :: expected_diags
  real, allocatable :: uhml(:,:,:)   !< Zonal restratifying mass transport [kg s-1]
  real, allocatable :: vhml(:,:,:)   !< Meridional restratifying mass transport [kg s-1]
  real, allocatable :: udml(:,:)     !< Zonal stream function amplitude [m3 s-1]
  real, allocatable :: vdml(:,:)     !< Meridional stream function amplitude [m3 s-1]
  real, allocatable :: uml(:,:)      !< Zonal surface velocity of the restratification [m s-1]
  real, allocatable :: vml(:,:)      !< Meridional surface velocity of the restratification [m s-1]
  real, allocatable :: utime(:,:)    !< Zonal restratification timescale [s]
  real, allocatable :: vtime(:,:)    !< Meridional restratification timescale [s]
  logical, allocatable :: umask(:,:) !< True at the zonal faces that are written
  logical, allocatable :: vmask(:,:) !< True at the meridional faces that are written
  logical, allocatable :: tmask(:,:) !< True at the tracer points that are written
end type expected_diags

contains

!> Collect the test of the Fox-Kemper diagnostics
subroutine collect_om4_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("Fox-Kemper diagnostics have the posted values of the scheme", test_om4) ]
end subroutine collect_om4_tests

!> Collect the test of the Fox-Kemper restratification timescale diagnostics, which fails until
!! #273 is fixed
subroutine collect_om4_timescale_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("Fox-Kemper timescale diagnostics with one application", test_om4_timescale) ]
end subroutine collect_om4_timescale_tests

!> Collect the test of the diagnostics of the bulk mixed layer scheme
subroutine collect_bml_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("bulk mixed layer diagnostics have the posted values of the scheme", test_bml) ]
end subroutine collect_bml_tests

!> Collect the test of the Bodner diagnostics
subroutine collect_bodner_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("Bodner diagnostics have the posted values of the scheme", test_bodner) ]
end subroutine collect_bodner_tests

!> Collect the test of the Bodner diagnostics without the Boussinesq approximation
subroutine collect_bodner_nonbous_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("non-Boussinesq Bodner diagnostics have the posted values of the scheme", &
                         test_bodner_nonbous) ]
end subroutine collect_bodner_nonbous_tests

!> Collect the test of the Zhang diagnostics
subroutine collect_zhang_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("Zhang diagnostics have the posted values of the scheme", test_zhang) ]
end subroutine collect_zhang_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> Run the parameterization with time averaging enabled for an interval that ends at the time of the output
subroutine run_averaged(fx, st, CS)
  type(test_fixture_type),     intent(inout) :: fx !< The model setup
  type(mle_state),             intent(inout) :: st !< The state
  type(mixedlayer_restrat_CS), intent(inout) :: CS !< The control structure

  call enable_averaging(dt_s, set_time(post_secs), fx%diag)
  call run_restrat(fx, st, CS, dt_s)
  call disable_averaging(fx%diag)
end subroutine run_averaged

!> Add a meridional variation of drho j**2 to the density of every layer, through the temperature, so that the
!! density of the state is rho_a + drho (i**2 + j**2) in the top layers.
subroutine add_meridional_gradient(fx, st, drho)
  type(test_fixture_type), intent(in)    :: fx   !< The model setup
  type(mle_state),         intent(inout) :: st   !< The state
  real,                    intent(in)    :: drho !< The coefficient of the meridional density variation [kg m-3]
  integer :: i, j, k

  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    ! The linear equation of state is rho = 1000 - 0.2 T + 0.8 S, with S = 35 ppt.
    st%T(i,j,k) = st%T(i,j,k) - ((drho * real(j)**2) / 0.2) * fx%US%degC_to_C
    st%rho(i,j,k) = 1000.0 - 0.2*(st%T(i,j,k)*fx%US%C_to_degC) + 0.8*35.0
  enddo ; enddo ; enddo
end subroutine add_meridional_gradient

!> Allocate the expected values of the face diagnostics and set the masks of the points that are written
subroutine alloc_expected(fx, ex)
  type(test_fixture_type), intent(in)  :: fx !< The model setup
  type(expected_diags),    intent(out) :: ex !< The expected values, allocated and set to zero
  integer :: IsB, IeB, JsB, JeB, is, ie, js, je, nz

  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  IsB = fx%G%IscB ; IeB = fx%G%IecB ; JsB = fx%G%JscB ; JeB = fx%G%JecB
  allocate(ex%uhml(IsB:IeB,js:je,nz), source=0.0) ; allocate(ex%vhml(is:ie,JsB:JeB,nz), source=0.0)
  allocate(ex%udml(IsB:IeB,js:je), source=0.0) ; allocate(ex%vdml(is:ie,JsB:JeB), source=0.0)
  allocate(ex%uml(IsB:IeB,js:je), source=0.0) ; allocate(ex%vml(is:ie,JsB:JeB), source=0.0)
  allocate(ex%utime(IsB:IeB,js:je), source=0.0) ; allocate(ex%vtime(is:ie,JsB:JeB), source=0.0)
  allocate(ex%umask(IsB:IeB,js:je), ex%vmask(is:ie,JsB:JeB), ex%tmask(is:ie,js:je))
  ex%umask(:,:) = fx%G%mask2dCu(IsB:IeB,js:je) > 0.0
  ex%vmask(:,:) = fx%G%mask2dCv(is:ie,JsB:JeB) > 0.0
  ex%tmask(:,:) = fx%G%mask2dT(is:ie,js:je) > 0.0
end subroutine alloc_expected

!> Close the diagnostics, which writes the output file, and open the file
subroutine close_diags(error, fx, ncid, ok)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type),       intent(inout) :: fx    !< The model setup
  integer,                       intent(out)   :: ncid  !< The netCDF id of the file
  logical,                       intent(out)   :: ok    !< True if the file was opened

  call diag_mediator_end(set_time(post_secs), fx%diag, end_diag_manager=.true.)
  ok = (nf90_open("unit_test_diags.nc", nf90_nowrite, ncid) == nf90_noerr)
  call check(error, ok, more="the diagnostic file can be opened")
end subroutine close_diags

!> Check that a diagnostic in the file has the expected values, in MKS units, at the points that are written, and
!! the missing value at the masked points.  The values must agree to within posted_rtol of the largest expected value,
!! as they are written in single precision.
subroutine check_posted(error, ncid, name, want, mask)
  type(error_type), allocatable, intent(inout) :: error   !< All failures, if any
  integer,                       intent(in)    :: ncid    !< The netCDF file
  character(len=*),              intent(in)    :: name    !< The name of the diagnostic
  real,                          intent(in)    :: want(:) !< The expected values in the order of the file [a]
  logical,                       intent(in)    :: mask(:) !< True where the point is written, in the same order
  ! Local variables
  real, allocatable :: vals(:) ! The values in the file [a]
  real :: wmax ! The largest magnitude of the expected values [a]
  integer :: n ! The number of values in the file

  call read_var(ncid, name, vals, n)
  call check(error, n, size(want), more="the number of values of "//trim(name)//" in the file")
  if (n /= size(want)) return
  wmax = maxval(abs(want), mask=mask)
  call check(error, wmax > 0.0, more="the expected values of "//trim(name)//" are not all zero")
  call check(error, count(mask .and. (abs(vals - want) > posted_rtol*wmax)), 0, &
             more="the number of values of "//trim(name)//" in the file that differ from the expected values")
  call check(error, count((.not.mask) .and. (abs(vals - missing) > 1.0e-6*missing)), 0, &
             more="the number of masked points of "//trim(name)//" that do not have the missing value")
end subroutine check_posted

!> Check the diagnostics at the faces that every scheme posts, and the transports, which must equal the posted
!! mass transports times the time step
subroutine check_face_diags(error, fx, st, ncid, ex, conv)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type),       intent(in)    :: fx    !< The model setup
  type(mle_state),               intent(in)    :: st    !< The state after the run
  integer,                       intent(in)    :: ncid  !< The netCDF file
  type(expected_diags),          intent(in)    :: ex    !< The expected values
  real,                          intent(in)    :: conv  !< The factor that converts a volume transport to a mass
                                                        !! transport [kg m-3]
  ! Local variables
  logical, allocatable :: m3u(:,:,:), m3v(:,:,:) ! The masks of the 3-d fields
  real, allocatable :: hu(:,:,:), hv(:,:,:) ! The transports of the run, as volume transports [m3 s-1]
  integer :: k, nz

  nz = fx%GV%ke
  allocate(m3u(size(ex%umask,1), size(ex%umask,2), nz), m3v(size(ex%vmask,1), size(ex%vmask,2), nz))
  do k=1,nz ; m3u(:,:,k) = ex%umask(:,:) ; m3v(:,:,k) = ex%vmask(:,:) ; enddo
  call check_posted(error, ncid, "uhml", pack(ex%uhml, .true.), pack(m3u, .true.))
  call check_posted(error, ncid, "vhml", pack(ex%vhml, .true.), pack(m3v, .true.))
  call check_posted(error, ncid, "udml_restrat", pack(ex%udml, .true.), pack(ex%umask, .true.))
  call check_posted(error, ncid, "vdml_restrat", pack(ex%vdml, .true.), pack(ex%vmask, .true.))

  ! The transports that are returned are the mass transports of the diagnostics times the time step.
  allocate(hu, mold=ex%uhml) ; allocate(hv, mold=ex%vhml)
  do k=1,nz
    hu(:,:,k) = mks_flux(fx, 1.0) * st%uhtr(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,k)
    hv(:,:,k) = mks_flux(fx, 1.0) * st%vhtr(fx%G%isc:fx%G%iec,fx%G%JscB:fx%G%JecB,k)
  enddo
  call check(error, count(m3u .and. (abs(conv*hu - ex%uhml) > rel_tol*maxval(abs(ex%uhml)))), 0, &
             more="the zonal transports are those of the expected uhml")
  call check(error, count(m3v .and. (abs(conv*hv - ex%vhml) > rel_tol*maxval(abs(ex%vhml)))), 0, &
             more="the meridional transports are those of the expected vhml")
end subroutine check_face_diags

!> A 2-d field on the computational domain with the same value at every point, as a flat array [a]
function uniform_t(fx, val) result(vals)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  real,                    intent(in) :: val !< The value [a]
  real, allocatable :: vals(:) !< The values in the order of the file [a]

  allocate(vals((fx%G%iec-fx%G%isc+1)*(fx%G%jec-fx%G%jsc+1)), source=val)
end function uniform_t

!> The buoyancy of the top layer of each column, in MKS units, -g rho / rho0 with the Boussinesq approximation [m s-2]
function bous_buoy(fx, st) result(vals)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(mle_state),         intent(in) :: st !< The state
  real, allocatable :: vals(:) !< The values in the order of the file [m s-2]

  vals = pack(-g_over_rho0(fx) * st%rho(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,1), .true.)
end function bous_buoy

! ----------------------------------------------------------------------------------------------------------------
!  Fox-Kemper and bulk mixed layer
! ----------------------------------------------------------------------------------------------------------------

!> The diagnostics of the Fox-Kemper scheme for a two-layer mixed layer of 40 m, with a front length of 10 km, so that
!! the transports are upscaled by a factor of 5 with 100 km cells and Rd/dx = 0.5.  The second application, for the
!! slowly filtered mixed layer depth, has the same coefficient and mixed layer depth as the first, so the transports
!! are twice those of the stream function that is posted as udml_restrat, and the timescales of the two applications,
!! which are posted as MLu_restrat_time and MLv_restrat_time, are the same.  With two equal layers in the mixed layer,
!! the upper layer has the transport minus twice the stream function and the lower layer has plus twice it.
subroutine test_om4(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st
  type(expected_diags) :: ex
  real :: psi, tau, fac, conv ! The stream function [m3 s-1], timescale [s], upscaling factor [nondim] and the factor
                              ! from a volume to a mass transport [kg m-3]
  real :: dmu0 ! The change in mu over the top 1% of the mixed layer [nondim]
  integer :: i, j, ncid
  logical :: used, ok

  call test_fixture_init(fx, "mlr_diag_om4", ([character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01', 'FOX_KEMPER_ML_RESTRAT_COEF2 = 0.01', &
      'MLE_FRONT_LENGTH = 10000.0']))
  call init_restrat(fx, CS, restart_CS, used)
  call check(error, (CS%id_uhml > 0) .and. (CS%id_vhml > 0), more="uhml and vhml are registered")
  call check(error, (CS%id_urestrat_time > 0) .and. (CS%id_vrestrat_time > 0), more="the timescales are registered")
  call check(error, (CS%id_MLD > 0) .and. (CS%id_BLD > 0) .and. (CS%id_Rml > 0), more="MLD, BLD and Rml registered")
  call check(error, (CS%id_uDml > 0) .and. (CS%id_vDml > 0), more="the stream function amplitudes are registered")
  call check(error, (CS%id_uml > 0) .and. (CS%id_vml > 0), more="the surface velocities are registered")
  call check(error, CS%id_mle_fl > 0, more="the front length is registered")
  call set_up_state(fx, st, 2, 1.0, 40.0)
  call add_meridional_gradient(fx, st, 1.0)
  allocate(st%VarMix%Rd_dx_h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.5)
  call run_averaged(fx, st, CS)

  call alloc_expected(fx, ex)
  conv = fx%GV%H_to_kg_m2 / fx%GV%H_to_m
  dmu0 = mu(0., 0.) - mu(-0.01, 0.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
    fac = (sqrt(0.5*(fx%G%dxCu(i,j)**2 + fx%G%dyCu(i,j)**2)) * fx%US%L_to_m / 1.0e4) * 0.5
    psi = fac * fk_psi(fx, CS, 1, i, j, coef_fk, 40.0, ustar_m_s, st%rho(i,j,1), st%rho(i+1,j,1))
    tau = fac * fk_tau(fx, CS, 1, i, j, coef_fk, 40.0, ustar_m_s)
    ex%udml(i,j) = psi ; ex%utime(i,j) = tau
    ex%uhml(i,j,1) = -2.0*psi*conv ; ex%uhml(i,j,2) = 2.0*psi*conv
    ex%uml(i,j) = (psi / (0.01*40.0 * (fx%G%dyCu(i,j)*fx%US%L_to_m))) * dmu0
  enddo ; enddo
  do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (ex%vmask(i,j)) then
    fac = (sqrt(0.5*(fx%G%dxCv(i,j)**2 + fx%G%dyCv(i,j)**2)) * fx%US%L_to_m / 1.0e4) * 0.5
    psi = fac * fk_psi(fx, CS, 2, i, j, coef_fk, 40.0, ustar_m_s, st%rho(i,j,1), st%rho(i,j+1,1))
    tau = fac * fk_tau(fx, CS, 2, i, j, coef_fk, 40.0, ustar_m_s)
    ex%vdml(i,j) = psi ; ex%vtime(i,j) = tau
    ex%vhml(i,j,1) = -2.0*psi*conv ; ex%vhml(i,j,2) = 2.0*psi*conv
    ex%vml(i,j) = (psi / (0.01*40.0 * (fx%G%dxCv(i,j)*fx%US%L_to_m))) * dmu0
  endif ; enddo ; enddo

  call close_diags(error, fx, ncid, ok)
  if (ok) then
    call check_face_diags(error, fx, st, ncid, ex, conv)
    call check_posted(error, ncid, "uml_restrat", pack(ex%uml, .true.), pack(ex%umask, .true.))
    call check_posted(error, ncid, "vml_restrat", pack(ex%vml, .true.), pack(ex%vmask, .true.))
    call check_posted(error, ncid, "MLu_restrat_time", pack(ex%utime, .true.), pack(ex%umask, .true.))
    call check_posted(error, ncid, "MLv_restrat_time", pack(ex%vtime, .true.), pack(ex%vmask, .true.))
    call check_posted(error, ncid, "MLD_restrat", uniform_t(fx, 40.0), pack(ex%tmask, .true.))
    call check_posted(error, ncid, "BLD_restrat", uniform_t(fx, 40.0), pack(ex%tmask, .true.))
    call check_posted(error, ncid, "ML_buoy_restrat", bous_buoy(fx, st), pack(ex%tmask, .true.))
    call check_posted(error, ncid, "mle_fl", uniform_t(fx, 1.0e4), pack(ex%tmask, .true.))
    ok = (nf90_close(ncid) == nf90_noerr)
  endif
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine test_om4

!> The restratification timescales that the Fox-Kemper scheme posts should be those of the restratification that is
!! applied.  With only the first application (FOX_KEMPER_ML_RESTRAT_COEF2 = 0 by default) they are posted from the
!! second application, and are zero (#273), so this test fails until that is fixed.
subroutine test_om4_timescale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st
  type(expected_diags) :: ex
  integer :: i, j, ncid
  logical :: used, ok

  call test_fixture_init(fx, "mlr_diag_om4_tau", ([character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01']))
  call init_restrat(fx, CS, restart_CS, used)
  call set_up_state(fx, st, 2, 1.0, 40.0)
  call add_meridional_gradient(fx, st, 1.0)
  call run_averaged(fx, st, CS)
  call alloc_expected(fx, ex)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
    ex%utime(i,j) = fk_tau(fx, CS, 1, i, j, coef_fk, 40.0, ustar_m_s)
  enddo ; enddo
  do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (ex%vmask(i,j)) then
    ex%vtime(i,j) = fk_tau(fx, CS, 2, i, j, coef_fk, 40.0, ustar_m_s)
  endif ; enddo ; enddo
  ! The transports show that the restratification is applied with this timescale.
  i = fx%G%isc + 1 ; j = fx%G%jsc
  call check_real(error, mks_flux(fx, st%uhtr(i,j,1)), &
                  -fk_psi(fx, CS, 1, i, j, coef_fk, 40.0, ustar_m_s, st%rho(i,j,1), st%rho(i+1,j,1)), &
                  more="the restratification is applied", thr=rel_tol, rel=.true.)
  call close_diags(error, fx, ncid, ok)
  if (ok) then
    call check_posted(error, ncid, "MLu_restrat_time", pack(ex%utime, .true.), pack(ex%umask, .true.))
    call check_posted(error, ncid, "MLv_restrat_time", pack(ex%vtime, .true.), pack(ex%vmask, .true.))
    ok = (nf90_close(ncid) == nf90_noerr)
  endif
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine test_om4_timescale

!> The diagnostics of the bulk mixed layer scheme, with a bulk mixed layer of two 20 m layers, where the transports
!! are minus and plus half of the Fox-Kemper stream function in the two layers and zero below.  This scheme uses the
!! density with the opposite sign to the general coordinate code, so that the stream function amplitude that is
!! posted is minus the Fox-Kemper stream function and the buoyancy is +g rho / rho0.
subroutine test_bml(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st
  type(expected_diags) :: ex
  real :: psi, conv ! The stream function [m3 s-1] and the factor from a volume to a mass transport [kg m-3]
  integer :: i, j, ncid
  logical :: used, ok

  call test_fixture_init(fx, "mlr_diag_bml", ([character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'FOX_KEMPER_ML_RESTRAT_COEF = 0.01']))
  fx%GV%nkml = 2
  call init_restrat(fx, CS, restart_CS, used)
  call check(error, (CS%id_uhml > 0) .and. (CS%id_vhml > 0), more="uhml and vhml are registered")
  call check(error, (CS%id_urestrat_time > 0) .and. (CS%id_vrestrat_time > 0), more="the timescales are registered")
  call check(error, (CS%id_MLD > 0) .and. (CS%id_Rml > 0), more="MLD and Rml are registered")
  call check(error, (CS%id_uDml > 0) .and. (CS%id_vDml > 0), more="the stream function amplitudes are registered")
  call set_up_state(fx, st, 2, 1.0, 40.0)
  call add_meridional_gradient(fx, st, 1.0)
  call run_averaged(fx, st, CS)
  fx%GV%nkml = 0

  call alloc_expected(fx, ex)
  conv = fx%GV%H_to_kg_m2 / fx%GV%H_to_m
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
    psi = fk_psi(fx, CS, 1, i, j, coef_fk, 40.0, ustar_m_s, st%rho(i,j,1), st%rho(i+1,j,1))
    ex%udml(i,j) = -psi ; ex%utime(i,j) = fk_tau(fx, CS, 1, i, j, coef_fk, 40.0, ustar_m_s)
    ex%uhml(i,j,1) = -0.5*psi*conv ; ex%uhml(i,j,2) = 0.5*psi*conv
  enddo ; enddo
  do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (ex%vmask(i,j)) then
    psi = fk_psi(fx, CS, 2, i, j, coef_fk, 40.0, ustar_m_s, st%rho(i,j,1), st%rho(i,j+1,1))
    ex%vdml(i,j) = -psi ; ex%vtime(i,j) = fk_tau(fx, CS, 2, i, j, coef_fk, 40.0, ustar_m_s)
    ex%vhml(i,j,1) = -0.5*psi*conv ; ex%vhml(i,j,2) = 0.5*psi*conv
  endif ; enddo ; enddo

  call close_diags(error, fx, ncid, ok)
  if (ok) then
    call check_face_diags(error, fx, st, ncid, ex, conv)
    call check_posted(error, ncid, "MLu_restrat_time", pack(ex%utime, .true.), pack(ex%umask, .true.))
    call check_posted(error, ncid, "MLv_restrat_time", pack(ex%vtime, .true.), pack(ex%vmask, .true.))
    call check_posted(error, ncid, "MLD_restrat", uniform_t(fx, 40.0), pack(ex%tmask, .true.))
    call check_posted(error, ncid, "ML_buoy_restrat", -bous_buoy(fx, st), pack(ex%tmask, .true.))
    ok = (nf90_close(ncid) == nf90_noerr)
  endif
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine test_bml

! ----------------------------------------------------------------------------------------------------------------
!  Bodner et al.
! ----------------------------------------------------------------------------------------------------------------

!> The diagnostics of the Bodner scheme
subroutine test_bodner(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_bodner_diags(error, .false.)
end subroutine test_bodner

!> The Bodner diagnostics when the model is not Boussinesq and the specific volume is available, where the momentum
!! flux and the front length are rescaled with the specific volume, by 1030 / RHO_0 for SpV_avg = 1/1030 m3 kg-1.
subroutine test_bodner_nonbous(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_bodner_diags(error, .true.)
end subroutine test_bodner_nonbous

!> Run the Bodner scheme with diagnostics and check them.  The mixed layer depth (big H) is detected from the density
!! as 30.6 m (see test_detect_mld in MOM_mixed_layer_restrat_driver_tests), while the boundary layer depth (little h)
!! is h_MLD = 40 m, so that MLD_restrat and BLD_restrat differ.  There is a convective surface buoyancy flux with a
!! boundary layer depth BLD of 60 m for the convective velocity.
subroutine run_bodner_diags(error, nonbous)
  type(error_type), allocatable, intent(inout) :: error   !< All failures, if any
  logical,                       intent(in)    :: nonbous !< If true, run without the Boussinesq approximation
  ! Local variables
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st
  type(expected_diags) :: ex
  real :: psi, conv, wp_fac ! The stream function [m3 s-1], the factor from a volume to a mass transport [kg m-3] and
                            ! the factor by which the specific volume changes the momentum flux [nondim]
  real :: wpup ! The momentum flux [m2 s-2]
  real :: f_h  ! The Coriolis parameter at a tracer point [s-1]
  real :: dmu0 ! The change in mu over the top 1% of the mixed layer [nondim]
  real :: rho0_eff ! The effective reference density of the non-Boussinesq buoyancy [kg m-3]
  real, allocatable :: lf(:,:), buoy(:,:) ! The expected front length [m] and buoyancy [m2 s-2]
  real, parameter :: big_H = 30.6, little_h = 40.0 ! The mixed layer and boundary layer depths [m]
  integer :: i, j, ncid
  logical :: used, ok

  call test_fixture_init(fx, "mlr_diag_bod", ([character(len=60) :: base_lines, 'RESTRAT_SCHEME = BODNER23', &
      'MLE%CR = 0.1', 'MLE_USE_PBL_MLD = False', 'BODNER_DETECT_MLD = True', 'MLE_DENSITY_DIFF = 0.03']))
  call init_restrat(fx, CS, restart_CS, used)
  call check(error, (CS%id_wpup > 0) .and. (CS%id_ustar > 0) .and. (CS%id_bflux > 0), &
             more="the momentum flux, friction velocity and buoyancy flux are registered")
  call check(error, CS%id_lfbod > 0, more="the Bodner front length is registered")
  call check(error, (CS%id_uhml > 0) .and. (CS%id_vhml > 0) .and. (CS%id_uml > 0) .and. (CS%id_vml > 0), &
             more="the transports and surface velocities are registered")
  call check(error, (CS%id_MLD > 0) .and. (CS%id_BLD > 0) .and. (CS%id_Rml > 0), more="MLD, BLD and Rml registered")
  call set_up_state(fx, st, 2, 0.1, little_h)
  call add_meridional_gradient(fx, st, 0.1)
  st%BLD(:,:) = bld_m * fx%US%m_to_Z
  allocate(st%bflux(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=B0*fx%US%m_to_Z**2*fx%US%T_to_s**3)
  wp_fac = 1.0
  if (nonbous) then
    allocate(st%tv%SpV_avg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=(1.0/1030.0) * fx%US%R_to_kg_m3)
    call set_non_boussinesq(fx, .true.)
    wp_fac = (fx%GV%RZ_to_H / st%tv%SpV_avg(fx%G%isc,fx%G%jsc,1)) / fx%GV%Z_to_H
  endif
  call run_averaged(fx, st, CS)

  call alloc_expected(fx, ex)
  conv = fx%GV%H_to_kg_m2 / fx%GV%H_to_m
  dmu0 = mu(0., 0.) - mu(-0.01, 0.)
  wpup = (CS%mstar * ustar_m_s**3 + CS%nstar * (-B0 * bld_m))**(2.0/3.0)
  allocate(lf(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec), buoy(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec))
  rho0_eff = (fx%GV%H_to_RZ * (fx%US%R_to_kg_m3 * fx%US%Z_to_m)) / fx%GV%H_to_m
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    f_h = 0.25 * ((fx%G%CoriolisBu(i,j) + fx%G%CoriolisBu(i-1,j-1)) + &
                  (fx%G%CoriolisBu(i-1,j) + fx%G%CoriolisBu(i,j-1))) * fx%US%s_to_T
    lf(i,j) = (0.25 * wpup / (f_h**2 * little_h)) * wp_fac
    if (nonbous) then
      buoy(i,j) = (fx%GV%g_Earth_Z_T2 * (fx%US%Z_to_m * fx%US%s_to_T**2)) * rho0_eff / st%rho(i,j,1)
    else
      buoy(i,j) = -g_over_rho0(fx) * st%rho(i,j,1)
    endif
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
    psi = bodner_psi(fx, CS, 1, i, j, big_H, little_h, ustar_m_s, B0, bld_m, st%rho(i,j,1), st%rho(i+1,j,1), 1.0, &
                     wp_fac)
    ex%udml(i,j) = psi
    call layer_shape(5, layer_m, big_H, 0.0, ex%uhml(i,j,:))
    ex%uhml(i,j,:) = ex%uhml(i,j,:) * (psi*conv)
    ex%uml(i,j) = (psi / (0.01*big_H * (fx%G%dyCu(i,j)*fx%US%L_to_m))) * dmu0
  enddo ; enddo
  do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (ex%vmask(i,j)) then
    psi = bodner_psi(fx, CS, 2, i, j, big_H, little_h, ustar_m_s, B0, bld_m, st%rho(i,j,1), st%rho(i,j+1,1), 1.0, &
                     wp_fac)
    ex%vdml(i,j) = psi
    call layer_shape(5, layer_m, big_H, 0.0, ex%vhml(i,j,:))
    ex%vhml(i,j,:) = ex%vhml(i,j,:) * (psi*conv)
    ex%vml(i,j) = (psi / (0.01*big_H * (fx%G%dxCv(i,j)*fx%US%L_to_m))) * dmu0
  endif ; enddo ; enddo
  if (nonbous) call set_non_boussinesq(fx, .false.)

  call close_diags(error, fx, ncid, ok)
  if (ok) then
    call check_face_diags(error, fx, st, ncid, ex, conv)
    call check_posted(error, ncid, "uml_restrat", pack(ex%uml, .true.), pack(ex%umask, .true.))
    call check_posted(error, ncid, "vml_restrat", pack(ex%vml, .true.), pack(ex%vmask, .true.))
    call check_posted(error, ncid, "MLE_ustar", uniform_t(fx, ustar_m_s), pack(ex%tmask, .true.))
    call check_posted(error, ncid, "MLE_bflux", uniform_t(fx, B0), pack(ex%tmask, .true.))
    call check_posted(error, ncid, "MLE_wpup", uniform_t(fx, wpup*wp_fac), pack(ex%tmask, .true.))
    call check_posted(error, ncid, "lf_bodner", pack(lf, .true.), pack(ex%tmask, .true.))
    call check_posted(error, ncid, "BLD_restrat", uniform_t(fx, little_h), pack(ex%tmask, .true.))
    call check_posted(error, ncid, "MLD_restrat", uniform_t(fx, big_H), pack(ex%tmask, .true.))
    call check_posted(error, ncid, "ML_buoy_restrat", pack(buoy, .true.), pack(ex%tmask, .true.))
    ok = (nf90_close(ncid) == nf90_noerr)
  endif
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine run_bodner_diags

! ----------------------------------------------------------------------------------------------------------------
!  Zhang et al.
! ----------------------------------------------------------------------------------------------------------------

!> The diagnostics of the Zhang scheme.  The velocities have both a normal strain, du/dx = alpha, and a shear strain,
!! du/dy + dv/dx = a_u + a_v.  The shear strain is found at the corners and is zero at the corners on the walls, so
!! it is a_u + a_v in the middle row and half of that in the rows next to the walls, and the magnitude of the strain
!! rate is sqrt(alpha**2 + sh_xy**2).
subroutine test_zhang(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(mixedlayer_restrat_CS), target :: CS
  type(MOM_restart_CS), pointer :: restart_CS
  type(mle_state), target :: st
  type(expected_diags) :: ex
  real :: alpha, a_u, a_v ! The normal strain and the two shear rates [s-1]
  real :: psi, conv, msr ! The stream function [m3 s-1], the factor from a volume to a mass transport [kg m-3] and
                         ! the strain rate at a face [s-1]
  real :: dxi(5) ! The changes in the structure function across the layers [nondim]
  real :: dxi0 ! The change in xi over the top 1% of the mixed layer [nondim]
  real, allocatable :: shxy(:,:), msr_t(:,:) ! The expected shear strain rate and strain rate magnitude [s-1]
  integer :: i, j, k, ncid
  logical :: used, ok

  alpha = 1.0e-5 ; a_u = 0.75e-5 ; a_v = 0.25e-5
  call test_fixture_init(fx, "mlr_diag_zh", ([character(len=60) :: base_lines, &
      'MLE_USE_PBL_MLD = True', 'RESTRAT_SCHEME = ZHANG23', 'ZHANG23%C_Z = 1.0', 'ZHANG23%B_Z = 4.0']))
  call init_restrat(fx, CS, restart_CS, used)
  call check(error, (CS%id_sh_xx > 0) .and. (CS%id_sh_xy > 0) .and. (CS%id_MSR > 0), &
             more="the strain rate diagnostics are registered")
  call check(error, (CS%id_uhml > 0) .and. (CS%id_vhml > 0) .and. (CS%id_uml > 0) .and. (CS%id_vml > 0), &
             more="the transports and surface velocities are registered")
  call check(error, (CS%id_MLD > 0) .and. (CS%id_Rml > 0) .and. (CS%id_uDml > 0) .and. (CS%id_vDml > 0), &
             more="MLD, Rml and the stream function amplitudes are registered")
  call set_up_state(fx, st, 2, 1.0, 40.0)
  call add_meridional_gradient(fx, st, 1.0)
  do k=1,fx%GV%ke
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
      st%u(i,j,k) = ((alpha * real(i)) * (fx%G%dxCu(i,j) * fx%US%L_to_m) + &
                     (a_u * real(j)) * (fx%G%dyCu(i,j) * fx%US%L_to_m)) * fx%US%m_s_to_L_T
    enddo ; enddo
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      st%v(i,j,k) = ((a_v * real(i)) * (fx%G%dxCv(i,j) * fx%US%L_to_m)) * fx%US%m_s_to_L_T
    enddo ; enddo
  enddo
  call run_averaged(fx, st, CS)

  call alloc_expected(fx, ex)
  allocate(shxy(fx%G%isc:fx%G%iec,fx%G%jsc-1:fx%G%jec+1), msr_t(fx%G%isc:fx%G%iec,fx%G%jsc-1:fx%G%jec+1), &
           source=0.0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    shxy(i,j) = (a_u + a_v) * (0.25 * ((fx%G%mask2dBu(i,j) + fx%G%mask2dBu(i-1,j-1)) + &
                                       (fx%G%mask2dBu(i-1,j) + fx%G%mask2dBu(i,j-1))))
    msr_t(i,j) = sqrt(alpha**2 + shxy(i,j)**2)
  enddo ; enddo
  conv = fx%GV%H_to_kg_m2 / fx%GV%H_to_m
  dxi0 = xi(0., .false.) - xi(-0.01, .false.)
  ! The mixed layer of 40 m in a column of 100 m has a structure scale of 40 m.
  call zhang_dxi(40.0, dxi)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
    ! The strain rate is uniform along each row.
    psi = zhang_psi(fx, 1, i, j, msr_t(fx%G%isc,j), 1.0, 4.0, 1.27e-5, 40.0, st%rho(i,j,1), st%rho(i+1,j,1))
    ex%udml(i,j) = psi
    ex%uhml(i,j,:) = dxi(:) * (psi*conv)
    ex%uml(i,j) = (psi / (0.01*40.0 * (fx%G%dyCu(i,j)*fx%US%L_to_m))) * dxi0
  enddo ; enddo
  do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (ex%vmask(i,j)) then
    msr = 0.5*(msr_t(i,j) + msr_t(i,j+1))
    psi = zhang_psi(fx, 2, i, j, msr, 1.0, 4.0, 1.27e-5, 40.0, st%rho(i,j,1), st%rho(i,j+1,1))
    ex%vdml(i,j) = psi
    ex%vhml(i,j,:) = dxi(:) * (psi*conv)
    ex%vml(i,j) = (psi / (0.01*40.0 * (fx%G%dxCv(i,j)*fx%US%L_to_m))) * dxi0
  endif ; enddo ; enddo

  call close_diags(error, fx, ncid, ok)
  if (ok) then
    call check_face_diags(error, fx, st, ncid, ex, conv)
    call check_posted(error, ncid, "uml_restrat", pack(ex%uml, .true.), pack(ex%umask, .true.))
    call check_posted(error, ncid, "vml_restrat", pack(ex%vml, .true.), pack(ex%vmask, .true.))
    call check_posted(error, ncid, "sh_xx_ml", uniform_t(fx, alpha), pack(ex%tmask, .true.))
    call check_posted(error, ncid, "sh_xy_ml", pack(shxy(:,fx%G%jsc:fx%G%jec), .true.), pack(ex%tmask, .true.))
    call check_posted(error, ncid, "MSR_restrat", pack(msr_t(:,fx%G%jsc:fx%G%jec), .true.), pack(ex%tmask, .true.))
    call check_posted(error, ncid, "MLD_restrat", uniform_t(fx, 40.0), pack(ex%tmask, .true.))
    call check_posted(error, ncid, "ML_buoy_restrat", bous_buoy(fx, st), pack(ex%tmask, .true.))
    ok = (nf90_close(ncid) == nf90_noerr)
  endif
  call restart_end(restart_CS) ; call test_fixture_end(fx)
end subroutine test_zhang

end module MOM_mixed_layer_restrat_diags_tests
