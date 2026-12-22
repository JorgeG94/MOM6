! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the shortwave opacity code.
!!
!! The drivers that run these tests request every diagnostic that opacity_init registers (the penetrating
!! shortwave flux, its visible part and the opacity of each band).  These are posted by set_opacity only when
!! averaging is enabled, which the tests do.  FMS stops a program that registers a requested diagnostic twice,
!! so each driver has a single test, which closes the diagnostics at its end, so that FMS writes them to the file
!! unit_test_diags.nc, and reads them back.  The visible penetrating flux is the sum of the first two bands for
!! the Manizza scheme and of all bands for the others, so there is a test for each, and a third test for a single
!! exponential with PEN_SW_SCALE = 0 (the default), for which the opacity is so large that the diagnostic of the
!! opacity, 1/L tanh(L opacity) with L = 1e-10 m, differs from it.  Each test also checks that the optics do not
!! depend on whether the diagnostics are requested, by turning the ids off for a second call.  The shortwave flux
!! and the chlorophyll vary from point to point, so that the posted fields are checked at every point.  The
!! expected values are in MKS units, and each test is also run by a driver with dimensional rescaling, which
!! checks the conversions of the diagnostics.
module MOM_opacity_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : check_var, post_secs, missing
use MOM_opacity, only : opacity_CS, optics_type, opacity_init, opacity_end, set_opacity
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_time_manager, only : time_type, set_time
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_single_exp_tests, collect_opaque_tests

real, parameter :: dt_s = 1000.0 !< The averaging interval that is enabled for the diagnostics [s]

contains

!> Collect the test of the diagnostics with the Manizza scheme
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("Manizza opacity diagnostics", test_manizza_diags) ]
end subroutine collect_tests

!> Collect the test of the diagnostics with a single exponential scheme
subroutine collect_single_exp_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("single exponential opacity diagnostics", test_single_exp_diags) ]
end subroutine collect_single_exp_tests

!> Collect the test of the diagnostics with a single exponential scheme and PEN_SW_SCALE = 0
subroutine collect_opaque_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("opacity diagnostics of opaque water", test_opaque_diags) ]
end subroutine collect_opaque_tests

!> The shortwave flux at a point, which varies from point to point [W m-2]
real function sw_at(i, j, fx)
  integer,                 intent(in) :: i  !< The i-index
  integer,                 intent(in) :: j  !< The j-index
  type(test_fixture_type), intent(in) :: fx !< The model setup

  sw_at = 100.0 + 10.0*real(i - fx%G%isc) + 5.0*real(j - fx%G%jsc)
end function sw_at

!> The chlorophyll concentration at a point, which varies from point to point [mg m-3]
real function chl_at(i, j, fx)
  integer,                 intent(in) :: i  !< The i-index
  integer,                 intent(in) :: j  !< The j-index
  type(test_fixture_type), intent(in) :: fx !< The model setup

  chl_at = 0.05 + 0.1*real(abs(i - fx%G%isc)) + 0.03*real(abs(j - fx%G%jsc))
end function chl_at

!> Initialize the opacity, check that the diagnostics are registered, and allocate the shortwave flux
subroutine setup(error, fx, name, params, nbands, CS, optics, sw_total, no_sw)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(inout) :: fx     !< The model setup
  character(len=*),        intent(in)    :: name   !< The name of the test
  character(len=*),        intent(in)    :: params(:) !< The parameter lines of the test
  integer,                 intent(in)    :: nbands !< The expected number of bands
  type(opacity_CS),        intent(inout) :: CS     !< The opacity control structure
  type(optics_type),       intent(inout) :: optics !< The optics
  real, pointer                          :: sw_total(:,:) !< The total shortwave [Q R Z T-1 ~> W m-2]
  real, pointer                          :: no_sw(:,:) !< An unassociated pointer, which says that the
                                                       !! components of the shortwave flux are not provided
  integer :: i, j, n

  call test_fixture_init(fx, name, params)
  call opacity_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, optics)
  call check(error, CS%id_sw_pen > 0, more="SW_pen is registered")
  call check(error, CS%id_sw_vis_pen > 0, more="SW_vis_pen is registered")
  call check(error, size(CS%id_opacity), nbands, more="there is a diagnostic id for each band")
  do n=1,min(nbands, size(CS%id_opacity))
    call check(error, CS%id_opacity(n) > 0, more="the opacity of each band is registered")
  enddo
  allocate(sw_total(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    sw_total(i,j) = sw_at(i, j, fx) * fx%US%W_m2_to_QRZ_T
  enddo ; enddo
  no_sw => NULL()
end subroutine setup

!> Check that the optics of the second call, without the diagnostics, are those of the first, with them, in the
!! whole computational domain.  The halos are not compared, as opacity_init does not set them.
subroutine check_unchanged(error, fx, optics, sw_on, op_on)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx     !< The model setup
  type(optics_type),       intent(in) :: optics !< The optics of the second call
  real,                    intent(in) :: sw_on(:,:,:) !< The penetrating fluxes of the first call, with the
                                                      !! bounds of optics%sw_pen_band [Q R Z T-1 ~> W m-2]
  real,                    intent(in) :: op_on(:,:,:,:) !< The opacities of the first call, with the bounds of
                                                      !! optics%opacity_band [Z-1 ~> m-1]
  integer :: io, jo ! The offsets of the computational domain in the arrays

  io = fx%G%isc - fx%G%isd + 1 ; jo = fx%G%jsc - fx%G%jsd + 1
  call check(error, all(optics%sw_pen_band(:,fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) == &
                        sw_on(:,io:io+fx%G%iec-fx%G%isc,jo:jo+fx%G%jec-fx%G%jsc)), &
             more="the penetrating fluxes are unchanged by the diagnostics")
  call check(error, all(optics%opacity_band(:,fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:) == &
                        op_on(:,io:io+fx%G%iec-fx%G%isc,jo:jo+fx%G%jec-fx%G%jsc,:)), &
             more="the opacities are unchanged by the diagnostics")
end subroutine check_unchanged

!> Close the diagnostics, which writes them to unit_test_diags.nc, and check the values in the file
subroutine check_file(error, fx, sw_pen, sw_vis, opac)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  real, intent(in) :: sw_pen(:,:,:) !< The expected SW_pen in the computational domain, with a third dimension
                                    !! of size 1, and the missing value at land points [W m-2]
  real, intent(in) :: sw_vis(:,:,:) !< The expected SW_vis_pen in the same form [W m-2]
  real, intent(in) :: opac(:,:,:,:) !< The expected opacity diagnostics in the computational domain, by band,
                                    !! with the missing value at land points [m-1]
  character(len=8) :: name ! The name of an opacity diagnostic
  integer :: ncid, ierr, n

  call diag_mediator_end(set_time(post_secs), fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr /= nf90_noerr) return
  call check_var(error, ncid, "SW_pen", sw_pen)
  call check_var(error, ncid, "SW_vis_pen", sw_vis)
  do n=1,size(opac, 4)
    write(name, '("opac_",i0)') n
    call check_var(error, ncid, trim(name), opac(:,:,:,n))
  enddo
  ierr = nf90_close(ncid)
end subroutine check_file

!> With the Manizza scheme, 42% of the shortwave is visible, and is in the blue and red bands, and the rest is in
!! the third band, so the penetrating flux is the total, and the visible penetrating flux is 42% of it.  The
!! opacities of the bands are 0.0232 + 0.074 chl^0.674, 0.225 + 0.037 chl^0.629 and 2.86 m-1.
subroutine test_manizza_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, pointer :: sw_total(:,:), no_sw(:,:) ! The total shortwave and an unassociated pointer [Q R Z T-1 ~> W m-2]
  real, allocatable :: chl(:,:) ! The chlorophyll concentration [mg m-3]
  real, allocatable :: sw_on(:,:,:), op_on(:,:,:,:) ! The penetrating fluxes [Q R Z T-1 ~> W m-2] and opacities
                                    ! [Z-1 ~> m-1] with the diagnostics
  real, allocatable :: sw_pen(:,:,:), sw_vis(:,:,:), opac(:,:,:,:) ! The expected diagnostics, in W m-2 and m-1
  integer :: i, j, ii, jj, nz

  call setup(error, fx, "opac_diags_manizza", [character(len=60) :: 'VAR_PEN_SW = True', &
             'OPACITY_SCHEME = "MANIZZA_05"', 'PEN_SW_NBANDS = 3'], 3, CS, optics, sw_total, no_sw)
  nz = fx%GV%ke
  allocate(chl(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied ; chl(i,j) = chl_at(i, j, fx) ; enddo ; enddo
  call enable_averaging(dt_s * fx%US%s_to_T, set_time(post_secs), fx%diag)
  call set_opacity(optics, sw_total, no_sw, no_sw, no_sw, no_sw, fx%G, fx%GV, fx%US, CS, chl_2d=chl)
  sw_on = optics%sw_pen_band ; op_on = optics%opacity_band
  CS%id_sw_pen = -1 ; CS%id_sw_vis_pen = -1 ; CS%id_opacity(:) = -1
  optics%sw_pen_band(:,:,:) = 0.0 ; optics%opacity_band(:,:,:,:) = 0.0
  call set_opacity(optics, sw_total, no_sw, no_sw, no_sw, no_sw, fx%G, fx%GV, fx%US, CS, chl_2d=chl)
  call disable_averaging(fx%diag)
  call check_unchanged(error, fx, optics, sw_on, op_on)

  allocate(sw_pen(fx%G%isc:fx%G%iec, fx%G%jsc:fx%G%jec, 1), sw_vis(fx%G%isc:fx%G%iec, fx%G%jsc:fx%G%jec, 1))
  allocate(opac(fx%G%isc:fx%G%iec, fx%G%jsc:fx%G%jec, nz, 3))
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if (fx%G%mask2dT(i,j) > 0.0) then
      sw_pen(i,j,1) = sw_at(i, j, fx) ; sw_vis(i,j,1) = 0.42 * sw_at(i, j, fx)
      opac(i,j,:,1) = 0.0232 + 0.074 * chl_at(i, j, fx)**0.674
      opac(i,j,:,2) = 0.225 + 0.037 * chl_at(i, j, fx)**0.629
      opac(i,j,:,3) = 2.86
    else
      sw_pen(i,j,1) = missing ; sw_vis(i,j,1) = missing ; opac(i,j,:,:) = missing
    endif
  enddo ; enddo
  ! The flux in the second band, which is visible, is a different fraction of the total in each column.
  ii = fx%G%isc ; jj = fx%G%jsc
  call check_real(error, (optics%sw_pen_band(1,ii,jj) + optics%sw_pen_band(2,ii,jj)) * fx%US%QRZ_T_to_W_m2, &
                  0.42*sw_at(ii, jj, fx), thr=1.0e-10, more="the first two bands are the visible flux [W m-2]")
  call opacity_end(CS, optics)
  call check_file(error, fx, sw_pen, sw_vis, opac)
  call test_fixture_end(fx)
end subroutine test_manizza_diags

!> With a single exponential, the penetrating flux and its visible part are both PEN_SW_FRAC times the total, and
!! the opacity is 1 / PEN_SW_SCALE.
subroutine test_single_exp_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, pointer :: sw_total(:,:), no_sw(:,:) ! The total shortwave and an unassociated pointer [Q R Z T-1 ~> W m-2]
  real, allocatable :: sw_on(:,:,:), op_on(:,:,:,:) ! The penetrating fluxes [Q R Z T-1 ~> W m-2] and opacities
                                    ! [Z-1 ~> m-1] with the diagnostics
  real, allocatable :: sw_pen(:,:,:), opac(:,:,:,:) ! The expected diagnostics, in W m-2 and m-1

  integer :: i, j, nz

  call setup(error, fx, "opac_diags_single", [character(len=60) :: 'VAR_PEN_SW = False', &
             'EXP_OPACITY_SCHEME = "SINGLE_EXP"', 'PEN_SW_SCALE = 20.0', 'PEN_SW_FRAC = 0.4', 'PEN_SW_NBANDS = 1'], &
             1, CS, optics, sw_total, no_sw)
  nz = fx%GV%ke
  call enable_averaging(dt_s * fx%US%s_to_T, set_time(post_secs), fx%diag)
  call set_opacity(optics, sw_total, no_sw, no_sw, no_sw, no_sw, fx%G, fx%GV, fx%US, CS)
  sw_on = optics%sw_pen_band ; op_on = optics%opacity_band
  CS%id_sw_pen = -1 ; CS%id_sw_vis_pen = -1 ; CS%id_opacity(:) = -1
  optics%sw_pen_band(:,:,:) = 0.0 ; optics%opacity_band(:,:,:,:) = 0.0
  call set_opacity(optics, sw_total, no_sw, no_sw, no_sw, no_sw, fx%G, fx%GV, fx%US, CS)
  call disable_averaging(fx%diag)
  call check_unchanged(error, fx, optics, sw_on, op_on)

  allocate(sw_pen(fx%G%isc:fx%G%iec, fx%G%jsc:fx%G%jec, 1), opac(fx%G%isc:fx%G%iec, fx%G%jsc:fx%G%jec, nz, 1))
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if (fx%G%mask2dT(i,j) > 0.0) then
      sw_pen(i,j,1) = 0.4 * sw_at(i, j, fx) ; opac(i,j,:,1) = 1.0 / 20.0
    else
      sw_pen(i,j,1) = missing ; opac(i,j,:,1) = missing
    endif
  enddo ; enddo
  call check_real(error, optics%opacity_band(1,fx%G%isc,fx%G%jsc,nz) * fx%US%m_to_Z, 1.0/20.0, thr=1.0e-13, &
                  more="the opacity is 1 / PEN_SW_SCALE [m-1]")
  call opacity_end(CS, optics)
  call check_file(error, fx, sw_pen, sw_pen, opac)
  call test_fixture_end(fx)
end subroutine test_single_exp_diags

!> With a single exponential and PEN_SW_SCALE = 0, there is no penetrating flux, and the opacity is the inverse of a
!! tenth of the Angstrom thickness, 1e11 m-1 by default, which is written as 1/L tanh(L opacity) for L = 1e-10 m,
!! or 1e10 tanh(10) m-1 by default.
subroutine test_opaque_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(opacity_CS) :: CS ! The opacity control structure
  type(optics_type) :: optics ! The optics
  real, pointer :: sw_total(:,:), no_sw(:,:) ! The total shortwave and an unassociated pointer [Q R Z T-1 ~> W m-2]
  real, allocatable :: sw_on(:,:,:), op_on(:,:,:,:) ! The penetrating fluxes [Q R Z T-1 ~> W m-2] and opacities
                                    ! [Z-1 ~> m-1] with the diagnostics
  real, allocatable :: sw_pen(:,:,:), opac(:,:,:,:) ! The expected diagnostics, in W m-2 and m-1
  real :: op_m ! The expected opacity [m-1]
  integer :: i, j, nz

  call setup(error, fx, "opac_diags_opaque", [character(len=60) :: 'VAR_PEN_SW = False', &
             'EXP_OPACITY_SCHEME = "SINGLE_EXP"', 'PEN_SW_SCALE = 0.0', 'PEN_SW_NBANDS = 1'], &
             1, CS, optics, sw_total, no_sw)
  nz = fx%GV%ke
  call enable_averaging(dt_s * fx%US%s_to_T, set_time(post_secs), fx%diag)
  call set_opacity(optics, sw_total, no_sw, no_sw, no_sw, no_sw, fx%G, fx%GV, fx%US, CS)
  sw_on = optics%sw_pen_band ; op_on = optics%opacity_band
  CS%id_sw_pen = -1 ; CS%id_sw_vis_pen = -1 ; CS%id_opacity(:) = -1
  optics%sw_pen_band(:,:,:) = 1.0 ; optics%opacity_band(:,:,:,:) = 0.0
  call set_opacity(optics, sw_total, no_sw, no_sw, no_sw, no_sw, fx%G, fx%GV, fx%US, CS)
  call disable_averaging(fx%diag)
  call check_unchanged(error, fx, optics, sw_on, op_on)

  op_m = 1.0 / (0.1 * fx%GV%Angstrom_Z * fx%US%Z_to_m)
  call check_real(error, optics%opacity_band(1,fx%G%isc,fx%G%jsc,nz) * fx%US%m_to_Z, op_m, thr=1.0e-12*op_m, &
                  more="the opacity is the inverse of a tenth of the Angstrom thickness [m-1]")
  call check(error, op_m * 1.0e-10 > 5.0, more="the opacity is large enough for the limit of its diagnostic")
  allocate(sw_pen(fx%G%isc:fx%G%iec, fx%G%jsc:fx%G%jec, 1), opac(fx%G%isc:fx%G%iec, fx%G%jsc:fx%G%jec, nz, 1))
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if (fx%G%mask2dT(i,j) > 0.0) then
      sw_pen(i,j,1) = 0.0 ; opac(i,j,:,1) = tanh(1.0e-10 * op_m) / 1.0e-10
    else
      sw_pen(i,j,1) = missing ; opac(i,j,:,1) = missing
    endif
  enddo ; enddo
  call opacity_end(CS, optics)
  call check_file(error, fx, sw_pen, sw_pen, opac)
  call test_fixture_end(fx)
end subroutine test_opaque_diags

end module MOM_opacity_diags_tests
