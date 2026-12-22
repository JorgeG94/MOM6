! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diffusivity driver with the diffusivities of the low-mode internal tides.
!!
!! The energy that the internal tide module has lost in the column, from each of its mechanisms, mixes the water
!! with an efficiency.  With the simple conversion of TKE to diffusivity, 1 / (dz (N2 + Omega2)), the diffusivity
!! that this adds to a layer times (N2 + Omega2) dz times the density sums over the layers to the efficiency times the
!! energy lost in the column, whatever the profile that distributes the energy in the vertical.  The profile of each
!! mechanism is also known in closed form for the uniform stratification and 100 m layers of the tests (see
!! profile_fractions in MOM_internal_tides_tests), so the diffusivity of each mechanism, and the layer and interface
!! totals, are checked against these closed forms too.
!!
!! Issue #10: internal_tides_init stops unless the reflection files are given, so the tests use the workaround of
!! MOM_internal_tides_tests (itl and write_issue10_files), which gives each of them as a file of the values that the
!! module uses without one.
!!
!! Issue #107: the tidal mixing by the low-mode wave drag multiplies the energy lost, which is already in H Z2 T-3, by
!! GV%RZ_to_H, so in Boussinesq mode its amplitude is 1 / Rho0 of the intended one in MKS units and depends on the
!! units.  The shape of the profile does not depend on it, and is checked everywhere, while the amplitude is checked by
!! the non-Boussinesq program, in which RZ_to_H is 1, and by test_MOM_set_diffusivity_tides_amplitude, which fails on
!! purpose in Boussinesq mode until #107 is fixed.
!!
!! #303: the bbl_thick diagnostic posts the bottom boundary layer thickness, which is in [H], with the
!! conversion of a height, US%Z_to_m, so it is wrong in rescaled or non-Boussinesq runs.  It is checked with rescaled
!! units by test_MOM_set_diffusivity_tides_bbl_thick, which fails on purpose until this is fixed.
module MOM_set_diffusivity_tides_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_set_diffusivity_tests, only : sd_case, begin, finish, set_stratified, run_driver, N2_ref, KD_ref, omega_s
use MOM_set_diffusivity_tests, only : dz_m, dt_s
use MOM_internal_tides_tests, only : itl, write_issue10_files, issue10_files, profile_fractions
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail, remove_file, remove_files
use MOM_time_manager, only : set_time
use netcdf, only : nf90_open, nf90_close, nf90_inq_varid, nf90_inquire_variable, nf90_inquire_dimension
use netcdf, only : nf90_get_var, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type, to_string

implicit none ; private

public :: collect_tests, collect_lowmode_test, collect_tidal_test, collect_nonbous_tests
public :: collect_amplitude_bug_tests, collect_bbl_thick_bug_tests, n_max_cases

integer :: n_max_cases = 100 !< The largest number of cases that a test runs, which a program that registers the
                         !! diagnostics sets to 1 because they can be registered only once [nondim].  With one case,
                         !! the posted diagnostics are written and read back.
real, parameter :: tke_W(5) = [1.0, 2.0, 3.0, 4.0, 5.0] * 1.0e-3 !< The energy lost by each mechanism in the column
                         !! (leakage, quadratic drag, wave drag, Froude drag and slopes) [W m-2]
real, parameter :: eff = 0.2   !< The mixing efficiency of the internal tide losses [nondim]
real, parameter :: mu_it = 0.1 !< The efficiency of the tidal mixing by the low modes, MU_ITIDES [nondim]
real, parameter :: hd_m = 300.0   !< The decay scale of the wave drag profile, INT_TIDE_DECAY_SCALE [m]
real, parameter :: hs_m = 100.0   !< The decay scale of the slope profile, INT_TIDE_DECAY_SCALE_SLOPES [m]
real, parameter :: hbbl_m = 150.0 !< The bottom boundary layer thickness, DZ_BBL_AVG_MIN [m]
real, parameter :: zeta_m = 500.0 !< The default decay scale of the St. Laurent tidal mixing profile [m]
integer, parameter :: post_secs = 172800 !< The time of the post of the diagnostics [s]
character(len=6), parameter :: mech(5) = [ character(len=6) :: 'leak', 'quad', 'itidal', 'Froude', 'slope' ] !< The
                         !! names of the mechanisms, in the order of tke_W, as in the names of their diagnostics

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("low-mode internal tide mixing follows the closed forms of the mechanisms", test_lowmode), &
    new_unittest("tidal mixing by the wave drag on the low modes has the St. Laurent shape", test_tidal_lowmode) ]
end subroutine collect_tests

!> Collect the test of the low-mode internal tide mixing alone, for the program that registers the diagnostics, which
!! can be registered only once in a program
subroutine collect_lowmode_test(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("low-mode internal tide mixing follows the closed forms of the mechanisms", test_lowmode) ]
end subroutine collect_lowmode_test

!> Collect the test of the tidal mixing by the wave drag on the low modes alone, for the program that registers the
!! diagnostics
subroutine collect_tidal_test(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("tidal mixing by the wave drag on the low modes has the St. Laurent shape", &
                         test_tidal_lowmode) ]
end subroutine collect_tidal_test

!> Collect the tests for the non-Boussinesq mode, in which GV%RZ_to_H is 1 without rescaling, so that #107 has no
!! effect and the amplitude of the low-mode tidal mixing is checked too
subroutine collect_nonbous_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("low-mode internal tide mixing follows the closed forms of the mechanisms", test_lowmode), &
    new_unittest("tidal mixing by the wave drag on the low modes uses MU_ITIDES of the energy lost", &
                 test_tidal_lowmode_amplitude) ]
end subroutine collect_nonbous_tests

!> Collect the test of the amplitude of the low-mode tidal mixing, which fails on purpose in Boussinesq mode until #107
!! is fixed
subroutine collect_amplitude_bug_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("tidal mixing by the wave drag on the low modes uses MU_ITIDES of the energy lost (#107)", &
                         test_tidal_lowmode_amplitude) ]
end subroutine collect_amplitude_bug_tests

!> Collect the test of the posted bottom boundary layer thickness, for a program with rescaled units that requests
!! the bbl_thick and kbbl diagnostics.  It fails on purpose until #303 is fixed.
subroutine collect_bbl_thick_bug_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("the posted bbl_thick is the bottom boundary layer thickness (#303)", &
                         test_lowmode) ]
end subroutine collect_bbl_thick_bug_tests

!> Set the energy lost by each mechanism in the column [W m-2], with a scale factor
subroutine set_losses(fx, c, fac)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(sd_case),           intent(inout) :: c   !< The state and structures of the test
  real,                    intent(in)    :: fac !< A factor that multiplies the losses [nondim]
  real :: loss_conv ! The conversion from W m-2 to internal units [H Z2 T-3 W-1 m2 ~> m3 kg-1 or nondim]

  loss_conv = fac / ((fx%GV%Rho0 * fx%US%R_to_kg_m3) * fx%GV%H_to_m * fx%US%Z_to_m**2 * fx%US%s_to_T**3)
  c%itCS%tot_leak_loss(:,:) = tke_W(1) * loss_conv ; c%itCS%tot_quad_loss(:,:) = tke_W(2) * loss_conv
  c%itCS%tot_itidal_loss(:,:) = tke_W(3) * loss_conv ; c%itCS%tot_Froude_loss(:,:) = tke_W(4) * loss_conv
  c%itCS%tot_residual_loss(:,:) = tke_W(5) * loss_conv
end subroutine set_losses

!> Write the files of the reflection fields that the workaround of issue #10 names, which need the shared grid
subroutine write_reflection_files()
  type(test_fixture_type) :: fx ! A setup that is only used for the size of the grid

  call test_fixture_init(fx, "sd_tides_issue10")
  call write_issue10_files(fx)
  call test_fixture_end(fx)
end subroutine write_reflection_files

!> The squared buoyancy frequency of the layers, which is the mean of those at their interfaces, which are zero at the
!! surface and the bottom, so it is half of that in the interior in the top and bottom layers [s-2]
function layer_N2() result(N2)
  real :: N2(5) !< The squared buoyancy frequency of each layer [s-2]

  N2(:) = N2_ref ; N2(1) = 0.5 * N2_ref ; N2(5) = 0.5 * N2_ref
end function layer_N2

!> Mixing by the low-mode internal tide losses adds diffusivities to the background.  The diffusivity that each
!! mechanism adds to a layer is eff * E / (rho0 dz (N2 + Omega2)) times the fraction of its profile in the layer, the
!! fractions of the profiles being those of profile_fractions with the decay scales of the parameters and a bottom
!! boundary layer of DZ_BBL_AVG_MIN = 150 m (the layer above the bottom layer has a third of the bottom drag mixing).
!! The interface diffusivity of each mechanism, which is given to the buoyancy flux diagnostics, is the mean of those
!! of the layers on either side, capped by KD_MAX.  The layer and interface diffusivities are the background plus the
!! sums of those of the mechanisms, each capped by KD_MAX, except at the bottom interface, which has no background.
!! With KD_MAX = 1e-4 m2 s-1, four of the five mechanisms are capped somewhere in the column.  Without a cap, the
!! diffusivities integrate to the efficiency times the energy lost and are proportional to it.
subroutine test_lowmode(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real :: Kd0(5), Kd1(5), Kd2(5) ! The layer diffusivities without losses, with them and with twice as much [m2 s-1]
  real :: Ki1(6) ! The interface diffusivities with the losses [m2 s-1]
  real :: vbf(6,5) ! The interface diffusivity of each mechanism for the buoyancy flux diagnostics [m2 s-1]
  real :: frac(5,5) ! The fraction of the profile of each mechanism in each layer [nondim]
  real :: lay_exp(5,5) ! The expected uncapped diffusivity of each mechanism in each layer [m2 s-1]
  real :: int_exp(6,5) ! The expected uncapped diffusivity of each mechanism at each interface [m2 s-1]
  real :: sum_lay(5), sum_int(6) ! The expected sums of the capped diffusivities of the mechanisms [m2 s-1]
  real :: N2(5) ! The squared buoyancy frequency of the layers [s-2]
  real :: budget, rho0, kmax ! The energy that mixes the column [W m-2], the density [kg m-3] and KD_MAX [m2 s-1]
  real :: hz ! The conversion of diffusivities from [H Z T-1] to [m2 s-1] [m2 s-1 H-1 Z-1 T ~> 1]
  logical :: read_diags ! True if the diagnostics are posted and read back
  integer :: k, m, is, js, nz, n, ncid, ierr

  nz = 5
  read_diags = (n_max_cases < 2)
  N2 = layer_N2()
  call profile_fractions([(dz_m, k=1,nz)], N2, nz*dz_m, hd_m, hs_m, hbbl_m, frac)
  call write_reflection_files()
  do n=1,min(2, n_max_cases)
    kmax = merge(1.0, 1.0e-4, n == 1)
    call begin(fx, c, "sd_tides"//char(48+n), ([character(len=80) :: itl(), &
        'INTERNAL_TIDE_BACKGROUND_DRAG = True', 'INTERNAL_TIDE_WAVE_DRAG = True', 'INTERNAL_TIDE_FROUDE_DRAG = True', &
        'INTERNAL_TIDE_QUAD_DRAG = True', 'INTERNAL_TIDE_RESIDUAL_DRAG = True', 'INTERNAL_TIDES_UPDATE_KD = True', &
        'MAX_TKE_TO_KD = 1.0e4', 'MINTHICK_TKE_TO_KD = 1.0', 'INT_TIDE_DECAY_SCALE = 300.', &
        'INT_TIDE_DECAY_SCALE_SLOPES = 100.', 'ITIDES_MIXING_EFFIC = 0.2', 'SIMPLE_TKE_TO_KD = True', &
        'DZ_BBL_AVG_MIN = 150.', 'KD_MAX = '//merge('1.0   ', '1.0e-4', n == 1)]), int_tides=.true.)
    call set_stratified(fx, c, N2_ref)
    allocate(c%VBF%Kd_leak(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=0.0)
    allocate(c%VBF%Kd_quad(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=0.0)
    allocate(c%VBF%Kd_itidal(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=0.0)
    allocate(c%VBF%Kd_Froude(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=0.0)
    allocate(c%VBF%Kd_slope(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=0.0)
    is = fx%G%isc ; js = fx%G%jsc
    rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3 ; hz = fx%GV%HZ_T_to_m2_s
    call check(error, c%CS%use_int_tides, .true., more="INTERNAL_TIDES is read")
    call check_real(error, c%CS%Kd_max * hz, kmax, thr=1.0e-12*kmax, more="KD_MAX is read [m2 s-1]")
    ! The expected diffusivities of the mechanisms, uncapped, in the layers and at the interfaces
    do m=1,5
      do k=1,nz
        lay_exp(k,m) = eff * (tke_W(m) / rho0) * frac(k,m) / (dz_m * (N2(k) + omega_s**2))
      enddo
      int_exp(1,m) = 0.5*lay_exp(1,m) ; int_exp(nz+1,m) = 0.5*lay_exp(nz,m)
      do k=2,nz ; int_exp(k,m) = 0.5*(lay_exp(k-1,m) + lay_exp(k,m)) ; enddo
    enddo
    sum_lay(:) = 0.0 ; sum_int(:) = 0.0
    do m=1,5
      sum_lay(:) = sum_lay(:) + min(lay_exp(:,m), kmax) ; sum_int(:) = sum_int(:) + min(int_exp(:,m), kmax)
    enddo
    if (n == 2) &
      call check(error, count([(maxval(lay_exp(:,m)) > kmax, m=1,5)]), 4, &
                 more="four of the five mechanisms are capped by KD_MAX = 1e-4 m2 s-1 somewhere")

    call set_losses(fx, c, 0.0)
    call run_driver(fx, c)
    Kd0(:) = c%Kd_lay(is,js,:) * hz
    call check_real_array(error, Kd0, [(KD_ref, k=1,nz)], thr=1.0e-12, &
                          more="without energy lost, the diffusivity is the background [m2 s-1]")
    call set_losses(fx, c, 1.0)
    if (read_diags) call enable_averaging(dt_s, set_time(post_secs), fx%diag)
    call run_driver(fx, c)
    if (read_diags) call disable_averaging(fx%diag)
    Kd1(:) = c%Kd_lay(is,js,:) * hz
    Ki1(:) = c%Kd_int(is,js,:) * hz
    vbf(:,1) = c%VBF%Kd_leak(is,js,:) * hz ; vbf(:,2) = c%VBF%Kd_quad(is,js,:) * hz
    vbf(:,3) = c%VBF%Kd_itidal(is,js,:) * hz ; vbf(:,4) = c%VBF%Kd_Froude(is,js,:) * hz
    vbf(:,5) = c%VBF%Kd_slope(is,js,:) * hz
    call set_losses(fx, c, 2.0)
    call run_driver(fx, c)
    Kd2(:) = c%Kd_lay(is,js,:) * hz

    ! The tolerances of 1e-6 allow for the stratification, which the driver finds from temperatures and salinities that
    ! are filled in vertically, which changes them by a relative 1e-7.
    do m=1,5
      call check_real_array(error, vbf(:,m), min(int_exp(:,m), kmax), thr=1.0e-6*maxval(int_exp), &
                            more="the "//trim(mech(m))//" diffusivity for the buoyancy flux diagnostics, case "// &
                                 to_string(n)//" [m2 s-1]")
    enddo
    call check_real_array(error, Kd1, KD_ref + sum_lay, thr=1.0e-6*maxval(sum_lay), &
                          more="the layer diffusivity is the background plus the capped mechanisms, case "// &
                               to_string(n)//" [m2 s-1]")
    call check_real_array(error, Ki1, [(KD_ref, k=1,nz), 0.0] + sum_int, thr=1.0e-6*maxval(sum_int), &
                          more="the interface diffusivity is the background plus the capped mechanisms, case "// &
                               to_string(n)//" [m2 s-1]")
    budget = 0.0
    do k=1,nz
      budget = budget + rho0 * (Kd1(k) - Kd0(k)) * (N2(k) + omega_s**2) * dz_m
    enddo
    if (n == 1) then
      call check_real(error, budget, eff * sum(tke_W), thr=1.0e-6 * eff * sum(tke_W), &
                      more="the mixing uses the efficiency times the energy lost [W m-2]")
      call check_real_array(error, Kd2 - Kd0, 2.0 * (Kd1 - Kd0), thr=1.0e-6 * maxval(Kd1 - Kd0), &
                            more="twice the energy gives twice the added diffusivity [m2 s-1]")
    else
      call check(error, budget < eff * sum(tke_W) * (1.0 - 0.1), .true., &
                 more="the capped mixing uses less than the energy that is lost [W m-2]")
    endif

    if (read_diags) then
      ! Close the diagnostics, which writes the posted values, and read them back.  The interface diffusivities of
      ! the mechanisms are posted uncapped, and the profiles are the fractions of each mechanism per unit thickness.
      call diag_mediator_end(set_time(post_secs), fx%diag, end_diag_manager=.true.)
      ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
      call check(error, ierr == nf90_noerr, .true., more="the diagnostic file can be opened")
      if (ierr == nf90_noerr) then
        if (c%CS%id_Kd_leak > 0) then
          do m=1,5
            call check_posted(error, fx, ncid, "Kd_"//trim(mech(m)), int_exp(:,m))
            call check_posted(error, fx, ncid, "prof_"//trim(mech(m)), frac(:,m) / dz_m)
          enddo
        endif
        if (c%CS%id_kbbl > 0) call check_posted(error, fx, ncid, "kbbl", [4.0])
        if (c%CS%id_bbl_thick > 0) call check_posted(error, fx, ncid, "bbl_thick", [hbbl_m])
        ierr = nf90_close(ncid)
      endif
      call remove_file("unit_test_diags.nc")
    endif
    deallocate(c%VBF%Kd_leak, c%VBF%Kd_quad, c%VBF%Kd_itidal, c%VBF%Kd_Froude, c%VBF%Kd_slope)
    call finish(fx, c)
  enddo
  call remove_files(issue10_files)
end subroutine test_lowmode

!> Tidal mixing with INT_TIDE_LOWMODE_DISSIPATION adds mixing by the energy that the low-mode internal tides lose to
!! wave drag, with the efficiency MU_ITIDES, distributed with the St. Laurent profile.
subroutine test_tidal_lowmode(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_tidal_lowmode(error, .false.)
end subroutine test_tidal_lowmode

!> The test of test_tidal_lowmode, with its amplitude checked too, which is right in non-Boussinesq mode and in
!! Boussinesq mode fails because of #107
subroutine test_tidal_lowmode_amplitude(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_tidal_lowmode(error, .true.)
end subroutine test_tidal_lowmode_amplitude

!> Tidal mixing with INT_TIDE_LOWMODE_DISSIPATION adds mixing by the energy that the low-mode internal tides lose to
!! wave drag.  The St. Laurent code takes MU_ITIDES times the loss E as a flux at the bottom, which decays upwards as
!! exp(-z / zeta) / (1 - exp(-H / zeta)), with the default zeta = 500 m and depth H = 500 m, and mixes only the layers
!! 2 to nz-1, so that the energy that layer k uses is the difference of the flux at the top of layer k+1 and at the top
!! of layer k, except that layer 4 also takes what the bottom layer would have.  The energy for layers 4, 3 and 2 is
!! therefore proportional to 1 - exp(-0.4), exp(-0.4) - exp(-0.6) and exp(-0.6) - exp(-0.8), and the diffusivity is
!! this energy divided by rho0 dz (N2 + Omega2).  The ratios of the layers do not depend on #107, which only changes
!! the amplitude, and are always checked.  With check_amp, the amplitude is checked too: the energy that is used is
!! (1 - exp(-0.8)) / (1 - exp(-1)) = 0.871 of MU_ITIDES E.
!!
!! A program that registers the diagnostics runs only one case, with the low-mode mixing, and reads back the posted
!! low-mode diffusivity, the vertical flux of the energy and the work of the mixing in each layer.
subroutine run_tidal_lowmode(error, check_amp)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical,                       intent(in)  :: check_amp !< If true, check the amplitude of the mixing (#107)
  type(test_fixture_type) :: fx ! The model setup
  type(sd_case), target :: c ! The state and structures of the test
  real :: Kd(5,4), Ki(6,4) ! The diffusivities of the layers and interfaces for the cases below [m2 s-1]
  real :: Kd_bk(5), Ki_bk(6) ! The background diffusivities of the layers and the interfaces [m2 s-1]
  real :: vbf_low(6) ! The low-mode diffusivity for the buoyancy flux diagnostics [m2 s-1]
  real :: f_use(5) ! The fraction of the bottom flux that each layer uses, times 1 - exp(-H / zeta) [nondim]
  real :: z_top(5) ! The height of the top of each layer above the bottom [m]
  real :: shape_lay(5), shape_int(6) ! The shape of the added diffusivity in the layers and at the interfaces,
                    ! relative to that of layer 4 [nondim]
  real :: lay_exp(5) ! The expected added layer diffusivity with the intended amplitude [m2 s-1]
  real :: TKE4 ! The energy that layer 4 uses, from its diffusivity [m3 s-3]
  real :: N2(5) ! The squared buoyancy frequency of the layers [s-2]
  real :: fac, rho0, hz, Inv_int ! The factor of the losses [nondim], the density [kg m-3], the conversion of
                    ! diffusivities to [m2 s-1] [m2 s-1 H-1 Z-1 T ~> 1] and 1 / (1 - exp(-H / zeta)) [nondim]
  logical :: lowmode, read_diags ! True if the low-mode mixing is on and if the diagnostics are read back
  integer :: k, n, is, js, ncid, ierr
  integer, parameter :: nz = 5 ! The number of layers

  read_diags = (n_max_cases < 2)
  N2 = layer_N2()
  do k=1,nz ; z_top(k) = (nz + 1 - k) * dz_m ; enddo
  f_use(:) = 0.0
  f_use(4) = 1.0 - exp(-z_top(4) / zeta_m)
  do k=2,3 ; f_use(k) = exp(-z_top(k+1) / zeta_m) - exp(-z_top(k) / zeta_m) ; enddo
  Inv_int = 1.0 / (1.0 - exp(-nz*dz_m / zeta_m))
  shape_lay(:) = (f_use(:) / (N2(:) + omega_s**2)) / (f_use(4) / (N2(4) + omega_s**2))
  shape_int(1) = 0.5*shape_lay(1) ; shape_int(nz+1) = 0.5*shape_lay(nz)
  do k=2,nz ; shape_int(k) = 0.5*(shape_lay(k-1) + shape_lay(k)) ; enddo
  Kd_bk(:) = KD_ref ; Ki_bk(:) = KD_ref ; Ki_bk(nz+1) = 0.0
  call write_reflection_files()

  ! The cases are without the tidal mixing of the low modes, and with it for the energy lost, twice as much and none.
  ! A program that runs one case has the low-mode mixing for the energy lost.
  do n=1,min(4, n_max_cases)
    lowmode = (n /= 1) .or. (n_max_cases < 2)
    fac = 1.0 ; if (n == 3) fac = 2.0 ; if (n == 4) fac = 0.0
    call begin(fx, c, "sd_tides_tm"//char(48+n), ([character(len=80) :: itl(), &
        'INTERNAL_TIDE_WAVE_DRAG = True', 'INTERNAL_TIDES_UPDATE_KD = False', 'MAX_TKE_TO_KD = 1.0e4', &
        'MINTHICK_TKE_TO_KD = 1.0', 'SIMPLE_TKE_TO_KD = True', 'KD_MAX = 1.0', 'MU_ITIDES = 0.1', &
        'INT_TIDE_LOWMODE_DISSIPATION = '//merge('True ', 'False', lowmode), &
        'INT_TIDE_DISSIPATION = True', 'INT_TIDE_PROFILE = "STLAURENT_02"']), int_tides=.true.)
    call set_stratified(fx, c, N2_ref)
    allocate(c%VBF%Kd_lowmode(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz+1), source=0.0)
    is = fx%G%isc ; js = fx%G%jsc
    rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3 ; hz = fx%GV%HZ_T_to_m2_s
    call check(error, c%CS%use_tidal_mixing, .true., more="the tidal mixing is used")
    if (read_diags) then
      call check(error, (c%CS%id_Kd_Work > 0) .and. (c%CS%id_Kd_Work_added > 0) .and. (c%CS%id_maxTKE > 0) .and. &
                        (c%CS%id_TKE_to_Kd > 0) .and. (c%CS%id_N2 > 0), .true., &
                 more="the diagnostics of the tidal mixing are registered")
    endif
    call set_losses(fx, c, fac)
    if (read_diags) call enable_averaging(dt_s, set_time(post_secs), fx%diag)
    call run_driver(fx, c)
    if (read_diags) call disable_averaging(fx%diag)
    Kd(:,n) = c%Kd_lay(is,js,:) * hz ; Ki(:,n) = c%Kd_int(is,js,:) * hz
    vbf_low(:) = c%VBF%Kd_lowmode(is,js,:) * hz
    if (lowmode .and. (fac > 0.0)) then
      ! The shape of the added mixing is checked against that of the layer 4.  The tolerance allows for the
      ! stratification, which is found from vertically filled temperatures and salinities, as in test_lowmode.
      call check(error, Kd(4,n) - Kd_bk(4) > 1.0e-12, .true., more="the low-mode mixing adds diffusivity, case "// &
                 to_string(n))
      call check_real_array(error, Kd(:,n) - Kd_bk, (Kd(4,n) - Kd_bk(4)) * shape_lay, &
                            thr=1.0e-6*(Kd(4,n) - Kd_bk(4)), more="the shape of the added layer diffusivity is "// &
                            "that of the St. Laurent profile in layers 2 to 4, case "//to_string(n)//" [m2 s-1]")
      call check_real_array(error, Ki(:,n) - Ki_bk, (Kd(4,n) - Kd_bk(4)) * shape_int, &
                            thr=1.0e-6*(Kd(4,n) - Kd_bk(4)), more="the added interface diffusivity is the mean "// &
                            "of the added layer diffusivities, case "//to_string(n)//" [m2 s-1]")
      call check_real_array(error, vbf_low, Ki(:,n) - Ki_bk, thr=1.0e-6*(Kd(4,n) - Kd_bk(4)), &
                            more="the low-mode diffusivity for the buoyancy flux diagnostics, case "//to_string(n)// &
                                 " [m2 s-1]")
      if (check_amp) then
        lay_exp(:) = (mu_it * fac * tke_W(3) / rho0) * Inv_int * f_use(:) / (dz_m * (N2(:) + omega_s**2))
        call check_real_array(error, Kd(:,n) - Kd_bk, lay_exp, thr=1.0e-6*maxval(lay_exp), &
                              more="the added layer diffusivity is that of MU_ITIDES of the wave drag loss "// &
                              "(#107 in Boussinesq mode), case "//to_string(n)//" [m2 s-1]")
      endif
    else
      call check_real_array(error, Kd(:,n), Kd_bk, thr=1.0e-12*KD_ref, &
                            more="without the low-mode mixing or energy, the layers have the background, case "// &
                                 to_string(n)//" [m2 s-1]")
      call check_real_array(error, Ki(:,n), Ki_bk, thr=1.0e-12*KD_ref, &
                            more="without the low-mode mixing or energy, the interfaces have the background, case "// &
                                 to_string(n)//" [m2 s-1]")
      call check_real_array(error, vbf_low, [(0.0, k=1,nz+1)], thr=0.0, &
                            more="without the low-mode mixing or energy, no low-mode diffusivity is diagnosed [m2 s-1]")
    endif

    if (read_diags) then
      ! The posted low-mode diffusivity is the added interface diffusivity, the vertical flux at the top of each of
      ! the layers 2 to 4 is the remaining part of the bottom flux, which is that used by layer 4 times
      ! exp(-z_top / zeta) / (1 - exp(-0.4)), and the work in each layer is rho0 times the energy that it uses.
      TKE4 = (Kd(4,n) - Kd_bk(4)) * dz_m * (N2(4) + omega_s**2)
      call diag_mediator_end(set_time(post_secs), fx%diag, end_diag_manager=.true.)
      ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
      call check(error, ierr == nf90_noerr, .true., more="the diagnostic file can be opened")
      if (ierr == nf90_noerr) then
        call check_posted(error, fx, ncid, "Kd_lowmode", Ki(:,n) - Ki_bk)
        call check_posted(error, fx, ncid, "Fl_lowmode", [0.0, (TKE4 * exp(-z_top(k) / zeta_m) / f_use(4), k=2,4), &
                                                          0.0, 0.0])
        call check_posted(error, fx, ncid, "Kd_Lowmode_Work", rho0 * TKE4 * f_use(:) / f_use(4))
        ierr = nf90_close(ncid)
      endif
      call remove_file("unit_test_diags.nc")
    endif
    deallocate(c%VBF%Kd_lowmode)
    call finish(fx, c)
  enddo
  call remove_files(issue10_files)
  if (n_max_cases >= 4) then
    call check_real_array(error, Kd(:,3) - Kd_bk, 2.0 * (Kd(:,2) - Kd_bk), thr=1.0e-6 * (Kd(4,2) - Kd_bk(4)), &
                          more="twice the energy lost gives twice the added diffusivity [m2 s-1]")
  endif
end subroutine run_tidal_lowmode

!> Check that a posted diagnostic of the computational domain, read back from the diagnostic file in which it is
!! written in single precision, is the same in every column, with the expected values in the vertical to within a
!! tolerance of 1e-6 of the largest of these.
subroutine check_posted(error, fx, ncid, name, want)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx      !< The model setup
  integer,                 intent(in) :: ncid    !< The netCDF file
  character(len=*),        intent(in) :: name    !< The name of the diagnostic
  real,                    intent(in) :: want(:) !< The expected values at each level, in MKS units [a]
  real, allocatable :: vals(:), flat(:) ! The values in the file and the expected values as flat arrays [a]
  integer :: vid, nd, d, n, ncol, k, ierr ! A variable id, its number of dimensions, a dimension, a size, the number
                                         ! of columns, a level and a netCDF error
  integer :: dimids(8), lens(8) ! The dimensions of the variable and their lengths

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
  ncol = (fx%G%iec - fx%G%isc + 1) * (fx%G%jec - fx%G%jsc + 1)
  allocate(flat(ncol*size(want)))
  do k=1,size(want) ; flat((k-1)*ncol+1:k*ncol) = want(k) ; enddo
  call check(error, n, size(flat), more="the number of values of the posted "//trim(name))
  if (n /= size(flat)) return
  allocate(vals(n), source=0.0)
  ierr = nf90_get_var(ncid, vid, vals, start=[(1, d=1,nd)], count=lens(1:nd))
  call check(error, ierr == nf90_noerr, .true., more="the posted "//trim(name)//" can be read")
  call check_real_array(error, vals, flat, thr=1.0e-6*maxval(abs(flat)), more="the posted "//trim(name))
end subroutine check_posted

end module MOM_set_diffusivity_tides_tests
