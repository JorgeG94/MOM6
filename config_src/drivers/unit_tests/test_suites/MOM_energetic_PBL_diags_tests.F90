! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the energetic PBL parameterization.
!!
!! FMS stops a program that registers a requested diagnostic twice, and the posted values are read back from the
!! file unit_test_diags.nc that is written when the diagnostics manager is closed, so each driver runs a single
!! test.  The driver of test_diags requests every diagnostic that the module registers, and that test initializes
!! the module with the options that register the optional diagnostics (the bottom boundary layer, the option
!! diagnostics and the Langmuir turbulence ones), runs the 3-d driver with averaging enabled, checks that the
!! results of the driver do not depend on whether the diagnostics are requested by turning the ids off for a
!! second run, and then reads the posted values back and compares them with the forcing, with the depths and
!! diffusivities of the driver, and with the column solver (ePBL_column) called on the same columns.  It is run
!! without (test_MOM_energetic_PBL_diags) and with (test_MOM_energetic_PBL_diags_rescaled) dimensional rescaling,
!! so that the unit conversions of the posted diagnostics are checked too.
!!
!! Two other drivers each run a test with checks that fail until known bugs in MOM_energetic_PBL.F90 are fixed:
!! test_bbl_tke (test_MOM_energetic_PBL_diags_bbl) checks the terms of the TKE budget of the bottom boundary layer
!! (#238 and #239), and test_opt_scale (test_MOM_energetic_PBL_diags_opt_rescaled,
!! with dimensional rescaling) checks the option diagnostics of EPBL_OPTIONS_DIFF = 2 (#240).
!!
!! Some known problems are not checked here.  The sensitivity calls for EPBL_OPTIONS_DIFF = 4 or 5
!! (MOM_energetic_PBL.F90 lines 815-826) start from the diffusivity that already includes the bottom boundary layer
!! diffusivity, recompute BBL_TKE without EPBL_BBL_USE_MSTAR or EPBL_BBL_EFFIC_BUG, and convert u_star_BBL with
!! H_to_Z, which is only right when the model is Boussinesq, and lines 592 and 596 set ePBL_BBL_effic to 0.2
!! without the scaling by L_to_Z**2 that energetic_PBL_init gives it.  The column solver of the bottom boundary
!! layer (ePBL_BBL_column) is not public, so there is no independent reference for those diagnostics.  The id
!! id_bflx_BBL (line 287) is never registered or posted, so there is no diagnostic of the bottom buoyancy flux to
!! check, and clear_ids only resets it.
module MOM_energetic_PBL_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : read_var, post_secs
use MOM_energetic_PBL, only : energetic_PBL_CS, energetic_PBL_end, ePBL_column_diags
use MOM_energetic_PBL_driver_tests, only : driver_result, set_up_state, run_driver, uniform_2d, eos_lines, dt_s, nz
use MOM_energetic_PBL_driver_tests, only : column_ref
use MOM_EOS, only : EOS_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_time_manager, only : time_type, set_time
use MOM_variables, only : thermo_var_ptrs
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_bbl_tests, collect_opt_scale_tests

real, parameter :: posted_rtol = 1.0e-6 !< The relative tolerance of the values in the file, which are written in
                                        !! single precision [nondim]
real, parameter :: ustar_mks = 0.012 !< The surface friction velocity [m s-1]
real, parameter :: bflux_mks = 1.0e-8 !< The surface buoyancy flux, which does not change the solution with the
                                     !! default constant mstar [m2 s-3]
real, parameter :: tke1_mks = 0.5 !< The TKE forcing of the top layer [J m-2]
real, parameter :: ustar_BBL_mks = 0.005 !< The bottom friction velocity [m s-1]
real, parameter :: BBL_loss_mks = 4.0e-5 !< The mean KE loss in the bottom boundary layer [m3 s-3]
!> The added note for the check of the source of TKE of the bottom boundary layer that #238
!! makes fail
character(len=*), parameter :: issue_units = " (#238: MOM_energetic_PBL.F90 line 786 adds " // &
    "BBL_TKE, the energy of the whole time step [R Z3 T-2 ~> J m-2], to diag_TKE_BBL, which is declared " // &
    "[R Z3 T-3 ~> W m-2] (line 489) and posted with RZ3_T3_to_W_m2 (line 885), so ePBL_BBL_TKE is dt times too large)"
!> The added note for the checks of the sinks of TKE of the bottom boundary layer that #239
!! makes fail
character(len=*), parameter :: issue_terms = " (#239: MOM_energetic_PBL.F90 lines 561-562 " // &
    "zero diag_TKE_BBL_mixing and diag_TKE_BBL_decay and lines 886-887 post them, but eCD%dTKE_BBL_mixing and " // &
    "eCD%dTKE_BBL_decay are never added to them, so ePBL_BBL_TKE_mixing and ePBL_BBL_TKE_decay are always 0)"
!> The added note for the checks of the option diagnostics that #240 makes fail
character(len=*), parameter :: issue_opt = " (#240: MOM_energetic_PBL.F90 lines 599-600 set " // &
    "SpV_scale1/2 = m_to_Z**3 * T_to_s**3 for answer dates before 20240101, the inverse of the " // &
    "Z_to_m**3 * s_to_T**3 that the main call uses (line 699), so the option diagnostics are wrong with rescaling)"

contains

!> Collect the test of the ePBL diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("ePBL diagnostics", test_diags) ]
end subroutine collect_tests

!> Collect the test of the TKE budget diagnostics of the bottom boundary layer, which has known bugs
!! (#238 and #239)
subroutine collect_bbl_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("ePBL bottom boundary layer TKE budget diagnostics", test_bbl_tke) ]
end subroutine collect_bbl_tests

!> Collect the test of the option diagnostics with EPBL_OPTIONS_DIFF = 2, which has a known bug with
!! dimensional rescaling (#240)
subroutine collect_opt_scale_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("ePBL option diagnostics for answer dates", test_opt_scale) ]
end subroutine collect_opt_scale_tests

!> Turn off every diagnostic of the ePBL control structure, the TKE budget and the extra calls of the column
!! solver for EPBL_OPTIONS_DIFF
subroutine clear_ids(CS)
  type(energetic_PBL_CS), intent(inout) :: CS !< The ePBL control structure

  CS%id_Kd_ePBL_col_by_col = -1
  CS%id_ML_depth = -1 ; CS%id_hML_depth = -1 ; CS%id_TKE_wind = -1 ; CS%id_TKE_mixing = -1
  CS%id_ustar_ePBL = -1 ; CS%id_bflx_ePBL = -1
  CS%id_TKE_MKE = -1 ; CS%id_TKE_conv = -1 ; CS%id_TKE_forcing = -1
  CS%id_TKE_mech_decay = -1 ; CS%id_TKE_conv_decay = -1
  CS%id_Mixing_Length = -1 ; CS%id_Velocity_Scale = -1
  CS%id_Kd_BBL = -1 ; CS%id_BBL_Mix_Length = -1 ; CS%id_BBL_Vel_Scale = -1
  CS%id_TKE_BBL = -1 ; CS%id_TKE_BBL_mixing = -1 ; CS%id_TKE_BBL_decay = -1
  CS%id_ustar_BBL = -1 ; CS%id_bflx_BBL = -1 ; CS%id_BBL_decay_scale = -1 ; CS%id_BBL_depth = -1
  CS%id_mstar_sfc = -1 ; CS%id_mstar_BBL = -1 ; CS%id_LA_mod = -1 ; CS%id_LA = -1 ; CS%id_mstar_LT = -1
  CS%id_opt_diff_Kd_ePBL = -1 ; CS%id_opt_maxdiff_Kd_ePBL = -1 ; CS%id_opt_diff_hML_depth = -1
  CS%TKE_diagnostics = .false.
  CS%options_diff = 0
end subroutine clear_ids

!> Run the driver on every column with the uniform forcing of these tests (a surface friction velocity of
!! 0.012 m s-1, a surface buoyancy flux of 1e-8 m2 s-3, 0.5 J m-2 of TKE forcing in the top layer, a bottom
!! friction velocity of 0.005 m s-1 and a mean KE loss of 4e-5 m3 s-3 in the bottom boundary layer)
subroutine run_forced(fx, CS, tv, res)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(energetic_PBL_CS), intent(inout) :: CS  !< The ePBL control structure
  type(thermo_var_ptrs),  intent(inout) :: tv  !< The thermodynamic state
  type(driver_result),    intent(out)   :: res !< The diffusivities and boundary layer depths in MKS units
  ! Local variables
  real, allocatable :: us(:,:), bf(:,:), tk(:,:) ! The friction velocity [m s-1], buoyancy flux [m2 s-3] and
                                                 ! TKE forcing [J m-2] at the surface
  real, allocatable :: ub(:,:), lo(:,:), ls(:,:) ! The bottom friction velocity [m s-1], and the mean KE loss
                                                 ! and the same divided by sqrt(Cd) [m3 s-3]
  real, allocatable :: td(:,:) ! The tidal dissipation [W m-2]

  call uniform_2d(fx, ustar_mks, us) ; call uniform_2d(fx, bflux_mks, bf) ; call uniform_2d(fx, tke1_mks, tk)
  call uniform_2d(fx, ustar_BBL_mks, ub) ; call uniform_2d(fx, BBL_loss_mks, lo) ; call uniform_2d(fx, 0.0, ls)
  call uniform_2d(fx, 0.0, td)
  call run_driver(fx, CS, tv, us, bf, res, tke1=tk, BBL_ustar=ub, BBL_loss=lo, BBL_loss_sqrtCd=ls, tidal_dis=td)
end subroutine run_forced

!> All of the diagnostics are registered with positive ids, the driver posts them without changing the
!! diffusivities or the boundary layer depths, and the posted values are those of the forcing, of the driver
!! and of the column solver.  The Langmuir turbulence diagnostics are registered when the module is initialized
!! with it, but the driver needs wave information that the fixture does not provide, so Langmuir turbulence is
!! turned off again before the driver runs, and the Langmuir number, the modified Langmuir number and the part of
!! mstar from Langmuir turbulence are then posted as zeros.  EPBL_OPTIONS_DIFF = 1 compares the original and the
!! incremental forms of the potential energy calculation, whose difference is checked against two calls of the
!! column solver.  The values of the TKE budget of the bottom boundary layer are checked in test_bbl_tke.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  type(energetic_PBL_CS) :: CS1, CS2 ! Copies of the control structure with the two settings of EPBL_OPTIONS_DIFF
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(ePBL_column_diags) :: eCD ! The column diagnostics of the column solver
  type(time_type) :: t_post ! The time of the posts, the end of the first output interval
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity [C ~> degC] and [S ~> ppt]
  type(driver_result) :: on, off ! The results with and without the diagnostics
  real, allocatable :: Kd_sfc(:,:,:) ! The diffusivity of the column solver [m2 s-1]
  real, allocatable :: vel(:,:,:)    ! The velocity scale of the column solver [m s-1]
  real, allocatable :: mlen(:,:,:)   ! The mixing length of the column solver [m]
  real, allocatable :: dKd(:,:,:)    ! The difference in the diffusivities of the two option settings [m2 s-1]
  real, allocatable :: dMLD(:,:)     ! The difference in the boundary layer depths of the two settings [m]
  real, allocatable :: mstar(:,:)    ! The mstar of the column solver [nondim]
  real, allocatable :: tke(:,:,:)    ! The terms of the TKE budget of the column solver [W m-2]
  real, allocatable :: vals(:), vals2(:), vals3(:) ! Values read from the file [various]
  real, allocatable :: kd_tot(:)     ! The diffusivity of the driver in the order of the file [m2 s-1]
  real, allocatable :: budget(:)     ! The sum of the posted terms of the surface TKE budget [W m-2]
  real, allocatable :: budget_mag(:) ! The sum of the magnitudes of the posted terms of the budget [W m-2]
  real :: Kd_col(nz+1), Kd_1(nz+1), Kd_2(nz+1) ! Column diffusivities [m2 s-1]
  real :: vel_col(nz+1), len_col(nz+1) ! The column velocity scale [m s-1] and mixing length [m]
  real :: MLD_col, MLD_1, MLD_2 ! Column boundary layer depths [m]
  real :: absf ! The Coriolis parameter of the first column [s-1]
  real :: kd_scale ! The largest diffusivity of the driver, a scale for absolute tolerances [m2 s-1]
  character(len=20) :: tke_names(7) ! The names of the diagnostics of the TKE budget
  integer :: i, j, is, ie, js, je, n, ncid, ierr

  call test_fixture_init(fx, "epbl_diags", ([character(len=80) :: eos_lines, 'F_0 = 1.0e-4', &
      'EPBL_BBL_EFFIC = 0.2', 'EPBL_OPTIONS_DIFF = 1', 'EPBL_LT = True', 'EPBL_LANGMUIR_SCHEME = RESCALE']))
  call set_up_state(fx, CS, EOS, tv, T3, S3, 0.05)
  call check(error, CS%id_Kd_ePBL_col_by_col > 0, more="Kd_ePBL_col_by_col is registered")
  call check(error, CS%id_ML_depth > 0, more="ePBL_h_ML is registered")
  call check(error, CS%id_hML_depth > 0, more="h_ML is registered")
  call check(error, CS%id_ustar_ePBL > 0, more="ePBL_ustar is registered")
  call check(error, CS%id_bflx_ePBL > 0, more="ePBL_bflx is registered")
  call check(error, CS%id_TKE_wind > 0, more="ePBL_TKE_wind is registered")
  call check(error, CS%id_TKE_MKE > 0, more="ePBL_TKE_MKE is registered")
  call check(error, CS%id_TKE_conv > 0, more="ePBL_TKE_conv is registered")
  call check(error, CS%id_TKE_forcing > 0, more="ePBL_TKE_forcing is registered")
  call check(error, CS%id_TKE_mixing > 0, more="ePBL_TKE_mixing is registered")
  call check(error, CS%id_TKE_mech_decay > 0, more="ePBL_TKE_mech_decay is registered")
  call check(error, CS%id_TKE_conv_decay > 0, more="ePBL_TKE_conv_decay is registered")
  call check(error, CS%id_Mixing_Length > 0, more="Mixing_Length is registered")
  call check(error, CS%id_Velocity_Scale > 0, more="Velocity_Scale is registered")
  call check(error, CS%id_mstar_sfc > 0, more="MSTAR is registered")
  call check(error, CS%id_Kd_BBL > 0, more="Kd_ePBL_BBL is registered")
  call check(error, CS%id_BBL_Mix_Length > 0, more="BBL_Mixing_Length is registered")
  call check(error, CS%id_BBL_Vel_Scale > 0, more="BBL_Velocity_Scale is registered")
  call check(error, CS%id_BBL_depth > 0, more="h_BBL is registered")
  call check(error, CS%id_ustar_BBL > 0, more="ePBL_ustar_BBL is registered")
  call check(error, CS%id_BBL_decay_scale > 0, more="BBL_decay_scale is registered")
  call check(error, CS%id_TKE_BBL > 0, more="ePBL_BBL_TKE is registered")
  call check(error, CS%id_TKE_BBL_mixing > 0, more="ePBL_BBL_TKE_mixing is registered")
  call check(error, CS%id_TKE_BBL_decay > 0, more="ePBL_BBL_TKE_decay is registered")
  call check(error, CS%id_mstar_BBL > 0, more="MSTAR_BBL is registered")
  call check(error, CS%id_LA > 0, more="LA is registered")
  call check(error, CS%id_LA_mod > 0, more="LA_MOD is registered")
  call check(error, CS%id_mstar_LT > 0, more="MSTAR_LT is registered")
  call check(error, CS%id_opt_diff_Kd_ePBL > 0, more="ePBL_opt_diff_Kd_ePBL is registered")
  call check(error, CS%id_opt_maxdiff_Kd_ePBL > 0, more="ePBL_opt_maxdiff_Kd_ePBL is registered")
  call check(error, CS%id_opt_diff_hML_depth > 0, more="ePBL_opt_diff_h_ML is registered")
  call check(error, CS%TKE_diagnostics, .true., more="the TKE budget is calculated when its diagnostics are requested")

  CS%use_LT = .false.
  t_post = set_time(post_secs)
  call enable_averaging(dt_s*fx%US%s_to_T, t_post, fx%diag)
  call run_forced(fx, CS, tv, on)

  ! The column solver on the same columns, with the TKE budget, and with the two settings of EPBL_OPTIONS_DIFF = 1
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  allocate(Kd_sfc(is:ie,js:je,nz+1), vel(is:ie,js:je,nz+1), mlen(is:ie,js:je,nz+1), dKd(is:ie,js:je,nz+1), &
           source=0.0)
  allocate(dMLD(is:ie,js:je), mstar(is:ie,js:je), tke(is:ie,js:je,7), source=0.0)
  CS1 = CS ; CS1%orig_PE_calc = .true.
  CS2 = CS ; CS2%orig_PE_calc = .false.
  do j=js,je ; do i=is,ie
    call column_ref(fx, CS, tv, i, j, ustar_mks, bflux_mks, tke1_mks, Kd_col, MLD_col, eCD_out=eCD, &
                    mixvel_mks=vel_col, mixlen_mks=len_col)
    Kd_sfc(i,j,:) = Kd_col(:) ; vel(i,j,:) = vel_col(:) ; mlen(i,j,:) = len_col(:)
    mstar(i,j) = eCD%mstar
    tke(i,j,1) = eCD%dTKE_wind ; tke(i,j,2) = eCD%dTKE_MKE ; tke(i,j,3) = eCD%dTKE_conv
    tke(i,j,4) = eCD%dTKE_forcing ; tke(i,j,5) = eCD%dTKE_mixing ; tke(i,j,6) = eCD%dTKE_mech_decay
    tke(i,j,7) = eCD%dTKE_conv_decay
    call column_ref(fx, CS1, tv, i, j, ustar_mks, bflux_mks, tke1_mks, Kd_1, MLD_1)
    call column_ref(fx, CS2, tv, i, j, ustar_mks, bflux_mks, tke1_mks, Kd_2, MLD_2)
    dKd(i,j,:) = Kd_1(:) - Kd_2(:) ; dMLD(i,j) = MLD_1 - MLD_2
  enddo ; enddo
  tke(:,:,:) = tke(:,:,:) * fx%US%RZ3_T3_to_W_m2

  call clear_ids(CS)
  call run_forced(fx, CS, tv, off)
  call disable_averaging(fx%diag)

  call check(error, any(on%Kd(is,js,2:nz) > 0.0) .and. (on%MLD1 > 0.0), .true., &
             more="the driver mixes and has a boundary layer")
  call check(error, on%BBLD1 > 0.0, .true., more="the bottom boundary layer has a depth")
  do j=js,je ; do i=is,ie
    call check_real_array(error, on%Kd(i,j,:), off%Kd(i,j,:), thr=0.0, &
                          more="diffusivity is unchanged by the diagnostics")
  enddo ; enddo
  do j=js,je
    call check_real_array(error, on%MLD(is:ie,j), off%MLD(is:ie,j), thr=0.0, &
                          more="boundary layer depth is unchanged by the diagnostics")
    call check_real_array(error, on%BBLD(is:ie,j), off%BBLD(is:ie,j), thr=0.0, &
                          more="bottom boundary layer depth is unchanged by the diagnostics")
  enddo

  ! Close the diagnostics, which writes the output, and read the posted values back.
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    kd_scale = maxval(abs(on%Kd(is:ie,js:je,:)))
    ! The forcing and the depths of the driver
    call check_posted(error, ncid, "ePBL_ustar", spread(ustar_mks, 1, (ie-is+1)*(je-js+1)))
    call check_posted(error, ncid, "ePBL_bflx", spread(bflux_mks, 1, (ie-is+1)*(je-js+1)))
    call check_posted(error, ncid, "ePBL_h_ML", pack(on%MLD(is:ie,js:je), .true.))
    call check_posted(error, ncid, "h_ML", pack(on%MLD(is:ie,js:je), .true.))
    call check_posted(error, ncid, "h_BBL", pack(on%BBLD(is:ie,js:je), .true.))
    call check_posted(error, ncid, "ePBL_ustar_BBL", spread(ustar_BBL_mks, 1, (ie-is+1)*(je-js+1)))
    ! The decay scale is the bottom friction velocity over TKE_DECAY_BBL (equal to TKE_DECAY here) times |f|.
    absf = 0.25*((abs(fx%G%CoriolisBu(is,js)) + abs(fx%G%CoriolisBu(is-1,js-1))) + &
                 (abs(fx%G%CoriolisBu(is,js-1)) + abs(fx%G%CoriolisBu(is-1,js)))) * fx%US%s_to_T
    call check_real(error, absf, 1.0e-4, thr=1.0e-12, more="the Coriolis parameter of the grid")
    call check_posted(error, ncid, "BBL_decay_scale", &
                      spread(ustar_BBL_mks / (CS%TKE_decay_BBL * absf), 1, (ie-is+1)*(je-js+1)))
    ! The surface boundary layer, from the column solver
    call check_posted(error, ncid, "Kd_ePBL_col_by_col", pack(Kd_sfc, .true.))
    call check_posted(error, ncid, "Velocity_Scale", pack(vel, .true.))
    call check_posted(error, ncid, "Mixing_Length", pack(mlen, .true.))
    call check_posted(error, ncid, "MSTAR", pack(mstar, .true.))
    tke_names(1) = "ePBL_TKE_wind" ; tke_names(2) = "ePBL_TKE_MKE" ; tke_names(3) = "ePBL_TKE_conv"
    tke_names(4) = "ePBL_TKE_forcing" ; tke_names(5) = "ePBL_TKE_mixing" ; tke_names(6) = "ePBL_TKE_mech_decay"
    tke_names(7) = "ePBL_TKE_conv_decay"
    do n=1,7
      call check_posted(error, ncid, trim(tke_names(n)), pack(tke(:,:,n), .true.))
    enddo
    call check(error, all(tke(:,:,1) > 0.0) .and. all(tke(:,:,4) > 0.0) .and. all(tke(:,:,5) < 0.0) .and. &
               all(tke(:,:,6) < 0.0) .and. all(tke(:,:,7) /= 0.0), .true., &
               more="the wind and forcing sources, the mixing and mechanical decay sinks and the convective decay "//&
               "of TKE are not zero")
    ! All of the TKE is used before it reaches the bottom of the water column, so the posted budget closes.  The
    ! sinks are negative, except that, as in MOM_bulk_mixed_layer, ePBL_TKE_conv_decay is the positive amount of
    ! the convective energy in ePBL_TKE_forcing (nstar times the TKE forcing) that is lost (nstar - nstar_FC).
    call read_tke_budget(error, ncid, tke_names, (ie-is+1)*(je-js+1), budget, budget_mag)
    if (allocated(budget)) &
      call check(error, count(abs(budget) > 2.0*posted_rtol*budget_mag), 0, more="the number of points where "//&
                 "the posted terms of the surface TKE budget, with ePBL_TKE_conv_decay counted as a loss, do not "//&
                 "add up to zero")
    ! The bottom boundary layer: its diffusivity is the part of the diffusivity of the driver that the surface
    ! boundary layer does not give, and it is at most von Karman's constant times the velocity scale times the
    ! mixing length, where both are positive.
    call read_var(ncid, "Kd_ePBL_col_by_col", vals, n)
    call read_var(ncid, "Kd_ePBL_BBL", vals2, i)
    kd_tot = pack(on%Kd(is:ie,js:je,:), .true.)
    call check(error, (n == size(kd_tot)) .and. (i == size(kd_tot)), .true., &
               more="the number of values of Kd_ePBL_col_by_col and Kd_ePBL_BBL in the file")
    if ((n == size(kd_tot)) .and. (i == size(kd_tot))) then
      call check(error, count(abs((vals + vals2) - kd_tot) > 2.0*posted_rtol*abs(kd_tot)), 0, &
                 more="the number of values of Kd_ePBL_col_by_col + Kd_ePBL_BBL that differ from the diffusivity")
      call check(error, any(vals2 > 0.0), .true., more="Kd_ePBL_BBL is positive somewhere")
      call read_var(ncid, "BBL_Velocity_Scale", vals, n)
      call read_var(ncid, "BBL_Mixing_Length", vals3, i)
      call check(error, (n == size(vals2)) .and. (i == size(vals2)), .true., &
                 more="the number of values of BBL_Velocity_Scale and BBL_Mixing_Length in the file")
      if ((n == size(vals2)) .and. (i == size(vals2))) then
        call check(error, count(vals2 > (1.0 + 4.0*posted_rtol) * (CS%vonKar * vals * vals3)), 0, &
                   more="the number of values of Kd_ePBL_BBL above vonKar * BBL_Velocity_Scale * BBL_Mixing_Length")
        call check(error, count((vals2 > 0.0) .and. ((vals <= 0.0) .or. (vals3 <= 0.0))), 0, &
                   more="the number of points with Kd_ePBL_BBL > 0 and no BBL velocity scale or mixing length")
      endif
    endif
    call check_posted(error, ncid, "MSTAR_BBL", spread(0.0, 1, (ie-is+1)*(je-js+1)))
    ! The TKE budget of the bottom boundary layer has known bugs, and is checked in test_bbl_tke.
    call check_in_file(error, ncid, "ePBL_BBL_TKE")
    call check_in_file(error, ncid, "ePBL_BBL_TKE_mixing")
    call check_in_file(error, ncid, "ePBL_BBL_TKE_decay")
    ! Langmuir turbulence is off, so its diagnostics are zero.
    call check_posted(error, ncid, "LA", spread(0.0, 1, (ie-is+1)*(je-js+1)))
    call check_posted(error, ncid, "LA_MOD", spread(0.0, 1, (ie-is+1)*(je-js+1)))
    call check_posted(error, ncid, "MSTAR_LT", spread(0.0, 1, (ie-is+1)*(je-js+1)))
    ! The differences between the original and incremental forms of the potential energy calculation
    call check_posted(error, ncid, "ePBL_opt_diff_Kd_ePBL", pack(dKd, .true.), atol=posted_rtol*kd_scale)
    call check_posted(error, ncid, "ePBL_opt_maxdiff_Kd_ePBL", pack(maxval(abs(dKd), dim=3), .true.), &
                      atol=posted_rtol*kd_scale)
    call check_posted(error, ncid, "ePBL_opt_diff_h_ML", pack(dMLD, .true.), atol=posted_rtol*on%MLD1)
    ierr = nf90_close(ncid)
  endif

  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
end subroutine test_diags

!> The source of TKE of the bottom boundary layer is EPBL_BBL_EFFIC times the reference density times the mean KE
!! loss in the bottom boundary layer, 0.2 * 1035 kg m-3 * 4e-5 m3 s-3 = 8.28e-3 W m-2 (MOM_energetic_PBL.F90 line
!! 732, without EPBL_BBL_USE_MSTAR or EPBL_BBL_EFFIC_BUG and without tidal dissipation), and all of it is used for
!! mixing or decays before it reaches the surface, as the bottom boundary layer is thinner than the water column,
!! so the posted mixing and decay terms are negative and add up to minus the source.  These checks fail until
!! #238 and #239 are fixed.
subroutine test_bbl_tke(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(time_type) :: t_post ! The time of the posts, the end of the first output interval
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity [C ~> degC] and [S ~> ppt]
  type(driver_result) :: res ! The result of the driver
  real, allocatable :: src(:), mix(:), dcy(:) ! The source, mixing and decay terms in the file [W m-2]
  real :: src_want ! The expected source of TKE of the bottom boundary layer [W m-2]
  real :: depth ! The depth of the water column [m]
  integer :: npts, n_src, n_mix, n_dcy, ncid, ierr
  character(len=160) :: msg ! The values at the first point, for the failure messages

  call test_fixture_init(fx, "epbl_diags_bbl", ([character(len=80) :: eos_lines, 'F_0 = 1.0e-4', &
      'EPBL_BBL_EFFIC = 0.2']))
  call set_up_state(fx, CS, EOS, tv, T3, S3, 0.05)
  call check(error, (CS%id_TKE_BBL > 0) .and. (CS%id_TKE_BBL_mixing > 0) .and. (CS%id_TKE_BBL_decay > 0), &
             .true., more="the TKE budget diagnostics of the bottom boundary layer are registered")
  call check(error, CS%TKE_diagnostics, .true., more="the TKE budget is calculated when its diagnostics are requested")
  call check(error, CS%ePBL_BBL_use_mstar .or. CS%BBL_effic_bug, .false., &
             more="the source of TKE is not scaled by mstar or by 1/sqrt(Cd)")
  t_post = set_time(post_secs)
  call enable_averaging(dt_s*fx%US%s_to_T, t_post, fx%diag)
  call run_forced(fx, CS, tv, res)
  call disable_averaging(fx%diag)
  depth = real(nz) * 10.0
  call check(error, (res%BBLD1 > 0.0) .and. (res%BBLD1 < depth), .true., &
             more="the bottom boundary layer is thinner than the water column")

  src_want = (CS%ePBL_BBL_effic * fx%US%Z_to_L**2) * (fx%GV%Rho0 * fx%US%R_to_kg_m3) * BBL_loss_mks
  call check_real(error, src_want, 0.2 * 1035.0 * 4.0e-5, thr=1.0e-12, rel=.true., &
                  more="the expected source of TKE of the bottom boundary layer is 8.28e-3 W m-2")

  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    npts = (fx%G%iec - fx%G%isc + 1) * (fx%G%jec - fx%G%jsc + 1)
    call read_var(ncid, "ePBL_BBL_TKE", src, n_src)
    call read_var(ncid, "ePBL_BBL_TKE_mixing", mix, n_mix)
    call read_var(ncid, "ePBL_BBL_TKE_decay", dcy, n_dcy)
    call check(error, (n_src == npts) .and. (n_mix == npts) .and. (n_dcy == npts), .true., &
               more="the number of values of the TKE budget diagnostics of the bottom boundary layer in the file")
    if ((n_src == npts) .and. (n_mix == npts) .and. (n_dcy == npts)) then
      write(msg, '(3(a,es12.5))') "; at the first point the file has source ", src(1), ", mixing ", mix(1), &
                                  " and decay ", dcy(1)
      call check(error, count(abs(src - src_want) > posted_rtol*src_want), 0, &
                 more="the number of values of ePBL_BBL_TKE that differ from EPBL_BBL_EFFIC * Rho0 * "// &
                 "BBL_meanKE_loss = 8.28e-3 W m-2"//trim(msg)//issue_units)
      call check(error, count(mix >= 0.0), 0, &
                 more="the number of values of ePBL_BBL_TKE_mixing that are not negative"//trim(msg)//issue_terms)
      call check(error, count(dcy >= 0.0), 0, &
                 more="the number of values of ePBL_BBL_TKE_decay that are not negative"//trim(msg)//issue_terms)
      call check(error, count(abs((mix + dcy) + src_want) > 2.0*posted_rtol*src_want), 0, &
                 more="the number of values of ePBL_BBL_TKE_mixing + ePBL_BBL_TKE_decay that differ from "// &
                 "-EPBL_BBL_EFFIC * Rho0 * BBL_meanKE_loss"//trim(msg)//issue_terms)
    endif
    ierr = nf90_close(ncid)
  endif

  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
end subroutine test_bbl_tke

!> With EPBL_OPTIONS_DIFF = 2, the option diagnostics are the differences between the column solutions with the
!! answer dates 20181231 and 20240101, which only change how cube roots are taken and so agree to roundoff.  The
!! posted differences are checked against two calls of the column solver that convert the specific volume over
!! the time step as the main call of the driver does for each answer date (line 699).  The driver of this test
!! uses dimensional rescaling, and the checks fail until #240 is fixed.
subroutine test_opt_scale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(energetic_PBL_CS) :: CS ! The ePBL control structure
  type(energetic_PBL_CS) :: CS1, CS2 ! Copies of the control structure with the two answer dates
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(time_type) :: t_post ! The time of the posts, the end of the first output interval
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity [C ~> degC] and [S ~> ppt]
  type(driver_result) :: res ! The result of the driver
  real, allocatable :: dKd(:,:,:) ! The difference in the diffusivities of the two answer dates [m2 s-1]
  real, allocatable :: dMLD(:,:)  ! The difference in the boundary layer depths of the two answer dates [m]
  real :: Kd_1(nz+1), Kd_2(nz+1)  ! Column diffusivities [m2 s-1]
  real :: MLD_1, MLD_2            ! Column boundary layer depths [m]
  real :: kd_scale ! The largest diffusivity of the driver, a scale for the absolute tolerances [m2 s-1]
  integer :: i, j, is, ie, js, je, ncid, ierr

  call test_fixture_init(fx, "epbl_diags_opt", ([character(len=80) :: eos_lines, 'F_0 = 1.0e-4', &
      'EPBL_OPTIONS_DIFF = 2']))
  call set_up_state(fx, CS, EOS, tv, T3, S3, 0.05)
  call check(error, (CS%id_opt_diff_Kd_ePBL > 0) .and. (CS%id_opt_maxdiff_Kd_ePBL > 0) .and. &
             (CS%id_opt_diff_hML_depth > 0), .true., more="the option diagnostics are registered")
  call check(error, CS%answer_date >= 20240101, .true., more="the default answer date is 20240101 or later")
  t_post = set_time(post_secs)
  call enable_averaging(dt_s*fx%US%s_to_T, t_post, fx%diag)
  call run_forced(fx, CS, tv, res)
  call disable_averaging(fx%diag)
  call check(error, res%MLD1 > 0.0, .true., more="the driver has a boundary layer")

  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  allocate(dKd(is:ie,js:je,nz+1), dMLD(is:ie,js:je), source=0.0)
  CS1 = CS ; CS1%answer_date = 20181231
  CS2 = CS ; CS2%answer_date = 20240101
  do j=js,je ; do i=is,ie
    call column_ref(fx, CS1, tv, i, j, ustar_mks, bflux_mks, tke1_mks, Kd_1, MLD_1)
    call column_ref(fx, CS2, tv, i, j, ustar_mks, bflux_mks, tke1_mks, Kd_2, MLD_2)
    dKd(i,j,:) = Kd_1(:) - Kd_2(:) ; dMLD(i,j) = MLD_1 - MLD_2
  enddo ; enddo
  kd_scale = maxval(abs(res%Kd(is:ie,js:je,:)))

  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call check_posted(error, ncid, "ePBL_opt_diff_Kd_ePBL", pack(dKd, .true.), atol=posted_rtol*kd_scale, &
                      note=issue_opt)
    call check_posted(error, ncid, "ePBL_opt_maxdiff_Kd_ePBL", pack(maxval(abs(dKd), dim=3), .true.), &
                      atol=posted_rtol*kd_scale, note=issue_opt)
    call check_posted(error, ncid, "ePBL_opt_diff_h_ML", pack(dMLD, .true.), atol=posted_rtol*res%MLD1, &
                      note=issue_opt)
    ierr = nf90_close(ncid)
  endif

  call energetic_PBL_end(CS)
  call test_fixture_end(fx)
end subroutine test_opt_scale

!> Read the seven terms of the surface TKE budget from the file and return their sum, with the convective decay
!! counted as a loss, and the sum of their magnitudes.  The sums are not allocated if a term cannot be read.
subroutine read_tke_budget(error, ncid, names, npts, budget, budget_mag)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,                intent(in)  :: ncid     !< The netCDF file
  character(len=*),       intent(in)  :: names(7) !< The names of the wind, MKE, convective, forcing, mixing,
                                                  !! mechanical decay and convective decay terms
  integer,                intent(in)  :: npts     !< The number of points of the computational domain
  real, allocatable,      intent(out) :: budget(:)     !< The sum of the terms [W m-2]
  real, allocatable,      intent(out) :: budget_mag(:) !< The sum of the magnitudes of the terms [W m-2]
  ! Local variables
  real, allocatable :: vals(:) ! The values of a term in the file [W m-2]
  real, allocatable :: sum_t(:), mag_t(:) ! The running sums of the terms and of their magnitudes [W m-2]
  integer :: n, m ! A term and the number of values in the file

  allocate(sum_t(npts), mag_t(npts), source=0.0)
  do n=1,7
    call read_var(ncid, trim(names(n)), vals, m)
    call check(error, m, npts, more="the number of values of "//trim(names(n))//" in the file")
    if (m /= npts) return
    if (n == 7) then
      sum_t(:) = sum_t(:) - vals(:)
    else
      sum_t(:) = sum_t(:) + vals(:)
    endif
    mag_t(:) = mag_t(:) + abs(vals(:))
  enddo
  budget = sum_t ; budget_mag = mag_t
end subroutine read_tke_budget

!> Check that a diagnostic is in the output file
subroutine check_in_file(error, ncid, name)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: name !< The name of the diagnostic
  real, allocatable :: vals(:) ! The values in the file [a]
  integer :: n ! The number of values in the file

  call read_var(ncid, name, vals, n)
  call check(error, n > 0, more="the requested diagnostic "//trim(name)//" is in the file")
end subroutine check_in_file

!> Check that the values of a diagnostic of the computational domain in the file, which has single precision, are
!! within a relative tolerance of posted_rtol, plus an optional absolute tolerance, of the expected values at
!! every point
subroutine check_posted(error, ncid, name, want, atol, note)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,                    intent(in) :: ncid    !< The netCDF file
  character(len=*),           intent(in) :: name    !< The name of the diagnostic
  real,                       intent(in) :: want(:) !< The expected values in the order of the file [a]
  real,             optional, intent(in) :: atol    !< An absolute tolerance [a]
  character(len=*), optional, intent(in) :: note    !< Text added to the end of a failure message
  ! Local variables
  real, allocatable :: vals(:) ! The values in the file [a]
  real :: abs_tol ! The absolute tolerance [a]
  character(len=:), allocatable :: tail ! The text added to the end of a failure message
  character(len=80) :: first ! The values at the first point that differs
  integer :: n, m ! The number of values in the file and the index of the first value that differs

  tail = "" ; if (present(note)) tail = note
  abs_tol = 0.0 ; if (present(atol)) abs_tol = atol
  call read_var(ncid, name, vals, n)
  call check(error, n, size(want), more="the number of values of "//trim(name)//" in the file"//tail)
  if (n /= size(want)) return
  first = ""
  do m=1,n ; if (abs(vals(m) - want(m)) > posted_rtol*abs(want(m)) + abs_tol) then
    write(first, '(a,es14.7,a,es14.7)') " (first: ", vals(m), " in the file, expected ", want(m)
    first = trim(first)//")"
    exit
  endif ; enddo
  call check(error, count(abs(vals - want) > posted_rtol*abs(want) + abs_tol), 0, &
             more="the number of values of "//trim(name)//" in the file that differ from the expected values"// &
             trim(first)//tail)
end subroutine check_posted

end module MOM_energetic_PBL_diags_tests
