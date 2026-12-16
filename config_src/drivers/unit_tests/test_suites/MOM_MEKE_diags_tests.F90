! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the mesoscale eddy kinetic energy (MEKE) parameterization.
!!
!! A driver that runs one of these tests requests every diagnostic that the module registers, so that the registration
!! and the posting of the diagnostics are exercised.  FMS stops a program that registers a requested diagnostic twice,
!! so each driver has a single test, and MEKE is initialized once, with every term of the energy equation active.
!! The test steps the state of run_full_scenario twice with averaging enabled, so that the diagnostics are sent to
!! the diagnostic manager, then checks that the results do not depend on whether the diagnostics are requested, by
!! turning the ids off for a second run.  The diagnostic manager is then closed, which writes the posted values to
!! the file unit_test_diags.nc, and these are read back and compared with the model state.  The diag_table that the
!! test fixture writes asks for instantaneous values, so the file holds the values of the last post, after the
!! second step.
!!
!! The four drivers run the same scenario in different ways:
!!  - test_MOM_MEKE_diags allocates the field of the biharmonic friction source in the test (bug #79), and checks
!!    that every diagnostic is registered.
!!  - test_MOM_MEKE_diags_rescaled runs with dimensional rescaling, so that a wrong conversion factor in a
!!    registration changes the values in the file, and does not allocate that field, as in a model run, so it
!!    checks the effects of bug #79 on the diagnostics.
!!  - test_MOM_MEKE_diags_oldlscale uses the old formula for the mixing length (MEKE_OLD_LSCALE = True).
!!  - test_MOM_MEKE_diags_gmalt uses the alternative form of the GM source (MEKE_GM_SRC_ALT = True), and checks the
!!    source from the GM scheme that is posted in that case.
module MOM_MEKE_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : read_var, post_secs
use MOM_MEKE, only : MEKE_CS
use MOM_MEKE_tests, only : meke_state, setup_meke, end_meke, run_full_scenario, full_lines
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real_array
use MOM_time_manager, only : time_type, set_time
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_rescaled_tests, collect_old_lscale_tests, collect_gm_alt_tests
public :: requested_diagnostics

integer, parameter :: n_ids = 27 !< The number of diagnostics that MEKE_init can register
character(len=20), parameter :: diag_names(n_ids) = [ character(len=20) :: &
    'MEKE', 'MEKE_Ue', 'MEKE_KH', 'MEKE_src', 'MEKE_src_adv', 'MEKE_src_mom_K4', 'MEKE_src_btm_drag', &
    'MEKE_src_GM', 'MEKE_src_mom_lp', 'MEKE_src_mom_bh', 'MEKE_Ub', 'MEKE_Ut', 'MEKE_GM_src', 'MEKE_mom_src', &
    'MEKE_mom_src_bh', 'MEKE_GME_snk', 'MEKE_decay', 'KHMEKE_u', 'KHMEKE_v', 'MEKE_KU', 'MEKE_AU', &
    'MEKE_Le', 'MEKE_gamma_b', 'MEKE_gamma_t', 'MEKE_Lrhines', 'MEKE_Leady', 'MEKE_equilibrium' ] !< The names
                       !! of the diagnostics, in the order of the ids that get_ids returns
real, parameter :: posted_rtol = 1.0e-6 !< The tolerance of the values in the file, which are written in single
                       !! precision, relative to the expected values [nondim]
real, parameter :: gm_coef = 0.5 !< MEKE_GMCOEFF in full_lines [nondim]
real, parameter :: fr_coef = 0.2 !< MEKE_FRCOEFF in full_lines [nondim]
real, parameter :: bh_coef = 0.3 !< MEKE_BHFRCOEFF in full_lines [nondim]

contains

!> Collect the test of the diagnostics, with the workaround for bug #79
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("MEKE diagnostics", test_diagnostics) ]
end subroutine collect_tests

!> Collect the test of the diagnostics as in a model run, for a driver with dimensional rescaling
subroutine collect_rescaled_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("MEKE diagnostics without the workaround for bug #79", test_diagnostics_model_run) ]
end subroutine collect_rescaled_tests

!> Collect the test of the diagnostics with the old formula for the mixing length
subroutine collect_old_lscale_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("MEKE diagnostics with the old mixing length", test_diagnostics_old_lscale) ]
end subroutine collect_old_lscale_tests

!> Collect the test of the diagnostics with the alternative form of the GM source
subroutine collect_gm_alt_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("MEKE diagnostics with the alternative GM source (bug #193)", test_diagnostics_gm_alt) ]
end subroutine collect_gm_alt_tests

!> The diagnostics that a driver requests: every diagnostic that MEKE_init can register
function requested_diagnostics() result(fields)
  character(len=60) :: fields(n_ids) !< The diagnostics, as module:field
  integer :: n

  do n=1,n_ids ; fields(n) = 'ocean_model:'//trim(diag_names(n)) ; enddo
end function requested_diagnostics

!> The diagnostic ids of a MEKE control structure, in a list
function get_ids(CS) result(ids)
  type(MEKE_CS), intent(in) :: CS !< The MEKE control structure
  integer :: ids(n_ids) !< The diagnostic ids

  ids = [ CS%id_MEKE, CS%id_Ue, CS%id_Kh, CS%id_src, CS%id_src_adv, CS%id_src_mom_K4, CS%id_src_btm_drag, &
          CS%id_src_GM, CS%id_src_mom_lp, CS%id_src_mom_bh, CS%id_Ub, CS%id_Ut, CS%id_GM_src, CS%id_mom_src, &
          CS%id_mom_src_bh, CS%id_GME_snk, CS%id_decay, CS%id_KhMEKE_u, CS%id_KhMEKE_v, CS%id_Ku, CS%id_Au, &
          CS%id_Le, CS%id_gamma_b, CS%id_gamma_t, CS%id_Lrhines, CS%id_Leady, CS%id_MEKE_equilibrium ]
end function get_ids

!> Set the diagnostic ids of a MEKE control structure from a list
subroutine set_ids(CS, ids)
  type(MEKE_CS), intent(inout) :: CS !< The MEKE control structure
  integer,       intent(in)    :: ids(n_ids) !< The diagnostic ids

  CS%id_MEKE = ids(1) ; CS%id_Ue = ids(2) ; CS%id_Kh = ids(3) ; CS%id_src = ids(4) ; CS%id_src_adv = ids(5)
  CS%id_src_mom_K4 = ids(6) ; CS%id_src_btm_drag = ids(7) ; CS%id_src_GM = ids(8) ; CS%id_src_mom_lp = ids(9)
  CS%id_src_mom_bh = ids(10) ; CS%id_Ub = ids(11) ; CS%id_Ut = ids(12) ; CS%id_GM_src = ids(13)
  CS%id_mom_src = ids(14) ; CS%id_mom_src_bh = ids(15) ; CS%id_GME_snk = ids(16) ; CS%id_decay = ids(17)
  CS%id_KhMEKE_u = ids(18) ; CS%id_KhMEKE_v = ids(19) ; CS%id_Ku = ids(20) ; CS%id_Au = ids(21) ; CS%id_Le = ids(22)
  CS%id_gamma_b = ids(23) ; CS%id_gamma_t = ids(24) ; CS%id_Lrhines = ids(25) ; CS%id_Leady = ids(26)
  CS%id_MEKE_equilibrium = ids(27)
end subroutine set_ids

!> Every diagnostic is registered, the diagnostics do not change the results, and the posted values agree with the
!! model state.  The field of the biharmonic friction source is allocated in run_full_scenario (bug #79).
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures
  integer :: ids(n_ids) ! The diagnostic ids of the control structure
  integer :: n ! The index of a diagnostic

  call setup_meke(fx, st, "meke_diags", full_lines())
  ids = get_ids(st%CS)
  ! Known bug #79: MEKE_mom_src_bh is not registered, as MEKE_init only registers it if the field that it posts is
  ! allocated, and MEKE_alloc_register_restart reads the parameter "MEKE_bhFRCOEFF" where MEKE_init reads
  ! "MEKE_BHFRCOEFF", so it does not allocate that field.  The check of this diagnostic fails until the bug is fixed.
  do n=1,n_ids
    if (n == 15) then
      call check(error, ids(n) > 0, more="the diagnostic "//trim(diag_names(n))//" is registered (bug #79)")
    else
      call check(error, ids(n) > 0, more="the diagnostic "//trim(diag_names(n))//" is registered")
    endif
  enddo
  call run_and_check_posted(error, fx, st, .true.)
  call end_meke(fx, st)
end subroutine test_diagnostics

!> The diagnostics as in a model run, in which the field of the biharmonic friction source is not allocated
!! (bug #79), so that the biharmonic part of the friction source is not used, but the Laplacian part is.  The posted
!! values agree with the model state, which a driver with dimensional rescaling uses to check the conversions.
subroutine test_diagnostics_model_run(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures

  call setup_meke(fx, st, "meke_diags_model_run", full_lines())
  ! Known bug #79: MEKE_alloc_register_restart reads the parameter "MEKE_bhFRCOEFF" where MEKE_init reads
  ! "MEKE_BHFRCOEFF", so it does not allocate the field of the biharmonic friction source, although
  ! MEKE_BHFRCOEFF = 0.3.  This check fails until the bug is fixed.
  call check(error, allocated(st%MEKE%mom_src_bh), &
             more="MEKE_alloc_register_restart allocates mom_src_bh for MEKE_BHFRCOEFF = 0.3 (bug #79)")
  call run_and_check_posted(error, fx, st, .false.)
  call end_meke(fx, st)
end subroutine test_diagnostics_model_run

!> The diagnostics with the old formula for the mixing length, which is the grid spacing of 100 km.  The posted
!! values agree with the model state.
subroutine test_diagnostics_old_lscale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures

  call setup_meke(fx, st, "meke_diags_old_lscale", ([ character(len=80) :: full_lines(), 'MEKE_OLD_LSCALE = True' ]))
  call check(error, st%CS%use_old_lscale, more="the old formula for the mixing length is used")
  ! With the old formula, MEKE_lengthScales_0d does not set the Rhines and Eady length scales, so MEKE_Lrhines and
  ! MEKE_Leady are posted from arrays that are not set (bug #191).  Their values are not deterministic, so they
  ! are not checked.
  call run_and_check_posted(error, fx, st, .true., lmix_m=1.0e5)
  call end_meke(fx, st)
end subroutine test_diagnostics_old_lscale

!> The diagnostics with the alternative form of the GM source, which divides the GM energy rate by the depth of the
!! water column times the reference density, bounded below by MEKE_MIN_DEPTH_TOT, rather than by the mass of the
!! column.  For the fixture these are the same, so the source from the GM scheme that is posted is the same as with
!! the default form.  The posted values agree with the model state.
subroutine test_diagnostics_gm_alt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(meke_state), target :: st ! The model state and control structures

  call setup_meke(fx, st, "meke_diags_gm_alt", ([ character(len=80) :: full_lines(), 'MEKE_GM_SRC_ALT = True' ]))
  call check(error, st%CS%GM_src_alt, more="the alternative form of the GM source is used")
  call run_and_check_posted(error, fx, st, .true., gm_alt=.true.)
  call end_meke(fx, st)
end subroutine test_diagnostics_gm_alt

!> Run the scenario with the diagnostics and without them, check that the results are the same, close the
!! diagnostics, and check the values in the file against the model state.
subroutine run_and_check_posted(error, fx, st, alloc_bh, lmix_m, gm_alt)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(meke_state),        intent(inout) :: st !< The model state and control structures, after setup_meke
  logical,                 intent(in)    :: alloc_bh !< If true, the field of the biharmonic friction source is
                                                     !! allocated by the test (bug #79)
  real,          optional, intent(in)    :: lmix_m   !< The expected mixing length at every point [m]
  logical,       optional, intent(in)    :: gm_alt   !< If true, the alternative form of the GM source is used
  ! Local variables
  type(time_type) :: t_post ! The time at the end of the averaging interval, the end of the first output interval
  integer :: ids(n_ids) ! The diagnostic ids of the control structure, to restore after the run without them
  real, allocatable :: res_on(:), res_off(:) ! The results with and without the diagnostics [various]
  integer :: ncid, ierr ! The netCDF file and a netCDF error

  ids = get_ids(st%CS)
  t_post = set_time(post_secs)
  ! The averaging interval of 4000 s is the two steps of 2000 s of run_full_scenario.
  call enable_averaging(4.0e3, t_post, fx%diag)
  call run_full_scenario(fx, st, res_on, alloc_bh=alloc_bh)
  call set_ids(st%CS, spread(-1, 1, n_ids))
  call run_full_scenario(fx, st, res_off, alloc_bh=alloc_bh)
  call set_ids(st%CS, ids)
  call disable_averaging(fx%diag)
  call check_real_array(error, res_on, res_off, thr=0.0, more="results are unchanged by the diagnostics")
  call check(error, maxval(abs(res_on)) > 0.0, more="the results are not zero")

  ! Close the diagnostics, which writes the output, and read it back.  The state after the run without the
  ! diagnostics is the same as after the run with them, as checked above.
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr /= nf90_noerr) return
  call check_posted_state(error, ncid, fx, st, ids, res_on, lmix_m, gm_alt)
  ierr = nf90_close(ncid)
end subroutine run_and_check_posted

!> Check the values of the diagnostics in the file, which are those after the second step, against the model state.
!! The energy, the eddy velocity, the diffusivity, the viscosities and the mixing length are those of the state.  The
!! energy rates are the fields that run_full_scenario sets.  The sources of MEKE from the GM scheme and from the
!! Laplacian and biharmonic friction are reduced by the same damping factor, which is taken from the source from the
!! GM scheme, or from the Laplacian friction with the alternative form of the GM source, and must be between 0 and 1.
subroutine check_posted_state(error, ncid, fx, st, ids, res, lmix_m, gm_alt)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,                 intent(in) :: ncid !< The netCDF file
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  type(meke_state),        intent(in) :: st   !< The model state and control structures, after the scenario
  integer,                 intent(in) :: ids(n_ids) !< The diagnostic ids
  real,                    intent(in) :: res(:) !< The energy [m2 s-2], diffusivity [m2 s-1], viscosities
                                              !! [m2 s-1] and [m4 s-1] and length [m] after the second step
  real,          optional, intent(in) :: lmix_m !< The expected mixing length at every point [m]
  logical,       optional, intent(in) :: gm_alt !< If true, the alternative form of the GM source is used, so the
                                              !! damping factor is taken from the source from the Laplacian friction,
                                              !! which needs the field of the biharmonic friction source (bug #79)
  ! Local variables
  real, allocatable :: gm_w(:), mom_w(:), bh_w(:), gme_w(:) ! The energy rates that run_full_scenario sets [W m-2]
  real, allocatable :: mass(:)         ! The mass of the water column [kg m-2]
  real, allocatable :: src_GM(:)       ! The source from the GM scheme in the file [m2 s-3]
  real, allocatable :: src_lp(:)       ! The source from the Laplacian friction in the file [m2 s-3]
  real, allocatable :: damp(:)         ! The mean damping factor of the sources [nondim]
  real, allocatable :: vals(:)         ! Values read from the file [various]
  real :: w_to_int ! The conversion of W m-2 to the internal units [R Z L2 T-3 W-1 m2 ~> 1]
  logical :: alt ! True if the alternative form of the GM source is used
  integer :: npts, n, k, is, ie, js, je

  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  npts = (ie - is + 1) * (je - js + 1)
  alt = .false. ; if (present(gm_alt)) alt = gm_alt
  ! Every point of the fixture grid is ocean, so no value in the file is masked.
  call check(error, all(fx%G%mask2dT(is:ie,js:je) > 0.0), more="every point of the grid is ocean")

  ! Every diagnostic that is registered is in the file.
  do n=1,n_ids ; if (ids(n) > 0) then
    call read_var(ncid, trim(diag_names(n)), vals, k)
    call check(error, k > 0, more="the registered diagnostic "//trim(diag_names(n))//" is in the file")
  endif ; enddo

  call check(error, size(res), 5*npts, more="the results have the energy, diffusivity, viscosities and length")
  if (size(res) /= 5*npts) return
  call check_posted(error, ncid, "MEKE", res(1:npts))
  call check_posted(error, ncid, "MEKE_Ue", sqrt(2.0*res(1:npts)))
  call check_posted(error, ncid, "MEKE_KH", res(npts+1:2*npts))
  call check_posted(error, ncid, "MEKE_KU", res(2*npts+1:3*npts))
  call check_posted(error, ncid, "MEKE_AU", res(3*npts+1:4*npts))
  call check_posted(error, ncid, "MEKE_Le", res(4*npts+1:5*npts))
  if (present(lmix_m)) then
    call check_posted(error, ncid, "MEKE_Le", spread(lmix_m, 1, npts))
  endif

  ! The energy rates, converted with the inverse of the conversion in run_full_scenario
  w_to_int = fx%US%W_m2_to_RZ3_T3 * fx%US%Z_to_L**2
  gm_w = pack(st%MEKE%GM_src(is:ie,js:je), .true.) / w_to_int
  mom_w = pack(st%MEKE%mom_src(is:ie,js:je), .true.) / w_to_int
  gme_w = pack(st%MEKE%GME_snk(is:ie,js:je), .true.) / w_to_int
  if (allocated(st%MEKE%mom_src_bh)) then
    bh_w = pack(st%MEKE%mom_src_bh(is:ie,js:je), .true.) / w_to_int
  else
    allocate(bh_w(npts), source=0.0)
  endif
  call check_posted(error, ncid, "MEKE_GM_src", gm_w)
  call check_posted(error, ncid, "MEKE_mom_src", mom_w)
  call check_posted(error, ncid, "MEKE_GME_snk", gme_w)
  if (ids(15) > 0) call check_posted(error, ncid, "MEKE_mom_src_bh", bh_w)

  ! The sources per unit mass, which the damping of the first stage of the Strang splitting reduces
  allocate(mass(npts), source=0.0)
  do k=1,fx%GV%ke
    mass(:) = mass(:) + pack(st%h(is:ie,js:je,k), .true.) * fx%GV%H_to_kg_m2
  enddo
  if (alt) then
    ! With the alternative form of the GM source, the damping factor is taken from the source from the Laplacian
    ! friction, and the source from the GM scheme is checked with it.  For the fixture the depth of the water column,
    ! 1000 m, is more than MEKE_MIN_DEPTH_TOT, and the depth times the reference density is the mass of the column.
    if (.not.allocated(st%MEKE%mom_src_bh)) then
      call check(error, .false., more="the alternative GM source is checked with the field of the biharmonic "//&
                 "friction source allocated")
      return
    endif
    call read_var(ncid, "MEKE_src_mom_lp", src_lp, n)
    call check(error, n, npts, more="the number of values of MEKE_src_mom_lp in the file")
    if (n /= npts) return
    damp = src_lp / (-fr_coef * (mom_w - bh_w) / mass)
    call check(error, all((damp > 0.0) .and. (damp <= 1.0)), &
               more="the damping factor of the sources, from MEKE_src_mom_lp, is between 0 and 1")
    ! Known bug #193: with MEKE_GM_SRC_ALT = True, step_forward_MEKE sets src_GM to zero and only calculates it
    ! for the default form of the GM source, so MEKE_src_GM is posted as zero although the GM source is applied to
    ! MEKE.  This check fails until the bug is fixed.
    call check_posted(error, ncid, "MEKE_src_GM", -gm_coef * (gm_w / mass) * damp, note=" (bug #193)")
    call check_posted(error, ncid, "MEKE_src_mom_bh", -bh_coef * (bh_w / mass) * damp)
    return
  endif
  call read_var(ncid, "MEKE_src_GM", src_GM, n)
  call check(error, n, npts, more="the number of values of MEKE_src_GM in the file")
  if (n /= npts) return
  damp = src_GM / (-gm_coef * gm_w / mass)
  call check(error, all((damp > 0.0) .and. (damp <= 1.0)), &
             more="the damping factor of the sources, from MEKE_src_GM, is between 0 and 1")
  ! Known bug #79: without the workaround, mom_src_bh is not allocated and MEKE_src_mom_lp is posted as zero, although
  ! the Laplacian part of the friction source is applied to MEKE.  The check fails until the bug is fixed.
  if (allocated(st%MEKE%mom_src_bh)) then
    call check_posted(error, ncid, "MEKE_src_mom_lp", -fr_coef * ((mom_w - bh_w) / mass) * damp)
  else
    call check_posted(error, ncid, "MEKE_src_mom_lp", -fr_coef * (mom_w / mass) * damp, note=" (bug #79)")
  endif
  call check_posted(error, ncid, "MEKE_src_mom_bh", -bh_coef * (bh_w / mass) * damp)
end subroutine check_posted_state

!> Check that the values of a diagnostic of the computational domain in the file, which has single precision, are
!! within a relative tolerance of posted_rtol of the expected values at every point
subroutine check_posted(error, ncid, name, want, note)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,                    intent(in) :: ncid    !< The netCDF file
  character(len=*),           intent(in) :: name    !< The name of the diagnostic
  real,                       intent(in) :: want(:) !< The expected values in the order of the file [a]
  character(len=*), optional, intent(in) :: note    !< Text added to the end of a failure message
  ! Local variables
  real, allocatable :: vals(:) ! The values in the file [a]
  character(len=:), allocatable :: tail ! The text added to the end of a failure message
  integer :: n ! The number of values in the file

  tail = "" ; if (present(note)) tail = note
  call read_var(ncid, name, vals, n)
  call check(error, n, size(want), more="the number of values of "//trim(name)//" in the file"//tail)
  if (n /= size(want)) return
  call check(error, count(abs(vals - want) > posted_rtol*abs(want)), 0, &
             more="the number of values of "//trim(name)//" in the file that differ from the expected values"//tail)
end subroutine check_posted

end module MOM_MEKE_diags_tests
