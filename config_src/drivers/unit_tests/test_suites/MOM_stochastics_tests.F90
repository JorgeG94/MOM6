! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the stochastic physics interface, MOM_stochastics.
!!
!! The stochastic physics library is not part of the unit test build, which links the stub of the library in
!! config_src/external/stochastic_physics.  The stub stops with an error if the stochastic kinetic energy backscatter
!! (DO_SKEB), SPPT or ePBL perturbations are requested, so the initialization of those cannot be tested, and the
!! patterns of the random numbers are supplied by the tests.  The control structure of the module is public, so the
!! tests fill in what the initialization would, and call apply_skeb with prescribed patterns.
!!
!! The tests check that the initialization without stochastic schemes sets up nothing but the diagnostics and the
!! tapers, that the stochastic velocity increment of SKEB is the curl of a streamfunction proportional to the
!! square root of the dissipation and the prescribed pattern, both for a uniform dissipation (also when it is smoothed
!! by either version of the filter) and for a dissipation, pattern and tapers that vary in both directions, compared
!! with the streamfunction, its differences and the area-weighted 3x3 mean of the filter written out directly; that
!! the dissipation that SKEB takes from the flow scales with the cube of the shear and does not depend on its
!! direction or on the answer date; that the increment has no divergence and vanishes without a pattern; and, in
!! test_diags, that the tapers have their closed form on a grid wide enough for them and that the seven diagnostics
!! that apply_skeb and the initialization post are written with the right values.
!!
!! Known problems in MOM_stochastics that these tests touch: the filter of the dissipation for
!! STOCHASTICS_ANSWER_DATE >= 20250701 uses the wrong terms (#95), so it is compared with the area-weighted mean only
!! in collect_filter_tests, which fails until that is fixed; the "tension" in the dissipation from the flow repeats
!! the shear differences (#96), so the value of that dissipation is not checked, only properties that hold with or
!! without the fix; and smooth_x9_uv uses the wrong neighbor in a corner term (#106), so its symmetry is not tested.
module MOM_stochastics_tests

use MOM_diag_mediator, only : diag_mediator_end
use MOM_diag_mediator_tests, only : read_var, post_secs, missing
use MOM_grid, only : ocean_grid_type
use MOM_stochastics, only : stochastics_init, update_stochastics, apply_skeb, stochastic_CS, smooth_x9_uv
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, to_string
use MOM_time_manager, only : set_time
use MOM_unit_scaling, only : unit_scale_type
use MOM_variables, only : thermo_var_ptrs
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests, collect_filter_tests

real, parameter :: dt_s = 600.0   !< The time step of the tests [s]
real, parameter :: tol = 1.0e-12  !< The relative tolerance of comparisons that only differ by rounding [nondim]

contains

!> Collect the tests of the stochastics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("initialization without stochastic schemes", test_init), &
    new_unittest("call to the stub of the stochastic physics is harmless", test_update), &
    new_unittest("SKEB increment is the curl of the prescribed streamfunction", test_skeb_psi), &
    new_unittest("SKEB increment from varying fields agrees with the direct form", test_skeb_direct), &
    new_unittest("SKEB dissipation from the flow scales with the shear cubed", test_skeb_flow), &
    new_unittest("SKEB increment has no divergence", test_skeb_curl), &
    new_unittest("SKEB increment vanishes without a pattern", test_skeb_zero), &
    new_unittest("nine-point smoothing of velocity-point fields", test_smooth) ]
end subroutine collect_tests

!> Collect the test of the diagnostics of the stochastics
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("stochastics diagnostics and tapers", test_diags) ]
end subroutine collect_diag_tests

!> Collect the test of the filter of the dissipation with STOCHASTICS_ANSWER_DATE >= 20250701, which fails until #95
!! is fixed.
subroutine collect_filter_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("SKEB filter for answer date 20250701 is the area-weighted mean (#95)", test_filter_new) ]
end subroutine collect_filter_tests

!> Set up the control structure of SKEB as the initialization would for DO_SKEB, which the stub cannot do, with
!! the given number of smoothing passes, answer date and use of prescribed dissipation, and the pattern with the
!! given value at the corner points.
subroutine fill_skeb(fx, CS, npass, answer_date, use_gm, wts)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(stochastic_CS),     intent(inout) :: CS !< The control structure, which is filled in
  integer,                 intent(in)    :: npass !< The number of passes of the smoother
  integer,                 intent(in)    :: answer_date !< The answer date
  logical,                 intent(in)    :: use_gm !< If true, the dissipation is prescribed
  real,                    intent(in)    :: wts(fx%G%isdB:,fx%G%jsdB:) !< The SKEB pattern at corners [m]
  integer :: i, j ! Indices

  associate (G => fx%G, GV => fx%GV, US => fx%US)
    CS%do_sppt = .false. ; CS%pert_epbl = .false.
    CS%do_skeb = .true. ; CS%skeb_use_gm = use_gm ; CS%skeb_use_frict = .false.
    CS%skeb_gm_coef = 0.0 ; CS%skeb_frict_coef = 0.0
    CS%skeb_npass = npass ; CS%answer_date = answer_date
    CS%diag => fx%diag
    allocate(CS%skeb_diss(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=0.0)
    allocate(CS%skeb_wts(G%isdB:G%iedB,G%jsdB:G%jedB))
    CS%skeb_wts(:,:) = wts(:,:)
    allocate(CS%taperCu(G%IsdB:G%IedB,G%jsd:G%jed), source=1.0)
    allocate(CS%taperCv(G%isd:G%ied,G%JsdB:G%JedB), source=1.0)
    allocate(CS%area_wt(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    allocate(CS%Isum_area_wts(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    do j=G%jsc-2,G%jec+2 ; do i=G%isc-2,G%iec+2
      CS%area_wt(i,j) = G%mask2dT(i,j) * G%areaT(i,j)
    enddo ; enddo
    call set_isum_area_wts(G, US, CS)
  end associate
end subroutine fill_skeb

!> Set the inverse of the 3x3 sums of the area weights, as the initialization does
subroutine set_isum_area_wts(G, US, CS)
  type(ocean_grid_type), intent(in)    :: G  !< The ocean grid
  type(unit_scale_type), intent(in)    :: US !< The dimensional unit scaling
  type(stochastic_CS),   intent(inout) :: CS !< The control structure, whose Isum_area_wts is set
  integer :: i, j ! Indices

  do j=G%jsc-1,G%jec+1 ; do i=G%isc-1,G%iec+1
    CS%Isum_area_wts(i,j) = 1.0 / (sum(CS%area_wt(i-1:i+1,j-1:j+1)) + 1.0e-16*US%m_to_L**2)
  enddo ; enddo
end subroutine set_isum_area_wts

!> Release the arrays that fill_skeb allocates
subroutine release_skeb(CS)
  type(stochastic_CS), intent(inout) :: CS !< The control structure
  deallocate(CS%skeb_diss, CS%skeb_wts, CS%taperCu, CS%taperCv, CS%area_wt, CS%Isum_area_wts)
end subroutine release_skeb

!> The index of a tracer column in the periodic x direction, counted from 0 at the first computational column
integer function iglob(G, i)
  type(ocean_grid_type), intent(in) :: G !< The ocean grid
  integer,               intent(in) :: i !< The local index of the column
  iglob = modulo(i - G%isc, G%iec - G%isc + 1)
end function iglob

!> The SKEB increments, streamfunction and amplitude written out directly in MKS units, for a dissipation that is
!! given in the computational domain and is zero elsewhere, and the pattern, tapers and area weights in CS.  The
!! dissipation is given the values of the periodic x direction in the halo and smoothed npass times by the
!! area-weighted 3x3 mean over the ocean cells (masked to zero on land); the streamfunction at a corner is
!! sqrt(dt/4 * the sum of the dissipation in the four cells around it) times the pattern; the zonal increment is minus
!! its difference across the u face over dy and the meridional increment its difference across the v face over dx,
!! each times the taper; and the amplitude is sqrt(dt * the smoothed dissipation).
subroutine skeb_reference(G, US, CS, diss, npass, u_ref, v_ref, psi_ref, amp_ref)
  type(ocean_grid_type), intent(in)  :: G  !< The ocean grid
  type(unit_scale_type), intent(in)  :: US !< The dimensional unit scaling
  type(stochastic_CS),   intent(in)  :: CS !< The control structure, with the pattern, tapers and area weights
  real,    intent(in)  :: diss(G%isc:,G%jsc:,:)      !< The dissipation in the computational domain [m2 s-3]
  integer, intent(in)  :: npass                      !< The number of passes of the filter
  real,    intent(out) :: u_ref(G%IsdB:,G%jsd:,:)    !< The zonal increment at the computational u points [m s-1]
  real,    intent(out) :: v_ref(G%isd:,G%JsdB:,:)    !< The meridional increment at the computational v points
                                                     !! [m s-1]
  real,    intent(out) :: psi_ref(G%IsdB:,G%JsdB:,:) !< The streamfunction at the corners used [m2 s-1]
  real,    intent(out) :: amp_ref(G%isd:,G%jsd:,:)   !< The amplitude in the computational domain [m s-1]
  ! Local variables
  real, allocatable :: Df(:,:), Dn(:,:) ! The dissipation and the smoothed dissipation [m2 s-3]
  real :: wsum ! The sum of the area weights around a cell [L2 ~> m2]
  real :: s    ! The sum of the area weights times the dissipation around a cell [L2 m2 s-3 ~> m4 s-3]
  integer :: i, j, k, ii, jj, n, ni

  ni = G%iec - G%isc + 1
  allocate(Df(G%isd:G%ied,G%jsd:G%jed), Dn(G%isd:G%ied,G%jsd:G%jed))
  u_ref(:,:,:) = 0.0 ; v_ref(:,:,:) = 0.0 ; psi_ref(:,:,:) = 0.0 ; amp_ref(:,:,:) = 0.0
  do k=1,size(diss,3)
    Df(:,:) = 0.0
    do j=G%jsc,G%jec ; do i=G%isc,G%iec ; Df(i,j) = diss(i,j,k) ; enddo ; enddo
    call fill_periodic(Df)
    do n=1,npass
      Dn(:,:) = 0.0
      do j=G%jsc,G%jec ; do i=G%isc,G%iec
        s = 0.0 ; wsum = 0.0
        do jj=-1,1 ; do ii=-1,1
          s = s + CS%area_wt(i+ii,j+jj) * Df(i+ii,j+jj)
          wsum = wsum + CS%area_wt(i+ii,j+jj)
        enddo ; enddo
        Dn(i,j) = G%mask2dT(i,j) * s / wsum
      enddo ; enddo
      Df(:,:) = Dn(:,:)
      call fill_periodic(Df)
    enddo
    do j=G%jsc,G%jec ; do i=G%isc,G%iec ; amp_ref(i,j,k) = sqrt(dt_s * max(Df(i,j), 0.0)) ; enddo ; enddo
    do J=G%jscB-1,G%jecB ; do I=G%iscB-1,G%iecB
      psi_ref(I,J,k) = sqrt(0.25 * dt_s * max(Df(i,j) + Df(i+1,j) + Df(i,j+1) + Df(i+1,j+1), 0.0)) * CS%skeb_wts(I,J)
    enddo ; enddo
    do j=G%jsc,G%jec ; do I=G%iscB,G%iecB
      u_ref(I,j,k) = -(psi_ref(I,J,k) - psi_ref(I,J-1,k)) * CS%taperCu(I,j) / (G%dyCu(I,j) * US%L_to_m)
    enddo ; enddo
    do J=G%jscB,G%jecB ; do i=G%isc,G%iec
      v_ref(i,J,k) = (psi_ref(I,J,k) - psi_ref(I-1,J,k)) * CS%taperCv(i,J) / (G%dxCv(i,J) * US%L_to_m)
    enddo ; enddo
  enddo
  deallocate(Df, Dn)

contains
  !> Copy the values of the computational domain into the halo columns, as the grid is periodic in x
  subroutine fill_periodic(f)
    real, intent(inout) :: f(G%isd:,G%jsd:) !< The field whose halo columns are filled [m2 s-3]
    integer :: i2, j2 ! Indices
    do j2=G%jsd,G%jed
      do i2=G%isd,G%isc-1 ; f(i2,j2) = f(i2+ni,j2) ; enddo
      do i2=G%iec+1,G%ied ; f(i2,j2) = f(i2-ni,j2) ; enddo
    enddo
  end subroutine fill_periodic
end subroutine skeb_reference

!> Fill the pattern, tapers and dissipation with values that vary in both directions, and the area weights of the
!! filter with values that vary as they would on a grid with varying cell areas.  The pattern, area weights and
!! tapers are given in the halos too, as the initialization and the stochastic physics would, but the dissipation
!! only in the computational domain, as the model sets it, so that the halo updates in apply_skeb matter.  The
!! tapers are zero on land and between 0.15 and 0.95 elsewhere.
subroutine set_varying_fields(fx, CS, diss)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(stochastic_CS),     intent(inout) :: CS !< The control structure filled by fill_skeb
  real, intent(out) :: diss(fx%G%isc:,fx%G%jsc:,:) !< The dissipation in the computational domain [m2 s-3]
  integer :: i, j, k, ig ! Indices and the periodic index of a column

  associate (G => fx%G, US => fx%US)
    do J=G%jsdB,G%jedB ; do I=G%isdB,G%iedB
      CS%skeb_wts(I,J) = 1.0e4 * (1.0 + 0.3*sin(0.9*real(I)) * cos(0.7*real(J)) + 0.05*real(I*J))
    enddo ; enddo
    do j=G%jsd,G%jed ; do I=G%IsdB,G%IedB
      CS%taperCu(I,j) = G%mask2dCu(I,j) * (0.55 + 0.4*sin(1.3*real(I) + 0.8*real(j)))
    enddo ; enddo
    do J=G%JsdB,G%JedB ; do i=G%isd,G%ied
      CS%taperCv(i,J) = G%mask2dCv(i,J) * (0.55 + 0.4*cos(0.6*real(i) - 1.1*real(J)))
    enddo ; enddo
    do j=G%jsc-2,G%jec+2 ; do i=G%isc-2,G%iec+2
      ig = iglob(G, i)
      CS%area_wt(i,j) = G%mask2dT(i,j) * G%areaT(i,j) * (1.0 + 0.3*sin(1.7*real(ig) + 0.4) + 0.2*cos(1.1*real(j)))
    enddo ; enddo
    call set_isum_area_wts(G, US, CS)
    do k=1,size(diss,3) ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      diss(i,j,k) = 1.0e-6 * (1.0 + 0.6*sin(1.9*real(i) + 0.5*real(j)) * cos(0.8*real(j) - 0.3*real(k)) + &
                              0.1*real(k))
    enddo ; enddo ; enddo
  end associate
end subroutine set_varying_fields

!> Apply SKEB with a prescribed dissipation, pattern and tapers that vary in both directions, and compare the zonal
!! and meridional increments with those of skeb_reference.  The largest difference relative to the largest
!! increment is returned for each component.
subroutine skeb_direct_case(npass, answer_date, err_u, err_v, max_u, max_v)
  integer, intent(in)  :: npass       !< The number of passes of the filter
  integer, intent(in)  :: answer_date !< The answer date
  real,    intent(out) :: err_u  !< The largest difference of the zonal increments over the largest one [nondim]
  real,    intent(out) :: err_v  !< The largest difference of the meridional increments over the largest one [nondim]
  real,    intent(out) :: max_u  !< The largest expected zonal increment [m s-1]
  real,    intent(out) :: max_v  !< The largest expected meridional increment [m s-1]
  ! Local variables
  type(test_fixture_type) :: fx ! The test fixture
  type(stochastic_CS) :: CS ! The control structure
  type(thermo_var_ptrs) :: tv ! The (unused) thermodynamic state
  real, allocatable :: wts(:,:) ! The pattern [m]
  real, allocatable :: diss(:,:,:) ! The dissipation in the computational domain [m2 s-3]
  real, allocatable, target :: u(:,:,:), v(:,:,:), h(:,:,:) ! The velocities [L T-1 ~> m s-1] and
                                                             ! thicknesses [H ~> m or kg m-2]
  real, allocatable :: u_ref(:,:,:), v_ref(:,:,:) ! The expected increments [m s-1]
  real, allocatable :: psi_ref(:,:,:) ! The expected streamfunction [m2 s-1]
  real, allocatable :: amp_ref(:,:,:) ! The expected amplitude [m s-1]
  real :: dt ! The time step [T ~> s]
  integer :: i, j, k

  call test_fixture_init(fx, "stoch_direct")
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    allocate(wts(G%isdB:G%iedB,G%jsdB:G%jedB), source=0.0)
    call fill_skeb(fx, CS, npass, answer_date, .true., wts)
    allocate(diss(G%isc:G%iec,G%jsc:G%jec,GV%ke))
    call set_varying_fields(fx, CS, diss)
    do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      CS%skeb_diss(i,j,k) = diss(i,j,k) * US%m_to_L**2 * US%T_to_s**3
    enddo ; enddo ; enddo
    allocate(u(G%IsdB:G%IedB,G%jsd:G%jed,GV%ke), u_ref(G%IsdB:G%IedB,G%jsd:G%jed,GV%ke), source=0.0)
    allocate(v(G%isd:G%ied,G%JsdB:G%JedB,GV%ke), v_ref(G%isd:G%ied,G%JsdB:G%JedB,GV%ke), source=0.0)
    allocate(psi_ref(G%IsdB:G%IedB,G%JsdB:G%JedB,GV%ke), amp_ref(G%isd:G%ied,G%jsd:G%jed,GV%ke))
    allocate(h(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=100.0*GV%m_to_H)
    call skeb_reference(G, US, CS, diss, npass, u_ref, v_ref, psi_ref, amp_ref)
    dt = dt_s * US%s_to_T
    call apply_skeb(G, GV, US, CS, u, v, h, tv, dt, fx%Time)
    max_u = maxval(abs(u_ref(G%iscB:G%iecB,G%jsc:G%jec,:)))
    max_v = maxval(abs(v_ref(G%isc:G%iec,G%jscB:G%jecB,:)))
    err_u = maxval(abs(u(G%iscB:G%iecB,G%jsc:G%jec,:) * US%L_T_to_m_s - u_ref(G%iscB:G%iecB,G%jsc:G%jec,:))) / &
            max(max_u, tiny(max_u))
    err_v = maxval(abs(v(G%isc:G%iec,G%jscB:G%jecB,:) * US%L_T_to_m_s - v_ref(G%isc:G%iec,G%jscB:G%jecB,:))) / &
            max(max_v, tiny(max_v))
    deallocate(wts, diss, u, v, h, u_ref, v_ref, psi_ref, amp_ref)
  end associate
  call test_fixture_end(fx)
  call release_skeb(CS)
end subroutine skeb_direct_case

!> Initialization with no stochastic schemes registers the diagnostics and sets up nothing else, and cannot be
!! repeated.
subroutine test_init(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(stochastic_CS), pointer :: CS => NULL() ! The control structure
  real :: dt ! The time step [T ~> s]

  call test_fixture_init(fx, "stoch_init")
  dt = dt_s * fx%US%s_to_T
  call stochastics_init(dt, fx%G, fx%GV, fx%US, CS, fx%PF, fx%diag, fx%Time)
  call check(error, associated(CS), more="the control structure is allocated")
  call check(error, .not.(CS%do_sppt .or. CS%do_skeb .or. CS%pert_epbl), more="no stochastic scheme is on")
  call check(error, .not.(allocated(CS%sppt_wts) .or. allocated(CS%skeb_wts) .or. allocated(CS%skeb_diss)), &
             more="no patterns are allocated")
  call check(error, .not.(allocated(CS%taperCu) .or. allocated(CS%taperCv)), &
             more="no tapers without SKEB or diagnostics")
  call check(error, CS%answer_date == 20250101, more="the answer date has its default")
  ! A second call only warns.
  call stochastics_init(dt, fx%G, fx%GV, fx%US, CS, fx%PF, fx%diag, fx%Time)
  call check(error, associated(CS), more="the control structure is kept")
  deallocate(CS)
  call test_fixture_end(fx)
end subroutine test_init

!> update_stochastics calls the stochastic physics library to advance the patterns.  The library is not linked, so
!! this only checks that the call to its stub is harmless: the stub does nothing, so the patterns are unchanged.  It
!! cannot show whether update_stochastics passes the right patterns.
!!
!! All four patterns are allocated here.  stochastics_init allocates only those of the schemes that are on (the SPPT
!! pattern for DO_SPPT or DO_SKEB, the SKEB pattern for DO_SKEB, the ePBL patterns for PERT_EPBL or DO_SKEB), but
!! update_stochastics passes all four to dummy arguments that are not allocatable, which the Fortran standard does
!! not allow when they are not allocated, for example with only PERT_EPBL or only DO_SPPT (#319).
subroutine test_update(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(stochastic_CS), pointer :: CS => NULL() ! The control structure
  real :: dt ! The time step [T ~> s]

  call test_fixture_init(fx, "stoch_update")
  dt = dt_s * fx%US%s_to_T
  call stochastics_init(dt, fx%G, fx%GV, fx%US, CS, fx%PF, fx%diag, fx%Time)
  allocate(CS%sppt_wts(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=1.0)
  allocate(CS%skeb_wts(fx%G%isdB:fx%G%iedB,fx%G%jsdB:fx%G%jedB), source=2.0)
  allocate(CS%epbl1_wts(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=3.0)
  allocate(CS%epbl2_wts(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=4.0)
  call update_stochastics(CS)
  call check_real(error, maxval(abs(CS%sppt_wts - 1.0)) + maxval(abs(CS%skeb_wts - 2.0)) + &
                  maxval(abs(CS%epbl1_wts - 3.0)) + maxval(abs(CS%epbl2_wts - 4.0)), 0.0, thr=0.0, &
                  more="the stub does not change the patterns")
  deallocate(CS%sppt_wts, CS%skeb_wts, CS%epbl1_wts, CS%epbl2_wts)
  deallocate(CS)
  call test_fixture_end(fx)
end subroutine test_update

!> With a prescribed dissipation, which makes psi = sqrt(0.25*dt*(4*D)) * w for a uniform dissipation D and
!! a pattern w that increases by dw from one row of corners to the next, the velocity increments are u* = -dw*sqrt(dt*D)
!! /dy and v* = 0, since the pattern is uniform in x.  Cases 1 and 2 have no smoothing, and cases 3 and 4 smooth the
!! dissipation once with the older and the newer filter.
subroutine test_skeb_psi(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(stochastic_CS) :: CS ! The control structure
  type(thermo_var_ptrs) :: tv ! The (unused) thermodynamic state
  real, allocatable :: wts(:,:) ! The pattern [m]
  real, allocatable, target :: u(:,:,:), v(:,:,:), h(:,:,:) ! The velocities [L T-1 ~> m s-1] and
                                                             ! thicknesses [H ~> m or kg m-2]
  real :: dt, diss_val, dw, expect, err ! The time step [T ~> s], the dissipation [m2 s-3], the pattern step [m] and
                                        ! the expected increment [m s-1] and largest error [m s-1]
  integer :: i, j, k, m, jm, npts ! Indices, the margin in j and the number of points checked

  do m=1,4
  call test_fixture_init(fx, "stoch_psi")
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    dw = 0.5 ; diss_val = 4.0e-6
    allocate(wts(G%isdB:G%iedB,G%jsdB:G%jedB))
    do j=G%jsdB,G%jedB ; do i=G%isdB,G%iedB ; wts(i,j) = dw * real(j) ; enddo ; enddo
    call fill_skeb(fx, CS, merge(0, 1, m <= 2), merge(20250101, 20250701, mod(m,2) == 1), .true., wts)
    allocate(u(G%IsdB:G%IedB,G%jsd:G%jed,GV%ke), source=0.0)
    allocate(v(G%isd:G%ied,G%JsdB:G%JedB,GV%ke), source=0.0)
    allocate(h(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=100.0*GV%m_to_H)
    dt = dt_s * US%s_to_T
    ! With SKEB_USE_GM the dissipation is set by the caller (the diabatic code), here to a uniform value.
    CS%skeb_diss(:,:,:) = diss_val * US%m_to_L**2 * US%T_to_s**3
    call apply_skeb(G, GV, US, CS, u, v, h, tv, dt, fx%Time)
    err = 0.0 ; npts = 0
    ! The filter divides by the area of the ocean cells around a cell, so it keeps a uniform dissipation uniform in
    ! the ocean, also next to the walls, but it sets the dissipation on land to zero.  The streamfunction at the
    ! corners on the walls averages that zero with the ocean cells, so the rows next to the walls are not checked
    ! after smoothing.  The grid is periodic in x, so every u point of a row is checked.
    jm = merge(0, 1, m <= 2)
    do k=1,GV%ke ; do j=G%jsc+jm,G%jec-jm ; do I=G%iscB,G%iecB
      expect = -dw * sqrt(dt_s * diss_val) * G%IdyCu(I,j) * US%m_to_L * G%mask2dCu(I,j)
      err = max(err, abs(u(I,j,k) * US%L_T_to_m_s - expect))
      npts = npts + 1
    enddo ; enddo ; enddo
    call check(error, npts >= 5*GV%ke, more="the zonal increment is checked at a row of points, case "//char(48+m))
    call check_real(error, err / (dw * sqrt(dt_s * diss_val) / (100.0e3)), 0.0, thr=1.0e-10, &
                    more="zonal increment is minus the difference of the streamfunction over dy, case "//char(48+m))
    call check_real(error, maxval(abs(v(G%isc:G%iec,G%jscB:G%jecB,:))) * US%L_T_to_m_s, 0.0, thr=1.0e-18, &
                    more="no meridional increment from a pattern that is uniform in x")
    call check_real(error, maxval(abs(CS%skeb_diss)), 0.0, thr=0.0, more="the dissipation is zeroed after use")
  end associate
  call test_fixture_end(fx)
  call release_skeb(CS)
  deallocate(wts, u, v, h)
  enddo
end subroutine test_skeb_psi

!> With a dissipation, pattern and tapers that vary in both directions and a dissipation that is only set in the
!! computational domain, the zonal and meridional increments agree to rounding with those written out directly in
!! skeb_reference, without smoothing for both answer dates and with one and three passes of the older filter
!! (STOCHASTICS_ANSWER_DATE < 20250701), whose results are the area-weighted 3x3 means.  The newer filter is compared
!! in collect_filter_tests, which fails until #95 is fixed.
subroutine test_skeb_direct(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: npass(4) = [0, 0, 1, 3] ! The numbers of passes of the filter
  integer, parameter :: dates(4) = [20250101, 20250701, 20250101, 20250101] ! The answer dates
  real :: err_u, err_v ! The largest differences of the increments relative to the largest increment [nondim]
  real :: max_u, max_v ! The largest expected increments [m s-1]
  integer :: m

  do m=1,4
    call skeb_direct_case(npass(m), dates(m), err_u, err_v, max_u, max_v)
    call check(error, (max_u > 1.0e-6) .and. (max_v > 1.0e-6), &
               more="the expected increments are not small, case "//to_string(m))
    call check_real(error, err_u, 0.0, thr=tol, more="the zonal increment agrees with the direct form, "// &
                    to_string(npass(m))//" passes, answer date "//to_string(dates(m)))
    call check_real(error, err_v, 0.0, thr=tol, more="the meridional increment agrees with the direct form, "// &
                    to_string(npass(m))//" passes, answer date "//to_string(dates(m)))
  enddo
end subroutine test_skeb_direct

!> The same as test_skeb_direct, with one and three passes of the newer filter (STOCHASTICS_ANSWER_DATE >= 20250701),
!! which is described as mathematically equivalent to the older one.  It weights the value in a cell with the area of
!! its eastern neighbor and takes the value of the south-western neighbor in place of the north-eastern one (#95), so
!! this fails until that is fixed.
subroutine test_filter_new(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: npass(2) = [1, 3] ! The numbers of passes of the filter
  real :: err_u, err_v ! The largest differences of the increments relative to the largest increment [nondim]
  real :: max_u, max_v ! The largest expected increments [m s-1]
  integer :: m

  do m=1,2
    call skeb_direct_case(npass(m), 20250701, err_u, err_v, max_u, max_v)
    call check_real(error, err_u, 0.0, thr=tol, more="the zonal increment agrees with the direct form, "// &
                    to_string(npass(m))//" passes, answer date 20250701 (#95)")
    call check_real(error, err_v, 0.0, thr=tol, more="the meridional increment agrees with the direct form, "// &
                    to_string(npass(m))//" passes, answer date 20250701 (#95)")
  enddo
end subroutine test_filter_new

!> Without SKEB_USE_GM or SKEB_USE_FRICT, the dissipation is set from the deformation of the flow as |S|**3 times the
!! cell area.  Its value is not checked, as the "tension" in it repeats the shear differences (#96), but these
!! properties hold with or without that fix: doubling a shear in u multiplies the increments by 2**1.5, the same
!! shear in v gives the same increments as in u, and both answer dates give the same increments.  The shear in u is a
!! step of u by a*dy across the southern face of row j0, and the shear in v alternates v at the northern face of row
!! j0 between 0 and a*dx, so both give |dv/dx| or |du/dy| = a in every cell of row j0 and no shear elsewhere.
subroutine test_skeb_flow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, parameter :: shear = 1.0e-5 ! The shear [s-1]
  real, allocatable :: du(:,:,:,:), dv(:,:,:,:) ! The increments of each case [m s-1]
  real :: scale_u, scale_v ! The largest increments of the first case [m s-1]
  integer :: m

  do m=1,4
    call skeb_flow_case(m, du, dv)
  enddo
  scale_u = maxval(abs(du(:,:,:,1))) ; scale_v = maxval(abs(dv(:,:,:,1)))
  call check(error, (scale_u > 0.0) .and. (scale_v > 0.0), more="the shear gives increments")
  if ((scale_u > 0.0) .and. (scale_v > 0.0)) then
    call check_real(error, maxval(abs(du(:,:,:,2) - 2.0**1.5 * du(:,:,:,1))) / scale_u, 0.0, thr=tol, &
                    more="doubling the shear in u multiplies the zonal increment by 2**1.5")
    call check_real(error, maxval(abs(dv(:,:,:,2) - 2.0**1.5 * dv(:,:,:,1))) / scale_v, 0.0, thr=tol, &
                    more="doubling the shear in u multiplies the meridional increment by 2**1.5")
    call check_real(error, maxval(abs(du(:,:,:,3) - du(:,:,:,1))) / scale_u, 0.0, thr=tol, &
                    more="the same shear in v gives the same zonal increment as in u")
    call check_real(error, maxval(abs(dv(:,:,:,3) - dv(:,:,:,1))) / scale_v, 0.0, thr=tol, &
                    more="the same shear in v gives the same meridional increment as in u")
    call check_real(error, maxval(abs(du(:,:,:,4) - du(:,:,:,1))) / scale_u, 0.0, thr=tol, &
                    more="both answer dates give the same zonal increment")
    call check_real(error, maxval(abs(dv(:,:,:,4) - dv(:,:,:,1))) / scale_v, 0.0, thr=tol, &
                    more="both answer dates give the same meridional increment")
  endif
  deallocate(du, dv)

contains
  !> Apply SKEB to one of the flows: 1, a shear a in u; 2, a shear 2a in u; 3, a shear a in v; 4, a shear a in u
  !! with the newer answer date.  The increments of the computational domain are stored in du and dv.
  subroutine skeb_flow_case(m, du, dv)
    integer, intent(in) :: m !< The case
    real, allocatable, intent(inout) :: du(:,:,:,:) !< The zonal increments of the cases [m s-1]
    real, allocatable, intent(inout) :: dv(:,:,:,:) !< The meridional increments of the cases [m s-1]
    type(test_fixture_type) :: fx ! The test fixture
    type(stochastic_CS) :: CS ! The control structure
    type(thermo_var_ptrs) :: tv ! The (unused) thermodynamic state
    real, allocatable :: wts(:,:) ! The pattern [m]
    real, allocatable :: diss(:,:,:) ! A dissipation, used only to set the varying pattern [m2 s-3]
    real, allocatable, target :: u(:,:,:), v(:,:,:), u0(:,:,:), v0(:,:,:), h(:,:,:) ! The velocities
                                     ! [L T-1 ~> m s-1] and thicknesses [H ~> m or kg m-2]
    real :: a ! The shear [s-1]
    real :: dt ! The time step [T ~> s]
    integer :: i, j, k, j0

    call test_fixture_init(fx, "stoch_flow")
    associate (G => fx%G, GV => fx%GV, US => fx%US)
      if (.not.allocated(du)) then
        allocate(du(G%iscB:G%iecB,G%jsc:G%jec,GV%ke,4), dv(G%isc:G%iec,G%jscB:G%jecB,GV%ke,4), source=0.0)
      endif
      allocate(wts(G%isdB:G%iedB,G%jsdB:G%jedB), source=0.0)
      call fill_skeb(fx, CS, 0, merge(20250701, 20250101, m == 4), .false., wts)
      allocate(diss(G%isc:G%iec,G%jsc:G%jec,GV%ke))
      call set_varying_fields(fx, CS, diss)
      CS%taperCu(:,:) = 1.0 ; CS%taperCv(:,:) = 1.0
      allocate(u(G%IsdB:G%IedB,G%jsd:G%jed,GV%ke), source=0.0)
      allocate(v(G%isd:G%ied,G%JsdB:G%JedB,GV%ke), source=0.0)
      a = shear ; if (m == 2) a = 2.0 * shear
      j0 = G%jsc + 1
      do k=1,GV%ke
        if (m == 3) then
          do i=G%isd,G%ied
            v(i,j0,k) = a * (G%dxCv(i,j0) * US%L_to_m) * real(mod(iglob(G, i), 2)) * US%m_s_to_L_T
          enddo
        else
          do j=j0,G%jed ; do I=G%IsdB,G%IedB
            u(I,j,k) = a * (G%dyCu(I,j) * US%L_to_m) * US%m_s_to_L_T
          enddo ; enddo
        endif
      enddo
      allocate(u0, source=u) ; allocate(v0, source=v)
      allocate(h(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=100.0*GV%m_to_H)
      dt = dt_s * US%s_to_T
      call apply_skeb(G, GV, US, CS, u, v, h, tv, dt, fx%Time)
      du(:,:,:,m) = (u(G%iscB:G%iecB,G%jsc:G%jec,:) - u0(G%iscB:G%iecB,G%jsc:G%jec,:)) * US%L_T_to_m_s
      dv(:,:,:,m) = (v(G%isc:G%iec,G%jscB:G%jecB,:) - v0(G%isc:G%iec,G%jscB:G%jecB,:)) * US%L_T_to_m_s
      deallocate(wts, diss, u, v, u0, v0, h)
    end associate
    call test_fixture_end(fx)
    call release_skeb(CS)
  end subroutine skeb_flow_case
end subroutine test_skeb_flow

!> The increments of the velocity from a streamfunction have no divergence where the taper is one, for a shear
!! flow that sets the dissipation and a smoothly varying pattern.
subroutine test_skeb_curl(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(stochastic_CS) :: CS ! The control structure
  type(thermo_var_ptrs) :: tv ! The (unused) thermodynamic state
  real, allocatable :: wts(:,:) ! The pattern [m]
  real, allocatable, target :: u(:,:,:), v(:,:,:), u0(:,:,:), v0(:,:,:), h(:,:,:) ! The velocities
                                   ! [L T-1 ~> m s-1] and thicknesses [H ~> m or kg m-2]
  real :: dt, div, scale ! The time step [T ~> s], the divergence times a grid spacing [m s-1] and its scale [m s-1]
  integer :: i, j, k, m

  do m=1,2
    call test_fixture_init(fx, "stoch_curl")
    associate (G => fx%G, GV => fx%GV, US => fx%US)
      allocate(wts(G%isdB:G%iedB,G%jsdB:G%jedB))
      do j=G%jsdB,G%jedB ; do i=G%isdB,G%iedB
        wts(i,j) = 1.0e4 * (1.0 + 0.3*sin(0.9*real(i)) * cos(0.7*real(j)) + 0.1*real(i*j))
      enddo ; enddo
      call fill_skeb(fx, CS, 3, merge(20250101, 20250701, m == 1), .false., wts)
      allocate(u(G%IsdB:G%IedB,G%jsd:G%jed,GV%ke), v(G%isd:G%ied,G%JsdB:G%JedB,GV%ke))
      do k=1,GV%ke
        do j=G%jsd,G%jed ; do i=G%isdB,G%iedB
          u(i,j,k) = (0.1 + 0.02*real(k)) * sin(0.6*real(j)) + 0.01*real(i)
        enddo ; enddo
        do j=G%jsdB,G%jedB ; do i=G%isd,G%ied ; v(i,j,k) = 0.05 * cos(0.8*real(i)) * real(j) ; enddo ; enddo
      enddo
      u(:,:,:) = u(:,:,:) * US%m_s_to_L_T ; v(:,:,:) = v(:,:,:) * US%m_s_to_L_T
      allocate(u0, source=u) ; allocate(v0, source=v)
      allocate(h(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=100.0*GV%m_to_H)
      dt = dt_s * US%s_to_T
      call apply_skeb(G, GV, US, CS, u, v, h, tv, dt, fx%Time)
      u(:,:,:) = u(:,:,:) - u0(:,:,:) ; v(:,:,:) = v(:,:,:) - v0(:,:,:)
      scale = 0.0 ; div = 0.0
      do k=1,GV%ke ; do j=G%jsc+1,G%jec-1 ; do i=G%isc+1,G%iec-1
        ! The flux divergence of the increments through the faces of a cell, as lengths times speeds.
        if (G%mask2dCu(i,j)*G%mask2dCu(i-1,j)*G%mask2dCv(i,j)*G%mask2dCv(i,j-1) == 1.0) then
          div = max(div, abs((u(i,j,k) - u(i-1,j,k)) * G%dyCu(i,j) + (v(i,j,k) - v(i,j-1,k)) * G%dxCv(i,j)))
          scale = max(scale, abs(u(i,j,k)) * G%dyCu(i,j))
        endif
      enddo ; enddo ; enddo
      call check(error, scale > 0.0, more="the increments are not zero")
      if (scale > 0.0) call check_real(error, div / scale, 0.0, thr=1.0e-10, &
                                       more="the SKEB increment has no divergence, answer date version "//char(48+m))
      deallocate(wts, u, v, u0, v0, h)
    end associate
    call test_fixture_end(fx)
    call release_skeb(CS)
  enddo
end subroutine test_skeb_curl

!> Without a pattern the increments are zero
subroutine test_skeb_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(stochastic_CS) :: CS ! The control structure
  type(thermo_var_ptrs) :: tv ! The (unused) thermodynamic state
  real, allocatable :: wts(:,:) ! The pattern [m]
  real, allocatable, target :: u(:,:,:), v(:,:,:), u0(:,:,:), h(:,:,:) ! The velocities [L T-1 ~> m s-1] and
                                                                        ! thicknesses [H ~> m or kg m-2]
  real :: dt ! The time step [T ~> s]
  integer :: i, j

  call test_fixture_init(fx, "stoch_zero")
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    allocate(wts(G%isdB:G%iedB,G%jsdB:G%jedB), source=0.0)
    call fill_skeb(fx, CS, 3, 20250701, .false., wts)
    allocate(u(G%IsdB:G%IedB,G%jsd:G%jed,GV%ke), source=0.3*US%m_s_to_L_T)
    allocate(v(G%isd:G%ied,G%JsdB:G%JedB,GV%ke), source=-0.2*US%m_s_to_L_T)
    allocate(h(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=100.0*GV%m_to_H)
    ! A shear, so that the dissipation is not zero
    do j=G%jsd,G%jed ; do I=G%IsdB,G%IedB ; u(I,j,1) = (0.1 * real(j) + 0.05 * real(I)) * US%m_s_to_L_T ; enddo ; enddo
    allocate(u0, source=u)
    dt = dt_s * US%s_to_T
    call apply_skeb(G, GV, US, CS, u, v, h, tv, dt, fx%Time)
    call check_real(error, maxval(abs(v + 0.2*US%m_s_to_L_T)), 0.0, thr=0.0, more="v is unchanged by a zero pattern")
    call check_real(error, maxval(abs(u - u0)), 0.0, thr=0.0, more="u is unchanged by a zero pattern")
    deallocate(wts, u, v, u0, h)
  end associate
  call test_fixture_end(fx)
  call release_skeb(CS)
end subroutine test_skeb_zero

!> The value of the SKEB tapers with the default SKEB_TAPER_WIDTH of 4 at a distance of r rows of u points (or
!! faces of v points) from a wall.  The land is extended by 4 rows, and four rows of zeros followed by ones smoothed
!! four times by (1,2,1)/4 give 1, 9, 37, 93, 163, 219, 247 and 255 over 256 at rows 1 to 8, and 1 from row 9.
real function taper_closed_form(r)
  integer, intent(in) :: r !< The distance from the wall in rows, 0 on the wall
  real, parameter :: vals(8) = [1.0, 9.0, 37.0, 93.0, 163.0, 219.0, 247.0, 255.0] / 256.0 ! [nondim]
  if (r <= 0) then ; taper_closed_form = 0.0
  elseif (r <= 8) then ; taper_closed_form = vals(r)
  else ; taper_closed_form = 1.0 ; endif
end function taper_closed_form

!> The tapers of SKEB are set up when the diagnostics that need them are requested, and have the closed form of
!! taper_closed_form on a grid that is wide enough for them, which the driver sets up (20 rows between the walls).
!! apply_skeb is then called with a dissipation, pattern and tapers that vary in both directions, and the seven
!! diagnostics that the initialization and apply_skeb post are read back and compared with the tapers, the pattern
!! and the increments, streamfunction and amplitude of skeb_reference, in MKS units.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(stochastic_CS), pointer :: CS => NULL() ! The control structure
  type(thermo_var_ptrs) :: tv ! The (unused) thermodynamic state
  real, allocatable :: diss(:,:,:) ! The dissipation in the computational domain [m2 s-3]
  real, allocatable, target :: u(:,:,:), v(:,:,:), h(:,:,:) ! The velocities [L T-1 ~> m s-1] and
                                                             ! thicknesses [H ~> m or kg m-2]
  real, allocatable :: u_ref(:,:,:), v_ref(:,:,:) ! The expected increments [m s-1]
  real, allocatable :: psi_ref(:,:,:) ! The expected streamfunction [m2 s-1]
  real, allocatable :: amp_ref(:,:,:) ! The expected amplitude [m s-1]
  real, allocatable :: tu(:,:), tv_taper(:,:) ! Copies of the tapers [nondim]
  real, allocatable :: ones(:,:,:) ! A mask with no masked points [nondim]
  real :: dt ! The time step [T ~> s]
  real :: err_u, err_v ! The largest differences of the tapers from the closed form [nondim]
  integer :: i, j, k, ncid, ierr, nk

  call test_fixture_init(fx, "stoch_diags")
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    nk = GV%ke
    dt = dt_s * US%s_to_T
    call stochastics_init(dt, G, GV, US, CS, fx%PF, fx%diag, fx%Time)
    call check(error, CS%id_skeb_taperu > 0, .true., more="the diagnostic of the u taper is registered")
    call check(error, CS%id_skeb_taperv > 0, .true., more="the diagnostic of the v taper is registered")
    call check(error, CS%id_skeb_wts > 0, .true., more="the diagnostic of the SKEB pattern is registered")
    call check(error, CS%id_skebu > 0, .true., more="the diagnostic of the u increment is registered")
    call check(error, CS%id_skebv > 0, .true., more="the diagnostic of the v increment is registered")
    call check(error, CS%id_diss > 0, .true., more="the diagnostic of the SKEB amplitude is registered")
    call check(error, CS%id_psi > 0, .true., more="the diagnostic of the SKEB streamfunction is registered")
    call check(error, G%jec - G%jsc + 1 >= 17, more="the grid is wide enough for rows of taper 1 between the walls")
    call check(error, allocated(CS%taperCu) .and. allocated(CS%taperCv), more="the tapers are set up")
    if (.not.(allocated(CS%taperCu) .and. allocated(CS%taperCv))) then
      call test_fixture_end(fx)
      return
    endif
    err_u = 0.0 ; err_v = 0.0
    do j=G%jsc,G%jec ; do I=G%iscB,G%iecB
      err_u = max(err_u, abs(CS%taperCu(I,j) - taper_closed_form(min(j - G%jsc + 1, G%jec - j + 1))))
    enddo ; enddo
    do J=G%jscB,G%jecB ; do i=G%isc,G%iec
      err_v = max(err_v, abs(CS%taperCv(i,J) - taper_closed_form(min(J - G%jscB, G%jecB - J))))
    enddo ; enddo
    call check_real(error, err_u, 0.0, thr=1.0e-14, more="the u taper has its closed form")
    call check_real(error, err_v, 0.0, thr=1.0e-14, more="the v taper has its closed form")
    allocate(tu, source=CS%taperCu) ; allocate(tv_taper, source=CS%taperCv)

    ! Use the full SKEB with fields that vary in both directions, which the stub cannot give, to post its
    ! diagnostics.  The tapers set up by the initialization are used.
    allocate(CS%skeb_diss(G%isd:G%ied,G%jsd:G%jed,nk), source=0.0)
    allocate(CS%skeb_wts(G%isdB:G%iedB,G%jsdB:G%jedB), source=0.0)
    allocate(CS%area_wt(G%isd:G%ied,G%jsd:G%jed), CS%Isum_area_wts(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    CS%skeb_use_gm = .true. ; CS%skeb_npass = 0
    allocate(diss(G%isc:G%iec,G%jsc:G%jec,nk))
    call set_varying_fields(fx, CS, diss)
    CS%taperCu(:,:) = tu(:,:) ; CS%taperCv(:,:) = tv_taper(:,:)
    do k=1,nk ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      CS%skeb_diss(i,j,k) = diss(i,j,k) * US%m_to_L**2 * US%T_to_s**3
    enddo ; enddo ; enddo
    allocate(u(G%IsdB:G%IedB,G%jsd:G%jed,nk), u_ref(G%IsdB:G%IedB,G%jsd:G%jed,nk), source=0.0)
    allocate(v(G%isd:G%ied,G%JsdB:G%JedB,nk), v_ref(G%isd:G%ied,G%JsdB:G%JedB,nk), source=0.0)
    allocate(psi_ref(G%IsdB:G%IedB,G%JsdB:G%JedB,nk), amp_ref(G%isd:G%ied,G%jsd:G%jed,nk))
    allocate(h(G%isd:G%ied,G%jsd:G%jed,nk), source=100.0*GV%m_to_H)
    call skeb_reference(G, US, CS, diss, 0, u_ref, v_ref, psi_ref, amp_ref)
    ! apply_skeb enables the averaging itself, up to the time that it is given, which is the end of the first output
    ! interval so that the posted values are written.
    call apply_skeb(G, GV, US, CS, u, v, h, tv, dt, set_time(post_secs))
    call check_real(error, maxval(abs(u(G%iscB:G%iecB,G%jsc:G%jec,:) * US%L_T_to_m_s - &
                                      u_ref(G%iscB:G%iecB,G%jsc:G%jec,:))) / maxval(abs(u_ref)), 0.0, thr=tol, &
                    more="the zonal increment with the tapers of the initialization agrees with the direct form")

    ! Close the diagnostics, which writes the output, and read it back.
    call diag_mediator_end(set_time(post_secs), fx%diag, end_diag_manager=.true.)
    ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
    call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
    if (ierr == nf90_noerr) then
      ! The tapers are static fields that are posted without a mask, so the faces on the walls hold the value of
      ! the taper there, which is zero, and not the missing value.
      allocate(ones(G%isdB:G%iedB,G%jsdB:G%jedB,1), source=1.0)
      call check_posted(error, ncid, "skeb_taper_u", &
                        reshape(tu(G%iscB:G%iecB,G%jsc:G%jec), [G%iecB-G%iscB+1, G%jec-G%jsc+1, 1]), &
                        ones(G%iscB:G%iecB,G%jsc:G%jec,:))
      call check_posted(error, ncid, "skeb_taper_v", &
                        reshape(tv_taper(G%isc:G%iec,G%jscB:G%jecB), [G%iec-G%isc+1, G%jecB-G%jscB+1, 1]), &
                        ones(G%isc:G%iec,G%jscB:G%jecB,:))
      call check_posted(error, ncid, "skeb_pattern", &
                        reshape(CS%skeb_wts(G%iscB:G%iecB,G%jscB:G%jecB), [G%iecB-G%iscB+1, G%jecB-G%jscB+1, 1]), &
                        reshape(G%mask2dBu(G%iscB:G%iecB,G%jscB:G%jecB), [G%iecB-G%iscB+1, G%jecB-G%jscB+1, 1]))
      call check_posted(error, ncid, "skebu", u_ref(G%iscB:G%iecB,G%jsc:G%jec,:), &
                        spread(G%mask2dCu(G%iscB:G%iecB,G%jsc:G%jec), 3, nk))
      call check_posted(error, ncid, "skebv", v_ref(G%isc:G%iec,G%jscB:G%jecB,:), &
                        spread(G%mask2dCv(G%isc:G%iec,G%jscB:G%jecB), 3, nk))
      call check_posted(error, ncid, "skeb_amp", amp_ref(G%isc:G%iec,G%jsc:G%jec,:), &
                        spread(G%mask2dT(G%isc:G%iec,G%jsc:G%jec), 3, nk))
      call check_posted(error, ncid, "psi", psi_ref(G%iscB:G%iecB,G%jscB:G%jecB,:), &
                        spread(G%mask2dBu(G%iscB:G%iecB,G%jscB:G%jecB), 3, nk))
      ierr = nf90_close(ncid)
      deallocate(ones)
    endif
    deallocate(diss, u, v, h, u_ref, v_ref, psi_ref, amp_ref, tu, tv_taper)
    deallocate(CS%skeb_diss, CS%skeb_wts, CS%taperCu, CS%taperCv, CS%area_wt, CS%Isum_area_wts)
    deallocate(CS)
  end associate
  call test_fixture_end(fx)
end subroutine test_diags

!> Check that a diagnostic in the output file has the expected values, in MKS units, where the mask is 1, to within
!! 1e-6 of the largest expected value (as the diagnostics are written as single-precision numbers), and holds the
!! missing value where the mask is 0.
subroutine check_posted(error, ncid, name, want, mask)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: name !< The name of the diagnostic
  real,             intent(in) :: want(:,:,:) !< The expected values in MKS units [a]
  real,             intent(in) :: mask(:,:,:) !< The mask of the points of the diagnostic [nondim]
  ! Local variables
  real, allocatable :: vals(:), w(:), m(:) ! The values in the file [a], the expected values [a] and the mask [nondim]
  real :: scale ! The largest expected value [a]
  integer :: n ! The number of values in the file

  call read_var(ncid, name, vals, n)
  w = pack(want, .true.) ; m = pack(mask, .true.)
  call check(error, n, size(w), more="the number of values of "//trim(name)//" in the file")
  if (n /= size(w)) return
  scale = maxval(abs(w), mask=(m > 0.0))
  call check(error, scale > 0.0, more="the expected values of "//trim(name)//" are not all zero")
  call check(error, count((m == 0.0) .and. (abs(vals - missing) > 1.0e-6*missing)), 0, &
             more="the number of masked points of "//trim(name)//" that are not missing")
  call check(error, count((m > 0.0) .and. (abs(vals - w) > 1.0e-6*scale)), 0, &
             more="the number of values of "//trim(name)//" that differ from the expected values")
end subroutine check_posted

!> Two passes of the nine-point smoother of a uniform field at u points, written out directly: each pass replaces the
!! value at an ocean point by the weighted mean over the 3x3 points around it, with the weights 4 at the point, 2 at the
!! four points that share a side and 1 at the four corners, over 16 if land points count as zero and over the sum of the
!! weights of the ocean points if not.  The first pass covers a halo of one point, as in smooth_x9_uv.
subroutine reference_smooth(G, mask, f, zero_land)
  type(ocean_grid_type), intent(in) :: G !< The ocean grid
  real, intent(in)    :: mask(G%IsdB:,G%jsd:) !< The mask of the points, with 1 for ocean [nondim]
  real, intent(inout) :: f(G%IsdB:,G%jsd:)    !< The field, which is smoothed [A]
  logical, intent(in) :: zero_land !< If true, land points count as zero
  real, allocatable :: fp(:,:) ! The field at the previous pass [A]
  real :: w, wsum ! The weight of a point and the sum of the weights [nondim]
  integer :: i, j, ii, jj, s

  allocate(fp, source=f)
  do s=1,0,-1
    fp(:,:) = f(:,:)
    do j=G%jsc-s,G%jec+s ; do i=G%iscB-s,G%iecB+s ; if (mask(i,j) > 0.0) then
      f(i,j) = 0.0 ; wsum = 0.0
      do jj=-1,1 ; do ii=-1,1
        w = merge(4.0, merge(2.0, 1.0, (ii == 0) .or. (jj == 0)), (ii == 0) .and. (jj == 0))
        f(i,j) = f(i,j) + w * mask(i+ii,j+jj) * fp(i+ii,j+jj)
        wsum = wsum + w * mask(i+ii,j+jj)
      enddo ; enddo
      if (zero_land) then ; f(i,j) = f(i,j) / 16.0 ; else ; f(i,j) = f(i,j) / (wsum + 1.0e-16) ; endif
    endif ; enddo ; enddo
  enddo
  deallocate(fp)
end subroutine reference_smooth

!> The nine-point smoother of the fields at velocity points gives, for a uniform field with a land point in it, the
!! same field as the direct two-pass average in reference_smooth when only ocean points are averaged, which leaves it
!! uniform, and a field that is reduced next to land and bounded by zero and the uniform value when land counts as
!! zero, which is the default.  The land points are not changed.
!!
!! A single point source is not smoothed symmetrically, which uniform fields cannot show: the term of the (I+1,j-1)
!! neighbor in the sums of field_u and field_v in smooth_x9_uv multiplies the mask of that point by the value at
!! (I-1,j-1) (#106), so a source gives (I+1,j+1) twice its weight and (I-1,j+1) nothing.  The test of that symmetry is
!! therefore not made, and the direct average is only compared when land does not count as zero, as the bug also
!! shows in the second pass of a uniform field that has land in it.
subroutine test_smooth(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  real, allocatable :: fu(:,:), fv(:,:), ru(:,:), fu2(:,:), mu0(:,:), mv0(:,:) ! The fields [A] and the original
                                                                                ! masks [nondim]
  real, parameter :: f0 = 3.0 ! The uniform value [A]
  integer :: i0, j0, n

  call test_fixture_init(fx, "stoch_smooth")
  associate (G => fx%G)
    allocate(fu(G%IsdB:G%IedB,G%jsd:G%jed), ru(G%IsdB:G%IedB,G%jsd:G%jed), fu2(G%IsdB:G%IedB,G%jsd:G%jed))
    allocate(mu0(G%IsdB:G%IedB,G%jsd:G%jed))
    allocate(fv(G%isd:G%ied,G%JsdB:G%JedB), mv0(G%isd:G%ied,G%JsdB:G%JedB))
    mu0(:,:) = G%mask2dCu(:,:) ; mv0(:,:) = G%mask2dCv(:,:)
    i0 = G%isc + 1 ; j0 = G%jsc + 1
    G%mask2dCu(i0,j0) = 0.0 ; G%mask2dCv(i0,j0) = 0.0
    do n=1,3
      fu(:,:) = f0 ; fv(:,:) = f0 ; ru(:,:) = f0
      if (n == 1) call smooth_x9_uv(G, fu, fv, zero_land=.false.)
      if (n == 2) call smooth_x9_uv(G, fu, fv, zero_land=.true.)
      if (n == 3) call smooth_x9_uv(G, fu, fv)
      if (n == 1) then
        call reference_smooth(G, G%mask2dCu, ru, zero_land=.false.)
        call check_real(error, maxval(abs(fu(G%iscB:G%iecB,G%jsc:G%jec) - ru(G%iscB:G%iecB,G%jsc:G%jec))), 0.0, &
                        thr=1.0e-12, more="u smoothing of a uniform field agrees with the direct average")
      endif
      if (n == 2) fu2(:,:) = fu(:,:)
      call check_real(error, fu(i0,j0), f0, thr=0.0, more="the land point of u is not changed, case "//to_string(n))
      call check_real(error, fv(i0,j0), f0, thr=0.0, more="the land point of v is not changed, case "//to_string(n))
      if (n == 1) then
        call check_real(error, maxval(abs(fu(G%iscB:G%iecB,G%jsc:G%jec) - f0)), 0.0, thr=1.0e-12, &
                        more="averaging over ocean points leaves a uniform u field unchanged")
        call check_real(error, maxval(abs(fv(G%isc:G%iec,G%jscB:G%jecB) - f0)), 0.0, thr=1.0e-12, &
                        more="averaging over ocean points leaves a uniform v field unchanged")
      else
        call check(error, fu(i0+1,j0) < f0 - 1.0e-6, .true., more="u next to land is reduced when land counts as zero")
        call check(error, fv(i0+1,j0) < f0 - 1.0e-6, .true., more="v next to land is reduced when land counts as zero")
        call check(error, all(fu(G%iscB:G%iecB,G%jsc:G%jec) <= f0 + 1.0e-12) .and. &
                          all(fu(G%iscB:G%iecB,G%jsc:G%jec) >= 0.0), .true., &
                   more="the smoothed u field is between zero and the uniform value when land counts as zero")
        if (n == 3) call check_real(error, maxval(abs(fu - fu2)), 0.0, thr=0.0, &
                                    more="land counts as zero by default")
      endif
    enddo
    G%mask2dCu(:,:) = mu0(:,:) ; G%mask2dCv(:,:) = mv0(:,:)
    deallocate(fu, fv, ru, fu2, mu0, mv0)
  end associate
  call test_fixture_end(fx)
end subroutine test_smooth

end module MOM_stochastics_tests
