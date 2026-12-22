! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the porous barriers, MOM_porous_barriers.
!!
!! The open width fraction at an interface and the open area fraction of a layer are checked at every velocity
!! point of the test grid against independent calculations.  Each velocity point is given one of six barrier
!! profiles: three that differ in the average depth of the face, which fix the shape of the three-parameter fit,
!! one of which has its sill above the flat bottom, so that the layers below the sill are completely blocked; one
!! that reaches above the sea surface; one that is flat (a vertical step at the sill); and one that is not porous.
!! The thicknesses vary from point to point, the third layer is vanished everywhere and the top layer is vanished
!! in one row.  The reference width follows the closed forms of the fit in terms of the exponent
!! p = (Davg - Dmin) / (Dmax - Davg), and the reference area is a numerical integral of that width over the part of
!! the face that is below the interface.  The tests cover the three vintages of the calculation (before 20220806, to
!! 20261231, and after), the four ways of finding the interface height at the velocity points, the bug in the widths
!! of the open layers (and that it is ignored outside of the middle vintage), the depth above which the barriers are
!! not applied, and the defaults of the parameters.  The same tests are run in non-Boussinesq mode, in which answer
!! dates before 20230701 are not used.  A separate test reads the posted diagnostics back from the output file.
module MOM_porous_barriers_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : check_var, post_secs, missing
use MOM_porous_barriers, only : porous_barrier_CS, porous_barriers_init, porous_widths_layer, porous_widths_interface
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, to_string, remove_file
use MOM_time_manager, only : set_time
use MOM_variables, only : thermo_var_ptrs, porous_barrier_type
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests, collect_harmonic_tests

integer, parameter :: ncase = 6 !< The number of barrier profiles
!> The bottom depth, the shallowest depth and the average depth of each profile [m], with negative values below the
!! sea surface.  The second profile has its sill 400 m above the flat bottom at 1000 m, the fourth reaches above
!! the sea surface and has an average depth of only 50 m (so that a default masking depth that is not 0 would show),
!! the fifth is flat and the last is not porous.
real, parameter :: dmin_m(ncase) = [-1000.0, -600.0, -1000.0, -1000.0, -500.0, 0.0]
real, parameter :: dmax_m(ncase) = [ -400.0, -400.0,  -400.0,   100.0, -500.0, 0.0]
real, parameter :: davg_m(ncase) = [ -800.0, -500.0,  -500.0,   -50.0, -500.0, 0.0]
real, parameter :: unset = 5.0   !< The value that the open fractions are set to before the calls [nondim]
real, parameter :: tol = 1.0e-5  !< The tolerance for the fractions that are found by numerical integration [nondim]
real, parameter :: dt_diag = 1000.0 !< The averaging interval that is enabled for the diagnostics [s]
integer, parameter :: ETA_MAX = 1, ETA_MIN = 2, ETA_ARITH = 3, ETA_HARM = 4 !< The ways to find interface heights

contains

!> Collect the tests of the porous barriers
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("widths before 20220806", test_old), &
    new_unittest("widths of the middle vintage with the bug", test_middle_bug), &
    new_unittest("widths of the middle vintage without the bug", test_middle), &
    new_unittest("widths of the newest vintage", test_new), &
    new_unittest("interface heights at velocity points", test_interp), &
    new_unittest("masking depth", test_mask), &
    new_unittest("defaults of the parameters", test_defaults), &
    new_unittest("checksums of the weights", test_debug) ]
end subroutine collect_tests

!> Collect the test of the diagnostics of the porous barriers
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("porous barrier diagnostics", test_diags) ]
end subroutine collect_diag_tests

!> Collect the test of the harmonic mean of the interface heights with surface heights of opposite signs, which
!! fails because of a bug in the module (#294)
subroutine collect_harmonic_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("harmonic mean of surface heights of opposite signs (#294)", &
                         test_harmonic_sign) ]
end subroutine collect_harmonic_tests

!> The reference open width fraction at a height eta of a face with the given barrier heights, all in the same
!! units [nondim]
function width_ref(dmin, dmax, davg, eta) result(w)
  real, intent(in) :: dmin !< The deepest height of the face [Z ~> m]
  real, intent(in) :: dmax !< The shallowest height of the face [Z ~> m]
  real, intent(in) :: davg !< The average height of the face [Z ~> m]
  real, intent(in) :: eta  !< The height of the interface [Z ~> m]
  real :: w !< The open fraction of the width [nondim]
  real :: p, zeta ! The exponent of the fit and the fractional height [nondim]

  if (eta <= dmin) then
    w = 0.0
  elseif (eta > dmax) then
    w = 1.0
  else
    p = (davg - dmin) / (dmax - davg)
    zeta = (eta - dmin) / (dmax - dmin)
    if (p < 1.0) then
      w = zeta**p
    elseif (p == 1.0) then
      w = zeta
    else
      w = 1.0 - (1.0 - zeta)**(1.0 / p)
    endif
  endif
end function width_ref

!> The reference integral of the open width from the bottom of a face to a height eta, by the midpoint rule [Z ~> m]
function area_ref(dmin, dmax, davg, eta) result(area)
  real, intent(in) :: dmin !< The deepest height of the face [Z ~> m]
  real, intent(in) :: dmax !< The shallowest height of the face [Z ~> m]
  real, intent(in) :: davg !< The average height of the face [Z ~> m]
  real, intent(in) :: eta  !< The height of the interface [Z ~> m]
  real :: area !< The open area per unit width of the face below eta [Z ~> m]
  integer, parameter :: n = 20000 ! The number of intervals
  real :: top, dz ! The top of the integral and the size of an interval [Z ~> m]
  integer :: m

  area = 0.0
  if (eta <= dmin) return
  top = min(eta, dmax)
  dz = (top - dmin) / real(n)
  do m=1,n
    area = area + dz * width_ref(dmin, dmax, davg, dmin + (real(m) - 0.5) * dz)
  enddo
  if (eta > dmax) area = area + (eta - dmax)
end function area_ref

!> The reference interface height at a velocity point from the heights in the two cells next to it [Z ~> m]
function eta_ref(e1, e2, interp, dz_neglect) result(e)
  real,    intent(in) :: e1 !< The interface height in the first cell [Z ~> m]
  real,    intent(in) :: e2 !< The interface height in the second cell [Z ~> m]
  integer, intent(in) :: interp !< The way to combine them
  real,    intent(in) :: dz_neglect !< A negligible height [Z ~> m]
  real :: e !< The interface height at the velocity point [Z ~> m]

  select case (interp)
    case (ETA_MAX) ; e = max(e1, e2)
    case (ETA_MIN) ; e = min(e1, e2)
    case (ETA_ARITH) ; e = 0.5 * (e1 + e2)
    case default ; e = 2.0 * (e1 * e2) / (e1 + e2 + dz_neglect)
  end select
end function eta_ref

!> The thickness of a layer in a cell [m], which differs from cell to cell.  The third layer is vanished everywhere,
!! and the top layer is vanished in the row j_thin.  The thicknesses are such that the vanished third layer is
!! exactly at the top of some barriers (at 400 m and 500 m depth), where the vintages differ.
function thickness_m(i, j, k, j_thin) result(h)
  integer, intent(in) :: i !< The i-index of the cell
  integer, intent(in) :: j !< The j-index of the cell
  integer, intent(in) :: k !< The layer
  integer, intent(in) :: j_thin !< The row in which the top layer is vanished
  real :: h !< The thickness [m]

  h = 177.5 + 20.0 * real(modulo(i, 5)) + 10.0 * real(modulo(j, 3)) + 5.0 * real(k)
  if (k == 3) h = 0.0
  if ((k == 1) .and. (j == j_thin)) h = 0.0
end function thickness_m

!> The profile of the face at a velocity point, which depends on its indices
function case_of(i, j) result(c)
  integer, intent(in) :: i !< The i-index of the point
  integer, intent(in) :: j !< The j-index of the point
  integer :: c !< The profile of the barrier, from 1 to ncase

  c = modulo(i + 2*j, ncase) + 1
end function case_of

!> Set the barrier depths of the grid, and return the old ones.  The profile of each face depends on its indices,
!! unless a single profile is given for all of them.
subroutine set_barriers(G, US, old, uniform_m)
  use MOM_grid, only : ocean_grid_type
  use MOM_unit_scaling, only : unit_scale_type
  type(ocean_grid_type), intent(inout) :: G  !< The grid
  type(unit_scale_type), intent(in)    :: US !< The unit scaling
  real, allocatable,     intent(inout) :: old(:,:,:) !< The depths of the barriers that were in the grid [Z ~> m]
  real, optional,        intent(in)    :: uniform_m(3) !< The bottom, shallowest and average depths of a profile
                                                       !! that is used at every face [m]
  real :: dmn(ncase), dmx(ncase), dav(ncase) ! The profiles that are used [m]
  integer :: i, j, c

  if (.not.allocated(old)) then
    allocate(old(size(G%porous_DminU,1)+size(G%porous_DminV,1), size(G%porous_DminU,2)+size(G%porous_DminV,2), 6))
    old(:,:,:) = 0.0
    old(1:size(G%porous_DminU,1),1:size(G%porous_DminU,2),1) = G%porous_DminU(:,:)
    old(1:size(G%porous_DminU,1),1:size(G%porous_DminU,2),2) = G%porous_DmaxU(:,:)
    old(1:size(G%porous_DminU,1),1:size(G%porous_DminU,2),3) = G%porous_DavgU(:,:)
    old(1:size(G%porous_DminV,1),1:size(G%porous_DminV,2),4) = G%porous_DminV(:,:)
    old(1:size(G%porous_DminV,1),1:size(G%porous_DminV,2),5) = G%porous_DmaxV(:,:)
    old(1:size(G%porous_DminV,1),1:size(G%porous_DminV,2),6) = G%porous_DavgV(:,:)
  endif
  dmn(:) = dmin_m(:) ; dmx(:) = dmax_m(:) ; dav(:) = davg_m(:)
  if (present(uniform_m)) then
    dmn(:) = uniform_m(1) ; dmx(:) = uniform_m(2) ; dav(:) = uniform_m(3)
  endif
  do j=G%jsd,G%jed ; do I=G%IsdB,G%IedB
    c = case_of(I, j)
    G%porous_DminU(I,j) = dmn(c) * US%m_to_Z ; G%porous_DmaxU(I,j) = dmx(c) * US%m_to_Z
    G%porous_DavgU(I,j) = dav(c) * US%m_to_Z
  enddo ; enddo
  do J=G%JsdB,G%JedB ; do i=G%isd,G%ied
    c = case_of(i+1, J)
    G%porous_DminV(i,J) = dmn(c) * US%m_to_Z ; G%porous_DmaxV(i,J) = dmx(c) * US%m_to_Z
    G%porous_DavgV(i,J) = dav(c) * US%m_to_Z
  enddo ; enddo
end subroutine set_barriers

!> Give the barrier depths back to the grid
subroutine restore_barriers(G, old)
  use MOM_grid, only : ocean_grid_type
  type(ocean_grid_type), intent(inout) :: G  !< The grid
  real, allocatable,     intent(inout) :: old(:,:,:) !< The depths of the barriers to put back [Z ~> m]

  G%porous_DminU(:,:) = old(1:size(G%porous_DminU,1),1:size(G%porous_DminU,2),1)
  G%porous_DmaxU(:,:) = old(1:size(G%porous_DminU,1),1:size(G%porous_DminU,2),2)
  G%porous_DavgU(:,:) = old(1:size(G%porous_DminU,1),1:size(G%porous_DminU,2),3)
  G%porous_DminV(:,:) = old(1:size(G%porous_DminV,1),1:size(G%porous_DminV,2),4)
  G%porous_DmaxV(:,:) = old(1:size(G%porous_DminV,1),1:size(G%porous_DminV,2),5)
  G%porous_DavgV(:,:) = old(1:size(G%porous_DminV,1),1:size(G%porous_DminV,2),6)
  deallocate(old)
end subroutine restore_barriers

!> Set the layer thicknesses from thicknesses in m, and the interface heights in the cells in the same way as
!! find_eta does, which in non-Boussinesq mode without an equation of state uses the layer densities.
subroutine set_thicknesses(G, GV, US, dz_m, h, eta)
  use MOM_grid, only : ocean_grid_type
  use MOM_unit_scaling, only : unit_scale_type
  use MOM_verticalGrid, only : verticalGrid_type
  type(ocean_grid_type),   intent(in)  :: G  !< The grid
  type(verticalGrid_type), intent(in)  :: GV !< The vertical grid
  type(unit_scale_type),   intent(in)  :: US !< The unit scaling
  real, intent(in)  :: dz_m(G%isd:,G%jsd:,:) !< The vertical extents of the layers [m]
  real, intent(out) :: h(G%isd:,G%jsd:,:)    !< The layer thicknesses [H ~> m or kg m-2]
  real, intent(out) :: eta(G%isd:,G%jsd:,:)  !< The interface heights [Z ~> m]
  integer :: i, j, k, nk

  nk = GV%ke
  do k=1,nk ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
    if (GV%Boussinesq) then
      h(i,j,k) = dz_m(i,j,k) * GV%m_to_H
    else
      h(i,j,k) = ((dz_m(i,j,k) * US%m_to_Z) * GV%Rlay(k)) * GV%RZ_to_H
    endif
  enddo ; enddo ; enddo
  do j=G%jsd,G%jed ; do i=G%isd,G%ied
    eta(i,j,nk+1) = -G%bathyT(i,j)
    do k=nk,1,-1
      if (GV%Boussinesq) then
        eta(i,j,k) = eta(i,j,k+1) + h(i,j,k) * GV%H_to_Z
      else
        eta(i,j,k) = eta(i,j,k+1) + GV%H_to_RZ*h(i,j,k) / GV%Rlay(k)
      endif
    enddo
  enddo ; enddo
end subroutine set_thicknesses

!> Call the porous barriers with the given options, and check the open fractions of the layers and the open widths
!! of the interfaces at every velocity point against the references.
subroutine run_case(error, name, answer_date, interp, bug, mask_m, debug, do_diags, hfac, params_in)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: name !< A name for the case
  integer, intent(in) :: answer_date !< The answer date of the weights that is set or expected
  integer, intent(in) :: interp !< How the interface heights at velocity points are found
  logical, intent(in) :: bug !< The value of PORBAR_INTERFACE_BUG that is set or expected
  real,    intent(in) :: mask_m !< The depth above which the barriers are not applied [m]
  logical, intent(in), optional :: debug !< If present and true, switch on the checksums
  logical, intent(in), optional :: do_diags !< If present and true, post the diagnostics too and check them
  real,    intent(in), optional :: hfac !< A factor that reduces the thicknesses, which keeps every interface below
                                        !! the sea surface [nondim]
  character(len=*), intent(in), optional :: params_in(:) !< If present, the parameter lines that are used in place
                                        !! of setting the four PORBAR_ parameters, whose values are then expected to
                                        !! be those given by the other arguments

  type(test_fixture_type) :: fx ! The test fixture
  type(porous_barrier_CS) :: CS ! The control structure
  type(porous_barrier_type) :: pbv ! The open fractions
  type(thermo_var_ptrs) :: tv ! The (unused) thermodynamic state
  real, allocatable :: old(:,:,:) ! The barriers that were in the grid [Z ~> m]
  real, allocatable :: dz_m(:,:,:) ! The vertical extents of the layers [m]
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: eta(:,:,:) ! The interface heights in cells [Z ~> m]
  real :: dmask ! The height above which the barriers are not applied [Z ~> m]
  real :: err_a, err_w, err_unset ! The largest differences from the references [nondim]
  real :: dz_min ! The minimum thickness [Z ~> m]
  integer :: i, j, k, nk, uv, adate, j_thin
  integer :: n_part_a, n_part_w, bad_a, bad_w ! Numbers of partly open and wrong layers and interfaces
  integer :: n_blocked ! The number of thick layers that are below the sill of a porous face
  integer :: n_van0, n_van1 ! The numbers of vanished layers in the barrier and above it at porous faces
  integer :: n_edge ! The number of vanished layers exactly at the top of a porous barrier
  integer :: n_bugpts ! The number of interfaces whose widths are changed by PORBAR_INTERFACE_BUG
  integer :: n_used(ncase) ! The number of velocity points with each profile
  real :: thick_fac ! The factor by which the thicknesses are multiplied [nondim]
  logical :: bug_on, call_diags, full_set
  character(len=200), allocatable :: params(:)
  character(len=20) :: interp_name(4) = [character(len=20) :: "MAX", "MIN", "ARITHMETIC", "HARMONIC"]

  if (present(params_in)) then
    allocate(params(size(params_in)+1))
    do k=1,size(params_in) ; params(k) = params_in(k) ; enddo
  else
    allocate(params(5))
    params(1) = "PORBAR_ANSWER_DATE = "//to_string(answer_date)
    params(2) = "PORBAR_ETA_INTERP = """//trim(interp_name(interp))//""""
    params(3) = "PORBAR_INTERFACE_BUG = "//merge("True ", "False", bug)
    params(4) = "PORBAR_MASKING_DEPTH = "//to_string(mask_m)
  endif
  params(size(params)) = "DEBUG = False"
  if (present(debug)) params(size(params)) = "DEBUG = "//merge("True ", "False", debug)
  call_diags = .false. ; if (present(do_diags)) call_diags = do_diags
  thick_fac = 1.0 ; if (present(hfac)) thick_fac = hfac
  call test_fixture_init(fx, name, params)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    nk = GV%ke
    ! In non-Boussinesq mode the module uses no answer date before 20230701.
    adate = answer_date ; if (.not.GV%Boussinesq) adate = max(answer_date, 20230701)
    j_thin = G%jsc + 1
    call set_barriers(G, US, old)
    call porous_barriers_init(fx%Time, GV, US, fx%PF, fx%diag, CS)
    allocate(pbv%por_face_areaU(G%IsdB:G%IedB,G%jsd:G%jed,nk), source=unset)
    allocate(pbv%por_face_areaV(G%isd:G%ied,G%JsdB:G%JedB,nk), source=unset)
    allocate(pbv%por_layer_widthU(G%IsdB:G%IedB,G%jsd:G%jed,nk+1), source=unset)
    allocate(pbv%por_layer_widthV(G%isd:G%ied,G%JsdB:G%JedB,nk+1), source=unset)
    allocate(dz_m(G%isd:G%ied,G%jsd:G%jed,nk), h(G%isd:G%ied,G%jsd:G%jed,nk), eta(G%isd:G%ied,G%jsd:G%jed,nk+1))
    do k=1,nk ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
      dz_m(i,j,k) = thick_fac * thickness_m(i, j, k, j_thin)
    enddo ; enddo ; enddo
    call set_thicknesses(G, GV, US, dz_m, h, eta)

    if (call_diags) call enable_averaging(dt_diag, set_time(post_secs), fx%diag)
    call porous_widths_layer(h, tv, G, GV, US, pbv, CS)
    call porous_widths_interface(h, tv, G, GV, US, pbv, CS)
    if (call_diags) call disable_averaging(fx%diag)

    dmask = 0.0 ; if (adate >= 20220806) dmask = -mask_m * US%m_to_Z
    bug_on = (bug .and. (adate >= 20220806) .and. (adate <= 20261231))
    dz_min = GV%Angstrom_Z
    n_part_a = 0 ; n_part_w = 0 ; err_a = 0.0 ; err_w = 0.0 ; err_unset = 0.0 ; bad_a = 0 ; bad_w = 0
    n_blocked = 0 ; n_van0 = 0 ; n_van1 = 0 ; n_edge = 0 ; n_bugpts = 0 ; n_used(:) = 0
    do uv=1,2
      if (uv == 1) then
        do j=G%jsc,G%jec ; do I=G%IscB,G%IecB
          call check_point(case_of(I, j), G%porous_DminU(I,j), G%porous_DmaxU(I,j), G%porous_DavgU(I,j), &
                           pbv%por_face_areaU(I,j,:), pbv%por_layer_widthU(I,j,:), eta(i,j,:), eta(i+1,j,:))
        enddo ; enddo
      else
        do J=G%JscB,G%JecB ; do i=G%isc,G%iec
          call check_point(case_of(i+1, J), G%porous_DminV(i,J), G%porous_DmaxV(i,J), G%porous_DavgV(i,J), &
                           pbv%por_face_areaV(i,J,:), pbv%por_layer_widthV(i,J,:), eta(i,j,:), eta(i,j+1,:))
        enddo ; enddo
      endif
    enddo
    call check_real(error, err_a, 0.0, thr=tol, more=name//": the open area fractions of the layers agree with the "//&
                    "integral of the width, "//to_string(bad_a)//" points differ")
    call check_real(error, err_w, 0.0, thr=1.0e-10, more=name//": the open widths of the interfaces agree with "//&
                    "the fit, "//to_string(bad_w)//" points differ")
    call check_real(error, err_unset, 0.0, thr=0.0, more=name//": the weights of the points that are not "//&
                    "treated are as the answer date requires")
    ! The cases are set up so that these parts of the calculation are reached.
    call check(error, n_part_a > 10, more=name//": many layers are partly open, "//to_string(n_part_a))
    call check(error, n_part_w > 10, more=name//": many interfaces are partly open, "//to_string(n_part_w))
    call check(error, all(n_used(:) > 0), more=name//": every barrier profile is used")
    ! With a masking depth of 500 m or more, the faces whose sills are above the bottom are not porous.
    full_set = ((mask_m < 500.0) .or. (adate < 20220806))
    if (full_set) call check(error, n_blocked > 0, more=name//": some layers are below the sill of a porous face, "//&
                             to_string(n_blocked))
    call check(error, n_van0 > 0, more=name//": some vanished layers are in a porous barrier, "//to_string(n_van0))
    if (full_set .and. (thick_fac == 1.0) .and. (adate >= 20220806)) &
      call check(error, n_van1 > 0, more=name//": some vanished layers are above a porous barrier, "//&
                 to_string(n_van1))
    ! In Boussinesq mode, the heights of the vanished third layer are exact, and some are at the top of a barrier.
    if (full_set .and. (thick_fac == 1.0) .and. GV%Boussinesq) &
      call check(error, n_edge > 0, more=name//": some vanished layers are at the top of a porous barrier, "//&
                 to_string(n_edge))
    if (bug .and. (thick_fac == 1.0)) &
      call check(error, n_bugpts > 0, more=name//": PORBAR_INTERFACE_BUG would change some widths, "//&
                 to_string(n_bugpts))
    if (call_diags) call check_diag_file(error, fx, pbv)
    call restore_barriers(G, old)
  end associate
  call test_fixture_end(fx)

contains

  !> Compare the results at one velocity point with the references
  subroutine check_point(c, dmn_u, dmx_u, dav_u, area_u, width_u, ea, eb)
    integer, intent(in) :: c !< The profile of the face
    real, intent(in) :: dmn_u !< The deepest height of the face [Z ~> m]
    real, intent(in) :: dmx_u !< The shallowest height of the face [Z ~> m]
    real, intent(in) :: dav_u !< The average height of the face [Z ~> m]
    real, intent(in) :: area_u(:) !< The open area fractions of the layers [nondim]
    real, intent(in) :: width_u(:) !< The open widths at the interfaces [nondim]
    real, intent(in) :: ea(:) !< The interface heights in the first cell [Z ~> m]
    real, intent(in) :: eb(:) !< The interface heights in the second cell [Z ~> m]
    real :: ex, th ! The expected value and layer thickness [nondim] or [Z ~> m]
    real :: ef(nk+1) ! The interface heights at the point [Z ~> m]
    integer :: kk
    logical :: porous, open_col
    logical :: open_above ! True if the face is fully open from an interface below the layer upward
    logical :: skip(nk+1) ! If true, the harmonic mean is too sensitive to rounding to be compared

    n_used(c) = n_used(c) + 1
    do kk=1,nk+1
      ef(kk) = eta_ref(ea(kk), eb(kk), interp, fx%GV%dZ_subroundoff)
      ! The harmonic mean is not well conditioned where the two heights nearly cancel, and the column on the other
      ! side of a wall (a halo point with no depth) has heights that are above the sea surface.  Where the heights
      ! have opposite signs, the harmonic mean is not between them and can be far below both (#294,
      ! which test_MOM_porous_barriers_harmonic shows), so those points are not compared here.
      skip(kk) = ((interp == ETA_HARM) .and. ((abs(ea(kk) + eb(kk)) < 5.0 * fx%US%m_to_Z) .or. &
                                              (ea(nk+1) * eb(nk+1) <= 0.0)))
    enddo
    porous = (dav_u < dmask)
    open_col = bug_on .and. (ef(1) > dmx_u)
    do kk=1,nk
      if (skip(kk) .or. skip(kk+1)) then
        cycle
      elseif (porous) then
        th = ef(kk) - ef(kk+1)
        if ((th - dz_min <= 0.0) .and. (ef(kk+1) == dmx_u)) n_edge = n_edge + 1
        ! From 20220806 the layers above an interface that is above the barrier (or at its top, from 20270101)
        ! are open, whatever their thickness, as the width is 1 there.
        if (adate > 20261231) then
          open_above = any(ef(kk+1:nk) >= dmx_u) .or. (ef(nk+1) > dmx_u)
        else
          open_above = any(ef(kk+1:nk+1) > dmx_u)
        endif
        if ((adate < 20220806) .and. (th <= 0.0)) then
          ex = 0.0 ; n_van0 = n_van0 + 1
        elseif ((adate >= 20220806) .and. open_above) then
          ex = 1.0 ; if (th - dz_min <= 0.0) n_van1 = n_van1 + 1
        elseif ((adate >= 20220806) .and. (th - dz_min <= 0.0)) then
          ! A vanished layer within the barrier is closed (the module notes that its open width at the
          ! interface might be a better choice).
          ex = 0.0 ; n_van0 = n_van0 + 1
        else
          ex = (area_ref(dmn_u, dmx_u, dav_u, ef(kk)) - area_ref(dmn_u, dmx_u, dav_u, ef(kk+1))) / th
          if (adate >= 20220806) ex = min(1.0, ex)
          if ((ef(kk) < dmn_u) .and. (th > dz_min)) n_blocked = n_blocked + 1
        endif
        if ((ex > 0.01) .and. (ex < 0.99)) n_part_a = n_part_a + 1
        if (abs(area_u(kk) - ex) > tol) bad_a = bad_a + 1
        err_a = max(err_a, abs(area_u(kk) - ex))
      elseif (adate >= 20220806) then
        err_a = max(err_a, abs(area_u(kk) - 1.0))
      else
        err_unset = max(err_unset, abs(area_u(kk) - unset))
      endif
    enddo
    do kk=1,nk+1
      if (skip(kk)) then
        cycle
      elseif (porous) then
        ex = width_ref(dmn_u, dmx_u, dav_u, ef(kk))
        if ((ef(1) > dmx_u) .and. (ex < 0.99)) n_bugpts = n_bugpts + 1
        if (open_col) ex = 1.0
        if ((ex > 0.01) .and. (ex < 0.99)) n_part_w = n_part_w + 1
        if (abs(width_u(kk) - ex) > 1.0e-10) bad_w = bad_w + 1
        err_w = max(err_w, abs(width_u(kk) - ex))
      elseif (adate >= 20220806) then
        err_w = max(err_w, abs(width_u(kk) - 1.0))
      else
        err_unset = max(err_unset, abs(width_u(kk) - unset))
      endif
    enddo
  end subroutine check_point
end subroutine run_case

!> Close the diagnostics, which writes them to unit_test_diags.nc, and check that the four diagnostics in the file
!! are the weights that were found, with the missing value at the faces that are land.
subroutine check_diag_file(error, fx, pbv)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type),   intent(inout) :: fx  !< The model setup
  type(porous_barrier_type), intent(in)    :: pbv !< The open fractions that were found
  real, allocatable :: exp_u(:,:,:), exp_v(:,:,:) ! The expected diagnostics [nondim]
  integer :: ncid, ierr, i, j, nk, nl, n

  nk = fx%GV%ke
  call diag_mediator_end(set_time(post_secs), fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr /= nf90_noerr) return
  associate (G => fx%G)
    do n=1,2
      nl = nk ; if (n == 2) nl = nk + 1
      allocate(exp_u(G%IscB:G%IecB,G%jsc:G%jec,nl), exp_v(G%isc:G%iec,G%JscB:G%JecB,nl))
      do j=G%jsc,G%jec ; do I=G%IscB,G%IecB
        if (G%mask2dCu(I,j) == 0.0) then
          exp_u(I,j,:) = missing
        elseif (n == 1) then
          exp_u(I,j,:) = pbv%por_face_areaU(I,j,:)
        else
          exp_u(I,j,:) = pbv%por_layer_widthU(I,j,:)
        endif
      enddo ; enddo
      do J=G%JscB,G%JecB ; do i=G%isc,G%iec
        if (G%mask2dCv(i,J) == 0.0) then
          exp_v(i,J,:) = missing
        elseif (n == 1) then
          exp_v(i,J,:) = pbv%por_face_areaV(i,J,:)
        else
          exp_v(i,J,:) = pbv%por_layer_widthV(i,J,:)
        endif
      enddo ; enddo
      ! The diagnostics vary from point to point, so that a diagnostic that is posted from the wrong array, layer
      ! or face, or is scaled, would differ.
      call check(error, maxval(exp_u, mask=(exp_u<=1.0)) - minval(exp_u) > 0.5, &
                 more="the expected u-point diagnostics vary, "//to_string(n))
      call check(error, maxval(exp_v, mask=(exp_v<=1.0)) - minval(exp_v) > 0.5, &
                 more="the expected v-point diagnostics vary, "//to_string(n))
      if (n == 1) then
        call check_var(error, ncid, "por_face_areaU", exp_u)
        call check_var(error, ncid, "por_face_areaV", exp_v)
      else
        call check_var(error, ncid, "por_layer_widthU", exp_u)
        call check_var(error, ncid, "por_layer_widthV", exp_v)
      endif
      deallocate(exp_u, exp_v)
    enddo
  end associate
  ierr = nf90_close(ncid)
  call remove_file("unit_test_diags.nc")
end subroutine check_diag_file

!> The oldest vintage, which applies the barriers everywhere with no limit of 1 on the open area
subroutine test_old(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_case(error, "old", 20210101, ETA_MAX, .true., 0.0)
end subroutine test_old

!> The middle vintage with the bug in the interface widths, which are open in the whole column if the surface is open
subroutine test_middle_bug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_case(error, "middle with bug", 20230101, ETA_MAX, .true., 0.0)
end subroutine test_middle_bug

!> The middle vintage without the bug
subroutine test_middle(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_case(error, "middle", 20230101, ETA_MAX, .false., 0.0)
end subroutine test_middle

!> The newest vintage, which uses expressions with fewer divisions and gives the same values.  The bug in the
!! interface widths is asked for, and must be ignored.
subroutine test_new(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_case(error, "new", 20271231, ETA_MAX, .true., 0.0)
end subroutine test_new

!> The three other ways to find the interface heights at velocity points, in two vintages
subroutine test_interp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_case(error, "interp MIN", 20230101, ETA_MIN, .false., 0.0, hfac=0.5)
  call run_case(error, "interp ARITHMETIC", 20230101, ETA_ARITH, .false., 0.0, hfac=0.5)
  call run_case(error, "interp HARMONIC", 20230101, ETA_HARM, .false., 0.0, hfac=0.5)
  call run_case(error, "interp MIN old", 20210101, ETA_MIN, .false., 0.0, hfac=0.5)
  call run_case(error, "interp ARITHMETIC new", 20271231, ETA_ARITH, .false., 0.0, hfac=0.5)
  call run_case(error, "interp HARMONIC new", 20271231, ETA_HARM, .false., 0.0, hfac=0.5)
end subroutine test_interp

!> Barriers on faces whose average depth is shallower than the masking depth are not applied
subroutine test_mask(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_case(error, "mask 600 m", 20230101, ETA_MAX, .false., 600.0)
  call run_case(error, "mask 450 m new", 20271231, ETA_MAX, .false., 450.0)
  ! Before 20220806 the masking depth is not used.
  call run_case(error, "mask 600 m old", 20210101, ETA_MAX, .false., 600.0)
end subroutine test_mask

!> With none of the parameters of the module set, the answer date is 20261201 (the middle vintage), the bug in the
!! interface widths is on (as ENABLE_BUGS_BY_DEFAULT is true by default), the interface heights at the velocity
!! points are the higher of the two, and the barriers are applied everywhere.  DEFAULT_ANSWER_DATE sets the answer
!! date up to 20261201, and ENABLE_BUGS_BY_DEFAULT sets the bug.
subroutine test_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=40), allocatable :: none(:) ! No parameter lines

  allocate(none(0))
  call run_case(error, "defaults", 20261201, ETA_MAX, .true., 0.0, params_in=none)
  call run_case(error, "defaults old date", 20210101, ETA_MAX, .true., 0.0, &
                params_in=[character(len=40) :: "DEFAULT_ANSWER_DATE = 20210101"])
  call run_case(error, "defaults late date no bugs", 20261201, ETA_MAX, .false., 0.0, &
                params_in=[character(len=40) :: "DEFAULT_ANSWER_DATE = 20990101", "ENABLE_BUGS_BY_DEFAULT = False"])
end subroutine test_defaults

!> The checksums that are written with DEBUG
subroutine test_debug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_case(error, "debug", 20230101, ETA_MAX, .false., 0.0, debug=.true.)
end subroutine test_debug

!> The weights are as before when the diagnostics are requested and posted, and the diagnostics that are written
!! are the weights
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_case(error, "diagnostics", 20230101, ETA_MAX, .false., 0.0, do_diags=.true.)
end subroutine test_diags

!> The open area of the top layer and the open width at the surface at u-points with the HARMONIC interface
!! heights are between the values with the MIN and MAX interface heights, as the harmonic mean of the surface
!! heights in the two cells is meant to be between them.  The surface heights are 0.5 m in the cells at isc, and
!! -0.499 m and -0.501 m in the cells at isc+1 in the first two rows, with five layers of 200 m over the flat bottom at
!! 1000 m and a barrier with Dmin, Dmax and Davg of -1000, -100 and -550 m at every face.  With heights of opposite
!! signs the harmonic mean 2ab/(a+b) is not between them: it is -499 m for the first pair, which is below the second
!! interface, so the top layer is closed and its open width at the surface is 0.56, and +501 m for the second pair
!! (#294).
subroutine test_harmonic_sign(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: area(3,2), width(3,2) ! The top-layer areas and surface widths with MIN, MAX and HARMONIC [nondim]
  integer :: m, n

  do m=1,3
    call harmonic_case(m, area(m,:), width(m,:))
  enddo
  do n=1,2
    call check(error, (area(3,n) >= min(area(1,n), area(2,n)) - 1.0e-12) .and. &
                      (area(3,n) <= max(area(1,n), area(2,n)) + 1.0e-12), &
               more="#294: with surface heights 0.5 and "//trim(merge("-0.499", "-0.501", n==1))//&
               " m, the open area of the top layer with HARMONIC, "//to_string(area(3,n))//", is between "//&
               "those with MIN and MAX, "//to_string(area(1,n))//" and "//to_string(area(2,n)))
    call check(error, (width(3,n) >= min(width(1,n), width(2,n)) - 1.0e-12) .and. &
                      (width(3,n) <= max(width(1,n), width(2,n)) + 1.0e-12), &
               more="#294: with surface heights 0.5 and "//trim(merge("-0.499", "-0.501", n==1))//&
               " m, the open width at the surface with HARMONIC, "//to_string(width(3,n))//", is between "//&
               "those with MIN and MAX, "//to_string(width(1,n))//" and "//to_string(width(2,n)))
  enddo
end subroutine test_harmonic_sign

!> Find the open area of the top layer and the open width at the surface at the u-points east of the cells at isc in
!! the first two rows, for test_harmonic_sign
subroutine harmonic_case(interp, area, width)
  integer, intent(in)  :: interp   !< How the interface heights at velocity points are found: 1 for MIN, 2 for
                                   !! MAX and 3 for HARMONIC
  real,    intent(out) :: area(2)  !< The open area fractions of the top layer at the two points [nondim]
  real,    intent(out) :: width(2) !< The open width fractions at the surface at the two points [nondim]
  type(test_fixture_type) :: fx ! The test fixture
  type(porous_barrier_CS) :: CS ! The control structure
  type(porous_barrier_type) :: pbv ! The open fractions
  type(thermo_var_ptrs) :: tv ! The (unused) thermodynamic state
  real, allocatable :: old(:,:,:) ! The barriers that were in the grid [Z ~> m]
  real, allocatable :: dz_m(:,:,:) ! The vertical extents of the layers [m]
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: eta(:,:,:) ! The interface heights in cells [Z ~> m]
  character(len=20) :: interp_name(3) = [character(len=20) :: "MIN", "MAX", "HARMONIC"]
  integer :: nk, n

  call test_fixture_init(fx, "harmonic_"//trim(interp_name(interp)), [character(len=60) :: &
      "PORBAR_ANSWER_DATE = 20230101", "PORBAR_ETA_INTERP = """//trim(interp_name(interp))//"""", &
      "PORBAR_INTERFACE_BUG = False", "PORBAR_MASKING_DEPTH = 0.0"])
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    nk = GV%ke
    call set_barriers(G, US, old, uniform_m=[-1000.0, -100.0, -550.0])
    call porous_barriers_init(fx%Time, GV, US, fx%PF, fx%diag, CS)
    allocate(pbv%por_face_areaU(G%IsdB:G%IedB,G%jsd:G%jed,nk), source=unset)
    allocate(pbv%por_face_areaV(G%isd:G%ied,G%JsdB:G%JedB,nk), source=unset)
    allocate(pbv%por_layer_widthU(G%IsdB:G%IedB,G%jsd:G%jed,nk+1), source=unset)
    allocate(pbv%por_layer_widthV(G%isd:G%ied,G%JsdB:G%JedB,nk+1), source=unset)
    allocate(dz_m(G%isd:G%ied,G%jsd:G%jed,nk), h(G%isd:G%ied,G%jsd:G%jed,nk), eta(G%isd:G%ied,G%jsd:G%jed,nk+1))
    dz_m(:,:,:) = 1000.0 / real(nk)
    dz_m(G%isc,G%jsc,1) = dz_m(G%isc,G%jsc,1) + 0.5 ; dz_m(G%isc+1,G%jsc,1) = dz_m(G%isc+1,G%jsc,1) - 0.499
    dz_m(G%isc,G%jsc+1,1) = dz_m(G%isc,G%jsc+1,1) + 0.5 ; dz_m(G%isc+1,G%jsc+1,1) = dz_m(G%isc+1,G%jsc+1,1) - 0.501
    call set_thicknesses(G, GV, US, dz_m, h, eta)
    call porous_widths_layer(h, tv, G, GV, US, pbv, CS)
    call porous_widths_interface(h, tv, G, GV, US, pbv, CS)
    do n=1,2
      area(n) = pbv%por_face_areaU(G%isc,G%jsc+n-1,1)
      width(n) = pbv%por_layer_widthU(G%isc,G%jsc+n-1,1)
    enddo
    call restore_barriers(G, old)
  end associate
  call test_fixture_end(fx)
end subroutine harmonic_case

end module MOM_porous_barriers_tests
