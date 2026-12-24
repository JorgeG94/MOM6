! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the sponge set-up routines of the DOME, DOME2d, dumbbell, dense water and Phillips configurations in
!! src/user.
!!
!! The grid of these tests is 400 x 300 km, with cell centers at x = -150, -50, 50 and 150 km (so the fractional
!! positions in the domain are 0.125, 0.375, 0.625 and 0.875) and y = -100, 0 and 100 km, with 5 layers and a
!! maximum depth of 1000 m, which are set by the drivers.  The depths that are passed to the routines are different
!! in every column, 1000 - d(i0) - 230 (j0 - 1) m for the column (i0,j0) counted from 1 at the southwest corner,
!! with d = 0, 100, 300 and 200 m, so between 240 and 1000 m, which cuts off the deeper resting layers of most
!! columns.  The last column of the southern row, which is in the sponges of all of the tests of DOME2d and dense
!! water, is 800 m deep, at a resting interface, where the bottom layer of the targets has to be one Angstrom (or
!! the minimum thickness) thick and not empty.  The restoring rates
!! and target profiles that the routines store in the sponge control structures are compared, in every sponge
!! column, with values worked out by hand or from the closed forms of cut_eta and cut_dz.  Expected values are in
!! MKS units, so that when the tests are run with dimensional rescaling they check the unit conversions.
!!
!! Known problems in these routines:
!!  - #52: the target thicknesses of the dumbbell ALE sponge collapse to MIN_THICKNESS.  They are checked by
!!    the separate driver test_MOM_user_sponge_dumbbell_ale, which fails until this is fixed.
!!  - #176: the fixed ALE sponge leaves h_neglect unset, which gave NaN salinities in apply_ALE_sponge with the
!!    default PLM remapping.  The tests that apply the sponges use SPONGE_REMAPPING_SCHEME = "PCM".
!!  - #404: DOME2d_initialize_sponges reads T_REF without a default and with
!!    fail_if_missing=.false., so if it is not set an undefined value is passed to the parameter logging.  The DOME2d
!!    tests set it to 0 degC.  T_REF and T_RANGE are not used by this routine (nor by the DOME2d initial temperature,
!!    #403), and whether they should be is undecided.
module MOM_user_sponge_tests

use MOM_ALE_sponge, only : ALE_sponge_CS, apply_ALE_sponge
use MOM_grid, only : ocean_grid_type
use MOM_sponge, only : sponge_CS
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, fail, to_string
use MOM_unit_scaling, only : unit_scale_type
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

use dense_water_initialization, only : dense_water_initialize_sponges
use DOME_initialization, only : DOME_initialize_sponges
use DOME2d_initialization, only : DOME2d_initialize_sponges
use dumbbell_initialization, only : dumbbell_initialize_sponges
use Phillips_initialization, only : Phillips_initialize_sponges

implicit none ; private

public :: collect_tests, collect_dumbbell_ale_tests

!> The relative tolerance of restoring rates, salinities, temperatures and thicknesses [nondim]
real, parameter :: rel_tol = 1.0e-12
!> The tolerance of interface heights [m]: 2e-14 of the maximum depth of 1000 m, which is about 200 times the
!! roundoff of a height near the bottom but a fifth of an Angstrom, so that a missing Angstrom is noticed.
real, parameter :: z_tol = 2.0e-14 * 1000.0

contains

!> Collect the tests that pass with the current source code
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("DOME2d ALE sponge rates and targets in every column", test_dome2d_ale), &
    new_unittest("DOME2d layer-mode sponge on the shelf, and sponges switched off", test_dome2d_layer), &
    new_unittest("dense water ALE sponge rates and targets in every column", test_dense_water), &
    new_unittest("dumbbell ALE sponge reservoirs, lengths and rotation", test_dumbbell_ale), &
    new_unittest("dumbbell layer-mode sponge follows the model layers", test_dumbbell_layer), &
    new_unittest("DOME sponge widths, overlap, minimum depth and targets", test_dome), &
    new_unittest("Phillips zonal-mean sponge stratification, reentrance and limits", test_phillips) ]
end subroutine collect_tests

!> Collect the test of the target thicknesses of the dumbbell ALE sponge, which fails until #52 is fixed
subroutine collect_dumbbell_ale_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("dumbbell ALE sponge target thicknesses (#52)", test_dumbbell_ale_thickness) ]
end subroutine collect_dumbbell_ale_tests

!> The bottom depth of column (i0,j0) of these tests, counted from 1 at the southwest corner [m]
real function col_depth(i0, j0)
  integer, intent(in) :: i0 !< The column index in x, from 1 to 4
  integer, intent(in) :: j0 !< The column index in y, from 1 to 3
  real, parameter :: d_i(4) = [0.0, 100.0, 300.0, 200.0] ! The decrease of the depth with i0 [m]

  col_depth = 1000.0 - (d_i(i0) + 230.0*real(j0-1))
end function col_depth

!> Allocate the bottom depths on the data domain of the grid, with col_depth in the computational domain and the
!! maximum depth of 1000 m in the halos
subroutine alloc_depth(fx, depth)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real, allocatable, intent(out) :: depth(:,:) !< The bottom depth [Z ~> m]
  integer :: i, j ! Indices

  allocate(depth(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1000.0*fx%US%m_to_Z)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    depth(i,j) = col_depth(i-fx%G%isc+1, j-fx%G%jsc+1)*fx%US%m_to_Z
  enddo ; enddo
end subroutine alloc_depth

!> The height of interface K in a column of depth D [m] of the ALE sponges of DOME2d, dense water and dumbbell (and
!! of the layer-mode sponge of DOME2d away from the shelf): the resting interfaces are evenly spaced over the
!! maximum depth of 1000 m, and each is moved up to at least min_dz above the one below, starting from the bottom.
!! This gives the larger of the resting height and -D + min_dz (nz + 1 - K).
real function cut_eta(K, nz, D, min_dz)
  integer, intent(in) :: K  !< The interface index
  integer, intent(in) :: nz !< The number of layers
  real,    intent(in) :: D  !< The bottom depth [m]
  real,    intent(in) :: min_dz !< The minimum thickness of a layer [m]

  cut_eta = max(-1000.0*real(K-1)/real(nz), min_dz*real(nz+1-K) - D)
end function cut_eta

!> The thickness of layer k in the profile of cut_eta [m].  This is min_dz exactly where the layer is cut off by the
!! bottom, and is worked out separately so that it is not the difference of two much larger heights.
real function cut_dz(k, nz, D, min_dz)
  integer, intent(in) :: k  !< The layer index
  integer, intent(in) :: nz !< The number of layers
  real,    intent(in) :: D  !< The bottom depth [m]
  real,    intent(in) :: min_dz !< The minimum thickness of a layer [m]

  if (-1000.0*real(k-1)/real(nz) < min_dz*real(nz+1-k) - D) then
    cut_dz = min_dz
  else
    cut_dz = -1000.0*real(k-1)/real(nz) - cut_eta(k+1, nz, D, min_dz)
  endif
end function cut_dz

!> A description of a column, and optionally of a layer or interface, for failure messages
function at(i0, j0, k) result(str)
  integer,           intent(in) :: i0 !< The column index in x, from 1
  integer,           intent(in) :: j0 !< The column index in y, from 1
  integer, optional, intent(in) :: k  !< The layer or interface index
  character(len=:), allocatable :: str !< The description

  str = " in column ("//to_string(i0)//","//to_string(j0)//")"
  if (present(k)) str = str//" at k = "//to_string(k)
end function at

!> Allocate the temperature and salinity arrays of a thermodynamics structure on the grid, filled with values
subroutine alloc_tv(G, nk, tv, t_val, s_val)
  type(ocean_grid_type), intent(in) :: G !< The grid
  integer, intent(in) :: nk !< The number of layers
  type(thermo_var_ptrs), intent(inout) :: tv !< The thermodynamics structure, whose T and S are allocated
  real, intent(in) :: t_val !< The temperature to fill with [C ~> degC]
  real, intent(in) :: s_val !< The salinity to fill with [S ~> ppt]

  allocate(tv%T(G%isd:G%ied, G%jsd:G%jed, nk), source=t_val)
  allocate(tv%S(G%isd:G%ied, G%jsd:G%jed, nk), source=s_val)
end subroutine alloc_tv

!> Check the sponge columns: that there is one for each point where the expected rate is positive and none
!! elsewhere, and that each has the expected rate.
subroutine check_columns(error, G, US, num_col, col_i, col_j, Iresttime, want_rate, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(ocean_grid_type), intent(in) :: G  !< The grid
  type(unit_scale_type), intent(in) :: US !< The unit scaling
  integer, intent(in) :: num_col   !< The number of sponge columns
  integer, intent(in) :: col_i(:)  !< The i-indices of the sponge columns
  integer, intent(in) :: col_j(:)  !< The j-indices of the sponge columns
  real,    intent(in) :: Iresttime(:) !< The restoring rates of the columns [T-1 ~> s-1]
  real,    intent(in) :: want_rate(:,:) !< The expected rates at the points of the computational domain [s-1]
  character(len=*), intent(in) :: label !< The name of the case, for failure messages
  logical :: seen(size(want_rate,1), size(want_rate,2)) ! True for the points that have been found in the list
  integer :: c, i0, j0 ! A column index and the position of the column in the computational domain

  seen(:,:) = .false.
  do c=1,num_col
    i0 = col_i(c) - G%isc + 1 ; j0 = col_j(c) - G%jsc + 1
    if ((i0 < 1) .or. (i0 > size(want_rate,1)) .or. (j0 < 1) .or. (j0 > size(want_rate,2))) then
      call fail(error, label//": a sponge column is outside the computational domain")
      cycle
    endif
    if (seen(i0,j0)) call fail(error, label//": a sponge column is listed twice"//at(i0, j0))
    seen(i0,j0) = .true.
    if (want_rate(i0,j0) > 0.0) then
      call check_real(error, Iresttime(c)*US%s_to_T, want_rate(i0,j0), thr=rel_tol, rel=.true., &
                      more=label//": the restoring rate [s-1]"//at(i0, j0))
    else
      call fail(error, label//": there should be no sponge"//at(i0, j0))
    endif
  enddo
end subroutine check_columns

!> Check the columns of an ALE sponge, as in check_columns
subroutine check_ale_columns(error, fx, ACSp, want_rate, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(ALE_sponge_CS), intent(in) :: ACSp  !< The ALE sponge
  real,    intent(in) :: want_rate(:,:) !< The expected rates at the points of the computational domain [s-1]
  character(len=*), intent(in) :: label !< The name of the case, for failure messages

  call check(error, ACSp%num_col, count(want_rate > 0.0), more=label//": the number of sponge columns")
  if (ACSp%num_col > 0) call check_columns(error, fx%G, fx%US, ACSp%num_col, ACSp%col_i, ACSp%col_j, &
                                           ACSp%Iresttime_col, want_rate, label)
end subroutine check_ale_columns

!> Check the columns of a layer-mode sponge, as in check_columns
subroutine check_layer_columns(error, fx, CSp, want_rate, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(sponge_CS), intent(in) :: CSp  !< The layer-mode sponge
  real,    intent(in) :: want_rate(:,:) !< The expected rates at the points of the computational domain [s-1]
  character(len=*), intent(in) :: label !< The name of the case, for failure messages

  call check(error, CSp%num_col, count(want_rate > 0.0), more=label//": the number of sponge columns")
  if (CSp%num_col > 0) call check_columns(error, fx%G, fx%US, CSp%num_col, CSp%col_i, CSp%col_j, &
                                          CSp%Iresttime_col, want_rate, label)
end subroutine check_layer_columns

!> Check that the target thicknesses of every column of an ALE sponge are those of cut_dz, with a minimum
!! thickness of min_dz
subroutine check_ale_cut_dz(error, fx, ACSp, min_dz, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(ALE_sponge_CS), intent(in) :: ACSp  !< The ALE sponge
  real,    intent(in) :: min_dz !< The minimum thickness [m]
  character(len=*), intent(in) :: label !< The name of the case, for failure messages
  integer :: c, i0, j0, k, nz ! Indices and the number of layers

  nz = fx%GV%ke
  call check(error, ACSp%nz_data, nz, more=label//": the number of target layers")
  if (ACSp%nz_data /= nz) return
  do c=1,ACSp%num_col
    i0 = ACSp%col_i(c) - fx%G%isc + 1 ; j0 = ACSp%col_j(c) - fx%G%jsc + 1
    do k=1,nz
      call check_real(error, ACSp%Ref_dz%p(k,c)*fx%US%Z_to_m, cut_dz(k, nz, col_depth(i0, j0), min_dz), &
                      thr=rel_tol, rel=.true., more=label//": the target thickness [m]"//at(i0, j0, k))
    enddo
  enddo
end subroutine check_ale_cut_dz

!> Apply an ALE sponge once for 500 s to a temperature of 7 degC and a salinity of 8 ppt, on model layers with the
!! target thicknesses of cut_dz, and check the result in every column of the computational domain.  With the
!! backward Euler step of apply_ALE_sponge and the PCM remapping of the targets onto the same layers, a value v with
!! a target v_t and a rate r becomes v + (v_t - v) d / (1 + d), with d = 500 s r.  This shows that each target is
!! registered for its own field.  The tests set SPONGE_REMAPPING_SCHEME = "PCM" because of #176.  The layers of
!! one Angstrom are not checked: the roundoff in the heights of their interfaces, about 6e-14 m at a depth of 340 m,
!! is about 6e-4 of their thickness, so their remapped values take that fraction of their neighbor's.
subroutine check_apply(error, fx, ACSp, tv, want_rate, T_tgt, S_tgt, T_restored, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(ALE_sponge_CS), pointer :: ACSp  !< The ALE sponge
  type(thermo_var_ptrs), intent(inout) :: tv !< The thermodynamics structure that the sponge was set up with
  real,    intent(in) :: want_rate(:,:) !< The expected rates at the points of the computational domain [s-1]
  real,    intent(in) :: T_tgt(:,:,:)   !< The expected temperature targets in the computational domain [degC]
  real,    intent(in) :: S_tgt(:,:,:)   !< The expected salinity targets in the computational domain [ppt]
  logical, intent(in) :: T_restored     !< If false, the temperature is not restored
  character(len=*), intent(in) :: label !< The name of the case, for failure messages
  real, allocatable :: h(:,:,:) ! Layer thicknesses [H ~> m or kg m-2]
  real :: damp     ! The rate times the time step [nondim]
  real :: want_T   ! The expected temperature [degC]
  real :: want_S   ! The expected salinity [ppt]
  integer :: i, j, k, i0, j0, nz ! Indices and the number of layers

  nz = fx%GV%ke
  tv%T(:,:,:) = 7.0*fx%US%degC_to_C ; tv%S(:,:,:) = 8.0*fx%US%ppt_to_S
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=200.0*fx%GV%m_to_H)
  do k=1,nz ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    h(i,j,k) = cut_dz(k, nz, col_depth(i-fx%G%isc+1, j-fx%G%jsc+1), fx%GV%Angstrom_Z*fx%US%Z_to_m)*fx%GV%m_to_H
  enddo ; enddo ; enddo
  call apply_ALE_sponge(h, tv, 500.0*fx%US%s_to_T, fx%G, fx%GV, fx%US, ACSp, fx%Time)
  do k=1,nz ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    i0 = i-fx%G%isc+1 ; j0 = j-fx%G%jsc+1
    if (h(i,j,k) < 2.0*fx%GV%Angstrom_H) cycle
    damp = 500.0*want_rate(i0,j0)
    want_T = 7.0 ; if (T_restored) want_T = 7.0 + (T_tgt(i0,j0,k) - 7.0) * (damp / (1.0 + damp))
    want_S = 8.0 + (S_tgt(i0,j0,k) - 8.0) * (damp / (1.0 + damp))
    call check_real(error, tv%T(i,j,k)*fx%US%C_to_degC, want_T, thr=rel_tol, rel=.true., &
                    more=label//": the temperature after one step of the sponge [degC]"//at(i0, j0, k))
    call check_real(error, tv%S(i,j,k)*fx%US%S_to_ppt, want_S, thr=rel_tol, rel=.true., &
                    more=label//": the salinity after one step of the sponge [ppt]"//at(i0, j0, k))
  enddo ; enddo ; enddo
end subroutine check_apply

!> The western sponge is 45% wide and the eastern one 30%, so that the first two columns are in the western sponge
!! and the last one in the eastern one.  The restoring rate ramps linearly from zero at the sponge edge to
!! 1 / time scale at the domain boundary: 1 - 0.125 / 0.45 and 1 - 0.375 / 0.45 of 1/1000 s-1 in the first two
!! columns, and 1 - 0.125 / 0.3 of 1/2000 s-1 in the last one.  The target thicknesses are those of cut_dz with a
!! minimum of one Angstrom.  The western target salinity is S_REF + S_RANGE = 30 + 3 ppt, and the eastern is
!! INITIAL_SSS - DOME2D_EAST_SPONGE_S_RANGE z / 1000 m = 31 - 1.5 z / 1000 m at the centers z of the target layers,
!! which are cut by the bottom in most columns.  The temperature target is zero, as is the initial temperature
!! outside the embayment.  T_REF is set to 0 degC, so that an undefined value is not logged
!! (#404), and so that the test does not depend on whether the targets should follow T_REF and
!! T_RANGE, which this routine reads but does not use: that is undecided (#403 for the initial temperature).
subroutine test_dome2d_ale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(thermo_var_ptrs) :: tv ! The thermodynamics structure
  type(sponge_CS), pointer :: CSp => NULL() ! The layer-mode sponge, which should stay unassociated
  type(ALE_sponge_CS), pointer :: ACSp => NULL() ! The ALE sponge
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: rate(4,3)    ! The expected restoring rates [s-1]
  real :: T_tgt(4,3,5) ! The expected temperature targets [degC]
  real :: S_tgt(4,3,5) ! The expected salinity targets [ppt]
  real :: ang  ! An Angstrom [m]
  real :: zc   ! The height of the center of a target layer [m]
  integer :: c, i0, j0, k, nz ! Indices and the number of layers

  call test_fixture_init(fx, "sponge_dome2d_ale", [character(len=60) :: 'SPONGE = True', &
      'SPONGE_REMAPPING_SCHEME = "PCM"', 'T_REF = 0.0', &
      'DOME2D_WEST_SPONGE_TIME_SCALE = 1000.0', 'DOME2D_EAST_SPONGE_TIME_SCALE = 2000.0', &
      'DOME2D_WEST_SPONGE_WIDTH = 0.45', 'DOME2D_EAST_SPONGE_WIDTH = 0.3', 'S_REF = 30.0', 'S_RANGE = 3.0', &
      'INITIAL_SSS = 31.0', 'DOME2D_EAST_SPONGE_S_RANGE = 1.5'])
  nz = fx%GV%ke ; ang = fx%GV%Angstrom_Z*fx%US%Z_to_m
  call alloc_tv(fx%G, nz, tv, 0.0, 0.0)
  call alloc_depth(fx, depth)
  call DOME2d_initialize_sponges(fx%G, fx%GV, fx%US, tv, depth, fx%PF, .true., CSp, ACSp)
  call check(error, associated(ACSp), more="DOME2d: the ALE sponge is allocated")
  call check(error, associated(CSp), .false., more="DOME2d: the layer-mode sponge is not allocated in ALE mode")
  if (.not.associated(ACSp)) then ; call test_fixture_end(fx) ; return ; endif

  do j0=1,3
    rate(:,j0) = [(1.0 - 0.125/0.45)/1000.0, (1.0 - 0.375/0.45)/1000.0, 0.0, (1.0 - 0.125/0.3)/2000.0]
  enddo
  call check_ale_columns(error, fx, ACSp, rate, "DOME2d")
  call check(error, ACSp%fldno, 2, more="DOME2d: temperature and salinity are registered")
  call check_ale_cut_dz(error, fx, ACSp, ang, "DOME2d")

  T_tgt(:,:,:) = 0.0 ; S_tgt(:,:,:) = 0.0
  do k=1,nz ; do j0=1,3 ; do i0=1,4
    zc = 0.5*(cut_eta(k, nz, col_depth(i0, j0), ang) + cut_eta(k+1, nz, col_depth(i0, j0), ang))
    S_tgt(i0,j0,k) = 31.0 - 1.5*(zc / 1000.0)
    if (i0 <= 2) S_tgt(i0,j0,k) = 33.0
  enddo ; enddo ; enddo
  if (ACSp%fldno == 2) then
    do c=1,ACSp%num_col
      i0 = ACSp%col_i(c) - fx%G%isc + 1 ; j0 = ACSp%col_j(c) - fx%G%jsc + 1
      do k=1,nz
        call check_real(error, ACSp%Ref_val(1)%p(k,c)*fx%US%C_to_degC, 0.0, thr=0.0, &
                        more="DOME2d: the temperature target is zero [degC]"//at(i0, j0, k))
        call check_real(error, ACSp%Ref_val(2)%p(k,c)*fx%US%S_to_ppt, S_tgt(i0,j0,k), thr=rel_tol, rel=.true., &
                        more="DOME2d: the salinity target [ppt]"//at(i0, j0, k))
      enddo
    enddo
  endif
  call check_apply(error, fx, ACSp, tv, rate, T_tgt, S_tgt, .true., "DOME2d")
  call test_fixture_end(fx)
end subroutine test_dome2d_ale

!> In layer mode, where the shelf is (here the western 20% of the domain, so the first column) the upper four
!! target layers are one Angstrom thick, on top of a bottom layer of DOME2D_SHELF_DEPTH = 0.3 of the maximum depth of
!! 1000 m less four Angstroms.  With the depth of the shelf, 300 m, in that column, the target interfaces are at 0,
!! -1, -2, -3 and -4 Angstroms and at the bottom.  Elsewhere they are those of cut_eta, with a minimum thickness of
!! one Angstrom.  The western sponge is 30% wide and the eastern one 45%, so the rates are 1 - 0.125 / 0.3 of
!! 1/1000 s-1 in the first column and 1 - 0.375 / 0.45 and 1 - 0.125 / 0.45 of 1/2000 s-1 in the last two.  A
!! sponge whose width is set but whose time scale is not (so is zero) is switched off, and with neither time scale
!! set no sponge is set up.
subroutine test_dome2d_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(thermo_var_ptrs) :: tv ! The thermodynamics structure
  type(sponge_CS), pointer :: CSp => NULL() ! The layer-mode sponge
  type(ALE_sponge_CS), pointer :: ACSp => NULL() ! The ALE sponge, which should stay unassociated
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: rate(4,3)  ! The expected restoring rates [s-1]
  real :: want_eta   ! The expected target interface height [m]
  real :: ang        ! An Angstrom [m]
  integer :: c, i0, j0, k, nz, n ! Indices, the number of layers and a case index

  call test_fixture_init(fx, "sponge_dome2d_layer", [character(len=60) :: 'SPONGE = True', 'T_REF = 0.0', &
      'DOME2D_WEST_SPONGE_TIME_SCALE = 1000.0', 'DOME2D_EAST_SPONGE_TIME_SCALE = 2000.0', &
      'DOME2D_WEST_SPONGE_WIDTH = 0.3', 'DOME2D_EAST_SPONGE_WIDTH = 0.45', &
      'DOME2D_SHELF_WIDTH = 0.2', 'DOME2D_SHELF_DEPTH = 0.3'])
  nz = fx%GV%ke ; ang = fx%GV%Angstrom_Z*fx%US%Z_to_m
  call alloc_tv(fx%G, nz, tv, 0.0, 0.0)
  call alloc_depth(fx, depth)
  depth(fx%G%isc,:) = 300.0*fx%US%m_to_Z
  call DOME2d_initialize_sponges(fx%G, fx%GV, fx%US, tv, depth, fx%PF, .false., CSp, ACSp)
  call check(error, associated(CSp), more="DOME2d layer: the layer-mode sponge is allocated")
  call check(error, associated(ACSp), .false., more="DOME2d layer: the ALE sponge is not allocated in layer mode")
  if (associated(CSp)) then
    do j0=1,3
      rate(:,j0) = [(1.0 - 0.125/0.3)/1000.0, 0.0, (1.0 - 0.375/0.45)/2000.0, (1.0 - 0.125/0.45)/2000.0]
    enddo
    call check_layer_columns(error, fx, CSp, rate, "DOME2d layer")
    do c=1,CSp%num_col
      i0 = CSp%col_i(c) - fx%G%isc + 1 ; j0 = CSp%col_j(c) - fx%G%jsc + 1
      do k=1,nz+1
        if (i0 == 1) then
          want_eta = -ang*real(k-1) ; if (k == nz+1) want_eta = -300.0
        else
          want_eta = cut_eta(k, nz, col_depth(i0, j0), ang)
        endif
        call check_real(error, CSp%Ref_eta(k,c)*fx%US%Z_to_m, want_eta, thr=z_tol, &
                        more="DOME2d layer: the target interface height [m]"//at(i0, j0, k))
      enddo
    enddo
  endif
  call test_fixture_end(fx)

  ! A sponge with a width but no time scale is switched off, first the western one and then the eastern one.
  do n=1,2
    CSp => NULL() ; ACSp => NULL()
    rate(:,:) = 0.0
    if (n == 1) then
      call test_fixture_init(fx, "sponge_dome2d_west_off", [character(len=60) :: 'SPONGE = True', 'T_REF = 0.0', &
          'DOME2D_WEST_SPONGE_WIDTH = 0.3', 'DOME2D_EAST_SPONGE_TIME_SCALE = 1000.0', &
          'DOME2D_EAST_SPONGE_WIDTH = 0.3'])
      rate(4,:) = (1.0 - 0.125/0.3)/1000.0
    else
      call test_fixture_init(fx, "sponge_dome2d_east_off", [character(len=60) :: 'SPONGE = True', 'T_REF = 0.0', &
          'DOME2D_WEST_SPONGE_TIME_SCALE = 1000.0', 'DOME2D_WEST_SPONGE_WIDTH = 0.3', &
          'DOME2D_EAST_SPONGE_WIDTH = 0.3'])
      rate(1,:) = (1.0 - 0.125/0.3)/1000.0
    endif
    call alloc_depth(fx, depth)
    call DOME2d_initialize_sponges(fx%G, fx%GV, fx%US, tv, depth, fx%PF, .false., CSp, ACSp)
    if (associated(CSp)) then
      call check_layer_columns(error, fx, CSp, rate, "DOME2d layer, one sponge switched off")
      ! Away from the default shelf, which is the western 10% of the domain, the targets are those of cut_eta.
      do c=1,CSp%num_col
        i0 = CSp%col_i(c) - fx%G%isc + 1 ; j0 = CSp%col_j(c) - fx%G%jsc + 1
        do k=1,nz+1
          call check_real(error, CSp%Ref_eta(k,c)*fx%US%Z_to_m, cut_eta(k, nz, col_depth(i0, j0), ang), &
                          thr=z_tol, more="DOME2d layer: the target interface height [m]"//at(i0, j0, k))
        enddo
      enddo
    else
      call check(error, .false., more="DOME2d layer: the sponge that is not switched off is allocated")
    endif
    call test_fixture_end(fx)
  enddo

  ! With neither time scale set, there is no sponge.  The routines stop with a fatal error if they are given a
  ! sponge that is already associated, which is not tested here as it would stop the program.
  call test_fixture_init(fx, "sponge_dome2d_none")
  CSp => NULL() ; ACSp => NULL()
  call alloc_depth(fx, depth)
  call DOME2d_initialize_sponges(fx%G, fx%GV, fx%US, tv, depth, fx%PF, .true., CSp, ACSp)
  call check(error, associated(ACSp) .or. associated(CSp), .false., &
             more="DOME2d: no sponge is set up when neither time scale is positive")
  call test_fixture_end(fx)
end subroutine test_dome2d_layer

!> The sponges follow those of DOME2d, with the same widths and rates as in test_dome2d_layer, and target thicknesses
!! from cut_dz with a minimum of one Angstrom.  The eastern columns have S_REF + DENSE_WATER_EAST_SPONGE_SALT =
!! 30 + 2.5 ppt at all depths, and the western ones S_REF = 30 ppt above DENSE_WATER_MLD = 0.35 of the maximum depth
!! and 30 + 3 (d - 0.35) / (1 - 0.35) ppt below it, at the fractional depths d of the centers of the target layers,
!! which are cut by the bottom in the shallower columns.  The temperature is T_REF = 3 degC everywhere.  A sponge
!! whose width is set but whose time scale is not is switched off.
subroutine test_dense_water(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(thermo_var_ptrs) :: tv ! The thermodynamics structure
  type(sponge_CS), pointer :: CSp => NULL() ! The layer-mode sponge, which should stay unassociated
  type(ALE_sponge_CS), pointer :: ACSp => NULL() ! The ALE sponge
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: rate(4,3)    ! The expected restoring rates [s-1]
  real :: T_tgt(4,3,5) ! The expected temperature targets [degC]
  real :: S_tgt(4,3,5) ! The expected salinity targets [ppt]
  real :: ang  ! An Angstrom [m]
  real :: d    ! The fractional depth of the center of a target layer [nondim]
  integer :: c, i0, j0, k, nz, n ! Indices, the number of layers and a case index

  call test_fixture_init(fx, "sponge_dense_water", [character(len=60) :: 'SPONGE = True', &
      'SPONGE_REMAPPING_SCHEME = "PCM"', 'T_REF = 3.0', 'S_REF = 30.0', 'S_RANGE = 3.0', &
      'DENSE_WATER_MLD = 0.35', 'DENSE_WATER_EAST_SPONGE_SALT = 2.5', &
      'DENSE_WATER_WEST_SPONGE_TIME_SCALE = 1000.0', 'DENSE_WATER_EAST_SPONGE_TIME_SCALE = 2000.0', &
      'DENSE_WATER_WEST_SPONGE_WIDTH = 0.3', 'DENSE_WATER_EAST_SPONGE_WIDTH = 0.45'])
  nz = fx%GV%ke ; ang = fx%GV%Angstrom_Z*fx%US%Z_to_m
  call alloc_tv(fx%G, nz, tv, 0.0, 0.0)
  call alloc_depth(fx, depth)
  call dense_water_initialize_sponges(fx%G, fx%GV, fx%US, tv, depth, fx%PF, .true., CSp, ACSp)
  call check(error, associated(ACSp), more="dense water: the ALE sponge is allocated")
  if (.not.associated(ACSp)) then ; call test_fixture_end(fx) ; return ; endif
  do j0=1,3
    rate(:,j0) = [(1.0 - 0.125/0.3)/1000.0, 0.0, (1.0 - 0.375/0.45)/2000.0, (1.0 - 0.125/0.45)/2000.0]
  enddo
  call check_ale_columns(error, fx, ACSp, rate, "dense water")
  call check(error, ACSp%fldno, 2, more="dense water: temperature and salinity are registered")
  call check_ale_cut_dz(error, fx, ACSp, ang, "dense water")

  T_tgt(:,:,:) = 3.0 ; S_tgt(:,:,:) = 32.5
  do k=1,nz ; do j0=1,3
    d = -0.5*(cut_eta(k, nz, col_depth(1, j0), ang) + cut_eta(k+1, nz, col_depth(1, j0), ang)) / 1000.0
    S_tgt(1,j0,k) = 30.0
    if (d >= 0.35) S_tgt(1,j0,k) = 30.0 + 3.0*((d - 0.35) / 0.65)
  enddo ; enddo
  if (ACSp%fldno == 2) then
    do c=1,ACSp%num_col
      i0 = ACSp%col_i(c) - fx%G%isc + 1 ; j0 = ACSp%col_j(c) - fx%G%jsc + 1
      do k=1,nz
        call check_real(error, ACSp%Ref_val(1)%p(k,c)*fx%US%C_to_degC, 3.0, thr=rel_tol, rel=.true., &
                        more="dense water: the temperature target is T_REF [degC]"//at(i0, j0, k))
        call check_real(error, ACSp%Ref_val(2)%p(k,c)*fx%US%S_to_ppt, S_tgt(i0,j0,k), thr=rel_tol, rel=.true., &
                        more="dense water: the salinity target [ppt]"//at(i0, j0, k))
      enddo
    enddo
  endif
  call check_apply(error, fx, ACSp, tv, rate, T_tgt, S_tgt, .true., "dense water")
  call test_fixture_end(fx)

  do n=1,2
    CSp => NULL() ; ACSp => NULL()
    rate(:,:) = 0.0
    if (n == 1) then
      call test_fixture_init(fx, "sponge_dense_water_west_off", [character(len=60) :: 'SPONGE = True', &
          'T_REF = 3.0', 'DENSE_WATER_WEST_SPONGE_WIDTH = 0.3', 'DENSE_WATER_EAST_SPONGE_TIME_SCALE = 1000.0', &
          'DENSE_WATER_EAST_SPONGE_WIDTH = 0.3'])
      rate(4,:) = (1.0 - 0.125/0.3)/1000.0
    else
      call test_fixture_init(fx, "sponge_dense_water_east_off", [character(len=60) :: 'SPONGE = True', &
          'T_REF = 3.0', 'DENSE_WATER_WEST_SPONGE_TIME_SCALE = 1000.0', 'DENSE_WATER_WEST_SPONGE_WIDTH = 0.3', &
          'DENSE_WATER_EAST_SPONGE_WIDTH = 0.3'])
      rate(1,:) = (1.0 - 0.125/0.3)/1000.0
    endif
    call alloc_depth(fx, depth)
    call dense_water_initialize_sponges(fx%G, fx%GV, fx%US, tv, depth, fx%PF, .true., CSp, ACSp)
    if (associated(ACSp)) then
      call check_ale_columns(error, fx, ACSp, rate, "dense water, one sponge switched off")
    else
      call check(error, .false., more="dense water: the sponge that is not switched off is allocated")
    endif
    call test_fixture_end(fx)
  enddo
end subroutine test_dense_water

!> The dumbbell ALE sponge restores the columns at |x| / DUMBBELL_LEN > 0.25 (or |y| / DUMBBELL_LEN with
!! DUMBBELL_ROTATION) at a rate of 1/1000 s-1 toward DUMBBELL_SREF -/+ DUMBBELL_S_RANGE / 2 = 30 -/+ 1.5 ppt in the
!! western (southern) and eastern (northern) reservoirs.  Only the salinity is registered.
!!  - With a length of 400 km the outer columns (|x| / L = 0.375) are in the sponge and the middle ones (0.125) not.
!!  - With 196 km the middle columns are at |x| / L = 0.255 and in the sponge, and with 204 km at 0.245 and not.
!!  - With the rotation and a length of 300 km, the rows at y = -100 and 100 km (|y| / L = 0.333) are in the sponge.
!! The target thicknesses are not checked here, because of #52: they are checked by the driver
!! test_MOM_user_sponge_dumbbell_ale.  Without a time scale there is no sponge.
subroutine test_dumbbell_ale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(thermo_var_ptrs) :: tv ! The thermodynamics structure
  type(sponge_CS), pointer :: CSp => NULL() ! The layer-mode sponge
  type(ALE_sponge_CS), pointer :: ACSp => NULL() ! The ALE sponge
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real :: rate(4,3)    ! The expected restoring rates [s-1]
  real :: S_tgt(4,3,5) ! The expected salinity targets [ppt]
  character(len=60) :: case_param(4) ! The parameters that differ between the cases
  character(len=:), allocatable :: label ! The name of a case
  integer :: c, i0, j0, k, nz, n ! Indices, the number of layers and a case index

  nz = 5
  case_param(:) = [character(len=60) :: 'DUMBBELL_LEN = 400.0', 'DUMBBELL_LEN = 196.0', 'DUMBBELL_LEN = 204.0', &
                   'DUMBBELL_LEN = 300.0']
  do n=1,4
    CSp => NULL() ; ACSp => NULL()
    label = "dumbbell, "//trim(case_param(n))
    if (n == 4) then
      label = label//" and rotated"
      call test_fixture_init(fx, "sponge_dumbbell_ale"//to_string(n), [character(len=60) :: 'SPONGE = True', &
          'SPONGE_REMAPPING_SCHEME = "PCM"', 'DUMBBELL_SPONGE_TIME_SCALE = 1000.0', 'DUMBBELL_SREF = 30.0', &
          'DUMBBELL_S_RANGE = 3.0', case_param(n), 'DUMBBELL_ROTATION = True'])
    else
      call test_fixture_init(fx, "sponge_dumbbell_ale"//to_string(n), [character(len=60) :: 'SPONGE = True', &
          'SPONGE_REMAPPING_SCHEME = "PCM"', 'DUMBBELL_SPONGE_TIME_SCALE = 1000.0', 'DUMBBELL_SREF = 30.0', &
          'DUMBBELL_S_RANGE = 3.0', case_param(n)])
    endif
    nz = fx%GV%ke
    call alloc_tv(fx%G, nz, tv, 0.0, 0.0)
    call alloc_depth(fx, depth)
    allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=200.0*fx%GV%m_to_H)
    call dumbbell_initialize_sponges(fx%G, fx%GV, fx%US, tv, h, depth, fx%PF, .true., CSp, ACSp)
    call check(error, associated(ACSp), more=label//": the ALE sponge is allocated")
    if (associated(ACSp)) then
      rate(:,:) = 0.0 ; S_tgt(:,:,:) = 0.0
      select case (n)
      case (1, 3) ; rate(1,:) = 1.0e-3 ; rate(4,:) = 1.0e-3
      case (2) ; rate(:,:) = 1.0e-3
      case (4) ; rate(:,1) = 1.0e-3 ; rate(:,3) = 1.0e-3
      end select
      if (n == 4) then
        S_tgt(:,1,:) = 28.5 ; S_tgt(:,3,:) = 31.5
      else
        S_tgt(1:2,:,:) = 28.5 ; S_tgt(3:4,:,:) = 31.5
      endif
      call check_ale_columns(error, fx, ACSp, rate, label)
      call check(error, ACSp%fldno, 1, more=label//": only salinity is registered")
      if (ACSp%fldno == 1) then
        do c=1,ACSp%num_col
          i0 = ACSp%col_i(c) - fx%G%isc + 1 ; j0 = ACSp%col_j(c) - fx%G%jsc + 1
          do k=1,nz
            call check_real(error, ACSp%Ref_val(1)%p(k,c)*fx%US%S_to_ppt, S_tgt(i0,j0,k), thr=rel_tol, rel=.true., &
                            more=label//": the reservoir salinity target [ppt]"//at(i0, j0, k))
          enddo
        enddo
      endif
      ! The salinity is uniform in each target column, so the result does not depend on the target thicknesses.
      if (n == 1) call check_apply(error, fx, ACSp, tv, rate, S_tgt, S_tgt, .false., label)
    endif
    deallocate(h, tv%T, tv%S)
    call test_fixture_end(fx)
  enddo

  call test_fixture_init(fx, "sponge_dumbbell_none", [character(len=60) :: 'DUMBBELL_LEN = 400.0'])
  CSp => NULL() ; ACSp => NULL()
  call alloc_tv(fx%G, nz, tv, 0.0, 0.0)
  call alloc_depth(fx, depth)
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=200.0*fx%GV%m_to_H)
  call dumbbell_initialize_sponges(fx%G, fx%GV, fx%US, tv, h, depth, fx%PF, .true., CSp, ACSp)
  call check(error, associated(ACSp) .or. associated(CSp), .false., &
             more="dumbbell: no sponge is set up without a time scale")
  call test_fixture_end(fx)
end subroutine test_dumbbell_ale

!> In layer mode the dumbbell sponge restores the same columns as in ALE mode, here those at |x| / L = 0.375 with
!! L = 400 km, toward the model state: the target salinity is the model salinity, k + 0.5 i + 0.25 j ppt as set
!! below, and the target interfaces are those of the model layers, whose thicknesses 15 + 5 k + 3 i + 2 j m differ
!! in every column and layer, from 0 at the surface down to -h(1) - ... - h(K-1), except that the bottom interface
!! is at the depth of the column.
subroutine test_dumbbell_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(thermo_var_ptrs) :: tv ! The thermodynamics structure
  type(sponge_CS), pointer :: CSp => NULL() ! The layer-mode sponge
  type(ALE_sponge_CS), pointer :: ACSp => NULL() ! The ALE sponge, which should stay unassociated
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real :: rate(4,3)  ! The expected restoring rates [s-1]
  real :: want_eta   ! The expected target interface height [m]
  integer :: c, i, j, k, nz ! Indices and the number of layers

  call test_fixture_init(fx, "sponge_dumbbell_layer", [character(len=60) :: 'SPONGE = True', 'DUMBBELL_LEN = 400.0', &
      'DUMBBELL_SPONGE_TIME_SCALE = 1000.0'])
  nz = fx%GV%ke
  call alloc_tv(fx%G, nz, tv, 0.0, 0.0)
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz))
  do k=1,nz ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    tv%S(i,j,k) = (real(k) + (0.5*real(i) + 0.25*real(j)))*fx%US%ppt_to_S
    h(i,j,k) = (15.0 + (5.0*real(k) + (3.0*real(i) + 2.0*real(j))))*fx%GV%m_to_H
  enddo ; enddo ; enddo
  call alloc_depth(fx, depth)
  call dumbbell_initialize_sponges(fx%G, fx%GV, fx%US, tv, h, depth, fx%PF, .false., CSp, ACSp)
  call check(error, associated(CSp), more="dumbbell layer: the layer-mode sponge is allocated")
  call check(error, associated(ACSp), .false., more="dumbbell layer: the ALE sponge is not allocated in layer mode")
  if (associated(CSp)) then
    rate(:,:) = 0.0 ; rate(1,:) = 1.0e-3 ; rate(4,:) = 1.0e-3
    call check_layer_columns(error, fx, CSp, rate, "dumbbell layer")
    call check(error, CSp%fldno, 1, more="dumbbell layer: only salinity is registered")
    do c=1,CSp%num_col
      i = CSp%col_i(c) ; j = CSp%col_j(c)
      want_eta = 0.0
      do k=1,nz+1
        if (k == nz+1) want_eta = -col_depth(i-fx%G%isc+1, j-fx%G%jsc+1)
        call check_real(error, CSp%Ref_eta(k,c)*fx%US%Z_to_m, want_eta, thr=z_tol, &
                        more="dumbbell layer: the target interfaces are those of the model [m]"// &
                             at(i-fx%G%isc+1, j-fx%G%jsc+1, k))
        if (k <= nz) want_eta = want_eta - (15.0 + (5.0*real(k) + (3.0*real(i) + 2.0*real(j))))
      enddo
      if (CSp%fldno == 1) then ; do k=1,nz
        call check_real(error, CSp%Ref_val(1)%p(k,c)*fx%US%S_to_ppt, real(k) + (0.5*real(i) + 0.25*real(j)), &
                        thr=rel_tol, rel=.true., more="dumbbell layer: the target salinity is the model salinity"// &
                        " [ppt]"//at(i-fx%G%isc+1, j-fx%G%jsc+1, k))
      enddo ; endif
    enddo
  endif
  call test_fixture_end(fx)
end subroutine test_dumbbell_layer

!> The target thicknesses of the dumbbell ALE sponge should be those of cut_dz, with MIN_THICKNESS = 0.5 m as the
!! minimum thickness: the resting interfaces are evenly spaced over the maximum depth, and those below the bottom
!! are moved up to MIN_THICKNESS apart.  This test fails until #52 is fixed: dumbbell_initialize_sponges sets the
!! bottom interface of its target to the positive depth of the column instead of its negative, which collapses
!! every target layer to MIN_THICKNESS.
subroutine test_dumbbell_ale_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(thermo_var_ptrs) :: tv ! The thermodynamics structure
  type(sponge_CS), pointer :: CSp => NULL() ! The layer-mode sponge
  type(ALE_sponge_CS), pointer :: ACSp => NULL() ! The ALE sponge
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real :: rate(4,3)  ! The expected restoring rates [s-1]

  call test_fixture_init(fx, "sponge_dumbbell_ale_dz", [character(len=60) :: 'SPONGE = True', &
      'DUMBBELL_LEN = 196.0', 'DUMBBELL_SPONGE_TIME_SCALE = 1000.0', 'MIN_THICKNESS = 0.5'])
  call alloc_tv(fx%G, fx%GV%ke, tv, 0.0, 0.0)
  call alloc_depth(fx, depth)
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=200.0*fx%GV%m_to_H)
  call dumbbell_initialize_sponges(fx%G, fx%GV, fx%US, tv, h, depth, fx%PF, .true., CSp, ACSp)
  call check(error, associated(ACSp), more="dumbbell: the ALE sponge is allocated")
  if (associated(ACSp)) then
    rate(:,:) = 1.0e-3
    call check_ale_columns(error, fx, ACSp, rate, "dumbbell")
    call check_ale_cut_dz(error, fx, ACSp, 0.5, "dumbbell (#52)")
  endif
  call test_fixture_end(fx)
end subroutine test_dumbbell_ale_thickness

!> The DOME sponges have a rate of DOME_SPONGE_DAMP_RATE = 86.4 day-1 (= 1e-3 s-1) in the half of the sponge nearest
!! the boundary and a linear ramp down to zero over the other half, with the larger of the western and eastern
!! rates where they overlap, and there is no sponge where the column is not deeper than MINIMUM_DEPTH.  The
!! distances of the cell centers from the western boundary are 50, 150, 250 and 350 km, and from the eastern one the
!! reverse.
!!  - With DOME_SPONGE_WIDTH = 280 km the western rates are 1, (280 - 150) / 140 = 0.929, (280 - 250) / 140 = 0.214
!!    and 0 of the peak, so with the eastern ones the rates are 1, 0.929, 0.929 and 1 of the peak.  With
!!    MINIMUM_DEPTH = 400 m the two columns of 340 and 240 m have no sponge.
!!  - With 120 km only the outer columns are in the sponges.
!! The target interfaces are at the larger of -(K - 1.5) 1000 / 4 m for K = 2 to 5 (0 and -1000 m for K = 1 and 6)
!! and -D + (6 - K) Angstroms.
subroutine test_dome(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(thermo_var_ptrs) :: tv ! The thermodynamics structure, without temperature or salinity
  type(sponge_CS), pointer :: CSp => NULL() ! The layer-mode sponge
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: rate(4,3)    ! The expected restoring rates [s-1]
  real :: e_tgt(6)     ! The target interface heights over the maximum depth [m]
  real :: ang          ! An Angstrom [m]
  character(len=:), allocatable :: label ! The name of a case
  integer :: c, i0, j0, k, n ! Indices and a case index

  e_tgt(:) = [0.0, -125.0, -375.0, -625.0, -875.0, -1000.0]
  do n=1,2
    CSp => NULL()
    if (n == 1) then
      label = "DOME, 280 km sponges"
      call test_fixture_init(fx, "sponge_dome1", [character(len=60) :: 'SPONGE = True', &
          'DOME_SPONGE_DAMP_RATE = 86.4', 'DOME_SPONGE_WIDTH = 280.0', 'MINIMUM_DEPTH = 400.0'])
      do j0=1,3 ; rate(:,j0) = 1.0e-3*[1.0, 130.0/140.0, 130.0/140.0, 1.0] ; enddo
      rate(3,3) = 0.0 ; rate(4,3) = 0.0
    else
      label = "DOME, 120 km sponges"
      call test_fixture_init(fx, "sponge_dome2", [character(len=60) :: 'SPONGE = True', &
          'DOME_SPONGE_DAMP_RATE = 86.4', 'DOME_SPONGE_WIDTH = 120.0'])
      do j0=1,3 ; rate(:,j0) = 1.0e-3*[1.0, 0.0, 0.0, 1.0] ; enddo
    endif
    ang = fx%GV%Angstrom_Z*fx%US%Z_to_m
    call alloc_depth(fx, depth)
    call DOME_initialize_sponges(fx%G, fx%GV, fx%US, tv, depth, fx%PF, CSp)
    call check(error, associated(CSp), more=label//": the sponge is allocated")
    if (associated(CSp)) then
      call check_layer_columns(error, fx, CSp, rate, label)
      do c=1,CSp%num_col
        i0 = CSp%col_i(c) - fx%G%isc + 1 ; j0 = CSp%col_j(c) - fx%G%jsc + 1
        do k=1,6
          call check_real(error, CSp%Ref_eta(k,c)*fx%US%Z_to_m, &
                          max(e_tgt(k), ang*real(6-k) - col_depth(i0, j0)), thr=z_tol, &
                          more=label//": the target interface height [m]"//at(i0, j0, k))
        enddo
      enddo
    endif
    call test_fixture_end(fx)
  enddo
end subroutine test_dome

!> The zonal-mean sponge has a uniform rate, and target interfaces which are the resting profile plus
!! JET_HEIGHT tanh(y / JET_WIDTH), or JET_HEIGHT sin(2 pi y / JET_WIDTH) with REENTRANT_Y, limited to lie between
!! the surface and the bottom at 1000 m.  The resting interfaces are evenly spaced above and below
!! HALF_STRAT_DEPTH of the depth: with 0.3, interfaces 2 and 3 are at 0.4 and 0.8 of 300 m below the surface
!! (-120 and -240 m), and 4 and 5 at 0.8 and 0.4 of 700 m above the bottom (-440 and -720 m).  The rows are at
!! y = -100, 0 and 100 km.
!!  - With HALF_STRAT_DEPTH = 0.3, a jet width of 100 km and a height of 20 m, the offsets are -20 tanh(1), 0 and
!!    20 tanh(1) m.
!!  - With REENTRANT_Y, a width of 400 km and a height of 20 m, they are 20 sin(-pi/2), 0 and 20 sin(pi/2) m.
!!  - With a height of 1000 m the offsets are -762 m, which puts interfaces 3 to 5 of the southern row (-400, -600
!!    and -800 m) at the bottom, and 762 m, which puts interfaces 2 to 4 of the northern row at the surface.
subroutine test_phillips(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(thermo_var_ptrs) :: tv ! The thermodynamics structure
  type(sponge_CS), pointer :: CSp => NULL() ! The layer-mode sponge
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real :: eta0(6) ! The resting interface heights [m]
  real :: off(3)  ! The offsets due to the jet in the three rows [m]
  real :: want    ! An expected interface height [m]
  real :: pi      ! The ratio of the circumference of a circle to its diameter [nondim]
  character(len=:), allocatable :: label ! The name of a case
  integer :: j, k, n ! Indices and a case index

  pi = 4.0*atan(1.0)
  do n=1,3
    CSp => NULL()
    select case (n)
    case (1)
      label = "Phillips, HALF_STRAT_DEPTH = 0.3"
      call test_fixture_init(fx, "sponge_phillips1", [character(len=60) :: 'SPONGE = True', 'JET_WIDTH = 100.0', &
          'JET_HEIGHT = 20.0', 'SPONGE_RATE = 0.001', 'HALF_STRAT_DEPTH = 0.3'])
      eta0(:) = [0.0, -120.0, -240.0, -440.0, -720.0, -1000.0]
      off(:) = 20.0*[-tanh(1.0), 0.0, tanh(1.0)]
    case (2)
      label = "Phillips, REENTRANT_Y"
      call test_fixture_init(fx, "sponge_phillips2", [character(len=60) :: 'SPONGE = True', 'JET_WIDTH = 400.0', &
          'JET_HEIGHT = 20.0', 'SPONGE_RATE = 0.001', 'REENTRANT_Y = True'])
      eta0(:) = [0.0, -200.0, -400.0, -600.0, -800.0, -1000.0]
      off(:) = 20.0*[sin(-0.5*pi), 0.0, sin(0.5*pi)]
    case default
      label = "Phillips, a jet height of 1000 m"
      call test_fixture_init(fx, "sponge_phillips3", [character(len=60) :: 'SPONGE = True', 'JET_WIDTH = 100.0', &
          'JET_HEIGHT = 1000.0', 'SPONGE_RATE = 0.001'])
      eta0(:) = [0.0, -200.0, -400.0, -600.0, -800.0, -1000.0]
      off(:) = 1000.0*[-tanh(1.0), 0.0, tanh(1.0)]
    end select
    allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=200.0*fx%GV%m_to_H)
    call Phillips_initialize_sponges(fx%G, fx%GV, fx%US, tv, fx%PF, CSp, h)
    call check(error, associated(CSp), more=label//": the sponge is allocated")
    if (associated(CSp)) then
      call check(error, CSp%do_i_mean_sponge, more=label//": the zonal-mean sponge is on")
      call check(error, CSp%num_col, 0, more=label//": there are no point sponges")
      do j=fx%G%jsc,fx%G%jec
        call check_real(error, CSp%Iresttime_im(j)*fx%US%s_to_T, 1.0e-3, thr=rel_tol, rel=.true., &
                        more=label//": the zonal-mean rate [s-1]")
        do k=1,6
          want = eta0(k)
          if ((k > 1) .and. (k < 6)) want = min(0.0, max(-1000.0, eta0(k) + off(j-fx%G%jsc+1)))
          call check_real(error, CSp%Ref_eta_im(j,k)*fx%US%Z_to_m, want, thr=z_tol, &
                          more=label//": the target interface height [m] in row "//to_string(j-fx%G%jsc+1)// &
                          " at K = "//to_string(k))
        enddo
      enddo
    endif
    deallocate(h)
    call test_fixture_end(fx)
  enddo
end subroutine test_phillips

end module MOM_user_sponge_tests
