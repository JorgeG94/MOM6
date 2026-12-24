! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the regularization of the near-surface layers in isopycnal mode: the initialization and the
!! restructuring of the mixed and buffer layers where their thicknesses vary too much horizontally.
!!
!! The restructuring only acts with a bulk mixed layer, which the shared vertical grid of the test fixture does not
!! have, so the tests that need one set the numbers of mixed layers (two) and of mixed and buffer layers (two or
!! three) in the shared vertical grid, and restore them at their end.  A bulk mixed layer of a single layer is
!! not tested (see #88).  The state is the one of the entrainment tests:
!! flat 100 m deep columns with five layers, a linear equation of state, interior layers (3 to 5) at their
!! target densities of 1036, 1036.5 and 1037 kg m-3 and lighter mixed and buffer layers.  The columns differ in the
!! thickness of the mixed and buffer layers, with the interior layers taking up the rest of the depth.  In most
!! tests each layer has its own temperature (set_layers), with 0.25 ppt of salinity per degC so that the densities
!! do not change, so that the transport of heat is tested as well as that of salt.
!!
!! The restructuring moves water vertically within each column, so each column conserves its mass, heat and salt,
!! and the new thicknesses follow from the entrainments that are returned in ea and eb as
!! h + ea(k) - eb(k-1) + eb(k) - ea(k+1).  Conservation holds for almost any vertical rearrangement, so the tests
!! also check the amount of water that is moved against closed forms.  These follow from the algorithm: the deficit
!! ratio at a face is the sum over the mixed and buffer layers and the aggregated interior of 0.5 (h1-h2)^2 / (h1+h2),
!! divided by the mean depth (or HMIX_MIN if that is larger), and the column takes the largest ratio of its four
!! faces.  A column whose ratio exceeds REG_SFC_DEFICIT_TOLERANCE (tol1) targets the filtered interface heights
!! (1 - wt/2) e + (wt/8) (e_E + e_W + e_N + e_S), with wt = (ratio - tol1) / (tol2 - tol1) limited to [0, 1] and
!! tol2 = 0.2 + 0.8 tol1; at a wall the neighbor is replaced by the column itself.  The grid has four columns in a
!! zonally reentrant channel of three rows.  A column that is shallower than its target entrains from the interior
!! below, and one that is deeper detrains from the buffer layer into an interior layer of matching density whose
!! filtered thickness exceeds its thickness if the ratio exceeds tol3 = 0.3 + 0.7 tol1.
module MOM_regularize_layers_tests

use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
use MOM_entrain_diffusive_tests, only : ed_state, set_up_state, clean_up_state, set_bulk, restore_bulk
use MOM_entrain_diffusive_tests, only : set_layer_density, dt_s
use MOM_regularize_layers, only : regularize_layers_CS, regularize_layers_init, regularize_layers
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_tests, init_reg, set_up_columns, set_columns, run_reg

character(len=60), parameter :: base_lines(6) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1037.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8', 'RHO_0 = 1035.0', &
    'REGULARIZE_SURFACE_LAYERS = True' ] !< The parameters used by most of the tests
real, parameter :: T_lay(5) = [ 20.0, 16.0, 12.0, 8.0, 4.0 ] !< The temperatures of the layers set by
                                                              !! set_layers [degC]
real, parameter :: ml_rho(3) = [ 1034.0, 1034.2, 1034.5 ] !< The densities of the mixed and buffer layers
                                                           !! of most tests [kg m-3]
real, parameter :: thr_m = 1.0e-9 !< The tolerance for thicknesses that are expected from closed forms [m]
real, parameter :: thr_T = 1.0e-9 !< The tolerance for temperatures that are expected from closed forms [degC]

contains

!> Collect the tests of the regularization
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("init defaults", test_init_defaults), &
    new_unittest("init reads parameters", test_init_params), &
    new_unittest("no regularization does nothing", test_off), &
    new_unittest("regularization without a bulk mixed layer does nothing", test_no_bulk), &
    new_unittest("regular layers are not changed", test_regular), &
    new_unittest("irregular layers are regularized and conserve", test_irregular), &
    new_unittest("irregular layers across the rows are regularized", test_irregular_rows), &
    new_unittest("strongly irregular layers detrain into the interior", test_detrain), &
    new_unittest("no detrainment with REGULARIZE_SURFACE_DETRAIN false", test_no_detrain), &
    new_unittest("the remapping of the mixed and buffer layers carries their heat", test_remap_heat), &
    new_unittest("the entrainment stops at REG_SFC_SUFFICIENT_ADJ and skips vanished layers", test_sufficient_adj), &
    new_unittest("HMIX_MIN bounds the depth that normalizes the deficit", test_hmix_min), &
    new_unittest("the deficit tolerance sets which columns are regularized", test_tolerance), &
    new_unittest("thickness differences due to topography are not deficits", test_topography), &
    new_unittest("interior layers are exhausted or detrain completely", test_scenarios), &
    new_unittest("the older answers for the entrainment", test_old_answers), &
    new_unittest("two mixed layers and no buffer layers", test_two_layers) ]
end subroutine collect_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> Initialize the control structure for a test
subroutine init_reg(fx, CS)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup, with the parameters of the test
  type(regularize_layers_CS),      intent(inout) :: CS !< The control structure

  call regularize_layers_init(fx%Time, fx%G, fx%GV, fx%PF, fx%diag, CS)
end subroutine init_reg

!> Run the regularization on the state
subroutine run_reg(fx, st, CS)
  type(test_fixture_type),    intent(inout) :: fx !< The model setup
  type(ed_state),             intent(inout) :: st !< The state
  type(regularize_layers_CS), intent(in)    :: CS !< The control structure

  st%ea(:,:,:) = 0.0 ; st%eb(:,:,:) = 0.0
  call regularize_layers(st%h, st%tv, dt_s*fx%US%s_to_T, st%ea, st%eb, fx%G, fx%GV, fx%US, CS)
end subroutine run_reg

!> Set the thicknesses so that the mixed and buffer layers (1 to nkmb) have the thicknesses h_ml(i) in the columns i
!! (counted from the first computational column, repeating if there are more columns), in m, and the interior layers
!! share the rest of the depth of 100 m, in the ratio 1 : 2 : 2 in layers 3 to 5 for nkmb=2.  The state of the layers
!! is set with set_up_bulk_state before.
subroutine set_up_columns(fx, st, nkmb, h_ml)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(ed_state),          intent(inout) :: st !< The state, whose thicknesses are set
  integer,                 intent(in)    :: nkmb !< The number of mixed and buffer layers
  real,                    intent(in)    :: h_ml(:) !< The thickness of each mixed or buffer layer in the
                                                    !! columns [m]
  integer :: i, j, k, n, nz
  real :: h_int ! The thickness of the interior layers [m]

  nz = fx%GV%ke
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    n = 1 + modulo(i - fx%G%isc, size(h_ml))
    do k=1,nkmb ; st%h(i,j,k) = h_ml(n) * fx%GV%m_to_H ; enddo
    h_int = 100.0 - nkmb * h_ml(n)
    do k=nkmb+1,nz ; st%h(i,j,k) = (h_int / real(nz-nkmb)) * fx%GV%m_to_H ; enddo
  enddo ; enddo
end subroutine set_up_columns

!> Set the thickness of every layer of the columns i = 1, 2, ... from the first computational column, repeating if
!! there are more columns than given, from h_col(k,n) [m] for layer k of column n, in every row.
subroutine set_columns(fx, st, h_col)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(ed_state),          intent(inout) :: st !< The state, whose thicknesses are set
  real,                    intent(in)    :: h_col(:,:) !< The thickness of each layer in each column [m]
  integer :: i, j, k, n

  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    n = 1 + modulo(i - fx%G%isc, size(h_col, 2))
    do k=1,fx%GV%ke ; st%h(i,j,k) = h_col(k,n) * fx%GV%m_to_H ; enddo
  enddo ; enddo
end subroutine set_columns

!> Set the thickness of every layer of every column in row j (including the halo columns) from h_row(k) [m]
subroutine set_row(fx, st, j, h_row)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(ed_state),          intent(inout) :: st !< The state, whose thicknesses are set
  integer,                 intent(in)    :: j  !< The j-index of the row
  real,                    intent(in)    :: h_row(:) !< The thickness of each layer [m]
  integer :: i, k

  do k=1,fx%GV%ke ; do i=fx%G%isd,fx%G%ied
    st%h(i,j,k) = h_row(k) * fx%GV%m_to_H
  enddo ; enddo
end subroutine set_row

!> Set the temperature of each layer k to T_lay(k) and its salinity so that its density in the linear equation of
!! state of the tests, rho = 1037 - 0.2 T + 0.8 S [kg m-3], is rho_ml(k) for the top layers that are given and the
!! target density Rlay(k) for the others.  Each degC adds 0.25 ppt to the salinity, which keeps the density.
subroutine set_layers(fx, st, rho_ml)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(ed_state),          intent(inout) :: st !< The state, whose temperatures and salinities are set
  real,                    intent(in)    :: rho_ml(:) !< The densities of the top layers [kg m-3]
  ! Local variables
  real :: rho_k ! The density of a layer [kg m-3]
  integer :: k

  do k=1,fx%GV%ke
    rho_k = fx%GV%Rlay(k) * fx%US%R_to_kg_m3
    if (k <= size(rho_ml)) rho_k = rho_ml(k)
    st%tv%T(:,:,k) = T_lay(k) * fx%US%degC_to_C
    st%tv%S(:,:,k) = ((rho_k - (1037.0 - 0.2*T_lay(k))) / 0.8) * fx%US%ppt_to_S
  enddo
end subroutine set_layers

!> The total thickness of layers k1 to k2 of the column (i,j) [m]
real function depth_m(fx, st, i, j, k1, k2)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(ed_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the column
  integer,                 intent(in) :: j  !< The j-index of the column
  integer,                 intent(in) :: k1 !< The top layer
  integer,                 intent(in) :: k2 !< The bottom layer
  integer :: k

  depth_m = 0.0
  do k=k1,k2 ; depth_m = depth_m + st%h(i,j,k) * fx%GV%H_to_m ; enddo
end function depth_m

!> The depth of the base of the mixed and buffer layers [m] that the regularization gives a thin column, whose three
!! mixed and buffer layers are 1 m thick, between two columns whose mixed and buffer layers are h_m thick each in one
!! direction and two thin columns (or a wall) in the other, in 100 m deep columns with 2 interior layers whose top
!! layer is thick enough to supply the water.  The deficit ratio at a face between a thin and a thick column is
!! (3 * 0.5 (h_m-1)^2 / (h_m+1) + 0.5 (3 h_m - 3)^2 / (197 - 3 h_m)) / max(100 m, HMIX_MIN), the filter gives
!! (1 - wt/2) (-3) + (wt/8) (2 (-3 h_m) + 2 (-3)) = -3 - wt (0.75 h_m - 0.75) at the base of layer 3, and the
!! interior supplies this much.
real function thin_target(h_m, tol1, Hmix_min)
  real, intent(in) :: h_m  !< The thickness of each mixed and buffer layer of the thick columns [m]
  real, intent(in) :: tol1 !< REG_SFC_DEFICIT_TOLERANCE [nondim]
  real, intent(in) :: Hmix_min !< HMIX_MIN [m]
  ! Local variables
  real :: ratio ! The deficit ratio [nondim]
  real :: wt    ! The weight of the filter [nondim]

  ratio = (1.5*(h_m - 1.0)**2 / (h_m + 1.0) + 0.5*(3.0*h_m - 3.0)**2 / (197.0 - 3.0*h_m)) / max(100.0, Hmix_min)
  wt = max(0.0, min(1.0, (ratio - tol1) / (0.2 - 0.2*tol1)))
  thin_target = 3.0 + wt * (0.75*h_m - 0.75)
end function thin_target

!> The mass, the heat and the salt (thickness times temperature or salinity) of a column in code units, and the
!! depth of the bottom of the mixed and buffer layers [H ~> m or kg m-2]
subroutine column_totals(fx, st, i, j, nkmb, hsum, hT, hS, h_ml)
  type(test_fixture_type), intent(in)  :: fx !< The model setup
  type(ed_state),          intent(in)  :: st !< The state
  integer,                 intent(in)  :: i  !< The i-index of the column
  integer,                 intent(in)  :: j  !< The j-index of the column
  integer,                 intent(in)  :: nkmb !< The number of mixed and buffer layers
  real,                    intent(out) :: hsum !< The column thickness [H ~> m or kg m-2]
  real,                    intent(out) :: hT !< The column integral of temperature [C H ~> degC m or degC kg m-2]
  real,                    intent(out) :: hS !< The column integral of salinity [S H ~> ppt m or ppt kg m-2]
  real,                    intent(out) :: h_ml !< The thickness of the mixed and buffer layers [H ~> m or kg m-2]
  integer :: k

  hsum = 0.0 ; hT = 0.0 ; hS = 0.0 ; h_ml = 0.0
  do k=1,fx%GV%ke
    hsum = hsum + st%h(i,j,k) ; hT = hT + st%h(i,j,k)*st%tv%T(i,j,k) ; hS = hS + st%h(i,j,k)*st%tv%S(i,j,k)
    if (k <= nkmb) h_ml = h_ml + st%h(i,j,k)
  enddo
end subroutine column_totals

!> Check that every column conserves its mass, heat and salt, that the thicknesses follow from the entrainments
!! and are not negative, and return the spread of the thickness of the mixed and buffer layers over the columns
!! before and after, from the saved thicknesses h0 and temperatures and salinities T0 and S0.
subroutine check_conservation(error, fx, st, h0, T0, S0, nkmb, label, spread_before, spread_after)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  type(test_fixture_type),       intent(in)    :: fx    !< The model setup
  type(ed_state),                intent(inout) :: st    !< The state after the regularization
  real, dimension(:,:,:),        intent(in)    :: h0    !< The thicknesses before [H ~> m or kg m-2], indexed from 1
  real, dimension(:,:,:),        intent(in)    :: T0    !< The temperatures before [C ~> degC], indexed from 1
  real, dimension(:,:,:),        intent(in)    :: S0    !< The salinities before [S ~> ppt], indexed from 1
  integer,                       intent(in)    :: nkmb  !< The number of mixed and buffer layers
  character(len=*),              intent(in)    :: label !< A description of the case
  real,               optional,  intent(out)   :: spread_before !< The range of thickness of the mixed and buffer
                                                        !! layers over the columns before [H ~> m or kg m-2]
  real,               optional,  intent(out)   :: spread_after !< The same range after [H ~> m or kg m-2]
  ! Local variables
  type(ed_state) :: before ! The state before the regularization
  real :: m0, hT0, hS0, hml0, m1, hT1, hS1, hml1 ! Column totals before and after, in the units of column_totals
  real :: err_m, err_T, err_S, err_h, hnew, hmin ! The largest errors and the smallest new thickness, in the units
                                                 ! of column_totals and [H ~> m or kg m-2]
  real :: ml_min0, ml_max0, ml_min1, ml_max1 ! The smallest and largest thickness of the mixed and buffer layers
                                             ! [H ~> m or kg m-2]
  integer :: i, j, k, nz, isd, jsd

  nz = fx%GV%ke ; isd = fx%G%isd ; jsd = fx%G%jsd
  allocate(before%h(isd:fx%G%ied,jsd:fx%G%jed,nz), before%tv%T(isd:fx%G%ied,jsd:fx%G%jed,nz), &
           before%tv%S(isd:fx%G%ied,jsd:fx%G%jed,nz))
  before%h(:,:,:) = h0(:,:,:) ; before%tv%T(:,:,:) = T0(:,:,:) ; before%tv%S(:,:,:) = S0(:,:,:)
  err_m = 0.0 ; err_T = 0.0 ; err_S = 0.0 ; err_h = 0.0 ; hmin = huge(hmin)
  ml_min0 = huge(hmin) ; ml_max0 = -huge(hmin) ; ml_min1 = huge(hmin) ; ml_max1 = -huge(hmin)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call column_totals(fx, before, i, j, nkmb, m0, hT0, hS0, hml0)
    call column_totals(fx, st, i, j, nkmb, m1, hT1, hS1, hml1)
    err_m = max(err_m, abs(m1 - m0)) ; err_T = max(err_T, abs(hT1 - hT0)) ; err_S = max(err_S, abs(hS1 - hS0))
    ml_min0 = min(ml_min0, hml0) ; ml_max0 = max(ml_max0, hml0)
    ml_min1 = min(ml_min1, hml1) ; ml_max1 = max(ml_max1, hml1)
    do k=1,nz
      hnew = before%h(i,j,k) + st%ea(i,j,k) + st%eb(i,j,k)
      if (k > 1) hnew = hnew - st%eb(i,j,k-1)
      if (k < nz) hnew = hnew - st%ea(i,j,k+1)
      err_h = max(err_h, abs(hnew - st%h(i,j,k)))
      hmin = min(hmin, st%h(i,j,k))
    enddo
  enddo ; enddo
  call check_real(error, err_m * fx%GV%H_to_m, 0.0, thr=1.0e-10, more=label//": column mass is conserved [m]")
  call check_real(error, err_T * fx%GV%H_to_m * fx%US%C_to_degC, 0.0, thr=1.0e-9, &
                  more=label//": column heat is conserved [degC m]")
  call check_real(error, err_S * fx%GV%H_to_m * fx%US%S_to_ppt, 0.0, thr=1.0e-9, &
                  more=label//": column salt is conserved [ppt m]")
  call check_real(error, err_h * fx%GV%H_to_m, 0.0, thr=1.0e-10, &
                  more=label//": the thickness change follows from ea and eb [m]")
  call check(error, hmin >= 0.0, .true., more=label//": no layer has negative thickness")
  call check(error, any(ieee_is_nan(st%tv%T(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:))), .false., &
             more=label//": temperatures are not NaN")
  call check(error, any(ieee_is_nan(st%tv%S(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:))), .false., &
             more=label//": salinities are not NaN")
  call check(error, minval(st%h(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,1)) > 0.0, .true., &
             more=label//": the top layer is not emptied")
  call check(error, minval(st%ea(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) >= -1.0e-12 * fx%GV%m_to_H, .true., &
             more=label//": entrainments from above are not negative")
  if (present(spread_before)) spread_before = ml_max0 - ml_min0
  if (present(spread_after)) spread_after = ml_max1 - ml_min1
end subroutine check_conservation

!> Run the regularization with the parameters base_lines and params on 100 m deep columns with three mixed and
!! buffer layers whose thicknesses are cols(k,n) [m] in column n (repeating in i, the same in every row), and check
!! the conservation, that the mixed and buffer layers of the second (thin) column reach the depth h_thin [m] in
!! every row, and that the other columns keep the thickness of their mixed and buffer layers.  If unchanged is true,
!! nothing may change at all.
subroutine check_thin_column(error, name, params, cols, h_thin, unchanged, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  character(len=*),              intent(in)    :: name  !< A name for the parameter file
  character(len=60),             intent(in)    :: params(:) !< Parameters in addition to base_lines
  real,                          intent(in)    :: cols(:,:) !< The thickness of each layer in each column [m]
  real,                          intent(in)    :: h_thin !< The expected thickness of the mixed and buffer layers
                                                         !! of the thin column [m]
  logical,                       intent(in)    :: unchanged !< If true, the state must not change at all
  character(len=*),              intent(in)    :: label !< A description of the case
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:), T0(:,:,:), S0(:,:,:) ! The state before [H ~> m or kg m-2], [C ~> degC] and
                                                       ! [S ~> ppt]
  real :: err_thin, err_thick ! The largest differences from the expected depths [m]
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: i, j, isc, jsc

  call test_fixture_init(fx, name, [character(len=60) :: base_lines, params])
  isc = fx%G%isc ; jsc = fx%G%jsc
  call set_bulk(fx, 2, 3, nkml_s, nkmb_s)
  call init_reg(fx, CS)
  call set_up_state(fx, st, 0.0)
  call set_layers(fx, st, ml_rho)
  call set_columns(fx, st, cols)
  allocate(h0, source=st%h) ; allocate(T0, source=st%tv%T) ; allocate(S0, source=st%tv%S)
  call run_reg(fx, st, CS)
  call check_conservation(error, fx, st, h0, T0, S0, 3, label)
  err_thin = 0.0 ; err_thick = 0.0
  do j=jsc,fx%G%jec ; do i=isc,fx%G%iec
    if (i == isc+1) then
      err_thin = max(err_thin, abs(depth_m(fx, st, i, j, 1, 3) - h_thin))
    else
      err_thick = max(err_thick, abs(depth_m(fx, st, i, j, 1, 3) - sum(h0(i,j,1:3))*fx%GV%H_to_m))
    endif
  enddo ; enddo
  call check_real(error, err_thin, 0.0, thr=thr_m, more=label//": the thin column reaches its target [m]")
  call check_real(error, err_thick, 0.0, thr=thr_m, more=label//": the thick columns keep their mixed layers [m]")
  if (unchanged) then
    call check_real(error, maxval(abs(st%h - h0)) * fx%GV%H_to_m, 0.0, more=label//": thicknesses are unchanged")
    call check_real(error, maxval(abs(st%ea)) + maxval(abs(st%eb)), 0.0, more=label//": no entrainment is added")
  else
    call check(error, maxval(abs(st%h - h0)) * fx%GV%H_to_m > 0.1, .true., more=label//": the layers change")
  endif
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine check_thin_column

! ----------------------------------------------------------------------------------------------------------------
!  Initialization
! ----------------------------------------------------------------------------------------------------------------

!> The defaults: no regularization of the surface layers, with the thresholds that follow from the default deficit
!! tolerance of 0.5 as tol2 = 0.2 + 0.8 tol1 = 0.6, tol3 = 0.3 + 0.7 tol1 = 0.65 and tol4 = 0.5 + 0.5 tol1 = 0.75.
subroutine test_init_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure

  call test_fixture_init(fx, "reg_defaults")
  call init_reg(fx, CS)
  call check(error, CS%initialized, .true., more="the control structure is marked as initialized")
  call check(error, CS%regularize_surface_layers, .false., more="no regularization by default")
  call check_real(error, CS%h_def_tol1, 0.5, more="default REG_SFC_DEFICIT_TOLERANCE")
  call check_real(error, CS%h_def_tol2, 0.6, more="h_def_tol2 = 0.2 + 0.8 tol1", thr=1.0e-15)
  call check_real(error, CS%h_def_tol3, 0.65, more="h_def_tol3 = 0.3 + 0.7 tol1", thr=1.0e-15)
  call check_real(error, CS%h_def_tol4, 0.75, more="h_def_tol4 = 0.5 + 0.5 tol1", thr=1.0e-15)
  call check_real(error, CS%Hmix_min, 0.0, more="default HMIX_MIN")
  call check(error, CS%debug, .false., more="no debugging by default")
  call test_fixture_end(fx)
end subroutine test_init_defaults

!> Parameters in the file are read and the ones that are lengths are rescaled
subroutine test_init_params(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure

  call test_fixture_init(fx, "reg_params", [character(len=60) :: 'REGULARIZE_SURFACE_LAYERS = True', &
      'REGULARIZE_SURFACE_DETRAIN = False', 'REG_SFC_DENSE_MATCH_TOLERANCE = 0.4', 'REG_SFC_SUFFICIENT_ADJ = 0.7', &
      'REGULARIZE_LAYERS_ANSWER_DATE = 20180101', 'HMIX_MIN = 12.5', 'REG_SFC_DEFICIT_TOLERANCE = 0.3', 'DEBUG = True'])
  call init_reg(fx, CS)
  call check(error, CS%regularize_surface_layers, .true., more="REGULARIZE_SURFACE_LAYERS is read")
  call check(error, CS%reg_sfc_detrain, .false., more="REGULARIZE_SURFACE_DETRAIN is read")
  call check_real(error, CS%density_match_tol, 0.4, more="REG_SFC_DENSE_MATCH_TOLERANCE is read")
  call check_real(error, CS%sufficient_adjustment, 0.7, more="REG_SFC_SUFFICIENT_ADJ is read")
  if (fx%GV%Boussinesq) then
    call check(error, CS%answer_date, 20180101, more="REGULARIZE_LAYERS_ANSWER_DATE is read")
  else
    call check(error, CS%answer_date, 20230701, more="the answer date is at least 20230701 without Boussinesq")
  endif
  call check_real(error, CS%Hmix_min * fx%GV%H_to_m, 12.5, rel=.true., thr=1.0e-12, more="HMIX_MIN is read [m]")
  call check_real(error, CS%h_def_tol1, 0.3, more="REG_SFC_DEFICIT_TOLERANCE is read")
  call check_real(error, CS%h_def_tol2, 0.2 + 0.8*0.3, more="h_def_tol2 follows from the tolerance", thr=1.0e-15)
  call check_real(error, CS%h_def_tol3, 0.3 + 0.7*0.3, more="h_def_tol3 follows from the tolerance", thr=1.0e-15)
  call check_real(error, CS%h_def_tol4, 0.5 + 0.5*0.3, more="h_def_tol4 follows from the tolerance", thr=1.0e-15)
  call check(error, CS%debug, .true., more="DEBUG is read")
  call test_fixture_end(fx)
end subroutine test_init_params

! ----------------------------------------------------------------------------------------------------------------
!  Regularization
! ----------------------------------------------------------------------------------------------------------------

!> With REGULARIZE_SURFACE_LAYERS false nothing is changed, even for columns that differ strongly
subroutine test_off(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:) ! The initial thicknesses [H ~> m or kg m-2]
  integer :: nkml_s, nkmb_s ! The saved numbers of layers

  call test_fixture_init(fx, "reg_off", [character(len=60) :: 'REGULARIZE_SURFACE_LAYERS = False'])
  call set_bulk(fx, 2, 3, nkml_s, nkmb_s)
  call init_reg(fx, CS)
  call set_up_state(fx, st, 0.0)
  call set_layer_density(fx, st, 1, 1034.0) ; call set_layer_density(fx, st, 2, 1034.2)
  call set_layer_density(fx, st, 3, 1034.5)
  call set_up_columns(fx, st, 3, [30.0, 1.0, 30.0, 1.0])
  allocate(h0, mold=st%h) ; h0(:,:,:) = st%h(:,:,:)
  call run_reg(fx, st, CS)
  call check_real(error, maxval(abs(st%h - h0)), 0.0, more="thicknesses are unchanged")
  call check_real(error, maxval(abs(st%ea)) + maxval(abs(st%eb)), 0.0, more="no entrainment is added")
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_off

!> Without a bulk mixed layer in the vertical grid the regularization returns without doing anything
subroutine test_no_bulk(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:) ! The initial thicknesses [H ~> m or kg m-2]

  call test_fixture_init(fx, "reg_nobulk", base_lines)
  call init_reg(fx, CS)
  call set_up_state(fx, st, 0.0)
  call set_up_columns(fx, st, 3, [30.0, 1.0, 30.0, 1.0])
  allocate(h0, mold=st%h) ; h0(:,:,:) = st%h(:,:,:)
  call run_reg(fx, st, CS)
  call check(error, CS%regularize_surface_layers, .true., more="regularization is on")
  call check_real(error, maxval(abs(st%h - h0)), 0.0, more="thicknesses are unchanged without mixed layers")
  call check_real(error, maxval(abs(st%ea)) + maxval(abs(st%eb)), 0.0, more="no entrainment is added")
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_no_bulk

!> Columns that are all the same, or that differ by less than the tolerance, are not changed
subroutine test_regular(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:) ! The initial thicknesses [H ~> m or kg m-2]
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: n ! A case index

  call test_fixture_init(fx, "reg_regular", base_lines)
  call set_bulk(fx, 2, 3, nkml_s, nkmb_s)
  call init_reg(fx, CS)
  call set_up_state(fx, st, 0.0)
  call set_layer_density(fx, st, 1, 1034.0) ; call set_layer_density(fx, st, 2, 1034.2)
  call set_layer_density(fx, st, 3, 1034.5)
  allocate(h0, mold=st%h)
  do n=1,2
    if (n == 1) call set_up_columns(fx, st, 3, [10.0, 10.0, 10.0, 10.0])
    if (n == 2) call set_up_columns(fx, st, 3, [10.0, 11.0, 12.0, 11.0])
    h0(:,:,:) = st%h(:,:,:)
    call run_reg(fx, st, CS)
    call check_real(error, maxval(abs(st%h - h0)), 0.0, more="regular columns are not changed")
    call check_real(error, maxval(abs(st%ea)) + maxval(abs(st%eb)), 0.0, more="no entrainment for regular columns")
  enddo
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_regular

!> Columns whose mixed and buffer layers differ strongly are restructured: the thin columns deepen their mixed layers
!! by entraining from the interior, the mass, heat and salt of each column are conserved, and the horizontal
!! variation of the depth of the mixed and buffer layers falls.  The deficit ratio of the thin (second) column and of
!! its neighbors is (3*0.5*25**2/27 + 0.5*75**2/119)/100 = 0.58357, so wt = 0.8357 and the thin column deepens to
!! 3 + 18.75 wt = 18.669 m (thin_target), all of it from layer 4.  The thick columns are deeper than their targets
!! and their ratio is below tol3 = 0.65, so they keep 78 m, and the fourth column, whose neighbors are both thick, is
!! not changed at all.  DEBUG is off here and in the other tests with closed forms, so that their own checks report
!! errors in the heat and salt instead of the FATAL error of the module's checks, which are on in test_scenarios and
!! test_two_layers.
subroutine test_irregular(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:), T0(:,:,:), S0(:,:,:) ! The state before [H ~> m or kg m-2], [C ~> degC] and
                                                       ! [S ~> ppt]
  real :: spread0, spread1 ! The spread of the thickness of the mixed and buffer layers before and after
                           ! [H ~> m or kg m-2]
  real :: h_tgt ! The expected depth of the base of the mixed and buffer layers of the thin column [m]
  real :: err_thin, err_thick, err_int ! The largest differences from the expected thicknesses [m]
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: i, j, isc

  call test_fixture_init(fx, "reg_irregular", base_lines)
  isc = fx%G%isc
  call set_bulk(fx, 2, 3, nkml_s, nkmb_s)
  call init_reg(fx, CS)
  call set_up_state(fx, st, 0.0)
  call set_layers(fx, st, ml_rho)
  call set_up_columns(fx, st, 3, [26.0, 1.0, 26.0, 26.0])
  allocate(h0, source=st%h) ; allocate(T0, source=st%tv%T) ; allocate(S0, source=st%tv%S)
  call run_reg(fx, st, CS)
  call check_conservation(error, fx, st, h0, T0, S0, 3, "irregular layers", spread0, spread1)
  call check(error, spread1 < spread0, .true., more="the horizontal variation of the mixed layer depth falls")
  h_tgt = thin_target(26.0, 0.5, 0.0)
  call check_real(error, h_tgt, 18.668767507, thr=1.0e-9, more="the closed form of the target depth [m]")
  err_thin = 0.0 ; err_int = 0.0 ; err_thick = 0.0
  do j=fx%G%jsc,fx%G%jec
    err_thin = max(err_thin, abs(depth_m(fx, st, isc+1, j, 1, 3) - h_tgt))
    err_int = max(err_int, abs(depth_m(fx, st, isc+1, j, 4, 4) - (48.5 - (h_tgt - 3.0))), &
                  abs(depth_m(fx, st, isc+1, j, 5, 5) - 48.5))
    do i=isc,isc+2,2
      err_thick = max(err_thick, abs(depth_m(fx, st, i, j, 1, 3) - 78.0))
    enddo
  enddo
  call check_real(error, err_thin, 0.0, thr=thr_m, more="the thin column reaches 18.669 m [m]")
  call check_real(error, err_int, 0.0, thr=thr_m, more="the thin column entrains from layer 4 only [m]")
  call check_real(error, err_thick, 0.0, thr=thr_m, more="the thick columns keep 78 m [m]")
  call check_real(error, maxval(abs(st%h(isc+3,:,:) - h0(isc+3,:,:))), 0.0, &
                  more="the column between thick columns is not changed")
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_irregular

!> As test_irregular, but with the thin columns in the middle row and thick ones in the rows to the south and north,
!! so that the deficits are at the v points and the filter uses the columns to the south and north.  The numbers are
!! the same: the thin columns reach 18.669 m and the thick ones keep 78 m.
subroutine test_irregular_rows(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:), T0(:,:,:), S0(:,:,:) ! The state before [H ~> m or kg m-2], [C ~> degC] and
                                                       ! [S ~> ppt]
  real :: err_thin, err_thick ! The largest differences from the expected thicknesses [m]
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: i, j, jsc

  call test_fixture_init(fx, "reg_irregular_rows", base_lines)
  jsc = fx%G%jsc
  call set_bulk(fx, 2, 3, nkml_s, nkmb_s)
  call init_reg(fx, CS)
  call set_up_state(fx, st, 0.0)
  call set_layers(fx, st, ml_rho)
  call set_up_columns(fx, st, 3, [26.0])
  call set_row(fx, st, jsc+1, [1.0, 1.0, 1.0, 48.5, 48.5])
  allocate(h0, source=st%h) ; allocate(T0, source=st%tv%T) ; allocate(S0, source=st%tv%S)
  call run_reg(fx, st, CS)
  call check_conservation(error, fx, st, h0, T0, S0, 3, "irregular rows")
  err_thin = 0.0 ; err_thick = 0.0
  do j=jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if (j == jsc+1) then
      err_thin = max(err_thin, abs(depth_m(fx, st, i, j, 1, 3) - thin_target(26.0, 0.5, 0.0)))
    else
      err_thick = max(err_thick, abs(depth_m(fx, st, i, j, 1, 3) - 78.0))
    endif
  enddo ; enddo
  call check_real(error, err_thin, 0.0, thr=thr_m, more="the thin row reaches 18.669 m [m]")
  call check_real(error, err_thick, 0.0, thr=thr_m, more="the thick rows keep 78 m [m]")
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_irregular_rows

!> Where the mixed and buffer layers are much too thick and the density of the buffer layer matches an interior layer,
!! the buffer layer detrains into that interior layer.  The first column has the 20 m layers of the fourth column to
!! the west and the 1 m layers of the second to the east, so its deficit ratio is 0.7606 > tol4 = 0.75 and wt = 1:
!! the filtered base of layer 3 is -90/2 + (-60 - 3 - 90 - 90)/8 = -75.375 m and that of layer 4 is
!! -95/2 + (-80 - 51.5 - 95 - 95)/8 = -87.6875 m, so the filtered thickness of layer 4 (and in the same way of
!! layer 5) is 12.3125 m and the buffer layer detrains 7.3125 m into the interior layer whose density it has, which
!! leaves 82.6875 m in the mixed and buffer layers.  These are then remapped onto the filtered interfaces -25.125,
!! -50.25 and -75.375 m scaled to that depth, which gives 27.5625 m in each.  A buffer layer that is 0.5 kg m-3
!! lighter than layer 4 (the third case) matches no interior layer, and the column is not changed.  The third column
!! is the mirror image of the first, and the thin second column deepens to -3/2 - (90 + 90 + 3 + 3)/8 = -24.75 m.
subroutine test_detrain(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:), T0(:,:,:), S0(:,:,:) ! The state before [H ~> m or kg m-2], [C ~> degC] and
                                                       ! [S ~> ppt]
  real :: rho_buf ! The density of the buffer layer [kg m-3]
  real :: h_exp(5) ! The expected thicknesses of the layers of the first and third columns [m]
  real :: T_exp(5) ! The expected temperatures of the layers of the first and third columns [degC]
  real :: err_h, err_T, err_thin ! The largest differences from the expected thicknesses [m] and temperatures [degC]
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: n ! A case index
  integer :: i, j, k, isc, k_det
  character(len=40) :: label ! A description of the case

  call test_fixture_init(fx, "reg_detrain", base_lines)
  isc = fx%G%isc
  call set_bulk(fx, 2, 3, nkml_s, nkmb_s)
  call init_reg(fx, CS)
  call set_up_state(fx, st, 0.0)
  allocate(h0, mold=st%h) ; allocate(T0, mold=st%tv%T) ; allocate(S0, mold=st%tv%S)
  do n=1,3
    write(label, '("detraining layers, case ",i0)') n
    ! The buffer layer has the density of interior layer 4 in the first case and of layer 5 in the second, and is
    ! lighter than layer 4 by 0.5 kg m-3 in the third.
    rho_buf = 1036.0 ; if (n == 1) rho_buf = 1036.5 ; if (n == 2) rho_buf = 1037.0
    call set_layers(fx, st, [1034.0, 1034.2, rho_buf])
    call set_up_columns(fx, st, 3, [30.0, 1.0, 30.0, 20.0])
    h0(:,:,:) = st%h(:,:,:) ; T0(:,:,:) = st%tv%T(:,:,:) ; S0(:,:,:) = st%tv%S(:,:,:)
    call run_reg(fx, st, CS)
    call check_conservation(error, fx, st, h0, T0, S0, 3, trim(label))
    h_exp(:) = [30.0, 30.0, 30.0, 5.0, 5.0] ; T_exp(:) = T_lay(:)
    if (n < 3) then
      k_det = 3 + n
      h_exp(1:3) = 27.5625 ; h_exp(k_det) = 12.3125
      T_exp(2) = (2.4375*T_lay(1) + 25.125*T_lay(2)) / 27.5625
      T_exp(3) = (4.875*T_lay(2) + 22.6875*T_lay(3)) / 27.5625
      T_exp(k_det) = (5.0*T_lay(k_det) + 7.3125*T_lay(3)) / 12.3125
    endif
    err_h = 0.0 ; err_T = 0.0 ; err_thin = 0.0
    do j=fx%G%jsc,fx%G%jec
      err_thin = max(err_thin, abs(depth_m(fx, st, isc+1, j, 1, 3) - 24.75))
      do i=isc,isc+2,2 ; do k=1,5
        err_h = max(err_h, abs(st%h(i,j,k)*fx%GV%H_to_m - h_exp(k)))
        err_T = max(err_T, abs(st%tv%T(i,j,k)*fx%US%C_to_degC - T_exp(k)))
      enddo ; enddo
    enddo
    call check_real(error, err_h, 0.0, thr=thr_m, &
                    more=trim(label)//": the thick columns detrain 7.3125 m, or nothing in case 3 [m]")
    call check_real(error, err_T, 0.0, thr=thr_T, &
                    more=trim(label)//": the detrained and remapped water carries its heat [degC]")
    call check_real(error, err_thin, 0.0, thr=thr_m, more=trim(label)//": the thin column reaches 24.75 m [m]")
    call check(error, maxval(st%ea(isc:fx%G%iec,fx%G%jsc:fx%G%jec,4)) > 0.0, n < 3, &
               more=trim(label)//": water crosses the base of the buffer layer downward only by detrainment")
  enddo
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_detrain

!> With REGULARIZE_SURFACE_DETRAIN false, the columns of the first two cases of test_detrain keep their 90 m of mixed
!! and buffer layers, which the remapping leaves at 30 m each, while the thin column still deepens to 24.75 m.
subroutine test_no_detrain(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:), T0(:,:,:), S0(:,:,:) ! The state before [H ~> m or kg m-2], [C ~> degC] and
                                                       ! [S ~> ppt]
  real :: rho_buf ! The density of the buffer layer [kg m-3]
  real :: err_h, err_thin ! The largest differences from the expected thicknesses [m]
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: n ! A case index
  integer :: j, isc

  call test_fixture_init(fx, "reg_no_detrain", ([character(len=60) :: base_lines, &
                                                  'REGULARIZE_SURFACE_DETRAIN = False']))
  isc = fx%G%isc
  call set_bulk(fx, 2, 3, nkml_s, nkmb_s)
  call init_reg(fx, CS)
  call set_up_state(fx, st, 0.0)
  allocate(h0, mold=st%h) ; allocate(T0, mold=st%tv%T) ; allocate(S0, mold=st%tv%S)
  do n=1,2
    rho_buf = 1036.5 ; if (n == 2) rho_buf = 1037.0
    call set_layers(fx, st, [1034.0, 1034.2, rho_buf])
    call set_up_columns(fx, st, 3, [30.0, 1.0, 30.0, 20.0])
    h0(:,:,:) = st%h(:,:,:) ; T0(:,:,:) = st%tv%T(:,:,:) ; S0(:,:,:) = st%tv%S(:,:,:)
    call run_reg(fx, st, CS)
    call check_conservation(error, fx, st, h0, T0, S0, 3, "no detrainment")
    err_h = 0.0 ; err_thin = 0.0
    do j=fx%G%jsc,fx%G%jec
      err_thin = max(err_thin, abs(depth_m(fx, st, isc+1, j, 1, 3) - 24.75))
      err_h = max(err_h, maxval(abs(st%h(isc,j,:) - h0(isc,j,:))), maxval(abs(st%h(isc+2,j,:) - h0(isc+2,j,:))))
    enddo
    call check_real(error, err_h * fx%GV%H_to_m, 0.0, thr=thr_m, more="the thick columns are not changed [m]")
    call check_real(error, err_thin, 0.0, thr=thr_m, more="the thin column still reaches 24.75 m [m]")
    call check_real(error, maxval(st%ea(:,:,4:5)), 0.0, more="nothing is detrained")
  enddo
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_no_detrain

!> The remapping of the mixed and buffer layers onto the filtered interfaces moves water both upward and downward
!! with the temperature of the layer it comes from.  The thin (second) column has layers of 5, 0.5 and 0.5 m between
!! columns with layers of 1, 39 and 39 m.  Its deficit ratio is 0.6203, between tol2 = 0.6 and tol3 = 0.65, so
!! wt = 1 and there is no detrainment.  Its filtered interfaces are at -5/2 - (1 + 1 + 5 + 5)/8 = -4,
!! -5.5/2 - (40 + 40 + 5.5 + 5.5)/8 = -14.125 and -6/2 - (79 + 79 + 6 + 6)/8 = -24.25 m.  Layer 3 entrains 18.25 m from
!! layer 4, and takes the temperature T3' = (0.5 T3 + 18.25 T4) / 18.75.  The remapping gives 4 m of layer 1 water to
!! layer 1, and 1 m of layer 1 water, 0.5 m of layer 2 water and 8.625 m of layer 3 water to layer 2.  The base of
!! layer 1 moves up, so the mixed layer is not limited, and the answers are the same with the fix of #88.
subroutine test_remap_heat(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:), T0(:,:,:), S0(:,:,:) ! The state before [H ~> m or kg m-2], [C ~> degC] and
                                                       ! [S ~> ppt]
  real :: cols(5,4) ! The thicknesses of the layers in four columns [m]
  real :: h_exp(5) ! The expected thicknesses of the layers of the thin column [m]
  real :: T_exp(5) ! The expected temperatures of the layers of the thin column [degC]
  real :: T3_ent   ! The temperature of layer 3 after the entrainment [degC]
  real :: err_h, err_T ! The largest differences from the expected thicknesses [m] and temperatures [degC]
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: j, k, i

  call test_fixture_init(fx, "reg_remap", base_lines)
  call set_bulk(fx, 2, 3, nkml_s, nkmb_s)
  call init_reg(fx, CS)
  call set_up_state(fx, st, 0.0)
  call set_layers(fx, st, ml_rho)
  cols = reshape([ 1.0, 39.0, 39.0, 10.5, 10.5,   5.0, 0.5, 0.5, 47.0, 47.0, &
                   1.0, 39.0, 39.0, 10.5, 10.5,   1.0, 39.0, 39.0, 10.5, 10.5 ], [5, 4])
  call set_columns(fx, st, cols)
  allocate(h0, source=st%h) ; allocate(T0, source=st%tv%T) ; allocate(S0, source=st%tv%S)
  call run_reg(fx, st, CS)
  call check_conservation(error, fx, st, h0, T0, S0, 3, "remapping")
  T3_ent = (0.5*T_lay(3) + 18.25*T_lay(4)) / 18.75
  h_exp(:) = [4.0, 10.125, 10.125, 28.75, 47.0]
  T_exp(:) = [T_lay(1), (T_lay(1) + 0.5*T_lay(2) + 8.625*T3_ent) / 10.125, T3_ent, T_lay(4), T_lay(5)]
  err_h = 0.0 ; err_T = 0.0
  i = fx%G%isc + 1
  do j=fx%G%jsc,fx%G%jec ; do k=1,5
    err_h = max(err_h, abs(st%h(i,j,k)*fx%GV%H_to_m - h_exp(k)))
    err_T = max(err_T, abs(st%tv%T(i,j,k)*fx%US%C_to_degC - T_exp(k)))
  enddo ; enddo
  call check_real(error, err_h, 0.0, thr=thr_m, more="the thin column is remapped onto the filtered interfaces [m]")
  call check_real(error, err_T, 0.0, thr=thr_T, more="the remapped water carries the heat of its layer [degC]")
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_remap_heat

!> The thicknesses of the layers of columns whose three mixed and buffer layers are h_m thick, with a thin column of
!! 1 m layers second, in 100 m deep columns with 2 interior layers [m]
function pattern_cols(h_m) result(cols)
  real, intent(in) :: h_m !< The thickness of each mixed and buffer layer of the thick columns [m]
  real :: cols(5,4) !< The thickness of each layer of the four columns [m]
  integer :: n

  do n=1,4
    cols(1:3,n) = h_m ; cols(4:5,n) = 0.5*(100.0 - 3.0*h_m)
  enddo
  cols(1:3,2) = 1.0 ; cols(4:5,2) = 48.5
end function pattern_cols

!> The thin column of test_irregular with 12 m in layer 4 targets 18.669 m, 15.669 m more than it has.  Layer 4
!! supplies its 12 m (less an Angstrom), more than the default REG_SFC_SUFFICIENT_ADJ of 0.6 of the target, so the
!! entrainment stops at 15 m.  With 0.9 it goes on into layer 5 and reaches 18.669 m.  A vanished layer 4 is skipped,
!! and layer 5 supplies all of the water.
subroutine test_sufficient_adj(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: cols(5,4) ! The thicknesses of the layers in four columns [m]

  cols = pattern_cols(26.0)
  cols(4:5,2) = [12.0, 85.0]
  call check_thin_column(error, "reg_suff_def", [character(len=60) ::], cols, 15.0, .false., &
                         "sufficient adjustment of 0.6")
  call check_thin_column(error, "reg_suff_09", [character(len=60) :: 'REG_SFC_SUFFICIENT_ADJ = 0.9'], &
                         cols, thin_target(26.0, 0.5, 0.0), .false., "sufficient adjustment of 0.9")
  cols(4:5,2) = [0.0, 97.0]
  call check_thin_column(error, "reg_suff_vanished", [character(len=60) ::], cols, thin_target(26.0, 0.5, 0.0), &
                         .false., "a vanished layer 4")
end subroutine test_sufficient_adj

!> The deficits of test_irregular are divided by HMIX_MIN where it exceeds the mean depth of 100 m: with 200 m the
!! ratio is 0.29 and nothing changes, and with 110 m it is 0.5305 and the thin column deepens less.
subroutine test_hmix_min(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_thin_column(error, "reg_hmix_200", [character(len=60) :: 'HMIX_MIN = 200.0'], pattern_cols(26.0), &
                         3.0, .true., "HMIX_MIN of 200 m")
  call check_thin_column(error, "reg_hmix_110", [character(len=60) :: 'HMIX_MIN = 110.0'], pattern_cols(26.0), &
                         thin_target(26.0, 0.5, 110.0), .false., "HMIX_MIN of 110 m")
end subroutine test_hmix_min

!> Thick columns with 23 m and 24 m layers next to a thin column give deficit ratios of 0.4727 and 0.5078, on either
!! side of the default tolerance of 0.5, so only the second is regularized.  A tolerance that is 10% larger (0.55)
!! leaves the second unchanged as well, and one that is 10% smaller (0.45) regularizes the first.
subroutine test_tolerance(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_thin_column(error, "reg_tol_23", [character(len=60) ::], pattern_cols(23.0), &
                         3.0, .true., "23 m with the default tolerance")
  call check_thin_column(error, "reg_tol_24", [character(len=60) ::], pattern_cols(24.0), &
                         thin_target(24.0, 0.5, 0.0), .false., "24 m with the default tolerance")
  call check_thin_column(error, "reg_tol_24_055", [character(len=60) :: 'REG_SFC_DEFICIT_TOLERANCE = 0.55'], &
                         pattern_cols(24.0), 3.0, .true., "24 m with a tolerance of 0.55")
  call check_thin_column(error, "reg_tol_23_045", [character(len=60) :: 'REG_SFC_DEFICIT_TOLERANCE = 0.45'], &
                         pattern_cols(23.0), thin_target(23.0, 0.45, 0.0), .false., "23 m with a tolerance of 0.45")
end subroutine test_tolerance

!> A column whose bottom is only 11 m deep, with layers of 10, 1 and 0 m, between 100 m deep columns with layers of
!! 10, 40 and 40 m: its buffer layers are thinner only because they are bounded by the bottom, which is not a
!! deficit, so nothing is changed.  The shallow column is in the second column, with deficits at the u points, and
!! then in the middle row, with deficits at the v points.
subroutine test_topography(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:) ! The thicknesses before [H ~> m or kg m-2]
  real :: cols(5,4) ! The thicknesses of the layers in four columns [m]
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: n ! A case index
  character(len=40) :: label ! A description of the case

  call test_fixture_init(fx, "reg_topography", base_lines)
  call set_bulk(fx, 2, 3, nkml_s, nkmb_s)
  call init_reg(fx, CS)
  call set_up_state(fx, st, 0.0)
  allocate(h0, mold=st%h)
  do n=1,2
    call set_layers(fx, st, ml_rho)
    if (n == 1) then
      label = "a shallow column"
      cols = reshape([ 10.0, 40.0, 40.0, 5.0, 5.0,   10.0, 1.0, 0.0, 0.0, 0.0, &
                       10.0, 40.0, 40.0, 5.0, 5.0,   10.0, 40.0, 40.0, 5.0, 5.0 ], [5, 4])
      call set_columns(fx, st, cols)
    else
      label = "a shallow row"
      call set_columns(fx, st, reshape([ 10.0, 40.0, 40.0, 5.0, 5.0 ], [5, 1]))
      call set_row(fx, st, fx%G%jsc+1, [10.0, 1.0, 0.0, 0.0, 0.0])
    endif
    h0(:,:,:) = st%h(:,:,:)
    call run_reg(fx, st, CS)
    call check_real(error, maxval(abs(st%h - h0)), 0.0, more=trim(label)//": thicknesses are unchanged")
    call check_real(error, maxval(abs(st%ea)) + maxval(abs(st%eb)), 0.0, more=trim(label)//": no entrainment")
  enddo
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_topography

!> Scenarios with thin interior layers under thin mixed layers, which the entrainment from the interior exhausts, and
!! with thick mixed layers over thin interior layers, which detrain completely or partly into the interior, for buffer
!! layers with the densities of the different interior layers.  Each must conserve the column properties.  The
!! tolerance is 0.2 (tol3 = 0.44), so that every scenario is regularized, and every scenario entrains from the
!! interior.  The buffer layer detrains where its deficit ratio exceeds tol3 (all but scenarios 2, 4 and 9, whose
!! ratios are 0.378, 0.216 and 0.378), it has the density of an interior layer (never in the third case, which is
!! lighter than layer 4 by 0.5 kg m-3) and that layer is thinner than its filtered thickness, which is the case for
!! the cases marked in det_expected.
subroutine test_scenarios(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:), T0(:,:,:), S0(:,:,:) ! The state before [H ~> m or kg m-2], [C ~> degC] and
                                                       ! [S ~> ppt]
  real :: cols(5,4) ! The thicknesses of the layers in four columns [m]
  real :: rho_buf ! The density of the buffer layer [kg m-3]
  logical :: det_expected(3,10) ! Whether the buffer layer detrains for each density and scenario
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: n, m ! Scenario and density indices
  integer :: is, ie, js, je
  character(len=40) :: label ! A description of the case

  det_expected = reshape([ .false., .true., .false.,   .false., .false., .false.,   .true., .true., .false., &
                           .false., .false., .false.,  .true., .true., .false.,     .true., .false., .false., &
                           .true., .true., .false.,    .true., .true., .false.,     .false., .false., .false., &
                           .false., .true., .false. ], [3, 10])
  call test_fixture_init(fx, "reg_scenarios", ([character(len=60) :: base_lines, 'DEBUG = True', &
                                                 'REG_SFC_DEFICIT_TOLERANCE = 0.2']))
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  call set_bulk(fx, 2, 3, nkml_s, nkmb_s)
  call init_reg(fx, CS)
  call set_up_state(fx, st, 0.0)
  allocate(h0, mold=st%h) ; allocate(T0, mold=st%tv%T) ; allocate(S0, mold=st%tv%S)
  do n=1,10
    select case (n)
      case (1)  ! Thin mixed layers over thin interior layers, next to deep mixed layers.
        cols = reshape([ 1.0, 1.0, 1.0, 0.5, 96.5,   30.0, 30.0, 30.0, 5.0, 5.0, &
                         1.0, 1.0, 1.0, 0.5, 96.5,   30.0, 30.0, 30.0, 5.0, 5.0 ], [5, 4])
      case (2)  ! Deep mixed layers over thin interior layers, next to thin mixed layers.
        cols = reshape([ 30.0, 25.0, 5.0, 0.5, 39.5,   1.0, 1.0, 1.0, 48.0, 49.0, &
                         30.0, 25.0, 5.0, 0.5, 39.5,   1.0, 1.0, 1.0, 48.0, 49.0 ], [5, 4])
      case (3)  ! A thin buffer layer under a deep mixed layer.
        cols = reshape([ 50.0, 30.0, 0.3, 4.0, 15.7,   1.0, 1.0, 1.0, 48.5, 48.5, &
                         50.0, 30.0, 0.3, 4.0, 15.7,   1.0, 1.0, 1.0, 48.5, 48.5 ], [5, 4])
      case (4)  ! Gradual change across the columns.
        cols = reshape([ 5.0, 5.0, 5.0, 42.5, 42.5,   20.0, 20.0, 20.0, 20.0, 20.0, &
                         30.0, 25.0, 15.0, 15.0, 15.0, 20.0, 20.0, 20.0, 20.0, 20.0 ], [5, 4])
      case (5)  ! A deep mixed layer over all of the interior layers.
        cols = reshape([ 40.0, 30.0, 29.0, 0.5, 0.5,   1.0, 1.0, 1.0, 48.0, 49.0, &
                         40.0, 30.0, 29.0, 0.5, 0.5,   1.0, 1.0, 1.0, 48.0, 49.0 ], [5, 4])
      case (6)  ! A thin buffer layer under a deep mixed layer, over thin interior layers.
        cols = reshape([ 40.0, 40.0, 0.2, 10.0, 9.8,   1.0, 1.0, 1.0, 48.0, 49.0, &
                         40.0, 40.0, 0.2, 10.0, 9.8,   1.0, 1.0, 1.0, 48.0, 49.0 ], [5, 4])
      case (7)  ! The same with a still thinner buffer layer and a much thinner top interior layer.
        cols = reshape([ 45.0, 45.0, 0.01, 5.0, 4.99,  1.0, 1.0, 1.0, 20.0, 77.0, &
                         45.0, 45.0, 0.01, 5.0, 4.99,  1.0, 1.0, 1.0, 20.0, 77.0 ], [5, 4])
      case (8)  ! A thick buffer layer that must detrain into a thin interior layer next to deep ones.
        cols = reshape([ 5.0, 5.0, 60.0, 0.5, 29.5,    1.0, 1.0, 1.0, 48.0, 49.0, &
                         5.0, 5.0, 60.0, 0.5, 29.5,    1.0, 1.0, 1.0, 48.0, 49.0 ], [5, 4])
      case (9)  ! As scenario 2, with shallower columns in the middle row (changed below).
        cols = reshape([ 30.0, 25.0, 5.0, 0.5, 39.5,   1.0, 1.0, 1.0, 48.0, 49.0, &
                         30.0, 25.0, 5.0, 0.5, 39.5,   1.0, 1.0, 1.0, 48.0, 49.0 ], [5, 4])
      case (10) ! As scenario 1, with shallower columns in the middle row (changed below).
        cols = reshape([ 1.0, 1.0, 1.0, 0.5, 96.5,   30.0, 30.0, 30.0, 5.0, 5.0, &
                         1.0, 1.0, 1.0, 0.5, 96.5,   30.0, 30.0, 30.0, 5.0, 5.0 ], [5, 4])
    end select
    do m=1,3
      ! The buffer layer has the density of interior layer 4, of layer 5, or of layer 3, which is lighter than any
      ! layer it can detrain into.  Every layer is reset, as the previous case changed the interior layers.
      rho_buf = 1036.0 ; if (m == 1) rho_buf = 1036.5 ; if (m == 2) rho_buf = 1037.0
      call set_layers(fx, st, [1034.0, 1034.2, rho_buf])
      call set_columns(fx, st, cols)
      ! The depth of the middle row of columns differs, which is how topography appears in the layer thicknesses.
      if (n >= 9) st%h(:,js+1,:) = 0.5 * st%h(:,js+1,:)
      h0(:,:,:) = st%h(:,:,:) ; T0(:,:,:) = st%tv%T(:,:,:) ; S0(:,:,:) = st%tv%S(:,:,:)
      call run_reg(fx, st, CS)
      write(label, '("scenario ",i0," density ",i0)') n, m
      call check_conservation(error, fx, st, h0, T0, S0, 3, trim(label))
      call check(error, maxval(abs(st%h(is:ie,js:je,:) - h0(is:ie,js:je,:))) * fx%GV%H_to_m > 0.1, .true., &
                 more=trim(label)//": the layers are regularized")
      call check(error, maxval(st%eb(is:ie,js:je,3)) > 0.0, .true., &
                 more=trim(label)//": water is entrained from the interior")
      call check(error, maxval(st%ea(is:ie,js:je,4)) > 0.0, det_expected(m,n), &
                 more=trim(label)//": the buffer layer detrains where expected")
    enddo
  enddo
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_scenarios

!> The answers from before 2019 differ from the newer ones only in the bookkeeping of the interface depth during the
!! entrainment (e_2d - h_add instead of e_filt), which only differs by roundoff, so the conservation properties hold
!! for both and the thicknesses and temperatures agree to roundoff.  Without the Boussinesq approximation the answer
!! date is raised to 20230701, so that this compares the newer answers with themselves.
subroutine test_old_answers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:), T0(:,:,:), S0(:,:,:) ! The state before [H ~> m or kg m-2], [C ~> degC] and
                                                       ! [S ~> ppt]
  real, allocatable :: h_old(:,:,:), T_old(:,:,:) ! The state after with the older answers [H ~> m or kg m-2] and
                                                  ! [C ~> degC]
  real :: spread0, spread1 ! The spread of the thickness of the mixed and buffer layers before and after
                           ! [H ~> m or kg m-2]
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: n ! A case index: 1 for the older answers and 2 for the newer ones
  integer :: j
  character(len=60) :: date_line ! The answer date parameter

  do n=1,2
    date_line = 'REGULARIZE_LAYERS_ANSWER_DATE = 20180101'
    if (n == 2) date_line = 'REGULARIZE_LAYERS_ANSWER_DATE = 20190101'
    call test_fixture_init(fx, "reg_old", ([character(len=60) :: base_lines, date_line]))
    call set_bulk(fx, 2, 3, nkml_s, nkmb_s)
    call init_reg(fx, CS)
    call set_up_state(fx, st, 0.0)
    call set_layers(fx, st, ml_rho)
    call set_up_columns(fx, st, 3, [26.0, 1.0, 26.0, 26.0])
    if (.not.allocated(h0)) then
      allocate(h0, mold=st%h) ; allocate(T0, mold=st%tv%T) ; allocate(S0, mold=st%tv%S)
    endif
    h0(:,:,:) = st%h(:,:,:) ; T0(:,:,:) = st%tv%T(:,:,:) ; S0(:,:,:) = st%tv%S(:,:,:)
    call run_reg(fx, st, CS)
    if (n == 1) then
      if (fx%GV%Boussinesq) then
        call check(error, CS%answer_date, 20180101, more="the older answers are used")
      else
        call check(error, CS%answer_date, 20230701, more="the newer answers are used without Boussinesq")
      endif
      call check_conservation(error, fx, st, h0, T0, S0, 3, "old answers", spread0, spread1)
      call check(error, spread1 < spread0, .true., more="the horizontal variation of the mixed layer depth falls")
      do j=fx%G%jsc,fx%G%jec
        call check_real(error, depth_m(fx, st, fx%G%isc+1, j, 1, 3), thin_target(26.0, 0.5, 0.0), thr=thr_m, &
                        more="the thin column reaches 18.669 m with the older answers [m]")
      enddo
      allocate(h_old, source=st%h) ; allocate(T_old, source=st%tv%T)
    else
      call check_real(error, maxval(abs(st%h - h_old)) * fx%GV%H_to_m, 0.0, thr=1.0e-12, &
                      more="the older and newer thicknesses agree [m]")
      call check_real(error, maxval(abs(st%tv%T - T_old)) * fx%US%C_to_degC, 0.0, thr=1.0e-12, &
                      more="the older and newer temperatures agree [degC]")
    endif
    call restore_bulk(fx, nkml_s, nkmb_s)
    call clean_up_state(st)
    call test_fixture_end(fx)
  enddo
end subroutine test_old_answers

!> Two mixed layers and no buffer layers, which makes the bottom mixed layer the one at the base
subroutine test_two_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:), T0(:,:,:), S0(:,:,:) ! The state before [H ~> m or kg m-2], [C ~> degC] and
                                                       ! [S ~> ppt]
  real :: spread0, spread1 ! The spread of the thickness of the mixed and buffer layers before and after
                           ! [H ~> m or kg m-2]
  real :: rho_2 ! The density of the second layer [kg m-3]
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: n ! A case index

  call test_fixture_init(fx, "reg_two", ([character(len=60) :: base_lines, 'DEBUG = True']))
  call set_bulk(fx, 2, 2, nkml_s, nkmb_s)
  call init_reg(fx, CS)
  call set_up_state(fx, st, 0.0)
  allocate(h0, mold=st%h) ; allocate(T0, mold=st%tv%T) ; allocate(S0, mold=st%tv%S)
  do n=1,2
    rho_2 = 1036.0 ; if (n == 1) rho_2 = 1034.6
    call set_layers(fx, st, [1034.0, rho_2])
    call set_up_columns(fx, st, 2, merge([40.0, 1.0, 40.0, 40.0], [45.0, 1.0, 45.0, 1.0], n==1))
    h0(:,:,:) = st%h(:,:,:) ; T0(:,:,:) = st%tv%T(:,:,:) ; S0(:,:,:) = st%tv%S(:,:,:)
    call run_reg(fx, st, CS)
    call check_conservation(error, fx, st, h0, T0, S0, 2, "two mixed layers", spread0, spread1)
    call check(error, spread1 < spread0, .true., more="the horizontal variation of the mixed layer depth falls")
  enddo
  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_two_layers

end module MOM_regularize_layers_tests
