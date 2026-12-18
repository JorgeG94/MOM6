! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Further tests of the bulk mixed layer, of options that the other tests of the module do not use: limits on the
!! detrainment of the buffer layers and on the extrapolation of the properties of the buffer layers, the tolerance for
!! splitting the buffer layers, river mixing with the non-Boussinesq energetics, and the friction velocity under an ice
!! shelf in the Ekman layer of the mixed layers.
!!
!! The detrainment and the splitting of the buffer layers into the interior layers have no closed form, so the tests of
!! the options check what must hold for any option: the budgets of mass, heat and salt, the thicknesses that follow from
!! the entrainments, no negative thicknesses, and stable layers below the buffer layers.  They also check that each
!! option is read and that it changes the result of states in which it applies.  The other tests have closed forms, as
!! for the other tests of the bulk mixed layer.
!!
!! The states depend on the target densities of the interior layers, which are those of COORD_CONFIG = "layer_ref"
!! (1035 to 1037 kg m-3 in steps of 0.5 kg m-3), which the drivers set.
module MOM_bulk_mixed_layer_more_tests

use MOM_bulk_mixed_layer_tests, only : bml_case, set_up_case, tear_down_case, reset_case, set_ustar, set_heating
use MOM_bulk_mixed_layer_tests, only : base_lines, dt_s, Rho0_mks, mstar, run_bml, check_result, count_inversions
use MOM_bulk_mixed_layer_tests, only : set_water, g_mks, sal_of_rho, col_rho0, rand_next
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end, shared_grid_copy
use MOM_test_fixture, only : save_shared_grid, restore_shared_grid, set_test_fplane
use MOM_testdrive_utils, only : check, check_real, to_string
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: Cp_mks = 3992.0 !< The heat capacity of the tests of the bulk mixed layer [J kg-1 degC-1]
integer, parameter :: n_sweep = 6  !< The number of passes of forcing of the uniform columns
integer, parameter :: n_pass = 12  !< The number of passes, with the states that are designed for the options

contains

!> Collect the tests of the options of the bulk mixed layer
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("options of the detrainment of the buffer layers", test_detrain_options), &
    new_unittest("random states with the options of the detrainment", test_random_options), &
    new_unittest("limited detrainment of one buffer layer conserves heat and salt (bug #131)", &
                 test_limit_det_one_buffer), &
    new_unittest("random states with one mixed layer and two buffer layers conserve salt (bug #132)", &
                 test_random_one_ml), &
    new_unittest("the tolerance for splitting a light interior layer changes the sorting (bug #210)", &
                 test_split_tol), &
    new_unittest("river mixing with the non-Boussinesq energetics", test_rivermix_nonbous), &
    new_unittest("Ekman layer with the friction velocity under an ice shelf", test_ekman_shelf) ]
end subroutine collect_tests

!> Each set of options of the detrainment of the buffer layers is run with one or two mixed layers and with the numbers
!! of buffer layers whose detrainment reads its options: BUFFER_LAYER_EXTRAP_LIMIT, ALLOWED_DETRAIN_TEMP_CHG,
!! ALLOWED_DETRAIN_SALT_CHG and BUFFER_LAYER_HMIN_THICK and _REL are only read by the detrainment of two buffer layers
!! (mixedlayer_detrain_2), while LIMIT_BUFFER_DETRAIN, BUFFER_LAY_DETRAIN_TIME and BUFFER_SPLIT_RHO_TOL are read with
!! one or two.  Each run has the six passes of forcing of the uniform columns of the sweep of the other tests (cooling,
!! heating, shortwave radiation that is all absorbed, and wind), and six states that are designed for the options to
!! apply (set_designed_state).  The budgets of mass, heat and salt of every column are those of the fluxes, the
!! thicknesses follow from the entrainments, the layers below the buffer layers remain stable, the options are read
!! into the control structure, and the thicknesses differ from those of a run without the options under test.
!!
!! The ALLOWED_DETRAIN_ limits are checked in two places: with BUFFER_LAYER_EXTRAP_LIMIT >= 0 on the properties of the
!! interior layer that receives the detrained water, and always on those of the water that stays in the lower buffer
!! layer when it detrains by extrapolation.  Sets 3 and 4 use them without the other limits, and set 5 with the first.
!!
!! BUFFER_LAYER_EXTRAP_LIMIT also turns on the first place of the ALLOWED_DETRAIN_ limits, so set 14 compares a
!! positive limit with a zero one, which only differ by the limit on the density range of the extrapolation.
!!
!! Two options do not change these results:
!!  - BUFFER_SPLIT_RHO_TOL is used in resort_ML only after the densest of the mixed and buffer layers that are sorted
!!    has been split between two interior layers, but that split stops as soon as the split water would be denser than
!!    the mixed layer (by R0), which it always is with the linear equation of state, which makes R0 and the coordinate
!!    density the same.  This check looks inverted (bug #210, test_split_tol), and once it is fixed the split
!!    exposes bug #146 in the budgets of set 10.
!!  - With two buffer layers BUFFER_LAY_DETRAIN_TIME only weighs the energy of merging the buffer layers against that
!!    of detraining them, with a hard-coded factor of 10 in favor of merging, and no state that was tried (about 250)
!!    changes the choice.
!! For these the test checks that they are read.  The heat and salt budgets are not checked for LIMIT_BUFFER_DETRAIN
!! with one buffer layer, which does not conserve them (bug #131, test_limit_det_one_buffer).
subroutine test_detrain_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: nset = 14 ! The number of sets of options
  character(len=60) :: lines(4,nset) ! The parameters of each set of options
  character(len=60) :: ref_lines(3,nset) ! The parameters of the run that each set is compared with
  integer :: nkbl_min(nset) ! The smallest number of buffer layers that a set is run with
  logical :: changes(2,nset) ! True if a set must change the thicknesses with one and two buffer layers
  logical :: one_buffer_bug(nset) ! True if a set does not conserve heat and salt with one buffer layer (bug #131)
  real, allocatable :: h_opt(:,:,:), h_ref(:,:,:) ! The thicknesses of each column, layer and pass with the options
                   ! and with the reference parameters [m]
  integer :: n, nkml, nkbl
  character(len=56) :: lab ! A label for the case

  lines(:,:) = '' ; ref_lines(:,:) = '' ; nkbl_min(:) = 2 ; changes(:,:) = .true. ; one_buffer_bug(:) = .false.
  lines(1,1) = 'BUFFER_LAYER_EXTRAP_LIMIT = 0.1'
  lines(1,2) = 'BUFFER_LAYER_EXTRAP_LIMIT = 0.0'
  lines(1,3) = 'ALLOWED_DETRAIN_TEMP_CHG = 0.05'
  lines(1,4) = 'ALLOWED_DETRAIN_SALT_CHG = 0.005'
  lines(1,5) = 'BUFFER_LAYER_EXTRAP_LIMIT = 0.5' ; lines(2,5) = 'ALLOWED_DETRAIN_TEMP_CHG = 0.05'
  lines(3,5) = 'ALLOWED_DETRAIN_SALT_CHG = 0.005' ; ref_lines(1,5) = lines(1,5)
  lines(1,6) = 'LIMIT_BUFFER_DETRAIN = True' ; nkbl_min(6) = 1 ; one_buffer_bug(6) = .true.
  lines(1,7) = 'BUFFER_LAYER_HMIN_THICK = 2.0'
  lines(1,8) = 'BUFFER_LAYER_HMIN_REL = 0.2'
  lines(1,9) = 'BUFFER_LAY_DETRAIN_TIME = 1800.0' ; nkbl_min(9) = 1 ; changes(2,9) = .false.
  ! ML_PRESORT_NK_CONV_ADJ must be given with ML_RESORT = True.
  lines(1,10) = 'ML_RESORT = True' ; lines(2,10) = 'ML_PRESORT_NK_CONV_ADJ = 1'
  lines(3,10) = 'BUFFER_SPLIT_RHO_TOL = 0.5' ; ref_lines(1:2,10) = lines(1:2,10)
  nkbl_min(10) = 1 ; changes(:,10) = .false.
  lines(1,11) = 'BML_NONBOUSINESQ = True' ; lines(2,11) = 'ML_RESORT = True'
  lines(3,11) = 'ML_PRESORT_NK_CONV_ADJ = 1' ; lines(4,11) = 'BUFFER_LAYER_EXTRAP_LIMIT = 0.1'
  ref_lines(1:3,11) = lines(1:3,11)
  lines(1,12) = 'BML_NONBOUSINESQ = True' ; lines(2,12) = 'LIMIT_BUFFER_DETRAIN = True'
  lines(3,12) = 'ALLOWED_DETRAIN_TEMP_CHG = 0.05' ; lines(4,12) = 'ALLOWED_DETRAIN_SALT_CHG = 0.005'
  ref_lines(1,12) = lines(1,12) ; nkbl_min(12) = 1 ; one_buffer_bug(12) = .true.
  lines(1,13) = 'BML_NONBOUSINESQ = True' ; lines(2,13) = 'BUFFER_LAY_DETRAIN_TIME = 1800.0'
  ref_lines(1,13) = lines(1,13) ; nkbl_min(13) = 1 ; changes(2,13) = .false.
  lines(1,14) = 'BUFFER_LAYER_EXTRAP_LIMIT = 0.1' ; ref_lines(1,14) = 'BUFFER_LAYER_EXTRAP_LIMIT = 0.0'

  do n=1,nset
    do nkml=1,2 ; do nkbl=nkbl_min(n),2
      write(lab, '("options ",i2,", nkml=",i1,", nkbl=",i1)') n, nkml, nkbl
      call run_option_passes(error, lines(:,n), nkml, nkbl, trim(lab), h_opt, &
                             conserve=.not.(one_buffer_bug(n) .and. (nkbl == 1)))
      call run_option_passes(error, ref_lines(:,n), nkml, nkbl, trim(lab)//" (reference)", h_ref)
      if (changes(nkbl,n)) &
        call check(error, maxval(abs(h_opt(:,:,:) - h_ref(:,:,:))) > 1.0e-6, .true., &
                   more=trim(lab)//": the options change the thicknesses of some column")
    enddo ; enddo
  enddo
end subroutine test_detrain_options

!> Run the passes of test_detrain_options with a set of parameters, and return the thicknesses.  With conserve, the
!! results are checked, including the budgets of heat and salt if conserve is true, and the parameters of the set are
!! checked in the control structure.
subroutine run_option_passes(error, lines, nkml, nkbl, label, h_out, conserve)
  type(error_type), allocatable, intent(inout) :: error    !< Accumulated failures
  character(len=60),             intent(in)    :: lines(:) !< The parameters of the set
  integer,                       intent(in)    :: nkml     !< The number of mixed layers
  integer,                       intent(in)    :: nkbl     !< The number of buffer layers
  character(len=*),              intent(in)    :: label    !< A description of the case
  real, allocatable,             intent(out)   :: h_out(:,:,:) !< The thickness of each column, layer and pass [m]
  logical,             optional, intent(in)    :: conserve !< If present the results are checked, and if true
                                                           !! with the budgets of heat and salt
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  real :: X(4,n_sweep), us(4,n_sweep), sw(4,n_sweep) ! The heat gain [degC m], friction velocity [m s-1] and shortwave
                   ! flux [W m-2] in the columns of each pass of the sweep
  real :: dheat(4) ! The expected heat gain of each column [degC m]
  real :: zero(4)  ! No change of mass or salt [m] or [ppt m]
  real, allocatable :: h_init(:,:,:) ! The initial thicknesses of the case [H ~> m or kg m-2]
  real, allocatable :: T_init(:,:,:) ! The initial temperatures of the case [C ~> degC]
  real, allocatable :: S_init(:,:,:) ! The initial salinities of the case [S ~> ppt]
  integer :: pass, i, k, is, js, n_neg

  X(:,1) = [-50.0, -150.0, -300.0, -600.0]
  X(:,2) = [-1000.0, -1500.0, -2500.0, -5000.0]
  X(:,3) = [20.0, 80.0, 300.0, 1000.0]
  X(:,4) = [-500.0, -200.0, -50.0, 0.0]
  X(:,5) = [0.0, -100.0, 100.0, -400.0]
  X(:,6) = [-250.0, -750.0, -2000.0, 0.0]
  us(:,:) = 0.01 ; us(:,5) = [0.05, 0.1, 0.2, 0.3] ; us(:,6) = [0.0, 0.02, 0.0, 0.1]
  sw(:,:) = 0.0 ; sw(:,4) = [300.0, 300.0, 300.0, 300.0] ; sw(:,6) = [0.0, 100.0, 0.0, 200.0]
  zero(:) = 0.0

  call test_fixture_init(fx, "bml_more_options", ([ character(len=60) :: base_lines, lines, 'ABSORB_ALL_SW = True' ]))
  call set_up_case(fx, bc, nkml, nkbl)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(h_out(4, fx%GV%ke, n_pass))
  h_init = bc%h0 ; T_init = bc%T0 ; S_init = bc%S0
  if (present(conserve)) call check_options_read(error, fx, bc, lines, label)
  n_neg = 0
  do pass=1,n_pass
    call reset_case(fx, bc)
    if (pass <= n_sweep) then
      do i=1,4
        call set_ustar(fx, bc, i, us(i,pass))
        call set_heating(fx, bc, i, X(i,pass))
        bc%st%fluxes%sw(is+i-1,:) = sw(i,pass) * fx%US%W_m2_to_QRZ_T
        bc%optics%sw_pen_band(1,is+i-1,:) = 0.6 * sw(i,pass) * fx%US%W_m2_to_QRZ_T
      enddo
      dheat(:) = X(:,pass) + sw(:,pass) * dt_s / (Rho0_mks * Cp_mks)
    else
      ! Each designed state is a change of the initial state of the case.
      bc%st%h(:,:,:) = h_init(:,:,:) ; bc%st%tv%T(:,:,:) = T_init(:,:,:) ; bc%st%tv%S(:,:,:) = S_init(:,:,:)
      call set_designed_state(fx, bc, pass - n_sweep, dheat)
      bc%h0 = bc%st%h ; bc%T0 = bc%st%tv%T ; bc%S0 = bc%st%tv%S
    endif
    call run_bml(fx, bc)
    if (present(conserve)) then
      if (conserve) then
        call check_result(error, fx, bc, label//", pass "//to_string(pass), dmass=zero, dheat=dheat, dsalt=zero)
      else
        call check_result(error, fx, bc, label//", pass "//to_string(pass), dmass=zero)
      endif
      do i=1,4 ; n_neg = n_neg + count_inversions(fx, bc, is+i-1, js) ; enddo
    endif
    do k=1,fx%GV%ke ; do i=1,4
      h_out(i,k,pass) = bc%st%h(is+i-1,js,k) * fx%GV%H_to_m
    enddo ; enddo
  enddo
  if (present(conserve)) &
    call check(error, n_neg, 0, more=label//": the layers below the mixed and buffer layers are stable")
  call tear_down_case(fx, bc)
  call test_fixture_end(fx)
end subroutine run_option_passes

!> Check that the parameters of a set, given as lines of "NAME = value", are those in the control structure
subroutine check_options_read(error, fx, bc, lines, label)
  type(error_type), allocatable, intent(inout) :: error    !< Accumulated failures
  type(test_fixture_type),       intent(in)    :: fx       !< The model setup
  type(bml_case),                intent(in)    :: bc       !< The case, after its initialization
  character(len=60),             intent(in)    :: lines(:) !< The parameters of the set
  character(len=*),              intent(in)    :: label    !< A description of the case
  real :: val ! The value of a real parameter, in the units of the parameter file [various]
  logical :: lval ! The value of a logical parameter
  integer :: ival ! The value of an integer parameter
  integer :: n, eq
  character(len=60) :: name, str ! The name of the parameter and its value as text
  character(len=120) :: mesg ! The context of a failure

  do n=1,size(lines)
    eq = index(lines(n), '=') ; if (eq == 0) cycle
    name = adjustl(lines(n)(1:eq-1)) ; str = adjustl(lines(n)(eq+1:))
    mesg = label//": "//trim(name)//" is read"
    select case (trim(name))
    case ('BUFFER_LAYER_EXTRAP_LIMIT')
      read(str,*) val ; call check_real(error, bc%CS%BL_extrap_lim, val, thr=0.0, more=trim(mesg))
    case ('ALLOWED_DETRAIN_TEMP_CHG')
      read(str,*) val
      call check_real(error, bc%CS%Allowed_T_chg * fx%US%C_to_degC, val, rel=.true., thr=1.0e-12, more=trim(mesg))
    case ('ALLOWED_DETRAIN_SALT_CHG')
      read(str,*) val
      call check_real(error, bc%CS%Allowed_S_chg * fx%US%S_to_ppt, val, rel=.true., thr=1.0e-12, more=trim(mesg))
    case ('BUFFER_LAYER_HMIN_THICK')
      read(str,*) val
      call check_real(error, bc%CS%Hbuffer_min * fx%GV%H_to_m, val, rel=.true., thr=1.0e-12, more=trim(mesg))
    case ('BUFFER_LAYER_HMIN_REL')
      read(str,*) val ; call check_real(error, bc%CS%Hbuffer_rel_min, val, thr=0.0, more=trim(mesg))
    case ('BUFFER_LAY_DETRAIN_TIME')
      read(str,*) val
      call check_real(error, bc%CS%BL_detrain_time * fx%US%T_to_s, val, rel=.true., thr=1.0e-12, more=trim(mesg))
    case ('BUFFER_SPLIT_RHO_TOL')
      read(str,*) val ; call check_real(error, bc%CS%BL_split_rho_tol, val, thr=0.0, more=trim(mesg))
    case ('LIMIT_BUFFER_DETRAIN')
      read(str,*) lval ; call check(error, bc%CS%limit_det, lval, more=trim(mesg))
    case ('ML_RESORT')
      read(str,*) lval ; call check(error, bc%CS%ML_resort, lval, more=trim(mesg))
    case ('BML_NONBOUSINESQ')
      read(str,*) lval ; call check(error, bc%CS%nonBous_energetics, lval, more=trim(mesg))
    case ('ML_PRESORT_NK_CONV_ADJ')
      read(str,*) ival ; call check(error, bc%CS%ML_presort_nz_conv_adj, ival, more=trim(mesg))
    case default
      call check(error, .false., .true., more=label//": the test does not know the parameter "//trim(name))
    end select
  enddo
end subroutine check_options_read

!> Set layer k of column i (counted from 1 at the first computational point), in all rows, to a thickness, temperature
!! and density
subroutine set_layer(fx, bc, i, k, h_m, T_degC, rho_mks)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(bml_case),          intent(inout) :: bc !< The case
  integer,                 intent(in)    :: i  !< The column, from 1
  integer,                 intent(in)    :: k  !< The layer
  real,                    intent(in)    :: h_m     !< The thickness [m]
  real,                    intent(in)    :: T_degC  !< The temperature [degC]
  real,                    intent(in)    :: rho_mks !< The density [kg m-3]

  bc%st%h(fx%G%isc+i-1,:,k) = h_m * fx%GV%m_to_H
  bc%st%tv%T(fx%G%isc+i-1,:,k) = T_degC * fx%US%degC_to_C
  bc%st%tv%S(fx%G%isc+i-1,:,k) = sal_of_rho(rho_mks, T_degC) * fx%US%ppt_to_S
end subroutine set_layer

!> Set one of the states that are designed for the options of the detrainment to apply, as a change of the initial
!! state of the case, with its forcing, and return the heat that each column gains [degC m].  Rt is the target density
!! of the first interior layer, layer nkmb+1.  In all of them, the mixed layers are 1.5 kg m-3 lighter than Rt, and
!! with two buffer layers the upper buffer layer is lighter than the lower one.
!!  1. The thicknesses of the buffer layers increase from column to column (5i and 10i m with two buffer layers, 10i m
!!     with one), so that the surface regions of the neighbors of a column are thicker or thinner, which is what limits
!!     the detrainment with LIMIT_BUFFER_DETRAIN.  The columns are heated weakly, which shoals the mixed layer.
!!  2. The buffer layers are 0.4 kg m-3 denser than Rt, above a first interior layer that is 0.05i kg m-3 denser than
!!     Rt.  With one buffer layer, the part of it that moves into the interior in a time step is set by
!!     BUFFER_LAY_DETRAIN_TIME.
!!  3. The buffer layers differ only in salinity, 0.6 and 0.2 kg m-3 lighter than Rt, above a massless first interior
!!     layer, and the mixed layer shoals.  The lower buffer layer detrains into the interior by extrapolation, and the
!!     detrained water is outside the range of the temperatures of the buffer layers by more than the limits.
!!  4. A buffer layer that is only 0.001 kg m-3 denser than Rt, of a thickness that increases from column to column,
!!     above a massless first interior layer, with only wind.  With one buffer layer, all of it is split between the
!!     two interior layers unless LIMIT_BUFFER_DETRAIN limits the detrainment.
!!  5. As 3, with an upper buffer layer that is only 0.02i m thick, so that the lower buffer layer detrains by
!!     extrapolation without the energetic balance with the upper one, and the temperature of the water that stays in
!!     it is limited by ALLOWED_DETRAIN_TEMP_CHG.
!!  6. As 5, with buffer layers that differ only in temperature and interior layers at 30 degC, so that the
!!     extrapolated spiciness is not limited by that of the interior and the salinity of the water that stays in the
!!     lower buffer layer is limited by ALLOWED_DETRAIN_SALT_CHG.
subroutine set_designed_state(fx, bc, n, dheat)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(bml_case),          intent(inout) :: bc !< The case
  integer,                 intent(in)    :: n  !< The state, from 1 to 6
  real,                    intent(out)   :: dheat(4) !< The heat gain of each column [degC m]
  real :: Rt ! The target density of the first interior layer [kg m-3]
  real :: T_ml, T_b1, T_b2 ! The temperatures of the mixed layers and of the upper and lower buffer layers [degC]
  real :: X ! The heat gain [degC m]
  real :: us ! The friction velocity [m s-1]
  real :: h_b1, h_b2 ! The thicknesses of the upper and lower buffer layers [m]
  real :: r_b1, r_b2 ! The densities of the upper and lower buffer layers [kg m-3]
  integer :: i, k, nkml, nkmb, kb1

  nkml = bc%nkml ; nkmb = bc%nkmb ; kb1 = nkml + 1
  Rt = fx%GV%Rlay(nkmb+1) * fx%US%R_to_kg_m3
  T_ml = 20.0 ; T_b1 = 20.0 ; T_b2 = 20.0
  if (n == 6) then ; T_ml = 26.5 ; T_b1 = 22.0 ; endif  ! The salinity of all three is that of the lower buffer layer.
  do i=1,4
    us = 0.02 ; X = 5.0 * real(i)
    r_b1 = Rt - 0.6 ; r_b2 = Rt - 0.2
    h_b1 = 10.0 ; h_b2 = 20.0
    select case (n)
    case (1)
      h_b1 = 5.0 * real(i) ; h_b2 = 10.0 * real(i) ; X = 10.0
    case (2)
      r_b1 = Rt + 0.4 ; r_b2 = Rt + 0.4 ; h_b1 = 20.0 ; us = 0.01 ; X = 0.0
    case (4)
      r_b1 = Rt - 0.3 ; r_b2 = Rt + 0.001 ; h_b1 = 5.0 * real(i) ; h_b2 = 10.0 * real(i) ; us = 0.03 ; X = 0.0
    case (5,6)
      h_b1 = 0.02 * real(i)
    end select
    ! A single buffer layer is 10i m thick in the first and fourth states, and 20 m thick in the others.
    if (nkmb == nkml + 1) then
      h_b2 = 20.0 ; if ((n == 1) .or. (n == 4)) h_b2 = 10.0 * real(i)
    endif
    do k=1,nkml ; call set_layer(fx, bc, i, k, 20.0 / real(nkml), T_ml, Rt - 1.5) ; enddo
    if (nkmb == nkml + 2) then
      call set_layer(fx, bc, i, kb1, h_b1, T_b1, r_b1)
      call set_layer(fx, bc, i, nkmb, h_b2, T_b2, r_b2)
    else
      call set_layer(fx, bc, i, nkmb, h_b2, T_b2, r_b2)
    endif
    if (n == 2) call set_layer(fx, bc, i, nkmb+1, 20.0, 20.0, Rt + 0.05*real(i))
    if ((n >= 3) .and. (n <= 5)) bc%st%h(fx%G%isc+i-1,:,nkmb+1) = 0.0
    if (n == 6) then ; do k=nkmb+1,fx%GV%ke
      call set_layer(fx, bc, i, k, 20.0, 30.0, fx%GV%Rlay(k) * fx%US%R_to_kg_m3)
    enddo ; endif
    call set_ustar(fx, bc, i, us)
    call set_heating(fx, bc, i, X)
    dheat(i) = X
  enddo
end subroutine set_designed_state

!> Random states of the mixed and two buffer layers (thicknesses, temperatures and densities, including water that is
!! denser than the interior layers and some massless layers) under random heat, shortwave and wind forcing, and in the
!! second half of the passes water fluxes, with the sets of options of the detrainment and the sorting of the layers.
!! The result is not known in closed form, so the checks are those that hold for any state: the mass changes by the
!! water fluxes, the thicknesses follow from the entrainments, no thickness is negative and the mixed layers are
!! uniform.  With two mixed layers the salt is conserved, and so is the heat apart from the surface fluxes in the
!! passes without water fluxes, whose heat depends on the layers they come from; this holds with resorting too (sets 3
!! and 5).  These budgets are only checked with two mixed layers: with one, the detrainment of the buffer layers does
!! not conserve heat and salt (bug #132, test_random_one_ml), and the first set fails in the 14th pass.  Only two
!! buffer layers are used: with one, limiting the detrainment does not conserve heat and salt (bug #131), and the
!! non-Boussinesq energetics can give negative thicknesses (bug #130).
subroutine test_random_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  integer(kind=8) :: seed ! The state of the random number generator
  real :: dheat(4), dmass(4), dsalt(4) ! Expected changes of the column integrals [degC m], [m], [ppt m]
  integer :: opt, nkml, nkbl, pass
  logical :: conserve ! If true, check the conservation of heat and salt
  logical :: water ! If true, the pass has evaporation and precipitation
  character(len=60) :: lines(5, 5) ! The parameters of each set of options
  character(len=48) :: lab ! A label for the case

  seed = 4321_8
  lines(:,:) = ''
  lines(1,1) = 'BUFFER_LAYER_EXTRAP_LIMIT = 0.5'
  lines(1,2) = 'LIMIT_BUFFER_DETRAIN = True' ; lines(2,2) = 'ALLOWED_DETRAIN_TEMP_CHG = 0.05'
  lines(3,2) = 'ALLOWED_DETRAIN_SALT_CHG = 0.005' ; lines(4,2) = 'BUFFER_LAYER_EXTRAP_LIMIT = 0.2'
  ! ML_PRESORT_NK_CONV_ADJ must be given with ML_RESORT = True.
  lines(1,3) = 'ML_RESORT = True' ; lines(2,3) = 'BUFFER_SPLIT_RHO_TOL = 0.5'
  lines(3,3) = 'BUFFER_LAYER_EXTRAP_LIMIT = 0.5' ; lines(4,3) = 'ML_PRESORT_NK_CONV_ADJ = 1'
  lines(1,4) = 'BML_NONBOUSINESQ = True' ; lines(2,4) = 'LIMIT_BUFFER_DETRAIN = True'
  lines(3,4) = 'ALLOWED_DETRAIN_TEMP_CHG = 0.05' ; lines(4,4) = 'BUFFER_LAYER_EXTRAP_LIMIT = 0.5'
  lines(1,5) = 'ML_RESORT = True' ; lines(2,5) = 'BUFFER_SPLIT_RHO_TOL = 0.01'
  lines(3,5) = 'LIMIT_BUFFER_DETRAIN = True' ; lines(4,5) = 'ALLOWED_DETRAIN_SALT_CHG = 0.001'
  lines(5,5) = 'ML_PRESORT_NK_CONV_ADJ = 1'
  nkbl = 2
  do opt=1,5 ; do nkml=1,2
    ! With one mixed layer, heat and salt are not conserved (bug #132).
    conserve = (nkml == 2)
    write(lab, '("random options ",i1,", nkml=",i1,", nkbl=",i1)') opt, nkml, nkbl
    call test_fixture_init(fx, "bml_more_rand_"//to_string(opt)//to_string(nkml)//to_string(nkbl), &
                           ([ character(len=60) :: base_lines, lines(:,opt), 'ABSORB_ALL_SW = True' ]))
    call set_up_case(fx, bc, nkml, nkbl)
    do pass=1,16
      water = (pass > 8)
      call set_random_state(fx, bc, seed, water, dheat, dmass)
      dsalt(:) = 0.0
      call run_bml(fx, bc)
      if (.not.conserve) then
        call check_result(error, fx, bc, trim(lab), dmass=dmass)
      elseif (water) then
        call check_result(error, fx, bc, trim(lab)//", with water fluxes", dmass=dmass, dsalt=dsalt)
      else
        call check_result(error, fx, bc, trim(lab), dmass=dmass, dheat=dheat, dsalt=dsalt)
      endif
    enddo
    call tear_down_case(fx, bc)
    call test_fixture_end(fx)
  enddo ; enddo
end subroutine test_random_options

!> Set a random state of the mixed and buffer layers and of the thicknesses of the interior layers, with random
!! forcing, as the initial state of a case, and return the expected changes of the heat and mass of each column.
!! The water fluxes are only set if water is true.
subroutine set_random_state(fx, bc, seed, water, dheat, dmass)
  type(test_fixture_type), intent(in)    :: fx    !< The model setup
  type(bml_case),          intent(inout) :: bc    !< The case
  integer(kind=8),         intent(inout) :: seed  !< The state of the random number generator
  logical,                 intent(in)    :: water !< If true, set evaporation and precipitation
  real,                    intent(out)   :: dheat(4) !< The heat gain of each column by the surface heat and
                                                     !! shortwave fluxes [degC m]
  real,                    intent(out)   :: dmass(4) !< The mass change of each column [m]
  real :: rho, T1, h_k, X, sw, E, P ! Temporaries: the density [kg m-3], temperature [degC], thickness [m], heat gain
                   ! [degC m], shortwave flux [W m-2], evaporation and precipitation [kg m-2 s-1]
  integer :: i, k, is

  is = fx%G%isc
  call reset_case(fx, bc)
  bc%st%fluxes%evap(:,:) = 0.0 ; bc%st%fluxes%lprec(:,:) = 0.0
  do i=1,4
    do k=1,bc%nkmb
      h_k = 1.0 + 39.0 * rand_next(seed)
      if (rand_next(seed) < 0.1) h_k = 0.0
      T1 = 4.0 + 12.0 * rand_next(seed)
      rho = 1033.5 + 4.0 * rand_next(seed)
      bc%st%h(is+i-1,:,k) = h_k * fx%GV%m_to_H
      bc%st%tv%T(is+i-1,:,k) = T1 * fx%US%degC_to_C
      bc%st%tv%S(is+i-1,:,k) = sal_of_rho(rho, T1) * fx%US%ppt_to_S
    enddo
    do k=bc%nkmb+1,fx%GV%ke
      bc%st%h(is+i-1,:,k) = (5.0 + 25.0 * rand_next(seed)) * fx%GV%m_to_H
    enddo
    X = -300.0 + 400.0 * rand_next(seed) ; sw = 0.0 ; E = 0.0 ; P = 0.0
    if (rand_next(seed) < 0.5) sw = 600.0 * rand_next(seed)
    if (rand_next(seed) < 0.3) E = 0.03 * rand_next(seed)
    if (rand_next(seed) < 0.3) P = 0.03 * rand_next(seed)
    if (.not.water) then ; E = 0.0 ; P = 0.0 ; endif
    call set_ustar(fx, bc, i, 0.1 * rand_next(seed)**2)
    call set_heating(fx, bc, i, X)
    call set_water(fx, bc, i, E, P)
    bc%st%fluxes%sw(is+i-1,:) = sw * fx%US%W_m2_to_QRZ_T
    bc%optics%sw_pen_band(1,is+i-1,:) = 0.6 * sw * fx%US%W_m2_to_QRZ_T
    dheat(i) = X + sw * dt_s / (Rho0_mks * Cp_mks)
    dmass(i) = (P - E) * dt_s / Rho0_mks
  enddo
  bc%h0 = bc%st%h ; bc%T0 = bc%st%tv%T ; bc%S0 = bc%st%tv%S
end subroutine set_random_state

!> The random states of test_random_options with one mixed layer, two buffer layers and the default options, for which
!! the detrainment of the buffer layers (mixedlayer_detrain_2) does not conserve the salt of the columns (bug #132).
!! The first 16 states of the random sequence from the seed 4321 are those of the first set of test_random_options
!! with one mixed layer, and the passes after the 8th have water fluxes.
subroutine test_random_one_ml(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  integer(kind=8) :: seed ! The state of the random number generator
  real :: dheat(4), dmass(4), dsalt(4) ! Expected changes of the column integrals [degC m], [m], [ppt m]
  integer :: pass

  seed = 4321_8 ; dsalt(:) = 0.0
  call test_fixture_init(fx, "bml_more_rand_one_ml", ([ character(len=60) :: base_lines, 'ABSORB_ALL_SW = True' ]))
  call set_up_case(fx, bc, 1, 2)
  do pass=1,16
    call set_random_state(fx, bc, seed, (pass > 8), dheat, dmass)
    call run_bml(fx, bc)
    call check_result(error, fx, bc, "random state "//to_string(pass)//" with nkml=1 and nkbl=2 (bug #132)", &
                      dmass=dmass, dsalt=dsalt)
  enddo
  call tear_down_case(fx, bc)
  call test_fixture_end(fx)
end subroutine test_random_one_ml

!> With ML_RESORT, BUFFER_SPLIT_RHO_TOL is the fraction of the spacing of the target densities by which a massive
!! interior layer that is lighter than one of the mixed or buffer layers may differ from its target density and still be
!! left in place, instead of being split between the two interior layers whose target densities bracket its density.
!! In the second state of set_designed_state, with one mixed layer and two buffer layers, the first interior layer is
!! 20 m thick, denser than its target density by 0.1, 0.2, 0.3 and 0.4 of the spacing in the four columns and lighter
!! than the buffer layers, so a tolerance of 0.5 must change the result of columns 2 to 4 from that of the default of
!! 0.1.  resort_ML stops before it reaches this layer, as soon as the split of the denser buffer layer would give water
!! that is denser than the mixed layer, which is a stable profile, so the tolerance changes nothing (bug #210).
!! With that check reversed and bug #146 fixed, the first interior layer of columns 2 to 4 ends 28.0 m thick with the
!! tolerance and 24.0, 22.0 and 20.0 m thick without it.  With only the check reversed this test still fails: the
!! split of the buffer layer into the first interior layer mixes in the coordinate density of the second (bug #146),
!! which moves the first interior layer beyond the tolerance.
subroutine test_split_tol(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=60) :: lines(3)     ! The parameters of the run with the tolerance
  character(len=60) :: ref_lines(3) ! The parameters of the run with the default tolerance
  real, allocatable :: h_opt(:,:,:), h_ref(:,:,:) ! The thicknesses of each column, layer and pass with and without
                                                  ! the tolerance [m]

  ! ML_PRESORT_NK_CONV_ADJ must be given with ML_RESORT = True.
  ref_lines(1) = 'ML_RESORT = True' ; ref_lines(2) = 'ML_PRESORT_NK_CONV_ADJ = 1' ; ref_lines(3) = ''
  lines(1:2) = ref_lines(1:2) ; lines(3) = 'BUFFER_SPLIT_RHO_TOL = 0.5'
  call run_option_passes(error, lines, 1, 2, "split tolerance", h_opt)
  call run_option_passes(error, ref_lines, 1, 2, "split tolerance (reference)", h_ref)
  call check(error, maxval(abs(h_opt(:,:,n_sweep+2) - h_ref(:,:,n_sweep+2))) > 1.0e-6, .true., &
             more="the split tolerance leaves the light interior layer of the second designed state in place "//&
                  "(bug #210)")
end subroutine test_split_tol

!> With one buffer layer, LIMIT_BUFFER_DETRAIN limits the part of the buffer layer that moves into the interior, but
!! the temperature and salinity of the buffer layer change as if all of the unlimited part had moved (bug #131), so the
!! heat and salt of the column change although there is only wind.  The state is the fourth of set_designed_state: a
!! buffer layer only 0.001 kg m-3 denser than the target density of the first interior layer, which is massless, so
!! that without the limit all of it would be split between the first two interior layers, and of thicknesses of 10, 20,
!! 30 and 40 m in the four columns, so that the thicker surface regions of their neighbors limit the detrainment.
subroutine test_limit_det_one_buffer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  real :: dheat(4) ! The heat gain of each column [degC m]
  real :: zero(4)  ! No change of mass or salt [m] or [ppt m]
  integer :: nkml

  zero(:) = 0.0
  do nkml=1,2
    call test_fixture_init(fx, "bml_more_limit1_"//to_string(nkml), ([ character(len=60) :: base_lines, &
        'LIMIT_BUFFER_DETRAIN = True' ]))
    call set_up_case(fx, bc, nkml, 1)
    call set_designed_state(fx, bc, 4, dheat)
    bc%h0 = bc%st%h ; bc%T0 = bc%st%tv%T ; bc%S0 = bc%st%tv%S
    call run_bml(fx, bc)
    call check_result(error, fx, bc, "limited detrainment of one buffer layer, nkml="//to_string(nkml)// &
                      " (bug #131)", dmass=zero, dheat=dheat, dsalt=zero)
    call tear_down_case(fx, bc)
    call test_fixture_end(fx)
  enddo
end subroutine test_limit_det_one_buffer

!> River mixing in a model with the non-Boussinesq energetics.  The turbulent kinetic energy that rivers add is
!! 0.5 D g (dSpV/dS) runoff S dt, which is the energy of the Boussinesq case with the specific volume of the water
!! for the reference density.  The runoff is the same in the two runs, with and without river mixing, and so are the
!! layers, so the difference of the thicknesses of the mixed layer is that energy over the work to entrain a unit
!! of the second layer, g Rho0 H (1/R1 - 1/R2) / 2 for a mixed layer of thickness H and density R1 and a layer of
!! density R2 (the same non-Boussinesq energetics as the wind in the other test).  The density of the mixed layer is
!! that of the mixture of the first layer, at 25 degC with the salinity that gives 1034 kg m-3, and the runoff
!! that is fresh and at the temperature of the layer.  In both runs the runoff adds its thickness, runoff dt / Rho0,
!! to the column (the grid is Boussinesq, so the thicknesses are in m whatever the energetics), with the temperature of
!! the first layer and no salt.
subroutine test_rivermix_nonbous(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  real :: runoff, ustar, S1, m, H1, tke_river, R1, Rmix, R2, dRL, Hml_with, Hml_without ! The runoff
                   ! [kg m-2 s-1], the friction velocity [m s-1], the salinity of the layer [ppt], the thickness
                   ! of the runoff [m], of the mixed layer [m], the river TKE [m3 s-2], the densities of the first
                   ! layer, the mixed layer and the second layer [kg m-3], the work per unit of entrainment
                   ! [m2 s-2] and the thickness of the mixed layer with and without river mixing [m]
  real :: g ! The gravitational acceleration [m s-2]
  integer :: is, js, pass

  runoff = 0.04 ; ustar = 0.02
  m = runoff * dt_s / Rho0_mks
  do pass=1,2
    if (pass == 1) then
      call test_fixture_init(fx, "bml_rmnb_with", ([ character(len=60) :: base_lines, 'DO_RIVERMIX = True', &
          'RIVERMIX_DEPTH = 10.0', 'BML_NONBOUSINESQ = True' ]))
    else
      call test_fixture_init(fx, "bml_rmnb_without", ([ character(len=60) :: base_lines, &
          'BML_NONBOUSINESQ = True' ]))
    endif
    call set_up_case(fx, bc, 1, 1)
    g = g_mks(fx)
    is = fx%G%isc ; js = fx%G%jsc
    bc%st%tv%T(:,:,1) = 25.0 * fx%US%degC_to_C
    S1 = sal_of_rho(1034.0, 25.0)
    bc%st%tv%S(:,:,1) = S1 * fx%US%ppt_to_S
    bc%T0 = bc%st%tv%T ; bc%S0 = bc%st%tv%S
    call set_ustar(fx, bc, 1, ustar) ; call set_ustar(fx, bc, 2, ustar)
    bc%st%fluxes%lrunoff(is+1,:) = runoff * (fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s)
    call run_bml(fx, bc)
    call check_result(error, fx, bc, "rivermix nonBous, pass "//to_string(pass), dmass=[0.0, m, 0.0, 0.0], &
                      dheat=[0.0, 25.0*m, 0.0, 0.0], dsalt=[0.0, 0.0, 0.0, 0.0])
    if (pass == 1) then ; Hml_with = bc%Hml(is+1,js) * fx%GV%H_to_m
    else ; Hml_without = bc%Hml(is+1,js) * fx%GV%H_to_m ; endif
    if (pass == 1) then
      call check(error, bc%CS%nonBous_energetics, .true., more="the non-Boussinesq energetics are used")
      call check(error, bc%CS%do_rivermix, .true., more="river mixing is used")
      ! The column with no runoff is not changed by the rivers
      call check_real(error, bc%Hml(is,js) * fx%GV%H_to_m, Hml_without_ref(fx, bc, ustar), rel=.true., &
                      thr=1.0e-8, more="a column without runoff is not changed by river mixing [m]")
    endif
    call tear_down_case(fx, bc)
    call test_fixture_end(fx)
  enddo
  H1 = 20.0 + m
  R1 = 1034.0
  Rmix = (1037.0 - 0.2*25.0) + 0.8*S1*(20.0/H1)
  R2 = 1034.5
  tke_river = 0.5 * 10.0 * g * (0.8 / R1**2) * runoff * S1 * dt_s
  call check(error, Hml_with > Hml_without, .true., more="river mixing deepens the mixed layer with runoff")
  dRL = 0.5 * g * Rho0_mks * H1 * (1.0/Rmix - 1.0/R2)
  ! The model linearizes the specific volume of the runoff about that of the first layer, which changes dRL by about
  ! 1e-7 of its value from this closed form with the exact specific volume of the mixture, 1/Rmix (the mean of the
  ! exact specific volumes of the layer and of the runoff would differ by 2.6e-5).  The tolerance is 1e-6.
  call check_real(error, Hml_with - Hml_without, tke_river / dRL, rel=.true., thr=1.0e-6, &
                  more="the deepening by river mixing is the river TKE over the work per unit of entrainment [m]")
contains
  !> The thickness of the mixed layer of the column without runoff with the same wind [m]
  real function Hml_without_ref(fx, bc, ustar)
    type(test_fixture_type), intent(in) :: fx !< The model setup
    type(bml_case),          intent(in) :: bc !< The case
    real,                    intent(in) :: ustar !< The friction velocity [m s-1]
    real :: R1, R2, dRL ! The densities of the first two layers [kg m-3] and the work per unit of entrainment [m2 s-2]

    R1 = col_rho0(fx, bc, fx%G%isc, fx%G%jsc, 1) ; R2 = col_rho0(fx, bc, fx%G%isc, fx%G%jsc, 2)
    dRL = 0.5 * g_mks(fx) * Rho0_mks * 20.0 * (1.0/R1 - 1.0/R2)
    Hml_without_ref = 20.0 + mstar * ustar**3 * dt_s / dRL
  end function Hml_without_ref
end subroutine test_rivermix_nonbous

!> The friction velocity under an ice shelf, weighted by the fraction of the cell that is covered, sets the thickness
!! of the top of the mixed layers when the Ekman layer is resolved: H / (3 + sqrt(|f| H (|f| H + 2 k u) / (k u)^2))
!! with the weighted friction velocity u.  In the first pass there is no average specific volume, and the shelf
!! friction velocity is used as it is.  In the second the average specific volume SpV of the top layer is
!! 1/1030 m3 kg-1, which differs from the reciprocal of the reference density, and the shelf friction velocity is
!! divided by Rho0 SpV (in this Boussinesq model SpV is used for nothing else).  The other layers have another specific
!! volume, so that only that of the top layer may be used.
subroutine test_ekman_shelf(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the Coriolis parameter is set
  real :: f0, frac(4), u_ocn, u_shelf, kU, H_ml, absf_H, h1_exp ! The Coriolis parameter [s-1], the shelf fraction
                   ! [nondim], the two friction velocities [m s-1], the von Karman constant times the friction velocity
                   ! [m s-1], the thickness of the mixed layer [m], the nondimensional |f| H and the expected
                   ! thickness of the top mixed layer [m]
  real :: SpV_mks ! The average specific volume of the top layer [m3 kg-1]
  real :: u_eff   ! The shelf friction velocity as the model uses it [m s-1]
  integer :: i, is, js, pass

  f0 = 1.0e-4 ; frac = [0.0, 0.5, 1.0, 0.25] ; u_ocn = 0.01 ; u_shelf = 0.03 ; SpV_mks = 1.0 / 1030.0
  do pass=1,2
    call test_fixture_init(fx, "bml_ekman_shelf"//to_string(pass), ([ character(len=60) :: base_lines, &
        'RESOLVE_EKMAN = True', 'ML_OMEGA_FRAC = 0.5' ]))
    call set_up_case(fx, bc, 2, 1, shelf=.true.)
    is = fx%G%isc ; js = fx%G%jsc
    u_eff = u_shelf
    if (pass == 2) then
      allocate(bc%st%tv%SpV_avg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), &
               source=fx%US%R_to_kg_m3/1040.0)
      bc%st%tv%SpV_avg(:,:,1) = SpV_mks*fx%US%R_to_kg_m3
      u_eff = u_shelf / (Rho0_mks * SpV_mks)
    endif
    call save_shared_grid(fx, gcopy)
    call set_test_fplane(fx, f0 * fx%US%T_to_s)
    do i=1,4
      call set_ustar(fx, bc, i, u_ocn)
      bc%st%fluxes%ustar_shelf(is+i-1,:) = u_shelf * fx%US%m_to_Z * fx%US%T_to_s
      bc%st%fluxes%frac_shelf_h(is+i-1,:) = frac(i)
    enddo
    call run_bml(fx, bc)
    call check_result(error, fx, bc, "Ekman with shelf", dmass=[0.0, 0.0, 0.0, 0.0])
    do i=1,4
      H_ml = (bc%st%h(is+i-1,js,1) + bc%st%h(is+i-1,js,2)) * fx%GV%H_to_m
      kU = bc%CS%vonKar * ((1.0 - frac(i)) * u_ocn + frac(i) * u_eff)
      absf_H = f0 * H_ml
      h1_exp = H_ml / (3.0 + sqrt(absf_H * (absf_H + 2.0*kU) / kU**2))
      call check_real(error, bc%st%h(is+i-1,js,1) * fx%GV%H_to_m, h1_exp, rel=.true., thr=1.0e-9, &
                      more="pass "//to_string(pass)//": the top mixed layer resolves the Ekman layer with the shelf "//&
                      "friction [m]")
    enddo
    call restore_shared_grid(fx, gcopy)
    call tear_down_case(fx, bc)
    call test_fixture_end(fx)
  enddo
end subroutine test_ekman_shelf

end module MOM_bulk_mixed_layer_more_tests
