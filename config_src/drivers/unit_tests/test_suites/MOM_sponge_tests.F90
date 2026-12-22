! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the sponges of the isopycnal (layered) mode, MOM_sponge: finding the columns in the sponge, damping
!! the tracers and the interface heights toward their reference values, the layer thicknesses and entrainment
!! that follow, the mixed layer density and the sponges of the zonal means.
!!
!! The tests use the shared grid of the test fixture and layers that are 100 m thick, in sponge columns with a
!! damping rate times the time step of 0.5, unless a test says otherwise.  The interface motion w across the
!! interface above a layer is w = (e - e_ref) damp, for the interface height e and its reference value e_ref (with
!! the stretching of the reference profile that makes the bottom depths agree), and the layer thickness changes by
!! h + w_below - w, so that the column thickness is conserved when the surface is not damped.  The new tracer is
!! (h x + R (damp h + inflow)) / (h (1 + damp) + inflow) for the reference value R and the mass of water that
!! enters the layer from the neighbors, which is easily found by hand for the cases below.  Inputs are set in
!! MKS units and results are compared in MKS units, so that running the suite with dimensional rescaling tests
!! dimensional consistency.
module MOM_sponge_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : check_var, post_secs
use MOM_sponge, only : sponge_CS, initialize_sponge, set_up_sponge_field, set_up_sponge_ML_density
use MOM_sponge, only : apply_sponge, sponge_end, init_sponge_diags
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail, remove_file
use MOM_time_manager, only : set_time
use MOM_variables, only : thermo_var_ptrs
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests, collect_w_diag_tests

real, parameter :: dt_s = 1000.0 !< The time step of the tests [s]
real, parameter :: rate_s = 5.0e-4 !< The restoring rate in the sponge columns, which makes damp = 0.5 [s-1]
real, parameter :: tol = 1.0e-12 !< The relative tolerance of comparisons that only differ by rounding [nondim]

!> The data of a test of the sponge
type :: sponge_state
  type(sponge_CS), pointer :: CS => NULL()  !< The sponge control structure
  real, allocatable :: Ir(:,:)      !< The inverse restoring time [T-1 ~> s-1]
  real, allocatable :: eta_ref(:,:,:) !< The interface heights to damp toward [Z ~> m]
  real, allocatable :: h(:,:,:)     !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: ea(:,:,:)    !< The entrainment from above [H ~> m or kg m-2]
  real, allocatable :: eb(:,:,:)    !< The entrainment from below [H ~> m or kg m-2]
  real, allocatable :: f1(:,:,:)    !< A first tracer that is damped [conc]
  real, allocatable :: f2(:,:,:)    !< A second tracer that is damped [conc]
  real, allocatable :: ref1(:,:,:)  !< The reference value of the first tracer [conc]
  real, allocatable :: ref2(:,:,:)  !< The reference value of the second tracer [conc]
  real, allocatable :: Rcv_ml(:,:)  !< The coordinate density of the mixed layer [R ~> kg m-3]
  real, allocatable :: Rcv_ref(:,:) !< The reference coordinate density of the mixed layer [R ~> kg m-3]
end type sponge_state

contains

!> Collect the tests of the layered sponge
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("no sponge unless SPONGE is true", test_unused), &
    new_unittest("tracers relax with the reference at rest", test_relax_at_rest), &
    new_unittest("interfaces moving down and entrainment", test_interface_down), &
    new_unittest("interfaces moving up and entrainment", test_interface_up), &
    new_unittest("stretched reference profile", test_stretched_reference), &
    new_unittest("layers cannot be thinner than Angstrom", test_angstrom_limit), &
    new_unittest("columns with their own rates, references and land", test_varied_columns), &
    new_unittest("specific volume sets the interface heights", test_specific_volume), &
    new_unittest("specific volume that varies between layers", test_specific_volume_varied), &
    new_unittest("bulk mixed layer", test_bulk_mixed_layer), &
    new_unittest("bulk mixed layer, layers lighter than the mixed layer", test_bulk_light_layers), &
    new_unittest("bulk mixed layer, the restored density selects the layers", test_bulk_restored_density), &
    new_unittest("bulk mixed layer, interfaces rising", test_bulk_rising), &
    new_unittest("bulk mixed layer, water rising into the mixed layer", test_bulk_into_mixed_layer), &
    new_unittest("second initialization warns and keeps the sponge", test_reinit), &
    new_unittest("zonal-mean sponge, tracers", test_i_mean_tracers), &
    new_unittest("zonal-mean sponge, thickness-weighted means and rates by row", test_i_mean_weighted), &
    new_unittest("zonal-mean sponge, interfaces moving up", test_i_mean_interfaces_up), &
    new_unittest("zonal-mean sponge, interfaces moving down", test_i_mean_interfaces_down), &
    new_unittest("zonal-mean sponge, specific volume", test_i_mean_specific_volume), &
    new_unittest("zonal-mean sponge, entrained water and a reference below the bottom", test_i_mean_entrain), &
    new_unittest("a field with fewer layers than the model", test_fewer_layers), &
    new_unittest("sponge end", test_end) ]
end subroutine collect_tests

!> Collect the test of the diagnostics of the layered sponge
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("layered sponge diagnostics", test_diags) ]
end subroutine collect_diag_tests

!> Collect the test of the diagnostic of the diapycnal motion in the sponge columns, which fails on purpose
!! until #315 is fixed
subroutine collect_w_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("w_sponge in the sponge columns (#315)", test_w_diag_columns) ]
end subroutine collect_w_diag_tests

!> Allocate the arrays of a sponge test and set up the sponge in the columns with i = 2 and 3 of the domain,
!! with model layers that are 100 m thick and a reference profile of the interface depths ref_m (in m), with
!! tracers whose initial values and references vary from layer to layer.
subroutine setup_state(fx, st, ref_m, do_init)
  type(test_fixture_type), intent(in)    :: fx      !< The model setup
  type(sponge_state),      intent(inout) :: st      !< The state to set up
  real,                    intent(in)    :: ref_m(6) !< The depths of the reference interfaces, positive up [m]
  logical,                 intent(in)    :: do_init !< If true, initialize the sponge with these columns
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index

  allocate(st%Ir(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(st%eta_ref(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6))
  allocate(st%h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=100.0*fx%US%m_to_Z*fx%GV%Z_to_H)
  allocate(st%ea(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  allocate(st%eb(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  allocate(st%f1(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  allocate(st%f2(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  allocate(st%ref1(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  allocate(st%ref2(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  do k=1,6 ; st%eta_ref(:,:,k) = ref_m(k) * fx%US%m_to_Z ; enddo
  do k=1,5
    st%f1(:,:,k) = 10.0*real(k) ; st%ref1(:,:,k) = 3.0*real(k) + 1.0
    st%f2(:,:,k) = 2.0 - 0.5*real(k) ; st%ref2(:,:,k) = -real(k)
  enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if ((i - fx%G%isc + 1 == 2) .or. (i - fx%G%isc + 1 == 3)) st%Ir(i,j) = rate_s * fx%US%T_to_s
  enddo ; enddo
  if (do_init) then
    call initialize_sponge(st%Ir, st%eta_ref, fx%G, fx%PF, st%CS, fx%GV)
    call set_up_sponge_field(st%ref1, st%f1, fx%G, fx%GV, 5, st%CS)
    call set_up_sponge_field(st%ref2, st%f2, fx%G, fx%GV, 5, st%CS)
  endif
end subroutine setup_state

!> Check one column of the damped state against the expected thicknesses and entrainments (in m), which are
!! given relative to the layer thickness of 100 m, and the tracers relaxed with the inflow of water to each layer
!! that is given in m.  The tracers must start from the values of setup_state, with their references offset by
!! ref_off, and the column is damped by damp, which is 0.5 unless it is given.
subroutine check_column(error, fx, st, i, j, h_m, ea_m, eb_m, inflow_m, label, damp, ref_off)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type), intent(in) :: fx       !< The model setup
  type(sponge_state),      intent(in) :: st       !< The damped state
  integer,                 intent(in) :: i        !< The zonal index of the column
  integer,                 intent(in) :: j        !< The meridional index of the column
  real,                    intent(in) :: h_m(5)   !< The expected layer thicknesses [m]
  real,                    intent(in) :: ea_m(5)  !< The expected entrainment from above [m]
  real,                    intent(in) :: eb_m(5)  !< The expected entrainment from below [m]
  real,                    intent(in) :: inflow_m(5) !< The mass of water that mixes into each layer [m]
  character(len=*),        intent(in) :: label    !< A description of the case
  real,          optional, intent(in) :: damp     !< The time step times the restoring rate [nondim]
  real,          optional, intent(in) :: ref_off  !< The offset of the tracer references from setup_state [conc]
  real :: mH ! The conversion from m to H [H m-1]
  real :: dmp ! The time step times the restoring rate [nondim]
  real :: off ! The offset of the tracer references [conc]
  integer :: k ! Loop index

  dmp = 0.5 ; if (present(damp)) dmp = damp
  off = 0.0 ; if (present(ref_off)) off = ref_off
  mH = fx%US%m_to_Z * fx%GV%Z_to_H
  do k=1,5
    call check_real(error, st%h(i,j,k), h_m(k)*mH, thr=tol*100.0*mH, more=label//": thickness of layer "//digit(k))
    call check_real(error, st%ea(i,j,k), ea_m(k)*mH, thr=tol*100.0*mH, more=label//": ea of layer "//digit(k))
    call check_real(error, st%eb(i,j,k), eb_m(k)*mH, thr=tol*100.0*mH, more=label//": eb of layer "//digit(k))
    call check_tracers(error, st, i, j, k, inflow_m(k), label, dmp, off)
  enddo
end subroutine check_column

!> Check both tracers of layer k of a column, which started from the values of setup_state in a layer that was
!! 100 m thick, with references that are offset by ref_off, and are relaxed with an inflow of inflow_m (in m)
!! of water at the reference value: x = (h x0 + R (damp h + inflow)) / (h (1 + damp) + inflow).
subroutine check_tracers(error, st, i, j, k, inflow_m, label, damp, ref_off)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(sponge_state),      intent(in) :: st       !< The damped state
  integer,                 intent(in) :: i        !< The zonal index of the column
  integer,                 intent(in) :: j        !< The meridional index of the column
  integer,                 intent(in) :: k        !< The layer
  real,                    intent(in) :: inflow_m !< The mass of water that mixes into the layer [m]
  character(len=*),        intent(in) :: label    !< A description of the case
  real,                    intent(in) :: damp     !< The time step times the restoring rate [nondim]
  real,                    intent(in) :: ref_off  !< The offset of the tracer references from setup_state [conc]
  real :: x0, ref, expect  ! An initial tracer, its reference and its expected value [conc]

  x0 = 10.0*real(k) ; ref = (3.0*real(k) + 1.0) + ref_off
  expect = (100.0*x0 + ref*(100.0*damp + inflow_m)) / (100.0*(1.0 + damp) + inflow_m)
  call check_real(error, st%f1(i,j,k), expect, thr=tol*max(abs(expect), 1.0), &
                  more=label//": tracer 1 of layer "//digit(k))
  x0 = 2.0 - 0.5*real(k) ; ref = -real(k) + ref_off
  expect = (100.0*x0 + ref*(100.0*damp + inflow_m)) / (100.0*(1.0 + damp) + inflow_m)
  call check_real(error, st%f2(i,j,k), expect, thr=tol*max(abs(expect), 1.0), &
                  more=label//": tracer 2 of layer "//digit(k))
end subroutine check_tracers

!> The text of a single digit
function digit(k) result(s)
  integer, intent(in) :: k !< The integer, which is between 0 and 9
  character(len=1) :: s !< Its text

  s = achar(iachar('0') + k)
end function digit

!> Check that every column of the computational domain that is outside the sponge, because it has no restoring
!! rate or is land, is unchanged: its thicknesses, entrainments and both tracers.  If everywhere is true, every
!! column is checked.
subroutine check_outside(error, fx, st, label, everywhere)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type), intent(in) :: fx    !< The model setup
  type(sponge_state),      intent(in) :: st    !< The damped state
  character(len=*),        intent(in) :: label !< A description of the case
  logical,       optional, intent(in) :: everywhere !< If true, check every column, not only those outside
  logical :: all_cols ! True if every column is checked
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index
  integer :: nbad ! The number of mismatches
  integer :: ncol ! The number of columns checked

  all_cols = .false. ; if (present(everywhere)) all_cols = everywhere
  nbad = 0 ; ncol = 0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if (all_cols .or. (st%Ir(i,j) <= 0.0) .or. (fx%G%mask2dT(i,j) <= 0.0)) then
      ncol = ncol + 1
      do k=1,5
        if (st%f1(i,j,k) /= 10.0*real(k)) nbad = nbad + 1
        if (st%f2(i,j,k) /= 2.0 - 0.5*real(k)) nbad = nbad + 1
        if (st%h(i,j,k) /= 100.0*fx%US%m_to_Z*fx%GV%Z_to_H) nbad = nbad + 1
        if ((st%ea(i,j,k) /= 0.0) .or. (st%eb(i,j,k) /= 0.0)) nbad = nbad + 1
      enddo
    endif
  enddo ; enddo
  call check(error, ncol > 0, more=label//": there are columns to check outside the sponge")
  call check(error, nbad, 0, more=label//": columns outside the sponge are not changed")
end subroutine check_outside

!> Check that the sponge is not set up unless SPONGE is true, and that the routines are safe without one: the
!! thicknesses, entrainments and tracers of every column, including those with a restoring rate, are not changed
!! by apply_sponge, even with interfaces that are away from their references.
subroutine test_unused(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv

  call test_fixture_init(fx, "sponge_unused")
  call setup_state(fx, st, [0.0, -120.0, -200.0, -280.0, -400.0, -500.0], .true.)
  call check(error, .not.associated(st%CS), more="no control structure when SPONGE is false")
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  call check_outside(error, fx, st, "apply_sponge without a sponge", everywhere=.true.)
  allocate(st%Rcv_ref(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1.5*fx%GV%Rho0)
  call set_up_sponge_ML_density(st%Rcv_ref, fx%G, st%CS)
  call check(error, .not.associated(st%CS), more="still no control structure after the mixed layer density")
  call init_sponge_diags(fx%Time, fx%G, fx%GV, fx%US, fx%diag, st%CS)
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_unused

!> Check the columns that are damped, and that with the interfaces at their reference heights the layer
!! thicknesses do not change and the tracers relax as (x + damp R) / (1 + damp)
subroutine test_relax_at_rest(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  integer :: i ! Loop index
  integer :: j ! Loop index

  call test_fixture_init(fx, "sponge_rest", [character(len=60) :: 'SPONGE = True'])
  call setup_state(fx, st, [0.0, -100.0, -200.0, -300.0, -400.0, -500.0], .true.)
  call check(error, associated(st%CS), more="control structure is allocated with SPONGE true")
  call check(error, st%CS%num_col, 6, more="six columns have a positive rate")
  call check(error, st%CS%fldno, 2, more="two fields are registered")
  call check(error, .not.st%CS%bulkmixedlayer, more="no bulk mixed layer by default")
  call check(error, .not.st%CS%do_i_mean_sponge, more="no zonal-mean sponge by default")
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    call check_column(error, fx, st, i, j, [100.0, 100.0, 100.0, 100.0, 100.0], [0.0, 0.0, 0.0, 0.0, 0.0], &
                      [0.0, 0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 0.0, 0.0], "reference at rest")
  enddo ; enddo
  call check_outside(error, fx, st, "reference at rest")
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_relax_at_rest

!> Check interfaces 2 and 5 that are 20 m above their references.  With damp = 0.5, w = 10 m through each of
!! them, the lower layer of each is thinner by 10 m and the layer below is thicker.  Working up from the bottom:
!! layer 5 has w = 10 and thins to 90 m; layer 4 has no w of its own, receives the 10 m from below, becomes 110
!! m thick and has eb = 10 m; layers 3 has nothing; layer 2 thins to 90 m like layer 5; layer 1 receives the 10 m
!! and has eb = 10 m.  The column is still 500 m thick.
subroutine test_interface_down(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real :: mH ! The conversion from m to H [H m-1]
  real :: total ! The column integral of the target [conc m]
  integer :: i ! Loop index
  integer :: j ! Loop index

  call test_fixture_init(fx, "sponge_down", [character(len=60) :: 'SPONGE = True'])
  call setup_state(fx, st, [0.0, -120.0, -200.0, -300.0, -420.0, -500.0], .true.)
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    call check_column(error, fx, st, i, j, [110.0, 90.0, 100.0, 110.0, 90.0], [0.0, 0.0, 0.0, 0.0, 0.0], &
                      [10.0, 0.0, 0.0, 10.0, 0.0], [10.0, 0.0, 0.0, 10.0, 0.0], "down")
    mH = fx%US%m_to_Z * fx%GV%Z_to_H
    total = sum(st%h(i,j,:))
    call check_real(error, total, 500.0*mH, thr=tol*500.0*mH, more="down: the column thickness is conserved")
  enddo ; enddo
  call check_outside(error, fx, st, "down")
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_interface_down

!> Check interface 2 that is 20 m below its reference.  With damp = 0.5, w = -10 m, so layer 2 thickens
!! by 10 m with ea = 10 m, layer 1 thins by 10 m, and layer 2 has an inflow of 10 m.
subroutine test_interface_up(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  integer :: i ! Loop index
  integer :: j ! Loop index

  call test_fixture_init(fx, "sponge_up", [character(len=60) :: 'SPONGE = True'])
  call setup_state(fx, st, [0.0, -80.0, -200.0, -300.0, -400.0, -500.0], .true.)
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    call check_column(error, fx, st, i, j, [90.0, 110.0, 100.0, 100.0, 100.0], [0.0, 10.0, 0.0, 0.0, 0.0], &
                      [0.0, 0.0, 0.0, 0.0, 0.0], [0.0, 10.0, 0.0, 0.0, 0.0], "up")
  enddo ; enddo
  call check_outside(error, fx, st, "up")
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_interface_up

!> Check columns that each have their own restoring rate, tracer references and reference depth of interface 2,
!! with one cell that has a positive rate but is land.  In the columns with i = 2, 3 and 4 of the domain (counted
!! from the first column of the computational domain) and row j, the damping is damp = 0.2 i + 0.1 j, the tracer
!! references are offset by 10 i + 100 j from those of setup_state, and the reference of interface 2 is d = -20,
!! 20 or 30 m (for i = 2, 3 and 4) plus 2 (j - 1) m above the model's interface at -100 m.  In the third row the
!! whole reference profile is twice as deep, so it is stretched by a half, which gives the same reference.  The
!! water moved up through interface 2 is w = -d damp: where it is positive, layer 1 gains it from below, with
!! eb = w and an inflow of w, and layer 2 loses it; where it is negative, layer 2 gains -w from above, with
!! ea = -w and an inflow of -w, and layer 1 loses it.  The cell with i = 3 and j = 2 is land, so it is not in the
!! sponge and is not changed, nor are the columns with i = 1.
subroutine test_varied_columns(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(shared_grid_copy) :: grid_copy ! The saved grid, whose mask is changed here
  type(thermo_var_ptrs) :: tv
  real :: damp(4,3)  ! The damping of each column, by local position [nondim]
  real :: d_m(4,3)   ! The height of the reference of interface 2 above the model's interface [m]
  real :: w_m        ! The water moved up through interface 2 [m]
  real :: stretch    ! The factor by which the reference profile is deeper than the model column [nondim]
  integer :: i, j, k ! Loop indices
  integer :: il, jl  ! The positions of a column relative to the first column of the computational domain

  call test_fixture_init(fx, "sponge_varied", [character(len=60) :: 'SPONGE = True'])
  call check(error, (fx%G%iec - fx%G%isc + 1 == 4) .and. (fx%G%jec - fx%G%jsc + 1 == 3), &
             more="the computational domain has 4 by 3 columns, as the test assumes")
  if (allocated(error)) then
    call test_fixture_end(fx) ; return
  endif
  call setup_state(fx, st, [0.0, -100.0, -200.0, -300.0, -400.0, -500.0], .false.)
  st%Ir(:,:) = 0.0
  do jl=1,3 ; do il=1,4
    damp(il,jl) = 0.0 ; d_m(il,jl) = 0.0
    if (il >= 2) damp(il,jl) = 0.2*real(il) + 0.1*real(jl)
  enddo ; enddo
  do jl=1,3
    d_m(2,jl) = -20.0 + 2.0*real(jl-1) ; d_m(3,jl) = 20.0 + 2.0*real(jl-1) ; d_m(4,jl) = 30.0 + 2.0*real(jl-1)
  enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    il = i - fx%G%isc + 1 ; jl = j - fx%G%jsc + 1
    st%Ir(i,j) = (damp(il,jl) / dt_s) * fx%US%T_to_s
    stretch = 1.0 ; if (jl == 3) stretch = 2.0
    do K=1,6 ; st%eta_ref(i,j,K) = stretch * (-100.0*real(K-1)) * fx%US%m_to_Z ; enddo
    st%eta_ref(i,j,2) = stretch * (-100.0 + d_m(il,jl)) * fx%US%m_to_Z
    do k=1,5
      st%ref1(i,j,k) = (3.0*real(k) + 1.0) + (10.0*real(il) + 100.0*real(jl))
      st%ref2(i,j,k) = -real(k) + (10.0*real(il) + 100.0*real(jl))
    enddo
  enddo ; enddo
  call save_shared_grid(fx, grid_copy)
  fx%G%mask2dT(fx%G%isc+2, fx%G%jsc+1) = 0.0
  call initialize_sponge(st%Ir, st%eta_ref, fx%G, fx%PF, st%CS, fx%GV)
  call set_up_sponge_field(st%ref1, st%f1, fx%G, fx%GV, 5, st%CS)
  call set_up_sponge_field(st%ref2, st%f2, fx%G, fx%GV, 5, st%CS)
  call check(error, st%CS%num_col, 8, more="the nine columns with a rate, less the land cell, are in the sponge")
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%iec
    il = i - fx%G%isc + 1 ; jl = j - fx%G%jsc + 1
    if ((il == 3) .and. (jl == 2)) cycle
    w_m = -d_m(il,jl) * damp(il,jl)
    if (w_m > 0.0) then
      call check_column(error, fx, st, i, j, [100.0 + w_m, 100.0 - w_m, 100.0, 100.0, 100.0], &
                        [0.0, 0.0, 0.0, 0.0, 0.0], [w_m, 0.0, 0.0, 0.0, 0.0], [w_m, 0.0, 0.0, 0.0, 0.0], &
                        "column "//digit(il)//","//digit(jl), damp=damp(il,jl), ref_off=10.0*real(il) + 100.0*real(jl))
    else
      call check_column(error, fx, st, i, j, [100.0 + w_m, 100.0 - w_m, 100.0, 100.0, 100.0], &
                        [0.0, -w_m, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 0.0, 0.0], [0.0, -w_m, 0.0, 0.0, 0.0], &
                        "column "//digit(il)//","//digit(jl), damp=damp(il,jl), ref_off=10.0*real(il) + 100.0*real(jl))
    endif
  enddo ; enddo
  call check_outside(error, fx, st, "varied columns")
  call restore_shared_grid(fx, grid_copy)
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_varied_columns

!> Check that the reference profile is stretched so that its bottom is at the bottom of the model column: a
!! reference that has interfaces at twice the depth of the model's has the same interfaces after stretching, so
!! the layers do not change, and the tracers relax in place
subroutine test_stretched_reference(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  integer :: i ! Loop index
  integer :: j ! Loop index

  call test_fixture_init(fx, "sponge_stretch", [character(len=60) :: 'SPONGE = True'])
  call setup_state(fx, st, [0.0, -200.0, -400.0, -600.0, -800.0, -1000.0], .true.)
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    call check_column(error, fx, st, i, j, [100.0, 100.0, 100.0, 100.0, 100.0], [0.0, 0.0, 0.0, 0.0, 0.0], &
                      [0.0, 0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 0.0, 0.0], "stretched")
  enddo ; enddo
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_stretched_reference

!> Check that no layer is made thinner than the minimum thickness.  With damp = 0.5 and a reference for interface
!! 5 that is 80 m below the model's, the damping would move 160 m of water out of layer 5, which is only
!! 100 m thick, so w is limited to the thickness above the minimum thickness, the layer is left with the minimum
!! thickness, and layer 4 receives the rest.
subroutine test_angstrom_limit(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real :: mH ! The conversion from m to H [H m-1]
  integer :: i ! Loop index
  integer :: j ! Loop index

  call test_fixture_init(fx, "sponge_angstrom", [character(len=60) :: 'SPONGE = True'])
  call setup_state(fx, st, [0.0, -100.0, -200.0, -300.0, -480.0, -500.0], .true.)
  st%Ir(:,:) = 4.0 * st%Ir(:,:)   ! Reinitialize with a damping of 2
  call sponge_end(st%CS)
  call initialize_sponge(st%Ir, st%eta_ref, fx%G, fx%PF, st%CS, fx%GV)
  call set_up_sponge_field(st%ref1, st%f1, fx%G, fx%GV, 5, st%CS)
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  mH = fx%US%m_to_Z * fx%GV%Z_to_H
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    call check_real(error, st%h(i,j,5), fx%GV%Angstrom_H, thr=1.0e-12*mH, more="layer 5 is left with Angstrom")
    call check_real(error, st%h(i,j,4), 200.0*mH - fx%GV%Angstrom_H, thr=1.0e-12*100.0*mH, &
                    more="layer 4 receives the water that left layer 5")
    call check_real(error, st%eb(i,j,4), 100.0*mH - fx%GV%Angstrom_H, thr=1.0e-12*100.0*mH, &
                    more="layer 4 has entrained that water from below")
    call check_real(error, sum(st%h(i,j,:)), 500.0*mH, thr=1.0e-12*500.0*mH, more="the column is conserved")
  enddo ; enddo
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_angstrom_limit

!> Check that the interface heights are found from the specific volume when the model is not Boussinesq.  With a
!! specific volume that is twice the inverse of the reference density, a layer that is 100 H thick extends 200 m
!! and a conversion from the interface displacement to a thickness that is half as big, so that the results are
!! those of a reference profile with interface displacements that are twice as large.
subroutine test_specific_volume(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  logical :: bous ! The saved Boussinesq flag
  integer :: i ! Loop index
  integer :: j ! Loop index

  call test_fixture_init(fx, "sponge_spv", [character(len=60) :: 'SPONGE = True'])
  bous = fx%GV%Boussinesq
  fx%GV%Boussinesq = .false.
  allocate(tv%SpV_avg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=2.0/fx%GV%Rho0)
  call setup_state(fx, st, [0.0, -240.0, -400.0, -600.0, -840.0, -1000.0], .true.)
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  fx%GV%Boussinesq = bous
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    call check_column(error, fx, st, i, j, [110.0, 90.0, 100.0, 110.0, 90.0], [0.0, 0.0, 0.0, 0.0, 0.0], &
                      [10.0, 0.0, 0.0, 10.0, 0.0], [10.0, 0.0, 0.0, 10.0, 0.0], "specific volume")
  enddo ; enddo
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_specific_volume

!> Check the interface heights and the conversion of their displacements to thicknesses with a specific volume that
!! differs between layers, of 2, 3, 1, 5 and 3 times the inverse of the reference density, in a model that is not
!! Boussinesq.  The layers, each 100 H thick, then extend 200, 300, 100, 500 and 300 m, with interfaces at 0, -200,
!! -500, -600, -1100 and -1400 m.  The references are at 16, -250, -500, -540, -1100 and -1400 m, so the surface is
!! damped too.  The displacement of interface K is converted to a thickness with twice the inverse of the sum of
!! the specific volumes of the layers on either side of it, in units of the inverse reference density, which is
!! 2/5 for interface 2 and 1/3 for interface 4, and that of the surface with the inverse of the specific volume of
!! layer 1, 1/2.  With damp = 0.5, from the bottom up: interface 4 is 60 m below its reference, so
!! w = -30 m * 1/3 = -10 m and layer 4 gains 10 m from above (ea = 10 m) and becomes 110 m thick; layer 3 gives that
!! water and becomes 90 m thick; interface 2 is 50 m above its reference, so w = 25 m * 2/5 = 10 m moves up out of
!! layer 2, which becomes 90 m thick, into layer 1 (eb = 10 m); and the surface is 16 m below its reference, so
!! w = -8 m * 1/2 = -4 m, layer 1 has ea = 4 m and becomes 114 m thick, with an inflow of 14 m.  Using the specific
!! volume of one of the layers alone, or of another pair of layers, for interface 2 or 4, or a factor of 1 for the
!! surface, changes these.
subroutine test_specific_volume_varied(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real :: spv(5) ! The specific volume of each layer as a multiple of the inverse of the reference density [nondim]
  logical :: bous ! The saved Boussinesq flag
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index

  call test_fixture_init(fx, "sponge_spv_varied", [character(len=60) :: 'SPONGE = True'])
  bous = fx%GV%Boussinesq
  fx%GV%Boussinesq = .false.
  spv(:) = [2.0, 3.0, 1.0, 5.0, 3.0]
  allocate(tv%SpV_avg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5))
  do k=1,5 ; tv%SpV_avg(:,:,k) = spv(k) / fx%GV%Rho0 ; enddo
  call setup_state(fx, st, [16.0, -250.0, -500.0, -540.0, -1100.0, -1400.0], .true.)
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  fx%GV%Boussinesq = bous
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    call check_column(error, fx, st, i, j, [114.0, 90.0, 90.0, 110.0, 100.0], [4.0, 0.0, 0.0, 10.0, 0.0], &
                      [10.0, 0.0, 0.0, 0.0, 0.0], [14.0, 0.0, 0.0, 10.0, 0.0], "varied specific volume")
  enddo ; enddo
  call check_outside(error, fx, st, "varied specific volume")
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_specific_volume_varied

!> Check the sponge with a bulk mixed layer of two layers and a buffer layer, with the interfaces at their
!! reference heights and a reference density of the mixed layer that is higher than its value.  The mixed layer
!! density relaxes to (R + damp Rref) / (1 + damp).  The layers below the buffer layer are denser than the mixed
!! layer, so they relax like the layers of the other tests.  The sponge moves no water, so the three layers at the
!! top should also be damped once toward their own reference values, as (x + damp R) / (1 + damp), which keeps a
!! column at its reference profile unchanged.  apply_sponge damps them a second time, toward the reference value of
!! the second layer (#223).
subroutine test_bulk_mixed_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  integer :: nkml_save ! The saved number of mixed layers
  integer :: nkrho_save ! The saved number of layers with varying density
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index
  integer :: nbad ! The number of mismatches in the interior layers
  integer :: nbad_ml ! The number of mismatches in the mixed and buffer layers
  real :: expect ! The expected value [various]

  call test_fixture_init(fx, "sponge_bulk", [character(len=60) :: 'SPONGE = True'])
  nkml_save = fx%GV%nkml ; nkrho_save = fx%GV%nk_rho_varies
  fx%GV%nkml = 2 ; fx%GV%nk_rho_varies = 3
  call setup_state(fx, st, [0.0, -100.0, -200.0, -300.0, -400.0, -500.0], .true.)
  allocate(st%Rcv_ml(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.5*fx%GV%Rho0)
  allocate(st%Rcv_ref(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1.5*fx%GV%Rho0)
  call set_up_sponge_ML_density(st%Rcv_ref, fx%G, st%CS)
  call check(error, st%CS%bulkmixedlayer, more="the mixed layer density sets up a bulk mixed layer")
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS, Rcv_ml=st%Rcv_ml)
  fx%GV%nkml = nkml_save ; fx%GV%nk_rho_varies = nkrho_save

  nbad = 0 ; nbad_ml = 0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    call check_real(error, st%Rcv_ml(i,j)/fx%GV%Rho0, (0.5 + 0.5*1.5)/1.5, thr=tol, &
                    more="the mixed layer density relaxes to its reference")
    do k=1,5
      expect = (10.0*real(k) + 0.5*(3.0*real(k) + 1.0)) / 1.5
      if (abs(st%f1(i,j,k) - expect) > tol*abs(expect)) then
        if (k <= 3) then ; nbad_ml = nbad_ml + 1 ; else ; nbad = nbad + 1 ; endif
      endif
      if (st%h(i,j,k) /= 100.0*fx%US%m_to_Z*fx%GV%Z_to_H) nbad = nbad + 1
    enddo
  enddo ; enddo
  call check(error, nbad, 0, more="tracers in the interior layers relax toward their reference")
  call check(error, nbad_ml, 0, more="tracers in the mixed and buffer layers relax once toward their reference "// &
             "(#223)")
  call check_real(error, st%Rcv_ml(fx%G%isc, fx%G%jsc), 0.5*fx%GV%Rho0, thr=0.0, more="density outside the sponge")
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_bulk_mixed_layer

!> Set up a sponge with a bulk mixed layer of two layers and a buffer layer, with interfaces at depths ref_m and the
!! mixed layer density and its reference at factors rcv0 and rcv_ref times the reference density, and apply it
subroutine apply_bulk(fx, st, ref_m, rcv0, rcv_ref)
  type(test_fixture_type), intent(inout) :: fx      !< The model setup
  type(sponge_state),      intent(inout) :: st      !< The state to set up and damp
  real,                    intent(in)    :: ref_m(6) !< The depths of the reference interfaces, positive up [m]
  real,                    intent(in)    :: rcv0    !< The mixed layer density as a multiple of Rho0 [nondim]
  real,                    intent(in)    :: rcv_ref !< The reference mixed layer density as a multiple of Rho0 [nondim]
  type(thermo_var_ptrs) :: tv
  integer :: nkml_save ! The saved number of mixed layers
  integer :: nkrho_save ! The saved number of layers with varying density

  nkml_save = fx%GV%nkml ; nkrho_save = fx%GV%nk_rho_varies
  fx%GV%nkml = 2 ; fx%GV%nk_rho_varies = 3
  call setup_state(fx, st, ref_m, .true.)
  allocate(st%Rcv_ml(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=rcv0*fx%GV%Rho0)
  allocate(st%Rcv_ref(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=rcv_ref*fx%GV%Rho0)
  call set_up_sponge_ML_density(st%Rcv_ref, fx%G, st%CS)
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS, Rcv_ml=st%Rcv_ml)
  fx%GV%nkml = nkml_save ; fx%GV%nk_rho_varies = nkrho_save
end subroutine apply_bulk

!> Check the layers below the buffer layer that are lighter than the mixed layer.  The mixed layer density is twice
!! the density of the layers, so that layers 4 and 5 are removed: layer 5 loses all but the minimum thickness, layer
!! 4 loses its thickness and that received from layer 5, and the water goes to the mixed layer, layer 2, which is
!! 2 (100 - Angstrom) thicker.  Layer 5 has no entrainment from below and layer 4 has entrainment of 100 - Angstrom,
!! and the water passes up through layers 3 and 2 with eb = 2 (100 - Angstrom).  The tracers of the light layers 4
!! and 5 are relaxed toward their references as at rest, (x + damp R) / (1 + damp), with no inflow.  Those of the
!! mixed and buffer layers are not checked here, as they are restored twice (#223).
subroutine test_bulk_light_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st

  call test_fixture_init(fx, "sponge_bulk_light", [character(len=60) :: 'SPONGE = True'])
  call apply_bulk(fx, st, [0.0, -100.0, -200.0, -300.0, -400.0, -500.0], 2.0, 2.0)
  call check_bulk_removed(error, fx, st, "light layers")
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_bulk_light_layers

!> Check that the layers below the buffer layer are compared with the restored mixed layer density.  The mixed layer
!! density starts at half the reference density, below the densities of all of the layers, and is restored toward
!! three times the reference density, to (0.5 + 0.5*3) / 1.5 = 4/3 times the reference density, which is above
!! the densities of layers 4 and 5.  These are then removed into the mixed layer as in test_bulk_light_layers, while
!! comparing the density before it is restored would leave them in place.
subroutine test_bulk_restored_density(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  integer :: i ! Loop index
  integer :: j ! Loop index

  call test_fixture_init(fx, "sponge_bulk_restored", [character(len=60) :: 'SPONGE = True'])
  call check(error, (fx%GV%Rlay(4) < 1.3*fx%GV%Rho0) .and. (fx%GV%Rlay(5) < 1.3*fx%GV%Rho0) .and. &
             (fx%GV%Rlay(4) > 0.5*fx%GV%Rho0), &
             more="the layer densities are between the initial and the restored mixed layer densities")
  call apply_bulk(fx, st, [0.0, -100.0, -200.0, -300.0, -400.0, -500.0], 0.5, 3.0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    call check_real(error, st%Rcv_ml(i,j)/fx%GV%Rho0, 2.0/1.5, thr=tol, &
                    more="the mixed layer density relaxes to its reference")
  enddo ; enddo
  call check_bulk_removed(error, fx, st, "restored density")
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_bulk_restored_density

!> Check the columns of a sponge with a bulk mixed layer, at rest, in which layers 4 and 5 are lighter than the
!! restored mixed layer and are removed into it, as described for test_bulk_light_layers.
subroutine check_bulk_removed(error, fx, st, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type), intent(in) :: fx    !< The model setup
  type(sponge_state),      intent(in) :: st    !< The damped state
  character(len=*),        intent(in) :: label !< A description of the case
  real :: mH ! The conversion from m to H [H m-1]
  real :: ang ! The minimum thickness [H ~> m or kg m-2]
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index

  mH = fx%US%m_to_Z * fx%GV%Z_to_H ; ang = fx%GV%Angstrom_H
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    call check_real(error, st%h(i,j,5), ang, thr=1.0e-12*mH, more=label//": layer 5 is left with the minimum thickness")
    call check_real(error, st%h(i,j,4), ang, thr=1.0e-12*mH, more=label//": layer 4 is left with the minimum thickness")
    call check_real(error, st%h(i,j,3), 100.0*mH, thr=1.0e-12*100.0*mH, more=label//": layer 3 is not changed")
    call check_real(error, st%h(i,j,2), 300.0*mH - 2.0*ang, thr=1.0e-12*300.0*mH, &
                    more=label//": the mixed layer receives the water of layers 4 and 5")
    call check_real(error, st%h(i,j,1), 100.0*mH, thr=1.0e-12*100.0*mH, more=label//": layer 1 is not changed")
    call check_real(error, sum(st%h(i,j,:)), 500.0*mH, thr=1.0e-12*500.0*mH, more=label//": the column is conserved")
    call check_real(error, st%eb(i,j,5), 0.0, thr=0.0, more=label//": layer 5 entrains nothing from below")
    call check_real(error, st%eb(i,j,4), 100.0*mH - ang, thr=1.0e-12*100.0*mH, &
                    more=label//": layer 4 entrains from below")
    do k=2,3
      call check_real(error, st%eb(i,j,k), 200.0*mH - 2.0*ang, thr=1.0e-12*200.0*mH, &
                      more=label//": the water passes up through layer "//digit(k))
    enddo
    call check_real(error, st%eb(i,j,1), 0.0, thr=0.0, more=label//": layer 1 entrains nothing from below")
    call check_real(error, maxval(abs(st%ea(i,j,:))), 0.0, thr=0.0, more=label//": no layer entrains from above")
    do k=4,5
      call check_tracers(error, st, i, j, k, 0.0, label, 0.5, 0.0)
    enddo
  enddo ; enddo
end subroutine check_bulk_removed

!> Check a column in which the interface above layer 4 is 280 m below its reference, with the mixed layer lighter
!! than the layers below it, so that the interface rises.  With damp = 0.5, w = -140 m through it, so layer 4
!! thickens by 140 m with ea = 140 m and an inflow of 140 m.  The water comes from the layers above it in turn:
!! the buffer layer, layer 3, gives all but the minimum thickness, 100 m - Angstrom, and takes the remaining
!! 40 m + Angstrom from layer 2 (so its ea is 40 m + Angstrom), which becomes 60 m - Angstrom thick.  Layer 1 and
!! layer 5 are not changed, and layer 5 relaxes at rest.  The tracers of the mixed and buffer layers are not
!! checked here, as they are restored twice (#223).
subroutine test_bulk_rising(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  real :: mH ! The conversion from m to H [H m-1]
  real :: ang ! The minimum thickness [H ~> m or kg m-2]
  integer :: i ! Loop index
  integer :: j ! Loop index

  call test_fixture_init(fx, "sponge_bulk_rising", [character(len=60) :: 'SPONGE = True'])
  call apply_bulk(fx, st, [0.0, -5.0, -10.0, -20.0, -400.0, -500.0], 0.5, 0.5)
  mH = fx%US%m_to_Z * fx%GV%Z_to_H ; ang = fx%GV%Angstrom_H
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    call check_real(error, st%h(i,j,5), 100.0*mH, thr=1.0e-12*100.0*mH, more="layer 5 is not changed")
    call check_real(error, st%h(i,j,4), 240.0*mH, thr=1.0e-12*100.0*mH, more="layer 4 thickens by w")
    call check_real(error, st%h(i,j,3), ang, thr=1.0e-12*mH, more="layer 3 gives all of its water to layer 4")
    call check_real(error, st%h(i,j,2), 60.0*mH - ang, thr=1.0e-12*100.0*mH, &
                    more="layer 2 gives the rest of the water")
    call check_real(error, st%h(i,j,1), 100.0*mH, thr=1.0e-12*100.0*mH, more="layer 1 is not changed")
    call check_real(error, sum(st%h(i,j,:)), 500.0*mH, thr=1.0e-12*500.0*mH, more="the column is conserved")
    call check_real(error, st%ea(i,j,4), 140.0*mH, thr=1.0e-12*100.0*mH, more="layer 4 entrains from above")
    call check_real(error, st%ea(i,j,3), 40.0*mH + ang, thr=1.0e-12*100.0*mH, more="layer 3 entrains from above")
    call check_real(error, st%ea(i,j,1) + st%ea(i,j,2) + st%ea(i,j,5), 0.0, thr=0.0, &
                    more="no other layer entrains from above")
    call check_real(error, maxval(abs(st%eb(i,j,:))), 0.0, thr=0.0, more="no layer entrains from below")
    call check_tracers(error, st, i, j, 4, 140.0, "rising", 0.5, 0.0)
    call check_tracers(error, st, i, j, 5, 0.0, "rising", 0.5, 0.0)
  enddo ; enddo
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_bulk_rising

!> Check a column in which the interface above layer 4 is 20 m above its reference, with the mixed layer lighter
!! than the layers below it.  With damp = 0.5, w = 10 m of water moves up out of layer 4 (which becomes 90 m thick)
!! and through the buffer layer 3 into the mixed layer, layer 2, which becomes 110 m thick, and layers 2 and 3 have
!! an entrainment from below of 10 m.  The water enters layer 2 at its reference value R, so the anomaly x - R of
!! its tracers from R is diluted by h / (h + w) = 100 / 110 relative to that of the same column with the interfaces
!! at rest.  The damping of the tracers of the mixed layer in apply_sponge, before and after the mixing, moves both
!! anomalies by the same factors.  apply_sponge adds w to the thickness before it mixes, counting w twice, so it
!! dilutes the anomaly by (h + w) / (h + 2 w) = 110 / 120 instead (#222).
subroutine test_bulk_into_mixed_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st, rest
  real :: mH ! The conversion from m to H [H m-1]
  real :: ratio(2) ! The ratio of the tracer anomalies of layer 2 with and without the rising water [nondim]
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index

  call test_fixture_init(fx, "sponge_bulk_rest", [character(len=60) :: 'SPONGE = True'])
  call apply_bulk(fx, rest, [0.0, -100.0, -200.0, -300.0, -400.0, -500.0], 0.5, 0.5)
  call sponge_end(rest%CS)
  call test_fixture_end(fx)
  call test_fixture_init(fx, "sponge_bulk_into_ml", [character(len=60) :: 'SPONGE = True'])
  call apply_bulk(fx, st, [0.0, -100.0, -200.0, -320.0, -400.0, -500.0], 0.5, 0.5)
  mH = fx%US%m_to_Z * fx%GV%Z_to_H
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    call check_real(error, st%h(i,j,4), 90.0*mH, thr=1.0e-12*100.0*mH, more="layer 4 loses w")
    call check_real(error, st%h(i,j,2), 110.0*mH, thr=1.0e-12*100.0*mH, more="the mixed layer gains w")
    call check_real(error, st%h(i,j,3), 100.0*mH, thr=1.0e-12*100.0*mH, more="the buffer layer is not changed")
    call check_real(error, sum(st%h(i,j,:)), 500.0*mH, thr=1.0e-12*500.0*mH, more="the column is conserved")
    do k=2,3
      call check_real(error, st%eb(i,j,k), 10.0*mH, thr=1.0e-12*100.0*mH, &
                      more="the water passes up through layer "//digit(k))
    enddo
    call check_real(error, maxval(st%ea(i,j,:)), 0.0, thr=0.0, more="no layer entrains from above")
    ! The reference values of layer 2 are 7 for the first tracer and -2 for the second.
    ratio(1) = (st%f1(i,j,2) - 7.0) / (rest%f1(i,j,2) - 7.0)
    ratio(2) = (st%f2(i,j,2) + 2.0) / (rest%f2(i,j,2) + 2.0)
    call check_real_array(error, ratio, [100.0/110.0, 100.0/110.0], thr=1.0e-12, &
                          more="the water entering the mixed layer at the reference value dilutes the tracer "// &
                          "anomaly by h / (h + w) (#222)")
  enddo ; enddo
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_bulk_into_mixed_layer

!> Check that initializing a sponge that exists leaves it as it was
subroutine test_reinit(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st

  call test_fixture_init(fx, "sponge_reinit", [character(len=60) :: 'SPONGE = True'])
  call setup_state(fx, st, [0.0, -100.0, -200.0, -300.0, -400.0, -500.0], .true.)
  st%Ir(:,:) = 0.0
  call initialize_sponge(st%Ir, st%eta_ref, fx%G, fx%PF, st%CS, fx%GV)
  call check(error, st%CS%num_col, 6, more="a second initialization warns and does not change the sponge")
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_reinit

!> Set up a zonal-mean sponge with the reference interface depths eta_ref_m of the model (after the dilation of the
!! column that makes its depth the same as that of the full ocean, 1000 m), tracer references that vary with the
!! layer and the row, and no sponge columns.  All rows are damped with damp = 0.5, unless varied_rates is true, in
!! which case row j of the computational domain (counted from 1) is damped with damp = 0.5 j.
subroutine setup_i_mean(fx, st, eta_ref_m, varied_rates)
  type(test_fixture_type), intent(in)    :: fx           !< The model setup
  type(sponge_state),      intent(inout) :: st           !< The state to set up
  real,                    intent(in)    :: eta_ref_m(6) !< The zonal-mean reference interface heights [m]
  logical,       optional, intent(in)    :: varied_rates !< If true, the restoring rate increases with the row
  real, allocatable :: Ir_im(:) ! The zonal-mean restoring rate [T-1 ~> s-1]
  real, allocatable :: eta_im(:,:) ! The zonal-mean reference interface heights [Z ~> m]
  real, allocatable :: ref_im(:,:) ! The zonal-mean reference tracer [conc]
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index

  allocate(st%Ir(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(st%eta_ref(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6), source=0.0)
  allocate(st%h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=100.0*fx%US%m_to_Z*fx%GV%Z_to_H)
  allocate(st%ea(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  allocate(st%eb(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  allocate(st%f1(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  allocate(Ir_im(fx%G%jsd:fx%G%jed), source=rate_s*fx%US%T_to_s)
  if (present(varied_rates)) then ; if (varied_rates) then
    do j=fx%G%jsd,fx%G%jed ; Ir_im(j) = real(j - fx%G%jsc + 1) * rate_s*fx%US%T_to_s ; enddo
  endif ; endif
  allocate(eta_im(fx%G%jsd:fx%G%jed, 6), source=0.0)
  allocate(ref_im(fx%G%jsd:fx%G%jed, 5), source=0.0)
  do k=1,6 ; eta_im(:,k) = eta_ref_m(k) * fx%US%m_to_Z ; enddo
  do k=1,5 ; do j=fx%G%jsd,fx%G%jed
    ref_im(j,k) = 5.0*real(k) + real(j - fx%G%jsc)
  enddo ; enddo
  do k=1,5 ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    ! The tracer varies along the row with a mean of 3 more than the reference.
    st%f1(i,j,k) = ref_im(j,k) + 2.0*real(i - fx%G%isc)
  enddo ; enddo ; enddo
  allocate(st%ref1(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
  call initialize_sponge(st%Ir, st%eta_ref, fx%G, fx%PF, st%CS, fx%GV, Iresttime_i_mean=Ir_im, &
                         int_height_i_mean=eta_im)
  call set_up_sponge_field(st%ref1, st%f1, fx%G, fx%GV, 5, st%CS, sp_val_i_mean=ref_im)
end subroutine setup_i_mean

!> The damping of row j in setup_i_mean with varied rates [nondim]
real function row_damp(fx, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: j  !< The local index of the row

  row_damp = 0.5 * real(j - fx%G%jsc + 1)
end function row_damp

!> Check a sponge of the zonal means of the tracers.  With the interfaces at their reference heights there is no
!! entrainment, and the tracer is relaxed so that its mean along each row moves toward the reference value
!! by damp / (1 + damp): x_new = x - damp / (1 + damp) * (mean(x) - R), which here is a third of the offset of 3.
subroutine test_i_mean_tracers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real :: expect ! The expected value [various]
  real, allocatable :: rcv_im(:) ! The zonal-mean reference mixed layer density [R ~> kg m-3]
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index
  integer :: nbad ! The number of mismatches

  call test_fixture_init(fx, "sponge_imean_tr", [character(len=60) :: 'SPONGE = True'])
  call setup_i_mean(fx, st, [0.0, -200.0, -400.0, -600.0, -800.0, -1000.0])
  call check(error, st%CS%do_i_mean_sponge, more="the zonal-mean sponge is on when its arguments are present")
  call check(error, st%CS%num_col, 0, more="no sponge columns")
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  nbad = 0
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    ! The old tracer is R + 2 (i - 1), with a mean offset from R of 3, so the new offset is 2 (i-1) - 1.
    expect = 5.0*real(k) + real(j - fx%G%jsc) + 2.0*real(i - fx%G%isc) - (0.5/1.5)*3.0
    if (abs(st%f1(i,j,k) - expect) > tol*abs(expect)) nbad = nbad + 1
  enddo ; enddo ; enddo
  call check(error, nbad, 0, more="the zonal mean of the tracer relaxes toward the reference")
  call check_real(error, maxval(abs(st%ea)) + maxval(abs(st%eb)), 0.0, thr=1.0e-12*100.0, &
                  more="no entrainment when the zonal-mean interfaces are at their reference")
  ! The mixed layer density can have a zonal-mean reference too.
  allocate(st%Rcv_ref(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1.0)
  allocate(rcv_im(fx%G%jsd:fx%G%jed), source=2.0)
  call set_up_sponge_ML_density(st%Rcv_ref, fx%G, st%CS, sp_val_i_mean=rcv_im)
  call check(error, associated(st%CS%Rcv_ml_ref_im), more="the zonal-mean mixed layer density is stored")
  call check_real(error, st%CS%Rcv_ml_ref_im(fx%G%jsc), 2.0, thr=0.0, more="its value")
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_i_mean_tracers

!> Check that the zonal means of the tracers are weighted by the layer thicknesses, and that each row has its own
!! rate.  The layers of the columns with i = 1 to 4 along each row are 50, 100, 150 and 200 m thick, so that after
!! the dilation of each column to the full depth of 1000 m the interfaces are at 0, -200, ... -1000 m in all of
!! them, as are their references, and nothing moves.  The tracer is R + 2 (i - 1), whose offset from R has a
!! thickness-weighted mean of (0.5*0 + 1*2 + 1.5*4 + 2*6) / 5 = 4 (and an unweighted mean of 3), and row j is damped
!! with damp = 0.5 j, so x_new = x - damp / (1 + damp) * 4.
subroutine test_i_mean_weighted(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real :: mH ! The conversion from m to H [H m-1]
  real :: damp ! The damping of a row [nondim]
  real :: expect ! The expected tracer [conc]
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index
  integer :: nbad ! The number of mismatches of the tracer
  integer :: nbad_h ! The number of mismatches of the thicknesses

  call test_fixture_init(fx, "sponge_imean_wt", [character(len=60) :: 'SPONGE = True'])
  call setup_i_mean(fx, st, [0.0, -200.0, -400.0, -600.0, -800.0, -1000.0], varied_rates=.true.)
  mH = fx%US%m_to_Z * fx%GV%Z_to_H
  do k=1,5 ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%h(i,j,k) = 50.0*real(i - fx%G%isc + 1) * mH
  enddo ; enddo ; enddo
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  nbad = 0 ; nbad_h = 0
  do k=1,5 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    damp = row_damp(fx, j)
    expect = 5.0*real(k) + real(j - fx%G%jsc) + 2.0*real(i - fx%G%isc) - (damp/(1.0 + damp))*4.0
    if (abs(st%f1(i,j,k) - expect) > tol*abs(expect)) nbad = nbad + 1
    if (abs(st%h(i,j,k) - 50.0*real(i - fx%G%isc + 1)*mH) > tol*100.0*mH) nbad_h = nbad_h + 1
  enddo ; enddo ; enddo
  call check(error, nbad, 0, more="the thickness-weighted zonal mean of the tracer relaxes at the rate of its row")
  call check(error, nbad_h, 0, more="the layers do not change when the dilated interfaces are at their reference")
  call check_real(error, maxval(abs(st%ea)) + maxval(abs(st%eb)), 0.0, thr=tol*100.0*mH, &
                  more="no entrainment when the dilated interfaces are at their reference")
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_i_mean_weighted

!> Check a sponge of the zonal means of the interface heights, with the second interface of the dilated column 20 m
!! below its reference, so that the interface moves up: w = damp / (1 + damp) * (-20 m) = -20/3 m (the water
!! moves down), so layer 1 thins and layer 2 thickens by that much, with ea = 20/3 m for layer 2, and the tracers
!! that are at their zonal-mean reference stay there.
subroutine test_i_mean_interfaces_up(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call i_mean_interfaces(error, -180.0, 1.0, "moving up")
end subroutine test_i_mean_interfaces_up

!> Check a sponge of the zonal means of the interface heights, with the second interface of the dilated column 20 m
!! above its reference, so that the interface moves down: w = +20/3 m (the water moves up) through the interface,
!! so layer 1 thickens and layer 2 thins by that much, with eb = 20/3 m for layer 1.
subroutine test_i_mean_interfaces_down(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call i_mean_interfaces(error, -220.0, 1.0, "moving down")
end subroutine test_i_mean_interfaces_down

!> Check the zonal-mean sponge with a specific volume that is twice the inverse of the reference density in a model
!! that is not Boussinesq.  The column is stretched to the same interface heights as in the Boussinesq case,
!! and the displacement of the interface is converted to a thickness with a factor that is a half as big.
subroutine test_i_mean_specific_volume(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call i_mean_interfaces(error, -180.0, 0.5, "specific volume, moving up", spv_factor=2.0)
  call i_mean_interfaces(error, -220.0, 0.5, "specific volume, moving down", spv_factor=2.0)
end subroutine test_i_mean_specific_volume

!> Apply a zonal-mean sponge to interfaces in which the second interface is at -200 m and its reference is at
!! eta2_ref_m, and check the changes of the layers, which are those of an interface motion
!! w = damp / (1 + damp) * (-200 m - eta2_ref_m) times w_scale in H.
subroutine i_mean_interfaces(error, eta2_ref_m, w_scale, label, spv_factor)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real,             intent(in) :: eta2_ref_m !< The reference depth of the second interface [m]
  real,             intent(in) :: w_scale    !< The factor that converts the displacement of the interface in m
                                             !! to the water moved through it in H [nondim]
  character(len=*), intent(in) :: label      !< A description of the case
  real, optional,   intent(in) :: spv_factor !< If present, the model is not Boussinesq and the specific volume is
                                             !! this multiple of the inverse of the reference density [nondim]
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real :: mH, w_m, ref_k  ! A conversion from m to H [H m-1], the water moved through the interface [m]
                          ! and the reference tracer value [conc]
  logical :: bous ! The saved Boussinesq flag
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index

  call test_fixture_init(fx, "sponge_imean_eta", [character(len=60) :: 'SPONGE = True'])
  bous = fx%GV%Boussinesq
  if (present(spv_factor)) then
    fx%GV%Boussinesq = .false.
    allocate(tv%SpV_avg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=spv_factor/fx%GV%Rho0)
  endif
  call setup_i_mean(fx, st, [0.0, eta2_ref_m, -400.0, -600.0, -800.0, -1000.0])
  ! Put the tracer at its reference value so that the tracer relaxation has nothing to damp.
  do k=1,5 ; do j=fx%G%jsd,fx%G%jed
    st%f1(:,j,k) = 5.0*real(k) + real(j - fx%G%jsc)
  enddo ; enddo
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  fx%GV%Boussinesq = bous
  mH = fx%US%m_to_Z * fx%GV%Z_to_H
  ! The water moved through interface 2, positive upward: w = damp/(1+damp) times the displacement e - e_ref.
  w_m = (0.5/1.5) * (-200.0 - eta2_ref_m) * w_scale
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, st%h(i,j,1), (100.0 + w_m)*mH, thr=tol*100.0*mH, more=label//": layer 1 changes by w")
    call check_real(error, st%h(i,j,2), (100.0 - w_m)*mH, thr=tol*100.0*mH, more=label//": layer 2 changes by -w")
    call check_real(error, st%h(i,j,3), 100.0*mH, thr=tol*100.0*mH, more=label//": layer 3 is not changed")
    call check_real(error, st%ea(i,j,2), max(-w_m, 0.0)*mH, thr=tol*100.0*mH, more=label//": ea of layer 2")
    call check_real(error, st%eb(i,j,1), max(w_m, 0.0)*mH, thr=tol*100.0*mH, more=label//": eb of layer 1")
    call check_real(error, sum(st%h(i,j,:)), 500.0*mH, thr=tol*500.0*mH, &
                    more=label//": the column thickness is conserved")
    do k=1,5
      ref_k = 5.0*real(k) + real(j - fx%G%jsc)
      call check_real(error, st%f1(i,j,k), ref_k, thr=tol*abs(ref_k), more=label//": a tracer at its reference stays")
    enddo
  enddo ; enddo
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine i_mean_interfaces

!> Set up the zonal-mean sponge of test_i_mean_entrain and test_diags, with rates that differ between rows, the
!! dilated interface 2 20 m below its reference and interface 4 20 m above it, and the reference of interface 5
!! at -1200 m, below the bottom at -1000 m, so that interface 5 is not restored.  The tracer is offset from its
!! reference by k in layer k, uniformly along each row.
subroutine setup_i_mean_entrain(fx, st)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(sponge_state),      intent(inout) :: st !< The state to set up
  integer :: j ! Loop index
  integer :: k ! Loop index

  call setup_i_mean(fx, st, [0.0, -180.0, -400.0, -620.0, -1200.0, -1000.0], varied_rates=.true.)
  do k=1,5 ; do j=fx%G%jsd,fx%G%jed
    st%f1(:,j,k) = (5.0*real(k) + real(j - fx%G%jsc)) + real(k)
  enddo ; enddo
end subroutine setup_i_mean_entrain

!> Check the zonal-mean sponge of setup_i_mean_entrain.  In row j, with damp = 0.5 j and r = damp / (1 + damp),
!! w = -20 r through interface 2, so layer 1 loses 20 r m to layer 2, which has ea = 20 r, and w = +20 r through
!! interface 4, so layer 4 loses 20 r m to layer 3, which has eb = 20 r.  Interface 5 does not move, as its
!! reference is below the bottom; without that limit it would be restored by 400 m.  The tracer offset a = k has a
!! zonal mean of k, and water enters layers 2 and 3 at the reference value, so their tracer becomes
!! R + 100 a / (100 + 20 r) - r a, and that of the other layers becomes R + a - r a.
subroutine test_i_mean_entrain(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real :: mH ! The conversion from m to H [H m-1]
  real :: r ! damp / (1 + damp) for the row [nondim]
  real :: ref_k ! The reference value of the tracer [conc]
  real :: expect ! The expected tracer [conc]
  real :: h_exp(5), ea_exp(5), eb_exp(5) ! The expected thicknesses and entrainments [m]
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index

  call test_fixture_init(fx, "sponge_imean_entr", [character(len=60) :: 'SPONGE = True'])
  call setup_i_mean_entrain(fx, st)
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  mH = fx%US%m_to_Z * fx%GV%Z_to_H
  do j=fx%G%jsc,fx%G%jec
    r = row_damp(fx, j) / (1.0 + row_damp(fx, j))
    h_exp(:) = [100.0 - 20.0*r, 100.0 + 20.0*r, 100.0 + 20.0*r, 100.0 - 20.0*r, 100.0]
    ea_exp(:) = [0.0, 20.0*r, 0.0, 0.0, 0.0] ; eb_exp(:) = [0.0, 0.0, 20.0*r, 0.0, 0.0]
    do i=fx%G%isc,fx%G%iec ; do k=1,5
      call check_real(error, st%h(i,j,k), h_exp(k)*mH, thr=tol*100.0*mH, &
                      more="entrain: thickness of layer "//digit(k)//" in row "//digit(j - fx%G%jsc + 1))
      call check_real(error, st%ea(i,j,k), ea_exp(k)*mH, thr=tol*100.0*mH, &
                      more="entrain: ea of layer "//digit(k)//" in row "//digit(j - fx%G%jsc + 1))
      call check_real(error, st%eb(i,j,k), eb_exp(k)*mH, thr=tol*100.0*mH, &
                      more="entrain: eb of layer "//digit(k)//" in row "//digit(j - fx%G%jsc + 1))
      ref_k = 5.0*real(k) + real(j - fx%G%jsc)
      if ((k == 2) .or. (k == 3)) then
        expect = ref_k + (100.0*real(k)) / (100.0 + 20.0*r) - r*real(k)
      else
        expect = ref_k + real(k) - r*real(k)
      endif
      call check_real(error, st%f1(i,j,k), expect, thr=tol*abs(expect), &
                      more="entrain: tracer of layer "//digit(k)//" in row "//digit(j - fx%G%jsc + 1))
    enddo ; enddo
  enddo
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_i_mean_entrain

! In the zonal-mean sponge, the water moved through an interface is limited by all of the water below or above
! it (h_below and h_above), not by the water of the layer that it leaves, and the thickness of that layer is
! then clipped at the minimum thickness, so that a column with a thin layer gains water.  With layers of 190, 10,
! 100, 100 and 100 m in one column of a row, 100 m in the others, and the reference of interface 2 at -290 m, the
! zonal-mean anomaly of interface 2 is 45 m, so w = 15 m, the 10 m layer is left with the minimum thickness while
! the layer above gains 15 m, and the column grows from 500 m to 505 m.  Whether this is accepted for this
! idealized option is asked in #316, so no test relies on it.

!> Check a field that is given on fewer layers than the model: the reference value is zero in the layers below
!! it, so that the tracer in the bottom layer relaxes toward zero (x / (1 + damp)).
subroutine test_fewer_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  integer :: i ! Loop index
  integer :: j ! Loop index
  integer :: k ! Loop index

  call test_fixture_init(fx, "sponge_fewer", [character(len=60) :: 'SPONGE = True'])
  call setup_state(fx, st, [0.0, -100.0, -200.0, -300.0, -400.0, -500.0], .false.)
  call initialize_sponge(st%Ir, st%eta_ref, fx%G, fx%PF, st%CS, fx%GV)
  call set_up_sponge_field(st%ref2, st%f2, fx%G, fx%GV, 4, st%CS)
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    do k=1,4
      call check_real(error, st%f2(i,j,k), ((2.0 - 0.5*real(k)) + 0.5*(-real(k)))/1.5, thr=tol, &
                      more="a layer that has a reference relaxes toward it")
    enddo
    call check_real(error, st%f2(i,j,5), (2.0 - 2.5)/1.5, thr=tol, more="the layer without a reference relaxes to 0")
  enddo ; enddo
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_fewer_layers

!> Check the diagnostic of the diapycnal motion due to the sponge, which a driver requests, with the zonal-mean
!! sponge of test_i_mean_entrain.  The diagnostic is registered with a positive id, and posting it does not change
!! the layer thicknesses or the tracer: after setting the id to -1 and damping the original state again the results
!! are the same.  The posted values are read back from the diagnostic file: in row j, with r = damp / (1 + damp)
!! and damp = 0.5 j, the water moves up through interface 2 at -20 r m and through interface 4 at +20 r m in the time
!! step of 1000 s, so w_sponge is -0.02 r m s-1 and +0.02 r m s-1 there, and 0 at the other interfaces.  A driver
!! that runs this test with dimensional rescaling checks the conversion factor of the diagnostic.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real, allocatable :: h_0(:,:,:) ! The initial thicknesses [H ~> m or kg m-2]
  real, allocatable :: h_on(:,:,:) ! The thicknesses damped with diagnostics [H ~> m or kg m-2]
  real, allocatable :: f_0(:,:,:) ! The tracer before damping [conc]
  real, allocatable :: f_on(:,:,:) ! The tracer damped with diagnostics [conc]
  real, allocatable :: expected(:,:,:) ! The expected w_sponge in the file [m s-1]
  real :: mH ! The conversion from m to H [H m-1]
  real :: r ! damp / (1 + damp) for a row [nondim]
  integer :: id_save ! The saved diagnostic id
  integer :: i ! Loop index
  integer :: j ! Loop index

  call test_fixture_init(fx, "sponge_diags", [character(len=60) :: 'SPONGE = True'])
  call setup_i_mean_entrain(fx, st)
  call init_sponge_diags(fx%Time, fx%G, fx%GV, fx%US, fx%diag, st%CS)
  call check(error, st%CS%id_w_sponge > 0, more="the diapycnal motion diagnostic is registered")
  id_save = st%CS%id_w_sponge
  allocate(h_0, source=st%h) ; allocate(f_0, source=st%f1)
  call enable_averaging(dt_s, set_time(post_secs), fx%diag)
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  call disable_averaging(fx%diag)
  allocate(h_on, source=st%h) ; allocate(f_on, source=st%f1)
  mH = fx%US%m_to_Z * fx%GV%Z_to_H
  allocate(expected(fx%G%isc:fx%G%iec, fx%G%jsc:fx%G%jec, 6), source=0.0)
  do j=fx%G%jsc,fx%G%jec
    r = row_damp(fx, j) / (1.0 + row_damp(fx, j))
    expected(:,j,2) = -20.0*r / dt_s ; expected(:,j,4) = 20.0*r / dt_s
    do i=fx%G%isc,fx%G%iec
      call check_real(error, h_on(i,j,1), (100.0 - 20.0*r)*mH, thr=tol*100.0*mH, more="layer 1 with the diagnostic")
      call check_real(error, h_on(i,j,4), (100.0 - 20.0*r)*mH, thr=tol*100.0*mH, more="layer 4 with the diagnostic")
    enddo
  enddo
  st%CS%id_w_sponge = -1
  st%h(:,:,:) = h_0(:,:,:) ; st%f1(:,:,:) = f_0(:,:,:) ; st%ea(:,:,:) = 0.0 ; st%eb(:,:,:) = 0.0
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  st%CS%id_w_sponge = id_save
  call check_real(error, maxval(abs(st%h - h_on)), 0.0, thr=0.0, more="thicknesses are unchanged by the diagnostic")
  call check_real(error, maxval(abs(st%f1 - f_on)), 0.0, thr=0.0, more="tracers are unchanged by the diagnostic")
  call read_back_w_sponge(error, fx, expected)
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_diags

!> Check the diagnostic of the diapycnal motion in the sponge columns of an ordinary sponge (not a zonal-mean one),
!! with interfaces 2 and 5 20 m above their references as in test_interface_down: 10 m of water moves up through
!! each of them in the sponge columns, with i = 2 and 3 of the domain, in the time step of 1000 s, so w_sponge is
!! 0.01 m s-1 there and 0 elsewhere.  apply_sponge computes w in its loop over the sponge columns but never stores it
!! in the array that it posts, so w_sponge is 0 everywhere and this test fails (#315).
subroutine test_w_diag_columns(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st
  type(thermo_var_ptrs) :: tv
  real, allocatable :: expected(:,:,:) ! The expected w_sponge in the file [m s-1]
  integer :: i ! Loop index
  integer :: j ! Loop index

  call test_fixture_init(fx, "sponge_w_diag", [character(len=60) :: 'SPONGE = True'])
  call setup_state(fx, st, [0.0, -120.0, -200.0, -300.0, -420.0, -500.0], .true.)
  call init_sponge_diags(fx%Time, fx%G, fx%GV, fx%US, fx%diag, st%CS)
  call check(error, st%CS%id_w_sponge > 0, more="the diapycnal motion diagnostic is registered")
  call enable_averaging(dt_s, set_time(post_secs), fx%diag)
  call apply_sponge(st%h, tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%ea, st%eb, st%CS)
  call disable_averaging(fx%diag)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    call check_column(error, fx, st, i, j, [110.0, 90.0, 100.0, 110.0, 90.0], [0.0, 0.0, 0.0, 0.0, 0.0], &
                      [10.0, 0.0, 0.0, 10.0, 0.0], [10.0, 0.0, 0.0, 10.0, 0.0], "w diagnostic")
  enddo ; enddo
  allocate(expected(fx%G%isc:fx%G%iec, fx%G%jsc:fx%G%jec, 6), source=0.0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%isc+2
    expected(i,j,2) = 10.0 / dt_s ; expected(i,j,5) = 10.0 / dt_s
  enddo ; enddo
  call read_back_w_sponge(error, fx, expected)
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_w_diag_columns

!> Close the diagnostics, which writes the posted w_sponge to the diagnostic file, and check its values in MKS units
!! against those expected on the computational domain, which must be the whole domain.
subroutine read_back_w_sponge(error, fx, expected)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type), intent(inout) :: fx  !< The model setup
  real,                    intent(in)    :: expected(:,:,:) !< The expected values of w_sponge [m s-1]
  integer :: ncid, ierr ! A netCDF file handle and error code

  call check(error, (fx%G%iec - fx%G%isc == fx%G%ieg - fx%G%isg) .and. (fx%G%jec - fx%G%jsc == fx%G%jeg - fx%G%jsg), &
             more="the computational domain is the whole domain, so the file holds the expected values")
  call diag_mediator_end(set_time(post_secs), fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call check_var(error, ncid, "w_sponge", expected)
    ierr = nf90_close(ncid)
  endif
  call remove_file("unit_test_diags.nc")
end subroutine read_back_w_sponge

!> Check that ending the sponge releases the control structure
subroutine test_end(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(sponge_state), target :: st

  call test_fixture_init(fx, "sponge_end", [character(len=60) :: 'SPONGE = True'])
  call setup_state(fx, st, [0.0, -100.0, -200.0, -300.0, -400.0, -500.0], .true.)
  call check(error, associated(st%CS), more="the sponge exists before it is ended")
  call sponge_end(st%CS)
  call check(error, .not.associated(st%CS), more="the control structure is released")
  call sponge_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_end

end module MOM_sponge_tests
