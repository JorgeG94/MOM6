! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Test of the diagnostics of the bulk mixed layer.  All the diagnostics are requested, so the module accumulates the
!! terms of the budget of turbulent kinetic energy (TKE) and of the potential energy (PE) of detrainment.  Rotation
!! makes the TKE decay with depth.  The wind source of TKE is known exactly, the terms of the TKE budget add up to 0
!! in each column, and the mixed layer depth is the thickness of the mixed layer before detrainment.  The PE
!! diagnostics of detrainment are compared with the change in the PE of the column, less the work of entrainment, in
!! cases that take each of the three branches of mixedlayer_detrain_2 and the first block of mixedlayer_detrain_1.
!! The same cases are run again with the diagnostic arrays deallocated, which must give bitwise identical results,
!! so the diagnostics only observe.  A time step that is half the diagnostic time step is also tested, in which the
!! diagnostics are accumulated over two calls.  Three known bugs make some checks fail, and their failure messages
!! name them: the PE of the first branch of mixedlayer_detrain_2 (#207), the wind source of TKE under an ice
!! shelf on a non-Boussinesq grid (#208), and the PE of detraining several layers in mixedlayer_detrain_1
!! (#209).
module MOM_bulk_mixed_layer_diags_tests

use MOM_bulk_mixed_layer, only : bulkmixedlayer
use MOM_bulk_mixed_layer_tests, only : bml_case, set_up_case, tear_down_case, reset_case, set_ustar, set_heating
use MOM_bulk_mixed_layer_tests, only : base_lines, dt_s, mstar, sal_of_rho
use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_EOS, only : calculate_density
use MOM_opacity, only : optics_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, to_string
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_tests_nonbous, collect_tests_one_buffer, collect_tests_one_buffer_nonbous

real, parameter :: frac_shelf(4) = [0.0, 0.5, 1.0, 0.25] !< The fraction of each column under an ice shelf [nondim]
real, parameter :: ustar_shelf = 0.002 !< The friction velocity under an ice shelf [m s-1]

contains

!> Collect the test of the diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("bulk mixed layer diagnostics are correct and do not change the results", test_diags) ]
end subroutine collect_tests

!> Collect the test of the diagnostics with the non-Boussinesq energetics, which is run by its own program because the
!! diagnostics can be registered only once in a program
subroutine collect_tests_nonbous(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics with the non-Boussinesq energetics", test_diags_nonbous) ]
end subroutine collect_tests_nonbous

!> Collect the test of the diagnostics with one buffer layer, for the program with the Boussinesq energetics
subroutine collect_tests_one_buffer(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics with one buffer layer", test_diags_one_buffer) ]
end subroutine collect_tests_one_buffer

!> Collect the test of the diagnostics with one buffer layer, for the program with the non-Boussinesq energetics
subroutine collect_tests_one_buffer_nonbous(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics with one buffer layer and the non-Boussinesq energetics", &
                         test_diags_one_buffer_nonbous) ]
end subroutine collect_tests_one_buffer_nonbous

!> Run the bulk mixed layer with all diagnostics for several forcings, and again without them
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_diags(error, 'BML_NONBOUSINESQ = False', "bml_diags", 2)
end subroutine test_diags

!> The same test as test_diags with the non-Boussinesq energetics, which accumulate the terms of the budget of the
!! turbulent kinetic energy and the potential energy that detrainment changes in terms of specific volumes.  The
!! program that runs it uses a non-Boussinesq vertical grid, so the wind source of TKE comes from the wind stress.
subroutine test_diags_nonbous(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_diags(error, 'BML_NONBOUSINESQ = True', "bml_diags_nb", 2)
end subroutine test_diags_nonbous

!> The same test as test_diags with one buffer layer, which uses a different routine to detrain water into the
!! interior layers and the buffer layer
subroutine test_diags_one_buffer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_diags(error, 'BML_NONBOUSINESQ = False', "bml_diags_b1", 1)
end subroutine test_diags_one_buffer

!> The same test as test_diags with one buffer layer and the non-Boussinesq energetics, on a non-Boussinesq grid
subroutine test_diags_one_buffer_nonbous(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_diags(error, 'BML_NONBOUSINESQ = True', "bml_diags_b1nb", 1)
end subroutine test_diags_one_buffer_nonbous

!> Run the cases of the test of the diagnostics with one more parameter line
subroutine run_diags(error, extra, name, nkbl)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=*), intent(in) :: extra !< A line of the parameter file
  character(len=*), intent(in) :: name !< The name of the test
  integer,          intent(in) :: nkbl !< The number of buffer layers
  type(test_fixture_type), target :: fx ! The model setup
  type(bml_case), target :: bc ! The case
  type(optics_type), pointer :: optp ! A pointer to the optics
  real, allocatable :: h_on(:,:,:), T_on(:,:,:), S_on(:,:,:), ea_on(:,:,:), eb_on(:,:,:) ! The results with the
                   ! diagnostics [H ~> m or kg m-2], [C ~> degC], [S ~> ppt]
  real, allocatable :: h_in(:,:,:), T_in(:,:,:), S_in(:,:,:) ! The initial state of a case [H ~> m or kg m-2],
                   ! [C ~> degC] and [S ~> ppt]
  real :: ustar0(4), cool0(4) ! The friction velocity [m s-1] and heat loss [degC m] of each column
  real :: ustar(4), cool(4) ! The friction velocity [m s-1] and heat loss [degC m] of each column in the case
  real :: tke(8)    ! The TKE diagnostics of a column, converted to [m3 s-3]
  real :: tke2(8,4) ! The TKE diagnostics of each column in case 2 [m3 s-3]
  real :: budget    ! The sum of the terms of the TKE budget of a column [m3 s-3]
  real :: budget_tol ! The tolerance for the sum of the terms of the TKE budget [m3 s-3]
  real :: h_ml      ! The thickness of the mixed layers after the step [H ~> m or kg m-2]
  real :: h_buf     ! The thickness of the buffer layers after the step [H ~> m or kg m-2]
  real :: u_eff(4)  ! The friction velocity of each column, including the effect of an ice shelf [m s-1]
  real :: mix_W     ! The work of the entrainment, which raises the potential energy [W m-2]
  real :: rho0_mks  ! The Boussinesq reference density [kg m-3]
  real :: dpe       ! The change in the potential energy of a column over the step [W m-2]
  real :: pe_det, pe_det2 ! The PE diagnostics of detrainment of a column, converted to [W m-2]
  real :: pe_tol    ! The relative tolerance of the PE of detrainment [nondim]
  real :: to_mks    ! The conversion of the TKE diagnostics to mks units [m3 s-3 H-1 Z-2 T3 ~> 1 or m3 kg-1]
  real :: pe_to_mks ! The conversion of the PE diagnostics to mks units [W m-2 R-1 Z-3 T3 ~> 1]
  integer :: n, i, is, js, k
  integer :: id_save(15) ! The saved diagnostic ids
  logical :: two_calls ! If true, the diagnostics are accumulated over two calls
  character(len=60) :: label ! A description of the case
  character(len=:), allocatable :: note ! A note on a known bug that is added to a failure message

  call test_fixture_init(fx, name, ([ character(len=60) :: base_lines, extra, 'ML_OMEGA_FRAC = 1.0' ]))
  call set_up_case(fx, bc, 2, nkbl, shelf=.true.)
  optp => bc%optics
  is = fx%G%isc ; js = fx%G%jsc
  to_mks = fx%GV%H_to_m * fx%US%Z_to_m**2 * fx%US%s_to_T**3
  pe_to_mks = fx%US%RZ3_T3_to_W_m2
  id_save = [bc%CS%id_ML_depth, bc%CS%id_TKE_wind, bc%CS%id_TKE_RiBulk, bc%CS%id_TKE_conv, bc%CS%id_TKE_pen_SW, &
             bc%CS%id_TKE_mixing, bc%CS%id_TKE_mech_decay, bc%CS%id_TKE_conv_decay, bc%CS%id_TKE_conv_s2, &
             bc%CS%id_PE_detrain, bc%CS%id_PE_detrain2, bc%CS%id_h_mismatch, bc%CS%id_Hsfc_used, &
             bc%CS%id_Hsfc_max, bc%CS%id_Hsfc_min]
  ! The run without diagnostics sets all the ids to -1, so they must all be positive here.
  call check(error, count(id_save > 0), size(id_save), more="all the bulk mixed layer diagnostics are registered")
  call check(error, bc%CS%TKE_diagnostics, .true., more="the TKE diagnostics are turned on")
  call check(error, allocated(bc%CS%diag_TKE_wind) .and. allocated(bc%CS%diag_TKE_RiBulk) .and. &
             allocated(bc%CS%diag_TKE_conv) .and. allocated(bc%CS%diag_TKE_pen_SW) .and. &
             allocated(bc%CS%diag_TKE_mixing) .and. allocated(bc%CS%diag_TKE_mech_decay) .and. &
             allocated(bc%CS%diag_TKE_conv_decay) .and. allocated(bc%CS%diag_TKE_conv_s2), .true., &
             more="the TKE diagnostic arrays are allocated")
  call check(error, allocated(bc%CS%diag_PE_detrain) .and. allocated(bc%CS%diag_PE_detrain2) .and. &
             allocated(bc%CS%ML_depth), .true., more="the PE and mixed layer depth arrays are allocated")
  ! The programs with the non-Boussinesq energetics use a non-Boussinesq grid, so that the wind source of TKE is
  ! found from the wind stress.
  call check(error, fx%GV%Boussinesq, .not.bc%CS%nonBous_energetics, &
             more="the grid is Boussinesq unless the energetics are non-Boussinesq")

  allocate(h_on, mold=bc%st%h) ; allocate(T_on, mold=bc%st%tv%T) ; allocate(S_on, mold=bc%st%tv%S)
  allocate(ea_on, mold=bc%st%ea) ; allocate(eb_on, mold=bc%st%eb)
  allocate(h_in, mold=bc%st%h) ; allocate(T_in, mold=bc%st%tv%T) ; allocate(S_in, mold=bc%st%tv%S)
  ustar0 = [0.0, 0.01, 0.03, 0.08] ; cool0 = [0.0, 0.0, 30.0, 150.0]
  tke2(:,:) = 0.0
  rho0_mks = fx%GV%Rho0 * fx%US%R_to_kg_m3

  do n=1,9
    if ((nkbl == 1) .and. (n > 6)) exit
    two_calls = (n == 4)
    label = "case "//to_string(n)
    ! Case 1 has no forcing, case 2 has wind and cooling, case 3 has only wind, so that the mixed layers entrain
    ! part of a layer without convection, and case 4 is case 2 in two calls.  Case 5 has heating with a weak wind, so
    ! that the mixed layers become thinner and detrain into the buffer layers.  In case 6 the columns are partly
    ! covered by an ice shelf.  Cases 7 to 9 have a weak wind and buffer layers that must be rebuilt.
    ustar = ustar0 ; cool = cool0
    if (n == 1) then ; ustar = 0.0 ; cool = 0.0 ; endif
    if (n == 3) then ; ustar = [0.002, 0.01, 0.03, 0.08] ; cool = 0.0 ; endif
    if (n == 5) then ; ustar = [0.0, 0.005, 0.01, 0.002] ; cool = [-50.0, -100.0, -200.0, -400.0] ; endif
    if (n == 6) then ; ustar = 0.01 ; cool = 0.0 ; endif
    if (n >= 7) then ; ustar = 0.002 ; cool = 0.0 ; endif
    call set_case(fx, bc, n, ustar, cool)
    ! The friction velocity in a column under an ice shelf is a mixture of the open ocean and ice shelf values.
    u_eff(:) = ustar(:)
    if (n == 6) u_eff(:) = (1.0 - frac_shelf(:)) * ustar(:) + frac_shelf(:) * ustar_shelf
    h_in(:,:,:) = bc%st%h(:,:,:) ; T_in(:,:,:) = bc%st%tv%T(:,:,:) ; S_in(:,:,:) = bc%st%tv%S(:,:,:)
    bc%CS%id_ML_depth = id_save(1) ; bc%CS%id_TKE_wind = id_save(2) ; bc%CS%id_TKE_RiBulk = id_save(3)
    bc%CS%id_TKE_conv = id_save(4) ; bc%CS%id_TKE_pen_SW = id_save(5) ; bc%CS%id_TKE_mixing = id_save(6)
    bc%CS%id_TKE_mech_decay = id_save(7) ; bc%CS%id_TKE_conv_decay = id_save(8) ; bc%CS%id_TKE_conv_s2 = id_save(9)
    bc%CS%id_PE_detrain = id_save(10) ; bc%CS%id_PE_detrain2 = id_save(11) ; bc%CS%id_h_mismatch = id_save(12)
    bc%CS%id_Hsfc_used = id_save(13) ; bc%CS%id_Hsfc_max = id_save(14) ; bc%CS%id_Hsfc_min = id_save(15)
    bc%CS%TKE_diagnostics = .true.
    call enable_averaging(dt_s*fx%US%s_to_T, fx%Time, fx%diag)
    call run_with_diags(fx, bc, optp, two_calls)
    call disable_averaging(fx%diag)
    h_on(:,:,:) = bc%st%h(:,:,:) ; T_on(:,:,:) = bc%st%tv%T(:,:,:) ; S_on(:,:,:) = bc%st%tv%S(:,:,:)
    ea_on(:,:,:) = bc%st%ea(:,:,:) ; eb_on(:,:,:) = bc%st%eb(:,:,:)

    do i=1,4
      tke(:) = column_tke(bc, is+i-1, js) * to_mks
      if (n == 2) tke2(:,i) = tke(:)
      ! In case 6 this fails on a non-Boussinesq grid (#208): find_starting_TKE then uses the unmodified wind
      ! stress times the friction velocity that was blended with the ice shelf value, so in column 2 the wind source
      ! is MSTAR (0.01 m s-1)^2 (0.006 m s-1) = 7.2e-7 m3 s-3 instead of MSTAR (0.006 m s-1)^3 = 2.592e-7 m3 s-3.
      note = "" ; if ((n == 6) .and. .not.fx%GV%Boussinesq) note = " (bug #208)"
      call check_real(error, tke(1), mstar * u_eff(i)**3, thr=1.0e-12*mstar*u_eff(i)**3 + 1.0e-40, &
                      more=trim(label)//", column "//to_string(i)//": the wind source of TKE is MSTAR ustar^3 "//&
                           "[m3 s-3]"//note)
      ! There is no resolved shear, so there is no mean kinetic energy to release.
      call check_real(error, tke(2), 0.0, thr=0.0, &
                      more=trim(label)//": without velocities the mean kinetic energy source of TKE is 0 [m3 s-3]")
      ! The work of entrainment is not more than the TKE that the wind and convection supply.
      call check(error, tke(5) <= 0.0, .true., more=trim(label)//": the work of mixing is a sink of TKE")
      call check(error, -tke(5) <= (tke(1) + tke(3)) * (1.0 + 1.0e-9) + 1.0e-30, .true., &
                 more=trim(label)//": the work of mixing is no more than the wind and convective TKE")
      call check(error, tke(4) == 0.0, .true., &
                 more=trim(label)//": without shortwave heating there is no TKE sink for it")
      ! The mechanical decay is (exp(-kh) - 1) times positive TKE and the TKE left at the end of the step, with a
      ! negative sign, while the convective decay is (NSTAR - nstar_FC) times the convective energy, with nstar_FC no
      ! more than NSTAR, so the two "decay sinks" have opposite signs.
      call check(error, tke(6) <= 0.0, .true., more=trim(label)//": the mechanical TKE decay is negative")
      call check(error, tke(7) >= 0.0, .true., more=trim(label)//": the convective TKE decay is not negative")
      if (u_eff(i) > 0.0) call check(error, tke(6) < 0.0, .true., &
                                    more=trim(label)//": the TKE from the wind decays with depth")
      ! The TKE that find_starting_TKE gives to the mixed layer is the sum of the wind, mean kinetic energy,
      ! convective and decay terms, each entrainment step changes the TKE by the sum of the decay, mixing, shortwave
      ! and mean kinetic energy terms, and what is left at the end is taken out as decay, so these terms add up to 0.
      ! The convective decay is taken out of the convective source before it is used, and the convective TKE of
      ! the second stage is not part of the mixed layer budget, so neither appears here.  The Newton iterations of a
      ! partial entrainment and the floor on the TKE are designed to keep this exact, so the sum is only round-off,
      ! at most 1e-14 of the sources in these cases, and the tolerance of 1e-12 leaves a margin of 100.
      budget = (((tke(1) + tke(2)) + (tke(3) + tke(4))) + (tke(5) + tke(6)))
      budget_tol = 1.0e-12 * (tke(1) + tke(3)) + 1.0e-30
      call check(error, abs(budget) <= budget_tol, .true., &
                 more=trim(label)//", column "//to_string(i)//": the terms of the TKE budget add up to 0, but "//&
                      "their sum is "//to_string(budget)//" m3 s-3")
      call check_real(error, bc%CS%ML_depth(is+i-1,js), bc%Hml(is+i-1,js), thr=0.0, &
                      more=trim(label)//": the mixed layer depth diagnostic is the mixed layer thickness [H]")
      h_ml = 0.0 ; do k=1,bc%nkml ; h_ml = h_ml + bc%st%h(is+i-1,js,k) ; enddo
      h_buf = 0.0 ; do k=bc%nkml+1,bc%nkmb ; h_buf = h_buf + bc%st%h(is+i-1,js,k) ; enddo
      ! The mixed layer depth is the thickness before detrainment, so it is not less than the thickness of the mixed
      ! layers after the step.  The detrained water goes into the buffer layers, which in these cases keep at least
      ! that much water.  The strong cooling of column 4 in cases 2 and 4 deepens the mixed layer through all the
      ! buffer layers, so they are rebuilt from the detrained water alone.
      call check(error, h_ml <= bc%CS%ML_depth(is+i-1,js) * (1.0 + 1.0e-12), .true., &
                 more=trim(label)//": the mixed layer depth is not less than the mixed layer thickness after the step")
      call check(error, bc%CS%ML_depth(is+i-1,js) - h_ml <= h_buf + 1.0e-12*bc%CS%ML_depth(is+i-1,js), .true., &
                 more=trim(label)//": the detrained water is in the buffer layers")
      if (((n == 2) .or. (n == 4)) .and. (i == 4)) &
        call check_real(error, bc%CS%ML_depth(is+i-1,js) - h_ml, h_buf, thr=1.0e-12*bc%CS%ML_depth(is+i-1,js), &
                        more=trim(label)//": the buffer layers are made of the detrained water [H]")
      if (cool(i) > 0.0) then
        call check(error, tke(3) > 0.0, .true., more=trim(label)//": cooling gives a convective source of TKE")
        call check(error, -tke(5) > 0.0, .true., more=trim(label)//": cooling entrains and does work")
        call check(error, tke(7) > 0.0, .true., more=trim(label)//": some of the convective TKE decays")
      endif
      if ((n == 3) .and. (ustar(i) > 0.0)) then
        call check_real(error, tke(3), 0.0, thr=0.0, more=trim(label)//": without cooling there is no convection")
        call check(error, -tke(5) > 0.0, .true., more=trim(label)//": the wind entrains and does work")
      endif
      if (n == 4) then
        ! The wind term depends only on ustar, and each of the two calls adds half of it, so it is exactly that of
        ! case 2.  The convective source depends on the state, which the first half step changes.
        call check_real(error, tke(1), tke2(1,i), thr=0.0, &
                        more="case 4: the wind source in two calls is that of case 2 [m3 s-3]")
        ! The convective source and its decay are those of the same cooling, so if either call failed to add its
        ! part they would be about half those of case 2.  With the mixed layers deepened by the first call the
        ! source is up to 5% larger and the decay up to 11% larger in these columns.
        if (cool(i) > 0.0) then
          call check(error, abs(tke(3) - tke2(3,i)) < 0.1*tke2(3,i), .true., &
                     more="case 4, column "//to_string(i)//": the convective source in two calls is near that of "//&
                          "case 2, "//to_string(tke(3))//" vs "//to_string(tke2(3,i))//" m3 s-3")
          call check(error, abs(tke(7) - tke2(7,i)) < 0.25*tke2(7,i), .true., &
                     more="case 4, column "//to_string(i)//": the convective decay in two calls is near that of "//&
                          "case 2, "//to_string(tke(7))//" vs "//to_string(tke2(7,i))//" m3 s-3")
        endif
      endif
    enddo
    if (n == 1) then
      call check(error, sum(abs(bc%CS%diag_TKE_wind)) + sum(abs(bc%CS%diag_TKE_mixing)) + &
                 sum(abs(bc%CS%diag_TKE_conv)) < 1.0e-30 / to_mks, .true., &
                 more="case 1: without forcing all the TKE terms are negligible")
    endif

    ! The PE diagnostics of detrainment are compared with the change in the PE of the column, less the work of the
    ! entrainment, which in the Boussinesq energetics is exactly the PE that entrainment adds, in the cases with
    ! no surface fluxes of buoyancy.  The weak wind of cases 7 to 9 entrains about 1e-5 m, which slightly changes
    ! the water that is detrained, so the two parts agree to 1e-9 there, within the tolerance of 1e-7.  The
    ! non-Boussinesq energetics use specific volumes, which change the PE by a relative amount of order
    ! (rho - Rho0) / Rho0, at most 2e-3 here, within the tolerance of 1e-2.
    pe_tol = 1.0e-7 ; if (bc%CS%nonBous_energetics) pe_tol = 1.0e-2
    do i=1,4
      pe_det = bc%CS%diag_PE_detrain(is+i-1,js) * pe_to_mks
      pe_det2 = bc%CS%diag_PE_detrain2(is+i-1,js) * pe_to_mks
      dpe = (column_pe(fx, bc, h_on, T_on, S_on, is+i-1, js) - column_pe(fx, bc, h_in, T_in, S_in, is+i-1, js)) / dt_s
      mix_W = -bc%CS%diag_TKE_mixing(is+i-1,js) * to_mks * rho0_mks
      ! In these cases the water that is detrained is mixed into water that is at least as dense below it, which
      ! raises the PE.  The round-off of g h^2 delta rho / (2 dt) is near 1e-13 W m-2.
      call check(error, pe_det >= -1.0e-10, .true., &
                 more=trim(label)//", column "//to_string(i)//": detrainment does not lower the PE, but it is "//&
                      to_string(pe_det)//" W m-2")
      if (nkbl == 1) then
        ! Only the first block of mixedlayer_detrain_1 changes the PE diagnostics in these cases, and it adds the
        ! same terms to both of them.
        call check_real(error, pe_det2, pe_det, thr=0.0, &
                        more=trim(label)//": with one buffer layer both PE diagnostics are the same [W m-2]")
        ! That block also adds the same PE, divided by Rho0, to the TKE of the second stage of convection, which
        ! find_starting_TKE does not change in these cases.
        call check_real(error, rho0_mks * (bc%CS%diag_TKE_conv_s2(is+i-1,js) * to_mks), pe_det, &
                        thr=1.0e-9*abs(pe_det) + 1.0e-10, &
                        more=trim(label)//": the second stage of convection has the PE of detrainment [W m-2]")
        ! In case 1 the mixed layers detrain all of layers 1 and 2, of 20 m each with densities of 1034 and
        ! 1034.5 kg m-3, into the buffer layer at 1034.5 kg m-3, which raises the PE by g/2 * 20 m * 40 m *
        ! 0.5 kg m-3 / 1800 s = 1.0889 W m-2.  This fails (#209): mixedlayer_detrain_1 mixes the remnant layers
        ! into the buffer layer from the top down, as if each were next to it, so the PE diagnostics are near 1e-13.
        if (n == 1) call check_real(error, pe_det, dpe - mix_W, thr=pe_tol*abs(dpe - mix_W), &
                                    more="case 1, column "//to_string(i)//": the PE diagnostic of detrainment "//&
                                         "is the change in the PE of the column [W m-2] (bug #209)")
      elseif (n >= 7) then
        ! The water moved between the layers by each branch of mixedlayer_detrain_2 is the only other change in
        ! the PE.  Case 7 fails (#207): the first branch evaluates the PE of rebuilding the buffer layers with
        ! their densities after they are rebuilt, giving 5.104e-4 W m-2 instead of 1.3611e-3 W m-2.
        note = "" ; if (n == 7) note = " (bug #207)"
        call check_real(error, pe_det, dpe - mix_W, thr=pe_tol*abs(dpe - mix_W), &
                        more=trim(label)//", column "//to_string(i)//": the PE diagnostic of detrainment is the "//&
                             "change in the PE of the column [W m-2]"//note)
        if (n < 9) then
          ! There is no remnant water from the mixed layers, so there is no PE of extrapolation to add.
          call check_real(error, pe_det2, pe_det, thr=1.0e-12*pe_det, &
                          more=trim(label)//": the PE diagnostics of detrainment are the same [W m-2]")
        else
          ! When the buffer layers merge, the second diagnostic is the PE that detraining without the merge
          ! would have taken, and merging is chosen when that is more than the PE of the merge divided by
          ! num_events = 10 times a ratio that is no more than (h_to_bl + h_ml) / h_to_bl = 2.
          call check(error, (pe_det2 > 0.0) .and. (pe_det < 20.0*pe_det2), .true., &
                     more="case 9: the PE without the merge is positive and larger than the PE of the merge / 20")
        endif
      endif
      ! With two buffer layers the remnant water of the mixed layers is combined without a PE diagnostic, so in
      ! case 1 the PE diagnostics are 0 while combining layers 1 and 2 raises the PE by 0.5444 W m-2.
    enddo

    ! Run again with the diagnostics off and their arrays deallocated, so that any use of them in the calculation
    ! would either change the results or fail.
    call set_case(fx, bc, n, ustar, cool)
    bc%CS%id_ML_depth = -1 ; bc%CS%id_TKE_wind = -1 ; bc%CS%id_TKE_RiBulk = -1 ; bc%CS%id_TKE_conv = -1
    bc%CS%id_TKE_pen_SW = -1 ; bc%CS%id_TKE_mixing = -1 ; bc%CS%id_TKE_mech_decay = -1
    bc%CS%id_TKE_conv_decay = -1 ; bc%CS%id_TKE_conv_s2 = -1 ; bc%CS%id_PE_detrain = -1
    bc%CS%id_PE_detrain2 = -1 ; bc%CS%id_h_mismatch = -1 ; bc%CS%id_Hsfc_used = -1 ; bc%CS%id_Hsfc_max = -1
    bc%CS%id_Hsfc_min = -1 ; bc%CS%TKE_diagnostics = .false.
    call run_without_diag_arrays(fx, bc, optp, two_calls)
    call check(error, allocated(bc%CS%diag_PE_detrain) .and. allocated(bc%CS%ML_depth), .true., &
               more=trim(label)//": the diagnostic arrays are restored")
    call check_real(error, sum(abs(bc%st%h - h_on)), 0.0, thr=0.0, &
                    more=trim(label)//": h does not depend on the diagnostics")
    call check_real(error, sum(abs(bc%st%tv%T - T_on)), 0.0, thr=0.0, &
                    more=trim(label)//": T does not depend on the diagnostics")
    call check_real(error, sum(abs(bc%st%tv%S - S_on)), 0.0, thr=0.0, &
                    more=trim(label)//": S does not depend on the diagnostics")
    call check_real(error, sum(abs(bc%st%ea - ea_on)), 0.0, thr=0.0, &
                    more=trim(label)//": ea does not depend on the diagnostics")
    call check_real(error, sum(abs(bc%st%eb - eb_on)), 0.0, thr=0.0, &
                    more=trim(label)//": eb does not depend on the diagnostics")
  enddo

  call tear_down_case(fx, bc)
  call test_fixture_end(fx)
end subroutine run_diags

!> Set the state and forcing of case n of run_diags
subroutine set_case(fx, bc, n, ustar, cool)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(bml_case),          intent(inout) :: bc !< The case
  integer,                 intent(in)    :: n  !< The case
  real,                    intent(in)    :: ustar(4) !< The friction velocity of each column [m s-1]
  real,                    intent(in)    :: cool(4)  !< The heat loss of each column [degC m]
  real :: h_m(5) ! The thicknesses of the layers [m]
  real :: rho(5) ! The densities of the layers [kg m-3]
  integer :: i, k

  call reset_case(fx, bc)
  do i=1,4
    call set_ustar(fx, bc, i, ustar(i), tau=.true.) ; call set_heating(fx, bc, i, -cool(i))
  enddo
  bc%st%fluxes%frac_shelf_h(:,:) = 0.0 ; bc%st%fluxes%ustar_shelf(:,:) = 0.0
  if (n == 6) then
    do i=1,4
      bc%st%fluxes%frac_shelf_h(fx%G%isc+i-1,:) = frac_shelf(i)
      bc%st%fluxes%ustar_shelf(fx%G%isc+i-1,:) = ustar_shelf * fx%US%m_to_Z * fx%US%T_to_s
    enddo
  endif
  if (n < 7) return
  ! The two mixed layers have the same density, so that combining them does not change the potential energy.
  rho(:) = [1034.0, 1034.0, 1034.5, 1034.5, 1037.0]
  if (n == 7) then
    ! Both buffer layers are thinner than their minimum, 5% of the 40 m mixed layer, so they are rebuilt from mixed
    ! layer water by the first branch of mixedlayer_detrain_2.
    h_m(:) = [20.0, 20.0, 0.5, 0.5, 59.0]
  elseif (n == 8) then
    ! The upper buffer layer is thinner than its minimum, so it takes mixed layer water and passes some of its water
    ! to the lower buffer layer.
    h_m(:) = [20.0, 20.0, 1.0, 20.0, 39.0]
  else
    ! The target density of the empty interior layer is between those of the buffer layers, so the two buffer layers
    ! are merged into it by the second branch of mixedlayer_detrain_2.
    h_m(:) = [20.0, 20.0, 20.0, 40.0, 0.0]
    rho(:) = [1034.0, 1034.5, 1035.0, 1037.1, 1037.0]
  endif
  do k=1,5 ; do i=fx%G%isc,fx%G%iec
    bc%st%h(i,:,k) = h_m(k) * fx%GV%m_to_H
    bc%st%tv%S(i,:,k) = sal_of_rho(rho(k), bc%st%tv%T(i,fx%G%jsc,k) * fx%US%C_to_degC) * fx%US%ppt_to_S
  enddo ; enddo
end subroutine set_case

!> The TKE diagnostics of column (i,j), in the order wind, RiBulk, conv, pen_SW, mixing, mech_decay, conv_decay and
!! conv_s2 [H Z2 T-3 ~> m3 s-3 or W m-2]
function column_tke(bc, i, j) result(tke)
  type(bml_case), intent(in) :: bc !< The case
  integer,        intent(in) :: i  !< The i-index of the column
  integer,        intent(in) :: j  !< The j-index of the column
  real :: tke(8) !< The TKE diagnostics [H Z2 T-3 ~> m3 s-3 or W m-2]

  tke(:) = [bc%CS%diag_TKE_wind(i,j), bc%CS%diag_TKE_RiBulk(i,j), bc%CS%diag_TKE_conv(i,j), &
            bc%CS%diag_TKE_pen_SW(i,j), bc%CS%diag_TKE_mixing(i,j), bc%CS%diag_TKE_mech_decay(i,j), &
            bc%CS%diag_TKE_conv_decay(i,j), bc%CS%diag_TKE_conv_s2(i,j)]
end function column_tke

!> The density of water at the surface pressure [kg m-3]
real function rho_of(fx, bc, T, S)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(bml_case),          intent(in) :: bc !< The case
  real,                    intent(in) :: T  !< The temperature [C ~> degC]
  real,                    intent(in) :: S  !< The salinity [S ~> ppt]
  real :: rho ! The density [R ~> kg m-3]

  call calculate_density(T, S, 0.0, rho, bc%st%tv%eqn_of_state)
  rho_of = rho * fx%US%R_to_kg_m3
end function rho_of

!> The potential energy of column (i,j) of a state, g times the integral of (rho - Rho0) z dz with z up from the
!! bottom of the column [J m-2].  Rho0 adds g Rho0 D^2 / 2 for a column of thickness D, which does not change when
!! the layers move water between them, so leaving it out only reduces the round-off of differences.
real function column_pe(fx, bc, h, T, S, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(bml_case),          intent(in) :: bc !< The case
  real,                    intent(in) :: h(fx%G%isd:,fx%G%jsd:,:) !< The thicknesses [H ~> m or kg m-2]
  real,                    intent(in) :: T(fx%G%isd:,fx%G%jsd:,:) !< The temperatures [C ~> degC]
  real,                    intent(in) :: S(fx%G%isd:,fx%G%jsd:,:) !< The salinities [S ~> ppt]
  integer,                 intent(in) :: i  !< The i-index of the column
  integer,                 intent(in) :: j  !< The j-index of the column
  real :: g      ! The gravitational acceleration [m s-2]
  real :: z      ! The height of the base of a layer above the bottom [m]
  real :: hk     ! The thickness of a layer [m]
  real :: rho0   ! The Boussinesq reference density [kg m-3]
  integer :: k

  g = fx%GV%g_Earth_Z_T2 * (fx%US%Z_to_m * fx%US%s_to_T**2)
  rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  column_pe = 0.0 ; z = 0.0
  do k=fx%GV%ke,1,-1
    hk = h(i,j,k) * fx%GV%H_to_m
    column_pe = column_pe + g * (rho_of(fx, bc, T(i,j,k), S(i,j,k)) - rho0) * hk * (z + 0.5*hk)
    z = z + hk
  enddo
end function column_pe

!> Run the bulk mixed layer as run_with_diags does, with all the diagnostic arrays deallocated during the run
subroutine run_without_diag_arrays(fx, bc, optp, two_calls)
  type(test_fixture_type),    intent(inout) :: fx !< The model setup
  type(bml_case), target,     intent(inout) :: bc !< The case
  type(optics_type),          pointer       :: optp !< A pointer to the optics
  logical,                    intent(in)    :: two_calls !< If true, call twice, with half of the time step each
  real, allocatable :: wind(:,:), RiBulk(:,:), conv(:,:), pen_SW(:,:), mixing(:,:) ! The saved TKE diagnostic
                   ! arrays [H Z2 T-3 ~> m3 s-3 or W m-2]
  real, allocatable :: mech_decay(:,:), conv_decay(:,:), conv_s2(:,:) ! The saved TKE diagnostic
                   ! arrays [H Z2 T-3 ~> m3 s-3 or W m-2]
  real, allocatable :: PE_det(:,:), PE_det2(:,:) ! The saved PE diagnostic arrays [R Z3 T-3 ~> W m-2]
  real, allocatable :: ML_depth(:,:) ! The saved mixed layer depth array [H ~> m or kg m-2]

  call move_alloc(bc%CS%diag_TKE_wind, wind) ; call move_alloc(bc%CS%diag_TKE_RiBulk, RiBulk)
  call move_alloc(bc%CS%diag_TKE_conv, conv) ; call move_alloc(bc%CS%diag_TKE_pen_SW, pen_SW)
  call move_alloc(bc%CS%diag_TKE_mixing, mixing) ; call move_alloc(bc%CS%diag_TKE_mech_decay, mech_decay)
  call move_alloc(bc%CS%diag_TKE_conv_decay, conv_decay) ; call move_alloc(bc%CS%diag_TKE_conv_s2, conv_s2)
  call move_alloc(bc%CS%diag_PE_detrain, PE_det) ; call move_alloc(bc%CS%diag_PE_detrain2, PE_det2)
  call move_alloc(bc%CS%ML_depth, ML_depth)
  call run_with_diags(fx, bc, optp, two_calls)
  call move_alloc(wind, bc%CS%diag_TKE_wind) ; call move_alloc(RiBulk, bc%CS%diag_TKE_RiBulk)
  call move_alloc(conv, bc%CS%diag_TKE_conv) ; call move_alloc(pen_SW, bc%CS%diag_TKE_pen_SW)
  call move_alloc(mixing, bc%CS%diag_TKE_mixing) ; call move_alloc(mech_decay, bc%CS%diag_TKE_mech_decay)
  call move_alloc(conv_decay, bc%CS%diag_TKE_conv_decay) ; call move_alloc(conv_s2, bc%CS%diag_TKE_conv_s2)
  call move_alloc(PE_det, bc%CS%diag_PE_detrain) ; call move_alloc(PE_det2, bc%CS%diag_PE_detrain2)
  call move_alloc(ML_depth, bc%CS%ML_depth)
end subroutine run_without_diag_arrays

!> Run the bulk mixed layer once with the time step, or twice with a diagnostic time step that is twice the time step
subroutine run_with_diags(fx, bc, optp, two_calls)
  type(test_fixture_type),    intent(inout) :: fx !< The model setup
  type(bml_case), target,     intent(inout) :: bc !< The case
  type(optics_type),          pointer       :: optp !< A pointer to the optics
  logical,                    intent(in)    :: two_calls !< If true, call twice, with half of the time step each

  bc%st%ea(:,:,:) = 0.0 ; bc%st%eb(:,:,:) = 0.0
  if (two_calls) then
    ! The first call is the first half step, which does not write out the diagnostics.
    call bulkmixedlayer(bc%st%h, bc%u, bc%v, bc%st%tv, bc%st%fluxes, 0.5*dt_s*fx%US%s_to_T, bc%st%ea, bc%st%eb, &
                        fx%G, fx%GV, fx%US, bc%CS, optp, bc%BLD, bc%Hml, .false., dt_s*fx%US%s_to_T, .false.)
    call bulkmixedlayer(bc%st%h, bc%u, bc%v, bc%st%tv, bc%st%fluxes, 0.5*dt_s*fx%US%s_to_T, bc%st%ea, bc%st%eb, &
                        fx%G, fx%GV, fx%US, bc%CS, optp, bc%BLD, bc%Hml, .false., dt_s*fx%US%s_to_T, .true.)
  else
    call bulkmixedlayer(bc%st%h, bc%u, bc%v, bc%st%tv, bc%st%fluxes, dt_s*fx%US%s_to_T, bc%st%ea, bc%st%eb, &
                        fx%G, fx%GV, fx%US, bc%CS, optp, bc%BLD, bc%Hml, .false.)
  endif
end subroutine run_with_diags

end module MOM_bulk_mixed_layer_diags_tests
