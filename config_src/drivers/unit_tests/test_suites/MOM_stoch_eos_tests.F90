! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the stochastic equation of state, MOM_stoch_eos.
!!
!! The module is off unless it is asked for, and then leaves no trace.  With only the Stanley coefficient, the
!! variance of the subgrid temperature is the coefficient times the square of the temperature differences across a
!! cell, reduced by the ratio of the thinnest to the thickest of the layers around the cell, which is zero next to a
!! wall, so a linear temperature field gives a variance that can be written down.  The temperatures are first
!! filled into vanished layers by an implicit vertical diffusion over the time step, so a vanished layer between
!! two thick ones takes a weighted mean of its own temperature and theirs.  With the coefficient alone the pattern is
!! set at initialization and never advanced.  With the stochastic scheme the pattern starts as the amplitude times
!! the Gaussian random numbers that the same generator gives for the same time and seed, unless it was read from a
!! restart file, is advanced as an AR(1) process whose correlation depends on the speed, and multiplies the variance
!! by exp(a * pattern).  The expected values use the grid metrics and the land masks, so the suite also runs on a
!! grid of rectangular cells with walls on every side.
module MOM_stoch_eos_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging
use MOM_hor_index, only : hor_index_type
use MOM_random, only : PRNG, random_2d_constructor, random_2d_norm
use MOM_grid, only : ocean_grid_type
use MOM_restart, only : MOM_restart_CS, restart_init, restart_end, determine_is_new_run, set_initialized
use MOM_stoch_eos, only : MOM_stoch_eos_CS, MOM_stoch_eos_init, MOM_stoch_eos_run, stoch_EOS_register_restarts
use MOM_stoch_eos, only : post_stoch_EOS_diags, MOM_calc_varT
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, to_string
use MOM_time_manager, only : set_time, set_calendar_type, GREGORIAN
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests

real, parameter :: amplitude = 0.624499 !< The amplitude of the pattern that is built into the module [nondim]
real, parameter :: tfac = 0.27 !< The decorrelation time factor that is built into the module [nondim]
real, parameter :: ti = 0.4 !< The temperature change from cell to cell in x [degC]
real, parameter :: tj = 0.3 !< The temperature change from cell to cell in y [degC]

contains

!> Collect the tests of the stochastic equation of state
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("off by default", test_off), &
    new_unittest("temperature variance of a linear temperature", test_var_linear), &
    new_unittest("temperature variance is limited by thin layers", test_var_thin), &
    new_unittest("temperature variance is limited by thin layers to the north and south", test_var_thin_ns), &
    new_unittest("temperature variance uses temperatures filled into vanished layers", test_var_fill), &
    new_unittest("pattern read from a restart file", test_restart), &
    new_unittest("stochastic pattern", test_stoch) ]
end subroutine collect_tests

!> Collect the test of the diagnostics of the stochastic equation of state
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("stochastic equation of state diagnostics", test_stoch_diags) ]
end subroutine collect_diag_tests

!> Initialize the module with the given parameter lines, and give back the control structure and restart structure
subroutine setup(fx, CS, restart_CS, name, lines, used, restart_file, restored)
  type(test_fixture_type), intent(inout) :: fx !< The test fixture
  type(MOM_stoch_eos_CS), intent(inout) :: CS !< The control structure
  type(MOM_restart_CS), pointer :: restart_CS !< The restart structure
  character(len=*), intent(in) :: name !< A name for the test
  character(len=*), intent(in) :: lines(:) !< Parameter lines
  logical, intent(out) :: used !< True if the module is in use
  character(len=*), optional, intent(in) :: restart_file !< The restart file argument of determine_is_new_run,
                                                         !! 'n' for a new run by default and 'r' for a continuation
  real, optional, intent(in) :: restored !< If present, the pattern is set to this value and marked as initialized
                                         !! before the module is initialized, as though read from a restart file
                                         !! [nondim]
  logical :: new_run

  call set_calendar_type(GREGORIAN) ! The random numbers depend on the date.
  call test_fixture_init(fx, name, lines)
  call restart_init(fx%PF, restart_CS)
  call stoch_EOS_register_restarts(fx%G%HI, fx%PF, CS, restart_CS)
  if (present(restart_file)) then
    new_run = determine_is_new_run(restart_file, "./", fx%G, restart_CS)
  else
    new_run = determine_is_new_run("n", "./", fx%G, restart_CS)
  endif
  if (present(restored)) then
    CS%pattern(:,:) = restored
    call set_initialized(CS%pattern, "stoch_eos_pattern", restart_CS)
  endif
  used = MOM_stoch_eos_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, restart_CS)
end subroutine setup

!> True if all four faces of a tracer cell are open, so that the cell has no land next to it
logical function open_cell(G, i, j)
  type(ocean_grid_type), intent(in) :: G !< The ocean's grid structure
  integer, intent(in) :: i !< The i-index of the cell
  integer, intent(in) :: j !< The j-index of the cell

  open_cell = (G%mask2dCu(I-1,j) > 0.0) .and. (G%mask2dCu(I,j) > 0.0) .and. &
              (G%mask2dCv(i,J-1) > 0.0) .and. (G%mask2dCv(i,J) > 0.0)
end function open_cell

!> Without the coefficient or the stochastic switch, the module is not used and does nothing
subroutine test_off(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(MOM_stoch_eos_CS) :: CS ! The control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart structure
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: u(:,:,:), v(:,:,:) ! The velocities [L T-1 ~> m s-1]
  logical :: used

  call setup(fx, CS, restart_CS, "stoch_eos_off", [character(len=40) :: "STOCH_EOS = False"], used)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    call check(error, .not.used, .true., more="the module is not in use by default")
    call check(error, .not.allocated(CS%pattern), .true., more="no pattern is registered by default")
    ! Without the coefficient, the initialization returns before it allocates the random numbers.
    call check(error, .not.allocated(CS%rgauss), .true., more="no random numbers are allocated at initialization "//&
               "without the coefficient")
    allocate(h(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=GV%m_to_H)
    allocate(u(G%IsdB:G%IedB,G%jsd:G%jed,GV%ke), source=US%m_s_to_L_T)
    allocate(v(G%isd:G%ied,G%JsdB:G%JedB,GV%ke), source=US%m_s_to_L_T)
    call MOM_calc_varT(G, GV, US, h, tv, CS, 100.0 * US%s_to_T)
    call check(error, .not.associated(tv%varT), .true., more="no variance is calculated without the coefficient")
    ! Nothing is allocated for the pattern, so this only checks that the step returns without using it.
    call MOM_stoch_eos_run(G, u, v, 100.0 * US%s_to_T, fx%Time, CS)
    call check(error, .not.allocated(CS%pattern), .true., more="the step does not allocate a pattern")
  end associate
  deallocate(h, u, v)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_off

!> Fill the temperature, salinity and thicknesses of a test
subroutine fill_state(fx, tv, h, thin_i)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  type(thermo_var_ptrs), intent(inout) :: tv !< The thermodynamic state
  real, allocatable, intent(out) :: h(:,:,:) !< The layer thicknesses [H ~> m or kg m-2]
  integer, optional, intent(in) :: thin_i !< If present, the column with half the thickness in the middle row
  integer :: i, j, k

  associate (G => fx%G, GV => fx%GV, US => fx%US)
    allocate(h(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=(100.0 * GV%m_to_H))
    allocate(tv%T(G%isd:G%ied,G%jsd:G%jed,GV%ke), tv%S(G%isd:G%ied,G%jsd:G%jed,GV%ke))
    do k=1,GV%ke ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
      tv%T(i,j,k) = (10.0 + ti * real(i) + tj * real(j)) * US%degC_to_C
      tv%S(i,j,k) = 35.0 * US%ppt_to_S
    enddo ; enddo ; enddo
    if (present(thin_i)) then
      do k=1,GV%ke ; h(thin_i,G%jsd:G%jed,k) = 50.0 * GV%m_to_H ; enddo
    endif
  end associate
end subroutine fill_state

!> A linear temperature field has an exactly known variance, and with the coefficient alone the step leaves the
!! pattern as it was initialized.
subroutine test_var_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(MOM_stoch_eos_CS) :: CS ! The control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart structure
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: u(:,:,:), v(:,:,:) ! The velocities [L T-1 ~> m s-1]
  real, allocatable :: pat0(:,:) ! The pattern after initialization [nondim]
  real :: err_open, err_wall, expect ! The largest errors away from and next to land and the
                                     ! expected variance away from land [C2 ~> degC2]
  integer :: i, j, k, n_open
  logical :: used

  call setup(fx, CS, restart_CS, "stoch_eos_linear", [character(len=40) :: "STANLEY_COEFF = 0.5"], used)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    call check(error, used, .true., more="the module is in use with the Stanley coefficient")
    call check(error, allocated(CS%pattern), .true., more="the pattern is registered for restarts")
    call check(error, .not.CS%use_stoch_eos, .true., more="the stochastic part is off")
    call check_real(error, CS%stanley_coeff, 0.5, thr=0.0, more="the coefficient is read")
    call fill_state(fx, tv, h)
    call MOM_calc_varT(G, GV, US, h, tv, CS, 100.0 * US%s_to_T)
    call check(error, associated(tv%varT), .true., more="the variance is allocated")
    ! Away from land the centered differences in x and y are the changes across a cell, whatever the cell's shape.
    expect = 0.5 * ((ti**2) + (tj**2)) * (US%degC_to_C**2)
    err_open = 0.0 ; err_wall = 0.0 ; n_open = 0
    do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      if (open_cell(G, i, j)) then
        err_open = max(err_open, abs(tv%varT(i,j,k) - expect)) ; n_open = n_open + 1
      else
        err_wall = max(err_wall, abs(tv%varT(i,j,k)))
      endif
    enddo ; enddo ; enddo
    call check(error, n_open > 0, .true., more="some cells have no land next to them")
    call check_real(error, err_open, 0.0, thr=1.0e-12 * expect, more="the variance is the coefficient times the "//&
                    "squared temperature differences away from land")
    call check_real(error, err_wall, 0.0, thr=0.0, more="the variance vanishes in the cells next to the walls")

    ! With the coefficient alone the pattern is set at initialization, and a step with a flow does not change it.
    allocate(pat0(G%isd:G%ied,G%jsd:G%jed))
    allocate(u(G%IsdB:G%IedB,G%jsd:G%jed,GV%ke), source=(2.0 * US%m_s_to_L_T))
    allocate(v(G%isd:G%ied,G%JsdB:G%JedB,GV%ke), source=(1.0 * US%m_s_to_L_T))
    pat0(:,:) = CS%pattern(:,:)
    call check(error, maxval(abs(pat0(G%isc:G%iec,G%jsc:G%jec))) > 0.0, .true., more="the pattern is set at "//&
               "initialization")
    call MOM_stoch_eos_run(G, u, v, 3600.0 * US%s_to_T, set_time(3600), CS)
    call check_real(error, maxval(abs(CS%pattern(G%isc:G%iec,G%jsc:G%jec) - pat0(G%isc:G%iec,G%jsc:G%jec))), &
                    0.0, thr=0.0, more="the pattern is not advanced without the stochastic scheme")
    call check_real(error, maxval(abs(CS%phi(G%isc:G%iec,G%jsc:G%jec))), 0.0, thr=0.0, &
                    more="the correlation keeps its initial value without the stochastic scheme")
  end associate
  deallocate(tv%varT, tv%T, tv%S, h, u, v, pat0)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_var_linear

!> The variance is reduced by the ratio of the thinnest to the thickest layers around a cell
subroutine test_var_thin(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(MOM_stoch_eos_CS) :: CS ! The control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart structure
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real :: full, err, expect ! The variance without thin layers, the largest error and the expected
                            ! variance [C2 ~> degC2]
  integer :: i, j, k, it
  logical :: used

  call setup(fx, CS, restart_CS, "stoch_eos_thin", [character(len=40) :: "STANLEY_COEFF = 2.0"], used)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    it = G%isc + 2
    call fill_state(fx, tv, h, thin_i=it)
    call MOM_calc_varT(G, GV, US, h, tv, CS, 100.0 * US%s_to_T)
    full = 2.0 * ((ti**2) + (tj**2)) * (US%degC_to_C**2)
    ! The cells next to the thin column, and the thin column, have half the variance, and the others are as before.
    err = 0.0 ; j = G%jsc + 1
    do k=1,GV%ke
      do i=G%isc,G%iec
        if (.not.open_cell(G, i, j)) then
          expect = 0.0
        elseif (abs(i - it) <= 1) then
          expect = 0.5 * full
        else
          expect = full
        endif
        err = max(err, abs(tv%varT(i,j,k) - expect))
      enddo
    enddo
    call check_real(error, err, 0.0, thr=1.0e-12 * full, more="the variance is reduced by the thickness ratio")
  end associate
  deallocate(tv%varT, tv%T, tv%S, h)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_var_thin

!> The variance is reduced by a thin cell to the north or the south
subroutine test_var_thin_ns(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(MOM_stoch_eos_CS) :: CS ! The control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart structure
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real :: full, err, expect ! The variance without thin layers, the largest error and the expected
                            ! variance [C2 ~> degC2]
  integer :: i, j, k, i_s, i_n
  logical :: used

  call setup(fx, CS, restart_CS, "stoch_eos_thin_ns", [character(len=40) :: "STANLEY_COEFF = 2.0"], used)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    ! Halve one cell in the southern row and another in the northern row, in different columns, so that each cell
    ! of the middle row above or below one of them has a single thin neighbor, to the south or to the north.
    call fill_state(fx, tv, h)
    i_s = G%isc + 1 ; i_n = G%isc + 2
    do k=1,GV%ke
      h(i_s,G%jsc,k) = 50.0 * GV%m_to_H
      h(i_n,G%jec,k) = 50.0 * GV%m_to_H
    enddo
    call MOM_calc_varT(G, GV, US, h, tv, CS, 100.0 * US%s_to_T)
    full = 2.0 * ((ti**2) + (tj**2)) * (US%degC_to_C**2)
    err = 0.0 ; j = G%jsc + 1
    do k=1,GV%ke
      do i=G%isc,G%iec
        if (.not.open_cell(G, i, j)) then
          expect = 0.0
        elseif ((i == i_s) .or. (i == i_n)) then
          expect = 0.5 * full
        else
          expect = full
        endif
        err = max(err, abs(tv%varT(i,j,k) - expect))
      enddo
    enddo
    call check_real(error, err, 0.0, thr=1.0e-12 * full, more="the variance is reduced by a thin cell to the "//&
                    "north or south")
  end associate
  deallocate(tv%varT, tv%T, tv%S, h)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_var_thin_ns

!> The temperature differences are taken after the temperatures are filled into vanished layers by an implicit
!! vertical diffusion with the diffusivity KD_SMOOTH over the time step.  A vanished layer of thickness h_v between
!! two thick layers of thickness h_k is exchanged with each of them by e = 2 KD_SMOOTH dt / (h_k + h_v), which hardly
!! changes the thick layers, so its temperature becomes (h_v T_v + e (T_above + T_below)) / (h_v + 2 e).
subroutine test_var_fill(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(MOM_stoch_eos_CS) :: CS ! The control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart structure
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real, parameter :: kd = 1.0e-12 ! The smoothing diffusivity that is set [m2 s-1]
  real :: h_v, h_k ! The thicknesses of the vanished and thick layers [H ~> m or kg m-2]
  real :: ent      ! The exchange of the vanished layer with each neighbor [H ~> m or kg m-2]
  real :: dt_s     ! The time step [s]
  real :: grad     ! The temperature change across a cell [degC]
  real :: slope    ! The ratio of the filled temperature gradient in the vanished layer to ti and tj [nondim]
  real :: expect, unfilled, err, err_top ! The expected variance in the vanished layer, its value without the filling,
                                         ! the largest errors in the vanished and top layers [C2 ~> degC2]
  real :: var_n(2) ! The variance in one cell of the vanished layer for the two time steps [C2 ~> degC2]
  integer :: i, j, k, n, kv
  logical :: used

  call setup(fx, CS, restart_CS, "stoch_eos_fill", ([character(len=40) :: "STANLEY_COEFF = 0.5", &
             "KD_SMOOTH = 1.0e-12"]), used)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    ! Layer kv is vanished everywhere and warmer, with three times the gradient of the two layers above it, while the
    ! layers below are uniform, so the filled temperature in layer kv has a gradient that depends on the time step.
    call fill_state(fx, tv, h)
    kv = 3 ; h_v = GV%Angstrom_H ; h_k = 100.0 * GV%m_to_H
    do j=G%jsd,G%jed ; do i=G%isd,G%ied
      grad = ti * real(i) + tj * real(j)
      h(i,j,kv) = h_v
      tv%T(i,j,kv) = (20.0 + 3.0 * grad) * US%degC_to_C
      do k=kv+1,GV%ke ; tv%T(i,j,k) = 4.0 * US%degC_to_C ; enddo
    enddo ; enddo
    unfilled = 0.5 * 9.0 * ((ti**2) + (tj**2)) * (US%degC_to_C**2)
    do n=1,2
      ! The first step makes the exchange half of the vanished thickness, and the second is three times as long.
      dt_s = 2500.0 * real(2*n - 1)
      call MOM_calc_varT(G, GV, US, h, tv, CS, dt_s * US%s_to_T)
      ent = (2.0 * kd * dt_s * (GV%m_to_H**2)) / (h_k + h_v)
      slope = (3.0 * h_v + ent) / (h_v + 2.0 * ent)
      expect = 0.5 * (slope**2) * ((ti**2) + (tj**2)) * (US%degC_to_C**2)
      err = 0.0 ; err_top = 0.0 ; j = G%jsc + 1
      do i=G%isc,G%iec ; if (open_cell(G, i, j)) then
        err = max(err, abs(tv%varT(i,j,kv) - expect))
        err_top = max(err_top, abs(tv%varT(i,j,1) - 0.5 * ((ti**2) + (tj**2)) * (US%degC_to_C**2)))
      endif ; enddo
      var_n(n) = tv%varT(G%isc+1,j,kv)
      ! The neglected changes of the thick layers are of relative size ent / h_k, about 1e-12 here.
      call check_real(error, err, 0.0, thr=1.0e-10 * expect, more="the variance in the vanished layer uses the "//&
                      "filled temperatures for step "//to_string(n))
      call check_real(error, err_top, 0.0, thr=1.0e-10 * expect, more="the variance in the thick top layer is not "//&
                      "changed by the filling for step "//to_string(n))
      call check(error, abs(var_n(n) - unfilled) > 0.1 * unfilled, .true., more="the filled variance differs from "//&
                 "the variance without the filling for step "//to_string(n))
    enddo
    call check(error, abs(var_n(2) - var_n(1)) > 0.1 * var_n(1), .true., more="the filled variance changes with "//&
               "the time step")
  end associate
  deallocate(tv%varT, tv%T, tv%S, h)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_var_fill

!> A pattern that is read from a restart file is kept, unless the run is a new one, while a new run or a pattern
!! that was not read starts from the random numbers.
subroutine test_restart(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(MOM_stoch_eos_CS), allocatable :: CS ! The control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart structure
  type(PRNG) :: rn ! An independent generator of random numbers
  real, allocatable :: g0(:,:) ! The random numbers for the initial time [nondim]
  real, parameter :: restored = 0.25 ! The pattern that is read from the restart file [nondim]
  real :: err, expect ! The largest error and the expected pattern [nondim]
  character(len=1), parameter :: rfile(3) = ['r', 'n', 'r'] ! The restart file arguments of the three cases
  logical, parameter :: read_pat(3) = [.true., .true., .false.] ! True if the pattern is read in each case
  character(len=40), parameter :: what(3) = [character(len=40) :: "is kept when read and continuing", &
      "is reset for a new run", "is set when it was not read"] ! The descriptions of the three cases
  integer :: i, j, n
  logical :: used

  do n=1,3
    allocate(CS)
    if (read_pat(n)) then
      call setup(fx, CS, restart_CS, "stoch_eos_restart"//to_string(n), ([character(len=40) :: &
                 "STANLEY_COEFF = 0.5"]), used, restart_file=rfile(n), restored=restored)
    else
      call setup(fx, CS, restart_CS, "stoch_eos_restart"//to_string(n), ([character(len=40) :: &
                 "STANLEY_COEFF = 0.5"]), used, restart_file=rfile(n))
    endif
    associate (G => fx%G)
      allocate(g0(G%isd:G%ied,G%jsd:G%jed))
      call random_2d_constructor(rn, G%HI, fx%Time, 0)
      call random_2d_norm(rn, G%HI, g0)
      err = 0.0
      do j=G%jsc,G%jec ; do i=G%isc,G%iec
        expect = amplitude * g0(i,j)
        if (n == 1) expect = restored
        err = max(err, abs(CS%pattern(i,j) - expect))
      enddo ; enddo
      call check_real(error, err, 0.0, thr=1.0e-14, more="the pattern "//trim(what(n)))
      deallocate(g0)
    end associate
    deallocate(CS)
    call restart_end(restart_CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_restart

!> The pattern of the stochastic equation of state starts from the random numbers, is advanced with a correlation
!! that depends on the speed, and multiplies the variance.
subroutine stoch_checks(error, post)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  logical, intent(in) :: post !< If true, post the diagnostics

  type(test_fixture_type) :: fx ! The test fixture
  type(MOM_stoch_eos_CS) :: CS ! The control structure
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart structure
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(PRNG) :: rn ! An independent generator of random numbers
  real, allocatable :: h(:,:,:) ! The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: u(:,:,:), v(:,:,:) ! The velocities [L T-1 ~> m s-1]
  real, allocatable :: g1(:,:), g2(:,:) ! Random numbers or a copy of the pattern [nondim]
  real, allocatable :: var0(:,:,:) ! The variance without the stochastic scheme [C2 ~> degC2]
  real :: dt   ! The time step [T ~> s]
  real :: u0, v0 ! The uniform velocities [L T-1 ~> m s-1]
  real :: ubar, vbar ! The expected velocities averaged to a tracer cell [L T-1 ~> m s-1]
  real :: phi, expect, err_pat, err_phi, a_st ! The expected correlation and pattern, their errors and the exponent
                                              ! of the pattern in the variance [nondim]
  real :: err_var ! The largest error in the variance [C2 ~> degC2]
  real :: l2inv ! The inverse square of the grid scale [L-2 ~> m-2]
  integer :: i, j, k, seed
  logical :: used

  seed = 7
  call setup(fx, CS, restart_CS, "stoch_eos_stoch", [character(len=40) :: "STOCH_EOS = True", &
             "STANLEY_COEFF = 0.5", "STANLEY_A = 0.8", "SEED_STOCH_EOS = 7"], used)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    a_st = 0.8
    call check(error, used, .true., more="the module is in use with STOCH_EOS")
    call check(error, CS%use_stoch_eos, .true., more="the stochastic part is on")
    allocate(g1(G%isd:G%ied,G%jsd:G%jed), g2(G%isd:G%ied,G%jsd:G%jed))
    call random_2d_constructor(rn, G%HI, fx%Time, seed)
    call random_2d_norm(rn, G%HI, g1)
    err_pat = 0.0
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      err_pat = max(err_pat, abs(CS%pattern(i,j) - amplitude * g1(i,j)))
    enddo ; enddo
    call check_real(error, err_pat, 0.0, thr=1.0e-14, more="the pattern starts as the amplitude times the random "//&
                    "numbers")
    call check(error, maxval(abs(CS%pattern(G%isc:G%iec,G%jsc:G%jec))) > 0.0, .true., more="the pattern is not zero")
    call check_real(error, CS%l2_inv(G%isc,G%jsc) * (G%dxT(G%isc,G%jsc)**2 + G%dyT(G%isc,G%jsc)**2), 1.0, &
                    thr=1.0e-14, more="l2_inv is the inverse of the squared grid scale")

    ! Advance the pattern with a uniform flow of 2 m/s eastward and 1 m/s northward over 10 hours, at a later time.
    ! The velocities on closed faces are not used, so the averaged velocities are halved next to the walls.
    u0 = 2.0 * US%m_s_to_L_T ; v0 = 1.0 * US%m_s_to_L_T
    allocate(u(G%IsdB:G%IedB,G%jsd:G%jed,GV%ke), source=u0)
    allocate(v(G%isd:G%ied,G%JsdB:G%JedB,GV%ke), source=v0)
    dt = 36000.0 * US%s_to_T
    err_phi = 0.0 ; err_pat = 0.0
    g1(:,:) = CS%pattern(:,:)
    call MOM_stoch_eos_run(G, u, v, dt, set_time(3600), CS)
    call random_2d_constructor(rn, G%HI, set_time(3600), seed)
    call random_2d_norm(rn, G%HI, g2)
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      l2inv = 1.0 / ((G%dxT(i,j)**2) + (G%dyT(i,j)**2))
      ubar = 0.5 * u0 * (G%mask2dCu(I-1,j) + G%mask2dCu(I,j))
      vbar = 0.5 * v0 * (G%mask2dCv(i,J-1) + G%mask2dCv(i,J))
      phi = exp(-(dt * tfac) * sqrt(((ubar**2) + (vbar**2)) * l2inv))
      expect = phi * g1(i,j) + amplitude * sqrt(1.0 - phi**2) * g2(i,j)
      err_phi = max(err_phi, abs(CS%phi(i,j) - phi))
      err_pat = max(err_pat, abs(CS%pattern(i,j) - expect))
    enddo ; enddo
    call check_real(error, err_phi, 0.0, thr=1.0e-14, more="the correlation is exp(-dt*tfac*speed/scale)")
    call check_real(error, err_pat, 0.0, thr=1.0e-14, more="the pattern is advanced as an AR(1) process")
    call check(error, CS%phi(G%isc,G%jsc) < 1.0 .and. CS%phi(G%isc,G%jsc) > 0.5, .true., &
               more="the correlation is between 0.5 and 1 for this speed")
    call check(error, CS%phi(G%isc,G%jsc) > CS%phi(G%isc,G%jsc+1), .true., &
               more="the correlation is larger next to the southern wall, where the flow is slower")

    ! The variance of the stochastic case is the variance of the case without the scheme, times exp(a*pattern).
    call fill_state(fx, tv, h)
    allocate(var0(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=0.0)
    CS%use_stoch_eos = .false.
    call MOM_calc_varT(G, GV, US, h, tv, CS, 100.0 * US%s_to_T)
    var0(:,:,:) = tv%varT(:,:,:)
    CS%use_stoch_eos = .true.
    deallocate(tv%varT) ; nullify(tv%varT)
    call MOM_calc_varT(G, GV, US, h, tv, CS, 100.0 * US%s_to_T)
    err_var = 0.0
    do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      err_var = max(err_var, abs(tv%varT(i,j,k) - exp(a_st * CS%pattern(i,j)) * var0(i,j,k)))
    enddo ; enddo ; enddo
    call check_real(error, err_var, 0.0, thr=1.0e-14 * maxval(var0), more="the variance is multiplied by "//&
                    "exp(a*pattern)")
    call check(error, maxval(var0(G%isc:G%iec,G%jsc:G%jec,:)) > 0.0, .true., more="the variance is not zero")
    if (post) then
      call enable_averaging(1.0, fx%Time, fx%diag)
      call post_stoch_EOS_diags(CS, tv, fx%diag)
      call disable_averaging(fx%diag)
    endif
    ! A flow only through the closed faces is not used, so it leaves the pattern unchanged, whatever the random
    ! numbers.
    u(:,:,:) = 0.0 ; v(:,:,:) = 0.0
    do k=1,GV%ke
      do j=G%jsd,G%jed ; do I=G%IsdB,G%IedB
        if (G%mask2dCu(I,j) == 0.0) u(I,j,k) = 5.0 * US%m_s_to_L_T
      enddo ; enddo
      do J=G%JsdB,G%JedB ; do i=G%isd,G%ied
        if (G%mask2dCv(i,J) == 0.0) v(i,J,k) = 5.0 * US%m_s_to_L_T
      enddo ; enddo
    enddo
    g1(:,:) = CS%pattern(:,:)
    call MOM_stoch_eos_run(G, u, v, dt, set_time(7200), CS)
    call check_real(error, maxval(abs(CS%pattern(G%isc:G%iec,G%jsc:G%jec) - g1(G%isc:G%iec,G%jsc:G%jec))), 0.0, &
                    thr=1.0e-14, more="the pattern does not change without flow through open faces")
    call check_real(error, minval(CS%phi(G%isc:G%iec,G%jsc:G%jec)), 1.0, thr=0.0, &
                    more="the correlation is one without flow through open faces")
  end associate
  deallocate(tv%varT, tv%T, tv%S, h, u, v, g1, g2, var0)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine stoch_checks

!> The stochastic pattern
subroutine test_stoch(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call stoch_checks(error, .false.)
end subroutine test_stoch

!> The stochastic pattern with diagnostics requested and posted
subroutine test_stoch_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call stoch_checks(error, .true.)
end subroutine test_stoch_diags

end module MOM_stoch_eos_tests
