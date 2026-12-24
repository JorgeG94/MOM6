! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the registration, initialization and restarts of the streaming band-pass filters in
!! MOM_streaming_filter, with the fixture.
!!
!! The filters are registered on the shared grid of the fixture and their parameters are read from a parameter
!! file, with the restart registry that the registration requires.  The control structure is compared in MKS
!! units, so that running the suite with dimensional rescaling tests that the frequencies are rescaled as
!! documented, and the first step of a filter that was set up this way is compared with the recurrence of
!! the filter that is written by hand in MOM_streaming_filter_tests.  The state of the filters is written to a
!! restart file and read back into filters that are registered with a second registry.
!!
!! Three groups of tests fail on purpose because of problems in the source, each in a driver of its own:
!! the frequencies that are looked up are not rescaled (issue #82, test_MOM_streaming_filter_lookup_rescaled), a
!! restarted run skips a step of the filters (#320, test_MOM_streaming_filter_restart), and the
!! restart file holds the state of the filters in the internal units of the model (#321,
!! test_MOM_streaming_filter_units_rescaled).
module MOM_streaming_filter_init_tests

use MOM_io_tests, only : read_raw
use MOM_restart, only : MOM_restart_CS, restart_init, restart_end, register_restart_field
use MOM_restart, only : save_restart, restore_state, query_initialized
use MOM_streaming_filter, only : Filt_register, Filt_init, Filt_accum, Filter_CS
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, check_int_array, remove_file
use MOM_time_manager, only : time_type, set_time
use MOM_tidal_forcing, only : tidal_frequency
use testdrive, only : error_type, new_unittest, unittest_type, to_string

implicit none ; private

public :: collect_tests, collect_lookup_tests, collect_restart_tests, collect_units_tests

contains

!> Collect the tests that do not depend on the way the frequencies of tidal constituents are looked up.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("registration on each grid", test_register), &
    new_unittest("filter parameters are read and rescaled", test_params), &
    new_unittest("first step of an initialized filter", test_first_step), &
    new_unittest("filter equations from a nonzero state", test_nonzero_state), &
    new_unittest("state of h, u and v filters through a restart file", test_restart_roundtrip) ]
end subroutine collect_tests

!> Collect the test of the frequencies of the filters that are looked up from the names of the tidal constituents.
!! Filt_init stores the looked-up frequencies, which are in rad s-1, without the factor US%T_to_s that the scale
!! argument of get_param applies to the frequencies that are given (issue #82).  So the test passes without
!! dimensional rescaling, in the driver test_MOM_streaming_filter_lookup, and fails on purpose with it, in the
!! driver test_MOM_streaming_filter_lookup_rescaled.  Once #82 is fixed, the test can move to collect_tests.
subroutine collect_lookup_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("filter frequencies that are looked up", test_lookup) ]
end subroutine collect_lookup_tests

!> Collect the test that a run that is restarted halfway gives the same filters as a run without a restart.  It
!! fails on purpose, in the driver test_MOM_streaming_filter_restart, until #320 is fixed.
subroutine collect_restart_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("a restarted run matches a continuous run", test_restart_continuity) ]
end subroutine collect_restart_tests

!> Collect the test that the restart file holds the state of the filters in MKS units.  It fails on purpose with
!! dimensional rescaling, in the driver test_MOM_streaming_filter_units_rescaled, until #321
!! is fixed, and passes trivially without rescaling.
subroutine collect_units_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("the restart file holds the filtered velocities in m s-1", test_restart_units) ]
end subroutine collect_units_tests

!> Registration of nf filters on the grid location 'h', 'u' or 'v' sets the bounds of the arrays to the bounds
!! of the data domain at that location, which is one larger at the lower side of velocity points on the
!! symmetric grid of the fixture, and the arrays start at zero.
subroutine test_register(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(MOM_restart_CS), pointer :: restart_CS ! The restart registry
  type(Filter_CS) :: CS ! The control structure of the filters
  character(len=1) :: grids(3) ! The grid locations
  integer :: expected(4, 3) ! The expected bounds is, ie, js, je of each grid
  integer :: n

  call test_fixture_init(fx, "filter_register")
  nullify(restart_CS)
  call restart_init(fx%PF, restart_CS, restart_root="filter_register")
  grids = ["h", "u", "v"]
  expected(:,1) = [fx%G%isd, fx%G%ied, fx%G%jsd, fx%G%jed]
  expected(:,2) = [fx%G%IsdB, fx%G%IedB, fx%G%jsd, fx%G%jed]
  expected(:,3) = [fx%G%isd, fx%G%ied, fx%G%JsdB, fx%G%JedB]
  do n=1,3
    call Filt_register(2, "var"//grids(n), grids(n), fx%G%HI, CS, restart_CS)
    call check(error, CS%nf, 2, more="number of filters on grid "//grids(n))
    call check(error, trim(CS%key), "var"//grids(n), more="key on grid "//grids(n))
    call check_int_array(error, [CS%is, CS%ie, CS%js, CS%je], expected(:,n), more="bounds on grid "//grids(n))
    call check_int_array(error, [size(CS%s1,1), size(CS%s1,2), size(CS%s1,3)], &
                         [expected(2,n)-expected(1,n)+1, expected(4,n)-expected(3,n)+1, 2], &
                         more="size of the dummy variable on grid "//grids(n))
    call check_int_array(error, [lbound(CS%u1,1), lbound(CS%u1,2), ubound(CS%u1,1), ubound(CS%u1,2)], &
                         [expected(1,n), expected(3,n), expected(2,n), expected(4,n)], &
                         more="bounds of the output on grid "//grids(n))
    call check_real(error, maxval(abs(CS%s1)) + maxval(abs(CS%u1)), 0.0, thr=0.0, &
                    more="the state is zero on grid "//grids(n))
    deallocate(CS%s1, CS%u1)
  enddo
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_register

!> Set up filters with the parameters of a test on an h-point grid, with the restart registry.
subroutine begin(fx, CS, restart_CS, name, params, nf)
  type(test_fixture_type),       intent(inout) :: fx      !< The model setup
  type(Filter_CS),               intent(out)   :: CS      !< The control structure of the filters
  type(MOM_restart_CS), pointer                :: restart_CS !< The restart registry
  character(len=*),              intent(in)    :: name    !< The name of the test
  character(len=*),              intent(in)    :: params(:) !< The parameters of the test
  integer,                       intent(in)    :: nf      !< The number of filters

  call test_fixture_init(fx, name, params)
  nullify(restart_CS)
  call restart_init(fx%PF, restart_CS, restart_root=name)
  call Filt_register(nf, "ssh", "h", fx%G%HI, CS, restart_CS)
  call Filt_init(fx%PF, fx%US, CS, restart_CS)
end subroutine begin

!> The names, target frequencies in rad s-1 and bandwidths are read for each filter, and the frequencies are
!! in units of inverse time.  A filter that is named after a tidal constituent, here M2, uses the frequency that
!! is given for it in place of that of the constituent (1.405e-4 rad s-1 for M2).
subroutine test_params(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(MOM_restart_CS), pointer :: restart_CS ! The restart registry
  type(Filter_CS) :: CS ! The control structure of the filters

  call begin(fx, CS, restart_CS, "filter_params", [character(len=60) :: 'FILTER_NAMES = "AA BB M2"', &
             'FILTER_AA_OMEGA = 1.5e-4', 'FILTER_AA_ALPHA = 0.25', 'FILTER_BB_OMEGA = 7.0e-5', &
             'FILTER_BB_ALPHA = 0.5', 'FILTER_M2_OMEGA = 1.0e-4', 'FILTER_M2_ALPHA = 0.3'], 3)
  call check(error, CS%filter_names(1) == "AA" .and. CS%filter_names(2) == "BB" .and. CS%filter_names(3) == "M2", &
             .true., more="filter names")
  call check_real(error, CS%filter_omega(1) * fx%US%s_to_T, 1.5e-4, rel=.true., thr=1.0e-12, &
                  more="FILTER_AA_OMEGA [rad s-1]")
  call check_real(error, CS%filter_omega(2) * fx%US%s_to_T, 7.0e-5, rel=.true., thr=1.0e-12, &
                  more="FILTER_BB_OMEGA [rad s-1]")
  call check_real(error, CS%filter_omega(3) * fx%US%s_to_T, 1.0e-4, rel=.true., thr=1.0e-12, &
                  more="FILTER_M2_OMEGA, given for a tidal constituent [rad s-1]")
  call check_real_array(error, CS%filter_alpha, [0.25, 0.5, 0.3], more="filter bandwidths")
  call check_real(error, CS%old_time, -1.0, more="the filters have not been stepped")
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_params

!> The first step of a filter has the state s1 and u1 equal to zero, so with time step dt and an input u, c1 = w dt,
!! s1 = c1 u1 = 0 and u1 = c1 alpha u, where w is the frequency of the filter that was read.  The first call
!! only sets the time of the filter, so there is no change until the next call.
subroutine test_first_step(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(MOM_restart_CS), pointer :: restart_CS ! The restart registry
  type(Filter_CS), target :: CS ! The control structure of the filters
  real, allocatable :: u(:,:) ! The input field [A]
  real, dimension(:,:,:), pointer :: u1 ! The output of the filters [A]
  real :: w(2), alpha(2) ! The frequencies [rad s-1] and bandwidths [nondim] of the filters
  real :: dt ! The time step [s]
  real :: max_err ! The largest difference from the expected output over all points and filters [A]
  integer :: i, j, k

  call begin(fx, CS, restart_CS, "filter_step", [character(len=60) :: 'FILTER_NAMES = "AA BB"', &
             'FILTER_AA_OMEGA = 1.5e-4', 'FILTER_AA_ALPHA = 0.25', 'FILTER_BB_OMEGA = 7.0e-5', &
             'FILTER_BB_ALPHA = 0.5'], 2)
  allocate(u(CS%is:CS%ie,CS%js:CS%je))
  do j=CS%js,CS%je ; do i=CS%is,CS%ie ; u(i,j) = 1.0 + (0.5 * i) - (0.25 * j) ; enddo ; enddo
  dt = 600.0 ; w = [1.5e-4, 7.0e-5] ; alpha = [0.25, 0.5]
  nullify(u1)
  call Filt_accum(u, u1, set_time(0), fx%US, CS)
  call check_real(error, maxval(abs(u1)), 0.0, thr=0.0, more="no change at the first call")
  call Filt_accum(u, u1, set_time(nint(dt)), fx%US, CS)
  call check(error, associated(u1, CS%u1), .true., more="the output is the state of the filters")
  max_err = 0.0
  do k=1,2 ; do j=CS%js,CS%je ; do i=CS%is,CS%ie
    max_err = max(max_err, abs(u1(i,j,k) - (w(k) * dt * alpha(k) * u(i,j))))
  enddo ; enddo ; enddo
  call check_real(error, max_err, 0.0, thr=1.0e-12, &
                  more="largest error of u1 after one step, over all points and both filters")
  call check_real(error, maxval(abs(CS%s1)), 0.0, thr=0.0, more="s1 is zero after the first step, as u1 was zero")
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_first_step

!> A filter whose state variables s1 and u1 are set to nonzero values before Filt_init is called keeps that state,
!! and its first step follows the filter equations from that state:
!! s1 = c1 u1 + s1 and u1 = -c1 (s1 - alpha u) + c2 u1 with c1 = w dt and c2 = 1 - alpha c1.
!! Filt_init leaves the state as it is, whether or not it is marked as read from a restart file (it only uses
!! query_initialized to choose the text of a message), so this tests the filter equations from a nonzero state and
!! not the restart, which is tested by test_restart_roundtrip and test_restart_continuity.
subroutine test_nonzero_state(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(MOM_restart_CS), pointer :: restart_CS ! The restart registry
  type(Filter_CS), target :: CS ! The control structure of the filters
  real, allocatable :: u(:,:) ! The input field [A]
  real, dimension(:,:,:), pointer :: u1 ! The output of the filters [A]
  real :: w(2), alpha(2) ! The frequencies [rad s-1] and bandwidths [nondim]
  real :: s0, u0, s_new, u_new ! The initial state and the expected new state [A]
  real :: c1, c2 ! The coefficients of the filter equations [nondim]
  real :: dt ! The time step [s]
  real :: err_s, err_u ! The largest differences from the expected state over all points and filters [A]
  integer :: i, j, k

  call test_fixture_init(fx, "filter_nonzero", [character(len=60) :: 'FILTER_NAMES = "AA BB"', &
             'FILTER_AA_OMEGA = 1.5e-4', 'FILTER_AA_ALPHA = 0.25', 'FILTER_BB_OMEGA = 7.0e-5', &
             'FILTER_BB_ALPHA = 0.5'])
  nullify(restart_CS)
  call restart_init(fx%PF, restart_CS, restart_root="filter_nonzero")
  call Filt_register(2, "ssh", "h", fx%G%HI, CS, restart_CS)
  do k=1,2 ; do j=CS%js,CS%je ; do i=CS%is,CS%ie
    CS%s1(i,j,k) = 0.3 + (0.01 * i) + (0.1 * k) ; CS%u1(i,j,k) = 0.7 - (0.02 * j) + (0.05 * k)
  enddo ; enddo ; enddo
  call Filt_init(fx%PF, fx%US, CS, restart_CS)
  allocate(u(CS%is:CS%ie,CS%js:CS%je))
  do j=CS%js,CS%je ; do i=CS%is,CS%ie ; u(i,j) = 1.0 + (0.5 * i) - (0.25 * j) ; enddo ; enddo
  dt = 600.0 ; w = [1.5e-4, 7.0e-5] ; alpha = [0.25, 0.5]
  nullify(u1)
  call Filt_accum(u, u1, set_time(0), fx%US, CS)
  call check_real(error, CS%s1(CS%is,CS%js,1), 0.3 + (0.01 * CS%is) + 0.1, thr=0.0, &
                  more="s1 kept by Filt_init and the first call")
  call Filt_accum(u, u1, set_time(nint(dt)), fx%US, CS)
  err_s = 0.0 ; err_u = 0.0
  do k=1,2 ; do j=CS%js,CS%je ; do i=CS%is,CS%ie
    s0 = 0.3 + (0.01 * i) + (0.1 * k) ; u0 = 0.7 - (0.02 * j) + (0.05 * k)
    c1 = w(k) * dt ; c2 = 1.0 - (alpha(k) * c1)
    s_new = (c1 * u0) + s0
    u_new = (-c1 * (s_new - (alpha(k) * u(i,j)))) + (c2 * u0)
    err_s = max(err_s, abs(CS%s1(i,j,k) - s_new)) ; err_u = max(err_u, abs(u1(i,j,k) - u_new))
  enddo ; enddo ; enddo
  call check_real(error, err_s, 0.0, thr=1.0e-13, more="largest error of s1 after one step from a nonzero state")
  call check_real(error, err_u, 0.0, thr=1.0e-13, more="largest error of u1 after one step from a nonzero state")
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_nonzero_state

!> A value that differs with the point, the filter, the variable (1 for s1, 2 for u1) and the grid location
!! (1 to 3 for h, u and v) [a]
real function pattern(i, j, k, var, grid)
  integer, intent(in) :: i    !< The zonal index
  integer, intent(in) :: j    !< The meridional index
  integer, intent(in) :: k    !< The filter
  integer, intent(in) :: var  !< The variable, 1 for s1 and 2 for u1
  integer, intent(in) :: grid !< The grid location, 1 to 3 for h, u and v

  ! i + 11*j is distinct for the at most 9 values of i in the data domain, and its magnitude is below 100.
  pattern = 0.01 * real(i + 11*j) + real(k) + 10.0 * real(var) + 100.0 * real(grid)
end function pattern

!> Set the state of filters, data domain included, to the pattern times a factor
subroutine fill_filter(CS, grid, scale)
  type(Filter_CS), intent(inout) :: CS    !< The control structure of the filters
  integer,         intent(in)    :: grid  !< The grid location, 1 to 3 for h, u and v
  real,            intent(in)    :: scale !< A factor from the units of the pattern to those of the filters [A a-1]
  integer :: i, j, k

  do k=1,CS%nf ; do j=CS%js,CS%je ; do i=CS%is,CS%ie
    CS%s1(i,j,k) = scale * pattern(i, j, k, 1, grid) ; CS%u1(i,j,k) = scale * pattern(i, j, k, 2, grid)
  enddo ; enddo ; enddo
end subroutine fill_filter

!> The number of values of s1 and u1 in the computational domain at which two sets of filters differ
integer function n_differ(A, B, r)
  type(Filter_CS), intent(in) :: A    !< The first set of filters
  type(Filter_CS), intent(in) :: B    !< The second set of filters, with the same bounds
  integer,         intent(in) :: r(4) !< The first and last indices in i and then j of the computational domain

  n_differ = count(A%s1(r(1):r(2),r(3):r(4),:) /= B%s1(r(1):r(2),r(3):r(4),:)) + &
             count(A%u1(r(1):r(2),r(3):r(4),:) /= B%u1(r(1):r(2),r(3):r(4),:))
end function n_differ

!> Check that a restart file holds the variables s1 and u1 of the filters of a variable under their names, with the
!! sizes of the computational domain, two filters and a time level, and with the values of the pattern, in the units
!! of the pattern.
subroutine check_file_state(error, fn, key, grid, r, thr, note)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: fn   !< The name of the restart file
  character(len=*), intent(in) :: key  !< The name of the filtered variable
  integer,          intent(in) :: grid !< The grid location, 1 to 3 for h, u and v
  integer,          intent(in) :: r(4) !< The first and last indices in i and then j of the computational domain
  real,             intent(in) :: thr  !< The tolerance for differences from the pattern [a]
  character(len=*), intent(in) :: note !< A note added to the message of a failure
  real, allocatable :: values(:)   ! The values of a variable in the file [a]
  real, allocatable :: expected(:) ! The values expected in the file [a]
  integer, allocatable :: dims(:)  ! The sizes of the dimensions of a variable in the file
  character(len=2), parameter :: names(2) = ["s1", "u1"] ! The names of the state variables
  integer :: i, j, k, m, v

  do v=1,2
    allocate(expected(2 * (r(2) - r(1) + 1) * (r(4) - r(3) + 1)))
    m = 0
    do k=1,2 ; do j=r(3),r(4) ; do i=r(1),r(2)
      m = m + 1 ; expected(m) = pattern(i, j, k, v, grid)
    enddo ; enddo ; enddo
    call read_raw(fn, "Filter_"//trim(key)//"_"//names(v), values, dims)
    call check_int_array(error, dims, [r(2) - r(1) + 1, r(4) - r(3) + 1, 2, 1], &
                         more="sizes of Filter_"//trim(key)//"_"//names(v)//" in "//fn)
    call check_real_array(error, values, expected, thr=thr, &
                          more="values of Filter_"//trim(key)//"_"//names(v)//" in "//fn//note)
    deallocate(expected)
  enddo
end subroutine check_file_state

!> The state s1 and u1 of filters on h, u and v points, with values that differ by point, filter, variable and grid,
!! is written to one restart file and read back into filters that are registered with a second registry, as in a
!! restarted run.  The values in the computational domain are restored bitwise.
subroutine test_restart_roundtrip(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(MOM_restart_CS), pointer :: rcs_save, rcs_read ! The restart registries of the two runs
  type(Filter_CS) :: F_save(3), F_read(3) ! The filters on h, u and v points of the two runs
  real, allocatable, target :: sfc_save(:,:), sfc_read(:,:) ! A field without extra axes [a]
  type(time_type) :: t_read ! The time in the restart file
  character(len=*), parameter :: fn = "filter_roundtrip.nc" ! The restart file
  character(len=3), parameter :: keys(3) = ["ssh", "ubt", "vbt"] ! The names of the filtered variables
  character(len=1), parameter :: grids(3) = ["h", "u", "v"] ! The grid locations
  integer :: r(4, 3) ! The computational domain of each grid location
  integer :: n

  call test_fixture_init(fx, "filter_roundtrip")
  call remove_file(fn)
  r(:,1) = [fx%G%isc, fx%G%iec, fx%G%jsc, fx%G%jec]
  r(:,2) = [fx%G%IscB, fx%G%IecB, fx%G%jsc, fx%G%jec]
  r(:,3) = [fx%G%isc, fx%G%iec, fx%G%JscB, fx%G%JecB]
  allocate(sfc_save(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=5.0)
  allocate(sfc_read(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)

  nullify(rcs_save, rcs_read)
  call restart_init(fx%PF, rcs_save, restart_root="filter_roundtrip")
  ! In the model other restart fields, without extra axes, are registered with the filters.  save_restart stops
  ! with "Unable to find a match for dimension n_filters for variable Filter_ssh_s1" if such a field is registered
  ! after the filters, whose fields have the extra axis n_filters (#298).  So that this test can run, the field
  ! without extra axes is registered first.  This is a workaround, not the intended behavior.
  call register_restart_field(sfc_save, "filter_sfc_field", .false., rcs_save, units="1", hor_grid='h', z_grid='1')
  do n=1,3
    call Filt_register(2, keys(n), grids(n), fx%G%HI, F_save(n), rcs_save)
    call fill_filter(F_save(n), n, 1.0)
  enddo
  call save_restart('./', set_time(0, 1), fx%G, rcs_save, GV=fx%GV)
  ! The file holds each variable under its own name, with an axis for the filters.  A round trip alone would not
  ! notice if s1 and u1 were written under each other's names, as they would be read back the same way.  These
  ! filters are not told the units of the filtered variables, which are set to the pattern with a factor of 1, so
  ! the file holds the values of the pattern.
  do n=1,3
    call check_file_state(error, fn, keys(n), n, r(:,n), 0.0, "")
  enddo

  call restart_init(fx%PF, rcs_read, restart_root="filter_roundtrip")
  call register_restart_field(sfc_read, "filter_sfc_field", .false., rcs_read, units="1", hor_grid='h', z_grid='1')
  do n=1,3
    call Filt_register(2, keys(n), grids(n), fx%G%HI, F_read(n), rcs_read)
  enddo
  call restore_state('r', './', t_read, fx%G, rcs_read)
  do n=1,3
    call check(error, n_differ(F_save(n), F_read(n), r(:,n)), 0, &
               more="restored values of s1 and u1 that differ from the saved ones on grid "//grids(n))
    call check(error, query_initialized(F_read(n)%s1, "Filter_"//keys(n)//"_s1", rcs_read) .and. &
                      query_initialized(F_read(n)%u1, "Filter_"//keys(n)//"_u1", rcs_read), .true., &
               more="s1 and u1 are found in the restart file on grid "//grids(n))
  enddo
  call check(error, count(sfc_read(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) /= 5.0), 0, &
             more="restored values of the field without extra axes that differ from the saved ones")

  call restart_end(rcs_save) ; call restart_end(rcs_read)
  call remove_file(fn)
  call test_fixture_end(fx)
end subroutine test_restart_roundtrip

!> The input of the filters in test_restart_continuity at step n, which varies in time and space [A]
subroutine continuity_input(u, CS, n, dt)
  real, allocatable, intent(inout) :: u(:,:) !< The input of the filters [A]
  type(Filter_CS),   intent(in)    :: CS     !< The control structure of the filters
  integer,           intent(in)    :: n      !< The step
  real,              intent(in)    :: dt     !< The time step [s]
  real, parameter :: w0 = 1.4e-4 ! The frequency of the input [rad s-1]
  integer :: i, j

  do j=CS%js,CS%je ; do i=CS%is,CS%ie
    u(i,j) = (cos(w0 * dt * real(n)) * (1.0 + (0.1 * i))) + (0.05 * j)
  enddo ; enddo
end subroutine continuity_input

!> A run of 8 steps of the filters, with a call to Filt_accum at the start of each step at times 0 to 8 dt, is
!! compared with a run that is restarted halfway, as the model does it: the first part calls Filt_accum at times 0
!! to 4 dt and writes the restart file at 4 dt; the second part registers the filters with a new registry, reads
!! the restart file, calls Filt_init and then Filt_accum at times 5 dt to 8 dt.  The filters must end with the same
!! state, bitwise.  As the time of the last step, old_time, is not in the restart file, the first call after the
!! restart only sets it and skips a step (#320), so this test fails on purpose.
subroutine test_restart_continuity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(MOM_restart_CS), pointer :: rcs_cont, rcs_first, rcs_second ! The restart registries of the runs
  type(Filter_CS), target :: F_cont, F_first, F_second ! The filters of the continuous run and of the two parts
  real, dimension(:,:,:), pointer :: u1 ! The output of the filters [A]
  real, allocatable :: u(:,:) ! The input field [A]
  type(time_type) :: t_read ! The time in the restart file
  character(len=*), parameter :: fn = "filter_restarted.nc" ! The restart file
  character(len=*), parameter :: params(5) = [character(len=40) :: 'FILTER_NAMES = "AA BB"', &
      'FILTER_AA_OMEGA = 1.5e-4', 'FILTER_AA_ALPHA = 0.25', 'FILTER_BB_OMEGA = 7.0e-5', 'FILTER_BB_ALPHA = 0.5']
  integer, parameter :: n_steps = 8 ! The number of steps of the continuous run
  integer, parameter :: idt = 600 ! The time step [s]
  real :: max_diff ! The largest difference between the outputs of the two runs [A]
  integer :: r(4) ! The computational domain
  integer :: n

  call test_fixture_init(fx, "filter_restarted", params)
  call remove_file(fn)
  r = [fx%G%isc, fx%G%iec, fx%G%jsc, fx%G%jec]
  nullify(rcs_cont, rcs_first, rcs_second, u1)

  call restart_init(fx%PF, rcs_cont, restart_root="filter_continuous")
  call Filt_register(2, "ssh", "h", fx%G%HI, F_cont, rcs_cont)
  call Filt_init(fx%PF, fx%US, F_cont, rcs_cont)
  allocate(u(F_cont%is:F_cont%ie,F_cont%js:F_cont%je))
  do n=0,n_steps
    call continuity_input(u, F_cont, n, real(idt))
    call Filt_accum(u, u1, set_time(n*idt), fx%US, F_cont)
  enddo

  call restart_init(fx%PF, rcs_first, restart_root="filter_restarted")
  call Filt_register(2, "ssh", "h", fx%G%HI, F_first, rcs_first)
  call Filt_init(fx%PF, fx%US, F_first, rcs_first)
  do n=0,n_steps/2
    call continuity_input(u, F_first, n, real(idt))
    call Filt_accum(u, u1, set_time(n*idt), fx%US, F_first)
  enddo
  call save_restart('./', set_time((n_steps/2)*idt), fx%G, rcs_first, GV=fx%GV)

  call restart_init(fx%PF, rcs_second, restart_root="filter_restarted")
  call Filt_register(2, "ssh", "h", fx%G%HI, F_second, rcs_second)
  call restore_state('r', './', t_read, fx%G, rcs_second)
  call Filt_init(fx%PF, fx%US, F_second, rcs_second)
  call check(error, n_differ(F_first, F_second, r), 0, more="the restart file restores the state at the restart")
  do n=n_steps/2+1,n_steps
    call continuity_input(u, F_second, n, real(idt))
    call Filt_accum(u, u1, set_time(n*idt), fx%US, F_second)
  enddo

  max_diff = max(maxval(abs(F_cont%s1(r(1):r(2),r(3):r(4),:) - F_second%s1(r(1):r(2),r(3):r(4),:))), &
                 maxval(abs(F_cont%u1(r(1):r(2),r(3):r(4),:) - F_second%u1(r(1):r(2),r(3):r(4),:))))
  call check(error, n_differ(F_cont, F_second, r), 0, more="values of s1 and u1 of the restarted run that "// &
             "differ from the continuous run, by up to "//to_string(max_diff)//" of a state of size "// &
             to_string(maxval(abs(F_cont%u1(r(1):r(2),r(3):r(4),:))))//" (#320: the time of "// &
             "the last step is not in the restart file, so the first call after a restart skips a step)")

  call restart_end(rcs_cont) ; call restart_end(rcs_first) ; call restart_end(rcs_second)
  call remove_file(fn)
  call test_fixture_end(fx)
end subroutine test_restart_continuity

!> The barotropic module filters the barotropic velocities, in [L T-1 ~> m s-1].  Like the other velocities in a
!! restart file, such as ubtav, these should be written in m s-1, so that a run can be restarted with other
!! dimensional rescaling factors.  Filt_register registers s1 and u1 without a conversion factor, so the file
!! holds them in the internal units, which differ from m s-1 with dimensional rescaling (#321),
!! and this test fails on purpose in the driver test_MOM_streaming_filter_units_rescaled.  Filt_register has no
!! way of being told the units of the filtered variable, so once it has one, this test should use it as the
!! barotropic module would.
subroutine test_restart_units(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(MOM_restart_CS), pointer :: rcs ! The restart registry
  type(Filter_CS) :: F_u ! Filters of a velocity on u points [L T-1 ~> m s-1]
  character(len=*), parameter :: fn = "filter_units.nc" ! The restart file

  call test_fixture_init(fx, "filter_units")
  call remove_file(fn)
  nullify(rcs)
  call restart_init(fx%PF, rcs, restart_root="filter_units")
  call Filt_register(2, "ubt", "u", fx%G%HI, F_u, rcs)
  ! The state is set to the pattern in m s-1, converted to [L T-1 ~> m s-1].
  call fill_filter(F_u, 2, fx%US%m_s_to_L_T)
  call save_restart('./', set_time(0, 1), fx%G, rcs, GV=fx%GV)
  ! The pattern is below 400 m s-1, and its conversion to and from the internal units is exact or nearly so.
  call check_file_state(error, fn, "ubt", 2, [fx%G%IscB, fx%G%IecB, fx%G%jsc, fx%G%jec], 1.0e-12 * 400.0, &
                        " [m s-1] (#321: written in the internal units, a factor "// &
                        "US%m_s_to_L_T = "//to_string(fx%US%m_s_to_L_T)//" too large)")
  call restart_end(rcs)
  call remove_file(fn)
  call test_fixture_end(fx)
end subroutine test_restart_units

!> If the target frequency is not given, it is that of the tidal constituent with the name of the filter.
subroutine test_lookup(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(MOM_restart_CS), pointer :: restart_CS ! The restart registry
  type(Filter_CS) :: CS ! The control structure of the filters
  character(len=*), parameter :: issue_82 = " (with rescaling, issue #82: Filt_init does not convert the " // &
                                            "looked-up frequencies to [T-1])" ! The note on failures

  call begin(fx, CS, restart_CS, "filter_lookup", [character(len=60) :: 'FILTER_NAMES = "M2 K1"', &
             'FILTER_M2_ALPHA = 0.3', 'FILTER_K1_ALPHA = 0.4'], 2)
  call check_real_array(error, CS%filter_omega * fx%US%s_to_T, [tidal_frequency("M2"), tidal_frequency("K1")], &
                        thr=1.0e-12 * tidal_frequency("M2"), more="looked-up frequencies [rad s-1]"//issue_82)
  ! The frequencies are also compared with the published periods of the M2 and K1 tides, 12.4206012 h and
  ! 23.9344697 h (the sidereal day), which are independent of tidal_frequency, whose constants are
  ! tabulated to about 7 digits.
  call check_real_array(error, CS%filter_omega * fx%US%s_to_T, [1.40518903e-4, 7.29211582e-5], &
                        thr=1.0e-6 * 1.40518903e-4, &
                        more="looked-up frequencies against the periods of M2 and K1 [rad s-1]"//issue_82)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_lookup

end module MOM_streaming_filter_init_tests
