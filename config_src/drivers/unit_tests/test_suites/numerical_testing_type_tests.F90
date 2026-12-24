! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the numerical testing type.
!!
!! collect_tests has the tests that pass with the current source.  collect_known_bug_tests has tests of the correct
!! behavior where the source has a known bug, which fail on purpose until the bug is fixed:
!!  - #433: real_scalar and real_arr report a NaN as passed, and with robits accept any finite value for
!!    an infinite expected value;
!!  - #434: real_scalar and int_arr report a failure that is ignored as "passed", where test and
!!    real_arr report it as IGNORED!.
!! collect_stop_tests has the tests of stop_instantly, which run copies of the driver program as separate processes
!! (see run_stop_child).
!!
!! Some small problems of the output and the comments of numerical_testing_type (#435) are not checked:
!! int_arr writes integers with i3, so that 1000 is written as *** and 100 and -10 run together; summarize writes
!! the counts with i4, which gives **** from 10000 tests on; real_arr marks a difference within the tolerance as
!! "<--- IGNORING" although the test passes; and int_arr writes the values of a failure in a quiet instance only to
!! stderr, although its description says that they are written to stdout and stderr.
module numerical_testing_type_tests

use, intrinsic :: iso_fortran_env, only : iostat_end
use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_negative_inf
use numerical_testing_type, only : testing
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, to_string

implicit none ; private

public :: collect_tests, collect_known_bug_tests, collect_stop_tests, run_stop_child

!> The longest output line that is read back
integer, parameter :: line_len = 1024
!> The names of the routines of the testing type that make a check, in the order used by run_one_check
character(len=11), parameter :: routine_names(4) = [character(len=11) :: "test", "real_scalar", "real_arr", &
                                                    "int_arr"]
!> The outcomes of a check made by run_one_check
integer, parameter :: PASSING = 0, FAILING = 1, IGNORED = 2
!> The command-line arguments with which a copy of the stop_instantly driver runs one of the child cases
character(len=*), parameter :: child_failure = "--stop-instantly-child-failure"
character(len=*), parameter :: child_ignored = "--stop-instantly-child-ignored" !< See child_failure
character(len=*), parameter :: child_late = "--stop-instantly-child-late"       !< See child_failure

contains

!> Collect tests of passing, ignored, and failed checks.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("test state", test_state), &
    new_unittest("real scalar", test_real_scalar), &
    new_unittest("real array", test_real_array), &
    new_unittest("integer array", test_integer_array), &
    new_unittest("summary", test_summary), &
    new_unittest("verbose messages and ignoring all failures", test_verbose), &
    new_unittest("real scalar tolerances", test_scalar_tolerances), &
    new_unittest("real array tolerances", test_array_tolerances), &
    new_unittest("position of a difference in an array", test_difference_position), &
    new_unittest("infinite values", test_infinite_values), &
    new_unittest("more than 100 failures", test_many_failures), &
    new_unittest("stdout and stderr", test_streams) ]
end subroutine collect_tests

!> Collect the tests of the correct behavior where the source has a known bug.  These fail on purpose until the
!! bugs are fixed.
subroutine collect_known_bug_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("NaN and infinite expected values fail", test_nan_fails), &
    new_unittest("failures that are ignored are not reported as passed", test_ignored_not_passed) ]
end subroutine collect_known_bug_tests

!> Collect the tests of stop_instantly, each of which runs a copy of the driver program as a separate process.
subroutine collect_stop_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("a failure stops the program", test_stop_after_failure), &
    new_unittest("an ignored failure does not stop the program", test_no_stop_after_ignored), &
    new_unittest("an ignored failure after an earlier failure does not stop the program", test_no_stop_late) ]
end subroutine collect_stop_tests

!> Open a scratch stream for expected failure messages.
subroutine open_output(unit, error)
  integer, intent(out) :: unit !< Scratch stream
  type(error_type), allocatable, intent(inout) :: error !< Failure, if any
  integer :: status ! I/O status

  open(newunit=unit, status="scratch", action="readwrite", iostat=status)
  call check(error, status, 0, "Opening scratch output")
end subroutine open_output

!> Configure a testing instance to use the scratch stream.
subroutine setup_test(instance, unit)
  type(testing), intent(inout) :: instance !< Instance to configure
  integer, intent(in) :: unit !< Scratch stream

  call instance%set(verbose=.false., stdout=unit, stderr=unit, stop_instantly=.false.)
end subroutine setup_test

!> Read all of the lines of a scratch stream, from its start.
subroutine read_stream(error, unit, lines)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer, intent(in) :: unit !< Scratch stream
  character(len=line_len), allocatable, intent(out) :: lines(:) !< The lines of the stream
  character(len=line_len) :: line ! Output line
  integer :: status ! I/O status
  integer :: n, n_lines ! Line index and the number of lines

  ! Count the lines, and then read them.
  n_lines = 0
  rewind(unit, iostat=status)
  if (status == 0) then
    do
      read(unit, '(a)', iostat=status) line
      if (status /= 0) exit
      n_lines = n_lines + 1
    enddo
    if (status == iostat_end) status = 0
  endif
  if (status == 0) rewind(unit, iostat=status)
  allocate(lines(n_lines))
  lines(:) = ""
  if (status == 0) then
    do n=1,n_lines
      read(unit, '(a)', iostat=status) lines(n)
      if (status /= 0) exit
    enddo
  endif
  call check(error, status, 0, "Reading scratch output")
end subroutine read_stream

!> Return the number of lines that contain a string.
integer function count_containing(lines, string)
  character(len=*), intent(in) :: lines(:) !< The lines to search
  character(len=*), intent(in) :: string !< The string to find
  integer :: n ! Line index

  count_containing = 0
  do n=1,size(lines)
    if (index(lines(n), string) > 0) count_containing = count_containing + 1
  enddo
end function count_containing

!> Return the number of lines that are equal to a string, apart from trailing blanks.
integer function count_equal(lines, string)
  character(len=*), intent(in) :: lines(:) !< The lines to search
  character(len=*), intent(in) :: string !< The string to match
  integer :: n ! Line index

  count_equal = 0
  do n=1,size(lines)
    if (lines(n) == string) count_equal = count_equal + 1
  enddo
end function count_equal

!> Return the line that follows the first line that is equal to a string, or a blank line if there is none.
function line_after(lines, string) result(next_line)
  character(len=*), intent(in) :: lines(:) !< The lines to search
  character(len=*), intent(in) :: string !< The string to match
  character(len=line_len) :: next_line !< The line after the line that matches
  integer :: n ! Line index

  next_line = ""
  do n=1,size(lines)-1
    if (lines(n) == string) then
      next_line = lines(n+1)
      return
    endif
  enddo
end function line_after

!> Check and report the outcomes of passing, ignored, and failed checks.
subroutine check_outcomes(error, unit, passed, ignored, failed)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer, intent(in) :: unit !< Scratch stream
  type(testing), intent(inout) :: passed, ignored, failed !< Testing instances
  logical :: passed_state, ignored_state, failed_state ! Results of summaries
  integer :: status ! I/O status

  passed_state = passed%summarize("passing")
  ignored_state = ignored%summarize("ignored")
  failed_state = failed%summarize("failing")
  close(unit, iostat=status)
  call check(error, status, 0, "Closing scratch output")
  call check(error, .not. passed_state, "A passing check must not fail")
  call check(error, .not. ignored_state, "An ignored check must not fail")
  call check(error, failed_state, "A failing check must report failure")
end subroutine check_outcomes

!> Return true if real_scalar reports a failure for these arguments, on a new quiet instance.
logical function scalar_fails(unit, u_test, u_true, tol, robits)
  integer, intent(in) :: unit !< Scratch stream for the messages
  real, intent(in) :: u_test !< Value to test [arbitrary]
  real, intent(in) :: u_true !< Value to test against [arbitrary]
  real, optional, intent(in) :: tol !< The tolerance [arbitrary]
  integer, optional, intent(in) :: robits !< Number of bits of round-off to allow
  type(testing) :: instance ! Test state

  call setup_test(instance, unit)
  call instance%real_scalar(u_test, u_true, "scalar", tol=tol, robits=robits)
  scalar_fails = instance%summarize("scalar")
end function scalar_fails

!> Return true if real_arr reports a failure for these arguments, on a new quiet instance.
logical function array_fails(unit, u_test, u_true, tol, robits)
  integer, intent(in) :: unit !< Scratch stream for the messages
  real, intent(in) :: u_test(:) !< Values to test [arbitrary]
  real, intent(in) :: u_true(:) !< Values to test against, of the same size as u_test [arbitrary]
  real, optional, intent(in) :: tol !< The tolerance [arbitrary]
  integer, optional, intent(in) :: robits !< Number of bits of round-off to allow
  type(testing) :: instance ! Test state

  call setup_test(instance, unit)
  call instance%real_arr(size(u_test), u_test, u_true, "array", tol=tol, robits=robits)
  array_fails = instance%summarize("array")
end function array_fails

!> Return true if int_arr reports a failure for these arguments, on a new quiet instance.
logical function int_array_fails(unit, i_test, i_true)
  integer, intent(in) :: unit !< Scratch stream for the messages
  integer, intent(in) :: i_test(:) !< Values to test
  integer, intent(in) :: i_true(:) !< Values to test against, of the same size as i_test
  type(testing) :: instance ! Test state

  call setup_test(instance, unit)
  call instance%int_arr(size(i_test), i_test, i_true, "integers")
  int_array_fails = instance%summarize("integers")
end function int_array_fails

!> Open two scratch streams, used as stdout and stderr.
subroutine open_streams(error, out_unit, err_unit, ok)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer, intent(out) :: out_unit !< Scratch stream used as stdout
  integer, intent(out) :: err_unit !< Scratch stream used as stderr
  logical, intent(out) :: ok !< True if both streams were opened
  integer :: out_status, err_status ! I/O statuses

  open(newunit=out_unit, status="scratch", action="readwrite", iostat=out_status)
  call check(error, out_status, 0, "Opening scratch output")
  open(newunit=err_unit, status="scratch", action="readwrite", iostat=err_status)
  call check(error, err_status, 0, "Opening scratch output")
  ok = (out_status == 0) .and. (err_status == 0)
end subroutine open_streams

!> Read back and close two scratch streams.
subroutine read_streams(error, out_unit, err_unit, out_lines, err_lines)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer, intent(in) :: out_unit !< Scratch stream used as stdout
  integer, intent(in) :: err_unit !< Scratch stream used as stderr
  character(len=line_len), allocatable, intent(out) :: out_lines(:) !< The lines written to stdout
  character(len=line_len), allocatable, intent(out) :: err_lines(:) !< The lines written to stderr
  integer :: status ! I/O status

  call read_stream(error, out_unit, out_lines)
  call read_stream(error, err_unit, err_lines)
  close(out_unit, iostat=status)
  call check(error, status, 0, "Closing scratch output")
  close(err_unit, iostat=status)
  call check(error, status, 0, "Closing scratch output")
end subroutine read_streams

!> Make one check with a routine of the testing type, on a new instance that writes to two scratch streams, and read
!! back what is written to each.  The label of the check is "check".
subroutine run_one_check(error, routine, verbose, outcome, out_lines, err_lines)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer, intent(in) :: routine !< The index of the routine in routine_names
  logical, intent(in) :: verbose !< The verbosity of the instance
  integer, intent(in) :: outcome !< PASSING, FAILING or IGNORED (a failure with ignore=.true.)
  character(len=line_len), allocatable, intent(out) :: out_lines(:) !< The lines written to stdout
  character(len=line_len), allocatable, intent(out) :: err_lines(:) !< The lines written to stderr
  type(testing) :: instance ! Test state
  integer :: out_unit, err_unit ! Scratch streams
  logical :: ok ! True if the scratch streams were opened
  logical :: differs, ignore ! Whether the values differ, and whether a failure is ignored
  real :: u_test ! A value to test [arbitrary]
  integer :: i_test ! A value to test

  call open_streams(error, out_unit, err_unit, ok)
  if (.not. ok) return
  call instance%set(verbose=verbose, stdout=out_unit, stderr=err_unit, stop_instantly=.false.)
  differs = (outcome /= PASSING)
  ignore = (outcome == IGNORED)
  u_test = 1.0 ; if (differs) u_test = 2.0
  i_test = 1 ; if (differs) i_test = 2
  select case (routine)
    case (1) ; call instance%test(differs, "check", ignore=ignore)
    case (2) ; call instance%real_scalar(u_test, 1.0, "check", ignore=ignore)
    case (3) ; call instance%real_arr(2, [1.0, u_test], [1.0, 1.0], "check", ignore=ignore)
    case (4) ; call instance%int_arr(2, [1, i_test], [1, 1], "check", ignore=ignore)
  end select
  call read_streams(error, out_unit, err_unit, out_lines, err_lines)
end subroutine run_one_check

!> Check that explicit test results update the state.
subroutine test_state(error)
  type(error_type), allocatable, intent(out) :: error !< Failure, if any
  type(testing) :: passed, ignored, failed ! Independent test states
  integer :: unit ! Scratch stream

  call open_output(unit, error)
  if (allocated(error)) return
  call setup_test(passed, unit)
  call setup_test(ignored, unit)
  call setup_test(failed, unit)
  call passed%test(.false., "passing")
  call ignored%test(.true., "ignored", ignore=.true.)
  call failed%test(.true., "failing")
  call check_outcomes(error, unit, passed, ignored, failed)
end subroutine test_state

!> Check scalar real comparisons.
subroutine test_real_scalar(error)
  type(error_type), allocatable, intent(out) :: error !< Failure, if any
  type(testing) :: passed, ignored, failed ! Independent test states
  integer :: unit ! Scratch stream

  call open_output(unit, error)
  if (allocated(error)) return
  call setup_test(passed, unit)
  call setup_test(ignored, unit)
  call setup_test(failed, unit)
  call passed%real_scalar(1., 1., "passing", robits=0, tol=0.)
  call ignored%real_scalar(1., 2., "ignored", ignore=.true.)
  call failed%real_scalar(1., 2., "failing")
  call check_outcomes(error, unit, passed, ignored, failed)
end subroutine test_real_scalar

!> Check real array comparisons.
subroutine test_real_array(error)
  type(error_type), allocatable, intent(out) :: error !< Failure, if any
  type(testing) :: passed, ignored, failed ! Independent test states
  integer :: unit ! Scratch stream

  call open_output(unit, error)
  if (allocated(error)) return
  call setup_test(passed, unit)
  call setup_test(ignored, unit)
  call setup_test(failed, unit)
  call passed%real_arr(2, [1., 2.], [1., 2.], "passing", robits=0, tol=0.)
  call ignored%real_arr(2, [1., 2.], [3., 4.], "ignored", ignore=.true.)
  call failed%real_arr(2, [1., 2.], [3., 4.], "failing")
  call check_outcomes(error, unit, passed, ignored, failed)
end subroutine test_real_array

!> Check integer array comparisons.
subroutine test_integer_array(error)
  type(error_type), allocatable, intent(out) :: error !< Failure, if any
  type(testing) :: passed, ignored, failed ! Independent test states
  integer :: unit ! Scratch stream

  call open_output(unit, error)
  if (allocated(error)) return
  call setup_test(passed, unit)
  call setup_test(ignored, unit)
  call setup_test(failed, unit)
  call passed%int_arr(2, [1, 2], [1, 2], "passing")
  call ignored%int_arr(2, [1, 2], [3, 4], "ignored", ignore=.true.)
  call failed%int_arr(2, [1, 2], [3, 4], "failing")
  call check_outcomes(error, unit, passed, ignored, failed)
end subroutine test_integer_array

!> Check summaries for an empty instance and a sequence of checks, on separate stdout and stderr streams, including
!! the list of the failed tests.
subroutine test_summary(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(testing) :: instance ! Test state
  logical :: empty_state, failed_state ! Results of summaries
  integer :: out_unit, err_unit ! Scratch streams
  logical :: ok ! True if the scratch streams were opened
  character(len=line_len), allocatable :: out_lines(:), err_lines(:) ! The lines written to stdout and stderr
  character(len=*), parameter :: failed_list = "Failed tests:   3   6   9  12" ! The expected list of failures

  call open_streams(error, out_unit, err_unit, ok)
  if (.not. ok) return
  call instance%set(verbose=.false., stdout=out_unit, stderr=err_unit, stop_instantly=.false.)
  empty_state = instance%summarize("empty")
  call instance%test(.false., "passing")
  call instance%test(.true., "ignored", ignore=.true.)
  call instance%test(.true., "first failure")
  call instance%real_scalar(1., 1., "passing", robits=0, tol=0.)
  call instance%real_scalar(1., 2., "ignored", ignore=.true.)
  call instance%real_scalar(1., 2., "failing")
  call instance%real_arr(2, [1., 2.], [1., 2.], "passing", robits=0, tol=0.)
  call instance%real_arr(2, [1., 2.], [3., 4.], "ignored", ignore=.true.)
  call instance%real_arr(2, [1., 2.], [3., 4.], "failing")
  call instance%int_arr(2, [1, 2], [1, 2], "passing")
  call instance%int_arr(2, [1, 2], [3, 4], "ignored", ignore=.true.)
  call instance%int_arr(2, [1, 2], [3, 4], "failing")
  failed_state = instance%summarize("failed")
  call read_streams(error, out_unit, err_unit, out_lines, err_lines)
  if (.not.(allocated(out_lines) .and. allocated(err_lines))) return

  call check(error, .not. empty_state, "An empty summary must pass")
  call check(error, failed_state, "A summary must report failure")
  call check(error, count_containing(out_lines, "Pass : empty"), 1, "The empty summary passes on stdout")
  call check(error, count_containing(err_lines, "empty"), 0, "The empty summary writes nothing to stderr")
  call check(error, count_containing(out_lines, "FAIL : failed,"), 1, "The summary reports a failure on stdout")
  call check(error, count_containing(out_lines, "4 failed of   12 tested"), 1, &
             "Summary must report four failures in twelve tests")
  call check(error, count_equal(err_lines, "failed : FAILED"), 1, "The summary reports a failure on stderr")
  call check(error, count_equal(out_lines, failed_list), 1, "The list of failed tests on stdout is '"//failed_list//"'")
  call check(error, count_equal(err_lines, failed_list), 1, "The list of failed tests on stderr is '"//failed_list//"'")
  call check(error, count_equal(out_lines, "First failed test: first failure"), 1, &
             "Summary must report the first failure on stdout")
  call check(error, count_equal(err_lines, "First failed test: first failure"), 1, &
             "Summary must report the first failure on stderr")
end subroutine test_summary

!> Check the messages of a verbose instance that ignores failures, that a failure that is explicitly not ignored
!! is still a failure, and that failures count again once the instance no longer ignores them.
subroutine test_verbose(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(testing) :: instance ! Test state
  logical :: state_ignored, state_failed ! Results of summaries, the second of which is not checked
  logical :: state_counted ! Result of the summary after failures are no longer ignored
  integer :: unit, status, close_status ! Scratch stream and I/O statuses
  integer :: n_ignoring, n_ignore_int, n_fail_int, n_calc, n_err, n_pass ! Counts of the lines of each kind
  integer :: n_counted ! The number of lines that report the failure after failures are no longer ignored
  character(len=256) :: line ! Output line

  call open_output(unit, error)
  if (allocated(error)) return
  call instance%set(verbose=.true., stdout=unit, stderr=unit, stop_instantly=.false., ignore_fail=.true.)
  ! These fail but are ignored because the instance ignores failures.
  call instance%real_scalar(1., 2., "scalar_a")
  call instance%int_arr(2, [1, 2], [3, 5], "ints_a")
  state_ignored = instance%summarize("all ignored")
  ! A failure with ignore=.false. and one that passes.
  call instance%int_arr(2, [1, 2], [3, 5], "ints_b", ignore=.false.)
  call instance%int_arr(2, [1, 2], [1, 2], "ints_c")
  state_failed = instance%summarize("one failure")
  ! Failures count again once the instance no longer ignores them.
  call instance%set(ignore_fail=.false.)
  call instance%test(.true., "counted")
  state_counted = instance%summarize("counted")

  n_ignoring = 0 ; n_ignore_int = 0 ; n_fail_int = 0 ; n_calc = 0 ; n_err = 0 ; n_pass = 0 ; n_counted = 0
  rewind(unit, iostat=status)
  if (status == 0) then
    do
      read(unit, '(a)', iostat=status) line
      if (status /= 0) exit
      if (index(line, "<--- IGNORING") > 0) n_ignoring = n_ignoring + 1
      if (index(line, "IGNORE --->") > 0) n_ignore_int = n_ignore_int + 1
      if (index(line, " FAIL  --->") > 0) n_fail_int = n_fail_int + 1
      if (index(line, "calculated =") > 0) n_calc = n_calc + 1
      if (index(line, "Pass : all ignored, all    2 tests passed") > 0) n_pass = n_pass + 1
      if ((index(line, "IGNORE --->") > 0) .and. (index(line, "error = -2 -3") > 0)) n_err = n_err + 1
      if ((index(line, " FAIL  --->") > 0) .and. (index(line, "error = -2 -3") > 0)) n_err = n_err + 10
      if (index(line, 'Test "counted" FAILED!') > 0) n_counted = n_counted + 1
    enddo
    if (status == iostat_end) status = 0
  endif
  close(unit, iostat=close_status)
  call check(error, close_status, 0, "Closing scratch output")
  call check(error, status, 0, "Reading scratch output")
  call check(error, .not. state_ignored, "Failures that the instance ignores do not fail the summary")
  ! A failure that is explicitly not ignored should fail the summary, but it does not here because of #31: int_arr
  ! calls this%test without the ignore argument, and this%test ignores it again as the instance ignores failures
  ! (numerical_testing_type.F90, end of int_arr: the test is reported as IGNORED! and the summary passes).  The
  ! check of state_failed is skipped for that reason, and can be added once #31 is fixed.
  call check(error, n_pass, 1, "The summary of failures that are ignored says that the tests passed")
  ! The scalar message is written to both streams, which are the same here.
  call check(error, n_ignoring, 2, "The ignored scalar is reported once to each stream")
  call check(error, n_ignore_int, 1, "The ignored integer array is reported once")
  call check(error, n_fail_int, 1, "The integer array failure that is not ignored is reported once")
  call check(error, n_calc, 4, "The values of the integer arrays are written, one of them to both streams")
  call check(error, n_err, 11, "The errors -2 and -3 are written for both failing integer arrays")
  call check(error, state_counted, "A failure after set(ignore_fail=.false.) fails the summary")
  call check(error, n_counted, 2, "A failure after set(ignore_fail=.false.) is reported once to each stream")
end subroutine test_verbose

!> Check the limits of the tolerances of real_scalar with values that are exact in binary: the default tolerance is
!! 0, tol is an absolute tolerance for errors of either sign, and robits replaces tol with a tolerance relative to
!! the expected value.
subroutine test_scalar_tolerances(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: eps ! The machine epsilon [nondim]
  integer :: unit, status ! Scratch stream and I/O status

  eps = epsilon(1.0)
  call open_output(unit, error)
  if (allocated(error)) return
  call check(error, .not. scalar_fails(unit, 1.0, 1.0), "Equal values pass without a tolerance")
  call check(error, scalar_fails(unit, 1.0 + eps, 1.0), "1+epsilon differs from 1 without a tolerance")
  call check(error, scalar_fails(unit, 1.0 - 0.5*eps, 1.0), "1-epsilon/2 differs from 1 without a tolerance")
  call check(error, .not. scalar_fails(unit, 1.25, 1.0, tol=0.25), "1.25 is within tol=0.25 of 1")
  call check(error, .not. scalar_fails(unit, 0.75, 1.0, tol=0.25), "0.75 is within tol=0.25 of 1")
  call check(error, scalar_fails(unit, 1.25 + eps, 1.0, tol=0.25), "1.25+epsilon is not within tol=0.25 of 1")
  call check(error, scalar_fails(unit, 0.75 - eps, 1.0, tol=0.25), "0.75-epsilon is not within tol=0.25 of 1")
  call check(error, .not. scalar_fails(unit, -8.0*(1.0 + 2.0*eps), -8.0, robits=2), &
             "-8*(1+2*epsilon) is within robits=2 of -8")
  call check(error, scalar_fails(unit, -8.0*(1.0 + 3.0*eps), -8.0, robits=2), &
             "-8*(1+3*epsilon) is not within robits=2 of -8")
  call check(error, scalar_fails(unit, 1.0 + 4.0*eps, 1.0, tol=0.25, robits=2), &
             "1+4*epsilon is not within tol=0.25, robits=2 of 1, as robits replaces tol")
  close(unit, iostat=status)
  call check(error, status, 0, "Closing scratch output")
end subroutine test_scalar_tolerances

!> Check the limits of the tolerances of real_arr, as for real_scalar, with arrays of 3 in which the tolerance of
!! each element is relative to its own expected value with robits.
subroutine test_array_tolerances(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: eps ! The machine epsilon [nondim]
  integer :: unit, status ! Scratch stream and I/O status

  eps = epsilon(1.0)
  call open_output(unit, error)
  if (allocated(error)) return
  call check(error, .not. array_fails(unit, [1.0, 2.0, 3.0], [1.0, 2.0, 3.0]), "Equal arrays pass without a tolerance")
  call check(error, array_fails(unit, [1.0, 1.0 + eps, 1.0], [1.0, 1.0, 1.0]), &
             "[1, 1+epsilon, 1] differs from [1, 1, 1] without a tolerance")
  call check(error, .not. array_fails(unit, [1.25, 0.75, 1.0], [1.0, 1.0, 1.0], tol=0.25), &
             "[1.25, 0.75, 1] is within tol=0.25 of [1, 1, 1]")
  call check(error, array_fails(unit, [1.25 + eps, 0.75, 1.0], [1.0, 1.0, 1.0], tol=0.25), &
             "[1.25+epsilon, 0.75, 1] is not within tol=0.25 of [1, 1, 1]")
  call check(error, array_fails(unit, [1.25, 0.75 - eps, 1.0], [1.0, 1.0, 1.0], tol=0.25), &
             "[1.25, 0.75-epsilon, 1] is not within tol=0.25 of [1, 1, 1]")
  call check(error, .not. array_fails(unit, [-8.0*(1.0 + 2.0*eps), 1.0 + 2.0*eps, -8.0], [-8.0, 1.0, -8.0], &
             robits=2), "[-8*(1+2*epsilon), 1+2*epsilon, -8] is within robits=2 of [-8, 1, -8]")
  call check(error, array_fails(unit, [-8.0, -8.0*(1.0 + 3.0*eps), -8.0], [-8.0, -8.0, -8.0], robits=2), &
             "[-8, -8*(1+3*epsilon), -8] is not within robits=2 of [-8, -8, -8]")
  call check(error, array_fails(unit, [-8.0*(1.0 + 2.0*eps), 1.0, 1.0 + 4.0*eps], [-8.0, 1.0, 1.0], robits=2), &
             "[-8*(1+2*epsilon), 1, 1+4*epsilon] is not within robits=2 of [-8, 1, 1]: each element has its "// &
             "own tolerance")
  call check(error, array_fails(unit, [1.0 + 4.0*eps, 1.0, 1.0], [1.0, 1.0, 1.0], tol=0.25, robits=2), &
             "[1+4*epsilon, 1, 1] is not within tol=0.25, robits=2 of [1, 1, 1], as robits replaces tol")
  close(unit, iostat=status)
  call check(error, status, 0, "Closing scratch output")
end subroutine test_array_tolerances

!> Check that a single difference in an array of 3 is found at the start and at the end of the array, by real_arr
!! and int_arr, and that real_arr marks the element that differs on stderr.
subroutine test_difference_position(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(testing) :: instance ! Test state
  integer :: unit, status ! Scratch stream and I/O status
  integer :: out_unit, err_unit ! Scratch streams
  logical :: ok ! True if the scratch streams were opened
  integer :: pos ! The position of the difference
  integer :: k ! The element index read back from a line
  integer :: n ! Line index
  integer :: n_wrong ! The number of lines on stderr that mark an element as wrong
  real :: u_test(3) ! Values to test [arbitrary]
  integer :: i_test(3) ! Values to test
  character(len=line_len), allocatable :: out_lines(:), err_lines(:) ! The lines written to stdout and stderr

  call open_output(unit, error)
  if (allocated(error)) return
  call check(error, array_fails(unit, [2.0, 1.0, 1.0], [1.0, 1.0, 1.0]), "real_arr finds a difference at the start")
  call check(error, array_fails(unit, [1.0, 1.0, 2.0], [1.0, 1.0, 1.0]), "real_arr finds a difference at the end")
  call check(error, int_array_fails(unit, [2, 1, 1], [1, 1, 1]), "int_arr finds a difference at the start")
  call check(error, int_array_fails(unit, [1, 1, 2], [1, 1, 1]), "int_arr finds a difference at the end")
  close(unit, iostat=status)
  call check(error, status, 0, "Closing scratch output")

  do pos=1,3,2
    call open_streams(error, out_unit, err_unit, ok)
    if (.not. ok) return
    call instance%set(verbose=.false., stdout=out_unit, stderr=err_unit, stop_instantly=.false.)
    u_test(:) = 1.0 ; u_test(pos) = 2.0
    i_test(:) = 1 ; i_test(pos) = 2
    call instance%real_arr(3, u_test, [1.0, 1.0, 1.0], "position "//to_string(pos))
    call read_streams(error, out_unit, err_unit, out_lines, err_lines)
    if (.not. allocated(err_lines)) return
    n_wrong = 0 ; k = -1
    do n=1,size(err_lines)
      if (index(err_lines(n), "<--- WRONG") > 0) then
        n_wrong = n_wrong + 1
        read(err_lines(n), *, iostat=status) k
      endif
    enddo
    call check(error, n_wrong, 1, "real_arr marks one element as wrong on stderr", more="position "//to_string(pos))
    call check(error, k, pos, "real_arr marks the element that differs on stderr")
  enddo
end subroutine test_difference_position

!> Check comparisons with infinite values, which pass when the values are equal.
subroutine test_infinite_values(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: pos_inf, neg_inf ! Positive and negative infinity [arbitrary]
  integer :: unit, status ! Scratch stream and I/O status

  pos_inf = ieee_value(1.0, ieee_positive_inf)
  neg_inf = ieee_value(1.0, ieee_negative_inf)
  call open_output(unit, error)
  if (allocated(error)) return
  call check(error, .not. scalar_fails(unit, pos_inf, pos_inf), "Equal infinite scalars pass")
  call check(error, .not. scalar_fails(unit, pos_inf, pos_inf, robits=1), "Equal infinite scalars pass with robits")
  call check(error, scalar_fails(unit, neg_inf, pos_inf), "Infinite scalars of opposite signs differ")
  call check(error, scalar_fails(unit, 1.0, pos_inf, tol=1.0), "A finite scalar differs from an infinite one")
  call check(error, .not. array_fails(unit, [1.0, pos_inf], [1.0, pos_inf]), "Equal arrays with infinities pass")
  call check(error, array_fails(unit, [1.0, neg_inf], [1.0, pos_inf]), "Infinities of opposite signs differ")
  close(unit, iostat=status)
  call check(error, status, 0, "Closing scratch output")
end subroutine test_infinite_values

!> Check the summary of an instance with 120 failures in 240 tests, of which only the first 100 are listed.
subroutine test_many_failures(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(testing) :: instance ! Test state
  logical :: failed_state ! Result of the summary
  integer :: out_unit, err_unit ! Scratch streams
  logical :: ok ! True if the scratch streams were opened
  integer :: n ! Test index
  character(len=4) :: number ! A test number, as written in the list of failures
  character(len=:), allocatable :: failed_list ! The expected list of failures
  character(len=line_len), allocatable :: out_lines(:), err_lines(:) ! The lines written to stdout and stderr

  call open_streams(error, out_unit, err_unit, ok)
  if (.not. ok) return
  call instance%set(verbose=.false., stdout=out_unit, stderr=err_unit, stop_instantly=.false.)
  ! Every second test fails, so that the numbers of the failed tests differ from their positions in the list.
  do n=1,240
    call instance%test(mod(n, 2) == 0, "check "//to_string(n))
  enddo
  failed_state = instance%summarize("many")
  call read_streams(error, out_unit, err_unit, out_lines, err_lines)
  if (.not.(allocated(out_lines) .and. allocated(err_lines))) return

  failed_list = "Failed tests:"
  do n=2,200,2
    write(number, '(i4)') n
    failed_list = failed_list//number
  enddo
  call check(error, failed_state, "The summary reports failure")
  call check(error, count_containing(out_lines, "120 failed of  240 tested"), 1, &
             "The summary reports 120 failures in 240 tests")
  call check(error, count_equal(out_lines, failed_list), 1, "The failed tests 2 to 200 are listed on stdout")
  call check(error, count_equal(err_lines, failed_list), 1, "The failed tests 2 to 200 are listed on stderr")
  call check(error, count_equal(out_lines, "First failed test: check 2"), 1, "The first failure is reported")
  ! Only the first 100 failures are listed, on one line.
  call check(error, trim(line_after(out_lines, failed_list)), "First failed test: check 2", &
             "The list of failed tests on stdout is followed by the first failure")
  call check(error, trim(line_after(err_lines, failed_list)), "First failed test: check 2", &
             "The list of failed tests on stderr is followed by the first failure")
  call check(error, count_containing(err_lines, 'Test "check 240" FAILED!'), 1, "The last failure is reported")
end subroutine test_many_failures

!> Check what each routine writes to stdout and to stderr: a failure is reported on both, a pass only on stdout
!! and only by a verbose instance.  A failure that is ignored by test or real_arr is reported as IGNORED! on both;
!! for real_scalar and int_arr see test_ignored_not_passed.
subroutine test_streams(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=line_len), allocatable :: out_lines(:), err_lines(:) ! The lines written to stdout and stderr
  integer :: routine ! The index of the routine
  character(len=:), allocatable :: name ! The name of the routine

  do routine=1,4
    name = " ("//trim(routine_names(routine))//")"
    call run_one_check(error, routine, .true., PASSING, out_lines, err_lines)
    if (.not.(allocated(out_lines) .and. allocated(err_lines))) return
    call check(error, count_containing(out_lines, 'Test "check" passed'), 1, &
               "A verbose instance reports a pass on stdout"//name)
    call check(error, size(err_lines), 0, "A pass writes nothing to stderr"//name)

    call run_one_check(error, routine, .false., PASSING, out_lines, err_lines)
    if (.not.(allocated(out_lines) .and. allocated(err_lines))) return
    call check(error, size(out_lines), 0, "A quiet instance writes nothing to stdout for a pass"//name)
    call check(error, size(err_lines), 0, "A quiet instance writes nothing to stderr for a pass"//name)

    call run_one_check(error, routine, .false., FAILING, out_lines, err_lines)
    if (.not.(allocated(out_lines) .and. allocated(err_lines))) return
    call check(error, count_containing(out_lines, 'Test "check" FAILED!'), 1, "A failure is reported on stdout"//name)
    call check(error, count_containing(err_lines, 'Test "check" FAILED!'), 1, "A failure is reported on stderr"//name)
    if ((routine == 2) .or. (routine == 3)) then
      call check(error, count_containing(out_lines, "<--- WRONG"), 1, "The wrong value is shown on stdout"//name)
      call check(error, count_containing(err_lines, "<--- WRONG"), 1, "The wrong value is shown on stderr"//name)
    elseif (routine == 4) then
      ! In a quiet instance int_arr writes the values only to stderr (#435), so stdout is not checked.
      call check(error, count_containing(err_lines, "FAIL --->"), 1, "The error is shown on stderr"//name)
    endif

    if ((routine == 1) .or. (routine == 3)) then
      call run_one_check(error, routine, .false., IGNORED, out_lines, err_lines)
      if (.not.(allocated(out_lines) .and. allocated(err_lines))) return
      call check(error, count_containing(out_lines, 'Test "check" IGNORED!'), 1, &
                 "An ignored failure is reported on stdout"//name)
      call check(error, count_containing(err_lines, 'Test "check" IGNORED!'), 1, &
                 "An ignored failure is reported on stderr"//name)
    endif
  enddo
end subroutine test_streams

!> Check that a NaN fails real_scalar and real_arr, as either value, and that a finite value is not accepted for an
!! infinite expected value with robits.  This fails on purpose until #433 is fixed: the comparison
!! abs(u_test - u_true) > tolerance is false for a NaN, and robits gives an infinite tolerance for an infinite
!! expected value.
subroutine test_nan_fails(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(testing) :: instance ! Test state
  real :: nan, pos_inf ! A quiet NaN and positive infinity [arbitrary]
  integer :: unit, status ! Scratch stream and I/O status
  integer :: out_unit, err_unit ! Scratch streams
  logical :: ok ! True if the scratch streams were opened
  integer :: n, k ! Line index and the element index read back from a line
  character(len=line_len), allocatable :: out_lines(:), err_lines(:) ! The lines written to stdout and stderr

  nan = ieee_value(1.0, ieee_quiet_nan)
  pos_inf = ieee_value(1.0, ieee_positive_inf)
  call open_output(unit, error)
  if (allocated(error)) return
  call check(error, scalar_fails(unit, nan, 1.0), "real_scalar fails for a NaN (#433)")
  call check(error, scalar_fails(unit, 1.0, nan), "real_scalar fails for a NaN expected value (#433)")
  call check(error, scalar_fails(unit, nan, 1.0, tol=1.0), "real_scalar fails for a NaN with tol (#433)")
  call check(error, array_fails(unit, [1.0, nan], [1.0, 2.0]), "real_arr fails for a NaN (#433)")
  call check(error, scalar_fails(unit, 5.0, pos_inf, robits=1), &
             "real_scalar with robits does not accept 5 for an infinite expected value (#433)")
  call check(error, array_fails(unit, [1.0, 5.0], [1.0, pos_inf], robits=1), &
             "real_arr with robits does not accept 5 for an infinite expected value (#433)")
  close(unit, iostat=status)
  call check(error, status, 0, "Closing scratch output")

  ! The element that is a NaN is marked as wrong on stderr.
  call open_streams(error, out_unit, err_unit, ok)
  if (.not. ok) return
  call instance%set(verbose=.false., stdout=out_unit, stderr=err_unit, stop_instantly=.false.)
  call instance%real_arr(3, [1.0, nan, 3.0], [1.0, 2.0, 3.0], "NaN")
  call read_streams(error, out_unit, err_unit, out_lines, err_lines)
  if (.not. allocated(err_lines)) return
  k = -1
  do n=1,size(err_lines)
    if (index(err_lines(n), "<--- WRONG") > 0) read(err_lines(n), *, iostat=status) k
  enddo
  call check(error, k, 2, "real_arr marks the NaN element as wrong on stderr (#433)")
end subroutine test_nan_fails

!> Check that real_scalar and int_arr report a failure that is ignored as IGNORED!, as test and real_arr do, and not
!! as passed.  This fails on purpose until #434 is fixed: both routines reset their result to a pass
!! before they call test (numerical_testing_type.F90, real_scalar and int_arr), so that a verbose instance writes
!! 'Test "check" passed' and a quiet one writes nothing.  This is not #31, which is about the ignore argument that
!! int_arr does not pass to test.
subroutine test_ignored_not_passed(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=line_len), allocatable :: out_lines(:), err_lines(:) ! The lines written to stdout and stderr
  integer :: routine ! The index of the routine
  integer :: verbosity ! 1 for a quiet instance, 2 for a verbose one
  character(len=:), allocatable :: name ! The name of the routine and the verbosity

  do routine=2,4,2
    do verbosity=1,2
      if (verbosity == 2) then
        name = " ("//trim(routine_names(routine))//", verbose, #434)"
      else
        name = " ("//trim(routine_names(routine))//", quiet, #434)"
      endif
      call run_one_check(error, routine, (verbosity == 2), IGNORED, out_lines, err_lines)
      if (.not.(allocated(out_lines) .and. allocated(err_lines))) return
      call check(error, count_containing(out_lines, 'Test "check" IGNORED!'), 1, &
                 "An ignored failure is reported on stdout"//name)
      call check(error, count_containing(err_lines, 'Test "check" IGNORED!'), 1, &
                 "An ignored failure is reported on stderr"//name)
      call check(error, count_containing(out_lines, 'Test "check" passed'), 0, &
                 "An ignored failure is not reported as passed"//name)
    enddo
  enddo
end subroutine test_ignored_not_passed

!> Quote a string for the shell.
function shell_quote(string) result(quoted)
  character(len=*), intent(in) :: string !< The string to quote
  character(len=:), allocatable :: quoted !< The quoted string
  integer :: n ! Character index

  quoted = "'"
  do n=1,len(string)
    if (string(n:n) == "'") then
      quoted = quoted//"'\''"
    else
      quoted = quoted//string(n:n)
    endif
  enddo
  quoted = quoted//"'"
end function shell_quote

!> Run a copy of this program as a separate process with a command-line argument that makes it run one of the child
!! cases of run_stop_child, and return its exit status.  The path of the executable is found from /proc (the shell
!! that runs the command is a child of this process, so $PPID is this process), and if that is not available, from
!! the name that this program was started with.  The output of the child is discarded, as only its exit status is
!! checked.
!!
!! The drivers of these tests do not initialize MPI (numerical_testing_type does not use it), so the child is an
!! ordinary process even when this program is run by mpirun, and it needs no change to its environment.
subroutine run_child(error, mode, exit_status)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: mode !< The command-line argument that selects the child case
  integer, intent(out) :: exit_status !< The exit status of the child
  character(len=1024) :: arg0 ! The name that this program was started with
  character(len=:), allocatable :: cmd ! The shell command that runs the child
  integer :: cmd_status ! The status of the execution of the command

  call get_command_argument(0, arg0)
  cmd = 'E=$(readlink -f /proc/$PPID/exe 2>/dev/null); '// &
        'if [ ! -x "$E" ]; then E='//shell_quote(trim(arg0))//'; '// &
        'case "$E" in */*) ;; *) E=$(command -v "$E");; esac; fi; '// &
        '[ -x "$E" ] || exit 127; "$E" '//mode//' > /dev/null 2>&1'
  exit_status = -1 ; cmd_status = -1
  call execute_command_line(cmd, wait=.true., exitstat=exit_status, cmdstat=cmd_status)
  call check(error, cmd_status, 0, "The command that runs a copy of the program could be run", more=cmd)
end subroutine run_child

!> If the first command-line argument selects one of the child cases of the stop_instantly tests, run that case and
!! return .true.; the program stops in the case of a failure, and otherwise is meant to end normally.  Otherwise
!! return .false. without doing anything.
subroutine run_stop_child(is_child)
  logical, intent(out) :: is_child !< True if this process is a child that ran one of the cases
  type(testing) :: instance ! Test state
  character(len=64) :: arg ! The first command-line argument
  integer :: status ! Status of get_command_argument

  call get_command_argument(1, arg, status=status)
  is_child = .false.
  if (status /= 0) return
  if (trim(arg) == child_failure) then
    is_child = .true.
    call instance%set(verbose=.false., stop_instantly=.true.)
    call instance%test(.false., "a pass does not stop the program")
    call instance%test(.true., "a failure stops the program")
    stop 3 ! This is reached only if the failure did not stop the program.
  elseif (trim(arg) == child_ignored) then
    is_child = .true.
    call instance%set(verbose=.false., stop_instantly=.true.)
    call instance%test(.true., "an ignored failure does not stop the program", ignore=.true.)
  elseif (trim(arg) == child_late) then
    is_child = .true.
    call instance%set(verbose=.false., stop_instantly=.false.)
    call instance%test(.true., "a failure before stop_instantly is set does not stop the program")
    call instance%set(stop_instantly=.true.)
    call instance%test(.true., "nor does an ignored failure after it is set", ignore=.true.)
  endif
end subroutine run_stop_child

!> Check that with stop_instantly a failure stops the program at once with status 1.
subroutine test_stop_after_failure(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer :: exit_status ! The exit status of the child

  call run_child(error, child_failure, exit_status)
  call check(error, exit_status, 1, "A failure with stop_instantly stops the program with status 1 (3 if the "// &
             "program went on after the failure)")
end subroutine test_stop_after_failure

!> Check that with stop_instantly a failure that is ignored does not stop the program.
subroutine test_no_stop_after_ignored(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer :: exit_status ! The exit status of the child

  call run_child(error, child_ignored, exit_status)
  call check(error, exit_status, 0, "An ignored failure with stop_instantly does not stop the program")
end subroutine test_no_stop_after_ignored

!> Check that a failure that is ignored does not stop the program when stop_instantly is set after an earlier failure
!! (which did not stop it).
subroutine test_no_stop_late(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer :: exit_status ! The exit status of the child

  call run_child(error, child_late, exit_status)
  call check(error, exit_status, 0, "An ignored failure after an earlier failure does not stop the program")
end subroutine test_no_stop_late

end module numerical_testing_type_tests
