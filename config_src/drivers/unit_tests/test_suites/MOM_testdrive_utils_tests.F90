! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the checks in MOM_testdrive_utils, which every unit test suite uses.
!!
!! Each check is called with values that it should accept and with values that it should reject, and the
!! result is compared with what it should be by expect(), which clears a failure once it has been seen, as
!! test-drive stops the program when an unhandled failure is deallocated.  The tests also check that
!! failures accumulate with all of their messages, and that a failure after test-drive's skip_test() makes
!! a test fail.
module MOM_testdrive_utils_tests

use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_negative_inf
use, intrinsic :: iso_fortran_env, only : int32, int64
use netcdf, only : NF90_NOERR
use testdrive, only : error_type, new_unittest, skip_test, test_failed, unittest_type
use MOM_testdrive_utils, only : check, check_real, check_real_array, check_int_array, check_ulp_accuracy
use MOM_testdrive_utils, only : collect_error, default_rel_tol, fail, nc_check, remove_file, remove_files

implicit none ; private

public :: collect_tests

integer, parameter :: realquad = selected_real_kind(p=30, r=300)
  !< Real128 precision kind, as in MOM_testdrive_utils.  If unavailable, this will be negative.
integer, parameter :: realq = merge(realquad, kind(1.), realquad >= 0.)
  !< The real kind of the reference values of check_ulp_accuracy, as in MOM_testdrive_utils

contains

!> Collect the tests of the checks in MOM_testdrive_utils.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("check_real within and outside each kind of tolerance", test_check_real_tolerances), &
    new_unittest("check_real with zero, negative, NaN and infinite expected values", test_check_real_special), &
    new_unittest("check of reals, logicals, integers and strings", test_check_generic), &
    new_unittest("check_real_array", test_check_real_array), &
    new_unittest("check_int_array", test_check_int_array), &
    new_unittest("check_ulp_accuracy within and beyond its tolerance", test_ulp_tolerance), &
    new_unittest("check_ulp_accuracy with bad references and sizes", test_ulp_bad_input), &
    new_unittest("failures accumulate with all of their messages", test_accumulate), &
    new_unittest("a failure after skip_test fails the test", test_skip_then_fail), &
    new_unittest("remove_file, remove_files and nc_check", test_files) ]
end subroutine collect_tests

!> Record a failure if a check did not give the expected result, and clear that result
subroutine expect(error, err, should_fail, what)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(error_type), allocatable, intent(inout) :: err   !< The result of the check being tested
  logical,          intent(in) :: should_fail !< True if the check should have failed
  character(len=*), intent(in) :: what        !< A description of the check
  ! Local variables
  logical :: failed ! True if the check failed

  failed = allocated(err)
  if (failed) call clear(err)
  if (failed .neqv. should_fail) then
    if (should_fail) then
      call fail(error, "a check passed that should fail: "//what)
    else
      call fail(error, "a check failed that should pass: "//what)
    endif
  endif
end subroutine expect

!> Record a failure unless a check failed with a message that contains some text, and clear that result
subroutine expect_message(error, err, text, what)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(error_type), allocatable, intent(inout) :: err   !< The result of the check being tested
  character(len=*), intent(in) :: text !< Text that the failure message should contain
  character(len=*), intent(in) :: what !< A description of the check

  if (.not.allocated(err)) then
    call fail(error, "a check passed that should fail: "//what)
    return
  endif
  if (index(err%message, text) == 0) &
    call fail(error, "the failure message of "//what//" does not contain '"//text//"'", &
              "the message is '"//err%message//"'")
  call clear(err)
end subroutine expect_message

!> Mark a result as handled and deallocate it, as otherwise test-drive stops the program when a failure
!! is deallocated.
subroutine clear(err)
  type(error_type), allocatable, intent(inout) :: err !< The result to clear
  ! Local variables
  type(error_type) :: passed ! A default-initialized result, used only for its success code

  err%stat = passed%stat
  deallocate(err)
end subroutine clear

!> The status that test-drive gives a failure
integer function failure_stat()
  ! Local variables
  type(error_type), allocatable :: err ! A failure

  call test_failed(err, "a failure")
  failure_stat = err%stat
  call clear(err)
end function failure_stat

!> The status that test-drive gives a skipped test
integer function skipped_stat()
  ! Local variables
  type(error_type), allocatable :: err ! A skipped result

  call skip_test(err, "a skipped test")
  skipped_stat = err%stat
  call clear(err)
end function skipped_stat

!> A quiet NaN
real function nan_value()
  nan_value = ieee_value(1.0, ieee_quiet_nan)
end function nan_value

!> Positive infinity
real function inf_value()
  inf_value = ieee_value(1.0, ieee_positive_inf)
end function inf_value

!> check_real with absolute and relative tolerances, at and around their limits.  The values are chosen so
!! that the differences and tolerances are exact, or far from the limits.
subroutine test_check_real_tolerances(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(error_type), allocatable :: err ! The result of one check
  real :: eps ! The machine epsilon [nondim]

  eps = epsilon(1.0)

  ! The default tolerance is relative, default_rel_tol = 4 epsilon.
  call check_real(err, 1.0, 1.0) ; call expect(error, err, .false., "equal values")
  call check_real(err, 1.0 + 2.0*eps, 1.0) ; call expect(error, err, .false., "2 epsilon with the default tolerance")
  call check_real(err, 1.0 + 8.0*eps, 1.0) ; call expect(error, err, .true., "8 epsilon with the default tolerance")
  call check_real(err, 1024.0*(1.0 + 2.0*eps), 1024.0)
  call expect(error, err, .false., "2 epsilon of 1024 with the default tolerance, which is relative")
  call check_real(err, 1024.0*(1.0 + 8.0*eps), 1024.0)
  call expect(error, err, .true., "8 epsilon of 1024 with the default tolerance")
  call check_real(err, 1.0 + 0.5*default_rel_tol, 1.0)
  call expect(error, err, .false., "half of default_rel_tol")

  ! With thr alone the tolerance is absolute, and a difference equal to it passes.
  call check_real(err, 101.0, 100.0, thr=1.0) ; call expect(error, err, .false., "a difference equal to thr")
  call check_real(err, 101.5, 100.0, thr=1.0) ; call expect(error, err, .true., "a value above the tolerance")
  call check_real(err, 98.5, 100.0, thr=1.0) ; call expect(error, err, .true., "a value below the tolerance")
  call check_real(err, 100.5, 100.0, thr=0.01) ; call expect(error, err, .true., "an absolute thr is not relative")
  call check_real(err, 100.5, 100.0, thr=0.01, rel=.false.)
  call expect(error, err, .true., "an absolute thr with rel=.false.")
  call check_real(err, 1.0e-3, 0.0, thr=2.0e-3) ; call expect(error, err, .false., "an absolute thr around 0")

  ! With rel=.true. thr is relative to the expected value.
  call check_real(err, 100.9, 100.0, thr=0.01, rel=.true.) ; call expect(error, err, .false., "within a relative thr")
  call check_real(err, 101.1, 100.0, thr=0.01, rel=.true.) ; call expect(error, err, .true., "beyond a relative thr")
  call check_real(err, 99.1, 100.0, thr=0.01, rel=.true.) ; call expect(error, err, .false., "below, within rel thr")
  call check_real(err, 98.9, 100.0, thr=0.01, rel=.true.) ; call expect(error, err, .true., "below, beyond rel thr")

  ! The generic check() of real values has the same tolerances.
  call check(err, 101.0, 100.0, thr=1.0) ; call expect(error, err, .false., "check() with a difference equal to thr")
  call check(err, 101.5, 100.0, thr=1.0) ; call expect(error, err, .true., "check() beyond an absolute thr")
  call check(err, 100.9, 100.0, thr=0.01, rel=.true.) ; call expect(error, err, .false., "check() within rel thr")
  call check(err, 1.0 + 8.0*eps, 1.0) ; call expect(error, err, .true., "check() beyond the default tolerance")
end subroutine test_check_real_tolerances

!> check_real with an expected value of zero, negative expected values, and values that are not finite
subroutine test_check_real_special(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(error_type), allocatable :: err ! The result of one check
  real :: eps ! The machine epsilon [nondim]

  eps = epsilon(1.0)

  ! With the default relative tolerance a value of 0 must be exact.
  call check_real(err, 0.0, 0.0) ; call expect(error, err, .false., "zero for zero")
  call check_real(err, tiny(1.0), 0.0) ; call expect(error, err, .true., "tiny() for zero")

  ! A relative tolerance uses the magnitude of a negative expected value.
  call check_real(err, -1.0 - 2.0*eps, -1.0) ; call expect(error, err, .false., "negative, default tolerance")
  call check_real(err, -1.0 - 8.0*eps, -1.0) ; call expect(error, err, .true., "negative, beyond default tolerance")
  call check_real(err, -100.9, -100.0, thr=0.01, rel=.true.) ; call expect(error, err, .false., "negative, rel thr")
  call check_real(err, -101.1, -100.0, thr=0.01, rel=.true.) ; call expect(error, err, .true., "negative, beyond rel")
  call check_real(err, -101.0, -100.0, thr=1.0) ; call expect(error, err, .false., "negative, absolute thr")
  call check_real(err, 100.0, -100.0, thr=1.0) ; call expect(error, err, .true., "the wrong sign")

  ! The largest finite value is a valid expected value.
  call check_real(err, huge(1.0), huge(1.0)) ; call expect(error, err, .false., "huge() for huge()")

  ! A NaN fails, whichever value it is in.
  call check_real(err, nan_value(), 1.0) ; call expect_message(error, err, "NaN found", "a NaN value")
  call check_real(err, nan_value(), 1.0, thr=huge(1.0)) ; call expect(error, err, .true., "NaN with a huge thr")
  call check_real(err, 1.0, nan_value()) ; call expect(error, err, .true., "a NaN expected value")
  call check_real(err, nan_value(), nan_value()) ; call expect(error, err, .true., "NaN for NaN")
  call check(err, 1.0, nan_value()) ; call expect(error, err, .true., "check() with a NaN expected value")

  ! An infinite expected value fails, as it gives an infinite relative tolerance.
  call check_real(err, 5.0, inf_value()) ; call expect(error, err, .true., "a finite value for infinity")
  call check_real(err, inf_value(), inf_value()) ; call expect(error, err, .true., "infinity for infinity")
  call check_real(err, 5.0, -inf_value()) ; call expect(error, err, .true., "a finite value for -infinity")
  call check_real(err, 5.0, inf_value(), thr=1.0, rel=.true.)
  call expect(error, err, .true., "a finite value for infinity with a relative thr")
  call check_real(err, 5.0, inf_value(), thr=inf_value())
  call expect(error, err, .true., "a finite value for infinity with an infinite thr")
  call check(err, 5.0, inf_value()) ; call expect(error, err, .true., "check() with an infinite expected value")
  call check_real(err, inf_value(), 5.0) ; call expect(error, err, .true., "an infinite value")
  call check_real(err, inf_value(), 5.0, thr=huge(1.0)) ; call expect(error, err, .true., "infinity, huge thr")
end subroutine test_check_real_special

!> The generic check() of logical, integer and string values, and of real values with a message
subroutine test_check_generic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(error_type), allocatable :: err ! The result of one check

  call check(err, .true.) ; call expect(error, err, .false., "a true condition")
  call check(err, .false.) ; call expect(error, err, .true., "a false condition")
  call check(err, .false., "the custom message") ; call expect_message(error, err, "the custom message", "a message")
  call check(err, .true., .true.) ; call expect(error, err, .false., "matching logicals")
  call check(err, .true., .false.) ; call expect(error, err, .true., "different logicals")
  call check(err, 3_int32, 3_int32) ; call expect(error, err, .false., "matching 32-bit integers")
  call check(err, 3_int32, 4_int32) ; call expect(error, err, .true., "different 32-bit integers")
  call check(err, 3_int64, 3_int64) ; call expect(error, err, .false., "matching 64-bit integers")
  call check(err, 2_int64**40, 2_int64**40 + 1) ; call expect(error, err, .true., "different 64-bit integers")
  call check(err, "abc", "abc") ; call expect(error, err, .false., "matching strings")
  call check(err, "abc", "abd") ; call expect(error, err, .true., "different strings")

  ! A real comparison uses its message in place of the default, and adds the context to the default.
  call check(err, 2.0, 1.0, "the real message") ; call expect_message(error, err, "the real message", "a real message")
  call check(err, 2.0, 1.0, more="the context") ; call expect_message(error, err, "the context", "a real context")
  call check_real(err, 2.0, 1.0, more="more context") ; call expect_message(error, err, "more context", "check_real")
  call check_real(err, 2.0, 1.0) ; call expect_message(error, err, "Floating point value mismatch", "a mismatch")
end subroutine test_check_generic

!> check_real_array with matching and mismatched arrays
subroutine test_check_real_array(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(error_type), allocatable :: err ! The result of one check
  real :: a(3) ! The expected values [arbitrary]
  real :: b(3) ! Values being tested [arbitrary]
  real :: none(0) ! An empty array [arbitrary]

  a(:) = [1.0, -2.0, 3.0]

  call check_real_array(err, a, a) ; call expect(error, err, .false., "equal arrays")
  b(:) = a(:) ; b(3) = nearest(3.0, 1.0)
  call check_real_array(err, b, a) ; call expect(error, err, .true., "the last element off by 1 ULP, no thr")
  b(:) = a(:) ; b(3) = 3.001
  call check_real_array(err, b, a, thr=0.01) ; call expect(error, err, .false., "the last element within thr")
  call check_real_array(err, b, a, thr=1.0e-4) ; call expect(error, err, .true., "the last element beyond thr")
  b(:) = a(:) ; b(1) = 1.5
  call check_real_array(err, b, a, thr=0.1) ; call expect(error, err, .true., "the first element beyond thr")
  b(:) = a(:) ; b(2) = -2.001
  call check_real_array(err, b, a, thr=0.01) ; call expect(error, err, .false., "a negative element within thr")
  b(:) = a(:) ; b(2) = -1.9
  call check_real_array(err, b, a, thr=0.01) ; call expect(error, err, .true., "a negative element beyond thr")
  b(:) = [5.0, -2.0, 7.0]
  call check_real_array(err, b, a) ; call expect_message(error, err, "2 of 3 elements differ; the first is element 1", &
                                                         "two mismatched elements")

  ! NaNs and infinite expected values fail, even with a huge or infinite tolerance.
  b(:) = a(:) ; b(3) = nan_value()
  call check_real_array(err, b, a, thr=huge(1.0)) ; call expect(error, err, .true., "a NaN value")
  call check_real_array(err, a, b, thr=huge(1.0)) ; call expect(error, err, .true., "a NaN expected value")
  b(:) = a(:) ; b(3) = inf_value()
  call check_real_array(err, b, b) ; call expect(error, err, .true., "infinity for infinity")
  call check_real_array(err, a, b, thr=inf_value()) ; call expect(error, err, .true., "an infinite expected value")
  call check_real_array(err, b, a, thr=huge(1.0)) ; call expect(error, err, .true., "an infinite value")

  ! Arrays of different sizes fail, and empty arrays match.
  call check_real_array(err, a(1:2), a) ; call expect_message(error, err, "size mismatch", "a shorter array")
  call check_real_array(err, a, a(1:2)) ; call expect(error, err, .true., "a longer array")
  call check_real_array(err, none, a(1:0)) ; call expect(error, err, .false., "empty arrays")
  call check_real_array(err, none, a) ; call expect(error, err, .true., "an empty array for a full one")
end subroutine test_check_real_array

!> check_int_array with matching and mismatched arrays
subroutine test_check_int_array(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(error_type), allocatable :: err ! The result of one check
  integer :: a(3), b(3) ! The expected values and the values being tested
  integer :: none(0) ! An empty array

  a(:) = [1, -2, 3]
  call check_int_array(err, a, a) ; call expect(error, err, .false., "equal arrays")
  b(:) = [1, -2, 2]
  call check_int_array(err, b, a) ; call expect(error, err, .true., "a smaller last element")
  b(:) = [1, -2, 4]
  call check_int_array(err, b, a) ; call expect(error, err, .true., "a larger last element")
  b(:) = [0, -2, 3]
  call check_int_array(err, b, a) ; call expect(error, err, .true., "a different first element")
  b(:) = [0, -2, 4]
  call check_int_array(err, b, a) ; call expect_message(error, err, "2 of 3 elements differ; the first is element 1", &
                                                        "two mismatched elements")
  call check_int_array(err, a(1:2), a) ; call expect_message(error, err, "size mismatch", "a shorter array")
  call check_int_array(err, a, a(1:2)) ; call expect(error, err, .true., "a longer array")
  call check_int_array(err, none, a(1:0)) ; call expect(error, err, .false., "empty arrays")
  call check_int_array(err, none, a) ; call expect(error, err, .true., "an empty array for a full one")
end subroutine test_check_int_array

!> check_ulp_accuracy with errors of 0, 1 and 2 units in the last place.  The largest error must be below
!! the tolerance, so an error of exactly 1 ULP fails a tolerance of 1.
subroutine test_ulp_tolerance(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(error_type), allocatable :: err ! The result of one check
  real :: x(4)   ! The inputs [nondim]
  real :: val(4) ! The results being tested [nondim]
  real(kind=realq) :: ref(4) ! The reference values, which are exact in the default real kind [nondim]

  x(:) = [1.0, 2.0, 3.0, 4.0]
  ref(:) = [1.0_realq, 0.5_realq, 0.0_realq, -3.0_realq]

  val(:) = real(ref(:))
  call check_ulp_accuracy(err, x, val, ref, max_ulp_tol=0.5) ; call expect(error, err, .false., "exact results")

  ! An error of 1 ULP in the last element
  val(4) = nearest(-3.0, -1.0)
  call check_ulp_accuracy(err, x, val, ref, max_ulp_tol=1.0) ; call expect(error, err, .true., "1 ULP, tolerance 1")
  call check_ulp_accuracy(err, x, val, ref, max_ulp_tol=1.5) ; call expect(error, err, .false., "1 ULP, tol 1.5")

  ! An error of 2 ULP in the first element
  val(:) = real(ref(:))
  val(1) = nearest(nearest(1.0, 1.0), 1.0)
  call check_ulp_accuracy(err, x, val, ref, max_ulp_tol=1.5) ; call expect(error, err, .true., "2 ULP, tol 1.5")
  call check_ulp_accuracy(err, x, val, ref, max_ulp_tol=2.5) ; call expect(error, err, .false., "2 ULP, tol 2.5")
  call check_ulp_accuracy(err, x, val, ref, max_ulp_tol=1.5)
  call expect_message(error, err, "Max ULP error exceeds tolerance", "a 2 ULP error")

  ! An error at a reference of 0, where the spacing is tiny()
  val(:) = real(ref(:))
  val(3) = 1.0e-300
  call check_ulp_accuracy(err, x, val, ref, max_ulp_tol=1.0) ; call expect(error, err, .true., "an error at 0")

  ! Without a tolerance the statistics are written, but there is no failure.
  val(1) = 2.0
  call check_ulp_accuracy(err, x, val, ref) ; call expect(error, err, .false., "a large error with no tolerance")
end subroutine test_ulp_tolerance

!> check_ulp_accuracy with results or references that are not finite, and with arrays of the wrong sizes
subroutine test_ulp_bad_input(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(error_type), allocatable :: err ! The result of one check
  real :: x(3)   ! The inputs [nondim]
  real :: val(3) ! The results being tested [nondim]
  real(kind=realq) :: ref(3) ! The reference values [nondim]
  real(kind=realq) :: ref_bad(3) ! Reference values with one that is not valid [nondim]

  x(:) = [1.0, 2.0, 3.0]
  ref(:) = [1.0_realq, 2.0_realq, 3.0_realq]
  val(:) = real(ref(:))

  val(2) = nan_value()
  call check_ulp_accuracy(err, x, val, ref, max_ulp_tol=1.0) ; call expect(error, err, .true., "a NaN result")
  val(2) = inf_value()
  call check_ulp_accuracy(err, x, val, ref, max_ulp_tol=1.0) ; call expect(error, err, .true., "an infinite result")
  val(:) = real(ref(:))

  ref_bad(:) = ref(:) ; ref_bad(3) = real(nan_value(), realq)
  call check_ulp_accuracy(err, x, val, ref_bad, max_ulp_tol=1.0) ; call expect(error, err, .true., "a NaN reference")
  ref_bad(:) = ref(:) ; ref_bad(3) = real(inf_value(), realq)
  call check_ulp_accuracy(err, x, val, ref_bad, max_ulp_tol=1.0)
  call expect(error, err, .true., "an infinite reference")
  ref_bad(:) = ref(:) ; ref_bad(1) = real(ieee_value(1.0, ieee_negative_inf), realq)
  call check_ulp_accuracy(err, x, val, ref_bad, max_ulp_tol=1.0)
  call expect(error, err, .true., "a reference of -infinity")
  if (range(ref_bad) > range(val)) then
    ! A reference that is too large for the default real kind has no spacing in that kind.
    ref_bad(:) = ref(:) ; ref_bad(2) = 4.0_realq * real(huge(1.0), realq)
    val(2) = huge(1.0)
    call check_ulp_accuracy(err, x, val, ref_bad, max_ulp_tol=1.0)
    call expect(error, err, .true., "a reference beyond huge()")
    val(:) = real(ref(:))
  endif

  ! Arrays with no points, or of different sizes, always fail, even without a tolerance.
  call check_ulp_accuracy(err, x(1:0), val(1:0), ref(1:0), max_ulp_tol=1.0)
  call expect_message(error, err, "at least one point", "empty arrays")
  call check_ulp_accuracy(err, x(1:0), val(1:0), ref(1:0)) ; call expect(error, err, .true., "empty arrays, no tol")
  call check_ulp_accuracy(err, x, val(1:2), ref, max_ulp_tol=1.0) ; call expect(error, err, .true., "a short val")
  call check_ulp_accuracy(err, x, val, ref(1:2), max_ulp_tol=1.0) ; call expect(error, err, .true., "a short ref")
  call check_ulp_accuracy(err, x(1:2), val, ref, max_ulp_tol=1.0) ; call expect(error, err, .true., "a short x")
  call check_ulp_accuracy(err, x(1:2), val, ref) ; call expect(error, err, .true., "a short x, no tol")
end subroutine test_ulp_bad_input

!> Several failures in one result keep all of their messages, and a passing check adds nothing.
subroutine test_accumulate(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(error_type), allocatable :: err ! The accumulated result of several checks
  type(error_type), allocatable :: one ! The result of one check

  call check(err, .true.) ; call check_real(err, 1.0, 1.0) ; call check_int_array(err, [1], [1])
  call check(error, .not.allocated(err), "passing checks leave no result")
  if (allocated(err)) call clear(err)

  call check(err, .false., "first failure")
  call check_real(err, 2.0, 1.0, more="second failure")
  call check(err, .true.)
  call check_int_array(err, [1, 2], [1, 3], more="third failure")
  call fail(err, "fourth failure", "with more", "and more")
  if (.not.allocated(err)) then
    call fail(error, "the failures were not kept")
  else
    call check(error, err%stat, failure_stat(), "the accumulated result is a failure")
    call check(error, index(err%message, "first failure") > 0, "the first failure is kept")
    call check(error, index(err%message, "second failure") > 0, "the second failure is kept")
    call check(error, index(err%message, "third failure") > 0, "the third failure is kept")
    call check(error, index(err%message, "fourth failure") > 0, "the fourth failure is kept")
    call check(error, index(err%message, "with more") > 0, "the second line of fail() is kept")
    call check(error, index(err%message, "and more") > 0, "the third line of fail() is kept")
    call check(error, index(err%message, "first failure") < index(err%message, "fourth failure"), &
               "the failures are in order")
    call clear(err)
  endif

  ! collect_error moves a failure into an empty result, and adds it to an existing one.
  call check(one, .false., "a failure to collect")
  call collect_error(err, one)
  call check(error, .not.allocated(one), "collect_error deallocates the result that it collects")
  call check(one, .false., "another failure to collect")
  call collect_error(err, one)
  if (allocated(err)) then
    call check(error, index(err%message, "a failure to collect") > 0, "the first collected failure is kept")
    call check(error, index(err%message, "another failure to collect") > 0, "the second collected failure is kept")
    call clear(err)
  else
    call fail(error, "collect_error did not keep a failure")
  endif
  if (allocated(one)) call clear(one)
end subroutine test_accumulate

!> A failure after test-drive's skip_test() makes the test fail rather than be reported as skipped, while a
!! passing check after it leaves the test skipped.
subroutine test_skip_then_fail(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(error_type), allocatable :: err ! The result being tested

  call skip_test(err, "skipped")
  call check(err, .true.)
  call check(error, err%stat, skipped_stat(), "a passing check leaves a skipped test skipped")
  call clear(err)

  call skip_test(err, "skipped")
  call check(err, .false., "a late failure")
  call check(error, err%stat, failure_stat(), "a failed check after skip_test is a failure")
  call check(error, index(err%message, "a late failure") > 0, "the message of the failure after skip_test is kept")
  call clear(err)

  call skip_test(err, "skipped")
  call check_real(err, 2.0, 1.0)
  call check(error, err%stat, failure_stat(), "a failed check_real after skip_test is a failure")
  call clear(err)

  call skip_test(err, "skipped")
  call fail(err, "a late failure")
  call check(error, err%stat, failure_stat(), "fail() after skip_test is a failure")
  call clear(err)
end subroutine test_skip_then_fail

!> remove_file and remove_files delete files that exist and ignore those that do not, and nc_check does
!! nothing with a successful status.
subroutine test_files(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  character(len=*), parameter :: file_a = "MOM_testdrive_utils_tests_a.txt" ! A file to delete
  character(len=*), parameter :: file_b = "MOM_testdrive_utils_tests_b.txt" ! Another file to delete
  logical :: there ! True if a file exists

  call write_file(file_a)
  inquire(file=file_a, exist=there) ; call check(error, there, "the first file was written")
  call remove_file(file_a)
  inquire(file=file_a, exist=there) ; call check(error, .not.there, "remove_file deletes a file")
  call remove_file(file_a) ! This does nothing, as the file does not exist.

  call write_file(file_a) ; call write_file(file_b)
  call remove_files([character(len=40) :: file_a, "MOM_testdrive_utils_tests_none.txt", file_b])
  inquire(file=file_a, exist=there) ; call check(error, .not.there, "remove_files deletes the first file")
  inquire(file=file_b, exist=there) ; call check(error, .not.there, "remove_files deletes the last file")

  call nc_check(NF90_NOERR, "a successful status")
end subroutine test_files

!> Write a small file
subroutine write_file(filename)
  character(len=*), intent(in) :: filename !< The name of the file to write
  ! Local variables
  integer :: unit ! The file unit

  open(newunit=unit, file=filename, status="replace", action="write")
  write(unit, '(a)') "a test file"
  close(unit)
end subroutine write_file

end module MOM_testdrive_utils_tests
