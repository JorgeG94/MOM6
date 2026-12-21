! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Test-drive unit tests for MOM_intrinsic_functions
!!
!! The IEEE flags table in test_ieee_flags_summary evaluates intrinsic exp() and log() at arguments that
!! overflow or are invalid, as do the exp_repro and log_repro suites, so the drivers that use this module must
!! not be built with floating point exception traps (e.g. gfortran -ffpe-trap=invalid,zero,overflow).
module MOM_intrinsic_functions_tests

use, intrinsic :: iso_fortran_env, only : int64
use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_is_nan
use, intrinsic :: ieee_arithmetic, only : ieee_signaling_nan
use, intrinsic :: ieee_arithmetic, only : ieee_positive_inf, ieee_negative_inf
use, intrinsic :: ieee_arithmetic, only : ieee_quiet_nan
use, intrinsic :: ieee_exceptions, only : ieee_set_flag, ieee_get_flag
use, intrinsic :: ieee_exceptions, only : ieee_support_flag
use, intrinsic :: ieee_exceptions, only : ieee_all
use, intrinsic :: ieee_exceptions, only : ieee_invalid, ieee_overflow
use, intrinsic :: ieee_exceptions, only : ieee_underflow, ieee_inexact
use, intrinsic :: ieee_exceptions, only : ieee_divide_by_zero

use testdrive, only : error_type, new_unittest, skip_test, unittest_type, to_string
use MOM_testdrive_utils, only : check, check_real
use MOM_intrinsic_functions, only : cuberoot, exp_repro, invcosh, log_repro
use MOM_exp_repro_tests, only : collect_exp_repro_tests
use MOM_log_repro_tests, only : collect_log_repro_tests

implicit none ; private

public :: collect_tests, collect_cuberoot_extremes_tests

!> The reason that the checks of cuberoot for subnormal and infinite arguments fail
character(len=*), parameter :: issue_cbrt = " (#248: rescale_cbrt in MOM_intrinsic_functions.F90 " // &
    "puts a new exponent in front of the stored mantissa, which has no implicit leading bit for a subnormal, " // &
    "and cuberoot only returns 0 and NaN arguments unchanged, so +/-Inf is rescaled as if it were finite)"

real, parameter :: log_huge = 709.78271289338397
  !< log(huge()) [nondim]
real, parameter :: log_tiny = -708.39641853226408
  !< log(tiny()) [nondim]

contains

!> Collect all of the tests of the functions in MOM_intrinsic_functions
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests
  ! Local variables
  type(unittest_type), allocatable :: exp_tests(:) ! The exp_repro tests
  type(unittest_type), allocatable :: log_tests(:) ! The log_repro tests
  type(unittest_type), allocatable :: other_tests(:) ! The tests of cuberoot and of exp_repro with log_repro

  call collect_exp_repro_tests(exp_tests)
  call collect_log_repro_tests(log_tests)
  other_tests = [ &
    new_unittest("test_cuberoot_values", test_cuberoot_values), &
    new_unittest("test_cuberoot_sweep", test_cuberoot_sweep), &
    new_unittest("test_cuberoot_special_values", test_cuberoot_special_values), &
    new_unittest("test_cuberoot_powers_of_8", test_cuberoot_powers_of_8), &
    new_unittest("test_cuberoot_bits", test_cuberoot_bits), &
    new_unittest("test_invcosh", test_invcosh), &
    new_unittest("test_exp_log_inverse_property", test_exp_log_inverse_property), &
    new_unittest("test_ieee_flags_summary", test_ieee_flags_summary) ]
  tests = [exp_tests, log_tests, other_tests]
end subroutine collect_tests

!> Collect the tests of cuberoot for subnormal and infinite arguments, which fail until #248 is fixed
subroutine collect_cuberoot_extremes_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("test_cuberoot_subnormal", test_cuberoot_subnormal), &
    new_unittest("test_cuberoot_inf", test_cuberoot_inf) ]
end subroutine collect_cuberoot_extremes_tests

!> True if the platform supports querying all of the IEEE exception flags used by these tests
logical function ieee_flags_supported()
  ieee_flags_supported = ieee_support_flag(ieee_overflow) &
      .and. ieee_support_flag(ieee_underflow) &
      .and. ieee_support_flag(ieee_inexact) &
      .and. ieee_support_flag(ieee_invalid) &
      .and. ieee_support_flag(ieee_divide_by_zero)
end function ieee_flags_supported

!> Check that the cube of cuberoot(val) closely matches val for a set of hand-picked values.
subroutine test_cuberoot_values(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: vals(10) ! Values to test, in arbitrary units [A]
  integer :: n

  vals = [1.2345678901234e9, -9.8765432109876e-21, 64.0, -0.5000000000001, 0.0, 1.0, 0.125, 0.965, &
          1.0 - epsilon(1.0), 1.0 - 0.5*epsilon(1.0)]
  do n = 1, size(vals)
    call check_real(error, vals(n) - cuberoot(vals(n))**3, 0., thr=2.0e-15*abs(vals(n)), &
                    more="val - cuberoot(val)**3 for val = "//real_string(vals(n)))
  enddo
end subroutine test_cuberoot_values

!> Check that the cube of cuberoot(val) closely matches val over a sweep of values spanning
!! many orders of magnitude and both signs.
subroutine test_cuberoot_sweep(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: testval  ! A test value for self-consistency testing [A]
  integer :: n

  testval = 1.0e-99
  do n = -160, 160
    call check_real(error, testval - cuberoot(testval)**3, 0., thr=2.0e-15*abs(testval), &
                    more="val - cuberoot(val)**3 for val = "//real_string(testval))
    testval = (-2.908 * (1.414213562373 + 1.2345678901234e-5*n)) * testval
  enddo
end subroutine test_cuberoot_sweep

!> Return a string with a real value to full precision
function real_string(val) result(str)
  real, intent(in) :: val !< The value to write [A]
  character(len=24) :: str !< The value as a string

  write(str, '(ES23.15E3)') val
end function real_string

!> Return an estimate of the real cube root of x that is independent of cuberoot, for use as a reference.
!!
!! The argument is first multiplied by 2**162 (or 2**-162 if its magnitude is 1 or more), which is exact and
!! makes a subnormal argument normal without bringing any argument near overflow.  The intrinsic ** with an
!! exponent of 1./3. then gives a root whose relative error, up to about 1.85e-17 times the logarithm of the
!! scaled argument, is at most 1.3e-14.  One Newton iteration reduces that to about 1e-16, and the root is
!! then multiplied by 2**-54 (or 2**54), which is exact.
function cbrt_reference(x) result(root)
  real, intent(in) :: x !< The argument in arbitrary units cubed [A3]
  real :: root !< An estimate of the real cube root of x in arbitrary units [A]
  ! Local variables
  real :: y     ! The absolute value of x times 2**162 or 2**-162, in arbitrary units [B3]
  real :: r_y   ! The cube root of y [B]
  real :: scale_root ! The factor that converts the cube root of y into that of x [A B-1]

  if (abs(x) < 1.0) then
    y = abs(x) * 2.0**162 ; scale_root = 2.0**(-54)
  else
    y = abs(x) * 2.0**(-162) ; scale_root = 2.0**54
  endif
  r_y = y**(1.0/3.0)
  r_y = r_y - (r_y*r_y*r_y - y) / (3.0*(r_y*r_y))
  root = sign(r_y * scale_root, x)
end function cbrt_reference

!> Return a string with the bits of a real value in hexadecimal
function hex_string(val) result(str)
  real, intent(in) :: val !< The value to write [A]
  character(len=16) :: str !< The bits of the value in hexadecimal

  write(str, '(Z16.16)') transfer(val, 0_int64)
end function hex_string

!> Check cuberoot for arguments that it handles specially or that are at the ends of the range of normal
!! numbers: a NaN gives a NaN, +0 and -0 are returned unchanged with their signs, and the roots of the largest and
!! smallest normal numbers are close to an independent reference.  Subnormal and infinite arguments are tested in
!! test_cuberoot_subnormal and test_cuberoot_inf, which fail until #248 is fixed.
subroutine test_cuberoot_special_values(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  real :: vals(4) ! The largest and smallest normal numbers and their negatives [A3]
  real :: neg_zero ! A zero with its sign bit set [A3]
  integer :: n

  call check(error, ieee_is_nan(cuberoot(ieee_value(0., ieee_quiet_nan))), &
             more="cuberoot(NaN) should be a NaN")
  call check(error, transfer(cuberoot(0.), 0_int64), 0_int64, more="cuberoot(+0) should be +0")
  neg_zero = transfer(int(z'8000000000000000', int64), 1.0)
  call check(error, hex_string(cuberoot(neg_zero)), hex_string(neg_zero), &
             more="cuberoot(-0) should be -0, with its sign bit set")

  vals = [tiny(1.0), -tiny(1.0), huge(1.0), -huge(1.0)]
  do n = 1, size(vals)
    call check_real(error, cuberoot(vals(n)), cbrt_reference(vals(n)), thr=1.0e-14, rel=.true., &
                    more="cuberoot(val) for val = "//real_string(vals(n)))
  enddo
end subroutine test_cuberoot_special_values

!> Check that cuberoot works exactly with rescaling of its argument by integer powers of 8, i.e. that
!! cuberoot(8**k * x) == 2**k * cuberoot(x).  This is what keeps the dimensional rescaling tests (test.dim) of
!! the code that uses cuberoot, such as ePBL, set_viscosity and mixed layer restratification, bitwise identical.
subroutine test_cuberoot_powers_of_8(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  integer, parameter :: npts = 300 ! The number of base values
  integer, parameter :: max_pow = 100 ! The largest power of 8 used to rescale the base values
  real :: x       ! A base value between 0.1 and 1, in arbitrary units cubed [A3]
  real :: root_x  ! The cube root of x [A]
  real :: root_scaled ! The cube root of x times 8**k, divided by 2**k [A]
  real :: x_bad   ! The first base value for which the property does not hold [A3]
  integer :: k_bad ! The power of 8 for x_bad
  integer :: n_bad ! The number of combinations of x and k for which the property does not hold
  integer :: i, k

  n_bad = 0 ; x_bad = 0.0 ; k_bad = 0
  do i = 1, npts
    x = 0.1 + (0.9 * (real(i) - 0.5)) / real(npts)
    root_x = cuberoot(x)
    do k = -max_pow, max_pow
      ! scale() multiplies by an integer power of 2 exactly, and these results are all normal numbers.
      root_scaled = scale(cuberoot(scale(x, 3*k)), -k)
      if (root_scaled /= root_x) then
        if (n_bad == 0) then
          x_bad = x ; k_bad = k
        endif
        n_bad = n_bad + 1
      endif
    enddo
  enddo
  call check(error, n_bad, 0, more="cuberoot(8**k * x) /= 2**k * cuberoot(x), first at x = "// &
             real_string(x_bad)//" and k = "//to_string(k_bad))
end subroutine test_cuberoot_powers_of_8

!> Check the exact bits of cuberoot for some of the values in test_cuberoot_values and a few others.
!!
!! cuberoot is used in ePBL, set_viscosity and mixed layer restratification, so any change to these bits changes
!! the answers of the model.  The expected bits are those of the current code.  All of them are the correctly
!! rounded cube roots (checked with exact rational arithmetic) except those of 0.7, which is 1 ULP above, and of
!! 4.0, which is 1 ULP below, the correctly rounded root.  These two are included because a more accurate cuberoot
!! would also change answers.
subroutine test_cuberoot_bits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  integer, parameter :: nvals = 12 ! The number of values
  real :: vals(nvals) ! Values to test, in arbitrary units cubed [A3]
  integer(kind=int64) :: expected_bits(nvals) ! The expected bits of the cube roots of vals
  integer :: n

  vals = [1.2345678901234e9, -9.8765432109876e-21, -0.5000000000001, 0.965, 1.0 - epsilon(1.0), &
          1.0 - 0.5*epsilon(1.0), 0.7, 4.0, 64.0, 0.125, -27.0, 1.0]
  expected_bits = [ &
    int(z'4090C3105CF9F58A', int64), int(z'BE8CCBFDE019B069', int64), int(z'BFE965FEA53D7019', int64), &
    int(z'3FEF9F4A19042DBB', int64), int(z'3FEFFFFFFFFFFFFF', int64), int(z'3FF0000000000000', int64), &
    int(z'3FEC69B5A72F1A9A', int64), int(z'3FF965FEA53D6E3C', int64), int(z'4010000000000000', int64), &
    int(z'3FE0000000000000', int64), int(z'C008000000000000', int64), int(z'3FF0000000000000', int64) ]

  do n = 1, nvals
    call check(error, hex_string(cuberoot(vals(n))), hex_string(transfer(expected_bits(n), 1.0)), &
               more="bits of cuberoot(val) for val = "//real_string(vals(n)))
  enddo
  ! The exact cubes are also checked as real values, to make the intent clear.
  call check(error, cuberoot(64.0) == 4.0, more="cuberoot(64.) should be exactly 4.")
  call check(error, cuberoot(0.125) == 0.5, more="cuberoot(0.125) should be exactly 0.5")
  call check(error, cuberoot(-27.0) == -3.0, more="cuberoot(-27.) should be exactly -3.")
end subroutine test_cuberoot_bits

!> Check invcosh, the inverse of cosh, at 1, where it is exactly 0, at 1.25, where it is log(2) (the
!! intermediate values in log(x + sqrt(x*x - 1)) are exact there), and for cosh(2).
subroutine test_invcosh(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  real :: tol ! The tolerance for invcosh(cosh(2.)), 4 ULP of 2 [nondim]

  call check(error, invcosh(1.0) == 0.0, more="invcosh(1.) should be exactly 0, not "//real_string(invcosh(1.0)))
  call check_real(error, invcosh(1.25), log(2.0), more="invcosh(1.25) should be log(2.)")
  tol = 4.0 * spacing(2.0)
  call check_real(error, invcosh(cosh(2.0)), 2.0, thr=tol, more="invcosh(cosh(2.)) should be 2")
end subroutine test_invcosh

!> Check cuberoot for subnormal arguments against an independent reference.  This fails until #248 is
!! fixed: today the relative errors of these roots are from 0.15 to more than 1e5.
subroutine test_cuberoot_subnormal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  real :: vals(5) ! Subnormal values to test, in arbitrary units cubed [A3]
  integer :: n

  ! The last value is the smallest subnormal number, 2**-1074, whose cube root is exactly 2**-358.
  vals = [1.1e-308, 1.0e-310, -1.0e-310, 2.0e-320, transfer(1_int64, 1.0)]
  do n = 1, size(vals)
    call check_real(error, cuberoot(vals(n)), cbrt_reference(vals(n)), thr=1.0e-14, rel=.true., &
                    more="cuberoot(val) for subnormal val = "//real_string(vals(n))//issue_cbrt)
  enddo
  call check(error, hex_string(cuberoot(vals(5))), hex_string(2.0**(-358)), &
             more="cuberoot(2**-1074) should be exactly 2**-358"//issue_cbrt)
end subroutine test_cuberoot_subnormal

!> Check that cuberoot returns +Inf and -Inf for arguments of +Inf and -Inf.  This fails until #248 is
!! fixed: today both give finite values, +/-5.64e102, the cube root of +/-huge().
subroutine test_cuberoot_inf(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  real :: pos_inf ! Positive infinity [A3]
  real :: neg_inf ! Negative infinity [A3]

  pos_inf = ieee_value(0., ieee_positive_inf)
  neg_inf = ieee_value(0., ieee_negative_inf)
  call check(error, cuberoot(pos_inf) == pos_inf, &
             more="cuberoot(+Inf) should be +Inf, not "//real_string(cuberoot(pos_inf))//issue_cbrt)
  call check(error, cuberoot(neg_inf) == neg_inf, &
             more="cuberoot(-Inf) should be -Inf, not "//real_string(cuberoot(neg_inf))//issue_cbrt)
end subroutine test_cuberoot_inf


!> Test the inverse property: log(exp(x)) = x
!!
!! This property test verifies that log_repro and exp_repro are consistent over the range -10 < x < 10, at points that
!! are evenly spaced and offset from zero, so that the test does not depend on a random sequence.  The error of the
!! round trip is a few units of round-off in x itself, or in 1 for abs(x) < 1, so it is compared with a tolerance
!! of 4 * epsilon(1.) * max(1., abs(x)).  The largest error is about an eighth of this tolerance, so an error of
!! a few ULP in either function fails this test.
subroutine test_exp_log_inverse_property(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  integer, parameter :: npts = 1000
  real, parameter :: tol = 4.0 * epsilon(1.0)
    ! Error tolerance relative to max(1, abs(x)) [nondim]

  real :: x
    ! Test input [nondim]
  real :: err, max_err
    ! Error relative to max(1, abs(x)) and its maximum [nondim]
  real :: x_max
    ! Input at maximum error [nondim]
  integer :: i

  max_err = 0.
  x_max = 0.
  do i = 1, npts
    x = (20. * (real(i) - 0.5)) / real(npts) - 10.
    err = abs(log_repro(exp_repro(x)) - x) / max(1., abs(x))
    if (err > max_err) then
      max_err = err
      x_max = x
    endif
  enddo

  print '(2x, "max error of log_repro(exp_repro(x)) / max(1, |x|) = ", ES9.2, " at x = ", ES22.15, &
        &", tolerance ", ES9.2)', max_err, x_max, tol
  call check(error, max_err <= tol, .true., &
             more="exp_repro/log_repro inverse property: max error / max(1, |x|) "//to_string(max_err)// &
             " at x = "//to_string(x_max))
end subroutine test_exp_log_inverse_property


!> Print a summary table of IEEE exception flags for various inputs
!!
!! The table shows which flags are raised by exp(), exp_repro(), log(), and log_repro() for different input
!! categories.  It is informational, except that for the inputs whose results are finite and well defined (exp_repro
!! at 0, 0.33, 709.78, -708.39, log(huge) and log(tiny), and log_repro at 0.33, 1000, 709.78 and log(huge)) the
!! functions must not raise the invalid, overflow or divide-by-zero flags.  The values that exp_repro and log_repro
!! return for +/-Inf, 0 and negative arguments are checked in the exp_repro and log_repro suites
!! (test_exp_pos_inf, test_exp_neg_inf, test_log_zero, test_log_pos_inf and test_log_negative).
!!
!! The intrinsic exp() and log() overflow and are invalid for some of these inputs, so this test must not be built
!! with floating point exception traps.
subroutine test_ieee_flags_summary(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, volatile :: x
    ! Input [nondim]
  real, volatile :: val_intrinsic, val_repro
    ! Intrinsic and reproducible results [nondim].  These are never read, but they are volatile so that the
    ! compiler cannot remove the calls that raise the flags.
  logical :: flags_intrinsic(5), flags_repro(5)
  logical :: flags_log_intrinsic(5), flags_log_repro(5)
  character(len=5) :: flag_str_intrinsic, flag_str_repro
  character(len=5) :: flag_str_log_intrinsic, flag_str_log_repro
  integer :: i
  logical :: bad_exp(12), bad_log(12)
    ! True if exp_repro or log_repro raised the invalid, overflow or divide-by-zero flag for an input

  ! Test cases: name, input value
  character(len=20) :: test_names(12)
  real :: test_values(12)
    ! Test inputs [nondim]

  if (.not.ieee_flags_supported()) then
    call skip_test(error, "IEEE exception flags are not supported on this platform.")
    return
  endif

  ! Define test cases
  test_names(1) = "exact (0)"
  test_values(1) = 0.

  test_names(2) = "normal"
  test_values(2) = 0.33

  test_names(3) = "overflow"
  test_values(3) = 1000.

  test_names(4) = "underflow"
  test_values(4) = -1000.

  test_names(5) = "near overflow"
  test_values(5) = 709.78

  test_names(6) = "near underflow"
  test_values(6) = -708.39

  test_names(7) = "largest float"
  test_values(7) = log_huge

  test_names(8) = "smallest normal"
  test_values(8) = log_tiny

  test_names(9) = "+Inf"
  test_values(9) = ieee_value(0., ieee_positive_inf)

  test_names(10) = "-Inf"
  test_values(10) = ieee_value(0., ieee_negative_inf)

  test_names(11) = "NaN"
  test_values(11) = ieee_value(0., ieee_quiet_nan)

  test_names(12) = "sNaN"
  test_values(12) = ieee_value(0., ieee_signaling_nan)

  print '(/, "IEEE flags summary:", 1x, "exp()", 3x, "exp_repro", 3x, "log()", 3x, "log_repro")'
  print '(a18, 2x, "IOUXZ", 3x, "IOUXZ", 7x, "IOUXZ", 3x, "IOUXZ")', ""

  do i = 1, 12
    x = test_values(i)

    ! Test intrinsic exp()
    call ieee_set_flag(ieee_all, .false.)
    val_intrinsic = exp(x)
    call get_flag_string(flags_intrinsic, flag_str_intrinsic)

    ! Test exp_repro()
    call ieee_set_flag(ieee_all, .false.)
    val_repro = exp_repro(x)
    call get_flag_string(flags_repro, flag_str_repro)

    ! Test intrinsic log()
    call ieee_set_flag(ieee_all, .false.)
    val_intrinsic = log(x)
    call get_flag_string(flags_log_intrinsic, flag_str_log_intrinsic)

    ! Test log_repro()
    call ieee_set_flag(ieee_all, .false.)
    val_repro = log_repro(x)
    call get_flag_string(flags_log_repro, flag_str_log_repro)

    bad_exp(i) = flags_repro(1) .or. flags_repro(2) .or. flags_repro(5)
    bad_log(i) = flags_log_repro(1) .or. flags_log_repro(2) .or. flags_log_repro(5)

    print '(a18, ": ", a5, 3x, a5, 7x, a5, 3x, a5)', &
        trim(test_names(i)), flag_str_intrinsic, flag_str_repro, &
        flag_str_log_intrinsic, flag_str_log_repro
  enddo

  do i = 1, 12
    if (any(i == [1, 2, 5, 6, 7, 8])) &
      call check(error, bad_exp(i), .false., &
                 more="exp_repro raises no invalid, overflow or divide-by-zero flag for "//trim(test_names(i)))
    if (any(i == [2, 3, 5, 7])) &
      call check(error, bad_log(i), .false., &
                 more="log_repro raises no invalid, overflow or divide-by-zero flag for "//trim(test_names(i)))
  enddo

contains
  subroutine get_flag_string(flags, str)
    logical, intent(out) :: flags(5)
    character(len=5), intent(out) :: str

    call ieee_get_flag(ieee_invalid, flags(1))
    call ieee_get_flag(ieee_overflow, flags(2))
    call ieee_get_flag(ieee_underflow, flags(3))
    call ieee_get_flag(ieee_inexact, flags(4))
    call ieee_get_flag(ieee_divide_by_zero, flags(5))

    str(1:1) = merge('I', '.', flags(1))
    str(2:2) = merge('O', '.', flags(2))
    str(3:3) = merge('U', '.', flags(3))
    str(4:4) = merge('X', '.', flags(4))
    str(5:5) = merge('Z', '.', flags(5))
  end subroutine get_flag_string
end subroutine test_ieee_flags_summary

end module MOM_intrinsic_functions_tests
