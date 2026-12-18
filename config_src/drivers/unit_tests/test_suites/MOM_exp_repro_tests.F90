! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Test-drive unit tests for exp_repro
!!
!! exp_repro is meant to give the same bits on every platform, and these tests check its results bit for bit
!! wherever the result is known exactly.  Except in test_exp_golden_near_ties, the results that are checked
!! exactly are the correctly rounded values, as computed at 300-bit precision.  The tests of subnormal results
!! require gradual underflow, which exp_repro relies on in its final rescaling, so they fail by design in a
!! build that flushes subnormals to zero.
module MOM_exp_repro_tests

use, intrinsic :: iso_fortran_env, only : int64
use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_class, operator(==), operator(/=)
use, intrinsic :: ieee_arithmetic, only : ieee_quiet_nan, ieee_signaling_nan
use, intrinsic :: ieee_arithmetic, only : ieee_positive_inf, ieee_negative_inf
use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_support_datatype, ieee_support_nan
use, intrinsic :: ieee_exceptions, only : ieee_set_flag, ieee_get_flag
use, intrinsic :: ieee_exceptions, only : ieee_support_flag, ieee_support_halting, ieee_get_halting_mode
use, intrinsic :: ieee_exceptions, only : ieee_all
use, intrinsic :: ieee_exceptions, only : ieee_invalid, ieee_overflow
use, intrinsic :: ieee_exceptions, only : ieee_underflow, ieee_inexact
use, intrinsic :: ieee_exceptions, only : ieee_divide_by_zero

use testdrive, only : error_type, new_unittest, skip_test, unittest_type
use MOM_testdrive_utils, only : check, check_ulp_accuracy, fail, to_string
use MOM_intrinsic_functions, only : exp_repro

implicit none ; private

public :: collect_exp_repro_tests

integer, parameter :: realquad = selected_real_kind(p=30, r=300)
  !< Potential real128 precision kind.  If unavailable, this will be negative.
integer, parameter :: realq = merge(realquad, kind(1.), realquad >= 0.)
  !< Placeholder real128 for declarations.  Unused if real128 is unavailable.

!> An input to exp_repro and the bit pattern of its expected result
type :: exp_golden_case
  real :: x !< The input, which is exactly representable [nondim]
  integer(kind=int64) :: bits !< The bit pattern of the expected result of exp_repro(x)
end type exp_golden_case

! Mathematical constants.  Each exp() value is the correctly rounded exponential of the double precision value
! of its input, as written here.
real, parameter :: ln2 = 0.69314718055994531
  !< ln(2) [nondim]
real, parameter :: half_ln2 = 0.34657359027997265
  !< ln(2)/2 [nondim]
real, parameter :: sqrt2 = 1.4142135623730950
  !< sqrt(2), and also exp(half_ln2) [nondim]
real, parameter :: exp1 = 2.7182818284590452
  !< e [nondim]
real, parameter :: inv_e = 0.36787944117144232
  !< 1/e [nondim]
real, parameter :: exp_033 = 1.3909681284637803
  !< exp(0.33) [nondim]
real, parameter :: exp_tiny_pos = 1.0000000000000010
  !< exp(1e-15) [nondim]
real, parameter :: exp_tiny_neg = 0.99999999999999900
  !< exp(-1e-15) [nondim]
real, parameter :: exp_709_78 = 1.7928227943945156e+308
  !< exp(709.78) [nondim]
real, parameter :: exp_neg_708_39 = 2.2394014988804678e-308
  !< exp(-708.39) [nondim]
real, parameter :: exp_neg2 = 0.13533528323661269
  !< exp(-2) [nondim]
real, parameter :: exp2 = 7.3890560989306502
  !< exp(2) [nondim]
real, parameter :: log_huge = 709.78271289338397
  !< log(huge()) [nondim]
real, parameter :: exp_log_huge = 1.7976931348622732e+308
  !< exp(log_huge) [nondim]
real, parameter :: log_tiny = -708.39641853226408
  !< log(tiny()) [nondim]
real, parameter :: exp_log_tiny = 2.2250738585072625e-308
  !< exp(log_tiny) [nondim]

real, parameter :: max_ulp_err = 0.51
  !< The largest error of exp_repro that the ULP sweeps accept, in units in the last place [nondim]
real, parameter :: max_ulp_err_subnormal = 0.76
  !< The largest error of exp_repro that the ULP sweeps accept for subnormal results, in units of the
  !! smallest subnormal value [nondim]

contains

!> True if the platform supports querying all of the IEEE exception flags used by these tests
logical function ieee_flags_supported()
  ieee_flags_supported = ieee_support_flag(ieee_overflow) &
      .and. ieee_support_flag(ieee_underflow) &
      .and. ieee_support_flag(ieee_inexact) &
      .and. ieee_support_flag(ieee_invalid) &
      .and. ieee_support_flag(ieee_divide_by_zero)
end function ieee_flags_supported


!> The bit pattern of a real value, written in hexadecimal
function bits_hex(val) result(str)
  real, intent(in) :: val !< The value whose bit pattern is written [nondim]
  character(len=16) :: str !< The bit pattern of val in hexadecimal

  write(str, '(z16.16)') transfer(val, 0_int64)
end function bits_hex


!> Check that a result has exactly the expected bit pattern, reporting both bit patterns if it does not
subroutine check_bits(error, val, expected_bits, message)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real, intent(in) :: val !< The result being tested [nondim]
  integer(kind=int64), intent(in) :: expected_bits !< The bit pattern of the expected result
  character(len=*), intent(in) :: message !< The failure message

  if (transfer(val, 0_int64) /= expected_bits) &
    call fail(error, message, "result bits Z'"//bits_hex(val)//"', expected Z'"// &
              bits_hex(transfer(expected_bits, 1.))//"'")
end subroutine check_bits


!> Test that exp_repro(0) = 1 exactly
subroutine test_exp_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val
    ! Result [nondim]

  val = exp_repro(0.)

  print '(2x, "exp_repro(0) = ", ES22.15)', val

  call check(error, val == 1., "exp_repro(0) should equal 1 exactly")
end subroutine test_exp_zero


!> Test that exp_repro(-0) = 1 exactly
subroutine test_exp_neg_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val
    ! Result [nondim]

  val = exp_repro(-0.)

  print '(2x, "exp_repro(-0) = ", ES22.15)', val

  call check(error, val == 1., "exp_repro(-0) should equal 1 exactly")
end subroutine test_exp_neg_zero


!> Test that exp_repro(1) is the correctly rounded value of e
subroutine test_exp_one(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val
    ! Result [nondim]

  val = exp_repro(1.)

  print '(2x, "exp_repro(1) = ", ES22.15, ", bits = ", a)', val, bits_hex(val)

  call check_bits(error, val, transfer(exp1, 0_int64), "exp_repro(1) should be the correctly rounded value")
end subroutine test_exp_one


!> Test that exp_repro(-1) is the correctly rounded value of 1/e
subroutine test_exp_neg_one(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val
    ! Result [nondim]

  val = exp_repro(-1.)

  print '(2x, "exp_repro(-1) = ", ES22.15, ", bits = ", a)', val, bits_hex(val)

  call check_bits(error, val, transfer(inv_e, 0_int64), "exp_repro(-1) should be the correctly rounded value")
end subroutine test_exp_neg_one


!> Test that exp_repro at a general value (0.33) is the correctly rounded value
subroutine test_exp_general(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val
    ! Result [nondim]

  val = exp_repro(0.33)

  print '(2x, "exp_repro(0.33) = ", ES22.15, ", bits = ", a)', val, bits_hex(val)

  call check_bits(error, val, transfer(exp_033, 0_int64), "exp_repro(0.33) should be the correctly rounded value")
end subroutine test_exp_general


!> Test exp_repro at range reduction boundary: ln(2)
subroutine test_exp_ln2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val
    ! Result [nondim]

  val = exp_repro(ln2)

  print '(2x, "exp_repro(ln2) = ", ES22.15, ", bits = ", a)', val, bits_hex(val)

  ! The double precision value of ln(2) is low by 2.3e-17, so the exact result is 0.21 ULP below 2.
  call check_bits(error, val, transfer(2., 0_int64), "exp_repro(ln(2)) should equal 2")
end subroutine test_exp_ln2


!> Test exp_repro at range reduction boundary: -ln(2)
subroutine test_exp_neg_ln2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val
    ! Result [nondim]

  val = exp_repro(-ln2)

  print '(2x, "exp_repro(-ln2) = ", ES22.15, ", bits = ", a)', val, bits_hex(val)

  call check_bits(error, val, transfer(0.5, 0_int64), "exp_repro(-ln(2)) should equal 0.5")
end subroutine test_exp_neg_ln2


!> Test exp_repro at half the range reduction boundary: 0.5*ln(2)
subroutine test_exp_half_ln2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val
    ! Result [nondim]

  val = exp_repro(half_ln2)

  print '(2x, "exp_repro(ln2/2) = ", ES22.15, ", bits = ", a)', val, bits_hex(val)

  ! The exact result is 0.009 ULP from a rounding tie, but it is the same with and without FMA contraction.
  call check_bits(error, val, transfer(sqrt2, 0_int64), "exp_repro(0.5*ln(2)) should be the correctly rounded value")
end subroutine test_exp_half_ln2


!> Test exp_repro with tiny argument (tests 1 + x accuracy)
subroutine test_exp_tiny_pos(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val
    ! Result [nondim]

  val = exp_repro(1.0e-15)

  print '(2x, "exp_repro(1e-15) = ", ES22.15, ", bits = ", a)', val, bits_hex(val)

  ! The exact result, 1 + 4.5036 ULP, is 0.004 ULP from a rounding tie, but it is the same with and without
  ! FMA contraction.
  call check_bits(error, val, transfer(exp_tiny_pos, 0_int64), &
                  "exp_repro(1e-15) should be the correctly rounded value")
end subroutine test_exp_tiny_pos


!> Test exp_repro with tiny negative argument
subroutine test_exp_tiny_neg(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val
    ! Result [nondim]

  val = exp_repro(-1.0e-15)

  print '(2x, "exp_repro(-1e-15) = ", ES22.15, ", bits = ", a)', val, bits_hex(val)

  call check_bits(error, val, transfer(exp_tiny_neg, 0_int64), &
                  "exp_repro(-1e-15) should be the correctly rounded value")
end subroutine test_exp_tiny_neg


!> Test exp_repro overflow behavior: exp(1000)
subroutine test_exp_overflow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: x, val, ref
    ! Input, result, and reference [nondim]

  x = 1000.
  ref = ieee_value(0., ieee_positive_inf)
  val = exp_repro(x)

  print '(2x, "exp_repro(1000) = ", ES22.15)', val

  call check(error, val == ref, "exp_repro(1000) should overflow to +Inf")
end subroutine test_exp_overflow


!> Test exp_repro extreme overflow behavior: exp(10000)
subroutine test_exp_extreme_overflow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: x, val, ref
    ! Input, result, and reference [nondim]

  x = 10000.
  ref = ieee_value(0., ieee_positive_inf)
  val = exp_repro(x)

  print '(2x, "exp_repro(10000) = ", ES22.15)', val

  call check(error, val == ref, "exp_repro(10000) should overflow to +Inf")
end subroutine test_exp_extreme_overflow


!> Test that exp_repro overflows to +Inf between log(huge) and 1025 ln(2)
!!
!! exp_repro clamps its input to at most 1025 ln(2) = 710.476 before the range reduction, so the inputs of
!! test_exp_overflow and test_exp_extreme_overflow both take the path of x = 1025 ln(2).  The inputs here lie
!! between log(huge) and that clamping value, where the overflow comes from the bias applied to large exponents.
subroutine test_exp_overflow_window(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: x(4)
    ! Inputs [nondim]
  real :: val
    ! Result [nondim]
  integer :: i

  x(:) = [nearest(log_huge, 1.), 709.79, 710.0, 710.4]

  do i = 1, size(x)
    val = exp_repro(x(i))
    print '(2x, "exp_repro(", ES22.15, ") = ", ES22.15, ", bits = ", a)', x(i), val, bits_hex(val)
    call check(error, val == ieee_value(0., ieee_positive_inf), &
               "exp_repro("//to_string(x(i))//") should overflow to +Inf", &
               more="result bits Z'"//bits_hex(val)//"'")
  enddo
end subroutine test_exp_overflow_window


!> Test exp_repro underflow behavior: exp(-1000)
subroutine test_exp_underflow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: x, val, ref
    ! Input, result, and reference [nondim]

  x = -1000.
  ref = 0.
  val = exp_repro(x)

  print '(2x, "exp_repro(-1000) = ", ES22.15)', val

  call check(error, val == ref, "exp_repro(-1000) should underflow to 0")
end subroutine test_exp_underflow


!> Test exp_repro extreme underflow behavior: exp(-10000)
subroutine test_exp_extreme_underflow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: x, val, ref
    ! Input, result, and reference [nondim]

  x = -10000.
  ref = 0.
  val = exp_repro(x)

  print '(2x, "exp_repro(-10000) = ", ES22.15)', val

  call check(error, val == ref, "exp_repro(-10000) should underflow to 0")
end subroutine test_exp_extreme_underflow


!> Test that exp_repro near the overflow boundary (709.78) is the correctly rounded value
subroutine test_exp_near_overflow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val
    ! Result [nondim]

  val = exp_repro(709.78)

  print '(2x, "exp_repro(709.78) = ", ES22.15, ", bits = ", a)', val, bits_hex(val)

  call check_bits(error, val, transfer(exp_709_78, 0_int64), &
                  "exp_repro(709.78) should be the correctly rounded value")
end subroutine test_exp_near_overflow


!> Test that exp_repro near the underflow boundary (-708.39) is the correctly rounded value
subroutine test_exp_near_underflow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val
    ! Result [nondim]

  val = exp_repro(-708.39)

  print '(2x, "exp_repro(-708.39) = ", ES22.15, ", bits = ", a)', val, bits_hex(val)

  call check_bits(error, val, transfer(exp_neg_708_39, 0_int64), &
                  "exp_repro(-708.39) should be the correctly rounded value")
end subroutine test_exp_near_underflow


!> Test exp_repro in the subnormal region (-745.13), where the result is the smallest subnormal value
!!
!! The exact value of exp(-745.13) is 0.50161 times the smallest subnormal value, 0.16% above the rounding tie
!! between 0 and nearest(0., 1.), so this checks that the result is correctly rounded with gradual underflow.
!! A build that flushes subnormals to zero returns 0 and fails this test by design.
subroutine test_exp_subnormal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val
    ! Result [nondim]

  val = exp_repro(-745.13)

  print '(2x, "exp_repro(-745.13) = ", ES22.15, ", bits = ", a)', val, bits_hex(val)

  call check_bits(error, val, transfer(nearest(0., 1.), 0_int64), &
                  "exp_repro(-745.13) should be the smallest subnormal value")
end subroutine test_exp_subnormal


!> Test exp_repro at a subnormal result with several significant bits (-740)
!!
!! The exact value of exp(-740) is 84.78 times the smallest subnormal value, so the correctly rounded result has
!! the bit pattern 85 (Z'55').  This checks the scaling of subnormal results more closely than a result with a
!! single bit.  A build that flushes subnormals to zero returns 0 and fails this test by design.
subroutine test_exp_subnormal_bits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val
    ! Result [nondim]

  val = exp_repro(-740.)

  print '(2x, "exp_repro(-740) = ", ES22.15, ", bits = ", a)', val, bits_hex(val)

  call check_bits(error, val, 85_int64, "exp_repro(-740) should be 85 times the smallest subnormal value")
end subroutine test_exp_subnormal_bits


!> Test that exp_repro at log(huge) is the correctly rounded value
subroutine test_exp_largest_float(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val
    ! Result [nondim]

  val = exp_repro(log_huge)

  print '(2x, "exp_repro(log(huge)) = ", ES22.15, ", bits = ", a)', val, bits_hex(val)

  call check_bits(error, val, transfer(exp_log_huge, 0_int64), &
                  "exp_repro(log(huge)) should be the correctly rounded value")
end subroutine test_exp_largest_float


!> Test that exp_repro at log(tiny) is the correctly rounded value
subroutine test_exp_smallest_float(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val
    ! Result [nondim]

  val = exp_repro(log_tiny)

  print '(2x, "exp_repro(log(tiny)) = ", ES22.15, ", bits = ", a)', val, bits_hex(val)

  call check_bits(error, val, transfer(exp_log_tiny, 0_int64), &
                  "exp_repro(log(tiny)) should be the correctly rounded value")
end subroutine test_exp_smallest_float


!> Test exp_repro(+Inf) = +Inf
subroutine test_exp_pos_inf(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: x, val, ref
    ! Input, result, and reference [nondim]

  x = ieee_value(0., ieee_positive_inf)
  ref = ieee_value(0., ieee_positive_inf)
  val = exp_repro(x)

  print '(2x, "exp_repro(+Inf) = ", ES22.15)', val

  call check(error, val == ref, "exp_repro(+Inf) should equal +Inf")
end subroutine test_exp_pos_inf


!> Test exp_repro(-Inf) = 0
subroutine test_exp_neg_inf(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: x, val
    ! Input and result [nondim]

  x = ieee_value(0., ieee_negative_inf)
  val = exp_repro(x)

  print '(2x, "exp_repro(-Inf) = ", ES22.15)', val

  call check(error, val == 0., "exp_repro(-Inf) should equal 0")
end subroutine test_exp_neg_inf


!> Test exp_repro(NaN) = NaN
subroutine test_exp_nan(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: x, val
    ! Input and result [nondim]

  x = ieee_value(0., ieee_quiet_nan)
  val = exp_repro(x)

  print '(2x, "exp_repro(NaN) = ", ES22.15)', val

  call check(error, ieee_is_nan(val), "exp_repro(NaN) should be NaN")
end subroutine test_exp_nan


!> Test exp_repro(-NaN) = NaN
subroutine test_exp_neg_nan(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: x, val
    ! Input and result [nondim]

  x = -ieee_value(0., ieee_quiet_nan)
  val = exp_repro(x)

  print '(2x, "exp_repro(-NaN) = ", ES22.15)', val

  call check(error, ieee_is_nan(val), "exp_repro(-NaN) should be NaN")
end subroutine test_exp_neg_nan


!> Test that exp_repro(sNaN) returns a quiet NaN and raises the invalid flag
!!
!! exp_repro returns x + x for a NaN input so that a signalling NaN signals, as an arithmetic operation would.
subroutine test_exp_signaling_nan(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real, volatile :: x, val
    ! Input and result [nondim]
  logical :: flag_invalid, halting

  if (.not.(ieee_support_datatype(x) .and. ieee_support_nan(x) .and. ieee_support_flag(ieee_invalid, x))) then
    call skip_test(error, "IEEE NaNs or the invalid flag are not supported on this platform.")
    return
  endif
  if (ieee_support_halting(ieee_invalid)) then
    call ieee_get_halting_mode(ieee_invalid, halting)
    if (halting) then
      call skip_test(error, "The program halts on invalid operations.")
      return
    endif
  endif

  x = ieee_value(x, ieee_signaling_nan)
  if (ieee_class(x) /= ieee_signaling_nan) then
    call skip_test(error, "A signalling NaN cannot be created on this platform.")
    return
  endif

  call ieee_set_flag(ieee_all, .false.)
  val = exp_repro(x)
  call ieee_get_flag(ieee_invalid, flag_invalid)

  print '(2x, "exp_repro(sNaN) = ", ES22.15, ", bits = ", a)', val, bits_hex(val)

  call check(error, ieee_class(val) == ieee_quiet_nan, "exp_repro(sNaN) should be a quiet NaN")
  call check(error, flag_invalid, "exp_repro(sNaN) should raise invalid")
end subroutine test_exp_signaling_nan


!> Test exp_repro against the bit patterns of its results over a sweep that uses every lookup-table entry
!!
!! The inputs are x = 2857 i / 4096 for i = -79 to 79, which are exact.  Each step in i advances ndiv x / ln(2)
!! by about 128.8, so the subdivision index idiv takes all 128 values and K spans -80 to 79.  A change of one
!! ULP in any entry of idiv_scale_lookup changes at least one of these results.
!!
!! The expected bit patterns are the results of a build without FMA contraction.  Each is the correctly rounded
!! value of exp(x), computed at 300-bit precision, and each exact value is at least 0.015 ULP from a rounding
!! tie, so these results are the same with FMA contraction (-O2 -mfma) and should not depend on the order of
!! evaluation.  test_exp_golden_near_ties checks inputs that do.
subroutine test_exp_golden_sweep(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  integer, parameter :: imax = 79
    ! The largest index in the sweep
  integer(kind=int64), parameter :: golden_bits(-imax:imax) = [ &
    int(z'3AF6ABCE3EC87CB4', int64), int(z'3B06C52E389A01FE', int64), int(z'3B16DEAA991D84DA', int64), &
    int(z'3B26F843801CD45A', int64), int(z'3B3711F90D8553E5', int64), int(z'3B472BCB61682308', int64), &
    int(z'3B5745BA9BFA457D', int64), int(z'3B675FC6DD94CB4C', int64), int(z'3B7779F046B4F92D', int64), &
    int(z'3B879436F7FC710A', int64), int(z'3B97AE9B12315AB4', int64), int(z'3BA7C91CB63E8CC0', int64), &
    int(z'3BB7E3BC0533B59C', int64), int(z'3BC7FE79204584C7', int64), int(z'3BD8195428CDD43D', int64), &
    int(z'3BE8344D404BD211', int64), int(z'3BF84F6488642A36', int64), int(z'3C086A9A22E13070', int64), &
    int(z'3C1885EE31B30A80', int64), int(z'3C28A160D6EFDA76', int64), int(z'3C38BCF234D3E934', int64), &
    int(z'3C48D8A26DC1D123', int64), int(z'3C58F471A442A916', int64), int(z'3C69105FFB062F5E', int64), &
    int(z'3C792C6D94E2F50C', int64), int(z'3C89489A94D68967', int64), int(z'3C9964E71E05A58F', int64), &
    int(z'3CA9815353BC5856', int64), int(z'3CB99DDF596E3241', int64), int(z'3CC9BA8B52B671C5', int64), &
    int(z'3CD9D75763582FAC', int64), int(z'3CE9F443AF3E8BB5', int64), int(z'3CFA11505A7CD95D', int64), &
    int(z'3D0A2E7D894ECCE0', int64), int(z'3D1A4BCB6018A86A', int64), int(z'3D2A693A0367697A', int64), &
    int(z'3D3A86C997F0F67D', int64), int(z'3D4AA47A42944C92', int64), int(z'3D5AC24C2859AD8C', int64), &
    int(z'3D6AE03F6E72CE20', int64), int(z'3D7AFE543A3B044B', int64), int(z'3D8B1C8AB13775E8', int64), &
    int(z'3D9B3AE2F9174781', int64), int(z'3DAB595D37B3CB49', int64), int(z'3DBB77F99310B057', int64), &
    int(z'3DCB96B8315C3210', int64), int(z'3DDBB59938EF47C1', int64), int(z'3DEBD49CD04DD47B', int64), &
    int(z'3DFBF3C31E26D717', int64), int(z'3E0C130C49549A7B', int64), int(z'3E1C327878DCE60B', int64), &
    int(z'3E2C5207D3F12E59', int64), int(z'3E3C71BA81EEC605', int64), int(z'3E4C9190AA5F0EDA', int64), &
    int(z'3E5CB18A74F7AB19', int64), int(z'3E6CD1A8099AAF07', int64), int(z'3E7CF1E99056D2A5', int64), &
    int(z'3E8D124F3167A3AB', int64), int(z'3E9D32D91535B7B8', int64), int(z'3EAD53876456DEB3', int64), &
    int(z'3EBD745A478E5571', int64), int(z'3ECD9551E7CCF885', int64), int(z'3EDDB66E6E31775A', int64), &
    int(z'3EEDD7B004088773', int64), int(z'3EFDF916D2CD17F7', int64), int(z'3F0E1AA304288568', int64), &
    int(z'3F1E3C54C1F2CD9C', int64), int(z'3F2E5E2C3632C3EF', int64), int(z'3F3E80298B1E45AC', int64), &
    int(z'3F4EA24CEB1A6EB6', int64), int(z'3F5EC49680BBCE66', int64), int(z'3F6EE70676C69CA7', int64), &
    int(z'3F7F099CF82EEF54', int64), int(z'3F8F2C5A3018EFC2', int64), int(z'3F9F4F3E49D91095', int64), &
    int(z'3FAF724970F443CC', int64), int(z'3FBF957BD1203106', int64), int(z'3FCFB8D596436C07', int64), &
    int(z'3FDFDC56EC75AB7F', int64), int(z'3FF0000000000000', int64), int(z'400011E87EAE85A2', int64), &
    int(z'401023E5089C9BCF', int64), int(z'402035F5B43977E0', int64), int(z'4030481A980D6B50', int64), &
    int(z'40405A53CAB9FFDF', int64), int(z'40506CA162FA13C7', int64), int(z'40607F0377A1F61A', int64), &
    int(z'4070917A1F9F8336', int64), int(z'4080A40571FA4164', int64), int(z'4090B6A585D37D8F', int64), &
    int(z'40A0C95A7266681C', int64), int(z'40B0DC244F0831E7', int64), int(z'40C0EF033328295C', int64), &
    int(z'40D101F7364FD7B2', int64), int(z'40E1150070231E45', int64), int(z'40F1281EF8605416', int64), &
    int(z'41013B52E6E06363', int64), int(z'41114E9C5396E76D', int64), int(z'412161FB56924A52', int64), &
    int(z'4131757007FBE30F', int64), int(z'414188FA801813A7', int64), int(z'41519C9AD7466761', int64), &
    int(z'4161B0512601B137', int64), int(z'4171C41D84E02A56', int64), int(z'4181D8000C9390CE', int64), &
    int(z'4191EBF8D5E9465F', int64), int(z'41A20007F9CA6F65', int64), int(z'41B2142D913C11EF', int64), &
    int(z'41C22869B55F34EF', int64), int(z'41D23CBC7F70FF95', int64), int(z'41E2512608CAD8C9', int64), &
    int(z'41F265A66AE286CB', int64), int(z'42027A3DBF4A4EF1', int64), int(z'42128EEC1FB1158F', int64), &
    int(z'4222A3B1A5E27DFF', int64), int(z'4232B88E6BC70ACC', int64), int(z'4242CD828B643E06', int64), &
    int(z'4252E28E1EDCB9B5', int64), int(z'4262F7B140706072', int64), int(z'42730CEC0A7C7623', int64), &
    int(z'4283223E977BC0E3', int64), int(z'429337A90206AA02', int64), int(z'42A34D2B64D35F36', int64), &
    int(z'42B362C5DAB5F3EA', int64), int(z'42C378787EA082B7', int64), int(z'42D38E436BA34EFA', int64), &
    int(z'42E3A426BCECE69F', int64), int(z'42F3BA228DCA43FF', int64), int(z'4303D036F9A6EFF3', int64), &
    int(z'4313E6641C0D2406', int64), int(z'4323FCAA10A5ECCC', int64), int(z'43341308F3394C68', int64), &
    int(z'43442980DFAE5D2E', int64), int(z'43544011F20B7471', int64), int(z'436456BC46764579', int64), &
    int(z'43746D7FF934049F', int64), int(z'4384845D26A98A8D', int64), int(z'43949B53EB5B77AB', int64), &
    int(z'43A4B26463EE57B2', int64), int(z'43B4C98EAD26C562', int64), int(z'43C4E0D2E3E98E66', int64), &
    int(z'43D4F831253BD760', int64), int(z'43E50FA98E434017', int64), int(z'43F5273C3C4607D5', int64), &
    int(z'44053EE94CAB31EB', int64), int(z'441556B0DCFAAA58', int64), int(z'44256E930ADD6AA8', int64), &
    int(z'4435868FF41D9EE8', int64), int(z'44459EA7B6A6CAD6', int64), int(z'4455B6DA7085EF30', int64), &
    int(z'4465CF283FE9AF2D', int64), int(z'4475E79143227627', int64), int(z'4486001598A29D66', int64), &
    int(z'449618B55EFE921F', int64), int(z'44A63170B4ECFB93', int64), int(z'44B64A47B946E160', int64), &
    int(z'44C6633A8B07D1FD', int64), int(z'44D67C49494E095C', int64), int(z'44E69574135A97BC', int64) ]
    ! Bit patterns of exp_repro(2857 i / 4096)

  real :: x, val
    ! Input and result [nondim]
  integer :: i, nfail

  nfail = 0
  do i = -imax, imax
    x = real(2857 * i) / 4096.
    val = exp_repro(x)
    if (transfer(val, 0_int64) /= golden_bits(i)) then
      nfail = nfail + 1
      print '(2x, "exp_repro(", ES22.15, ") bits = ", a, ", expected ", a)', &
          x, bits_hex(val), bits_hex(transfer(golden_bits(i), 1.))
    endif
  enddo

  print '(2x, "Tested ", i0, " inputs; ", i0, " differ from the expected bit patterns")', 2*imax + 1, nfail

  call check(error, nfail == 0, "exp_repro results differ from the expected bit patterns", &
             more=to_string(nfail)//" of "//to_string(2*imax + 1)//" results differ")
end subroutine test_exp_golden_sweep


!> Test exp_repro against the bit patterns of its results at special inputs
!!
!! The inputs are exact and include the normal range, the large exponents (K > Kmax) and small exponents
!! (K < Kmin) for which exp_repro applies an exponent bias, and the subnormal range.  -708.3984375 is in the
!! narrow interval just below log(tiny) where e < 1 and K = minexponent - 1.  As in test_exp_golden_sweep, each
!! expected bit pattern is the correctly rounded value, at least 0.05 ULP from a rounding tie, and is the same
!! with and without FMA contraction.
subroutine test_exp_golden_values(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(exp_golden_case), parameter :: cases(29) = [ &
    exp_golden_case(0., int(z'3FF0000000000000', int64)), &
    exp_golden_case(1., int(z'4005BF0A8B145769', int64)), &
    exp_golden_case(-1., int(z'3FD78B56362CEF38', int64)), &
    exp_golden_case(0.5, int(z'3FFA61298E1E069C', int64)), &
    exp_golden_case(-2., int(z'3FC152AAA3BF81CC', int64)), &
    exp_golden_case(10., int(z'40D5829DCF950560', int64)), &
    exp_golden_case(-10., int(z'3F07CD79B5647C9B', int64)), &
    exp_golden_case(100., int(z'48F3494A9B171BF5', int64)), &
    exp_golden_case(-100., int(z'36EA8C1F14E2AF5D', int64)), &
    exp_golden_case(700., int(z'7F0D945DF4F8EC8E', int64)), &
    exp_golden_case(-700., int(z'00D14F2B0FB9307F', int64)), &
    exp_golden_case(708.5, int(z'7FD1BF058BC994AD', int64)), &
    exp_golden_case(709., int(z'7FDD422D2BE5DC9B', int64)), &
    exp_golden_case(709.5, int(z'7FE81E9B4B52D0C9', int64)), &
    exp_golden_case(709.75, int(z'7FEEF85A11E73F2D', int64)), &
    exp_golden_case(709.78125, int(z'7FEFF40655482D39', int64)), &
    exp_golden_case(-708., int(z'0017C8AB2288C9AB', int64)), &
    exp_golden_case(-708.25, int(z'001285DC1B5961F1', int64)), &
    exp_golden_case(-708.375, int(z'001058AD344B8506', int64)), &
    exp_golden_case(-708.3984375, int(z'000FF7BD1835A746', int64)), &
    exp_golden_case(-708.40625, int(z'000FD7ED783FBBD5', int64)), &
    exp_golden_case(-708.5, int(z'000E6CF6D08897AC', int64)), &
    exp_golden_case(-710., int(z'00033802FD28B3C3', int64)), &
    exp_golden_case(-720., int(z'0000000993B4DC95', int64)), &
    exp_golden_case(-730., int(z'00000000001C7EA3', int64)), &
    exp_golden_case(-744., int(z'0000000000000002', int64)), &
    exp_golden_case(-745., int(z'0000000000000001', int64)), &
    exp_golden_case(2.**(-30), int(z'3FF0000000400000', int64)), &
    exp_golden_case(-2.**(-30), int(z'3FEFFFFFFF800000', int64)) ]
    ! Inputs and the bit patterns of their results

  real :: val
    ! Result [nondim]
  integer :: i

  do i = 1, size(cases)
    val = exp_repro(cases(i)%x)
    print '(2x, "exp_repro(", ES22.15, ") = ", ES22.15, ", bits = ", a)', cases(i)%x, val, bits_hex(val)
    call check_bits(error, val, cases(i)%bits, &
                    "exp_repro("//to_string(cases(i)%x)//") differs from the expected bit pattern")
  enddo
end subroutine test_exp_golden_values


!> Test exp_repro against the bit patterns of its results at inputs within 0.005 ULP of a rounding tie
!!
!! At these inputs the result depends on the order of evaluation in MOM_exp.F90, so this test detects FMA
!! contraction, or any other change to the evaluation order (such as Horner instead of Estrin evaluation of the
!! polynomial), that changes the bits of exp_repro.  The expected bit patterns are the results without FMA
!! contraction, which is how the unit tests are built (-O0).  They are not all correctly rounded: exp_repro is
!! accurate to about 0.505 ULP, and its contract is reproducibility rather than correct rounding.  The inputs are
!! given as bit patterns, with their decimal values in the comments.
subroutine test_exp_golden_near_ties(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  integer(kind=int64), parameter :: x_bits(5) = [ &
    int(z'C022578D4FDF3B64', int64), & ! -9.171
    int(z'C0141BA5E353F7CF', int64), & ! -5.027
    int(z'C00CF9DB22D0E560', int64), & ! -3.622
    int(z'C084BC6666666666', int64), & ! -663.55
    int(z'408617083126E979', int64) ] ! 706.879
    ! Bit patterns of the inputs
  integer(kind=int64), parameter :: golden_bits(5) = [ &
    int(z'3F1B442833FF239C', int64), & ! correctly rounded: Z'3F1B442833FF239D'
    int(z'3F7ADD0A3FE0660A', int64), & ! correctly rounded
    int(z'3F9B5EE3E06A993A', int64), & ! correctly rounded: Z'3F9B5EE3E06A993B'
    int(z'0419FC9D30DC1901', int64), & ! correctly rounded: Z'0419FC9D30DC1900'
    int(z'7FAC114697743B45', int64) ] ! correctly rounded: Z'7FAC114697743B44'
    ! Bit patterns of the results without FMA contraction

  real :: x, val
    ! Input and result [nondim]
  integer :: i

  do i = 1, size(x_bits)
    x = transfer(x_bits(i), 1.)
    val = exp_repro(x)
    print '(2x, "exp_repro(", ES22.15, ") = ", ES22.15, ", bits = ", a)', x, val, bits_hex(val)
    call check_bits(error, val, golden_bits(i), "exp_repro("//to_string(x)//") differs from the result "// &
                    "without FMA contraction: MOM_exp.F90 was contracted or its evaluation order changed")
  enddo
end subroutine test_exp_golden_near_ties


!> Test ULP accuracy over a range of values [-10, 10]
!!
!! exp_repro returns the correctly rounded result except within a few thousandths of an ULP of a rounding tie,
!! so its largest error over this sweep is 0.5050 ULP without FMA contraction, and 0.504 to 0.506 ULP with it
!! (depending on whether the input grid is also contracted).  The quad-precision reference is accurate to about
!! 1e-34 and adds nothing significant, so the bound of 0.51 ULP has little slack, and a loss of accuracy such as
!! dropping the idiv_residual correction (0.996 ULP) fails.
subroutine test_exp_ulp_accuracy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  integer, parameter :: npts = 100000
  real, parameter :: xmin = -10.
    ! Lower input bound [nondim]
  real, parameter :: xmax = 10.
    ! Upper input bound [nondim]

  real :: x(npts)
    ! Input grid [nondim]
  real :: I_npts
    ! Reciprocal grid interval count [nondim]

  real :: val(npts), val_vec(npts)
    ! Scalar and vector exp_repro results [nondim]
  real :: val_exp(npts), val_exp_vec(npts)
    ! Scalar and vector exp results [nondim]
  real(kind=realq) :: val_quad(npts), val_quad_vec(npts)
    ! Scalar and vector quad references [nondim]

  integer :: i

  ! Generate test points
  if (realquad < 0) then
    call skip_test(error, "Quad precision is unavailable.")
    return
  endif

  I_npts = 1. / (npts - 1)
  do i = 1, npts
    x(i) = xmin + (i - 1) * ((xmax - xmin) * I_npts)
  enddo

  ! Several libraries have scalar and vector implementations, chosen at the
  ! discretion of the compiler.  The following attempts to test each case.

  ! Scalar evaluations
  do i = 1, npts
    val_exp(i) = exp(x(i))
    val(i) = exp_repro(x(i))
    val_quad(i) = exp(real(x(i), realq))

    ! Impossible branch to prevent vectorization
    if (val(i) < 0.) exit
  enddo

  ! Vector-favorable evaluation
  val_exp_vec = exp(x)
  val_vec = exp_repro(x)
  val_quad_vec = exp(real(x, realq))

  ! Assert that exp_repro() is within max_ulp_err.
  print '(1x,a)', '=== scalar exp_repro() accuracy'
  call check_ulp_accuracy(error, x, val, val_quad, max_ulp_tol=max_ulp_err)

  ! We expect scalar and vector implementations to agree.
  call check(error, all(val == val_vec), 'Scalar and vector exp_repro() do not agree')
  print '(1x,a)', '=== vector exp_repro() matches scalar'

  ! exp() accuracy is provided for comparison.
  print '(1x,a)', '=== scalar exp() accuracy'
  call check_ulp_accuracy(error, x, val_exp, val_quad)

  if (all(val_exp == val_exp_vec)) then
    print '(1x,a)', '=== vector exp() matches scalar'
  else
    print '(1x,a)', '=== vector exp() accuracy'
    call check_ulp_accuracy(error, x, val_exp_vec, val_quad_vec)
  endif
end subroutine test_exp_ulp_accuracy


!> Check the ULP accuracy of exp_repro over a range of inputs against a quad-precision reference
!!
!! check_ulp_accuracy measures errors in units of spacing(), which is tiny() for results below about 2**-969
!! rather than the spacing of the subnormal values, so the errors here are measured in units of the spacing of
!! double precision values at the reference value, which is nearest(0., 1.) for subnormal values.  Normal results
!! must be within max_ulp_err.  A subnormal result is rounded twice, once to 53 bits and once to the precision
!! of the subnormal value, so its error can be up to 0.75 ULP, and it must be within max_ulp_err_subnormal.
subroutine check_exp_ulp_range(error, xmin, xmax)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real, intent(in) :: xmin !< Lower input bound [nondim]
  real, intent(in) :: xmax !< Upper input bound, at most log(huge) [nondim]

  integer, parameter :: npts = 100000

  real :: x, val
    ! Input and exp_repro result [nondim]
  real(kind=realq) :: ref
    ! Quad reference [nondim]
  real(kind=realq) :: ulp
    ! Spacing of double precision values at the reference [nondim]
  real(kind=realq) :: ulp_err
    ! Error of exp_repro in ULP [nondim]
  real(kind=realq) :: max_ulp(2)
    ! Largest errors for normal and subnormal results in ULP [nondim]
  real :: x_max_ulp(2)
    ! Inputs at the largest errors for normal and subnormal results [nondim]
  real :: I_npts
    ! Reciprocal grid interval count [nondim]
  integer :: count_pts(2), count_half_ulp(2)
  integer :: i, n

  max_ulp(:) = 0. ; x_max_ulp(:) = 0. ; count_pts(:) = 0 ; count_half_ulp(:) = 0

  I_npts = 1. / (npts - 1)
  do i = 1, npts
    x = min(xmin + (i - 1) * ((xmax - xmin) * I_npts), xmax)
    val = exp_repro(x)
    ref = exp(real(x, realq))

    ulp = scale(1._realq, max(exponent(ref), minexponent(1.)) - digits(1.))
    ulp_err = abs(real(val, realq) - ref) / ulp
    ! A NaN result is as wrong as a result can be.
    if (ieee_is_nan(val)) ulp_err = huge(1.)

    ! Index 1 is for normal results and 2 for subnormal results.
    n = merge(2, 1, ref < tiny(1.))
    count_pts(n) = count_pts(n) + 1
    if (ulp_err >= 0.5) count_half_ulp(n) = count_half_ulp(n) + 1
    if (ulp_err > max_ulp(n)) then
      max_ulp(n) = ulp_err
      x_max_ulp(n) = x
    endif
  enddo

  print '(2x, "Tested ", i0, " points with normal results and ", i0, " with subnormal results")', &
      count_pts(1), count_pts(2)
  print '(2x, "max ULP err, normal results:", t36, ES12.5, " at input = ", ES23.15E3, "; ", i0, " above 0.5 ULP")', &
      real(max_ulp(1)), x_max_ulp(1), count_half_ulp(1)
  if (count_pts(2) > 0) &
    print '(2x, "max ULP err, subnormal results:", t36, ES12.5, " at input = ", ES23.15E3, "; ", i0, &
          &" above 0.5 ULP")', real(max_ulp(2)), x_max_ulp(2), count_half_ulp(2)

  if (.not.(max_ulp(1) < max_ulp_err)) &
    call fail(error, "Max ULP error of exp_repro exceeds tolerance for normal results", &
              "the error is "//to_string(real(max_ulp(1)))//" ULP at input "//to_string(x_max_ulp(1))// &
              ", but the tolerance is "//to_string(max_ulp_err))
  if (.not.(max_ulp(2) < max_ulp_err_subnormal)) &
    call fail(error, "Max ULP error of exp_repro exceeds tolerance for subnormal results", &
              "the error is "//to_string(real(max_ulp(2)))//" ULP at input "//to_string(x_max_ulp(2))// &
              ", but the tolerance is "//to_string(max_ulp_err_subnormal))
end subroutine check_exp_ulp_range


!> Test the ULP accuracy of exp_repro just above the underflow threshold, over [-708.5, -700]
!!
!! This range includes the small exponents (K < Kmin) for which exp_repro applies an exponent bias, the
!! interval just below log(tiny) where e < 1 and K = minexponent - 1, and subnormal results, for which the error
!! is measured in units of the smallest subnormal value.  The largest errors are at most 0.506 ULP for normal
!! results and 0.749 ULP for subnormal results, with or without FMA contraction.
subroutine test_exp_ulp_accuracy_low(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  if (realquad < 0) then
    call skip_test(error, "Quad precision is unavailable.")
    return
  endif

  print '(1x,a)', '=== exp_repro() accuracy over [-708.5, -700]'
  call check_exp_ulp_range(error, -708.5, -700.)
end subroutine test_exp_ulp_accuracy_low


!> Test the ULP accuracy of exp_repro just below the overflow threshold, over [700, log(huge)]
!!
!! This range includes the large exponents (K > Kmax) for which exp_repro applies an exponent bias.  The largest
!! error is 0.5069 ULP without FMA contraction and 0.5071 ULP with it.
subroutine test_exp_ulp_accuracy_high(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  if (realquad < 0) then
    call skip_test(error, "Quad precision is unavailable.")
    return
  endif

  print '(1x,a)', '=== exp_repro() accuracy over [700, log(huge)]'
  call check_exp_ulp_range(error, 700., log_huge)
end subroutine test_exp_ulp_accuracy_high


!> Test the exponential property: exp(r1) * exp(r2) = exp(r1 + r2)
!!
!! This property test verifies that exp_repro produces consistent results
!! by checking that the product of two exponentials equals the exponential
!! of the sum, within floating-point tolerance.
subroutine test_exp_product_property(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  integer, parameter :: npts = 1000
  real, parameter :: tol = 1.e-14
    ! Relative tolerance [nondim]

  real :: r1, r2
    ! Test inputs [nondim]
  real :: exp_r1, exp_r2, exp_sum
    ! Exponentials of inputs and their sum [nondim]
  real :: product_result, sum_result
    ! Product and sum-form results [nondim]
  real :: err, max_err
    ! Relative error and maximum [nondim]
  real :: r1_max, r2_max
    ! Inputs at maximum error [nondim]
  integer :: i
  real :: seed
    ! Pseudo-random seed [nondim]

  max_err = 0.

  ! Use a simple deterministic sequence for reproducibility
  seed = 0.123456789

  do i = 1, npts
    ! Generate pseudo-random values in a range where sum won't overflow
    ! Keep r1, r2 in [-5, 5] so r1+r2 in [-10, 10]
    seed = mod(seed * 1103515245. + 12345., 2.**31)
    r1 = (seed / 2.**31) * 10. - 5.

    seed = mod(seed * 1103515245. + 12345., 2.**31)
    r2 = (seed / 2.**31) * 10. - 5.

    exp_r1 = exp_repro(r1)
    exp_r2 = exp_repro(r2)
    exp_sum = exp_repro(r1 + r2)

    product_result = exp_r1 * exp_r2
    sum_result = exp_sum

    if (sum_result /= 0.) then
      err = abs(product_result - sum_result) / abs(sum_result)
      if (err > max_err) then
        max_err = err
        r1_max = r1
        r2_max = r2
      endif
    endif
  enddo

  print '("Tested ", i0, " random (r1, r2) pairs")', npts
  print '("max rel err in exp(r1)*exp(r2) vs exp(r1+r2):", t48, ES12.5)', max_err
  print '("  at r1 = ", f10.6, ", r2 = ", f10.6)', r1_max, r2_max

  call check(error, max_err < tol, "exp_repro product property test failed")
end subroutine test_exp_product_property


!> Test the exponential property: exp(-x) = 1/exp(x)
!!
!! This property test verifies that exp_repro(-x) equals the reciprocal
!! of exp_repro(x), within floating-point tolerance.
subroutine test_exp_negation_property(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  integer, parameter :: npts = 1000
  real, parameter :: tol = 1.e-14
    ! Relative tolerance [nondim]

  real :: x
    ! Test input [nondim]
  real :: exp_neg_x, inv_exp_x
    ! Negated-input and reciprocal results [nondim]
  real :: err, max_err
    ! Relative error and maximum [nondim]
  real :: x_max
    ! Input at maximum error [nondim]
  integer :: i
  real :: seed
    ! Pseudo-random seed [nondim]

  max_err = 0.

  ! Use a simple deterministic sequence for reproducibility
  seed = 0.987654321

  do i = 1, npts
    ! Generate pseudo-random values in a range that avoids overflow/underflow
    ! Keep x in [-300, 300] so both exp(x) and exp(-x) are representable
    seed = mod(seed * 1103515245. + 12345., 2.**31)
    x = (seed / 2.**31) * 600. - 300.

    exp_neg_x = exp_repro(-x)
    inv_exp_x = 1. / exp_repro(x)

    if (inv_exp_x /= 0. .and. exp_neg_x /= 0.) then
      err = abs(exp_neg_x - inv_exp_x) / abs(inv_exp_x)
      if (err > max_err) then
        max_err = err
        x_max = x
      endif
    endif
  enddo

  print '("Tested ", i0, " random x values")', npts
  print '("max rel err in exp(-x) vs 1/exp(x):", t48, ES12.5)', max_err
  print '("  at x = ", f11.6)', x_max

  call check(error, max_err < tol, "exp_repro negation property test failed")
end subroutine test_exp_negation_property


!> Test that exp_repro is elemental (works on arrays), with the correctly rounded results
subroutine test_exp_elemental(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: x(5), val(5), ref(5)
    ! Inputs, results, and references [nondim]
  integer :: i

  x(:) = [-2., -1., 0., 1., 2.]
  ref(:) = [exp_neg2, inv_e, 1., exp1, exp2]

  val(:) = exp_repro(x)

  do i=1,5
    call check_bits(error, val(i), transfer(ref(i), 0_int64), &
                    "exp_repro elemental result at "//to_string(x(i))//" is not the correctly rounded value")
  enddo
end subroutine test_exp_elemental


!> Test IEEE exception flags for normal input (should raise inexact only)
subroutine test_exp_flags_normal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real, volatile :: x, val
    ! Input and result [nondim]
  logical :: flag_invalid, flag_overflow, flag_underflow, flag_inexact

  if (.not.ieee_flags_supported()) then
    call skip_test(error, "IEEE exception flags are not supported on this platform.")
    return
  endif

  x = 0.33

  call ieee_set_flag(ieee_all, .false.)
  val = exp_repro(x)
  call ieee_get_flag(ieee_invalid, flag_invalid)
  call ieee_get_flag(ieee_overflow, flag_overflow)
  call ieee_get_flag(ieee_underflow, flag_underflow)
  call ieee_get_flag(ieee_inexact, flag_inexact)

  call check(error, .not. flag_invalid, "exp_repro(0.33) should not raise invalid")
  call check(error, .not. flag_overflow, "exp_repro(0.33) should not raise overflow")
  call check(error, .not. flag_underflow, "exp_repro(0.33) should not raise underflow")
  call check(error, flag_inexact, "exp_repro(0.33) should raise inexact")
end subroutine test_exp_flags_normal


!> Test IEEE exception flags for overflow (should raise overflow + inexact)
subroutine test_exp_flags_overflow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real, volatile :: x, val
    ! Input and result [nondim]
  logical :: flag_invalid, flag_overflow, flag_underflow, flag_inexact

  if (.not.ieee_flags_supported()) then
    call skip_test(error, "IEEE exception flags are not supported on this platform.")
    return
  endif

  x = 1000.

  call ieee_set_flag(ieee_all, .false.)
  val = exp_repro(x)
  call ieee_get_flag(ieee_invalid, flag_invalid)
  call ieee_get_flag(ieee_overflow, flag_overflow)
  call ieee_get_flag(ieee_underflow, flag_underflow)
  call ieee_get_flag(ieee_inexact, flag_inexact)

  call check(error, .not. flag_invalid, "exp_repro(1000) should not raise invalid")
  call check(error, flag_overflow, "exp_repro(1000) should raise overflow")
  call check(error, .not. flag_underflow, "exp_repro(1000) should not raise underflow")
  call check(error, flag_inexact, "exp_repro(1000) should raise inexact")
end subroutine test_exp_flags_overflow


!> Test IEEE exception flags for overflow between log(huge) and 1025 ln(2) (should raise overflow + inexact)
subroutine test_exp_flags_overflow_window(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real, volatile :: x, val
    ! Input and result [nondim]
  real :: inputs(3)
    ! Inputs between log(huge) and the clamping value 1025 ln(2) [nondim]
  logical :: flag_invalid, flag_overflow, flag_underflow, flag_inexact
  integer :: i

  if (.not.ieee_flags_supported()) then
    call skip_test(error, "IEEE exception flags are not supported on this platform.")
    return
  endif

  inputs(:) = [709.79, 710.0, 710.4]

  do i = 1, size(inputs)
    x = inputs(i)

    call ieee_set_flag(ieee_all, .false.)
    val = exp_repro(x)
    call ieee_get_flag(ieee_invalid, flag_invalid)
    call ieee_get_flag(ieee_overflow, flag_overflow)
    call ieee_get_flag(ieee_underflow, flag_underflow)
    call ieee_get_flag(ieee_inexact, flag_inexact)

    call check(error, .not. flag_invalid, "exp_repro("//to_string(inputs(i))//") should not raise invalid")
    call check(error, flag_overflow, "exp_repro("//to_string(inputs(i))//") should raise overflow")
    call check(error, .not. flag_underflow, "exp_repro("//to_string(inputs(i))//") should not raise underflow")
    call check(error, flag_inexact, "exp_repro("//to_string(inputs(i))//") should raise inexact")
  enddo
end subroutine test_exp_flags_overflow_window


!> Test IEEE exception flags for underflow (should raise underflow + inexact)
subroutine test_exp_flags_underflow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real, volatile :: x, val
    ! Input and result [nondim]
  logical :: flag_invalid, flag_overflow, flag_underflow, flag_inexact

  if (.not.ieee_flags_supported()) then
    call skip_test(error, "IEEE exception flags are not supported on this platform.")
    return
  endif

  x = -1000.

  call ieee_set_flag(ieee_all, .false.)
  val = exp_repro(x)
  call ieee_get_flag(ieee_invalid, flag_invalid)
  call ieee_get_flag(ieee_overflow, flag_overflow)
  call ieee_get_flag(ieee_underflow, flag_underflow)
  call ieee_get_flag(ieee_inexact, flag_inexact)

  call check(error, .not. flag_invalid, "exp_repro(-1000) should not raise invalid")
  call check(error, .not. flag_overflow, "exp_repro(-1000) should not raise overflow")
  call check(error, flag_underflow, "exp_repro(-1000) should raise underflow")
  call check(error, flag_inexact, "exp_repro(-1000) should raise inexact")
end subroutine test_exp_flags_underflow


!> Test IEEE exception flags for +Inf input (should raise no flags)
subroutine test_exp_flags_pos_inf(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real, volatile :: x, val
    ! Input and result [nondim]
  logical :: flag_invalid, flag_overflow, flag_underflow, flag_inexact

  if (.not.ieee_flags_supported()) then
    call skip_test(error, "IEEE exception flags are not supported on this platform.")
    return
  endif

  x = ieee_value(0., ieee_positive_inf)

  call ieee_set_flag(ieee_all, .false.)
  val = exp_repro(x)
  call ieee_get_flag(ieee_invalid, flag_invalid)
  call ieee_get_flag(ieee_overflow, flag_overflow)
  call ieee_get_flag(ieee_underflow, flag_underflow)
  call ieee_get_flag(ieee_inexact, flag_inexact)

  call check(error, .not. flag_invalid, "exp_repro(+Inf) should not raise invalid")
  call check(error, .not. flag_overflow, "exp_repro(+Inf) should not raise overflow")
  call check(error, .not. flag_underflow, "exp_repro(+Inf) should not raise underflow")
  call check(error, .not. flag_inexact, "exp_repro(+Inf) should not raise inexact")
end subroutine test_exp_flags_pos_inf


!> Test IEEE exception flags for -Inf input (should raise no flags)
subroutine test_exp_flags_neg_inf(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real, volatile :: x, val
    ! Input and result [nondim]
  logical :: flag_invalid, flag_overflow, flag_underflow, flag_inexact

  if (.not.ieee_flags_supported()) then
    call skip_test(error, "IEEE exception flags are not supported on this platform.")
    return
  endif

  x = ieee_value(0., ieee_negative_inf)

  call ieee_set_flag(ieee_all, .false.)
  val = exp_repro(x)
  call ieee_get_flag(ieee_invalid, flag_invalid)
  call ieee_get_flag(ieee_overflow, flag_overflow)
  call ieee_get_flag(ieee_underflow, flag_underflow)
  call ieee_get_flag(ieee_inexact, flag_inexact)

  call check(error, .not. flag_invalid, "exp_repro(-Inf) should not raise invalid")
  call check(error, .not. flag_overflow, "exp_repro(-Inf) should not raise overflow")
  call check(error, .not. flag_underflow, "exp_repro(-Inf) should not raise underflow")
  call check(error, .not. flag_inexact, "exp_repro(-Inf) should not raise inexact")
end subroutine test_exp_flags_neg_inf


!> Test IEEE exception flags for NaN input (should raise no flags for quiet NaN)
subroutine test_exp_flags_nan(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real, volatile :: x, val
    ! Input and result [nondim]
  logical :: flag_invalid, flag_overflow, flag_underflow, flag_inexact

  if (.not.ieee_flags_supported()) then
    call skip_test(error, "IEEE exception flags are not supported on this platform.")
    return
  endif

  x = ieee_value(0., ieee_quiet_nan)

  call ieee_set_flag(ieee_all, .false.)
  val = exp_repro(x)
  call ieee_get_flag(ieee_invalid, flag_invalid)
  call ieee_get_flag(ieee_overflow, flag_overflow)
  call ieee_get_flag(ieee_underflow, flag_underflow)
  call ieee_get_flag(ieee_inexact, flag_inexact)

  call check(error, .not. flag_invalid, "exp_repro(NaN) should not raise invalid")
  call check(error, .not. flag_overflow, "exp_repro(NaN) should not raise overflow")
  call check(error, .not. flag_underflow, "exp_repro(NaN) should not raise underflow")
  call check(error, .not. flag_inexact, "exp_repro(NaN) should not raise inexact")
end subroutine test_exp_flags_nan


!> Collect the exp_repro tests.
subroutine collect_exp_repro_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("test_exp_zero", test_exp_zero), &
    new_unittest("test_exp_neg_zero", test_exp_neg_zero), &
    new_unittest("test_exp_one", test_exp_one), &
    new_unittest("test_exp_neg_one", test_exp_neg_one), &
    new_unittest("test_exp_general", test_exp_general), &
    new_unittest("test_exp_ln2", test_exp_ln2), &
    new_unittest("test_exp_neg_ln2", test_exp_neg_ln2), &
    new_unittest("test_exp_half_ln2", test_exp_half_ln2), &
    new_unittest("test_exp_tiny_pos", test_exp_tiny_pos), &
    new_unittest("test_exp_tiny_neg", test_exp_tiny_neg), &
    new_unittest("test_exp_overflow", test_exp_overflow), &
    new_unittest("test_exp_extreme_overflow", test_exp_extreme_overflow), &
    new_unittest("test_exp_overflow_window", test_exp_overflow_window), &
    new_unittest("test_exp_underflow", test_exp_underflow), &
    new_unittest("test_exp_extreme_underflow", test_exp_extreme_underflow), &
    new_unittest("test_exp_near_overflow", test_exp_near_overflow), &
    new_unittest("test_exp_near_underflow", test_exp_near_underflow), &
    new_unittest("test_exp_subnormal", test_exp_subnormal), &
    new_unittest("test_exp_subnormal_bits", test_exp_subnormal_bits), &
    new_unittest("test_exp_largest_float", test_exp_largest_float), &
    new_unittest("test_exp_smallest_float", test_exp_smallest_float), &
    new_unittest("test_exp_pos_inf", test_exp_pos_inf), &
    new_unittest("test_exp_neg_inf", test_exp_neg_inf), &
    new_unittest("test_exp_nan", test_exp_nan), &
    new_unittest("test_exp_neg_nan", test_exp_neg_nan), &
    new_unittest("test_exp_signaling_nan", test_exp_signaling_nan), &
    new_unittest("test_exp_golden_sweep", test_exp_golden_sweep), &
    new_unittest("test_exp_golden_values", test_exp_golden_values), &
    new_unittest("test_exp_golden_near_ties", test_exp_golden_near_ties), &
    new_unittest("test_exp_ulp_accuracy", test_exp_ulp_accuracy), &
    new_unittest("test_exp_ulp_accuracy_low", test_exp_ulp_accuracy_low), &
    new_unittest("test_exp_ulp_accuracy_high", test_exp_ulp_accuracy_high), &
    new_unittest("test_exp_product_property", test_exp_product_property), &
    new_unittest("test_exp_negation_property", test_exp_negation_property), &
    new_unittest("test_exp_elemental", test_exp_elemental), &
    new_unittest("test_exp_flags_normal", test_exp_flags_normal), &
    new_unittest("test_exp_flags_overflow", test_exp_flags_overflow), &
    new_unittest("test_exp_flags_overflow_window", test_exp_flags_overflow_window), &
    new_unittest("test_exp_flags_underflow", test_exp_flags_underflow), &
    new_unittest("test_exp_flags_pos_inf", test_exp_flags_pos_inf), &
    new_unittest("test_exp_flags_neg_inf", test_exp_flags_neg_inf), &
    new_unittest("test_exp_flags_nan", test_exp_flags_nan) ]
end subroutine collect_exp_repro_tests

end module MOM_exp_repro_tests
