! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Unit tests for log_repro
!!
!! log_repro is meant to give the same bits on every platform.  test_log_golden_wide and test_log_golden_near_one
!! check the bit patterns of its results over two grids of 100000 inputs (the grids of the optional value dump)
!! against checksums of the results of a build without FMA contraction, which are the same at -O0 and -O2.  The
!! table path is not affected by FMA contraction, but the compensated polynomial of the near-one path is: with
!! gfortran -O2 -mfma (or -march=native on a processor with FMA) 16 of the 100000 near-one results change by one
!! ULP, so test_log_golden_near_one fails in such a build (#286).  The accuracy tests compare with
!! a real128 reference and require errors below 1 ULP; the property tests check identities that a multiplicative
!! error of log_repro would satisfy as well, so they do not test its accuracy.
module MOM_log_repro_tests

use, intrinsic :: ieee_arithmetic, only : ieee_value
use, intrinsic :: ieee_arithmetic, only : ieee_quiet_nan, ieee_signaling_nan
use, intrinsic :: ieee_arithmetic, only : ieee_positive_inf, ieee_negative_inf
use, intrinsic :: ieee_arithmetic, only : ieee_is_nan

use testdrive, only : error_type, new_unittest, skip_test, unittest_type, to_string
use MOM_testdrive_utils, only : check, check_ulp_accuracy
use MOM_intrinsic_functions, only : exp_repro, log_repro

implicit none ; private

public :: collect_log_repro_tests

integer, parameter :: realquad = selected_real_kind(p=30, r=300)
  !< Potential real128 precision kind.  If unavailable, this will be negative.
integer, parameter :: realq = merge(realquad, kind(1.), realquad >= 0.)
  !< Placeholder real128 for declarations.  Unused if real128 is unavailable.
integer, parameter :: int_kind = selected_int_kind(18)
  !< Integer kind large enough to hold a binary64 bit pattern.

real, parameter :: rmold = 0.
  !< Mold value for default real [nondim]

! Mathematical constants
real, parameter :: ln2 = 0.69314718055994531
  !< ln(2) [nondim]
real, parameter :: half_ln2 = 0.34657359027997265
  !< ln(2)/2 [nondim]
real, parameter :: sqrt2 = 1.4142135623730950
  !< sqrt(2) [nondim]
real, parameter :: log_huge = 709.78271289338397
  !< log(huge()) [nondim]
real, parameter :: log_tiny = -708.39641853226408
  !< log(tiny()) [nondim]
real, parameter :: log_033 = -1.1086626245216111
  !< log(0.33) [nondim]
real, parameter :: log_2 = 0.69314718055994531
  !< log(2) [nondim]
real, parameter :: log_10 = 2.3025850929940457
  !< log(10) [nondim]
real, parameter :: log_smallest_subnormal = -744.44007192138122
  !< log(nearest(0, 1)) [nondim]
real, parameter :: log_one_plus_eps = 2.2204460492503128e-16
  !< log(1 + epsilon(1)) [nondim]
real, parameter :: log_one_minus_eps = -2.2204460492503136e-16
  !< log(1 - epsilon(1)) [nondim]
integer, parameter :: log_dump_npts = 100000
  !< Number of points in each optional log comparison dump.
integer(kind=int_kind), parameter :: log_dump_wide_start_bits = 4457293557087583675_int_kind
  !< Bit pattern for the lower end of the optional dump range, 1.e-10 (Z'3DDB7CDFD9D7BDBB').
integer(kind=int_kind), parameter :: log_dump_wide_end_bits = 4756540486875873280_int_kind
  !< Bit pattern for the upper end of the optional dump range, 1.e10 (Z'4202A05F20000000').

contains

!> Test that log_repro is elemental (works on arrays)
subroutine test_log_elemental(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: x(4), val(4), ref(4), err
    ! Inputs, results, references, and error [nondim]
  real, parameter :: tol = 1.e-14
    ! Error tolerance [nondim]
  integer :: i

  x(:) = [0.5, 1., 2., 10.]
  ref(:) = [-ln2, 0., ln2, log_10]

  val = log_repro(x)

  do i = 1, 4
    if (ref(i) /= 0.) then
      err = abs(val(i) - ref(i)) / abs(ref(i))
    else
      err = abs(val(i) - ref(i))
    endif
    call check(error, err < tol, "log_repro elemental test failed")
  enddo
end subroutine test_log_elemental


!> Test that log_repro(1) = 0 exactly
subroutine test_log_one(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val
    ! Result [nondim]

  val = log_repro(1.)

  print '(2x, "log_repro(1) = ", ES22.15)', val

  call check(error, val == 0., "log_repro(1) should equal 0 exactly")
end subroutine test_log_one


!> Test log_repro at a general value (0.33)
subroutine test_log_general(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: x, val, ref, err
    ! Input, result, reference, and relative error [nondim]
  real, parameter :: tol = 1.e-15
    ! Relative tolerance [nondim]

  x = 0.33
  ref = log_033
  val = log_repro(x)
  err = abs(val - ref) / abs(ref)

  print '(2x, "log_repro(0.33) = ", ES22.15, ", rel err = ", ES9.2)', val, err

  call check(error, err < tol, "log_repro(0.33) relative error exceeds tolerance")
end subroutine test_log_general


!> Test log_repro(2) against ln(2)
subroutine test_log_two(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val, err
    ! Result and relative error [nondim]
  real, parameter :: tol = 1.e-15
    ! Relative tolerance [nondim]

  val = log_repro(2.)
  err = abs(val - log_2) / log_2

  print '(2x, "log_repro(2) = ", ES22.15, ", rel err = ", ES9.2)', val, err

  call check(error, err < tol, "log_repro(2) relative error exceeds tolerance")
end subroutine test_log_two


!> Test log_repro(0.5) against -ln(2).  The input is a power of 2, so the reduced significand is exactly 1 and only
!! the K ln(2) term of the table path contributes.
subroutine test_log_half(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val, err
    ! Result and relative error [nondim]
  real, parameter :: tol = 1.e-15
    ! Relative tolerance [nondim]

  val = log_repro(0.5)
  err = abs(val + ln2) / ln2

  print '(2x, "log_repro(0.5) = ", ES22.15, ", rel err = ", ES9.2)', val, err

  call check(error, err < tol, "log_repro(0.5) should be close to -ln(2)")
end subroutine test_log_half


!> Test log_repro(sqrt(2)) against ln(2)/2.  log_repro reduces its input to a significand z in [1, 2) and a bin of
!! width 1/128 (log_table), so sqrt(2) is not a boundary of the range reduction but an ordinary input in bin 53.
!! The boundaries that matter are the bin edges 1 + k/128, which the sweeps sample, and the near-one cutoffs, which
!! test_log_near_one_boundaries and test_log_golden_near_one check.
subroutine test_log_sqrt2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val, err
    ! Result and relative error [nondim]
  real, parameter :: tol = 1.e-15
    ! Relative tolerance [nondim]

  val = log_repro(sqrt2)
  err = abs(val - half_ln2) / half_ln2

  print '(2x, "log_repro(sqrt2) = ", ES22.15, ", rel err = ", ES9.2)', val, err

  call check(error, err < tol, "log_repro(sqrt(2)) should be close to ln(2)/2")
end subroutine test_log_sqrt2


!> Test log_repro(1/sqrt(2)) against -ln(2)/2.  As for sqrt(2), this is an ordinary input in bin 53 of the table.
subroutine test_log_inv_sqrt2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val, err
    ! Result and relative error [nondim]
  real, parameter :: tol = 1.e-15
    ! Relative tolerance [nondim]

  val = log_repro(1. / sqrt2)
  err = abs(val + half_ln2) / half_ln2

  print '(2x, "log_repro(1/sqrt2) = ", ES22.15, ", rel err = ", ES9.2)', val, err

  call check(error, err < tol, "log_repro(1/sqrt(2)) should be close to -ln(2)/2")
end subroutine test_log_inv_sqrt2


!> Test log_repro(10) against reference value
subroutine test_log_ten(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val, err
    ! Result and relative error [nondim]
  real, parameter :: tol = 1.e-15
    ! Relative tolerance [nondim]

  val = log_repro(10.)
  err = abs(val - log_10) / log_10

  print '(2x, "log_repro(10) = ", ES22.15, ", rel err = ", ES9.2)', val, err

  call check(error, err < tol, "log_repro(10) relative error exceeds tolerance")
end subroutine test_log_ten


!> Test log_repro(+Inf) = +Inf
subroutine test_log_pos_inf(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: x, val, ref
    ! Input, result, and reference [nondim]

  x = ieee_value(0., ieee_positive_inf)
  ref = ieee_value(0., ieee_positive_inf)
  val = log_repro(x)

  print '(2x, "log_repro(+Inf) = ", ES22.15)', val

  call check(error, val == ref, "log_repro(+Inf) should equal +Inf")
end subroutine test_log_pos_inf


!> Test log_repro(0) = -Inf
subroutine test_log_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val, ref
    ! Result and reference [nondim]

  ref = ieee_value(0., ieee_negative_inf)
  val = log_repro(0.)

  print '(2x, "log_repro(0) = ", ES22.15)', val

  call check(error, val == ref, "log_repro(0) should equal -Inf")
end subroutine test_log_zero


!> Test log_repro(-0) = -Inf
subroutine test_log_neg_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val, ref
    ! Result and reference [nondim]

  ref = ieee_value(0., ieee_negative_inf)
  val = log_repro(-0.)

  print '(2x, "log_repro(-0) = ", ES22.15)', val

  call check(error, val == ref, "log_repro(-0) should equal -Inf")
end subroutine test_log_neg_zero


!> Test log_repro(-Inf) = NaN
subroutine test_log_neg_inf(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: x, val
    ! Input and result [nondim]

  x = ieee_value(0., ieee_negative_inf)
  val = log_repro(x)

  print '(2x, "log_repro(-Inf) = ", ES22.15)', val

  call check(error, ieee_is_nan(val), "log_repro(-Inf) should be NaN")
end subroutine test_log_neg_inf


!> Test log_repro(negative) = NaN
subroutine test_log_negative(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val
    ! Result [nondim]

  val = log_repro(-1.)

  print '(2x, "log_repro(-1) = ", ES22.15)', val

  call check(error, ieee_is_nan(val), "log_repro(-1) should be NaN")
end subroutine test_log_negative


!> Test log_repro(NaN) = NaN
subroutine test_log_nan(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: x, val
    ! Input and result [nondim]

  x = ieee_value(0., ieee_quiet_nan)
  val = log_repro(x)

  print '(2x, "log_repro(NaN) = ", ES22.15)', val

  call check(error, ieee_is_nan(val), "log_repro(NaN) should be NaN")
end subroutine test_log_nan


!> Test log_repro(-NaN) = NaN
subroutine test_log_neg_nan(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: x, val
    ! Input and result [nondim]

  x = -ieee_value(0., ieee_quiet_nan)
  val = log_repro(x)

  print '(2x, "log_repro(-NaN) = ", ES22.15)', val

  call check(error, ieee_is_nan(val), "log_repro(-NaN) should be NaN")
end subroutine test_log_neg_nan


!> Test log_repro(sNaN) = NaN
subroutine test_log_signaling_nan(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: x, val
    ! Input and result [nondim]

  x = ieee_value(0., ieee_signaling_nan)
  val = log_repro(x)

  print '(2x, "log_repro(sNaN) = ", ES22.15)', val

  call check(error, ieee_is_nan(val), "log_repro(sNaN) should be NaN")
end subroutine test_log_signaling_nan


!> Test log_repro(-sNaN) = NaN
subroutine test_log_neg_signaling_nan(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: x, val
    ! Input and result [nondim]

  x = -ieee_value(0., ieee_signaling_nan)
  val = log_repro(x)

  print '(2x, "log_repro(-sNaN) = ", ES22.15)', val

  call check(error, ieee_is_nan(val), "log_repro(-sNaN) should be NaN")
end subroutine test_log_neg_signaling_nan


!> Test log_repro at largest representable float boundary
subroutine test_log_largest_float(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val, ref, err
    ! Result, reference, and relative error [nondim]
  real, parameter :: tol = 1.e-15
    ! Relative tolerance [nondim]

  ref = log_huge
  val = log_repro(huge(1.))
  err = abs(val - ref) / ref

  print '(2x, "log_repro(huge) = ", ES22.15, ", rel err = ", ES9.2)', val, err

  call check(error, err < tol, "log_repro(huge) relative error exceeds tolerance")
end subroutine test_log_largest_float


!> Test log_repro at smallest normal float boundary
subroutine test_log_smallest_float(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val, ref, err
    ! Result, reference, and relative error [nondim]
  real, parameter :: tol = 1.e-15
    ! Relative tolerance [nondim]

  ref = log_tiny
  val = log_repro(tiny(1.))
  err = abs(val - ref) / abs(ref)

  print '(2x, "log_repro(tiny) = ", ES22.15, ", rel err = ", ES9.2)', val, err

  call check(error, err < tol, "log_repro(tiny) relative error exceeds tolerance")
end subroutine test_log_smallest_float


!> Test log_repro at smallest positive subnormal float boundary
subroutine test_log_smallest_subnormal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: val, ref, err
    ! Result, reference, and relative error [nondim]
  real, parameter :: tol = 1.e-15
    ! Relative tolerance [nondim]

  ref = log_smallest_subnormal
  val = log_repro(nearest(0., 1.))
  err = abs(val - ref) / abs(ref)

  print '(2x, "log_repro(nearest(0,1)) = ", ES22.15, ", rel err = ", ES9.2)', val, err

  call check(error, err < tol, "log_repro(nearest(0,1)) relative error exceeds tolerance")
end subroutine test_log_smallest_subnormal


!> Test log_repro near 1 from above
subroutine test_log_near_one_above(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: x, val, ref, err
    ! Input, result, reference, and absolute error [nondim]
  real, parameter :: tol = 1.e-30
    ! Absolute tolerance [nondim]

  x = 1. + epsilon(1.)
  ref = log_one_plus_eps
  val = log_repro(x)
  err = abs(val - ref)

  print '(2x, "log_repro(1+eps) = ", ES22.15, ", abs err = ", ES9.2)', val, err

  call check(error, err < tol, "log_repro(1+eps) absolute error exceeds tolerance")
end subroutine test_log_near_one_above


!> Test log_repro near 1 from below
subroutine test_log_near_one_below(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: x, val, ref, err
    ! Input, result, reference, and absolute error [nondim]
  real, parameter :: tol = 1.e-30
    ! Absolute tolerance [nondim]

  x = 1. - epsilon(1.)
  ref = log_one_minus_eps
  val = log_repro(x)
  err = abs(val - ref)

  print '(2x, "log_repro(1-eps) = ", ES22.15, ", abs err = ", ES9.2)', val, err

  call check(error, err < tol, "log_repro(1-eps) absolute error exceeds tolerance")

  ! 1 - epsilon is two ULP below 1.  The nearest value below 1 is 1 - epsilon/2, whose logarithm,
  ! -epsilon/2 - epsilon**2/8 - ..., rounds to -epsilon/2.
  x = nearest(1., -1.)
  ref = -0.5 * epsilon(1.)
  val = log_repro(x)
  err = abs(val - ref)

  print '(2x, "log_repro(1-eps/2) = ", ES22.15, ", abs err = ", ES9.2)', val, err

  call check(error, err < tol, "log_repro(1-eps/2) absolute error exceeds tolerance")
end subroutine test_log_near_one_below


!> Test a near-one input that exposed a one-bit GCC/NVHPC difference.  This test accepts both results, so it only
!! checks accuracy; test_log_golden_near_one requires the result of a build without FMA contraction, Z'3FABE6FF7AB5B9AE'
!! (#286).
subroutine test_log_near_one_sensitive_bit(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  integer(kind=int_kind), parameter :: x_bits = 4607434661109602316_int_kind
    !< Bit pattern Z'3FF0E569BD42980C', a sensitive near-one input.
  integer(kind=int_kind), parameter :: result_bits_1 = 4588014630356761006_int_kind
    !< Observed result bit pattern Z'3FABE6FF7AB5B9AE'.
  integer(kind=int_kind), parameter :: result_bits_2 = 4588014630356761007_int_kind
    !< Observed result bit pattern Z'3FABE6FF7AB5B9AF'.

  real :: x, val, ref, ulp_err
    ! Input, result, reference, and ULP error [nondim]
  integer(kind=int_kind) :: val_bits
    !< Bit pattern of the log_repro() result.

  if (realquad < 0) then
    call skip_test(error, "Quad precision is unavailable.")
    return
  endif

  x = transfer(x_bits, 0.)
  val = log_repro(x)
  ref = real(log(real(x, realq)))
  val_bits = transfer(val, 0_int_kind)
  ulp_err = abs(val - ref) / abs(spacing(ref))

  print '(2x,"log_repro sensitive near-1 x_bits = ",a)', real_bits_hex(x)
  print '(2x,"log_repro sensitive near-1 result = ",ES22.15,", bits = ",a,", ULP err = ",f12.10)', &
      val, real_bits_hex(val), ulp_err

  call check(error, (val_bits == result_bits_1) .or. (val_bits == result_bits_2), &
      "log_repro sensitive near-one result is not one of the observed adjacent bit patterns")
  call check(error, ulp_err <= 1., "log_repro sensitive near-one ULP error exceeds tolerance")
end subroutine test_log_near_one_sensitive_bit


!> Sweep the accuracy of log_repro near 1, printing the errors and requiring log_repro to be within 1 ULP.
!!
!! The broad bit-pattern sweep does not sample values close to 1 densely.
!! This diagnostic sweep extends beyond both the original and symmetric
!! near-one cutoffs, comparing both paths with the same quad-precision reference.
!! Integer bit coordinates keep the input grid independent of FMA contraction.
subroutine test_log_near_one_sweep(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  integer, parameter :: npts = 100000
  real, parameter :: umin = -0.075
    ! Lower sweep offset [nondim]
  real, parameter :: umax = 0.075
    ! Upper sweep offset [nondim]

  real :: x, val, val_log
    ! Input, log_repro result, and log result [nondim]
  real(kind=realq) :: ref
    ! Quad reference [nondim]
  real(kind=realq) :: abs_err, rel_err
    ! Absolute and relative log_repro errors [nondim]
  real(kind=realq) :: abs_err_log, rel_err_log
    ! Absolute and relative log errors [nondim]
  real :: ulp_err, ulp_err_log
    ! ULP errors for log_repro and log [nondim]
  real :: max_abs_err, max_rel_err, max_ulp
    ! Maximum absolute, relative, and ULP log_repro errors [nondim]
  real :: max_abs_err_log, max_rel_err_log, max_ulp_log
    ! Maximum absolute, relative, and ULP log errors [nondim]
  real :: x_max_abs, x_max_rel, x_max_ulp
    ! Inputs at maximum log_repro errors [nondim]
  real :: x_max_abs_log, x_max_rel_log, x_max_ulp_log
    ! Inputs at maximum log errors [nondim]
  real :: ulp_val
    ! Reference spacing [nondim]
  integer(kind=int_kind) :: start_bits, end_bits, span, step, rem, offset, x_bits
    !< Input bit coordinates and integer-grid spacing
  integer(kind=int_kind) :: denom
    !< Number of intervals in the input grid

  integer :: i, n_half_ulp, n_half_ulp_log

  if (realquad < 0) then
    call skip_test(error, "Quad precision is unavailable.")
    return
  endif

  max_abs_err = 0.
  max_rel_err = 0.
  max_ulp = 0.
  max_abs_err_log = 0.
  max_rel_err_log = 0.
  max_ulp_log = 0.
  x_max_abs = 1.
  x_max_rel = 1.
  x_max_ulp = 1.
  x_max_abs_log = 1.
  x_max_rel_log = 1.
  x_max_ulp_log = 1.
  n_half_ulp = 0
  n_half_ulp_log = 0

  start_bits = transfer(1. + umin, 0_int_kind)
  end_bits = transfer(1. + umax, 0_int_kind)
  span = end_bits - start_bits
  denom = int(npts - 1, int_kind)
  step = span / denom
  rem = modulo(span, denom)
  do i = 1, npts
    offset = int(i - 1, int_kind)
    x_bits = start_bits + offset * step + (offset * rem) / denom
    x = transfer(x_bits, 0.)
    val = log_repro(x)
    val_log = log(x)
    ref = log(real(x, realq))
    ulp_val = abs(spacing(real(ref, kind(rmold))))

    abs_err = abs(real(val, realq) - ref)
    if (abs_err > max_abs_err) then
      max_abs_err = abs_err
      x_max_abs = x
    endif

    abs_err_log = abs(real(val_log, realq) - ref)
    if (abs_err_log > max_abs_err_log) then
      max_abs_err_log = abs_err_log
      x_max_abs_log = x
    endif

    if (ref /= 0.) then
      rel_err = abs_err / abs(ref)
      if (rel_err > max_rel_err) then
        max_rel_err = rel_err
        x_max_rel = x
      endif

      rel_err_log = abs_err_log / abs(ref)
      if (rel_err_log > max_rel_err_log) then
        max_rel_err_log = rel_err_log
        x_max_rel_log = x
      endif
    endif

    ulp_err = real(abs_err, kind(rmold)) / ulp_val
    ! A NaN result is as wrong as a result can be, and would otherwise never become the maximum.
    if (ieee_is_nan(val)) ulp_err = huge(1.0)
    if (ulp_err > max_ulp) then
      max_ulp = ulp_err
      x_max_ulp = x
    endif
    if (ulp_err > 0.5) n_half_ulp = n_half_ulp + 1

    ulp_err_log = real(abs_err_log, kind(rmold)) / ulp_val
    if (ulp_err_log > max_ulp_log) then
      max_ulp_log = ulp_err_log
      x_max_ulp_log = x
    endif
    if (ulp_err_log > 0.5) n_half_ulp_log = n_half_ulp_log + 1

  enddo

  print '(2x,"Tested ", i0, " values across near-1 interval [", ES12.5, ",", ES12.5, "]")', &
      npts, 1. + umin, 1. + umax
  print '(2x,"log_repro max abs err:", t34, ES12.5, " at input = ", ES22.15)', &
      max_abs_err, x_max_abs
  print '(2x,"log_repro max rel err:", t34, ES12.5, " at input = ", ES22.15)', &
      max_rel_err, x_max_rel
  print '(2x,"log_repro max ULP err:", t34, f12.10, " at input = ", ES22.15)', &
      max_ulp, x_max_ulp
  print '(2x,"log_repro points > 0.5 ULP:", t34, i12)', n_half_ulp
  print '(2x,"log() max abs err:", t34, ES12.5, " at input = ", ES22.15)', &
      max_abs_err_log, x_max_abs_log
  print '(2x,"log() max rel err:", t34, ES12.5, " at input = ", ES22.15)', &
      max_rel_err_log, x_max_rel_log
  print '(2x,"log() max ULP err:", t34, f12.10, " at input = ", ES22.15)', &
      max_ulp_log, x_max_ulp_log
  print '(2x,"log() points > 0.5 ULP:", t34, i12)', n_half_ulp_log
  call check(error, max_ulp <= 1., "log_repro near-one sweep ULP error exceeds 1 ULP, input "// &
             to_string(x_max_ulp)//", error "//to_string(max_ulp)//" ULP")
end subroutine test_log_near_one_sweep


!> Check the immediate neighbors of the original and candidate near-one cutoffs.
subroutine test_log_near_one_boundaries(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real, parameter :: boundaries(3) = [1. - 1./16., 1. + 1./16., 1. + 265./4096.]
    ! Original and candidate cutoffs [nondim]
  real :: x(3*size(boundaries)), val(3*size(boundaries))
    ! Boundary inputs and results [nondim]
  real(kind=realq) :: ref(3*size(boundaries))
    ! Quad references [nondim]
  integer :: i, j

  if (realquad < 0) then
    call skip_test(error, "Quad precision is unavailable.")
    return
  endif

  do i = 1, size(boundaries)
    j = 3 * i - 2
    x(j) = nearest(boundaries(i), -1.)
    x(j + 1) = boundaries(i)
    x(j + 2) = nearest(boundaries(i), 1.)
  enddo
  val(:) = log_repro(x(:))
  ref(:) = log(real(x(:), realq))
  call check_ulp_accuracy(error, x, val, ref, max_ulp_tol=1.)
end subroutine test_log_near_one_boundaries


!> Test ULP accuracy over a wide range of positive values.
!!
!! log_repro should be within 1 ULP of the true value; the largest error over this grid is 0.503 ULP in every build
!! that has been tried, with and without FMA contraction.
subroutine test_log_ulp_accuracy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  integer, parameter :: npts = 100000
  real, parameter :: xmin = 1.e-10
    ! Lower input bound [nondim]
  real, parameter :: xmax = 1.e10
    ! Upper input bound [nondim]

  real :: x(npts)
    ! Input grid [nondim]
  integer(kind=int_kind) :: x_bits, span, step, rem, offset
    !< Input bit pattern and integer-grid spacing values.
  integer(kind=int_kind) :: denom
    !< Denominator for the uniformly spaced integer grid.

  real :: val(npts), val_vec(npts)
    ! Scalar and vector log_repro results [nondim]
  real :: val_log(npts), val_log_vec(npts)
    ! Scalar and vector log results [nondim]
  real(kind=realq) :: val_quad(npts), val_quad_vec(npts)
    ! Scalar and vector quad references [nondim]

  integer :: i

  ! Generate reproducible positive test points with uniformly spaced binary64
  ! bit coordinates.  This gives broad scale-aware coverage without relying on
  ! exp() or exp_repro() to define the test inputs.
  if (realquad < 0) then
    call skip_test(error, "Quad precision is unavailable.")
    return
  endif

  span = log_dump_wide_end_bits - log_dump_wide_start_bits
  denom = int(npts - 1, int_kind)
  step = span / denom
  rem = modulo(span, denom)

  do i = 1, npts
    offset = int(i - 1, int_kind)
    x_bits = log_dump_wide_start_bits + offset * step + (offset * rem) / denom
    x(i) = transfer(x_bits, 0.)
  enddo

  ! Several libraries have scalar and vector implementations, chosen at the
  ! discretion of the compiler.  The following attempts to test each case.

  ! Scalar evaluations
  do i = 1, npts
    val_log(i) = log(x(i))
    val(i) = log_repro(x(i))
    val_quad(i) = log(real(x(i), realq))

    ! Impossible branch to prevent vectorization
    if (val(i) > huge(val(i))) exit
  enddo

  ! Vector-favorable evaluation
  val_log_vec = log(x)
  val_vec = log_repro(x)
  val_quad_vec = log(real(x, realq))

  ! Assert that log_repro() is within 1 ULP and compare with intrinsic log().
  print '(1x,a)', '=== scalar log_repro() and log() accuracy'
  call check_log_accuracy_comparison(error, x, val, val_log, val_quad, xmin, xmax, max_ulp_tol=1.)

  ! We expect scalar and vector implementations to agree.
  call check(error, all(val == val_vec), 'Scalar and vector log_repro() do not agree')
  print '(1x,a)', '=== vector log_repro() and log() accuracy'
  call check_log_accuracy_comparison(error, x, val_vec, val_log_vec, val_quad_vec, xmin, xmax, max_ulp_tol=1.)
end subroutine test_log_ulp_accuracy


!> Test bitwise agreement between scalar log_repro() and a do-concurrent loop.
!! When compiled with NVIDIA standard parallelism offload, this exercises
!! log_repro() in a GPU kernel while keeping reference generation and bit
!! comparisons on the host.  Unless the build offloads do concurrent (nvfortran -stdpar=gpu), which no CI build
!! does, this compares the host function with itself.
subroutine test_log_do_concurrent_bitwise(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  integer, parameter :: npts = 10000

  real :: x(npts), val_scalar(npts), val_concurrent(npts)
    ! Inputs, scalar results, and do-concurrent results [nondim]
  integer(kind=int_kind) :: x_bits, start_bits, end_bits, span, step, rem, offset
    !< Input bit pattern and integer-grid spacing values.
  integer(kind=int_kind) :: bits_scalar, bits_concurrent
    !< Binary64 bit patterns for scalar and do-concurrent results.
  integer(kind=int_kind) :: denom
    !< Denominator for the uniformly spaced integer grid.
  integer :: i

  start_bits = log_dump_wide_start_bits
  end_bits = log_dump_wide_end_bits
  span = end_bits - start_bits
  denom = int(npts - 1, int_kind)
  step = span / denom
  rem = modulo(span, denom)

  do i = 1, npts
    offset = int(i - 1, int_kind)
    x_bits = start_bits + offset * step + (offset * rem) / denom
    x(i) = transfer(x_bits, 0.)
  enddo

  ! Add cases that stress special handling without relying on quad precision or
  ! intrinsic log() inside the offloaded loop.
  x(1) = 0.
  x(2) = tiny(0.)
  x(3) = nearest(0., 1.)
  x(4) = huge(0.)
  x(5) = 1. - epsilon(1.)
  x(6) = 1.
  x(7) = 1. + epsilon(1.)
  x(8) = ieee_value(0., ieee_positive_inf)

  do i = 1, npts
    val_scalar(i) = log_repro(x(i))
  enddo

  call eval_log_repro_do_concurrent(x, val_concurrent)

  do i = 1, npts
    bits_scalar = transfer(val_scalar(i), 0_int_kind)
    bits_concurrent = transfer(val_concurrent(i), 0_int_kind)

    if (bits_scalar /= bits_concurrent) then
      print '(2x,"log_repro do-concurrent mismatch at index ",i0)', i
      print '(4x,"x_bits             = ",a)', real_bits_hex(x(i))
      print '(4x,"scalar bits        = ",a)', real_bits_hex(val_scalar(i))
      print '(4x,"do-concurrent bits = ",a)', real_bits_hex(val_concurrent(i))
      call check(error, .false., "do-concurrent log_repro() differs from scalar log_repro()")
      exit
    endif
  enddo

  print '(2x,"do-concurrent log_repro() matched scalar results for ",i0," inputs")', npts
  print '(2x,"(this compares the host log_repro() with itself unless do concurrent is offloaded)")'
end subroutine test_log_do_concurrent_bitwise


!> Evaluate log_repro() over an array using a do-concurrent loop.
subroutine eval_log_repro_do_concurrent(x, val)
  real, intent(in) :: x(:)
    !< Inputs [nondim]
  real, intent(out) :: val(:)
    !< Results [nondim]

  integer :: i

  !$omp target data map(to: x) map(tofrom: val)
  do concurrent (i=1:size(x))
    val(i) = log_repro(x(i))
  enddo
  !$omp end target data
end subroutine eval_log_repro_do_concurrent


!> Compare scalar log_repro() and intrinsic log() accuracy against a real128 reference.
subroutine check_log_accuracy_comparison(error, x, val, val_log, ref, xmin, xmax, max_ulp_tol)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any

  real, intent(in) :: x(:)
    !< Input grid [nondim]
  real, intent(in) :: val(:)
    !< log_repro results [nondim]
  real, intent(in) :: val_log(:)
    !< Intrinsic log results [nondim]
  real(kind=realq), intent(in) :: ref(:)
    !< Quad reference [nondim]
  real, intent(in) :: xmin
    !< Lower input bound [nondim]
  real, intent(in) :: xmax
    !< Upper input bound [nondim]
  real, optional, intent(in) :: max_ulp_tol
    !< ULP tolerance [nondim]

  real(kind=realq) :: err, err_log, rel_err, rel_err_log
    ! Absolute and relative errors for log_repro and log [nondim]
  real :: max_abs_err, max_rel_err, max_ulp
    ! Maximum absolute, relative, and ULP log_repro errors [nondim]
  real :: max_abs_err_log, max_rel_err_log, max_ulp_log
    ! Maximum absolute, relative, and ULP log errors [nondim]
  real :: x_max_abs, x_max_rel, x_max_ulp
    ! Inputs at maximum log_repro errors [nondim]
  real :: x_max_abs_log, x_max_rel_log, x_max_ulp_log
    ! Inputs at maximum log errors [nondim]
  real :: ulp_val, ulp_err, ulp_err_log
    ! Reference spacing and ULP errors for log_repro and log [nondim]

  integer :: count_half_ulp, count_half_ulp_log
    !< Number of points with errors above 0.5 ULP
  integer :: i, npts

  npts = size(x)

  max_abs_err = 0.
  max_rel_err = 0.
  max_ulp = 0.
  max_abs_err_log = 0.
  max_rel_err_log = 0.
  max_ulp_log = 0.
  x_max_abs = x(1)
  x_max_rel = x(1)
  x_max_ulp = x(1)
  x_max_abs_log = x(1)
  x_max_rel_log = x(1)
  x_max_ulp_log = x(1)
  count_half_ulp = 0
  count_half_ulp_log = 0

  do i = 1, npts
    ulp_val = abs(spacing(real(ref(i), kind(rmold))))

    err = abs(real(val(i), realq) - ref(i))
    if (err > max_abs_err) then
      max_abs_err = err
      x_max_abs = x(i)
    endif

    err_log = abs(real(val_log(i), realq) - ref(i))
    if (err_log > max_abs_err_log) then
      max_abs_err_log = err_log
      x_max_abs_log = x(i)
    endif

    if (ref(i) /= 0.) then
      rel_err = err / abs(ref(i))
      if (rel_err > max_rel_err) then
        max_rel_err = rel_err
        x_max_rel = x(i)
      endif

      rel_err_log = err_log / abs(ref(i))
      if (rel_err_log > max_rel_err_log) then
        max_rel_err_log = rel_err_log
        x_max_rel_log = x(i)
      endif
    endif

    ulp_err = real(err, kind(rmold)) / ulp_val
    ! A NaN result is as wrong as a result can be, and would otherwise never become the maximum.
    if (ieee_is_nan(val(i))) ulp_err = huge(1.0)
    if (ulp_err > max_ulp) then
      max_ulp = ulp_err
      x_max_ulp = x(i)
    endif
    if (ulp_err > 0.5) count_half_ulp = count_half_ulp + 1

    ulp_err_log = real(err_log, kind(rmold)) / ulp_val
    if (ulp_err_log > max_ulp_log) then
      max_ulp_log = ulp_err_log
      x_max_ulp_log = x(i)
    endif
    if (ulp_err_log > 0.5) count_half_ulp_log = count_half_ulp_log + 1

  enddo

  print '(2x,"Tested ", i0, " values across x interval [", ES12.5, ",", ES12.5, "]")', &
      npts, xmin, xmax
  print '(2x,"log_repro max abs err:", t34, ES12.5, " at input = ", ES14.5E3)', &
      max_abs_err, x_max_abs
  print '(2x,"log_repro max rel err:", t34, ES12.5, " at input = ", ES14.5E3)', &
      max_rel_err, x_max_rel
  print '(2x,"log_repro max ULP err:", t34, f12.10, " at input = ", ES14.5E3)', &
      max_ulp, x_max_ulp
  print '(2x,"log_repro points > 0.5 ULP:", t34, i12)', count_half_ulp
  print '(2x,"log() max abs err:", t34, ES12.5, " at input = ", ES14.5E3)', &
      max_abs_err_log, x_max_abs_log
  print '(2x,"log() max rel err:", t34, ES12.5, " at input = ", ES14.5E3)', &
      max_rel_err_log, x_max_rel_log
  print '(2x,"log() max ULP err:", t34, f12.10, " at input = ", ES14.5E3)', &
      max_ulp_log, x_max_ulp_log
  print '(2x,"log() points > 0.5 ULP:", t34, i12)', count_half_ulp_log

  if (present(max_ulp_tol)) then
    call check(error, max_ulp < max_ulp_tol, "Max ULP error exceeds tolerance")
  endif
end subroutine check_log_accuracy_comparison




!> Test the logarithmic property: log(x*y) = log(x) + log(y)
!!
!! This property test checks that log_repro of a product equals the sum of log_repro of its factors.  The error is
!! measured in units of the spacing of the largest of |log(x1)|, |log(x2)| and 1, so that it is bounded when the
!! product is close to 1: the rounding of x1*x2 then changes log(x1*x2) by up to 1.1e-16, which is a large relative
!! error of a small logarithm.  With results within 0.51 ULP, the difference is at most about 3.5 of these units.
!! The pairs come from an integer linear congruential generator and are exact, so they do not depend on the
!! compiler.  A multiplicative error of log_repro satisfies the identity, so this is not a test of accuracy.
subroutine test_log_product_property(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  integer, parameter :: npts = 1000
  real, parameter :: tol = 4.
    ! Error tolerance [nondim]

  real :: r1, r2
    ! Input logarithms [nondim]
  real :: x1, x2
    ! Test inputs [nondim]
  real :: l1, l2, log_product, log_sum
    ! log_repro of the factors, of the product and the sum of the logarithms of the factors [nondim]
  real :: log_product_std, log_sum_std
    ! Product and sum-form log results [nondim]
  real :: err, err_std, max_err, max_err_std
    ! Errors and maxima for log_repro and log, in units of the spacing of the largest logarithm [nondim]
  real :: r1_max, r2_max, r1_max_std, r2_max_std
    ! Input logarithms at maximum errors [nondim]
  real :: unit_err
    ! The spacing of the largest of the logarithms and 1 [nondim]
  integer :: i
  integer(kind=int_kind) :: seed
    ! State of the pseudo-random sequence

  max_err = 0.
  max_err_std = 0.
  r1_max = 0. ; r2_max = 0. ; r1_max_std = 0. ; r2_max_std = 0.

  ! Use a deterministic integer sequence for reproducibility.
  seed = 246813579_int_kind

  do i = 1, npts
    ! Generate pseudo-random logarithms in a range where the product is finite.
    ! Keep r1, r2 in [-5, 5) so x1*x2 is in exp([-10, 10]).  Both are exact multiples of 2**-31.
    seed = next_lcg(seed)
    r1 = real(10_int_kind * (seed - 2_int_kind**30)) / 2.**31
    seed = next_lcg(seed)
    r2 = real(10_int_kind * (seed - 2_int_kind**30)) / 2.**31

    x1 = exp_repro(r1)
    x2 = exp_repro(r2)

    l1 = log_repro(x1)
    l2 = log_repro(x2)
    log_product = log_repro(x1 * x2)
    log_sum = l1 + l2
    log_product_std = log(x1 * x2)
    log_sum_std = log(x1) + log(x2)

    unit_err = spacing(max(abs(l1), abs(l2), 1.))
    err = abs(log_sum - log_product) / unit_err
    if (ieee_is_nan(err)) err = huge(1.)
    if (err > max_err) then
      max_err = err
      r1_max = r1
      r2_max = r2
    endif

    err_std = abs(log_sum_std - log_product_std) / unit_err
    if (err_std > max_err_std) then
      max_err_std = err_std
      r1_max_std = r1
      r2_max_std = r2
    endif
  enddo

  print '("Tested ", i0, " random positive (x1, x2) pairs")', npts
  print '("log_repro max err in log_repro(x1*x2) vs log_repro(x1)+log_repro(x2), in ULP of the largest log:", &
         &t100, f8.4)', max_err
  print '("  at log(x1) = ", f10.6, ", log(x2) = ", f10.6)', r1_max, r2_max
  print '("log() max err in log(x1*x2) vs log(x1)+log(x2), in ULP of the largest log:", t100, f8.4)', max_err_std
  print '("  at log(x1) = ", f10.6, ", log(x2) = ", f10.6)', r1_max_std, r2_max_std

  call check(error, max_err <= tol, "log_repro product property test failed: the largest difference is "// &
             to_string(max_err)//" ULP of the largest logarithm")
end subroutine test_log_product_property


!> Test the logarithmic property: log(1/x) = -log(x)
!!
!! This property test checks that log_repro(1/x) equals -log_repro(x).  The error is measured in units of the spacing
!! of the larger of |log(x)| and 1.  The rounding of 1/x changes its logarithm by up to 1.1e-16, so with results
!! within 0.51 ULP the difference is at most about 1.5 of these units.  The inputs come from an integer linear
!! congruential generator and are exact.  A multiplicative error of log_repro satisfies the identity, so this is not a
!! test of accuracy.
subroutine test_log_reciprocal_property(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  integer, parameter :: npts = 1000
  real, parameter :: tol = 2.
    ! Error tolerance [nondim]

  real :: r
    ! Input logarithm [nondim]
  real :: x
    ! Test input [nondim]
  real :: log_inv_x, neg_log_x
    ! Reciprocal-input and negated log_repro results [nondim]
  real :: log_inv_x_std, neg_log_x_std
    ! Reciprocal-input and negated log results [nondim]
  real :: err, err_std, max_err, max_err_std
    ! Errors and maxima for log_repro and log, in units of the spacing of the logarithm [nondim]
  real :: r_max, r_max_std
    ! Input logarithms at maximum errors [nondim]
  real :: unit_err
    ! The spacing of the larger of the logarithm and 1 [nondim]
  integer :: i
  integer(kind=int_kind) :: seed
    ! State of the pseudo-random sequence

  max_err = 0.
  max_err_std = 0.
  r_max = 0. ; r_max_std = 0.

  ! Use a deterministic integer sequence for reproducibility.
  seed = 135792468_int_kind

  do i = 1, npts
    ! Generate pseudo-random logarithms that avoid overflow and underflow.
    ! Keep r in [-300, 300) so x and 1/x are both representable.  r is an exact multiple of 2**-31.
    seed = next_lcg(seed)
    r = real(600_int_kind * (seed - 2_int_kind**30)) / 2.**31

    x = exp_repro(r)

    log_inv_x = log_repro(1. / x)
    neg_log_x = -log_repro(x)
    log_inv_x_std = log(1. / x)
    neg_log_x_std = -log(x)

    unit_err = spacing(max(abs(neg_log_x), 1.))
    err = abs(log_inv_x - neg_log_x) / unit_err
    if (ieee_is_nan(err)) err = huge(1.)
    if (err > max_err) then
      max_err = err
      r_max = r
    endif

    err_std = abs(log_inv_x_std - neg_log_x_std) / unit_err
    if (err_std > max_err_std) then
      max_err_std = err_std
      r_max_std = r
    endif
  enddo

  print '("Tested ", i0, " random positive x values")', npts
  print '("log_repro max err in log_repro(1/x) vs -log_repro(x), in ULP of the log:", t80, f8.4)', max_err
  print '("  at log(x) = ", f10.6)', r_max
  print '("log() max err in log(1/x) vs -log(x), in ULP of the log:", t80, f8.4)', max_err_std
  print '("  at log(x) = ", f10.6)', r_max_std

  call check(error, max_err <= tol, "log_repro reciprocal property test failed: the largest difference is "// &
             to_string(max_err)//" ULP of the logarithm")
end subroutine test_log_reciprocal_property


!> The next value of a linear congruential sequence in [0, 2**31), in integer arithmetic so that it does not depend
!! on the compiler or its options
function next_lcg(seed) result(next)
  integer(kind=int_kind), intent(in) :: seed !< The current value, in [0, 2**31)
  integer(kind=int_kind) :: next !< The next value, in [0, 2**31)

  next = modulo(seed * 1103515245_int_kind + 12345_int_kind, 2_int_kind**31)
end function next_lcg


!> Test log_repro at subnormal inputs, which it normalizes with integer operations before the table path.
!!
!! The smallest subnormal, which test_log_smallest_subnormal checks, has a single fraction bit, so it does not test
!! the normalization of the other fraction bits.  This test checks five subnormals with different leading bits and a
!! sweep of 2001 inputs that are uniformly spaced in their bit patterns over the subnormal range, against a real128
!! reference.  The inputs are given as bit patterns, so that they are subnormal even if the build flushes subnormal
!! results of arithmetic to zero.
subroutine test_log_subnormals(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  integer, parameter :: npts_sweep = 2001
  integer(kind=int_kind), parameter :: point_bits(5) = [ 3_int_kind, 12345_int_kind, &
      1501199875790165_int_kind, 2251799813685248_int_kind, 4503599627370495_int_kind ]
    !< Bit patterns of 3 * nearest(0, 1), a small subnormal, about tiny/3, tiny/2 and nearest(tiny, -1)
  real :: x(npts_sweep + 5), val(npts_sweep + 5)
    ! Inputs and results [nondim]
  real(kind=realq) :: ref(npts_sweep + 5)
    ! Quad references [nondim]
  integer(kind=int_kind) :: start_bits, end_bits, span, step, rem, offset, denom
    !< Bit coordinates of the sweep and its integer-grid spacing
  integer :: i

  if (realquad < 0) then
    call skip_test(error, "Quad precision is unavailable.")
    return
  endif

  do i = 1, 5
    x(i) = transfer(point_bits(i), 0.)
  enddo
  start_bits = 1_int_kind
  end_bits = transfer(tiny(1.), 0_int_kind) - 1_int_kind
  span = end_bits - start_bits
  denom = int(npts_sweep - 1, int_kind)
  step = span / denom
  rem = modulo(span, denom)
  do i = 1, npts_sweep
    offset = int(i - 1, int_kind)
    x(5 + i) = transfer(start_bits + offset * step + (offset * rem) / denom, 0.)
  enddo

  do i = 1, size(x)
    val(i) = log_repro(x(i))
    ref(i) = log(real(x(i), realq))
  enddo
  print '(1x,a)', '=== log_repro() accuracy for subnormal inputs'
  call check_ulp_accuracy(error, x, val, ref, max_ulp_tol=1.)
end subroutine test_log_subnormals


!> Return two checksums of the bit patterns of log_repro over a grid of positive normal inputs whose bit patterns
!! are uniformly spaced integers from start_bits to end_bits, as in the optional value dump.  The first is the sum of
!! the low 32 bits and 3 times the high 32 bits of each result, and the second is the exclusive or of the results
!! rotated by their index, so that it depends on the order.  Neither can overflow for 100000 points.
subroutine log_grid_checksums(npts, start_bits, end_bits, sum_chk, xor_chk)
  integer,                intent(in)  :: npts       !< Number of points in the grid
  integer(kind=int_kind), intent(in)  :: start_bits !< Bit pattern of the first input
  integer(kind=int_kind), intent(in)  :: end_bits   !< Bit pattern of the last input
  integer(kind=int_kind), intent(out) :: sum_chk    !< The sum of the 32-bit halves of the results
  integer(kind=int_kind), intent(out) :: xor_chk    !< The exclusive or of the rotated results

  integer(kind=int_kind) :: span, step, rem, offset, denom, bits
    !< Integer-grid spacing values and the bit pattern of a result
  integer :: i

  span = end_bits - start_bits
  denom = int(npts - 1, int_kind)
  step = span / denom
  rem = modulo(span, denom)
  sum_chk = 0_int_kind ; xor_chk = 0_int_kind
  do i = 1, npts
    offset = int(i - 1, int_kind)
    bits = transfer(log_repro(transfer(start_bits + offset * step + (offset * rem) / denom, 0.)), 0_int_kind)
    sum_chk = sum_chk + (ibits(bits, 0, 32) + 3_int_kind * ibits(bits, 32, 32))
    xor_chk = ieor(xor_chk, ishftc(bits, modulo(i, 64)))
  enddo
end subroutine log_grid_checksums


!> Test the bit patterns of log_repro over the wide grid of the value dump, 100000 inputs from 1e-10 to 1e10, against
!! checksums of the results of a build without FMA contraction.  These inputs use the table path, apart from about 290
!! that are within the near-one cutoffs, and their results are the same with FMA contraction (-O2 -mfma and
!! -O3 -march=native) as without.
subroutine test_log_golden_wide(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  integer(kind=int_kind), parameter :: sum_ref = 859914949832587_int_kind
    !< The expected sum of the 32-bit halves of the results
  integer(kind=int_kind), parameter :: xor_ref = 8457821646994521306_int_kind
    !< The expected exclusive or of the rotated results
  integer(kind=int_kind) :: sum_chk, xor_chk
    !< The checksums of the results

  call log_grid_checksums(log_dump_npts, log_dump_wide_start_bits, log_dump_wide_end_bits, sum_chk, xor_chk)
  print '(2x,"wide grid checksums: ",i0,", ",Z16.16)', sum_chk, xor_chk
  call check(error, (sum_chk == sum_ref) .and. (xor_chk == xor_ref), &
             "log_repro results over the wide grid differ from the expected bit patterns: checksums "// &
             to_string(sum_chk)//" and "//to_string(xor_chk)//", expected "//to_string(sum_ref)//" and "// &
             to_string(xor_ref))
end subroutine test_log_golden_wide


!> Test the bit patterns of log_repro over the near-one interval of the value dump, 100000 inputs from 1 - 1/16 to
!! 1 + 265/4096, against checksums of the results of a build without FMA contraction, and at two inputs: one whose
!! result changes with gfortran FMA contraction and that of test_log_near_one_sensitive_bit, whose result has differed
!! between GCC and NVHPC builds.  The grid ends at the near-one cutoffs, so a change of either cutoff sends
!! some of these inputs through the table path, which changes the bits of some results although both paths are
!! accurate to 1 ULP.  The compensated polynomial of the near-one path changes with FMA contraction: with gfortran
!! -O2 -mfma or -O3 -march=native 16 of these results change by one ULP, so this test fails in such a build, as does
!! a build that otherwise changes the order of evaluation (#286).
subroutine test_log_golden_near_one(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  integer(kind=int_kind), parameter :: sum_ref = 959556079141137_int_kind
    !< The expected sum of the 32-bit halves of the results
  integer(kind=int_kind), parameter :: xor_ref = -1278355248387773199_int_kind
    !< The expected exclusive or of the rotated results
  integer(kind=int_kind), parameter :: x_bits(2) = [ 4606621433803475663_int_kind, 4607434661109602316_int_kind ]
    !< Inputs Z'3FEE01C9808E8ACF' and Z'3FF0E569BD42980C', whose results depend on the compiler or its options
  integer(kind=int_kind), parameter :: golden_bits(2) = [ -4634073891317118912_int_kind, &
                                                           4588014630356761006_int_kind ]
    !< Results Z'BFB0765925218840' and Z'3FABE6FF7AB5B9AE' without FMA contraction
  integer(kind=int_kind) :: sum_chk, xor_chk
    !< The checksums of the results
  real :: val
    !< A result [nondim]
  integer :: i

  call log_grid_checksums(log_dump_npts, transfer(1. - (1. / 16.), 0_int_kind), &
                          transfer(1. + 0.064697265625, 0_int_kind), sum_chk, xor_chk)
  print '(2x,"near-one grid checksums: ",i0,", ",Z16.16)', sum_chk, xor_chk
  call check(error, (sum_chk == sum_ref) .and. (xor_chk == xor_ref), &
             "log_repro results over the near-one grid differ from the expected bit patterns (#286"// &
             " if built with FMA contraction): checksums "//to_string(sum_chk)//" and "//to_string(xor_chk)// &
             ", expected "//to_string(sum_ref)//" and "//to_string(xor_ref))
  do i = 1, size(x_bits)
    val = log_repro(transfer(x_bits(i), 0.))
    print '(2x,"log_repro(",a,") = ",a)', real_bits_hex(transfer(x_bits(i), 0.)), real_bits_hex(val)
    call check(error, transfer(val, 0_int_kind) == golden_bits(i), "log_repro("//real_bits_hex(transfer(x_bits(i), &
               0.))//") = "//real_bits_hex(val)//" differs from the result without FMA contraction, "// &
               real_bits_hex(transfer(golden_bits(i), 0.))//" (#286)")
  enddo
end subroutine test_log_golden_near_one


!> Optionally print deterministic log comparison values for platform comparisons.
!!
!! Set MOM_DUMP_LOG in the environment to print two CSV tables: one with
!! points equally spaced in log(x) over [-700, 700], and one with points equally
!! spaced in x over the near-one special-case interval.
subroutine test_log_value_dump(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  character(len=8) :: concurrent_mode
  character(len=1) :: dump_enabled
  integer :: status
  logical :: use_do_concurrent

  call get_environment_variable("MOM_DUMP_LOG", dump_enabled, status=status)
  if (status /= 0) then
    call skip_test(error, "The log comparison dump is only written with MOM_DUMP_LOG set.")
    return
  endif

  use_do_concurrent = .false.
  call get_environment_variable("MOM_DUMP_LOG_DO_CONCURRENT", concurrent_mode, status=status)
  if (status == 0) then
    if ((concurrent_mode(1:1) == "1") .or. (concurrent_mode(1:1) == "T") .or. &
        (concurrent_mode(1:1) == "t") .or. (concurrent_mode(1:1) == "Y") .or. &
        (concurrent_mode(1:1) == "y")) use_do_concurrent = .true.
  endif

  print '(1x,a)', '=== optional log comparison dump'
  print '(a)', 'case,index,x_bits,log_repro_bits,log_bits,quad_ref_bits,x,log_repro,log,quad_ref'
  call dump_log_bit_grid(error, "wide", log_dump_npts, log_dump_wide_start_bits, &
      log_dump_wide_end_bits, use_do_concurrent)
  call dump_log_bit_grid(error, "near1", log_dump_npts, &
      transfer(1. - (1. / 16.), 0_int_kind), transfer(1. + 0.064697265625, 0_int_kind), &
      use_do_concurrent)
end subroutine test_log_value_dump


!> Print one deterministic binary64 bit-grid of log comparison values.
subroutine dump_log_bit_grid(error, grid_name, npts, start_bits, end_bits, use_do_concurrent)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: grid_name
    !< Label for the dumped grid.
  integer, intent(in) :: npts
    !< Number of points to print.
  integer(kind=int_kind), intent(in) :: start_bits
    !< Binary64 bit pattern for the first input value.
  integer(kind=int_kind), intent(in) :: end_bits
    !< Binary64 bit pattern for the last input value.
  logical, intent(in) :: use_do_concurrent
    !< If true, evaluate log_repro() using a do-concurrent loop.

  real :: x_vals(npts), val_repro_vals(npts), val_log_vals(npts), ref_vals(npts)
    ! Inputs, log_repro results, log results, and rounded references [nondim]
  real(kind=realq) :: ref_quad_vals(npts)
    ! Quad references [nondim]
  integer(kind=int_kind) :: x_bits_vals(npts)
    !< Input bit patterns.
  integer(kind=int_kind) :: span, step, rem
    !< Integer-grid spacing values.
  integer(kind=int_kind) :: denom
    !< Denominator for the uniformly spaced integer grid.
  integer :: i

  span = end_bits - start_bits
  denom = int(npts - 1, int_kind)
  step = span / denom
  rem = modulo(span, denom)

  if (use_do_concurrent) then
    !$omp target data map(from: x_bits_vals)
    do concurrent (i=1:npts)
      x_bits_vals(i) = start_bits + int(i - 1, int_kind) * step + &
          (int(i - 1, int_kind) * rem) / denom
    enddo
    !$omp end target data

    !$omp target data map(to: x_bits_vals) map(from: x_vals)
    do concurrent (i=1:npts)
      ! Decode positive normal binary64 inputs exactly without device TRANSFER.
      x_vals(i) = scale(1. + scale(real(ibits(x_bits_vals(i), 0, 52)), -52), &
          int(ibits(x_bits_vals(i), 52, 11)) - 1023)
    enddo
    !$omp end target data

    ! Check device input generation independently of the logarithm calls.
    call check_log_dump_grid(error, x_vals, x_bits_vals, start_bits, end_bits)
    !$omp target data map(to: x_vals) map(from: val_repro_vals)
    do concurrent (i=1:npts)
      val_repro_vals(i) = log_repro(x_vals(i))
    enddo
    !$omp end target data

    !call check_log_dump_grid(error, x_vals, x_bits_vals, start_bits, end_bits)
  else
    do i = 1, npts
      x_bits_vals(i) = start_bits + int(i - 1, int_kind) * step + &
          (int(i - 1, int_kind) * rem) / denom
      x_vals(i) = scale(1. + scale(real(ibits(x_bits_vals(i), 0, 52)), -52), &
          int(ibits(x_bits_vals(i), 52, 11)) - 1023)
      val_repro_vals(i) = log_repro(x_vals(i))
    enddo
  endif

  call check_log_dump_grid(error, x_vals, x_bits_vals, start_bits, end_bits)

  do i = 1, npts
    val_log_vals(i) = log(x_vals(i))
    ref_quad_vals(i) = log(real(x_vals(i), realq))
    ref_vals(i) = real(ref_quad_vals(i))

    print '(a,",",i0,",",a,",",a,",",a,",",a,3(",",ES26.17E3),",",ES46.37E3)', &
        trim(grid_name), i, real_bits_hex(x_vals(i)), real_bits_hex(val_repro_vals(i)), &
        real_bits_hex(val_log_vals(i)), real_bits_hex(ref_vals(i)), &
        x_vals(i), val_repro_vals(i), val_log_vals(i), ref_quad_vals(i)
  enddo
end subroutine dump_log_bit_grid


!> Check dump inputs on the host before formatting or reference evaluation.
subroutine check_log_dump_grid(error, x, x_bits, start_bits, end_bits)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any

  real, intent(in) :: x(:)
    !< Generated inputs [nondim]
  integer(kind=int_kind), intent(in) :: x_bits(:)
    !< Generated input bit patterns
  integer(kind=int_kind), intent(in) :: start_bits
    !< Expected start bit pattern
  integer(kind=int_kind), intent(in) :: end_bits
    !< Expected end bit pattern

  integer(kind=int_kind) :: denom, step, rem, offset, expected_bits, actual_bits
    !< Host grid spacing, coordinate, and expected and observed bit patterns.
  integer :: i

  denom = int(size(x) - 1, int_kind)
  step = (end_bits - start_bits) / denom
  rem = modulo(end_bits - start_bits, denom)
  do i = 1, size(x)
    offset = int(i - 1, int_kind)
    expected_bits = (start_bits + offset * step) + (offset * rem) / denom
    actual_bits = transfer(x(i), 0_int_kind)
    if ((x_bits(i) /= expected_bits) .or. (actual_bits /= expected_bits)) then
      print '(2x,"log dump input mismatch at index ",i0)', i
      print '(4x,"expected bits = ",Z16.16)', expected_bits
      print '(4x,"grid bits     = ",Z16.16)', x_bits(i)
      print '(4x,"x bits        = ",Z16.16)', actual_bits
      call check(error, .false., &
          "MOM_log_repro_tests: check_log_dump_grid: input grid differs from host formula")
      exit
    endif
  enddo
end subroutine check_log_dump_grid


!> Return the binary64 bit pattern of x formatted as 16 hexadecimal digits.
function real_bits_hex(x) result(hex_string)
  real, intent(in) :: x
    !< Value to format [nondim]
  character(len=16) :: hex_string
    !< Binary representation of x as hexadecimal digits.

  write(hex_string, '(Z16.16)') transfer(x, 0_int_kind)
end function real_bits_hex


!> Collect the log_repro tests.
subroutine collect_log_repro_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("test_log_elemental", test_log_elemental), &
    new_unittest("test_log_one", test_log_one), &
    new_unittest("test_log_general", test_log_general), &
    new_unittest("test_log_two", test_log_two), &
    new_unittest("test_log_half", test_log_half), &
    new_unittest("test_log_sqrt2", test_log_sqrt2), &
    new_unittest("test_log_inv_sqrt2", test_log_inv_sqrt2), &
    new_unittest("test_log_ten", test_log_ten), &
    new_unittest("test_log_pos_inf", test_log_pos_inf), &
    new_unittest("test_log_zero", test_log_zero), &
    new_unittest("test_log_neg_zero", test_log_neg_zero), &
    new_unittest("test_log_neg_inf", test_log_neg_inf), &
    new_unittest("test_log_negative", test_log_negative), &
    new_unittest("test_log_nan", test_log_nan), &
    new_unittest("test_log_neg_nan", test_log_neg_nan), &
    new_unittest("test_log_signaling_nan", test_log_signaling_nan), &
    new_unittest("test_log_neg_signaling_nan", test_log_neg_signaling_nan), &
    new_unittest("test_log_largest_float", test_log_largest_float), &
    new_unittest("test_log_smallest_float", test_log_smallest_float), &
    new_unittest("test_log_smallest_subnormal", test_log_smallest_subnormal), &
    new_unittest("test_log_near_one_above", test_log_near_one_above), &
    new_unittest("test_log_near_one_below", test_log_near_one_below), &
    new_unittest("test_log_near_one_sensitive_bit", test_log_near_one_sensitive_bit), &
    new_unittest("test_log_product_property", test_log_product_property), &
    new_unittest("test_log_reciprocal_property", test_log_reciprocal_property), &
    new_unittest("test_log_do_concurrent_bitwise", test_log_do_concurrent_bitwise), &
    new_unittest("test_log_value_dump", test_log_value_dump), &
    new_unittest("test_log_ulp_accuracy", test_log_ulp_accuracy), &
    new_unittest("test_log_near_one_sweep", test_log_near_one_sweep), &
    new_unittest("test_log_near_one_boundaries", test_log_near_one_boundaries), &
    new_unittest("test_log_subnormals", test_log_subnormals), &
    new_unittest("test_log_golden_wide", test_log_golden_wide), &
    new_unittest("test_log_golden_near_one", test_log_golden_near_one) ]
end subroutine collect_log_repro_tests

end module MOM_log_repro_tests
