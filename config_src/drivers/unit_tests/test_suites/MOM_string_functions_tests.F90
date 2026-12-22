! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Test the string functions independently of model startup.
module MOM_string_functions_tests

use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check
use MOM_string_functions, only : left_int, left_ints, left_real, left_reals
use MOM_string_functions, only : ints_to_string, trim_trailing_commas, extractWord
use MOM_string_functions, only : extract_word, remove_spaces, extract_integer, extract_real
use MOM_string_functions, only : lowercase, uppercase, slasher

implicit none ; private

public :: collect_tests, collect_trailing_sep_tests, collect_format_bug_tests, collect_length_bug_tests

contains

!> Collect the string-function tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("format integers", test_format_integers), &
    new_unittest("format reals", test_format_reals), &
    new_unittest("real digits", test_real_digits), &
    new_unittest("real format limits", test_real_format_limits), &
    new_unittest("repeated reals", test_repeated_reals), &
    new_unittest("integer strings", test_integer_strings), &
    new_unittest("extract words", test_extract_words), &
    new_unittest("trim trailing commas", test_trim_trailing_commas), &
    new_unittest("remove spaces", test_remove_spaces), &
    new_unittest("extract integers", test_extract_integers), &
    new_unittest("extract reals", test_extract_reals), &
    new_unittest("case conversion", test_case_conversion), &
    new_unittest("slasher", test_slasher) ]
end subroutine collect_tests

!> Collect the tests of lists that end with a separator, which fail until #323 is fixed.
subroutine collect_trailing_sep_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  ! The two tests with no word at all are last, as with bounds checking (-fcheck=bounds) the current source
  ! stops the program in them, with "Substring out of bounds", and later tests would not run.
  tests = [ &
    new_unittest("word after a trailing separator", test_trailing_separator), &
    new_unittest("only a separator", test_only_separator), &
    new_unittest("empty string", test_empty_string) ]
end subroutine collect_trailing_sep_tests

!> Collect the tests of values that left_real and ints_to_string write in the wrong form, which fail until
!! #324 is fixed.
subroutine collect_format_bug_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("three-digit exponents", test_three_digit_exponents), &
    new_unittest("negative integer strings", test_negative_integer_strings) ]
end subroutine collect_format_bug_tests

!> Collect the tests of long words and repeated trailing commas, which fail until #325 is fixed.
subroutine collect_length_bug_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("long real words", test_long_real_words), &
    new_unittest("repeated trailing commas", test_repeated_trailing_commas) ]
end subroutine collect_length_bug_tests

!> Check integer formatting, including the largest integers.
subroutine test_format_integers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: values(5) = [ -1, 1, 3, 3, 0 ] ! Test values
  character(len=24) :: big_pos, big_neg ! huge(1) and -huge(1) written independently of left_int

  write(big_pos, '(I0)') huge(1)
  write(big_neg, '(I0)') -huge(1)

  call check(error, trim(left_int(-1)), "-1", more='left_int(-1)')
  call check(error, trim(left_int(-huge(1))), trim(big_neg), more='left_int(-huge(1))')
  call check(error, trim(left_int(huge(1))), trim(big_pos), more='left_int(huge(1))')
  call check(error, trim(left_ints(values(:))), "-1, 1, 3, 3, 0", more='left_ints(values(:))')
  call check(error, trim(left_ints([ 42 ])), "42", more='left_ints([ 42 ])')
  call check(error, trim(left_ints([ -huge(1), huge(1) ])), trim(big_neg)//", "//trim(big_pos), &
             more='left_ints([ -huge(1), huge(1) ])')
  ! left_ints stops with "End of record" for a list longer than its 1320-character result (for example
  ! 400 values of 4 digits), so no such list is tested here (#324).
end subroutine test_format_integers

!> Check real formatting and separators.
subroutine test_format_reals(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, parameter :: values(8) = [ 0., 1., -2., 1.3, 3.e-11, 3.e-11, 3.e-11, -5.1e12 ] !< Test values [A]

  call check(error, trim(left_real(0.)), "0.0", more='left_real(0.)')
  call check(error, trim(left_reals(values(:))), "0.0, 1.0, -2.0, 1.3, 3*3.0E-11, -5.1E+12", &
             more='left_reals(values(:))')
  call check(error, trim(left_reals(values(:), sep=" ")), "0.0 1.0 -2.0 1.3 3*3.0E-11 -5.1E+12", &
             more='left_reals(values(:), sep=" ")')
  call check(error, trim(left_reals(values(:), sep=",")), "0.0,1.0,-2.0,1.3,3*3.0E-11,-5.1E+12", &
             more='left_reals(values(:), sep=",")')
end subroutine test_format_reals

!> Check that left_real writes enough digits for values that need many of them to be read back.
subroutine test_real_digits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, parameter :: values(10) = [ 1./3., 0.1+0.2, 9.80616, 1035.0123456789, -2./3., 7.2921e-5, &
                                    1.25e-120, -1.5e200, 123456789.125, -1.2345678901234567e-20 ] !< Test values [A]
  ! left_real writes at most 16 significant digits for all of these values (16 decimals in the fixed-point
  ! form, used from 1.0e-3 to 1.0e4, or 15 decimals in the exponent form), so the string can differ from the
  ! value by up to 5e-16 relative, plus the rounding when the string is read, about 1.1e-16.  Values from
  ! 1.0e-3 to 0.1 get fewer significant digits in the fixed-point form, so none is used here.  0.1+0.2 is
  ! written as 0.3, about 1.9e-16 from the value.  The last value needs 16 significant digits in the exponent
  ! form: with 15 it would be about 2.6e-15 from the value.
  real, parameter :: rel_tol = 1.0e-15 ! The relative tolerance for reading back a value [nondim]
  character(len=32) :: str ! The string written by left_real
  real :: val_read   ! The value read back from str [A]
  integer :: k, ios

  do k=1,size(values)
    str = left_real(values(k))
    val_read = 0.0
    read(str, *, iostat=ios) val_read
    call check(error, ios, 0, more='Reading back left_real for value '//trim(left_int(k))//', "'//trim(str)//'"')
    call check(error, val_read, values(k), thr=rel_tol, rel=.true., &
               more='Value read back from left_real: "'//trim(str)//'"')
  enddo
end subroutine test_real_digits

!> Check the exact strings at the limits between the fixed-point and exponent forms of left_real.
subroutine test_real_format_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check(error, trim(left_real(1.0e-3)), "0.001", more='left_real(1.0e-3)')
  call check(error, trim(left_real(9.99e-4)), "9.99E-04", more='left_real(9.99e-4)')
  call check(error, trim(left_real(100.)), "100.0", more='left_real(100.)')
  call check(error, trim(left_real(9999.5)), "9999.5", more='left_real(9999.5)')
  call check(error, trim(left_real(1.0e4)), "1.0E+04", more='left_real(1.0e4)')
  call check(error, trim(left_real(7.2921e-5)), "7.2921E-05", more='left_real(7.2921e-5)')
  call check(error, trim(left_real(1.0e-99)), "1.0E-99", more='left_real(1.0e-99)')
  call check(error, trim(left_real(1.0e-100)), "1.0E-100", more='left_real(1.0e-100)')
  call check(error, trim(left_real(1.25e-120)), "1.25E-120", more='left_real(1.25e-120)')
  call check(error, trim(left_real(1.0e100)), "1.0E+100", more='left_real(1.0e100)')
  call check(error, trim(left_real(-1.5e200)), "-1.5E+200", more='left_real(-1.5e200)')
  ! Values between 1.0e-100 and 1.0e-99 are written without the "E" (#324), so they are only
  ! tested by test_MOM_string_functions_format.
end subroutine test_real_format_limits

!> Check the repeat counts that left_reals writes for repeated values.
subroutine test_repeated_reals(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check(error, trim(left_reals([ 5. ])), "5.0", more='left_reals([ 5. ])')
  call check(error, trim(left_reals([ 2., 2. ])), "2*2.0", more='left_reals([ 2., 2. ])')
  call check(error, trim(left_reals([ 1., 2., 2. ])), "1.0, 2*2.0", more='left_reals([ 1., 2., 2. ])')
  call check(error, trim(left_reals([ 2., 2., 2., 2., 1. ])), "4*2.0, 1.0", &
             more='left_reals([ 2., 2., 2., 2., 1. ])')
end subroutine test_repeated_reals

!> Check fixed-width integer strings.
subroutine test_integer_strings(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: values(5) = [ -1, 1, 3, 3, 0 ] ! Test values

  call check(error, trim(ints_to_string(values(:), 5)), "_-0001_0001_0003_0003_0000", &
             more='ints_to_string(values(:), 5)')
  call check(error, trim(ints_to_string(values(2:), 2)), "_0001_0003", more='ints_to_string(values(2:), 2)')
  call check(error, trim(ints_to_string(values(:))), "_-0001_0001_0003", more='ints_to_string(values(:))')
  ! The diagnostics code asks for max(n,3) values, which can be more than there are.
  call check(error, trim(ints_to_string([ 1, 2 ], 5)), "_0001_0002", more='ints_to_string([ 1, 2 ], 5)')
  call check(error, trim(ints_to_string([ 7 ])), "_0007", more='ints_to_string([ 7 ])')
  ! More than one negative value does not fit in the result (#324), so that is only tested by
  ! test_MOM_string_functions_format.
end subroutine test_integer_strings

!> Check word extraction.
subroutine test_extract_words(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check(error, trim(trim_trailing_commas("One, Two, Three, ")), "One, Two, Three", &
             more='trim_trailing_commas("One, Two, Three, ")')
  call check(error, trim(extractWord("One Two,Three", 1)), "One", more='extractWord("One Two,Three", 1)')
  call check(error, trim(extractWord("One Two,Three", 2)), "Two", more='extractWord("One Two,Three", 2)')
  call check(error, trim(extractWord("One Two,Three", 3)), "Three", more='extractWord("One Two,Three", 3)')
  call check(error, trim(extractWord("One Two,  Three", 3)), "Three", more='extractWord("One Two,  Three", 3)')
  call check(error, trim(extractWord(" One Two,Three", 1)), "One", more='extractWord(" One Two,Three", 1)')
  call check(error, trim(extractWord(" One , Two ", 2)), "Two", more='extractWord(" One , Two ", 2)')
  call check(error, trim(extract_word("One,Two,Three", ",", 3)), "Three", more='extract_word("One,Two,Three", ",", 3)')
  call check(error, trim(extract_word("One,Two,Three", ",", 4)), "", more='extract_word("One,Two,Three", ",", 4)')
  call check(error, trim(extract_word("One,,Two", ",", 2)), "Two", more='extract_word("One,,Two", ",", 2)')
  call check(error, trim(extract_word(",One", ",", 1)), "One", more='extract_word(",One", ",", 1)')
  call check(error, trim(extract_word(",One", ",", 2)), "", more='extract_word(",One", ",", 2)')
  call check(error, trim(extract_word("a b:c", ":", 1)), "a b", more='extract_word("a b:c", ":", 1)')
  ! The last word of a list that ends with a separator is found correctly, but asking for the word after
  ! it returns the last word again (#323), which test_MOM_string_functions_trailing_sep
  ! tests.
  call check(error, trim(extract_word("One,Two,", ",", 2)), "Two", more='extract_word("One,Two,", ",", 2)')
end subroutine test_extract_words

!> Check trailing-comma removal and left adjustment.
subroutine test_trim_trailing_commas(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check(error, trim(trim_trailing_commas("  a, b, ")), "a, b", more='trim_trailing_commas("  a, b, ")')
  call check(error, trim(trim_trailing_commas("  a, b")), "a, b", more='trim_trailing_commas("  a, b")')
  call check(error, trim(trim_trailing_commas("a")), "a", more='trim_trailing_commas("a")')
  call check(error, trim(trim_trailing_commas(",")), "", more='trim_trailing_commas(",")')
  call check(error, trim(trim_trailing_commas("   ")), "", more='trim_trailing_commas("   ")')
  call check(error, trim(trim_trailing_commas("")), "", more='trim_trailing_commas("")')
  ! Only one of two trailing commas is removed (#325), which is only tested by
  ! test_MOM_string_functions_lengths.
end subroutine test_trim_trailing_commas

!> Check removal of spaces, including empty input.
subroutine test_remove_spaces(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check(error, trim(remove_spaces("1 2 3")), "123", more='remove_spaces("1 2 3")')
  call check(error, trim(remove_spaces(" 1 2 3")), "123", more='remove_spaces(" 1 2 3")')
  call check(error, trim(remove_spaces("1 2 3 ")), "123", more='remove_spaces("1 2 3 ")')
  call check(error, trim(remove_spaces("123")), "123", more='remove_spaces("123")')
  call check(error, trim(remove_spaces(" ")), "", more='remove_spaces(" ")')
  call check(error, trim(remove_spaces("")), "", more='remove_spaces("")')
  ! remove_spaces writes past the end of its 120-character result when more than 120 characters remain
  ! (#325), so no such string is tested.
end subroutine test_remove_spaces

!> Check integer extraction and defaults.
subroutine test_extract_integers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check(error, extract_integer("1", "", 1), 1, more='extract_integer("1", "", 1)')
  call check(error, extract_integer("1,2,3", ",", 1), 1, more='extract_integer("1,2,3", ",", 1)')
  call check(error, extract_integer("1,2", ",", 2), 2, more='extract_integer("1,2", ",", 2)')
  call check(error, extract_integer("1,2", ",", 3), 0, more='extract_integer("1,2", ",", 3)')
  call check(error, extract_integer("1,2", ",", 4, 4), 4, more='extract_integer("1,2", ",", 4, 4)')
  call check(error, extract_integer("-123,45", ",", 1), -123, more='extract_integer("-123,45", ",", 1)')
  call check(error, extract_integer("-123,45", ",", 2), 45, more='extract_integer("-123,45", ",", 2)')
  call check(error, extract_integer(" +7, -9876", ", ", 2), -9876, more='extract_integer(" +7, -9876", ", ", 2)')
end subroutine test_extract_integers

!> Check real extraction and defaults.
subroutine test_extract_reals(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check(error, extract_real("1.", "", 1) == 1., more='extract_real("1.", "", 1) == 1.')
  call check(error, extract_real("1.,2.,3.", ",", 1) == 1., more='extract_real("1.,2.,3.", ",", 1) == 1.')
  call check(error, extract_real("1.,2.", ",", 2) == 2., more='extract_real("1.,2.", ",", 2) == 2.')
  call check(error, extract_real("1.,2.", ",", 3) == 0., more='extract_real("1.,2.", ",", 3) == 0.')
  call check(error, extract_real("1.,2.", ",", 4, 4.) == 4., more='extract_real("1.,2.", ",", 4, 4.) == 4.')
  call check(error, extract_real("-2.5e-3, 44712.0", ", ", 1) == -2.5e-3, &
             more='extract_real("-2.5e-3, 44712.0", ", ", 1) == -2.5e-3')
  call check(error, extract_real("-2.5e-3, 44712.0", ", ", 2) == 44712.0, &
             more='extract_real("-2.5e-3, 44712.0", ", ", 2) == 44712.0')
  call check(error, extract_real("1.0E+300", ",", 1) == 1.0e300, more='extract_real("1.0E+300", ",", 1) == 1.0e300')
end subroutine test_extract_reals

!> Check case conversion at the ends of the alphabet and next to them.
subroutine test_case_conversion(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  ! "@" and "[" are next to "A" and "Z", and "`" and "{" are next to "a" and "z".
  call check(error, lowercase("AZaz09_[@"), "azaz09_[@", more='lowercase("AZaz09_[@")')
  call check(error, lowercase("AZaz09_`{"), "azaz09_`{", more='lowercase("AZaz09_`{")')
  call check(error, uppercase("AZaz09_[@"), "AZAZ09_[@", more='uppercase("AZaz09_[@")')
  call check(error, uppercase("AZaz09_`{"), "AZAZ09_`{", more='uppercase("AZaz09_`{")')
  call check(error, lowercase(""), "", more='lowercase("")')
  call check(error, len(uppercase("ab  ")), 4, more='len(uppercase("ab  "))')
end subroutine test_case_conversion

!> Check that slasher ends directory names with a single "/".
subroutine test_slasher(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check(error, trim(slasher("")), "./", more='slasher("")')
  call check(error, trim(slasher("   ")), "./", more='slasher("   ")')
  call check(error, trim(slasher("a")), "a/", more='slasher("a")')
  call check(error, trim(slasher("a/")), "a/", more='slasher("a/")')
  call check(error, trim(slasher("dir/sub")), "dir/sub/", more='slasher("dir/sub")')
end subroutine test_slasher

!> Check that no word is found after a list that ends with a separator (#323).  These
!! checks fail with the current source, which returns the last word again, separator included.
subroutine test_trailing_separator(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check(error, trim(extract_word("One,Two,", ",", 3)), "", more='extract_word("One,Two,", ",", 3)')
  call check(error, trim(extract_word("One,,", ",", 2)), "", more='extract_word("One,,", ",", 2)')
  call check(error, trim(extractWord("One, Two, ", 3)), "", more='extractWord("One, Two, ", 3)')
  call check(error, extract_integer("1,2,", ",", 3, -9), -9, more='extract_integer("1,2,", ",", 3, -9)')
  ! As TIDAL_PERIODS is read in MOM_internal_tides, so a second period is missing and should give an error.
  call check(error, extract_real("44712.0,", " ,", 2, 0.) == 0., more='extract_real("44712.0,", " ,", 2, 0.) == 0.')
  ! As the total depth of ALE_COORDINATE_CONFIG = "UNIFORM:50," is read in MOM_regridding.
  call check(error, extract_real("50,", ",", 2, missing_value=4000.) == 4000., &
             more='extract_real("50,", ",", 2, missing_value=4000.) == 4000.')
end subroutine test_trailing_separator

!> Check that a string of only a separator has no words (#323).  The current source reads
!! string(0:0), before the start of the string, so its result depends on the memory there; with bounds checking
!! it stops the program.
subroutine test_only_separator(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check(error, trim(extract_word(",", ",", 1)), "", more='extract_word(",", ",", 1)')
end subroutine test_only_separator

!> Check that an empty string has no words (#323).  The current source reads string(0:0), as
!! in test_only_separator.
subroutine test_empty_string(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check(error, trim(extract_word("", ",", 1)), "", more='extract_word("", ",", 1)')
end subroutine test_empty_string

!> Check that values below 1.0e-99 are written with an "E" before their three-digit exponent
!! (#324).  The current source uses the format with a three-digit exponent only up to 1.0e-100,
!! so values between 1.0e-100 and 1.0e-99 are written as "1.25000000000000-100".
subroutine test_three_digit_exponents(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check(error, trim(left_real(1.25e-100)), "1.25E-100", more='left_real(1.25e-100)')
  call check(error, trim(left_real(-9.99e-100)), "-9.99E-100", more='left_real(-9.99e-100)')
  call check(error, trim(left_reals([ 5.e-100, 5.e-100 ])), "2*5.0E-100", more='left_reals([ 5.e-100, 5.e-100 ])')
end subroutine test_three_digit_exponents

!> Check that every negative value has room in the result of ints_to_string (#324).  The result has
!! 5 characters for each value, but a negative value needs 6, so the current source cuts off the end.
subroutine test_negative_integer_strings(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check(error, trim(ints_to_string([ -1, -2, -3 ])), "_-0001_-0002_-0003", more='ints_to_string([ -1, -2, -3 ])')
  call check(error, trim(ints_to_string([ -1, -2 ], 2)), "_-0001_-0002", more='ints_to_string([ -1, -2 ], 2)')
end subroutine test_negative_integer_strings

!> Check that extract_real reads all of a word that is longer than 20 characters (#325).  The
!! current source keeps only the first 20 characters, so the exponents below are cut off.
subroutine test_long_real_words(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, parameter :: rel_tol = 1.0e-15 ! A relative tolerance for reading a value [nondim]

  call check(error, extract_real("1.234567890123456789E-05", ",", 1), 1.234567890123456789e-5, thr=rel_tol, &
             rel=.true., more='extract_real("1.234567890123456789E-05", ",", 1)')
  call check(error, extract_real("0.5,-1.23456789012345E-100", ",", 2), -1.23456789012345e-100, thr=rel_tol, &
             rel=.true., more='extract_real("0.5,-1.23456789012345E-100", ",", 2)')
end subroutine test_long_real_words

!> Check that trim_trailing_commas removes all trailing commas and blanks, as its description says
!! (#325).  The current source removes only the last comma.
subroutine test_repeated_trailing_commas(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check(error, trim(trim_trailing_commas("a, b,, ")), "a, b", more='trim_trailing_commas("a, b,, ")')
  call check(error, trim(trim_trailing_commas("a, b, , ")), "a, b", more='trim_trailing_commas("a, b, , ")')
end subroutine test_repeated_trailing_commas

end module MOM_string_functions_tests
