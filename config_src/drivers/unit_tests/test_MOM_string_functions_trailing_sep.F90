! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the string-function tests of lists that end with a separator, which fail on purpose until
!! #323 is fixed (extract_word returns the last word again).
program test_MOM_string_functions_trailing_sep

use MOM_string_functions_tests, only : collect_trailing_sep_tests
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

! The string functions do not use MPI, FMS or MOM_error, so, like test_MOM_string_functions, this driver
! does not start them.
call run_unit_test_driver(collect_trailing_sep_tests, "test_MOM_string_functions_trailing_sep")

end program test_MOM_string_functions_trailing_sep
