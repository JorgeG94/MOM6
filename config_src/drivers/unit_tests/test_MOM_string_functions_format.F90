! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the tests of values that left_real and ints_to_string write in the wrong form, which fail on
!! purpose until #324 is fixed.
program test_MOM_string_functions_format

use MOM_string_functions_tests, only : collect_format_bug_tests
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

! The string functions do not use MPI, FMS or MOM_error, so, like test_MOM_string_functions, this driver
! does not start them.
call run_unit_test_driver(collect_format_bug_tests, "test_MOM_string_functions_format")

end program test_MOM_string_functions_format
