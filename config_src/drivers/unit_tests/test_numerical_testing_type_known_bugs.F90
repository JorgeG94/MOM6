! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the numerical testing type that check the correct behavior where the source has the
!! known bugs #433 (a NaN passes real_scalar and real_arr) and #434 (real_scalar and int_arr
!! report a failure that is ignored as passed).  These tests fail on purpose until the bugs are fixed.
program test_numerical_testing_type_known_bugs

use numerical_testing_type_tests, only : collect_known_bug_tests
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call run_unit_test_driver(collect_known_bug_tests, "test_numerical_testing_type_known_bugs")

end program test_numerical_testing_type_known_bugs
