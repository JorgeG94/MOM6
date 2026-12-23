! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the tests of the checks in MOM_testdrive_utils, which the other unit test suites use.
program test_MOM_testdrive_utils

use MOM_testdrive_utils, only : run_unit_test_driver
use MOM_testdrive_utils_tests, only : collect_tests

implicit none

call run_unit_test_driver(collect_tests, "test_MOM_testdrive_utils")

end program test_MOM_testdrive_utils
