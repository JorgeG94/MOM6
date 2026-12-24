! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the global means that check the correct behavior where the code has the known bug
!! #68 (global_j_mean without a mask returns twice the mean).  These tests fail on purpose until the bug is fixed.
program test_MOM_spatial_means_known_bugs

use MOM_spatial_means_tests, only : collect_known_bug_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_known_bug_tests, "test_MOM_spatial_means_known_bugs")
call test_infra_end()

end program test_MOM_spatial_means_known_bugs
