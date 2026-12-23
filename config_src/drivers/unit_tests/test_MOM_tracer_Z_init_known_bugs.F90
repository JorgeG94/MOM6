! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the initialization of tracers from depth-space files that check the correct behavior
!! where the code has the known bugs #340 (tracer_z_init_array drops the slope in a layer that starts in
!! the cell where the previous layer ended), #341 (tracer_z_init_array gives 0 to a layer whose top is at
!! the bottom of the valid data) and #342 (tracer_Z_init uses the missing values of a file as data
!! unless missing_val is passed).  These tests fail on purpose until the bugs are fixed.
program test_MOM_tracer_Z_init_known_bugs

use MOM_tracer_Z_init_tests, only : collect_known_bug_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_known_bug_tests, "test_MOM_tracer_Z_init_known_bugs")
call test_infra_end()

end program test_MOM_tracer_Z_init_known_bugs
