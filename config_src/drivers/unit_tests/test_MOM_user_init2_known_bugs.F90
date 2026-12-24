! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the tests of the initialization of the idealized configurations in src/user that check the correct
!! behavior where the code has the known bugs #51 (Phillips_initialize_velocity never adds the jet with more than
!! two layers) and #436 (the Phillips jet with REENTRANT_Y is not in geostrophic balance
!! and has the units of an interface slope).  These tests fail on purpose until the bugs are fixed.
program test_MOM_user_init2_known_bugs

use MOM_user_init2_tests, only : collect_known_bug_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'WESTLON = -200.0', 'SOUTHLAT = -150.0'])
call run_unit_test_driver(collect_known_bug_tests, "test_MOM_user_init2_known_bugs")
call test_infra_end()

end program test_MOM_user_init2_known_bugs
