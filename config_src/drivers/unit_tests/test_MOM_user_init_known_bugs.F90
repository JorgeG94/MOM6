! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the dumbbell, seamount and sloshing initialization that check the intended behavior
!! where the code has the known bugs #397 (the columns in density coordinates are shorter than the
!! depth), #399 (the seamount profiles are NaN in vanished layers) and #401
!! (the sloshing displacement is placed relative to axes that start at zero, similar to #392).  These tests fail on
!! purpose until the bugs are fixed.
program test_MOM_user_init_known_bugs

use MOM_user_init_tests, only : collect_known_bug_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'WESTLON = -200.0', 'SOUTHLAT = -150.0'])
call run_unit_test_driver(collect_known_bug_tests, "test_MOM_user_init_known_bugs")
call test_infra_end()

end program test_MOM_user_init_known_bugs
