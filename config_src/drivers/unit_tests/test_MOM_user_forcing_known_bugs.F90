! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the surface forcing in src/user that check the correct behavior where the code has
!! known bugs: the NaN wind near the eye of a hurricane without rotation (#386), the continuous drag
!! coefficient of the hurricane at intermediate speeds (#57) and the period of the sea level pressure of the dumbbell
!! (#60).  These tests fail on purpose until the bugs are fixed.
program test_MOM_user_forcing_known_bugs

use MOM_user_forcing_tests, only : collect_known_bug_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'WESTLON = -200.0', 'SOUTHLAT = -150.0'])
call run_unit_test_driver(collect_known_bug_tests, "test_MOM_user_forcing_known_bugs")
call test_infra_end()

end program test_MOM_user_forcing_known_bugs
