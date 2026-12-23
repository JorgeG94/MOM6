! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the cyclic controlled forcing that check the correct behavior where the code has the
!! known bugs #382 (CTRL_FORCE_LAMDA_CYC_PREC is not used), #383 (the updates of
!! the corrections for steps that cross or start on the boundary of a bin, and the first update after a cold start)
!! and #55 (the restart field avg_SSS is registered with the wrong array).  These tests fail on purpose until the
!! bugs are fixed.
program test_MOM_user_ctrl_known_bugs

use MOM_user_ctrl_tests, only : collect_known_bug_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'WESTLON = -200.0', 'SOUTHLAT = -150.0'])
call run_unit_test_driver(collect_known_bug_tests, "test_MOM_user_ctrl_known_bugs")
call test_infra_end()

end program test_MOM_user_ctrl_known_bugs
