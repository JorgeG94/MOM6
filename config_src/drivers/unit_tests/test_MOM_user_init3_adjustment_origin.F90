! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the position of the adjustment front on axes that do not start at zero.  This test
!! checks the intended results and is expected to fail until the known bug #392 is fixed.
program test_MOM_user_init3_adjustment_origin

use MOM_user_init3_tests, only : collect_adjustment_origin_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'WESTLON = -200.0', 'SOUTHLAT = -150.0'])
call run_unit_test_driver(collect_adjustment_origin_tests, "test_MOM_user_init3_adjustment_origin")
call test_infra_end()

end program test_MOM_user_init3_adjustment_origin
