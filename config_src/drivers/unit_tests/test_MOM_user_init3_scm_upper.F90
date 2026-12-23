! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the upper layer temperature and salinity of the SCM CVMix configuration.  This test
!! checks the intended results and is expected to fail until the known bug #393 is fixed.
program test_MOM_user_init3_scm_upper

use MOM_user_init3_tests, only : collect_scm_upper_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'WESTLON = -200.0', 'SOUTHLAT = -150.0'])
call run_unit_test_driver(collect_scm_upper_tests, "test_MOM_user_init3_scm_upper")
call test_infra_end()

end program test_MOM_user_init3_scm_upper
