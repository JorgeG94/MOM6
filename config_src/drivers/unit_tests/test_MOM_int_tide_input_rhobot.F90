! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the test of the near-bottom density of the internal tide input in semi-Boussinesq mode, which fails on
!! purpose until issue #256 is fixed: itide%Rho_bot is left at zero.
program test_MOM_int_tide_input_rhobot

use MOM_int_tide_input_tests, only : collect_tests => collect_rhobot_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=40) :: 'BOUSSINESQ = False', 'SEMI_BOUSSINESQ = True'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_int_tide_input_rhobot")
call test_infra_end()

end program test_MOM_int_tide_input_rhobot
