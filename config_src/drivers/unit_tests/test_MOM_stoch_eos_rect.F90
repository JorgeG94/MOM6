! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the stochastic equation of state, on a 6 x 3 grid of cells that are twice as long in
!! x as in y, with walls on every side, so that swapped metrics or a land mask that is not applied change the answers.
program test_MOM_stoch_eos_rect

use MOM_stoch_eos_tests, only : collect_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 6', 'LENLON = 1200.0', 'REENTRANT_X = False'])
call run_unit_test_driver(collect_tests, "test_MOM_stoch_eos_rect")
call test_infra_end()

end program test_MOM_stoch_eos_rect
