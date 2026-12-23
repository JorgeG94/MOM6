! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the controlled forcing, which requests them, with dimensional
!! rescaling, so that the test checks the conversion factors with which they are registered.  FMS stops a program
!! that registers a requested diagnostic twice, so this driver has a single test.
program test_MOM_user_ctrl_diags

use MOM_user_ctrl_tests, only : collect_diag_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=40) :: 'ocean_model:Ctrl_heat', 'ocean_model:Ctrl_prec'])
call test_infra_init()
call set_test_grid_params([character(len=17) :: 'WESTLON = -200.0', 'SOUTHLAT = -150.0'], rescaled=.true.)
call run_unit_test_driver(collect_diag_tests, "test_MOM_user_ctrl_diags")
call test_infra_end()

end program test_MOM_user_ctrl_diags
