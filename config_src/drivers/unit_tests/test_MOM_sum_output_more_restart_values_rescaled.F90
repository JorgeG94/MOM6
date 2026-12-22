! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the values that a restarted run appends to the netCDF file of the integrated
!! diagnostics of the MOM_sum_output module, with rescaled units, which fails until the bug #326
!! is fixed
program test_MOM_sum_output_more_restart_values_rescaled

use MOM_sum_output_more_tests, only : collect_restart_values_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params(rescaled=.true.)
call run_unit_test_driver(collect_restart_values_tests, "test_MOM_sum_output_more_restart_values_rescaled")
call test_infra_end()

end program test_MOM_sum_output_more_restart_values_rescaled
