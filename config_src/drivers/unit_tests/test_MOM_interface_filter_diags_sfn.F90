! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the units of the streamfunction diagnostics of the interface height filter, which
!! fails on purpose because of #259: they are posted as volumes per time step, not per second.
program test_MOM_interface_filter_diags_sfn

use MOM_interface_filter_tests, only : collect_diag_sfn_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:Smooth_sfn_x', 'ocean_model:Smooth_sfn_y'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 6', 'NJGLOBAL = 8', 'NIHALO = 3', 'NJHALO = 3', &
                          'LENLON = 600.0', 'LENLAT = 1000.0', 'F_0 = 1.0e-4', 'BETA = 1.0e-11'])
call run_unit_test_driver(collect_diag_sfn_tests, "test_MOM_interface_filter_diags_sfn")
call test_infra_end()

end program test_MOM_interface_filter_diags_sfn
