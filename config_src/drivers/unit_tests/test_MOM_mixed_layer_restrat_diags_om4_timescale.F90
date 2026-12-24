! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the restratification timescale diagnostics of the Fox-Kemper scheme with only the
!! first application.  This fails until #273 is fixed, as the timescales that are posted are those
!! of the second application, which are zero.
program test_MOM_mixed_layer_restrat_diags_om4_timescale

use MOM_mixed_layer_restrat_diags_tests, only : collect_om4_timescale_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:MLu_restrat_time', 'ocean_model:MLv_restrat_time'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4', 'BETA = 1.0e-11'])
call run_unit_test_driver(collect_om4_timescale_tests, "test_MOM_mixed_layer_restrat_diags_om4_timescale")
call test_infra_end()

end program test_MOM_mixed_layer_restrat_diags_om4_timescale
