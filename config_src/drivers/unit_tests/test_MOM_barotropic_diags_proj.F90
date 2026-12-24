! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the high frequency diagnostics of the barotropic solver with BT_PROJECT_VELOCITY.
program test_MOM_barotropic_diags_proj

use MOM_barotropic_diags_tests, only : collect_tests => collect_proj_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:eta_hifreq', 'ocean_model:eta_pred_hifreq', &
    'ocean_model:etaPF_hifreq', 'ocean_model:ubt_hifreq', 'ocean_model:uhbt_hifreq', 'ocean_model:eta_bt', &
    'ocean_model:ubtav'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 8', 'NJGLOBAL = 6', 'NIHALO = 4', 'NJHALO = 4', &
                          'LENLON = 800.0', 'LENLAT = 600.0'])
call run_unit_test_driver(collect_tests, "test_MOM_barotropic_diags_proj")
call test_infra_end()

end program test_MOM_barotropic_diags_proj
