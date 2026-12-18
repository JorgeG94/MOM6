! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the option diagnostics of the energetic PBL parameterization for the answer dates,
!! with dimensional rescaling, which fails until #240 is fixed.
program test_MOM_energetic_PBL_diags_opt_rescaled

use MOM_energetic_PBL_diags_tests, only : collect_opt_scale_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:ePBL_opt_diff_Kd_ePBL', &
    'ocean_model:ePBL_opt_maxdiff_Kd_ePBL', 'ocean_model:ePBL_opt_diff_h_ML'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4'], rescaled=.true.)
call run_unit_test_driver(collect_opt_scale_tests, "test_MOM_energetic_PBL_diags_opt_rescaled")
call test_infra_end()

end program test_MOM_energetic_PBL_diags_opt_rescaled
