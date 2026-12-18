! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the TKE budget diagnostics of the bottom boundary layer of the energetic PBL
!! parameterization, which fails until #238 and #239 are fixed.
program test_MOM_energetic_PBL_diags_bbl

use MOM_energetic_PBL_diags_tests, only : collect_bbl_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:ePBL_BBL_TKE', 'ocean_model:ePBL_BBL_TKE_mixing', &
    'ocean_model:ePBL_BBL_TKE_decay'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4'])
call run_unit_test_driver(collect_bbl_tests, "test_MOM_energetic_PBL_diags_bbl")
call test_infra_end()

end program test_MOM_energetic_PBL_diags_bbl
