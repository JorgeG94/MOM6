! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the work done by diapycnal diffusivities, with only a few of the
!! diagnostics requested.  No layer, column or global integral of the total fluxes is requested, as without all of
!! them KdWork_Diagnostics adds sums that are not set, which stops a run with floating-point traps (#228).
program test_MOM_diagnose_KdWork_subset

use MOM_diagnose_KdWork_diags_tests, only : collect_subset_tests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: &
    'ocean_model:Bflx_dia_diff', 'ocean_model:Bflx_salt_dia_diff', 'ocean_model:Bflx_temp_dia_diff', &
    'ocean_model:Bflx_dia_diff_dz_BBL', 'ocean_model:Bflx_dia_diff_idz_KS', 'ocean_model:Bflx_dia_diff_idV_bkgnd', &
    'ocean_model:Bflx_dia_diff_idz_ddiff_heat', 'ocean_model:Bflx_dia_diff_idz_ddiff_salt', &
    'ocean_model:Bflx_dia_diff_itides', 'ocean_model:Bflx_dia_diff_dz_itides'])
call test_infra_init()
call run_unit_test_driver(collect_subset_tests, "test_MOM_diagnose_KdWork_subset")
call test_infra_end()

end program test_MOM_diagnose_KdWork_subset
