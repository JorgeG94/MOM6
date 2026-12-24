! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the GL90 and thickness arrays that the diagnostics module allocates for the
!! requested diagnostics and should release when it is shut down, on a beta-plane with 100 km cells.  The test
!! fails today (#234), so it has a driver of its own.  It requests every diagnostic that makes the
!! module allocate an array.
program test_MOM_diagnostics_end_leak

use MOM_diagnostics_tests, only : collect_tests => collect_end_leak_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: &
    'ocean_model:KE_adv', 'ocean_model:KE_visc', 'ocean_model:KE_visc_gl90', 'ocean_model:KE_stress', &
    'ocean_model:KE_dia', 'ocean_model:PE_to_KE_btbc', 'ocean_model:KE_BTPF', 'ocean_model:KE_Coradv_btbc', &
    'ocean_model:KE_BTCF', 'ocean_model:KE_BTWD', 'ocean_model:KE_SAL', 'ocean_model:KE_tides', &
    'ocean_model:h_du_dt', 'ocean_model:h_dv_dt', 'ocean_model:hf_dudt_2d', 'ocean_model:hf_dvdt_2d', &
    'ocean_model:uhGM_rho', 'ocean_model:vhGM_rho'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4', 'BETA = 1.0e-11'])
call run_unit_test_driver(collect_tests, "test_MOM_diagnostics_end_leak")
call test_infra_end()

end program test_MOM_diagnostics_end_leak
