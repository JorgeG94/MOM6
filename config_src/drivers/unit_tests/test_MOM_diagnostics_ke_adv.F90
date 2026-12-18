! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the advection term of the kinetic energy budget of the MOM_diagnostics module with
!! flow through the closed faces, on a beta-plane with 100 km cells.
program test_MOM_diagnostics_ke_adv

use MOM_diagnostics_diags_tests, only : collect_tests => collect_ke_adv_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:KE_adv'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4', 'BETA = 1.0e-11'])
call run_unit_test_driver(collect_tests, "test_MOM_diagnostics_ke_adv")
call test_infra_end()

end program test_MOM_diagnostics_ke_adv
