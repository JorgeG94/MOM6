! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test that reads back the diffusivity and coupling coefficient diagnostics of
!! MOM_diapyc_energy_req, with dimensional rescaling of the grid, in which H and Z have different scales, so that
!! a diagnostic with the conversion factor of the wrong units is written with the wrong values.  The test of the
!! diffusivity fails until the conversion of EnReqTest_Kd is corrected (#235).
program test_MOM_diapyc_energy_req_kd_units

use MOM_diapyc_energy_req_deep_tests, only : collect_tests => collect_kd_units_tests, kd_units_diagnostics
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=12) :: 'NK = 8', 'F_0 = 1.0e-4'], rescaled=.true.)
call set_test_diagnostics(kd_units_diagnostics())
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_diapyc_energy_req_kd_units")
call test_infra_end()

end program test_MOM_diapyc_energy_req_kd_units
