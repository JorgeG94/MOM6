! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test that reads back the energy requirements that the test driver of MOM_diapyc_energy_req
!! posts, with a diffusivity that is given and with its test profile, with dimensional rescaling of the grid.  The
!! diffusivity diagnostic is not requested, as it is written in the wrong units in a rescaled run (#235).
program test_MOM_diapyc_energy_req_driver_diags_rescaled

use MOM_diapyc_energy_req_tests, only : collect_tests => collect_driver_tests, driver_diagnostics
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4'], rescaled=.true.)
call set_test_diagnostics(driver_diagnostics(with_Kd=.false.))
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_diapyc_energy_req_driver_diags_rescaled")
call test_infra_end()

end program test_MOM_diapyc_energy_req_driver_diags_rescaled
