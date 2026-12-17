! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test that reads back the energy requirements of the four orderings of the mixing in
!! MOM_diapyc_energy_req for a column of eight layers, with dimensional rescaling of the grid.
program test_MOM_diapyc_energy_req_deep_diags_rescaled

use MOM_diapyc_energy_req_deep_tests, only : collect_tests => collect_ordering_tests, ordering_diagnostics
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=12) :: 'NK = 8', 'F_0 = 1.0e-4'], rescaled=.true.)
call set_test_diagnostics(ordering_diagnostics())
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_diapyc_energy_req_deep_diags_rescaled")
call test_infra_end()

end program test_MOM_diapyc_energy_req_deep_diags_rescaled
