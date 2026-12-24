! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the limit on the implicit diffusive coupling Kd dt / dz in MOM_diapyc_energy_req,
!! with dimensional rescaling of the grid, in which H and Z have different scales.  The limit compares a thickness
!! in [H ~> m or kg m-2] with a vertical distance in [Z ~> m], so the test fails until the limit is expressed in
!! consistent units (#83).
program test_MOM_diapyc_energy_req_kddt_cap_rescaled

use MOM_diapyc_energy_req_tests, only : collect_tests => collect_kddt_cap_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4'], rescaled=.true.)
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_diapyc_energy_req_kddt_cap_rescaled")
call test_infra_end()

end program test_MOM_diapyc_energy_req_kddt_cap_rescaled
