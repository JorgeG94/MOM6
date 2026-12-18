! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the reference solutions of the equation discovery options of the energetic PBL
!! parameterization, with dimensional rescaling of the grid, which fails until #90 is fixed.
program test_MOM_energetic_PBL_eqdisc_rescaled

use MOM_energetic_PBL_driver_tests, only : collect_eqdisc_ref_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=12) :: 'F_0 = 1.0e-4'], rescaled=.true.)
call run_unit_test_driver(collect_eqdisc_ref_tests, "test_MOM_energetic_PBL_eqdisc_rescaled")
call test_infra_end()

end program test_MOM_energetic_PBL_eqdisc_rescaled
