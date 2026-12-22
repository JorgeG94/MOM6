! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> The test of the bottom drag mixing that is added to the other diffusivities in layers that the energy fills.
!! It fails until #301 is fixed.
program test_MOM_set_diffusivity_bbl_add

use MOM_set_diffusivity_tests, only : collect_bbl_add_bug_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4'])
call test_infra_init()
call run_unit_test_driver(collect_bbl_add_bug_tests, "test_MOM_set_diffusivity_bbl_add")
call test_infra_end()

end program test_MOM_set_diffusivity_bbl_add
