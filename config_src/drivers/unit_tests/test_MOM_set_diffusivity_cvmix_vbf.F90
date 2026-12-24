! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> The test of the double diffusivities from CVMix that are given to the buoyancy flux diagnostics.
!! It fails until #302 is fixed.
program test_MOM_set_diffusivity_cvmix_vbf

use MOM_set_diffusivity_tests, only : collect_cvmix_vbf_bug_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4'])
call test_infra_init()
call run_unit_test_driver(collect_cvmix_vbf_bug_tests, "test_MOM_set_diffusivity_cvmix_vbf")
call test_infra_end()

end program test_MOM_set_diffusivity_cvmix_vbf
