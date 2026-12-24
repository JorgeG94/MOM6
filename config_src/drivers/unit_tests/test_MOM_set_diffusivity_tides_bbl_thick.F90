! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the test of the posted bottom boundary layer thickness of the low-mode internal tide mixing, with
!! dimensional rescaling.  It fails on purpose until #303 is fixed, as bbl_thick is posted with the
!! conversion of a height, while the thickness is in [H].
program test_MOM_set_diffusivity_tides_bbl_thick

use MOM_set_diffusivity_tides_tests, only : collect_bbl_thick_bug_tests, n_max_cases
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=12) :: 'F_0 = 1.0e-4'], rescaled=.true.)
call set_test_diagnostics([character(len=60) :: 'ocean_model:kbbl', 'ocean_model:bbl_thick'])
call test_infra_init()
n_max_cases = 1
call run_unit_test_driver(collect_bbl_thick_bug_tests, "test_MOM_set_diffusivity_tides_bbl_thick")
call test_infra_end()

end program test_MOM_set_diffusivity_tides_bbl_thick
