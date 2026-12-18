! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the squares of the surface temperature and salinity of the MOM_diagnostics module
!! for a non-Boussinesq model with the TEOS10 equation of state, on a beta-plane with 100 km cells, with
!! dimensional rescaling.  This test fails until the bug that it shows is fixed, so it has a driver of its own,
!! apart from the other tests.
program test_MOM_diagnostics_teos_sq_rescaled

use MOM_diagnostics_diags_tests, only : collect_tests => collect_teos_sq_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: &
    'ocean_model:SST', 'ocean_model:conSST', 'ocean_model:SSS', 'ocean_model:absSSS', 'ocean_model:SST_sq', &
    'ocean_model:SSS_sq'])
call test_infra_init()
call set_test_grid_params([character(len=23) :: 'F_0 = 1.0e-4', 'BETA = 1.0e-11', 'BOUSSINESQ = False', &
                           'SEMI_BOUSSINESQ = False'], rescaled=.true.)
call run_unit_test_driver(collect_tests, "test_MOM_diagnostics_teos_sq_rescaled")
call test_infra_end()

end program test_MOM_diagnostics_teos_sq_rescaled
