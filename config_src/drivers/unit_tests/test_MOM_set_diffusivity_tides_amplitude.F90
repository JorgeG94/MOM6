! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the test of the amplitude of the tidal mixing by the low-mode internal tides in Boussinesq mode, which
!! fails on purpose until #107 is fixed, as the energy that is used is divided by GV%Rho0 once too often.
program test_MOM_set_diffusivity_tides_amplitude

use MOM_set_diffusivity_tides_tests, only : collect_amplitude_bug_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4'])
call test_infra_init()
call run_unit_test_driver(collect_amplitude_bug_tests, "test_MOM_set_diffusivity_tides_amplitude")
call test_infra_end()

end program test_MOM_set_diffusivity_tides_amplitude
