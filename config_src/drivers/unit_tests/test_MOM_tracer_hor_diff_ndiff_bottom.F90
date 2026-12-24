! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the coefficient of the last layer in the neutral diffusion with a vertical structure
!! of the diffusivity.  It fails on purpose until #354 is fixed: neutral_surface_flux gives the
!! bottom of the column the coefficient of the interface above the last layer.
program test_MOM_tracer_hor_diff_ndiff_bottom

use MOM_tracer_hor_diff_tests, only : collect_ndiff_bottom_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 8', 'NJGLOBAL = 6', 'NIHALO = 4', 'NJHALO = 4', &
                          'LENLON = 800.0', 'LENLAT = 600.0'])
call run_unit_test_driver(collect_ndiff_bottom_tests, "test_MOM_tracer_hor_diff_ndiff_bottom")
call test_infra_end()

end program test_MOM_tracer_hor_diff_ndiff_bottom
