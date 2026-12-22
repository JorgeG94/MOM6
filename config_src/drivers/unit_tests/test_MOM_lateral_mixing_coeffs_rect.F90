! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the variable mixing coefficients on a 6 x 6 beta-plane grid of 100 km by 50 km cells
!! with 3 halo points, on which the factors of the Leith viscosity at u and v points differ.
program test_MOM_lateral_mixing_coeffs_rect

use MOM_lateral_mixing_coeffs_tests, only : collect_rect_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 6', 'NJGLOBAL = 6', 'NIHALO = 3', 'NJHALO = 3', &
                          'LENLON = 600.0', 'LENLAT = 300.0', 'F_0 = 1.0e-4', 'BETA = 1.0e-11'])
call run_unit_test_driver(collect_rect_tests, "test_MOM_lateral_mixing_coeffs_rect")
call test_infra_end()

end program test_MOM_lateral_mixing_coeffs_rect
