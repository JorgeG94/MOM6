! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the variable mixing coefficients that check the correct behavior where the code has
!! known bugs (#74 and #75), on a 6 x 6 beta-plane grid with 3 halo points.  These tests fail on purpose until the
!! bugs are fixed.
program test_MOM_lateral_mixing_coeffs_known_bugs

use MOM_lateral_mixing_coeffs_tests, only : collect_known_bug_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 6', 'NJGLOBAL = 6', 'NIHALO = 3', 'NJHALO = 3', &
                          'LENLON = 600.0', 'LENLAT = 600.0', 'F_0 = 1.0e-4', 'BETA = 1.0e-11'])
call run_unit_test_driver(collect_known_bug_tests, "test_MOM_lateral_mixing_coeffs_known_bugs")
call test_infra_end()

end program test_MOM_lateral_mixing_coeffs_known_bugs
