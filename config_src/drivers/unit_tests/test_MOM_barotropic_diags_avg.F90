! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the barotropic solver that depend on whether averaging is enabled, with no
!! diagnostics requested, so that the solver can be initialized by more than one test.
program test_MOM_barotropic_diags_avg

use MOM_barotropic_diags_tests, only : collect_tests => collect_avg_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 8', 'NJGLOBAL = 6', 'NIHALO = 4', 'NJHALO = 4', &
                          'LENLON = 800.0', 'LENLAT = 600.0'])
call run_unit_test_driver(collect_tests, "test_MOM_barotropic_diags_avg")
call test_infra_end()

end program test_MOM_barotropic_diags_avg
