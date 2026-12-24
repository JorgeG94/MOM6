! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the test of the reflection of the internal tides in ridge cells, which fails on purpose until issue
!! #257 is fixed: the ridge branch of reflect is never taken, so a ridge acts as a coast.
program test_MOM_internal_tides_ridge

use MOM_internal_tides_tests, only : collect_tests => collect_ridge_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 8', 'NJGLOBAL = 8', 'NIHALO = 4', 'NJHALO = 4', &
                          'LENLON = 800.0', 'LENLAT = 800.0'])
call run_unit_test_driver(collect_tests, "test_MOM_internal_tides_ridge")
call test_infra_end()

end program test_MOM_internal_tides_ridge
