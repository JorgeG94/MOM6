! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the correct behavior of the advection test tracers, where the source has the known
!! bugs #362 (ADVECTION_TEST_TRACER_IC_FILE is read and logged but never used) and #363
!! (the units of the stocks lack the " kg" of the mass).  These tests fail on purpose until the bugs are fixed.
!! The grid is that of test_MOM_tracer_packages.
program test_MOM_tracer_packages_known_bugs

use MOM_tracer_packages_tests, only : collect_known_bug_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'SOUTHLAT = -150.0'])
call run_unit_test_driver(collect_known_bug_tests, "test_MOM_tracer_packages_known_bugs")
call test_infra_end()

end program test_MOM_tracer_packages_known_bugs
