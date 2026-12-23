! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the test of the record that MOM_initialize_tracer_from_Z reads from a file with several records, on a
!! spherical grid that covers 0 to 40 degrees east and 10 to 40 degrees north.  This test fails on purpose until
!! src_var_record is used (#358), and is kept apart so that the other tests of the suite stay green.
program test_MOM_tracer_initialization_from_Z_record

use MOM_tracer_initialization_from_Z_tests, only : collect_record_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'GRID_CONFIG = "spherical"', 'AXIS_UNITS = "degrees"', &
                          'SOUTHLAT = 10.0', 'LENLAT = 30.0', 'WESTLON = 0.0', 'LENLON = 40.0'])
call run_unit_test_driver(collect_record_tests, "test_MOM_tracer_initialization_from_Z_record")
call test_infra_end()

end program test_MOM_tracer_initialization_from_Z_record
