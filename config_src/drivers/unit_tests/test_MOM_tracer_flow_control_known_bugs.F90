! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the ideal age tracers that check the correct behavior with the real depth of the
!! boundary layer, where the source has the known bugs #350 (the vintage and the dated age age
!! like the ideal age) and #351 (a boundary layer that reaches the bottom leaves out the bottom
!! layer).  These tests fail on purpose until the bugs are fixed.  The grid is that of test_MOM_tracer_flow_control.
program test_MOM_tracer_flow_control_known_bugs

use MOM_tracer_flow_control_tests, only : collect_known_bug_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'SOUTHLAT = -150.0'])
call run_unit_test_driver(collect_known_bug_tests, "test_MOM_tracer_flow_control_known_bugs")
call test_infra_end()

end program test_MOM_tracer_flow_control_known_bugs
