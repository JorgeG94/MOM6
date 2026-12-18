! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the axis units of a dynamic grid that is rotated through an even number of quarter
!! turns, which fails until the bug #237 is fixed
program test_MOM_dyn_horgrid_axis_units

use MOM_dyn_horgrid_more_tests, only : collect_axis_units_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_axis_units_tests, "test_MOM_dyn_horgrid_axis_units")
call test_infra_end()

end program test_MOM_dyn_horgrid_axis_units
