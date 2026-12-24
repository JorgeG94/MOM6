! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of direct calls to MOM_initialize_topography for the seamount and dumbbell
!! topographies, which use the maximum depth of the grid instead of their max_depth argument, so that the test
!! fails until #242 is fixed.
program test_MOM_fixed_initialization_maxdepth

use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_fixed_initialization_tests, only : collect_maxdepth_tests
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_maxdepth_tests, "test_MOM_fixed_initialization_maxdepth")
call test_infra_end()

end program test_MOM_fixed_initialization_maxdepth
