! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of a channel list on a regional spherical grid, whose longitudes are shifted by the
!! length of the domain instead of 360 degrees, so that the test fails until #308 is fixed.
program test_MOM_shared_initialization_lon360

use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_shared_initialization_tests, only : collect_lon360_tests
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_lon360_tests, "test_MOM_shared_initialization_lon360")
call test_infra_end()

end program test_MOM_shared_initialization_lon360
