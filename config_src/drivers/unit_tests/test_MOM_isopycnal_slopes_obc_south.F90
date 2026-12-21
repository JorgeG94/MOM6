! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the stratification at a southern open boundary face, which fails on purpose because of
!! #262: calc_isoneutral_slopes takes it from the column outside the domain.
program test_MOM_isopycnal_slopes_obc_south

use MOM_isopycnal_slopes_tests, only : collect_obc_south_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_obc_south_tests, "test_MOM_isopycnal_slopes_obc_south")
call test_infra_end()

end program test_MOM_isopycnal_slopes_obc_south
