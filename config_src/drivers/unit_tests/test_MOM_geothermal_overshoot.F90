! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the entraining geothermal heating partly in place of a layer that is denser than its
!! target density.  This fails until #263 is fixed, as geothermal_entraining then applies about 229.5
!! times the available heat.
program test_MOM_geothermal_overshoot

use MOM_geothermal_tests, only : collect_overshoot_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_overshoot_tests, "test_MOM_geothermal_overshoot")
call test_infra_end()

end program test_MOM_geothermal_overshoot
