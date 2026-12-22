! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the net penetrating shortwave flux from sumSWoverBands below a layer of zero
!! thickness.  This test fails on purpose until #291 is fixed.
program test_MOM_opacity_init_zero_thickness

use MOM_opacity_init_tests, only : collect_zero_thickness_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_zero_thickness_tests, "test_MOM_opacity_init_zero_thickness")
call test_infra_end()

end program test_MOM_opacity_init_zero_thickness
