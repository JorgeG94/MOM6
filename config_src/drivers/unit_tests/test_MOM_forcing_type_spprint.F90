! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the labels of the debugging print of the fluxes at a point.  This fails until
!! #247 is fixed, as forcing_SinglePointPrint prints heat_content_cond under the label
!! heat_content_massout.
program test_MOM_forcing_type_spprint

use MOM_forcing_type_tests, only : collect_spprint_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_spprint_tests, "test_MOM_forcing_type_spprint")
call test_infra_end()

end program test_MOM_forcing_type_spprint
