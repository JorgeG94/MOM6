! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the non-Boussinesq baroclinic sea level against its closed form, which fails on purpose
!! because of #138: baroclinic_sealev_nonBous counts the anomaly of each layer once more than it should.
program test_MOM_interface_heights_sealev

use MOM_interface_heights_tests, only : collect_sealev_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'BOUSSINESQ = False', 'SEMI_BOUSSINESQ = False'])
call run_unit_test_driver(collect_sealev_tests, "test_MOM_interface_heights_sealev")
call test_infra_end()

end program test_MOM_interface_heights_sealev
