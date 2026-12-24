! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the tests of the freezing point settings of EOS_init, which read parameter files through the
!! test fixture.  The standard dimensional rescaling is used, so that these tests also check that EOS_init
!! passes the unit scaling on to calculate_TFreeze.
program test_MOM_TFreeze_init

use MOM_TFreeze_tests, only : collect_init_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params(rescaled=.true.)
call run_unit_test_driver(collect_init_tests, "test_MOM_TFreeze_init")
call test_infra_end()

end program test_MOM_TFreeze_init
