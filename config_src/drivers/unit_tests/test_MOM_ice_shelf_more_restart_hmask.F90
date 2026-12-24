! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the shelf mask of a static ice shelf that is restored from a restart file.  This fails
!! until #266 is fixed, as the mask is then zero everywhere after a restart, so that the melt no
!! longer thins a shelf whose movement is overridden.
program test_MOM_ice_shelf_more_restart_hmask

use MOM_ice_shelf_test_utils, only : write_shelf_input_nml
use MOM_ice_shelf_more_tests, only : collect_restart_hmask_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call write_shelf_input_nml()
call test_infra_init()
call run_unit_test_driver(collect_restart_hmask_tests, "test_MOM_ice_shelf_more_restart_hmask")
call test_infra_end()

end program test_MOM_ice_shelf_more_restart_hmask
