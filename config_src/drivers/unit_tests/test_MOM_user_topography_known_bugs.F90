! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the tests of the topography of the idealized configurations in src/user that check the correct behavior
!! where the code has the known bug #405 (the basin builder reads its shelf depths and ridge
!! heights in m and divides them by a maximum depth in [Z ~> m], so that its topography is wrong when depths are
!! rescaled).  The tests are run with the standard dimensional rescaling, with which they fail on purpose until the
!! bug is fixed; without rescaling they pass.
program test_MOM_user_topography_known_bugs

use MOM_user_topography_tests, only : collect_known_bug_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params(rescaled=.true.)
call run_unit_test_driver(collect_known_bug_tests, "test_MOM_user_topography_known_bugs")
call test_infra_end()

end program test_MOM_user_topography_known_bugs
