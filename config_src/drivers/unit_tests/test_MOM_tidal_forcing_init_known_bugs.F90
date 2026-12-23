! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the tidal forcing unit tests that check the correct behavior where the code has the known bug
!! #334 (tidal_forcing_end does not deallocate the nodal factors tide_fn and tide_un).  These tests fail
!! on purpose until the bug is fixed.
program test_MOM_tidal_forcing_init_known_bugs

use MOM_tidal_forcing_init_tests, only : collect_known_bug_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_known_bug_tests, "test_MOM_tidal_forcing_init_known_bugs")
call test_infra_end()

end program test_MOM_tidal_forcing_init_known_bugs
