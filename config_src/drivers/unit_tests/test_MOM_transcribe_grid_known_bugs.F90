! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the correct behavior of the copies between the dynamic horizontal grid and the ocean
!! grid, where the source has the known bugs #370 (the porous barrier heights are shifted by the
!! reference height with the wrong sign) and #371 (copies between grids with halos of different
!! widths take their values from points two cells away).  These tests fail on purpose until the bugs are fixed.
program test_MOM_transcribe_grid_known_bugs

use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver
use MOM_transcribe_grid_tests, only : collect_known_bug_tests

implicit none

call test_infra_init()
call run_unit_test_driver(collect_known_bug_tests, "test_MOM_transcribe_grid_known_bugs")
call test_infra_end()

end program test_MOM_transcribe_grid_known_bugs
