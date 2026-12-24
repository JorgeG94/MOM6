! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the checksums in restart files, which fail until #296 and
!! #297 are fixed.
program test_MOM_restart_checksums

use MOM_restart_tests, only : collect_checksum_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_checksum_tests, "test_MOM_restart_checksums")
call test_infra_end()

end program test_MOM_restart_checksums
