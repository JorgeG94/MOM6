! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the tests of known bugs of the baroclinic wave speed calculations.  This fails on purpose until these
!! are fixed: the structure of mode 2 of wave_speeds in a symmetric column (#426), and the modes that
!! wave_speeds misses when two of them are in the same interval of its search (#427).
program test_MOM_wave_speed_init_bugs

use MOM_wave_speed_init_tests, only : collect_bug_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_bug_tests, "test_MOM_wave_speed_init_bugs")
call test_infra_end()

end program test_MOM_wave_speed_init_bugs
