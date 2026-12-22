! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Runs the test that a run of the streaming filters that is restarted halfway matches a run without a restart.
!! This driver fails on purpose until #320 is fixed: the time of the last step of the filters is
!! not in the restart file, so the first call after a restart skips a step.
program test_MOM_streaming_filter_restart

use MOM_streaming_filter_init_tests, only : collect_tests => collect_restart_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_streaming_filter_restart")
call test_infra_end()

end program test_MOM_streaming_filter_restart
