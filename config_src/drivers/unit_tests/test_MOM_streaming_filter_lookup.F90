! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the lookup of the frequencies of the streaming filters, without dimensional
!! rescaling.  With rescaling the test fails because of issue #82 (see test_MOM_streaming_filter_lookup_rescaled).
program test_MOM_streaming_filter_lookup

use MOM_streaming_filter_init_tests, only : collect_tests => collect_lookup_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_streaming_filter_lookup")
call test_infra_end()

end program test_MOM_streaming_filter_lookup
