! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the filter of the SKEB dissipation with STOCHASTICS_ANSWER_DATE >= 20250701, which is
!! compared with the area-weighted 3x3 mean that the older filter gives.  This fails on purpose until #95 is fixed, as
!! the newer filter weights the value in a cell with the area of its eastern neighbor and uses the value of the
!! south-western neighbor in place of the north-eastern one.
program test_MOM_stochastics_filter

use MOM_stochastics_tests, only : collect_filter_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_filter_tests, "test_MOM_stochastics_filter")
call test_infra_end()

end program test_MOM_stochastics_filter
