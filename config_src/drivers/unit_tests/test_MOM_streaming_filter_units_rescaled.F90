! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Runs the test that the restart file holds the state of the streaming filters of a velocity in m s-1, with
!! dimensional rescaling.  This driver fails on purpose until #321 is fixed: the state is
!! written in the internal units of the model.
program test_MOM_streaming_filter_units_rescaled

use MOM_streaming_filter_init_tests, only : collect_tests => collect_units_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params(rescaled=.true.)
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_streaming_filter_units_rescaled")
call test_infra_end()

end program test_MOM_streaming_filter_units_rescaled
