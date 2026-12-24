! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the test of the displacement of the water column under an ice shelf with the standard rescaling of
!! every dimension, as in test_MOM_state_initialization_rescaled.  It fails on purpose until #317 is fixed: the
!! iteration of calc_sfc_displacement mixes [R Z] and [Z], so the displaced layer is 8e-7 of its thickness off.
program test_MOM_state_init_shelf_rescaled

use MOM_state_initialization_tests, only : collect_shelf_rescale_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params(rescaled=.true.)
call run_unit_test_driver(collect_shelf_rescale_tests, "test_MOM_state_init_shelf_rescaled")
call test_infra_end()

end program test_MOM_state_init_shelf_rescaled
