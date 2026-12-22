! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the test of the displacement of the water column under an ice shelf with only the density rescaled
!! (R_RESCALE_POWER = 11, as in test.dim.r).  It fails on purpose until #317 is fixed: the
!! iteration of calc_sfc_displacement mixes [R Z] and [Z], so its result depends on the density scaling.
program test_MOM_state_init_shelf_rscale

use MOM_state_initialization_tests, only : collect_shelf_rescale_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=20) :: 'R_RESCALE_POWER = 11'])
call run_unit_test_driver(collect_shelf_rescale_tests, "test_MOM_state_init_shelf_rscale")
call test_infra_end()

end program test_MOM_state_init_shelf_rscale
