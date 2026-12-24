! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Runs the test of the target thicknesses of the dumbbell ALE sponge.  This driver fails on purpose until issue #52
!! is fixed: dumbbell_initialize_sponges sets the bottom interface of its target to the positive depth of the column
!! instead of its negative, which collapses every target layer to MIN_THICKNESS.
program test_MOM_user_sponge_dumbbell_ale

use MOM_user_sponge_tests, only : collect_tests => collect_dumbbell_ale_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'WESTLON = -200.0', 'SOUTHLAT = -150.0'])
call run_unit_test_driver(collect_tests, "test_MOM_user_sponge_dumbbell_ale")
call test_infra_end()

end program test_MOM_user_sponge_dumbbell_ale
