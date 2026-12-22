! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the porous barriers, with every dimension rescaled.
program test_MOM_porous_barriers_diags_rescaled

use MOM_porous_barriers_tests, only : collect_diag_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:por_layer_widthU', 'ocean_model:por_layer_widthV', &
                           'ocean_model:por_face_areaU', 'ocean_model:por_face_areaV'])
call test_infra_init()
call set_test_grid_params(rescaled=.true.)
call run_unit_test_driver(collect_diag_tests, "test_MOM_porous_barriers_diags_rescaled")
call test_infra_end()

end program test_MOM_porous_barriers_diags_rescaled
