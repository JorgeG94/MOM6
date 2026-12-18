! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the work done by diapycnal diffusivities, with every diagnostic
!! requested and dimensional rescaling, so that the unit conversions of the diagnostics are checked.
program test_MOM_diagnose_KdWork_diags_rescaled

use MOM_diagnose_KdWork_diags_tests, only : collect_tests, requested_diagnostics
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics(requested_diagnostics())
call test_infra_init()
call set_test_grid_params(rescaled=.true.)
call run_unit_test_driver(collect_tests, "test_MOM_diagnose_KdWork_diags_rescaled")
call test_infra_end()

end program test_MOM_diagnose_KdWork_diags_rescaled
