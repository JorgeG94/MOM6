! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the effective diffusivity diagnostic of the diffusive entrainment in isopycnal mode
!! when the iterations are cut short, which fails until #241 is fixed.
program test_MOM_entrain_diffusive_diags_kdeff

use MOM_entrain_diffusive_diags_tests, only : collect_kdeff_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:Kd_effective'])
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'COORD_CONFIG = "layer_ref"'])
call run_unit_test_driver(collect_kdeff_tests, "test_MOM_entrain_diffusive_diags_kdeff")
call test_infra_end()

end program test_MOM_entrain_diffusive_diags_kdeff
