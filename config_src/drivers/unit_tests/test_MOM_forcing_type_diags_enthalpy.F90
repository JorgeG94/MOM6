! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the heat diagnostics of the forcing types when the coupler provides the heat content
!! of the water that leaves the ocean (enthalpy=.true. in forcing_diagnostics).
program test_MOM_forcing_type_diags_enthalpy

use MOM_forcing_type_diags_tests, only : collect_enthalpy_tests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:net_heat_surface', 'ocean_model:heat_content_surfwater', &
                           'ocean_model:total_net_heat_surface', 'ocean_model:total_heat_content_surfwater', &
                           'ocean_model:net_heat_surface_ga'])
call test_infra_init()
call run_unit_test_driver(collect_enthalpy_tests, "test_MOM_forcing_type_diags_enthalpy")
call test_infra_end()

end program test_MOM_forcing_type_diags_enthalpy
