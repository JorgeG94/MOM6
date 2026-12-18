! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the forcing types without temperature, with dimensional
!! rescaling.  register_forcing_type_diags then registers buoy and returns before it registers the mass, heat and
!! wave diagnostics, so FMS warns that the last five diagnostics requested here are not registered.
program test_MOM_forcing_type_diags_notemp

use MOM_forcing_type_diags_tests, only : collect_notemp_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:buoy', 'ocean_model:ustar', 'ocean_model:tau_mag', &
                           'ocean_model:p_surf', 'ocean_model:TKE_tidal', 'ocean_model:PRCmE', 'ocean_model:SW', &
                           'ocean_model:net_heat_surface', 'ocean_model:total_evap', 'ocean_model:lamult'])
call test_infra_init()
call set_test_grid_params(rescaled=.true.)
call run_unit_test_driver(collect_notemp_tests, "test_MOM_forcing_type_diags_notemp")
call test_infra_end()

end program test_MOM_forcing_type_diags_notemp
