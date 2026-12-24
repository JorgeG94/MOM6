! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the heat content of runoff and calving when the heat content of the mass fluxes is
!! provided by the coupler and USE_RIVER_HEAT_CONTENT or USE_CALVING_HEAT_CONTENT is used.  This fails until
!! #246 is fixed, as extractFluxes1d then counts the heat content of runoff and calving twice.
program test_MOM_forcing_type_runoff_enthalpy

use MOM_forcing_type_tests, only : collect_runoff_enthalpy_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_runoff_enthalpy_tests, "test_MOM_forcing_type_runoff_enthalpy")
call test_infra_end()

end program test_MOM_forcing_type_runoff_enthalpy
