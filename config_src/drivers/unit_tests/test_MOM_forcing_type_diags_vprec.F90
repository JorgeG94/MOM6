! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the area mean of the virtual precipitation, which is requested as 'vprec_ga'.  This
!! fails until #243 is fixed, as the diagnostic is registered as 'vrec_ga'.  The area integral, total_vprec,
!! is also requested, so that the file is written while vprec_ga is not registered.
program test_MOM_forcing_type_diags_vprec

use MOM_forcing_type_diags_tests, only : collect_vprec_tests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:total_vprec', 'ocean_model:vprec_ga'])
call test_infra_init()
call run_unit_test_driver(collect_vprec_tests, "test_MOM_forcing_type_diags_vprec")
call test_infra_end()

end program test_MOM_forcing_type_diags_vprec
