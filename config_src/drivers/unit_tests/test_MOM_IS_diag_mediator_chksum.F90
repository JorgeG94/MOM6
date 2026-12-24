! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the test of the diagnostics mediator of the ice shelf with the diagnostics written as checksums.
program test_MOM_IS_diag_mediator_chksum

use MOM_IS_diag_mediator_tests, only : collect_chksum_tests
use MOM_ice_shelf_test_utils, only : write_shelf_input_nml
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call write_shelf_input_nml()
! Only the aliases are requested: in checksum mode the fields themselves are not registered with the diagnostics
! manager, and the test checks which of the aliases are.
call set_test_diagnostics(([character(len=40) :: 'ice_shelf_model:isdc_B_cmor', 'ice_shelf_model:isdc_alias_cmor', &
    'ice_shelf_model:isdc_scalar_c', 'ice_shelf_model:isdc_static_c']))
call test_infra_init()
call run_unit_test_driver(collect_chksum_tests, "test_MOM_IS_diag_mediator_chksum")
call test_infra_end()

end program test_MOM_IS_diag_mediator_chksum
