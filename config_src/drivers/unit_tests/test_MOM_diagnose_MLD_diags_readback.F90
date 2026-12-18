! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test that reads back the posted diagnostics of the mixed layer depths.
program test_MOM_diagnose_MLD_diags_readback

use MOM_diagnose_MLD_diags_tests, only : collect_readback_tests, readback_diagnostics
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics(readback_diagnostics())
call test_infra_init()
call run_unit_test_driver(collect_readback_tests, "test_MOM_diagnose_MLD_diags_readback")
call test_infra_end()

end program test_MOM_diagnose_MLD_diags_readback
