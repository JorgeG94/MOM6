! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test that reads back the squared mixed layer depth of a column that is mixed to the
!! bottom, which fails until #229 is fixed.
program test_MOM_diagnose_MLD_diags_bottom

use MOM_diagnose_MLD_diags_tests, only : collect_bottom_tests, bottom_diagnostics
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics(bottom_diagnostics())
call test_infra_init()
call run_unit_test_driver(collect_bottom_tests, "test_MOM_diagnose_MLD_diags_bottom")
call test_infra_end()

end program test_MOM_diagnose_MLD_diags_bottom
