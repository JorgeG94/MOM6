! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test that reads back the stratification below a mixed layer found from a reference
!! depth, which fails until #230 is fixed.
program test_MOM_diagnose_MLD_diags_n2ref

use MOM_diagnose_MLD_diags_tests, only : collect_n2ref_tests, n2ref_diagnostics
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics(n2ref_diagnostics())
call test_infra_init()
call run_unit_test_driver(collect_n2ref_tests, "test_MOM_diagnose_MLD_diags_n2ref")
call test_infra_end()

end program test_MOM_diagnose_MLD_diags_n2ref
