! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the diagnosis of the work done by diapycnal diffusivities.
!! Every diagnostic that KdWork_init can register is requested, so that a registration without an equation of
!! state would be seen.
program test_MOM_diagnose_KdWork

use MOM_diagnose_KdWork_tests, only : collect_tests, requested_diagnostics
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics(requested_diagnostics())
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_diagnose_KdWork")
call test_infra_end()

end program test_MOM_diagnose_KdWork
