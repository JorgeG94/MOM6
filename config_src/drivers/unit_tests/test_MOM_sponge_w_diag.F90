! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostic of the diapycnal motion in the sponge columns of the layered mode in
!! MOM_sponge.  It fails on purpose: the diagnostic is 0 in every sponge that is not a zonal-mean one
!! (#315).
program test_MOM_sponge_w_diag

use MOM_sponge_tests, only : collect_tests => collect_w_diag_tests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:w_sponge'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_sponge_w_diag")
call test_infra_end()

end program test_MOM_sponge_w_diag
