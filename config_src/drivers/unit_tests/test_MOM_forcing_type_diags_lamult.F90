! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the Langmuir enhancement factor in a copy of the fluxes that is allocated from them
!! and rotated.  This fails until #245 is fixed.
program test_MOM_forcing_type_diags_lamult

use MOM_forcing_type_diags_tests, only : collect_lamult_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_lamult_tests, "test_MOM_forcing_type_diags_lamult")
call test_infra_end()

end program test_MOM_forcing_type_diags_lamult
