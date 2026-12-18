! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the matching techniques of the CVMix KPP wrapper, which are in a program of their
!! own, as KPP_init keeps some settings of the matching technique from an earlier call (bug #133).
program test_MOM_CVMix_KPP_match

use MOM_CVMix_KPP_tests, only : collect_match_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'F_0 = 1.5e-3'])
call run_unit_test_driver(collect_match_tests, "test_MOM_CVMix_KPP_match")
call test_infra_end()

end program test_MOM_CVMix_KPP_match
