! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the year of time-varying forcing, which fails until issue #25 is fixed
program test_MOM_dyn_horgrid_forcing_year

use MOM_dyn_horgrid_more_tests, only : collect_forcing_year_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_forcing_year_tests, "test_MOM_dyn_horgrid_forcing_year")
call test_infra_end()

end program test_MOM_dyn_horgrid_forcing_year
