! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the buoyancy flux of the geothermal heating in place over a halo.  This fails until
!! #264 is fixed, as geothermal_in_place then gives the halo columns a zero buoyancy flux.
program test_MOM_geothermal_halo_bflx

use MOM_geothermal_tests, only : collect_halo_bflx_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_halo_bflx_tests, "test_MOM_geothermal_halo_bflx")
call test_infra_end()

end program test_MOM_geothermal_halo_bflx
