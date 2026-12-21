! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the positions of the boundary conditions of the ice shelf channel.  This fails until
!! #111 is fixed, as initialize_ice_shelf_boundary_channel then puts the inflow and the south no-flow condition one
!! cell inside the domain and the calving front one node west of the east edge.
program test_MOM_ice_shelf_initialize_channel_bdry

use MOM_ice_shelf_initialize_tests, only : collect_channel_bdry_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_channel_bdry_tests, "test_MOM_ice_shelf_initialize_channel_bdry")
call test_infra_end()

end program test_MOM_ice_shelf_initialize_channel_bdry
