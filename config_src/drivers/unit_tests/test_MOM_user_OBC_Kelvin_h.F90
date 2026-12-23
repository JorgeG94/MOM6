! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the thicknesses that the baroclinic Kelvin wave gives to the thickness
!! reservoirs, on an 8 x 6 grid with the fully non-Boussinesq equations.  This test checks the intended results and is
!! expected to fail until the known bug #377 is fixed.
program test_MOM_user_OBC_Kelvin_h

use MOM_user_OBC_tests, only : collect_Kelvin_h_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 8', 'NJGLOBAL = 6', 'NIHALO = 4', 'NJHALO = 4', &
                          'LENLON = 800.0', 'LENLAT = 600.0', 'F_0 = 1.0e-4', 'BETA = 0.0', &
                          'BOUSSINESQ = False', 'SEMI_BOUSSINESQ = False'])
call run_unit_test_driver(collect_Kelvin_h_tests, "test_MOM_user_OBC_Kelvin_h")
call test_infra_end()

end program test_MOM_user_OBC_Kelvin_h
