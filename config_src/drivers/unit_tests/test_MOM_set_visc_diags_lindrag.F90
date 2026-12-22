! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the test of the bottom drag with both LINEAR_DRAG and DRAG_AS_BODY_FORCE, which fails on purpose until
!! #304 is fixed: the Rayleigh drag of the body force is zero, so there is no bottom drag.
program test_MOM_set_visc_diags_lindrag

use MOM_set_visc_diags_tests, only : collect_lindrag_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 6', 'NJGLOBAL = 8', 'NIHALO = 3', 'NJHALO = 3', &
                          'LENLON = 600.0', 'LENLAT = 800.0', 'F_0 = 1.0e-4', 'BETA = 0.0'])
call run_unit_test_driver(collect_lindrag_tests, "test_MOM_set_visc_diags_lindrag")
call test_infra_end()

end program test_MOM_set_visc_diags_lindrag
