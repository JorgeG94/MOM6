! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the test of the tensor wave drag across a tripolar fold, on a tripolar grid with 8 cells in i.  This
!! fails on purpose until #416 is fixed: wave_drag_calc does not change the sign of the filtered u
!! velocities across the fold.
program test_MOM_wave_drag_tripolar

use MOM_wave_drag_tests, only : collect_tripolar_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=20) :: 'NIGLOBAL = 8', 'TRIPOLAR_N = True'])
call run_unit_test_driver(collect_tripolar_tests, "test_MOM_wave_drag_tripolar")
call test_infra_end()

end program test_MOM_wave_drag_tripolar
