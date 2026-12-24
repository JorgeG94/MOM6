! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of stop_instantly in the numerical testing type.  A failure with stop_instantly stops
!! the program, so each test runs a copy of this program as a separate process, with a command-line argument that
!! selects the case to run (see run_stop_child), and checks its exit status.  This driver does not initialize MPI,
!! so the copies are ordinary processes even when the driver is run by mpirun.
program test_numerical_testing_type_stop

use numerical_testing_type_tests, only : collect_stop_tests, run_stop_child
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

logical :: is_child ! True if this process is a copy that ran one of the cases

call run_stop_child(is_child)
if (.not. is_child) call run_unit_test_driver(collect_stop_tests, "test_numerical_testing_type_stop")

end program test_numerical_testing_type_stop
