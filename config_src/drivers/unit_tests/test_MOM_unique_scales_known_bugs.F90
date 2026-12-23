! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the unique dimensional scaling factors that check the correct behavior where the code
!! has the known bug #373 (with only one dimension rescaled, check_scaling_uniqueness reports that
!! the scales are not unique).  These tests fail on purpose until the bug is fixed.
program test_MOM_unique_scales_known_bugs

use MOM_domains, only : MOM_infra_init, MOM_infra_end
use MOM_unique_scales_tests, only : collect_known_bug_tests
use MOM_testdrive_utils, only : run_unit_test_driver, set_failure_hook

implicit none

integer :: io_unit ! i/o unit for creating input.nml

! As in test_MOM_unique_scales, this driver does not call set_skip_mpi(.true.), so that a FATAL error stops it with
! a nonzero status, and so that the messages are written by FMS to the standard output unit, where they are captured.

! The FMS infrastructure requires the file "input.nml" to exist, but an empty input.nml is sufficient.
open(newunit=io_unit, file="input.nml", status="replace", action="write")
close(io_unit)

call MOM_infra_init()
! If a test fails, MPI and FMS are stopped before the program stops.
call set_failure_hook(MOM_infra_end)

call run_unit_test_driver(collect_known_bug_tests, "test_MOM_unique_scales_known_bugs")

call MOM_infra_end()

end program test_MOM_unique_scales_known_bugs
