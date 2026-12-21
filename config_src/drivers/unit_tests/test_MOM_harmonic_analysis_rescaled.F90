! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Runs the tests of the harmonic analysis accumulation with the internal units of time rescaled.
program test_MOM_harmonic_analysis_rescaled

use MOM_domains, only : MOM_infra_init, MOM_infra_end
use MOM_error_handler, only : set_skip_mpi
use MOM_harmonic_analysis_tests, only : collect_tests => collect_rescaled_tests
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

integer :: io_unit ! i/o unit for creating input.nml

call set_skip_mpi(.true.) ! This unit test is not expecting MPI to be used

open(newunit=io_unit, file="input.nml", status="replace", action="write")
close(io_unit)

call MOM_infra_init()

call run_unit_test_driver(collect_tests, "test_MOM_harmonic_analysis_rescaled")

call MOM_infra_end()

end program test_MOM_harmonic_analysis_rescaled
