! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the tests of the time-averaged N2 and S2 of the shear-driven mixing column kernel, which fail on
!! purpose until the bug that is described in #285 is fixed, and so are kept apart from the other tests
!! of the column kernels in test_MOM_kappa_shear.
program test_MOM_kappa_shear_mean_n2_s2

use MOM_error_handler, only : set_skip_mpi
use MOM_kappa_shear_tests, only : collect_mean_tests
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_skip_mpi(.true.) ! This unit test is not expecting MPI to be used

call run_unit_test_driver(collect_mean_tests, "test_MOM_kappa_shear_mean_n2_s2")

end program test_MOM_kappa_shear_mean_n2_s2
