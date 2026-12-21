! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the test of the range of a bottom boundary layer of zero thickness in the horizontal boundary
!! diffusion, which is expected to fail until #269 is fixed.
program test_MOM_hor_bnd_diffusion_bottom_zeta

use MOM_error_handler, only : set_skip_mpi
use MOM_hor_bnd_diffusion_tests, only : collect_bottom_zeta_tests
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_skip_mpi(.true.) ! This unit tests is not expecting MPI to be used

call run_unit_test_driver(collect_bottom_zeta_tests, "test_MOM_hor_bnd_diffusion_bottom_zeta")

end program test_MOM_hor_bnd_diffusion_bottom_zeta
