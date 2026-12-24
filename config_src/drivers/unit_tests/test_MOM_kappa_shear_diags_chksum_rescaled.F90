! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the values of the diagnostics of the shear-driven mixing at tracer points and
!! vertices, which are written as checksums, with dimensional rescaling so that the conversion factors of the
!! diagnostics are tested.
program test_MOM_kappa_shear_diags_chksum_rescaled

use MOM_kappa_shear_diags_tests, only : collect_chksum_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=40) :: 'DIAG_AS_CHKSUM = True'], rescaled=.true.)
call test_infra_init()
call run_unit_test_driver(collect_chksum_tests, "test_MOM_kappa_shear_diags_chksum_rescaled")
call test_infra_end()

end program test_MOM_kappa_shear_diags_chksum_rescaled
