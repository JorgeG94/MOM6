! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the values of the diagnostics of the horizontal viscosity of the MEKE backscatter and
!! of the acceleration diagnostics, which are written as checksums.
program test_MOM_hor_visc_chksum_diags

use MOM_hor_visc_diags_tests, only : collect_chksum_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 6', 'NJGLOBAL = 8', 'NIHALO = 3', 'NJHALO = 3', &
                          'LENLON = 600.0', 'LENLAT = 800.0', 'F_0 = 1.0e-4', 'BETA = 1.0e-11', &
                          'DIAG_AS_CHKSUM = True', 'CHKSUM_DIAG_FILE = "hv_chksum_diag"'])
call run_unit_test_driver(collect_chksum_tests, "test_MOM_hor_visc_chksum_diags")
call test_infra_end()

end program test_MOM_hor_visc_chksum_diags
