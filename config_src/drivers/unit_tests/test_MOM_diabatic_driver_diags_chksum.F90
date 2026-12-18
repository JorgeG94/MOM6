! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diffusivity diagnostics of the diabatic drivers, which are written as checksums.
program test_MOM_diabatic_driver_diags_chksum

use MOM_diabatic_driver_tests, only : collect_tests => collect_diag_chksum_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4', 'DIAG_AS_CHKSUM = True'])
call set_test_diagnostics([character(len=60) :: 'ocean_model:Kd_heat', 'ocean_model:Kd_salt', &
                           'ocean_model:Kd_interface'])
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_diabatic_driver_diags_chksum")
call test_infra_end()

end program test_MOM_diabatic_driver_diags_chksum
