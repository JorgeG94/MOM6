! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the test of the diagnostics of the vertical viscosity that known bugs make wrong, with the
!! fully non-Boussinesq equations and dimensional rescaling.
!! It FAILS ON PURPOSE until the bugs are fixed: KE_visc_gl90 is requested without the GL90 diagnostics of the
!! vertical viscosity (#410), the angles of the nonlocal stress are overwritten at the last interior
!! interface (#412), and uStk and vStk mix the units of depth and thickness (#411).
program test_MOM_vert_friction_diags_bugs_nonbous

use MOM_vert_friction_diags_tests, only : collect_known_bug_tests
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=60) :: 'ocean_model:KE_visc_gl90', 'ocean_model:uStk', 'ocean_model:vStk', &
    'ocean_model:Omega_tau2s', 'ocean_model:Omega_tau2w'])
call test_infra_init()
call set_test_grid_params([character(len=23) :: 'F_0 = 1.0e-4', 'BETA = 1.0e-11', 'BOUSSINESQ = False', &
                           'SEMI_BOUSSINESQ = False'], rescaled=.true.)
call run_unit_test_driver(collect_known_bug_tests, "test_MOM_vert_friction_diags_bugs_nonbous")
call test_infra_end()

end program test_MOM_vert_friction_diags_bugs_nonbous
