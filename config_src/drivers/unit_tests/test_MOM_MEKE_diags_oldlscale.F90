! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the diagnostics of the mesoscale eddy kinetic energy with the old formula for the
!! mixing length (MEKE_OLD_LSCALE = True), on an 8 x 8 beta-plane grid with 100 km cells and 3 halo points.
program test_MOM_MEKE_diags_oldlscale

use MOM_MEKE_diags_tests, only : collect_old_lscale_tests, requested_diagnostics
use MOM_test_fixture, only : set_test_diagnostics, set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics(requested_diagnostics())
call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 8', 'NJGLOBAL = 8', 'NIHALO = 3', 'NJHALO = 3', &
                          'LENLON = 800.0', 'LENLAT = 800.0', 'F_0 = 1.0e-4', 'BETA = 1.0e-11'])
call run_unit_test_driver(collect_old_lscale_tests, "test_MOM_MEKE_diags_oldlscale")
call test_infra_end()

end program test_MOM_MEKE_diags_oldlscale
