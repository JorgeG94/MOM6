! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the horizontal drivers of the Jackson, Hallberg and Legg shear-driven mixing
!! parameterization on a beta-plane, so that the Coriolis parameter is nonzero and varies in y, and the use of
!! the Coriolis parameter at tracer points and vertices is tested.  The test with reference values for f = 0
!! is left out.
program test_MOM_kappa_shear_driver_beta

use MOM_kappa_shear_driver_tests, only : collect_tests_beta
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'F_0 = 1.0e-4', 'BETA = 2.0e-11'])
call run_unit_test_driver(collect_tests_beta, "test_MOM_kappa_shear_driver_beta")
call test_infra_end()

end program test_MOM_kappa_shear_driver_beta
