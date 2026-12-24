! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the tests of known bugs of the surface wave interface.  This fails on purpose until these are fixed:
!! the Stokes pressure of a layer and the products of different bands in the Stokes pressure gradient force
!! (#419), the sign of that force (#420), the flux above the bottom layer in Stokes
!! mixing (#423), and a coefficient of the series for small depths of the Li et al. (2017) Stokes drift
!! (#424).
program test_MOM_wave_interface_bugs

use MOM_wave_interface_tests, only : collect_bug_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'F_0 = 1.5e-3'])
call run_unit_test_driver(collect_bug_tests, "test_MOM_wave_interface_bugs")
call test_infra_end()

end program test_MOM_wave_interface_bugs
