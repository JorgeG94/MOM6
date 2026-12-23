! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the alternate form of the GM energy source of the isopycnal height diffusion in a
!! layered model, which fails on purpose until the known bug #331 (MEKE_GM_SRC_ALT gives no
!! source without an equation of state) is fixed.
program test_MOM_thickness_diffuse_srcalt_noeos

use MOM_thickness_diffuse_tests, only : collect_src_alt_layered_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 6', 'NJGLOBAL = 6', 'NIHALO = 3', 'NJHALO = 3', &
                          'LENLON = 600.0', 'LENLAT = 600.0', 'F_0 = 1.0e-4', 'BETA = 1.0e-11', &
                          'COORD_CONFIG = "layer_ref"'])
call run_unit_test_driver(collect_src_alt_layered_tests, "test_MOM_thickness_diffuse_srcalt_noeos")
call test_infra_end()

end program test_MOM_thickness_diffuse_srcalt_noeos
