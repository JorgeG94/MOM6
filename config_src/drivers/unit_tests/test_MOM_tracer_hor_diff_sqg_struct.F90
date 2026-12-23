! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the structure of the diffusivity with KHTR_USE_SQG_STRUCT in the boundary and neutral
!! diffusion.  It fails on purpose until #353 is fixed: without FULL_DEPTH_KHTR_MIN, tracer_hordiff
!! uses VarMix%ebt_struct instead of VarMix%khtr_struct.
program test_MOM_tracer_hor_diff_sqg_struct

use MOM_tracer_hor_diff_tests, only : collect_sqg_struct_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call set_test_grid_params([character(len=40) :: 'NIGLOBAL = 8', 'NJGLOBAL = 6', 'NIHALO = 4', 'NJHALO = 4', &
                          'LENLON = 800.0', 'LENLAT = 600.0'])
call run_unit_test_driver(collect_sqg_struct_tests, "test_MOM_tracer_hor_diff_sqg_struct")
call test_infra_end()

end program test_MOM_tracer_hor_diff_sqg_struct
