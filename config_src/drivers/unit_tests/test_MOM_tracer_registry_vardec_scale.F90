! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit test of the concentration scale of the squared tracer that the tracer registry adds for the
!! variance decay of a tracer.  This test fails on purpose until a known bug is fixed (#366): the
!! squared tracer keeps a conc_scale of 1, so its checksums and inventories are not in the squared units of the
!! tracer.
program test_MOM_tracer_registry_vardec_scale

use MOM_tracer_registry_tests, only : collect_vardec_scale_tests
use MOM_test_fixture, only : set_test_diagnostics, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_diagnostics([character(len=30) :: 'ocean_model:sq_vardec'])
call test_infra_init()
call run_unit_test_driver(collect_vardec_scale_tests, "test_MOM_tracer_registry_vardec_scale")
call test_infra_end()

end program test_MOM_tracer_registry_vardec_scale
