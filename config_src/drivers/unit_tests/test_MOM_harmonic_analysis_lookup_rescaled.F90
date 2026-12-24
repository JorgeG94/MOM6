! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Runs the test of the frequencies that HA_init looks up with dimensional rescaling.  This driver fails on purpose
!! until issue #82 is fixed: the looked-up frequencies are stored without the conversion to the internal units of
!! time.
program test_MOM_harmonic_analysis_lookup_rescaled

use MOM_harmonic_analysis_init_tests, only : collect_tests => collect_lookup_tests
use MOM_test_fixture, only : set_test_grid_params, test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call set_test_grid_params([character(len=12) :: 'F_0 = 1.0e-4'], rescaled=.true.)
call test_infra_init()
call run_unit_test_driver(collect_tests, "test_MOM_harmonic_analysis_lookup_rescaled")
call test_infra_end()

end program test_MOM_harmonic_analysis_lookup_rescaled
