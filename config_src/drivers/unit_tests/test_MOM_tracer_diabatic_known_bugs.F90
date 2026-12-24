! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the unit tests of the tracer diabatic routines that check the correct behavior where the code has the
!! known bugs #347 (tracer_vertdiff and tracer_vertdiff_Eulerian do not conserve the tracer when
!! water enters through the surface without sinking) and #349 (applyTracerBoundaryFluxesInOut
!! changes the tracer by roundoff in layers that no water leaves).  These tests fail on purpose until the bugs are
!! fixed.
program test_MOM_tracer_diabatic_known_bugs

use MOM_tracer_diabatic_tests, only : collect_known_bug_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_known_bug_tests, "test_MOM_tracer_diabatic_known_bugs")
call test_infra_end()

end program test_MOM_tracer_diabatic_known_bugs
