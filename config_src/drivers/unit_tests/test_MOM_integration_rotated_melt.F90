! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the integration test of the melt potential of an ALE model with ePBL and a rotated index map.
!! This fails until #407 is fixed.
program test_MOM_integration_rotated_melt

use MOM_integration_tests, only : collect_rotated_melt_tests, integration_end
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call run_unit_test_driver(collect_rotated_melt_tests, "test_MOM_integration_rotated_melt")
call integration_end()

end program test_MOM_integration_rotated_melt
