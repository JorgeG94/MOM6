! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for further unit tests of the sums of MOM_coms.
!!
!! This starts MPI and FMS, which the sums across PEs need, and can be run on any number of PEs.
program test_MOM_coms_more

use MOM_coms_more_tests, only : collect_tests, coms_more_tests_init, coms_more_tests_end
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call coms_more_tests_init()
call run_unit_test_driver(collect_tests, "test_MOM_coms_more")
call coms_more_tests_end()

end program test_MOM_coms_more
