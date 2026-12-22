! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the test of the directory of the parameter documentation of an ensemble member, which fails on
!! purpose until #287 is fixed.
program test_MOM_get_input_docdir

use MOM_get_input_tests, only : collect_doc_dir_tests
use MOM_test_fixture, only : test_infra_end, test_infra_init
use MOM_testdrive_utils, only : run_unit_test_driver

implicit none

call test_infra_init()
call run_unit_test_driver(collect_doc_dir_tests, "test_MOM_get_input_docdir")
call test_infra_end()

end program test_MOM_get_input_docdir
