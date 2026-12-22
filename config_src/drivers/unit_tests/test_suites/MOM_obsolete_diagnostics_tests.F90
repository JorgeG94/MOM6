! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the search of the diag_table for obsolete diagnostics in the MOM_obsolete_diagnostics module.
!!
!! The driver of the main test requests three obsolete diagnostics, PmE, KPP_dTdt and latent_fprec, and not the other
!! obsolete diagnostics.  The module only writes warnings or a fatal error, so the test reads the warnings that FMS
!! writes to its warning log (warnfile.000000.out with one PE) and checks that there is one for each of the three
!! names, none for the others, and the summary warning, which is a warning because the fatal error is switched off.
!! A FATAL error cannot be caught in these tests, so the default, in which finding an obsolete diagnostic is fatal,
!! is only run by a second driver that requests no obsolete diagnostic, only the replacement of one of them, and
!! checks that the module returns without any warning.  Whether the default makes a found diagnostic fatal is not
!! tested.
module MOM_obsolete_diagnostics_tests

use, intrinsic :: iso_c_binding, only : c_ptr, c_char, c_int, c_null_char, c_associated
use MOM_diag_mediator, only : found_in_diagtable
use MOM_obsolete_diagnostics, only : register_obsolete_diagnostics
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_default_tests

!> The warning log of FMS for the root PE, which is the only PE that these tests use
character(len=*), parameter :: warnfile = "warnfile.000000.out"
!> The obsolete diagnostics, in the order in which the module searches for them
character(len=24), parameter :: obsolete_names(16) = [character(len=24) :: 'Net_Heat', 'PmE', 'froz_precip', &
    'liq_precip', 'virt_precip', 'froz_runoff', 'liq_runoff', 'calving_heat_content', 'precip_heat_content', &
    'evap_heat_content', 'runoff_heat_content', 'latent_fprec', 'latent_calve', 'heat_rest', 'KPP_dTdt', 'KPP_dSdt']
!> The start of the warning that the module writes for each obsolete diagnostic that it finds
character(len=*), parameter :: entry_warning = 'diag_table entry "'
!> The warning that the module writes if it found any obsolete diagnostic
character(len=*), parameter :: summary_warning = 'MOM_obsolete_diagnostics: Obsolete diagnostics found in diag_table.'

interface
  !> The C library function that opens a file
  function c_fopen(path, mode) bind(C, name="fopen") result(fp)
    import :: c_ptr, c_char
    character(kind=c_char), dimension(*), intent(in) :: path !< The path of the file, terminated by a null
    character(kind=c_char), dimension(*), intent(in) :: mode !< The mode, terminated by a null
    type(c_ptr) :: fp !< The file, or a null pointer if it could not be opened
  end function c_fopen
  !> The C library function that reads a line of a file
  function c_fgets(buf, n, fp) bind(C, name="fgets") result(res)
    import :: c_ptr, c_char, c_int
    character(kind=c_char), dimension(*), intent(inout) :: buf !< The buffer for the line
    integer(c_int), value :: n   !< The size of the buffer
    type(c_ptr),    value :: fp  !< The file
    type(c_ptr) :: res !< A null pointer at the end of the file
  end function c_fgets
  !> The C library function that closes a file
  function c_fclose(fp) bind(C, name="fclose") result(res)
    import :: c_ptr, c_int
    type(c_ptr), value :: fp !< The file
    integer(c_int) :: res !< Zero on success
  end function c_fclose
end interface

contains

!> Collect the test of the search for obsolete diagnostics, with the fatal error switched off
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("obsolete diagnostics in the diag_table are found and are not fatal if allowed", test_obsolete) ]
end subroutine collect_tests

!> Collect the test of the search with the default setting, for a diag_table with no obsolete diagnostics
subroutine collect_default_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("no obsolete diagnostic is found with the default, fatal, setting", test_none_found) ]
end subroutine collect_default_tests

!> Read the lines of the warning log of FMS.  The log is written by FMS through a Fortran unit, which is flushed
!! first, and is read with the C library so that the file is not connected to a second Fortran unit.
subroutine read_warnfile(lines, ok)
  character(len=200), allocatable, intent(out) :: lines(:) !< The lines of the log
  logical,                         intent(out) :: ok    !< True if the log could be read
  character(kind=c_char) :: buf(201) ! A line of the log as C characters
  character(len=200) :: line  ! A line of the log
  type(c_ptr) :: fp, res      ! The C file and the result of a read
  integer :: unit, n          ! The Fortran unit of the log and a character index
  integer(c_int) :: ierr      ! The result of closing the file
  logical :: connected        ! True if the log is open in a Fortran unit

  allocate(lines(0))
  ok = .false.
  inquire(file=warnfile, opened=connected, number=unit)
  if (connected) flush(unit)
  fp = c_fopen(warnfile//c_null_char, "r"//c_null_char)
  if (.not.c_associated(fp)) return
  do
    buf(:) = c_null_char
    res = c_fgets(buf, int(size(buf), c_int), fp)
    if (.not.c_associated(res)) exit
    line = ""
    do n=1,len(line)
      if ((buf(n) == c_null_char) .or. (buf(n) == achar(10))) exit
      line(n:n) = buf(n)
    enddo
    lines = [character(len=200) :: lines, line]
  enddo
  ierr = c_fclose(fp)
  ok = .true.
end subroutine read_warnfile

!> Count the lines of the warning log after the first n_skip that contain a text
integer function count_lines(lines, n_skip, text)
  character(len=*), intent(in) :: lines(:) !< The lines of the log
  integer,          intent(in) :: n_skip   !< The number of lines at the start of the log to skip
  character(len=*), intent(in) :: text     !< The text to look for
  integer :: n ! A line index

  count_lines = 0
  do n=n_skip+1,size(lines)
    if (index(lines(n), text) > 0) count_lines = count_lines + 1
  enddo
end function count_lines

!> With the fatal error switched off, the module writes a warning for each of the three obsolete diagnostics that
!! the driver requests, none for the others, and the summary warning, and returns.
subroutine test_obsolete(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  character(len=200), allocatable :: lines(:) ! The lines of the warning log
  logical :: requested(16) ! True for the obsolete diagnostics that the driver requests
  logical :: ok ! True if the warning log could be read
  integer :: n, n_before ! A name index and the number of lines of the log before the search

  requested(:) = .false.
  requested(2) = .true. ; requested(12) = .true. ; requested(15) = .true.

  call test_fixture_init(fx, "obsolete_diags", [character(len=60) :: 'OBSOLETE_DIAGNOSTIC_IS_FATAL = False'])
  call read_warnfile(lines, ok)
  call check(error, ok, more="the warning log "//warnfile//" can be read")
  n_before = size(lines)
  call register_obsolete_diagnostics(fx%PF, fx%diag)
  call read_warnfile(lines, ok)
  do n=1,size(obsolete_names)
    if (requested(n)) then
      call check(error, count_lines(lines, n_before, entry_warning//trim(obsolete_names(n))//'"'), 1, &
                 more="the number of warnings for the requested obsolete diagnostic "//trim(obsolete_names(n)))
    else
      call check(error, count_lines(lines, n_before, entry_warning//trim(obsolete_names(n))//'"'), 0, &
                 more="the number of warnings for the obsolete diagnostic "//trim(obsolete_names(n))// &
                      ", which is not requested")
    endif
  enddo
  call check(error, count_lines(lines, n_before, entry_warning), 3, &
             more="the number of warnings for obsolete diagnostics")
  call check(error, count_lines(lines, n_before, summary_warning), 1, &
             more="the number of summary warnings, which is a warning as the fatal error is switched off")
  ! A name that is in the diag_table cannot be registered a second time, so only the names that are not in the
  ! table are queried afterwards.
  do n=1,size(obsolete_names)
    if (.not.requested(n)) &
      call check(error, found_in_diagtable(fx%diag, trim(obsolete_names(n))), .false., &
                 more="the obsolete diagnostic "//trim(obsolete_names(n))//" is not in the diag_table")
  enddo
  call test_fixture_end(fx)
end subroutine test_obsolete

!> With the default setting, which makes an obsolete diagnostic in the diag_table fatal, the module returns without
!! any warning if there is none.  The driver requests PRCmE, the replacement of PmE, which is not obsolete.
subroutine test_none_found(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  character(len=200), allocatable :: lines(:) ! The lines of the warning log
  logical :: ok ! True if the warning log could be read
  integer :: n, n_before ! A name index and the number of lines of the log before the search

  call test_fixture_init(fx, "obsolete_diags_default")
  call read_warnfile(lines, ok)
  call check(error, ok, more="the warning log "//warnfile//" can be read")
  n_before = size(lines)
  call register_obsolete_diagnostics(fx%PF, fx%diag)
  call read_warnfile(lines, ok)
  call check(error, count_lines(lines, n_before, entry_warning), 0, &
             more="the number of warnings for obsolete diagnostics")
  call check(error, count_lines(lines, n_before, summary_warning), 0, more="the number of summary warnings")
  do n=1,size(obsolete_names)
    call check(error, found_in_diagtable(fx%diag, trim(obsolete_names(n))), .false., &
               more="the obsolete diagnostic "//trim(obsolete_names(n))//" is not in the diag_table")
  enddo
  call check(error, found_in_diagtable(fx%diag, 'PRCmE'), .true., more="the requested PRCmE is in the diag_table")
  call test_fixture_end(fx)
end subroutine test_none_found

end module MOM_obsolete_diagnostics_tests
