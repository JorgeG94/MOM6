!> Tests of the reading of the input directories and parameter files from input.nml.
!!
!! The tests write their own input.nml, with the names of the directories and the parameter files that have the
!! ensemble number in them, call get_MOM_input with and without an ensemble number, and check the names of the
!! directories and of the input file, that the restart directory is made if it is absent and kept if it is there,
!! and that the parameters of every listed parameter file are read.  The input.nml file that was there is put back
!! at the end.
module MOM_get_input_tests

use MOM_file_parser, only : close_param_file, get_param, param_file_type
use MOM_get_input, only : directories, get_MOM_input
use MOM_testdrive_utils, only : check, remove_file
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_doc_dir_tests

!> The most lines of input.nml that save_file keeps
integer, parameter :: max_saved_lines = 100

contains

!> Collect the tests of the input directories
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("directories and parameter files with an ensemble number", test_ensemble), &
            new_unittest("directories and parameter files without an ensemble number", test_plain) ]
end subroutine collect_tests

!> Collect the test of where the parameter documentation of an ensemble member goes, which fails because of a
!! known bug (#287), and so is run by a separate driver.
subroutine collect_doc_dir_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("parameter documentation of an ensemble member (#287)", test_doc_dir) ]
end subroutine collect_doc_dir_tests

!> Read the text of a file into a character array, so that it can be put back with restore_file.  Only the first
!! max_saved_lines lines, of up to 200 characters each, are kept, which is enough for the input.nml of the test
!! fixture.
subroutine save_file(name, lines, n, existed)
  character(len=*),   intent(in)  :: name !< The name of the file
  character(len=200), intent(out) :: lines(max_saved_lines) !< The lines of the file
  integer,            intent(out) :: n    !< The number of lines
  logical,            intent(out) :: existed !< True if the file was there
  ! Local variables
  integer :: unit, ios ! A unit number and an I/O status

  n = 0 ; lines(:) = ""
  open(newunit=unit, file=name, status='old', action='read', iostat=ios)
  existed = (ios == 0)
  if (.not.existed) return
  do
    if (n >= max_saved_lines) exit
    read(unit, '(a)', iostat=ios) lines(n+1)
    if (ios /= 0) exit
    n = n + 1
  enddo
  close(unit)
end subroutine save_file

!> Put back a file that was read by save_file, or remove it if it was not there
subroutine restore_file(name, lines, n, existed)
  character(len=*),   intent(in) :: name !< The name of the file
  character(len=200), intent(in) :: lines(:) !< The lines of the file
  integer,            intent(in) :: n    !< The number of lines
  logical,            intent(in) :: existed !< True if the file was there
  ! Local variables
  integer :: unit, k ! A unit number and a line index

  if (.not.existed) then
    call remove_file(name)
    return
  endif
  open(newunit=unit, file=name, status='replace', action='write')
  do k=1,n ; write(unit, '(a)') trim(lines(k)) ; enddo
  close(unit)
end subroutine restore_file

!> Run a shell command to set up or clean up the directories of a test, and check that it worked, so that a
!! failed set-up is reported as such rather than as a later check failure.
subroutine run_shell(error, command)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: command !< The command to run
  ! Local variables
  integer :: exit_status, command_status ! The exit status of the command and the status of its execution

  exit_status = -1 ; command_status = -1
  call execute_command_line(command, exitstat=exit_status, cmdstat=command_status)
  call check(error, command_status, 0, more="the command could be run: "//trim(command))
  call check(error, exit_status, 0, more="the command succeeded: "//trim(command))
end subroutine run_shell

!> Write input.nml with the directories and the parameter files that are given
subroutine write_input_nml(dir_out, dir_rst_out, dir_rst_in, par_files, input_file)
  character(len=*), intent(in) :: dir_out !< The output directory
  character(len=*), intent(in) :: dir_rst_out !< The restart output directory
  character(len=*), intent(in) :: dir_rst_in !< The restart input directory
  character(len=*), intent(in) :: par_files !< The list of parameter files as namelist values, with quotes
  character(len=*), optional, intent(in) :: input_file !< The name of the input file, which is not in the
                                              !! namelist if absent
  ! Local variables
  integer :: unit ! A unit number

  open(newunit=unit, file='input.nml', status='replace', action='write')
  write(unit, '(a)') "&MOM_input_nml"
  write(unit, '(a)') "  output_directory = '"//trim(dir_out)//"'"
  write(unit, '(a)') "  restart_output_dir = '"//trim(dir_rst_out)//"'"
  write(unit, '(a)') "  restart_input_dir = '"//trim(dir_rst_in)//"'"
  if (present(input_file)) write(unit, '(a)') "  input_filename = '"//trim(input_file)//"'"
  write(unit, '(a)') "  parameter_filename = "//trim(par_files)
  write(unit, '(a)') "/"
  close(unit)
end subroutine write_input_nml

!> Write a parameter file with one integer parameter
subroutine write_parameter_file(name, param, value, document)
  character(len=*), intent(in) :: name  !< The name of the file
  character(len=*), intent(in) :: param !< The name of the parameter
  integer,          intent(in) :: value !< The value of the parameter
  logical, optional, intent(in) :: document !< If true, keep the default parameter documentation files, which
                                        !! are otherwise switched off
  ! Local variables
  integer :: unit ! A unit number
  logical :: keep_doc ! If true, do not switch off the documentation

  keep_doc = .false. ; if (present(document)) keep_doc = document
  open(newunit=unit, file=name, status='replace', action='write')
  write(unit, '(a,a,i0)') trim(param), " = ", value
  if (.not.keep_doc) write(unit, '(a)') 'DOCUMENT_FILE = ""'
  close(unit)
end subroutine write_parameter_file

!> Check that a directory is there by writing a file into it, which is then removed.
subroutine check_directory(error, dir, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: dir !< The directory, with a final slash
  character(len=*), intent(in) :: label !< What the directory is
  ! Local variables
  integer :: unit, ios ! A unit number and an I/O status

  open(newunit=unit, file=trim(dir)//"probe", status='replace', action='write', iostat=ios)
  call check(error, ios, 0, more="the "//trim(label)//" directory "//trim(dir)//" exists")
  if (ios == 0) close(unit, status='delete')
end subroutine check_directory

!> Test names with the number of an ensemble member.  Every directory and the input file name have an ensemble
!! code, so that each of them must be expanded with the number that is passed in, here 7, rather than with the
!! ensemble id of FMS.  The input file name uses the plain %E code, which ensembler has always expanded to the
!! number without padding, although its comment says that it uses 4 or 6 digits.
subroutine test_ensemble(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(param_file_type) :: pf ! The parameter file
  type(directories) :: dirs ! The directories
  character(len=200) :: saved(max_saved_lines) ! The input.nml that was there
  logical :: existed ! True if there was an input.nml
  integer :: n_saved, v ! The number of lines and the value read

  call save_file('input.nml', saved, n_saved, existed)
  call run_shell(error, "rm -rf gi_out_007 gi_rst_007 gi_in_007")
  call run_shell(error, "mkdir gi_out_007 gi_in_007")
  call write_input_nml("gi_out_%3E/", "gi_rst_%3E", "gi_in_%3E", "'gi_params_%2E'", input_file="n_%E")
  call write_parameter_file("gi_params_07", "GET_INPUT_TEST_VALUE", 41)
  v = -1
  call get_MOM_input(pf, dirs, check_params=.false., default_input_filename="default_name", ensemble_num=7)
  call get_param(pf, "test_get_input", "GET_INPUT_TEST_VALUE", v, "A test value", default=-1)
  call close_param_file(pf, quiet_close=.true.)

  call check(error, trim(dirs%output_directory), "gi_out_007/", &
             more="the ensemble number is in the output directory, which keeps its single slash at its end")
  call check(error, trim(dirs%restart_output_dir), "gi_rst_007/", more="the ensemble number is in the restart output")
  call check(error, trim(dirs%restart_input_dir), "gi_in_007/", more="the ensemble number is in the restart input")
  call check(error, trim(dirs%input_filename), "n_7", &
             more="the input file name of the namelist is used rather than the default, with the ensemble number")
  call check(error, v, 41, more="the parameter file of the ensemble member is read")
  call check_directory(error, trim(dirs%restart_output_dir), "restart output that is made")

  call restore_file('input.nml', saved, n_saved, existed)
  call remove_file("gi_params_07")
  call run_shell(error, "rm -rf gi_out_007 gi_rst_007 gi_in_007")
end subroutine test_ensemble

!> Test names without an ensemble number.  The namelist has no input file name, so the default name is used, or a
!! blank name if there is no default.  Three parameter files are listed, of which the second is blank and is
!! skipped, and the parameters of the first and the third are both read.  The second call finds the restart
!! directory that the first one made, and keeps it.
subroutine test_plain(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(param_file_type) :: pf ! The parameter file
  type(directories) :: dirs ! The directories
  character(len=200) :: saved(max_saved_lines) ! The input.nml that was there
  logical :: existed ! True if there was an input.nml
  integer :: n_saved, v1, v3 ! The number of lines and the values read from the first and third files

  call save_file('input.nml', saved, n_saved, existed)
  call run_shell(error, "rm -rf gi_out gi_rst")
  call run_shell(error, "mkdir gi_out")
  call write_input_nml("gi_out", "gi_rst", "gi_in", "'gi_params', '', 'gi_override'")
  call write_parameter_file("gi_params", "GET_INPUT_FIRST_VALUE", 3)
  call write_parameter_file("gi_override", "GET_INPUT_TEST_VALUE", 17)
  v1 = -1 ; v3 = -1
  call get_MOM_input(pf, dirs, check_params=.false., default_input_filename="default_name")
  call get_param(pf, "test_get_input", "GET_INPUT_FIRST_VALUE", v1, "A test value", default=-1)
  call get_param(pf, "test_get_input", "GET_INPUT_TEST_VALUE", v3, "A test value", default=-1)
  call close_param_file(pf, quiet_close=.true.)

  call check(error, trim(dirs%output_directory), "gi_out/", more="the output directory gets a slash at its end")
  call check(error, trim(dirs%restart_output_dir), "gi_rst/", more="the restart output gets a slash at its end")
  call check(error, trim(dirs%restart_input_dir), "gi_in/", more="the restart input gets a slash at its end")
  call check(error, trim(dirs%input_filename), "default_name", &
             more="the default input file name is used when the namelist has none")
  call check(error, v1, 3, more="the first parameter file is read")
  call check(error, v3, 17, more="the third parameter file is read, after a blank entry")
  call check_directory(error, trim(dirs%restart_output_dir), "restart output that is made")

  ! Without a default and with the restart directory already there.
  v3 = -1
  call get_MOM_input(pf, dirs, check_params=.false.)
  call get_param(pf, "test_get_input", "GET_INPUT_TEST_VALUE", v3, "A test value", default=-1)
  call close_param_file(pf, quiet_close=.true.)
  call check(error, len_trim(dirs%input_filename), 0, &
             more="the input file name is blank with neither a namelist value nor a default")
  call check(error, trim(dirs%restart_output_dir), "gi_rst/", more="the existing restart output directory")
  call check(error, v3, 17, more="the third parameter file is read again")
  call check_directory(error, trim(dirs%restart_output_dir), "restart output that was there")

  call restore_file('input.nml', saved, n_saved, existed)
  call remove_file("gi_params")
  call remove_file("gi_override")
  call run_shell(error, "rm -rf gi_out gi_rst")
end subroutine test_plain

!> With an ensemble number, the parameter documentation is named for that number and should be written to the
!! output directory of that ensemble member, which is in dirs%output_directory.  get_MOM_input expands the
!! directory that it passes to open_param_file with the ensemble id of FMS instead of ensemble_num
!! (MOM_get_input.F90, output_dir = slasher(ensembler(output_directory))), so the files go to another member's
!! directory (#287).  The directories of FMS ensemble ids 0 and 1 are made so that the misplaced files
!! can be written, and they are all removed at the end.
subroutine test_doc_dir(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(param_file_type) :: pf ! The parameter file
  type(directories) :: dirs ! The directories
  character(len=200) :: saved(max_saved_lines) ! The input.nml that was there
  logical :: existed ! True if there was an input.nml
  logical :: doc_there ! True if the documentation file is in the expected directory
  integer :: n_saved, v ! The number of lines and the value read

  call save_file('input.nml', saved, n_saved, existed)
  call run_shell(error, "rm -rf gi_doc_000 gi_doc_001 gi_doc_007 gi_rst_007")
  call run_shell(error, "mkdir gi_doc_000 gi_doc_001 gi_doc_007")
  call write_input_nml("gi_doc_%3E/", "gi_rst_%3E", "gi_in_%3E", "'gi_docpar_%2E'")
  call write_parameter_file("gi_docpar_07", "GET_INPUT_TEST_VALUE", 41, document=.true.)
  v = -1
  call get_MOM_input(pf, dirs, check_params=.false., ensemble_num=7)
  call get_param(pf, "test_get_input", "GET_INPUT_TEST_VALUE", v, "A test value", default=-1)
  call close_param_file(pf, quiet_close=.true.)

  call check(error, trim(dirs%output_directory), "gi_doc_007/", more="the output directory of member 7")
  call check(error, v, 41, more="the parameter file of the ensemble member is read")
  inquire(file="gi_doc_007/MOM_parameter_doc_0007.all", exist=doc_there)
  call check(error, doc_there, .true., &
             more="MOM_parameter_doc_0007.all is in the output directory of member 7 (#287)")

  call restore_file('input.nml', saved, n_saved, existed)
  call remove_file("gi_docpar_07")
  call run_shell(error, "rm -rf gi_doc_000 gi_doc_001 gi_doc_007 gi_rst_007")
end subroutine test_doc_dir

end module MOM_get_input_tests
