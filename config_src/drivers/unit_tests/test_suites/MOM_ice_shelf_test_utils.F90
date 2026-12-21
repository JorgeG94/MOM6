! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Helpers shared by the unit tests of the ice shelf code in src/ice_shelf.
module MOM_ice_shelf_test_utils

use MOM_io, only : create_MOM_file, MOM_write_field, MOM_field, MOM_infra_file, vardesc, var_desc, SINGLE_FILE
use MOM_test_fixture, only : test_fixture_type

implicit none ; private

public :: write_shelf_input_nml, write_T_file, write_TB_file

contains

!> Write an input.nml that tells the model to start a new run (input_filename = 'n'), which the ice shelf code reads
!! to decide whether to initialize the shelf or to restore it from a restart file, and allows many diagnostic
!! axes.  A driver calls this before test_infra_init, which only writes an empty input.nml if there is none.  A test
!! may call it again after the start, for example to restart a shelf (input_filename = 'r'): only the MOM_input_nml
!! group then takes effect, because get_MOM_input reads that group again for each shelf, while the diagnostics manager
!! has already read diag_manager_nml at the start and does not read it again.  Every PE writes the file, which is only
!! safe on one PE, as the unit tests are run.  The program stops if the file cannot be written, since otherwise the
!! shelf would read an input.nml that is missing or out of date and fail later with a confusing error.
subroutine write_shelf_input_nml(input_filename, restart_dir)
  character(len=*), optional, intent(in) :: input_filename !< The value of input_filename, which is 'n' (a new run) by
                                                           !! default and 'r' to restart from restart_dir.
  character(len=*), optional, intent(in) :: restart_dir !< If present, the directory from which restart files are read
                                                        !! and into which they are written.
  character(len=240) :: lines(8) ! The lines of the file
  integer :: unit, ios, n, nl ! A file unit, an I/O status, a line index and the number of lines

  nl = 1 ; lines(nl) = '&MOM_input_nml'
  nl = nl + 1 ; lines(nl) = "  input_filename = 'n'"
  if (present(input_filename)) lines(nl) = "  input_filename = '"//trim(input_filename)//"'"
  if (present(restart_dir)) then
    nl = nl + 1 ; lines(nl) = "  restart_input_dir = '"//trim(restart_dir)//"'"
    nl = nl + 1 ; lines(nl) = "  restart_output_dir = '"//trim(restart_dir)//"'"
  endif
  nl = nl + 1 ; lines(nl) = '/'
  ! Each shelf that is initialized registers diagnostic axes, so that many more are needed than by default.
  nl = nl + 1 ; lines(nl) = '&diag_manager_nml'
  nl = nl + 1 ; lines(nl) = '  max_axes = 1000'
  nl = nl + 1 ; lines(nl) = '/'

  open(newunit=unit, file='input.nml', status='replace', action='write', iostat=ios)
  if (ios /= 0) error stop "MOM_ice_shelf_test_utils: unable to create input.nml in write_shelf_input_nml"
  do n=1,nl
    write(unit, '(a)', iostat=ios) trim(lines(n))
    if (ios /= 0) error stop "MOM_ice_shelf_test_utils: unable to write input.nml in write_shelf_input_nml"
  enddo
  close(unit, iostat=ios)
  if (ios /= 0) error stop "MOM_ice_shelf_test_utils: unable to close input.nml in write_shelf_input_nml"
end subroutine write_shelf_input_nml

!> Write fields at tracer points to a netCDF file on the horizontal grid of the fixture.  Any existing file is
!! replaced (create_MOM_file overwrites it, so that it is not deleted first, which on more than one PE could delete
!! the file that the root PE has just created).
subroutine write_T_file(fx, filename, varnames, data, units)
  type(test_fixture_type), intent(in) :: fx       !< The model setup
  character(len=*),        intent(in) :: filename !< The name of the file
  character(len=*),        intent(in) :: varnames(:) !< The names of the variables
  real,                    intent(in) :: data(fx%G%isd:,fx%G%jsd:,:) !< The fields on the data domain [A]
  character(len=*), optional, intent(in) :: units(:) !< The units of the variables, "none" by default.  The readers
                                                     !! do not check them, but they document the file.
  ! Local variables
  type(MOM_infra_file) :: io ! The file
  type(vardesc), allocatable :: vars(:) ! Descriptions of the fields
  type(MOM_field), allocatable :: fields(:) ! The fields in the file
  real, allocatable :: a(:,:) ! A copy of a field to write [A]
  integer :: n ! A field index

  allocate(vars(size(varnames)), fields(size(varnames)))
  do n=1,size(varnames)
    vars(n) = var_desc(trim(varnames(n)), unit_of(units, n), "A field for the unit tests", z_grid='1', t_grid='1')
  enddo
  call create_MOM_file(io, filename, vars, size(varnames), fields, SINGLE_FILE, G=fx%G)
  do n=1,size(varnames)
    a = data(:,:,n)
    call MOM_write_field(io, fields(n), fx%G%Domain, a)
  enddo
  call io%close()
end subroutine write_T_file

!> Write fields at tracer points and at the corner (B-grid) points to a netCDF file on the horizontal grid of the
!! fixture.  Any existing file is replaced, as in write_T_file.
subroutine write_TB_file(fx, filename, tnames, tdata, bnames, bdata, tunits, bunits)
  type(test_fixture_type), intent(in) :: fx       !< The model setup
  character(len=*),        intent(in) :: filename !< The name of the file
  character(len=*),        intent(in) :: tnames(:) !< The names of the variables at tracer points
  real,                    intent(in) :: tdata(fx%G%isd:,fx%G%jsd:,:) !< The fields at tracer points [A]
  character(len=*),        intent(in) :: bnames(:) !< The names of the variables at corner points
  real,                    intent(in) :: bdata(fx%G%IsdB:,fx%G%JsdB:,:) !< The fields at corner points [A]
  character(len=*), optional, intent(in) :: tunits(:) !< The units of the variables at tracer points, "none" by default
  character(len=*), optional, intent(in) :: bunits(:) !< The units of the variables at corner points, "none" by default
  ! Local variables
  type(MOM_infra_file) :: io ! The file
  type(vardesc), allocatable :: vars(:) ! Descriptions of the fields
  type(MOM_field), allocatable :: fields(:) ! The fields in the file
  real, allocatable :: a(:,:) ! A copy of a field to write [A]
  integer :: n, nt, nb ! A field index and the numbers of fields at tracer and corner points

  nt = size(tnames) ; nb = size(bnames)
  allocate(vars(nt+nb), fields(nt+nb))
  do n=1,nt
    vars(n) = var_desc(trim(tnames(n)), unit_of(tunits, n), "A field for the unit tests", z_grid='1', t_grid='1')
  enddo
  do n=1,nb
    vars(nt+n) = var_desc(trim(bnames(n)), unit_of(bunits, n), "A field for the unit tests", hor_grid='Bu', &
                          z_grid='1', t_grid='1')
  enddo
  call create_MOM_file(io, filename, vars, nt+nb, fields, SINGLE_FILE, G=fx%G)
  do n=1,nt
    a = tdata(:,:,n)
    call MOM_write_field(io, fields(n), fx%G%Domain, a)
  enddo
  do n=1,nb
    a = bdata(:,:,n)
    call MOM_write_field(io, fields(nt+n), fx%G%Domain, a)
  enddo
  call io%close()
end subroutine write_TB_file

!> The units of the n-th variable of a file, from an optional list of units, or "none"
function unit_of(units, n) result(u)
  character(len=*), optional, intent(in) :: units(:) !< The units of the variables
  integer,                    intent(in) :: n !< The index of the variable
  character(len=64) :: u !< The units of the variable

  u = "none"
  if (present(units)) then ; if (n <= size(units)) then
    if (len_trim(units(n)) > 0) u = units(n)
  endif ; endif
end function unit_of

end module MOM_ice_shelf_test_utils
