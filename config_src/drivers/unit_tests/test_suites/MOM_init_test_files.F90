! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Small netCDF input files for the unit tests of the routines that initialize the model state from files.
!!
!! The files are written with the netCDF library directly, because the tests need control over the axes and over
!! the attributes of the variables (the missing value, the interface values of a depth axis and the sign
!! convention of the depths) that the model's own file routines do not provide.  The writers open their files with
!! NF90_CLOBBER, so an old file of the same name does not need to be removed first.
module MOM_init_test_files

use MOM_error_handler, only : MOM_error, FATAL
use MOM_testdrive_utils, only : nc_check
use netcdf, only : nf90_create, nf90_def_dim, nf90_def_var, nf90_put_att, nf90_enddef, nf90_put_var, nf90_close
use netcdf, only : NF90_CLOBBER, NF90_DOUBLE, NF90_UNLIMITED

implicit none ; private

public :: write_lonlatz_file, write_lonlat_file, write_profile_file

contains

!> Write a file with 3-d variables on a longitude, latitude and depth grid.  The depth axis can have an "edges"
!! attribute that names the interfaces between the cells, and the variables have a missing value, which by
!! default is given by both the _FillValue and the missing_value attributes.
!!
!! The "positive" attribute of the depth axis is only a label: no MOM6 reader checks it, and read_Z_edges, for one,
!! takes the sign convention from whether the values increase or decrease.
subroutine write_lonlatz_file(filename, lon, lat, z, names, data, missing, z_edges, positive_up, with_time, &
                              fill_value, missing_attrs, units)
  character(len=*), intent(in) :: filename !< The name of the file to write
  real,             intent(in) :: lon(:)   !< The longitudes of the data [degrees_E]
  real,             intent(in) :: lat(:)   !< The latitudes of the data [degrees_N]
  real,             intent(in) :: z(:)     !< The depths of the levels, positive down unless positive_up is true [m]
  character(len=*), intent(in) :: names(:) !< The names of the variables
  real,             intent(in) :: data(:,:,:,:) !< The values of the variables, indexed by longitude, latitude,
                                           !! level and variable [A]
  real,             intent(in) :: missing  !< The missing value of the variables [A]
  real, optional,   intent(in) :: z_edges(:) !< The depths of the interfaces of the levels, which are named by the
                                           !! "edges" attribute of the depth axis, one more than the levels [m]
  logical, optional, intent(in) :: positive_up !< If true, the depth axis is labeled as positive up
  logical, optional, intent(in) :: with_time !< If true, the variables have a time axis with a single record at
                                           !! time 0, as is needed to read them as time-varying fields
  real, optional,   intent(in) :: fill_value !< The value of the _FillValue attribute, if it is to differ from
                                           !! missing, which is then only the missing_value attribute [A]
  character(len=*), optional, intent(in) :: missing_attrs !< Which attributes give the missing value: "both" (the
                                           !! default), "_FillValue" or "missing_value"
  character(len=*), optional, intent(in) :: units !< The units attribute of the variables, "various" by default
  ! Local variables
  integer :: ncid, dim_x, dim_y, dim_z, dim_zi, dim_t ! The file and dimension identifiers
  integer :: var_x, var_y, var_z, var_zi, var_t ! The axis variable identifiers
  logical :: use_time ! True if there is a time axis
  logical :: put_fill, put_missing ! True if the _FillValue and missing_value attributes are written
  real :: fill ! The value of the _FillValue attribute [A]
  character(len=40) :: attrs ! Which attributes give the missing value
  integer :: var_f(size(names)) ! The identifiers of the variables
  integer :: n ! A variable index

  use_time = .false. ; if (present(with_time)) use_time = with_time
  fill = missing ; if (present(fill_value)) fill = fill_value
  attrs = "both" ; if (present(missing_attrs)) attrs = missing_attrs
  select case (trim(attrs))
    case ("both") ; put_fill = .true. ; put_missing = .true.
    case ("_FillValue") ; put_fill = .true. ; put_missing = .false.
    case ("missing_value") ; put_fill = .false. ; put_missing = .true.
    case default
      call MOM_error(FATAL, "write_lonlatz_file: "//trim(filename)//": unknown missing_attrs "//trim(attrs))
  end select
  if (present(z_edges)) then ; if (size(z_edges) /= size(z) + 1) &
    call MOM_error(FATAL, "write_lonlatz_file: "//trim(filename)//": z_edges must have one more value than z")
  endif
  call nc_check(nf90_create(filename, NF90_CLOBBER, ncid), context=filename)
  call nc_check(nf90_def_dim(ncid, "lon", size(lon), dim_x), context=filename)
  call nc_check(nf90_def_dim(ncid, "lat", size(lat), dim_y), context=filename)
  call nc_check(nf90_def_dim(ncid, "z", size(z), dim_z), context=filename)
  if (use_time) then
    call nc_check(nf90_def_dim(ncid, "Time", NF90_UNLIMITED, dim_t), context=filename)
    call nc_check(nf90_def_var(ncid, "Time", NF90_DOUBLE, [dim_t], var_t), context=filename)
    call nc_check(nf90_put_att(ncid, var_t, "cartesian_axis", "T"), context=filename)
    call nc_check(nf90_put_att(ncid, var_t, "units", "days since 2001-01-01 00:00:00"), context=filename)
    call nc_check(nf90_put_att(ncid, var_t, "calendar", "gregorian"), context=filename)
  endif
  call nc_check(nf90_def_var(ncid, "lon", NF90_DOUBLE, [dim_x], var_x), context=filename)
  call nc_check(nf90_put_att(ncid, var_x, "cartesian_axis", "X"), context=filename)
  call nc_check(nf90_put_att(ncid, var_x, "units", "degrees_E"), context=filename)
  call nc_check(nf90_def_var(ncid, "lat", NF90_DOUBLE, [dim_y], var_y), context=filename)
  call nc_check(nf90_put_att(ncid, var_y, "cartesian_axis", "Y"), context=filename)
  call nc_check(nf90_put_att(ncid, var_y, "units", "degrees_N"), context=filename)
  call nc_check(nf90_def_var(ncid, "z", NF90_DOUBLE, [dim_z], var_z), context=filename)
  call nc_check(nf90_put_att(ncid, var_z, "cartesian_axis", "Z"), context=filename)
  call nc_check(nf90_put_att(ncid, var_z, "units", "m"), context=filename)
  if (present(positive_up)) then
    if (positive_up) then
      call nc_check(nf90_put_att(ncid, var_z, "positive", "up"), context=filename)
    else
      call nc_check(nf90_put_att(ncid, var_z, "positive", "down"), context=filename)
    endif
  else
    call nc_check(nf90_put_att(ncid, var_z, "positive", "down"), context=filename)
  endif
  if (present(z_edges)) then
    call nc_check(nf90_def_dim(ncid, "zi", size(z_edges), dim_zi), context=filename)
    call nc_check(nf90_def_var(ncid, "zi", NF90_DOUBLE, [dim_zi], var_zi), context=filename)
    call nc_check(nf90_put_att(ncid, var_zi, "units", "m"), context=filename)
    call nc_check(nf90_put_att(ncid, var_z, "edges", "zi"), context=filename)
  endif
  do n=1,size(names)
    if (use_time) then
      call nc_check(nf90_def_var(ncid, trim(names(n)), NF90_DOUBLE, [dim_x, dim_y, dim_z, dim_t], var_f(n)), &
                    context=trim(filename)//": "//trim(names(n)))
    else
      call nc_check(nf90_def_var(ncid, trim(names(n)), NF90_DOUBLE, [dim_x, dim_y, dim_z], var_f(n)), context=filename)
    endif
    if (present(units)) then
      call nc_check(nf90_put_att(ncid, var_f(n), "units", units), context=trim(filename)//": "//trim(names(n)))
    else
      call nc_check(nf90_put_att(ncid, var_f(n), "units", "various"), context=trim(filename)//": "//trim(names(n)))
    endif
    if (put_fill) &
      call nc_check(nf90_put_att(ncid, var_f(n), "_FillValue", fill), context=trim(filename)//": "//trim(names(n)))
    if (put_missing) call nc_check(nf90_put_att(ncid, var_f(n), "missing_value", missing), &
                                   context=trim(filename)//": "//trim(names(n)))
  enddo
  call nc_check(nf90_enddef(ncid), context=filename)
  call nc_check(nf90_put_var(ncid, var_x, lon), context=filename)
  call nc_check(nf90_put_var(ncid, var_y, lat), context=filename)
  call nc_check(nf90_put_var(ncid, var_z, z), context=filename)
  if (present(z_edges)) call nc_check(nf90_put_var(ncid, var_zi, z_edges), context=filename)
  if (use_time) call nc_check(nf90_put_var(ncid, var_t, [0.0]), context=filename)
  do n=1,size(names)
    if (use_time) then
      call nc_check(nf90_put_var(ncid, var_f(n), reshape(data(:,:,:,n), [size(lon), size(lat), size(z), 1])), &
                    context=trim(filename)//": "//trim(names(n)))
    else
      call nc_check(nf90_put_var(ncid, var_f(n), data(:,:,:,n)), context=filename)
    endif
  enddo
  call nc_check(nf90_close(ncid), context=filename)
end subroutine write_lonlatz_file

!> Write a file with 2-d variables on a longitude and latitude grid.
subroutine write_lonlat_file(filename, lon, lat, names, data, units)
  character(len=*), intent(in) :: filename !< The name of the file to write
  real,             intent(in) :: lon(:)   !< The longitudes of the data [degrees_E]
  real,             intent(in) :: lat(:)   !< The latitudes of the data [degrees_N]
  character(len=*), intent(in) :: names(:) !< The names of the variables
  real,             intent(in) :: data(:,:,:) !< The values of the variables, indexed by longitude, latitude
                                           !! and variable [A]
  character(len=*), optional, intent(in) :: units !< The units attribute of the variables, "various" by default
  ! Local variables
  integer :: ncid, dim_x, dim_y, var_x, var_y ! The file, dimension and axis variable identifiers
  integer :: var_f(size(names)) ! The identifiers of the variables
  integer :: n ! A variable index

  call nc_check(nf90_create(filename, NF90_CLOBBER, ncid), context=filename)
  call nc_check(nf90_def_dim(ncid, "lon", size(lon), dim_x), context=filename)
  call nc_check(nf90_def_dim(ncid, "lat", size(lat), dim_y), context=filename)
  call nc_check(nf90_def_var(ncid, "lon", NF90_DOUBLE, [dim_x], var_x), context=filename)
  call nc_check(nf90_put_att(ncid, var_x, "cartesian_axis", "X"), context=filename)
  call nc_check(nf90_put_att(ncid, var_x, "units", "degrees_E"), context=filename)
  call nc_check(nf90_def_var(ncid, "lat", NF90_DOUBLE, [dim_y], var_y), context=filename)
  call nc_check(nf90_put_att(ncid, var_y, "cartesian_axis", "Y"), context=filename)
  call nc_check(nf90_put_att(ncid, var_y, "units", "degrees_N"), context=filename)
  do n=1,size(names)
    call nc_check(nf90_def_var(ncid, trim(names(n)), NF90_DOUBLE, [dim_x, dim_y], var_f(n)), &
                  context=trim(filename)//": "//trim(names(n)))
    if (present(units)) then
      call nc_check(nf90_put_att(ncid, var_f(n), "units", units), context=trim(filename)//": "//trim(names(n)))
    else
      call nc_check(nf90_put_att(ncid, var_f(n), "units", "various"), context=trim(filename)//": "//trim(names(n)))
    endif
  enddo
  call nc_check(nf90_enddef(ncid), context=filename)
  call nc_check(nf90_put_var(ncid, var_x, lon), context=filename)
  call nc_check(nf90_put_var(ncid, var_y, lat), context=filename)
  do n=1,size(names)
    call nc_check(nf90_put_var(ncid, var_f(n), data(:,:,n)), context=filename)
  enddo
  call nc_check(nf90_close(ncid), context=filename)
end subroutine write_lonlat_file

!> Write a file with 1-d variables that are all on the same axis, such as profiles or lists of interface depths.
subroutine write_profile_file(filename, axis, names, data, units)
  character(len=*), intent(in) :: filename !< The name of the file to write
  real,             intent(in) :: axis(:)  !< The values on the axis of the variables [m]
  character(len=*), intent(in) :: names(:) !< The names of the variables
  real,             intent(in) :: data(:,:) !< The values of the variables, indexed by axis position and
                                           !! variable [A]
  character(len=*), optional, intent(in) :: units !< The units attribute of the variables, "various" by default
  ! Local variables
  integer :: ncid, dim_z, var_z ! The file, dimension and axis variable identifiers
  integer :: var_f(size(names)) ! The identifiers of the variables
  integer :: n ! A variable index

  call nc_check(nf90_create(filename, NF90_CLOBBER, ncid), context=filename)
  call nc_check(nf90_def_dim(ncid, "z", size(axis), dim_z), context=filename)
  call nc_check(nf90_def_var(ncid, "z", NF90_DOUBLE, [dim_z], var_z), context=filename)
  call nc_check(nf90_put_att(ncid, var_z, "cartesian_axis", "Z"), context=filename)
  call nc_check(nf90_put_att(ncid, var_z, "units", "m"), context=filename)
  do n=1,size(names)
    call nc_check(nf90_def_var(ncid, trim(names(n)), NF90_DOUBLE, [dim_z], var_f(n)), &
                  context=trim(filename)//": "//trim(names(n)))
    if (present(units)) then
      call nc_check(nf90_put_att(ncid, var_f(n), "units", units), context=trim(filename)//": "//trim(names(n)))
    else
      call nc_check(nf90_put_att(ncid, var_f(n), "units", "various"), context=trim(filename)//": "//trim(names(n)))
    endif
  enddo
  call nc_check(nf90_enddef(ncid), context=filename)
  call nc_check(nf90_put_var(ncid, var_z, axis), context=filename)
  do n=1,size(names)
    call nc_check(nf90_put_var(ncid, var_f(n), data(:,n)), context=filename)
  enddo
  call nc_check(nf90_close(ncid), context=filename)
end subroutine write_profile_file

end module MOM_init_test_files
