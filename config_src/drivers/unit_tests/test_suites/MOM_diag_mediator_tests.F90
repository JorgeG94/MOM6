! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics mediator, which registers and posts the diagnostics of the model.
!!
!! The driver that runs these tests requests (in its diag_table) every diagnostic that the tests register, so
!! that they all get positive ids, and does not request the ones named "unrequested", which get the id -1.  FMS
!! stops a program that registers a requested diagnostic twice and the diagnostic axes can only be set up once,
!! so each diagnostic is registered by only one test.
!!
!! The output test posts a set of diagnostics, shuts down the diagnostic manager (as the model does at the end
!! of a run) and reads the output file back with the netCDF library, so that it can check the values that were
!! written.  The diagnostics are not time averaged in the diag_table, so each is written once, at the time of
!! the last post, which has to be that of the end of the first output interval (2 days after the base time of
!! the diag_table, as FMS has no calendar in these tests).  The test after it reads the same file again, for a
!! diagnostic that an earlier test registered from a variable description and posted at the same time.
module MOM_diag_mediator_tests

use MOM_diag_mediator, only : register_diag_field, register_scalar_field, register_static_field, post_data
use MOM_diag_mediator, only : enable_averaging, enable_averages, disable_averaging, query_averaging_enabled
use MOM_diag_mediator, only : get_diag_time_end, diag_mediator_end, diag_mediator_close_registration
use MOM_diag_mediator, only : post_product_u, post_product_v, post_product_sum_u, post_product_sum_v
use MOM_diag_manager_infra, only : diag_manager_set_time_end_infra
use MOM_diag_mediator, only : MOM_diag_send_complete, post_data_3d_by_column, post_data_3d_final, post_data_3d_by_point
use MOM_diag_mediator, only : diag_set_state_ptrs, diag_update_remap_grids, diag_grid_storage
use MOM_diag_mediator, only : diag_grid_storage_init, diag_grid_storage_end, diag_copy_diag_to_storage
use MOM_diag_mediator, only : diag_copy_storage_to_diag, diag_save_grids, diag_restore_grids
use MOM_diag_mediator, only : found_in_diagtable, ocean_register_diag, register_cell_measure
use MOM_diag_mediator, only : diag_get_volume_cell_measure_dm_id, diag_associate_volume_cell_measure
use MOM_diag_mediator, only : diag_register_area_ids, set_diag_mediator_grid, diag_mediator_set_OBC_info
use MOM_diag_mediator, only : diag_axis_init, define_axes_group, axes_grp, diag_ctrl, safe_alloc_ptr
use MOM_diag_mediator, only : safe_alloc_alloc
use MOM_io, only : vardesc, var_desc
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail
use MOM_time_manager, only : set_time, time_type, get_time, operator(==)
use MOM_variables, only : thermo_var_ptrs
use netcdf, only : nf90_open, nf90_close, nf90_inq_varid, nf90_inquire_variable, nf90_inquire_dimension
use netcdf, only : nf90_get_var, nf90_noerr, nf90_nowrite, nf90_get_att
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, read_var, check_var, post_secs, missing

real, parameter :: missing = 1.0e20 !< The missing value in the diagnostic files, DIAG_MISVAL by default [a]
integer, parameter :: post_secs = 172800 !< The time of the posts, which is the end of the first output
                                         !! interval of the diag_table [s]

real, allocatable, target, save :: h_state(:,:,:) !< Thicknesses used for the diagnostics [H ~> m or kg m-2]
real, allocatable, target, save :: h_var(:,:,:) !< Thicknesses that vary in both horizontal directions, used for
                                                !! the horizontal averages [H ~> m or kg m-2]
type(thermo_var_ptrs), target, save :: tv_state !< A thermodynamic state with no fields, only for the diagnostics

contains

!> Collect the tests of the diagnostics mediator
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("register on every axis", test_register_axes), &
      new_unittest("register other kinds of diagnostics", test_register_other), &
      new_unittest("register from a variable description", test_vardesc_register), &
      new_unittest("averaging controls", test_averaging), &
      new_unittest("state and grid helpers", test_state_helpers), &
      new_unittest("written output", test_output), &
      new_unittest("output of a variable description", test_vardesc_output) &
      ]
end subroutine collect_tests

!> Point the diagnostics at a state with the given uniform layer thickness, as the model does with
!! diag_set_state_ptrs.  The state is kept for the later tests, which need it for averaging and downsampling.
subroutine set_state(fx, h_m)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  real,                    intent(in) :: h_m !< The thickness of each layer [m]

  if (.not.allocated(h_state)) allocate(h_state(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke))
  h_state(:,:,:) = h_m * fx%GV%m_to_H
  call diag_set_state_ptrs(h_state, tv_state, fx%diag)
end subroutine set_state

!> The number of variants (aliases and vertical coordinates) that a diagnostic has in the diag_mediator
integer function count_variants(diag, id) result(n)
  type(diag_ctrl), intent(in) :: diag !< The diagnostic control structure
  integer,         intent(in) :: id   !< The id of the diagnostic

  n = 1
  if (associated(diag%diags(id)%next)) then
    n = n + 1
    if (associated(diag%diags(id)%next%next)) n = n + 1
  endif
end function count_variants

!> Registering on each of the 12 standard sets of axes gives positive ids for the diagnostics requested by the
!! driver, with the options that are given, and -1 for one that was not requested.  The cell method and
!! conversion factor and the aliases are recorded for the diagnostics.
subroutine test_register_axes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  integer :: id, id_xy ! Diagnostic ids

  call test_fixture_init(fx, "diagmed_axes")
  call set_state(fx, 200.0)

  ! A layer diagnostic at tracer points, with an alias, standard names and a conversion.  The alias and the
  ! horizontal average of both are separate diagnostics, so four are requested.
  id = register_diag_field('ocean_model', 'dmr_TL', fx%diag%axesTL, fx%Time, 'Layer field', 'm s-1', &
                           standard_name='sea_water_x_velocity', cmor_field_name='dmr_TL_c', &
                           cmor_long_name='CMOR long name', cmor_units='1', &
                           cmor_standard_name='cmor_standard_name', conversion=3.0, range=[-1.0e3, 1.0e3], &
                           missing_value=-1.0e10, verbose=.false., do_not_log=.true., &
                           mask_variant=.false., tile_count=1)
  call check(error, id > 0, more="a requested diagnostic on the tracer-layer axes has a positive id")
  if (id > 0) then
    call check(error, count_variants(fx%diag, id), 2, more="the native diagnostic and its CMOR alias are registered")
    call check_real(error, fx%diag%diags(id)%conversion_factor, 3.0, more="conversion factor of the native one")
    call check(error, fx%diag%diags(id)%fms_xyave_diag_id > 0, more="the horizontal average is registered")
    call check(error, fx%diag%diags(id)%xyz_method, 333, &
               more="mean cell methods in x, y and z on tracer-layer axes give method 333")
    call check(error, fx%diag%diags(id)%v_extensive, .false., more="intensive by default")
  endif

  id = register_diag_field('ocean_model', 'dmr_BL', fx%diag%axesBL, fx%Time, 'Layer field at q points', 'm', &
                           cell_methods='area:mean')
  call check(error, id > 0, more="a requested diagnostic on the q-layer axes has a positive id")
  if (id > 0) call check(error, fx%diag%diags(id)%fms_xyave_diag_id < 0, &
                         more="q points have no horizontal average")

  ! Cell methods set in each direction, with the field vertically extensive.
  id = register_diag_field('ocean_model', 'dmr_CuL', fx%diag%axesCuL, fx%Time, 'Extensive u field', 'm3 s-1', &
                           x_cell_method='sum', y_cell_method='sum', v_extensive=.true., conversion=0.5)
  call check(error, id > 0, more="a requested diagnostic on the u-layer axes has a positive id")
  if (id > 0) then
    call check(error, fx%diag%diags(id)%xyz_method, 222, more="sum cell methods in x, y and z give method 222")
    call check(error, fx%diag%diags(id)%v_extensive, .true., more="the vertically extensive flag is recorded")
  endif
  id = register_diag_field('ocean_model', 'dmr_CvL', fx%diag%axesCvL, fx%Time, 'Point v field', 'm s-1', &
                           x_cell_method='point', y_cell_method='mean', v_cell_method='point')
  call check(error, id > 0, more="a requested diagnostic on the v-layer axes has a positive id")
  if (id > 0) call check(error, fx%diag%diags(id)%xyz_method, 131, &
                         more="point in x, mean in y and point in z give method 131")

  id = register_diag_field('ocean_model', 'dmr_Ti', fx%diag%axesTi, fx%Time, 'Interface field', 'm', &
                           interp_method='none')
  call check(error, id > 0, more="a requested diagnostic on the tracer-interface axes has a positive id")
  id = register_diag_field('ocean_model', 'dmr_Bi', fx%diag%axesBi, fx%Time, 'Interface field at q points', 'm')
  call check(error, id > 0, more="a requested diagnostic on the q-interface axes has a positive id")
  id = register_diag_field('ocean_model', 'dmr_Cui', fx%diag%axesCui, fx%Time, 'Interface field at u points', 'm')
  call check(error, id > 0, more="a requested diagnostic on the u-interface axes has a positive id")
  id = register_diag_field('ocean_model', 'dmr_Cvi', fx%diag%axesCvi, fx%Time, 'Interface field at v points', 'm')
  call check(error, id > 0, more="a requested diagnostic on the v-interface axes has a positive id")

  id = register_diag_field('ocean_model', 'dmr_T1', fx%diag%axesT1, fx%Time, '2-d field', 'm')
  call check(error, id > 0, more="a requested 2-d diagnostic at tracer points has a positive id")
  id = register_diag_field('ocean_model', 'dmr_B1', fx%diag%axesB1, fx%Time, '2-d field at q points', 'm', &
                           cell_methods='')
  call check(error, id > 0, more="a requested 2-d diagnostic at q points has a positive id")
  id = register_diag_field('ocean_model', 'dmr_Cu1', fx%diag%axesCu1, fx%Time, '2-d field at u points', 'm')
  call check(error, id > 0, more="a requested 2-d diagnostic at u points has a positive id")
  id = register_diag_field('ocean_model', 'dmr_Cv1', fx%diag%axesCv1, fx%Time, '2-d field at v points', 'm')
  call check(error, id > 0, more="a requested 2-d diagnostic at v points has a positive id")

  ! A diagnostic on the vertical axis alone.
  id = register_diag_field('ocean_model', 'dmr_ZL', fx%diag%axesZL, fx%Time, 'Profile', 'm')
  call check(error, id > 0, more="a requested profile on the layer axis has a positive id")

  ! Diagnostics that are not requested are not registered with the diagnostic manager.
  id = register_diag_field('ocean_model', 'dmr_unrequested', fx%diag%axesTL, fx%Time, 'Not requested', 'm')
  call check(error, id, -1, more="a diagnostic that is not requested has the id -1")
  id_xy = register_diag_field('ocean_model', 'dmr_unrequested_2', fx%diag%axesT1, fx%Time, 'Not requested', 'm', &
                              cmor_field_name='dmr_unrequested_2_c')
  call check(error, id_xy, -1, more="neither a diagnostic nor its alias that are not requested are registered")

  call test_fixture_end(fx)
end subroutine test_register_axes

!> Scalar and static diagnostics, diagnostics described by a vardesc, a diagnostic that is looked for in the
!! diag_table, and the cell measures, are registered with the ids and states that are expected.
subroutine test_register_other(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(vardesc) :: vd ! A variable description
  integer :: id, id2, id_area_t, id_area_q, n, m ! Diagnostic ids and loop indices
  character(len=8) :: hor_grids(8) ! The horizontal grid codes for a variable description
  character(len=2) :: z_grids(3) ! The vertical grid codes
  character(len=24) :: vname ! The name of a variable
  type(axes_grp) :: plain_axes ! Axes defined in the test without cell methods

  call test_fixture_init(fx, "diagmed_other")

  id = register_scalar_field('ocean_model', 'dmr_scalar', fx%Time, fx%diag, 'A scalar', 'm', &
                             standard_name='scalar_std', cmor_field_name='dmr_scalar_c', conversion=2.0, &
                             missing_value=-1.0e10, range=[-1.0, 1.0], do_not_log=.true.)
  call check(error, id > 0, more="a requested scalar has a positive id")
  if (id > 0) then
    call check(error, count_variants(fx%diag, id), 2, more="the scalar and its CMOR alias are registered")
    call check_real(error, fx%diag%diags(id)%conversion_factor, 2.0, more="scalar conversion factor")
  endif
  ! A scalar whose alias is requested but not its own name is registered through the alias only.
  id = register_scalar_field('ocean_model', 'dmr_scalar_alias_only', fx%Time, fx%diag, 'A scalar', 'm', &
                             cmor_field_name='dmr_scalar_alias_only_c')
  call check(error, id > 0, more="a scalar whose alias is requested has a positive id")
  if (id > 0) call check(error, count_variants(fx%diag, id), 1, more="only the alias of the scalar is registered")
  id = register_scalar_field('ocean_model', 'dmr_scalar_axes', fx%diag%axesNull, fx%Time, 'A scalar', 'm')
  call check(error, id > 0, more="a requested scalar registered with the null axes has a positive id")
  id = register_scalar_field('ocean_model', 'dmr_scalar_unrequested', fx%Time, fx%diag, 'A scalar', 'm', &
                             cmor_field_name='dmr_scalar_unrequested_c')
  call check(error, id, -1, more="a scalar that is not requested has the id -1")

  id = register_static_field('ocean_model', 'dmr_static', fx%diag%axesT1, 'A static field', 'm', &
                             standard_name='static_std', cmor_field_name='dmr_static_c', &
                             cmor_long_name='CMOR static', cmor_units='1', cmor_standard_name='cmor_static', &
                             x_cell_method='mean', y_cell_method='mean', area_cell_method='mean', &
                             conversion=4.0, missing_value=-1.0e10, range=[-1.0, 1.0], mask_variant=.false., &
                             do_not_log=.true., interp_method='none', tile_count=1)
  call check(error, id > 0, more="a requested static field has a positive id")
  if (id > 0) call check(error, count_variants(fx%diag, id), 2, more="the static field and its alias")
  id = register_static_field('ocean_model', 'dmr_static_alias_only', fx%diag%axesT1, 'A static field', 'm', &
                             cmor_field_name='dmr_static_alias_only_c')
  call check(error, id > 0, more="a static field whose alias is requested has a positive id")
  if (id > 0) call check(error, count_variants(fx%diag, id), 1, more="only the alias of the static field")
  id = register_static_field('ocean_model', 'dmr_static_unrequested', fx%diag%axesT1, 'A static field', 'm')
  call check(error, id, -1, more="a static field that is not requested has the id -1")

  ! A diagnostic that the diag_table is searched for, as for obsolete diagnostics, and one that is not there.
  call check(error, found_in_diagtable(fx%diag, 'dmr_obsolete'), .true., more="a requested name is found")
  call check(error, found_in_diagtable(fx%diag, 'dmr_not_found'), .false., more="a name that is not requested")

  ! Variable descriptions on each combination of horizontal and vertical staggering, which select the axes of
  ! the diagnostic.  None of these names is requested, so this only checks that each of the combinations is
  ! accepted.  test_vardesc_register registers one that is requested, which checks that the name in the
  ! description is the one that is registered.  (A horizontal grid "z" cannot be reached, as var_desc does not
  ! accept it.)
  hor_grids = [character(len=8) :: 'q', 'h', 'u', 'v', 'Bu', 'T', 'Cu', 'Cv']
  z_grids = [character(len=2) :: 'L', 'i', '1']
  do m=1,3 ; do n=1,8
    vname = 'dmr_vd_'//trim(hor_grids(n))//'_'//trim(z_grids(m))
    vd = var_desc(trim(vname), 'm', 'A variable', hor_grid=trim(hor_grids(n)), z_grid=trim(z_grids(m)))
    id = ocean_register_diag(vd, fx%G, fx%diag, fx%Time)
  enddo ; enddo

  ! The volume of the cells is registered as the cell measure of layer fields, and the areas of the cells
  ! are attached to the axes of the fields at tracer points and at q points.
  call register_cell_measure(fx%G, fx%diag, fx%Time)
  id = diag_get_volume_cell_measure_dm_id(fx%diag)
  call check(error, id > 0, more="the cell volume is registered")
  if (id > 0) call check(error, fx%diag%axesTL%id_volume, fx%diag%diags(id)%fms_diag_id, &
                         more="the volume is the cell measure of the tracer-layer axes")
  call diag_associate_volume_cell_measure(fx%diag, -1)
  call check(error, diag_get_volume_cell_measure_dm_id(fx%diag), id, more="an unregistered measure is ignored")

  id_area_t = register_static_field('ocean_model', 'dmr_area_t', fx%diag%axesT1, 'Area of cells', 'm2')
  id_area_q = register_static_field('ocean_model', 'dmr_area_q', fx%diag%axesB1, 'Area of cells at q', 'm2')
  call check(error, (id_area_t > 0) .and. (id_area_q > 0), more="the area diagnostics are registered")
  if ((id_area_t > 0) .and. (id_area_q > 0)) then
    call diag_register_area_ids(fx%diag, id_area_t, id_area_q)
    call check(error, fx%diag%axesT1%id_area, fx%diag%diags(id_area_t)%fms_diag_id, &
               more="area at tracer points attached to 2-d axes")
    call check(error, fx%diag%axesTi%id_area, fx%diag%diags(id_area_t)%fms_diag_id, &
               more="area at tracer points attached to interface axes")
    call check(error, fx%diag%axesBL%id_area, fx%diag%diags(id_area_q)%fms_diag_id, &
               more="area at q points attached to layer axes")
  endif
  ! Diagnostics on these axes are now registered with the cell measures.
  id2 = register_diag_field('ocean_model', 'dmr_with_measures_TL', fx%diag%axesTL, fx%Time, 'Layer field', 'm')
  call check(error, id2 > 0, more="a diagnostic with area and volume has a positive id")
  id2 = register_diag_field('ocean_model', 'dmr_with_measures_B1', fx%diag%axesB1, fx%Time, 'Field at q', 'm')
  call check(error, id2 > 0, more="a diagnostic at q points with area has a positive id")
  id2 = register_diag_field('ocean_model', 'dmr_with_measures_BL', fx%diag%axesBL, fx%Time, 'Layer field at q', &
                            'm', interp_method='none')
  call check(error, id2 > 0, more="a diagnostic with an interpolation method and area has a positive id")

  ! Axes that are defined without cell methods have none, and an identifying string from their handles.
  call define_axes_group(fx%diag, [fx%diag%axesT1%handles(1), fx%diag%axesT1%handles(2)], plain_axes, &
                         is_h_point=.true.)
  call check(error, len_trim(plain_axes%x_cell_method) + len_trim(plain_axes%y_cell_method), 0, &
             more="axes defined without cell methods have none")
  call check(error, plain_axes%rank, 2, more="the rank of axes defined from two handles")
  call check(error, plain_axes%id == fx%diag%axesT1%id, .true., more="the same handles give the same identifier")

  call test_fixture_end(fx)
end subroutine test_register_other

!> A diagnostic that is described by a vardesc and requested in the diag_table is registered with the name in
!! the description, so it gets a positive id, and is posted for test_vardesc_output to read back.
!!
!! ocean_register_diag does not get the name from the description (its call to query_vardesc has no name
!! argument), so it registers whatever is left in its unset local string, and the requested name gets the id -1
!! (#227).  With gfortran -O0 that string holds "var_desc", left on the stack by the call to var_desc just
!! before, in every call.  It cannot be the requested name unless the stack happens to hold a copy of that name
!! padded with blanks to 64 characters, so this check fails every time until the source is fixed.
subroutine test_vardesc_register(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(vardesc) :: vd ! A variable description
  real, allocatable :: field(:,:) ! A field at v points, in MKS units as the conversion is 1 [a]
  integer :: id, i, j ! A diagnostic id and indices

  call test_fixture_init(fx, "diagmed_vardesc")
  vd = var_desc('dmr_vd_req', 'm', 'A requested variable', hor_grid='Cv', z_grid='1')
  id = ocean_register_diag(vd, fx%G, fx%diag, fx%Time)
  call check(error, id > 0, more="a requested diagnostic described by a vardesc is registered with the name " // &
             "in the description, so its id is positive (#227)")
  if (id > 0) then
    allocate(field(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB))
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied ; field(i,j) = fval(i, j, 0, 960.0) ; enddo ; enddo
    call enable_averaging(86400.0, set_time(post_secs), fx%diag)
    call post_data(id, field, fx%diag)
    call disable_averaging(fx%diag)
  endif
  call test_fixture_end(fx)
end subroutine test_vardesc_register

!> The diagnostic that test_vardesc_register posted is written with its values at the interior points and the
!! missing value of the diagnostics (DIAG_MISVAL) at the walls.  ocean_register_diag registers the wrong name
!! (see test_vardesc_register), and also gives the hard-coded missing value -1.0e34 in place of the one that the
!! diag_mediator uses for every other diagnostic (#227).
subroutine test_vardesc_output(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: expect2(:,:) ! The values to expect in the file [a]
  real :: misval ! The missing_value attribute of the diagnostic [a]
  integer :: ncid, vid, ierr ! The netCDF file handle, a variable id and an error code
  integer :: is, ie, jsB, jeB ! Index ranges of the interior v points

  call test_fixture_init(fx, "diagmed_vardesc_out")
  is = fx%G%isc ; ie = fx%G%iec ; jsB = fx%G%JscB ; jeB = fx%G%JecB
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr /= nf90_noerr) then
    call test_fixture_end(fx)
    return
  endif
  misval = 0.0
  ierr = nf90_inq_varid(ncid, "dmr_vd_req", vid)
  if (ierr == nf90_noerr) ierr = nf90_get_att(ncid, vid, "missing_value", misval)
  call check(error, ierr == nf90_noerr, more="a requested diagnostic described by a vardesc is in the file " // &
             "(#227)")
  call check(error, abs(misval - missing) <= 1.0e-6*missing, more="the missing value of a diagnostic " // &
             "described by a vardesc is that of the other diagnostics (#227)")
  allocate(expect2(1:ie-is+1, 1:jeB-jsB+1))
  call fill_exp2(expect2, is, jsB, 960.0, fx%G%mask2dCv)
  call check_var(error, ncid, "dmr_vd_req", reshape(expect2, [size(expect2,1), size(expect2,2), 1]))
  ierr = nf90_close(ncid)
  call test_fixture_end(fx)
end subroutine test_vardesc_output

!> The controls for the averaging report what they have been set to, and posting is only enabled between
!! enabling and disabling the averaging.
subroutine test_averaging(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(time_type) :: t_end, t_got ! The end time given and the end time that is returned
  real :: dt_got ! The time interval that is returned [s]
  integer :: s1, d1, s2, d2 ! The seconds and days of the two times

  call test_fixture_init(fx, "diagmed_averaging")
  call disable_averaging(fx%diag)
  call check(error, query_averaging_enabled(fx%diag), .false., more="averaging is off to begin with")

  t_end = set_time(3600, 10)
  call enable_averaging(1800.0, t_end, fx%diag)
  call check(error, query_averaging_enabled(fx%diag, dt_got, t_got), .true., more="averaging is enabled")
  call check_real(error, dt_got, 1800.0, more="time interval [s]")
  call get_time(t_got, s1, d1) ; call get_time(t_end, s2, d2)
  call check(error, (s1 == s2) .and. (d1 == d2), more="the end time is recorded")
  call check(error, get_diag_time_end(fx%diag) == t_end, more="the end time that diagnostics outside of MOM6 use")

  call disable_averaging(fx%diag)
  call check(error, query_averaging_enabled(fx%diag, dt_got), .false., more="averaging is disabled")
  call check_real(error, dt_got, 0.0, more="no time interval when disabled [s]")

  ! The interval in model time units is converted to seconds with the given factor, or by the unit scaling.
  call enable_averages(2.0, t_end, fx%diag, T_to_s=900.0)
  call check(error, query_averaging_enabled(fx%diag, dt_got), .true., more="enable_averages enables averaging")
  call check_real(error, dt_got, 1800.0, more="interval with an explicit conversion [s]")
  call enable_averages(2.0 * fx%US%s_to_T, t_end, fx%diag)
  call check(error, query_averaging_enabled(fx%diag, dt_got), .true., more="averaging is still enabled")
  call check_real(error, dt_got, 2.0, more="interval converted with the unit scaling [s]", thr=1.0e-12)
  call disable_averaging(fx%diag)

  call test_fixture_end(fx)
end subroutine test_averaging

!> The helpers that give the diagnostics their grid, open boundary and state information, and the storage of
!! the diagnostic grids (which does nothing without remapped vertical coordinates), do what they document.
subroutine test_state_helpers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(diag_grid_storage) :: storage ! A copy of the diagnostic grids
  integer, allocatable :: obc_u(:,:), obc_v(:,:) ! The open boundary indicators at u and v points
  real, allocatable :: h_copy(:,:,:) ! A copy of the thicknesses [H ~> m or kg m-2]
  integer :: saved(8) ! The index ranges of the diagnostics, which are restored for the later tests

  call test_fixture_init(fx, "diagmed_state")
  call set_state(fx, 200.0)
  call check(error, associated(fx%diag%h, h_state), more="the diagnostics point at the thicknesses")
  call check(error, associated(fx%diag%tv, tv_state), more="the diagnostics point at the thermodynamic state")

  ! The index ranges of the diagnostics are those of the computational domain within the data domain.  The
  ! fixture has already set them, so they are spoiled first to check that set_diag_mediator_grid sets them.
  saved = [fx%diag%is, fx%diag%ie, fx%diag%js, fx%diag%je, fx%diag%isd, fx%diag%ied, fx%diag%jsd, fx%diag%jed]
  fx%diag%is = -99 ; fx%diag%ie = -99 ; fx%diag%js = -99 ; fx%diag%je = -99
  fx%diag%isd = -99 ; fx%diag%ied = -99 ; fx%diag%jsd = -99 ; fx%diag%jed = -99
  call set_diag_mediator_grid(fx%G, fx%diag)
  call check(error, fx%diag%is, fx%G%isc - fx%G%isd + 1, more="start of the i-range")
  call check(error, fx%diag%ie, fx%G%iec - fx%G%isd + 1, more="end of the i-range")
  call check(error, fx%diag%js, fx%G%jsc - fx%G%jsd + 1, more="start of the j-range")
  call check(error, fx%diag%je, fx%G%jec - fx%G%jsd + 1, more="end of the j-range")
  call check(error, (fx%diag%isd == fx%G%isd) .and. (fx%diag%ied == fx%G%ied) .and. &
             (fx%diag%jsd == fx%G%jsd) .and. (fx%diag%jed == fx%G%jed), more="the data domain")
  fx%diag%is = saved(1) ; fx%diag%ie = saved(2) ; fx%diag%js = saved(3) ; fx%diag%je = saved(4)
  fx%diag%isd = saved(5) ; fx%diag%ied = saved(6) ; fx%diag%jsd = saved(7) ; fx%diag%jed = saved(8)

  ! Open boundary indicators are recorded as -1, 0 or 1 whatever the size of the segment index.
  allocate(obc_u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed), source=0)
  allocate(obc_v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB), source=0)
  obc_u(fx%G%isc, fx%G%jsc) = -3 ; obc_u(fx%G%iec, fx%G%jsc) = 7
  obc_v(fx%G%isc, fx%G%jsc) = 5 ; obc_v(fx%G%iec, fx%G%jec) = -2
  call diag_mediator_set_OBC_info(fx%G, obc_u, obc_v, fx%diag)
  call check(error, fx%diag%OBC_u(fx%G%isc, fx%G%jsc), -1, more="western OBC at a u point")
  call check(error, fx%diag%OBC_u(fx%G%iec, fx%G%jsc), 1, more="eastern OBC at a u point")
  call check(error, fx%diag%OBC_u(fx%G%isc, fx%G%jec), 0, more="no OBC at another u point")
  call check(error, fx%diag%OBC_v(fx%G%isc, fx%G%jsc), 1, more="northern OBC at a v point")
  call check(error, fx%diag%OBC_v(fx%G%iec, fx%G%jec), -1, more="southern OBC at a v point")
  call check(error, fx%diag%OBC_v(fx%G%isc, fx%G%jec), 0, more="no OBC at another v point")
  obc_u(:,:) = 0 ; obc_v(:,:) = 0
  call diag_mediator_set_OBC_info(fx%G, obc_u, obc_v, fx%diag)
  call check(error, (sum(abs(fx%diag%OBC_u)) == 0) .and. (sum(abs(fx%diag%OBC_v)) == 0), &
             more="the boundaries are cleared again")

  ! There are no remapped vertical coordinates in this program, so the grid storage and the updates of the
  ! diagnostic grids do not do anything, and do not change the thicknesses.  The thicknesses are passed
  ! intent(in) where they are arguments, but the diagnostics also hold a pointer to them (fx%diag%h), which
  ! diag_update_remap_grids could write through, so this checks that they are not changed.
  allocate(h_copy, source=h_state)
  call diag_grid_storage_init(storage, fx%G, fx%GV, fx%diag)
  call check(error, storage%num_diag_coords, 0, more="no diagnostic coordinates are stored")
  call diag_copy_diag_to_storage(storage, h_state, fx%diag)
  call diag_copy_storage_to_diag(fx%diag, storage)
  call check(error, fx%diag%diag_grid_overridden, .false., more="nothing to override without coordinates")
  call diag_save_grids(fx%diag)
  call diag_restore_grids(fx%diag)
  call diag_update_remap_grids(fx%diag)
  call diag_update_remap_grids(fx%diag, alt_h=h_state, update_intensive=.true., update_extensive=.true.)
  call diag_grid_storage_end(storage)
  call check_real_array(error, pack(h_state, .true.), pack(h_copy, .true.), more="thicknesses are not changed")

  ! The helper allocators keep what they are given.
  call test_safe_alloc(error)

  ! The list of available diagnostics (AVAILABLE_DIAGS_FILE, available_diags.000000 by default) is open while
  ! the diagnostics are registered, and closed once the registration is complete.
  call check(error, fx%diag%available_diag_doc_unit > 0, more="the list of available diagnostics is open")
  call diag_mediator_close_registration(fx%diag)
  call check(error, fx%diag%available_diag_doc_unit < 0, more="the list of available diagnostics is closed")

  call test_fixture_end(fx)
end subroutine test_state_helpers

!> The safe allocators allocate an unallocated array to the size that is asked for and leave one alone.
subroutine test_safe_alloc(error)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real, pointer :: p(:,:) => NULL() ! A pointer array [a]
  real, allocatable :: a(:,:,:) ! An allocatable array [a]

  call safe_alloc_ptr(p, 3, 2)
  call check(error, (size(p, 1) == 3) .and. (size(p, 2) == 2), more="a pointer array is allocated")
  p(:,:) = 4.0
  call safe_alloc_ptr(p, 5, 5)
  call check_real(error, p(2,2), 4.0, more="an allocated pointer array is left alone")
  call check(error, size(p, 1), 3, more="and keeps its size")
  deallocate(p)
  call safe_alloc_alloc(a, 0, 2, 1, 3, 4)
  call check(error, (lbound(a, 1) == 0) .and. (size(a, 1) == 3) .and. (lbound(a, 2) == 1) .and. (size(a, 2) == 3) &
             .and. (size(a, 3) == 4), more="an array is allocated with the bounds that are given")
end subroutine test_safe_alloc

!> A value that depends on the position, the layer and a base value, to fill the arrays that are posted [a]
real function fval(i, j, k, base)
  integer, intent(in) :: i    !< The i-index
  integer, intent(in) :: j    !< The j-index
  integer, intent(in) :: k    !< The layer or interface index
  real,    intent(in) :: base !< A base value that distinguishes the diagnostics [a]

  fval = base + 1000.0*real(k) + 10.0*real(j) + real(i)
end function fval

!> Diagnostics of every kind are posted and the output file that FMS writes when the diagnostics are closed is
!! read back.  Posting without averaging enabled does nothing, and everything else is written with the
!! conversion factor applied, and with masked points set to the missing value.  The posted arrays are not
!! changed by posting.  The values are posted in the internal scaled units of the model, so this checks that
!! they are written in MKS units, which also tests the dimensional rescaling when the driver sets it.
subroutine test_output(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: aTL(:,:,:), aBL(:,:,:), aCuL(:,:,:), aCvL(:,:,:) ! The layer fields [various]
  real, allocatable :: aTi(:,:,:), aBi(:,:,:), aCui(:,:,:), aCvi(:,:,:) ! The interface fields [various]
  real, allocatable :: aT1(:,:), aB1(:,:), aCu1(:,:), aCv1(:,:) ! The 2-d fields [various]
  real, allocatable :: aTL_copy(:,:,:), mask3(:,:,:), mask2(:,:), aT1c(:,:), mask2c(:,:), colm(:) ! Checks and more
  real, allocatable :: expect3(:,:,:), expect2(:,:), expect1(:) ! The values to expect in the file
  real, allocatable :: prod_a(:,:,:), prod_b(:,:,:) ! Fields whose products are posted [various]
  integer :: id_TL, id_BL, id_CuL, id_CvL, id_Ti, id_Bi, id_Cui, id_Cvi ! Diagnostic ids
  integer :: id_T1, id_B1, id_Cu1, id_Cv1, id_ZL, id_scalar, id_static, id_noop, id_conv, id_mask3, id_mask2
  integer :: id_c3(4), id_c2(3) ! Ids of the layer fields and 2-d fields that are posted on the computational domain
  real, allocatable :: aTLc(:,:,:), aBLc(:,:,:), aCuLc(:,:,:), aCvLc(:,:,:) ! Layer fields on the computational domain
  real, allocatable :: aB1c(:,:), aCu1c(:,:), aCv1c(:,:) ! 2-d fields on the computational domain [various]
  integer :: id_s1, id_pt, id_vf, id_zv ! More diagnostic ids
  integer :: id_piece, id_vext, id_T1c, id_pu, id_pv, id_psu, id_psv, id_custom, id_unreq, id_xyave
  integer :: i, j, k, is, ie, js, je, isB, ieB, jsB, jeB, nk ! Indices
  integer :: ncid, ierr ! The netCDF file handle and an error code
  type(time_type) :: t_post ! The time of the posts
  type(axes_grp) :: custom_axes ! An axes group that the mediator does not define
  integer :: id_zc ! A vertical axis made in the test
  real :: m_to_H, H_to_m, vel_to_LT, LT_to_vel, s_to_T, T_to_s ! Unit conversions

  call test_fixture_init(fx, "diagmed_output")
  nk = fx%GV%ke
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  isB = fx%G%IscB ; ieB = fx%G%IecB ; jsB = fx%G%JscB ; jeB = fx%G%JecB
  m_to_H = fx%GV%m_to_H ; H_to_m = fx%GV%H_to_m
  vel_to_LT = fx%US%m_s_to_L_T ; LT_to_vel = fx%US%L_T_to_m_s
  s_to_T = fx%US%s_to_T ; T_to_s = fx%US%T_to_s
  call set_state(fx, 200.0)
  t_post = set_time(post_secs)

  ! The posted arrays hold the values of the diagnostic in the internal units of the model, which are
  ! the MKS values times m_to_H and so on.  The conversion factors given in the registration are the inverses.
  allocate(aTL(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nk), aBL(fx%G%IsdB:fx%G%IedB, fx%G%JsdB:fx%G%JedB, nk))
  allocate(aCuL(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, nk), aCvL(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nk))
  allocate(aTi(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nk+1), aBi(fx%G%IsdB:fx%G%IedB, fx%G%JsdB:fx%G%JedB, nk+1))
  allocate(aCui(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, nk+1), aCvi(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nk+1))
  allocate(aT1(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), aB1(fx%G%IsdB:fx%G%IedB, fx%G%JsdB:fx%G%JedB))
  allocate(aCu1(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed), aCv1(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB))
  do k=1,nk ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    aTL(i,j,k) = fval(i, j, k, 100.0) * m_to_H
  enddo ; enddo ; enddo
  do k=1,nk ; do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%IsdB,fx%G%IedB
    aBL(i,j,k) = fval(i, j, k, 200.0) * s_to_T
  enddo ; enddo ; enddo
  do k=1,nk ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    aCuL(i,j,k) = fval(i, j, k, 300.0) * vel_to_LT
  enddo ; enddo ; enddo
  do k=1,nk ; do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    aCvL(i,j,k) = fval(i, j, k, 400.0) * vel_to_LT
  enddo ; enddo ; enddo
  do k=1,nk+1 ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    aTi(i,j,k) = fval(i, j, k, 500.0) * m_to_H
  enddo ; enddo ; enddo
  do k=1,nk+1 ; do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%IsdB,fx%G%IedB
    aBi(i,j,k) = fval(i, j, k, 600.0) * m_to_H
  enddo ; enddo ; enddo
  do k=1,nk+1 ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    aCui(i,j,k) = fval(i, j, k, 700.0) * m_to_H
  enddo ; enddo ; enddo
  do k=1,nk+1 ; do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    aCvi(i,j,k) = fval(i, j, k, 800.0) * m_to_H
  enddo ; enddo ; enddo
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied ; aT1(i,j) = fval(i, j, 0, 900.0) * m_to_H ; enddo ; enddo
  do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%IsdB,fx%G%IedB ; aB1(i,j) = fval(i, j, 0, 910.0) * m_to_H ; enddo ; enddo
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB ; aCu1(i,j) = fval(i, j, 0, 920.0) * m_to_H ; enddo ; enddo
  do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied ; aCv1(i,j) = fval(i, j, 0, 930.0) * m_to_H ; enddo ; enddo

  ! Register everything.  The conversions undo the scaling of the units.
  id_TL = register_diag_field('ocean_model', 'dmo_TL', fx%diag%axesTL, fx%Time, 'Layer field', 'm', &
                              conversion=H_to_m)
  id_xyave = fx%diag%diags(id_TL)%fms_xyave_diag_id
  id_BL = register_diag_field('ocean_model', 'dmo_BL', fx%diag%axesBL, fx%Time, 'Layer q field', 's-1', &
                              conversion=T_to_s)
  id_CuL = register_diag_field('ocean_model', 'dmo_CuL', fx%diag%axesCuL, fx%Time, 'Layer u field', 'm s-1', &
                               conversion=LT_to_vel)
  id_CvL = register_diag_field('ocean_model', 'dmo_CvL', fx%diag%axesCvL, fx%Time, 'Layer v field', 'm s-1', &
                               conversion=LT_to_vel)
  id_Ti = register_diag_field('ocean_model', 'dmo_Ti', fx%diag%axesTi, fx%Time, 'Interface field', 'm', &
                              conversion=H_to_m)
  id_Bi = register_diag_field('ocean_model', 'dmo_Bi', fx%diag%axesBi, fx%Time, 'Interface q field', 'm', &
                              conversion=H_to_m)
  id_Cui = register_diag_field('ocean_model', 'dmo_Cui', fx%diag%axesCui, fx%Time, 'Interface u field', 'm', &
                               conversion=H_to_m)
  id_Cvi = register_diag_field('ocean_model', 'dmo_Cvi', fx%diag%axesCvi, fx%Time, 'Interface v field', 'm', &
                               conversion=H_to_m)
  id_T1 = register_diag_field('ocean_model', 'dmo_T1', fx%diag%axesT1, fx%Time, '2-d field', 'm', &
                              conversion=H_to_m)
  id_T1c = register_diag_field('ocean_model', 'dmo_T1c', fx%diag%axesT1, fx%Time, '2-d field posted on the ' // &
                               'computational domain', 'm', conversion=H_to_m)
  id_B1 = register_diag_field('ocean_model', 'dmo_B1', fx%diag%axesB1, fx%Time, '2-d q field', 'm', &
                              conversion=H_to_m)
  id_Cu1 = register_diag_field('ocean_model', 'dmo_Cu1', fx%diag%axesCu1, fx%Time, '2-d u field', 'm', &
                               conversion=H_to_m)
  id_Cv1 = register_diag_field('ocean_model', 'dmo_Cv1', fx%diag%axesCv1, fx%Time, '2-d v field', 'm', &
                               conversion=H_to_m)
  id_ZL = register_diag_field('ocean_model', 'dmo_ZL', fx%diag%axesZL, fx%Time, 'Profile', 'm', conversion=H_to_m)
  id_scalar = register_scalar_field('ocean_model', 'dmo_scalar', fx%Time, fx%diag, 'A scalar', 'm', &
                                    cmor_field_name='dmo_scalar_c', conversion=H_to_m)
  id_static = register_static_field('ocean_model', 'dmo_static', fx%diag%axesT1, 'A static field', 'm', &
                                    conversion=H_to_m)
  id_noop = register_diag_field('ocean_model', 'dmo_noop', fx%diag%axesT1, fx%Time, 'Not posted', 'm')
  id_conv = register_diag_field('ocean_model', 'dmo_conv', fx%diag%axesT1, fx%Time, 'With an alias', 'm', &
                                cmor_field_name='dmo_conv_c', conversion=2.0)
  id_mask3 = register_diag_field('ocean_model', 'dmo_mask3', fx%diag%axesTL, fx%Time, 'Masked layer field', 'm', &
                                 conversion=H_to_m)
  id_mask2 = register_diag_field('ocean_model', 'dmo_mask2', fx%diag%axesT1, fx%Time, 'Masked 2-d field', 'm', &
                                 conversion=H_to_m)
  id_piece = register_diag_field('ocean_model', 'dmo_piece', fx%diag%axesTL, fx%Time, 'Posted in pieces', 'm', &
                                 conversion=H_to_m)
  id_vext = register_diag_field('ocean_model', 'dmo_vext', fx%diag%axesTL, fx%Time, 'Extensive field', 'm', &
                                v_extensive=.true., conversion=H_to_m)
  id_s1 = register_static_field('ocean_model', 'dmo_static1', fx%diag%axesZL, 'A static profile', 'm', &
                                conversion=H_to_m)
  id_pt = register_diag_field('ocean_model', 'dmo_point', fx%diag%axesTL, fx%Time, 'Posted a point at a time', 'm', &
                              conversion=H_to_m)
  id_vf = register_diag_field('ocean_model', 'dmo_vfalse', fx%diag%axesTL, fx%Time, 'Not extensive', 'm', &
                              v_extensive=.false., conversion=H_to_m)
  id_zv = register_diag_field('ocean_model', 'dmo_zpoint', fx%diag%axesZL, fx%Time, 'Profile with a method', 'm', &
                              v_cell_method='point', conversion=H_to_m)
  id_c3(1) = register_diag_field('ocean_model', 'dmo_TLc', fx%diag%axesTL, fx%Time, 'On the computational domain', &
                                 'm', conversion=H_to_m)
  id_c3(2) = register_diag_field('ocean_model', 'dmo_BLc', fx%diag%axesBL, fx%Time, 'q field on the ' // &
                                 'computational domain', 's-1', conversion=T_to_s)
  id_c3(3) = register_diag_field('ocean_model', 'dmo_CuLc', fx%diag%axesCuL, fx%Time, 'u field on the ' // &
                                 'computational domain', 'm s-1', conversion=LT_to_vel)
  id_c3(4) = register_diag_field('ocean_model', 'dmo_CvLc', fx%diag%axesCvL, fx%Time, 'v field on the ' // &
                                 'computational domain', 'm s-1', conversion=LT_to_vel)
  id_c2(1) = register_diag_field('ocean_model', 'dmo_B1c', fx%diag%axesB1, fx%Time, 'q 2-d field on the ' // &
                                 'computational domain', 'm', conversion=H_to_m)
  id_c2(2) = register_diag_field('ocean_model', 'dmo_Cu1c', fx%diag%axesCu1, fx%Time, 'u 2-d field on the ' // &
                                 'computational domain', 'm', conversion=H_to_m)
  id_c2(3) = register_diag_field('ocean_model', 'dmo_Cv1c', fx%diag%axesCv1, fx%Time, 'v 2-d field on the ' // &
                                 'computational domain', 'm', conversion=H_to_m)
  id_pu = register_diag_field('ocean_model', 'dmo_pu', fx%diag%axesCuL, fx%Time, 'Product at u', 'm2 s-2', &
                              conversion=LT_to_vel**2)
  id_pv = register_diag_field('ocean_model', 'dmo_pv', fx%diag%axesCvL, fx%Time, 'Product at v', 'm2 s-2', &
                              conversion=LT_to_vel**2)
  id_psu = register_diag_field('ocean_model', 'dmo_psu', fx%diag%axesCu1, fx%Time, 'Summed product at u', &
                               'm2 s-2', conversion=LT_to_vel**2)
  id_psv = register_diag_field('ocean_model', 'dmo_psv', fx%diag%axesCv1, fx%Time, 'Summed product at v', &
                               'm2 s-2', conversion=LT_to_vel**2)
  id_unreq = register_diag_field('ocean_model', 'dmo_unrequested', fx%diag%axesTL, fx%Time, 'Not requested', 'm')

  ! A set of axes that the mediator does not define: three layers at tracer points on a new vertical axis.
  id_zc = diag_axis_init('zc', [1.0, 2.0, 3.0], 'none', 'z', 'Custom levels')
  call define_axes_group(fx%diag, [fx%diag%axesTL%handles(1), fx%diag%axesTL%handles(2), id_zc], custom_axes, &
                         is_h_point=.true., is_layer=.true., is_native=.false., x_cell_method='mean', &
                         y_cell_method='mean', v_cell_method='mean')
  id_custom = register_diag_field('ocean_model', 'dmo_custom', custom_axes, fx%Time, 'Custom levels', 'm', &
                                  conversion=H_to_m)

  call check(error, all([id_TL, id_BL, id_CuL, id_CvL, id_Ti, id_Bi, id_Cui, id_Cvi, id_T1, id_T1c, id_B1, &
                         id_Cu1, id_Cv1, id_ZL, id_scalar, id_static, id_noop, id_conv, id_mask3, id_mask2, &
                         id_piece, id_vext, id_pu, id_pv, id_psu, id_psv, id_custom] > 0), &
             more="all of the requested diagnostics have positive ids")
  call check(error, id_xyave > 0, more="the horizontal average of the layer field is registered")
  call check(error, id_unreq, -1, more="a diagnostic that was not requested has the id -1")

  ! Posting with the averaging disabled does nothing.
  call disable_averaging(fx%diag)
  if (id_noop > 0) call post_data(id_noop, aT1, fx%diag)

  ! The masks to post with some of the diagnostics: the second point of the second row is masked.
  allocate(mask3(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nk), source=1.0)
  allocate(mask2(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1.0)
  mask3(is+1, js+1, 2) = 0.0 ; mask3(ie, je, nk) = 0.0
  mask2(is+1, js+1) = 0.0
  allocate(aTL_copy, source=aTL)
  allocate(aT1c(1:ie-is+1, 1:je-js+1), mask2c(1:ie-is+1, 1:je-js+1), source=1.0)
  do j=js,je ; do i=is,ie ; aT1c(i-is+1, j-js+1) = aT1(i,j) ; enddo ; enddo

  call enable_averaging(86400.0, t_post, fx%diag) ! The interval is in seconds, whatever the units of the model
  call post_data(id_TL, aTL, fx%diag)
  call post_data(id_BL, aBL, fx%diag)
  call post_data(id_CuL, aCuL, fx%diag)
  call post_data(id_CvL, aCvL, fx%diag)
  call post_data(id_Ti, aTi, fx%diag)
  call post_data(id_Bi, aBi, fx%diag)
  call post_data(id_Cui, aCui, fx%diag)
  call post_data(id_Cvi, aCvi, fx%diag)
  call post_data(id_T1, aT1, fx%diag)
  call post_data(id_T1c, aT1c, fx%diag, mask=mask2c)
  call post_data(id_B1, aB1, fx%diag)
  call post_data(id_Cu1, aCu1, fx%diag)
  call post_data(id_Cv1, aCv1, fx%diag)
  call post_data(id_custom, aTL(:,:,1:3), fx%diag)
  ! Fields on the computational domain, which has an extra point in each direction at staggered points.
  allocate(aTLc, source=aTL(is:ie, js:je, :)) ; allocate(aBLc, source=aBL(isB:ieB, jsB:jeB, :))
  allocate(aCuLc, source=aCuL(isB:ieB, js:je, :)) ; allocate(aCvLc, source=aCvL(is:ie, jsB:jeB, :))
  allocate(aB1c, source=aB1(isB:ieB, jsB:jeB)) ; allocate(aCu1c, source=aCu1(isB:ieB, js:je))
  allocate(aCv1c, source=aCv1(is:ie, jsB:jeB))
  call post_data(id_c3(1), aTLc, fx%diag, mask=spread(fx%G%mask2dT(is:ie, js:je), 3, nk))
  ! The masks are those of the grid, as the masks of the diagnostics are for the data domain.
  call post_data(id_c3(2), aBLc, fx%diag, mask=spread(fx%G%mask2dBu(isB:ieB, jsB:jeB), 3, nk))
  call post_data(id_c3(3), aCuLc, fx%diag, mask=spread(fx%G%mask2dCu(isB:ieB, js:je), 3, nk))
  call post_data(id_c3(4), aCvLc, fx%diag, mask=spread(fx%G%mask2dCv(is:ie, jsB:jeB), 3, nk))
  call post_data(id_c2(1), aB1c, fx%diag, mask=fx%G%mask2dBu(isB:ieB, jsB:jeB))
  call post_data(id_c2(2), aCu1c, fx%diag, mask=fx%G%mask2dCu(isB:ieB, js:je))
  call post_data(id_c2(3), aCv1c, fx%diag, mask=fx%G%mask2dCv(is:ie, jsB:jeB))
  ! A profile, a scalar and a static field.
  allocate(colm(nk))
  do k=1,nk ; colm(k) = real(k) * m_to_H ; enddo
  call post_data(id_ZL, colm, fx%diag)
  call post_data(id_scalar, 7.0*m_to_H, fx%diag)
  call post_data(id_static, aT1, fx%diag, is_static=.true.)
  call post_data(id_s1, colm, fx%diag, is_static=.true.)
  call post_data(id_zv, colm, fx%diag)
  call post_data(id_vf, aTL, fx%diag)
  ! The conversion of 2 applies to the alias as well as to the diagnostic.
  call post_data(id_conv, aT1, fx%diag)
  ! The extensive diagnostic, with an alternate thickness that does not matter without remapping.
  call post_data(id_vext, aTL, fx%diag, alt_h=aTL)
  ! Masked fields.
  call post_data(id_mask3, aTL, fx%diag, mask=mask3)
  call post_data(id_mask2, aT1, fx%diag, mask=mask2)
  ! A field that is posted a column at a time and then finished.
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    call post_data_3d_by_column(id_piece, aTL(i,j,:), fx%diag, i, j)
  enddo ; enddo
  call post_data_3d_final(id_piece, fx%diag)
  ! The same field posted one point at a time.
  do k=1,nk ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    call post_data_3d_by_point(id_pt, aTL(i,j,k), fx%diag, i, j, k)
  enddo ; enddo ; enddo
  call post_data_3d_final(id_pt, fx%diag)
  ! Products of the fields.
  allocate(prod_a(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, nk), source=0.0)
  allocate(prod_b(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, nk), source=0.0)
  do k=1,nk ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    prod_a(i,j,k) = aCuL(i,j,k) ; prod_b(i,j,k) = 2.0 * aCuL(i,j,k)
  enddo ; enddo ; enddo
  call post_product_u(id_pu, prod_a, prod_b, fx%G, nk, fx%diag)
  call post_product_sum_u(id_psu, prod_a, prod_b, fx%G, nk, fx%diag)
  ! A product with an id that is not registered does nothing.
  call post_product_u(id_unreq, prod_a, prod_b, fx%G, nk, fx%diag)
  call post_product_sum_u(id_unreq, prod_a, prod_b, fx%G, nk, fx%diag)
  deallocate(prod_a, prod_b)
  allocate(prod_a(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nk), source=0.0)
  allocate(prod_b(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nk), source=0.0)
  do k=1,nk ; do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    prod_a(i,j,k) = aCvL(i,j,k) ; prod_b(i,j,k) = 2.0 * aCvL(i,j,k)
  enddo ; enddo ; enddo
  call post_product_v(id_pv, prod_a, prod_b, fx%G, nk, fx%diag)
  call post_product_sum_v(id_psv, prod_a, prod_b, fx%G, nk, fx%diag)
  call post_product_v(id_unreq, prod_a, prod_b, fx%G, nk, fx%diag)
  call post_product_sum_v(id_unreq, prod_a, prod_b, fx%G, nk, fx%diag)
  ! Posted masks at v points, static fields at v points, products with masks and horizontal averages.
  call post_more(error, fx)
  call diag_manager_set_time_end_infra(t_post) ! The time at the end of the posts
  call MOM_diag_send_complete() ! Complete the sends of the diagnostics manager before the file is closed
  call disable_averaging(fx%diag)

  call check_real_array(error, pack(aTL, .true.), pack(aTL_copy, .true.), &
                        more="posting does not change the array that is posted")

  ! Close the diagnostics, which writes the output, and read it back.
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr /= nf90_noerr) then
    call test_fixture_end(fx)
    return
  endif

  ! Expected values: the MKS values given by fval, over the interior points of each staggering, and the missing
  ! value where the grid mask is zero.  The walls on the north and south edges of the grid mask the points on them.
  allocate(expect3(1:ie-is+1, 1:je-js+1, nk))
  call fill_exp3(expect3, is, js, 100.0, fx%G%mask2dT)
  call check_var(error, ncid, "dmo_TL", expect3)
  call check_var(error, ncid, "dmo_TLc", expect3)
  call check_var(error, ncid, "dmo_vext", expect3)
  call check_var(error, ncid, "dmo_custom", expect3(:,:,1:3))
  call check_var(error, ncid, "dmo_piece", expect3)
  call check_var(error, ncid, "dmo_point", expect3)
  call check_var(error, ncid, "dmo_vfalse", expect3)
  ! A mask that is posted replaces the grid mask, so the points that it masks are missing.  (The grid has no
  ! land at tracer points, so mask2dT is 1 at every interior point; check_more shows the replacement at v points.)
  expect3(2,2,2) = missing ; expect3(ie-is+1, je-js+1, nk) = missing
  call check_var(error, ncid, "dmo_mask3", expect3)
  deallocate(expect3)

  ! The horizontal average of a field on a uniform grid is its mean over the interior points, which for fval
  ! is the value at the mean i (4.5) and mean j (4) of the interior points, which are i=3..6 and j=3..5.
  allocate(expect1(nk))
  do k=1,nk ; expect1(k) = 100.0 + 1000.0*real(k) + 10.0*4.0 + 4.5 ; enddo
  call check_var(error, ncid, "dmo_TL_xyave", reshape(expect1, [1, 1, nk]))
  deallocate(expect1)

  allocate(expect3(1:ieB-isB+1, 1:jeB-jsB+1, nk))
  call fill_exp3(expect3, isB, jsB, 200.0, fx%G%mask2dBu)
  call check_var(error, ncid, "dmo_BL", expect3)
  call check_var(error, ncid, "dmo_BLc", expect3)
  deallocate(expect3)
  allocate(expect3(1:ieB-isB+1, 1:je-js+1, nk))
  call fill_exp3(expect3, isB, js, 300.0, fx%G%mask2dCu)
  call check_var(error, ncid, "dmo_CuL", expect3)
  call check_var(error, ncid, "dmo_CuLc", expect3)
  deallocate(expect3)
  allocate(expect3(1:ie-is+1, 1:jeB-jsB+1, nk))
  call fill_exp3(expect3, is, jsB, 400.0, fx%G%mask2dCv)
  call check_var(error, ncid, "dmo_CvL", expect3)
  call check_var(error, ncid, "dmo_CvLc", expect3)
  deallocate(expect3)

  allocate(expect3(1:ie-is+1, 1:je-js+1, nk+1))
  call fill_exp3(expect3, is, js, 500.0, fx%G%mask2dT)
  call check_var(error, ncid, "dmo_Ti", expect3)
  deallocate(expect3)
  allocate(expect3(1:ieB-isB+1, 1:jeB-jsB+1, nk+1))
  call fill_exp3(expect3, isB, jsB, 600.0, fx%G%mask2dBu)
  call check_var(error, ncid, "dmo_Bi", expect3)
  deallocate(expect3)
  allocate(expect3(1:ieB-isB+1, 1:je-js+1, nk+1))
  call fill_exp3(expect3, isB, js, 700.0, fx%G%mask2dCu)
  call check_var(error, ncid, "dmo_Cui", expect3)
  deallocate(expect3)
  allocate(expect3(1:ie-is+1, 1:jeB-jsB+1, nk+1))
  call fill_exp3(expect3, is, jsB, 800.0, fx%G%mask2dCv)
  call check_var(error, ncid, "dmo_Cvi", expect3)
  deallocate(expect3)

  allocate(expect2(1:ie-is+1, 1:je-js+1))
  call fill_exp2(expect2, is, js, 900.0, fx%G%mask2dT)
  call check_var(error, ncid, "dmo_T1", reshape(expect2, [size(expect2,1), size(expect2,2), 1]))
  call check_var(error, ncid, "dmo_T1c", reshape(expect2, [size(expect2,1), size(expect2,2), 1]))
  call check_var(error, ncid, "dmo_static", reshape(expect2, [size(expect2,1), size(expect2,2), 1]))
  ! The factor of 2 given as the conversion multiplies the internal value, which is scaled by m_to_H.
  call check_var(error, ncid, "dmo_conv", reshape(2.0*m_to_H*expect2, [size(expect2,1), size(expect2,2), 1]))
  call check_var(error, ncid, "dmo_conv_c", reshape(2.0*m_to_H*expect2, [size(expect2,1), size(expect2,2), 1]))
  expect2(2,2) = missing
  call check_var(error, ncid, "dmo_mask2", reshape(expect2, [size(expect2,1), size(expect2,2), 1]))
  deallocate(expect2)
  allocate(expect2(1:ieB-isB+1, 1:jeB-jsB+1))
  call fill_exp2(expect2, isB, jsB, 910.0, fx%G%mask2dBu)
  call check_var(error, ncid, "dmo_B1", reshape(expect2, [size(expect2,1), size(expect2,2), 1]))
  call check_var(error, ncid, "dmo_B1c", reshape(expect2, [size(expect2,1), size(expect2,2), 1]))
  deallocate(expect2)
  allocate(expect2(1:ieB-isB+1, 1:je-js+1))
  call fill_exp2(expect2, isB, js, 920.0, fx%G%mask2dCu)
  call check_var(error, ncid, "dmo_Cu1", reshape(expect2, [size(expect2,1), size(expect2,2), 1]))
  call check_var(error, ncid, "dmo_Cu1c", reshape(expect2, [size(expect2,1), size(expect2,2), 1]))
  deallocate(expect2)
  allocate(expect2(1:ie-is+1, 1:jeB-jsB+1))
  call fill_exp2(expect2, is, jsB, 930.0, fx%G%mask2dCv)
  call check_var(error, ncid, "dmo_Cv1", reshape(expect2, [size(expect2,1), size(expect2,2), 1]))
  call check_var(error, ncid, "dmo_Cv1c", reshape(expect2, [size(expect2,1), size(expect2,2), 1]))
  deallocate(expect2)

  ! The profile and the scalar.
  allocate(expect1(nk))
  do k=1,nk ; expect1(k) = real(k) ; enddo
  call check_var(error, ncid, "dmo_ZL", reshape(expect1, [1, 1, nk]))
  call check_var(error, ncid, "dmo_static1", reshape(expect1, [1, 1, nk]))
  call check_var(error, ncid, "dmo_zpoint", reshape(expect1, [1, 1, nk]))
  call check_attribute(error, ncid, "dmo_zpoint", "cell_methods", "zl:point")
  call check_var(error, ncid, "dmo_scalar", reshape([7.0], [1, 1, 1]))
  call check_var(error, ncid, "dmo_scalar_c", reshape([7.0], [1, 1, 1]))
  deallocate(expect1)

  ! Products: u*(2u) at each point and layer, and its sum over the layers, in MKS units.
  allocate(expect3(1:ieB-isB+1, 1:je-js+1, nk))
  call fill_exp3(expect3, isB, js, 300.0, fx%G%mask2dCu)
  where (expect3 < 0.5*missing) expect3 = 2.0 * expect3**2
  call check_var(error, ncid, "dmo_pu", expect3)
  call check_var(error, ncid, "dmo_psu", reshape(sum_unmasked(expect3), [size(expect3,1), size(expect3,2), 1]))
  deallocate(expect3)
  allocate(expect3(1:ie-is+1, 1:jeB-jsB+1, nk))
  call fill_exp3(expect3, is, jsB, 400.0, fx%G%mask2dCv)
  where (expect3 < 0.5*missing) expect3 = 2.0 * expect3**2
  call check_var(error, ncid, "dmo_pv", expect3)
  call check_var(error, ncid, "dmo_psv", reshape(sum_unmasked(expect3), [size(expect3,1), size(expect3,2), 1]))
  deallocate(expect3)

  ! A field that was posted with the averaging disabled was never sent, so no posted value is in the file.
  call check_var_unwritten(error, ncid, "dmo_noop", 900.0)

  ! The cell measures that test_register_other attached to the axes are in the file: the volume and area of the
  ! cells for a layer field at tracer points, and only the area for a layer field at q points.
  call check_attribute_is(error, ncid, "dmr_with_measures_TL", "cell_measures", "volume: volcello area: dmr_area_t")
  call check_attribute_is(error, ncid, "dmr_with_measures_BL", "cell_measures", "area: dmr_area_q")

  call check_more(error, ncid, fx)

  ierr = nf90_close(ncid)
  call test_fixture_end(fx)
end subroutine test_output

!> Register and post, while the averaging is enabled, the diagnostics that check_more reads back: fields at v
!! points posted with masks of ones and a static field at v points, which have values on the walls, products
!! posted with masks, and fields whose horizontal averages are taken with thicknesses that vary in both
!! horizontal directions.  The fields are in the internal units of the model, as in test_output.
subroutine post_more(error, fx)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type),       intent(in)    :: fx    !< The model setup
  real, allocatable :: vL(:,:,:) ! A v-point layer field [L T-1 ~> m s-1]
  real, allocatable :: v2(:,:)   ! A 2-d v-point field [H ~> m or kg m-2]
  real, allocatable :: ones3(:,:,:), ones2(:,:) ! Masks of ones at v points [nondim]
  real, allocatable :: ua(:,:,:), va(:,:,:) ! u- and v-point fields whose squares are posted [L T-1 ~> m s-1]
  real, allocatable :: mask_u(:,:,:), mask_v(:,:,:) ! Masks for the products [nondim]
  real, allocatable :: tL(:,:,:) ! A tracer-point layer field [H ~> m or kg m-2]
  real, allocatable :: uL(:,:,:) ! A u-point layer field [L T-1 ~> m s-1]
  real :: vel_to_LT ! The conversion of velocities to the units of the model [L s T-1 m-1 ~> 1]
  real :: H_to_m, LT_to_vel ! The conversions of thickness and velocity to MKS [m H-1 ~> 1], [m T s-1 L-1 ~> 1]
  integer :: id, i, j, k, nk ! A diagnostic id, indices and the number of layers
  type(diag_ctrl), pointer :: diag ! The diagnostics control structure

  diag => fx%diag ; nk = fx%GV%ke
  vel_to_LT = fx%US%m_s_to_L_T ; LT_to_vel = fx%US%L_T_to_m_s ; H_to_m = fx%GV%H_to_m

  ! A mask that is posted replaces the grid mask, so fields at v points with masks of ones have values on the
  ! walls, unlike dmo_CvL and dmo_Cv1.
  allocate(vL(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nk), ones3(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nk))
  allocate(v2(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB), ones2(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB))
  ones3(:,:,:) = 1.0 ; ones2(:,:) = 1.0
  do k=1,nk ; do J=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    vL(i,J,k) = fval(i, J, k, 410.0) * vel_to_LT
  enddo ; enddo ; enddo
  id = register_diag_field('ocean_model', 'dmo_CvL_ones', diag%axesCvL, fx%Time, 'v field with a mask of ones', &
                           'm s-1', conversion=LT_to_vel)
  call check(error, id > 0, more="dmo_CvL_ones is registered")
  if (id > 0) call post_data(id, vL, diag, mask=ones3)
  do J=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied ; v2(i,J) = fval(i, J, 0, 940.0) * fx%GV%m_to_H ; enddo ; enddo
  id = register_diag_field('ocean_model', 'dmo_Cv1_ones', diag%axesCv1, fx%Time, '2-d v field with a mask of ' // &
                           'ones', 'm', conversion=H_to_m)
  call check(error, id > 0, more="dmo_Cv1_ones is registered")
  if (id > 0) call post_data(id, v2, diag, mask=ones2)
  ! Static fields are not masked, so a static field at v points has values on the walls.
  do J=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied ; v2(i,J) = fval(i, J, 0, 950.0) * fx%GV%m_to_H ; enddo ; enddo
  id = register_static_field('ocean_model', 'dmo_static_Cv1', diag%axesCv1, 'A static field at v points', 'm', &
                             conversion=H_to_m)
  call check(error, id > 0, more="dmo_static_Cv1 is registered")
  if (id > 0) call post_data(id, v2, diag, is_static=.true.)

  ! The squares of u and v posted with masks, which mask one point at u points, and the walls and one point at
  ! v points.  The alternate thickness is only used to remap to other vertical coordinates, which this
  ! program does not have, so it does not change what is written.
  allocate(ua(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, nk), mask_u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, nk))
  allocate(va(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nk), mask_v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nk))
  do k=1,nk ; do j=fx%G%jsd,fx%G%jed ; do I=fx%G%IsdB,fx%G%IedB
    ua(I,j,k) = fval(I, j, k, 310.0) * vel_to_LT ; mask_u(I,j,k) = 1.0
  enddo ; enddo ; enddo
  do k=1,nk ; do J=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    va(i,J,k) = fval(i, J, k, 420.0) * vel_to_LT ; mask_v(i,J,k) = fx%G%mask2dCv(i,J)
  enddo ; enddo ; enddo
  mask_u(fx%G%IscB+1, fx%G%jsc+1, 2) = 0.0 ; mask_v(fx%G%isc+1, fx%G%JscB+1, 2) = 0.0
  id = register_diag_field('ocean_model', 'dmo_pu_m', diag%axesCuL, fx%Time, 'Masked product at u', 'm2 s-2', &
                           conversion=LT_to_vel**2)
  call check(error, id > 0, more="dmo_pu_m is registered")
  call post_product_u(id, ua, ua, fx%G, nk, diag, mask=mask_u, alt_h=h_state)
  id = register_diag_field('ocean_model', 'dmo_pv_m', diag%axesCvL, fx%Time, 'Masked product at v', 'm2 s-2', &
                           conversion=LT_to_vel**2)
  call check(error, id > 0, more="dmo_pv_m is registered")
  call post_product_v(id, va, va, fx%G, nk, diag, mask=mask_v, alt_h=h_state)

  ! Horizontal averages with thicknesses of i*j m, which weight the intensive averages differently from the
  ! extensive ones and the averages at u and v points differently from those at tracer points.
  if (.not.allocated(h_var)) allocate(h_var(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nk))
  do k=1,nk ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    h_var(i,j,k) = real(i*j) * fx%GV%m_to_H
  enddo ; enddo ; enddo
  call diag_set_state_ptrs(h_var, tv_state, fx%diag)
  allocate(tL(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nk), uL(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, nk))
  do k=1,nk ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    tL(i,j,k) = fval(i, j, k, 120.0) * fx%GV%m_to_H
  enddo ; enddo ; enddo
  id = register_diag_field('ocean_model', 'dmo_int_xy', diag%axesTL, fx%Time, 'Intensive field', 'm', &
                           conversion=H_to_m)
  call check(error, id > 0, more="dmo_int_xy is registered")
  if (id > 0) call post_data(id, tL, diag)
  do k=1,nk ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    tL(i,j,k) = fval(i, j, k, 110.0) * fx%GV%m_to_H
  enddo ; enddo ; enddo
  id = register_diag_field('ocean_model', 'dmo_vext_xy', diag%axesTL, fx%Time, 'Extensive field', 'm', &
                           v_extensive=.true., conversion=H_to_m)
  call check(error, id > 0, more="dmo_vext_xy is registered")
  if (id > 0) call post_data(id, tL, diag)
  do k=1,nk ; do j=fx%G%jsd,fx%G%jed ; do I=fx%G%IsdB,fx%G%IedB
    uL(I,j,k) = fval(I, j, k, 320.0) * vel_to_LT
  enddo ; enddo ; enddo
  id = register_diag_field('ocean_model', 'dmo_Cu_xy', diag%axesCuL, fx%Time, 'u field', 'm s-1', &
                           conversion=LT_to_vel)
  call check(error, id > 0, more="dmo_Cu_xy is registered")
  if (id > 0) call post_data(id, uL, diag)
  do k=1,nk ; do J=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    vL(i,J,k) = fval(i, J, k, 430.0) * vel_to_LT
  enddo ; enddo ; enddo
  id = register_diag_field('ocean_model', 'dmo_Cv_xy', diag%axesCvL, fx%Time, 'v field', 'm s-1', &
                           conversion=LT_to_vel)
  call check(error, id > 0, more="dmo_Cv_xy is registered")
  if (id > 0) call post_data(id, vL, diag)
  call diag_set_state_ptrs(h_state, tv_state, fx%diag)
end subroutine post_more

!> Check the diagnostics that post_more posted in the output file, in MKS units
subroutine check_more(error, ncid, fx)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,                       intent(in)    :: ncid  !< The netCDF file
  type(test_fixture_type),       intent(in)    :: fx    !< The model setup
  real, allocatable :: expect3(:,:,:), expect2(:,:), expect1(:) ! The values to expect in the file [a]
  real, allocatable :: ones(:,:) ! A mask of ones at v points [nondim]
  real :: mean_i_v, mean_j_v ! The means of i and j over the interior points, weighted by the thicknesses at
                             ! v points, i*(J+1/2), and by the masks [nondim]
  integer :: is, ie, js, je, isB, ieB, jsB, jeB, k, nk ! Index ranges and the number of layers

  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  isB = fx%G%IscB ; ieB = fx%G%IecB ; jsB = fx%G%JscB ; jeB = fx%G%JecB ; nk = fx%GV%ke
  allocate(ones(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB), source=1.0)

  ! The fields posted with masks of ones, and the static field, have values on the walls (J = JscB and JecB).
  allocate(expect3(1:ie-is+1, 1:jeB-jsB+1, nk))
  call fill_exp3(expect3, is, jsB, 410.0, ones)
  call check_var(error, ncid, "dmo_CvL_ones", expect3)
  allocate(expect2(1:ie-is+1, 1:jeB-jsB+1))
  call fill_exp2(expect2, is, jsB, 940.0, ones)
  call check_var(error, ncid, "dmo_Cv1_ones", reshape(expect2, [size(expect2,1), size(expect2,2), 1]))
  call fill_exp2(expect2, is, jsB, 950.0, ones)
  call check_var(error, ncid, "dmo_static_Cv1", reshape(expect2, [size(expect2,1), size(expect2,2), 1]))

  ! The squares, which are missing where the masks are zero: at the second point of the second row of the
  ! second layer, and on the walls at v points.
  call fill_exp3(expect3, is, jsB, 420.0, fx%G%mask2dCv)
  where (expect3 < 0.5*missing) expect3 = expect3**2
  expect3(2,2,2) = missing
  call check_var(error, ncid, "dmo_pv_m", expect3)
  deallocate(expect3)
  allocate(expect3(1:ieB-isB+1, 1:je-js+1, nk))
  call fill_exp3(expect3, isB, js, 310.0, fx%G%mask2dCu)
  where (expect3 < 0.5*missing) expect3 = expect3**2
  expect3(2,2,2) = missing
  call check_var(error, ncid, "dmo_pu_m", expect3)

  ! The horizontal averages over the interior points, i=3..6 and j=3..5, of fval with the thicknesses i*j.  The
  ! intensive average at tracer points is weighted by i*j, so the means of i and j are sum(i**2)/sum(i) = 43/9
  ! and sum(j**2)/sum(j) = 25/6.  The extensive one is weighted by the areas alone, so they are 4.5 and 4.  At u
  ! points, I=3..6, the weights are j*(I+1/2), so the mean of I is 95/20 = 4.75.  At v points the weights are
  ! i*(J+1/2), and the walls at J=2 and J=5 are masked, so the mean of J over J=3..4 is 28.5/8 = 3.5625.
  mean_i_v = 43.0 / 9.0 ; mean_j_v = 3.5625
  allocate(expect1(nk))
  do k=1,nk ; expect1(k) = (120.0 + 1000.0*real(k)) + (10.0*(25.0/6.0) + 43.0/9.0) ; enddo
  call check_var(error, ncid, "dmo_int_xy_xyave", reshape(expect1, [1, 1, nk]))
  do k=1,nk ; expect1(k) = (110.0 + 1000.0*real(k)) + (10.0*4.0 + 4.5) ; enddo
  call check_var(error, ncid, "dmo_vext_xy_xyave", reshape(expect1, [1, 1, nk]))
  do k=1,nk ; expect1(k) = (320.0 + 1000.0*real(k)) + (10.0*(25.0/6.0) + 4.75) ; enddo
  call check_var(error, ncid, "dmo_Cu_xy_xyave", reshape(expect1, [1, 1, nk]))
  do k=1,nk ; expect1(k) = (430.0 + 1000.0*real(k)) + (10.0*mean_j_v + mean_i_v) ; enddo
  call check_var(error, ncid, "dmo_Cv_xy_xyave", reshape(expect1, [1, 1, nk]))
end subroutine check_more

!> Fill the MKS values for a 3-d field over the interior indices from a starting index
subroutine fill_exp3(e, i0, j0, base, mask)
  real, intent(out) :: e(:,:,:) !< The expected values, which are the missing value where the mask is zero [a]
  integer, intent(in) :: i0 !< The first i-index of the interior points of this staggering
  integer, intent(in) :: j0 !< The first j-index of the interior points of this staggering
  real,    intent(in) :: base !< The base value of the field [a]
  real,    intent(in) :: mask(i0-2:,j0-2:) !< The grid mask for this staggering [nondim], with the indices
                                       !! of the model arrays, which have halos of 2 points
  integer :: i, j, k

  do k=1,size(e,3) ; do j=1,size(e,2) ; do i=1,size(e,1)
    e(i,j,k) = fval(i0+i-1, j0+j-1, k, base)
    if (mask(i0+i-1, j0+j-1) == 0.0) e(i,j,k) = missing
  enddo ; enddo ; enddo
end subroutine fill_exp3

!> Fill the MKS values for a 2-d field over the interior indices from a starting index
subroutine fill_exp2(e, i0, j0, base, mask)
  real, intent(out) :: e(:,:) !< The expected values, which are the missing value where the mask is zero [a]
  integer, intent(in) :: i0 !< The first i-index of the interior points of this staggering
  integer, intent(in) :: j0 !< The first j-index of the interior points of this staggering
  real,    intent(in) :: base !< The base value of the field [a]
  real,    intent(in) :: mask(i0-2:,j0-2:) !< The grid mask for this staggering [nondim], with the indices
                                       !! of the model arrays, which have halos of 2 points
  integer :: i, j

  do j=1,size(e,2) ; do i=1,size(e,1)
    e(i,j) = fval(i0+i-1, j0+j-1, 0, base)
    if (mask(i0+i-1, j0+j-1) == 0.0) e(i,j) = missing
  enddo ; enddo
end subroutine fill_exp2

!> The sum over the layers of expected values, which is the missing value where the values are missing
function sum_unmasked(e) result(s)
  real, intent(in) :: e(:,:,:) !< The expected values, with the missing value where masked [a]
  real :: s(size(e,1), size(e,2)) !< The sums over layers, or the missing value where masked [a]
  integer :: i, j

  do j=1,size(e,2) ; do i=1,size(e,1)
    if (e(i,j,1) > 0.5*missing) then ; s(i,j) = missing
    else ; s(i,j) = sum(e(i,j,:)) ; endif
  enddo ; enddo
end function sum_unmasked

!> Read a variable from the output file into a flat array and the number of values, or return -1 if it is not
!! in the file or -2 if it could not be read.
subroutine read_var(ncid, name, values, n)
  integer,           intent(in)  :: ncid !< The netCDF file
  character(len=*),  intent(in)  :: name !< The name of the variable
  real, allocatable, intent(out) :: values(:) !< The values in the file in the order of the file [a]
  integer,           intent(out) :: n    !< The number of values, or -1 if it was not found
  integer :: ierr, vid, nd, d ! A netCDF error, variable id, number of dimensions and a dimension
  integer :: dimids(8), lens(8) ! The dimensions of the variable and their lengths

  n = -1
  ierr = nf90_inq_varid(ncid, name, vid)
  if (ierr /= nf90_noerr) return
  ierr = nf90_inquire_variable(ncid, vid, ndims=nd, dimids=dimids)
  n = 1
  do d=1,nd
    ierr = nf90_inquire_dimension(ncid, dimids(d), len=lens(d))
    n = n * lens(d)
  enddo
  allocate(values(n), source=0.0)
  ierr = nf90_get_var(ncid, vid, values, start=[(1, d=1,nd)], count=lens(1:nd))
  if (ierr /= nf90_noerr) n = -2
end subroutine read_var

!> Check that a variable in the output file has the expected values, in MKS units.  Points that are expected to
!! be masked must hold the missing value (to single precision), and all of the others must be equal at every point to
!! within a relative round-off of 1e-7, as the diagnostics are written as single-precision numbers (packing 2 in
!! the diag_table).
subroutine check_var(error, ncid, name, expected)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: name !< The name of the variable
  real,             intent(in) :: expected(:,:,:) !< The expected values (missing where masked) [a]
  real, allocatable :: values(:), want(:) ! The values from the file and the expected values as flat arrays [a]
  logical, allocatable :: masked(:) ! True where the value is expected to be missing
  integer :: n ! The number of values in the file

  call read_var(ncid, name, values, n)
  if (n < 0) then
    call fail(error, "Diagnostic "//trim(name)//" is not in the output file or could not be read")
    return
  endif
  want = pack(expected, .true.)
  call check(error, n, size(want), more="number of values of "//trim(name)//" in the file")
  if (n /= size(want)) return
  masked = want > 0.5*missing
  call check(error, count(masked .and. (abs(values - missing) > 1.0e-6*missing)), 0, &
             more="every point of "//trim(name)//" that is masked is the missing value")
  call check(error, count((.not.masked) .and. (values > 0.5*missing)), 0, &
             more="no point of "//trim(name)//" that is not masked is missing")
  where (masked) values = 0.0
  where (masked) want = 0.0
  call check(error, count(abs(values - want) > 1.0e-7*abs(want)), 0, &
             more="every value of "//trim(name)//" in the file is within 1e-7 relative to the expected value")
end subroutine check_var

!> Check that a text attribute of a variable in the output file starts with the expected text
subroutine check_attribute(error, ncid, name, att, expected)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: name !< The name of the variable
  character(len=*), intent(in) :: att  !< The name of the attribute
  character(len=*), intent(in) :: expected !< The expected start of the attribute
  character(len=100) :: text ! The attribute that is read
  integer :: ierr, vid ! A netCDF error code and variable id

  text = ""
  ierr = nf90_inq_varid(ncid, name, vid)
  if (ierr == nf90_noerr) ierr = nf90_get_att(ncid, vid, att, text)
  call check(error, ierr == nf90_noerr, more="the attribute "//trim(att)//" of "//trim(name)//" can be read")
  call check(error, text(1:len(expected)), expected, more="the attribute "//trim(att)//" of "//trim(name))
end subroutine check_attribute

!> Check that a text attribute of a variable in the output file is the expected text, with nothing after it
subroutine check_attribute_is(error, ncid, name, att, expected)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: name !< The name of the variable
  character(len=*), intent(in) :: att  !< The name of the attribute
  character(len=*), intent(in) :: expected !< The expected attribute
  character(len=100) :: text ! The attribute that is read
  integer :: ierr, vid ! A netCDF error code and variable id

  text = ""
  ierr = nf90_inq_varid(ncid, name, vid)
  if (ierr == nf90_noerr) ierr = nf90_get_att(ncid, vid, att, text)
  call check(error, ierr == nf90_noerr, more="the attribute "//trim(att)//" of "//trim(name)//" can be read")
  call check(error, trim(text), expected, more="the whole attribute "//trim(att)//" of "//trim(name))
end subroutine check_attribute_is

!> Check that none of the values that were posted to a diagnostic are in the output file for it
subroutine check_var_unwritten(error, ncid, name, base)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: name !< The name of the variable
  real,             intent(in) :: base !< The base value of the field that would have been posted [a]
  real, allocatable :: values(:) ! The values from the file [a]
  integer :: n ! The number of values in the file

  call read_var(ncid, name, values, n)
  if (n < 0) then
    call fail(error, "Diagnostic "//trim(name)//" is not in the output file or could not be read")
    return
  endif
  call check(error, count(abs(values - base) < 500.0), 0, &
             more="no value posted without averaging enabled appears in "//trim(name))
end subroutine check_var_unwritten

end module MOM_diag_mediator_tests
