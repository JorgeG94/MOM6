! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the tracer registry: the registration of tracers with their many optional arguments, the lookup of
!! tracers by name, the restart fields of tracers, the checksums and inventories of tracers, and the registration
!! and posting of the diagnostics of the registered tracers.
!!
!! The checksum routines only report their results by writing to the standard error unit on the root PE, so the
!! tests connect that unit to a scratch file while the routine runs, read the lines that were written back, and
!! then connect the unit to the standard error again.  The reported statistics of a tracer are those in the units
!! that its conc_scale converts to, and the reported inventories of tracers that vary from point to point, in
!! layers and cells that vary in thickness and area, are compared with a direct sum in the test.
!!
!! The diagnostics are requested by drivers that have a single test, because FMS stops a program that registers a
!! requested diagnostic twice.  That test registers the diagnostics of two tracers, one of which has the longer
!! names of the other form of the labels of diagnostics, checks that the ids are positive and that the arrays that
!! the diagnostics need are allocated, fills the arrays of the fluxes with values that differ between fields and
!! points, and posts the diagnostics through a step in which the tracers and the layer thicknesses change, with a
!! time step of 600 s and a tracer that changes between preALE_tracer_diagnostics and postALE_tracer_diagnostics,
!! so that the variance decay is not zero.  The diagnostic manager is then closed, which writes the file
!! unit_test_diags.nc, and the 27 diagnostics that this module posts are read back and compared with closed forms
!! in MKS units, including the masked faces.  test_MOM_tracer_registry_diags_rescaled runs the same test with
!! dimensional rescaling, so that a missing or wrong conversion factor in a registration changes the values in
!! the file.
!!
!! test_MOM_tracer_registry_vardec_scale fails on purpose until a known bug is fixed (#366): the
!! tracer that is added for the variance decay of a tracer keeps a conc_scale of 1, so its checksums and
!! inventories are reported in internal units.
module MOM_tracer_registry_tests

use, intrinsic :: iso_fortran_env, only : error_unit
use MOM_diag_mediator, only : diag_grid_storage, enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : read_var, post_secs, missing
use MOM_io, only : vardesc, var_desc
use MOM_restart, only : MOM_restart_CS, restart_init, restart_end, query_initialized, set_initialized
use MOM_restart, only : save_restart
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real, check_real_array, remove_file
use MOM_time_manager, only : time_type, set_time
use MOM_tracer_registry, only : tracer_registry_type, tracer_type, tracer_registry_init, register_tracer
use MOM_tracer_registry, only : tracer_registry_end, lock_tracer_registry, tracer_name_lookup
use MOM_tracer_registry, only : register_tracer_diagnostics, preALE_tracer_diagnostics, postALE_tracer_diagnostics
use MOM_tracer_registry, only : post_tracer_diagnostics_at_sync, post_tracer_transport_diagnostics
use MOM_tracer_registry, only : post_tracer_integral_diagnostics, MOM_tracer_chksum, MOM_tracer_chkinv
use MOM_variables, only : thermo_var_ptrs
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite, nf90_inq_varid, nf90_get_att
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests, collect_vardec_scale_tests

integer, parameter :: max_lines = 20 !< The most lines of output that are read back
integer, parameter :: line_len = 200 !< The length of the lines of output that are read back
real, parameter :: posted_rtol = 1.0e-6 !< The tolerance of the values in the diagnostic file, which are written in
                                        !! single precision, relative to the expected values [nondim]

contains

!> Collect the tests of the tracer registry
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("a registry is created, locked and deallocated", test_init), &
    new_unittest("a tracer registered by name has the default properties", test_register_defaults), &
    new_unittest("the optional arguments of register_tracer set the properties of the tracer", test_register_all), &
    new_unittest("a tracer can be registered with a description", test_register_desc), &
    new_unittest("a registered tracer is written to the restart file", test_register_restart), &
    new_unittest("tracers are found by their whole name, whatever the case", test_name_lookup), &
    new_unittest("checksums of the tracers depend on the data and are reported in scaled units", test_chksum), &
    new_unittest("the inventories of tracers are the integrals of the concentration", test_chkinv), &
    new_unittest("diagnostics that are not requested are not registered", test_diags_not_requested) ]
end subroutine collect_tests

!> Collect the test of the diagnostics, which has to be run by a driver that requests the diagnostics
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics are registered and post the expected values", test_diagnostics) ]
end subroutine collect_diag_tests

!> Collect the test of the scale of the squared tracer, which fails until #366 is fixed, and has to
!! be run by a driver that requests the diagnostic sq_vardec
subroutine collect_vardec_scale_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("the squared tracer of the variance decay is in the squared units of the tracer "// &
                         "(#366)", test_vardec_scale) ]
end subroutine collect_vardec_scale_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> Send the output of the standard error unit to a file.  This is the same as capture_start in
!! MOM_forcing_type_tests.
subroutine capture_start(filename, stderr_name)
  character(len=*), intent(in)  :: filename    !< The name of the file that receives the output
  character(len=*), intent(out) :: stderr_name !< The file that the standard error unit was connected to, if any
  logical :: named ! True if the unit has a name that it can be reopened by

  stderr_name = ''
  inquire(unit=error_unit, named=named)
  if (named) inquire(unit=error_unit, name=stderr_name)
  close(error_unit)
  call remove_file(filename)
  open(unit=error_unit, file=filename, status='replace', action='write')
end subroutine capture_start

!> Reconnect the standard error unit and read back the lines that were written to the file, which is deleted.
!! This is the same as capture_end in MOM_forcing_type_tests.
subroutine capture_end(filename, stderr_name, lines, n_lines)
  character(len=*),        intent(in)    :: filename    !< The name of the file that received the output
  character(len=*),        intent(inout) :: stderr_name !< The file that the standard error unit was connected to
  character(len=line_len), intent(out)   :: lines(max_lines) !< The lines of output
  integer,                 intent(out)   :: n_lines     !< The number of lines of output
  integer :: unit, ios
  logical :: there ! True if the file that the unit was connected to exists

  close(error_unit)
  ! The unit is reconnected to the file that it was connected to, and it appends to it so that output that was
  ! redirected to a log is not overwritten.  The preconnected unit can have a name that is not a file, like 'stderr'
  ! with gfortran when the unit is not a terminal.
  there = .false.
  if (len_trim(stderr_name) > 0) inquire(file=trim(stderr_name), exist=there)
  if (.not.there) stderr_name = '/dev/stderr'
  ! A pipe or a terminal can not be positioned, so it is opened without a position if appending fails.
  open(unit=error_unit, file=trim(stderr_name), status='old', action='write', position='append', iostat=ios)
  if (ios /= 0) open(unit=error_unit, file=trim(stderr_name), status='old', action='write')
  lines(:) = '' ; n_lines = 0
  open(newunit=unit, file=filename, status='old', action='read')
  do
    read(unit, '(a)', iostat=ios) lines(min(n_lines+1, max_lines))
    if (ios /= 0) exit
    n_lines = min(n_lines + 1, max_lines)
  enddo
  close(unit, status='delete')
end subroutine capture_end

!> Return the first number that follows a label on a line of output, or a very large number if there is none
real function number_after(line, label)
  character(len=*), intent(in) :: line  !< A line of output
  character(len=*), intent(in) :: label !< The text that precedes the number
  integer :: p, ios

  number_after = huge(1.0)
  p = index(line, label)
  if (p == 0) return
  read(line(p+len(label):), *, iostat=ios) number_after
  if (ios /= 0) number_after = huge(1.0)
end function number_after

!> Allocate a tracer array that is uniform
subroutine alloc_tracer(fx, tr, value)
  type(test_fixture_type),         intent(in)  :: fx !< The model setup
  real, allocatable, target,       intent(out) :: tr(:,:,:) !< The tracer [conc]
  real,                            intent(in)  :: value !< The concentration [conc]

  allocate(tr(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=value)
end subroutine alloc_tracer

!> A value that differs between fields, points and layers, to fill the arrays of the fluxes [nondim]
real function flux_pattern(n, i, j, k)
  integer, intent(in) :: n !< The number of the field
  integer, intent(in) :: i !< The zonal index of the point
  integer, intent(in) :: j !< The meridional index of the point
  integer, intent(in) :: k !< The layer, or 0 for a vertically integrated field

  flux_pattern = (1.0 + 0.25*real(n)) * ((3.0 + 0.1*real(i)) - (0.07*real(j) - 0.03*real(k)))
  if (mod(n, 2) == 1) flux_pattern = -flux_pattern
end function flux_pattern

!> Fill a 3-d array, over its whole extent, with flux_pattern times a scale
subroutine fill_3d(arr, n, scale)
  real, dimension(:,:,:), pointer    :: arr   !< The array to fill [a]
  integer,                intent(in) :: n     !< The number of the field
  real,                   intent(in) :: scale !< The scale of the values [a]
  integer :: i, j, k

  do k=lbound(arr,3),ubound(arr,3) ; do j=lbound(arr,2),ubound(arr,2) ; do i=lbound(arr,1),ubound(arr,1)
    arr(i,j,k) = scale * flux_pattern(n, i, j, k)
  enddo ; enddo ; enddo
end subroutine fill_3d

!> Fill a 2-d array, over its whole extent, with flux_pattern for k = 0 times a scale
subroutine fill_2d(arr, n, scale)
  real, dimension(:,:), pointer    :: arr   !< The array to fill [a]
  integer,              intent(in) :: n     !< The number of the field
  real,                 intent(in) :: scale !< The scale of the values [a]
  integer :: i, j

  do j=lbound(arr,2),ubound(arr,2) ; do i=lbound(arr,1),ubound(arr,1)
    arr(i,j) = scale * flux_pattern(n, i, j, 0)
  enddo ; enddo
end subroutine fill_2d

!> Check the values of a diagnostic in the file against the expected values at the points where the mask is
!! positive, within a relative tolerance of posted_rtol, and that the other points have the missing value
subroutine check_posted(error, ncid, name, expected, mask)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: name !< The name of the diagnostic
  real,             intent(in) :: expected(:,:,:) !< The expected values at the output points, in MKS units [a]
  real,             intent(in) :: mask(:,:) !< The mask of the output points [nondim]
  real, allocatable :: vals(:) ! The values in the file [a]
  real :: rel_max ! The largest difference at an unmasked point, relative to the expected value [nondim]
  integer :: n, n_bad, ni, nj, i, j, k, m ! The number of values, of masked values that are not missing, and indices

  call read_var(ncid, name, vals, n)
  call check(error, n, size(expected), more="the number of values of "//name//" in the file")
  if (n /= size(expected)) return
  ni = size(expected, 1) ; nj = size(expected, 2)
  rel_max = 0.0 ; n_bad = 0
  do k=1,size(expected, 3) ; do j=1,nj ; do i=1,ni
    m = i + ni*(j-1) + ni*nj*(k-1)
    if (mask(i,j) > 0.0) then
      rel_max = max(rel_max, abs(vals(m) - expected(i,j,k)) / max(abs(expected(i,j,k)), tiny(1.0)))
    elseif (abs(vals(m) - missing) > 1.0e-6*missing) then
      n_bad = n_bad + 1
    endif
  enddo ; enddo ; enddo
  call check(error, n_bad, 0, more="the masked points of "//name//" have the missing value")
  call check_real(error, rel_max, 0.0, thr=posted_rtol, &
                  more="the largest relative difference of "//name//" in the file from the closed form")
end subroutine check_posted

! ----------------------------------------------------------------------------------------------------------------
!  Registration
! ----------------------------------------------------------------------------------------------------------------

!> A registry that is initialized has no tracers and is not locked, initializing it again leaves it as it is, it can
!! be locked, and ending it deallocates it.
subroutine test_init(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry
  real, allocatable, target :: tr(:,:,:) ! A tracer [conc]

  call test_fixture_init(fx, "registry_init")
  call alloc_tracer(fx, tr, 1.0)
  call check(error, associated(Reg), .false., more="the registry starts unassociated")
  call tracer_registry_init(fx%PF, Reg)
  call check(error, associated(Reg), .true., more="the registry is allocated")
  call check(error, Reg%ntr, 0, more="a new registry has no tracers")
  call check(error, Reg%locked, .false., more="a new registry is not locked")
  call register_tracer(tr, Reg, fx%PF, fx%G%HI, fx%GV, name='first')
  call tracer_registry_init(fx%PF, Reg)
  call check(error, Reg%ntr, 1, more="initializing a registry that exists leaves its tracers")
  call lock_tracer_registry(Reg)
  call check(error, Reg%locked, .true., more="the registry is locked")
  ! Registering a tracer in a locked registry is FATAL, which a test can not check.  Calling
  ! lock_tracer_registry with no registry gives a warning and then uses the null pointer (#369), so
  ! it is not tried either.
  call tracer_registry_end(Reg)
  call check(error, associated(Reg), .false., more="ending the registry deallocates it")
  ! A tracer that is registered with no registry creates the registry.
  call register_tracer(tr, Reg, fx%PF, fx%G%HI, fx%GV, name='second')
  call check(error, associated(Reg), .true., more="registering a tracer creates a registry")
  call check(error, Reg%ntr, 1, more="the new registry has the tracer")
  call tracer_registry_end(Reg)
  call test_fixture_end(fx)
end subroutine test_init

!> A tracer that is registered with only a name has the defaults of its properties, and the default scales of the
!! fluxes and their convergences include the concentration scale.
subroutine test_register_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry
  real, allocatable, target :: tr(:,:,:) ! A tracer [conc]

  call test_fixture_init(fx, "registry_defaults")
  call alloc_tracer(fx, tr, 2.0)
  call tracer_registry_init(fx%PF, Reg)
  call register_tracer(tr, Reg, fx%PF, fx%G%HI, fx%GV, name='Dye')
  call check(error, Reg%ntr, 1, more="one tracer is registered")
  call check(error, trim(Reg%Tr(1)%name), 'Dye', more="name")
  call check(error, trim(Reg%Tr(1)%longname), 'Dye', more="the long name defaults to the name")
  call check(error, trim(Reg%Tr(1)%units), 'Conc', more="default units")
  call check(error, trim(Reg%Tr(1)%cmor_name), '', more="no CMOR name")
  call check(error, trim(Reg%Tr(1)%cmor_units), 'Conc', more="the CMOR units default to the units")
  call check(error, trim(Reg%Tr(1)%cmor_longname), '', more="no CMOR long name")
  call check(error, trim(Reg%Tr(1)%flux_nameroot), 'Dye', more="the flux name root defaults to the name")
  call check(error, trim(Reg%Tr(1)%flux_longname), 'Dye', more="the flux long name defaults to the long name")
  call check(error, trim(Reg%Tr(1)%net_surfflux_name), 'KPP_netDye', more="default name of the KPP surface flux")
  call check(error, trim(Reg%Tr(1)%NLT_budget_name), 'KPP_NLT_Dye_budget', more="default name of the KPP budget")
  call check(error, trim(Reg%Tr(1)%net_surfflux_longname), &
             'Effective net surface dye flux, as used by [CVMix] KPP', more="default long name of the KPP flux")
  call check(error, trim(Reg%Tr(1)%flux_units), '', more="no flux units")
  call check(error, trim(Reg%Tr(1)%conv_units), '', more="no convergence units")
  call check(error, trim(Reg%Tr(1)%cmor_tendprefix), '', more="no CMOR tendency prefix")
  call check_real(error, Reg%Tr(1)%conc_scale, 1.0, more="default concentration scale")
  call check_real(error, Reg%Tr(1)%conc_underflow, 0.0, more="default underflow concentration")
  call check_real(error, Reg%Tr(1)%flux_scale, fx%GV%H_to_MKS, more="the flux scale is that of the thickness")
  call check_real(error, Reg%Tr(1)%conv_scale, fx%GV%H_to_MKS, more="the convergence scale is that of the thickness")
  call check(error, Reg%Tr(1)%diag_form, 1, more="default diagnostic form")
  call check(error, Reg%Tr(1)%advect_scheme, -1, more="default advection scheme")
  call check(error, Reg%Tr(1)%registry_diags, .false., more="no registry diagnostics by default")
  call check(error, associated(Reg%Tr(1)%t, tr), .true., more="the registry points at the array")
  call check(error, associated(Reg%Tr(1)%ad_x), .false., more="no advective flux array")
  Reg%Tr(1)%t(fx%G%isc,fx%G%jsc,1) = 5.0
  call check_real(error, tr(fx%G%isc,fx%G%jsc,1), 5.0, more="changes to the pointer are changes to the tracer")
  ! With a concentration scale, the default scales of the fluxes and convergences are the product of the scales of
  ! the thickness and of the concentration.
  call register_tracer(tr, Reg, fx%PF, fx%G%HI, fx%GV, name='Dye_scaled', conc_scale=2.0)
  call check_real(error, Reg%Tr(2)%flux_scale, 2.0*fx%GV%H_to_MKS, thr=0.0, &
                  more="the default flux scale includes the concentration scale")
  call check_real(error, Reg%Tr(2)%conv_scale, 2.0*fx%GV%H_to_MKS, thr=0.0, &
                  more="the default convergence scale includes the concentration scale")
  call tracer_registry_end(Reg)
  call test_fixture_end(fx)
end subroutine test_register_defaults

!> Every optional argument of register_tracer sets the property that it documents, a convergence scale takes
!! precedence over a flux scale, which is used for the convergence if there is no convergence scale, and the tracer
!! that is returned by Tr_out is the one in the registry.
subroutine test_register_all(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry
  type(tracer_type), pointer :: Tr_out => NULL() ! The registered tracer
  real, allocatable, target :: tr1(:,:,:), tr2(:,:,:) ! Tracers [conc]
  real, dimension(:,:,:), pointer :: adx => NULL(), ady => NULL(), dfx => NULL(), dfy => NULL() ! Flux diagnostics
                                                         ! [conc m3 s-1]
  real, dimension(:,:,:), pointer :: adv => NULL() ! The advective convergence diagnostic [conc m s-1]
  real, dimension(:,:), pointer :: adx2 => NULL(), ady2 => NULL(), dfx2 => NULL(), dfy2 => NULL() ! 2-d fluxes
                                                         ! [conc m3 s-1]

  call test_fixture_init(fx, "registry_all")
  call alloc_tracer(fx, tr1, 2.0) ; call alloc_tracer(fx, tr2, 3.0)
  allocate(adx(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(dfx(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(ady(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, fx%GV%ke), source=0.0)
  allocate(dfy(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, fx%GV%ke), source=0.0)
  allocate(adv(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(adx2(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(dfx2(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(ady2(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB), source=0.0)
  allocate(dfy2(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB), source=0.0)
  call tracer_registry_init(fx%PF, Reg)
  call register_tracer(tr1, Reg, fx%PF, fx%G%HI, fx%GV, name='salt', longname='Ocean salinity', units='ppt', &
                       cmor_name='so', cmor_units='1e-3', cmor_longname='Sea Water Salinity', &
                       net_surfflux_name='KPP_netSalt_x', NLT_budget_name='KPP_NLT_x', &
                       net_surfflux_longname='a net salt flux', OBC_inflow=1.0, ad_x=adx, ad_y=ady, df_x=dfx, &
                       df_y=dfy, ad_2d_x=adx2, ad_2d_y=ady2, df_2d_x=dfx2, df_2d_y=dfy2, advection_xy=adv, &
                       registry_diags=.true., conc_scale=0.5, flux_nameroot='S', flux_longname='Salt', &
                       flux_units='ppt m3 s-1', flux_scale=3.0, convergence_units='ppt m s-1', &
                       convergence_scale=4.0, cmor_tendprefix='osalt', diag_form=2, underflow_conc=1.0e-9, &
                       Tr_out=Tr_out, advect_scheme=2)
  call check(error, Reg%ntr, 1, more="one tracer is registered")
  call check(error, associated(Tr_out, Reg%Tr(1)), .true., more="Tr_out is the tracer in the registry")
  call check(error, trim(Reg%Tr(1)%name), 'salt', more="name")
  call check(error, trim(Reg%Tr(1)%longname), 'Ocean salinity', more="long name")
  call check(error, trim(Reg%Tr(1)%units), 'ppt', more="units")
  call check(error, trim(Reg%Tr(1)%cmor_name), 'so', more="CMOR name")
  call check(error, trim(Reg%Tr(1)%cmor_units), '1e-3', more="CMOR units")
  call check(error, trim(Reg%Tr(1)%cmor_longname), 'Sea Water Salinity', more="CMOR long name")
  call check(error, trim(Reg%Tr(1)%net_surfflux_name), 'KPP_netSalt_x', more="name of the KPP surface flux")
  call check(error, trim(Reg%Tr(1)%NLT_budget_name), 'KPP_NLT_x', more="name of the KPP budget")
  call check(error, trim(Reg%Tr(1)%net_surfflux_longname), 'a net salt flux', more="long name of the KPP flux")
  call check(error, trim(Reg%Tr(1)%flux_nameroot), 'S', more="flux name root")
  call check(error, trim(Reg%Tr(1)%flux_longname), 'Salt', more="flux long name")
  call check(error, trim(Reg%Tr(1)%flux_units), 'ppt m3 s-1', more="flux units")
  call check(error, trim(Reg%Tr(1)%conv_units), 'ppt m s-1', more="convergence units")
  call check(error, trim(Reg%Tr(1)%cmor_tendprefix), 'osalt', more="CMOR tendency prefix")
  call check_real(error, Reg%Tr(1)%conc_scale, 0.5, more="concentration scale")
  call check_real(error, Reg%Tr(1)%conc_underflow, 1.0e-9, more="underflow concentration")
  call check_real(error, Reg%Tr(1)%flux_scale, 3.0, more="flux scale")
  call check_real(error, Reg%Tr(1)%conv_scale, 4.0, more="the convergence scale is used over the flux scale")
  call check(error, Reg%Tr(1)%diag_form, 2, more="diagnostic form")
  call check(error, Reg%Tr(1)%advect_scheme, 2, more="advection scheme")
  call check(error, Reg%Tr(1)%registry_diags, .true., more="registry diagnostics")
  call check(error, associated(Reg%Tr(1)%ad_x, adx) .and. associated(Reg%Tr(1)%ad_y, ady), .true., &
             more="advective flux arrays")
  call check(error, associated(Reg%Tr(1)%df_x, dfx) .and. associated(Reg%Tr(1)%df_y, dfy), .true., &
             more="diffusive flux arrays")
  call check(error, associated(Reg%Tr(1)%ad2d_x, adx2) .and. associated(Reg%Tr(1)%ad2d_y, ady2), .true., &
             more="vertically integrated advective flux arrays")
  call check(error, associated(Reg%Tr(1)%df2d_x, dfx2) .and. associated(Reg%Tr(1)%df2d_y, dfy2), .true., &
             more="vertically integrated diffusive flux arrays")
  call check(error, associated(Reg%Tr(1)%advection_xy, adv), .true., more="advective convergence array")

  ! A second tracer, with a flux scale but no convergence scale and a flux name root that is empty.
  call register_tracer(tr2, Reg, fx%PF, fx%G%HI, fx%GV, name='age', flux_nameroot='', flux_longname='', &
                       flux_scale=6.0, conc_scale=2.0)
  call check(error, Reg%ntr, 2, more="two tracers are registered")
  call check_real(error, Reg%Tr(2)%conv_scale, 6.0, more="the convergence scale defaults to the flux scale")
  call check(error, trim(Reg%Tr(2)%flux_nameroot), 'age', more="an empty flux name root is not used")
  call check(error, trim(Reg%Tr(2)%flux_longname), 'age', more="an empty flux long name is not used")
  call check(error, trim(Reg%Tr(1)%name), 'salt', more="the first tracer is not changed by the second")
  call tracer_registry_end(Reg)
  call test_fixture_end(fx)
end subroutine test_register_all

!> A tracer can be registered from a description of a variable instead of a name, which gives its name, units, long
!! name and CMOR name, with the CMOR units that are the units.
subroutine test_register_desc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry
  real, allocatable, target :: tr(:,:,:) ! A tracer [conc]
  type(vardesc) :: vd ! The description of the tracer

  call test_fixture_init(fx, "registry_desc")
  call alloc_tracer(fx, tr, 2.0)
  call tracer_registry_init(fx%PF, Reg)
  vd = var_desc('oxygen', 'mol m-3', 'Dissolved oxygen', cmor_field_name='o2', cmor_longname='Moles of Oxygen')
  call register_tracer(tr, Reg, fx%PF, fx%G%HI, fx%GV, tr_desc=vd)
  call check(error, trim(Reg%Tr(1)%name), 'oxygen', more="name from the description")
  call check(error, trim(Reg%Tr(1)%units), 'mol m-3', more="units from the description")
  call check(error, trim(Reg%Tr(1)%longname), 'Dissolved oxygen', more="long name from the description")
  call check(error, trim(Reg%Tr(1)%cmor_name), 'o2', more="CMOR name from the description")
  call check(error, trim(Reg%Tr(1)%cmor_longname), 'Moles of Oxygen', more="CMOR long name from the description")
  call check(error, trim(Reg%Tr(1)%cmor_units), 'mol m-3', more="the CMOR units are the units")
  call check(error, trim(Reg%Tr(1)%flux_nameroot), 'oxygen', more="the flux name root is the name")
  ! Giving both a name and a description is discouraged, and the name is used.
  call register_tracer(tr, Reg, fx%PF, fx%G%HI, fx%GV, name='o2_name', tr_desc=vd)
  call check(error, trim(Reg%Tr(2)%name), 'o2_name', more="the name is used when there is also a description")
  call tracer_registry_end(Reg)
  call test_fixture_end(fx)
end subroutine test_register_desc

!> A tracer that is registered with a restart control structure is one of its restart fields, which can be marked
!! as initialized by name, as the fields that are not registered cannot.  The restart file holds the tracers in the
!! units that their conc_scale converts to, with their units and long names.
subroutine test_register_restart(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry
  type(MOM_restart_CS), pointer :: restart_CS => NULL() ! The restart control structure
  real, allocatable, target :: tr1(:,:,:), tr2(:,:,:) ! Tracers [conc]
  real, allocatable :: vals(:) ! The values of a variable in the restart file [conc]
  character(len=*), parameter :: fn = "MOM_tracer_registry_restart.nc" ! The restart file
  character(len=40) :: att ! An attribute of a variable in the restart file
  integer :: i, j, k, n, ncid, vid, ierr

  call test_fixture_init(fx, "registry_restart", [character(len=50) :: 'RESTARTFILE = MOM_tracer_registry_restart'])
  call remove_file(fn)
  call alloc_tracer(fx, tr1, 2.0) ; call alloc_tracer(fx, tr2, 3.0)
  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    tr1(i,j,k) = 2.0 + 0.25*real(i) - 0.125*real(j) + 0.5*real(k)
    tr2(i,j,k) = 3.0 + 0.125*real(i*j) + 0.25*real(k)
  enddo ; enddo ; enddo
  call restart_init(fx%PF, restart_CS)
  call tracer_registry_init(fx%PF, Reg)
  call register_tracer(tr1, Reg, fx%PF, fx%G%HI, fx%GV, name='in_restart', restart_CS=restart_CS)
  call register_tracer(tr2, Reg, fx%PF, fx%G%HI, fx%GV, name='optional', restart_CS=restart_CS, mandatory=.false., &
                       conc_scale=2.0, units='kg m-3', longname='An optional tracer')
  call check(error, query_initialized('in_restart', restart_CS), .false., more="the restart field starts uninitialized")
  call set_initialized('in_restart', restart_CS)
  call check(error, query_initialized('in_restart', restart_CS), .true., more="the restart field can be initialized")
  call check(error, query_initialized('optional', restart_CS), .false., more="the second field is not initialized")
  call set_initialized('not_a_field', restart_CS)
  call check(error, query_initialized('not_a_field', restart_CS), .false., more="an unregistered field has no state")

  ! The restart file holds the tracers times their conc_scale, as the restart files hold MKS values.  Whether a
  ! field is mandatory only matters when a restart file without it is read, which is FATAL, so it is not checked.
  call save_restart('./', set_time(0, 1), fx%G, restart_CS, GV=fx%GV)
  ierr = nf90_open(fn, nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the restart file can be opened")
  if (ierr == nf90_noerr) then
    call read_var(ncid, 'in_restart', vals, n)
    call check(error, n > 0, more="the first tracer is in the restart file")
    if (n > 0) call check_real_array(error, vals, pack(tr1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:), .true.), &
                                     thr=0.0, more="the first tracer in the restart file, which has no conc_scale")
    call read_var(ncid, 'optional', vals, n)
    call check(error, n > 0, more="the second tracer is in the restart file")
    if (n > 0) call check_real_array(error, vals, pack(2.0*tr2(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:), .true.), &
                                     thr=0.0, more="the second tracer in the restart file is converted with its "// &
                                     "conc_scale of 2")
    att = '' ; ierr = nf90_inq_varid(ncid, 'optional', vid)
    if (ierr == nf90_noerr) ierr = nf90_get_att(ncid, vid, 'units', att)
    call check(error, trim(att), 'kg m-3', more="the units of the tracer in the restart file")
    att = '' ; ierr = nf90_inq_varid(ncid, 'optional', vid)
    if (ierr == nf90_noerr) ierr = nf90_get_att(ncid, vid, 'long_name', att)
    call check(error, trim(att), 'An optional tracer', more="the long name of the tracer in the restart file")
    att = '' ; ierr = nf90_inq_varid(ncid, 'in_restart', vid)
    if (ierr == nf90_noerr) ierr = nf90_get_att(ncid, vid, 'units', att)
    call check(error, trim(att), 'Conc', more="the default units of a tracer in the restart file")
    ierr = nf90_close(ncid)
  endif
  call remove_file(fn)
  call tracer_registry_end(Reg)
  call restart_end(restart_CS)
  call test_fixture_end(fx)
end subroutine test_register_restart

!> Tracers are found by name with no regard for the case of the letters, and the index and tracer are those of
!! the registry.  A name is only found if it is the whole name of a tracer, so that a name that starts with the name
!! of a tracer, or the start of the name of a tracer, is not found as that tracer.
subroutine test_name_lookup(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(tracer_registry_type), pointer :: Reg => NULL(), Reg2 => NULL() ! Tracer registries
  type(tracer_type), pointer :: found => NULL() ! The tracer that is found
  real, allocatable, target :: tr1(:,:,:), tr2(:,:,:), tr3(:,:,:) ! Tracers [conc]
  character(len=32) :: query ! The name that is looked up
  integer :: n

  call test_fixture_init(fx, "registry_lookup")
  call alloc_tracer(fx, tr1, 1.0) ; call alloc_tracer(fx, tr2, 2.0) ; call alloc_tracer(fx, tr3, 3.0)
  call tracer_registry_init(fx%PF, Reg)
  call register_tracer(tr1, Reg, fx%PF, fx%G%HI, fx%GV, name='Alpha')
  call register_tracer(tr2, Reg, fx%PF, fx%G%HI, fx%GV, name='beta')
  call register_tracer(tr3, Reg, fx%PF, fx%G%HI, fx%GV, name='GAMMA')
  call register_tracer(tr1, Reg, fx%PF, fx%G%HI, fx%GV, name='dye')
  call register_tracer(tr2, Reg, fx%PF, fx%G%HI, fx%GV, name='dye2')
  query = 'beta'
  call tracer_name_lookup(Reg, n, found, query)
  call check(error, n, 2, more="index of an exact name")
  call check(error, associated(found, Reg%Tr(2)), .true., more="tracer of an exact name")
  query = 'ALPHA'
  call tracer_name_lookup(Reg, n, found, query)
  call check(error, n, 1, more="index of a name in other case")
  call check(error, associated(found%t, tr1), .true., more="tracer array of a name in other case")
  query = 'gamma'
  call tracer_name_lookup(Reg, n, found, query)
  call check(error, n, 3, more="index of a name in lower case")
  call check_real(error, found%t(fx%G%isc,fx%G%jsc,1), 3.0, more="values of the tracer that is found")
  query = 'dye2'
  call tracer_name_lookup(Reg, n, found, query)
  call check(error, n, 5, more="a name that starts with the name of an earlier tracer is not found as that tracer")
  call check(error, associated(found, Reg%Tr(5)), .true., more="the tracer of dye2 is the fifth")
  query = 'dye'
  call tracer_name_lookup(Reg, n, found, query)
  call check(error, n, 4, more="index of dye")

  ! In the other order, a name that is the start of the name of an earlier tracer is not found as that tracer.
  call tracer_registry_init(fx%PF, Reg2)
  call register_tracer(tr2, Reg2, fx%PF, fx%G%HI, fx%GV, name='dye2')
  call register_tracer(tr1, Reg2, fx%PF, fx%G%HI, fx%GV, name='Dye')
  query = 'DYE'
  call tracer_name_lookup(Reg2, n, found, query)
  call check(error, n, 2, more="a name that is the start of the name of an earlier tracer is not found as that one")
  call check(error, associated(found%t, tr1), .true., more="the array of Dye is found")
  call tracer_registry_end(Reg2)
  call tracer_registry_end(Reg)
  call test_fixture_end(fx)
end subroutine test_name_lookup

! ----------------------------------------------------------------------------------------------------------------
!  Checksums and inventories
! ----------------------------------------------------------------------------------------------------------------

!> The checksums of a tracer array are reported with the mean, minimum and maximum of the concentration in its
!! scaled units, as one line per tracer, with the same text for the same data and different text for different
!! data, whether they are of an array of tracers or a registry.
subroutine test_chksum(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry
  real, allocatable, target :: tr1(:,:,:), tr2(:,:,:) ! Tracers [conc]
  character(len=line_len) :: lines(max_lines), first(max_lines) ! Lines of output
  character(len=256) :: stderr_name ! The file that the standard error unit was connected to
  integer :: n_lines, n_first

  call test_fixture_init(fx, "MOM_tracer_registry_chksum")
  call alloc_tracer(fx, tr1, 3.0) ; call alloc_tracer(fx, tr2, 7.0)
  tr2(fx%G%isc,fx%G%jsc,2) = 11.0
  call tracer_registry_init(fx%PF, Reg)
  call register_tracer(tr1, Reg, fx%PF, fx%G%HI, fx%GV, name='first', conc_scale=2.0)
  call register_tracer(tr2, Reg, fx%PF, fx%G%HI, fx%GV, name='second')

  call capture_start("MOM_tracer_registry_chksum_array.out", stderr_name)
  call MOM_tracer_chksum("array ", Reg%Tr(1:2), 2, fx%G)
  call capture_end("MOM_tracer_registry_chksum_array.out", stderr_name, first, n_first)
  ! Each tracer has a line of statistics and a line with its bitcount checksum.
  call check(error, n_first, 4, more="two lines are written for each tracer")
  call check(error, index(first(1), 'array first') > 0 .and. index(first(2), 'array first') > 0, .true., &
             more="the lines of the first tracer have its label")
  call check(error, index(first(3), 'array second') > 0 .and. index(first(4), 'array second') > 0, .true., &
             more="the lines of the second tracer have its label")
  call check_real(error, number_after(first(1), 'mean='), 6.0, thr=1.0e-12, &
                  more="the mean of the first tracer is in its scaled units")
  call check_real(error, number_after(first(1), 'min='), 6.0, thr=1.0e-12, more="the minimum of the first tracer")
  call check_real(error, number_after(first(3), 'min='), 7.0, thr=1.0e-12, more="the minimum of the second tracer")
  call check_real(error, number_after(first(3), 'max='), 11.0, thr=1.0e-12, more="the maximum of the second tracer")
  call check_real(error, number_after(first(3), 'mean='), (7.0*59.0 + 11.0) / 60.0, thr=1.0e-12, &
                  more="the mean of the second tracer, which has 60 points, one of which is different")
  call check(error, number_after(first(2), 'c=') > 0.0, .true., more="the checksum of the first tracer is not zero")

  call capture_start("MOM_tracer_registry_chksum_reg.out", stderr_name)
  call MOM_tracer_chksum("array ", Reg, fx%G)
  call capture_end("MOM_tracer_registry_chksum_reg.out", stderr_name, lines, n_lines)
  call check(error, n_lines, n_first, more="the registry has the same number of lines as the array")
  call check(error, all(lines(1:4) == first(1:4)), .true., more="the registry has the same checksums as the array")

  tr1(fx%G%isc+1,fx%G%jsc+1,3) = 3.5
  call capture_start("MOM_tracer_registry_chksum_changed.out", stderr_name)
  call MOM_tracer_chksum("array ", Reg, fx%G)
  call capture_end("MOM_tracer_registry_chksum_changed.out", stderr_name, lines, n_lines)
  call check(error, lines(2) /= first(2), .true., more="a change in the first tracer changes its checksum")
  call check(error, lines(4) == first(4) .and. lines(3) == first(3), .true., more="the second tracer is not affected")
  call check_real(error, number_after(lines(1), 'max='), 7.0, thr=1.0e-12, more="the maximum of the changed tracer")

  ! A registry that does not exist has no tracers to write.
  call tracer_registry_end(Reg)
  call capture_start("MOM_tracer_registry_chksum_none.out", stderr_name)
  call MOM_tracer_chksum("array ", Reg, fx%G)
  call capture_end("MOM_tracer_registry_chksum_none.out", stderr_name, lines, n_lines)
  call check(error, n_lines, 0, more="a registry that does not exist writes nothing")
  call test_fixture_end(fx)
end subroutine test_chksum

!> The inventory of a tracer is the sum over the ocean points of the domain of the concentration in its scaled units
!! times the volume (or mass) of the layers.  The tracers, the layer thicknesses and the areas of the cells all
!! vary from point to point, and the inventories of the array and registry forms agree with a direct sum to 1e-13,
!! also with a land point, which is not counted.
subroutine test_chkinv(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry
  type(shared_grid_copy) :: grid_copy ! A copy of the shared grid, which the test changes
  real, allocatable, target :: tr1(:,:,:), tr2(:,:,:), h(:,:,:) ! Tracers [conc] and thicknesses [H ~> m or kg m-2]
  character(len=line_len) :: lines(max_lines) ! Lines of output
  character(len=256) :: stderr_name ! The file that the standard error unit was connected to
  real :: inv1, inv2 ! The inventories of the two tracers in the test [conc m3] or [conc kg]
  real :: vol ! The volume or mass of a cell [m3] or [kg]
  integer :: i, j, k, n_lines, land

  call test_fixture_init(fx, "MOM_tracer_registry_chkinv")
  call save_shared_grid(fx, grid_copy)
  call alloc_tracer(fx, tr1, 3.0) ; call alloc_tracer(fx, tr2, 7.0)
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    tr1(i,j,k) = 3.0 + 0.5*real(i) - 0.25*real(j*k)
    tr2(i,j,k) = 7.0 + 0.125*real(i*k) + 0.75*real(j)
    h(i,j,k) = (50.0 + 10.0*real(k) + 3.0*real(i) - 2.0*real(j)) * fx%GV%m_to_H
  enddo ; enddo ; enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    fx%G%areaT(i,j) = fx%G%areaT(i,j) * (1.0 + 0.1*real(i - fx%G%isc) + 0.05*real(j - fx%G%jsc))
  enddo ; enddo
  call tracer_registry_init(fx%PF, Reg)
  call register_tracer(tr1, Reg, fx%PF, fx%G%HI, fx%GV, name='first', conc_scale=2.0)
  call register_tracer(tr2, Reg, fx%PF, fx%G%HI, fx%GV, name='second')

  ! The first pass has every point as ocean, the second has a land point.
  do land=0,1
    if (land == 1) fx%G%mask2dT(fx%G%isc+1,fx%G%jsc) = 0.0
    inv1 = 0.0 ; inv2 = 0.0
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      vol = ((h(i,j,k) * fx%GV%H_to_MKS) * (fx%G%areaT(i,j) * fx%US%L_to_m**2)) * fx%G%mask2dT(i,j)
      inv1 = inv1 + (2.0 * tr1(i,j,k)) * vol
      inv2 = inv2 + tr2(i,j,k) * vol
    enddo ; enddo ; enddo

    call capture_start("MOM_tracer_registry_chkinv_array.out", stderr_name)
    call MOM_tracer_chkinv("inv", fx%G, fx%GV, h, Reg%Tr(1:2), 2)
    call capture_end("MOM_tracer_registry_chkinv_array.out", stderr_name, lines, n_lines)
    call check(error, n_lines, 2, more="an inventory is written for each tracer")
    ! The name is truncated to five characters in the inventory lines.
    call check_real(error, number_after(lines(1), 'first'), inv1, thr=1.0e-13, rel=.true., &
                    more="inventory of the first tracer, in its scaled units, by the array form")
    call check_real(error, number_after(lines(2), 'secon'), inv2, thr=1.0e-13, rel=.true., &
                    more="inventory of the second tracer, by the array form")
    call check(error, index(lines(1), 'inv') > 0, .true., more="the label is on the line")

    call capture_start("MOM_tracer_registry_chkinv_reg.out", stderr_name)
    call MOM_tracer_chkinv("inv", fx%G, fx%GV, h, Reg)
    call capture_end("MOM_tracer_registry_chkinv_reg.out", stderr_name, lines, n_lines)
    call check(error, n_lines, 2, more="an inventory is written for each tracer of the registry")
    call check_real(error, number_after(lines(1), 'first'), inv1, thr=1.0e-13, rel=.true., &
                    more="inventory of the first tracer, in its scaled units, by the registry form")
    call check_real(error, number_after(lines(2), 'secon'), inv2, thr=1.0e-13, rel=.true., &
                    more="inventory of the second tracer, by the registry form")
  enddo
  call restore_shared_grid(fx, grid_copy)

  call tracer_registry_end(Reg)
  call capture_start("MOM_tracer_registry_chkinv_none.out", stderr_name)
  call MOM_tracer_chkinv("inv", fx%G, fx%GV, h, Reg)
  call capture_end("MOM_tracer_registry_chkinv_none.out", stderr_name, lines, n_lines)
  call check(error, n_lines, 0, more="a registry that does not exist has no inventory")
  call test_fixture_end(fx)
end subroutine test_chkinv

! ----------------------------------------------------------------------------------------------------------------
!  Diagnostics
! ----------------------------------------------------------------------------------------------------------------

!> Diagnostics that are not requested are not registered, so that registering the diagnostics of tracers with
!! registry diagnostics gives no ids and allocates none of the arrays for fluxes, and tracers that do not use the
!! registry for diagnostics are skipped.  The routines that post diagnostics do nothing and do not change the
!! tracers or the previous values.
subroutine test_diags_not_requested(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry
  real, allocatable, target :: tr1(:,:,:), tr2(:,:,:), h(:,:,:) ! Tracers [conc] and thicknesses [H ~> m or kg m-2]
  type(diag_grid_storage) :: diag_prev ! The diagnostic grids at the previous step
  type(thermo_var_ptrs) :: tv ! An empty thermodynamic state
  real :: before ! A concentration before the routines [conc]

  call test_fixture_init(fx, "registry_no_diags")
  call alloc_tracer(fx, tr1, 3.0) ; call alloc_tracer(fx, tr2, 7.0)
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=100.0*fx%GV%m_to_H)
  call tracer_registry_init(fx%PF, Reg)
  call register_tracer(tr1, Reg, fx%PF, fx%G%HI, fx%GV, name='quiet', registry_diags=.true., flux_nameroot='q', &
                       convergence_scale=0.001*fx%GV%H_to_kg_m2)
  call register_tracer(tr2, Reg, fx%PF, fx%G%HI, fx%GV, name='loud', registry_diags=.true., diag_form=2, &
                       cmor_name='ld', cmor_longname='A Loud Tracer', cmor_tendprefix='ld')
  call register_tracer(tr2, Reg, fx%PF, fx%G%HI, fx%GV, name='skipped')
  call register_tracer_diagnostics(Reg, h, fx%Time, fx%diag, fx%G, fx%GV, fx%US, use_ALE=.true., use_KPP=.true.)
  call check(error, Reg%ntr, 3, more="no squared tracers are added when their diagnostic is not requested")
  call check(error, Reg%Tr(1)%id_tr < 1 .and. Reg%Tr(1)%id_adx < 1 .and. Reg%Tr(1)%id_tendency < 1, .true., &
             more="no diagnostics of the first tracer are registered")
  call check(error, Reg%Tr(2)%id_tr < 1 .and. Reg%Tr(2)%id_dfxy_cont < 1 .and. Reg%Tr(2)%id_trxh_tendency < 1, &
             .true., more="no diagnostics of the second tracer are registered")
  call check(error, associated(Reg%Tr(1)%ad_x) .or. associated(Reg%Tr(1)%t_prev) .or. &
             associated(Reg%Tr(2)%advection_xy), .false., more="no arrays for diagnostics are allocated")
  call check(error, Reg%Tr(3)%id_tr < 1, .true., more="a tracer that does not use the registry is skipped")

  diag_prev%num_diag_coords = 0
  allocate(diag_prev%h_state(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=h)
  tr1(fx%G%isc,fx%G%jsc,2) = 4.0
  before = tr1(fx%G%isc,fx%G%jsc,2)
  call preALE_tracer_diagnostics(Reg, fx%G, fx%GV)
  call postALE_tracer_diagnostics(Reg, fx%G, fx%GV, fx%diag, 1.0*fx%US%s_to_T)
  call post_tracer_diagnostics_at_sync(Reg, h, diag_prev, fx%diag, fx%G, fx%GV, 1.0*fx%US%s_to_T)
  call post_tracer_transport_diagnostics(fx%G, fx%GV, Reg, h, fx%diag)
  call post_tracer_integral_diagnostics(fx%G, fx%GV, fx%US, Reg, h, tv, fx%diag)
  call check_real(error, tr1(fx%G%isc,fx%G%jsc,2), before, thr=0.0, more="posting does not change a tracer")
  call tracer_registry_end(Reg)
  call test_fixture_end(fx)
end subroutine test_diags_not_requested

!> The diagnostics of a tracer are registered, with the arrays that they need, and posted, in a driver that requests
!! all of the diagnostics of the first tracer, with the labels of the first form, and some of those of the second.
!! The arrays of the fluxes are filled with values that differ between fields, points and layers, and the
!! diagnostics are posted through a step of 600 s in which the layers, which are uneven, change in thickness:
!!  1. The transport diagnostics are posted with the tracer at the start of the step, t0.
!!  2. preALE_tracer_diagnostics sets the squared tracer to t0**2, and the tracer is then changed to t_b, as the
!!     remapping would, so the variance decay that postALE_tracer_diagnostics posts is (t0**2 - t_b**2) / dt.
!!  3. The tracer changes to t_c and the thicknesses from h0 to h1, and the tracer, its tendency and the tendency of
!!     its content are posted at the synchronization, with the vertical integrals and the surface values.
!! The diagnostic manager is then closed, which writes the posted values to the file unit_test_diags.nc, and the 27
!! diagnostics that this module posts are read back and compared with closed forms in MKS units.  The other 17 that
!! the driver requests are posted by other modules.
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry
  real, allocatable, target :: tr1(:,:,:), tr2(:,:,:) ! Tracers [conc]
  real, allocatable :: h0(:,:,:), h1(:,:,:) ! Layer thicknesses before and after the step [H ~> m or kg m-2]
  real, allocatable :: h0_m(:,:,:), h1_m(:,:,:) ! Layer thicknesses before and after the step [m]
  real, allocatable :: t0(:,:,:), t_b(:,:,:), t_c(:,:,:) ! The first tracer at the start of the step, after the
                                                         ! remapping and at the end of the step [conc]
  real, allocatable :: s0(:,:,:), s_c(:,:,:) ! The second tracer at the start and at the end of the step [conc]
  real, allocatable :: want(:,:,:) ! The expected values of a diagnostic [various]
  real, allocatable :: mask_h(:,:), mask_u(:,:), mask_v(:,:) ! The masks of the output points [nondim]
  type(diag_grid_storage) :: diag_prev ! The diagnostic grids at the previous step
  type(thermo_var_ptrs) :: tv ! An empty thermodynamic state
  type(time_type) :: t_post ! The time of the posts, at the end of the first output interval
  real, parameter :: dt_s = 600.0 ! The time step [s]
  real, parameter :: cs = 2.0 ! The concentration scale of the first tracer [nondim]
  real :: dt ! The time step [T ~> s]
  real :: flux_in ! The internal value of a flux of 1 m3 s-1 [H L2 T-1 m-3 s ~> 1]
  real :: conv_in ! The internal value of a convergence of 1 m s-1 [H T-1 m-1 s ~> 1]
  real :: ztop ! The depth of the top of a layer [m]
  logical :: have_arrays ! True if the arrays that the diagnostics need are allocated
  integer :: i, j, k, m2, is, ie, js, je, IsB, IeB, JsB, JeB, nz, ncid, ierr

  call test_fixture_init(fx, "registry_diags")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  IsB = fx%G%IscB ; IeB = fx%G%IecB ; JsB = fx%G%JscB ; JeB = fx%G%JecB
  dt = dt_s * fx%US%s_to_T
  flux_in = fx%GV%m_to_H * fx%US%m_to_L**2 * fx%US%T_to_s
  conv_in = fx%GV%m_to_H * fx%US%T_to_s
  call alloc_tracer(fx, tr1, 0.0) ; call alloc_tracer(fx, tr2, 0.0)
  allocate(h0(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=0.0)
  allocate(h1, h0_m, h1_m, t0, t_b, t_c, s0, s_c, source=h0)
  ! The values are positive everywhere, and t0 > t_b and t_c > t0, so none of the expected values is zero.
  do k=1,nz ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    h0_m(i,j,k) = 20.0 + 15.0*real(k) + 2.0*real(i-is+1) + 3.0*real(j-js+1)
    h1_m(i,j,k) = h0_m(i,j,k) + (4.0*real(k) + real(i-is+1))
    t0(i,j,k) = 3.0 + 0.5*real(i-is+1) - 0.25*real(j-js+1) + 0.1*real(k)
    t_b(i,j,k) = t0(i,j,k) - (0.1 + 0.02*real(k) + 0.01*real(i-is+1))
    t_c(i,j,k) = t_b(i,j,k) + 0.3
    s0(i,j,k) = 7.0 - 0.5*real(k) + 0.1*real((i-is+1)*(j-js+1))
    s_c(i,j,k) = s0(i,j,k) + 0.5
  enddo ; enddo ; enddo
  h0(:,:,:) = h0_m(:,:,:) * fx%GV%m_to_H ; h1(:,:,:) = h1_m(:,:,:) * fx%GV%m_to_H
  tr1(:,:,:) = t0(:,:,:) ; tr2(:,:,:) = s0(:,:,:)

  call tracer_registry_init(fx%PF, Reg)
  call register_tracer(tr1, Reg, fx%PF, fx%G%HI, fx%GV, name='tra', registry_diags=.true., conc_scale=cs)
  call register_tracer(tr2, Reg, fx%PF, fx%G%HI, fx%GV, name='trb', registry_diags=.true., diag_form=2, &
                       cmor_name='trbc', cmor_longname='B Tracer', cmor_tendprefix='trb')
  call register_tracer_diagnostics(Reg, h0, fx%Time, fx%diag, fx%G, fx%GV, fx%US, use_ALE=.true., use_KPP=.true.)

  call check(error, Reg%ntr, 3, more="the squared first tracer is added to the registry")
  call check(error, Reg%Tr(1)%ind_tr_squared, 3, more="the index of the squared first tracer")
  call check(error, Reg%Tr(2)%ind_tr_squared, -1, more="the second tracer has no squared tracer")
  call check(error, trim(Reg%Tr(3)%name), 'tra2', more="the name of the squared tracer")
  call check(error, Reg%Tr(3)%registry_diags, .false., more="the squared tracer has no diagnostics")
  call check(error, Reg%Tr(1)%id_tr > 0 .and. Reg%Tr(1)%id_tr_post_horzn > 0, .true., more="tracer and post_horzn ids")
  call check(error, Reg%Tr(1)%id_adx > 0 .and. Reg%Tr(1)%id_ady > 0, .true., more="advective flux ids")
  call check(error, Reg%Tr(1)%id_adx_resolved > 0 .and. Reg%Tr(1)%id_ady_resolved > 0, .true., more="resolved ids")
  call check(error, Reg%Tr(1)%id_adx_param > 0 .and. Reg%Tr(1)%id_ady_param > 0, .true., more="parameterized ids")
  call check(error, Reg%Tr(1)%id_dfx > 0 .and. Reg%Tr(1)%id_dfy > 0, .true., more="diffusive flux ids")
  call check(error, Reg%Tr(1)%id_hbd_dfx > 0 .and. Reg%Tr(1)%id_hbd_dfy > 0, .true., more="boundary diffusion ids")
  call check(error, Reg%Tr(1)%id_adx_2d > 0 .and. Reg%Tr(1)%id_ady_2d > 0, .true., more="2d advective ids")
  call check(error, Reg%Tr(1)%id_dfx_2d > 0 .and. Reg%Tr(1)%id_dfy_2d > 0, .true., more="2d diffusive ids")
  call check(error, Reg%Tr(1)%id_hbd_dfx_2d > 0 .and. Reg%Tr(1)%id_hbd_dfy_2d > 0, .true., more="2d boundary ids")
  call check(error, Reg%Tr(1)%id_adv_xy > 0 .and. Reg%Tr(1)%id_adv_xy_2d > 0, .true., more="convergence ids")
  call check(error, Reg%Tr(1)%id_tendency > 0 .and. Reg%Tr(1)%id_trxh_tendency > 0 .and. &
             Reg%Tr(1)%id_trxh_tendency_2d > 0, .true., more="tendency ids")
  call check(error, Reg%Tr(1)%id_dfxy_cont > 0 .and. Reg%Tr(1)%id_dfxy_cont_2d > 0 .and. &
             Reg%Tr(1)%id_dfxy_conc > 0, .true., more="neutral diffusion tendency ids")
  call check(error, Reg%Tr(1)%id_hbdxy_cont > 0 .and. Reg%Tr(1)%id_hbdxy_cont_2d > 0 .and. &
             Reg%Tr(1)%id_hbdxy_conc > 0, .true., more="boundary diffusion tendency ids")
  call check(error, Reg%Tr(1)%id_remap_conc > 0 .and. Reg%Tr(1)%id_remap_cont > 0 .and. &
             Reg%Tr(1)%id_remap_cont_2d > 0, .true., more="remapping tendency ids")
  call check(error, Reg%Tr(1)%id_tr_vardec > 0, .true., more="variance decay id")
  call check(error, Reg%Tr(1)%id_zint > 0 .and. Reg%Tr(1)%id_zint_100m > 0 .and. Reg%Tr(1)%id_surf > 0, .true., &
             more="integral and surface ids")
  call check(error, Reg%Tr(1)%id_net_surfflux > 0 .and. Reg%Tr(1)%id_NLT_tendency > 0 .and. &
             Reg%Tr(1)%id_NLT_budget > 0, .true., more="KPP ids")
  call check(error, Reg%Tr(2)%id_tr > 0 .and. Reg%Tr(2)%id_dfx > 0 .and. Reg%Tr(2)%id_trxh_tendency > 0 .and. &
             Reg%Tr(2)%id_dfxy_cont > 0, .true., more="ids of the second form of labels")
  call check(error, Reg%Tr(2)%id_tr_vardec < 1 .and. Reg%Tr(2)%id_tendency < 1, .true., &
             more="diagnostics that are not requested have no ids")
  have_arrays = associated(Reg%Tr(1)%ad_x) .and. associated(Reg%Tr(1)%ad_y) .and. &
                associated(Reg%Tr(1)%ad_x_resolved) .and. associated(Reg%Tr(1)%ad_y_resolved) .and. &
                associated(Reg%Tr(1)%ad_x_param) .and. associated(Reg%Tr(1)%ad_y_param) .and. &
                associated(Reg%Tr(1)%df_x) .and. associated(Reg%Tr(1)%df_y) .and. &
                associated(Reg%Tr(1)%ad2d_x) .and. associated(Reg%Tr(1)%ad2d_y) .and. &
                associated(Reg%Tr(1)%df2d_x) .and. associated(Reg%Tr(1)%df2d_y) .and. &
                associated(Reg%Tr(1)%advection_xy) .and. associated(Reg%Tr(1)%hbd_dfx_2d) .and. &
                associated(Reg%Tr(2)%df_x) .and. associated(Reg%Tr(2)%df_y) .and. &
                associated(Reg%Tr(1)%t_prev) .and. associated(Reg%Tr(1)%Trxh_prev) .and. &
                associated(Reg%Tr(2)%Trxh_prev) .and. (Reg%ntr == 3)
  call check(error, have_arrays, more="the arrays of the fluxes and of the previous values are allocated")
  call check(error, associated(Reg%Tr(2)%t_prev), .false., more="no previous values for a tendency not requested")
  ! The rest of the test needs these arrays.
  if (.not.have_arrays) then
    call tracer_registry_end(Reg) ; call test_fixture_end(fx) ; return
  endif
  call check_real_array(error, pack(Reg%Tr(1)%t_prev(is:ie,js:je,:), .true.), pack(t0(is:ie,js:je,:), .true.), &
                        more="the previous tracer is the tracer when the diagnostics are registered")
  call check_real_array(error, pack(Reg%Tr(1)%Trxh_prev(is:ie,js:je,:), .true.), &
                        pack(t0(is:ie,js:je,:) * h0(is:ie,js:je,:), .true.), &
                        more="the previous content is the tracer times the thickness")

  ! The fluxes in internal units, which are those in MKS units without the concentration scale times flux_in
  ! or conv_in.  The 2-d fluxes are posted as they are, not as the sums of the 3-d ones.
  call fill_3d(Reg%Tr(1)%ad_x, 1, flux_in) ; call fill_3d(Reg%Tr(1)%ad_y, 2, flux_in)
  call fill_3d(Reg%Tr(1)%ad_x_resolved, 3, flux_in) ; call fill_3d(Reg%Tr(1)%ad_y_resolved, 4, flux_in)
  call fill_3d(Reg%Tr(1)%ad_x_param, 5, flux_in) ; call fill_3d(Reg%Tr(1)%ad_y_param, 6, flux_in)
  call fill_3d(Reg%Tr(1)%df_x, 7, flux_in) ; call fill_3d(Reg%Tr(1)%df_y, 8, flux_in)
  call fill_2d(Reg%Tr(1)%ad2d_x, 9, flux_in) ; call fill_2d(Reg%Tr(1)%ad2d_y, 10, flux_in)
  call fill_2d(Reg%Tr(1)%df2d_x, 11, flux_in) ; call fill_2d(Reg%Tr(1)%df2d_y, 12, flux_in)
  call fill_3d(Reg%Tr(1)%advection_xy, 13, conv_in)
  call fill_3d(Reg%Tr(2)%df_x, 14, flux_in) ; call fill_3d(Reg%Tr(2)%df_y, 15, flux_in)

  diag_prev%num_diag_coords = 0
  allocate(diag_prev%h_state(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz), source=h0)
  t_post = set_time(post_secs)
  call enable_averaging(dt, t_post, fx%diag)
  ! 1. The transport diagnostics, with the tracer at the start of the step
  call post_tracer_transport_diagnostics(fx%G, fx%GV, Reg, h0, fx%diag)
  ! 2. The squared tracer is set by preALE, the remapping changes the tracer, and postALE posts the variance decay.
  ! The diagnostic file holds the last value posted in the interval, so that of the call with the time step.
  call preALE_tracer_diagnostics(Reg, fx%G, fx%GV)
  m2 = Reg%Tr(1)%ind_tr_squared
  call check_real_array(error, pack(Reg%Tr(m2)%t(is:ie,js:je,:), .true.), pack(t0(is:ie,js:je,:)**2, .true.), &
                        thr=1.0e-12, more="the squared tracer is the square of the tracer")
  tr1(:,:,:) = t_b(:,:,:)
  call postALE_tracer_diagnostics(Reg, fx%G, fx%GV, fx%diag, 0.0*fx%US%s_to_T)
  call postALE_tracer_diagnostics(Reg, fx%G, fx%GV, fx%diag, dt)
  ! 3. The tracers and thicknesses at the end of the step, and the diagnostics at the synchronization
  tr1(:,:,:) = t_c(:,:,:) ; tr2(:,:,:) = s_c(:,:,:)
  call post_tracer_diagnostics_at_sync(Reg, h1, diag_prev, fx%diag, fx%G, fx%GV, dt)
  call post_tracer_integral_diagnostics(fx%G, fx%GV, fx%US, Reg, h1, tv, fx%diag)
  call disable_averaging(fx%diag)
  call check_real_array(error, pack(Reg%Tr(1)%t_prev(is:ie,js:je,:), .true.), pack(t_c(is:ie,js:je,:), .true.), &
                        more="the previous tracer is the tracer after the diagnostics are posted")
  call check_real_array(error, pack(Reg%Tr(1)%Trxh_prev(is:ie,js:je,:), .true.), &
                        pack(t_c(is:ie,js:je,:) * h1(is:ie,js:je,:), .true.), &
                        more="the previous content is the tracer times the thickness after posting")
  call check_real_array(error, pack(tr1(is:ie,js:je,:), .true.), pack(t_c(is:ie,js:je,:), .true.), thr=0.0, &
                        more="posting does not change the first tracer")
  call check_real_array(error, pack(tr2(is:ie,js:je,:), .true.), pack(s_c(is:ie,js:je,:), .true.), thr=0.0, &
                        more="posting does not change the second tracer")

  ! With the ids of the tendencies off, the previous values are not updated, as the tendencies are not posted.
  ! Averaging is not enabled, so nothing is sent to the diagnostic manager and the file keeps the values above.
  Reg%Tr(1)%id_tendency = -1 ; Reg%Tr(1)%id_trxh_tendency = -1 ; Reg%Tr(1)%id_trxh_tendency_2d = -1
  tr1(:,:,:) = t_c(:,:,:) + 1.0
  call post_tracer_diagnostics_at_sync(Reg, h1, diag_prev, fx%diag, fx%G, fx%GV, dt)
  call check_real_array(error, pack(Reg%Tr(1)%t_prev(is:ie,js:je,:), .true.), pack(t_c(is:ie,js:je,:), .true.), &
                        thr=0.0, more="the previous tracer is not updated if its tendency is not posted")

  ! Close the diagnostics, which writes the output, and read it back.
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    mask_h = fx%G%mask2dT(is:ie,js:je)
    mask_u = fx%G%mask2dCu(IsB:IeB,js:je)
    mask_v = fx%G%mask2dCv(is:ie,JsB:JeB)
    call check(error, count(mask_v == 0.0) > 0, more="some v-faces, on the closed boundaries, are masked")

    ! The tracers and their tendencies
    call check_posted(error, ncid, "tra", cs*t_c(is:ie,js:je,:), mask_h)
    call check_posted(error, ncid, "tra_post_horzn", cs*t0(is:ie,js:je,:), mask_h)
    call check_posted(error, ncid, "tra_SURF", cs*t_c(is:ie,js:je,1:1), mask_h)
    call check_posted(error, ncid, "tra_tendency", (cs*(t_c(is:ie,js:je,:) - t0(is:ie,js:je,:))) / dt_s, mask_h)
    call check_posted(error, ncid, "tra_vardec", &
                      (cs**2*(t0(is:ie,js:je,:)**2 - t_b(is:ie,js:je,:)**2)) / dt_s, mask_h)
    want = (cs*(t_c(is:ie,js:je,:)*h1_m(is:ie,js:je,:) - t0(is:ie,js:je,:)*h0_m(is:ie,js:je,:))) / dt_s
    call check_posted(error, ncid, "trah_tendency", want, mask_h)
    call check_posted(error, ncid, "trah_tendency_2d", column_sum(want), mask_h)
    call check_posted(error, ncid, "trb", s_c(is:ie,js:je,:), mask_h)
    call check_posted(error, ncid, "trbh_tendency", &
                      (s_c(is:ie,js:je,:)*h1_m(is:ie,js:je,:) - s0(is:ie,js:je,:)*h0_m(is:ie,js:je,:)) / dt_s, mask_h)

    ! The vertical integrals, over the whole column and over the top 100 m, which ends in the second layer
    call check_posted(error, ncid, "tra_zint", column_sum(cs*t_c(is:ie,js:je,:)*h1_m(is:ie,js:je,:)), mask_h)
    deallocate(want) ; allocate(want(is:ie,js:je,1), source=0.0)
    do j=js,je ; do i=is,ie
      ztop = 0.0
      do k=1,nz
        want(i,j,1) = want(i,j,1) + cs*t_c(i,j,k)*max(0.0, min(h1_m(i,j,k), 100.0 - ztop))
        ztop = ztop + h1_m(i,j,k)
      enddo
    enddo ; enddo
    call check(error, (h1_m(is,js,1) < 100.0) .and. (h1_m(is,js,1) + h1_m(is,js,2) > 100.0), &
               more="the depth of 100 m is in the second layer")
    call check_posted(error, ncid, "tra_zint_100m", want, mask_h)

    ! The fluxes, which are cs times the pattern, and their convergence
    call check_flux("tra_adx", 1, IsB, IeB, js, je, nz, cs, mask_u)
    call check_flux("tra_ady", 2, is, ie, JsB, JeB, nz, cs, mask_v)
    call check_flux("tra_adx_resolved", 3, IsB, IeB, js, je, nz, cs, mask_u)
    call check_flux("tra_ady_resolved", 4, is, ie, JsB, JeB, nz, cs, mask_v)
    call check_flux("tra_adx_param", 5, IsB, IeB, js, je, nz, cs, mask_u)
    call check_flux("tra_ady_param", 6, is, ie, JsB, JeB, nz, cs, mask_v)
    call check_flux("tra_dfx", 7, IsB, IeB, js, je, nz, cs, mask_u)
    call check_flux("tra_dfy", 8, is, ie, JsB, JeB, nz, cs, mask_v)
    call check_flux("tra_adx_2d", 9, IsB, IeB, js, je, 0, cs, mask_u)
    call check_flux("tra_ady_2d", 10, is, ie, JsB, JeB, 0, cs, mask_v)
    call check_flux("tra_diffx_2d", 11, IsB, IeB, js, je, 0, cs, mask_u)
    call check_flux("tra_diffy_2d", 12, is, ie, JsB, JeB, 0, cs, mask_v)
    call check_flux("tra_advection_xy", 13, is, ie, js, je, nz, cs, mask_h)
    call check_flux("trb_diffx", 14, IsB, IeB, js, je, nz, 1.0, mask_u)
    call check_flux("trb_diffy", 15, is, ie, JsB, JeB, nz, 1.0, mask_v)
    deallocate(want) ; allocate(want(is:ie,js:je,1), source=0.0)
    do k=1,nz ; do j=js,je ; do i=is,ie
      want(i,j,1) = want(i,j,1) + cs*flux_pattern(13, i, j, k)
    enddo ; enddo ; enddo
    call check_posted(error, ncid, "tra_advection_xy_2d", want, mask_h)
    ierr = nf90_close(ncid)
  endif

  call tracer_registry_end(Reg)
  call test_fixture_end(fx)

contains

  !> The sum over the layers of an array of the computational domain, as an array with one layer [a]
  function column_sum(arr) result(colsum)
    real, intent(in) :: arr(:,:,:) !< The values in the layers [a]
    real :: colsum(size(arr,1), size(arr,2), 1) ! The sums over the layers [a]
    integer :: n ! A layer index

    colsum(:,:,:) = 0.0
    do n=1,size(arr,3)
      colsum(:,:,1) = colsum(:,:,1) + arr(:,:,n)
    enddo
  end function column_sum

  !> Check a flux in the file, which is posted from an array filled with flux_pattern
  subroutine check_flux(name, n, i0, i1, j0, j1, nk, scale, mask)
    character(len=*), intent(in) :: name  !< The name of the diagnostic
    integer,          intent(in) :: n     !< The number of the field in flux_pattern
    integer,          intent(in) :: i0, i1, j0, j1 !< The range of the output points
    integer,          intent(in) :: nk    !< The number of layers, or 0 for a vertically integrated flux
    real,             intent(in) :: scale !< The concentration scale of the tracer [nondim]
    real,             intent(in) :: mask(:,:) !< The mask of the output points [nondim]
    real, allocatable :: flux(:,:,:) ! The expected fluxes [conc m3 s-1] or convergences [conc m s-1]
    integer :: ii, jj, kk

    allocate(flux(i1-i0+1, j1-j0+1, max(nk, 1)))
    do kk=1,max(nk, 1) ; do jj=j0,j1 ; do ii=i0,i1
      flux(ii-i0+1, jj-j0+1, kk) = scale * flux_pattern(n, ii, jj, min(nk, kk))
    enddo ; enddo ; enddo
    call check_posted(error, ncid, name, flux, mask)
  end subroutine check_flux
end subroutine test_diagnostics

!> The tracer that is added for the variance decay of a tracer holds the square of the tracer, so its concentration
!! scale should be the square of that of the tracer, and its checksums and inventories should be reported in the
!! squared units of the tracer.  Known bug #366: register_tracer_diagnostics leaves the concentration
!! scale of the squared tracer at its default of 1, so these checks fail until the bug is fixed.
subroutine test_vardec_scale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry
  real, allocatable, target :: tr(:,:,:) ! A tracer [conc]
  real, allocatable :: h(:,:,:) ! Layer thicknesses [H ~> m or kg m-2]
  character(len=line_len) :: lines(max_lines) ! Lines of output
  character(len=256) :: stderr_name ! The file that the standard error unit was connected to
  real, parameter :: cs = 2.0 ! The concentration scale of the tracer [nondim]
  real :: mean_sq ! The mean of the square of the tracer in its scaled units [conc2]
  real :: inv_sq  ! The inventory of the square of the tracer in its scaled units [conc2 m3]
  integer :: i, j, k, m2, n_lines

  call test_fixture_init(fx, "registry_vardec_scale")
  call alloc_tracer(fx, tr, 0.0)
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=100.0*fx%GV%m_to_H)
  do k=1,fx%GV%ke ; tr(:,:,k) = 1.5 + 0.5*real(k) ; enddo
  call tracer_registry_init(fx%PF, Reg)
  call register_tracer(tr, Reg, fx%PF, fx%G%HI, fx%GV, name='sq', registry_diags=.true., conc_scale=cs)
  call register_tracer_diagnostics(Reg, h, fx%Time, fx%diag, fx%G, fx%GV, fx%US, use_ALE=.true., use_KPP=.false.)
  call check(error, Reg%ntr, 2, more="the squared tracer is added for the requested sq_vardec")
  if (allocated(error)) then
    call tracer_registry_end(Reg) ; call test_fixture_end(fx) ; return
  endif
  m2 = Reg%Tr(1)%ind_tr_squared
  call preALE_tracer_diagnostics(Reg, fx%G, fx%GV)
  ! The tracer is 2, 2.5, 3, 3.5 and 4 in the five layers, so the mean of its square in scaled units is
  ! 4 * (4 + 6.25 + 9 + 12.25 + 16) / 5 = 38.
  mean_sq = cs**2 * 9.5
  inv_sq = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    inv_sq = inv_sq + (cs*tr(i,j,k))**2 * ((h(i,j,k)*fx%GV%H_to_MKS) * (fx%G%areaT(i,j)*fx%US%L_to_m**2))
  enddo ; enddo ; enddo

  call check_real(error, Reg%Tr(m2)%conc_scale, cs**2, thr=0.0, &
                  more="the concentration scale of the squared tracer is the square of that of the tracer "// &
                       "(#366)")
  call capture_start("MOM_tracer_registry_vardec_chksum.out", stderr_name)
  call MOM_tracer_chksum("vs ", Reg, fx%G)
  call capture_end("MOM_tracer_registry_vardec_chksum.out", stderr_name, lines, n_lines)
  call check(error, n_lines, 4, more="two lines are written for the tracer and two for its square")
  call check(error, index(lines(3), 'vs sq2') > 0, more="the third line is that of the squared tracer")
  call check_real(error, number_after(lines(3), 'mean='), mean_sq, thr=1.0e-12, rel=.true., &
                  more="the mean of the squared tracer is reported in the squared units of the tracer "// &
                       "(#366)")
  call capture_start("MOM_tracer_registry_vardec_chkinv.out", stderr_name)
  call MOM_tracer_chkinv("vs", fx%G, fx%GV, h, Reg)
  call capture_end("MOM_tracer_registry_vardec_chkinv.out", stderr_name, lines, n_lines)
  call check(error, n_lines, 2, more="an inventory is written for the tracer and for its square")
  call check_real(error, number_after(lines(2), 'sq2'), inv_sq, thr=1.0e-13, rel=.true., &
                  more="the inventory of the squared tracer is in the squared units of the tracer "// &
                       "(#366)")
  call tracer_registry_end(Reg)
  call test_fixture_end(fx)
end subroutine test_vardec_scale

end module MOM_tracer_registry_tests
