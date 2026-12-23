! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the module that dispatches to the tracer packages, MOM_tracer_flow_control, with the ideal age, regional
!! dye and oil packages, which are used through it as the model uses them: the packages are selected by runtime
!! parameters, registered, initialized, stepped, queried for their stocks and surface states, and ended.
!!
!! The domain has 4 x 3 columns of 100 km and 5 layers that are each 200 m thick, with the tracer points at
!! longitudes 50, 150, 250 and 350 km and latitudes -100, 0 and 100 km.  The time step is one day.  With no
!! entrainment and no surface fluxes, the column physics of the packages leaves the tracers unchanged, apart from
!! what a package does by design: the ideal age tracer ages by the time step below the surface and is reset to its
!! young value at the surface, the dye is set to one in its source region, and the oil is injected at its source and
!! decays.  The stocks that the dispatcher returns are the integrals of the tracers, weighted by the mass of water.
!! Tests that need entrainment, surface fluxes or thicknesses that change in the step call the column physics of
!! the dispatcher themselves, through column_step.
!!
!! collect_known_bug_tests has the tests that check the correct behavior of the ideal age tracers with the real
!! depth of the boundary layer, where the source has two bugs (#350 and #351).
!! They fail on purpose until the bugs are fixed.
module MOM_tracer_flow_control_tests

use ideal_age_example, only : count_BL_layers
use MOM_init_test_files, only : write_lonlatz_file
use MOM_opacity, only : optics_type
use MOM_test_fixture, only : save_shared_grid
use MOM_testdrive_utils, only : check, check_real, check_real_array, remove_file
use MOM_tracer_diabatic, only : applyTracerBoundaryFluxesInOut, tracer_vertdiff
use MOM_tracer_flow_control, only : call_tracer_register, call_tracer_set_forcing, extract_tracer_flow_member
use MOM_tracer_flow_control, only : tracer_flow_control_CS, call_tracer_column_fns
use MOM_tracer_pkg_utils, only : pkg_type, pkg_setup, pkg_end, pkg_step, pkg_surface, pkg_check, pkg_reinit
use MOM_tracer_pkg_utils, only : pkg_get, pkg_put, pkg_stocks, pkg_inventory
use MOM_time_manager, only : set_time
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_known_bug_tests

real, parameter :: sec_per_yr = 365.0*86400.0 !< The length of the year that the packages use [s]
real, parameter :: evap_CFL = 0.2 !< The evap_CFL_limit that column_step passes with the surface fluxes [nondim]
real, parameter :: min_forcing_m = 1.0 !< The minimum_forcing_depth that column_step passes [m]

contains

!> Collect the tests of the tracer dispatcher and of the ideal age, dye and oil packages
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("the dispatcher does nothing when no package is selected", test_no_packages), &
    new_unittest("the ideal age tracers are set to the land value at land points", test_ideal_age_land), &
    new_unittest("the ideal age tracer ages below the surface and is reset at the surface", test_ideal_age), &
    new_unittest("the ideal age tracer is read from a file in depth space", test_ideal_age_zfile), &
    new_unittest("the oil tracers are read from a file in depth space", test_oil_zfile), &
    new_unittest("the ideal age tracer is kept by a restart unless it is reset by the initialization", &
                 test_ideal_age_restart), &
    new_unittest("the ideal age tracer is reset in all the layers of a bulk mixed layer", test_ideal_age_nkml), &
    new_unittest("the vintage, dated age and boundary layer residence tracers follow their rules", &
                 test_ideal_age_variants), &
    new_unittest("the ideal age tracers use the depth of the boundary layer when they are asked to", &
                 test_ideal_age_real_bl), &
    new_unittest("the real boundary layer is that of each column, in each step", test_ideal_age_real_bl_columns), &
    new_unittest("the number of layers in the boundary layer is counted from its thickness", test_count_bl_layers), &
    new_unittest("the dye is set to one in its source region at the start and after every step", test_dye), &
    new_unittest("the dye region includes its upper limits, excludes its lower ones and land, and moves with h", &
                 test_dye_limits), &
    new_unittest("the oil is injected at its source, conserving mass, and decays", test_oil), &
    new_unittest("oil is injected above the thin layers at the bottom and not before its start date", &
                 test_oil_limits), &
    new_unittest("oil is injected at its rate in the cell to the northeast of a corner, until its end date", &
                 test_oil_rate_corner_end), &
    new_unittest("all the packages that need no external data can be selected together", test_all_packages), &
    new_unittest("the tracers of all the packages are mixed and get the surface fluxes that they are given", &
                 test_column_fns_all) ]
end subroutine collect_tests

!> Collect the tests of the correct behavior of the ideal age tracers with the real depth of the boundary layer,
!! which fail on purpose until the bugs #350 and #351 are fixed.
subroutine collect_known_bug_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("with the real boundary layer, the vintage and the dated age do not age (#350)", &
                 test_real_bl_ages_bug), &
    new_unittest("a boundary layer that reaches the bottom contains every layer (#351)", &
                 test_bl_bottom_bug) ]
end subroutine collect_known_bug_tests

!> Apply the column physics of every selected package once through the dispatcher, for a time step of one day, as
!! pkg_step does but with the thicknesses after the step in h_new.  The thicknesses before the step are in p%h, and
!! the entrainment in p%ea and p%eb.  If evap is true the arguments that make the packages apply the surface fluxes
!! in p%fluxes are given.
subroutine column_step(p, h_new, evap, h_BL)
  type(pkg_type), target, intent(inout) :: p     !< The setup, whose tracers are updated
  real,                   intent(in)    :: h_new(p%fx%G%isd:,p%fx%G%jsd:,:) !< The layer thicknesses after the
                                                 !! step [H ~> m or kg m-2]
  logical,                intent(in)    :: evap  !< If true, pass the arguments that select the surface fluxes
  real, pointer, optional, intent(in)   :: h_BL(:,:) !< The boundary layer thickness [H ~> m or kg m-2]
  ! Local variables
  type(optics_type), pointer :: optics => NULL() ! No optics are needed by these packages

  associate (G => p%fx%G, GV => p%fx%GV, US => p%fx%US)
    if (evap) then
      call call_tracer_column_fns(p%h, h_new, p%ea, p%eb, p%fluxes, p%mld, p%dt, G, GV, US, p%tv, optics, p%CS, &
                                  .false., evap_CFL_limit=evap_CFL, minimum_forcing_depth=min_forcing_m*GV%m_to_H, &
                                  h_BL=h_BL)
    else
      call call_tracer_column_fns(p%h, h_new, p%ea, p%eb, p%fluxes, p%mld, p%dt, G, GV, US, p%tv, optics, p%CS, &
                                  .false., h_BL=h_BL)
    endif
  end associate
end subroutine column_step

!> The tracer after the mixing that every package applies, found by calling the routines of MOM_tracer_diabatic
!! directly on a copy: the surface fluxes in p%fluxes with the limits that column_step passes, if evap is true,
!! and then the entrainment in p%ea and p%eb with the thicknesses in p%h.
subroutine mix_copy(p, tr, evap)
  type(pkg_type), intent(in)    :: p    !< The setup
  real,           intent(inout) :: tr(p%fx%G%isd:,p%fx%G%jsd:,:) !< The tracer to mix [conc]
  logical,        intent(in)    :: evap !< If true, apply the surface fluxes before the mixing
  real, allocatable :: h_work(:,:,:) ! The thicknesses, changed by the surface fluxes [H ~> m or kg m-2]

  h_work = p%h
  if (evap) call applyTracerBoundaryFluxesInOut(p%fx%G, p%fx%GV, tr, p%dt, p%fluxes, h_work, evap_CFL, &
                                                min_forcing_m*p%fx%GV%m_to_H)
  call tracer_vertdiff(h_work, p%ea, p%eb, p%dt, tr, p%fx%G, p%fx%GV)
end subroutine mix_copy

!> The number of layers of a column in a boundary layer, counted independently of count_BL_layers: the layers
!! that are entirely above the bottom of the boundary layer, plus the fraction of the layer that it ends in.
real function bl_layers_of(h, hbl)
  real, intent(in) :: h(:) !< The thicknesses of the layers of the column [H ~> m or kg m-2]
  real, intent(in) :: hbl  !< The thickness of the boundary layer [H ~> m or kg m-2]
  real :: top ! The depth of the top of a layer [H ~> m or kg m-2]
  integer :: k

  bl_layers_of = real(size(h)) ; top = 0.0
  do k=1,size(h)
    if (hbl <= top + h(k)) then
      bl_layers_of = real(k-1) + (hbl - top) / h(k) ; return
    endif
    top = top + h(k)
  enddo
end function bl_layers_of

!> Apply the rules of the ideal age and the residence time in the boundary layer for the real depth of the boundary
!! layer to the expected values of a column with bl layers in the boundary layer, after a step of step_yr years.
!! The age is young (zero) in the layers of the boundary layer, ages below it, and is the mix of the two by the
!! fraction of the layer that the boundary layer ends in.  The residence time is the opposite.
subroutine real_bl_rule(age, bl_age, bl, step_yr)
  real, intent(inout) :: age(:)    !< The age in a column [years]
  real, intent(inout) :: bl_age(:) !< The residence time in a column [years]
  real, intent(in)    :: bl        !< The number of layers in the boundary layer, less than the number of layers
                                   !! of the column [nondim]
  real, intent(in)    :: step_yr   !< The time step [years]
  real :: frac ! The fraction of a layer in the boundary layer [nondim]
  integer :: k, nk

  nk = floor(bl) ; frac = bl - real(nk)
  do k=1,size(age)
    if (k <= nk) then
      age(k) = 0.0 ; bl_age(k) = bl_age(k) + step_yr
    elseif (k == nk+1) then
      age(k) = (1.0 - frac) * (age(k) + step_yr) ; bl_age(k) = frac * (bl_age(k) + step_yr)
    else
      age(k) = age(k) + step_yr ; bl_age(k) = 0.0
    endif
  enddo
end subroutine real_bl_rule

!> The compute-domain indices of the cell with the oil and the dye sources, which are at 150 km east and 0 km north
!! of the origin of the grid, the second cell in each direction.
subroutine source_cell(p, i, j)
  type(pkg_type), intent(in)  :: p !< The setup
  integer,        intent(out) :: i !< The i-index of the cell centered at 150 km east
  integer,        intent(out) :: j !< The j-index of the cell centered at 0 km north

  i = p%fx%G%isc + 1 ; j = p%fx%G%jsc + 1
end subroutine source_cell

!> Check the assumptions about the grid that the expected values of the tests rest on
subroutine check_grid(error, p)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(pkg_type),   intent(in) :: p !< The setup
  integer :: i, j

  call source_cell(p, i, j)
  call check_real(error, p%fx%G%geoLonT(i,j), 150.0, more="longitude of the second column", thr=1.0e-9)
  call check_real(error, p%fx%G%geoLatT(i,j), 0.0, more="latitude of the second row", thr=1.0e-9)
  call check_real(error, p%fx%G%areaT(i,j)*p%fx%US%L_to_m**2, 1.0e10, more="area of a cell", rel=.true., thr=1.0e-9)
end subroutine check_grid

!> With no package selected the dispatcher registers no tracers, reports no stocks, and its other entry points
!! do nothing.  Registering again with the control structure that exists is refused with a warning and changes
!! nothing.
subroutine test_no_packages(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real :: values(5) ! The stocks [conc kg]
  character(len=20) :: names(5), units(5) ! The names and units of the stocks
  integer :: n ! The number of stocks
  logical :: use_MARBL ! True if MARBL tracers are in use
  type(tracer_flow_control_CS), pointer :: CS_before => NULL() ! The control structure before the second registration

  call pkg_setup(p, "flow_none", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = False'])
  call check(error, p%tr_Reg%ntr, 0, more="no tracers are registered when no package is selected")
  values(:) = 7.0
  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 0, more="no stocks without packages")
  call check_real(error, values(1), 0.0, more="the first stock is set to zero without packages")
  call pkg_step(p) ; call pkg_step(p, evap=.true.) ; call pkg_surface(p)
  call extract_tracer_flow_member(p%CS, use_MARBL)
  call check(error, use_MARBL, .false., more="MARBL tracers are not in use")
  call call_tracer_set_forcing(p%sfc, p%fluxes, p%day, set_time(86400), p%fx%G, p%fx%US, 1.0, p%CS)
  CS_before => p%CS
  call call_tracer_register(p%fx%G, p%fx%GV, p%fx%US, p%fx%PF, p%CS, p%tr_Reg, p%restart_CS)
  call check(error, associated(p%CS, CS_before), .true., more="registering again keeps the control structure")
  call check(error, p%tr_Reg%ntr, 0, more="registering again adds no tracers")
  call pkg_end(p)
end subroutine test_no_packages

!> The ideal age is zero at the start, then each step adds the time step, expressed in years, to every layer below
!! the surface layer, since the number of layers in the boundary layer is one when there is no mixed layer, and
!! sets the surface layer to the young value, zero.  After n steps the age in layer k > 1 is n*dt/year.  The stock
!! is the integral of the age weighted by the mass of the water, and the stock of a single index is not offered.
subroutine test_ideal_age(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: age(:,:,:), expected(:,:,:) ! The age and its expected value [years]
  real :: step_yr ! The time step [years]
  real :: values(5) ! The stocks [years kg]
  character(len=40) :: names(5), units(5) ! The names and units of the stocks
  integer :: n, k

  call pkg_setup(p, "flow_ideal_age", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True'])
  call check_grid(error, p)
  step_yr = (p%dt*p%fx%US%T_to_s) / sec_per_yr
  call check(error, p%tr_Reg%ntr, 1, more="one ideal age tracer is registered")
  age = pkg_get(p, "age")
  allocate(expected, mold=age) ; expected(:,:,:) = 0.0
  call pkg_check(error, p, age, expected, more="the age is zero after initialization")

  call pkg_step(p)
  age = pkg_get(p, "age")
  expected(:,:,2:) = step_yr
  call pkg_check(error, p, age, expected, more="after one step the age below the surface is the time step", &
                 thr=1.0e-15)
  call pkg_step(p)
  age = pkg_get(p, "age")
  expected(:,:,2:) = 2.0*step_yr
  call pkg_check(error, p, age, expected, more="after two steps the age below the surface is twice the time step", &
                 thr=1.0e-15)

  call pkg_step(p, evap=.true.)
  age = pkg_get(p, "age")
  expected(:,:,2:) = 3.0*step_yr
  call pkg_check(error, p, age, expected, more="with zero surface fluxes the age is the same as without them", &
                 thr=1.0e-15)

  ! The stock is the mass-weighted integral of the age, over 12 columns whose layers all have the same mass
  call pkg_surface(p)
  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 1, more="one stock for the age tracer")
  call check(error, trim(names(1)), "age", more="name of the age stock")
  call check(error, trim(units(1)), "yr kg", more="units of the age stock")
  call check_real(error, values(1), pkg_inventory(p, age), more="the age stock is the mass-weighted integral", &
                  rel=.true., thr=1.0e-10)
  call check_real(error, values(1), sum([(expected(p%fx%G%isc,p%fx%G%jsc,k), k=1,5)]) * &
                  (p%fx%G%areaT(p%fx%G%isc,p%fx%G%jsc)*p%fx%US%L_to_m**2) * &
                  (200.0*p%fx%GV%m_to_H*p%fx%GV%H_to_kg_m2) * 12.0, more="the age stock from the known profile", &
                  rel=.true., thr=1.0e-10)
  call pkg_end(p)
end subroutine test_ideal_age

!> Where the mask of the ocean is zero, the ideal age tracers of every kind (age, vintage, dated and residence in
!! the boundary layer) have the land value of -1 after initialization and after a step, with a fixed and with the
!! real boundary layer depth, while the ocean points below the surface still age.
subroutine test_ideal_age_land(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: mask_old(:,:) ! The mask of the ocean before the test [nondim]
  real, allocatable :: tr(:,:,:) ! A tracer [years or other units]
  integer :: il, jl, io, jo, m, k, n
  logical :: real_bl

  do n=1,2
    real_bl = (n == 2)
    call pkg_setup(p, "flow_age_land", ([character(len=60) :: 'USE_IDEAL_AGE_TRACER = True', &
                   'DO_IDEAL_VINTAGE = True', 'DO_IDEAL_AGE_DATED = True', 'DO_BL_RESIDENCE = True', &
                   merge('USE_REAL_BL_DEPTH = True ', 'USE_REAL_BL_DEPTH = False', real_bl)]))
    il = p%fx%G%isc + 1 ; jl = p%fx%G%jsc + 1 ; io = p%fx%G%isc + 2 ; jo = p%fx%G%jsc
    mask_old = p%fx%G%mask2dT
    p%fx%G%mask2dT(il,jl) = 0.0
    call pkg_reinit(p, restart=.false.)
    do m=1,p%tr_Reg%ntr
      call check_real(error, p%tr_Reg%Tr(m)%t(il,jl,2), -1.0, thr=1.0e-12, &
                      more="the land value after initialization, "//trim(p%tr_Reg%Tr(m)%name))
    enddo
    ! A boundary layer of 1.5 layers, so that the boundary layer of the real depth reaches the land point
    if (real_bl) p%mld(:,:) = 300.0*p%fx%US%m_to_Z
    call pkg_step(p)
    do m=1,p%tr_Reg%ntr
      tr = pkg_get(p, trim(p%tr_Reg%Tr(m)%name))
      do k=1,p%fx%GV%ke
        call check_real(error, tr(il,jl,k), -1.0, thr=1.0e-12, &
                        more="the land value after a step, "//trim(p%tr_Reg%Tr(m)%name))
      enddo
    enddo
    tr = pkg_get(p, "age")
    call check(error, tr(io,jo,3) > 0.0, .true., more="an ocean point ages next to a land point")
    p%fx%G%mask2dT(:,:) = mask_old(:,:)
    call pkg_end(p)
  enddo
end subroutine test_ideal_age_land

!> The ideal age tracer can start from a file in depth space.  A file whose age is 3.5 years at every depth is
!! regridded to 3.5 years in every layer, whereas without the file the age starts at zero.
subroutine test_ideal_age_zfile(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real :: zdata(4,3,4,1) ! The age in the file [years]
  real, allocatable :: age(:,:,:), expected(:,:,:) ! The age and its expected value [years]

  zdata(:,:,:,:) = 3.5
  call remove_file("flow_age_zic.nc")
  call write_lonlatz_file("flow_age_zic.nc", [50., 150., 250., 350.], [-100., 0., 100.], [0., 500., 1000., 1500.], &
                          [character(len=8) :: "age"], zdata, -1.0e34)
  call pkg_setup(p, "flow_age_zfile", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True', &
                 'AGE_IC_FILE = "flow_age_zic.nc"', 'AGE_IC_FILE_IS_Z = True'])
  age = pkg_get(p, "age")
  allocate(expected, mold=age) ; expected(:,:,:) = 3.5
  call pkg_check(error, p, age, expected, more="the age is read from a file in depth space", &
                 thr=1.0e-12)
  call pkg_end(p)
  call remove_file("flow_age_zic.nc")
end subroutine test_ideal_age_zfile

!> The oil tracers can start from a file in depth space.  A file that has 1.5 kg m-3 of the first tracer and 2.5 kg m-3
!! of the second at every depth is regridded to those values in every layer.
subroutine test_oil_zfile(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real :: zdata(4,3,4,2) ! The oil in the file [kg m-3]
  real, allocatable :: oil(:,:,:), expected(:,:,:) ! The oil and its expected value [kg m-3]

  zdata(:,:,:,1) = 1.5 ; zdata(:,:,:,2) = 2.5
  call remove_file("flow_oil_zic.nc")
  call write_lonlatz_file("flow_oil_zic.nc", [50., 150., 250., 350.], [-100., 0., 100.], [0., 500., 1000., 1500.], &
                          [character(len=8) :: "oil_01", "oil_02"], zdata, -1.0e34)
  call pkg_setup(p, "flow_oil_zfile", [character(len=60) :: 'USE_OIL_TRACER = True', 'OIL_SOURCE_LONGITUDE = 150.0', &
                 'OIL_SOURCE_LATITUDE = 0.0', 'OIL_SOURCE_LAYER = 2, -1, 0, 0', 'OIL_IC_FILE = "flow_oil_zic.nc"', &
                 'OIL_IC_FILE_IS_Z = True'])
  oil = pkg_get(p, "oil_01")
  allocate(expected, mold=oil) ; expected(:,:,:) = 1.5
  call pkg_check(error, p, oil, expected, more="the first oil tracer is read from a file in depth space", thr=1.0e-12)
  expected(:,:,:) = 2.5
  call pkg_check(error, p, pkg_get(p, "oil_02"), expected, more="the second oil tracer is read from a file", &
                 thr=1.0e-12)
  call pkg_end(p)
  call remove_file("flow_oil_zic.nc")
end subroutine test_oil_zfile

!> A restart that has the tracer keeps its values, whereas a start from scratch sets them to the initial value,
!! zero.  If the tracers may be reinitialized, a tracer that is missing from the restart is initialized, here from a
!! file in depth space with an age of 3.5 years (not zero, the value that the array is allocated with), and is kept
!! by a later restart once it has been marked as initialized.
subroutine test_ideal_age_restart(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: age(:,:,:), expected(:,:,:) ! The age and its expected value [years]
  real :: zdata(4,3,4,1) ! The age in the file [years]

  call pkg_setup(p, "flow_age_restart", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True'])
  age = pkg_get(p, "age")
  allocate(expected, mold=age) ; expected(:,:,:) = 5.0
  call pkg_put(p, "age", expected)
  call pkg_reinit(p, restart=.true.)
  age = pkg_get(p, "age")
  call pkg_check(error, p, age, expected, more="a restart keeps the tracer")
  call pkg_reinit(p, restart=.false.)
  age = pkg_get(p, "age")
  expected(:,:,:) = 0.0
  call pkg_check(error, p, age, expected, more="a start from scratch resets the tracer")
  call pkg_end(p)

  zdata(:,:,:,:) = 3.5
  call remove_file("flow_age_reinit_ic.nc")
  call write_lonlatz_file("flow_age_reinit_ic.nc", [50., 150., 250., 350.], [-100., 0., 100.], &
                          [0., 500., 1000., 1500.], [character(len=8) :: "age"], zdata, -1.0e34)
  call pkg_setup(p, "flow_age_reinit", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True', &
                 'TRACERS_MAY_REINIT = True', 'AGE_IC_FILE = "flow_age_reinit_ic.nc"', 'AGE_IC_FILE_IS_Z = True'], &
                 restart=.true.)
  age = pkg_get(p, "age")
  expected(:,:,:) = 3.5
  call pkg_check(error, p, age, expected, more="a tracer that is missing from the restart is initialized", &
                 thr=1.0e-12)
  expected(:,:,:) = 5.0
  call pkg_put(p, "age", expected)
  call pkg_reinit(p, restart=.true.)
  age = pkg_get(p, "age")
  call pkg_check(error, p, age, expected, more="a tracer that was initialized is not initialized again")
  call pkg_end(p)
  call remove_file("flow_age_reinit_ic.nc")
end subroutine test_ideal_age_restart

!> With a bulk mixed layer of nkml = 2 layers (and the fixed depth of the boundary layer), the ideal age is reset to
!! its young value, zero, in the top two layers and ages below them.  The ageing of an age of 1 year is seen in the
!! layers below, and its reset in the layers above.
subroutine test_ideal_age_nkml(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: age(:,:,:), expected(:,:,:) ! The age and its expected value [years]
  real :: step_yr ! The time step [years]

  call pkg_setup(p, "flow_age_nkml", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True'])
  step_yr = (p%dt*p%fx%US%T_to_s) / sec_per_yr
  ! The shared vertical grid is given back its nkml by pkg_end.
  call save_shared_grid(p%fx, p%grid_copy)
  p%fx%GV%nkml = 2
  call pkg_reinit(p, restart=.false.)
  age = pkg_get(p, "age")
  allocate(expected, mold=age) ; expected(:,:,:) = 1.0
  call pkg_put(p, "age", expected)
  call pkg_step(p)
  age = pkg_get(p, "age")
  expected(:,:,1:2) = 0.0 ; expected(:,:,3:) = 1.0 + step_yr
  call pkg_check(error, p, age, expected, more="the age is reset in the two layers of the bulk mixed layer", &
                 thr=1.0e-14)
  call pkg_end(p)
end subroutine test_ideal_age_nkml

!> The four tracers of the package, in the order in which they are created, are the age, the vintage, the dated
!! age and the boundary layer residence time.  Thirty years into the run, with one layer in the boundary layer:
!! - the vintage is set to 1e-20 exp((30 - 10)/30) in the surface layer, from its growth rate of 1/30 per year and
!!   its start year of 10, and is conserved below it;
!! - the dated age does not age before its start year of 40, but ages like the age after 50 years;
!! - the boundary layer residence time ages by the time step in the surface layer and is zero below it.
subroutine test_ideal_age_variants(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! A tracer and its expected value [years]
  real :: step_yr ! The time step [years]
  integer :: i, j
  character(len=60) :: params(6)

  params = [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True', 'DO_IDEAL_VINTAGE = True', &
            'DO_IDEAL_AGE_DATED = True', 'DO_BL_RESIDENCE = True', 'IDEAL_VINTAGE_START_YEAR = 10.0', &
            'IDEAL_AGE_DATED_START_YEAR = 40.0']
  call pkg_setup(p, "flow_age_variants", params, time_sec=30.0*sec_per_yr)
  step_yr = (p%dt*p%fx%US%T_to_s) / sec_per_yr
  call check(error, p%tr_Reg%ntr, 4, more="four tracers of the package are registered")
  call pkg_step(p)

  tr = pkg_get(p, "age")
  allocate(expected, mold=tr) ; expected(:,:,:) = 0.0 ; expected(:,:,2:) = step_yr
  call pkg_check(error, p, tr, expected, more="the age is not affected by the other tracers", thr=1.0e-15)

  tr = pkg_get(p, "vintage")
  expected(:,:,:) = 0.0 ; expected(:,:,1) = 1.0e-20 * exp(20.0/30.0)
  do j=p%fx%G%jsc,p%fx%G%jec ; do i=p%fx%G%isc,p%fx%G%iec
    call check_real(error, tr(i,j,1), expected(i,j,1), more="the young value of the vintage at the surface", &
                    rel=.true., thr=1.0e-12)
    call check_real(error, tr(i,j,3), 0.0, more="the vintage below the surface does not age", thr=0.0)
  enddo ; enddo

  tr = pkg_get(p, "age_dated")
  expected(:,:,:) = 0.0
  call pkg_check(error, p, tr, expected, more="the dated age does not age before its start year", thr=0.0)

  tr = pkg_get(p, "BL_age")
  expected(:,:,:) = 0.0 ; expected(:,:,1) = step_yr
  call pkg_check(error, p, tr, expected, more="the residence time ages in the surface layer only", thr=1.0e-15)
  call pkg_end(p)

  call pkg_setup(p, "flow_age_dated", params, time_sec=50.0*sec_per_yr)
  call pkg_step(p)
  tr = pkg_get(p, "age_dated")
  expected(:,:,:) = 0.0 ; expected(:,:,2:) = step_yr
  call pkg_check(error, p, tr, expected, more="the dated age ages after its start year", thr=1.0e-15)
  call pkg_end(p)

  ! The same with the real depth of the boundary layer, 300 m or 1.5 layers.  The age and the residence time follow
  ! the rule of test_ideal_age_real_bl.  With this option the vintage and the dated age before its start year are
  ! aged like the age, which is the bug #350; they are checked in test_real_bl_ages_bug, of
  ! collect_known_bug_tests.  After its start year the dated age ages like the age, as it should.
  params(4) = 'USE_REAL_BL_DEPTH = True'
  call pkg_setup(p, "flow_age_variants_rbl", [character(len=60) :: params, 'DO_BL_RESIDENCE = True'], &
                 time_sec=30.0*sec_per_yr)
  call check(error, p%tr_Reg%ntr, 4, more="four tracers of the package with the real boundary layer depth")
  p%mld(:,:) = 300.0*p%fx%US%m_to_Z
  call pkg_step(p)
  tr = pkg_get(p, "age")
  expected(:,:,:) = 0.0 ; expected(:,:,2) = 0.5*step_yr ; expected(:,:,3:) = step_yr
  call pkg_check(error, p, tr, expected, more="the age with the real boundary layer and the other tracers", &
                 thr=1.0e-15)
  tr = pkg_get(p, "BL_age")
  expected(:,:,:) = 0.0 ; expected(:,:,1) = step_yr ; expected(:,:,2) = 0.5*step_yr
  call pkg_check(error, p, tr, expected, more="the residence time with the real boundary layer and the other " // &
                 "tracers", thr=1.0e-15)
  call pkg_end(p)

  call pkg_setup(p, "flow_age_dated_rbl", [character(len=60) :: params, 'DO_BL_RESIDENCE = True'], &
                 time_sec=50.0*sec_per_yr)
  p%mld(:,:) = 300.0*p%fx%US%m_to_Z
  call pkg_step(p)
  tr = pkg_get(p, "age_dated")
  expected(:,:,:) = 0.0 ; expected(:,:,2) = 0.5*step_yr ; expected(:,:,3:) = step_yr
  call pkg_check(error, p, tr, expected, more="the dated age ages after its start year with the real boundary " // &
                 "layer", thr=1.0e-15)
  call pkg_end(p)
end subroutine test_ideal_age_variants

!> With the real depth of the boundary layer, the number of layers in it need not be an integer.  A boundary layer
!! that is 300 m thick under 200 m thick layers has 1.5 layers.  Then the age is zero in the first layer, half of
!! the ageing step in the layer that is half in the boundary layer, and the full step in the layers below, whereas
!! the residence time ages in the boundary layer and below the age is set to its young value.  The thickness
!! comes from the mixed layer depth unless it is given.
subroutine test_ideal_age_real_bl(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! A tracer and its expected value [years]
  real, pointer :: h_BL(:,:) => NULL() ! The thickness of the boundary layer [H ~> m or kg m-2]
  real :: step_yr ! The time step [years]

  call pkg_setup(p, "flow_age_real_bl", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True', &
                 'DO_BL_RESIDENCE = True', 'USE_REAL_BL_DEPTH = True'])
  step_yr = (p%dt*p%fx%US%T_to_s) / sec_per_yr
  p%mld(:,:) = 300.0*p%fx%US%m_to_Z
  call pkg_step(p)
  tr = pkg_get(p, "age")
  allocate(expected, mold=tr) ; expected(:,:,:) = 0.0
  expected(:,:,2) = 0.5*step_yr ; expected(:,:,3:) = step_yr
  call pkg_check(error, p, tr, expected, more="age with a boundary layer of 1.5 layers", thr=1.0e-15)
  tr = pkg_get(p, "BL_age")
  expected(:,:,:) = 0.0 ; expected(:,:,1) = step_yr ; expected(:,:,2) = 0.5*step_yr
  call pkg_check(error, p, tr, expected, more="residence time with a boundary layer of 1.5 layers", thr=1.0e-15)
  call pkg_end(p)

  call pkg_setup(p, "flow_age_given_bl", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True', &
                 'DO_BL_RESIDENCE = True', 'USE_REAL_BL_DEPTH = True'])
  allocate(h_BL(p%fx%G%isd:p%fx%G%ied,p%fx%G%jsd:p%fx%G%jed)) ; h_BL(:,:) = 500.0*p%fx%GV%m_to_H
  call pkg_step(p, h_BL=h_BL)
  tr = pkg_get(p, "age")
  expected(:,:,:) = 0.0 ; expected(:,:,3) = 0.5*step_yr ; expected(:,:,4:) = step_yr
  call pkg_check(error, p, tr, expected, more="age with a given boundary layer of 2.5 layers", thr=1.0e-15)
  tr = pkg_get(p, "BL_age")
  expected(:,:,:) = 0.0 ; expected(:,:,1:2) = step_yr ; expected(:,:,3) = 0.5*step_yr
  call pkg_check(error, p, tr, expected, more="residence time with a given boundary layer of 2.5 layers", &
                 thr=1.0e-15)
  deallocate(h_BL)
  call pkg_end(p)
end subroutine test_ideal_age_real_bl

!> With the real depth of the boundary layer, each column has its own number of layers in the boundary layer.  The
!! layers are 85 to 270 m thick, differently in each column and layer.  The boundary layer is 80 to 440 m deep in the
!! first step, from the mixed layer depth, or 0.35 to 4.3 layers, and 190 to 450 m thick in the second, from the h_BL
!! argument, which is given here together with the arguments of the surface fluxes (which are zero), or 1.5 to 2.6
!! layers.  The age starts at 1 year and the residence time at 0.5 years.  The expected values are found column by
!! column from the rule of test_ideal_age_real_bl, with the residence time in the boundary layer accumulating over
!! the two steps.  No boundary layer reaches the bottom, which has the bug #351.
subroutine test_ideal_age_real_bl_columns(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: age(:,:,:), bl_age(:,:,:) ! The expected age and residence time [years]
  real, pointer :: h_BL(:,:) => NULL() ! The thickness of the boundary layer in the second step [H ~> m or kg m-2]
  real :: hbl ! The thickness of the boundary layer of a column in the first step [H ~> m or kg m-2]
  real :: step_yr ! The time step [years]
  integer :: i, j, k

  call pkg_setup(p, "flow_age_rbl_columns", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True', &
                 'DO_BL_RESIDENCE = True', 'USE_REAL_BL_DEPTH = True'])
  associate (G => p%fx%G, GV => p%fx%GV, US => p%fx%US)
    step_yr = (p%dt*US%T_to_s) / sec_per_yr
    allocate(h_BL(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      do k=1,GV%ke
        p%h(i,j,k) = (220.0 - 35.0*real(i-G%isc) - 20.0*real(j-G%jsc) + 10.0*real(k)) * GV%m_to_H
      enddo
      p%mld(i,j) = (80.0 + 90.0*real(i-G%isc) + 45.0*real(j-G%jsc)) * US%m_to_Z
      h_BL(i,j) = (400.0 - 70.0*real(i-G%isc) + 25.0*real(j-G%jsc)) * GV%m_to_H
    enddo ; enddo
    age = pkg_get(p, "age") ; age(:,:,:) = 1.0
    call pkg_put(p, "age", age)
    bl_age = pkg_get(p, "BL_age") ; bl_age(:,:,:) = 0.5
    call pkg_put(p, "BL_age", bl_age)

    call pkg_step(p)
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      hbl = (80.0 + 90.0*real(i-G%isc) + 45.0*real(j-G%jsc)) * GV%m_to_H
      call real_bl_rule(age(i,j,:), bl_age(i,j,:), bl_layers_of(p%h(i,j,:), hbl), step_yr)
    enddo ; enddo
    call pkg_check(error, p, pkg_get(p, "age"), age, more="the age after a step with the mixed layer depth of " // &
                   "each column", thr=1.0e-14)
    call pkg_check(error, p, pkg_get(p, "BL_age"), bl_age, more="the residence time after a step with the " // &
                   "mixed layer depth of each column", thr=1.0e-14)

    call pkg_step(p, evap=.true., h_BL=h_BL)
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      call real_bl_rule(age(i,j,:), bl_age(i,j,:), bl_layers_of(p%h(i,j,:), h_BL(i,j)), step_yr)
    enddo ; enddo
    call pkg_check(error, p, pkg_get(p, "age"), age, more="the age after a second step with the h_BL of each " // &
                   "column and the arguments of the surface fluxes", thr=1.0e-14)
    call pkg_check(error, p, pkg_get(p, "BL_age"), bl_age, more="the residence time accumulated over two " // &
                   "steps, the second with h_BL and the arguments of the surface fluxes", thr=1.0e-14)
  end associate
  deallocate(h_BL)
  call pkg_end(p)
end subroutine test_ideal_age_real_bl_columns

!> The number of layers in the boundary layer is the fraction of the water column above the bottom of the boundary
!! layer, counted in layers.  With layers of 200 m, a boundary layer that is 0, 200, 300 or 1500 m thick has 0, 1, 1.5
!! and 5 layers (the whole water column, when it is deeper than the water).
subroutine test_count_bl_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: Hbl(:,:), BL_layers(:,:) ! The thickness of the boundary layer [H ~> m or kg m-2] and the
                                                ! number of layers in it [nondim]
  real :: expected(4) ! The expected number of layers [nondim]
  real :: hb(4) ! The thicknesses of the boundary layers [m]
  integer :: i

  call pkg_setup(p, "flow_count_bl", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True'])
  allocate(Hbl(p%fx%G%isd:p%fx%G%ied,p%fx%G%jsd:p%fx%G%jed), BL_layers(p%fx%G%isd:p%fx%G%ied,p%fx%G%jsd:p%fx%G%jed))
  Hbl(:,:) = 0.0 ; hb = [0.0, 200.0, 300.0, 1500.0]
  do i=0,3
    Hbl(p%fx%G%isc+i,:) = hb(i+1) * p%fx%GV%m_to_H
  enddo
  expected = [0.0, 1.0, 1.5, 5.0]
  call count_BL_layers(p%fx%G, p%fx%GV, p%h, Hbl, BL_layers)
  do i=0,3
    call check_real(error, BL_layers(p%fx%G%isc+i,p%fx%G%jsc), expected(i+1), &
                    more="number of layers in the boundary layer", thr=1.0e-12)
  enddo
  call pkg_end(p)
end subroutine test_count_bl_layers

!> The dye tracers are one where the longitude, the latitude and the depth of the centers of the layers are in
!! the source regions, and zero elsewhere.  The first region is the cell centered at 150 and 250 km east and 0 km north,
!! at the depth of 150 to 450 m, which contains only the second layer, whose center is at 300 m.  The second region
!! is the whole domain.  The dye is set again after each step, whatever the model did to it.
subroutine test_dye(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: dye(:,:,:), expected(:,:,:) ! The dye and its expected value [conc]
  real :: values(5) ! The stocks [conc kg]
  character(len=40) :: names(5), units(5) ! The names and units of the stocks
  integer :: i, j, n
  character(len=60) :: params(8)

  params = [character(len=60) :: 'USE_REGIONAL_DYES = True', 'NUM_DYE_TRACERS = 2', &
            'DYE_SOURCE_MINLON = 100.0, 0.0', 'DYE_SOURCE_MAXLON = 300.0, 400.0', &
            'DYE_SOURCE_MINLAT = -50.0, -200.0', 'DYE_SOURCE_MAXLAT = 50.0, 200.0', &
            'DYE_SOURCE_MINDEPTH = 150.0, 0.0', 'DYE_SOURCE_MAXDEPTH = 450.0, 1000.0']
  call pkg_setup(p, "flow_dye", params)
  call check_grid(error, p)
  call check(error, p%tr_Reg%ntr, 2, more="two dye tracers are registered")
  call source_cell(p, i, j)

  dye = pkg_get(p, "dye001")
  allocate(expected, mold=dye) ; expected(:,:,:) = 0.0 ; expected(i:i+1,j,2) = 1.0
  call pkg_check(error, p, dye, expected, more="the first dye is in its source region only")
  dye = pkg_get(p, "dye002")
  expected(:,:,:) = 1.0
  call pkg_check(error, p, dye, expected, more="the second dye is everywhere")

  expected(:,:,:) = 0.25
  call pkg_put(p, "dye001", expected)
  call pkg_step(p)
  dye = pkg_get(p, "dye001")
  expected(i:i+1,j,2) = 1.0
  call pkg_check(error, p, dye, expected, more="the dye is reset in its source region and kept elsewhere", &
                 thr=1.0e-12)
  call pkg_put(p, "dye001", expected)
  call pkg_step(p, evap=.true.)
  dye = pkg_get(p, "dye001")
  call pkg_check(error, p, dye, expected, more="the same with the surface fluxes applied, which are zero", &
                 thr=1.0e-12)

  call pkg_surface(p)
  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 2, more="two dye stocks")
  call check(error, trim(names(2)), "dye002", more="name of the second dye stock")
  call check(error, trim(units(2)), "conc kg", more="units of the dye stock")
  call check_real(error, values(1), pkg_inventory(p, dye), more="the stock of the first dye", rel=.true., thr=1.0e-10)
  call check_real(error, values(2), 60.0*(p%fx%G%areaT(i,j)*p%fx%US%L_to_m**2) * &
                  (200.0*p%fx%GV%m_to_H*p%fx%GV%H_to_kg_m2) , more="the stock of the second dye is the mass of water", &
                  rel=.true., thr=1.0e-10)
  call pkg_end(p)
end subroutine test_dye

!> The limits of the dye regions are at the centers of cells and layers.  A cell is in a region if its center is
!! east of the western limit and at or west of the eastern limit, and north of the southern limit and at or south of
!! the northern limit, and a layer if its center is strictly between the two depths.  The first region, from 150 to
!! 250 km east, -100 to 0 km north and 100 to 500 m deep, is the second layer of the cell at 250 km east and 0 km
!! north.  The second region is the top 450 m of the whole domain, the top two layers, except at a land point at 350
!! km east and 100 km north.  In a step, the layers are given the thicknesses 100, 100, 100, 350 and 350 m by
!! entrainment, so that the depths of their centers are 50, 150, 250, 475 and 825 m, and the dye is set in the
!! layers whose centers after the step, not before it, are in the regions.  The dye elsewhere is uniform, so the
!! mixing keeps it.  The step is taken without and with the arguments of the surface fluxes, which are zero.
subroutine test_dye_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: dye(:,:,:), expected(:,:,:) ! The dye and its expected value [conc]
  real, allocatable :: h_new(:,:,:) ! The thicknesses after the step [H ~> m or kg m-2]
  integer :: i, j, il, jl, n
  logical :: evap ! True if the arguments of the surface fluxes, which are zero, are given
  character(len=60) :: suffix ! The end of the messages, which says whether evap is true
  character(len=60) :: params(8)

  params = [character(len=60) :: 'USE_REGIONAL_DYES = True', 'NUM_DYE_TRACERS = 2', &
            'DYE_SOURCE_MINLON = 150.0, 0.0', 'DYE_SOURCE_MAXLON = 250.0, 400.0', &
            'DYE_SOURCE_MINLAT = -100.0, -200.0', 'DYE_SOURCE_MAXLAT = 0.0, 200.0', &
            'DYE_SOURCE_MINDEPTH = 100.0, 0.0', 'DYE_SOURCE_MAXDEPTH = 500.0, 450.0']
  call pkg_setup(p, "flow_dye_limits", params, land_point=[4, 3])
  call check_grid(error, p)
  call source_cell(p, i, j)
  il = p%fx%G%isc + 3 ; jl = p%fx%G%jsc + 2
  call check_real(error, p%fx%G%geoLonT(il,jl), 350.0, more="longitude of the land point", thr=1.0e-9)
  call check_real(error, p%fx%G%geoLatT(il,jl), 100.0, more="latitude of the land point", thr=1.0e-9)

  dye = pkg_get(p, "dye001")
  allocate(expected, mold=dye) ; expected(:,:,:) = 0.0 ; expected(i+1,j,2) = 1.0
  call pkg_check(error, p, dye, expected, more="the first dye is in the cell and layer at its upper limits only")
  dye = pkg_get(p, "dye002")
  expected(:,:,:) = 0.0 ; expected(:,:,1:2) = 1.0 ; expected(il,jl,:) = 0.0
  call pkg_check(error, p, dye, expected, more="the second dye is in the top two layers, but not on land")

  associate (GV => p%fx%GV)
    allocate(h_new, mold=p%h)
    h_new(:,:,1:3) = 100.0*GV%m_to_H ; h_new(:,:,4:5) = 350.0*GV%m_to_H
    ! With h_new(k) = h(k) + ea(k) - ea(k+1), as nothing is entrained from below
    p%ea(:,:,1) = 0.0 ; p%ea(:,:,2) = 100.0*GV%m_to_H ; p%ea(:,:,3) = 200.0*GV%m_to_H
    p%ea(:,:,4) = 300.0*GV%m_to_H ; p%ea(:,:,5) = 150.0*GV%m_to_H
  end associate
  do n=1,2
    evap = (n == 2)
    suffix = "" ; if (evap) suffix = ", with the arguments of the surface fluxes"
    expected(:,:,:) = 0.25
    call pkg_put(p, "dye001", expected) ; call pkg_put(p, "dye002", expected)
    call column_step(p, h_new, evap)
    dye = pkg_get(p, "dye001")
    expected(:,:,:) = 0.25 ; expected(i+1,j,2:4) = 1.0
    call pkg_check(error, p, dye, expected, thr=1.0e-12, more="the first dye is set in the layers of the region " // &
                   "after the step"//trim(suffix))
    dye = pkg_get(p, "dye002")
    expected(:,:,:) = 0.25 ; expected(:,:,1:3) = 1.0 ; expected(il,jl,:) = 0.25
    call pkg_check(error, p, dye, expected, thr=1.0e-12, more="the second dye is set in the layers of the " // &
                   "region after the step, but not on land"//trim(suffix))
  enddo
  call pkg_end(p)
end subroutine test_dye_limits

!> The oil has two tracers.  The first is injected in the second layer, and the second is injected evenly in the
!! water column, of a cell with a source of 1 kg s-1.  The mass that is injected in a step is the rate times
!! the time step, 86400 kg, which is the integral of the concentration over the volume of the cell.  The second
!! tracer decays with a time scale of 10 days, which in a step of a day multiplies it by 0.9, and nothing else changes.
subroutine test_oil(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: oil(:,:,:), expected(:,:,:) ! The oil and its expected value [kg m-3]
  real :: values(5) ! The stocks [kg m-3 kg]
  character(len=40) :: names(5), units(5) ! The names and units of the stocks
  real :: vol ! The volume of a layer of a cell [m3]
  integer :: i, j, n
  character(len=60) :: params(5)

  params = [character(len=60) :: 'USE_OIL_TRACER = True', 'OIL_SOURCE_LONGITUDE = 150.0', &
            'OIL_SOURCE_LATITUDE = 0.0', 'OIL_SOURCE_LAYER = 2, -1, 0, 0', 'OIL_DECAY_DAYS = 0.0, 10.0, 0.0, 0.0']
  call pkg_setup(p, "flow_oil", params)
  call check_grid(error, p)
  call source_cell(p, i, j)
  call check(error, p%tr_Reg%ntr, 2, more="two oil tracers are registered")
  vol = 200.0 * 1.0e10

  oil = pkg_get(p, "oil_01")
  allocate(expected, mold=oil) ; expected(:,:,:) = 0.0
  call pkg_check(error, p, oil, expected, more="there is no oil at the start")

  call pkg_step(p)
  oil = pkg_get(p, "oil_01")
  expected(i,j,2) = 86400.0 / vol
  call pkg_check(error, p, oil, expected, more="oil is injected in the second layer of the source cell", thr=1.0e-22)
  call check_real(error, sum(oil(i,j,:))*vol, 86400.0, more="the injected mass is the rate times the time step", &
                  rel=.true., thr=1.0e-10)
  oil = pkg_get(p, "oil_02")
  expected(:,:,:) = 0.0 ; expected(i,j,:) = 86400.0 / (5.0*vol)
  call pkg_check(error, p, oil, expected, more="oil is injected evenly in the water column of the source cell", &
                 thr=1.0e-22)
  call check_real(error, sum(oil(i,j,:))*vol, 86400.0, more="the injected mass of the second tracer", &
                  rel=.true., thr=1.0e-10)

  expected(:,:,:) = 1.0
  call pkg_put(p, "oil_02", expected)
  call pkg_step(p, evap=.true.)
  oil = pkg_get(p, "oil_02")
  expected(:,:,:) = 0.9 ; expected(i,j,:) = 0.9 + 86400.0 / (5.0*vol)
  call pkg_check(error, p, oil, expected, more="the second oil decays by a tenth in a step", thr=1.0e-12)

  call pkg_surface(p)
  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 2, more="two oil stocks")
  call check(error, trim(names(1)), "oil_01", more="name of the first oil stock")
  call check(error, trim(units(1)), "kg m-3 kg", more="units of the oil stock")
  call check_real(error, values(2), pkg_inventory(p, oil), more="the stock of the second oil", rel=.true., thr=1.0e-10)
  call pkg_end(p)

  ! A negative decay time selects a decay that depends on the temperature, with a time scale of 12 days at 20 degC
  ! that is multiplied by 3 for each 10 degC that the water is colder, here 36 days at 10 degC.
  params(5) = 'OIL_DECAY_DAYS = 0.0, -1.0, 0.0, 0.0'
  call pkg_setup(p, "flow_oil_T", params)
  expected(:,:,:) = 1.0
  call pkg_put(p, "oil_02", expected)
  call pkg_step(p)
  oil = pkg_get(p, "oil_02")
  expected(:,:,:) = 1.0 - 1.0/36.0 ; expected(i,j,:) = 1.0 - 1.0/36.0 + 86400.0 / (5.0*vol)
  if (p%fx%US%degC_to_C == 1.0) then
    call pkg_check(error, p, oil, expected, more="decay that depends on the temperature, at 10 degC", thr=1.0e-12)
  else
    ! Production bug #64: oil_tracer_column_physics (src/tracer/oil_tracer.F90) forms the exponent of the temperature
    ! dependent decay as (T - 20*degC_to_C)/10*degC_to_C, with T in [C], instead of (T*C_to_degC - 20)/10, so
    ! the decay time depends on the temperature scaling.  The decay is not checked when C is rescaled; the
    ! injection is still checked, as the difference between the source cell and any other cell.
    call check_real_array(error, [oil(i,j,:) - oil(i,j+merge(1, -1, j < p%fx%G%jec),:)], &
                          [spread(86400.0 / (5.0*vol), 1, size(oil, 3))], more="oil injected with a decay " // &
                          "that depends on the temperature", thr=1.0e-12)
  endif
  call pkg_end(p)
end subroutine test_oil

!> The oil is not injected before its start year, and it is injected in the layer above the bottom when the layers
!! within 10 m of the bottom would be too thin to take it.
subroutine test_oil_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: oil(:,:,:), expected(:,:,:) ! The oil and its expected value [kg m-3]
  integer :: i, j
  character(len=60) :: params(6)

  params = [character(len=60) :: 'USE_OIL_TRACER = True', 'OIL_SOURCE_LONGITUDE = 150.0', &
            'OIL_SOURCE_LATITUDE = 0.0', 'OIL_SOURCE_LAYER = 5, 0, 0, 0', 'OIL_DATED_START_YEAR = 1.0', &
            'OIL_DECAY_DAYS = 0.0, 0.0, 0.0, 0.0']
  call pkg_setup(p, "flow_oil_start", params)
  call source_cell(p, i, j)
  call pkg_step(p)
  oil = pkg_get(p, "oil_01")
  allocate(expected, mold=oil) ; expected(:,:,:) = 0.0
  call pkg_check(error, p, oil, expected, more="no oil is injected before the start year")
  call pkg_end(p)

  params(5) = 'OIL_DATED_START_YEAR = 0.0'
  call pkg_setup(p, "flow_oil_thin", params)
  p%h(:,:,5) = 5.0*p%fx%GV%m_to_H
  call pkg_step(p)
  oil = pkg_get(p, "oil_01")
  expected(:,:,:) = 0.0 ; expected(i,j,4) = 86400.0 / (200.0 * 1.0e10)
  call pkg_check(error, p, oil, expected, &
                 more="oil that is meant for a layer that is too thin goes to the layer above", &
                 thr=1.0e-22)

  p%h(:,:,5) = 200.0*p%fx%GV%m_to_H
  call pkg_put(p, "oil_01", 0.0*expected)
  call pkg_step(p)
  oil = pkg_get(p, "oil_01")
  expected(:,:,:) = 0.0 ; expected(i,j,5) = 86400.0 / (200.0 * 1.0e10)
  call pkg_check(error, p, oil, expected, more="oil is injected in the layer that was asked for", thr=1.0e-22)
  call pkg_end(p)
end subroutine test_oil_limits

!> The source of the oil is at 100 km east and -50 km north, the southwestern corner of the cell centered at 150 km
!! east and 0 km north, which is the cell that gets the oil.  The source rate is 7 kg s-1, and the time is one year
!! into the run, between the start and end years of 0 and 2.  After the step (h_new), the two layers at the bottom
!! are each 6 m thick, whereas all the layers are 200 m thick before it (h_old).  The oil for the fifth layer goes to
!! the fourth, the lowest whose top is at least 10 m above the bottom after the step, with a concentration of
!! 7 kg s-1 * 86400 s / (6 m * 1e10 m2).  The second tracer is injected evenly over the 612 m of the water column
!! after the step and decays with a time scale of half a day, shorter than the step, so the 1 kg m-3 that it had is
!! gone but does not become negative.  With an end year of 0.5 no oil is injected.  Only the second tracer is given
!! a decay (the first never decays, #67), and both tracers have a source (#156).
subroutine test_oil_rate_corner_end(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: oil(:,:,:), expected(:,:,:) ! The oil and its expected value [kg m-3]
  real, allocatable :: h_new(:,:,:) ! The thicknesses after the step [H ~> m or kg m-2]
  integer :: i, j, n
  character(len=60) :: params(8)

  params = [character(len=60) :: 'USE_OIL_TRACER = True', 'OIL_SOURCE_LONGITUDE = 100.0', &
            'OIL_SOURCE_LATITUDE = -50.0', 'OIL_SOURCE_LAYER = 5, -1, 0, 0', 'OIL_SOURCE_RATE = 7.0', &
            'OIL_DECAY_DAYS = 0.0, 0.5, 0.0, 0.0', 'OIL_DATED_START_YEAR = 0.0', 'OIL_DATED_END_YEAR = 2.0']
  do n=1,2
    if (n == 2) params(8) = 'OIL_DATED_END_YEAR = 0.5'
    call pkg_setup(p, "flow_oil_rate", params, time_sec=sec_per_yr)
    call check_grid(error, p)
    call source_cell(p, i, j)
    h_new = p%h ; h_new(:,:,4:5) = 6.0*p%fx%GV%m_to_H
    oil = pkg_get(p, "oil_02")
    allocate(expected, mold=oil) ; expected(:,:,:) = 1.0
    call pkg_put(p, "oil_02", expected)
    call column_step(p, h_new, .false.)

    oil = pkg_get(p, "oil_01")
    expected(:,:,:) = 0.0
    if (n == 1) expected(i,j,4) = 7.0*86400.0 / (6.0 * 1.0e10)
    call pkg_check(error, p, oil, expected, thr=1.0e-17, more=trim(params(8))//": the first oil tracer, " // &
                   "injected at its rate in the cell of the corner, above the two thin layers")
    oil = pkg_get(p, "oil_02")
    expected(:,:,:) = 0.0
    if (n == 1) expected(i,j,:) = 7.0*86400.0 / (612.0 * 1.0e10)
    call pkg_check(error, p, oil, expected, thr=1.0e-17, more=trim(params(8))//": the second oil tracer, " // &
                   "which decays to zero in a step that is longer than its decay time, and is injected evenly")
    deallocate(expected)
    call pkg_end(p)
  enddo
end subroutine test_oil_rate_corner_end

!> The packages that need no files can be selected together, with the tracers of each in the registry in the order
!! of the packages.  All the stocks are reported, in the order of the packages, with a stock for each of the tracers
!! that have one.  With every tracer set to values that differ between the tracers, each stock is the mass-weighted
!! integral of the tracer of its name.
subroutine test_all_packages(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:) ! A tracer [conc]
  real :: values(30) ! The stocks [conc kg]
  character(len=40) :: names(30), units(30) ! The names and units of the stocks
  integer :: i, j, k, n, m
  character(len=60) :: params(18)

  params = [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True', 'USE_REGIONAL_DYES = True', 'NUM_DYE_TRACERS = 1', &
            'DYE_SOURCE_MINLON = 0.0', 'DYE_SOURCE_MAXLON = 400.0', 'DYE_SOURCE_MINLAT = -200.0', &
            'DYE_SOURCE_MAXLAT = 200.0', 'DYE_SOURCE_MINDEPTH = 0.0', 'DYE_SOURCE_MAXDEPTH = 1000.0', &
            'USE_OIL_TRACER = True', 'OIL_SOURCE_LONGITUDE = 150.0', 'OIL_SOURCE_LATITUDE = 0.0', &
            'OIL_SOURCE_LAYER = 1, 0, 0, 0', 'USE_DOME_TRACER = True', 'USE_ADVECTION_TEST_TRACER = True', &
            'ADVECTION_TEST_X_WIDTH = 200.0', 'ADVECTION_TEST_Y_WIDTH = 200.0', 'USE_RGC_TRACER = True']
  call pkg_setup(p, "flow_all", params)
  call check(error, p%tr_Reg%ntr, 1 + 1 + 1 + 11 + 11 + 1, more="tracers of the packages that were selected")
  call pkg_surface(p)
  call pkg_stocks(p, values, names, units, n, stock_index=1)
  call check(error, n, 0, more="the packages offer no stock by index")
  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 1 + 1 + 1 + 11, more="stocks of the packages that report them")
  call check(error, trim(names(1)), "age", more="the first stock is of the ideal age")
  call check(error, trim(names(2)), "dye001", more="the second stock is of the dye")
  call check(error, trim(names(3)), "oil_01", more="the third stock is of the oil")
  call check(error, trim(names(4)), "tr1", more="the stocks of the advection test tracers follow")
  call check(error, trim(names(14)), "tr11", more="the last stock is of the last advection test tracer")

  do m=1,p%tr_Reg%ntr
    tr = pkg_get(p, trim(p%tr_Reg%Tr(m)%name))
    do k=1,p%fx%GV%ke ; do j=p%fx%G%jsd,p%fx%G%jed ; do i=p%fx%G%isd,p%fx%G%ied
      tr(i,j,k) = real(m) + 0.1*real(k) + 0.01*real(i - p%fx%G%isc) + 0.003*real(j - p%fx%G%jsc)
    enddo ; enddo ; enddo
    call pkg_put(p, trim(p%tr_Reg%Tr(m)%name), tr)
  enddo
  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 14, more="the number of stocks of tracers with values")
  do m=1,min(n, size(values))
    call check_real(error, values(m), pkg_inventory(p, pkg_get(p, trim(names(m)))), rel=.true., thr=1.0e-12, &
                    more="the stock "//trim(names(m))//" is the integral of the tracer of that name")
  enddo
  call pkg_end(p)
end subroutine test_all_packages

!> The column physics of all the packages that need no files, selected together, with tracers that differ between
!! points and layers, entrainment from above and below that differs between points and between ea and eb, layer
!! thicknesses before the step that differ between points, the thicknesses after the step that follow from them and
!! the entrainment, h_new(k) = h_old(k) + ea(k) - eb(k-1) + eb(k) - ea(k+1), and rain and evaporation that differ
!! between points.  Each tracer is compared with a copy to which applyTracerBoundaryFluxesInOut (when the
!! arguments of the surface fluxes are given) and tracer_vertdiff are applied directly, with the thicknesses
!! before the step, and then the rule of its package:
!! - the RGC tracer is set to 1 in the top layer west of the continental shelf length, 150 km, before the mixing;
!! - the age is set to zero in the top layer and ages by the time step below it;
!! - the dye is set to 1 in the cells at 150 and 250 km east and 0 km north, in the layers whose centers are
!!   less than 450 m deep with the thicknesses after the step;
!! - the first oil tracer gets 86400 kg in the second layer of the cell at 150 km east and 0 km north, with the
!!   thickness after the step, and the second decays by a tenth and then gets 86400 kg spread evenly over that
!!   column;
!! - the tracers of DOME and of the advection test are only mixed.
!! This is done once without and once with the arguments of the surface fluxes.
subroutine test_column_fns_all(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), ref(:,:,:) ! A tracer after the step and its expected value [conc]
  real, allocatable :: init(:,:,:,:) ! The tracers before the step [conc]
  real, allocatable :: h_new(:,:,:) ! The thicknesses after the step [H ~> m or kg m-2]
  real :: step_yr ! The time step [years]
  real :: z_top, z_center ! The depths of the top and the center of a layer [m]
  integer :: i, j, k, m, n, io, jo, is, js, nz
  logical :: evap ! True if the arguments of the surface fluxes are given
  character(len=32) :: name ! The name of a tracer
  character(len=60) :: params(20)

  params = [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True', 'USE_REGIONAL_DYES = True', 'NUM_DYE_TRACERS = 1', &
            'DYE_SOURCE_MINLON = 100.0', 'DYE_SOURCE_MAXLON = 300.0', 'DYE_SOURCE_MINLAT = -50.0', &
            'DYE_SOURCE_MAXLAT = 50.0', 'DYE_SOURCE_MINDEPTH = 0.0', 'DYE_SOURCE_MAXDEPTH = 450.0', &
            'USE_OIL_TRACER = True', 'OIL_SOURCE_LONGITUDE = 150.0', 'OIL_SOURCE_LATITUDE = 0.0', &
            'OIL_SOURCE_LAYER = 2, -1, 0, 0', 'OIL_DECAY_DAYS = 0.0, 10.0, 0.0, 0.0', 'USE_DOME_TRACER = True', &
            'USE_ADVECTION_TEST_TRACER = True', 'ADVECTION_TEST_X_WIDTH = 200.0', 'ADVECTION_TEST_Y_WIDTH = 200.0', &
            'USE_RGC_TRACER = True', 'CONT_SHELF_LENGTH = 150.0']
  call pkg_setup(p, "flow_column_all", params)
  call check_grid(error, p)
  call check(error, p%tr_Reg%ntr, 1 + 1 + 2 + 11 + 11 + 1, more="tracers of the packages that were selected")
  associate (G => p%fx%G, GV => p%fx%GV, US => p%fx%US)
    is = G%isc ; js = G%jsc ; nz = GV%ke
    step_yr = (p%dt*US%T_to_s) / sec_per_yr
    allocate(h_new, mold=p%h)
    allocate(init(G%isd:G%ied,G%jsd:G%jed,nz,p%tr_Reg%ntr))
    do j=G%jsd,G%jed ; do i=G%isd,G%ied
      io = i - G%isd ; jo = j - G%jsd
      do k=1,nz
        p%h(i,j,k) = (180.0 + 10.0*real(io) + 6.0*real(jo) + 4.0*real(k)) * GV%m_to_H
        p%ea(i,j,k) = 0.0 ; p%eb(i,j,k) = 0.0
        if (k > 1) p%ea(i,j,k) = (4.0 + real(io) + 2.0*real(jo) + real(k)) * GV%m_to_H
        if (k < nz) p%eb(i,j,k) = (3.0 + 2.0*real(io) + real(jo) + 0.5*real(k)) * GV%m_to_H
      enddo
      p%fluxes%netMassIn(i,j) = (0.4 + 0.1*real(io)) * GV%m_to_H
      p%fluxes%netMassOut(i,j) = -(0.3 + 0.1*real(jo)) * GV%m_to_H
    enddo ; enddo
    do k=1,nz
      h_new(:,:,k) = p%h(:,:,k) + (p%ea(:,:,k) + p%eb(:,:,k))
      if (k > 1) h_new(:,:,k) = h_new(:,:,k) - p%eb(:,:,k-1)
      if (k < nz) h_new(:,:,k) = h_new(:,:,k) - p%ea(:,:,k+1)
    enddo

    do n=1,2
      evap = (n == 2)
      do m=1,p%tr_Reg%ntr
        do k=1,nz ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
          io = i - G%isd ; jo = j - G%jsd
          init(i,j,k,m) = 1.0 + 0.01*real(m) + 0.1*real(io) + 0.07*real(jo) + 0.2*real(k) + 0.03*real(k)**2
        enddo ; enddo ; enddo
        call pkg_put(p, trim(p%tr_Reg%Tr(m)%name), init(:,:,:,m))
      enddo
      call column_step(p, h_new, evap)

      do m=1,p%tr_Reg%ntr
        name = p%tr_Reg%Tr(m)%name
        ref = init(:,:,:,m)
        if (trim(name) == "tr_RGC1") then
          do j=G%jsc,G%jec ; do i=G%isc,G%iec
            if (i <= is+1) ref(i,j,1) = 1.0
          enddo ; enddo
        endif
        call mix_copy(p, ref, evap)
        select case (trim(name))
          case ("age")
            ref(:,:,1) = 0.0 ; ref(:,:,2:) = ref(:,:,2:) + step_yr
          case ("dye001")
            do i=is+1,is+2
              z_top = 0.0
              do k=1,nz
                z_center = z_top + 0.5*h_new(i,js+1,k)*GV%H_to_m
                if (z_center < 450.0) ref(i,js+1,k) = 1.0
                z_top = z_top + h_new(i,js+1,k)*GV%H_to_m
              enddo
            enddo
          case ("oil_01")
            ref(is+1,js+1,2) = ref(is+1,js+1,2) + 86400.0 / ((h_new(is+1,js+1,2)*GV%H_to_m) * 1.0e10)
          case ("oil_02")
            ref(:,:,:) = 0.9*ref(:,:,:)
            ref(is+1,js+1,:) = ref(is+1,js+1,:) + 86400.0 / ((sum(h_new(is+1,js+1,:))*GV%H_to_m) * 1.0e10)
        end select
        tr = pkg_get(p, trim(name))
        call pkg_check(error, p, tr, ref, thr=1.0e-12, more="the tracer "//trim(name)//" after a step "// &
                       trim(merge("with the surface fluxes   ", "without the surface fluxes", evap)))
      enddo
    enddo
  end associate
  call pkg_end(p)
end subroutine test_column_fns_all

!> With the real depth of the boundary layer, the vintage and the dated age follow the same rules as with a fixed
!! depth (test_ideal_age_variants): they age below the boundary layer only if they are ageing tracers whose start
!! year has passed.  Thirty years into the run, with a boundary layer of 1.5 layers, the vintage is its young value,
!! 1e-20 exp((30 - 10)/30), in the top layer, half of it in the second layer, which is half in the boundary layer,
!! and zero below, and the dated age, whose start year is 40, is zero everywhere.  ideal_age_tracer_column_physics
!! (src/tracer/ideal_age_example.F90) adds the time step below the boundary layer to every tracer with this option,
!! which is #350, so this test fails until it is fixed.
subroutine test_real_bl_ages_bug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! A tracer and its expected value [years or other units]
  real :: young ! The young value of the vintage [nondim]
  integer :: i, j

  call pkg_setup(p, "flow_bug_real_bl_ages", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True', &
                 'DO_IDEAL_VINTAGE = True', 'DO_IDEAL_AGE_DATED = True', 'USE_REAL_BL_DEPTH = True', &
                 'IDEAL_VINTAGE_START_YEAR = 10.0', 'IDEAL_AGE_DATED_START_YEAR = 40.0'], time_sec=30.0*sec_per_yr)
  p%mld(:,:) = 300.0*p%fx%US%m_to_Z
  call pkg_step(p)
  young = 1.0e-20 * exp(20.0/30.0)
  tr = pkg_get(p, "vintage")
  allocate(expected, mold=tr) ; expected(:,:,:) = 0.0 ; expected(:,:,1) = young ; expected(:,:,2) = 0.5*young
  do j=p%fx%G%jsc,p%fx%G%jec ; do i=p%fx%G%isc,p%fx%G%iec
    call check_real_array(error, tr(i,j,:), expected(i,j,:), thr=1.0e-31, &
                          more="the vintage with the real boundary layer is not aged (#350)")
  enddo ; enddo
  tr = pkg_get(p, "age_dated")
  expected(:,:,:) = 0.0
  call pkg_check(error, p, tr, expected, thr=0.0, more="the dated age with the real boundary layer does not age " // &
                 "before its start year (#350)")
  call pkg_end(p)
end subroutine test_real_bl_ages_bug

!> A boundary layer that is deeper than the water, 1500 m in 1000 m, contains all the layers (test_count_bl_layers
!! counts 5 of them).  After 10 steps the residence time in the boundary layer is 10 time steps in every layer, and
!! the age is zero in every layer.  ideal_age_tracer_column_physics (src/tracer/ideal_age_example.F90) treats the
!! bottom layer again as the partial layer below the boundary layer, with a fraction of zero in it, which is
!! #351, so this test fails until it is fixed.
subroutine test_bl_bottom_bug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! A tracer and its expected value [years]
  real :: step_yr ! The time step [years]
  integer :: n

  call pkg_setup(p, "flow_bug_bl_bottom", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True', &
                 'DO_BL_RESIDENCE = True', 'USE_REAL_BL_DEPTH = True'])
  step_yr = (p%dt*p%fx%US%T_to_s) / sec_per_yr
  p%mld(:,:) = 1500.0*p%fx%US%m_to_Z
  do n=1,10 ; call pkg_step(p) ; enddo
  tr = pkg_get(p, "BL_age")
  allocate(expected, mold=tr) ; expected(:,:,:) = 10.0*step_yr
  call pkg_check(error, p, tr, expected, thr=1.0e-14, more="the residence time in a boundary layer that " // &
                 "reaches the bottom, in units of the time step (#351)")
  tr = pkg_get(p, "age")
  expected(:,:,:) = 0.0
  call pkg_check(error, p, tr, expected, thr=1.0e-14, more="the age in a boundary layer that reaches the " // &
                 "bottom (#351)")
  call pkg_end(p)
end subroutine test_bl_bottom_bug

end module MOM_tracer_flow_control_tests
