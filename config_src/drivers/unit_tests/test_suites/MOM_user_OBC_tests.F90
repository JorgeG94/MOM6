! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the open boundary data of the idealized configurations in src/user: Kelvin, shelfwave, tidal_bay,
!! supercritical, dyed_channel, dyed_obcs and DOME.
!!
!! The grid of these tests is 8 x 6 cells of 100 km, so that the domain is 800 x 600 km, with a flat bottom and
!! five layers that are 200 m thick, and it has a constant Coriolis parameter of 1e-4 s-1.  The cell centers are at
!! x = 50, 150, ... km and y = 50, 150, ... km.  Expected values are in MKS units, so that when the tests are run
!! with dimensional rescaling they check the unit conversions.  The segments of the boundaries are set up with the
!! set up of the open boundary test suite, and the routines of the configurations are then called, as the
!! initialization and the update of the open boundary data do in a model.  Several tests make the layer thicknesses,
!! the widths of the faces and the Coriolis parameter differ from cell to cell (set_uneven_cells), so that a value
!! taken from the wrong cell, face or corner is noticed, and restore the shared grid afterwards.
!!
!! The tests that check the intended results where the source has a known bug are collected separately
!! (collect_Kelvin_h_tests, collect_Kelvin_origin_tests and collect_supercritical_turn_tests), and their drivers are
!! expected to fail until these bugs are fixed.
module MOM_user_OBC_tests

use MOM_open_boundary, only : ocean_OBC_type, segment_thickness_reservoir_init
use MOM_open_boundary, only : OBC_DIRECTION_N, OBC_DIRECTION_S, OBC_DIRECTION_E, OBC_DIRECTION_W
use MOM_boundary_update, only : update_OBC_CS, call_OBC_register, update_OBC_data, OBC_register_end
use MOM_open_boundary_tests, only : obc_state, setup_obc_state, end_obc_state, obc_case, begin_case, end_case
use MOM_test_fixture, only : test_fixture_type, shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_time_manager, only : time_type, set_time
use MOM_tracer_registry, only : tracer_registry_type, tracer_registry_init, register_tracer, tracer_registry_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, to_string
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

use DOME_initialization, only : DOME_set_OBC_data, register_DOME_OBC
use dyed_channel_initialization, only : dyed_channel_OBC_CS, register_dyed_channel_OBC, dyed_channel_OBC_end
use dyed_channel_initialization, only : dyed_channel_set_OBC_tracer_data, dyed_channel_update_flow
use dyed_obcs_initialization, only : dyed_obcs_set_OBC_data
use Kelvin_initialization, only : Kelvin_OBC_CS, register_Kelvin_OBC, Kelvin_OBC_end, Kelvin_set_OBC_data
use shelfwave_initialization, only : shelfwave_OBC_CS, register_shelfwave_OBC, shelfwave_OBC_end
use shelfwave_initialization, only : shelfwave_set_OBC_data
use supercritical_initialization, only : supercritical_set_OBC_data
use tidal_bay_initialization, only : tidal_bay_OBC_CS, register_tidal_bay_OBC, tidal_bay_set_OBC_data

implicit none ; private

public :: collect_tests, collect_tests_meters
public :: collect_Kelvin_h_tests, collect_Kelvin_origin_tests, collect_supercritical_turn_tests

real, parameter :: pi = 4.0*atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: unset = 7.0 !< A value that is put in the arrays that the configurations should not change [A]
real :: ax_per_km = 1.0 !< The number of units of the grid axes in a km, 1 for axes in km and 1000 for axes in
                        !! meters, for the parameters that are given in the units of the axes [axis km-1]

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  ax_per_km = 1.0
  tests = [ &
    new_unittest("Kelvin wave amplitude decays offshore with the deformation radius", test_Kelvin_barotropic), &
    new_unittest("Kelvin wave on a rotated coast with nudged and tangential boundary data", test_Kelvin_rotated), &
    new_unittest("Kelvin wave of the first baroclinic mode", test_Kelvin_baroclinic), &
    new_unittest("Kelvin wave enters on the east after two quarter turns", test_Kelvin_turned), &
    new_unittest("Kelvin wave on boundaries of every direction after quarter turns of the grid", test_Kelvin_quarter), &
    new_unittest("Kelvin wave on cells of uneven depth, width and Coriolis parameter", test_Kelvin_uneven), &
    new_unittest("Kelvin wave of the second baroclinic mode", test_Kelvin_mode2), &
    new_unittest("Kelvin wave with the default period, amplitudes, coast and nudging", test_Kelvin_defaults), &
    new_unittest("shelf wave is a travelling wave of the boundary velocity", test_shelfwave), &
    new_unittest("shelf wave of the second cross-shore mode with axes that start away from 0", &
                 test_shelfwave_origin_mode), &
    new_unittest("shelf wave with the default amplitude and lengths", test_shelfwave_defaults), &
    new_unittest("tidal bay SSH and transport follow the tide on boundaries in all directions", test_tidal_bay), &
    new_unittest("supercritical inflow has the configured velocity", test_supercritical), &
    new_unittest("dyed channel flow oscillates around the mean flow and the dye marks a segment", test_dyed_channel), &
    new_unittest("dyed channel and supercritical flows on every kind of segment", test_segment_kinds), &
    new_unittest("dyed channel and supercritical flows with their default parameters", test_flow_defaults), &
    new_unittest("dyed boundaries mark one segment with each tracer", test_dyed_obcs), &
    new_unittest("the boundary update calls the user configurations that are switched on", test_update_OBC_data), &
    new_unittest("the boundary update sets the data given by value unless the bug is kept", test_update_values), &
    new_unittest("DOME inflow transport is the documented one and the dense dyed layers enter", test_DOME), &
    new_unittest("DOME inflow with other thickness, Richardson number, Coriolis parameter, density and cells", &
                 test_DOME_params), &
    new_unittest("DOME leaves the data of a two segment setup unset", test_DOME_two_segments) ]
end subroutine collect_tests

!> Collect the tests that run on a grid with axes in meters, which are those of the configurations that scale their
!! lengths from km or from the units of the axes.
subroutine collect_tests_meters(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  ax_per_km = 1000.0
  tests = [ &
    new_unittest("Kelvin wave amplitude decays offshore with the deformation radius", test_Kelvin_barotropic), &
    new_unittest("Kelvin wave on a rotated coast with nudged and tangential boundary data", test_Kelvin_rotated), &
    new_unittest("Kelvin wave on cells of uneven depth, width and Coriolis parameter", test_Kelvin_uneven), &
    new_unittest("Kelvin wave with the default period, amplitudes, coast and nudging", test_Kelvin_defaults), &
    new_unittest("shelf wave is a travelling wave of the boundary velocity", test_shelfwave), &
    new_unittest("shelf wave of the second cross-shore mode with axes that start away from 0", &
                 test_shelfwave_origin_mode), &
    new_unittest("shelf wave with the default amplitude and lengths", test_shelfwave_defaults), &
    new_unittest("DOME inflow transport is the documented one and the dense dyed layers enter", test_DOME), &
    new_unittest("DOME inflow with other thickness, Richardson number, Coriolis parameter, density and cells", &
                 test_DOME_params) ]
end subroutine collect_tests_meters

!> Collect the test of the thicknesses of the baroclinic Kelvin wave, which fails because their vertical structure is
!! not the one of the velocity, so that they do not add up to the interior column, and because they are in the units
!! of depth instead of thickness (#377).
subroutine collect_Kelvin_h_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  ax_per_km = 1.0
  tests = [ new_unittest("the thicknesses of the baroclinic Kelvin wave add up to the interior column", &
                         test_Kelvin_thickness) ]
end subroutine collect_Kelvin_h_tests

!> Collect the test of the Kelvin wave on axes that do not start at 0, which fails because the wave does not measure
!! the distance from the coast from the origin of the axes, as the topography does (#378).
subroutine collect_Kelvin_origin_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  ax_per_km = 1.0
  tests = [ new_unittest("the Kelvin wave is measured from the origin of the axes", test_Kelvin_origin) ]
end subroutine collect_Kelvin_origin_tests

!> Collect the test of the supercritical inflow on a grid with two quarter turns, which fails because the sign of the
!! flow is not reversed (#375).
subroutine collect_supercritical_turn_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  ax_per_km = 1.0
  tests = [ new_unittest("supercritical inflow is reversed by two quarter turns", test_supercritical_turned) ]
end subroutine collect_supercritical_turn_tests

!> Add to the parameters of segments the data that each segment needs, which are zero values: the normal velocity,
!! the SSH for Flather segments, and the tangential velocity for segments with tangential options.  The routines of
!! the configurations then set the values that are checked.
function with_data(p) result(q)
  character(len=*), intent(in) :: p(:) !< The parameters of the case
  character(len=120), allocatable :: q(:) !< The parameters with the segment data
  character(len=60) :: d ! The data of a segment
  integer :: n, m
  logical :: zonal ! True if the segment is on a line of constant i

  q = [character(len=120) :: 'OBC_TEMP_SALT_NEEDED_BUG = True', p]
  do n=1,size(p)
    if ((p(n)(1:12) == 'OBC_SEGMENT_') .and. (index(p(n), '_DATA') == 0) .and. (index(p(n), 'NUDGING') == 0)) then
      m = index(p(n), '"')
      zonal = (p(n)(m+1:m+2) == 'I=')
      d = merge('U=value:0.0', 'V=value:0.0', zonal)
      if (index(p(n), 'FLATHER') > 0) d = trim(d)//',SSH=value:0.0'
      if (index(p(n), '_TAN') > 0) d = trim(d)//merge(',V=value:0.0', ',U=value:0.0', zonal)
      q = [character(len=120) :: q, 'OBC_SEGMENT_'//p(n)(13:15)//'_DATA = "'//trim(d)//'"']
    endif
  enddo
end function with_data

!> A real number written as it is written in a parameter file
function rstr(x) result(s)
  real, intent(in) :: x !< The number [arbitrary]
  character(len=:), allocatable :: s !< The number as a string
  character(len=32) :: buf ! The number as a string, with blanks

  write(buf, '(ES24.16)') x
  s = trim(adjustl(buf))
end function rstr

!> The gravitational acceleration of the grid [m s-2].
real function g_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The test fixture

  g_mks = fx%GV%g_Earth * (fx%US%L_to_m**2 * fx%US%m_to_Z * fx%US%s_to_T**2)
end function g_mks

!> Make the layer thicknesses, the widths of the faces and the Coriolis parameter differ from cell to cell, so that
!! a value that is taken from the wrong cell, face or corner is noticed.  The thickness of layer k in the cell with
!! the global indices i and j becomes 150 + 11 i + 5 j + 3 k m, the width dyCu of the u faces of row j becomes
!! 90 + j km, the width dxCv of the v faces of column i becomes 70 + 2 i km and the Coriolis parameter at the corner
!! with the global indices I and J becomes 1e-4 (1 + 0.05 I + 0.03 J) s-1.  The shared grid is copied first, and
!! the test gives it back with restore_shared_grid once it is done.
subroutine set_uneven_cells(fx, st, copy)
  type(test_fixture_type), intent(inout) :: fx   !< The test fixture
  type(obc_state),         intent(inout) :: st   !< The state of the test, with the layer thicknesses
  type(shared_grid_copy),  intent(inout) :: copy !< The copy of the shared grid
  real :: f ! The Coriolis parameter [T-1 ~> s-1]
  integer :: i, j, k, io, jo

  call save_shared_grid(fx, copy)
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%h(i,j,k) = (150.0 + 11.0*(i-io) + 5.0*(j-jo) + 3.0*k) * fx%GV%m_to_H
  enddo ; enddo ; enddo
  do j=fx%G%jsd,fx%G%jed ; do I=fx%G%IsdB,fx%G%IedB
    fx%G%dyCu(I,j) = (90.0 + (j-jo)) * 1.0e3 * fx%US%m_to_L
  enddo ; enddo
  do J=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    fx%G%dxCv(i,J) = (70.0 + 2.0*(i-io)) * 1.0e3 * fx%US%m_to_L
  enddo ; enddo
  do J=fx%G%JsdB,fx%G%JedB ; do I=fx%G%IsdB,fx%G%IedB
    f = 1.0e-4 * (1.0 + 0.05*(I-io) + 0.03*(J-jo)) * fx%US%T_to_s
    fx%G%CoriolisBu(I,J) = f ; fx%G%Coriolis2Bu(I,J) = f**2
  enddo ; enddo
end subroutine set_uneven_cells

!> The thickness of layer k of the cell with the global indices i and j [m]
real function hm(fx, st, i, j, k)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  type(obc_state),         intent(in) :: st !< The state of the test, with the layer thicknesses
  integer,                 intent(in) :: i  !< The global i index of the cell
  integer,                 intent(in) :: j  !< The global j index of the cell
  integer,                 intent(in) :: k  !< The layer

  hm = st%h(i+fx%G%isc-1, j+fx%G%jsc-1, k) * fx%GV%H_to_m
end function hm

!> The total thickness of the cell with the global indices i and j [m]
real function colm(fx, st, i, j)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  type(obc_state),         intent(in) :: st !< The state of the test, with the layer thicknesses
  integer,                 intent(in) :: i  !< The global i index of the cell
  integer,                 intent(in) :: j  !< The global j index of the cell
  integer :: k

  colm = 0.0
  do k=1,fx%GV%ke ; colm = colm + hm(fx, st, i, j, k) ; enddo
end function colm

!> The Coriolis parameter at the corner with the global indices I and J [s-1]
real function fcor(fx, I, J)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  integer,                 intent(in) :: I  !< The global I index of the corner
  integer,                 intent(in) :: J  !< The global J index of the corner

  fcor = fx%G%CoriolisBu(I+fx%G%isc-1, J+fx%G%jsc-1) * fx%US%s_to_T
end function fcor

!> The width of the u face with the global indices I and j [m]
real function dyu(fx, I, j)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  integer,                 intent(in) :: I  !< The global I index of the face
  integer,                 intent(in) :: j  !< The global j index of the face

  dyu = fx%G%dyCu(I+fx%G%isc-1, j+fx%G%jsc-1) * fx%US%L_to_m
end function dyu

!> The width of the v face with the global indices i and J [m]
real function dxv(fx, i, J)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  integer,                 intent(in) :: i  !< The global i index of the face
  integer,                 intent(in) :: J  !< The global J index of the face

  dxv = fx%G%dxCv(i+fx%G%isc-1, J+fx%G%jsc-1) * fx%US%L_to_m
end function dxv

!> The Kelvin wave on a flat coast along the western boundary of the domain, with the Coriolis parameter f of the
!! grid and the depth H of 1000 m, so that the speed of the wave is c = sqrt(g H) and the SSH at distance y from the
!! coast is A exp(-f y / c) cos(w t), with the amplitude A of 0.8 m and the period T of 40 000 s.  The normal velocity
!! is c/H times the SSH of the quarter period before, A exp(-f y / c) sin(w t) c / H.  The values on the western
!! boundary are checked at the times 0 and T/4 on each row of faces, which are at y = 50, 150, ... km, that the
!! ratio of the SSH at neighboring rows is exp(-f dy / c) with the row spacing dy, and that the normal velocity
!! and transport of the specified boundary follow.  The eastern boundary is an outflow, which does not change.
subroutine test_Kelvin_barotropic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC
  type(Kelvin_OBC_CS), pointer :: kcs => NULL() ! The Kelvin wave control structure
  type(time_type) :: Time
  real :: c, f, amp, y, ssh, vel, flux_mks ! The wave speed [m s-1], Coriolis parameter [s-1], amplitude [m],
        ! distance from the coast [m], SSH [m], velocity [m s-1] and the transport conversion [m3 s-1 H-1 L-2 T ~> 1]
  real :: ssh_prev ! The SSH of the row below [m]
  integer :: j, k, io, jo, step
  logical :: ok

  call setup_obc_state(fx, st, "user_Kelvin", with_data([character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 3', &
      'OBC_SEGMENT_001 = "I=0,J=N:0,SIMPLE"', 'OBC_SEGMENT_002 = "I=N,J=0:N,SIMPLE"', &
      'OBC_SEGMENT_003 = "J=2,I=0:N,SIMPLE"', 'KELVIN_WAVE_SSH_AMP = 0.8', 'KELVIN_WAVE_PERIOD = 40000.0']))
  OBC => st%cs%OBC
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  amp = 0.8
  f = 1.0e-4
  flux_mks = fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T
  c = sqrt(g_mks(fx) * 1000.0)
  ok = register_Kelvin_OBC(fx%PF, kcs, fx%US)
  call check(error, ok, .true., more="the Kelvin wave is registered")
  call check_real(error, fx%G%CoriolisBu(io,3+jo)*fx%US%s_to_T, f, rel=.true., thr=1.0e-14, &
                  more="the Coriolis parameter of the grid is the one that the expected values use")
  OBC%segment(2)%normal_vel_bt(:,:) = unset * fx%US%m_s_to_L_T
  OBC%segment(2)%SSH(:,:) = unset * fx%US%m_to_Z
  do step=0,1
    Time = set_time(10000*step)
    call Kelvin_set_OBC_data(OBC, kcs, fx%G, fx%GV, fx%US, st%h, Time)
    ssh_prev = 0.0
    do j=1,6
      y = (j - 0.5) * 1.0e5
      ssh = amp * exp(-f*y/c) * merge(1.0, 0.0, step == 0)
      vel = amp * exp(-f*y/c) * merge(0.0, c/1000.0, step == 0)
      call check_real(error, OBC%segment(1)%SSH(io,j+jo)*fx%US%Z_to_m, ssh, thr=1.0e-12, &
                      more="SSH of the Kelvin wave on the west boundary")
      call check_real(error, OBC%segment(1)%normal_vel_bt(io,j+jo)*fx%US%L_T_to_m_s, vel, thr=1.0e-12, &
                      more="barotropic velocity of the Kelvin wave on the west boundary")
      call check_real_array(error, OBC%segment(1)%normal_vel(io,j+jo,:)*fx%US%L_T_to_m_s, [(vel, k=1,5)], &
                            thr=1.0e-12, more="velocity of the specified Kelvin wave on the west boundary")
      call check_real_array(error, OBC%segment(1)%normal_trans(io,j+jo,:)*flux_mks, [(vel*200.0*1.0e5, k=1,5)], &
                            thr=1.0e-6, more="transport of the specified Kelvin wave is u h dy")
      if ((step == 0) .and. (j > 1)) &
        call check_real(error, OBC%segment(1)%SSH(io,j+jo)/OBC%segment(1)%SSH(io,j-1+jo), exp(-f*1.0e5/c), &
                        rel=.true., thr=1.0e-12, more="the SSH decays between rows by exp(-f dy / c)")
    enddo
  enddo
  call check_real(error, OBC%segment(2)%normal_vel_bt(8+io,3+jo)*fx%US%L_T_to_m_s, unset, thr=1.0e-12, &
                  more="the outflow boundary on the east is not set")
  call check_real(error, OBC%segment(2)%SSH(8+io,3+jo)*fx%US%Z_to_m, unset, thr=1.0e-12, &
                  more="the SSH of the outflow boundary on the east is not set")
  call register_again_and_end(error, fx, kcs)
  call end_obc_state(fx, st)
end subroutine test_Kelvin_barotropic

!> Registering the Kelvin wave with an associated control structure leaves it as it was, and the control structure is
!! deallocated when the module is ended.  The result of the second registration is not checked, as the function
!! returns without setting it (#380).
subroutine register_again_and_end(error, fx, kcs)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  type(Kelvin_OBC_CS), pointer :: kcs !< The Kelvin wave control structure

  logical :: ok
  type(Kelvin_OBC_CS), pointer :: kcs2 => NULL() ! The control structure after the second registration

  kcs2 => kcs
  ok = register_Kelvin_OBC(fx%PF, kcs, fx%US)
  call check(error, associated(kcs, kcs2), .true., more="registering twice keeps the control structure")
  call Kelvin_OBC_end(kcs)
  call check(error, associated(kcs), .false., more="the Kelvin wave control structure is deallocated")
end subroutine register_again_and_end

!> On a coast that is rotated by an angle a = 20 degrees from the zonal line beyond a distance of 200 km, with the
!! topography of the Kelvin wave configuration, the coordinates of the wave are x' = (x - 200 km) cos(a) + y sin(a) and
!! y' = -(x - 200 km) sin(a) + y cos(a), the normal velocity is sin(w t) c cos(a) / H times the SSH A exp(-f y'/c) on
!! the western boundary and sin(w t) c sin(a) / H times it on the southern one, and the tangential velocity on the
!! southern boundary has the same size with the SSH amplitude at the corners of the cells.  The western
!! boundary here is nudged, and its nudged velocity is set instead of the velocity, with the timescale of the
!! parameter that replaces the one of the segment.  The values are those at T/4 of the period of 40 000 s.
subroutine test_Kelvin_rotated(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC
  type(Kelvin_OBC_CS), pointer :: kcs => NULL() ! The Kelvin wave control structure
  real :: c, f, amp, x, y, a, val ! The wave speed [m s-1], the Coriolis parameter [s-1], the amplitude [m], the rotated
        ! coordinates [m], the angle [radians] and the SSH amplitude [m]
  integer :: j, i, k, io, jo
  logical :: ok

  call setup_obc_state(fx, st, "user_Kelvin_rot", with_data([character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 2', &
      'OBC_SEGMENT_001 = "I=0,J=N:0,ORLANSKI,NUDGED"', 'OBC_SEGMENT_001_VELOCITY_NUDGING_TIMESCALES = 1.0, 2.0', &
      'OBC_SEGMENT_002 = "J=2,I=0:N,SIMPLE,SIMPLE_TAN"', 'TOPO_CONFIG = "Kelvin"', 'ROTATED_COAST_ANGLE = 20.0', &
      'ROTATED_COAST_OFFSET_1 = 200.0', 'KELVIN_WAVE_SSH_AMP = 0.8', 'KELVIN_WAVE_PERIOD = 40000.0', &
      'KELVIN_WAVE_VEL_NUDGING_TIMESCALE = 5000.0']))
  OBC => st%cs%OBC
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  amp = 0.8 ; f = 1.0e-4 ; a = 20.0 * pi / 180.0
  c = sqrt(g_mks(fx) * 1000.0)
  ok = register_Kelvin_OBC(fx%PF, kcs, fx%US)
  call Kelvin_set_OBC_data(OBC, kcs, fx%G, fx%GV, fx%US, st%h, set_time(10000))
  call check_real(error, OBC%segment(1)%Velocity_nudging_timescale_in*fx%US%T_to_s, 5000.0, thr=1.0e-9, &
                  more="the nudging timescale of the inflow is set by the parameter")
  do j=1,6
    y = (j - 0.5) * 1.0e5
    x = (0.0 - 200.0e3) * cos(a) + y * sin(a)
    val = -(0.0 - 200.0e3) * sin(a) + y * cos(a)
    call check_real_array(error, OBC%segment(1)%nudged_normal_vel(io,j+jo,:)*fx%US%L_T_to_m_s, &
                          [(amp*exp(-f*val/c)*c*cos(a)/1000.0, k=1,5)], thr=1.0e-12, &
                          more="nudged velocity of the Kelvin wave on the rotated coast")
    call check_real(error, OBC%segment(1)%normal_vel_bt(io,j+jo)*fx%US%L_T_to_m_s, amp*exp(-f*val/c)*c*cos(a)/1000.0, &
                    thr=1.0e-12, more="barotropic velocity of the nudged Kelvin wave on the rotated coast")
  enddo
  do i=1,8
    x = (i - 0.5) * 1.0e5
    y = 2.0e5
    val = -(x - 200.0e3) * sin(a) + y * cos(a)
    call check_real_array(error, OBC%segment(2)%normal_vel(i+io,2+jo,:)*fx%US%L_T_to_m_s, &
                          [(amp*exp(-f*val/c)*c*sin(a)/1000.0, k=1,5)], thr=1.0e-12, &
                          more="velocity across the southern boundary of the rotated coast")
  enddo
  do i=1,7
    x = i * 1.0e5
    y = 2.0e5
    val = -(x - 200.0e3) * sin(a) + y * cos(a)
    call check_real_array(error, OBC%segment(2)%tangential_vel(i+io,2+jo,:)*fx%US%L_T_to_m_s, &
                          [(amp*exp(-f*val/c)*c*sin(a)/1000.0, k=1,5)], thr=1.0e-12, &
                          more="tangential velocity on the southern boundary of the rotated coast")
  enddo
  call Kelvin_OBC_end(kcs)
  call end_obc_state(fx, st)
end subroutine test_Kelvin_rotated

!> The first baroclinic mode has the velocity A exp(-lambda y) cos(pi (k - 1/2) / nz) cos(w t) in layer k, with the
!! amplitude A = 0.5 m s-1, the decay rate lambda = pi F_0 / (H_0 N_0) of the mode, the buoyancy frequency
!! N_0 = sqrt(drho g / (rho_0 H_0)) with the density range of 2 kg m-3, the mean density of 1035 kg m-3 and the depth
!! H_0 of 1000 m, and the frequency w = 4 H_0 N_0 / (mode L), with L the 800 km length of the domain.  The barotropic
!! velocity and the SSH are zero.
subroutine test_Kelvin_baroclinic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC
  type(Kelvin_OBC_CS), pointer :: kcs => NULL() ! The Kelvin wave control structure
  real :: N0, lambda, omega, y, t ! The buoyancy frequency [s-1], decay rate [m-1], frequency [s-1], distance [m]
        ! and time [s]
  integer :: j, k, io, jo
  logical :: ok

  call setup_obc_state(fx, st, "user_Kelvin_bc", with_data([character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 1', &
      'OBC_SEGMENT_001 = "I=0,J=N:0,SIMPLE"', 'KELVIN_WAVE_MODE = 1', 'KELVIN_WAVE_INFLOW_AMP = 0.5', &
      'F_0 = 1.0e-4', 'DENSITY_RANGE = 2.0', 'RHO_0 = 1035.0']))
  OBC => st%cs%OBC
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  N0 = sqrt((2.0/1035.0) * g_mks(fx) / 1000.0)
  lambda = pi * 1.0e-4 / (1000.0 * N0)
  omega = 4.0 * 1000.0 * N0 / 8.0e5
  t = 1000.0
  ok = register_Kelvin_OBC(fx%PF, kcs, fx%US)
  OBC%segment(1)%SSH(:,:) = unset * fx%US%m_to_Z
  OBC%segment(1)%normal_vel_bt(:,:) = unset * fx%US%m_s_to_L_T
  call Kelvin_set_OBC_data(OBC, kcs, fx%G, fx%GV, fx%US, st%h, set_time(1000))
  do j=1,6
    y = (j - 0.5) * 1.0e5
    call check_real_array(error, OBC%segment(1)%normal_vel(io,j+jo,:)*fx%US%L_T_to_m_s, &
                          [(0.5*exp(-lambda*y)*cos(pi*(k-0.5)/5.0)*cos(omega*t), k=1,5)], thr=1.0e-12, &
                          more="baroclinic velocity of the first mode")
  enddo
  call check_real(error, OBC%segment(1)%SSH(io,3+jo)*fx%US%Z_to_m, 0.0, thr=0.0, more="no SSH of the baroclinic mode")
  call check_real(error, OBC%segment(1)%normal_vel_bt(io,3+jo)*fx%US%L_T_to_m_s, 0.0, thr=0.0, &
                  more="no barotropic velocity of the baroclinic mode")
  call Kelvin_OBC_end(kcs)
  call end_obc_state(fx, st)
end subroutine test_Kelvin_baroclinic

!> With two quarter turns of the grid, which is set for the horizontal indices of the grid, the wave enters on the
!! eastern boundary, which is the western one of the grid before the turns, with the opposite sign of the normal
!! velocity.  The wave depends on the coordinates of the boundary, which are at x = 800 km for the eastern one, and
!! the sign change of the normal velocity gives -A exp(-f y / c) sin(w t) c / H at T/4 on each row.
subroutine test_Kelvin_turned(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC
  type(Kelvin_OBC_CS), pointer :: kcs => NULL() ! The Kelvin wave control structure
  real :: c, y ! The wave speed [m s-1] and the distance from the coast [m]
  integer :: j, io, jo
  logical :: ok

  call setup_obc_state(fx, st, "user_Kelvin_turn", with_data([character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 1', &
      'OBC_SEGMENT_001 = "I=N,J=0:N,SIMPLE"', 'KELVIN_WAVE_SSH_AMP = 0.8', 'KELVIN_WAVE_PERIOD = 40000.0']))
  OBC => st%cs%OBC
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  c = sqrt(g_mks(fx) * 1000.0)
  ok = register_Kelvin_OBC(fx%PF, kcs, fx%US)
  fx%G%HI%turns = 2
  call Kelvin_set_OBC_data(OBC, kcs, fx%G, fx%GV, fx%US, st%h, set_time(10000))
  fx%G%HI%turns = 0
  do j=1,6
    y = (j - 0.5) * 1.0e5
    call check_real(error, OBC%segment(1)%normal_vel_bt(8+io,j+jo)*fx%US%L_T_to_m_s, &
                    -0.8*exp(-1.0e-4*y/c)*c/1000.0, thr=1.0e-12, more="velocity of the Kelvin wave turned twice")
  enddo
  call Kelvin_OBC_end(kcs)
  call end_obc_state(fx, st)
end subroutine test_Kelvin_turned

!> Run the Kelvin wave on one segment of the 8 x 6 grid that is declared to be turned by a number of quarter turns, so
!! that the wave enters through a boundary that points in a different direction from the one of the unturned grid, and
!! check the values against the formulas of the documentation.  The coast is rotated by 20 degrees from the zonal line
!! beyond 200 km, so that the wave coordinate is y' = -(x - 200 km) sin(a) + y cos(a).  For the barotropic wave
!! (mode 0) at time t with the period of 40 000 s, the SSH is A exp(-f y'/c) cos(w t) and the normal velocity is
!! s A exp(-f y'/c) sin(w t) c T / D, with T = cos(a) if the segment is the western one of the unturned grid and
!! T = sin(a) if it is the southern one, and s the sign of the turns.  D is the depth of the cell inside the boundary,
!! c = sqrt(g D) and f is the mean of the Coriolis parameter at the two ends of the face.  The transport of each layer
!! of a specified segment is the velocity times the thickness of the layer in the cell inside and the width of the
!! face.  The tangential velocity of the segments with SIMPLE_TAN has the same form with sin(a), the sign of the
!! transverse turns, the Coriolis parameter of the corner and the mean depth of the two cells inside the corner.  For
!! the baroclinic mode m, the velocity in layer k is s A exp(-lambda y') cos(pi m (k - 1/2)/5) times cos(w t) for a
!! western segment of the unturned grid, with lambda = pi m F_0 / (H_0 N_0) and w = 4 H_0 N_0 / (m L).  For a southern
!! segment of the unturned grid, the source uses cos(a) in place of cos(w t), which may not be intended
!! (#379), so only the structure is checked there: the velocities of all faces and layers are the
!! formula times one factor that is between 0 and 1.  The segment is on the line with index [line] across the grid.
!! With uneven, the layers, faces and Coriolis parameter differ from cell to cell (set_uneven_cells).
subroutine run_kelvin_turned(error, tag, seg, turns, mode, nudged, zonal, line, unrot_s, nsign, tsign, tan_vel, &
                             check_trans, reservoir, uneven)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: tag !< The name of the case
  character(len=*), intent(in) :: seg !< The specification of the segment
  integer, intent(in) :: turns !< The number of quarter turns of the grid
  integer, intent(in) :: mode !< The mode of the wave, 0 for the barotropic wave
  logical, intent(in) :: nudged !< True if the segment is nudged
  logical, intent(in) :: zonal !< True if the segment is on a line of constant i
  integer, intent(in) :: line !< The index of the line of the segment
  logical, intent(in) :: unrot_s !< True if the segment is a southern one of the unturned grid
  real, intent(in) :: nsign !< The sign of the normal velocity [nondim]
  real, intent(in) :: tsign !< The sign of the tangential velocity [nondim]
  logical, intent(in) :: tan_vel !< True if the segment has tangential velocities to check
  logical, intent(in) :: check_trans !< True if the transport is checked
  logical, optional, intent(in) :: reservoir !< If present and true, the segment has a thickness reservoir
  logical, optional, intent(in) :: uneven !< If present and true, the cells are made uneven
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC
  type(Kelvin_OBC_CS), pointer :: kcs => NULL() ! The Kelvin wave control structure
  type(shared_grid_copy) :: gc ! The copy of the shared grid
  real :: c, f, a, amp, t, omega, N0, lambda ! The wave speed [m s-1], Coriolis parameter [s-1], coast angle
        ! [radians], amplitude [m or m s-1], time [s], frequency [s-1], buoyancy frequency [s-1] and the decay [m-1]
  real :: x, y, yr, tf, ssh, vel, flux_mks ! The position [m], the wave coordinate [m], the direction factor [nondim],
        ! the SSH [m], the velocity [m s-1] and the transport conversion [m3 s-1 H-1 L-2 T ~> 1]
  real :: D, dl ! The depth of the cell inside the face or corner [m] and the width of the face [m]
  real :: fac, fac1 ! The factor of the baroclinic velocity on the face and on the first face [nondim]
  real :: vk(5) ! The velocities of the layers on the face [m s-1]
  real :: ref(5) ! The expected velocities of the layers on the face [m s-1]
  real :: tk(5) ! The expected transports of the layers on the face [m3 s-1]
  character(len=100), allocatable :: p(:) ! The parameters of the case
  integer :: n, k, nf, io, jo, ia, ja, ic, jc, dir
  logical :: ok, inner

  p = [character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 1', 'OBC_SEGMENT_001 = "'//seg//'"', &
      'TOPO_CONFIG = "Kelvin"', 'ROTATED_COAST_ANGLE = 20.0', 'ROTATED_COAST_OFFSET_1 = 200.0', &
      'KELVIN_WAVE_SSH_AMP = 0.8', 'KELVIN_WAVE_PERIOD = 40000.0', &
      'KELVIN_WAVE_MODE = '//to_string(mode), 'KELVIN_WAVE_INFLOW_AMP = 0.5', &
      'F_0 = 1.0e-4', 'DENSITY_RANGE = 2.0', 'RHO_0 = 1035.0', 'KELVIN_WAVE_VEL_NUDGING_TIMESCALE = -1.0']
  if (nudged) p = [character(len=100) :: p, 'OBC_SEGMENT_001_VELOCITY_NUDGING_TIMESCALES = 1.0, 2.0']
  if (present(reservoir)) then ; if (reservoir) &
    p = [character(len=100) :: p, 'OBC_THICKNESS_RESERVOIR_LENGTH_SCALE_OUT = 1000.0', &
                                  'OBC_THICKNESS_RESERVOIR_LENGTH_SCALE_IN = 3000.0']
  endif
  call setup_obc_state(fx, st, tag, with_data(p))
  OBC => st%cs%OBC
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  amp = 0.8 ; a = 20.0 * pi / 180.0
  flux_mks = fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T
  ok = register_Kelvin_OBC(fx%PF, kcs, fx%US)
  ! segment_thickness_reservoir_init compares the name of each segment field with the name of the thickness
  ! reservoir, which is never set (#381), but the comparison changes nothing here.
  if (present(reservoir)) then ; if (reservoir) &
    call segment_thickness_reservoir_init(fx%GV, fx%US, OBC, fx%PF)
  endif
  if (present(uneven)) then ; if (uneven) call set_uneven_cells(fx, st, gc) ; endif
  if (mode == 0) then
    t = 5000.0 ; omega = 2.0 * pi / 40000.0
  else
    amp = 0.5 ; t = 1000.0
    N0 = sqrt((2.0/1035.0) * g_mks(fx) / 1000.0)
    lambda = pi * real(mode) * 1.0e-4 / (1000.0 * N0)
    omega = 4.0 * 1000.0 * N0 / (real(mode) * 8.0e5)
  endif
  fx%G%HI%turns = turns
  call Kelvin_set_OBC_data(OBC, kcs, fx%G, fx%GV, fx%US, st%h, set_time(nint(t)))
  fx%G%HI%turns = 0
  dir = OBC%segment(1)%direction
  ! True if the cells inside the boundary have the index of the line plus one
  inner = ((dir == OBC_DIRECTION_W) .or. (dir == OBC_DIRECTION_S))
  tf = merge(sin(a), cos(a), unrot_s)
  nf = merge(6, 8, zonal)
  fac1 = 0.0
  do n=1,nf
    if (zonal) then
      x = 1.0e5 * line ; y = (n - 0.5) * 1.0e5 ; ia = line + io ; ja = n + jo
      ic = merge(line+1, line, inner) ; jc = n
      f = 0.5 * (fcor(fx, line, n) + fcor(fx, line, n-1)) ; dl = dyu(fx, line, n)
    else
      x = (n - 0.5) * 1.0e5 ; y = 1.0e5 * line ; ia = n + io ; ja = line + jo
      ic = n ; jc = merge(line+1, line, inner)
      f = 0.5 * (fcor(fx, n, line) + fcor(fx, n-1, line)) ; dl = dxv(fx, n, line)
    endif
    D = colm(fx, st, ic, jc) ; c = sqrt(g_mks(fx) * D)
    yr = -(x - 200.0e3) * sin(a) + y * cos(a)
    if (mode == 0) then
      ssh = amp * exp(-f*yr/c) * cos(omega*t)
      vel = nsign * amp * exp(-f*yr/c) * sin(omega*t) * c * tf / D
      call check_real(error, OBC%segment(1)%SSH(ia,ja)*fx%US%Z_to_m, ssh, thr=1.0e-12, &
                      more=tag//": SSH of the wave on the turned segment")
      call check_real(error, OBC%segment(1)%normal_vel_bt(ia,ja)*fx%US%L_T_to_m_s, vel, thr=1.0e-12, &
                      more=tag//": barotropic velocity of the wave on the turned segment")
      if (nudged) then
        call check_real_array(error, OBC%segment(1)%nudged_normal_vel(ia,ja,:)*fx%US%L_T_to_m_s, [(vel, k=1,5)], &
                              thr=1.0e-12, more=tag//": nudged velocity of the wave on the turned segment")
      else
        call check_real_array(error, OBC%segment(1)%normal_vel(ia,ja,:)*fx%US%L_T_to_m_s, [(vel, k=1,5)], &
                              thr=1.0e-12, more=tag//": velocity of the wave on the turned segment")
      endif
    else
      call check_real(error, OBC%segment(1)%SSH(ia,ja)*fx%US%Z_to_m, 0.0, thr=0.0, &
                      more=tag//": no SSH of the baroclinic wave on the turned segment")
      call check_real(error, OBC%segment(1)%normal_vel_bt(ia,ja)*fx%US%L_T_to_m_s, 0.0, thr=0.0, &
                      more=tag//": no barotropic velocity of the baroclinic wave on the turned segment")
      if (present(reservoir)) then ; if (reservoir) then
        ! The thicknesses that the wave sets in the reservoir are not checked here, as their vertical structure and
        ! units are wrong (#377); collect_Kelvin_h_tests checks the intended ones.
        call check(error, associated(OBC%segment(1)%h_Reg), .true., more=tag//": the segment has a thickness")
      endif ; endif
      if (nudged) then
        vk(:) = OBC%segment(1)%nudged_normal_vel(ia,ja,1:5)*fx%US%L_T_to_m_s
      else
        vk(:) = OBC%segment(1)%normal_vel(ia,ja,1:5)*fx%US%L_T_to_m_s
      endif
      if (unrot_s) then
        ! Only the structure is checked, with the factor of the first face (#379).
        fac = vk(1) / (nsign*amp*exp(-lambda*yr)*cos(pi*mode*0.5/5.0))
        if (n == 1) then
          fac1 = fac
          call check(error, (fac > 0.0) .and. (fac <= 1.0), .true., &
                     more=tag//": the factor of the baroclinic velocity on a southern boundary is between 0 and 1")
        endif
      else
        fac1 = cos(omega*t)
      endif
      ! The tolerance is relative, because the velocity far from the coast can be large.
      ref = [(nsign*amp*exp(-lambda*yr)*cos(pi*mode*(k-0.5)/5.0)*fac1, k=1,5)]
      call check_real_array(error, vk, ref, thr=1.0e-12*max(1.0, maxval(abs(ref))), &
                            more=tag//": baroclinic velocity on the turned segment")
    endif
    if (check_trans .and. .not.nudged) then
      ! The transports are as large as 1e17 m3 s-1 where the baroclinic wave grows away from the coast, so the
      ! tolerance is relative to the largest one of the face.
      tk(:) = [(OBC%segment(1)%normal_vel(ia,ja,k)*fx%US%L_T_to_m_s*hm(fx, st, ic, jc, k)*dl, k=1,5)]
      call check_real_array(error, OBC%segment(1)%normal_trans(ia,ja,1:5)*flux_mks, tk, &
                            thr=max(1.0e-6, 1.0e-13*maxval(abs(tk))), &
                            more=tag//": transport of the wave on the turned segment is u h dl")
    endif
  enddo
  if (tan_vel .and. (mode == 0)) then
    do n=1,merge(5, 7, zonal)
      if (zonal) then
        x = 1.0e5 * line ; y = n * 1.0e5 ; ia = line + io ; ja = n + jo
        ic = merge(line+1, line, inner)
        D = 0.5 * (colm(fx, st, ic, n+1) + colm(fx, st, ic, n)) ; f = fcor(fx, line, n)
      else
        x = n * 1.0e5 ; y = 1.0e5 * line ; ia = n + io ; ja = line + jo
        jc = merge(line+1, line, inner)
        D = 0.5 * (colm(fx, st, n+1, jc) + colm(fx, st, n, jc)) ; f = fcor(fx, n, line)
      endif
      c = sqrt(g_mks(fx) * D)
      yr = -(x - 200.0e3) * sin(a) + y * cos(a)
      call check_real_array(error, OBC%segment(1)%tangential_vel(ia,ja,:)*fx%US%L_T_to_m_s, &
                [(tsign*amp*exp(-f*yr/c)*sin(omega*t)*c*sin(a)/D, k=1,5)], thr=1.0e-12, &
                more=tag//": tangential velocity on the turned segment")
    enddo
  endif
  if (present(uneven)) then ; if (uneven) call restore_shared_grid(fx, gc) ; endif
  call Kelvin_OBC_end(kcs)
  call end_obc_state(fx, st)
end subroutine run_kelvin_turned

!> The wave enters through boundaries that are the western or southern ones of the unturned grid, as a segment on
!! each side of the grid with the grid turned by the number of quarter turns that makes it so, so that the sign
!! of the normal velocity and of the transverse velocity change as the turns require.  Each of the four directions of
!! the segment is the one of the unturned grid for some case, for the barotropic wave and for the baroclinic one,
!! with segments that are specified or nudged.
subroutine test_Kelvin_quarter(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  ! Barotropic waves.  The segment direction S with one turn is the western one of the unturned grid.
  call run_kelvin_turned(error, "kq_S1", "J=2,I=0:N,SIMPLE,SIMPLE_TAN", 1, 0, .false., .false., 2, .false., 1.0, -1.0, &
                         .true., .true.)
  call run_kelvin_turned(error, "kq_N3", "J=N,I=N:0,SIMPLE,SIMPLE_TAN", 3, 0, .false., .false., 6, .false., -1.0, &
                         1.0, .true., .true.)
  call run_kelvin_turned(error, "kq_W3", "I=0,J=N:0,SIMPLE,SIMPLE_TAN", 3, 0, .false., .true., 0, .true., 1.0, &
                         -1.0, .true., .true.)
  call run_kelvin_turned(error, "kq_E1", "I=N,J=0:N,SIMPLE,SIMPLE_TAN", 1, 0, .false., .true., 8, .true., -1.0, &
                         1.0, .true., .true.)
  call run_kelvin_turned(error, "kq_N2", "J=N,I=N:0,SIMPLE,SIMPLE_TAN", 2, 0, .false., .false., 6, .true., -1.0, &
                         -1.0, .true., .true.)
  call run_kelvin_turned(error, "kq_S1n", "J=2,I=0:N,ORLANSKI,NUDGED", 1, 0, .true., .false., 2, .false., 1.0, 1.0, &
                         .false., .false.)
  ! Baroclinic waves
  call run_kelvin_turned(error, "kq_S1m", "J=2,I=0:N,SIMPLE", 1, 1, .false., .false., 2, .false., 1.0, 1.0, &
                         .false., .true.)
  call run_kelvin_turned(error, "kq_N3m", "J=N,I=N:0,SIMPLE", 3, 1, .false., .false., 6, .false., -1.0, 1.0, &
                         .false., .true.)
  call run_kelvin_turned(error, "kq_S1mn", "J=2,I=0:N,ORLANSKI,NUDGED", 1, 1, .true., .false., 2, .false., 1.0, &
                         1.0, .false., .false.)
  call run_kelvin_turned(error, "kq_E1m", "I=N,J=0:N,SIMPLE", 1, 1, .false., .true., 8, .true., -1.0, 1.0, &
                         .false., .true.)
  call run_kelvin_turned(error, "kq_W3mn", "I=0,J=N:0,ORLANSKI,NUDGED", 3, 1, .true., .true., 0, .true., 1.0, 1.0, &
                         .false., .false.)
  call run_kelvin_turned(error, "kq_E2m", "I=N,J=0:N,SIMPLE", 2, 1, .false., .true., 8, .false., -1.0, 1.0, &
                         .false., .true.)
  call run_kelvin_turned(error, "kq_W3n", "I=0,J=N:0,ORLANSKI,NUDGED", 3, 0, .true., .true., 0, .true., 1.0, 1.0, &
                         .false., .false.)
  call run_kelvin_turned(error, "kq_S1r", "J=2,I=0:N,SIMPLE", 1, 1, .false., .false., 2, .false., 1.0, 1.0, &
                         .false., .false., .true.)
  call run_kelvin_turned(error, "kq_W3m", "I=0,J=N:0,SIMPLE", 3, 1, .false., .true., 0, .true., 1.0, 1.0, &
                         .false., .true.)
end subroutine test_Kelvin_quarter

!> The Kelvin wave of run_kelvin_turned on cells whose layers, widths and Coriolis parameter differ from cell to cell,
!! so that the depth and the layer thicknesses must be those of the cell inside the boundary, the width that of the
!! face, and the Coriolis parameter the mean of the two ends of the face (or the one of the corner for the tangential
!! velocity).  The segments face each of the four directions, for each of the two directions of the unturned grid
!! that the wave enters from.
subroutine test_Kelvin_uneven(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_kelvin_turned(error, "ku_W0", "I=0,J=N:0,SIMPLE,SIMPLE_TAN", 0, 0, .false., .true., 0, .false., 1.0, 1.0, &
                         .true., .true., uneven=.true.)
  call run_kelvin_turned(error, "ku_E2", "I=N,J=0:N,SIMPLE,SIMPLE_TAN", 2, 0, .false., .true., 8, .false., -1.0, &
                         -1.0, .true., .true., uneven=.true.)
  call run_kelvin_turned(error, "ku_S1", "J=2,I=0:N,SIMPLE,SIMPLE_TAN", 1, 0, .false., .false., 2, .false., 1.0, &
                         -1.0, .true., .true., uneven=.true.)
  call run_kelvin_turned(error, "ku_N3", "J=N,I=N:0,SIMPLE,SIMPLE_TAN", 3, 0, .false., .false., 6, .false., -1.0, &
                         1.0, .true., .true., uneven=.true.)
  call run_kelvin_turned(error, "ku_S0", "J=2,I=0:N,SIMPLE,SIMPLE_TAN", 0, 0, .false., .false., 2, .true., 1.0, 1.0, &
                         .true., .true., uneven=.true.)
  call run_kelvin_turned(error, "ku_N2", "J=N,I=N:0,SIMPLE,SIMPLE_TAN", 2, 0, .false., .false., 6, .true., -1.0, &
                         -1.0, .true., .true., uneven=.true.)
  call run_kelvin_turned(error, "ku_W3", "I=0,J=N:0,SIMPLE,SIMPLE_TAN", 3, 0, .false., .true., 0, .true., 1.0, &
                         -1.0, .true., .true., uneven=.true.)
  call run_kelvin_turned(error, "ku_E1", "I=N,J=0:N,SIMPLE,SIMPLE_TAN", 1, 0, .false., .true., 8, .true., -1.0, &
                         1.0, .true., .true., uneven=.true.)
  call run_kelvin_turned(error, "ku_S1n", "J=2,I=0:N,ORLANSKI,NUDGED", 1, 0, .true., .false., 2, .false., 1.0, 1.0, &
                         .false., .false., uneven=.true.)
  call run_kelvin_turned(error, "ku_S1m", "J=2,I=0:N,SIMPLE", 1, 1, .false., .false., 2, .false., 1.0, 1.0, &
                         .false., .true., uneven=.true.)
  call run_kelvin_turned(error, "ku_E1m", "I=N,J=0:N,SIMPLE", 1, 1, .false., .true., 8, .true., -1.0, 1.0, &
                         .false., .true., uneven=.true.)
end subroutine test_Kelvin_uneven

!> The second baroclinic mode has twice the decay rate, half the frequency and twice the vertical wavenumber of the
!! first one (see run_kelvin_turned), on a western boundary of the unturned grid, one that is turned three times and
!! one that is a southern one of the unturned grid.
subroutine test_Kelvin_mode2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_kelvin_turned(error, "k2_W0", "I=0,J=N:0,SIMPLE", 0, 2, .false., .true., 0, .false., 1.0, 1.0, &
                         .false., .true.)
  call run_kelvin_turned(error, "k2_N3", "J=N,I=N:0,SIMPLE", 3, 2, .false., .false., 6, .false., -1.0, 1.0, &
                         .false., .true.)
  call run_kelvin_turned(error, "k2_E1", "I=N,J=0:N,SIMPLE", 1, 2, .false., .true., 8, .true., -1.0, 1.0, &
                         .false., .true.)
  call run_kelvin_turned(error, "k2_W0n", "I=0,J=N:0,ORLANSKI,NUDGED", 0, 2, .true., .true., 0, .false., 1.0, 1.0, &
                         .false., .false.)
end subroutine test_Kelvin_mode2

!> With the Kelvin topography and no other parameter of the wave, the coast is rotated by 11.3 degrees beyond 100 km,
!! the period is that of the M2 tide, 12.42 h, the SSH amplitude is 1 m, and the nudging timescale of the segment
!! (1 day for the inflow) is kept.  The nudged velocity of the western boundary at t = 5000 s is
!! A exp(-f y'/c) sin(w t) c cos(a) / H and the SSH is A exp(-f y'/c) cos(w t).  For the first baroclinic mode with
!! no other parameter, the inflow amplitude is 1 m s-1, the density range 2 kg m-3 and the mean density 1035 kg m-3,
!! so that the velocity is that of test_Kelvin_baroclinic with twice its amplitude.
subroutine test_Kelvin_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC
  type(Kelvin_OBC_CS), pointer :: kcs => NULL() ! The Kelvin wave control structure
  real :: c, a, omega, t, y, yr, N0, lambda ! The wave speed [m s-1], the coast angle [radians], the frequency
        ! [s-1], the time [s], the distance [m], the wave coordinate [m], the buoyancy frequency [s-1] and decay [m-1]
  integer :: j, k, io, jo, pass
  logical :: ok

  do pass=1,2
    if (pass == 1) then
      call setup_obc_state(fx, st, "user_Kelvin_def", with_data([character(len=100) :: &
          'OBC_NUMBER_OF_SEGMENTS = 1', 'OBC_SEGMENT_001 = "I=0,J=N:0,ORLANSKI,NUDGED"', &
          'OBC_SEGMENT_001_VELOCITY_NUDGING_TIMESCALES = 1.0, 2.0', 'TOPO_CONFIG = "Kelvin"']))
    else
      call setup_obc_state(fx, st, "user_Kelvin_def_bc", with_data([character(len=100) :: &
          'OBC_NUMBER_OF_SEGMENTS = 1', 'OBC_SEGMENT_001 = "I=0,J=N:0,SIMPLE"', 'KELVIN_WAVE_MODE = 1']))
    endif
    OBC => st%cs%OBC
    io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
    ok = register_Kelvin_OBC(fx%PF, kcs, fx%US)
    t = 5000.0
    call Kelvin_set_OBC_data(OBC, kcs, fx%G, fx%GV, fx%US, st%h, set_time(nint(t)))
    if (pass == 1) then
      c = sqrt(g_mks(fx) * 1000.0) ; a = 11.3 * pi / 180.0 ; omega = 2.0 * pi / (12.42 * 3600.0)
      call check_real(error, OBC%segment(1)%Velocity_nudging_timescale_in*fx%US%T_to_s, 86400.0, thr=1.0e-9, &
                      more="the nudging timescale of the segment is kept by default")
      do j=1,6
        y = (j - 0.5) * 1.0e5
        yr = 100.0e3 * sin(a) + y * cos(a)
        call check_real(error, OBC%segment(1)%SSH(io,j+jo)*fx%US%Z_to_m, exp(-1.0e-4*yr/c)*cos(omega*t), &
                        thr=1.0e-12, more="SSH of the Kelvin wave with the default parameters")
        call check_real_array(error, OBC%segment(1)%nudged_normal_vel(io,j+jo,:)*fx%US%L_T_to_m_s, &
                              [(exp(-1.0e-4*yr/c)*sin(omega*t)*c*cos(a)/1000.0, k=1,5)], thr=1.0e-12, &
                              more="nudged velocity of the Kelvin wave with the default parameters")
      enddo
    else
      N0 = sqrt((2.0/1035.0) * g_mks(fx) / 1000.0)
      lambda = pi * 1.0e-4 / (1000.0 * N0)
      omega = 4.0 * 1000.0 * N0 / 8.0e5
      do j=1,6
        y = (j - 0.5) * 1.0e5
        call check_real_array(error, OBC%segment(1)%normal_vel(io,j+jo,:)*fx%US%L_T_to_m_s, &
                              [(exp(-lambda*y)*cos(pi*(k-0.5)/5.0)*cos(omega*t), k=1,5)], thr=1.0e-12, &
                              more="baroclinic velocity with the default parameters")
      enddo
    endif
    call Kelvin_OBC_end(kcs)
    call end_obc_state(fx, st)
  enddo
end subroutine test_Kelvin_defaults

!> The thicknesses that the baroclinic mode m of the Kelvin wave (m = 1 and 2) gives to the thickness reservoir of a
!! western boundary are those of the interior column, H_0 / nz in each layer, changed by the interface displacements
!! of the mode, (pi m A / (N_0 nz)) cos(pi m (k - 1/2) / nz) exp(-lambda y) cos(w t) in layer k, with the vertical
!! structure of the velocity (see test_Kelvin_baroclinic), so that they add up to the interior column of 1000 m, in
!! the units of thickness.  The source uses cos(pi m k / nz), so that the column of mode 1 is 2 m short in the first
!! row at t = 0 (72 m at the coast), and puts the values in units of depth in an array of thicknesses
!! (#377, see also #149 for the units of the reservoirs).
subroutine test_Kelvin_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC
  type(Kelvin_OBC_CS), pointer :: kcs => NULL() ! The Kelvin wave control structure
  real :: N0, lambda, y ! The buoyancy frequency [s-1], decay rate [m-1] and distance from the coast [m]
  integer :: j, k, io, jo, md
  logical :: ok

  do md=1,2
    call setup_obc_state(fx, st, "user_Kelvin_h"//to_string(md), with_data([character(len=100) :: &
        'OBC_NUMBER_OF_SEGMENTS = 1', 'OBC_SEGMENT_001 = "I=0,J=N:0,SIMPLE"', 'KELVIN_WAVE_MODE = '//to_string(md), &
        'KELVIN_WAVE_INFLOW_AMP = 0.5', 'F_0 = 1.0e-4', 'DENSITY_RANGE = 2.0', 'RHO_0 = 1035.0', &
        'OBC_THICKNESS_RESERVOIR_LENGTH_SCALE_OUT = 1000.0', 'OBC_THICKNESS_RESERVOIR_LENGTH_SCALE_IN = 3000.0']))
    OBC => st%cs%OBC
    io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
    N0 = sqrt((2.0/1035.0) * g_mks(fx) / 1000.0)
    lambda = pi * md * 1.0e-4 / (1000.0 * N0)
    ok = register_Kelvin_OBC(fx%PF, kcs, fx%US)
    if (.not.associated(OBC%segment(1)%h_Reg)) call segment_thickness_reservoir_init(fx%GV, fx%US, OBC, fx%PF)
    call Kelvin_set_OBC_data(OBC, kcs, fx%G, fx%GV, fx%US, st%h, set_time(0))
    do j=1,6
      y = (j - 0.5) * 1.0e5
      call check_real(error, sum(OBC%segment(1)%h_Reg%h(io,j+jo,:))*fx%GV%H_to_m, 1000.0, thr=1.0e-9, &
                      more="the thicknesses of the baroclinic Kelvin wave add up to the interior column, mode "//&
                      to_string(md))
      call check_real_array(error, OBC%segment(1)%h_Reg%h(io,j+jo,:)*fx%GV%H_to_m, &
                            [(200.0 + (pi*md*0.5/(N0*5.0))*cos(pi*md*(k-0.5)/5.0)*exp(-lambda*y), k=1,5)], &
                            thr=1.0e-9, more="the thicknesses of the baroclinic Kelvin wave have the structure of "//&
                            "the velocity, mode "//to_string(md))
    enddo
    call Kelvin_OBC_end(kcs)
    call end_obc_state(fx, st)
  enddo
end subroutine test_Kelvin_thickness

!> The topography of the Kelvin configuration measures the coast from the origin of the axes, WESTLON and SOUTHLAT,
!! so that the wave, which depends on the distance from the coast, is the same on axes that start at -300 km in x and
!! y as on axes that start at 0: on the rotated coast of test_Kelvin_rotated at t = 0 the SSH of the first row of the
!! western boundary is 0.8 exp(-f y'/c) = 0.712 m.  The source uses the coordinates as they are, which gives 0.853 m,
!! more than the amplitude at the coast (0.947 m with only the y axis shifted) (#378).
subroutine test_Kelvin_origin(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC
  type(Kelvin_OBC_CS), pointer :: kcs => NULL() ! The Kelvin wave control structure
  type(shared_grid_copy) :: gc ! The copy of the shared grid
  real :: c, a, y, yr, shift ! The wave speed [m s-1], the coast angle [radians], the distance [m], the wave coordinate
                             ! [m] and the shift of the axes [axis]
  integer :: j, io, jo
  logical :: ok

  call setup_obc_state(fx, st, "user_Kelvin_origin", with_data([character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 1', &
      'OBC_SEGMENT_001 = "I=0,J=N:0,SIMPLE"', 'TOPO_CONFIG = "Kelvin"', 'ROTATED_COAST_ANGLE = 20.0', &
      'ROTATED_COAST_OFFSET_1 = 200.0', 'KELVIN_WAVE_SSH_AMP = 0.8', 'KELVIN_WAVE_PERIOD = 40000.0']))
  OBC => st%cs%OBC
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  c = sqrt(g_mks(fx) * 1000.0) ; a = 20.0 * pi / 180.0
  ok = register_Kelvin_OBC(fx%PF, kcs, fx%US)
  call save_shared_grid(fx, gc)
  shift = -300.0 * ax_per_km
  fx%G%west_lon = fx%G%west_lon + shift ; fx%G%south_lat = fx%G%south_lat + shift
  fx%G%geoLonT(:,:) = fx%G%geoLonT(:,:) + shift ; fx%G%geoLatT(:,:) = fx%G%geoLatT(:,:) + shift
  fx%G%geoLonCu(:,:) = fx%G%geoLonCu(:,:) + shift ; fx%G%geoLatCu(:,:) = fx%G%geoLatCu(:,:) + shift
  fx%G%geoLonCv(:,:) = fx%G%geoLonCv(:,:) + shift ; fx%G%geoLatCv(:,:) = fx%G%geoLatCv(:,:) + shift
  fx%G%geoLonBu(:,:) = fx%G%geoLonBu(:,:) + shift ; fx%G%geoLatBu(:,:) = fx%G%geoLatBu(:,:) + shift
  call Kelvin_set_OBC_data(OBC, kcs, fx%G, fx%GV, fx%US, st%h, set_time(0))
  call restore_shared_grid(fx, gc)
  do j=1,6
    y = (j - 0.5) * 1.0e5
    yr = 200.0e3 * sin(a) + y * cos(a)
    call check_real(error, OBC%segment(1)%SSH(io,j+jo)*fx%US%Z_to_m, 0.8*exp(-1.0e-4*yr/c), thr=1.0e-12, &
                    more="SSH of the Kelvin wave on axes that start at -300 km")
  enddo
  call Kelvin_OBC_end(kcs)
  call end_obc_state(fx, st)
end subroutine test_Kelvin_origin

!> The velocity of the shelf wave [m s-1] at the distance x along the coast and y from it [axis] at time t [s], with
!! the amplitude amp [m s-1], the decay rate alpha, the cross-shore and along-shore wavenumbers kk and ll [axis-1] and
!! the frequency omega [s-1].
real function shelf_vel(amp, alpha, kk, ll, omega, x, y, t)
  real, intent(in) :: amp   !< The amplitude [m s-1]
  real, intent(in) :: alpha !< The decay rate [axis-1]
  real, intent(in) :: kk    !< The cross-shore wavenumber [axis-1]
  real, intent(in) :: ll    !< The along-shore wavenumber [axis-1]
  real, intent(in) :: omega !< The frequency [s-1]
  real, intent(in) :: x     !< The distance along the coast [axis]
  real, intent(in) :: y     !< The distance from the coast [axis]
  real, intent(in) :: t     !< The time [s]

  shelf_vel = amp * exp(-alpha*y) * cos(ll*x - omega*t) * (alpha*sin(kk*y) + kk*cos(kk*y)) / kk
end function shelf_vel

!> The shelf wave has the barotropic normal velocity A exp(-alpha y) cos(l x - w t) (alpha sin(k y) + k cos(k y)) / k
!! with the decay rate alpha = 1 / Ly of the topography, the cross-shore wavenumber k = j pi / (600 km) of mode j = 1,
!! the along-shore wavenumber l = 2 pi / Lx of the wavelength Lx and the frequency
!! w = 2 alpha f l / (k^2 + alpha^2 + l^2), here with an amplitude of 0.2 m s-1, Lx = 400 km, Ly = 100 km and
!! f = 1e-4 s-1.  The lengths are given in the units of the axes.  The velocity of the western boundary at x = 0 is
!! checked on each row at t = 0, where it has the cosine factor of 1, at a quarter of the period, where the cosine is
!! zero, and after a full period, where it is again the one at t = 0.  With two quarter turns the wave enters from the
!! eastern boundary, at x = 800 km, with the opposite sign, and the other boundaries do not change.  With one quarter
!! turn the wave enters on the southern boundary, at y = 200 km, and with three on the northern one, at y = 400 km with
!! the opposite sign, where the velocity depends on the distance x along the boundary.  These are checked at t = 0 and
!! at t = 20 000 s, when the wave has moved eastward, the direction of propagation with f > 0.
subroutine test_shelfwave(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC
  type(shelfwave_OBC_CS), pointer :: scs => NULL() ! The shelf wave control structure
  real :: times(3) ! The times of the checks [s]
  real :: x ! The distance from the west boundary [axis]
  real :: alpha, kk, ll, omega, y, t, vel ! The wavenumbers and decay rate [axis-1], frequency [s-1], position [axis],
        ! time [s] and expected velocity [m s-1]
  real :: u ! The number of units of the axes in a km [axis km-1]
  integer :: j, io, jo, n, m
  logical :: ok

  u = ax_per_km
  call setup_obc_state(fx, st, "user_shelfwave", with_data(([character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 4', &
      'OBC_SEGMENT_001 = "I=0,J=N:0,FLATHER"', 'OBC_SEGMENT_002 = "I=N,J=0:N,FLATHER"', &
      'OBC_SEGMENT_003 = "J=4,I=N:0,FLATHER"', 'OBC_SEGMENT_004 = "J=2,I=0:N,FLATHER"', &
      'SHELFWAVE_AMPLITUDE = 0.2', 'SHELFWAVE_X_WAVELENGTH = '//rstr(400.0*u), &
      'SHELFWAVE_Y_LENGTH_SCALE = '//rstr(100.0*u), 'F_0 = 1.0e-4'])))
  OBC => st%cs%OBC
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  alpha = 1.0/(100.0*u) ; kk = pi/(600.0*u) ; ll = 2.0*pi/(400.0*u)
  omega = 2.0 * alpha * 1.0e-4 * ll / (kk**2 + alpha**2 + ll**2)
  ok = register_shelfwave_OBC(fx%PF, scs, fx%G, fx%US)
  times = [0.0, anint(0.25*2.0*pi/omega), anint(2.0*pi/omega)]
  call check(error, ok, .true., more="the shelf wave is registered")
  OBC%segment(2)%normal_vel_bt(:,:) = unset * fx%US%m_s_to_L_T
  do n=1,3
    t = times(n)
    call shelfwave_set_OBC_data(OBC, scs, fx%G, fx%GV, fx%US, st%h, set_time(nint(t)))
    do j=1,6
      y = (j - 0.5) * 100.0 * u
      vel = 0.2 * exp(-alpha*y) * cos(omega*t) * (alpha*sin(kk*y) + kk*cos(kk*y)) / kk
      call check_real(error, OBC%segment(1)%normal_vel_bt(io,j+jo)*fx%US%L_T_to_m_s, vel, thr=1.0e-9, &
                      more="shelf wave velocity on the west boundary")
    enddo
  enddo
  call check_real(error, OBC%segment(2)%normal_vel_bt(8+io,3+jo)*fx%US%L_T_to_m_s, unset, thr=1.0e-12, &
                  more="the eastern boundary is not set without turns")
  do m=1,2
    t = merge(0.0, 20000.0, m == 1)
    fx%G%HI%turns = 2
    call shelfwave_set_OBC_data(OBC, scs, fx%G, fx%GV, fx%US, st%h, set_time(nint(t)))
    fx%G%HI%turns = 0
    do j=1,6
      y = (j - 0.5) * 100.0 * u
      vel = -shelf_vel(0.2, alpha, kk, ll, omega, 800.0*u, y, t)
      call check_real(error, OBC%segment(2)%normal_vel_bt(8+io,j+jo)*fx%US%L_T_to_m_s, vel, thr=1.0e-9, &
                      more="shelf wave velocity on the east boundary turned by half a turn")
    enddo
    do n=1,2
      OBC%segment(3)%normal_vel_bt(:,:) = unset * fx%US%m_s_to_L_T
      OBC%segment(4)%normal_vel_bt(:,:) = unset * fx%US%m_s_to_L_T
      fx%G%HI%turns = 2*n - 1
      call shelfwave_set_OBC_data(OBC, scs, fx%G, fx%GV, fx%US, st%h, set_time(nint(t)))
      fx%G%HI%turns = 0
      y = 200.0 * n * u
      do j=1,8
        x = (j - 0.5) * 100.0 * u
        vel = merge(1.0, -1.0, n == 1) * shelf_vel(0.2, alpha, kk, ll, omega, x, y, t)
        call check_real(error, OBC%segment(5-n)%normal_vel_bt(j+io,2*n+jo)*fx%US%L_T_to_m_s, vel, thr=1.0e-9, &
                        more="shelf wave velocity on the south (turned once) or north (three times) boundary")
      enddo
      call check_real(error, OBC%segment(2+n)%normal_vel_bt(4+io,merge(4, 2, n == 1)+jo)*fx%US%L_T_to_m_s, unset, &
                      thr=1.0e-12, more="the boundary on the other side is not set")
    enddo
  enddo
  call shelfwave_OBC_end(scs)
  call end_obc_state(fx, st)
end subroutine test_shelfwave

!> The shelf wave depends on the distances from the western and southern edges of the domain, so that with axes that
!! start at x = -200 km and y = 100 km it is the same as with axes that start at 0.  The second cross-shore mode has
!! the wavenumber k = 2 pi / (600 km).  Here the amplitude is 0.3 m s-1, Lx = 300 km and Ly = 150 km, and the velocity
!! (see test_shelfwave) is checked on the western boundary and, with one quarter turn, on the southern boundary at
!! y = 200 km, at t = 20 000 s.
subroutine test_shelfwave_origin_mode(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC
  type(shelfwave_OBC_CS), pointer :: scs => NULL() ! The shelf wave control structure
  type(shared_grid_copy) :: gc ! The copy of the shared grid
  real :: alpha, kk, ll, omega, t ! The wavenumbers and decay rate [axis-1], the frequency [s-1] and the time [s]
  real :: u, dx, dy ! The number of units of the axes in a km [axis km-1] and the shifts of the axes [axis]
  integer :: j, io, jo
  logical :: ok

  u = ax_per_km
  call setup_obc_state(fx, st, "user_shelfwave_o", with_data(([character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 2', &
      'OBC_SEGMENT_001 = "I=0,J=N:0,FLATHER"', 'OBC_SEGMENT_002 = "J=2,I=0:N,FLATHER"', &
      'SHELFWAVE_AMPLITUDE = 0.3', 'SHELFWAVE_X_WAVELENGTH = '//rstr(300.0*u), &
      'SHELFWAVE_Y_LENGTH_SCALE = '//rstr(150.0*u), 'SHELFWAVE_Y_MODE = 2', 'F_0 = 1.0e-4'])))
  OBC => st%cs%OBC
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  alpha = 1.0/(150.0*u) ; kk = 2.0*pi/(600.0*u) ; ll = 2.0*pi/(300.0*u)
  omega = 2.0 * alpha * 1.0e-4 * ll / (kk**2 + alpha**2 + ll**2)
  t = 20000.0
  ok = register_shelfwave_OBC(fx%PF, scs, fx%G, fx%US)
  call save_shared_grid(fx, gc)
  dx = -200.0 * u ; dy = 100.0 * u
  fx%G%west_lon = fx%G%west_lon + dx ; fx%G%south_lat = fx%G%south_lat + dy
  fx%G%geoLonCu(:,:) = fx%G%geoLonCu(:,:) + dx ; fx%G%geoLatCu(:,:) = fx%G%geoLatCu(:,:) + dy
  fx%G%geoLonCv(:,:) = fx%G%geoLonCv(:,:) + dx ; fx%G%geoLatCv(:,:) = fx%G%geoLatCv(:,:) + dy
  call shelfwave_set_OBC_data(OBC, scs, fx%G, fx%GV, fx%US, st%h, set_time(nint(t)))
  fx%G%HI%turns = 1
  call shelfwave_set_OBC_data(OBC, scs, fx%G, fx%GV, fx%US, st%h, set_time(nint(t)))
  fx%G%HI%turns = 0
  call restore_shared_grid(fx, gc)
  do j=1,6
    call check_real(error, OBC%segment(1)%normal_vel_bt(io,j+jo)*fx%US%L_T_to_m_s, &
                    shelf_vel(0.3, alpha, kk, ll, omega, 0.0, (j-0.5)*100.0*u, t), thr=1.0e-9, &
                    more="shelf wave of the second mode on the west boundary of shifted axes")
  enddo
  do j=1,8
    call check_real(error, OBC%segment(2)%normal_vel_bt(j+io,2+jo)*fx%US%L_T_to_m_s, &
                    shelf_vel(0.3, alpha, kk, ll, omega, (j-0.5)*100.0*u, 200.0*u, t), thr=1.0e-9, &
                    more="shelf wave of the second mode on the south boundary of shifted axes turned once")
  enddo
  call shelfwave_OBC_end(scs)
  call end_obc_state(fx, st)
end subroutine test_shelfwave_origin_mode

!> With no parameters of the shelf wave, its amplitude is 0.1 m s-1, its wavelength Lx = 100 and the length scale of
!! the topography Ly = 50, in the units of the axes, and it is in the first cross-shore mode.  The velocity
!! (see test_shelfwave) is checked on the southern boundary at y = 200 km with one quarter turn, at t = 3000 s.
subroutine test_shelfwave_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC
  type(shelfwave_OBC_CS), pointer :: scs => NULL() ! The shelf wave control structure
  real :: alpha, kk, ll, omega, t ! The wavenumbers and decay rate [axis-1], the frequency [s-1] and the time [s]
  real :: u ! The number of units of the axes in a km [axis km-1]
  integer :: j, io, jo
  logical :: ok

  u = ax_per_km
  call setup_obc_state(fx, st, "user_shelfwave_d", with_data([character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 1', &
      'OBC_SEGMENT_001 = "J=2,I=0:N,FLATHER"']))
  OBC => st%cs%OBC
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  alpha = 1.0/50.0 ; kk = pi/(600.0*u) ; ll = 2.0*pi/100.0
  omega = 2.0 * alpha * 1.0e-4 * ll / (kk**2 + alpha**2 + ll**2)
  t = 3000.0
  ok = register_shelfwave_OBC(fx%PF, scs, fx%G, fx%US)
  fx%G%HI%turns = 1
  call shelfwave_set_OBC_data(OBC, scs, fx%G, fx%GV, fx%US, st%h, set_time(nint(t)))
  fx%G%HI%turns = 0
  do j=1,8
    call check_real(error, OBC%segment(1)%normal_vel_bt(j+io,2+jo)*fx%US%L_T_to_m_s, &
                    shelf_vel(0.1, alpha, kk, ll, omega, (j-0.5)*100.0*u, 200.0*u, t), thr=1.0e-12, &
                    more="shelf wave with the default parameters")
  enddo
  call shelfwave_OBC_end(scs)
  call end_obc_state(fx, st)
end subroutine test_shelfwave_defaults

!> The tidal bay has the SSH A sin(2 pi t / T) and the normal velocity at the boundary is -Q sin(2 pi t / T) / area,
!! so that the transport through the faces of the boundary is -Q sin(2 pi t / T), here with the amplitude A = 0.15 m,
!! the period T = 36 000 s and the maximum flux Q = 2.5e6 m3 s-1.  The cells are uneven (set_uneven_cells), and the
!! area is the sum over the faces of the boundary of the width of the face times the depth of the cell inside it.  The
!! sign of the velocity is reversed for the western and southern boundaries, which are those that the grid turns by
!! two and three quarter turns bring to the inflow side of the tide.  The checks are at T/4, where the sine is one,
!! and at 3T/4, where it is minus one.  With no parameters, the flux is 3e6 m3 s-1, the period 12 h and the amplitude
!! 0.1 m, which are checked at 3 h with no turns.  The area is taken from the first segment only, but the velocity is
!! set on every segment (#380), so only one segment is used.
subroutine test_tidal_bay(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC
  type(tidal_bay_OBC_CS) :: tcs ! The tidal bay control structure
  type(shared_grid_copy) :: gc ! The copy of the shared grid
  character(len=20) :: segs(4) ! The segments for the four turns
  real :: sgn, area, vel, flux, Q, A, tr, D, dl ! The sign of the sine, the area of the boundary [m2], the expected
        ! velocity [m s-1], the expected flux [m3 s-1], the maximum flux [m3 s-1], the SSH amplitude [m], the transport
        ! [m3 s-1], the depth of a cell [m] and the width of a face [m]
  real :: period ! The period of the tide [s]
  integer :: turns, mt, n, m, jo, io, ic, jc, nfac
  integer, parameter :: ii(4) = [8, 3, 0, 3] !< The i index of the face checked with each turn
  integer, parameter :: jj(4) = [3, 6, 3, 0] !< The j index of the face checked with each turn
  logical :: ok

  segs = [character(len=20) :: "I=N,J=0:N,FLATHER", "J=N,I=N:0,FLATHER", "I=0,J=N:0,FLATHER", "J=0,I=0:N,FLATHER"]
  do turns=0,4
    if (turns < 4) then
      call setup_obc_state(fx, st, "user_tidal_bay", with_data(([character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 1', &
          'OBC_SEGMENT_001 = "'//trim(segs(turns+1))//'"', 'TIDAL_BAY_FLOW = 2.5e6', 'TIDAL_BAY_PERIOD = 36000.0', &
          'TIDAL_BAY_SSH_ANOM = 0.15'])))
      Q = 2.5e6 ; period = 36000.0 ; A = 0.15
    else
      call setup_obc_state(fx, st, "user_tidal_bay_def", with_data(([character(len=100) :: &
          'OBC_NUMBER_OF_SEGMENTS = 1', 'OBC_SEGMENT_001 = "'//trim(segs(1))//'"'])))
      Q = 3.0e6 ; period = 43200.0 ; A = 0.1
    endif
    OBC => st%cs%OBC
    io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
    ok = register_tidal_bay_OBC(fx%PF, tcs, fx%US)
    call set_uneven_cells(fx, st, gc)
    mt = modulo(turns, 4)
    nfac = merge(8, 6, modulo(mt, 2) == 1)
    area = 0.0
    do m=1,nfac
      call tidal_face(mt, m, ic, jc, D, dl)
      area = area + D * dl
    enddo
    fx%G%HI%turns = mt
    do n=1,merge(2, 1, turns < 4)
      sgn = merge(1.0, -1.0, n == 1)
      call tidal_bay_set_OBC_data(OBC, tcs, fx%G, fx%GV, fx%US, st%h, set_time(nint(0.25*period*(2*n-1))))
      flux = -sgn * Q * merge(-1.0, 1.0, mt >= 2)
      vel = flux / area
      call check_real(error, OBC%segment(1)%normal_vel_bt(ii(mt+1)+io, jj(mt+1)+jo)*fx%US%L_T_to_m_s, vel, &
                      rel=.true., thr=1.0e-12, more="tidal normal velocity is the flux over the area")
      call check_real(error, OBC%segment(1)%SSH(ii(mt+1)+io, jj(mt+1)+jo)*fx%US%Z_to_m, A*sgn, thr=1.0e-12, &
                      more="tidal SSH")
      ! The transport is the sum over the faces of the boundary of the velocity times the depth of the cell inside
      ! times the width of the face, which is independent of the velocity expected above.
      tr = 0.0
      do m=1,nfac
        call tidal_face(mt, m, ic, jc, D, dl)
        if (modulo(mt, 2) == 0) then
          tr = tr + OBC%segment(1)%normal_vel_bt(ii(mt+1)+io, m+jo)*fx%US%L_T_to_m_s * D * dl
        else
          tr = tr + OBC%segment(1)%normal_vel_bt(m+io, jj(mt+1)+jo)*fx%US%L_T_to_m_s * D * dl
        endif
      enddo
      call check_real(error, tr, flux, rel=.true., thr=1.0e-12, more="tidal transport is the flux")
    enddo
    fx%G%HI%turns = 0
    call restore_shared_grid(fx, gc)
    call end_obc_state(fx, st)
  enddo

contains

  !> The indices of the cell inside face n of the boundary with the number of turns m, the depth of the cell and
  !! the width of the face
  subroutine tidal_face(m, n, ic, jc, D, dl)
    integer, intent(in)  :: m  !< The number of quarter turns
    integer, intent(in)  :: n  !< The number of the face along the boundary
    integer, intent(out) :: ic !< The global i index of the cell inside the face
    integer, intent(out) :: jc !< The global j index of the cell inside the face
    real,    intent(out) :: D  !< The depth of the cell inside the face [m]
    real,    intent(out) :: dl !< The width of the face [m]

    select case (m)
      case (0) ; ic = 8 ; jc = n ; dl = dyu(fx, 8, n)  ! Eastern boundary
      case (1) ; ic = n ; jc = 6 ; dl = dxv(fx, n, 6)  ! Northern boundary
      case (2) ; ic = 1 ; jc = n ; dl = dyu(fx, 0, n)  ! Western boundary
      case default ; ic = n ; jc = 1 ; dl = dxv(fx, n, 0)  ! Southern boundary
    end select
    D = colm(fx, st, ic, jc)
  end subroutine tidal_face
end subroutine test_tidal_bay

!> The supercritical inflow has the configured zonal velocity 3.5 m s-1 in each layer of the specified or nudged
!! segments that are zonal, with the barotropic velocity, the meridional barotropic velocity of the northern and
!! southern ones is zero, and the gradient segments and the oblique ones that are not nudged or Flather are not
!! changed.  The transport of the specified segments is the velocity times the width of the face with no thickness,
!! which may not be intended (#376), so it is not checked.  With two quarter turns a southern segment
!! still has a zero velocity; the zonal ones are tested by collect_supercritical_turn_tests, as their sign is not
!! reversed (#375), and with one or three quarter turns the routine writes outside of the arrays of
!! the segments (#375), so these are not tested.
subroutine test_supercritical(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC
  integer :: k, io, jo

  call setup_obc_state(fx, st, "user_supercritical", with_data([character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 6', &
      'OBC_SEGMENT_001 = "I=0,J=N:0,SIMPLE"', 'OBC_SEGMENT_002 = "I=N,J=0:N,ORLANSKI,NUDGED"', &
      'OBC_SEGMENT_003 = "J=2,I=0:N,SIMPLE"', 'OBC_SEGMENT_004 = "J=4,I=N:0,GRADIENT"', &
      'OBC_SEGMENT_005 = "I=4,J=5:3,OBLIQUE"', 'OBC_SEGMENT_006 = "I=6,J=1:3,FLATHER"', &
      'OBC_SEGMENT_002_VELOCITY_NUDGING_TIMESCALES = 1.0, 2.0', 'SUPERCRITICAL_ZONAL_FLOW = 3.5']))
  OBC => st%cs%OBC
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  do k=1,6
    OBC%segment(k)%normal_vel_bt(:,:) = unset * fx%US%m_s_to_L_T
  enddo
  call supercritical_set_OBC_data(OBC, fx%G, fx%GV, fx%US, fx%PF)
  call check_real_array(error, OBC%segment(1)%normal_vel(io,3+jo,:)*fx%US%L_T_to_m_s, [(3.5, k=1,5)], thr=1.0e-12, &
                        more="the velocity of the specified western segment is the configured flow")
  call check_real(error, OBC%segment(1)%normal_vel_bt(io,3+jo)*fx%US%L_T_to_m_s, 3.5, thr=1.0e-12, &
                  more="the barotropic velocity of the western segment is the flow")
  call check_real_array(error, OBC%segment(2)%normal_vel(8+io,2+jo,:)*fx%US%L_T_to_m_s, [(3.5, k=1,5)], thr=1.0e-12, &
                        more="the velocity of the nudged eastern segment is the configured flow")
  call check_real(error, OBC%segment(2)%normal_vel_bt(8+io,5+jo)*fx%US%L_T_to_m_s, 3.5, thr=1.0e-12, &
                  more="the barotropic velocity of the eastern segment is the flow")
  call check_real(error, OBC%segment(3)%normal_vel_bt(4+io,2+jo)*fx%US%L_T_to_m_s, 0.0, thr=0.0, &
                  more="the meridional barotropic velocity of the southern segment is zero")
  call check_real(error, OBC%segment(4)%normal_vel_bt(4+io,4+jo)*fx%US%L_T_to_m_s, unset, thr=1.0e-12, &
                  more="a gradient segment is not changed")
  call check_real(error, OBC%segment(5)%normal_vel_bt(4+io,4+jo)*fx%US%L_T_to_m_s, unset, thr=1.0e-12, &
                  more="an oblique segment that is not nudged is not changed")
  call check_real(error, OBC%segment(6)%normal_vel_bt(6+io,2+jo)*fx%US%L_T_to_m_s, 3.5, thr=1.0e-12, &
                  more="a Flather segment is set")
  OBC%segment(3)%normal_vel_bt(:,:) = unset * fx%US%m_s_to_L_T
  fx%G%HI%turns = 2
  call supercritical_set_OBC_data(OBC, fx%G, fx%GV, fx%US, fx%PF)
  fx%G%HI%turns = 0
  call check_real(error, OBC%segment(3)%normal_vel_bt(4+io,2+jo)*fx%US%L_T_to_m_s, 0.0, thr=0.0, &
                  more="the barotropic velocity of the southern segment is zero with two quarter turns")
  call end_obc_state(fx, st)
end subroutine test_supercritical

!> With two quarter turns of the grid an eastern segment is the western one of the unturned grid, and the inflow
!! enters through it with the opposite sign, -3.5 m s-1, as in dyed_channel_update_flow.  The source keeps the sign
!! (#375).
subroutine test_supercritical_turned(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC
  integer :: j, k, io, jo

  call setup_obc_state(fx, st, "user_supercritical_t", with_data([character(len=100) :: &
      'OBC_NUMBER_OF_SEGMENTS = 1', 'OBC_SEGMENT_001 = "I=N,J=0:N,SIMPLE"', 'SUPERCRITICAL_ZONAL_FLOW = 3.5']))
  OBC => st%cs%OBC
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  fx%G%HI%turns = 2
  call supercritical_set_OBC_data(OBC, fx%G, fx%GV, fx%US, fx%PF)
  fx%G%HI%turns = 0
  do j=1,6
    call check_real_array(error, OBC%segment(1)%normal_vel(8+io,j+jo,:)*fx%US%L_T_to_m_s, [(-3.5, k=1,5)], &
                          thr=1.0e-12, more="the velocity of the inflow is reversed by two quarter turns")
    call check_real(error, OBC%segment(1)%normal_vel_bt(8+io,j+jo)*fx%US%L_T_to_m_s, -3.5, thr=1.0e-12, &
                    more="the barotropic velocity of the inflow is reversed by two quarter turns")
  enddo
  call end_obc_state(fx, st)
end subroutine test_supercritical_turned

!> The mean flow of 2 m s-1 oscillates with the amplitude 0.5 m s-1 at the frequency of 2e-5 s-1, so that at times
!! t = 0, 12 500 and 25 000 s the cosine is 1, 0 and -1 and the flow is 2.5, 2.0 and 1.5 m s-1.  With turns of the
!! grid by one quarter turn the cross-channel boundaries are the northern and southern ones, and with two or three
!! the sign of the flow is reversed.  The velocity, the barotropic velocity and the transport are set on the
!! cross-channel specified boundaries, and the along-channel boundaries have a zero barotropic velocity.  The cells
!! are uneven (set_uneven_cells), so that the transport of each layer is the flow times the width of the face and the
!! thickness of the layer in the cell inside the boundary.  The dye tracers 1 and 2 are marked with 1 on segment 1
!! and 2 and zero elsewhere.
subroutine test_dyed_channel(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC
  type(dyed_channel_OBC_CS), pointer :: dcs => NULL() ! The dyed channel control structure
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry with the dyes
  type(shared_grid_copy) :: gc ! The copy of the shared grid
  real, allocatable, target :: dye(:,:,:,:) ! The dye concentrations [CU ~> conc]
  real :: flow, sgn, flux_mks ! The expected flow [m s-1], its sign and the transport conversion [m3 s-1 H-1 L-2 T ~> 1]
  integer :: turns, n, k, m, i, j, io, jo
  logical :: ok, cross
  real, parameter :: times(3) = [0.0, 12500.0, 25000.0] !< The times of the checks [s]
  real, parameter :: flows(3) = [2.5, 2.0, 1.5] !< The flows at these times [m s-1]

  call setup_obc_state(fx, st, "user_dyed_channel", with_data([character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 4', &
      'OBC_SEGMENT_001 = "I=0,J=N:0,SIMPLE"', 'OBC_SEGMENT_002 = "I=N,J=0:N,SIMPLE"', &
      'OBC_SEGMENT_003 = "J=2,I=0:N,SIMPLE"', 'OBC_SEGMENT_004 = "J=4,I=N:0,SIMPLE"', &
      'CHANNEL_MEAN_FLOW = 2.0', 'CHANNEL_TIDAL_AMP = 0.5', 'CHANNEL_FLOW_FREQUENCY = 2.0e-5', 'NUM_DYE_TRACERS = 2']))
  OBC => st%cs%OBC
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  flux_mks = fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T
  ok = register_dyed_channel_OBC(fx%PF, dcs, fx%US)
  call tracer_registry_init(fx%PF, Reg)
  allocate(dye(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke, 2), source=0.0)
  call register_tracer(dye(:,:,:,1), Reg, fx%PF, fx%G%HI, fx%GV, name='dye_01')
  call register_tracer(dye(:,:,:,2), Reg, fx%PF, fx%G%HI, fx%GV, name='dye_02')
  call dyed_channel_set_OBC_tracer_data(OBC, fx%G, fx%GV, fx%PF, Reg)
  do n=1,2 ; do m=1,2
    call check(error, trim(OBC%segment(n)%tr_Reg%Tr(m+2)%name), merge("dye_01", "dye_02", m == 1), &
               more="the segments have the dye tracers in order")
  enddo ; enddo
  call check_real_array(error, [OBC%segment(1)%tr_Reg%Tr(3)%t(io,3+jo,2), OBC%segment(1)%tr_Reg%Tr(4)%t(io,3+jo,2)], &
                        [1.0, 0.0], thr=0.0, more="the first dye is on the first segment only")
  call check_real_array(error, [OBC%segment(2)%tr_Reg%Tr(3)%t(8+io,3+jo,2), &
                                OBC%segment(2)%tr_Reg%Tr(4)%t(8+io,3+jo,2)], &
                        [0.0, 1.0], thr=0.0, more="the second dye is on the second segment only")
  call check_real_array(error, [OBC%segment(3)%tr_Reg%Tr(3)%t(3+io,2+jo,2), &
                                OBC%segment(3)%tr_Reg%Tr(4)%t(3+io,2+jo,2)], &
                        [0.0, 0.0], thr=0.0, more="the other segments have no dye")
  call set_uneven_cells(fx, st, gc)
  do turns=0,3
    fx%G%HI%turns = turns
    sgn = merge(-1.0, 1.0, turns >= 2)
    cross = (modulo(turns, 2) == 0)
    do n=1,3
      do k=1,4
        OBC%segment(k)%normal_vel_bt(:,:) = unset * fx%US%m_s_to_L_T
        OBC%segment(k)%normal_vel(:,:,:) = unset * fx%US%m_s_to_L_T
      enddo
      call dyed_channel_update_flow(OBC, dcs, fx%G, fx%GV, fx%US, st%h, set_time(nint(times(n))))
      flow = sgn * flows(n)
      if (cross) then
        do j=1,6
          call check_real_array(error, OBC%segment(1)%normal_vel(io,j+jo,:)*fx%US%L_T_to_m_s, [(flow, k=1,5)], &
                                thr=1.0e-12, more="the velocity of the west boundary is the oscillating flow")
          call check_real(error, OBC%segment(2)%normal_vel_bt(8+io,j+jo)*fx%US%L_T_to_m_s, flow, thr=1.0e-12, &
                          more="the barotropic velocity of the east boundary is the oscillating flow")
          call check_real_array(error, OBC%segment(1)%normal_trans(io,j+jo,:)*flux_mks, &
                                [(flow*dyu(fx, 0, j)*hm(fx, st, 1, j, k), k=1,5)], thr=1.0e-6, &
                                more="the transport of the west boundary is the flow times the area")
          call check_real_array(error, OBC%segment(2)%normal_trans(8+io,j+jo,:)*flux_mks, &
                                [(flow*dyu(fx, 8, j)*hm(fx, st, 8, j, k), k=1,5)], thr=1.0e-6, &
                                more="the transport of the east boundary is the flow times the area")
        enddo
        call check_real(error, OBC%segment(3)%normal_vel_bt(4+io,2+jo)*fx%US%L_T_to_m_s, 0.0, thr=0.0, &
                        more="the barotropic velocity across the channel walls is zero")
        call check_real(error, OBC%segment(3)%normal_vel(4+io,2+jo,2)*fx%US%L_T_to_m_s, unset, thr=1.0e-12, &
                        more="the velocity of the along-channel boundary is not set")
      else
        do i=1,8
          call check_real_array(error, OBC%segment(3)%normal_vel(i+io,2+jo,:)*fx%US%L_T_to_m_s, [(flow, k=1,5)], &
                                thr=1.0e-12, more="the velocity of the south boundary is the flow when turned")
          call check_real(error, OBC%segment(4)%normal_vel_bt(i+io,4+jo)*fx%US%L_T_to_m_s, flow, thr=1.0e-12, &
                          more="the barotropic velocity of the north boundary is the flow when turned")
          call check_real_array(error, OBC%segment(3)%normal_trans(i+io,2+jo,:)*flux_mks, &
                                [(flow*dxv(fx, i, 2)*hm(fx, st, i, 3, k), k=1,5)], thr=1.0e-6, &
                                more="the transport of the south boundary is the flow times the area")
          call check_real_array(error, OBC%segment(4)%normal_trans(i+io,4+jo,:)*flux_mks, &
                                [(flow*dxv(fx, i, 4)*hm(fx, st, i, 4, k), k=1,5)], thr=1.0e-6, &
                                more="the transport of the north boundary is the flow times the area")
        enddo
        call check_real(error, OBC%segment(1)%normal_vel_bt(io,3+jo)*fx%US%L_T_to_m_s, 0.0, thr=0.0, &
                        more="the barotropic velocity of the other boundaries is zero when turned")
      endif
    enddo
  enddo
  fx%G%HI%turns = 0
  call restore_shared_grid(fx, gc)
  call dyed_channel_OBC_end(dcs)
  call check(error, associated(dcs), .false., more="the dyed channel control structure is deallocated")
  call tracer_registry_end(Reg)
  deallocate(dye)
  call end_obc_state(fx, st)
end subroutine test_dyed_channel

!> The dyed channel flow (2.5 m s-1 at t = 0, see test_dyed_channel) and the supercritical flow (3.5 m s-1) on a
!! segment of each kind, with no turns.  Gradient segments and oblique ones that are neither nudged nor Flather are
!! left as they were.  The zonal segments that are nudged (with Orlanski or oblique radiation) get the flow as their
!! velocity and barotropic velocity but no transport, the Flather ones (alone or with oblique radiation) only get the
!! barotropic velocity, and the specified ones get all three; the transport of the dyed channel is the flow times the
!! width of the face and the 200 m thickness of the layers, while that of the supercritical flow is not checked
!! (#376).  A meridional nudged segment, along the channel, gets a zero barotropic velocity only.
subroutine test_segment_kinds(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC
  type(dyed_channel_OBC_CS), pointer :: dcs => NULL() ! The dyed channel control structure
  real :: flow, flux_mks ! The flow [m s-1] and the transport conversion [m3 s-1 H-1 L-2 T ~> 1]
  real :: vel(8), vbt(8), trans(8) ! The expected velocity, barotropic velocity [m s-1] and transport of a layer
                                   ! [m3 s-1] of each segment
  integer :: n, k, pass, io, jo
  integer, parameter :: ii(8) = [0, 8, 2, 2, 4, 4, 6, 7] !< The i index of a face of each segment
  integer, parameter :: jj(8) = [3, 3, 2, 4, 2, 4, 2, 5] !< The j index of a face of each segment
  character(len=16), parameter :: kinds(8) = [character(len=16) :: "nudged", "gradient", "oblique", &
      "oblique+nudged", "Flather", "oblique+Flather", "specified", "nudged southern"] !< The kinds of the segments
  logical :: ok

  call setup_obc_state(fx, st, "user_segment_kinds", with_data([character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 8', &
      'OBC_SEGMENT_001 = "I=0,J=N:0,ORLANSKI,NUDGED"', 'OBC_SEGMENT_001_VELOCITY_NUDGING_TIMESCALES = 1.0, 2.0', &
      'OBC_SEGMENT_002 = "I=N,J=0:N,GRADIENT"', 'OBC_SEGMENT_003 = "I=2,J=1:3,OBLIQUE"', &
      'OBC_SEGMENT_004 = "I=2,J=5:3,OBLIQUE,NUDGED"', 'OBC_SEGMENT_004_VELOCITY_NUDGING_TIMESCALES = 1.0, 2.0', &
      'OBC_SEGMENT_005 = "I=4,J=1:3,FLATHER"', 'OBC_SEGMENT_006 = "I=4,J=5:3,OBLIQUE,FLATHER"', &
      'OBC_SEGMENT_007 = "I=6,J=1:3,SIMPLE"', 'OBC_SEGMENT_008 = "J=5,I=6:8,ORLANSKI,NUDGED"', &
      'OBC_SEGMENT_008_VELOCITY_NUDGING_TIMESCALES = 1.0, 2.0', 'CHANNEL_MEAN_FLOW = 2.0', &
      'CHANNEL_TIDAL_AMP = 0.5', 'CHANNEL_FLOW_FREQUENCY = 2.0e-5', 'SUPERCRITICAL_ZONAL_FLOW = 3.5']))
  OBC => st%cs%OBC
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  flux_mks = fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T
  ok = register_dyed_channel_OBC(fx%PF, dcs, fx%US)
  do pass=1,2
    do n=1,8
      OBC%segment(n)%normal_vel(:,:,:) = unset * fx%US%m_s_to_L_T
      OBC%segment(n)%normal_vel_bt(:,:) = unset * fx%US%m_s_to_L_T
      OBC%segment(n)%normal_trans(:,:,:) = unset / flux_mks
    enddo
    if (pass == 1) then
      flow = 2.5
      call dyed_channel_update_flow(OBC, dcs, fx%G, fx%GV, fx%US, st%h, set_time(0))
    else
      flow = 3.5
      call supercritical_set_OBC_data(OBC, fx%G, fx%GV, fx%US, fx%PF)
    endif
    vel = [flow, unset, unset, flow, unset, unset, flow, unset]
    vbt = [flow, unset, unset, flow, flow, flow, flow, 0.0]
    trans = [unset, unset, unset, unset, unset, unset, flow*1.0e5*200.0, unset]
    do n=1,8
      call check_real(error, OBC%segment(n)%normal_vel_bt(ii(n)+io,jj(n)+jo)*fx%US%L_T_to_m_s, vbt(n), thr=1.0e-12, &
                      more=trim(merge("dyed channel ", "supercritical", pass == 1))//" "//trim(kinds(n))// &
                           ": barotropic velocity")
      call check_real_array(error, OBC%segment(n)%normal_vel(ii(n)+io,jj(n)+jo,:)*fx%US%L_T_to_m_s, &
                            [(vel(n), k=1,5)], thr=1.0e-12, &
                            more=trim(merge("dyed channel ", "supercritical", pass == 1))//" "//trim(kinds(n))// &
                                 ": velocity")
      if ((pass == 1) .or. (n /= 7)) &
        call check_real_array(error, OBC%segment(n)%normal_trans(ii(n)+io,jj(n)+jo,:)*flux_mks, &
                              [(trans(n), k=1,5)], thr=1.0e-6, &
                              more=trim(merge("dyed channel ", "supercritical", pass == 1))//" "//trim(kinds(n))// &
                                   ": transport")
    enddo
  enddo
  call dyed_channel_OBC_end(dcs)
  call end_obc_state(fx, st)
end subroutine test_segment_kinds

!> With no parameters, the dyed channel and the supercritical flows are 8.57 m s-1, and the dyed channel flow does not
!! oscillate.  With more dye tracers than segments, the dyes are not set on the segments, which keep only the
!! temperature and salinity.
subroutine test_flow_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC
  type(dyed_channel_OBC_CS), pointer :: dcs => NULL() ! The dyed channel control structure
  integer :: k, io, jo
  logical :: ok

  call setup_obc_state(fx, st, "user_flow_defaults", with_data([character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 1', &
      'OBC_SEGMENT_001 = "I=0,J=N:0,SIMPLE"', 'NUM_DYE_TRACERS = 2']))
  OBC => st%cs%OBC
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  ok = register_dyed_channel_OBC(fx%PF, dcs, fx%US)
  call dyed_channel_update_flow(OBC, dcs, fx%G, fx%GV, fx%US, st%h, set_time(12345))
  call check_real_array(error, OBC%segment(1)%normal_vel(io,3+jo,:)*fx%US%L_T_to_m_s, [(8.57, k=1,5)], thr=1.0e-12, &
                        more="the default flow of the dyed channel")
  OBC%segment(1)%normal_vel(:,:,:) = 0.0
  call supercritical_set_OBC_data(OBC, fx%G, fx%GV, fx%US, fx%PF)
  call check_real_array(error, OBC%segment(1)%normal_vel(io,3+jo,:)*fx%US%L_T_to_m_s, [(8.57, k=1,5)], thr=1.0e-12, &
                        more="the default supercritical flow")
  call dyed_channel_set_OBC_tracer_data(OBC, fx%G, fx%GV, fx%PF, st%Reg)
  call check(error, OBC%segment(1)%tr_Reg%ntseg, 2, more="no dye is set with more dyes than segments")
  call dyed_channel_OBC_end(dcs)
  call end_obc_state(fx, st)
end subroutine test_flow_defaults

!> Each of the dye tracers for the boundaries has the inflow concentration of 0.8 on the segment of its number and
!! zero on the others.  The names of the tracers follow the regional dyes, so that with one regional dye the first
!! of two boundary tracers is dye_02 and the second dye_03, and without the number of boundary tracers set the
!! number of dye tracers gives their number and they start from dye_01.  With no inflow concentration set, it is 1.
!! With more boundary dyes than segments, no dye is set on the segments.
subroutine test_dyed_obcs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry with the dyes
  real, allocatable, target :: dye(:,:,:,:) ! The dye concentrations [CU ~> conc]
  real :: inflow ! The inflow concentration [CU ~> conc]
  integer :: pass, n, m, jo, io
  integer, parameter :: ii(3) = [0, 8, 3] !< The i index of a face of each segment
  integer, parameter :: jj(3) = [3, 3, 2] !< The j index of a face of each segment
  character(len=6) :: name
  character(len=100) :: extra(3)

  do pass=1,4
    select case (pass)
      case (1) ; extra = [character(len=100) :: 'NUM_DYED_TRACERS = 2', 'NUM_DYE_TRACERS = 1', 'DYE_OBC_INFLOW = 0.8']
      case (2) ; extra = [character(len=100) :: 'NUM_DYE_TRACERS = 2', 'UNUSED_PARAMETER = 1', 'DYE_OBC_INFLOW = 0.8']
      case (3) ; extra = [character(len=100) :: 'NUM_DYE_TRACERS = 2', 'UNUSED_PARAMETER = 1', 'UNUSED_PARAMETER2 = 1']
      case default ; extra = [character(len=100) :: 'NUM_DYED_TRACERS = 4', 'UNUSED_PARAMETER = 1', &
                                                    'UNUSED_PARAMETER2 = 1']
    end select
    inflow = merge(0.8, 1.0, pass <= 2)
    call setup_obc_state(fx, st, "user_dyed_obcs", with_data(([character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 3', &
        'OBC_SEGMENT_001 = "I=0,J=N:0,SIMPLE"', 'OBC_SEGMENT_002 = "I=N,J=0:N,SIMPLE"', &
        'OBC_SEGMENT_003 = "J=2,I=0:N,SIMPLE"', extra])))
    OBC => st%cs%OBC
    io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
    call tracer_registry_init(fx%PF, Reg)
    allocate(dye(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke, 4), source=0.0)
    do m=1,4
      write(name, '("dye_",I2.2)') m
      call register_tracer(dye(:,:,:,m), Reg, fx%PF, fx%G%HI, fx%GV, name=name)
    enddo
    call dyed_obcs_set_OBC_data(OBC, fx%G, fx%GV, fx%PF, Reg)
    if (pass == 4) then
      do n=1,3
        call check(error, OBC%segment(n)%tr_Reg%ntseg, 2, more="no dye is set with more dyes than segments")
      enddo
    else
      do m=1,2
        write(name, '("dye_",I2.2)') m + merge(1, 0, pass == 1)
        call check(error, trim(OBC%segment(1)%tr_Reg%Tr(m+2)%name), trim(name), &
                   more="boundary dyes follow regional ones")
      enddo
      do m=1,2 ; do n=1,3
        call check_real(error, OBC%segment(n)%tr_Reg%Tr(m+2)%t(ii(n)+io, jj(n)+jo, 2), merge(inflow, 0.0, m == n), &
                        thr=0.0, more="the dye of a boundary is on its own segment only")
      enddo ; enddo
    endif
    call tracer_registry_end(Reg)
    deallocate(dye)
    call end_obc_state(fx, st)
  enddo
end subroutine test_dyed_obcs

!> The run_DOME case with the default parameters, as documented there.
subroutine test_DOME(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_DOME(error, "user_DOME", [character(len=100) :: 'UNUSED_DOME_PARAMETER = 0'], 300.0, 1.0/3.0, 1.0e-4, &
                -1.0, 100.0, 300.0)
end subroutine test_DOME

!> The run_DOME case with a dense water thickness of 200 m, a Richardson number of 1/2, a Coriolis parameter of the
!! inflow of -1.2e-4 s-1 (whose sign does not matter), a lightest density of 1030 kg m-3 (which only the
!! non-Boussinesq equations use), cells of 50 km along the boundary and the inner edge at 150 km.
subroutine test_DOME_params(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_DOME(error, "user_DOME_p", [character(len=100) :: 'DOME_INFLOW_THICKNESS = 200.0', &
                'DOME_INFLOW_RI_TRANS = 0.5', 'DOME_INFLOW_F = -1.2e-4', 'LIGHTEST_DENSITY = 1030.0'], &
                200.0, 0.5, -1.2e-4, 1030.0, 50.0, 150.0)
end subroutine test_DOME_params

!> The DOME inflow on a northern boundary has the dense water thickness D at the inner edge, the reduced gravity
!! g' = g drho / rho of the density range of 2 kg m-3, with rho the mean density rho_0 of the Boussinesq equations or
!! 1 kg m-3 more than the lightest density otherwise, and the deformation radius Rd = sqrt(g' D) / |f| with the
!! Coriolis parameter f of the inflow, with the nominal transport Q = -D sqrt(g' D) Rd / 2 of the inflow of Legg et al.
!! (2006), times rho in non-Boussinesq mode, where the transport is a mass transport.  The layers carry the integrals
!! of the profile of the constant shear Richardson number Ri, which add up to F Q with
!! F = 2 (1 - (ln(y) + 1) / y) / (Ri (2 - Ri)) + 2 ln(y) / (Ri (2 + Ri)) and y = (2 + Ri) / (2 - Ri), which for the
!! default Ri = 1/3 is y = 7/5 and F = 36/35, about 3% more than Q.  The transport through a cell is F Q times the
!! difference of the exponentials exp(-2 (x - x0) / Rd) at its edges, with the inner edge at x0, so that the sum of the
!! transport over the layers of the cells of the segment is F Q times the difference of the exponentials at the ends
!! of the segment.  The velocity in the layers is the one that follows from the constant Richardson number,
!! -sqrt(g' D) ln((2 + Ri (1 + 2 rc)) / (2 - Ri)) exp(-2 (x - x0) / Rd) with the relative position rc of the layer
!! center.  The first of the three dye tracers is 1 in the lower four layers and 0 in the top one, and the others are
!! zero.  There is no temperature or salinity, because the branch of the routine with them looks for as many dye
!! tracers as there are tracers in the registry, which includes them, and stops (#100).  The cells along the boundary
!! are dx wide, which is set by changing the longitudes of the shared grid if it is not 100 km.
subroutine run_DOME(error, tag, extra, D, Ri, f_in, rho_light, dx, x_in)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: tag      !< The name of the case
  character(len=*), intent(in) :: extra(:) !< Other parameters of the case
  real,             intent(in) :: D        !< The thickness of the dense water at the inner edge [m]
  real,             intent(in) :: Ri       !< The shear Richardson number [nondim]
  real,             intent(in) :: f_in     !< The Coriolis parameter of the inflow [s-1]
  real,             intent(in) :: rho_light !< The lightest density [kg m-3], or a negative value for rho_0
  real,             intent(in) :: dx       !< The width of the cells along the boundary [km]
  real,             intent(in) :: x_in     !< The position of the inner edge of the inflow [km]
  type(test_fixture_type), target :: fx
  type(obc_case) :: cs
  type(ocean_OBC_type), pointer :: OBC
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry
  type(thermo_var_ptrs) :: tv ! The thermodynamic variables, with no temperature or salinity
  type(shared_grid_copy) :: gc ! The copy of the shared grid
  real, allocatable, target :: tr(:,:,:,:) ! The dye tracers [CU ~> conc]
  real :: gp, Rd, Q, flux_mks, tot, rc, vk, xc, F, y ! The reduced gravity [m s-2], deformation radius [km],
        ! transport [m3 s-1 or kg s-1], transport conversion, sum, layer position [nondim], velocity [m s-1],
        ! the position of the face [km], the transport factor [nondim] and its argument [nondim]
  real :: rho_fac ! The density that multiplies the volume transport to give the transport [kg m-3 or 1]
  real :: m_per_ax ! The length of a unit of the axes [m axis-1]
  integer :: i, j, k, m, jo, io
  character(len=6) :: name

  call begin_case(fx, tag, ([character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 1', &
      'OBC_SEGMENT_001 = "J=5,I=N:0,SIMPLE"', 'DOME_INFLOW_LON = '//rstr(x_in), 'F_0 = 1.0e-4', &
      'DENSITY_RANGE = 2.0', extra]), cs)
  OBC => cs%OBC
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  allocate(tr(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5, 3), source=0.0)
  call tracer_registry_init(fx%PF, Reg)
  do m=1,3
    write(name, '("tr_D",I1)') m
    call register_tracer(tr(:,:,:,m), Reg, fx%PF, fx%G%HI, fx%GV, name=name)
  enddo
  call register_DOME_OBC(fx%PF, fx%US, OBC, Reg)
  call check(error, OBC%ntr, 3, more="the number of tracers of the registry is stored")
  call check(error, OBC%tracer_y_reservoirs_used(1), .true., more="the first tracer has a reservoir on the y faces")
  call check(error, OBC%tracer_y_reservoirs_used(2), .false., more="the second tracer has no reservoir")
  call check(error, OBC%tracer_x_reservoirs_used(1), .false., more="there are no reservoirs on the x faces")
  call save_shared_grid(fx, gc)
  m_per_ax = fx%G%grid_unit_to_L * fx%US%L_to_m
  do J=fx%G%JsdB,fx%G%JedB
    do I=fx%G%IsdB,fx%G%IedB ; fx%G%geoLonBu(I,J) = dx * 1.0e3 * (I-io) / m_per_ax ; enddo
    do i=fx%G%isd,fx%G%ied ; fx%G%geoLonCv(i,J) = dx * 1.0e3 * ((i-io) - 0.5) / m_per_ax ; enddo
  enddo
  call DOME_set_OBC_data(OBC, tv, fx%G, fx%GV, fx%US, fx%PF, Reg)
  call restore_shared_grid(fx, gc)

  if (fx%GV%Boussinesq) then
    rho_fac = 1.0
    gp = g_mks(fx) * 2.0 / (fx%GV%Rho0 * fx%US%R_to_kg_m3)
    flux_mks = fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T
  else
    ! The reduced gravity is based on the mean density of the layers, 1 kg m-3 above the lightest one, and the
    ! transport is a mass transport of that density times the volume transport.
    rho_fac = fx%GV%Rho0 * fx%US%R_to_kg_m3 + 1.0
    if (rho_light > 0.0) rho_fac = rho_light + 1.0
    gp = g_mks(fx) * 2.0 / rho_fac
    flux_mks = fx%GV%H_to_kg_m2 * fx%US%L_to_m**2 * fx%US%s_to_T
  endif
  Rd = 1.0e-3 * sqrt(D*gp) / abs(f_in)
  Q = -D * sqrt(D*gp) * 0.5 * (1.0e3*Rd) * rho_fac
  y = (2.0 + Ri) / (2.0 - Ri)
  F = 2.0 * (1.0 - (log(y) + 1.0) / y) / (Ri * (2.0 - Ri)) + 2.0 * log(y) / (Ri * (2.0 + Ri))
  tot = 0.0
  associate (seg => OBC%segment(1))
    do i=1,8
      xc = (i - 0.5) * dx
      call check_real(error, sum(seg%normal_trans(i+io,5+jo,:))*flux_mks, &
                      Q * F * (exp(-2.0*((i-1)*dx - x_in)/Rd) - exp(-2.0*(i*dx - x_in)/Rd)), &
                      rel=.true., thr=1.0e-10, more=tag//": the transport of the inflow in a cell")
      tot = tot + sum(seg%normal_trans(i+io,5+jo,:))*flux_mks
      do k=1,5
        rc = -1.0 + (k - 1) / 4.0
        vk = -sqrt(D*gp) * log((2.0 + Ri*(1.0 + 2.0*rc)) / (2.0 - Ri)) * exp(-2.0*(xc - x_in)/Rd)
        ! In the top layer rc = -1 and the logarithm is of 1, so the velocity is zero and is only known to a
        ! rounding error of the argument of the logarithm, so it is compared with an absolute tolerance there.
        call check_real(error, seg%normal_vel(i+io,5+jo,k)*fx%US%L_T_to_m_s, vk, rel=(k > 1), &
                        thr=merge(1.0e-10, 1.0e-10*sqrt(D*gp), k > 1), &
                        more=tag//": the velocity of the inflow follows the constant Richardson number profile")
      enddo
    enddo
    call check_real(error, tot, Q * F * (exp(2.0*x_in/Rd) - exp(-2.0*(8.0*dx - x_in)/Rd)), &
                    rel=.true., thr=1.0e-10, more=tag//": the total transport of the inflow is the documented one")
    call check(error, seg%tr_Reg%ntseg, 3, more="the three tracers are on the segment")
    call check(error, trim(seg%tr_Reg%Tr(1)%name), "tr_D1", more="the first dye is the first segment tracer")
    do k=1,5
      call check_real(error, seg%field(1)%buffer_src(3+io,5+jo,k), merge(1.0, 0.0, k >= 2), thr=0.0, &
                      more="the first dye of the inflow is in the lower layers")
    enddo
    call check(error, seg%tr_Reg%Tr(1)%is_initialized, .false., more="the first dye has its inflow from the buffer")
    call check(error, seg%tr_Reg%Tr(2)%is_initialized .and. seg%tr_Reg%Tr(3)%is_initialized, .true., &
               more="the other dyes have a set inflow value")
    call check_real(error, seg%tr_Reg%Tr(2)%t(3+io,5+jo,2), 0.0, thr=0.0, more="the second dye of the inflow is zero")
    call check_real(error, seg%tr_Reg%Tr(3)%t(3+io,5+jo,2), 0.0, thr=0.0, more="the third dye of the inflow is zero")
  end associate
  call tracer_registry_end(Reg)
  deallocate(tr)
  call end_case(fx, cs)
end subroutine run_DOME

!> The user configurations of the open boundaries that are switched on by their USE_..._OBC parameters are
!! registered by call_OBC_register and called by update_OBC_data, with the values that the configurations give
!! when they are called directly: the Kelvin wave at a quarter of its period (40 000 s) has zero SSH and the
!! normal velocity A exp(-f y / c) c / H at the western boundary, with y = 250 km, the shelf wave at time 0 has the
!! velocity of the western boundary of test_shelfwave, the tidal bay at a quarter of its period of 12 h has the SSH
!! 0.1 m and the velocity -Q / area at the eastern boundary, and the dyed channel at time 0 has the flow of 2.5 m s-1.
!! A second registration with the control structure that is set up changes nothing.  OBC_register_end only frees the
!! control structure of the Kelvin wave, and reads the control structure before it checks that it is associated
!! (#380), so it is only called with an associated one.
subroutine test_update_OBC_data(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC
  type(update_OBC_CS), pointer :: ucs => NULL(), ucs2 => NULL() ! The control structure of the boundary update
  real :: c, f, y, alpha, kk, ll, omega ! The wave speed [m s-1], Coriolis parameter [s-1], distance from the
                                        ! coast [m] or [km] and the shelf wave wavenumbers [km-1] and frequency [s-1]
  integer :: io, jo, n

  do n=1,4
    select case (n)
      case (1)
        call setup_obc_state(fx, st, "user_update_Kelvin", with_data([character(len=100) :: &
            'OBC_NUMBER_OF_SEGMENTS = 3', 'OBC_SEGMENT_001 = "I=0,J=N:0,SIMPLE"', &
            'OBC_SEGMENT_002 = "I=N,J=0:N,SIMPLE"', 'OBC_SEGMENT_003 = "J=2,I=0:N,SIMPLE"', &
            'KELVIN_WAVE_SSH_AMP = 0.8', 'KELVIN_WAVE_PERIOD = 40000.0', 'USE_KELVIN_WAVE_OBC = True']))
      case (2)
        call setup_obc_state(fx, st, "user_update_shelfwave", with_data([character(len=100) :: &
            'OBC_NUMBER_OF_SEGMENTS = 4', 'OBC_SEGMENT_001 = "I=0,J=N:0,FLATHER"', &
            'OBC_SEGMENT_002 = "I=N,J=0:N,FLATHER"', 'OBC_SEGMENT_003 = "J=4,I=N:0,FLATHER"', &
            'OBC_SEGMENT_004 = "J=2,I=0:N,FLATHER"', 'SHELFWAVE_AMPLITUDE = 0.2', 'SHELFWAVE_X_WAVELENGTH = 400.0', &
            'SHELFWAVE_Y_LENGTH_SCALE = 100.0', 'F_0 = 1.0e-4', 'USE_SHELFWAVE_OBC = True']))
      case (3)
        call setup_obc_state(fx, st, "user_update_tidal_bay", with_data([character(len=100) :: &
            'OBC_NUMBER_OF_SEGMENTS = 1', 'OBC_SEGMENT_001 = "I=N,J=0:N,FLATHER"', 'TIDAL_BAY_FLOW = 3.0e6', &
            'TIDAL_BAY_PERIOD = 43200.0', 'TIDAL_BAY_SSH_ANOM = 0.1', 'USE_TIDAL_BAY_OBC = True']))
      case default
        call setup_obc_state(fx, st, "user_update_dyed_channel", with_data([character(len=100) :: &
            'OBC_NUMBER_OF_SEGMENTS = 4', 'OBC_SEGMENT_001 = "I=0,J=N:0,SIMPLE"', &
            'OBC_SEGMENT_002 = "I=N,J=0:N,SIMPLE"', 'OBC_SEGMENT_003 = "J=2,I=0:N,SIMPLE"', &
            'OBC_SEGMENT_004 = "J=4,I=N:0,SIMPLE"', 'CHANNEL_MEAN_FLOW = 2.0', 'CHANNEL_TIDAL_AMP = 0.5', &
            'CHANNEL_FLOW_FREQUENCY = 2.0e-5', 'NUM_DYE_TRACERS = 2', 'USE_DYED_CHANNEL_OBC = True']))
    end select
    OBC => st%cs%OBC
    io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
    call call_OBC_register(fx%G, fx%GV, fx%US, fx%PF, ucs, OBC, st%Reg)
    call check(error, associated(ucs), .true., more="the control structure of the boundary update is allocated")
    ucs2 => ucs
    call call_OBC_register(fx%G, fx%GV, fx%US, fx%PF, ucs, OBC, st%Reg)
    call check(error, associated(ucs, ucs2), .true., more="a second registration keeps the control structure")
    select case (n)
      case (1)
        c = sqrt(g_mks(fx) * 1000.0) ; f = 1.0e-4 ; y = 250.0e3
        call update_OBC_data(OBC, fx%G, fx%GV, fx%US, st%tv, st%h, ucs, set_time(10000))
        call check_real(error, OBC%segment(1)%SSH(io,3+jo)*fx%US%Z_to_m, 0.0, thr=1.0e-12, &
                        more="the Kelvin wave has no SSH at a quarter of its period")
        call check_real(error, OBC%segment(1)%normal_vel_bt(io,3+jo)*fx%US%L_T_to_m_s, &
                        0.8*exp(-f*y/c)*c/1000.0, thr=1.0e-12, more="the Kelvin wave velocity from the boundary update")
      case (2)
        alpha = 1.0/100.0 ; kk = pi/600.0 ; ll = 2.0*pi/400.0 ; y = 250.0
        omega = 2.0 * alpha * 1.0e-4 * ll / (kk**2 + alpha**2 + ll**2)
        call update_OBC_data(OBC, fx%G, fx%GV, fx%US, st%tv, st%h, ucs, set_time(0))
        call check_real(error, OBC%segment(1)%normal_vel_bt(io,3+jo)*fx%US%L_T_to_m_s, &
                        0.2 * exp(-alpha*y) * (alpha*sin(kk*y) + kk*cos(kk*y)) / kk, thr=1.0e-9, &
                        more="the shelf wave velocity from the boundary update")
      case (3)
        call update_OBC_data(OBC, fx%G, fx%GV, fx%US, st%tv, st%h, ucs, set_time(10800))
        call check_real(error, OBC%segment(1)%SSH(8+io,3+jo)*fx%US%Z_to_m, 0.1, thr=1.0e-12, &
                        more="the tidal bay SSH from the boundary update")
        call check_real(error, OBC%segment(1)%normal_vel_bt(8+io,3+jo)*fx%US%L_T_to_m_s, -3.0e6/6.0e8, thr=1.0e-12, &
                        more="the tidal bay velocity from the boundary update")
      case default
        call update_OBC_data(OBC, fx%G, fx%GV, fx%US, st%tv, st%h, ucs, set_time(0))
        call check_real(error, OBC%segment(2)%normal_vel_bt(8+io,3+jo)*fx%US%L_T_to_m_s, 2.5, thr=1.0e-12, &
                        more="the dyed channel flow from the boundary update")
    end select
    call OBC_register_end(ucs)
    call end_obc_state(fx, st)
  enddo
end subroutine test_update_OBC_data

!> With OBC_VALUE_UPDATE_BUG = False, the boundary update sets the segment data that are given by value, so that the
!! velocity of a western segment with U=value:0.3 becomes 0.3 m s-1 in each layer and in the barotropic velocity, and
!! its transport is 0.3 m s-1 times the 200 m thickness of the layers and the 100 km width of the face.  With the
!! default value of OBC_VALUE_UPDATE_BUG, the velocity is left as it was.  With OBC_USER_CONFIG = "Kelvin" and the
!! Kelvin wave switched on, the user configuration sets the data and the update of the data is skipped, so that the
!! velocity is that of the wave (see test_update_OBC_data).
subroutine test_update_values(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_state), target :: st
  type(ocean_OBC_type), pointer :: OBC
  type(update_OBC_CS), pointer :: ucs => NULL() ! The control structure of the boundary update
  real :: vel, c, flux_mks ! The expected velocity [m s-1], the wave speed [m s-1] and the transport conversion
                           ! [m3 s-1 H-1 L-2 T ~> 1]
  character(len=100) :: extra(3) ! The parameters of each case
  integer :: io, jo, n, k

  do n=1,3
    select case (n)
      case (1) ; extra = [character(len=100) :: 'OBC_VALUE_UPDATE_BUG = False', 'UNUSED_PARAMETER = 1', &
                                                'UNUSED_PARAMETER2 = 1']
      case (2) ; extra = [character(len=100) :: 'UNUSED_PARAMETER = 1', 'UNUSED_PARAMETER2 = 1', &
                                                'UNUSED_PARAMETER3 = 1']
      case default ; extra = [character(len=100) :: 'OBC_VALUE_UPDATE_BUG = False', 'OBC_USER_CONFIG = "Kelvin"', &
                                                    'USE_KELVIN_WAVE_OBC = True']
    end select
    call setup_obc_state(fx, st, "user_update_values", ([character(len=100) :: 'OBC_TEMP_SALT_NEEDED_BUG = True', &
        'OBC_NUMBER_OF_SEGMENTS = 1', 'OBC_SEGMENT_001 = "I=0,J=N:0,SIMPLE"', 'OBC_SEGMENT_001_DATA = "U=value:0.3"', &
        'KELVIN_WAVE_SSH_AMP = 0.8', 'KELVIN_WAVE_PERIOD = 40000.0', extra]))
    OBC => st%cs%OBC
    io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
    flux_mks = fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T
    call call_OBC_register(fx%G, fx%GV, fx%US, fx%PF, ucs, OBC, st%Reg)
    OBC%segment(1)%normal_vel(:,:,:) = unset * fx%US%m_s_to_L_T
    OBC%segment(1)%normal_vel_bt(:,:) = unset * fx%US%m_s_to_L_T
    call update_OBC_data(OBC, fx%G, fx%GV, fx%US, st%tv, st%h, ucs, set_time(10000))
    c = sqrt(g_mks(fx) * 1000.0)
    select case (n)
      case (1) ; vel = 0.3
      case (2) ; vel = unset
      case default ; vel = 0.8*exp(-1.0e-4*250.0e3/c)*c/1000.0
    end select
    call check_real_array(error, OBC%segment(1)%normal_vel(io,3+jo,:)*fx%US%L_T_to_m_s, [(vel, k=1,5)], &
                          thr=1.0e-12, more="the segment velocity after the boundary update, case "//to_string(n))
    call check_real(error, OBC%segment(1)%normal_vel_bt(io,3+jo)*fx%US%L_T_to_m_s, vel, thr=1.0e-12, &
                    more="the barotropic velocity of the segment after the boundary update, case "//to_string(n))
    if (n == 1) &
      call check_real_array(error, OBC%segment(1)%normal_trans(io,3+jo,:)*flux_mks, [(0.3*200.0*1.0e5, k=1,5)], &
                            thr=1.0e-6, more="the transport of the segment data given by value")
    call OBC_register_end(ucs)
    call end_obc_state(fx, st)
  enddo
end subroutine test_update_values

!> The DOME configuration is for one segment, so that with two segments the routine warns and returns, and the
!! boundary transports and velocities that were there are left as they were.
subroutine test_DOME_two_segments(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(obc_case) :: cs
  type(ocean_OBC_type), pointer :: OBC
  type(tracer_registry_type), pointer :: Reg => NULL() ! The tracer registry
  type(thermo_var_ptrs) :: tv ! The thermodynamic variables, with no temperature or salinity
  integer :: io, jo

  call begin_case(fx, "user_DOME2", [character(len=100) :: 'OBC_NUMBER_OF_SEGMENTS = 2', &
      'OBC_SEGMENT_001 = "J=5,I=N:0,SIMPLE"', 'OBC_SEGMENT_002 = "I=0,J=N:0,SIMPLE"', 'DOME_INFLOW_LON = 300.0', &
      'F_0 = 1.0e-4', 'DENSITY_RANGE = 2.0'], cs)
  OBC => cs%OBC
  io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
  call tracer_registry_init(fx%PF, Reg)
  OBC%segment(1)%normal_trans(:,:,:) = unset * fx%GV%m_to_H * fx%US%m_to_L**2 * fx%US%T_to_s
  OBC%segment(1)%normal_vel(:,:,:) = unset * fx%US%m_s_to_L_T
  call DOME_set_OBC_data(OBC, tv, fx%G, fx%GV, fx%US, fx%PF, Reg)
  call check_real(error, OBC%segment(1)%normal_vel(3+io,5+jo,2)*fx%US%L_T_to_m_s, unset, thr=1.0e-12, &
                  more="the velocity of the first segment is not set with two segments")
  call check_real(error, OBC%segment(1)%normal_trans(3+io,5+jo,2)*fx%US%L_to_m**2*fx%US%s_to_T*fx%GV%H_to_m, &
                  unset, thr=1.0e-12, more="the transport of the first segment is not set with two segments")
  call tracer_registry_end(Reg)
  call end_case(fx, cs)
end subroutine test_DOME_two_segments

end module MOM_user_OBC_tests
