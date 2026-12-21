! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the initialization of the ice shelf thickness, boundary conditions, flow, basal friction and ice stiffness,
!! in MOM_ice_shelf_initialize and user_shelf_init.
!!
!! The grid is the 400 km by 300 km grid of the test fixture, with 4 by 3 cells of 100 km, so that the centers
!! of the cells are at x = 50, 150, 250 and 350 km and the faces at x = 0, 100, 200, 300 and 400 km.
!! The fields that are read from files are written by the tests.  The tests set up and compare in MKS units, so that
!! they run with dimensional rescaling to check the unit conversions.
module MOM_ice_shelf_initialize_tests

use MOM_grid, only : ocean_grid_type
use MOM_ice_shelf_initialize, only : initialize_ice_thickness, initialize_ice_shelf_boundary_channel
use MOM_ice_shelf_initialize, only : initialize_ice_flow_from_file, initialize_ice_shelf_boundary_from_file
use MOM_ice_shelf_initialize, only : initialize_ice_C_basal_friction, initialize_ice_AGlen
use MOM_ice_shelf_test_utils, only : write_T_file, write_TB_file
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail, remove_files
use MOM_time_manager, only : time_type, set_time
use testdrive, only : error_type, new_unittest, unittest_type
use user_shelf_init, only : USER_initialize_shelf_mass, USER_update_shelf_mass, user_ice_shelf_CS

implicit none ; private

public :: collect_tests, collect_channel_bdry_tests

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("channel shelf thickness", test_channel_thickness), &
    new_unittest("shelf thickness from a file", test_thickness_file), &
    new_unittest("channel boundary conditions", test_boundary_channel), &
    new_unittest("flow and boundary conditions from files", test_flow_files), &
    new_unittest("basal friction and ice stiffness", test_friction_stiffness), &
    new_unittest("user shelf thickness", test_user_shelf), &
    new_unittest("channel shelf thickness on a rotated grid", test_rotated_thickness) ]
end subroutine collect_tests

!> Collect the test of the positions of the channel boundary conditions, which fails until #111 is fixed
subroutine collect_channel_bdry_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("channel boundary conditions on the edges of the domain (#111)", &
                         test_boundary_channel_positions) ]
end subroutine collect_channel_bdry_tests

!> The channel shelf is flat at the minimum thickness within FLAT_SHELF_WIDTH of the edge, and thickens as the square of
!! the distance from there over SHELF_SLOPE_SCALE, up to the maximum thickness.  With an edge at 250 km, a flat
!! width of 100 km (so that the slope starts at 150 km), a slope scale of 200 km, a minimum of 100 m and a maximum of
!! 500 m, the first cell (at 50 km) has 100 + 400 ((150 - 50)/200)^2 = 200 m, and the second (at 150 km, the end of
!! the slope) and third have 100 m.  The edge cuts the third cell at 250 km, which is half way across it, so that half
!! the cell is covered (a mask of 2), the fourth cell is empty and the cell to the west of the domain has the
!! inflow mask of 3.  The routine assumes that the cells that it fills are numbered from 1 in the global domain, but
!! the grid of the ice shelf has offsets of the indices so that they start at 1 at the first cell of the data domain,
!! so the test sets the offsets of the grid to zero for the time of the call.
subroutine test_channel_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:), a(:,:), m(:,:), mm(:,:) ! Thickness, area, masks of the shelf
  real :: hexp(3) ! The expected thicknesses [m]
  integer :: i, j, n, ioff, joff

  call test_fixture_init(fx, "iinit_channel", [character(len=60) :: 'ICE_PROFILE_CONFIG = "CHANNEL"', &
      'SHELF_MAX_DRAFT = 500.0', 'SHELF_MIN_DRAFT = 100.0', 'FLAT_SHELF_WIDTH = 100.0', &
      'SHELF_SLOPE_SCALE = 200.0', 'SHELF_EDGE_POS_0 = 250.0'])
  allocate(h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), a(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
  allocate(m(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), mm(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
  hexp(:) = [200.0, 100.0, 100.0]
  ioff = fx%G%idg_offset ; joff = fx%G%jdg_offset
  fx%G%idg_offset = 0 ; fx%G%jdg_offset = 0
  call initialize_ice_thickness(h, a, m, mm, fx%G, fx%G, fx%US, fx%PF)
  fx%G%idg_offset = ioff ; fx%G%jdg_offset = joff
  do j=fx%G%jsc,fx%G%jec
    do n=1,3
      i = fx%G%isc + n - 1
      call check_real(error, h(i,j)*fx%US%Z_to_m, hexp(n), thr=1e-9, rel=.true., more="channel: thickness of the cell")
      call check_real(error, a(i,j)/fx%G%areaT(i,j), merge(1.0, 0.5, n < 3), thr=1e-12, &
                      more="channel: fraction of the cell that is covered")
      call check_real(error, m(i,j), merge(1.0, 2.0, n < 3), more="channel: shelf mask of the cell")
    enddo
    call check_real(error, h(fx%G%iec,j), 0.0, more="channel: no thickness beyond the edge")
    call check_real(error, a(fx%G%iec,j), 0.0, more="channel: no area beyond the edge")
    call check_real(error, m(fx%G%iec,j), 0.0, more="channel: no mask beyond the edge")
    call check_real(error, m(fx%G%isc-1,j), 3.0, more="channel: the cell upstream of the domain is an inflow")
  enddo
  call test_fixture_end(fx)
end subroutine test_channel_thickness

!> The thickness from a file, with the cell area of the shelf, gives the mask: 1 where the shelf fills the cell
!! (also for the larger area of 1.5 times the cell, which is limited to the cell area), 2 where it partly does
!! and 0 where there is none.  The melt mask of the file is used if there is one, and is 1 everywhere if there is
!! none (the third pass, whose file has only the thickness and area).  The files have no h_mask: one that is in the
!! file is read by initialize_ice_thickness_from_file, but then replaced by the mask from the area in every cell of
!! the computational domain, so that an inflow mask of 3 in the file is lost.  Whether the mask of the file or the
!! area is meant to win is not clear from the code (the read and its WARNING suggest the file), so it is not tested.
!! With the
!! side stress length of 140 km, the cells whose centers are further east have their thickness reduced by
!! exp(-(x - 140)/5) with x in km, which for the second cell at 150 km is 300 exp(-2) = 40.6 m, still above
!! the 25 m below which the shelf is removed (in units of the thickness of the model, which makes this depend on
!! the units), and 300 exp(-22) for the third, which is removed.
subroutine test_thickness_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:), a(:,:), m(:,:), mm(:,:), data(:,:,:) ! Thickness, area, masks and the fields of the file
  real :: frac(4), melt(4), mask(3) ! The area fractions and melt masks in the file, and the expected shelf masks
  character(len=60) :: stress_line ! The line of MOM_input text for the side stress length
  real :: udh ! The expected thickness after the decay from the side stress [m]
  integer :: i, j, n, pass

  frac(:) = [1.5, 1.0, 0.5, 0.0] ; melt(:) = [1.0, 0.0, 1.0, 1.0] ; mask(:) = [1.0, 1.0, 2.0]
  do pass=1,3
    stress_line = 'LEN_SIDE_STRESS = 0.0'
    if (pass == 2) stress_line = 'LEN_SIDE_STRESS = 140.0'
    call remove_files([character(len=40) :: "iinit_file_thick.nc"])
    call test_fixture_init(fx, "iinit_file", ([character(len=60) :: 'ICE_PROFILE_CONFIG = "FILE"', &
        'ICE_THICKNESS_FILE = "iinit_file_thick.nc"', stress_line]))
    allocate(h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), a(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    allocate(m(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), mm(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    allocate(data(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,3), source=0.0)
    do n=1,4
      data(fx%G%isc+n-1,:,1) = 300.0
      data(fx%G%isc+n-1,:,2) = frac(n) * fx%G%areaT(fx%G%isc+n-1,fx%G%jsc) * fx%US%L_to_m**2
      data(fx%G%isc+n-1,:,3) = melt(n)
    enddo
    if (pass == 3) then
      call write_T_file(fx, "iinit_file_thick.nc", ["h_shelf     ", "area_shelf_h"], data(:,:,1:2))
    else
      call write_T_file(fx, "iinit_file_thick.nc", ["h_shelf     ", "area_shelf_h", "melt_mask   "], data)
    endif
    mm(:,:) = -1.0
    call initialize_ice_thickness(h, a, m, mm, fx%G, fx%G, fx%US, fx%PF)
    j = fx%G%jsc + 1
    if (pass == 3) then
      do n=1,4
        i = fx%G%isc + n - 1
        call check_real(error, mm(i,j), 1.0, &
                        more="file: without a melt mask in the file, the shelf can melt everywhere")
      enddo
      call check_real(error, m(fx%G%isc+2,j), 2.0, more="file: without a melt mask, the mask still comes from the area")
    elseif (pass == 1) then
      do n=1,3
        i = fx%G%isc + n - 1
        call check_real(error, h(i,j)*fx%US%Z_to_m, 300.0, thr=1e-9, rel=.true., &
          more="file: thickness is as in the file")
        call check_real(error, m(i,j), mask(n), more="file: the mask comes from the area of the shelf")
      enddo
      call check_real(error, a(fx%G%isc,j), fx%G%areaT(fx%G%isc,j), thr=1e-12*fx%G%areaT(fx%G%isc,j), &
                      more="file: an area larger than the cell is limited to the cell")
      call check_real(error, a(fx%G%isc+2,j)/fx%G%areaT(fx%G%isc,j), 0.5, thr=1e-12, &
        more="file: area of a partial cell")
      call check_real(error, m(fx%G%iec,j), 0.0, more="file: the mask is 0 without shelf")
      call check_real(error, mm(fx%G%isc+1,j), 0.0, more="file: the melt mask comes from the file")
      call check_real(error, mm(fx%G%isc,j), 1.0, more="file: the melt mask of a cell that can melt")
    else
      call check_real(error, h(fx%G%isc,j)*fx%US%Z_to_m, 300.0, thr=1e-9, rel=.true., &
                      more="side stress: thickness upstream of the length is unchanged")
      ! A production bug in initialize_ice_thickness (src/ice_shelf/MOM_ice_shelf_initialize.F90, near line 181,
      ! marked ### there): the reduced thickness is compared with 25 in the units of the thickness of the model, not
      ! with 25 m, so that the cell is removed if the thickness in m is below 25 in those units, and what is
      ! expected here depends on the rescaling of the thickness.  This pins that behavior.
      udh = 300.0*exp(-2.0)
      if (udh*fx%US%m_to_Z <= 25.0) udh = 0.0
      call check_real(error, h(fx%G%isc+1,j)*fx%US%Z_to_m, udh, thr=1e-9, rel=.true., &
                      more="side stress: thickness decays beyond the length")
      call check_real(error, h(fx%G%isc+2,j), 0.0, more="side stress: thin shelf is removed")
      call check_real(error, a(fx%G%isc+2,j), 0.0, more="side stress: area of the removed shelf")
      call check_real(error, m(fx%G%isc+2,j), 0.0, more="side stress: mask of the removed shelf")
    endif
    deallocate(h, a, m, mm, data)
    call test_fixture_end(fx)
  enddo
  call remove_files([character(len=40) :: "iinit_file_thick.nc"])
end subroutine test_thickness_file

!> The channel boundary conditions mark one cell of each row at the west boundary as an inflow (mask of 3), with the
!! boundary thickness of a shelf cell next to it, put the inflow condition (a u-face mask of 5) on one node of each row
!! near the west boundary, with the inflow velocity of the profile 1 - 16 (y/L - 1/2)^4 times the speed of 1e-5 m s-1
!! (1 - 16 / 1296 = 0.98765 for y = 100 or 200 km of the 300 km channel and 0 for y = 300 km), put a calving front
!! (a u-face mask of 2) on a node of each row near the east boundary, and hold the flow at the side walls (v-face masks
!! of 0 on a row of nodes near the south and on the north edge).  With LEN_SIDE_STRESS = 150 km the side walls of the
!! cells whose centers are east of 150 km are stress free in place of no flow: a v-face mask of 1 at the south and 3 at
!! the north.  The routine puts the inflow cell and node and the south masks one cell inside the domain and the
!! calving front one node west of the east edge (issue #111), so only where they are relative to each other, and the
!! values, are checked here; collect_channel_bdry_tests checks the positions that #111 expects, and fails until it is
!! fixed.  The thickness of the shelf increases by 10 m per cell to the east, so that the boundary thickness shows
!! which cell it comes from.
subroutine test_boundary_channel(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  call check_boundary_channel(error, .false.)
end subroutine test_boundary_channel

!> The channel boundary conditions at the nodes and cells that #111 expects: the inflow cell is the cell upstream of
!! the domain (isc-1), with its own thickness as the boundary thickness, the inflow node is the west edge (I = isc-1),
!! the calving front is the east edge (I = iec), and the south no-flow masks are on the south edge row (J = jsc-1).
!! This fails until #111 is fixed.
subroutine test_boundary_channel_positions(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  call check_boundary_channel(error, .true.)
end subroutine test_boundary_channel_positions

!> Set up and check the channel boundary conditions, for test_boundary_channel and test_boundary_channel_positions
subroutine check_boundary_channel(error, positions)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical,                       intent(in)  :: positions !< If true, check the positions that #111 expects,
                                                          !! otherwise only the relative positions and the values
  type(test_fixture_type), target :: fx ! The model setup
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  real, allocatable :: ufm(:,:), vfm(:,:), ufl(:,:), vfl(:,:), ub(:,:), vb(:,:), us(:,:), vs(:,:) ! Fields at faces
  real, allocatable :: hb(:,:), hm(:,:), hs(:,:) ! Thickness at the boundary, shelf mask, shelf thickness
  real :: prof ! The expected inflow profile [nondim]
  real :: y ! The latitude of a node [km]
  integer :: i, j, n, pass, nin, iin, ncf, icf, jsouth, nrow
  character(len=60) :: stress_line ! The line of MOM_input text for the side stress length

  do pass=1,2
    stress_line = 'LEN_SIDE_STRESS = 0.0'
    if (pass == 2) stress_line = 'LEN_SIDE_STRESS = 150.0'
    call test_fixture_init(fx, "iinit_bdry", [character(len=60) :: 'INPUT_VEL_ICE_SHELF = 1.0e-5', &
        'INPUT_THICK_ICE_SHELF = 400.0', stress_line])
    G => fx%G
    allocate(ufm(G%IsdB:G%IedB,G%JsdB:G%JedB), vfm(G%IsdB:G%IedB,G%JsdB:G%JedB), ub(G%IsdB:G%IedB,G%JsdB:G%JedB), &
             source=-1.0)
    allocate(vb(G%IsdB:G%IedB,G%JsdB:G%JedB), us(G%IsdB:G%IedB,G%JsdB:G%JedB), vs(G%IsdB:G%IedB,G%JsdB:G%JedB), &
             source=0.0)
    allocate(ufl(G%IsdB:G%IedB,G%jsd:G%jed), vfl(G%isd:G%ied,G%JsdB:G%JedB), source=0.0)
    allocate(hb(G%isd:G%ied,G%jsd:G%jed), hm(G%isd:G%ied,G%jsd:G%jed), hs(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    do i=G%isd,G%ied ; hs(i,:) = (300.0 + 10.0*real(i - G%isc)) * fx%US%m_to_Z ; enddo
    call initialize_ice_shelf_boundary_channel(ufm, vfm, ufl, vfl, ub, vb, us, vs, hb, hm, hs, G, fx%US, fx%PF)
    do j=G%jsc,G%jec
      ! The inflow cell of the row.
      nin = 0 ; iin = G%isd
      do i=G%isd,G%ied ; if (hm(i,j) == 3.0) then ; nin = nin + 1 ; iin = i ; endif ; enddo
      if (positions) then
        call check(error, iin, G%isc-1, more="channel boundary (#111): the inflow cell is upstream of the domain")
        call check_real(error, hb(G%isc-1,j)*fx%US%Z_to_m, 290.0, thr=1e-12, rel=.true., &
                        more="channel boundary (#111): the inflow thickness is that of the cell upstream")
      else
        call check(error, nin, 1, more="channel boundary: one inflow cell in each row")
        call check(error, (iin >= G%isc-1) .and. (iin <= G%isc), &
                   more="channel boundary: the inflow cell is at the west boundary")
        call check(error, (abs(hb(iin,j)*fx%US%Z_to_m - (290.0 + 10.0*real(iin - G%isc))) < 1.0e-9) .or. &
                          (abs(hb(iin,j)*fx%US%Z_to_m - (300.0 + 10.0*real(iin - G%isc))) < 1.0e-9), &
                   more="channel boundary: the inflow thickness is that of the inflow cell or of the cell upstream")
        do i=G%isd,G%ied ; if (i /= iin) then
          call check_real(error, hb(i,j), 0.0, more="channel boundary: no boundary thickness away from the inflow")
        endif ; enddo
      endif
    enddo
    ! The inflow node and the calving front of each row of nodes J, which is at y = 100 (J - JscB) km.  The rows of
    ! the side walls have the wall condition instead.
    nrow = 0
    do J=G%JscB,G%JecB
      y = 100.0 * real(J - G%JscB)
      prof = 1.0 - 16.0*(y/300.0 - 0.5)**4
      nin = 0 ; iin = G%IsdB ; ncf = 0 ; icf = G%IsdB
      do I=G%IsdB,G%IedB
        if (ufm(I,J) == 5.0) then ; nin = nin + 1 ; iin = I ; endif
        if (ufm(I,J) == 2.0) then ; ncf = ncf + 1 ; icf = I ; endif
      enddo
      if (positions) then
        if ((J >= G%jsc) .and. (J < G%jec)) then
          call check(error, iin, G%IscB, more="channel boundary (#111): the inflow node is the west edge")
          call check(error, icf, G%IecB, more="channel boundary (#111): the calving front is the east edge")
          call check_real(error, ub(G%IscB,J)*fx%US%L_T_to_m_s, 1.0e-5*prof, thr=1e-12*1.0e-5, &
                          more="channel boundary (#111): the inflow speed at the west edge")
        endif
      elseif (nin > 0) then
        nrow = nrow + 1
        call check(error, nin, 1, more="channel boundary: one inflow node in a row")
        call check(error, (iin >= G%IscB) .and. (iin <= G%IscB+1), &
                   more="channel boundary: the inflow node is at the west boundary")
        call check(error, ncf, 1, more="channel boundary: one calving front node in a row with an inflow")
        call check(error, (icf >= G%IecB-1) .and. (icf <= G%IecB) .and. (icf > iin), &
                   more="channel boundary: the calving front is at the east boundary")
        call check_real(error, ub(iin,J)*fx%US%L_T_to_m_s, 1.0e-5*prof, thr=1e-12*1.0e-5, &
                        more="channel boundary: the inflow speed has the profile across the channel")
      endif
    enddo
    if (.not. positions) call check(error, nrow >= 1, more="channel boundary: there is a row with an inflow")
    ! The side walls, at the v-faces of the cells.  The south wall is the southernmost row of v-faces that the
    ! routine sets (the edge row JscB once #111 is fixed, and JscB+2 now).
    jsouth = G%JscB
    if (.not. positions) then
      do J=G%JscB+2,G%JscB,-1 ; if (vfm(G%isc,J) /= -1.0) jsouth = J ; enddo
      call check(error, vfm(G%isc,jsouth) /= -1.0, more="channel boundary: there is a south wall")
    endif
    do n=1,4
      i = G%isc + n - 1
      if (pass == 1) then
        call check_real(error, vfm(i,G%JecB), 0.0, more="channel boundary: no flow through the north wall")
        call check_real(error, vfm(i,jsouth), 0.0, more="channel boundary: no flow through the south wall")
      else
        call check_real(error, vfm(i,G%JecB), merge(0.0, 3.0, n <= 2), &
                        more="channel boundary: the north wall is stress free beyond LEN_SIDE_STRESS")
        call check_real(error, vfm(i,jsouth), merge(0.0, 1.0, n <= 2), &
                        more="channel boundary: the south wall is stress free beyond LEN_SIDE_STRESS")
      endif
    enddo
    deallocate(ufm, vfm, ufl, vfl, ub, vb, us, vs, hb, hm, hs)
    call test_fixture_end(fx)
  enddo
end subroutine check_boundary_channel

!> The velocities and bed elevation that are read from files are given back on the grid: the velocity of the
!! file at the nodes of the grid, the bed depth in m and the grounded fraction.  The boundary conditions read from a
!! file are the masks and boundary values at the nodes, and where the mask of the shelf is 3 the boundary
!! thickness is the thickness of the shelf.  The fields of the files are simple functions of the index, so that
!! that the values are the same as those written.
subroutine test_flow_files(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  real, allocatable :: bed(:,:), fl(:,:), us(:,:), vs(:,:) ! The bed, float condition and velocities
  real, allocatable :: tdat(:,:,:), bdat(:,:,:), hdat(:,:,:) ! The fields at tracer points and nodes of the files
  real, allocatable :: ufm(:,:), vfm(:,:), ub(:,:), vb(:,:), um(:,:), vm(:,:) ! Masks and values at nodes
  real, allocatable :: hb(:,:), hm(:,:), hs(:,:) ! Boundary thickness, shelf mask and thickness
  integer :: i, j

  call remove_files([character(len=40) :: "iinit_flow_bc.nc", &
                    "iinit_flow_bed.nc", &
                    "iinit_flow_thick.nc", &
                    "iinit_flow_vel.nc"])
  call test_fixture_init(fx, "iinit_flow", [character(len=60) :: 'ICE_VELOCITY_FILE = "iinit_flow_vel.nc"', &
      'BED_TOPO_FILE = "iinit_flow_bed.nc"', 'ICE_SHELF_BC_FILE = "iinit_flow_bc.nc"', &
      'ICE_THICKNESS_FILE = "iinit_flow_thick.nc"'])
  G => fx%G
  allocate(tdat(G%isd:G%ied,G%jsd:G%jed,2), hdat(G%isd:G%ied,G%jsd:G%jed,1), source=0.0)
  allocate(bdat(G%IsdB:G%IedB,G%JsdB:G%JedB,6), source=0.0)
  do j=G%jsd,G%jed ; do i=G%isd,G%ied
    tdat(i,j,1) = 500.0 + 10.0*real(i - G%isc)
    tdat(i,j,2) = 0.25*real(i - G%isc)
    hdat(i,j,1) = merge(3.0, 1.0, i == G%isc+1)
  enddo ; enddo
  do j=G%JsdB,G%JedB ; do i=G%IsdB,G%IedB
    bdat(i,j,1) = 1.0e-5*real(i - G%isc + 1)
    bdat(i,j,2) = -2.0e-5*real(j - G%jsc + 1)
    bdat(i,j,3) = real(mod(i - G%isc + 4, 3) + 2)
    bdat(i,j,4) = real(mod(j - G%jsc + 4, 3))
    bdat(i,j,5) = 3.0e-6 * real(i - G%isc + 1)
    bdat(i,j,6) = 4.0e-6 * real(j - G%jsc + 1)
  enddo ; enddo
  call write_TB_file(fx, "iinit_flow_vel.nc", ["float_frac"], tdat(:,:,2:2), ["u_shelf", "v_shelf"], bdat(:,:,1:2))
  call write_T_file(fx, "iinit_flow_bed.nc", ["depth"], tdat(:,:,1:1))
  call write_TB_file(fx, "iinit_flow_bc.nc", [character(len=1) ::], tdat(:,:,1:0), &
                     ["ufacemask", "vfacemask", "umask    ", "vmask    ", "ubdry_val", "vbdry_val"], bdat)
  call write_T_file(fx, "iinit_flow_thick.nc", ["h_mask"], hdat)
  allocate(bed(G%isd:G%ied,G%jsd:G%jed), fl(G%isd:G%ied,G%jsd:G%jed), source=0.0)
  allocate(us(G%IsdB:G%IedB,G%JsdB:G%JedB), vs(G%IsdB:G%IedB,G%JsdB:G%JedB), source=0.0)
  call initialize_ice_flow_from_file(bed, us, vs, fl, G, fx%US, fx%PF)
  do j=G%jsc,G%jec
    call check_real(error, bed(G%isc+2,j)*fx%US%Z_to_m, 520.0, thr=1e-9, rel=.true., more="flow file: bed depth in m")
    call check_real(error, fl(G%isc+2,j), 0.5, thr=1e-12, more="flow file: the floating fraction")
  enddo
  do j=G%JscB,G%JecB ; do i=G%IscB,G%IecB
    call check_real(error, us(i,j)*fx%US%L_T_to_m_s, 1.0e-5*real(i - G%isc + 1), thr=1e-12, rel=.true., &
                    more="flow file: the zonal velocity at the node in m s-1")
    call check_real(error, vs(i,j)*fx%US%L_T_to_m_s, -2.0e-5*real(j - G%jsc + 1), thr=1e-12, rel=.true., &
                    more="flow file: the meridional velocity at the node in m s-1")
  enddo ; enddo

  allocate(ufm(G%IsdB:G%IedB,G%JsdB:G%JedB), vfm(G%IsdB:G%IedB,G%JsdB:G%JedB), ub(G%IsdB:G%IedB,G%JsdB:G%JedB), &
           vb(G%IsdB:G%IedB,G%JsdB:G%JedB), um(G%IsdB:G%IedB,G%JsdB:G%JedB), &
           vm(G%IsdB:G%IedB,G%JsdB:G%JedB), source=0.0)
  allocate(hb(G%isd:G%ied,G%jsd:G%jed), hm(G%isd:G%ied,G%jsd:G%jed), hs(G%isd:G%ied,G%jsd:G%jed), source=0.0)
  do i=G%isd,G%ied ; hs(i,:) = (100.0 + real(i))*fx%US%m_to_Z ; enddo
  call initialize_ice_shelf_boundary_from_file(ufm, vfm, ub, vb, um, vm, hb, hm, hs, G, fx%US, fx%PF)
  do j=G%JscB,G%JecB ; do i=G%IscB,G%IecB
    call check_real(error, ufm(i,j), bdat(i,j,1), more="boundary file: the u-face mask of the file")
    call check_real(error, vfm(i,j), bdat(i,j,2), more="boundary file: the v-face mask of the file")
    call check_real(error, um(i,j), bdat(i,j,3), more="boundary file: the u mask of the file")
    call check_real(error, vm(i,j), bdat(i,j,4), more="boundary file: the v mask of the file")
    call check_real(error, ub(i,j)*fx%US%L_T_to_m_s, 3.0e-6*real(i - G%isc + 1), thr=1e-12, rel=.true., &
                    more="boundary file: the zonal velocity at the boundary in m s-1")
    call check_real(error, vb(i,j)*fx%US%L_T_to_m_s, 4.0e-6*real(j - G%jsc + 1), thr=1e-12, rel=.true., &
                    more="boundary file: the meridional velocity at the boundary in m s-1")
  enddo ; enddo
  do j=G%jsc,G%jec
    call check_real(error, hm(G%isc+1,j), 3.0, more="boundary file: the shelf mask of the file")
    call check_real(error, hb(G%isc+1,j)*fx%US%Z_to_m, 100.0 + real(G%isc+1), thr=1e-12, rel=.true., &
                    more="boundary file: the boundary thickness is the shelf thickness where the mask is 3")
    call check_real(error, hb(G%isc,j), 0.0, more="boundary file: no boundary thickness elsewhere")
  enddo
  call test_fixture_end(fx)
  call remove_files([character(len=40) :: "iinit_flow_bc.nc", &
                    "iinit_flow_bed.nc", &
                    "iinit_flow_thick.nc", &
                    "iinit_flow_vel.nc"])
end subroutine test_flow_files

!> The basal friction coefficient is the constant of the parameter file (in Pa), or from a file.  The ice stiffness
!! is a constant (in Pa-3 s-1), or from a file, which if the viscosity is from observations is a viscosity in
!! Pa s with a conversion of units.
subroutine test_friction_stiffness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(ocean_grid_type), pointer :: G => NULL() ! The grid
  real, allocatable :: c(:,:), a(:,:), tdat(:,:,:) ! The friction, stiffness and the fields of the files
  character(len=40) :: visc ! How the ice viscosity is found
  integer :: i, j, pass

  do pass=1,2
    if (pass == 1) then
      call remove_files([character(len=40) :: "iinit_prop_aglen.nc", "iinit_prop_fric.nc"])
      call test_fixture_init(fx, "iinit_prop1", [character(len=60) :: 'ICE_BASAL_FRICTION_CONFIG = "CONSTANT"', &
          'BASAL_FRICTION_COEFF = 2.0e8', 'ICE_A_GLEN_CONFIG = "CONSTANT"', 'A_GLEN = 1.5e-25'])
    else
      call test_fixture_init(fx, "iinit_prop2", [character(len=60) :: 'ICE_BASAL_FRICTION_CONFIG = "FILE"', &
          'BASAL_FRICTION_FILE = "iinit_prop_fric.nc"', 'ICE_A_GLEN_CONFIG = "FILE"', &
          'ICE_STIFFNESS_FILE = "iinit_prop_aglen.nc"'])
    endif
    G => fx%G
    allocate(c(G%isd:G%ied,G%jsd:G%jed), a(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    allocate(tdat(G%isd:G%ied,G%jsd:G%jed,1), source=0.0)
    do j=G%jsd,G%jed ; do i=G%isd,G%ied ; tdat(i,j,1) = 1.0e6 + 1.0e5*real(i) ; enddo ; enddo
    if (pass == 2) then
      call write_T_file(fx, "iinit_prop_fric.nc", ["tau_b_beta"], tdat)
      call write_T_file(fx, "iinit_prop_aglen.nc", ["A_GLEN"], tdat)
    endif
    visc = "MODEL"
    call initialize_ice_C_basal_friction(c, G, fx%US, fx%PF)
    call initialize_ice_AGlen(a, visc, G, fx%US, fx%PF)
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      if (pass == 1) then
        call check_real(error, c(i,j)*fx%US%RLZ_T2_to_Pa, 2.0e8, thr=1e-9, rel=.true., &
                        more="friction: constant coefficient in Pa")
        call check_real(error, a(i,j), 1.5e-25, thr=1e-9, rel=.true., more="stiffness: constant")
      else
        call check_real(error, c(i,j)*fx%US%RLZ_T2_to_Pa, tdat(i,j,1), thr=1e-9, rel=.true., &
                        more="friction: coefficient from the file in Pa")
        call check_real(error, a(i,j), tdat(i,j,1), thr=1e-9, rel=.true., more="stiffness: from the file, unscaled")
      endif
    enddo ; enddo
    if (pass == 2) then
      visc = "OBS"
      call initialize_ice_AGlen(a, visc, G, fx%US, fx%PF)
      do j=G%jsc,G%jec ; do i=G%isc,G%iec
        call check_real(error, a(i,j)*fx%US%RL2_T2_to_Pa*fx%US%T_to_s, tdat(i,j,1), thr=1e-9, rel=.true., &
                        more="stiffness: from the file as an observed viscosity in Pa s")
      enddo ; enddo
    endif
    deallocate(c, a, tdat)
    call test_fixture_end(fx)
  enddo
  call remove_files([character(len=40) :: "iinit_prop_aglen.nc", "iinit_prop_fric.nc"])
end subroutine test_friction_stiffness

!> With rotate_index, initialize_ice_thickness sets up the shelf on the unrotated grid G_in and rotates the fields
!! onto G by the number of quarter turns.  Two turns keep the shape of the 4 by 3 grid of the fixture, so that the grid
!! of the fixture can be both, and the fields after two turns are those of the unrotated call reversed in both
!! directions over the data domain (including the inflow mask of 3 in the halo).  The melt mask, which the channel
!! does not set, is 1 everywhere.  The flag that selects the rotation is a local variable with an initial value, so
!! that it is implicitly saved and stays true for a later call without rotate_index, which then dereferences the
!! absent number of turns (#267), so this test passes rotate_index = .false. in its other calls.  As for
!! the channel, the offsets of the grid are set to zero for the calls.
subroutine test_rotated_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h0(:,:), a0(:,:), m0(:,:), mm0(:,:) ! Thickness, area and masks of the unrotated shelf
  real, allocatable :: h(:,:), a(:,:), m(:,:), mm(:,:) ! Thickness, area and masks of the rotated shelf
  integer :: i, j, ir, jr, ioff, joff, isd, ied, jsd, jed

  call test_fixture_init(fx, "iinit_rot", [character(len=60) :: 'ICE_PROFILE_CONFIG = "CHANNEL"', &
      'SHELF_MAX_DRAFT = 500.0', 'SHELF_MIN_DRAFT = 100.0', 'FLAT_SHELF_WIDTH = 100.0', &
      'SHELF_SLOPE_SCALE = 200.0', 'SHELF_EDGE_POS_0 = 250.0'])
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  allocate(h0(isd:ied,jsd:jed), a0(isd:ied,jsd:jed), m0(isd:ied,jsd:jed), mm0(isd:ied,jsd:jed), source=0.0)
  allocate(h(isd:ied,jsd:jed), a(isd:ied,jsd:jed), m(isd:ied,jsd:jed), mm(isd:ied,jsd:jed), source=0.0)
  ioff = fx%G%idg_offset ; joff = fx%G%jdg_offset
  fx%G%idg_offset = 0 ; fx%G%jdg_offset = 0
  call initialize_ice_thickness(h0, a0, m0, mm0, fx%G, fx%G, fx%US, fx%PF, rotate_index=.false.)
  mm(:,:) = -1.0
  call initialize_ice_thickness(h, a, m, mm, fx%G, fx%G, fx%US, fx%PF, rotate_index=.true., turns=2)
  ! Reset the saved flag of the rotation (#267) for the calls of any later test.
  call initialize_ice_thickness(h0, a0, m0, mm0, fx%G, fx%G, fx%US, fx%PF, rotate_index=.false.)
  fx%G%idg_offset = ioff ; fx%G%jdg_offset = joff
  call check(error, any(m0(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) == 2.0), &
             more="rotated: the unrotated shelf has a partly covered cell")
  do j=jsd,jed ; do i=isd,ied
    ir = isd + ied - i ; jr = jsd + jed - j
    call check_real(error, h(ir,jr), h0(i,j), more="rotated: the thickness is rotated by two turns")
    call check_real(error, a(ir,jr), a0(i,j), more="rotated: the area is rotated by two turns")
    call check_real(error, m(ir,jr), m0(i,j), more="rotated: the shelf mask is rotated by two turns")
    call check_real(error, mm(ir,jr), 1.0, more="rotated: the melt mask is 1 everywhere")
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_rotated_thickness

!> The shelf of the user configuration is the same as the channel: an edge at 250 km with the thickness 200, 100
!! and 100 m in the first three cells (see test_channel_thickness), and a mass per unit area that is the ocean density
!! of 1035 kg m-3 times the thickness, as in the code.  Moving the edge by the speed of 100 km per day for one day takes
!! the edge to 350 km, which gives 1 for the first three cells and a mask of 2 and an area of half the cell for the
!! fourth, and moves the start of the slope to 250 km, so that the thicknesses are 500 m (the maximum, at 200 km from
!! the start of the slope), 100 + 400 (100/200)^2 = 200 m, 100 m and 100 m, with masses of 1035 kg m-3 times those.
!! If this is not a new run, nothing but the inflow mask changes.  As for the channel, the offsets of the grid are set
!! to zero for the calls.
subroutine test_user_shelf(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(user_ice_shelf_CS), pointer :: CS => NULL() ! The control structure of the user shelf
  real, allocatable :: mass(:,:), h(:,:), a(:,:), m(:,:) ! The mass, thickness, area and mask
  real :: hexp(3) ! The expected thicknesses [m]
  real :: hmove(4) ! The expected thicknesses after the edge moved [m]
  integer :: i, j, n, ioff, joff

  call test_fixture_init(fx, "iinit_user", [character(len=60) :: 'ICE_PROFILE_CONFIG = "USER"', &
      'SHELF_MAX_DRAFT = 500.0', 'SHELF_MIN_DRAFT = 100.0', 'FLAT_SHELF_WIDTH = 100.0', &
      'SHELF_SLOPE_SCALE = 200.0', 'SHELF_EDGE_POS_0 = 250.0', 'SHELF_SPEED = 100.0'])
  allocate(mass(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
  allocate(a(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), m(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
  hexp(:) = [200.0, 100.0, 100.0]
  ioff = fx%G%idg_offset ; joff = fx%G%jdg_offset
  fx%G%idg_offset = 0 ; fx%G%jdg_offset = 0
  call USER_initialize_shelf_mass(mass, a, h, m, fx%G, fx%US, CS, fx%PF, .true.)
  do j=fx%G%jsc,fx%G%jec ; do n=1,3
    i = fx%G%isc + n - 1
    call check_real(error, h(i,j)*fx%US%Z_to_m, hexp(n), thr=1e-9, rel=.true., more="user shelf: thickness")
    call check_real(error, mass(i,j)*fx%US%RZ_to_kg_m2, 1035.0*hexp(n), thr=1e-9, rel=.true., &
                    more="user shelf: the mass is the ocean density times the thickness")
    call check_real(error, m(i,j), merge(1.0, 2.0, n < 3), more="user shelf: the mask of the cell")
  enddo ; enddo
  call check_real(error, m(fx%G%isc-1,fx%G%jsc), 3.0, more="user shelf: the inflow mask upstream of the domain")
  call USER_update_shelf_mass(mass, a, h, m, fx%G, CS, set_time(86400, 0), .true.)
  j = fx%G%jsc
  call check_real(error, m(fx%G%isc+2,j), 1.0, more="user shelf: the third cell is covered after the edge moved")
  call check_real(error, m(fx%G%iec,j), 2.0, more="user shelf: the fourth cell is partly covered after the edge moved")
  call check_real(error, a(fx%G%iec,j)/fx%G%areaT(fx%G%iec,j), 0.5, thr=1e-12, &
                  more="user shelf: the covered fraction of the fourth cell after the edge moved")
  hmove(:) = [500.0, 200.0, 100.0, 100.0]
  do j=fx%G%jsc,fx%G%jec ; do n=1,4
    i = fx%G%isc + n - 1
    call check_real(error, h(i,j)*fx%US%Z_to_m, hmove(n), thr=1e-9, rel=.true., &
                    more="user shelf: the thickness after the slope moved with the edge")
    call check_real(error, mass(i,j)*fx%US%RZ_to_kg_m2, 1035.0*hmove(n), thr=1e-9, rel=.true., &
                    more="user shelf: the mass after the slope moved with the edge")
  enddo ; enddo
  j = fx%G%jsc
  h(:,:) = 7.0
  call USER_update_shelf_mass(mass, a, h, m, fx%G, CS, set_time(0, 0), .false.)
  call check_real(error, h(fx%G%isc,j), 7.0, more="user shelf: the thickness is left alone if not a new run")
  fx%G%idg_offset = ioff ; fx%G%jdg_offset = joff
  call test_fixture_end(fx)
end subroutine test_user_shelf

end module MOM_ice_shelf_initialize_tests
