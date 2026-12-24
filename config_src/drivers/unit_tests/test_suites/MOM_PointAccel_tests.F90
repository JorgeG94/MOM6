! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the files that document the accelerations in a column where velocities are truncated.
!!
!! The routines write text files.  The tests read them back and compare the numbers in each line with the quantities
!! that were given, in MKS units, which also checks the rescaling of each term.  Most numbers are written with
!! 4 significant digits, so each is compared to a relative tolerance of 1e-3.  Every field differs from one
!! horizontal point to the next by more than that, so the checks also tell which neighbouring point each line is
!! taken from.  Any files left by an earlier run are deleted at the start of the test, because the files are opened
!! for appending.  Known bugs in the reports are checked as the reports should be, so those checks fail until the
!! bugs are fixed, and their messages give the number of the issue.
module MOM_PointAccel_tests

use MOM_get_input, only : directories
use MOM_PointAccel, only : write_u_accel, write_v_accel, PointAccel_init, PointAccel_CS
use MOM_time_manager, only : set_calendar_type, NOLEAP
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, fail, remove_file, remove_files, to_string
use MOM_variables, only : ocean_internal_state, accel_diag_ptrs, cont_diag_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

integer, parameter :: max_lines = 400 !< The most lines read from a file
integer, parameter :: line_len = 600 !< The longest line read from a file
real, parameter :: dt_s = 600.0 !< The time step used for the tests [s]
real, parameter :: tol = 1.0e-3 !< The relative tolerance for numbers that are written with 4 significant digits
                                !! (a rounding error of up to 5e-4 of the number) [nondim]
real, parameter :: norm_thr = 6.0e-7 !< The absolute tolerance for the normalized terms, which are written with
                                !! 6 decimal places (F10.6) and so have a rounding error of up to 5e-7, whatever their
                                !! size.  Most of them are much larger than 5e-4, so the relative tolerance is larger,
                                !! but this lets the smaller ones, and those that should be 0, be compared [nondim]

!> The state that the truncation reports use
type :: column_state
  real, allocatable :: u(:,:,:), v(:,:,:) !< Velocities [L T-1 ~> m s-1]
  real, allocatable :: u_av(:,:,:), v_av(:,:,:) !< Time mean velocities [L T-1 ~> m s-1]
  real, allocatable :: u_prev(:,:,:), v_prev(:,:,:) !< Previous velocities [L T-1 ~> m s-1]
  real, allocatable :: T(:,:,:), S(:,:,:) !< Temperature [C ~> degC] and salinity [S ~> ppt]
  real, allocatable :: h(:,:,:) !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: a(:,:,:), hv(:,:,:) !< Coupling coefficients [H T-1 ~> m s-1] and thicknesses [H]
  real, allocatable :: av(:,:,:), hvv(:,:,:) !< Coupling coefficients [H T-1 ~> m s-1] and thicknesses [H]
  real, allocatable :: uh(:,:,:), vh(:,:,:) !< Transports [H L2 T-1 ~> m3 s-1]
  real, allocatable :: CAu(:,:,:), PFu(:,:,:), diffu(:,:,:), KEu(:,:,:), rvxv(:,:,:) !< u-accelerations [L T-2]
  real, allocatable :: duv(:,:,:) !< The u-acceleration by vertical viscosity [L T-2 ~> m s-2]
  real, allocatable :: duo(:,:,:) !< Other changes of u [L T-1 ~> m s-1]
  real, allocatable :: CAv(:,:,:), PFv(:,:,:), diffv(:,:,:), KEv(:,:,:), rvxu(:,:,:) !< v-accelerations [L T-2]
  real, allocatable :: dvv(:,:,:) !< The v-acceleration by vertical viscosity [L T-2 ~> m s-2]
  real, allocatable :: dvo(:,:,:) !< Other changes of v [L T-1 ~> m s-1]
  real, allocatable :: ubt(:,:,:), vbt(:,:,:) !< Barotropic accelerations [L T-2 ~> m s-2]
end type column_state

contains

!> Collect the tests of the truncation reports
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
      new_unittest("u-accelerations with all terms", test_u_full), &
      new_unittest("v-accelerations with all terms", test_v_full), &
      new_unittest("minimal terms and the full column", test_minimal), &
      new_unittest("the layer selection and the normalizing velocity change", test_selection), &
      new_unittest("the normalized KEv line without gradKEu (bug #148)", test_kev_without_keu), &
      new_unittest("limits on the number of columns", test_limits) ]
end subroutine collect_tests

!> Read the lines of a text file, returning the number of lines
subroutine read_lines(name, lines, n)
  character(len=*), intent(in) :: name !< The file name
  character(len=line_len), intent(out) :: lines(max_lines) !< The lines of the file
  integer, intent(out) :: n !< The number of lines

  integer :: unit, ios ! A unit number and an I/O status

  n = 0 ; lines(:) = ""
  open(newunit=unit, file=name, status='old', action='read', iostat=ios)
  if (ios /= 0) return
  do
    if (n >= max_lines) exit
    read(unit, '(a)', iostat=ios) lines(n+1)
    if (ios /= 0) exit
    n = n + 1
  enddo
  close(unit)
end subroutine read_lines

!> Return the index of the nth line that starts with a label, after any leading spaces, or 0 if there is none
integer function find_line(lines, n, label, nth)
  character(len=line_len), intent(in) :: lines(max_lines) !< The lines of the file
  integer, intent(in) :: n !< The number of lines
  character(len=*), intent(in) :: label !< The text that starts the line
  integer, intent(in) :: nth !< Which of the matching lines to find
  integer :: i, count ! A line index and the number found

  find_line = 0 ; count = 0
  do i=1,n
    if (index(adjustl(lines(i)), label) == 1) then
      count = count + 1
      if (count == nth) then ; find_line = i ; return ; endif
    endif
  enddo
end function find_line

!> Return the number of lines that start with a label, after any leading spaces
integer function count_lines(lines, n, label)
  character(len=line_len), intent(in) :: lines(max_lines) !< The lines of the file
  integer, intent(in) :: n !< The number of lines
  character(len=*), intent(in) :: label !< The text that starts the lines
  integer :: i ! A line index

  count_lines = 0
  do i=1,n ; if (index(adjustl(lines(i)), label) == 1) count_lines = count_lines + 1 ; enddo
end function count_lines

!> Return true if the nth report header, which is the nth line that starts with "Time", contains a piece of text
logical function header_has(lines, n, nth, text)
  character(len=line_len), intent(in) :: lines(max_lines) !< The lines of the file
  integer, intent(in) :: n !< The number of lines
  integer, intent(in) :: nth !< Which of the reports to look at
  character(len=*), intent(in) :: text !< The text to look for
  integer :: k ! A line index

  header_has = .false.
  k = find_line(lines, n, "Time", nth)
  ! A missing header is a clean failure, rather than a reference to lines(0).
  if (k > 0) header_has = (index(lines(k), text) > 0)
end function header_has

!> Return the number of blank-separated items in a piece of text
integer function count_items(txt)
  character(len=*), intent(in) :: txt !< The text
  integer :: c ! A character index

  count_items = 0
  do c=1,len_trim(txt)
    if (txt(c:c) /= " ") then
      if (c == 1) then ; count_items = count_items + 1
      elseif (txt(c-1:c-1) == " ") then ; count_items = count_items + 1 ; endif
    endif
  enddo
end function count_items

!> The numbers in a piece of a report must match the expected values to the precision that they are written.
!! Each number is compared to its own relative precision, which catches an error in a small element of a line
!! that has a large element.  A line that is missing, has the wrong number of values or has any value that
!! differs is reported as one failure.
subroutine check_text(error, txt, found, expect, more, abs_thr)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  character(len=*), intent(in) :: txt !< The text that has the numbers, after their label
  logical, intent(in) :: found !< True if the labeled text was found in the report
  real, intent(in) :: expect(:) !< The expected numbers [various]
  character(len=*), intent(in) :: more !< The description of the numbers, used in any failure message
  real, optional, intent(in) :: abs_thr !< An absolute tolerance, used where it is larger than the relative
                                        !! tolerance [various]
  ! Local variables
  real :: vals(size(expect)) ! The numbers read from the text [various]
  real :: thr ! The tolerance for an element [various]
  integer :: m, nv, ios ! An element index, the number of values in the text and an I/O status
  integer :: nbad, mbad ! The number of values that differ, and the index of the first of them

  if (.not.found) then
    call fail(error, "A line of the report is missing", more) ; return
  endif
  nv = count_items(txt)
  if (nv /= size(expect)) then
    call fail(error, "A line of the report has "//to_string(nv)//" values in place of "//to_string(size(expect)), &
              more, "read: "//trim(txt))
    return
  endif
  read(txt, *, iostat=ios) vals(:)
  if (ios /= 0) then
    call fail(error, "The values in a line of the report could not be read", more, "read: "//trim(txt))
    return
  endif
  nbad = 0 ; mbad = 0
  do m=1,size(expect)
    thr = tol*abs(expect(m))
    if (present(abs_thr)) thr = max(thr, abs_thr)
    ! A NaN in either value fails, as any comparison with a NaN is false.
    if (.not.(abs(vals(m) - expect(m)) <= thr)) then
      nbad = nbad + 1 ; if (mbad == 0) mbad = m
    endif
  enddo
  if (nbad > 0) &
    call fail(error, to_string(nbad)//" of the "//to_string(size(expect))//" values in a line of the report differ", &
              more//": element "//to_string(mbad)//" is "//to_string(vals(mbad))//" in place of "// &
              to_string(expect(mbad)), "read: "//trim(txt))
end subroutine check_text

!> The numbers on the nth line that starts with a label must match the expected values to the precision that is
!! written
subroutine check_line(error, lines, n, label, nth, expect, more, abs_thr)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  character(len=line_len), intent(in) :: lines(max_lines) !< The lines of the file
  integer, intent(in) :: n !< The number of lines
  character(len=*), intent(in) :: label !< The text that starts the line
  integer, intent(in) :: nth !< Which of the matching lines to read
  real, intent(in) :: expect(:) !< The expected numbers [various]
  character(len=*), intent(in) :: more !< The description of the line
  real, optional, intent(in) :: abs_thr !< An absolute tolerance, used where it is larger than the relative
                                        !! tolerance [various]
  ! Local variables
  character(len=line_len) :: txt ! The text of the line after the label
  integer :: k ! A line index

  txt = ""
  k = find_line(lines, n, label, nth)
  if (k > 0) then
    txt = adjustl(lines(k))
    txt = txt(len(label)+1:)
  endif
  call check_text(error, txt, k > 0, expect, more, abs_thr)
end subroutine check_line

!> A factor that differs at each horizontal point, by 1% from one point to the next in i and by 0.4% in j.  Every
!! field is multiplied by it, so that a line taken from the wrong neighbour differs by more than the precision of
!! the reports (a difference of 0.15% might be hidden by the rounding and the tolerance).
real function hfac(i, j)
  integer, intent(in) :: i !< The zonal index
  integer, intent(in) :: j !< The meridional index

  hfac = 1.0 + (0.01*real(i) + 0.004*real(j))
end function hfac

!> Set up arrays that give distinct values to every term and point, in MKS units multiplied by the internal scale
!! factors.  In layers 2 and 4 the velocities are larger than 1 m s-1 and in the other layers they are smaller,
!! as are all the time mean velocities.  The u-velocity is eastward in layer 2 and westward in layer 4, and the
!! v-velocity is southward in layer 2 and northward in layer 4.
subroutine fill_state(fx, st)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(column_state), intent(inout) :: st !< The state to set up
  integer :: i, j, k, nz, isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB
  real :: p ! The layer or interface number [nondim]
  real :: f ! The factor that differs at each horizontal point [nondim]
  real :: u0, v0 ! The velocities of a layer before the horizontal factor [m s-1]
  real :: vel ! The scaling of velocities [L s T-1 m-1 ~> 1]
  real :: acc ! The scaling of accelerations [L s2 T-2 m-1 ~> 1]
  real :: thk ! The scaling of thicknesses [H m-1 ~> 1] or [H m2 kg-1 ~> 1]
  real :: trans ! The scaling of transports [H L2 s T-1 m-3 ~> 1] or [H L2 s T-1 m-3 ~> kg m-3]

  nz = fx%GV%ke
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB
  vel = fx%US%m_s_to_L_T ; acc = fx%US%m_s_to_L_T*fx%US%T_to_s ; thk = fx%GV%m_to_H
  trans = fx%GV%m_to_H * fx%US%m_to_L**2 * fx%US%T_to_s
  allocate(st%u(IsdB:IedB,jsd:jed,nz), st%u_av(IsdB:IedB,jsd:jed,nz), st%u_prev(IsdB:IedB,jsd:jed,nz))
  allocate(st%v(isd:ied,JsdB:JedB,nz), st%v_av(isd:ied,JsdB:JedB,nz), st%v_prev(isd:ied,JsdB:JedB,nz))
  allocate(st%T(isd:ied,jsd:jed,nz), st%S(isd:ied,jsd:jed,nz), st%h(isd:ied,jsd:jed,nz))
  allocate(st%a(IsdB:IedB,jsd:jed,nz+1), st%hv(IsdB:IedB,jsd:jed,nz))
  allocate(st%av(isd:ied,JsdB:JedB,nz+1), st%hvv(isd:ied,JsdB:JedB,nz))
  allocate(st%uh(IsdB:IedB,jsd:jed,nz), st%vh(isd:ied,JsdB:JedB,nz))
  allocate(st%CAu(IsdB:IedB,jsd:jed,nz), st%PFu(IsdB:IedB,jsd:jed,nz), st%diffu(IsdB:IedB,jsd:jed,nz))
  allocate(st%KEu(IsdB:IedB,jsd:jed,nz), st%rvxv(IsdB:IedB,jsd:jed,nz), st%duv(IsdB:IedB,jsd:jed,nz))
  allocate(st%duo(IsdB:IedB,jsd:jed,nz), st%ubt(IsdB:IedB,jsd:jed,nz))
  allocate(st%CAv(isd:ied,JsdB:JedB,nz), st%PFv(isd:ied,JsdB:JedB,nz), st%diffv(isd:ied,JsdB:JedB,nz))
  allocate(st%KEv(isd:ied,JsdB:JedB,nz), st%rvxu(isd:ied,JsdB:JedB,nz), st%dvv(isd:ied,JsdB:JedB,nz))
  allocate(st%dvo(isd:ied,JsdB:JedB,nz), st%vbt(isd:ied,JsdB:JedB,nz))
  do k=1,nz
    p = real(k)
    ! Layers 2 and 4 have large velocities and the rest are small, so the layer range is 2 to 4.  Even with the
    ! horizontal factor, which is at most 1.11, the small velocities and time mean velocities are below 1 m s-1.
    u0 = 0.1*p ; v0 = 0.1*p
    if (k == 2) then ; u0 = 1.5 ; v0 = -2.0 ; endif
    if (k == 4) then ; u0 = -1.5 ; v0 = 2.0 ; endif
    do j=jsd,jed ; do I=IsdB,IedB
      f = hfac(I, j)
      st%u(I,j,k) = (f*u0) * vel
      st%u_av(I,j,k) = (f*(0.1 + 0.1*p)) * vel ; st%u_prev(I,j,k) = (f*(0.25 + 0.5*p)) * vel
      st%hv(I,j,k) = (f*(8.0 + p)) * thk
      st%uh(I,j,k) = (f*(1.0 + p)) * trans
      st%CAu(I,j,k) = (f*1.0e-4*p) * acc ; st%PFu(I,j,k) = (-f*3.0e-4*p) * acc
      st%diffu(I,j,k) = (f*5.0e-5*p) * acc ; st%KEu(I,j,k) = (f*7.0e-5*p) * acc
      st%rvxv(I,j,k) = (f*3.0e-5*p) * acc ; st%duv(I,j,k) = (f*9.0e-5*p) * acc
      st%duo(I,j,k) = (f*2.0e-3*p) * vel ; st%ubt(I,j,k) = (f*6.0e-5*p) * acc
    enddo ; enddo
    do J=JsdB,JedB ; do i=isd,ied
      f = hfac(i, J)
      st%v(i,J,k) = (f*v0) * vel
      st%v_av(i,J,k) = (f*(0.05 + 0.1*p)) * vel ; st%v_prev(i,J,k) = (f*(0.75 + 0.0625*p)) * vel
      st%hvv(i,J,k) = (f*(9.0 + p)) * thk
      st%vh(i,J,k) = (f*(2.0 + p)) * trans
      st%CAv(i,J,k) = (f*2.0e-4*p) * acc ; st%PFv(i,J,k) = (f*4.0e-4*p) * acc
      st%diffv(i,J,k) = (f*6.0e-5*p) * acc ; st%KEv(i,J,k) = (f*8.0e-5*p) * acc
      st%rvxu(i,J,k) = (f*4.0e-5*p) * acc ; st%dvv(i,J,k) = (f*1.0e-4*p) * acc
      st%dvo(i,J,k) = (f*3.0e-3*p) * vel ; st%vbt(i,J,k) = (f*7.0e-5*p) * acc
    enddo ; enddo
    do j=jsd,jed ; do i=isd,ied
      f = hfac(i, j)
      st%T(i,j,k) = (f*(10.0 + p)) * fx%US%degC_to_C ; st%S(i,j,k) = (f*(30.0 + 0.5*p)) * fx%US%ppt_to_S
      st%h(i,j,k) = (f*(10.0 + p)) * thk
    enddo ; enddo
  enddo
  do K=1,nz+1
    p = real(K)
    do j=jsd,jed ; do I=IsdB,IedB
      st%a(I,j,K) = (hfac(I, j)*0.01*p) * fx%GV%m_to_H * fx%US%T_to_s
    enddo ; enddo
    do J=JsdB,JedB ; do i=isd,ied
      st%av(i,J,K) = (hfac(i, J)*0.02*p) * fx%GV%m_to_H * fx%US%T_to_s
    enddo ; enddo
  enddo
  ! The layer 3 is massless on both sides of the u-point at (isc,jsc+1) and of the v-point at (isc,jsc)
  st%h(fx%G%isc:fx%G%isc+1,fx%G%jsc:fx%G%jsc+1,3) = 0.0
end subroutine fill_state

!> Set the pointers of the internal state and the accelerations to the arrays of the state
subroutine point_to_state(st, MIS, ADp, CDp, with_prev, all_terms)
  type(column_state), target, intent(inout) :: st !< The state to point to
  type(ocean_internal_state), intent(inout) :: MIS !< The internal state
  type(accel_diag_ptrs), intent(inout) :: ADp !< The accelerations
  type(cont_diag_ptrs), intent(inout) :: CDp !< The continuity diagnostics
  logical, intent(in) :: with_prev !< If true, include the previous velocities
  logical, intent(in) :: all_terms !< If true, include all optional terms

  MIS%u => st%u ; MIS%v => st%v ; MIS%h => st%h
  MIS%u_av => st%u_av ; MIS%v_av => st%v_av
  ADp%CAu => st%CAu ; ADp%PFu => st%PFu ; ADp%diffu => st%diffu
  ADp%CAv => st%CAv ; ADp%PFv => st%PFv ; ADp%diffv => st%diffv
  CDp%uh => st%uh ; CDp%vh => st%vh
  if (with_prev) then ; MIS%u_prev => st%u_prev ; MIS%v_prev => st%v_prev ; endif
  if (all_terms) then
    MIS%T => st%T ; MIS%S => st%S ; MIS%u_accel_bt => st%ubt ; MIS%v_accel_bt => st%vbt
    ADp%gradKEu => st%KEu ; ADp%rv_x_v => st%rvxv ; ADp%du_dt_visc => st%duv ; ADp%du_other => st%duo
    ADp%gradKEv => st%KEv ; ADp%rv_x_u => st%rvxu ; ADp%dv_dt_visc => st%dvv ; ADp%dv_other => st%dvo
  endif
end subroutine point_to_state

!> Simple estimates of the heights of the interfaces in a column, from its bottom depth and the sum of the
!! thicknesses of the layers below, which are converted to m.
subroutine interface_heights(fx, st, i, j, e)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(column_state), intent(in) :: st !< The state with the thicknesses
  integer, intent(in) :: i !< The zonal index of the column
  integer, intent(in) :: j !< The meridional index of the column
  real, intent(out) :: e(:) !< The interface heights, with one more than the number of layers [m]
  integer :: K ! An interface index

  e(fx%GV%ke+1) = -fx%US%Z_to_m * (fx%G%bathyT(i,j) + fx%G%Z_ref)
  do K=fx%GV%ke,1,-1 ; e(K) = e(K+1) + fx%GV%H_to_m * st%h(i,j,K) ; enddo
end subroutine interface_heights

!> The stress times the time step, as written in the reports, for a stress of 1e-4 Pa, in [m2 s-1] in Boussinesq
!! mode, where it is divided by the reference density, or otherwise [kg m-1 s-1]
real function stress_line(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  if (fx%GV%Boussinesq) then
    stress_line = 1.0e-4 * dt_s / (fx%GV%Rho0 * fx%US%R_to_kg_m3)
  else
    stress_line = 1.0e-4 * dt_s
  endif
end function stress_line

!> All of the terms of a u-column report, with the previous velocity, are written for the layers with large
!! velocities that have mass, and each line is taken from the point that it is labeled with.
subroutine test_u_full(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(column_state), target :: st ! The arrays that are reported
  type(ocean_internal_state) :: MIS ! The pointers to the model state
  type(accel_diag_ptrs) :: ADp ! The accelerations
  type(cont_diag_ptrs) :: CDp ! The continuity terms
  type(directories) :: dirs ! The output directory
  type(PointAccel_CS), pointer :: CS => NULL() ! The control structure
  character(len=line_len) :: lines(max_lines) ! The lines of the output file
  real :: CFL(2), CFL0(2) ! Expected CFL numbers [nondim]
  real :: du(2) ! Expected velocity changes [m s-1]
  real :: Idu(2) ! The inverse of the velocity changes [T L-1 ~> s m-1]
  real :: e(6) ! Expected interface heights [m]
  real :: dt, vel_rpt, str ! The time step [T], velocity threshold [L T-1] and stress [R L Z T-2]
  real :: vs ! The scaling of velocities [m T s-1 L-1 ~> 1]
  real :: as ! The scaling of accelerations times the time step [m s-1 L-1 T2 ~> 1]
  real :: hs ! The scaling of thicknesses [m H-1 ~> 1] or [kg m-2 H-1 ~> 1]
  real :: uhs ! The scaling of transports per unit width [m2 T s-1 L-1 H-1 ~> 1] or [kg T m-1 s-1 L-1 H-1 ~> 1]
  real :: IareaT_in(2) ! The inverse areas of the cells to the west and east as built [L-2 ~> m-2]
  real :: bathy_in(2) ! The bottom depths of the cells to the west and east as built [Z ~> m]
  integer :: kr(2) ! The layers in the report
  integer :: n, I, j, k, nrec
  character(len=*), parameter :: fname = "pointaccel_u.txt" ! The output file

  call remove_file(fname)
  call test_fixture_init(fx, "pointaccel_u", ([character(len=60) :: 'U_TRUNC_FILE = '//fname]))
  call set_calendar_type(NOLEAP) ! The reports contain the date
  call fill_state(fx, st)
  call point_to_state(st, MIS, ADp, CDp, with_prev=.true., all_terms=.true.)
  dirs%output_directory = "./"
  call PointAccel_init(MIS, fx%Time, fx%G, fx%PF, fx%diag, dirs, CS)
  call check(error, associated(CS), .true., more="the control structure is allocated")
  call check(error, fx%GV%nk_rho_varies, 0, more="the fixture has no layers with varying density")
  dt = dt_s * fx%US%s_to_T ; vel_rpt = 1.0 * fx%US%m_s_to_L_T ; str = 1.0e-4 * fx%US%Pa_to_RLZ_T2
  vs = fx%US%L_T_to_m_s ; as = vs * dt ; hs = fx%GV%H_to_MKS ; uhs = hs * vs
  I = fx%G%isc ; j = fx%G%jsc + 1
  kr = [2, 4]

  ! The grid is uniform and flat, so the cells on either side of the column are given different areas and depths,
  ! which are restored at the end as the grid is shared by the tests.
  IareaT_in(:) = [fx%G%IareaT(I,j), fx%G%IareaT(I+1,j)] ; bathy_in(:) = [fx%G%bathyT(I,j), fx%G%bathyT(I+1,j)]
  fx%G%IareaT(I,j) = 0.8 * IareaT_in(1) ; fx%G%IareaT(I+1,j) = 0.5 * IareaT_in(2)
  fx%G%bathyT(I,j) = 70.0 * fx%US%m_to_Z ; fx%G%bathyT(I+1,j) = 60.0 * fx%US%m_to_Z

  call write_u_accel(I, j, st%u, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt, str=str, a=st%a, hv=st%hv)
  call read_lines(fname, lines, n)
  call check(error, n > 40, .true., more="the report is written to the file in the output directory")
  nrec = 0
  do k=1,n ; if (index(lines(k), "U-velocity violation at") > 0) nrec = nrec + 1 ; enddo
  call check(error, nrec, 1, more="one column is reported")
  call check(error, header_has(lines, n, 1, "Layers 2 to 4."), .true., more="the header gives the range of layers")

  ! Layer 3 has no mass at the column, and layers 1 and 5 have small velocities, so layers 2 and 4 are reported.
  call check_line(error, lines, n, "Layers:", 1, real(kr), "layers in the report")
  call check_line(error, lines, n, "u(m):", 1, vs*st%u(I,j,kr), "velocities")
  call check_line(error, lines, n, "u(mp):", 1, vs*st%u_prev(I,j,kr), "previous velocities")
  call check_line(error, lines, n, "u(3):", 1, vs*st%u_av(I,j,kr), "time mean velocities")
  ! CFL = |u| dt dy / area of the upwind cell.  Layer 2 flows east, so its upwind cell is the one to the west, and
  ! layer 4 flows west, so its upwind cell is the one to the east.  CFL0 = |u| dt / dx.
  call check(error, (st%u(I,j,2) > 0.0) .and. (st%u(I,j,4) < 0.0), .true., more="layer 2 flows east and 4 west")
  CFL(:) = abs(st%u(I,j,kr)) * dt * fx%G%dy_Cu(I,j) * [fx%G%IareaT(I,j), fx%G%IareaT(I+1,j)]
  CFL0(:) = abs(st%u(I,j,kr)) * dt * fx%G%IdxCu(I,j)
  du(:) = vs * (st%u(I,j,kr) - st%u_prev(I,j,kr))
  call check_line(error, lines, n, "CFL u:", 1, CFL, "CFL numbers use the area of the upwind cell")
  call check_line(error, lines, n, "CFL0 u:", 1, CFL0, "CFL numbers with the grid spacing")
  call check_line(error, lines, n, "du:", 1, du, "velocity changes")
  call check_line(error, lines, n, "CAu:", 1, as*st%CAu(I,j,kr), "Coriolis and advective accelerations")
  call check_line(error, lines, n, "PFu:", 1, as*st%PFu(I,j,kr), "pressure force accelerations")
  call check_line(error, lines, n, "diffu:", 1, as*st%diffu(I,j,kr), "viscous accelerations")
  call check_line(error, lines, n, "KEu:", 1, as*st%KEu(I,j,kr), "kinetic energy gradient accelerations")
  call check_line(error, lines, n, "Coru:", 1, as*(st%CAu(I,j,kr) - st%rvxv(I,j,kr)), "Coriolis accelerations")
  call check_line(error, lines, n, "ubv:", 1, vs*(st%u(I,j,kr) - dt*st%duv(I,j,kr)), &
                  "velocity before vertical viscosity")
  call check_line(error, lines, n, "duv:", 1, as*st%duv(I,j,kr), "vertical viscous accelerations")
  call check_line(error, lines, n, "du_other:", 1, vs*st%duo(I,j,kr), "other velocity changes")
  call check_line(error, lines, n, "dubt:", 1, as*st%ubt(I,j,kr), "barotropic accelerations")
  call check_line(error, lines, n, "hvel:", 1, hs*st%hv(I,j,kr), "layer thicknesses at the velocity point")
  call check_line(error, lines, n, "Stress:", 1, [stress_line(fx)], "surface stress times the time step")
  ! The coupling coefficients start at interface 2, the top of the first reported layer, then follow each reported
  ! layer: interfaces 3 and 5.
  call check_line(error, lines, n, "a:", 1, hs*dt*st%a(I,j,[2,3,5]), "coupling coefficients")
  ! The cells are i = I to the west of the u-point and i = I+1 to the east.
  call check_line(error, lines, n, "h--:", 1, hs*st%h(I,j-1,kr), "thickness south west")
  call check_line(error, lines, n, "h+-:", 1, hs*st%h(I+1,j-1,kr), "thickness south east")
  call check_line(error, lines, n, "h-0:", 1, hs*st%h(I,j,kr), "thickness of the cell to the west")
  call check_line(error, lines, n, "h+0:", 1, hs*st%h(I+1,j,kr), "thickness of the cell to the east")
  call check_line(error, lines, n, "h-+:", 1, hs*st%h(I,j+1,kr), "thickness north west")
  call check_line(error, lines, n, "h++:", 1, hs*st%h(I+1,j+1,kr), "thickness north east")
  ! The interface heights are the depth below plus the thicknesses below, in m, with interfaces 2, 3 and 5.  The
  ! reports add the thicknesses converted with GV%H_to_MKS, which is in kg m-2 in non-Boussinesq mode, to depths in
  ! m (bug #195), so these checks fail in that mode until the bug is fixed.
  call interface_heights(fx, st, I, j, e)
  call check_line(error, lines, n, "e-:", 1, e([2,3,5]), &
                  "interface heights to the west, in m (bug #195 in non-Boussinesq mode)")
  call interface_heights(fx, st, I+1, j, e)
  call check_line(error, lines, n, "e+:", 1, e([2,3,5]), &
                  "interface heights to the east, in m (bug #195 in non-Boussinesq mode)")
  call check_line(error, lines, n, "T-:", 1, fx%US%C_to_degC*st%T(I,j,kr), "temperature to the west")
  call check_line(error, lines, n, "T+:", 1, fx%US%C_to_degC*st%T(I+1,j,kr), "temperature to the east")
  call check_line(error, lines, n, "S-:", 1, fx%US%S_to_ppt*st%S(I,j,kr), "salinity to the west")
  call check_line(error, lines, n, "S+:", 1, fx%US%S_to_ppt*st%S(I+1,j,kr), "salinity to the east")
  ! The v-points are J = j-1 to the south and J = j to the north of the cells i = I and i = I+1.
  call check_line(error, lines, n, "v--:", 1, vs*st%v_prev(I,j-1,kr), "previous v to the south west")
  call check_line(error, lines, n, "v-+:", 1, vs*st%v_prev(I,j,kr), "previous v to the north west")
  call check_line(error, lines, n, "v+-:", 1, vs*st%v_prev(I+1,j-1,kr), "previous v to the south east")
  call check_line(error, lines, n, "v++:", 1, vs*st%v_prev(I+1,j,kr), "previous v to the north east")
  ! The transports are divided by the width of the face, and the other lines are the mean or previous velocity
  ! times the mean thickness of the cells on either side of the v-point.
  call check_line(error, lines, n, "vh--:", 1, uhs*st%vh(I,j-1,kr)*fx%G%IdxCv(I,j-1), &
                  "meridional transport, south west")
  call check_line(error, lines, n, "vhC--:", 1, 0.5*uhs*st%v_av(I,j-1,kr)*(st%h(I,j-1,kr) + st%h(I,j,kr)), &
                  "mean meridional transport, south west")
  call check_line(error, lines, n, "vhCp--:", 1, 0.5*uhs*st%v_prev(I,j-1,kr)*(st%h(I,j-1,kr) + st%h(I,j,kr)), &
                  "meridional transport with the previous velocity, south west")
  call check_line(error, lines, n, "vh-+:", 1, uhs*st%vh(I,j,kr)*fx%G%IdxCv(I,j), &
                  "meridional transport, north west")
  call check_line(error, lines, n, "vhC-+:", 1, 0.5*uhs*st%v_av(I,j,kr)*(st%h(I,j,kr) + st%h(I,j+1,kr)), &
                  "mean meridional transport, north west")
  call check_line(error, lines, n, "vhCp-+:", 1, 0.5*uhs*st%v_prev(I,j,kr)*(st%h(I,j,kr) + st%h(I,j+1,kr)), &
                  "meridional transport with the previous velocity, north west")
  call check_line(error, lines, n, "vh+-:", 1, uhs*st%vh(I+1,j-1,kr)*fx%G%IdxCv(I+1,j-1), &
                  "meridional transport, south east")
  call check_line(error, lines, n, "vhC+-:", 1, &
                  0.5*uhs*st%v_av(I+1,j-1,kr)*(st%h(I+1,j-1,kr) + st%h(I+1,j,kr)), &
                  "mean meridional transport, south east")
  call check_line(error, lines, n, "vhCp+-:", 1, &
                  0.5*uhs*st%v_prev(I+1,j-1,kr)*(st%h(I+1,j-1,kr) + st%h(I+1,j,kr)), &
                  "meridional transport with the previous velocity, south east")
  call check_line(error, lines, n, "vh++:", 1, uhs*st%vh(I+1,j,kr)*fx%G%IdxCv(I+1,j), &
                  "meridional transport, north east")
  call check_line(error, lines, n, "vhC++:", 1, 0.5*uhs*st%v_av(I+1,j,kr)*(st%h(I+1,j,kr) + st%h(I+1,j+1,kr)), &
                  "mean meridional transport, north east")
  ! write_u_accel writes the time mean velocity in place of the previous velocity in this line (bug #70).
  call check_line(error, lines, n, "vhCp++:", 1, &
                  0.5*uhs*st%v_prev(I+1,j,kr)*(st%h(I+1,j,kr) + st%h(I+1,j+1,kr)), &
                  "meridional transport with the previous velocity, north east, uses v_prev (bug #70)")
  call check_line(error, lines, n, "D:", 1, fx%US%Z_to_m * [fx%G%bathyT(I,j) + fx%G%Z_ref, &
                  fx%G%bathyT(I+1,j) + fx%G%Z_ref], "bottom depths to the west and east")
  ! The normalized accelerations are the accelerations times the time step divided by the velocity change.
  Idu(:) = 1.0 / (st%u(I,j,kr) - st%u_prev(I,j,kr))
  call check_line(error, lines, n, "Norm:", 1, du, "velocity changes used for the normalization", norm_thr)
  call check_line(error, lines, n, "du:", 2, [1.0, 1.0], "normalized velocity changes are 1", norm_thr)
  call check_line(error, lines, n, "CAu:", 2, dt*st%CAu(I,j,kr)*Idu, "normalized Coriolis accelerations", norm_thr)
  call check_line(error, lines, n, "PFu:", 2, dt*st%PFu(I,j,kr)*Idu, "normalized pressure accelerations", norm_thr)
  call check_line(error, lines, n, "diffu:", 2, dt*st%diffu(I,j,kr)*Idu, "normalized viscous accelerations", &
                  norm_thr)
  call check_line(error, lines, n, "du_other:", 2, st%duo(I,j,kr)*Idu, "normalized other changes", norm_thr)
  call check_line(error, lines, n, "dubt:", 2, dt*st%ubt(I,j,kr)*Idu, "normalized barotropic terms", norm_thr)
  call check_line(error, lines, n, "duv:", 2, dt*st%duv(I,j,kr)*Idu, "normalized vertical viscous terms", norm_thr)
  call check_line(error, lines, n, "KEu:", 2, dt*st%KEu(I,j,kr)*Idu, "normalized kinetic energy terms", norm_thr)
  call check_line(error, lines, n, "Coru:", 2, dt*(st%CAu(I,j,kr) - st%rvxv(I,j,kr))*Idu, &
                  "normalized Coriolis terms", norm_thr)

  fx%G%IareaT(I,j) = IareaT_in(1) ; fx%G%IareaT(I+1,j) = IareaT_in(2)
  fx%G%bathyT(I,j) = bathy_in(1) ; fx%G%bathyT(I+1,j) = bathy_in(2)
  call remove_file(fname)
  call test_fixture_end(fx)
end subroutine test_u_full

!> All of the terms of a v-column report, with the previous velocity, and each line is taken from the point that it
!! is labeled with.
subroutine test_v_full(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(column_state), target :: st ! The arrays that are reported
  type(ocean_internal_state) :: MIS ! The pointers to the model state
  type(accel_diag_ptrs) :: ADp ! The accelerations
  type(cont_diag_ptrs) :: CDp ! The continuity terms
  type(directories) :: dirs ! The output directory
  type(PointAccel_CS), pointer :: CS => NULL() ! The control structure
  character(len=line_len) :: lines(max_lines) ! The lines of the output file
  character(len=line_len) :: txt ! A part of a line
  real :: CFL(2), CFL0(2) ! Expected CFL numbers [nondim]
  real :: dv(2) ! Expected velocity changes [m s-1]
  real :: Idv(2) ! The inverse of the velocity changes [T L-1 ~> s m-1]
  real :: e(6) ! Expected interface heights [m]
  real :: dt, vel_rpt ! The time step [T] and velocity threshold [L T-1]
  real :: vs ! The scaling of velocities [m T s-1 L-1 ~> 1]
  real :: as ! The scaling of accelerations times the time step [m s-1 L-1 T2 ~> 1]
  real :: hs ! The scaling of thicknesses [m H-1 ~> 1] or [kg m-2 H-1 ~> 1]
  real :: uhs ! The scaling of transports per unit width [m2 T s-1 L-1 H-1 ~> 1] or [kg T m-1 s-1 L-1 H-1 ~> 1]
  real :: IareaT_in(2) ! The inverse areas of the cells to the south and north as built [L-2 ~> m-2]
  real :: bathy_in(2) ! The bottom depths of the cells to the south and north as built [Z ~> m]
  integer :: kr(2) ! The layers in the report
  integer :: n, i, J, k, c, nrec
  character(len=*), parameter :: fname = "pointaccel_v.txt" ! The output file

  call remove_file(fname)
  call test_fixture_init(fx, "pointaccel_v", ([character(len=60) :: 'V_TRUNC_FILE = '//fname]))
  call set_calendar_type(NOLEAP) ! The reports contain the date
  call fill_state(fx, st)
  call point_to_state(st, MIS, ADp, CDp, with_prev=.true., all_terms=.true.)
  dirs%output_directory = "./"
  call PointAccel_init(MIS, fx%Time, fx%G, fx%PF, fx%diag, dirs, CS)
  dt = dt_s * fx%US%s_to_T ; vel_rpt = 1.0 * fx%US%m_s_to_L_T
  vs = fx%US%L_T_to_m_s ; as = vs * dt ; hs = fx%GV%H_to_MKS ; uhs = hs * vs
  i = fx%G%isc ; J = fx%G%jsc
  kr = [2, 4]

  ! The cells on either side of the column are given different areas and depths, which are restored at the end.
  IareaT_in(:) = [fx%G%IareaT(i,j), fx%G%IareaT(i,j+1)] ; bathy_in(:) = [fx%G%bathyT(i,j), fx%G%bathyT(i,j+1)]
  fx%G%IareaT(i,j) = 0.8 * IareaT_in(1) ; fx%G%IareaT(i,j+1) = 0.5 * IareaT_in(2)
  fx%G%bathyT(i,j) = 70.0 * fx%US%m_to_Z ; fx%G%bathyT(i,j+1) = 60.0 * fx%US%m_to_Z

  call write_v_accel(i, J, st%v, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt, str=1.0e-4*fx%US%Pa_to_RLZ_T2, &
                     a=st%av, hv=st%hvv)
  call read_lines(fname, lines, n)
  nrec = 0
  do k=1,n ; if (index(lines(k), "V-velocity violation at") > 0) nrec = nrec + 1 ; enddo
  call check(error, nrec, 1, more="one column is reported")
  call check(error, header_has(lines, n, 1, "Layers 2 to 4."), .true., more="the header gives the range of layers")

  call check_line(error, lines, n, "Layers:", 1, real(kr), "layers in the report")
  call check_line(error, lines, n, "v(m):", 1, vs*st%v(i,J,kr), "velocities")
  call check_line(error, lines, n, "v(mp):", 1, vs*st%v_prev(i,J,kr), "previous velocities")
  call check_line(error, lines, n, "v(3):", 1, vs*st%v_av(i,J,kr), "time mean velocities")
  ! CFL = |v| dt dx / area of the upwind cell.  Layer 2 flows south, so its upwind cell is the one to the north,
  ! and layer 4 flows north, so its upwind cell is the one to the south.  CFL0 = |v| dt / dy.
  call check(error, (st%v(i,J,2) < 0.0) .and. (st%v(i,J,4) > 0.0), .true., more="layer 2 flows south and 4 north")
  CFL(:) = abs(st%v(i,J,kr)) * dt * fx%G%dx_Cv(i,J) * [fx%G%IareaT(i,j+1), fx%G%IareaT(i,j)]
  CFL0(:) = abs(st%v(i,J,kr)) * dt * fx%G%IdyCv(i,J)
  dv(:) = vs * (st%v(i,J,kr) - st%v_prev(i,J,kr))
  call check_line(error, lines, n, "CFL v:", 1, CFL, "CFL numbers use the area of the upwind cell")
  call check_line(error, lines, n, "CFL0 v:", 1, CFL0, "CFL numbers with the grid spacing")
  call check_line(error, lines, n, "dv:", 1, dv, "velocity changes")
  call check_line(error, lines, n, "CAv:", 1, as*st%CAv(i,J,kr), "Coriolis and advective accelerations")
  call check_line(error, lines, n, "PFv:", 1, as*st%PFv(i,J,kr), "pressure force accelerations")
  call check_line(error, lines, n, "diffv:", 1, as*st%diffv(i,J,kr), "viscous accelerations")
  call check_line(error, lines, n, "KEv:", 1, as*st%KEv(i,J,kr), "kinetic energy gradient accelerations")
  call check_line(error, lines, n, "Corv:", 1, as*(st%CAv(i,J,kr) - st%rvxu(i,J,kr)), "Coriolis accelerations")
  call check_line(error, lines, n, "vbv:", 1, vs*(st%v(i,J,kr) - dt*st%dvv(i,J,kr)), &
                  "velocity before vertical viscosity")
  call check_line(error, lines, n, "dvv:", 1, as*st%dvv(i,J,kr), "vertical viscous accelerations")
  call check_line(error, lines, n, "dv_other:", 1, vs*st%dvo(i,J,kr), "other velocity changes")
  ! write_v_accel has no line break before the first "dvbt:" (bug #71), so the barotropic accelerations are at the
  ! end of the stress line.  The stress and these values are checked wherever they are written, by splitting the
  ! text at "dvbt:", and then that they are on lines of their own.
  k = find_line(lines, n, "Stress:", 1) ; txt = ""
  if (k > 0) then
    txt = adjustl(lines(k)) ; txt = txt(len("Stress:")+1:)
    c = index(txt, "dvbt:") ; if (c > 0) txt = txt(1:c-1)
  endif
  call check_text(error, txt, k > 0, [stress_line(fx)], "surface stress times the time step")
  txt = "" ; c = 0
  do k=1,n ; c = index(lines(k), "dvbt:") ; if (c > 0) exit ; enddo
  if (c > 0) txt = lines(k)(c+len("dvbt:"):)
  call check_text(error, txt, c > 0, as*st%vbt(i,J,kr), "barotropic accelerations, wherever they are written")
  call check_line(error, lines, n, "dvbt:", 1, as*st%vbt(i,J,kr), &
                  "barotropic accelerations start a line of their own (bug #71)")
  call check_line(error, lines, n, "hvel:", 1, hs*st%hvv(i,J,kr), "layer thicknesses at the velocity point")
  call check_line(error, lines, n, "a:", 1, hs*dt*st%av(i,J,[2,3,5]), "coupling coefficients")
  ! The cells are j = J to the south of the v-point and j = J+1 to the north.
  call check_line(error, lines, n, "h--:", 1, hs*st%h(i-1,j,kr), "thickness south west")
  call check_line(error, lines, n, "h0-:", 1, hs*st%h(i,j,kr), "thickness to the south")
  call check_line(error, lines, n, "h+-:", 1, hs*st%h(i+1,j,kr), "thickness south east")
  call check_line(error, lines, n, "h-+:", 1, hs*st%h(i-1,j+1,kr), "thickness north west")
  call check_line(error, lines, n, "h0+:", 1, hs*st%h(i,j+1,kr), "thickness to the north")
  call check_line(error, lines, n, "h++:", 1, hs*st%h(i+1,j+1,kr), "thickness north east")
  call interface_heights(fx, st, i, j, e)
  call check_line(error, lines, n, "e-:", 1, e([2,3,5]), &
                  "interface heights to the south, in m (bug #195 in non-Boussinesq mode)")
  call interface_heights(fx, st, i, j+1, e)
  call check_line(error, lines, n, "e+:", 1, e([2,3,5]), &
                  "interface heights to the north, in m (bug #195 in non-Boussinesq mode)")
  call check_line(error, lines, n, "T-:", 1, fx%US%C_to_degC*st%T(i,j,kr), "temperature to the south")
  call check_line(error, lines, n, "T+:", 1, fx%US%C_to_degC*st%T(i,j+1,kr), "temperature to the north")
  call check_line(error, lines, n, "S-:", 1, fx%US%S_to_ppt*st%S(i,j,kr), "salinity to the south")
  call check_line(error, lines, n, "S+:", 1, fx%US%S_to_ppt*st%S(i,j+1,kr), "salinity to the north")
  ! The u-points are I = i-1 to the west and I = i to the east of the cells j = J and j = J+1.
  call check_line(error, lines, n, "u--:", 1, vs*st%u_prev(i-1,j,kr), "previous u to the south west")
  call check_line(error, lines, n, "u-+:", 1, vs*st%u_prev(i-1,j+1,kr), "previous u to the north west")
  call check_line(error, lines, n, "u+-:", 1, vs*st%u_prev(i,j,kr), "previous u to the south east")
  call check_line(error, lines, n, "u++:", 1, vs*st%u_prev(i,j+1,kr), "previous u to the north east")
  call check_line(error, lines, n, "uh--:", 1, uhs*st%uh(i-1,j,kr)*fx%G%IdyCu(i-1,j), "zonal transport, south west")
  call check_line(error, lines, n, "uhC--:", 1, 0.5*uhs*st%u_av(i-1,j,kr)*(st%h(i-1,j,kr) + st%h(i,j,kr)), &
                  "mean zonal transport, south west")
  call check_line(error, lines, n, "uhCp--:", 1, 0.5*uhs*st%u_prev(i-1,j,kr)*(st%h(i-1,j,kr) + st%h(i,j,kr)), &
                  "zonal transport with the previous velocity, south west")
  call check_line(error, lines, n, "uh-+:", 1, uhs*st%uh(i-1,j+1,kr)*fx%G%IdyCu(i-1,j+1), &
                  "zonal transport, north west")
  call check_line(error, lines, n, "uhC-+:", 1, &
                  0.5*uhs*st%u_av(i-1,j+1,kr)*(st%h(i-1,j+1,kr) + st%h(i,j+1,kr)), &
                  "mean zonal transport, north west")
  call check_line(error, lines, n, "uhCp-+:", 1, &
                  0.5*uhs*st%u_prev(i-1,j+1,kr)*(st%h(i-1,j+1,kr) + st%h(i,j+1,kr)), &
                  "zonal transport with the previous velocity, north west")
  call check_line(error, lines, n, "uh+-:", 1, uhs*st%uh(i,j,kr)*fx%G%IdyCu(i,j), "zonal transport, south east")
  call check_line(error, lines, n, "uhC+-:", 1, 0.5*uhs*st%u_av(i,j,kr)*(st%h(i,j,kr) + st%h(i+1,j,kr)), &
                  "mean zonal transport, south east")
  call check_line(error, lines, n, "uhCp+-:", 1, 0.5*uhs*st%u_prev(i,j,kr)*(st%h(i,j,kr) + st%h(i+1,j,kr)), &
                  "zonal transport with the previous velocity, south east")
  call check_line(error, lines, n, "uh++:", 1, uhs*st%uh(i,j+1,kr)*fx%G%IdyCu(i,j+1), "zonal transport, north east")
  call check_line(error, lines, n, "uhC++:", 1, 0.5*uhs*st%u_av(i,j+1,kr)*(st%h(i,j+1,kr) + st%h(i+1,j+1,kr)), &
                  "mean zonal transport, north east")
  call check_line(error, lines, n, "uhCp++:", 1, 0.5*uhs*st%u_prev(i,j+1,kr)*(st%h(i,j+1,kr) + st%h(i+1,j+1,kr)), &
                  "zonal transport with the previous velocity, north east")
  call check_line(error, lines, n, "D:", 1, fx%US%Z_to_m * [fx%G%bathyT(i,j) + fx%G%Z_ref, &
                  fx%G%bathyT(i,j+1) + fx%G%Z_ref], "bottom depths to the south and north")
  Idv(:) = 1.0 / (st%v(i,J,kr) - st%v_prev(i,J,kr))
  call check_line(error, lines, n, "Norm:", 1, dv, "velocity changes used for the normalization", norm_thr)
  call check_line(error, lines, n, "dv:", 2, [1.0, 1.0], "normalized velocity changes are 1", norm_thr)
  call check_line(error, lines, n, "CAv:", 2, dt*st%CAv(i,J,kr)*Idv, "normalized Coriolis accelerations", norm_thr)
  call check_line(error, lines, n, "PFv:", 2, dt*st%PFv(i,J,kr)*Idv, "normalized pressure accelerations", norm_thr)
  call check_line(error, lines, n, "diffv:", 2, dt*st%diffv(i,J,kr)*Idv, "normalized viscous accelerations", &
                  norm_thr)
  call check_line(error, lines, n, "dv_other:", 2, st%dvo(i,J,kr)*Idv, "normalized other changes", norm_thr)
  ! With bug #71 the normalized barotropic terms are on the first line that starts with "dvbt:", and without it on
  ! the second, so the last such line is checked here and the second one below.
  call check_line(error, lines, n, "dvbt:", count_lines(lines, n, "dvbt:"), dt*st%vbt(i,J,kr)*Idv, &
                  "normalized barotropic terms, on the last line that starts with dvbt:", norm_thr)
  call check_line(error, lines, n, "dvbt:", 2, dt*st%vbt(i,J,kr)*Idv, &
                  "normalized barotropic terms follow the barotropic accelerations (bug #71)", norm_thr)
  call check_line(error, lines, n, "dvv:", 2, dt*st%dvv(i,J,kr)*Idv, "normalized vertical viscous terms", norm_thr)
  call check_line(error, lines, n, "KEv:", 2, dt*st%KEv(i,J,kr)*Idv, "normalized kinetic energy terms", norm_thr)
  call check_line(error, lines, n, "Corv:", 2, dt*(st%CAv(i,J,kr) - st%rvxu(i,J,kr))*Idv, &
                  "normalized Coriolis terms", norm_thr)

  fx%G%IareaT(i,j) = IareaT_in(1) ; fx%G%IareaT(i,j+1) = IareaT_in(2)
  fx%G%bathyT(i,j) = bathy_in(1) ; fx%G%bathyT(i,j+1) = bathy_in(2)
  call remove_file(fname)
  call test_fixture_end(fx)
end subroutine test_v_full

!> With no optional fields, no previous velocity and no time mean velocity, only the basic terms are written.  The
!! full column option writes all layers with mass, and the report notes if no layer has a large velocity.
subroutine test_minimal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(column_state), target :: st ! The arrays that are reported
  type(ocean_internal_state) :: MIS ! The pointers to the model state
  type(accel_diag_ptrs) :: ADp ! The accelerations
  type(cont_diag_ptrs) :: CDp ! The continuity terms
  type(directories) :: dirs ! The output directory
  type(PointAccel_CS), pointer :: CS => NULL() ! The control structure
  character(len=line_len) :: lines(max_lines) ! The lines of the output file
  real :: dt, vel_rpt ! The time step [T] and velocity threshold [L T-1]
  real :: vs ! The scaling of velocities [m T s-1 L-1 ~> 1]
  integer :: kf(4) ! The layers with mass at the columns
  integer :: n, I, j
  character(len=*), parameter :: fu = "pointaccel_min_u.txt", fv = "pointaccel_min_v.txt" ! The output files
  character(len=*), parameter :: fu2 = "pointaccel_min2_u.txt" ! The output file of the report that finds no layers

  call remove_files(([character(len=24) :: fu, fv, fu2]))
  call set_calendar_type(NOLEAP) ! The reports contain the date
  call test_fixture_init(fx, "pointaccel_min", ([character(len=60) :: 'U_TRUNC_FILE = '//fu, &
                         'V_TRUNC_FILE = '//fv, 'DEBUG_FULL_COLUMN = True']))
  call fill_state(fx, st)
  call point_to_state(st, MIS, ADp, CDp, with_prev=.false., all_terms=.false.)
  nullify(MIS%u_av) ; nullify(MIS%v_av)
  dirs%output_directory = "./"
  call PointAccel_init(MIS, fx%Time, fx%G, fx%PF, fx%diag, dirs, CS)
  dt = dt_s * fx%US%s_to_T ; vel_rpt = 1.0 * fx%US%m_s_to_L_T ; vs = fx%US%L_T_to_m_s
  kf = [1, 2, 4, 5]

  ! Without a time mean velocity, the velocity in the state is also reported as the time mean, and with the full
  ! column option all the layers with mass are listed.  PointAccel_init points the time mean velocities at a section
  ! of the velocities, MIS%u(:,:,:), whose lower bounds are 1, so with symmetric memory the time mean is taken from
  ! the point to the west for u and to the south for v (bug #194), and those checks fail until it is fixed.
  I = fx%G%isc ; j = fx%G%jsc + 1
  call write_u_accel(I, j, st%u, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt)
  call read_lines(fu, lines, n)
  call check(error, header_has(lines, n, 1, "Layers 1 to 5."), .true., more="u: the header gives the full column")
  call check_line(error, lines, n, "Layers:", 1, real(kf), "u: all layers with mass are listed")
  call check_line(error, lines, n, "u(m):", 1, vs*st%u(I,j,kf), "u: velocities")
  call check_line(error, lines, n, "u(3):", 1, vs*st%u(I,j,kf), &
                  "u: the state at the same point is the time mean (bug #194)")
  call check(error, find_line(lines, n, "u(mp):", 1), 0, more="u: no previous velocity line")
  call check(error, find_line(lines, n, "du:", 1), 0, more="u: no velocity change line")
  call check(error, find_line(lines, n, "Norm:", 1), 0, more="u: no normalized terms")
  call check(error, find_line(lines, n, "KEu:", 1), 0, more="u: no kinetic energy term")
  call check(error, find_line(lines, n, "T-:", 1), 0, more="u: no temperature")
  call check(error, find_line(lines, n, "a:", 1), 0, more="u: no coupling coefficients")
  call check(error, find_line(lines, n, "Stress:", 1), 0, more="u: no stress")
  call check(error, find_line(lines, n, "dubt:", 1), 0, more="u: no barotropic term")
  call check(error, find_line(lines, n, "v--:", 1), 0, more="u: no previous v")
  call check_line(error, lines, n, "CAu:", 1, vs*dt*st%CAu(I,j,kf), "u: Coriolis term")
  call check(error, find_line(lines, n, "U: Unable to set ks & ke.", 1), 0, more="u: the range of layers could be set")

  I = fx%G%isc ; j = fx%G%jsc
  call write_v_accel(I, j, st%v, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt)
  call read_lines(fv, lines, n)
  call check_line(error, lines, n, "Layers:", 1, real(kf), "v: all layers with mass are listed")
  call check_line(error, lines, n, "v(m):", 1, vs*st%v(I,j,kf), "v: velocities")
  call check_line(error, lines, n, "v(3):", 1, vs*st%v(I,j,kf), &
                  "v: the state at the same point is the time mean (bug #194)")
  call check(error, find_line(lines, n, "v(mp):", 1), 0, more="v: no previous velocity line")
  call check(error, find_line(lines, n, "Norm:", 1), 0, more="v: no normalized terms")
  call check(error, find_line(lines, n, "dvbt:", 1), 0, more="v: no barotropic term")
  call check(error, find_line(lines, n, "u--:", 1), 0, more="v: no previous u")
  call check_line(error, lines, n, "CAv:", 1, vs*dt*st%CAv(I,j,kf), "v: Coriolis term")
  call test_fixture_end(fx)

  ! If no velocity reaches the threshold, the range of layers is not set, and that is noted.  The default is to
  ! list the layers with mass, which is all layers 1, 2, 4 and 5.
  call test_fixture_init(fx, "pointaccel_min2", ([character(len=60) :: 'U_TRUNC_FILE = '//fu2]))
  nullify(CS)
  call PointAccel_init(MIS, fx%Time, fx%G, fx%PF, fx%diag, dirs, CS)
  call write_u_accel(fx%G%isc, fx%G%jsc+1, st%u, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, 100.0*vel_rpt)
  call read_lines(fu2, lines, n)
  call check(error, find_line(lines, n, "U: Unable to set ks & ke.", 1) > 0, .true., &
             more="the failure to set the range is noted")
  call check_line(error, lines, n, "Layers:", 1, real(kf), "all layers with mass are listed")
  call remove_files(([character(len=24) :: fu, fv, fu2]))
  call test_fixture_end(fx)
end subroutine test_minimal

!> The layers in a report run from the first to the last layer that has mass and either a velocity or a time mean
!! velocity at least as large as the threshold.  Where the velocity has not changed, the velocity change that the
!! terms are normalized by is 1e-6 m s-1.  If the first of those layers is one whose density varies, the report
!! starts at the top.
subroutine test_selection(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(column_state), target :: st ! The arrays that are reported
  type(ocean_internal_state) :: MIS ! The pointers to the model state
  type(accel_diag_ptrs) :: ADp ! The accelerations
  type(cont_diag_ptrs) :: CDp ! The continuity terms
  type(directories) :: dirs ! The output directory
  type(PointAccel_CS), pointer :: CS => NULL() ! The control structure
  character(len=line_len) :: lines(max_lines) ! The lines of the output file
  real :: dt, vel_rpt ! The time step [T] and velocity threshold [L T-1]
  real :: vs ! The scaling of velocities [m T s-1 L-1 ~> 1]
  real :: ms ! The scaling of velocities [L s T-1 m-1 ~> 1]
  integer :: nk_in ! The number of layers whose density varies, as built
  integer :: n, Iu, ju, iv, Jv
  character(len=*), parameter :: fu = "pointaccel_sel_u.txt", fv = "pointaccel_sel_v.txt" ! The output files

  call remove_files(([character(len=20) :: fu, fv]))
  call set_calendar_type(NOLEAP) ! The reports contain the date
  call test_fixture_init(fx, "pointaccel_sel", ([character(len=60) :: 'U_TRUNC_FILE = '//fu, 'V_TRUNC_FILE = '//fv]))
  call fill_state(fx, st)
  call point_to_state(st, MIS, ADp, CDp, with_prev=.true., all_terms=.false.)
  dirs%output_directory = "./"
  call PointAccel_init(MIS, fx%Time, fx%G, fx%PF, fx%diag, dirs, CS)
  dt = dt_s * fx%US%s_to_T ; vel_rpt = 1.0 * fx%US%m_s_to_L_T
  vs = fx%US%L_T_to_m_s ; ms = fx%US%m_s_to_L_T

  ! At this u-point, layers 1 and 5 have large velocities but no mass, only the time mean velocity of layer 2
  ! exceeds the threshold, and the velocity of layer 4 has not changed.  The accelerations of layer 4 are 0, as
  ! they would be too large to write once they are normalized.
  Iu = fx%G%isc + 1 ; ju = fx%G%jsc + 2
  st%u(Iu,ju,1) = 2.0*ms ; st%h(Iu,ju,1) = 0.0 ; st%h(Iu+1,ju,1) = 0.0
  st%u(Iu,ju,2) = 0.2*ms ; st%u_av(Iu,ju,2) = 1.2*ms
  st%u_prev(Iu,ju,4) = st%u(Iu,ju,4)
  st%CAu(Iu,ju,4) = 0.0 ; st%PFu(Iu,ju,4) = 0.0 ; st%diffu(Iu,ju,4) = 0.0
  st%u(Iu,ju,5) = 2.0*ms ; st%h(Iu,ju,5) = 0.0 ; st%h(Iu+1,ju,5) = 0.0
  ! The same at this v-point, with a time mean velocity of layer 2 that is large and negative.
  iv = fx%G%isc + 3 ; Jv = fx%G%jsc + 1
  st%v(iv,Jv,1) = -2.0*ms ; st%h(iv,Jv,1) = 0.0 ; st%h(iv,Jv+1,1) = 0.0
  st%v(iv,Jv,2) = 0.2*ms ; st%v_av(iv,Jv,2) = -1.2*ms
  st%v_prev(iv,Jv,4) = st%v(iv,Jv,4)
  st%CAv(iv,Jv,4) = 0.0 ; st%PFv(iv,Jv,4) = 0.0 ; st%diffv(iv,Jv,4) = 0.0
  st%v(iv,Jv,5) = 2.0*ms ; st%h(iv,Jv,5) = 0.0 ; st%h(iv,Jv+1,5) = 0.0

  call write_u_accel(Iu, ju, st%u, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt)
  call write_v_accel(iv, Jv, st%v, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt)

  ! The range of layers is set before the report is written, so in the next reports the header gives the range
  ! that was found, while the layers that are listed start at the top if the range starts at or above the last
  ! layer whose density varies.  The columns are those of test_u_full and test_v_full, where the range is 2 to 4.
  nk_in = fx%GV%nk_rho_varies
  fx%GV%nk_rho_varies = 2
  call write_u_accel(fx%G%isc, fx%G%jsc+1, st%u, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt)
  call write_v_accel(fx%G%isc, fx%G%jsc, st%v, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt)
  fx%GV%nk_rho_varies = 1
  call write_u_accel(fx%G%isc, fx%G%jsc+1, st%u, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt)
  call write_v_accel(fx%G%isc, fx%G%jsc, st%v, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt)
  fx%GV%nk_rho_varies = nk_in

  call read_lines(fu, lines, n)
  call check(error, header_has(lines, n, 1, "Layers 2 to 4."), .true., &
             more="u: the range starts at the first layer with mass and a large time mean velocity, and ends at " &
             //"the last layer with mass and a large velocity")
  call check_line(error, lines, n, "Layers:", 1, [2.0, 3.0, 4.0], "u: layers 2 to 4 are reported")
  call check_line(error, lines, n, "u(3):", 1, vs*st%u_av(Iu,ju,2:4), "u: time mean velocities")
  call check_line(error, lines, n, "Norm:", 1, [vs*(st%u(Iu,ju,2:3) - st%u_prev(Iu,ju,2:3)), 1.0e-6], &
                  "u: the velocity change of layer 4 is replaced with 1e-6 m s-1", norm_thr)
  call check_line(error, lines, n, "du:", 2, [1.0, 1.0, 0.0], "u: normalized velocity changes", norm_thr)
  call check(error, header_has(lines, n, 2, "Layers 2 to 4."), .true., more="u: the range found is 2 to 4")
  call check_line(error, lines, n, "Layers:", 2, [1.0, 2.0, 4.0], &
                  "u: the report starts at the top if the range starts at the last layer whose density varies")
  call check(error, header_has(lines, n, 3, "Layers 2 to 4."), .true., more="u: the range found is again 2 to 4")
  call check_line(error, lines, n, "Layers:", 3, [2.0, 4.0], &
                  "u: the report starts at the range if that is below the layers whose density varies")

  call read_lines(fv, lines, n)
  call check(error, header_has(lines, n, 1, "Layers 2 to 4."), .true., &
             more="v: the range starts at the first layer with mass and a large time mean velocity, and ends at " &
             //"the last layer with mass and a large velocity")
  call check_line(error, lines, n, "Layers:", 1, [2.0, 3.0, 4.0], "v: layers 2 to 4 are reported")
  call check_line(error, lines, n, "v(3):", 1, vs*st%v_av(iv,Jv,2:4), "v: time mean velocities")
  call check_line(error, lines, n, "Norm:", 1, [vs*(st%v(iv,Jv,2:3) - st%v_prev(iv,Jv,2:3)), 1.0e-6], &
                  "v: the velocity change of layer 4 is replaced with 1e-6 m s-1", norm_thr)
  call check_line(error, lines, n, "dv:", 2, [1.0, 1.0, 0.0], "v: normalized velocity changes", norm_thr)
  call check(error, header_has(lines, n, 2, "Layers 2 to 4."), .true., more="v: the range found is 2 to 4")
  call check_line(error, lines, n, "Layers:", 2, [1.0, 2.0, 4.0], &
                  "v: the report starts at the top if the range starts at the last layer whose density varies")
  call check(error, header_has(lines, n, 3, "Layers 2 to 4."), .true., more="v: the range found is again 2 to 4")
  call check_line(error, lines, n, "Layers:", 3, [2.0, 4.0], &
                  "v: the report starts at the range if that is below the layers whose density varies")
  call remove_files(([character(len=20) :: fu, fv]))
  call test_fixture_end(fx)
end subroutine test_selection

!> The normalized kinetic energy gradient term of a v-report is written if gradKEv is associated, whether or not
!! gradKEu is, but write_v_accel tests gradKEu for it (bug #148), so that check fails until the bug is fixed.
subroutine test_kev_without_keu(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(column_state), target :: st ! The arrays that are reported
  type(ocean_internal_state) :: MIS ! The pointers to the model state
  type(accel_diag_ptrs) :: ADp ! The accelerations
  type(cont_diag_ptrs) :: CDp ! The continuity terms
  type(directories) :: dirs ! The output directory
  type(PointAccel_CS), pointer :: CS => NULL() ! The control structure
  character(len=line_len) :: lines(max_lines) ! The lines of the output file
  real :: dt, vel_rpt ! The time step [T] and velocity threshold [L T-1]
  integer :: kr(2) ! The layers in the report
  integer :: n, i, J
  character(len=*), parameter :: fname = "pointaccel_kev.txt" ! The output file

  call remove_file(fname)
  call test_fixture_init(fx, "pointaccel_kev", ([character(len=60) :: 'V_TRUNC_FILE = '//fname]))
  call set_calendar_type(NOLEAP) ! The reports contain the date
  call fill_state(fx, st)
  call point_to_state(st, MIS, ADp, CDp, with_prev=.true., all_terms=.true.)
  nullify(ADp%gradKEu)
  dirs%output_directory = "./"
  call PointAccel_init(MIS, fx%Time, fx%G, fx%PF, fx%diag, dirs, CS)
  dt = dt_s * fx%US%s_to_T ; vel_rpt = 1.0 * fx%US%m_s_to_L_T
  i = fx%G%isc ; J = fx%G%jsc
  kr = [2, 4]

  call write_v_accel(i, J, st%v, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt)
  call read_lines(fname, lines, n)
  call check_line(error, lines, n, "KEv:", 1, fx%US%L_T_to_m_s*dt*st%KEv(i,J,kr), &
                  "kinetic energy gradient accelerations")
  call check_line(error, lines, n, "KEv:", 2, dt*st%KEv(i,J,kr) / (st%v(i,J,kr) - st%v_prev(i,J,kr)), &
                  "normalized kinetic energy terms are written without the u-term (bug #148)", norm_thr)
  call remove_file(fname)
  call test_fixture_end(fx)
end subroutine test_kev_without_keu

!> No more than the maximum number of columns are written by a PE, counting a column that is not written because
!! there is no file name for it.
subroutine test_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(column_state), target :: st ! The arrays that are reported
  type(ocean_internal_state) :: MIS ! The pointers to the model state
  type(accel_diag_ptrs) :: ADp ! The accelerations
  type(cont_diag_ptrs) :: CDp ! The continuity terms
  type(directories) :: dirs ! The output directory, left empty
  type(PointAccel_CS), pointer :: CS => NULL() ! The control structure
  character(len=line_len) :: lines(max_lines) ! The lines of the output file
  real :: dt, vel_rpt ! The time step [T] and velocity threshold [L T-1]
  integer :: n, k, nrec, isc, jsc
  character(len=*), parameter :: fu = "pointaccel_lim_u.txt" ! The output file

  call remove_file(fu)
  call test_fixture_init(fx, "pointaccel_lim", ([character(len=60) :: 'U_TRUNC_FILE = '//fu, &
                         'MAX_TRUNC_FILE_SIZE_PER_PE = 3']))
  call set_calendar_type(NOLEAP) ! The reports contain the date
  call fill_state(fx, st)
  call point_to_state(st, MIS, ADp, CDp, with_prev=.true., all_terms=.false.)
  call PointAccel_init(MIS, fx%Time, fx%G, fx%PF, fx%diag, dirs, CS)
  dt = dt_s * fx%US%s_to_T ; vel_rpt = 1.0 * fx%US%m_s_to_L_T
  isc = fx%G%isc ; jsc = fx%G%jsc

  ! V_TRUNC_FILE is empty, so this call writes nothing, but write_v_accel counts the column against the limit
  ! before it looks at the file name, so it uses up one of the 3 columns.
  call write_v_accel(isc, jsc, st%v, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt)
  ! Only the first two of these are written.
  call write_u_accel(isc, jsc+1, st%u, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt)
  call write_u_accel(isc+1, jsc+1, st%u, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt)
  call write_u_accel(isc+2, jsc+1, st%u, st%h, ADp, CDp, dt, fx%G, fx%GV, fx%US, CS, vel_rpt)
  ! The output directory was empty, so the file is in the working directory.
  call read_lines(fu, lines, n)
  nrec = 0
  do k=1,n ; if (index(lines(k), "U-velocity violation at") > 0) nrec = nrec + 1 ; enddo
  call check(error, nrec, 2, more="only 2 u-columns are written, as the v-column counts against the limit of 3")
  ! The header gives the PE, then i and j, as in "U-velocity violation at 0: 3, 4 (".  The columns are written in
  ! the order that they were given.
  call check(error, header_has(lines, n, 1, ": "//to_string(isc)//", "//to_string(jsc+1)//" ("), .true., &
             more="the first report is for the column with i = isc and j = jsc+1")
  call check(error, header_has(lines, n, 2, ": "//to_string(isc+1)//", "//to_string(jsc+1)//" ("), .true., &
             more="the second report is for the column with i = isc+1 and j = jsc+1")
  nrec = 0
  do k=1,n ; if (index(lines(k), "V-velocity violation at") > 0) nrec = nrec + 1 ; enddo
  call check(error, nrec, 0, more="the v-column is not written to the u-file")
  call remove_file(fu)
  call test_fixture_end(fx)
end subroutine test_limits

end module MOM_PointAccel_tests
