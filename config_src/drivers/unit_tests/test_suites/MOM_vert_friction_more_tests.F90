! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Further tests of the vertical viscosity: mixing of the Eulerian current together with the Stokes drift, the
!! original limit on the coupling coefficients of the older answer dates, the velocity accelerations that are
!! diagnosed and that underflow to zero, the truncation of fast flows while the columns are written out, the open
!! boundary velocities that are imposed after the implicit solve, the depth over which a direct wind stress is
!! spread when there is a bulk mixed layer, and the thicknesses, friction velocities and heights above the bottom
!! that are used next to open boundaries.
!!
!! As in MOM_vert_friction_tests, the expected values come from a separate solution in MKS units of the implicit
!! system for the velocities in a column, which is found with ref_solve, or from closed forms of the coupling
!! coefficients.  Most of the states vary from one point to another, so that using the values of a neighbouring
!! point gives a different answer, and the results are compared at every open velocity point.
module MOM_vert_friction_more_tests

use MOM_open_boundary, only : ocean_OBC_type, OBC_segment_type
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real, remove_files
use MOM_time_manager, only : set_calendar_type, NOLEAP
use MOM_verticalGrid, only : verticalGrid_type
use MOM_vert_friction, only : vertvisc, vertvisc_coef, vertvisc_limit_vel
use MOM_vert_friction_tests, only : vf_state, vf_setup, vf_finish, vf_fill, vf_coef, vf_run, vf_set_a
use MOM_vert_friction_tests, only : ref_solve, rho_ref, lotw_ref, absf_u, absf_v
use MOM_wave_interface, only : wave_parameters_CS
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: dt_s = 600.0    !< The time step of the viscosity calculation [s]

contains

!> Collect the tests of the vertical viscosity
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("mixing of the Eulerian current and the Stokes drift", test_stokes), &
    new_unittest("original limit on the coupling coefficients", test_old_answers), &
    new_unittest("accelerations that underflow are set to zero", test_accel_underflow), &
    new_unittest("truncation of fast flows with the columns written", test_trunc_files), &
    new_unittest("specified open boundary velocities are imposed", test_obc_specified), &
    new_unittest("direct stress depth with a bulk mixed layer", test_direct_nkml), &
    new_unittest("nonlocal stress velocities are solved without the Stokes drift", test_fpmix_solve), &
    new_unittest("friction velocity at open boundaries in the mixed layer coupling", test_obc_ustar), &
    new_unittest("thicknesses under ice shelves with open boundaries and harmonic viscosity", test_shelf_obc), &
    new_unittest("height above the bottom at open boundaries", test_obc_bbl) ]
end subroutine collect_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> A factor that varies from one point to another, as a function of the global indices of the point with local
!! indices (i,j), so that it does not depend on the domain decomposition [nondim]
real function pfac(fx, i, j, ci, cj)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: i  !< The local i-index of the point
  integer,                 intent(in) :: j  !< The local j-index of the point
  real,                    intent(in) :: ci !< The change of the factor per point in i [nondim]
  real,                    intent(in) :: cj !< The change of the factor per point in j [nondim]

  pfac = 1.0 + (ci * real(i + fx%G%idg_offset) + cj * real(j + fx%G%jdg_offset))
end function pfac

!> The function that is 1 at the bottom and goes to 0 far above the bottom boundary layer [nondim]
real function botfn(z)
  real, intent(in) :: z !< The height above the bottom divided by the boundary layer thickness [nondim]

  botfn = 1.0 / (1.0 + 0.09 * (z*z*z) * (z*z*z))
end function botfn

!> The largest difference between the zonal velocities at the open u-points and the profile uexp, in MKS units [m s-1]
real function dev_u(fx, st, uexp)
  type(test_fixture_type), intent(in) :: fx      !< The model setup
  type(vf_state),          intent(in) :: st      !< The state
  real,                    intent(in) :: uexp(:) !< The expected velocity in each layer [m s-1]
  integer :: i, j, k

  dev_u = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
    if (fx%G%mask2dCu(i,j) > 0.5) dev_u = max(dev_u, abs(st%u(i,j,k)*fx%US%L_T_to_m_s - uexp(k)))
  enddo ; enddo ; enddo
end function dev_u

!> The number of lines in a file that start with the given text, or 0 if the file does not exist, and the largest
!! number that follows the text on those lines
subroutine count_prefixed_lines(filename, prefix, n, vmax)
  character(len=*), intent(in)  :: filename !< The name of the file
  character(len=*), intent(in)  :: prefix   !< The text at the start of the lines that are counted
  integer,          intent(out) :: n        !< The number of lines that start with prefix
  real,             intent(out) :: vmax     !< The largest number on those lines, or 0 if there is none [arbitrary]
  ! Local variables
  character(len=400) :: line ! A line of the file
  real :: val     ! A number read from a line [arbitrary]
  integer :: unit, ios, ios2, pos, nxt
  logical :: exists

  n = 0 ; vmax = 0.0
  inquire(file=filename, exist=exists)
  if (.not.exists) return
  open(newunit=unit, file=filename, status='old', action='read')
  do
    read(unit, '(a)', iostat=ios) line
    if (ios /= 0) exit
    if (index(line, prefix) /= 1) cycle
    n = n + 1
    pos = len(prefix) + 1
    do ! Read each of the numbers that are separated by blanks
      do while (pos <= len(line))
        if (line(pos:pos) /= ' ') exit
        pos = pos + 1
      enddo
      if (pos > len(line)) exit
      nxt = index(line(pos:), ' ') ; if (nxt == 0) nxt = len(line) - pos + 2
      read(line(pos:pos+nxt-2), *, iostat=ios2) val
      if (ios2 == 0) vmax = max(vmax, val)
      pos = pos + nxt - 1
    enddo
  enddo
  close(unit)
end subroutine count_prefixed_lines

! ----------------------------------------------------------------------------------------------------------------
!  Tests
! ----------------------------------------------------------------------------------------------------------------

!> Test that with STOKES_MIXING_COMBINED the viscous solution is applied to the sum of the Eulerian velocity and the
!! Stokes drift, from which the Stokes drift is removed again afterwards
subroutine test_stokes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_stokes(error, "vfm_stokes", .false., "Stokes mixing")
end subroutine test_stokes

!> Test that with the nonlocal boundary layer stress (fpmix), the Stokes drift is removed from the velocities before the
!! viscous solution and added back after it
subroutine test_fpmix_solve(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_stokes(error, "vfm_fpsolve", .true., "fpmix")
end subroutine test_fpmix_solve

!> Check the viscous solution with a Stokes drift that varies from one point to another, which is added to the
!! velocities before the solve and removed after it with Stokes mixing, or the other way around with fpmix.  The
!! expected profile at each point is found with ref_solve for the Stokes drift of that point.
subroutine check_stokes(error, name, fpmix, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: name  !< The name of the test
  logical,          intent(in) :: fpmix !< If true, use fpmix, otherwise use Stokes mixing
  character(len=*), intent(in) :: label !< A label for failures
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  type(wave_parameters_CS), pointer :: Waves => NULL()
  real :: hm(5)  ! The layer thicknesses [m]
  real :: am(6)  ! The coupling coefficients [m s-1]
  real :: rm(5)  ! The Rayleigh drag velocities [m s-1]
  real :: uo(5), vo(5)   ! The velocities before the viscosity [m s-1]
  real :: usx(5), usy(5) ! The Stokes drift profiles, before they are multiplied by the factor of a point [m s-1]
  real :: us(5)  ! The Stokes drift at a point [m s-1]
  real :: un(5)  ! The expected velocities at a point [m s-1]
  real :: sgn    ! The sign with which the Stokes drift is added before the solve [nondim]
  real :: err_u, err_v, err_n ! The largest differences from the expected and Stokes-free solutions [m s-1]
  real :: scale  ! The largest expected velocity [m s-1]
  integer :: i, j, k

  hm = [50., 120., 300., 10., 80.] ; am = [0., 3.0e-3, 1.0e-3, 5.0e-3, 2.0e-4, 4.0e-3] ; rm = 0.0
  uo = [0.1, -0.2, 0.3, 0.05, -0.4] ; vo = [-0.3, 0.2, 0.1, -0.1, 0.25]
  usx = [0.20, 0.10, 0.02, 0.0, 0.0] ; usy = [-0.05, -0.04, 0.03, 0.01, 0.0]
  sgn = 1.0 ; if (fpmix) sgn = -1.0
  call vf_setup(fx, st, name, [ character(len=60) :: 'KV = 1.0e-3' ])
  call vf_fill(fx, st, hm, uo, vo)
  call vf_set_a(fx, st, hm, am)
  allocate(Waves)
  allocate(Waves%Us_x(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,5), Waves%Us_y(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,5))
  ! The Stokes drift changes from one point to another, so that the drift of a neighbouring point gives a different
  ! solution.
  do k=1,5
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
      Waves%Us_x(i,j,k) = (usx(k) * pfac(fx, i, j, 0.3, 0.5)) * fx%US%m_s_to_L_T
    enddo ; enddo
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      Waves%Us_y(i,j,k) = (usy(k) * pfac(fx, i, j, 0.5, 0.3)) * fx%US%m_s_to_L_T
    enddo ; enddo
  enddo
  if (fpmix) then
    call vertvisc(st%u, st%v, st%h, st%forces, st%visc, dt_s*fx%US%s_to_T, st%OBC, st%ADp, st%CDp, fx%G, fx%GV, &
                  fx%US, st%CS, fpmix=.true., Waves=Waves)
  else
    st%CS%StokesMixing = .true.
    call vertvisc(st%u, st%v, st%h, st%forces, st%visc, dt_s*fx%US%s_to_T, st%OBC, st%ADp, st%CDp, fx%G, fx%GV, &
                  fx%US, st%CS, Waves=Waves)
  endif
  err_u = 0.0 ; err_v = 0.0 ; scale = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.5) then
    us(:) = usx(:) * pfac(fx, i, j, 0.3, 0.5)
    call ref_solve(hm, am, rm, dt_s, 0.0, uo + sgn*us, un) ; un = un - sgn*us
    do k=1,5
      err_u = max(err_u, abs(st%u(i,j,k)*fx%US%L_T_to_m_s - un(k))) ; scale = max(scale, abs(un(k)))
    enddo
  endif ; enddo ; enddo
  do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.5) then
    us(:) = usy(:) * pfac(fx, i, j, 0.5, 0.3)
    call ref_solve(hm, am, rm, dt_s, 0.0, vo + sgn*us, un) ; un = un - sgn*us
    do k=1,5
      err_v = max(err_v, abs(st%v(i,j,k)*fx%US%L_T_to_m_s - un(k))) ; scale = max(scale, abs(un(k)))
    enddo
  endif ; enddo ; enddo
  call check_real(error, err_u / scale, 0.0, thr=1.0e-11, &
                  more=label//": u is the solution with the Stokes drift of its own point")
  call check_real(error, err_v / scale, 0.0, thr=1.0e-11, &
                  more=label//": v is the solution with the Stokes drift of its own point")
  ! The solution without the Stokes drift is a different one, so the two are distinguishable.
  call ref_solve(hm, am, rm, dt_s, 0.0, uo, un)
  err_n = dev_u(fx, st, un)
  call check(error, err_n > 1.0e-4, .true., more=label//": the Stokes drift changes the result of the solve")
  deallocate(Waves)
  call vf_finish(fx, st)
end subroutine check_stokes

!> Test that with a VERT_FRICTION_ANSWER_DATE before 20190101 the coupling coefficients are limited to a maximum
!! value, so that a very large viscosity gives a(K) = Kv / (h + 1e-10 dt Kv), with the default bottom boundary
!! condition, with a bottom drag law, with an extra viscosity in the bottom boundary layer, under ice shelves with
!! thin and thick top boundary layers, and in a law of the wall mixed layer.  The non-Boussinesq model always uses a
!! recent answer date, so that it does not limit the coupling.
subroutine test_old_answers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: kv      ! The viscosity [m2 s-1]
  real :: iam     ! The inverse of the largest coupling of the older answers, 1e-10 dt, or 0 [s m-1]
  real :: aexp(6) ! The expected coupling coefficients [m s-1]
  real :: a_bot_old, a_bot_new ! The bottom coupling with the old and new answer dates [m s-1]
  integer :: K
  real, parameter :: hm = 200.0 ! The layer thickness [m]

  kv = 1.0e9
  call vf_setup(fx, st, "vfm_old", [ character(len=60) :: 'KV = 1.0e9', 'VERT_FRICTION_ANSWER_DATE = 20180101' ])
  call check(error, st%CS%answer_date >= 20230701, .not.fx%GV%Boussinesq, &
             more="non-Boussinesq runs use a recent answer date")
  iam = 1.0e-10 * dt_s ; if (.not.fx%GV%Boussinesq) iam = 0.0
  call vf_fill(fx, st, [(hm, k=1,5)], [(0.0, k=1,5)], [(0.0, k=1,5)])
  call vf_coef(fx, st, dt_s)
  ! The older answer dates limit a(K) to 1e10 m per time step, a coupling that approaches 1/(1e-10 dt) = 1.67e7 m s-1
  ! for dt = 600 s.  Every interface has a closed form for uniform layers: Kv / (h + I_amax Kv) in the interior and
  ! Kv / (h/2 + I_amax Kv) at the bottom, with I_amax = 1e-10 dt.
  aexp(1) = 0.0
  do K=2,5 ; aexp(K) = kv / (hm + iam * kv) ; enddo
  aexp(6) = kv / (0.5*hm + iam * kv)
  call check_real(error, max_rel_dev_a(fx, st, aexp, .true.), 0.0, thr=1.0e-9, &
                  more="limited u coupling for the old answers")
  call check_real(error, max_rel_dev_a(fx, st, aexp, .false.), 0.0, thr=1.0e-9, &
                  more="limited v coupling for the old answers")
  a_bot_old = st%CS%a_u(fx%G%isc,fx%G%jsc,6) * (fx%US%s_to_T / fx%GV%m_to_H)
  call vf_finish(fx, st)

  call vf_setup(fx, st, "vfm_new", [ character(len=60) :: 'KV = 1.0e9', 'VERT_FRICTION_ANSWER_DATE = 20240101' ])
  call vf_fill(fx, st, [(hm, k=1,5)], [(0.0, k=1,5)], [(0.0, k=1,5)])
  call vf_coef(fx, st, dt_s)
  a_bot_new = st%CS%a_u(fx%G%isc,fx%G%jsc,6) * (fx%US%s_to_T / fx%GV%m_to_H)
  call check_real(error, a_bot_new, kv / (0.5*hm), rel=.true., thr=1.0e-9, more="unlimited bottom coupling")
  call check(error, a_bot_new > 1.5 * a_bot_old, fx%GV%Boussinesq, &
             more="the limit lowers the coupling of the old answers")
  call vf_finish(fx, st)

  ! With a bottom drag law whose viscosity is the interior one and whose boundary layer is thicker than the layers,
  ! the interior coupling is the same as above and the bottom one uses min(h/2, bbl_thick) = h/2.
  call vf_setup(fx, st, "vfm_old_bdl", [ character(len=60) :: 'KV = 1.0e9', 'VERT_FRICTION_ANSWER_DATE = 20180101', &
                'BOTTOMDRAGLAW = True' ])
  call vf_fill(fx, st, [(hm, k=1,5)], [(0.0, k=1,5)], [(0.0, k=1,5)])
  allocate(st%visc%Kv_bbl_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=kv*fx%GV%m2_s_to_HZ_T)
  allocate(st%visc%Kv_bbl_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=kv*fx%GV%m2_s_to_HZ_T)
  allocate(st%visc%bbl_thick_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=300.0*fx%US%m_to_Z)
  allocate(st%visc%bbl_thick_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=300.0*fx%US%m_to_Z)
  call vf_coef(fx, st, dt_s)
  call check_real(error, max_rel_dev_a(fx, st, aexp, .true.), 0.0, thr=1.0e-9, &
                  more="limited u coupling with a bottom drag law for the old answers")
  call check_real(error, max_rel_dev_a(fx, st, aexp, .false.), 0.0, thr=1.0e-9, &
                  more="limited v coupling with a bottom drag law for the old answers")
  call vf_finish(fx, st)

  ! With an extra viscosity in a bottom boundary layer of HBBL = 10 m, the interface K is (6 - K) h above the bottom.
  call vf_setup(fx, st, "vfm_old_xbbl", [ character(len=60) :: 'KV = 1.0e9', &
                'VERT_FRICTION_ANSWER_DATE = 20180101', 'KV_EXTRA_BBL = 2.0e9', 'HBBL = 10.0' ])
  call vf_fill(fx, st, [(hm, k=1,5)], [(0.0, k=1,5)], [(0.0, k=1,5)])
  call vf_coef(fx, st, dt_s)
  do K=2,5
    aexp(K) = (kv + 2.0e9*botfn(real(6-K)*hm/10.0)) / (hm + iam * (kv + 2.0e9*botfn(real(6-K)*hm/10.0)))
  enddo
  aexp(6) = (kv + 2.0e9) / (0.5*hm + iam * (kv + 2.0e9))
  call check_real(error, max_rel_dev_a(fx, st, aexp, .true.), 0.0, thr=1.0e-9, &
                  more="limited u coupling with an extra bottom viscosity for the old answers")
  call check_real(error, max_rel_dev_a(fx, st, aexp, .false.), 0.0, thr=1.0e-9, &
                  more="limited v coupling with an extra bottom viscosity for the old answers")
  call vf_finish(fx, st)

  ! Under an ice shelf the coupling to the shelf is Kv_tbl / (tbl_thick + I_amax Kv_tbl) for a top boundary layer
  ! that is thinner than half of the top layer, and Kv_tbl / (h/2 + I_amax Kv_tbl) for a thicker one.
  call check_old_shelf(error, 50.0, iam, "thin top boundary layer")
  call check_old_shelf(error, 300.0, iam, "thick top boundary layer")

  ! In a law of the wall mixed layer of 500 m with the long time step of 1e6 s, the mixed layer coupling is
  ! visc_ml / ((h(k) + h(k-1))/4 + I_amax visc_ml / 2).
  call check_old_ml(error)
end subroutine test_old_answers

!> The largest difference between the coupling coefficients at the open u-points (or v-points) and the expected
!! values, in MKS units, relative to the expected value at each interface [nondim]
real function max_rel_dev_a(fx, st, aexp, on_u)
  type(test_fixture_type), intent(in) :: fx      !< The model setup
  type(vf_state),          intent(in) :: st      !< The state
  real,                    intent(in) :: aexp(:) !< The expected coupling coefficients across each interface [m s-1]
  logical,                 intent(in) :: on_u    !< If true, check the u-points, otherwise the v-points
  real :: a_mks ! A coupling coefficient in MKS units [m s-1]
  integer :: i, j, K

  max_rel_dev_a = 0.0
  if (on_u) then
    do K=1,fx%GV%ke+1 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.5) then
      a_mks = st%CS%a_u(i,j,K) * (fx%US%s_to_T / fx%GV%m_to_H)
      if (aexp(K) == 0.0) then ; max_rel_dev_a = max(max_rel_dev_a, abs(a_mks))
      else ; max_rel_dev_a = max(max_rel_dev_a, abs(a_mks - aexp(K)) / abs(aexp(K))) ; endif
    endif ; enddo ; enddo ; enddo
  else
    do K=1,fx%GV%ke+1 ; do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.5) then
      a_mks = st%CS%a_v(i,j,K) * (fx%US%s_to_T / fx%GV%m_to_H)
      if (aexp(K) == 0.0) then ; max_rel_dev_a = max(max_rel_dev_a, abs(a_mks))
      else ; max_rel_dev_a = max(max_rel_dev_a, abs(a_mks - aexp(K)) / abs(aexp(K))) ; endif
    endif ; enddo ; enddo ; enddo
  endif
end function max_rel_dev_a

!> Check the coupling to an ice shelf above uniform layers of 200 m with the older answer dates
subroutine check_old_shelf(error, tbl, iam, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real,             intent(in) :: tbl   !< The thickness of the top boundary layer [m]
  real,             intent(in) :: iam   !< The inverse of the largest coupling, or 0 [s m-1]
  character(len=*), intent(in) :: label !< A label for failures
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: kvt     ! The viscosity of the top boundary layer [m2 s-1]
  real :: a1_exp  ! The expected coupling to the ice shelf [m s-1]
  real :: err_u, err_v ! The largest relative differences from the expected coupling [nondim]
  integer :: i, j, k
  real, parameter :: hm = 200.0 ! The layer thickness [m]

  kvt = 1.0e9
  call vf_setup(fx, st, "vfm_old_shelf", [ character(len=60) :: 'KV = 1.0e-3', &
                'VERT_FRICTION_ANSWER_DATE = 20180101' ])
  call vf_fill(fx, st, [(hm, k=1,5)], [(0.0, k=1,5)], [(0.0, k=1,5)])
  allocate(st%forces%frac_shelf_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=1.0)
  allocate(st%forces%frac_shelf_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=1.0)
  allocate(st%visc%tbl_thick_shelf_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=tbl*fx%US%m_to_Z)
  allocate(st%visc%tbl_thick_shelf_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=tbl*fx%US%m_to_Z)
  allocate(st%visc%Kv_tbl_shelf_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=kvt*fx%GV%m2_s_to_HZ_T)
  allocate(st%visc%Kv_tbl_shelf_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=kvt*fx%GV%m2_s_to_HZ_T)
  call vf_coef(fx, st, dt_s)
  a1_exp = kvt / (min(tbl, 0.5*hm) + iam * kvt)
  err_u = 0.0 ; err_v = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.5) then
    err_u = max(err_u, abs(st%CS%a1_shelf_u(i,j) * (fx%US%s_to_T / fx%GV%m_to_H) - a1_exp) / a1_exp)
  endif ; enddo ; enddo
  do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.5) then
    err_v = max(err_v, abs(st%CS%a1_shelf_v(i,j) * (fx%US%s_to_T / fx%GV%m_to_H) - a1_exp) / a1_exp)
  endif ; enddo ; enddo
  call check_real(error, err_u, 0.0, thr=1.0e-9, more="limited u coupling to an ice shelf, "//label)
  call check_real(error, err_v, 0.0, thr=1.0e-9, more="limited v coupling to an ice shelf, "//label)
  call vf_finish(fx, st)
end subroutine check_old_shelf

!> Check the coupling in a law of the wall mixed layer of 500 m above uniform layers of 200 m with the older answer
!! dates, for a friction velocity of 1 m s-1 and a time step of 1e6 s, for which the limit changes the coupling
!! by about 2e-5
subroutine check_old_ml(error)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: iam     ! The inverse of the largest coupling, or 0 [s m-1]
  real :: a_ml    ! The coupling without the limit [m s-1]
  real :: a_floor ! The law of the wall floor, which is not used here [m s-1]
  real :: visc_ml ! The mixed layer viscosity [m2 s-1]
  real :: ex      ! The expected coupling [m s-1]
  real :: err_u, err_v ! The largest relative differences from the expected coupling [nondim]
  real :: change  ! The smallest relative change of the coupling from the limit [nondim]
  integer :: i, j, k
  real, parameter :: hm = 200.0   ! The layer thickness [m]
  real, parameter :: hml = 500.0  ! The mixed layer thickness [m]
  real, parameter :: ustar = 1.0  ! The friction velocity [m s-1]
  real, parameter :: dt_ml = 1.0e6 ! The time step [s]

  call vf_setup(fx, st, "vfm_old_ml", [ character(len=60) :: 'KV = 1.0e-4', &
                'VERT_FRICTION_ANSWER_DATE = 20180101', 'HMIX_FIXED = 500.0', 'FIXED_DEPTH_LOTW_ML = True' ])
  iam = 1.0e-10 * dt_ml ; if (.not.fx%GV%Boussinesq) iam = 0.0
  call vf_fill(fx, st, [(hm, k=1,5)], [(0.0, k=1,5)], [(0.0, k=1,5)])
  st%forces%ustar(:,:) = ustar * (fx%US%m_to_Z * fx%US%T_to_s)
  call vf_coef(fx, st, dt_ml)
  err_u = 0.0 ; err_v = 0.0 ; change = 1.0
  ! The interfaces K = 2 and 3, at 200 and 400 m, are in the mixed layer.
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.5) then
    do k=2,3
      call lotw_ref(real(k-1)*hm, hml, absf_u(fx, i, j), ustar, 0.41, 2.0*hm, a_ml, a_floor)
      visc_ml = a_ml * (0.5 * hm)
      ex = visc_ml / (0.5 * hm + 0.5 * iam * visc_ml)
      change = min(change, abs(a_ml - ex) / ex)
      err_u = max(err_u, abs(st%CS%a_u(i,j,k) * (fx%US%s_to_T / fx%GV%m_to_H) - ex) / ex)
    enddo
  endif ; enddo ; enddo
  do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.5) then
    do k=2,3
      call lotw_ref(real(k-1)*hm, hml, absf_v(fx, i, j), ustar, 0.41, 2.0*hm, a_ml, a_floor)
      visc_ml = a_ml * (0.5 * hm)
      ex = visc_ml / (0.5 * hm + 0.5 * iam * visc_ml)
      err_v = max(err_v, abs(st%CS%a_v(i,j,k) * (fx%US%s_to_T / fx%GV%m_to_H) - ex) / ex)
    enddo
  endif ; enddo ; enddo
  call check_real(error, err_u, 0.0, thr=1.0e-9, more="limited u coupling in the mixed layer for the old answers")
  call check_real(error, err_v, 0.0, thr=1.0e-9, more="limited v coupling in the mixed layer for the old answers")
  call check(error, change > 1.0e-6, fx%GV%Boussinesq, more="the limit changes the mixed layer coupling")
  call vf_finish(fx, st)
end subroutine check_old_ml

!> Test the diagnosed accelerations of the viscosity and of the surface stress, which are zero where the change of
!! the velocity over the time step is smaller than the underflow velocity
subroutine test_accel_underflow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real :: hm(5)          ! The layer thicknesses [m]
  real :: am(6), am2(6)  ! The coupling coefficients of the two parts, before they are varied [m s-1]
  real :: rm(5)          ! The Rayleigh drag velocities [m s-1]
  real :: uo(5), vo(5)   ! The velocities before the viscosity [m s-1]
  real :: un(5), vn(5)   ! The expected velocities at a point [m s-1]
  real :: zero(5)        ! Velocities of zero [m s-1]
  integer :: i, j

  hm = [100., 100., 100., 100., 100.] ; rm = 0.0 ; zero = 0.0
  ! The weak coupling across the first interface and the small differences of the velocities of the first three
  ! layers make the first layer change by about 0.3 times VEL_UNDERFLOW and the second by 6 to 17 times it, so
  ! that both a smaller and a larger underflow velocity change the diagnosed accelerations.
  am = [0., 1.0e-3, 1.0e-3, 2.0e-3, 1.0e-3, 1.0e-3]
  uo = [0.1, 0.1 + 5.0e-5, 0.1 + 1.75e-3, 0.05, -0.2] ; vo = [-0.3, -0.3 - 6.0e-5, -0.3 - 2.0e-3, 0.1, 0.25]
  call vf_setup(fx, st, "vfm_accel", [ character(len=60) :: 'KV = 1.0e-3', 'VEL_UNDERFLOW = 1.0e-6' ])
  allocate(st%ADp%du_dt_visc(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,5), source=0.0)
  allocate(st%ADp%dv_dt_visc(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,5), source=0.0)
  allocate(st%ADp%du_dt_str(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,5), source=0.0)
  allocate(st%ADp%dv_dt_str(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,5), source=0.0)
  call vf_fill(fx, st, hm, uo, vo)
  call set_a_varied(fx, st, hm, am)
  call vf_run(fx, st, dt_s)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.5) then
    call ref_solve(hm, am * pfac(fx, i, j, 0.04, 0.03), rm, dt_s, 0.0, uo, un)
    call check_accel(error, st%ADp%du_dt_visc(i,j,:) * fx%US%L_T2_to_m_s2, un - uo, 0.0, [0.1, 0.6], [3.0, 30.0], &
                     "du_dt_visc")
  endif ; enddo ; enddo
  do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.5) then
    call ref_solve(hm, am * pfac(fx, i, j, 0.04, 0.03), rm, dt_s, 0.0, vo, vn)
    call check_accel(error, st%ADp%dv_dt_visc(i,j,:) * fx%US%L_T2_to_m_s2, vn - vo, 0.0, [0.1, 0.6], [3.0, 30.0], &
                     "dv_dt_visc")
  endif ; enddo ; enddo

  ! The accelerations from the surface stress start from rest, and the coupling is set so that the second layer
  ! changes by about 5 to 15 times VEL_UNDERFLOW, the third by about 0.1 to 0.4 times it, and the deeper layers by
  ! much less.
  am2 = [0., 3.0e-3, 4.0e-3, 1.0e-5, 1.0e-5, 1.0e-3]
  call vf_fill(fx, st, hm, uo, vo)
  call set_a_varied(fx, st, hm, am2)
  st%forces%taux(:,:) = 0.1 * fx%US%Pa_to_RLZ_T2 ; st%forces%tauy(:,:) = -0.08 * fx%US%Pa_to_RLZ_T2
  call vf_run(fx, st, dt_s)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.5) then
    call ref_solve(hm, am2 * pfac(fx, i, j, 0.04, 0.03), rm, dt_s, dt_s * 0.1 / rho_ref(fx), zero, un)
    call check_accel(error, st%ADp%du_dt_str(i,j,:) * fx%US%L_T2_to_m_s2, un, 0.5, [0.05, 0.6], [3.0, 30.0], &
                     "du_dt_str")
  endif ; enddo ; enddo
  do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.5) then
    call ref_solve(hm, am2 * pfac(fx, i, j, 0.04, 0.03), rm, dt_s, -dt_s * 0.08 / rho_ref(fx), zero, vn)
    call check_accel(error, st%ADp%dv_dt_str(i,j,:) * fx%US%L_T2_to_m_s2, vn, 0.5, [0.05, 0.6], [3.0, 30.0], &
                     "dv_dt_str")
  endif ; enddo ; enddo
  call vf_finish(fx, st)
end subroutine test_accel_underflow

!> Set the coupling coefficients and effective thicknesses with vf_set_a, then multiply the coupling coefficients at
!! each velocity point by a factor of that point, pfac(fx, i, j, 0.04, 0.03)
subroutine set_a_varied(fx, st, hm, am)
  type(test_fixture_type), intent(in)    :: fx    !< The model setup
  type(vf_state),          intent(inout) :: st    !< The state
  real,                    intent(in)    :: hm(:) !< The effective layer thicknesses [m]
  real,                    intent(in)    :: am(:) !< The coupling coefficients at the interfaces [m s-1]
  integer :: i, j

  call vf_set_a(fx, st, hm, am)
  do j=lbound(st%CS%a_u,2),ubound(st%CS%a_u,2) ; do i=lbound(st%CS%a_u,1),ubound(st%CS%a_u,1)
    st%CS%a_u(i,j,:) = st%CS%a_u(i,j,:) * pfac(fx, i, j, 0.04, 0.03)
  enddo ; enddo
  do j=lbound(st%CS%a_v,2),ubound(st%CS%a_v,2) ; do i=lbound(st%CS%a_v,1),ubound(st%CS%a_v,1)
    st%CS%a_v(i,j,:) = st%CS%a_v(i,j,:) * pfac(fx, i, j, 0.04, 0.03)
  enddo ; enddo
end subroutine set_a_varied

!> Check the diagnosed accelerations in a column against the change of the velocities over the time step dt_s, which
!! is set to zero where it is less than the underflow velocity of 1e-6 m s-1, and check that the first layer that
!! underflows and the last one that does not have changes within the given ranges, as the test is set up.
subroutine check_accel(error, accel, dvel, tol_uf, rng_lo, rng_hi, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real,             intent(in) :: accel(:)  !< The diagnosed accelerations [m s-2]
  real,             intent(in) :: dvel(:)   !< The expected changes of the velocities over the time step [m s-1]
  real,             intent(in) :: tol_uf    !< The tolerance for the layers that do not underflow, in units of the
                                            !! underflow velocity, or 0 for a relative tolerance of 1e-7 [nondim]
  real,             intent(in) :: rng_lo(2) !< The range of the largest change that underflows, in units of the
                                            !! underflow velocity [nondim]
  real,             intent(in) :: rng_hi(2) !< The range of the smallest change that does not underflow, in units of
                                            !! the underflow velocity [nondim]
  character(len=*), intent(in) :: label     !< A label for failures
  real :: big_uf   ! The largest change that underflows [m s-1]
  real :: small_ok ! The smallest change that does not underflow [m s-1]
  integer :: k, n_bad
  real, parameter :: vel_uf = 1.0e-6 ! The underflow velocity [m s-1]

  n_bad = 0 ; big_uf = 0.0 ; small_ok = huge(1.0)
  do k=1,size(dvel)
    if (abs(dvel(k)) < vel_uf) then
      big_uf = max(big_uf, abs(dvel(k)))
      if (accel(k) /= 0.0) n_bad = n_bad + 1
    else
      small_ok = min(small_ok, abs(dvel(k)))
      if (tol_uf > 0.0) then
        if (abs(accel(k) - dvel(k) / dt_s) > tol_uf * vel_uf / dt_s) n_bad = n_bad + 1
      else
        if (abs(accel(k) - dvel(k) / dt_s) > 1.0e-7 * abs(dvel(k) / dt_s)) n_bad = n_bad + 1
      endif
    endif
  enddo
  call check(error, n_bad, 0, more=label//" is the change over the time step, with exact zeros where it underflows")
  call check(error, (big_uf >= rng_lo(1)*vel_uf) .and. (big_uf <= rng_lo(2)*vel_uf), .true., &
             more=label//": a layer changes by a little less than the underflow velocity")
  call check(error, (small_ok >= rng_hi(1)*vel_uf) .and. (small_ok <= rng_hi(2)*vel_uf), .true., &
             more=label//": a layer changes by a little more than the underflow velocity")
end subroutine check_accel

!> Test that velocities that are faster than the CFL limit are truncated when the columns are being written to files,
!! with the area of the upwind cell, that velocities below VEL_UNDERFLOW are set to zero, and that the columns with
!! velocities above CFL_REPORT are written with their velocities before the truncation
subroutine test_trunc_files(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  real, allocatable :: areaT_save(:,:)  ! The saved areas of the cells [L2 ~> m2]
  real, allocatable :: IareaT_save(:,:) ! The saved inverse areas of the cells [L-2 ~> m-2]
  real, allocatable :: u_exp(:,:,:)     ! The expected zonal velocities [m s-1]
  real, allocatable :: v_exp(:,:,:)     ! The expected meridional velocities [m s-1]
  real :: cfl(4)    ! The CFL numbers of the second layer in the four classes of points [nondim]
  real :: vlim      ! The velocity with a CFL number of 1 with the upwind cell [m s-1]
  real :: sgn       ! The direction of the flow at a point [nondim]
  real :: err_u, err_v ! The largest differences from the expected velocities [m s-1]
  real :: cfl_max_u, cfl_max_v ! The largest CFL numbers in the files [nondim]
  integer :: i, j, k, cls, n_trunc, n_wu, n_wv, nl_u, nl_v, iup, jup
  logical :: exact_zero
  real, parameter :: dt_long = 1000.0 ! The time step [s]

  cfl = [0.37, 0.43, 0.48, 0.9]
  call remove_files([character(len=40) :: 'vfm_trunc_u.txt', 'vfm_trunc_v.txt'])
  call set_calendar_type(NOLEAP)
  call vf_setup(fx, st, "vfm_tpos", [ character(len=60) :: 'KV = 1.0e-3', 'CFL_TRUNCATE = 0.5', 'CFL_REPORT = 0.4', &
                'VEL_UNDERFLOW = 1.0e-6', 'U_TRUNC_FILE = vfm_trunc_u.txt', 'V_TRUNC_FILE = vfm_trunc_v.txt' ], &
                accel=.true.)
  ! The areas of the cells vary, by at least 9% between neighbouring cells, so that the limit and the CFL numbers
  ! depend on which cell is upwind.  They are restored at the end.
  allocate(areaT_save, source=fx%G%areaT) ; allocate(IareaT_save, source=fx%G%IareaT)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    fx%G%areaT(i,j) = areaT_save(i,j) * pfac(fx, i, j, 0.3, 0.3)
    fx%G%IareaT(i,j) = 1.0 / fx%G%areaT(i,j)
  enddo ; enddo
  call vf_fill(fx, st, [(200.0, k=1,5)], [(0.0, k=1,5)], [(0.0, k=1,5)])
  call vf_coef(fx, st, dt_long)
  allocate(u_exp(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,5), source=0.0)
  allocate(v_exp(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,5), source=0.0)
  ! In each column the second layer has a CFL number of 0.37 (not reported), 0.43 or 0.48 (reported but not
  ! truncated) or 0.9 (truncated to 0.9 CFL_TRUNCATE), with a direction that changes from one point to another, the
  ! third layer is below VEL_UNDERFLOW and the fourth just above it.  The CFL numbers are close enough to CFL_REPORT
  ! and CFL_TRUNCATE that the area of the downwind cell would change which columns are reported or truncated.
  n_trunc = 0 ; n_wu = 0 ; n_wv = 0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.5) then
    call trunc_class(fx, i, j, cls, sgn)
    iup = i ; if (sgn < 0.0) iup = i + 1
    vlim = fx%G%areaT(iup,j) * fx%US%L_to_m / (dt_long * fx%G%dy_Cu(i,j))
    st%u(i,j,:) = [3.0, sgn*cfl(cls)*vlim, 1.0e-7, 3.0e-6, -5.0] * fx%US%m_s_to_L_T
    u_exp(i,j,:) = [3.0, sgn*cfl(cls)*vlim, 0.0, 3.0e-6, -5.0]
    if (cls == 4) u_exp(i,j,2) = sgn * 0.9 * 0.5 * vlim
    if ((cls == 4) .and. (i >= fx%G%isc) .and. (i <= fx%G%iec)) n_trunc = n_trunc + 1
    if (cls >= 2) n_wu = n_wu + 1
  endif ; enddo ; enddo
  do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.5) then
    call trunc_class(fx, i, j+1, cls, sgn)
    jup = j ; if (sgn < 0.0) jup = j + 1
    vlim = fx%G%areaT(i,jup) * fx%US%L_to_m / (dt_long * fx%G%dx_Cv(i,j))
    st%v(i,j,:) = [-3.0, sgn*cfl(cls)*vlim, -1.0e-7, -3.0e-6, 5.0] * fx%US%m_s_to_L_T
    v_exp(i,j,:) = [-3.0, sgn*cfl(cls)*vlim, 0.0, -3.0e-6, 5.0]
    if (cls == 4) v_exp(i,j,2) = sgn * 0.9 * 0.5 * vlim
    if ((cls == 4) .and. (j >= fx%G%jsc) .and. (j <= fx%G%jec)) n_trunc = n_trunc + 1
    if (cls >= 2) n_wv = n_wv + 1
  endif ; enddo ; enddo
  call vertvisc_limit_vel(st%u, st%v, st%h, st%ADp, st%CDp, st%forces, st%visc, dt_long*fx%US%s_to_T, fx%G, fx%GV, &
                          fx%US, st%CS)
  err_u = 0.0 ; err_v = 0.0 ; exact_zero = .true.
  do k=1,5
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.5) then
      err_u = max(err_u, abs(st%u(i,j,k)*fx%US%L_T_to_m_s - u_exp(i,j,k)) / max(abs(u_exp(i,j,k)), 1.0e-6))
      if ((k == 3) .and. (st%u(i,j,k) /= 0.0)) exact_zero = .false.
    endif ; enddo ; enddo
    do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.5) then
      err_v = max(err_v, abs(st%v(i,j,k)*fx%US%L_T_to_m_s - v_exp(i,j,k)) / max(abs(v_exp(i,j,k)), 1.0e-6))
      if ((k == 3) .and. (st%v(i,j,k) /= 0.0)) exact_zero = .false.
    endif ; enddo ; enddo
  enddo
  call check_real(error, err_u, 0.0, thr=1.0e-9, &
                  more="u above the limit of its upwind cell is set to 0.9 of that limit, the rest is unchanged")
  call check_real(error, err_v, 0.0, thr=1.0e-9, &
                  more="v above the limit of its upwind cell is set to 0.9 of that limit, the rest is unchanged")
  call check(error, exact_zero, .true., more="the velocities below VEL_UNDERFLOW are exactly zero")
  call check(error, st%ntrunc, n_trunc, more="the truncations in the computational domain are counted")
  call check(error, (n_trunc > 0) .and. (n_wu > n_trunc), .true., &
             more="some columns are reported without being truncated")
  fx%G%areaT(:,:) = areaT_save(:,:) ; fx%G%IareaT(:,:) = IareaT_save(:,:)
  call vf_finish(fx, st)
  ! Each column with a CFL number above CFL_REPORT is written once, with a line for its CFL numbers, and the
  ! numbers are those of the velocities before they are truncated.
  call count_prefixed_lines('vfm_trunc_u.txt', 'CFL u:', nl_u, cfl_max_u)
  call count_prefixed_lines('vfm_trunc_v.txt', 'CFL v:', nl_v, cfl_max_v)
  call check(error, nl_u, n_wu, more="the u columns with CFL numbers above CFL_REPORT are written")
  call check(error, nl_v, n_wv, more="the v columns with CFL numbers above CFL_REPORT are written")
  call check_real(error, cfl_max_u, 0.9, thr=2.0e-3, more="the u velocities are written before the truncation")
  call check_real(error, cfl_max_v, 0.9, thr=2.0e-3, more="the v velocities are written before the truncation")
  call remove_files([character(len=40) :: 'vfm_trunc_u.txt', 'vfm_trunc_v.txt'])
  deallocate(areaT_save, IareaT_save, u_exp, v_exp)
end subroutine test_trunc_files

!> The class of a velocity point for test_trunc_files, from 1 to 4, and the direction of the flow there, which
!! depend on the global indices of the point
subroutine trunc_class(fx, i, j, cls, sgn)
  type(test_fixture_type), intent(in)  :: fx  !< The model setup
  integer,                 intent(in)  :: i   !< The local i-index of the point
  integer,                 intent(in)  :: j   !< The local j-index of the point
  integer,                 intent(out) :: cls !< The class of the point
  real,                    intent(out) :: sgn !< The direction of the flow [nondim]
  integer :: gi, gj ! The global indices

  gi = i + fx%G%idg_offset ; gj = j + fx%G%jdg_offset
  cls = 1 + modulo(gi + 2*gj, 4)
  sgn = 1.0 ; if (modulo(gi + gj, 2) == 1) sgn = -1.0
end subroutine trunc_class

!> Test that the velocities of segments with specified normal velocities are imposed on the velocities after the
!! viscous solution, along the segments and in each layer, and that other velocities are not changed
subroutine test_obc_specified(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  type(ocean_OBC_type), pointer :: OBC => NULL()
  real :: hm(5)          ! The layer thicknesses [m]
  real :: am(6)          ! The coupling coefficients [m s-1]
  real :: rm(5)          ! The Rayleigh drag velocities [m s-1]
  real :: uo(5), vo(5)   ! The velocities before the viscosity [m s-1]
  real :: un(5), vn(5)   ! The viscous solutions [m s-1]
  real :: err_u, err_v   ! The largest differences of the velocities from the expected ones [m s-1]
  real :: ue             ! An expected velocity [m s-1]
  integer :: k, i, j, Iseg, Jseg, Ioff, n_imposed
  logical :: on_seg

  hm = [50., 120., 300., 10., 80.] ; am = [0., 3.0e-3, 1.0e-3, 5.0e-3, 2.0e-4, 4.0e-3] ; rm = 0.0
  uo = [0.1, -0.2, 0.3, 0.05, -0.4] ; vo = [-0.3, 0.2, 0.1, -0.1, 0.25]
  call vf_setup(fx, st, "vfm_obc", [ character(len=60) :: 'KV = 1.0e-3' ])
  call vf_fill(fx, st, hm, uo, vo)
  call vf_set_a(fx, st, hm, am)
  ! An east-west segment at Iseg that covers the first two rows only, a north-south segment at Jseg that covers the
  ! points with i > isc only, and an east-west segment at Ioff whose velocities are not specified.  The specified
  ! velocities change along the segments, with depth, and from one velocity point to the next.
  Iseg = fx%G%isc + 1 ; Jseg = fx%G%jsc ; Ioff = fx%G%isc + 2
  allocate(OBC)
  OBC%number_of_segments = 3
  allocate(OBC%segment(1:3))
  OBC%segment(1)%specified = .true. ; OBC%segment(1)%is_E_or_W = .true. ; OBC%segment(1)%is_N_or_S = .false.
  OBC%segment(1)%HI%IsdB = Iseg ; OBC%segment(1)%HI%jsd = fx%G%jsc ; OBC%segment(1)%HI%jed = fx%G%jsc + 1
  OBC%segment(2)%specified = .true. ; OBC%segment(2)%is_N_or_S = .true. ; OBC%segment(2)%is_E_or_W = .false.
  OBC%segment(2)%HI%JsdB = Jseg ; OBC%segment(2)%HI%isd = fx%G%isc + 1 ; OBC%segment(2)%HI%ied = fx%G%iec
  OBC%segment(3)%specified = .false. ; OBC%segment(3)%is_E_or_W = .true. ; OBC%segment(3)%is_N_or_S = .false.
  OBC%segment(3)%HI%IsdB = Ioff ; OBC%segment(3)%HI%jsd = fx%G%jsc ; OBC%segment(3)%HI%jed = fx%G%jec
  allocate(OBC%segment(1)%normal_vel(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,5))
  allocate(OBC%segment(3)%normal_vel(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,5))
  allocate(OBC%segment(2)%normal_vel(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,5))
  do k=1,5
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
      OBC%segment(1)%normal_vel(i,j,k) = seg_vel(fx, i, j, k, 0.37) * fx%US%m_s_to_L_T
      OBC%segment(3)%normal_vel(i,j,k) = seg_vel(fx, i, j, k, 0.6) * fx%US%m_s_to_L_T
    enddo ; enddo
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      OBC%segment(2)%normal_vel(i,j,k) = seg_vel(fx, i, j, k, -0.21) * fx%US%m_s_to_L_T
    enddo ; enddo
  enddo
  st%OBC => OBC
  call vf_run(fx, st, dt_s)
  call ref_solve(hm, am, rm, dt_s, 0.0, uo, un)
  call ref_solve(hm, am, rm, dt_s, 0.0, vo, vn)
  err_u = 0.0 ; err_v = 0.0 ; n_imposed = 0
  do k=1,5
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.5) then
      on_seg = (i == Iseg) .and. (j <= fx%G%jsc + 1)
      ue = un(k) ; if (on_seg) ue = seg_vel(fx, i, j, k, 0.37)
      if (on_seg) n_imposed = n_imposed + 1
      err_u = max(err_u, abs(st%u(i,j,k)*fx%US%L_T_to_m_s - ue))
    endif ; enddo ; enddo
    do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.5) then
      on_seg = (j == Jseg) .and. (i > fx%G%isc)
      ue = vn(k) ; if (on_seg) ue = seg_vel(fx, i, j, k, -0.21)
      if (on_seg) n_imposed = n_imposed + 1
      err_v = max(err_v, abs(st%v(i,j,k)*fx%US%L_T_to_m_s - ue))
    endif ; enddo ; enddo
  enddo
  call check_real(error, err_u / maxval(abs(un)), 0.0, thr=1.0e-11, &
                  more="u is the specified velocity on the specified segment and the viscous solution elsewhere")
  call check_real(error, err_v / maxval(abs(vn)), 0.0, thr=1.0e-11, &
                  more="v is the specified velocity on the specified segment and the viscous solution elsewhere")
  call check(error, n_imposed, 5*(2 + (fx%G%iec - fx%G%isc)), more="the number of imposed velocities")
  call check(error, abs(un(1) - seg_vel(fx, Ioff, fx%G%jsc, 1, 0.6)) > 0.01, .true., &
             more="the velocity of the segment that is not specified differs from the solution")
  st%OBC => NULL()
  deallocate(OBC)
  call vf_finish(fx, st)
end subroutine test_obc_specified

!> The normal velocity of a segment for test_obc_specified, which changes with depth and from one velocity point
!! to another [m s-1]
real function seg_vel(fx, i, j, k, base)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  integer,                 intent(in) :: i    !< The local i-index of the point
  integer,                 intent(in) :: j    !< The local j-index of the point
  integer,                 intent(in) :: k    !< The layer
  real,                    intent(in) :: base !< The velocity at the global point (0,0) at the surface [m s-1]

  seg_vel = base + ((0.05*real(k) + 0.02*real(j + fx%G%jdg_offset)) + 0.07*real(i + fx%G%idg_offset))
end function seg_vel

!> Test that HMIX_STRESS is used with a bulk mixed layer (GV%nkml >= 1), where it has no default and a missing value
!! would be a fatal error, which is not tested here.  The stress is spread over the top HMIX_STRESS of the mean of the
!! thicknesses on either side of each velocity point, with thicknesses and stresses that vary from one point to
!! another.
subroutine test_direct_nkml(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  type(verticalGrid_type), pointer :: GV => NULL() ! The shared vertical grid
  real :: uo(5)   ! The velocities before the stress [m s-1]
  real :: hk(5)   ! The layer thicknesses before they are varied [m]
  real :: ha(5)   ! The mean thicknesses on either side of a velocity point [m]
  real :: du(5)   ! The expected changes of the velocities [m s-1]
  real :: taup    ! The stress at a point [Pa]
  real :: err_u, err_v ! The largest differences from the expected changes [m s-1]
  real :: scale   ! The largest expected change [m s-1]
  integer :: i, j, k, n_part2, n_u
  real, parameter :: hmix = 150.0 ! The depth over which the stress is applied [m]
  real, parameter :: tau = 0.1    ! The wind stress before it is varied [Pa]

  uo = [0.1, 0.2, -0.1, 0.0, 0.3] ; hk = [50., 70., 100., 300., 400.]
  ! The shared vertical grid is set up by a first, unused fixture, so that the number of layers in the mixed layer
  ! can be given before the viscosity is initialized, and is restored at the end.
  call vf_setup(fx, st, "vfm_nkml0", [ character(len=60) :: 'KV = 0.0' ])
  GV => fx%GV
  call vf_finish(fx, st)
  GV%nkml = 2
  call vf_setup(fx, st, "vfm_nkml", [ character(len=60) :: 'KV = 0.0', 'DIRECT_STRESS = True', &
                'HMIX_STRESS = 150.0' ])
  call check_real(error, st%CS%Hmix_stress / fx%GV%m_to_H, hmix, rel=.true., thr=1.0e-12, &
                  more="HMIX_STRESS with a mixed layer")
  call vf_fill(fx, st, hk, uo, uo)
  ! The thicknesses are multiplied by factors from 1.05 to 1.6, so that the top 150 m end in the second layer at some
  ! points and in the third at others.  Every column is deeper than HMIX_STRESS, and there are no open boundaries.
  ! In a shallower column the stress would still be divided by HMIX_STRESS, so that only part of it would be applied,
  ! and at open boundary points the mean thickness of the two sides would be used, while the viscous solve uses the
  ! interior one.  Whether either is intended is an open question (#414), so neither is tested.
  ! With KV = 0 the solve does not move momentum between layers, whatever the thicknesses at the velocity points.
  do k=1,5 ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%h(i,j,k) = (hk(k) * pfac(fx, i, j, 0.08, 0.05)) * fx%GV%m_to_H
    st%dz(i,j,k) = (hk(k) * pfac(fx, i, j, 0.08, 0.05)) * fx%US%m_to_Z
  enddo ; enddo ; enddo
  call vf_coef(fx, st, dt_s)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    st%forces%taux(i,j) = (tau * pfac(fx, i, j, 0.2, 0.1)) * fx%US%Pa_to_RLZ_T2
  enddo ; enddo
  do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    st%forces%tauy(i,j) = (-tau * pfac(fx, i, j, 0.1, 0.2)) * fx%US%Pa_to_RLZ_T2
  enddo ; enddo
  call vf_run(fx, st, dt_s)
  ! The stress is a body force that is spread uniformly over the top 150 m: each layer above 150 m changes by
  ! dt tau / (rho_0 Hmix), and the layer that contains 150 m by the fraction of its thickness that is above it.
  err_u = 0.0 ; err_v = 0.0 ; scale = 0.0 ; n_part2 = 0 ; n_u = 0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.5) then
    do k=1,5 ; ha(k) = 0.5 * (hk(k) * pfac(fx, i, j, 0.08, 0.05) + hk(k) * pfac(fx, i+1, j, 0.08, 0.05)) ; enddo
    taup = tau * pfac(fx, i, j, 0.2, 0.1)
    call stress_profile(ha, dt_s * taup / (rho_ref(fx) * hmix), hmix, du)
    if (ha(1) + ha(2) > hmix) n_part2 = n_part2 + 1
    n_u = n_u + 1
    do k=1,5
      err_u = max(err_u, abs((st%u(i,j,k)*fx%US%L_T_to_m_s - uo(k)) - du(k))) ; scale = max(scale, abs(du(k)))
    enddo
  endif ; enddo ; enddo
  do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.5) then
    do k=1,5 ; ha(k) = 0.5 * (hk(k) * pfac(fx, i, j, 0.08, 0.05) + hk(k) * pfac(fx, i, j+1, 0.08, 0.05)) ; enddo
    taup = -tau * pfac(fx, i, j, 0.1, 0.2)
    call stress_profile(ha, dt_s * taup / (rho_ref(fx) * hmix), hmix, du)
    do k=1,5
      err_v = max(err_v, abs((st%v(i,j,k)*fx%US%L_T_to_m_s - uo(k)) - du(k))) ; scale = max(scale, abs(du(k)))
    enddo
  endif ; enddo ; enddo
  call check_real(error, err_u / scale, 0.0, thr=1.0e-9, more="the stress is applied as a body force on u")
  call check_real(error, err_v / scale, 0.0, thr=1.0e-9, more="the stress is applied as a body force on v")
  call check(error, (n_part2 > 0) .and. (n_part2 < n_u), .true., &
             more="the top 150 m end in the second layer at some u-points and in the third at others")
  call vf_finish(fx, st)
  GV%nkml = 0
end subroutine test_direct_nkml

!> The changes of the velocities from a stress that is spread uniformly over the top hmix of a column that is deeper
!! than hmix, in which each layer changes by du_full times the fraction of its thickness that is above hmix
subroutine stress_profile(ha, du_full, hmix, du)
  real, intent(in)  :: ha(:)   !< The layer thicknesses [m]
  real, intent(in)  :: du_full !< The change of a layer that is entirely above hmix [m s-1]
  real, intent(in)  :: hmix    !< The depth over which the stress is spread [m]
  real, intent(out) :: du(:)   !< The changes of the velocities [m s-1]
  real :: ztop ! The depth of the top of a layer [m]
  integer :: k

  ztop = 0.0
  do k=1,size(ha)
    du(k) = du_full * (max(0.0, min(ha(k), hmix - ztop)) / ha(k))
    ztop = ztop + ha(k)
  enddo
end subroutine stress_profile

!> Test that the friction velocity and the specific volume at the points next to open boundaries are those of the
!! interior side of the boundary, not an average over the boundary, in the law of the wall mixed layer coupling
subroutine test_obc_ustar(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_obc_ustar(error, "vfm_ustar", .false., "friction velocity at open boundaries")
  call check_obc_ustar(error, "vfm_ustar_spv", .true., "friction velocity and specific volume at open boundaries")
end subroutine test_obc_ustar

!> Check the coupling in a law of the wall mixed layer next to open boundaries, for a friction velocity and a
!! specific volume that increase to the east and north.  The v-points at i = isc are not open boundaries, so that
!! both the averages and the values on either side of a boundary are checked.
subroutine check_obc_ustar(error, name, spv, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: name  !< The name of the test
  logical,          intent(in) :: spv   !< If true and the model is not Boussinesq, use a specific volume
  character(len=*), intent(in) :: label !< A label for failures
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  type(ocean_OBC_type), pointer :: OBC => NULL()
  real :: kv       ! The background viscosity [m2 s-1]
  real :: dzm      ! The layer thickness [m]
  real :: hml      ! The mixed layer thickness [m]
  real :: ustar_pt ! The friction velocity at a velocity point [m s-1]
  real :: absf     ! The Coriolis parameter at a velocity point [s-1]
  real :: a_ml, a_floor, ex ! The mixed layer coupling, its floor and the expected coupling [m s-1]
  real :: fac      ! The ratio of the density at a point to the reference density [nondim]
  real :: S1       ! The specific volume at a velocity point [m3 kg-1]
  real :: err_u, err_v ! The largest relative differences from the expected coupling [nondim]
  real :: zt       ! The depth of an interface [m]
  integer :: i, j, K, sel, n_avg_v
  logical :: use_spv
  real, parameter :: vk = 0.41 ! The von Karman constant [nondim]

  kv = 1.0e-4 ; dzm = 40.0 ; hml = 100.0
  call vf_setup(fx, st, name, [ character(len=60) :: 'KV = 1.0e-4', 'HMIX_FIXED = 100.0', &
                                'FIXED_DEPTH_LOTW_ML = True' ])
  call vf_fill(fx, st, [(dzm, K=1,5)])
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%forces%ustar(i,j) = ustar_ref(i, j) * (fx%US%m_to_Z * fx%US%T_to_s)
  enddo ; enddo
  use_spv = spv .and. (.not.fx%GV%Boussinesq)
  if (use_spv) then
    allocate(st%tv%SpV_avg(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,5))
    do K=1,5 ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      st%tv%SpV_avg(i,j,K) = spv_ref(i, j) * fx%US%R_to_kg_m3
    enddo ; enddo ; enddo
  endif
  allocate(OBC)
  OBC%u_E_OBCs_on_PE = .true. ; OBC%u_W_OBCs_on_PE = .true. ; OBC%v_N_OBCs_on_PE = .true. ; OBC%v_S_OBCs_on_PE = .true.
  allocate(OBC%segnum_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0)
  allocate(OBC%segnum_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0)
  OBC%segnum_u(fx%G%isc+1,:) = 1 ; OBC%segnum_u(fx%G%isc+2,:) = -1
  OBC%segnum_v(fx%G%isc+1:,fx%G%jsc) = 1 ; OBC%segnum_v(fx%G%isc+1:,fx%G%jsc+1) = -1
  st%OBC => OBC
  call vf_coef(fx, st, dt_s)
  err_u = 0.0 ; err_v = 0.0 ; n_avg_v = 0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB ; if (fx%G%mask2dCu(i,j) > 0.5) then
    sel = OBC%segnum_u(i,j)
    ! The friction velocity and the specific volume on the interior side, or their averages
    if (sel > 0) then
      ustar_pt = ustar_ref(i, j) ; S1 = spv_ref(i, j)
    elseif (sel < 0) then
      ustar_pt = ustar_ref(i+1, j) ; S1 = spv_ref(i+1, j)
    else
      ustar_pt = 0.5 * (ustar_ref(i, j) + ustar_ref(i+1, j)) ; S1 = 0.5 * (spv_ref(i, j) + spv_ref(i+1, j))
    endif
    fac = 1.0 ; if (use_spv) fac = (1.0 / S1) / rho_ref(fx)
    absf = absf_u(fx, i, j)
    do K=2,5
      ex = kv / dzm
      if (K <= 3) then
        zt = real(K-1) * dzm
        call lotw_ref(zt, hml, absf, ustar_pt, vk, 2.0*dzm, a_ml, a_floor)
        ex = max(ex, a_ml * fac)
      endif
      err_u = max(err_u, abs(st%CS%a_u(i,j,K) * fx%US%s_to_T / fx%GV%m_to_H - ex) / ex)
    enddo
  endif ; enddo ; enddo
  do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec ; if (fx%G%mask2dCv(i,j) > 0.5) then
    sel = OBC%segnum_v(i,j)
    if (sel > 0) then
      ustar_pt = ustar_ref(i, j) ; S1 = spv_ref(i, j)
    elseif (sel < 0) then
      ustar_pt = ustar_ref(i, j+1) ; S1 = spv_ref(i, j+1)
    else
      ustar_pt = 0.5 * (ustar_ref(i, j) + ustar_ref(i, j+1)) ; S1 = 0.5 * (spv_ref(i, j) + spv_ref(i, j+1))
      n_avg_v = n_avg_v + 1
    endif
    fac = 1.0 ; if (use_spv) fac = (1.0 / S1) / rho_ref(fx)
    absf = absf_v(fx, i, j)
    do K=2,5
      ex = kv / dzm
      if (K <= 3) then
        zt = real(K-1) * dzm
        call lotw_ref(zt, hml, absf, ustar_pt, vk, 2.0*dzm, a_ml, a_floor)
        ex = max(ex, a_ml * fac)
      endif
      err_v = max(err_v, abs(st%CS%a_v(i,j,K) * fx%US%s_to_T / fx%GV%m_to_H - ex) / ex)
    enddo
  endif ; enddo ; enddo
  call check_real(error, err_u, 0.0, thr=1.0e-8, more=label//": u coupling coefficients")
  call check_real(error, err_v, 0.0, thr=1.0e-8, more=label//": v coupling coefficients")
  call check(error, n_avg_v, 2, more=label//": the v-points with averages")
  st%OBC => NULL()
  deallocate(OBC)
  call vf_finish(fx, st)

contains

  !> The friction velocity at a tracer point [m s-1]
  real function ustar_ref(ii, jj)
    integer, intent(in) :: ii !< The i-index of the point
    integer, intent(in) :: jj !< The j-index of the point

    ustar_ref = 0.01 * (1.0 + 0.2*real(ii - fx%G%isc) + 0.1*real(jj - fx%G%jsc))
  end function ustar_ref

  !> The specific volume at a tracer point [m3 kg-1]
  real function spv_ref(ii, jj)
    integer, intent(in) :: ii !< The i-index of the point
    integer, intent(in) :: jj !< The j-index of the point

    spv_ref = (1.0 + (0.01*real(ii - fx%G%isc) + 0.02*real(jj - fx%G%jsc))) / 1030.0
  end function spv_ref
end subroutine check_obc_ustar

!> Test the thicknesses at velocity points under ice shelves with open boundaries, for the thickness of the layers
!! at the open boundary to be that of the interior side, with harmonic and with the default viscosity thicknesses,
!! for thicknesses that increase to the northeast with a flow to the northeast, and for the reverse
subroutine test_shelf_obc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_shelf_obc(error, "vfm_shelf_obc", .false., 1.0, "default thicknesses")
  call check_shelf_obc(error, "vfm_shelf_obc_h", .true., 1.0, "harmonic thicknesses")
  call check_shelf_obc(error, "vfm_shelf_obc_r", .false., -1.0, "default thicknesses, reversed")
  call check_shelf_obc(error, "vfm_shelf_obc_hr", .true., -1.0, "harmonic thicknesses, reversed")
end subroutine test_shelf_obc

!> The layer thickness for check_shelf_obc and test_obc_bbl at the tracer point (ii,jj), which changes by
!! a fraction slope per point to the northeast of the point (i0,j0) [m]
real function th_ref(ii, jj, k, i0, j0, base, slope)
  integer, intent(in) :: ii    !< The i-index of the point
  integer, intent(in) :: jj    !< The j-index of the point
  integer, intent(in) :: k     !< The layer
  integer, intent(in) :: i0    !< The i-index of the reference point
  integer, intent(in) :: j0    !< The j-index of the reference point
  real,    intent(in) :: base  !< The thickness of the top layer at the reference point [m]
  real,    intent(in) :: slope !< The fractional change of the thickness per point, negative if it decreases [nondim]

  th_ref = (base * (1.0 + 0.1*real(k))) * (1.0 + slope * real((ii - i0) + (jj - j0)))
end function th_ref

!> Check the thicknesses under ice shelves at points next to open boundaries, which are those of the interior side,
!! and with HARMONIC_VISC also at the other points, which are then the harmonic means of the two sides.  With the
!! default thicknesses, the thickness of the interior side is the smaller one where the thicknesses increase to the
!! northeast and the flow is to the northeast, and with the reverse it is the larger one, so that the thicknesses
!! of the two sides, which an upwind thickness near the ice shelf would take the smaller of, are both tested.
subroutine check_shelf_obc(error, name, harmonic, sgn, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: name     !< The name of the test
  logical,          intent(in) :: harmonic !< If true, use HARMONIC_VISC
  real,             intent(in) :: sgn      !< 1 for thicknesses that increase and a flow to the northeast, -1 for
                                           !! the reverse [nondim]
  character(len=*), intent(in) :: label    !< A label for failures
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  type(ocean_OBC_type), pointer :: OBC => NULL()
  real :: ex       ! The expected thickness [m]
  real :: h1, h2   ! The thicknesses on either side of a velocity point [m]
  real :: err_u, err_v, err_ui, err_vi ! The largest relative differences of the thicknesses [nondim]
  integer :: i, j, k, ii, jj, sel, n_int
  real, parameter :: tbl = 300.0   ! The top boundary layer thickness [m]
  real, parameter :: base = 200.0  ! The thickness of the top layer at (isc,jsc) [m]
  real, parameter :: slope = 0.08  ! The fractional change of the thicknesses per point [nondim]

  call vf_setup(fx, st, name, ([ character(len=60) :: 'KV = 1.0e-3', 'HBBL = 150.0', merge('HARMONIC_VISC = True ', &
                'HARMONIC_VISC = False', harmonic) ]))
  allocate(st%forces%frac_shelf_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.5)
  allocate(st%forces%frac_shelf_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.5)
  allocate(st%visc%tbl_thick_shelf_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=tbl*fx%US%m_to_Z)
  allocate(st%visc%tbl_thick_shelf_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=tbl*fx%US%m_to_Z)
  allocate(st%visc%Kv_tbl_shelf_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.05*fx%GV%m2_s_to_HZ_T)
  allocate(st%visc%Kv_tbl_shelf_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.05*fx%GV%m2_s_to_HZ_T)
  i = fx%G%isc ; j = fx%G%jsc
  do k=1,5 ; do jj=fx%G%jsd,fx%G%jed ; do ii=fx%G%isd,fx%G%ied
    st%h(ii,jj,k) = th_ref(ii, jj, k, i, j, base, sgn*slope) * fx%GV%m_to_H
    st%dz(ii,jj,k) = th_ref(ii, jj, k, i, j, base, sgn*slope) * fx%US%m_to_Z
  enddo ; enddo ; enddo
  st%u(:,:,:) = sgn * 0.1 * fx%US%m_s_to_L_T ; st%v(:,:,:) = sgn * 0.1 * fx%US%m_s_to_L_T
  allocate(OBC)
  OBC%u_E_OBCs_on_PE = .true. ; OBC%u_W_OBCs_on_PE = .true. ; OBC%v_N_OBCs_on_PE = .true. ; OBC%v_S_OBCs_on_PE = .true.
  allocate(OBC%segnum_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0)
  allocate(OBC%segnum_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0)
  OBC%segnum_u(i+1,:) = 1 ; OBC%segnum_u(i+2,:) = -1
  OBC%segnum_v(i+1:,j) = 1 ; OBC%segnum_v(i+1:,j+1) = -1
  st%OBC => OBC
  call vf_coef(fx, st, dt_s)
  err_u = 0.0 ; err_v = 0.0 ; err_ui = 0.0 ; err_vi = 0.0 ; n_int = 0
  do k=1,5
    do jj=fx%G%jsc,fx%G%jec ; do ii=fx%G%IscB,fx%G%IecB ; if (fx%G%mask2dCu(ii,jj) > 0.5) then
      sel = OBC%segnum_u(ii,jj)
      h1 = th_ref(ii, jj, k, i, j, base, sgn*slope) ; h2 = th_ref(ii+1, jj, k, i, j, base, sgn*slope)
      ! At an eastern boundary the thicknesses are those of the column to the west, at a western one those to the
      ! east, and elsewhere with HARMONIC_VISC they are the harmonic means.
      if (sel /= 0) then
        ex = h1 ; if (sel < 0) ex = h2
        err_u = max(err_u, abs(st%CS%h_u(ii,jj,k) / fx%GV%m_to_H - ex) / ex)
      elseif (harmonic) then
        ex = 2.0 * h1 * h2 / (h1 + h2) ; n_int = n_int + 1
        err_ui = max(err_ui, abs(st%CS%h_u(ii,jj,k) / fx%GV%m_to_H - ex) / ex)
      endif
    endif ; enddo ; enddo
    do jj=fx%G%JscB,fx%G%JecB ; do ii=fx%G%isc,fx%G%iec ; if (fx%G%mask2dCv(ii,jj) > 0.5) then
      sel = OBC%segnum_v(ii,jj)
      h1 = th_ref(ii, jj, k, i, j, base, sgn*slope) ; h2 = th_ref(ii, jj+1, k, i, j, base, sgn*slope)
      if (sel /= 0) then
        ex = h1 ; if (sel < 0) ex = h2
        err_v = max(err_v, abs(st%CS%h_v(ii,jj,k) / fx%GV%m_to_H - ex) / ex)
      elseif (harmonic) then
        ex = 2.0 * h1 * h2 / (h1 + h2) ; n_int = n_int + 1
        err_vi = max(err_vi, abs(st%CS%h_v(ii,jj,k) / fx%GV%m_to_H - ex) / ex)
      endif
    endif ; enddo ; enddo
  enddo
  call check_real(error, err_u, 0.0, thr=1.0e-9, more=label//": u thicknesses next to open boundaries")
  call check_real(error, err_v, 0.0, thr=1.0e-9, more=label//": v thicknesses next to open boundaries")
  if (harmonic) then
    call check_real(error, err_ui, 0.0, thr=1.0e-9, more=label//": harmonic u thicknesses away from open boundaries")
    call check_real(error, err_vi, 0.0, thr=1.0e-9, more=label//": harmonic v thicknesses away from open boundaries")
    call check(error, n_int, 5*(3*(fx%G%IecB - fx%G%IscB + 1 - 2) + 2), more=label//": the number of interior points")
  endif
  st%OBC => NULL()
  deallocate(OBC)
  call vf_finish(fx, st)
end subroutine check_shelf_obc

!> Test that the height above the bottom that sets the extra viscosity of the bottom boundary layer is that of the
!! interior column at open boundary points, and the higher of the two columns elsewhere, for thicknesses that
!! increase to the northeast and for thicknesses that decrease, so that the exterior column is the thicker one at
!! each of the four kinds of boundaries in one of the two cases
subroutine test_obc_bbl(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_obc_bbl(error, "vfm_obc_bbl", 1.0, "thicknesses that increase to the northeast")
  call check_obc_bbl(error, "vfm_obc_bbl_r", -1.0, "thicknesses that decrease to the northeast")
end subroutine test_obc_bbl

!> Check the coupling coefficients with KV_EXTRA_BBL and HBBL = 500 m next to open boundaries and elsewhere
subroutine check_obc_bbl(error, name, sgn, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: name  !< The name of the test
  real,             intent(in) :: sgn   !< 1 for thicknesses that increase to the northeast, -1 for the reverse
                                        !! [nondim]
  character(len=*), intent(in) :: label !< A label for failures
  type(test_fixture_type) :: fx
  type(vf_state) :: st
  type(ocean_OBC_type), pointer :: OBC => NULL()
  real :: h1(5), h2(5) ! The thicknesses on either side of a velocity point [m]
  real :: hv(5)        ! The thicknesses at a velocity point [m]
  real :: aexp(6)      ! The expected coupling coefficients [m s-1]
  real :: z1, z2       ! The heights of an interface above the bottom on either side of a velocity point [m]
  real :: zb           ! The height of an interface above the bottom that is used [m]
  real :: err_u, err_v ! The largest relative differences from the expected coupling [nondim]
  integer :: i, j, k, K2, ii, jj
  real, parameter :: kv = 1.0e-3   ! The background viscosity [m2 s-1]
  real, parameter :: kx = 0.1      ! The extra viscosity in the bottom boundary layer [m2 s-1]
  real, parameter :: hbbl = 500.0  ! The bottom boundary layer thickness [m]
  real, parameter :: base = 150.0  ! The thickness of the bottom layer at (isc,jsc) before it is increased by
                                   ! 10% [m]
  real, parameter :: slope = 0.08  ! The fractional change of the thicknesses per point [nondim]

  call vf_setup(fx, st, name, [ character(len=60) :: 'KV = 1.0e-3', 'KV_EXTRA_BBL = 0.1', 'HBBL = 500.0' ])
  i = fx%G%isc ; j = fx%G%jsc
  do k=1,5 ; do jj=fx%G%jsd,fx%G%jed ; do ii=fx%G%isd,fx%G%ied
    st%h(ii,jj,k) = th_ref(ii, jj, 6-k, i, j, base, sgn*slope) * fx%GV%m_to_H
    st%dz(ii,jj,k) = th_ref(ii, jj, 6-k, i, j, base, sgn*slope) * fx%US%m_to_Z
  enddo ; enddo ; enddo
  allocate(OBC)
  OBC%u_E_OBCs_on_PE = .true. ; OBC%u_W_OBCs_on_PE = .true. ; OBC%v_N_OBCs_on_PE = .true. ; OBC%v_S_OBCs_on_PE = .true.
  allocate(OBC%segnum_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0)
  allocate(OBC%segnum_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0)
  OBC%segnum_u(i+1,:) = 1 ; OBC%segnum_u(i+2,:) = -1
  OBC%segnum_v(i+1:,j) = 1 ; OBC%segnum_v(i+1:,j+1) = -1
  st%OBC => OBC
  call vf_coef(fx, st, dt_s)
  err_u = 0.0 ; err_v = 0.0
  do jj=fx%G%jsc,fx%G%jec ; do ii=fx%G%IscB,fx%G%IecB ; if (fx%G%mask2dCu(ii,jj) > 0.5) then
    do k=1,5
      h1(k) = th_ref(ii, jj, 6-k, i, j, base, sgn*slope) ; h2(k) = th_ref(ii+1, jj, 6-k, i, j, base, sgn*slope)
    enddo
    call bbl_coupling(h1, h2, OBC%segnum_u(ii,jj), aexp)
    err_u = max(err_u, abs(st%CS%a_u(ii,jj,1)))
    do K2=2,6
      err_u = max(err_u, abs(st%CS%a_u(ii,jj,K2) * (fx%US%s_to_T / fx%GV%m_to_H) - aexp(K2)) / aexp(K2))
    enddo
  endif ; enddo ; enddo
  do jj=fx%G%JscB,fx%G%JecB ; do ii=fx%G%isc,fx%G%iec ; if (fx%G%mask2dCv(ii,jj) > 0.5) then
    do k=1,5
      h1(k) = th_ref(ii, jj, 6-k, i, j, base, sgn*slope) ; h2(k) = th_ref(ii, jj+1, 6-k, i, j, base, sgn*slope)
    enddo
    call bbl_coupling(h1, h2, OBC%segnum_v(ii,jj), aexp)
    err_v = max(err_v, abs(st%CS%a_v(ii,jj,1)))
    do K2=2,6
      err_v = max(err_v, abs(st%CS%a_v(ii,jj,K2) * (fx%US%s_to_T / fx%GV%m_to_H) - aexp(K2)) / aexp(K2))
    enddo
  endif ; enddo ; enddo
  call check_real(error, err_u, 0.0, thr=1.0e-9, more=label//": u coupling with the extra bottom viscosity")
  call check_real(error, err_v, 0.0, thr=1.0e-9, more=label//": v coupling with the extra bottom viscosity")
  st%OBC => NULL()
  deallocate(OBC)
  call vf_finish(fx, st)

contains

  !> The expected coupling coefficients at a velocity point without flow, where the thicknesses are the means of the
  !! two sides, or those of the interior side at an open boundary, and the extra viscosity depends on the height
  !! above the bottom of the higher of the two columns, or of the interior column at an open boundary
  subroutine bbl_coupling(hl, hr, seg, a)
    real,    intent(in)  :: hl(5) !< The thicknesses on the west or south side [m]
    real,    intent(in)  :: hr(5) !< The thicknesses on the east or north side [m]
    integer, intent(in)  :: seg   !< The segment number, positive for a boundary with the interior on the west
                                  !! or south side, negative for one with the interior on the other side
    real,    intent(out) :: a(6)  !< The coupling coefficients [m s-1]
    integer :: kk

    a(1) = 0.0
    do kk=1,5
      hv(kk) = 0.5 * (hl(kk) + hr(kk))
      if (seg > 0) hv(kk) = hl(kk)
      if (seg < 0) hv(kk) = hr(kk)
    enddo
    z1 = 0.0 ; z2 = 0.0
    do kk=5,2,-1
      z1 = z1 + hl(kk) ; z2 = z2 + hr(kk)
      zb = max(z1, z2)
      if (seg > 0) zb = z1
      if (seg < 0) zb = z2
      a(kk) = (kv + kx * botfn(zb / hbbl)) / (0.5 * (hv(kk) + hv(kk-1)))
    enddo
    a(6) = (kv + kx) / (0.5 * hv(5))
  end subroutine bbl_coupling
end subroutine check_obc_bbl

end module MOM_vert_friction_more_tests
