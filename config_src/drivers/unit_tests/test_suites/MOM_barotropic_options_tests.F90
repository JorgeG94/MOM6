! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the options of the split-explicit barotropic solver that the main tests of the solver do not reach.
!!
!! The tests use the setup of MOM_barotropic_tests, with a time step of 10 barotropic steps, and compare the solver
!! with closed forms of its discrete equations or with exact symmetries:
!!  - A linear wave drag changes a uniform flow by a factor of H/(H + r dt) in each barotropic step, and both the
!!    stored drag and the layer accelerations are the time-mean of the drag acceleration -u r / H.
!!  - A wind stress accelerates a column uniformly by the stress over the mass of the column, in either direction,
!!    which is the mass at rest unless BT_NONLIN_STRESS uses the mass with the sea surface height.
!!  - A bound on the correction to the mass source limits it to the volume that the face areas of the outward
!!    flow carry out of the cell at the CFL number MAXCFL_BT_CONT, plus the divergence of the reference transports.
!!  - BT_ADJUST_SRC_FOR_FILTER applies the whole mass source before the filter starts, which changes the time-mean
!!    sea surface height but not its final value, and BT_LIMIT_INTEGRAL_TRANSPORT clips the time-integrated
!!    transport through a face to the CFL fraction of the volume of the upwind cell.
!!  - A viscous remnant r < 1 decays a uniform flow by r**(1/nstep) in each step, or by nstep r / (1 + (nstep-1) r)
!!    with BT_STRONG_DRAG, after which RESCALE_STRONG_DRAG scales the accelerations by min(q**nstep / r, 1).
!!    VISC_REM_BT_WEIGHT_BUG weights the layers by max(r, 1 - 0.5 / (nstep r)), which scales both the initial
!!    velocity and the gravity of the barotropic pressure force by that factor, and VEL_UNDERFLOW zeroes a
!!    velocity once it falls below the limit.
!!  - The older Coriolis brackets only reorder sums in a geostrophic balance, and the older answer dates, wide halos
!!    and debugging output do not change a standing wave.
!!  - MASK_COASTAL_PRESSURE_FORCE removes the pressure force of a sea surface height anomaly on the faces in walls.
!!  - NONLIN_BT_COR_INDEX_BUG takes the meridional thickness of the nonlinear Coriolis terms from the cell to the
!!    east, and OBC_PROJECTION_BUG takes the potential vorticity and thickness at open boundaries from both sides,
!!    each of which gives its own closed form, while OBC_GTOT_EDGE_WEIGHTS changes only the gravity in the cells
!!    outside of open boundaries, which none of the outputs uses.
!!  - Flather boundaries let an excess of sea surface height leave the domain at no more than the long wave speed,
!!    with the same outflow through mirror-image eastern and western, or northern and southern, boundaries.
!!  - The layer thicknesses at the faces from the BT_cont_type are passed to the diagnostics when, and only when,
!!    the solver uses that type.
module MOM_barotropic_options_tests

use MOM_barotropic, only : bt_mass_source, btcalc
use MOM_barotropic_tests, only : bt_state, init_bt, start_bt, set_eta, step_bt, end_bt, build_bt_obc, free_bt_obc
use MOM_barotropic_tests, only : fill_BT_cont, obc_specified, obc_rest, standing_wave, geostrophic, area_sum, eta_ref
use MOM_barotropic_tests, only : average_with_filter, filter_weight, wave_recurrence, wave_number, iw
use MOM_barotropic_tests, only : dt_s, dtbt_s, amp_m, f_s1
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_tests

contains

!> Collect the tests of the options of the barotropic solver
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("linear wave drag decays a uniform flow", test_linear_drag), &
    new_unittest("wind stress accelerates the column", test_wind_stress), &
    new_unittest("bounds on the mass source follow the CFL limit", test_corr_bound), &
    new_unittest("the mass source is adjusted for the filter", test_src_filter), &
    new_unittest("integral transports are limited by the upwind volume", test_limit_transport), &
    new_unittest("viscous remnants decay a uniform flow", test_visc_rem), &
    new_unittest("strong drag and the layer weights in a standing wave", test_drag_wave), &
    new_unittest("standing wave with other answer dates and halos", test_wave_variants), &
    new_unittest("old Coriolis brackets keep a geostrophic balance", test_cor_bracket), &
    new_unittest("coastal pressure force mask", test_mask_coastal), &
    new_unittest("nonlinear Coriolis thicknesses with and without the index bug", test_nonlin_cor_index), &
    new_unittest("potential vorticity at open boundaries with and without the projection bug", &
                 test_obc_projection), &
    new_unittest("open boundaries with the other options of the potential vorticity", test_obc_variants), &
    new_unittest("edge weights of the gravity at open boundaries change no outputs", test_gtot_edge), &
    new_unittest("Flather boundaries let an excess of sea surface height leave", test_flather_outflow), &
    new_unittest("diagnostic thicknesses at the faces", test_adp_fields) ]
end subroutine collect_tests

!> Set up a barotropic solver for an initial uniform zonal flow, with options and no other forcing.  The state is
!! at rest unless a velocity is given.
subroutine setup_uniform(fx, st, name, extra, u_mks)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(bt_state),          intent(inout) :: st   !< The state, which is initialized here
  character(len=*),        intent(in)    :: name !< A name for the test
  character(len=*),        intent(in)    :: extra(:) !< Lines of MOM_input text for the test
  real,                    intent(in)    :: u_mks !< The initial zonal velocity [m s-1]
  ! Local variables
  character(len=60), allocatable :: lines(:)
  integer :: k

  allocate(lines(size(extra)+4))
  lines(1:4) = [character(len=60) :: 'USE_BT_CONT_TYPE = False', 'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 300.0', &
                'DT_BT_FILTER = 0.0']
  lines(5:) = extra
  call init_bt(fx, st, name, lines)
  call start_bt(fx, st)
  do k=1,fx%GV%ke
    st%u(:,:,k) = u_mks * fx%US%m_s_to_L_T ; st%Ucor(:,:,k) = u_mks * fx%US%m_s_to_L_T
  enddo
  call set_eta(fx, st, 0)
  deallocate(lines)
end subroutine setup_uniform

!> A linear drag rate r with the depth D changes a uniform velocity by the factor D / (D + r dt) in every barotropic
!! step, and the layers are given the time-mean of the drag acceleration -u r / D.
subroutine test_linear_drag(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real :: r_mks ! The drag piston velocity [m s-1]
  real :: Dh ! The depth of the fluid at rest [H ~> m or kg m-2]
  real :: q ! The fraction of the velocity that remains in a barotropic step [nondim]
  real :: dtbt ! The barotropic time step [T ~> s]
  real :: ubtav_exp, lwd_exp ! The expected time-mean velocity [L T-1 ~> m s-1] and drag [L T-2 ~> m s-2]
  real :: u_n, wsum ! The velocity [L T-1 ~> m s-1] and the sum of the weights [nondim]
  real :: u0 ! The initial velocity [L T-1 ~> m s-1]
  integer :: n, nstep, i, j, k, is, ie, js, je

  call setup_uniform(fx, st, "bt_linear_drag", [character(len=60) :: 'BT_LINEAR_WAVE_DRAG = True', &
                     'BT_PROJECT_VELOCITY = True', 'BEBT = 0.2'], 0.1)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  r_mks = 0.3
  ! The drag is a piston velocity, in the units of a thickness over a time.
  st%CS%lin_drag_u(:,:) = r_mks * fx%GV%m_to_H * fx%US%T_to_s
  st%CS%lin_drag_v(:,:) = r_mks * fx%GV%m_to_H * fx%US%T_to_s
  allocate(st%ADp%bt_lwd_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.0)
  allocate(st%ADp%bt_lwd_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.0)
  call step_bt(fx, st, averaging=.true.)

  Dh = fx%G%bathyT(is,js) * fx%GV%Z_to_H
  nstep = nint(dt_s / dtbt_s) ; dtbt = dtbt_s * fx%US%s_to_T
  q = Dh / (Dh + r_mks * fx%GV%m_to_H * fx%US%T_to_s * dtbt)
  u0 = 0.1 * fx%US%m_s_to_L_T
  call average_with_filter(nstep, dtbt, 0.0, 0.0, q, 0.2, ubtav_exp, u_init=u0)
  ! Without a filter, the velocities after all of the steps have the same weight in the average of the drag.
  lwd_exp = 0.0 ; wsum = 0.0 ; u_n = u0
  do n=1,nstep
    u_n = q * u_n
    lwd_exp = lwd_exp - u_n * (r_mks * fx%GV%m_to_H * fx%US%T_to_s / Dh)
    wsum = wsum + 1.0
  enddo
  lwd_exp = lwd_exp / wsum
  call check(error, q < 0.99, "the drag is substantial", more="decay factor")
  do j=js,je ; do i=is-1,ie
    call check_real(error, st%CS%ubtav(i,j) * fx%US%L_T_to_m_s, ubtav_exp * fx%US%L_T_to_m_s, rel=.true., &
                    thr=1.0e-10, more="time-mean velocity of a flow with linear drag")
    call check_real(error, st%ADp%bt_lwd_u(i,j) * fx%US%L_T2_to_m_s2, lwd_exp * fx%US%L_T2_to_m_s2, rel=.true., &
                    thr=1.0e-10, more="stored drag acceleration of a flow with linear drag")
    ! The drag is the only barotropic acceleration of a uniform flow, so every layer is given all of it.
    do k=1,fx%GV%ke
      call check_real(error, st%acc_u(i,j,k) * fx%US%L_T2_to_m_s2, lwd_exp * fx%US%L_T2_to_m_s2, rel=.true., &
                      thr=1.0e-10, more="layer acceleration of a flow with linear drag")
    enddo
  enddo ; enddo
  call check_real(error, maxval(abs(st%ADp%bt_lwd_v(is:ie,js:je-1))), 0.0, more="no drag of a flow with no v")
  call check_real(error, maxval(abs(st%eta_out(is:ie,js:je) - eta_ref(fx))), 0.0, &
                  thr=1.0e-13*(1.0 + abs(eta_ref(fx))), more="a uniform zonal flow leaves the height flat")
  deallocate(st%ADp%bt_lwd_u, st%ADp%bt_lwd_v)
  call end_bt(fx, st)
end subroutine test_linear_drag

!> A uniform wind stress accelerates a uniform column by the stress over the mass of the column.  The zonal stress
!! acts for a whole baroclinic step in the periodic direction, and the meridional stress for a single barotropic
!! step, before the walls change the sea surface height.
subroutine test_wind_stress(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real :: Htot ! The thickness or mass used to convert the stress to an acceleration [H ~> m or kg m-2]
  real :: a, usum ! The acceleration [L T-2 ~> m s-2] and the time-mean velocity [L T-1 ~> m s-1]
  real :: tau_mks(2) ! The zonal and meridional stresses [Pa]
  integer :: i, j, is, ie, js, je, mode, dir
  character(len=60) :: nl

  tau_mks = [0.1, 0.05]
  do mode=1,2 ; do dir=1,2
    nl = 'BT_NONLIN_STRESS = False' ; if (mode == 2) nl = 'BT_NONLIN_STRESS = True'
    call setup_uniform(fx, st, "bt_wind_stress", ([character(len=60) :: nl, 'BT_PROJECT_VELOCITY = True', &
                       'BEBT = 0.2']), 0.0)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    call set_eta(fx, st, 3)
    if (dir == 1) then
      st%forces%taux(:,:) = tau_mks(1) * fx%US%Pa_to_RLZ_T2
      call step_bt(fx, st)
    else
      st%forces%tauy(:,:) = tau_mks(2) * fx%US%Pa_to_RLZ_T2
      call step_bt(fx, st, dt_in=dtbt_s)
    endif
    if (mode == 1) then
      Htot = fx%G%bathyT(is,js) * fx%GV%Z_to_H
      if (.not.fx%GV%Boussinesq) Htot = fx%G%bathyT(is,js) * (st%CS%Rho_BT_lin * fx%GV%RZ_to_H)
    else
      ! The column has the thickness that includes the uniform sea surface height of amp_m.
      Htot = fx%G%bathyT(is,js) * fx%GV%Z_to_H + amp_m * fx%GV%m_to_H
      if (.not.fx%GV%Boussinesq) Htot = st%eta(is,js)
    endif
    a = tau_mks(dir) * fx%US%Pa_to_RLZ_T2 * fx%GV%RZ_to_H / Htot
    if (dir == 1) then
      call average_with_filter(nint(dt_s / dtbt_s), dtbt_s * fx%US%s_to_T, 0.0, a, 1.0, 0.2, usum)
      call check_real(error, st%CS%ubtav(is,js+2) * fx%US%L_T_to_m_s, usum * fx%US%L_T_to_m_s, rel=.true., &
                      thr=1.0e-10, more="time-mean velocity of a column accelerated by a wind stress")
      call check_real(error, st%CS%ubtav(is+4,js+1) / st%CS%ubtav(is,js+2), 1.0, thr=1.0e-12, &
                      more="uniform velocity of a uniform wind stress")
    else
      call average_with_filter(1, dtbt_s * fx%US%s_to_T, 0.0, a, 1.0, 0.2, usum)
      do j=js,je-1 ; do i=is,ie
        call check_real(error, st%CS%vbtav(i,j) * fx%US%L_T_to_m_s, usum * fx%US%L_T_to_m_s, rel=.true., &
                        thr=1.0e-10, more="time-mean velocity of a column accelerated by a meridional wind stress")
      enddo ; enddo
      call check_real(error, maxval(abs(st%CS%ubtav(is-1:ie,js:je))), 0.0, thr=0.0, &
                      more="a meridional wind stress does not drive a zonal flow")
    endif
    call end_bt(fx, st)
  enddo ; enddo
end subroutine test_wind_stress

!> The correction to the mass source, which is limited to what the flow with a given CFL number could carry out of
!! the cell, whether the transports are integrated in time or not.  The face areas differ for the flows in the four
!! directions and alternate from face to face, so the bound uses the face areas of the flow out of the cell, and the
!! reference transports alternate too, so that their divergence shifts the bound.
subroutine test_corr_bound(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real :: Dh ! The depth [H ~> m or kg m-2]
  real :: bound ! The expected limit on the correction [H ~> m or kg m-2]
  real :: cfl ! The CFL number of the bound [nondim]
  real :: aw(4) ! The face areas of the flows to the east, west, north and south, relative to the depth [nondim]
  real :: u_sh, v_sh ! The velocities of the reference transports [L T-1 ~> m s-1]
  real :: dt ! The baroclinic time step [T ~> s]
  integer :: i, j, k, is, ie, js, je, nz, mode
  logical :: with_uh0
  character(len=60) :: integ

  cfl = 1.0e-4 ; aw = [2.0, 1.0, 0.5, 3.0]
  do mode=1,4
    integ = 'INTEGRAL_BT_CONTINUITY = False' ; if (mode > 2) integ = 'INTEGRAL_BT_CONTINUITY = True'
    with_uh0 = (modulo(mode, 2) == 0)
    call init_bt(fx, st, "bt_corr_bound", ([character(len=60) :: 'USE_BT_CONT_TYPE = True', &
                 'BT_THICK_SCHEME = FROM_BT_CONT', integ, 'BOUND_BT_CORRECTION = True', &
                 'BT_CONT_CORR_BOUNDS = True', 'MAXCFL_BT_CONT = 1.0e-4', 'DT_BT_FILTER = 0.0', 'DTBT = 300.0']))
    call start_bt(fx, st)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
    call fill_BT_cont(fx, st, .false.)
    Dh = fx%G%bathyT(is,js) * fx%GV%Z_to_H
    ! The face areas for the flow to the east (from the west) are twice those for the flow to the west, the face
    ! areas for the flow to the south are six times those for the flow to the north, and both alternate.
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
      st%BT_cont%FA_u_W0(i,j) = aw(1) * cu(i) * fx%G%mask2dCu(i,j) * Dh * fx%G%dy_Cu(i,j)
      st%BT_cont%FA_u_WW(i,j) = st%BT_cont%FA_u_W0(i,j)
      st%BT_cont%FA_u_E0(i,j) = aw(2) * cu(i) * fx%G%mask2dCu(i,j) * Dh * fx%G%dy_Cu(i,j)
      st%BT_cont%FA_u_EE(i,j) = st%BT_cont%FA_u_E0(i,j)
    enddo ; enddo
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      st%BT_cont%FA_v_S0(i,j) = aw(3) * cv(j) * fx%G%mask2dCv(i,j) * Dh * fx%G%dx_Cv(i,j)
      st%BT_cont%FA_v_SS(i,j) = st%BT_cont%FA_v_S0(i,j)
      st%BT_cont%FA_v_N0(i,j) = aw(4) * cv(j) * fx%G%mask2dCv(i,j) * Dh * fx%G%dx_Cv(i,j)
      st%BT_cont%FA_v_NN(i,j) = st%BT_cont%FA_v_N0(i,j)
    enddo ; enddo
    u_sh = 2.0e-3 * fx%US%m_s_to_L_T ; v_sh = 1.0e-3 * fx%US%m_s_to_L_T
    if (with_uh0) then
      ! The reference transports on every other face have no matching velocity, so they are all added to the
      ! transports of the fits.
      allocate(st%uh0(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=0.0)
      allocate(st%vh0(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
      allocate(st%u_uh0(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=0.0)
      allocate(st%v_vh0(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
      do k=1,nz
        do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
          st%uh0(i,j,k) = uref(i, j) / real(nz)
        enddo ; enddo
        do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
          st%vh0(i,j,k) = vref(i, j) / real(nz)
        enddo ; enddo
      enddo
    endif
    call set_eta(fx, st, 0)
    do k=1,nz ; st%h(:,:,k) = (Dh + 2.0 * fx%GV%m_to_H) / real(nz) ; enddo
    call bt_mass_source(st%h, st%eta, .true., fx%G, fx%GV, st%CS)
    call check_real(error, st%CS%eta_cor(is+1,js+1) * fx%GV%H_to_m, 2.0, rel=.true., thr=1.0e-10, &
                    more="correction before the bound")
    call step_bt(fx, st)
    ! Every cell is limited by the volume that leaves through its open faces, each with the face area of the flow
    ! out of the cell, which is CFL D times the relative face areas, as the cell is square.
    dt = dt_s * fx%US%s_to_T
    do j=js,je ; do i=is,ie
      bound = cfl * Dh * (((aw(1) * cu(i) * fx%G%mask2dCu(i,j)) + (aw(2) * cu(i-1) * fx%G%mask2dCu(i-1,j))) + &
                          ((aw(3) * cv(j) * fx%G%mask2dCv(i,j)) + (aw(4) * cv(j-1) * fx%G%mask2dCv(i,j-1))))
      if (with_uh0) bound = bound + dt * (((uref(i,j) - uref(i-1,j)) + (vref(i,j) - vref(i,j-1))) / &
                                          fx%G%areaT(i,j))
      call check_real(error, st%CS%eta_cor(i,j) * fx%GV%H_to_m, bound * fx%GV%H_to_m, rel=.true., thr=1.0e-10, &
                      more="correction is limited by the flow out of the open faces")
    enddo ; enddo
    ! A sink is limited to the mass that is in the cell.  The reference transports are set to zero, as they would
    ! carry fluid out of the emptied cells, but they are still passed, as btstep keeps the halo updates of the
    ! arrays of its first call, so the arguments that are present must not change from one call to the next.
    if (with_uh0) then ; st%uh0(:,:,:) = 0.0 ; st%vh0(:,:,:) = 0.0 ; endif
    st%CS%eta_cor(:,:) = -1200.0 * fx%GV%m_to_H
    call step_bt(fx, st)
    call check_real(error, st%CS%eta_cor(is+1,js+2) / (-Dh), 1.0, thr=1.0e-10, &
                    more="a sink is limited to the mass in the cell")
    if (with_uh0) deallocate(st%uh0, st%vh0, st%u_uh0, st%v_vh0)
    call end_bt(fx, st)
  enddo

contains

  !> The relative face area of a zonal face [nondim]
  real function cu(i)
    integer, intent(in) :: i !< The i-index of the face
    cu = 1.0 + 0.5 * real(modulo(i, 2))
  end function cu

  !> The relative face area of a meridional face [nondim]
  real function cv(j)
    integer, intent(in) :: j !< The j-index of the face
    cv = 1.0 + 0.25 * real(modulo(j, 2))
  end function cv

  !> The reference transport through a zonal face, which is nonzero on every other face [H L2 T-1 ~> m3 s-1 or kg s-1]
  real function uref(i, j)
    integer, intent(in) :: i !< The i-index of the face
    integer, intent(in) :: j !< The j-index of the face
    uref = u_sh * real(modulo(i, 2)) * fx%G%mask2dCu(i,j) * Dh * fx%G%dy_Cu(i,j)
  end function uref

  !> The reference transport through a meridional face, which is nonzero on every other open face
  !! [H L2 T-1 ~> m3 s-1 or kg s-1]
  real function vref(i, j)
    integer, intent(in) :: i !< The i-index of the face
    integer, intent(in) :: j !< The j-index of the face
    vref = v_sh * real(modulo(j, 2)) * fx%G%mask2dCv(i,j) * Dh * fx%G%dx_Cv(i,j)
  end function vref
end subroutine test_corr_bound

!> A uniform mass source in a fluid at rest raises the sea surface height by n/nstep of the source after step n, or
!! with BT_ADJUST_SRC_FOR_FILTER by min(nstep - nfilter, n) / (nstep - nfilter) of it, so that the whole source is
!! in place when the filter starts.  The final height is the same with both, as the filter is symmetric about the
!! end of the step, but the time-mean height, which is found from the heights at the start of each step, differs.
subroutine test_src_filter(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real :: c ! The mass source over the baroclinic step [H ~> m or kg m-2]
  real :: dtbt, dt_filt ! The barotropic time step and the half-width of the filter [T ~> s]
  real :: wv(20), wa(21) ! The weights of the filter and of the time-mean height [nondim]
  real :: frac(0:20) ! The fraction of the source that is in place after each step [nondim]
  real :: eta_exp, etaav_exp ! The expected final and time-mean sea surface height anomalies [H ~> m or kg m-2]
  integer :: i, j, n, nstep, nfilter, nt, is, ie, js, je, mode
  character(len=60) :: adj

  do mode=1,2
    adj = 'BT_ADJUST_SRC_FOR_FILTER = False' ; if (mode == 2) adj = 'BT_ADJUST_SRC_FOR_FILTER = True'
    call init_bt(fx, st, "bt_src_filter", [character(len=60) :: 'USE_BT_CONT_TYPE = True', &
                 'BT_THICK_SCHEME = FROM_BT_CONT', 'INTEGRAL_BT_CONTINUITY = True', adj, &
                 'BT_PROJECT_VELOCITY = True', 'DT_BT_FILTER = -0.25', 'DTBT = 300.0'])
    call start_bt(fx, st)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    call fill_BT_cont(fx, st, .false.)
    call set_eta(fx, st, 0)
    c = 0.4 * fx%GV%m_to_H
    st%CS%eta_cor(:,:) = c
    call step_bt(fx, st)

    ! The filter of DT_BT_FILTER = -0.25 has a half-width of an eighth of the baroclinic step.
    nstep = nint(dt_s / dtbt_s) ; dtbt = dtbt_s * fx%US%s_to_T ; dt_filt = 0.125 * dt_s * fx%US%s_to_T
    nfilter = ceiling(dt_filt / dtbt) ; nt = nstep + nfilter
    do n=0,nt
      frac(n) = real(n) / real(nstep)
      if (mode == 2) frac(n) = real(min(nstep - nfilter, n)) / real(nstep - nfilter)
    enddo
    do n=1,nt ; wv(n) = filter_weight(n, nstep, dtbt, dt_filt) ; enddo
    wa(nt+1) = 0.0
    do n=nt,1,-1 ; wa(n) = wa(n+1) + wv(n) ; enddo
    eta_exp = 0.0 ; etaav_exp = 0.0
    do n=1,nt
      eta_exp = eta_exp + c * frac(n) * wv(n) / sum(wv(1:nt))
      etaav_exp = etaav_exp + c * frac(n-1) * wa(n) / sum(wa(1:nt))
    enddo
    do j=js,je ; do i=is,ie
      call check_real(error, (st%eta_out(i,j) - eta_ref(fx)) * fx%GV%H_to_m, eta_exp * fx%GV%H_to_m, rel=.true., &
                      thr=1.0e-12, more="final height with a uniform mass source")
      call check_real(error, (st%etaav(i,j) - eta_ref(fx)) * fx%GV%H_to_m, etaav_exp * fx%GV%H_to_m, rel=.true., &
                      thr=1.0e-12, more="time-mean height with a uniform mass source")
    enddo ; enddo
    call check_real(error, eta_exp / c, 1.0, thr=1.0e-12, more="the whole source is in the final height")
    call end_bt(fx, st)
  enddo
end subroutine test_src_filter

!> A uniform flow that would carry far more than the CFL fraction of a cell in a baroclinic step has its integrated
!! transports limited to the CFL fraction of the volume of the upwind cell, which a sink reduces in every other
!! cell, so the time-mean transport through a face is that volume over the baroclinic step, and the change in the
!! height of a cell is the sink and the difference of the limited volumes of the cell and its upwind neighbor.
subroutine test_limit_transport(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real :: cfl ! The CFL number of the limit [nondim]
  real :: Dh ! The depth [H ~> m or kg m-2]
  real :: s ! The sink in every other cell [H ~> m or kg m-2]
  real :: u0 ! The initial velocity [m s-1]
  real :: dt ! The baroclinic time step [T ~> s]
  real :: trans_exp, deta_exp ! The expected time-mean transport [H L2 T-1 ~> m3 s-1 or kg s-1] and change in
                              ! height [H ~> m or kg m-2]
  integer :: i, j, is, ie, js, je, mode, iup

  cfl = 1.0e-3
  do mode=1,2
    u0 = 2.0 ; if (mode == 2) u0 = -2.0
    call init_bt(fx, st, "bt_limit_transport", [character(len=60) :: 'USE_BT_CONT_TYPE = True', &
                 'BT_THICK_SCHEME = FROM_BT_CONT', 'INTEGRAL_BT_CONTINUITY = True', &
                 'BT_LIMIT_INTEGRAL_TRANSPORT = True', 'MAXCFL_BT_CONT = 1.0e-3', 'DT_BT_FILTER = 0.0', &
                 'DTBT = 300.0', 'BT_PROJECT_VELOCITY = False'])
    call start_bt(fx, st)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    call fill_BT_cont(fx, st, .false.)
    call set_eta(fx, st, 0)
    st%u(:,:,:) = u0 * fx%US%m_s_to_L_T ; st%Ucor(:,:,:) = u0 * fx%US%m_s_to_L_T
    Dh = fx%G%bathyT(is,js) * fx%GV%Z_to_H ; s = 2.0 * fx%GV%m_to_H ; dt = dt_s * fx%US%s_to_T
    do j=js,je ; do i=is,ie ; st%CS%eta_cor(i,j) = -sink(i) ; enddo ; enddo
    call step_bt(fx, st)

    call check(error, abs(u0) * dt_s > 10.0 * cfl * fx%G%dxT(is,js) * fx%US%L_to_m, "the limit binds", &
               more="unlimited displacement over the limit")
    do j=js,je ; do i=is-1,ie
      ! The upwind cell is to the west of the face for an eastward flow, and to the east for a westward flow.
      iup = i ; if (u0 < 0.0) iup = i + 1
      trans_exp = sign(1.0, u0) * cfl * fx%G%areaT(is,j) * (Dh - sink(iup)) / dt
      call check_real(error, st%uhbtav(i,j) / trans_exp, 1.0, thr=1.0e-10, &
                      more="time-mean transport is limited by the upwind volume")
    enddo ; enddo
    do j=js,je ; do i=is,ie
      if (u0 > 0.0) then
        deta_exp = -sink(i) + cfl * (sink(i) - sink(i-1))
      else
        deta_exp = -sink(i) + cfl * (sink(i) - sink(i+1))
      endif
      call check_real(error, (st%eta_out(i,j) - eta_ref(fx)) * fx%GV%H_to_m, deta_exp * fx%GV%H_to_m, rel=.true., &
                      thr=1.0e-10, more="change in the height with the limited transports")
    enddo ; enddo
    call end_bt(fx, st)
  enddo

contains

  !> The sink in a cell, which is in every other cell [H ~> m or kg m-2]
  real function sink(i)
    integer, intent(in) :: i !< The i-index of the cell
    sink = s * real(modulo(i, 2))
  end function sink
end subroutine test_limit_transport

!> A uniform flow with a viscous remnant r < 1 in every layer decays by r**(1/nstep) in each barotropic step, or by
!! nstep r / (1 + (nstep - 1) r) with BT_STRONG_DRAG.  VISC_REM_BT_WEIGHT_BUG uses the layer weights that are clipped
!! to max(r, 1 - 0.5 / (nstep r)) without normalizing them, so that the barotropic velocity starts at that factor
!! of the layer velocity, and VEL_UNDERFLOW zeroes the velocity once it decays below the limit.
subroutine test_visc_rem(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real :: r ! The viscous remnant over the baroclinic step [nondim]
  real :: q ! The fraction of the velocity that remains in a barotropic step [nondim]
  real :: u, u_prev, u_min ! The velocities and the underflow limit [m s-1]
  real :: ubtav_exp ! The expected time-mean velocity [m s-1]
  integer :: i, j, n, nstep, is, ie, js, je, mode
  character(len=60) :: opt

  r = 0.5 ; nstep = nint(dt_s / dtbt_s)
  do mode=1,4
    select case (mode)
      case (1) ; opt = 'BT_STRONG_DRAG = False'
      case (2) ; opt = 'BT_STRONG_DRAG = True'
      case (3) ; opt = 'VISC_REM_BT_WEIGHT_BUG = True'
      case default ; opt = 'VEL_UNDERFLOW = 0.07'
    end select
    call setup_uniform(fx, st, "bt_visc_rem", [character(len=60) :: opt, 'BT_PROJECT_VELOCITY = True', &
                       'BEBT = 0.2'], 0.1)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    st%vr_u(:,:,:) = r ; st%vr_v(:,:,:) = r
    call step_bt(fx, st)

    q = r**(1.0 / real(nstep))
    if (mode == 2) q = (real(nstep) * r) / (1.0 + real(nstep-1) * r)
    u = 0.1
    if (mode == 3) u = 0.1 * max(r, 1.0 - 0.5 / (real(nstep) * r))
    u_min = 0.0 ; if (mode == 4) u_min = 0.07
    ubtav_exp = 0.0
    do n=1,nstep
      u_prev = u ; u = q * u
      if (abs(u) < u_min) u = 0.0
      ubtav_exp = ubtav_exp + ((1.2 * u) - (0.2 * u_prev)) / real(nstep)
    enddo
    if (mode == 4) call check(error, (u == 0.0) .and. (0.1 * q**5 > u_min), &
                              "the velocity falls below the underflow limit during the step", more="underflow")
    do j=js,je ; do i=is-1,ie
      call check_real(error, st%CS%ubtav(i,j) * fx%US%L_T_to_m_s, ubtav_exp, rel=.true., thr=1.0e-12, &
                      more="time-mean velocity of a uniform flow with viscous remnants")
    enddo ; enddo
    call check_real(error, maxval(abs(st%acc_u(is-1:ie,js:je,:))), 0.0, thr=0.0, &
                    more="no barotropic acceleration of a uniform flow")
    call check_real(error, maxval(abs(st%eta_out(is:ie,js:je) - eta_ref(fx))), 0.0, &
                    thr=1.0e-13*(1.0 + abs(eta_ref(fx))), more="a uniform zonal flow leaves the height flat")
    call end_bt(fx, st)
  enddo
end subroutine test_visc_rem

!> A standing wave with a viscous remnant r < 1 follows the recurrence of the scheme with a decay of the velocity
!! in every step.  With BT_STRONG_DRAG the time-mean pressure force is passed on to the layers, scaled by
!! min(q**nstep / r, 1) if RESCALE_STRONG_DRAG is true.  With VISC_REM_BT_WEIGHT_BUG the barotropic gravity is
!! the sum of the clipped layer weights times g, and the layers are given the rest of the pressure force of the
!! mean of the initial and final heights.
subroutine test_drag_wave(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real :: r ! The viscous remnant over the baroclinic step [nondim]
  real :: q ! The fraction of the velocity that remains in a barotropic step [nondim]
  real :: w ! The sum of the weights of the layers [nondim]
  real :: s ! The factor that rescales the accelerations [nondim]
  real :: a(0:10), U(0:10), a_pred(10) ! The amplitudes of the height [H ~> m or kg m-2] and velocity
                                       ! [L T-1 ~> m s-1], and of the height of the pressure force [H ~> m or kg m-2]
  real :: dx, k0, Kd ! The grid spacing [L ~> m] and the wave numbers [L-1 ~> m-1]
  real :: D, g ! The depth [H ~> m or kg m-2] and gravity [L2 H-1 T-2 ~> m s-2 or m4 kg-1 s-2]
  real :: dtbt ! The barotropic time step [T ~> s]
  real :: acc_exp, uav_exp ! The expected acceleration [L T-2 ~> m s-2] and time-mean velocity [L T-1 ~> m s-1]
  real :: xc, xf ! The positions of a tracer point and of the face to its east [L ~> m]
  integer :: i, j, k, n, nstep, is, ie, js, je, mode
  character(len=60) :: opts(2)

  r = 0.5 ; nstep = nint(dt_s / dtbt_s)
  do mode=1,3
    select case (mode)
      case (1) ; opts = [character(len=60) :: 'BT_STRONG_DRAG = True', 'RESCALE_STRONG_DRAG = False']
      case (2) ; opts = [character(len=60) :: 'BT_STRONG_DRAG = True', 'RESCALE_STRONG_DRAG = True']
      case default ; opts = [character(len=60) :: 'BT_STRONG_DRAG = False', 'VISC_REM_BT_WEIGHT_BUG = True']
    end select
    call init_bt(fx, st, "bt_drag_wave", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                 'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 300.0', 'DT_BT_FILTER = 0.0', 'BEBT = 0.2', &
                 'BT_PROJECT_VELOCITY = False', opts])
    call start_bt(fx, st)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    call set_eta(fx, st, 1)
    st%vr_u(:,:,:) = r ; st%vr_v(:,:,:) = r
    call step_bt(fx, st)

    dx = fx%G%dxT(is,js) ; k0 = wave_number(fx%G) ; Kd = 2.0 * sin(0.5*k0*dx) / dx
    D = fx%G%bathyT(is,js) * fx%GV%Z_to_H ; g = fx%GV%g_Earth * fx%GV%H_to_Z
    dtbt = dtbt_s * fx%US%s_to_T
    q = r**(1.0 / real(nstep)) ; w = 1.0 ; s = 1.0
    if (mode < 3) q = (real(nstep) * r) / (1.0 + real(nstep-1) * r)
    if (mode == 2) s = min(q**nstep / r, 1.0)
    if (mode == 3) w = max(r, 1.0 - 0.5 / (real(nstep) * r))
    a(0) = amp_m * fx%GV%m_to_H ; U(0) = 0.0
    call wave_recurrence(nstep, nstep, dtbt, Kd, D, w*g, 0.2, .false., a, U, a_pred, 0.0, 0.0, 0.0, rem=q)
    acc_exp = 0.0 ; uav_exp = 0.0
    do n=1,nstep
      acc_exp = acc_exp + (w * g) * Kd * a_pred(n) / real(nstep)
      uav_exp = uav_exp + ((0.2 * U(n)) + (0.8 * U(n-1))) / real(nstep)
    enddo
    acc_exp = s * acc_exp + ((1.0 - w) * g) * Kd * (0.5 * (a(nstep) + a(0)))
    if (mode == 2) call check(error, s < 0.9, "the rescaling is substantial", more="rescaling factor")

    do j=js,je ; do i=is,ie
      xc = (real(i - is) + 0.5) * dx
      call check_real(error, (st%eta_out(i,j) - eta_ref(fx)) * fx%GV%H_to_m, a(nstep) * cos(k0*xc) * fx%GV%H_to_m, &
                      rel=.true., thr=1.0e-9, more="final height of a standing wave with drag")
    enddo ; enddo
    do j=js,je ; do i=is-1,ie
      xf = real(i - is + 1) * dx
      call check_real(error, st%CS%ubtav(i,j) * fx%US%L_T_to_m_s, uav_exp * sin(k0*xf) * fx%US%L_T_to_m_s, &
                      thr=1.0e-9*abs(uav_exp)*fx%US%L_T_to_m_s, more="time-mean velocity of a standing wave with drag")
      do k=1,fx%GV%ke
        call check_real(error, st%acc_u(i,j,k) * fx%US%L_T2_to_m_s2, acc_exp * sin(k0*xf) * fx%US%L_T2_to_m_s2, &
                        thr=1.0e-9*abs(acc_exp)*fx%US%L_T2_to_m_s2, more="layer acceleration of a wave with drag")
      enddo
    enddo ; enddo
    call end_bt(fx, st)
  enddo
end subroutine test_drag_wave

!> A standing wave with options that give the same wave, to round-off, as the defaults.
subroutine test_wave_variants(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  ! The older answers use another normalization of the time-means.  The non-Boussinesq solver raises the answer date
  ! to at least 20230701, so in the non-Boussinesq tests this case uses the newer answers.
  call standing_wave(error, "bt_wave_old", [character(len=60) :: 'BAROTROPIC_ANSWER_DATE = 20180101', &
                     'BT_PROJECT_VELOCITY = False'], 0.2, .false., .true.)
  ! The wide halos with a small stencil use more of the halos in the solver.
  call standing_wave(error, "bt_wave_bthalo", [character(len=60) :: 'DT_BT_FILTER = 0.0', 'BTHALO = 6', &
                     'BT_WIDE_HALO_MIN_STENCIL = 2', 'BT_PROJECT_VELOCITY = False'], 0.2, .false., .false.)
  call standing_wave(error, "bt_wave_debug", [character(len=60) :: 'DT_BT_FILTER = 0.0', 'DEBUG = True', &
                     'DEBUG_BT = True', 'DEBUG_BT_WIDE_HALOS = True', 'BT_PROJECT_VELOCITY = False'], &
                     0.2, .false., .false.)
end subroutine test_wave_variants

!> The older brackets of the meridional Coriolis term only change the order of a sum, so a geostrophic flow keeps
!! its balance to round-off.
subroutine test_cor_bracket(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call geostrophic(error, "bt_geo_bracket", [character(len=60) :: 'BT_USE_OLD_CORIOLIS_BRACKET_BUG = True', &
                   'BT_PROJECT_VELOCITY = False', 'SADOURNY = True'], 1.0e-9, adp_out=.true.)
end subroutine test_cor_bracket

!> A uniform sea surface height anomaly e relative to the height of the pressure force of the baroclinic solver gives
!! no pressure force on the open faces, but the faces in the walls have the gravity g of only the cell on their
!! open side, so the layers there are given g e / dy, with the sign of the direction into the wall, unless
!! MASK_COASTAL_PRESSURE_FORCE removes the pressure force on those faces.
subroutine test_mask_coastal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real :: pgf ! The expected pressure force on the faces in the northern wall [L T-2 ~> m s-2]
  real :: g ! The gravitational acceleration [L2 H-1 T-2 ~> m s-2 or m4 kg-1 s-2]
  real :: tol ! The tolerance of the comparisons [m s-2]
  integer :: i, k, is, ie, js, je, nz, mode
  character(len=60) :: msk

  do mode=1,2
    msk = 'MASK_COASTAL_PRESSURE_FORCE = False' ; if (mode == 2) msk = 'MASK_COASTAL_PRESSURE_FORCE = True'
    call init_bt(fx, st, "bt_mask_coastal", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                 'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 300.0', 'DT_BT_FILTER = 0.0', msk])
    call start_bt(fx, st)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
    allocate(st%ADp%bt_pgf_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
    call set_eta(fx, st, 3)
    call step_bt(fx, st, averaging=.true.)
    ! The fluid stays at rest, so the anomaly is the height of the uniform sea surface over that of the pressure
    ! force, which is 0.
    g = fx%GV%g_Earth * fx%GV%H_to_Z
    pgf = g * (amp_m * fx%GV%m_to_H + eta_ref(fx)) / fx%G%dyCv(is,je)
    tol = 1.0e-10 * abs(pgf) * fx%US%L_T2_to_m_s2
    if (mode == 2) pgf = 0.0
    do k=1,nz ; do i=is,ie
      call check_real(error, st%acc_v(i,je,k) * fx%US%L_T2_to_m_s2, pgf * fx%US%L_T2_to_m_s2, &
                      thr=tol, &
                      more="layer acceleration on the faces in the northern wall")
      call check_real(error, st%acc_v(i,js-1,k) * fx%US%L_T2_to_m_s2, -pgf * fx%US%L_T2_to_m_s2, &
                      thr=tol, &
                      more="layer acceleration on the faces in the southern wall")
      call check_real(error, st%ADp%bt_pgf_v(i,je,k) * fx%US%L_T2_to_m_s2, pgf * fx%US%L_T2_to_m_s2, &
                      thr=tol, &
                      more="stored pressure force on the faces in the northern wall")
      call check_real(error, st%ADp%bt_pgf_v(i,js-1,k) * fx%US%L_T2_to_m_s2, -pgf * fx%US%L_T2_to_m_s2, &
                      thr=tol, &
                      more="stored pressure force on the faces in the southern wall")
    enddo ; enddo
    call check_real(error, maxval(abs(st%acc_v(is:ie,js:je-1,:))), 0.0, thr=0.0, &
                    more="no pressure force on the open faces")
    call check_real(error, maxval(abs(st%acc_u(is-1:ie,js:je,:))), 0.0, thr=0.0, &
                    more="no zonal pressure force of a uniform height")
    deallocate(st%ADp%bt_pgf_v)
    call end_bt(fx, st)
  enddo
end subroutine test_mask_coastal

!> In the first barotropic step of a fluid at rest whose reference meridional velocity for the Coriolis terms is v0,
!! the zonal Coriolis acceleration is minus that of the reference velocity, which with the nonlinear potential
!! vorticity of the Sadourny scheme is -v0 (q(I,J) (Dv(i,J) + Dv(i+1,J)) + q(I,J-1) (Dv(i,J-1) + Dv(i+1,J-1))),
!! with q = f / (the sum of the four thicknesses around a vertex), and Dv the mean of the thicknesses to the south
!! and north of a meridional face.  With NONLIN_BT_COR_INDEX_BUG the Boussinesq solver takes the sea surface height
!! of the cell to the east instead of the north for Dv, which differs with a sea surface height that varies in
!! both directions.
subroutine test_nonlin_cor_index(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real :: Dh ! The depth [H ~> m or kg m-2]
  real :: f ! The Coriolis parameter [T-1 ~> s-1]
  real :: v0 ! The reference meridional velocity [L T-1 ~> m s-1]
  real :: cor_exp ! The expected zonal acceleration [L T-2 ~> m s-2]
  integer :: i, j, k, is, ie, js, je, mode
  logical :: bug
  character(len=60) :: bl

  do mode=1,2
    bl = 'NONLIN_BT_COR_INDEX_BUG = True' ; if (mode == 2) bl = 'NONLIN_BT_COR_INDEX_BUG = False'
    call init_bt(fx, st, "bt_cor_index", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                 'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 300.0', 'DT_BT_FILTER = 0.0', &
                 'LINEARIZED_BT_CORIOLIS = False', 'SADOURNY = True', bl], f_mks=f_s1)
    call start_bt(fx, st)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    Dh = fx%G%bathyT(is,js) * fx%GV%Z_to_H ; f = f_s1 * fx%US%T_to_s ; v0 = 0.1 * fx%US%m_s_to_L_T
    bug = (mode == 1) .and. fx%GV%Boussinesq
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      st%eta(i,j) = eta_ref(fx) + e_anom(i, j)
    enddo ; enddo
    ! The pressure force of the baroclinic solver used the same height, so there is no barotropic pressure force.
    st%eta_PF(:,:) = st%eta(:,:)
    st%Vcor(:,:,:) = v0
    call step_bt(fx, st, dt_in=dtbt_s)
    ! The faces in the rows next to the walls also use the vertices on the walls, which are not checked.
    do j=js+1,je-1 ; do i=is-1,ie
      cor_exp = -v0 * ((q(i,j) * (dv(i,j) + dv(i+1,j))) + (q(i,j-1) * (dv(i,j-1) + dv(i+1,j-1))))
      do k=1,fx%GV%ke
        call check_real(error, st%acc_u(i,j,k) * fx%US%L_T2_to_m_s2, cor_exp * fx%US%L_T2_to_m_s2, rel=.true., &
                        thr=1.0e-10, more="zonal Coriolis acceleration with the nonlinear potential vorticity")
      enddo
    enddo ; enddo
    call end_bt(fx, st)
  enddo

contains

  !> The sea surface height anomaly, which varies in x and y [H ~> m or kg m-2]
  real function e_anom(i, j)
    integer, intent(in) :: i !< The i-index of the cell
    integer, intent(in) :: j !< The j-index of the cell
    e_anom = (20.0 * cos(wave_number(fx%G) * (real(iw(fx%G, i) - is) + 0.5) * fx%G%dxT(is,js)) + &
              10.0 * real(min(max(j, js), je) - js)) * fx%GV%m_to_H
  end function e_anom

  !> The total thickness of a cell [H ~> m or kg m-2]
  real function htot(i, j)
    integer, intent(in) :: i !< The i-index of the cell
    integer, intent(in) :: j !< The j-index of the cell
    htot = Dh + e_anom(i, j)
  end function htot

  !> The thickness at a meridional face for the Coriolis terms [H ~> m or kg m-2]
  real function dv(i, j)
    integer, intent(in) :: i !< The i-index of the face
    integer, intent(in) :: j !< The J-index of the face
    if (bug) then
      dv = 0.5 * (htot(i, j) + htot(i+1, j))
    else
      dv = 0.5 * (htot(i, j) + htot(i, j+1))
    endif
  end function dv

  !> The potential vorticity at a vertex [T-1 H-1 ~> s-1 m-1 or m2 s-1 kg-1]
  real function q(i, j)
    integer, intent(in) :: i !< The I-index of the vertex
    integer, intent(in) :: j !< The J-index of the vertex
    q = f / ((htot(i, j) + htot(i+1, j)) + (htot(i, j+1) + htot(i+1, j+1)))
  end function q
end subroutine test_nonlin_cor_index

!> The zonal Coriolis acceleration in the first barotropic step of a fluid at rest, with a reference meridional
!! velocity v0 only on a northern and a southern open boundary, is -2 v0 f4, with f4 the product of the depth and
!! linearized potential vorticity at the boundary.  With OBC_PROJECTION_BUG both are found from both sides of the
!! boundary, which gives f / 4 for any depths.  Without it, the depth is that of the interior cell, and the
!! potential vorticity weights the interior cells by 1.5, which gives 1.25 f D_in / (3 D_in + 2 D_out).
subroutine test_obc_projection(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real :: D0 ! The depth of the first row [Z ~> m]
  real :: dep(0:5) ! The relative depths of the rows [nondim]
  real :: f ! The Coriolis parameter [T-1 ~> s-1]
  real :: v0 ! The reference meridional velocity [L T-1 ~> m s-1]
  real :: f4(2) ! The products of the depth and potential vorticity at the northern and southern boundaries [T-1 ~> s-1]
  integer :: i, j, k, is, ie, js, je, nz, mode, jr(2)

  do mode=1,2
    call init_bt(fx, st, "bt_obc_pv", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                 'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 300.0', 'DT_BT_FILTER = 0.0', &
                 merge('OBC_PROJECTION_BUG = True ', 'OBC_PROJECTION_BUG = False', mode == 1)], f_mks=f_s1)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
    ! The depth increases by a tenth of the depth of the first row in each row.
    D0 = fx%G%bathyT(is,js)
    do j=0,5 ; dep(j) = 1.0 + 0.1 * real(j) ; enddo
    do j=fx%G%jsd,fx%G%jed
      fx%G%bathyT(:,j) = D0 * dep(min(max(j - js, 0), 5))
      do k=1,nz ; st%h(:,j,k) = fx%G%bathyT(:,j) * fx%GV%Z_to_H / real(nz) ; enddo
    enddo
    call build_bt_obc(fx, st, 4)
    call start_bt(fx, st)
    f = f_s1 * fx%US%T_to_s ; v0 = 0.1 * fx%US%m_s_to_L_T
    ! The fluid is at rest, with the column mass of the full depth in the non-Boussinesq solver.
    do j=fx%G%jsd,fx%G%jed
      st%eta(:,j) = 0.0
      if (.not.fx%GV%Boussinesq) st%eta(:,j) = fx%G%bathyT(:,j) * fx%GV%Z_to_H
    enddo
    st%eta_PF(:,:) = st%eta(:,:)
    st%Vcor(:,js+1,:) = v0 ; st%Vcor(:,js+3,:) = v0
    call step_bt(fx, st, dt_in=dtbt_s)

    ! The northern boundary is at J = js+1 with the interior row js+1, and the southern boundary is at J = js+3
    ! with the interior row js+4.
    jr = [js+1, js+4]
    if (mode == 1) then
      f4(:) = 0.25 * f
    else
      f4(1) = 1.25 * f * dep(1) / ((3.0 * dep(1)) + (2.0 * dep(2)))
      f4(2) = 1.25 * f * dep(4) / ((2.0 * dep(3)) + (3.0 * dep(4)))
    endif
    do k=1,nz ; do i=is,ie ; do j=1,2
      call check_real(error, st%acc_u(i,jr(j),k) * fx%US%L_T2_to_m_s2, -2.0 * v0 * f4(j) * fx%US%L_T2_to_m_s2, &
                      rel=.true., thr=1.0e-10, more="zonal Coriolis acceleration next to an open boundary")
    enddo ; enddo ; enddo
    call free_bt_obc(st)
    nullify(st%OBC)
    call end_bt(fx, st)
  enddo
end subroutine test_obc_projection

!> Open boundaries with the other options of the potential vorticity and the continuity solver keep the properties
!! that they have in the main tests.  The Coriolis parameter is 0, so the potential vorticity does not matter.
subroutine test_obc_variants(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=60) :: opts(3)

  ! obc_specified adds BT_PROJECT_VELOCITY = False itself.
  opts = [character(len=60) :: 'OBC_PROJECTION_BUG = True', 'LINEARIZED_BT_CORIOLIS = False', &
          'NONLIN_BT_COR_INDEX_BUG = False']
  call obc_specified(error, "bt_obc_pv_u", 1, ([character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                     'BT_THICK_SCHEME = ARITHMETIC', opts]), 0)
  call obc_specified(error, "bt_obc_pv_v", 2, ([character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                     'BT_THICK_SCHEME = ARITHMETIC', opts]), 0)
  call obc_rest(error, "bt_obc_pv_flather_u", 3, ([character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 300.0', 'BT_PROJECT_VELOCITY = False', opts]), 0)
  call obc_rest(error, "bt_obc_pv_flather_v", 4, ([character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 300.0', 'BT_PROJECT_VELOCITY = False', opts]), 0)
  call obc_rest(error, "bt_obc_flather_v_cont", 4, [character(len=60) :: 'USE_BT_CONT_TYPE = True', &
                'BT_THICK_SCHEME = FROM_BT_CONT', 'DTBT = 300.0'], 1)
  call obc_rest(error, "bt_obc_flather_u_int", 3, [character(len=60) :: 'USE_BT_CONT_TYPE = True', &
                'BT_THICK_SCHEME = FROM_BT_CONT', 'INTEGRAL_BT_CONTINUITY = True', 'DTBT = 300.0'], 1)
  call obc_rest(error, "bt_obc_flather_v_int", 4, [character(len=60) :: 'USE_BT_CONT_TYPE = True', &
                'BT_THICK_SCHEME = FROM_BT_CONT', 'INTEGRAL_BT_CONTINUITY = True', 'DTBT = 300.0'], 1)
  ! Flather boundaries on the western and southern sides, with the debugging output of the boundary arrays.
  call obc_rest(error, "bt_obc_flather_w", 5, [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 300.0', 'DEBUG = True', 'DEBUG_BT = True'], 0)
  call obc_rest(error, "bt_obc_flather_s", 6, [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 300.0', 'DEBUG = True', 'DEBUG_BT = True'], 0)
  call obc_rest(error, "bt_obc_flather_w_int", 5, [character(len=60) :: 'USE_BT_CONT_TYPE = True', &
                'BT_THICK_SCHEME = FROM_BT_CONT', 'INTEGRAL_BT_CONTINUITY = True', 'DTBT = 300.0'], 1)
  call obc_rest(error, "bt_obc_flather_s_int", 6, [character(len=60) :: 'USE_BT_CONT_TYPE = True', &
                'BT_THICK_SCHEME = FROM_BT_CONT', 'INTEGRAL_BT_CONTINUITY = True', 'DTBT = 300.0'], 1)
  call obc_rest(error, "bt_obc_flather_w_cont", 5, [character(len=60) :: 'USE_BT_CONT_TYPE = True', &
                'BT_THICK_SCHEME = FROM_BT_CONT', 'DTBT = 300.0'], 1)
  call obc_rest(error, "bt_obc_flather_s_cont", 6, [character(len=60) :: 'USE_BT_CONT_TYPE = True', &
                'BT_THICK_SCHEME = FROM_BT_CONT', 'DTBT = 300.0'], 1)
end subroutine test_obc_variants

!> OBC_GTOT_EDGE_WEIGHTS changes only the gravity in the cell outside of each open boundary, which only the pressure
!! force and the layer accelerations on the boundary faces use, and those are replaced by the boundary conditions,
!! so a wave that crosses a Flather boundary in layers whose thicknesses and pressure coefficients vary is the same
!! with and without the option.  (set_dtbt finds its own gravity and does not use the option.)
subroutine test_gtot_edge(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real, allocatable :: eta1(:,:) ! The final height of the run without the option [H ~> m or kg m-2]
  real, allocatable :: uh1(:,:), vh1(:,:) ! The time-mean transports [H L2 T-1 ~> m3 s-1 or kg s-1]
  real, allocatable :: au1(:,:,:), av1(:,:,:) ! The layer accelerations [L T-2 ~> m s-2]
  real :: g ! The gravitational acceleration [L2 H-1 T-2 ~> m s-2 or m4 kg-1 s-2]
  real :: c ! The relative change of the layer thicknesses from layer to layer [nondim]
  integer :: i, j, k, is, ie, js, je, nz, kind, wts

  do kind=3,4 ; do wts=1,2
    call init_bt(fx, st, "bt_gtot_edge", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                 'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 300.0', 'DT_BT_FILTER = 0.0', &
                 merge('OBC_GTOT_EDGE_WEIGHTS = False', 'OBC_GTOT_EDGE_WEIGHTS = True ', wts == 1)])
    call build_bt_obc(fx, st, kind)
    call start_bt(fx, st)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
    ! The layer thicknesses vary with position, so the layer weights differ between faces, and the pressure
    ! coefficients decrease with depth.
    g = fx%GV%g_Earth * fx%GV%H_to_Z
    do k=1,nz ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      c = 0.05 * real(iw(fx%G, i) - is) ; if (kind == 4) c = 0.05 * real(min(max(j, js), je) - js)
      st%h(i,j,k) = fx%G%bathyT(i,j) * fx%GV%Z_to_H / real(nz) * (1.0 + c * real(k - 3))
      st%pbce(i,j,k) = g * (1.0 - 0.15 * real(k-1))
    enddo ; enddo ; enddo
    call btcalc(st%h, fx%G, fx%GV, st%CS)
    call set_eta(fx, st, merge(1, 4, kind == 3))
    call step_bt(fx, st)
    if (wts == 1) then
      allocate(eta1, source=st%eta_out) ; allocate(uh1, source=st%uhbtav) ; allocate(vh1, source=st%vhbtav)
      allocate(au1, source=st%acc_u) ; allocate(av1, source=st%acc_v)
      call check(error, maxval(abs(st%uhbtav(is-1:ie,js:je))) + maxval(abs(st%vhbtav(is:ie,js-1:je))) > 0.0, &
                 "the wave crosses the boundaries", more="transport magnitude")
    else
      call check_real(error, maxval(abs(st%eta_out(is:ie,js:je) - eta1(is:ie,js:je))), 0.0, thr=0.0, &
                      more="the final height is the same with the edge weights")
      call check_real(error, maxval(abs(st%uhbtav(is-1:ie,js:je) - uh1(is-1:ie,js:je))), 0.0, thr=0.0, &
                      more="the zonal transports are the same with the edge weights")
      call check_real(error, maxval(abs(st%vhbtav(is:ie,js-1:je) - vh1(is:ie,js-1:je))), 0.0, thr=0.0, &
                      more="the meridional transports are the same with the edge weights")
      call check_real(error, maxval(abs(st%acc_u(is-1:ie,js:je,:) - au1(is-1:ie,js:je,:))), 0.0, thr=0.0, &
                      more="the zonal layer accelerations are the same with the edge weights")
      call check_real(error, maxval(abs(st%acc_v(is:ie,js-1:je,:) - av1(is:ie,js-1:je,:))), 0.0, thr=0.0, &
                      more="the meridional layer accelerations are the same with the edge weights")
      deallocate(eta1, uh1, vh1, au1, av1)
    endif
    call free_bt_obc(st)
    nullify(st%OBC)
    call end_bt(fx, st)
  enddo ; enddo
end subroutine test_gtot_edge

!> A sea surface height that is higher than the exterior of Flather boundaries, which has a height of 0, makes the
!! water leave the domain through them, so the volume decreases and the transport at the boundary is outward, but
!! by no more than a long wave with the full height carries through the boundary in a baroclinic step.  An eastern
!! Flather boundary at I = is+2 and a western one at I = is+5 are mirror images about the middle of the interior
!! cells, as are a northern one at J = js+1 and a southern one at J = js+3, so they have the same outflow.
subroutine test_flather_outflow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real :: vol(3:6) ! The change in volume [m3]
  real :: tr(3:6,8) ! The transports through the Flather boundaries [m3 s-1]
  real :: c_mks ! The long wave speed [m s-1]
  real :: len_mks ! The length of a Flather boundary [m]
  integer :: n, is, ie, js, je, kind, nlen

  do kind=3,6
    call init_bt(fx, st, "bt_flather_out", [character(len=60) :: 'USE_BT_CONT_TYPE = False', &
                 'BT_THICK_SCHEME = ARITHMETIC', 'DTBT = 300.0', 'DT_BT_FILTER = 0.0', 'BT_PROJECT_VELOCITY = False'])
    call build_bt_obc(fx, st, kind)
    call start_bt(fx, st)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    call set_eta(fx, st, 3)
    call step_bt(fx, st)
    vol(kind) = area_sum(fx%G, st%eta_out - st%eta) * fx%GV%H_to_m * fx%US%L_to_m**2
    tr(kind,:) = 0.0
    select case (kind)
      case (3) ; nlen = je-js+1 ; tr(kind,1:nlen) = st%uhbtav(is+2,js:je)
      case (4) ; nlen = ie-is+1 ; tr(kind,1:nlen) = st%vhbtav(is:ie,js+1)
      case (5) ; nlen = je-js+1 ; tr(kind,1:nlen) = st%uhbtav(is+5,js:je)
      case default ; nlen = ie-is+1 ; tr(kind,1:nlen) = st%vhbtav(is:ie,js+3)
    end select
    tr(kind,:) = tr(kind,:) * fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T
    c_mks = sqrt(fx%GV%g_Earth * fx%US%L_T_to_m_s**2 * fx%US%m_to_Z * fx%G%bathyT(is,js) * fx%US%Z_to_m)
    len_mks = real(nlen) * fx%G%dyCu(is,js) * fx%US%L_to_m
    if ((kind == 4) .or. (kind == 6)) len_mks = real(nlen) * fx%G%dxCv(is,js) * fx%US%L_to_m
    call check(error, vol(kind) < 0.0, "volume leaves through the Flather boundary", more="volume change is negative")
    call check(error, -vol(kind) < c_mks * amp_m * len_mks * dt_s, "the outflow is less than a long wave carries", &
               more="volume change is bounded")
    do n=1,nlen
      if ((kind == 3) .or. (kind == 4)) then
        call check(error, tr(kind,n) > 0.0, "transport is outward at an eastern or northern Flather boundary", &
                   more="eastern or northern outflow")
      else
        call check(error, tr(kind,n) < 0.0, "transport is outward at a western or southern Flather boundary", &
                   more="western or southern outflow")
      endif
    enddo
    call free_bt_obc(st)
    nullify(st%OBC)
    call end_bt(fx, st)
  enddo
  call check_real(error, vol(5), vol(3), rel=.true., thr=1.0e-12, more="mirror-image eastern and western outflow")
  call check_real(error, vol(6), vol(4), rel=.true., thr=1.0e-12, more="mirror-image northern and southern outflow")
  do n=1,8
    call check_real(error, -tr(5,n), tr(3,n), thr=1.0e-12*maxval(abs(tr(3,:))), &
                    more="mirror-image eastern and western transports")
    call check_real(error, -tr(6,n), tr(4,n), thr=1.0e-12*maxval(abs(tr(4,:))), &
                    more="mirror-image northern and southern transports")
  enddo
end subroutine test_flather_outflow

!> The layer thicknesses at the faces from the BT_cont_type are passed to the diagnostics of the baroclinic solver,
!! whether the transports are integrated in time or not, on every face of the computational domain, and are left
!! as they were if the solver does not use the BT_cont_type.
subroutine test_adp_fields(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(bt_state) :: st ! The barotropic solver and its state
  real :: Dh ! The depth [H ~> m or kg m-2]
  real :: ksum ! The sum of the layer numbers [nondim]
  real :: hu_exp, hv_exp ! The expected thicknesses at the faces [H ~> m or kg m-2]
  integer :: i, j, k, is, ie, js, je, nz, mode
  character(len=60) :: lines(4)

  do mode=1,3
    select case (mode)
      case (1) ; lines = [character(len=60) :: 'USE_BT_CONT_TYPE = True', 'BT_THICK_SCHEME = FROM_BT_CONT', &
                          'INTEGRAL_BT_CONTINUITY = False', 'DTBT = 300.0']
      case (2) ; lines = [character(len=60) :: 'USE_BT_CONT_TYPE = True', 'BT_THICK_SCHEME = FROM_BT_CONT', &
                          'INTEGRAL_BT_CONTINUITY = True', 'DTBT = 300.0']
      case default ; lines = [character(len=60) :: 'USE_BT_CONT_TYPE = False', 'BT_THICK_SCHEME = ARITHMETIC', &
                              'INTEGRAL_BT_CONTINUITY = False', 'DTBT = 300.0']
    end select
    call init_bt(fx, st, "bt_adp_hu", lines)
    call start_bt(fx, st)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
    Dh = fx%G%bathyT(is,js) * fx%GV%Z_to_H ; ksum = 0.5 * real(nz * (nz+1))
    if (mode < 3) then
      call fill_BT_cont(fx, st, .false.)
      ! The thicknesses at u points increase with depth, and those at v points decrease.
      do k=1,nz
        st%BT_cont%h_u(:,:,k) = real(k) * Dh / ksum
        st%BT_cont%h_v(:,:,k) = real(nz+1-k) * Dh / ksum
      enddo
    endif
    allocate(st%ADp%diag_hu(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=-1.0)
    allocate(st%ADp%diag_hv(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=-1.0)
    call set_eta(fx, st, 0)
    call step_bt(fx, st)
    do k=1,nz
      hu_exp = real(k) * Dh / ksum ; hv_exp = real(nz+1-k) * Dh / ksum
      if (mode == 3) then ; hu_exp = -1.0 ; hv_exp = -1.0 ; endif
      do j=js,je ; do i=is-1,ie
        call check_real(error, st%ADp%diag_hu(i,j,k), hu_exp, rel=.true., thr=1.0e-12, &
                        more="layer thickness at u points from the BT_cont_type")
      enddo ; enddo
      do j=js-1,je ; do i=is,ie
        call check_real(error, st%ADp%diag_hv(i,j,k), hv_exp, rel=.true., thr=1.0e-12, &
                        more="layer thickness at v points from the BT_cont_type")
      enddo ; enddo
    enddo
    deallocate(st%ADp%diag_hu, st%ADp%diag_hv)
    call end_bt(fx, st)
  enddo
end subroutine test_adp_fields

end module MOM_barotropic_options_tests
