! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diabatic driver in layered mode with a sponge and with the double diffusion of the older method.
!!
!! The expected values are the relaxation of the temperature by a sponge to (T + d T_ref) / (1 + d) with
!! d = dt / (the restoring time), the water that the sponge moves across an interface that is away from its target,
!! which changes the thicknesses, the diagnosed diapycnal velocity and the velocities, the conservation of heat, salt
!! and depth, and the extra diffusion of salinity and of a passive tracer by salt fingers, which is found from the
!! density ratio of the column.
module MOM_diabatic_extra_tests

use MOM_diabatic_driver_tests, only : dia_case, begin, finish, step, col_heat, col_salt, col_depth, dt_s
use MOM_diabatic_driver_tests, only : init_tracers, pseudo_salt, implicit_diffusion
use MOM_diabatic_layered_more_tests, only : set_state, lean_fluxes, lay_params
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real, check_real_array
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("a sponge in layered mode relaxes the temperature and moves an interface to its target", &
                 test_layer_sponge), &
    new_unittest("a sponge with a mixed layer density in layered mode damps the mixed layer once", &
                 test_layer_sponge_ml), &
    new_unittest("double diffusion in layered mode mixes salt and tracers by the salt finger diffusivity", &
                 test_layer_ddiff) ]
end subroutine collect_tests

!> Set up a column of layers at their target densities, without mixing, in the layered mode.
subroutine layer_state(fx, c, nkmb)
  type(test_fixture_type), intent(in)    :: fx   !< The model setup
  type(dia_case),          intent(inout) :: c    !< The state and structures of the test
  integer,                 intent(in)    :: nkmb !< The number of mixed and buffer layers, or 0

  call lean_fluxes(fx, c)
  call set_state(fx, c, nkmb)
  c%u(:,:,:) = 0.0 ; c%v(:,:,:) = 0.0
end subroutine layer_state

!> A sponge in layered mode relaxes the temperature of the layers, which have no other changes, to
!! (T + d 10) / (1 + d), with d = dt / 3600 s, and moves the interfaces toward their targets.  The targets of the
!! interfaces are at 0, -100, -250, -300, -400 and -500 m, which apply_sponge stretches by 0.2 to the depth of the
!! column of 5 layers of 20 m, so that they are at the interfaces of the model except the third one, which is at
!! -50 m, 10 m below that of the model.  The sponge moves w = 10 d m of water from layer 3 up into layer 2, so
!!  - the thickness of layer 2 grows by w and that of layer 3 falls by w, with no other changes;
!!  - layer 2 mixes in w of water at the target temperature, to (h T + 10 (d h + w)) / (h (1 + d) + w);
!!  - the diapycnal velocity at the third interface is (ea - eb) / dt = -w / dt, and 0 at the others;
!!  - the velocity of layer 2 mixes in the w of water from layer 3, to (h u_2 + w u_3) / (h + w), with the velocities
!!    of the other layers unchanged, and the same for the meridional velocity;
!!  - the salinity, which is not damped, is not changed.
subroutine test_layer_sponge(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: T0(5), S0(5), h0(5) ! The initial temperature [degC], salinity [ppt] and thicknesses [m]
  real :: u0(5), v0(5) ! The initial zonal and meridional velocities [m s-1]
  real :: T_exp(5), h_exp(5), u_exp(5), v_exp(5) ! The expected temperatures [degC], thicknesses [m] and
                                                 ! velocities [m s-1]
  real :: wd(6), wd_exp(6) ! The diagnosed diapycnal velocity and its expected value [m s-1]
  real :: d   ! The damping per time step [nondim]
  real :: w_m ! The water that the sponge moves up across the third interface [m]
  integer :: k, is, js

  d = dt_s / 3600.0
  call begin(fx, c, "dia_lsponge", lay_params([character(len=60) :: 'SPONGE = True', 'KD = 0.0', 'KD_MIN = 0.0']), &
             ALE=.false., layer_sponge=.true., sponge_eta=[0.0, -100.0, -250.0, -300.0, -400.0, -500.0])
  call lean_fluxes(fx, c)
  call set_state(fx, c, 0)
  is = fx%G%isc ; js = fx%G%jsc
  call check(error, associated(c%CS%sponge_CSp, c%sponge), .true., more="the layered sponge is stored")
  ! The driver fills the diapycnal velocity when it is allocated, as it is when its diagnostic is requested.
  allocate(c%CDp%diapyc_vel(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke+1), source=0.0)
  do k=1,5
    T0(k) = c%T(is,js,k) * fx%US%C_to_degC ; S0(k) = c%S(is,js,k) * fx%US%S_to_ppt
    h0(k) = c%h(is,js,k) * fx%GV%H_to_m
    u0(k) = c%u(is,js,k) * fx%US%L_T_to_m_s ; v0(k) = c%v(is,js,k) * fx%US%L_T_to_m_s
  enddo
  call step(fx, c)

  w_m = d * 10.0
  T_exp(:) = (T0(:) + 10.0 * d) / (1.0 + d)
  T_exp(2) = (h0(2) * T0(2) + 10.0 * (d * h0(2) + w_m)) / (h0(2) * (1.0 + d) + w_m)
  h_exp(:) = h0(:) ; h_exp(2) = h0(2) + w_m ; h_exp(3) = h0(3) - w_m
  u_exp(:) = u0(:) ; u_exp(2) = (h0(2) * u0(2) + w_m * u0(3)) / (h0(2) + w_m)
  v_exp(:) = v0(:) ; v_exp(2) = (h0(2) * v0(2) + w_m * v0(3)) / (h0(2) + w_m)
  wd_exp(:) = 0.0 ; wd_exp(3) = -w_m / dt_s
  wd(:) = c%CDp%diapyc_vel(is,js,:) * (fx%GV%H_to_m * fx%US%s_to_T)
  call check_real_array(error, c%T(is,js,:) * fx%US%C_to_degC, T_exp, thr=1.0e-10, &
                        more="the layered sponge relaxes the temperature to its target, and layer 2 takes in "// &
                        "water at the target temperature [degC]")
  call check_real_array(error, c%S(is,js,:) * fx%US%S_to_ppt, S0, thr=1.0e-10, &
                        more="the layered sponge does not change the salinity [ppt]")
  call check_real_array(error, c%h(is,js,:) * fx%GV%H_to_m, h_exp, thr=1.0e-10, &
                        more="the sponge moves the third interface 10 d m down toward its target [m]")
  call check_real(error, (c%h(is,js,2) + c%h(is,js,3)) * fx%GV%H_to_m, h0(2) + h0(3), thr=1.0e-10, &
                  more="the water moves from layer 3 to layer 2 [m]")
  call check_real_array(error, wd, wd_exp, thr=1.0e-12, &
                        more="the diapycnal velocity is the water moved by the sponge, (ea - eb) / dt [m s-1]")
  call check_real_array(error, c%u(is,js,:) * fx%US%L_T_to_m_s, u_exp, thr=1.0e-12, &
                        more="the zonal velocity of layer 2 mixes in the water from layer 3 [m s-1]")
  call check_real_array(error, c%v(is,js,:) * fx%US%L_T_to_m_s, v_exp, thr=1.0e-12, &
                        more="the meridional velocity of layer 2 mixes in the water from layer 3 [m s-1]")
  deallocate(c%CDp%diapyc_vel)
  call finish(fx, c)
end subroutine test_layer_sponge

!> A sponge of the mixed layer density, with a bulk mixed layer of one layer and two buffer layers, conserves the
!! depth of the column.  The bulk mixed layer runs before the sponge, and the sponge is the last step that changes
!! the temperature and the thicknesses, so a run without the sponge gives the state that the sponge starts from:
!! T_pre and h_pre.  The target interfaces are 0, -100, ..., -500 m, which are stretched by 0.2 to the depth of the
!! column, and the step without the sponge has moved interfaces 4 and 5 slightly, so the sponge moves
!! w = (e - e_target) d of water up across interface K of the interior layers (k = 5 and 4), with d = dt / 3600 s.
!! Water that leaves the interior layers up across interface 4 is taken from the buffer layer 3.  The salinity is
!! not damped and does not change.  Each interior layer is relaxed to its target of 10 degC as
!! (h T + 10 (d h + inflow)) / (h (1 + d) + inflow), with the inflow of water from the layer below.  The mixed and
!! buffer layers, which get no inflow, should be relaxed once, to (T_pre + d 10) / (1 + d), but apply_sponge
!! relaxes them twice, first toward their own target and then toward that of the mixed layer, to
!! (T_pre + d (2 + d) 10) / (1 + d)^2 (#223).
subroutine test_layer_sponge_ml(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: depth0 ! The initial depth of the column [m]
  real :: T_pre(5), S_pre(5), h_pre(5) ! The temperature [degC], salinity [ppt] and thicknesses [m] after a step
                                       ! without the sponge
  real :: T_exp(5), h_exp(5) ! The expected temperature [degC] and thicknesses [m] after the sponge
  real :: e(6)   ! The interface heights before the sponge [m]
  real :: e_str  ! The stretching of the target interfaces to the depth of the column [nondim]
  real :: w      ! The water that the sponge moves up across the interface above a layer [m]
  real :: wb     ! The water that the sponge moves up across the interface below a layer [m]
  real :: inflow ! The water that enters an interior layer from below [m]
  real :: d      ! The damping per time step [nondim]
  integer :: k, n, is, js
  character(len=60) :: sp_line ! The parameter that turns the sponge on or off

  d = dt_s / 3600.0
  do n=1,2
    sp_line = 'SPONGE = False' ; if (n == 2) sp_line = 'SPONGE = True'
    if (n == 1) then
      call begin(fx, c, "dia_lsponge_ml0", lay_params(([character(len=60) :: sp_line, 'KD = 1.0e-5', &
                 'KD_MIN = 1.0e-5', 'BULK_RI_ML = 0.05'])), ALE=.false., nkml=1, nkbl=2)
    else
      call begin(fx, c, "dia_lsponge_ml", lay_params(([character(len=60) :: sp_line, 'KD = 1.0e-5', &
                 'KD_MIN = 1.0e-5', 'BULK_RI_ML = 0.05'])), ALE=.false., nkml=1, nkbl=2, layer_sponge=.true., &
                 ml_dens=1034.0)
    endif
    call layer_state(fx, c, 3)
    is = fx%G%isc ; js = fx%G%jsc
    depth0 = col_depth(fx, c, is, js)
    c%fluxes%ustar(:,:) = 0.01 * (fx%US%m_to_Z * fx%US%T_to_s)
    call step(fx, c)
    call check_real(error, col_depth(fx, c, is, js), depth0, thr=1.0e-10 * depth0, &
                    more="the step conserves depth [m]")
    if (n == 1) then
      call check(error, c%CS%use_sponge, .false., more="there is no sponge in the first run")
      do k=1,5
        T_pre(k) = c%T(is,js,k) * fx%US%C_to_degC ; S_pre(k) = c%S(is,js,k) * fx%US%S_to_ppt
        h_pre(k) = c%h(is,js,k) * fx%GV%H_to_m
      enddo
      call finish(fx, c)
      cycle
    endif

    ! The changes by the sponge, from the bottom up through the interior layers 5 and 4
    e(1) = 0.0
    do k=1,5 ; e(k+1) = e(k) - h_pre(k) ; enddo
    e_str = e(6) / (-500.0)
    T_exp(:) = (T_pre(:) + 10.0 * d) / (1.0 + d)
    h_exp(:) = h_pre(:)
    wb = 0.0
    do k=5,4,-1
      w = (e(k) - e_str * (-100.0 * real(k-1))) * d
      inflow = max(wb, 0.0) - min(w, 0.0)
      T_exp(k) = (h_pre(k) * T_pre(k) + 10.0 * (d * h_pre(k) + inflow)) / (h_pre(k) * (1.0 + d) + inflow)
      h_exp(k) = h_pre(k) + (wb - w)
      wb = w
    enddo
    call check(error, (wb < 0.0) .and. (abs(wb) > 1.0e-6), .true., &
               more="the sponge moves water down from the buffer layer into the interior")
    h_exp(3) = h_pre(3) + wb

    call check(error, c%CS%use_sponge, .true., more="the sponge is used in the second run")
    call check_real_array(error, c%h(is,js,:) * fx%GV%H_to_m, h_exp, thr=1.0e-10, &
                          more="the sponge moves the interior interfaces toward their targets [m]")
    call check_real_array(error, c%S(is,js,:) * fx%US%S_to_ppt, S_pre, thr=1.0e-12, &
                          more="the sponge does not change the salinity, which it does not damp [ppt]")
    call check_real_array(error, c%T(is,js,4:5) * fx%US%C_to_degC, T_exp(4:5), thr=1.0e-10, &
                          more="the sponge relaxes the interior layers to the target once [degC]")
    call check_real_array(error, c%T(is,js,1:3) * fx%US%C_to_degC, T_exp(1:3), thr=1.0e-10, &
                          more="the sponge relaxes the mixed and buffer layers to the target once, "// &
                          "not twice [degC] (#223)")
    call finish(fx, c)
  enddo
end subroutine test_layer_sponge_ml

!> Double diffusion of the older method in layered mode, with and without MIX_BOUNDARY_TRACERS and with both vintages
!! of the expressions for the diffusivity (DOUBLE_DIFFUSION_ANSWER_DATE), conserves heat, salt, depth and a passive
!! tracer.  The layers are at their target densities of 1035 + 0.5 (k-1) kg m-3, with T = 30 - 6 (k-1) degC and
!! S = 5 - 0.875 (k-1) ppt, so that the density ratio at every interface is (0.2 x 6) / (0.8 x 0.875) = 1.714, in
!! the salt finger range below MAX_RRHO_SALT_FINGERS = 1.9.  The salt finger diffusivity of salinity is
!! Kd = 1e-4 (1 - (R - 1) / 0.9)^3 m2 s-1 = 8.8e-7 m2 s-1, and that of temperature is 0.7 Kd, which is added to the
!! diffusivity of density, so salinity and the passive tracers are diffused by an extra 0.3 Kd.
!!
!! The salinity is S = c0 + c1 T at the start, and the layered diffusion and entrainment mix the temperature, the
!! salinity and the tracers alike, so they keep this relation.  The anomaly S - (c0 + c1 T) after a step is then
!! that of the implicit diffusion of the initial salinity by the extra diffusivity, to within the product of the two
!! small changes, and the same holds for the pseudo-salt tracer, which starts as the salinity and is given the extra
!! diffusivity as an added entrainment, along both of the paths of the driver for it (with and without
!! MIX_BOUNDARY_TRACERS).  Without double diffusion the anomalies vanish.
subroutine test_layer_ddiff(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0, salt0, depth0, tr0 ! The initial heat [J m-2], salt [ppt m], depth [m] and tracer [ppt m] of the
                                    ! column
  real :: T_run(5,4), S_run(5,4), ps_run(5,4) ! The temperature [degC], salinity [ppt] and pseudo-salt [ppt] after
                                              ! the step of each run
  real :: T0(5), S0(5), h_m(5) ! The initial temperature [degC], salinity [ppt] and thicknesses [m]
  real :: ps(5)       ! The pseudo-salt [ppt]
  real :: Kd_x(6)     ! The extra diffusivity of salinity at the interfaces [m2 s-1]
  real :: anom_exp(5) ! The expected anomaly of the salinity and tracer from c0 + c1 T [ppt]
  real :: tol_anom    ! The tolerance of the anomalies [ppt]
  real :: c0          ! The salinity at 0 degC of the initial relation of salinity and temperature [ppt]
  real :: c1          ! The slope of the initial relation of salinity and temperature [ppt degC-1]
  real :: Rrho        ! The density ratio of the column [nondim]
  real :: Kd_dd       ! The salt finger diffusivity of salinity [m2 s-1]
  real :: dS_ref, dS_dd ! The salinity differences between the top two layers without and with double diffusion [ppt]
  integer :: k, n, is, js
  character(len=60) :: dd_line, mbt_line, date_line ! Parameters that differ between the runs
  character(len=48) :: run_name ! A description of the run for the messages

  do k=1,5
    T0(k) = 30.0 - 6.0 * real(k-1) ; S0(k) = 5.0 - 0.875 * real(k-1) ; h_m(k) = 20.0
  enddo
  c1 = 0.875 / 6.0 ; c0 = S0(1) - c1 * T0(1)
  Rrho = (0.2 * 6.0) / (0.8 * 0.875)
  Kd_dd = 1.0e-4 * ((1.0 - (Rrho - 1.0) / 0.9) * (1.0 - (Rrho - 1.0) / 0.9)) * (1.0 - (Rrho - 1.0) / 0.9)
  Kd_x(:) = 0.3 * Kd_dd ; Kd_x(1) = 0.0 ; Kd_x(6) = 0.0
  anom_exp(:) = implicit_diffusion(h_m, Kd_x, dt_s, S0) - S0(:)
  tol_anom = 1.0e-3 * maxval(abs(anom_exp))

  do n=1,4
    dd_line = 'DOUBLE_DIFFUSION = True' ; if (n == 2) dd_line = 'DOUBLE_DIFFUSION = False'
    mbt_line = 'MIX_BOUNDARY_TRACERS = True' ; if (n == 3) mbt_line = 'MIX_BOUNDARY_TRACERS = False'
    date_line = 'DOUBLE_DIFFUSION_ANSWER_DATE = 20261231'
    if (n == 4) date_line = 'DOUBLE_DIFFUSION_ANSWER_DATE = 20270101'
    run_name = ddiff_run_name(n)
    call begin(fx, c, "dia_lddiff"//char(48+n), lay_params(([character(len=60) :: 'KD = 1.0e-5', &
               'KD_MIN = 1.0e-5', 'USE_PSEUDO_SALT_TRACER = True', dd_line, mbt_line, date_line])), &
               ALE=.false., tracers=.true.)
    call layer_state(fx, c, 0)
    is = fx%G%isc ; js = fx%G%jsc
    do k=1,5
      c%T(:,:,k) = T0(k) * fx%US%degC_to_C
      c%S(:,:,k) = S0(k) * fx%US%ppt_to_S
    enddo
    call init_tracers(fx, c)
    call check_real_array(error, pseudo_salt(fx, c, is, js), S0, thr=1.0e-12, &
                          more="the pseudo-salt starts as the salinity [ppt], "//trim(run_name))
    heat0 = col_heat(fx, c, is, js) ; salt0 = col_salt(fx, c, is, js) ; depth0 = col_depth(fx, c, is, js)
    tr0 = sum(h_m * S0)
    call step(fx, c)
    ps(:) = pseudo_salt(fx, c, is, js)
    call check_real(error, col_heat(fx, c, is, js), heat0, thr=1.0e-9 * heat0, &
                    more="heat is conserved [J m-2], "//trim(run_name))
    call check_real(error, col_salt(fx, c, is, js), salt0, thr=1.0e-9 * salt0, &
                    more="salt is conserved [ppt m], "//trim(run_name))
    call check_real(error, col_depth(fx, c, is, js), depth0, thr=1.0e-10 * depth0, &
                    more="depth is conserved [m], "//trim(run_name))
    call check_real(error, sum((c%h(is,js,:) * fx%GV%H_to_m) * ps), tr0, thr=1.0e-12 * tr0, &
                    more="the tracer is conserved [ppt m], "//trim(run_name))
    do k=1,5
      T_run(k,n) = c%T(is,js,k) * fx%US%C_to_degC ; S_run(k,n) = c%S(is,js,k) * fx%US%S_to_ppt
      ps_run(k,n) = ps(k)
    enddo
    call finish(fx, c)
  enddo

  do n=1,4
    run_name = ddiff_run_name(n)
    if (n == 2) then
      call check_real_array(error, S_run(:,n) - (c0 + c1 * T_run(:,n)), [(0.0, k=1,5)], thr=tol_anom, &
                            more="the salinity keeps its relation with temperature [ppt], "//trim(run_name))
      call check_real_array(error, ps_run(:,n) - (c0 + c1 * T_run(:,n)), [(0.0, k=1,5)], thr=tol_anom, &
                            more="the tracer keeps the relation of the salinity with temperature [ppt], "// &
                            trim(run_name))
    else
      call check_real_array(error, S_run(:,n) - (c0 + c1 * T_run(:,n)), anom_exp, thr=tol_anom, &
                            more="the salinity is diffused by the extra salt finger diffusivity [ppt], "// &
                            trim(run_name))
      call check_real_array(error, ps_run(:,n) - (c0 + c1 * T_run(:,n)), anom_exp, thr=tol_anom, &
                            more="the tracer is diffused by the extra salt finger diffusivity [ppt], "// &
                            trim(run_name))
    endif
  enddo
  ! MIX_BOUNDARY_TRACERS only changes what is given to the tracer packages.
  call check_real_array(error, S_run(:,3), S_run(:,1), thr=1.0e-12, &
                        more="the tracer mixing of the boundary layers does not change the salinity [ppt]")
  call check_real_array(error, T_run(:,3), T_run(:,1), thr=1.0e-12, &
                        more="the tracer mixing of the boundary layers does not change the temperature [degC]")
  ! The two vintages of the salt finger expressions agree to roundoff.
  call check_real_array(error, S_run(:,4), S_run(:,1), thr=1.0e-12, &
                        more="both answer dates of double diffusion give the same salinity [ppt]")
  call check_real_array(error, T_run(:,4), T_run(:,1), thr=1.0e-12, &
                        more="both answer dates of double diffusion give the same temperature [degC]")
  call check_real_array(error, ps_run(:,4), ps_run(:,1), thr=1.0e-12, &
                        more="both answer dates of double diffusion give the same tracer [ppt]")
  ! The salt fingers reduce the salinity difference between the top layers by the extra diffusion of salinity,
  ! which is anom_exp(2) - anom_exp(1) = 5.2e-7 ppt.  The extra diffusivity of density that they add moves water
  ! between the layers, and this changes the difference much less.
  dS_dd = S_run(1,1) - S_run(2,1) ; dS_ref = S_run(1,2) - S_run(2,2)
  call check_real(error, dS_ref - dS_dd, anom_exp(2) - anom_exp(1), thr=0.01 * (anom_exp(2) - anom_exp(1)), &
                  more="salt fingers reduce the salinity difference of the top layers by the extra diffusion [ppt]")
end subroutine test_layer_ddiff

!> The description of a run of test_layer_ddiff
function ddiff_run_name(n) result(run_name)
  integer, intent(in) :: n !< The number of the run
  character(len=48) :: run_name !< The description of the run

  select case (n)
    case (1) ; run_name = "with double diffusion"
    case (2) ; run_name = "without double diffusion"
    case (3) ; run_name = "without MIX_BOUNDARY_TRACERS"
    case default ; run_name = "with the later answer date"
  end select
end function ddiff_run_name

end module MOM_diabatic_extra_tests
