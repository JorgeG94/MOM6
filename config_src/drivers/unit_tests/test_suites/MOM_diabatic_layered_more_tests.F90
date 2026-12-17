! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Further tests of the diabatic driver in layered (isopycnal) mode: the diagnostics of the entrainment, the
!! diapycnal accelerations and the tracer fluxes, the debugging output, KPP with and without a Langmuir enhancement
!! factor, CVMix convection, and the two solvers for the temperature and salinity.
!!
!! The setup is that of MOM_diabatic_layered_tests.  The expected values are the conservation of the heat, salt
!! and depth of the columns, the diagnosed diapycnal velocity that gives the change in the layer thicknesses, the
!! diagnosed diapycnal acceleration that gives the change of the velocity, the diagnosed tracer fluxes whose
!! convergence gives the change of the heat and salt of each layer, and agreement between runs that should give
!! the same result.  The diagnostics are tested by two programs: one requests them by name, and the other writes
!! every diagnostic as a checksum with its mean, minimum and maximum (DIAG_AS_CHKSUM), which is how the values of
!! the posted diagnostics that the driver does not keep (the tracer fluxes and the depth sums of the accelerations)
!! are read back.
module MOM_diabatic_layered_more_tests

use MOM_diabatic_driver_tests, only : dia_case, begin, finish, step, col_heat, col_salt, col_depth
use MOM_diabatic_driver_tests, only : dt_s
use MOM_diag_mediator, only : diag_set_state_ptrs
use MOM_forcing_type, only : allocate_forcing_type, deallocate_forcing_type
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_time_manager, only : set_time
use MOM_wave_interface, only : MOM_wave_interface_init, Update_Surface_Waves, Waves_end
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests, collect_diag_chksum_tests, set_state, lean_fluxes, lay_params

real, parameter :: layer_m = 20.0   !< The thickness of each layer [m]
real, parameter :: T_lay = 20.0     !< The temperature of the layers [degC]

!> The state of the interior column after a step of a scenario, in MKS units
type :: column_result
  real :: T(5) = 0.0   !< Temperature [degC]
  real :: S(5) = 0.0   !< Salinity [ppt]
  real :: h(5) = 0.0   !< Layer thicknesses [m]
  real :: u(5) = 0.0   !< Zonal velocity [m s-1]
  real :: v(5) = 0.0   !< Meridional velocity [m s-1]
  real :: Kv(6) = 0.0  !< The viscosity of the shear-driven mixing, KPP and convection at the interfaces [m2 s-1]
  real :: heat = 0.0   !< The change of the heat of the column [J m-2], or relative to the heat [nondim]
  real :: salt = 0.0   !< The change of the salt of the column relative to the salt [nondim]
  real :: depth = 0.0  !< The change of the depth of the column [m]
  real :: BLD = 0.0    !< The boundary layer depth [m]
end type column_result

contains

!> Collect the tests of the layered diabatic driver
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  ! The test of the VR12 Langmuir enhancement is the last one, because KPP_init keeps the Langmuir options of CVMix
  ! from its previous call (#133), which would change the KPP of the tests that follow it.
  tests = [ &
    new_unittest("debugging does not change the bulk mixed layer", test_debug_bml), &
    new_unittest("debugging does not change layered KPP", test_debug_kpp), &
    new_unittest("passing a Langmuir factor to KPP without Langmuir enhancement changes nothing", &
                 test_lamult_unused), &
    new_unittest("the tracer solver for T and S agrees with the layered solver", test_tracer_tridiag), &
    new_unittest("CVMix convection leaves a stable column alone and mixes an unstable one", test_cvmix_conv), &
    new_unittest("the Langmuir factor is the VR12 enhancement of the KPP mixing", test_lamult_vr12) ]
end subroutine collect_tests

!> Collect the test of the diagnostics, which is in a program of its own because FMS stops a program that registers
!! a requested diagnostic twice
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnosed diapycnal velocity and acceleration of layered diffusion", test_diags) ]
end subroutine collect_diag_tests

!> Collect the test of the diagnostics that are read back from the checksums that DIAG_AS_CHKSUM writes, which is
!! in a program of its own because that setting applies to every diagnostic of a program
subroutine collect_diag_chksum_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnosed diapycnal tracer fluxes and depth sums of the accelerations", test_flux_diags) ]
end subroutine collect_diag_chksum_tests

!> Set up a state of layers that are at their target densities, or with a lighter surface region, with a temperature
!! and a velocity that vary from layer to layer.  The surface region has the nkmb mixed and buffer layers.
subroutine set_state(fx, c, nkmb)
  type(test_fixture_type), intent(in)    :: fx   !< The model setup
  type(dia_case),          intent(inout) :: c    !< The state and structures of the test
  integer,                 intent(in)    :: nkmb !< The number of mixed and buffer layers, which is 0 if there are none
  real :: rho ! The density of a layer [kg m-3]
  integer :: k

  do k=1,fx%GV%ke
    rho = fx%GV%Rlay(k) * fx%US%R_to_kg_m3
    if (k <= nkmb) then ; rho = 1034.5 ; if (k == 1) rho = 1034.0 ; endif
    c%h(:,:,k) = layer_m * fx%GV%m_to_H
    c%T(:,:,k) = (T_lay + 0.3*real(k)) * fx%US%degC_to_C
    c%S(:,:,k) = ((rho - (1037.0 - 0.2*(T_lay + 0.3*real(k)))) / 0.8) * fx%US%ppt_to_S
    c%u(:,:,k) = (0.4 - 0.15*real(k) + 0.06*real(k)**2) * fx%US%m_s_to_L_T
    c%v(:,:,k) = (-0.1 + 0.07*real(k) - 0.03*real(k)**2) * fx%US%m_s_to_L_T
  enddo
end subroutine set_state

!> Replace the surface forcing of a test by one with a friction velocity, zero heat fluxes and a buoyancy flux.
subroutine lean_fluxes(fx, c, lamult)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(dia_case),          intent(inout) :: c  !< The state and structures of the test
  logical,       optional, intent(in)    :: lamult !< If true, the forcing has a Langmuir enhancement factor of 1

  call deallocate_forcing_type(c%fluxes)
  call allocate_forcing_type(fx%G, c%fluxes, ustar=.true., heat=.true., water=.true., salt=.true., lamult=lamult)
  allocate(c%fluxes%buoy(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
  if (present(lamult)) then ; if (lamult) c%fluxes%lamult(:,:) = 1.0 ; endif
end subroutine lean_fluxes

!> The parameters that a test needs for the density equation of state of the layers, then those of the test
function lay_params(extra) result(lines)
  character(len=*), intent(in) :: extra(:) !< The parameters of the test
  character(len=60), allocatable :: lines(:) !< All of them

  allocate(lines(size(extra)+1))
  lines(1) = 'RHO_T0_S0 = 1037.0'
  lines(2:) = extra
end function lay_params

!> Add an anomaly to layer 3 that is 1 degC warmer and 0.25 ppt saltier, which leaves its density unchanged, so that
!! diffusion changes the temperature and salinity of the layers, which it does not do with the linear profiles of
!! set_state, where each layer entrains as much from above as from below.
subroutine add_spice(fx, c)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(dia_case),          intent(inout) :: c  !< The state and structures of the test

  c%T(:,:,3) = c%T(:,:,3) + 1.0 * fx%US%degC_to_C
  c%S(:,:,3) = c%S(:,:,3) + 0.25 * fx%US%ppt_to_S
end subroutine add_spice

!> Test that the diagnosed diapycnal velocity gives the change in the thicknesses of the layers, which are changed by
!! the entrainments as  h' - h = dt (w_k - w_(k+1))  with w the upward diapycnal velocity at the interfaces, and
!! that the diagnosed diapycnal accelerations give the change in the velocities, at every face that the driver
!! solves, including the western and southern faces of symmetric memory.  The columns are all the same and the
!! domain is zonally reentrant, so the western face has the acceleration of the eastern one, and the southern and
!! northern faces, which have a halo column with no entrainment on their outer side, are mirror images, so they have
!! the same acceleration too.  The tracer flux diagnostics are only checked for registration here; their values are
!! checked by test_flux_diags.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real, allocatable :: h0(:,:,:), u0(:,:,:), v0(:,:,:) ! The initial state [H ~> m], [L T-1 ~> m s-1]
  real :: heat0, salt0, depth0, err_h, err_u, err_v, dh, wk, wk1 ! Column totals and errors [m], [m s-1]
  real :: du_mirror, dv_mirror ! The largest differences of the accelerations at the boundary faces [m s-2]
  integer :: i, j, k, is, js

  call begin(fx, c, "dia_lay_more_diags", lay_params([character(len=60) :: 'KD = 1.0e-2', 'KD_MIN = 1.0e-2']), &
             ALE=.false.)
  call check(error, c%CS%id_wd > 0, .true., more="the diapycnal velocity is requested")
  call check(error, c%CS%id_dudt_dia > 0, .true., more="the diapycnal acceleration is requested")
  call check(error, c%CS%id_Tdif > 0, .true., more="the diffusive temperature flux is requested")
  call check(error, c%CS%id_Tadv > 0, .true., more="the advective temperature flux is requested in layered mode")
  call check(error, c%CS%id_Sadv > 0, .true., more="the advective salinity flux is requested in layered mode")
  call lean_fluxes(fx, c)
  call set_state(fx, c, 0)
  is = fx%G%isc ; js = fx%G%jsc
  if (associated(c%ADp%diag_hfrac_u)) c%ADp%diag_hfrac_u(:,:,:) = 1.0 / real(fx%GV%ke)
  if (associated(c%ADp%diag_hfrac_v)) c%ADp%diag_hfrac_v(:,:,:) = 1.0 / real(fx%GV%ke)
  h0 = c%h ; u0 = c%u ; v0 = c%v
  heat0 = col_heat(fx, c, is, js) ; salt0 = col_salt(fx, c, is, js) ; depth0 = col_depth(fx, c, is, js)
  call step(fx, c)
  call check_real(error, col_heat(fx, c, is, js), heat0, thr=1.0e-10*abs(heat0), more="heat is conserved [J m-2]")
  call check_real(error, col_salt(fx, c, is, js), salt0, thr=1.0e-10*abs(salt0), more="salt is conserved [ppt m]")
  call check_real(error, col_depth(fx, c, is, js), depth0, thr=1.0e-12*depth0, more="depth is conserved [m]")
  call check(error, associated(c%CDp%diapyc_vel), .true., more="the diapycnal velocity is available")
  call check(error, associated(c%ADp%du_dt_dia), .true., more="the diapycnal acceleration is available")
  err_h = 0.0 ; err_u = 0.0 ; err_v = 0.0 ; du_mirror = -1.0 ; dv_mirror = -1.0
  if (associated(c%CDp%diapyc_vel)) then
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      wk = c%CDp%diapyc_vel(i,j,k) ; wk1 = c%CDp%diapyc_vel(i,j,k+1)
      dh = (c%h(i,j,k) - h0(i,j,k)) * fx%GV%H_to_m
      err_h = max(err_h, abs(dh - (dt_s * (wk - wk1)) * fx%GV%H_to_m * fx%US%s_to_T) / layer_m)
    enddo ; enddo ; enddo
    call check_real(error, maxval(abs(c%CDp%diapyc_vel(is:fx%G%iec,js:fx%G%jec,1))) + &
                    maxval(abs(c%CDp%diapyc_vel(is:fx%G%iec,js:fx%G%jec,fx%GV%ke+1))), 0.0, thr=0.0, &
                    more="no diapycnal velocity through the surface and the bottom")
  endif
  call check_real(error, err_h, 0.0, thr=1.0e-10, more="the diapycnal velocity gives the thickness change")
  call check(error, maxval(abs(c%h - h0)) * fx%GV%H_to_m > 1.0e-6, .true., more="the layers entrained water")
  if (associated(c%ADp%du_dt_dia) .and. associated(c%ADp%dv_dt_dia)) then
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do I=fx%G%IscB,fx%G%IecB
      err_u = max(err_u, abs((c%ADp%du_dt_dia(I,j,k) * dt_s*fx%US%s_to_T - (c%u(I,j,k) - u0(I,j,k))) &
                             * fx%US%L_T_to_m_s))
    enddo ; enddo ; enddo
    do k=1,fx%GV%ke ; do J=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
      err_v = max(err_v, abs((c%ADp%dv_dt_dia(i,J,k) * dt_s*fx%US%s_to_T - (c%v(i,J,k) - v0(i,J,k))) &
                             * fx%US%L_T_to_m_s))
    enddo ; enddo ; enddo
    du_mirror = maxval(abs(c%ADp%du_dt_dia(fx%G%IscB,js:fx%G%jec,:) - c%ADp%du_dt_dia(fx%G%IecB,js:fx%G%jec,:))) &
                * fx%US%L_T2_to_m_s2
    dv_mirror = maxval(abs(c%ADp%dv_dt_dia(is:fx%G%iec,fx%G%JscB,:) - c%ADp%dv_dt_dia(is:fx%G%iec,fx%G%JecB,:))) &
                * fx%US%L_T2_to_m_s2
  endif
  call check_real(error, err_u, 0.0, thr=1.0e-12, more="the diapycnal acceleration gives the change of u [m s-1]")
  call check_real(error, err_v, 0.0, thr=1.0e-12, more="the diapycnal acceleration gives the change of v [m s-1]")
  call check_real(error, du_mirror, 0.0, thr=0.0, &
                  more="the western and eastern faces have the same acceleration of u [m s-2]")
  call check_real(error, dv_mirror, 0.0, thr=0.0, &
                  more="the southern and northern faces have the same acceleration of v [m s-2]")
  call check(error, maxval(abs(c%u(fx%G%IscB,js,:) - u0(fx%G%IscB,js,:))) * fx%US%L_T_to_m_s > 1.0e-8, .true., &
             more="the velocity was mixed at the western face")
  call check(error, maxval(abs(c%v(is,fx%G%JscB,:) - v0(is,fx%G%JscB,:))) * fx%US%L_T_to_m_s > 1.0e-8, .true., &
             more="the velocity was mixed at the southern face")
  call check(error, maxval(abs(c%u - u0)) * fx%US%L_T_to_m_s > 1.0e-8, .true., more="the velocity was mixed")
  call finish(fx, c)
end subroutine test_diags

!> The diagnosed diapycnal tracer fluxes and the depth sums of the diapycnal accelerations, which the program that
!! runs this test writes as checksums with their means, minima and maxima over the interior points.
!!
!! With no surface fluxes and no bulk mixed layer, the sum of the diffusive and advective temperature fluxes at an
!! interface is the net downward transport of the implicit solve, (ea(k) T'(k-1) - eb(k-1) T'(k)) / dt, so that the
!! change of the heat content of each layer is the convergence of the fluxes,
!!   h'(k) T'(k) - h(k) T(k) = dt (F(K) - F(K+1)),
!! to within H_subroundoff, with F = 0 at the surface and the bottom.  So the total flux at each interface follows
!! from the change of the state, summed down from the surface.  The advective flux is the diagnosed diapycnal
!! velocity times the mean of the new temperatures on either side of the interface, and the diffusive flux is the
!! rest.  The same holds for the salinity.  Layer 3 has a spice anomaly, so that the temperatures and salinities of
!! the layers change, and it is 0.1 kg m-3 denser than its target, so that the layers entrain different amounts
!! from above and below.  The depth sum of the thickness-weighted diapycnal acceleration
!! (hf_dudt_dia_2d) is the sum of du_dt_dia times the thickness fractions, which are set to 1/nz here.  The posts
!! are compared through their means, minima and maxima.
subroutine test_flux_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real, allocatable :: h0(:,:,:) ! The initial thicknesses [H ~> m]
  real, allocatable :: T0(:,:,:) ! The initial temperatures [C ~> degC]
  real, allocatable :: S0(:,:,:) ! The initial salinities [S ~> ppt]
  real, allocatable :: Tdif(:,:,:), Tadv(:,:,:) ! The expected temperature fluxes at the interfaces [degC m s-1]
  real, allocatable :: Sdif(:,:,:), Sadv(:,:,:) ! The expected salinity fluxes at the interfaces [ppt m s-1]
  real, allocatable :: hf_u(:,:), hf_v(:,:) ! The expected depth sums of the accelerations [m s-2]
  real :: FT, FS     ! The total downward fluxes of temperature [degC m s-1] and salinity [ppt m s-1]
  real :: w          ! The upward diapycnal velocity at an interface [m s-1]
  real :: Tu, Tl, Su, Sl ! The new temperatures [degC] and salinities [ppt] above and below an interface
  real :: resid_T, resid_S ! The largest fluxes that are left at the bottom [degC m s-1] and [ppt m s-1]
  real :: acc_sum    ! A depth sum of an acceleration [L T-2 ~> m s-2]
  character(len=200), allocatable :: lines(:) ! The lines of the file of checksums
  integer :: i, j, k, is, ie, js, je, nz, n, unit, ios

  call begin(fx, c, "dia_lay_more_flux", lay_params([character(len=60) :: 'KD = 1.0e-2', 'KD_MIN = 1.0e-2']), &
             ALE=.false.)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  call check(error, (c%CS%id_Tdif > 0) .and. (c%CS%id_Tadv > 0) .and. (c%CS%id_Sdif > 0) .and. &
             (c%CS%id_Sadv > 0) .and. (c%CS%id_hf_dudt_dia_2d > 0) .and. (c%CS%id_hf_dvdt_dia_2d > 0), .true., &
             more="every diagnostic is registered with DIAG_AS_CHKSUM")
  call check(error, associated(c%CDp%diapyc_vel) .and. associated(c%ADp%du_dt_dia) .and. &
             associated(c%ADp%dv_dt_dia) .and. associated(c%ADp%diag_hfrac_u) .and. &
             associated(c%ADp%diag_hfrac_v), .true., more="the arrays of the diagnostics are allocated")
  if (allocated(error)) then ; call finish(fx, c) ; return ; endif
  call lean_fluxes(fx, c)
  call set_state(fx, c, 0)
  call add_spice(fx, c)
  c%S(:,:,3) = c%S(:,:,3) + (0.1 / 0.8) * fx%US%ppt_to_S
  c%ADp%diag_hfrac_u(:,:,:) = 1.0 / real(nz)
  c%ADp%diag_hfrac_v(:,:,:) = 1.0 / real(nz)
  h0 = c%h ; T0 = c%T ; S0 = c%S
  ! Every diagnostic is written as a checksum, including the horizontal averages, which use the thicknesses.
  call diag_set_state_ptrs(c%h, c%tv, fx%diag)
  call step(fx, c)
  fx%diag%h => null() ; fx%diag%T => null() ; fx%diag%S => null() ; fx%diag%tv => null()
  fx%diag%eqn_of_state => null()
  ! The file is closed, as at the end of the diagnostics, so that it can be read.
  close(fx%diag%chksum_iounit) ; fx%diag%chksum_iounit = -3

  allocate(Tdif(is:ie,js:je,nz+1), Tadv(is:ie,js:je,nz+1), Sdif(is:ie,js:je,nz+1), Sadv(is:ie,js:je,nz+1), &
           source=0.0)
  resid_T = 0.0 ; resid_S = 0.0
  do j=js,je ; do i=is,ie
    FT = 0.0 ; FS = 0.0
    do k=1,nz
      FT = FT - ((c%h(i,j,k) * fx%GV%H_to_m) * (c%T(i,j,k) * fx%US%C_to_degC) - &
                 (h0(i,j,k) * fx%GV%H_to_m) * (T0(i,j,k) * fx%US%C_to_degC)) / dt_s
      FS = FS - ((c%h(i,j,k) * fx%GV%H_to_m) * (c%S(i,j,k) * fx%US%S_to_ppt) - &
                 (h0(i,j,k) * fx%GV%H_to_m) * (S0(i,j,k) * fx%US%S_to_ppt)) / dt_s
      if (k < nz) then
        w = c%CDp%diapyc_vel(i,j,k+1) * (fx%GV%H_to_m * fx%US%s_to_T)
        Tu = c%T(i,j,k) * fx%US%C_to_degC ; Tl = c%T(i,j,k+1) * fx%US%C_to_degC
        Su = c%S(i,j,k) * fx%US%S_to_ppt ; Sl = c%S(i,j,k+1) * fx%US%S_to_ppt
        Tadv(i,j,k+1) = w * (0.5 * (Tu + Tl)) ; Tdif(i,j,k+1) = FT - Tadv(i,j,k+1)
        Sadv(i,j,k+1) = w * (0.5 * (Su + Sl)) ; Sdif(i,j,k+1) = FS - Sadv(i,j,k+1)
      endif
    enddo
    resid_T = max(resid_T, abs(FT)) ; resid_S = max(resid_S, abs(FS))
  enddo ; enddo
  allocate(hf_u(is:ie,js:je), hf_v(is:ie,js:je))
  do j=js,je ; do I=is,ie
    acc_sum = 0.0
    do k=1,nz ; acc_sum = acc_sum + c%ADp%du_dt_dia(I,j,k) * c%ADp%diag_hfrac_u(I,j,k) ; enddo
    hf_u(I,j) = acc_sum * fx%US%L_T2_to_m_s2
  enddo ; enddo
  do J=js,je ; do i=is,ie
    acc_sum = 0.0
    do k=1,nz ; acc_sum = acc_sum + c%ADp%dv_dt_dia(i,J,k) * c%ADp%diag_hfrac_v(i,J,k) ; enddo
    hf_v(i,J) = acc_sum * fx%US%L_T2_to_m_s2
  enddo ; enddo
  call finish(fx, c)

  call check(error, maxval(abs(Tdif)) > 1.0e-7, .true., more="there is a diffusive temperature flux")
  call check(error, maxval(abs(Tadv)) > 1.0e-7, .true., more="there is an advective temperature flux")
  call check(error, maxval(abs(hf_u)) > 1.0e-12, .true., more="there is a diapycnal acceleration of u")
  call check_real(error, resid_T, 0.0, thr=1.0e-12 * maxval(abs(Tadv)), &
                  more="the temperature fluxes vanish at the bottom [degC m s-1]")
  call check_real(error, resid_S, 0.0, thr=1.0e-12 * maxval(abs(Sadv)), &
                  more="the salinity fluxes vanish at the bottom [ppt m s-1]")

  allocate(lines(4000)) ; n = 0
  open(newunit=unit, file="chksum_diag", status='old', action='read', iostat=ios)
  call check(error, ios, 0, more="the file of checksums can be opened")
  if (ios == 0) then
    do
      if (n == size(lines)) exit
      read(unit, '(a)', iostat=ios) lines(n+1)
      if (ios /= 0) exit
      n = n + 1
    enddo
    close(unit)
  endif
  call check_posted(error, lines(1:n), "ocean_model-Tflx_dia_diff ", reshape(Tdif, [size(Tdif)]), &
                    "the diffusive temperature flux [degC m s-1]")
  call check_posted(error, lines(1:n), "ocean_model-Tflx_dia_adv ", reshape(Tadv, [size(Tadv)]), &
                    "the advective temperature flux [degC m s-1]")
  call check_posted(error, lines(1:n), "ocean_model-Sflx_dia_diff ", reshape(Sdif, [size(Sdif)]), &
                    "the diffusive salinity flux [ppt m s-1]")
  call check_posted(error, lines(1:n), "ocean_model-Sflx_dia_adv ", reshape(Sadv, [size(Sadv)]), &
                    "the advective salinity flux [ppt m s-1]")
  call check_posted(error, lines(1:n), "ocean_model-hf_dudt_dia_2d ", reshape(hf_u, [size(hf_u)]), &
                    "the depth sum of the zonal diapycnal acceleration [m s-2]")
  call check_posted(error, lines(1:n), "ocean_model-hf_dvdt_dia_2d ", reshape(hf_v, [size(hf_v)]), &
                    "the depth sum of the meridional diapycnal acceleration [m s-2]")
end subroutine test_flux_diags

!> Check that a diagnostic was posted once in the lines of the file of checksums that DIAG_AS_CHKSUM writes, with
!! the mean, minimum and maximum of the expected values over the interior points, to within 1e-10 of the largest
!! expected magnitude
subroutine check_posted(error, lines, key, expected, what)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  character(len=*), intent(in) :: lines(:) !< The lines of the file
  character(len=*), intent(in) :: key      !< The module and name of the diagnostic, followed by a space
  real,             intent(in) :: expected(:) !< The expected values at the interior points [a]
  character(len=*), intent(in) :: what     !< A description of the diagnostic for the messages
  real :: stats(3) ! The mean, minimum and maximum of the post [a]
  real :: tol      ! The tolerance of the comparisons [a]
  integer :: m, ip, n_post, ios

  n_post = 0 ; stats(:) = 0.0
  do m=1,size(lines)
    if (index(lines(m), key) == 0) cycle
    ip = index(lines(m), "mean=")
    if (ip == 0) cycle
    n_post = n_post + 1
    read(lines(m)(ip+5:), *, iostat=ios) stats(1)
    ip = index(lines(m), "min=")
    if ((ios == 0) .and. (ip > 0)) read(lines(m)(ip+4:), *, iostat=ios) stats(2)
    ip = index(lines(m), "max=")
    if ((ios == 0) .and. (ip > 0)) read(lines(m)(ip+4:), *, iostat=ios) stats(3)
    call check(error, ios, 0, more="the statistics of "//what//" can be read")
  enddo
  call check(error, n_post, 1, more=what//" is posted once")
  if (n_post /= 1) return
  tol = 1.0e-10 * maxval(abs(expected))
  call check_real(error, stats(1), sum(expected) / real(size(expected)), thr=tol, more="the mean of "//what)
  call check_real(error, stats(2), minval(expected), thr=tol, more="the minimum of "//what)
  call check_real(error, stats(3), maxval(expected), thr=tol, more="the maximum of "//what)
end subroutine check_posted

!> Run a step of the bulk mixed layer, with a surface heat loss, and return the state of the interior column
subroutine run_bml(name, extra, res)
  character(len=*), intent(in)  :: name     !< The name of the test
  character(len=*), intent(in)  :: extra(:) !< The parameters of the run
  type(column_result), intent(out) :: res   !< The state after the step
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0, depth0 ! The initial heat [J m-2] and depth [m] of the column
  integer :: is, js

  call begin(fx, c, name, lay_params(([character(len=60) :: 'KD = 1.0e-4', 'KD_MIN = 1.0e-4', 'BULK_RI_ML = 0.05', &
             extra])), ALE=.false., nkml=1, nkbl=2)
  call set_state(fx, c, 3)
  is = fx%G%isc ; js = fx%G%jsc
  c%fluxes%ustar(:,:) = 0.01 * (fx%US%m_to_Z * fx%US%T_to_s)
  c%fluxes%lw(:,:) = -80.0 * fx%US%W_m2_to_QRZ_T
  heat0 = col_heat(fx, c, is, js) ; depth0 = col_depth(fx, c, is, js)
  call step(fx, c)
  res%T = c%T(is,js,:) * fx%US%C_to_degC ; res%S = c%S(is,js,:) * fx%US%S_to_ppt
  res%h = c%h(is,js,:) * fx%GV%H_to_m ; res%u = c%u(is,js,:) * fx%US%L_T_to_m_s
  res%v = c%v(is,js,:) * fx%US%L_T_to_m_s
  res%heat = col_heat(fx, c, is, js) - heat0 ; res%depth = col_depth(fx, c, is, js) - depth0
  call finish(fx, c)
end subroutine run_bml

!> Run a step of layered diffusion without a bulk mixed layer, with the large diffusivity of test_diags, no
!! surface fluxes and a spice anomaly in layer 3, which is also made 0.1 kg m-3 denser than its target density, and
!! return the state of the interior column.  With every layer at its target density, each interior layer would
!! entrain as much from above as from below, because the target densities are evenly spaced.
subroutine run_diff(name, extra, res)
  character(len=*), intent(in)  :: name     !< The name of the test
  character(len=*), intent(in)  :: extra(:) !< The parameters of the run
  type(column_result), intent(out) :: res   !< The state after the step
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0, salt0, depth0 ! The initial heat [J m-2], salt [ppt m] and depth [m] of the column
  integer :: is, js

  call begin(fx, c, name, lay_params(([character(len=60) :: 'KD = 1.0e-2', 'KD_MIN = 1.0e-2', extra])), &
             ALE=.false.)
  call lean_fluxes(fx, c)
  call set_state(fx, c, 0)
  call add_spice(fx, c)
  c%S(:,:,3) = c%S(:,:,3) + (0.1 / 0.8) * fx%US%ppt_to_S
  is = fx%G%isc ; js = fx%G%jsc
  heat0 = col_heat(fx, c, is, js) ; salt0 = col_salt(fx, c, is, js) ; depth0 = col_depth(fx, c, is, js)
  call step(fx, c)
  res%T = c%T(is,js,:) * fx%US%C_to_degC ; res%S = c%S(is,js,:) * fx%US%S_to_ppt
  res%h = c%h(is,js,:) * fx%GV%H_to_m ; res%u = c%u(is,js,:) * fx%US%L_T_to_m_s
  res%v = c%v(is,js,:) * fx%US%L_T_to_m_s
  res%heat = (col_heat(fx, c, is, js) - heat0) / abs(heat0)
  res%salt = (col_salt(fx, c, is, js) - salt0) / abs(salt0)
  res%depth = col_depth(fx, c, is, js) - depth0
  call finish(fx, c)
end subroutine run_diff

!> The debugging output of the layered driver with a bulk mixed layer does not change the result, and every run
!! changes the heat of the column by the surface flux
subroutine test_debug_bml(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(column_result) :: ref, dbg, cons

  call run_bml("dia_lay_more_bml", [character(len=60) :: 'DEBUG = False'], ref)
  call run_bml("dia_lay_more_bml_dbg", [character(len=60) :: 'DEBUG = True'], dbg)
  call run_bml("dia_lay_more_bml_cons", [character(len=60) :: 'DEBUG = True', 'DEBUG_CONSERVATION = True', &
               'ML_MIX_FIRST = 0.5'], cons)
  call check_real_array(error, dbg%T, ref%T, thr=0.0, more="debugging does not change the temperature")
  call check_real_array(error, dbg%S, ref%S, thr=0.0, more="debugging does not change the salinity")
  call check_real_array(error, dbg%h, ref%h, thr=0.0, more="debugging does not change the thicknesses")
  call check_real_array(error, dbg%u, ref%u, thr=0.0, more="debugging does not change the velocity")
  call check_real(error, ref%heat, -80.0 * dt_s, thr=1.0e-6 * 80.0 * dt_s, &
                  more="the heat of the column changes by the surface flux times the time step [J m-2]")
  call check_real(error, cons%heat, -80.0 * dt_s, thr=1.0e-6 * 80.0 * dt_s, &
                  more="the heat changes by the flux with the mixed layer applied in two steps [J m-2]")
  call check_real(error, cons%depth, 0.0, thr=1.0e-10 * 5.0 * layer_m, more="depth is conserved [m]")
end subroutine test_debug_bml

!> Run a step of KPP, with a wind, and return the state of the column
subroutine run_kpp(name, extra, lamult, res, dT4, la_fac, waves)
  character(len=*), intent(in)  :: name     !< The name of the test
  character(len=*), intent(in)  :: extra(:) !< The parameters of the run
  logical,          intent(in)  :: lamult   !< If true, the forcing has a Langmuir enhancement factor
  type(column_result), intent(out) :: res   !< The state after the step
  real,    optional, intent(in) :: dT4      !< A warming of layer 4, which makes it lighter than layer 3 if it is
                                            !! more than 2.5 degC [degC]
  real,    optional, intent(in) :: la_fac   !< The Langmuir enhancement factor if lamult is true, 1 by default
                                            !! [nondim]
  logical, optional, intent(in) :: waves    !< If true, set up the surface waves from the parameters of the run
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0, salt0, depth0 ! The initial heat [J m-2], salt [ppt m] and depth [m] of the column
  integer :: is, js

  call begin(fx, c, name, lay_params(([character(len=60) :: 'USE_KPP = True', 'KD = 1.0e-5', 'KD_MIN = 1.0e-5', &
             extra])), ALE=.false., lamult=lamult)
  call lean_fluxes(fx, c, lamult=lamult)
  if (present(la_fac)) then ; if (lamult) c%fluxes%lamult(:,:) = la_fac ; endif
  call set_state(fx, c, 0)
  if (present(dT4)) c%T(:,:,4) = c%T(:,:,4) + dT4 * fx%US%degC_to_C
  if (present(waves)) then ; if (waves) then
    allocate(c%Waves)
    call MOM_wave_interface_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, c%Waves, fx%diag)
    call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), c%Waves)
  endif ; endif
  is = fx%G%isc ; js = fx%G%jsc
  c%fluxes%ustar(:,:) = 0.01 * (fx%US%m_to_Z * fx%US%T_to_s)
  c%fluxes%ustar_gustless(:,:) = c%fluxes%ustar(:,:)
  c%fluxes%tau_mag(:,:) = 1037.0 * 0.01**2 * (fx%US%kg_m3_to_R * fx%US%m_to_Z**2 * fx%US%T_to_s**2)
  heat0 = col_heat(fx, c, is, js) ; salt0 = col_salt(fx, c, is, js) ; depth0 = col_depth(fx, c, is, js)
  call step(fx, c)
  res%T = c%T(is,js,:) * fx%US%C_to_degC ; res%S = c%S(is,js,:) * fx%US%S_to_ppt
  res%h = c%h(is,js,:) * fx%GV%H_to_m ; res%u = c%u(is,js,:) * fx%US%L_T_to_m_s
  res%v = c%v(is,js,:) * fx%US%L_T_to_m_s
  res%heat = (col_heat(fx, c, is, js) - heat0) / abs(heat0)
  res%salt = (col_salt(fx, c, is, js) - salt0) / abs(salt0)
  res%depth = col_depth(fx, c, is, js) - depth0
  res%BLD = c%BLD(is,js) * fx%US%Z_to_m
  res%Kv = c%visc%Kv_shear(is,js,:) * fx%GV%HZ_T_to_m2_s
  if (associated(c%Waves)) call Waves_end(c%Waves)
  call finish(fx, c)
end subroutine run_kpp

!> The debugging output does not change the result of KPP, which conserves the heat and depth.  The diffusivity of
!! KPP does not reach the state in layered mode until #224 is fixed (see test_lamult_vr12), so the conservation
!! checks only cover the background diffusion and the non-local transport for now.
!!
!! KPP with double diffusion cannot be tested in layered mode (#103): layered_diabatic starts the clock
!! id_clock_differential_diff (MOM_diabatic_driver.F90:2160) whenever double diffusion is on, but the clock is only
!! initialized when double diffusion is on and USE_CVMIX_DDIFF is false (line 3845), which is not allowed with KPP
!! (line 3825), so FMS stops with an invalid clock id.  Once #103 is fixed, these runs could add double diffusion.
subroutine test_debug_kpp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(column_result) :: ref, dbg

  call run_kpp("dia_lay_more_kpp_ref", [character(len=60) :: 'DEBUG = False'], .false., ref)
  call run_kpp("dia_lay_more_kpp_dbg", [character(len=60) :: 'DEBUG = True', 'DEBUG_CONSERVATION = True'], &
               .false., dbg)
  call check_real_array(error, dbg%T, ref%T, thr=0.0, more="debugging does not change the temperature")
  call check_real_array(error, dbg%S, ref%S, thr=0.0, more="debugging does not change the salinity")
  call check_real_array(error, dbg%h, ref%h, thr=0.0, more="debugging does not change the thicknesses")
  call check_real_array(error, dbg%u, ref%u, thr=0.0, more="debugging does not change the zonal velocity")
  call check_real_array(error, dbg%v, ref%v, thr=0.0, more="debugging does not change the meridional velocity")
  call check_real(error, ref%heat, 0.0, thr=1.0e-10, more="layered KPP conserves heat (relative)")
  call check_real(error, ref%depth, 0.0, thr=1.0e-10, more="layered KPP conserves depth [m]")
end subroutine test_debug_kpp

!> Passing a Langmuir factor to KPP without Langmuir enhancement changes nothing.  If the forcing has a Langmuir
!! factor, the driver passes it to KPP (MOM_diabatic_driver.F90:2079-2085), but KPP only reads it with USE_KPP_LT_K
!! or USE_KPP_LT_VT2 and the VR12 method, which are off here, so the two branches of the driver agree and the value
!! of the factor, 2 here, does not matter.  The viscosity that KPP sets is compared too, because in layered mode the
!! diffusivity of KPP does not reach the state (#224, see test_lamult_vr12).  test_lamult_vr12 tests the factor
!! with the enhancement on.
subroutine test_lamult_unused(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(column_result) :: ref, lam

  call run_kpp("dia_lay_more_kpp_nolam", [character(len=60) :: 'DEBUG = False'], .false., ref)
  call run_kpp("dia_lay_more_kpp_lam", [character(len=60) :: 'DEBUG = False'], .true., lam, la_fac=2.0)
  call check_real_array(error, lam%T, ref%T, thr=1.0e-10, more="an unused Langmuir factor gives the same temperature")
  call check_real_array(error, lam%S, ref%S, thr=1.0e-10, more="an unused Langmuir factor gives the same salinity")
  call check_real_array(error, lam%h, ref%h, thr=1.0e-10, more="an unused Langmuir factor gives the same thicknesses")
  call check_real_array(error, lam%Kv, ref%Kv, thr=0.0, &
                        more="an unused Langmuir factor gives the same KPP viscosity [m2 s-1]")
  call check(error, maxval(ref%Kv) > 0.0, .true., more="KPP sets a viscosity")
  call check(error, maxval(abs(ref%h - layer_m)) > 1.0e-6, .true., more="the step entrained water")
end subroutine test_lamult_unused

!> With the VR12 Langmuir enhancement of the KPP mixing (USE_KPP_LT_K and KPP_LT_K_METHOD = "VR12"), KPP uses the
!! Langmuir factor of the forcing as its enhancement (MOM_CVMix_KPP.F90:863-865), which multiplies the turbulent
!! velocity scales of CVMix, so a factor of 2 doubles the viscosity and diffusivity of KPP in the boundary layer, here
!! at the base of the top layer.  The boundary layer depth does not depend on the factor.  KPP finds a Langmuir
!! number from the surface waves whether or not it uses the factor, so the run sets up a single band of Stokes drift.
!!
!! The larger diffusivity should entrain more water across the base of the top layer, but in layered mode without a
!! bulk mixed layer the diffusivities that KPP and CVMix convection set at the interfaces (Kd_int) are not used:
!! Entrainment_diffusive only reads Kd_int for the bulk mixed layer (set_Ent_bl), and otherwise uses the layer
!! diffusivities (Kd_lay) of set_diffusivity, which KPP does not change.  That check fails until this is fixed
!! (#224).
subroutine test_lamult_vr12(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(column_result) :: one, two ! The runs with factors of 1 and 2
  character(len=60), parameter :: vr12(11) = [ character(len=60) :: &
      'USE_WAVES = True', 'WAVE_METHOD = "SURFACE_BANDS"', 'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 1', &
      'SURFBAND_WAVENUMBERS = 0.2', 'SURFBAND_STOKES_X = 0.1', 'SURFBAND_STOKES_Y = 0.0', &
      'KPP%', 'USE_KPP_LT_K = True', 'KPP_LT_K_METHOD = "VR12"', '%KPP' ] ! The parameters of the runs

  call run_kpp("dia_lay_more_vr12_1", vr12, .true., one, la_fac=1.0, waves=.true.)
  call run_kpp("dia_lay_more_vr12_2", vr12, .true., two, la_fac=2.0, waves=.true.)
  call check_real(error, two%BLD, one%BLD, thr=1.0e-10 * one%BLD, &
                  more="the boundary layer depth does not depend on the factor [m]")
  call check(error, one%Kv(2) > 0.0, .true., more="KPP sets a viscosity at the base of the top layer")
  call check_real(error, two%Kv(2), 2.0 * one%Kv(2), thr=1.0e-12 * one%Kv(2), &
                  more="a factor of 2 doubles the KPP viscosity at the base of the top layer [m2 s-1]")
  call check(error, abs(two%h(1) - layer_m) > abs(one%h(1) - layer_m), .true., &
             more="a factor of 2 entrains more water across the base of the top layer (#224)")
  call check_real(error, two%heat, 0.0, thr=1.0e-10, more="the enhanced KPP conserves heat (relative)")
  call check_real(error, two%salt, 0.0, thr=1.0e-10, more="the enhanced KPP conserves salt (relative)")
  call check_real(error, two%depth, 0.0, thr=1.0e-10, more="the enhanced KPP conserves depth [m]")
end subroutine test_lamult_vr12

!> The tracer tridiagonal solver and the solver of the layered driver agree for the temperature and the salinity,
!! with a bulk mixed layer and without one.  Without a bulk mixed layer the setup is that of test_diags, with a
!! spice anomaly in layer 3 so that the temperature and salinity change, and with layer 3 off its target density
!! so that the entrainments from above and below differ.  Both
!! solvers do the same arithmetic when nothing is entrained through the surface, so a run that ignored
!! TRACER_TRIDIAG would agree too; these runs check that the tracer solver gives the answer of the other one in the
!! two branches of the driver that can call it.
subroutine test_tracer_tridiag(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(column_result) :: std, trd

  call run_bml("dia_lay_more_nomatch", [character(len=60) :: 'MASSLESS_MATCH_TARGETS = False', &
               'TRACER_TRIDIAG = False'], std)
  call run_bml("dia_lay_more_trd", [character(len=60) :: 'MASSLESS_MATCH_TARGETS = False', &
               'TRACER_TRIDIAG = True'], trd)
  call check_real_array(error, trd%T, std%T, thr=1.0e-10, more="the tracer solver gives the same temperature")
  call check_real_array(error, trd%S, std%S, thr=1.0e-10, more="the tracer solver gives the same salinity")
  call check_real_array(error, trd%h, std%h, thr=0.0, more="the thicknesses do not depend on the tracer solver")
  call check_real(error, trd%heat, -80.0 * dt_s, thr=1.0e-6 * 80.0 * dt_s, &
                  more="the heat of the column changes by the surface flux times the time step [J m-2]")

  call run_diff("dia_lay_more_diff", [character(len=60) :: 'TRACER_TRIDIAG = False'], std)
  call run_diff("dia_lay_more_diff_trd", [character(len=60) :: 'TRACER_TRIDIAG = True'], trd)
  call check_real_array(error, trd%T, std%T, thr=1.0e-10, &
                        more="without a mixed layer the tracer solver gives the same temperature")
  call check_real_array(error, trd%S, std%S, thr=1.0e-10, &
                        more="without a mixed layer the tracer solver gives the same salinity")
  call check_real_array(error, trd%h, std%h, thr=0.0, &
                        more="without a mixed layer the thicknesses do not depend on the tracer solver")
  call check(error, abs(trd%T(3) - (T_lay + 1.9)) > 1.0e-3, .true., more="the tracer solver mixed the temperature")
  call check_real(error, trd%heat, 0.0, thr=1.0e-10, more="the tracer solver conserves heat (relative)")
  call check_real(error, trd%salt, 0.0, thr=1.0e-10, more="the tracer solver conserves salt (relative)")
end subroutine test_tracer_tridiag

!> CVMix convection with KPP in layered mode only adds diffusivity and viscosity at statically unstable interfaces
!! below the boundary layer.  In the stable column of the other tests it changes nothing.  With layer 4 warmed by
!! 5 degC, which makes it 0.5 kg m-3 lighter than layer 3, it adds the convective viscosity (KV_CONV, 1 m2 s-1 by
!! default) at the interface between them, and it should mix the two layers, which would bring their temperatures
!! closer, conserving the heat, salt and depth of the column.  The mixing check fails because in layered mode
!! without a bulk mixed layer the convective diffusivity, which is added to Kd_int, is not used (#224, see
!! test_lamult_vr12).
subroutine test_cvmix_conv(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(column_result) :: ref, cv ! The runs without and with convection of the stable column
  type(column_result) :: ref_u, cv_u ! The runs without and with convection of the unstable column
  real :: dKv(6) ! The viscosity that convection adds at the interfaces of the unstable column [m2 s-1]

  call run_kpp("dia_lay_more_nocv", [character(len=60) :: 'USE_CVMix_CONVECTION = False'], .false., ref)
  call run_kpp("dia_lay_more_cv", [character(len=60) :: 'USE_CVMix_CONVECTION = True'], .false., cv)
  call check_real_array(error, cv%T, ref%T, thr=0.0, more="convection does not change a stable temperature")
  call check_real_array(error, cv%S, ref%S, thr=0.0, more="convection does not change a stable salinity")
  call check_real_array(error, cv%h, ref%h, thr=0.0, more="convection does not change stable thicknesses")
  call check_real_array(error, cv%Kv(2:5), ref%Kv(2:5), thr=0.0, &
                        more="convection adds no viscosity inside a stable column [m2 s-1]")

  call run_kpp("dia_lay_more_nocv_unst", [character(len=60) :: 'USE_CVMix_CONVECTION = False'], .false., ref_u, &
               dT4=5.0)
  call run_kpp("dia_lay_more_cv_unst", [character(len=60) :: 'USE_CVMix_CONVECTION = True'], .false., cv_u, &
               dT4=5.0)
  call check(error, ref_u%BLD < 3.0 * layer_m, .true., &
             more="the unstable interface, at 60 m, is below the boundary layer")
  dKv(:) = cv_u%Kv(:) - ref_u%Kv(:)
  call check_real(error, dKv(4), 1.0, thr=1.0e-12, &
                  more="convection adds its viscosity at the unstable interface [m2 s-1]")
  call check_real_array(error, [dKv(2), dKv(3), dKv(5)], [0.0, 0.0, 0.0], thr=0.0, &
                        more="convection adds no viscosity at the stable interior interfaces [m2 s-1]")
  call check(error, abs(cv_u%T(4) - cv_u%T(3)) < abs(ref_u%T(4) - ref_u%T(3)), .true., &
             more="convection brings the temperatures of the unstable layers closer (#224)")
  call check_real(error, cv_u%heat, 0.0, thr=1.0e-10, more="convection conserves heat (relative)")
  call check_real(error, cv_u%salt, 0.0, thr=1.0e-10, more="convection conserves salt (relative)")
  call check_real(error, cv_u%depth, 0.0, thr=1.0e-10, more="convection conserves depth [m]")
end subroutine test_cvmix_conv

end module MOM_diabatic_layered_more_tests
