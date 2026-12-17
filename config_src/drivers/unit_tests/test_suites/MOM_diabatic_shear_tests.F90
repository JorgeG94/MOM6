! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diabatic driver with the shear-driven mixing schemes (kappa shear and the CVMix shear schemes), in
!! the ALE driver, the legacy ALE driver and the layered driver, and of the options of KPP with double diffusion.
!!
!! The expected values are the conservation of the heat, salt and depth of the column to roundoff (with the
!! geothermal heating that is added), the viscosities and diffusivities of the CVMix schemes from their closed forms
!! with the gradient Richardson number or density ratio of the initial state, the temperature and salinity after an
!! implicit diffusion step with those diffusivities, that mixing by shear reduces the temperature differences between
!! the layers of a column with a sheared flow and a stable stratification, that a flow without shear is mixed exactly
!! as much as by the background, and agreement between runs that should give the same result.
module MOM_diabatic_shear_tests

use MOM_diabatic_driver_tests, only : dia_case, begin, finish, step, col_heat, col_salt, col_depth
use MOM_diabatic_driver_tests, only : dt_s, implicit_diffusion
use MOM_diabatic_layered_more_tests, only : set_state, lean_fluxes, lay_params
use MOM_EOS, only : calculate_density, calculate_density_derivs
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real, check_real_array
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

!> The tolerance for the conservation of heat and salt, relative to the initial heat or salt of the column, which is
!! about 100 times the roundoff of 1 to 2e-16 that the runs of this suite give [nondim]
real, parameter :: cons_rtol = 1.0e-14

!> The state of a column before and after a step of a scenario, in MKS units
type :: shear_result
  real :: T(5) = 0.0     !< Temperature after the step [degC]
  real :: S(5) = 0.0     !< Salinity after the step [ppt]
  real :: h(5) = 0.0     !< Layer thicknesses after the step [m]
  real :: T0(5) = 0.0    !< Temperature before the step [degC]
  real :: S0(5) = 0.0    !< Salinity before the step [ppt]
  real :: heat0 = 0.0    !< The heat of the column before the step, relative to 0 degC [J m-2]
  real :: heat = 0.0     !< The change of the heat of the column [J m-2]
  real :: salt = 0.0     !< The relative change of the salt of the column [nondim]
  real :: depth = 0.0    !< The change of the depth of the column [m]
  real :: Kv(6) = 0.0    !< The shear viscosity at the interfaces after the step [m2 s-1]
  real :: Kd(6) = 0.0    !< The shear diffusivity at the interfaces after the step [m2 s-1]
  real :: Kv_max = 0.0   !< The largest shear viscosity at the interior interfaces [m2 s-1]
  real :: Ri(6) = 0.0    !< The gradient Richardson number of the initial state at the interfaces, found as
                         !! MOM_CVMix_shear finds it, which is 0 at the surface and that of the interface above
                         !! at the bottom [nondim]
  real :: R_rho(6) = 0.0 !< The density ratio alpha dT / beta dS of the initial state at the interfaces, or 0
                         !! where beta dS is 0 [nondim]
end type shear_result

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("kappa shear mixes a sheared column in the ALE driver", test_kappa_shear_ale), &
    new_unittest("kappa shear in the legacy ALE driver agrees with the ALE driver", test_kappa_shear_legacy), &
    new_unittest("kappa shear in layered mode conserves heat and mixes a sheared column", test_kappa_shear_layered), &
    new_unittest("CVMix shear mixes a sheared column in all drivers", test_cvmix_shear), &
    new_unittest("KPP with CVMix double diffusion in the ALE driver mixes salt more than heat", test_kpp_ddiff) ]
end subroutine collect_tests

!> Run one step of the diabatic driver with a sheared flow, with the parameters of the test, and return the column.
!! The flow is a linear shear unless the flag is set.
subroutine run_shear(name, extra, mode, res, no_shear, fingers)
  character(len=*), intent(in)  :: name     !< The name of the test
  character(len=*), intent(in)  :: extra(:) !< The parameters of the run
  character(len=*), intent(in)  :: mode     !< "ale", "legacy", "layered" or "layered_ml" (with a mixed layer)
  type(shear_result), intent(out) :: res    !< The state before and after the step
  logical,       optional, intent(in) :: no_shear !< If true, the velocity is zero
  logical,       optional, intent(in) :: fingers !< If true, the salinity decreases with depth, in 0.4 ppt
                                                 !! steps, so that the column is unstable to salt fingers
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: salt0, depth0 ! The initial salt [ppt m] and depth [m] of the column
  integer :: is, js, k

  select case (mode)
    case ("ale")
      call begin(fx, c, name, extra)
    case ("legacy")
      call begin(fx, c, name, ([character(len=60) :: 'USE_LEGACY_DIABATIC_DRIVER = True', extra]))
    case ("layered")
      call begin(fx, c, name, lay_params(([character(len=60) :: 'KD = 1.0e-5', 'KD_MIN = 1.0e-5', extra])), ALE=.false.)
    case default
      call begin(fx, c, name, lay_params(([character(len=60) :: 'KD = 1.0e-5', 'KD_MIN = 1.0e-5', &
                 'BULK_RI_ML = 0.05', 'ML_MIX_FIRST = 0.5', extra])), ALE=.false., nkml=1, nkbl=2)
  end select
  is = fx%G%isc ; js = fx%G%jsc
  if (mode(1:3) == "lay") then
    call lean_fluxes(fx, c)
    if (mode == "layered") then ; call set_state(fx, c, 0) ; else ; call set_state(fx, c, 3) ; endif
    c%fluxes%ustar(:,:) = 0.01 * (fx%US%m_to_Z * fx%US%T_to_s)
    c%u(:,:,:) = 5.0 * c%u(:,:,:) ; c%v(:,:,:) = 5.0 * c%v(:,:,:)
  else
    do k=1,5
      c%u(:,:,k) = 2.0 * real(k-1) * fx%US%m_s_to_L_T
      c%v(:,:,k) = 0.0
    enddo
  endif
  if (present(no_shear)) then ; if (no_shear) then ; c%u(:,:,:) = 0.0 ; c%v(:,:,:) = 0.0 ; endif ; endif
  if (present(fingers)) then ; if (fingers) then
    do k=1,5 ; c%S(:,:,k) = (35.0 - 0.4 * real(k-1)) * fx%US%ppt_to_S ; enddo
  endif ; endif
  allocate(c%visc%TKE_turb(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke+1), source=0.0)
  call initial_column(fx, c, is, js, res)
  salt0 = col_salt(fx, c, is, js) ; depth0 = col_depth(fx, c, is, js)
  call step(fx, c)
  res%T = c%T(is,js,:) * fx%US%C_to_degC ; res%S = c%S(is,js,:) * fx%US%S_to_ppt
  res%h = c%h(is,js,:) * fx%GV%H_to_m
  res%heat = col_heat(fx, c, is, js) - res%heat0 ; res%depth = col_depth(fx, c, is, js) - depth0
  res%salt = (col_salt(fx, c, is, js) - salt0) / salt0
  res%Kv(:) = c%visc%Kv_shear(is,js,:) * fx%GV%HZ_T_to_m2_s
  res%Kd(:) = c%visc%Kd_shear(is,js,:) * fx%GV%HZ_T_to_m2_s
  res%Kv_max = maxval(c%visc%Kv_shear(is,js,2:fx%GV%ke)) * fx%GV%HZ_T_to_m2_s
  deallocate(c%visc%TKE_turb)
  call finish(fx, c)
end subroutine run_shear

!> Store the initial temperature, salinity and heat of a column, and the gradient Richardson number and the density
!! ratio at its interfaces, which are found with the equation of state of the test as MOM_CVMix_shear and
!! MOM_CVMix_ddiff find them.  The velocities at the tracer point are averages that conserve kinetic energy, as in
!! find_uv_at_h, so that the meridional velocity in a column next to the southern wall is reduced by sqrt(1/2).
subroutine initial_column(fx, c, i, j, res)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(dia_case),          intent(in)    :: c   !< The state and structures of the test
  integer,                 intent(in)    :: i   !< The i-index of the column
  integer,                 intent(in)    :: j   !< The j-index of the column
  type(shear_result),      intent(inout) :: res !< The results, of which the initial state is set
  real :: p_int     ! The pressure at an interface [R L2 T-2 ~> Pa]
  real :: rho_above ! The density of the layer above an interface at the pressure of the interface [R ~> kg m-3]
  real :: rho_below ! The density of the layer below an interface at the pressure of the interface [R ~> kg m-3]
  real :: drho_dT   ! The derivative of density with temperature at an interface [R C-1 ~> kg m-3 degC-1]
  real :: drho_dS   ! The derivative of density with salinity at an interface [R S-1 ~> kg m-3 ppt-1]
  real :: T_int     ! The temperature at an interface [C ~> degC]
  real :: S_int     ! The salinity at an interface [S ~> ppt]
  real :: alpha_dT  ! The density difference due to temperature across an interface [R ~> kg m-3]
  real :: beta_dS   ! The density difference due to salinity across an interface [R ~> kg m-3]
  real :: g_Rho0    ! The gravitational acceleration divided by the Boussinesq density [m4 s-2 kg-1]
  real :: dz_int    ! The distance between the centers of the layers around an interface [m]
  real :: N2        ! The buoyancy frequency squared at an interface [s-2]
  real :: S2        ! The shear squared at an interface [s-2]
  real :: du, dv    ! The differences of the velocities at the tracer point across an interface [m s-1]
  real :: a_w, a_e, a_s, a_n ! The weights of the velocities on the faces of the cell [nondim]
  integer :: k, nz

  nz = fx%GV%ke
  res%T0(:) = c%T(i,j,:) * fx%US%C_to_degC ; res%S0(:) = c%S(i,j,:) * fx%US%S_to_ppt
  res%heat0 = col_heat(fx, c, i, j)
  a_w = fx%G%areaCu(I-1,j) * sqrt((0.5 * fx%G%IareaT(i,j)) / (fx%G%areaCu(I-1,j) + fx%G%areaCu(I,j)))
  a_e = fx%G%areaCu(I,j) * sqrt((0.5 * fx%G%IareaT(i,j)) / (fx%G%areaCu(I-1,j) + fx%G%areaCu(I,j)))
  a_s = fx%G%areaCv(i,J-1) * sqrt((0.5 * fx%G%IareaT(i,j)) / (fx%G%areaCv(i,J-1) + fx%G%areaCv(i,J)))
  a_n = fx%G%areaCv(i,J) * sqrt((0.5 * fx%G%IareaT(i,j)) / (fx%G%areaCv(i,J-1) + fx%G%areaCv(i,J)))
  g_Rho0 = (fx%GV%g_Earth * (fx%US%L_T_to_m_s**2 * fx%US%m_to_Z)) / (fx%GV%Rho0 * fx%US%R_to_kg_m3)
  res%Ri(:) = 0.0 ; res%R_rho(:) = 0.0
  p_int = 0.0
  do k=2,nz
    p_int = p_int + (fx%GV%g_Earth * fx%GV%H_to_RZ) * c%h(i,j,k-1)
    call calculate_density(c%T(i,j,k-1), c%S(i,j,k-1), p_int, rho_above, c%EOS)
    call calculate_density(c%T(i,j,k), c%S(i,j,k), p_int, rho_below, c%EOS)
    dz_int = 0.5 * ((c%h(i,j,k-1) + c%h(i,j,k)) * fx%GV%H_to_m)
    N2 = (g_Rho0 * ((rho_below - rho_above) * fx%US%R_to_kg_m3)) / dz_int
    du = (((a_e * c%u(I,j,k)) + (a_w * c%u(I-1,j,k))) - ((a_e * c%u(I,j,k-1)) + (a_w * c%u(I-1,j,k-1)))) * &
         fx%US%L_T_to_m_s
    dv = (((a_n * c%v(i,J,k)) + (a_s * c%v(i,J-1,k))) - ((a_n * c%v(i,J,k-1)) + (a_s * c%v(i,J-1,k-1)))) * &
         fx%US%L_T_to_m_s
    S2 = ((du**2) + (dv**2)) / (dz_int**2)
    res%Ri(k) = max(N2, 0.0) / max(S2, 1.0e-10)
    T_int = ((c%T(i,j,k-1) * c%h(i,j,k-1)) + (c%T(i,j,k) * c%h(i,j,k))) / (c%h(i,j,k-1) + c%h(i,j,k))
    S_int = ((c%S(i,j,k-1) * c%h(i,j,k-1)) + (c%S(i,j,k) * c%h(i,j,k))) / (c%h(i,j,k-1) + c%h(i,j,k))
    call calculate_density_derivs(T_int, S_int, p_int, drho_dT, drho_dS, c%EOS)
    alpha_dT = -drho_dT * (c%T(i,j,k-1) - c%T(i,j,k)) ; beta_dS = drho_dS * (c%S(i,j,k-1) - c%S(i,j,k))
    if (abs(beta_dS) > 0.0) res%R_rho(k) = alpha_dT / beta_dS
  enddo
  res%Ri(nz+1) = res%Ri(nz)
end subroutine initial_column

!> The viscosity of the Pacanowski and Philander (1981) shear mixing with the constants of CVMix, which MOM6 does
!! not change (JorgeG94/MOM6#184): nu0 / (1 + alpha Ri)**n, with nu0 = 0.01 m2 s-1, alpha = 5 and n = 2 [m2 s-1]
elemental real function pp81_visc(Ri)
  real, intent(in) :: Ri !< The gradient Richardson number [nondim]

  pp81_visc = 0.01 / ((1.0 + 5.0 * max(Ri, 0.0))**2)
end function pp81_visc

!> The diffusivity of the Pacanowski and Philander (1981) shear mixing with the constants of CVMix, which is the
!! viscosity divided by (1 + alpha Ri) [m2 s-1]
elemental real function pp81_diff(Ri)
  real, intent(in) :: Ri !< The gradient Richardson number [nondim]

  pp81_diff = pp81_visc(Ri) / (1.0 + 5.0 * max(Ri, 0.0))
end function pp81_diff

!> The diffusivity of the Large et al. (1994) shear mixing with the default parameters of MOM6, NU_ZERO = 5e-3 m2 s-1,
!! RI_ZERO = 0.8 and KPP_EXP = 3: nu0 (1 - (Ri / Ri0)**2)**3 for Ri < Ri0 and 0 above it.  The viscosity is the same,
!! as PRANDTL_CVMIX_SHEAR is 1 [m2 s-1]
elemental real function lmd94_diff(Ri)
  real, intent(in) :: Ri !< The gradient Richardson number [nondim]

  lmd94_diff = 0.0
  if (Ri < 0.8) lmd94_diff = 5.0e-3 * ((1.0 - (max(Ri, 0.0) / 0.8)**2)**3)
end function lmd94_diff

!> The salt diffusivity of the CVMix salt fingering with the default parameters of MOM6, KAPPA_DDIFF_S = 1e-4 m2 s-1,
!! STRAT_PARAM_MAX = 2.55, DDIFF_EXP1 = 1 and DDIFF_EXP2 = 3: kappa (1 - (R_rho - 1) / (R_max - 1))**3 for
!! 1 <= R_rho < R_max and 0 otherwise.  The heat diffusivity is 0.7 times this [m2 s-1]
elemental real function finger_diff_S(R_rho)
  real, intent(in) :: R_rho !< The density ratio alpha dT / beta dS [nondim]

  finger_diff_S = 0.0
  if ((R_rho >= 1.0) .and. (R_rho < 2.55)) finger_diff_S = 1.0e-4 * ((1.0 - (R_rho - 1.0) / 1.55)**3)
end function finger_diff_S

!> The change of a tracer in the top layer, normalized by the initial difference across the interface below it
!! [nondim]
pure real function top_mixing(C0, C)
  real, intent(in) :: C0(:) !< The initial concentrations [conc]
  real, intent(in) :: C(:)  !< The concentrations after the step [conc]

  top_mixing = (C0(1) - C(1)) / (C0(1) - C0(2))
end function top_mixing

!> The parameters of kappa shear, with a short time scale so that the shear mixes the column in one step
function ks_params() result(p)
  character(len=60) :: p(3) !< The parameters
  p = [character(len=60) :: 'USE_JACKSON_PARAM = True', 'KD_KAPPA_SHEAR_0 = 1.0e-5', 'DEBUG_KAPPA_SHEAR = False']
end function ks_params

!> Kappa shear in the ALE driver mixes a sheared and stratified column, which conserves heat, salt and depth, gives
!! a shear viscosity and makes the temperature more uniform than without shear mixing.  In a column without shear,
!! kappa shear has no source of turbulence, so it gives no viscosity or diffusivity and the column is the same as
!! with the background mixing alone (no diffusivity, as KD = 0).  With geothermal heating, the heat gained is the
!! flux times the step.
subroutine test_kappa_shear_ale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(shear_result) :: ref, ks, calm, geo

  call run_shear("dsh_ref", [character(len=60) :: 'KV = 1.0e-4'], "ale", ref)
  call run_shear("dsh_ks", ks_params(), "ale", ks)
  call run_shear("dsh_ks_calm", ks_params(), "ale", calm, no_shear=.true.)
  call run_shear("dsh_ks_geo", ([character(len=60) :: ks_params(), 'DO_GEOTHERMAL = True', 'GEOTHERMAL_SCALE = 0.1']), &
                 "ale", geo)
  call check_real(error, ks%heat, 0.0, thr=cons_rtol * abs(ks%heat0), more="kappa shear conserves heat [J m-2]")
  call check_real(error, ks%salt, 0.0, thr=cons_rtol, more="kappa shear conserves salt (relative)")
  call check_real(error, ks%depth, 0.0, thr=1.0e-10, more="kappa shear conserves depth [m]")
  call check(error, ks%Kv_max > 1.0e-4, .true., more="kappa shear gives a viscosity larger than the background")
  call check(error, (ks%T(1) - ks%T(5)) < (ref%T(1) - ref%T(5)) - 1.0e-6, .true., &
             more="kappa shear mixes the temperature more than the background [degC]")
  call check_real_array(error, calm%Kv, [0.0, 0.0, 0.0, 0.0, 0.0, 0.0], thr=1.0e-15, &
                        more="kappa shear gives no viscosity without shear [m2 s-1]")
  call check_real_array(error, calm%Kd, [0.0, 0.0, 0.0, 0.0, 0.0, 0.0], thr=1.0e-15, &
                        more="kappa shear gives no diffusivity without shear [m2 s-1]")
  call check_real_array(error, calm%T, ref%T, thr=1.0e-12, &
                        more="kappa shear mixes the temperature as the background without shear [degC]")
  call check_real_array(error, calm%S, ref%S, thr=1.0e-12, &
                        more="kappa shear mixes the salinity as the background without shear [ppt]")
  call check_real(error, geo%heat, 0.1 * dt_s, thr=1.0e-6 * 0.1 * dt_s, &
                  more="with kappa shear the column gains the geothermal flux times the time step [J m-2]")
  call check_real(error, geo%depth, 0.0, thr=1.0e-10, more="kappa shear with geothermal heating conserves depth [m]")
end subroutine test_kappa_shear_ale

!> The legacy ALE driver with kappa shear gives the same column as the ALE driver
subroutine test_kappa_shear_legacy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(shear_result) :: std, leg, geo_std, geo_leg

  call run_shear("dsh_lks_std", ks_params(), "ale", std)
  call run_shear("dsh_lks_leg", ks_params(), "legacy", leg)
  call run_shear("dsh_lks_gstd", ([character(len=60) :: ks_params(), 'DO_GEOTHERMAL = True', &
                 'GEOTHERMAL_SCALE = 0.1']), "ale", geo_std)
  call run_shear("dsh_lks_gleg", ([character(len=60) :: ks_params(), 'DO_GEOTHERMAL = True', &
                 'GEOTHERMAL_SCALE = 0.1']), "legacy", geo_leg)
  call check_real(error, leg%heat, 0.0, thr=cons_rtol * abs(leg%heat0), &
                  more="legacy kappa shear conserves heat [J m-2]")
  call check_real(error, leg%salt, 0.0, thr=cons_rtol, more="legacy kappa shear conserves salt (relative)")
  call check_real_array(error, leg%T, std%T, thr=1.0e-6, more="legacy kappa shear gives the temperature [degC]")
  call check_real_array(error, leg%S, std%S, thr=1.0e-6, more="legacy kappa shear gives the salinity [ppt]")
  call check_real(error, leg%Kv_max, std%Kv_max, thr=1.0e-6 * std%Kv_max, &
                  more="legacy kappa shear gives the viscosity [m2 s-1]")
  call check_real(error, geo_leg%heat, 0.1 * dt_s, thr=1.0e-6 * 0.1 * dt_s, &
                  more="legacy kappa shear with geothermal heating gains the flux times the time step [J m-2]")
  call check_real_array(error, geo_leg%T, geo_std%T, thr=1.0e-6, &
                        more="legacy kappa shear with geothermal heating gives the temperature [degC]")
end subroutine test_kappa_shear_legacy

!> Kappa shear in layered mode, without and with a mixed layer that is mixed before the interior.  There are no
!! surface fluxes, so both the bulk mixed layer and the interior mixing only move heat and salt within the column.
subroutine test_kappa_shear_layered(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(shear_result) :: ref, ks, ksml, refml

  call run_shear("dsh_lay_ref", [character(len=60) :: 'KV = 1.0e-4'], "layered", ref)
  call run_shear("dsh_lay_ks", ks_params(), "layered", ks)
  call run_shear("dsh_lay_refml", [character(len=60) :: 'KV = 1.0e-4'], "layered_ml", refml)
  call run_shear("dsh_lay_ksml", ks_params(), "layered_ml", ksml)
  call check_real(error, ks%heat, 0.0, thr=cons_rtol * abs(ks%heat0), more="layered kappa shear conserves heat [J m-2]")
  call check_real(error, ks%depth, 0.0, thr=1.0e-10, more="layered kappa shear conserves depth [m]")
  call check_real(error, ks%salt, 0.0, thr=cons_rtol, more="layered kappa shear conserves salt (relative)")
  call check(error, ks%Kv_max > 1.0e-4, .true., more="layered kappa shear gives a viscosity above the background")
  call check(error, maxval(abs(ks%h - ref%h)) > 1.0e-6, .true., more="layered kappa shear entrains water [m]")
  call check_real(error, refml%heat, 0.0, thr=cons_rtol * abs(refml%heat0), &
                  more="the background with a mixed layer conserves heat [J m-2]")
  call check_real(error, refml%salt, 0.0, thr=cons_rtol, more="the background with a mixed layer conserves salt")
  call check_real(error, ksml%depth, 0.0, thr=1.0e-10, more="kappa shear with a mixed layer conserves depth [m]")
  call check_real(error, ksml%heat, 0.0, thr=cons_rtol * abs(ksml%heat0), &
                  more="kappa shear with a mixed layer conserves heat [J m-2]")
  call check_real(error, ksml%salt, 0.0, thr=cons_rtol, more="kappa shear with a mixed layer conserves salt")
  call check(error, ksml%Kv_max > 1.0e-4, .true., more="kappa shear with a mixed layer gives a viscosity")
  call check(error, maxval(abs(ksml%h - refml%h)) > 1.0e-6, .true., &
             more="kappa shear with a mixed layer entrains water [m]")
end subroutine test_kappa_shear_layered

!> The CVMix shear schemes (Pacanowski and Philander 1981, and Large et al. 1994) in the ALE drivers and the layered
!! driver give the viscosity and diffusivity of their closed forms with the gradient Richardson number of the column,
!! which is the same at every interior interface in the ALE runs, conserve heat and mix the column as the implicit
!! diffusion with those diffusivities does.  Without shear, PP81 gives a negligible viscosity, and the column is the
!! same as with the background mixing alone.
subroutine test_cvmix_shear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(shear_result) :: ref, pp, pp_calm, lmd, pp_leg, pp_lay, ref_lay, pp_geo
  real :: Ri_col   ! The gradient Richardson number of the ALE columns, from the parameters [nondim]

  call run_shear("dsh_cv_ref", [character(len=60) :: 'KV = 1.0e-4'], "ale", ref)
  call run_shear("dsh_cv_pp", [character(len=60) :: 'USE_PP81 = True'], "ale", pp)
  call run_shear("dsh_cv_calm", [character(len=60) :: 'USE_PP81 = True'], "ale", pp_calm, no_shear=.true.)
  call run_shear("dsh_cv_lmd", [character(len=60) :: 'USE_LMD94 = True'], "ale", lmd)
  call run_shear("dsh_cv_leg", [character(len=60) :: 'USE_PP81 = True'], "legacy", pp_leg)
  call run_shear("dsh_cv_lay", [character(len=60) :: 'USE_PP81 = True'], "layered", pp_lay)
  call run_shear("dsh_cv_lay_ref", [character(len=60) :: 'KV = 1.0e-4'], "layered", ref_lay)
  call run_shear("dsh_cv_geo", [character(len=60) :: 'USE_PP81 = True', 'DO_GEOTHERMAL = True', &
                 'GEOTHERMAL_SCALE = 0.1'], "ale", pp_geo)
  ! With G_EARTH = 9.8 m s-2, RHO_0 = 1035 kg m-3, 0.4 kg m-3 density steps and 2 m s-1 velocity steps 100 m apart,
  ! Ri = (9.8 * 0.4 / (1035 * 100)) / 0.02**2 = 0.0947 at every interior interface.
  Ri_col = ((9.8 * 0.4) / (1035.0 * 100.0)) / (0.02**2)
  call check_real_array(error, pp%Ri(2:5), [Ri_col, Ri_col, Ri_col, Ri_col], thr=1.0e-11 * Ri_col, &
                        more="the Richardson number of the sheared column [nondim]")
  call check_real(error, pp%heat, 0.0, thr=cons_rtol * abs(pp%heat0), more="PP81 shear mixing conserves heat [J m-2]")
  call check_real(error, pp%salt, 0.0, thr=cons_rtol, more="PP81 shear mixing conserves salt (relative)")
  call check_real(error, lmd%heat, 0.0, thr=cons_rtol * abs(lmd%heat0), &
                  more="LMD94 shear mixing conserves heat [J m-2]")
  call check_real(error, lmd%salt, 0.0, thr=cons_rtol, more="LMD94 shear mixing conserves salt (relative)")
  call check_real(error, ref%Kv_max, 0.0, thr=0.0, &
                  more="without a shear scheme the shear viscosity is zero; the background KV is not part of it")
  call check(error, pp%Kv_max > 1.0e-4, .true., more="PP81 gives a viscosity above the background KV [m2 s-1]")
  call check(error, lmd%Kv_max > 1.0e-4, .true., more="LMD94 gives a viscosity above the background KV [m2 s-1]")
  call check_real(error, pp%Kv(1), 0.01, thr=1.0e-15, &
                  more="PP81 gives nu0 = 0.01 m2 s-1 at the surface, where Ri = 0 [m2 s-1]")
  call check_real_array(error, pp%Kv, pp81_visc(pp%Ri), thr=1.0e-14, &
                        more="PP81 gives the viscosity 0.01 / (1 + 5 Ri)**2 [m2 s-1]")
  call check_real_array(error, pp%Kd, pp81_diff(pp%Ri), thr=1.0e-14, &
                        more="PP81 gives the diffusivity 0.01 / (1 + 5 Ri)**3 [m2 s-1]")
  call check_real_array(error, lmd%Kv, lmd94_diff(lmd%Ri), thr=1.0e-14, &
                        more="LMD94 gives the viscosity 5e-3 (1 - (Ri / 0.8)**2)**3 [m2 s-1]")
  call check_real_array(error, lmd%Kd, lmd94_diff(lmd%Ri), thr=1.0e-14, &
                        more="LMD94 gives the diffusivity 5e-3 (1 - (Ri / 0.8)**2)**3 [m2 s-1]")
  call check_real_array(error, pp%T, implicit_diffusion(pp%h, pp81_diff(pp%Ri), dt_s, pp%T0), thr=1.0e-12, &
                        more="PP81 mixes the temperature with its diffusivity [degC]")
  call check_real_array(error, lmd%T, implicit_diffusion(lmd%h, lmd94_diff(lmd%Ri), dt_s, lmd%T0), thr=1.0e-12, &
                        more="LMD94 mixes the temperature with its diffusivity [degC]")
  call check(error, (pp%T(1) - pp%T(5)) < (ref%T(1) - ref%T(5)) - 1.0e-4, .true., &
             more="PP81 mixes the temperature more than the background [degC]")
  call check(error, (lmd%T(1) - lmd%T(5)) < (ref%T(1) - ref%T(5)) - 1.0e-4, .true., &
             more="LMD94 mixes the temperature more than the background [degC]")
  ! Without shear, Ri = N2 / 1e-10 s-2 = 3.8e5, so the viscosity is about 3e-15 m2 s-1 and the diffusivity 1e-21.
  call check_real_array(error, pp_calm%Kv(2:5), pp81_visc(pp_calm%Ri(2:5)), thr=1.0e-12 * pp81_visc(pp_calm%Ri(3)), &
                        more="PP81 gives its tiny viscosity without shear [m2 s-1]")
  call check(error, pp_calm%Kv_max < 1.0e-14, .true., more="PP81 gives a negligible viscosity without shear")
  call check_real_array(error, pp_calm%T, ref%T, thr=1.0e-12, &
                        more="PP81 mixes the temperature as the background without shear [degC]")
  call check_real_array(error, pp_calm%S, ref%S, thr=1.0e-12, &
                        more="PP81 mixes the salinity as the background without shear [ppt]")
  call check_real_array(error, pp_leg%T, pp%T, thr=1.0e-6, more="legacy PP81 gives the temperature of the ALE driver")
  call check_real(error, pp_lay%depth, 0.0, thr=1.0e-10, more="layered PP81 conserves depth [m]")
  call check_real(error, pp_lay%heat, 0.0, thr=cons_rtol * abs(pp_lay%heat0), &
                  more="layered PP81 conserves heat [J m-2]")
  call check_real(error, pp_lay%salt, 0.0, thr=cons_rtol, more="layered PP81 conserves salt (relative)")
  call check_real_array(error, pp_lay%Kv, pp81_visc(pp_lay%Ri), thr=1.0e-14, &
                        more="layered PP81 gives the viscosity 0.01 / (1 + 5 Ri)**2 [m2 s-1]")
  call check_real_array(error, pp_lay%Kd, pp81_diff(pp_lay%Ri), thr=1.0e-14, &
                        more="layered PP81 gives the diffusivity 0.01 / (1 + 5 Ri)**3 [m2 s-1]")
  call check(error, maxval(abs(pp_lay%h - ref_lay%h)) > 1.0e-6, .true., &
             more="layered PP81 entrains more water than the background [m]")
  call check_real(error, pp_geo%heat, 0.1 * dt_s, thr=1.0e-6 * 0.1 * dt_s, &
                  more="PP81 with geothermal heating gains the flux times the time step [J m-2]")
end subroutine test_cvmix_shear

!> KPP with the CVMix double diffusion in the ALE driver, with and without debugging output, in a column that is
!! unstable to salt fingers with R_rho = 1.25.  The CVMix diffusivities are Kd_S = 5.9e-5 m2 s-1 and Kd_T = 0.7 Kd_S,
!! which are added to KD = 1e-5 m2 s-1, and KPP adds nothing below the surface without forcing, so the temperature
!! and salinity are those of an implicit diffusion step with those diffusivities, and the mixing of salt in excess of
!! the background is 1/0.7 times that of heat.  The legacy driver and the layered driver cannot be tested with it:
!! they start the clock id_clock_differential_diff, which is not registered when USE_CVMIX_DDIFF is true
!! (MOM_diabatic_driver.F90:846 and 2160), and FMS stops (JorgeG94/MOM6#103).
subroutine test_kpp_ddiff(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(shear_result) :: ref, dd, dd_dbg
  character(len=60) :: kpp(5)
  real :: Kd_bg       ! The background diffusivity [m2 s-1]
  real :: T_exp(5)    ! The expected temperature with double diffusion [degC]
  real :: S_exp(5)    ! The expected salinity with double diffusion [ppt]
  real :: T_ref(5)    ! The expected temperature with the background diffusivity alone [degC]
  real :: S_ref(5)    ! The expected salinity with the background diffusivity alone [ppt]
  real :: ratio       ! The mixing of heat in the top layer in excess of the background, relative to that of
                      ! salt, both normalized by their initial differences across the interface below [nondim]
  real :: ratio_exp   ! The ratio from the implicit diffusion with the expected diffusivities, which differs from
                      ! 0.7 by the nonlinearity of an implicit step [nondim]

  kpp = [character(len=60) :: 'USE_KPP = True', 'KD = 1.0e-5', 'KV = 1.0e-4', 'DOUBLE_DIFFUSION = False', &
         'USE_CVMIX_DDIFF = True']
  call run_shear("dsh_dd_ref", [character(len=60) :: 'USE_KPP = True', 'KD = 1.0e-5'], "ale", ref, &
                 no_shear=.true., fingers=.true.)
  call run_shear("dsh_dd", kpp, "ale", dd, no_shear=.true., fingers=.true.)
  call run_shear("dsh_dd_dbg", ([character(len=60) :: kpp, 'DEBUG = True', 'DEBUG_CONSERVATION = True']), "ale", &
                 dd_dbg, no_shear=.true., fingers=.true.)
  Kd_bg = 1.0e-5
  call check_real(error, dd%heat, 0.0, thr=cons_rtol * abs(dd%heat0), &
                  more="KPP with double diffusion conserves heat [J m-2]")
  call check_real(error, dd%salt, 0.0, thr=cons_rtol, more="KPP with double diffusion conserves salt (relative)")
  call check_real_array(error, dd_dbg%T, dd%T, thr=0.0, more="debugging does not change the temperature with KPP")
  call check_real_array(error, dd_dbg%S, dd%S, thr=0.0, more="debugging does not change the salinity with KPP")
  call check_real_array(error, dd%R_rho(2:5), [1.25, 1.25, 1.25, 1.25], thr=1.0e-12, &
                        more="the density ratio of the salt finger column (0.2 * 2) / (0.8 * 0.4) [nondim]")
  call check(error, (dd%S(1) - dd%S(2)) < (ref%S(1) - ref%S(2)) - 1.0e-9, .true., &
             more="salt fingers mix the salinity of the top layers more than the background [ppt]")
  call check(error, dd%S(1) > dd%S(2), .true., more="the salinity still decreases with depth after the step [ppt]")
  call check(error, top_mixing(dd%S0, dd%S) > top_mixing(dd%T0, dd%T), .true., &
             more="salt fingers mix salt more than heat, relative to their initial differences")
  T_ref(:) = implicit_diffusion(ref%h, [Kd_bg, Kd_bg, Kd_bg, Kd_bg, Kd_bg, Kd_bg], dt_s, ref%T0)
  S_ref(:) = implicit_diffusion(ref%h, [Kd_bg, Kd_bg, Kd_bg, Kd_bg, Kd_bg, Kd_bg], dt_s, ref%S0)
  call check_real_array(error, ref%T, T_ref, thr=1.0e-12, &
                        more="KPP without forcing mixes the temperature with KD alone [degC]")
  call check_real_array(error, ref%S, S_ref, thr=1.0e-12, &
                        more="KPP without forcing mixes the salinity with KD alone [ppt]")
  T_exp(:) = implicit_diffusion(dd%h, Kd_bg + 0.7 * finger_diff_S(dd%R_rho), dt_s, dd%T0)
  S_exp(:) = implicit_diffusion(dd%h, Kd_bg + finger_diff_S(dd%R_rho), dt_s, dd%S0)
  call check_real_array(error, dd%T, T_exp, thr=1.0e-12, &
                        more="double diffusion mixes the temperature with KD + 0.7 Kd_S [degC]")
  call check_real_array(error, dd%S, S_exp, thr=1.0e-12, &
                        more="double diffusion mixes the salinity with KD + Kd_S [ppt]")
  ratio = (top_mixing(dd%T0, dd%T) - top_mixing(ref%T0, ref%T)) / &
          (top_mixing(dd%S0, dd%S) - top_mixing(ref%S0, ref%S))
  ratio_exp = (top_mixing(dd%T0, T_exp) - top_mixing(ref%T0, T_ref)) / &
              (top_mixing(dd%S0, S_exp) - top_mixing(ref%S0, S_ref))
  call check_real(error, ratio, ratio_exp, thr=1.0e-7, &
                  more="the excess mixing of heat is that of Kd_T = 0.7 Kd_S relative to that of salt [nondim]")
end subroutine test_kpp_ddiff

end module MOM_diabatic_shear_tests
