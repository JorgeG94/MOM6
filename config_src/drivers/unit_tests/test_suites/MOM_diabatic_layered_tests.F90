! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diabatic driver in layered (isopycnal) mode, which is the path of the driver that does not use the
!! ALE algorithm: the entrainment between layers, the bulk mixed layer, and the changes to the temperature, salinity
!! and velocities that follow from the entrainments.
!!
!! The tests use the shared grid of the test fixture with the layer densities of COORD_CONFIG = "layer_ref", which
!! gives evenly spaced target densities Rlay = 1035, 1035.5, ..., 1037 kg m-3, and a linear equation of state,
!! rho = 1037 - 0.2 T + 0.8 S.  The layers are 20 m thick and have a temperature of 20 degC, with the salinity that
!! puts each layer at its target density, or, in the surface region of the tests with a bulk mixed layer, at
!! 1034 kg m-3 for the first layer and 1034.5 kg m-3 for the others.  Expected values come from the conservation
!! of the heat, salt and mass of the columns, the change of the heat by the surface flux times the time step, the
!! invariance of a uniform velocity to the mixing of momentum, the horizontal symmetry of the setup, hand solutions
!! of the geothermal transfer and of the implicit diffusion by the salt fingers and the bottom boundary layer of the
!! tracers, and the agreement of runs that should give the same result.  Results are compared in MKS units, so that a
!! run with dimensional rescaling tests dimensional consistency.
module MOM_diabatic_layered_tests

use MOM_diabatic_driver_tests, only : dia_case, begin, finish, step, col_heat, col_salt, col_depth, rho0_mks
use MOM_diabatic_driver_tests, only : dt_s, Cp_mks, init_tracers, pseudo_salt, implicit_diffusion
use MOM_forcing_type, only : allocate_forcing_type, deallocate_forcing_type
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real, check_real_array
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: layer_m = 20.0   !< The thickness of each layer [m]
real, parameter :: T_lay = 20.0     !< The temperature of the layers [degC]
real, parameter :: u_lay = 0.3      !< The zonal velocity of the layers [m s-1]
real, parameter :: v_lay = 0.1      !< The meridional velocity of the layers [m s-1]

contains

!> Collect the tests of the layered diabatic driver
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("layered driver with no mixing leaves the state alone", test_rest), &
    new_unittest("layered diffusion conserves heat, salt and mass and keeps a uniform flow", test_diffusion), &
    new_unittest("layered KPP conserves heat and salt and mixes the boundary layer", test_kpp), &
    new_unittest("bulk mixed layer heats by the surface flux", test_bml_heat), &
    new_unittest("bulk mixed layer rain and salt flux", test_bml_water), &
    new_unittest("bulk mixed layer with the mixing before the entrainment", test_bml_first), &
    new_unittest("massless interior layers keep their target densities", test_massless), &
    new_unittest("layered salt fingers and geothermal heating in place", test_ddiff_geothermal), &
    new_unittest("geothermal heating moves bottom water into the lighter layer", test_geothermal_isopycnal) ]
end subroutine collect_tests

!> Set up a state of layers that are at their target densities, or with a lighter surface region, with a uniform
!! temperature and velocity.  The surface region has the nkmb mixed and buffer layers.
subroutine set_layered_state(fx, c, nkmb)
  type(test_fixture_type), intent(in)    :: fx   !< The model setup
  type(dia_case),          intent(inout) :: c    !< The state and structures of the test
  integer,                 intent(in)    :: nkmb !< The number of mixed and buffer layers, which is 0 if there are none
  real :: rho ! The density of a layer [kg m-3]
  integer :: k

  do k=1,fx%GV%ke
    rho = fx%GV%Rlay(k) * fx%US%R_to_kg_m3
    if (k <= nkmb) then ; rho = 1034.5 ; if (k == 1) rho = 1034.0 ; endif
    c%h(:,:,k) = layer_m * fx%GV%m_to_H
    c%T(:,:,k) = T_lay * fx%US%degC_to_C
    c%S(:,:,k) = ((rho - (1037.0 - 0.2*T_lay)) / 0.8) * fx%US%ppt_to_S
    c%u(:,:,k) = u_lay * fx%US%m_s_to_L_T
    c%v(:,:,k) = v_lay * fx%US%m_s_to_L_T
  enddo
end subroutine set_layered_state

!> Set the temperature of layer k of every column, with the salinity that keeps the layer at its target density
subroutine set_layer_T(fx, c, k, T_new)
  type(test_fixture_type), intent(in)    :: fx    !< The model setup
  type(dia_case),          intent(inout) :: c     !< The state and structures of the test
  integer,                 intent(in)    :: k     !< The layer
  real,                    intent(in)    :: T_new !< The new temperature of the layer [degC]

  c%T(:,:,k) = T_new * fx%US%degC_to_C
  c%S(:,:,k) = ((fx%GV%Rlay(k) * fx%US%R_to_kg_m3 - (1037.0 - 0.2*T_new)) / 0.8) * fx%US%ppt_to_S
end subroutine set_layer_T

!> The density of layer k of the interior column, with the linear equation of state of the tests [kg m-3]
real function layer_rho(fx, c, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(dia_case),          intent(in) :: c  !< The state and structures of the test
  integer,                 intent(in) :: k  !< The layer

  layer_rho = (1037.0 - 0.2 * (c%T(fx%G%isc,fx%G%jsc,k) * fx%US%C_to_degC)) + &
              0.8 * (c%S(fx%G%isc,fx%G%jsc,k) * fx%US%S_to_ppt)
end function layer_rho

!> Replace the surface forcing of a test by one with a friction velocity, heat and water fluxes that are zero, and
!! a zero buoyancy flux.  The part of this that matters is the allocation of the buoyancy flux: without a bulk mixed
!! layer, Entrainment_diffusive stops if the buoyancy flux is not associated while any of the heat or water fluxes
!! are, and once the buoyancy flux is associated the heat and water fluxes are ignored, so the buoyancy flux is the
!! only surface forcing that layered mode without a bulk mixed layer applies.  The other fluxes are those of begin,
!! without the surface pressure.
subroutine lean_fluxes(fx, c)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(dia_case),          intent(inout) :: c  !< The state and structures of the test

  call deallocate_forcing_type(c%fluxes)
  call allocate_forcing_type(fx%G, c%fluxes, ustar=.true., heat=.true., water=.true., salt=.true.)
  allocate(c%fluxes%buoy(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
end subroutine lean_fluxes

!> The parameters that a test needs in addition to those of the diabatic tests, for the density equation
!! of state of the layers.
function lay_params(extra) result(lines)
  character(len=*), intent(in) :: extra(:) !< The parameters of the test
  character(len=60), allocatable :: lines(:) !< All of them

  allocate(lines(size(extra)+1))
  lines(1) = 'RHO_T0_S0 = 1037.0'
  lines(2:) = extra
end function lay_params

!> Check that the state of the interior columns is the same in each column
subroutine check_uniform(error, fx, c, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type),       intent(in)    :: fx    !< The model setup
  type(dia_case),                intent(in)    :: c     !< The state and structures of the test
  character(len=*),              intent(in)    :: label !< A description of the case
  integer :: i, j, k

  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    do k=1,fx%GV%ke
      call check_real(error, (c%T(i,j,k) - c%T(fx%G%isc,fx%G%jsc,k)) * fx%US%C_to_degC, 0.0, thr=1.0e-12, &
                      more=label//": a horizontally uniform state keeps uniform temperature [degC]")
      call check_real(error, (c%S(i,j,k) - c%S(fx%G%isc,fx%G%jsc,k)) * fx%US%S_to_ppt, 0.0, thr=1.0e-12, &
                      more=label//": a horizontally uniform state keeps uniform salinity [ppt]")
      call check_real(error, (c%h(i,j,k) - c%h(fx%G%isc,fx%G%jsc,k)) * fx%GV%H_to_m, 0.0, thr=1.0e-12, &
                      more=label//": a horizontally uniform state keeps uniform thickness [m]")
    enddo
  enddo ; enddo
end subroutine check_uniform

!> With no diffusivity and no forcing there is no entrainment, so the thicknesses, the temperature and salinity, and
!! the velocities are as they were, up to round-off in the mixing of momentum, which has no entrainment.
subroutine test_rest(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real, allocatable :: T0(:,:,:), S0(:,:,:), h0(:,:,:), u0(:,:,:) ! The initial state [C ~> degC], [S ~> ppt],
                                                                  ! [H ~> m] and [L T-1 ~> m s-1]

  call begin(fx, c, "dia_lay_rest", lay_params([character(len=60) ::]), ALE=.false.)
  call lean_fluxes(fx, c)
  call set_layered_state(fx, c, 0)
  T0 = c%T ; S0 = c%S ; h0 = c%h ; u0 = c%u
  call step(fx, c)
  call check_real(error, maxval(abs(c%h - h0)) * fx%GV%H_to_m, 0.0, thr=0.0, more="thicknesses do not change [m]")
  call check_real(error, maxval(abs(c%T - T0)) * fx%US%C_to_degC, 0.0, thr=0.0, more="temperature does not change")
  call check_real(error, maxval(abs(c%S - S0)) * fx%US%S_to_ppt, 0.0, thr=0.0, more="salinity does not change")
  call check_real(error, maxval(abs(c%u - u0)) * fx%US%L_T_to_m_s, 0.0, thr=1.0e-15, &
                  more="velocity changes only by round-off [m s-1]")
  call finish(fx, c)
end subroutine test_rest

!> A background diffusivity entrains water between the layers.  Layers 1 and 3 are 0.6 degC warmer and 0.4 degC
!! cooler than the others, with the salinity that keeps each layer at its target density, so the entrainment mixes
!! the temperature.  The heat, salt and depth of every column are conserved, the thicknesses change, a uniform
!! velocity stays uniform because it is mixed with itself, and the state stays the same in all columns.
!!
!! The three modes change one setting each from mode 1, which uses the default solver for T and S (triDiagTS).
!! Mode 2 uses the tracer solver for T and S (TRACER_TRIDIAG), which solves the same system with the same
!! entrainments, so T and S agree with mode 1 to round-off and the thicknesses are the same.  Mode 3 turns off
!! MIX_BOUNDARY_TRACERS, which only changes the entrainments given to the passive tracers, so T, S and h are those
!! of mode 1.  The pseudo-salt tracer starts as the salinity and shows what MIX_BOUNDARY_TRACERS does.
!! KD_BBL_TR = 1 m2 s-1 gives a bottom boundary layer for the tracers of sqrt(dt KD_BBL_TR) = 30 m, more than the
!! 20 m bottom layer, so with MIX_BOUNDARY_TRACERS the tracer is also entrained in both directions across the top
!! of the bottom layer by 30 m less the new thickness of that layer, less the smaller of the two entrainments there
!! (layered_diabatic, MOM_diabatic_driver.F90).  This 10 m coupling is much larger than the entrainments of the
!! 1e-3 m2 s-1 diffusivity, about dt Kd / h = 0.045 m, so in modes 1 and 2 the tracer of the two bottom layers is
!! the implicit diffusion of the final salinity by a coupling of 10 m, to within about 0.5% of the change that this
!! makes, while in mode 3 the tracer is mixed as the salinity is.
subroutine test_diffusion(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0, salt0, depth0, tr0 ! The initial heat [J m-2], salt [ppt m], depth [m] and tracer [ppt m] of the
                                    ! column
  real, allocatable :: h0(:,:,:), T0(:,:,:) ! The initial thicknesses [H ~> m] and temperature [C ~> degC]
  real :: T_run(5,3), S_run(5,3), h_run(5,3), ps_run(5,3) ! The temperature [degC], salinity [ppt], thicknesses [m]
                                                          ! and pseudo-salt [ppt] of the interior column in each mode
  real :: ps(5)      ! The pseudo-salt of the interior column [ppt]
  real :: Kd_bbl(6)  ! The diffusivity at the interfaces that gives the coupling of the tracer bottom boundary
                     ! layer [m2 s-1]
  real :: ps_exp(5)  ! The expected pseudo-salt with the coupling of the tracer bottom boundary layer [ppt]
  real :: e_bbl      ! The added entrainment of the tracers across the top of the bottom layer [m]
  real, parameter :: Kd_bbl_tr = 1.0 ! The bottom boundary layer diffusivity of the tracers, KD_BBL_TR [m2 s-1]
  character(len=60) :: opt
  character(len=24) :: mode_name ! A description of the mode for the messages
  integer :: mode, is, js, k

  do mode=1,3
    opt = 'TRACER_TRIDIAG = False'
    if (mode == 2) opt = 'TRACER_TRIDIAG = True'
    if (mode == 3) opt = 'MIX_BOUNDARY_TRACERS = False'
    mode_name = "triDiagTS" ; if (mode == 2) mode_name = "TRACER_TRIDIAG"
    if (mode == 3) mode_name = "no MIX_BOUNDARY_TRACERS"
    call begin(fx, c, "dia_lay_diff", lay_params(([character(len=60) :: 'KD = 1.0e-3', 'KD_MIN = 1.0e-3', &
               'USE_PSEUDO_SALT_TRACER = True', 'KD_BBL_TR = 1.0', opt])), ALE=.false., tracers=.true.)
    call lean_fluxes(fx, c)
    call set_layered_state(fx, c, 0)
    call set_layer_T(fx, c, 1, T_lay + 0.6) ; call set_layer_T(fx, c, 3, T_lay - 0.4)
    call init_tracers(fx, c)
    is = fx%G%isc ; js = fx%G%jsc
    h0 = c%h ; T0 = c%T
    heat0 = col_heat(fx, c, is, js) ; salt0 = col_salt(fx, c, is, js) ; depth0 = col_depth(fx, c, is, js)
    tr0 = salt0
    call check_real_array(error, pseudo_salt(fx, c, is, js), c%S(is,js,:) * fx%US%S_to_ppt, thr=1.0e-12, &
                          more="the pseudo-salt starts as the salinity [ppt], "//trim(mode_name))
    call step(fx, c)
    ps(:) = pseudo_salt(fx, c, is, js)
    call check_real(error, col_heat(fx, c, is, js), heat0, thr=1.0e-10*abs(heat0), more="heat is conserved [J m-2]")
    call check_real(error, col_salt(fx, c, is, js), salt0, thr=1.0e-10*abs(salt0), more="salt is conserved [ppt m]")
    call check_real(error, col_depth(fx, c, is, js), depth0, thr=1.0e-12*depth0, more="depth is conserved [m]")
    call check_real(error, sum((c%h(is,js,:) * fx%GV%H_to_m) * ps), tr0, thr=1.0e-12*tr0, &
                    more="the tracer is conserved [ppt m], "//trim(mode_name))
    call check(error, maxval(abs(c%h - h0)) * fx%GV%H_to_m > 1.0e-6, .true., more="the layers entrained water")
    call check(error, maxval(abs(c%T - T0)) * fx%US%C_to_degC > 1.0e-6, .true., more="the temperature was mixed")
    call check_real(error, maxval(abs(c%u - u_lay*fx%US%m_s_to_L_T)) * fx%US%L_T_to_m_s, 0.0, thr=1.0e-13, &
                    more="a uniform zonal velocity stays uniform [m s-1]")
    call check_real(error, maxval(abs(c%v - v_lay*fx%US%m_s_to_L_T)) * fx%US%L_T_to_m_s, 0.0, thr=1.0e-13, &
                    more="a uniform meridional velocity stays uniform [m s-1]")
    call check_uniform(error, fx, c, "layered diffusion, "//trim(mode_name))
    do k=1,5
      T_run(k,mode) = c%T(is,js,k) * fx%US%C_to_degC ; S_run(k,mode) = c%S(is,js,k) * fx%US%S_to_ppt
      h_run(k,mode) = c%h(is,js,k) * fx%GV%H_to_m ; ps_run(k,mode) = ps(k)
    enddo
    call finish(fx, c)
  enddo

  call check_real_array(error, T_run(:,2), T_run(:,1), thr=1.0e-12, &
                        more="the tracer solver gives the temperature of triDiagTS [degC]")
  call check_real_array(error, S_run(:,2), S_run(:,1), thr=1.0e-12, &
                        more="the tracer solver gives the salinity of triDiagTS [ppt]")
  call check_real_array(error, h_run(:,2), h_run(:,1), thr=0.0, &
                        more="the thicknesses do not depend on the solver for T and S [m]")
  call check_real_array(error, T_run(:,3), T_run(:,1), thr=0.0, &
                        more="MIX_BOUNDARY_TRACERS does not change the temperature [degC]")
  call check_real_array(error, S_run(:,3), S_run(:,1), thr=0.0, &
                        more="MIX_BOUNDARY_TRACERS does not change the salinity [ppt]")
  call check_real_array(error, h_run(:,3), h_run(:,1), thr=0.0, &
                        more="MIX_BOUNDARY_TRACERS does not change the thicknesses [m]")
  call check_real_array(error, ps_run(:,3), S_run(:,3), thr=1.0e-12, &
                        more="without MIX_BOUNDARY_TRACERS the tracer is mixed as the salinity [ppt]")
  do mode=1,2
    e_bbl = sqrt(dt_s * Kd_bbl_tr) - h_run(5,mode)
    Kd_bbl(:) = 0.0 ; Kd_bbl(5) = e_bbl * (0.5 * (h_run(4,mode) + h_run(5,mode))) / dt_s
    ps_exp(:) = implicit_diffusion(h_run(:,mode), Kd_bbl, dt_s, S_run(:,mode))
    call check_real_array(error, ps_run(4:5,mode), ps_exp(4:5), thr=2.0e-3 * abs(S_run(5,mode) - S_run(4,mode)), &
                          more="the tracer bottom boundary layer mixes the two bottom layers [ppt]")
  enddo
end subroutine test_diffusion

!> Run a step of KPP in layered mode, or of the same setup without KPP, with a wind and no surface buoyancy flux,
!! check that the step conserves the heat and salt of the column, and return the thicknesses of the interior
!! column [m].
subroutine run_kpp(error, use_kpp, h_res)
  type(error_type), allocatable, intent(inout) :: error    !< All failures, if any
  logical,                       intent(in)    :: use_kpp  !< If true, use KPP
  real,                          intent(out)   :: h_res(5) !< The thicknesses after the step [m]
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0, salt0 ! The initial heat [J m-2] and salt [ppt m] of the column
  character(len=60) :: kpp_line ! The parameter that turns KPP on or off
  integer :: is, js

  kpp_line = 'USE_KPP = False' ; if (use_kpp) kpp_line = 'USE_KPP = True'
  call begin(fx, c, "dia_lay_kpp", lay_params(([character(len=60) :: kpp_line, 'KD = 1.0e-5', &
             'KD_MIN = 1.0e-5'])), ALE=.false.)
  call lean_fluxes(fx, c)
  call set_layered_state(fx, c, 0)
  is = fx%G%isc ; js = fx%G%jsc
  c%fluxes%ustar(:,:) = 0.01 * (fx%US%m_to_Z * fx%US%T_to_s)
  c%fluxes%ustar_gustless(:,:) = c%fluxes%ustar(:,:)
  c%fluxes%tau_mag(:,:) = rho0_mks(fx) * 0.01**2 * (fx%US%kg_m3_to_R * fx%US%m_to_Z**2 * fx%US%T_to_s**2)
  heat0 = col_heat(fx, c, is, js) ; salt0 = col_salt(fx, c, is, js)
  call step(fx, c)
  call check_real(error, col_heat(fx, c, is, js), heat0, thr=1.0e-10*abs(heat0), more="the step conserves heat [J m-2]")
  call check_real(error, col_salt(fx, c, is, js), salt0, thr=1.0e-10*abs(salt0), more="the step conserves salt [ppt m]")
  if (use_kpp) then
    call check(error, c%BLD(is,js) * fx%US%Z_to_m >= layer_m * (1.0 - 1.0e-12), .true., &
               more="the KPP boundary layer is no shallower than the top layer")
    call check_real(error, c%visc%MLD(is,js), c%BLD(is,js), thr=0.0, more="the boundary layer depth is copied to visc")
    call check(error, c%visc%Kv_shear(is,js,2) > 0.0, .true., &
               more="KPP sets a viscosity at the base of the top layer")
  endif
  call check_uniform(error, fx, c, "layered KPP")
  h_res(:) = c%h(is,js,:) * fx%GV%H_to_m
  call finish(fx, c)
end subroutine run_kpp

!> KPP in layered mode, with a wind and no surface buoyancy flux, sets a boundary layer depth, which is no
!! shallower than the top layer (KPP_compute_BLD) and is copied to visc%MLD, and the step conserves the heat and
!! salt of the column.  Layered mode without a bulk mixed layer applies no surface fluxes of heat or salt (see
!! lean_fluxes), and the fluxes are zero here, so the non-local transport of KPP is zero, and the conservation
!! comes from the background entrainment, as in the same step without KPP.
!!
!! KPP sets a viscosity and diffusivity of about 1e-3 m2 s-1 at the base of the top layer, which is in its boundary
!! layer, so it should mix the top layers much more than the background diffusivity of 1e-5 m2 s-1 does alone, and
!! the top layer, which only exchanges water across its base, should change its thickness by much more than in the
!! same step without KPP: about 60 times as much once the diffusivity of KPP reaches the entrainment.  In layered
!! mode without a bulk mixed layer the diffusivities of KPP only go into Kd_int, which Entrainment_diffusive does not
!! use, so the step gives the thicknesses of the step without KPP, and that check fails until #224 is fixed.
subroutine test_kpp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: h_ref(5) ! The thicknesses after the step without KPP [m]
  real :: h_kpp(5) ! The thicknesses after the step with KPP [m]

  call run_kpp(error, .false., h_ref)
  call run_kpp(error, .true., h_kpp)
  call check(error, abs(h_ref(1) - layer_m) > 1.0e-5, .true., &
             more="the background diffusivity entrains water across the base of the top layer")
  call check(error, abs(h_kpp(1) - layer_m) > 10.0 * abs(h_ref(1) - layer_m), .true., &
             more="KPP entrains more than ten times as much water across the base of the top layer as the "// &
             "background diffusivity alone (#224)")
end subroutine test_kpp

!> A heat loss at the surface of 100 W m-2 cools the column by the flux times the time step, as the bulk mixed layer
!! applies the flux to the mixed layer and the entrainment moves water between layers with the heat that it holds.
subroutine test_bml_heat(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0, salt0, depth0 ! The initial heat [J m-2], salt [ppt m] and depth [m] of the column
  integer :: is, js

  call begin(fx, c, "dia_lay_bml_heat", lay_params([character(len=60) :: 'KD = 1.0e-4', 'KD_MIN = 1.0e-4', &
             'BULK_RI_ML = 0.05']), &
             ALE=.false., nkml=1, nkbl=1)
  call check(error, c%CS%use_bulkmixedlayer, .true., more="the bulk mixed layer is used")
  call set_layered_state(fx, c, 2)
  is = fx%G%isc ; js = fx%G%jsc
  c%fluxes%ustar(:,:) = 0.01 * (fx%US%m_to_Z * fx%US%T_to_s)
  c%fluxes%lw(:,:) = -100.0 * fx%US%W_m2_to_QRZ_T
  heat0 = col_heat(fx, c, is, js) ; salt0 = col_salt(fx, c, is, js) ; depth0 = col_depth(fx, c, is, js)
  call step(fx, c)
  call check_real(error, col_heat(fx, c, is, js) - heat0, -100.0 * dt_s, thr=1.0e-6 * 100.0 * dt_s, &
                  more="the heat of the column changes by the surface flux times the time step [J m-2]")
  call check_real(error, col_salt(fx, c, is, js), salt0, thr=1.0e-10*abs(salt0), more="salt is conserved [ppt m]")
  call check_real(error, col_depth(fx, c, is, js), depth0, thr=1.0e-10*depth0, more="depth is conserved [m]")
  call check_real(error, maxval(abs(c%u - u_lay*fx%US%m_s_to_L_T)) * fx%US%L_T_to_m_s, 0.0, thr=1.0e-12, &
                  more="a uniform zonal velocity stays uniform [m s-1]")
  call check(error, c%BLD(is,js) > 0.0, .true., more="the mixed layer depth is positive")
  call check_uniform(error, fx, c, "bulk mixed layer heating")
  call finish(fx, c)
end subroutine test_bml_heat

!> Rain and a salt flux with a bulk mixed layer: the rain thickens the column by P dt / rho0, the salt of the column
!! changes only by the salt flux, and the heat is the heat of the rain, which is at the temperature of the surface.
subroutine test_bml_water(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0, salt0, depth0 ! The initial heat [J m-2], salt [ppt m] and depth [m] of the column
  real :: flux ! The rain [kg m-2 s-1]
  integer :: is, js

  call begin(fx, c, "dia_lay_bml_water", lay_params([character(len=60) :: 'KD = 1.0e-4', 'KD_MIN = 1.0e-4', &
             'BULK_RI_ML = 0.05']), &
             ALE=.false., nkml=2, nkbl=1)
  call set_layered_state(fx, c, 3)
  is = fx%G%isc ; js = fx%G%jsc
  flux = 0.01
  c%fluxes%ustar(:,:) = 0.01 * (fx%US%m_to_Z * fx%US%T_to_s)
  c%fluxes%lprec(:,:) = flux * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  c%fluxes%salt_flux(:,:) = 1.0e-5 * fx%US%kg_m3_to_R * fx%US%m_to_Z * fx%US%T_to_s
  heat0 = col_heat(fx, c, is, js) ; salt0 = col_salt(fx, c, is, js) ; depth0 = col_depth(fx, c, is, js)
  call step(fx, c)
  call check_real(error, col_depth(fx, c, is, js) - depth0, flux * dt_s / rho0_mks(fx), thr=1.0e-9, &
                  more="rain thickens the column by P dt / rho0 [m]")
  call check_real(error, col_salt(fx, c, is, js) - salt0, 1.0e-5 * dt_s / rho0_mks(fx) * 1000.0, &
                  thr=1.0e-9 * abs(salt0), more="the salt of the column changes by the salt flux [ppt m]")
  call check_real(error, col_heat(fx, c, is, js) - heat0, &
                  rho0_mks(fx) * Cp_mks * (flux * dt_s / rho0_mks(fx)) * T_lay, thr=1.0e-8 * abs(heat0), &
                  more="rain adds the heat of its mass at the temperature of the surface [J m-2]")
  call check_uniform(error, fx, c, "bulk mixed layer rain")
  call finish(fx, c)
end subroutine test_bml_water

!> The mixed layer can be applied before the entrainment, with ML_MIX_FIRST = 1, in two parts, with 0.5, or after
!! the entrainment, with the default of 0.  These are different splittings of the same physics, so in all of the
!! modes the column has the same heat change and depth, and the temperatures and thicknesses of the layers are
!! close to those of mode 1.
subroutine test_bml_first(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0 ! The initial heat of the column [J m-2]
  real :: T_ref(5), h_ref(5) ! The temperature [degC] and thicknesses [m] of the interior column in mode 1
  real :: T_m(5), h_m(5)     ! The temperature [degC] and thicknesses [m] of the interior column in a mode
  character(len=60) :: opt
  integer :: mode, is, js

  do mode=1,3
    opt = 'ML_MIX_FIRST = 1.0'
    if (mode == 2) opt = 'ML_MIX_FIRST = 0.5'
    if (mode == 3) opt = 'ML_MIX_FIRST = 0.0'
    call begin(fx, c, "dia_lay_bml_first", lay_params(([character(len=60) :: 'KD = 1.0e-4', 'KD_MIN = 1.0e-4', &
               'BULK_RI_ML = 0.05', opt])), ALE=.false., nkml=1, nkbl=2)
    call set_layered_state(fx, c, 3)
    is = fx%G%isc ; js = fx%G%jsc
    c%fluxes%ustar(:,:) = 0.01 * (fx%US%m_to_Z * fx%US%T_to_s)
    c%fluxes%lw(:,:) = -60.0 * fx%US%W_m2_to_QRZ_T
    heat0 = col_heat(fx, c, is, js)
    call step(fx, c)
    call check_real(error, col_heat(fx, c, is, js) - heat0, -60.0 * dt_s, thr=1.0e-6 * 60.0 * dt_s, &
                    more="the heat of the column changes by the surface flux times the time step [J m-2]")
    call check_real(error, col_depth(fx, c, is, js), real(fx%GV%ke)*layer_m, thr=1.0e-10*real(fx%GV%ke)*layer_m, &
                    more="depth is conserved [m]")
    call check_uniform(error, fx, c, "bulk mixed layer, mixing first")
    T_m(:) = c%T(is,js,:) * fx%US%C_to_degC ; h_m(:) = c%h(is,js,:) * fx%GV%H_to_m
    if (mode == 1) then
      T_ref(:) = T_m(:) ; h_ref(:) = h_m(:)
    else
      call check_real_array(error, T_m, T_ref, thr=1.0e-3 * maxval(abs(T_ref(:) - T_lay)), &
                            more="the temperatures agree with those of mode 1 to 0.1% of its changes [degC]")
      call check_real_array(error, h_m, h_ref, thr=1.0e-3 * maxval(abs(h_ref(:) - layer_m)), &
                            more="the thicknesses agree with those of mode 1 to 0.1% of its changes [m]")
    endif
    call finish(fx, c)
  enddo
end subroutine test_bml_first

!> With a bulk mixed layer, layer 4, the first interior layer below the mixed and buffer layers, is massless, and
!! the deepest buffer layer, at 1036.75 kg m-3, is denser than its target density of 1036.5 kg m-3.
!! Entrainment_diffusive then counts layer 4 among the thin light interior layers that the buffer layer entrains, so
!! that kb, the lightest interior layer that keeps its mass, is layer 5, and the water that the buffer layer entrains
!! from layer 5 passes through layer 4.  Layer 5 is 2 degC warmer than the others, with the salinity that keeps it at
!! its target density, so that its water differs from that of layer 4 in temperature and salinity as well as in
!! density.  By default (MASSLESS_MATCH_TARGETS), the temperature and salinity of the massless layers above kb are not
!! changed, so that they keep the target density of the layer.  With MASSLESS_MATCH_TARGETS = False, the temperature
!! and salinity of all of the layers are found by the same solver (triDiagTS), so that a massless layer takes those
!! of the water that passes through it, and layer 4 moves to the density of layer 5.  The settings differ only in
!! the solver for the temperature and salinity, so the thicknesses are the same, and in both of them the heat of the
!! column changes by the surface flux and the depth is conserved.
subroutine test_massless(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0, depth0 ! The initial heat [J m-2] and depth [m] of the column
  real :: T4_0, S4_0    ! The initial temperature [degC] and salinity [ppt] of layer 4
  real :: h_ref(5)      ! The thicknesses of the interior column with MASSLESS_MATCH_TARGETS [m]
  character(len=60) :: opt
  integer :: mode, is, js

  do mode=1,2
    opt = 'MASSLESS_MATCH_TARGETS = True'
    if (mode == 2) opt = 'MASSLESS_MATCH_TARGETS = False'
    call begin(fx, c, "dia_lay_massless", lay_params(([character(len=60) :: 'KD = 1.0e-4', 'KD_MIN = 1.0e-4', &
               'BULK_RI_ML = 0.05', opt])), ALE=.false., nkml=1, nkbl=2)
    call set_layered_state(fx, c, 3)
    c%S(:,:,3) = ((1036.75 - (1037.0 - 0.2*T_lay)) / 0.8) * fx%US%ppt_to_S
    c%h(:,:,4) = fx%GV%Angstrom_H
    call set_layer_T(fx, c, 5, T_lay + 2.0)
    is = fx%G%isc ; js = fx%G%jsc
    T4_0 = c%T(is,js,4) * fx%US%C_to_degC ; S4_0 = c%S(is,js,4) * fx%US%S_to_ppt
    c%fluxes%ustar(:,:) = 0.01 * (fx%US%m_to_Z * fx%US%T_to_s)
    c%fluxes%lw(:,:) = -60.0 * fx%US%W_m2_to_QRZ_T
    heat0 = col_heat(fx, c, is, js) ; depth0 = col_depth(fx, c, is, js)
    call step(fx, c)
    call check_real(error, col_heat(fx, c, is, js) - heat0, -60.0 * dt_s, thr=1.0e-6 * 60.0 * dt_s, &
                    more="the heat of the column changes by the surface flux times the time step [J m-2]")
    call check_real(error, col_depth(fx, c, is, js), depth0, thr=1.0e-10*depth0, more="depth is conserved [m]")
    call check_uniform(error, fx, c, "massless interior layer")
    call check_real(error, c%h(is,js,4) * fx%GV%H_to_m, fx%GV%Angstrom_H * fx%GV%H_to_m, thr=1.0e-12, &
                    more="layer 4 stays massless [m]")
    if (mode == 1) then
      h_ref(:) = c%h(is,js,:) * fx%GV%H_to_m
      call check_real_array(error, [c%T(is,js,4) * fx%US%C_to_degC, c%S(is,js,4) * fx%US%S_to_ppt], [T4_0, S4_0], &
                            thr=0.0, more="the massless layer keeps its temperature and salinity")
      call check_real(error, layer_rho(fx, c, 4), fx%GV%Rlay(4) * fx%US%R_to_kg_m3, thr=1.0e-10, &
                      more="the massless layer keeps its target density [kg m-3]")
    else
      call check_real_array(error, c%h(is,js,:) * fx%GV%H_to_m, h_ref, thr=0.0, &
                            more="MASSLESS_MATCH_TARGETS does not change the thicknesses [m]")
      call check(error, c%T(is,js,4) * fx%US%C_to_degC > T4_0 + 1.0, .true., &
                 more="without MASSLESS_MATCH_TARGETS the massless layer takes the warmer water of layer 5")
      call check_real(error, layer_rho(fx, c, 4), fx%GV%Rlay(5) * fx%US%R_to_kg_m3, thr=0.1, &
                      more="without MASSLESS_MATCH_TARGETS the massless layer moves to the density of layer 5 [kg m-3]")
    endif
    call finish(fx, c)
  enddo
end subroutine test_massless

!> Salt fingers and geothermal heating in layered mode, without a bulk mixed layer.  Layer 1 is 10 degC warmer than
!! the others, with the salinity of 5 ppt that keeps it at its target density, so that against layer 2, at 20 degC and
!! 3.125 ppt, alpha dT = 0.2 x 10 = 2 kg m-3 and beta dS = 0.8 x 1.875 = 1.5 kg m-3, a density ratio of 4/3, which
!! is in the salt finger range below MAX_RRHO_SALT_FINGERS = 1.9.  The other interfaces have no temperature change
!! and no double diffusion.  The salt finger diffusivity of salinity is Kd = 1e-4 (1 - (R - 1) / 0.9)^3 m2 s-1 =
!! 2.5e-5 m2 s-1 and that of temperature is 0.7 Kd, which is added to the diffusivities of the layers, so salinity is
!! diffused across the interface by an extra 0.3 Kd = 7.5e-6 m2 s-1 (Kd_extra_S), which differential_diffuse_T_S
!! applies before the entrainment.  The entrainment between the top two layers changes the temperature and salinity
!! of layer 1 in the ratio of their contrasts, so the anomaly of the salinity of layer 1 from
!! (S - S0) = c1 (T - T0), with c1 = 1.875 / 10 ppt degC-1, is the change from the implicit diffusion of the initial
!! salinity by the extra diffusivity, to within the product of two small changes.
!!
!! The geothermal heat flux of 0.1 W m-2 adds the flux times the time step to the column.  Without mixed or buffer
!! layers it heats the bottom layer in place, by Q / h, with Q = 0.1 W m-2 x dt / (rho0 Cp).  The warming makes the
!! bottom layer slightly lighter than its target, and the entrainment that corrects this exchanges a few 1e-5 m of
!! water with layer 4, which changes the warming by a few parts in a million.  Heat and salt are conserved otherwise.
subroutine test_ddiff_geothermal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0, salt0 ! The initial heat [J m-2] and salt [ppt m] of the column
  real :: T0(5), S0(5), h_m(5) ! The initial temperature [degC], salinity [ppt] and thicknesses [m]
  real :: Kd_x(6)     ! The extra diffusivity of salinity at the interfaces [m2 s-1]
  real :: anom_exp(5) ! The expected change of the salinity by the extra diffusivity [ppt]
  real :: anom        ! The anomaly of the change of the salinity of layer 1 [ppt]
  real :: c1          ! The ratio of the salinity and temperature contrasts of the top two layers [ppt degC-1]
  real :: Rrho        ! The density ratio of the top two layers [nondim]
  real :: Kd_dd       ! The salt finger diffusivity of salinity [m2 s-1]
  real :: dT_geo      ! The expected warming of the bottom layer by the geothermal heat [degC]
  integer :: k, is, js

  call begin(fx, c, "dia_lay_ddiff_geo", lay_params([character(len=60) :: 'DOUBLE_DIFFUSION = True', &
             'DO_GEOTHERMAL = True', 'GEOTHERMAL_SCALE = 0.1']), ALE=.false.)
  call lean_fluxes(fx, c)
  call set_layered_state(fx, c, 0)
  call set_layer_T(fx, c, 1, T_lay + 10.0)
  is = fx%G%isc ; js = fx%G%jsc
  do k=1,5
    T0(k) = c%T(is,js,k) * fx%US%C_to_degC ; S0(k) = c%S(is,js,k) * fx%US%S_to_ppt ; h_m(k) = layer_m
  enddo
  call check_real_array(error, S0(1:2), [5.0, 3.125], thr=1.0e-12, more="the salinities of the top layers [ppt]")
  c1 = (S0(1) - S0(2)) / (T0(1) - T0(2))
  Rrho = (0.2 * (T0(1) - T0(2))) / (0.8 * (S0(1) - S0(2)))
  Kd_dd = 1.0e-4 * ((1.0 - (Rrho - 1.0) / 0.9) * (1.0 - (Rrho - 1.0) / 0.9)) * (1.0 - (Rrho - 1.0) / 0.9)
  Kd_x(:) = 0.0 ; Kd_x(2) = 0.3 * Kd_dd
  anom_exp(:) = implicit_diffusion(h_m, Kd_x, dt_s, S0) - S0(:)
  heat0 = col_heat(fx, c, is, js) ; salt0 = col_salt(fx, c, is, js)
  call step(fx, c)
  call check_real(error, col_heat(fx, c, is, js) - heat0, 0.1 * dt_s, thr=1.0e-7 * 0.1 * dt_s, &
                  more="the column gains the geothermal flux times the time step [J m-2]")
  call check_real(error, col_salt(fx, c, is, js), salt0, thr=1.0e-10*abs(salt0), more="salt is conserved [ppt m]")
  anom = (c%S(is,js,1) * fx%US%S_to_ppt - S0(1)) - c1 * (c%T(is,js,1) * fx%US%C_to_degC - T0(1))
  call check_real(error, anom, anom_exp(1), thr=1.0e-4 * abs(anom_exp(1)), &
                  more="salt fingers diffuse the salinity of the top layer by the extra salt diffusivity [ppt]")
  call check(error, c%S(is,js,2) * fx%US%S_to_ppt > S0(2), .true., more="the salinity of layer 2 rises")
  dT_geo = (0.1 * dt_s / (rho0_mks(fx) * Cp_mks)) / layer_m
  call check_real(error, c%T(is,js,5) * fx%US%C_to_degC - T0(5), dT_geo, thr=1.0e-4 * dT_geo, &
                  more="the geothermal heat warms the bottom layer in place [degC]")
  call check_uniform(error, fx, c, "layered salt fingers and geothermal heating")
  call finish(fx, c)
end subroutine test_ddiff_geothermal

!> Geothermal heating of a layered column with a bulk mixed layer, whose single buffer layer is lighter than the
!! interior layers.  The bottom layer is at its target density, so geothermal_entraining heats none of it in place,
!! and moves the water that it heats into layer 4, heated just enough to reach the target density of layer 4.  With
!! the linear equation of state, dRho/dT = -0.2 kg m-3 degC-1, and the densities of layers 4 and 5 differ by
!! 0.5 kg m-3, so the heat of the flux times the time step, Q = 0.1 W m-2 x dt / (rho0 Cp) [degC m], warms a thickness
!! of 0.2 Q / 0.5 = 0.4 Q by 2.5 degC, and that thickness moves from layer 5 to layer 4.  Layer 5 keeps its
!! temperature and salinity, and layer 4 gets the heat and salt of the water it gains, which keeps it at its target
!! density.  The column heat rises by the flux times the time step.  The bulk mixed layer only has a wind, which
!! mixes the mixed and buffer layers, the background diffusivity is zero and the interior layers are at their target
!! densities, so nothing else changes layers 4 and 5.
subroutine test_geothermal_isopycnal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dia_case), target :: c ! The state and structures of the test
  real :: heat0, salt0, depth0 ! The initial heat [J m-2], salt [ppt m] and depth [m] of the column
  real :: T0(5), S0(5) ! The initial temperatures [degC] and salinities [ppt]
  real :: Q      ! The geothermal heat of the step divided by rho0 Cp [degC m]
  real :: h_tr   ! The thickness that moves from layer 5 to layer 4 [m]
  real :: T4_exp, S4_exp ! The expected temperature [degC] and salinity [ppt] of layer 4
  integer :: k, is, js

  call begin(fx, c, "dia_lay_geo_iso", lay_params([character(len=60) :: 'DO_GEOTHERMAL = True', &
             'GEOTHERMAL_SCALE = 0.1', 'BULK_RI_ML = 0.05']), ALE=.false., nkml=1)
  call check(error, c%CS%use_bulkmixedlayer, .true., more="the bulk mixed layer is used")
  call set_layered_state(fx, c, 2)
  is = fx%G%isc ; js = fx%G%jsc
  c%fluxes%ustar(:,:) = 0.01 * (fx%US%m_to_Z * fx%US%T_to_s)
  do k=1,5 ; T0(k) = c%T(is,js,k) * fx%US%C_to_degC ; S0(k) = c%S(is,js,k) * fx%US%S_to_ppt ; enddo
  heat0 = col_heat(fx, c, is, js) ; salt0 = col_salt(fx, c, is, js) ; depth0 = col_depth(fx, c, is, js)
  call step(fx, c)
  Q = 0.1 * dt_s / (rho0_mks(fx) * Cp_mks)
  h_tr = (0.2 * Q) / 0.5
  T4_exp = (layer_m * T0(4) + (h_tr * T0(5) + Q)) / (layer_m + h_tr)
  S4_exp = (layer_m * S0(4) + h_tr * S0(5)) / (layer_m + h_tr)
  call check_real(error, col_heat(fx, c, is, js) - heat0, 0.1 * dt_s, thr=1.0e-7 * 0.1 * dt_s, &
                  more="the column gains the geothermal flux times the time step [J m-2]")
  call check_real(error, col_salt(fx, c, is, js), salt0, thr=1.0e-12*abs(salt0), more="salt is conserved [ppt m]")
  call check_real(error, col_depth(fx, c, is, js), depth0, thr=1.0e-12*depth0, more="depth is conserved [m]")
  call check_real(error, c%h(is,js,5) * fx%GV%H_to_m, layer_m - h_tr, thr=1.0e-6 * h_tr, &
                  more="the bottom layer loses the heated water [m]")
  call check_real(error, c%h(is,js,4) * fx%GV%H_to_m, layer_m + h_tr, thr=1.0e-6 * h_tr, &
                  more="layer 4 gains the heated water [m]")
  call check_real_array(error, [c%T(is,js,5) * fx%US%C_to_degC, c%S(is,js,5) * fx%US%S_to_ppt], [T0(5), S0(5)], &
                        thr=0.0, more="the bottom layer keeps its temperature and salinity")
  call check_real(error, c%T(is,js,4) * fx%US%C_to_degC, T4_exp, thr=1.0e-6 * (T4_exp - T0(4)), &
                  more="layer 4 gets the heat of the water it gains and of the flux [degC]")
  call check_real(error, c%S(is,js,4) * fx%US%S_to_ppt, S4_exp, thr=1.0e-6 * (S4_exp - S0(4)), &
                  more="layer 4 gets the salt of the water it gains [ppt]")
  call check_real(error, layer_rho(fx, c, 4), fx%GV%Rlay(4) * fx%US%R_to_kg_m3, thr=1.0e-10, &
                  more="layer 4 stays at its target density [kg m-3]")
  call check_uniform(error, fx, c, "isopycnal geothermal heating")
  call finish(fx, c)
end subroutine test_geothermal_isopycnal

end module MOM_diabatic_layered_tests
