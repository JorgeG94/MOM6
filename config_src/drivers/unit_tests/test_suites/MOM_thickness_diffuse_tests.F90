! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the isopycnal height (Gent and McWilliams) diffusion: the diffusivities, the streamfunction and the
!! layer thickness and transport updates.
!!
!! The tests run on the shared grid of the test fixture, which a driver sets to a 6 x 6 x 5 Cartesian beta-plane with
!! 100 km cells and 3 halo points that is periodic in x and has walls to the north and south.  The layers are 200 m
!! thick before they are perturbed.  The interface heights are perturbed by a pattern that is a cosine in x (with
!! a period of the six cells of the domain, so that the halos are periodic copies) plus a cosine in y that has zero
!! gradient at the walls, and the cells that are outside of the walls have the minimum layer thickness, as land has
!! in the model.  The densities of the layers can vary along the layers as a cosine in x and as a cosine in y.  A
!! test can change the interface heights and densities of the state (for example to put a step in the bottom) before
!! the thicknesses and temperatures are set from them.  Expected values are calculated in MKS units from the formulas
!! that are documented in the module and are compared with results that are converted to MKS units, so that a run
!! with dimensional rescaling tests dimensional consistency.  Where the interface slopes are known, the expected
!! transports follow from the streamfunction, psi(K) = -KhTh * dy * slope(K) for the interfaces K=2 to nz and 0 at
!! the surface and bottom, with the layer transports uhD(k) = psi(k) - psi(k+1).  As the divergence of this transport
!! is exactly the diffusion of each interface height (for slopes of interface heights), the thickness changes are
!! also known in closed form, and the diffusion conserves volume and decreases the variance of the interface heights.
!! For a state with an equation of state, the slope of the density surfaces at an interface is found from the
!! density gradients along the two layers around it and the vertical density gradient of the two columns, which are
!! weighted with the harmonic means of the thicknesses as documented in the module, and steep slopes are tapered
!! toward a streamfunction that goes linearly to 0 at the surface (see expected_sfn).
module MOM_thickness_diffuse_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_EOS, only : EOS_type, EOS_init, calculate_density_derivs, calculate_density_second_derivs
use MOM_lateral_mixing_coeffs, only : VarMix_CS, VarMix_init, VarMix_end, calc_slope_functions
use MOM_lateral_mixing_coeffs, only : calc_resoln_function, calc_depth_function
use MOM_MEKE_types, only : MEKE_type
use MOM_open_boundary, only : ocean_OBC_type
use MOM_stochastics, only : stochastic_CS
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, nc_check, remove_file
use MOM_time_manager, only : set_time
use netcdf, only : nf90_create, nf90_def_dim, nf90_def_var, nf90_put_att, nf90_enddef, nf90_put_var, nf90_close
use netcdf, only : nf90_open, nf90_inq_varid, nf90_inquire_variable, nf90_inquire_dimension, nf90_get_var
use netcdf, only : NF90_CLOBBER, NF90_DOUBLE, NF90_NOWRITE, NF90_NOERR
use MOM_thickness_diffuse, only : thickness_diffuse, thickness_diffuse_init, thickness_diffuse_end
use MOM_thickness_diffuse, only : thickness_diffuse_get_KH, thickness_diffuse_CS, streamfn_solver
use MOM_variables, only : thermo_var_ptrs, cont_diag_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests, collect_nonbous_tests
public :: collect_fgnv_cmin_tests, collect_src_alt_layered_tests

real, parameter :: dz_m = 200.0      !< The unperturbed thickness of each layer [m]
real, parameter :: depth_m = 1000.0  !< The depth of the flat bottom of the fixture grid [m]
real, parameter :: rho_top = 1025.0  !< The density of the top layer, before any horizontal variations [kg m-3]
real, parameter :: drho_step(4) = [1.0, 0.5, 2.0, 1.5] !< The density steps below the interfaces K=2 to 5 [kg m-3]
real, parameter :: pi = 4.0 * atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: dt_s = 1000.0     !< The time step of the tests [s]
real, parameter :: no_taper = 1000.0 !< The KHTH_SLOPE_MAX of most tests, which is so large that the slope taper
                                     !! changes the streamfunction by a relative amount of less than 1e-15 [nondim]
integer, parameter :: post_secs = 172800 !< The time in seconds at the end of the averaging interval of the posted
                                     !! diagnostics, the end of the first output interval of the diag_table [s]
character(len=60), parameter :: eos_lines(4) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8' ] !< The parameters of the linear equation of
                       !! state, in which the density of a layer is 1000 - 0.2 T + 0.8 S [kg m-3]

!> The model state, the control structures and the perturbation of a test
type :: gm_state
  type(EOS_type) :: EOS                    !< The equation of state
  type(thermo_var_ptrs) :: tv              !< The thermodynamic state
  type(MEKE_type) :: MEKE                  !< The MEKE variables
  type(VarMix_CS) :: VM                    !< The variable mixing control structure
  type(thickness_diffuse_CS) :: CS         !< The thickness diffusion control structure
  type(cont_diag_ptrs) :: CDp              !< The continuity equation diagnostics
  type(stochastic_CS) :: STOCH             !< The stochastic physics control structure
  real, allocatable :: T(:,:,:)            !< Temperature [C ~> degC]
  real, allocatable :: S(:,:,:)            !< Salinity [S ~> ppt]
  real, allocatable :: h(:,:,:)            !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: h0(:,:,:)           !< The layer thicknesses before the diffusion [H ~> m or kg m-2]
  real, allocatable :: uhtr(:,:,:)         !< Accumulated zonal mass transport [L2 H ~> m3 or kg]
  real, allocatable :: vhtr(:,:,:)         !< Accumulated meridional mass transport [L2 H ~> m3 or kg]
  real, allocatable :: u(:,:,:)            !< Zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)            !< Meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: eta(:,:,:)          !< The heights of the interfaces of the state [m]
  real, allocatable :: rho(:,:,:)          !< The densities of the layers of the state [kg m-3]
  real :: amp(4) = 0.0                     !< The amplitudes of the perturbations of the interfaces K=2 to 5 [m]
  real :: ramp = 0.0                       !< The amplitude of the zonal density variation of all layers [kg m-3]
  real :: rampy = 0.0                      !< The amplitude of the meridional density variation of all layers
                                           !! [kg m-3]
  integer :: mode = 1                      !< The pattern of the perturbations, 1 for the cosines in x and y,
                                           !! 2 for a checkerboard and 3 for a cosine in x alone
  real :: uh_conv                          !< The factor that converts transports to MKS units [m3 s-1 H-1 L-2 T]
end type gm_state

contains

!> Collect the tests of the isopycnal height diffusion
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("no diffusion when it is off or the diffusivity is zero", test_off), &
    new_unittest("flat isopycnals have no transport", test_flat), &
    new_unittest("layered interface diffusion, conservation and energy", test_layered), &
    new_unittest("transport is linear in the diffusivity", test_linear), &
    new_unittest("diffusivity read from a file", test_read_khth), &
    new_unittest("return flow of the surface layers", test_nkml), &
    new_unittest("stratified density gradients along flat layers", test_eos_gradient), &
    new_unittest("stratified sloped interfaces with uniform layers", test_eos_slopes), &
    new_unittest("uneven layers, gradients in x and y and the slope taper", test_eos_uneven), &
    new_unittest("no flow below the bottom of the receiving column", test_bottom_step), &
    new_unittest("interface height diffusivity KH_ETA", test_kh_eta), &
    new_unittest("diffusivity limits", test_kh_limits), &
    new_unittest("transport limiter keeps thicknesses positive", test_limiter), &
    new_unittest("Visbeck, resolution and depth scaled diffusivity", test_varmix_kh), &
    new_unittest("vertical structure of the diffusivity", test_struct), &
    new_unittest("stored slopes", test_stored_slopes), &
    new_unittest("MEKE diffusivity and the diffusivity for MEKE", test_meke), &
    new_unittest("QG Leith diffusivity", test_qg_leith), &
    new_unittest("GEOMETRIC MEKE diffusivity", test_geometric), &
    new_unittest("FGNV streamfunction", test_fgnv), &
    new_unittest("tridiagonal solver of the FGNV streamfunction", test_solver), &
    new_unittest("detangling of jagged layers", test_detangle), &
    new_unittest("GM energy source and its alternate form", test_gm_src), &
    new_unittest("SKEB GM work", test_skeb), &
    new_unittest("Stanley parameterization", test_stanley), &
    new_unittest("debugging checksums do not change results", test_debug) ]
end subroutine collect_tests

!> Collect the test that has to be run with a non-Boussinesq model
subroutine collect_nonbous_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("non-Boussinesq mass transports", test_nonbous) ]
end subroutine collect_nonbous_tests

!> Collect the test of the diagnostics, which has to be run by a driver that requests the diagnostics
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics are registered, posted and do not change the results", test_diagnostics) ]
end subroutine collect_diag_tests

!> Collect the test of the minimum wave speed of the FGNV streamfunction, which fails on purpose until the known
!! bug #330 is fixed
subroutine collect_fgnv_cmin_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("FGNV_C_MIN sets the minimum wave speed (bug #330)", test_fgnv_cmin) ]
end subroutine collect_fgnv_cmin_tests

!> Collect the test of the alternate form of the GM energy source in a layered model, which fails on purpose until
!! the known bug #331 is fixed
subroutine collect_src_alt_layered_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("MEKE_GM_SRC_ALT gives a source without an equation of state (bug #331)", &
                         test_src_alt_layered) ]
end subroutine collect_src_alt_layered_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> The text of an integer
function int_str(n) result(s)
  integer, intent(in) :: n !< The integer
  character(len=:), allocatable :: s !< Its text
  character(len=16) :: buf

  write(buf, '(i0)') n
  s = trim(buf)
end function int_str

!> The text of a real number as a parameter value
function real_str(x) result(s)
  real, intent(in) :: x !< The number [nondim]
  character(len=:), allocatable :: s !< Its text
  character(len=32) :: buf

  write(buf, '(es16.8)') x
  s = trim(adjustl(buf))
end function real_str

!> A parameter line that sets a logical parameter
function flag(name, on) result(line)
  character(len=*), intent(in) :: name !< The name of the parameter
  logical,          intent(in) :: on   !< The value of the parameter
  character(len=60) :: line !< The line of MOM_input text

  line = trim(name)//merge(" = True ", " = False", on)
end function flag

!> The parameter lines that every test uses, which set the diffusivity and make the diffusion exact: no smoothing
!! of T and S into thin layers and, unless slope_max is given, a slope taper that has no effect
function std_lines(khth, extra, slope_max) result(lines)
  real,             intent(in) :: khth     !< The background diffusivity KHTH [m2 s-1]
  character(len=*), intent(in) :: extra(:) !< Further parameter lines
  real,   optional, intent(in) :: slope_max !< The KHTH_SLOPE_MAX to use, no_taper by default [nondim]
  character(len=60), allocatable :: lines(:) !< The lines of MOM_input text
  real :: smax ! The slope beyond which the slopes are tapered [nondim]

  smax = no_taper ; if (present(slope_max)) smax = slope_max
  lines = [ character(len=60) :: 'THICKNESSDIFFUSE = True', 'KD_SMOOTH = 0.0', 'KHTH_SLOPE_MAX = '//real_str(smax), &
            'KHTH = '//real_str(khth), extra ]
end function std_lines

!> The pattern of the perturbations at a tracer point [nondim]
real function pattern(fx, st, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(gm_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the tracer point
  integer,                 intent(in) :: j  !< The j-index of the tracer point
  integer :: ni, nj

  ni = fx%G%iec - fx%G%isc + 1 ; nj = fx%G%jec - fx%G%jsc + 1
  select case (st%mode)
    case (2) ; pattern = cos(pi*real(i - fx%G%isc)) * cos(pi*real(j - fx%G%jsc))
    case (3) ; pattern = cos(2.0*pi*real(i - fx%G%isc)/real(ni))
    case default
      pattern = cos(2.0*pi*real(i - fx%G%isc)/real(ni)) + 0.7*cos(pi*(real(j - fx%G%jsc) + 0.5)/real(nj))
  end select
end function pattern

!> The density of a layer, without the horizontal variations, in kg m-3 (in a model that is not Boussinesq, the
!! density of the layer coordinate, with which a model without an equation of state finds the layer heights)
real function rho_layer(fx, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: k  !< The layer index

  if (fx%GV%Boussinesq) then
    rho_layer = rho_top + sum(drho_step(1:k-1))
  else
    ! A model that is not Boussinesq and has no equation of state takes the heights of the layers from the
    ! prescribed layer densities
    rho_layer = fx%GV%Rlay(k) * fx%US%R_to_kg_m3
  endif
end function rho_layer

!> The height of interface K in a column in meters
real function eta_m(fx, st, K, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(gm_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: K  !< The interface index
  integer,                 intent(in) :: i  !< The i-index of the tracer point
  integer,                 intent(in) :: j  !< The j-index of the tracer point

  eta_m = st%eta(i,j,K)
end function eta_m

!> Allocate the state and fill it with layers whose interfaces are perturbed and whose density varies in x and y,
!! with the thinnest layers (the minimum thickness) outside of the walls.
subroutine set_state(fx, st, amp, ramp, mode, eos, rampy)
  type(test_fixture_type), intent(inout) :: fx   !< The model setup
  type(gm_state), target,  intent(inout) :: st   !< The state, which is allocated here
  real,                    intent(in)    :: amp(4) !< The amplitudes of the interface perturbations [m]
  real,                    intent(in)    :: ramp !< The amplitude of the zonal density variation [kg m-3]
  integer,                 intent(in)    :: mode !< The pattern of the perturbations
  logical,                 intent(in)    :: eos  !< If true, the thermodynamics have an equation of state
  real,          optional, intent(in)    :: rampy !< The amplitude of the meridional density variation [kg m-3]
  integer :: i, j, k, isd, ied, jsd, jed, nz, ni, nj

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  ni = fx%G%iec - fx%G%isc + 1 ; nj = fx%G%jec - fx%G%jsc + 1
  ! Release anything that a previous case left in the state
  if (allocated(st%T)) deallocate(st%T, st%S, st%h, st%h0, st%uhtr, st%vhtr, st%u, st%v, st%eta, st%rho)
  if (allocated(st%MEKE%GM_src)) deallocate(st%MEKE%GM_src)
  if (allocated(st%MEKE%Kh)) deallocate(st%MEKE%Kh)
  if (allocated(st%MEKE%Kh_diff)) deallocate(st%MEKE%Kh_diff)
  if (allocated(st%MEKE%MEKE)) deallocate(st%MEKE%MEKE)
  if (allocated(st%MEKE%Rd_dx_h)) deallocate(st%MEKE%Rd_dx_h)
  if (allocated(st%MEKE%Le)) deallocate(st%MEKE%Le)
  if (allocated(st%STOCH%skeb_diss)) deallocate(st%STOCH%skeb_diss)
  if (allocated(st%tv%SpV_avg)) deallocate(st%tv%SpV_avg)
  nullify(st%tv%p_surf)
  nullify(st%CDp%uhGM, st%CDp%vhGM, st%tv%varT)
  st%MEKE%KhTh_fac = 1.0
  ! The shared vertical grid does not have a maximum depth.
  fx%GV%max_depth = depth_m * fx%US%m_to_Z
  st%amp = amp ; st%ramp = ramp ; st%mode = mode
  st%rampy = 0.0 ; if (present(rampy)) st%rampy = rampy
  if (fx%GV%Boussinesq) then
    st%uh_conv = fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T
  else
    st%uh_conv = fx%GV%H_to_kg_m2 * fx%US%L_to_m**2 * fx%US%s_to_T
  endif
  allocate(st%T(isd:ied,jsd:jed,nz), st%S(isd:ied,jsd:jed,nz), st%h(isd:ied,jsd:jed,nz))
  allocate(st%eta(isd:ied,jsd:jed,nz+1), st%rho(isd:ied,jsd:jed,nz))
  allocate(st%uhtr(fx%G%IsdB:fx%G%IedB,jsd:jed,nz), source=0.0)
  allocate(st%vhtr(isd:ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  allocate(st%u(fx%G%IsdB:fx%G%IedB,jsd:jed,nz), source=0.0)
  allocate(st%v(isd:ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  do j=jsd,jed ; do i=isd,ied
    do k=1,nz+1
      st%eta(i,j,k) = -dz_m * real(k-1)
      if ((k >= 2) .and. (k <= nz)) st%eta(i,j,k) = st%eta(i,j,k) + st%amp(k-1) * pattern(fx, st, i, j)
    enddo
    do k=1,nz
      st%rho(i,j,k) = rho_layer(fx, k) + st%ramp * cos(2.0*pi*real(i - fx%G%isc)/real(ni)) + &
                      st%rampy * cos(pi*(real(j - fx%G%jsc) + 0.5)/real(nj))
    enddo
  enddo ; enddo
  if (.not.fx%GV%Boussinesq) then
    ! The specific volumes are set with the thicknesses in apply_state.
    allocate(st%tv%SpV_avg(isd:ied,jsd:jed,nz))
    st%tv%valid_SpV_halo = min(fx%G%ied - fx%G%iec, fx%G%jed - fx%G%jec)
  endif
  nullify(st%tv%eqn_of_state, st%tv%T, st%tv%S)
  if (eos) then
    call EOS_init(fx%PF, st%EOS, fx%US)
    st%tv%eqn_of_state => st%EOS
    st%tv%T => st%T ; st%tv%S => st%S
  endif
  call apply_state(fx, st)
end subroutine set_state

!> Set the bottom depth, the layer thicknesses and the temperatures of the model from the interface heights and
!! densities of the state, with the thinnest layers (the minimum thickness) outside of the walls.  In a model that
!! is not Boussinesq, the thicknesses are the masses of the layers, with their densities, and the specific volumes
!! are the inverse of the densities, so that the interface heights that the model finds from the thicknesses, with
!! the equation of state or with the specific volumes, are those of the state.  A test that changes st%eta or st%rho
!! after the setup calls this again.
subroutine apply_state(fx, st)
  type(test_fixture_type), intent(inout) :: fx   !< The model setup
  type(gm_state),          intent(inout) :: st   !< The state
  integer :: i, j, k

  ! The shared grid has no bathymetry in the halo rows to the north and south.
  fx%G%bathyT(:,:) = -st%eta(:,:,fx%GV%ke+1) * fx%US%m_to_Z
  st%S(:,:,:) = 35.0 * fx%US%ppt_to_S
  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    if ((j < fx%G%jsc) .or. (j > fx%G%jec)) then
      st%h(i,j,k) = fx%GV%Angstrom_H
    elseif (fx%GV%Boussinesq) then
      st%h(i,j,k) = (st%eta(i,j,k) - st%eta(i,j,k+1)) * fx%GV%m_to_H
    else
      ! The thickness is the mass per unit area, which is the density times the height of the layer
      st%h(i,j,k) = (st%rho(i,j,k) * (st%eta(i,j,k) - st%eta(i,j,k+1))) / fx%GV%H_to_kg_m2
    endif
    ! The linear equation of state is rho = 1000 - 0.2 T + 0.8 S, with S = 35 ppt, so T = (1028 - rho) / 0.2.
    st%T(i,j,k) = ((1028.0 - st%rho(i,j,k)) / 0.2) * fx%US%degC_to_C
    if (allocated(st%tv%SpV_avg)) st%tv%SpV_avg(i,j,k) = 1.0 / (st%rho(i,j,k) * fx%US%kg_m3_to_R)
  enddo ; enddo ; enddo
  st%h0 = st%h
end subroutine apply_state

!> Set up the fixture, the state and the control structures of a test.  A state with an equation of state uses
!! the linear one of eos_lines, unless eqn_of_state names another, in which case the test sets the temperatures and
!! salinities itself.
subroutine setup(fx, st, name, lines, amp, ramp, mode, eos, rampy, eqn_of_state)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(gm_state), target,  intent(inout) :: st   !< The state and control structures
  character(len=*),        intent(in)    :: name !< The name of the test
  character(len=*),        intent(in)    :: lines(:) !< The parameter lines of the test
  real,                    intent(in)    :: amp(4) !< The amplitudes of the interface perturbations [m]
  real,                    intent(in)    :: ramp !< The amplitude of the zonal density variation [kg m-3]
  integer,                 intent(in)    :: mode !< The pattern of the perturbations
  logical,                 intent(in)    :: eos  !< If true, the thermodynamics have an equation of state
  real,          optional, intent(in)    :: rampy !< The amplitude of the meridional density variation [kg m-3]
  character(len=*), optional, intent(in) :: eqn_of_state !< The EQN_OF_STATE to use instead of the linear one

  if (.not.eos) then
    call test_fixture_init(fx, name, lines)
  elseif (present(eqn_of_state)) then
    call test_fixture_init(fx, name, ([ character(len=60) :: 'EQN_OF_STATE = "'//trim(eqn_of_state)//'"', lines ]))
  else
    call test_fixture_init(fx, name, ([ character(len=60) :: eos_lines, lines ]))
  endif
  call set_state(fx, st, amp, ramp, mode, eos, rampy)
  call VarMix_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%VM)
  call thickness_diffuse_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CDp, st%CS)
  ! The initialization allocates these if their diagnostics are requested
  if (.not.associated(st%CDp%uhGM)) allocate(st%CDp%uhGM(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  if (.not.associated(st%CDp%vhGM)) allocate(st%CDp%vhGM(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
  st%STOCH%skeb_use_gm = .false. ; st%STOCH%skeb_gm_coef = 0.0
end subroutine setup

!> Release the control structures of a test
subroutine finish(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(gm_state),          intent(inout) :: st !< The state and control structures

  call thickness_diffuse_end(st%CS, st%CDp)
  ! The end routine does not release the diffusivities of the interface heights
  if (allocated(st%CS%Kh_eta_u)) deallocate(st%CS%Kh_eta_u)
  if (allocated(st%CS%Kh_eta_v)) deallocate(st%CS%Kh_eta_v)
  call VarMix_end(st%VM)
  call test_fixture_end(fx)
end subroutine finish

!> Apply the thickness diffusion once with the time step of the tests
subroutine run_gm(fx, st)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(gm_state),          intent(inout) :: st !< The state and control structures

  call thickness_diffuse(st%h, st%uhtr, st%vhtr, st%tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%MEKE, st%VM, &
                         st%CDp, st%CS, st%STOCH, st%u, st%v)
end subroutine run_gm

!> Fill the arrays that the variable mixing calculations need and calculate them
subroutine run_varmix(fx, st)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(gm_state),          intent(inout) :: st !< The state and control structures
  type(ocean_OBC_type), pointer :: OBC => NULL()

  call calc_resoln_function(st%h, st%tv, fx%G, fx%GV, fx%US, st%VM, st%MEKE, OBC, dt_s*fx%US%s_to_T)
  call calc_slope_functions(st%h, st%tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, st%VM, OBC)
  call calc_depth_function(fx%G, st%VM)
end subroutine run_varmix

!> The density jump across interface K, in kg m-3, which is the same in every column of the states of the tests
real function drho_at(fx, st, K, eos)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  type(gm_state),          intent(in) :: st  !< The state
  integer,                 intent(in) :: K   !< The interface index
  logical,                 intent(in) :: eos !< If true, the state has an equation of state
  if (eos) then
    drho_at = rho_layer(fx, K) - rho_layer(fx, K-1)
  else
    drho_at = (fx%GV%Rlay(K) - fx%GV%Rlay(K-1)) * fx%US%R_to_kg_m3
  endif
end function drho_at

!> The expected streamfunction at the interfaces of a face of a state with an equation of state, in m3 s-1, from
!! the formulas that the module documents.  The faces are those of u points (dir = 1, face (I,j) between columns a =
!! (i,j) and b = (i+1,j)) or v points (dir = 2, face (i,J) between a = (i,j) and b = (i,j+1)), and the walls have no
!! streamfunction.  From the bottom up, at each interior interface K:
!!  - the vertical density gradient is the mean of drho/dz across the interface in the two columns, weighted by the
!!    harmonic mean of the heights of the two layers around the interface in each column,
!!  - the density gradient along geopotentials is the mean of the gradients along the two layers around the
!!    interface, each weighted by the harmonic mean of its heights at the two sides, minus the vertical
!!    gradient times the slope of the interface, and the slope of the density surfaces is this gradient divided by
!!    the magnitude of the gradient, so that it is between -1 and 1,
!!  - the streamfunction is psi = -Kh * (face length) * slope, but the flow below the interface may not go below the
!!    bottom of the receiving column: it is zero if the interface is below that bottom in the column that the flow
!!    comes from, and is reduced in proportion to the part of the layer below the interface that is above it if the
!!    bottom of the receiving column cuts that layer,
!!  - steep slopes are tapered toward the "safe" streamfunction, psi_safe = psi(K+1) * (1 - h(k) / D(k)), which
!!    goes linearly to 0 at the surface, with h(k) and D(k) the height of the layer below the interface and the
!!    depth of its bottom in the column that the flow below the interface comes from (b if psi(K+1) > 0, a if not):
!!    psi(K) = (psi + r psi_safe) / (1 + r), where r = (slope / slope_max)**2.
!! The counts of the faces and interfaces at which the bottom of the receiving column stops or reduces the flow are
!! added to n_zero and n_cut, in their first element for a flow below the interface from a to b and in their second
!! for a flow from b to a.
subroutine expected_sfn(fx, st, Kh, slope_max, dir, I, j, psi, n_zero, n_cut)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  type(gm_state),          intent(in) :: st  !< The state
  real,                    intent(in) :: Kh  !< The diffusivity [m2 s-1]
  real,                    intent(in) :: slope_max !< The slope of the taper, KHTH_SLOPE_MAX [nondim]
  integer,                 intent(in) :: dir !< 1 for a u face, 2 for a v face
  integer,                 intent(in) :: I   !< The i-index of the face
  integer,                 intent(in) :: j   !< The j-index of the face
  real,                    intent(out) :: psi(:) !< The streamfunction at the interfaces 1 to nz+1 [m3 s-1]
  integer,       optional, intent(inout) :: n_zero(2) !< The counts of interfaces whose flow the bottom stops
  integer,       optional, intent(inout) :: n_cut(2)  !< The counts of interfaces whose flow the bottom reduces
  real :: ea(fx%GV%ke+1), eb(fx%GV%ke+1) ! The interface heights in the two columns [m]
  real :: ra(fx%GV%ke), rb(fx%GV%ke)     ! The layer densities in the two columns [kg m-3]
  real :: dxm, dym       ! The distance across the face and the length of the face [m]
  real :: hLu, hLd, hRu, hRd ! The heights of the layers above and below the interface in columns a and b [m]
  real :: wL, wR, wA, wB ! The weights of the two columns and of the layers above and below [m]
  real :: drdz, drdx     ! The vertical and horizontal density gradients [kg m-4]
  real :: slope, r       ! The slope of the density surfaces and its squared ratio to slope_max [nondim]
  real :: sfn            ! The streamfunction before the taper [m3 s-1]
  real :: safe, hfrac    ! The safe streamfunction [m3 s-1] and the fraction of the column in the layer [nondim]
  integer :: ib, jb, K, nz

  nz = fx%GV%ke
  psi(:) = 0.0
  if (dir == 1) then
    ib = I + 1 ; jb = j
    dxm = fx%G%dxCu(I,j) * fx%US%L_to_m ; dym = fx%G%dyCu(I,j) * fx%US%L_to_m
  else
    if ((j < fx%G%jsc) .or. (j >= fx%G%jec)) return
    ib = I ; jb = j + 1
    dxm = fx%G%dyCv(I,j) * fx%US%L_to_m ; dym = fx%G%dxCv(I,j) * fx%US%L_to_m
  endif
  ea(:) = st%eta(I,j,:) ; eb(:) = st%eta(ib,jb,:)
  ra(:) = st%rho(I,j,:) ; rb(:) = st%rho(ib,jb,:)
  do K=nz,2,-1
    hLu = ea(K-1) - ea(K) ; hLd = ea(K) - ea(K+1) ; hRu = eb(K-1) - eb(K) ; hRd = eb(K) - eb(K+1)
    ! The weights of the columns are the harmonic means of the heights of the layers around the interface.
    wL = 2.0 * hLu * hLd / (hLu + hLd) ; wR = 2.0 * hRu * hRd / (hRu + hRd)
    drdz = (wL * ((ra(K) - ra(K-1)) / (0.5*(hLu + hLd))) + wR * ((rb(K) - rb(K-1)) / (0.5*(hRu + hRd)))) / (wL + wR)
    ! The weights of the layers above and below are the harmonic means of their heights at the two sides.
    wA = 2.0 * hLu * hRu / (hLu + hRu) ; wB = 2.0 * hLd * hRd / (hLd + hRd)
    drdx = ((wA * (rb(K-1) - ra(K-1)) + wB * (rb(K) - ra(K))) / (wA + wB) - drdz * (ea(K) - eb(K))) / dxm
    slope = drdx / sqrt(drdx**2 + drdz**2)
    sfn = -Kh * dym * slope
    if (sfn > 0.0) then ! The flow below the interface goes from column a to column b.
      if (ea(K) < eb(nz+1)) then
        sfn = 0.0 ; if (present(n_zero)) n_zero(1) = n_zero(1) + 1
      elseif (eb(nz+1) > ea(K+1)) then
        sfn = sfn * (ea(K) - eb(nz+1)) / (ea(K) - ea(K+1)) ; if (present(n_cut)) n_cut(1) = n_cut(1) + 1
      endif
    elseif (sfn < 0.0) then
      if (eb(K) < ea(nz+1)) then
        sfn = 0.0 ; if (present(n_zero)) n_zero(2) = n_zero(2) + 1
      elseif (ea(nz+1) > eb(K+1)) then
        sfn = sfn * (eb(K) - ea(nz+1)) / (eb(K) - eb(K+1)) ; if (present(n_cut)) n_cut(2) = n_cut(2) + 1
      endif
    endif
    if (psi(K+1) > 0.0) then
      hfrac = (eb(K) - eb(K+1)) / (eb(1) - eb(K+1))
    else
      hfrac = (ea(K) - ea(K+1)) / (ea(1) - ea(K+1))
    endif
    safe = psi(K+1) * (1.0 - hfrac)
    r = (slope / slope_max)**2
    psi(K) = (sfn + r * safe) / (1.0 + r)
  enddo
end subroutine expected_sfn

!> The streamfunction at interface K of the face at u point (I,j), in m3 s-1, for a diffusivity of Kh [m2 s-1]: the
!! slope of the interface height for a layered state, or that of expected_sfn, without a taper, for a stratified
!! state.
real function sfn_u(fx, st, K, I, j, Kh, eos)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  type(gm_state),          intent(in) :: st  !< The state
  integer,                 intent(in) :: K   !< The interface index
  integer,                 intent(in) :: I   !< The u-point index
  integer,                 intent(in) :: j   !< The j-index
  real,                    intent(in) :: Kh  !< The diffusivity [m2 s-1]
  logical,                 intent(in) :: eos !< If true, the state has an equation of state
  real :: dxm, dym ! Grid spacings [m]
  real :: psi(fx%GV%ke+1) ! The streamfunction of the face [m3 s-1]

  sfn_u = 0.0
  if ((K < 2) .or. (K > fx%GV%ke)) return
  if (eos) then
    call expected_sfn(fx, st, Kh, no_taper, 1, I, j, psi)
    sfn_u = psi(K)
  else
    dxm = fx%G%dxCu(I,j) * fx%US%L_to_m ; dym = fx%G%dyCu(I,j) * fx%US%L_to_m
    sfn_u = -Kh * dym * (eta_m(fx, st, K, I+1, j) - eta_m(fx, st, K, I, j)) / dxm
  endif
end function sfn_u

!> The streamfunction at interface K of the face at v point (i,J), in m3 s-1, which is zero at the walls
real function sfn_v(fx, st, K, i, J, Kh, eos)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  type(gm_state),          intent(in) :: st  !< The state
  integer,                 intent(in) :: K   !< The interface index
  integer,                 intent(in) :: i   !< The i-index
  integer,                 intent(in) :: J   !< The v-point index
  real,                    intent(in) :: Kh  !< The diffusivity [m2 s-1]
  logical,                 intent(in) :: eos !< If true, the state has an equation of state
  real :: dxm, dym ! Grid spacings [m]
  real :: psi(fx%GV%ke+1) ! The streamfunction of the face [m3 s-1]

  sfn_v = 0.0
  if ((K < 2) .or. (K > fx%GV%ke)) return
  if ((J < fx%G%jsc) .or. (J >= fx%G%jec)) return
  if (eos) then
    call expected_sfn(fx, st, Kh, no_taper, 2, i, J, psi)
    sfn_v = psi(K)
  else
    dxm = fx%G%dxCv(i,J) * fx%US%L_to_m ; dym = fx%G%dyCv(i,J) * fx%US%L_to_m
    sfn_v = -Kh * dxm * (eta_m(fx, st, K, i, J+1) - eta_m(fx, st, K, i, J)) / dym
  endif
end function sfn_v

!> The largest difference between the diffusive transports of a run and their expectations from the streamfunction,
!! and the largest expected transport, both in m3 s-1.  A wall at the j-faces gives a streamfunction of zero.
subroutine flux_errors(fx, st, Kh, eos, err, scale)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  type(gm_state),          intent(in) :: st   !< The state, with the transports of the run in CDp
  real,                    intent(in)  :: Kh  !< The diffusivity [m2 s-1]
  logical,                 intent(in)  :: eos !< If true, the state has an equation of state
  real,                    intent(out) :: err !< The largest difference of the transports [m3 s-1]
  real,                    intent(out) :: scale !< The largest expected transport [m3 s-1]
  real :: want ! The expected transport [m3 s-1]
  integer :: i, j, k, I1, J1

  err = 0.0 ; scale = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do I1=fx%G%isc-1,fx%G%iec
    want = sfn_u(fx, st, k, I1, j, Kh, eos) - sfn_u(fx, st, k+1, I1, j, Kh, eos)
    err = max(err, abs(st%CDp%uhGM(I1,j,k)*st%uh_conv - want)) ; scale = max(scale, abs(want))
  enddo ; enddo ; enddo
  do k=1,fx%GV%ke ; do J1=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    want = sfn_v(fx, st, k, i, J1, Kh, eos) - sfn_v(fx, st, k+1, i, J1, Kh, eos)
    err = max(err, abs(st%CDp%vhGM(i,J1,k)*st%uh_conv - want)) ; scale = max(scale, abs(want))
  enddo ; enddo ; enddo
end subroutine flux_errors

!> The volume of each layer in the domain, in m3
function layer_volumes(fx, h) result(vol)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: h(fx%G%isd:,fx%G%jsd:,:) !< Layer thicknesses [H ~> m or kg m-2]
  real :: vol(fx%GV%ke) !< The volumes [m3]
  integer :: i, j, k

  vol(:) = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    vol(k) = vol(k) + (h(i,j,k)*merge(fx%GV%H_to_m, fx%GV%H_to_kg_m2, fx%GV%Boussinesq)) * &
                      (fx%G%areaT(i,j)*fx%US%L_to_m**2)
  enddo ; enddo ; enddo
end function layer_volumes

!> The height of interface K at a tracer point after the update, in meters, from the layer thicknesses
real function eta_from_h(fx, st, K, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(gm_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: K  !< The interface index
  integer,                 intent(in) :: i  !< The i-index
  integer,                 intent(in) :: j  !< The j-index
  integer :: k2

  eta_from_h = -depth_m
  do k2=fx%GV%ke,K,-1
    eta_from_h = eta_from_h + st%h(i,j,k2) * fx%GV%H_to_m
  enddo
end function eta_from_h

!> The largest error of the interface heights after one step of diffusion of the interfaces with diffusivity Kh, in
!! meters, and the largest change of an interface height, in meters.  The diffusion of the interface at an interior
!! tracer point is dt * Kh / dx**2 times the sum of the differences with its neighbors, but the walls give no
!! meridional flux, so the neighbors beyond them are not included.
subroutine eta_errors(fx, st, Kh, err, scale)
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  type(gm_state),          intent(in)  :: st    !< The state, after the step
  real,                    intent(in)  :: Kh    !< The diffusivity [m2 s-1]
  real,                    intent(out) :: err   !< The largest error of the interface heights [m]
  real,                    intent(out) :: scale !< The largest change of an interface height [m]
  real :: e0, de, want, c ! The initial height [m], the sum of the neighbor differences [m], the expected change [m],
                          ! and the diffusion number dt Kh / dx**2 [nondim]
  integer :: i, j, K

  err = 0.0 ; scale = 0.0
  do K=2,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    e0 = eta_m(fx, st, K, i, j)
    de = (eta_m(fx, st, K, i+1, j) - e0) + (eta_m(fx, st, K, i-1, j) - e0)
    if (j < fx%G%jec) de = de + (eta_m(fx, st, K, i, j+1) - e0)
    if (j > fx%G%jsc) de = de + (eta_m(fx, st, K, i, j-1) - e0)
    c = (dt_s * Kh) / ((fx%G%dxT(i,j)*fx%US%L_to_m)**2)
    want = c * de
    err = max(err, abs((eta_from_h(fx, st, K, i, j) - e0) - want)) ; scale = max(scale, abs(want))
  enddo ; enddo ; enddo
end subroutine eta_errors

! ----------------------------------------------------------------------------------------------------------------
!  Tests
! ----------------------------------------------------------------------------------------------------------------

!> Check that nothing changes when the diffusion is off or there is no diffusivity
subroutine test_off(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  integer :: ic

  do ic=1,2
    if (ic == 1) call setup(fx, st, "gm_off", [character(len=60) :: 'THICKNESSDIFFUSE = False', 'KHTH = 500.0'], &
                            [2.0, 2.0, 2.0, 2.0], 0.0, 1, .false.)
    if (ic == 2) call setup(fx, st, "gm_zero", [character(len=60) :: 'THICKNESSDIFFUSE = True', 'KHTH = 0.0'], &
                            [2.0, 2.0, 2.0, 2.0], 0.0, 1, .false.)
    st%uhtr(:,:,:) = 3.0 ; st%vhtr(:,:,:) = 4.0
    call run_gm(fx, st)
    call check(error, st%CS%initialized, .true., more="the control structure is initialized")
    call check_real(error, maxval(abs(st%h - st%h0)), 0.0, thr=0.0, &
                    more="case "//int_str(ic)//": the thicknesses do not change")
    call check_real(error, minval(st%uhtr) + maxval(st%uhtr), 6.0, thr=0.0, &
                    more="case "//int_str(ic)//": the accumulated zonal transports do not change")
    call check_real(error, minval(st%vhtr) + maxval(st%vhtr), 8.0, thr=0.0, &
                    more="case "//int_str(ic)//": the accumulated meridional transports do not change")
    call finish(fx, st)
  enddo
end subroutine test_off

!> Check that flat interfaces with uniform layer densities have no transport, whatever the diffusivity, with and
!! without an equation of state, and that the thicknesses do not change
subroutine test_flat(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  integer :: ie

  do ie=1,2
    call setup(fx, st, "gm_flat"//int_str(ie), std_lines(1.0e3, [character(len=60) :: 'DEBUG = False']), &
               [0.0, 0.0, 0.0, 0.0], 0.0, 1, ie == 2)
    st%uhtr(:,:,:) = 5.0
    call run_gm(fx, st)
    call check_real(error, maxval(abs(st%CDp%uhGM)) + maxval(abs(st%CDp%vhGM)), 0.0, thr=0.0, &
                    more="eos="//int_str(ie-1)//": no transport")
    call check_real(error, maxval(abs(st%h - st%h0)), 0.0, thr=0.0, &
                    more="eos="//int_str(ie-1)//": the thicknesses are unchanged")
    call check_real(error, minval(st%uhtr) + maxval(st%uhtr), 10.0, thr=0.0, &
                    more="eos="//int_str(ie-1)//": the accumulated transports are unchanged")
    call finish(fx, st)
  enddo
  ! A fluid with no stratification has no transport even with sloping interfaces, as the slope of the density
  ! surfaces is undefined and the streamfunction is the "safe" one, which is zero in the absence of a net transport
  call setup(fx, st, "gm_unstrat", std_lines(1.0e3, [character(len=60) :: 'DEBUG = False']), &
             [2.0, 2.0, 2.0, 2.0], 0.0, 1, .true.)
  st%T(:,:,:) = spread(st%T(:,:,1), 3, fx%GV%ke)
  call run_gm(fx, st)
  call check_real(error, maxval(abs(st%CDp%uhGM)) + maxval(abs(st%CDp%vhGM)), 0.0, thr=0.0, &
                  more="no transport without stratification")
  call check_real(error, maxval(abs(st%h - st%h0)), 0.0, thr=0.0, &
                  more="the thicknesses are unchanged without stratification")
  call finish(fx, st)
end subroutine test_flat

!> Check the layered (no equation of state) diffusion of interfaces with a cosine perturbation: the transports are
!! the differences of the streamfunction of the slopes of the interfaces, the interfaces diffuse, the volume of each
!! layer is conserved, there is no transport through the walls, the variance of the interface heights decreases and
!! the energy source is the rate of change of the potential energy, which is -g * drho * Kh * |grad eta|**2.
subroutine test_layered(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, parameter :: kh = 1.0e3 ! The diffusivity [m2 s-1]
  real, parameter :: amp = 2.0  ! The amplitude of the interface perturbations [m]
  real :: err, scale ! The largest differences and the scale of the expected values [various]
  real :: vol0(5), vol1(5) ! The volumes of the layers before and after [m3]
  real :: var0, var1, mean0, mean1 ! The variance and mean of an interface height [m2], [m]
  real :: power, want, gmks, dxm, dym ! The power of the energy source, the expected power [W], gravity [m s-2], and
                                      ! grid spacings [m]
  real :: tot, w ! Sums over the faces [various]
  real, allocatable :: uh0(:,:,:), vh0(:,:,:) ! The accumulated transports before [m3 H-1 L-2]
  integer :: i, j, k, K1, nz

  call setup(fx, st, "gm_layered", std_lines(kh, [character(len=60) :: 'DEBUG = False']), &
             [amp, amp, amp, amp], 0.0, 1, .false.)
  nz = fx%GV%ke
  allocate(st%MEKE%GM_src(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
  st%uhtr(:,:,:) = 7.0 ; st%vhtr(:,:,:) = -3.0
  uh0 = st%uhtr ; vh0 = st%vhtr
  vol0 = layer_volumes(fx, st%h)
  call run_gm(fx, st)
  vol1 = layer_volumes(fx, st%h)

  call flux_errors(fx, st, kh, .false., err, scale)
  call check(error, scale > 1.0e-6, .true., more="the expected transports are not negligible")
  call check_real(error, err, 0.0, thr=1.0e-10*scale, more="transports are the streamfunction differences")
  call eta_errors(fx, st, kh, err, scale)
  call check(error, scale > 1.0e-8, .true., more="the expected interface changes are not negligible")
  call check_real(error, err, 0.0, thr=1.0e-8*scale, more="interface heights diffuse")
  call check_real(error, maxval(abs(vol1 - vol0) / vol0), 0.0, thr=1.0e-13, &
                  more="the volume of each layer is conserved")
  call check_real(error, maxval(abs(st%CDp%vhGM(:,fx%G%jsc-1,:))) + maxval(abs(st%CDp%vhGM(:,fx%G%jec,:))), 0.0, &
                  thr=0.0, more="no transport through the walls")
  tot = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    tot = max(tot, abs(sum(st%CDp%uhGM(i,j,:))))
  enddo ; enddo
  call check_real(error, tot, 0.0, thr=1.0e-12*maxval(abs(st%CDp%uhGM)), &
                  more="the streamfunction is zero at the bottom: the layer transports sum to zero")
  call check_real(error, maxval(abs(st%CDp%uhGM(fx%G%isc-1,:,:) - st%CDp%uhGM(fx%G%iec,:,:))), 0.0, &
                  thr=1.0e-12*maxval(abs(st%CDp%uhGM)), more="the periodic faces have the same transport")
  call check_real(error, maxval(abs((st%uhtr(:,fx%G%jsc:fx%G%jec,:) - uh0(:,fx%G%jsc:fx%G%jec,:)) - &
                  dt_s*fx%US%s_to_T*st%CDp%uhGM(:,fx%G%jsc:fx%G%jec,:))), 0.0, &
                  thr=1.0e-12*dt_s*fx%US%s_to_T*maxval(abs(st%CDp%uhGM)), more="uhtr accumulates dt * uhGM")
  call check_real(error, maxval(abs((st%vhtr(:,fx%G%jsc-1:fx%G%jec,:) - vh0(:,fx%G%jsc-1:fx%G%jec,:)) - &
                  dt_s*fx%US%s_to_T*st%CDp%vhGM(:,fx%G%jsc-1:fx%G%jec,:))), 0.0, &
                  thr=1.0e-12*dt_s*fx%US%s_to_T*maxval(abs(st%CDp%vhGM)), more="vhtr accumulates dt * vhGM")
  call check_real(error, maxval(abs(uh0(:,fx%G%jsd:fx%G%jsc-1,:) - st%uhtr(:,fx%G%jsd:fx%G%jsc-1,:))), 0.0, &
                  thr=0.0, more="uhtr is not changed outside of the domain")

  ! Interface variances decrease and the means are unchanged
  do K1=2,nz
    mean0 = 0.0 ; mean1 = 0.0 ; var0 = 0.0 ; var1 = 0.0
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      mean0 = mean0 + eta_m(fx, st, K1, i, j) ; mean1 = mean1 + eta_from_h(fx, st, K1, i, j)
    enddo ; enddo
    mean0 = mean0 / 36.0 ; mean1 = mean1 / 36.0
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      var0 = var0 + (eta_m(fx, st, K1, i, j) - mean0)**2 ; var1 = var1 + (eta_from_h(fx, st, K1, i, j) - mean1)**2
    enddo ; enddo
    call check(error, var1 < var0, .true., more="the variance of interface "//int_str(K1)//" decreases")
    call check_real(error, mean1, mean0, thr=1.0e-10, more="the mean of interface "//int_str(K1)//" is unchanged")
  enddo

  ! The energy source in W is the sum over the cells of the area times GM_src
  power = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    power = power + (st%MEKE%GM_src(i,j) * fx%US%RZ3_T3_to_W_m2*fx%US%L_to_Z**2) * (fx%G%areaT(i,j)*fx%US%L_to_m**2)
  enddo ; enddo
  gmks = fx%GV%g_Earth_Z_T2 * fx%US%Z_to_m * fx%US%s_to_T**2
  want = 0.0
  do K1=2,nz
    w = 0.0
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      dxm = fx%G%dxCu(i,j)*fx%US%L_to_m ; dym = fx%G%dyCu(i,j)*fx%US%L_to_m
      w = w + (dym/dxm) * (eta_m(fx, st, K1, i+1, j) - eta_m(fx, st, K1, i, j))**2
      if (j < fx%G%jec) then
        dxm = fx%G%dxCv(i,j)*fx%US%L_to_m ; dym = fx%G%dyCv(i,j)*fx%US%L_to_m
        w = w + (dxm/dym) * (eta_m(fx, st, K1, i, j+1) - eta_m(fx, st, K1, i, j))**2
      endif
    enddo ; enddo
    want = want - gmks * drho_at(fx, st, K1, .false.) * kh * w
  enddo
  call check(error, want < 0.0, .true., more="the expected energy source is negative")
  call check_real(error, power, want, thr=1.0e-9*abs(want), more="the energy source is the PE tendency")
  call finish(fx, st)
end subroutine test_layered

!> Check that the transport is linear in the diffusivity for a layered state
subroutine test_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, allocatable :: uh1(:,:,:), vh1(:,:,:) ! The transports for the first diffusivity [H L2 T-1]
  integer :: ic

  do ic=1,2
    call setup(fx, st, "gm_linear"//int_str(ic), std_lines(250.0*real(ic), [character(len=60) :: 'DEBUG = False']), &
               [2.0, 1.0, 3.0, 0.5], 0.0, 1, .false.)
    call run_gm(fx, st)
    if (ic == 1) then
      uh1 = st%CDp%uhGM ; vh1 = st%CDp%vhGM
    else
      call check(error, maxval(abs(uh1)) > 0.0, .true., more="there is a transport")
      call check_real(error, maxval(abs(st%CDp%uhGM - 2.0*uh1)), 0.0, thr=1.0e-12*maxval(abs(st%CDp%uhGM)), &
                      more="the zonal transport doubles with the diffusivity")
      call check_real(error, maxval(abs(st%CDp%vhGM - 2.0*vh1)), 0.0, thr=1.0e-12*maxval(abs(st%CDp%vhGM)), &
                      more="the meridional transport doubles with the diffusivity")
    endif
    call finish(fx, st)
  enddo
end subroutine test_linear

!> With READ_KHTH the diffusivity is read from a file at the tracer points and averaged to the faces.  Because
!! the transport is linear in the diffusivity, the transport at a face is that of a uniform diffusivity K0 times the
!! mean of the diffusivities in the two cells on either side of the face divided by K0.
subroutine test_read_khth(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, parameter :: k0 = 400.0 ! The uniform diffusivity of the reference case [m2 s-1]
  real, allocatable :: uh1(:,:,:), vh1(:,:,:) ! The transports for the uniform diffusivity [H L2 T-1]
  real, allocatable :: kf(:,:) ! The diffusivity in the file, with indices of the global domain [m2 s-1]
  real :: kface, err_u, err_v, sc_u, sc_v ! The diffusivity at a face [m2 s-1], errors and scales of the transports
  integer :: ni, nj, i, j, k, ncid, dim_x, dim_y, var_x, var_y, var_f

  call setup(fx, st, "gm_khth_ref", std_lines(k0, [character(len=60) :: 'DEBUG = False']), &
             [2.0, 1.0, 3.0, 0.5], 0.0, 1, .false.)
  call run_gm(fx, st)
  allocate(uh1(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), vh1(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke))
  uh1(:,:,:) = st%CDp%uhGM(:,:,:) ; vh1(:,:,:) = st%CDp%vhGM(:,:,:)
  ni = fx%G%iec - fx%G%isc + 1 ; nj = fx%G%jec - fx%G%jsc + 1
  call finish(fx, st)

  allocate(kf(ni,nj))
  do j=1,nj ; do i=1,ni ; kf(i,j) = k0 * (1.0 + 0.1*real(i) - 0.06*real(j)) ; enddo ; enddo
  call remove_file("gm_khth_test.nc")
  call nc_check(nf90_create("gm_khth_test.nc", NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "lon", ni, dim_x))
  call nc_check(nf90_def_dim(ncid, "lat", nj, dim_y))
  call nc_check(nf90_def_var(ncid, "lon", NF90_DOUBLE, [dim_x], var_x))
  call nc_check(nf90_put_att(ncid, var_x, "cartesian_axis", "X"))
  call nc_check(nf90_def_var(ncid, "lat", NF90_DOUBLE, [dim_y], var_y))
  call nc_check(nf90_put_att(ncid, var_y, "cartesian_axis", "Y"))
  call nc_check(nf90_def_var(ncid, "khth", NF90_DOUBLE, [dim_x, dim_y], var_f))
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_x, [(real(i), i=1,ni)]))
  call nc_check(nf90_put_var(ncid, var_y, [(real(j), j=1,nj)]))
  call nc_check(nf90_put_var(ncid, var_f, kf))
  call nc_check(nf90_close(ncid))

  call setup(fx, st, "gm_khth_file", std_lines(0.0, [character(len=60) :: 'DEBUG = False', 'READ_KHTH = True', &
             'KHTH_FILE = "gm_khth_test.nc"', 'KHTH_VARIABLE = "khth"']), [2.0, 1.0, 3.0, 0.5], 0.0, 1, .false.)
  call run_gm(fx, st)
  err_u = 0.0 ; sc_u = 0.0 ; err_v = 0.0 ; sc_v = 0.0
  do k=1,fx%GV%ke
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec-1
      kface = 0.5 * (kf(i-fx%G%isc+1,j-fx%G%jsc+1) + kf(i-fx%G%isc+2,j-fx%G%jsc+1))
      err_u = max(err_u, abs(st%CDp%uhGM(i,j,k) - uh1(i,j,k) * (kface / k0)))
      sc_u = max(sc_u, abs(uh1(i,j,k)))
    enddo ; enddo
    do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
      kface = 0.5 * (kf(i-fx%G%isc+1,j-fx%G%jsc+1) + kf(i-fx%G%isc+1,j-fx%G%jsc+2))
      err_v = max(err_v, abs(st%CDp%vhGM(i,j,k) - vh1(i,j,k) * (kface / k0)))
      sc_v = max(sc_v, abs(vh1(i,j,k)))
    enddo ; enddo
  enddo
  call check(error, sc_u > 0.0, .true., more="the reference zonal transport is not zero")
  call check(error, sc_v > 0.0, .true., more="the reference meridional transport is not zero")
  call check_real(error, err_u, 0.0, thr=1.0e-10*sc_u, more="zonal transport follows the diffusivity read from a file")
  call check_real(error, err_v, 0.0, thr=1.0e-10*sc_v, &
                  more="meridional transport follows the diffusivity read from a file")
  call finish(fx, st)
  call remove_file("gm_khth_test.nc")
end subroutine test_read_khth

!> Check the layers at the top, whose number is that of the mixed layers, which have no streamfunction of their own
!! but share the return flow of the layers below them, in proportion to the mass that is available in each (the mass
!! above the bottom of each layer, in the column that the flow comes from).  The streamfunction of the first of the
!! layers below them is that of the interface slope.  The interface between the two top layers is perturbed, so
!! that their shares differ from column to column, and both the zonal and the meridional transports are checked.
subroutine test_nkml(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, parameter :: kh = 1.0e3 ! The diffusivity [m2 s-1]
  real :: err(2), scale(2) ! The largest difference and the largest expected return flow in u and v [m3 s-1]
  real :: s3, frac, want1, want2, h1, h2 ! The streamfunction at interface 3 [m3 s-1], the fraction of the return flow
                                         ! in layer 2 [nondim], expected transports [m3 s-1], layer heights [m]
  real :: fmin, fmax ! The smallest and largest fractions of the return flow in layer 2 [nondim]
  integer :: i, j, k, I1, J1, n_nkml, ia, ja

  call setup(fx, st, "gm_nkml", std_lines(kh, [character(len=60) :: 'DEBUG = False']), &
             [30.0, 2.0, 2.0, 2.0], 0.0, 1, .false.)
  n_nkml = fx%GV%nkml
  fx%GV%nkml = 2
  call run_gm(fx, st)
  fx%GV%nkml = n_nkml
  err(:) = 0.0 ; scale(:) = 0.0 ; fmin = 1.0 ; fmax = 0.0
  do j=fx%G%jsc,fx%G%jec ; do I1=fx%G%isc-1,fx%G%iec
    s3 = sfn_u(fx, st, 3, I1, j, kh, .false.)
    ! The thicknesses of the two layers in the column that their return flow comes from (the east side for a flow
    ! below interface 3 to the east, so a return flow to the west)
    i = I1 ; if (s3 > 0.0) i = I1 + 1
    h1 = eta_m(fx, st, 1, i, j) - eta_m(fx, st, 2, i, j) ; h2 = eta_m(fx, st, 2, i, j) - eta_m(fx, st, 3, i, j)
    frac = h2 / (h1 + h2) ; fmin = min(fmin, frac) ; fmax = max(fmax, frac)
    want2 = -s3 * frac ; want1 = -s3 * (1.0 - frac)
    err(1) = max(err(1), abs(st%CDp%uhGM(I1,j,1)*st%uh_conv - want1), abs(st%CDp%uhGM(I1,j,2)*st%uh_conv - want2))
    scale(1) = max(scale(1), abs(want1))
    do k=3,fx%GV%ke
      err(1) = max(err(1), abs(st%CDp%uhGM(I1,j,k)*st%uh_conv - (sfn_u(fx, st, k, I1, j, kh, .false.) - &
                                                               sfn_u(fx, st, k+1, I1, j, kh, .false.))))
    enddo
  enddo ; enddo
  do J1=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    s3 = sfn_v(fx, st, 3, i, J1, kh, .false.)
    ! The column that the return flow of the two layers comes from (the north side for a flow below interface 3 to
    ! the north, so a return flow to the south)
    ja = J1 ; if (s3 > 0.0) ja = J1 + 1
    ia = i
    if ((ja >= fx%G%jsc) .and. (ja <= fx%G%jec)) then
      h1 = eta_m(fx, st, 1, ia, ja) - eta_m(fx, st, 2, ia, ja)
      h2 = eta_m(fx, st, 2, ia, ja) - eta_m(fx, st, 3, ia, ja)
      frac = h2 / (h1 + h2)
    else
      frac = 0.5 ! There is no flow through the walls, so this is not used.
    endif
    want2 = -s3 * frac ; want1 = -s3 * (1.0 - frac)
    err(2) = max(err(2), abs(st%CDp%vhGM(i,J1,1)*st%uh_conv - want1), abs(st%CDp%vhGM(i,J1,2)*st%uh_conv - want2))
    scale(2) = max(scale(2), abs(want1))
    do k=3,fx%GV%ke
      err(2) = max(err(2), abs(st%CDp%vhGM(i,J1,k)*st%uh_conv - (sfn_v(fx, st, k, i, J1, kh, .false.) - &
                                                               sfn_v(fx, st, k+1, i, J1, kh, .false.))))
    enddo
  enddo ; enddo
  call check(error, fmax - fmin > 0.1, .true., more="the shares of the return flow differ between columns")
  call check(error, scale(1) > 1.0e-3, .true., more="the expected zonal return flow is not negligible")
  call check(error, scale(2) > 1.0e-3, .true., more="the expected meridional return flow is not negligible")
  call check_real(error, err(1), 0.0, thr=1.0e-10*scale(1), &
                  more="the zonal return flow is shared by the surface layers")
  call check_real(error, err(2), 0.0, thr=1.0e-10*scale(2), &
                  more="the meridional return flow is shared by the surface layers")
  call check_real(error, maxval(abs(sum(st%CDp%uhGM, dim=3))), 0.0, thr=1.0e-12*scale(1)/st%uh_conv, &
                  more="the net transport of the column is zero")
  call check_real(error, maxval(abs(sum(st%CDp%vhGM, dim=3))), 0.0, thr=1.0e-12*scale(2)/st%uh_conv, &
                  more="the net meridional transport of the column is zero")
  call finish(fx, st)
end subroutine test_nkml

!> Check the transport of a stratified state with flat interfaces and density that varies along layers, where the
!! slope of the density surfaces is the zonal density gradient divided by the magnitude of the density gradient
subroutine test_eos_gradient(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, parameter :: kh = 1.0e3 ! The diffusivity [m2 s-1]
  real :: err, scale ! The largest difference and the largest expected transport [m3 s-1]
  real :: vol0(5), vol1(5) ! The volumes of the layers before and after [m3]

  call setup(fx, st, "gm_eos_grad", std_lines(kh, [character(len=60) :: 'DEBUG = False']), &
             [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
  vol0 = layer_volumes(fx, st%h)
  call run_gm(fx, st)
  vol1 = layer_volumes(fx, st%h)
  call flux_errors(fx, st, kh, .true., err, scale)
  call check(error, scale > 1.0e-3, .true., more="the expected transports are not negligible")
  call check_real(error, err, 0.0, thr=1.0e-9*scale, more="transports follow the density slope")
  call check_real(error, maxval(abs(st%CDp%vhGM)), 0.0, thr=0.0, more="no meridional transport without gradients")
  call check_real(error, maxval(abs(vol1 - vol0) / vol0), 0.0, thr=1.0e-13, &
                  more="the volume of each layer is conserved")
  call finish(fx, st)
end subroutine test_eos_gradient

!> Check the transport of a stratified state with uniform layer densities and sloping interfaces: the slope of the
!! density surfaces is that of the interfaces
subroutine test_eos_slopes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, parameter :: kh = 1.0e3 ! The diffusivity [m2 s-1]
  real :: err, scale ! The largest difference and the largest expected transport [m3 s-1]
  real :: vol0(5), vol1(5) ! The volumes of the layers before and after [m3]

  call setup(fx, st, "gm_eos_slope", std_lines(kh, [character(len=60) :: 'DEBUG = False']), &
             [2.0, 2.0, 2.0, 2.0], 0.0, 1, .true.)
  vol0 = layer_volumes(fx, st%h)
  call run_gm(fx, st)
  vol1 = layer_volumes(fx, st%h)
  call flux_errors(fx, st, kh, .true., err, scale)
  call check(error, scale > 1.0e-3, .true., more="the expected transports are not negligible")
  call check_real(error, err, 0.0, thr=1.0e-9*scale, more="transports follow the interface slopes")
  call check_real(error, maxval(abs(vol1 - vol0) / vol0), 0.0, thr=1.0e-13, &
                  more="the volume of each layer is conserved")
  call check_real(error, maxval(abs(st%CDp%vhGM(:,fx%G%jsc-1,:))) + maxval(abs(st%CDp%vhGM(:,fx%G%jec,:))), 0.0, &
                  thr=0.0, more="no transport through the walls")
  call finish(fx, st)
end subroutine test_eos_slopes

!> The largest differences between the transports of a run and those of expected_sfn, separately for the u and v
!! faces, and the largest expected transports, all in m3 s-1, with the counts of the interfaces at which the bottom
!! stops or reduces the flow, for flows below the interface toward larger and smaller i or j (the first index) at u
!! and v faces (the second index)
subroutine sfn_errors(fx, st, Kh, slope_max, err, scale, n_zero, n_cut)
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  type(gm_state),          intent(in)  :: st    !< The state, with the transports of the run in CDp
  real,                    intent(in)  :: Kh    !< The diffusivity [m2 s-1]
  real,                    intent(in)  :: slope_max !< The slope of the taper [nondim]
  real,                    intent(out) :: err(2)   !< The largest differences in u and v [m3 s-1]
  real,                    intent(out) :: scale(2) !< The largest expected transports in u and v [m3 s-1]
  integer,       optional, intent(out) :: n_zero(2,2) !< The interfaces at which the bottom stops the flow
  integer,       optional, intent(out) :: n_cut(2,2)  !< The interfaces at which the bottom reduces the flow
  real :: psi(fx%GV%ke+1) ! The expected streamfunction [m3 s-1]
  real :: want ! An expected transport [m3 s-1]
  integer :: nz0(2,2), nc0(2,2) ! The counts of the interfaces at which the bottom stops or reduces the flow
  integer :: i, j, k

  err(:) = 0.0 ; scale(:) = 0.0 ; nz0(:,:) = 0 ; nc0(:,:) = 0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    call expected_sfn(fx, st, Kh, slope_max, 1, i, j, psi, nz0(:,1), nc0(:,1))
    do k=1,fx%GV%ke
      want = psi(k) - psi(k+1)
      err(1) = max(err(1), abs(st%CDp%uhGM(i,j,k)*st%uh_conv - want)) ; scale(1) = max(scale(1), abs(want))
    enddo
  enddo ; enddo
  do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call expected_sfn(fx, st, Kh, slope_max, 2, i, j, psi, nz0(:,2), nc0(:,2))
    do k=1,fx%GV%ke
      want = psi(k) - psi(k+1)
      err(2) = max(err(2), abs(st%CDp%vhGM(i,j,k)*st%uh_conv - want)) ; scale(2) = max(scale(2), abs(want))
    enddo
  enddo ; enddo
  if (present(n_zero)) n_zero(:,:) = nz0(:,:)
  if (present(n_cut)) n_cut(:,:) = nc0(:,:)
end subroutine sfn_errors

!> Check the transports of stratified states whose layers have uneven thicknesses and whose densities vary in both x
!! and y, against expected_sfn.  The uneven thicknesses make the harmonic mean weights of the vertical density
!! gradients matter, the gradients in y test the meridional terms, and the cases with KHTH_SLOPE_MAX = 1e-3, which is
!! similar to the slopes of the state, test the taper of steep slopes toward the safe streamfunction, with uneven and
!! with flat layers.
subroutine test_eos_uneven(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, parameter :: kh = 1.0e3 ! The diffusivity [m2 s-1]
  real :: smax ! The slope of the taper [nondim]
  real :: err(2), scale(2) ! The largest differences and expected transports in u and v [m3 s-1]
  real :: err_nt(2), sc_nt(2) ! The same for the transports that would be expected without a taper [m3 s-1]
  real :: vol0(5), vol1(5) ! The volumes of the layers before and after [m3]
  character(len=10), parameter :: dir(2) = [ "zonal     ", "meridional" ] ! The directions of the transports
  integer :: ic, n

  do ic=1,3
    smax = no_taper ; if (ic >= 2) smax = 1.0e-3
    if (ic <= 2) then
      call setup(fx, st, "gm_uneven"//int_str(ic), std_lines(kh, [character(len=60) :: 'DEBUG = False'], smax), &
                 [30.0, -20.0, 40.0, 15.0], 0.3, 1, .true., rampy=0.5)
    else
      call setup(fx, st, "gm_uneven"//int_str(ic), std_lines(kh, [character(len=60) :: 'DEBUG = False'], smax), &
                 [0.0, 0.0, 0.0, 0.0], 0.3, 1, .true., rampy=0.5)
    endif
    vol0 = layer_volumes(fx, st%h)
    call run_gm(fx, st)
    vol1 = layer_volumes(fx, st%h)
    call sfn_errors(fx, st, kh, smax, err, scale)
    do n=1,2
      call check(error, scale(n) > 1.0e-3, .true., &
                 more="case "//int_str(ic)//": the expected "//trim(dir(n))//" transports are not negligible")
      call check_real(error, err(n), 0.0, thr=1.0e-10*scale(n), &
                      more="case "//int_str(ic)//": "//trim(dir(n))//" transports follow the density slopes")
    enddo
    if (ic >= 2) then
      ! The taper changes the transports by much more than the tolerance.
      call sfn_errors(fx, st, kh, no_taper, err_nt, sc_nt)
      call check(error, minval(err_nt / sc_nt) > 1.0e-3, .true., more="case "//int_str(ic)//": the taper matters")
    endif
    call check_real(error, maxval(abs(vol1 - vol0) / vol0), 0.0, thr=1.0e-13, &
                    more="case "//int_str(ic)//": the volume of each layer is conserved")
    call finish(fx, st)
  enddo
end subroutine test_eos_uneven

!> Check that the flow does not go below the bottom of the column that receives it.  The bottom is 110 m shallower
!! (890 m deep) in three columns in x and in the rows next to the walls, so that there are steps in the bottom at u
!! and v faces.  The interface above the bottom layer is at 902 m in the deep columns, below the bottom of the
!! shallow ones, and at 880 m in the shallow ones, and the other interfaces are flat.  The densities vary along the
!! layers in x and y by more than the slope of that interface, so that at some steps the flow below the interfaces
!! goes from the deep column to the shallow one.  There, it is zero below the interface at 902 m, and the flow below
!! the interface at 600 m is reduced to the part of the layer below it that is above the bottom of the shallow
!! column, 290/302 of it.  In the first case these flows are toward larger and smaller i and toward larger j, and in
!! the second, in which the meridional density gradient is reversed, toward smaller j.
subroutine test_bottom_step(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, parameter :: kh = 1.0e3 ! The diffusivity [m2 s-1]
  real :: err(2), scale(2) ! The largest differences and expected transports in u and v [m3 s-1]
  real :: vol0(5), vol1(5) ! The volumes of the layers before and after [m3]
  real :: ry ! The amplitude of the meridional density variation [kg m-3]
  integer :: n_zero(2,2), n_cut(2,2) ! The interfaces at which the bottom stops or reduces the flow in each direction
  integer :: nz_all(2,2), nc_all(2,2) ! The same, summed over the cases
  logical :: shallow ! True for a shallow column
  character(len=10), parameter :: dir(2) = [ "zonal     ", "meridional" ] ! The directions of the transports
  character(len=8),  parameter :: sgn(2) = [ "positive", "negative" ] ! The signs of the flows below an interface
  integer :: i, j, n, m, nz, ic

  nz_all(:,:) = 0 ; nc_all(:,:) = 0
  do ic=1,2
    ry = 1.0 ; if (ic == 2) ry = -1.0
    call setup(fx, st, "gm_bottom"//int_str(ic), std_lines(kh, [character(len=60) :: 'DEBUG = False']), &
               [0.0, 0.0, 0.0, 0.0], 0.5, 1, .true., rampy=ry)
    nz = fx%GV%ke
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      shallow = (modulo(i - fx%G%isc, 6) >= 2) .and. (modulo(i - fx%G%isc, 6) <= 4)
      shallow = shallow .or. (j == fx%G%jsc) .or. (j == fx%G%jec)
      if (shallow) then
        st%eta(i,j,nz+1) = -890.0 ; st%eta(i,j,nz) = -880.0
      else
        st%eta(i,j,nz+1) = -1000.0 ; st%eta(i,j,nz) = -902.0
      endif
    enddo ; enddo
    call apply_state(fx, st)
    vol0 = layer_volumes(fx, st%h)
    call run_gm(fx, st)
    vol1 = layer_volumes(fx, st%h)
    call sfn_errors(fx, st, kh, no_taper, err, scale, n_zero, n_cut)
    nz_all(:,:) = nz_all(:,:) + n_zero(:,:) ; nc_all(:,:) = nc_all(:,:) + n_cut(:,:)
    do n=1,2
      call check(error, scale(n) > 1.0e-3, .true., &
                 more="case "//int_str(ic)//": the expected "//trim(dir(n))//" transports are not negligible")
      call check_real(error, err(n), 0.0, thr=1.0e-10*scale(n), more="case "//int_str(ic)//": "//trim(dir(n))// &
                      " transports do not go below the bottom of the receiving column")
    enddo
    call check_real(error, maxval(abs(vol1 - vol0) / vol0), 0.0, thr=1.0e-13, &
                    more="case "//int_str(ic)//": the volume of each layer is conserved")
    call finish(fx, st)
  enddo
  do n=1,2 ; do m=1,2
    call check(error, nz_all(m,n) > 0, .true., &
               more="the bottom stops some "//trim(sgn(m))//" "//trim(dir(n))//" flow")
    call check(error, nc_all(m,n) > 0, .true., &
               more="the bottom reduces some "//trim(sgn(m))//" "//trim(dir(n))//" flow")
  enddo ; enddo
end subroutine test_bottom_step

!> Read back the diffusivities at the u and v points of all of the interfaces with USE_GME = True and check that
!! they are all the same, and return the extremes
subroutine read_kh(fx, st, kh_u, kh_v)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(gm_state),          intent(in) :: st !< The state and control structures
  real, allocatable, intent(out) :: kh_u(:,:,:) !< The diffusivities at u points [m2 s-1]
  real, allocatable, intent(out) :: kh_v(:,:,:) !< The diffusivities at v points [m2 s-1]

  allocate(kh_u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke+1), source=0.0)
  allocate(kh_v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke+1), source=0.0)
  call thickness_diffuse_get_KH(st%CS, kh_u, kh_v, fx%G, fx%GV)
  kh_u(:,:,:) = kh_u(:,:,:) * (fx%US%L_to_m**2 * fx%US%s_to_T)
  kh_v(:,:,:) = kh_v(:,:,:) * (fx%US%L_to_m**2 * fx%US%s_to_T)
end subroutine read_kh

!> Check the diffusivity of interface heights, which is added to the diffusivity while the slope that is used is a
!! mixture of the slope of the density surfaces, with weight 1 - Keta / (Kh + Keta), and of the slope of the
!! interfaces.  For flat interfaces the product (Kh + Keta) * (1 - Keta / (Kh + Keta)) = Kh gives the same transport
!! as without it, and for uniform layer densities the slopes are the same, so the transport has Kh + Keta.  The
!! diffusivity is not added at the faces of the walls, and the sum is limited by the diffusive CFL limit.
subroutine test_kh_eta(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, allocatable :: uh_ref(:,:,:) ! The transports without the interface diffusivity [H L2 T-1]
  real :: err, scale, keta ! The largest difference and transport [m3 s-1], and Kh_eta [m2 s-1]
  integer :: ic, ie

  do ie=1,2
    do ic=1,3
      keta = 0.0
      if (ic == 2) keta = 250.0
      if (ic == 3) keta = 100.0 + 0.002*1.0e5
      select case (ic)
        case (1) ; call setup(fx, st, "gm_eta"//int_str(ie)//"0", std_lines(500.0, [character(len=60) :: &
                              'DEBUG = False']), merge([0.0, 0.0, 0.0, 0.0], [2.0, 2.0, 2.0, 2.0], ie == 1), &
                              merge(0.5, 0.0, ie == 1), merge(3, 1, ie == 1), .true.)
        case (2) ; call setup(fx, st, "gm_eta"//int_str(ie)//"1", std_lines(500.0, [character(len=60) :: &
                              'KH_ETA_CONST = 250.0']), merge([0.0, 0.0, 0.0, 0.0], [2.0, 2.0, 2.0, 2.0], ie == 1), &
                              merge(0.5, 0.0, ie == 1), merge(3, 1, ie == 1), .true.)
        case (3) ; call setup(fx, st, "gm_eta"//int_str(ie)//"2", std_lines(500.0, [character(len=60) :: &
                              'KH_ETA_CONST = 100.0', 'KH_ETA_VEL_SCALE = 0.002']), &
                              merge([0.0, 0.0, 0.0, 0.0], [2.0, 2.0, 2.0, 2.0], ie == 1), &
                              merge(0.5, 0.0, ie == 1), merge(3, 1, ie == 1), .true.)
      end select
      call run_gm(fx, st)
      if (ie == 1) then
        ! Flat interfaces with a density gradient
        if (ic == 1) then
          uh_ref = st%CDp%uhGM
          call check(error, maxval(abs(uh_ref)) > 0.0, .true., more="there is a reference transport")
        else
          call check_real(error, maxval(abs(st%CDp%uhGM - uh_ref)), 0.0, thr=1.0e-9*maxval(abs(uh_ref)), &
                          more="case "//int_str(ic)//": Kh_eta does not change the transport of flat interfaces")
        endif
      else
        call flux_errors(fx, st, 500.0 + keta, .true., err, scale)
        call check(error, scale > 1.0e-3, .true., more="case "//int_str(ic)//": the expected transports are not small")
        call check_real(error, err, 0.0, thr=1.0e-9*scale, &
                        more="case "//int_str(ic)//": the transport of sloping interfaces uses Kh + Kh_eta")
      endif
      call finish(fx, st)
    enddo
  enddo
  ! The sum of the two diffusivities, 1.4e6 m2 s-1, is limited to the diffusive CFL limit, 1e6 m2 s-1, which is more
  ! than KHTH alone.
  call setup(fx, st, "gm_eta_cfl", std_lines(9.0e5, [character(len=60) :: 'KH_ETA_CONST = 5.0e5']), &
             [2.0, 2.0, 2.0, 2.0], 0.0, 1, .true.)
  call run_gm(fx, st)
  call flux_errors(fx, st, 0.25*0.8 / (dt_s * 2.0/(1.0e5)**2), .true., err, scale)
  call check(error, scale > 1.0e-3, .true., more="CFL case: the expected transports are not small")
  call check_real(error, err, 0.0, thr=1.0e-9*scale, &
                  more="CFL case: the sum of Kh and Kh_eta is limited by the diffusive CFL limit")
  call finish(fx, st)
end subroutine test_kh_eta

!> Check the maximum and minimum diffusivities, and the diffusive CFL limit, which caps the diffusivity of both the
!! u and v points at 0.25 * KHTH_MAX_CFL / (dt * (1/dx**2 + 1/dy**2))
subroutine test_kh_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, allocatable :: kh_u(:,:,:), kh_v(:,:,:) ! The diffusivities [m2 s-1]
  real :: want, cfl ! The expected diffusivity and the CFL limit [m2 s-1]
  integer :: ic

  cfl = 0.25*0.8 / (dt_s * 2.0/(1.0e5)**2)
  do ic=1,5
    select case (ic)
      case (1) ; call setup(fx, st, "gm_lim1", std_lines(4.0e6, [character(len=60) :: 'USE_GME = True']), &
                            [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.) ; want = cfl
      case (2) ; call setup(fx, st, "gm_lim2", std_lines(4.0e6, [character(len=60) :: 'USE_GME = True', &
                            'KHTH_MAX_CFL = 0.4']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.) ; want = 0.5*cfl
      case (3) ; call setup(fx, st, "gm_lim3", std_lines(5.0e3, [character(len=60) :: 'USE_GME = True', &
                            'KHTH_MAX = 2000.0']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.) ; want = 2.0e3
      case (4) ; call setup(fx, st, "gm_lim4", std_lines(100.0, [character(len=60) :: 'USE_GME = True', &
                            'KHTH_MIN = 300.0']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.) ; want = 300.0
      case (5) ; call setup(fx, st, "gm_lim5", std_lines(100.0, [character(len=60) :: 'USE_GME = True', &
                            'KHTH_MIN = 300.0', 'KHTH_MAX = 200.0']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
                 want = 300.0
    end select
    call run_gm(fx, st)
    call read_kh(fx, st, kh_u, kh_v)
    call check_real(error, minval(kh_u(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec,:)), want, thr=1.0e-9*want, &
                    more="case "//int_str(ic)//": minimum zonal diffusivity")
    call check_real(error, maxval(kh_u(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec,:)), want, thr=1.0e-9*want, &
                    more="case "//int_str(ic)//": maximum zonal diffusivity")
    call check_real(error, minval(kh_v(fx%G%isc:fx%G%iec,fx%G%jsc-1:fx%G%jec,:)), want, thr=1.0e-9*want, &
                    more="case "//int_str(ic)//": minimum meridional diffusivity")
    call check_real(error, maxval(kh_v(fx%G%isc:fx%G%iec,fx%G%jsc-1:fx%G%jec,:)), want, thr=1.0e-9*want, &
                    more="case "//int_str(ic)//": maximum meridional diffusivity")
    call finish(fx, st)
  enddo
end subroutine test_kh_limits

!> Check the transport limiter, which does not let the transport from a layer in any one direction be more than a
!! quarter of its mass in a time step.  A long time step and thin layers need it, and it keeps the thicknesses at
!! least the minimum thickness.  The limit applies to every layer: the streamfunction is limited by the mass above
!! the interface on each side, so the return flow of the first layer cannot exceed its mass either, and nothing is
!! clipped, so the volume of each layer is conserved.  The limit is reached by both the zonal and the meridional
!! transports.
subroutine test_limiter(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real :: vol0(5), vol1(5) ! The volumes of the layers before and after [m3]
  real :: avail, lim_u, lim_v ! The mass that is available to leave a cell [H L2 T-1 ~> m3 s-1 or kg s-1], and the
                              ! largest ratios of a zonal and a meridional transport to it [nondim]
  real :: dt ! The time step [T ~> s]
  integer :: i, j, k

  call setup(fx, st, "gm_limiter", std_lines(1.0e6, [character(len=60) :: 'KHTH_MAX_CFL = 100.0']), &
             [110.0, 0.0, 0.0, 0.0], 0.0, 1, .false.)
  dt = 1.0e4*fx%US%s_to_T
  vol0 = layer_volumes(fx, st%h)
  call thickness_diffuse(st%h, st%uhtr, st%vhtr, st%tv, dt, fx%G, fx%GV, fx%US, st%MEKE, st%VM, &
                         st%CDp, st%CS, st%STOCH, st%u, st%v)
  vol1 = layer_volumes(fx, st%h)
  call check(error, minval(st%h(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) >= fx%GV%Angstrom_H, .true., &
             more="the thicknesses are at least the minimum thickness")
  call check_real(error, maxval(abs(vol1 - vol0) / vol0), 0.0, thr=1.0e-12, &
                  more="the volume of each layer is conserved")
  lim_u = 0.0 ; lim_v = 0.0
  do k=1,fx%GV%ke
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
      avail = (0.25/dt) * fx%G%areaT(i,j) * (st%h0(i,j,k) - fx%GV%Angstrom_H)
      lim_u = max(lim_u, st%CDp%uhGM(i,j,k) / avail)
      avail = (0.25/dt) * fx%G%areaT(i+1,j) * (st%h0(i+1,j,k) - fx%GV%Angstrom_H)
      lim_u = max(lim_u, -st%CDp%uhGM(i,j,k) / avail)
    enddo ; enddo
    do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
      avail = (0.25/dt) * fx%G%areaT(i,j) * (st%h0(i,j,k) - fx%GV%Angstrom_H)
      lim_v = max(lim_v, st%CDp%vhGM(i,j,k) / avail)
      avail = (0.25/dt) * fx%G%areaT(i,j+1) * (st%h0(i,j+1,k) - fx%GV%Angstrom_H)
      lim_v = max(lim_v, -st%CDp%vhGM(i,j,k) / avail)
    enddo ; enddo
  enddo
  call check_real(error, lim_u, 1.0, thr=1.0e-12, &
                  more="no zonal transport exceeds the available mass, and the limit is reached")
  call check_real(error, lim_v, 1.0, thr=1.0e-12, &
                  more="no meridional transport exceeds the available mass, and the limit is reached")
  call finish(fx, st)
end subroutine test_limiter

!> Check the transports of a model that is not Boussinesq, in which the layer thicknesses are mass per unit area
!! and the volume streamfunction is converted to a mass streamfunction with the density that is averaged over the
!! four layers around the interface (the thickness weighted mean of the densities of the layers on the two sides
!! above and below the interface).  The transports in kg s-1 are the differences of the mass streamfunction, and the
!! mass of each layer is conserved.  The energy source of flat layers with density gradients in x and y is the rate
!! of release of potential energy of pe_release in each cell, to within 1%, as the conversion between the mass and
!! volume transports uses the densities of the layers, which differ by up to 0.5%.
subroutine test_nonbous(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, parameter :: kh = 1.0e3 ! The diffusivity [m2 s-1]
  real :: err, scale, want ! The largest difference and transport [kg s-1], and an expected transport [kg s-1]
  real :: vol0(5), vol1(5) ! The masses of the layers before and after [kg]
  real :: src_err ! The largest relative difference of the energy source from the release of energy [nondim]
  real :: w_conv  ! The factor that converts the energy source to W m-2 [W m-2 R-1 Z-1 L-2 T3 ~> 1]
  integer :: i, j, k, K1, ic

  do ic=1,4
    if (ic == 1) call setup(fx, st, "gm_nonbous1", std_lines(kh, [character(len=60) :: 'DEBUG = False']), &
                            [0.0, 0.0, 0.0, 0.0], 0.0, 1, .false.)
    if (ic == 2) call setup(fx, st, "gm_nonbous2", std_lines(kh, [character(len=60) :: 'DEBUG = False']), &
                            [2.0, 2.0, 2.0, 2.0], 0.0, 1, .false.)
    ! The third case has an equation of state, which gives the same transports for these interface slopes
    if (ic == 3) call setup(fx, st, "gm_nonbous3", std_lines(kh, [character(len=60) :: 'DEBUG = False']), &
                            [2.0, 2.0, 2.0, 2.0], 0.0, 1, .true.)
    ! The fourth case has flat layers with density gradients in x and y.
    if (ic == 4) call setup(fx, st, "gm_nonbous4", std_lines(kh, [character(len=60) :: 'DEBUG = False']), &
                            [0.0, 0.0, 0.0, 0.0], 0.5, 1, .true., rampy=0.4)
    if (ic >= 3) allocate(st%MEKE%GM_src(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    call check(error, fx%GV%Boussinesq, .false., more="the model is not Boussinesq")
    vol0 = layer_volumes(fx, st%h)
    call run_gm(fx, st)
    vol1 = layer_volumes(fx, st%h)
    err = 0.0 ; scale = 0.0
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
      want = 0.0
      if (k >= 2) want = want + rho_avg_u(fx, st, k, i, j) * sfn_u(fx, st, k, i, j, kh, ic >= 3)
      if (k < fx%GV%ke) want = want - rho_avg_u(fx, st, k+1, i, j) * sfn_u(fx, st, k+1, i, j, kh, ic >= 3)
      err = max(err, abs(st%CDp%uhGM(i,j,k)*st%uh_conv - want)) ; scale = max(scale, abs(want))
    enddo ; enddo ; enddo
    do k=1,fx%GV%ke ; do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      want = 0.0
      if (k >= 2) want = want + rho_avg_v(fx, st, k, i, j) * sfn_v(fx, st, k, i, j, kh, ic >= 3)
      if (k < fx%GV%ke) want = want - rho_avg_v(fx, st, k+1, i, j) * sfn_v(fx, st, k+1, i, j, kh, ic >= 3)
      err = max(err, abs(st%CDp%vhGM(i,j,k)*st%uh_conv - want)) ; scale = max(scale, abs(want))
    enddo ; enddo ; enddo
    if (ic == 1) then
      call check_real(error, scale, 0.0, thr=0.0, more="flat layers have no transport")
    else
      call check(error, scale > 1.0e-3, .true., more="the expected mass transports are not negligible")
    endif
    call check_real(error, err, 0.0, thr=1.0e-9*scale, more="case "//int_str(ic)//": mass transports")
    call check_real(error, maxval(abs(vol1 - vol0) / vol0), 0.0, thr=1.0e-13, &
                    more="case "//int_str(ic)//": the mass of each layer is conserved")
    if (ic == 3) call check(error, maxval(st%MEKE%GM_src(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec)) < 0.0, .true., &
                            more="the GM source of a non-Boussinesq model is negative")
    if (ic == 4) then
      w_conv = fx%US%RZ3_T3_to_W_m2*fx%US%L_to_Z**2
      src_err = 0.0
      do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
        src_err = max(src_err, abs(st%MEKE%GM_src(i,j)*w_conv / pe_release(fx, st, kh, i, j) - 1.0))
      enddo ; enddo
      call check_real(error, src_err, 0.0, thr=1.0e-2, &
                      more="the GM source of each cell is the release of potential energy")
    endif
    call finish(fx, st)
  enddo
end subroutine test_nonbous

!> The density averaged to interface K at the u point (I,j), in kg m-3: the heights of the four layers around the
!! interface (above and below it, at the two sides of the face) weight their densities
real function rho_avg_u(fx, st, K, I, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(gm_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: K  !< The interface index
  integer,                 intent(in) :: I  !< The u-point index
  integer,                 intent(in) :: j  !< The j-index
  real :: num, den ! The mass and height of the four layers [kg m-2], [m]
  integer :: ii, kk

  num = 0.0 ; den = 0.0
  do ii=I,I+1 ; do kk=K-1,K
    num = num + st%rho(ii,j,kk) * (eta_m(fx, st, kk, ii, j) - eta_m(fx, st, kk+1, ii, j))
    den = den + (eta_m(fx, st, kk, ii, j) - eta_m(fx, st, kk+1, ii, j))
  enddo ; enddo
  rho_avg_u = num / den
end function rho_avg_u

!> The density averaged to interface K at the v point (i,J), in kg m-3
real function rho_avg_v(fx, st, K, i, J)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(gm_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: K  !< The interface index
  integer,                 intent(in) :: i  !< The i-index
  integer,                 intent(in) :: J  !< The v-point index
  real :: num, den ! The mass and height of the four layers [kg m-2], [m]
  integer :: jj, kk

  num = 0.0 ; den = 0.0
  do jj=J,J+1 ; do kk=K-1,K
    num = num + st%rho(i,jj,kk) * (eta_m(fx, st, kk, i, jj) - eta_m(fx, st, kk+1, i, jj))
    den = den + (eta_m(fx, st, kk, i, jj) - eta_m(fx, st, kk+1, i, jj))
  enddo ; enddo
  rho_avg_v = num / den
end function rho_avg_v

!> Check the diffusivity from the Visbeck coefficient, the resolution function, and the depth function, which is the
!! product of (KHTH + KHTH_SLOPE_CFF * L2 * SN) and the two functions
subroutine test_varmix_kh(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, allocatable :: kh_u(:,:,:), kh_v(:,:,:) ! The diffusivities [m2 s-1]
  real :: want, tol ! The expected diffusivity [m2 s-1] and the tolerance
  integer :: ic, I1, J1, j, i

  do ic=1,3
    select case (ic)
      case (1) ; call setup(fx, st, "gm_vm1", std_lines(100.0, [character(len=60) :: 'USE_GME = True', &
                            'USE_VISBECK = True', 'KHTH_SLOPE_CFF = 0.5', 'VISBECK_L_SCALE = 3.0e4', &
                            'USE_SIMPLER_EADY_GROWTH_RATE = True', 'USE_STORED_SLOPES = True']), &
                            [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
      case (2) ; call setup(fx, st, "gm_vm2", std_lines(100.0, [character(len=60) :: 'USE_GME = True', &
                            'USE_VISBECK = True', 'KHTH_SLOPE_CFF = 0.5', 'VISBECK_L_SCALE = 3.0e4', &
                            'USE_SIMPLER_EADY_GROWTH_RATE = True', 'USE_STORED_SLOPES = True', &
                            'RESOLN_SCALED_KHTH = True']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
      case (3) ; call setup(fx, st, "gm_vm3", std_lines(100.0, [character(len=60) :: 'USE_GME = True', &
                            'USE_VISBECK = True', 'KHTH_SLOPE_CFF = 0.5', 'VISBECK_L_SCALE = 3.0e4', &
                            'USE_SIMPLER_EADY_GROWTH_RATE = True', 'USE_STORED_SLOPES = True', &
                            'RESOLN_SCALED_KHTH = True', 'DEPTH_SCALED_KHTH = True', 'DEPTH_SCALED_KHTH_H0 = 4000.0', &
                            'DEPTH_SCALED_KHTH_EXP = 2.0']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
    end select
    call run_varmix(fx, st)
    call run_gm(fx, st)
    call read_kh(fx, st, kh_u, kh_v)
    call check(error, maxval(st%VM%L2u) > 0.0, .true., more="case "//int_str(ic)//": the Visbeck length scale is set")
    call check(error, maxval(st%VM%SN_u) > 0.0, .true., more="case "//int_str(ic)//": S*N is set")
    tol = 1.0e-10
    do j=fx%G%jsc,fx%G%jec ; do I1=fx%G%isc-1,fx%G%iec
      want = 100.0 + 0.5 * (st%VM%L2u(I1,j)*fx%US%L_to_m**2) * (st%VM%SN_u(I1,j)*fx%US%s_to_T)
      if (ic >= 2) want = want * st%VM%Res_fn_u(I1,j)
      if (ic >= 3) want = want * st%VM%Depth_fn_u(I1,j)
      call check_real(error, kh_u(I1,j,3) / want, 1.0, thr=tol, &
                      more="case "//int_str(ic)//": zonal diffusivity at "//int_str(I1)//","//int_str(j))
    enddo ; enddo
    do J1=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
      want = 100.0 + 0.5 * (st%VM%L2v(i,J1)*fx%US%L_to_m**2) * (st%VM%SN_v(i,J1)*fx%US%s_to_T)
      if (ic >= 2) want = want * st%VM%Res_fn_v(i,J1)
      if (ic >= 3) want = want * st%VM%Depth_fn_v(i,J1)
      call check_real(error, kh_v(i,J1,3) / want, 1.0, thr=tol, &
                      more="case "//int_str(ic)//": meridional diffusivity at "//int_str(i)//","//int_str(J1))
    enddo ; enddo
    if (ic == 2) call check(error, maxval(st%VM%Res_fn_u) < 1.0, .true., more="the resolution function scales away Kh")
    if (ic == 3) call check_real(error, st%VM%Depth_fn_u(fx%G%isc,fx%G%jsc), (depth_m/4000.0)**2, thr=1.0e-12, &
                                 more="the depth function is (D/H0)**2")
    call finish(fx, st)
  enddo
end subroutine test_varmix_kh

!> Check the vertical structure of the diffusivity, which scales the diffusivity of interface K by the mean of the
!! structure function of the layer above at the two sides of the face, with or without a floor of KHTH_MIN.
!! Known minor bug #332: in the first case (KHTH_MIN = 0) the control structure element
!! full_depth_khth_min, which is only read when KHTH_MIN > 0 and has no default, is used by thickness_diffuse without
!! being set (valgrind reports a jump that depends on an uninitialised value).  This does not change the results, as
!! either branch applies a minimum of KHTH_MIN = 0, so it is only noted here.
subroutine test_struct(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, allocatable :: kh_u(:,:,:), kh_v(:,:,:) ! The diffusivities [m2 s-1]
  real :: want, base ! The expected diffusivity and the diffusivity at the top interface [m2 s-1]
  integer :: ic, I1, J1, j, i, K

  do ic=1,3
    select case (ic)
      case (1) ; call setup(fx, st, "gm_struct1", std_lines(100.0, [character(len=60) :: 'USE_GME = True', &
                            'KHTH_USE_EBT_STRUCT = True', 'USE_VARIABLE_MIXING = True']), &
                            [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
      case (2) ; call setup(fx, st, "gm_struct2", std_lines(100.0, [character(len=60) :: 'USE_GME = True', &
                            'KHTH_USE_EBT_STRUCT = True', 'USE_VARIABLE_MIXING = True', 'KHTH_MIN = 40.0']), &
                            [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
      case (3) ; call setup(fx, st, "gm_struct3", std_lines(100.0, [character(len=60) :: 'USE_GME = True', &
                            'KHTH_USE_EBT_STRUCT = True', 'USE_VARIABLE_MIXING = True', 'KHTH_MIN = 40.0', &
                            'FULL_DEPTH_KHTH_MIN = True']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
    end select
    call run_varmix(fx, st)
    call run_gm(fx, st)
    call read_kh(fx, st, kh_u, kh_v)
    call check(error, allocated(st%VM%khth_struct), .true., more="the structure function is allocated")
    call check(error, minval(st%VM%khth_struct(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) /= &
               maxval(st%VM%khth_struct(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)), .true., &
               more="the structure function varies")
    do K=2,fx%GV%ke+1 ; do j=fx%G%jsc,fx%G%jec ; do I1=fx%G%isc-1,fx%G%iec
      base = 100.0 ; if (ic >= 2) base = max(100.0, 40.0)
      want = base * 0.5*(st%VM%khth_struct(I1,j,K-1) + st%VM%khth_struct(I1+1,j,K-1))
      if (ic == 3) want = max(want, 40.0)
      call check_real(error, kh_u(I1,j,K), want, thr=1.0e-9*base, &
                      more="case "//int_str(ic)//": zonal diffusivity at interface "//int_str(K))
    enddo ; enddo ; enddo
    do K=2,fx%GV%ke+1 ; do J1=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      base = 100.0
      want = base * 0.5*(st%VM%khth_struct(i,J1,K-1) + st%VM%khth_struct(i,J1+1,K-1))
      if (ic == 3) want = max(want, 40.0)
      call check_real(error, kh_v(i,J1,K), want, thr=1.0e-9*base, &
                      more="case "//int_str(ic)//": meridional diffusivity at interface "//int_str(K))
    enddo ; enddo ; enddo
    call check_real(error, minval(kh_u(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec,1)), 100.0, thr=1.0e-9, &
                    more="case "//int_str(ic)//": the surface diffusivity is unscaled")
    call check_real(error, minval(kh_v(fx%G%isc:fx%G%iec,fx%G%jsc-1:fx%G%jec,1)), 100.0, thr=1.0e-9, &
                    more="case "//int_str(ic)//": the meridional surface diffusivity is unscaled")
    call finish(fx, st)
  enddo
end subroutine test_struct

!> Check that stored slopes, which a stratified state calculates once and passes in, give the same transport as the
!! slopes that the diffusion calculates itself
subroutine test_stored_slopes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, allocatable :: uh1(:,:,:), vh1(:,:,:) ! The transports with the slopes of the diffusion [H L2 T-1]
  real :: err, scale ! The largest difference and the largest expected transport [m3 s-1]
  integer :: ic

  do ic=1,3
    if (ic == 1) call setup(fx, st, "gm_stored1", std_lines(1.0e3, [character(len=60) :: 'DEBUG = False']), &
                            [2.0, 2.0, 2.0, 2.0], 0.0, 1, .true.)
    if (ic == 2) call setup(fx, st, "gm_stored2", std_lines(1.0e3, [character(len=60) :: &
                            'USE_STORED_SLOPES = True', 'USE_VARIABLE_MIXING = True', 'KHTH_SLOPE_CFF = 0.1', &
                            'USE_SIMPLER_EADY_GROWTH_RATE = True']), [2.0, 2.0, 2.0, 2.0], 0.0, 1, .true.)
    if (ic == 3) call setup(fx, st, "gm_stored3", std_lines(1.0e3, [character(len=60) :: &
                            'USE_STORED_SLOPES = True', 'USE_VARIABLE_MIXING = True', 'KHTH_SLOPE_CFF = 0.1', &
                            'USE_SIMPLER_EADY_GROWTH_RATE = True']), [2.0, 2.0, 2.0, 2.0], 0.0, 1, .false.)
    call run_varmix(fx, st)
    call check(error, allocated(st%VM%slope_x) .eqv. (ic >= 2), .true., more="slopes are stored only if requested")
    call run_gm(fx, st)
    if (ic == 3) then
      ! The layered case uses the slopes of the interfaces
      call flux_errors(fx, st, 1.0e3, .false., err, scale)
      call check(error, scale > 1.0e-3, .true., more="there is a layered transport")
      call check_real(error, err, 0.0, thr=1.0e-6*scale, more="layered transports with stored slopes")
    elseif (ic == 1) then
      uh1 = st%CDp%uhGM ; vh1 = st%CDp%vhGM
    else
      call check(error, maxval(abs(uh1)) > 0.0, .true., more="there is a transport")
      call check_real(error, maxval(abs(st%CDp%uhGM - uh1)), 0.0, thr=1.0e-5*maxval(abs(uh1)), &
                      more="zonal transports with stored slopes")
      call check_real(error, maxval(abs(st%CDp%vhGM - vh1)), 0.0, thr=1.0e-5*maxval(abs(vh1)), &
                      more="meridional transports with stored slopes")
    endif
    call finish(fx, st)
  enddo
end subroutine test_stored_slopes

!> Check the MEKE contribution to the diffusivity, which is MEKE%KhTh_fac * sqrt(Kh at the two sides of a face), and
!! the diffusivity that is passed back for the MEKE with USE_KH_IN_MEKE, which is the thickness-weighted vertical
!! mean of the diffusivity at the tracer points, the mean of the layer averages of the diffusivities of the four
!! faces of a cell (as all of the layers are thick), so the mean of the four faces for a diffusivity that does not
!! vary in the vertical.
subroutine test_meke(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, allocatable :: kh_u(:,:,:), kh_v(:,:,:) ! The diffusivities [m2 s-1]
  real :: want, err ! The expected diffusivity and the largest difference from it [m2 s-1]
  integer :: i, j, I1, J1

  call setup(fx, st, "gm_meke", std_lines(100.0, [character(len=60) :: 'USE_GME = True', 'USE_MEKE = True', &
             'USE_KH_IN_MEKE = True']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
  allocate(st%MEKE%Kh(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
  allocate(st%MEKE%Kh_diff(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%MEKE%Kh(i,j) = (400.0 + 30.0*real(i) + 50.0*real(j)) * fx%US%m_to_L**2*fx%US%T_to_s
  enddo ; enddo
  st%MEKE%KhTh_fac = 0.5
  ! The diffusivity for the MEKE is only found when averaging is enabled
  call enable_averaging(dt_s*fx%US%s_to_T, fx%Time, fx%diag)
  call run_gm(fx, st)
  call disable_averaging(fx%diag)
  call read_kh(fx, st, kh_u, kh_v)
  do j=fx%G%jsc,fx%G%jec ; do I1=fx%G%isc-1,fx%G%iec
    want = 100.0 + 0.5*sqrt((400.0 + 30.0*real(I1) + 50.0*real(j)) * (400.0 + 30.0*real(I1+1) + 50.0*real(j)))
    call check_real(error, kh_u(I1,j,2), want, thr=1.0e-10*want, &
                    more="zonal diffusivity at "//int_str(I1)//","//int_str(j))
  enddo ; enddo
  do J1=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    want = 100.0 + 0.5*sqrt((400.0 + 30.0*real(i) + 50.0*real(J1)) * (400.0 + 30.0*real(i) + 50.0*real(J1+1)))
    call check_real(error, kh_v(i,J1,2), want, thr=1.0e-10*want, &
                    more="meridional diffusivity at "//int_str(i)//","//int_str(J1))
  enddo ; enddo
  call check(error, maxval(abs(kh_u(:,:,fx%GV%ke+1) - kh_u(:,:,2))) == 0.0, .true., &
             more="the diffusivity does not vary in the vertical")
  err = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    want = 0.25 * ((kh_u(i-1,j,2) + kh_u(i,j,2)) + (kh_v(i,j-1,2) + kh_v(i,j,2)))
    err = max(err, abs(st%MEKE%Kh_diff(i,j)*fx%US%L_to_m**2*fx%US%s_to_T - want))
  enddo ; enddo
  call check_real(error, err, 0.0, thr=1.0e-12*maxval(kh_u), &
                  more="the diffusivity for the MEKE is the mean of the diffusivities of the faces")
  call finish(fx, st)
end subroutine test_meke

!> Check the QG Leith diffusivity, which replaces the diffusivity at the interfaces 1 to nz with the one that the
!! variable mixing calculates (here prescribed), while the bottom interface keeps the background diffusivity.  The
!! state has flat layers, so that the Visbeck diffusivity, which QG Leith needs, adds nothing to the background.
subroutine test_qg_leith(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, allocatable :: kh_u(:,:,:), kh_v(:,:,:) ! The diffusivities [m2 s-1]
  real :: err_u, err_v ! The largest differences of the diffusivities [m2 s-1]
  integer :: i, j, k, nz

  call setup(fx, st, "gm_qg_leith", std_lines(100.0, [character(len=60) :: 'USE_GME = True', &
             'USE_VARIABLE_MIXING = True', 'KHTH_SLOPE_CFF = 0.1', 'USE_QG_LEITH_GM = True', &
             'USE_STORED_SLOPES = True', 'USE_SIMPLER_EADY_GROWTH_RATE = True']), &
             [0.0, 0.0, 0.0, 0.0], 0.0, 1, .true.)
  nz = fx%GV%ke
  call check(error, allocated(st%VM%KH_u_QG) .and. allocated(st%VM%KH_v_QG), .true., &
             more="the QG Leith diffusivities are allocated")
  if (.not.(allocated(st%VM%KH_u_QG) .and. allocated(st%VM%KH_v_QG))) then
    call finish(fx, st) ; return
  endif
  do k=1,nz ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    st%VM%KH_u_QG(i,j,k) = qg_kh(i, j, k, 1) * fx%US%m_to_L**2*fx%US%T_to_s
  enddo ; enddo ; enddo
  do k=1,nz ; do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    st%VM%KH_v_QG(i,j,k) = qg_kh(i, j, k, 2) * fx%US%m_to_L**2*fx%US%T_to_s
  enddo ; enddo ; enddo
  call run_varmix(fx, st)
  call run_gm(fx, st)
  call read_kh(fx, st, kh_u, kh_v)
  err_u = 0.0 ; err_v = 0.0
  do k=1,nz
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
      err_u = max(err_u, abs(kh_u(i,j,k) - qg_kh(i, j, k, 1)))
    enddo ; enddo
    do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      err_v = max(err_v, abs(kh_v(i,j,k) - qg_kh(i, j, k, 2)))
    enddo ; enddo
  enddo
  call check_real(error, err_u, 0.0, thr=1.0e-12*1.0e3, more="the zonal diffusivities are the QG Leith ones")
  call check_real(error, err_v, 0.0, thr=1.0e-12*1.0e3, more="the meridional diffusivities are the QG Leith ones")
  call check_real(error, maxval(abs(kh_u(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec,nz+1) - 100.0)), 0.0, thr=1.0e-10, &
                  more="the zonal diffusivity at the bottom is the background")
  call check_real(error, maxval(abs(kh_v(fx%G%isc:fx%G%iec,fx%G%jsc-1:fx%G%jec,nz+1) - 100.0)), 0.0, thr=1.0e-10, &
                  more="the meridional diffusivity at the bottom is the background")
  call finish(fx, st)
end subroutine test_qg_leith

!> The prescribed QG Leith diffusivity at a u (dir = 1) or v (dir = 2) point and interface, in m2 s-1
real function qg_kh(i, j, k, dir)
  integer, intent(in) :: i   !< The i-index
  integer, intent(in) :: j   !< The j-index
  integer, intent(in) :: k   !< The interface index
  integer, intent(in) :: dir !< The direction of the face

  qg_kh = 200.0 + 10.0*real(i) + 20.0*real(j) + 30.0*real(k) + 5.0*real(dir)
end function qg_kh

!> Check the GEOMETRIC diffusivity from the MEKE, which is added to the diffusivity at u and v points, and which
!! also sets the MEKE diffusivity from the same expression
subroutine test_geometric(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, allocatable :: kh_u(:,:,:), kh_v(:,:,:) ! The diffusivities [m2 s-1]
  real :: want, snm, kh_a ! The expected diffusivity [m2 s-1], S*N [s-1] and the MEKE diffusivity [m2 s-1]
  integer :: i, j, I1, J1, id

  do id=1,2
    call setup(fx, st, "gm_geom"//int_str(id), std_lines(100.0, ([character(len=60) :: 'USE_GME = True', &
               'USE_MEKE = True', 'USE_SIMPLER_EADY_GROWTH_RATE = True', 'USE_STORED_SLOPES = True', &
               'MEKE_GEOMETRIC = True', 'MEKE_GEOMETRIC_ALPHA = 0.1', &
               'MEKE_GEOMETRIC_EPSILON = 1.0e-6', 'USE_KH_IN_MEKE = True', &
               merge('MEKE_GEOMETRIC_ANSWER_DATE = 20180101', 'MEKE_GEOMETRIC_ANSWER_DATE = 20250101', id == 1)])), &
               [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
    allocate(st%MEKE%Kh(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    allocate(st%MEKE%Kh_diff(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    allocate(st%MEKE%MEKE(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    allocate(st%MEKE%Rd_dx_h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=-1.0)
    allocate(st%MEKE%Le(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=1.0e4*fx%US%m_to_L)
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      st%MEKE%MEKE(i,j) = (0.01 + 0.002*real(j))*fx%US%m_s_to_L_T**2
    enddo ; enddo
    call run_varmix(fx, st)
    ! The diffusivity for the MEKE is only found when averaging is enabled
    call enable_averaging(dt_s*fx%US%s_to_T, fx%Time, fx%diag)
    call run_gm(fx, st)
    call disable_averaging(fx%diag)
    call read_kh(fx, st, kh_u, kh_v)
    do j=fx%G%jsc,fx%G%jec ; do I1=fx%G%isc-1,fx%G%iec
      snm = st%VM%SN_u(I1,j)*fx%US%s_to_T
      want = 100.0 + 0.1 * (0.01 + 0.002*real(j)) / (snm + 1.0e-6) * fx%G%OBCmaskCu(I1,j)
      call check_real(error, kh_u(I1,j,2), want, thr=1.0e-9*want, &
                      more="zonal diffusivity at "//int_str(I1)//","//int_str(j))
    enddo ; enddo
    do J1=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
      snm = st%VM%SN_v(i,J1)*fx%US%s_to_T
      want = 100.0 + 0.1 * (0.01 + 0.002*(real(J1)+0.5)) / (snm + 1.0e-6) * fx%G%OBCmaskCv(i,J1)
      call check_real(error, kh_v(i,J1,2), want, thr=1.0e-9*want, &
                      more="meridional diffusivity at "//int_str(i)//","//int_str(J1))
    enddo ; enddo
    ! The diffusivity of the MEKE from the mean of the S*N at the four faces
    i = fx%G%isc+1 ; j = fx%G%jsc+1
    snm = 0.25*((st%VM%SN_u(i,j)+st%VM%SN_u(i-1,j)) + (st%VM%SN_v(i,j)+st%VM%SN_v(i,j-1))) * fx%US%s_to_T
    kh_a = 0.1 * (0.01 + 0.002*real(j)) / (snm + 1.0e-6)
    call check_real(error, st%MEKE%Kh(i,j)*fx%US%L_to_m**2*fx%US%s_to_T, kh_a, thr=1.0e-9*kh_a, &
                    more="the MEKE diffusivity is set from S*N")
    call check_real(error, st%MEKE%Rd_dx_h(i,j), st%VM%Rd_dx_h(i,j), thr=0.0, more="Rd/dx is passed to the MEKE")
    call check(error, st%MEKE%Kh_diff(i,j) > 0.0, .true., more="the diffusivity for MEKE is set")
    call finish(fx, st)
  enddo
end subroutine test_geometric

!> The largest residual of the equation that the FGNV streamfunction solves, at the interior faces and interfaces
!! of a state with flat layers of equal height dz, in which hN2(K) = g * drho(K) / rho0 and c2(k) = gamma * c**2 / dz
!! is the same for every layer of a face:
!!   hN2(K) * (psi(K) - (1+gamma) * psi0(K)) = c2(k-1) * (psi(K-1) - psi(K)) + c2(k) * (psi(K+1) - psi(K)),
!! where psi(K) is the sum of the transports below interface K, psi0 is the streamfunction of expected_sfn and c is
!! the wave speed at the face, the larger of c_min and the mean of the first baroclinic wave speeds of the two
!! columns.  The residuals and the scale of the terms, max |hN2 * (1+gamma) * psi0|, are in m4 s-3.
subroutine fgnv_residual(fx, st, Kh, gamma, c_min, resid, scale)
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  type(gm_state),          intent(in)  :: st    !< The state, after the run
  real,                    intent(in)  :: Kh    !< The diffusivity [m2 s-1]
  real,                    intent(in)  :: gamma !< The FGNV_FILTER_SCALE [nondim]
  real,                    intent(in)  :: c_min !< The minimum wave speed [m s-1]
  real,                    intent(out) :: resid(2) !< The largest residuals of the u and v faces [m4 s-3]
  real,                    intent(out) :: scale(2) !< The largest terms of the u and v faces [m4 s-3]
  real :: psi(fx%GV%ke+1), psi0(fx%GV%ke+1) ! The streamfunction and the one without the filter [m3 s-1]
  real :: hN2(fx%GV%ke+1) ! The height times the buoyancy frequency squared [m s-2]
  real :: c, c2  ! The wave speed [m s-1] and the coupling c2 [m s-2]
  real :: gmks, rho0 ! Gravity [m s-2] and the Boussinesq reference density [kg m-3]
  integer :: n, i, j, K, nz, i0, i1, j0, j1

  nz = fx%GV%ke
  gmks = fx%GV%g_Earth_Z_T2 * fx%US%Z_to_m * fx%US%s_to_T**2
  rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  hN2(:) = 0.0
  do K=2,nz ; hN2(K) = gmks * drho_at(fx, st, K, .true.) / rho0 ; enddo
  resid(:) = 0.0 ; scale(:) = 0.0
  do n=1,2
    if (n == 1) then ; i0 = fx%G%isc-1 ; i1 = fx%G%iec ; j0 = fx%G%jsc ; j1 = fx%G%jec
    else ; i0 = fx%G%isc ; i1 = fx%G%iec ; j0 = fx%G%jsc ; j1 = fx%G%jec-1 ; endif
    do j=j0,j1 ; do i=i0,i1
      psi(:) = 0.0
      do K=nz,1,-1
        if (n == 1) then ; psi(K) = psi(K+1) + st%CDp%uhGM(i,j,K)*st%uh_conv
        else ; psi(K) = psi(K+1) + st%CDp%vhGM(i,j,K)*st%uh_conv ; endif
      enddo
      call expected_sfn(fx, st, Kh, no_taper, n, i, j, psi0)
      if (n == 1) then ; c = 0.5*(st%VM%cg1(i,j) + st%VM%cg1(i+1,j)) * fx%US%L_T_to_m_s
      else ; c = 0.5*(st%VM%cg1(i,j) + st%VM%cg1(i,j+1)) * fx%US%L_T_to_m_s ; endif
      c2 = gamma * max(c_min, c)**2 / dz_m
      do K=2,nz
        resid(n) = max(resid(n), abs(hN2(K)*(psi(K) - (1.0+gamma)*psi0(K)) - &
                                     (c2*(psi(K-1) - psi(K)) + c2*(psi(K+1) - psi(K)))))
        scale(n) = max(scale(n), abs(hN2(K)*(1.0+gamma)*psi0(K)))
      enddo
    enddo ; enddo
  enddo
end subroutine fgnv_residual

!> Check the FGNV streamfunction in a state with flat layers and density gradients in x and y.  With no smoothing
!! (FGNV_FILTER_SCALE = 0) it is the same as the usual one, and otherwise it solves the elliptic equation of
!! fgnv_residual in both directions, has no net transport in a column (a streamfunction that vanishes at the surface
!! and bottom) and gives a weaker transport that is smoother in the vertical.
subroutine test_fgnv(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, parameter :: gammas(5) = [0.0, 0.0, 1.0, 100.0, 2.0] ! The FGNV_FILTER_SCALE of the cases [nondim]
  real, allocatable :: uh1(:,:,:) ! The transports of the usual streamfunction [H L2 T-1]
  real :: tot, rough(4) ! The largest net column transport [H L2 T-1] and the roughness of the transports
                        ! of each case, the sum over faces of the squared differences of adjacent layers [H2 L4 T-2]
  real :: nrm(4) ! The sum over faces and layers of the squared transports of each case [H2 L4 T-2]
  real :: resid(2), scale(2) ! The residuals of the elliptic equation and their scales [m4 s-3]
  integer :: ic, I1, j, k

  rough(:) = 0.0 ; nrm(:) = 0.0
  do ic=1,5
    if (ic == 1) then
      call setup(fx, st, "gm_fgnv1", std_lines(1.0e3, [character(len=60) :: 'USE_VARIABLE_MIXING = True']), &
                 [0.0, 0.0, 0.0, 0.0], 0.5, 1, .true., rampy=0.4)
    else
      call setup(fx, st, "gm_fgnv"//int_str(ic), std_lines(1.0e3, [character(len=60) :: &
                 'USE_VARIABLE_MIXING = True', 'KHTH_USE_FGNV_STREAMFUNCTION = True', &
                 'FGNV_FILTER_SCALE = '//real_str(gammas(ic))]), [0.0, 0.0, 0.0, 0.0], 0.5, 1, .true., rampy=0.4)
    endif
    call run_varmix(fx, st)
    call run_gm(fx, st)
    tot = 0.0
    do j=fx%G%jsc,fx%G%jec ; do I1=fx%G%isc-1,fx%G%iec
      tot = max(tot, abs(sum(st%CDp%uhGM(I1,j,:))))
      if (ic > 1) then
        do k=2,fx%GV%ke
          rough(ic-1) = rough(ic-1) + (st%CDp%uhGM(I1,j,k) - st%CDp%uhGM(I1,j,k-1))**2
        enddo
        nrm(ic-1) = nrm(ic-1) + sum(st%CDp%uhGM(I1,j,:)**2)
      endif
    enddo ; enddo
    call check_real(error, tot, 0.0, thr=1.0e-12*maxval(abs(st%CDp%uhGM)), &
                    more="case "//int_str(ic)//": the streamfunction vanishes at the bottom")
    if (ic == 1) then
      uh1 = st%CDp%uhGM
      call check(error, maxval(abs(uh1)) > 0.0, .true., more="there is a transport")
    else
      call fgnv_residual(fx, st, 1.0e3, gammas(ic), 0.0, resid, scale)
      call check(error, minval(scale) > 0.0, .true., more="case "//int_str(ic)//": the terms are not zero")
      call check_real(error, resid(1), 0.0, thr=1.0e-10*scale(1), &
                      more="case "//int_str(ic)//": the zonal streamfunction solves the FGNV equation")
      call check_real(error, resid(2), 0.0, thr=1.0e-10*scale(2), &
                      more="case "//int_str(ic)//": the meridional streamfunction solves the FGNV equation")
    endif
    if (ic == 2) then
      call check_real(error, maxval(abs(st%CDp%uhGM - uh1)), 0.0, thr=1.0e-9*maxval(abs(uh1)), &
                      more="no filtering gives the usual transport")
    elseif (ic > 2) then
      call check(error, maxval(abs(st%CDp%uhGM)) < maxval(abs(uh1)), .true., &
                 more="case "//int_str(ic)//": the filtered transport is weaker")
      ! The roughness is compared after dividing by the size of the transport, as a filter that only reduced the
      ! transport would also reduce the roughness.
      call check(error, rough(ic-1)/nrm(ic-1) < rough(1)/nrm(1), .true., &
                 more="case "//int_str(ic)//": the filtered transport is smoother in the vertical")
    endif
    call finish(fx, st)
  enddo
end subroutine test_fgnv

!> Check that FGNV_C_MIN is used as the minimum wave speed of the FGNV streamfunction, which the module documents as
!! c = max(c_min, c_g).  Known bug #330: FGNV_C_MIN is read but never used, so the streamfunction
!! solves the equation with the first baroclinic wave speed, and this test fails until the bug is fixed.
subroutine test_fgnv_cmin(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, parameter :: c_min = 10.0 ! The minimum wave speed [m s-1]
  real :: resid(2), scale(2) ! The residuals of the elliptic equation and their scales [m4 s-3]

  call setup(fx, st, "gm_fgnv_cmin", std_lines(1.0e3, [character(len=60) :: &
             'USE_VARIABLE_MIXING = True', 'KHTH_USE_FGNV_STREAMFUNCTION = True', 'FGNV_FILTER_SCALE = 2.0', &
             'FGNV_C_MIN = '//real_str(c_min)]), [0.0, 0.0, 0.0, 0.0], 0.5, 1, .true., rampy=0.4)
  call run_varmix(fx, st)
  call run_gm(fx, st)
  call check(error, maxval(st%VM%cg1)*fx%US%L_T_to_m_s < 0.5*c_min, .true., &
             more="the minimum wave speed is larger than the wave speeds of the state")
  call fgnv_residual(fx, st, 1.0e3, 2.0, c_min, resid, scale)
  call check(error, minval(scale) > 0.0, .true., more="the terms are not zero")
  call check_real(error, resid(1), 0.0, thr=1.0e-10*scale(1), &
                  more="the zonal streamfunction uses FGNV_C_MIN (bug #330)")
  call check_real(error, resid(2), 0.0, thr=1.0e-10*scale(2), &
                  more="the meridional streamfunction uses FGNV_C_MIN (bug #330)")
  call finish(fx, st)
end subroutine test_fgnv_cmin

!> Check the tridiagonal solver of the streamfunction by multiplying the solution by the matrix of the equation
!! that it solves: at an interior interface K, N2(K) * (psi(K) - psi_in(K)) = c2(K-1) * (psi(K-1) - psi(K))
!! + c2(K) * (psi(K+1) - psi(K)), with psi = 0 at the surface and bottom, which becomes the input at all of the
!! interfaces for c2 = 0, and decays toward zero in the interior with strong coupling
subroutine test_solver(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: nk = 6 ! The number of layers
  real :: c2(nk), hN2(nk+1), sfn(nk+1), sfn_in(nk+1) ! The wave speed term, N2 term, solution and input [arbitrary]
  real :: resid ! The largest residual of the equation [arbitrary]
  integer :: K

  hN2 = [0.0, 2.0, 1.0, 3.0, 0.5, 1.5, 0.0]
  sfn_in = [0.0, 1.0, -2.0, 0.5, 3.0, 1.0, 0.0]
  c2 = [1.0, 0.5, 2.0, 1.0, 0.25, 1.5]
  sfn = sfn_in
  call streamfn_solver(nk, c2, hN2, sfn)
  call check_real(error, sfn(1), 0.0, thr=0.0, more="the streamfunction is zero at the surface")
  call check_real(error, sfn(nk+1), 0.0, thr=0.0, more="the streamfunction is zero at the bottom")
  resid = 0.0
  do K=2,nk
    resid = max(resid, abs(hN2(K)*(sfn(K) - sfn_in(K)) - (c2(K-1)*(sfn(K-1) - sfn(K)) + c2(K)*(sfn(K+1) - sfn(K)))))
  enddo
  call check_real(error, resid, 0.0, thr=1.0e-13, more="the solution satisfies the tridiagonal equation")
  sfn = sfn_in ; c2 = 0.0
  call streamfn_solver(nk, c2, hN2, sfn)
  call check_real(error, maxval(abs(sfn - sfn_in)), 0.0, thr=1.0e-14, more="no coupling returns the input")
  sfn = sfn_in ; c2 = 1.0e6
  call streamfn_solver(nk, c2, hN2, sfn)
  call check(error, maxval(abs(sfn)) < 1.0e-4*maxval(abs(sfn_in)), .true., more="strong coupling gives a small result")
end subroutine test_solver

!> Check the detangling of jagged layers, which adds to the diffusivity of the interfaces where the layers are
!! jagged, with a checkerboard thickness, and not where the layer thicknesses are smooth.  A layered state shows the
!! diffusivity directly, as its streamfunction is the diffusivity times the slope of the interface, so the diffusivity
!! at an interface is recovered from the sum of the transports below it.  The interfaces 2 and 4 of the checkerboard
!! state are displaced by 150 m, so that the layers 2 to 4 have heights of 50 and 350 m at the two sides of every
!! face, and the interfaces 3 and 5 are flat.  The jaggedness of a layer is ((h2-h1)/(h2+h1))**2, with the thinner
!! height h1 increased near the boundaries to max(h1, h2 - min(the heights above and below the layer in the thinner
!! column)), which is 150 m for layer 4, 200 m above the bottom.  The diffusivity of a layer is Kh_scale times the CFL
!! limit times the square of its jaggedness, where Kh_scale is 0.5, or 0.5 * dt / DETANGLE_TIMESCALE if that is longer
!! than the time step, and is given to the interfaces around the layer in proportion to their squared slopes, so all
!! of it goes to the sloping interfaces 2 (from layer 2) and 4 (from layers 3 and 4).  The diffusivity of an interface
!! is the larger of this and the background, which gives, for the CFL limit of 1e6 m2 s-1,
!! 0.5e6 * 0.75**4 = 158203.125 m2 s-1 at interface 2 and 0.5e6 * (0.75**4 + 0.4**4) = 171003.125 m2 s-1 at
!! interface 4.  The state is the same in x and y, so the meridional transports give the same diffusivities.
subroutine test_detangle(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real :: cfl, sfn, slope, flen, kh_scale ! The CFL limit [m2 s-1], the streamfunction [m3 s-1], slope [nondim],
                                          ! the length of a face [m] and the scale of the detangling [nondim]
  real :: want(2), err(2,2), sc ! The expected diffusivities at interfaces 2 and 4 [m2 s-1], the largest differences
                                ! from them for u and v faces and the scale of the diffusivities [m2 s-1]
  integer :: ic, i, j, k, n, Ki, nfaces

  cfl = 0.25*0.8 / (dt_s * 2.0/(1.0e5)**2)
  do ic=0,3
    select case (ic)
      case (0) ; call setup(fx, st, "gm_detangle0", std_lines(100.0, [character(len=60) :: 'DEBUG = False']), &
                            [150.0, 0.0, 150.0, 0.0], 0.0, 2, .false.)
      case (1) ; call setup(fx, st, "gm_detangle1", std_lines(100.0, [character(len=60) :: &
                            'DETANGLE_INTERFACES = True']), [150.0, 0.0, 150.0, 0.0], 0.0, 2, .false.)
      case (2) ; call setup(fx, st, "gm_detangle2", std_lines(100.0, [character(len=60) :: &
                            'DETANGLE_INTERFACES = True', 'DETANGLE_TIMESCALE = 1.0e4']), &
                            [150.0, 0.0, 150.0, 0.0], 0.0, 2, .false.)
      case (3) ; call setup(fx, st, "gm_detangle3", std_lines(100.0, [character(len=60) :: &
                            'DETANGLE_INTERFACES = True']), [2.0, 2.0, 2.0, 2.0], 0.0, 1, .false.)
    end select
    call run_gm(fx, st)
    kh_scale = 0.5 ; if (ic == 2) kh_scale = 0.5 * dt_s / 1.0e4
    want(1) = kh_scale * cfl * 0.75**4 ; want(2) = kh_scale * cfl * (0.75**4 + 0.4**4)
    if ((ic == 0) .or. (ic == 3)) want(:) = 100.0
    err(:,:) = 0.0 ; nfaces = 0
    do n=1,2 ; do Ki=1,2
      if ((ic == 3) .and. (Ki == 2)) cycle
      k = 2*Ki ! The interfaces 2 and 4, or interface 2 for the smooth state
      do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
        if (n == 1) then
          if ((j < fx%G%jsc) .or. (i < fx%G%isc-1)) cycle
          flen = fx%G%dyCu(i,j)*fx%US%L_to_m
          slope = (eta_m(fx, st, k, i+1, j) - eta_m(fx, st, k, i, j)) / (fx%G%dxCu(i,j)*fx%US%L_to_m)
          sfn = sum(st%CDp%uhGM(i,j,k:fx%GV%ke)) * st%uh_conv
        else
          ! The faces at the walls have no flow
          if ((i < fx%G%isc) .or. (j < fx%G%jsc) .or. (j >= fx%G%jec)) cycle
          flen = fx%G%dxCv(i,j)*fx%US%L_to_m
          slope = (eta_m(fx, st, k, i, j+1) - eta_m(fx, st, k, i, j)) / (fx%G%dyCv(i,j)*fx%US%L_to_m)
          sfn = sum(st%CDp%vhGM(i,j,k:fx%GV%ke)) * st%uh_conv
        endif
        ! The diffusivity [m2 s-1]
        err(Ki,n) = max(err(Ki,n), abs(-sfn / (flen*slope) - want(Ki))) ; nfaces = nfaces + 1
      enddo ; enddo
    enddo ; enddo
    sc = maxval(want)
    call check(error, nfaces > 0, .true., more="case "//int_str(ic)//": there are faces to check")
    call check_real(error, err(1,1), 0.0, thr=1.0e-9*sc, &
                    more="case "//int_str(ic)//": the zonal diffusivity at interface 2")
    call check_real(error, err(1,2), 0.0, thr=1.0e-9*sc, &
                    more="case "//int_str(ic)//": the meridional diffusivity at interface 2")
    if (ic /= 3) then
      call check_real(error, err(2,1), 0.0, thr=1.0e-9*sc, &
                      more="case "//int_str(ic)//": the zonal diffusivity at interface 4")
      call check_real(error, err(2,2), 0.0, thr=1.0e-9*sc, &
                      more="case "//int_str(ic)//": the meridional diffusivity at interface 4")
    endif
    call finish(fx, st)
  enddo
end subroutine test_detangle

!> The rate of release of potential energy by the diffusion of flat layers in a cell, in W m-2, which is
!! -g * Kh * drho * S**2 at each interior interface, with the density jump drho across it, and the squared slope of
!! the density surfaces S**2 = Sx**2 + Sy**2, with the squares of the slopes in each direction averaged over the two
!! faces of the cell (from rho0 * h * N**2 * S**2 * Kh for h N**2 = g drho / rho0).  The slopes are those of
!! expected_sfn, and are zero at the walls.
real function pe_release(fx, st, Kh, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(gm_state),          intent(in) :: st !< The state
  real,                    intent(in) :: Kh !< The diffusivity [m2 s-1]
  integer,                 intent(in) :: i  !< The i-index of the cell
  integer,                 intent(in) :: j  !< The j-index of the cell
  real :: psi(fx%GV%ke+1,4) ! The streamfunctions of the four faces of the cell [m3 s-1]
  real :: flen(4)           ! The lengths of the faces [m]
  real :: gmks, s2          ! Gravity [m s-2] and the sum of the mean squared slopes [nondim]
  integer :: K

  call expected_sfn(fx, st, Kh, no_taper, 1, i-1, j, psi(:,1))
  call expected_sfn(fx, st, Kh, no_taper, 1, i, j, psi(:,2))
  call expected_sfn(fx, st, Kh, no_taper, 2, i, j-1, psi(:,3))
  call expected_sfn(fx, st, Kh, no_taper, 2, i, j, psi(:,4))
  flen(1) = fx%G%dyCu(i-1,j)*fx%US%L_to_m ; flen(2) = fx%G%dyCu(i,j)*fx%US%L_to_m
  flen(3) = fx%G%dxCv(i,j-1)*fx%US%L_to_m ; flen(4) = fx%G%dxCv(i,j)*fx%US%L_to_m
  gmks = fx%GV%g_Earth_Z_T2 * fx%US%Z_to_m * fx%US%s_to_T**2
  pe_release = 0.0
  do K=2,fx%GV%ke
    s2 = 0.5 * (((psi(K,1)/flen(1))**2 + (psi(K,2)/flen(2))**2) + ((psi(K,3)/flen(3))**2 + (psi(K,4)/flen(4))**2)) / &
         Kh**2
    pe_release = pe_release - gmks * Kh * drho_at(fx, st, K, .true.) * s2
  enddo
end function pe_release

!> Check the energy source of the MEKE from the GM, in its streamfunction form and its alternate form, which has no
!! potential energy changes from the interface heights, in each cell of a state with flat layers and density
!! gradients in x and y.  The streamfunction form is the rate of release of potential energy of pe_release.  The
!! alternate form is documented as rho0 * h * S**2 * N**2 * kappa, but its code takes 0.25 times the sum of the four
!! faces of a cell, which is half of the release (question #329).  Until it is settled whether this
!! is intended, the test only checks that the alternate form is proportional to the release in every cell, so that
!! its terms in x and y have the right weights, with a factor between 0.5 (the current code) and 1.  The answer date
!! only changes the order of the sums, and the work bug only the sign of the top layer in the streamfunction form.
subroutine test_gm_src(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, parameter :: kh = 1.0e3 ! The diffusivity [m2 s-1]
  real, allocatable :: src(:,:,:) ! The energy sources of the cells of the cases [W m-2]
  real, allocatable :: phys(:,:)  ! The release of potential energy of the cells [W m-2]
  real :: ratio, rmin, rmax ! The ratio of the alternate source to the release, and its extremes [nondim]
  integer :: ic, i, j, is, ie, js, je

  do ic=1,4
    select case (ic)
      case (1) ; call setup(fx, st, "gm_src1", std_lines(kh, [character(len=60) :: 'USE_GM_WORK_BUG = False']), &
                            [0.0, 0.0, 0.0, 0.0], 0.5, 1, .true., rampy=0.4)
      case (2) ; call setup(fx, st, "gm_src2", std_lines(kh, [character(len=60) :: 'USE_GM_WORK_BUG = True']), &
                            [0.0, 0.0, 0.0, 0.0], 0.5, 1, .true., rampy=0.4)
      case (3) ; call setup(fx, st, "gm_src3", std_lines(kh, [character(len=60) :: 'MEKE_GM_SRC_ALT = True']), &
                            [0.0, 0.0, 0.0, 0.0], 0.5, 1, .true., rampy=0.4)
      case (4) ; call setup(fx, st, "gm_src4", std_lines(kh, [character(len=60) :: 'MEKE_GM_SRC_ALT = True', &
                            'MEKE_GM_SRC_ANSWER_DATE = 20230101']), [0.0, 0.0, 0.0, 0.0], 0.5, 1, .true., rampy=0.4)
    end select
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    if (ic == 1) allocate(src(is:ie,js:je,4), phys(is:ie,js:je))
    allocate(st%MEKE%GM_src(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    call run_gm(fx, st)
    src(:,:,ic) = st%MEKE%GM_src(is:ie,js:je) * fx%US%RZ3_T3_to_W_m2*fx%US%L_to_Z**2
    if (ic == 1) then
      do j=js,je ; do i=is,ie ; phys(i,j) = pe_release(fx, st, kh, i, j) ; enddo ; enddo
    endif
    call finish(fx, st)
  enddo
  call check(error, maxval(phys) < 0.0, .true., more="the expected release of potential energy is negative")
  call check(error, maxval(phys) > 0.5*minval(phys), .true., more="the release differs from cell to cell")
  call check_real(error, maxval(abs(src(:,:,1) / phys(:,:) - 1.0)), 0.0, thr=1.0e-5, &
                  more="the GM source of each cell is the release of potential energy")
  rmin = 1.0e30 ; rmax = -1.0e30
  do j=js,je ; do i=is,ie
    ratio = src(i,j,3) / phys(i,j) ; rmin = min(rmin, ratio) ; rmax = max(rmax, ratio)
  enddo ; enddo
  call check_real(error, rmax - rmin, 0.0, thr=1.0e-5, &
                  more="the alternate GM source is proportional to the release of potential energy")
  call check(error, (rmin >= 0.5 - 1.0e-5) .and. (rmax <= 1.0 + 1.0e-5), .true., &
             more="the alternate GM source is between 0.5 and 1 times the release (#329)")
  call check_real(error, maxval(abs(src(:,:,4) - src(:,:,3))), 0.0, thr=1.0e-12*maxval(abs(src(:,:,3))), &
                  more="the answer date only changes the arithmetic")
  call check(error, maxval(abs(src(:,:,2) - src(:,:,1))) > 1.0e-6*maxval(abs(src(:,:,1))), .true., &
             more="the work bug changes the source")
end subroutine test_gm_src

!> Check that the alternate form of the GM energy source, MEKE_GM_SRC_ALT, gives a source in a layered model (without
!! an equation of state), where the slopes of the interfaces release potential energy and the default form gives the
!! release exactly (see test_layered).  Known bug #331: the slopes and stratification that the
!! alternate form uses are only set with an equation of state, so the source is 0 without a warning, and this test
!! fails until the bug is fixed.  As the factor of the alternate form is in question (#329), the
!! test only checks that the source is negative in every cell and that its total is between 0.4 and 1.1 times that
!! of the default form.
subroutine test_src_alt_layered(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real :: src(2), smax(2) ! The total and the largest energy sources of the two forms [R Z L2 T-3 ~> W m-2]
  integer :: ic, is, ie, js, je

  do ic=1,2
    call setup(fx, st, "gm_src_alt_layered"//int_str(ic), std_lines(1.0e3, [character(len=60) :: &
               'DEBUG = False', flag('MEKE_GM_SRC_ALT', ic == 2)]), [2.0, 2.0, 2.0, 2.0], 0.0, 1, .false.)
    is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
    allocate(st%MEKE%GM_src(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    call run_gm(fx, st)
    src(ic) = sum(st%MEKE%GM_src(is:ie,js:je)) ; smax(ic) = maxval(st%MEKE%GM_src(is:ie,js:je))
    call finish(fx, st)
  enddo
  call check(error, smax(1) < 0.0, .true., more="the default form of the GM source is negative in every cell")
  call check(error, smax(2) < 0.0, .true., &
             more="the alternate form of the GM source is negative in every cell (bug #331)")
  ! Both totals are negative, so the bounds of src(2) are in reverse order.
  call check(error, (src(2) <= 0.4*src(1)) .and. (src(2) >= 1.1*src(1)), .true., &
             more="the alternate form gives 0.4 to 1.1 times the default source (bug #331)")
end subroutine test_src_alt_layered

!> Check the SKEB dissipation from the GM work, whose thickness-weighted vertical sum is -skeb_gm_coef times the
!! work of the GM
subroutine test_skeb(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real :: diss, work ! The sum of the dissipation over a column and the GM work [R Z L2 T-3 ~> W m-2]
  integer :: i, j, k, ic

  do ic=1,2
    ! The second case has no stored slopes
    if (ic == 1) call setup(fx, st, "gm_skeb1", std_lines(1.0e3, [character(len=60) :: 'USE_VARIABLE_MIXING = True', &
               'KHTH_USE_EBT_STRUCT = True', 'USE_STORED_SLOPES = True', 'KHTH_SLOPE_CFF = 0.1', &
               'USE_SIMPLER_EADY_GROWTH_RATE = True']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
    if (ic == 2) call setup(fx, st, "gm_skeb2", std_lines(1.0e3, [character(len=60) :: 'USE_VARIABLE_MIXING = True', &
               'KHTH_USE_EBT_STRUCT = True']), [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
    allocate(st%MEKE%GM_src(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    allocate(st%STOCH%skeb_diss(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
    st%STOCH%skeb_use_gm = .true. ; st%STOCH%skeb_gm_coef = 0.5
    call run_varmix(fx, st)
    call run_gm(fx, st)
    call check(error, maxval(abs(st%MEKE%GM_src)) > 0.0, .true., more="there is GM work")
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      diss = 0.0
      do k=1,fx%GV%ke
        diss = diss + st%STOCH%skeb_diss(i,j,k) * st%h(i,j,k)
      enddo
      ! The thicknesses have changed by the diffusion, so compare with a loose tolerance
      work = st%MEKE%GM_src(i,j)
      call check_real(error, (diss*fx%GV%H_to_RZ) / (-0.5*work), 1.0, thr=1.0e-3, &
                      more="case "//int_str(ic)//": SKEB dissipation at "//int_str(i)//","//int_str(j))
    enddo ; enddo
    call finish(fx, st)
  enddo
end subroutine test_skeb

!> Check the Stanley parameterization, which adds to the density gradients along the layers the gradient of
!! 0.5 * d2rho/dT2 * varT, the rectified effect of the subgridscale temperature variance varT.  With a linear equation
!! of state the second derivative is 0, so it has no effect.  With the nonlinear equation of state WRIGHT_FULL, flat
!! layers of uniform temperature and salinity and a temperature variance that varies in x and y, the only density
!! gradients along the layers are those of the parameterization, 0.5 * d2rho/dT2 * (varT(b) - varT(a)), with the
!! second derivative at the temperature and salinity of the interface and its pressure, which includes the surface
!! pressure.  The vertical density gradient is drho/dT times the temperature difference across the interface, with the
!! derivative at the same point, divided by the layer height, and the slope of the density surfaces follows from these
!! as in expected_sfn.  Without the parameterization this state has no transport.
subroutine test_stanley(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, parameter :: kh = 1.0e3 ! The diffusivity [m2 s-1]
  real, parameter :: t_lay(5) = [20.0, 15.0, 10.0, 6.0, 3.0] ! The temperatures of the layers [degC]
  real, parameter :: p_surf_pa = 1.0e5 ! The surface pressure [Pa]
  real, allocatable :: uh1(:,:,:) ! The transports without the parameterization [H L2 T-1]
  real, allocatable, target :: varT(:,:,:) ! The temperature variance [C2 ~> degC2]
  real, allocatable, target :: p_surf(:,:)   ! The surface pressure [R L2 T-2 ~> Pa]
  real :: T_K, S_K, p_K ! The temperature [C ~> degC], salinity [S ~> ppt] and pressure [R L2 T-2 ~> Pa] of an
                        ! interface
  real :: drho_dT, drho_dS ! The derivatives of density [R C-1 ~> kg m-3 degC-1] and [R S-1 ~> kg m-3 ppt-1]
  real :: d2_SS, d2_ST, d2_TT, d2_SP, d2_TP ! The second derivatives of density [various]
  real :: drdz(5), d2rho(5) ! The vertical density gradient [kg m-4] and d2rho/dT2 [kg m-3 degC-2] at interfaces
  real :: drdx, slope, want, err(2), scale(2) ! The horizontal density gradient [kg m-4], the slope [nondim], an
                                              ! expected transport, the largest differences and transports [m3 s-1]
  real :: psi(6), dvar, dxm, flen ! The streamfunction [m3 s-1], the difference of varT [degC2], the distance across
                                  ! a face and its length [m]
  integer :: ic, i, j, k, K1, n, i0, i1, j0, j1, nz

  do ic=1,4
    if (ic <= 2) then
      call setup(fx, st, "gm_stanley"//int_str(ic), std_lines(kh, ([character(len=60) :: &
                 'STOCH_EOS = True', flag('USE_STANLEY_GM', ic == 1)])), &
                 [0.0, 0.0, 0.0, 0.0], 0.5, 3, .true.)
    else
      call setup(fx, st, "gm_stanley"//int_str(ic), std_lines(kh, ([character(len=60) :: &
                 'STOCH_EOS = True', flag('USE_STANLEY_GM', ic == 3)])), &
                 [0.0, 0.0, 0.0, 0.0], 0.0, 1, .true., eqn_of_state="WRIGHT_FULL")
      do k=1,fx%GV%ke
        st%T(:,:,k) = t_lay(k) * fx%US%degC_to_C ; st%S(:,:,k) = 35.0 * fx%US%ppt_to_S
      enddo
    endif
    nz = fx%GV%ke
    allocate(varT(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz))
    do k=1,nz ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      varT(i,j,k) = (0.5 + 0.3*cos(2.0*pi*real(i - fx%G%isc)/6.0) + 0.2*cos(pi*(real(j - fx%G%jsc) + 0.5)/6.0)) * &
                    fx%US%degC_to_C**2
    enddo ; enddo ; enddo
    allocate(p_surf(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=p_surf_pa*fx%US%Pa_to_RL2_T2)
    st%tv%varT => varT ; st%tv%p_surf => p_surf
    call run_gm(fx, st)
    if (ic == 1) then
      uh1 = st%CDp%uhGM
    elseif (ic == 2) then
      call check(error, maxval(abs(uh1)) > 0.0, .true., more="there is a transport")
      call check_real(error, maxval(abs(st%CDp%uhGM - uh1)), 0.0, thr=1.0e-12*maxval(abs(uh1)), &
                      more="the temperature variance has no effect with a linear equation of state")
    elseif (ic == 4) then
      call check_real(error, maxval(abs(st%CDp%uhGM)) + maxval(abs(st%CDp%vhGM)), 0.0, thr=0.0, &
                      more="without the parameterization the nonlinear state has no transport")
    else
      ! The derivatives of density at the interfaces, which are the same in every column
      p_K = p_surf_pa*fx%US%Pa_to_RL2_T2
      do K1=2,nz
        p_K = p_K + (fx%GV%g_Earth*fx%GV%H_to_RZ) * (dz_m*fx%GV%m_to_H)
        T_K = 0.5*(st%T(fx%G%isc,fx%G%jsc,K1) + st%T(fx%G%isc,fx%G%jsc,K1-1)) ; S_K = 35.0 * fx%US%ppt_to_S
        call calculate_density_derivs(T_K, S_K, p_K, drho_dT, drho_dS, st%EOS)
        call calculate_density_second_derivs(T_K, S_K, p_K, d2_SS, d2_ST, d2_TT, d2_SP, d2_TP, st%EOS)
        drdz(K1) = (drho_dT * (st%T(fx%G%isc,fx%G%jsc,K1) - st%T(fx%G%isc,fx%G%jsc,K1-1))) * fx%US%R_to_kg_m3 / dz_m
        d2rho(K1) = d2_TT * fx%US%R_to_kg_m3 * fx%US%degC_to_C**2
      enddo
      call check(error, minval(drdz(2:nz)) > 0.0, .true., more="the nonlinear state is stably stratified")
      err(:) = 0.0 ; scale(:) = 0.0
      do n=1,2
        if (n == 1) then ; i0 = fx%G%isc-1 ; i1 = fx%G%iec ; j0 = fx%G%jsc ; j1 = fx%G%jec
        else ; i0 = fx%G%isc ; i1 = fx%G%iec ; j0 = fx%G%jsc ; j1 = fx%G%jec-1 ; endif
        do j=j0,j1 ; do i=i0,i1
          psi(:) = 0.0
          do K1=2,nz
            if (n == 1) then
              dvar = (varT(i+1,j,K1) - varT(i,j,K1)) * fx%US%C_to_degC**2
              dxm = fx%G%dxCu(i,j)*fx%US%L_to_m ; flen = fx%G%dyCu(i,j)*fx%US%L_to_m
            else
              dvar = (varT(i,j+1,K1) - varT(i,j,K1)) * fx%US%C_to_degC**2
              dxm = fx%G%dyCv(i,j)*fx%US%L_to_m ; flen = fx%G%dxCv(i,j)*fx%US%L_to_m
            endif
            drdx = 0.5 * d2rho(K1) * dvar / dxm
            slope = drdx / sqrt(drdx**2 + drdz(K1)**2)
            psi(K1) = -kh * flen * slope
          enddo
          do k=1,nz
            want = psi(k) - psi(k+1)
            if (n == 1) then
              err(n) = max(err(n), abs(st%CDp%uhGM(i,j,k)*st%uh_conv - want))
            else
              err(n) = max(err(n), abs(st%CDp%vhGM(i,j,k)*st%uh_conv - want))
            endif
            scale(n) = max(scale(n), abs(want))
          enddo
        enddo ; enddo
      enddo
      call check(error, minval(scale) > 1.0e-3, .true., more="the expected transports are not negligible")
      call check_real(error, err(1), 0.0, thr=1.0e-9*scale(1), &
                      more="the zonal transports follow the density gradients of the temperature variance")
      call check_real(error, err(2), 0.0, thr=1.0e-9*scale(2), &
                      more="the meridional transports follow the density gradients of the temperature variance")
    endif
    nullify(st%tv%varT, st%tv%p_surf) ; deallocate(varT, p_surf)
    call finish(fx, st)
  enddo
end subroutine test_stanley

!> Check that the debugging checksums do not change the results
subroutine test_debug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, allocatable :: uh1(:,:,:), h1(:,:,:) ! The transports [H L2 T-1 ~> m3 s-1 or kg s-1] and thicknesses
                                            ! [H ~> m or kg m-2] without debugging
  integer :: ic

  do ic=1,4
    call setup(fx, st, "gm_debug"//int_str(ic), std_lines(1.0e3, ([character(len=60) :: &
               'MEKE_GM_SRC_ALT = True', flag('DEBUG', mod(ic,2) == 0), &
               merge('RESOLN_SCALED_KHTH = True ', 'RESOLN_SCALED_KHTH = False', ic > 2), &
               'USE_VARIABLE_MIXING = True', 'USE_STORED_SLOPES = True', 'USE_SIMPLER_EADY_GROWTH_RATE = True', &
               'KHTH_SLOPE_CFF = 0.1'])), [2.0, 2.0, 2.0, 2.0], 0.5, 1, .true.)
    allocate(st%MEKE%GM_src(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    call run_varmix(fx, st)
    call run_gm(fx, st)
    if (mod(ic,2) == 1) then
      uh1 = st%CDp%uhGM ; h1 = st%h
    else
      ! The resolution function scales the diffusivity away in the second pair of cases
      if (ic == 2) call check(error, maxval(abs(uh1)) > 0.0, .true., more="there is a transport")
      call check_real(error, maxval(abs(st%CDp%uhGM - uh1)) + maxval(abs(st%h - h1)), 0.0, thr=0.0, &
                      more="case "//int_str(ic)//": debugging does not change the results")
    endif
    call finish(fx, st)
  enddo
end subroutine test_debug

!> Check that the diagnostics are registered and posted, that posting them does not change the results, and that
!! the values that are written to the file unit_test_diags.nc when the diagnostics are closed are right: the
!! transports are those of the continuity diagnostics, the work is the GM source of the MEKE, the streamfunctions
!! (with and without the limiters, which have no effect in this state) are the sums of the transports below each
!! interface, the slopes are -psi / (Kh * dy) and the diffusivities are KHTH.  The diag_table that the test fixture
!! writes asks for instantaneous values, and the file is written in single precision.
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(gm_state), target :: st
  real, parameter :: kh = 1.0e3 ! The diffusivity [m2 s-1]
  real, allocatable :: uh1(:,:,:), vh1(:,:,:), h1(:,:,:) ! The transports [H L2 T-1 ~> m3 s-1 or kg s-1] and
                                                        ! thicknesses [H ~> m or kg m-2] with the diagnostics
  real, allocatable :: src1(:,:) ! The GM source of the MEKE with the diagnostics [W m-2]
  real, allocatable :: want_u(:,:,:), want_v(:,:,:) ! Expected values at u and v points [various]
  real, allocatable :: want_t(:,:,:) ! Expected values at tracer points [various]
  real :: conv ! A conversion factor of the transports [various]
  integer :: ipass, ncid, i, j, k, is, ie, js, je, nz

  call setup(fx, st, "gm_diags", std_lines(kh, [character(len=60) :: 'USE_VARIABLE_MIXING = True', &
             'USE_MEKE = True', 'MEKE_GM_SRC_ALT = False']), [2.0, 2.0, 2.0, 2.0], 0.5, 1, .true.)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  call check(error, st%CS%id_uhGM > 0 .and. st%CS%id_vhGM > 0 .and. st%CS%id_GMwork > 0, .true., &
             more="the transports and the work are registered")
  call check(error, st%CS%id_KH_u > 0 .and. st%CS%id_KH_v > 0 .and. st%CS%id_KH_t > 0 .and. &
             st%CS%id_KH_u1 > 0 .and. st%CS%id_KH_v1 > 0 .and. st%CS%id_KH_t1 > 0, .true., &
             more="the diffusivities are registered")
  call check(error, st%CS%id_slope_x > 0 .and. st%CS%id_slope_y > 0 .and. st%CS%id_sfn_x > 0 .and. &
             st%CS%id_sfn_y > 0 .and. st%CS%id_sfn_unlim_x > 0 .and. st%CS%id_sfn_unlim_y > 0, .true., &
             more="the slopes and streamfunctions are registered")
  call check(error, allocated(st%CS%GMwork) .and. allocated(st%CS%diagSlopeX) .and. allocated(st%CS%diagSlopeY), &
             .true., more="the diagnostic arrays are allocated")
  allocate(st%MEKE%GM_src(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
  allocate(st%MEKE%Kh_diff(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
  st%CS%Use_KH_in_MEKE = .true. ; st%CS%MEKE_min_depth_diff = 1.0*fx%GV%m_to_H
  call run_varmix(fx, st)
  do ipass=1,2
    if (ipass == 2) then
      st%CS%id_uhGM = -1 ; st%CS%id_vhGM = -1 ; st%CS%id_GMwork = -1 ; st%CS%id_KH_u = -1 ; st%CS%id_KH_v = -1
      st%CS%id_KH_t = -1 ; st%CS%id_KH_u1 = -1 ; st%CS%id_KH_v1 = -1 ; st%CS%id_KH_t1 = -1
      st%CS%id_slope_x = -1 ; st%CS%id_slope_y = -1 ; st%CS%id_sfn_x = -1 ; st%CS%id_sfn_y = -1
      st%CS%id_sfn_unlim_x = -1 ; st%CS%id_sfn_unlim_y = -1
      st%h = st%h0 ; st%uhtr = 0.0 ; st%vhtr = 0.0
    endif
    ! The averaging interval ends at the end of the first output interval of the diag_table.
    call enable_averaging(dt_s*fx%US%s_to_T, set_time(post_secs), fx%diag)
    call run_gm(fx, st)
    call disable_averaging(fx%diag)
    if (ipass == 1) then
      uh1 = st%CDp%uhGM ; vh1 = st%CDp%vhGM ; h1 = st%h
      src1 = st%MEKE%GM_src(is:ie,js:je) * fx%US%RZ3_T3_to_W_m2*fx%US%L_to_Z**2
    endif
  enddo
  call check(error, maxval(abs(uh1)) > 0.0, .true., more="there is a transport")
  call check_real(error, maxval(abs(st%CDp%uhGM - uh1)) + maxval(abs(st%CDp%vhGM - vh1)) + maxval(abs(st%h - h1)), &
                  0.0, thr=0.0, more="the diagnostics do not change the results")

  ! Close the diagnostics, which writes the file, and read it back.
  call diag_mediator_end(set_time(post_secs), fx%diag, end_diag_manager=.true.)
  call nc_check(nf90_open("unit_test_diags.nc", NF90_NOWRITE, ncid), "opening unit_test_diags.nc")

  ! The transports, in kg s-1
  conv = fx%GV%H_to_kg_m2 * fx%US%L_to_m**2 * fx%US%s_to_T
  call check_diag_u(error, ncid, "uhGM", uh1(is-1:ie,js:je,:) * conv)
  call check_diag_v(error, ncid, "vhGM", vh1(is:ie,js-1:je,:) * conv)
  ! The work, which is the GM source of the MEKE, in W m-2
  allocate(want_t(is:ie,js:je,1)) ; want_t(:,:,1) = src1(:,:)
  call check(error, maxval(src1) < 0.0, .true., more="the GM source is negative")
  call check_diag_t(error, ncid, "GMwork", want_t)
  ! The streamfunctions in m3 s-1, the sums of the transports below each interface, and the slopes
  conv = fx%GV%H_to_m * fx%US%L_to_m**2 * fx%US%s_to_T
  allocate(want_u(is-1:ie,js:je,nz+1), source=0.0) ; allocate(want_v(is:ie,js-1:je,nz+1), source=0.0)
  do k=nz,1,-1
    want_u(:,:,k) = want_u(:,:,k+1) + uh1(is-1:ie,js:je,k) * conv
    want_v(:,:,k) = want_v(:,:,k+1) + vh1(is:ie,js-1:je,k) * conv
  enddo
  call check_diag_u(error, ncid, "GM_sfn_x", want_u)
  call check_diag_v(error, ncid, "GM_sfn_y", want_v)
  call check_diag_u(error, ncid, "GM_sfn_unlim_x", want_u)
  call check_diag_v(error, ncid, "GM_sfn_unlim_y", want_v)
  do j=js,je ; do i=is-1,ie
    want_u(i,j,:) = -want_u(i,j,:) / (kh * fx%G%dyCu(i,j)*fx%US%L_to_m)
  enddo ; enddo
  do j=js-1,je ; do i=is,ie
    want_v(i,j,:) = -want_v(i,j,:) / (kh * fx%G%dxCv(i,j)*fx%US%L_to_m)
  enddo ; enddo
  call check_diag_u(error, ncid, "neutral_slope_x", want_u)
  call check_diag_v(error, ncid, "neutral_slope_y", want_v)
  ! The diffusivities, which are KHTH everywhere
  want_u(:,:,:) = kh ; want_v(:,:,:) = kh
  call check_diag_u(error, ncid, "KHTH_u", want_u)
  call check_diag_v(error, ncid, "KHTH_v", want_v)
  call check_diag_u(error, ncid, "KHTH_u1", want_u(:,:,1:1))
  call check_diag_v(error, ncid, "KHTH_v1", want_v(:,:,1:1))
  deallocate(want_t) ; allocate(want_t(is:ie,js:je,nz), source=kh)
  call check_diag_t(error, ncid, "KHTH_t", want_t)
  call check_diag_t(error, ncid, "KHTH_t1", want_t(:,:,1:1))
  call nc_check(nf90_close(ncid), "closing unit_test_diags.nc")
  call finish(fx, st)
end subroutine test_diagnostics

!> Read a diagnostic from the file into an array with the shape that is expected, or report that it is missing or has
!! a different number of values.  The file has one time record.
subroutine read_diag(error, ncid, name, vals, found)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in)    :: ncid    !< The netCDF file
  character(len=*), intent(in)    :: name    !< The name of the diagnostic
  real,             intent(inout) :: vals(:,:,:) !< The values that are read [various]
  logical,          intent(out)   :: found   !< True if the diagnostic was read
  real, allocatable :: flat(:) ! The values in the order of the file [various]
  integer :: vid, nd, d, n ! The variable id, the number of its dimensions, a dimension and the number of values
  integer :: dimids(8), lens(8) ! The dimensions of the variable and their lengths

  found = .false.
  if (nf90_inq_varid(ncid, name, vid) /= NF90_NOERR) then
    call check(error, .false., more="the diagnostic "//name//" is in the file") ; return
  endif
  call nc_check(nf90_inquire_variable(ncid, vid, ndims=nd, dimids=dimids), "inquiring about "//name)
  n = 1
  do d=1,nd
    call nc_check(nf90_inquire_dimension(ncid, dimids(d), len=lens(d)), "inquiring about a dimension of "//name)
    n = n * lens(d)
  enddo
  call check(error, n, size(vals), more="the number of values of "//name//" in the file")
  if (n /= size(vals)) return
  allocate(flat(n))
  call nc_check(nf90_get_var(ncid, vid, flat, start=[(1, d=1,nd)], count=lens(1:nd)), "reading "//name)
  vals = reshape(flat, shape(vals))
  found = .true.
end subroutine read_diag

!> Check the values of a diagnostic at the u points of the computational domain (with the western edge, as the memory
!! is symmetric) in the file, which are in single precision, against the expected values in MKS units
subroutine check_diag_u(error, ncid, name, want)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid    !< The netCDF file
  character(len=*), intent(in) :: name    !< The name of the diagnostic
  real,             intent(in) :: want(:,:,:) !< The expected values at the faces I = isc-1 to iec [various]
  real :: vals(size(want,1),size(want,2),size(want,3)) ! The values in the file [various]
  logical :: found ! True if the diagnostic was read

  call read_diag(error, ncid, name, vals, found)
  if (.not.found) return
  call check(error, maxval(abs(want)) > 0.0, .true., more="the expected values of "//name//" are not all zero")
  call check_real(error, maxval(abs(vals - want)), 0.0, thr=1.0e-6*maxval(abs(want)), &
                  more="the values of "//name//" in the file")
end subroutine check_diag_u

!> Check the values of a diagnostic at the v points of the computational domain (with the southern edge, as the memory
!! is symmetric) in the file against the expected values, where the faces at the walls hold the missing value
subroutine check_diag_v(error, ncid, name, want)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid    !< The netCDF file
  character(len=*), intent(in) :: name    !< The name of the diagnostic
  real,             intent(in) :: want(:,:,:) !< The expected values at the faces J = jsc-1 to jec [various]
  real :: vals(size(want,1),size(want,2),size(want,3)) ! The values in the file [various]
  integer :: nj ! The number of v faces in y
  logical :: found ! True if the diagnostic was read

  call read_diag(error, ncid, name, vals, found)
  if (.not.found) return
  nj = size(want,2)
  call check(error, minval(vals(:,1,:)) > 1.0e19 .and. minval(vals(:,nj,:)) > 1.0e19, .true., &
             more="the faces of "//name//" at the walls are masked")
  call check(error, maxval(abs(want(:,2:nj-1,:))) > 0.0, .true., more="the expected values of "//name//" are not zero")
  call check_real(error, maxval(abs(vals(:,2:nj-1,:) - want(:,2:nj-1,:))), 0.0, &
                  thr=1.0e-6*maxval(abs(want(:,2:nj-1,:))), more="the values of "//name//" in the file")
end subroutine check_diag_v

!> Check the values of a diagnostic at the tracer points of the computational domain in the file against the expected
!! values
subroutine check_diag_t(error, ncid, name, want)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid    !< The netCDF file
  character(len=*), intent(in) :: name    !< The name of the diagnostic
  real,             intent(in) :: want(:,:,:) !< The expected values [various]
  real :: vals(size(want,1),size(want,2),size(want,3)) ! The values in the file [various]
  logical :: found ! True if the diagnostic was read

  call read_diag(error, ncid, name, vals, found)
  if (.not.found) return
  call check(error, maxval(abs(want)) > 0.0, .true., more="the expected values of "//name//" are not all zero")
  call check_real(error, maxval(abs(vals - want)), 0.0, thr=1.0e-6*maxval(abs(want)), &
                  more="the values of "//name//" in the file")
end subroutine check_diag_t

end module MOM_thickness_diffuse_tests
