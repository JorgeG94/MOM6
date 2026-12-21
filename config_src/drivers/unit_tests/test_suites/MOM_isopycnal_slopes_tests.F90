! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the calculation of isopycnal slopes and the stratification at the interfaces (calc_isoneutral_slopes) and
!! of the filling of massless layers with the properties of their neighbors (vert_fill_TS).
!!
!! The tests run on the shared grid of the test fixture, with five layers of 200 m with a linear equation of state,
!! rho = 1000 - 0.2 T + 0.8 S, with a uniform salinity, so that the density of each layer is set by its temperature.
!! The density of layer k is rho_top plus the density steps between layers, plus a change gx per grid cell in the
!! zonal direction and gy per grid cell in the meridional direction, and the interfaces may be tilted by slopes sx
!! and sy.  These give closed forms for the slope.  Along a layer the density gradient is gx/dx and, because the
!! interfaces are at heights e, the density gradient along constant height is drdx = gx/dx - (drho/dz) sx, where
!! drho/dz is the density step across an interface divided by the distance between layer centers.  The slope that
!! is returned is drdx / sqrt(drdx**2 + (drho/dz)**2), which is bounded by one and is the tilt of the isopycnals
!! to first order.  Without an equation of state the layers are surfaces of constant density, and the slope is the
!! tilt of the layer interface, sx, exactly.  The stratification is N2 = (g / rho0) drho/dz.  Inputs are set in MKS
!! units and results are compared in MKS units, so that a run with dimensional rescaling tests dimensional
!! consistency.
!!
!! With layers of equal thickness and a linear equation of state, the weights of the discretization and the points at
!! which the equation of state is evaluated make no difference, so two tests use layers whose thicknesses differ
!! between layers and between neighboring columns, one with the linear and one with a nonlinear equation of state,
!! and compare every face with the documented discretization, written in its normalized form (see expected_face).
!!
!! The stratification at a southern open boundary face is taken from the column outside the domain
!! (#262).  collect_obc_south_tests has the test that detects this, which fails until it is fixed, and
!! is run by its own driver.
module MOM_isopycnal_slopes_tests

use MOM_EOS, only : EOS_type, EOS_init, calculate_density_derivs, calculate_density_second_derivs
use MOM_isopycnal_slopes, only : calc_isoneutral_slopes, vert_fill_TS
use MOM_open_boundary, only : ocean_OBC_type, OBC_segment_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_tracer_diabatic_tests, only : solve_dense
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_obc_south_tests

real, parameter :: dz_m = 200.0      !< The thickness of each layer [m]
real, parameter :: rho_top = 1025.0  !< The density of the top layer, before any horizontal variations [kg m-3]
real, parameter :: drho_k(4) = [1.0, 0.5, 2.0, 1.5] !< The density steps below the interfaces K=2 to 5 [kg m-3]
character(len=60), parameter :: eos_lines(4) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8' ] !< The parameters of the linear equation of
                       !! state, in which the density of a layer is 1000 - 0.2 T + 0.8 S [kg m-3]
character(len=60), parameter :: wright_lines(1) = [ character(len=60) :: 'EQN_OF_STATE = "WRIGHT"' ] !< The
                       !! parameters of a nonlinear equation of state
real, parameter :: dstep_obc = 0.4   !< The change per grid cell in the zonal direction of the density of the lower
                                     !! layers in the open boundary tests [kg m-3]
real, parameter :: dstep_y_obc = 0.3 !< The change per grid cell in the meridional direction of the density of the
                                     !! lower layers in the open boundary tests [kg m-3]

!> The model state that a test uses
type :: iso_state
  type(EOS_type) :: EOS                   !< The equation of state
  type(thermo_var_ptrs) :: tv             !< The thermodynamic state
  real, allocatable :: T(:,:,:)           !< Temperature [C ~> degC]
  real, allocatable :: S(:,:,:)           !< Salinity [S ~> ppt]
  real, allocatable :: h(:,:,:)           !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: e(:,:,:)           !< Interface heights [Z ~> m]
  real, allocatable :: varT(:,:,:)        !< The subgrid temperature variance [C2 ~> degC2]
end type iso_state

!> The outputs of calc_isoneutral_slopes
type :: iso_output
  real, allocatable :: slope_x(:,:,:) !< Isopycnal slope in the zonal direction [Z L-1 ~> nondim]
  real, allocatable :: slope_y(:,:,:) !< Isopycnal slope in the meridional direction [Z L-1 ~> nondim]
  real, allocatable :: N2_u(:,:,:)    !< Buoyancy frequency squared at u-points [L2 Z-2 T-2 ~> s-2]
  real, allocatable :: N2_v(:,:,:)    !< Buoyancy frequency squared at v-points [L2 Z-2 T-2 ~> s-2]
  real, allocatable :: dzu(:,:,:)     !< Thickness at u-points [Z ~> m]
  real, allocatable :: dzv(:,:,:)     !< Thickness at v-points [Z ~> m]
  real, allocatable :: dzSxN(:,:,:)   !< Thickness times the zonal slope contribution to the Eady growth rate at
                                      !! u-points [Z T-1 ~> m s-1]
  real, allocatable :: dzSyN(:,:,:)   !< Thickness times the meridional slope contribution to the Eady growth rate
                                      !! at v-points [Z T-1 ~> m s-1]
  real, allocatable :: drdx_u(:,:,:)  !< Zonal density gradient along constant height [R L-1 ~> kg m-4]
  real, allocatable :: drdy_v(:,:,:)  !< Meridional density gradient along constant height [R L-1 ~> kg m-4]
  real, allocatable :: drdz_u(:,:,:)  !< Vertical density gradient at u-points [R Z-1 ~> kg m-4]
  real, allocatable :: drdz_v(:,:,:)  !< Vertical density gradient at v-points [R Z-1 ~> kg m-4]
end type iso_output

contains

!> Collect the tests of the isopycnal slopes
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("flat layers with no horizontal gradients have no slopes", test_flat), &
    new_unittest("slopes of flat layers with horizontal density gradients", test_gradient), &
    new_unittest("slopes of tilted layers with uniform layer densities", test_tilt), &
    new_unittest("tilted layers that follow isopycnals have no slope", test_compensated), &
    new_unittest("slopes of layers of constant density without an equation of state", test_no_eos), &
    new_unittest("the Stanley correction does nothing for a linear equation of state", test_stanley), &
    new_unittest("a larger halo and vertical smoothing do not change the interior slopes", test_halo), &
    new_unittest("surface pressure does not change a linear equation of state", test_surface_pressure), &
    new_unittest("open boundary faces have no slope and use the interior stratification", test_obc), &
    new_unittest("stratification of a non-Boussinesq fluid uses the specific volume", test_non_boussinesq), &
    new_unittest("unequal layer thicknesses weight the gradients by harmonic means", test_unequal_thickness), &
    new_unittest("a nonlinear equation of state at the face averages, with the Stanley term", test_nonlinear_eos), &
    new_unittest("faces on land have no stratification", test_land), &
    new_unittest("vert_fill_TS with no diffusivity copies its input", test_fill_copy), &
    new_unittest("vert_fill_TS fills massless layers from their neighbors", test_fill_massless) ]
end subroutine collect_tests

!> Collect the test of the stratification at a southern open boundary face, which fails because of
!! #262.
subroutine collect_obc_south_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("the stratification at a southern open boundary face (#262)", &
                         test_obc_south) ]
end subroutine collect_obc_south_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> Allocate the state, set up its equation of state and fill it with layers that are dz_m thick whose density is
!! rho_top plus the steps dr plus gx * (i - isc) + gy * (j - jsc), and whose interfaces are tilted by sx and sy.
subroutine set_state(fx, st, gx, gy, sx, sy, dr, use_EOS, dstep, dstep_y)
  type(test_fixture_type), intent(inout) :: fx  !< The model setup
  type(iso_state), target, intent(inout) :: st  !< The state, which is allocated here
  real,                    intent(in)    :: gx  !< The zonal density change per grid cell [kg m-3]
  real,                    intent(in)    :: gy  !< The meridional density change per grid cell [kg m-3]
  real,                    intent(in)    :: sx  !< The zonal tilt of the interfaces [nondim]
  real,                    intent(in)    :: sy  !< The meridional tilt of the interfaces [nondim]
  real,          optional, intent(in)    :: dr(4) !< The density steps between layers, by default drho_k [kg m-3]
  logical,       optional, intent(in)    :: use_EOS !< If false, do not point the thermodynamics at the
                                                    !! equation of state, by default true
  real,          optional, intent(in)    :: dstep   !< The change per grid cell in the zonal direction of the density
                                                    !! of all layers below the second [kg m-3]
  real,          optional, intent(in)    :: dstep_y !< The change per grid cell in the meridional direction of the
                                                    !! density of all layers below the second [kg m-3]
  ! Local variables
  real :: drl(4) ! The density steps between layers [kg m-3]
  real :: rho_k  ! The density of a layer [kg m-3]
  real :: dx_m, dy_m ! The grid spacings [m]
  logical :: eos ! True if the equation of state is used
  integer :: i, j, k, isd, ied, jsd, jed, nz

  eos = .true. ; if (present(use_EOS)) eos = use_EOS
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  if (allocated(st%T)) deallocate(st%T, st%S, st%h, st%e, st%varT)
  nullify(st%tv%eqn_of_state, st%tv%T, st%tv%S, st%tv%varT)
  drl = drho_k ; if (present(dr)) drl = dr
  dx_m = fx%G%dxT(fx%G%isc,fx%G%jsc) * fx%US%L_to_m ; dy_m = fx%G%dyT(fx%G%isc,fx%G%jsc) * fx%US%L_to_m
  allocate(st%T(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%S(isd:ied,jsd:jed,nz), source=35.0*fx%US%ppt_to_S)
  allocate(st%h(isd:ied,jsd:jed,nz), source=dz_m*fx%GV%m_to_H)
  allocate(st%e(isd:ied,jsd:jed,nz+1), source=0.0)
  allocate(st%varT(isd:ied,jsd:jed,nz), source=0.0)
  do k=1,nz ; do j=jsd,jed ; do i=isd,ied
    rho_k = rho_top + sum(drl(1:k-1)) + gx*real(i-fx%G%isc) + gy*real(j-fx%G%jsc)
    if (present(dstep) .and. (k > 2)) rho_k = rho_k + dstep*real(i-fx%G%isc)
    if (present(dstep_y) .and. (k > 2)) rho_k = rho_k + dstep_y*real(j-fx%G%jsc)
    ! The linear equation of state is rho = 1000 - 0.2 T + 0.8 S, with S = 35 ppt, so T = (1028 - rho) / 0.2.
    st%T(i,j,k) = ((1028.0 - rho_k) / 0.2) * fx%US%degC_to_C
  enddo ; enddo ; enddo
  do k=1,nz+1 ; do j=jsd,jed ; do i=isd,ied
    st%e(i,j,k) = (-dz_m*real(k-1) + (sx*dx_m)*real(i-fx%G%isc) + (sy*dy_m)*real(j-fx%G%jsc)) * fx%US%m_to_Z
  enddo ; enddo ; enddo
  if (eos) then
    call EOS_init(fx%PF, st%EOS, fx%US)
    st%tv%eqn_of_state => st%EOS
    st%tv%T => st%T ; st%tv%S => st%S
  endif
end subroutine set_state

!> Allocate the outputs of the slope calculation, with values that are not zero so that values that are set to zero
!! can be told from values that are not set
subroutine alloc_output(fx, o)
  type(test_fixture_type), intent(in)  :: fx !< The model setup
  type(iso_output),        intent(out) :: o  !< The outputs
  integer :: nz

  nz = fx%GV%ke
  allocate(o%slope_x(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, nz+1), source=0.0)
  allocate(o%slope_y(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nz+1), source=0.0)
  allocate(o%N2_u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, nz+1), source=77.0)
  allocate(o%N2_v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nz+1), source=77.0)
  allocate(o%dzu(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, nz+1), source=77.0)
  allocate(o%dzv(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nz+1), source=77.0)
  allocate(o%dzSxN(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, nz+1), source=77.0)
  allocate(o%dzSyN(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nz+1), source=77.0)
  allocate(o%drdx_u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, nz+1), source=77.0)
  allocate(o%drdy_v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nz+1), source=77.0)
  allocate(o%drdz_u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, nz+1), source=77.0)
  allocate(o%drdz_v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nz+1), source=77.0)
end subroutine alloc_output

!> Calculate the slopes and all of the optional outputs for a state
subroutine run_slopes(fx, st, o, use_stanley, halo, kappa_m2, OBC, OBC_N2)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(iso_state),         intent(in)    :: st !< The state
  type(iso_output),        intent(out)   :: o  !< The outputs
  logical,       optional, intent(in)    :: use_stanley !< If true, use the Stanley parameterization, by default false
  integer,       optional, intent(in)    :: halo !< The halo width to compute on
  real,          optional, intent(in)    :: kappa_m2 !< A vertical smoothing diffusivity times a timescale [m2]
  type(ocean_OBC_type), optional, pointer :: OBC !< Open boundary conditions, by default none
  logical,       optional, intent(in)    :: OBC_N2 !< If true, use the interior stratification at open boundaries

  ! Local variables
  real :: kappa ! The smoothing diffusivity times a timescale [H Z ~> m2 or kg m-1]
  logical :: stanley ! True if the Stanley parameterization is used

  kappa = 0.0 ; if (present(kappa_m2)) kappa = kappa_m2 * (fx%GV%m_to_H * fx%US%m_to_Z)
  stanley = .false. ; if (present(use_stanley)) stanley = use_stanley
  call alloc_output(fx, o)
  call calc_isoneutral_slopes(fx%G, fx%GV, fx%US, st%h, st%e, st%tv, kappa, stanley, o%slope_x, o%slope_y, &
                              N2_u=o%N2_u, N2_v=o%N2_v, dzu=o%dzu, dzv=o%dzv, dzSxN=o%dzSxN, dzSyN=o%dzSyN, &
                              halo=halo, OBC=OBC, OBC_N2=OBC_N2, drdx_u=o%drdx_u, drdy_v=o%drdy_v, &
                              drdz_u=o%drdz_u, drdz_v=o%drdz_v)
end subroutine run_slopes

!> The ratio of the gravitational acceleration to the Boussinesq reference density in MKS units [m4 s-2 kg-1]
real function g_over_rho0(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  g_over_rho0 = (fx%GV%g_Earth_Z_T2 * (fx%US%Z_to_m * fx%US%s_to_T**2)) / (fx%GV%Rho0 * fx%US%R_to_kg_m3)
end function g_over_rho0

!> The gravitational acceleration in MKS units [m s-2]
real function g_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  g_mks = fx%GV%g_Earth_Z_T2 * (fx%US%Z_to_m * fx%US%s_to_T**2)
end function g_mks

!> Check the outputs of the slope calculation at interfaces 2 to 5 against values that are uniform in space, which
!! are given for the MKS slope and gradient of each interface.
subroutine check_output(error, fx, o, drdx, drdy, drho, tilt_x, tilt_y, eos, label, skip_drdx)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type),       intent(in)    :: fx    !< The model setup
  type(iso_output),              intent(in)    :: o     !< The outputs of the calculation
  real,                          intent(in)    :: drdx(2:5) !< The zonal density gradients along constant
                                                            !! height [kg m-4]
  real,                          intent(in)    :: drdy(2:5) !< The meridional density gradients along constant
                                                            !! height [kg m-4]
  real,                          intent(in)    :: drho(2:5) !< The density steps across the interfaces [kg m-3]
  real,                          intent(in)    :: tilt_x    !< The zonal tilt of the interfaces [nondim]
  real,                          intent(in)    :: tilt_y    !< The meridional tilt of the interfaces [nondim]
  logical,                       intent(in)    :: eos       !< True if an equation of state is used
  character(len=*),              intent(in)    :: label     !< A description of the case
  logical,             optional, intent(in)    :: skip_drdx !< If true, do not check the horizontal density gradients,
                                                            !! which calc_isoneutral_slopes does not set without an
                                                            !! equation of state (#86)
  ! Local variables
  real :: drdz ! The vertical density gradient [kg m-4]
  logical :: do_drdx ! True if the horizontal density gradients are checked
  real :: sx, sy ! The expected slopes [nondim]
  real :: gr ! The ratio of gravity to the reference density [m4 s-2 kg-1]
  real :: to_slope, to_N2, to_dz, to_dzSN, to_drdx, to_drdz ! Conversions from model units to MKS [nondim]
  integer :: i, j, K

  do_drdx = .true. ; if (present(skip_drdx)) do_drdx = .not.skip_drdx
  gr = g_over_rho0(fx)
  to_slope = fx%US%Z_to_m * fx%US%m_to_L ; to_N2 = (fx%US%L_to_m * fx%US%m_to_Z * fx%US%s_to_T)**2
  to_dz = fx%US%Z_to_m ; to_dzSN = fx%US%Z_to_m * fx%US%s_to_T
  to_drdx = fx%US%R_to_kg_m3 * fx%US%m_to_L ; to_drdz = fx%US%R_to_kg_m3 * fx%US%m_to_Z
  do K=2,fx%GV%ke
    drdz = drho(K) / dz_m
    if (eos) then
      ! The slope is set to zero, not 0/0, where the density is uniform.
      sx = 0.0 ; if (drdx(K)**2 + drdz**2 > 0.0) sx = drdx(K) / sqrt(drdx(K)**2 + drdz**2)
      sy = 0.0 ; if (drdy(K)**2 + drdz**2 > 0.0) sy = drdy(K) / sqrt(drdy(K)**2 + drdz**2)
    else
      sx = tilt_x ; sy = tilt_y
    endif
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
      call check_real(error, o%slope_x(i,j,K) * to_slope, sx, thr=1.0e-12, more=label//": zonal slope")
      call check_real(error, o%N2_u(i,j,K) * to_N2, (gr * drdz) * fx%G%mask2dCu(i,j), thr=1.0e-12, rel=.true., &
                      more=label//": N2 at u-points")
      call check_real(error, o%dzu(i,j,K) * to_dz, dz_m, thr=1.0e-12, rel=.true., more=label//": dz at u-points")
      call check_real(error, o%dzSxN(i,j,K) * to_dzSN, sqrt(gr * dz_m * drho(K)) * abs(sx) * fx%G%mask2dCu(i,j), &
                      thr=1.0e-12, more=label//": dz S N at u-points")
      if (do_drdx) call check_real(error, o%drdx_u(i,j,K) * to_drdx, drdx(K), thr=1.0e-12, &
                                   more=label//": zonal gradient")
      call check_real(error, o%drdz_u(i,j,K) * to_drdz, drdz, thr=1.0e-12, rel=.true., &
                      more=label//": vertical gradient at u-points")
    enddo ; enddo
    do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real(error, o%slope_y(i,j,K) * to_slope, sy, thr=1.0e-12, more=label//": meridional slope")
      call check_real(error, o%N2_v(i,j,K) * to_N2, (gr * drdz) * fx%G%mask2dCv(i,j), thr=1.0e-12, rel=.true., &
                      more=label//": N2 at v-points")
      call check_real(error, o%dzv(i,j,K) * to_dz, dz_m, thr=1.0e-12, rel=.true., more=label//": dz at v-points")
      call check_real(error, o%dzSyN(i,j,K) * to_dzSN, sqrt(gr * dz_m * drho(K)) * abs(sy) * fx%G%mask2dCv(i,j), &
                      thr=1.0e-12, more=label//": dz S N at v-points")
      if (do_drdx) call check_real(error, o%drdy_v(i,j,K) * to_drdx, drdy(K), thr=1.0e-12, &
                                   more=label//": meridional gradient")
      call check_real(error, o%drdz_v(i,j,K) * to_drdz, drdz, thr=1.0e-12, rel=.true., &
                      more=label//": vertical gradient at v-points")
    enddo ; enddo
  enddo
  ! The stratification and thickness at the top and bottom interfaces are set to zero.
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    call check_real(error, o%N2_u(i,j,1) + o%N2_u(i,j,fx%GV%ke+1), 0.0, more=label//": N2 at the top and bottom")
    call check_real(error, o%dzu(i,j,1) + o%dzu(i,j,fx%GV%ke+1), 0.0, more=label//": dz at the top and bottom")
    call check_real(error, o%dzSxN(i,j,1) + o%dzSxN(i,j,fx%GV%ke+1), 0.0, &
                    more=label//": dz S N at the top and bottom")
    call check_real(error, abs(o%drdx_u(i,j,1)) + abs(o%drdx_u(i,j,fx%GV%ke+1)) + abs(o%drdz_u(i,j,1)) + &
                    abs(o%drdz_u(i,j,fx%GV%ke+1)), 0.0, more=label//": gradients at the top and bottom")
  enddo ; enddo
  do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, o%N2_v(i,j,1) + o%N2_v(i,j,fx%GV%ke+1), 0.0, more=label//": N2 at the top and bottom")
    call check_real(error, o%dzv(i,j,1) + o%dzv(i,j,fx%GV%ke+1), 0.0, more=label//": dz at the top and bottom")
    call check_real(error, o%dzSyN(i,j,1) + o%dzSyN(i,j,fx%GV%ke+1), 0.0, &
                    more=label//": dz S N at the top and bottom")
    call check_real(error, abs(o%drdy_v(i,j,1)) + abs(o%drdy_v(i,j,fx%GV%ke+1)) + abs(o%drdz_v(i,j,1)) + &
                    abs(o%drdz_v(i,j,fx%GV%ke+1)), 0.0, more=label//": gradients at the top and bottom")
  enddo ; enddo
end subroutine check_output

! ----------------------------------------------------------------------------------------------------------------
!  Slopes
! ----------------------------------------------------------------------------------------------------------------

!> Flat layers with a density that varies only in the vertical have no slopes, and the stratification is
!! (g/rho0) drho/dz.  A fluid with uniform density has no stratification and no slope either (the case in which
!! the gradient of density is zero, where the slope is set to zero instead of being 0/0).
subroutine test_flat(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(iso_state), target :: st
  type(iso_output) :: o
  real :: zero(2:5) ! A gradient or slope of zero [kg m-4]

  zero(:) = 0.0
  call test_fixture_init(fx, "iso_flat", eos_lines)
  call set_state(fx, st, 0.0, 0.0, 0.0, 0.0)
  call run_slopes(fx, st, o)
  call check_output(error, fx, o, zero, zero, drho_k, 0.0, 0.0, .true., "flat layers")
  call set_state(fx, st, 0.0, 0.0, 0.0, 0.0, dr=[0.0, 0.0, 0.0, 0.0])
  call run_slopes(fx, st, o)
  call check_output(error, fx, o, zero, zero, [0.0, 0.0, 0.0, 0.0], 0.0, 0.0, .true., "uniform density")
  call test_fixture_end(fx)
end subroutine test_flat

!> With flat layers and a density change gx per grid cell along every layer, the density gradient at constant height
!! is gx/dx, and the slope is r / sqrt(1 + r**2) with r = (gx/dx) / (drho/dz).  The meridional direction is the same
!! with gy.  The sign is positive where the density increases in the direction of the axis.
subroutine test_gradient(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(iso_state), target :: st
  type(iso_output) :: o
  real, parameter :: gx = 0.5, gy = -0.25 ! The density changes per grid cell [kg m-3]
  real :: dx_m, dy_m ! The grid spacings [m]
  real :: gradx(2:5), grady(2:5) ! The density gradients along the layers [kg m-4]

  call test_fixture_init(fx, "iso_gradient", eos_lines)
  dx_m = fx%G%dxCu(fx%G%isc,fx%G%jsc) * fx%US%L_to_m ; dy_m = fx%G%dyCv(fx%G%isc,fx%G%jsc) * fx%US%L_to_m
  gradx(:) = gx / dx_m ; grady(:) = gy / dy_m
  call set_state(fx, st, gx, gy, 0.0, 0.0)
  call run_slopes(fx, st, o)
  call check_output(error, fx, o, gradx, grady, drho_k, 0.0, 0.0, .true., "density gradients along flat layers")
  call test_fixture_end(fx)
end subroutine test_gradient

!> Interfaces that tilt upward to the east by sx and to the north by sy, with layers of uniform density, give
!! drdx = (drho/dz) sx at constant height, since the density increases by drho/dz per meter of depth and the
!! layers rise by sx per meter to the east, so the slope is sx / sqrt(1 + sx**2).
subroutine test_tilt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(iso_state), target :: st
  type(iso_output) :: o
  real, parameter :: sx = 1.0e-3, sy = -2.0e-3 ! The tilts of the interfaces [nondim]
  real :: gradx(2:5), grady(2:5) ! The density gradients at constant height [kg m-4]

  call test_fixture_init(fx, "iso_tilt", eos_lines)
  gradx(:) = (drho_k(:) / dz_m) * sx ; grady(:) = (drho_k(:) / dz_m) * sy
  call set_state(fx, st, 0.0, 0.0, sx, sy)
  call run_slopes(fx, st, o)
  call check_output(error, fx, o, gradx, grady, drho_k, sx, sy, .true., "tilted layers")
  ! The slope is bounded between -1 and 1 however large the tilt is, and has the sign of the tilt.  For a steep tilt
  ! of 0.1 it is 0.1 / sqrt(1.01), which check_output finds from the density gradients.
  call set_state(fx, st, 0.0, 0.0, 0.1, -0.1)
  call run_slopes(fx, st, o)
  gradx(:) = (drho_k(:) / dz_m) * 0.1 ; grady(:) = (drho_k(:) / dz_m) * (-0.1)
  call check_output(error, fx, o, gradx, grady, drho_k, 0.1, -0.1, .true., "steeply tilted layers")
  call test_fixture_end(fx)
end subroutine test_tilt

!> If the layers rise to the east by sx and the density is the same function of height everywhere, a layer has a
!! lower density to the east by (drho/dz) sx dx per grid cell.  The isopycnals are then flat, with a slope of zero,
!! even though the layers are tilted, since the density gradient at constant height is zero.
subroutine test_compensated(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(iso_state), target :: st
  type(iso_output) :: o
  real, parameter :: sx = 1.0e-3, sy = -2.0e-3 ! The tilts of the interfaces [nondim]
  real :: dx_m, dy_m ! The grid spacings [m]
  real :: zero(2:5) ! A gradient of zero [kg m-4]
  real :: drho(4) ! The density steps, all equal so that the vertical gradient is uniform [kg m-3]

  zero(:) = 0.0 ; drho(:) = 1.5
  call test_fixture_init(fx, "iso_compensated", eos_lines)
  dx_m = fx%G%dxCu(fx%G%isc,fx%G%jsc) * fx%US%L_to_m ; dy_m = fx%G%dyCv(fx%G%isc,fx%G%jsc) * fx%US%L_to_m
  call set_state(fx, st, -(drho(1) / dz_m) * sx * dx_m, -(drho(1) / dz_m) * sy * dy_m, sx, sy, dr=drho)
  call run_slopes(fx, st, o)
  call check_output(error, fx, o, zero, zero, [1.5, 1.5, 1.5, 1.5], sx, sy, .true., "tilted isopycnal layers")
  call test_fixture_end(fx)
end subroutine test_compensated

!> Without an equation of state the layers are surfaces of constant density, with the density steps of GV%Rlay, so
!! the slope is the tilt of the interface exactly, with no bound, and the stratification is (g/rho0) dRlay/dz.
subroutine test_no_eos(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(iso_state), target :: st
  type(iso_output) :: o
  real, parameter :: sx = 0.25, sy = -0.125 ! The tilts of the interfaces [nondim]
  real :: gradx(2:5), grady(2:5) ! The density gradients at constant height, which are zero along the layers [kg m-4]
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  integer :: k

  call test_fixture_init(fx, "iso_no_eos")
  call save_shared_grid(fx, gcopy)
  do k=1,fx%GV%ke
    fx%GV%Rlay(k) = (rho_top + sum(drho_k(1:k-1))) * fx%US%kg_m3_to_R
  enddo
  gradx(:) = (drho_k(:) / dz_m) * sx ; grady(:) = (drho_k(:) / dz_m) * sy
  call set_state(fx, st, 0.0, 0.0, sx, sy, use_EOS=.false.)
  call run_slopes(fx, st, o)
  call check_output(error, fx, o, gradx, grady, drho_k, sx, sy, .false., "no equation of state", &
                    skip_drdx=.true.)
  call restore_shared_grid(fx, gcopy)
  call test_fixture_end(fx)
end subroutine test_no_eos

!> The Stanley parameterization adds the second derivative of density with temperature times the variance, which
!! is zero for a linear equation of state, so the slopes are the same as without it, for any variance.  This only
!! shows that the variance is accepted and has no effect with a linear equation of state, and does not test the
!! Stanley term itself, which needs a nonlinear equation of state.
subroutine test_stanley(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(iso_state), target :: st
  type(iso_output) :: o, o_stanley
  integer :: i, j, k

  call test_fixture_init(fx, "iso_stanley", eos_lines)
  call set_state(fx, st, 0.5, -0.25, 1.0e-3, -2.0e-3)
  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%varT(i,j,k) = (0.1 + 0.01*real(i + 2*j + 3*k)) * fx%US%degC_to_C**2
  enddo ; enddo ; enddo
  st%tv%varT => st%varT
  call run_slopes(fx, st, o)
  call run_slopes(fx, st, o_stanley, use_stanley=.true.)
  call check_real_array(error, pack(o_stanley%slope_x(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec,:), .true.), &
                        pack(o%slope_x(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec,:), .true.), thr=0.0, &
                        more="zonal slopes with the Stanley parameterization")
  call check_real_array(error, pack(o_stanley%slope_y(fx%G%isc:fx%G%iec,fx%G%jsc-1:fx%G%jec,:), .true.), &
                        pack(o%slope_y(fx%G%isc:fx%G%iec,fx%G%jsc-1:fx%G%jec,:), .true.), thr=0.0, &
                        more="meridional slopes with the Stanley parameterization")
  call check(error, any(abs(o_stanley%slope_x) > 0.0), more="the slopes with the Stanley parameterization are not zero")
  call test_fixture_end(fx)
end subroutine test_stanley

!> Computing on a halo of one point gives the same values in the computational domain, and a vertical smoothing of
!! the temperature and salinity, which does not change profiles that are uniform in the horizontal and nearly linear
!! in the vertical, changes the slopes by very little.  The profiles of all columns differ by a constant, so the
!! smoothed slopes are the same everywhere, including at the faces in the halo, which use smoothed halo columns.
subroutine test_halo(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(iso_state), target :: st
  type(iso_output) :: o, o_halo, o_smooth
  integer :: K

  call test_fixture_init(fx, "iso_halo", eos_lines)
  call set_state(fx, st, 0.5, -0.25, 1.0e-3, -2.0e-3)
  call run_slopes(fx, st, o)
  call run_slopes(fx, st, o_halo, halo=1)
  call check_real_array(error, pack(o_halo%slope_x(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec,:), .true.), &
                        pack(o%slope_x(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec,:), .true.), thr=0.0, &
                        more="zonal slopes are the same with a halo")
  call check_real_array(error, pack(o_halo%slope_y(fx%G%isc:fx%G%iec,fx%G%jsc-1:fx%G%jec,:), .true.), &
                        pack(o%slope_y(fx%G%isc:fx%G%iec,fx%G%jsc-1:fx%G%jec,:), .true.), thr=0.0, &
                        more="meridional slopes are the same with a halo")
  call check(error, o_halo%slope_x(fx%G%isc-2,fx%G%jsc,3) /= 0.0, more="slopes are calculated in the halo")
  call run_slopes(fx, st, o_smooth, halo=1, kappa_m2=1.0)
  do K=2,fx%GV%ke
    call check_real(error, o_smooth%slope_x(fx%G%isc,fx%G%jsc,K) * fx%US%Z_to_m * fx%US%m_to_L, &
                    o%slope_x(fx%G%isc,fx%G%jsc,K) * fx%US%Z_to_m * fx%US%m_to_L, thr=1.0e-3, rel=.true., &
                    more="smoothing changes the zonal slope only a little")
  enddo
  call check(error, o_smooth%slope_x(fx%G%isc,fx%G%jsc,3) /= o%slope_x(fx%G%isc,fx%G%jsc,3), &
             more="smoothing changes the slope")
  do K=2,fx%GV%ke
    call check_real(error, o_smooth%slope_x(fx%G%isc-2,fx%G%jsc,K) * fx%US%Z_to_m * fx%US%m_to_L, &
                    o_smooth%slope_x(fx%G%isc,fx%G%jsc,K) * fx%US%Z_to_m * fx%US%m_to_L, thr=1.0e-12, rel=.true., &
                    more="the smoothed slope at a face in the halo")
    call check_real(error, o_smooth%slope_y(fx%G%isc,fx%G%jsc-2,K) * fx%US%Z_to_m * fx%US%m_to_L, &
                    o_smooth%slope_y(fx%G%isc,fx%G%jsc,K) * fx%US%Z_to_m * fx%US%m_to_L, thr=1.0e-12, rel=.true., &
                    more="the smoothed meridional slope at a face in the halo")
  enddo
  call test_fixture_end(fx)
end subroutine test_halo

!> A surface pressure does not change the density of a linear equation of state, so the slopes are the same, bit
!! for bit, with a surface pressure as without one.  This only shows that the pressure is accepted and has no effect
!! with a linear equation of state, and does not test the use of the pressure by a nonlinear equation of state.
subroutine test_surface_pressure(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(iso_state), target :: st
  type(iso_output) :: o, o_p
  real, allocatable, target :: p_surf(:,:) ! The surface pressure [R L2 T-2 ~> Pa]

  call test_fixture_init(fx, "iso_surface_pressure", eos_lines)
  call set_state(fx, st, 0.5, -0.25, 1.0e-3, -2.0e-3)
  call run_slopes(fx, st, o)
  allocate(p_surf(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1.0e7*fx%US%Pa_to_RL2_T2)
  st%tv%p_surf => p_surf
  call run_slopes(fx, st, o_p)
  call check_real_array(error, pack(o_p%slope_x(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec,:), .true.), &
                        pack(o%slope_x(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec,:), .true.), thr=0.0, &
                        more="zonal slopes with a surface pressure")
  call check_real_array(error, pack(o_p%N2_v(fx%G%isc:fx%G%iec,fx%G%jsc-1:fx%G%jec,:), .true.), &
                        pack(o%N2_v(fx%G%isc:fx%G%iec,fx%G%jsc-1:fx%G%jec,:), .true.), thr=0.0, &
                        more="stratification with a surface pressure")
  nullify(st%tv%p_surf)
  call test_fixture_end(fx)
end subroutine test_surface_pressure

!> Set up four open boundary faces: an open eastern face at (isc+1, jsc+1), a western face of a closed segment at
!! (isc+2, jsc), an open northern face at (isc+1, jsc), and an open southern face at (isc+2, jsc+1)
subroutine make_test_obc(fx, OBC)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(ocean_OBC_type), pointer :: OBC !< The open boundary conditions to set up
  integer :: isc, jsc

  isc = fx%G%isc ; jsc = fx%G%jsc
  allocate(OBC)
  OBC%open_u_BCs_exist_globally = .true. ; OBC%open_v_BCs_exist_globally = .true.
  allocate(OBC%segment(4)) ; OBC%segment(:)%open = .true. ; OBC%segment(2)%open = .false.
  allocate(OBC%segnum_u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed), source=0)
  allocate(OBC%segnum_v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB), source=0)
  OBC%segnum_u(isc+1,jsc+1) = 1 ; OBC%segnum_u(isc+2,jsc) = -2
  OBC%segnum_v(isc+1,jsc) = 3 ; OBC%segnum_v(isc+2,jsc+1) = -4
  OBC%u_E_OBCs_on_PE = .true. ; OBC%u_W_OBCs_on_PE = .true. ; OBC%v_N_OBCs_on_PE = .true.
  OBC%v_S_OBCs_on_PE = .true.
  OBC%Is_u_E_obc = isc+1 ; OBC%Ie_u_E_obc = isc+1 ; OBC%js_u_E_obc = jsc+1 ; OBC%je_u_E_obc = jsc+1
  OBC%Is_u_W_obc = isc+2 ; OBC%Ie_u_W_obc = isc+2 ; OBC%js_u_W_obc = jsc ; OBC%je_u_W_obc = jsc
  OBC%is_v_N_obc = isc+1 ; OBC%ie_v_N_obc = isc+1 ; OBC%Js_v_N_obc = jsc ; OBC%Je_v_N_obc = jsc
  OBC%is_v_S_obc = isc+2 ; OBC%ie_v_S_obc = isc+2 ; OBC%Js_v_S_obc = jsc+1 ; OBC%Je_v_S_obc = jsc+1

end subroutine make_test_obc

!> Release the open boundary conditions that make_test_obc set up
subroutine free_test_obc(OBC)
  type(ocean_OBC_type), pointer :: OBC !< The open boundary conditions to release

  deallocate(OBC%segnum_u, OBC%segnum_v, OBC%segment) ; deallocate(OBC)
end subroutine free_test_obc

!> At an open boundary face the slope is zero, if the segment is open, and, if the interior stratification is to be
!! used, the vertical density gradient is that of the one layer column inside the domain instead of the mean of the
!! two sides.  With a density that changes by dstep per cell in the zonal direction and dstep_y per cell in the
!! meridional direction below the second layer, the density step across interface 3 of column (i,j) is
!! drho + dstep (i - isc) + dstep_y (j - jsc), and the mean of the values in the two columns is the value at a face
!! that is not on a boundary.  The southern face, where the stratification of the column outside the domain is used
!! (#262), is only checked to differ from the mean of the two sides here; test_obc_south checks it.
subroutine test_obc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(iso_state), target :: st
  type(iso_output) :: o, o_obc, o_n2
  type(ocean_OBC_type), pointer :: OBC => NULL() ! The open boundary conditions
  real :: gr, to_N2 ! The ratio of gravity to the reference density [m4 s-2 kg-1] and a conversion [nondim]
  real :: ds, dsy   ! The changes in the density step per grid cell in x and y [kg m-3]
  integer :: isc, jsc

  call test_fixture_init(fx, "iso_obc", eos_lines)
  ds = dstep_obc ; dsy = dstep_y_obc
  call set_state(fx, st, 0.5, -0.25, 0.0, 0.0, dstep=ds, dstep_y=dsy)
  isc = fx%G%isc ; jsc = fx%G%jsc
  gr = g_over_rho0(fx)
  to_N2 = (fx%US%L_to_m * fx%US%m_to_Z * fx%US%s_to_T)**2
  call make_test_obc(fx, OBC)
  call run_slopes(fx, st, o)
  call run_slopes(fx, st, o_obc, OBC=OBC)
  call run_slopes(fx, st, o_n2, OBC=OBC, OBC_N2=.true.)
  call check_real(error, o_obc%slope_x(isc+1,jsc+1,3), 0.0, more="the slope is zero at an open eastern face")
  call check(error, o%slope_x(isc+1,jsc+1,3) /= 0.0, more="the slope is not zero without the boundary")
  call check_real(error, o_obc%slope_x(isc+2,jsc,3), o%slope_x(isc+2,jsc,3), thr=0.0, &
                  more="the slope is unchanged at a face of a segment that is not open")
  call check_real(error, o_obc%slope_y(isc+1,jsc,3), 0.0, more="the slope is zero at an open northern face")
  call check_real(error, o_obc%slope_y(isc+2,jsc+1,3), 0.0, more="the slope is zero at an open southern face")
  call check_real(error, o_obc%slope_x(isc,jsc,3), o%slope_x(isc,jsc,3), thr=0.0, &
                  more="the slope is unchanged away from the boundaries")
  call check_real(error, o_obc%N2_u(isc+1,jsc+1,3), o%N2_u(isc+1,jsc+1,3), thr=0.0, &
                  more="the stratification is unchanged if the interior stratification is not requested")
  call check_real(error, o_n2%N2_u(isc+1,jsc+1,3) * to_N2, gr * (drho_k(2) + ds + dsy) / dz_m, thr=1.0e-12, &
                  rel=.true., more="the stratification at an eastern face is that of the column to its west")
  call check_real(error, o_n2%N2_u(isc+2,jsc,3) * to_N2, gr * (drho_k(2) + 3.0*ds) / dz_m, thr=1.0e-12, &
                  rel=.true., more="the stratification at a western face is that of the column to its east")
  call check_real(error, o_n2%N2_u(isc,jsc+1,3) * to_N2, gr * (drho_k(2) + 0.5*ds + dsy) / dz_m, thr=1.0e-12, &
                  rel=.true., more="the stratification at a u-face away from a boundary is the mean of the two sides")
  call check_real(error, o_n2%N2_v(isc,jsc+1,3) * to_N2, gr * (drho_k(2) + 1.5*dsy) / dz_m, thr=1.0e-12, &
                  rel=.true., more="the stratification at a v-face away from a boundary is the mean of the two sides")
  call check_real(error, o_n2%N2_v(isc+1,jsc,3) * to_N2, gr * (drho_k(2) + ds) / dz_m, thr=1.0e-12, &
                  rel=.true., more="the stratification at a northern face is that of the column to its south")
  call check(error, abs(o_n2%N2_v(isc+2,jsc+1,3) - o%N2_v(isc+2,jsc+1,3)) > 1.0e-3*abs(o%N2_v(isc+2,jsc+1,3)), &
             more="the stratification at a southern face is not the mean of the two sides")
  call free_test_obc(OBC)
  call test_fixture_end(fx)
end subroutine test_obc

!> The stratification at a southern open boundary face with the interior stratification is that of the column to its
!! north, inside the domain, which has the density step drho + 2 dstep + 2 dstep_y across interface 3 at the face
!! (isc+2, jsc+1) of make_test_obc.  This fails because calc_isoneutral_slopes uses the column to the south, outside
!! the domain (#262).
subroutine test_obc_south(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(iso_state), target :: st
  type(iso_output) :: o_n2
  type(ocean_OBC_type), pointer :: OBC => NULL() ! The open boundary conditions
  real :: to_N2 ! A conversion to MKS units [nondim]
  integer :: isc, jsc

  call test_fixture_init(fx, "iso_obc_south", eos_lines)
  call set_state(fx, st, 0.5, -0.25, 0.0, 0.0, dstep=dstep_obc, dstep_y=dstep_y_obc)
  isc = fx%G%isc ; jsc = fx%G%jsc
  to_N2 = (fx%US%L_to_m * fx%US%m_to_Z * fx%US%s_to_T)**2
  call make_test_obc(fx, OBC)
  call run_slopes(fx, st, o_n2, OBC=OBC, OBC_N2=.true.)
  call check_real(error, o_n2%N2_v(isc+2,jsc+1,3) * to_N2, &
                  g_over_rho0(fx) * (drho_k(2) + 2.0*dstep_obc + 2.0*dstep_y_obc) / dz_m, thr=1.0e-12, rel=.true., &
                  more="the stratification at a southern face is that of the column to its north [s-2]")
  call free_test_obc(OBC)
  call test_fixture_end(fx)
end subroutine test_obc_south

!> In a fluid that is not Boussinesq, the buoyancy frequency uses the specific volume of the layers instead of the
!! reference density, N2 = g (SpV_k + SpV_{k-1}) / 2 * drho/dz, and the slopes of the flat layers are as before.
subroutine test_non_boussinesq(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(iso_state), target :: st
  type(iso_output) :: o
  real, parameter :: gx = 0.5 ! The density change per grid cell along the layers [kg m-3]
  real :: gradx(2:5), grady(2:5) ! The density gradients along the layers [kg m-4]
  real :: dx_m, spv, rho_a, rho_b, drdz ! A grid spacing [m], a specific volume [m3 kg-1] and densities [kg m-3]
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  type(ocean_OBC_type), pointer :: OBC => NULL() ! The open boundary conditions
  real, parameter :: dstep = 0.4 ! The change in the density of the lower layers per grid cell [kg m-3]
  real :: to_N2 ! A conversion to MKS units [nondim]
  integer :: i, j, k, K1, isc, jsc

  call test_fixture_init(fx, "iso_non_boussinesq", eos_lines)
  dx_m = fx%G%dxCu(fx%G%isc,fx%G%jsc) * fx%US%L_to_m
  gradx(:) = gx / dx_m ; grady(:) = 0.0
  call set_state(fx, st, 0.0, 0.0, 0.0, 0.0)
  allocate(st%tv%SpV_avg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke))
  do k=1,fx%GV%ke
    st%tv%SpV_avg(:,:,k) = fx%US%R_to_kg_m3 / (rho_top + sum(drho_k(1:k-1)))
  enddo
  st%tv%valid_SpV_halo = 1
  call save_shared_grid(fx, gcopy) ; fx%GV%Boussinesq = .false.
  call run_slopes(fx, st, o)
  do K1=2,fx%GV%ke
    rho_a = rho_top + sum(drho_k(1:K1-2)) ; rho_b = rho_top + sum(drho_k(1:K1-1))
    spv = 0.5 * (1.0/rho_a + 1.0/rho_b) ; drdz = drho_k(K1-1) / dz_m
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
      call check_real(error, o%N2_u(i,j,K1) * (fx%US%L_to_m * fx%US%m_to_Z * fx%US%s_to_T)**2, &
                      g_mks(fx) * spv * drdz * fx%G%mask2dCu(i,j), thr=1.0e-12, rel=.true., &
                      more="N2 at u-points uses the specific volume")
      call check_real(error, o%dzu(i,j,K1) * fx%US%Z_to_m, dz_m, thr=1.0e-12, rel=.true., &
                      more="the thickness of a non-Boussinesq layer is the difference in interface heights")
      call check_real(error, o%dzSxN(i,j,K1) * fx%US%Z_to_m * fx%US%s_to_T, 0.0, thr=1.0e-12, &
                      more="no slope, so no growth rate")
    enddo ; enddo
    do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real(error, o%N2_v(i,j,K1) * (fx%US%L_to_m * fx%US%m_to_Z * fx%US%s_to_T)**2, &
                      g_mks(fx) * spv * drdz * fx%G%mask2dCv(i,j), thr=1.0e-12, rel=.true., &
                      more="N2 at v-points uses the specific volume")
    enddo ; enddo
  enddo
  ! With a horizontal density gradient the slopes and the growth rate use the specific volume as well.
  call set_state(fx, st, gx, 0.0, 0.0, 0.0)
  call run_slopes(fx, st, o)
  do K1=2,fx%GV%ke
    rho_a = rho_top + sum(drho_k(1:K1-2)) ; rho_b = rho_top + sum(drho_k(1:K1-1))
    spv = 0.5 * (1.0/rho_a + 1.0/rho_b) ; drdz = drho_k(K1-1) / dz_m
    call check_real(error, o%dzSxN(fx%G%isc,fx%G%jsc,K1) * fx%US%Z_to_m * fx%US%s_to_T, &
                    sqrt(g_mks(fx) * spv * dz_m * drho_k(K1-1)) * abs(gradx(K1) / sqrt(gradx(K1)**2 + drdz**2)), &
                    thr=1.0e-12, rel=.true., more="the growth rate contribution uses the specific volume")
    call check_real(error, o%slope_x(fx%G%isc,fx%G%jsc,K1) * fx%US%Z_to_m * fx%US%m_to_L, &
                    gradx(K1) / sqrt(gradx(K1)**2 + drdz**2), thr=1.0e-12, more="the slope does not depend on it")
  enddo
  ! At open boundary faces with the interior stratification the specific volume is that of the column inside the domain,
  ! averaged between the layers above and below the interface.  Here the specific volume of each column differs, in
  ! both directions.  The density varies only in the zonal direction, so that the stratification at the southern face
  ! does not depend on which column it is taken from (#262).
  call set_state(fx, st, 0.0, 0.0, 0.0, 0.0, dstep=dstep)
  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%tv%SpV_avg(i,j,k) = fx%US%R_to_kg_m3 * (1.0 + 0.01*(i-fx%G%isc) + 0.002*(j-fx%G%jsc) + 0.003*k) / 1030.0
  enddo ; enddo ; enddo
  call make_test_obc(fx, OBC)
  call run_slopes(fx, st, o, OBC=OBC, OBC_N2=.true.)
  isc = fx%G%isc ; jsc = fx%G%jsc
  to_N2 = (fx%US%L_to_m * fx%US%m_to_Z * fx%US%s_to_T)**2
  do K1=2,fx%GV%ke
    ! Only the second interface has a horizontal change, of dstep per cell, in the density step
    drdz = (drho_k(K1-1) + merge(dstep*1.0, 0.0, K1 == 3)) / dz_m
    spv = 0.5 * (2.0 + 0.02*1.0 + 0.004*1.0 + 0.003*(K1 + K1-1)) / 1030.0
    call check_real(error, o%N2_u(isc+1,jsc+1,K1) * to_N2, g_mks(fx) * spv * drdz, thr=1.0e-12, rel=.true., &
                    more="N2 at an eastern face uses the specific volume of the column to its west")
    drdz = (drho_k(K1-1) + merge(dstep*3.0, 0.0, K1 == 3)) / dz_m
    spv = 0.5 * (2.0 + 0.06*1.0 + 0.003*(K1 + K1-1)) / 1030.0
    call check_real(error, o%N2_u(isc+2,jsc,K1) * to_N2, g_mks(fx) * spv * drdz, thr=1.0e-12, rel=.true., &
                    more="N2 at a western face uses the specific volume of the column to its east")
    drdz = (drho_k(K1-1) + merge(dstep*1.0, 0.0, K1 == 3)) / dz_m
    spv = 0.5 * (2.0 + 0.02*1.0 + 0.003*(K1 + K1-1)) / 1030.0
    call check_real(error, o%N2_v(isc+1,jsc,K1) * to_N2, g_mks(fx) * spv * drdz, thr=1.0e-12, rel=.true., &
                    more="N2 at a northern face uses the specific volume of the column to its south")
    drdz = (drho_k(K1-1) + merge(dstep*2.0, 0.0, K1 == 3)) / dz_m
    spv = 0.5 * (2.0 + 0.04*1.0 + 0.004*2.0 + 0.003*(K1 + K1-1)) / 1030.0
    call check_real(error, o%N2_v(isc+2,jsc+1,K1) * to_N2, g_mks(fx) * spv * drdz, thr=1.0e-12, rel=.true., &
                    more="N2 at a southern face uses the specific volume of the column to its north")
    ! Away from the boundaries the specific volume is the mean of the four values around the face.
    drdz = (drho_k(K1-1) + merge(dstep*0.5, 0.0, K1 == 3)) / dz_m
    spv = 0.5 * (2.0 + 0.01 + 0.004 + 0.003*(K1 + K1-1)) / 1030.0
    call check_real(error, o%N2_u(isc,jsc+1,K1) * to_N2, g_mks(fx) * spv * drdz, thr=1.0e-12, rel=.true., &
                    more="N2 at an interior u-face uses the mean specific volume of the columns on both sides")
    drdz = (drho_k(K1-1) + merge(dstep*1.0, 0.0, K1 == 3)) / dz_m
    spv = 0.5 * (2.0 + 0.02 + 0.006 + 0.003*(K1 + K1-1)) / 1030.0
    call check_real(error, o%N2_v(isc+1,jsc+1,K1) * to_N2, g_mks(fx) * spv * drdz, thr=1.0e-12, rel=.true., &
                    more="N2 at an interior v-face uses the mean specific volume of the columns on both sides")
  enddo
  call free_test_obc(OBC)
  call restore_shared_grid(fx, gcopy)
  deallocate(st%tv%SpV_avg)
  call test_fixture_end(fx)
end subroutine test_non_boussinesq

!> Give the layers of the state thicknesses that differ between layers, hk(k) = 150, 250, 100, 300 and 200 m, and
!! between neighboring columns, by the factor 1 + 0.25 mod(i + j + k, 2), and set the interfaces from them with a flat
!! surface at z = 0.  The factor alternates with k as well, so that the thicknesses of neighboring columns are not
!! proportional to each other, which would make the weights of the two columns equal.
subroutine set_unequal_thickness(fx, st)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(iso_state),         intent(inout) :: st !< The state, which has been allocated by set_state
  ! Local variables
  real, parameter :: hk(5) = [150.0, 250.0, 100.0, 300.0, 200.0] ! The layer thicknesses [m]
  integer :: i, j, k

  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%e(i,j,1) = 0.0
    do k=1,fx%GV%ke
      st%h(i,j,k) = (hk(k) * (1.0 + 0.25*real(modulo(i+j+k, 2)))) * fx%GV%m_to_H
      st%e(i,j,k+1) = st%e(i,j,k) - st%h(i,j,k) * fx%GV%H_to_Z
    enddo
  enddo ; enddo
end subroutine set_unequal_thickness

!> The expected slope, stratification and thickness at interface K of the face between the columns L = (iL,jL) and
!! R = (iR,jR), in MKS units, from the documented discretization of calc_isoneutral_slopes for a Boussinesq fluid:
!! the derivatives of density with temperature and salinity are evaluated at the mean temperature and salinity of the
!! four points around the face and at the mean of the interface pressures of the two columns (with the Stanley
!! correction from the second derivative at the interface of each column, if requested).  The gradient along the
!! layers is the mean of those in the layers above and below, weighted by the harmonic mean of their thicknesses
!! across the face, and the vertical gradient is the mean of those in the two columns, weighted by the harmonic mean
!! of the thicknesses of the two layers in each column.  This is written in the normalized form, not the rearranged
!! form of the code.
subroutine expected_face(fx, st, p_surf, iL, jL, iR, jR, K, Idx, stanley, slope, N2, dz)
  type(test_fixture_type), intent(in)  :: fx  !< The model setup
  type(iso_state),         intent(in)  :: st  !< The state
  real,                    intent(in)  :: p_surf !< The surface pressure [R L2 T-2 ~> Pa]
  integer,                 intent(in)  :: iL  !< The i-index of the first column
  integer,                 intent(in)  :: jL  !< The j-index of the first column
  integer,                 intent(in)  :: iR  !< The i-index of the second column
  integer,                 intent(in)  :: jR  !< The j-index of the second column
  integer,                 intent(in)  :: K   !< The interface
  real,                    intent(in)  :: Idx !< The inverse of the distance between the columns [L-1 ~> m-1]
  logical,                 intent(in)  :: stanley !< If true, add the Stanley correction
  real,                    intent(out) :: slope !< The expected slope [nondim]
  real,                    intent(out) :: N2    !< The expected buoyancy frequency squared [s-2]
  real,                    intent(out) :: dz    !< The expected thickness at the face [m]
  ! Local variables
  real :: pL, pR       ! The pressures at interface K of the two columns [R L2 T-2 ~> Pa]
  real :: T_f, S_f     ! The temperature [C ~> degC] and salinity [S ~> ppt] at the face
  real :: dR_dT, dR_dS ! The derivatives of density with temperature [R C-1 ~> kg m-3 degC-1] and
                       ! salinity [R S-1 ~> kg m-3 ppt-1]
  real :: d2L, d2R     ! The second derivatives of density with temperature in the columns [R C-2 ~> kg m-3 degC-2]
  real :: x1, x2, x4   ! Unused second derivatives [R S-2 ~> kg m-3 ppt-2], [R S-1 C-1 ~> kg m-3 ppt-1 degC-1] and
                       ! [T2 S-1 L-2 ~> kg m-3 ppt-1 Pa-1]
  real :: x5           ! An unused second derivative [T2 C-1 L-2 ~> kg m-3 degC-1 Pa-1]
  real :: drdiA, drdiB ! The density differences along the layers above and below [R ~> kg m-3]
  real :: drdkL, drdkR ! The density differences across the interface in the two columns [R ~> kg m-3]
  real :: HA, HB       ! Harmonic means across the face of the thicknesses of the layers [H ~> m or kg m-2]
  real :: HL, HR       ! Harmonic means of the thicknesses of the two layers in each column [H ~> m or kg m-2]
  real :: dzL, dzR     ! The distances between the layer centers in each column [Z ~> m]
  real :: drdz         ! The vertical density gradient [R Z-1 ~> kg m-4]
  real :: drdx         ! The horizontal density gradient at constant height [R L-1 ~> kg m-4]
  integer :: kk

  pL = p_surf ; pR = p_surf
  do kk=1,K-1
    pL = pL + fx%GV%g_Earth * fx%GV%H_to_RZ * st%h(iL,jL,kk)
    pR = pR + fx%GV%g_Earth * fx%GV%H_to_RZ * st%h(iR,jR,kk)
  enddo
  T_f = 0.25*((st%T(iL,jL,K) + st%T(iR,jR,K)) + (st%T(iL,jL,K-1) + st%T(iR,jR,K-1)))
  S_f = 0.25*((st%S(iL,jL,K) + st%S(iR,jR,K)) + (st%S(iL,jL,K-1) + st%S(iR,jR,K-1)))
  call calculate_density_derivs(T_f, S_f, 0.5*(pL + pR), dR_dT, dR_dS, st%EOS)
  drdiA = dR_dT * (st%T(iR,jR,K-1) - st%T(iL,jL,K-1)) + dR_dS * (st%S(iR,jR,K-1) - st%S(iL,jL,K-1))
  drdiB = dR_dT * (st%T(iR,jR,K) - st%T(iL,jL,K)) + dR_dS * (st%S(iR,jR,K) - st%S(iL,jL,K))
  drdkL = dR_dT * (st%T(iL,jL,K) - st%T(iL,jL,K-1)) + dR_dS * (st%S(iL,jL,K) - st%S(iL,jL,K-1))
  drdkR = dR_dT * (st%T(iR,jR,K) - st%T(iR,jR,K-1)) + dR_dS * (st%S(iR,jR,K) - st%S(iR,jR,K-1))
  if (stanley) then
    call calculate_density_second_derivs(0.5*(st%T(iL,jL,K) + st%T(iL,jL,K-1)), &
             0.5*(st%S(iL,jL,K) + st%S(iL,jL,K-1)), pL, x1, x2, d2L, x4, x5, st%EOS)
    call calculate_density_second_derivs(0.5*(st%T(iR,jR,K) + st%T(iR,jR,K-1)), &
             0.5*(st%S(iR,jR,K) + st%S(iR,jR,K-1)), pR, x1, x2, d2R, x4, x5, st%EOS)
    drdiA = drdiA + 0.5*(d2R * st%varT(iR,jR,K-1) - d2L * st%varT(iL,jL,K-1))
    drdiB = drdiB + 0.5*(d2R * st%varT(iR,jR,K) - d2L * st%varT(iL,jL,K))
  endif
  HA = 2.0 * st%h(iL,jL,K-1) * st%h(iR,jR,K-1) / (st%h(iL,jL,K-1) + st%h(iR,jR,K-1))
  HB = 2.0 * st%h(iL,jL,K) * st%h(iR,jR,K) / (st%h(iL,jL,K) + st%h(iR,jR,K))
  HL = 2.0 * st%h(iL,jL,K-1) * st%h(iL,jL,K) / (st%h(iL,jL,K-1) + st%h(iL,jL,K))
  HR = 2.0 * st%h(iR,jR,K-1) * st%h(iR,jR,K) / (st%h(iR,jR,K-1) + st%h(iR,jR,K))
  dzL = 0.5*(st%h(iL,jL,K-1) + st%h(iL,jL,K)) * fx%GV%H_to_Z
  dzR = 0.5*(st%h(iR,jR,K-1) + st%h(iR,jR,K)) * fx%GV%H_to_Z
  drdz = (HL * (drdkL / dzL) + HR * (drdkR / dzR)) / (HL + HR)
  drdx = ((HA * drdiA + HB * drdiB) / (HA + HB) - drdz * (st%e(iL,jL,K) - st%e(iR,jR,K))) * Idx
  slope = (drdx / sqrt((fx%US%Z_to_L * drdx)**2 + drdz**2)) * (fx%US%Z_to_m * fx%US%m_to_L)
  N2 = g_over_rho0(fx) * (drdz * fx%US%R_to_kg_m3 * fx%US%m_to_Z)
  dz = 0.5*(dzL + dzR) * fx%US%Z_to_m
end subroutine expected_face

!> Compare the slopes, stratification and thicknesses at all faces of the computational domain with expected_face.
!! The stratification is zero at the faces on the walls.
subroutine check_faces(error, fx, st, o, p_surf, stanley, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type),       intent(in)    :: fx    !< The model setup
  type(iso_state),               intent(in)    :: st    !< The state
  type(iso_output),              intent(in)    :: o     !< The outputs of the calculation
  real,                          intent(in)    :: p_surf !< The surface pressure [R L2 T-2 ~> Pa]
  logical,                       intent(in)    :: stanley !< True if the Stanley correction is used
  character(len=*),              intent(in)    :: label !< A description of the case
  ! Local variables
  real :: slope, N2, dz ! The expected slope [nondim], stratification [s-2] and thickness [m]
  real :: to_slope, to_N2 ! Conversions from model units to MKS [nondim]
  integer :: i, j, K

  to_slope = fx%US%Z_to_m * fx%US%m_to_L ; to_N2 = (fx%US%L_to_m * fx%US%m_to_Z * fx%US%s_to_T)**2
  do K=2,fx%GV%ke
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
      call expected_face(fx, st, p_surf, i, j, i+1, j, K, fx%G%IdxCu(i,j), stanley, slope, N2, dz)
      call check_real(error, o%slope_x(i,j,K) * to_slope, slope, thr=1.0e-12, more=label//": zonal slope")
      call check_real(error, o%N2_u(i,j,K) * to_N2, N2 * fx%G%mask2dCu(i,j), thr=1.0e-10, rel=.true., &
                      more=label//": N2 at u-points")
      call check_real(error, o%dzu(i,j,K) * fx%US%Z_to_m, dz, thr=1.0e-12, rel=.true., more=label//": dz at u-points")
    enddo ; enddo
    do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call expected_face(fx, st, p_surf, i, j, i, j+1, K, fx%G%IdyCv(i,j), stanley, slope, N2, dz)
      call check_real(error, o%slope_y(i,j,K) * to_slope, slope, thr=1.0e-12, more=label//": meridional slope")
      call check_real(error, o%N2_v(i,j,K) * to_N2, N2 * fx%G%mask2dCv(i,j), thr=1.0e-10, rel=.true., &
                      more=label//": N2 at v-points")
      call check_real(error, o%dzv(i,j,K) * fx%US%Z_to_m, dz, thr=1.0e-12, rel=.true., more=label//": dz at v-points")
    enddo ; enddo
  enddo
end subroutine check_faces

!> With layers whose thicknesses differ between layers and between neighboring columns, the gradients along the layers
!! and across the interfaces are weighted by harmonic means of the thicknesses, as in expected_face.  The density
!! changes along the layers below the second differ from those above, so the weights of the two layers make a
!! difference, as do those of the two columns.
subroutine test_unequal_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(iso_state), target :: st
  type(iso_output) :: o

  call test_fixture_init(fx, "iso_unequal", eos_lines)
  call set_state(fx, st, 0.5, -0.25, 0.0, 0.0, dstep=0.4, dstep_y=0.3)
  call set_unequal_thickness(fx, st)
  call run_slopes(fx, st, o)
  call check_faces(error, fx, st, o, 0.0, .false., "unequal thicknesses")
  call test_fixture_end(fx)
end subroutine test_unequal_thickness

!> With a nonlinear equation of state (WRIGHT), unequal thicknesses and a surface pressure, the derivatives of density
!! are those at the averages of temperature, salinity and pressure around each face, as in expected_face, and the
!! Stanley correction adds the difference between the columns of the second derivative of density with temperature
!! times the temperature variance.
subroutine test_nonlinear_eos(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(iso_state), target :: st
  type(iso_output) :: o, o_stanley
  real, allocatable, target :: p_surf(:,:) ! The surface pressure [R L2 T-2 ~> Pa]
  integer :: i, j, k

  call test_fixture_init(fx, "iso_nonlinear", wright_lines)
  call set_state(fx, st, 0.5, -0.25, 0.0, 0.0, dstep=0.4, dstep_y=0.3)
  call set_unequal_thickness(fx, st)
  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%varT(i,j,k) = (0.1 + 0.01*real(i + 2*j + 3*k)) * fx%US%degC_to_C**2
  enddo ; enddo ; enddo
  st%tv%varT => st%varT
  allocate(p_surf(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1.0e6*fx%US%Pa_to_RL2_T2)
  st%tv%p_surf => p_surf
  call run_slopes(fx, st, o)
  call check_faces(error, fx, st, o, 1.0e6*fx%US%Pa_to_RL2_T2, .false., "nonlinear EOS")
  call run_slopes(fx, st, o_stanley, use_stanley=.true.)
  call check_faces(error, fx, st, o_stanley, 1.0e6*fx%US%Pa_to_RL2_T2, .true., "nonlinear EOS with Stanley")
  call check(error, abs(o_stanley%slope_x(fx%G%isc,fx%G%jsc,3) - o%slope_x(fx%G%isc,fx%G%jsc,3)) > &
                    1.0e-6*abs(o%slope_x(fx%G%isc,fx%G%jsc,3)), more="the Stanley correction changes the slope")
  nullify(st%tv%p_surf, st%tv%varT)
  call test_fixture_end(fx)
end subroutine test_nonlinear_eos

!> The stratification and the growth rate at faces on land are zero, as they are multiplied by the face masks.  With
!! open boundary conditions in the domain, the slope at a face is multiplied by the larger of the masks of its two
!! columns, so a face between an ocean column and a land column keeps its slope, while a face between two land
!! columns has none.  The land columns here are (isc, jsc+2) and (isc+1, jsc+2).
subroutine test_land(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(iso_state), target :: st
  type(iso_output) :: o, o_land
  type(ocean_OBC_type), pointer :: OBC => NULL() ! The open boundary conditions
  type(shared_grid_copy) :: gcopy ! The copy of the shared grids that is restored at the end
  integer :: isc, jsc

  call test_fixture_init(fx, "iso_land", eos_lines)
  call save_shared_grid(fx, gcopy)
  isc = fx%G%isc ; jsc = fx%G%jsc
  call set_state(fx, st, 0.5, -0.25, 1.0e-3, -2.0e-3)
  call make_test_obc(fx, OBC)
  call run_slopes(fx, st, o, OBC=OBC)
  fx%G%mask2dT(isc:isc+1,jsc+2) = 0.0
  fx%G%mask2dCu(isc-1:isc+1,jsc+2) = 0.0
  fx%G%mask2dCv(isc:isc+1,jsc+1:jsc+2) = 0.0
  call run_slopes(fx, st, o_land, OBC=OBC)
  call check_real(error, o_land%N2_u(isc,jsc+2,3), 0.0, thr=0.0, more="no stratification at a u-face on land")
  call check_real(error, o_land%N2_v(isc,jsc+1,3), 0.0, thr=0.0, more="no stratification at a v-face on land")
  call check_real(error, o_land%dzSxN(isc+1,jsc+2,3), 0.0, thr=0.0, more="no growth rate at a u-face on land")
  call check_real(error, o_land%dzSyN(isc+1,jsc+1,3), 0.0, thr=0.0, more="no growth rate at a v-face on land")
  call check(error, o%dzSxN(isc+1,jsc+2,3) /= 0.0, more="there is a growth rate without the land")
  call check_real(error, o_land%slope_x(isc+1,jsc+2,3), o%slope_x(isc+1,jsc+2,3), thr=0.0, &
                  more="a u-face between land and ocean keeps its slope")
  call check(error, o%slope_x(isc+1,jsc+2,3) /= 0.0, more="the slope at that face is not zero")
  call check_real(error, o_land%slope_y(isc+1,jsc+1,3), o%slope_y(isc+1,jsc+1,3), thr=0.0, &
                  more="a v-face between ocean and land keeps its slope")
  call check_real(error, o_land%slope_x(isc,jsc+2,3), 0.0, thr=0.0, more="no slope between two land columns")
  call check_real(error, o_land%N2_u(isc+2,jsc+1,3), o%N2_u(isc+2,jsc+1,3), thr=0.0, &
                  more="the stratification away from the land is unchanged")
  call free_test_obc(OBC)
  call restore_shared_grid(fx, gcopy)
  call test_fixture_end(fx)
end subroutine test_land

! ----------------------------------------------------------------------------------------------------------------
!  Filling of massless layers
! ----------------------------------------------------------------------------------------------------------------

!> Fill the arrays of a column set that has a massless third layer, or, if group is true, massless layers 2 to 4.
subroutine set_fill_state(fx, h, T, S, group)
  type(test_fixture_type), intent(in)  :: fx !< The model setup
  real, allocatable,       intent(out) :: h(:,:,:) !< The layer thicknesses [H ~> m or kg m-2]
  real, allocatable,       intent(out) :: T(:,:,:) !< The temperatures, with meaningless values in the massless
                                                   !! layers [C ~> degC]
  real, allocatable,       intent(out) :: S(:,:,:) !< The salinities, with meaningless values in the massless
                                                   !! layers [S ~> ppt]
  logical, optional,       intent(in)  :: group !< If true, layers 2 to 4 are massless
  real, parameter :: T_prof(5) = [10.0, 12.0, 999.0, 16.0, 20.0] ! The temperatures [degC]
  real, parameter :: S_prof(5) = [35.0, 35.5, -9.0, 36.5, 37.0] ! The salinities [ppt]
  integer :: k

  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=100.0*fx%GV%m_to_H)
  allocate(T(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(S(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  h(:,:,3) = 0.0
  if (present(group)) then ; if (group) then
    h(:,:,2) = 0.0 ; h(:,:,4) = 0.0
  endif ; endif
  do k=1,fx%GV%ke
    T(:,:,k) = T_prof(k) * fx%US%degC_to_C
    S(:,:,k) = S_prof(k) * fx%US%ppt_to_S
  enddo
end subroutine set_fill_state

!> A zero diffusivity gives the input back, bit for bit, in the whole computational domain.
subroutine test_fill_copy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  real, allocatable :: h(:,:,:), T(:,:,:), S(:,:,:), Tf(:,:,:), Sf(:,:,:) ! The state and the filled temperature
                                                                           ! [C ~> degC] and salinity [S ~> ppt]
  integer :: is, ie, js, je

  call test_fixture_init(fx, "iso_fill_copy")
  call set_fill_state(fx, h, T, S)
  allocate(Tf, mold=T) ; allocate(Sf, mold=S)
  call vert_fill_TS(h, T, S, 0.0, Tf, Sf, fx%G, fx%GV, fx%US)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  call check_real_array(error, pack(Tf(is:ie,js:je,:), .true.), pack(T(is:ie,js:je,:), .true.), thr=0.0, &
                        more="temperature is copied")
  call check_real_array(error, pack(Sf(is:ie,js:je,:), .true.), pack(S(is:ie,js:je,:), .true.), thr=0.0, &
                        more="salinity is copied")
  call test_fixture_end(fx)
end subroutine test_fill_copy

!> A massless layer has a negligible weight in the implicit diffusion, whose balance is
!! (h_k + e_k + e_{k+1}) T_k - e_k T_{k-1} - e_{k+1} T_{k+1} = h_k T_k(old) with e_K = 2 kappa dt / (h_{k-1} + h_k + h0)
!! and so takes the properties of its neighbors, which here are weighted equally.  The thick layers, which are
!! 100 m thick, change very little by a diffusivity times time of 0.01 m2.  With halo_here, the halo points are filled
!! as well.  The larger thickness floor h0 of larger_h_denom only matters in a group of adjacent massless layers, and
!! with a diffusivity so small that the mixing between those layers is comparable to the negligible thickness, which
!! it is with h0 when 2e16 sqrt(kappa dt) is H_subroundoff: the massless layers then exchange their properties, while
!! with the default floor they keep them.
subroutine test_fill_massless(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  real, allocatable :: h(:,:,:), T(:,:,:), S(:,:,:), Tf(:,:,:), Sf(:,:,:) ! The state and the filled temperature
                                                                           ! [C ~> degC] and salinity [S ~> ppt]
  real, allocatable :: Tf4(:,:,:) ! The filled temperature of the group of massless layers with larger_h_denom
                                  ! [C ~> degC]
  real :: A(5,5), b(5), e(6) ! The matrix [H ~> m or kg m-2], right hand side and mixing across interfaces [H]
  real :: kap2, h0 ! Twice the diffusivity times time [H2 ~> m2 or kg2 m-4] and the minimum thickness [H]
  real :: kappa_dt ! The diffusivity times time [H Z ~> m2 or kg m-1]
  real :: expect(5) ! The expected filled temperature [degC]
  integer :: i, j, k, m, hl

  call test_fixture_init(fx, "iso_fill_massless")
  do m=1,5
    call set_fill_state(fx, h, T, S, group=(m >= 4))
    if (.not.allocated(Tf)) then ; allocate(Tf, mold=T) ; allocate(Sf, mold=S) ; endif
    Tf(:,:,:) = -999.0 ; Sf(:,:,:) = -999.0
    kappa_dt = 1.0e-2*fx%GV%m_to_H*fx%US%m_to_Z
    ! The diffusivity for which 2e16 sqrt(kappa dt) is H_subroundoff, in the units of the routine
    if (m >= 4) kappa_dt = (fx%GV%H_subroundoff / 2.0e16)**2 / (fx%US%Z_to_m * fx%GV%m_to_H)
    kap2 = 2.0 * kappa_dt * (fx%US%Z_to_m * fx%GV%m_to_H)
    hl = 0
    select case (m)
      case (1) ; call vert_fill_TS(h, T, S, kappa_dt, Tf, Sf, fx%G, fx%GV, fx%US)
      case (2) ; call vert_fill_TS(h, T, S, kappa_dt, Tf, Sf, fx%G, fx%GV, fx%US, halo_here=1) ; hl = 1
      case (3,4) ; call vert_fill_TS(h, T, S, kappa_dt, Tf, Sf, fx%G, fx%GV, fx%US, larger_h_denom=.true.)
      case (5) ; call vert_fill_TS(h, T, S, kappa_dt, Tf, Sf, fx%G, fx%GV, fx%US)
    end select
    h0 = fx%GV%H_subroundoff
    if ((m == 3) .or. (m == 4)) h0 = 1.0e-16 * sqrt(0.5 * kap2)
    do j=fx%G%jsc-hl,fx%G%jec+hl ; do i=fx%G%isc-hl,fx%G%iec+hl
      e(1) = 0.0 ; e(6) = 0.0
      do k=2,5 ; e(k) = kap2 / ((h(i,j,k-1) + h(i,j,k)) + h0) ; enddo
      A(:,:) = 0.0
      do k=1,5
        A(k,k) = (h(i,j,k) + fx%GV%H_subroundoff) + e(k) + e(k+1)
        if (k > 1) A(k,k-1) = -e(k)
        if (k < 5) A(k,k+1) = -e(k+1)
        b(k) = (h(i,j,k) + fx%GV%H_subroundoff) * (T(i,j,k) * fx%US%C_to_degC)
      enddo
      expect = solve_dense(A, b) ! This is a different algorithm from the tridiagonal solver in the routine.
      call check_real_array(error, Tf(i,j,:) * fx%US%C_to_degC, expect, thr=1.0e-8, &
                            more="filled temperature agrees with the implicit solution")
      do k=1,5 ; b(k) = (h(i,j,k) + fx%GV%H_subroundoff) * (S(i,j,k) * fx%US%S_to_ppt) ; enddo
      expect = solve_dense(A, b)
      call check_real_array(error, Sf(i,j,:) * fx%US%S_to_ppt, expect, thr=1.0e-8, &
                            more="filled salinity agrees with the implicit solution")
      if (m <= 3) then
        call check_real(error, Tf(i,j,3) * fx%US%C_to_degC, 14.0, thr=1.0e-3, &
                        more="the massless layer is the mean of its neighbors, not the value it had")
        call check_real(error, Sf(i,j,3) * fx%US%S_to_ppt, 36.0, thr=1.0e-3, &
                        more="the massless layer has the mean salinity of its neighbors")
        call check_real(error, Tf(i,j,1) * fx%US%C_to_degC, 10.0, thr=1.0e-3, &
                        more="a thick layer is not changed much")
        call check_real(error, Tf(i,j,5) * fx%US%C_to_degC, 20.0, thr=1.0e-3, &
                        more="the bottom thick layer is not changed much")
      endif
    enddo ; enddo
    if (m == 4) then
      Tf4 = Tf
      call check(error, abs(Tf(fx%G%isc,fx%G%jsc,3) - T(fx%G%isc,fx%G%jsc,3)) > 1.0*fx%US%degC_to_C, &
                 more="with larger_h_denom the massless layers of a group exchange their properties")
    elseif (m == 5) then
      call check_real(error, Tf(fx%G%isc,fx%G%jsc,3) * fx%US%C_to_degC, 999.0, thr=1.0e-6, &
                      more="with the default floor the massless layers of a group keep their properties")
      call check(error, abs(Tf4(fx%G%isc,fx%G%jsc,3) - Tf(fx%G%isc,fx%G%jsc,3)) > 1.0*fx%US%degC_to_C, &
                 more="larger_h_denom changes the filled values of a group of massless layers")
    endif
  enddo
  call test_fixture_end(fx)
end subroutine test_fill_massless

end module MOM_isopycnal_slopes_tests
