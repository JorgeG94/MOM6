! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the Zanna and Bolton (2020) closure for the momentum equations: the stress that is calculated from the
!! velocity gradients, its smoothing, the sharpening of the velocity gradients, the attenuation of Klower (2018), the
!! divergence of the stress and the neural network form of the stress.
!!
!! The tests run on the shared grid of the test fixture, which a driver sets to a 6 x 8 x 5 Cartesian beta-plane
!! with 3 halo points and uniform cells, which are 100 km square, or 100 km by 50 km in one driver, so that a dx that
!! is used in place of a dy is noticed.  The grid is periodic in x, with walls to the south and north.  The
!! closure uses the horizontal tension sh_xx at tracer points and the shearing strain sh_xy and the vorticity at
!! corner points that the horizontal viscosity calculates, so the tests provide these directly, either as uniform
!! values or as smooth patterns that are periodic in x.  With kappa = -ZB_SCALING * (the area of the cell) the stress
!! is, from the documentation of the module, at tracer points
!!   Txx = kappa (-vort sh_xy + (vort**2 + sh_xy**2 + sh_xx**2) / 2)  and
!!   Tyy = kappa (+vort sh_xy + (vort**2 + sh_xy**2 + sh_xx**2) / 2),
!! where vort and sh_xy are averaged to the tracer point, and at corner points Txy = kappa vort sh_xx, with sh_xx
!! averaged to the corner point.  ZB_TRACE_MODE removes the terms with the squares, or those with the products, and
!! ZB_SCHEME 1 uses the area-weighted average of the products at the corners rather than the product of the averages.
!! Because the stress is quadratic in the gradients, it is zero when the gradients are zero, it is quadratic in
!! their amplitude and linear in ZB_SCALING; and for gradients that are uniform in space the divergence of the
!! stress is zero, except in the rows next to the walls, where the stress is cut off by the land mask.  All of the
!! expected values are in MKS units and are compared with results that are converted to MKS units, so that a run with
!! dimensional rescaling tests dimensional consistency.
!!
!! Two problems of the module that cannot be shown by a failing check are noted where they matter:
!! compute_stress_divergence declares the accelerations that it adds to as intent(out), which gfortran happens to
!! handle as the module intends (bug #201), and ZB2020_init does not check ZB_KLOWER_SHEAR, ZB_TRACE_MODE or
!! ZB_SCHEME, so that a value other than those that are documented gives an attenuation that is never set or silently
!! drops a term of the stress, where the expected behavior, stopping the model, cannot be tested (bug #202).
module MOM_Zanna_Bolton_tests

use MOM_ANN, only : ANN_allocate, set_layer, set_input_normalization, set_output_normalization
use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : read_var, post_secs, missing
use MOM_Zanna_Bolton, only : ZB2020_CS, ZB2020_init, ZB2020_end, ZB2020_lateral_stress
use MOM_Zanna_Bolton, only : ZB2020_copy_gradient_and_thickness, filter_3D
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, to_string
use MOM_time_manager, only : time_type, set_time
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests

real, parameter :: pi = 4.0 * atan(1.0)  !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: h_m = 100.0           !< The thickness of each layer [m]

!> The model state, the control structure and the velocity gradients of a test
type :: zb_state
  type(ZB2020_CS) :: CS                   !< The Zanna-Bolton control structure
  logical :: use_zb = .false.             !< True if the closure is used
  real, allocatable :: u(:,:,:)           !< Zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)           !< Meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: h(:,:,:)           !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: diffu(:,:,:)       !< Zonal acceleration from viscosity [L T-2 ~> m s-2]
  real, allocatable :: diffv(:,:,:)       !< Meridional acceleration from viscosity [L T-2 ~> m s-2]
  real, allocatable :: sxx(:,:,:)         !< Horizontal tension at tracer points [T-1 ~> s-1]
  real, allocatable :: sxy(:,:,:)         !< Horizontal shearing strain at corners [T-1 ~> s-1]
  real, allocatable :: vort(:,:,:)        !< Vertical vorticity at corners [T-1 ~> s-1]
  real, allocatable :: hq(:,:,:)          !< Thickness at corners [H ~> m or kg m-2]
  real, allocatable :: dx2h(:,:)          !< dx**2 at tracer points [L2 ~> m2]
  real, allocatable :: dy2h(:,:)          !< dy**2 at tracer points [L2 ~> m2]
  real, allocatable :: dx2q(:,:)          !< dx**2 at corner points [L2 ~> m2]
  real, allocatable :: dy2q(:,:)          !< dy**2 at corner points [L2 ~> m2]
  integer :: kind = 1                     !< The form of the gradients, 1 for uniform and 2 for a smooth pattern
  real :: a = 0.0                         !< The uniform horizontal tension [s-1]
  real :: b = 0.0                         !< The uniform shearing strain [s-1]
  real :: c = 0.0                         !< The uniform vorticity [s-1]
  real :: gscale = 1.0                    !< A factor that multiplies the gradients of all layers [nondim]
  real :: amp = 1.0                       !< The value of ZB_SCALING [nondim]
  real, allocatable :: areaBu_saved(:,:)  !< The areas of the corner cells of the shared grid before a test changed
                                          !! them, which are given back when the test finishes [L2 ~> m2]
end type zb_state

contains

!> Collect the tests of the Zanna-Bolton closure
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("the closure is only used when it is turned on", test_init), &
    new_unittest("copied gradients are masked by land", test_copy), &
    new_unittest("zero gradients give zero stress and leave the acceleration alone", test_zero), &
    new_unittest("uniform gradients give the documented stress and no divergence", test_uniform), &
    new_unittest("stress of smooth gradients for each trace mode and scheme", test_stress_forms), &
    new_unittest("scheme 1 weights the products at the corners by their areas", test_scheme_areas), &
    new_unittest("stress is linear in the scaling and quadratic in the gradients", test_scaling), &
    new_unittest("acceleration is the thickness-weighted divergence of the stress", test_divergence), &
    new_unittest("Klower attenuation of the stress", test_klower), &
    new_unittest("one pass of the box filter in a marching halo", test_filter3d), &
    new_unittest("smoothing of the stress with passes and marching halos", test_stress_smooth), &
    new_unittest("sharpening of the velocity gradients", test_sharpen), &
    new_unittest("stress from a neural network", test_ann) ]
end subroutine collect_tests

!> Collect the test of the diagnostics, which has to be run by a driver that requests the diagnostics
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics are registered, posted and do not change the results", test_diagnostics) ]
end subroutine collect_diag_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> The text of a real number as a parameter value
function real_str(x) result(s)
  real, intent(in) :: x !< The number [nondim]
  character(len=:), allocatable :: s !< Its text
  character(len=32) :: buf

  write(buf, '(es16.8)') x
  s = trim(adjustl(buf))
end function real_str

!> The number of cells in the zonal direction of the computational domain
integer function n_i(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  n_i = fx%G%iec - fx%G%isc + 1
end function n_i

!> The number of cells in the meridional direction of the computational domain
integer function n_j(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  n_j = fx%G%jec - fx%G%jsc + 1
end function n_j

!> The zonal width of the grid cells, which is the same everywhere on the grid of the tests [m]
real function dx_m(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  dx_m = fx%G%dxT(fx%G%isc,fx%G%jsc) * fx%US%L_to_m
end function dx_m

!> The meridional width of the grid cells, which is the same everywhere on the grid of the tests [m]
real function dy_m(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  dy_m = fx%G%dyT(fx%G%isc,fx%G%jsc) * fx%US%L_to_m
end function dy_m

!> The factor that multiplies the gradients in layer k, which differs between the layers [nondim]
real function layer_factor(k)
  integer, intent(in) :: k !< The layer index

  layer_factor = 1.0 + 0.25*real(k-1)
end function layer_factor

!> The horizontal tension at a tracer point before any masking, in s-1, of layer k
real function f_xx(fx, st, i, j, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(zb_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the tracer point
  integer,                 intent(in) :: j  !< The j-index of the tracer point
  integer,                 intent(in) :: k  !< The layer index
  real :: x, y ! The zonal and meridional phases [nondim]

  x = 2.0*pi*real(i - fx%G%isc) / real(n_i(fx))
  y = pi*(real(j - fx%G%jsc) + 0.5) / real(n_j(fx))
  if (st%kind == 1) then
    f_xx = st%a
  else
    f_xx = 1.0e-5 * (0.5 + 0.8*cos(x + 0.3)*cos(y) + 0.3*cos(2.0*x)*cos(2.0*y))
  endif
  f_xx = (st%gscale * layer_factor(k)) * f_xx
end function f_xx

!> The horizontal shearing strain at a corner point before any masking, in s-1, of layer k
real function f_xy(fx, st, i, j, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(zb_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the corner point
  integer,                 intent(in) :: j  !< The j-index of the corner point
  integer,                 intent(in) :: k  !< The layer index
  real :: x, y ! The zonal and meridional phases [nondim]

  x = 2.0*pi*(real(i - fx%G%isc) + 0.5) / real(n_i(fx))
  y = pi*real(j - fx%G%jsc + 1) / real(n_j(fx))
  if (st%kind == 1) then
    f_xy = st%b
  else
    f_xy = 1.0e-5 * (-0.4 + 0.7*sin(x)*cos(y - 0.2) + 0.3*cos(2.0*x + 0.4)*sin(2.0*y))
  endif
  f_xy = (st%gscale * layer_factor(k)) * f_xy
end function f_xy

!> The vertical vorticity at a corner point before any masking, in s-1, of layer k
real function f_vort(fx, st, i, j, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(zb_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the corner point
  integer,                 intent(in) :: j  !< The j-index of the corner point
  integer,                 intent(in) :: k  !< The layer index
  real :: x, y ! The zonal and meridional phases [nondim]

  x = 2.0*pi*(real(i - fx%G%isc) + 0.5) / real(n_i(fx))
  y = pi*real(j - fx%G%jsc + 1) / real(n_j(fx))
  if (st%kind == 1) then
    f_vort = st%c
  else
    f_vort = 1.0e-5 * (0.6 + 0.5*cos(2.0*x + 1.0)*sin(y) - 0.2*cos(x)*cos(3.0*y))
  endif
  f_vort = (st%gscale * layer_factor(k)) * f_vort
end function f_vort

!> The thickness at a tracer point, in meters
real function f_h(fx, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: i  !< The i-index of the tracer point
  integer,                 intent(in) :: j  !< The j-index of the tracer point
  real :: x, y ! The zonal and meridional phases [nondim]

  x = 2.0*pi*real(i - fx%G%isc) / real(n_i(fx))
  y = pi*(real(j - fx%G%jsc) + 0.5) / real(n_j(fx))
  f_h = h_m * (1.0 + 0.3*cos(x)*cos(y))
end function f_h

!> The thickness at a corner point, in meters
real function f_hq(fx, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: i  !< The i-index of the corner point
  integer,                 intent(in) :: j  !< The j-index of the corner point
  real :: x, y ! The zonal and meridional phases [nondim]

  x = 2.0*pi*(real(i - fx%G%isc) + 0.5) / real(n_i(fx))
  y = pi*real(j - fx%G%jsc + 1) / real(n_j(fx))
  f_hq = h_m * (1.0 + 0.2*cos(x + 0.5)*sin(y))
end function f_hq

!> The horizontal tension at a tracer point with the land mask applied, in s-1
real function g_xx(fx, st, i, j, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(zb_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the tracer point
  integer,                 intent(in) :: j  !< The j-index of the tracer point
  integer,                 intent(in) :: k  !< The layer index

  g_xx = f_xx(fx, st, i, j, k) * fx%G%mask2dT(i,j)
end function g_xx

!> The horizontal shearing strain at a corner point with the land mask applied, in s-1
real function g_xy(fx, st, i, j, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(zb_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the corner point
  integer,                 intent(in) :: j  !< The j-index of the corner point
  integer,                 intent(in) :: k  !< The layer index

  g_xy = f_xy(fx, st, i, j, k) * fx%G%mask2dBu(i,j)
end function g_xy

!> The vertical vorticity at a corner point with the land mask applied, in s-1
real function g_vort(fx, st, i, j, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(zb_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the corner point
  integer,                 intent(in) :: j  !< The j-index of the corner point
  integer,                 intent(in) :: k  !< The layer index

  g_vort = f_vort(fx, st, i, j, k) * fx%G%mask2dBu(i,j)
end function g_vort

!> The masked vertical vorticity averaged to a tracer point, in s-1
real function vort_at_h(fx, st, i, j, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(zb_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the tracer point
  integer,                 intent(in) :: j  !< The j-index of the tracer point
  integer,                 intent(in) :: k  !< The layer index

  vort_at_h = 0.25 * ((g_vort(fx,st,i-1,j-1,k) + g_vort(fx,st,i,j,k)) + (g_vort(fx,st,i-1,j,k) + g_vort(fx,st,i,j-1,k)))
end function vort_at_h

!> The masked horizontal shearing strain averaged to a tracer point, in s-1
real function shear_at_h(fx, st, i, j, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(zb_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the tracer point
  integer,                 intent(in) :: j  !< The j-index of the tracer point
  integer,                 intent(in) :: k  !< The layer index

  shear_at_h = 0.25 * ((g_xy(fx,st,i-1,j-1,k) + g_xy(fx,st,i,j,k)) + (g_xy(fx,st,i-1,j,k) + g_xy(fx,st,i,j-1,k)))
end function shear_at_h

!> The norm of the velocity gradients that the neural network uses at a tracer point, the root of the sum over the
!! 3 x 3 points around it of the squares of the tension and of the vorticity and shearing strain averaged to each
!! point, in s-1
real function ann_norm(fx, st, i, j, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(zb_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the tracer point
  integer,                 intent(in) :: j  !< The j-index of the tracer point
  integer,                 intent(in) :: k  !< The layer index
  real :: sq ! The sum of the squared gradients [s-2]
  integer :: di, dj

  sq = 0.0
  do dj=-1,1 ; do di=-1,1
    sq = sq + ((g_xx(fx,st,i+di,j+dj,k)**2 + shear_at_h(fx,st,i+di,j+dj,k)**2) + &
               vort_at_h(fx,st,i+di,j+dj,k)**2) * fx%G%mask2dT(i+di,j+dj)
  enddo ; enddo
  ann_norm = sqrt(sq)
end function ann_norm

!> The expected stress at a tracer point in m2 s-2, for the trace mode ztype and the scheme zcons, from the gradients
!! that were copied to the closure
subroutine expect_txx(fx, st, i, j, k, ztype, zcons, Txx, Tyy)
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  type(zb_state),          intent(in)  :: st    !< The state
  integer,                 intent(in)  :: i     !< The i-index of the tracer point
  integer,                 intent(in)  :: j     !< The j-index of the tracer point
  integer,                 intent(in)  :: k     !< The layer index
  integer,                 intent(in)  :: ztype !< ZB_TRACE_MODE [nondim]
  integer,                 intent(in)  :: zcons !< ZB_SCHEME [nondim]
  real,                    intent(out) :: Txx   !< The xx stress [m2 s-2]
  real,                    intent(out) :: Tyy   !< The yy stress [m2 s-2]
  real :: vort_h, sh_h, vs, sum_sq, kappa ! The vorticity and shearing strain at the tracer point [s-1], their
                          ! product [s-2], half the sum of squares [s-2] and the scale factor [m2]

  vort_h = 0.25 * ((g_vort(fx,st,i-1,j-1,k) + g_vort(fx,st,i,j,k)) + (g_vort(fx,st,i-1,j,k) + g_vort(fx,st,i,j-1,k)))
  sh_h = 0.25 * ((g_xy(fx,st,i-1,j-1,k) + g_xy(fx,st,i,j,k)) + (g_xy(fx,st,i-1,j,k) + g_xy(fx,st,i,j-1,k)))
  sum_sq = 0.0
  if (ztype /= 1) sum_sq = 0.5 * ((vort_h**2 + sh_h**2) + g_xx(fx,st,i,j,k)**2)
  vs = 0.0
  if ((ztype /= 2) .and. (zcons == 0)) vs = vort_h * sh_h
  if ((ztype /= 2) .and. (zcons == 1)) then
    vs = 0.25 * (((fx%G%areaBu(i-1,j-1) * g_vort(fx,st,i-1,j-1,k)) * g_xy(fx,st,i-1,j-1,k) + &
                  (fx%G%areaBu(i,j) * g_vort(fx,st,i,j,k)) * g_xy(fx,st,i,j,k)) + &
                 ((fx%G%areaBu(i-1,j) * g_vort(fx,st,i-1,j,k)) * g_xy(fx,st,i-1,j,k) + &
                  (fx%G%areaBu(i,j-1) * g_vort(fx,st,i,j-1,k)) * g_xy(fx,st,i,j-1,k))) * fx%G%IareaT(i,j)
  endif
  kappa = -st%amp * (fx%G%areaT(i,j) * fx%US%L_to_m**2) * fx%G%mask2dT(i,j)
  Txx = kappa * (-vs + sum_sq)
  Tyy = kappa * (vs + sum_sq)
end subroutine expect_txx

!> The expected off-diagonal stress at a corner point in m2 s-2, for the trace mode ztype
real function expect_txy(fx, st, i, j, k, ztype)
  type(test_fixture_type), intent(in) :: fx    !< The model setup
  type(zb_state),          intent(in) :: st    !< The state
  integer,                 intent(in) :: i     !< The i-index of the corner point
  integer,                 intent(in) :: j     !< The j-index of the corner point
  integer,                 intent(in) :: k     !< The layer index
  integer,                 intent(in) :: ztype !< ZB_TRACE_MODE [nondim]
  real :: sh_xx_q, kappa ! The tension at the corner [s-1] and the scale factor [m2]

  expect_txy = 0.0
  if (ztype /= 2) then
    sh_xx_q = 0.25 * ((g_xx(fx,st,i+1,j+1,k) + g_xx(fx,st,i,j,k)) + (g_xx(fx,st,i+1,j,k) + g_xx(fx,st,i,j+1,k)))
    kappa = -st%amp * (fx%G%areaBu(i,j) * fx%US%L_to_m**2) * fx%G%mask2dBu(i,j)
    expect_txy = kappa * (g_vort(fx,st,i,j,k) * sh_xx_q)
  endif
end function expect_txy

!> Set up a test: open its parameters, initialize the closure and allocate the state.  If area_q_var is present,
!! the areas of the corner cells of the shared grid are changed by a smooth pattern, which is periodic in x and has
!! a relative amplitude of area_q_var, before the closure is initialized; zb_finish gives the areas back.
subroutine zb_setup(fx, st, name, lines, area_q_var)
  type(test_fixture_type), target, intent(inout) :: fx   !< The model setup
  type(zb_state),          intent(inout) :: st   !< The state, which is allocated here
  character(len=*),        intent(in)    :: name !< The name of the test, used for its parameter file
  character(len=*),        intent(in)    :: lines(:) !< Lines of MOM_input text for the test
  real,          optional, intent(in)    :: area_q_var !< The relative change of the areas of the corner cells [nondim]
  real :: x, y ! The zonal and meridional phases [nondim]
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB, nz, i, j

  call test_fixture_init(fx, name, ([ character(len=60) :: 'USE_ZB2020 = True', lines ]))
  if (present(area_q_var)) then
    st%areaBu_saved = fx%G%areaBu
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%IsdB,fx%G%IedB
      x = 2.0*pi*(real(i - fx%G%isc) + 0.5) / real(n_i(fx))
      y = pi*real(j - fx%G%jsc + 1) / real(n_j(fx))
      fx%G%areaBu(i,j) = st%areaBu_saved(i,j) * (1.0 + area_q_var * cos(x + 0.7) * cos(y - 0.4))
    enddo ; enddo
  endif
  call ZB2020_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CS, st%use_zb)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB ; nz = fx%GV%ke
  if (allocated(st%u)) deallocate(st%u, st%v, st%h, st%diffu, st%diffv, st%sxx, st%sxy, st%vort, st%hq, &
                                  st%dx2h, st%dy2h, st%dx2q, st%dy2q)
  allocate(st%u(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%v(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%h(isd:ied,jsd:jed,nz), source=h_m*fx%GV%m_to_H)
  allocate(st%diffu(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%diffv(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%sxx(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%sxy(IsdB:IedB,JsdB:JedB,nz), source=0.0)
  allocate(st%vort(IsdB:IedB,JsdB:JedB,nz), source=0.0)
  allocate(st%hq(IsdB:IedB,JsdB:JedB,nz), source=h_m*fx%GV%m_to_H)
  allocate(st%dx2h(isd:ied,jsd:jed), st%dy2h(isd:ied,jsd:jed))
  allocate(st%dx2q(IsdB:IedB,JsdB:JedB), st%dy2q(IsdB:IedB,JsdB:JedB))
  do j=jsd,jed ; do i=isd,ied
    st%dx2h(i,j) = fx%G%dxT(i,j)**2 ; st%dy2h(i,j) = fx%G%dyT(i,j)**2
  enddo ; enddo
  do j=JsdB,JedB ; do i=IsdB,IedB
    st%dx2q(i,j) = fx%G%dxBu(i,j)**2 ; st%dy2q(i,j) = fx%G%dyBu(i,j)**2
  enddo ; enddo
  st%amp = 1.0 ; st%gscale = 1.0
end subroutine zb_setup

!> Release the closure and the fixture
subroutine zb_finish(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(zb_state),          intent(inout) :: st !< The state
  type(zb_state) :: blank ! A state with nothing allocated, which is copied over the state to release it

  call ZB2020_end(st%CS)
  if (allocated(st%areaBu_saved)) fx%G%areaBu(:,:) = st%areaBu_saved(:,:)
  call test_fixture_end(fx)
  ! The control structure is initialized afresh by the next test, which a group pass in it does not allow
  st = blank
end subroutine zb_finish

!> Set the gradients and thicknesses of all of the layers from the functions of the test, in the internal units,
!! at all points including the halos, without any masking
subroutine fill_fields(fx, st, smooth_h)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(zb_state),          intent(inout) :: st !< The state
  logical,                 intent(in)    :: smooth_h !< If true, the thicknesses vary in space
  integer :: i, j, k

  do k=1,fx%GV%ke
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      st%sxx(i,j,k) = f_xx(fx, st, i, j, k) * fx%US%T_to_s
      if (smooth_h) st%h(i,j,k) = f_h(fx, i, j) * fx%GV%m_to_H
    enddo ; enddo
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%IsdB,fx%G%IedB
      st%sxy(i,j,k) = f_xy(fx, st, i, j, k) * fx%US%T_to_s
      st%vort(i,j,k) = f_vort(fx, st, i, j, k) * fx%US%T_to_s
      if (smooth_h) st%hq(i,j,k) = f_hq(fx, i, j) * fx%GV%m_to_H
    enddo ; enddo
  enddo
end subroutine fill_fields

!> Copy the gradients to the closure and apply it, adding to the accelerations
subroutine zb_run(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(zb_state),          intent(inout) :: st !< The state
  integer :: k

  do k=1,fx%GV%ke
    call ZB2020_copy_gradient_and_thickness(st%sxx(:,:,k), st%sxy(:,:,k), st%vort(:,:,k), st%hq(:,:,k), &
                                            fx%G, fx%GV, st%CS, k)
  enddo
  call ZB2020_lateral_stress(st%u, st%v, st%h, st%diffu, st%diffv, fx%G, fx%GV, st%CS, &
                             st%dx2h, st%dy2h, st%dx2q, st%dy2q)
end subroutine zb_run

!> The largest difference between the stress at tracer points of the closure and the expected stress, in m2 s-2, and
!! the largest expected value, over the rows j1 to j2 of the domain (counting the southern row as 1)
subroutine cmp_stress_h(fx, st, ztype, zcons, j1, j2, err, scale)
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  type(zb_state),          intent(in)  :: st    !< The state with the result
  integer,                 intent(in)  :: ztype !< ZB_TRACE_MODE [nondim]
  integer,                 intent(in)  :: zcons !< ZB_SCHEME [nondim]
  integer,                 intent(in)  :: j1    !< The first row to compare
  integer,                 intent(in)  :: j2    !< The last row to compare
  real,                    intent(out) :: err   !< The largest difference of Txx or Tyy [m2 s-2]
  real,                    intent(out) :: scale !< The largest expected Txx or Tyy [m2 s-2]
  real :: Txx, Tyy ! The expected stress [m2 s-2]
  integer :: i, j, k

  err = 0.0 ; scale = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc+j1-1,fx%G%jsc+j2-1 ; do i=fx%G%isc,fx%G%iec
    call expect_txx(fx, st, i, j, k, ztype, zcons, Txx, Tyy)
    err = max(err, abs(st%CS%Txx(i,j,k) * fx%US%L_T_to_m_s**2 - Txx), abs(st%CS%Tyy(i,j,k) * fx%US%L_T_to_m_s**2 - Tyy))
    scale = max(scale, abs(Txx), abs(Tyy))
  enddo ; enddo ; enddo
end subroutine cmp_stress_h

!> The largest difference between the off-diagonal stress of the closure and the expected stress, in m2 s-2, and the
!! largest expected value, over all of the corner points of the domain
subroutine cmp_stress_q(fx, st, ztype, err, scale)
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  type(zb_state),          intent(in)  :: st    !< The state with the result
  integer,                 intent(in)  :: ztype !< ZB_TRACE_MODE [nondim]
  real,                    intent(out) :: err   !< The largest difference of Txy [m2 s-2]
  real,                    intent(out) :: scale !< The largest expected Txy [m2 s-2]
  real :: Txy ! The expected stress [m2 s-2]
  integer :: i, j, k

  err = 0.0 ; scale = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%IscB,fx%G%IecB
    Txy = expect_txy(fx, st, i, j, k, ztype)
    err = max(err, abs(st%CS%Txy(i,j,k) * fx%US%L_T_to_m_s**2 - Txy))
    scale = max(scale, abs(Txy))
  enddo ; enddo ; enddo
end subroutine cmp_stress_q

! ----------------------------------------------------------------------------------------------------------------
!  Tests
! ----------------------------------------------------------------------------------------------------------------

!> The closure is only used if USE_ZB2020 is true, and the default is not to use it
subroutine test_init(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st

  call test_fixture_init(fx, "zb_off", [ character(len=60) :: 'USE_ZB2020 = False' ])
  call ZB2020_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CS, st%use_zb)
  call check(error, st%use_zb, .false., more="the closure is off when USE_ZB2020 is false")
  call check(error, allocated(st%CS%Txx), .false., more="nothing is allocated when the closure is off")
  call test_fixture_end(fx)
  call test_fixture_init(fx, "zb_default", [ character(len=60) :: 'DEBUG = False' ])
  call ZB2020_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CS, st%use_zb)
  call check(error, st%use_zb, .false., more="the closure is off by default")
  call test_fixture_end(fx)
  call zb_setup(fx, st, "zb_on", [ character(len=60) :: 'ZB_SCALING = 2.5' ])
  call check(error, st%use_zb, .true., more="the closure is on when USE_ZB2020 is true")
  call check(error, allocated(st%CS%Txx) .and. allocated(st%CS%Txy) .and. allocated(st%CS%sh_xx) .and. &
             allocated(st%CS%kappa_h), .true., more="the arrays are allocated when the closure is on")
  call check(error, allocated(st%CS%c_diss) .or. allocated(st%CS%maskw_h), .false., &
             more="no attenuation or filter arrays without Klower or filters")
  call check_real(error, st%CS%kappa_h(fx%G%isc,fx%G%jsc+1) * fx%US%L_to_m**2, -2.5 * (dx_m(fx) * dy_m(fx)), &
                  thr=1.0e-3, more="kappa is minus the scaling times the area")
  call check_real(error, st%CS%kappa_h(fx%G%isc,fx%G%jsc-1), 0.0, thr=0.0, more="kappa is zero in the land halo")
  call check_real(error, st%CS%kappa_q(fx%G%isc,fx%G%jsc-1), 0.0, thr=0.0, more="kappa is zero on the wall")
  call zb_finish(fx, st)
end subroutine test_init

!> The gradients that are copied to the closure are masked by land, and the thicknesses are copied
subroutine test_copy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  real :: err_xx, err_xy, err_vort, err_hq ! The largest differences from the masked gradients [s-1] and [m]
  integer :: i, j, k, n_masked

  call zb_setup(fx, st, "zb_copy", [ character(len=60) :: 'ZB_SCALING = 1.0' ])
  st%kind = 2
  call fill_fields(fx, st, .true.)
  call zb_run(fx, st)
  err_xx = 0.0 ; err_xy = 0.0 ; err_vort = 0.0 ; err_hq = 0.0 ; n_masked = 0
  do k=1,fx%GV%ke
    do j=fx%G%JscB-1,fx%G%jec+2 ; do i=fx%G%IscB-1,fx%G%iec+2
      err_xx = max(err_xx, abs(st%CS%sh_xx(i,j,k) * fx%US%s_to_T - g_xx(fx, st, i, j, k)))
      if (fx%G%mask2dT(i,j) == 0.0) n_masked = n_masked + 1
    enddo ; enddo
    do j=fx%G%jsc-2,fx%G%JecB+1 ; do i=fx%G%isc-2,fx%G%IecB+1
      err_xy = max(err_xy, abs(st%CS%sh_xy(i,j,k) * fx%US%s_to_T - g_xy(fx, st, i, j, k)))
      err_vort = max(err_vort, abs(st%CS%vort_xy(i,j,k) * fx%US%s_to_T - g_vort(fx, st, i, j, k)))
    enddo ; enddo
    do j=fx%G%jsc-1,fx%G%JecB ; do i=fx%G%isc-1,fx%G%IecB
      err_hq = max(err_hq, abs(st%CS%hq(i,j,k) * fx%GV%H_to_m - f_hq(fx, i, j)))
    enddo ; enddo
  enddo
  call check_real(error, err_xx, 0.0, thr=1.0e-18, more="the tension is the masked input")
  call check_real(error, err_xy, 0.0, thr=1.0e-18, more="the shearing strain is the masked input")
  call check_real(error, err_vort, 0.0, thr=1.0e-18, more="the vorticity is the masked input")
  call check_real(error, err_hq, 0.0, thr=1.0e-9, more="the thickness at corners is the input")
  call check(error, n_masked > 0, .true., more="some of the copied points are land, so the masking was tested")
  call check_real(error, st%CS%sh_xx(fx%G%isc,fx%G%jsc-1,1), 0.0, thr=0.0, more="no tension in the land halo")
  call check(error, abs(f_xx(fx, st, fx%G%isc, fx%G%jsc-1, 1)) > 0.0, .true., &
      more="the input in the land halo is not zero")
  call zb_finish(fx, st)
end subroutine test_copy

!> Zero gradients (which a uniform flow and a flow at rest have) give zero stress and no change of the acceleration
subroutine test_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st

  call zb_setup(fx, st, "zb_zero", [ character(len=60) :: 'ZB_SCALING = 1.0' ])
  st%kind = 1 ; st%a = 0.0 ; st%b = 0.0 ; st%c = 0.0
  call fill_fields(fx, st, .true.)
  ! The acceleration that is there before is kept (with the caveat of bug #201, see test_divergence)
  st%diffu(:,:,:) = 3.0e-4 * (1.0 / fx%US%L_T2_to_m_s2) ; st%diffv(:,:,:) = -2.0e-4 * (1.0 / fx%US%L_T2_to_m_s2)
  call zb_run(fx, st)
  call check_real(error, maxval(abs(st%CS%Txx)) + maxval(abs(st%CS%Tyy)) + maxval(abs(st%CS%Txy)), 0.0, thr=0.0, &
                  more="the stress is zero")
  call check_real(error, maxval(abs(st%diffu * fx%US%L_T2_to_m_s2 - 3.0e-4)), 0.0, thr=1.0e-18, &
                  more="the zonal acceleration is not changed")
  call check_real(error, maxval(abs(st%diffv * fx%US%L_T2_to_m_s2 + 2.0e-4)), 0.0, thr=1.0e-18, &
                  more="the meridional acceleration is not changed")
  call zb_finish(fx, st)
end subroutine test_zero

!> Uniform gradients give the stress that the documentation of the module gives, and the divergence only where the
!! walls cut off the stress
subroutine test_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  ! The uniform tension, shearing strain and vorticity of each case [s-1], and the trace mode and scheme
  integer, parameter :: ncase = 8
  real, parameter :: a(ncase) = [1.0e-5, 1.0e-5, 1.0e-5, 1.0e-5, 0.0, 0.0, 0.7e-5, 1.2e-5]
  real, parameter :: b(ncase) = [-0.7e-5, -0.7e-5, -0.7e-5, -0.7e-5, 0.0, 0.0, 0.9e-5, 0.0]
  real, parameter :: c(ncase) = [2.0e-5, 2.0e-5, 2.0e-5, 2.0e-5, 3.0e-5, 3.0e-5, 0.0, -1.5e-5]
  integer, parameter :: ztype(ncase) = [0, 1, 2, 0, 0, 1, 0, 0]
  integer, parameter :: zcons(ncase) = [1, 1, 1, 0, 1, 1, 1, 0]
  real :: kap, vs, ss, Txx, Tyy, Txy, dxm, dym, err, scale ! The value of kappa [m2], the product and the half sum
                   ! of squares of the gradients [s-2], the expected stress [m2 s-2], the zonal and meridional grid
                   ! spacings [m], and the error and size of accelerations [m s-2]
  integer :: ic, i, j, k

  do ic=1,ncase
    call zb_setup(fx, st, "zb_uniform"//to_string(ic), ([ character(len=60) :: 'ZB_SCALING = 1.3', &
                  'ZB_TRACE_MODE = '//to_string(ztype(ic)), 'ZB_SCHEME = '//to_string(zcons(ic)) ]))
    dxm = dx_m(fx) ; dym = dy_m(fx)
    st%kind = 1 ; st%a = a(ic) ; st%b = b(ic) ; st%c = c(ic) ; st%amp = 1.3
    call fill_fields(fx, st, .false.)
    call zb_run(fx, st)
    ! In the rows that are not next to the walls, the stress is that of the documentation of the module
    kap = -1.3 * (dxm * dym)
    vs = c(ic) * b(ic) ; ss = 0.5 * (c(ic)**2 + b(ic)**2 + a(ic)**2)
    if (ztype(ic) == 1) ss = 0.0
    if (ztype(ic) == 2) vs = 0.0
    Txx = kap * (-vs + ss) ; Tyy = kap * (vs + ss) ; Txy = kap * c(ic) * a(ic)
    if (ztype(ic) == 2) Txy = 0.0
    err = 0.0 ; scale = abs(Txx) + abs(Tyy) + abs(Txy)
    do k=1,fx%GV%ke ; do j=fx%G%jsc+1,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
      err = max(err, abs(st%CS%Txx(i,j,k) * fx%US%L_T_to_m_s**2 - Txx * layer_factor(k)**2), &
                     abs(st%CS%Tyy(i,j,k) * fx%US%L_T_to_m_s**2 - Tyy * layer_factor(k)**2))
    enddo ; enddo ; enddo
    call check_real(error, err, 0.0, thr=1.0e-12*scale*layer_factor(fx%GV%ke)**2, &
                    more="case "//to_string(ic)//": the diagonal stress is kappa (-vort sh_xy + (...)/2)")
    err = 0.0
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%IscB,fx%G%IecB
      err = max(err, abs(st%CS%Txy(i,j,k) * fx%US%L_T_to_m_s**2 - Txy * layer_factor(k)**2))
    enddo ; enddo ; enddo
    call check_real(error, err, 0.0, thr=1.0e-12*scale*layer_factor(fx%GV%ke)**2, &
                    more="case "//to_string(ic)//": the off-diagonal stress is kappa vort sh_xx")
    call check_real(error, abs(st%CS%Txy(fx%G%isc,fx%G%jsc-1,1)) + abs(st%CS%Txy(fx%G%isc,fx%G%jec,1)), 0.0, &
                    thr=0.0, more="case "//to_string(ic)//": no off-diagonal stress on the walls")
    ! The divergence of a uniform stress is zero, except where the wall cuts off the stress at one side of the point
    err = 0.0
    do k=1,fx%GV%ke
      do j=fx%G%jsc+1,fx%G%jec-1 ; do i=fx%G%IscB,fx%G%IecB
        err = max(err, abs(st%diffu(i,j,k)) * fx%US%L_T2_to_m_s2)
      enddo ; enddo
      do j=fx%G%jsc+1,fx%G%jec-2 ; do i=fx%G%isc,fx%G%iec
        err = max(err, abs(st%diffv(i,j,k)) * fx%US%L_T2_to_m_s2)
      enddo ; enddo
    enddo
    call check_real(error, err, 0.0, thr=1.0e-14, more="case "//to_string(ic)//": no divergence of a uniform stress")
    ! Next to the walls the stress has the value of the interior at one side and none at the other, and Txy is
    ! differenced across the row of cells in y
    k = 2
    err = 0.0 ; scale = 0.0
    do i=fx%G%IscB,fx%G%IecB
      err = max(err, abs(st%diffu(i,fx%G%jsc,k) * fx%US%L_T2_to_m_s2 - (Txy * layer_factor(k)**2) / dym), &
                     abs(st%diffu(i,fx%G%jec,k) * fx%US%L_T2_to_m_s2 + (Txy * layer_factor(k)**2) / dym))
    enddo
    scale = abs(Txy) / dym
    call check_real(error, err, 0.0, thr=1.0e-10*scale+1.0e-16, &
                    more="case "//to_string(ic)//": the divergence next to the walls is minus or plus Txy over dy")
    if (ztype(ic) /= 2 .and. a(ic)*c(ic) /= 0.0) call check(error, scale > 1.0e-7, .true., &
                    more="case "//to_string(ic)//": there is a divergence at the walls to check")
    call zb_finish(fx, st)
  enddo
end subroutine test_uniform

!> The stress of smooth gradients, for each trace mode and scheme, with the thickness and the rows next to walls.
!! Only the documented values are tested: ZB2020_init accepts any value of ZB_TRACE_MODE and ZB_SCHEME, and
!! compute_stress then silently drops terms, for example ZB_SCHEME = 2 drops the product of the vorticity and the
!! shearing strain from Txx and Tyy but keeps Txy (bug #202).  A check that such values stop the model is not
!! possible until ZB2020_init checks them.
subroutine test_stress_forms(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  integer, parameter :: ncase = 6
  integer, parameter :: ztype(ncase) = [0, 0, 1, 1, 2, 2]
  integer, parameter :: zcons(ncase) = [0, 1, 0, 1, 0, 1]
  real :: err, scale, err0, scale0, diff_schemes ! The error and size of the stress [m2 s-2], and the largest
                   ! difference between the stress of the two schemes [m2 s-2]
  real :: T0xx, T0yy, T1xx, T1yy ! The expected stress for the two schemes [m2 s-2]
  integer :: ic, i, j, k

  do ic=1,ncase
    call zb_setup(fx, st, "zb_forms"//to_string(ic), ([ character(len=60) :: 'ZB_SCALING = 0.8', &
                  'ZB_TRACE_MODE = '//to_string(ztype(ic)), 'ZB_SCHEME = '//to_string(zcons(ic)) ]))
    st%kind = 2 ; st%amp = 0.8
    call fill_fields(fx, st, .true.)
    call zb_run(fx, st)
    call cmp_stress_h(fx, st, ztype(ic), zcons(ic), 1, n_j(fx), err, scale)
    call check_real(error, err, 0.0, thr=1.0e-12*scale, more="case "//to_string(ic)//": diagonal stress")
    call check(error, scale > 1.0e-3, .true., more="case "//to_string(ic)//": there is stress to check")
    call cmp_stress_q(fx, st, ztype(ic), err0, scale0)
    call check_real(error, err0, 0.0, thr=1.0e-12*max(scale0, scale), &
        more="case "//to_string(ic)//": off-diagonal stress")
    if (ztype(ic) == 2) then
      call check_real(error, scale0, 0.0, thr=0.0, more="case "//to_string(ic)//": trace-only has no Txy")
      call check_real(error, maxval(abs(st%CS%Txx - st%CS%Tyy)), 0.0, thr=0.0, &
                      more="case "//to_string(ic)//": trace-only has Txx = Tyy")
    endif
    ! The two schemes differ in the product of the vorticity and shearing strain, so the expected stresses of the two
    ! schemes for these inputs must differ for the comparison above to tell them apart
    if (zcons(ic) == 1 .and. ztype(ic) /= 2) then
      diff_schemes = 0.0
      do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
        call expect_txx(fx, st, i, j, k, ztype(ic), 0, T0xx, T0yy)
        call expect_txx(fx, st, i, j, k, ztype(ic), 1, T1xx, T1yy)
        diff_schemes = max(diff_schemes, abs(T0xx - T1xx))
      enddo ; enddo ; enddo
      call check(error, diff_schemes > 1.0e-9*scale, .true., &
                 more="case "//to_string(ic)//": the inputs distinguish the schemes")
    endif
    call zb_finish(fx, st)
  enddo
end subroutine test_stress_forms

!> Scheme 1 weights the products of the vorticity and the shearing strain at the four corners of a cell by the areas
!! of the corner cells over the area of the cell.  These are all the same on the uniform grid of the tests, where
!! the weights are all 1, so the areas of the corner cells are changed by a smooth pattern for this test.
subroutine test_scheme_areas(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  real :: err, scale, err_q, scale_q ! The error and size of the stress [m2 s-2]
  real :: vs_w, vs_u, dvs, vs_max ! The area-weighted and the plain average of the products at the corners, their
                   ! largest difference and the largest weighted product [s-2]
  integer :: i, j, k

  call zb_setup(fx, st, "zb_areas", ([ character(len=60) :: 'ZB_SCALING = 0.8', 'ZB_TRACE_MODE = 1', &
                'ZB_SCHEME = 1' ]), area_q_var=0.3)
  st%kind = 2 ; st%amp = 0.8
  call fill_fields(fx, st, .true.)
  call zb_run(fx, st)
  call cmp_stress_h(fx, st, 1, 1, 1, n_j(fx), err, scale)
  call check_real(error, err, 0.0, thr=1.0e-12*scale, more="the diagonal stress with the corner areas")
  call check(error, scale > 1.0e-3, .true., more="there is a diagonal stress to check")
  call cmp_stress_q(fx, st, 1, err_q, scale_q)
  call check_real(error, err_q, 0.0, thr=1.0e-12*max(scale_q, scale), &
                  more="the off-diagonal stress with the corner areas")
  ! The weights differ from 1 enough that the stress without them would not pass the check above
  dvs = 0.0 ; vs_max = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    vs_w = 0.25 * (((fx%G%areaBu(i-1,j-1) * g_vort(fx,st,i-1,j-1,k)) * g_xy(fx,st,i-1,j-1,k) + &
                    (fx%G%areaBu(i,j) * g_vort(fx,st,i,j,k)) * g_xy(fx,st,i,j,k)) + &
                   ((fx%G%areaBu(i-1,j) * g_vort(fx,st,i-1,j,k)) * g_xy(fx,st,i-1,j,k) + &
                    (fx%G%areaBu(i,j-1) * g_vort(fx,st,i,j-1,k)) * g_xy(fx,st,i,j-1,k))) * fx%G%IareaT(i,j)
    vs_u = 0.25 * ((g_vort(fx,st,i-1,j-1,k) * g_xy(fx,st,i-1,j-1,k) + g_vort(fx,st,i,j,k) * g_xy(fx,st,i,j,k)) + &
                   (g_vort(fx,st,i-1,j,k) * g_xy(fx,st,i-1,j,k) + g_vort(fx,st,i,j-1,k) * g_xy(fx,st,i,j-1,k)))
    dvs = max(dvs, abs(vs_w - vs_u)) ; vs_max = max(vs_max, abs(vs_w))
  enddo ; enddo ; enddo
  call check(error, dvs > 1.0e-2*vs_max, .true., more="the areas of the corner cells change the weighted products")
  call zb_finish(fx, st)
end subroutine test_scheme_areas

!> The stress is linear in ZB_SCALING and quadratic in the gradients, and so is the acceleration
subroutine test_scaling(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  real, allocatable :: u1(:,:,:), v1(:,:,:), t1(:,:,:), t2(:,:,:), t3(:,:,:) ! The acceleration and stress of the
                   ! reference case [m s-2], [m2 s-2]
  real :: err, scale ! The error and size of the acceleration [m s-2]
  character(len=40) :: lab ! A label for failures
  integer :: ic

  do ic=1,3
    call zb_setup(fx, st, "zb_scaling"//to_string(ic), ([ character(len=60) :: &
                  'ZB_SCALING = '//real_str(merge(2.5, 1.0, ic == 2))]))
    st%kind = 2 ; st%amp = merge(2.5, 1.0, ic == 2)
    st%gscale = merge(3.0, 1.0, ic == 3)
    call fill_fields(fx, st, .true.)
    call zb_run(fx, st)
    if (ic == 1) then
      u1 = st%diffu * fx%US%L_T2_to_m_s2 ; v1 = st%diffv * fx%US%L_T2_to_m_s2
      t1 = st%CS%Txx * fx%US%L_T_to_m_s**2 ; t2 = st%CS%Tyy * fx%US%L_T_to_m_s**2 ; t3 = st%CS%Txy * fx%US%L_T_to_m_s**2
      call check(error, maxval(abs(u1)) > 1.0e-7, .true., more="there is an acceleration to scale")
    else
      scale = merge(2.5, 9.0, ic == 2)
      lab = "gradients 3 times give 9 times"
      if (ic == 2) lab = "ZB_SCALING 2.5 gives 2.5 times"
      err = maxval(abs(st%diffu * fx%US%L_T2_to_m_s2 - scale * u1)) + &
          maxval(abs(st%diffv * fx%US%L_T2_to_m_s2 - scale * v1))
      call check_real(error, err, 0.0, thr=1.0e-12*scale*maxval(abs(u1)), &
                      more=trim(lab)//" the acceleration")
      err = maxval(abs(st%CS%Txx * fx%US%L_T_to_m_s**2 - scale * t1)) + &
          maxval(abs(st%CS%Tyy * fx%US%L_T_to_m_s**2 - scale * t2)) &
          + maxval(abs(st%CS%Txy * fx%US%L_T_to_m_s**2 - scale * t3))
      call check_real(error, err, 0.0, thr=1.0e-12*scale*maxval(abs(t1)), &
                      more=trim(lab)//" the stress")
    endif
    call zb_finish(fx, st)
  enddo
end subroutine test_scaling

!> The acceleration is the divergence of the thickness-weighted stress, divided by the thickness, which is added to
!! the existing acceleration, with and without the Klower attenuation.
!!
!! The acceleration that is there before is kept, as ZB2020_lateral_stress documents.  compute_stress_divergence,
!! which does the adding, declares the accelerations intent(out), so by the Fortran standard their values on entry
!! are undefined (bug #201).  gfortran passes the arrays by reference and keeps the values, so the checks of the
!! sum here and in test_zero pass, and no deterministic check can show the problem.
subroutine test_divergence(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  real, allocatable :: fu(:,:,:), fv(:,:,:) ! The expected accelerations [m s-2]
  real :: err, scale, hu, hv, cc1, cc2, Mxx1, Mxx0, Mxy1, Mxy0, Myy1, Myy0 ! The error and size of the acceleration
                   ! [m s-2], the thicknesses at u and v-points [m], the attenuation [nondim] and the thickness
                   ! weighted stress at the faces of a cell [m3 s-2]
  real :: dxm, dym ! The zonal and meridional grid spacings [m]
  integer :: ic, i, j, k

  do ic=1,2
    call zb_setup(fx, st, "zb_div"//to_string(ic), ([ character(len=60) :: 'ZB_SCALING = 1.0', &
                  'ZB_KLOWER_R_DISS = '//merge("1.0 ", "-1.0", ic == 2), 'ZB_KLOWER_SHEAR = 1' ]))
    st%kind = 2 ; dxm = dx_m(fx) ; dym = dy_m(fx)
    call fill_fields(fx, st, .true.)
    ! The acceleration that is there before is kept (with the caveat of bug #201)
    st%diffu(:,:,:) = 1.0e-5 * (1.0 / fx%US%L_T2_to_m_s2) ; st%diffv(:,:,:) = -1.0e-5 * (1.0 / fx%US%L_T2_to_m_s2)
    call zb_run(fx, st)
    allocate(fu(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
    allocate(fv(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
    ! The thickness-weighted stress at the faces, M = T h (times the attenuation), in m3 s-2.  On the uniform grid
    ! the metric factors cancel, so the differences in x are divided by dx and those in y by dy.
    do k=1,fx%GV%ke
      do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
        hu = 0.5 * (fx%G%mask2dT(i,j)*f_h(fx,i,j) + fx%G%mask2dT(i+1,j)*f_h(fx,i+1,j))
        cc1 = 1.0 ; cc2 = 1.0
        if (ic == 2) then ; cc1 = st%CS%c_diss(i+1,j,k) ; cc2 = st%CS%c_diss(i,j,k) ; endif
        Mxx1 = ((st%CS%Txx(i+1,j,k) * cc1) * f_h(fx,i+1,j)) * fx%US%L_T_to_m_s**2
        Mxx0 = ((st%CS%Txx(i,j,k) * cc2) * f_h(fx,i,j)) * fx%US%L_T_to_m_s**2
        Mxy1 = (st%CS%Txy(i,j,k) * f_hq(fx,i,j)) * fx%US%L_T_to_m_s**2
        Mxy0 = (st%CS%Txy(i,j-1,k) * f_hq(fx,i,j-1)) * fx%US%L_T_to_m_s**2
        if (ic == 2) then
          Mxy1 = Mxy1 * (0.25 * ((st%CS%c_diss(i,j,k) + st%CS%c_diss(i+1,j+1,k)) + &
                                 (st%CS%c_diss(i,j+1,k) + st%CS%c_diss(i+1,j,k))))
          Mxy0 = Mxy0 * (0.25 * ((st%CS%c_diss(i,j-1,k) + st%CS%c_diss(i+1,j,k)) + &
                                 (st%CS%c_diss(i,j,k) + st%CS%c_diss(i+1,j-1,k))))
        endif
        fu(i,j,k) = 1.0e-5 + ((Mxx1 - Mxx0) / dxm + (Mxy1 - Mxy0) / dym) / hu
      enddo ; enddo
      do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
        hv = 0.5 * (fx%G%mask2dT(i,j)*f_h(fx,i,j) + fx%G%mask2dT(i,j+1)*f_h(fx,i,j+1))
        cc1 = 1.0 ; cc2 = 1.0
        if (ic == 2) then ; cc1 = st%CS%c_diss(i,j+1,k) ; cc2 = st%CS%c_diss(i,j,k) ; endif
        Myy1 = ((st%CS%Tyy(i,j+1,k) * cc1) * f_h(fx,i,j+1)) * fx%US%L_T_to_m_s**2
        Myy0 = ((st%CS%Tyy(i,j,k) * cc2) * f_h(fx,i,j)) * fx%US%L_T_to_m_s**2
        Mxy1 = (st%CS%Txy(i,j,k) * f_hq(fx,i,j)) * fx%US%L_T_to_m_s**2
        Mxy0 = (st%CS%Txy(i-1,j,k) * f_hq(fx,i-1,j)) * fx%US%L_T_to_m_s**2
        if (ic == 2) then
          Mxy1 = Mxy1 * (0.25 * ((st%CS%c_diss(i,j,k) + st%CS%c_diss(i+1,j+1,k)) + &
                                 (st%CS%c_diss(i,j+1,k) + st%CS%c_diss(i+1,j,k))))
          Mxy0 = Mxy0 * (0.25 * ((st%CS%c_diss(i-1,j,k) + st%CS%c_diss(i,j+1,k)) + &
                                 (st%CS%c_diss(i-1,j+1,k) + st%CS%c_diss(i,j,k))))
        endif
        fv(i,j,k) = -1.0e-5 + ((Myy1 - Myy0) / dym + (Mxy1 - Mxy0) / dxm) / hv
      enddo ; enddo
    enddo
    err = 0.0 ; scale = 0.0
    do k=1,fx%GV%ke
      do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
        err = max(err, abs(st%diffu(i,j,k) * fx%US%L_T2_to_m_s2 - fu(i,j,k)))
        scale = max(scale, abs(fu(i,j,k) - 1.0e-5))
      enddo ; enddo
    enddo
    call check_real(error, err, 0.0, thr=1.0e-9*scale, more="case "//to_string(ic)//": zonal acceleration")
    call check(error, scale > 1.0e-8, .true., more="case "//to_string(ic)//": there is a zonal acceleration to check")
    err = 0.0 ; scale = 0.0
    do k=1,fx%GV%ke
      do j=fx%G%JscB+1,fx%G%JecB-1 ; do i=fx%G%isc,fx%G%iec
        err = max(err, abs(st%diffv(i,j,k) * fx%US%L_T2_to_m_s2 - fv(i,j,k)))
        scale = max(scale, abs(fv(i,j,k) + 1.0e-5))
      enddo ; enddo
    enddo
    call check_real(error, err, 0.0, thr=1.0e-9*scale, more="case "//to_string(ic)//": meridional acceleration")
    call check(error, scale > 1.0e-8, .true., &
        more="case "//to_string(ic)//": there is a meridional acceleration to check")
    ! The meridional velocity points on the walls have no area and are not changed
    call check_real(error, maxval(abs(st%diffv(fx%G%isc:fx%G%iec,fx%G%JscB,:) * fx%US%L_T2_to_m_s2 + 1.0e-5)) + &
                    maxval(abs(st%diffv(fx%G%isc:fx%G%iec,fx%G%JecB,:) * fx%US%L_T2_to_m_s2 + 1.0e-5)), 0.0, &
                    thr=1.0e-18, more="case "//to_string(ic)//": the acceleration is not changed on the walls")
    deallocate(fu, fv)
    call zb_finish(fx, st)
  enddo
end subroutine test_divergence

!> The attenuation 1 / (1 + shear / (f R_diss)), with the two forms of the shear.  compute_c_diss only sets the
!! attenuation for ZB_KLOWER_SHEAR = 0 or 1, and ZB2020_init does not check the value, so with any other value the
!! stress is multiplied by c_diss as it was allocated, with no value set (bug #202).  That is not deterministic,
!! so it is not tested here.
subroutine test_klower(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  integer, parameter :: ncase = 4
  real, parameter :: rdiss(ncase) = [1.0, 1.0, 0.5, -1.0]
  integer, parameter :: kshear(ncase) = [0, 1, 1, 1]
  real :: f, shear, expected, err, cmin, cmax ! The Coriolis parameter [s-1], the shear [s-1], the expected
                   ! attenuation and its error, and the smallest and largest attenuation [nondim]
  integer :: ic, i, j, k

  do ic=1,ncase
    call zb_setup(fx, st, "zb_klower"//to_string(ic), ([ character(len=60) :: 'ZB_SCALING = 1.0', &
                  'ZB_KLOWER_R_DISS = '//real_str(rdiss(ic)), 'ZB_KLOWER_SHEAR = '//to_string(kshear(ic)) ]))
    call check(error, allocated(st%CS%c_diss), rdiss(ic) > 0.0, more="case "//to_string(ic)//": c_diss is allocated")
    st%kind = 2
    call fill_fields(fx, st, .true.)
    call zb_run(fx, st)
    if (rdiss(ic) > 0.0) then
      err = 0.0 ; cmin = 1.0 ; cmax = 0.0
      do k=1,fx%GV%ke ; do j=fx%G%jsc-1,fx%G%jec+1 ; do i=fx%G%isc-1,fx%G%iec+1
        f = abs(0.25 * ((fx%G%CoriolisBu(i,j) + fx%G%CoriolisBu(i-1,j-1)) + &
                        (fx%G%CoriolisBu(i-1,j) + fx%G%CoriolisBu(i,j-1)))) * fx%US%s_to_T
        shear = g_xx(fx, st, i, j, k)**2 + 0.25 * (((g_xy(fx,st,i-1,j-1,k)**2 + g_xy(fx,st,i,j,k)**2) + &
                                                    (g_xy(fx,st,i-1,j,k)**2 + g_xy(fx,st,i,j-1,k)**2)))
        if (kshear(ic) == 1) shear = shear + 0.25 * (((g_vort(fx,st,i-1,j-1,k)**2 + g_vort(fx,st,i,j,k)**2) + &
                                                      (g_vort(fx,st,i-1,j,k)**2 + g_vort(fx,st,i,j-1,k)**2)))
        expected = 1.0 / (1.0 + sqrt(shear) / (f * rdiss(ic)))
        err = max(err, abs(st%CS%c_diss(i,j,k) - expected))
        if ((j >= fx%G%jsc) .and. (j <= fx%G%jec)) then
          cmin = min(cmin, st%CS%c_diss(i,j,k)) ; cmax = max(cmax, st%CS%c_diss(i,j,k))
        endif
      enddo ; enddo ; enddo
      call check_real(error, err, 0.0, thr=1.0e-12, more="case "//to_string(ic)//": c_diss is 1 / (1 + shear / (f R))")
      call check(error, cmax < 1.0 .and. cmin > 0.0 .and. cmax - cmin > 1.0e-3, .true., &
                 more="case "//to_string(ic)//": the attenuation is between 0 and 1 and varies")
    endif
    call zb_finish(fx, st)
  enddo
end subroutine test_klower

!> One or more passes of the box filter, whose kernel is [1 2 1] x [1 2 1] / 16, multiply a mode of the form
!! cos(2 pi n i / ni) cos(m pi (j + 1/2) / nj) by cos(pi n / ni)**2 cos(m pi / (2 nj))**2 each time, whichever direction
!! is filtered first.  A land point is set to zero, and the number of iterations and the halo are updated.
subroutine test_filter3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  real, allocatable :: x(:,:,:), maskw(:,:) ! The field to filter [nondim] and the mask divided by 16 [nondim]
  real :: fac, err, expected, xi, yj ! The factor of one pass, the error and the expected value [nondim], phases
  integer, parameter :: nn_c(6) = [1, 2, 1, 3, 0, 1] !< The zonal wave numbers of the cases [nondim]
  integer, parameter :: mm_c(6) = [1, 1, 2, 0, 3, 1] !< The meridional mode numbers of the cases [nondim]
  integer, parameter :: halo_c(6) = [3, 3, 3, 2, 3, 1] !< The halo that is available in each case [nondim]
  integer, parameter :: rem_c(6) = [2, 1, 3, 2, 1, 3] !< The number of iterations that are asked for [nondim]
  integer :: icase, i, j, k, nn, mm, cur_halo, remaining, ncase_halo
  logical :: dir

  call zb_setup(fx, st, "zb_filter3d", [ character(len=60) :: 'ZB_SCALING = 1.0' ])
  allocate(x(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), maskw(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  maskw(:,:) = 1.0 / 16.0
  ! The case is the zonal wave number, the meridional mode number, the direction of the first pass, the available halo
  ! and the number of iterations that are asked for
  do icase=1,6
    nn = nn_c(icase) ; mm = mm_c(icase) ; dir = (mod(icase, 2) == 0)
    cur_halo = halo_c(icase) ; remaining = rem_c(icase)
    ncase_halo = min(cur_halo, remaining)
    do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      xi = 2.0*pi*real(nn*(i - fx%G%isc)) / real(n_i(fx))
      yj = pi*real(mm)*(real(j - fx%G%jsc) + 0.5) / real(n_j(fx))
      x(i,j,k) = cos(xi) * cos(yj) * real(k)
    enddo ; enddo ; enddo
    call filter_3D(x, maskw, fx%G%isd, fx%G%ied, fx%G%jsd, fx%G%jed, fx%G%isc, fx%G%iec, fx%G%jsc, fx%G%jec, &
                   fx%GV%ke, cur_halo, remaining, dir)
    fac = (cos(pi*real(nn)/real(n_i(fx))) * cos(0.5*pi*real(mm)/real(n_j(fx))))**2
    err = 0.0
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      xi = 2.0*pi*real(nn*(i - fx%G%isc)) / real(n_i(fx))
      yj = pi*real(mm)*(real(j - fx%G%jsc) + 0.5) / real(n_j(fx))
      expected = (fac**ncase_halo) * cos(xi) * cos(yj) * real(k)
      err = max(err, abs(x(i,j,k) - expected))
    enddo ; enddo ; enddo
    call check_real(error, err, 0.0, thr=1.0e-13, &
        more="case "//to_string(icase)//": the mode is multiplied by the factor")
    call check(error, cur_halo, halo_c(icase) - ncase_halo, &
               more="case "//to_string(icase)//": the available halo is reduced by the iterations")
    call check(error, remaining, rem_c(icase) - ncase_halo, &
               more="case "//to_string(icase)//": the remaining iterations are reduced")
    call check(error, abs(fac) < 0.99 .and. nn + mm > 0, .true., &
        more="case "//to_string(icase)//": the filter damps the mode")
  enddo
  ! A land point is set to zero by the filter, and its neighbors still see its value
  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    x(i,j,k) = cos(2.0*pi*real(i - fx%G%isc) / real(n_i(fx))) * cos(pi*(real(j - fx%G%jsc) + 0.5) / real(n_j(fx)))
  enddo ; enddo ; enddo
  maskw(fx%G%isc+1,fx%G%jsc+2) = 0.0
  cur_halo = 1 ; remaining = 1
  call filter_3D(x, maskw, fx%G%isd, fx%G%ied, fx%G%jsd, fx%G%jed, fx%G%isc, fx%G%iec, fx%G%jsc, fx%G%jec, &
                 fx%GV%ke, cur_halo, remaining, .true.)
  fac = (cos(pi/real(n_i(fx))) * cos(0.5*pi/real(n_j(fx))))**2
  call check_real(error, x(fx%G%isc+1,fx%G%jsc+2,1), 0.0, thr=0.0, more="the land point is zero")
  call check_real(error, x(fx%G%isc+2,fx%G%jsc+2,1), fac * cos(2.0*pi*2.0 / real(n_i(fx))) * &
                  cos(pi*(2.5) / real(n_j(fx))), thr=1.0e-13, &
                      more="the neighbors of a land point are filtered as usual")
  ! With no iterations left or no halo, nothing is done
  cur_halo = 0 ; remaining = 2
  x(:,:,:) = 1.0 ; x(fx%G%isc,fx%G%jsc,1) = 5.0
  call filter_3D(x, maskw, fx%G%isd, fx%G%ied, fx%G%jsd, fx%G%jed, fx%G%isc, fx%G%iec, fx%G%jsc, fx%G%jec, &
                 fx%GV%ke, cur_halo, remaining, .true.)
  call check_real(error, x(fx%G%isc,fx%G%jsc,1), 5.0, thr=0.0, more="no halo available: nothing is filtered")
  call check(error, remaining, 2, more="no halo available: the iterations remain")
  deallocate(x, maskw)
  call zb_finish(fx, st)
end subroutine test_filter3d

!> Apply the kernel [1 2 1] x [1 2 1] / 16 to a field that is periodic in x, in the rows r1 to r2, with the mask,
!! and with zero beyond the rows -1 and nj+1
subroutine ref_smooth(ni, nj, r1, r2, mk, x)
  integer, intent(in)    :: ni !< The number of points in x [nondim]
  integer, intent(in)    :: nj !< The number of rows between the walls [nondim]
  integer, intent(in)    :: r1 !< The first row that is filtered [nondim]
  integer, intent(in)    :: r2 !< The last row that is filtered [nondim]
  real,    intent(in)    :: mk(ni,-1:nj+1) !< The mask [nondim]
  real,    intent(inout) :: x(ni,-1:nj+1) !< The field, which is replaced by the filtered field [arbitrary]
  real :: y(ni,-1:nj+1) ! The filtered field [arbitrary]
  integer :: i, j, di, dj
  real, parameter :: w(-1:1) = [1.0, 2.0, 1.0] ! The weights of the kernel in each direction [nondim]

  y(:,:) = x(:,:)
  do j=r1,r2 ; do i=1,ni
    y(i,j) = 0.0
    do dj=-1,1 ; do di=-1,1
      y(i,j) = y(i,j) + (w(di)*w(dj)) * x(modulo(i-1+di, ni)+1, j+dj)
    enddo ; enddo
    y(i,j) = (y(i,j) / 16.0) * mk(i,j)
  enddo ; enddo
  x(:,:) = y(:,:)
end subroutine ref_smooth

!> The stress that is smoothed with a number of passes is the stress smoothed with the box kernel, for the
!! marching halos of one pass or more.  The divergence of the stress uses the stress in a halo of one point, so the
!! smoothed stress must also be right in the halo columns, which are copies of the columns at the other side of the
!! periodic domain.  When the passes after the last exchange leave a point of halo, as in the cases (2, 4) and
!! (3, 4), there is no further exchange, so the stress in the halo is the one that the filter calculates there, and
!! the acceleration at the western face of the domain, which is the same face as the eastern face, uses it.
subroutine test_stress_smooth(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  integer, parameter :: ncase = 5
  integer, parameter :: npass(ncase) = [1, 2, 3, 3, 3]
  integer, parameter :: march(ncase) = [4, 4, 1, 2, 4]
  real, allocatable :: Aq(:,:,:), mh(:,:), mq(:,:), r(:,:) ! The unsmoothed stress [L2 T-2 ~> m2 s-2], the masks
                   ! [nondim] and a reference field [L2 T-2 ~> m2 s-2], over the domain and one row beyond each wall
  real :: err, err_halo, scale, chg ! The errors in the domain and in the halo columns, the size of the stress and the
                   ! change by smoothing [L2 T-2 ~> m2 s-2]
  real :: err_face, scale_face ! The difference of the zonal accelerations at the western and eastern faces of the
                   ! domain and the largest zonal acceleration [m s-2]
  integer :: ic, i, j, k, ni, nj, ip, f, iq, jq

  do ic=0,ncase
    call zb_setup(fx, st, "zb_smooth"//to_string(ic), ([ character(len=60) :: 'ZB_SCALING = 1.0', &
                  'STRESS_SMOOTH_PASS = '//to_string(merge(0, npass(max(ic,1)), ic == 0)), &
                  'ZB_MARCHING_HALO = '//to_string(march(max(ic,1))) ]))
    ni = n_i(fx) ; nj = n_j(fx)
    st%kind = 2
    call fill_fields(fx, st, .true.)
    call zb_run(fx, st)
    if (ic == 0) then
      allocate(Aq(ni,-1:nj+1,3), source=0.0)
      allocate(mh(ni,-1:nj+1), mq(ni,-1:nj+1), source=0.0)
      do j=0,nj+1 ; do i=1,ni
        mh(i,j) = fx%G%mask2dT(fx%G%isc+i-1,fx%G%jsc+j-1)
      enddo ; enddo
      do j=0,nj ; do i=1,ni
        mq(i,j) = fx%G%mask2dBu(fx%G%isc+i-1,fx%G%jsc+j-1)
      enddo ; enddo
      ! The corner at the eastern face of the last cell is the same as the western face of the first cell
      do k=1,2
        do j=0,nj+1 ; do i=1,ni
          Aq(i,j,k) = merge(st%CS%Txx(fx%G%isc+i-1,fx%G%jsc+j-1,2), st%CS%Tyy(fx%G%isc+i-1,fx%G%jsc+j-1,2), k == 1)
        enddo ; enddo
      enddo
      do j=0,nj ; do i=1,ni
        Aq(i,j,3) = st%CS%Txy(fx%G%isc+i-1,fx%G%jsc+j-1,2)
      enddo ; enddo
      call check(error, maxval(abs(Aq(:,:,3))) > 0.0, .true., more="the unsmoothed Txy is not zero")
    else
      allocate(r(ni,-1:nj+1))
      err = 0.0 ; err_halo = 0.0 ; scale = 0.0 ; chg = 0.0
      do f=1,3
        r(:,:) = Aq(:,:,f)
        do ip=1,npass(ic)
          if (f < 3) call ref_smooth(ni, nj, 1, nj, mh, r)
          if (f == 3) call ref_smooth(ni, nj, 0, nj, mq, r)
        enddo
        chg = max(chg, maxval(abs(Aq(:,:,f) - r(:,:))))
        do j=merge(0, 1, f == 3),nj ; do i=1,ni
          iq = fx%G%isc + i - 1
          if (f == 1) err = max(err, abs(st%CS%Txx(iq,fx%G%jsc+j-1,2) - r(i,j)))
          if (f == 2) err = max(err, abs(st%CS%Tyy(iq,fx%G%jsc+j-1,2) - r(i,j)))
          if (f == 3) err = max(err, abs(st%CS%Txy(iq,fx%G%jsc+j-1,2) - r(i,j)))
          scale = max(scale, abs(r(i,j)))
        enddo ; enddo
        ! The halo columns that the divergence uses: the stress at tracer points to the west and east of the domain,
        ! and Txy at the western face of the domain, which are the periodic copies of the stress in the domain
        do j=0,merge(nj, nj+1, f == 3)
          jq = fx%G%jsc + j - 1
          if (f == 1) err_halo = max(err_halo, abs(st%CS%Txx(fx%G%isc-1,jq,2) - r(ni,j)), &
                                               abs(st%CS%Txx(fx%G%iec+1,jq,2) - r(1,j)))
          if (f == 2) err_halo = max(err_halo, abs(st%CS%Tyy(fx%G%isc-1,jq,2) - r(ni,j)), &
                                               abs(st%CS%Tyy(fx%G%iec+1,jq,2) - r(1,j)))
          if (f == 3) err_halo = max(err_halo, abs(st%CS%Txy(fx%G%isc-1,jq,2) - r(ni,j)))
        enddo
      enddo
      call check_real(error, err * fx%US%L_T_to_m_s**2, 0.0, thr=1.0e-11*scale*fx%US%L_T_to_m_s**2, &
                      more="case "//to_string(ic)//": smoothed stress is the stress smoothed with the kernel")
      call check_real(error, err_halo * fx%US%L_T_to_m_s**2, 0.0, thr=1.0e-11*scale*fx%US%L_T_to_m_s**2, &
                      more="case "//to_string(ic)//": the smoothed stress in the halo columns is the periodic copy")
      call check(error, chg > 1.0e-3*scale, .true., &
                 more="case "//to_string(ic)//": smoothing changes the stress")
      deallocate(r)
    endif
    ! The western and eastern faces of the periodic domain are the same face, so they have the same acceleration.  In
    ! symmetric memory, which the unit tests use, the acceleration is calculated at both.
    err_face = 0.0 ; scale_face = 0.0
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec
      err_face = max(err_face, abs(st%diffu(fx%G%isc-1,j,k) - st%diffu(fx%G%iec,j,k)) * fx%US%L_T2_to_m_s2)
      scale_face = max(scale_face, abs(st%diffu(fx%G%iec,j,k)) * fx%US%L_T2_to_m_s2)
    enddo ; enddo
    call check_real(error, err_face, 0.0, thr=1.0e-12*scale_face, &
                    more="case "//to_string(ic)//": the acceleration at the western face is that at the eastern face")
    call check(error, scale_face > 1.0e-9, .true., more="case "//to_string(ic)//": there is an acceleration to compare")
    call zb_finish(fx, st)
  enddo
  deallocate(Aq, mh, mq)
end subroutine test_stress_smooth

!> The sharpened velocity gradients are the gradients minus the smoothed gradients, and the stress is calculated from
!! them; uniform gradients are not changed by smoothing away from the walls, so they have no sharpened gradients or
!! stress there.  The halo of the gradient filter is the smallest of ZB_MARCHING_HALO, VG_SHARP_PASS and the halo of
!! the grid, but at least 2, so the cases with 1 and 2 passes have a halo of 2, and that with 4 passes a halo of 3,
!! with which the tension is exchanged after its first 2 passes and the shearing strain and vorticity after their
!! first pass, before the remaining passes.  The stress at the western tracer points of the domain uses the
!! sharpened gradients at the corners on the western face of the domain, and the stress in the halo, which the
!! divergence uses, the sharpened gradients in the halo, so the gradients are compared with the reference, which is
!! periodic in x, in the halo columns too, and the expected stress is calculated from the reference.
subroutine test_sharpen(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  integer, parameter :: ncase = 3 ! The number of cases of smooth gradients, which are followed by a case of uniform
                                  ! gradients
  integer, parameter :: npass(ncase+1) = [1, 2, 4, 2]    ! The values of VG_SHARP_PASS
  integer, parameter :: march(ncase+1) = [4, 4, 4, 1]    ! The values of ZB_MARCHING_HALO
  integer, parameter :: hpf_halo(ncase+1) = [2, 2, 3, 2] ! The expected halo of the filter
  real, allocatable :: rg(:,:,:) ! The reference sharpened tension, shearing strain and vorticity, in the domain and
                   ! one row beyond each wall, with the tension at tracer points and the others at corners [s-1]
  real, allocatable :: mh(:,:), mq(:,:) ! The masks at tracer and corner points [nondim]
  real :: err, scale ! The error and size of the gradients [s-1], or of the stress [m2 s-2]
  real :: err_q, scale_q ! The error and size of the off-diagonal stress [m2 s-2]
  real :: vh, sh, sxq ! The vorticity and shearing strain at a tracer point and the tension at a corner [s-1]
  real :: kap ! The scale factor of the stress [m2]
  real :: Txx, Tyy, Txy ! The expected stress [m2 s-2]
  integer :: ic, i, j, k, ni, nj, f, jj, im, iw, ie

  do ic=1,ncase+1
    call zb_setup(fx, st, "zb_sharp"//to_string(ic), ([ character(len=60) :: 'ZB_SCALING = 1.0', 'ZB_SCHEME = 0', &
                  'VG_SHARP_PASS = '//to_string(npass(ic)), 'ZB_MARCHING_HALO = '//to_string(march(ic)) ]))
    call check(error, st%CS%HPF_halo, hpf_halo(ic), more="case "//to_string(ic)//": the halo of the gradient filter")
    ni = n_i(fx) ; nj = n_j(fx)
    allocate(rg(ni,-1:nj+1,3), mh(ni,-1:nj+1), mq(ni,-1:nj+1), source=0.0)
    do j=0,nj+1 ; do i=1,ni
      mh(i,j) = fx%G%mask2dT(fx%G%isc+i-1,fx%G%jsc+j-1)
    enddo ; enddo
    do j=0,nj ; do i=1,ni
      mq(i,j) = fx%G%mask2dBu(fx%G%isc+i-1,fx%G%jsc+j-1)
    enddo ; enddo
    if (ic <= ncase) then
      st%kind = 2
      call fill_fields(fx, st, .true.)
      call zb_run(fx, st)
      k = 3
      err = 0.0 ; scale = 0.0
      do f=1,3
        ! The input to the sharpening is the masked gradient
        do j=-1,nj+1 ; do i=1,ni
          jj = fx%G%jsc + j - 1
          if (f == 1) rg(i,j,f) = g_xx(fx, st, fx%G%isc+i-1, jj, k) * merge(1.0, 0.0, (j >= 0) .and. (j <= nj+1))
          if (f == 2) rg(i,j,f) = g_xy(fx, st, fx%G%isc+i-1, jj, k) * merge(1.0, 0.0, (j >= 0) .and. (j <= nj))
          if (f == 3) rg(i,j,f) = g_vort(fx, st, fx%G%isc+i-1, jj, k) * merge(1.0, 0.0, (j >= 0) .and. (j <= nj))
        enddo ; enddo
        scale = max(scale, maxval(abs(rg(:,:,f))))
        call copy_field(rg(:,:,f), mh, mq, ni, nj, f, npass(ic))
        ! The domain, and the halo columns to the west and, at tracer points, to the east
        do j=merge(0, 1, f > 1),nj ; do i=0,merge(ni+1, ni, f == 1)
          iw = modulo(i-1, ni) + 1
          if (f == 1) err = max(err, abs(st%CS%sh_xx(fx%G%isc+i-1,fx%G%jsc+j-1,k) * fx%US%s_to_T - rg(iw,j,f)))
          if (f == 2) err = max(err, abs(st%CS%sh_xy(fx%G%isc+i-1,fx%G%jsc+j-1,k) * fx%US%s_to_T - rg(iw,j,f)))
          if (f == 3) err = max(err, abs(st%CS%vort_xy(fx%G%isc+i-1,fx%G%jsc+j-1,k) * fx%US%s_to_T - rg(iw,j,f)))
        enddo ; enddo
      enddo
      call check_real(error, err, 0.0, thr=1.0e-10*scale, &
          more="case "//to_string(ic)//": gradients minus smoothed gradients, in the domain and the halo columns")
      ! The stress is calculated from the sharpened gradients (scheme 0, with the product of the averages), which are
      ! taken from the reference, where the corner to the west of the first column is that of the last column
      err = 0.0 ; scale = 0.0
      do j=1,nj ; do i=1,ni
        im = modulo(i-2, ni) + 1
        vh = 0.25 * ((rg(im,j-1,3) + rg(i,j,3)) + (rg(im,j,3) + rg(i,j-1,3)))
        sh = 0.25 * ((rg(im,j-1,2) + rg(i,j,2)) + (rg(im,j,2) + rg(i,j-1,2)))
        kap = -(fx%G%areaT(fx%G%isc+i-1,fx%G%jsc+j-1) * fx%US%L_to_m**2) * fx%G%mask2dT(fx%G%isc+i-1,fx%G%jsc+j-1)
        Txx = kap * (-vh*sh + 0.5*((vh**2 + sh**2) + rg(i,j,1)**2))
        Tyy = kap * (vh*sh + 0.5*((vh**2 + sh**2) + rg(i,j,1)**2))
        err = max(err, abs(st%CS%Txx(fx%G%isc+i-1,fx%G%jsc+j-1,k) * fx%US%L_T_to_m_s**2 - Txx), &
                       abs(st%CS%Tyy(fx%G%isc+i-1,fx%G%jsc+j-1,k) * fx%US%L_T_to_m_s**2 - Tyy))
        scale = max(scale, abs(Txx), abs(Tyy))
      enddo ; enddo
      call check_real(error, err, 0.0, thr=1.0e-11*scale, &
                      more="case "//to_string(ic)//": Txx and Tyy are calculated from the sharpened gradients")
      ! Txy at the corners, including those on the western face of the domain and on the walls, from the tension
      ! averaged to the corners
      err_q = 0.0 ; scale_q = 0.0
      do j=0,nj ; do i=0,ni
        iw = modulo(i-1, ni) + 1 ; ie = modulo(i, ni) + 1
        sxq = 0.25 * ((rg(ie,j+1,1) + rg(iw,j,1)) + (rg(ie,j,1) + rg(iw,j+1,1)))
        kap = -(fx%G%areaBu(fx%G%isc+i-1,fx%G%jsc+j-1) * fx%US%L_to_m**2) * fx%G%mask2dBu(fx%G%isc+i-1,fx%G%jsc+j-1)
        Txy = kap * (rg(iw,j,3) * sxq)
        err_q = max(err_q, abs(st%CS%Txy(fx%G%isc+i-1,fx%G%jsc+j-1,k) * fx%US%L_T_to_m_s**2 - Txy))
        scale_q = max(scale_q, abs(Txy))
      enddo ; enddo
      call check_real(error, err_q, 0.0, thr=1.0e-11*max(scale_q, scale), &
                      more="case "//to_string(ic)//": Txy is calculated from the sharpened gradients")
      call check(error, scale > 1.0e-3 .and. scale_q > 1.0e-3, .true., &
                 more="case "//to_string(ic)//": there is a stress to check")
    else
      ! Uniform gradients: smoothing leaves them alone away from the walls, so sharpening leaves nothing
      st%kind = 1 ; st%a = 1.0e-5 ; st%b = -0.7e-5 ; st%c = 2.0e-5
      call fill_fields(fx, st, .false.)
      call zb_run(fx, st)
      err = 0.0 ; err_q = 0.0
      do k=1,fx%GV%ke ; do j=fx%G%jsc+3,fx%G%jec-3 ; do i=fx%G%isc,fx%G%iec
        err = max(err, abs(st%CS%sh_xx(i,j,k)) * fx%US%s_to_T)
        err_q = max(err_q, abs(st%CS%Txx(i,j,k)), abs(st%CS%Tyy(i,j,k)), abs(st%CS%Txy(i,j,k)))
      enddo ; enddo ; enddo
      call check_real(error, err, 0.0, thr=1.0e-17, &
                      more="uniform gradients: no tension is left after sharpening away from the walls")
      call check_real(error, err_q * fx%US%L_T_to_m_s**2, 0.0, thr=1.0e-9, &
                      more="uniform gradients: no stress is left after sharpening away from the walls")
      call check(error, abs(st%CS%sh_xx(fx%G%isc,fx%G%jsc,1)) * fx%US%s_to_T > 1.0e-6, .true., &
                 more="uniform gradients: the sharpened gradient next to the wall is not zero")
    endif
    deallocate(rg, mh, mq)
    call zb_finish(fx, st)
  enddo
end subroutine test_sharpen

!> Replace a field with the field minus its smoothed field, with npass passes of the kernel, for the field of
!! tracer points (f=1) or corner points (f>1)
subroutine copy_field(r, mh, mq, ni, nj, f, npass)
  integer, intent(in)    :: ni !< The number of points in x [nondim]
  integer, intent(in)    :: nj !< The number of rows between the walls [nondim]
  real,    intent(inout) :: r(ni,-1:nj+1) !< The field, which is replaced by the sharpened field [arbitrary]
  real,    intent(in)    :: mh(ni,-1:nj+1) !< The mask of tracer points [nondim]
  real,    intent(in)    :: mq(ni,-1:nj+1) !< The mask of corner points [nondim]
  integer, intent(in)    :: f !< 1 for a field at tracer points, 2 or 3 for a field at corner points
  integer, intent(in)    :: npass !< The number of passes of the filter [nondim]
  real :: x(ni,-1:nj+1) ! The smoothed field [arbitrary]
  integer :: ip

  x(:,:) = r(:,:)
  do ip=1,npass
    if (f == 1) call ref_smooth(ni, nj, 1, nj, mh, x)
    if (f > 1) call ref_smooth(ni, nj, 0, nj, mq, x)
  enddo
  r(:,:) = r(:,:) - x(:,:)
end subroutine copy_field

!> The expected stress from the network of test_ann at a tracer point, in m2 s-2, for the output o, which is Txy at
!! the tracer point for o = 1, Txx for o = 2 and Tyy for o = 3
real function ann_stress(fx, st, o, i, j, k, in_mean, in_norm, bias, out_norm, out_mean)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  type(zb_state),          intent(in) :: st  !< The state
  integer,                 intent(in) :: o   !< The output of the network
  integer,                 intent(in) :: i   !< The i-index of the tracer point
  integer,                 intent(in) :: j   !< The j-index of the tracer point
  integer,                 intent(in) :: k   !< The layer index
  real,                    intent(in) :: in_mean(:)  !< The means of the inputs [nondim]
  real,                    intent(in) :: in_norm(:)  !< The inverses of the standard deviations of the inputs [nondim]
  real,                    intent(in) :: bias(:)     !< The biases of the outputs [nondim]
  real,                    intent(in) :: out_norm(:) !< The standard deviations of the outputs [nondim]
  real,                    intent(in) :: out_mean(:) !< The means of the outputs [nondim]
  real :: nrm, grad, y ! The norm of the gradients and the gradient that the output picks [s-1], and the output of
                       ! the network [nondim]
  integer :: p ! The input that the output picks

  ann_stress = 0.0
  if (fx%G%mask2dT(i,j) == 0.0) return
  nrm = ann_norm(fx, st, i, j, k)
  ! The shearing strain to the west (input 4), the tension to the east (input 9 + 6) and the vorticity to the north
  ! (input 18 + 8)
  if (o == 1) then
    p = 4 ; grad = shear_at_h(fx, st, i-1, j, k)
  elseif (o == 2) then
    p = 15 ; grad = g_xx(fx, st, i+1, j, k)
  else
    p = 26 ; grad = vort_at_h(fx, st, i, j+1, k)
  endif
  y = (((grad / nrm - in_mean(p)) * in_norm(p) + bias(o)) * out_norm(o)) + out_mean(o)
  ann_stress = -(fx%G%areaT(i,j) * fx%US%L_to_m**2) * (nrm**2 * y)
end function ann_stress

!> The stress from a neural network that has one linear layer, in which each output picks one input: the first
!! output (Txy) the shearing strain at the tracer point to the west, the second (Txx) the tension at the point to the
!! east and the third (Tyy) the vorticity at the point to the north.  The 3 x 3 stencil of each field is flattened in
!! the order of Fortran arrays, with the zonal index varying fastest, so the inputs 4, 6 and 8 of a field are the
!! points to the west, east and north and its input 5 is the centre, which the stencil gives in either order.  The
!! inputs are the gradients over their norm (the root of the sum of the squares over the stencil), which the network
!! normalizes as (x - mean) * norm, where the norm is the inverse of the standard deviation; the output of the layer,
!! which has a bias, is multiplied by the output norm and added to the output mean, and the stress is that times the
!! norm squared and kappa.  The off-diagonal stress at a corner is the average of the first output at the four tracer
!! points around it.
subroutine test_ann(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  real :: w(3,27) ! The weights of the network [nondim]
  real :: in_mean(27), in_norm(27) ! The means and the inverses of the standard deviations of the inputs [nondim]
  real, parameter :: bias(3) = [0.05, -0.03, 0.02]     ! The biases of the outputs [nondim]
  real, parameter :: out_norm(3) = [0.5, 2.0, 1.25]    ! The standard deviations of the outputs [nondim]
  real, parameter :: out_mean(3) = [0.01, -0.02, 0.03] ! The means of the outputs [nondim]
  real :: Txx, Tyy, Txy, err, scale ! The expected stress and the error and size of the stress [m2 s-2]
  real :: Txyc(0:1,0:1) ! The off-diagonal stress at the tracer points that are around a corner [m2 s-2]
  integer :: i, j, k, n, ci, cj

  call zb_setup(fx, st, "zb_ann", [ character(len=60) :: 'ZB_SCALING = 1.0', 'ZB_SCHEME = 0' ])
  ! The network is created in place of the one that is read from a file
  w(:,:) = 0.0 ; w(1,4) = 1.0 ; w(2,15) = 1.0 ; w(3,26) = 1.0
  do n=1,27
    in_mean(n) = 0.02*real(n) - 0.3 ; in_norm(n) = 1.0 + 0.05*real(n)
  enddo
  call ANN_allocate(st%CS%ann_Tall, 2, [27, 3])
  call set_layer(st%CS%ann_Tall, 1, w, bias, .false.)
  call set_input_normalization(st%CS%ann_Tall, means=in_mean, norms=in_norm)
  call set_output_normalization(st%CS%ann_Tall, means=out_mean, norms=out_norm)
  st%CS%use_ann = .true.
  st%kind = 2
  call fill_fields(fx, st, .true.)
  call zb_run(fx, st)
  k = 2
  err = 0.0 ; scale = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    Txx = ann_stress(fx, st, 2, i, j, k, in_mean, in_norm, bias, out_norm, out_mean)
    Tyy = ann_stress(fx, st, 3, i, j, k, in_mean, in_norm, bias, out_norm, out_mean)
    err = max(err, abs(st%CS%Txx(i,j,k) * fx%US%L_T_to_m_s**2 - Txx), abs(st%CS%Tyy(i,j,k) * fx%US%L_T_to_m_s**2 - Tyy))
    scale = max(scale, abs(Txx), abs(Tyy))
  enddo ; enddo
  call check_real(error, err, 0.0, thr=1.0e-9*scale, &
      more="Txx and Tyy are kappa |grad V|**2 times the outputs of the network for the tension to the east and the "//&
           "vorticity to the north")
  call check(error, scale > 1.0e-3, .true., more="there is a stress from the network to check")
  ! The off-diagonal stress is the average of the first output at the four tracer points around the corner
  err = 0.0 ; scale = 0.0
  do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%IscB,fx%G%IecB
    do cj=0,1 ; do ci=0,1
      Txyc(ci,cj) = ann_stress(fx, st, 1, i+ci, j+cj, k, in_mean, in_norm, bias, out_norm, out_mean)
    enddo ; enddo
    Txy = 0.25 * ((Txyc(1,1) + Txyc(0,0)) + (Txyc(1,0) + Txyc(0,1))) * fx%G%mask2dBu(i,j)
    err = max(err, abs(st%CS%Txy(i,j,k) * fx%US%L_T_to_m_s**2 - Txy))
    scale = max(scale, abs(Txy))
  enddo ; enddo
  call check_real(error, err, 0.0, thr=1.0e-9*scale, &
      more="Txy is the average over the four neighbors of the output for the shearing strain to the west")
  call check(error, scale > 1.0e-3, .true., more="there is an off-diagonal stress from the network to check")
  call zb_finish(fx, st)
end subroutine test_ann

!> The diagnostics are registered, posted and do not change the results, and the values that are written are those
!! of the closure: the stress, the attenuation, the accelerations and the source of kinetic energy, which is the
!! product of the velocity, the thickness and the acceleration at the faces of a cell, summed over its faces and
!! divided by twice its area.  The diag_table that the test fixture writes asks for instantaneous values, which the
!! diagnostic manager writes to unit_test_diags.nc when it is closed.
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(zb_state) :: st
  real, allocatable :: u1(:,:,:), v1(:,:,:), t1(:,:,:), t3(:,:,:) ! The results with the diagnostics [L T-2 ~> m s-2],
                   ! [L2 T-2 ~> m2 s-2]
  real, allocatable :: exp_ke(:,:,:)  ! The expected source of kinetic energy [m3 s-3]
  real, allocatable :: exp_txx(:,:,:) ! The expected Txx [m2 s-2]
  real, allocatable :: exp_cd(:,:,:)  ! The expected attenuation [nondim]
  real, allocatable :: exp_u(:,:,:)   ! The expected zonal acceleration at the faces of the domain [m s-2]
  real :: ke_e, ke_w, ke_n, ke_s ! The products of the velocity, thickness, area and acceleration at the eastern,
                   ! western, northern and southern faces of a cell [m5 s-3]
  real, parameter :: u_m_s = 0.1, v_m_s = -0.05 ! The velocities [m s-1]
  type(time_type) :: t_post ! The time of the posts, the end of the first output interval of the diag_table
  integer :: ipass, i, j, k, ii, jj, ncid, ierr

  call zb_setup(fx, st, "zb_diags", [ character(len=60) :: 'ZB_SCALING = 1.0', 'ZB_KLOWER_R_DISS = 1.0' ])
  call check(error, st%CS%id_ZB2020u > 0 .and. st%CS%id_ZB2020v > 0 .and. st%CS%id_KE_ZB2020 > 0, .true., &
             more="the accelerations and the energy source are registered")
  call check(error, st%CS%id_Txx > 0 .and. st%CS%id_Tyy > 0 .and. st%CS%id_Txy > 0 .and. st%CS%id_cdiss > 0, .true., &
             more="the stress and the attenuation are registered")
  st%kind = 2
  call fill_fields(fx, st, .true.)
  st%u(:,:,:) = u_m_s * fx%US%m_s_to_L_T ; st%v(:,:,:) = v_m_s * fx%US%m_s_to_L_T
  t_post = set_time(post_secs)
  do ipass=1,2
    if (ipass == 2) then
      st%CS%id_ZB2020u = -1 ; st%CS%id_ZB2020v = -1 ; st%CS%id_KE_ZB2020 = -1
      st%CS%id_Txx = -1 ; st%CS%id_Tyy = -1 ; st%CS%id_Txy = -1 ; st%CS%id_cdiss = -1
      st%diffu(:,:,:) = 0.0 ; st%diffv(:,:,:) = 0.0
    endif
    call enable_averaging(1.0*fx%US%s_to_T, t_post, fx%diag)
    call zb_run(fx, st)
    call disable_averaging(fx%diag)
    if (ipass == 1) then
      u1 = st%diffu ; v1 = st%diffv ; t1 = st%CS%Txx ; t3 = st%CS%Txy
      call check(error, maxval(abs(u1)) > 0.0, .true., more="there is an acceleration")
    endif
  enddo
  call check_real(error, maxval(abs(st%diffu - u1)) + maxval(abs(st%diffv - v1)) + maxval(abs(st%CS%Txx - t1)) + &
                  maxval(abs(st%CS%Txy - t3)), 0.0, thr=0.0, more="the diagnostics do not change the results")

  ! The expected values at the points of the domain, in MKS units.  The accelerations started from zero, so they are
  ! those of the closure.
  allocate(exp_ke(n_i(fx),n_j(fx),fx%GV%ke), exp_txx(n_i(fx),n_j(fx),fx%GV%ke), exp_cd(n_i(fx),n_j(fx),fx%GV%ke))
  allocate(exp_u(n_i(fx)+1,n_j(fx),fx%GV%ke))
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    ii = i - fx%G%isc + 1 ; jj = j - fx%G%jsc + 1
    ke_e = ke_face_u(i, j, k) ; ke_w = ke_face_u(i-1, j, k)
    ke_n = ke_face_v(i, j, k) ; ke_s = ke_face_v(i, j-1, k)
    exp_ke(ii,jj,k) = (0.5 * ((ke_e + ke_w) + (ke_n + ke_s))) / (fx%G%areaT(i,j) * fx%US%L_to_m**2)
    exp_txx(ii,jj,k) = t1(i,j,k) * fx%US%L_T_to_m_s**2
    exp_cd(ii,jj,k) = st%CS%c_diss(i,j,k)
  enddo ; enddo ; enddo
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    exp_u(i-fx%G%isc+2,j-fx%G%jsc+1,k) = u1(i,j,k) * fx%US%L_T2_to_m_s2
  enddo ; enddo ; enddo
  call check(error, maxval(abs(exp_ke)) > 0.0, .true., more="there is a source of kinetic energy to check")

  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call check_posted(error, ncid, "KE_ZB2020", exp_ke)
    call check_posted(error, ncid, "Txx", exp_txx)
    call check_posted(error, ncid, "c_diss", exp_cd)
    call check_posted(error, ncid, "ZB2020u", exp_u)
    ierr = nf90_close(ncid)
  endif
  deallocate(exp_ke, exp_txx, exp_cd, exp_u)
  call zb_finish(fx, st)

contains

  !> The product of the velocity, the thickness, the area and the acceleration at a zonal face [m5 s-3]
  real function ke_face_u(I, j, k)
    integer, intent(in) :: I !< The i-index of the face
    integer, intent(in) :: j !< The j-index of the face
    integer, intent(in) :: k !< The layer index
    real :: h_face ! The thickness at the face [m]

    h_face = 0.5 * (fx%G%mask2dT(I,j)*st%h(I,j,k) + fx%G%mask2dT(I+1,j)*st%h(I+1,j,k)) * fx%GV%H_to_m
    ke_face_u = ((u_m_s * h_face) * ((fx%G%dyCu(I,j) * fx%G%dxCu(I,j)) * fx%US%L_to_m**2)) * &
                (u1(I,j,k) * fx%US%L_T2_to_m_s2)
  end function ke_face_u

  !> The product of the velocity, the thickness, the area and the acceleration at a meridional face [m5 s-3]
  real function ke_face_v(i, J, k)
    integer, intent(in) :: i !< The i-index of the face
    integer, intent(in) :: J !< The j-index of the face
    integer, intent(in) :: k !< The layer index
    real :: h_face ! The thickness at the face [m]

    h_face = 0.5 * (fx%G%mask2dT(i,J)*st%h(i,J,k) + fx%G%mask2dT(i,J+1)*st%h(i,J+1,k)) * fx%GV%H_to_m
    ke_face_v = ((v_m_s * h_face) * ((fx%G%dxCv(i,J) * fx%G%dyCv(i,J)) * fx%US%L_to_m**2)) * &
                (v1(i,J,k) * fx%US%L_T2_to_m_s2)
  end function ke_face_v
end subroutine test_diagnostics

!> Check that a diagnostic in the output file has the expected value at every point, to within 1e-6 of the largest
!! expected value, as the file holds single precision values, and that no point is missing.
subroutine check_posted(error, ncid, name, expected)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: name !< The name of the diagnostic
  real,             intent(in) :: expected(:,:,:) !< The expected values at the points that are written [a]
  real, allocatable :: vals(:) ! The values in the file, in the order of the file [a]
  real :: err, scale ! The largest difference and the largest expected value [a]
  integer :: n, i, j, k, ni, nj

  ni = size(expected, 1) ; nj = size(expected, 2)
  call read_var(ncid, name, vals, n)
  call check(error, n, size(expected), more="the number of values of "//name//" in the file")
  if (n /= size(expected)) return
  call check(error, count(vals > 0.5*missing), 0, more="no value of "//name//" in the file is missing")
  err = 0.0 ; scale = 0.0
  do k=1,size(expected, 3) ; do j=1,nj ; do i=1,ni
    err = max(err, abs(vals(i + ni*(j-1) + ni*nj*(k-1)) - expected(i,j,k)))
    scale = max(scale, abs(expected(i,j,k)))
  enddo ; enddo ; enddo
  call check_real(error, err, 0.0, thr=1.0e-6*scale, more="the values of "//name//" in the file")
  call check(error, scale > 0.0, .true., more="the expected values of "//name//" are not all zero")
end subroutine check_posted

end module MOM_Zanna_Bolton_tests
