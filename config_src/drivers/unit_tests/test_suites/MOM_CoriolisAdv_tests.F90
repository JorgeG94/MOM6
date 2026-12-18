! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the Coriolis and momentum advection accelerations of MOM_CoriolisAdv.
!!
!! The tests run on the shared grid of the test fixture, which a driver sets to an 8 x 6 x 5 beta-plane Cartesian
!! grid with 100 km cells and 4 halo points.  As in the model, the grid is periodic in x and has walls to the
!! north and south, so fields that a test fills in the halos are wrapped in x, and the meridional transports are
!! zero on the walls when a test needs that.
!!
!! Expected values come from limiting cases and exact properties of the schemes:
!!  - with no flow there is no acceleration;
!!  - with uniform thicknesses and an f-plane, a uniform zonal flow u gives CAv = -f*u and a uniform meridional
!!    flow v gives CAu = f*v with every scheme (with a transport that is the velocity times the thickness);
!!  - with uniform thicknesses and a uniform meridional flow on a beta plane, the centered schemes give the mean
!!    of the Coriolis parameters at the two corners of the u point times v, whereas the first order upwind
!!    advection of potential vorticity gives the value on the upstream side;
!!  - the Sadourny energy scheme, the Arakawa and Hsu scheme, the Arakawa and Lamb scheme and the blend of these
!!    do no net work, so with any thicknesses and transports sum(uh*CAu*dxCu) + sum(vh*CAv*dyCv) = 0 (once the
!!    kinetic energy gradient is removed and the transports through the walls are zero), whereas the enstrophy
!!    conserving form of Sadourny does not;
!!  - the discrete gradient of the kinetic energy of a flow that varies linearly in space is that of
!!    d/dx(u**2/2) = u du/dx, exactly for the Arakawa form and for the third order upwind forms, and as the mean
!!    of the two neighboring velocities for the first order Gudonov forms;
!!  - the vorticity of a shear flow u = -S*y is S, and with u = 0 on land the no-slip condition gives S on the wall
!!    where u vanishes;
!!  - the blend of Arakawa and Lamb, Arakawa and Hsu, and Sadourny energy schemes reduces to Arakawa and Lamb for
!!    uniform thicknesses and to Sadourny's energy scheme where the ratio of the thicknesses is large;
!!  - the energy dissipating form of Sadourny's scheme is the energy conserving form with each transport replaced by
!!    the larger or the smaller of it and a centered estimate, as limited by the scheme, and it does net negative
!!    work where these differ;
!!  - the number of layers that are done at once does not change the answers.
!! Results are compared in MKS units where that matters, so a run with dimensional rescaling tests dimensional
!! consistency.
module MOM_CoriolisAdv_tests

use MOM_CoriolisAdv, only : CoriolisAdv_CS, CoriolisAdv_init, CorAdCalc, CoriolisAdv_end, CoriolisAdv_stencil
use MOM_grid, only : ocean_grid_type
use MOM_open_boundary, only : ocean_OBC_type, OBC_segment_type
use MOM_open_boundary, only : OBC_DIRECTION_E, OBC_DIRECTION_W, OBC_DIRECTION_N, OBC_DIRECTION_S
use MOM_open_boundary, only : OBC_VORTICITY_ZERO, OBC_VORTICITY_FREESLIP, OBC_VORTICITY_COMPUTED
use MOM_open_boundary, only : OBC_VORTICITY_SPECIFIED
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end, shared_grid_copy
use MOM_test_fixture, only : save_shared_grid, restore_shared_grid, set_test_fplane
use MOM_testdrive_utils, only : check, check_real, check_int_array, to_string
use MOM_variables, only : accel_diag_ptrs, porous_barrier_type
use MOM_wave_interface, only : wave_parameters_CS
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_tests, collect_weno_tests, cor_state, init_cor, fill_fields, run_cor
public :: scheme_names, n_scheme

integer, parameter :: n_scheme = 9  !< The number of Coriolis schemes
character(len=24), parameter :: scheme_names(n_scheme) = [ character(len=24) :: 'SADOURNY75_ENERGY', &
    'ARAKAWA_HSU90', 'ROBUST_ENSTRO', 'SADOURNY75_ENSTRO', 'ARAKAWA_LAMB81', 'ARAKAWA_LAMB_BLEND', &
    'WENOVI3RD_PV_ENSTRO', 'WENOVI5TH_PV_ENSTRO', 'WENOVI7TH_PV_ENSTRO' ] !< The names of the Coriolis schemes

real, parameter :: f0_mks = 1.0e-4   !< The Coriolis parameter at the southern wall of the grid [s-1]
real, parameter :: beta_mks = 1.0e-11 !< The northward gradient of the Coriolis parameter [m-1 s-1]
real, parameter :: dx_m = 1.0e5      !< The grid spacing [m]

!> The model state and control structure that a test uses
type :: cor_state
  type(CoriolisAdv_CS) :: CS              !< The control structure of the Coriolis and advection terms
  type(accel_diag_ptrs) :: AD             !< The acceleration diagnostics
  type(ocean_OBC_type), pointer :: OBC => NULL() !< The open boundary structure, which is not associated
  type(porous_barrier_type) :: pbv        !< The porous barrier fractional open areas, which are all 1
  type(wave_parameters_CS), pointer :: Waves => NULL() !< The surface wave structure, or null
  real, allocatable :: h(:,:,:)           !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: u(:,:,:)           !< Zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)           !< Meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: uh(:,:,:)          !< Zonal transport [H L2 T-1 ~> m3 s-1 or kg s-1]
  real, allocatable :: vh(:,:,:)          !< Meridional transport [H L2 T-1 ~> m3 s-1 or kg s-1]
  real, allocatable :: CAu(:,:,:)         !< Zonal acceleration [L T-2 ~> m s-2]
  real, allocatable :: CAv(:,:,:)         !< Meridional acceleration [L T-2 ~> m s-2]
end type cor_state

contains

!> Collect the tests of the WENO schemes for the vorticity, which need a taller grid than the other tests
subroutine collect_weno_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("WENO schemes reconstruct the potential vorticity to their order", test_weno), &
            new_unittest("WENO schemes at v points reduce their order next to land", test_weno_land) ]
end subroutine collect_weno_tests

!> Collect the tests of the Coriolis and advection terms
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("stencil sizes follow the scheme", test_stencil), &
    new_unittest("no flow gives no acceleration", test_rest), &
    new_unittest("uniform flow on an f-plane", test_uniform_fplane), &
    new_unittest("uniform meridional flow on a beta plane", test_beta_plane), &
    new_unittest("zonal gradient of kinetic energy", test_ke_x), &
    new_unittest("meridional gradient of kinetic energy", test_ke_y), &
    new_unittest("Coriolis terms do no work", test_energy), &
    new_unittest("blended scheme limits", test_blend), &
    new_unittest("blended scheme between the limits", test_blend_weights), &
    new_unittest("energy dissipating scheme", test_en_dis), &
    new_unittest("bounded Coriolis terms", test_bound), &
    new_unittest("vorticity of a shear flow and the no-slip condition", test_shear), &
    new_unittest("blocks of layers do not change the answers", test_nkblock), &
    new_unittest("Stokes drift in the vorticity", test_stokes), &
    new_unittest("vorticity on open boundaries", test_obc) ]
end subroutine collect_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> Wrap a tracer point index into the computational domain, as the domain is periodic in x
integer function iw(G, i)
  type(ocean_grid_type), intent(in) :: G !< The grid
  integer,               intent(in) :: i !< An i-index, possibly in the halo

  iw = G%isc + modulo(i - G%isc, G%iec - G%isc + 1)
end function iw

!> Wrap a zonal face index into the computational domain, as the domain is periodic in x
integer function iwf(G, ii)
  type(ocean_grid_type), intent(in) :: G  !< The grid
  integer,               intent(in) :: ii !< An I-index, possibly in the halo

  iwf = (G%isc-1) + modulo(ii - (G%isc-1), G%iec - G%isc + 1)
end function iwf

!> The thickness of the test profiles at a point [H ~> m or kg m-2]
!!
!! The profiles are 1, uniform in x and y but different for each layer; 2, a smooth variation in both directions;
!! and 3, alternating pairs of 0.5 m thin and 100 m thick columns in x.
real function h_prof(fx, kind, i, j, k)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  integer,                 intent(in) :: kind !< The profile
  integer,                 intent(in) :: i    !< The i-index
  integer,                 intent(in) :: j    !< The j-index
  integer,                 intent(in) :: k    !< The layer
  ! Local variables
  real :: hm ! The thickness [m]
  real :: pi ! The ratio of the circumference of a circle to its diameter [nondim]
  integer :: ni ! The number of columns in the domain

  ni = fx%G%iec - fx%G%isc + 1 ; pi = 4.0 * atan(1.0)
  select case (kind)
    case (1) ; hm = 10.0 * (1.0 + 0.5*real(k-1))
    case (2) ; hm = 20.0 + 5.0*real(k) + 8.0*sin(2.0*pi*real(iw(fx%G,i)-fx%G%isc+1)/real(ni)) + 4.0*cos(0.9*real(j))
    case (3)
      hm = 0.5
      if (modulo(iw(fx%G,i) - fx%G%isc, 4) >= 2) hm = 100.0
    case default ; hm = 0.0
  end select
  h_prof = hm * fx%GV%m_to_H
end function h_prof

!> The zonal velocity of the test profiles at a face [L T-1 ~> m s-1]
!!
!! The profiles are 0, zero; 1, uniform and positive; 2, a variation in all directions with a nonzero mean; and
!! 3, uniform and negative.
real function u_prof(fx, kind, ii, j, k)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  integer,                 intent(in) :: kind !< The profile
  integer,                 intent(in) :: ii   !< The I-index
  integer,                 intent(in) :: j    !< The j-index
  integer,                 intent(in) :: k    !< The layer
  ! Local variables
  real :: um ! The velocity [m s-1]
  real :: pi ! The ratio of the circumference of a circle to its diameter [nondim]

  pi = 4.0 * atan(1.0)
  select case (kind)
    case (1) ; um = 0.5
    case (2) ; um = 0.1 + 0.4*sin(2.0*pi*real(iwf(fx%G,ii)-fx%G%isc+1)/real(fx%G%iec-fx%G%isc+1) + &
                                  0.7*real(j) + 0.5*real(k))
    case (3) ; um = -0.5
    case default ; um = 0.0
  end select
  u_prof = um * fx%US%m_s_to_L_T
end function u_prof

!> The meridional velocity of the test profiles at a face [L T-1 ~> m s-1]
!!
!! The profiles are 0, zero; 1, uniform and positive, including on the walls; 2, a variation in all directions
!! that is zero on the walls; and 3, uniform and negative, including on the walls.
real function v_prof(fx, kind, i, jj, k)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  integer,                 intent(in) :: kind !< The profile
  integer,                 intent(in) :: i    !< The i-index
  integer,                 intent(in) :: jj   !< The J-index
  integer,                 intent(in) :: k    !< The layer
  ! Local variables
  real :: vm ! The velocity [m s-1]
  real :: pi ! The ratio of the circumference of a circle to its diameter [nondim]

  pi = 4.0 * atan(1.0)
  select case (kind)
    case (1) ; vm = 0.3
    case (2)
      vm = 0.1 + 0.3*cos(2.0*pi*real(iw(fx%G,i)-fx%G%isc+1)/real(fx%G%iec-fx%G%isc+1) + 0.4*real(jj) + 0.9*real(k))
      if ((jj <= fx%G%jsc-1) .or. (jj >= fx%G%jec)) vm = 0.0
    case (3) ; vm = -0.3
    case default ; vm = 0.0
  end select
  v_prof = vm * fx%US%m_s_to_L_T
end function v_prof

!> Set up the model with the parameters of a test and allocate its state, which is all zero
subroutine init_cor(fx, st, name, lines)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(cor_state), target, intent(out)   :: st    !< The state
  character(len=*),        intent(in)    :: name  !< A name for the test
  character(len=*), optional, intent(in) :: lines(:) !< Lines of MOM_input text for the test
  ! Local variables
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB, nz

  call test_fixture_init(fx, name, lines)
  call CoriolisAdv_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%AD, st%CS)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB ; nz = fx%GV%ke
  allocate(st%h(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%u(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%v(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%uh(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%vh(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%CAu(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%CAv(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%pbv%por_face_areaU(IsdB:IedB,jsd:jed,nz), source=1.0)
  allocate(st%pbv%por_face_areaV(isd:ied,JsdB:JedB,nz), source=1.0)
end subroutine init_cor

!> Set the thicknesses and velocities from the profiles, in all of the halos as well as the computational domain,
!! and the transports as the velocities times the arithmetic mean thicknesses at the faces times the face widths
subroutine fill_fields(fx, st, hk, uk, vk)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(cor_state),         intent(inout) :: st !< The state
  integer,                 intent(in)    :: hk !< The thickness profile
  integer,                 intent(in)    :: uk !< The zonal velocity profile
  integer,                 intent(in)    :: vk !< The meridional velocity profile
  integer :: i, j, k

  do k=1,fx%GV%ke
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      st%h(i,j,k) = h_prof(fx, hk, i, j, k)
    enddo ; enddo
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
      st%u(i,j,k) = u_prof(fx, uk, i, j, k)
    enddo ; enddo
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      st%v(i,j,k) = v_prof(fx, vk, i, j, k)
    enddo ; enddo
  enddo
  call set_transports(fx, st)
end subroutine fill_fields

!> Set the transports from the velocities and thicknesses
subroutine set_transports(fx, st)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(cor_state),         intent(inout) :: st !< The state
  integer :: i, j, k

  do k=1,fx%GV%ke
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied-1
      st%uh(i,j,k) = st%u(i,j,k) * fx%G%dy_Cu(i,j) * (0.5 * (st%h(i,j,k) + st%h(i+1,j,k)))
    enddo ; enddo
    do j=fx%G%jsd,fx%G%jed-1 ; do i=fx%G%isd,fx%G%ied
      st%vh(i,j,k) = st%v(i,j,k) * fx%G%dx_Cv(i,j) * (0.5 * (st%h(i,j,k) + st%h(i,j+1,k)))
    enddo ; enddo
  enddo
end subroutine set_transports

!> Calculate the Coriolis and advection accelerations of the state
subroutine run_cor(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(cor_state),         intent(inout) :: st !< The state

  st%CAu(:,:,:) = 0.0 ; st%CAv(:,:,:) = 0.0
  if (associated(st%Waves)) then
    call CorAdCalc(st%u, st%v, st%h, st%uh, st%vh, st%CAu, st%CAv, st%OBC, st%AD, fx%G, fx%GV, fx%US, st%CS, &
                   st%pbv, st%Waves)
  else
    call CorAdCalc(st%u, st%v, st%h, st%uh, st%vh, st%CAu, st%CAv, st%OBC, st%AD, fx%G, fx%GV, fx%US, st%CS, &
                   st%pbv)
  endif
end subroutine run_cor

!> Allocate the arrays that receive the gradient of kinetic energy terms of the state
subroutine alloc_gradKE(fx, st)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(cor_state),         intent(inout) :: st !< The state

  allocate(st%AD%gradKEu(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(st%AD%gradKEv(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
end subroutine alloc_gradKE

!> The largest difference between the zonal accelerations and the expected values, scaled by the larger of the
!! largest expected value and tiny [nondim]
real function max_rel_u(fx, a, e, nk, j0, j1)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: a(fx%G%IsdB:,fx%G%jsd:,:) !< The accelerations [L T-2 ~> m s-2]
  real,                    intent(in) :: e(fx%G%IsdB:,fx%G%jsd:,:) !< The expected values [L T-2 ~> m s-2]
  integer,                 intent(in) :: nk !< The number of layers to check
  integer,                 intent(in) :: j0 !< The first row to check
  integer,                 intent(in) :: j1 !< The last row to check
  ! Local variables
  real :: scale ! The scale of the expected values [L T-2 ~> m s-2]

  scale = max(maxval(abs(e(fx%G%IscB:fx%G%IecB,j0:j1,1:nk))), tiny(1.0))
  max_rel_u = maxval(abs(a(fx%G%IscB:fx%G%IecB,j0:j1,1:nk) - e(fx%G%IscB:fx%G%IecB,j0:j1,1:nk))) / scale
end function max_rel_u

!> The largest difference between the meridional accelerations and the expected values, scaled by the larger of the
!! largest expected value and tiny [nondim]
real function max_rel_v(fx, a, e, nk, j0, j1)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: a(fx%G%isd:,fx%G%JsdB:,:) !< The accelerations [L T-2 ~> m s-2]
  real,                    intent(in) :: e(fx%G%isd:,fx%G%JsdB:,:) !< The expected values [L T-2 ~> m s-2]
  integer,                 intent(in) :: nk !< The number of layers to check
  integer,                 intent(in) :: j0 !< The first row of faces to check
  integer,                 intent(in) :: j1 !< The last row of faces to check
  ! Local variables
  real :: scale ! The scale of the expected values [L T-2 ~> m s-2]

  scale = max(maxval(abs(e(fx%G%isc:fx%G%iec,j0:j1,1:nk))), tiny(1.0))
  max_rel_v = maxval(abs(a(fx%G%isc:fx%G%iec,j0:j1,1:nk) - e(fx%G%isc:fx%G%iec,j0:j1,1:nk))) / scale
end function max_rel_v

!> The Coriolis parameter at the south-west corner of the cells of row j in a beta plane [s-1]
real function f_beta(fx, jj)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: jj !< The J-index of the corner

  f_beta = f0_mks + beta_mks * (dx_m * real(jj - (fx%G%jsc-1)))
end function f_beta

!> The absolute vorticity at a corner of a flow that has only a meridional velocity, with the free-slip condition
!! that the grid's masks set at the walls [T-1 ~> s-1]
real function abs_vort_v(fx, v, ii, jj, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: v(fx%G%isd:,fx%G%JsdB:,:) !< The meridional velocity [L T-1 ~> m s-1]
  integer,                 intent(in) :: ii !< The I-index of the corner
  integer,                 intent(in) :: jj !< The J-index of the corner
  integer,                 intent(in) :: k  !< The layer

  abs_vort_v = fx%G%CoriolisBu(ii,jj) + fx%G%mask2dBu(ii,jj) * &
      (((v(ii+1,jj,k) * fx%G%dyCv(ii+1,jj)) - (v(ii,jj,k) * fx%G%dyCv(ii,jj))) * fx%G%IareaBu(ii,jj))
end function abs_vort_v

!> The total work done by the accelerations on the transports, as the sum of uh*CAu*dxCu + vh*CAv*dyCv over the
!! computational domain and layers, leaving out the gradient of kinetic energy terms, and the sum of the absolute
!! values of the terms, which sets the scale of round-off.  The meridional faces on the walls are not included.
subroutine work_done(fx, st, W, W_abs)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(cor_state),         intent(in) :: st !< The state, with its gradient of kinetic energy terms allocated
  real,                    intent(out) :: W !< The work [H L4 T-3 ~> m5 s-3 or kg m2 s-3]
  real,                    intent(out) :: W_abs !< The sum of the absolute values of the terms [H L4 T-3]
  ! Local variables
  real :: term ! One term in the sum [H L4 T-3 ~> m5 s-3 or kg m2 s-3]
  integer :: i, j, k

  W = 0.0 ; W_abs = 0.0
  do k=1,fx%GV%ke
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      term = st%uh(i,j,k) * ((st%CAu(i,j,k) - st%AD%gradKEu(i,j,k)) * fx%G%dxCu(i,j))
      W = W + term ; W_abs = W_abs + abs(term)
    enddo ; enddo
    do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
      term = st%vh(i,j,k) * ((st%CAv(i,j,k) - st%AD%gradKEv(i,j,k)) * fx%G%dyCv(i,j))
      W = W + term ; W_abs = W_abs + abs(term)
    enddo ; enddo
  enddo
end subroutine work_done

! ----------------------------------------------------------------------------------------------------------------
!  Tests
! ----------------------------------------------------------------------------------------------------------------

!> The stencil that the schemes need follows from the scheme that is read from the parameters
subroutine test_stencil(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  integer :: n ! A scheme index

  ! The WENO schemes need a wider halo of vorticity points: 4 points for 7th order, 3 for 5th and 2 otherwise.
  do n=1,n_scheme
    call init_cor(fx, st, "cor_stencil_"//to_string(n), &
                  ([character(len=60) :: 'CORIOLIS_SCHEME = '//trim(scheme_names(n))]))
    select case (n)
      case (8) ; call check(error, CoriolisAdv_stencil(st%CS), 3, more="stencil of 5th order WENO")
      case (9) ; call check(error, CoriolisAdv_stencil(st%CS), 4, more="stencil of 7th order WENO")
      case default ; call check(error, CoriolisAdv_stencil(st%CS), 2, more="stencil of "//trim(scheme_names(n)))
    end select
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_stencil

!> With no flow there is no acceleration, with any scheme and with the potential vorticity advected upwind
subroutine test_rest(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  integer :: n ! A scheme index

  do n=1,n_scheme
    call init_cor(fx, st, "cor_rest_"//to_string(n), ([character(len=60) :: &
        'CORIOLIS_SCHEME = '//trim(scheme_names(n)), 'PV_ADV_SCHEME = PV_ADV_UPWIND1']))
    call fill_fields(fx, st, 2, 0, 0)
    call run_cor(fx, st)
    call check_real(error, maxval(abs(st%CAu(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,:))), 0.0, thr=1.0e-30, &
                    more="zonal acceleration of fluid at rest, "//trim(scheme_names(n)))
    call check_real(error, maxval(abs(st%CAv(fx%G%isc:fx%G%iec,fx%G%JscB:fx%G%JecB,:))), 0.0, thr=1.0e-30, &
                    more="meridional acceleration of fluid at rest, "//trim(scheme_names(n)))
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_rest

!> On an f-plane with uniform thicknesses and uniform flow, CAv = -f*u and CAu = f*v for every scheme
subroutine test_uniform_fplane(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the Coriolis parameter is set
  real, allocatable :: eu(:,:,:), ev(:,:,:) ! The expected accelerations [L T-2 ~> m s-2]
  real :: f ! The Coriolis parameter [T-1 ~> s-1]
  real :: tol ! The relative tolerance [nondim]
  integer :: n, m, k, ke
  character(len=20), parameter :: ke_list(3) = [ character(len=20) :: 'KE_ARAKAWA', 'KE_SIMPLE_GUDONOV', &
                                                 'KE_GUDONOV' ] ! The kinetic energy schemes of the variants
  character(len=20), parameter :: pv_list(3) = [ character(len=20) :: 'PV_ADV_CENTERED', 'PV_ADV_UPWIND1', &
                                                 'PV_ADV_CENTERED' ] ! The PV advection schemes of the variants

  do m=1,3 ; do n=1,n_scheme
    ! The pseudo-enstrophy scheme takes the thickness from the transport / velocity, which is within 2e-10 of the
    ! thickness because of the tiny velocity that it adds to the denominator.
    tol = 1.0e-9 ; if (n == 3) tol = 1.0e-8
    call init_cor(fx, st, "cor_uniform_"//to_string(m)//"_"//to_string(n), ([character(len=60) :: &
        'CORIOLIS_SCHEME = '//trim(scheme_names(n)), 'KE_SCHEME = '//trim(ke_list(m)), &
        'PV_ADV_SCHEME = '//trim(pv_list(m))]))
    call save_shared_grid(fx, gcopy)
    call set_test_fplane(fx, 1.0e-4 * fx%US%T_to_s)
    f = 1.0e-4 * fx%US%T_to_s
    ke = fx%GV%ke
    allocate(eu, mold=st%CAu) ; allocate(ev, mold=st%CAv)
    eu(:,:,:) = 0.0 ; ev(:,:,:) = 0.0
    ! A uniform zonal flow, which the walls do not stop, gives CAv = -f u at the faces that are not on the walls
    ! and CAu = 0.  The model has no open face width in the halo rows beyond the walls, so there the transport is
    ! zero, and at the wall faces the Sadourny schemes see only the transport on the ocean side, which is half.
    call fill_fields(fx, st, 1, 1, 0)
    call run_cor(fx, st)
    do k=1,ke ; ev(:,:,k) = -f * st%u(fx%G%isc,fx%G%jsc,k) ; enddo
    call check_real(error, max_rel_v(fx, st%CAv, ev, ke, fx%G%jsc, fx%G%jec-1), 0.0, thr=tol, &
                    more="CAv = -f u for uniform u on an f-plane, "//trim(scheme_names(n))//" variant "//to_string(m))
    call check_real(error, maxval(abs(st%CAu(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,:))), 0.0, &
                    thr=tol*abs(f*maxval(st%u)), &
                    more="CAu = 0 for uniform u on an f-plane, "//trim(scheme_names(n))//" variant "//to_string(m))
    if ((n == 1) .or. (n == 4)) then
      ev(:,:,:) = 0.5 * ev(:,:,:)
      call check_real(error, max_rel_v(fx, st%CAv, ev, ke, fx%G%JscB, fx%G%JscB), 0.0, thr=tol, &
                      more="CAv at the southern wall is half of -f u, "//trim(scheme_names(n))//" variant "// &
                          to_string(m))
      call check_real(error, max_rel_v(fx, st%CAv, ev, ke, fx%G%JecB, fx%G%JecB), 0.0, thr=tol, &
                      more="CAv at the northern wall is half of -f u, "//trim(scheme_names(n))//" variant "// &
                          to_string(m))
    endif
    ! A uniform meridional flow, including through the walls, gives CAu = f v away from the walls, and CAv = 0 away
    ! from the faces whose kinetic energy is changed by the wall
    call fill_fields(fx, st, 1, 0, 1)
    call run_cor(fx, st)
    do k=1,ke ; eu(:,:,k) = f * st%v(fx%G%isc,fx%G%jsc,k) ; enddo
    call check_real(error, max_rel_u(fx, st%CAu, eu, ke, fx%G%jsc+1, fx%G%jec-1), 0.0, thr=tol, &
                    more="CAu = f v for uniform v on an f-plane, "//trim(scheme_names(n))//" variant "//to_string(m))
    call check_real(error, maxval(abs(st%CAv(fx%G%isc:fx%G%iec,fx%G%jsc+1:fx%G%jec-2,:))), 0.0, &
                    thr=tol*abs(f*maxval(st%v)), &
                    more="CAv = 0 for uniform v on an f-plane, "//trim(scheme_names(n))//" variant "//to_string(m))
    if ((n == 1) .or. (n == 4)) then
      eu(:,:,:) = 0.5 * eu(:,:,:)
      call check_real(error, max_rel_u(fx, st%CAu, eu, ke, fx%G%jsc, fx%G%jsc), 0.0, thr=tol, &
                      more="CAu on the row at the southern wall is half of f v, "//trim(scheme_names(n))//&
                      " variant "//to_string(m))
      call check_real(error, max_rel_u(fx, st%CAu, eu, ke, fx%G%jec, fx%G%jec), 0.0, thr=tol, &
                      more="CAu on the row at the northern wall is half of f v, "//trim(scheme_names(n))//&
                      " variant "//to_string(m))
    endif
    deallocate(eu, ev)
    call restore_shared_grid(fx, gcopy)
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo ; enddo
end subroutine test_uniform_fplane

!> On the beta plane of the grid the Coriolis parameter increases northward as set by F_0 and BETA, and the
!! accelerations of a uniform meridional flow come from the Coriolis parameters at the corners of the u point.
!! PV_ADV_SCHEME is only used by ROBUST_ENSTRO, which is run with both the centered and the upwind advection of
!! potential vorticity, as only a beta plane tells the mean of the two corners from either one of them.
subroutine test_beta_plane(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  real, allocatable :: eu(:,:,:) ! The expected zonal acceleration [L T-2 ~> m s-2]
  integer :: n, i, j, k, sign_v, pv ! The scheme, indices, the sign of the flow and the PV advection scheme
  logical :: upwind ! True if the potential vorticity is advected upwind by ROBUST_ENSTRO
  character(len=20), parameter :: pv_names(2) = [ character(len=20) :: 'PV_ADV_UPWIND1', 'PV_ADV_CENTERED' ]
  real :: v_mks ! The meridional velocity [m s-1]
  real :: fmean ! The mean of the Coriolis parameters at the corners [s-1]
  real :: err ! The largest error [nondim]

  call init_cor(fx, st, "cor_beta_grid")
  ! The grid has F_0 at its southern wall and BETA times the distance from it: the values on the fixture's grid
  ! are those of the beta plane F_0 = 1e-4 s-1, BETA = 1e-11 m-1 s-1 that the driver sets, with 100 km cells.
  err = 0.0
  do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%IscB,fx%G%IecB
    err = max(err, abs(fx%G%CoriolisBu(i,j) * fx%US%s_to_T - f_beta(fx, j)) / f_beta(fx, j))
  enddo ; enddo
  call check_real(error, err, 0.0, thr=1.0e-12, more="Coriolis parameter of the beta plane from F_0 and BETA")
  call CoriolisAdv_end(st%CS)
  call test_fixture_end(fx)

  do n=1,n_scheme-3 ; do pv=1,2
    ! The PV advection scheme only changes the answers of ROBUST_ENSTRO, so only that scheme is run with both.
    if ((pv == 2) .and. (n /= 3)) cycle
    upwind = ((n == 3) .and. (pv == 1))
    do sign_v=1,2
      call init_cor(fx, st, "cor_beta_"//to_string(n)//"_"//to_string(pv)//"_"//to_string(sign_v), &
          ([character(len=60) :: 'CORIOLIS_SCHEME = '//trim(scheme_names(n)), 'PV_ADV_SCHEME = '//trim(pv_names(pv))]))
      ! Uniform meridional flow in uniform layers
      call fill_fields(fx, st, 1, 0, 1 + 2*(sign_v-1))
      call run_cor(fx, st)
      allocate(eu, mold=st%CAu)
      eu(:,:,:) = 0.0
      v_mks = st%v(fx%G%isc,fx%G%jsc,1) * fx%US%L_T_to_m_s
      do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
        if (upwind) then
          ! The upwind advection of pseudo-enstrophy takes the Coriolis parameter from the upstream corner: south
          ! (J-1) for a northward flow and north (J) for a southward flow.
          if (v_mks > 0.0) then ; fmean = f_beta(fx, j-1) ; else ; fmean = f_beta(fx, j) ; endif
        else
          fmean = 0.5 * (f_beta(fx, j) + f_beta(fx, j-1))
        endif
        eu(i,j,k) = (fmean * v_mks) * fx%US%m_s_to_L_T * fx%US%T_to_s
      enddo ; enddo ; enddo
      call check_real(error, max_rel_u(fx, st%CAu, eu, fx%GV%ke, fx%G%jsc+1, fx%G%jec-1), 0.0, &
                      thr=merge(1.0e-8, 1.0e-9, n == 3), &
                      more="CAu of uniform v on a beta plane, "//trim(scheme_names(n))//", "//trim(pv_names(pv))// &
                      ", sign "//to_string(sign_v))
      deallocate(eu)
      call CoriolisAdv_end(st%CS)
      call test_fixture_end(fx)
    enddo
  enddo ; enddo
end subroutine test_beta_plane

!> The zonal gradient of kinetic energy of a flow that is linear in x, as set by each of the kinetic energy schemes
subroutine test_ke_x(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  real, allocatable :: eu(:,:,:) ! The expected zonal acceleration [L T-2 ~> m s-2]
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the Coriolis parameter is set
  real :: slope ! The zonal gradient of the zonal velocity [T-1 ~> s-1]
  real :: sgn ! The sign of the zonal velocity [nondim]
  integer :: n, m, i, j, k
  character(len=20) :: ke_names(5) = [ character(len=20) :: 'KE_ARAKAWA', 'KE_SIMPLE_GUDONOV', 'KE_GUDONOV', &
                                       'KE_UP3', 'KE_UP3' ]

  do m=1,2 ; do n=1,5
    call init_cor(fx, st, "cor_kex_"//to_string(m)//"_"//to_string(n), ([character(len=60) :: &
        'KE_SCHEME = '//trim(ke_names(n)), 'KE_USE_LIMITER = '//merge('True ', 'False', n == 4)]))
    call save_shared_grid(fx, gcopy)
    call set_test_fplane(fx, 0.0 * fx%US%T_to_s)
    call alloc_gradKE(fx, st)
    ! u = u0 + slope * x grows from 0.2 m/s at the western edge by 0.1 m/s per cell, and is positive for m=1 and
    ! negative (-u) for m=2.
    sgn = 1.0 ; if (m == 2) sgn = -1.0
    slope = sgn * (0.1 * fx%US%m_s_to_L_T) / fx%G%dxCu(fx%G%isc,fx%G%jsc)
    st%h(:,:,:) = 10.0 * fx%GV%m_to_H
    do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
      st%u(i,j,k) = sgn * (0.2 + 0.1*real(i - fx%G%isc + 1)) * fx%US%m_s_to_L_T
    enddo ; enddo ; enddo
    call run_cor(fx, st)
    allocate(eu, mold=st%CAu)
    eu(:,:,:) = 0.0
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
      select case (n)
        case (1, 4, 5) ! The gradient of u**2/2 is u du/dx
          eu(i,j,k) = -slope * st%u(i,j,k)
        case default ! The Gudonov schemes use the upstream value at each of the two cell faces
          if (m == 1) then
            eu(i,j,k) = -slope * (0.5 * (st%u(i,j,k) + st%u(i-1,j,k)))
          else
            eu(i,j,k) = -slope * (0.5 * (st%u(i,j,k) + st%u(i+1,j,k)))
          endif
      end select
    enddo ; enddo ; enddo
    call check_real(error, max_rel_u(fx, st%CAu, eu, fx%GV%ke, fx%G%jsc, fx%G%jec), 0.0, thr=1.0e-12, &
                    more="-d(KE)/dx for linear u, "//trim(ke_names(n))//" case "//to_string(n)//" sign "//to_string(m))
    call check_real(error, max_rel_u(fx, st%AD%gradKEu, eu, fx%GV%ke, fx%G%jsc, fx%G%jec), 0.0, thr=1.0e-12, &
                    more="gradKEu diagnostic array for linear u, "//trim(ke_names(n))//" case "//to_string(n))
    call check_real(error, maxval(abs(st%CAv(fx%G%isc:fx%G%iec,fx%G%JscB:fx%G%JecB,:))), 0.0, thr=1.0e-30, &
                    more="no meridional acceleration from zonal gradient of u, "//trim(ke_names(n)))
    deallocate(eu)
    call restore_shared_grid(fx, gcopy)
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo ; enddo
end subroutine test_ke_x

!> The meridional gradient of kinetic energy of a flow that is linear in y, as set by each of the kinetic energy
!! schemes.  Next to the walls the third order upwind scheme falls back to the first order upstream value.
subroutine test_ke_y(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  real, allocatable :: ev(:,:,:) ! The expected meridional acceleration [L T-2 ~> m s-2]
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the Coriolis parameter is set
  real :: slope ! The meridional gradient of the meridional velocity [T-1 ~> s-1]
  real :: sgn ! The sign of the meridional velocity [nondim]
  integer :: n, m, i, j, k, j0, j1
  character(len=20) :: ke_names(5) = [ character(len=20) :: 'KE_ARAKAWA', 'KE_SIMPLE_GUDONOV', 'KE_GUDONOV', &
                                       'KE_UP3', 'KE_UP3' ]

  do m=1,2 ; do n=1,5
    call init_cor(fx, st, "cor_key_"//to_string(m)//"_"//to_string(n), ([character(len=60) :: &
        'KE_SCHEME = '//trim(ke_names(n)), 'KE_USE_LIMITER = '//merge('True ', 'False', n == 4)]))
    call save_shared_grid(fx, gcopy)
    call set_test_fplane(fx, 0.0 * fx%US%T_to_s)
    call alloc_gradKE(fx, st)
    sgn = 1.0 ; if (m == 2) sgn = -1.0
    slope = sgn * (0.1 * fx%US%m_s_to_L_T) / fx%G%dyCv(fx%G%isc,fx%G%jsc)
    st%h(:,:,:) = 10.0 * fx%GV%m_to_H
    do k=1,fx%GV%ke ; do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      st%v(i,j,k) = sgn * (0.2 + 0.1*real(j - fx%G%jsc + 1)) * fx%US%m_s_to_L_T
    enddo ; enddo ; enddo
    call run_cor(fx, st)
    allocate(ev, mold=st%CAv)
    ev(:,:,:) = 0.0
    do k=1,fx%GV%ke ; do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
      select case (n)
        case (1, 4, 5) ! The gradient of v**2/2 is v dv/dy
          ev(i,j,k) = -slope * st%v(i,j,k)
        case default
          if (m == 1) then
            ev(i,j,k) = -slope * (0.5 * (st%v(i,j,k) + st%v(i,j-1,k)))
          else
            ev(i,j,k) = -slope * (0.5 * (st%v(i,j,k) + st%v(i,j+1,k)))
          endif
      end select
      ! The third order upwind scheme needs the four faces J-2 ... J+1 around the cell j to be open, which is so
      ! only for the cells jsc+2 ... jec-2.  At the faces next to the other cells the gradient comes from the
      ! kinetic energy of each cell, which is that of the upstream value there.
      if ((n >= 4) .and. ((j < fx%G%jsc+2) .or. (j+1 > fx%G%jec-2))) &
        ev(i,j,k) = -(up3_ke_v(fx, st%v, i, j+1, k) - up3_ke_v(fx, st%v, i, j, k)) * fx%G%IdyCv(i,j)
    enddo ; enddo ; enddo
    ! The interior faces are J = jsc ... jec-1.
    ! The areas of the faces on the walls are zero, which changes the kinetic energy of the cells next to them.
    j0 = fx%G%jsc ; j1 = fx%G%jec - 1
    if ((n == 1) .or. (n == 3)) then ; j0 = fx%G%jsc + 1 ; j1 = fx%G%jec - 2 ; endif
    call check_real(error, max_rel_v(fx, st%CAv, ev, fx%GV%ke, j0, j1), 0.0, thr=1.0e-12, &
                    more="-d(KE)/dy for linear v, "//trim(ke_names(n))//" case "//to_string(n)//" sign "//to_string(m))
    call check_real(error, max_rel_v(fx, st%AD%gradKEv, ev, fx%GV%ke, j0, j1), 0.0, thr=1.0e-12, &
                    more="gradKEv diagnostic array for linear v, "//trim(ke_names(n))//" case "//to_string(n))
    call check_real(error, maxval(abs(st%CAu(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,:))), 0.0, thr=1.0e-30, &
                    more="no zonal acceleration from meridional gradient of v, "//trim(ke_names(n)))
    deallocate(ev)
    call restore_shared_grid(fx, gcopy)
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo ; enddo
end subroutine test_ke_y

!> The kinetic energy of a cell from the meridional velocity with the third order upwind scheme, for a velocity that
!! is linear in y [L2 T-2 ~> m2 s-2].  The reconstruction of a linear profile is the mean of the two faces where the
!! four faces J-2 ... J+1 around the cell are open, that is in the cells jsc+2 ... jec-2, and it is the value at the
!! upstream face of the cell elsewhere.
real function up3_ke_v(fx, v, i, j, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: v(fx%G%isd:,fx%G%JsdB:,:) !< The meridional velocity [L T-1 ~> m s-1]
  integer,                 intent(in) :: i  !< The i-index of the cell
  integer,                 intent(in) :: j  !< The j-index of the cell
  integer,                 intent(in) :: k  !< The layer
  ! Local variables
  real :: vm ! The reconstructed velocity [L T-1 ~> m s-1]

  if ((j >= fx%G%jsc+2) .and. (j <= fx%G%jec-2)) then
    vm = 0.5 * (v(i,j-1,k) + v(i,j,k))
  elseif (v(i,j-1,k) + v(i,j,k) > 0.0) then
    vm = v(i,j-1,k)
  else
    vm = v(i,j,k)
  endif
  up3_ke_v = 0.5 * (vm * vm)
end function up3_ke_v

!> The schemes that conserve energy do no net work for any thicknesses, velocities and transports, and Sadourny's
!! enstrophy conserving scheme does.  The thin and thick columns of the thickness profile 3 make the weights of the
!! blended scheme differ from point to point (Sadourny's energy scheme in the thin columns and Arakawa and Lamb's
!! scheme in the thick ones), which does not change its conservation of energy, as the weights of a cell are used
!! by both components of the acceleration.  The enstrophy conserving schemes are not run with these thicknesses.
subroutine test_energy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  real :: W, W_abs ! The work done and the sum of the absolute values of its terms [H L4 T-3 ~> m5 s-3 or kg m2 s-3]
  integer :: n, hk

  do hk=1,3 ; do n=1,6
    if ((hk == 3) .and. ((n == 3) .or. (n == 4))) cycle
    call init_cor(fx, st, "cor_energy_"//to_string(hk)//"_"//to_string(n), ([character(len=60) :: &
        'CORIOLIS_SCHEME = '//trim(scheme_names(n))]))
    call alloc_gradKE(fx, st)
    call fill_fields(fx, st, hk, 2, 2)
    ! The transports are independent of the velocities, to show that the cancellation is a property of the
    ! discrete operators, and are zero on the walls
    call perturb_transports(fx, st)
    call run_cor(fx, st)
    call work_done(fx, st, W, W_abs)
    if (n == 4) then
      ! Sadourny's enstrophy conserving scheme does not conserve energy, and this checks that the sum is sensitive.
      call check(error, abs(W) > 1.0e-6*W_abs, &
                 more="Sadourny's enstrophy conserving scheme does net work, so the sum is sensitive; it was "// &
                 trim(scheme_names(n)))
    elseif (n /= 3) then
      call check_real(error, W / W_abs, 0.0, thr=1.0e-12, &
                      more="net work of "//trim(scheme_names(n))//" relative to the sum of terms, thicknesses "//&
                      to_string(hk))
    endif
    ! The robust enstrophy scheme (n = 3) is not checked, as it is only meant to conserve enstrophy and it is
    ! not expected to conserve energy.  Only the presence of net work is checked for Sadourny's enstrophy scheme,
    ! not its sign, as it is not designed to dissipate energy.
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo ; enddo
end subroutine test_energy

!> Replace the transports of a state by smooth fields that are independent of the velocities and thicknesses, with
!! no flow through the walls, and wrapped in x
subroutine perturb_transports(fx, st)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(cor_state),         intent(inout) :: st !< The state
  ! Local variables
  real :: pi ! The ratio of the circumference of a circle to its diameter [nondim]
  integer :: i, j, k, ni

  pi = 4.0 * atan(1.0) ; ni = fx%G%iec - fx%G%isc + 1
  do k=1,fx%GV%ke
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
      st%uh(i,j,k) = (1.0e6 * fx%GV%m_to_H * fx%US%m_to_L**2 * fx%US%T_to_s) * &
          (1.0 + 0.6*sin(2.0*pi*real(iwf(fx%G,i)-fx%G%isc+1)/real(ni) + 0.8*real(j) + 0.3*real(k)))
    enddo ; enddo
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      st%vh(i,j,k) = (1.0e6 * fx%GV%m_to_H * fx%US%m_to_L**2 * fx%US%T_to_s) * &
          (-0.3 + 0.7*cos(2.0*pi*real(iw(fx%G,i)-fx%G%isc+1)/real(ni) + 0.5*real(j) + 0.7*real(k)))
      if ((j <= fx%G%jsc-1) .or. (j >= fx%G%jec)) st%vh(i,j,k) = 0.0
    enddo ; enddo
  enddo
end subroutine perturb_transports

!> The blended scheme gives Arakawa and Lamb's scheme for uniform thicknesses, and Sadourny's energy scheme where
!! the ratio of the thicknesses is large
subroutine test_blend(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st, st_ref ! The states of the blended scheme and of a reference scheme
  real, allocatable :: ref_u(:,:,:), ref_v(:,:,:) ! Reference accelerations [L T-2 ~> m s-2]
  real :: err ! The largest difference at the points where a limit applies [L T-2 ~> m s-2]
  real :: err_al ! The largest difference from Arakawa and Lamb's scheme where it applies [L T-2 ~> m s-2]
  real :: scale ! The scale of the accelerations [L T-2 ~> m s-2]
  integer :: i, j, k

  ! Uniform thicknesses: the blend is the scheme of Arakawa and Lamb
  call init_cor(fx, st_ref, "cor_blend_ref_al", [character(len=60) :: 'CORIOLIS_SCHEME = ARAKAWA_LAMB81'])
  call fill_fields(fx, st_ref, 1, 2, 2)
  call perturb_transports(fx, st_ref)
  call run_cor(fx, st_ref)
  allocate(ref_u, source=st_ref%CAu) ; allocate(ref_v, source=st_ref%CAv)
  call CoriolisAdv_end(st_ref%CS)
  call test_fixture_end(fx)
  call init_cor(fx, st, "cor_blend_uniform", [character(len=60) :: 'CORIOLIS_SCHEME = ARAKAWA_LAMB_BLEND'])
  call fill_fields(fx, st, 1, 2, 2)
  call perturb_transports(fx, st)
  call run_cor(fx, st)
  call check_real(error, max_rel_u(fx, st%CAu, ref_u, fx%GV%ke, fx%G%jsc, fx%G%jec), 0.0, thr=1.0e-13, &
                  more="blended zonal acceleration for uniform layers equals that of Arakawa and Lamb")
  call check_real(error, max_rel_v(fx, st%CAv, ref_v, fx%GV%ke, fx%G%jsc, fx%G%jec-1), 0.0, thr=1.0e-13, &
                  more="blended meridional acceleration for uniform layers equals that of Arakawa and Lamb")
  deallocate(ref_u, ref_v)
  call CoriolisAdv_end(st%CS)
  call test_fixture_end(fx)

  ! Columns of 0.5 m and 100 m thickness in alternate pairs.  In a thin cell the inverse thicknesses at its corners
  ! differ by a factor of about 100 (rat_m1 = 99.5, well above 2 rat_lin = 48 for the default parameters), so the
  ! weights of the cell give Sadourny's energy scheme, and in a thick cell by a factor of about 2 (rat_m1 = 0.99,
  ! below F_eff_max - 2 = 2), so they give Arakawa and Lamb's scheme.  The zonal acceleration at a u point uses the
  ! weights of the cells on either side, and the meridional acceleration at a v point those of the cells of its
  ! column, so the blend is Sadourny's energy scheme between two thin cells and in thin columns, and Arakawa and
  ! Lamb's scheme between two thick cells and in thick columns.
  call init_cor(fx, st_ref, "cor_blend_ref_al3", [character(len=60) :: 'CORIOLIS_SCHEME = ARAKAWA_LAMB81'])
  call fill_fields(fx, st_ref, 3, 2, 2)
  call perturb_transports(fx, st_ref)
  call run_cor(fx, st_ref)
  allocate(ref_u, source=st_ref%CAu) ; allocate(ref_v, source=st_ref%CAv)
  call CoriolisAdv_end(st_ref%CS)
  call test_fixture_end(fx)
  call init_cor(fx, st_ref, "cor_blend_ref_sad", [character(len=60) :: 'CORIOLIS_SCHEME = SADOURNY75_ENERGY'])
  call fill_fields(fx, st_ref, 3, 2, 2)
  call perturb_transports(fx, st_ref)
  call run_cor(fx, st_ref)
  call CoriolisAdv_end(st_ref%CS)
  call test_fixture_end(fx)
  call init_cor(fx, st, "cor_blend_thin", [character(len=60) :: 'CORIOLIS_SCHEME = ARAKAWA_LAMB_BLEND'])
  call fill_fields(fx, st, 3, 2, 2)
  call perturb_transports(fx, st)
  call run_cor(fx, st)
  ! The u point I is between cells I and I+1, which are both thin if their position in the pattern of 4 is 0, 1 and
  ! both thick if it is 2, 3.
  err = 0.0 ; err_al = 0.0 ; scale = maxval(abs(st_ref%CAu(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,:)))
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
    if (modulo(iw(fx%G, i) - fx%G%isc, 4) == 0) err = max(err, abs(st%CAu(i,j,k) - st_ref%CAu(i,j,k)))
    if (modulo(iw(fx%G, i) - fx%G%isc, 4) == 2) err_al = max(err_al, abs(st%CAu(i,j,k) - ref_u(i,j,k)))
  enddo ; enddo ; enddo
  call check_real(error, err / scale, 0.0, thr=1.0e-12, &
                  more="blended zonal acceleration between thin columns equals that of Sadourny energy")
  call check_real(error, err_al / scale, 0.0, thr=1.0e-12, &
                  more="blended zonal acceleration between thick columns equals that of Arakawa and Lamb")
  err = 0.0 ; err_al = 0.0 ; scale = maxval(abs(st_ref%CAv(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec-1,:)))
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
    if (modulo(iw(fx%G, i) - fx%G%isc, 4) < 2) then
      err = max(err, abs(st%CAv(i,j,k) - st_ref%CAv(i,j,k)))
    else
      err_al = max(err_al, abs(st%CAv(i,j,k) - ref_v(i,j,k)))
    endif
  enddo ; enddo ; enddo
  call check_real(error, err / scale, 0.0, thr=1.0e-12, &
                  more="blended meridional acceleration in thin columns equals that of Sadourny energy")
  call check_real(error, err_al / scale, 0.0, thr=1.0e-12, &
                  more="blended meridional acceleration in thick columns equals that of Arakawa and Lamb")
  ! The two schemes differ at the u points between thick columns, so the comparisons above are not vacuous
  err = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
    if (modulo(iw(fx%G, i) - fx%G%isc, 4) == 2) err = max(err, abs(st%CAu(i,j,k) - st_ref%CAu(i,j,k)))
  enddo ; enddo ; enddo
  call check(error, err > 1.0e-6*scale, more="blend differs from Sadourny energy between thick columns")
  deallocate(ref_u, ref_v)
  call CoriolisAdv_end(st%CS)
  call test_fixture_end(fx)

  ! A maximum effective factor of 2 or less gives Sadourny's energy scheme everywhere
  call init_cor(fx, st, "cor_blend_feff", [character(len=60) :: 'CORIOLIS_SCHEME = ARAKAWA_LAMB_BLEND', &
                'CORIOLIS_BLEND_F_EFF_MAX = 2.0'])
  call fill_fields(fx, st, 3, 2, 2)
  call perturb_transports(fx, st)
  call run_cor(fx, st)
  call check_real(error, max_rel_u(fx, st%CAu, st_ref%CAu, fx%GV%ke, fx%G%jsc, fx%G%jec), 0.0, thr=1.0e-12, &
                  more="blend with an effective factor of 2 is Sadourny energy, CAu")
  call check_real(error, max_rel_v(fx, st%CAv, st_ref%CAv, fx%GV%ke, fx%G%jsc, fx%G%jec-1), 0.0, thr=1.0e-12, &
                  more="blend with an effective factor of 2 is Sadourny energy, CAv")
  call CoriolisAdv_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_blend

!> Run a scheme with thicknesses that grow by a factor g from each row to the next, with the transports of
!! perturb_transports, and return the accelerations
subroutine run_geometric(fx, st, name, lines, g, CAu, CAv, bnd)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(cor_state), target, intent(out)   :: st   !< The state
  character(len=*),        intent(in)    :: name !< A name for the test
  character(len=*),        intent(in)    :: lines(:) !< Lines of MOM_input text for the test
  real,                    intent(in)    :: g    !< The factor by which the thickness grows with j [nondim]
  real, allocatable,       intent(out)   :: CAu(:,:,:) !< The zonal acceleration [L T-2 ~> m s-2]
  real, allocatable,       intent(out)   :: CAv(:,:,:) !< The meridional acceleration [L T-2 ~> m s-2]
  integer,                 intent(out)   :: bnd(6) !< The first and last indices isc, iec, jsc, jec, IscB and IecB
  integer :: i, j, k

  call init_cor(fx, st, name, lines)
  bnd = [fx%G%isc, fx%G%iec, fx%G%jsc, fx%G%jec, fx%G%IscB, fx%G%IecB]
  call fill_fields(fx, st, 1, 2, 2)
  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%h(i,j,k) = 100.0 * fx%GV%m_to_H * g**(j - fx%G%jsc)
  enddo ; enddo ; enddo
  call perturb_transports(fx, st)
  call run_cor(fx, st)
  allocate(CAu, source=st%CAu) ; allocate(CAv, source=st%CAv)
  call CoriolisAdv_end(st%CS)
  call test_fixture_end(fx)
end subroutine run_geometric

!> With thicknesses that grow by the factor g from each row to the next, the ratio of the largest to the smallest
!! inverse thickness at the corners around a point is g, so that rat_m1 = g - 1 everywhere.  Arakawa and Lamb's
!! weight is 0 when rat_m1 is above 1.5 (F_eff_max - 2) = 3, and the blend is then the mean of Sadourny's energy scheme
!! with weight w and Arakawa and Hsu's scheme with weight 1 - w, with the same w at all the points.  For g = 10 and
!! 1.5 (F_eff_max - 2) < rat_m1 <= rat_lin = 24 it is w = 1 - 3 / rat_m1 = 2/3.  For g = 37, with 24 < rat_m1 < 48, the
!! weight should go linearly from 1 - wt_lin at rat_lin to 1 at 2 rat_lin, which the code does not do (bug #108).
subroutine test_blend_weights(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  real, allocatable :: sad_u(:,:,:), sad_v(:,:,:) ! Accelerations of Sadourny's energy scheme [L T-2 ~> m s-2]
  real, allocatable :: hsu_u(:,:,:), hsu_v(:,:,:) ! Accelerations of Arakawa and Hsu's scheme [L T-2 ~> m s-2]
  real, allocatable :: bl_u(:,:,:), bl_v(:,:,:) ! Accelerations of the blended scheme [L T-2 ~> m s-2]
  real :: g(2) ! The factors of growth of the thickness [nondim]
  real :: w, wnum, wden ! The weight of the energy scheme found from the accelerations, and sums for it [nondim]
  real :: res, scale ! The largest departure from the mean and the scale of the accelerations [L T-2 ~> m s-2]
  integer :: n, i, j, k, j0, j1, bnd(6) ! The loop indices, rows to use and the bounds of the grid

  g = [10.0, 37.0]
  do n=1,2
    call run_geometric(fx, st, "cor_blw_sad", [character(len=60) :: 'CORIOLIS_SCHEME = SADOURNY75_ENERGY'], &
                       g(n), sad_u, sad_v, bnd)
    call run_geometric(fx, st, "cor_blw_hsu", [character(len=60) :: 'CORIOLIS_SCHEME = ARAKAWA_HSU90'], &
                       g(n), hsu_u, hsu_v, bnd)
    call run_geometric(fx, st, "cor_blw_blend", [character(len=60) :: 'CORIOLIS_SCHEME = ARAKAWA_LAMB_BLEND', &
                       'CORIOLIS_BLEND_F_EFF_MAX = 4.0', 'CORIOLIS_BLEND_WT_LIN = 0.125'], g(n), bl_u, bl_v, bnd)
    ! The weight is found by least squares from the zonal accelerations at the rows away from the walls
    j0 = bnd(3) + 1 ; j1 = bnd(4) - 1
    wnum = 0.0 ; wden = 0.0 ; scale = 0.0
    do k=1,size(bl_u, 3) ; do j=j0,j1 ; do i=bnd(5),bnd(6)
      wnum = wnum + (bl_u(i,j,k) - hsu_u(i,j,k)) * (sad_u(i,j,k) - hsu_u(i,j,k))
      wden = wden + (sad_u(i,j,k) - hsu_u(i,j,k))**2
      scale = max(scale, abs(sad_u(i,j,k) - hsu_u(i,j,k)))
    enddo ; enddo ; enddo
    w = wnum / wden
    res = 0.0
    do k=1,size(bl_u, 3) ; do j=j0,j1 ; do i=bnd(5),bnd(6)
      res = max(res, abs((bl_u(i,j,k) - hsu_u(i,j,k)) - w * (sad_u(i,j,k) - hsu_u(i,j,k))))
    enddo ; enddo ; enddo
    call check_real(error, res / scale, 0.0, thr=1.0e-10, &
                    more="blended CAu is a mean of the Sadourny energy and Arakawa and Hsu schemes, g = "// &
                    to_string(nint(g(n))))
    res = 0.0 ; scale = 0.0
    do k=1,size(bl_u, 3) ; do j=bnd(3)+1,bnd(4)-2 ; do i=bnd(1),bnd(2)
      res = max(res, abs((bl_v(i,j,k) - hsu_v(i,j,k)) - w * (sad_v(i,j,k) - hsu_v(i,j,k))))
      scale = max(scale, abs(sad_v(i,j,k) - hsu_v(i,j,k)))
    enddo ; enddo ; enddo
    call check_real(error, res / scale, 0.0, thr=1.0e-10, &
                    more="blended CAv is a mean of the Sadourny energy and Arakawa and Hsu schemes with the same "// &
                    "weight, g = "//to_string(nint(g(n))))
    if (n == 1) then
      call check_real(error, w, 1.0 - 3.0/9.0, thr=1.0e-10, &
                      more="weight of the energy scheme for rat_m1 = 9 is 1 - 3 / rat_m1")
    else
      ! Between rat_lin and 2 rat_lin the weight should go linearly from 1 - wt_lin to 1, as the description of
      ! CORIOLIS_BLEND_WT_LIN says and as continuity with the ranges on either side requires, which is
      ! w = 1 + (wt_lin / rat_lin) (rat_m1 - 2 rat_lin) = 1 - (0.125 / 24) * 12 = 0.9375 for rat_m1 = 36.  The code
      ! has a minus sign in place of the leading plus, which gives 1.0625, a weight above 1 that jumps from
      ! 1 + wt_lin at rat_lin to 1 at 2 rat_lin (MOM6 issue #108), so this check fails until that is fixed.
      call check_real(error, w, 1.0 - (0.125/24.0)*(48.0 - 36.0), thr=1.0e-10, &
                      more="weight of the energy scheme for rat_m1 = 36 is 1 + (wt_lin / rat_lin) "// &
                      "(rat_m1 - 2 rat_lin) (bug #108)")
    endif
    deallocate(sad_u, sad_v, hsu_u, hsu_v, bl_u, bl_v)
  enddo
end subroutine test_blend_weights

!> The energy dissipating form of Sadourny's scheme uses, at each corner, the larger or the smaller of the transport
!! uh and a centered estimate of it, uhc = u*dy*(h(i)+h(i+1))/2, after the limiter changes them, depending on the sign
!! of q times the velocity.  The transports are set to fac times uhc, so the ratio r = |uhc| / |uh| = 1 / fac takes
!! each branch of the limiter in one of the cases, which gives the pairs (estimate, transport):
!!  - fac = 1, r = 1, between 0.5 and 2: the estimate becomes the transport, which gives (uhc, uhc);
!!  - fac = 0.4, r = 2.5, above 2: the estimate becomes 0.5 uhc + (1 - 2*0.5) uh, which gives (0.5 uhc, 0.4 uhc);
!!  - fac = 3, r = 1/3, between 0.25 and 0.5: the estimate becomes 3 uhc - 0.5 uh, which gives (1.5 uhc, 3 uhc);
!!  - fac = 6, r = 1/6, between 0.1 and 0.25: they are not changed, which gives (uhc, 6 uhc);
!!  - fac = 100, r = 0.01, below 0.1: the transport becomes 10 uhc, which gives (uhc, 10 uhc).
!! The potential vorticity is positive everywhere on the beta plane, so CAu uses the smaller of the pair where u is
!! positive and the larger where it is negative, and CAv the larger where v is positive and the smaller where it is
!! negative.  The expected accelerations are those of the energy conserving scheme with the transports replaced by
!! the larger or the smaller of the pair.  The scheme dissipates energy, so the net work is negative unless the pair
!! is a single value: it is -0.12 to -0.85 times the sum of the absolute values of its terms in cases 2 to 5.
subroutine test_en_dis(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st, st_ref ! The states of the dissipating and conserving schemes
  real, allocatable :: uh0(:,:,:), vh0(:,:,:) ! The centered estimates of the transports [H L2 T-1 ~> m3 s-1 or kg s-1]
  real, allocatable :: max_u(:,:,:), max_v(:,:,:) ! Accelerations with the larger transports [L T-2 ~> m s-2]
  real, allocatable :: eu(:,:,:), ev(:,:,:) ! The expected accelerations [L T-2 ~> m s-2]
  real :: fac(5) ! Factors by which the transports are changed to enter each branch [nondim]
  real :: lo(5), hi(5) ! The smaller and larger of the limited pair, as multiples of the centered estimate [nondim]
  real :: W, W_abs ! The work done and the sum of the absolute values of its terms [H L4 T-3]
  integer :: n, i, j, k

  fac = [1.0, 0.4, 3.0, 6.0, 100.0]
  lo = [1.0, 0.4, 1.5, 1.0, 1.0] ; hi = [1.0, 0.5, 3.0, 6.0, 10.0]
  do n=1,5
    ! The energy conserving scheme with the larger and then the smaller of each pair as the transports
    call init_cor(fx, st_ref, "cor_endis_ref_"//to_string(n), &
                  [character(len=60) :: 'CORIOLIS_SCHEME = SADOURNY75_ENERGY'])
    call fill_fields(fx, st_ref, 2, 2, 2)
    allocate(uh0, source=st_ref%uh) ; allocate(vh0, source=st_ref%vh)
    st_ref%uh(:,:,:) = merge(hi(n), lo(n), uh0(:,:,:) > 0.0) * uh0(:,:,:)
    st_ref%vh(:,:,:) = merge(hi(n), lo(n), vh0(:,:,:) > 0.0) * vh0(:,:,:)
    call run_cor(fx, st_ref)
    allocate(max_u, source=st_ref%CAu) ; allocate(max_v, source=st_ref%CAv)
    st_ref%uh(:,:,:) = merge(lo(n), hi(n), uh0(:,:,:) > 0.0) * uh0(:,:,:)
    st_ref%vh(:,:,:) = merge(lo(n), hi(n), vh0(:,:,:) > 0.0) * vh0(:,:,:)
    call run_cor(fx, st_ref)
    allocate(eu, mold=st_ref%CAu) ; allocate(ev, mold=st_ref%CAv)
    eu(:,:,:) = 0.0 ; ev(:,:,:) = 0.0
    do k=1,fx%GV%ke
      do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
        eu(i,j,k) = merge(st_ref%CAu(i,j,k), max_u(i,j,k), st_ref%u(i,j,k) > 0.0)
      enddo ; enddo
      do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
        ev(i,j,k) = merge(max_v(i,j,k), st_ref%CAv(i,j,k), st_ref%v(i,j,k) > 0.0)
      enddo ; enddo
    enddo
    call CoriolisAdv_end(st_ref%CS)
    call test_fixture_end(fx)

    call init_cor(fx, st, "cor_endis_"//to_string(n), [character(len=60) :: 'CORIOLIS_SCHEME = SADOURNY75_ENERGY', &
                  'CORIOLIS_EN_DIS = True'])
    call alloc_gradKE(fx, st)
    call fill_fields(fx, st, 2, 2, 2)
    st%uh(:,:,:) = fac(n) * st%uh(:,:,:) ; st%vh(:,:,:) = fac(n) * st%vh(:,:,:)
    call run_cor(fx, st)
    call check_real(error, max_rel_u(fx, st%CAu, eu, fx%GV%ke, fx%G%jsc, fx%G%jec), 0.0, thr=1.0e-12, &
                    more="CAu of the dissipating scheme from the limited transports, case "//to_string(n))
    call check_real(error, max_rel_v(fx, st%CAv, ev, fx%GV%ke, fx%G%jsc, fx%G%jec-1), 0.0, thr=1.0e-12, &
                    more="CAv of the dissipating scheme from the limited transports, case "//to_string(n))
    call work_done(fx, st, W, W_abs)
    if (n == 1) then
      call check_real(error, W / W_abs, 0.0, thr=1.0e-12, &
                      more="energy dissipating scheme with centered transports does no net work")
    else
      call check(error, W < -0.01 * W_abs, more="energy dissipating scheme does net negative work, case "// &
                 to_string(n))
    endif
    deallocate(uh0, vh0, max_u, max_v, eu, ev)
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_en_dis

!> With BOUND_CORIOLIS the acceleration lies within the range of the four estimates of (f+rv)*v from the neighboring
!! velocities.  Where the transports are much larger than the velocities imply, the unbounded acceleration is outside
!! of that range, so the bound gives the end of the range on its side.  For the meridional acceleration only uniform
!! flow is used, for which the range is the single value -f*u.
subroutine test_bound(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  real, allocatable :: eu(:,:,:), ev(:,:,:) ! The expected accelerations [L T-2 ~> m s-2]
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the Coriolis parameter is set
  real :: f ! The Coriolis parameter [T-1 ~> s-1]
  real :: fv(4) ! The four estimates of (f+rv)*v at a u point [L T-2 ~> m s-2]
  real :: pi ! The ratio of the circumference of a circle to its diameter [nondim]
  integer :: n, i, j, k, ni

  pi = 4.0 * atan(1.0)
  do n=1,3
    call init_cor(fx, st, "cor_bound_"//to_string(n), ([character(len=60) :: 'BOUND_CORIOLIS = True', &
                  'CORIOLIS_SCHEME = '//trim(scheme_names(merge(1, 2, n < 3)))]))
    call save_shared_grid(fx, gcopy)
    call set_test_fplane(fx, 1.0e-4 * fx%US%T_to_s)
    f = 1.0e-4 * fx%US%T_to_s
    call alloc_gradKE(fx, st)
    allocate(eu, mold=st%CAu) ; allocate(ev, mold=st%CAv)
    eu(:,:,:) = 0.0 ; ev(:,:,:) = 0.0
    ! A meridional flow v = 0.3 + 0.1 cos(2 pi x / L) + 0.05 (J - jsc) m s-1 that varies in x, so that the relative
    ! vorticity and the velocities at the two sides differ, and in y, so that the velocities at the two rows differ,
    ! so the four estimates of (f+rv)*v at a u point differ.  The transports are 5 times as large as the velocity
    ! times the thickness would give (-5 times in the second case), so without the bound the acceleration would be
    ! near 5 times the mean of the estimates, and the bound makes it the largest of them (the smallest in the second
    ! case).  The kinetic energy gradient is added after the bound, so it is removed.
    call fill_fields(fx, st, 1, 0, 1)
    ni = fx%G%iec - fx%G%isc + 1
    do k=1,fx%GV%ke ; do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      st%v(i,j,k) = (0.3 + 0.1*cos(2.0*pi*real(iw(fx%G,i)-fx%G%isc+1)/real(ni)) + 0.05*real(j - fx%G%jsc)) * &
                    fx%US%m_s_to_L_T
    enddo ; enddo ; enddo
    call set_transports(fx, st)
    st%uh(:,:,:) = 5.0 * st%uh(:,:,:) ; st%vh(:,:,:) = 5.0 * st%vh(:,:,:)
    if (n == 2) then ; st%uh(:,:,:) = -st%uh(:,:,:) ; st%vh(:,:,:) = -st%vh(:,:,:) ; endif
    call run_cor(fx, st)
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
      fv(1) = abs_vort_v(fx, st%v, i, j, k) * st%v(i+1,j,k)
      fv(2) = abs_vort_v(fx, st%v, i, j, k) * st%v(i,j,k)
      fv(3) = abs_vort_v(fx, st%v, i, j-1, k) * st%v(i+1,j-1,k)
      fv(4) = abs_vort_v(fx, st%v, i, j-1, k) * st%v(i,j-1,k)
      if (n == 2) then ; eu(i,j,k) = minval(fv) ; else ; eu(i,j,k) = maxval(fv) ; endif
      ! The four estimates differ by at least 1% of the largest one
      if (minval([abs(fv(1)-fv(2)), abs(fv(1)-fv(3)), abs(fv(1)-fv(4)), abs(fv(2)-fv(3)), abs(fv(2)-fv(4)), &
                  abs(fv(3)-fv(4))]) < 0.01*maxval(abs(fv))) &
        call check(error, .false., more="the estimates of (f+rv)*v differ at I = "//to_string(i)//", j = "// &
                   to_string(j))
    enddo ; enddo ; enddo
    st%CAu(:,:,:) = st%CAu(:,:,:) - st%AD%gradKEu(:,:,:)
    call check_real(error, max_rel_u(fx, st%CAu, eu, fx%GV%ke, fx%G%jsc, fx%G%jec), 0.0, thr=1.0e-12, &
                    more="zonal acceleration limited to the "//trim(merge('smallest', 'largest ', n == 2))// &
                    " of the estimates of (f+rv) v, case "//to_string(n))
    call fill_fields(fx, st, 1, 1, 0)
    st%uh(:,:,:) = 5.0 * st%uh(:,:,:) ; st%vh(:,:,:) = 5.0 * st%vh(:,:,:)
    if (n == 2) then ; st%uh(:,:,:) = -st%uh(:,:,:) ; st%vh(:,:,:) = -st%vh(:,:,:) ; endif
    call run_cor(fx, st)
    do k=1,fx%GV%ke ; ev(:,:,k) = -f * st%u(fx%G%isc,fx%G%jsc,k) ; enddo
    call check_real(error, max_rel_v(fx, st%CAv, ev, fx%GV%ke, fx%G%jsc, fx%G%jec-1), 0.0, thr=1.0e-12, &
                    more="meridional acceleration limited to -f u, case "//to_string(n))
    deallocate(eu, ev)
    call restore_shared_grid(fx, gcopy)
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_bound

!> A shear flow u = -S*y, with y the distance from the southern wall, has a relative vorticity S at all of the corners
!! that are not on a wall.  The velocity on land is zero, and the free-slip condition gives zero vorticity on the
!! walls.  The no-slip condition doubles the difference across a wall, which is from the velocity half a cell away,
!! so it gives -2 u(jsc) / dy = S on the southern wall, where the profile vanishes, and 2 u(jec) / dy = -(2 nj - 1) S
!! on the northern wall, with nj rows of cells.
subroutine test_shear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  real, allocatable :: ev(:,:,:) ! The expected meridional acceleration [L T-2 ~> m s-2]
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the Coriolis parameter is set
  real :: shear ! The shear, S [T-1 ~> s-1]
  real :: rv_s, rv_n ! The vorticity on the southern and northern walls [T-1 ~> s-1]
  integer :: n, i, j, k

  do n=1,2
    call init_cor(fx, st, "cor_shear_"//to_string(n), &
                  ([character(len=60) :: 'NOSLIP = '//merge('True ', 'False', n == 2), &
                  'CORIOLIS_SCHEME = SADOURNY75_ENERGY']))
    call save_shared_grid(fx, gcopy)
    call set_test_fplane(fx, 0.0 * fx%US%T_to_s)
    call alloc_gradKE(fx, st)
    ! u = -S y, with S = 1e-6 s-1 and y the distance from the southern wall, in the ocean rows and zero on land
    shear = 1.0e-6 * fx%US%T_to_s
    do k=1,fx%GV%ke
      do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
        st%u(i,j,k) = 0.0
        if ((j >= fx%G%jsc) .and. (j <= fx%G%jec)) &
          st%u(i,j,k) = -shear * ((real(j - fx%G%jsc) + 0.5) * fx%G%dyCu(i,j))
      enddo ; enddo
    enddo
    st%h(:,:,:) = 10.0 * fx%GV%m_to_H
    call set_transports(fx, st)
    call run_cor(fx, st)
    allocate(ev, mold=st%CAv)
    ev(:,:,:) = 0.0
    rv_s = 0.0 ; rv_n = 0.0
    if (n == 2) then
      rv_s = shear ; rv_n = -real(2*(fx%G%jec - fx%G%jsc + 1) - 1) * shear
    endif
    ! CAv = -q uh averaged over the two corners, with q = rv/h = S/h, so -S times the mean of the transports divided
    ! by h*dyCv, which is the mean u of the cells on either side except on the walls, where the transport on the
    ! land side is zero and the vorticity is that of the wall.
    do k=1,fx%GV%ke ; do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
      if ((j == fx%G%JscB) .or. (j == fx%G%JecB)) then
        ev(i,j,k) = -merge(rv_s, rv_n, j == fx%G%JscB) * (0.5 * (st%uh(i,j,k) + st%uh(i,j+1,k))) / &
                    (st%h(i,j,k) * fx%G%dyCv(i,j))
      else
        ev(i,j,k) = -shear * (0.5 * (st%u(i,j,k) + st%u(i,j+1,k)))
      endif
    enddo ; enddo ; enddo
    ! The kinetic energy gradient of the flow cancels the interior vortex force, so it is removed to leave the latter
    st%CAv(:,:,:) = st%CAv(:,:,:) - st%AD%gradKEv(:,:,:)
    call check_real(error, max_rel_v(fx, st%CAv, ev, fx%GV%ke, fx%G%JscB, fx%G%JecB), 0.0, thr=1.0e-10, &
                    more="CAv = -(vorticity) u of a shear flow, no-slip is "//merge('true ', 'false', n == 2))
    deallocate(ev)
    call restore_shared_grid(fx, gcopy)
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_shear

!> The number of layers that are done at once does not change the answers, or the gradient of kinetic energy terms,
!! for settings that take different paths through the blocks of layers: Arakawa and Lamb's scheme, the energy
!! dissipating form of Sadourny's scheme (with transports that are not the centered estimates), a WENO scheme and the
!! third order upwind kinetic energy.  Blocks of 2 layers leave a block of 1 layer at the bottom of the 5 layers.
subroutine test_nkblock(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  real, allocatable :: ref_u(:,:,:), ref_v(:,:,:) ! Reference accelerations [L T-2 ~> m s-2]
  real, allocatable :: ref_gu(:,:,:), ref_gv(:,:,:) ! Reference gradient of kinetic energy terms [L T-2 ~> m s-2]
  integer :: n, m
  integer, parameter :: nkb(3) = [1, 2, 0] ! The layer block sizes: 1 layer, 2 layers, all of them
  character(len=40), parameter :: sch(4) = [ character(len=40) :: 'CORIOLIS_SCHEME = ARAKAWA_LAMB81', &
      'CORIOLIS_SCHEME = SADOURNY75_ENERGY', 'CORIOLIS_SCHEME = WENOVI5TH_PV_ENSTRO', &
      'CORIOLIS_SCHEME = SADOURNY75_ENERGY' ] ! The Coriolis schemes of the settings
  character(len=40), parameter :: opt(4) = [ character(len=40) :: 'KE_SCHEME = KE_ARAKAWA', &
      'CORIOLIS_EN_DIS = True', 'KE_SCHEME = KE_ARAKAWA', 'KE_SCHEME = KE_UP3' ] ! The other option of the settings

  do m=1,4
    do n=1,3
      call init_cor(fx, st, "cor_nkblock_"//to_string(m)//"_"//to_string(n), &
                    ([character(len=60) :: 'CORIOLIS_ADV_NKBLOCK = '//to_string(nkb(n)), sch(m), opt(m)]))
      call alloc_gradKE(fx, st)
      call fill_fields(fx, st, 2, 2, 2)
      call perturb_transports(fx, st)
      call run_cor(fx, st)
      if (n == 1) then
        allocate(ref_u, source=st%CAu) ; allocate(ref_v, source=st%CAv)
        allocate(ref_gu, source=st%AD%gradKEu) ; allocate(ref_gv, source=st%AD%gradKEv)
      else
        call check_real(error, maxval(abs(st%CAu - ref_u)), 0.0, thr=0.0, &
                        more="CAu does not depend on the layer block size "//to_string(nkb(n))//", "//trim(sch(m))// &
                        ", "//trim(opt(m)))
        call check_real(error, maxval(abs(st%CAv - ref_v)), 0.0, thr=0.0, &
                        more="CAv does not depend on the layer block size "//to_string(nkb(n))//", "//trim(sch(m))// &
                        ", "//trim(opt(m)))
        call check_real(error, maxval(abs(st%AD%gradKEu - ref_gu)), 0.0, thr=0.0, &
                        more="gradKEu does not depend on the layer block size "//to_string(nkb(n))//", "// &
                        trim(sch(m))//", "//trim(opt(m)))
        call check_real(error, maxval(abs(st%AD%gradKEv - ref_gv)), 0.0, thr=0.0, &
                        more="gradKEv does not depend on the layer block size "//to_string(nkb(n))//", "// &
                        trim(sch(m))//", "//trim(opt(m)))
      endif
      call CoriolisAdv_end(st%CS)
      call test_fixture_end(fx)
    enddo
    deallocate(ref_u, ref_v, ref_gu, ref_gv)
  enddo
end subroutine test_nkblock

!> A Stokes drift that equals the velocity removes the relative vorticity from the vortex force, and a passive
!! Stokes vortex force leaves the answers unchanged
subroutine test_stokes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  real, allocatable :: ref_u(:,:,:), ref_v(:,:,:) ! Reference accelerations [L T-2 ~> m s-2]
  real, allocatable :: eu(:,:,:), ev(:,:,:) ! The expected accelerations [L T-2 ~> m s-2]
  real :: f_u, f_v ! Coriolis parameters at the corners [T-1 ~> s-1]
  integer :: n, i, j, k

  do n=1,2
    call init_cor(fx, st, "cor_stokes_"//to_string(n), [character(len=60) :: 'CORIOLIS_SCHEME = SADOURNY75_ENERGY'])
    call alloc_gradKE(fx, st)
    call fill_fields(fx, st, 1, 2, 2)
    call perturb_transports(fx, st)
    if (n == 1) then
      call run_cor(fx, st)
      allocate(ref_u, source=st%CAu) ; allocate(ref_v, source=st%CAv)
    endif
    allocate(st%Waves)
    st%Waves%Stokes_VF = .true. ; st%Waves%Passive_Stokes_VF = (n == 1)
    allocate(st%Waves%us_x(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
    allocate(st%Waves%us_y(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
    ! The Stokes drift is the velocity of the flow in the second case, and is anything for the passive case.
    if (n == 1) then
      st%Waves%us_x(:,:,:) = 0.3 * st%u(:,:,:) ; st%Waves%us_y(:,:,:) = 0.3 * st%v(:,:,:)
    else
      st%Waves%us_x(:,:,:) = st%u(:,:,:) ; st%Waves%us_y(:,:,:) = st%v(:,:,:)
    endif
    call run_cor(fx, st)
    if (n == 1) then
      call check_real(error, maxval(abs(st%CAu - ref_u)), 0.0, thr=0.0, &
                      more="passive Stokes vortex force leaves CAu unchanged")
      call check_real(error, maxval(abs(st%CAv - ref_v)), 0.0, thr=0.0, &
                      more="passive Stokes vortex force leaves CAv unchanged")
    else
      ! With zero vorticity in the vortex force, q = f/h for the uniform thicknesses and Sadourny's scheme gives
      ! CAu = (f(J) (vh(i+1,J) + vh(i,J)) + f(J-1) (vh(i,J-1) + vh(i+1,J-1))) / (4 h dxCu) - dKE/dx
      allocate(eu, mold=st%CAu) ; allocate(ev, mold=st%CAv)
      eu(:,:,:) = 0.0 ; ev(:,:,:) = 0.0
      do k=1,fx%GV%ke
        do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
          eu(i,j,k) = st%AD%gradKEu(i,j,k) + 0.25 * ((fx%G%CoriolisBu(i,j) * (st%vh(i+1,j,k) + st%vh(i,j,k)) + &
                      fx%G%CoriolisBu(i,j-1) * (st%vh(i,j-1,k) + st%vh(i+1,j-1,k))) / &
                      (st%h(i,j,k) * fx%G%dxCu(i,j)))
        enddo ; enddo
        do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
          f_u = fx%G%CoriolisBu(i,j) ; f_v = fx%G%CoriolisBu(i-1,j)
          ev(i,j,k) = st%AD%gradKEv(i,j,k) - 0.25 * ((f_v * (st%uh(i-1,j,k) + st%uh(i-1,j+1,k)) + &
                      f_u * (st%uh(i,j,k) + st%uh(i,j+1,k))) / (st%h(i,j,k) * fx%G%dyCv(i,j)))
        enddo ; enddo
      enddo
      call check_real(error, max_rel_u(fx, st%CAu, eu, fx%GV%ke, fx%G%jsc, fx%G%jec), 0.0, thr=1.0e-10, &
                      more="Stokes drift equal to the flow leaves only f in CAu")
      call check_real(error, max_rel_v(fx, st%CAv, ev, fx%GV%ke, fx%G%JscB, fx%G%JecB), 0.0, thr=1.0e-10, &
                      more="Stokes drift equal to the flow leaves only f in CAv")
      deallocate(eu, ev)
    endif
    deallocate(st%Waves)
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo
  deallocate(ref_u, ref_v)
end subroutine test_stokes

!> The vorticity at the corners of an open boundary segment follows the configuration of the boundary, which is
!! checked with a uniform flow along the boundary on an f-plane.  The vortex force of the corners on the segment
!! is then -(f + rv)*u (or +(f + rv)*v for the zonal acceleration at a meridional segment), where the vorticity is
!! zero for the zero and free-slip configurations, comes from the difference between the tangential velocity and
!! the velocity inside for the computed configuration, and is minus (or plus for a meridional segment) the gradient
!! that is specified for the specified configuration.
subroutine test_obc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the Coriolis parameter is set
  real :: f ! The Coriolis parameter [T-1 ~> s-1]
  real :: vel ! The uniform velocity along the boundary [L T-1 ~> m s-1]
  real :: dv ! The difference between the tangential velocity and the velocity inside [L T-1 ~> m s-1]
  real :: tg ! The specified gradient of the tangential velocity [T-1 ~> s-1]
  real :: rv ! The expected vorticity on the boundary [T-1 ~> s-1]
  real :: err ! The largest relative error [nondim]
  integer :: dir, config, ed, k, i, j, js_seg, is_seg
  integer, parameter :: dirs(4) = [OBC_DIRECTION_N, OBC_DIRECTION_S, OBC_DIRECTION_E, OBC_DIRECTION_W] !< Directions
  integer, parameter :: configs(4) = [OBC_VORTICITY_ZERO, OBC_VORTICITY_FREESLIP, OBC_VORTICITY_COMPUTED, &
                                      OBC_VORTICITY_SPECIFIED] !< The vorticity configurations
  character(len=12), parameter :: dir_names(4) = [ character(len=12) :: 'north', 'south', 'east', 'west' ]

  do ed=1,2 ; do dir=1,4 ; do config=1,4
    call init_cor(fx, st, "cor_obc_"//to_string(ed)//to_string(dir)//to_string(config), ([character(len=60) :: &
        'CORIOLIS_SCHEME = SADOURNY75_ENERGY', 'CORIOLIS_EN_DIS = '//merge('True ', 'False', ed == 2)]))
    call save_shared_grid(fx, gcopy)
    call set_test_fplane(fx, 1.0e-4 * fx%US%T_to_s)
    call alloc_gradKE(fx, st)
    f = 1.0e-4 * fx%US%T_to_s
    dv = 0.05 * fx%US%m_s_to_L_T ; tg = 2.0e-6 * fx%US%T_to_s
    js_seg = fx%G%jsc + 2 ; is_seg = fx%G%isc + 2
    if (dir <= 2) then
      call fill_fields(fx, st, 1, 1, 0) ; vel = st%u(fx%G%isc,fx%G%jsc,1)
    else
      call fill_fields(fx, st, 1, 0, 1) ; vel = st%v(fx%G%isc,fx%G%jsc,1)
    endif
    call build_obc_segment(fx, st%OBC, dirs(dir), configs(config), vel + dv, tg, js_seg, is_seg)
    call run_cor(fx, st)
    ! The vorticity on the boundary
    rv = 0.0
    if (configs(config) == OBC_VORTICITY_COMPUTED) then
      select case (dirs(dir))
        case (OBC_DIRECTION_N) ; rv = -2.0 * dv / fx%G%dyBu(fx%G%isc,js_seg)
        case (OBC_DIRECTION_S) ; rv = 2.0 * dv / fx%G%dyBu(fx%G%isc,js_seg)
        case (OBC_DIRECTION_E) ; rv = 2.0 * dv / fx%G%dxBu(is_seg,fx%G%jsc)
        case (OBC_DIRECTION_W) ; rv = -2.0 * dv / fx%G%dxBu(is_seg,fx%G%jsc)
      end select
    elseif (configs(config) == OBC_VORTICITY_SPECIFIED) then
      if (dir <= 2) then ; rv = -tg ; else ; rv = tg ; endif
    endif
    err = 0.0
    do k=1,fx%GV%ke
      if (dir <= 2) then
        ! CAv - gradKEv at the faces in the interior, with the vortex force of the corners on the boundary
        do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
          if (j == js_seg) then
            err = max(err, abs((st%CAv(i,j,k) - st%AD%gradKEv(i,j,k)) + (f + rv) * vel))
          else
            err = max(err, abs((st%CAv(i,j,k) - st%AD%gradKEv(i,j,k)) + f * vel))
          endif
        enddo ; enddo
      else
        do j=fx%G%jsc+1,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
          if (i == is_seg) then
            err = max(err, abs((st%CAu(i,j,k) - st%AD%gradKEu(i,j,k)) - (f + rv) * vel))
          else
            err = max(err, abs((st%CAu(i,j,k) - st%AD%gradKEu(i,j,k)) - f * vel))
          endif
        enddo ; enddo
      endif
    enddo
    call check_real(error, err / abs(f * vel), 0.0, thr=1.0e-9, &
                    more="vortex force at the "//trim(dir_names(dir))//" boundary, vorticity configuration "// &
                    to_string(config)//", energy dissipating = "//to_string(ed-1))
    deallocate(st%OBC%segment(1)%tangential_vel, st%OBC%segment(1)%tangential_grad)
    deallocate(st%OBC%segment) ; deallocate(st%OBC) ; nullify(st%OBC)
    call restore_shared_grid(fx, gcopy)
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo ; enddo ; enddo
end subroutine test_obc

!> Set up a single open boundary segment with the components that the Coriolis terms use, on a row of faces at
!! J = js_seg (for a northern or southern boundary) or I = is_seg (for an eastern or western boundary) across the
!! whole domain.  The tangential velocity is vel_t (for the computed configuration) and the gradient of the
!! tangential velocity is tg (for the specified configuration).
subroutine build_obc_segment(fx, OBC, dir, config, vel_t, tg, js_seg, is_seg)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  type(ocean_OBC_type),    pointer    :: OBC !< The open boundary structure, which is allocated here
  integer,                 intent(in) :: dir !< The direction of the segment, as OBC_DIRECTION_[NSEW]
  integer,                 intent(in) :: config !< The vorticity configuration
  real,                    intent(in) :: vel_t !< The velocity tangential to the segment [L T-1 ~> m s-1]
  real,                    intent(in) :: tg  !< The specified gradient of the tangential velocity [T-1 ~> s-1]
  integer,                 intent(in) :: js_seg !< The J index of a northern or southern segment
  integer,                 intent(in) :: is_seg !< The I index of an eastern or western segment

  allocate(OBC)
  OBC%number_of_segments = 1 ; OBC%vorticity_config = config
  allocate(OBC%segment(1))
  associate (seg => OBC%segment(1))
    seg%on_pe = .true. ; seg%direction = dir
    seg%is_N_or_S = ((dir == OBC_DIRECTION_N) .or. (dir == OBC_DIRECTION_S))
    seg%is_E_or_W = .not.seg%is_N_or_S
    seg%HI%isd = fx%G%isd ; seg%HI%ied = fx%G%ied ; seg%HI%jsd = fx%G%jsd ; seg%HI%jed = fx%G%jed
    seg%HI%IsdB = fx%G%IsdB ; seg%HI%IedB = fx%G%IedB ; seg%HI%JsdB = fx%G%JsdB ; seg%HI%JedB = fx%G%JedB
    if (seg%is_N_or_S) then ; seg%HI%JsdB = js_seg ; seg%HI%JedB = js_seg ; endif
    if (seg%is_E_or_W) then ; seg%HI%IsdB = is_seg ; seg%HI%IedB = is_seg ; endif
    allocate(seg%tangential_vel(fx%G%IsdB:fx%G%IedB,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
    allocate(seg%tangential_grad(fx%G%IsdB:fx%G%IedB,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=tg)
    seg%tangential_vel(:,:,:) = vel_t
  end associate
end subroutine build_obc_segment

!> The WENO reconstructions of the potential vorticity at the u points, with uniform thicknesses and velocities (so
!! that there is no relative vorticity) and a Coriolis parameter f0 P(s) that is a function of the distance s of the
!! corner from the southern wall in grid cells.  The reconstructions take the values at the corners as the means of
!! a function over the intervals around them, and each of their candidate stencils is exact in that sense for the
!! polynomials of degree 1 (3rd order), 2 (5th order) or 3 (7th order): for a polynomial P of degree 3 or less they
!! give the value at the u point of Q = P - P''/24, whose means over the intervals are the values of P.  So with the
!! weights set by the smoothness of the potential vorticity, whatever the weights are:
!!  - for a quadratic P (case 1) the 5th and 7th order schemes are exact and the 3rd order scheme is not;
!!  - for a cubic P (case 2) the 7th order scheme is exact and the 3rd and 5th order schemes are not.
!! The stencils are open at the rows r = 3 to nj-2 (3rd order), 4 to nj-3 (5th order) and 5 to nj-4 (7th order),
!! where these are checked, and the schemes use the upstream value at the other rows.  With WENO_VELOCITY_SMOOTH
!! (case 3, with the cubic P) the smoothness comes from the velocities, which are uniform.  The smoothness indicators
!! of the 3rd and 5th order schemes are then zero, which gives their linear weights, so each scheme gives the linear
!! upwind formula of the order that it uses at a row (for orders 5 and 7, the exact value for the cubic P).  Those
!! of the 7th order scheme are round-off, as their coefficients only sum to zero in exact arithmetic, but any
!! weights give the exact value for the cubic P.  The meridional acceleration only depends on the potential
!! vorticity in x, which is uniform, so it is f(J) times the mean zonal transport (less the kinetic energy gradient).
subroutine test_weno(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the Coriolis parameter is set
  real, allocatable :: qc(:) ! The Coriolis parameter at the corners of a column [T-1 ~> s-1]
  real :: err_top ! The largest error at the rows where a scheme uses its highest order [L T-2 ~> m s-2]
  real :: err_low ! The largest error at the other rows [L T-2 ~> m s-2]
  real :: err_v ! The largest error in the meridional acceleration [L T-2 ~> m s-2]
  real :: scale ! The scale of the accelerations [L T-2 ~> m s-2]
  real :: v_u ! The meridional transport divided by the thickness and averaged to the u point [L T-1 ~> m s-1]
  real :: s_m ! The distance of the u point from the southern wall [nondim]
  real :: f_sc ! The Coriolis parameter scale in the units of the model [T-1 ~> s-1]
  real :: exp_u, exp_v ! The expected accelerations [L T-2 ~> m s-2]
  real :: acc ! The acceleration less the kinetic energy gradient [L T-2 ~> m s-2]
  logical :: exact ! True if the scheme is exact for the profile at its highest order
  integer :: n, pr, i, j, k, r, nj, mo, o ! The scheme, case, indices, row, rows, highest order and order used

  do pr=1,3 ; do n=7,9
    call init_cor(fx, st, "cor_weno_"//to_string(pr)//"_"//to_string(n), ([character(len=60) :: &
        'CORIOLIS_SCHEME = '//trim(scheme_names(n)), 'WENO_VELOCITY_SMOOTH = '//merge('True ', 'False', pr == 3)]))
    call save_shared_grid(fx, gcopy)
    nj = fx%G%jec - fx%G%jsc + 1 ; mo = 2*(n-7) + 3
    f_sc = f0_mks * fx%US%T_to_s
    allocate(qc(fx%G%JsdB:fx%G%JedB))
    do j=fx%G%JsdB,fx%G%JedB
      qc(j) = f_sc * weno_prof(min(pr, 2), real(j - (fx%G%jsc-1)), 0)
      do i=fx%G%IsdB,fx%G%IedB ; fx%G%CoriolisBu(i,j) = qc(j) ; enddo
    enddo
    call alloc_gradKE(fx, st)
    ! Uniform velocities, so that there is no relative vorticity, but transports that vary, so that the
    ! velocity of the flux that decides the upwinding varies in sign
    call fill_fields(fx, st, 1, 1, 1)
    call perturb_transports(fx, st)
    call run_cor(fx, st)
    err_top = 0.0 ; err_low = 0.0 ; err_v = 0.0 ; scale = 0.0
    do k=1,fx%GV%ke
      do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
        r = j - fx%G%jsc + 1
        ! The order that the scheme uses at this row
        o = 1
        if ((r >= 3) .and. (r <= nj-2)) o = 3
        if ((r >= 4) .and. (r <= nj-3) .and. (mo >= 5)) o = 5
        if ((r >= 5) .and. (r <= nj-4) .and. (mo >= 7)) o = 7
        v_u = 0.25 * ((st%vh(i+1,j,k) + st%vh(i,j,k)) + (st%vh(i,j-1,k) + st%vh(i+1,j-1,k))) / &
              (st%h(i,j,k) * fx%G%dxCu(i,j))
        ! The kinetic energy gradient is removed from the acceleration.
        acc = st%CAu(i,j,k) - st%AD%gradKEu(i,j,k)
        scale = max(scale, abs(qc(j) * v_u))
        if ((pr == 3) .or. (o == 1)) then
          exp_u = weno_linear(fx, qc, j, o, v_u > 0.0) * v_u
          err_low = max(err_low, abs(acc - exp_u))
        elseif (o == mo) then
          s_m = real(r) - 0.5
          exp_u = f_sc * (weno_prof(pr, s_m, 0) - weno_prof(pr, s_m, 2) / 24.0) * v_u
          err_top = max(err_top, abs(acc - exp_u))
        endif
      enddo ; enddo
      do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
        exp_v = -fx%G%CoriolisBu(i,j) * (0.25 * ((st%uh(i-1,j,k) + st%uh(i-1,j+1,k)) + &
                (st%uh(i,j,k) + st%uh(i,j+1,k))) / (st%h(i,j,k) * fx%G%dyCv(i,j)))
        err_v = max(err_v, abs((st%CAv(i,j,k) - st%AD%gradKEv(i,j,k)) - exp_v))
      enddo ; enddo
    enddo
    if (pr == 3) then
      call check_real(error, err_low / scale, 0.0, thr=1.0e-12, &
                      more="linear WENO formula of the order used at each row with smoothness from the "// &
                      "velocities, "//trim(scheme_names(n)))
    else
      call check_real(error, err_low / scale, 0.0, thr=1.0e-12, &
                      more="upstream potential vorticity next to the walls, "//trim(scheme_names(n))// &
                      ", case "//to_string(pr))
      ! The candidate stencils are exact for polynomials of degree (mo - 1) / 2, and the profile has degree pr + 1.
      exact = (pr + 1 <= (mo - 1) / 2)
      if (exact) then
        call check_real(error, err_top / scale, 0.0, thr=1.0e-12, &
                        more="WENO scheme is exact for the polynomial, "//trim(scheme_names(n))//", case "// &
                        to_string(pr))
      else
        call check(error, err_top > 1.0e-9*scale, more="WENO scheme is not exact for the polynomial, "// &
                   trim(scheme_names(n))//", case "//to_string(pr))
      endif
    endif
    call check_real(error, err_v / scale, 0.0, thr=1.0e-9, &
                    more="meridional acceleration of WENO scheme "//trim(scheme_names(n))//", case "// &
                        to_string(pr))
    deallocate(qc)
    call restore_shared_grid(fx, gcopy)
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo ; enddo
end subroutine test_weno

!> The profiles of the Coriolis parameter of test_weno, or their second derivatives, as a function of the distance
!! s from the southern wall in grid cells [nondim]: 1, a quadratic; and 2, a cubic.
real function weno_prof(pr, s, nd)
  integer, intent(in) :: pr !< The profile
  real,    intent(in) :: s  !< The distance from the southern wall in grid cells [nondim]
  integer, intent(in) :: nd !< The order of the derivative, 0 or 2

  select case (pr)
    case (1)
      weno_prof = 0.02
      if (nd == 0) weno_prof = 1.0 + s * (0.05 + 0.01 * s)
    case default
      weno_prof = 0.02 + 0.03 * s
      if (nd == 0) weno_prof = 1.0 + s * (0.05 + s * (0.01 + 0.005 * s))
  end select
end function weno_prof

!> The reconstruction with the linear weights of the WENO schemes of the order o (1 for the upstream value), at the
!! u point between the corners J-1 and J, of values at the corners of a column [A ~> a].  With the flow toward
!! increasing J, the formulas use the values at J-4 ... J+2 with the coefficients (1/420) [-3, 25, -101, 319, 214,
!! -38, 4] (7th order), (1/60) [0, 2, -13, 47, 27, -3, 0] (5th order) and (1/6) [0, 0, -1, 5, 2, 0, 0] (3rd order),
!! and with the flow toward decreasing J the mirror images of these.
real function weno_linear(fx, qc, jj, o, up)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,    intent(in) :: qc(fx%G%JsdB:) !< The values at the corners of a column [A ~> a]
  integer, intent(in) :: jj !< The J-index of the corner north of the u point
  integer, intent(in) :: o  !< The order of the reconstruction, 1, 3, 5 or 7
  logical, intent(in) :: up !< True if the flow is toward increasing J
  ! Local variables
  real :: c(7) ! The coefficients of the values at J-4 ... J+2 [nondim]
  integer :: m

  select case (o)
    case (7) ; c(:) = [-3.0, 25.0, -101.0, 319.0, 214.0, -38.0, 4.0] / 420.0
    case (5) ; c(:) = [0.0, 2.0, -13.0, 47.0, 27.0, -3.0, 0.0] / 60.0
    case (3) ; c(:) = [0.0, 0.0, -1.0, 5.0, 2.0, 0.0, 0.0] / 6.0
    case default ; c(:) = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0]
  end select
  ! Only the values that are used are read, as the stencils near the walls reach into the halos.
  weno_linear = 0.0
  do m=1,7
    if (c(m) == 0.0) cycle
    if (up) then
      weno_linear = weno_linear + c(m) * qc(jj-5+m)
    else
      weno_linear = weno_linear + c(m) * qc(jj+4-m)
    endif
  enddo
end function weno_linear

!> The WENO schemes reconstruct a potential vorticity that is linear in x exactly, as the mean of the values at the two
!! corners of a v point, if the stencil of 5 v points (3 for the third order scheme) that is centered on the point is
!! open, and use the upwind value at one of the corners if it is not.  A column of v points that is land is made at
!! i = isc + 3 (and so every 8 points, as the domain is periodic), so that the points 0 to 2 columns from the land
!! have the upwind values, those 3 columns away have a stencil of 3 and those 4 columns away one of 5 for the higher
!! order schemes.  The Coriolis parameter increases by 2% of its value at isc per point in x, and the flow is
!! uniform, so that there is no relative vorticity and the potential vorticity is linear in x with uniform thicknesses.
subroutine test_weno_land(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the changes of the masks and f
  real :: err_v, scale ! The largest error in the meridional acceleration and its scale [L T-2 ~> m s-2]
  real :: u_v, q_v ! The zonal transport per unit width and potential vorticity at the v point
                   ! [L T-1 ~> m s-1] and [T-1 H-1 ~> s-1 m-1]
  real :: f_w, f_e, exp_v ! The Coriolis parameters at the corners of a v point [T-1 ~> s-1] and the expected CAv
  integer :: n, i, j, k, c, d, nseen(0:4) ! The scheme, indices, the land column and the distance to it

  do n=7,9
    call init_cor(fx, st, "cor_weno_land_"//to_string(n), ([character(len=60) :: &
        'CORIOLIS_SCHEME = '//trim(scheme_names(n))]))
    call save_shared_grid(fx, gcopy)
    c = fx%G%isc + 3
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%IsdB,fx%G%IedB
      fx%G%CoriolisBu(i,j) = 1.0e-4 * fx%US%T_to_s * (1.0 + 0.02*real(i - fx%G%isc))
    enddo ; enddo
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      if (iw(fx%G, i) == c) fx%G%mask2dCv(i,j) = 0.0
    enddo ; enddo
    call alloc_gradKE(fx, st)
    call fill_fields(fx, st, 1, 1, 1)
    call perturb_transports(fx, st)
    call run_cor(fx, st)
    err_v = 0.0 ; scale = 0.0 ; nseen(:) = 0
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
      u_v = 0.25 * ((st%uh(i-1,j,k) + st%uh(i-1,j+1,k)) + (st%uh(i,j,k) + st%uh(i,j+1,k))) / fx%G%dyCv(i,j)
      f_w = fx%G%CoriolisBu(i-1,j) ; f_e = fx%G%CoriolisBu(i,j)
      d = min(modulo(i - c, 8), modulo(c - i, 8))
      if (d <= 2) then
        q_v = merge(f_w, f_e, u_v > 0.0) / st%h(i,j,k)
      else
        q_v = 0.5 * (f_w + f_e) / st%h(i,j,k)
      endif
      nseen(d) = nseen(d) + 1
      exp_v = -(q_v * u_v)
      err_v = max(err_v, abs((st%CAv(i,j,k) - st%AD%gradKEv(i,j,k)) - exp_v))
      scale = max(scale, abs(exp_v))
    enddo ; enddo ; enddo
    call check_real(error, err_v / scale, 0.0, thr=1.0e-9, &
                    more="meridional acceleration next to land of WENO scheme "//trim(scheme_names(n)))
    call check(error, all(nseen(0:4) > 0), more="all distances from the land column are checked")
    call restore_shared_grid(fx, gcopy)
    call CoriolisAdv_end(st%CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_weno_land

end module MOM_CoriolisAdv_tests
