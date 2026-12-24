! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the mesoscale streamfunction from an artificial neural network, MOM_meso_sfn_ANN.
!!
!! The network is read from a netCDF file, which the tests write.  The network is linear, with no hidden layer, and
!! its two outputs are the first two inputs, which are the density gradients drdx and drdy of the center of the
!! window of the network divided by the magnitude of the gradients over the window, so that the density fluxes of the
!! module are, with a window of n x n points and a coefficient c, at a cell of area A,
!!   Fx = -c * A * drdx * V,  Fy = -c * A * drdy * V,
!! where V is the magnitude of the velocity gradient tensor over the window, sqrt(n*n*(sh_xx**2 + sh_xy**2 + vort**2))
!! for fields that are uniform.  The streamfunction at u points is then dy * Fx / |grad rho|, limited to
!! MESO_UPSILON_CLAMP times dy, and the equivalent holds at v points.
!!
!! The tests use a model with layers of the fixed densities of the shared grid and a tilted interface, in which the
!! density gradients are drdx = drho * dedx / dz and drdz = -drho / dz, for which the expected streamfunction is found
!! by hand, and a model with an equation of state and uniform gradients of salinity and temperature, for which it is
!! also found by hand.  States that vary in both directions, with interfaces that are not planes and velocities with
!! shears and strains of different sizes in x and y, are compared with a reference calculation in MKS units in this
!! file (reference_sfn), which follows the documented steps of the module with plain loops: the layered density
!! gradients at the faces, their averages to the centers, the velocity gradients at the centers and corners, the
!! density fluxes from the network over the window, their averages to the faces and the streamfunction, with each
!! limit and mask.  The inputs are in MKS units and the results are compared in MKS units, so that running the suite
!! with dimensional rescaling tests dimensional consistency.  The states that vary in x are periodic with the 8
!! points of the reentrant domain of the drivers, so that the halo values are those of the domain.
!!
!! In layered mode the distance from the surface and bottom is checked twice, when the density gradients are found
!! and when the streamfunction is found.  The second check is redundant while MESO_SFN_MAG_GRAD_FLOOR is positive,
!! as the gradients are already zero where it applies, so a change to it cannot be detected; the first check is
!! tested through the fluxes it changes at neighboring faces.  The rotational symmetry of the newer answer date is not
!! tested, which would need a rotated grid.
module MOM_meso_sfn_ANN_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : check_var, post_secs, missing
use MOM_EOS, only : EOS_type, EOS_init
use MOM_meso_sfn_ANN, only : MESO_SFN_ANN_CS, meso_sfn_ANN_init, meso_sfn_ANN_compute, meso_sfn_ANN_end
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, remove_file, nc_check, to_string
use MOM_time_manager, only : set_time
use MOM_variables, only : thermo_var_ptrs
use netcdf, only : nf90_create, nf90_def_dim, nf90_def_var, nf90_enddef, nf90_put_var, nf90_close
use netcdf, only : nf90_open, NF90_CLOBBER, NF90_DOUBLE, NF90_INT, nf90_nowrite, nf90_noerr
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests

character(len=*), parameter :: ann_file = "MOM_meso_sfn_ANN_tests.nc" !< The file of the network
real, parameter :: dz_m = 100.0     !< The thickness of the layers in the flat state [m]
real, parameter :: tilt_m = 5.0     !< The change in the height of the third interface between cells [m]
real, parameter :: shear = 1.0e-7   !< The shear du/dy of the velocity [s-1]
real, parameter :: dt_s = 600.0     !< The time step of the tests [s]
real, parameter :: tol = 1.0e-13    !< The relative tolerance of the streamfunction found by hand, which is about
                                    !! a thousand times the observed error [nondim]
real, parameter :: ref_tol = 1.0e-12 !< The tolerance relative to the largest value of a field of the comparison with
                                    !! the reference calculation [nondim]
!> A pattern that is periodic in x with the 8 points of the domain of the drivers [nondim]
real, parameter :: px(0:7) = [0.0, 0.6, 1.0, 0.8, 0.1, -0.5, -0.9, -0.7]
!> A second pattern that is periodic in x with the 8 points of the domain of the drivers [nondim]
real, parameter :: qx(0:7) = [1.0, 0.7, 0.0, -0.6, -1.0, -0.8, 0.1, 0.6]

!> The state of a test
type :: sfn_state
  type(MESO_SFN_ANN_CS) :: CS  !< The control structure of the module
  type(thermo_var_ptrs) :: tv  !< The thermodynamic state
  type(EOS_type), pointer :: EOS => NULL() !< The equation of state
  real, allocatable :: h(:,:,:)  !< The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: e(:,:,:)  !< The interface heights [Z ~> m]
  real, allocatable :: u(:,:,:)  !< The zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)  !< The meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: sfn_u(:,:,:) !< The streamfunction at u points [Z L2 T-1 ~> m3 s-1]
  real, allocatable :: sfn_v(:,:,:) !< The streamfunction at v points [Z L2 T-1 ~> m3 s-1]
  real, allocatable :: T(:,:,:)  !< The temperature [C ~> degC]
  real, allocatable :: S(:,:,:)  !< The salinity [S ~> ppt]
end type sfn_state

!> The fields of the module found by the reference calculation, in MKS units
type :: sfn_reference
  real, allocatable :: drdx_u(:,:,:) !< The zonal density gradient at u points [kg m-4]
  real, allocatable :: drdz_u(:,:,:) !< The vertical density gradient at u points [kg m-4]
  real, allocatable :: drdy_v(:,:,:) !< The meridional density gradient at v points [kg m-4]
  real, allocatable :: drdz_v(:,:,:) !< The vertical density gradient at v points [kg m-4]
  real, allocatable :: drdx_c(:,:,:) !< The zonal density gradient at the centers [kg m-4]
  real, allocatable :: drdy_c(:,:,:) !< The meridional density gradient at the centers [kg m-4]
  real, allocatable :: Fx_c(:,:,:)   !< The zonal density flux at the centers [kg m-2 s-1]
  real, allocatable :: Fy_c(:,:,:)   !< The meridional density flux at the centers [kg m-2 s-1]
  real, allocatable :: Fx_u(:,:,:)   !< The zonal density flux at u points [kg m-2 s-1]
  real, allocatable :: Fy_v(:,:,:)   !< The meridional density flux at v points [kg m-2 s-1]
  real, allocatable :: sfn_u(:,:,:)  !< The streamfunction at u points [m3 s-1]
  real, allocatable :: sfn_v(:,:,:)  !< The streamfunction at v points [m3 s-1]
end type sfn_reference

contains

!> Collect the tests of the streamfunction
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("streamfunction of a tilted interface", test_tilt), &
    new_unittest("flat interfaces have no streamfunction", test_flat), &
    new_unittest("window of three points", test_window3), &
    new_unittest("coefficient and clamp", test_clamp), &
    new_unittest("clamp of the density flux", test_flux_clamp), &
    new_unittest("limits of boundary distance and gradient", test_floors), &
    new_unittest("varying state matches the reference, by window and answer date", test_reference), &
    new_unittest("distance from the bottom only", test_bottom_distance), &
    new_unittest("equation of state", test_eos) ]
end subroutine collect_tests

!> Collect the test of the diagnostics of the streamfunction
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("streamfunction diagnostics", test_diags) ]
end subroutine collect_diag_tests

!> Write the file of a network with no hidden layer that returns the first two of the 5*n*n inputs, the density
!! gradients in the center of the n x n window.
subroutine write_ann(n)
  integer, intent(in) :: n !< The width of the window of the network [nondim]
  integer :: ncid, dim_1, dim_l, dim_o, dim_i, v_nl, v_ls, v_a, v_b, ni
  real, allocatable :: a(:,:)

  ni = 5*n*n
  allocate(a(2,ni), source=0.0)
  a(1,(n*n+1)/2) = 1.0
  a(2,n*n+(n*n+1)/2) = 1.0
  call nc_check(nf90_create(ann_file, NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "one", 1, dim_1))
  call nc_check(nf90_def_dim(ncid, "layers", 2, dim_l))
  call nc_check(nf90_def_dim(ncid, "outputs", 2, dim_o))
  call nc_check(nf90_def_dim(ncid, "inputs", ni, dim_i))
  call nc_check(nf90_def_var(ncid, "num_layers", NF90_INT, [dim_1], v_nl))
  call nc_check(nf90_def_var(ncid, "layer_sizes", NF90_INT, [dim_l], v_ls))
  call nc_check(nf90_def_var(ncid, "A0", NF90_DOUBLE, [dim_o, dim_i], v_a))
  call nc_check(nf90_def_var(ncid, "b0", NF90_DOUBLE, [dim_o], v_b))
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, v_nl, [2]))
  call nc_check(nf90_put_var(ncid, v_ls, [ni, 2]))
  call nc_check(nf90_put_var(ncid, v_a, a))
  call nc_check(nf90_put_var(ncid, v_b, [0.0, 0.0]))
  call nc_check(nf90_close(ncid))
end subroutine write_ann

!> Set up the module with a network with an n x n window and the given extra parameter lines, and a state with
!! layers of 100 m, the third interface tilted by 5 m per cell if tilt is true, a velocity with a uniform shear and
!! no EOS if eos is false (otherwise, a linear equation of state, with a salinity gradient in x if tilt is true).
subroutine setup(fx, st, name, n, tilt, eos, lines)
  type(test_fixture_type), intent(inout) :: fx   !< The model setup
  type(sfn_state), target, intent(inout) :: st   !< The state to set up
  character(len=*),        intent(in)    :: name !< The name of the test
  integer,                 intent(in)    :: n    !< The width of the window of the network
  logical,                 intent(in)    :: tilt !< If true, the state has horizontal density gradients
  logical,                 intent(in)    :: eos  !< If true, the state has an equation of state
  character(len=*),        intent(in)    :: lines(:) !< Additional parameter lines
  character(len=80), allocatable :: params(:) ! The parameter lines of the test
  integer :: i, j, k, nz

  call remove_file(ann_file)
  call write_ann(n)
  ! The lines are copied one at a time, as some compilers mishandle typed array constructors with concatenations.
  allocate(params(2 + size(lines)))
  params(1) = 'MESO_SFN_ANN_FILE = "'//ann_file//'"'
  params(2) = 'MESO_SFN_ANN_WINDOW = '//to_string(n)
  do i=1,size(lines) ; params(2+i) = lines(i) ; enddo
  call test_fixture_init(fx, name, params)
  if (eos) then
    allocate(st%EOS)
    call EOS_init(fx%PF, st%EOS, fx%US)
    st%tv%eqn_of_state => st%EOS
  endif
  call meso_sfn_ANN_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%CS)
  associate (G => fx%G, GV => fx%GV, US => fx%US)
    nz = GV%ke
    allocate(st%h(G%isd:G%ied,G%jsd:G%jed,nz), st%e(G%isd:G%ied,G%jsd:G%jed,nz+1))
    allocate(st%u(G%IsdB:G%IedB,G%jsd:G%jed,nz), st%v(G%isd:G%ied,G%JsdB:G%JedB,nz), source=0.0)
    allocate(st%sfn_u(G%IsdB:G%IedB,G%jsd:G%jed,nz+1), st%sfn_v(G%isd:G%ied,G%JsdB:G%JedB,nz+1))
    allocate(st%T(G%isd:G%ied,G%jsd:G%jed,nz), st%S(G%isd:G%ied,G%jsd:G%jed,nz))
    do k=1,nz+1 ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
      st%e(i,j,k) = -dz_m * real(k-1) * US%m_to_Z
    enddo ; enddo ; enddo
    if (tilt .and. (.not.eos)) then
      do j=G%jsd,G%jed ; do i=G%isd,G%ied
        st%e(i,j,3) = (-2.0*dz_m + tilt_m * real(i - G%isc)) * US%m_to_Z
      enddo ; enddo
    endif
    do k=1,nz ; st%h(:,:,k) = (st%e(:,:,k) - st%e(:,:,k+1)) * GV%Z_to_H ; enddo
    do k=1,nz ; do j=G%jsd,G%jed
      st%u(:,j,k) = shear * 100.0e3 * real(j) * US%m_s_to_L_T
    enddo ; enddo
    do k=1,nz
      st%T(:,:,k) = (20.0 - 2.0*real(k)) * US%degC_to_C
      st%S(:,:,k) = 35.0 * US%ppt_to_S
    enddo
    if (eos .and. tilt) then
      do k=1,nz ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
        st%S(i,j,k) = (35.0 + 0.1 * real(i - G%isc)) * US%ppt_to_S
      enddo ; enddo ; enddo
    endif
    st%tv%T => st%T ; st%tv%S => st%S
  end associate
end subroutine setup

!> Release a test
subroutine teardown(fx, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(sfn_state),         intent(inout) :: st !< The state

  call meso_sfn_ANN_end(st%CS)
  if (associated(st%EOS)) then
    deallocate(st%EOS) ; st%tv%eqn_of_state => NULL()
  endif
  deallocate(st%h, st%e, st%u, st%v, st%sfn_u, st%sfn_v, st%T, st%S)
  call test_fixture_end(fx)
  call remove_file(ann_file)
end subroutine teardown

!> Run the module on the state
subroutine run(fx, st)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(sfn_state),         intent(inout) :: st !< The state
  real :: dt ! The time step [T ~> s]

  dt = dt_s * fx%US%s_to_T
  call meso_sfn_ANN_compute(st%h, st%e, st%sfn_u, st%sfn_v, fx%G, fx%GV, fx%US, st%tv, st%CS, dt, st%u, st%v)
end subroutine run

!> The expected streamfunction at the third interface at u points for a window of n x n points of the tilted
!! interface, with coefficient c, in m3 s-1 and limited by the clamp [m2 s-1]
real function expected_sfn_u(fx, n, c, clamp, flux_clamp)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: n  !< The width of the window of the network
  real,                    intent(in) :: c  !< The coefficient of the network output [nondim]
  real,                    intent(in) :: clamp !< The clamp of the streamfunction per unit width [m2 s-1]
  real,          optional, intent(in) :: flux_clamp !< The clamp of the density flux, 100 by default [kg m-2 s-1]
  real :: drho, dedx, drdx, drdz, vmag, fx_flux, upsilon, area, dy ! The density difference [kg m-3], the interface
                   ! slope [nondim], the density gradients [kg m-4], the magnitude of the velocity gradients [s-1],
                   ! the density flux [kg m-2 s-1], the streamfunction per width [m2 s-1], the cell area [m2] and
                   ! its width [m]
  real :: fcl      ! The clamp of the density flux [kg m-2 s-1]

  drho = (fx%GV%Rlay(3) - fx%GV%Rlay(2)) * fx%US%R_to_kg_m3
  dedx = tilt_m / 100.0e3
  drdx = drho * dedx / dz_m
  drdz = -drho / dz_m
  vmag = sqrt(real(n*n)) * sqrt(2.0) * shear
  area = 100.0e3**2 ; dy = 100.0e3
  fcl = 100.0 ; if (present(flux_clamp)) fcl = flux_clamp
  ! The network returns the opposite of the flux, which is clamped before it is negated.
  fx_flux = -max(-fcl, min(fcl, c * area * drdx * vmag))
  upsilon = fx_flux / sqrt(drdx**2 + drdz**2)
  upsilon = max(-clamp, min(clamp, upsilon))
  expected_sfn_u = upsilon * dy
end function expected_sfn_u

!> The largest difference in the interior of the model between the streamfunction at u points at interface k and
!! the expected value [m3 s-1], and the largest value of the streamfunction at v points and of the streamfunction at
!! the other interfaces
subroutine interior_error(fx, st, k, want, err_u, err_other)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(sfn_state),         intent(in) :: st !< The state
  integer,                 intent(in) :: k  !< The interface to check
  real,                    intent(in) :: want !< The expected streamfunction at u points [m3 s-1]
  real,                    intent(out) :: err_u !< The largest error at the interface [m3 s-1]
  real,                    intent(out) :: err_other !< The largest value of other interfaces and of v points [m3 s-1]
  integer :: i, j, kk
  real :: conv ! The conversion of the streamfunction to m3 s-1

  conv = fx%US%Z_to_m * fx%US%L_to_m**2 * fx%US%s_to_T
  err_u = 0.0 ; err_other = 0.0
  do kk=1,fx%GV%ke+1 ; do j=fx%G%jsc+2,fx%G%jec-2 ; do i=fx%G%isc+2,fx%G%iec-3
    if (kk == k) then
      err_u = max(err_u, abs(st%sfn_u(i,j,kk)*conv - want))
    else
      err_other = max(err_other, abs(st%sfn_u(i,j,kk)*conv))
    endif
    err_other = max(err_other, abs(st%sfn_v(i,j,kk)*conv))
  enddo ; enddo ; enddo
end subroutine interior_error

!> In layers of fixed density with an interface that tilts, the streamfunction at u points of the tilted interface
!! is the one found by hand and the other interfaces and the v points have none.
subroutine test_tilt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sfn_state), target :: st ! The state
  real :: want, err_u, err_other ! The expected streamfunction and errors [m3 s-1]

  call setup(fx, st, "meso_tilt", 1, .true., .false., [ character(len=80) :: 'MESO_SFN_ANN_COEFF = 1.0' ])
  call run(fx, st)
  want = expected_sfn_u(fx, 1, 1.0, 15.0)
  call interior_error(fx, st, 3, want, err_u, err_other)
  call check(error, abs(want) > 1.0, more="the expected streamfunction is not small")
  call check_real(error, err_u / abs(want), 0.0, thr=tol, more="streamfunction of the tilted interface")
  call check_real(error, err_other / abs(want), 0.0, thr=1.0e-12, more="no streamfunction elsewhere")
  call teardown(fx, st)
end subroutine test_tilt

!> Flat interfaces have no horizontal density gradient and so no streamfunction
subroutine test_flat(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sfn_state), target :: st ! The state

  call setup(fx, st, "meso_flat", 1, .false., .false., [ character(len=80) :: 'MESO_SFN_ANN_COEFF = 1.0' ])
  call run(fx, st)
  call check_real(error, maxval(abs(st%sfn_u)) + maxval(abs(st%sfn_v)), 0.0, thr=0.0, more="no streamfunction")
  call teardown(fx, st)
end subroutine test_flat

!> With a window of three points the magnitude of the velocity gradients is that over nine points, three times
!! as large for a uniform shear.
subroutine test_window3(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sfn_state), target :: st ! The state
  real :: want, err_u, err_other ! The expected streamfunction and errors [m3 s-1]

  call setup(fx, st, "meso_window3", 3, .true., .false., [ character(len=80) :: 'MESO_SFN_ANN_COEFF = 1.0' ])
  call run(fx, st)
  want = expected_sfn_u(fx, 3, 1.0, 15.0)
  call interior_error(fx, st, 3, want, err_u, err_other)
  call check_real(error, err_u / abs(want), 0.0, thr=tol, more="streamfunction with a window of three points")
  call check_real(error, err_other / abs(want), 0.0, thr=1.0e-12, more="no streamfunction elsewhere, window of three")
  call teardown(fx, st)
end subroutine test_window3

!> The coefficient scales the streamfunction, which is limited by MESO_UPSILON_CLAMP
subroutine test_clamp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sfn_state), target :: st ! The state
  real :: want, err_u, err_other ! The expected streamfunction and errors [m3 s-1]
  real, parameter :: coeffs(3) = [2.5, 1000.0, -1000.0] ! The coefficients of the network output [nondim]
  character(len=80) :: line ! A parameter line
  integer :: m

  do m=1,3
    ! The line is set first, as some compilers mishandle a typed array constructor around a concatenation.
    line = 'MESO_SFN_ANN_COEFF = '//trim(coeff_str(coeffs(m)))
    call setup(fx, st, "meso_clamp", 1, .true., .false., [ line ])
    call run(fx, st)
    want = expected_sfn_u(fx, 1, coeffs(m), 15.0)
    call interior_error(fx, st, 3, want, err_u, err_other)
    call check_real(error, err_u / abs(want), 0.0, thr=tol, more="streamfunction with coefficient "// &
                    trim(coeff_str(coeffs(m))))
    if (m >= 2) call check_real(error, abs(want) / (15.0*100.0e3), 1.0, thr=1.0e-12, more="the clamp is reached")
    call teardown(fx, st)
  enddo
end subroutine test_clamp

!> A real number as text
function coeff_str(x) result(c)
  real, intent(in) :: x !< The number
  character(len=20) :: c !< The number as text

  write(c, '(f12.4)') x
end function coeff_str

!> A real number as text with all of its digits
function real_str(x) result(c)
  real, intent(in) :: x !< The number
  character(len=30) :: c !< The number as text

  write(c, '(es25.16e3)') x
end function real_str

!> The magnitude of the density gradient at the tilted interface [kg m-4]
real function tilt_grad_mag(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real :: drho ! The density difference across the interface [kg m-3]

  drho = (fx%GV%Rlay(3) - fx%GV%Rlay(2)) * fx%US%R_to_kg_m3
  tilt_grad_mag = sqrt((drho * (tilt_m / 100.0e3) / dz_m)**2 + (drho / dz_m)**2)
end function tilt_grad_mag

!> The density flux is limited by MESO_SFN_FLUX_CLAMP before it is divided by the density gradient.  The flux of
!! the tilted interface is about 3.5e-4 kg m-2 s-1, so a clamp of 1e-6 kg m-2 s-1 sets it.
subroutine test_flux_clamp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sfn_state), target :: st ! The state
  real :: want, err_u, err_other ! The expected streamfunction and errors [m3 s-1]

  call setup(fx, st, "meso_flux_clamp", 1, .true., .false., [ character(len=80) :: 'MESO_SFN_ANN_COEFF = 1.0', &
             'MESO_SFN_FLUX_CLAMP = 1.0e-6' ])
  call run(fx, st)
  want = expected_sfn_u(fx, 1, 1.0, 15.0, flux_clamp=1.0e-6)
  call check_real(error, want, -1.0e-6 / tilt_grad_mag(fx) * 100.0e3, thr=1.0e-12*abs(want), &
                  more="the expected streamfunction is that of the clamped flux [m3 s-1]")
  call check(error, abs(expected_sfn_u(fx, 1, 1.0, 15.0)) > 100.0*abs(want), &
             more="the clamp of the flux reduces the streamfunction")
  call interior_error(fx, st, 3, want, err_u, err_other)
  call check_real(error, err_u / abs(want), 0.0, thr=tol, more="streamfunction with a clamped density flux")
  call check_real(error, err_other / abs(want), 0.0, thr=1.0e-12, more="no streamfunction elsewhere, clamped flux")
  call teardown(fx, st)
end subroutine test_flux_clamp

!> The streamfunction is zero for interfaces within MESO_SFN_MIN_DIST_BOUNDARY of the surface or bottom in layered
!! mode, and where the density gradient is below MESO_SFN_MAG_GRAD_FLOOR.  The floor is set just below and just
!! above the magnitude of the gradient of the tilted interface, to show that it is compared with that magnitude.
subroutine test_floors(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sfn_state), target :: st ! The state
  character(len=80) :: line ! A parameter line
  character(len=60) :: msg  ! A description of the case
  real :: grad_mag ! The magnitude of the density gradient of the tilted interface [kg m-4]
  real :: want, err_u, err_other ! The expected streamfunction and errors [m3 s-1]
  integer :: m

  do m=1,3
    if (m == 1) then
      line = 'MESO_SFN_MIN_DIST_BOUNDARY = 250.0' ; msg = "interfaces near the surface have none"
    else
      ! The magnitude depends only on the densities of the layers, which are set by the shared grid.
      call setup(fx, st, "meso_floors_mag", 1, .true., .false., [ character(len=80) :: 'MESO_SFN_ANN_COEFF = 1.0' ])
      grad_mag = tilt_grad_mag(fx)
      call teardown(fx, st)
      if (m == 2) then
        line = 'MESO_SFN_MAG_GRAD_FLOOR = '//trim(adjustl(real_str(1.01*grad_mag)))
        msg = "gradients just below the floor have none"
      else
        line = 'MESO_SFN_MAG_GRAD_FLOOR = '//trim(adjustl(real_str(0.99*grad_mag)))
        msg = "gradients just above the floor have a streamfunction"
      endif
    endif
    call setup(fx, st, "meso_floors", 1, .true., .false., [ line ])
    call run(fx, st)
    if (m < 3) then
      call check_real(error, maxval(abs(st%sfn_u)) + maxval(abs(st%sfn_v)), 0.0, thr=0.0, more=trim(msg))
    else
      want = expected_sfn_u(fx, 1, 1.0, 15.0)
      call interior_error(fx, st, 3, want, err_u, err_other)
      call check_real(error, err_u / abs(want), 0.0, thr=tol, more=trim(msg))
    endif
    call teardown(fx, st)
  enddo
end subroutine test_floors

!> Replace the state with one that varies in both directions: interface 3 is a periodic pattern in x plus a
!! quadratic in y, interface 4 a different pattern in x and a slope in y, and the velocities have shears and strains
!! of different sizes in each direction that change with depth.  If shallow is true, the bottom is raised to 320 m and
!! interfaces 4 and 5 to 260 and 290 m, so that interface 3 is 80-180 m above the bottom and 139-240 m below the
!! surface.
subroutine varying_state(fx, st, shallow)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(sfn_state),         intent(inout) :: st  !< The state to change
  logical,                 intent(in)    :: shallow !< If true, raise the bottom
  real :: y   ! The distance in y from the middle of the domain, in cells [nondim]
  integer :: i, j, k, nz

  associate (G => fx%G, GV => fx%GV, US => fx%US)
    nz = GV%ke
    do j=G%jsd,G%jed ; do i=G%isd,G%ied
      y = real(j - G%jsc) - 2.5
      st%e(i,j,3) = (-200.0 + 20.0*px(modulo(i - G%isc, 8)) + 3.0*y + 0.5*y**2) * US%m_to_Z
      st%e(i,j,4) = (-300.0 + 10.0*qx(modulo(i - G%isc, 8)) - 2.0*y) * US%m_to_Z
      if (shallow) then
        st%e(i,j,4) = -260.0 * US%m_to_Z ; st%e(i,j,5) = -290.0 * US%m_to_Z ; st%e(i,j,6) = -320.0 * US%m_to_Z
      endif
    enddo ; enddo
    do k=1,nz ; st%h(:,:,k) = (st%e(:,:,k) - st%e(:,:,k+1)) * GV%Z_to_H ; enddo
    do k=1,nz
      do j=G%jsd,G%jed ; do i=G%IsdB,G%IedB
        y = real(j - G%jsc) - 2.5
        st%u(i,j,k) = 0.01*(0.5*y + 0.08*y**2 + 0.3*px(modulo(i - G%isc, 8))) * (1.0 + 0.1*real(k)) * &
                      US%m_s_to_L_T
      enddo ; enddo
      do j=G%JsdB,G%JedB ; do i=G%isd,G%ied
        y = real(j - G%jsc) - 2.0
        st%v(i,j,k) = 0.01*(0.4*qx(modulo(i - G%isc, 8)) - 0.2*y + 0.05*y*px(modulo(i - G%isc, 8))) * &
                      (1.0 - 0.05*real(k)) * US%m_s_to_L_T
      enddo ; enddo
    enddo
  end associate
end subroutine varying_state

!> True if interface k of the columns (ia,ja) and (ib,jb) is more than min_dist [m] from the surface and the bottom,
!! with the interface heights e [m]
logical function away_from_boundaries(e, ia, ja, ib, jb, k, nz, min_dist)
  real,    intent(in) :: e(:,:,:)  !< The interface heights, with the bounds of the data domain shifted to 1 [m]
  integer, intent(in) :: ia, ja, ib, jb !< The indices of the two columns in e
  integer, intent(in) :: k   !< The interface
  integer, intent(in) :: nz  !< The number of layers
  real,    intent(in) :: min_dist !< The minimum distance [m]

  away_from_boundaries = (e(ia,ja,k) - e(ia,ja,nz+1) > min_dist) .and. (e(ib,jb,k) - e(ib,jb,nz+1) > min_dist) .and. &
                         (e(ia,ja,1) - e(ia,ja,k) > min_dist) .and. (e(ib,jb,1) - e(ib,jb,k) > min_dist)
end function away_from_boundaries

!> The reference calculation of the fields of the module in layered mode, in MKS units, from the state of a test.
!! The steps are those that the module documents.  At each interface K with a density difference drho between
!! the layers, the gradients at a face between two columns that are both more than min_dist from the surface and
!! the bottom are drdx = drho (de/dx) / dz and drdz = -drho / dz, with dz the mean thickness of the four layers next
!! to the interface; the gradients at the centers are the means of those at the two faces; the velocity gradients
!! are found at the centers (du/dx, dv/dy) and at the corners (du/dy, dv/dx, then averaged to the centers); the
!! network returns c times the cell area times the center gradient times the magnitude of the velocity gradient
!! tensor over the window, the velocities being those of the layer below the interface, and the flux is minus that,
!! clamped; the fluxes at the faces are the means of those at the centers; and the streamfunction is the face flux
!! divided by the magnitude of the density gradient at the face, clamped, times the width of the face, where the
!! interface is away from the boundaries and the gradient is above the floor.
subroutine reference_sfn(fx, st, n, c, min_dist, floor, flux_clamp, ups_clamp, ref)
  type(test_fixture_type), intent(in)  :: fx  !< The model setup
  type(sfn_state),         intent(in)  :: st  !< The state
  integer,                 intent(in)  :: n   !< The width of the window of the network
  real,                    intent(in)  :: c   !< The coefficient of the network output [nondim]
  real,                    intent(in)  :: min_dist   !< MESO_SFN_MIN_DIST_BOUNDARY [m]
  real,                    intent(in)  :: floor      !< MESO_SFN_MAG_GRAD_FLOOR [kg m-4]
  real,                    intent(in)  :: flux_clamp !< MESO_SFN_FLUX_CLAMP [kg m-2 s-1]
  real,                    intent(in)  :: ups_clamp  !< MESO_UPSILON_CLAMP [m2 s-1]
  type(sfn_reference),     intent(out) :: ref !< The fields of the module [MKS]
  real, allocatable :: e(:,:,:)  ! The interface heights, with indices shifted to start at 1 [m]
  real, allocatable :: dz(:,:,:) ! The layer thicknesses, with indices shifted to start at 1 [m]
  real, allocatable :: dudx(:,:,:), dvdy(:,:,:), dudy(:,:,:), dvdx(:,:,:) ! Velocity gradients at centers [s-1]
  real, allocatable :: dudy_q(:,:), dvdx_q(:,:) ! Velocity gradients at the corners of one layer [s-1]
  real :: drho    ! The density difference across an interface [kg m-3]
  real :: dz_f    ! The mean thickness of the layers next to an interface at a face [m]
  real :: msk     ! The mask of the gradients at a face [nondim]
  real :: vel2    ! The squared magnitude of the velocity gradient tensor over the window [s-2]
  real :: flux    ! The output of the network, dimensionalized [kg m-2 s-1]
  real :: mag     ! The magnitude of the density gradient at a face [kg m-4]
  real :: ups     ! The streamfunction per unit width [m2 s-1]
  real :: sxx, sxy, vrt ! The strains and vorticity at a center [s-1]
  integer :: i, j, k, ii, jj, sh, nz, oi, oj, is, ie, js, je

  associate (G => fx%G, GV => fx%GV, US => fx%US)
    nz = GV%ke ; sh = (n - 1) / 2
    is = G%isc ; ie = G%iec ; js = G%jsc ; je = G%jec
    oi = 1 - G%isd ; oj = 1 - G%jsd  ! Offsets of the data domain in e and dz
    allocate(e(G%isd+oi:G%ied+oi, G%jsd+oj:G%jed+oj, nz+1), dz(G%isd+oi:G%ied+oi, G%jsd+oj:G%jed+oj, nz))
    e(:,:,:) = st%e(:,:,:) * US%Z_to_m
    do k=1,nz ; dz(:,:,k) = e(:,:,k) - e(:,:,k+1) ; enddo
    allocate(ref%drdx_u(G%IsdB:G%IedB,G%jsd:G%jed,nz+1), ref%drdz_u(G%IsdB:G%IedB,G%jsd:G%jed,nz+1), source=0.0)
    allocate(ref%Fx_u(G%IsdB:G%IedB,G%jsd:G%jed,nz+1), ref%sfn_u(G%IsdB:G%IedB,G%jsd:G%jed,nz+1), source=0.0)
    allocate(ref%drdy_v(G%isd:G%ied,G%JsdB:G%JedB,nz+1), ref%drdz_v(G%isd:G%ied,G%JsdB:G%JedB,nz+1), source=0.0)
    allocate(ref%Fy_v(G%isd:G%ied,G%JsdB:G%JedB,nz+1), ref%sfn_v(G%isd:G%ied,G%JsdB:G%JedB,nz+1), source=0.0)
    allocate(ref%drdx_c(G%isd:G%ied,G%jsd:G%jed,nz+1), ref%drdy_c(G%isd:G%ied,G%jsd:G%jed,nz+1), source=0.0)
    allocate(ref%Fx_c(G%isd:G%ied,G%jsd:G%jed,nz+1), ref%Fy_c(G%isd:G%ied,G%jsd:G%jed,nz+1), source=0.0)
    allocate(dudx(G%isd:G%ied,G%jsd:G%jed,nz), dvdy(G%isd:G%ied,G%jsd:G%jed,nz), source=0.0)
    allocate(dudy(G%isd:G%ied,G%jsd:G%jed,nz), dvdx(G%isd:G%ied,G%jsd:G%jed,nz), source=0.0)
    allocate(dudy_q(G%IsdB:G%IedB,G%JsdB:G%JedB), dvdx_q(G%IsdB:G%IedB,G%JsdB:G%JedB), source=0.0)

    ! The density gradients at the faces, in all of the data domain where both columns are in it
    do k=2,nz
      drho = (GV%Rlay(k) - GV%Rlay(k-1)) * US%R_to_kg_m3
      do j=G%jsd,G%jed ; do i=G%isd,G%ied-1
        if (away_from_boundaries(e, i+oi, j+oj, i+1+oi, j+oj, k, nz, min_dist) .and. (G%mask2dCu(i,j) > 0.5)) then
          dz_f = 0.25 * ((dz(i+oi,j+oj,k-1) + dz(i+oi,j+oj,k)) + (dz(i+1+oi,j+oj,k-1) + dz(i+1+oi,j+oj,k)))
          msk = G%mask2dCu(i,j) * G%mask2dT(i,j) * G%mask2dT(i+1,j)
          ref%drdx_u(i,j,k) = drho * ((e(i+1+oi,j+oj,k) - e(i+oi,j+oj,k)) / (G%dxCu(i,j)*US%L_to_m)) / dz_f * msk
          ref%drdz_u(i,j,k) = -drho / dz_f * msk
        endif
      enddo ; enddo
      do j=G%jsd,G%jed-1 ; do i=G%isd,G%ied
        if (away_from_boundaries(e, i+oi, j+oj, i+oi, j+1+oj, k, nz, min_dist) .and. (G%mask2dCv(i,j) > 0.5)) then
          dz_f = 0.25 * ((dz(i+oi,j+oj,k-1) + dz(i+oi,j+oj,k)) + (dz(i+oi,j+1+oj,k-1) + dz(i+oi,j+1+oj,k)))
          ref%drdy_v(i,j,k) = drho * ((e(i+oi,j+1+oj,k) - e(i+oi,j+oj,k)) / (G%dyCv(i,j)*US%L_to_m)) / dz_f
          ref%drdz_v(i,j,k) = -drho / dz_f
        endif
      enddo ; enddo
    enddo

    ! The density gradients at the centers, for the window of the network around each center that is used
    do k=2,nz ; do j=js-sh-1,je+sh+1 ; do i=is-sh-1,ie+sh+1
      ref%drdx_c(i,j,k) = 0.5 * (ref%drdx_u(i-1,j,k)*G%mask2dCu(i-1,j) + ref%drdx_u(i,j,k)*G%mask2dCu(i,j)) * &
                          G%mask2dT(i,j)
      ref%drdy_c(i,j,k) = 0.5 * (ref%drdy_v(i,j-1,k)*G%mask2dCv(i,j-1) + ref%drdy_v(i,j,k)*G%mask2dCv(i,j)) * &
                          G%mask2dT(i,j)
    enddo ; enddo ; enddo

    ! The velocity gradients
    do k=1,nz
      do j=js-sh-1,je+sh+1 ; do i=is-sh-1,ie+sh+1
        dudx(i,j,k) = (st%u(i,j,k)*G%mask2dCu(i,j) - st%u(i-1,j,k)*G%mask2dCu(i-1,j)) * US%L_T_to_m_s / &
                      (G%dxT(i,j)*US%L_to_m) * G%mask2dT(i,j)
        dvdy(i,j,k) = (st%v(i,j,k)*G%mask2dCv(i,j) - st%v(i,j-1,k)*G%mask2dCv(i,j-1)) * US%L_T_to_m_s / &
                      (G%dyT(i,j)*US%L_to_m) * G%mask2dT(i,j)
      enddo ; enddo
      do j=js-sh-2,je+sh+1 ; do i=is-sh-2,ie+sh+1
        dvdx_q(i,j) = (st%v(i+1,j,k) - st%v(i,j,k)) * US%L_T_to_m_s / (G%dxBu(i,j)*US%L_to_m) * G%mask2dBu(i,j)
        dudy_q(i,j) = (st%u(i,j+1,k) - st%u(i,j,k)) * US%L_T_to_m_s / (G%dyBu(i,j)*US%L_to_m) * G%mask2dBu(i,j)
      enddo ; enddo
      do j=js-sh-1,je+sh+1 ; do i=is-sh-1,ie+sh+1
        dvdx(i,j,k) = 0.25 * (dvdx_q(i,j) + dvdx_q(i-1,j) + dvdx_q(i,j-1) + dvdx_q(i-1,j-1)) * G%mask2dT(i,j)
        dudy(i,j,k) = 0.25 * (dudy_q(i,j) + dudy_q(i-1,j) + dudy_q(i,j-1) + dudy_q(i-1,j-1)) * G%mask2dT(i,j)
      enddo ; enddo
    enddo

    ! The fluxes at the centers
    do k=2,nz ; do j=js-1,je+1 ; do i=is-1,ie+1
      vel2 = 0.0
      do jj=j-sh,j+sh ; do ii=i-sh,i+sh
        sxx = dudx(ii,jj,k) - dvdy(ii,jj,k)
        sxy = dudy(ii,jj,k) + dvdx(ii,jj,k)
        vrt = dvdx(ii,jj,k) - dudy(ii,jj,k)
        vel2 = vel2 + (sxx**2 + sxy**2 + vrt**2)
      enddo ; enddo
      flux = c * (G%areaT(i,j)*US%L_to_m**2) * ref%drdx_c(i,j,k) * sqrt(vel2)
      ref%Fx_c(i,j,k) = -max(-flux_clamp, min(flux_clamp, flux))
      flux = c * (G%areaT(i,j)*US%L_to_m**2) * ref%drdy_c(i,j,k) * sqrt(vel2)
      ref%Fy_c(i,j,k) = -max(-flux_clamp, min(flux_clamp, flux))
    enddo ; enddo ; enddo

    ! The fluxes at the faces and the streamfunction
    do k=2,nz
      do j=js,je ; do i=is-1,ie
        ref%Fx_u(i,j,k) = 0.5 * (ref%Fx_c(i,j,k)*G%mask2dT(i,j) + ref%Fx_c(i+1,j,k)*G%mask2dT(i+1,j)) * &
                          G%mask2dCu(i,j)
        mag = sqrt(ref%drdx_u(i,j,k)**2 + ref%drdz_u(i,j,k)**2)
        if (away_from_boundaries(e, i+oi, j+oj, i+1+oi, j+oj, k, nz, min_dist) .and. (mag >= floor)) then
          ups = max(-ups_clamp, min(ups_clamp, ref%Fx_u(i,j,k) / mag * G%OBCmaskCu(i,j)))
          ref%sfn_u(i,j,k) = ups * (G%dy_Cu(i,j)*US%L_to_m)
        endif
      enddo ; enddo
      do j=js-1,je ; do i=is,ie
        ref%Fy_v(i,j,k) = 0.5 * (ref%Fy_c(i,j,k)*G%mask2dT(i,j) + ref%Fy_c(i,j+1,k)*G%mask2dT(i,j+1)) * &
                          G%mask2dCv(i,j)
        mag = sqrt(ref%drdy_v(i,j,k)**2 + ref%drdz_v(i,j,k)**2)
        if (away_from_boundaries(e, i+oi, j+oj, i+oi, j+1+oj, k, nz, min_dist) .and. (mag >= floor)) then
          ups = max(-ups_clamp, min(ups_clamp, ref%Fy_v(i,j,k) / mag * G%OBCmaskCv(i,j)))
          ref%sfn_v(i,j,k) = ups * (G%dx_Cv(i,j)*US%L_to_m)
        endif
      enddo ; enddo
    enddo
  end associate
end subroutine reference_sfn

!> Compare the streamfunctions of the module in the computational domain, including the faces on its edges, with
!! the reference, to within ref_tol of the largest value of each, and check that each has values that are not zero.
subroutine compare_with_reference(error, fx, st, ref, msg)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  type(sfn_state),         intent(in) :: st  !< The state, with the streamfunctions of the module
  type(sfn_reference),     intent(in) :: ref !< The reference fields
  character(len=*),        intent(in) :: msg !< A description of the case
  real :: conv  ! The conversion of the streamfunction to m3 s-1 [m3 s-1 Z-1 L-2 T ~> 1]
  real :: big_u, big_v ! The largest magnitudes of the reference streamfunctions [m3 s-1]
  real :: err_u, err_v ! The largest differences from the reference [m3 s-1]
  integer :: Isq, Ieq, Jsq, Jeq, is, ie, js, je

  conv = fx%US%Z_to_m * fx%US%L_to_m**2 * fx%US%s_to_T
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  Isq = fx%G%IscB ; Ieq = fx%G%IecB ; Jsq = fx%G%JscB ; Jeq = fx%G%JecB
  big_u = maxval(abs(ref%sfn_u(Isq:Ieq,js:je,:))) ; big_v = maxval(abs(ref%sfn_v(is:ie,Jsq:Jeq,:)))
  err_u = maxval(abs(st%sfn_u(Isq:Ieq,js:je,:)*conv - ref%sfn_u(Isq:Ieq,js:je,:)))
  err_v = maxval(abs(st%sfn_v(is:ie,Jsq:Jeq,:)*conv - ref%sfn_v(is:ie,Jsq:Jeq,:)))
  call check(error, big_u > 1.0, more=trim(msg)//": the reference streamfunction at u points is not small")
  call check(error, big_v > 1.0, more=trim(msg)//": the reference streamfunction at v points is not small")
  call check_real(error, err_u, 0.0, thr=ref_tol*big_u, more=trim(msg)//": streamfunction at u points [m3 s-1]")
  call check_real(error, err_v, 0.0, thr=ref_tol*big_v, more=trim(msg)//": streamfunction at v points [m3 s-1]")
end subroutine compare_with_reference

!> A state that varies in both directions gives the streamfunction of the reference calculation at every face of
!! the computational domain, with windows of one and three points and both answer dates, which differ only in the
!! order of arithmetic.
subroutine test_reference(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sfn_state), target :: st ! The state
  type(sfn_reference) :: ref    ! The reference fields
  character(len=80) :: line     ! A parameter line
  integer :: m, n

  do m=1,4
    n = 1 ; if (m >= 3) n = 3
    if (mod(m, 2) == 1) then ; line = 'MESO_SFN_ANN_ANSWER_DATE = 20260831'
    else ; line = 'MESO_SFN_ANN_ANSWER_DATE = 20261231' ; endif
    call setup(fx, st, "meso_reference", n, .false., .false., [ character(len=80) :: 'MESO_SFN_ANN_COEFF = 2.5', &
               line ])
    call varying_state(fx, st, .false.)
    call run(fx, st)
    call reference_sfn(fx, st, n, 2.5, 50.0, 1.0e-10, 100.0, 15.0, ref)
    call compare_with_reference(error, fx, st, ref, "window "//to_string(n)//", "//trim(line))
    call teardown(fx, st)
  enddo
end subroutine test_reference

!> With MESO_SFN_MIN_DIST_BOUNDARY = 130 m and a bottom at 320 m, interface 3 is far enough from the surface
!! everywhere, but too close to the bottom where it is deeper than 190 m, and the other interfaces are too close to
!! one or the other everywhere.  The streamfunction is zero at the faces next to the columns where interface 3 is too
!! deep, and the fluxes at the faces next to those are changed by the gradients that are set to zero there.
subroutine test_bottom_distance(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sfn_state), target :: st ! The state
  type(sfn_reference) :: ref    ! The reference fields
  integer :: n_zero, n_set ! The numbers of faces of interface 3 with no streamfunction and with one

  call setup(fx, st, "meso_bottom", 1, .false., .false., [ character(len=80) :: 'MESO_SFN_ANN_COEFF = 2.5', &
             'MESO_SFN_MIN_DIST_BOUNDARY = 130.0' ])
  call varying_state(fx, st, .true.)
  call run(fx, st)
  call reference_sfn(fx, st, 1, 2.5, 130.0, 1.0e-10, 100.0, 15.0, ref)
  call compare_with_reference(error, fx, st, ref, "interfaces near the bottom")
  n_zero = count(ref%sfn_u(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,3) == 0.0)
  n_set = count(ref%sfn_u(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,3) /= 0.0)
  call check(error, (n_zero > 0) .and. (n_set > 0), &
             more="interface 3 is too close to the bottom at some faces and not at others")
  call check(error, all(ref%sfn_u(:,:,4:5) == 0.0) .and. all(ref%sfn_u(:,:,2) == 0.0), &
             more="the other interfaces are too close to the surface or the bottom")
  call teardown(fx, st)
end subroutine test_bottom_distance

!> With a linear equation of state and a salinity gradient in x, the streamfunction is the one found by hand, linear
!! in the coefficient, odd in the sign of the gradient and zero in y.
subroutine test_eos(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sfn_state), target :: st ! The state
  real, allocatable :: ref_u(:,:,:) ! The streamfunction for the first coefficient [Z L2 T-1 ~> m3 s-1]
  real :: want, err_u, err_other ! The expected streamfunction and errors [m3 s-1]
  character(len=80) :: line ! A parameter line
  integer :: m, i, j, k

  do m=1,3
    ! The line is set first, as some compilers mishandle a typed array constructor around a concatenation.
    line = 'MESO_SFN_ANN_COEFF = '//merge('1.0', '2.0', m /= 2)
    call setup(fx, st, "meso_eos", 1, .true., .true., [ character(len=80) :: 'EQN_OF_STATE = "LINEAR"', &
               'DRHO_DT = -0.2', 'DRHO_DS = 0.8', 'RHO_T0_S0 = 1030.0', 'T_REF = 10.0', 'S_REF = 35.0', line ])
    if (m == 3) then
      ! Reverse the salinity gradient
      do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
        st%S(i,j,k) = (35.0 - 0.1 * real(i - fx%G%isc)) * fx%US%ppt_to_S
      enddo ; enddo ; enddo
    endif
    call run(fx, st)
    call check(error, maxval(abs(st%sfn_u)) > 0.0, more="the streamfunction is not zero, case "//to_string(m))
    if (m == 1) then
      ! drdx = DRHO_DS * 0.1 ppt / 100 km = 8e-7 kg m-4 and drdz = DRHO_DT * 2 degC / 100 m = -4e-3 kg m-4, so the
      ! streamfunction is -1e10 m2 * 8e-7 * sqrt(2) * 1e-7 s-1 / sqrt(8e-7**2 + 4e-3**2) * 100 km = -28284.27 m3 s-1
      ! at every interface.
      ! The temperature and salinity are smoothed vertically with the diffusivity KD_SMOOTH (1e-6 m2 s-1 by default)
      ! over the time step, which only changes the uniform gradients next to the top and bottom, by about
      ! KD_SMOOTH * dt / dz**2 = 6e-8, so interfaces 2 and 5 differ from the uniform answer by about that much.
      want = -(100.0e3**2 * 8.0e-7 * sqrt(2.0) * shear) / sqrt(8.0e-7**2 + 4.0e-3**2) * 100.0e3
      do k=2,fx%GV%ke
        call interior_error(fx, st, k, want, err_u, err_other)
        if ((k == 3) .or. (k == 4)) then
          call check_real(error, err_u / abs(want), 0.0, thr=1.0e-12, &
                          more="streamfunction with an equation of state at interface "//to_string(k))
        else
          call check(error, (err_u / abs(want) > 3.0e-8) .and. (err_u / abs(want) < 1.2e-7), &
                     more="the smoothing by KD_SMOOTH changes the streamfunction at interface "//to_string(k)// &
                     " by about 6e-8 of itself")
        endif
      enddo
      ref_u = st%sfn_u
      call check_real(error, maxval(abs(st%sfn_v(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jecB,:))) / maxval(abs(ref_u)), &
                      0.0, thr=1.0e-12, more="no meridional streamfunction")
    elseif (m == 2) then
      call check_real(error, maxval(abs(st%sfn_u - 2.0*ref_u)) / maxval(abs(ref_u)), 0.0, thr=1.0e-12, &
                      more="the streamfunction is linear in the coefficient")
    else
      call check_real(error, maxval(abs(st%sfn_u + ref_u)) / maxval(abs(ref_u)), 0.0, thr=1.0e-12, &
                      more="the streamfunction is odd in the gradient")
    endif
    call teardown(fx, st)
  enddo
end subroutine test_eos

!> Post all of the diagnostics of the streamfunction, which must not change the result, and check the values that
!! are written against the reference calculation, for the state near the bottom with a window of three points.
!! Masked points are written as the missing value.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sfn_state), target :: st ! The state
  type(sfn_reference) :: ref    ! The reference fields
  real, allocatable :: sfn_u0(:,:,:), sfn_v0(:,:,:) ! The streamfunctions without diagnostics [Z L2 T-1 ~> m3 s-1]
  integer :: ncid, ierr

  call setup(fx, st, "meso_diags", 3, .false., .false., [ character(len=80) :: 'MESO_SFN_ANN_COEFF = 2.5', &
             'MESO_SFN_MIN_DIST_BOUNDARY = 130.0' ])
  call varying_state(fx, st, .true.)
  call run(fx, st)
  sfn_u0 = st%sfn_u ; sfn_v0 = st%sfn_v
  call enable_averaging(dt_s * fx%US%s_to_T, set_time(post_secs), fx%diag)
  call run(fx, st)
  call disable_averaging(fx%diag)
  call check(error, all(st%sfn_u == sfn_u0) .and. all(st%sfn_v == sfn_v0), &
             more="the streamfunction does not change when the diagnostics are posted")
  call reference_sfn(fx, st, 3, 2.5, 130.0, 1.0e-10, 100.0, 15.0, ref)
  call compare_with_reference(error, fx, st, ref, "with diagnostics")

  call diag_mediator_end(set_time(post_secs), fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call check_var(error, ncid, "meso_sfn_drdx_u", on_u(fx, ref%drdx_u))
    call check_var(error, ncid, "meso_sfn_drdz_u", on_u(fx, ref%drdz_u))
    call check_var(error, ncid, "meso_sfn_flux_x_u", on_u(fx, ref%Fx_u))
    call check_var(error, ncid, "meso_sfn_unlim_u", on_u(fx, ref%sfn_u))
    call check_var(error, ncid, "meso_sfn_drdy_v", on_v(fx, ref%drdy_v))
    call check_var(error, ncid, "meso_sfn_drdz_v", on_v(fx, ref%drdz_v))
    call check_var(error, ncid, "meso_sfn_flux_y_v", on_v(fx, ref%Fy_v))
    call check_var(error, ncid, "meso_sfn_unlim_v", on_v(fx, ref%sfn_v))
    call check_var(error, ncid, "meso_sfn_drdx_c", on_t(fx, ref%drdx_c))
    call check_var(error, ncid, "meso_sfn_drdy_c", on_t(fx, ref%drdy_c))
    call check_var(error, ncid, "meso_sfn_flux_x_c", on_t(fx, ref%Fx_c))
    call check_var(error, ncid, "meso_sfn_flux_y_c", on_t(fx, ref%Fy_c))
    ierr = nf90_close(ncid)
  endif
  call teardown(fx, st)
end subroutine test_diags

!> A reference field at u points in the computational domain, with the missing value where the face is masked [A]
function on_u(fx, a) result(b)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real, intent(in) :: a(fx%G%IsdB:,fx%G%jsd:,:) !< The field on the data domain [A]
  real, allocatable :: b(:,:,:) !< The field in the computational domain [A]
  integer :: i, j

  b = a(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,:)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
    if (fx%G%mask2dCu(i,j) <= 0.0) b(i-fx%G%IscB+1,j-fx%G%jsc+1,:) = missing
  enddo ; enddo
end function on_u

!> A reference field at v points in the computational domain, with the missing value where the face is masked [A]
function on_v(fx, a) result(b)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real, intent(in) :: a(fx%G%isd:,fx%G%JsdB:,:) !< The field on the data domain [A]
  real, allocatable :: b(:,:,:) !< The field in the computational domain [A]
  integer :: i, j

  b = a(fx%G%isc:fx%G%iec,fx%G%JscB:fx%G%JecB,:)
  do j=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
    if (fx%G%mask2dCv(i,j) <= 0.0) b(i-fx%G%isc+1,j-fx%G%JscB+1,:) = missing
  enddo ; enddo
end function on_v

!> A reference field at the centers in the computational domain, with the missing value at land points [A]
function on_t(fx, a) result(b)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real, intent(in) :: a(fx%G%isd:,fx%G%jsd:,:) !< The field on the data domain [A]
  real, allocatable :: b(:,:,:) !< The field in the computational domain [A]
  integer :: i, j

  b = a(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if (fx%G%mask2dT(i,j) <= 0.0) b(i-fx%G%isc+1,j-fx%G%jsc+1,:) = missing
  enddo ; enddo
end function on_t

end module MOM_meso_sfn_ANN_tests
