! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of horizontal boundary diffusion of tracers.
!!
!! The diagnostics of horizontal boundary diffusion are registered for each tracer by the tracer registry, and
!! posted by hor_bnd_diffusion when their ids are positive.  The drivers that run these tests request all of them
!! for the two tracers of the test state.  FMS stops a program that registers a requested diagnostic twice, so each
!! driver has a single test.  The state has boundary layers of 100 m in the two western columns and 300 m in the two
!! eastern columns, with the linear transition to no flux at the base of the boundary layer, so the fluxes in each
!! layer are different multiples of the differences of the tracers at different faces.
!!
!! With the diagnostics written to files in the usual way, nothing that the test can read back is written, so
!! test_diags checks that the ids are registered and that the tracers after a step agree with the explicit
!! diffusion and do not depend on whether the diagnostics are requested, by turning the ids off for a second step
!! from the same state.  The drivers of test_diags_chksum write the diagnostics as checksums (DIAG_AS_CHKSUM), with
!! the mean, minimum and maximum of each diagnostic, which the test reads back and compares with those of the
!! fluxes and tendencies of the explicit diffusion, in MKS units, so that a run with dimensional rescaling also
!! tests the conversion factors of the diagnostics.
module MOM_hor_bnd_diffusion_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_set_state_ptrs
use MOM_hor_bnd_diffusion, only : hor_bnd_diffusion
use MOM_hor_bnd_diffusion_init_tests, only : hbd_state, setup_state, set_coefficients
use MOM_hor_bnd_diffusion_init_tests, only : layer_weights, end_state
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_tracer_registry, only : register_tracer_diagnostics
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_chksum_tests

real, parameter :: rx = 0.1, ry = 0.15 !< The zonal and meridional diffusion numbers [nondim]
real, parameter :: hb(4) = [100.0, 100.0, 300.0, 300.0] !< The boundary layer depth of each column [m]
real, parameter :: dz = 100.0 !< The thickness of the layers [m]
real, parameter :: dt_s = 4.0 !< The time step [s]

!> The fluxes and the new tracer of a step of explicit diffusion, in MKS units
type :: hbd_expected
  real :: Fu(0:4,3,5) = 0.0 !< The zonal fluxes in a step at the u-points of the domain, of which the first and
                            !! last are coasts [conc m3]
  real :: Fv(4,0:3,5) = 0.0 !< The meridional fluxes in a step at the v-points of the domain, of which the first
                            !! and last are coasts [conc m3]
  real :: dcont(4,3,5) = 0.0 !< The change in the tracer content of each cell per unit area [conc m]
end type hbd_expected

contains

!> Collect the test of the horizontal boundary diffusion diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("horizontal boundary diffusion diagnostics", test_diags) ]
end subroutine collect_tests

!> Collect the test of the values of the horizontal boundary diffusion diagnostics, which are written as checksums
subroutine collect_chksum_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("values of the horizontal boundary diffusion diagnostics", test_diags_chksum) ]
end subroutine collect_chksum_tests

!> Set up the state with the boundary layer depths of hb and the linear transition, and register the diagnostics
subroutine begin_case(fx, st, name, error)
  type(test_fixture_type), target, intent(inout) :: fx    !< The model setup
  type(hbd_state),         target, intent(inout) :: st    !< The state
  character(len=*),                intent(in)    :: name  !< The name of the case
  type(error_type), allocatable,   intent(inout) :: error !< All failures, if any
  logical :: used ! True if the module is used
  integer :: i, j, m

  call test_fixture_init(fx, name, [character(len=60) :: 'USE_HORIZONTAL_BOUNDARY_DIFFUSION = True', &
                                    'APPLY_LIMITER = False', 'HBD_LINEAR_TRANSITION = True'])
  call setup_state(fx, st, used, 100.0)
  call check(error, used, .true., more="horizontal boundary diffusion is used")
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%hML(i,j) = hb(min(max(i - fx%G%isc + 1, 1), 4)) * fx%GV%m_to_H
  enddo ; enddo
  call set_coefficients(fx, st, rx, ry)
  do m=1,2 ; st%Reg%Tr(m)%registry_diags = .true. ; enddo
  call register_tracer_diagnostics(st%Reg, st%h, fx%Time, fx%diag, fx%G, fx%GV, fx%US, use_ALE=.false., &
                                   use_KPP=.false.)
  do m=1,2
    call check(error, st%Reg%Tr(m)%id_hbd_dfx > 0, more="hbd_diffx is registered")
    call check(error, st%Reg%Tr(m)%id_hbd_dfy > 0, more="hbd_diffy is registered")
    call check(error, st%Reg%Tr(m)%id_hbd_dfx_2d > 0, more="hbd_diffx_2d is registered")
    call check(error, st%Reg%Tr(m)%id_hbd_dfy_2d > 0, more="hbd_diffy_2d is registered")
    call check(error, st%Reg%Tr(m)%id_hbdxy_cont > 0, more="hbdxy_cont_tendency is registered")
    call check(error, st%Reg%Tr(m)%id_hbdxy_cont_2d > 0, more="hbdxy_cont_tendency_2d is registered")
    call check(error, st%Reg%Tr(m)%id_hbdxy_conc > 0, more="hbdxy_conc_tendency is registered")
  enddo
end subroutine begin_case

!> The fluxes of a step of explicit diffusion of a tracer and the changes in its content, in MKS units, when the
!! weights of the zonal fluxes are those of the shallower boundary layer of each pair of columns, except between
!! the 100 m and 300 m boundary layers, where the linear transition gives weights of 1, 0.75 and 0.25 in the first
!! three layers, and the weights of the meridional fluxes are those of the boundary layer of the column.
subroutine expected_step(fx, t0, ex)
  type(test_fixture_type), intent(in)  :: fx !< The model setup
  real,                    intent(in)  :: t0(fx%G%isd:,fx%G%jsd:,:) !< The initial tracer [conc]
  type(hbd_expected),      intent(out) :: ex !< The fluxes and changes in content
  real :: w(5), wx(0:4,5), wy(4,5) ! The weights of the fluxes in each layer [nondim]
  real :: area ! The area of a cell [m2]
  integer :: i, j, k, ii, jj

  wx(:,:) = 0.0
  do ii=1,3
    call layer_weights(min(hb(ii), hb(ii+1)), w)
    wx(ii,:) = w(:)
  enddo
  wx(2,:) = [1.0, 0.75, 0.25, 0.0, 0.0]
  do ii=1,4
    call layer_weights(hb(ii), w)
    wy(ii,:) = w(:)
  enddo
  area = fx%G%areaT(fx%G%isc,fx%G%jsc) * fx%US%L_to_m**2

  do k=1,5 ; do jj=1,3 ; do ii=1,3
    i = fx%G%isc + ii - 1 ; j = fx%G%jsc + jj - 1
    ex%Fu(ii,jj,k) = -(rx * area) * (dz * wx(ii,k)) * (t0(i+1,j,k) - t0(i,j,k))
  enddo ; enddo ; enddo
  do k=1,5 ; do jj=1,2 ; do ii=1,4
    i = fx%G%isc + ii - 1 ; j = fx%G%jsc + jj - 1
    ex%Fv(ii,jj,k) = -(ry * area) * (dz * wy(ii,k)) * (t0(i,j+1,k) - t0(i,j,k))
  enddo ; enddo ; enddo
  do k=1,5 ; do jj=1,3 ; do ii=1,4
    ex%dcont(ii,jj,k) = ((ex%Fu(ii-1,jj,k) - ex%Fu(ii,jj,k)) + (ex%Fv(ii,jj-1,k) - ex%Fv(ii,jj,k))) / area
  enddo ; enddo ; enddo
end subroutine expected_step

!> The expected tracer in the computational domain after a step, as a rank-1 array
function expected_tracer_values(fx, t0, ex) result(v)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: t0(fx%G%isd:,fx%G%jsd:,:) !< The initial tracer [conc]
  type(hbd_expected),      intent(in) :: ex !< The fluxes and changes in content
  real, allocatable :: v(:) !< The expected tracer [conc]
  real :: t_new(4,3,5) ! The expected tracer [conc]
  integer :: ii, jj, k

  do k=1,5 ; do jj=1,3 ; do ii=1,4
    t_new(ii,jj,k) = t0(fx%G%isc+ii-1,fx%G%jsc+jj-1,k) + ex%dcont(ii,jj,k) / dz
  enddo ; enddo ; enddo
  v = reshape(t_new, [60])
end function expected_tracer_values

!> The tracer diagnostics of horizontal boundary diffusion are registered with positive ids for each tracer, and
!! posting them does not change the diffused tracers.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(hbd_state), target :: st ! The state
  type(hbd_expected) :: ex1, ex2 ! The expected fluxes of the two tracers
  real, allocatable :: t1_0(:,:,:), t2_0(:,:,:) ! The initial tracers [conc]
  real, allocatable :: t1_on(:,:,:), t2_on(:,:,:) ! The tracers after a step with diagnostics [conc]
  integer :: m

  call begin_case(fx, st, "hbd_diags", error)
  t1_0 = st%tr1 ; t2_0 = st%tr2
  call expected_step(fx, t1_0, ex1)
  call expected_step(fx, t2_0, ex2)

  call enable_averaging(dt_s * fx%US%s_to_T, fx%Time, fx%diag)
  call hor_bnd_diffusion(fx%G, fx%GV, fx%US, st%h, st%Coef_x, st%Coef_y, dt_s * fx%US%s_to_T, st%Reg, st%visc, &
                         st%CS)
  t1_on = st%tr1 ; t2_on = st%tr2
  call check_real_array(error, domain_values(fx, t1_on), expected_tracer_values(fx, t1_0, ex1), thr=1.0e-9, &
                        more="first tracer agrees with explicit diffusion, with diagnostics")
  call check_real_array(error, domain_values(fx, t2_on), expected_tracer_values(fx, t2_0, ex2), thr=1.0e-9, &
                        more="second tracer agrees with explicit diffusion, with diagnostics")

  do m=1,2
    st%Reg%Tr(m)%id_hbd_dfx = -1 ; st%Reg%Tr(m)%id_hbd_dfy = -1 ; st%Reg%Tr(m)%id_hbd_dfx_2d = -1
    st%Reg%Tr(m)%id_hbd_dfy_2d = -1 ; st%Reg%Tr(m)%id_hbdxy_cont = -1 ; st%Reg%Tr(m)%id_hbdxy_cont_2d = -1
    st%Reg%Tr(m)%id_hbdxy_conc = -1
  enddo
  st%tr1(:,:,:) = t1_0(:,:,:) ; st%tr2(:,:,:) = t2_0(:,:,:)
  call hor_bnd_diffusion(fx%G, fx%GV, fx%US, st%h, st%Coef_x, st%Coef_y, dt_s * fx%US%s_to_T, st%Reg, st%visc, &
                         st%CS)
  call disable_averaging(fx%diag)
  call check_real_array(error, domain_values(fx, st%tr1), &
                        domain_values(fx, t1_on), thr=0.0, &
                        more="first tracer is unchanged by the diagnostics")
  call check_real_array(error, domain_values(fx, st%tr2), &
                        domain_values(fx, t2_on), thr=0.0, &
                        more="second tracer is unchanged by the diagnostics")
  call end_state(fx, st)
  call test_fixture_end(fx)
end subroutine test_diags

!> The mean, minimum and maximum of each of the diagnostics of the two tracers, which the driver writes as
!! checksums, are those of the fluxes and tendencies of explicit diffusion, in MKS units.  The means and the
!! extremes of the diagnostics at u-points and v-points are over the faces to the east or north of the cells
!! of the computational domain, of which the last are coasts.
subroutine test_diags_chksum(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(hbd_state), target :: st ! The state
  type(hbd_expected) :: ex(2) ! The expected fluxes of the two tracers
  type(thermo_var_ptrs), target :: tv ! An empty thermodynamic state
  real, allocatable :: t0(:,:,:,:) ! The initial tracers [conc]
  real :: cont2d(4,3) ! The vertical sums of the content tendencies [conc m s-1]
  character(len=200), allocatable :: lines(:) ! The lines of the file of checksums
  character(len=3) :: tr ! The name of a tracer
  integer :: m, n, u, ios, k

  call begin_case(fx, st, "hbd_diags_chksum", error)
  allocate(t0(size(st%tr1,1), size(st%tr1,2), size(st%tr1,3), 2))
  t0(:,:,:,1) = st%tr1 ; t0(:,:,:,2) = st%tr2
  call expected_step(fx, st%tr1, ex(1))
  call expected_step(fx, st%tr2, ex(2))

  ! In checksum mode, the horizontal averages of the diagnostics are also written, which use the thicknesses.
  call diag_set_state_ptrs(st%h, tv, fx%diag)
  call enable_averaging(dt_s * fx%US%s_to_T, fx%Time, fx%diag)
  call hor_bnd_diffusion(fx%G, fx%GV, fx%US, st%h, st%Coef_x, st%Coef_y, dt_s * fx%US%s_to_T, st%Reg, st%visc, &
                         st%CS)
  call disable_averaging(fx%diag)
  fx%diag%h => null() ; fx%diag%T => null() ; fx%diag%S => null() ; fx%diag%tv => null()
  fx%diag%eqn_of_state => null()
  call check_real_array(error, domain_values(fx, st%tr1), expected_tracer_values(fx, t0(:,:,:,1), ex(1)), &
                        thr=1.0e-9, more="first tracer agrees with explicit diffusion")
  call check_real_array(error, domain_values(fx, st%tr2), expected_tracer_values(fx, t0(:,:,:,2), ex(2)), &
                        thr=1.0e-9, more="second tracer agrees with explicit diffusion")

  ! The file is closed, as at the end of the diagnostics, so that it can be read.
  close(fx%diag%chksum_iounit) ; fx%diag%chksum_iounit = -3
  allocate(lines(500)) ; n = 0
  open(newunit=u, file="chksum_diag", status='old', action='read', iostat=ios)
  call check(error, ios, 0, more="the file of checksums can be opened")
  if (ios == 0) then
    do
      if (n == size(lines)) exit
      read(u, '(a)', iostat=ios) lines(n+1)
      if (ios /= 0) exit
      n = n + 1
    enddo
    close(u, status='delete')
  endif

  do m=1,2
    tr = "tr"//char(48+m)
    call check_stats(error, lines, n, "ocean_model-"//tr//"_hbd_diffx ", ex(m)%Fu(1:4,:,:) / dt_s)
    call check_stats(error, lines, n, "ocean_model-"//tr//"_hbd_diffy ", ex(m)%Fv(:,1:3,:) / dt_s)
    call check_stats(error, lines, n, "ocean_model-"//tr//"_hbd_diffx_2d ", &
                     reshape(sum(ex(m)%Fu(1:4,:,:), dim=3) / dt_s, [4,3,1]))
    call check_stats(error, lines, n, "ocean_model-"//tr//"_hbd_diffy_2d ", &
                     reshape(sum(ex(m)%Fv(:,1:3,:), dim=3) / dt_s, [4,3,1]))
    call check_stats(error, lines, n, "ocean_model-"//tr//"_hbdxy_cont_tendency ", ex(m)%dcont / dt_s)
    cont2d(:,:) = 0.0
    do k=1,5 ; cont2d(:,:) = cont2d(:,:) + ex(m)%dcont(:,:,k) / dt_s ; enddo
    call check_stats(error, lines, n, "ocean_model-"//tr//"_hbdxy_cont_tendency_2d ", reshape(cont2d, [4,3,1]))
    call check_stats(error, lines, n, "ocean_model-"//tr//"_hbdxy_conc_tendency ", ex(m)%dcont / (dz * dt_s))
  enddo
  call end_state(fx, st)
  call test_fixture_end(fx)
end subroutine test_diags_chksum

!> Check that a diagnostic is written once, with the mean, minimum and maximum of the expected values.  The
!! tolerance is relative to the largest of the expected values.
subroutine check_stats(error, lines, n, key, vals)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=200), intent(in) :: lines(:) !< The lines of the file of checksums
  integer,            intent(in) :: n        !< The number of lines
  character(len=*),   intent(in) :: key      !< The module and name of the diagnostic, followed by a space
  real,               intent(in) :: vals(:,:,:) !< The expected values in the region of the statistics [a]
  real :: mean, vmin, vmax ! The statistics in the file [a]
  real :: tol ! The tolerance [a]
  integer :: m, ip, n_found, ios

  n_found = 0 ; mean = 0.0 ; vmin = 0.0 ; vmax = 0.0
  do m=1,n
    if (index(lines(m), key) == 0) cycle
    ip = index(lines(m), "mean=")
    if (ip == 0) cycle
    n_found = n_found + 1
    read(lines(m)(ip+5:), *, iostat=ios) mean
    ip = index(lines(m), "min=") ; if (ip > 0) read(lines(m)(ip+4:), *, iostat=ios) vmin
    ip = index(lines(m), "max=") ; if (ip > 0) read(lines(m)(ip+4:), *, iostat=ios) vmax
  enddo
  call check(error, n_found, 1, more=trim(key)//" is written once")
  if (n_found /= 1) return
  tol = 1.0e-12 * maxval(abs(vals))
  call check(error, tol > 0.0, more="the expected values of "//trim(key)//" are not all zero")
  call check_real(error, mean, sum(vals) / real(size(vals)), thr=tol, more="mean of "//trim(key))
  call check_real(error, vmin, minval(vals), thr=tol, more="minimum of "//trim(key))
  call check_real(error, vmax, maxval(vals), thr=tol, more="maximum of "//trim(key))
end subroutine check_stats

!> The values of an array in the computational domain, as a rank-1 array.  The array must start at the first
!! index of the data domain of tracer points, as the tracers of the test state do.
function domain_values(fx, a) result(v)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real, intent(in) :: a(:,:,:) !< An array on the data domain of tracer points [conc]
  real, allocatable :: v(:) !< The values in the computational domain [conc]
  integer :: i0, j0 ! The offsets from the indices of the array to those of the grid

  i0 = fx%G%isd - 1 ; j0 = fx%G%jsd - 1
  v = reshape(a(fx%G%isc-i0:fx%G%iec-i0, fx%G%jsc-j0:fx%G%jec-j0, :), &
              [size(a,3) * (fx%G%iec - fx%G%isc + 1) * (fx%G%jec - fx%G%jsc + 1)])
end function domain_values

end module MOM_hor_bnd_diffusion_diags_tests
