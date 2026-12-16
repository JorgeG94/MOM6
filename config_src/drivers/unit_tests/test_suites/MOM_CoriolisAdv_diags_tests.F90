! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the Coriolis and advection terms.
!!
!! The driver that runs this test requests every diagnostic that CoriolisAdv_init registers.  They are posted when
!! averaging is enabled, which the test does.  FMS stops a program that registers a requested diagnostic twice, so
!! each driver has a single test, and the drivers differ in the scheme and the boundary condition.  The acceleration
!! diagnostics that the routine stores for its caller are checked: the gradient of kinetic energy diagnostics must
!! be the kinetic energy terms of the accelerations, and with no planetary vorticity the diagnostics of the vortex
!! force by the relative vorticity must be the rest of the accelerations.  The vortex force diagnostics have two
!! forms, Sadourny's energy form for SADOURNY75_ENERGY and the stencil of Arakawa and Hsu (1990) for every other
!! scheme, so this identity holds only for Sadourny's energy scheme (exactly, as the two use the same operations)
!! and for the scheme of Arakawa and Hsu (to round-off, as the sums are in another order).  For the other schemes,
!! such as ARAKAWA_LAMB81, it does not hold, and the driver for that scheme checks this, to record the limitation of
!! the diagnostics.  It would not hold with CORIOLIS_EN_DIS or BOUND_CORIOLIS either, which the drivers do not set.
!!
!! The Stokes drift, 0.3 times the velocities, is included in the vorticity, so that its diagnostic branches run as
!! well.  The vortex force diagnostics are linear in the vorticity, so they are 0.7 times their values in a run
!! without waves, and the gradient of kinetic energy does not change.  The grid has a single land cell, whose
!! corners are land corners.  The diagnostics of the Stokes drift part of the vortex force, CAu_Stokes and
!! CAv_Stokes, are local to the routine, so they are read back from the output file.  They always use the stencil of
!! Sadourny's energy scheme, so they are only checked for that scheme, where they must be the change of the vortex
!! force diagnostics that the Stokes drift makes.  Two known bugs make these checks fail: with the free-slip
!! condition the diagnostics use the no-slip vorticity of the Stokes drift at land corners (#185), and
!! CAv_Stokes has the wrong sign (#186).  The other posted values are not read back.
module MOM_CoriolisAdv_diags_tests

use MOM_CoriolisAdv, only : CoriolisAdv_end
use MOM_CoriolisAdv_tests, only : cor_state, init_cor, fill_fields, run_cor
use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : read_var, post_secs
use MOM_test_fixture, only : test_fixture_type, test_fixture_end, shared_grid_copy
use MOM_test_fixture, only : save_shared_grid, restore_shared_grid, set_test_fplane
use MOM_testdrive_utils, only : check, check_real, remove_file
use MOM_time_manager, only : time_type, set_time
use MOM_wave_interface, only : wave_parameters_CS
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, diag_scheme, diag_no_slip

logical :: diag_no_slip = .false. !< If true, the no-slip boundary condition is used, which a driver may change
character(len=30) :: diag_scheme = 'SADOURNY75_ENERGY' !< The Coriolis scheme of the test, which a driver may change
real, parameter :: dt_s = 1800.0 !< The time step used for the test [s]

contains

!> Collect the test of the Coriolis diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("Coriolis and advection diagnostics", test_diags) ]
end subroutine collect_tests

!> True if a point with a zonal index ii is at the zonal index i0 of the land cell or at one of its periodic copies
logical function at_col(fx, ii, i0)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: ii !< An i- or I-index, possibly in the halo
  integer,                 intent(in) :: i0 !< The index to compare with
  at_col = (modulo(ii - i0, fx%G%iec - fx%G%isc + 1) == 0)
end function at_col

!> True if a vorticity point is one of the corners of the land cell, at (i0, j0)
logical function is_corner(fx, ii, jj, i0, j0)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: ii !< The I-index of the vorticity point
  integer,                 intent(in) :: jj !< The J-index of the vorticity point
  integer,                 intent(in) :: i0 !< The i-index of the land cell
  integer,                 intent(in) :: j0 !< The j-index of the land cell
  is_corner = ((jj == j0) .or. (jj == j0-1)) .and. (at_col(fx, ii, i0) .or. at_col(fx, ii, i0-1))
end function is_corner

!> Make the cell (i0, j0), and its periodic copies, land, with no flow through its faces
subroutine add_land_cell(fx, st, i0, j0)
  type(test_fixture_type), intent(inout) :: fx !< The model setup, whose masks are changed
  type(cor_state),         intent(inout) :: st !< The state, whose velocities and transports are changed
  integer,                 intent(in)    :: i0 !< The i-index of the land cell
  integer,                 intent(in)    :: j0 !< The j-index of the land cell
  integer :: i, j

  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    if ((j == j0) .and. at_col(fx, i, i0)) fx%G%mask2dT(i,j) = 0.0
  enddo ; enddo
  do j=fx%G%jsd,fx%G%jed ; do I=fx%G%IsdB,fx%G%IedB
    if ((j == j0) .and. (at_col(fx, I, i0) .or. at_col(fx, I, i0-1))) then
      fx%G%mask2dCu(I,j) = 0.0 ; st%u(I,j,:) = 0.0 ; st%uh(I,j,:) = 0.0
    endif
  enddo ; enddo
  do J=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    if (((J == j0) .or. (J == j0-1)) .and. at_col(fx, i, i0)) then
      fx%G%mask2dCv(i,J) = 0.0 ; st%v(i,J,:) = 0.0 ; st%vh(i,J,:) = 0.0
    endif
  enddo ; enddo
  do J=fx%G%JsdB,fx%G%JedB ; do I=fx%G%IsdB,fx%G%IedB
    if (is_corner(fx, I, J, i0, j0)) fx%G%mask2dBu(I,J) = 0.0
  enddo ; enddo
end subroutine add_land_cell

!> The diagnostics are registered, which allocates the acceleration diagnostics, and posting them gives the
!! kinetic energy and relative vorticity terms that are consistent with the accelerations, and the Stokes drift
!! parts of the vortex force that are consistent with the vorticity of the momentum equations.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type), target :: fx ! The model setup
  type(cor_state), target :: st ! The state
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the Coriolis parameter is set
  type(time_type) :: t_post ! The time of the posts, the end of the first output interval
  real, allocatable :: rvxu0(:,:,:), rvxv0(:,:,:) ! The vortex force diagnostics without waves [L T-2 ~> m s-2]
  real, allocatable :: gKEu0(:,:,:) ! The zonal gradient of kinetic energy without waves [L T-2 ~> m s-2]
  real, allocatable :: exp_u(:,:,:), exp_v(:,:,:) ! The expected Stokes drift parts of the vortex force [m s-2]
  logical, allocatable :: wet_u(:,:), wet_v(:,:) ! True at the u or v points that are not land
  logical, allocatable :: near_u(:,:), near_v(:,:) ! True at the u or v points whose stencil has a land corner
  real :: err, scale ! The largest error and the scale of the accelerations [L T-2 ~> m s-2]
  real :: thr ! The tolerance of the identity, which is exact for Sadourny's energy scheme [nondim]
  logical :: identity ! True if the vortex force diagnostics have the form of the scheme
  character(len=27) :: note_u, note_v ! Notes for the checks that known bugs make fail
  integer :: i, j, k, i0, j0, ncid, ierr

  identity = (diag_scheme == 'SADOURNY75_ENERGY') .or. (diag_scheme == 'ARAKAWA_HSU90')
  call init_cor(fx, st, "cor_diags", ([character(len=60) :: 'CORIOLIS_SCHEME = '//trim(diag_scheme), &
                'NOSLIP = '//merge('True ', 'False', diag_no_slip)]))
  call check(error, associated(st%AD%gradKEu) .and. associated(st%AD%gradKEv), &
             more="the gradient of kinetic energy diagnostics are allocated")
  call check(error, associated(st%AD%rv_x_u) .and. associated(st%AD%rv_x_v), &
             more="the relative vorticity vortex force diagnostics are allocated")
  call check(error, associated(st%AD%diag_hu) .and. associated(st%AD%diag_hv), &
             more="the thickness diagnostics are allocated")
  call check(error, associated(st%AD%diag_hfrac_u) .and. associated(st%AD%diag_hfrac_v), &
             more="the thickness fraction diagnostics are allocated")
  call save_shared_grid(fx, gcopy)
  call set_test_fplane(fx, 0.0 * fx%US%T_to_s)
  call fill_fields(fx, st, 2, 2, 2)
  ! A land cell in the middle of the domain, with ocean on all sides, so that all four of its corners are
  ! land corners with flow along their ocean faces.
  i0 = fx%G%isc + 3 ; j0 = fx%G%jsc + 2
  call add_land_cell(fx, st, i0, j0)
  st%AD%diag_hu(:,:,:) = 20.0 * fx%GV%m_to_H ; st%AD%diag_hv(:,:,:) = 20.0 * fx%GV%m_to_H
  st%AD%diag_hfrac_u(:,:,:) = 0.5 ; st%AD%diag_hfrac_v(:,:,:) = 0.5

  ! A run without waves, before averaging is enabled so that nothing is posted.
  call run_cor(fx, st)
  rvxu0 = st%AD%rv_x_u ; rvxv0 = st%AD%rv_x_v ; gKEu0 = st%AD%gradKEu

  allocate(st%Waves)
  st%Waves%Stokes_VF = .true. ; st%Waves%Passive_Stokes_VF = .false.
  allocate(st%Waves%us_x(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(st%Waves%us_y(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
  st%Waves%us_x(:,:,:) = 0.3 * st%u(:,:,:) ; st%Waves%us_y(:,:,:) = 0.3 * st%v(:,:,:)
  t_post = set_time(post_secs)
  call enable_averaging(dt_s*fx%US%s_to_T, t_post, fx%diag)
  call run_cor(fx, st)
  call disable_averaging(fx%diag)

  ! With no planetary vorticity, the acceleration is the vortex force of the relative vorticity and the kinetic
  ! energy gradient, as the diagnostics give them, exactly for Sadourny's energy scheme.
  thr = merge(0.0, 1.0e-12, diag_scheme == 'SADOURNY75_ENERGY')
  err = 0.0 ; scale = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do I=fx%G%IscB,fx%G%IecB
    err = max(err, abs(st%CAu(I,j,k) - (st%AD%gradKEu(I,j,k) + st%AD%rv_x_v(I,j,k))))
    scale = max(scale, abs(st%CAu(I,j,k)))
  enddo ; enddo ; enddo
  if (identity) then
    call check_real(error, err / max(scale, tiny(scale)), 0.0, thr=thr, &
                    more="CAu is the sum of gradKEu and rv_x_v when f = 0")
  else
    call check(error, err / max(scale, tiny(scale)) > 1.0e-3, &
               more="with "//trim(diag_scheme)//", CAu is not the sum of gradKEu and rv_x_v when f = 0")
  endif
  err = 0.0 ; scale = 0.0
  do k=1,fx%GV%ke ; do J=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
    err = max(err, abs(st%CAv(i,J,k) - (st%AD%gradKEv(i,J,k) + st%AD%rv_x_u(i,J,k))))
    scale = max(scale, abs(st%CAv(i,J,k)))
  enddo ; enddo ; enddo
  if (identity) then
    call check_real(error, err / max(scale, tiny(scale)), 0.0, thr=thr, &
                    more="CAv is the sum of gradKEv and rv_x_u when f = 0")
  else
    call check(error, err / max(scale, tiny(scale)) > 1.0e-3, &
               more="with "//trim(diag_scheme)//", CAv is not the sum of gradKEv and rv_x_u when f = 0")
  endif
  call check(error, maxval(abs(st%AD%gradKEu)) > 0.0, more="the zonal kinetic energy gradient is not zero")
  call check(error, maxval(abs(st%AD%gradKEv)) > 0.0, more="the meridional kinetic energy gradient is not zero")
  call check(error, maxval(abs(st%AD%rv_x_u)) > 0.0, more="the meridional vortex force is not zero")
  call check(error, maxval(abs(st%AD%rv_x_v)) > 0.0, more="the zonal vortex force is not zero")

  ! The Stokes drift of 0.3 times the velocities leaves 0.7 times the vorticity, and the vortex force diagnostics
  ! are linear in it, whereas the gradient of kinetic energy does not depend on the Stokes drift.
  err = 0.0 ; scale = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do I=fx%G%IscB,fx%G%IecB
    err = max(err, abs(st%AD%rv_x_v(I,j,k) - 0.7*rvxv0(I,j,k)))
    scale = max(scale, abs(0.7*rvxv0(I,j,k)))
  enddo ; enddo ; enddo
  call check_real(error, err / max(scale, tiny(scale)), 0.0, thr=1.0e-14, &
                  more="rv_x_v with the Stokes drift is 0.7 times its value without")
  err = 0.0 ; scale = 0.0
  do k=1,fx%GV%ke ; do J=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
    err = max(err, abs(st%AD%rv_x_u(i,J,k) - 0.7*rvxu0(i,J,k)))
    scale = max(scale, abs(0.7*rvxu0(i,J,k)))
  enddo ; enddo ; enddo
  call check_real(error, err / max(scale, tiny(scale)), 0.0, thr=1.0e-14, &
                  more="rv_x_u with the Stokes drift is 0.7 times its value without")
  err = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do I=fx%G%IscB,fx%G%IecB
    err = max(err, abs(st%AD%gradKEu(I,j,k) - gKEu0(I,j,k)))
  enddo ; enddo ; enddo
  call check_real(error, err, 0.0, thr=0.0, more="gradKEu does not change with the Stokes drift")

  ! The diagnostics of the Stokes drift part of the vortex force use the stencil of Sadourny's energy scheme, so for
  ! that scheme they must be the change of the vortex force diagnostics that the Stokes drift makes, which uses the
  ! vorticity of the momentum equations.  They are compared at the points that are not land, in MKS units, to the
  ! round-off of the single precision of the file.
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  if (diag_scheme == 'SADOURNY75_ENERGY') then
    allocate(exp_u(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,fx%GV%ke), wet_u(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec))
    allocate(near_u(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec))
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do I=fx%G%IscB,fx%G%IecB
      exp_u(I,j,k) = (st%AD%rv_x_v(I,j,k) - rvxv0(I,j,k)) * fx%US%L_T2_to_m_s2
    enddo ; enddo ; enddo
    do j=fx%G%jsc,fx%G%jec ; do I=fx%G%IscB,fx%G%IecB
      wet_u(I,j) = (fx%G%mask2dCu(I,j) > 0.0)
      near_u(I,j) = is_corner(fx, I, j, i0, j0) .or. is_corner(fx, I, j-1, i0, j0)
    enddo ; enddo
    allocate(exp_v(fx%G%isc:fx%G%iec,fx%G%JscB:fx%G%JecB,fx%GV%ke), wet_v(fx%G%isc:fx%G%iec,fx%G%JscB:fx%G%JecB))
    allocate(near_v(fx%G%isc:fx%G%iec,fx%G%JscB:fx%G%JecB))
    do k=1,fx%GV%ke ; do J=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
      exp_v(i,J,k) = (st%AD%rv_x_u(i,J,k) - rvxu0(i,J,k)) * fx%US%L_T2_to_m_s2
    enddo ; enddo ; enddo
    do J=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
      wet_v(i,J) = (fx%G%mask2dCv(i,J) > 0.0)
      near_v(i,J) = is_corner(fx, i, J, i0, j0) .or. is_corner(fx, i-1, J, i0, j0)
    enddo ; enddo
    ! With the free-slip condition, the vorticity of the momentum equations is zero at land corners, but the
    ! diagnostics use twice the vorticity of the Stokes drift there, the factor of the no-slip condition
    ! (#185).  This does not show on the walls, where the vorticity multiplies the transports through the
    ! walls, which are zero.  CAv_Stokes also has the wrong sign everywhere: it is +qS*uh, where the meridional
    ! vortex force is -q*uh (#186).  Neither bug changes the accelerations of the model.
    note_u = merge(' (bug #185)', '           ', .not.diag_no_slip)
    note_v = merge(' (bugs #185, #186)', ' (bug #186)       ', .not.diag_no_slip)
    ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
    call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
    if (ierr == nf90_noerr) then
      call check_stokes_file(error, ncid, "CAu_Stokes", exp_u, wet_u .and. .not.near_u, "away from land corners")
      call check_stokes_file(error, ncid, "CAu_Stokes", exp_u, wet_u .and. near_u, &
                             "next to land corners"//trim(note_u))
      call check_stokes_file(error, ncid, "CAv_Stokes", exp_v, wet_v .and. .not.near_v, &
                             "away from land corners (bug #186)")
      call check_stokes_file(error, ncid, "CAv_Stokes", exp_v, wet_v .and. near_v, &
                             "next to land corners"//trim(note_v))
      ierr = nf90_close(ncid)
    endif
    deallocate(exp_u, exp_v, wet_u, wet_v, near_u, near_v)
  endif
  call remove_file("unit_test_diags.nc")

  deallocate(st%Waves)
  deallocate(rvxu0, rvxv0, gKEu0)
  call restore_shared_grid(fx, gcopy)
  ! CoriolisAdv_end does not free the acceleration diagnostics that CoriolisAdv_init allocates.
  deallocate(st%AD%gradKEu, st%AD%gradKEv, st%AD%rv_x_u, st%AD%rv_x_v)
  deallocate(st%AD%diag_hu, st%AD%diag_hv, st%AD%diag_hfrac_u, st%AD%diag_hfrac_v)
  call CoriolisAdv_end(st%CS)
  call test_fixture_end(fx)
end subroutine test_diags

!> Check that a diagnostic of the Stokes drift part of the vortex force in the output file has the expected values
!! at the selected points, to within 1e-6 of the largest expected value, as the file has single precision values.
subroutine check_stokes_file(error, ncid, name, expected, sel, where_text)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: name !< The name of the diagnostic
  real,             intent(in) :: expected(:,:,:) !< The expected values at the computational points [m s-2]
  logical,          intent(in) :: sel(:,:) !< True at the points that are compared
  character(len=*), intent(in) :: where_text !< A description of the points that are compared
  ! Local variables
  real, allocatable :: vals(:) ! The values in the file, in the order of the file [m s-2]
  real :: err, scale ! The largest difference and the largest expected value [m s-2]
  integer :: n ! The number of values in the file
  integer :: ni, nj, nk ! The numbers of points of the field in each direction
  integer :: m ! The number of values that are compared
  integer :: i, j, k

  ni = size(expected, 1) ; nj = size(expected, 2) ; nk = size(expected, 3)
  call read_var(ncid, name, vals, n)
  call check(error, n == ni*nj*nk, more=trim(name)//" is in the file with a value at every computational point")
  if (n /= ni*nj*nk) return
  err = 0.0 ; scale = 0.0 ; m = 0
  do k=1,nk ; do j=1,nj ; do i=1,ni
    if (sel(i,j)) then
      err = max(err, abs(vals(i + ni*(j-1) + ni*nj*(k-1)) - expected(i,j,k)))
      scale = max(scale, abs(expected(i,j,k)))
      m = m + 1
    endif
  enddo ; enddo ; enddo
  call check(error, m > 0, more="there are points of "//trim(name)//" "//trim(where_text))
  call check_real(error, err / max(scale, tiny(scale)), 0.0, thr=1.0e-6, &
                  more=trim(name)//" is the Stokes drift part of the vortex force "//trim(where_text))
end subroutine check_stokes_file

end module MOM_CoriolisAdv_diags_tests
