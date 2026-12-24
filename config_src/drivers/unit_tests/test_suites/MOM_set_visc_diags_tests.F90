! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the bottom and surface boundary layer viscosities, and of the bottom drag with both
!! LINEAR_DRAG and DRAG_AS_BODY_FORCE.
!!
!! The driver that runs the diagnostics test requests all of the diagnostics that set_visc_init registers.  FMS stops
!! a program that registers a requested diagnostic twice, so the module is initialized once.  The test checks that all
!! of the ids are registered, that the results do not depend on whether the diagnostics are requested, by turning the
!! ids off for a second run, and reads the values that the first run posted back from the diagnostic file.  These are
!! compared with the arrays of the first run converted to MKS units, and the mean speed in the bottom boundary layer
!! (bbl_u and bbl_v) with its closed form.  A rescaled driver runs the same test, so that a missing or wrong
!! conversion factor of a diagnostic changes the values in the file.
!!
!! The state makes every field nonzero and different from point to point.  With the global indices i and j counted
!! from 1, the bottom depth is 2000 m + 400 m (j-1) + 600 m |mod(i-1, 6) - 3|, which with CHANNEL_DRAG and a shelf
!! break depth below all of these depths gives a Rayleigh drag at both u- and v-points.  Each of the 5 layers of a
!! column is 100 m + 3 m mod(i-1, 6) + 5 m (j-1) thick, the velocity is (0.2, 0.1) m s-1 in every layer, DRAG_BG_VEL
!! is 0.05 m s-1, and a wind stress of (9, 7) Pa deepens the viscous mixed layer past its first layer.  As the velocity
!! is uniform, the velocities that are interpolated to the other points are the same, and the thickness weighted mean
!! speed in the bottom boundary layer is sqrt(0.2**2 + 0.1**2 + 0.05**2) = 0.2291 m s-1 at every open point.  The
!! diagnostics bbl_u and bbl_v are described as "BBL mean u current" and "BBL mean v current", but they hold this
!! mean speed, which includes both velocity components and DRAG_BG_VEL (see #304).
module MOM_set_visc_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : check_var, post_secs, missing
use MOM_set_visc_tests, only : sv_state, sv_setup, sv_finish, set_flow, set_strat, run_bbl, run_ml
use MOM_set_visc_tests, only : set_forces, end_forces
use MOM_test_fixture, only : test_fixture_type, shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real, check_real_array, remove_file
use MOM_time_manager, only : set_time
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_lindrag_tests

real, parameter :: avg_s = 900.0 !< The averaging interval [s]
real, parameter :: cdrag = 0.003 !< The default quadratic drag coefficient [nondim]
real, parameter :: kv_min = 1.0e-4 !< The background viscosity KV, which is the default KV_BBL_MIN [m2 s-1]

contains

!> Collect the test of the boundary layer diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("boundary layer diagnostics", test_diags) ]
end subroutine collect_tests

!> Collect the test of the bottom drag with both LINEAR_DRAG and DRAG_AS_BODY_FORCE, which fails on purpose until
!! #304 is fixed
subroutine collect_lindrag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("linear drag as a body force", test_linear_body_force) ]
end subroutine collect_lindrag_tests

!> The values of a field on the computational domain of its staggering times a conversion factor, with the missing
!! value where the mask of the grid is zero, in the order of the diagnostic in the output file
function expected(a, mask, conv) result(e)
  real, intent(in) :: a(:,:,:)  !< The field on the computational domain, in arbitrary units [A ~> a]
  real, intent(in) :: mask(:,:) !< The mask of the grid at the same points [nondim]
  real, intent(in) :: conv      !< The factor that converts the field to MKS units [a A-1 ~> 1]
  real :: e(size(a,1), size(a,2), size(a,3)) !< The expected values in MKS units [a]
  integer :: k ! A layer index

  do k=1,size(a,3)
    where (mask(:,:) > 0.0)
      e(:,:,k) = conv * a(:,:,k)
    elsewhere
      e(:,:,k) = missing
    endwhere
  enddo
end function expected

!> Run the calculation of the bottom and surface boundary layers twice, with the diagnostics that are requested and
!! without them, and compare the results, which have to be bitwise identical, nonzero and different from point to
!! point.  Then read the diagnostics that the first run posted back from the output file and compare them with the
!! results of the first run in MKS units, or with the closed form of the mean speed in the bottom boundary layer.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  type(shared_grid_copy) :: grid_copy ! A copy of the shared grid, whose bottom depth is changed
  real, allocatable :: t1(:,:), k1(:,:), t2(:,:), k2(:,:), r1(:,:,:), r2(:,:,:), m1(:,:), m2(:,:) ! The results of
        ! the first run: the thicknesses [Z ~> m] and viscosities [H Z T-1 ~> m2 s-1] at u- and v-points, the
        ! Rayleigh drag [H T-1 ~> m s-1] and the number of layers of the mixed layers [nondim]
  real, allocatable :: spd_u(:,:,:), spd_v(:,:,:) ! The expected mean speed in the bottom boundary layer at the
        ! u- and v-points of the computational domain [L T-1 ~> m s-1]
  real :: speed ! The mean speed in the bottom boundary layer [m s-1]
  integer :: ipass ! The pass number
  integer :: i, j, ig, jg, is, ie, js, je, IsB, IeB, JsB, JeB ! Indices and loop bounds
  integer :: ncid, ierr ! A netCDF file id and error code

  call sv_setup(fx, st, "sv_diags", [character(len=60) :: 'CHANNEL_DRAG = True', 'DYNAMIC_VISCOUS_ML = True', &
                'BULK_RI_ML_VISC = 1.0', 'CHANNEL_DRAG_SHELFBREAK_DEPTH = 20000.0', 'DRAG_BG_VEL = 0.05'])
  call check(error, all([st%CS%id_bbl_thick_u, st%CS%id_kv_bbl_u, st%CS%id_bbl_u, st%CS%id_bbl_thick_v, &
             st%CS%id_kv_bbl_v, st%CS%id_bbl_v, st%CS%id_Ray_u, st%CS%id_Ray_v, st%CS%id_nkml_visc_u, &
             st%CS%id_nkml_visc_v] > 0), .true., more="all of the diagnostics are registered")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  IsB = fx%G%IscB ; IeB = fx%G%IecB ; JsB = fx%G%JscB ; JeB = fx%G%JecB

  ! A bottom depth and layer thicknesses that vary in both directions, which are periodic in x
  call save_shared_grid(fx, grid_copy)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    ig = i + fx%G%idg_offset - fx%G%isg ; jg = j + fx%G%jdg_offset - fx%G%jsg
    fx%G%bathyT(i,j) = (2000.0 + (400.0*real(jg) + 600.0*real(abs(modulo(ig,6) - 3)))) * fx%US%m_to_Z
    st%h(i,j,:) = (100.0 + (3.0*real(modulo(ig,6)) + 5.0*real(jg))) * fx%GV%m_to_H
  enddo ; enddo
  call set_strat(fx, st, 0.5)
  call set_flow(fx, st, 0.2, 0.1)
  call set_forces(fx, st, 9.0, 7.0, 0.05)
  do ipass=1,2
    if (ipass == 2) then
      st%CS%id_bbl_thick_u = -1 ; st%CS%id_kv_bbl_u = -1 ; st%CS%id_bbl_u = -1
      st%CS%id_bbl_thick_v = -1 ; st%CS%id_kv_bbl_v = -1 ; st%CS%id_bbl_v = -1
      st%CS%id_Ray_u = -1 ; st%CS%id_Ray_v = -1 ; st%CS%id_nkml_visc_u = -1 ; st%CS%id_nkml_visc_v = -1
    endif
    ! The values are posted at the end of the first output interval of the diag_table, so that they are written.
    call enable_averaging(avg_s, set_time(post_secs), fx%diag)
    call run_bbl(fx, st)
    call run_ml(fx, st)
    call disable_averaging(fx%diag)
    if (ipass == 1) then
      allocate(t1, source=st%visc%bbl_thick_u) ; allocate(k1, source=st%visc%Kv_bbl_u)
      allocate(t2, source=st%visc%bbl_thick_v) ; allocate(k2, source=st%visc%Kv_bbl_v)
      allocate(r1, source=st%visc%Ray_u) ; allocate(r2, source=st%visc%Ray_v)
      allocate(m1, source=st%visc%nkml_visc_u) ; allocate(m2, source=st%visc%nkml_visc_v)
    endif
  enddo
  call restore_shared_grid(fx, grid_copy)
  call end_forces(st)

  call check_real(error, maxval(abs(st%visc%bbl_thick_u - t1)), 0.0, thr=0.0, more="u thickness is unchanged")
  call check_real(error, maxval(abs(st%visc%Kv_bbl_u - k1)), 0.0, thr=0.0, more="u viscosity is unchanged")
  call check_real(error, maxval(abs(st%visc%bbl_thick_v - t2)), 0.0, thr=0.0, more="v thickness is unchanged")
  call check_real(error, maxval(abs(st%visc%Kv_bbl_v - k2)), 0.0, thr=0.0, more="v viscosity is unchanged")
  call check_real(error, maxval(abs(st%visc%Ray_u - r1)), 0.0, thr=0.0, more="u Rayleigh drag is unchanged")
  call check_real(error, maxval(abs(st%visc%Ray_v - r2)), 0.0, thr=0.0, more="v Rayleigh drag is unchanged")
  call check_real(error, maxval(abs(st%visc%nkml_visc_u - m1)), 0.0, thr=0.0, more="u mixed layer is unchanged")
  call check_real(error, maxval(abs(st%visc%nkml_visc_v - m2)), 0.0, thr=0.0, more="v mixed layer is unchanged")

  ! The fields differ from point to point at the open points of the computational domain, which are all of the u-points
  ! and the v-points between the walls, and the viscous mixed layers are deeper than their first layer.
  call check(error, minval(t1(IsB:IeB,js:je)) > 0.0 .and. maxval(t1(IsB:IeB,js:je)) > minval(t1(IsB:IeB,js:je)), &
             .true., more="u thicknesses are positive and vary")
  call check(error, minval(t2(is:ie,JsB+1:JeB-1)) > 0.0 .and. &
             maxval(t2(is:ie,JsB+1:JeB-1)) > minval(t2(is:ie,JsB+1:JeB-1)), .true., &
             more="v thicknesses are positive and vary")
  call check(error, minval(k1(IsB:IeB,js:je)) > 0.0 .and. maxval(k1(IsB:IeB,js:je)) > minval(k1(IsB:IeB,js:je)), &
             .true., more="u viscosities are positive and vary")
  call check(error, minval(k2(is:ie,JsB+1:JeB-1)) > 0.0 .and. &
             maxval(k2(is:ie,JsB+1:JeB-1)) > minval(k2(is:ie,JsB+1:JeB-1)), .true., &
             more="v viscosities are positive and vary")
  call check(error, maxval(r1(IsB:IeB,js:je,:)) > 0.0 .and. maxval(r1(IsB:IeB,js:je,:)) > &
             minval(r1(IsB:IeB,js:je,:), mask=r1(IsB:IeB,js:je,:) > 0.0), .true., &
             more="u Rayleigh drags are nonzero and vary")
  call check(error, maxval(r2(is:ie,JsB+1:JeB-1,:)) > 0.0 .and. maxval(r2(is:ie,JsB+1:JeB-1,:)) > &
             minval(r2(is:ie,JsB+1:JeB-1,:), mask=r2(is:ie,JsB+1:JeB-1,:) > 0.0), .true., &
             more="v Rayleigh drags are nonzero and vary")
  call check(error, maxval(m1(IsB:IeB,js:je)) > 1.0 .and. minval(m1(IsB:IeB,js:je)) < maxval(m1(IsB:IeB,js:je)), &
             .true., more="u viscous mixed layers are deeper than one layer at some points and vary")
  call check(error, maxval(m2(is:ie,JsB+1:JeB-1)) > 1.0 .and. &
             minval(m2(is:ie,JsB+1:JeB-1)) < maxval(m2(is:ie,JsB+1:JeB-1)), .true., &
             more="v viscous mixed layers are deeper than one layer at some points and vary")

  ! The expected mean speed in the bottom boundary layer, in the units of the model, as for the other fields
  speed = sqrt(0.2**2 + 0.1**2 + 0.05**2)
  call check_real(error, speed, 0.2291, thr=1.0e-4, more="the closed form of the mean speed")
  allocate(spd_u(IsB:IeB,js:je,1), source=speed * fx%US%m_s_to_L_T)
  allocate(spd_v(is:ie,JsB:JeB,1), source=speed * fx%US%m_s_to_L_T)

  ! Close the diagnostics, which writes them to the output file, and read them back.
  call diag_mediator_end(set_time(post_secs), fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call check_var(error, ncid, "bbl_thick_u", &
                   expected(spread(t1(IsB:IeB,js:je), 3, 1), fx%G%mask2dCu(IsB:IeB,js:je), fx%US%Z_to_m))
    call check_var(error, ncid, "bbl_thick_v", &
                   expected(spread(t2(is:ie,JsB:JeB), 3, 1), fx%G%mask2dCv(is:ie,JsB:JeB), fx%US%Z_to_m))
    call check_var(error, ncid, "kv_bbl_u", &
                   expected(spread(k1(IsB:IeB,js:je), 3, 1), fx%G%mask2dCu(IsB:IeB,js:je), fx%GV%HZ_T_to_m2_s))
    call check_var(error, ncid, "kv_bbl_v", &
                   expected(spread(k2(is:ie,JsB:JeB), 3, 1), fx%G%mask2dCv(is:ie,JsB:JeB), fx%GV%HZ_T_to_m2_s))
    call check_var(error, ncid, "bbl_u", expected(spd_u, fx%G%mask2dCu(IsB:IeB,js:je), fx%US%L_T_to_m_s))
    call check_var(error, ncid, "bbl_v", expected(spd_v, fx%G%mask2dCv(is:ie,JsB:JeB), fx%US%L_T_to_m_s))
    call check_var(error, ncid, "Rayleigh_u", &
                   expected(r1(IsB:IeB,js:je,:), fx%G%mask2dCu(IsB:IeB,js:je), fx%GV%H_to_m*fx%US%s_to_T))
    call check_var(error, ncid, "Rayleigh_v", &
                   expected(r2(is:ie,JsB:JeB,:), fx%G%mask2dCv(is:ie,JsB:JeB), fx%GV%H_to_m*fx%US%s_to_T))
    call check_var(error, ncid, "nkml_visc_u", &
                   expected(spread(m1(IsB:IeB,js:je), 3, 1), fx%G%mask2dCu(IsB:IeB,js:je), 1.0))
    call check_var(error, ncid, "nkml_visc_v", &
                   expected(spread(m2(is:ie,JsB:JeB), 3, 1), fx%G%mask2dCv(is:ie,JsB:JeB), 1.0))
    ierr = nf90_close(ncid)
  endif
  call remove_file("unit_test_diags.nc")
  call sv_finish(fx, st)
end subroutine test_diags

!> With LINEAR_DRAG the drag law is cdrag DRAG_BG_VEL u, and with DRAG_AS_BODY_FORCE the drag is a Rayleigh drag
!! velocity over the bottom HBBL, with the viscosity left at KV_BBL_MIN.  With both, the Rayleigh drag velocities of the
!! layers should add up to cdrag DRAG_BG_VEL = 3e-4 m s-1, shared in proportion to the thickness of each layer in the
!! bottom 150 m, 100 m of the bottom layer and 50 m of the one above, so 2e-4 and 1e-4 m s-1, whatever the flow is.
!! The velocity magnitude that is used for the body force is only accumulated for a quadratic drag, so the Rayleigh
!! drag is zero and there is no bottom drag at all (#304).  The checks of the Rayleigh drag fail on
!! purpose until that is fixed.  For the same reason the diagnostics bbl_u and bbl_v are zero with LINEAR_DRAG,
!! whatever the flow is; what they should hold then is not documented, so that is not checked here.
subroutine test_linear_body_force(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(sv_state), target :: st ! The state of the test
  real, parameter :: ubg = 0.1 ! The background velocity, DRAG_BG_VEL [m s-1]
  real :: ray(5) ! The expected Rayleigh drag velocity in each layer, from the top [m s-1]
  real :: ray_min(5), ray_max(5) ! The smallest and largest Rayleigh drag velocities in each layer over the open
                                 ! points of a staggering [m s-1]
  real :: conv ! The factor that converts the Rayleigh drag to MKS units [m s-1 H-1 T ~> 1]
  integer :: k, is, ie, js, je, IsB, IeB, JsB, JeB ! A layer index and loop bounds

  call sv_setup(fx, st, "sv_lin_body", [character(len=60) :: 'LINEAR_DRAG = True', 'DRAG_AS_BODY_FORCE = True', &
                'DRAG_BG_VEL = 0.1'])
  call check(error, allocated(st%visc%Ray_u) .and. allocated(st%visc%Ray_v), .true., &
      more="the Rayleigh drag is allocated")
  if (allocated(error)) then
    call sv_finish(fx, st) ; return
  endif
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  IsB = fx%G%IscB ; IeB = fx%G%IecB ; JsB = fx%G%JscB ; JeB = fx%G%JecB
  call set_flow(fx, st, 0.2, 0.1)
  call run_bbl(fx, st)
  ray(:) = 0.0 ; ray(5) = cdrag * ubg * (100.0 / 150.0) ; ray(4) = cdrag * ubg * (50.0 / 150.0)
  call check_real(error, sum(ray), cdrag * ubg, thr=1.0e-15, more="the expected drag velocities add up to Cd U_bg")
  conv = fx%GV%H_to_m * fx%US%s_to_T

  ! The u-points are all open, and the v-points on the walls to the south and north are closed.
  call check_real(error, maxval(abs(fx%US%Z_to_m * st%visc%bbl_thick_u(IsB:IeB,js:je) - 150.0)), 0.0, thr=1.0e-9, &
                  more="the drag layer at every u-point is HBBL thick")
  call check_real(error, maxval(abs(fx%US%Z_to_m * st%visc%bbl_thick_v(is:ie,JsB+1:JeB-1) - 150.0)), 0.0, &
                  thr=1.0e-9, more="the drag layer at every open v-point is HBBL thick")
  call check_real(error, maxval(abs(fx%GV%HZ_T_to_m2_s * st%visc%Kv_bbl_u(IsB:IeB,js:je) - kv_min)), 0.0, &
                  thr=1.0e-15, more="the viscosity at every u-point is KV_BBL_MIN")
  call check_real(error, maxval(abs(fx%GV%HZ_T_to_m2_s * st%visc%Kv_bbl_v(is:ie,JsB+1:JeB-1) - kv_min)), 0.0, &
                  thr=1.0e-15, more="the viscosity at every open v-point is KV_BBL_MIN")
  do k=1,5
    ray_min(k) = conv * minval(st%visc%Ray_u(IsB:IeB,js:je,k))
    ray_max(k) = conv * maxval(st%visc%Ray_u(IsB:IeB,js:je,k))
  enddo
  call check_real_array(error, ray_min, ray, thr=1.0e-12, &
                        more="smallest Rayleigh drag at the u-points in each layer (#304)")
  call check_real_array(error, ray_max, ray, thr=1.0e-12, &
                        more="largest Rayleigh drag at the u-points in each layer (#304)")
  do k=1,5
    ray_min(k) = conv * minval(st%visc%Ray_v(is:ie,JsB+1:JeB-1,k))
    ray_max(k) = conv * maxval(st%visc%Ray_v(is:ie,JsB+1:JeB-1,k))
  enddo
  call check_real_array(error, ray_min, ray, thr=1.0e-12, &
                        more="smallest Rayleigh drag at the open v-points in each layer (#304)")
  call check_real_array(error, ray_max, ray, thr=1.0e-12, &
                        more="largest Rayleigh drag at the open v-points in each layer (#304)")
  call sv_finish(fx, st)
end subroutine test_linear_body_force

end module MOM_set_visc_diags_tests
