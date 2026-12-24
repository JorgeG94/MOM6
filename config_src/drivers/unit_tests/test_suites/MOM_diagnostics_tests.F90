! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the parts of the MOM_diagnostics module that do not depend on the values of the diagnostics: the
!! search that finds the position of a density in the list of the target densities of the layers, the diagnosed
!! time derivatives, and the arrays that the module allocates for the diagnostics that are requested and releases
!! when it is shut down.
!!
!! The tests in collect_tests need no diagnostics to be requested.  The tests in collect_end_tests and
!! collect_end_leak_tests are run by drivers that request every diagnostic that makes the module allocate an
!! array.  FMS stops a program that registers a requested diagnostic twice, so each of these drivers has a single
!! test, which initializes the module once.  The diagnostics themselves are tested in MOM_diagnostics_diags_tests.
module MOM_diagnostics_tests

use MOM_diag_mediator, only : diag_grid_storage
use MOM_diagnostics, only : diagnostics_CS, MOM_diagnostics_init, MOM_diagnostics_end, register_time_deriv
use MOM_diagnostics, only : calculate_diagnostic_fields, find_weights
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_variables, only : thermo_var_ptrs, ocean_internal_state, accel_diag_ptrs, cont_diag_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

#include <MOM_memory.h>

public :: collect_tests, collect_end_tests, collect_end_leak_tests

!> The number of arrays in the accel_diag_ptrs and cont_diag_ptrs types that set_dependent_diagnostics can allocate
integer, parameter :: n_dep = 27
!> The length of the names of those arrays
integer, parameter :: len_dep = 16

contains

!> Collect the tests of the diagnostics that need no requested diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("find_weights brackets a density", test_find_weights), &
    new_unittest("find_weights limits", test_find_weights_limits), &
    new_unittest("time derivatives", test_time_derivs), &
    new_unittest("nothing is allocated without diagnostics", test_no_diagnostics) ]
end subroutine collect_tests

!> Collect the test of the arrays that the module allocates for the requested diagnostics and releases at the
!! end, which needs a driver that requests every diagnostic that makes the module allocate an array.
subroutine collect_end_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("arrays of the requested diagnostics are released at the end", test_end_releases) ]
end subroutine collect_end_tests

!> Collect the test of the GL90 and thickness arrays that the module allocates for the requested diagnostics,
!! which fails today (#234) and so has a driver of its own.
subroutine collect_end_leak_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("GL90 and thickness arrays are released at the end", test_end_releases_gl90_hu) ]
end subroutine collect_end_leak_tests

!> Check that find_weights returns the bracketing position and the weights of linear interpolation between the
!! two target densities that bracket a density, whatever the first guess for the position is.
!!
!! The expected weights are found by a direct search from the top of the list.  The list of densities is not
!! uniform, so that a bug in the bisection that makes it assume a uniform spacing would be seen.  Every first guess
!! is used, including ones that are outside of the list, which have to be reset.
subroutine test_find_weights(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: nz = 9 ! The number of target densities
  real :: Rlist(nz) ! The target densities [kg m-3]
  real :: R_in      ! The density to place in the list [kg m-3]
  real :: wt, wt_p  ! The weights of the elements k and k+1 of the list [nondim]
  real :: wt_exp    ! The expected weight of the element k [nondim]
  real :: wt_p_exp  ! The expected weight of the element k+1 [nondim]
  integer :: k, k0, m, n_bad_k, n_bad_wt, n_bad_wt_p ! Indices and counts of failures
  integer :: k_exp ! The expected bracketing element of the list [nondim]

  Rlist = [1020.0, 1021.0, 1022.5, 1022.6, 1024.0, 1027.0, 1027.5, 1030.0, 1035.0]
  n_bad_k = 0 ; n_bad_wt = 0 ; n_bad_wt_p = 0
  ! Test densities that are strictly inside the list, including ones that are a fraction of the way between
  ! entries and one that is exactly on an entry.
  do m=0,48
    R_in = 1020.05 + 0.3125 * real(m)
    if (m == 48) R_in = Rlist(5)
    do k0=-1,nz+2
      k = k0
      call find_weights(Rlist, R_in, k, nz, wt, wt_p)
      k_exp = 1
      do while ((k_exp < nz-1) .and. (R_in >= Rlist(k_exp+1))) ; k_exp = k_exp + 1 ; enddo
      ! Both weights are found directly from the distances to the two ends of the interval, not one from the
      ! other, so a wrong weight of the upper element would be seen even though it would still sum to 1 with a
      ! wrong weight of the lower element.
      wt_exp = (Rlist(k_exp+1) - R_in) / (Rlist(k_exp+1) - Rlist(k_exp))
      wt_p_exp = (R_in - Rlist(k_exp)) / (Rlist(k_exp+1) - Rlist(k_exp))
      if (k /= k_exp) n_bad_k = n_bad_k + 1
      if (abs(wt - wt_exp) > 1.0e-12) n_bad_wt = n_bad_wt + 1
      if (abs(wt_p - wt_p_exp) > 1.0e-12) n_bad_wt_p = n_bad_wt_p + 1
    enddo
  enddo
  call check(error, n_bad_k, 0, more="position of the density in the list is the bracketing element")
  call check(error, n_bad_wt, 0, more="weight of the lower element is the linear interpolation weight")
  call check(error, n_bad_wt_p, 0, more="weight of the upper element is the linear interpolation weight")

  ! A density that is exactly on an element is entirely in that element
  k = 3
  call find_weights(Rlist, Rlist(7), k, nz, wt, wt_p)
  call check(error, k, 7, more="a density on an element of the list is bracketed from that element")
  call check_real(error, wt, 1.0, more="a density on an element of the list has all of the weight on it")
  call check_real(error, wt_p, 0.0, more="a density on an element of the list has no weight on the next one")
end subroutine test_find_weights

!> Check find_weights for densities that are outside the range of the list, which is given all of its weight
!! on the nearest end.
!!
!! find_weights needs a list of at least two densities, which is not tested here.  With nz = 1, a first guess
!! outside of the list is reset to nz/2 = 0, so that Rlist(0), which is outside of the array, is read, and a
!! density at or above the only entry is placed on the element nz-1 = 0.  No caller uses a single target density.
subroutine test_find_weights_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: Rlist(5) ! The target densities [kg m-3]
  real :: wt, wt_p ! The weights of the elements k and k+1 of the list [nondim]
  integer :: k      ! The element of the list that brackets the density

  Rlist = [1020.0, 1022.0, 1024.0, 1026.0, 1028.0]
  k = 3
  call find_weights(Rlist, 1010.0, k, 5, wt, wt_p)
  call check(error, k, 1, more="a density that is lighter than the list is placed on the first element")
  call check_real(error, wt, 1.0, more="a density lighter than the list has all of its weight on the first element")
  call check_real(error, wt_p, 0.0, more="a density lighter than the list has no weight on the second element")
  k = 2
  call find_weights(Rlist, 1020.0, k, 5, wt, wt_p)
  call check(error, k, 1, more="a density that is equal to the lightest is placed on the first element")
  call check_real(error, wt, 1.0, more="a density equal to the lightest has all of its weight on it")
  k = 3
  call find_weights(Rlist, 1040.0, k, 5, wt, wt_p)
  call check(error, k, 4, more="a density that is denser than the list is placed on the last pair")
  call check_real(error, wt, 0.0, more="a density denser than the list has no weight on the next to last element")
  call check_real(error, wt_p, 1.0, more="a density denser than the list has all of its weight on the last element")
  k = 1
  call find_weights(Rlist, 1028.0, k, 5, wt, wt_p)
  call check(error, k, 4, more="a density equal to the densest is placed on the last pair")
  call check_real(error, wt_p, 1.0, more="a density equal to the densest has all of its weight on the last element")
  ! The weights between two entries, found from a first guess in the other direction
  k = 5
  call find_weights(Rlist, 1021.0, k, 5, wt, wt_p)
  call check(error, k, 1, more="a density in the first interval is found from a guess at the end")
  call check_real(error, wt, 0.5, more="the weight of the lower element at the middle of an interval")
  call check_real(error, wt_p, 0.5, more="the weight of the upper element at the middle of an interval")
end subroutine test_find_weights_limits

!> Check the time derivatives that are registered with the module.
!!
!! The derivative of a field that has been registered is the difference between its value and the value that it had
!! at the last call, divided by the time step.  The module calculates it over the computational domain extended by
!! one point to the west and south, so points further out in the halos are not changed.  A call with a zero time
!! step changes nothing, and a field that does not change has a zero derivative.
subroutine test_time_derivs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(diagnostics_CS) :: CS
  type(ocean_internal_state) :: MIS
  type(accel_diag_ptrs) :: ADp
  type(cont_diag_ptrs) :: CDp
  type(thermo_var_ptrs) :: tv
  type(diag_grid_storage) :: pre_sync
  real, dimension(:,:), pointer :: p_surf => NULL() ! No surface pressure
  real, allocatable, target :: u(:,:,:), v(:,:,:), h(:,:,:), uh(:,:,:), vh(:,:,:) ! The state [various]
  real, allocatable, target :: f3(:,:,:), d3(:,:,:), f2(:,:,:), d2(:,:,:) ! Registered fields and their derivatives
  real, allocatable, target :: f_x(:,:,:), d_x(:,:,:) ! A field registered too late and its derivative
  real, allocatable, target :: f_fill(:,:,:,:) ! Fields that fill the list of registered fields [A]
  real, allocatable, target :: d_fill(:,:,:,:) ! The derivatives of the fields that fill the list [A T-1 ~> a s-1]
  real, allocatable :: f3_old(:,:,:), f2_old(:,:,:) ! The fields at the previous call [A]
  real, allocatable :: want(:,:,:) ! The expected derivative [A T-1 ~> a s-1]
  real :: dt ! The time step [T ~> s]
  integer :: i, j, k, isd, ied, jsd, jed, nz, n
  integer :: is1, js1 ! The first points that are updated, one to the west and south of the computational domain
  integer :: n_bad    ! The number of derivatives that are wrong

  call test_fixture_init(fx, "diagnostics_derivs")
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  is1 = fx%G%isc-1 ; js1 = fx%G%jsc-1
  allocate(u(fx%G%IsdB:fx%G%IedB,jsd:jed,nz), source=0.0) ; allocate(uh, mold=u)
  allocate(v(isd:ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0) ; allocate(vh, mold=v)
  allocate(h(isd:ied,jsd:jed,nz), source=10.0*fx%GV%m_to_H)
  uh(:,:,:) = 0.0 ; vh(:,:,:) = 0.0
  MIS%u => u ; MIS%v => v ; MIS%h => h
  call MOM_diagnostics_init(MIS, ADp, CDp, fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, tv)

  ! A three-dimensional field on the grid of the tracers, with a halo, and a field with fewer layers
  allocate(f3(isd:ied,jsd:jed,nz), source=0.0) ; allocate(d3(isd:ied,jsd:jed,nz), source=-999.0)
  allocate(f2(isd:ied,jsd:jed,2), source=0.0) ; allocate(d2(isd:ied,jsd:jed,2), source=-999.0)
  do k=1,nz ; do j=jsd,jed ; do i=isd,ied
    f3(i,j,k) = 3.0 + 0.5*real(i) - 0.25*real(j) + 2.0*real(k)
  enddo ; enddo ; enddo
  do k=1,2 ; do j=jsd,jed ; do i=isd,ied
    f2(i,j,k) = 100.0 - real(i*j) + 7.0*real(k)
  enddo ; enddo ; enddo
  call register_time_deriv(lbound(f3), f3, d3, CS)
  call register_time_deriv(lbound(f2), f2, d2, CS)
  allocate(f3_old, source=f3) ; allocate(f2_old, source=f2)

  ! Change both fields and find the derivatives over 600 s.
  dt = 600.0 * fx%US%s_to_T
  do k=1,nz ; do j=jsd,jed ; do i=isd,ied
    f3(i,j,k) = f3(i,j,k) + (1.5*real(k) + 0.1*real(i) + 0.02*real(j))
  enddo ; enddo ; enddo
  f2(:,:,:) = 2.0 * f2(:,:,:)
  ! The fixture has no remapped diagnostic coordinates, so the grid storage holds none.  This is set
  ! here because the component has no default value, and an undefined count can crash the call.
  pre_sync%num_diag_coords = 0
  call calculate_diagnostic_fields(u, v, h, uh, vh, tv, ADp, CDp, p_surf, dt, pre_sync, fx%G, fx%GV, fx%US, CS)

  allocate(want, source=d3) ; want(:,:,:) = -999.0
  do k=1,nz ; do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    want(i,j,k) = (1.5*real(k) + 0.1*real(i) + 0.02*real(j)) / dt
  enddo ; enddo ; enddo
  ! The tolerance is set by the derivatives in the points that are updated, not by the sentinel outside of them.
  call check_real_array(error, pack(d3, .true.), pack(want, .true.), &
        thr=1.0e-12*maxval(abs(want(is1:fx%G%iec,js1:fx%G%jec,:))), &
        more="derivative of a registered field is its change over the time step, in the points that are updated")
  deallocate(want) ; allocate(want(isd:ied,jsd:jed,2)) ; want(:,:,:) = -999.0
  do k=1,2 ; do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
    want(i,j,k) = (f2(i,j,k) - f2_old(i,j,k)) / dt
  enddo ; enddo ; enddo
  call check_real_array(error, pack(d2, .true.), pack(want, .true.), &
        thr=1.0e-12*maxval(abs(want(is1:fx%G%iec,js1:fx%G%jec,:))), &
        more="derivative of a second registered field, with fewer layers")
  call check(error, d3(isd,jsd,1) == -999.0 .and. d3(ied,jed,nz) == -999.0 .and. d2(isd,jed,2) == -999.0, &
        more="points of the halo beyond the first are not changed")

  ! Calling again with the field unchanged gives a zero derivative, as the previous values were updated.
  call calculate_diagnostic_fields(u, v, h, uh, vh, tv, ADp, CDp, p_surf, dt, pre_sync, fx%G, fx%GV, fx%US, CS)
  call check_real(error, maxval(abs(d3(fx%G%isc-1:fx%G%iec,fx%G%jsc-1:fx%G%jec,:))), 0.0, &
                  more="derivative of an unchanged field is zero, so the previous value was updated")
  call check_real(error, maxval(abs(d2(fx%G%isc-1:fx%G%iec,fx%G%jsc-1:fx%G%jec,:))), 0.0, &
                  more="derivative of a second unchanged field is zero")

  ! A zero time step does not change the derivatives or the previous values.
  f3(:,:,:) = f3(:,:,:) + 1.0
  call calculate_diagnostic_fields(u, v, h, uh, vh, tv, ADp, CDp, p_surf, 0.0, pre_sync, fx%G, fx%GV, fx%US, CS)
  call check_real(error, maxval(abs(d3(fx%G%isc-1:fx%G%iec,fx%G%jsc-1:fx%G%jec,:))), 0.0, &
                  more="a zero time step leaves the derivative alone")
  call calculate_diagnostic_fields(u, v, h, uh, vh, tv, ADp, CDp, p_surf, dt, pre_sync, fx%G, fx%GV, fx%US, CS)
  call check_real(error, d3(fx%G%isc,fx%G%jsc,3), 1.0 / dt, more="the change over a call with a zero step is kept", &
                  thr=1.0e-12/dt)

  ! Only MAX_FIELDS_ derivatives can be registered, and the later ones are ignored with a warning.  The list is
  ! filled with single layer fields, each with its own derivative, and one more field is registered after that.
  ! All of the fields then change, and only the one that was registered after the list was full keeps its
  ! derivative unchanged, while the other derivatives are updated in the same call.
  allocate(f_fill(isd:ied,jsd:jed,1,3:MAX_FIELDS_), source=0.0)
  allocate(d_fill(isd:ied,jsd:jed,1,3:MAX_FIELDS_), source=-999.0)
  do n=3,MAX_FIELDS_
    f_fill(:,:,1,n) = real(n)
    call register_time_deriv([isd, jsd, 1], f_fill(:,:,:,n), d_fill(:,:,:,n), CS)
  enddo
  allocate(f_x(isd:ied,jsd:jed,nz), source=0.0) ; allocate(d_x(isd:ied,jsd:jed,nz), source=-999.0)
  call register_time_deriv(lbound(f_x), f_x, d_x, CS)
  f_x(:,:,:) = 1.0
  f3(:,:,:) = f3(:,:,:) + 2.0
  do n=3,MAX_FIELDS_ ; f_fill(:,:,1,n) = f_fill(:,:,1,n) + real(n) ; enddo
  call calculate_diagnostic_fields(u, v, h, uh, vh, tv, ADp, CDp, p_surf, dt, pre_sync, fx%G, fx%GV, fx%US, CS)
  call check_real(error, minval(d3(is1:fx%G%iec,js1:fx%G%jec,:)), 2.0 / dt, thr=1.0e-12, rel=.true., &
                  more="a registered field is updated in the call that ignores a field registered too late (min)")
  call check_real(error, maxval(d3(is1:fx%G%iec,js1:fx%G%jec,:)), 2.0 / dt, thr=1.0e-12, rel=.true., &
                  more="a registered field is updated in the call that ignores a field registered too late (max)")
  n_bad = 0
  do n=3,MAX_FIELDS_ ; do j=js1,fx%G%jec ; do i=is1,fx%G%iec
    if (abs(d_fill(i,j,1,n) - real(n) / dt) > 1.0e-12 * real(n) / dt) n_bad = n_bad + 1
  enddo ; enddo ; enddo
  call check(error, n_bad, 0, more="all of the fields up to the maximum number have their derivatives updated")
  call check_real(error, d_x(fx%G%isc,fx%G%jsc,3), -999.0, &
                  more="a derivative registered after the maximum number is ignored")
  call check(error, all(d_x(:,:,:) == -999.0), .true., &
             more="no point of a derivative registered after the maximum number is changed")

  call MOM_diagnostics_end(CS, ADp, CDp)
  call test_fixture_end(fx)
end subroutine test_time_derivs

!> Check that the module that is initialized without any diagnostics allocates none of the arrays that diagnostics
!! need, and that it can be shut down.
subroutine test_no_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(diagnostics_CS) :: CS
  type(ocean_internal_state) :: MIS
  type(accel_diag_ptrs) :: ADp
  type(cont_diag_ptrs) :: CDp
  type(thermo_var_ptrs) :: tv
  real, allocatable, target :: u(:,:,:), v(:,:,:), h(:,:,:) ! The state [various]
  logical :: assoc(n_dep) ! True for the arrays that are associated
  character(len=len_dep) :: names(n_dep) ! The names of the arrays

  call test_fixture_init(fx, "diagnostics_none")
  allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
  allocate(h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=10.0*fx%GV%m_to_H)
  MIS%u => u ; MIS%v => v ; MIS%h => h
  call MOM_diagnostics_init(MIS, ADp, CDp, fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, tv)
  call dependent_arrays(ADp, CDp, assoc, names)
  call check(error, count(assoc), 0, more="no diagnostic arrays are allocated if none are requested; allocated:"// &
             name_list(names, assoc))
  call MOM_diagnostics_end(CS, ADp, CDp)
  call test_fixture_end(fx)
end subroutine test_no_diagnostics

!> Check that every array that the module can allocate for the requested diagnostics is allocated by the
!! initialization, and that all of them other than the four that are tested in test_end_releases_gl90_hu are
!! released by MOM_diagnostics_end.
!!
!! The driver requests every diagnostic that makes set_dependent_diagnostics allocate an array, and tides are used
!! so that the diagnostics of the tides and of self-attraction and loading are registered.  The time derivatives
!! that the module keeps in its private control structure are not visible here.
subroutine test_end_releases(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(diagnostics_CS) :: CS
  type(ocean_internal_state) :: MIS
  type(accel_diag_ptrs) :: ADp
  type(cont_diag_ptrs) :: CDp
  type(thermo_var_ptrs) :: tv
  real, allocatable, target :: u(:,:,:), v(:,:,:), h(:,:,:) ! The state [various]
  logical :: assoc(n_dep) ! True for the arrays that are associated
  logical :: other(n_dep) ! True for the arrays other than those tested in test_end_releases_gl90_hu
  character(len=len_dep) :: names(n_dep) ! The names of the arrays

  call test_fixture_init(fx, "diagnostics_end", [character(len=60) :: 'TIDES = True'])
  allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
  allocate(h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=10.0*fx%GV%m_to_H)
  MIS%u => u ; MIS%v => v ; MIS%h => h
  call MOM_diagnostics_init(MIS, ADp, CDp, fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, tv)
  call dependent_arrays(ADp, CDp, assoc, names)
  other(:) = .not.in_list(names, (gl90_hu_names()))
  call check(error, count(.not.assoc), 0, &
             more="every array of the requested diagnostics is allocated; not allocated:"//name_list(names, .not.assoc))
  call MOM_diagnostics_end(CS, ADp, CDp)
  call dependent_arrays(ADp, CDp, assoc, names)
  call check(error, count(other .and. assoc), 0, &
             more="MOM_diagnostics_end releases the arrays of the requested diagnostics; still allocated:"// &
             name_list(names, other .and. assoc))
  call release_gl90_hu(ADp)
  call test_fixture_end(fx)
end subroutine test_end_releases

!> Check that the arrays of the GL90 viscous accelerations and of the thicknesses at the velocity points, which
!! set_dependent_diagnostics allocates for KE_visc_gl90, h_du_dt and h_dv_dt, are released by MOM_diagnostics_end.
!!
!! This fails today (#234): MOM_diagnostics_end deallocates the other arrays that
!! set_dependent_diagnostics allocates, but not ADp%du_dt_visc_gl90, ADp%dv_dt_visc_gl90, ADp%diag_hu or
!! ADp%diag_hv, and no other routine that ends a module releases them, so they are leaked.
!!
!! MOM_diagnostics_end also does not reset the number of registered time derivatives or the flag that the module
!! is initialized, so a second call with the same control structure would deallocate the previous values of the
!! time derivatives again.  Nothing calls it twice, and that would stop the program, so it is not tested.
subroutine test_end_releases_gl90_hu(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(diagnostics_CS) :: CS
  type(ocean_internal_state) :: MIS
  type(accel_diag_ptrs) :: ADp
  type(cont_diag_ptrs) :: CDp
  type(thermo_var_ptrs) :: tv
  real, allocatable, target :: u(:,:,:), v(:,:,:), h(:,:,:) ! The state [various]
  logical :: assoc(n_dep) ! True for the arrays that are associated
  logical :: tested(n_dep) ! True for the arrays that are tested here
  character(len=len_dep) :: names(n_dep) ! The names of the arrays

  call test_fixture_init(fx, "diagnostics_end_gl90", [character(len=60) :: 'TIDES = True'])
  allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
  allocate(h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=10.0*fx%GV%m_to_H)
  MIS%u => u ; MIS%v => v ; MIS%h => h
  call MOM_diagnostics_init(MIS, ADp, CDp, fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, tv)
  call dependent_arrays(ADp, CDp, assoc, names)
  tested(:) = in_list(names, (gl90_hu_names()))
  call check(error, count(tested .and. .not.assoc), 0, &
             more="the GL90 and thickness arrays are allocated for KE_visc_gl90, h_du_dt and h_dv_dt; "// &
             "not allocated:"//name_list(names, tested .and. .not.assoc))
  call MOM_diagnostics_end(CS, ADp, CDp)
  call dependent_arrays(ADp, CDp, assoc, names)
  call check(error, count(tested .and. assoc), 0, &
             more="#234: MOM_diagnostics_end does not deallocate ADp%du_dt_visc_gl90, dv_dt_visc_gl90, "// &
             "diag_hu and diag_hv, which set_dependent_diagnostics allocated, so they leak; still allocated:"// &
             name_list(names, tested .and. assoc))
  call release_gl90_hu(ADp)
  call test_fixture_end(fx)
end subroutine test_end_releases_gl90_hu

!> Find which of the arrays in the accel_diag_ptrs and cont_diag_ptrs types that set_dependent_diagnostics can
!! allocate are associated.
subroutine dependent_arrays(ADp, CDp, assoc, names)
  type(accel_diag_ptrs), intent(in) :: ADp !< Pointers to the accelerations in the momentum equations
  type(cont_diag_ptrs),  intent(in) :: CDp !< Pointers to the terms in the continuity equations
  logical,               intent(out) :: assoc(n_dep) !< True for the arrays that are associated
  character(len=len_dep), intent(out) :: names(n_dep) !< The names of the arrays

  names(:) = [character(len=len_dep) :: 'gradKEu', 'gradKEv', 'du_dt_visc', 'dv_dt_visc', &
      'du_dt_visc_gl90', 'dv_dt_visc_gl90', 'du_dt_str', 'dv_dt_str', 'du_dt_dia', 'dv_dt_dia', 'diapyc_vel', &
      'bt_pgf_u', 'bt_pgf_v', 'bt_cor_u', 'bt_cor_v', 'bt_lwd_u', 'bt_lwd_v', 'sal_u', 'sal_v', &
      'tides_u', 'tides_v', 'diag_hu', 'diag_hv', 'diag_hfrac_u', 'diag_hfrac_v', 'uhGM', 'vhGM']
  assoc(:) = [associated(ADp%gradKEu), associated(ADp%gradKEv), associated(ADp%du_dt_visc), &
      associated(ADp%dv_dt_visc), associated(ADp%du_dt_visc_gl90), associated(ADp%dv_dt_visc_gl90), &
      associated(ADp%du_dt_str), associated(ADp%dv_dt_str), associated(ADp%du_dt_dia), associated(ADp%dv_dt_dia), &
      associated(CDp%diapyc_vel), associated(ADp%bt_pgf_u), associated(ADp%bt_pgf_v), associated(ADp%bt_cor_u), &
      associated(ADp%bt_cor_v), associated(ADp%bt_lwd_u), associated(ADp%bt_lwd_v), associated(ADp%sal_u), &
      associated(ADp%sal_v), associated(ADp%tides_u), associated(ADp%tides_v), associated(ADp%diag_hu), &
      associated(ADp%diag_hv), associated(ADp%diag_hfrac_u), associated(ADp%diag_hfrac_v), &
      associated(CDp%uhGM), associated(CDp%vhGM)]
end subroutine dependent_arrays

!> The names of the arrays that MOM_diagnostics_end does not release (#234)
function gl90_hu_names() result(names)
  character(len=len_dep) :: names(4) !< The names of the arrays

  names(:) = [character(len=len_dep) :: 'du_dt_visc_gl90', 'dv_dt_visc_gl90', 'diag_hu', 'diag_hv']
end function gl90_hu_names

!> Mark the names that are in a list
function in_list(names, list) result(found)
  character(len=*), intent(in) :: names(:) !< The names to look for
  character(len=*), intent(in) :: list(:)  !< The list of names
  logical :: found(size(names)) !< True for the names that are in the list
  integer :: n, m ! Indices into the names and the list

  do n=1,size(names)
    found(n) = .false.
    do m=1,size(list) ; if (trim(names(n)) == trim(list(m))) found(n) = .true. ; enddo
  enddo
end function in_list

!> The selected names, each after a space, or " none" if none is selected
function name_list(names, mask) result(list)
  character(len=*), intent(in) :: names(:) !< The names
  logical,          intent(in) :: mask(:)  !< True for the names to list
  character(len=:), allocatable :: list    !< The selected names
  integer :: n ! An index into the names

  list = ""
  do n=1,size(names) ; if (mask(n)) list = list//" "//trim(names(n)) ; enddo
  if (len(list) == 0) list = " none"
end function name_list

!> Deallocate the arrays that MOM_diagnostics_end does not release (#234), so that a test does not
!! leak them.
subroutine release_gl90_hu(ADp)
  type(accel_diag_ptrs), intent(inout) :: ADp !< Pointers to the accelerations in the momentum equations

  if (associated(ADp%du_dt_visc_gl90)) deallocate(ADp%du_dt_visc_gl90)
  if (associated(ADp%dv_dt_visc_gl90)) deallocate(ADp%dv_dt_visc_gl90)
  if (associated(ADp%diag_hu)) deallocate(ADp%diag_hu)
  if (associated(ADp%diag_hv)) deallocate(ADp%diag_hv)
end subroutine release_gl90_hu

end module MOM_diagnostics_tests
