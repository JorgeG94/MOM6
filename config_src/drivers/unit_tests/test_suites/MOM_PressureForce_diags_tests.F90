! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the pressure force.
!!
!! A driver that runs this test requests every diagnostic of the Boussinesq finite volume pressure force that does
!! not need tides: the mass weighting at the velocity points, the self-attraction and loading height anomaly, and its
!! zonal and meridional accelerations.  FMS stops a program that registers a requested diagnostic twice, so each
!! driver has a single test, which runs the pressure force once with averaging enabled.  The accelerations of the
!! self-attraction and loading that are stored for the caller are checked in memory, and the diagnostic manager is
!! then closed, which writes the posted values to the file unit_test_diags.nc, where they are read back and compared
!! in MKS units with the expected values, which tests the conversion factors of the registrations in the drivers with
!! dimensional rescaling.  The diag_table of the test fixture asks for instantaneous values, which are those of the
!! only post.
!!
!! The state has the 5 layers of 100 m of the fixture over its flat bottom 1000 m deep, with a linear equation of
!! state, a uniform temperature, and a salinity that increases by ds_dk in each layer below the first, so the layer
!! densities rho_k are all different and the layer index of the acceleration is tested.  The top layer is thicker
!! by dh_x from one cell to the next to the east and by dh_y from one cell to the next to the north, so the sea
!! surface tilts in both directions while the interfaces below it are flat.  The scalar approximation gives a height
!! anomaly e_sal = s*SSH, and the form of adding it that shifts the interfaces and the pressure accelerates layer k by
!! (rho_k/Rho0)*g*s*dh_x/dx to the east and (rho_k/Rho0)*g*s*dh_y/dy to the north.  The rest of the force is that of
!! the tilted surface, -(rho_1/Rho0)*g*dh_x/dx and -(rho_1/Rho0)*g*dh_y/dy in every layer.  The reference density
!! RHO_PGF_REF differs from RHO_0, so that a mix-up of the two in the shift of the pressure or in the stored
!! acceleration changes the answers.
!!
!! One cell, (i0,j0), has a bottom that is 300 m deeper, with layers 4 and 5 thicker by 200 m and 100 m so that its
!! sea surface and the interfaces above layer 4 are those of its neighbors.  Layer 5 of this cell then lies wholly
!! below the bottom of its neighbors, which is the case in which the mass weighting of the temperature and salinity
!! along the faces is used.  In diagnose_mass_weight_Z the weight of layer 5 on the four faces of the cell is
!! hW*(hL+hR) / (hW*(hL+hR) + hL*hR), with hL = 100 m and hR = 200 m the thicknesses of the layer on the two sides,
!! hW = 100 m * ((hL-hR)/(hL+hR))**2, and 100 m the depth of the top of the layer below the bottom of the
!! neighbor, which is 1/7.  The weight is zero on every other face and in every other layer.  The layers of the
!! deep cell have the same temperature and salinity as those of its neighbors, so the stored SAL acceleration is
!! unchanged there, but the density of layer 4 of the deep cell is next to that of layer 5 of its neighbors, so the
!! force on layers 4 and 5 of the faces of the deep cell has no simple form and is not checked.
!!
!! With MASS_WEIGHT_IN_PGF_VANISHED_ONLY = True and RESET_INTXPA_H_NONVANISHED = 50 m, layer 5 is not vanished on
!! either side of the faces of the deep cell (100 m and 200 m), so the weight is zero on every face.  The drivers with
!! this option show bug #196: diagnose_mass_weight_Z compares the thicknesses in [Z ~> m] with
!! RESET_INTXPA_H_NONVANISHED in [H ~> m] (MOM_PressureForce_FV.F90, the call of diagnose_mass_weight_Z with
!! h_nv=CS%h_nonvanished, where the integrals get h_nv=dz_nonvanished), so with the dimensional rescaling of the
!! fixture (H_to_m = 2**-3, Z_to_m = 2**11) the threshold is in effect 2**14 times too thick, layer 5 is found to be
!! vanished, and the posted weight is 1/7 on the four faces, although the integrals of the force do not use it.
module MOM_PressureForce_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : read_var, post_secs, missing
use MOM_PressureForce_tests, only : pf_state, init_pf, run_pf, finish_pf, set_eos_state
use MOM_PressureForce_tests, only : layer_mks, h_to_mks, g_mks, dx_mks, rho_eos, S_ref_ppt, eos_lines
use MOM_test_fixture, only : test_fixture_type, shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real, remove_file
use MOM_time_manager, only : time_type, set_time
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_van_only_tests, check_file

real, parameter :: dt_s = 1800.0      !< The time step used for the test [s]
real, parameter :: sal_scalar = 0.1   !< The constant of proportionality of the scalar SAL approximation [nondim]
real, parameter :: dh_frac_x = 0.01   !< The fractional change in the top layer thickness from one cell to the
                                      !! next to the east [nondim]
real, parameter :: dh_frac_y = 0.005  !< The fractional change in the top layer thickness from one cell to the
                                      !! next to the north [nondim]
real, parameter :: ds_dk = 0.5        !< The change in salinity from one layer to the next below it [ppt]
real, parameter :: step_m = 300.0     !< The extra depth of the bottom of the deep cell [m]
real, parameter :: dh4_m = 200.0      !< The extra thickness of layer 4 of the deep cell [m]
real, parameter :: file_rtol = 1.0e-6 !< The tolerance of the values in the file, which are single precision,
                                      !! relative to the largest expected value of a field [nondim]

contains

!> Collect the test of the pressure force diagnostics with the default mass weighting
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("pressure force diagnostics", test_diags) ]
end subroutine collect_tests

!> Collect the test of the pressure force diagnostics with mass weighting only next to vanished layers
subroutine collect_van_only_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("pressure force diagnostics with mass weighting for vanished layers", test_diags_van_only) ]
end subroutine collect_van_only_tests

!> The diagnostics with the default mass weighting
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_diags_test(error, .false.)
end subroutine test_diags

!> The diagnostics with mass weighting only where a layer is vanished on one side of a face
subroutine test_diags_van_only(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_diags_test(error, .true.)
end subroutine test_diags_van_only

!> Run the pressure force on the state with a tilted surface and a deep cell, check the stored accelerations of the
!! self-attraction and loading and the rest of the force, and check the values of the diagnostics in the file.
subroutine run_diags_test(error, van_only)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical, intent(in) :: van_only !< If true, use mass weighting only next to vanished layers
  ! Local variables
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  type(shared_grid_copy) :: gcopy ! A copy of the shared grid, to restore after the bathymetry is changed
  type(time_type) :: t_post ! The time of the post
  character(len=60), allocatable :: lines(:) ! The parameter text
  character(len=:), allocatable :: note ! A note on a known bug that is added to failure messages
  real, allocatable :: exp_esal(:,:,:) ! The expected SAL height anomaly [m]
  real, allocatable :: exp_salu(:,:,:), exp_salv(:,:,:) ! The expected SAL accelerations [m s-2]
  real, allocatable :: exp_wtu(:,:,:), exp_wtv(:,:,:) ! The expected mass weights [nondim]
  logical, allocatable :: wet_t(:,:), wet_u(:,:), wet_v(:,:) ! True at the points that are not masked
  real :: rho(5)       ! The densities of the layers [kg m-3]
  real :: rho0         ! The Boussinesq reference density [kg m-3]
  real :: dx, dy       ! The distances between the zonal and between the meridional faces [m]
  real :: dh_x, dh_y   ! The changes in top layer thickness to the east and north [m]
  real :: ssh0         ! The sea surface height of the first computational cell [m]
  real :: hL, hR, hW   ! The thicknesses of layer 5 next to the deep cell and in it, and the distance of the top
                       ! of the layer in the deep cell below the bottom of its neighbor, as a weight [m]
  real :: wt5          ! The expected mass weight of layer 5 on the faces of the deep cell [nondim]
  real :: sal_u(5), sal_v(5)   ! The expected SAL accelerations of the layers [m s-2]
  real :: base_u, base_v       ! The expected accelerations of the tilted surface [m s-2]
  real :: err_su, err_sv, err_bu, err_bv ! The largest errors of the accelerations [m s-2]
  real :: scale_u, scale_v     ! The scales of the accelerations [m s-2]
  integer :: ncid, ierr ! The netCDF file and a netCDF error
  integer :: i, j, k, i0, j0, is, ie, js, je, IsB, IeB, JsB, JeB, nz

  lines = [ character(len=60) :: 'CALCULATE_SAL = True', 'SAL_SCALAR_APPROX = True', 'SAL_SCALAR_VALUE = 0.1', &
            'MASS_WEIGHT_IN_PRESSURE_GRADIENT = True', 'RHO_PGF_REF = 1030.0', eos_lines ]
  if (van_only) lines = [ lines, [ character(len=60) :: 'MASS_WEIGHT_IN_PGF_VANISHED_ONLY = True', &
                                   'RESET_INTXPA_H_NONVANISHED = 50.0' ] ]
  call init_pf(fx, st, "pf_diags", lines, use_sal=.true.)
  call check(error, fx%GV%Boussinesq, more="the test is of the Boussinesq form of the pressure force")
  call check(error, abs(fx%GV%Rho0*fx%US%R_to_kg_m3 - 1030.0) > 1.0, &
             more="RHO_PGF_REF differs from RHO_0, so that a mix-up of the two changes the answers")
  call set_eos_state(fx, st, 0.0, ds_dk)
  call check(error, associated(st%AD%sal_u), more="the zonal SAL acceleration is stored")
  call check(error, associated(st%AD%sal_v), more="the meridional SAL acceleration is stored")
  if (.not.(associated(st%AD%sal_u) .and. associated(st%AD%sal_v))) then
    call finish_pf(fx, st) ; return
  endif
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  IsB = fx%G%IscB ; IeB = fx%G%IecB ; JsB = fx%G%JscB ; JeB = fx%G%JecB ; nz = fx%GV%ke
  ssh0 = real(nz)*layer_mks(fx) - fx%G%bathyT(is,js)*fx%US%Z_to_m

  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%h(i,j,1) = st%h(i,j,1) * ((1.0 + dh_frac_x*real(i - is)) + dh_frac_y*real(j - js))
  enddo ; enddo
  ! The deep cell, with the sea surface and the interfaces above layer 4 of its neighbors
  i0 = is + 3 ; j0 = js + 2
  call save_shared_grid(fx, gcopy)
  fx%G%bathyT(i0,j0) = fx%G%bathyT(i0,j0) + step_m*fx%US%m_to_Z
  st%h(i0,j0,4) = st%h(i0,j0,4) + dh4_m / h_to_mks(fx)
  st%h(i0,j0,5) = st%h(i0,j0,5) + (step_m - dh4_m) / h_to_mks(fx)

  t_post = set_time(post_secs)
  call enable_averaging(dt_s*fx%US%s_to_T, t_post, fx%diag)
  call run_pf(fx, st)
  call disable_averaging(fx%diag)

  rho0 = fx%GV%Rho0*fx%US%R_to_kg_m3
  do k=1,5 ; rho(k) = rho_eos(S_ref_ppt + ds_dk*real(k-1)) ; enddo
  dx = dx_mks(fx) ; dy = fx%G%dyCv(is,JsB)*fx%US%L_to_m
  dh_x = dh_frac_x * layer_mks(fx) ; dh_y = dh_frac_y * layer_mks(fx)
  do k=1,5
    sal_u(k) = (rho(k) / rho0) * g_mks(fx) * sal_scalar * dh_x / dx
    sal_v(k) = (rho(k) / rho0) * g_mks(fx) * sal_scalar * dh_y / dy
  enddo
  base_u = -(rho(1) / rho0) * g_mks(fx) * dh_x / dx
  base_v = -(rho(1) / rho0) * g_mks(fx) * dh_y / dy
  scale_u = abs(base_u) ; scale_v = abs(base_v)

  ! The stored accelerations on the interior faces.  The meridional faces at the walls are not checked.
  err_su = 0.0 ; err_bu = 0.0
  do k=1,nz ; do j=js,je ; do i=IsB,IeB
    err_su = max(err_su, abs(st%AD%sal_u(i,j,k)*fx%US%L_T2_to_m_s2 - sal_u(k)))
    if ((k < 4) .or. (j /= j0) .or. ((i /= i0-1) .and. (i /= i0))) &
      err_bu = max(err_bu, abs((st%PFu(i,j,k) - st%AD%sal_u(i,j,k))*fx%US%L_T2_to_m_s2 - base_u))
  enddo ; enddo ; enddo
  err_sv = 0.0 ; err_bv = 0.0
  do k=1,nz ; do j=js,je-1 ; do i=is,ie
    err_sv = max(err_sv, abs(st%AD%sal_v(i,j,k)*fx%US%L_T2_to_m_s2 - sal_v(k)))
    if ((k < 4) .or. (i /= i0) .or. ((j /= j0-1) .and. (j /= j0))) &
      err_bv = max(err_bv, abs((st%PFv(i,j,k) - st%AD%sal_v(i,j,k))*fx%US%L_T2_to_m_s2 - base_v))
  enddo ; enddo ; enddo
  call check_real(error, err_su / scale_u, 0.0, thr=1.0e-8, &
                  more="the stored zonal SAL acceleration of layer k is (rho_k/Rho0)*g*s*dh_x/dx")
  call check_real(error, err_bu / scale_u, 0.0, thr=1.0e-8, &
                  more="the zonal pressure force less the SAL acceleration is -(rho_1/Rho0)*g*dh_x/dx")
  call check_real(error, err_sv / scale_v, 0.0, thr=1.0e-8, &
                  more="the stored meridional SAL acceleration of layer k is (rho_k/Rho0)*g*s*dh_y/dy")
  call check_real(error, err_bv / scale_v, 0.0, thr=1.0e-8, &
                  more="the meridional pressure force less the SAL acceleration is -(rho_1/Rho0)*g*dh_y/dy")

  ! The expected values of the diagnostics in the file, in MKS units
  hL = layer_mks(fx) ; hR = layer_mks(fx) + (step_m - dh4_m)
  hW = step_m - hR
  hW = hW * (((hL - hR) / (hL + hR)) * ((hL - hR) / (hL + hR)))
  wt5 = (hW * (hL + hR)) / (hW * (hL + hR) + hL * hR)
  call check_real(error, wt5, 1.0/7.0, thr=1.0e-12, more="the expected weight of layer 5 at the deep cell is 1/7")
  allocate(exp_esal(is:ie,js:je,1), wet_t(is:ie,js:je))
  allocate(exp_salu(IsB:IeB,js:je,nz), exp_wtu(IsB:IeB,js:je,nz), wet_u(IsB:IeB,js:je))
  allocate(exp_salv(is:ie,JsB:JeB,nz), exp_wtv(is:ie,JsB:JeB,nz), wet_v(is:ie,JsB:JeB))
  do j=js,je ; do i=is,ie
    exp_esal(i,j,1) = sal_scalar * ((ssh0 + dh_x*real(i - is)) + dh_y*real(j - js))
    wet_t(i,j) = (fx%G%mask2dT(i,j) > 0.0)
  enddo ; enddo
  exp_wtu(:,:,:) = 0.0 ; exp_wtv(:,:,:) = 0.0
  do k=1,nz
    exp_salu(:,:,k) = sal_u(k) ; exp_salv(:,:,k) = sal_v(k)
  enddo
  if (.not.van_only) then
    exp_wtu(i0-1,j0,5) = wt5 ; exp_wtu(i0,j0,5) = wt5
    exp_wtv(i0,j0-1,5) = wt5 ; exp_wtv(i0,j0,5) = wt5
  endif
  do j=js,je ; do i=IsB,IeB ; wet_u(i,j) = (fx%G%mask2dCu(i,j) > 0.0) ; enddo ; enddo
  do j=JsB,JeB ; do i=is,ie ; wet_v(i,j) = (fx%G%mask2dCv(i,j) > 0.0) ; enddo ; enddo
  call check(error, all(wet_t) .and. all(wet_u), more="every tracer point and zonal face is wet")
  call check(error, count(.not.wet_v), 2*(ie-is+1), more="the meridional faces at the two walls are masked")

  note = ""
  if (van_only) note = " (with rescaling, bug #196: diagnose_mass_weight_Z gets h_nv in H, not Z units)"
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call check_file(error, ncid, "e_sal", exp_esal, wet_t)
    call check_file(error, ncid, "SAL_u", exp_salu, wet_u)
    call check_file(error, ncid, "SAL_v", exp_salv, wet_v)
    call check_file(error, ncid, "MassWt_u", exp_wtu, wet_u, note)
    call check_file(error, ncid, "MassWt_v", exp_wtv, wet_v, note)
    ierr = nf90_close(ncid)
  endif
  call remove_file("unit_test_diags.nc")

  deallocate(exp_esal, exp_salu, exp_salv, exp_wtu, exp_wtv, wet_t, wet_u, wet_v)
  call restore_shared_grid(fx, gcopy)
  call finish_pf(fx, st)
end subroutine run_diags_test

!> Check that a diagnostic in the output file has the expected values at the points that are not masked, to within
!! file_rtol of the largest expected value (or exactly if they are all zero), and the missing value at the masked
!! points.
subroutine check_file(error, ncid, name, expected, wet, note)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: name !< The name of the diagnostic
  real,             intent(in) :: expected(:,:,:) !< The expected values at the computational points [a]
  logical,          intent(in) :: wet(:,:) !< True at the points that are not masked
  character(len=*), optional, intent(in) :: note !< Text added to the end of a failure message
  ! Local variables
  real, allocatable :: vals(:) ! The values in the file, in the order of the file [a]
  character(len=:), allocatable :: tail ! The text added to the end of a failure message
  real :: err, scale ! The largest difference, then relative to scale [a] or [nondim], and the largest
                     ! expected value [a]
  real :: val ! A value from the file [a]
  integer :: n ! The number of values in the file
  integer :: ni, nj, nk ! The numbers of points of the field in each direction
  integer :: n_bad_mask ! The number of masked points that are not missing or wet points that are missing
  integer :: i, j, k

  tail = "" ; if (present(note)) tail = note
  ni = size(expected, 1) ; nj = size(expected, 2) ; nk = size(expected, 3)
  call read_var(ncid, name, vals, n)
  call check(error, n == ni*nj*nk, more=trim(name)//" is in the file with a value at every computational point")
  if (n /= ni*nj*nk) return
  err = 0.0 ; scale = 0.0 ; n_bad_mask = 0
  do k=1,nk ; do j=1,nj ; do i=1,ni
    val = vals(i + ni*(j-1) + ni*nj*(k-1))
    if (wet(i,j)) then
      if (val > 0.5*missing) then
        n_bad_mask = n_bad_mask + 1
      else
        err = max(err, abs(val - expected(i,j,k)))
      endif
      scale = max(scale, abs(expected(i,j,k)))
    elseif (val < 0.5*missing) then
      n_bad_mask = n_bad_mask + 1
    endif
  enddo ; enddo ; enddo
  call check(error, n_bad_mask, 0, more="the number of points of "//trim(name)//" in the file that are missing "//&
             "where they are not masked or not missing where they are masked")
  if (scale > 0.0) err = err / scale
  call check_real(error, err, 0.0, thr=file_rtol, &
                  more="the largest difference of "//trim(name)//" in the file from the expected values, "//&
                       "relative to the largest expected value if it is not zero"//tail)
end subroutine check_file

end module MOM_PressureForce_diags_tests
