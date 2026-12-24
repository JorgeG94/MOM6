! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the ALE module, which are requested by the driver of this test so that they are
!! registered and posted: the interface heights before ALE, the interface motion and the layer thickness tendency of
!! the regridding, the tendencies of the tracers by remapping, and the change in the kinetic energy by remapping the
!! velocities.  FMS stops if a requested diagnostic is registered twice, and the diagnostics manager is closed to
!! write the file that is read back, so there is a single test.
module MOM_ALE_diags_tests

use MOM_ALE, only : ALE_CS, ALE_init, ALE_end, ALE_register_diags, pre_ALE_diagnostics
use MOM_ALE, only : ALE_remap_tracers, ALE_remap_velocities
use MOM_ALE_tests, only : ale_state, set_state, end_state, start_ale, stop_ale, regrid_only, velocity_thicknesses
use MOM_ALE_tests, only : check_column_content
use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : read_var, missing
use MOM_open_boundary, only : ocean_OBC_type
use MOM_test_fixture, only : test_fixture_type
use MOM_time_manager, only : time_type, set_time
use MOM_tracer_registry, only : register_tracer_diagnostics
use MOM_testdrive_utils, only : check, check_real, check_real_array
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the test of the ALE diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("ALE diagnostics are registered, post the expected values and do not change the "// &
                         "remapped state", test_diags) ]
end subroutine collect_tests

!> Regrid and remap a state with all of the diagnostics requested and time averaging enabled, and read the posted
!! values back from the diagnostic file.  The tracers conserve their content in every column.  The velocities are
!! remapped without and then with the correction that conserves the kinetic energy.  The corrected velocities
!! conserve the transport and the baroclinic kinetic energy of every column, and are the same as those remapped
!! with a second ALE control structure that has no diagnostics registered.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ALE_CS), pointer :: CS => NULL() ! The ALE control structure, with the diagnostics registered
  type(ALE_CS), pointer :: CS_plain => NULL() ! An ALE control structure with no diagnostics registered
  type(ocean_OBC_type), pointer :: OBC => NULL() ! No open boundaries
  type(ale_state), target :: st ! The model state
  type(time_type) :: t_post ! The time at the end of the averaging interval, the end of the first output interval
  real, allocatable :: h_new(:,:,:) ! The thicknesses after regridding [H ~> m or kg m-2]
  real, allocatable :: dz(:,:,:) ! The interface motion of the regridding [H ~> m or kg m-2]
  real, allocatable :: h0(:,:,:) ! The thicknesses before regridding [H ~> m or kg m-2]
  real, allocatable :: T0(:,:,:) ! The temperature before remapping [C ~> degC]
  real, allocatable :: u0(:,:,:), v0(:,:,:) ! The velocities before remapping [L T-1 ~> m s-1]
  real, allocatable :: u_a(:,:,:), v_a(:,:,:) ! The velocities remapped without the energy correction [L T-1 ~> m s-1]
  real, allocatable :: u_p(:,:,:), v_p(:,:,:) ! The velocities remapped with the energy correction and with no
                                              ! diagnostics registered [L T-1 ~> m s-1]
  real, allocatable :: h_old_u(:,:,:), h_old_v(:,:,:) ! Thicknesses at faces before regridding [H ~> m or kg m-2]
  real, allocatable :: h_new_u(:,:,:), h_new_v(:,:,:) ! Thicknesses at faces after regridding [H ~> m or kg m-2]
  real, allocatable :: want(:,:,:) ! The expected values of a diagnostic in the file, in MKS units [a]
  real, allocatable :: alt(:,:,:)  ! The thicknesses after regridding, which vert_remap_h is described as [m]
  real :: dt     ! The time step of the remapping [T ~> s]
  real :: dt_s   ! The time step of the remapping [s]
  real :: rho0   ! The Boussinesq reference density [kg m-3]
  real :: ratio_min, ratio_max ! The range of the ratios of the baroclinic kinetic energy on the old grid to that of
                               ! the uncorrected velocities on the new grid over all faces [nondim]
  real :: scale  ! A scale of the terms of a sum, for its round-off [a]
  integer :: i, j, k, m, is, ie, js, je, nz, ncid, ierr

  call start_ale(fx, "ale_diags_all", [character(len=60) :: 'REMAP_VEL_CONSERVE_KE = True'], CS)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  ! A second control structure from the same parameters, for which ALE_register_diags is not called, so that all of
  ! its diagnostic ids keep their initial value of -1.
  call ALE_init(fx%PF, fx%G, fx%GV, fx%US, fx%G%max_depth, CS_plain)
  call set_state(fx, st)
  do m = 1, st%Reg%ntr ; st%Reg%Tr(m)%registry_diags = .true. ; enddo
  call register_tracer_diagnostics(st%Reg, st%h, fx%Time, fx%diag, fx%G, fx%GV, fx%US, .true., .false.)
  call ALE_register_diags(fx%Time, fx%G, fx%GV, fx%US, fx%diag, CS)
  do m = 1, st%Reg%ntr
    if (trim(st%Reg%Tr(m)%name) == "T") then
      call check(error, (st%Reg%Tr(m)%id_remap_conc > 0) .and. (st%Reg%Tr(m)%id_remap_cont > 0) .and. &
                 (st%Reg%Tr(m)%id_remap_cont_2d > 0), more="the remapping tendencies of the temperature are registered")
    else
      call check(error, (st%Reg%Tr(m)%id_remap_conc <= 0) .and. (st%Reg%Tr(m)%id_remap_cont <= 0) .and. &
                 (st%Reg%Tr(m)%id_remap_cont_2d <= 0), more="the remapping tendencies of tracers that are not "// &
                 "requested are not registered")
    endif
  enddo
  allocate(h0, source=st%h) ; allocate(T0, source=st%tv%T) ; u0 = st%u ; v0 = st%v
  dt_s = 100.0 ; dt = dt_s*fx%US%s_to_T ; rho0 = fx%GV%Rho0*fx%US%R_to_kg_m3
  t_post = set_time(172800)
  call enable_averaging(dt, t_post, fx%diag)
  call pre_ALE_diagnostics(fx%G, fx%GV, fx%US, st%h, st%u, st%v, st%tv, CS)
  call regrid_only(fx, CS, st, h_new, dz)
  call ALE_remap_tracers(CS, fx%G, fx%GV, st%h, h_new, st%Reg, dt=dt)
  do j = js, je ; do i = is, ie
    call check_column_content(error, "remapping with diagnostics conserves temperature", h0(i,j,:), T0(i,j,:), &
                              h_new(i,j,:), st%tv%T(i,j,:))
  enddo ; enddo

  call velocity_thicknesses(fx, CS, st, h_new, h_old_u, h_old_v, h_new_u, h_new_v, OBC)
  ! The velocity is remapped without the correction for the kinetic energy first, with the diagnostics.
  call ALE_remap_velocities(CS, fx%G, fx%GV, h_old_u, h_old_v, h_new_u, h_new_v, st%u, st%v, &
                            dt=dt, allow_preserve_variance=.false.)
  allocate(u_a, source=st%u) ; allocate(v_a, source=st%v)
  do j = js, je ; do I = fx%G%IscB, fx%G%IecB ; if (fx%G%mask2dCu(I,j) > 0.0) then
    call check_column_content(error, "zonal transport is conserved with the diagnostics", h_old_u(I,j,:), &
                              u0(I,j,:), h_new_u(I,j,:), u_a(I,j,:))
  endif ; enddo ; enddo
  ! Then with the correction, from the original velocities
  st%u(:,:,:) = u0(:,:,:) ; st%v(:,:,:) = v0(:,:,:)
  call ALE_remap_velocities(CS, fx%G, fx%GV, h_old_u, h_old_v, h_new_u, h_new_v, st%u, st%v, &
                            dt=dt, allow_preserve_variance=.true.)
  ! The correction multiplies the baroclinic part of the remapped velocity by the square root of the ratio of the
  ! baroclinic kinetic energies of the old and new columns, unless that is more than 1.25.  The layer fractions and
  ! the baroclinic part of the velocities are the same in every column of this state, so every face has the same
  ! ratio, which is 1.00520 with the PLM remapping, well below 1.5625 = 1.25**2.  So every face takes the branch where
  ! the factor is not capped, on which the corrected velocities conserve the transport and the baroclinic kinetic
  ! energy, which is checked here.  The cap is checked in MOM_ALE_tests (test_velocity_masks_ke).
  ratio_min = huge(1.0) ; ratio_max = 0.0
  do j = js, je ; do I = fx%G%IscB, fx%G%IecB ; if (fx%G%mask2dCu(I,j) > 0.0) then
    call check_ke_column(h_old_u(I,j,:), h_new_u(I,j,:), u0(I,j,:), u_a(I,j,:), st%u(I,j,:), "zonal")
  endif ; enddo ; enddo
  do J = fx%G%JscB, fx%G%JecB ; do i = is, ie ; if (fx%G%mask2dCv(i,J) > 0.0) then
    ! These columns are only corrected properly because the driver requests ale_v2: ALE_remap_velocities only resets
    ! the total thickness of the column in the meridional loop when that diagnostic is on (bug #84).
    call check_ke_column(h_old_v(i,J,:), h_new_v(i,J,:), v0(i,J,:), v_a(i,J,:), st%v(i,J,:), "meridional")
  endif ; enddo ; enddo
  call check(error, (ratio_min > 1.0) .and. (ratio_max < 1.5625), &
             more="the kinetic energy ratio of every face is between 1 and 1.5625, so the factor is not capped")

  ! The diagnostics should not change the remapped state, so the remapping with a control structure that has none of
  ! them gives the same velocities.  Known bug #84: without the diagnostic ale_v2, the meridional loop does not reset
  ! the total thickness of the column, which carries over from the last zonal column and grows from column to column,
  ! so the meridional velocities differ and the second check fails until the bug is fixed.
  allocate(u_p, source=u0) ; allocate(v_p, source=v0)
  call ALE_remap_velocities(CS_plain, fx%G, fx%GV, h_old_u, h_old_v, h_new_u, h_new_v, u_p, v_p, &
                            allow_preserve_variance=.true.)
  call check_real_array(error, pack(u_p, .true.), pack(st%u, .true.), thr=0.0, &
                        more="the corrected zonal velocities are the same without the diagnostics")
  call check_real_array(error, pack(v_p, .true.), pack(st%v, .true.), thr=0.0, &
                        more="the corrected meridional velocities are the same without the diagnostics (bug #84)")
  call disable_averaging(fx%diag)

  ! Close the diagnostics, which writes the output, and read it back.
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    ! The interface heights before ALE, from the flat bottom up
    allocate(want(is:ie, js:je, nz+1))
    do j = js, je ; do i = is, ie
      want(i,j,nz+1) = -(fx%G%bathyT(i,j) + fx%G%Z_ref)*fx%US%Z_to_m
      do k = nz, 1, -1 ; want(i,j,k) = want(i,j,k+1) + h0(i,j,k)*fx%GV%H_to_m ; enddo
    enddo ; enddo
    call check_file("e_preale", want, fx%G%mask2dT(is:ie,js:je), 1.0e-6*maxval(abs(want)), &
                    "the interface heights before ALE [m]")
    deallocate(want)

    ! The interface motion is the one returned by the regridding
    allocate(want(is:ie, js:je, nz+1))
    do k = 1, nz+1 ; do j = js, je ; do i = is, ie ; want(i,j,k) = dz(i,j,k)*fx%GV%H_to_m ; enddo ; enddo ; enddo
    call check_file("dzRegrid", want, fx%G%mask2dT(is:ie,js:je), 1.0e-6*maxval(abs(want)), &
                    "the interface motion of the regridding [m]")
    deallocate(want)

    allocate(want(is:ie, js:je, nz), alt(is:ie, js:je, nz))
    do k = 1, nz ; do j = js, je ; do i = is, ie
      want(i,j,k) = ((h_new(i,j,k) - h0(i,j,k))*fx%GV%H_to_m) / dt_s
    enddo ; enddo ; enddo
    call check_file("vert_remap_h_tendency", want, fx%G%mask2dT(is:ie,js:je), 1.0e-6*maxval(abs(want)), &
                    "the thickness tendency of the regridding [m s-1]")
    do k = 1, nz ; do j = js, je ; do i = is, ie
      want(i,j,k) = h0(i,j,k)*fx%GV%H_to_m ; alt(i,j,k) = h_new(i,j,k)*fx%GV%H_to_m
    enddo ; enddo ; enddo
    ! vert_remap_h is described as the layer thicknesses after ALE regridding and remapping, but ALE_remap_tracers
    ! posts the thicknesses that it is given as those before the remapping (#171), which are the ones in the file.
    ! Those after regridding differ from them here, by a factor of 2 in the second layer.
    call check_file("vert_remap_h", want, fx%G%mask2dT(is:ie,js:je), 1.0e-6*maxval(abs(want)), &
                    "the thicknesses posted as vert_remap_h are those before regridding (#171) [m]")
    call check(error, maxval(abs(alt - want)) > 0.1*maxval(abs(want)), &
               more="the thicknesses after regridding differ from those before")

    do k = 1, nz ; do j = js, je ; do i = is, ie
      want(i,j,k) = ((st%tv%T(i,j,k) - T0(i,j,k))*fx%US%C_to_degC) / dt_s
    enddo ; enddo ; enddo
    call check_file("T_tendency_vert_remap", want, fx%G%mask2dT(is:ie,js:je), 1.0e-6*maxval(abs(want)), &
                    "the temperature tendency of the remapping [degC s-1]")
    do k = 1, nz ; do j = js, je ; do i = is, ie
      want(i,j,k) = ((st%tv%T(i,j,k)*h_new(i,j,k) - T0(i,j,k)*h0(i,j,k))*(fx%US%C_to_degC*fx%GV%H_to_m)) / dt_s
    enddo ; enddo ; enddo
    call check_file("Th_tendency_vert_remap", want, fx%G%mask2dT(is:ie,js:je), 1.0e-6*maxval(abs(want)), &
                    "the heat content tendency of the remapping [degC m s-1]")
    deallocate(want, alt)
    ! The column heat content is conserved, so its tendency is zero to round-off.
    allocate(want(is:ie, js:je, 1), source=0.0)
    scale = 0.0
    do k = 1, nz ; do j = js, je ; do i = is, ie
      scale = max(scale, (abs(T0(i,j,k)*h0(i,j,k))*(fx%US%C_to_degC*fx%GV%H_to_m)) / dt_s)
    enddo ; enddo ; enddo
    call check_file("Th_tendency_vert_remap_2d", want, fx%G%mask2dT(is:ie,js:je), 1.0e-11*real(nz)*scale, &
                    "the column heat content tendency of the remapping [degC m s-1]")
    deallocate(want)

    ! ale_u2 and ale_v2 are posted by both calls of ALE_remap_velocities in the averaging interval.  These are
    ! instantaneous diagnostics, for which FMS keeps the last value posted, so the file has those of the second call,
    ! with the correction.  The posted rate is rho0 times the change of the vertical integral of the squared
    ! velocity from the old grid to the new one, divided by the time step.  This is zero to round-off with the
    ! correction, which conserves the kinetic energy.  Both diagnostics are described as the change before the
    ! correction (#171), which here would be about -0.21 W m-2 for ale_u2 and -0.13 W m-2 for ale_v2 (as posted
    ! by the first call), and as the rate of change of half rho0 times the integral (#171), while the posted rate
    ! has no factor of 1/2.  The second difference cannot be seen in values that are zero.
    allocate(want(fx%G%IscB:fx%G%IecB, js:je, 1))
    scale = 0.0
    do j = js, je ; do I = fx%G%IscB, fx%G%IecB
      want(I,j,1) = (rho0*(sq_integral(h_new_u(I,j,:), st%u(I,j,:)) - sq_integral(h_old_u(I,j,:), u0(I,j,:)))) / dt_s
      scale = max(scale, (rho0*sq_integral(h_old_u(I,j,:), u0(I,j,:))) / dt_s)
    enddo ; enddo
    call check_file("ale_u2", want, fx%G%mask2dCu(fx%G%IscB:fx%G%IecB,js:je), 1.0e-12*scale, &
                    "the zonal kinetic energy change of the second remapping, with the correction [W m-2]")
    deallocate(want)
    allocate(want(is:ie, fx%G%JscB:fx%G%JecB, 1))
    scale = 0.0
    do J = fx%G%JscB, fx%G%JecB ; do i = is, ie
      want(i,J,1) = (rho0*(sq_integral(h_new_v(i,J,:), st%v(i,J,:)) - sq_integral(h_old_v(i,J,:), v0(i,J,:)))) / dt_s
      scale = max(scale, (rho0*sq_integral(h_old_v(i,J,:), v0(i,J,:))) / dt_s)
    enddo ; enddo
    call check_file("ale_v2", want, fx%G%mask2dCv(is:ie,fx%G%JscB:fx%G%JecB), 1.0e-12*scale, &
                    "the meridional kinetic energy change of the second remapping, with the correction [W m-2]")
    deallocate(want)
    ierr = nf90_close(ncid)
  endif

  deallocate(h_new, dz, h0, T0, u0, v0, u_a, v_a, u_p, v_p, h_old_u, h_old_v, h_new_u, h_new_v)
  call ALE_end(CS_plain)
  call end_state(st)
  call stop_ale(fx, CS)

contains

  !> The vertical integral of the squared velocity of a column, in MKS units [m3 s-2]
  real function sq_integral(h, vel)
    real, intent(in) :: h(:)   !< The layer thicknesses [H ~> m or kg m-2]
    real, intent(in) :: vel(:) !< The velocities [L T-1 ~> m s-1]
    integer :: n ! A layer index

    sq_integral = 0.0
    do n = 1, size(h)
      sq_integral = sq_integral + (h(n)*fx%GV%H_to_m) * (vel(n)*fx%US%L_T_to_m_s)**2
    enddo
  end function sq_integral

  !> Check that the corrected velocities of a column conserve the transport and the baroclinic kinetic energy of the
  !! old column, about the barotropic velocity of the old column, and record the ratio of that energy to the
  !! baroclinic energy of the uncorrected velocities on the new grid.
  subroutine check_ke_column(h_old, h_new, vel_old, vel_unc, vel_cor, label)
    real, intent(in) :: h_old(:)   !< The thicknesses of the old grid [H ~> m or kg m-2]
    real, intent(in) :: h_new(:)   !< The thicknesses of the new grid [H ~> m or kg m-2]
    real, intent(in) :: vel_old(:) !< The velocities on the old grid [L T-1 ~> m s-1]
    real, intent(in) :: vel_unc(:) !< The velocities remapped without the correction [L T-1 ~> m s-1]
    real, intent(in) :: vel_cor(:) !< The velocities remapped with the correction [L T-1 ~> m s-1]
    character(len=*), intent(in) :: label !< The direction of the velocities
    real :: vel_bt  ! The barotropic velocity of the old column [L T-1 ~> m s-1]
    real :: tr_old, tr_new ! The transports of the old column and of the corrected one [H L T-1 ~> m2 s-1]
    real :: tr_abs  ! The sum of the magnitudes of the terms of the old transport [H L T-1 ~> m2 s-1]
    real :: ke_src, ke_unc, ke_cor ! The baroclinic kinetic energies of the old column, the uncorrected
                                   ! and the corrected new columns [H L2 T-2 ~> m3 s-2]
    real :: htot    ! The total thickness of the old column [H ~> m or kg m-2]
    integer :: n ! A layer index

    tr_old = 0.0 ; tr_new = 0.0 ; tr_abs = 0.0 ; htot = 0.0
    do n = 1, size(h_old)
      tr_old = tr_old + h_old(n)*vel_old(n) ; tr_abs = tr_abs + abs(h_old(n)*vel_old(n))
      tr_new = tr_new + h_new(n)*vel_cor(n) ; htot = htot + h_old(n)
    enddo
    vel_bt = tr_old / htot
    ke_src = 0.0 ; ke_unc = 0.0 ; ke_cor = 0.0
    do n = 1, size(h_old)
      ke_src = ke_src + h_old(n)*(vel_old(n) - vel_bt)**2
      ke_unc = ke_unc + h_new(n)*(vel_unc(n) - vel_bt)**2
      ke_cor = ke_cor + h_new(n)*(vel_cor(n) - vel_bt)**2
    enddo
    call check_real(error, tr_new, tr_old, thr=1.0e-12*tr_abs, &
                    more="the correction conserves the "//label//" transport of the column")
    call check_real(error, ke_cor, ke_src, thr=1.0e-12*ke_src, &
                    more="the correction conserves the "//label//" baroclinic kinetic energy of the column")
    ratio_min = min(ratio_min, ke_src / ke_unc) ; ratio_max = max(ratio_max, ke_src / ke_unc)
  end subroutine check_ke_column

  !> Check the values of a diagnostic in the file against the expected values at the unmasked points, and that the
  !! masked points have the missing value.
  subroutine check_file(name, expected, mask, tol, label)
    character(len=*), intent(in) :: name !< The name of the diagnostic
    real,             intent(in) :: expected(:,:,:) !< The expected values at the output points, in MKS units [a]
    real,             intent(in) :: mask(:,:) !< The mask of the output points [nondim]
    real,             intent(in) :: tol  !< The tolerance for differences, in MKS units [a]
    character(len=*), intent(in) :: label !< A description of the diagnostic
    real, allocatable :: vals(:) ! The values in the file [a]
    real :: dmax ! The largest difference at an unmasked point [a]
    integer :: n, n_bad, ni, nj, ii, jj, kk ! The number of values, of masked values that are not missing, and indices

    call read_var(ncid, name, vals, n)
    ni = size(expected, 1) ; nj = size(expected, 2)
    call check(error, n, size(expected), more="the number of values of "//name//" in the file")
    if (n /= size(expected)) return
    dmax = 0.0 ; n_bad = 0
    do kk = 1, size(expected, 3) ; do jj = 1, nj ; do ii = 1, ni
      if (mask(ii,jj) > 0.0) then
        dmax = max(dmax, abs(vals(ii + ni*(jj-1) + ni*nj*(kk-1)) - expected(ii,jj,kk)))
      elseif (abs(vals(ii + ni*(jj-1) + ni*nj*(kk-1)) - missing) > 1.0e-6*missing) then
        n_bad = n_bad + 1
      endif
    enddo ; enddo ; enddo
    call check(error, n_bad, 0, more="the masked points of "//name//" have the missing value")
    call check_real(error, dmax, 0.0, thr=tol, more=label)
  end subroutine check_file
end subroutine test_diags

end module MOM_ALE_diags_tests
