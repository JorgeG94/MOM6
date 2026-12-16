! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the tidal, self-attraction and loading, mass weighting and Stanley diagnostics of the finite volume
!! pressure force.
!!
!! A driver that runs this test requests all of the diagnostics of the pressure force that need tides, and chooses
!! the variant of the test with set_variant: 1 for the Boussinesq equations with the Stanley parameterization, a linear
!! equation of state, vertical reconstruction by PLM and a uniform atmospheric pressure; 2 for the Boussinesq
!! equations with the gradients of the tides and self-attraction and loading added directly to the force
!! (BOUSSINESQ_SAL_TIDES); 3 for the non-Boussinesq equations; 4 for the semi-Boussinesq equations with the legacy
!! form of the tidal forcing; 5 for the Boussinesq equations with it; 6 for the non-Boussinesq equations with an
!! equation of state and no vertical reconstruction; and 7 as 1 but without an atmospheric pressure, which takes the
!! other branch of the pressure of the Stanley diagnostics.  Variants 4 to 7 use TIDES_ANSWER_DATE = 20230630, and
!! so in the Boussinesq variants 5 and 7 the interfaces are moved down by the SAL and tidal heights before the
!! integrals of the force are found, while variants 1 to 3 use 20251231, with which the interfaces and the pressure
!! are shifted after the integrals.  A driver with dimensional rescaling runs variant 1.  FMS stops a program that
!! registers a requested diagnostic twice, so each driver has one test, which sets up the pressure force once.  The
!! accelerations of the self-attraction and loading and of the tides that are stored for the caller are checked in
!! memory, and the diagnostic manager is then closed, which writes the posted values to the file unit_test_diags.nc,
!! where they are read back and compared in MKS units with the expected values, as in MOM_PressureForce_diags_tests.
!! RHO_PGF_REF differs from RHO_0, which does not change the expected values.
!!
!! The state has 5 layers of 100 m (or 1e5 kg m-2) over a flat bottom.  The top layer is thicker by dh_frac_x of its
!! thickness from one cell to the next to the east and by dh_frac_y from one cell to the next to the north, so the
!! sea surface tilts in both directions while the interfaces below it are flat.  The sea surface changes by dm in the
!! Boussinesq equations and by dm/rho_1 with a non-Boussinesq top layer of density rho_1 and mass change dm, and the
!! scalar approximation of the self-attraction and loading is e_sal = s*SSH.  The stored self-attraction and loading
!! acceleration is then g*d(e_sal)/dx, and that of the tide is g*d(e_eq)/dx, with e_eq the equilibrium tide of the
!! tidal forcing, in the gradient form, which is that of the non-Boussinesq equations, and (rho_k/Rho0) times these
!! in the Boussinesq forms that shift the interfaces.  The read-in tidal self-attraction and loading e_tide_sal,
!! which is added to the stored SAL acceleration, is zero without TIDAL_SAL_FROM_FILE or USE_PREVIOUS_TIDES, and is
!! checked to be zero.  The rest of the force is that of the tilted surface, -(rho_1/Rho0)*g*dm/dx in every layer
!! of the Boussinesq equations and -(g*dm/dx)/rho_k without them, as in test_tilt of MOM_PressureForce_tests, so the
!! force less the stored accelerations is checked against this, which tests that the stored accelerations are those
!! that are added to the force.  The same holds to the north.  The drivers set a grid of 8 x 6 cells that are
!! 100 km wide and 80 km long, so that a mix-up of the zonal and meridional grid spacings changes the answers.  The
!! grid is Cartesian with distances in km, which the tidal forcing takes as degrees, so the "latitudes" of the tide go
!! up to 480 degrees and the tide is not a physical one: the test checks the gradient and the scaling of the tide that
!! the tidal forcing gives, not the tide itself.
!!
!! Without an equation of state the layers have the target densities of the grid, and variant 6 has a salinity
!! that increases by ds_dk in each layer below the first, so the layer densities rho_k differ and the layer index of
!! the accelerations is tested.  The PLM reconstruction of variants 1 and 7 would give the top layer of such a state
!! a salinity that varies within it, and a force that is not that of layers of uniform density, so these variants
!! have a uniform temperature and salinity, and the layer index of the shifted form is tested by variant 5.  The
!! linear equation of state has no second derivative, so its Stanley correction is zero.  In variants 1 and 7 the
!! equation of state is then changed to WRIGHT_FULL, after the diagnostics have been posted, and the force is found
!! with no temperature variance and with the variance varT_degC2.  The Stanley correction adds
!! drho = 0.5*d2rho/dT2*varT to the density, so the stored accelerations of layer k change by drho/rho_k times their
!! values above, with the second derivative found by finite differences of the density at the pressure of the
!! middle of the layer, and the rest of the force changes by drho/rho_1 times that of the tilted surface, with drho
!! at the pressure of the sea surface.  The density of WRIGHT_FULL is concave in temperature, so the correction
!! makes the water lighter.  In variant 7 the pressures are those of the moved interfaces, and the rest of the force
!! is not checked, as the moves vary from cell to cell, which gives a compressible equation of state a density
!! gradient along the layers.  The posted p_stanley is that of the layer thicknesses, plus the atmospheric pressure in
!! variant 1, and rho_pgf and rho_stanley_pgf are those of the linear equation of state, which has no correction.
!! With a flat bottom and thick layers there is no mass weighting, so MassWt_u and MassWt_v are only checked to be
!! posted as zero; MOM_PressureForce_diags_tests has a bottom step that tests them.
!!
!! Variant 6 shows bug #197: with TIDES_ANSWER_DATE <= 20230630 and SEMI_BOUSSINESQ = False,
!! PressureForce_FV_nonBouss in MOM_PressureForce_FV.F90 adds the tide of calc_tidal_forcing to the force, but posts
!! e_tidal from e_sal_and_tide, which only calc_tidal_forcing_legacy sets, so the posted values are not set.
module MOM_PressureForce_ext_diags_tests

use MOM_ALE, only : ALE_init
use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : post_secs
use MOM_EOS, only : EOS_manual_init, EOS_WRIGHT_FULL, calculate_density
use MOM_PressureForce_diags_tests, only : check_file
use MOM_PressureForce_tests, only : pf_state, init_pf, run_pf, finish_pf, set_eos_state, layer_mks, g_mks, h_to_mks
use MOM_PressureForce_tests, only : rho_eos, T_ref_C, S_ref_ppt, eos_lines
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real, remove_file
use MOM_tidal_forcing, only : calc_tidal_forcing
use MOM_time_manager, only : time_type, set_time
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, set_variant

real, parameter :: dt_s = 1800.0     !< The time step used for the test [s]
real, parameter :: sal_scalar = 0.1  !< The constant of proportionality of the scalar SAL approximation [nondim]
real, parameter :: dh_frac_x = 0.01  !< The fractional change in the top layer thickness from one cell to the next
                                     !! to the east [nondim]
real, parameter :: dh_frac_y = 0.005 !< The fractional change in the top layer thickness from one cell to the next
                                     !! to the north [nondim]
real, parameter :: ds_dk = 0.4       !< The change in salinity from one layer to the next below it [ppt]
real, parameter :: varT_degC2 = 0.2  !< The subgrid temperature variance of the Stanley parameterization [degC2]
real, parameter :: p_atm_Pa = 1.0e4  !< The uniform atmospheric pressure of variant 1 [Pa]
integer :: variant = 1 !< The variant of the test, set by the driver [nondim]

contains

!> Set the variant of the test
subroutine set_variant(n)
  integer, intent(in) :: n !< The variant of the test, from 1 to 7

  variant = n
end subroutine set_variant

!> Collect the test of the pressure force diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("tide and SAL diagnostics of the pressure force", test_diags) ]
end subroutine collect_tests

!> Set up the pressure force with tides and self-attraction and loading, run it with averaging, check the stored
!! accelerations of the tides and self-attraction and loading and the rest of the force, check the change of the
!! accelerations with the Stanley parameterization, and check the values of the diagnostics in the file.
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type) :: fx ! The test fixture
  type(pf_state), target :: st ! The state
  type(time_type) :: t_post ! The time of the post
  character(len=60), allocatable :: lines(:) ! The parameter text
  character(len=:), allocatable :: note ! A note on a known bug that is added to a failure message
  real, allocatable :: e_eq(:,:), e_tide_sal(:,:) ! The equilibrium tide and the read-in tidal SAL [Z ~> m]
  real, allocatable :: ssh(:,:)  ! The expected sea surface height [m]
  real, allocatable :: e_tide(:,:) ! The sum of the equilibrium tide and the read-in tidal SAL [m]
  real, allocatable :: exp_salu(:,:,:), exp_tideu(:,:,:) ! The expected zonal accelerations [m s-2]
  real, allocatable :: exp_salv(:,:,:), exp_tidev(:,:,:) ! The expected meridional accelerations [m s-2]
  real, allocatable :: exp_esal(:,:,:), exp_eq(:,:,:), exp_tsal(:,:,:), exp_etide(:,:,:) ! The expected SAL
                       ! height, equilibrium tide, read-in tidal SAL and their sum in the file [m]
  real, allocatable :: exp_p(:,:,:)   ! The expected pressure of the Stanley diagnostics [Pa]
  real, allocatable :: exp_rho(:,:,:) ! The expected densities of the Stanley diagnostics [kg m-3]
  real, allocatable :: zero_u(:,:,:), zero_v(:,:,:) ! The expected mass weights, which are zero [nondim]
  logical, allocatable :: wet_t(:,:), wet_u(:,:), wet_v(:,:) ! True at the points that are not masked
  real :: rho(5)       ! The densities of the layers [kg m-3]
  real :: fac(5)       ! The factor of the stored accelerations of a layer, rho_k/Rho0 or 1 [nondim]
  real :: p_mid        ! The pressure in the middle of a layer [Pa]
  real :: rho0         ! The Boussinesq reference density [kg m-3]
  real :: dx, dy       ! The distances between the zonal and between the meridional faces [m]
  real :: dm_x, dm_y   ! The changes in the top layer thickness to the east and north [m or kg m-2]
  real :: base_u(5), base_v(5) ! The expected accelerations of the tilted surface [m s-2]
  real :: err_su, err_tu, err_bu, err_sv, err_tv, err_bv ! The largest errors of the accelerations [m s-2]
  real :: scale_su, scale_tu, scale_bu, scale_sv, scale_tv, scale_bv ! The scales of the accelerations [m s-2]
  real :: sal_tide_max ! The largest read-in tidal SAL [m]
  integer :: ncid, ierr ! The netCDF file and a netCDF error
  integer :: i, j, k, is, ie, js, je, IsB, IeB, JsB, JeB, nz
  logical :: bous, eos, stanley, shifted

  eos = ((variant == 1) .or. (variant == 6) .or. (variant == 7))
  stanley = ((variant == 1) .or. (variant == 7))
  lines = [ character(len=60) :: 'TIDES = True', 'TIDE_M2 = True', 'TIDE_K1 = True', 'CALCULATE_SAL = True', &
            'SAL_SCALAR_APPROX = True', 'SAL_SCALAR_VALUE = 0.1', 'MASS_WEIGHT_IN_PRESSURE_GRADIENT = True', &
            'RHO_PGF_REF = 1030.0', &
            merge('TIDES_ANSWER_DATE = 20230630', 'TIDES_ANSWER_DATE = 20251231', (variant >= 4)), &
            merge('BOUSSINESQ_SAL_TIDES = True ', 'BOUSSINESQ_SAL_TIDES = False', variant == 2) ]
  if (stanley) lines = [ lines, eos_lines, [ character(len=60) :: 'RECONSTRUCT_FOR_PRESSURE = True', &
            'PRESSURE_RECONSTRUCTION_SCHEME = 1', 'REGRIDDING_COORDINATE_MODE = "ZSTAR"', &
            'ALE_COORDINATE_CONFIG = "UNIFORM"', 'STOCH_EOS = True', 'USE_STANLEY_PGF = True'] ]
  ! The variant with an equation of state and no reconstruction of the layers, which is also non-Boussinesq, has
  ! no Stanley parameterization, which is not available without the Boussinesq approximation.
  if (variant == 6) lines = [ lines, eos_lines, [ character(len=60) :: 'RECONSTRUCT_FOR_PRESSURE = False', &
            'REGRIDDING_COORDINATE_MODE = "ZSTAR"', 'ALE_COORDINATE_CONFIG = "UNIFORM"'] ]
  call init_pf(fx, st, "pf_ext_diags", lines, use_sal=.true., use_tides=.true.)
  bous = fx%GV%Boussinesq
  shifted = (bous .and. (variant /= 2))
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  IsB = fx%G%IscB ; IeB = fx%G%IecB ; JsB = fx%G%JscB ; JeB = fx%G%JecB ; nz = fx%GV%ke
  rho0 = fx%GV%Rho0*fx%US%R_to_kg_m3
  call check(error, abs(rho0 - 1030.0) > 1.0, &
             more="RHO_PGF_REF differs from RHO_0, so that a mix-up of the two changes the answers")
  if (eos) then
    call ALE_init(fx%PF, fx%G, fx%GV, fx%US, fx%G%max_depth, st%ALE_CSp)
    if (stanley) then
      ! A salinity that varies with depth would vary within the layers with the reconstruction.
      call set_eos_state(fx, st, 0.0, 0.0)
      allocate(st%tv%varT(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz), source=varT_degC2*fx%US%degC_to_C**2)
      do k=1,5 ; rho(k) = rho_eos(S_ref_ppt) ; enddo
    else
      call set_eos_state(fx, st, 0.0, ds_dk)
      do k=1,5 ; rho(k) = rho_eos(S_ref_ppt + ds_dk*real(k-1)) ; enddo
    endif
  else
    do k=1,5 ; rho(k) = fx%GV%Rlay(k) * fx%US%R_to_kg_m3 ; enddo
  endif
  if (variant == 1) then
    ! A uniform atmospheric pressure, which does not change the force, is used for the Stanley diagnostics.
    allocate(st%p_atm(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=p_atm_Pa*fx%US%Pa_to_RL2_T2)
  endif
  call check(error, associated(st%AD%sal_u) .and. associated(st%AD%sal_v), more="the SAL accelerations are stored")
  call check(error, associated(st%AD%tides_u) .and. associated(st%AD%tides_v), &
             more="the tidal accelerations are stored")
  if (.not.(associated(st%AD%sal_u) .and. associated(st%AD%sal_v) .and. associated(st%AD%tides_u) .and. &
            associated(st%AD%tides_v))) then
    call finish_pf(fx, st) ; return
  endif
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%h(i,j,1) = st%h(i,j,1) * ((1.0 + dh_frac_x*real(i - is)) + dh_frac_y*real(j - js))
  enddo ; enddo

  allocate(e_eq(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), e_tide_sal(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  call calc_tidal_forcing(fx%Time, e_eq, e_tide_sal, fx%G, fx%US, st%tides)
  sal_tide_max = 0.0
  do j=JsB,JeB+1 ; do i=IsB,IeB+1
    sal_tide_max = max(sal_tide_max, abs(e_tide_sal(i,j)*fx%US%Z_to_m))
  enddo ; enddo
  call check_real(error, sal_tide_max, 0.0, thr=0.0, &
                  more="the read-in tidal SAL is zero without TIDAL_SAL_FROM_FILE or USE_PREVIOUS_TIDES")
  t_post = set_time(post_secs)
  call enable_averaging(dt_s*fx%US%s_to_T, t_post, fx%diag)
  call run_pf(fx, st)
  call disable_averaging(fx%diag)

  ! The expected sea surface height, from the thickness of the layers and their densities without the Boussinesq
  ! approximation
  allocate(ssh(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
  do j=JsB,JeB+1 ; do i=IsB,IeB+1
    ssh(i,j) = -fx%G%bathyT(i,j)*fx%US%Z_to_m
    do k=1,nz
      if (bous) then
        ssh(i,j) = ssh(i,j) + st%h(i,j,k)*h_to_mks(fx)
      else
        ssh(i,j) = ssh(i,j) + st%h(i,j,k)*h_to_mks(fx) / rho(k)
      endif
    enddo
  enddo ; enddo
  do k=1,5
    fac(k) = 1.0 ; if (shifted) fac(k) = rho(k) / rho0
  enddo
  dm_x = dh_frac_x * layer_mks(fx) ; dm_y = dh_frac_y * layer_mks(fx)
  dx = fx%G%dxCu(IsB,js)*fx%US%L_to_m ; dy = fx%G%dyCv(is,JsB)*fx%US%L_to_m
  do k=1,5
    if (bous) then
      base_u(k) = -(rho(1) / rho0) * g_mks(fx) * dm_x / dx
      base_v(k) = -(rho(1) / rho0) * g_mks(fx) * dm_y / dy
    else
      base_u(k) = -(g_mks(fx) * dm_x / dx) / rho(k)
      base_v(k) = -(g_mks(fx) * dm_y / dy) / rho(k)
    endif
  enddo
  allocate(exp_salu(IsB:IeB,js:je,nz), exp_tideu(IsB:IeB,js:je,nz))
  allocate(exp_salv(is:ie,JsB:JeB,nz), exp_tidev(is:ie,JsB:JeB,nz))
  exp_salv(:,:,:) = 0.0 ; exp_tidev(:,:,:) = 0.0
  do k=1,nz ; do j=js,je ; do I=IsB,IeB
    exp_salu(I,j,k) = fac(k) * g_mks(fx) * (sal_scalar*(ssh(i+1,j) - ssh(i,j)) + &
                      (e_tide_sal(i+1,j) - e_tide_sal(i,j))*fx%US%Z_to_m) / (fx%G%dxCu(I,j)*fx%US%L_to_m)
    exp_tideu(I,j,k) = fac(k) * g_mks(fx) * (e_eq(i+1,j) - e_eq(i,j))*fx%US%Z_to_m / (fx%G%dxCu(I,j)*fx%US%L_to_m)
  enddo ; enddo ; enddo
  ! The meridional faces at the walls are masked and not checked.
  do k=1,nz ; do J=js,je-1 ; do i=is,ie
    exp_salv(i,J,k) = fac(k) * g_mks(fx) * (sal_scalar*(ssh(i,j+1) - ssh(i,j)) + &
                      (e_tide_sal(i,j+1) - e_tide_sal(i,j))*fx%US%Z_to_m) / (fx%G%dyCv(i,J)*fx%US%L_to_m)
    exp_tidev(i,J,k) = fac(k) * g_mks(fx) * (e_eq(i,j+1) - e_eq(i,j))*fx%US%Z_to_m / (fx%G%dyCv(i,J)*fx%US%L_to_m)
  enddo ; enddo ; enddo

  err_su = 0.0 ; err_tu = 0.0 ; err_bu = 0.0
  do k=1,nz ; do j=js,je ; do I=IsB,IeB
    err_su = max(err_su, abs(st%AD%sal_u(I,j,k)*fx%US%L_T2_to_m_s2 - exp_salu(I,j,k)))
    err_tu = max(err_tu, abs(st%AD%tides_u(I,j,k)*fx%US%L_T2_to_m_s2 - exp_tideu(I,j,k)))
    err_bu = max(err_bu, abs((st%PFu(I,j,k) - (st%AD%sal_u(I,j,k) + st%AD%tides_u(I,j,k))) * &
                             fx%US%L_T2_to_m_s2 - base_u(k)))
  enddo ; enddo ; enddo
  err_sv = 0.0 ; err_tv = 0.0 ; err_bv = 0.0
  do k=1,nz ; do J=js,je-1 ; do i=is,ie
    err_sv = max(err_sv, abs(st%AD%sal_v(i,J,k)*fx%US%L_T2_to_m_s2 - exp_salv(i,J,k)))
    err_tv = max(err_tv, abs(st%AD%tides_v(i,J,k)*fx%US%L_T2_to_m_s2 - exp_tidev(i,J,k)))
    err_bv = max(err_bv, abs((st%PFv(i,J,k) - (st%AD%sal_v(i,J,k) + st%AD%tides_v(i,J,k))) * &
                             fx%US%L_T2_to_m_s2 - base_v(k)))
  enddo ; enddo ; enddo
  scale_su = maxval(abs(exp_salu)) ; scale_tu = maxval(abs(exp_tideu)) ; scale_bu = maxval(abs(base_u))
  scale_sv = maxval(abs(exp_salv)) ; scale_tv = maxval(abs(exp_tidev)) ; scale_bv = maxval(abs(base_v))
  call check(error, (scale_tu > 1.0e-10) .and. (scale_tv > 1.0e-10), &
             more="the tide has a gradient to the east and to the north")
  call check_real(error, err_su / scale_su, 0.0, thr=1.0e-8, &
                  more="the stored zonal SAL acceleration is s*g*d(SSH)/dx, times rho_k/Rho0 if shifted")
  call check_real(error, err_tu / scale_tu, 0.0, thr=1.0e-8, &
                  more="the stored zonal tidal acceleration is g*d(e_eq)/dx, times rho_k/Rho0 if shifted")
  call check_real(error, err_bu / scale_bu, 0.0, thr=1.0e-8, &
                  more="the zonal force less the stored SAL and tidal accelerations is that of the tilted surface")
  call check_real(error, err_sv / scale_sv, 0.0, thr=1.0e-8, &
                  more="the stored meridional SAL acceleration is s*g*d(SSH)/dy, times rho_k/Rho0 if shifted")
  call check_real(error, err_tv / scale_tv, 0.0, thr=1.0e-8, &
                  more="the stored meridional tidal acceleration is g*d(e_eq)/dy, times rho_k/Rho0 if shifted")
  call check_real(error, err_bv / scale_bv, 0.0, thr=1.0e-8, &
                  more="the meridional force less the stored SAL and tidal accelerations is that of the "//&
                       "tilted surface")

  if (stanley) then
    allocate(e_tide(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    do j=JsB,JeB+1 ; do i=IsB,IeB+1
      e_tide(i,j) = (e_eq(i,j) + e_tide_sal(i,j))*fx%US%Z_to_m
    enddo ; enddo
    call check_stanley(error, fx, st, rho, ssh, e_tide, base_u, base_v, exp_salu, exp_tideu, exp_salv, exp_tidev)
    deallocate(e_tide)
  endif

  ! The expected values of the diagnostics in the file, in MKS units
  allocate(exp_esal(is:ie,js:je,1), exp_eq(is:ie,js:je,1), exp_tsal(is:ie,js:je,1), exp_etide(is:ie,js:je,1))
  allocate(exp_p(is:ie,js:je,nz), exp_rho(is:ie,js:je,nz), wet_t(is:ie,js:je))
  allocate(zero_u(IsB:IeB,js:je,nz), wet_u(IsB:IeB,js:je), zero_v(is:ie,JsB:JeB,nz), wet_v(is:ie,JsB:JeB))
  zero_u(:,:,:) = 0.0 ; zero_v(:,:,:) = 0.0
  do j=js,je ; do i=is,ie
    exp_esal(i,j,1) = sal_scalar * ssh(i,j)
    exp_eq(i,j,1) = e_eq(i,j)*fx%US%Z_to_m
    exp_tsal(i,j,1) = e_tide_sal(i,j)*fx%US%Z_to_m
    exp_etide(i,j,1) = (exp_esal(i,j,1) + exp_eq(i,j,1)) + exp_tsal(i,j,1)
    wet_t(i,j) = (fx%G%mask2dT(i,j) > 0.0)
    ! The pressure in the middle of each layer of p_stanley, with the atmospheric pressure of variant 1
    p_mid = 0.0 ; if (variant == 1) p_mid = p_atm_Pa
    do k=1,nz
      if (k > 1) p_mid = p_mid + 0.5*rho0*g_mks(fx)*st%h(i,j,k-1)*h_to_mks(fx)
      p_mid = p_mid + 0.5*rho0*g_mks(fx)*st%h(i,j,k)*h_to_mks(fx)
      exp_p(i,j,k) = p_mid
      exp_rho(i,j,k) = rho(k)
    enddo
  enddo ; enddo
  do j=js,je ; do I=IsB,IeB ; wet_u(I,j) = (fx%G%mask2dCu(I,j) > 0.0) ; enddo ; enddo
  do J=JsB,JeB ; do i=is,ie ; wet_v(i,J) = (fx%G%mask2dCv(i,J) > 0.0) ; enddo ; enddo
  call check(error, all(wet_t) .and. all(wet_u), more="every tracer point and zonal face is wet")
  call check(error, all(wet_v(:,js:je-1)), more="every interior meridional face is wet")

  note = ""
  if ((variant >= 4) .and. .not.(bous .or. fx%GV%semi_Boussinesq)) &
    note = " (bug #197: with TIDES_ANSWER_DATE <= 20230630 and SEMI_BOUSSINESQ = False, "//&
           "PressureForce_FV_nonBouss posts e_tidal from e_sal_and_tide, which it does not set)"
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call check_file(error, ncid, "e_sal", exp_esal, wet_t)
    call check_file(error, ncid, "e_tide_eq", exp_eq, wet_t)
    call check_file(error, ncid, "e_tide_sal", exp_tsal, wet_t)
    call check_file(error, ncid, "e_tidal", exp_etide, wet_t, note)
    call check_file(error, ncid, "SAL_u", exp_salu, wet_u)
    call check_file(error, ncid, "SAL_v", exp_salv, wet_v)
    call check_file(error, ncid, "tides_u", exp_tideu, wet_u)
    call check_file(error, ncid, "tides_v", exp_tidev, wet_v)
    call check_file(error, ncid, "MassWt_u", zero_u, wet_u)
    call check_file(error, ncid, "MassWt_v", zero_v, wet_v)
    if (stanley) then
      call check_file(error, ncid, "p_stanley", exp_p, wet_t)
      call check_file(error, ncid, "rho_pgf", exp_rho, wet_t)
      call check_file(error, ncid, "rho_stanley_pgf", exp_rho, wet_t)
    endif
    ierr = nf90_close(ncid)
  endif
  call remove_file("unit_test_diags.nc")

  deallocate(e_eq, e_tide_sal, ssh, exp_salu, exp_tideu, exp_salv, exp_tidev)
  deallocate(exp_esal, exp_eq, exp_tsal, exp_etide, exp_p, exp_rho, zero_u, zero_v, wet_t, wet_u, wet_v)
  if (stanley) then
    deallocate(st%tv%varT) ; st%tv%varT => NULL()
  endif
  call finish_pf(fx, st)
end subroutine test_diags

!> With the Stanley parameterization, change the equation of state to WRIGHT_FULL, find the force with no
!! temperature variance and with the variance varT_degC2, and check that the stored accelerations of layer k change
!! by drho/rho_k times their values with the linear equation of state, where drho = 0.5*d2rho/dT2*varT is the
!! Stanley correction to the density at the pressure of the middle of the layer, and that the rest of the force
!! changes by drho/rho_1 times that of the tilted surface, with drho at the pressure of the sea surface.  The
!! pressure of the equation of state in the integrals of the force is Rho0*g times the depth below the mean sea
!! level.  With answers before 20250201 the interfaces are moved down by the SAL and tidal heights before the
!! integrals are found, so the pressures are those of the moved interfaces.
subroutine check_stanley(error, fx, st, rho, ssh, e_tide, base_u, base_v, exp_salu, exp_tideu, exp_salv, exp_tidev)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  type(pf_state), target, intent(inout) :: st !< The state, whose equation of state this changes
  real, intent(in) :: rho(:) !< The densities of the layers with the linear equation of state [kg m-3]
  real, intent(in) :: ssh(fx%G%isd:,fx%G%jsd:) !< The sea surface height [m]
  real, intent(in) :: e_tide(fx%G%isd:,fx%G%jsd:) !< The tidal height, the sum of the equilibrium tide and the
                                !! read-in tidal SAL [m]
  real, intent(in) :: base_u(:) !< The zonal acceleration of the tilted surface with the linear equation of
                                !! state [m s-2]
  real, intent(in) :: base_v(:) !< The meridional acceleration of the tilted surface with the linear equation of
                                !! state [m s-2]
  real, intent(in) :: exp_salu(fx%G%IscB:,fx%G%jsc:,:)  !< The zonal SAL accelerations with the linear equation
                                                        !! of state [m s-2]
  real, intent(in) :: exp_tideu(fx%G%IscB:,fx%G%jsc:,:) !< The zonal tidal accelerations with the linear
                                                        !! equation of state [m s-2]
  real, intent(in) :: exp_salv(fx%G%isc:,fx%G%JscB:,:)  !< The meridional SAL accelerations with the linear
                                                        !! equation of state [m s-2]
  real, intent(in) :: exp_tidev(fx%G%isc:,fx%G%JscB:,:) !< The meridional tidal accelerations with the linear
                                                        !! equation of state [m s-2]
  ! Local variables
  real, allocatable :: PFu_a(:,:,:), salu_a(:,:,:), tideu_a(:,:,:) ! The zonal force and stored accelerations
                       ! with no temperature variance [L T-2 ~> m s-2]
  real, allocatable :: PFv_a(:,:,:), salv_a(:,:,:), tidev_a(:,:,:) ! The meridional force and stored
                       ! accelerations with no temperature variance [L T-2 ~> m s-2]
  real, allocatable :: p_lay(:,:,:) ! The pressure of the equation of state in the middle of the layers [Pa]
  real, allocatable :: p_top(:,:)   ! The pressure of the equation of state at the sea surface [Pa]
  real :: z_int        ! The height of an interface [m]
  real :: rho0_g       ! The Boussinesq reference density times gravity [kg m-2 s-2]
  real :: drho_k, drho_1 ! The Stanley corrections of the density in the middle of a layer and at the
                       ! sea surface on a face [kg m-3]
  real :: d_sal, d_tide, d_base ! The changes in the stored accelerations and the rest of the force with the
                       ! Stanley correction [m s-2]
  real :: err_su, err_tu, err_bu, err_sv, err_tv, err_bv ! The largest errors of the changes [m s-2]
  real :: scale_su, scale_tu, scale_bu, scale_sv, scale_tv, scale_bv ! The scales of the changes [m s-2]
  integer :: i, j, k, is, ie, js, je, IsB, IeB, JsB, JeB, nz
  logical :: moved ! True if the interfaces are moved by the SAL and tides before the integrals

  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  IsB = fx%G%IscB ; IeB = fx%G%IecB ; JsB = fx%G%JscB ; JeB = fx%G%JecB ; nz = fx%GV%ke
  moved = (variant >= 4)
  call EOS_manual_init(st%EOS, form_of_EOS=EOS_WRIGHT_FULL)
  st%tv%varT(:,:,:) = 0.0
  call run_pf(fx, st)
  allocate(PFu_a, source=st%PFu) ; allocate(salu_a, source=st%AD%sal_u) ; allocate(tideu_a, source=st%AD%tides_u)
  allocate(PFv_a, source=st%PFv) ; allocate(salv_a, source=st%AD%sal_v) ; allocate(tidev_a, source=st%AD%tides_v)
  st%tv%varT(:,:,:) = varT_degC2*fx%US%degC_to_C**2
  call run_pf(fx, st)

  allocate(p_lay(IsB:IeB+1,JsB:JeB+1,nz), p_top(IsB:IeB+1,JsB:JeB+1))
  rho0_g = fx%GV%Rho0*fx%US%R_to_kg_m3 * g_mks(fx)
  do j=JsB,JeB+1 ; do i=IsB,IeB+1
    z_int = -fx%G%bathyT(i,j)*fx%US%Z_to_m
    if (moved) z_int = z_int - (sal_scalar*ssh(i,j) + e_tide(i,j))
    do k=nz,1,-1
      p_lay(i,j,k) = rho0_g * (fx%G%meanSL(i,j)*fx%US%Z_to_m - (z_int + 0.5*st%h(i,j,k)*h_to_mks(fx)))
      z_int = z_int + st%h(i,j,k)*h_to_mks(fx)
    enddo
    p_top(i,j) = rho0_g * (fx%G%meanSL(i,j)*fx%US%Z_to_m - z_int)
  enddo ; enddo
  call check(error, stanley_drho(fx, st, p_top(is,js)) < 0.0, more="the density of WRIGHT_FULL is concave in "//&
             "temperature, so the Stanley correction makes the water lighter")

  err_su = 0.0 ; err_tu = 0.0 ; err_bu = 0.0 ; scale_su = 0.0 ; scale_tu = 0.0 ; scale_bu = 0.0
  do k=1,nz ; do j=js,je ; do I=IsB,IeB
    drho_k = stanley_drho(fx, st, 0.5*(p_lay(i,j,k) + p_lay(i+1,j,k)))
    drho_1 = stanley_drho(fx, st, 0.5*(p_top(i,j) + p_top(i+1,j)))
    d_sal = (st%AD%sal_u(I,j,k) - salu_a(I,j,k))*fx%US%L_T2_to_m_s2
    d_tide = (st%AD%tides_u(I,j,k) - tideu_a(I,j,k))*fx%US%L_T2_to_m_s2
    d_base = ((st%PFu(I,j,k) - PFu_a(I,j,k))*fx%US%L_T2_to_m_s2 - d_sal) - d_tide
    err_su = max(err_su, abs(d_sal - (drho_k / rho(k))*exp_salu(I,j,k)))
    err_tu = max(err_tu, abs(d_tide - (drho_k / rho(k))*exp_tideu(I,j,k)))
    err_bu = max(err_bu, abs(d_base - (drho_1 / rho(1))*base_u(k)))
    scale_su = max(scale_su, abs((drho_k / rho(k))*exp_salu(I,j,k)))
    scale_tu = max(scale_tu, abs((drho_k / rho(k))*exp_tideu(I,j,k)))
    scale_bu = max(scale_bu, abs((drho_1 / rho(1))*base_u(k)))
  enddo ; enddo ; enddo
  err_sv = 0.0 ; err_tv = 0.0 ; err_bv = 0.0 ; scale_sv = 0.0 ; scale_tv = 0.0 ; scale_bv = 0.0
  do k=1,nz ; do J=js,je-1 ; do i=is,ie
    drho_k = stanley_drho(fx, st, 0.5*(p_lay(i,j,k) + p_lay(i,j+1,k)))
    drho_1 = stanley_drho(fx, st, 0.5*(p_top(i,j) + p_top(i,j+1)))
    d_sal = (st%AD%sal_v(i,J,k) - salv_a(i,J,k))*fx%US%L_T2_to_m_s2
    d_tide = (st%AD%tides_v(i,J,k) - tidev_a(i,J,k))*fx%US%L_T2_to_m_s2
    d_base = ((st%PFv(i,J,k) - PFv_a(i,J,k))*fx%US%L_T2_to_m_s2 - d_sal) - d_tide
    err_sv = max(err_sv, abs(d_sal - (drho_k / rho(k))*exp_salv(i,J,k)))
    err_tv = max(err_tv, abs(d_tide - (drho_k / rho(k))*exp_tidev(i,J,k)))
    err_bv = max(err_bv, abs(d_base - (drho_1 / rho(1))*base_v(k)))
    scale_sv = max(scale_sv, abs((drho_k / rho(k))*exp_salv(i,J,k)))
    scale_tv = max(scale_tv, abs((drho_k / rho(k))*exp_tidev(i,J,k)))
    scale_bv = max(scale_bv, abs((drho_1 / rho(1))*base_v(k)))
  enddo ; enddo ; enddo
  call check_real(error, err_su / scale_su, 0.0, thr=1.0e-4, &
                  more="the Stanley correction changes the stored zonal SAL acceleration by drho/Rho0*g*d(e_sal)/dx")
  call check_real(error, err_tu / scale_tu, 0.0, thr=1.0e-4, &
                  more="the Stanley correction changes the stored zonal tidal acceleration by drho/Rho0*g*d(e_eq)/dx")
  call check_real(error, err_sv / scale_sv, 0.0, thr=1.0e-4, &
                  more="the Stanley correction changes the stored meridional SAL acceleration by "//&
                       "drho/Rho0*g*d(e_sal)/dy")
  call check_real(error, err_tv / scale_tv, 0.0, thr=1.0e-4, &
                  more="the Stanley correction changes the stored meridional tidal acceleration by "//&
                       "drho/Rho0*g*d(e_eq)/dy")
  ! When the interfaces are moved by heights that vary from cell to cell before the integrals are found, a
  ! compressible equation of state gives a density gradient along the layers, so the rest of the force has no
  ! simple form.
  if (.not.moved) then
    call check_real(error, err_bu / scale_bu, 0.0, thr=1.0e-4, &
                    more="the Stanley correction changes the rest of the zonal force by -drho_surf/Rho0*g*dm/dx")
    call check_real(error, err_bv / scale_bv, 0.0, thr=1.0e-4, &
                    more="the Stanley correction changes the rest of the meridional force by -drho_surf/Rho0*g*dm/dy")
  endif
  deallocate(PFu_a, salu_a, tideu_a, PFv_a, salv_a, tidev_a, p_lay, p_top)
end subroutine check_stanley

!> The Stanley correction to the density, 0.5*d2rho/dT2*varT, at the temperature and salinity of the state and a
!! pressure, with the second derivative found by centered finite differences of the density [kg m-3]
real function stanley_drho(fx, st, p_Pa)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  type(pf_state),          intent(in) :: st !< The state, with its equation of state
  real,                    intent(in) :: p_Pa !< The pressure [Pa]
  ! Local variables
  real :: rho_p, rho_c, rho_m ! The densities at temperatures above, at and below T_ref_C [R ~> kg m-3]
  real, parameter :: dT_fd = 0.5 ! The temperature step of the finite differences [degC]

  call calculate_density((T_ref_C + dT_fd)*fx%US%degC_to_C, S_ref_ppt*fx%US%ppt_to_S, p_Pa*fx%US%Pa_to_RL2_T2, &
                         rho_p, st%EOS)
  call calculate_density(T_ref_C*fx%US%degC_to_C, S_ref_ppt*fx%US%ppt_to_S, p_Pa*fx%US%Pa_to_RL2_T2, rho_c, st%EOS)
  call calculate_density((T_ref_C - dT_fd)*fx%US%degC_to_C, S_ref_ppt*fx%US%ppt_to_S, p_Pa*fx%US%Pa_to_RL2_T2, &
                         rho_m, st%EOS)
  stanley_drho = 0.5*varT_degC2 * ((rho_p - 2.0*rho_c) + rho_m)*fx%US%R_to_kg_m3 / dT_fd**2
end function stanley_drho

end module MOM_PressureForce_ext_diags_tests
