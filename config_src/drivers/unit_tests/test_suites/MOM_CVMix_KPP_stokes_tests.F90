! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the Stokes drift options of the CVMix K-Profile Parameterization wrapper: the Stokes similarity package
!! STOKES_MOST, which finds the boundary layer depth with an entrainment rule and a Stokes similarity parameter, and
!! the mixing of the Stokes drift STOKES_MIXING, which adds the Stokes shear to the bulk Richardson number and gives
!! the viscosity to the wave module.
!!
!! The tests use columns of five 10 m layers with a uniform temperature gradient and a linear equation of state, a
!! convective buoyancy flux that is all at the surface, and waves with two bands of wavenumber, whose Stokes drift
!! decays with depth.  The expected values come from the definitions of the quantities that the module returns: the
!! inverse square of the Langmuir number is the surface Stokes drift divided by the friction velocity, up to a limit
!! set by MIN_LANGMUIR, the buoyancy production of turbulent kinetic energy is proportional to the buoyancy flux and
!! the depth, and without Stokes drift there is no Stokes production.  The other checks compare runs with and without
!! Stokes drift, or with and without STOKES_MIXING.
module MOM_CVMix_KPP_stokes_tests

use MOM_CVMix_KPP, only : KPP_CS, register_KPP_restarts, KPP_init, KPP_compute_BLD, KPP_calculate, KPP_end
use MOM_CVMix_KPP, only : KPP_get_BLD, KPP_get_Lam2
use MOM_EOS, only : EOS_type, EOS_init
use MOM_restart, only : MOM_restart_CS
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_variables, only : thermo_var_ptrs
use MOM_wave_interface, only : wave_parameters_CS
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

integer, parameter :: nz = 5 !< The number of layers in the fixture grid
real, parameter :: dz_m = 10.0 !< The thickness of each layer [m]
real, parameter :: wavenum(2) = [0.05, 0.2] !< The wavenumbers of the two wave bands [m-1]
real, parameter :: la_min = 0.1 !< The value of MIN_LANGMUIR that the tests set, which is not the default of
                                !! 0.05, so that the limit on the inverse square of the Langmuir number is 100 [nondim]
real, parameter :: buoy_flux = -2.0e-7 !< The convective surface buoyancy flux [m2 s-3]

contains

!> Collect the tests of the Stokes drift options of KPP
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("Stokes similarity package gives the surface Langmuir number", test_most), &
    new_unittest("Stokes mixing gives the viscosity to the wave module", test_mixing) ]
end subroutine collect_tests

!> Set up the KPP with the given options, a column of temperature that decreases with depth and a uniform salinity, and
!! waves with two bands that have the given Stokes drift at the surface (in MKS units).  The Stokes drift of each
!! layer is the average over the layer of the drift of the bands, which decays with depth as exp(2 k z).
subroutine setup(error, fx, name, kpp_lines, CS, EOS, tv, T3, S3, Waves, us_band, vs_band)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  character(len=*),        intent(in)  :: name !< A name for the test
  character(len=*),        intent(in)  :: kpp_lines(:) !< The lines of the KPP parameter block
  type(KPP_CS), pointer                :: CS   !< The KPP control structure
  type(EOS_type), target,  intent(inout) :: EOS !< The equation of state
  type(thermo_var_ptrs),   intent(inout) :: tv !< The thermodynamic state
  real, allocatable, target, intent(inout) :: T3(:,:,:) !< Temperature [C ~> degC]
  real, allocatable, target, intent(inout) :: S3(:,:,:) !< Salinity [S ~> ppt]
  type(wave_parameters_CS), pointer    :: Waves !< The wave information
  real,                    intent(in)  :: us_band(2) !< The zonal Stokes drift of the bands at the surface [m s-1]
  real,                    intent(in)  :: vs_band(2) !< The meridional Stokes drift of the bands at the surface [m s-1]
  ! Local variables
  type(MOM_restart_CS), pointer :: restart_CSp => NULL() ! The restart structure, which is not used
  character(len=80), allocatable :: lines(:) ! The parameters of the test
  character(len=80) :: la_line ! The line that sets MIN_LANGMUIR
  logical :: use_kpp, pass ! The results of KPP_init
  real :: decay ! The average over a layer of the decay of the drift of a band with depth [nondim]
  real :: us_k, vs_k ! The zonal and meridional Stokes drift of a layer [m s-1]
  integer :: k, b, isd, ied, jsd, jed

  ! MIN_LANGMUIR is read outside of the KPP parameter block, and is not logged.
  write(la_line, '(a,f4.2)') 'MIN_LANGMUIR = ', la_min
  lines = [ character(len=80) :: 'USE_KPP = True', 'EQN_OF_STATE = "LINEAR"', la_line, 'KPP%', kpp_lines, '%KPP' ]
  call test_fixture_init(fx, name, lines)
  nullify(CS)
  call register_KPP_restarts(fx%G, fx%PF, restart_CSp, CS)
  use_kpp = KPP_init(fx%PF, fx%G, fx%GV, fx%US, fx%diag, fx%Time, CS, pass)
  call check(error, use_kpp, .true., more="KPP_init returns USE_KPP")
  call check(error, pass, .false., more="KPP_init returns the default PASSIVE = False")
  call EOS_init(fx%PF, EOS, fx%US)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  allocate(T3(isd:ied,jsd:jed,nz), S3(isd:ied,jsd:jed,nz), source=0.0)
  do k=1,nz
    T3(:,:,k) = (20.0 - 0.5 * real(k-1)) * fx%US%degC_to_C
    S3(:,:,k) = 35.0 * fx%US%ppt_to_S
  enddo
  tv%eqn_of_state => EOS ; tv%T => T3 ; tv%S => S3
  allocate(Waves)
  Waves%NumBands = 2
  allocate(Waves%WaveNum_Cen(2)) ; Waves%WaveNum_Cen(:) = wavenum(:) * fx%US%Z_to_m
  allocate(Waves%Ustk_Hb(isd:ied,jsd:jed,2), Waves%Vstk_Hb(isd:ied,jsd:jed,2))
  do b=1,2
    Waves%Ustk_Hb(:,:,b) = us_band(b) * fx%US%m_s_to_L_T ; Waves%Vstk_Hb(:,:,b) = vs_band(b) * fx%US%m_s_to_L_T
  enddo
  allocate(Waves%Us_x(fx%G%IsdB:fx%G%IedB,jsd:jed,nz), Waves%Us_y(isd:ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  do k=1,nz
    us_k = 0.0 ; vs_k = 0.0
    do b=1,2
      decay = (exp(-2.0 * wavenum(b) * (dz_m * real(k-1))) - exp(-2.0 * wavenum(b) * (dz_m * real(k)))) / &
              (2.0 * wavenum(b) * dz_m)
      us_k = us_k + us_band(b) * decay ; vs_k = vs_k + vs_band(b) * decay
    enddo
    Waves%Us_x(:,:,k) = us_k * fx%US%m_s_to_L_T ; Waves%Us_y(:,:,k) = vs_k * fx%US%m_s_to_L_T
  enddo
  allocate(Waves%omega_w2x(isd:ied,jsd:jed), source=0.3)
  ! KPP_calculate writes Waves%KvS at the nz+1 interfaces when KPP%STOKES_MIXING is true, so it is allocated here
  ! with nz+1 levels.  This setup is not reachable from the model (GitHub issue #151): MOM_wave_interface only
  ! allocates KvS, with GV%ke levels, under the wave module's own STOKES_MIXING parameter, which stops the model with
  ! a FATAL error.  So with KPP%STOKES_MIXING the model writes to an unallocated KvS, and if KvS were allocated as
  ! MOM_wave_interface does, the write at interface GV%ke+1 would be out of bounds.
  allocate(Waves%KvS(isd:ied,jsd:jed,nz+1), source=0.0)
end subroutine setup

!> Release the wave information and the KPP
subroutine finish(fx, CS, Waves)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(KPP_CS), pointer                  :: CS !< The KPP control structure
  type(wave_parameters_CS), pointer      :: Waves !< The wave information

  deallocate(Waves%WaveNum_Cen, Waves%Ustk_Hb, Waves%Vstk_Hb, Waves%Us_x, Waves%Us_y, Waves%omega_w2x, Waves%KvS)
  deallocate(Waves) ; nullify(Waves)
  call KPP_end(CS)
  call test_fixture_end(fx)
end subroutine finish

!> Find the boundary layer depth and the viscosity, with a friction velocity and a buoyancy flux at the surface
!! in MKS units, from a state at rest.  The buoyancy flux is all at the surface (non-solar), so it is zero at the
!! interfaces below and all of it is absorbed in the top layer.
subroutine run(fx, CS, tv, T3, S3, Waves, ustar_mks, B_mks, Kt, Ks, Kv)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(KPP_CS), pointer                  :: CS !< The KPP control structure
  type(thermo_var_ptrs),   intent(in)    :: tv !< The thermodynamic state
  real, allocatable,       intent(in)    :: T3(:,:,:) !< Temperature [C ~> degC]
  real, allocatable,       intent(in)    :: S3(:,:,:) !< Salinity [S ~> ppt]
  type(wave_parameters_CS), pointer      :: Waves !< The wave information
  real,                    intent(in)    :: ustar_mks !< The friction velocity [m s-1]
  real,                    intent(in)    :: B_mks !< The surface buoyancy flux [m2 s-3]
  real, allocatable, intent(out)         :: Kt(:,:,:) !< The diffusivity for heat [H Z T-1 ~> m2 s-1]
  real, allocatable, intent(out)         :: Ks(:,:,:) !< The diffusivity for salt [H Z T-1 ~> m2 s-1]
  real, allocatable, intent(out)         :: Kv(:,:,:) !< The viscosity [H Z T-1 ~> m2 s-1]
  ! Local variables
  real, allocatable :: h3(:,:,:) ! Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: u3(:,:,:), v3(:,:,:) ! Zonal and meridional velocities [L T-1 ~> m s-1]
  real, allocatable :: us(:,:) ! The friction velocity [Z T-1 ~> m s-1]
  real, allocatable :: bf3(:,:,:) ! The buoyancy flux at the interfaces [L2 T-3 ~> m2 s-3]
  real, allocatable :: nt(:,:,:) ! The non-local transport of heat [nondim]
  real, allocatable :: ns(:,:,:) ! The non-local transport of salt [nondim]
  integer :: isd, ied, jsd, jed

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  allocate(h3(isd:ied,jsd:jed,nz), source=dz_m * fx%GV%m_to_H)
  allocate(u3(fx%G%IsdB:fx%G%IedB,jsd:jed,nz), source=0.0)
  allocate(v3(isd:ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  allocate(us(isd:ied,jsd:jed), source=ustar_mks * (fx%US%m_to_Z * fx%US%T_to_s))
  allocate(bf3(isd:ied,jsd:jed,nz+1), source=0.0)
  bf3(:,:,1) = B_mks * (fx%US%m_to_L**2 * fx%US%T_to_s**3)
  allocate(Kt(isd:ied,jsd:jed,nz+1), Ks(isd:ied,jsd:jed,nz+1), Kv(isd:ied,jsd:jed,nz+1), source=0.0)
  allocate(nt(isd:ied,jsd:jed,nz+1), ns(isd:ied,jsd:jed,nz+1), source=0.0)
  call KPP_compute_BLD(CS, fx%G, fx%GV, fx%US, h3, T3, S3, u3, v3, tv, us, bf3, Waves)
  call KPP_calculate(CS, fx%G, fx%GV, fx%US, h3, tv, us, bf3, Kt, Ks, Kv, nt, ns, Waves)
end subroutine run

!> Test the Stokes similarity package with a weak drift, a strong drift and no drift: the inverse square of the
!! Langmuir number that it returns is the surface Stokes drift divided by the friction velocity, limited to
!! 1 / MIN_LANGMUIR^2, and zero without drift; the strong drift gives a depth from the entrainment rule; the drift
!! deepens the boundary layer; the buoyancy production of turbulent kinetic energy is proportional to the depth; and
!! the Stokes production and the Stokes similarity parameter are positive with drift and zero without it.
subroutine test_most(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(KPP_CS), pointer :: CS => NULL()
  type(EOS_type), target :: EOS
  type(thermo_var_ptrs) :: tv
  real, allocatable, target :: T3(:,:,:) ! Temperature [C ~> degC]
  real, allocatable, target :: S3(:,:,:) ! Salinity [S ~> ppt]
  real, allocatable :: Kt(:,:,:), Ks(:,:,:) ! The diffusivities for heat and salt [H Z T-1 ~> m2 s-1]
  real, allocatable :: Kv(:,:,:) ! The viscosity [H Z T-1 ~> m2 s-1]
  real, allocatable :: Lam2(:,:) ! The inverse square of the Langmuir number [nondim]
  real, allocatable :: BLD(:,:) ! The boundary layer depth [m]
  type(wave_parameters_CS), pointer :: Waves => NULL()
  real :: ustar ! The friction velocity [m s-1]
  real :: usurf, vsurf ! The zonal and meridional surface Stokes drift [m s-1]
  real :: bld_case(3) ! The boundary layer depth of each case [m]
  real :: pb_fac ! The buoyancy production of turbulent kinetic energy per unit of depth and of convective
                 ! buoyancy flux in cvmix_kpp_compute_StokesXi, 0.0893759 + 2 * 0.00215 * 4.7 [nondim]
  real :: tke_sum ! The sum of the shear, Stokes and buoyancy productions of turbulent kinetic energy [m3 s-3]
  character(len=40) :: label ! The case, for the failure messages
  integer :: i, j, case

  ustar = 0.01
  pb_fac = 0.0893759 + (2.0 * 0.00215) * 4.7
  do case=1,3
    select case (case)
    case (1) ; usurf = 0.12 ; vsurf = 0.05 ; label = "weak drift:"
    case (2) ; usurf = 4.0 ; vsurf = 3.0 ; label = "strong drift:"  ! The Langmuir number is below MIN_LANGMUIR.
    case default ; usurf = 0.0 ; vsurf = 0.0 ; label = "no drift:"
    end select
    call setup(error, fx, "kpp_most", [ character(len=60) :: 'STOKES_MOST = True' ], CS, EOS, tv, &
               T3, S3, Waves, [0.7*usurf, 0.3*usurf], [0.4*vsurf, 0.6*vsurf])
    call check(error, CS%StokesMOST, .true., more="the Stokes similarity package is on")
    allocate(Lam2(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), BLD(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    call run(fx, CS, tv, T3, S3, Waves, ustar, buoy_flux, Kt, Ks, Kv)
    call KPP_get_Lam2(CS, Lam2, fx%G, fx%US)
    call KPP_get_BLD(CS, BLD, fx%G, fx%US, 1.0)
    i = fx%G%isc ; j = fx%G%jsc
    bld_case(case) = BLD(i,j)
    ! This gives 13 for the weak drift, the limit 1 / 0.1^2 = 100 (500 without it) for the strong drift, and
    ! exactly 0 without drift, as the tolerance is relative.
    call check_real(error, Lam2(i,j), min(sqrt(usurf**2 + vsurf**2) / ustar, 1.0 / (la_min * la_min)), &
                    thr=1.0e-10, rel=.true., &
                    more=trim(label)//" the inverse square of the Langmuir number is Us / ustar, up to its limit")
    ! CS%ERdepth is a flag, 100 [nondim] where the entrainment rule set the depth and 0 elsewhere.  The depths of
    ! the entrainment rule for the weak drift and without drift are within the top layer, so for these the bulk
    ! Richardson number sets the depth.
    if (case == 2) then
      call check_real(error, CS%ERdepth(i,j), 100.0, thr=0.0, more=trim(label)//" the entrainment rule sets the depth")
    else
      call check_real(error, CS%RNdepth(i,j), 100.0, thr=0.0, &
                      more=trim(label)//" the bulk Richardson number sets the depth")
    endif
    ! With a convective flux that is all at the surface, the buoyancy production of turbulent kinetic energy in
    ! cvmix_kpp_compute_StokesXi is -B h (0.0893759 + 2 * 0.00215 * 4.7), with h the boundary layer depth.
    call check_real(error, CS%PB_TKE(i,j), (-buoy_flux * BLD(i,j)) * pb_fac, thr=1.0e-10, rel=.true., &
                    more=trim(label)//" the buoyancy production is proportional to the flux and the depth")
    tke_sum = (CS%PU_TKE(i,j) + CS%PS_TKE(i,j)) + CS%PB_TKE(i,j)
    call check_real(error, CS%StokesXI(i,j), CS%PS_TKE(i,j) / tke_sum, thr=1.0e-12, rel=.true., &
                    more=trim(label)//" the Stokes similarity parameter is the fraction of Stokes production")
    if (case == 3) then
      call check_real(error, CS%PS_TKE(i,j), 0.0, thr=0.0, more=trim(label)//" there is no Stokes production")
      call check_real(error, CS%PU_TKE(i,j), 0.0, thr=0.0, more=trim(label)//" at rest there is no shear production")
    else
      call check(error, CS%PS_TKE(i,j) > 0.0, .true., more=trim(label)//" the Stokes production is positive")
      call check(error, (CS%StokesXI(i,j) > 0.0) .and. (CS%StokesXI(i,j) < 1.0), .true., &
                 more=trim(label)//" the Stokes similarity parameter is between 0 and 1")
    endif
    call check(error, all(Kv(i,j,:) >= 0.0) .and. all(Kt(i,j,:) >= 0.0) .and. all(Ks(i,j,:) >= 0.0), .true., &
               more=trim(label)//" the diffusivities and viscosity are not negative")
    call check(error, Kv(i,j,2) > 0.0, .true., more=trim(label)//" there is mixing in the boundary layer")
    deallocate(Lam2, BLD, T3, S3)
    call finish(fx, CS, Waves)
  enddo
  ! The depth is never shallower than the top layer or deeper than the bottom, as the module limits it to these,
  ! so the Stokes drift is shown to reach the depth by comparing the depths with and without drift.  Without drift
  ! the depth is the top layer.
  call check(error, bld_case(1) > bld_case(3), .true., more="a weak drift deepens the boundary layer")
  call check(error, bld_case(2) > bld_case(3), .true., more="a strong drift deepens the boundary layer")
end subroutine test_most

!> Test STOKES_MIXING: the Stokes shear deepens the boundary layer and increases the viscosity, compared with the
!! same waves without STOKES_MIXING, and the viscosity that the module returns is also given to the wave module
subroutine test_mixing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(KPP_CS), pointer :: CS => NULL()
  type(EOS_type), target :: EOS
  type(thermo_var_ptrs) :: tv
  real, allocatable, target :: T3(:,:,:) ! Temperature [C ~> degC]
  real, allocatable, target :: S3(:,:,:) ! Salinity [S ~> ppt]
  real, allocatable :: Kt(:,:,:), Ks(:,:,:) ! The diffusivities for heat and salt [H Z T-1 ~> m2 s-1]
  real, allocatable :: Kv(:,:,:) ! The viscosity [H Z T-1 ~> m2 s-1]
  real, allocatable :: BLD(:,:) ! The boundary layer depth [m]
  type(wave_parameters_CS), pointer :: Waves => NULL()
  real :: bld_mix(2) ! The boundary layer depth without and with STOKES_MIXING [m]
  real :: kv_mix(2) ! The viscosity at the base of the top layer without and with STOKES_MIXING [m2 s-1]
  integer :: i, j, n

  do n=1,2
    if (n == 1) then
      call setup(error, fx, "kpp_stokes_mix", [ character(len=60) :: 'STOKES_MIXING = False' ], CS, EOS, tv, &
                 T3, S3, Waves, [0.4, 0.2], [0.2, 0.1])
    else
      call setup(error, fx, "kpp_stokes_mix", [ character(len=60) :: 'STOKES_MIXING = True' ], CS, EOS, tv, &
                 T3, S3, Waves, [0.4, 0.2], [0.2, 0.1])
    endif
    allocate(BLD(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
    call run(fx, CS, tv, T3, S3, Waves, 0.01, buoy_flux, Kt, Ks, Kv)
    call KPP_get_BLD(CS, BLD, fx%G, fx%US, 1.0)
    i = fx%G%isc ; j = fx%G%jsc
    bld_mix(n) = BLD(i,j)
    kv_mix(n) = Kv(i,j,2) * (fx%GV%H_to_m * fx%US%Z_to_m * fx%US%s_to_T)
    call check(error, maxval(Kv(i,j,:)) > 0.0, .true., more="the viscosity is positive")
    if (n == 2) then
      ! This checks that the viscosity is copied to Waves%KvS at all nz+1 interfaces.  Issue #151 is that the model
      ! does not allocate KvS like this.
      call check_real(error, maxval(abs(Waves%KvS(i,j,1:nz+1) - Kv(i,j,1:nz+1))), 0.0, thr=0.0, &
                      more="the wave module is given the viscosity of KPP")
    endif
    deallocate(BLD, T3, S3)
    call finish(fx, CS, Waves)
  enddo
  ! The Stokes shear lowers the bulk Richardson number, so the boundary layer is deeper and the mixing is stronger.
  call check(error, bld_mix(2) > bld_mix(1), .true., more="the Stokes shear deepens the boundary layer")
  call check(error, kv_mix(2) > kv_mix(1), .true., more="the Stokes shear increases the viscosity")
end subroutine test_mixing

end module MOM_CVMix_KPP_stokes_tests
