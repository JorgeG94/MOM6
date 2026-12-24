! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the forcing types.
!!
!! FMS stops a program that registers a requested diagnostic twice, so each driver runs a single test that registers
!! the diagnostics once.  The tests post fluxes and forces that are different in every cell (given in MKS units by
!! flux_mks), close the diagnostics, and read the output file back to check that the diagnostics in the file are the
!! fluxes, or the combinations of them that the descriptions give, in MKS units.  The expected values are calculated
!! here from the MKS fluxes and the formulas in forcing_diagnostics, not from the output of a run.  The diagnostic
!! handles are private to MOM_forcing_type, so the tests cannot turn them off, and instead check that the fluxes and
!! forces are not changed by posting them.
!!
!! - test_forcing_diags (test_MOM_forcing_type_diags, and test_MOM_forcing_type_diags_rescaled with dimensional
!!   rescaling, which tests the conversion factors) posts the diagnostics that register_forcing_type_diags registers
!!   with temperature and all of its options.
!! - test_enthalpy_diags (test_MOM_forcing_type_diags_enthalpy) posts with enthalpy=.true., so that net_heat_surface
!!   and heat_content_surfwater use heat_content_evap in place of heat_content_massout.
!! - test_notemp_diags (test_MOM_forcing_type_diags_notemp, rescaled) registers the diagnostics without temperature,
!!   which registers buoy and returns before the mass and heat fluxes are registered.
!! - test_vprec_ga (test_MOM_forcing_type_diags_vprec) fails until #243 is fixed: the area mean of vprec is
!!   registered as 'vrec_ga'.
!! - test_carbon_runoff (test_MOM_forcing_type_diags_carbon, rescaled) fails until #244 is fixed:
!!   carbon_content_lrunoff is registered with no conversion factor.
!! - test_lamult_rotate (test_MOM_forcing_type_diags_lamult) fails until #245 is fixed: allocate_forcing_type
!!   from a reference does not allocate lamult, rotate_forcing does not rotate it and deallocate_forcing_type does not
!!   deallocate it.
!!
!! The checks of the stresses assume symmetric memory, as in the .testing unit build: taux is read on all nx+1
!! u-faces and tauy on all ny+1 v-faces.  In an asymmetric build these checks would fail rather than pass silently.
module MOM_forcing_type_diags_tests

use MOM_diag_mediator, only : diag_mediator_end
use MOM_diag_mediator_tests, only : read_var, check_var, post_secs, missing
use MOM_forcing_type, only : forcing, mech_forcing, allocate_forcing_type, allocate_mech_forcing
use MOM_forcing_type, only : deallocate_forcing_type, deallocate_mech_forcing, forcing_diags, rotate_forcing
use MOM_forcing_type, only : register_forcing_type_diags, forcing_diagnostics, mech_forcing_diags
use MOM_grid, only : ocean_grid_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real_array
use MOM_time_manager, only : set_time, time_type
use MOM_variables, only : surface
use netcdf, only : nf90_open, nf90_close, nf90_nowrite, nf90_noerr
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_enthalpy_tests, collect_notemp_tests, collect_vprec_tests
public :: collect_carbon_tests, collect_lamult_tests

contains

!> Collect the test of the forcing diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("forcing diagnostics are the fluxes in MKS units", test_forcing_diags) ]
end subroutine collect_tests

!> Collect the test of the heat diagnostics when the coupler provides the enthalpy
subroutine collect_enthalpy_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("net_heat_surface and heat_content_surfwater use heat_content_evap with enthalpy", &
                         test_enthalpy_diags) ]
end subroutine collect_enthalpy_tests

!> Collect the test of the forcing diagnostics without temperature
subroutine collect_notemp_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("without temperature, buoy is registered and the mass and heat fluxes are not", &
                         test_notemp_diags) ]
end subroutine collect_notemp_tests

!> Collect the test of the area mean of the virtual precipitation, which fails until #243 is fixed
subroutine collect_vprec_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("the area mean of vprec is written as vprec_ga (#243)", test_vprec_ga) ]
end subroutine collect_vprec_tests

!> Collect the test of the carbon content of the liquid runoff, which fails with dimensional rescaling until
!! #244 is fixed
subroutine collect_carbon_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("carbon_content_lrunoff is written in MKS units (#244)", test_carbon_runoff) ]
end subroutine collect_carbon_tests

!> Collect the test of the Langmuir enhancement factor in a rotated copy of the fluxes, which fails until
!! #245 is fixed
subroutine collect_lamult_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("lamult is allocated, rotated and deallocated with the other fluxes (#245)", &
                         test_lamult_rotate) ]
end subroutine collect_lamult_tests

!> A pattern that is different in each cell, for 0-based cell indices, and is 1 in the cell at the origin [nondim]
real function pat(ii, jj)
  integer, intent(in) :: ii !< The zonal index of the cell, counted from zero
  integer, intent(in) :: jj !< The meridional index of the cell, counted from zero

  pat = 1.0 + 0.1*real(ii) + 0.05*real(jj)
end function pat

!> The value in MKS units of a field of the fluxes or forces in a cell, for 0-based cell indices: [kg m-2 s-1] for
!! the water, salt, carbon and dust fluxes, [W m-2] for the heat fluxes and the heat content of the water fluxes,
!! [J m-2] for frazil, [m s-1] for the friction velocities, [Pa] for the stress and pressure, [m2 s-2] for u10_sqr,
!! [m2 s-3] for the buoyancy flux, [kg m-2] for the mass of icebergs and the net mass in and out, [rad] for
!! omega_w2x and [nondim] for the fractions and lamult.  The evaporation, liquid and virtual precipitation and sea
!! ice melt are negative in some cells, zero in others and positive in the rest, each with a different pattern, so
!! that every branch of net_massout and net_massin is used [various]
real function flux_mks(name, ii, jj)
  character(len=*), intent(in) :: name !< The name of the field
  integer, intent(in) :: ii !< The zonal index of the cell, counted from zero
  integer, intent(in) :: jj !< The meridional index of the cell, counted from zero
  real :: v ! The value before the pattern is applied [various]

  select case (trim(name))
    ! Water, salt, carbon and dust fluxes [kg m-2 s-1]
    case ('lprec') ; v = 1.0e-5 * real(ii-jj)    ! Negative where jj > ii, zero where jj = ii
    case ('fprec') ; v = 2.0e-6
    case ('evap') ; v = 1.0e-5 * real(ii-1)      ! Negative in the first column, zero in the second
    case ('vprec') ; v = -2.0e-6 * real(2-ii)    ! Positive in the last column, zero in the third
    case ('lrunoff') ; v = 5.0e-7
    case ('frunoff') ; v = 3.0e-7
    case ('lrunoff_glc') ; v = 4.0e-7
    case ('frunoff_glc') ; v = 1.0e-7
    case ('seaice_melt') ; v = 1.0e-6 * real(jj-1) ! Negative in the first row, zero in the second
    case ('salt_flux') ; v = 1.0e-6
    case ('salt_flux_in') ; v = 4.0e-7
    case ('salt_flux_added') ; v = -2.0e-7
    case ('salt_left_behind') ; v = 6.0e-7
    case ('carbon_content_lrunoff') ; v = 2.0e-8
    case ('atm_fine_dust_flux') ; v = 1.0e-9
    case ('atm_coarse_dust_flux') ; v = 2.0e-9
    case ('atm_bc_flux') ; v = 3.0e-9
    case ('seaice_dust_flux') ; v = 4.0e-9
    case ('seaice_bc_flux') ; v = 5.0e-9
    ! Heat fluxes [W m-2]
    case ('sw') ; v = 200.0
    case ('sw_vis_dir') ; v = 60.0
    case ('sw_vis_dif') ; v = 40.0
    case ('sw_nir_dir') ; v = 70.0
    case ('sw_nir_dif') ; v = 30.0
    case ('lw') ; v = -50.0
    case ('latent') ; v = -80.0
    case ('sens') ; v = -10.0
    case ('seaice_melt_heat') ; v = 4.0
    case ('latent_evap_diag') ; v = -60.0
    case ('latent_fprec_diag') ; v = -15.0
    case ('latent_frunoff_diag') ; v = -4.0
    case ('latent_frunoff_glc_diag') ; v = -1.0
    case ('heat_content_lrunoff') ; v = 0.5
    case ('heat_content_frunoff') ; v = -0.25
    case ('heat_content_lrunoff_glc') ; v = 0.375
    case ('heat_content_frunoff_glc') ; v = -0.125
    case ('heat_content_lprec') ; v = 1.5
    case ('heat_content_fprec') ; v = -0.75
    case ('heat_content_vprec') ; v = 0.0625
    case ('heat_content_cond') ; v = 0.25
    case ('heat_content_evap') ; v = -7.0
    case ('heat_content_massout') ; v = -2.0
    case ('heat_content_massin') ; v = 1.25
    case ('heat_added') ; v = 3.0
    case ('BBL_tidal_dis') ; v = 2.0e-3
    ! Frazil heat over the day of the averaging interval [J m-2], 10 W m-2 at the origin
    case ('frazil') ; v = 8.64e5
    ! Friction velocities [m s-1], stress and pressure [Pa], wind speed squared [m2 s-2], buoyancy flux [m2 s-3]
    case ('ustar') ; v = 0.01
    case ('ustar_shelf') ; v = 0.02
    case ('ustar_berg') ; v = 0.03
    case ('tau_mag') ; v = 0.1
    case ('p_surf') ; v = 1.0e4
    case ('u10_sqr') ; v = 25.0
    case ('buoy') ; v = 1.0e-8
    ! Masses [kg m-2], an angle [rad] and fractions [nondim]
    case ('mass_berg') ; v = 100.0
    case ('netMassOut') ; v = -0.5
    case ('netMassIn') ; v = 0.7
    case ('omega_w2x') ; v = 0.3
    case ('area_berg') ; v = 0.05
    case ('frac_shelf_h') ; v = 0.2
    case ('ice_fraction') ; v = 0.4
    case default ; v = 0.0
  end select
  flux_mks = v * pat(ii, jj)
  ! The Langmuir enhancement factor has its own pattern.
  if (trim(name) == 'lamult') flux_mks = 1.0 + 0.01*real(ii)
end function flux_mks

!> Set a field, including its halos, to the values given by flux_mks times a scale factor
subroutine set_field(G, field, name, scale)
  type(ocean_grid_type), intent(in) :: G !< The ocean grid
  real, dimension(G%isd:,G%jsd:), intent(inout) :: field !< The field, in the units of the model [various]
  character(len=*), intent(in) :: name !< The name of the field in flux_mks
  real, intent(in) :: scale !< The factor that converts the MKS value to the units of the model [various]
  integer :: i, j

  do j=G%jsd,G%jed ; do i=G%isd,G%ied
    field(i,j) = scale * flux_mks(name, i-G%isc, j-G%jsc)
  enddo ; enddo
end subroutine set_field

!> The values that flux_mks gives for a field in the computational domain, as an (nx, ny, 1) array as in the
!! output file [various]
function mks_map(G, name) result(map)
  type(ocean_grid_type), intent(in) :: G !< The ocean grid
  character(len=*), intent(in) :: name !< The name of the field in flux_mks
  real, allocatable :: map(:,:,:) !< The values of the field in MKS units [various]
  integer :: i, j

  allocate(map(G%iec-G%isc+1, G%jec-G%jsc+1, 1))
  do j=G%jsc,G%jec ; do i=G%isc,G%iec
    map(i-G%isc+1,j-G%jsc+1,1) = flux_mks(name, i-G%isc, j-G%jsc)
  enddo ; enddo
end function mks_map

!> Allocate the fluxes, forces and surface state, and set every field that forcing_diagnostics and
!! mech_forcing_diags post to the values of flux_mks in the units of the model
subroutine set_fluxes(fx, fl, fo, sfc)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(forcing), intent(inout) :: fl !< The fluxes
  type(mech_forcing), intent(inout) :: fo !< The mechanical forcing
  type(surface), intent(inout) :: sfc !< The surface state, with frazil
  real :: mass ! The conversion of mass fluxes from MKS [R Z T-1 m2 s kg-1 ~> 1]
  real :: heat ! The conversion of heat fluxes from MKS [Q R Z T-1 m2 W-1 ~> 1]
  real :: vel ! The conversion of friction velocities from MKS [Z T-1 s m-1 ~> 1]
  integer :: i, j, is, js, isd, ied, jsd, jed

  is = fx%G%isc ; js = fx%G%jsc
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  mass = fx%US%kg_m2s_to_RZ_T ; heat = fx%US%W_m2_to_QRZ_T ; vel = fx%US%m_to_Z * fx%US%T_to_s

  call allocate_forcing_type(fx%G, fl, water=.true., heat=.true., ustar=.true., tau_mag=.true., press=.true., &
                             salt=.true., iceberg=.true., cfc=.true., waves=.true., lamult=.true., marbl=.true., &
                             carbon=.true.)
  call allocate_mech_forcing(fx%G, fo, stress=.true., iceberg=.true.)
  allocate(fl%sw_vis_dir(isd:ied,jsd:jed), fl%sw_vis_dif(isd:ied,jsd:jed), fl%sw_nir_dir(isd:ied,jsd:jed), &
           fl%sw_nir_dif(isd:ied,jsd:jed), source=0.0)
  ! Fields that are allocated only for some configurations of the coupler
  allocate(fl%heat_content_evap(isd:ied,jsd:jed), fl%heat_added(isd:ied,jsd:jed), fl%salt_flux_in(isd:ied,jsd:jed), &
           fl%salt_flux_added(isd:ied,jsd:jed), fl%salt_left_behind(isd:ied,jsd:jed), &
           fl%BBL_tidal_dis(isd:ied,jsd:jed), fl%ustar_shelf(isd:ied,jsd:jed), fl%frac_shelf_h(isd:ied,jsd:jed), &
           fl%omega_w2x(isd:ied,jsd:jed), fl%buoy(isd:ied,jsd:jed), source=0.0)
  allocate(sfc%frazil(isd:ied,jsd:jed), source=0.0)

  call set_field(fx%G, fl%lprec, 'lprec', mass)
  call set_field(fx%G, fl%fprec, 'fprec', mass)
  call set_field(fx%G, fl%evap, 'evap', mass)
  call set_field(fx%G, fl%vprec, 'vprec', mass)
  call set_field(fx%G, fl%lrunoff, 'lrunoff', mass)
  call set_field(fx%G, fl%frunoff, 'frunoff', mass)
  call set_field(fx%G, fl%lrunoff_glc, 'lrunoff_glc', mass)
  call set_field(fx%G, fl%frunoff_glc, 'frunoff_glc', mass)
  call set_field(fx%G, fl%seaice_melt, 'seaice_melt', mass)
  call set_field(fx%G, fl%salt_flux, 'salt_flux', mass)
  call set_field(fx%G, fl%salt_flux_in, 'salt_flux_in', mass)
  call set_field(fx%G, fl%salt_flux_added, 'salt_flux_added', mass)
  call set_field(fx%G, fl%salt_left_behind, 'salt_left_behind', mass)
  call set_field(fx%G, fl%carbon_content_lrunoff, 'carbon_content_lrunoff', mass)
  call set_field(fx%G, fl%atm_fine_dust_flux, 'atm_fine_dust_flux', mass)
  call set_field(fx%G, fl%atm_coarse_dust_flux, 'atm_coarse_dust_flux', mass)
  call set_field(fx%G, fl%atm_bc_flux, 'atm_bc_flux', mass)
  call set_field(fx%G, fl%seaice_dust_flux, 'seaice_dust_flux', mass)
  call set_field(fx%G, fl%seaice_bc_flux, 'seaice_bc_flux', mass)
  call set_field(fx%G, fl%sw, 'sw', heat)
  call set_field(fx%G, fl%sw_vis_dir, 'sw_vis_dir', heat)
  call set_field(fx%G, fl%sw_vis_dif, 'sw_vis_dif', heat)
  call set_field(fx%G, fl%sw_nir_dir, 'sw_nir_dir', heat)
  call set_field(fx%G, fl%sw_nir_dif, 'sw_nir_dif', heat)
  call set_field(fx%G, fl%lw, 'lw', heat)
  call set_field(fx%G, fl%latent, 'latent', heat)
  call set_field(fx%G, fl%sens, 'sens', heat)
  call set_field(fx%G, fl%seaice_melt_heat, 'seaice_melt_heat', heat)
  call set_field(fx%G, fl%latent_evap_diag, 'latent_evap_diag', heat)
  call set_field(fx%G, fl%latent_fprec_diag, 'latent_fprec_diag', heat)
  call set_field(fx%G, fl%latent_frunoff_diag, 'latent_frunoff_diag', heat)
  call set_field(fx%G, fl%latent_frunoff_glc_diag, 'latent_frunoff_glc_diag', heat)
  call set_field(fx%G, fl%heat_content_lrunoff, 'heat_content_lrunoff', heat)
  call set_field(fx%G, fl%heat_content_frunoff, 'heat_content_frunoff', heat)
  call set_field(fx%G, fl%heat_content_lrunoff_glc, 'heat_content_lrunoff_glc', heat)
  call set_field(fx%G, fl%heat_content_frunoff_glc, 'heat_content_frunoff_glc', heat)
  call set_field(fx%G, fl%heat_content_lprec, 'heat_content_lprec', heat)
  call set_field(fx%G, fl%heat_content_fprec, 'heat_content_fprec', heat)
  call set_field(fx%G, fl%heat_content_vprec, 'heat_content_vprec', heat)
  call set_field(fx%G, fl%heat_content_cond, 'heat_content_cond', heat)
  call set_field(fx%G, fl%heat_content_evap, 'heat_content_evap', heat)
  call set_field(fx%G, fl%heat_content_massout, 'heat_content_massout', heat)
  call set_field(fx%G, fl%heat_content_massin, 'heat_content_massin', heat)
  call set_field(fx%G, fl%heat_added, 'heat_added', heat)
  call set_field(fx%G, fl%BBL_tidal_dis, 'BBL_tidal_dis', 1.0 / (fx%US%L_to_Z**2 * fx%US%RZ3_T3_to_W_m2))
  call set_field(fx%G, sfc%frazil, 'frazil', fx%US%J_kg_to_Q * fx%US%kg_m3_to_R * fx%US%m_to_Z)
  call set_field(fx%G, fl%ustar, 'ustar', vel)
  call set_field(fx%G, fl%ustar_shelf, 'ustar_shelf', vel)
  call set_field(fx%G, fl%ustar_berg, 'ustar_berg', vel)
  call set_field(fx%G, fl%tau_mag, 'tau_mag', fx%US%Pa_to_RLZ_T2 * fx%US%L_to_Z)
  call set_field(fx%G, fl%p_surf, 'p_surf', fx%US%Pa_to_RL2_T2)
  call set_field(fx%G, fl%u10_sqr, 'u10_sqr', fx%US%m_to_L**2 * fx%US%T_to_s**2)
  call set_field(fx%G, fl%buoy, 'buoy', fx%US%m_to_L**2 * fx%US%T_to_s**3)
  call set_field(fx%G, fl%netMassOut, 'netMassOut', fx%GV%kg_m2_to_H)
  call set_field(fx%G, fl%netMassIn, 'netMassIn', fx%GV%kg_m2_to_H)
  call set_field(fx%G, fl%omega_w2x, 'omega_w2x', 1.0)
  call set_field(fx%G, fl%frac_shelf_h, 'frac_shelf_h', 1.0)
  call set_field(fx%G, fl%ice_fraction, 'ice_fraction', 1.0)
  call set_field(fx%G, fl%lamult, 'lamult', 1.0)
  call set_field(fx%G, fo%mass_berg, 'mass_berg', fx%US%kg_m3_to_R * fx%US%m_to_Z)
  call set_field(fx%G, fo%area_berg, 'area_berg', 1.0)
  ! The global adjustments and scalings are scalars.
  fl%saltFluxGlobalAdj = mass * 1.0e-7 ; fl%vPrecGlobalAdj = mass * (-3.0e-7) ; fl%netFWGlobalAdj = mass * 5.0e-7
  fl%saltFluxGlobalScl = 0.5 ; fl%vPrecGlobalScl = 0.25 ; fl%netFWGlobalScl = 0.125
  ! The averaging interval is a day.
  fl%dt_buoy_accum = 86400.0 * fx%US%s_to_T
  ! The stresses vary differently from the fluxes on the faces [Pa].
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
    fo%taux(i,j) = fx%US%Pa_to_RLZ_T2 * (0.05 + 0.01*real(i-is) + 0.001*real(j-js))
  enddo ; enddo
  do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    fo%tauy(i,j) = fx%US%Pa_to_RLZ_T2 * (-0.03 + 0.007*real(i-is) + 0.002*real(j-js))
  enddo ; enddo
end subroutine set_fluxes

!> Release the fluxes, forces and surface state of set_fluxes, including the fields that deallocate_forcing_type
!! does not release
subroutine free_fluxes(fl, fo, sfc)
  type(forcing), intent(inout) :: fl !< The fluxes
  type(mech_forcing), intent(inout) :: fo !< The mechanical forcing
  type(surface), intent(inout) :: sfc !< The surface state

  call deallocate_forcing_type(fl) ; call deallocate_mech_forcing(fo)
  if (associated(fl%tau_mag_gustless)) deallocate(fl%tau_mag_gustless)
  if (associated(fl%heat_content_vprec)) deallocate(fl%heat_content_vprec)
  if (associated(fl%salt_flux_in)) deallocate(fl%salt_flux_in)
  if (associated(fl%salt_flux_added)) deallocate(fl%salt_flux_added)
  if (associated(fl%salt_left_behind)) deallocate(fl%salt_left_behind)
  if (associated(fl%lamult)) deallocate(fl%lamult)
  if (allocated(sfc%frazil)) deallocate(sfc%frazil)
end subroutine free_fluxes

!> Open the diagnostic file after closing the diagnostics, with a failure if it cannot be opened
logical function open_diag_file(error, ncid)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer, intent(out) :: ncid !< The netCDF file
  integer :: ierr ! A netCDF error code

  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  open_diag_file = (ierr == nf90_noerr)
end function open_diag_file

!> Check that a scalar diagnostic in the file has the expected value, to a relative tolerance of 1e-6
subroutine check_scalar(error, ncid, name, expected)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer, intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: name !< The name of the diagnostic
  real, intent(in) :: expected !< The expected value [various]
  real, allocatable :: vals(:) ! The values of the diagnostic in the file [various]
  integer :: n ! The number of values in the file, or a negative number if it is not there

  call read_var(ncid, name, vals, n)
  call check(error, n == 1, more="the scalar "//trim(name)//" is in the file")
  if (n == 1) call check(error, abs(vals(1) - expected) <= 1.0e-6*abs(expected) + tiny(1.0), &
                         more="the scalar "//trim(name)//" is the integral or mean of the fluxes")
end subroutine check_scalar

!> Check the area integral and, if ga is not blank, the area mean of a field in the file.  The cells all have
!! the same area, so these are the sum of the field times the area of a cell and the mean of the field.
subroutine check_total(error, ncid, total, ga, map, area_m2)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer, intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: total !< The name of the area integral
  character(len=*), intent(in) :: ga !< The name of the area mean, or blank
  real, intent(in) :: map(:,:,:) !< The field in MKS units [a]
  real, intent(in) :: area_m2 !< The area of a cell [m2]

  call check_scalar(error, ncid, total, sum(map) * area_m2)
  if (len_trim(ga) > 0) call check_scalar(error, ncid, ga, sum(map) / real(size(map)))
end subroutine check_total

!> The diagnostics that register_forcing_type_diags registers are posted from fluxes and forces that are different in
!! every cell.  The values in the file are in MKS units:  the evaporation, precipitation, runoff, sea ice melt, heat
!! fluxes, salt flux, friction velocity and pressure are the fluxes themselves, the stress is that of the forces,
!! PRCmE is the sum of all of the water fluxes, precip is the liquid and frozen precipitation, net_massout is the sum of
!! the water fluxes that leave the ocean and net_massin the sum of those that enter it, the net heat fluxes and the
!! heat content of the surface water are the sums that forcing_diagnostics documents, and the totals and area means
!! are the integral and mean over the area of the cells.
subroutine test_forcing_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(forcing) :: fl ! The fluxes
  type(mech_forcing) :: fo ! The mechanical forcing
  type(forcing_diags) :: handles ! The handles of the diagnostics
  type(surface) :: sfc ! The surface state, with frazil
  type(time_type) :: t_post ! The time of the posts
  real, allocatable :: e(:,:,:) ! The expected values of a diagnostic in the file [various]
  real, allocatable :: precip(:,:,:), prcme(:,:,:), massout(:,:,:), massin(:,:,:) ! Combined mass fluxes
                                                                                  ! [kg m-2 s-1]
  real, allocatable :: coupler(:,:,:), surfwater(:,:,:), surface_net(:,:,:), lls(:,:,:) ! Combined heat fluxes [W m-2]
  real, allocatable :: before(:), after(:) ! The values of the fluxes before and after posting [various]
  real, allocatable :: vals(:) ! The values of a diagnostic in the file [various]
  real :: area_m2 ! The area of a cell [m2]
  real :: salt_in, salt_added, salt_tot ! The totals of the salt fluxes in the file [kg s-1], in different units
  real :: dt ! The averaging interval [T ~> s]
  integer :: i, j, is, ie, js, je, nx, ny, ncid, ierr
  integer :: n ! The number of values of a diagnostic in the file, or a negative number if it is not there

  call test_fixture_init(fx, "forcing_diags")
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  nx = ie - is + 1 ; ny = je - js + 1
  t_post = set_time(post_secs)
  dt = 86400.0 * fx%US%s_to_T
  area_m2 = fx%G%areaT(is,js) * fx%US%L_to_m**2

  call register_forcing_type_diags(fx%Time, fx%diag, fx%US, .true., handles, use_berg_fluxes=.true., use_waves=.true., &
                                   use_cfcs=.true., use_MARBL_tracers=.true., use_glc_runoff=.true., &
                                   use_carbon_runoff=.true.)
  call set_fluxes(fx, fl, fo, sfc)

  ! The fluxes that are saved before posting
  before = [ pack(fl%lprec, .true.), pack(fl%evap, .true.), pack(fl%sw, .true.), pack(fl%salt_flux, .true.), &
             pack(fl%ustar, .true.), pack(fo%taux, .true.), pack(fo%tauy, .true.) ]

  call forcing_diagnostics(fl, sfc, fx%G, fx%US, t_post, fx%diag, handles)
  call mech_forcing_diags(fo, dt, fx%G, t_post, fx%diag, handles)
  after = [ pack(fl%lprec, .true.), pack(fl%evap, .true.), pack(fl%sw, .true.), pack(fl%salt_flux, .true.), &
            pack(fl%ustar, .true.), pack(fo%taux, .true.), pack(fo%tauy, .true.) ]
  call check_real_array(error, after, before, thr=0.0, more="posting the diagnostics does not change the fluxes")

  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  if (.not.open_diag_file(error, ncid)) then
    call free_fluxes(fl, fo, sfc) ; call test_fixture_end(fx)
    return
  endif

  ! The fields that are posted as they are
  call check_var(error, ncid, "lprec", f('lprec'))
  call check_var(error, ncid, "fprec", f('fprec'))
  call check_var(error, ncid, "evap", f('evap'))
  call check_var(error, ncid, "vprec", f('vprec'))
  call check_var(error, ncid, "lrunoff", f('lrunoff'))
  call check_var(error, ncid, "frunoff", f('frunoff'))
  call check_var(error, ncid, "lrunoff_glc", f('lrunoff_glc'))
  call check_var(error, ncid, "frunoff_glc", f('frunoff_glc'))
  call check_var(error, ncid, "seaice_melt", f('seaice_melt'))
  call check_var(error, ncid, "massout_flux", f('netMassOut'))
  call check_var(error, ncid, "massin_flux", f('netMassIn'))
  call check_var(error, ncid, "SW", f('sw'))
  call check_var(error, ncid, "LW", f('lw'))
  call check_var(error, ncid, "latent", f('latent'))
  call check_var(error, ncid, "sensible", f('sens'))
  call check_var(error, ncid, "seaice_melt_heat", f('seaice_melt_heat'))
  call check_var(error, ncid, "latent_evap", f('latent_evap_diag'))
  call check_var(error, ncid, "latent_fprec_diag", f('latent_fprec_diag'))
  call check_var(error, ncid, "latent_frunoff", f('latent_frunoff_diag'))
  call check_var(error, ncid, "latent_frunoff_glc", f('latent_frunoff_glc_diag'))
  call check_var(error, ncid, "heat_content_lrunoff", f('heat_content_lrunoff'))
  call check_var(error, ncid, "heat_content_frunoff", f('heat_content_frunoff'))
  call check_var(error, ncid, "heat_content_lrunoff_glc", f('heat_content_lrunoff_glc'))
  call check_var(error, ncid, "heat_content_frunoff_glc", f('heat_content_frunoff_glc'))
  call check_var(error, ncid, "heat_content_lprec", f('heat_content_lprec'))
  call check_var(error, ncid, "heat_content_fprec", f('heat_content_fprec'))
  call check_var(error, ncid, "heat_content_vprec", f('heat_content_vprec'))
  call check_var(error, ncid, "heat_content_cond", f('heat_content_cond'))
  call check_var(error, ncid, "heat_content_evap", f('heat_content_evap'))
  call check_var(error, ncid, "heat_content_massout", f('heat_content_massout'))
  call check_var(error, ncid, "heat_content_massin", f('heat_content_massin'))
  call check_var(error, ncid, "heat_added", f('heat_added'))
  call check_var(error, ncid, "salt_flux", f('salt_flux'))
  call check_var(error, ncid, "salt_flux_in", f('salt_flux_in'))
  call check_var(error, ncid, "salt_flux_added", f('salt_flux_added'))
  call check_var(error, ncid, "salt_left_behind", f('salt_left_behind'))
  call check_var(error, ncid, "ATM_FINE_DUST_FLUX_CPL", f('atm_fine_dust_flux'))
  call check_var(error, ncid, "ATM_COARSE_DUST_FLUX_CPL", f('atm_coarse_dust_flux'))
  call check_var(error, ncid, "ATM_BLACK_CARBON_FLUX_CPL", f('atm_bc_flux'))
  call check_var(error, ncid, "SEAICE_DUST_FLUX_CPL", f('seaice_dust_flux'))
  call check_var(error, ncid, "SEAICE_BLACK_CARBON_FLUX_CPL", f('seaice_bc_flux'))
  ! carbon_content_lrunoff is checked by test_carbon_runoff, as it is written in the units of the model
  ! (#244), which would fail this test in the rescaled driver.
  call check_var(error, ncid, "ustar", f('ustar'))
  call check_var(error, ncid, "ustar_ice_cover", f('ustar_shelf'))
  call check_var(error, ncid, "ustar_berg", f('ustar_berg'))
  call check_var(error, ncid, "tau_mag", f('tau_mag'))
  call check_var(error, ncid, "p_surf", f('p_surf'))
  call check_var(error, ncid, "TKE_tidal", f('BBL_tidal_dis'))
  call check_var(error, ncid, "u10_sqr", f('u10_sqr'))
  call check_var(error, ncid, "omega_w2x", f('omega_w2x'))
  call check_var(error, ncid, "frac_ice_cover", f('frac_shelf_h'))
  call check_var(error, ncid, "ice_fraction", f('ice_fraction'))
  ! lamult is posted whenever it is registered, with no check that fluxes%lamult is associated.  When it is not (in
  ! the NUOPC cap with a WAVE_METHOD other than EFACTOR, or in the rotated copy of the fluxes, #245),
  ! post_data stops the model with a FATAL error about the size of the array, so that case is not tested.
  call check_var(error, ncid, "lamult", f('lamult'))
  call check_var(error, ncid, "mass_berg", f('mass_berg'))
  call check_var(error, ncid, "area_berg", f('area_berg'))

  ! The combinations of the mass fluxes.  The water fluxes that are negative leave the ocean.
  precip = f('lprec') + f('fprec')
  prcme = ((precip + f('evap')) + (f('vprec') + f('seaice_melt'))) + &
          ((f('lrunoff') + f('frunoff')) + (f('lrunoff_glc') + f('frunoff_glc')))
  massout = (min(f('evap'), 0.0) + min(f('lprec'), 0.0)) + (min(f('vprec'), 0.0) + min(f('seaice_melt'), 0.0))
  massin = (((f('fprec') + f('lrunoff')) + (f('frunoff') + f('lrunoff_glc'))) + f('frunoff_glc')) + &
           ((max(f('lprec'), 0.0) + max(f('vprec'), 0.0)) + (max(f('evap'), 0.0) + max(f('seaice_melt'), 0.0)))
  call check_var(error, ncid, "precip", precip)
  call check_var(error, ncid, "PRCmE", prcme)
  call check_var(error, ncid, "net_massout", massout)
  call check_var(error, ncid, "net_massin", massin)

  ! The combinations of the heat fluxes.  The frazil heat is released over the averaging interval of a day, and
  ! without enthalpy from the coupler the heat content of the water that leaves the ocean is heat_content_massout.
  lls = (f('lw') + f('latent')) + f('sens')
  coupler = (lls + f('sw')) + f('seaice_melt_heat')
  surfwater = (((f('heat_content_lrunoff') + f('heat_content_frunoff')) + &
                (f('heat_content_lrunoff_glc') + f('heat_content_frunoff_glc'))) + &
               ((f('heat_content_lprec') + f('heat_content_fprec')) + &
                (f('heat_content_vprec') + f('heat_content_cond')))) + f('heat_content_massout')
  surface_net = (coupler + f('frazil') / 86400.0) + (surfwater + f('heat_added'))
  call check_var(error, ncid, "LwLatSens", lls)
  call check_var(error, ncid, "net_heat_coupler", coupler)
  call check_var(error, ncid, "heat_content_surfwater", surfwater)
  call check_var(error, ncid, "net_heat_surface", surface_net)
  e = (f('heat_content_lrunoff') + f('heat_content_frunoff')) + &
      (f('heat_content_lrunoff_glc') + f('heat_content_frunoff_glc'))
  call check_var(error, ncid, "hfrunoffds", e)
  e = (f('heat_content_lprec') + f('heat_content_fprec')) + f('heat_content_cond')
  call check_var(error, ncid, "hfrainds", e)
  call check_var(error, ncid, "sw_vis", f('sw_vis_dir') + f('sw_vis_dif'))
  call check_var(error, ncid, "sw_nir", f('sw_nir_dir') + f('sw_nir_dif'))

  ! The stress on the u-faces, which are the faces from the west of the first cell to the east of the last, are
  ! all open.  The v-faces on the walls in the south and north are closed, so they are missing in the file.
  deallocate(e) ; allocate(e(nx+1,ny,1))
  do j=js,je ; do i=fx%G%IscB,fx%G%IecB
    e(i-fx%G%IscB+1,j-js+1,1) = 0.05 + 0.01*real(i-is) + 0.001*real(j-js)
  enddo ; enddo
  call check_var(error, ncid, "taux", e)
  deallocate(e) ; allocate(e(nx,ny+1,1))
  do j=fx%G%JscB,fx%G%JecB ; do i=is,ie
    e(i-is+1,j-fx%G%JscB+1,1) = -0.03 + 0.007*real(i-is) + 0.002*real(j-js)
  enddo ; enddo
  e(:,1,1) = missing ; e(:,ny+1,1) = missing
  call check_var(error, ncid, "tauy", e)

  ! The totals and means over the area of the cells
  call check_total(error, ncid, "total_evap", "evap_ga", f('evap'), area_m2)
  call check_total(error, ncid, "total_lprec", "lprec_ga", f('lprec'), area_m2)
  call check_total(error, ncid, "total_fprec", "fprec_ga", f('fprec'), area_m2)
  call check_total(error, ncid, "total_precip", "precip_ga", precip, area_m2)
  ! The area mean of vprec is registered as 'vrec_ga' (#243).  The driver requests it by that name so that
  ! the code that posts it runs, but its value is checked as vprec_ga by test_vprec_ga, so that this test does not
  ! depend on the wrong name.
  call check_total(error, ncid, "total_vprec", "", f('vprec'), area_m2)
  call check_total(error, ncid, "total_lrunoff", "", f('lrunoff'), area_m2)
  call check_total(error, ncid, "total_frunoff", "", f('frunoff'), area_m2)
  call check_total(error, ncid, "total_lrunoff_glc", "", f('lrunoff_glc'), area_m2)
  call check_total(error, ncid, "total_frunoff_glc", "", f('frunoff_glc'), area_m2)
  call check_total(error, ncid, "total_icemelt", "", f('seaice_melt'), area_m2)
  call check_total(error, ncid, "total_PRCmE", "PRCmE_ga", prcme, area_m2)
  call check_total(error, ncid, "total_net_massout", "", massout, area_m2)
  call check_total(error, ncid, "total_net_massin", "", massin, area_m2)
  call check_total(error, ncid, "total_heat_content_lrunoff", "", f('heat_content_lrunoff'), area_m2)
  call check_total(error, ncid, "total_heat_content_frunoff", "", f('heat_content_frunoff'), area_m2)
  call check_total(error, ncid, "total_heat_content_lrunoff_glc", "", f('heat_content_lrunoff_glc'), area_m2)
  call check_total(error, ncid, "total_heat_content_frunoff_glc", "", f('heat_content_frunoff_glc'), area_m2)
  call check_total(error, ncid, "total_heat_content_lprec", "", f('heat_content_lprec'), area_m2)
  call check_total(error, ncid, "total_heat_content_fprec", "", f('heat_content_fprec'), area_m2)
  call check_total(error, ncid, "total_heat_content_vprec", "", f('heat_content_vprec'), area_m2)
  call check_total(error, ncid, "total_heat_content_cond", "", f('heat_content_cond'), area_m2)
  call check_total(error, ncid, "total_heat_content_evap", "", f('heat_content_evap'), area_m2)
  call check_total(error, ncid, "total_heat_content_massout", "", f('heat_content_massout'), area_m2)
  call check_total(error, ncid, "total_heat_content_massin", "", f('heat_content_massin'), area_m2)
  call check_total(error, ncid, "total_heat_content_surfwater", "", surfwater, area_m2)
  call check_total(error, ncid, "total_net_heat_coupler", "net_heat_coupler_ga", coupler, area_m2)
  call check_total(error, ncid, "total_net_heat_surface", "net_heat_surface_ga", surface_net, area_m2)
  call check_total(error, ncid, "total_sw", "sw_ga", f('sw'), area_m2)
  call check_total(error, ncid, "total_LwLatSens", "LwLatSens_ga", lls, area_m2)
  call check_total(error, ncid, "total_lw", "lw_ga", f('lw'), area_m2)
  call check_total(error, ncid, "total_lat", "lat_ga", f('latent'), area_m2)
  call check_total(error, ncid, "total_sens", "sens_ga", f('sens'), area_m2)
  call check_total(error, ncid, "total_lat_evap", "", f('latent_evap_diag'), area_m2)
  call check_total(error, ncid, "total_lat_fprec", "", f('latent_fprec_diag'), area_m2)
  call check_total(error, ncid, "total_lat_frunoff", "", f('latent_frunoff_diag'), area_m2)
  call check_total(error, ncid, "total_lat_frunoff_glc", "", f('latent_frunoff_glc_diag'), area_m2)
  call check_total(error, ncid, "total_heat_adjustment", "", f('heat_added'), area_m2)
  call check_total(error, ncid, "total_seaice_melt_heat", "", f('seaice_melt_heat'), area_m2)
  ! The global adjustments and scalings are scalars [kg m-2 s-1] and [nondim].
  call check_scalar(error, ncid, "salt_flux_global_restoring_adjustment", 1.0e-7)
  call check_scalar(error, ncid, "vprec_global_adjustment", -3.0e-7)
  call check_scalar(error, ncid, "net_fresh_water_global_adjustment", 5.0e-7)
  call check_scalar(error, ncid, "salt_flux_global_restoring_scaling", 0.5)
  call check_scalar(error, ncid, "vprec_global_scaling", 0.25)
  call check_scalar(error, ncid, "net_fresh_water_global_scaling", 0.125)
  ! The totals of the salt fluxes are posted in different units from the maps of the fluxes (a factor of 1e-3 less
  ! than the area integral of the map, see the report on the tests), so only their ratios, which are those of the
  ! fluxes, are checked.
  call read_var(ncid, "total_salt_Flux_In", vals, n)
  salt_in = vals(1)
  call read_var(ncid, "total_salt_Flux_Added", vals, n)
  salt_added = vals(1)
  call read_var(ncid, "total_salt_flux", vals, n)
  salt_tot = vals(1)
  call check(error, abs(salt_in/salt_added + 2.0) < 1.0e-6, more="the salt fluxes in and added have the ratio of -2")
  call check(error, abs(salt_in/salt_tot - 0.4) < 1.0e-6, more="the salt flux in is 0.4 of the total salt flux")
  ierr = nf90_close(ncid)

  call free_fluxes(fl, fo, sfc)
  call test_fixture_end(fx)

contains

  !> The values of a field of flux_mks in the computational domain [various]
  function f(name)
    character(len=*), intent(in) :: name !< The name of the field in flux_mks
    real, allocatable :: f(:,:,:) !< The field in MKS units, as in the file [various]

    f = mks_map(fx%G, name)
  end function f

end subroutine test_forcing_diags

!> With enthalpy from the coupler, net_heat_surface and heat_content_surfwater (and their totals and mean) include
!! the heat content of the evaporation, heat_content_evap, and not heat_content_massout, although both are
!! allocated here with different values.
subroutine test_enthalpy_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(forcing) :: fl ! The fluxes
  type(mech_forcing) :: fo ! The mechanical forcing
  type(forcing_diags) :: handles ! The handles of the diagnostics
  type(surface) :: sfc ! The surface state, with frazil
  type(time_type) :: t_post ! The time of the posts
  real, allocatable :: surfwater(:,:,:), surface_net(:,:,:) ! Combined heat fluxes [W m-2]
  real :: area_m2 ! The area of a cell [m2]
  integer :: ncid, ierr

  call test_fixture_init(fx, "forcing_diags_enthalpy")
  t_post = set_time(post_secs)
  area_m2 = fx%G%areaT(fx%G%isc,fx%G%jsc) * fx%US%L_to_m**2
  call register_forcing_type_diags(fx%Time, fx%diag, fx%US, .true., handles, use_glc_runoff=.true.)
  call set_fluxes(fx, fl, fo, sfc)
  call forcing_diagnostics(fl, sfc, fx%G, fx%US, t_post, fx%diag, handles, enthalpy=.true.)
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  if (.not.open_diag_file(error, ncid)) then
    call free_fluxes(fl, fo, sfc) ; call test_fixture_end(fx)
    return
  endif

  surfwater = (((f('heat_content_lrunoff') + f('heat_content_frunoff')) + &
                (f('heat_content_lrunoff_glc') + f('heat_content_frunoff_glc'))) + &
               ((f('heat_content_lprec') + f('heat_content_fprec')) + &
                (f('heat_content_vprec') + f('heat_content_cond')))) + f('heat_content_evap')
  surface_net = ((((f('lw') + f('latent')) + f('sens')) + (f('sw') + f('seaice_melt_heat'))) + &
                 f('frazil') / 86400.0) + (surfwater + f('heat_added'))
  call check_var(error, ncid, "heat_content_surfwater", surfwater)
  call check_var(error, ncid, "net_heat_surface", surface_net)
  call check_total(error, ncid, "total_heat_content_surfwater", "", surfwater, area_m2)
  call check_total(error, ncid, "total_net_heat_surface", "net_heat_surface_ga", surface_net, area_m2)
  ierr = nf90_close(ncid)

  call free_fluxes(fl, fo, sfc)
  call test_fixture_end(fx)

contains

  !> The values of a field of flux_mks in the computational domain [various]
  function f(name)
    character(len=*), intent(in) :: name !< The name of the field in flux_mks
    real, allocatable :: f(:,:,:) !< The field in MKS units, as in the file [various]

    f = mks_map(fx%G, name)
  end function f

end subroutine test_enthalpy_diags

!> Without temperature, register_forcing_type_diags registers the stresses, friction velocity, pressure, tidal
!! dissipation and buoyancy flux, and returns before it registers the mass, heat and wave diagnostics, which are
!! then not in the file although they are requested and posted.
subroutine test_notemp_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(forcing) :: fl ! The fluxes
  type(mech_forcing) :: fo ! The mechanical forcing
  type(forcing_diags) :: handles ! The handles of the diagnostics
  type(surface) :: sfc ! The surface state, with frazil
  type(time_type) :: t_post ! The time of the posts
  real, allocatable :: vals(:) ! The values of a diagnostic in the file [various]
  integer :: ncid, ierr, k
  integer :: n ! The number of values of a diagnostic in the file, or a negative number if it is not there
  character(len=16), parameter :: absent(5) = [ 'PRCmE           ', 'SW              ', 'net_heat_surface', &
                                                'total_evap      ', 'lamult          ' ] ! Unregistered names

  call test_fixture_init(fx, "forcing_diags_notemp")
  t_post = set_time(post_secs)
  call register_forcing_type_diags(fx%Time, fx%diag, fx%US, .false., handles, use_waves=.true.)
  call set_fluxes(fx, fl, fo, sfc)
  call forcing_diagnostics(fl, sfc, fx%G, fx%US, t_post, fx%diag, handles)
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  if (.not.open_diag_file(error, ncid)) then
    call free_fluxes(fl, fo, sfc) ; call test_fixture_end(fx)
    return
  endif

  call check_var(error, ncid, "buoy", mks_map(fx%G, 'buoy'))
  call check_var(error, ncid, "ustar", mks_map(fx%G, 'ustar'))
  call check_var(error, ncid, "tau_mag", mks_map(fx%G, 'tau_mag'))
  call check_var(error, ncid, "p_surf", mks_map(fx%G, 'p_surf'))
  call check_var(error, ncid, "TKE_tidal", mks_map(fx%G, 'BBL_tidal_dis'))
  do k=1,size(absent)
    call read_var(ncid, trim(absent(k)), vals, n)
    call check(error, n < 0, more=trim(absent(k))//" is not registered without temperature")
  enddo
  ierr = nf90_close(ncid)

  call free_fluxes(fl, fo, sfc)
  call test_fixture_end(fx)
end subroutine test_notemp_diags

!> The area mean of the virtual precipitation is written as vprec_ga, like its siblings total_vprec and
!! heat_content_vprec and its handle id_vprec_ga, with the same mean as the area integral total_vprec.  This fails
!! until #243 is fixed, as it is registered as 'vrec_ga' (MOM_forcing_type.F90, register_forcing_type_diags).
subroutine test_vprec_ga(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(forcing) :: fl ! The fluxes
  type(mech_forcing) :: fo ! The mechanical forcing
  type(forcing_diags) :: handles ! The handles of the diagnostics
  type(surface) :: sfc ! The surface state, with frazil
  type(time_type) :: t_post ! The time of the posts
  real, allocatable :: vprec(:,:,:) ! The virtual precipitation [kg m-2 s-1]
  integer :: ncid, ierr

  call test_fixture_init(fx, "forcing_diags_vprec")
  t_post = set_time(post_secs)
  call register_forcing_type_diags(fx%Time, fx%diag, fx%US, .true., handles)
  call set_fluxes(fx, fl, fo, sfc)
  call forcing_diagnostics(fl, sfc, fx%G, fx%US, t_post, fx%diag, handles)
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  if (.not.open_diag_file(error, ncid)) then
    call free_fluxes(fl, fo, sfc) ; call test_fixture_end(fx)
    return
  endif
  vprec = mks_map(fx%G, 'vprec')
  call check_total(error, ncid, "total_vprec", "", vprec, fx%G%areaT(fx%G%isc,fx%G%jsc) * fx%US%L_to_m**2)
  call check_scalar(error, ncid, "vprec_ga", sum(vprec) / real(size(vprec)))
  ierr = nf90_close(ncid)

  call free_fluxes(fl, fo, sfc)
  call test_fixture_end(fx)
end subroutine test_vprec_ga

!> The carbon content of the liquid runoff [R Z T-1 ~> kg m-2 s-1] is written in kg m-2 s-1, its registered units.
!! This fails in the rescaled driver until #244 is fixed, as it is registered with no conversion factor
!! (MOM_forcing_type.F90, register_forcing_type_diags), so it is written in the units of the model.
subroutine test_carbon_runoff(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(forcing) :: fl ! The fluxes
  type(mech_forcing) :: fo ! The mechanical forcing
  type(forcing_diags) :: handles ! The handles of the diagnostics
  type(surface) :: sfc ! The surface state, with frazil
  type(time_type) :: t_post ! The time of the posts
  integer :: ncid, ierr

  call test_fixture_init(fx, "forcing_diags_carbon")
  t_post = set_time(post_secs)
  call register_forcing_type_diags(fx%Time, fx%diag, fx%US, .true., handles, use_carbon_runoff=.true.)
  call set_fluxes(fx, fl, fo, sfc)
  call forcing_diagnostics(fl, sfc, fx%G, fx%US, t_post, fx%diag, handles)
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  if (.not.open_diag_file(error, ncid)) then
    call free_fluxes(fl, fo, sfc) ; call test_fixture_end(fx)
    return
  endif
  call check_var(error, ncid, "carbon_content_lrunoff", mks_map(fx%G, 'carbon_content_lrunoff'))
  ierr = nf90_close(ncid)

  call free_fluxes(fl, fo, sfc)
  call test_fixture_end(fx)
end subroutine test_carbon_runoff

!> A copy of the fluxes that is allocated from them with allocate_forcing_type and rotated by a half turn with
!! rotate_forcing has the Langmuir enhancement factor, rotated, like the evaporation; and deallocate_forcing_type
!! deallocates it.  This fails until #245 is fixed: allocate_forcing_type from a reference does not
!! allocate lamult, rotate_forcing does not rotate it, and deallocate_forcing_type does not deallocate it.  With
!! INDEX_TURNS /= 0, the model then runs without the factor, and forcing_diagnostics posts the unassociated pointer of
!! the rotated copy when lamult is requested, which stops the model with a FATAL error in post_data.  The copy also
!! has no omega_w2x of the fluxes, so forcing_diagnostics then does not post omega_w2x; that is not checked here, as
!! the rotation of an angle would also change its value.  A copy of fluxes that have heat_content_evap
!! (allocate_forcing_type with hevap) has heat_content_massout in its place, and rotate_forcing then stops with a
!! segmentation fault as it rotates heat_content_evap into the unassociated pointer, so that is not tested either.
subroutine test_lamult_rotate(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(forcing) :: fl, rot ! The fluxes and the rotated copy of them
  integer :: i, j, isd, ied, jsd, jed
  logical :: same_lamult, same_evap ! True if all values of the rotated fields are those of the fluxes

  call test_fixture_init(fx, "forcing_diags_lamult")
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  call allocate_forcing_type(fx%G, fl, water=.true., lamult=.true.)
  call set_field(fx%G, fl%evap, 'evap', fx%US%kg_m2s_to_RZ_T)
  call set_field(fx%G, fl%lamult, 'lamult', 1.0)

  ! A half turn maps the grid onto itself, so the rotated copy has the same grid.
  call allocate_forcing_type(fl, fx%G, rot, turns=2)
  call rotate_forcing(fl, rot, 2)
  same_evap = associated(rot%evap)
  if (same_evap) then ; do j=jsd,jed ; do i=isd,ied
    if (rot%evap(i,j) /= fl%evap(isd+ied-i,jsd+jed-j)) same_evap = .false.
  enddo ; enddo ; endif
  call check(error, same_evap, more="the rotated fluxes have the evaporation, rotated by a half turn")
  call check(error, associated(rot%lamult), &
             more="the copy allocated from the fluxes has lamult like the fluxes (#245)")
  if (associated(rot%lamult)) then
    same_lamult = .true.
    do j=jsd,jed ; do i=isd,ied
      if (rot%lamult(i,j) /= fl%lamult(isd+ied-i,jsd+jed-j)) same_lamult = .false.
    enddo ; enddo
    call check(error, same_lamult, more="the rotated fluxes have lamult, rotated by a half turn (#245)")
  endif

  call deallocate_forcing_type(fl)
  call check(error, .not.associated(fl%lamult), more="deallocate_forcing_type deallocates lamult (#245)")
  if (associated(fl%lamult)) deallocate(fl%lamult)
  call deallocate_forcing_type(rot)
  if (associated(rot%lamult)) deallocate(rot%lamult)
  call test_fixture_end(fx)
end subroutine test_lamult_rotate

end module MOM_forcing_type_diags_tests
