! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the OCMIP2 CFC tracer package, which is used through MOM_tracer_flow_control.
module MOM_OCMIP2_CFC_tests

use MOM_coupler_types, only : coupler_1d_bc_type, coupler_type_spawn, coupler_type_destructor
use MOM_coupler_types, only : atmos_ocn_coupler_flux, extract_coupler_type_data, set_coupler_type_data
use MOM_coupler_types, only : ind_flux, ind_alpha, ind_csurf
use MOM_init_test_files, only : write_lonlatz_file
use MOM_testdrive_utils, only : check, check_real
use MOM_tracer_packages_tests, only : write_ic_file, check_ic
use MOM_tracer_pkg_utils, only : pkg_type, pkg_setup, pkg_end, pkg_step, pkg_surface, pkg_check, pkg_reinit
use MOM_tracer_pkg_utils, only : pkg_get, pkg_put, pkg_stocks, pkg_inventory
use atmos_ocean_fluxes_mod, only : atmos_ocean_fluxes_init, atmos_ocean_type_fluxes_init
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

!> The coefficients of the Schmidt numbers and solubilities that make them uniform: the Schmidt numbers are 1000
!! and 2000 and the solubilities are exp(D1) 1e-9, which is 3e-9 for CFC11 and 5e-9 for CFC12.
character(len=40), parameter :: uniform_coefs(22) = [character(len=40) :: &
    'CFC11_A1 = 1000.0', 'CFC11_A2 = 0.0', 'CFC11_A3 = 0.0', 'CFC11_A4 = 0.0', &
    'CFC12_A1 = 2000.0', 'CFC12_A2 = 0.0', 'CFC12_A3 = 0.0', 'CFC12_A4 = 0.0', &
    'CFC11_D1 = 1.0986122886681098', 'CFC11_D2 = 0.0', 'CFC11_D3 = 0.0', 'CFC11_D4 = 0.0', &
    'CFC11_E1 = 0.0', 'CFC11_E2 = 0.0', 'CFC11_E3 = 0.0', &
    'CFC12_D1 = 1.6094379124341003', 'CFC12_D2 = 0.0', 'CFC12_D3 = 0.0', 'CFC12_D4 = 0.0', &
    'CFC12_E1 = 0.0', 'CFC12_E2 = 0.0', 'CFC12_E3 = 0.0']

contains

!> Collect the OCMIP2 CFC tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("the OCMIP2 CFC tracers", test_OCMIP2) ]
end subroutine collect_tests

!> The OCMIP2 CFC tracers, which share the coupler types that are set up once:
!!  - Without a file they start at zero in the ocean and at -1 over land, and are set again by a new
!!    initialization but not by a restart.  In a restart the tracers that were not read are only set if
!!    TRACERS_MAY_REINIT is true.
!!  - They are read from a file in layer space, or from a file in depth space, which is mapped to the layers.
!!  - The surface state that the package provides to the coupler is the surface concentration, and the
!!    solubility, times the square root of the ratio of 660 to the Schmidt number.  The Schmidt number is a cubic
!!    in the surface temperature in degC, and the solubility is that of Warner and Weiss (1985) with the absolute
!!    temperature in hectokelvin and the salinity in ppt.  The solubility is zero over land.
!!  - A surface flux that is set in the coupler type changes the integral of the concentration over a column by
!!    the flux times the time step, with the opposite sign because the coupler fluxes are positive out of the
!!    ocean.  When the package is given the limits on evaporation, the fresh water that enters and leaves the top
!!    layer dilutes or concentrates its tracers, and carries no CFC.
!!  - The stocks are the mass-weighted integrals of the two tracers.
subroutine test_OCMIP2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(coupler_1d_bc_type) :: gas_fluxes, gas_fields_atm, gas_fields_ice ! The templates of the coupler types
  integer :: ind11, ind12 ! The indices of the CFC fluxes in the coupler types
  type(pkg_type), target :: p

  ! The package registers its fluxes with the coupler, which are then in the templates of the coupler types.
  call atmos_ocean_type_fluxes_init()
  call pkg_setup(p, "pkg_OCMIP2_probe", ([character(len=40) :: 'USE_OCMIP2_CFC = True', uniform_coefs]))
  call write_ic_file("ocmip2_ic.nc", [character(len=16) :: "CFC11", "CFC12"], p%fx%G%ieg-p%fx%G%isg+1, &
                     p%fx%G%jeg-p%fx%G%jsg+1, p%fx%GV%ke)
  call pkg_end(p)
  call atmos_ocean_fluxes_init(gas_fluxes, gas_fields_atm, gas_fields_ice)
  ind11 = atmos_ocn_coupler_flux('cfc_11_flux', flux_type='air_sea_gas_flux', implementation='ocmip2', &
                                 param=[9.36e-07, 9.7561e-06])
  ind12 = atmos_ocn_coupler_flux('cfc_12_flux', flux_type='air_sea_gas_flux', implementation='ocmip2', &
                                 param=[9.36e-07, 9.7561e-06])
  call check(error, ind11 /= ind12, .true., more="the two fluxes have different indices")

  call check_internal_init(error)
  call check_file_surface_fluxes(error, gas_fluxes, gas_fields_ice, ind11, ind12)
  call check_coefficients(error, gas_fields_ice, ind11, ind12)
  call check_z_file(error)
end subroutine test_OCMIP2

!> Without a file the tracers are zero in the ocean and -1 over land.  A new initialization sets them again, a
!! restart keeps them, and in a restart the tracers that were not read from the restart files are set only if
!! TRACERS_MAY_REINIT is true.
subroutine check_internal_init(error)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! A tracer and its expected values [mol m-3]
  integer :: i0, j0 ! The local indices of the land point

  ! The first point of the global grid is land when the tracers are initialized, so the land value of -1 shows that
  ! they were initialized, as the arrays are allocated with zeros.
  call pkg_setup(p, "pkg_OCMIP2_zero", ([character(len=40) :: 'USE_OCMIP2_CFC = True', uniform_coefs]), &
                 land_point=[1, 1])
  call check(error, p%tr_Reg%ntr, 2, more="two OCMIP2 CFC tracers are registered")
  i0 = 1 - p%fx%G%idg_offset ; j0 = 1 - p%fx%G%jdg_offset
  call check(error, (i0 == p%fx%G%isc) .and. (j0 == p%fx%G%jsc), .true., &
             more="the land point is the first point of the computational domain")
  tr = pkg_get(p, "CFC11")
  allocate(expected, mold=tr) ; expected(:,:,:) = 0.0 ; expected(i0,j0,:) = -1.0
  call pkg_check(error, p, tr, expected, more="CFC11 is initialized to zero in the ocean and -1 over land", thr=0.0)
  call pkg_check(error, p, pkg_get(p, "CFC12"), expected, &
                 more="CFC12 is initialized to zero in the ocean and -1 over land", thr=0.0)
  ! A new initialization that is not a restart sets the tracers again
  tr(:,:,:) = 0.25 ; call pkg_put(p, "CFC11", tr) ; call pkg_put(p, "CFC12", tr)
  call pkg_reinit(p, .false.)
  call pkg_check(error, p, pkg_get(p, "CFC11"), expected, more="a new initialization sets CFC11 again", thr=0.0)
  call pkg_check(error, p, pkg_get(p, "CFC12"), expected, more="a new initialization sets CFC12 again", thr=0.0)
  ! A restart does not initialize the tracers again, once they are initialized
  call pkg_put(p, "CFC11", tr) ; call pkg_put(p, "CFC12", tr)
  call pkg_reinit(p, .true.)
  expected(:,:,:) = 0.25
  call pkg_check(error, p, pkg_get(p, "CFC11"), expected, more="a restart keeps the CFC11 that was read", thr=0.0)
  call pkg_check(error, p, pkg_get(p, "CFC12"), expected, more="a restart keeps the CFC12 that was read", thr=0.0)
  call pkg_end(p)

  ! In a restart, tracers that were not read from the restart files are initialized if TRACERS_MAY_REINIT is true
  call pkg_setup(p, "pkg_OCMIP2_reinit", ([character(len=40) :: 'USE_OCMIP2_CFC = True', &
                 'TRACERS_MAY_REINIT = True', uniform_coefs]), restart=.true., land_point=[1, 1])
  expected(:,:,:) = 0.0 ; expected(i0,j0,:) = -1.0
  call pkg_check(error, p, pkg_get(p, "CFC11"), expected, &
                 more="with TRACERS_MAY_REINIT a restart initializes the CFC11 that was not read", thr=0.0)
  call pkg_check(error, p, pkg_get(p, "CFC12"), expected, &
                 more="with TRACERS_MAY_REINIT a restart initializes the CFC12 that was not read", thr=0.0)
  call pkg_end(p)
  ! and they are left as they are otherwise, so that the land point keeps the zero of the allocation
  call pkg_setup(p, "pkg_OCMIP2_noreinit", ([character(len=40) :: 'USE_OCMIP2_CFC = True', &
                 'TRACERS_MAY_REINIT = False', uniform_coefs]), restart=.true., land_point=[1, 1])
  expected(:,:,:) = 0.0
  call pkg_check(error, p, pkg_get(p, "CFC11"), expected, &
                 more="without TRACERS_MAY_REINIT a restart does not initialize CFC11", thr=0.0)
  call pkg_check(error, p, pkg_get(p, "CFC12"), expected, &
                 more="without TRACERS_MAY_REINIT a restart does not initialize CFC12", thr=0.0)
  call pkg_end(p)
end subroutine check_internal_init

!> The tracers read from a file in layer space give the surface state of uniform coefficients to the coupler,
!! surface fluxes change their column inventories, the fresh water fluxes dilute and concentrate the top layer
!! when the limits on evaporation are given, and the stocks are their mass-weighted integrals.
subroutine check_file_surface_fluxes(error, gas_fluxes, gas_fields_ice, ind11, ind12)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(coupler_1d_bc_type), intent(in) :: gas_fluxes     !< The template of the coupler type of the fluxes
  type(coupler_1d_bc_type), intent(in) :: gas_fields_ice !< The template of the coupler type of the fields
  integer,                  intent(in) :: ind11 !< The index of the CFC11 flux in the coupler types
  integer,                  intent(in) :: ind12 !< The index of the CFC12 flux in the coupler types
  type(pkg_type), target :: p
  real, allocatable :: tr11(:,:,:), tr12(:,:,:) ! The CFC11 and CFC12 after a step [mol m-3]
  real, allocatable :: tr0(:,:,:), tr0b(:,:,:) ! The CFC11 and CFC12 before a step [mol m-3]
  real, allocatable :: flux(:,:) ! The CFC11 flux out of the ocean [mol m-3 m s-1]
  real, allocatable :: surf(:,:) ! A surface field [mol m-3 or mol m-3 pptv-1]
  real :: values(5) ! The stocks [mol m-3 kg]
  character(len=40) :: names(5), units(5) ! The names and units of the stocks
  real :: sc_term ! The square root of the ratio of 660 to the Schmidt number of CFC11 [nondim]
  real :: dinv ! The change in the integral of the concentration over a column [H mol m-3]
  real :: fac ! The thickness change per unit of flux times time [H s m-1]
  real :: P_in ! The fresh water that enters the ocean in a time step [H ~> m or kg m-2]
  real :: E_out ! The fresh water that leaves the ocean in a time step [H ~> m or kg m-2]
  real :: h_top ! The thickness of the top layer after the fresh water fluxes [H ~> m or kg m-2]
  real :: src ! The tracer content added to a column by the surface flux in a step [H mol m-3]
  integer :: idim(4), jdim(4), i, j, k, i0, j0, n, ii, jj

  ! With a file the tracers are read from the layers of the file
  call pkg_setup(p, "pkg_OCMIP2_file", ([character(len=40) :: 'USE_OCMIP2_CFC = True', &
                 'CFC_IC_FILE = "ocmip2_ic.nc"', uniform_coefs]))
  call check_ic(error, p, "CFC11", 1)
  call check_ic(error, p, "CFC12", 2)

  associate (G => p%fx%G, GV => p%fx%GV, US => p%fx%US)
    i0 = G%isc ; j0 = G%jsc
    idim = [G%isd, G%isc, G%iec, G%ied] ; jdim = [G%jsd, G%jsc, G%jec, G%jed]
    call coupler_type_spawn(gas_fluxes, p%fluxes%tr_fluxes, idim, jdim)
    call coupler_type_spawn(gas_fields_ice, p%sfc%tr_fields, idim, jdim)
    allocate(surf(G%ied-G%isd+1,G%jed-G%jsd+1), flux(G%ied-G%isd+1,G%jed-G%jsd+1))

    call pkg_surface(p)
    sc_term = sqrt(660.0/1000.0)
    tr11 = pkg_get(p, "CFC11")
    call extract_coupler_type_data(p%sfc%tr_fields, ind11, surf, field_index=ind_csurf, idim=idim, jdim=jdim)
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      call check_real(error, surf(i-G%isd+1,j-G%jsd+1), tr11(i,j,1)*sc_term, rel=.true., thr=1.0e-12, &
                      more="the CFC11 surface concentration is that of the top layer times the Schmidt number term")
    enddo ; enddo
    call extract_coupler_type_data(p%sfc%tr_fields, ind11, surf, field_index=ind_alpha, idim=idim, jdim=jdim)
    call check_real(error, surf(i0-G%isd+1,j0-G%jsd+1), 3.0e-9*sc_term, rel=.true., thr=1.0e-12, &
                    more="the CFC11 solubility is exp(D1) 1e-9 times the Schmidt number term")
    tr12 = pkg_get(p, "CFC12")
    call extract_coupler_type_data(p%sfc%tr_fields, ind12, surf, field_index=ind_csurf, idim=idim, jdim=jdim)
    call check_real(error, surf(i0-G%isd+1,j0-G%jsd+1), tr12(i0,j0,1)*sqrt(660.0/2000.0), rel=.true., &
                    thr=1.0e-12, more="the CFC12 surface concentration uses its own Schmidt number")
    call extract_coupler_type_data(p%sfc%tr_fields, ind12, surf, field_index=ind_alpha, idim=idim, jdim=jdim)
    call check_real(error, surf(i0-G%isd+1,j0-G%jsd+1), 5.0e-9*sqrt(660.0/2000.0), rel=.true., thr=1.0e-12, &
                    more="the CFC12 solubility is exp(D1) 1e-9 times the Schmidt number term")

    ! A flux that is positive out of the ocean reduces the inventory of the column
    do j=1,size(flux,2) ; do i=1,size(flux,1) ; flux(i,j) = 1.0e-6 * real(i + 10*j) ; enddo ; enddo
    call set_coupler_type_data(flux, ind11, p%fluxes%tr_fluxes, field_index=ind_flux, idim=idim, jdim=jdim)
    call set_coupler_type_data(2.0*flux, ind12, p%fluxes%tr_fluxes, field_index=ind_flux, idim=idim, jdim=jdim)
    ! In the Boussinesq equations the thickness is in m and a flux of mol m-3 m s-1 adds that to the column, and in the
    ! non-Boussinesq equations the flux is multiplied by the density to make the mass flux of the thickness in kg m-2.
    if (GV%Boussinesq) then ; fac = GV%m_to_H ; else ; fac = (GV%Rho0*US%R_to_kg_m3)*GV%kg_m2_to_H ; endif
    ! Fresh water enters and leaves the ocean.  Without the limits on evaporation the package does not apply it, and
    ! the thicknesses stay those of p%h.
    P_in = 3.0*GV%m_to_H ; E_out = 1.0*GV%m_to_H
    p%fluxes%netMassIn(:,:) = P_in ; p%fluxes%netMassOut(:,:) = -E_out
    tr0 = pkg_get(p, "CFC11") ; tr0b = pkg_get(p, "CFC12")
    call pkg_step(p)
    tr11 = pkg_get(p, "CFC11") ; tr12 = pkg_get(p, "CFC12")
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      ii = i-G%isd+1 ; jj = j-G%jsd+1
      dinv = 0.0 ; do k=1,GV%ke ; dinv = dinv + p%h(i,j,k)*(tr11(i,j,k) - tr0(i,j,k)) ; enddo
      call check_real(error, dinv, -flux(ii,jj)*86400.0*fac, rel=.true., thr=1.0e-10, &
                      more="the CFC11 flux changes the column inventory by the flux times the time")
      dinv = 0.0 ; do k=1,GV%ke ; dinv = dinv + p%h(i,j,k)*(tr12(i,j,k) - tr0b(i,j,k)) ; enddo
      call check_real(error, dinv, -2.0*flux(ii,jj)*86400.0*fac, rel=.true., thr=1.0e-10, &
                      more="the CFC12 flux changes the column inventory by the flux times the time")
    enddo ; enddo

    ! With the limits on evaporation the fresh water, which carries no CFC, changes the top layer to
    ! h + P_in - E_out, which holds the tracer content of the top layer and that added by the surface flux.  The
    ! evaporation is less than the limit of 0.2 of the top layer, so neither the fresh water nor the flux reaches
    ! the deeper layers.
    tr0 = pkg_get(p, "CFC11") ; tr0b = pkg_get(p, "CFC12")
    call pkg_step(p, evap=.true.)
    tr11 = pkg_get(p, "CFC11") ; tr12 = pkg_get(p, "CFC12")
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      ii = i-G%isd+1 ; jj = j-G%jsd+1
      h_top = (p%h(i,j,1) + P_in) - E_out
      src = flux(ii,jj)*86400.0*fac
      call check_real(error, tr11(i,j,1), (p%h(i,j,1)*tr0(i,j,1) - src) / h_top, rel=.true., thr=1.0e-12, &
                      more="the fresh water dilutes the CFC11 of the top layer and its flux")
      call check_real(error, tr12(i,j,1), (p%h(i,j,1)*tr0b(i,j,1) - 2.0*src) / h_top, rel=.true., thr=1.0e-12, &
                      more="the fresh water dilutes the CFC12 of the top layer and its flux")
      do k=2,GV%ke
        call check_real(error, tr11(i,j,k), tr0(i,j,k), rel=.true., thr=1.0e-14, &
                        more="the fresh water fluxes do not change the CFC11 below the top layer")
        call check_real(error, tr12(i,j,k), tr0b(i,j,k), rel=.true., thr=1.0e-14, &
                        more="the fresh water fluxes do not change the CFC12 below the top layer")
      enddo
    enddo ; enddo
  end associate

  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 2, more="two OCMIP2 CFC stocks")
  call check(error, trim(names(1)), "CFC11", more="name of the first stock")
  call check(error, trim(names(2)), "CFC12", more="name of the second stock")
  call check(error, trim(units(1)), "mol m-3 kg", more="units of the first stock")
  call check(error, trim(units(2)), "mol m-3 kg", more="units of the second stock")
  call check_real(error, values(1), pkg_inventory(p, pkg_get(p, "CFC11")), rel=.true., thr=1.0e-10, &
                  more="the CFC11 stock is the mass-weighted integral")
  call check_real(error, values(2), pkg_inventory(p, pkg_get(p, "CFC12")), rel=.true., thr=1.0e-10, &
                  more="the CFC12 stock is the mass-weighted integral")
  call coupler_type_destructor(p%sfc%tr_fields)
  call pkg_end(p)
end subroutine check_file_surface_fluxes

!> Every coefficient of the Schmidt numbers and the solubilities, at surface temperatures and salinities that vary
!! from point to point, gives the surface state that the package provides to the coupler.  The Schmidt number is
!! A1 + A2 T + A3 T^2 + A4 T^3, with T in degC, and the logarithm of the solubility times 1e9 is
!! D1 + D2/ta + D3 ln(ta) + D4 ta^2 + S (E1 + E2 ta + E3 ta^2), with ta the absolute temperature in hectokelvin
!! and S the salinity in ppt.  The solubility is zero over land.
subroutine check_coefficients(error, gas_fields_ice, ind11, ind12)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(coupler_1d_bc_type), intent(in) :: gas_fields_ice !< The template of the coupler type of the fields
  integer,                  intent(in) :: ind11 !< The index of the CFC11 flux in the coupler types
  integer,                  intent(in) :: ind12 !< The index of the CFC12 flux in the coupler types
  ! The coefficients of the Schmidt numbers [nondim], [degC-1], [degC-2] and [degC-3] and of the solubilities
  ! [nondim], [hK], [nondim], [hK-2], [ppt-1], [ppt-1 hK-1] and [ppt-1 hK-2], in the order of the parameters
  real, parameter :: a11(4) = [1000.0, 10.0, 2.0, 0.4], a12(4) = [2000.0, -50.0, 0.5, -0.01]
  real, parameter :: d11(4) = [1.1, 0.5, 0.3, -0.02], d12(4) = [1.6, -0.4, -0.2, 0.03]
  real, parameter :: e11(3) = [0.01, -0.004, 0.001], e12(3) = [-0.005, 0.003, -0.0005]
  character(len=40), parameter :: coefs(22) = [character(len=40) :: &
      'CFC11_A1 = 1000.0', 'CFC11_A2 = 10.0', 'CFC11_A3 = 2.0', 'CFC11_A4 = 0.4', &
      'CFC12_A1 = 2000.0', 'CFC12_A2 = -50.0', 'CFC12_A3 = 0.5', 'CFC12_A4 = -0.01', &
      'CFC11_D1 = 1.1', 'CFC11_D2 = 0.5', 'CFC11_D3 = 0.3', 'CFC11_D4 = -0.02', &
      'CFC11_E1 = 0.01', 'CFC11_E2 = -0.004', 'CFC11_E3 = 0.001', &
      'CFC12_D1 = 1.6', 'CFC12_D2 = -0.4', 'CFC12_D3 = -0.2', 'CFC12_D4 = 0.03', &
      'CFC12_E1 = -0.005', 'CFC12_E2 = 0.003', 'CFC12_E3 = -0.0005']
  type(pkg_type), target :: p
  real, allocatable :: tr11(:,:,:), tr12(:,:,:) ! The CFC11 and CFC12 [mol m-3]
  real, allocatable :: surf(:,:) ! A surface field [mol m-3 or mol m-3 pptv-1]
  real :: T_degC ! The surface temperature [degC]
  real :: S_ppt  ! The surface salinity [ppt]
  real :: ta     ! The absolute surface temperature [hK]
  real :: sc11, sc12 ! The Schmidt numbers of CFC11 and CFC12 [nondim]
  real :: alpha11, alpha12 ! The solubilities of CFC11 and CFC12 [mol m-3 pptv-1]
  integer :: idim(4), jdim(4), i, j, i0, j0, ii, jj

  call pkg_setup(p, "pkg_OCMIP2_coefs", ([character(len=40) :: 'USE_OCMIP2_CFC = True', coefs]), &
                 land_point=[1, 1])
  associate (G => p%fx%G, US => p%fx%US)
    i0 = 1 - G%idg_offset ; j0 = 1 - G%jdg_offset
    idim = [G%isd, G%isc, G%iec, G%ied] ; jdim = [G%jsd, G%jsc, G%jec, G%jed]
    call coupler_type_spawn(gas_fields_ice, p%sfc%tr_fields, idim, jdim)
    allocate(surf(G%ied-G%isd+1,G%jed-G%jsd+1))
    tr11 = pkg_get(p, "CFC11") ; tr12 = pkg_get(p, "CFC12")
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      p%sfc%SST(i,j) = (5.0 + 2.0*real(i-G%isc) + 3.0*real(j-G%jsc)) * US%degC_to_C
      p%sfc%SSS(i,j) = (30.0 + real(i-G%isc) + 2.0*real(j-G%jsc)) * US%ppt_to_S
      tr11(i,j,1) = 0.1 * real(1 + i - G%isc) ; tr12(i,j,1) = 0.2 + 0.1 * real(j - G%jsc)
    enddo ; enddo
    call pkg_put(p, "CFC11", tr11) ; call pkg_put(p, "CFC12", tr12)
    call pkg_surface(p)

    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      ii = i-G%isd+1 ; jj = j-G%jsd+1
      T_degC = 5.0 + 2.0*real(i-G%isc) + 3.0*real(j-G%jsc)
      S_ppt = 30.0 + real(i-G%isc) + 2.0*real(j-G%jsc)
      ta = 0.01*(T_degC + 273.15)
      sc11 = ((a11(1) + a11(2)*T_degC) + a11(3)*T_degC**2) + a11(4)*T_degC**3
      sc12 = ((a12(1) + a12(2)*T_degC) + a12(3)*T_degC**2) + a12(4)*T_degC**3
      alpha11 = 1.0e-9 * exp((((d11(1) + d11(2)/ta) + d11(3)*log(ta)) + d11(4)*ta**2) + &
                             S_ppt * ((e11(1) + e11(2)*ta) + e11(3)*ta**2))
      alpha12 = 1.0e-9 * exp((((d12(1) + d12(2)/ta) + d12(3)*log(ta)) + d12(4)*ta**2) + &
                             S_ppt * ((e12(1) + e12(2)*ta) + e12(3)*ta**2))
      if ((i == i0) .and. (j == j0)) then
        call extract_coupler_type_data(p%sfc%tr_fields, ind11, surf, field_index=ind_alpha, idim=idim, jdim=jdim)
        call check_real(error, surf(ii,jj), 0.0, thr=0.0, more="the CFC11 solubility is zero over land")
        call extract_coupler_type_data(p%sfc%tr_fields, ind12, surf, field_index=ind_alpha, idim=idim, jdim=jdim)
        call check_real(error, surf(ii,jj), 0.0, thr=0.0, more="the CFC12 solubility is zero over land")
        cycle
      endif
      call extract_coupler_type_data(p%sfc%tr_fields, ind11, surf, field_index=ind_alpha, idim=idim, jdim=jdim)
      call check_real(error, surf(ii,jj), alpha11*sqrt(660.0/sc11), rel=.true., thr=1.0e-12, &
                      more="the CFC11 solubility times the Schmidt number term, with every coefficient")
      call extract_coupler_type_data(p%sfc%tr_fields, ind11, surf, field_index=ind_csurf, idim=idim, jdim=jdim)
      call check_real(error, surf(ii,jj), tr11(i,j,1)*sqrt(660.0/sc11), rel=.true., thr=1.0e-12, &
                      more="the CFC11 surface concentration times the Schmidt number term, with every coefficient")
      call extract_coupler_type_data(p%sfc%tr_fields, ind12, surf, field_index=ind_alpha, idim=idim, jdim=jdim)
      call check_real(error, surf(ii,jj), alpha12*sqrt(660.0/sc12), rel=.true., thr=1.0e-12, &
                      more="the CFC12 solubility times the Schmidt number term, with every coefficient")
      call extract_coupler_type_data(p%sfc%tr_fields, ind12, surf, field_index=ind_csurf, idim=idim, jdim=jdim)
      call check_real(error, surf(ii,jj), tr12(i,j,1)*sqrt(660.0/sc12), rel=.true., thr=1.0e-12, &
                      more="the CFC12 surface concentration times the Schmidt number term, with every coefficient")
    enddo ; enddo
  end associate
  call coupler_type_destructor(p%sfc%tr_fields)
  call pkg_end(p)
end subroutine check_coefficients

!> A file in depth space, whose fields are linear in depth, is mapped to the layers, whose values are those of the
!! fields at the depths of the centers of the layers, 100, 300, 500, 700 and 900 m.
subroutine check_z_file(error)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(pkg_type), target :: p
  real, parameter :: z(4) = [0., 500., 1000., 1500.] ! The depths of the levels in the file [m]
  real :: zdata(4,3,4,2) ! The CFC11 and CFC12 in the file in depth space [mol m-3]
  real, allocatable :: expected(:,:,:) ! The expected tracer [mol m-3]
  real :: z_center ! The depth of the center of a layer [m]
  integer :: k

  do k=1,4
    zdata(:,:,k,1) = 0.5 + 1.0e-4*z(k) ; zdata(:,:,k,2) = 0.75 - 2.0e-4*z(k)
  enddo
  call write_lonlatz_file("ocmip2_zic.nc", [50., 150., 250., 350.], [-100., 0., 100.], z, &
                          [character(len=8) :: "CFC11", "CFC12"], zdata, -1.0e34)
  call pkg_setup(p, "pkg_OCMIP2_zfile", ([character(len=40) :: 'USE_OCMIP2_CFC = True', &
                 'CFC_IC_FILE = "ocmip2_zic.nc"', 'CFC_IC_FILE_IS_Z = True', uniform_coefs]))
  call check(error, p%fx%GV%ke, 5, more="the layers of the fixture")
  expected = pkg_get(p, "CFC11")
  do k=1,p%fx%GV%ke
    z_center = 100.0 + 200.0*real(k-1)
    expected(:,:,k) = 0.5 + 1.0e-4*z_center
  enddo
  call pkg_check(error, p, pkg_get(p, "CFC11"), expected, &
                 more="CFC11 is mapped from a file in depth space to the centers of the layers", thr=1.0e-12)
  do k=1,p%fx%GV%ke
    z_center = 100.0 + 200.0*real(k-1)
    expected(:,:,k) = 0.75 - 2.0e-4*z_center
  enddo
  call pkg_check(error, p, pkg_get(p, "CFC12"), expected, &
                 more="CFC12 is mapped from a file in depth space to the centers of the layers", thr=1.0e-12)
  call pkg_end(p)
end subroutine check_z_file

end module MOM_OCMIP2_CFC_tests
