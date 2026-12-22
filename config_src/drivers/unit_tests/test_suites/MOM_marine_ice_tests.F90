! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the effects of icebergs on the ocean in MOM_marine_ice: the fractions of the faces and the rigidity that
!! icebergs add to the mechanical forcing, and the fluxes that are replaced where icebergs cover enough of the cell.
!!
!! The grid is the 4 by 3 grid of the test fixture, with cells of 100 km, which is periodic in x and has walls to the
!! north and south.  The tests set up and compare in MKS units,
!! so that they run with dimensional rescaling to check the unit conversions.
module MOM_marine_ice_tests

use MOM_forcing_type, only : forcing, mech_forcing
use MOM_marine_ice, only : iceberg_forces, iceberg_fluxes, marine_ice_init, marine_ice_CS
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, to_string
use MOM_variables, only : surface
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("iceberg forces", test_forces), &
    new_unittest("iceberg fluxes", test_fluxes) ]
end subroutine collect_tests

!> The area fractions of the u-faces and v-faces that icebergs add to the forcing are the area-weighted mean of the
!! iceberg fractions of the two cells at a face, and the rigidity is the viscosity over the density of icebergs times
!! the smaller of the two masses.  The fractions and masses differ from cell to cell in both directions, and the
!! cell areas are scaled by 3 in the second column and by 2 in the second row, so that an area-weighted mean differs
!! from the plain mean and a face that reads the wrong neighbour gets a different value.  For example the u-face
!! between the first two cells of the first row, with fractions of 0.5 and 0.2 and areas of A and 3 A, has a fraction
!! of (0.5 + 0.6) / 4 = 0.275 (the plain mean is 0.35), and the v-face between the first two rows of the first column,
!! with fractions of 0.5 and 0.3 and areas of A and 2 A, has (0.5 + 0.6) / 3.  The fractions and masses are set only
!! in the computational domain, so the outermost u-faces, which are at the periodic boundary of the grid, depend on the
!! halo update of the routine: with 0.4 in the last cell and 0.5 in the first cell of the first row, both have 0.45.
!! The rows beyond the walls to the north and south are not filled by the halo update and keep fractions and masses of
!! zero.  Where there is no ice shelf the fractions are first reset to zero, and the rigidity too unless it
!! accumulates.  The viscosity and density are not the defaults, so that the test sees whether they are read.
subroutine test_forces(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(marine_ice_CS), pointer :: CS => NULL() ! The control structure of the icebergs
  type(mech_forcing) :: forces ! The mechanical forcing
  type(surface) :: sfc ! The ocean surface state
  ! The iceberg fractions [nondim] and masses [kg m-2] of the computational cells, by column and row
  real, parameter :: area_cells(4,3) = reshape([0.5, 0.2, 0.0, 0.4,  0.3, 0.6, 0.0, 0.1,  0.0, 0.2, 0.7, 0.0], [4,3])
  real, parameter :: mass_cells(4,3) = reshape([1000.0, 2000.0, 0.0, 500.0,  3000.0, 1500.0, 0.0, 800.0, &
                                                0.0, 600.0, 900.0, 0.0], [4,3])
  real, parameter :: wx(4) = [1.0, 3.0, 1.0, 1.0] ! The factors for the cell areas by column [nondim]
  real, parameter :: wy(3) = [1.0, 2.0, 1.0]      ! The factors for the cell areas by row [nondim]
  real, allocatable :: area_save(:,:) ! The cell areas of the shared grid, restored at the end [L2 ~> m2]
  real, allocatable :: a_mks(:,:) ! The iceberg fractions as the halo update should leave them [nondim]
  real, allocatable :: m_mks(:,:) ! The iceberg masses as the halo update should leave them [kg m-2]
  real :: kv_rho, conv ! The rigidity of unit mass [m5 kg-1 s-1] and the conversion of the rigidity to MKS [various]
  real :: frac0, rig0 ! The initial fraction [nondim] and rigidity [m3 s-1] of the faces
  real :: want ! An expected fraction [nondim] or rigidity [m3 s-1]
  integer :: i, j, pass, ic, jr

  call test_fixture_init(fx, "imarine_forces", [character(len=60) :: 'KV_ICEBERG = 2.0e10', &
                         'DENSITY_ICEBERGS = 900.0'])
  call marine_ice_init(fx%Time, fx%G, fx%PF, fx%diag, CS)
  associate (G => fx%G)
  call check(error, (G%iec - G%isc == 3) .and. (G%jec - G%jsc == 2), more="forces: the fixture grid is 4 by 3")
  allocate(area_save(G%isd:G%ied,G%jsd:G%jed)) ; area_save(:,:) = G%areaT(:,:)
  allocate(a_mks(G%isd:G%ied,G%jsd:G%jed), m_mks(G%isd:G%ied,G%jsd:G%jed), source=0.0)
  allocate(forces%area_berg(G%isd:G%ied,G%jsd:G%jed), forces%mass_berg(G%isd:G%ied,G%jsd:G%jed), source=0.0)
  allocate(forces%frac_shelf_u(G%IsdB:G%IedB,G%jsd:G%jed), forces%rigidity_ice_u(G%IsdB:G%IedB,G%jsd:G%jed))
  allocate(forces%frac_shelf_v(G%isd:G%ied,G%JsdB:G%JedB), forces%rigidity_ice_v(G%isd:G%ied,G%JsdB:G%JedB))
  do j=G%jsd,G%jed ; do i=G%isd,G%ied
    ic = 1 + modulo(i - G%isc, 4) ! The periodic column
    if ((j >= G%jsc) .and. (j <= G%jec)) then
      jr = j - G%jsc + 1
      G%areaT(i,j) = area_save(i,j) * (wx(ic) * wy(jr))
      a_mks(i,j) = area_cells(ic,jr) ; m_mks(i,j) = mass_cells(ic,jr)
      if ((i >= G%isc) .and. (i <= G%iec)) then
        forces%area_berg(i,j) = area_cells(ic,jr)
        forces%mass_berg(i,j) = mass_cells(ic,jr) * fx%US%kg_m3_to_R * fx%US%m_to_Z
      endif
    endif
  enddo ; enddo
  kv_rho = 2.0e10 / 900.0
  conv = fx%US%L_to_m**3 * fx%US%L_to_Z * fx%US%s_to_T
  do pass=1,3
    forces%frac_shelf_u(:,:) = 0.1 ; forces%frac_shelf_v(:,:) = 0.1
    forces%rigidity_ice_u(:,:) = 3.0 ; forces%rigidity_ice_v(:,:) = 3.0
    forces%accumulate_rigidity = (pass == 3)
    frac0 = merge(0.0, 0.1, pass == 1) ; rig0 = merge(0.0, 3.0*conv, pass < 3)
    call iceberg_forces(G, forces, pass > 1, sfc, 3600.0*fx%US%s_to_T, CS)
    ! A few values worked out by hand
    call check_real(error, forces%frac_shelf_u(G%isc,G%jsc), 0.275 + frac0, thr=1e-12, &
                    more="forces: the area-weighted fraction of the face between cells with areas A and 3 A")
    call check_real(error, forces%frac_shelf_u(G%isc-1,G%jsc), 0.45 + frac0, thr=1e-12, &
                    more="forces: the fraction of the westernmost face, which uses the halo update")
    call check_real(error, forces%frac_shelf_u(G%iec,G%jsc), 0.45 + frac0, thr=1e-12, &
                    more="forces: the fraction of the easternmost face, which uses the halo update")
    call check_real(error, forces%frac_shelf_v(G%isc,G%jsc), 1.1/3.0 + frac0, thr=1e-12, &
                    more="forces: the area-weighted fraction of the v-face between cells with areas A and 2 A")
    call check_real(error, forces%rigidity_ice_v(G%isc+1,G%jsc)*conv, kv_rho*1500.0 + rig0, thr=1e-9, rel=.true., &
                    more="forces: the rigidity of the v-face is that of the smaller mass, in the row to the north")
    call check_real(error, forces%rigidity_ice_u(G%isc-1,G%jsc)*conv, kv_rho*500.0 + rig0, thr=1e-9, rel=.true., &
                    more="forces: the rigidity of the westernmost face, which uses the halo update")
    ! Every face of the computational domain
    do j=G%jsc,G%jec ; do i=G%isc-1,G%iec
      want = ((a_mks(i,j)*G%areaT(i,j)) + (a_mks(i+1,j)*G%areaT(i+1,j))) / (G%areaT(i,j) + G%areaT(i+1,j))
      call check_real(error, forces%frac_shelf_u(i,j), want + frac0, thr=1e-12, &
                      more="forces: the area-weighted fraction of u-face "//to_string(i-G%isc)//","//to_string(j-G%jsc))
      want = kv_rho * min(m_mks(i,j), m_mks(i+1,j))
      call check_real(error, forces%rigidity_ice_u(i,j)*conv, want + rig0, thr=1e-9*max(want + rig0, 1.0), &
                      more="forces: the rigidity of u-face "//to_string(i-G%isc)//","//to_string(j-G%jsc))
    enddo ; enddo
    do j=G%jsc-1,G%jec ; do i=G%isc,G%iec
      want = ((a_mks(i,j)*G%areaT(i,j)) + (a_mks(i,j+1)*G%areaT(i,j+1))) / (G%areaT(i,j) + G%areaT(i,j+1))
      call check_real(error, forces%frac_shelf_v(i,j), want + frac0, thr=1e-12, &
                      more="forces: the area-weighted fraction of v-face "//to_string(i-G%isc)//","//to_string(j-G%jsc))
      want = kv_rho * min(m_mks(i,j), m_mks(i,j+1))
      call check_real(error, forces%rigidity_ice_v(i,j)*conv, want + rig0, thr=1e-9*max(want + rig0, 1.0), &
                      more="forces: the rigidity of v-face "//to_string(i-G%isc)//","//to_string(j-G%jsc))
    enddo ; enddo
  enddo
  G%areaT(:,:) = area_save(:,:)
  end associate
  call test_fixture_end(fx)
end subroutine test_forces

!> Check the seven fluxes and the frazil of a cell after iceberg_fluxes, which are either all set to zero, except
!! for the evaporation that takes the frazil, or all kept, as they were set in test_fluxes.
subroutine check_cell_fluxes(error, fx, fluxes, sfc, i, j, zeroed, evap_frazil, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx     !< The model setup
  type(forcing),           intent(in) :: fluxes !< The thermodynamic forcing
  type(surface),           intent(in) :: sfc    !< The ocean surface state
  integer,                 intent(in) :: i      !< The i-index of the cell
  integer,                 intent(in) :: j      !< The j-index of the cell
  logical,                 intent(in) :: zeroed !< True if the fluxes of the cell are expected to be replaced
  real,                    intent(in) :: evap_frazil !< The evaporation expected from the frazil where the fluxes are
                                                     !! replaced [kg m-2 s-1]
  character(len=*),        intent(in) :: label  !< A description of the cell
  ! Local variables
  real :: q_conv, m_conv ! The conversions of heat fluxes [W m-2 Q-1 R-1 Z-1 T ~> 1] and mass fluxes
                         ! [kg m-2 s-1 R-1 Z-1 T ~> 1] to MKS

  q_conv = fx%US%QRZ_T_to_W_m2 ; m_conv = fx%US%RZ_T_to_kg_m2s
  if (zeroed) then
    call check_real(error, fluxes%sw(i,j), 0.0, thr=0.0, more="fluxes: no shortwave "//label)
    call check_real(error, fluxes%lw(i,j), 0.0, thr=0.0, more="fluxes: no longwave "//label)
    call check_real(error, fluxes%latent(i,j), 0.0, thr=0.0, more="fluxes: no latent heat "//label)
    call check_real(error, fluxes%sens(i,j), 0.0, thr=0.0, more="fluxes: no sensible heat "//label)
    call check_real(error, fluxes%lprec(i,j), 0.0, thr=0.0, more="fluxes: no precipitation "//label)
    call check_real(error, fluxes%salt_flux(i,j), 0.0, thr=0.0, more="fluxes: no salt flux "//label)
    call check_real(error, fluxes%evap(i,j)*m_conv, evap_frazil, thr=1e-9, rel=.true., &
                    more="fluxes: the frazil is turned into an evaporation "//label)
    call check_real(error, sfc%frazil(i,j), 0.0, thr=0.0, more="fluxes: the frazil is used up "//label)
  else
    call check_real(error, fluxes%sw(i,j)*q_conv, 150.0, thr=1e-12, rel=.true., more="fluxes: shortwave kept "//label)
    call check_real(error, fluxes%lw(i,j)*q_conv, -50.0, thr=1e-12, rel=.true., more="fluxes: longwave kept "//label)
    call check_real(error, fluxes%latent(i,j)*q_conv, -80.0, thr=1e-12, rel=.true., &
                    more="fluxes: latent heat kept "//label)
    call check_real(error, fluxes%sens(i,j)*q_conv, 10.0, thr=1e-12, rel=.true., &
                    more="fluxes: sensible heat kept "//label)
    call check_real(error, fluxes%lprec(i,j)*m_conv, 3.0e-5, thr=1e-12, rel=.true., &
                    more="fluxes: precipitation kept "//label)
    call check_real(error, fluxes%salt_flux(i,j)*m_conv, 4.0e-6, thr=1e-12, rel=.true., &
                    more="fluxes: salt flux kept "//label)
    call check_real(error, fluxes%evap(i,j)*m_conv, 2.0e-5, thr=1e-12, rel=.true., &
                    more="fluxes: evaporation kept "//label)
    call check_real(error, sfc%frazil(i,j)*fx%US%Q_to_J_kg*fx%US%RZ_to_kg_m2, 1.0e6, thr=1e-12, rel=.true., &
                    more="fluxes: frazil kept "//label)
  endif
end subroutine check_cell_fluxes

!> Where the iceberg area of a cell, added to the fraction of the cell under the shelf, exceeds the threshold of
!! 0.3, the shortwave, longwave, latent heat, evaporation, sensible heat, salt flux and precipitation are set to zero,
!! and the frazil of the ocean is given to the icebergs, which takes the heat flux out of the ocean as an evaporation
!! of the frazil over the latent heat of fusion and the time step: -1e6 J m-2 / (1800 s * 3.0e5 J kg-1) =
!! -1.85e-3 kg m-2 s-1, with a time step and latent heat that are not the defaults.  The four cells of each row have
!! iceberg areas of 0.5, 0.15, 0.25 and 0.3, and the first three are under 0.1 of shelf, so the fractions are 0.6
!! (above the threshold), 0.25 (below it), 0.35 (above it, although the iceberg area alone is below it) and 0.3 (equal
!! to it, which is not above it).  The iceberg fraction and the friction velocity are added to those under the shelf
!! (which are set to zero first if there is no shelf), in the halos as well as in the computational domain.  Without
!! the threshold (the default), only the fractions and friction velocities are added.  The sum of the shelf and
!! iceberg fractions is not limited to 1 by the code, and whether it should be is not documented, so no test has a sum
!! above 1.
subroutine test_fluxes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(marine_ice_CS), pointer :: CS => NULL() ! The control structure of the icebergs
  type(forcing) :: fluxes ! The thermodynamic forcing
  type(surface) :: sfc ! The ocean surface state
  real, parameter :: berg_area(4) = [0.5, 0.15, 0.25, 0.3] ! The iceberg fractions of the four columns [nondim]
  real, parameter :: shelf_frac(4) = [0.1, 0.1, 0.1, 0.0]  ! The shelf fractions of the four columns [nondim]
  real, parameter :: berg_ustar(4) = [0.01, 0.02, 0.005, 0.0] ! The iceberg friction velocities [m s-1]
  real, parameter :: ustar_sh = 0.03 ! The friction velocity under the shelf [m s-1]
  real :: dt_s   ! The time step [s]
  real :: evap_f ! The evaporation from the frazil where the fluxes are replaced [kg m-2 s-1]
  logical :: above(4) ! True for the columns whose fluxes are replaced with the threshold
  integer :: i, j, n, pass

  do pass=1,2
    if (pass == 1) then
      call test_fixture_init(fx, "imarine_fluxes1", [character(len=60) :: 'BERG_AREA_THRESHOLD = 0.3', &
                             'LATENT_HEAT_FUSION = 3.0e5'])
      dt_s = 1800.0
    else
      ! No threshold, with the default parameters
      call test_fixture_init(fx, "imarine_fluxes2")
      dt_s = 3600.0
    endif
    CS => NULL()
    call marine_ice_init(fx%Time, fx%G, fx%PF, fx%diag, CS)
    associate (G => fx%G)
    allocate(fluxes%area_berg(G%isd:G%ied,G%jsd:G%jed), fluxes%ustar_berg(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    allocate(fluxes%mass_berg(G%isd:G%ied,G%jsd:G%jed), fluxes%frac_shelf_h(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    allocate(fluxes%ustar_shelf(G%isd:G%ied,G%jsd:G%jed), fluxes%sw(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    allocate(fluxes%lw(G%isd:G%ied,G%jsd:G%jed), fluxes%latent(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    allocate(fluxes%evap(G%isd:G%ied,G%jsd:G%jed), fluxes%sens(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    allocate(fluxes%salt_flux(G%isd:G%ied,G%jsd:G%jed), fluxes%lprec(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    allocate(sfc%frazil(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    ! The columns are set in the halo rows too, and the halo columns are left without icebergs or shelf.
    fluxes%ustar_shelf(:,:) = ustar_sh * fx%US%m_to_Z * fx%US%T_to_s
    do n=1,4
      i = G%isc + n - 1
      fluxes%area_berg(i,:) = berg_area(n) ; fluxes%frac_shelf_h(i,:) = shelf_frac(n)
      fluxes%ustar_berg(i,:) = berg_ustar(n) * fx%US%m_to_Z * fx%US%T_to_s
    enddo
    fluxes%sw(:,:) = 150.0 * fx%US%W_m2_to_QRZ_T ; fluxes%lw(:,:) = -50.0 * fx%US%W_m2_to_QRZ_T
    fluxes%latent(:,:) = -80.0 * fx%US%W_m2_to_QRZ_T ; fluxes%sens(:,:) = 10.0 * fx%US%W_m2_to_QRZ_T
    fluxes%evap(:,:) = 2.0e-5 * fx%US%kg_m2s_to_RZ_T ; fluxes%lprec(:,:) = 3.0e-5 * fx%US%kg_m2s_to_RZ_T
    fluxes%salt_flux(:,:) = 4.0e-6 * fx%US%kg_m2s_to_RZ_T
    sfc%frazil(:,:) = 1.0e6 * fx%US%J_kg_to_Q * fx%US%kg_m3_to_R * fx%US%m_to_Z
    call iceberg_fluxes(G, fx%US, fluxes, .true., sfc, dt_s*fx%US%s_to_T, CS)
    above(:) = (pass == 1) .and. [.true., .false., .true., .false.]
    evap_f = -1.0e6 / (1800.0 * 3.0e5)
    do j=G%jsc,G%jec ; do n=1,4
      i = G%isc + n - 1
      call check_real(error, fluxes%frac_shelf_h(i,j), berg_area(n) + shelf_frac(n), thr=1e-12, &
                      more="fluxes: the iceberg fraction is added to the shelf fraction in column "//to_string(n))
      call check_real(error, fluxes%ustar_shelf(i,j)*fx%US%Z_to_m*fx%US%s_to_T, ustar_sh + berg_ustar(n), &
                      thr=1e-12, more="fluxes: the iceberg friction velocity is added in column "//to_string(n))
      call check_cell_fluxes(error, fx, fluxes, sfc, i, j, above(n), evap_f, &
                             merge("with the threshold, column ", "without threshold, column  ", pass == 1)// &
                             to_string(n))
    enddo ; enddo
    ! The routine works on the whole data domain, halos included.
    call check_real(error, fluxes%frac_shelf_h(G%isc,G%jsd), 0.6, thr=1e-12, &
                    more="fluxes: the iceberg fraction is added in a halo row")
    call check_real(error, fluxes%frac_shelf_h(G%isd,G%jsc), 0.0, thr=0.0, &
                    more="fluxes: a halo column without icebergs or shelf keeps a fraction of zero")
    call check_cell_fluxes(error, fx, fluxes, sfc, G%isc, G%jsd, pass == 1, evap_f, "in a halo row")

    call iceberg_fluxes(G, fx%US, fluxes, .false., sfc, dt_s*fx%US%s_to_T, CS)
    do n=1,4
      i = G%isc + n - 1
      call check_real(error, fluxes%frac_shelf_h(i,G%jsc), berg_area(n), thr=1e-12, &
                      more="fluxes: without a shelf the fraction is only that of the icebergs")
      call check_real(error, fluxes%ustar_shelf(i,G%jsc)*fx%US%Z_to_m*fx%US%s_to_T, berg_ustar(n), thr=1e-12, &
                      more="fluxes: without a shelf the friction velocity is only that of the icebergs")
    enddo
    end associate
    deallocate(fluxes%area_berg, fluxes%ustar_berg, fluxes%mass_berg, fluxes%frac_shelf_h, fluxes%ustar_shelf)
    deallocate(fluxes%sw, fluxes%lw, fluxes%latent, fluxes%evap, fluxes%sens, fluxes%salt_flux, fluxes%lprec)
    deallocate(sfc%frazil)
    call test_fixture_end(fx)
  enddo
end subroutine test_fluxes

end module MOM_marine_ice_tests
