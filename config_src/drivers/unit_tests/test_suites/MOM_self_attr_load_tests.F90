! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the calculation of self-attraction and loading (SAL) in MOM_self_attr_load.
!!
!! The tests use the shared grid of the test fixture, which the driver sets to be a global spherical grid of
!! 96 x 48 cells.  The scalar approximation multiplies the sea surface height anomaly by a constant.  The
!! spherical harmonics method multiplies each harmonic of degree n by (3/(2n+1)) (rho_ocean/rho_earth) (1 + k_n - h_n)
!! for the sea surface height, or by (3/(2n+1)) (1 + k_n - h_n) / (rho_earth g) for the bottom pressure anomaly,
!! in which h_n and k_n are the load Love numbers.  As 1 + k_0 - h_0 = 0, a uniform change gives no SAL.  The
!! expected values use a field with harmonics of every degree from 0 to 4, with cosine and sine terms and orders 0 to
!! 2, which the transform returns to within the error of the midpoint rule in latitude (see
!! MOM_spherical_harmonics_tests), and the Love numbers from get_love_numbers.  The densities are set well away from
!! their defaults.  The inputs and outputs are compared in MKS units, so that a run with dimensional rescaling tests
!! the consistency of the units.
!!
!! When both SAL_SCALAR_APPROX (which defaults to TIDES) and SAL_HARMONICS are true, calc_SAL uses the scalar
!! approximation and ignores SAL_HARMONICS, with no warning.  Whether this precedence is intended is not documented,
!! so no test sets both options, and the order of the two methods in calc_SAL is not pinned.
module MOM_self_attr_load_tests

use MOM_grid, only : ocean_grid_type
use MOM_io, only : create_MOM_file, MOM_write_field, MOM_field, MOM_infra_file, vardesc, var_desc
use MOM_load_love_numbers, only : get_love_numbers
use MOM_self_attr_load, only : SAL_CS, SAL_init, SAL_end, calc_SAL, scalar_SAL_sensitivity
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, remove_files
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: PI = 4.0 * atan(1.0) !< 3.14159... [nondim]
real, parameter :: DEG = PI / 180.0 !< Converts degrees to radians [rad degree-1]
real, parameter :: rhoE_param = 5000.0 !< The density of the solid earth in the tests, away from the
                                       !! default of 5517 [kg m-3]
real, parameter :: rhoW_param = 1100.0 !< The density of sea water for SAL in the tests, away from the
                                       !! default of RHO_0 [kg m-3]
real, parameter :: sht_tol = 3.0e-3 !< The tolerance of the harmonics method relative to the largest expected
                                    !! value [nondim].  The error of the transform is 1.65e-3 of the maximum.
integer, parameter :: n_terms = 9 !< The number of harmonics in the test field
integer, parameter :: term_degree(n_terms) = [0, 1, 1, 2, 1, 2, 2, 3, 4] !< The degree of each harmonic
character(len=*), parameter :: pbot_file = "sal_pbot.nc" !< The reference bottom pressure file

contains

!> Collect the self-attraction and loading tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("scalar approximation", test_scalar), &
    new_unittest("scalar approximation with iterated tides", test_scalar_prev), &
    new_unittest("no method gives no SAL", test_none), &
    new_unittest("scalar approximation with bottom pressure anomaly", test_scalar_bpa), &
    new_unittest("spherical harmonics with sea surface height", test_sht), &
    new_unittest("spherical harmonics with bottom pressure anomaly", test_sht_bpa), &
    new_unittest("spherical harmonics of degree 0 give no SAL", test_sht_degree0) ]
end subroutine collect_tests

!> The test field of anomalies [m], a sum of harmonics of degree 1 and 2, which are the real harmonics
!! of the module with the given amplitudes (without normalization): P_1,0 ~ sin(lat), P_1,1 ~ cos(lat)cos(lon),
!! P_2,0 ~ (3 sin(lat)**2 - 1)/2.
subroutine harmonic_field(G, a10, a11, a20, eta)
  type(ocean_grid_type), intent(in)  :: G   !< The grid
  real,                  intent(in)  :: a10 !< The amplitude of the degree 1, order 0 harmonic [A]
  real,                  intent(in)  :: a11 !< The amplitude of the degree 1, order 1 harmonic [A]
  real,                  intent(in)  :: a20 !< The amplitude of the degree 2, order 0 harmonic [A]
  real,                  intent(out) :: eta(G%isd:G%ied,G%jsd:G%jed) !< The field [A]
  integer :: i, j
  real :: s, c, lon ! The sine and cosine of latitude and the longitude [nondim], [rad]

  eta(:,:) = 0.0
  do j=G%jsd,G%jed ; do i=G%isd,G%ied
    s = sin(G%geoLatT(i,j)*DEG) ; c = cos(G%geoLatT(i,j)*DEG) ; lon = G%geoLonT(i,j)*DEG
    eta(i,j) = a10*s + a11*c*cos(lon) + a20*(0.5*(3.0*s**2 - 1.0))
  enddo ; enddo
end subroutine harmonic_field

!> A field with harmonics of degrees 0 to 4, orders 0 to 2, and both cosine and sine terms in longitude,
!! each unnormalized and multiplied by its amplitude: 1, sin(lat), cos(lat) cos(lon), (3 sin(lat)**2 - 1)/2,
!! cos(lat) sin(lon), sin(lat) cos(lat) sin(lon), cos(lat)**2 cos(2 lon), P_3,0 = (5 sin(lat)**3 - 3 sin(lat))/2
!! and cos(lat)**2 (7 sin(lat)**2 - 1) cos(2 lon), the last proportional to P_4,2.  The degrees are term_degree.
subroutine rich_field(G, amp, eta)
  type(ocean_grid_type), intent(in)  :: G   !< The grid
  real,                  intent(in)  :: amp(n_terms) !< The amplitudes of the harmonics [A]
  real,                  intent(out) :: eta(G%isd:G%ied,G%jsd:G%jed) !< The field [A]
  integer :: i, j
  real :: s, c, lon ! The sine and cosine of latitude and the longitude [nondim], [rad]

  do j=G%jsd,G%jed ; do i=G%isd,G%ied
    s = sin(G%geoLatT(i,j)*DEG) ; c = cos(G%geoLatT(i,j)*DEG) ; lon = G%geoLonT(i,j)*DEG
    eta(i,j) = amp(1) + amp(2)*s + amp(3)*(c*cos(lon)) + amp(4)*(0.5*(3.0*s**2 - 1.0)) + &
               amp(5)*(c*sin(lon)) + amp(6)*((s*c)*sin(lon)) + amp(7)*(c**2*cos(2.0*lon)) + &
               amp(8)*(0.5*(5.0*s**3 - 3.0*s)) + amp(9)*((c**2*(7.0*s**2 - 1.0))*cos(2.0*lon))
  enddo ; enddo
end subroutine rich_field

!> The amplitudes of the harmonics of the test field, in units of a given amplitude [A]
function rich_amp(a) result(amp)
  real, intent(in) :: a !< The scale of the amplitudes [A]
  real :: amp(n_terms) !< The amplitudes of the harmonics [A]
  amp(:) = a * [0.7, 1.0, 0.5, -0.3, 0.8, 1.2, 0.7, 0.6, 0.15]
end function rich_amp

!> The scaling of a harmonic of degree n for the sea surface height [nondim], from the Love numbers
real function love_ssh(n, rhoW)
  integer, intent(in) :: n    !< The degree [nondim]
  real,    intent(in) :: rhoW !< The density of sea water [kg m-3]
  real :: h(0:4), l(0:4), k(0:4) ! The Love numbers [nondim]
  call get_love_numbers(4, h, l, k)
  love_ssh = (3.0 / real(2*n+1)) * (rhoW / rhoE_param) * (1.0 + k(n) - h(n))
end function love_ssh

!> The scaling of a harmonic of degree n for the bottom pressure anomaly [m Pa-1], from the Love numbers
real function love_bpa(n, g_Earth)
  integer, intent(in) :: n       !< The degree [nondim]
  real,    intent(in) :: g_Earth !< The gravitational acceleration [m s-2]
  real :: h(0:4), l(0:4), k(0:4) ! The Love numbers [nondim]
  call get_love_numbers(4, h, l, k)
  love_bpa = (3.0 / real(2*n+1)) * (1.0 + k(n) - h(n)) / (rhoE_param * g_Earth)
end function love_bpa

!> The scalar approximation multiplies the anomaly of the sea surface height by the scalar value, everywhere that
!! calc_SAL fills, which is the computational domain extended by one point on each side.
subroutine test_scalar(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(SAL_CS) :: CS ! The SAL control structure
  type(thermo_var_ptrs) :: tv ! An empty thermodynamic state
  real, allocatable :: h(:,:,:), eta(:,:), eta_sal(:,:) ! Thicknesses [H], SSH [Z] and SAL [Z]
  real :: sens ! The sensitivity of SAL to the SSH [nondim]
  integer :: i, j

  call test_fixture_init(fx, "sal_scalar", [character(len=40) :: 'CALCULATE_SAL = True', &
      'SAL_SCALAR_APPROX = True', 'SAL_SCALAR_VALUE = 0.1'])
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), eta(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(eta_sal(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  h(:,:,:) = 10.0 * fx%GV%m_to_H
  call SAL_init(h, tv, fx%G, fx%GV, fx%US, fx%PF, CS)
  call harmonic_field(fx%G, 1.0, 0.5, -0.3, eta)
  eta(:,:) = eta(:,:) * fx%US%m_to_Z
  call calc_SAL(eta, eta_sal, fx%G, CS)
  do J=fx%G%JscB,fx%G%JecB+1 ; do I=fx%G%IscB,fx%G%IecB+1
    call check_real(error, eta_sal(I,J) * fx%US%Z_to_m, 0.1 * eta(I,J) * fx%US%Z_to_m, thr=1.0e-14, &
                    more="scalar SAL")
  enddo ; enddo
  call scalar_SAL_sensitivity(CS, sens)
  call check_real(error, sens, 0.1, thr=1.0e-14, more="scalar SAL sensitivity")
  call SAL_end(CS)
  call test_fixture_end(fx)
end subroutine test_scalar

!> With the tides from the previous iteration, the scalar and the iteration both contribute to the sensitivity, and
!! with the iteration alone the sensitivity is the scalar value.
subroutine test_scalar_prev(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(SAL_CS) :: CS ! The SAL control structure
  type(thermo_var_ptrs) :: tv ! An empty thermodynamic state
  real, allocatable :: h(:,:,:), eta(:,:), eta_sal(:,:) ! Thicknesses [H], SSH [Z] and SAL [Z]
  real :: sens ! The sensitivity of SAL to the SSH [nondim]
  integer :: i, j, n

  do n=1,2
    call test_fixture_init(fx, "sal_scalar_prev", ([character(len=40) :: 'CALCULATE_SAL = True', &
        'USE_PREVIOUS_TIDES = True', 'SAL_SCALAR_APPROX = '//merge('True ', 'False', n == 1), &
        'SAL_SCALAR_VALUE = 0.1']))
    allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), eta(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
    allocate(eta_sal(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
    h(:,:,:) = 10.0 * fx%GV%m_to_H
    call SAL_init(h, tv, fx%G, fx%GV, fx%US, fx%PF, CS)
    call harmonic_field(fx%G, 1.0, 0.5, -0.3, eta)
    eta(:,:) = eta(:,:) * fx%US%m_to_Z
    call calc_SAL(eta, eta_sal, fx%G, CS)
    call scalar_SAL_sensitivity(CS, sens)
    call check_real(error, sens, merge(0.2, 0.1, n == 1), thr=1.0e-14, &
                    more="sensitivity with previous tides, case "//merge("1", "2", n == 1))
    do J=fx%G%JscB,fx%G%JecB+1 ; do I=fx%G%IscB,fx%G%IecB+1
      call check_real(error, eta_sal(I,J) * fx%US%Z_to_m, merge(0.2, 0.1, n == 1) * eta(I,J) * fx%US%Z_to_m, &
                      thr=1.0e-14, more="SAL with previous tides")
    enddo ; enddo
    call SAL_end(CS)
    call test_fixture_end(fx)
    deallocate(h, eta, eta_sal)
  enddo
end subroutine test_scalar_prev

!> With no method of calculating SAL, the SAL is zero everywhere that calc_SAL fills.
subroutine test_none(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(SAL_CS) :: CS ! The SAL control structure
  type(thermo_var_ptrs) :: tv ! An empty thermodynamic state
  real, allocatable :: h(:,:,:), eta(:,:), eta_sal(:,:) ! Thicknesses [H], SSH [Z] and SAL [Z]
  real :: sens ! The sensitivity of SAL to the SSH [nondim]
  integer :: Isq, Ieq, Jsq, Jeq

  call test_fixture_init(fx, "sal_none", [character(len=40) :: 'CALCULATE_SAL = True'])
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), eta(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(eta_sal(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  Isq = fx%G%IscB ; Ieq = fx%G%IecB ; Jsq = fx%G%JscB ; Jeq = fx%G%JecB
  h(:,:,:) = 10.0 * fx%GV%m_to_H
  call SAL_init(h, tv, fx%G, fx%GV, fx%US, fx%PF, CS)
  call harmonic_field(fx%G, 1.0, 0.5, -0.3, eta)
  eta_sal(:,:) = 1.0
  call calc_SAL(eta, eta_sal, fx%G, CS)
  call check_real(error, maxval(abs(eta_sal(Isq:Ieq+1, Jsq:Jeq+1))), 0.0, thr=0.0, more="no SAL")
  call scalar_SAL_sensitivity(CS, sens)
  call check_real(error, sens, 0.0, thr=0.0, more="no SAL sensitivity")
  call SAL_end(CS)
  call test_fixture_end(fx)
end subroutine test_none

!> Write a reference bottom pressure file of a field on the model grid, optionally with a second variable named pbot
!! holding a different field.
subroutine write_pbot(fx, p, varname, decoy)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  real,                    intent(in) :: p(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed) !< The pressure [Pa]
  character(len=*),        intent(in) :: varname !< The name of the variable with the pressure
  real,          optional, intent(in) :: decoy(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed) !< A different pressure,
                                                 !! which is written as the variable pbot [Pa]
  type(vardesc) :: vars(2) ! The descriptions of the variables
  type(MOM_field) :: fields(2) ! The fields in the file
  type(MOM_infra_file) :: io ! The I/O handle of the file
  real, allocatable :: b(:,:) ! A copy of the pressure [Pa]
  integer :: nvar ! The number of variables in the file

  nvar = 1 ; if (present(decoy)) nvar = 2
  vars(1) = var_desc(varname, units="Pa", longname="Reference bottom pressure", hor_grid='h', z_grid='1', t_grid='1')
  vars(2) = var_desc("pbot", units="Pa", longname="Another pressure", hor_grid='h', z_grid='1', t_grid='1')
  call remove_files(([character(len=40) :: pbot_file]))
  call create_MOM_file(io, pbot_file, vars, nvar, fields, G=fx%G)
  b = p ; call MOM_write_field(io, fields(1), fx%G%Domain, b)
  if (present(decoy)) then
    b = decoy ; call MOM_write_field(io, fields(2), fx%G%Domain, b)
  endif
  call io%close()
end subroutine write_pbot

!> The scalar approximation with the bottom pressure anomaly converts the anomaly to height with the density of the
!! ocean and gravity, after subtracting the reference bottom pressure that is read from a file.  The sensitivity is
!! still the nondimensional scalar value.
subroutine test_scalar_bpa(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(SAL_CS) :: CS ! The SAL control structure
  type(thermo_var_ptrs) :: tv ! An empty thermodynamic state
  real, allocatable :: h(:,:,:), p_ref(:,:), p_anom(:,:), eta(:,:), eta_sal(:,:) ! Thicknesses [H], reference
                           ! pressure [Pa], pressure anomaly [Pa], bottom pressure [R L2 T-2] and SAL [Z]
  real :: expect ! The expected SAL [m]
  real :: g_mks ! The gravitational acceleration [m s-2]
  real :: sens ! The sensitivity of SAL to the SSH [nondim]
  integer :: i, j

  call remove_files(([character(len=40) :: pbot_file]))
  call test_fixture_init(fx, "sal_scalar_bpa", ([character(len=40) :: 'CALCULATE_SAL = True', 'SAL_USE_BPA = True', &
      'SAL_SCALAR_APPROX = True', 'SAL_SCALAR_VALUE = 0.1', 'REF_PBOT_FILE = "'//pbot_file//'"', &
      'RHO_OCEAN_SAL = 1030.0']))
  allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), p_ref(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(p_anom(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), eta(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(eta_sal(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  h(:,:,:) = 10.0 * fx%GV%m_to_H
  g_mks = fx%GV%g_Earth * fx%US%L_to_m**2 * fx%US%m_to_Z * fx%US%s_to_T**2 ! [m s-2]
  call harmonic_field(fx%G, 1.0e4, 5.0e3, -3.0e3, p_anom)
  call harmonic_field(fx%G, 2.0e3, -1.0e3, 0.0, p_ref)
  p_ref(:,:) = 4.0e7 + p_ref(:,:)
  call write_pbot(fx, p_ref, "pbot")
  call SAL_init(h, tv, fx%G, fx%GV, fx%US, fx%PF, CS)
  eta(:,:) = (p_ref(:,:) + p_anom(:,:)) * fx%US%Pa_to_RL2_T2
  call calc_SAL(eta, eta_sal, fx%G, CS)
  ! calc_SAL fills I = Isq..Ieq+1 and J = Jsq..Jeq+1, but the reference pressure that is read from the file is only
  ! filled beyond the computational domain by a halo update, which leaves it zero beyond the closed southern and
  ! northern edges of this grid.  The comparison covers the halo points in i (which also need the halo update of
  ! the reference pressure, as the grid is periodic in longitude) but not those in j.
  do j=fx%G%jsc,fx%G%jec ; do I=fx%G%IscB,fx%G%IecB+1
    expect = (0.1 / (1030.0 * g_mks)) * p_anom(I,j)
    call check_real(error, eta_sal(I,j) * fx%US%Z_to_m, expect, thr=1.0e-9, rel=.true., more="scalar SAL from pressure")
  enddo ; enddo
  call scalar_SAL_sensitivity(CS, sens)
  call check_real(error, sens, 0.1, thr=1.0e-14, more="scalar SAL sensitivity with bottom pressure anomaly")
  call SAL_end(CS)
  call test_fixture_end(fx)
  call remove_files(([character(len=40) :: pbot_file]))
end subroutine test_scalar_bpa

!> The spherical harmonic method scales each harmonic of the sea surface height by the factors from the Love numbers,
!! with or without reproducing sums, which agree to roundoff.
subroutine test_sht(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(SAL_CS) :: CS ! The SAL control structure
  type(thermo_var_ptrs) :: tv ! An empty thermodynamic state
  real, allocatable :: h(:,:,:), eta(:,:), eta_sal(:,:), expect(:,:), sal_1(:,:) ! Thicknesses [H], SSH [Z], SAL [Z],
                           ! the expected SAL [m] and the SAL without reproducing sums [m]
  real :: amp(n_terms) ! The amplitudes of the harmonics [m]
  real :: max_expect ! The largest magnitude of the expected SAL [m]
  real :: sens ! The sensitivity of SAL to the SSH [nondim]
  integer :: n, rep
  character(len=40) :: case_name ! A description of the case

  do rep=1,2
    case_name = merge(" without reproducing sums", " with reproducing sums   ", rep == 1)
    call test_fixture_init(fx, "sal_sht", [character(len=40) :: 'CALCULATE_SAL = True', 'SAL_HARMONICS = True', &
        'SAL_HARMONICS_DEGREE = 4', 'RHO_SOLID_EARTH = 5000.0', 'RHO_OCEAN_SAL = 1100.0', &
        'SHT_REPRODUCING_SUM = '//merge('False', 'True ', rep == 1)])
    allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), eta(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
    allocate(eta_sal(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), expect(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
    if (rep == 1) allocate(sal_1(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
    h(:,:,:) = 10.0 * fx%GV%m_to_H
    call SAL_init(h, tv, fx%G, fx%GV, fx%US, fx%PF, CS)

    amp(:) = rich_amp(1.0)
    call rich_field(fx%G, amp, eta)
    do n=1,n_terms ; amp(n) = love_ssh(term_degree(n), rhoW_param) * amp(n) ; enddo
    call rich_field(fx%G, amp, expect)
    eta(:,:) = eta(:,:) * fx%US%m_to_Z
    call calc_SAL(eta, eta_sal, fx%G, CS, tmp_scale=fx%US%Z_to_m)
    eta_sal(:,:) = eta_sal(:,:) * fx%US%Z_to_m
    ! The halo update fills the halos in i, which are compared too.
    call check_sht(error, fx%G, eta_sal, expect, "spherical harmonics SAL of the sea surface height"//trim(case_name))
    max_expect = maxval(abs(expect(fx%G%isc:fx%G%iec, fx%G%jsc:fx%G%jec)))
    if (rep == 1) then
      sal_1(:,:) = eta_sal(:,:)
    else
      call check_real(error, maxval(abs(eta_sal(fx%G%isd:fx%G%ied, fx%G%jsc:fx%G%jec) - &
                                        sal_1(fx%G%isd:fx%G%ied, fx%G%jsc:fx%G%jec))), 0.0, &
                      thr=1.0e-13*max_expect, more="spherical harmonics SAL with and without reproducing sums")
    endif
    call scalar_SAL_sensitivity(CS, sens)
    call check_real(error, sens, 0.0, thr=0.0, more="spherical harmonics SAL sensitivity"//trim(case_name))
    call SAL_end(CS)
    call test_fixture_end(fx)
    deallocate(h, eta, eta_sal, expect)
  enddo
end subroutine test_sht

!> Compare a SAL from spherical harmonics with the expected values, over the computational domain and the halos in i,
!! relative to the largest expected value.
subroutine check_sht(error, G, sal, expect, msg)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(ocean_grid_type), intent(in) :: G      !< The grid
  real,                  intent(in) :: sal(G%isd:G%ied,G%jsd:G%jed)    !< The SAL [m]
  real,                  intent(in) :: expect(G%isd:G%ied,G%jsd:G%jed) !< The expected SAL [m]
  character(len=*),      intent(in) :: msg    !< A description of the check
  real :: max_expect ! The largest magnitude of the expected SAL [m]

  max_expect = maxval(abs(expect(G%isc:G%iec, G%jsc:G%jec)))
  call check(error, max_expect > 0.0, more="the expected SAL is not zero for "//msg)
  call check_real(error, maxval(abs(sal(G%isd:G%ied, G%jsc:G%jec) - expect(G%isd:G%ied, G%jsc:G%jec))), 0.0, &
                  thr=sht_tol*max_expect, more=msg)
end subroutine check_sht

!> The spherical harmonic method with the bottom pressure anomaly, with the reference pressure read from a variable
!! whose name is set with REF_PBOT_VARNAME, from a file that also has a variable named pbot.
subroutine test_sht_bpa(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(SAL_CS) :: CS ! The SAL control structure
  type(thermo_var_ptrs) :: tv ! An empty thermodynamic state
  real, allocatable :: h(:,:,:), p_ref(:,:), p_anom(:,:), eta(:,:), eta_sal(:,:), expect(:,:), sal_1(:,:)
                           ! Thicknesses [H], reference pressure [Pa], anomaly [Pa], bottom pressure [R L2 T-2],
                           ! SAL [Z], expected SAL [m] and the SAL without reproducing sums [m]
  real :: amp(n_terms) ! The amplitudes of the harmonics [Pa], then of the expected SAL [m]
  real :: g_mks ! The gravitational acceleration [m s-2]
  real :: max_expect ! The largest magnitude of the expected SAL [m]
  real :: sens ! The sensitivity of SAL to the SSH [nondim]
  integer :: n, rep
  character(len=40) :: case_name ! A description of the case

  do rep=1,2
    case_name = merge(" without reproducing sums", " with reproducing sums   ", rep == 1)
    call remove_files(([character(len=40) :: pbot_file]))
    call test_fixture_init(fx, "sal_sht_bpa", ([character(len=40) :: 'CALCULATE_SAL = True', &
        'SAL_HARMONICS = True', 'SAL_USE_BPA = True', 'REF_PBOT_FILE = "'//pbot_file//'"', &
        'REF_PBOT_VARNAME = "pbot_alt"', 'SAL_HARMONICS_DEGREE = 4', 'RHO_SOLID_EARTH = 5000.0', &
        'SHT_REPRODUCING_SUM = '//merge('False', 'True ', rep == 1)]))
    allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), p_ref(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
    allocate(p_anom(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), eta(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
    allocate(eta_sal(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), expect(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
    if (rep == 1) allocate(sal_1(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
    h(:,:,:) = 10.0 * fx%GV%m_to_H
    g_mks = fx%GV%g_Earth * fx%US%L_to_m**2 * fx%US%m_to_Z * fx%US%s_to_T**2 ! [m s-2]
    ! The reference bottom pressure, which is read from a file.  The variable pbot in the same file has another
    ! pressure, so that reading it instead would give wrong results.  (The option SAL_REF_PBOT_CONFIG = "init" is not
    ! tested because find_col_mass in MOM_interface_heights.F90 evaluates associated(p_surf) when p_surf is absent,
    ! which stops the program when SAL_init calls it, #41.)
    call harmonic_field(fx%G, 2.0e3, -1.0e3, 0.0, p_ref)
    p_ref(:,:) = 4.0e7 + p_ref(:,:)
    call harmonic_field(fx%G, -3.0e3, 4.0e3, 2.0e3, p_anom)
    p_anom(:,:) = 3.9e7 + p_anom(:,:)
    call write_pbot(fx, p_ref, "pbot_alt", decoy=p_anom)
    call SAL_init(h, tv, fx%G, fx%GV, fx%US, fx%PF, CS)

    amp(:) = rich_amp(1.0e4)
    call rich_field(fx%G, amp, p_anom)
    do n=1,n_terms ; amp(n) = love_bpa(term_degree(n), g_mks) * amp(n) ; enddo
    call rich_field(fx%G, amp, expect)
    eta(:,:) = (p_ref(:,:) + p_anom(:,:)) * fx%US%Pa_to_RL2_T2
    ! The bottom pressure is unscaled to Pa in the reproducing sums.  (MOM_PressureForce_FV passes US%Z_to_m here,
    ! which gives identical bits as long as the rescaling factors are powers of 2.)
    call calc_SAL(eta, eta_sal, fx%G, CS, tmp_scale=fx%US%RL2_T2_to_Pa)
    eta_sal(:,:) = eta_sal(:,:) * fx%US%Z_to_m
    call check_sht(error, fx%G, eta_sal, expect, "spherical harmonics SAL of the bottom pressure"//trim(case_name))
    max_expect = maxval(abs(expect(fx%G%isc:fx%G%iec, fx%G%jsc:fx%G%jec)))
    if (rep == 1) then
      sal_1(:,:) = eta_sal(:,:)
    else
      call check_real(error, maxval(abs(eta_sal(fx%G%isd:fx%G%ied, fx%G%jsc:fx%G%jec) - &
                                        sal_1(fx%G%isd:fx%G%ied, fx%G%jsc:fx%G%jec))), 0.0, &
                      thr=1.0e-13*max_expect, more="bottom pressure SAL with and without reproducing sums")
    endif
    call scalar_SAL_sensitivity(CS, sens)
    call check_real(error, sens, 0.0, thr=0.0, more="spherical harmonics SAL sensitivity with bottom pressure")
    call SAL_end(CS)
    call test_fixture_end(fx)
    call remove_files(([character(len=40) :: pbot_file]))
    deallocate(h, p_ref, p_anom, eta, eta_sal, expect)
  enddo
end subroutine test_sht_bpa

!> With SAL_HARMONICS_DEGREE = 0 (its default), the only harmonic is the uniform one, which gives no SAL because
!! 1 + k_0 - h_0 = 0 exactly, so the SAL is exactly zero for any field, with the sea surface height or with the bottom
!! pressure anomaly.  (With higher degrees the SAL of a uniform field is not exactly zero, because the transform of a
!! constant leaks into the other harmonics at the level of the quadrature error.)
subroutine test_sht_degree0(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(SAL_CS) :: CS ! The SAL control structure
  type(thermo_var_ptrs) :: tv ! An empty thermodynamic state
  real, allocatable :: h(:,:,:), p_ref(:,:), eta(:,:), eta_sal(:,:) ! Thicknesses [H], reference pressure [Pa],
                           ! SSH [Z] or bottom pressure [R L2 T-2], and SAL [Z]
  integer :: bpa

  do bpa=0,1
    call remove_files(([character(len=40) :: pbot_file]))
    call test_fixture_init(fx, "sal_sht_degree0", ([character(len=40) :: 'CALCULATE_SAL = True', &
        'SAL_HARMONICS = True', 'SAL_HARMONICS_DEGREE = 0', 'RHO_SOLID_EARTH = 5000.0', 'RHO_OCEAN_SAL = 1100.0', &
        'SAL_USE_BPA = '//merge('False', 'True ', bpa == 0), 'REF_PBOT_FILE = "'//pbot_file//'"']))
    allocate(h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), p_ref(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
    allocate(eta(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), eta_sal(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
    h(:,:,:) = 10.0 * fx%GV%m_to_H
    p_ref(:,:) = 4.0e7
    if (bpa == 1) call write_pbot(fx, p_ref, "pbot")
    call SAL_init(h, tv, fx%G, fx%GV, fx%US, fx%PF, CS)
    if (bpa == 1) then
      call rich_field(fx%G, rich_amp(1.0e4), eta)
      eta(:,:) = (p_ref(:,:) + eta(:,:)) * fx%US%Pa_to_RL2_T2
      call calc_SAL(eta, eta_sal, fx%G, CS, tmp_scale=fx%US%RL2_T2_to_Pa)
    else
      call rich_field(fx%G, rich_amp(1.0), eta)
      eta(:,:) = eta(:,:) * fx%US%m_to_Z
      call calc_SAL(eta, eta_sal, fx%G, CS, tmp_scale=fx%US%Z_to_m)
    endif
    call check_real(error, maxval(abs(eta_sal(fx%G%isd:fx%G%ied, fx%G%jsc:fx%G%jec))), 0.0, thr=0.0, &
                    more="SAL of degree 0 with "//merge("sea surface height", "bottom pressure   ", bpa == 0))
    call SAL_end(CS)
    call test_fixture_end(fx)
    call remove_files(([character(len=40) :: pbot_file]))
    deallocate(h, p_ref, eta, eta_sal)
  enddo
end subroutine test_sht_degree0

end module MOM_self_attr_load_tests
