! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the background diapycnal diffusivity and viscosity profiles.
!!
!! The profiles are tested through calculate_bkgnd_mixing, using a row of columns that are placed at
!! chosen latitudes and longitudes.  Most tests set all unit-conversion factors to 1 so that internal
!! units are numerically MKS, while the tests whose names end in "rescaled" use different integer powers
!! of 2 for the depth, thickness and time units, so that the expected MKS values are unchanged but any
!! missing or misplaced conversion factor is detected.  The expected values are the published formulas:
!!  - Henyey et al. (1986) latitudinal scaling, as simplified here, of the surface diffusivity
!!      Kd(lat) = Kd * |sin(lat)| acosh(N0_2Omega / |sin(lat)|) / (sin(30 deg) acosh(N0_2Omega / sin(30 deg)))
!!    which is 1 at 30 degrees, bounded below by Kd_min and returned to Kd_min poleward of Henyey_max_lat;
!!  - the CM2M-like tanh dependence Kd * (1 + scale * 0.5 * tanh((|lat| - 35) / 5)), bounded below by Kd_min;
!!  - Bryan and Lewis (1979) profile Kd(z) = c1 + (c2 / pi) atan(c3 (z - c4)), evaluated at interfaces;
!!  - the horizontally varying background of Danabasoglu et al. (2012).
module MOM_bkgnd_mixing_tests

use MOM_bkgnd_mixing, only : bkgnd_mixing_cs, calculate_bkgnd_mixing
use MOM_unit_scaling, only : unit_scale_type, unit_no_scaling_init
use MOM_variables, only : ocean_grid_type, thermo_var_ptrs
use MOM_verticalGrid, only : verticalGrid_type
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, check_real, check_real_array

implicit none ; private

public :: collect_tests

real, parameter :: pi = 4.0 * atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: deg_to_rad = pi / 180.0 !< Conversion from degrees to radians [radian degree-1]
real, parameter :: Kd0 = 1.0e-4 !< The interior background diffusivity used in the tests [m2 s-1]
real, parameter :: Kd_min0 = 1.0e-6 !< The minimum diffusivity used in the tests [m2 s-1]
real, parameter :: vdc1_0 = 0.16e-4 !< The default Ledwell diffusivity, BCKGRND_VDC1 [m2 s-1]
real, parameter :: vdc_eq0 = 0.01e-4 !< The default Gregg equatorial diffusivity, BCKGRND_VDC_EQ [m2 s-1]
real, parameter :: vdc_psim0 = 0.13e-4 !< The default maximum PSI diffusivity, BCKGRND_VDC_PSIM [m2 s-1]
real, parameter :: vdc_banda0 = 1.0e-4 !< The default Banda Sea diffusivity, BCKGRND_VDC_BAN [m2 s-1]
real, parameter :: bl_c1 = 8.0e-5 !< The Bryan-Lewis diffusivity at the depth bl_c4 [m2 s-1]
real, parameter :: bl_c2 = 1.05e-4 !< The amplitude of the Bryan-Lewis variation in diffusivity [m2 s-1]
real, parameter :: bl_c3 = 4.5e-3 !< The inverse length scale of the Bryan-Lewis transition [m-1]
real, parameter :: bl_c4 = 2500.0 !< The depth of the center of the Bryan-Lewis transition [m]
real, parameter :: rtol = 1.0e-12 !< Relative tolerance for formulas that are evaluated with different but
                                  !! mathematically equal expressions; the error is a few roundings of
                                  !! transcendental functions, i.e. a few times 1e-16, with some margin.

!> Everything needed to call calculate_bkgnd_mixing for one or more rows of columns
type :: fixture
  type(ocean_grid_type) :: G !< The grid
  type(verticalGrid_type) :: GV !< The vertical grid, with the thickness and diffusivity conversion factors
  type(unit_scale_type), pointer :: US => null() !< Unit scaling, with all factors 1 unless rescaled
  type(thermo_var_ptrs) :: tv !< The thermodynamic variables, which are not used
  type(bkgnd_mixing_cs), pointer :: CS => null() !< The control structure
  real, allocatable :: h(:,:,:) !< Layer thicknesses [H ~> m]
  real, allocatable :: N2(:,:) !< Squared buoyancy frequency [T-2 ~> s-2]
  real, allocatable :: Kd_lay(:,:) !< Diffusivity in layers [H Z T-1 ~> m2 s-1]
  real, allocatable :: Kd_int(:,:) !< Diffusivity at interfaces [H Z T-1 ~> m2 s-1]
  real, allocatable :: Kv(:,:) !< Viscosity at interfaces [H Z T-1 ~> m2 s-1]
  integer :: ni !< Number of columns
  integer :: nz !< Number of layers
end type fixture

contains

!> Collect the background mixing tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("constant diffusivity", test_constant), &
    new_unittest("Henyey scaling is 1 at 30 degrees", test_henyey_30), &
    new_unittest("Henyey scaling matches published formula", test_henyey_formula), &
    new_unittest("Henyey scaling is hemispherically symmetric", test_henyey_symmetric), &
    new_unittest("Henyey scaling increases with latitude", test_henyey_monotonic), &
    new_unittest("Henyey scaling is floored at Kd_min", test_henyey_floor), &
    new_unittest("Henyey scaling returns to Kd_min poleward of max latitude", test_henyey_max_lat), &
    new_unittest("Henyey scaling depends on N0_2Omega", test_henyey_n0), &
    new_unittest("tanh latitude function matches formula", test_tanh_formula), &
    new_unittest("tanh latitude function is symmetric and floored", test_tanh_symmetric_floor), &
    new_unittest("mixed layer diffusivity profile", test_mixed_layer), &
    new_unittest("no mixed layer structure when Kd equals Kd_tot_ml", test_no_mixed_layer), &
    new_unittest("Bryan-Lewis profile matches published formula", test_bl_formula), &
    new_unittest("Bryan-Lewis profile is monotonic and bounded", test_bl_monotonic), &
    new_unittest("Bryan-Lewis layer values average interfaces", test_bl_layers), &
    new_unittest("horizontally varying background formula", test_horiz_formula), &
    new_unittest("horizontally varying background Banda Sea", test_horiz_banda), &
    new_unittest("horizontally varying background is uniform in depth", test_horiz_uniform), &
    new_unittest("the row index selects latitude, longitude and thickness", test_row_index), &
    new_unittest("Henyey scaling matches published formula, rescaled", test_henyey_formula_rescaled), &
    new_unittest("tanh latitude function matches formula, rescaled", test_tanh_formula_rescaled), &
    new_unittest("mixed layer diffusivity profile, rescaled", test_mixed_layer_rescaled), &
    new_unittest("Bryan-Lewis profile matches published formula, rescaled", test_bl_formula_rescaled), &
    new_unittest("Bryan-Lewis layer values average interfaces, rescaled", test_bl_layers_rescaled), &
    new_unittest("horizontally varying background formula, rescaled", test_horiz_formula_rescaled) ]
end subroutine collect_tests

!> Set up a fixture for nj rows of ni columns of nz layers of the given thickness.
subroutine setup(fx, ni, h, nj, rescaled)
  type(fixture),     intent(inout) :: fx !< The fixture being set up
  integer,           intent(in)    :: ni !< Number of columns
  real,              intent(in)    :: h(:) !< Layer thicknesses [m]
  integer, optional, intent(in)    :: nj !< Number of rows, 1 by default
  logical, optional, intent(in)    :: rescaled !< If true, use conversion factors for the depth, thickness and
                                             !! time units that are different integer powers of 2, rather than 1
  ! Local variables
  logical :: rescale ! If true, use conversion factors that are not 1
  integer :: nz, ny, i, j

  nz = size(h)
  ny = 1 ; if (present(nj)) ny = nj
  rescale = .false. ; if (present(rescaled)) rescale = rescaled
  fx%ni = ni ; fx%nz = nz
  fx%G%isd = 1 ; fx%G%ied = ni ; fx%G%jsd = 1 ; fx%G%jed = ny
  fx%G%isc = 1 ; fx%G%iec = ni ; fx%G%jsc = 1 ; fx%G%jec = ny
  allocate(fx%G%geoLatT(ni,ny), source=0.0)
  allocate(fx%G%geoLonT(ni,ny), source=0.0)

  nullify(fx%US) ; call unit_no_scaling_init(fx%US)
  fx%GV%H_to_m = 1.0 ; fx%GV%m_to_H = 1.0
  if (rescale) then
    ! These are integer powers of 2, so the rescaling is exact.  The thickness units differ from the depth
    ! units, so H Z T-1 differs from Z2 T-1.  calculate_bkgnd_mixing uses only the factors set here, so the
    ! other combinations in US, which involve the horizontal length, density, enthalpy or tracer units, are
    ! left as 1.
    fx%US%Z_to_m = 0.125 ; fx%US%m_to_Z = 8.0
    fx%US%T_to_s = 32.0 ; fx%US%s_to_T = 0.03125
    fx%US%Z2_T_to_m2_s = (fx%US%Z_to_m**2) * fx%US%s_to_T
    fx%US%m2_s_to_Z2_T = (fx%US%m_to_Z**2) * fx%US%T_to_s
    fx%GV%H_to_m = 16.0 ; fx%GV%m_to_H = 0.0625
  endif
  fx%GV%ke = nz
  fx%GV%Boussinesq = .true.
  fx%GV%H_to_Z = fx%GV%H_to_m * fx%US%m_to_Z
  fx%GV%Z_to_H = fx%US%Z_to_m * fx%GV%m_to_H
  fx%GV%m2_s_to_HZ_T = (fx%GV%m_to_H * fx%US%m_to_Z) * fx%US%T_to_s
  fx%GV%HZ_T_to_m2_s = 1.0 / fx%GV%m2_s_to_HZ_T
  fx%GV%H_subroundoff = 1.0e-20 * fx%GV%m_to_H
  allocate(fx%h(ni,ny,nz), fx%N2(ni,nz), source=0.0)
  do j=1,ny ; do i=1,ni ; fx%h(i,j,:) = h(:) * fx%GV%m_to_H ; enddo ; enddo
  allocate(fx%Kd_lay(ni,nz), fx%Kd_int(ni,nz+1), fx%Kv(ni,nz+1), source=0.0)

  ! These are the defaults that bkgnd_mixing_init uses when each of the schemes is turned on, except that
  ! KD, KD_MIN and the mixed layer values are set for the tests, and every scheme starts turned off.
  allocate(fx%CS)
  fx%CS%Kd = Kd0 * fx%GV%m2_s_to_HZ_T ; fx%CS%Kd_min = Kd_min0 * fx%GV%m2_s_to_HZ_T
  fx%CS%Kd_tot_ml = Kd0 * fx%GV%m2_s_to_HZ_T ; fx%CS%Hmix = 0.0
  fx%CS%omega = 7.2921e-5 * fx%US%T_to_s ; fx%CS%N0_2Omega = 20.0 ; fx%CS%Henyey_max_lat = 95.0
  fx%CS%prandtl_bkgnd = 1.0 ; fx%CS%Kd_tanh_lat_scale = 0.0
  fx%CS%Bryan_Lewis_c1 = 0.0 ; fx%CS%Bryan_Lewis_c2 = 0.0 ; fx%CS%Bryan_Lewis_c3 = 0.0 ; fx%CS%Bryan_Lewis_c4 = 0.0
  fx%CS%bckgrnd_vdc1 = vdc1_0 * fx%GV%m2_s_to_HZ_T ; fx%CS%bckgrnd_vdc_eq = vdc_eq0 * fx%GV%m2_s_to_HZ_T
  fx%CS%bckgrnd_vdc_psim = vdc_psim0 * fx%GV%m2_s_to_HZ_T
  fx%CS%bckgrnd_vdc_Banda = vdc_banda0 * fx%GV%m2_s_to_HZ_T
  fx%CS%Kd_tanh_lat_fn = .false. ; fx%CS%Bryan_Lewis_diffusivity = .false.
  fx%CS%horiz_varying_background = .false. ; fx%CS%Henyey_IGW_background = .false.
  fx%CS%physical_OBL_scheme = .true. ; fx%CS%debug = .false.
end subroutine setup

!> Release the memory in a fixture.
subroutine teardown(fx)
  type(fixture), intent(inout) :: fx !< The fixture being cleaned up

  deallocate(fx%G%geoLatT, fx%G%geoLonT, fx%h, fx%N2, fx%Kd_lay, fx%Kd_int, fx%Kv, fx%CS, fx%US)
end subroutine teardown

!> Calculate the background mixing for a row of a fixture.
subroutine run(fx, j)
  type(fixture),     intent(inout) :: fx !< The fixture being used
  integer, optional, intent(in)    :: j  !< The row to use, 1 by default
  ! Local variables
  integer :: jr ! The row to use

  jr = 1 ; if (present(j)) jr = j
  call calculate_bkgnd_mixing(fx%h, fx%tv, fx%N2, fx%Kd_lay, fx%Kd_int, fx%Kv, jr, fx%G, fx%GV, fx%US, fx%CS)
end subroutine run

!> The Henyey et al. scaling factor for a latitude, as in the published formula [nondim].
real function henyey_factor(lat, N0_2Omega)
  real, intent(in) :: lat !< Latitude [degrees_N]
  real, intent(in) :: N0_2Omega !< Ratio of the buoyancy frequency to twice the rotation rate [nondim]
  real :: s ! The absolute value of the sine of latitude [nondim]
  real :: s30 ! The sine of 30 degrees [nondim]

  s = abs(sin(lat * deg_to_rad)) ; s30 = sin(30.0 * deg_to_rad)
  henyey_factor = (s * acosh(N0_2Omega / s)) / (s30 * acosh(N0_2Omega / s30))
end function henyey_factor

!> The horizontally varying background diffusivity of Danabasoglu et al. (2012) away from the Banda Sea,
!! with the default parameters: the equatorial value, two Gaussian bumps at 28.9 degrees (scaled by psim)
!! and the Ledwell value, which goes as (lat/10)**2 within 10 degrees of the equator [m2 s-1].
real function horiz_bkgnd(lat)
  real, intent(in) :: lat !< Latitude [degrees_N]

  horiz_bkgnd = (vdc_eq0 + vdc_psim0 * exp(-(0.4 * (lat - 28.9))**2)) + vdc_psim0 * exp(-(0.4 * (lat + 28.9))**2)
  if (abs(lat) < 10.0) then
    horiz_bkgnd = horiz_bkgnd + vdc1_0 * (lat / 10.0)**2
  else
    horiz_bkgnd = horiz_bkgnd + vdc1_0
  endif
end function horiz_bkgnd

!> Without any of the optional schemes the diffusivity is constant and the viscosity is Prandtl times that.
subroutine test_constant(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(fixture) :: fx ! The test columns
  integer :: k

  call setup(fx, 2, (/ 10.0, 20.0, 30.0 /))
  fx%CS%prandtl_bkgnd = 2.5
  fx%G%geoLatT(:,1) = (/ 10.0, -70.0 /)
  call run(fx)
  call check_real_array(error, fx%Kd_lay(1,:), (/ Kd0, Kd0, Kd0 /), more="layer diffusivity, column 1", thr=0.0)
  call check_real_array(error, fx%Kd_lay(2,:), (/ Kd0, Kd0, Kd0 /), more="layer diffusivity, column 2", thr=0.0)
  call check_real_array(error, fx%Kd_int(1,:), (/ 0.0, Kd0, Kd0, 0.0 /), more="interface diffusivity", thr=0.0)
  call check_real_array(error, fx%Kv(1,:), (/ 0.0, 2.5*Kd0, 2.5*Kd0, 0.0 /), more="viscosity is Prandtl * Kd", thr=0.0)
  do k=1,4
    call check_real(error, fx%Kv(2,k), 2.5 * fx%Kd_int(2,k), more="Kv = Pr Kd", thr=0.0)
  enddo
  call teardown(fx)
end subroutine test_constant

!> At 30 degrees latitude the Henyey scaling is exactly 1, as sin(30 deg) acosh(N/sin(30 deg)) is the
!! normalisation.
subroutine test_henyey_30(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(fixture) :: fx ! The test columns

  call setup(fx, 2, (/ 10.0, 20.0 /))
  fx%CS%Henyey_IGW_background = .true.
  fx%G%geoLatT(:,1) = (/ 30.0, -30.0 /)
  call run(fx)
  call check_real(error, fx%Kd_lay(1,1), Kd0, more="30N", thr=rtol*Kd0)
  call check_real(error, fx%Kd_lay(2,2), Kd0, more="30S", thr=rtol*Kd0)
  call check_real(error, fx%Kd_int(1,2), Kd0, more="30N interface", thr=rtol*Kd0)
  call teardown(fx)
end subroutine test_henyey_30

!> Compare against the published |sin| acosh(N0/|sin|) latitude dependence at several latitudes.
subroutine test_henyey_formula(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call henyey_formula(error, rescaled=.false.)
end subroutine test_henyey_formula

!> Compare against the published Henyey latitude dependence with rescaled units.
subroutine test_henyey_formula_rescaled(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call henyey_formula(error, rescaled=.true.)
end subroutine test_henyey_formula_rescaled

!> Compare against the published |sin| acosh(N0/|sin|) latitude dependence at several latitudes,
!! with or without rescaled units.
subroutine henyey_formula(error, rescaled)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical, intent(in) :: rescaled !< If true, use conversion factors that are not 1
  type(fixture) :: fx ! The test columns
  real :: lats(6) ! Latitudes to test [degrees_N]
  real :: Kd(6) ! The diffusivity in the top layer [m2 s-1]
  character(len=40) :: label ! A label for failure messages
  integer :: i

  lats = (/ 5.0, 12.0, 20.0, 45.0, 60.0, 90.0 /)
  call setup(fx, 6, (/ 10.0, 20.0 /), rescaled=rescaled)
  fx%CS%Henyey_IGW_background = .true.
  fx%G%geoLatT(:,1) = lats
  call run(fx)
  Kd(:) = fx%Kd_lay(:,1) * fx%GV%HZ_T_to_m2_s
  do i=1,6
    write(label, '("latitude ",f5.1)') lats(i)
    call check_real(error, Kd(i), Kd0 * henyey_factor(lats(i), 20.0), more=trim(label), &
                    thr=rtol*Kd0*henyey_factor(lats(i), 20.0))
  enddo
  ! The value at 90 degrees is Kd * acosh(N0) / (0.5 acosh(2 N0)) = 1.68 Kd for N0 = 20.
  call check_real(error, Kd(6) / Kd0, acosh(20.0) / (0.5 * acosh(40.0)), more="pole", thr=rtol)
  call teardown(fx)
end subroutine henyey_formula

!> The scaling depends only on the absolute value of the latitude.
subroutine test_henyey_symmetric(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(fixture) :: fx ! The test columns

  call setup(fx, 4, (/ 10.0, 20.0 /))
  fx%CS%Henyey_IGW_background = .true.
  fx%G%geoLatT(:,1) = (/ 17.0, -17.0, 64.0, -64.0 /)
  call run(fx)
  call check_real(error, fx%Kd_lay(1,1), fx%Kd_lay(2,1), more="17N vs 17S", thr=0.0)
  call check_real(error, fx%Kd_lay(3,1), fx%Kd_lay(4,1), more="64N vs 64S", thr=0.0)
  call teardown(fx)
end subroutine test_henyey_symmetric

!> With N0/(2 Omega) = 20 the scaling increases with latitude, from the equator to the pole.
subroutine test_henyey_monotonic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(fixture) :: fx ! The test columns
  character(len=40) :: label ! A label for failure messages
  integer :: i

  call setup(fx, 8, (/ 10.0, 20.0 /))
  fx%CS%Henyey_IGW_background = .true.
  fx%CS%Kd_min = 0.0
  fx%G%geoLatT(:,1) = (/ 1.0, 3.0, 8.0, 15.0, 30.0, 50.0, 75.0, 90.0 /)
  call run(fx)
  do i=1,7
    write(label, '("column ",i0," below column ",i0)') i, i+1
    call check(error, fx%Kd_lay(i,1) < fx%Kd_lay(i+1,1), .true., more=trim(label))
  enddo
  call teardown(fx)
end subroutine test_henyey_monotonic

!> At the equator the scaling is zero, so the diffusivity is the floor Kd_min, as it is within a
!! small distance of the equator where the scaling is less than Kd_min / Kd.
subroutine test_henyey_floor(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(fixture) :: fx ! The test columns

  call setup(fx, 3, (/ 10.0, 20.0 /))
  fx%CS%Henyey_IGW_background = .true.
  fx%G%geoLatT(:,1) = (/ 0.0, 0.001, 0.2 /)
  call run(fx)
  call check_real(error, fx%Kd_lay(1,1), Kd_min0, more="equator", thr=0.0)
  ! The scaling at 0.001 degrees is about 1e-4, which is below Kd_min / Kd = 1e-2.
  call check(error, henyey_factor(0.001, 20.0) < Kd_min0 / Kd0, .true., more="test latitude is below the floor")
  call check_real(error, fx%Kd_lay(2,1), Kd_min0, more="0.001 degrees", thr=0.0)
  ! Further from the equator the scaling is above the floor, and the floor is not applied.
  call check_real(error, fx%Kd_lay(3,1), Kd0 * henyey_factor(0.2, 20.0), more="0.2 degrees", &
                  thr=rtol*Kd0*henyey_factor(0.2, 20.0))
  call check(error, fx%Kd_lay(3,1) > Kd_min0, .true., more="0.2 degrees is above the floor")
  call teardown(fx)
end subroutine test_henyey_floor

!> Poleward of Henyey_max_lat the diffusivity returns to the minimum.
subroutine test_henyey_max_lat(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(fixture) :: fx ! The test columns

  call setup(fx, 4, (/ 10.0, 20.0 /))
  fx%CS%Henyey_IGW_background = .true.
  fx%CS%Henyey_max_lat = 60.0
  fx%G%geoLatT(:,1) = (/ 59.0, 60.0, 61.0, -80.0 /)
  call run(fx)
  call check_real(error, fx%Kd_lay(1,1), Kd0 * henyey_factor(59.0, 20.0), more="inside", &
                  thr=rtol*Kd0*henyey_factor(59.0, 20.0))
  call check_real(error, fx%Kd_lay(2,1), Kd0 * henyey_factor(60.0, 20.0), more="at the maximum latitude", &
                  thr=rtol*Kd0*henyey_factor(60.0, 20.0))
  call check_real(error, fx%Kd_lay(3,1), Kd_min0, more="outside", thr=0.0)
  call check_real(error, fx%Kd_lay(4,1), Kd_min0, more="outside, southern hemisphere", thr=0.0)
  call teardown(fx)
end subroutine test_henyey_max_lat

!> The normalisation is at 30 degrees for any N0/(2 Omega), so the scaling there stays 1, while the
!! polar value changes.
subroutine test_henyey_n0(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(fixture) :: fx ! The test columns

  call setup(fx, 2, (/ 10.0, 20.0 /))
  fx%CS%Henyey_IGW_background = .true.
  fx%CS%N0_2Omega = 5.0
  fx%G%geoLatT(:,1) = (/ 30.0, 90.0 /)
  call run(fx)
  call check_real(error, fx%Kd_lay(1,1), Kd0, more="30N, N0_2Omega=5", thr=rtol*Kd0)
  call check_real(error, fx%Kd_lay(2,1), Kd0 * acosh(5.0) / (0.5 * acosh(10.0)), more="90N, N0_2Omega=5", &
                  thr=rtol*Kd0*henyey_factor(90.0, 5.0))
  call teardown(fx)
end subroutine test_henyey_n0

!> Compare with Kd (1 + scale 0.5 tanh((|lat| - 35) / 5)).
subroutine test_tanh_formula(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call tanh_formula(error, rescaled=.false.)
end subroutine test_tanh_formula

!> Compare with the tanh latitude function with rescaled units.
subroutine test_tanh_formula_rescaled(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call tanh_formula(error, rescaled=.true.)
end subroutine test_tanh_formula_rescaled

!> Compare with Kd (1 + scale 0.5 tanh((|lat| - 35) / 5)), with or without rescaled units.
subroutine tanh_formula(error, rescaled)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical, intent(in) :: rescaled !< If true, use conversion factors that are not 1
  type(fixture) :: fx ! The test columns
  real :: lats(5) ! Latitudes to test [degrees_N]
  real :: Kd(5) ! The diffusivity in the top layer [m2 s-1]
  character(len=40) :: label ! A label for failure messages
  integer :: i

  lats = (/ 0.0, 20.0, 35.0, 45.0, 80.0 /)
  call setup(fx, 5, (/ 10.0, 20.0 /), rescaled=rescaled)
  fx%CS%Kd_tanh_lat_fn = .true. ; fx%CS%Kd_tanh_lat_scale = 0.4
  fx%G%geoLatT(:,1) = lats
  call run(fx)
  Kd(:) = fx%Kd_lay(:,1) * fx%GV%HZ_T_to_m2_s
  do i=1,5
    write(label, '("latitude ",f5.1)') lats(i)
    call check_real(error, Kd(i), Kd0 * (1.0 + 0.4 * 0.5 * tanh((lats(i) - 35.0) / 5.0)), &
                    more=trim(label), thr=rtol*Kd0)
  enddo
  ! The transition latitude is 35 degrees, where the diffusivity is exactly Kd.
  call check_real(error, Kd(3), Kd0, more="35 degrees", thr=rtol*Kd0)
  call teardown(fx)
end subroutine tanh_formula

!> The tanh function depends on |lat| and is floored by Kd_min, which matters for large negative scale.
subroutine test_tanh_symmetric_floor(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(fixture) :: fx ! The test columns

  call setup(fx, 3, (/ 10.0, 20.0 /))
  fx%CS%Kd_tanh_lat_fn = .true. ; fx%CS%Kd_tanh_lat_scale = 0.4
  fx%G%geoLatT(:,1) = (/ 50.0, -50.0, 0.0 /)
  call run(fx)
  call check_real(error, fx%Kd_lay(1,1), fx%Kd_lay(2,1), more="50N vs 50S", thr=0.0)
  ! With scale = -2 the diffusivity at high latitude is Kd (1 - tanh(11)) = 5e-10 Kd, which is below the floor.
  fx%CS%Kd_tanh_lat_scale = -2.0
  fx%G%geoLatT(:,1) = (/ 90.0, -90.0, 35.0 /)
  call run(fx)
  call check_real(error, fx%Kd_lay(1,1), Kd_min0, more="floored at 90N", thr=0.0)
  call check_real(error, fx%Kd_lay(2,1), Kd_min0, more="floored at 90S", thr=0.0)
  call check_real(error, fx%Kd_lay(3,1), Kd0, more="not floored at 35N", thr=rtol*Kd0)
  call teardown(fx)
end subroutine test_tanh_symmetric_floor

!> Without a physical boundary layer scheme the diffusivity is Kd_tot_ml in layers whose centers are
!! within Hmix of the surface, the surface value Kd_sfc below 2 Hmix and linear in depth in between.
subroutine test_mixed_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call mixed_layer(error, rescaled=.false.)
end subroutine test_mixed_layer

!> Check the mixed layer diffusivity profile with rescaled units.
subroutine test_mixed_layer_rescaled(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call mixed_layer(error, rescaled=.true.)
end subroutine test_mixed_layer_rescaled

!> Check the mixed layer diffusivity profile, with or without rescaled units.  The surface value Kd_sfc
!! is set by the Henyey scaling, so that it differs from Kd away from 30 degrees.
subroutine mixed_layer(error, rescaled)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical, intent(in) :: rescaled !< If true, use conversion factors that are not 1
  type(fixture) :: fx ! The test columns
  real :: lats(2) ! Latitudes of the columns [degrees_N]
  real :: Kml ! The mixed layer diffusivity [m2 s-1]
  real :: Kd_sfc ! The surface value of the diffusivity, which applies below 2 Hmix [m2 s-1]
  real :: expected(6) ! The expected layer values [m2 s-1]
  real :: Kd_lay(6) ! The layer diffusivities [m2 s-1]
  real :: Kd_int(7) ! The interface diffusivities [m2 s-1]
  character(len=16) :: col ! A label for the column in failure messages
  integer :: i, k

  lats = (/ 30.0, 60.0 /)
  call setup(fx, 2, (/ 10.0, 10.0, 10.0, 10.0, 10.0, 10.0 /), rescaled=rescaled)
  Kml = 5.0e-3
  fx%CS%physical_OBL_scheme = .false. ; fx%CS%Kd_tot_ml = Kml * fx%GV%m2_s_to_HZ_T
  fx%CS%Hmix = 25.0 * fx%GV%m_to_H ; fx%CS%prandtl_bkgnd = 2.5
  fx%CS%Henyey_IGW_background = .true. ; fx%G%geoLatT(:,1) = lats
  call run(fx)
  do i=1,2
    write(col, '("latitude ",f4.1)') lats(i)
    Kd_lay(:) = fx%Kd_lay(i,:) * fx%GV%HZ_T_to_m2_s
    Kd_int(:) = fx%Kd_int(i,:) * fx%GV%HZ_T_to_m2_s
    ! Kd_sfc is Kd at 30 degrees and 1.514799e-4 m2 s-1 at 60 degrees, where the layer values below the mixed
    ! layer are 5e-3, 5e-3, 5e-3, 3.060592e-3, 1.121184e-3 and 1.514799e-4 m2 s-1, rather than the values of
    ! 3.04e-3, 1.08e-3 and 1e-4 m2 s-1 in the last three layers if Kd were used in place of Kd_sfc.
    Kd_sfc = Kd0 * henyey_factor(lats(i), 20.0)
    ! Layer centers are at 5, 15, 25, 35, 45 and 55 m.
    expected(1:3) = Kml
    expected(4) = Kml + (Kd_sfc - Kml) * (35.0 - 25.0) / 25.0
    expected(5) = Kml + (Kd_sfc - Kml) * (45.0 - 25.0) / 25.0
    expected(6) = Kd_sfc
    ! The tolerance is a few roundings of values of order 5e-3 (1e-18), with margin.
    call check_real_array(error, Kd_lay, expected, more="layer diffusivities, "//trim(col), thr=1.0e-15)
    call check(error, all(Kd_lay(1:5) >= Kd_lay(2:6)), .true., &
               more="decreases with depth towards Kd_sfc, "//trim(col))
    do k=2,6
      call check_real(error, Kd_int(k), 0.5 * (expected(k-1) + expected(k)), &
                      more="interface is the mean of layers, "//trim(col), thr=1.0e-15)
    enddo
    call check_real(error, Kd_int(1), 0.0, more="top interface, "//trim(col), thr=0.0)
    call check_real(error, Kd_int(7), 0.0, more="bottom interface, "//trim(col), thr=0.0)
    do k=1,7
      call check_real(error, fx%Kv(i,k), 2.5 * fx%Kd_int(i,k), more="Kv = Pr Kd, "//trim(col), thr=0.0)
    enddo
  enddo
  call teardown(fx)
end subroutine mixed_layer

!> The mixed layer structure is skipped if Kd_tot_ml equals Kd, even if the surface value Kd_sfc differs
!! from Kd.
subroutine test_no_mixed_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(fixture) :: fx ! The test columns
  real :: Kd_sfc ! The surface value of the diffusivity [m2 s-1]

  call setup(fx, 1, (/ 10.0, 10.0, 10.0 /))
  fx%CS%physical_OBL_scheme = .false. ; fx%CS%Hmix = 25.0
  fx%CS%Henyey_IGW_background = .true. ; fx%G%geoLatT(1,1) = 60.0
  call run(fx)
  ! The surface value at 60 degrees is 1.514799e-4 m2 s-1.  If the mixed layer structure were not skipped,
  ! all three layers, whose centers are within Hmix of the surface, would have Kd_tot_ml = Kd = 1e-4 m2 s-1.
  Kd_sfc = Kd0 * henyey_factor(60.0, 20.0)
  call check_real_array(error, fx%Kd_lay(1,:), (/ Kd_sfc, Kd_sfc, Kd_sfc /), more="Kd_tot_ml = Kd", &
                        thr=rtol*Kd_sfc)
  call teardown(fx)
end subroutine test_no_mixed_layer

!> Evaluate the Bryan and Lewis (1979) profile at depth z [m2 s-1].
real function bl_profile(c1, c2, c3, c4, z)
  real, intent(in) :: c1 !< Diffusivity at z = c4 [m2 s-1]
  real, intent(in) :: c2 !< Amplitude of the variation [m2 s-1]
  real, intent(in) :: c3 !< Inverse length scale of the transition [m-1]
  real, intent(in) :: c4 !< The depth of the center of the transition [m]
  real, intent(in) :: z  !< Depth [m]

  bl_profile = c1 + (c2 / pi) * atan(c3 * (z - c4))
end function bl_profile

!> Set up the Bryan-Lewis parameters of CVMix's documented example, in the fixture's units.
subroutine set_bl(fx)
  type(fixture), intent(inout) :: fx !< The fixture being used

  fx%CS%Bryan_Lewis_diffusivity = .true.
  fx%CS%Bryan_Lewis_c1 = bl_c1 * fx%US%m2_s_to_Z2_T ; fx%CS%Bryan_Lewis_c2 = bl_c2 * fx%US%m2_s_to_Z2_T
  fx%CS%Bryan_Lewis_c3 = bl_c3 * fx%US%Z_to_m ; fx%CS%Bryan_Lewis_c4 = bl_c4 * fx%US%m_to_Z
  fx%CS%Kd = 0.0 ; fx%CS%prandtl_bkgnd = 3.0
end subroutine set_bl

!> The interface diffusivities are c1 + (c2/pi) atan(c3 (z - c4)) at the interface depths.
subroutine test_bl_formula(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call bl_formula(error, rescaled=.false.)
end subroutine test_bl_formula

!> Compare with the Bryan-Lewis profile with rescaled units, which tests the unit conversions of the
!! thicknesses, the four coefficients and the diffusivities and viscosities that CVMix returns.
subroutine test_bl_formula_rescaled(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call bl_formula(error, rescaled=.true.)
end subroutine test_bl_formula_rescaled

!> The interface diffusivities are c1 + (c2/pi) atan(c3 (z - c4)) at the interface depths, with or
!! without rescaled units.
subroutine bl_formula(error, rescaled)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical, intent(in) :: rescaled !< If true, use conversion factors that are not 1
  type(fixture) :: fx ! The test columns
  real :: z(5) ! The interface depths [m]
  real :: Kd_int(5) ! The interface diffusivities [m2 s-1]
  real :: Kv(5) ! The interface viscosities [m2 s-1]
  integer :: k

  call setup(fx, 1, (/ 100.0, 900.0, 1500.0, 2500.0 /), rescaled=rescaled)
  call set_bl(fx)
  z = (/ 0.0, 100.0, 1000.0, 2500.0, 5000.0 /)
  call run(fx)
  Kd_int(:) = fx%Kd_int(1,:) * fx%GV%HZ_T_to_m2_s
  Kv(:) = fx%Kv(1,:) * fx%GV%HZ_T_to_m2_s
  do k=1,5
    ! The tolerance is a few roundings of values of order 1e-4 (1e-20), with margin.
    call check_real(error, Kd_int(k), bl_profile(bl_c1, bl_c2, bl_c3, bl_c4, z(k)), &
                    more="interface depth "//depth_label(z(k)), thr=1.0e-18)
    call check_real(error, Kv(k), 3.0 * bl_profile(bl_c1, bl_c2, bl_c3, bl_c4, z(k)), &
                    more="viscosity at interface depth "//depth_label(z(k)), thr=1.0e-18)
  enddo
  ! At the depth c4 the arctangent vanishes, so the diffusivity is exactly c1.
  call check_real(error, Kd_int(4), bl_c1, more="at z = c4", thr=1.0e-18)
  call teardown(fx)
end subroutine bl_formula

!> A short label for a depth, used in failure messages.
function depth_label(z) result(label)
  real, intent(in) :: z !< Depth [m]
  character(len=16) :: label !< The label

  write(label, '(f8.1," m")') z
end function depth_label

!> With c2 > 0 and c3 > 0 the diffusivity increases with depth, and it stays within c1 +/- c2/2.
subroutine test_bl_monotonic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(fixture) :: fx ! The test columns
  integer :: k

  call setup(fx, 1, (/ 50.0, 200.0, 750.0, 1500.0, 2500.0, 3000.0 /))
  call set_bl(fx)
  call run(fx)
  do k=1,6
    call check(error, fx%Kd_int(1,k+1) > fx%Kd_int(1,k), .true., more="increases across layer "//achar(48+k))
  enddo
  do k=1,7
    call check(error, fx%Kd_int(1,k) > bl_c1 - 0.5 * bl_c2, .true., &
               more="above c1 - c2/2 at interface "//achar(48+k))
    call check(error, fx%Kd_int(1,k) < bl_c1 + 0.5 * bl_c2, .true., &
               more="below c1 + c2/2 at interface "//achar(48+k))
  enddo
  ! Reversing the sign of c2 reverses the direction of the profile.
  fx%CS%Bryan_Lewis_c2 = -bl_c2
  call run(fx)
  call check(error, all(fx%Kd_int(1,2:7) < fx%Kd_int(1,1:6)), .true., more="negative c2 decreases with depth")
  call teardown(fx)
end subroutine test_bl_monotonic

!> The layer diffusivity is the constant background plus the mean of the diffusivity at the
!! interfaces above and below.
subroutine test_bl_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call bl_layers(error, rescaled=.false.)
end subroutine test_bl_layers

!> Check the Bryan-Lewis layer diffusivities with rescaled units.
subroutine test_bl_layers_rescaled(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call bl_layers(error, rescaled=.true.)
end subroutine test_bl_layers_rescaled

!> The layer diffusivity is the constant background plus the mean of the diffusivity at the
!! interfaces above and below, with or without rescaled units.
subroutine bl_layers(error, rescaled)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical, intent(in) :: rescaled !< If true, use conversion factors that are not 1
  type(fixture) :: fx ! The test columns
  real :: Kd_lay(4) ! The layer diffusivities [m2 s-1]
  real :: Kd_int(5) ! The interface diffusivities [m2 s-1]
  integer :: k

  call setup(fx, 1, (/ 100.0, 900.0, 1500.0, 2500.0 /), rescaled=rescaled)
  call set_bl(fx)
  fx%CS%Kd = 2.0e-6 * fx%GV%m2_s_to_HZ_T
  call run(fx)
  Kd_lay(:) = fx%Kd_lay(1,:) * fx%GV%HZ_T_to_m2_s
  Kd_int(:) = fx%Kd_int(1,:) * fx%GV%HZ_T_to_m2_s
  do k=1,4
    call check_real(error, Kd_lay(k), 2.0e-6 + 0.5 * (Kd_int(k) + Kd_int(k+1)), &
                    more="layer "//achar(48+k), thr=1.0e-18)
  enddo
  call teardown(fx)
end subroutine bl_layers

!> The horizontally varying background of Danabasoglu et al. is the sum of the equatorial value, the
!! two Gaussian bumps at 28.9 degrees (scaled by psim) and the Ledwell value, which goes as
!! (lat/10)**2 within 10 degrees of the equator.
subroutine test_horiz_formula(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call horiz_formula(error, rescaled=.false.)
end subroutine test_horiz_formula

!> Compare with the horizontally varying background with rescaled units.
subroutine test_horiz_formula_rescaled(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call horiz_formula(error, rescaled=.true.)
end subroutine test_horiz_formula_rescaled

!> Compare with the horizontally varying background of Danabasoglu et al., with or without rescaled units.
subroutine horiz_formula(error, rescaled)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical, intent(in) :: rescaled !< If true, use conversion factors that are not 1
  type(fixture) :: fx ! The test columns
  real :: lats(6) ! Latitudes to test [degrees_N]
  real :: Kd(6) ! The diffusivity at the top interface [m2 s-1]
  character(len=40) :: label ! A label for failure messages
  integer :: i

  call setup(fx, 6, (/ 10.0, 20.0 /), rescaled=rescaled)
  fx%CS%horiz_varying_background = .true. ; fx%CS%Kd = 0.0 ; fx%CS%prandtl_bkgnd = 2.0
  lats = (/ 0.0, 5.0, -5.0, 28.9, -28.9, 60.0 /)
  fx%G%geoLatT(:,1) = lats ; fx%G%geoLonT(:,1) = 200.0 ! Well away from the Banda Sea
  call run(fx)
  Kd(:) = fx%Kd_int(:,1) * fx%GV%HZ_T_to_m2_s
  do i=1,6
    write(label, '("latitude ",f5.1)') lats(i)
    call check_real(error, Kd(i), horiz_bkgnd(lats(i)), more=trim(label), thr=1.0e-18)
  enddo
  ! At the equator only the equatorial value remains, up to the tails of the Gaussians (exp(-133)).
  call check_real(error, Kd(1), vdc_eq0, more="equator is the Gregg value", thr=1.0e-18)
  ! At 5 degrees on either side of the equator the Ledwell value is a quarter of its full value.
  call check_real(error, Kd(3), vdc_eq0 + 0.25 * vdc1_0, more="Ledwell value at 5S", thr=1.0e-18)
  call check_real(error, Kd(2), Kd(3), more="5N vs 5S", thr=1.0e-18)
  ! At 28.9 degrees the northern bump is at its maximum.
  call check_real(error, Kd(4), (vdc_eq0 + vdc_psim0) + vdc1_0, more="PSI maximum", thr=1.0e-18)
  ! The result is symmetric about the equator away from the Banda Sea.
  call check_real(error, Kd(4), Kd(5), more="28.9N vs 28.9S", thr=1.0e-18)
  call teardown(fx)
end subroutine horiz_formula

!> The Banda Sea boxes are set to the Banda value, with the documented open and closed bounds.  The boxes
!! are -4 < lat < -1 and 103 < lon < 134 (north), -7 < lat <= -4 and 106 < lon < 140 (middle), and
!! -8.3 < lat <= -7 and 111 < lon < 142 (south), so each of the twelve bounds is tested at its edge.
subroutine test_horiz_banda(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: n = 18 ! The number of columns
  type(fixture) :: fx ! The test columns
  real :: lats(n) ! The latitudes of the columns [degrees_N]
  real :: lons(n) ! The longitudes of the columns [degrees_E]
  logical :: in_banda(n) ! True if a column is in the Banda Sea
  character(len=64) :: labels(n) ! The descriptions of the columns
  integer :: i

  lats(1:8) = (/ -2.0, -5.0, -7.5, -2.0, 0.0, -2.0, -1.0, -4.0 /)
  lons(1:8) = (/ 120.0, 120.0, 120.0, 50.0, 120.0, -240.0, 120.0, 140.0 /)
  in_banda(1:8) = (/ .true., .true., .true., .false., .false., .true., .false., .false. /)
  labels(1:8) = [character(len=64) :: "north Banda Sea", "middle Banda Sea", "south Banda Sea", &
                 "outside in longitude", "outside in latitude", "longitude -240 is 120E", &
                 "latitude -1 is excluded from the north box", "longitude 140 is excluded from the middle box"]
  ! The remaining bounds; at latitudes -4 and -7, the longitudes 104 and 108 are only within the box to the north.
  lats(9:18) = (/ -2.0, -2.0, -4.0, -4.0, -5.0, -7.0, -7.0, -7.5, -7.5, -8.3 /)
  lons(9:18) = (/ 103.0, 134.0, 104.0, 120.0, 106.0, 108.0, 120.0, 111.0, 142.0, 120.0 /)
  in_banda(9:18) = (/ .false., .false., .false., .true., .false., .false., .true., .false., .false., .false. /)
  labels(9:18) = [character(len=64) :: "longitude 103 is excluded from the north box", &
                  "longitude 134 is excluded from the north box", &
                  "latitude -4 is excluded from the north box", &
                  "latitude -4 is included in the middle box", &
                  "longitude 106 is excluded from the middle box", &
                  "latitude -7 is excluded from the middle box", &
                  "latitude -7 is included in the south box", &
                  "longitude 111 is excluded from the south box", &
                  "longitude 142 is excluded from the south box", &
                  "latitude -8.3 is excluded from the south box"]

  call setup(fx, n, (/ 10.0, 20.0 /))
  fx%CS%horiz_varying_background = .true. ; fx%CS%Kd = 0.0
  fx%G%geoLatT(:,1) = lats ; fx%G%geoLonT(:,1) = lons
  call run(fx)
  do i=1,n
    call check(error, fx%Kd_int(i,1) == vdc_banda0, in_banda(i), more=trim(labels(i)))
  enddo
  call teardown(fx)
end subroutine test_horiz_banda

!> The horizontally varying background does not vary with depth, and the viscosity is the Prandtl
!! number times the diffusivity.
subroutine test_horiz_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(fixture) :: fx ! The test columns
  integer :: k

  call setup(fx, 2, (/ 10.0, 20.0, 30.0 /))
  fx%CS%horiz_varying_background = .true. ; fx%CS%Kd = 0.0 ; fx%CS%prandtl_bkgnd = 2.0
  fx%G%geoLatT(:,1) = (/ 15.0, -40.0 /) ; fx%G%geoLonT(:,1) = 10.0
  call run(fx)
  do k=2,4
    call check_real(error, fx%Kd_int(1,k), fx%Kd_int(1,1), more="uniform in depth, column 1", thr=0.0)
    call check_real(error, fx%Kd_int(2,k), fx%Kd_int(2,1), more="uniform in depth, column 2", thr=0.0)
  enddo
  do k=1,4
    call check_real(error, fx%Kv(1,k), 2.0 * fx%Kd_int(1,k), more="Kv = Pr Kd", thr=0.0)
  enddo
  do k=1,3
    call check_real(error, fx%Kd_lay(2,k), fx%Kd_int(2,1), more="layer = interface value", thr=0.0)
  enddo
  call teardown(fx)
end subroutine test_horiz_uniform

!> The latitudes, longitudes and thicknesses are taken from the row j that is passed to
!! calculate_bkgnd_mixing, here the second row of the computational domain, whose values all differ
!! from those in the first row.
subroutine test_row_index(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(fixture) :: fx ! The test columns
  real :: lats(4) ! The latitudes of the second row [degrees_N]
  real :: Kml ! The mixed layer diffusivity [m2 s-1]
  real :: Kd_sfc ! The surface value of the diffusivity [m2 s-1]
  real :: expected(6) ! The expected layer diffusivities [m2 s-1]
  integer :: i, k

  call setup(fx, 4, (/ 10.0, 10.0, 10.0, 10.0, 10.0, 10.0 /), nj=2)
  ! The layers in the second row are twice as thick, with centers at 10, 30, 50, 70, 90 and 110 m.
  fx%h(:,2,:) = 20.0 * fx%GV%m_to_H

  ! The Henyey scaling with a mixed layer.  In the second row the first column is at 60N, within
  ! Henyey_max_lat, and the second is at 70N, poleward of it, while the first row is at 20N.
  fx%CS%Henyey_IGW_background = .true. ; fx%CS%Henyey_max_lat = 65.0
  Kml = 5.0e-3
  fx%CS%physical_OBL_scheme = .false. ; fx%CS%Kd_tot_ml = Kml ; fx%CS%Hmix = 25.0
  fx%G%geoLatT(:,1) = 20.0 ; fx%G%geoLatT(:,2) = (/ 60.0, 70.0, 60.0, 60.0 /)
  call run(fx, 2)
  do i=1,2
    if (i == 1) then ; Kd_sfc = Kd0 * henyey_factor(60.0, 20.0)
    else ; Kd_sfc = Kd_min0 ; endif
    expected(1) = Kml ; expected(2) = Kml + (Kd_sfc - Kml) * (30.0 - 25.0) / 25.0 ; expected(3:6) = Kd_sfc
    call check_real_array(error, fx%Kd_lay(i,:), expected, more="Henyey with a mixed layer, column "//achar(48+i), &
                          thr=1.0e-15)
  enddo

  ! The tanh latitude function, at 60N in the second row.
  fx%CS%Henyey_IGW_background = .false. ; fx%CS%physical_OBL_scheme = .true.
  fx%CS%Kd_tanh_lat_fn = .true. ; fx%CS%Kd_tanh_lat_scale = 0.4
  call run(fx, 2)
  call check_real(error, fx%Kd_lay(1,1), Kd0 * (1.0 + 0.4 * 0.5 * tanh((60.0 - 35.0) / 5.0)), &
                  more="tanh latitude function", thr=rtol*Kd0)

  ! The horizontally varying background, with the first row on the equator away from the Banda Sea, and the
  ! second with one column in the Banda Sea and three on either side of the equator.
  fx%CS%Kd_tanh_lat_fn = .false. ; fx%CS%horiz_varying_background = .true. ; fx%CS%Kd = 0.0
  lats = (/ -5.0, 5.0, 28.9, -28.9 /)
  fx%G%geoLatT(:,1) = 0.0 ; fx%G%geoLonT(:,1) = 200.0
  fx%G%geoLatT(:,2) = lats ; fx%G%geoLonT(:,2) = (/ 120.0, 200.0, 200.0, 200.0 /)
  call run(fx, 2)
  call check(error, fx%Kd_int(1,1) == vdc_banda0, .true., more="Banda Sea in the second row")
  do i=2,4
    call check_real(error, fx%Kd_int(i,1), horiz_bkgnd(lats(i)), more="horizontally varying, column "//achar(48+i), &
                    thr=1.0e-18)
  enddo

  ! The Bryan-Lewis profile, with interfaces at 0, 20, 40, 60, 80, 100 and 120 m in the second row.
  fx%CS%horiz_varying_background = .false. ; call set_bl(fx)
  call run(fx, 2)
  do k=1,7
    call check_real(error, fx%Kd_int(1,k), bl_profile(bl_c1, bl_c2, bl_c3, bl_c4, 20.0*(k-1)), &
                    more="Bryan-Lewis at interface depth "//depth_label(20.0*(k-1)), thr=1.0e-18)
  enddo
  call teardown(fx)
end subroutine test_row_index

end module MOM_bkgnd_mixing_tests
