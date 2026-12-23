! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the surface forcing of the idealized hurricane, SCM CVMix, BFB, dumbbell and user-revised configurations
!! in src/user.
!!
!! The grid of these tests is 400 x 300 km, with cell centers at x = -150, -50, 50 and 150 km and y = -100, 0 and
!! 100 km (set by the drivers), so the zonal wind stress is at x = -200, -100, 0, 100 and 200 km and the
!! meridional wind stress at y = -150, -50, 50 and 150 km.  Expected values are in MKS units, so that when the tests
!! are run with dimensional rescaling they check the unit conversions.  Tests that change the masks or the Coriolis
!! parameter of the shared grid restore them before they end.
!!
!! collect_known_bug_tests has tests of the correct behavior where the code has known bugs, which fail on purpose
!! until the bugs are fixed: the NaN wind near the eye of a hurricane without rotation (#386), the
!! continuous drag coefficient of the hurricane at intermediate speeds (#57) and the period of the sea level
!! pressure of the dumbbell (#60).
!!
!! The solo driver initializes only one of these forcings (#387), so it cannot combine the
!! hurricane wind with the SCM CVMix, BFB or dumbbell buoyancy forcing.  These tests call the forcings directly.
module MOM_user_forcing_tests

use MOM_forcing_type, only : forcing, mech_forcing
use MOM_grid, only : ocean_grid_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid, set_test_fplane
use MOM_testdrive_utils, only : check, check_real
use MOM_time_manager, only : time_type, set_time
use MOM_unit_scaling, only : unit_scale_type
use MOM_variables, only : surface
use testdrive, only : error_type, new_unittest, unittest_type

use BFB_surface_forcing, only : BFB_buoyancy_forcing, BFB_surface_forcing_init, BFB_surface_forcing_CS
use dumbbell_surface_forcing, only : dumbbell_buoyancy_forcing, dumbbell_dynamic_forcing
use dumbbell_surface_forcing, only : dumbbell_surface_forcing_init, dumbbell_surface_forcing_CS
use Idealized_Hurricane, only : idealized_hurricane_wind_init, idealized_hurricane_wind_forcing
use Idealized_Hurricane, only : idealized_hurricane_CS
use SCM_CVMix_tests, only : SCM_CVMix_tests_surface_forcing_init, SCM_CVMix_tests_wind_forcing
use SCM_CVMix_tests, only : SCM_CVMix_tests_buoyancy_forcing, SCM_CVMix_tests_CS
use user_revise_forcing, only : user_alter_forcing, user_revise_forcing_init, user_revise_forcing_CS

implicit none ; private

public :: collect_tests, collect_known_bug_tests

real, parameter :: pi = 4.0*atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]

!> The parameters of an idealized hurricane, in MKS units, for the reference calculation of its stress
type :: hurricane_params
  real :: rho_a = 1.2        !< The air density [kg m-3]
  real :: dP = 4400.0        !< The ambient minus central pressure [Pa]
  real :: rmax = 50.0e3      !< The radius of maximum winds [m]
  real :: redge = 10.0       !< The radius of the edge of the hurricane, in radii of maximum winds [nondim]
  real :: ramb = 12.0        !< The radius of ambient winds, in radii of maximum winds [nondim]
  real :: vmax = 65.0        !< The maximum wind speed [m s-1]
  real :: spd = 5.0          !< The translation speed [m s-1]
  real :: dir = pi           !< The direction of translation [radians]
  real :: x0 = 0.0           !< The initial x-position of the center [m]
  real :: y0 = 0.0           !< The initial y-position of the center [m]
  real :: a0_0 = -14.33      !< The axisymmetric inflow angle intercept [degrees]
  real :: a0_r = -0.9        !< The dependence of the axisymmetric inflow angle on radius [degrees]
  real :: a0_s = -0.09       !< The dependence of the axisymmetric inflow angle on wind speed [degrees s m-1]
  real :: a1_0 = 0.14        !< The inflow angle asymmetry intercept [degrees]
  real :: a1_r = 0.04        !< The dependence of the inflow angle asymmetry on radius [degrees]
  real :: a1_s = 0.05        !< The dependence of the inflow angle asymmetry on translation speed [degrees s m-1]
  real :: p1_0 = 85.31       !< The angle between translation and the inflow asymmetry, intercept [degrees]
  real :: p1_r = 6.88        !< The dependence of that angle on radius [degrees]
  real :: p1_s = -9.6        !< The dependence of that angle on translation speed [degrees s m-1]
  real :: cd_calm = 1.2e-3   !< The drag coefficient with weak winds [nondim]
  real :: calm_speed = 11.0  !< The relative wind speed below which the drag coefficient is calm [m s-1]
  real :: cd_windy = 1.8e-3  !< The drag coefficient with strong winds [nondim]
  real :: windy_speed = 20.0 !< The relative wind speed above which the drag coefficient is windy [m s-1]
  real :: cd_int = 0.49      !< The intercept of the drag coefficient times 1000 at intermediate speeds [nondim]
  real :: dcd_du = 0.065     !< The slope of the drag coefficient times 1000 at intermediate speeds [s m-1]
  logical :: old_cd = .false. !< If true, the drag coefficient at intermediate relative speeds is a function of the
                             !! wind speed rather than of the relative speed, as before 20190101
  real :: rho0 = 1035.0      !< The reference density of the ocean, used for the friction velocity [kg m-3]
  real :: gust = 0.0         !< The gustiness that is added to the stress magnitude [Pa]
  logical :: rel = .false.   !< If true, the stress is that of the wind relative to the ocean currents
  logical :: bench = .false. !< If true, the Coriolis term in the wind profile uses the radius in km, and the
                             !! Coriolis parameter is f_bench, as in the benchmark case
  real :: f_bench = 5.5659e-5 !< The Coriolis parameter of the benchmark case [s-1]
end type hurricane_params

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("hurricane stress follows the Holland profile with default parameters", test_hurricane_default), &
    new_unittest("hurricane stress with parameters that are not the defaults and a land cell", &
        test_hurricane_params), &
    new_unittest("hurricane stress relative to currents, with a Coriolis parameter that varies", &
        test_hurricane_currents), &
    new_unittest("hurricane winds are antisymmetric, zero in the eye and strongest at the maximum", &
        test_hurricane_peak), &
    new_unittest("hurricane stress outside the ambient radius follows the drag law", test_hurricane_drag), &
    new_unittest("hurricane answer dates are mathematically equivalent", test_hurricane_dates), &
    new_unittest("hurricane single-column mode and the benchmark Coriolis", test_hurricane_scm), &
    new_unittest("SCM CVMix wind stress, and each of its buoyancy fluxes on its own", test_scm_forcing), &
    new_unittest("BFB buoyancy forcing without restoring and with linear restoring", test_bfb_forcing), &
    new_unittest("dumbbell salinity restoring and sea level pressure", test_dumbbell_forcing), &
    new_unittest("user revised forcing changes nothing", test_user_revise) ]
end subroutine collect_tests

!> Collect the tests of the correct behavior where the code has known bugs.  These fail until the bugs are fixed.
subroutine collect_known_bug_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("hurricane wind is finite near the eye without rotation (#386)", test_bug_eye_nan), &
    new_unittest("hurricane continuous drag coefficient at intermediate speeds (#57)", test_bug_continuous_cd), &
    new_unittest("dumbbell sea level pressure has the period DUMBBELL_SLP_PERIOD (#60)", test_bug_dumbbell_period) ]
end subroutine collect_known_bug_tests

!> Return the speed-dependent drag coefficient of the idealized hurricane, which is calm below calm_speed, windy above
!! windy_speed, and in between a linear function, (cd_int + dcd_du du10) 1e-3, of the relative wind speed, or of the
!! wind speed before 20190101.
real function drag_coef(p, du10, u10)
  type(hurricane_params), intent(in) :: p !< The hurricane parameters
  real,                   intent(in) :: du10 !< The speed of the wind relative to the ocean [m s-1]
  real,                   intent(in) :: u10  !< The wind speed [m s-1]

  if (du10 < p%calm_speed) then
    drag_coef = p%cd_calm
  elseif (du10 < p%windy_speed) then
    if (p%old_cd) then
      drag_coef = (p%cd_int + p%dcd_du*u10) * 1.0e-3
    else
      drag_coef = (p%cd_int + p%dcd_du*du10) * 1.0e-3
    endif
  else
    drag_coef = p%cd_windy
  endif
end function drag_coef

!> The 10 m wind speed of the Holland (1980) profile at a radius from the center, in m s-1.  Inside the radius of the
!! edge of the hurricane it is sqrt(B dP / rho_a (R / r)^B exp(-(R / r)^B) + (r f / 2)^2) - r f / 2, with R the radius
!! of maximum winds and B = vmax^2 rho_a e / dP, which has its maximum, vmax, at r = R when f = 0.  Between the edge and
!! the ambient radius it decreases linearly to zero from its value at the edge, and it is zero outside.
real function holland_wind(p, r, f)
  type(hurricane_params), intent(in) :: p !< The hurricane parameters
  real,                   intent(in) :: r !< The distance from the center [m]
  real,                   intent(in) :: f !< The Coriolis parameter [s-1]
  real :: rr ! The radius in radii of maximum winds [nondim]

  rr = r / p%rmax
  if ((rr > 0.001) .and. (rr <= p%redge)) then
    holland_wind = holland_inner(p, r, f)
  elseif ((rr > p%redge) .and. (rr < p%ramb)) then
    holland_wind = holland_inner(p, p%redge*p%rmax, f) * (p%ramb - rr) / (p%ramb - p%redge)
  else
    holland_wind = 0.0
  endif
end function holland_wind

!> The Holland profile inside the edge of the hurricane, in m s-1
real function holland_inner(p, r, f)
  type(hurricane_params), intent(in) :: p !< The hurricane parameters
  real,                   intent(in) :: r !< The distance from the center [m]
  real,                   intent(in) :: f !< The Coriolis parameter [s-1]
  real :: b, x, rf ! The Holland B parameter [nondim], (R / r)^B [nondim], and half the radius times f [m s-1]

  b = p%vmax**2 * p%rho_a * exp(1.0) / p%dP
  x = (p%rmax / r)**b
  rf = 0.5 * f * r ; if (p%bench) rf = 0.5 * f * r / 1000.0
  holland_inner = sqrt(b * p%dP / p%rho_a * x * exp(-x) + rf**2) - rf
end function holland_inner

!> Calculate the wind stress of the idealized hurricane at a position relative to its center, from the Holland (1980)
!! wind speed, the inflow angle of Zhang and Ulhorn (2012), the translation of the storm, which adds half of its
!! velocity to the wind, and a drag law, tau = rho_a Cd |du| du, with du the wind relative to the ocean current.
subroutine hurricane_ref(p, xx, yy, f, uo, vo, tx, ty)
  type(hurricane_params), intent(in)  :: p  !< The hurricane parameters
  real,                   intent(in)  :: xx !< The x-position relative to the center of the storm [m]
  real,                   intent(in)  :: yy !< The y-position relative to the center of the storm [m]
  real,                   intent(in)  :: f  !< The magnitude of the Coriolis parameter [s-1]
  real,                   intent(in)  :: uo !< The zonal ocean current [m s-1]
  real,                   intent(in)  :: vo !< The meridional ocean current [m s-1]
  real,                   intent(out) :: tx !< The zonal wind stress [Pa]
  real,                   intent(out) :: ty !< The meridional wind stress [Pa]
  ! Local variables
  real :: r, rr, rstr ! The distance from the center [m], and that in radii of maximum winds and its limit [nondim]
  real :: u10, du, dv, du10 ! The wind speed, the components of the relative wind and its speed [m s-1]
  real :: a0, a1 ! The axisymmetric inflow angle and its asymmetry [degrees]
  real :: adir, p1, alph ! The direction from the center, the angle of the asymmetry and the inflow angle [radians]

  r = sqrt(xx**2 + yy**2)
  rr = r / p%rmax
  u10 = holland_wind(p, r, f)
  adir = atan2(yy, xx)
  rstr = min(p%redge, rr)
  a0 = p%a0_r*rstr + p%a0_s*p%vmax + p%a0_0
  a1 = -a0 * (p%a1_r*rstr + p%a1_s*p%spd + p%a1_0)
  p1 = (p%p1_r*rstr + p%p1_s*p%spd + p%p1_0) * pi/180.0
  alph = (a0 - a1*cos((p%dir - adir) - p1)) * pi/180.0
  if (rr > p%redge) alph = alph * max(p%ramb - rr, 0.0) / (p%ramb - p%redge)
  du = u10*sin(adir - pi - alph) - uo + 0.5*p%spd*cos(p%dir)
  dv = u10*cos(adir - alph) - vo + 0.5*p%spd*sin(p%dir)
  du10 = sqrt(du**2 + dv**2)
  tx = p%rho_a * drag_coef(p, du10, u10) * du10 * du
  ty = p%rho_a * drag_coef(p, du10, u10) * du10 * dv
end subroutine hurricane_ref

!> Allocate the surface state with uniform ocean currents on the data domain of the grid
subroutine set_currents(G, sfc, uo, vo)
  type(ocean_grid_type), intent(in)    :: G   !< The grid
  type(surface),         intent(inout) :: sfc !< The surface state
  real,                  intent(in)    :: uo  !< The zonal current [L T-1 ~> m s-1]
  real,                  intent(in)    :: vo  !< The meridional current [L T-1 ~> m s-1]

  if (allocated(sfc%u)) deallocate(sfc%u)
  if (allocated(sfc%v)) deallocate(sfc%v)
  allocate(sfc%u(G%IsdB:G%IedB, G%jsd:G%jed), source=uo)
  allocate(sfc%v(G%isd:G%ied, G%JsdB:G%JedB), source=vo)
end subroutine set_currents

!> Allocate the surface state with ocean currents that are different nonlinear functions of i and j, so that the
!! averages of the currents to the points of the other component are not the value at any one point, and both
!! components are of the order of 1 m s-1.
subroutine set_varying_currents(G, US, sfc)
  type(ocean_grid_type), intent(in)    :: G   !< The grid
  type(unit_scale_type), intent(in)    :: US  !< A dimensional unit scaling type
  type(surface),         intent(inout) :: sfc !< The surface state
  real :: a, b ! The i and j indices relative to the first cell of the computational domain [nondim]
  integer :: i, j

  call set_currents(G, sfc, 0.0, 0.0)
  do j=G%jsd,G%jed ; do I=G%IsdB,G%IedB
    a = real(I - G%isc) ; b = real(j - G%jsc)
    sfc%u(I,j) = (0.6 + 0.15*a - 0.1*b**2) * US%m_s_to_L_T
  enddo ; enddo
  do J=G%JsdB,G%JedB ; do i=G%isd,G%ied
    a = real(i - G%isc) ; b = real(J - G%jsc)
    sfc%v(i,J) = (-0.4 + 0.12*a**2 - 0.2*b + 0.05*a*b) * US%m_s_to_L_T
  enddo ; enddo
end subroutine set_varying_currents

!> Set a Coriolis parameter that is a nonlinear function of i and j, negative in the west and positive in the east,
!! on the shared grid, which the caller has saved with save_shared_grid.
subroutine set_varying_coriolis(G, US)
  type(ocean_grid_type), intent(inout) :: G  !< The grid
  type(unit_scale_type), intent(in)    :: US !< A dimensional unit scaling type
  real :: a, b ! The I and J indices relative to the first cell of the computational domain [nondim]
  integer :: I, J

  do J=G%JsdB,G%JedB ; do I=G%IsdB,G%IedB
    a = real(I - G%isc) ; b = real(J - G%jsc)
    G%CoriolisBu(I,J) = 1.0e-4 * (0.7*a - 1.0 + 0.2*b**2) * US%T_to_s
    G%Coriolis2Bu(I,J) = G%CoriolisBu(I,J)**2
  enddo ; enddo
end subroutine set_varying_coriolis

!> Make the cell (i,j) of the shared grid land, with all of its faces and corners closed.  The caller has saved the
!! grid with save_shared_grid.
subroutine set_land_cell(G, i, j)
  type(ocean_grid_type), intent(inout) :: G !< The grid
  integer,               intent(in)    :: i !< The i-index of the cell
  integer,               intent(in)    :: j !< The j-index of the cell

  G%mask2dT(i,j) = 0.0
  G%mask2dCu(I-1,j) = 0.0 ; G%mask2dCu(I,j) = 0.0
  G%mask2dCv(i,J-1) = 0.0 ; G%mask2dCv(i,J) = 0.0
  G%mask2dBu(I-1,J-1) = 0.0 ; G%mask2dBu(I,J-1) = 0.0 ; G%mask2dBu(I-1,J) = 0.0 ; G%mask2dBu(I,J) = 0.0
end subroutine set_land_cell

!> Initialize the hurricane and calculate its wind stress at a time after the start
subroutine run_hurricane(fx, sfc, forces, CS, secs)
  type(test_fixture_type), intent(in)    :: fx !< The model setup, with the hurricane parameters in its file
  type(surface),           intent(in)    :: sfc !< The surface state
  type(mech_forcing),      intent(inout) :: forces !< The wind stress
  type(idealized_hurricane_CS), pointer  :: CS !< The hurricane control structure
  integer,                 intent(in)    :: secs !< The time since the start [s]

  CS => NULL()
  call idealized_hurricane_wind_init(fx%Time, fx%G, fx%US, fx%PF, CS)
  call idealized_hurricane_wind_forcing(sfc, forces, set_time(secs), fx%G, fx%US, CS)
end subroutine run_hurricane

!> Check the zonal and meridional wind stresses of a hurricane against the reference calculation, with a storm center
!! that has moved from its start by a vector from the translation, as well as the friction velocity and stress
!! magnitude.  The magnitude of the Coriolis parameter at a stress point is that of the average of the two corners at
!! its ends (or f_bench in the benchmark case), and if the stress is relative to the currents, the current normal to
!! the face is that at the stress point and the tangential current is the average of the four nearest points.  The
!! stress is zero where the velocity point is on land, which includes the closed faces at the northern and southern
!! edges of the domain, and the friction velocity and stress magnitude, which are from the averages to tracer points
!! of the squares of the expected stresses, and the gustiness, are zero at land points.
subroutine check_hurricane(error, fx, sfc, forces, p, secs, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(surface),           intent(in) :: sfc !< The surface state, with the ocean currents
  type(mech_forcing),      intent(in) :: forces !< The wind stress
  type(hurricane_params),  intent(in) :: p !< The hurricane parameters
  integer,                 intent(in) :: secs !< The time since the start [s]
  character(len=*),        intent(in) :: label !< The name of the case, for failure messages
  ! Local variables
  real, allocatable :: tx_ref(:,:), ty_ref(:,:) ! The expected stresses [Pa]
  real :: xc, yc ! The center of the storm [m]
  real :: tx, ty ! Expected stresses [Pa]
  real :: uo, vo ! The ocean currents at a stress point [m s-1]
  real :: f      ! The magnitude of the Coriolis parameter at a stress point [s-1]
  real :: mag    ! The expected stress magnitude [Pa]
  real :: to_pa  ! A conversion factor [Pa T2 R-1 L-1 Z-1]
  real :: to_m_s ! A conversion factor [m T s-1 L-1]
  integer :: i, j

  to_pa = fx%US%RLZ_T2_to_Pa ; to_m_s = fx%US%L_T_to_m_s
  allocate(tx_ref(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed), source=0.0)
  allocate(ty_ref(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB), source=0.0)
  xc = p%x0 + real(secs)*p%spd*cos(p%dir)
  yc = p%y0 + real(secs)*p%spd*sin(p%dir)
  do j=fx%G%jsc,fx%G%jec ; do I=fx%G%isc-1,fx%G%iec
    uo = 0.0 ; vo = 0.0
    if (p%rel) then
      uo = sfc%u(I,j) * to_m_s
      vo = 0.25*((sfc%v(i,J) + sfc%v(i+1,J-1)) + (sfc%v(i+1,J) + sfc%v(i,J-1))) * to_m_s
    endif
    f = abs(0.5*(fx%G%CoriolisBu(I,J) + fx%G%CoriolisBu(I,J-1))) * fx%US%s_to_T
    if (p%bench) f = p%f_bench
    call hurricane_ref(p, 1000.0*fx%G%geoLonCu(I,j) - xc, 1000.0*fx%G%geoLatCu(I,j) - yc, f, uo, vo, tx, ty)
    tx_ref(I,j) = tx * fx%G%mask2dCu(I,j)
    call check_real(error, forces%taux(I,j)*to_pa, tx_ref(I,j), thr=1.0e-9*max(0.01, abs(tx)), &
                    more=trim(label)//": zonal wind stress [Pa]")
  enddo ; enddo
  do J=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    uo = 0.0 ; vo = 0.0
    if (p%rel) then
      uo = 0.25*((sfc%u(I,j) + sfc%u(I-1,j+1)) + (sfc%u(I-1,j) + sfc%u(I,j+1))) * to_m_s
      vo = sfc%v(i,J) * to_m_s
    endif
    f = abs(0.5*(fx%G%CoriolisBu(I-1,J) + fx%G%CoriolisBu(I,J))) * fx%US%s_to_T
    if (p%bench) f = p%f_bench
    call hurricane_ref(p, 1000.0*fx%G%geoLonCv(i,J) - xc, 1000.0*fx%G%geoLatCv(i,J) - yc, f, uo, vo, tx, ty)
    ty_ref(i,J) = ty * fx%G%mask2dCv(i,J)
    call check_real(error, forces%tauy(i,J)*to_pa, ty_ref(i,J), thr=1.0e-9*max(0.01, abs(ty)), &
                    more=trim(label)//": meridional wind stress [Pa]")
  enddo ; enddo
  ! The friction velocity and stress magnitude are from the stress averaged to tracer points.
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    mag = fx%G%mask2dT(i,j) * (p%gust + sqrt(0.5*(tx_ref(I-1,j)**2 + tx_ref(I,j)**2) + &
                                             0.5*(ty_ref(i,J-1)**2 + ty_ref(i,J)**2)))
    call check_real(error, forces%tau_mag(i,j)*fx%US%R_to_kg_m3*fx%US%Z_to_m**2*fx%US%s_to_T**2, mag, &
                    thr=1.0e-9*max(0.01, mag), &
                    more=trim(label)//": the stress magnitude is that at tracer points plus the gustiness [Pa]")
    call check_real(error, (forces%ustar(i,j)*fx%US%Z_to_m*fx%US%s_to_T)**2, mag/p%rho0, &
                    thr=1.0e-9*max(1.0e-5, mag/p%rho0), &
                    more=trim(label)//": the friction velocity squared is the stress magnitude over rho0 [m2 s-2]")
  enddo ; enddo
end subroutine check_hurricane

!> The stress with all the default parameters of the hurricane, moving at 5 m s-1 toward 180 degrees, one hour after
!! the start, when its center has moved 18 km in the negative x direction, matches the stress of the reference
!! calculation of the Holland wind speed with a Coriolis parameter of 1e-4 s-1, the Zhang and Ulhorn inflow angle with
!! its asymmetry due to the translation, and the drag law, at every stress point, where the wind speed is in all of the
!! ranges of drag coefficient.  Without relative stress, the ocean current does not matter.
subroutine test_hurricane_default(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: grid_copy ! The grid before this test changes it
  type(hurricane_params) :: p ! The parameters of the hurricane
  type(surface) :: sfc ! The surface state
  type(mech_forcing) :: forces ! The wind stress
  type(idealized_hurricane_CS), pointer :: CS => NULL() ! The hurricane

  call test_fixture_init(fx, "user_forcing_hurr_default")
  call save_shared_grid(fx, grid_copy)
  call set_test_fplane(fx, 1.0e-4 * fx%US%T_to_s)
  call set_currents(fx%G, sfc, 0.7*fx%US%m_s_to_L_T, -0.3*fx%US%m_s_to_L_T)
  call run_hurricane(fx, sfc, forces, CS, 3600)
  call check_hurricane(error, fx, sfc, forces, p, 3600, "hurricane defaults")
  call restore_shared_grid(fx, grid_copy)
  call test_fixture_end(fx)
end subroutine test_hurricane_default

!> With none of the parameters of the wind profile, inflow angle, translation, drag coefficient, gustiness or ocean
!! density at their defaults, the stress, friction velocity and stress magnitude of each of the three vintages of the
!! expressions match the reference calculation with the same parameters, at points where the relative wind speed is
!! in each of the three ranges of the drag coefficient, including one at 11.4 m s-1, between the calm speed, 12 m s-1,
!! and its default.  The cell at x = 50 km, y = 0 is land, so the stresses on its four faces are zero, and so are its
!! friction velocity and stress magnitude, which are not zero elsewhere because of the gustiness.  The currents, which
!! vary, are ignored as the stress is not relative to them.
subroutine test_hurricane_params(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: grid_copy ! The grid before this test changes it
  type(hurricane_params) :: p ! The parameters of the hurricane
  type(surface) :: sfc ! The surface state
  type(mech_forcing) :: forces ! The wind stress
  type(idealized_hurricane_CS), pointer :: CS => NULL() ! The hurricane
  character(len=60) :: lines(29) ! The parameters of a case
  character(len=30) :: label ! The name of the case, for failure messages
  integer :: ic, jc ! The indices of the land cell
  integer :: n

  p%rho_a = 1.15 ; p%dP = 6000.0 ; p%rmax = 50.0e3 ; p%redge = 3.0 ; p%ramb = 4.5 ; p%vmax = 55.0
  p%spd = 6.0 ; p%dir = 120.0*pi/180.0 ; p%x0 = 30.0e3 ; p%y0 = 15.0e3
  p%a0_0 = -12.0 ; p%a0_r = -1.3 ; p%a0_s = -0.07 ; p%a1_0 = 0.2 ; p%a1_r = 0.03 ; p%a1_s = 0.07
  p%p1_0 = 70.0 ; p%p1_r = 5.0 ; p%p1_s = -7.0
  p%cd_calm = 1.0e-3 ; p%calm_speed = 12.0 ; p%cd_windy = 2.2e-3 ; p%windy_speed = 31.0
  p%dcd_du = 0.06 ; p%cd_int = 0.4 ; p%gust = 0.03 ; p%rho0 = 1028.0
  ! Each of the three vintages of the expressions is used.
  do n=1,3
    lines = [character(len=60) :: &
        'IDL_HURR_RHO_AIR = 1.15', 'IDL_HURR_AMBIENT_PRESSURE = 101500.0', 'IDL_HURR_CENTRAL_PRESSURE = 95500.0', &
        'IDL_HURR_RAD_MAX_WIND = 50000.0', 'IDL_HURR_RAD_EDGE = 3.0', 'IDL_HURR_RAD_AMBIENT = 4.5', &
        'IDL_HURR_MAX_WIND = 55.0', 'IDL_HURR_TRAN_SPEED = 6.0', 'IDL_HURR_TRAN_DIR = 120.0', &
        'IDL_HURR_X0 = 30000.0', 'IDL_HURR_Y0 = 15000.0', &
        'IDL_HURR_AXI_INFLOW_0 = -12.0', 'IDL_HURR_AXI_INFLOW_RNORM = -1.3', 'IDL_HURR_AXI_INFLOW_MAX_SPEED = -0.07', &
        'IDL_HURR_ASYM_INFLOW_0 = 0.2', 'IDL_HURR_ASYM_INFLOW_RNORM = 0.03', 'IDL_HURR_ASYM_INFLOW_TR_SPEED = 0.07', &
        'IDL_HURR_INFLOW_DANGLE_0 = 70.0', 'IDL_HURR_INFLOW_DANGLE_RNORM = 5.0', &
        'IDL_HURR_INFLOW_DANGLE_TR_SPEED = -7.0', &
        'IDL_HURR_CD_CALM = 1.0e-3', 'IDL_HURR_CD_CALM_SPEED = 12.0', 'IDL_HURR_CD_WINDY = 2.2e-3', &
        'IDL_HURR_CD_WINDY_SPEED = 31.0', 'IDL_HURR_CD_DCD_DU10 = 0.06', 'IDL_HURR_CD_INTERCEPT = 0.4', &
        'GUST_CONST = 0.03', 'RHO_0 = 1028.0', 'IDL_HURR_ANSWER_DATE = 20240501']
    if (n == 1) lines(29) = 'IDL_HURR_ANSWER_DATE = 20181231'
    if (n == 2) lines(29) = 'IDL_HURR_ANSWER_DATE = 20230101'
    p%old_cd = (n == 1)
    label = "hurricane parameters, vintage "//char(48+n)
    call test_fixture_init(fx, "user_forcing_hurr_params", lines)
    call save_shared_grid(fx, grid_copy)
    call set_test_fplane(fx, 0.6e-4 * fx%US%T_to_s)
    ic = fx%G%isc + 2 ; jc = fx%G%jsc + 1
    call set_land_cell(fx%G, ic, jc)
    call set_varying_currents(fx%G, fx%US, sfc)
    call run_hurricane(fx, sfc, forces, CS, 1800)
    call check_hurricane(error, fx, sfc, forces, p, 1800, label)
    ! The checks above include these, but these make sure that the land cell is there.
    call check(error, (forces%taux(ic-1,jc) == 0.0) .and. (forces%taux(ic,jc) == 0.0) .and. &
               (forces%tauy(ic,jc-1) == 0.0) .and. (forces%tauy(ic,jc) == 0.0), &
               more=trim(label)//": no stress on the faces of a land cell")
    call check(error, (forces%ustar(ic,jc) == 0.0) .and. (forces%tau_mag(ic,jc) == 0.0) .and. &
               (forces%ustar(ic-1,jc) > 0.0) .and. (forces%tau_mag(ic-1,jc) > 0.0), &
               more=trim(label)//": no friction velocity or stress magnitude in a land cell")
    call restore_shared_grid(fx, grid_copy)
    call test_fixture_end(fx)
  enddo
end subroutine test_hurricane_params

!> With the stress relative to ocean currents that vary nonlinearly in both directions, and a Coriolis parameter
!! that also varies, and is negative in the west and positive in the east, the stress of each of the three vintages
!! of the expressions matches the reference calculation, which takes the current normal to each face from that face,
!! the tangential one from the average of the four nearest points, and the magnitude of the average of the Coriolis
!! parameter at the two ends of the face.
subroutine test_hurricane_currents(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: grid_copy ! The grid before this test changes it
  type(hurricane_params) :: p ! The parameters of the hurricane
  type(surface) :: sfc ! The surface state
  type(mech_forcing) :: forces ! The wind stress
  type(idealized_hurricane_CS), pointer :: CS => NULL() ! The hurricane
  character(len=40) :: date_line ! The line that sets the answer date
  integer :: n

  p%rel = .true. ; p%dir = 0.25*pi ; p%spd = 8.0 ; p%redge = 2.0 ; p%ramb = 4.0
  p%x0 = 20.0e3 ; p%y0 = -30.0e3
  do n=1,3
    select case (n)
      case (1) ; date_line = 'IDL_HURR_ANSWER_DATE = 20181231'
      case (2) ; date_line = 'IDL_HURR_ANSWER_DATE = 20230101'
      case default ; date_line = 'IDL_HURR_ANSWER_DATE = 20240501'
    end select
    p%old_cd = (n == 1)
    call test_fixture_init(fx, "user_forcing_hurr_currents", [character(len=60) :: date_line, &
                           'IDL_HURR_TAU_CURR_REL = True', 'IDL_HURR_RAD_EDGE = 2.0', 'IDL_HURR_RAD_AMBIENT = 4.0', &
                           'IDL_HURR_TRAN_SPEED = 8.0', 'IDL_HURR_TRAN_DIR = 45.0', 'IDL_HURR_X0 = 20000.0', &
                           'IDL_HURR_Y0 = -30000.0'])
    call save_shared_grid(fx, grid_copy)
    call set_varying_coriolis(fx%G, fx%US)
    call set_varying_currents(fx%G, fx%US, sfc)
    call run_hurricane(fx, sfc, forces, CS, 1800)
    call check_hurricane(error, fx, sfc, forces, p, 1800, "hurricane relative to currents, vintage "//char(48+n))
    call restore_shared_grid(fx, grid_copy)
    call test_fixture_end(fx)
  enddo
end subroutine test_hurricane_currents

!> With no translation, no Coriolis parameter, a radius of maximum winds of 100 km, a 10 degree inflow angle that does
!! not depend on the radius, wind speed or the translation, and the center at the origin, the Holland wind speed is
!! the maximum wind speed, 65 m s-1, at the radius of maximum wind, which is that of the stress points at (+-100, 0)
!! and (0, +-100) km, where the stress is rho_a Cd_windy vmax^2.  The direction of the stress is counterclockwise
!! about the center, rotated by the inflow angle toward the center, so at (100, 0) the stress is
!! rho_a Cd vmax^2 (sin(alpha), cos(alpha)) with alpha = -10 degrees, and at (0, 100) it is
!! rho_a Cd vmax^2 (-cos(alpha), -sin(alpha)); the stresses at opposite points are of opposite sign, and the stress at
!! the center, where the wind is zero, is zero.  The nearest of the other stress points are 70 km from the center,
!! far enough that the wind is not NaN (#386).
subroutine test_hurricane_peak(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: grid_copy ! The grid before this test changes it
  type(hurricane_params) :: p ! The parameters of the hurricane
  type(surface) :: sfc ! The surface state
  type(mech_forcing) :: forces ! The wind stress
  type(idealized_hurricane_CS), pointer :: CS => NULL() ! The hurricane
  real :: tau_max ! The maximum stress [Pa]
  real :: alpha   ! The inflow angle [radians]
  real :: to_pa   ! A conversion factor [Pa T2 R-1 L-1 Z-1]
  integer :: i, j, ic, jc

  call test_fixture_init(fx, "user_forcing_hurr_peak", [character(len=60) :: 'IDL_HURR_TRAN_SPEED = 0.0', &
                         'IDL_HURR_RAD_MAX_WIND = 100000.0', 'IDL_HURR_AXI_INFLOW_0 = -10.0', &
                         'IDL_HURR_AXI_INFLOW_RNORM = 0.0', 'IDL_HURR_AXI_INFLOW_MAX_SPEED = 0.0', &
                         'IDL_HURR_ASYM_INFLOW_0 = 0.0', 'IDL_HURR_ASYM_INFLOW_RNORM = 0.0', &
                         'IDL_HURR_ASYM_INFLOW_TR_SPEED = 0.0'])
  call save_shared_grid(fx, grid_copy)
  call set_test_fplane(fx, 0.0)
  p%spd = 0.0 ; p%rmax = 100.0e3 ; p%a0_0 = -10.0 ; p%a0_r = 0.0 ; p%a0_s = 0.0
  p%a1_0 = 0.0 ; p%a1_r = 0.0 ; p%a1_s = 0.0
  call set_currents(fx%G, sfc, 0.0, 0.0)
  call run_hurricane(fx, sfc, forces, CS, 0)
  call check_hurricane(error, fx, sfc, forces, p, 0, "hurricane without translation")
  to_pa = fx%US%RLZ_T2_to_Pa
  tau_max = 1.2 * 1.8e-3 * 65.0**2
  alpha = -10.0 * pi / 180.0
  ic = fx%G%isc + 1 ; jc = fx%G%jsc + 1
  call check_real(error, forces%taux(ic,jc)*to_pa, 0.0, thr=1.0e-12, &
      more="hurricane: the stress in the eye is zero [Pa]")
  call check_real(error, forces%taux(ic+1,jc)*to_pa, tau_max*sin(alpha), thr=1.0e-9*tau_max, &
                  more="hurricane: zonal stress east of the center is rho_a Cd vmax^2 sin(alpha) [Pa]")
  call check_real(error, forces%taux(ic-1,jc)*to_pa, -tau_max*sin(alpha), thr=1.0e-9*tau_max, &
                  more="hurricane: zonal stress west of the center is opposite [Pa]")
  call check_real(error, forces%taux(ic,jc+1)*to_pa, -tau_max*cos(alpha), thr=1.0e-9*tau_max, &
                  more="hurricane: zonal stress north of the center is -rho_a Cd vmax^2 cos(alpha) [Pa]")
  call check_real(error, forces%taux(ic,jc-1)*to_pa, tau_max*cos(alpha), thr=1.0e-9*tau_max, &
                  more="hurricane: zonal stress south of the center is opposite [Pa]")
  ! The stress at points that are opposite each other across the center are of opposite sign.
  do j=fx%G%jsc,fx%G%jec ; do I=fx%G%isc-1,fx%G%iec
    call check_real(error, forces%taux(I,j)*to_pa, -forces%taux(2*ic-I,2*jc-j)*to_pa, thr=1.0e-12*tau_max, &
                    more="hurricane: zonal stress is antisymmetric about the center [Pa]")
  enddo ; enddo
  ! The stress at every point is no greater than at the radius of maximum winds.
  call check(error, all(abs(forces%taux(fx%G%isc-1:fx%G%iec,fx%G%jsc:fx%G%jec))*to_pa <= tau_max*(1.0 + 1.0e-9)), &
             more="hurricane: no stress is greater than at the radius of maximum winds")
  call restore_shared_grid(fx, grid_copy)
  call test_fixture_end(fx)
end subroutine test_hurricane_peak

!> With the radius of maximum winds and ambient radius small enough that the grid points are all outside of the
!! hurricane, the wind is zero, so the stress is that of the ocean current if the stress is relative to it, the
!! drag law -rho_a Cd |u| u with Cd of 1.2e-3 for relative speeds below 11 m s-1, 1.8e-3 for those above 20 m s-1, and
!! for those in between (0.49 + 0.065 |u|) 1e-3, and without the relative stress the wind stress is zero.  The simple
!! drag coefficient is continuous at 11 and 20 m s-1 if IDL_HURR_CD_CONTINUOUS is true, when it is the
!! Cd_calm + (Cd_windy - Cd_calm) (|u| - 11) / 9, and before 20190101 it is a function of the wind speed, which is
!! zero here, instead of the relative speed (test_hurricane_dates has a wind).
subroutine test_hurricane_drag(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(surface) :: sfc ! The surface state
  type(mech_forcing) :: forces ! The wind stress
  type(idealized_hurricane_CS), pointer :: CS => NULL() ! The hurricane
  real :: speeds(3), cd(3), cd_cont(3), cd_old(3) ! Current speeds [m s-1] and drag coefficients [nondim]
  real :: want  ! The expected stress [Pa]
  real :: to_pa ! A conversion factor [Pa T2 R-1 L-1 Z-1]
  integer :: n, m, i, j
  character(len=60) :: lines(7) ! The parameters of a case

  speeds = [5.0, 15.0, 25.0]
  cd = [1.2e-3, (0.49 + 0.065*15.0)*1.0e-3, 1.8e-3]
  cd_cont = [1.2e-3, 1.2e-3 + 0.6e-3*(15.0 - 11.0)/9.0, 1.8e-3]
  cd_old = [1.2e-3, 0.49e-3, 1.8e-3]
  do m=1,4
    do n=1,3
      lines = [character(len=60) :: 'IDL_HURR_TRAN_SPEED = 0.0', 'IDL_HURR_RAD_MAX_WIND = 10000.0', &
               'IDL_HURR_RAD_EDGE = 3.0', 'IDL_HURR_RAD_AMBIENT = 5.0', 'IDL_HURR_TAU_CURR_REL = True', &
               'IDL_HURR_CD_CONTINUOUS = False', 'IDL_HURR_ANSWER_DATE = 20240501']
      if (m == 2) lines(5) = 'IDL_HURR_TAU_CURR_REL = False'
      if (m == 3) lines(6) = 'IDL_HURR_CD_CONTINUOUS = True'
      if (m == 4) lines(7) = 'IDL_HURR_ANSWER_DATE = 20180101'
      call test_fixture_init(fx, "user_forcing_hurr_drag", lines)
      call set_currents(fx%G, sfc, speeds(n)*fx%US%m_s_to_L_T, 0.0)
      call run_hurricane(fx, sfc, forces, CS, 0)
      to_pa = fx%US%RLZ_T2_to_Pa
      do j=fx%G%jsc,fx%G%jec ; do I=fx%G%isc-1,fx%G%iec
        select case (m)
          case (1)
            want = -1.2*cd(n)*speeds(n)**2
            call check_real(error, forces%taux(I,j)*to_pa, want, thr=1.0e-12*abs(want), &
                            more="hurricane drag: stress is -rho_a Cd |u| u [Pa]")
          case (2)
            call check_real(error, forces%taux(I,j)*to_pa, 0.0, thr=1.0e-12, &
                            more="hurricane drag: no stress without wind or relative stress [Pa]")
          case (3)
            ! The continuous drag coefficient is only checked here for speeds that are not in the intermediate
            ! range, where it is 1000 times too small (#57, "IDL_HURR_CD_CONTINUOUS drag coefficient is 1000 times
            ! too small for 11-20 m/s"); test_bug_continuous_cd checks it there.
            want = -1.2*cd_cont(n)*speeds(n)**2
            if (n /= 2) call check_real(error, forces%taux(I,j)*to_pa, want, thr=1.0e-12*abs(want), &
                                        more="hurricane drag: the continuous drag coefficient [Pa]")
          case default
            want = -1.2*cd_old(n)*speeds(n)**2
            call check_real(error, forces%taux(I,j)*to_pa, want, thr=1.0e-12*abs(want), &
                            more="hurricane drag: the drag coefficient before 2019 uses the wind speed [Pa]")
        end select
      enddo ; enddo
      do J=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
        call check_real(error, forces%tauy(i,J)*to_pa, 0.0, thr=1.0e-12, &
                        more="hurricane drag: no meridional stress with a zonal current [Pa]")
      enddo ; enddo
      call test_fixture_end(fx)
    enddo
  enddo
end subroutine test_hurricane_drag

!> The three vintages of the expressions for the wind profile, before 2019, before May 2024, and after, are
!! mathematically equivalent, and give the same stress to rounding, with a Coriolis parameter that is not zero, and a
!! storm whose translation is toward the northeast, which makes the wind speed different from the relative wind
!! speed, so that the drag coefficient at intermediate relative speeds is a different function of the wind before
!! 2019.  Each vintage is also run in the benchmark case, with the Coriolis parameter IDL_HURR_SCM_CORIOLIS, and the
!! radius in km in the Coriolis term of the profile, including beyond the edge of the hurricane, at 100 km.  Every
!! case is compared with the reference calculation, at points where the relative wind is in all three ranges of the
!! drag coefficient.
subroutine test_hurricane_dates(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: grid_copy ! The grid before this test changes it
  type(hurricane_params) :: p ! The parameters of the hurricane
  type(surface) :: sfc ! The surface state
  type(mech_forcing) :: forces ! The wind stress
  type(idealized_hurricane_CS), pointer :: CS => NULL() ! The hurricane
  character(len=60) :: lines(10) ! The parameters of a case
  integer :: n, m

  p%dir = 0.25*pi ; p%spd = 8.0 ; p%redge = 2.0 ; p%ramb = 4.0
  p%x0 = 20.0e3 ; p%y0 = -30.0e3 ; p%f_bench = 7.0e-5
  do m=1,2 ; do n=1,3
    lines = [character(len=60) :: 'IDL_HURR_ANSWER_DATE = 20240501', &
             'IDL_HURR_RAD_EDGE = 2.0', 'IDL_HURR_RAD_AMBIENT = 4.0', &
             'IDL_HURR_TRAN_SPEED = 8.0', 'IDL_HURR_TRAN_DIR = 45.0', 'IDL_HURR_X0 = 20000.0', &
             'IDL_HURR_Y0 = -30000.0', 'IDL_HURR_SCM_BR_BENCH = False', 'IDL_HURR_SCM_CORIOLIS = 7.0e-5', &
             'IDL_HURR_SCM = False']
    if (n == 1) lines(1) = 'IDL_HURR_ANSWER_DATE = 20181231'
    if (n == 2) lines(1) = 'IDL_HURR_ANSWER_DATE = 20230101'
    if (m == 2) lines(8) = 'IDL_HURR_SCM_BR_BENCH = True'
    p%old_cd = (n == 1) ; p%bench = (m == 2)
    call test_fixture_init(fx, "user_forcing_hurr_dates", lines)
    call save_shared_grid(fx, grid_copy)
    call set_test_fplane(fx, 0.8e-4 * fx%US%T_to_s)
    call set_currents(fx%G, sfc, 0.0, 0.0)
    call run_hurricane(fx, sfc, forces, CS, 1800)
    call check_hurricane(error, fx, sfc, forces, p, 1800, &
                         "hurricane vintage "//char(48+n)//merge(" benchmark", "          ", m == 2))
    call restore_shared_grid(fx, grid_copy)
    call test_fixture_end(fx)
  enddo ; enddo
end subroutine test_hurricane_dates

!> In single-column mode the stress is the same everywhere, that at the position (-x_center, y_station - y_center) of
!! the storm, and in the benchmark case with a Coriolis parameter that is IDL_HURR_SCM_CORIOLIS, rather than that of
!! the grid, whose product with the radius uses the radius in kilometers.
subroutine test_hurricane_scm(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: grid_copy ! The grid before this test changes it
  type(hurricane_params) :: p ! The parameters of the hurricane
  type(surface) :: sfc ! The surface state
  type(mech_forcing) :: forces ! The wind stress
  type(idealized_hurricane_CS), pointer :: CS => NULL() ! The hurricane
  real :: tx, ty ! The expected stress [Pa]
  real :: xc, yc ! The storm center [m]
  real :: to_pa  ! A conversion factor [Pa T2 R-1 L-1 Z-1]
  integer :: n, i, j

  do n=1,2
    if (n == 1) then
      call test_fixture_init(fx, "user_forcing_hurr_scm", [character(len=60) :: 'IDL_HURR_SCM = True', &
                             'IDL_HURR_SCM_BR_BENCH = True', 'IDL_HURR_SCM_LOCY = 80000.0', &
                             'IDL_HURR_SCM_CORIOLIS = 5.5659e-5', 'IDL_HURR_TRAN_SPEED = 0.0'])
      p%bench = .true. ; p%spd = 0.0
    else
      call test_fixture_init(fx, "user_forcing_hurr_scm2", [character(len=60) :: 'IDL_HURR_SCM = True', &
                             'IDL_HURR_SCM_LOCY = 30000.0', 'IDL_HURR_TRAN_SPEED = 5.0', 'IDL_HURR_TRAN_DIR = 90.0', &
                             'IDL_HURR_X0 = -60000.0'])
      p%bench = .false. ; p%spd = 5.0 ; p%dir = 0.5*pi ; p%x0 = -60.0e3
    endif
    call save_shared_grid(fx, grid_copy)
    call set_test_fplane(fx, 1.0e-4 * fx%US%T_to_s)
    call set_currents(fx%G, sfc, 0.0, 0.0)
    call run_hurricane(fx, sfc, forces, CS, 1000)
    xc = p%x0 + 1000.0*p%spd*cos(p%dir) ; yc = p%y0 + 1000.0*p%spd*sin(p%dir)
    ! The Coriolis parameter of the grid is used unless it is the benchmark.
    if (n == 1) then
      call hurricane_ref(p, -xc, 80.0e3 - yc, 5.5659e-5, 0.0, 0.0, tx, ty)
    else
      call hurricane_ref(p, -xc, 30.0e3 - yc, 1.0e-4, 0.0, 0.0, tx, ty)
    endif
    to_pa = fx%US%RLZ_T2_to_Pa
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real(error, forces%taux(i,j)*to_pa, tx, thr=1.0e-9*max(1.0, abs(tx)), &
                      more="hurricane SCM: the zonal stress is the same everywhere [Pa]")
      call check_real(error, forces%tauy(i,j)*to_pa, ty*fx%G%mask2dCv(i,j), thr=1.0e-9*max(1.0, abs(ty)), &
                      more="hurricane SCM: the meridional stress is the same everywhere, except at walls [Pa]")
    enddo ; enddo
    call restore_shared_grid(fx, grid_copy)
    call test_fixture_end(fx)
  enddo
end subroutine test_hurricane_scm

!> The SCM CVMix wind stress is the constant stress, whose magnitude gives the friction velocity, sqrt(|tau| / rho0),
!! and the stress magnitude.  Each buoyancy flux is then tested with only its switch on, so that the other fluxes keep
!! the values they had: the heat flux is the constant in m K s-1 times rho_restore Cp, the evaporation is the
!! constant in m s-1 times rho_restore, and the shortwave radiation is the maximum times rho_restore Cp times the
!! larger of 0 and cos(2 pi (t / 1 day - 1/2)), which is at its maximum at noon, zero before 6:00 and after 18:00,
!! 1/sqrt(2) at 9:00 and 15:00, and which averages to 1 / pi of the maximum over a day.  RESTORE_FLUX_RHO is 1000 kg
!! m-3, not RHO_0, which is 1035 kg m-3.
subroutine test_scm_forcing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(SCM_CVMix_tests_CS), pointer :: CS => NULL() ! The SCM forcing
  type(surface) :: sfc ! The surface state
  type(mech_forcing) :: forces ! The wind stress
  type(forcing) :: fluxes ! The surface fluxes
  real :: cp_mks  ! The heat capacity [J kg-1 degC-1]
  real :: rho0    ! The reference density, the default of RHO_0 [kg m-3]
  real :: rho_r   ! The density that converts piston velocities to fluxes, RESTORE_FLUX_RHO [kg m-3]
  real :: sw_max  ! The maximum shortwave [W m-2]
  real :: mean    ! The mean shortwave over a day of samples [nondim]
  real :: sentinel ! The value that the fluxes have before the call, in arbitrary units [various]
  real :: hours(5), frac(5) ! Times [hours] and the expected fractions of the maximum shortwave [nondim]
  character(len=60) :: lines(3) ! The parameters of a case
  integer :: i, j, n, m

  cp_mks = 3992.0 ; rho0 = 1035.0 ; rho_r = 1000.0 ; sentinel = 7.0
  ! SCM_CVMix_tests_wind_forcing ignores SCM_USE_WIND_STRESS and sets the stress from values that are never set when
  ! it is false (#391), so the wind stress is only tested with the switch on.
  call test_fixture_init(fx, "user_forcing_scm", [character(len=60) :: 'SCM_USE_WIND_STRESS = True', &
                         'SCM_TAU_X = 0.06', 'SCM_TAU_Y = -0.08', 'RESTORE_FLUX_RHO = 1000.0'])
  call SCM_CVMix_tests_surface_forcing_init(fx%Time, fx%G, fx%PF, CS)
  call allocate_mech(fx%G, forces)
  call SCM_CVMix_tests_wind_forcing(sfc, forces, fx%Time, fx%G, fx%US, CS)
  do j=fx%G%jsc,fx%G%jec ; do I=fx%G%isc-1,fx%G%iec
    call check_real(error, forces%taux(I,j)*fx%US%RLZ_T2_to_Pa, 0.06, thr=1.0e-12, &
                    more="SCM CVMix: zonal stress is SCM_TAU_X [Pa]")
  enddo ; enddo
  do J=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, forces%tauy(i,J)*fx%US%RLZ_T2_to_Pa, -0.08, thr=1.0e-12, &
                    more="SCM CVMix: meridional stress is SCM_TAU_Y [Pa]")
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, forces%tau_mag(i,j)*fx%US%R_to_kg_m3*fx%US%Z_to_m**2*fx%US%s_to_T**2, 0.1, thr=1.0e-12, &
                    more="SCM CVMix: the stress magnitude is 0.1 Pa for a 3-4-5 stress [Pa]")
    call check_real(error, (forces%ustar(i,j)*fx%US%Z_to_m*fx%US%s_to_T)**2, 0.1/rho0, thr=1.0e-12*(0.1/rho0), &
                    more="SCM CVMix: ustar^2 is the stress magnitude over RHO_0, not RESTORE_FLUX_RHO [m2 s-2]")
  enddo ; enddo
  call test_fixture_end(fx)

  sw_max = 1.0e-4 * rho_r * cp_mks
  do m=1,3
    select case (m)
      case (1) ; lines(1:2) = [character(len=60) :: 'SCM_USE_HEAT_FLUX = True', 'SCM_HEAT_FLUX = 2.0e-5']
      case (2) ; lines(1:2) = [character(len=60) :: 'SCM_USE_EVAPORATION = True', 'SCM_EVAPORATION = 3.0e-8']
      case default ; lines(1:2) = [character(len=60) :: 'SCM_USE_DIURNAL_SW = True', 'SCM_DIURNAL_SW_MAX = 1.0e-4']
    end select
    lines(3) = 'RESTORE_FLUX_RHO = 1000.0'
    call test_fixture_init(fx, "user_forcing_scm_buoy", lines)
    CS => NULL()
    call SCM_CVMix_tests_surface_forcing_init(fx%Time, fx%G, fx%PF, CS)
    if (m == 1) then
      allocate(fluxes%sens(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
      allocate(fluxes%evap(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
      allocate(fluxes%sw(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
      fluxes%C_p = cp_mks * fx%US%J_kg_to_Q * fx%US%C_to_degC
    endif
    fluxes%sens(:,:) = sentinel ; fluxes%evap(:,:) = sentinel ; fluxes%sw(:,:) = sentinel
    call SCM_CVMix_tests_buoyancy_forcing(sfc, fluxes, set_time(9*3600), fx%G, fx%US, CS)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      if (m == 1) then
        call check_real(error, fluxes%sens(i,j)*fx%US%QRZ_T_to_W_m2, 2.0e-5*rho_r*cp_mks, &
                        thr=1.0e-12*(2.0e-5*rho_r*cp_mks), &
                        more="SCM CVMix: the heat flux is the constant times RESTORE_FLUX_RHO Cp [W m-2]")
      else
        call check_real(error, fluxes%sens(i,j), sentinel, thr=0.0, &
                        more="SCM CVMix: the heat flux is not set without SCM_USE_HEAT_FLUX")
      endif
      if (m == 2) then
        ! Only the magnitude of the evaporation is checked, as the intended sign of SCM_EVAPORATION is not
        ! documented (#389): a positive value now gives a flux of water into the ocean.
        call check_real(error, abs(fluxes%evap(i,j)*fx%US%RZ_T_to_kg_m2s), 3.0e-8*rho_r, thr=1.0e-12*(3.0e-8*rho_r), &
                        more="SCM CVMix: the evaporation is the constant times RESTORE_FLUX_RHO [kg m-2 s-1]")
      else
        call check_real(error, fluxes%evap(i,j), sentinel, thr=0.0, &
                        more="SCM CVMix: the evaporation is not set without SCM_USE_EVAPORATION")
      endif
      if (m /= 3) call check_real(error, fluxes%sw(i,j), sentinel, thr=0.0, &
                                  more="SCM CVMix: the shortwave is not set without SCM_USE_DIURNAL_SW")
    enddo ; enddo
    if (m == 3) then
      hours = [0.0, 6.0, 9.0, 12.0, 15.0]
      frac = [0.0, 0.0, sqrt(0.5), 1.0, sqrt(0.5)]
      do n=1,5
        call SCM_CVMix_tests_buoyancy_forcing(sfc, fluxes, set_time(nint(3600.0*hours(n))), fx%G, fx%US, CS)
        do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
          call check_real(error, fluxes%sw(i,j)*fx%US%QRZ_T_to_W_m2, sw_max*frac(n), thr=1.0e-9*sw_max, &
                          more="SCM CVMix: the shortwave radiation has its diurnal cycle [W m-2]")
        enddo ; enddo
      enddo
      mean = 0.0
      do n=0,287
        call SCM_CVMix_tests_buoyancy_forcing(sfc, fluxes, set_time(300*n), fx%G, fx%US, CS)
        mean = mean + fluxes%sw(fx%G%iec,fx%G%jec)*fx%US%QRZ_T_to_W_m2 / (288.0*sw_max)
      enddo
      call check_real(error, mean, 1.0/pi, thr=1.0e-4, &
                      more="SCM CVMix: the daily mean shortwave is the maximum over pi")
    endif
    call test_fixture_end(fx)
  enddo
end subroutine test_scm_forcing

!> Allocate the stress, friction velocity and stress magnitude of a mechanical forcing on the data domain
subroutine allocate_mech(G, forces)
  type(ocean_grid_type), intent(in)    :: G      !< The grid
  type(mech_forcing),    intent(inout) :: forces !< The mechanical forcing

  allocate(forces%taux(G%IsdB:G%IedB, G%jsd:G%jed), source=0.0)
  allocate(forces%tauy(G%isd:G%ied, G%JsdB:G%JedB), source=0.0)
  allocate(forces%ustar(G%isd:G%ied, G%jsd:G%jed), source=0.0)
  allocate(forces%tau_mag(G%isd:G%ied, G%jsd:G%jed), source=0.0)
end subroutine allocate_mech

!> Without thermodynamics and without restoring, the BFB buoyancy flux is zero.  With restoring, the buoyancy flux
!! is -g (FLUXCONST / 1 day) (rho_target - rho_surface) / RESTORE_FLUX_RHO, where the target density is that of a
!! linear equation of state RHO_T0_S0 + DRHO_DS S_REF + DRHO_DT T, with all of these not at their defaults, for a
!! temperature that is that of the south, 22 degC, south of LFR_SLAT = -30 km, that of the north, 8 degC, north of
!! LFR_NLAT = 70 km, and a linear function of latitude between, which is 17.8 degC at the center, so the target density
!! is 1021, 1022.05 and 1024.5 kg m-3 in the three rows.  The surface density varies, and the center cell of the east
!! half of the domain is land, where the flux is zero.  With thermodynamics and no restoring all of the fluxes are
!! zero, and the arrays are allocated.
subroutine test_bfb_forcing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: grid_copy ! The grid before this test changes it
  type(BFB_surface_forcing_CS), pointer :: CS => NULL() ! The BFB forcing
  type(BFB_surface_forcing_CS), pointer :: CS_kept => NULL() ! The BFB forcing before it is initialized again
  type(surface) :: sfc ! The surface state
  type(forcing) :: fluxes, fluxes2, fluxes3 ! The surface fluxes with restoring, without it, and with thermodynamics
  real :: rho_t(3) ! The target densities [kg m-3]
  real :: rho_s    ! The surface density [kg m-3]
  real :: want     ! An expected flux [m2 s-3]
  real :: scale    ! The size of the expected fluxes [m2 s-3]
  integer :: i, j, n, is, ie, js, je

  rho_t = [1001.0 + 0.75*34.0 - 0.25*22.0, 1001.0 + 0.75*34.0 - 0.25*17.8, 1001.0 + 0.75*34.0 - 0.25*8.0]
  call test_fixture_init(fx, "user_forcing_bfb", [character(len=60) :: 'ENABLE_THERMODYNAMICS = False', &
                         'RESTOREBUOY = True', 'FLUXCONST = 0.5', 'LFR_SLAT = -30.0', 'LFR_NLAT = 70.0', &
                         'SST_S = 22.0', 'SST_N = 8.0', 'DRHO_DT = -0.25', 'DRHO_DS = 0.75', 'RHO_T0_S0 = 1001.0', &
                         'S_REF = 34.0', 'RESTORE_FLUX_RHO = 1010.0', 'G_EARTH = 9.75'])
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  call save_shared_grid(fx, grid_copy)
  call set_land_cell(fx%G, is+2, js+1)
  allocate(sfc%sfc_density(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
  do j=js,je ; do i=is,ie
    sfc%sfc_density(i,j) = (1022.0 + 0.4*real(i-is) - 0.3*real(j-js)**2) * fx%US%kg_m3_to_R
  enddo ; enddo
  call BFB_surface_forcing_init(fx%Time, fx%G, fx%US, fx%PF, fx%diag, CS)
  call BFB_buoyancy_forcing(sfc, fluxes, fx%Time, 100.0*fx%US%s_to_T, fx%G, fx%US, CS)
  scale = (9.75 * (0.5/86400.0) / 1010.0)
  do j=js,je ; do i=is,ie
    n = j - js + 1
    rho_s = 1022.0 + 0.4*real(i-is) - 0.3*real(j-js)**2
    want = -fx%G%mask2dT(i,j) * scale * (rho_t(n) - rho_s)
    call check_real(error, fluxes%buoy(i,j)*fx%US%L_to_m**2*fx%US%s_to_T**3, want, thr=1.0e-10*scale, &
                    more="BFB: the restoring buoyancy flux is -g Fc (rho_target - rho) / RESTORE_FLUX_RHO [m2 s-3]")
  enddo ; enddo
  call check(error, fluxes%buoy(is+2,js+1) == 0.0, more="BFB: there is no buoyancy flux in a land cell")
  call restore_shared_grid(fx, grid_copy)
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_forcing_bfb_none", [character(len=60) :: 'ENABLE_THERMODYNAMICS = False'])
  CS => NULL()
  call BFB_surface_forcing_init(fx%Time, fx%G, fx%US, fx%PF, fx%diag, CS)
  call BFB_buoyancy_forcing(sfc, fluxes2, fx%Time, 100.0*fx%US%s_to_T, fx%G, fx%US, CS)
  call check(error, all(fluxes2%buoy(is:ie,js:je) == 0.0), more="BFB: there is no buoyancy flux without restoring")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_forcing_bfb_t")
  CS => NULL()
  call BFB_surface_forcing_init(fx%Time, fx%G, fx%US, fx%PF, fx%diag, CS)
  call BFB_buoyancy_forcing(sfc, fluxes3, fx%Time, 100.0*fx%US%s_to_T, fx%G, fx%US, CS)
  call check(error, associated(fluxes3%sw) .and. associated(fluxes3%evap) .and. associated(fluxes3%sens) .and. &
             associated(fluxes3%lw) .and. associated(fluxes3%latent) .and. associated(fluxes3%lprec) .and. &
             associated(fluxes3%fprec) .and. associated(fluxes3%vprec) .and. associated(fluxes3%lrunoff) .and. &
             associated(fluxes3%frunoff), more="BFB: the heat and fresh water fluxes are allocated with thermodynamics")
  if (associated(fluxes3%sw) .and. associated(fluxes3%evap) .and. associated(fluxes3%sens) .and. &
      associated(fluxes3%lw) .and. associated(fluxes3%latent) .and. associated(fluxes3%lprec) .and. &
      associated(fluxes3%fprec) .and. associated(fluxes3%vprec) .and. associated(fluxes3%lrunoff) .and. &
      associated(fluxes3%frunoff)) then
    call check(error, all(fluxes3%sw(is:ie,js:je) == 0.0) .and. all(fluxes3%sens(is:ie,js:je) == 0.0) .and. &
               all(fluxes3%lw(is:ie,js:je) == 0.0) .and. all(fluxes3%latent(is:ie,js:je) == 0.0), &
               more="BFB: the heat fluxes are zero")
    call check(error, all(fluxes3%evap(is:ie,js:je) == 0.0) .and. all(fluxes3%lprec(is:ie,js:je) == 0.0) .and. &
               all(fluxes3%fprec(is:ie,js:je) == 0.0) .and. all(fluxes3%vprec(is:ie,js:je) == 0.0) .and. &
               all(fluxes3%lrunoff(is:ie,js:je) == 0.0) .and. all(fluxes3%frunoff(is:ie,js:je) == 0.0), &
               more="BFB: the fresh water fluxes are zero")
  endif
  ! Initializing again with the control structure in place only warns and leaves the structure as it is
  CS_kept => CS
  call BFB_surface_forcing_init(fx%Time, fx%G, fx%US, fx%PF, fx%diag, CS)
  call check(error, associated(CS, CS_kept), more="BFB: a second initialization keeps the control structure")
  call test_fixture_end(fx)
end subroutine test_bfb_forcing

!> The dumbbell restores the salinity of the reservoirs at the west and east ends, those whose positions are within
!! a quarter of the domain of its edges, toward INITIAL_SSS less and plus INITIAL_S_RANGE: here 35 -+ 1.5 ppt, with
!! columns at 0.125, 0.375, 0.625 and 0.875 of the domain.  The fresh water flux is
!! -(RESTORE_FLUX_RHO FLUXCONST / 1 day) (S_target - S) / ((S_target + S) / 2) in the reservoirs, for a surface
!! salinity that varies, and zero in the others, and the other fluxes are all zero.  Rotating the domain puts the
!! reservoirs on the southern and northern edges.  The southwestern cell, which is in a reservoir either way, is
!! land, where the flux and the sea level pressure are zero.
!!
!! The sea level pressure on the reservoirs, the same on both, is checked without assuming the form of its time
!! dependence, as its period is in units of 360 periods (#60): it is zero at the start and outside the reservoirs,
!! its full and ordinary values are the same, and it is the amplitude times a function of the time over the period,
!! so that with periods of 0.5 and 1.25 days and amplitudes of 5000 and 3000 Pa, the pressures at 20.6 and 51.5 days
!! divided by the amplitudes are the same.  As neither time is a whole number of days, this also checks that the
!! seconds count.  test_bug_dumbbell_period checks the time dependence.
subroutine test_dumbbell_forcing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: grid_copy ! The grid before this test changes it
  type(dumbbell_surface_forcing_CS), pointer :: CS => NULL() ! The dumbbell forcing
  type(surface) :: sfc ! The surface state
  type(forcing) :: fluxes, fluxes_b ! The surface fluxes, with thermodynamics and without
  real :: piston  ! The piston flux [kg m-2 s-1]
  real :: want    ! An expected fresh water flux [kg m-2 s-1]
  real :: s_t     ! The target salinity [ppt]
  real :: sss     ! The surface salinity [ppt]
  real :: amp(2)  ! The amplitudes of the sea level pressure [Pa]
  real :: p_rel(2) ! The sea level pressure of a reservoir divided by the amplitude [nondim]
  real :: p_here  ! The sea level pressure at a point [Pa]
  logical :: res  ! True for a cell in a reservoir
  integer :: i, j, n, k, is, ie, js, je
  character(len=60) :: lines(8) ! The parameters of a case

  amp = [5000.0, 3000.0]
  do n=1,2
    p_rel(:) = 0.0
    do k=1,2
      lines = [character(len=60) :: 'RESTOREBUOY = True', 'FLUXCONST = 0.5', 'INITIAL_SSS = 35.0', &
               'INITIAL_S_RANGE = 1.5', 'RESTORE_FLUX_RHO = 1020.0', 'DUMBBELL_SLP_AMP = 5000.0', &
               'DUMBBELL_SLP_PERIOD = 0.5', 'DUMBBELL_ROTATION = False']
      if (k == 2) lines(6:7) = [character(len=60) :: 'DUMBBELL_SLP_AMP = 3000.0', 'DUMBBELL_SLP_PERIOD = 1.25']
      if (n == 2) lines(8) = 'DUMBBELL_ROTATION = True'
      call test_fixture_init(fx, "user_forcing_dumbbell", lines)
      is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
      call save_shared_grid(fx, grid_copy)
      call set_land_cell(fx%G, is, js)
      CS => NULL()
      allocate(sfc%SSS(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=0.0)
      do j=js,je ; do i=is,ie
        sfc%SSS(i,j) = (34.2 + 0.3*real(i-is) - 0.25*real(j-js)**2 + 0.1*real((i-is)*(j-js))) * fx%US%ppt_to_S
      enddo ; enddo
      call dumbbell_surface_forcing_init(fx%Time, fx%G, fx%US, fx%PF, fx%diag, CS)
      call dumbbell_buoyancy_forcing(sfc, fluxes, fx%Time, 100.0*fx%US%s_to_T, fx%G, fx%US, CS)
      piston = 1020.0 * (0.5/86400.0)
      do j=js,je ; do i=is,ie
        ! The western (or in the rotated case southern) column has a target salinity of 33.5 ppt and the eastern (or
        ! northern) column has 36.5 ppt, and the others are not restored.
        sss = 34.2 + 0.3*real(i-is) - 0.25*real(j-js)**2 + 0.1*real((i-is)*(j-js))
        s_t = 35.0
        if (((n == 1) .and. (i == is)) .or. ((n == 2) .and. (j == js))) s_t = 35.0 - 1.5
        if (((n == 1) .and. (i == ie)) .or. ((n == 2) .and. (j == je))) s_t = 35.0 + 1.5
        want = 0.0
        if (s_t /= 35.0) want = -fx%G%mask2dT(i,j) * piston * (s_t - sss) / (0.5*(s_t + sss))
        call check_real(error, fluxes%vprec(i,j)*fx%US%RZ_T_to_kg_m2s, want, thr=1.0e-12*piston, &
                        more="dumbbell: the salinity restoring flux is the piston flux times the relative anomaly")
        call check(error, (fluxes%evap(i,j) == 0.0) .and. (fluxes%lprec(i,j) == 0.0) .and. &
                   (fluxes%fprec(i,j) == 0.0) .and. (fluxes%lrunoff(i,j) == 0.0) .and. &
                   (fluxes%frunoff(i,j) == 0.0), more="dumbbell: the other fresh water fluxes are zero")
        call check(error, (fluxes%sw(i,j) == 0.0) .and. (fluxes%lw(i,j) == 0.0) .and. &
                   (fluxes%latent(i,j) == 0.0) .and. (fluxes%sens(i,j) == 0.0), &
                   more="dumbbell: the heat fluxes are zero")
      enddo ; enddo
      call check(error, fluxes%vprec(is,js) == 0.0, more="dumbbell: no restoring flux in a land cell")
      ! At the start the pressure is zero.
      call dumbbell_dynamic_forcing(sfc, fluxes, set_time(0), 100.0*fx%US%s_to_T, fx%G, fx%US, CS)
      call check(error, all(fluxes%p_surf(is:ie,js:je) == 0.0) .and. all(fluxes%p_surf_full(is:ie,js:je) == 0.0), &
                 more="dumbbell: the sea level pressure is zero at the start")
      ! At 20.6 days with a period of 0.5 days, and 51.5 days with a period of 1.25 days.
      if (k == 1) then
        call dumbbell_dynamic_forcing(sfc, fluxes, set_time(51840, 20), 100.0*fx%US%s_to_T, fx%G, fx%US, CS)
      else
        call dumbbell_dynamic_forcing(sfc, fluxes, set_time(43200, 51), 100.0*fx%US%s_to_T, fx%G, fx%US, CS)
      endif
      p_rel(k) = fluxes%p_surf(ie,je)*fx%US%RL2_T2_to_Pa / amp(k)
      do j=js,je ; do i=is,ie
        res = ((n == 1) .and. ((i == is) .or. (i == ie))) .or. ((n == 2) .and. ((j == js) .or. (j == je)))
        p_here = fluxes%p_surf(i,j)*fx%US%RL2_T2_to_Pa
        call check(error, fluxes%p_surf_full(i,j) == fluxes%p_surf(i,j), &
                   more="dumbbell: the full sea level pressure is the sea level pressure")
        if (res .and. (fx%G%mask2dT(i,j) > 0.0)) then
          call check_real(error, p_here, p_rel(k)*amp(k), thr=1.0e-12*amp(k), &
                          more="dumbbell: the sea level pressure is the same on all of the reservoirs [Pa]")
        else
          call check_real(error, p_here, 0.0, thr=0.0, &
                          more="dumbbell: no sea level pressure outside the reservoirs or on land [Pa]")
        endif
      enddo ; enddo
      deallocate(sfc%SSS)
      call restore_shared_grid(fx, grid_copy)
      call test_fixture_end(fx)
    enddo
    call check(error, (abs(p_rel(1)) > 0.1) .and. (abs(p_rel(1)) <= 1.0), &
               more="dumbbell: the sea level pressure is up to the amplitude, here at least 0.1 of it")
    call check_real(error, p_rel(2), p_rel(1), thr=1.0e-9, &
                    more="dumbbell: the pressure over the amplitude is a function of the time over the period")
  enddo

  ! dumbbell_dynamic_forcing is not called without RESTOREBUOY, as it then uses an unallocated mask (#59).
  call test_fixture_init(fx, "user_forcing_dumbbell_b", [character(len=60) :: 'ENABLE_THERMODYNAMICS = False'])
  CS => NULL()
  call dumbbell_surface_forcing_init(fx%Time, fx%G, fx%US, fx%PF, fx%diag, CS)
  call dumbbell_buoyancy_forcing(sfc, fluxes_b, fx%Time, 100.0*fx%US%s_to_T, fx%G, fx%US, CS)
  call check(error, all(fluxes_b%buoy(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) == 0.0), &
             more="dumbbell: the buoyancy flux is zero without thermodynamics")
  call test_fixture_end(fx)
end subroutine test_dumbbell_forcing

!> The user forcing revision routine, which is a template, does nothing, so the fluxes are unchanged.
subroutine test_user_revise(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(user_revise_forcing_CS), pointer :: CS => NULL() ! The control structure
  type(surface) :: sfc ! The surface state
  type(forcing) :: fluxes ! The surface fluxes

  call test_fixture_init(fx, "user_forcing_revise")
  allocate(fluxes%sens(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=7.0)
  call user_revise_forcing_init(fx%PF, CS)
  call user_alter_forcing(sfc, fluxes, fx%Time, fx%G, CS)
  call check(error, all(fluxes%sens == 7.0), more="user revise forcing: the fluxes are unchanged")
  call test_fixture_end(fx)
end subroutine test_user_revise

!> Close to the eye of the hurricane, where exp(-(R/r)^B) underflows to zero (below about 6 km with the default
!! parameters), the wind should be zero, as it is away from the center with any Coriolis parameter, and as it is in
!! the reference calculation.  With no Coriolis parameter, the 20230101 and 20240501 expressions give 0/0 there, so
!! the stress of a hurricane 5 km from the stress point at x = y = 0 is NaN (#386).  This test fails
!! until that is fixed.  The expressions before 2019 are not affected.
subroutine test_bug_eye_nan(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: grid_copy ! The grid before this test changes it
  type(hurricane_params) :: p ! The parameters of the hurricane
  type(surface) :: sfc ! The surface state
  type(mech_forcing) :: forces ! The wind stress
  type(idealized_hurricane_CS), pointer :: CS => NULL() ! The hurricane
  character(len=40) :: date_line ! The line that sets the answer date
  integer :: n

  p%spd = 0.0 ; p%x0 = 5000.0
  do n=1,3
    select case (n)
      case (1) ; date_line = 'IDL_HURR_ANSWER_DATE = 20181231'
      case (2) ; date_line = 'IDL_HURR_ANSWER_DATE = 20230101'
      case default ; date_line = 'IDL_HURR_ANSWER_DATE = 20240501'
    end select
    call test_fixture_init(fx, "user_forcing_bug_eye", [character(len=60) :: date_line, &
                           'IDL_HURR_TRAN_SPEED = 0.0', 'IDL_HURR_X0 = 5000.0'])
    call save_shared_grid(fx, grid_copy)
    call set_test_fplane(fx, 0.0)
    call set_currents(fx%G, sfc, 0.0, 0.0)
    call run_hurricane(fx, sfc, forces, CS, 0)
    call check_hurricane(error, fx, sfc, forces, p, 0, &
                         "#386: hurricane 5 km from a point without rotation, vintage "//char(48+n))
    call restore_shared_grid(fx, grid_copy)
    call test_fixture_end(fx)
  enddo
end subroutine test_bug_eye_nan

!> With IDL_HURR_CD_CONTINUOUS, the drag coefficient at a relative speed of 15 m s-1, between the calm and windy
!! speeds, should be the linear interpolation Cd_calm + (Cd_windy - Cd_calm) (15 - 11) / 9 = 1.4667e-3, so the
!! stress of a 15 m s-1 current under no wind is -rho_a Cd 15^2.  It is 1000 times too small (#57,
!! "IDL_HURR_CD_CONTINUOUS drag coefficient is 1000 times too small for 11-20 m/s"), so this test fails until that
!! is fixed.
subroutine test_bug_continuous_cd(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(surface) :: sfc ! The surface state
  type(mech_forcing) :: forces ! The wind stress
  type(idealized_hurricane_CS), pointer :: CS => NULL() ! The hurricane
  real :: want  ! The expected stress [Pa]
  real :: to_pa ! A conversion factor [Pa T2 R-1 L-1 Z-1]
  integer :: i, j

  call test_fixture_init(fx, "user_forcing_bug_cd", [character(len=60) :: 'IDL_HURR_TRAN_SPEED = 0.0', &
                         'IDL_HURR_RAD_MAX_WIND = 10000.0', 'IDL_HURR_RAD_EDGE = 3.0', 'IDL_HURR_RAD_AMBIENT = 5.0', &
                         'IDL_HURR_TAU_CURR_REL = True', 'IDL_HURR_CD_CONTINUOUS = True'])
  call set_currents(fx%G, sfc, 15.0*fx%US%m_s_to_L_T, 0.0)
  call run_hurricane(fx, sfc, forces, CS, 0)
  to_pa = fx%US%RLZ_T2_to_Pa
  want = -1.2 * (1.2e-3 + 0.6e-3*(15.0 - 11.0)/9.0) * 15.0**2
  do j=fx%G%jsc,fx%G%jec ; do I=fx%G%isc-1,fx%G%iec
    call check_real(error, forces%taux(I,j)*to_pa, want, thr=1.0e-12*abs(want), &
                    more="#57: the continuous drag coefficient at 15 m s-1 is interpolated linearly [Pa]")
  enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_bug_continuous_cd

!> The sea level pressure of the dumbbell on its reservoirs should vary with the period DUMBBELL_SLP_PERIOD, as
!! DUMBBELL_SLP_AMP sin(2 pi t / period), which at 0.3 days with a period of 0.8 days is sin(135 degrees) times the
!! amplitude.  The code takes t / period as an angle in degrees, so the period is 360 times too long (#60), and this
!! test fails until that is fixed.
subroutine test_bug_dumbbell_period(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(dumbbell_surface_forcing_CS), pointer :: CS => NULL() ! The dumbbell forcing
  type(surface) :: sfc ! The surface state
  type(forcing) :: fluxes ! The surface fluxes
  real :: want ! The expected pressure [Pa]
  integer :: j

  call test_fixture_init(fx, "user_forcing_bug_slp", [character(len=60) :: 'RESTOREBUOY = True', &
                         'FLUXCONST = 0.5', 'DUMBBELL_SLP_AMP = 5000.0', 'DUMBBELL_SLP_PERIOD = 0.8'])
  call dumbbell_surface_forcing_init(fx%Time, fx%G, fx%US, fx%PF, fx%diag, CS)
  call dumbbell_dynamic_forcing(sfc, fluxes, set_time(25920), 100.0*fx%US%s_to_T, fx%G, fx%US, CS)
  want = 5000.0 * sin(2.0*pi*0.375)
  do j=fx%G%jsc,fx%G%jec
    call check_real(error, fluxes%p_surf(fx%G%isc,j)*fx%US%RL2_T2_to_Pa, want, thr=1.0e-9*5000.0, &
                    more="#60: the western reservoir has the pressure amp sin(2 pi t / period) [Pa]")
    call check_real(error, fluxes%p_surf(fx%G%iec,j)*fx%US%RL2_T2_to_Pa, want, thr=1.0e-9*5000.0, &
                    more="#60: the eastern reservoir has the pressure amp sin(2 pi t / period) [Pa]")
  enddo
  call test_fixture_end(fx)
end subroutine test_bug_dumbbell_period

end module MOM_user_forcing_tests
