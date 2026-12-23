! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the passive tracer packages that are used through MOM_tracer_flow_control, other than the ideal age, dye
!! and oil packages: the example tracer, the DOME, ISOMIP, RGC, advection test, boundary impulse, pseudo-salt,
!! NeverWorld2 and dyed open boundary tracers, and the packages that are turned off when their libraries are not
!! available.
!!
!! The domain has 4 x 3 columns of 100 km and 5 layers that are each 200 m thick, with the tracer points at
!! longitudes 50, 150, 250 and 350 km and latitudes -100, 0 and 100 km.  The time step is one day.  Most of the
!! packages have initial conditions that are given by formulas, which are compared with values that are worked out
!! for the cells of this grid, with these layers and with uneven layers.  The column physics of every package is
!! compared with the routines of MOM_tracer_diabatic called directly, with the thicknesses, entrainment and water
!! fluxes of each column, plus the rule of the package and its order relative to the mixing.
!!
!! collect_known_bug_tests has the tests of the correct behavior where the source has known bugs; they fail on
!! purpose until the bugs are fixed.
module MOM_tracer_packages_tests

use MOM_CFC_cap, only : get_solubility, comp_CFC_schmidt
use MOM_error_handler, only : MOM_error, FATAL
use MOM_opacity, only : optics_type
use MOM_ALE_sponge, only : apply_ALE_sponge
use MOM_init_test_files, only : write_lonlatz_file
use MOM_interpolate, only : time_interp_external_init
use MOM_time_manager, only : set_calendar_type, GREGORIAN
use netcdf, only : nf90_create, nf90_def_dim, nf90_def_var, nf90_put_att, nf90_enddef, nf90_put_var, nf90_close
use netcdf, only : nf90_strerror, NF90_CLOBBER, NF90_DOUBLE, NF90_NOERR, NF90_UNLIMITED
use MOM_sponge, only : apply_sponge
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, remove_file
use MOM_tracer_pkg_utils, only : pkg_type, pkg_setup, pkg_end, pkg_step, pkg_surface, pkg_check, pkg_reinit, pkg_forcing
use MOM_tracer_pkg_utils, only : pkg_get, pkg_put, pkg_stocks, pkg_inventory
use MOM_tracer_diabatic, only : applyTracerBoundaryFluxesInOut, tracer_vertdiff
use MOM_tracer_flow_control, only : call_tracer_column_fns
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_known_bug_tests, write_ic_file, check_ic

real, parameter :: pi = 4.0*atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: evap_CFL = 0.2 !< The evap_CFL_limit that column_step passes with the surface fluxes [nondim]
real, parameter :: min_forcing_m = 1.0 !< The minimum_forcing_depth that column_step passes [m]
!> The atmospheric mole fractions of the CFCs in the file of write_cfc_file at its first time, 0001-01-01, in the
!! order CFC11 north, CFC11 south, CFC12 north and CFC12 south [pico mol/mol]
real, parameter :: cfc_atm_t0(4) = [2.0, 1.0, 4.0, 3.0]
!> The same at its second time, 36500 days later, 0100-12-08 [pico mol/mol]
real, parameter :: cfc_atm_t1(4) = [6.0, 3.0, 10.0, 5.0]
!> The fraction of the time between the two records of the file at 0051-01-01, which is the start of the run,
!! 0001-01-01, moved by CFC_BC_DATA_YEAR - CFC_BC_MODEL_YEAR = 2050 - 2000 = 50 years: 50 years with 12 leap years
!! are 18262 days [nondim]
real, parameter :: frac_2050 = 18262.0 / 36500.0
character(len=8), parameter :: cfc_names(2) = [character(len=8) :: "CFC_11", "CFC_12"] !< The names of the CFCs

contains

!> Collect the tests of the tracer packages
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("the example tracer has a stripe and its column physics conserves the tracer", &
                 test_tracer_example), &
    new_unittest("the DOME tracers have stripes in latitude and sheets in depth", test_DOME), &
    new_unittest("the advection test tracers have the shapes of the standard test functions", &
                 test_advection_test), &
    new_unittest("the column physics of each package is its rule and the mixing with the water fluxes, in order", &
                 test_column_fns), &
    new_unittest("the DOME, NeverWorld2 and pseudo-salt tracers start right in uneven layers", test_uneven_layers), &
    new_unittest("a restart keeps the tracers of every package", test_restarts), &
    new_unittest("the ISOMIP tracer is injected where the ice shelf melts", test_ISOMIP), &
    new_unittest("the RGC tracer is held at one in the surface layer of the shelf", test_RGC), &
    new_unittest("the RGC tracer registers with an ALE sponge in the eastern part of the domain", test_RGC_ALE), &
    new_unittest("the boundary impulse tracer is injected in the surface layer for the source time", &
                 test_boundary_impulse), &
    new_unittest("the pseudo-salt tracer starts as the salinity and follows its fluxes", test_pseudo_salt), &
    new_unittest("the NeverWorld2 tracers are restored to the sine of the longitude, the latitude and the depth", &
                 test_nw2), &
    new_unittest("the dyed open boundary tracers start at zero and are conserved", test_dyed_obc), &
    new_unittest("tracers are read from a file", test_IC_files), &
    new_unittest("the example, DOME and RGC tracers register with a sponge that restores them to their targets", &
                 test_sponge), &
    new_unittest("the CFC tracers are forced by the difference from the equilibrium with the atmosphere", &
                 test_CFC_cap) ]
end subroutine collect_tests

!> Collect the tests of the correct behavior of the advection test tracers, where the source has the known bugs
!! #362 (ADVECTION_TEST_TRACER_IC_FILE is ignored) and #363 (the units of the stocks lack
!! the " kg" of the mass).  These tests fail on purpose until the bugs are fixed.
subroutine collect_known_bug_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("the advection test tracers are read from ADVECTION_TEST_TRACER_IC_FILE (#362)", &
                 test_advection_ic_file_bug), &
    new_unittest("the stocks of the advection test tracers are in kg kg-1 kg (#363)", &
                 test_advection_stock_units_bug) ]
end subroutine collect_known_bug_tests

!> Check the assumptions about the grid that the expected values of the tests rest on
subroutine check_grid(error, p)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(pkg_type),   intent(in) :: p !< The setup
  integer :: i, j

  i = p%fx%G%isc + 1 ; j = p%fx%G%jsc + 1
  call check_real(error, p%fx%G%geoLonT(i,j), 150.0, more="longitude of the second column", thr=1.0e-9)
  call check_real(error, p%fx%G%geoLatT(i,j), 0.0, more="latitude of the second row", thr=1.0e-9)
  call check_real(error, p%fx%G%areaT(i,j)*p%fx%US%L_to_m**2, 1.0e10, more="area of a cell", rel=.true., thr=1.0e-9)
end subroutine check_grid

!> Make the entrainment fluxes of a setup those of a mixing that conserves the water: the water that is entrained into
!! layer k+1 from above is the water that is entrained into layer k from below.
subroutine set_mixing(p)
  type(pkg_type), intent(inout) :: p !< The setup, whose entrainment fluxes are set
  integer :: k

  p%ea(:,:,:) = 0.0 ; p%eb(:,:,:) = 0.0
  do k=1,p%fx%GV%ke-1
    p%eb(:,:,k) = 20.0*real(k) * p%fx%GV%m_to_H
    p%ea(:,:,k+1) = p%eb(:,:,k)
  enddo
end subroutine set_mixing

!> The example tracer starts at 1e-20 plus a stripe, 0.5 exp(-(R pi/180 (lat - lat0) / width)**2), where R is the
!! radius of the Earth, which does not depend on the depth or the longitude, and its column physics, which solves the
!! same equations as the standard vertical diffusion, keeps the column inventory.  Its one stock has the name and
!! units of its tracer.
!!
!! The initialization takes the latitude of the stripe from the column iec+1, as it uses the longitude index after
!! the end of an earlier loop (#66).  On this grid the latitude does not depend on the longitude, so the stripe that
!! is checked here, with a width of 1e7 m centered at -100, which is 0.5, 0.145 and 0.0035 in the three rows, is the
!! same with and without that bug, and this test does not detect it.
subroutine test_tracer_example(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), before(:,:,:), expected(:,:,:) ! The tracer and its values before mixing [kg kg-1]
  real :: values(5) ! The stocks [kg kg-1 kg]
  character(len=40) :: names(5), units(5) ! The names and units of the stocks
  real :: stripe ! The stripe in a row [kg kg-1]
  real, parameter :: R_earth = 6.378e6 ! The radius of the Earth, which is the default of RAD_EARTH [m]
  integer :: j, k, n

  call pkg_setup(p, "pkg_example", [character(len=60) :: 'USE_USER_TRACER_EXAMPLE = True', &
                 'TRACER_EXAMPLE_STRIPE_WIDTH = 1.0e7', 'TRACER_EXAMPLE_STRIPE_LAT = -100.0'])
  call check_grid(error, p)
  call check_real(error, p%fx%G%Rad_Earth_L*p%fx%US%L_to_m, R_earth, more="radius of the Earth", rel=.true., &
                  thr=1.0e-12)
  call check(error, p%tr_Reg%ntr, 1, more="one tracer is registered")
  tr = pkg_get(p, "tr1")
  allocate(expected, mold=tr)
  do j=p%fx%G%jsc,p%fx%G%jec
    stripe = 0.5 * exp(-((R_earth * pi / 180.0) * (p%fx%G%geoLatT(p%fx%G%isc,j) + 100.0) / 1.0e7)**2)
    expected(:,j,:) = 1.0e-20 + stripe
  enddo
  call pkg_check(error, p, tr, expected, more="the stripe in each row and layer", thr=1.0e-14)
  call check(error, expected(p%fx%G%isc,p%fx%G%jsc,1) - expected(p%fx%G%isc,p%fx%G%jsc+1,1) > 0.3, .true., &
             more="the stripe is centered in the first row")
  call check(error, expected(p%fx%G%isc,p%fx%G%jsc+1,1) - expected(p%fx%G%isc,p%fx%G%jsc+2,1) > 0.1, .true., &
             more="the stripe decreases northward")

  ! A profile with a different value in each layer.  Known bug #169: tracer_column_physics adds dye_up*eb with dye_up
  ! never set, so the checks after this step read undefined values and fail on some runs (seen on the x86 CI runners).
  allocate(before, mold=tr)
  do k=1,p%fx%GV%ke ; before(:,:,k) = real(k)**2 ; enddo
  call pkg_put(p, "tr1", before)
  call set_mixing(p)
  call pkg_step(p)
  tr = pkg_get(p, "tr1")
  call check_real(error, pkg_inventory(p, tr), pkg_inventory(p, before), more="mixing conserves the inventory", &
                  rel=.true., thr=1.0e-12)
  call check(error, maxval(abs(tr(p%fx%G%isc:p%fx%G%iec,p%fx%G%jsc:p%fx%G%jec,:) - &
                               before(p%fx%G%isc:p%fx%G%iec,p%fx%G%jsc:p%fx%G%jec,:))) > 0.1, .true., &
             more="mixing changes the profile")
  call check(error, tr(p%fx%G%isc,p%fx%G%jsc,1) > before(p%fx%G%isc,p%fx%G%jsc,1), .true., &
             more="the top layer takes up tracer from below")

  ! The step that is given the limits on the surface fluxes mixes the tracer in the same way, as this package does
  ! not apply any surface flux
  expected = tr
  call pkg_put(p, "tr1", before)
  call pkg_step(p, evap=.true.)
  call pkg_check(error, p, pkg_get(p, "tr1"), expected, more="a step with limits on the surface fluxes is the same", &
                 thr=1.0e-12)

  call pkg_put(p, "tr1", before)
  p%ea(:,:,:) = 0.0 ; p%eb(:,:,:) = 0.0
  call pkg_step(p)
  tr = pkg_get(p, "tr1")
  call pkg_check(error, p, tr, before, more="with no entrainment the tracer is unchanged", thr=1.0e-12)

  call pkg_surface(p)
  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 1, more="one stock")
  call check(error, trim(names(1)), "tr1", more="name of the stock")
  call check(error, trim(units(1)), "kg kg-1 kg", more="units of the stock")
  call check_real(error, values(1), pkg_inventory(p, tr), more="the stock is the mass-weighted integral", &
                  rel=.true., thr=1.0e-10)
  call pkg_end(p)
end subroutine test_tracer_example

!> The DOME tracers are 1e-20 plus the stripes and sheets of tracer.  Tracer m = 2 to 6 is one in the stripe of latitude
!! from the start of the first stripe, -150 km, plus (m - 2) to (m - 1) widths of 100 km: tracers 2, 3 and 4 are in the
!! first, second and third rows of cells, and tracers 5 and 6 are in no cell.  Tracer m = 7 to 11 is one in a sheet that
!! is 150 m thick, starting at (m - 6) times 300 m below the surface, which is spread over the layers that it overlaps
!! as a fraction of their thickness, so the sheets are 0.5 and 0.25 in the layers 2 and 3, 0 and 0.75 in layers 3 and
!! 4, and 0.5 in layer 5, the last one being cut by the bottom, which is at 1000 m, so that only 100 m of it is in the
!! water, and the others are not in the water.
subroutine test_DOME(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! The tracer and its expected value [kg kg-1]
  real :: dz_sum ! The integral of the sheet over the depth [m]
  integer :: m, k
  character(len=8) :: name
  real, parameter :: bg = 1.0e-20 ! The initial value of the tracers [kg kg-1]

  call pkg_setup(p, "pkg_DOME", [character(len=60) :: 'USE_DOME_TRACER = True', &
                 'DOME_TRACER_STRIPE_WIDTH = 100.0', 'DOME_TRACER_STRIPE_LAT = -150.0', &
                 'DOME_TRACER_SHEET_SPACING = 300.0'])
  call check_grid(error, p)
  call check(error, p%tr_Reg%ntr, 11, more="eleven tracers are registered")
  tr = pkg_get(p, "tr_D1")
  allocate(expected, mold=tr)
  expected(:,:,:) = bg
  call pkg_check(error, p, tr, expected, more="the first DOME tracer is uniform", thr=1.0e-30)

  do m=2,6
    write(name, '("tr_D",I0)') m
    tr = pkg_get(p, trim(name))
    expected(:,:,:) = bg
    if (m <= 4) expected(:,p%fx%G%jsc+m-2,:) = bg + 1.0
    call pkg_check(error, p, tr, expected, more="the stripe of "//trim(name), thr=1.0e-14)
  enddo

  expected(:,:,:) = bg
  tr = pkg_get(p, "tr_D7")
  expected(:,:,2) = bg + 0.5 ; expected(:,:,3) = bg + 0.25
  call pkg_check(error, p, tr, expected, more="the first sheet of tracer", thr=1.0e-14)
  tr = pkg_get(p, "tr_D8")
  expected(:,:,2) = bg ; expected(:,:,3) = bg ; expected(:,:,4) = bg + 0.75
  call pkg_check(error, p, tr, expected, more="the second sheet of tracer", thr=1.0e-14)
  tr = pkg_get(p, "tr_D9")
  expected(:,:,4) = bg ; expected(:,:,5) = bg + 0.5
  call pkg_check(error, p, tr, expected, more="the third sheet of tracer, cut by the bottom", thr=1.0e-14)
  do m=10,11
    write(name, '("tr_D",I0)') m
    tr = pkg_get(p, trim(name))
    expected(:,:,:) = bg
    call pkg_check(error, p, tr, expected, more="the sheet of "//trim(name)//" is below the bottom", thr=1.0e-14)
  enddo

  do m=7,9
    write(name, '("tr_D",I0)') m
    tr = pkg_get(p, trim(name))
    dz_sum = 0.0
    do k=1,p%fx%GV%ke
      dz_sum = dz_sum + (tr(p%fx%G%isc,p%fx%G%jsc,k) - bg) * 200.0
    enddo
    call check_real(error, dz_sum, min(150.0, 1000.0 - 300.0*real(m-6)), &
                    more="the thickness of the sheet of "//trim(name), thr=1.0e-10)
  enddo

  ! The surface state of the tracers is only the coupler's.
  call pkg_surface(p)
  call pkg_step(p)
  tr = pkg_get(p, "tr_D7")
  expected(:,:,:) = bg ; expected(:,:,2) = bg + 0.5 ; expected(:,:,3) = bg + 0.25
  call pkg_check(error, p, tr, expected, more="the sheet is unchanged without entrainment", thr=1.0e-12)
  call pkg_end(p)
end subroutine test_DOME

!> The advection test tracers are the same eleven tracers that have a square wave in the first layer, a triangle
!! in the second, a cosine bell in the third, a cylinder in the fourth and a cut cylinder in the fifth, centered at
!! 150 km east and 0 km north.  The patches are 220 km wide in x and 150 km in y, so that the distance of the tracer
!! points from the center, in widths, is 100/220 and 200/220 in x, and 100/150 in y.  The tracers are kept by a
!! restart and reset by a start from scratch.
subroutine test_advection_test(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! The tracer and its expected value [kg kg-1]
  real :: lx(0:3), ly(0:2), sx(0:3) ! The distances from the center in widths, and the signed one in x [nondim]
  real :: values(15) ! The stocks [kg kg-1 kg]
  character(len=40) :: names(15), units(15) ! The names and units of the stocks
  integer :: a, b, i0, j0, m, n
  character(len=8) :: name

  call pkg_setup(p, "pkg_advection", [character(len=60) :: 'USE_ADVECTION_TEST_TRACER = True', &
                 'ADVECTION_TEST_X_ORIGIN = 150.0', 'ADVECTION_TEST_Y_ORIGIN = 0.0', &
                 'ADVECTION_TEST_X_WIDTH = 220.0', 'ADVECTION_TEST_Y_WIDTH = 150.0'])
  call check_grid(error, p)
  call check(error, p%tr_Reg%ntr, 11, more="eleven tracers are registered")
  i0 = p%fx%G%isc ; j0 = p%fx%G%jsc
  sx = [(real(a) * 100.0 - 100.0, a=0,3)] / 220.0
  lx = abs(sx)
  ly = [100.0, 0.0, 100.0] / 150.0

  tr = pkg_get(p, "tr1")
  allocate(expected, mold=tr) ; expected(:,:,:) = 0.0
  expected(i0:i0+2,j0+1,1) = 1.0
  do b=0,2 ; do a=0,3
    expected(i0+a,j0+b,2) = max(0.0, 1.0-lx(a)) * max(0.0, 1.0-ly(b))
    expected(i0+a,j0+b,3) = (1.0+cos(pi*min(1.0,lx(a)))) * (1.0+cos(pi*min(1.0,ly(b)))) * 0.25
    if (lx(a)**2 + ly(b)**2 <= 1.0) expected(i0+a,j0+b,4) = 1.0
    if (sx(a)**2 + ly(b)**2 <= 1.0) expected(i0+a,j0+b,5) = 1.0
    if ((sx(a) > 0.0) .and. (ly(b) < 0.2)) expected(i0+a,j0+b,5) = 0.0
  enddo ; enddo
  call pkg_check(error, p, tr, expected, more="the shapes of the first tracer", thr=1.0e-12)
  call check_real(error, tr(i0+1,j0+1,3), 1.0, more="the cosine bell is one at its center", thr=1.0e-12)
  call check_real(error, tr(i0+2,j0+1,5), 0.0, more="the cut of the cylinder is east of its center", thr=0.0)
  call check_real(error, tr(i0+3,j0+0,4), 0.0, more="the tracer is zero outside the cylinder", thr=0.0)
  call check_real(error, tr(i0+3,j0+1,4), 1.0, more="the tracer is one inside the cylinder", thr=0.0)
  do m=2,11
    write(name, '("tr",I0)') m
    call pkg_check(error, p, pkg_get(p, trim(name)), expected, more="the shapes of "//trim(name), thr=1.0e-12)
  enddo

  call pkg_step(p)
  call pkg_check(error, p, pkg_get(p, "tr1"), expected, more="the tracers are unchanged by a step", thr=1.0e-12)
  call pkg_surface(p)
  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 11, more="eleven stocks")
  call check(error, trim(names(11)), "tr11", more="name of the last stock")
  ! The units of the stocks are not checked here: they are the units of the tracers, kg kg-1, without the " kg" of
  ! the mass that the other packages add (#363), which test_advection_stock_units_bug checks.
  call check_real(error, values(1), pkg_inventory(p, expected), more="the stock is the mass-weighted integral", &
                  rel=.true., thr=1.0e-10)

  expected(:,:,:) = 3.0
  call pkg_put(p, "tr1", expected)
  call pkg_reinit(p, restart=.true.)
  call pkg_check(error, p, pkg_get(p, "tr1"), expected, more="a restart keeps the tracers")
  call pkg_end(p)
end subroutine test_advection_test

!> Apply the column physics of every selected package once through the dispatcher, for a time step of one day, as
!! pkg_step does but with the thicknesses after the step in h_new.  The thicknesses before the step are in p%h, and
!! the entrainment in p%ea and p%eb.  If evap is true the arguments that make the packages apply the water fluxes
!! in p%fluxes are given.
subroutine column_step(p, h_new, evap)
  type(pkg_type), target, intent(inout) :: p     !< The setup, whose tracers are updated
  real,                   intent(in)    :: h_new(p%fx%G%isd:,p%fx%G%jsd:,:) !< The layer thicknesses after the
                                                 !! step [H ~> m or kg m-2]
  logical,                intent(in)    :: evap  !< If true, pass the arguments that select the water fluxes
  ! Local variables
  type(optics_type), pointer :: optics => NULL() ! No optics are needed by these packages

  associate (G => p%fx%G, GV => p%fx%GV, US => p%fx%US)
    if (evap) then
      call call_tracer_column_fns(p%h, h_new, p%ea, p%eb, p%fluxes, p%mld, p%dt, G, GV, US, p%tv, optics, p%CS, &
                                  .false., evap_CFL_limit=evap_CFL, minimum_forcing_depth=min_forcing_m*GV%m_to_H)
    else
      call call_tracer_column_fns(p%h, h_new, p%ea, p%eb, p%fluxes, p%mld, p%dt, G, GV, US, p%tv, optics, p%CS, &
                                  .false.)
    endif
  end associate
end subroutine column_step

!> The tracer after the mixing that every package applies, found by calling the routines of MOM_tracer_diabatic
!! directly on a copy: the water fluxes in p%fluxes with the limits that column_step passes, if evap is true, with
!! the tracer that leaves with the water if out_flux is present, and then the entrainment in p%ea and p%eb with the
!! thicknesses in p%h changed by the water fluxes, and the surface flux if sfc_flux is present.
subroutine mix_copy(p, tr, evap, sfc_flux, out_flux)
  type(pkg_type), intent(in)    :: p    !< The setup
  real,           intent(inout) :: tr(p%fx%G%isd:,p%fx%G%jsd:,:) !< The tracer to mix [conc]
  logical,        intent(in)    :: evap !< If true, apply the water fluxes before the mixing
  real, optional, intent(in)    :: sfc_flux(p%fx%G%isd:p%fx%G%ied,p%fx%G%jsd:p%fx%G%jed) !< The surface flux of the
                                        !! tracer [conc R Z T-1 ~> conc kg m-2 s-1]
  real, optional, intent(in)    :: out_flux(p%fx%G%isd:p%fx%G%ied,p%fx%G%jsd:p%fx%G%jed) !< The tracer that leaves
                                        !! with the water in the step [conc H ~> conc m or conc kg m-2]
  real, allocatable :: h_work(:,:,:) ! The thicknesses, changed by the water fluxes [H ~> m or kg m-2]

  h_work = p%h
  if (evap) call applyTracerBoundaryFluxesInOut(p%fx%G, p%fx%GV, tr, p%dt, p%fluxes, h_work, evap_CFL, &
                                                min_forcing_m*p%fx%GV%m_to_H, out_flux_optional=out_flux)
  call tracer_vertdiff(h_work, p%ea, p%eb, p%dt, tr, p%fx%G, p%fx%GV, sfc_flux=sfc_flux)
end subroutine mix_copy

!> Give each column its own layer thicknesses, entrainment from above and below, and water fluxes in and out at the
!! surface, and return the thicknesses after the step, h_new(k) = h_old(k) + ea(k) - eb(k-1) + eb(k) - ea(k+1).
!! The columns are 960 + 50 io + 30 jo m deep, where io and jo count the columns from the corner of the halo, so none
!! is 1000 m deep, and nothing is entrained into the top layer from above or into the bottom layer from below
!! (tracer_vertdiff does not conserve the tracer with ea(1) /= 0, #347).
subroutine set_columns(p, h_new)
  type(pkg_type),    intent(inout) :: p !< The setup, whose thicknesses, entrainment and water fluxes are set
  real, allocatable, intent(out)   :: h_new(:,:,:) !< The thicknesses after the step [H ~> m or kg m-2]
  integer :: i, j, k, io, jo, nz

  associate (G => p%fx%G, GV => p%fx%GV)
    nz = GV%ke
    allocate(h_new(G%isd:G%ied,G%jsd:G%jed,nz))
    do j=G%jsd,G%jed ; do i=G%isd,G%ied
      io = i - G%isd ; jo = j - G%jsd
      do k=1,nz
        p%h(i,j,k) = (180.0 + 10.0*real(io) + 6.0*real(jo) + 4.0*real(k)) * GV%m_to_H
        p%ea(i,j,k) = 0.0 ; p%eb(i,j,k) = 0.0
        if (k > 1) p%ea(i,j,k) = (4.0 + real(io) + 2.0*real(jo) + real(k)) * GV%m_to_H
        if (k < nz) p%eb(i,j,k) = (3.0 + 2.0*real(io) + real(jo) + 0.5*real(k)) * GV%m_to_H
      enddo
      p%fluxes%netMassIn(i,j) = (0.4 + 0.1*real(io)) * GV%m_to_H
      p%fluxes%netMassOut(i,j) = -(0.3 + 0.1*real(jo)) * GV%m_to_H
    enddo ; enddo
    do k=1,nz
      h_new(:,:,k) = p%h(:,:,k) + (p%ea(:,:,k) + p%eb(:,:,k))
      if (k > 1) h_new(:,:,k) = h_new(:,:,k) - p%eb(:,:,k-1)
      if (k < nz) h_new(:,:,k) = h_new(:,:,k) - p%ea(:,:,k+1)
    enddo
  end associate
end subroutine set_columns

!> The value that a NeverWorld2 tracer of the given kind (1 for sin(2 pi x), 2 for y and 3 for minus the depth) is
!! restored to in a cell with the thicknesses h: the depth of the middle of the layer is that of the thicknesses
!! stretched to the depth of the bottom (z*), divided by the maximum depth of the model, 1000 m.
real function nw2_target(p, kind, h, i, j, k)
  type(pkg_type), intent(in) :: p    !< The setup
  integer,        intent(in) :: kind !< 1, 2 or 3 for the first, second or third tracer of a group
  real,           intent(in) :: h(p%fx%G%isd:,p%fx%G%jsd:,:) !< The layer thicknesses [H ~> m or kg m-2]
  integer,        intent(in) :: i    !< The i-index of the cell
  integer,        intent(in) :: j    !< The j-index of the cell
  integer,        intent(in) :: k    !< The layer
  real :: htot, z_top ! The depth of the column and of the top of the layer before the stretching [m]
  integer :: kk

  select case (kind)
    case (1)
      nw2_target = sin(2.0*pi*(p%fx%G%geoLonT(i,j) / 400.0))
    case (2)
      nw2_target = p%fx%G%geoLatT(i,j) / 150.0
    case default
      htot = 0.0 ; z_top = 0.0
      do kk=1,p%fx%GV%ke
        htot = htot + h(i,j,kk)*p%fx%GV%H_to_m
        if (kk < k) z_top = z_top + h(i,j,kk)*p%fx%GV%H_to_m
      enddo
      nw2_target = -((p%fx%G%bathyT(i,j)*p%fx%US%Z_to_m) / htot) * (z_top + 0.5*h(i,j,k)*p%fx%GV%H_to_m) / 1000.0
  end select
end function nw2_target

!> The kind of a NeverWorld2 tracer from its name, tracerNN: 1, 2 or 3 for the first, second or third of a group
integer function nw2_kind(name)
  character(len=*), intent(in) :: name !< The name of the tracer
  integer :: num ! The number of the tracer

  read(name(7:8), *) num
  nw2_kind = mod(num - 1, 3) + 1
end function nw2_kind

!> Give the surface state and the forcing of the CFCs different values in each column: an SST of 5 to 20 degC, a
!! salinity of 33 to 35 ppt, an ice fraction of 0 to 0.4, winds of 6 to 13 m s-1 and pressures of 99.3 to 104.3 kPa.
subroutine cfc_forcing(p)
  type(pkg_type), intent(inout) :: p !< The setup
  integer :: i, j, io, jo

  associate (G => p%fx%G, US => p%fx%US)
    do j=G%jsd,G%jed ; do i=G%isd,G%ied
      io = min(max(i - G%isc, 0), 3) ; jo = min(max(j - G%jsc, 0), 2)
      p%sfc%SST(i,j) = (5.0 + 3.0*real(io) + 3.0*real(jo)) * US%degC_to_C
      p%sfc%SSS(i,j) = (33.0 + 0.5*real(io) + 0.25*real(jo)) * US%ppt_to_S
      p%fluxes%ice_fraction(i,j) = 0.1*real(io) + 0.05*real(jo)
      p%fluxes%u10_sqr(i,j) = (6.0 + real(io) + 2.0*real(jo))**2 * US%m_s_to_L_T**2
      p%fluxes%p_surf_full(i,j) = (101325.0 + 1000.0*real(io) - 1000.0*real(jo)) * US%Pa_to_RL2_T2
    enddo ; enddo
  end associate
end subroutine cfc_forcing

!> The piston velocity and the concentration in equilibrium with the atmosphere of a CFC in a cell, from the
!! surface state and the forcing of the setup and the atmospheric mole fractions of the file of write_cfc_file at a
!! fraction of the time between its two records.  The atmospheric value is the southern one in the first row of
!! cells, at -100 km, the mean of the two in the second, at 0 km, and the northern one in the third, at 100 km.
!! The flux of the CFC into the ocean is the piston velocity times the difference between the equilibrium
!! concentration and the concentration at the surface, times the density.
subroutine cfc_exchange(p, m, i, j, frac, kw, ceq)
  type(pkg_type), intent(in)  :: p    !< The setup
  integer,        intent(in)  :: m    !< 1 for CFC11 or 2 for CFC12
  integer,        intent(in)  :: i    !< The i-index of the cell
  integer,        intent(in)  :: j    !< The j-index of the cell
  real,           intent(in)  :: frac !< The fraction of the time between the records of the file [nondim]
  real,           intent(out) :: kw   !< The piston velocity [m s-1]
  real,           intent(out) :: ceq  !< The equilibrium concentration [mol kg-1]
  real :: atm_nh, atm_sh, atm ! The atmospheric mole fractions in the north, the south and in the cell [nondim]
  real :: sst, sss ! The surface temperature [degC] and salinity [ppt]
  real :: a11, a12 ! The solubilities [mol kg-1 atm-1]
  real :: sc11, sc12 ! The Schmidt numbers [nondim]

  atm_nh = 1.0e-12 * (cfc_atm_t0(2*m-1) + frac*(cfc_atm_t1(2*m-1) - cfc_atm_t0(2*m-1)))
  atm_sh = 1.0e-12 * (cfc_atm_t0(2*m) + frac*(cfc_atm_t1(2*m) - cfc_atm_t0(2*m)))
  select case (j - p%fx%G%jsc)
    case (0) ; atm = atm_sh
    case (1) ; atm = 0.5*(atm_sh + atm_nh)
    case default ; atm = atm_nh
  end select
  sst = p%sfc%SST(i,j)*p%fx%US%C_to_degC ; sss = p%sfc%SSS(i,j)*p%fx%US%S_to_ppt
  call get_solubility(a11, a12, (sst + 273.15) * 0.01, sss, p%fx%G%mask2dT(i,j))
  call comp_CFC_schmidt(sst, sc11, sc12)
  kw = 6.97e-7 * ((1.0 - p%fluxes%ice_fraction(i,j)) * (p%fluxes%u10_sqr(i,j)*p%fx%US%L_T_to_m_s**2))
  if (m == 1) then
    kw = kw * sqrt(660.0/sc11) ; ceq = a11 * atm * (p%fluxes%p_surf_full(i,j)*p%fx%US%RL2_T2_to_Pa * 9.8692316931427e-6)
  else
    kw = kw * sqrt(660.0/sc12) ; ceq = a12 * atm * (p%fluxes%p_surf_full(i,j)*p%fx%US%RL2_T2_to_Pa * 9.8692316931427e-6)
  endif
end subroutine cfc_exchange

!> Set the calendar and the interpolation of external fields that the CFCs need, and write their file of
!! atmospheric mole fractions.
subroutine cfc_file_setup(filename)
  character(len=*), intent(in) :: filename !< The name of the file

  call set_calendar_type(GREGORIAN)
  call time_interp_external_init()
  call write_cfc_file(filename)
end subroutine cfc_file_setup

!> The column physics of the ISOMIP, RGC, boundary impulse, pseudo-salt, NeverWorld2, advection test, dyed open
!! boundary, CFC and DOME tracers, with tracers that differ between cells, layers and tracers, thicknesses,
!! entrainment and water fluxes that differ between columns (set_columns), and thicknesses after the step that differ
!! from those before it.  Each tracer is compared with a copy to which the rule of its package is applied, in the
!! order of the package, together with applyTracerBoundaryFluxesInOut (when the arguments of the water fluxes are
!! given) and tracer_vertdiff, which are called directly:
!! - ISOMIP, before the mixing: the top two layers are the melt rate over its maximum where the ice shelf melts,
!!   and zero where the water freezes;
!! - RGC, before the mixing: the top layer is one west of the continental shelf length of 160 km;
!! - boundary impulse, after the mixing: the top layer is one in the first step, while the source time of half a
!!   day lasts, and zero in the second;
!! - pseudo-salt: the salt flux leaves with the water, as out_flux_optional;
!! - NeverWorld2, after the mixing: a tenth of the difference from the target, with the depths of the thicknesses
!!   after the step stretched to the bottom, and nothing at a land point at 350 km east and 100 km north;
!! - CFCs: the flux set by the forcing, from the concentration in the top layer before the step, is the surface
!!   flux of the mixing;
!! - advection test, dyed open boundary and DOME tracers: only the mixing.
!! The DOME tracers are tested in a setup of their own, as the ISOMIP tracer has the name of the first one.  This is
!! done once without and once with the arguments of the water fluxes.
subroutine test_column_fns(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), ref(:,:,:) ! A tracer after the step and its expected value [conc]
  real, allocatable :: init(:,:,:,:) ! The tracers before the step [conc]
  real, allocatable :: h_new(:,:,:) ! The thicknesses after the step [H ~> m or kg m-2]
  real, allocatable :: flux(:,:) ! The surface flux of a CFC [mol kg-1 R Z T-1 ~> mol m-2 s-1]
  real, allocatable :: salt_out(:,:) ! The pseudo-salt that leaves with the water [ppt H ~> ppt m or ppt kg m-2]
  real :: scale ! The scale of the values of a tracer [conc]
  real :: kw ! The piston velocity of a CFC [m s-1]
  real :: ceq ! The equilibrium concentration of a CFC [mol kg-1]
  real :: mmax ! The largest melt rate [R Z T-1 ~> kg m-2 s-1]
  integer :: i, j, k, m, n, io, jo, is, ie, js, je, nz, il, jl, setup
  integer :: mc ! 1 for CFC11 and 2 for CFC12
  logical :: evap ! True if the arguments of the water fluxes are given
  character(len=32) :: name ! The name of a tracer
  character(len=60) :: params(16)

  call cfc_file_setup("cfc_atm_col.nc")
  do setup=1,2
    if (setup == 1) then
      params = [character(len=60) :: 'USE_ISOMIP_TRACER = True', 'USE_RGC_TRACER = True', &
                'CONT_SHELF_LENGTH = 160.0', 'USE_BOUNDARY_IMPULSE_TRACER = True', 'IMPULSE_SOURCE_TIME = 43200.0', &
                'USE_PSEUDO_SALT_TRACER = True', 'USE_NW2_TRACERS = True', 'NW2_TRACER_GROUPS = 1', &
                'NW2_TRACER_RESTORE_TIMESCALE = 10.0', 'USE_ADVECTION_TEST_TRACER = True', &
                'ADVECTION_TEST_X_WIDTH = 220.0', 'ADVECTION_TEST_Y_WIDTH = 150.0', 'USE_DYED_OBC_TRACER = True', &
                'NUM_DYED_TRACERS = 1', 'USE_CFC_CAP = True', 'CFC_BC_FILE = "cfc_atm_col.nc"']
      call pkg_setup(p, "pkg_column_fns", params, land_point=[4, 3])
      call check(error, p%tr_Reg%ntr, 1 + 1 + 1 + 1 + 3 + 11 + 1 + 2, more="tracers of the packages that were selected")
    else
      call pkg_setup(p, "pkg_column_DOME", [character(len=60) :: 'USE_DOME_TRACER = True'])
      call check(error, p%tr_Reg%ntr, 11, more="the DOME tracers are registered")
    endif
    call check_grid(error, p)
    associate (G => p%fx%G, GV => p%fx%GV, US => p%fx%US)
      is = G%isc ; ie = G%iec ; js = G%jsc ; je = G%jec ; nz = GV%ke
      il = is + 3 ; jl = js + 2
      if (setup == 1) call check_real(error, G%mask2dT(il,jl), 0.0, more="the land point", thr=0.0)
      call set_columns(p, h_new)
      call cfc_forcing(p)
      allocate(init(G%isd:G%ied,G%jsd:G%jed,nz,p%tr_Reg%ntr))
      allocate(flux(G%isd:G%ied,G%jsd:G%jed), salt_out(G%isd:G%ied,G%jsd:G%jed), source=0.0)
      do j=G%jsd,G%jed ; do i=G%isd,G%ied
        io = i - G%isd ; jo = j - G%jsd
        p%fluxes%iceshelf_melt(i,j) = 1.0e-6 * real(1 + io + 2*jo) * US%kg_m2s_to_RZ_T
        p%fluxes%salt_flux(i,j) = 1.0e-6 * (1.0 + 0.2*real(io) + 0.1*real(jo)) * US%kg_m2s_to_RZ_T
      enddo ; enddo
      p%fluxes%iceshelf_melt(is+1,js) = -1.0e-6 * US%kg_m2s_to_RZ_T
      ! There is no salt flux over land, where applyTracerBoundaryFluxesInOut would not apply it.
      p%fluxes%salt_flux(il,jl) = 0.0
      mmax = maxval(p%fluxes%iceshelf_melt(is:ie,js:je))
      call check(error, mmax > 0.0, .true., more="the ice shelf melts")

      do n=1,2
        evap = (n == 2)
        do m=1,p%tr_Reg%ntr
          name = p%tr_Reg%Tr(m)%name
          scale = 1.0 ; if (name(1:4) == "CFC_") scale = 1.0e-12
          do k=1,nz ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
            io = i - G%isd ; jo = j - G%jsd
            init(i,j,k,m) = scale * (1.0 + 0.01*real(m) + 0.1*real(io) + 0.07*real(jo) + 0.2*real(k) + 0.03*real(k)**2)
          enddo ; enddo ; enddo
          call pkg_put(p, trim(name), init(:,:,:,m))
        enddo
        call pkg_forcing(p)
        call column_step(p, h_new, evap)

        do m=1,p%tr_Reg%ntr
          name = p%tr_Reg%Tr(m)%name
          ref = init(:,:,:,m)
          scale = 1.0
          if ((setup == 1) .and. (trim(name) == "tr_D1")) then
            do j=js,je ; do i=is,ie
              ref(i,j,1:2) = 0.0
              if (p%fluxes%iceshelf_melt(i,j) > 0.0) ref(i,j,1:2) = p%fluxes%iceshelf_melt(i,j) / mmax
            enddo ; enddo
          elseif (trim(name) == "tr_RGC1") then
            ref(is:is+1,js:je,1) = 1.0
          endif
          if (name(1:4) == "CFC_") then
            scale = 1.0e-12
            mc = 1 ; if (trim(name) == "CFC_12") mc = 2
            do j=js,je ; do i=is,ie
              call cfc_exchange(p, mc, i, j, 0.0, kw, ceq)
              flux(i,j) = (kw * (ceq - init(i,j,1,m)) * (GV%Rho0*US%R_to_kg_m3)) * US%kg_m2s_to_RZ_T
            enddo ; enddo
            call mix_copy(p, ref, evap, sfc_flux=flux)
          elseif (trim(name) == "pseudo_salt") then
            do j=js,je ; do i=is,ie
              salt_out(i,j) = (p%dt * (1000.0 * p%fluxes%salt_flux(i,j))) * GV%RZ_to_H
            enddo ; enddo
            call mix_copy(p, ref, evap, out_flux=salt_out)
          else
            call mix_copy(p, ref, evap)
          endif
          if (trim(name) == "boundary_impulse") then
            ref(is:ie,js:je,1) = 0.0 ; if (n == 1) ref(is:ie,js:je,1) = 1.0
          elseif (name(1:6) == "tracer") then
            do k=1,nz ; do j=js,je ; do i=is,ie
              if (G%mask2dT(i,j) > 0.0) ref(i,j,k) = ref(i,j,k) + &
                  0.1 * (nw2_target(p, nw2_kind(name), h_new, i, j, k) - ref(i,j,k))
            enddo ; enddo ; enddo
          endif
          tr = pkg_get(p, trim(name))
          call pkg_check(error, p, tr, ref, thr=1.0e-12*scale, more="the tracer "//trim(name)//" after a step "// &
                         trim(merge("with the water fluxes   ", "without the water fluxes", evap)))
        enddo
      enddo
      deallocate(init, flux, salt_out)
    end associate
    call pkg_end(p)
  enddo
end subroutine test_column_fns

!> The initial values of the tracers that depend on the layers, in uneven layers that are 350 + x, 70, 0, 460 and
!! 120 m thick, where x is 0 to 55 m, 5 m more in each column, so that the columns are 1000 to 1055 m deep.
!! - The DOME sheets, 100 m thick every 200 m here, are spread over the layers that they overlap as the fraction of
!!   the layer that they fill: the first sheet, from 200 to 300 m, is inside the first layer; the second, from 400 to
!!   500 m, contains the whole second layer when x is 50 or 55 m, and leaves out the massless third layer, which
!!   it contains; the fifth, from 1000 to 1100 m, is cut by the bottom.
!! - The third NeverWorld2 tracer is minus the depth of the middle of the layer, with the thicknesses stretched to
!!   the 1000 m of the bottom (z*), divided by the maximum depth of 1000 m.
!! - The pseudo-salt tracer is the salinity, which differs between cells and layers, so the difference between them,
!!   its stock, is zero, and when the salinity is changed it is minus the mass-weighted integral of the change.
subroutine test_uneven_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! A tracer and its expected value [conc]
  real, allocatable :: dS(:,:,:) ! A change of the salinity [ppt]
  real :: values(5) ! The stocks [conc kg]
  character(len=40) :: names(5), units(5) ! The names and units of the stocks
  real :: dz(5) ! The thicknesses of the layers of a column [m]
  real :: e_top, e_bot ! The heights of the top and the bottom of a sheet [m]
  real :: z_top ! The height of the top of a layer [m]
  real :: x ! The extra thickness of the top layer [m]
  integer :: i, j, k, m, n
  character(len=8) :: name

  call pkg_setup(p, "pkg_uneven", [character(len=60) :: 'USE_DOME_TRACER = True', &
                 'DOME_TRACER_SHEET_SPACING = 200.0', 'USE_NW2_TRACERS = True', 'NW2_TRACER_GROUPS = 1', &
                 'USE_PSEUDO_SALT_TRACER = True'])
  associate (G => p%fx%G, GV => p%fx%GV, US => p%fx%US)
    call check_real(error, G%bathyT(G%isc,G%jsc)*US%Z_to_m, 1000.0, more="depth of the bottom", thr=1.0e-9)
    do j=G%jsd,G%jed ; do i=G%isd,G%ied
      x = 5.0 * real(min(max(i - G%isc, 0), 3) + 4*min(max(j - G%jsc, 0), 2))
      dz(:) = [350.0 + x, 70.0, 0.0, 460.0, 120.0]
      do k=1,GV%ke
        p%h(i,j,k) = dz(k) * GV%m_to_H
        p%tv%S(i,j,k) = (34.0 + 0.1*real(i - G%isd) + 0.05*real(j - G%jsd) + 0.2*real(k)) * US%ppt_to_S
      enddo
    enddo ; enddo
    call pkg_reinit(p, restart=.false.)

    allocate(expected(G%isd:G%ied,G%jsd:G%jed,GV%ke), source=0.0)
    do m=7,11
      write(name, '("tr_D",I0)') m
      e_top = -200.0*real(m-6) ; e_bot = e_top - 100.0
      do j=G%jsc,G%jec ; do i=G%isc,G%iec
        z_top = 0.0
        do k=1,GV%ke
          dz(k) = p%h(i,j,k)*GV%H_to_m
          expected(i,j,k) = 1.0e-20
          if (dz(k) > 0.0) expected(i,j,k) = 1.0e-20 + &
              max(0.0, min(e_top, z_top) - max(e_bot, z_top - dz(k))) / dz(k)
          z_top = z_top - dz(k)
        enddo
      enddo ; enddo
      call pkg_check(error, p, pkg_get(p, trim(name)), expected, thr=1.0e-12, &
                     more="the sheet of "//trim(name)//" is spread over the uneven layers it overlaps")
    enddo
    tr = pkg_get(p, "tr_D8")
    call check_real(error, tr(G%iec,G%jec,2), 1.0e-20 + 1.0, thr=1.0e-12, &
                    more="the second layer is inside the second sheet where x is 55 m")
    call check_real(error, tr(G%isc,G%jsc,2), 1.0e-20 + 20.0/70.0, thr=1.0e-12, &
                    more="the second sheet fills 20 m of the second layer where x is 0")
    call check_real(error, tr(G%isc,G%jsc,3), 1.0e-20, thr=0.0, more="the massless layer inside the second sheet")

    do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      expected(i,j,k) = nw2_target(p, 3, p%h, i, j, k)
    enddo ; enddo ; enddo
    call pkg_check(error, p, pkg_get(p, "tracer03"), expected, thr=1.0e-12, &
                   more="the third NeverWorld2 tracer is minus the stretched depth")
    call check_real(error, expected(G%iec,G%jec,1), -(1000.0/1055.0)*(0.5*405.0)/1000.0, thr=1.0e-12, &
                    more="the stretched depth of the middle of the top layer of the deepest column")

    expected(:,:,:) = p%tv%S(:,:,:)*US%S_to_ppt
    call pkg_check(error, p, pkg_get(p, "pseudo_salt"), expected, thr=1.0e-12, &
                   more="the pseudo-salt starts as the salinity")
    call pkg_step(p)
    call pkg_stocks(p, values, names, units, n)
    call check(error, n, 1, more="one stock")
    call check(error, abs(values(1)) < 1.0e-12*pkg_inventory(p, expected), .true., &
               more="the difference from the salinity is zero")
    allocate(dS, mold=expected)
    do k=1,GV%ke ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
      dS(i,j,k) = 0.1*real(k) + 0.03*real(i - G%isd) + 0.02*real(j - G%jsd)
      p%tv%S(i,j,k) = p%tv%S(i,j,k) + dS(i,j,k)*US%ppt_to_S
    enddo ; enddo ; enddo
    call pkg_step(p)
    call pkg_stocks(p, values, names, units, n)
    call check_real(error, values(1), -pkg_inventory(p, dS), rel=.true., thr=1.0e-10, &
                    more="the stock is minus the mass-weighted integral of the change of the salinity")
  end associate
  call pkg_end(p)
end subroutine test_uneven_layers

!> A restart keeps the tracers of every package that is initialized here: each tracer is given values that differ
!! between cells, layers and tracers, and the initialization with restart = .true. leaves them as they are.  The
!! ISOMIP and advection test tracers are in a second setup, as their names are those of DOME and example tracers.
!! The remaining source time of the boundary impulse tracer, which is read from the restart file, is not tested.
subroutine test_restarts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: vals(:,:,:,:) ! The values of the tracers [conc]
  integer :: i, j, k, m, setup
  character(len=32) :: name ! The name of a tracer

  call cfc_file_setup("cfc_atm_rst.nc")
  do setup=1,2
    if (setup == 1) then
      call pkg_setup(p, "pkg_restart", [character(len=60) :: 'USE_DOME_TRACER = True', 'USE_RGC_TRACER = True', &
                     'USE_NW2_TRACERS = True', 'NW2_TRACER_GROUPS = 1', 'USE_CFC_CAP = True', &
                     'CFC_BC_FILE = "cfc_atm_rst.nc"', 'USE_PSEUDO_SALT_TRACER = True', &
                     'USE_BOUNDARY_IMPULSE_TRACER = True', 'USE_DYED_OBC_TRACER = True', 'NUM_DYED_TRACERS = 2', &
                     'USE_USER_TRACER_EXAMPLE = True'])
      call check(error, p%tr_Reg%ntr, 11 + 1 + 3 + 2 + 1 + 1 + 2 + 1, more="tracers of the packages that were selected")
    else
      call pkg_setup(p, "pkg_restart2", [character(len=60) :: 'USE_ISOMIP_TRACER = True', &
                     'USE_ADVECTION_TEST_TRACER = True'])
      call check(error, p%tr_Reg%ntr, 1 + 11, more="tracers of the packages that were selected")
    endif
    associate (G => p%fx%G, GV => p%fx%GV)
      allocate(vals(G%isd:G%ied,G%jsd:G%jed,GV%ke,p%tr_Reg%ntr))
      do m=1,p%tr_Reg%ntr
        do k=1,GV%ke ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
          vals(i,j,k,m) = 3.0 + 0.1*real(m) + 0.01*real(k) + 0.003*real(i - G%isd) + 0.002*real(j - G%jsd)
        enddo ; enddo ; enddo
        call pkg_put(p, trim(p%tr_Reg%Tr(m)%name), vals(:,:,:,m))
      enddo
      call pkg_reinit(p, restart=.true.)
      do m=1,p%tr_Reg%ntr
        name = p%tr_Reg%Tr(m)%name
        call pkg_check(error, p, pkg_get(p, trim(name)), vals(:,:,:,m), thr=0.0, &
                       more="a restart keeps the tracer "//trim(name))
      enddo
      deallocate(vals)
    end associate
    call pkg_end(p)
  enddo
end subroutine test_restarts

!> The advection test tracers are read from the file of ADVECTION_TEST_TRACER_IC_FILE, as its description says,
!! "The name of a file from which to read the initial conditions for the tracers", and as the other packages that
!! have such a parameter do.  This fails until #362 is fixed: the file name is read and logged, but the
!! initialization never opens it, and the tracers get their analytic shapes.
subroutine test_advection_ic_file_bug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  integer :: m

  call pkg_setup(p, "pkg_adv_ic_probe", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = False'])
  call write_ic_file("adv_ic.nc", [character(len=8) :: "tr1", "tr2", "tr3", "tr4", "tr5", "tr6", "tr7", "tr8", &
                     "tr9", "tr10", "tr11"], p%fx%G%ieg-p%fx%G%isg+1, p%fx%G%jeg-p%fx%G%jsg+1, p%fx%GV%ke)
  call pkg_end(p)
  call pkg_setup(p, "pkg_adv_ic", [character(len=60) :: 'USE_ADVECTION_TEST_TRACER = True', &
                 'ADVECTION_TEST_TRACER_IC_FILE = "adv_ic.nc"', 'ADVECTION_TEST_X_WIDTH = 220.0', &
                 'ADVECTION_TEST_Y_WIDTH = 150.0'])
  do m=1,11
    call check_ic(error, p, "tr"//trim(int_str(m)), m)
  enddo
  call pkg_end(p)
  call remove_file("adv_ic.nc")
end subroutine test_advection_ic_file_bug

!> The stocks of the advection test tracers are mass-weighted integrals, in kg times the units of the tracers, and
!! the other nine packages that report stocks add " kg" to the units of their tracers.  This fails until
!! #363 is fixed: the units are those of the tracers, kg kg-1.
subroutine test_advection_stock_units_bug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real :: values(15) ! The stocks [kg kg-1 kg]
  character(len=40) :: names(15), units(15) ! The names and units of the stocks
  integer :: n

  call pkg_setup(p, "pkg_adv_units", [character(len=60) :: 'USE_ADVECTION_TEST_TRACER = True', &
                 'ADVECTION_TEST_X_WIDTH = 220.0', 'ADVECTION_TEST_Y_WIDTH = 150.0'])
  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 11, more="eleven stocks")
  call check(error, trim(units(1)), "kg kg-1 kg", more="units of the stocks (#363)")
  call pkg_end(p)
end subroutine test_advection_stock_units_bug

!> The ISOMIP tracer is the melt rate of the ice shelf divided by its maximum value in the top two layers where
!! there is melting, and zero where there is freezing, in the top two layers.  The tracer is zero at the start.
subroutine test_ISOMIP(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! The tracer and its expected value [kg kg-1]
  integer :: i, j, is, js
  integer :: pass ! Zero for the plain step and one for the step with surface fluxes

  call pkg_setup(p, "pkg_ISOMIP", [character(len=60) :: 'USE_ISOMIP_TRACER = True'])
  is = p%fx%G%isc ; js = p%fx%G%jsc
  tr = pkg_get(p, "tr_D1")
  allocate(expected, mold=tr) ; expected(:,:,:) = 0.0
  call pkg_check(error, p, tr, expected, more="the tracer starts at zero")

  do j=p%fx%G%jsd,p%fx%G%jed ; do i=p%fx%G%isd,p%fx%G%ied
    p%fluxes%iceshelf_melt(i,j) = 1.0e-6 * real(i - is + 1 + 4*(j - js)) * p%fx%US%kg_m2s_to_RZ_T
  enddo ; enddo
  p%fluxes%iceshelf_melt(is,js) = -1.0e-6 * p%fx%US%kg_m2s_to_RZ_T
  do pass=0,1
    p%fluxes%iceshelf_melt(is+3,js+2) = 1.0e-6 * 12.0 * p%fx%US%kg_m2s_to_RZ_T
    call pkg_step(p, evap=(pass==1))
    tr = pkg_get(p, "tr_D1")
    expected(:,:,:) = 0.0
    do j=js,p%fx%G%jec ; do i=is,p%fx%G%iec
      if (p%fluxes%iceshelf_melt(i,j) > 0.0) expected(i,j,1:2) = real(i - is + 1 + 4*(j - js)) / 12.0
    enddo ; enddo
    call pkg_check(error, p, tr, expected, more="the tracer is the relative melt rate in the top two layers", &
                   thr=1.0e-12)
    call check_real(error, tr(is+3,js+2,1), 1.0, more="the tracer is one where the melt rate is greatest", &
                    thr=1.0e-12)
    call check_real(error, tr(is,js,1), 0.0, more="the tracer is zero where the water freezes", thr=0.0)
  enddo
  call pkg_surface(p)
  call pkg_end(p)
end subroutine test_ISOMIP

!> The RGC tracer registers with an ALE sponge that damps it to zero in the eastern 400 km of the domain, where the
!! restoring rate is one per day.  After a step of one day the tracer is divided by 1 + 1 = 2 there, and it is as it
!! was elsewhere.  The sponge and LENSPONGE both cover the whole domain, which is 400 km wide, as the target of the
!! RGC tracer is undefined outside of LENSPONGE (#365).
subroutine test_RGC_ALE(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! The tracer and its expected value [kg kg-1]
  integer :: i, j, k

  call pkg_setup(p, "pkg_RGC_ALE", [character(len=60) :: 'SPONGE = True', 'USE_RGC_TRACER = True', &
                 'CONT_SHELF_LENGTH = 160.0', 'LENSPONGE = 400.0'], ALE_sponge_rate=1.0/86400.0, &
                 ALE_sponge_east_km=400.0)
  call check(error, associated(p%ALE_sponge), more="the ALE sponge is set up")
  if (associated(p%ALE_sponge)) call check(error, p%ALE_sponge%fldno, 1, more="the RGC tracer is damped by the sponge")
  tr = pkg_get(p, "tr_RGC1") ; tr(:,:,:) = 0.8 ; call pkg_put(p, "tr_RGC1", tr)
  if (associated(p%ALE_sponge)) &
    call apply_ALE_sponge(p%h, p%tv, p%dt, p%fx%G, p%fx%GV, p%fx%US, p%ALE_sponge, p%day)
  allocate(expected, mold=tr) ; expected(:,:,:) = 0.8
  do k=1,p%fx%GV%ke ; do j=p%fx%G%jsd,p%fx%G%jed ; do i=p%fx%G%isd,p%fx%G%ied
    if ((p%fx%G%geoLonT(i,j) >= (p%fx%G%len_lon - 400.0)) .and. (p%fx%G%geoLonT(i,j) <= p%fx%G%len_lon)) &
      expected(i,j,k) = 0.4
  enddo ; enddo ; enddo
  call check(error, any(abs(expected(p%fx%G%isc:p%fx%G%iec,p%fx%G%jsc:p%fx%G%jec,:) - 0.4) < 1.0e-12), .true., &
             more="the sponge is in the domain")
  call pkg_check(error, p, pkg_get(p, "tr_RGC1"), expected, more="the RGC tracer is damped in the ALE sponge", &
                 thr=1.0e-12)
  call pkg_end(p)
end subroutine test_RGC_ALE

!> The RGC tracer is one in the surface layer where the longitude is within the 160 km of the continental shelf,
!! which is the first two columns, and zero elsewhere, and it is set to one there again by each step.
subroutine test_RGC(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! The tracer and its expected value [kg kg-1]
  integer :: i0

  call pkg_setup(p, "pkg_RGC", [character(len=60) :: 'USE_RGC_TRACER = True', 'CONT_SHELF_LENGTH = 160.0'])
  i0 = p%fx%G%isc
  tr = pkg_get(p, "tr_RGC1")
  allocate(expected, mold=tr) ; expected(:,:,:) = 0.0 ; expected(i0:i0+1,:,1) = 1.0
  call pkg_check(error, p, tr, expected, more="the tracer is one in the surface layer of the shelf")
  expected(:,:,:) = 0.5
  call pkg_put(p, "tr_RGC1", expected)
  call pkg_step(p)
  tr = pkg_get(p, "tr_RGC1")
  expected(i0:i0+1,:,1) = 1.0
  call pkg_check(error, p, tr, expected, more="the shelf is set to one again", thr=1.0e-12)
  call pkg_step(p, evap=.true.)
  tr = pkg_get(p, "tr_RGC1")
  call pkg_check(error, p, tr, expected, more="the same with the surface fluxes applied", thr=1.0e-12)
  call pkg_end(p)
end subroutine test_RGC

!> The boundary impulse tracer is one in the surface layer at the start, and the surface layer is set to one by
!! each step as long as the time that is left of the source is positive, and it is set to zero when it is not.  For a
!! source time of 1.5 days and steps of a day, the first two steps inject and the third does not.  The tracer is not
!! changed below the surface layer when there is no entrainment.
subroutine test_boundary_impulse(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! The tracer and its expected value [conc]
  real :: values(5) ! The stocks [kg kg-1 kg]
  character(len=40) :: names(5), units(5) ! The names and units of the stocks
  integer :: n

  call pkg_setup(p, "pkg_impulse", [character(len=60) :: 'USE_BOUNDARY_IMPULSE_TRACER = True', &
                 'IMPULSE_SOURCE_TIME = 129600.0'])
  tr = pkg_get(p, "boundary_impulse")
  allocate(expected, mold=tr) ; expected(:,:,:) = 0.0 ; expected(:,:,1) = 1.0
  call pkg_check(error, p, tr, expected, more="the tracer starts in the surface layer")
  call check(error, tr(p%fx%G%isd,p%fx%G%jsd,1) > 0.5, .true., more="the tracer is also set in the halos")

  expected(:,:,2:) = 3.0
  call pkg_put(p, "boundary_impulse", expected)
  call pkg_step(p, evap=.true.)
  tr = pkg_get(p, "boundary_impulse")
  expected(:,:,1) = 1.0
  call pkg_check(error, p, tr, expected, more="the first step injects the tracer", thr=1.0e-12)
  call pkg_step(p)
  tr = pkg_get(p, "boundary_impulse")
  call pkg_check(error, p, tr, expected, more="the second step injects the tracer too", thr=1.0e-12)
  call pkg_surface(p)
  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 1, more="one stock")
  call check(error, trim(names(1)), "boundary_impulse", more="name of the stock")
  call check_real(error, values(1), pkg_inventory(p, tr), more="the stock is the mass-weighted integral", &
                  rel=.true., thr=1.0e-10)
  call pkg_step(p)
  tr = pkg_get(p, "boundary_impulse")
  expected(:,:,1) = 0.0
  call pkg_check(error, p, tr, expected, more="the third step turns the source off", thr=1.0e-12)
  call pkg_end(p)
end subroutine test_boundary_impulse

!> The pseudo-salt tracer starts as the salinity, so the difference between them, which is its only stock, is zero,
!! and it stays zero if the salinity does not change.  If the salinity is a part per thousand greater than the
!! tracer the difference is -1 everywhere.  A salt flux into the ocean adds its integral to the tracer, in parts per
!! thousand times thickness.
subroutine test_pseudo_salt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! The tracer and its expected value [ppt]
  real :: values(5) ! The stocks [ppt kg]
  character(len=40) :: names(5), units(5) ! The names and units of the stocks
  real :: scale ! The stock of a tracer that is 1 everywhere [kg]
  real :: before, after ! The integral over a column of the thickness times the tracer [H ppt]
  integer :: n, i, j, k

  call pkg_setup(p, "pkg_pseudo_salt", [character(len=60) :: 'USE_PSEUDO_SALT_TRACER = True'])
  tr = pkg_get(p, "pseudo_salt")
  allocate(expected, mold=tr) ; expected(:,:,:) = 35.0
  call pkg_check(error, p, tr, expected, more="the tracer starts as the salinity", thr=1.0e-12)
  expected(:,:,:) = 1.0
  scale = pkg_inventory(p, expected)

  call pkg_step(p)
  call pkg_surface(p)
  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 1, more="one stock")
  call check(error, trim(names(1)), "pseudo_salt", more="name of the stock")
  call check(error, trim(units(1)), "psu kg", more="units of the stock")
  call check(error, abs(values(1)) < 1.0e-12*35.0*scale, .true., more="the difference from the salinity is zero")

  p%tv%S(:,:,:) = 36.0*p%fx%US%ppt_to_S
  call pkg_step(p)
  call pkg_stocks(p, values, names, units, n)
  call check_real(error, values(1), -scale, more="the difference is -1 when the salinity is 1 ppt greater", &
                  rel=.true., thr=1.0e-10)

  p%tv%S(:,:,:) = 35.0*p%fx%US%ppt_to_S
  tr = pkg_get(p, "pseudo_salt")
  i = p%fx%G%isc ; j = p%fx%G%jsc
  before = 0.0 ; do k=1,p%fx%GV%ke ; before = before + p%h(i,j,k)*tr(i,j,k) ; enddo
  p%fluxes%salt_flux(:,:) = 1.0e-6 * p%fx%US%kg_m2s_to_RZ_T
  call pkg_step(p, evap=.true.)
  tr = pkg_get(p, "pseudo_salt")
  after = 0.0 ; do k=1,p%fx%GV%ke ; after = after + p%h(i,j,k)*tr(i,j,k) ; enddo
  call check_real(error, after - before, p%dt * (1000.0*p%fluxes%salt_flux(i,j)) * p%fx%GV%RZ_to_H, &
                  more="the tracer in a column grows by the integral of the salt flux", rel=.true., thr=1.0e-8)
  ! Asking for no more than one specific stock that this package does not have gives none, and the checksums of a
  ! step with debugging do not change the tracer.
  call pkg_stocks(p, values, names, units, n, stock_index=1)
  call check(error, n, 0, more="the package has no stock to select by its index")
  tr = pkg_get(p, "pseudo_salt")
  p%fluxes%salt_flux(:,:) = 0.0
  call pkg_step(p, debug=.true.)
  call pkg_check(error, p, pkg_get(p, "pseudo_salt"), tr, more="a step with checksums does not change the tracer", &
                 thr=1.0e-12)
  call pkg_end(p)
end subroutine test_pseudo_salt

!> The three tracers of each group of the NeverWorld2 package are restored to sin(2 pi x), where x is the fraction of
!! the domain that is east of its western edge, to y, the latitude divided by the distance of the southern edge from the
!! equator, and to minus the depth of the middle of the layer divided by the maximum depth.  A step moves a tracer
!! toward its target by the time step divided by the restoring timescale of 10 days, here a tenth of the difference.
!! With three groups, each group is restored with its own timescale, 10, 20 and 40 days here, or 365, 730 and 1460
!! days by default.  No more than three groups are used: with more, the timescale of the fourth group onward is read
!! past the end of an array of three, and the tracers can become infinite or NaN (#364).
subroutine test_nw2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:), goal(:,:,:) ! A tracer, its expected value and its target [nondim]
  real, allocatable :: goals(:,:,:,:) ! The initial values, which are the targets, of nine tracers [nondim]
  real :: days(3) ! The restoring timescales of the three groups [days]
  integer :: i, j, k, i0, j0, m, n
  character(len=10) :: name
  real :: xs(0:3), ys(0:2) ! The sine of the longitude and the scaled latitude at the points of the grid [nondim]

  call pkg_setup(p, "pkg_nw2", [character(len=60) :: 'USE_NW2_TRACERS = True', 'NW2_TRACER_GROUPS = 1', &
                 'NW2_TRACER_RESTORE_TIMESCALE = 10.0'])
  call check_grid(error, p)
  call check_real(error, p%fx%GV%max_depth*p%fx%US%Z_to_m, 1000.0, more="maximum depth of the model", thr=1.0e-9)
  call check(error, p%tr_Reg%ntr, 3, more="three tracers are registered")
  i0 = p%fx%G%isc ; j0 = p%fx%G%jsc
  xs = sin(2.0*pi*[0.125, 0.375, 0.625, 0.875]) ; ys = [-100.0, 0.0, 100.0] / 150.0

  tr = pkg_get(p, "tracer01")
  allocate(expected, mold=tr) ; allocate(goal, mold=tr)
  do j=0,2 ; do i=0,3 ; goal(i0+i,j0+j,:) = xs(i) ; enddo ; enddo
  call pkg_check(error, p, tr, goal, more="the first tracer is the sine of the longitude", thr=1.0e-12)
  tr = pkg_get(p, "tracer02")
  do j=0,2 ; do i=0,3 ; goal(i0+i,j0+j,:) = ys(j) ; enddo ; enddo
  call pkg_check(error, p, tr, goal, more="the second tracer is the scaled latitude", thr=1.0e-12)
  tr = pkg_get(p, "tracer03")
  do k=1,p%fx%GV%ke ; goal(:,:,k) = -(100.0 + 200.0*real(k-1)) / 1000.0 ; enddo
  call pkg_check(error, p, tr, goal, more="the third tracer is minus the scaled depth", thr=1.0e-12)

  do m=1,3
    write(name, '("tracer",I2.2)') m
    tr = pkg_get(p, trim(name))
    goal = tr
    expected = goal + 1.0
    call pkg_put(p, trim(name), expected)
    call pkg_step(p, evap=(m==2))
    tr = pkg_get(p, trim(name))
    expected = goal + 0.9
    call pkg_check(error, p, tr, expected, more="the tracer "//trim(name)//" is restored by a tenth", thr=1.0e-12)
  enddo
  call pkg_end(p)

  do n=1,2
    if (n == 1) then
      call pkg_setup(p, "pkg_nw2_groups", [character(len=60) :: 'USE_NW2_TRACERS = True', &
                     'NW2_TRACER_GROUPS = 3', 'NW2_TRACER_RESTORE_TIMESCALE = 10.0, 20.0, 40.0'])
      days = [10.0, 20.0, 40.0]
    else
      call pkg_setup(p, "pkg_nw2_default", [character(len=60) :: 'USE_NW2_TRACERS = True', &
                     'NW2_TRACER_GROUPS = 3'])
      days = [365.0, 730.0, 1460.0]
    endif
    call check(error, p%tr_Reg%ntr, 9, more="nine tracers are registered")
    if (allocated(goals)) deallocate(goals)
    allocate(goals(p%fx%G%isd:p%fx%G%ied,p%fx%G%jsd:p%fx%G%jed,p%fx%GV%ke,9))
    do m=1,9
      write(name, '("tracer",I2.2)') m
      goals(:,:,:,m) = pkg_get(p, trim(name))
      call pkg_put(p, trim(name), goals(:,:,:,m) + 1.0)
    enddo
    call pkg_step(p)
    do m=1,9
      write(name, '("tracer",I2.2)') m
      expected = goals(:,:,:,m) + (1.0 - 1.0/days((m+2)/3))
      call pkg_check(error, p, pkg_get(p, trim(name)), expected, thr=1.0e-12, &
                     more="the tracer "//trim(name)//" is restored with the timescale of its group")
    enddo
    call pkg_end(p)
  enddo
end subroutine test_nw2

!> The dyed open boundary tracers, which are two here, are zero everywhere at the start and are not changed by a step
!! with no entrainment.
subroutine test_dyed_obc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! A tracer and its expected value [conc]

  call pkg_setup(p, "pkg_dyed_obc", [character(len=60) :: 'USE_DYED_OBC_TRACER = True', 'NUM_DYED_TRACERS = 2'])
  call check(error, p%tr_Reg%ntr, 2, more="two tracers are registered")
  tr = pkg_get(p, "dye_02")
  allocate(expected, mold=tr) ; expected(:,:,:) = 0.0
  call pkg_check(error, p, tr, expected, more="the tracer starts at zero")
  expected(:,:,:) = 2.0
  call pkg_put(p, "dye_01", expected)
  call pkg_step(p)
  call pkg_step(p, evap=.true.)
  tr = pkg_get(p, "dye_01")
  call pkg_check(error, p, tr, expected, more="the tracer is unchanged without entrainment", thr=1.0e-12)
  call pkg_end(p)
end subroutine test_dyed_obc

!> Write a file with a field for each name, on the global grid of the model with 5 layers, whose value is 10 times the
!! number of the field plus the layer number, 0.01 times the j-index and 0.001 times the i-index on the global grid.
subroutine write_ic_file(filename, names, nx, ny, nz)
  character(len=*), intent(in) :: filename !< The name of the file
  character(len=*), intent(in) :: names(:) !< The names of the fields in the file
  integer,          intent(in) :: nx !< The number of points in the x-direction of the global grid
  integer,          intent(in) :: ny !< The number of points in the y-direction of the global grid
  integer,          intent(in) :: nz !< The number of layers
  integer :: ncid, dim_x, dim_y, dim_z, var_x, var_y, var_z, n, i, j, k ! NetCDF identifiers and indices
  integer, allocatable :: var_f(:) ! NetCDF identifiers of the fields
  real, allocatable :: a(:,:,:) ! A field [conc]

  allocate(var_f(size(names)), a(nx,ny,nz))
  call nc_check(nf90_create(filename, NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "lon", nx, dim_x))
  call nc_check(nf90_def_dim(ncid, "lat", ny, dim_y))
  call nc_check(nf90_def_dim(ncid, "layer", nz, dim_z))
  call nc_check(nf90_def_var(ncid, "lon", NF90_DOUBLE, [dim_x], var_x))
  call nc_check(nf90_put_att(ncid, var_x, "cartesian_axis", "X"))
  call nc_check(nf90_def_var(ncid, "lat", NF90_DOUBLE, [dim_y], var_y))
  call nc_check(nf90_put_att(ncid, var_y, "cartesian_axis", "Y"))
  call nc_check(nf90_def_var(ncid, "layer", NF90_DOUBLE, [dim_z], var_z))
  call nc_check(nf90_put_att(ncid, var_z, "cartesian_axis", "Z"))
  do n=1,size(names)
    call nc_check(nf90_def_var(ncid, trim(names(n)), NF90_DOUBLE, [dim_x, dim_y, dim_z], var_f(n)))
  enddo
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_x, [(real(i), i=1,nx)]))
  call nc_check(nf90_put_var(ncid, var_y, [(real(j), j=1,ny)]))
  call nc_check(nf90_put_var(ncid, var_z, [(real(k), k=1,nz)]))
  do n=1,size(names)
    do k=1,nz ; do j=1,ny ; do i=1,nx
      a(i,j,k) = ic_value(n, i, j, k)
    enddo ; enddo ; enddo
    call nc_check(nf90_put_var(ncid, var_f(n), a))
  enddo
  call nc_check(nf90_close(ncid))
end subroutine write_ic_file

!> The value of the field of a given number at a point of the global grid in the file of initial values
real function ic_value(n, i, j, k)
  integer, intent(in) :: n !< The number of the field
  integer, intent(in) :: i !< The i-index on the global grid
  integer, intent(in) :: j !< The j-index on the global grid
  integer, intent(in) :: k !< The layer number

  ic_value = 10.0*real(n) + real(k) + 0.01*real(j) + 0.001*real(i)
end function ic_value

!> Check that a tracer that was read from the file has the values of the field of the given number
subroutine check_ic(error, p, name, n)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(pkg_type),   intent(in) :: p    !< The setup
  character(len=*), intent(in) :: name !< The name of the tracer
  integer,          intent(in) :: n    !< The number of the field in the file
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! The tracer and its expected value [conc]
  integer :: i, j, k

  tr = pkg_get(p, name)
  allocate(expected, mold=tr) ; expected(:,:,:) = 0.0
  do k=1,p%fx%GV%ke ; do j=p%fx%G%jsc,p%fx%G%jec ; do i=p%fx%G%isc,p%fx%G%iec
    expected(i,j,k) = ic_value(n, i - p%fx%G%isc + 1, j - p%fx%G%jsc + 1, k)
  enddo ; enddo ; enddo
  call pkg_check(error, p, tr, expected, more="the tracer "//trim(name)//" is read from the file", thr=1.0e-12)
end subroutine check_ic

!> The tracers of the packages that offer to read their initial values from a file read them from the file, with
!! the right field for each tracer and the right location for each point of the grid.  The file has fields that are
!! different at each point, by their number, layer and the indices of the point on the grid.  The advection test
!! tracers are left out, as ADVECTION_TEST_TRACER_IC_FILE is ignored (#362); test_advection_ic_file_bug,
!! in the known-bugs driver, checks them.
subroutine test_IC_files(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  integer :: n

  call pkg_setup(p, "pkg_ic_probe", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = False'])
  call write_ic_file("tracer_ic.nc", [character(len=16) :: "age", "oil_01", "oil_02", "tr_D1", "tr_D2", "tr_D3", &
                    "tr_D4", "tr_D5", "tr_D6", "tr_D7", "tr_D8", "tr_D9", "tr_D10", "tr_D11", "tr_RGC1", "dye_01", &
                    "tr1"], p%fx%G%ieg-p%fx%G%isg+1, p%fx%G%jeg-p%fx%G%jsg+1, p%fx%GV%ke)
  call pkg_end(p)

  call pkg_setup(p, "pkg_ic_files", [character(len=60) :: 'USE_IDEAL_AGE_TRACER = True', &
                 'AGE_IC_FILE = "tracer_ic.nc"', &
                 'USE_OIL_TRACER = True', 'OIL_IC_FILE = "tracer_ic.nc"', 'OIL_SOURCE_LONGITUDE = 150.0', &
                 'OIL_SOURCE_LATITUDE = 0.0', 'OIL_SOURCE_LAYER = 2, 3, 0, 0', 'USE_DOME_TRACER = True', &
                 'DOME_TRACER_IC_FILE = "tracer_ic.nc"', 'USE_RGC_TRACER = True', &
                 'RGC_TRACER_IC_FILE = "tracer_ic.nc"', &
                 'USE_DYED_OBC_TRACER = True', 'NUM_DYED_TRACERS = 1', 'dyed_obc_TRACER_IC_FILE = "tracer_ic.nc"'])
  call check_ic(error, p, "age", 1)
  call check_ic(error, p, "oil_01", 2)
  call check_ic(error, p, "oil_02", 3)
  do n=1,11
    call check_ic(error, p, "tr_D"//trim(int_str(n)), 3 + n)
  enddo
  call check_ic(error, p, "tr_RGC1", 15)
  call check_ic(error, p, "dye_01", 16)
  call pkg_end(p)

  call pkg_setup(p, "pkg_ic_files2", [character(len=60) :: 'USE_USER_TRACER_EXAMPLE = True', &
                 'TRACER_EXAMPLE_IC_FILE = "tracer_ic.nc"', 'USE_ISOMIP_TRACER = True', &
                 'ISOMIP_TRACER_IC_FILE = "tracer_ic.nc"'])
  call check_ic(error, p, "tr1", 17)
  call check_ic(error, p, "tr_D1", 4)
  call pkg_end(p)
end subroutine test_IC_files

!> A string for a small positive integer
function int_str(n) result(str)
  integer, intent(in) :: n !< The integer
  character(len=:), allocatable :: str !< The integer as text
  character(len=12) :: buf ! A buffer for the digits

  write(buf, '(I0)') n
  str = trim(buf)
end function int_str

!> The tracers of the example, DOME and RGC packages that are meant to be restored by a sponge register with it, and
!! the sponge restores each to the target of its package.  With a sponge that covers the whole domain and
!! restores a tracer with the inverse of a day, over a time step of a day, and with the layers at the heights that
!! the sponge restores to, so that the thicknesses are left alone, the tracer is changed to the mean of the tracer and
!! the target.  The target of the example tracer is one in the layers below the middle layer, in the columns that are
!! north of the middle of the domain, and zero elsewhere, the target of the DOME tracer is zero, and the target of
!! the RGC tracer is zero in the sponge, which here is the whole domain.  LENSPONGE is the width of the domain: the RGC
!! package only sets the target within LENSPONGE of the eastern edge and leaves it undefined elsewhere, so a sponge
!! that extends further west would restore the tracer to whatever is in memory there (#365).
subroutine test_sponge(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  type(thermo_var_ptrs) :: tv ! The thermodynamic variables, which the sponge does not use here
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! A tracer and its expected value [kg kg-1]
  real, allocatable :: h(:,:,:), ea(:,:,:), eb(:,:,:) ! The thicknesses and entrainments [H ~> m or kg m-2]
  integer :: i, j, k

  call pkg_setup(p, "pkg_sponge", [character(len=60) :: 'SPONGE = True', 'USE_USER_TRACER_EXAMPLE = True', &
                 'USE_DOME_TRACER = True', 'USE_RGC_TRACER = True', 'LENSPONGE = 400.0'], sponge_rate=1.0/86400.0)
  allocate(h, mold=p%h) ; allocate(ea, mold=p%h) ; allocate(eb, mold=p%h)
  h(:,:,:) = p%h(:,:,:) ; ea(:,:,:) = 0.0 ; eb(:,:,:) = 0.0

  allocate(tr(p%fx%G%isd:p%fx%G%ied,p%fx%G%jsd:p%fx%G%jed,p%fx%GV%ke), source=0.4)
  call pkg_put(p, "tr1", tr)
  tr(:,:,:) = 0.6 ; call pkg_put(p, "tr_D1", tr)
  tr(:,:,:) = 0.8 ; call pkg_put(p, "tr_RGC1", tr)
  call apply_sponge(h, tv, p%dt, p%fx%G, p%fx%GV, p%fx%US, ea, eb, p%sponge)
  call pkg_check(error, p, h, p%h, more="the thicknesses are not changed by a sponge at rest", thr=1.0e-12)

  allocate(expected, mold=tr)
  do k=1,p%fx%GV%ke ; do j=p%fx%G%jsd,p%fx%G%jed ; do i=p%fx%G%isd,p%fx%G%ied
    expected(i,j,k) = 0.2
    if ((p%fx%G%geoLatT(i,j) > 0.5*p%fx%G%len_lat + p%fx%G%south_lat) .and. (k > p%fx%GV%ke/2)) &
      expected(i,j,k) = 0.7
  enddo ; enddo ; enddo
  call pkg_check(error, p, pkg_get(p, "tr1"), expected, more="the example tracer is restored toward its target", &
                 thr=1.0e-12)
  call check(error, any(abs(expected(p%fx%G%isc:p%fx%G%iec,p%fx%G%jsc:p%fx%G%jec,:) - 0.7) < 1.0e-12), .true., &
             more="the target is nonzero somewhere in the domain")
  expected(:,:,:) = 0.3
  call pkg_check(error, p, pkg_get(p, "tr_D1"), expected, more="the DOME tracer is restored toward zero", thr=1.0e-12)
  expected(:,:,:) = 0.4
  call pkg_check(error, p, pkg_get(p, "tr_RGC1"), expected, more="the RGC tracer is restored toward zero", thr=1.0e-12)
  call pkg_end(p)
end subroutine test_sponge

!> Write the atmospheric mole fractions of the CFCs, in parts per trillion, to a file with the time axis that the
!! tracer package reads, with two records, 36500 days apart, of the values in cfc_atm_t0 and cfc_atm_t1: at the
!! first the values of CFC11 are 2 in the north and 1 in the south, and those of CFC12 are 4 and 3, and all of them
!! change linearly in time, at different rates.
subroutine write_cfc_file(filename)
  character(len=*), intent(in) :: filename !< The name of the file
  integer :: ncid, dim_t, var_t, var_f(4), n ! NetCDF identifiers and an index
  character(len=8), parameter :: names(4) = [character(len=8) :: "cfc11_nh", "cfc11_sh", "cfc12_nh", "cfc12_sh"]

  call nc_check(nf90_create(filename, NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "time", NF90_UNLIMITED, dim_t))
  call nc_check(nf90_def_var(ncid, "time", NF90_DOUBLE, [dim_t], var_t))
  call nc_check(nf90_put_att(ncid, var_t, "cartesian_axis", "T"))
  call nc_check(nf90_put_att(ncid, var_t, "units", "days since 0001-01-01 00:00:00"))
  call nc_check(nf90_put_att(ncid, var_t, "calendar", "gregorian"))
  do n=1,4
    call nc_check(nf90_def_var(ncid, trim(names(n)), NF90_DOUBLE, [dim_t], var_f(n)))
  enddo
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_t, [0.0, 36500.0]))
  do n=1,4
    call nc_check(nf90_put_var(ncid, var_f(n), [cfc_atm_t0(n), cfc_atm_t1(n)]))
  enddo
  call nc_check(nf90_close(ncid))
end subroutine write_cfc_file

!> Stop with a message if a netCDF call has failed
subroutine nc_check(status)
  integer, intent(in) :: status !< The status that a netCDF call returned

  if (status /= NF90_NOERR) &
    call MOM_error(FATAL, "MOM_tracer_packages_tests: netCDF error: "//trim(nf90_strerror(status)))
end subroutine nc_check

!> The CFC tracers start at their initial values.  The forcing sets the flux of each CFC at the surface, which is
!! the piston velocity times the difference between the concentration that is in equilibrium with the atmosphere and
!! the concentration at the surface, times the density (cfc_exchange).  The surface state and the forcing differ
!! between the columns (cfc_forcing).  The atmospheric mole fractions are those of the file at 0051-01-01, as
!! CFC_BC_DATA_YEAR = 2050 is 50 years after CFC_BC_MODEL_YEAR = 2000: that is 18262 of the 36500 days between its
!! two records.  A step adds the flux, times the time step, to the integral of the concentration over a column;
!! that is what is checked, for both CFCs in every column, against the flux that is worked out from the solubility
!! and the Schmidt number, which are tested on their own elsewhere.  When the surface concentration is the
!! equilibrium concentration the flux vanishes, and when it is half of it the flux is half of the flux with no CFC.
subroutine test_CFC_cap(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(pkg_type), target :: p
  real, allocatable :: tr(:,:,:), expected(:,:,:) ! A tracer and its expected value [mol kg-1]
  real, allocatable :: before(:,:,:,:) ! The CFCs before a step [mol kg-1]
  real :: values(5) ! The stocks [mol kg-1 kg]
  character(len=40) :: names(5), units(5) ! The names and units of the stocks
  real :: kw ! The piston velocity [m s-1]
  real :: ceq ! The concentration in equilibrium with the atmosphere [mol kg-1]
  real :: flux ! The flux of a CFC into the ocean [mol m-2 s-1]
  real :: dinv ! The change in the integral of the concentration over a column [H mol kg-1]
  real :: rho0 ! The mean density of the ocean [kg m-3]
  real :: zdata(4,3,4,2) ! The concentrations of the CFCs in a file in depth space [mol kg-1]
  integer :: i, j, m, n, pass

  call cfc_file_setup("cfc_atm.nc")
  call pkg_setup(p, "pkg_CFC", [character(len=60) :: 'USE_CFC_CAP = True', 'CFC_BC_FILE = "cfc_atm.nc"', &
                 'CFC11_IC_VAL = 2.0e-12', 'CFC12_IC_VAL = 3.0e-12', 'CFC_BC_DATA_YEAR = 2050'])
  call check_grid(error, p)
  call check(error, p%tr_Reg%ntr, 2, more="two CFC tracers are registered")
  tr = pkg_get(p, "CFC_11")
  allocate(expected, mold=tr) ; expected(:,:,:) = 2.0e-12
  call pkg_check(error, p, tr, expected, more="CFC11 starts at its initial value", thr=1.0e-25)
  tr = pkg_get(p, "CFC_12") ; expected(:,:,:) = 3.0e-12
  call pkg_check(error, p, tr, expected, more="CFC12 starts at its initial value", thr=1.0e-25)

  call cfc_forcing(p)
  rho0 = p%fx%GV%Rho0*p%fx%US%R_to_kg_m3
  allocate(before(p%fx%G%isd:p%fx%G%ied,p%fx%G%jsd:p%fx%G%jed,p%fx%GV%ke,2))
  do pass=1,3
    do m=1,2
      tr = pkg_get(p, trim(cfc_names(m)))
      do j=p%fx%G%jsc,p%fx%G%jec ; do i=p%fx%G%isc,p%fx%G%iec
        call cfc_exchange(p, m, i, j, frac_2050, kw, ceq)
        tr(i,j,:) = 0.0
        if (pass == 2) tr(i,j,:) = ceq
        if (pass == 3) tr(i,j,:) = 0.5*ceq
      enddo ; enddo
      call pkg_put(p, trim(cfc_names(m)), tr)
      before(:,:,:,m) = tr(:,:,:)
    enddo
    call pkg_forcing(p)
    call pkg_step(p, evap=(pass==3))
    do m=1,2
      tr = pkg_get(p, trim(cfc_names(m)))
      do j=p%fx%G%jsc,p%fx%G%jec ; do i=p%fx%G%isc,p%fx%G%iec
        call cfc_exchange(p, m, i, j, frac_2050, kw, ceq)
        flux = kw * (ceq - before(i,j,1,m)) * rho0
        dinv = sum(p%h(i,j,:)*(tr(i,j,:) - before(i,j,:,m)))
        call check_real(error, dinv, p%dt*(flux*p%fx%US%kg_m2s_to_RZ_T)*p%fx%GV%RZ_to_H, &
                        more="the change of "//trim(cfc_names(m))//" in a column is the flux times the time step", &
                        thr=1.0e-9*abs(p%dt*(kw*ceq*rho0*p%fx%US%kg_m2s_to_RZ_T)*p%fx%GV%RZ_to_H))
      enddo ; enddo
    enddo
  enddo

  call pkg_stocks(p, values, names, units, n)
  call check(error, n, 2, more="two CFC stocks")
  call check(error, trim(names(2)), "CFC_12", more="name of the second stock")
  call check(error, trim(units(1)), "mol kg-1 kg", more="units of the stocks")
  call check_real(error, values(1), pkg_inventory(p, pkg_get(p, "CFC_11")), more="the stock of CFC11", rel=.true., &
                  thr=1.0e-10)
  call check_real(error, values(2), pkg_inventory(p, pkg_get(p, "CFC_12")), more="the stock of CFC12", rel=.true., &
                  thr=1.0e-10)
  call write_ic_file("cfc_ic.nc", [character(len=16) :: "CFC_11", "CFC_12"], p%fx%G%ieg-p%fx%G%isg+1, &
                     p%fx%G%jeg-p%fx%G%jsg+1, p%fx%GV%ke)
  call pkg_end(p)

  ! The initial concentrations are read from a file when it is given
  call pkg_setup(p, "pkg_CFC_ic", [character(len=60) :: 'USE_CFC_CAP = True', 'CFC_BC_FILE = "cfc_atm.nc"', &
                 'CFC_IC_FILE = "cfc_ic.nc"'])
  call check_ic(error, p, "CFC_11", 1)
  call check_ic(error, p, "CFC_12", 2)
  call pkg_end(p)

  ! The initial concentrations are read from a file in depth space and regridded to the layers
  zdata(:,:,:,1) = 2.0e-6 ; zdata(:,:,:,2) = 3.0e-6
  call remove_file("cfc_zic.nc")
  call write_lonlatz_file("cfc_zic.nc", [50., 150., 250., 350.], [-100., 0., 100.], [0., 500., 1000., 1500.], &
                          [character(len=8) :: "CFC_11", "CFC_12"], zdata, -1.0e34)
  call pkg_setup(p, "pkg_CFC_zic", [character(len=60) :: 'USE_CFC_CAP = True', 'CFC_BC_FILE = "cfc_atm.nc"', &
                 'CFC_IC_FILE = "cfc_zic.nc"', 'CFC_IC_FILE_IS_Z = True'])
  tr = pkg_get(p, "CFC_11") ; if (allocated(expected)) deallocate(expected)
  allocate(expected, mold=tr)
  expected(:,:,:) = 2.0e-6
  call pkg_check(error, p, tr, expected, more="CFC_11 is read from a file in depth space", thr=1.0e-18)
  expected(:,:,:) = 3.0e-6
  call pkg_check(error, p, pkg_get(p, "CFC_12"), expected, more="CFC_12 is read from a file in depth space", &
                 thr=1.0e-18)
  call pkg_end(p)
  call remove_file("cfc_zic.nc")

  ! With debugging the surface fluxes are also written as checksums, and asking for one stock by its index gives none
  ! because this package has no stock to select.  The concentrations start at zero, and without CFC_BC_DATA_YEAR the
  ! atmospheric values are those of the first record of the file.
  call pkg_setup(p, "pkg_CFC_dbg", [character(len=60) :: 'USE_CFC_CAP = True', 'CFC_BC_FILE = "cfc_atm.nc"', &
                 'DEBUG = True', 'CFC11_IC_VAL = 0.0', 'CFC12_IC_VAL = 0.0'])
  call cfc_forcing(p)
  call pkg_stocks(p, values, names, units, n, stock_index=1)
  call check(error, n, 0, more="the CFC package has no stock to select by its index")
  call pkg_forcing(p)
  call pkg_step(p)
  rho0 = p%fx%GV%Rho0*p%fx%US%R_to_kg_m3
  do m=1,2
    tr = pkg_get(p, trim(cfc_names(m)))
    do j=p%fx%G%jsc,p%fx%G%jec ; do i=p%fx%G%isc,p%fx%G%iec
      call cfc_exchange(p, m, i, j, 0.0, kw, ceq)
      dinv = sum(p%h(i,j,:)*tr(i,j,:))
      call check_real(error, dinv, p%dt*(kw*ceq*rho0*p%fx%US%kg_m2s_to_RZ_T)*p%fx%GV%RZ_to_H, &
                      more="the change of "//trim(cfc_names(m))//" in a column with debugging is the flux times "// &
                      "the time step", thr=1.0e-9*abs(p%dt*(kw*ceq*rho0*p%fx%US%kg_m2s_to_RZ_T)*p%fx%GV%RZ_to_H))
    enddo ; enddo
  enddo
  call pkg_end(p)
end subroutine test_CFC_cap

end module MOM_tracer_packages_tests
