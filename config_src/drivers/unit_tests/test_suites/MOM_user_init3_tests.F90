! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the initial conditions of the Rossby front, baroclinic zone, circle OBC, soliton, adjustment, SCM
!! CVMix, BFB, RGC and "user" configurations in src/user.
!!
!! The grid of these tests is 400 x 300 km, with cell centers at x = -150, -50, 50 and 150 km and y = -100, 0 and
!! 100 km (set by the drivers), and 5 layers over a flat depth of 1000 m.  Expected values are in MKS units, so that
!! when the tests are run with dimensional rescaling they check the unit conversions.  They are derived from the
!! formulas that document each configuration, which are written out in the comments of each test.  Most tests use
!! layers whose thicknesses vary with i, j and k, and columns with depths between 0 and 1000 m, so that a routine
!! that uses the thickness of another layer or column, or the maximum depth in place of the local one, is noticed.
!! Tests that change the shared grid (its axes, Coriolis parameter, masks or layer densities) restore it afterward.
!!
!! Known problems that the tests leave out, so that they do not pin them:
!!  - The Rossby front temperature and Boussinesq velocity use layer centers one layer too deep (#54).
!!  - The soliton meridional velocity is zero (#56).
!!  - The adjustment front, and by reading the soliton and the RGC sponge, are placed relative to axes that start
!!    at zero (#392, similar to #378); these tests use axes that start at zero, and
!!    collect_adjustment_origin_tests checks the intended position on the shifted axes.
!!  - The asymmetric meander of the adjustment front uses different scales for the thickness and T/S (#150).
!!  - SCM_L1_TEMP and SCM_L1_SALT are not used (#393), checked by collect_scm_upper_tests.
!!  - Questions: whether the circle OBC disk should change the total depth (#394), and whether
!!    the adjustment temperature should be centered on the reference salinity (#395).
!!  - RGC_TNUDG and ISOMIP_TNUDG default to 0, which divides by zero (#396); the tests set them.
module MOM_user_init3_tests

use MOM_ALE_sponge, only : ALE_sponge_CS
use MOM_EOS, only : EOS_type, EOS_init
use ISOMIP_initialization, only : ISOMIP_initialize_sponges
use MOM_grid, only : ocean_grid_type
use MOM_io, only : create_MOM_file, MOM_write_field, MOM_field, MOM_infra_file, vardesc, var_desc, SINGLE_FILE
use MOM_open_boundary, only : ocean_OBC_type
use MOM_sponge, only : sponge_CS
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real
use MOM_tracer_registry, only : tracer_registry_type
use MOM_variables, only : thermo_var_ptrs
use MOM_verticalGrid, only : verticalGrid_type
use testdrive, only : error_type, new_unittest, unittest_type

use adjustment_initialization, only : adjustment_initialize_thickness, adjustment_initialize_temperature_salinity
use baroclinic_zone_initialization, only : baroclinic_zone_init_temperature_salinity
use BFB_initialization, only : BFB_set_coord, BFB_initialize_sponges_southonly
use circle_obcs_initialization, only : circle_obcs_initialize_thickness
use RGC_initialization, only : RGC_initialize_sponges
use Rossby_front_2d_initialization, only : Rossby_front_initialize_thickness
use Rossby_front_2d_initialization, only : Rossby_front_initialize_temperature_salinity
use Rossby_front_2d_initialization, only : Rossby_front_initialize_velocity
use SCM_CVMix_tests, only : SCM_CVMix_tests_TS_init
use soliton_initialization, only : soliton_initialize_thickness, soliton_initialize_velocity
use user_initialization, only : USER_set_OBC_data

implicit none ; private

public :: collect_tests, collect_adjustment_origin_tests, collect_scm_upper_tests

real, parameter :: pi = 4.0*atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: unset = -7.0e20 !< A value that the routines should overwrite in every compute-domain point [A]

character(len=60), parameter :: eos_params(4) = [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8'] !< The parameters of the linear equation of state

!> The bottom depths of the columns of the tests with varying depths, by global i and j index [m]
real, parameter :: depth_tab(4,3) = reshape([1000.0, 800.0, 0.0, 650.0,  300.0, 1000.0, 900.0, 50.0, &
                                             1000.0, 450.0, 700.0, 1000.0], [4,3])

contains

!> Collect the tests
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("Rossby front thicknesses compensate the mixed layer pressure", test_rossby_thickness), &
    new_unittest("Rossby front temperature is linear below the mixed layer", test_rossby_ts), &
    new_unittest("Rossby front velocity is in thermal wind balance", test_rossby_velocity), &
    new_unittest("baroclinic zone temperature and salinity", test_bcz), &
    new_unittest("circle OBC thickness has a cosine-bell anomaly", test_circle_obcs), &
    new_unittest("soliton thickness and velocity", test_soliton), &
    new_unittest("adjustment thicknesses and fields in z* and sigma coordinates", test_adjustment_zstar), &
    new_unittest("adjustment interfaces follow the layer densities", test_adjustment_layer), &
    new_unittest("SCM CVMix temperature and salinity profiles", test_scm_ts), &
    new_unittest("BFB layer densities and reduced gravities", test_bfb_coord), &
    new_unittest("BFB southern sponge", test_bfb_sponge), &
    new_unittest("RGC sponge in ALE and layer modes", test_rgc_sponge), &
    new_unittest("ISOMIP sponge in ALE and layer modes", test_isomip_sponge), &
    new_unittest("user open boundary data routine changes nothing", test_user_obc) ]
end subroutine collect_tests

!> Collect the test of the position of the adjustment front on axes that do not start at zero.  This test checks
!! the intended results and is expected to fail until #392 is fixed.
subroutine collect_adjustment_origin_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("adjustment front is centered in the domain (known bug)", test_adjustment_origin) ]
end subroutine collect_adjustment_origin_tests

!> Collect the test of the upper layer temperature and salinity of the SCM CVMix case.  This test checks the
!! intended results and is expected to fail until #393 is fixed.
subroutine collect_scm_upper_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("SCM CVMix upper layer uses SCM_L1_TEMP and SCM_L1_SALT (known bug)", test_scm_upper) ]
end subroutine collect_scm_upper_tests

!> Allocate a 3-d array on the data domain of the grid and fill it with a value
subroutine alloc3(G, GV, a, val)
  type(ocean_grid_type),    intent(in)  :: G  !< The grid
  type(verticalGrid_type),  intent(in)  :: GV !< The vertical grid
  real, allocatable,        intent(out) :: a(:,:,:) !< The array [A]
  real,                     intent(in)  :: val !< The value [A]

  allocate(a(G%isd:G%ied, G%jsd:G%jed, GV%ke), source=val)
end subroutine alloc3

!> Allocate a 2-d array on the data domain of the grid and fill it with a value
subroutine alloc2(G, a, val)
  type(ocean_grid_type),    intent(in)  :: G  !< The grid
  real, allocatable,        intent(out) :: a(:,:) !< The array [A]
  real,                     intent(in)  :: val !< The value [A]

  allocate(a(G%isd:G%ied, G%jsd:G%jed), source=val)
end subroutine alloc2

!> Check that the compute-domain values of a 3-d field are all unchanged from the unset value
logical function untouched(a, G, nz)
  type(ocean_grid_type), intent(in) :: G  !< The grid
  integer,               intent(in) :: nz !< The number of layers
  real, dimension(G%isd:G%ied,G%jsd:G%jed,nz), &
                         intent(in) :: a  !< The field [A]

  untouched = all(a(G%isc:G%iec,G%jsc:G%jec,:) == unset)
end function untouched

!> Check one value of a field against an expected value in MKS units, with a tolerance relative to the larger of the
!! expected value and a typical magnitude, 1 by default
subroutine check_pt(error, val, want, tol, label, scale)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real,             intent(in) :: val   !< The value in MKS units [a]
  real,             intent(in) :: want  !< The expected value in MKS units [a]
  real,             intent(in) :: tol   !< The relative tolerance [nondim]
  character(len=*), intent(in) :: label !< What is being checked, for failure messages
  real,   optional, intent(in) :: scale !< A typical magnitude of the field, which sets the absolute tolerance
                                        !! where the expected value is small, by default 1 [a]
  real :: sc ! The magnitude that the tolerance is relative to, at least [a]

  sc = 1.0 ; if (present(scale)) sc = scale
  call check_real(error, val, want, thr=tol*max(sc, abs(want)), more=label)
end subroutine check_pt

!> The global i-index of a point, counting the compute domain from 1
integer function gi(G, i)
  type(ocean_grid_type), intent(in) :: G !< The grid
  integer,               intent(in) :: i !< A local i-index
  gi = i - G%isc + 1
end function gi

!> The global j-index of a point, counting the compute domain from 1
integer function gj(G, j)
  type(ocean_grid_type), intent(in) :: G !< The grid
  integer,               intent(in) :: j !< A local j-index
  gj = j - G%jsc + 1
end function gj

!> Columns whose depths, from depth_tab, are between 0 and 1000 m, divided into layers whose thicknesses vary with
!! i, j and k and add up to the depth.  Halo columns take the values of the nearest compute-domain column.
subroutine varied_columns(G, nz, hm, dm)
  type(ocean_grid_type), intent(in)  :: G  !< The grid
  integer,               intent(in)  :: nz !< The number of layers
  real,                  intent(out) :: hm(G%isd:G%ied,G%jsd:G%jed,nz) !< The layer thicknesses [m]
  real,                  intent(out) :: dm(G%isd:G%ied,G%jsd:G%jed) !< The column depths [m]
  real :: w(nz), wsum ! The weights of the layers and their sum [nondim]
  integer :: i, j, k, ig, jg

  do j=G%jsd,G%jed ; do i=G%isd,G%ied
    ig = min(max(gi(G, i), 1), 4) ; jg = min(max(gj(G, j), 1), 3)
    dm(i,j) = depth_tab(ig,jg)
    wsum = 0.0
    do k=1,nz ; w(k) = real(1 + modulo(ig + 2*jg + 3*k, 5)) ; wsum = wsum + w(k) ; enddo
    do k=1,nz ; hm(i,j,k) = dm(i,j) * (w(k) / wsum) ; enddo
  enddo ; enddo
end subroutine varied_columns

!> The heights of the middles of the layers of a column above the sea surface, counted up from the bottom [m]
subroutine layer_centers(hm, depth, zc)
  real, intent(in)  :: hm(:) !< The layer thicknesses [m]
  real, intent(in)  :: depth !< The depth of the column [m]
  real, intent(out) :: zc(:) !< The heights of the middles of the layers [m]
  real :: zb ! The height of the bottom of a layer [m]
  integer :: k

  zb = -depth
  do k=size(hm),1,-1
    zc(k) = zb + 0.5*hm(k)
    zb = zb + hm(k)
  enddo
end subroutine layer_centers

!> The thicknesses of the layers of a column whose interfaces are at their target heights, except that no layer is
!! thinner than a minimum thickness, working up from the bottom
subroutine thicknesses_from_targets(e0, depth, dmin, dz)
  real, intent(in)  :: e0(:) !< The target heights of the interfaces, including the surface [m]
  real, intent(in)  :: depth !< The depth of the column [m]
  real, intent(in)  :: dmin  !< The minimum layer thickness [m]
  real, intent(out) :: dz(:) !< The layer thicknesses [m]
  real :: eb ! The height of the interface below a layer [m]
  integer :: k

  eb = -depth
  do k=size(dz),1,-1
    if (e0(k) < eb + dmin) then ; dz(k) = dmin ; else ; dz(k) = e0(k) - eb ; endif
    eb = eb + dz(k)
  enddo
end subroutine thicknesses_from_targets

!> Shift the axes of the shared grid so that they start at zero, as some configurations assume.  The test that calls
!! this takes a copy of the grid with save_shared_grid first and restores it once it is done.
subroutine axes_from_zero(G, lon, lat)
  type(ocean_grid_type), intent(inout) :: G !< The grid
  logical,               intent(in)    :: lon !< If true, shift the x-axis
  logical,               intent(in)    :: lat !< If true, shift the y-axis
  real :: dx ! The shift of an axis [km]

  if (lon) then
    dx = -G%west_lon
    G%geoLonT(:,:) = G%geoLonT(:,:) + dx ; G%geoLonCu(:,:) = G%geoLonCu(:,:) + dx
    G%geoLonCv(:,:) = G%geoLonCv(:,:) + dx ; G%geoLonBu(:,:) = G%geoLonBu(:,:) + dx
    G%west_lon = 0.0
  endif
  if (lat) then
    dx = -G%south_lat
    G%geoLatT(:,:) = G%geoLatT(:,:) + dx ; G%geoLatCu(:,:) = G%geoLatCu(:,:) + dx
    G%geoLatCv(:,:) = G%geoLatCv(:,:) + dx ; G%geoLatBu(:,:) = G%geoLatBu(:,:) + dx
    G%south_lat = 0.0
  endif
end subroutine axes_from_zero

!> Write fields on the model grid to a file.  Every field is on tracer points, with layers or interfaces.
subroutine write_grid_file(fx, filename, names, z_grid, a)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  character(len=*),        intent(in) :: filename !< The name of the file to write
  character(len=*),        intent(in) :: names(:) !< The names of the fields
  character(len=*),        intent(in) :: z_grid !< The vertical axis of each field, in turn: L for layers or i for
                                                 !! interfaces
  real,                    intent(in) :: a(:,:,:,:) !< The fields to write, by name, with an interface
                                                 !! index of up to 6, in units of the file [various]
  ! Local variables
  type(vardesc), allocatable :: vars(:) ! The descriptions of the variables
  type(MOM_field), allocatable :: fields(:) ! The fields in the file
  type(MOM_infra_file) :: io ! The I/O handle of the file
  real, allocatable :: b(:,:,:) ! A copy of one field to write [various]
  logical :: exists ! True if the file exists
  integer :: n, nk, unit

  inquire(file=trim(filename), exist=exists)
  if (exists) then
    open(newunit=unit, file=trim(filename), status='old')
    close(unit, status='delete')
  endif
  allocate(vars(size(names)), fields(size(names)))
  do n=1,size(names)
    vars(n) = var_desc(trim(names(n)), "1", "A field for the unit tests", hor_grid='h', z_grid=z_grid(n:n), &
                       t_grid='1')
  enddo
  call create_MOM_file(io, filename, vars, size(names), fields, SINGLE_FILE, G=fx%G, GV=fx%GV)
  do n=1,size(names)
    nk = fx%GV%ke ; if (z_grid(n:n) == 'i') nk = fx%GV%ke + 1
    b = a(:,:,1:nk,n)
    call MOM_write_field(io, fields(n), fx%G%Domain, b)
  enddo
  call io%close()
end subroutine write_grid_file

!> The mixed layer depth of the Rossby front at a latitude [m].  The mixed layer depth varies as a half sine
!! between 0.25 and 0.75 of the 1000 m depth across the middle half of the domain, and is constant further out.
real function hml_m(G, lat_km)
  type(ocean_grid_type), intent(in) :: G !< The grid
  real,                  intent(in) :: lat_km !< The latitude [km]
  real :: yp ! The position across the front, from -pi/2 to pi/2 [nondim]

  yp = ((lat_km - G%south_lat) / G%len_lat) - 0.5
  yp = pi * max(-0.5, min(0.5, yp / 0.5))
  hml_m = 1000.0 * (0.5 + 0.25*sin(yp))
end function hml_m

!> Columns of 1000 m for the Rossby front, with layer thicknesses that vary with i and k and one vanished layer.
!! With by_row the vanished layer is layer j + 1 in row j, so that it is vanished at the velocity points too, and
!! within the mixed layer at the latitudes of the velocity test; otherwise its index also varies with i.
subroutine rossby_columns(G, nz, hm, by_row)
  type(ocean_grid_type), intent(in)  :: G  !< The grid
  integer,               intent(in)  :: nz !< The number of layers, 5
  real,                  intent(out) :: hm(G%isd:G%ied,G%jsd:G%jed,nz) !< The layer thicknesses [m]
  logical,               intent(in)  :: by_row !< If true, the vanished layer depends only on j
  real :: a(4) ! The thicknesses of the layers that are not vanished [m]
  integer :: i, j, k, m, n, kv, jg

  do j=G%jsd,G%jed ; do i=G%isd,G%ied
    m = modulo(gi(G, i), 3) ; jg = min(max(gj(G, j), 1), 3)
    a = [100.0 + 20.0*m, 300.0 - 20.0*m, 250.0 + 10.0*m, 350.0 - 10.0*m]
    kv = jg + 1 ; if (.not.by_row) kv = 1 + modulo(gi(G, i) + 2*jg, 5)
    n = 0
    do k=1,nz
      if (k == kv) then
        hm(i,j,k) = 0.0
      else
        n = n + 1 ; hm(i,j,k) = a(n)
      endif
    enddo
  enddo ; enddo
end subroutine rossby_columns

!> In a Boussinesq model the free surface of the Rossby front is displaced by eta = -(alpha / 2) Tz Dml^2 so that the
!! pressure at the bottom does not depend on the mixed layer depth, where alpha = 0.2 / rho0 is the density
!! derivative with respect to temperature divided by the reference density and Tz = T_range / D is the stratification;
!! the layers share the resulting column depth D + eta equally.  Without the Boussinesq approximation the columns
!! all have the same mass, so the layers are all D / 5 thick.  The layer and z* coordinates give the same answers.
subroutine test_rossby_thickness(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [H ~> m or kg m-2]
  real :: eta, dml, rho0, want ! The surface displacement [m], mixed layer depth [m], density [kg m-3], thickness [m]
  integer :: i, j, k, n
  character(len=60) :: coord

  do n=1,2
    coord = 'REGRIDDING_COORDINATE_MODE = "ZSTAR"' ; if (n==2) coord = 'REGRIDDING_COORDINATE_MODE = "LAYER"'
    call test_fixture_init(fx, "user_init3_rossby_h", ([character(len=60) :: 'T_RANGE = 20.0', coord]))
    call alloc3(fx%G, fx%GV, h, unset)
    call Rossby_front_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .true.)
    call check(error, untouched(h, fx%G, fx%GV%ke), more="Rossby front: just_read leaves the thicknesses alone")
    call Rossby_front_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .false.)
    rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      dml = hml_m(fx%G, fx%G%geoLatT(i,j))
      eta = -(0.2/rho0) * (20.0/1000.0) * 0.5 * dml**2
      do k=1,5
        want = 200.0 + eta/5.0
        if (.not.fx%GV%Boussinesq) want = 200.0
        call check_pt(error, h(i,j,k)*fx%GV%H_to_m, want, 1.0e-12, &
                      "Rossby front: layer thickness [m]", scale=200.0)
      enddo
    enddo ; enddo
    call test_fixture_end(fx)
  enddo
end subroutine test_rossby_thickness

!> The temperature of the Rossby front is T_ref + (T_range / D) min(z, -Dml), with z the height of the middle of
!! the layer, so that it is uniform, with the value at the base of the mixed layer, in the mixed layer and linear
!! below it, with a gradient T_range / D.  The salinity is the reference salinity.  The routine places the middle of
!! each layer one layer thickness too deep (#54), so the temperatures are only checked where this makes no
!! difference: in the layers that are in the mixed layer either way, and in vanished layers.  The layers are 200 m
!! thick in a first case, in which adjacent layers below the mixed layer (with their middles at the right depths)
!! differ by T_range h / D = 4 degC, and in the second case their thicknesses vary, with a vanished layer in each
!! column at a depth that varies, and the rows at latitudes inside the front.
subroutine test_rossby_ts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: copy ! The saved grids
  real, allocatable :: h(:,:,:) ! Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: hm(:,:,:) ! Layer thicknesses [m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real :: dml ! The mixed layer depth [m]
  real :: ztop, zc(5) ! The height of the top of a layer and of the middles of the layers [m]
  real :: t_ok, t_bug ! The temperature with the middle of a layer at its right depth or one layer deeper [degC]
  integer :: i, j, k, n, n_checked, n_deep
  real, parameter :: lat_rows(3) = [-60.0, 10.0, 50.0] ! Latitudes inside the front [km]

  n_checked = 0 ; n_deep = 0
  do n=1,2
    call test_fixture_init(fx, "user_init3_rossby_ts", [character(len=60) :: 'T_RANGE = 20.0', 'T_REF = 10.0', &
                           'S_REF = 34.0'])
    call save_shared_grid(fx, copy)
    allocate(hm(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=200.0)
    if (n == 2) then
      do j=fx%G%jsc,fx%G%jec ; fx%G%geoLatT(:,j) = lat_rows(gj(fx%G, j)) ; enddo
      call rossby_columns(fx%G, 5, hm, .false.)
    endif
    allocate(h, source=hm*fx%GV%m_to_H)
    call alloc3(fx%G, fx%GV, T, unset) ; call alloc3(fx%G, fx%GV, S, unset)
    call Rossby_front_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .true.)
    call check(error, untouched(T, fx%G, fx%GV%ke), more="Rossby front: just_read leaves T alone")
    call Rossby_front_initialize_temperature_salinity(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      dml = hml_m(fx%G, fx%G%geoLatT(i,j))
      ztop = 0.0
      do k=1,5
        zc(k) = ztop - 0.5*hm(i,j,k) ; ztop = ztop - hm(i,j,k)
        call check_pt(error, S(i,j,k)*fx%US%S_to_ppt, 34.0, 1.0e-12, "Rossby front: salinity [ppt]")
        t_ok = 10.0 + (20.0/1000.0) * min(zc(k), -dml)
        t_bug = 10.0 + (20.0/1000.0) * min(zc(k) - hm(i,j,k), -dml)
        if (t_ok == t_bug) then
          call check_pt(error, T(i,j,k)*fx%US%C_to_degC, t_ok, 1.0e-12, &
                        "Rossby front: temperature [degC]", scale=10.0)
          n_checked = n_checked + 1
          if (zc(k) < -dml) n_deep = n_deep + 1
        endif
        ! With uniform layers the misplaced middles (#54) keep the temperature from increasing downward.
        if ((n == 1) .and. (k > 1)) call check(error, T(i,j,k-1) >= T(i,j,k), &
                                               more="Rossby front: the temperature does not increase downward")
      enddo
      if ((n == 1) .and. (zc(4) < -dml)) &
        call check_pt(error, (T(i,j,4) - T(i,j,5))*fx%US%C_to_degC, 4.0, 1.0e-12, &
                      "Rossby front: the temperature falls by T_range h / D per layer below the mixed layer [degC]")
    enddo ; enddo
    deallocate(h, hm, T, S)
    call restore_shared_grid(fx, copy)
    call test_fixture_end(fx)
  enddo
  call check(error, (n_checked > 25) .and. (n_deep > 1), &
             more="Rossby front: temperatures were checked in and below the mixed layer")
end subroutine test_rossby_ts

!> The expected zonal velocity of the Rossby front in the middle of layer k [m s-1].  The thermal wind shear is
!! (g / f) (dT/dy) (drho/dT) / rho0 per unit height in the Boussinesq case, and (g / f) (dT/dy) (drho/dT) / rho^2 per
!! unit mass per unit area without the Boussinesq approximation, where rho is the density of the layer at its
!! temperature, and it only acts within the mixed layer.  The velocity is zero at the bottom and is the integral of
!! the shear up to the middle of the layer.
real function rossby_u_want(hm, k, dml, ty, f, g, bous, rho_conv, t_ref, t_range, s_ref, r00, drdt, drds)
  real,    intent(in) :: hm(:)    !< The layer thicknesses, which add up to 1000 m [m]
  integer, intent(in) :: k        !< The layer
  real,    intent(in) :: dml      !< The mixed layer depth [m]
  real,    intent(in) :: ty       !< The meridional temperature gradient in the mixed layer [degC m-1]
  real,    intent(in) :: f        !< The Coriolis parameter [s-1]
  real,    intent(in) :: g        !< The gravitational acceleration [m s-2]
  logical, intent(in) :: bous     !< True for the Boussinesq case
  real,    intent(in) :: rho_conv !< The Boussinesq reference density, or without the Boussinesq approximation the
                                  !! density that converts thicknesses into masses [kg m-3]
  real,    intent(in) :: t_ref    !< The reference temperature [degC]
  real,    intent(in) :: t_range  !< The temperature range [degC]
  real,    intent(in) :: s_ref    !< The reference salinity [ppt]
  real,    intent(in) :: r00      !< The density at T = 0 and S = 0 [kg m-3]
  real,    intent(in) :: drdt     !< The density derivative with temperature [kg m-3 degC-1]
  real,    intent(in) :: drds     !< The density derivative with salinity [kg m-3 ppt-1]
  real :: zb, top ! The heights of the bottom of a layer and of the top of the part that is integrated [m]
  real :: tm, rho ! The temperature [degC] and density [kg m-3] of a layer
  real :: shear ! The shear per unit height of a layer [s-1]
  integer :: m

  rossby_u_want = 0.0
  zb = -1000.0
  do m=size(hm),k,-1
    if (bous) then
      shear = (g / f) * ty * drdt / rho_conv
    else
      tm = t_ref + (t_range / 1000.0) * min(zb + 0.5*hm(m), -dml)
      rho = r00 + (drds*s_ref + drdt*tm)
      shear = (g / f) * ty * rho_conv * drdt / rho**2
    endif
    top = zb + hm(m) ; if (m == k) top = zb + 0.5*hm(m)
    rossby_u_want = rossby_u_want + shear * max(0.0, top - max(zb, -dml))
    zb = zb + hm(m)
  enddo
end function rossby_u_want

!> The velocity of the Rossby front is zero at the bottom and increases upward within the mixed layer with the
!! thermal wind shear f du/dz = (g / rho0) drho/dy, where drho/dy = (drho/dT) dT/dy and dT/dy = -(T_range / D) dDml/dy
!! is the meridional temperature gradient in the mixed layer.  Without the Boussinesq approximation the shear is
!! integrated upward in mass, with the density of each layer at its temperature.  The Coriolis parameter varies with
!! I and J, the rows are moved to latitudes inside the front, the layer thicknesses vary with i and k, and every
!! velocity point is checked, including those on the western and eastern edges.  The mixed layer depth gradient is
!! also checked against a centered difference of the mixed layer depth.  In the Boussinesq case the routine places
!! the middle of each layer one layer thickness too deep (#54), so the velocities are only checked where this makes
!! no difference: below the mixed layer and in a layer that is vanished in each row, within the mixed layer.
subroutine test_rossby_velocity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: copy ! The saved grids
  real, allocatable :: h(:,:,:) ! Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: hm(:,:,:) ! Layer thicknesses [m]
  real, allocatable :: u(:,:,:), v(:,:,:) ! The velocities [L T-1 ~> m s-1]
  real :: f_mks, g_mks, rho_conv ! The Coriolis parameter [s-1], gravity [m s-2] and the density that converts
                                 ! thicknesses to masses or the Boussinesq reference density [kg m-3]
  real :: dml, dhdy, ty, ty_fd ! The mixed layer depth [m], its gradient [m m-1], the temperature gradient and
                               ! its finite difference [degC m-1]
  real :: ha(5), zc ! The thicknesses at a velocity point and the height of the middle of a layer [m]
  real :: want ! The expected velocity [m s-1]
  integer :: i, j, k, n_nonzero
  real, parameter :: lat_rows(3) = [-60.0, 10.0, 50.0] ! Latitudes inside the front [km]

  call test_fixture_init(fx, "user_init3_rossby_u", [character(len=60) :: 'T_RANGE = 20.0', 'T_REF = 10.0', &
                         'S_REF = 33.0', 'RHO_T0_S0 = 1010.0', 'DRHO_DT = -0.25', 'DRHO_DS = 0.7'])
  call save_shared_grid(fx, copy)
  do J=fx%G%JsdB,fx%G%JedB ; do I=fx%G%IsdB,fx%G%IedB
    fx%G%CoriolisBu(I,J) = 1.0e-4 * (1.0 + 0.05*real(J - fx%G%JscB) + 0.02*real(I - fx%G%IscB)) * fx%US%T_to_s
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec ; fx%G%geoLatCu(:,j) = lat_rows(gj(fx%G, j)) ; enddo
  g_mks = fx%GV%g_Earth * fx%US%L_T_to_m_s**2 * fx%US%m_to_Z
  rho_conv = fx%GV%Rho0 * fx%US%R_to_kg_m3
  if (.not.fx%GV%Boussinesq) rho_conv = fx%GV%H_to_kg_m2 * fx%GV%m_to_H
  allocate(hm(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5))
  call rossby_columns(fx%G, 5, hm, .true.)
  allocate(h, source=hm*fx%GV%m_to_H)
  allocate(u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, 5), source=unset)
  allocate(v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, 5), source=unset)
  call Rossby_front_initialize_velocity(u, v, h, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, all(u(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,:) == unset), &
             more="Rossby front: just_read leaves u alone")
  call Rossby_front_initialize_velocity(u, v, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  call check(error, all(v(fx%G%isc:fx%G%iec,fx%G%JscB:fx%G%JecB,:) == 0.0), more="Rossby front: v is zero")
  n_nonzero = 0
  do j=fx%G%jsc,fx%G%jec ; do I=fx%G%IscB,fx%G%IecB
    dml = hml_m(fx%G, fx%G%geoLatCu(I,j))
    dhdy = 0.25*1000.0 * (pi / (0.5 * 1000.0*fx%G%len_lat)) * &
           cos(pi * max(-0.5, min(0.5, (((fx%G%geoLatCu(I,j) - fx%G%south_lat)/fx%G%len_lat) - 0.5) / 0.5)))
    ty = -(20.0/1000.0) * dhdy
    ty_fd = -(20.0/1000.0) * (hml_m(fx%G, fx%G%geoLatCu(I,j) + 1.0e-3) - hml_m(fx%G, fx%G%geoLatCu(I,j) - 1.0e-3)) / 2.0
    ! The latitudes differ by 2e-3 km, which is 2 m, so the difference is divided by 2 for the gradient per m.
    call check_pt(error, ty_fd, ty, 1.0e-6, &
                  "Rossby front: the analytic mixed layer gradient matches a centered difference [degC m-1]", &
                  scale=1.0e-12)
    f_mks = 0.5 * (fx%G%CoriolisBu(I,J) + fx%G%CoriolisBu(I,J-1)) * fx%US%s_to_T
    do k=1,5 ; ha(k) = 0.5 * (hm(i,j,k) + hm(i+1,j,k)) ; enddo
    zc = 0.0
    do k=1,5
      if (k > 1) zc = zc - 0.5*ha(k-1)
      zc = zc - 0.5*ha(k)
      want = rossby_u_want(ha, k, dml, ty, f_mks, g_mks, fx%GV%Boussinesq, rho_conv, 10.0, 20.0, 33.0, 1010.0, &
                           -0.25, 0.7)
      ! In the Boussinesq case the routine uses the height zc - ha(k) for the middle of the layer (#54).
      if (fx%GV%Boussinesq) then
        if (max(zc + dml, 0.0) /= max((zc - ha(k)) + dml, 0.0)) cycle
      endif
      call check_pt(error, u(I,j,k)*fx%US%L_T_to_m_s, want, 1.0e-9, "Rossby front: zonal velocity [m s-1]")
      if (abs(want) > 1.0e-3) n_nonzero = n_nonzero + 1
    enddo
  enddo ; enddo
  call check(error, n_nonzero >= 15, more="Rossby front: nonzero velocities were checked in every row")
  deallocate(h, hm, u, v)
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
end subroutine test_rossby_velocity

!> The baroclinic zone temperature is T_ref + dTdz z + dTdx x + dT fn(x / L_zone), where x is the distance east of the
!! center of the domain, z the height of the middle of a layer and fn(s) = sin(pi s / 2) for |s| < 1 and +-1 outside,
!! and the salinity has the same form.  With a zero zone width fn is the sign of x, and by default the width is half
!! the length of the domain in y, 150 km.  The domain is temporarily described as starting at x = -250 km and
!! y = -180 km (without moving the cells), so that its center is at x = -50 km and y = -30 km, and the layer
!! thicknesses and column depths vary.
subroutine test_bcz(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: copy ! The saved grids
  real, allocatable :: h(:,:,:), depth(:,:) ! Layer thicknesses and the depth [Z ~> m]
  real, allocatable :: hm(:,:,:), dm(:,:) ! Layer thicknesses and the depth [m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real :: x, zc(5), fn, lz ! The distance east of the center [km], heights of layer centers [m], the shape function
                           ! [nondim] and the zone width [km]
  integer :: i, j, k, n
  character(len=60) :: zone_line ! The line that sets the width of the zone, or another parameter if it is default

  do n=1,3
    select case (n)
      case (1) ; lz = 100.0 ; zone_line = 'L_ZONE = 100.0'
      case (2) ; lz = 0.0 ; zone_line = 'L_ZONE = 0.0'
      case default ; lz = 150.0 ; zone_line = 'DSDX = 0.0005'
    end select
    if (n < 3) then
      call test_fixture_init(fx, "user_init3_bcz", ([character(len=60) :: 'BCZIC%', 'T_REF = 10.0', 'DTDZ = 0.01', &
                             'DELTA_T = 2.0', 'DTDX = 0.001', 'S_REF = 34.0', 'DSDZ = 0.002', 'DELTA_S = -1.0', &
                             'DSDX = 0.0005', zone_line, '%BCZIC']))
    else
      ! The default zone width is half of the length of the domain in y, 150 km.
      call test_fixture_init(fx, "user_init3_bcz_default", ([character(len=60) :: 'BCZIC%', 'T_REF = 10.0', &
                             'DTDZ = 0.01', 'DELTA_T = 2.0', 'DTDX = 0.001', 'S_REF = 34.0', 'DSDZ = 0.002', &
                             'DELTA_S = -1.0', zone_line, '%BCZIC']))
    endif
    call save_shared_grid(fx, copy)
    fx%G%west_lon = -250.0 ; fx%G%south_lat = -180.0
    allocate(hm(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), dm(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
    call varied_columns(fx%G, 5, hm, dm)
    allocate(h, source=hm*fx%US%m_to_Z) ; allocate(depth, source=dm*fx%US%m_to_Z)
    call alloc3(fx%G, fx%GV, T, unset) ; call alloc3(fx%G, fx%GV, S, unset)
    call baroclinic_zone_init_temperature_salinity(T, S, h, depth, fx%G, fx%GV, fx%US, fx%PF, .true.)
    call check(error, untouched(T, fx%G, fx%GV%ke) .and. untouched(S, fx%G, fx%GV%ke), &
               more="baroclinic zone: just_read leaves T and S alone")
    call baroclinic_zone_init_temperature_salinity(T, S, h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      x = fx%G%geoLonT(i,j) - (-50.0)
      if (lz /= 0.0) then ; fn = sin(0.5*pi*min(1.0, max(-1.0, x/lz))) ; else ; fn = sign(1.0, x) ; endif
      call layer_centers(hm(i,j,:), dm(i,j), zc)
      do k=1,5
        call check_pt(error, T(i,j,k)*fx%US%C_to_degC, 10.0 + 0.01*zc(k) + 0.001*x + 2.0*fn, 1.0e-12, &
                      "baroclinic zone: temperature [degC]", scale=10.0)
        call check_pt(error, S(i,j,k)*fx%US%S_to_ppt, 34.0 + 0.002*zc(k) + 0.0005*x - 1.0*fn, 1.0e-12, &
                      "baroclinic zone: salinity [ppt]", scale=34.0)
      enddo
    enddo ; enddo
    deallocate(h, depth, hm, dm, T, S)
    call restore_shared_grid(fx, copy)
    call test_fixture_end(fx)
  enddo
end subroutine test_bcz

!> The circle OBC thickness is the resting state, with interfaces at -200 (k - 1) m above the local bottom and no
!! layer thinner than an Angstrom, except for a cosine bell of radius DISK_RADIUS centered DISK_X_OFFSET east of the
!! center of the domain, which changes the thickness of every layer by an amount proportional to (1 + cos(pi r / R))
!! / 2, with thicknesses that differ by 2 A (1 + cos(pi r / R)) / 2 more between each layer and the next one down,
!! with A the amplitude.  The routine changes layer k by -A (1 + cos) / 2 (2 k - nz), which changes the depth of the
!! column (#394); as it is not clear whether this is intended, the change of each layer is only
!! checked up to an amount that is common to the layers, which is proportional to the bell, and the total depth is
!! not checked.  The domain is temporarily described as starting at x = -250 km and y = -180 km (without moving the
!! cells), so that the disk, 30 km east of its center, is centered at x = -20 km and y = -30 km.  The columns outside
!! the disk have depths of 0 to 1000 m.
subroutine test_circle_obcs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: copy ! The saved grids
  real, allocatable :: h(:,:,:), depth(:,:) ! Layer thicknesses and the depth [Z ~> m]
  real :: r, bell ! The distance from the center in disk radii [nondim] and the bell shape [nondim]
  real :: e0(6), base(5), anom(5) ! Resting interface heights, thicknesses and the anomalies of the thicknesses [m]
  real :: bell_ref, anom_ref ! The bell and the anomaly of layer 1 of the column next to the center [nondim], [m]
  real :: dm ! The depth of a column [m]
  integer :: i, j, k, n_in, n_out
  real, parameter :: depths(4,3) = reshape([900.0, 1000.0, 1000.0, 0.0,  1000.0, 1000.0, 1000.0, 300.0, &
                                            500.0, 1000.0, 1000.0, 650.0], [4,3]) ! Column depths [m]

  call test_fixture_init(fx, "user_init3_circle", [character(len=60) :: 'DISK_RADIUS = 150.0', &
                         'DISK_X_OFFSET = 30.0', 'DISK_IC_AMPLITUDE = 4.0'])
  call save_shared_grid(fx, copy)
  fx%G%west_lon = -250.0 ; fx%G%south_lat = -180.0
  call alloc3(fx%G, fx%GV, h, unset) ; call alloc2(fx%G, depth, 0.0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    depth(i,j) = depths(gi(fx%G, i), gj(fx%G, j)) * fx%US%m_to_Z
  enddo ; enddo
  call circle_obcs_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="circle OBC: just_read leaves the thicknesses alone")
  call circle_obcs_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do k=1,6 ; e0(k) = -200.0*real(k-1) ; enddo
  ! The column next to the center of the disk, at x = -50 and y = 0 km.
  bell_ref = 0.5*(1.0 + cos(pi*sqrt(30.0**2 + 30.0**2)/150.0))
  anom_ref = h(fx%G%isc+1,fx%G%jsc+1,1)*fx%US%Z_to_m - 200.0
  n_in = 0 ; n_out = 0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    dm = depths(gi(fx%G, i), gj(fx%G, j))
    r = min(1.0, sqrt((fx%G%geoLonT(i,j) + 20.0)**2 + (fx%G%geoLatT(i,j) + 30.0)**2) / 150.0)
    bell = 0.5*(1.0 + cos(pi*r))
    call thicknesses_from_targets(e0, dm, fx%GV%Angstrom_Z*fx%US%Z_to_m, base)
    do k=1,5 ; anom(k) = h(i,j,k)*fx%US%Z_to_m - base(k) ; enddo
    if (r >= 1.0) then
      n_out = n_out + 1
      do k=1,5
        call check_pt(error, h(i,j,k)*fx%US%Z_to_m, base(k), 1.0e-12, &
                      "circle OBC: thickness outside the disk is the resting one [m]", scale=200.0)
      enddo
    else
      n_in = n_in + 1
      do k=1,4
        call check_pt(error, anom(k+1) - anom(k), -2.0*4.0*bell, 1.0e-12, &
                      "circle OBC: change of the anomaly from a layer to the next [m]", scale=200.0)
      enddo
      call check_pt(error, anom(1)*bell_ref, anom_ref*bell, 1.0e-12, &
                    "circle OBC: the anomaly is proportional to the bell [m]", scale=200.0)
    endif
  enddo ; enddo
  call check(error, (n_in > 5) .and. (n_out > 3), more="circle OBC: columns inside and outside the disk")
  call check(error, abs(anom_ref) > 1.0, more="circle OBC: the disk changes the thickness of the upper layer")
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
end subroutine test_circle_obcs

!> The soliton thickness is (0.25 v4 (6 y^2 + 3) exp(-y^2/2) + D) / nz, with D the local depth and the amplitude
!! v4 = D_max 0.771 k^2 (2 e^(-k x) / (1 + e^(-2 k x)))^2 = D_max 0.771 k^2 sech(k x)^2, k = 0.395, and x and y in
!! equatorial deformation radii sqrt(c / beta), c = sqrt(g D_max), with x measured from the initial position of the
!! soliton x0, 2/3 of the length of the domain, and y from the equator.  It is symmetric in y.  The zonal velocity
!! is 0.25 u4 (6 y^2 - 9) exp(-y^2/2) in every layer, with the amplitude u4 the same function of x scaled by c
!! instead of D_max.  The meridional velocity is not checked, as it is zero (#56).  The routine measures x0 from
!! zero, so the x-axis is temporarily shifted to start at zero (see #392).
subroutine test_soliton(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: copy ! The saved grids
  real, allocatable :: h(:,:,:), depth(:,:) ! Layer thicknesses and the depth [Z ~> m]
  real, allocatable :: hm(:,:,:), dm(:,:) ! Layer thicknesses and the depth [m]
  real, allocatable :: u(:,:,:), v(:,:,:) ! The velocities [L T-1 ~> m s-1]
  real :: cg, leq ! The wave speed [m s-1] and the deformation radius [m]
  real :: x, y, v3, v4 ! Nondimensional positions and amplitude factors [nondim] and the amplitude [m] or [m s-1]
  real :: x0, want ! The initial position of the soliton [km] and an expected value [m] or [m s-1]
  real :: beta ! The meridional gradient of the Coriolis parameter [m-1 s-1]
  integer :: i, j, k

  beta = 1.0e-9
  call test_fixture_init(fx, "user_init3_soliton", [character(len=60) :: 'BETA = 1.0e-9'])
  call save_shared_grid(fx, copy)
  call axes_from_zero(fx%G, .true., .false.)
  cg = sqrt(fx%GV%g_Earth * fx%US%L_T_to_m_s**2 * fx%US%m_to_Z * 1000.0)
  leq = sqrt(cg / beta)
  x0 = 2.0*400.0/3.0
  allocate(hm(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), dm(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  call varied_columns(fx%G, 5, hm, dm)
  call alloc3(fx%G, fx%GV, h, unset) ; allocate(depth, source=dm*fx%US%m_to_Z)
  call soliton_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(h, fx%G, fx%GV%ke), more="soliton: just_read leaves the thicknesses alone")
  call soliton_initialize_thickness(h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    x = 1000.0*(fx%G%geoLonT(i,j) - x0) / leq ; y = 1000.0*fx%G%geoLatT(i,j) / leq
    v3 = exp(-0.395*x) ; v4 = 1000.0*0.771*0.395**2 * (2.0*v3/(1.0 + v3**2))**2
    want = (0.25*v4*(6.0*y**2 + 3.0)*exp(-0.5*y**2) + dm(i,j)) / 5.0
    do k=1,5
      call check_pt(error, h(i,j,k)*fx%US%Z_to_m, want, 1.0e-12, "soliton: layer thickness [m]", scale=200.0)
    enddo
  enddo ; enddo
  call check(error, abs(h(fx%G%isc+3,fx%G%jsc,1) - h(fx%G%isc+3,fx%G%jsc+1,1))*fx%US%Z_to_m > 0.1, &
             more="soliton: the anomaly changes the thickness by more than 0.1 m")

  allocate(u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, 5), source=unset)
  allocate(v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, 5), source=unset)
  call soliton_initialize_velocity(u, v, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, all(u(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,:) == unset), more="soliton: just_read leaves u alone")
  call soliton_initialize_velocity(u, v, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do I=fx%G%IscB,fx%G%IecB
    x = 1000.0*(0.5*(fx%G%geoLonT(i,j) + fx%G%geoLonT(i+1,j)) - x0) / leq
    y = 1000.0*0.5*(fx%G%geoLatT(i,j) + fx%G%geoLatT(i+1,j)) / leq
    v3 = exp(-0.395*x) ; v4 = cg*0.771*0.395**2 * (2.0*v3/(1.0 + v3**2))**2
    want = 0.25*v4*(6.0*y**2 - 9.0)*exp(-0.5*y**2)
    do k=1,5
      call check_pt(error, u(I,j,k)*fx%US%L_T_to_m_s, want, 1.0e-12, "soliton: zonal velocity [m s-1]", &
                    scale=0.01)
    enddo
  enddo ; enddo
  call check(error, maxval(abs(u(fx%G%IscB:fx%G%IecB,fx%G%jsc:fx%G%jec,:)))*fx%US%L_T_to_m_s > 0.01, &
             more="soliton: the zonal velocity exceeds 0.01 m s-1 somewhere")
  deallocate(h, depth, hm, dm, u, v)
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
end subroutine test_soliton

!> The position across the adjustment front, clipped to -1 to 1 and multiplied by pi/2 [nondim], for a point at x
!! and y [km] on axes that start at zero, with the front centered on x = len_lon / 2 and displaced by the meander
!! amp sin(2 pi (0.125 + y / L)) + asym sin(pi clip(2 (y - len_lat / 2) / W)), with L the wave length (0 for no
!! meander) and W the width of the front.  The thickness and T/S use different scales in the second term (#150),
!! so the tests that have a meander set L = W.
real function adj_xs(x, y, len_lon, len_lat, width, wave_len, amp, asym)
  real, intent(in) :: x        !< The x-position [km]
  real, intent(in) :: y        !< The y-position [km]
  real, intent(in) :: len_lon  !< The length of the domain in x [km]
  real, intent(in) :: len_lat  !< The length of the domain in y [km]
  real, intent(in) :: width    !< The width of the front [km]
  real, intent(in) :: wave_len !< The wave length of the meander, or 0 for none [km]
  real, intent(in) :: amp      !< The amplitude of the meander [km]
  real, intent(in) :: asym     !< The amplitude of the asymmetric part of the meander [km]
  real :: y_lat ! The displacement of the front [km]

  y_lat = 0.0
  if (wave_len /= 0.0) y_lat = amp*sin((0.125 + y/wave_len)*2.0*pi) + &
                               asym*sin(pi*min(1.0, max(-1.0, 2.0*(y - 0.5*len_lat)/width)))
  adj_xs = 0.5*pi*min(1.0, max(-1.0, ((x - 0.5*len_lon) + y_lat)/width))
end function adj_xs

!> In z* and sigma coordinates the adjustment thicknesses are uniform, 200 m, whatever the depth.  The salinity is
!! the reference salinity plus the front, deltaS (1 - sin(xs)) / 2 with xs from adj_xs, plus a linear stratification
!! of -delta_S_strat / D_max times the height of the middle of the layer in its column, and the temperature is
!! T_range max(0, 1 - |S - 0.4 S_range| 2 nz / S_range), a triangle that peaks at 0.4 times the salinity range.
!! The triangle is centered without the reference salinity (#395), so the reference salinity is 0
!! here.  The layer thicknesses and the column depths that the temperature and salinity are given vary.  The first
!! case uses a front narrow enough to be clipped at both ends, and non-default salinity and temperature ranges, and
!! the second a meander and the default ranges, 2 ppt and 1 degC.  The routine measures the position of the front
!! from axes that start at zero (#392), so the axes are temporarily shifted to start at zero.
!! In layer coordinates the salinity is uniform in each layer, and increases linearly with depth by the range, and
!! the temperature is zero.
subroutine test_adjustment_zstar(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: copy ! The saved grids
  real, allocatable :: h(:,:,:), depth(:,:) ! Layer thicknesses and the depth [Z ~> m]
  real, allocatable :: hm(:,:,:), dm(:,:) ! Layer thicknesses and the depth [m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real :: xs, ds, s_want, t_want ! The position across the front [nondim], the salinity anomaly [ppt] and the
                                 ! expected S [ppt] and T [degC]
  real :: zc(5) ! The heights of the middles of the layers [m]
  real :: width, wave_len, amp, asym, s_range, t_range ! The front width, meander wave length and amplitudes [km],
                                                       ! and the salinity [ppt] and temperature [degC] ranges
  real :: t_max ! The largest temperature [degC]
  integer :: i, j, k, n
  character(len=60) :: lines(6)

  t_max = 0.0
  do n=1,2
    if (n == 1) then
      width = 100.0 ; wave_len = 0.0 ; amp = 0.0 ; asym = 0.0 ; s_range = 3.0 ; t_range = 1.5
      lines = [character(len=60) :: 'REGRIDDING_COORDINATE_MODE = "ZSTAR"', 'ADJUSTMENT_WIDTH = 100.0', &
               'S_RANGE = 3.0', 'T_RANGE = 1.5', 'S_REF = 0.0', '!']
    else
      width = 400.0 ; wave_len = 400.0 ; amp = 60.0 ; asym = 40.0 ; s_range = 2.0 ; t_range = 1.0
      lines = [character(len=60) :: 'REGRIDDING_COORDINATE_MODE = "SIGMA"', 'ADJUSTMENT_WIDTH = 400.0', &
               'FRONT_WAVE_LENGTH = 400.0', 'FRONT_WAVE_AMP = 60.0', 'FRONT_WAVE_ASYM = 40.0', 'S_REF = 0.0']
    endif
    call test_fixture_init(fx, "user_init3_adj_z", ([character(len=60) :: lines, 'DELTA_S_STRAT = 2.0', &
                           'ADJUSTMENT_DELTAS = 1.0', 'T_REF = 10.0']))
    call save_shared_grid(fx, copy)
    call axes_from_zero(fx%G, .true., .true.)
    call alloc3(fx%G, fx%GV, h, unset)
    call adjustment_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .true.)
    call check(error, untouched(h, fx%G, fx%GV%ke), more="adjustment: just_read leaves the thicknesses alone")
    call adjustment_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .false.)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec ; do k=1,5
      call check_pt(error, h(i,j,k)*fx%US%Z_to_m, 200.0, 1.0e-12, "adjustment z*: thickness [m]", scale=200.0)
    enddo ; enddo ; enddo
    allocate(hm(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), dm(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
    call varied_columns(fx%G, 5, hm, dm)
    h(:,:,:) = hm(:,:,:)*fx%US%m_to_Z ; allocate(depth, source=dm*fx%US%m_to_Z)
    call alloc3(fx%G, fx%GV, T, unset) ; call alloc3(fx%G, fx%GV, S, unset)
    call adjustment_initialize_temperature_salinity(T, S, h, depth, fx%G, fx%GV, fx%US, fx%PF, .true.)
    call check(error, untouched(T, fx%G, fx%GV%ke) .and. untouched(S, fx%G, fx%GV%ke), &
               more="adjustment: just_read leaves T and S alone")
    call adjustment_initialize_temperature_salinity(T, S, h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      xs = adj_xs(fx%G%geoLonT(i,j), fx%G%geoLatT(i,j), 400.0, 300.0, width, wave_len, amp, asym)
      ds = 1.0 * 0.5 * (1.0 - sin(xs))
      call layer_centers(hm(i,j,:), dm(i,j), zc)
      do k=1,5
        s_want = ds + (-2.0/1000.0)*zc(k)
        t_want = t_range * (1.0 - min(1.0, abs(s_want - 0.4*s_range)*10.0/s_range))
        call check_pt(error, S(i,j,k)*fx%US%S_to_ppt, s_want, 1.0e-12, "adjustment z*: salinity [ppt]")
        call check_pt(error, T(i,j,k)*fx%US%C_to_degC, t_want, 1.0e-10, "adjustment z*: temperature [degC]")
        t_max = max(t_max, t_want)
      enddo
    enddo ; enddo
    deallocate(h, depth, hm, dm, T, S)
    call restore_shared_grid(fx, copy)
    call test_fixture_end(fx)
  enddo
  call check(error, t_max > 0.5, more="adjustment z*: the temperature is near its peak somewhere")

  do n=1,2
    ! In layer and rho coordinates the salinity is uniform in each layer and increases linearly with depth.
    lines(1) = 'REGRIDDING_COORDINATE_MODE = "LAYER"'
    if (n == 2) lines(1) = 'REGRIDDING_COORDINATE_MODE = "RHO"'
    call test_fixture_init(fx, "user_init3_adj_l", [character(len=60) :: lines(1), &
                           'ADJUSTMENT_WIDTH = 400.0', 'DELTA_S_STRAT = 2.0', 'ADJUSTMENT_DELTAS = 1.0', &
                           'T_REF = 10.0', 'S_REF = 33.0', 'S_RANGE = 3.0'])
    call alloc3(fx%G, fx%GV, T, unset) ; call alloc3(fx%G, fx%GV, S, unset)
    call alloc3(fx%G, fx%GV, h, 200.0*fx%US%m_to_Z) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
    call adjustment_initialize_temperature_salinity(T, S, h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec ; do k=1,5
      call check_pt(error, S(i,j,k)*fx%US%S_to_ppt, 33.0 + 3.0*(real(k) - 0.5)/5.0, 1.0e-12, &
                    "adjustment layer: salinity of a layer [ppt]", scale=33.0)
      call check_pt(error, T(i,j,k)*fx%US%C_to_degC, 0.0, 1.0e-12, "adjustment layer: temperature is zero [degC]")
    enddo ; enddo ; enddo
    deallocate(h, depth, T, S)
    call test_fixture_end(fx)
  enddo
end subroutine test_adjustment_zstar

!> The expected adjustment layer thicknesses in layer or rho coordinates [m], in a 1000 m column at the position xs
!! across the front.  With a salinity stratification the interface between layers k - 1 and k is where the density
!! of the salinity profile, drho/dS (S_ref + deltaS (1 - sin(xs)) / 2 + dS/dz z) with dS/dz = -delta_S_strat / D,
!! equals the mean of the densities of the two layers less 1000 kg m-3.  Without one the interfaces are displaced from
!! their resting heights by -D sin(xs).  The interfaces are clipped to the water column, and working up from the
!! bottom no layer is thinner than the minimum thickness.
subroutine adj_layer_h(xs, rlay, s_ref, delta_s, ds_strat, drds, min_th, hm)
  real, intent(in)  :: xs       !< The position across the front [nondim]
  real, intent(in)  :: rlay(5)  !< The layer densities [kg m-3]
  real, intent(in)  :: s_ref    !< The reference salinity [ppt]
  real, intent(in)  :: delta_s  !< The salinity difference across the front [ppt]
  real, intent(in)  :: ds_strat !< The top-to-bottom salinity difference [ppt]
  real, intent(in)  :: drds     !< The density derivative with salinity [kg m-3 ppt-1]
  real, intent(in)  :: min_th   !< The minimum thickness [m]
  real, intent(out) :: hm(5)    !< The layer thicknesses [m]
  real :: e0(6) ! The target interface heights [m]
  real :: ds ! The salinity anomaly of the front [ppt]
  integer :: k

  ds = delta_s * 0.5 * (1.0 - sin(xs))
  e0(1) = 0.0 ; e0(6) = -1000.0
  do k=2,5
    if (ds_strat /= 0.0) then
      e0(k) = ((0.5*(rlay(k-1) + rlay(k)) - 1000.0)/drds - (s_ref + ds)) / (-ds_strat/1000.0)
    else
      e0(k) = -1000.0*real(k-1)/5.0 - 1000.0*sin(xs)
    endif
    e0(k) = max(-1000.0, min(0.0, e0(k)))
  enddo
  call thicknesses_from_targets(e0, 1000.0, min_th, hm)
end subroutine adj_layer_h

!> In layer and rho coordinates the adjustment layer thicknesses are those of adj_layer_h.  The cases are: a
!! non-default density derivative and minimum thickness, in layer and rho coordinates, layer densities whose
!! interfaces would be above the surface or below the bottom in parts of the domain, no salinity stratification, a
!! meander (with the same wave length as the front width, see #150), and a front narrow enough to be clipped at both
!! ends.  The axes are temporarily shifted to start at zero, as the routine assumes (#392).
subroutine test_adjustment_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: copy ! The saved grids
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real :: rlay(5) ! The layer densities [kg m-3]
  real :: hm(5) ! The expected thicknesses [m]
  real :: xs ! The position across the front [nondim]
  real :: width, wave_len, amp, asym, ds_strat, drds, min_th, s_ref ! The front width, meander wave length and
                    ! amplitudes [km], salinity stratification [ppt], density derivative [kg m-3 ppt-1], minimum
                    ! thickness [m] and reference salinity [ppt]
  integer :: i, j, k, n, n_min
  character(len=60) :: lines(7)

  n_min = 0
  do n=1,6
    width = 400.0 ; wave_len = 0.0 ; amp = 0.0 ; asym = 0.0 ; ds_strat = 2.0 ; drds = 0.5 ; min_th = 5.0
    s_ref = 35.0
    rlay = 1017.6 + 0.3*[0.0, 1.0, 2.0, 3.0, 4.0]
    lines = [character(len=60) :: 'REGRIDDING_COORDINATE_MODE = "LAYER"', 'ADJUSTMENT_WIDTH = 400.0', &
             'DELTA_S_STRAT = 2.0', 'DRHO_DS = 0.5', 'MIN_THICKNESS = 5.0', '!', '!']
    select case (n)
      case (2) ; lines(1) = 'REGRIDDING_COORDINATE_MODE = "RHO"'
      case (3) ; ds_strat = 0.0 ; lines(3) = 'DELTA_S_STRAT = 0.0'
      case (4) ! A meander with the default density derivative and minimum thickness
        wave_len = 400.0 ; amp = 20.0 ; asym = 10.0 ; drds = 0.8 ; min_th = 1.0e-3
        rlay = 1028.2 + 0.4*[0.0, 1.0, 2.0, 3.0, 4.0]
        lines(4:7) = [character(len=60) :: 'FRONT_WAVE_AMP = 20.0', 'FRONT_WAVE_LENGTH = 400.0', &
                      'FRONT_WAVE_ASYM = 10.0', '!']
      case (5) ; width = 100.0 ; lines(2) = 'ADJUSTMENT_WIDTH = 100.0'
      case (6) ; s_ref = 34.4 ; lines(6) = 'S_REF = 34.4'
    end select
    call test_fixture_init(fx, "user_init3_adj_h", ([character(len=60) :: lines, 'ADJUSTMENT_DELTAS = 1.0']))
    call save_shared_grid(fx, copy)
    call axes_from_zero(fx%G, .true., .true.)
    fx%GV%Rlay(:) = rlay(:) * fx%US%kg_m3_to_R
    call alloc3(fx%G, fx%GV, h, unset)
    call adjustment_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .false.)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      xs = adj_xs(fx%G%geoLonT(i,j), fx%G%geoLatT(i,j), 400.0, 300.0, width, wave_len, amp, asym)
      call adj_layer_h(xs, rlay, s_ref, 1.0, ds_strat, drds, min_th, hm)
      do k=1,5
        call check_pt(error, h(i,j,k)*fx%US%Z_to_m, hm(k), 1.0e-9, &
                      "adjustment layer: layer thickness [m], case "//char(48+n), scale=200.0)
        if (hm(k) == min_th) n_min = n_min + 1
      enddo
    enddo ; enddo
    deallocate(h)
    call restore_shared_grid(fx, copy)
    call test_fixture_end(fx)
  enddo
  call check(error, n_min > 10, more="adjustment layer: some layers are squeezed to the minimum thickness")
end subroutine test_adjustment_layer

!> The adjustment front is centered on the middle of the domain, x = 0 with the axes of the driver, which go from
!! -200 to 200 km.  The routines place it at half the length of the domain from x = 0 instead (#392),
!! here on the eastern edge, so this test fails until that is fixed.  The salinity in z* coordinates and the layer
!! thicknesses in layer coordinates are checked as in test_adjustment_zstar and test_adjustment_layer.
subroutine test_adjustment_origin(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:), depth(:,:) ! Layer thicknesses and the depth [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real :: rlay_old(5) ! The previous layer densities [R ~> kg m-3]
  real :: rlay(5) ! The layer densities [kg m-3]
  real :: hm(5) ! The expected thicknesses [m]
  real :: xs ! The position across the front [nondim]
  integer :: i, j, k

  call test_fixture_init(fx, "user_init3_adj_origin_z", [character(len=60) :: &
                         'REGRIDDING_COORDINATE_MODE = "ZSTAR"', 'ADJUSTMENT_WIDTH = 400.0', 'DELTA_S_STRAT = 2.0', &
                         'ADJUSTMENT_DELTAS = 1.0', 'T_REF = 10.0', 'S_REF = 0.0'])
  call alloc3(fx%G, fx%GV, h, 200.0*fx%US%m_to_Z) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  call alloc3(fx%G, fx%GV, T, unset) ; call alloc3(fx%G, fx%GV, S, unset)
  call adjustment_initialize_temperature_salinity(T, S, h, depth, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    xs = 0.5*pi*min(1.0, max(-1.0, (fx%G%geoLonT(i,j) - (fx%G%west_lon + 0.5*fx%G%len_lon)) / 400.0))
    do k=1,5
      call check_pt(error, S(i,j,k)*fx%US%S_to_ppt, 0.5*(1.0 - sin(xs)) + (2.0/1000.0)*200.0*(real(k) - 0.5), &
                    1.0e-12, "adjustment origin: salinity [ppt]")
    enddo
  enddo ; enddo
  call test_fixture_end(fx)

  call test_fixture_init(fx, "user_init3_adj_origin_h", [character(len=60) :: &
                         'REGRIDDING_COORDINATE_MODE = "LAYER"', 'ADJUSTMENT_WIDTH = 400.0', 'DELTA_S_STRAT = 2.0', &
                         'DRHO_DS = 0.5', 'MIN_THICKNESS = 5.0', 'ADJUSTMENT_DELTAS = 1.0'])
  rlay = 1017.6 + 0.3*[0.0, 1.0, 2.0, 3.0, 4.0]
  rlay_old(:) = fx%GV%Rlay(:)
  fx%GV%Rlay(:) = rlay(:) * fx%US%kg_m3_to_R
  h(:,:,:) = unset
  call adjustment_initialize_thickness(h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    xs = 0.5*pi*min(1.0, max(-1.0, (fx%G%geoLonT(i,j) - (fx%G%west_lon + 0.5*fx%G%len_lon)) / 400.0))
    call adj_layer_h(xs, rlay, 35.0, 1.0, 2.0, 0.5, 5.0, hm)
    do k=1,5
      call check_pt(error, h(i,j,k)*fx%US%Z_to_m, hm(k), 1.0e-9, "adjustment origin: layer thickness [m]", &
                    scale=200.0)
    enddo
  enddo ; enddo
  fx%GV%Rlay(:) = rlay_old(:)
  call test_fixture_end(fx)
end subroutine test_adjustment_origin

!> The SCM CVMix profiles are uniform in the upper layer, whose depth is the mixed layer depth, and below it change
!! linearly with depth, at dT/dz = SCM_L2_DTDZ and dS/dz = SCM_L2_DSDZ from the values SCM_L2_TEMP and SCM_L2_SALT at
!! the base of the mixed layer, with the temperature not falling below SCM_L2_MINTEMP.  The temperature mixed layer
!! is 300 m deep and the salinity mixed layer 500 m, and the layer thicknesses vary from column to column.  The
!! upper layer should have the values SCM_L1_TEMP and SCM_L1_SALT, which the routine does not use
!! (#393), so they are set to the values of the lower layer here.
subroutine test_scm_ts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: hm(:,:,:), dm(:,:) ! Layer thicknesses and the depth [m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real :: ztop, zc ! The height of the top and the middle of a layer [m]
  real :: t_want, s_want ! The expected temperature [degC] and salinity [ppt]
  integer :: i, j, k, n_min

  call test_fixture_init(fx, "user_init3_scm", [character(len=60) :: 'SCM_TEMP_MLD = 300.0', 'SCM_SALT_MLD = 500.0', &
                         'SCM_L2_TEMP = 15.0', 'SCM_L2_SALT = 34.0', 'SCM_L2_DTDZ = 0.01', 'SCM_L2_DSDZ = -0.001', &
                         'SCM_L2_MINTEMP = 12.0', 'SCM_L1_TEMP = 15.0', 'SCM_L1_SALT = 34.0'])
  allocate(hm(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), dm(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  call varied_columns(fx%G, 5, hm, dm)
  allocate(h, source=hm*fx%US%m_to_Z)
  call alloc3(fx%G, fx%GV, T, unset) ; call alloc3(fx%G, fx%GV, S, unset)
  call SCM_CVMix_tests_TS_init(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .true.)
  call check(error, untouched(T, fx%G, fx%GV%ke) .and. untouched(S, fx%G, fx%GV%ke), &
             more="SCM CVMix: just_read leaves T and S alone")
  call SCM_CVMix_tests_TS_init(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  n_min = 0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    ztop = 0.0
    do k=1,5
      zc = ztop - 0.5*hm(i,j,k) ; ztop = ztop - hm(i,j,k)
      t_want = max(12.0, 15.0 + 0.01*min(0.0, zc + 300.0))
      if (t_want == 12.0) n_min = n_min + 1
      s_want = 34.0 + (-0.001)*min(0.0, zc + 500.0)
      call check_pt(error, T(i,j,k)*fx%US%C_to_degC, t_want, 1.0e-12, "SCM CVMix: temperature [degC]", scale=15.0)
      call check_pt(error, S(i,j,k)*fx%US%S_to_ppt, s_want, 1.0e-12, "SCM CVMix: salinity [ppt]", scale=34.0)
    enddo
  enddo ; enddo
  call check(error, n_min > 0, more="SCM CVMix: the minimum temperature is reached in some layers")
  deallocate(h, hm, dm, T, S)
  call test_fixture_end(fx)
end subroutine test_scm_ts

!> The SCM CVMix upper layer should have the temperature SCM_L1_TEMP and salinity SCM_L1_SALT, which differ here from
!! the values at the top of the lower layer, SCM_L2_TEMP and SCM_L2_SALT.  The routine reads them but uses the lower
!! layer values in the upper layer (#393), so this test fails until that is fixed.  With 200 m layers
!! and mixed layers of 350 and 450 m, the first two layers are in both mixed layers and the others below them.
subroutine test_scm_upper(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real, allocatable :: h(:,:,:) ! Layer thicknesses [Z ~> m]
  real, allocatable :: T(:,:,:), S(:,:,:) ! Temperature [C ~> degC] and salinity [S ~> ppt]
  real :: want_t(5), want_s(5) ! The expected temperature [degC] and salinity [ppt]
  integer :: i, j, k

  call test_fixture_init(fx, "user_init3_scm_upper", [character(len=60) :: 'SCM_TEMP_MLD = 350.0', &
                         'SCM_SALT_MLD = 450.0', 'SCM_L1_TEMP = 18.0', 'SCM_L1_SALT = 33.0', 'SCM_L2_TEMP = 15.0', &
                         'SCM_L2_SALT = 34.0', 'SCM_L2_DTDZ = 0.01', 'SCM_L2_DSDZ = -0.001', 'SCM_L2_MINTEMP = 4.0'])
  call alloc3(fx%G, fx%GV, h, 200.0*fx%US%m_to_Z)
  call alloc3(fx%G, fx%GV, T, unset) ; call alloc3(fx%G, fx%GV, S, unset)
  call SCM_CVMix_tests_TS_init(T, S, h, fx%G, fx%GV, fx%US, fx%PF, .false.)
  want_t = [18.0, 18.0, 15.0 - 0.01*150.0, 15.0 - 0.01*350.0, 15.0 - 0.01*550.0]
  want_s = [33.0, 33.0, 34.0 + 0.001*50.0, 34.0 + 0.001*250.0, 34.0 + 0.001*450.0]
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec ; do k=1,5
    call check_pt(error, T(i,j,k)*fx%US%C_to_degC, want_t(k), 1.0e-12, "SCM CVMix upper: temperature [degC]", &
                  scale=15.0)
    call check_pt(error, S(i,j,k)*fx%US%S_to_ppt, want_s(k), 1.0e-12, "SCM CVMix upper: salinity [ppt]", &
                  scale=34.0)
  enddo ; enddo ; enddo
  call test_fixture_end(fx)
end subroutine test_scm_upper

!> The BFB layer densities go linearly from the density at the SST of the southern edge to that at the bottom
!! temperature, with a linear equation of state.  With the defaults, an SST of 20 degC, a bottom temperature of 5 degC
!! and a density of 1000 + 0.8 S - 0.2 T at 35 ppt, these are 1024 to 1027 kg m-3 in 5 layers, so 0.75 kg m-3 apart.
!! With the six parameters set to other values, an SST of 18 degC, a bottom temperature of 4 degC, and a density of
!! 1010 + 0.75 S - 0.25 T at 34 ppt, they are 1031 to 1034.5 kg m-3, 0.875 kg m-3 apart.  The reduced gravity is g
!! in the top layer, and below that g (drho) / rho0 in the Boussinesq case or g drho / (mean density) otherwise.
subroutine test_bfb_coord(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  real :: Rlay(5), g_prime(6) ! The layer densities [R ~> kg m-3] and reduced gravities [L2 Z-1 T-2 ~> m s-2]
  real :: g_mks, want ! Gravity [m s-2] and an expected reduced gravity [m s-2]
  real :: r_top, dr ! The density of the top layer and the difference between layers [kg m-3]
  integer :: k, n

  do n=1,2
    if (n == 1) then
      call test_fixture_init(fx, "user_init3_bfb_coord")
      r_top = 1024.0 ; dr = 0.75
    else
      call test_fixture_init(fx, "user_init3_bfb_coord2", [character(len=60) :: 'SST_S = 18.0', 'T_BOT = 4.0', &
                             'S_REF = 34.0', 'RHO_T0_S0 = 1010.0', 'DRHO_DT = -0.25', 'DRHO_DS = 0.75'])
      r_top = 1031.0 ; dr = 0.875
    endif
    g_prime(:) = unset
    call BFB_set_coord(Rlay, g_prime, fx%GV, fx%US, fx%PF)
    g_mks = fx%GV%g_Earth * fx%US%L_T_to_m_s**2 * fx%US%m_to_Z
    do k=1,5
      call check_pt(error, Rlay(k)*fx%US%R_to_kg_m3, r_top + dr*real(k-1), 1.0e-12, "BFB: layer density [kg m-3]")
      if (k == 1) then
        want = g_mks
      elseif (fx%GV%Boussinesq) then
        want = dr * g_mks / (fx%GV%Rho0*fx%US%R_to_kg_m3)
      else
        want = g_mks * dr / (r_top + dr*(real(k) - 1.5))
      endif
      call check_pt(error, g_prime(k)*fx%US%L_T_to_m_s**2*fx%US%m_to_Z, want, 1.0e-12, &
                    "BFB: reduced gravity [m s-2]")
    enddo
    call test_fixture_end(fx)
  enddo
end subroutine test_bfb_coord

!> The BFB sponge damps at the full rate, 1 / (1 day), within 2 degrees of the southern boundary and the rate
!! decreases linearly to zero over the next 2 degrees.  With the latitudes of the three rows temporarily set to 1.9,
!! 3.9 and 4.1 degrees north of the southern edge, these have damping rates of 1 and 1/20 per day, and the third row
!! is outside the sponge.  One column of the first row is temporarily made land, which has no sponge.  The target
!! interfaces are the uniform resting ones, -200 (k - 1) m.
subroutine test_bfb_sponge(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: copy ! The saved grids
  type(thermo_var_ptrs) :: tv ! The thermodynamics structure
  type(sponge_CS), pointer :: CSp => NULL() ! The sponge
  real, allocatable :: h(:,:,:), depth(:,:) ! Layer thicknesses [H ~> m or kg m-2] and the depth [Z ~> m]
  integer :: c, k

  call test_fixture_init(fx, "user_init3_bfb_sponge", [character(len=60) :: 'SPONGE = True'])
  call save_shared_grid(fx, copy)
  fx%G%geoLatT(:,fx%G%jsc) = fx%G%south_lat + 1.9
  fx%G%geoLatT(:,fx%G%jsc+1) = fx%G%south_lat + 3.9
  fx%G%geoLatT(:,fx%G%jsc+2) = fx%G%south_lat + 4.1
  fx%G%mask2dT(fx%G%iec,fx%G%jsc) = 0.0
  call alloc3(fx%G, fx%GV, h, 200.0*fx%GV%m_to_H) ; call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
  call BFB_initialize_sponges_southonly(fx%G, fx%GV, fx%US, .false., tv, depth, fx%PF, CSp, h)
  call check(error, associated(CSp), more="BFB sponge: the sponge is set up")
  if (associated(CSp)) then
    call check(error, CSp%num_col, 7, more="BFB sponge: two rows of four columns, less one land column")
    do c=1,CSp%num_col
      call check(error, (CSp%col_j(c) < fx%G%jsc+2) .and. &
                 .not.((CSp%col_i(c) == fx%G%iec) .and. (CSp%col_j(c) == fx%G%jsc)), &
                 more="BFB sponge: the sponge columns are in the first two rows and in the ocean")
      if (CSp%col_j(c) == fx%G%jsc) then
        call check_pt(error, CSp%Iresttime_col(c)*fx%US%s_to_T*86400.0, 1.0, 1.0e-10, &
                      "BFB sponge: the rate within 2 degrees is 1 per day [day-1]")
      else
        call check_pt(error, CSp%Iresttime_col(c)*fx%US%s_to_T*86400.0, 0.05, 1.0e-10, &
                      "BFB sponge: the rate 0.1 degree before the end of the ramp is 1/20 per day [day-1]", &
                      scale=0.05)
      endif
      do k=1,6
        call check_pt(error, CSp%Ref_eta(k,c)*fx%US%Z_to_m, -200.0*real(k-1), 1.0e-12, &
                      "BFB sponge: target interface height [m]", scale=200.0)
      enddo
    enddo
  endif
  call restore_shared_grid(fx, copy)
  call test_fixture_end(fx)
end subroutine test_bfb_sponge

!> The expected damping rate of the RGC sponge [day-1] at a longitude [km] and depth [m], with a 100 km sponge on
!! a 400 km domain, a 2 day time scale and a minimum depth: zero where the depth is at most the minimum depth, west of
!! the last 100 km of the domain or beyond its eastern edge, and otherwise rising linearly from zero 100 km from the
!! eastern edge to 1 / (2 days) at that edge.  The routine measures the longitudes from zero.
real function rgc_rate(lon, dm, min_depth)
  real, intent(in) :: lon       !< The longitude [km]
  real, intent(in) :: dm        !< The depth [m]
  real, intent(in) :: min_depth !< The minimum depth [m]

  rgc_rate = 0.0
  if ((dm > min_depth) .and. (lon >= 300.0) .and. (lon <= 400.0)) &
    rgc_rate = 0.5 * (lon - 300.0) / 100.0
end function rgc_rate

!> The RGC sponge restores toward the state in a file at a rate that increases linearly from zero to 1 / RGC_TNUDG
!! over the last LENSPONGE of the domain.  The routine compares the longitude with the sponge length from the western
!! edge at zero (see #392), so the columns are temporarily given the longitudes 50, 320, 380 and
!! 410 km, on a domain described as starting at zero: with a 100 km sponge on a 400 km domain only the second and
!! third columns (rates 0.2 and 0.8 / TNUDG) are in the sponge.  Columns at most MINIMUM_DEPTH deep (0 m by default,
!! 5 m in layer mode) have no sponge.  The targets are those in the file, which vary with the column: temperature,
!! salinity and layer thickness, or in layer mode interface heights, temperature and salinity, and with a bulk mixed
!! layer the mixed layer density, which is that of the top layer of the file.  With SPONGE_UV the ALE sponge also
!! damps the velocities toward zero, at the mean of the rates of the two neighboring columns.
subroutine test_rgc_sponge(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: copy ! The saved grids
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamics structure
  type(sponge_CS), pointer :: CSp => NULL() ! The layer-mode sponge
  type(ALE_sponge_CS), pointer :: ACSp => NULL() ! The ALE sponge
  real, allocatable :: a(:,:,:,:) ! The fields written to the file [various]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real, allocatable :: dm(:,:) ! The bottom depth [m]
  real, allocatable, target :: u(:,:,:), v(:,:,:) ! The velocities [L T-1 ~> m s-1]
  real :: rate(4,3) ! The expected damping rates of the compute-domain columns [day-1]
  real :: rate_l, rate_r, min_depth ! Damping rates of neighboring columns [day-1] and the minimum depth [m]
  real :: lon(4) ! The longitudes of the columns [km]
  integer :: i, j, k, n, c, ig, jg, n_want, il, ir, ni
  logical :: reentrant ! True if the domain is reentrant in x

  lon = [50.0, 320.0, 380.0, 410.0]
  do n=1,2
    if (n == 1) then
      call test_fixture_init(fx, "user_init3_rgc", ([character(len=60) :: 'RGC_TNUDG = 2.0', 'LENSPONGE = 100.0', &
                             'RGC_SPONGE_FILE = "user_init3_rgc.nc"', 'SPONGE_UV = True', 'SPONGE = True']))
      min_depth = 0.0
    else
      call test_fixture_init(fx, "user_init3_rgc_l", ([character(len=60) :: eos_params, 'RGC_TNUDG = 2.0', &
                             'LENSPONGE = 100.0', 'RGC_SPONGE_FILE = "user_init3_rgc.nc"', 'SPONGE = True', &
                             'MINIMUM_DEPTH = 5.0']))
      min_depth = 5.0
    endif
    call save_shared_grid(fx, copy)
    allocate(a(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6, 4), source=0.0)
    do k=1,6 ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      ig = gi(fx%G, i) ; jg = gj(fx%G, j)
      a(i,j,k,1) = 4.0 + real(k) + 0.1*real(ig) + 0.01*real(jg)
      a(i,j,k,2) = 30.0 + 0.1*real(k) + 0.01*real(ig) + 0.001*real(jg)
      a(i,j,k,3) = 150.0 + 20.0*real(k) + 5.0*real(ig) + 3.0*real(jg)
      a(i,j,k,4) = -real(k-1) * (190.0 + 5.0*real(ig) + 3.0*real(jg))
    enddo ; enddo ; enddo
    call write_grid_file(fx, "user_init3_rgc.nc", [character(len=8) :: "Temp", "Salt", "h", "eta"], "LLLi", a)
    allocate(tv%T(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
    allocate(tv%S(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
    allocate(u(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, 5), source=0.0)
    allocate(v(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, 5), source=0.0)
    allocate(dm(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=1000.0)
    dm(fx%G%isc+2,fx%G%jsc+1) = 0.0 ; dm(fx%G%isc+1,fx%G%jsc+2) = 5.0
    allocate(depth, source=dm*fx%US%m_to_Z)
    do i=fx%G%isc,fx%G%iec ; fx%G%geoLonT(i,:) = lon(gi(fx%G, i)) ; enddo
    fx%G%west_lon = 0.0
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      rate(gi(fx%G, i), gj(fx%G, j)) = rgc_rate(fx%G%geoLonT(i,j), dm(i,j), min_depth)
    enddo ; enddo
    n_want = count(rate > 0.0)
    if (n == 2) then
      call EOS_init(fx%PF, EOS, fx%US) ; tv%eqn_of_state => EOS ; tv%P_Ref = 0.0
      fx%GV%nkml = 1
    endif
    CSp => NULL() ; ACSp => NULL()
    call RGC_initialize_sponges(fx%G, fx%GV, fx%US, tv, u, v, depth, fx%PF, (n==1), CSp, ACSp)
    if (n == 1) then
      call check(error, associated(ACSp), more="RGC sponge: the ALE sponge is allocated")
      if (associated(ACSp)) then
        call check(error, ACSp%num_col, n_want, more="RGC sponge: the number of columns in the sponge")
        do c=1,min(ACSp%num_col, n_want)
          ig = gi(fx%G, ACSp%col_i(c)) ; jg = gj(fx%G, ACSp%col_j(c))
          call check_pt(error, ACSp%Iresttime_col(c)*fx%US%s_to_T*86400.0, rate(ig,jg), 1.0e-12, &
                        "RGC sponge: the damping rate [day-1]")
          do k=1,5
            call check_pt(error, ACSp%Ref_val(1)%p(k,c)*fx%US%C_to_degC, a(ACSp%col_i(c),ACSp%col_j(c),k,1), &
                          1.0e-12, "RGC sponge: temperature target [degC]", scale=10.0)
            call check_pt(error, ACSp%Ref_val(2)%p(k,c)*fx%US%S_to_ppt, a(ACSp%col_i(c),ACSp%col_j(c),k,2), &
                          1.0e-12, "RGC sponge: salinity target [ppt]", scale=30.0)
            call check_pt(error, ACSp%Ref_dz%p(k,c)*fx%US%Z_to_m, a(ACSp%col_i(c),ACSp%col_j(c),k,3), 1.0e-12, &
                          "RGC sponge: target thickness [m]", scale=200.0)
          enddo
        enddo
        ! The velocity sponge, at the mean rates of the neighboring columns, with zero targets
        ni = fx%G%iec - fx%G%isc + 1
        reentrant = (fx%G%mask2dCu(fx%G%IscB,fx%G%jsc) > 0.0)
        n_want = 0
        do j=fx%G%jsc,fx%G%jec ; do I=fx%G%IscB,fx%G%IecB
          il = gi(fx%G, I) ; ir = il + 1
          if (il < 1) il = il + ni
          if (ir > ni) ir = ir - ni
          rate_l = 0.0 ; if ((il >= 1) .and. (il <= ni)) rate_l = rate(il,gj(fx%G, j))
          rate_r = 0.0 ; if ((ir >= 1) .and. (ir <= ni)) rate_r = rate(ir,gj(fx%G, j))
          if ((fx%G%mask2dCu(I,j) > 0.0) .and. (rate_l + rate_r > 0.0)) n_want = n_want + 1
        enddo ; enddo
        call check(error, n_want > 4, more="RGC sponge: several u points are in the sponge")
        call check(error, ACSp%num_col_u, n_want, more="RGC sponge: the number of u points in the sponge")
        if (ACSp%num_col_u == n_want) then
          do c=1,ACSp%num_col_u
            I = ACSp%col_i_u(c) ; j = ACSp%col_j_u(c)
            il = gi(fx%G, I) ; ir = il + 1
            if (il < 1) il = il + ni
            if (ir > ni) ir = ir - ni
            call check_pt(error, ACSp%Iresttime_col_u(c)*fx%US%s_to_T*86400.0, &
                          0.5*(rate(il,gj(fx%G, j)) + rate(ir,gj(fx%G, j))), 1.0e-12, &
                          "RGC sponge: the damping rate of u [day-1]")
          enddo
        endif
        n_want = 0
        do J=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
          rate_l = 0.0 ; if (gj(fx%G, J) >= 1) rate_l = rate(gi(fx%G, i),gj(fx%G, J))
          rate_r = 0.0 ; if (gj(fx%G, J) < 3) rate_r = rate(gi(fx%G, i),gj(fx%G, J)+1)
          if ((fx%G%mask2dCv(i,J) > 0.0) .and. (rate_l + rate_r > 0.0)) n_want = n_want + 1
        enddo ; enddo
        call check(error, ACSp%num_col_v, n_want, more="RGC sponge: the number of v points in the sponge")
        call check(error, associated(ACSp%Ref_val_u%p) .and. associated(ACSp%Ref_val_v%p), &
                   more="RGC sponge: the velocity targets are set")
        if (associated(ACSp%Ref_val_u%p)) &
          call check(error, (size(ACSp%Ref_val_u%p, 2) == ACSp%num_col_u) .and. all(ACSp%Ref_val_u%p == 0.0), &
                     more="RGC sponge: the targets of u are zero")
        if (associated(ACSp%Ref_val_v%p)) &
          call check(error, (size(ACSp%Ref_val_v%p, 2) == ACSp%num_col_v) .and. all(ACSp%Ref_val_v%p == 0.0), &
                     more="RGC sponge: the targets of v are zero")
      endif
    else
      call check(error, associated(CSp), more="RGC sponge: the layer-mode sponge is allocated")
      if (associated(CSp)) then
        call check(error, CSp%num_col, n_want, more="RGC layer sponge: the number of columns in the sponge")
        call check(error, associated(CSp%Rcv_ml_ref), more="RGC layer sponge: the mixed layer density is set")
        do c=1,min(CSp%num_col, n_want)
          i = CSp%col_i(c) ; j = CSp%col_j(c)
          call check_pt(error, CSp%Iresttime_col(c)*fx%US%s_to_T*86400.0, rate(gi(fx%G, i),gj(fx%G, j)), 1.0e-12, &
                        "RGC layer sponge: the damping rate [day-1]")
          do k=1,6
            call check_pt(error, CSp%Ref_eta(k,c)*fx%US%Z_to_m, a(i,j,k,4), 1.0e-12, &
                          "RGC layer sponge: target interface height [m]", scale=200.0)
          enddo
          do k=1,5
            call check_pt(error, CSp%Ref_val(1)%p(k,c)*fx%US%C_to_degC, a(i,j,k,1), 1.0e-12, &
                          "RGC layer sponge: temperature target [degC]", scale=10.0)
            call check_pt(error, CSp%Ref_val(2)%p(k,c)*fx%US%S_to_ppt, a(i,j,k,2), 1.0e-12, &
                          "RGC layer sponge: salinity target [ppt]", scale=30.0)
          enddo
          if (associated(CSp%Rcv_ml_ref)) &
            call check_pt(error, CSp%Rcv_ml_ref(c)*fx%US%R_to_kg_m3, 1000.0 - 0.2*a(i,j,1,1) + 0.8*a(i,j,1,2), &
                          1.0e-12, "RGC layer sponge: mixed layer density target [kg m-3]")
        enddo
      endif
    endif
    deallocate(a, tv%T, tv%S, u, v, dm, depth)
    tv%eqn_of_state => NULL()
    call restore_shared_grid(fx, copy)
    call test_fixture_end(fx)
  enddo
end subroutine test_rgc_sponge

!> The ISOMIP sponge damps the columns between longitudes 790 and 800 km, with a rate that ramps up linearly from
!! zero at 790 km to 1 / (ISOMIP_TNUDG days) at 800 km, except in columns at most MINIMUM_DEPTH deep.  The columns are
!! temporarily given longitudes from 785 to 801 km, and depths from 5 to 1000 m, with a minimum depth of 5 m.  With
!! the ALE coordinates the targets have the thicknesses of the layers and the temperature and salinity that are
!! linear in height between the surface and bottom values of the sponge over the maximum depth, evaluated at the
!! middle of each layer of the column.  The layers are a fifth of the depth in sigma coordinates.  In z* coordinates
!! (and sigma_shelf_zstar) the interfaces are at -200 (k - 1) m, except that working up from the bottom no layer is
!! thinner than MIN_THICKNESS.  In rho coordinates the interfaces are at the heights where the density, varying
!! linearly from the surface density of the sponge to its bottom density over the maximum depth, equals the mean of
!! the densities of the two layers, clipped to the water column of the maximum depth, and working up from the bottom
!! no layer is thinner than an Angstrom.  The layer densities are such that the interfaces would be above the surface
!! and below the bottom.  In layer mode the targets are those of the file, which vary with the column.  Without the
!! four parameters of the surface and bottom temperature and salinity, they default to T_REF and S_REF.
subroutine test_isomip_sponge(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(shared_grid_copy) :: copy ! The saved grids
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamics structure
  type(sponge_CS), pointer :: CSp => NULL() ! The layer-mode sponge
  type(ALE_sponge_CS), pointer :: ACSp => NULL() ! The ALE sponge
  real, allocatable :: a(:,:,:,:) ! The fields written to the file [various]
  real, allocatable :: depth(:,:) ! The bottom depth [Z ~> m]
  real :: rho_sur, rho_bot ! The densities of the surface and bottom values of the sponge [kg m-3]
  real :: rlay(5) ! The layer densities [kg m-3]
  real :: rate(4,3) ! The expected damping rates of the compute-domain columns [day-1]
  real :: e0(6), dz(5), zc(5) ! Target interface heights, thicknesses and heights of the layer middles [m]
  real :: dm, t_sur, t_bot, s_sur, s_bot ! A column depth [m], and the surface and bottom T [degC] and S [ppt]
  character(len=17) :: mode(6) ! The vertical coordinate of each run
  character(len=60) :: ts_lines(4) ! The lines that set the temperatures and salinities of the sponge
  integer :: i, j, k, n, c, ig, jg, n_want
  real, parameter :: lons(4,3) = reshape([785.0, 790.0, 791.0, 795.0,  792.5, 797.5, 800.0, 801.0, &
                                          794.0, 796.0, 798.0, 799.0], [4,3]) ! The column longitudes [km]
  real, parameter :: depths(4,3) = reshape([1000.0, 1000.0, 1000.0, 600.0,  1000.0, 350.0, 1000.0, 1000.0, &
                                            5.0, 1000.0, 150.0, 800.0], [4,3]) ! The column depths [m]

  mode = [character(len=17) :: "SIGMA", "ZSTAR", "SIGMA_SHELF_ZSTAR", "RHO", "LAYER", "ZSTAR"]
  do n=1,6
    ts_lines = [character(len=60) :: 'ISOMIP_S_SUR_SPONGE = 33.8', 'ISOMIP_S_BOT_SPONGE = 34.6', &
                'ISOMIP_T_SUR_SPONGE = -1.0', 'ISOMIP_T_BOT_SPONGE = -2.0']
    t_sur = -1.0 ; t_bot = -2.0 ; s_sur = 33.8 ; s_bot = 34.6
    if (n == 6) then
      ! The default sponge values are the reference temperature and salinity.
      ts_lines = [character(len=60) :: 'T_REF = 3.0', 'S_REF = 33.0', '!', '!']
      t_sur = 3.0 ; t_bot = 3.0 ; s_sur = 33.0 ; s_bot = 33.0
    endif
    call test_fixture_init(fx, "user_init3_isomip_sp", ([character(len=60) :: eos_params, ts_lines, &
        'SPONGE = True', 'ISOMIP_TNUDG = 2.0', 'MIN_THICKNESS = 2.0', 'MINIMUM_DEPTH = 5.0', &
        'ISOMIP_SPONGE_FILE = "user_init3_isomip.nc"', 'REGRIDDING_COORDINATE_MODE = "'//trim(mode(n))//'"']))
    call save_shared_grid(fx, copy)
    call EOS_init(fx%PF, EOS, fx%US)
    allocate(a(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 6, 3), source=0.0)
    do k=1,6 ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      ig = gi(fx%G, i) ; jg = gj(fx%G, j)
      a(i,j,k,1) = -1.0 - 0.1*real(k) - 0.01*real(ig) - 0.001*real(jg)
      a(i,j,k,2) = 33.9 + 0.05*real(k) + 0.01*real(ig) + 0.001*real(jg)
      a(i,j,k,3) = -real(k-1) * (200.0 - 10.0*real(ig) + 5.0*real(jg))
    enddo ; enddo ; enddo
    call write_grid_file(fx, "user_init3_isomip.nc", [character(len=8) :: "Temp", "Salt", "eta"], "LLi", a)
    allocate(tv%T(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
    allocate(tv%S(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, 5), source=0.0)
    tv%eqn_of_state => EOS
    call alloc2(fx%G, depth, 1000.0*fx%US%m_to_Z)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      ig = gi(fx%G, i) ; jg = gj(fx%G, j)
      fx%G%geoLonT(i,j) = lons(ig,jg) ; depth(i,j) = depths(ig,jg)*fx%US%m_to_Z
      rate(ig,jg) = 0.0
      if ((depths(ig,jg) > 5.0) .and. (lons(ig,jg) >= 790.0) .and. (lons(ig,jg) <= 800.0)) &
        rate(ig,jg) = 0.5 * (lons(ig,jg) - 790.0) / 10.0
    enddo ; enddo
    n_want = count(rate > 0.0)
    ! The layer densities of the density coordinate, with interfaces outside the range of the sponge densities
    rho_sur = 1000.0 - 0.2*t_sur + 0.8*s_sur ; rho_bot = 1000.0 - 0.2*t_bot + 0.8*s_bot
    rlay = rho_sur + (rho_bot - rho_sur) * [-0.3, 0.1, 0.5, 0.9, 1.3]
    fx%GV%Rlay(:) = rlay(:) * fx%US%kg_m3_to_R
    CSp => NULL() ; ACSp => NULL()
    call ISOMIP_initialize_sponges(fx%G, fx%GV, fx%US, tv, depth, fx%PF, (n /= 5), CSp, ACSp)
    if (n /= 5) then
      call check(error, associated(ACSp), more="ISOMIP sponge: the ALE sponge is allocated, "//trim(mode(n)))
      if (associated(ACSp)) then
        call check(error, ACSp%num_col, n_want, more="ISOMIP sponge: the number of columns in the sponge, "// &
                   trim(mode(n)))
        do c=1,min(ACSp%num_col, n_want)
          ig = gi(fx%G, ACSp%col_i(c)) ; jg = gj(fx%G, ACSp%col_j(c)) ; dm = depths(ig,jg)
          call check_pt(error, ACSp%Iresttime_col(c)*fx%US%s_to_T*86400.0, rate(ig,jg), 1.0e-12, &
                        "ISOMIP sponge: the damping rate [day-1], "//trim(mode(n)))
          select case (n)
            case (1) ; dz(:) = dm / 5.0
            case (4)
              e0(1) = 0.0 ; e0(6) = -1000.0
              do k=2,5
                e0(k) = max(-1000.0, min(0.0, -1000.0 * (0.5*(rlay(k-1) + rlay(k)) - rho_sur) / (rho_bot - rho_sur)))
              enddo
              call thicknesses_from_targets(e0, dm, fx%GV%Angstrom_Z*fx%US%Z_to_m, dz)
            case default
              do k=1,6 ; e0(k) = -200.0*real(k-1) ; enddo
              call thicknesses_from_targets(e0, dm, 2.0, dz)
          end select
          call layer_centers(dz, dm, zc)
          do k=1,5
            call check_pt(error, ACSp%Ref_dz%p(k,c)*fx%US%Z_to_m, dz(k), 1.0e-9, &
                          "ISOMIP sponge: target thickness [m], "//trim(mode(n)), scale=200.0)
            call check_pt(error, ACSp%Ref_val(1)%p(k,c)*fx%US%C_to_degC, t_sur + ((t_sur - t_bot)/1000.0)*zc(k), &
                          1.0e-9, "ISOMIP sponge: temperature target [degC], "//trim(mode(n)))
            call check_pt(error, ACSp%Ref_val(2)%p(k,c)*fx%US%S_to_ppt, s_sur + ((s_sur - s_bot)/1000.0)*zc(k), &
                          1.0e-9, "ISOMIP sponge: salinity target [ppt], "//trim(mode(n)), scale=34.0)
          enddo
        enddo
      endif
    else
      call check(error, associated(CSp), more="ISOMIP sponge: the layer-mode sponge is allocated")
      if (associated(CSp)) then
        call check(error, CSp%num_col, n_want, more="ISOMIP layer sponge: the number of columns in the sponge")
        do c=1,min(CSp%num_col, n_want)
          i = CSp%col_i(c) ; j = CSp%col_j(c)
          call check_pt(error, CSp%Iresttime_col(c)*fx%US%s_to_T*86400.0, rate(gi(fx%G, i),gj(fx%G, j)), 1.0e-12, &
                        "ISOMIP layer sponge: the damping rate [day-1]")
          do k=1,6
            call check_pt(error, CSp%Ref_eta(k,c)*fx%US%Z_to_m, a(i,j,k,3), 1.0e-12, &
                          "ISOMIP layer sponge: target interface height [m]", scale=200.0)
          enddo
          do k=1,5
            call check_pt(error, CSp%Ref_val(1)%p(k,c)*fx%US%C_to_degC, a(i,j,k,1), 1.0e-12, &
                          "ISOMIP layer sponge: temperature target [degC]")
            call check_pt(error, CSp%Ref_val(2)%p(k,c)*fx%US%S_to_ppt, a(i,j,k,2), 1.0e-12, &
                          "ISOMIP layer sponge: salinity target [ppt]", scale=34.0)
          enddo
        enddo
      endif
    endif
    deallocate(a, depth, tv%T, tv%S)
    call restore_shared_grid(fx, copy)
    call test_fixture_end(fx)
  enddo
end subroutine test_isomip_sponge

!> The user open boundary routine only logs its version, so the thermodynamics and the (absent) boundaries are
!! unchanged.
subroutine test_user_obc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(thermo_var_ptrs) :: tv ! The thermodynamics structure
  type(ocean_OBC_type), pointer :: OBC => NULL() ! The open boundaries
  type(tracer_registry_type), pointer :: tr_Reg => NULL() ! The tracer registry
  real, target :: T(1,1,1) ! A temperature, to check that it is untouched [C ~> degC]

  call test_fixture_init(fx, "user_init3_obc")
  T(1,1,1) = 3.0 ; tv%T => T
  call USER_set_OBC_data(OBC, tv, fx%G, fx%GV, fx%PF, tr_Reg)
  call check(error, associated(OBC), .false., more="user OBC: no open boundary structure is created")
  call check_real(error, tv%T(1,1,1), 3.0, thr=0.0, more="user OBC: the temperature is unchanged")
  call test_fixture_end(fx)
end subroutine test_user_obc

end module MOM_user_init3_tests
