! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the surface wave interface: its initialization, the Stokes drift profiles and the Langmuir number
!! that they give, the empirical Li and Fox-Kemper (2017) and Donelan et al. (1985) wave models, and the
!! Stokes-Coriolis, Stokes mixing and Stokes pressure gradient terms.
!!
!! Most tests use the shared grid of the test fixture, with horizontally uniform columns of five layers that are
!! 1, 2, 3, 4 and 10 m thick, so that layer averages can be found by hand.  Others use columns, surface bands,
!! velocities and viscosities that vary in both horizontal directions, with values that are periodic in x like the
!! grid, so that the averages to velocity and tracer points and the halo updates are checked.  A monochromatic band
!! of surface Stokes drift U0 and wavenumber k has the profile U0 exp(2 k z), whose average over a layer between
!! depths z_top and z_bot is U0 (exp(2 k z_top) - exp(2 k z_bot)) / (2 k (z_top - z_bot)).  The Langmuir number is
!! sqrt(u_star / u_stokes) of the surface-layer average of the Stokes drift, with the small background Stokes
!! drift in the denominator, bounded below by MIN_LANGMUIR.  Expected values are in MKS units and are converted
!! with the unit scaling of the fixture, so that running the suite with dimensional rescaling tests dimensional
!! consistency.
!!
!! collect_bug_tests has the checks of known source bugs, which fail until these are fixed; the program that runs
!! them (test_MOM_wave_interface_bugs) fails on purpose.
module MOM_wave_interface_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : read_var, missing
use MOM_forcing_type, only : mech_forcing
use MOM_grid, only : ocean_grid_type
use MOM_restart, only : MOM_restart_CS, restart_init, restart_end
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, nc_check, remove_files
use MOM_time_manager, only : set_time, set_calendar_type, GREGORIAN
use MOM_wave_interface, only : wave_parameters_CS, MOM_wave_interface_init, query_wave_properties
use MOM_wave_interface, only : Update_Surface_Waves, Update_Stokes_Drift, get_Langmuir_Number, Stokes_PGF
use MOM_wave_interface, only : StokesMixing, CoriolisStokes, Waves_end, get_wave_method, waves_register_restarts
use MOM_wave_interface, only : get_StokesSL_LiFoxKemper, Get_SL_Average_Prof, Get_SL_Average_Band, DHH85_mid
use MOM_wave_interface, only : ust_2_u10_coare3p5, one_minus_exp_x, one_minus_exp
use netcdf, only : nf90_create, nf90_def_dim, nf90_def_var, nf90_put_att, nf90_enddef, nf90_put_var, nf90_close
use netcdf, only : nf90_open, NF90_CLOBBER, NF90_DOUBLE, NF90_UNLIMITED, NF90_NOWRITE, NF90_NOERR
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests, collect_dataover_tests, collect_bug_tests

integer, parameter :: nz = 5 !< The number of layers in the fixture grid
real, parameter :: dz_m(nz) = [1.0, 2.0, 3.0, 4.0, 10.0] !< The layer thicknesses of the test columns [m]
real, parameter :: g_mks = 9.80 !< The gravitational acceleration of the fixture [m s-2]
real, parameter :: Rho0_mks = 1035.0 !< The Boussinesq reference density of the fixture [kg m-3]
real, parameter :: pi = 3.14159265358979323846 !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: ustar_mks = 0.01 !< The friction velocity used in the Langmuir number tests [m s-1]
real, parameter :: La_Stk_bg = 1.0e-10 !< The default background Stokes velocity in the Langmuir number [m s-1]
real, parameter :: La_min = 0.05 !< The default minimum Langmuir number [nondim]
real, parameter :: kw_file(2) = [0.05, 0.4] !< The wavenumbers of the bands of the data file [m-1]
real, parameter :: fr_file(2) = [0.1, 0.3] !< The frequencies of the bands of the data file [s-1]
real, parameter :: dz_pgf(nz) = [0.05, 1.0, 3.0, 6.0, 15.0] !< The layer thicknesses of the columns of the Stokes
                                       !! pressure tests before their horizontal variation, with a top layer that is
                                       !! thinner than the 0.1 m floor of the original expressions [m]
real, parameter :: dz_col(nz) = [0.01, 1.0, 4.0, 10.0, 50.0] !< The layer thicknesses of the column of the
                                       !! example of the Stokes pressure in #419, from 1 cm to 50 m [m]

contains

!> Collect the tests of the wave interface
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("no waves requested leaves the control structure untouched", test_init_unused), &
    new_unittest("init reads and rescales the options of each wave method", test_init_methods), &
    new_unittest("init reads the Stokes terms, the Langmuir number options and the DDT arrays", test_init_options), &
    new_unittest("the test profile decays as exp(4 pi z / wavelength) between layer midpoints", test_test_profile), &
    new_unittest("surface bands give the analytic layer averaged Stokes drift and Langmuir number", test_surfbands), &
    new_unittest("columns that vary horizontally are averaged to velocity and tracer points, with halos", &
                 test_uneven_columns), &
    new_unittest("answer dates before 2023 average thick layers and use the midpoint in thin ones", test_old_dates), &
    new_unittest("frequency partitioned bands equal wavenumber bands with k = omega**2 / g", test_freq_mode), &
    new_unittest("the Langmuir number is sqrt(ustar / Stokes) with the documented limits", test_langmuir_limits), &
    new_unittest("misalignment between shear and waves increases the Langmuir number as documented", test_misalign), &
    new_unittest("the Langmuir number averages a profile over the averaging depth", test_la_profile), &
    new_unittest("Li and Fox-Kemper 2017 Stokes drift follows the documented formulas", test_lf17), &
    new_unittest("Li and Fox-Kemper 2017 answer dates agree and the wind speed solves the COARE relation", &
                 test_lf17_dates), &
    new_unittest("Li and Fox-Kemper 2017 uses its parameters, and both branches of its average are accurate", &
                 test_lf17_params), &
    new_unittest("the Donelan et al. 1985 spectrum gives the Stokes drift of its integral", test_dhh85), &
    new_unittest("surface bands from the coupler forcing are interpolated to velocity points", test_coupler), &
    new_unittest("a horizontally uniform Stokes field gives no Stokes pressure gradient force", test_pgf_uniform), &
    new_unittest("the Stokes pressure gradient force is the difference of one pressure field", &
                 test_pgf_pressure_field), &
    new_unittest("the Coriolis-Stokes acceleration is f cross the Stokes drift", test_coriolis_stokes), &
    new_unittest("Stokes mixing moves momentum down the Stokes shear with the viscosity at each interface", &
                 test_stokes_mixing), &
    new_unittest("the Stokes drift tendency is updated only on dynamics steps", test_ddt), &
    new_unittest("the wave properties are queried and the control structure is freed", test_query_end), &
    new_unittest("the exponential helper functions are accurate for small arguments", test_helpers) ]
end subroutine collect_tests

!> Collect the test of the diagnostics of the wave interface
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics are registered, posted and written with the expected values", &
                         test_diagnostics) ]
end subroutine collect_diag_tests

!> Collect the checks of known bugs in the wave interface, which fail until the bugs are fixed.  Each test cites
!! the issue that it checks.
subroutine collect_bug_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("the Stokes pressure of a layer is the layer mean of the pressure anomaly (#419)", &
                 test_bug_pgf_layer_mean), &
    new_unittest("splitting a band into two equal bands leaves the Stokes pressure force unchanged "// &
                 "(#419)", test_bug_pgf_bands), &
    new_unittest("the Stokes pressure force is minus the gradient of the pressure anomaly (#420)", &
                 test_bug_pgf_sign), &
    new_unittest("Stokes mixing conserves the momentum of a column (#423)", test_bug_stokes_mixing), &
    new_unittest("the two branches of the Li and Fox-Kemper average agree where they meet (#424)", &
                 test_bug_lf17_branches) ]
end subroutine collect_bug_tests

!> Collect the tests of the wave interface that read the Stokes drift of surface bands with data override.  The
!! data table of the data override is read once by a program, so these tests are in a program of their own.
subroutine collect_dataover_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("surface bands from a file by data override, in wavenumbers", test_dataover_wavenumber), &
    new_unittest("surface bands from a file by data override, in frequencies and homogenized", test_dataover_freq) ]
end subroutine collect_dataover_tests

!> Set up a test with the parameters of the wave interface, and initialize the wave control structure.  Waves
!! are used, and the lines that the test gives follow.
subroutine setup_waves(fx, name, lines, CS)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  character(len=*),        intent(in)  :: name  !< A name for the test
  character(len=*),        intent(in)  :: lines(:) !< The parameters of the test, as lines of MOM_input
  type(wave_parameters_CS), pointer    :: CS !< The wave control structure, which is allocated

  call test_fixture_init(fx, name, ([ character(len=80) :: 'USE_WAVES = True', lines ]))
  allocate(CS)
  call MOM_wave_interface_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, CS, fx%diag)
end subroutine setup_waves

!> Set up the wave interface with prescribed surface bands: 2 bands with wavenumbers of 0.05 and 0.4 m-1 and
!! Stokes drifts of (0.08, 0.04) m s-1 in x and (0.02, 0.01) m s-1 in y.
subroutine setup_bands(fx, name, CS, extra)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  character(len=*),        intent(in)  :: name  !< A name for the test
  type(wave_parameters_CS), pointer    :: CS !< The wave control structure, which is allocated
  character(len=*), optional, intent(in) :: extra(:) !< Further parameters of the test

  if (present(extra)) then
    call setup_waves(fx, name, ([ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
        'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 2', 'SURFBAND_WAVENUMBERS = 0.05, 0.4', &
        'SURFBAND_STOKES_X = 0.08, 0.04', 'SURFBAND_STOKES_Y = 0.02, 0.01', extra ]), CS)
  else
    call setup_waves(fx, name, [ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
        'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 2', 'SURFBAND_WAVENUMBERS = 0.05, 0.4', &
        'SURFBAND_STOKES_X = 0.08, 0.04', 'SURFBAND_STOKES_Y = 0.02, 0.01' ], CS)
  endif
end subroutine setup_bands

!> Release the control structure of a test and its fixture
subroutine finish(fx, CS)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(wave_parameters_CS), pointer :: CS !< The wave control structure, which is deallocated

  call Waves_end(CS)
  call test_fixture_end(fx)
end subroutine finish

!> Fill the layer thicknesses of the test columns [Z ~> m] and a uniform friction velocity [Z T-1 ~> m s-1]
subroutine columns(fx, dz, ustar, ustar_val)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real, allocatable, intent(out) :: dz(:,:,:) !< The layer thicknesses [Z ~> m]
  real, allocatable, intent(out) :: ustar(:,:) !< The friction velocity [Z T-1 ~> m s-1]
  real, optional,    intent(in)  :: ustar_val !< The friction velocity [m s-1], ustar_mks by default
  integer :: k

  allocate(dz(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz))
  do k=1,nz ; dz(:,:,k) = dz_m(k) * fx%US%m_to_Z ; enddo
  allocate(ustar(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  ustar(:,:) = ustar_mks * (fx%US%m_to_Z * fx%US%T_to_s)
  if (present(ustar_val)) ustar(:,:) = ustar_val * (fx%US%m_to_Z * fx%US%T_to_s)
end subroutine columns

!> The layer average of the profile U0 exp(2 k z) of a band [m s-1], with the layer top at depth -zt
real function band_avg(U0, kw, zt, thick)
  real, intent(in) :: U0    !< The surface Stokes drift of the band [m s-1]
  real, intent(in) :: kw    !< The wavenumber of the band [m-1]
  real, intent(in) :: zt    !< The depth of the layer top, positive downward [m]
  real, intent(in) :: thick !< The layer thickness [m]

  band_avg = U0 * (exp(-2.0*kw*zt) - exp(-2.0*kw*(zt+thick))) / (2.0 * kw * thick)
end function band_avg

!> The average of the Stokes drift of two bands over the top avg_depth [m] from their surface values [m s-1]
real function sl_avg_bands(U0, kw, avg_depth)
  real, intent(in) :: U0(2) !< The surface Stokes drift of the bands [m s-1]
  real, intent(in) :: kw(2) !< The wavenumbers of the bands [m-1]
  real, intent(in) :: avg_depth !< The depth to average over [m]
  integer :: b

  sl_avg_bands = 0.0
  do b=1,2 ; sl_avg_bands = sl_avg_bands + band_avg(U0(b), kw(b), 0.0, avg_depth) ; enddo
end function sl_avg_bands

!> Check that a value matches the expected value to a relative tolerance of 1e-12, for values that are only
!! changed by unit conversions and a few operations.
subroutine check_rel(error, actual, expected, more)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  real,             intent(in) :: actual   !< The value being tested [A]
  real,             intent(in) :: expected !< The expected value [A]
  character(len=*), intent(in) :: more     !< Context added to any failure message

  call check_real(error, actual, expected, more=more, thr=1.0e-12, rel=.true.)
end subroutine check_rel

!> The zonal index (1 to 4) in the global domain of a tracer point, or of the velocity point east of it.  It is
!! periodic, like the grid, so that fields that are functions of it have the same values in the halos as at the
!! points of the domain that the halo updates copy.
integer function gi(G, i)
  type(ocean_grid_type), intent(in) :: G !< The ocean grid
  integer,               intent(in) :: i !< The local zonal index

  gi = modulo(i - G%isc, G%iec - G%isc + 1) + 1
end function gi

!> The meridional index in the global domain of a tracer point, or of the velocity point north of it
integer function gj(G, j)
  type(ocean_grid_type), intent(in) :: G !< The ocean grid
  integer,               intent(in) :: j !< The local meridional index

  gj = j - G%jsc + 1
end function gj

!> The factor [nondim] by which the thicknesses of the column at the global indices ig and jg differ from those of
!! the uniform columns in the tests with uneven columns
real function col_factor(ig, jg)
  integer, intent(in) :: ig !< The zonal index in the global domain
  integer, intent(in) :: jg !< The meridional index in the global domain

  col_factor = 1.0 + 0.1 * real(ig) + 0.05 * real(jg)
end function col_factor

!> The friction velocity [m s-1] of the column at the global indices ig and jg in the tests with uneven columns
real function col_ustar(ig, jg)
  integer, intent(in) :: ig !< The zonal index in the global domain
  integer, intent(in) :: jg !< The meridional index in the global domain

  col_ustar = ustar_mks * (1.0 + 0.2 * real(ig) - 0.1 * real(jg))
end function col_ustar

!> Fill the thicknesses [Z ~> m] of columns whose layers are the given thicknesses times col_factor, which varies in
!! both horizontal directions, and the friction velocities [Z T-1 ~> m s-1] of col_ustar, over the data domain
subroutine uneven_columns(fx, dzk, dz, ustar)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,              intent(in)  :: dzk(nz)   !< The layer thicknesses before the horizontal variation [m]
  real, allocatable, intent(out) :: dz(:,:,:) !< The layer thicknesses [Z ~> m]
  real, allocatable, intent(out) :: ustar(:,:) !< The friction velocity [Z T-1 ~> m s-1]
  integer :: i, j, k

  allocate(dz(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz))
  allocate(ustar(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    do k=1,nz
      dz(i,j,k) = dzk(k) * col_factor(gi(fx%G,i), gj(fx%G,j)) * fx%US%m_to_Z
    enddo
    ustar(i,j) = col_ustar(gi(fx%G,i), gj(fx%G,j)) * (fx%US%m_to_Z * fx%US%T_to_s)
  enddo ; enddo
end subroutine uneven_columns

!> The thicknesses [m] of the uneven columns averaged to the velocity point between the columns at the global
!! indices (ig1, jg1) and (ig2, jg2)
subroutine face_thicknesses(dzk, ig1, jg1, ig2, jg2, dzf)
  real,    intent(in)  :: dzk(nz) !< The layer thicknesses before the horizontal variation [m]
  integer, intent(in)  :: ig1     !< The zonal index of the first column in the global domain
  integer, intent(in)  :: jg1     !< The meridional index of the first column in the global domain
  integer, intent(in)  :: ig2     !< The zonal index of the second column in the global domain
  integer, intent(in)  :: jg2     !< The meridional index of the second column in the global domain
  real,    intent(out) :: dzf(nz) !< The thicknesses at the velocity point [m]
  integer :: k

  do k=1,nz
    dzf(k) = 0.5 * (dzk(k) * col_factor(ig1, jg1) + dzk(k) * col_factor(ig2, jg2))
  enddo
end subroutine face_thicknesses

!> The surface Stokes drift [m s-1] of band b (of 2) in direction dir (1 for x, 2 for y) at the velocity point
!! with global indices ig and jg in the tests with uneven columns
real function uneven_band(b, dir, ig, jg)
  integer, intent(in) :: b   !< The band
  integer, intent(in) :: dir !< The direction, 1 for x and 2 for y
  integer, intent(in) :: ig  !< The zonal index in the global domain
  integer, intent(in) :: jg  !< The meridional index in the global domain
  real, parameter :: ux(2) = [0.08, 0.04], uy(2) = [0.02, 0.01] ! The surface Stokes drift of the bands [m s-1]

  if (dir == 1) then
    uneven_band = ux(b) * (1.0 + 0.2 * real(ig) + 0.1 * real(jg))
  else
    uneven_band = uy(b) * (1.0 + 0.15 * real(ig) - 0.1 * real(jg))
  endif
end function uneven_band

!> The reference value of (1 - exp(-x))/x [nondim] for x > 0, without cancellation for small x
real function ref_omexp_x(x)
  real, intent(in) :: x !< The argument [nondim]

  ref_omexp_x = ref_omexp(x) / x
end function ref_omexp_x

!> Without USE_WAVES or USE_LA_LI2016, the initialization returns at once, but the statistical Langmuir number
!! option sets the LF17 method and its parameters without enabling the waves
subroutine test_init_unused(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure

  call test_fixture_init(fx, "waves_unused")
  allocate(CS)
  call MOM_wave_interface_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, CS, fx%diag)
  call check(error, CS%UseWaves, .false., more="waves are not used by default")
  call check(error, CS%WaveMethod, -99, more="no wave method is set")
  call check(error, get_wave_method(CS), "EMPTY", more="the null wave method has the name EMPTY")
  call check(error, allocated(CS%Us_x), .false., more="no Stokes drift is allocated")
  call Waves_end(CS)
  call check(error, associated(CS), .false., more="Waves_end frees the control structure")
  call check(error, get_wave_method(CS), "EMPTY", more="an unassociated control structure has no wave method")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "waves_statistical", [ character(len=80) :: 'USE_LA_LI2016 = True', &
      'RHO_AIR = 1.3', 'VISCOSITY_AIR = 2.0e-6', 'VON_KARMAN_WAVES = 0.41', 'RHO_SFC_WAVES = 1025.0', &
      'WAVE_HEIGHT_SCALE_FACTOR = 0.03', 'CHARNOCK_MIN = 0.03', 'CHARNOCK_SLOPE_U10 = 0.002', &
      'CHARNOCK_0_WIND_INTERCEPT = -0.006', 'LA_DEPTH_RATIO = 0.1', 'LA_DEPTH_MIN = 0.5' ])
  allocate(CS)
  call MOM_wave_interface_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, CS, fx%diag)
  call check(error, CS%UseWaves, .false., more="USE_LA_LI2016 alone does not enable the waves")
  call check(error, CS%WaveMethod, 3, more="the statistical Langmuir number uses the LF17 method")
  call check(error, get_wave_method(CS), "LF17", more="LF17 name")
  call check_rel(error, CS%rho_air * fx%US%R_to_kg_m3, 1.3, "air density [kg m-3]")
  call check_rel(error, CS%nu_air / fx%US%m2_s_to_Z2_T, 2.0e-6, "air viscosity [m2 s-1]")
  call check_rel(error, CS%vonKar, 0.41, "von Karman constant")
  call check_rel(error, CS%rho_ocn * fx%US%R_to_kg_m3, 1025.0, "ocean surface density [kg m-3]")
  call check_rel(error, CS%SWH_from_u10sq / (fx%US%m_to_Z * fx%US%L_T_to_m_s**2), 0.03, &
                 "wave height factor [s2 m-1]")
  call check_rel(error, CS%Charnock_min, 0.03, "minimum Charnock coefficient")
  call check_rel(error, CS%Charnock_slope_U10 / fx%US%L_T_to_m_s, 0.002, "Charnock slope [s m-1]")
  call check_rel(error, CS%Charnock_intercept, -0.006, "Charnock intercept")
  call check_rel(error, CS%LA_FracHBL, 0.1, "averaging depth ratio")
  call check_rel(error, CS%LA_HBL_min * fx%US%Z_to_m, 0.5, "minimum averaging depth [m]")
  deallocate(CS)
  call test_fixture_end(fx)

  call test_fixture_init(fx, "waves_statistical_defaults", [ character(len=80) :: 'USE_LA_LI2016 = True' ])
  allocate(CS)
  call MOM_wave_interface_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, CS, fx%diag)
  call check_rel(error, CS%rho_air * fx%US%R_to_kg_m3, 1.225, "default air density [kg m-3]")
  call check_rel(error, CS%nu_air / fx%US%m2_s_to_Z2_T, 1.0e-6, "default air viscosity [m2 s-1]")
  call check_rel(error, CS%vonKar, 0.4, "default von Karman constant")
  call check_rel(error, CS%rho_ocn, fx%GV%Rho0, "default ocean surface density is RHO_0")
  call check_rel(error, CS%SWH_from_u10sq / (fx%US%m_to_Z * fx%US%L_T_to_m_s**2), 0.0246, &
                 "default wave height factor [s2 m-1]")
  call check_rel(error, CS%Charnock_min, 0.028, "default minimum Charnock coefficient")
  call check_rel(error, CS%Charnock_slope_U10 / fx%US%L_T_to_m_s, 0.0017, "default Charnock slope [s m-1]")
  call check_rel(error, CS%Charnock_intercept, -0.005, "default Charnock intercept")
  call check_rel(error, CS%LA_FracHBL, 0.04, "default averaging depth ratio")
  call check_rel(error, CS%LA_HBL_min * fx%US%Z_to_m, 0.1, "default minimum averaging depth [m]")
  deallocate(CS)
  call test_fixture_end(fx)
end subroutine test_init_unused

!> The options of each wave method are read, and the values with dimensions are rescaled
subroutine test_init_methods(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real :: kw(3) ! The wavenumbers returned by the query [m-1]
  real :: kz(3) ! The wavenumbers returned by the query in rescaled units [Z-1 ~> m-1]
  integer :: nb

  call setup_waves(fx, "waves_testprof", [ character(len=80) :: 'WAVE_METHOD = "TEST_PROFILE"', &
      'TP_STKX_SURF = 0.2', 'TP_STKY_SURF = 0.05', 'TP_WVL = 30.0' ], CS)
  call check(error, CS%UseWaves, more="waves are used")
  call check(error, CS%WaveMethod, 0, more="test profile method")
  call check(error, get_wave_method(CS), "TEST_PROFILE", more="test profile name")
  call check_rel(error, CS%TP_STKX0 * fx%US%L_T_to_m_s, 0.2, "test profile zonal Stokes drift [m s-1]")
  call check_rel(error, CS%TP_STKY0 * fx%US%L_T_to_m_s, 0.05, "test profile meridional Stokes drift [m s-1]")
  call check_rel(error, CS%TP_WVL * fx%US%Z_to_m, 30.0, "test profile wavelength [m]")
  call check(error, allocated(CS%Us_x) .and. allocated(CS%Us_y), more="the Stokes drift profiles are allocated")
  call check(error, allocated(CS%La_turb) .and. allocated(CS%US0_x) .and. allocated(CS%US0_y), &
             more="the surface Stokes drift and Langmuir number are allocated")
  call check(error, allocated(CS%KvS), .false., more="there is no Stokes viscosity without Stokes mixing")
  call finish(fx, CS)

  call setup_waves(fx, "waves_testprof_defaults", [ character(len=80) :: 'WAVE_METHOD = "TEST_PROFILE"' ], CS)
  call check_rel(error, CS%TP_STKX0 * fx%US%L_T_to_m_s, 0.1, "default test profile zonal Stokes drift [m s-1]")
  call check_rel(error, CS%TP_STKY0 * fx%US%L_T_to_m_s + 1.0, 1.0, "default test profile meridional Stokes drift")
  call check_rel(error, CS%TP_WVL * fx%US%Z_to_m, 50.0, "default test profile wavelength [m]")
  call finish(fx, CS)

  call setup_bands(fx, "waves_bands_input", CS)
  call check(error, CS%WaveMethod, 1, more="surface bands method")
  call check(error, get_wave_method(CS), "SURFACE_BANDS", more="surface bands name")
  call check(error, CS%DataSource, 3, more="prescribed input source")
  call check(error, CS%PartitionMode, 0, more="wavenumber partition")
  call check(error, CS%NumBands, 2, more="number of bands")
  call check_rel(error, CS%WaveNum_Cen(1) * fx%US%m_to_Z, 0.05, "first wavenumber [m-1]")
  call check_rel(error, CS%WaveNum_Cen(2) * fx%US%m_to_Z, 0.4, "second wavenumber [m-1]")
  call check_rel(error, CS%PrescribedSurfStkX(1) * fx%US%L_T_to_m_s, 0.08, "first zonal Stokes drift [m s-1]")
  call check_rel(error, CS%PrescribedSurfStkX(2) * fx%US%L_T_to_m_s, 0.04, "second zonal Stokes drift [m s-1]")
  call check_rel(error, CS%PrescribedSurfStkY(1) * fx%US%L_T_to_m_s, 0.02, "first meridional Stokes drift [m s-1]")
  call check_rel(error, CS%PrescribedSurfStkY(2) * fx%US%L_T_to_m_s, 0.01, "second meridional Stokes drift [m s-1]")
  call check(error, size(CS%STKx0, 3), 2, more="surface Stokes drift has a layer for each band")
  call query_wave_properties(CS, NumBands=nb, Wavenumbers=kw)
  call check(error, nb, 2, more="queried number of bands")
  call check_rel(error, kw(1) * fx%US%m_to_Z, 0.05, "queried first wavenumber, rescaled units [m-1]")
  call query_wave_properties(CS, Wavenumbers=kw, US=fx%US)
  call check_real_array(error, kw(1:2), [0.05, 0.4], more="queried wavenumbers in MKS units [m-1]", thr=1.0e-12)
  call query_wave_properties(CS, Wavenumbers=kz)
  call check_rel(error, kz(2), CS%WaveNum_Cen(2), "queried wavenumber without scaling is the stored one")
  call finish(fx, CS)

  call setup_waves(fx, "waves_bands_defaults", [ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
      'SURFBAND_SOURCE = "INPUT"' ], CS)
  call check(error, CS%NumBands, 1, more="one band by default")
  call check_rel(error, CS%WaveNum_Cen(1) * fx%US%m_to_Z, 0.12566, "default wavenumber [m-1]")
  call check_rel(error, CS%PrescribedSurfStkX(1) * fx%US%L_T_to_m_s, 0.15, "default zonal Stokes drift [m s-1]")
  call check_rel(error, CS%PrescribedSurfStkY(1) * fx%US%L_T_to_m_s + 1.0, 1.0, "default meridional Stokes drift")
  call check(error, CS%Homogenize_Surfbands, .false., more="no homogenization by default")
  call finish(fx, CS)

  call setup_waves(fx, "waves_bands_coupler", [ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
      'SURFBAND_SOURCE = "COUPLER"', 'STK_BAND_COUPLER = 3', 'SURFBAND_WAVENUMBERS = 0.1, 0.2, 0.3' ], CS)
  call check(error, CS%DataSource, 2, more="coupler source")
  call check(error, CS%NumBands, 3, more="number of coupler bands")
  call check_rel(error, CS%WaveNum_Cen(3) * fx%US%m_to_Z, 0.3, "third coupler wavenumber [m-1]")
  call check(error, allocated(CS%UStk_Hb) .and. allocated(CS%VStk_Hb) .and. allocated(CS%Omega_w2x), &
             more="coupler bands are allocated")
  call check(error, size(CS%UStk_Hb, 3), 3, more="the band spectrum has a layer for each band")
  call finish(fx, CS)

  call setup_waves(fx, "waves_dhh85", [ character(len=80) :: 'WAVE_METHOD = "DHH85"', 'DHH85_AGE_FP = True', &
      'DHH85_AGE = 1.5', 'DHH85_WIND = 12.0', 'DHH85_MIN_WAVE_FREQ = 0.2', 'DHH85_MAX_WAVE_FREQ = 8.0', &
      'STATIC_DHH85 = True' ], CS)
  call check(error, CS%WaveMethod, 2, more="DHH85 method")
  call check(error, get_wave_method(CS), "DHH85", more="DHH85 name")
  call check(error, CS%WaveAgePeakFreq, more="wave age sets the peak frequency")
  call check(error, CS%StaticWaves, more="static waves")
  call check_rel(error, CS%WaveAge, 1.5, "wave age")
  call check_rel(error, CS%WaveWind * fx%US%L_T_to_m_s, 12.0, "wind speed [m s-1]")
  call check_rel(error, CS%omega_min / fx%US%T_to_s, 0.2, "minimum frequency [s-1]")
  call check_rel(error, CS%omega_max / fx%US%T_to_s, 8.0, "maximum frequency [s-1]")
  call finish(fx, CS)

  call setup_waves(fx, "waves_dhh85_defaults", [ character(len=80) :: 'WAVE_METHOD = "DHH85"' ], CS)
  call check(error, CS%WaveAgePeakFreq, .false., more="default peak frequency")
  call check_rel(error, CS%WaveAge, 1.2, "default wave age")
  call check_rel(error, CS%WaveWind * fx%US%L_T_to_m_s, 10.0, "default wind speed [m s-1]")
  call check_rel(error, CS%omega_min / fx%US%T_to_s, 0.1, "default minimum frequency [s-1]")
  call check_rel(error, CS%omega_max / fx%US%T_to_s, 10.0, "default maximum frequency [s-1]")
  call check(error, CS%StaticWaves, .false., more="default is to update the waves")
  call finish(fx, CS)

  call setup_waves(fx, "waves_lf17", [ character(len=80) :: 'WAVE_METHOD = "LF17"' ], CS)
  call check(error, CS%WaveMethod, 3, more="LF17 method")
  call check_rel(error, CS%vonKar, 0.4, "von Karman constant of the waves")
  call finish(fx, CS)

  call setup_waves(fx, "waves_efactor", [ character(len=80) :: 'WAVE_METHOD = "EFACTOR"' ], CS)
  call check(error, CS%WaveMethod, 4, more="EFACTOR method")
  call check(error, get_wave_method(CS), "EFACTOR", more="EFACTOR name")
  call finish(fx, CS)
end subroutine test_init_methods

!> The Stokes terms, the Langmuir number options and the arrays of the Stokes drift tendency are read
subroutine test_init_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure

  call setup_waves(fx, "waves_flags", [ character(len=80) :: 'WAVE_METHOD = "EFACTOR"', 'STOKES_VF = True', &
      'PASSIVE_STOKES_VF = True', 'STOKES_PGF = True', 'ROBUST_STOKES_PGF = False', 'PASSIVE_STOKES_PGF = True', &
      'STOKES_DDT = True', 'PASSIVE_STOKES_DDT = True', 'LA_MISALIGNMENT = True', 'MIN_LANGMUIR = 0.1', &
      'LANGMUIR_STOKES_BACKGROUND = 1.0e-6', 'LA_DEPTH_RATIO = 0.08', 'LA_DEPTH_MIN = 0.3', &
      'WAVE_INTERFACE_ANSWER_DATE = 20221231' ], CS)
  call check(error, CS%Stokes_VF, more="Stokes vortex force")
  call check(error, CS%Passive_Stokes_VF, more="passive Stokes vortex force")
  call check(error, CS%Stokes_PGF, more="Stokes pressure gradient force")
  call check(error, CS%robust_Stokes_PGF, .false., more="non-robust Stokes pressure gradient force")
  call check(error, CS%Passive_Stokes_PGF, more="passive Stokes pressure gradient force")
  call check(error, CS%Stokes_DDT, more="Stokes tendency")
  call check(error, CS%Passive_Stokes_DDT, more="passive Stokes tendency")
  call check(error, CS%LA_Misalignment, more="misalignment")
  call check_rel(error, CS%La_min, 0.1, "minimum Langmuir number")
  call check_rel(error, CS%La_Stk_backgnd * fx%US%L_T_to_m_s, 1.0e-6, "background Stokes drift [m s-1]")
  call check_rel(error, CS%LA_FracHBL, 0.08, "averaging depth ratio")
  call check_rel(error, CS%LA_HBL_min * fx%US%Z_to_m, 0.3, "minimum averaging depth [m]")
  call check(error, CS%answer_date, 20221231, more="answer date")
  call check(error, allocated(CS%ddt_Us_x) .and. allocated(CS%ddt_Us_y), more="tendencies are allocated")
  call check(error, allocated(CS%Us_x_from_ddt) .and. allocated(CS%Us_y_from_ddt), more="checks are allocated")
  call finish(fx, CS)

  call setup_waves(fx, "waves_flag_defaults", [ character(len=80) :: 'WAVE_METHOD = "EFACTOR"' ], CS)
  call check(error, CS%Stokes_VF .or. CS%Passive_Stokes_VF .or. CS%Stokes_PGF .or. CS%Stokes_DDT, .false., &
             more="the Stokes terms are off by default")
  call check(error, CS%robust_Stokes_PGF, more="robust Stokes pressure gradient force by default")
  call check(error, CS%LA_Misalignment, .false., more="no misalignment by default")
  call check_rel(error, CS%La_min, 0.05, "default minimum Langmuir number")
  call check_rel(error, CS%La_Stk_backgnd * fx%US%L_T_to_m_s, 1.0e-10, "default background Stokes drift [m s-1]")
  call check(error, CS%answer_date >= 20230103, more="the default answer date is the latest")
  call check(error, allocated(CS%ddt_Us_x), .false., more="no tendencies without STOKES_DDT")
  call finish(fx, CS)
end subroutine test_init_options

!> The Stokes drift of the test profile at the layer midpoint is U0 exp(-4 pi |z| / wavelength), and the Langmuir
!! number averages the profile over the top 0.1 m, which is within the top layer.
subroutine test_test_profile(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real :: zmid, expect, La, avg
  integer :: i, j, k, I0

  call setup_waves(fx, "waves_testprof_update", [ character(len=80) :: 'WAVE_METHOD = "TEST_PROFILE"', &
      'TP_STKX_SURF = 0.2', 'TP_STKY_SURF = 0.05', 'TP_WVL = 30.0' ], CS)
  call columns(fx, dz, ustar)
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
  do j=fx%G%jsc,fx%G%jec ; do I0=fx%G%iscB,fx%G%iecB
    zmid = 0.0
    do k=1,nz
      zmid = zmid - dz_m(k) * 0.5
      expect = 0.2 * exp(4.0 * pi * zmid / 30.0)
      call check_rel(error, CS%Us_x(I0,j,k) * fx%US%L_T_to_m_s, expect, &
          "zonal Stokes drift of the test profile [m s-1]")
      zmid = zmid - dz_m(k) * 0.5
    enddo
  enddo ; enddo
  do J=fx%G%jscB,fx%G%jecB ; do i=fx%G%isc,fx%G%iec
    zmid = 0.0
    do k=1,nz
      zmid = zmid - dz_m(k) * 0.5
      expect = 0.05 * exp(4.0 * pi * zmid / 30.0)
      call check_rel(error, CS%Us_y(i,J,k) * fx%US%L_T_to_m_s, expect, &
          "meridional Stokes drift of the test profile [m s-1]")
      zmid = zmid - dz_m(k) * 0.5
    enddo
  enddo ; enddo
  ! The surface layer average is of the top layer, which is the first layer value, as 0.04 * 1 m < 0.1 m
  avg = sqrt((0.2 * exp(4.0 * pi * (-0.5) / 30.0))**2 + (0.05 * exp(4.0 * pi * (-0.5) / 30.0))**2)
  expect = max(La_min, sqrt(ustar_mks / (avg + La_Stk_bg)))
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_rel(error, CS%La_turb(i,j), expect, "turbulent Langmuir number of the test profile")
  enddo ; enddo
  ! The same value comes from the direct call.
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, dz(fx%G%isc,fx%G%jsc,1), ustar(fx%G%isc,fx%G%jsc), &
                           fx%G%isc, fx%G%jsc, dz(fx%G%isc,fx%G%jsc,:), CS)
  call check_rel(error, La, expect, "Langmuir number from the direct call")
  call finish(fx, CS)
end subroutine test_test_profile

!> Surface bands give the layer averaged Stokes drift of each band summed over the bands, the sum of the bands at
!! the surface, and the turbulent Langmuir number of the average over the top 0.1 m.
subroutine test_surfbands(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real, parameter :: kw(2) = [0.05, 0.4] ! The wavenumbers of the bands [m-1]
  real, parameter :: ux(2) = [0.08, 0.04], uy(2) = [0.02, 0.01] ! The surface Stokes drifts of the bands [m s-1]
  real :: zt, ex, ey, avgx, avgy, expect, La
  integer :: i, j, k, b, I0

  call setup_bands(fx, "waves_surfbands", CS)
  call columns(fx, dz, ustar)
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
  do b=1,2
    call check_rel(error, CS%STKx0(fx%G%isc,fx%G%jsc,b) * fx%US%L_T_to_m_s, ux(b), "surface band zonal Stokes drift")
    call check_rel(error, CS%STKy0(fx%G%isc,fx%G%jsc,b) * fx%US%L_T_to_m_s, uy(b), &
        "surface band meridional Stokes drift")
  enddo
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
  do j=fx%G%jsc,fx%G%jec ; do I0=fx%G%iscB,fx%G%iecB
    zt = 0.0
    do k=1,nz
      ex = 0.0
      do b=1,2 ; ex = ex + band_avg(ux(b), kw(b), zt, dz_m(k)) ; enddo
      call check_rel(error, CS%Us_x(I0,j,k) * fx%US%L_T_to_m_s, ex, "layer averaged zonal Stokes drift [m s-1]")
      zt = zt + dz_m(k)
    enddo
    call check_rel(error, CS%Us0_x(I0,j) * fx%US%L_T_to_m_s, sum(ux), "surface zonal Stokes drift is the band sum")
  enddo ; enddo
  do J=fx%G%jscB,fx%G%jecB ; do i=fx%G%isc,fx%G%iec
    zt = 0.0
    do k=1,nz
      ey = 0.0
      do b=1,2 ; ey = ey + band_avg(uy(b), kw(b), zt, dz_m(k)) ; enddo
      call check_rel(error, CS%Us_y(i,J,k) * fx%US%L_T_to_m_s, ey, "layer averaged meridional Stokes drift [m s-1]")
      zt = zt + dz_m(k)
    enddo
    call check_rel(error, CS%Us0_y(i,J) * fx%US%L_T_to_m_s, sum(uy), "surface meridional Stokes drift is the band sum")
  enddo ; enddo
  ! Langmuir number from the average over 0.1 m, as 0.04 * 1 m < 0.1 m
  avgx = sl_avg_bands(ux, kw, 0.1) ; avgy = sl_avg_bands(uy, kw, 0.1)
  expect = max(La_min, sqrt(ustar_mks / (sqrt(avgx**2 + avgy**2) + La_Stk_bg)))
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_rel(error, CS%La_turb(i,j), expect, "turbulent Langmuir number of the bands")
  enddo ; enddo
  ! A deeper boundary layer, averaged over 4 % of 100 m = 4 m, with the fraction in LA_DEPTH_RATIO
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 100.0 * fx%US%m_to_Z, ustar(fx%G%isc,fx%G%jsc), &
                           fx%G%isc, fx%G%jsc, dz(fx%G%isc,fx%G%jsc,:), CS)
  avgx = sl_avg_bands(ux, kw, 4.0) ; avgy = sl_avg_bands(uy, kw, 4.0)
  call check_rel(error, La, max(La_min, sqrt(ustar_mks / (sqrt(avgx**2 + avgy**2) + La_Stk_bg))), &
                 "Langmuir number averaged over 4 m")
  ! The Langmuir number grows as the Stokes drift is averaged over a greater depth
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1000.0 * fx%US%m_to_Z, ustar(fx%G%isc,fx%G%jsc), &
                           fx%G%isc, fx%G%jsc, dz(fx%G%isc,fx%G%jsc,:), CS)
  avgx = sl_avg_bands(ux, kw, 40.0) ; avgy = sl_avg_bands(uy, kw, 40.0)
  call check_rel(error, La, max(La_min, sqrt(ustar_mks / (sqrt(avgx**2 + avgy**2) + La_Stk_bg))), &
                 "Langmuir number averaged over 40 m")
  call finish(fx, CS)
end subroutine test_surfbands

!> With thicknesses, surface bands and friction velocities that vary from column to column, the profiles at the
!! velocity points use the thicknesses averaged to these points, the turbulent Langmuir number averages the bands or
!! the profiles from the velocity points to the tracer point and uses the top layer of its own column, and the halo
!! updates fill the profiles with the periodic values.  This is checked for surface bands, the test profile and the
!! Donelan et al. (1985) spectrum.  The Langmuir number is checked in the middle row, whose velocity points are all
!! away from the walls.
subroutine test_uneven_columns(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real, parameter :: dzk(nz) = [3.0, 1.0, 2.0, 4.0, 10.0] ! The layer thicknesses before the horizontal variation,
                             ! with a top layer thick enough that 4 % of it is more than LA_DEPTH_MIN [m]
  real, parameter :: kw(2) = [0.05, 0.4] ! The wavenumbers of the bands [m-1]
  real :: prof_x(4,0:4,nz) ! The expected zonal profiles at the velocity points of the global indices [m s-1]
  real :: prof_y(4,0:4,nz) ! The expected meridional profiles at the velocity points of the global indices [m s-1]
  real :: dzf(nz) ! The thicknesses at a velocity point [m]
  real :: zt      ! The depth of the top of a layer [m]
  real :: zmid    ! The height of the middle of a layer, negative downward [m]
  real :: ax, ay  ! The zonal and meridional Stokes drift averaged over the surface layer at a tracer point [m s-1]
  real :: sx, sy  ! The surface Stokes drift of a band at a tracer point [m s-1]
  real :: depth   ! The averaging depth of the Langmuir number [m]
  real :: us      ! A Stokes drift from DHH85_mid [L T-1 ~> m s-1]
  real :: expect  ! An expected Stokes drift [m s-1] or Langmuir number [nondim]
  integer :: i, j, k, b, I0, J0, ig, jg, igw, pass
  character(len=20) :: method ! The name of the wave method

  do pass=1,3
    if (pass == 1) then
      method = "surface bands"
      call setup_bands(fx, "waves_uneven_bands", CS)
    elseif (pass == 2) then
      method = "test profile"
      call setup_waves(fx, "waves_uneven_testprof", [ character(len=80) :: 'WAVE_METHOD = "TEST_PROFILE"', &
          'TP_STKX_SURF = 0.2', 'TP_STKY_SURF = 0.05', 'TP_WVL = 30.0' ], CS)
    else
      method = "DHH85"
      call setup_waves(fx, "waves_uneven_dhh85", [ character(len=80) :: 'WAVE_METHOD = "DHH85"' ], CS)
      ! DHH85_is_set has no initial value in the source (#422), so it is set here.
      CS%DHH85_is_set = .false.
    endif
    call uneven_columns(fx, dzk, dz, ustar)
    call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
    if (pass == 1) then
      ! Bands that vary in both directions, over the data domain
      do b=1,2
        do j=fx%G%jsd,fx%G%jed ; do I0=fx%G%IsdB,fx%G%IedB
          CS%STKx0(I0,j,b) = uneven_band(b, 1, gi(fx%G,I0), gj(fx%G,j)) * fx%US%m_s_to_L_T
        enddo ; enddo
        do J0=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
          CS%STKy0(i,J0,b) = uneven_band(b, 2, gi(fx%G,i), gj(fx%G,J0)) * fx%US%m_s_to_L_T
        enddo ; enddo
      enddo
    endif
    call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)

    ! The expected profiles at the velocity points of the global domain and of the meridional halo rows
    prof_x(:,:,:) = 0.0 ; prof_y(:,:,:) = 0.0
    do jg=0,4 ; do ig=1,4
      call face_thicknesses(dzk, ig, jg, modulo(ig, 4) + 1, jg, dzf)
      zt = 0.0
      do k=1,nz
        zmid = -(zt + 0.5 * dzf(k))
        if (pass == 1) then
          do b=1,2 ; prof_x(ig,jg,k) = prof_x(ig,jg,k) + band_avg(uneven_band(b,1,ig,jg), kw(b), zt, dzf(k)) ; enddo
        elseif (pass == 2) then
          prof_x(ig,jg,k) = 0.2 * exp(4.0 * pi * zmid / 30.0)
        else
          call DHH85_mid(fx%GV, fx%US, CS, zmid * fx%US%m_to_Z, us)
          prof_x(ig,jg,k) = us * fx%US%L_T_to_m_s
        endif
        zt = zt + dzf(k)
      enddo
      call face_thicknesses(dzk, ig, jg, ig, jg + 1, dzf)
      zt = 0.0
      do k=1,nz
        zmid = -(zt + 0.5 * dzf(k))
        if (pass == 1) then
          do b=1,2 ; prof_y(ig,jg,k) = prof_y(ig,jg,k) + band_avg(uneven_band(b,2,ig,jg), kw(b), zt, dzf(k)) ; enddo
        elseif (pass == 2) then
          prof_y(ig,jg,k) = 0.05 * exp(4.0 * pi * zmid / 30.0)
        endif
        zt = zt + dzf(k)
      enddo
    enddo ; enddo

    ! The zonal profiles at every velocity point of the rows of the domain, halos included, and the meridional
    ! profiles at every velocity point away from the walls, halos included
    do j=fx%G%jsc,fx%G%jec ; do I0=fx%G%IsdB,fx%G%IedB ; do k=1,nz
      call check_real(error, CS%Us_x(I0,j,k) * fx%US%L_T_to_m_s, prof_x(gi(fx%G,I0),gj(fx%G,j),k), &
          more="zonal Stokes drift of uneven columns, "//trim(method), thr=1.0e-12, rel=.true.)
    enddo ; enddo ; enddo
    do J0=fx%G%JscB+1,fx%G%JecB-1 ; do i=fx%G%isd,fx%G%ied ; do k=1,nz
      if (pass == 3) then
        call check_real(error, CS%Us_y(i,J0,k), 0.0, more="DHH85 has no meridional Stokes drift", thr=1.0e-30)
      else
        call check_real(error, CS%Us_y(i,J0,k) * fx%US%L_T_to_m_s, prof_y(gi(fx%G,i),gj(fx%G,J0),k), &
            more="meridional Stokes drift of uneven columns, "//trim(method), thr=1.0e-12, rel=.true.)
      endif
    enddo ; enddo ; enddo
    ! With the test profile and DHH85 the surface Stokes drift Us0 stays zero (a question in #424), which
    ! is not tested.
    if (pass == 1) then
      ! The surface Stokes drift is the sum of the bands, halos included
      do j=fx%G%jsc,fx%G%jec ; do I0=fx%G%IsdB,fx%G%IedB
        ig = gi(fx%G,I0) ; jg = gj(fx%G,j)
        call check_rel(error, CS%Us0_x(I0,j) * fx%US%L_T_to_m_s, uneven_band(1,1,ig,jg) + uneven_band(2,1,ig,jg), &
                       "surface zonal Stokes drift of uneven bands")
      enddo ; enddo
      do J0=fx%G%JscB+1,fx%G%JecB-1 ; do i=fx%G%isd,fx%G%ied
        ig = gi(fx%G,i) ; jg = gj(fx%G,J0)
        call check_rel(error, CS%Us0_y(i,J0) * fx%US%L_T_to_m_s, uneven_band(1,2,ig,jg) + uneven_band(2,2,ig,jg), &
                       "surface meridional Stokes drift of uneven bands")
      enddo ; enddo
    endif

    ! The turbulent Langmuir number averages over 4 % of the top layer of its column, from the bands or the profiles
    ! averaged from the velocity points on either side of the tracer point
    j = fx%G%jsc + 1
    do i=fx%G%isc,fx%G%iec
      ig = gi(fx%G,i) ; jg = gj(fx%G,j) ; igw = modulo(ig - 2, 4) + 1
      depth = max(0.04 * dzk(1) * col_factor(ig, jg), 0.1)
      if (pass == 1) then
        ax = 0.0 ; ay = 0.0
        do b=1,2
          sx = 0.5 * (uneven_band(b,1,ig,jg) + uneven_band(b,1,igw,jg))
          sy = 0.5 * (uneven_band(b,2,ig,jg) + uneven_band(b,2,ig,jg-1))
          ax = ax + band_avg(sx, kw(b), 0.0, depth) ; ay = ay + band_avg(sy, kw(b), 0.0, depth)
        enddo
      else  ! The averaging depth is within the top layer, so the average is the value of the top layer.
        ax = 0.5 * (prof_x(ig,jg,1) + prof_x(igw,jg,1)) ; ay = 0.5 * (prof_y(ig,jg,1) + prof_y(ig,jg-1,1))
      endif
      expect = max(La_min, sqrt(col_ustar(ig, jg) / (sqrt(ax**2 + ay**2) + La_Stk_bg)))
      call check_rel(error, CS%La_turb(i,j), expect, "turbulent Langmuir number of uneven columns, "//trim(method))
    enddo
    call check(error, depth > 0.1, more="the averaging depth is set by the top layer, not LA_DEPTH_MIN")
    call finish(fx, CS)
  enddo
end subroutine test_uneven_columns

!> With an answer date before 2023, layers that are thicker than SURFBAND_MIN_THICK_AVG use the exact layer
!! average, and thinner layers use the value at the midpoint of the layer.
subroutine test_old_dates(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real, parameter :: kw(2) = [0.05, 0.4] ! The wavenumbers of the bands [m-1]
  real, parameter :: ux(2) = [0.08, 0.04], uy(2) = [0.02, 0.01] ! The surface Stokes drifts of the bands [m s-1]
  real :: zt, ex, ey
  integer :: i, j, k, b

  call setup_bands(fx, "waves_old_dates", CS, [ character(len=80) :: 'WAVE_INTERFACE_ANSWER_DATE = 20221231', &
                                              'SURFBAND_MIN_THICK_AVG = 1.5' ])
  call check_rel(error, CS%Stokes_min_thick_avg * fx%US%Z_to_m, 1.5, "minimum thickness for the average [m]")
  call columns(fx, dz, ustar)
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
  j = fx%G%jsc ; i = fx%G%iscB
  zt = 0.0
  do k=1,nz
    ex = 0.0 ; ey = 0.0
    do b=1,2
      if (dz_m(k) > 1.5) then
        ex = ex + band_avg(ux(b), kw(b), zt, dz_m(k))
        ey = ey + band_avg(uy(b), kw(b), zt, dz_m(k))
      else  ! The value at the midpoint
        ex = ex + ux(b) * exp(-2.0 * kw(b) * (zt + 0.5*dz_m(k)))
        ey = ey + uy(b) * exp(-2.0 * kw(b) * (zt + 0.5*dz_m(k)))
      endif
    enddo
    call check_rel(error, CS%Us_x(i,j,k) * fx%US%L_T_to_m_s, ex, "zonal Stokes drift with the older answers [m s-1]")
    call check_rel(error, CS%Us_y(fx%G%isc,fx%G%jscB,k) * fx%US%L_T_to_m_s, ey, &
                   "meridional Stokes drift with the older answers [m s-1]")
    zt = zt + dz_m(k)
  enddo
  ! The midpoint value of the thin top layer is not the average of the layer
  call check(error, abs(CS%Us_x(i,j,1) * fx%US%L_T_to_m_s - sum([(band_avg(ux(b), kw(b), 0.0, 1.0), b=1,2)])) > &
             1.0e-8, more="the midpoint value of a thin layer differs from the average")
  call finish(fx, CS)
end subroutine test_old_dates

!> Bands given by frequency use the wavenumber omega**2 / g, so setting the frequencies of the bands from the
!! wavenumbers gives the same profiles as the wavenumber bands, with both the older and the newer answers.
subroutine test_freq_mode(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real, allocatable :: ref_x(:), ref_y(:) ! The wavenumber partitioned profiles [L T-1 ~> m s-1]
  integer :: i, j, k, pass
  character(len=80) :: dates(2)

  dates = [ character(len=80) :: 'WAVE_INTERFACE_ANSWER_DATE = 20221231', 'WAVE_INTERFACE_ANSWER_DATE = 20240101' ]
  do pass=1,2
    call setup_bands(fx, "waves_freq_mode", CS, [ character(len=80) :: dates(pass), 'SURFBAND_MIN_THICK_AVG = 1.5' ])
    call columns(fx, dz, ustar)
    call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
    call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
    i = fx%G%iscB ; j = fx%G%jsc
    allocate(ref_x(nz), ref_y(nz))
    ref_x(:) = CS%Us_x(i,j,:) ; ref_y(:) = CS%Us_y(fx%G%isc,fx%G%jscB,:)
    CS%PartitionMode = 1
    allocate(CS%Freq_Cen(2))
    CS%Freq_Cen(:) = sqrt(CS%WaveNum_Cen(:) * CS%g_Earth)
    call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
    do k=1,nz
      call check_real(error, CS%Us_x(i,j,k), ref_x(k), more="zonal Stokes drift of frequency bands", thr=1.0e-11, &
                      rel=.true.)
      call check_real(error, CS%Us_y(fx%G%isc,fx%G%jscB,k), ref_y(k), &
          more="meridional Stokes drift of frequency bands", &
                      thr=1.0e-11, rel=.true.)
    enddo
    deallocate(ref_x, ref_y)
    call finish(fx, CS)
  enddo
end subroutine test_freq_mode

!> The Langmuir number is sqrt(ustar / Stokes), is bounded below by MIN_LANGMUIR, and is large but finite
!! where there is no Stokes drift or the friction velocity is tiny
subroutine test_langmuir_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real :: La, us, prev, u0
  integer :: i, j, n

  call setup_waves(fx, "waves_la_limits", [ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
      'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 1', 'SURFBAND_WAVENUMBERS = 0.1', &
      'SURFBAND_STOKES_X = 0.1', 'SURFBAND_STOKES_Y = 0.0' ], CS)
  call columns(fx, dz, ustar)
  i = fx%G%isc ; j = fx%G%jsc
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
  ! With a 0.1 m s-1 drift of wavenumber 0.1 m-1, the average over 0.1 m is 0.1 (1 - exp(-0.02)) / 0.02
  u0 = 0.1 * (1.0 - exp(-0.02)) / 0.02
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, 0.01 * fx%US%m_to_Z * fx%US%T_to_s, i, j, &
                           dz(i,j,:), CS)
  call check_rel(error, La, sqrt(0.01 / (u0 + La_Stk_bg)), "Langmuir number sqrt(ustar / Stokes)")
  ! La scales as the square root of the friction velocity, until it reaches the minimum
  prev = 0.0
  do n=1,6
    us = 1.0e-3 * 2.0**n
    call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, us * fx%US%m_to_Z * fx%US%T_to_s, i, j, &
                             dz(i,j,:), CS)
    call check_rel(error, La, max(La_min, sqrt(us / (u0 + La_Stk_bg))), "Langmuir number for a range of ustar")
    call check(error, La >= prev, more="Langmuir number does not decrease with the friction velocity")
    prev = La
  enddo
  ! A tiny friction velocity, and none, are capped at the minimum Langmuir number
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, 1.0e-12 * fx%US%m_to_Z * fx%US%T_to_s, i, j, &
                           dz(i,j,:), CS)
  call check_rel(error, La, La_min, "tiny friction velocity gives the minimum Langmuir number")
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, 0.0, i, j, dz(i,j,:), CS)
  call check_rel(error, La, La_min, "no friction velocity gives the minimum Langmuir number")
  ! With no Stokes drift the background Stokes drift keeps the Langmuir number finite and large
  CS%STKx0(:,:,:) = 0.0
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, 0.01 * fx%US%m_to_Z * fx%US%T_to_s, i, j, &
                           dz(i,j,:), CS)
  call check_rel(error, La, sqrt(0.01 / La_Stk_bg), "no Stokes drift gives sqrt(ustar / background)")
  call check(error, La < huge(La), more="no Stokes drift gives a finite Langmuir number")
  call finish(fx, CS)
end subroutine test_langmuir_limits

!> With LA_MISALIGNMENT, or the override argument, the Langmuir number is divided by the square root of the cosine
!! of the angle between the wave direction and the shear direction, which is bounded below by 1e-4 in the root.
!! The shear is taken between the surface layer and the first layer below the averaging depth.
subroutine test_misalign(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real :: La0, La, uh(nz), vh(nz), shear
  integer :: i, j, k

  call setup_waves(fx, "waves_misalign", [ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
      'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 1', 'SURFBAND_WAVENUMBERS = 0.1', &
      'SURFBAND_STOKES_X = 0.1', 'SURFBAND_STOKES_Y = 0.0', 'LA_MISALIGNMENT = True' ], CS)
  call columns(fx, dz, ustar)
  i = fx%G%isc ; j = fx%G%jsc
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
  ! A shear at 60 degrees from the x-axis between layers 1 and 2, which is the first below the averaging depth
  shear = 0.05
  do k=1,nz ; uh(k) = 0.4 - real(k-1) * shear ; vh(k) = 0.3 - real(k-1) * shear * sqrt(3.0) ; enddo
  uh(3:) = 0.0 ; vh(3:) = 0.0   ! These do not matter, as the shear is that of the first two layers.
  call get_Langmuir_Number(La0, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS, &
                           U_H=uh * fx%US%m_s_to_L_T, V_H=vh * fx%US%m_s_to_L_T, Override_MA=.false.)
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS, &
                           U_H=uh * fx%US%m_s_to_L_T, V_H=vh * fx%US%m_s_to_L_T)
  call check_rel(error, La, La0 / sqrt(cos(pi / 3.0)), "60 degree misalignment multiplies La by 1/sqrt(cos 60)")
  call check(error, La > La0, more="misalignment increases the Langmuir number")
  ! Shear along the waves does not change La, and shear against them is bounded
  uh(1:2) = [0.4, 0.2] ; vh(1:2) = [0.3, 0.3]
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS, &
                           U_H=uh * fx%US%m_s_to_L_T, V_H=vh * fx%US%m_s_to_L_T)
  call check_rel(error, La, La0, "shear along the waves does not change La")
  uh(1:2) = [0.2, 0.4]
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS, &
                           U_H=uh * fx%US%m_s_to_L_T, V_H=vh * fx%US%m_s_to_L_T)
  call check_rel(error, La, La0 * 1.0e4, "shear against the waves is bounded by cos >= 1e-8")
  uh(1:2) = [0.4, 0.4] ; vh(1:2) = [0.3, 0.1]
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS, &
                           U_H=uh * fx%US%m_s_to_L_T, V_H=vh * fx%US%m_s_to_L_T)
  call check_rel(error, La, La0 * 1.0e4, "shear across the waves is bounded by cos >= 1e-8")
  ! The override turns misalignment off, so the Stokes drift of Update_Stokes_Drift needs no velocities
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS, &
                           Override_MA=.false.)
  call check_rel(error, La, La0, "the override turns misalignment off")
  ! With a deeper averaging depth (4 m for a 100 m boundary layer) the shear is taken to the third layer, the first
  ! with its center below 4 m.
  uh(:) = [0.4, 0.3, 0.2, 0.1, 0.0] ; vh(:) = [0.0, 1.0, 0.0, 0.0, 0.0]
  call get_Langmuir_Number(La0, fx%G, fx%GV, fx%US, 100.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS, &
                           Override_MA=.false.)
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 100.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS, &
                           U_H=uh * fx%US%m_s_to_L_T, V_H=vh * fx%US%m_s_to_L_T)
  ! The shear is (U1-U3, V1-V3) = (0.2, 0), along the waves.  Shear to layer 2 would be (0.1, -1.0).
  call check_rel(error, La, La0, "shear is between the first layer and the first center below the averaging depth")
  ! If no layer below the first has its center below the averaging depth, the shear direction is never set and an
  ! undefined value is used (#422), so that case is not tested, nor are LF17 with misalignment and
  ! the Langmuir number of EFACTOR, which also use undefined values (#422).
  call finish(fx, CS)

  ! Waves at 30 degrees from the x-axis, so that the sign of the wave direction matters: a shear at 90 degrees is
  ! 60 degrees from the waves, a shear at -90 degrees is 120 degrees from them, beyond the bound, and a shear at 30
  ! degrees is along them.
  call setup_waves(fx, "waves_misalign_y", [ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
      'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 1', 'SURFBAND_WAVENUMBERS = 0.1', &
      'SURFBAND_STOKES_X = 0.0866025403784439', 'SURFBAND_STOKES_Y = 0.05', 'LA_MISALIGNMENT = True' ], CS)
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
  call get_Langmuir_Number(La0, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS, &
                           Override_MA=.false.)
  uh(:) = 0.4 ; vh(:) = [0.3, 0.2, 0.0, 0.0, 0.0]
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS, &
                           U_H=uh * fx%US%m_s_to_L_T, V_H=vh * fx%US%m_s_to_L_T)
  call check_rel(error, La, La0 / sqrt(cos(pi / 3.0)), "waves at 30 degrees and shear at 90 degrees")
  vh(1:2) = [0.2, 0.3]
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS, &
                           U_H=uh * fx%US%m_s_to_L_T, V_H=vh * fx%US%m_s_to_L_T)
  call check_rel(error, La, La0 * 1.0e4, "waves at 30 degrees and shear at -90 degrees are bounded")
  uh(1:2) = [0.4 + 0.0866025403784439, 0.4] ; vh(1:2) = [0.35, 0.3]
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS, &
                           U_H=uh * fx%US%m_s_to_L_T, V_H=vh * fx%US%m_s_to_L_T)
  call check_real(error, La, La0, more="waves and shear at 30 degrees", thr=1.0e-10, rel=.true.)
  call finish(fx, CS)
end subroutine test_misalign

!> The Langmuir number from a profile of Stokes drift averages the profile over the averaging depth, with the
!! weights of the thicknesses of the layers or parts of layers that it covers.  The wave profile methods use this.
subroutine test_la_profile(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real :: prof(nz), avg, La, expect
  real :: dz1(nz) ! The thicknesses [Z ~> m]
  real :: pr_in(nz) ! The profile [A]
  integer :: i, j, k

  call setup_waves(fx, "waves_la_profile", [ character(len=80) :: 'WAVE_METHOD = "TEST_PROFILE"', &
      'TP_STKX_SURF = 0.3', 'TP_STKY_SURF = 0.0', 'TP_WVL = 20.0' ], CS)
  call columns(fx, dz, ustar)
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
  i = fx%G%isc ; j = fx%G%jsc
  do k=1,nz ; prof(k) = 0.3 * exp(4.0 * pi * (-sum(dz_m(1:k-1)) - 0.5*dz_m(k)) / 20.0) ; enddo
  ! Averaging depths of 1.6 m (HBL = 40 m, into the second layer), 3 m (exactly two layers), and 17 m (the column)
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 40.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS)
  avg = (prof(1) * 1.0 + prof(2) * 0.6) / 1.6
  call check_rel(error, La, max(La_min, sqrt(ustar_mks / (avg + La_Stk_bg))), "averaging depth in the second layer")
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 75.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS)
  avg = (prof(1) * 1.0 + prof(2) * 2.0) / 3.0
  call check_rel(error, La, max(La_min, sqrt(ustar_mks / (avg + La_Stk_bg))), "averaging depth of two layers")
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 1000.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS)
  ! Averaging depth of 40 m is deeper than the 20 m column: the column average
  avg = sum(prof * dz_m) / 20.0
  call check_rel(error, La, max(La_min, sqrt(ustar_mks / (avg + La_Stk_bg))), "averaging depth below the column")
  ! The averaging routine on its own, in the rescaled units
  dz1(:) = dz_m(:) * fx%US%m_to_Z
  pr_in(:) = prof(:)
  call Get_SL_Average_Prof(fx%GV, -1.6 * fx%US%m_to_Z, dz1, pr_in, avg)
  call check_rel(error, avg, (prof(1) * 1.0 + prof(2) * 0.6) / 1.6, "Get_SL_Average_Prof over 1.6 m")
  call Get_SL_Average_Prof(fx%GV, -3.0 * fx%US%m_to_Z, dz1, pr_in, avg)
  call check_rel(error, avg, (prof(1) * 1.0 + prof(2) * 2.0) / 3.0, "Get_SL_Average_Prof over two layers")
  call Get_SL_Average_Prof(fx%GV, -50.0 * fx%US%m_to_Z, dz1, pr_in, avg)
  call check_rel(error, avg, sum(prof * dz_m) / 20.0, "Get_SL_Average_Prof below the column")
  call Get_SL_Average_Prof(fx%GV, -2.5 * fx%US%m_to_Z, 0.0 * dz1, pr_in, avg)
  call check_real(error, avg, 0.0, &
      more="the average over a column with no thickness is zero, not undefined", thr=1.0e-30)
  pr_in(:) = 1.0
  call Get_SL_Average_Prof(fx%GV, -2.5 * fx%US%m_to_Z, dz1, pr_in, avg)
  call check_rel(error, avg, 1.0, "the average of a uniform profile is uniform")
  ! The band averaging routine, for one band with a wavenumber of 0.1 m-1 and a 2 m averaging depth
  expect = 0.2 * (1.0 - exp(-0.4)) / 0.4
  call Get_SL_Average_Band(fx%GV, -2.0 * fx%US%m_to_Z, 1, [0.1 / fx%US%m_to_Z], [0.2 * fx%US%m_s_to_L_T], avg)
  call check_rel(error, avg * fx%US%L_T_to_m_s, expect, "Get_SL_Average_Band for one band [m s-1]")
  call finish(fx, CS)
end subroutine test_la_profile

!> The helper functions are 1 - exp(-x) and (1 - exp(-x))/x, accurate for small x and exact otherwise
subroutine test_helpers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: x
  integer :: n

  call check_real(error, one_minus_exp_x(0.0), 1.0, more="(1-exp(-x))/x at zero is 1", thr=1.0e-15)
  call check_real(error, one_minus_exp(0.0), 0.0, more="1-exp(-x) at zero is 0", thr=1.0e-30)
  do n=-8,2
    x = 10.0**n
    call check_real(error, one_minus_exp_x(x), ref_omexp_x(x), more="(1-exp(-x))/x", thr=2.0e-11, rel=.true.)
    call check_real(error, one_minus_exp(x), ref_omexp(x), more="1-exp(-x)", thr=1.0e-12, rel=.true.)
  enddo
  ! Inside the small argument branch, the Taylor series is accurate to the round-off of the quantity
  x = 1.0e-6
  call check_real(error, one_minus_exp_x(x), 1.0 - 0.5*x + x**2/6.0, more="Taylor series of (1-exp(-x))/x", &
                  thr=1.0e-15, rel=.true.)
  x = -1.0e-6
  call check_real(error, one_minus_exp(x), ref_omexp(-1.0e-6), more="1-exp(-x) for negative x", thr=1.0e-14, rel=.true.)
  ! Continuity at the switch between the series and the exact expression, at |x| = 2e-5
  call check_real(error, one_minus_exp_x(2.0e-5), one_minus_exp_x(2.0000001e-5), more="continuity at the switch", &
                  thr=1.0e-9, rel=.true.)
end subroutine test_helpers

!> The reference value of 1 - exp(-x), from its Taylor series for small x [nondim]
real function ref_omexp(x)
  real, intent(in) :: x !< The argument [nondim]

  if (abs(x) < 1.0e-2) then
    ref_omexp = x * (1.0 - x/2.0 * (1.0 - x/3.0 * (1.0 - x/4.0 * (1.0 - x/5.0 * (1.0 - x/6.0)))))
  else
    ref_omexp = 1.0 - exp(-x)
  endif
end function ref_omexp

!> The empirical Langmuir number of Li and Fox-Kemper (2017) from the friction velocity and boundary layer depth
subroutine test_lf17(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real :: us_sl, La, u10, expect_us, expect_la, prev_la, hbl, uref
  integer :: i, j, n

  ! LA_DEPTH_MIN is set below 4 % of the 1 m top layer, so that the turbulent Langmuir number below does not depend
  ! on whether it applies to LF17: it is logged, but get_Langmuir_Number does not use it with LF17 (a question in
  ! #424).
  call setup_waves(fx, "waves_lf17_la", [ character(len=80) :: 'WAVE_METHOD = "LF17"', 'LA_DEPTH_MIN = 0.01' ], CS)
  call columns(fx, dz, ustar)
  i = fx%G%isc ; j = fx%G%jsc
  ! No friction velocity gives no Stokes drift and the largest value of the Langmuir number.
  call get_StokesSL_LiFoxKemper(0.0, 10.0 * fx%US%m_to_Z, fx%GV, fx%US, CS, us_sl, La)
  call check_rel(error, La, 1.0e8, "no friction velocity gives the large Langmuir number of 1e8")
  call check_real(error, us_sl, 0.0, more="no friction velocity gives no Stokes drift", thr=1.0e-30)
  ! The Langmuir number is sqrt(ustar / Stokes) with the surface layer average of the Stokes drift.
  do n=1,4
    hbl = 2.0 * 3.0**n  ! 6 to 162 m
    call get_StokesSL_LiFoxKemper(ustar_mks * fx%US%m_to_Z * fx%US%T_to_s, hbl * fx%US%m_to_Z, fx%GV, fx%US, CS, &
                                  us_sl, La)
    call check_rel(error, La, sqrt(ustar_mks / (us_sl * fx%US%L_T_to_m_s)), "LF17 La is sqrt(ustar / Stokes)")
    call lf17_reference(ustar_mks, hbl, g_mks, Rho0_mks, expect_us, expect_la, u10)
    call check_real(error, us_sl * fx%US%L_T_to_m_s, expect_us, more="LF17 surface layer Stokes drift [m s-1]", &
                    thr=5.0e-4, rel=.true.)
    call check_real(error, La, expect_la, more="LF17 Langmuir number", thr=5.0e-4, rel=.true.)
  enddo
  ! In the limit of a vanishing averaging depth, the surface layer Stokes drift is the surface Stokes drift
  ! 0.0162 U10 (up to 0.2 % from the fitted coefficients, as 0.715 + 0.302 + 0.1264 - 0.14184 = 1.00156).
  call get_StokesSL_LiFoxKemper(ustar_mks * fx%US%m_to_Z * fx%US%T_to_s, 1.0e-6 * fx%US%m_to_Z, fx%GV, fx%US, &
                                CS, us_sl, La)
  call lf17_reference(ustar_mks, 1.0e-6, g_mks, Rho0_mks, expect_us, expect_la, u10)
  call check_real(error, us_sl * fx%US%L_T_to_m_s, 0.0162 * u10 * 1.00156, more="LF17 limit of zero depth [m s-1]", &
                  thr=2.0e-3, rel=.true.)
  ! The Stokes drift averaged over the surface layer decreases with the depth of the layer
  prev_la = 0.0
  do n=0,6
    hbl = 0.5 * 2.0**n
    call get_StokesSL_LiFoxKemper(ustar_mks * fx%US%m_to_Z * fx%US%T_to_s, hbl * fx%US%m_to_Z, fx%GV, fx%US, CS, &
                                  us_sl, La)
    call check(error, La > prev_la, more="LF17 Langmuir number increases with the averaging depth")
    prev_la = La
  enddo
  ! The Stokes drift is proportional to the wind, which is nearly proportional to the friction velocity.
  uref = 0.0
  do n=1,4
    call get_StokesSL_LiFoxKemper(0.005 * real(n) * fx%US%m_to_Z * fx%US%T_to_s, 10.0 * fx%US%m_to_Z, fx%GV, fx%US, &
                                  CS, us_sl, La)
    call check(error, us_sl * fx%US%L_T_to_m_s > uref, more="LF17 Stokes drift increases with the friction velocity")
    uref = us_sl * fx%US%L_T_to_m_s
  enddo
  ! get_Langmuir_Number uses the surface layer, a fraction LA_DEPTH_RATIO of the boundary layer depth,
  ! and the waves need no allocated arrays.
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 100.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS)
  call get_StokesSL_LiFoxKemper(ustar(i,j), 4.0 * fx%US%m_to_Z, fx%GV, fx%US, CS, us_sl, expect_la)
  call check_rel(error, La, expect_la, "LF17 Langmuir number from get_Langmuir_Number uses 4 % of the depth")
  ! The Langmuir number from the Stokes drift update of a column
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
  call get_StokesSL_LiFoxKemper(ustar(i,j), 0.04 * dz(i,j,1), fx%GV, fx%US, CS, us_sl, expect_la)
  call check_rel(error, CS%La_turb(i,j), expect_la, "turbulent Langmuir number with LF17")
  call get_StokesSL_LiFoxKemper(ustar(i,j), 4.0 * fx%US%m_to_Z, fx%GV, fx%US, CS, us_sl, expect_la)
  ! The LF17 Langmuir number is not bounded by the minimum Langmuir number
  CS%La_min = 100.0
  call get_Langmuir_Number(La, fx%G, fx%GV, fx%US, 100.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS)
  call check_rel(error, La, expect_la, "LF17 Langmuir number is not limited by MIN_LANGMUIR")
  call finish(fx, CS)
end subroutine test_lf17

!> The 10 m wind speed [m s-1], and the Stokes drift and Langmuir number of the Li and Fox-Kemper (2017)
!! parameterization with the default coefficients, written in MKS units from the equations in the appendix of
!! Li et al. (2017), and iterating the COARE 3.5 relation between the wind and the friction velocity until
!! the wind speed is converged.
subroutine lf17_reference(ustar_w, hbl, g, rho_o, us_sl, La, u10)
  real, intent(in)  :: ustar_w !< The friction velocity of the water [m s-1]
  real, intent(in)  :: hbl     !< The averaging depth [m]
  real, intent(in)  :: g       !< The gravitational acceleration [m s-2]
  real, intent(in)  :: rho_o   !< The density of the water [kg m-3]
  real, intent(out) :: us_sl   !< The surface layer averaged Stokes drift [m s-1]
  real, intent(out) :: La      !< The Langmuir number [nondim]
  real, intent(out) :: u10     !< The 10 m wind speed [m s-1]
  ! Local variables
  real :: ua, alpha, z0, cd, uss, hm0, fp, fm, vst, kph, kst, r1, r2, r3, r4
  integer :: it

  ua = ustar_w * sqrt(rho_o / 1.225)
  u10 = ua * sqrt(1000.0)
  do it=1,200
    alpha = min(0.028, 0.0017 * u10 - 0.005)
    z0 = 0.11 * 1.0e-6 / ua + alpha * ua**2 / g
    cd = (0.4 / log(10.0 / z0))**2
    u10 = ua / sqrt(cd)
  enddo
  uss = 0.0162 * u10
  hm0 = 0.0246 * u10**2
  fp = 0.877 * g / (2.0 * pi * 1.075 * u10)
  fm = 1.296 * fp
  vst = 0.125 * pi * 0.667 * fm * hm0**2
  kph = 0.176 * uss / vst
  kst = kph * 2.56
  r1 = (0.151 / kph / hbl - 0.84) * (1.0 - exp(-2.0 * kph * hbl))
  r2 = -(0.84 + 0.0591 / kph / hbl) * sqrt(2.0 * pi * kph * hbl) * erfc(sqrt(2.0 * kph * hbl))
  r3 = (0.0632 / kst / hbl + 0.125) * (1.0 - exp(-2.0 * kst * hbl))
  r4 = (0.125 + 0.0946 / kst / hbl) * sqrt(2.0 * pi * kst * hbl) * erfc(sqrt(2.0 * kst * hbl))
  us_sl = uss * (0.715 + r1 + r2 + r3 + r4)
  La = sqrt(ustar_w / us_sl)
end subroutine lf17_reference

!> The answers before and after 2023-01-02 and 2023-01-03 use mathematically equivalent expressions, so that they
!! agree to round-off, and the wind speed that is found satisfies the COARE 3.5 relation to the 1e-3 tolerance of
!! its iteration
subroutine test_lf17_dates(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real :: us_new, la_new, us_old, la_old, u10, ua, alpha, z0, cd, resid
  integer :: n

  call setup_waves(fx, "waves_lf17_old", [ character(len=80) :: 'WAVE_METHOD = "LF17"', &
      'WAVE_INTERFACE_ANSWER_DATE = 20221231' ], CS)
  call get_StokesSL_LiFoxKemper(ustar_mks * fx%US%m_to_Z * fx%US%T_to_s, 20.0 * fx%US%m_to_Z, fx%GV, fx%US, CS, &
                                us_old, la_old)
  call finish(fx, CS)
  call setup_waves(fx, "waves_lf17_new", [ character(len=80) :: 'WAVE_METHOD = "LF17"' ], CS)
  call get_StokesSL_LiFoxKemper(ustar_mks * fx%US%m_to_Z * fx%US%T_to_s, 20.0 * fx%US%m_to_Z, fx%GV, fx%US, CS, &
                                us_new, la_new)
  call check_real(error, us_new, us_old, more="LF17 Stokes drift with the old and new expressions", &
                  thr=1.0e-9, rel=.true.)
  call check_real(error, la_new, la_old, more="LF17 Langmuir number with the old and new expressions", &
                  thr=1.0e-9, rel=.true.)
  ! The wind speed solves the relation between the wind and the friction velocity
  do n=1,5
    ua = 0.002 * 2.0**n * sqrt(Rho0_mks / 1.225)  ! The friction velocity of the air for a water friction velocity
    call ust_2_u10_coare3p5(ua * fx%US%m_to_Z * fx%US%T_to_s, u10, fx%GV, fx%US, CS)
    u10 = u10 * fx%US%L_T_to_m_s
    alpha = min(0.028, 0.0017 * u10 - 0.005)
    z0 = 0.11 * 1.0e-6 / ua + alpha * ua**2 / g_mks
    cd = (0.4 / log(10.0 / z0))**2
    resid = u10 - ua / sqrt(cd)
    call check_real(error, resid / u10, 0.0, more="COARE 3.5 relation between the wind and the friction velocity", &
                    thr=5.0e-4)
    call check(error, u10 > 10.0 * ua, more="the wind speed is much larger than the air friction velocity")
  enddo
  call finish(fx, CS)
end subroutine test_lf17_dates

!> The wavenumber of the peak of the Phillips spectrum of Li et al. (2017) [m-1] for a 10 m wind speed u10 [m s-1],
!! from the Pierson-Moskowitz significant wave height swh u10**2 and peak frequency, as in the appendix of Li et al.
real function lf17_kphil(u10, swh, g)
  real, intent(in) :: u10 !< The 10 m wind speed [m s-1]
  real, intent(in) :: swh !< The factor relating the significant wave height to u10**2 [s2 m-1]
  real, intent(in) :: g   !< The gravitational acceleration [m s-2]
  ! Local variables
  real :: uss ! The surface Stokes drift [m s-1]
  real :: hm0 ! The significant wave height [m]
  real :: fm  ! The mean frequency [s-1]
  real :: vst ! The Stokes transport [m2 s-1]

  uss = 0.0162 * u10
  hm0 = swh * u10**2
  fm = 1.296 * 0.877 * g / (2.0 * pi * 1.075 * u10)
  vst = 0.125 * pi * 0.667 * fm * hm0**2
  lf17_kphil = 0.176 * uss / vst
end function lf17_kphil

!> The Stokes drift of Li et al. (2017) averaged over the top hbl [m] [m s-1] for a 10 m wind speed u10 [m s-1], from
!! the four terms of the appendix of Li et al. (2017), written without cancellations for small depths.  With
!! r = sqrt(2 k z), the second and fourth terms are -sqrt(pi) (0.84 r + 0.1182 / r) erfc(r) and
!! sqrt(pi) (0.2 r + 0.11825 / r) erfc(1.6 r); MOM6 uses 0.1182 in both, so that their sum stays finite as z goes
!! to 0, and so does this reference.
real function lf17_sl(u10, hbl, swh, g)
  real, intent(in) :: u10 !< The 10 m wind speed [m s-1]
  real, intent(in) :: hbl !< The averaging depth [m]
  real, intent(in) :: swh !< The factor relating the significant wave height to u10**2 [s2 m-1]
  real, intent(in) :: g   !< The gravitational acceleration [m s-2]
  ! Local variables
  real :: kz ! The peak wavenumber times the depth [nondim]
  real :: r  ! sqrt(2 kz) [nondim]
  real :: r1, r3, r5 ! The first and third terms, and the sum of the second and fourth [nondim]

  kz = lf17_kphil(u10, swh, g) * hbl
  r = sqrt(2.0 * kz)
  ! r1 = (0.151 / kz - 0.84) (1 - exp(-2 kz)) and r3 = (0.0632 / (2.56 kz) + 0.125) (1 - exp(-5.12 kz))
  r1 = (0.302 - 1.68 * kz) * ref_omexp_x(2.0 * kz)
  r3 = (0.1264 + 0.64 * kz) * ref_omexp_x(5.12 * kz)
  r5 = sqrt(pi) * ((0.2 * r + 0.1182 / r) * erfc(1.6 * r) - (0.84 * r + 0.1182 / r) * erfc(r))
  lf17_sl = 0.0162 * u10 * (0.715 + r1 + r3 + r5)
end function lf17_sl

!> The parameters of LF17 other than the default ones are used: the densities set the air friction velocity, the
!! viscosity, the von Karman constant and the Charnock coefficients set the wind through the COARE 3.5 relation,
!! and the wave height factor sets the decay of the Stokes drift.  With the wind speed from ust_2_u10_coare3p5, the
!! surface layer Stokes drift matches the formulas of Li et al. (2017) to round-off where root_2kz > 1e-3, and to
!! 5e-8 in the series of the small root_2kz branch at root_2kz = 3e-4, where the r**2 term is 9e-8 of the result.
subroutine test_lf17_params(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, parameter :: ustar_w(3) = [0.002, 0.01, 0.03] ! Water friction velocities, which give winds of about 2, 8
                             ! and 25 m s-1, at which the smooth roughness (with the viscosity), the slope of the
                             ! Charnock coefficient, and its upper limit CHARNOCK_MIN matter [m s-1]
  real, parameter :: hbl(3) = [0.5, 5.0, 50.0] ! Averaging depths [m]
  real :: ua     ! The air friction velocity [m s-1]
  real :: u10    ! The 10 m wind speed [m s-1]
  real :: u10_L  ! The 10 m wind speed [L T-1 ~> m s-1]
  real :: alpha  ! The Charnock coefficient [nondim]
  real :: z0     ! The roughness length [m]
  real :: us_sl  ! The surface layer Stokes drift [L T-1 ~> m s-1]
  real :: La     ! The Langmuir number [nondim]
  real :: depth  ! An averaging depth [m]
  real :: expect ! The expected Stokes drift [m s-1]
  integer :: n, m

  call setup_waves(fx, "waves_lf17_params", [ character(len=80) :: 'WAVE_METHOD = "LF17"', 'RHO_AIR = 1.3', &
      'RHO_SFC_WAVES = 1025.0', 'VISCOSITY_AIR = 2.0e-6', 'VON_KARMAN_WAVES = 0.41', &
      'WAVE_HEIGHT_SCALE_FACTOR = 0.03', 'CHARNOCK_MIN = 0.024', 'CHARNOCK_SLOPE_U10 = 0.002', &
      'CHARNOCK_0_WIND_INTERCEPT = -0.006' ], CS)
  do n=1,3
    ua = ustar_w(n) * sqrt(1025.0 / 1.3)
    call ust_2_u10_coare3p5(ua * fx%US%m_to_Z * fx%US%T_to_s, u10_L, fx%GV, fx%US, CS)
    u10 = u10_L * fx%US%L_T_to_m_s
    ! The COARE 3.5 relation u10 = ua log(10 m / z0) / kappa with z0 = 0.11 nu / ua + alpha ua**2 / g, to the
    ! 1e-3 tolerance of the iteration
    alpha = min(0.024, 0.002 * u10 - 0.006)
    z0 = 0.11 * 2.0e-6 / ua + alpha * ua**2 / g_mks
    call check_real(error, (u10 - ua * log(10.0 / z0) / 0.41) / u10, 0.0, thr=5.0e-4, &
                    more="the wind solves the COARE 3.5 relation with the LF17 parameters")
    do m=1,3
      call get_StokesSL_LiFoxKemper(ustar_w(n) * fx%US%m_to_Z * fx%US%T_to_s, hbl(m) * fx%US%m_to_Z, fx%GV, fx%US, &
                                    CS, us_sl, La)
      expect = lf17_sl(u10, hbl(m), 0.03, g_mks)
      call check_real(error, us_sl * fx%US%L_T_to_m_s, expect, more="LF17 Stokes drift with the LF17 parameters", &
                      thr=1.0e-11, rel=.true.)
      call check_real(error, La, sqrt(ustar_w(n) / expect), more="LF17 Langmuir number with the LF17 parameters", &
                      thr=1.0e-11, rel=.true.)
    enddo
  enddo
  ! A depth for which root_2kz = 3e-4, in the series branch of the source (below 1e-3).  The series has the
  ! coefficient 1.0839648 for root_2kz**2 where the Taylor series of r5 gives 1.2839648 (#424), which
  ! makes a difference of 1.8e-8 here, so the tolerance is 5e-8.
  depth = 9.0e-8 / (2.0 * lf17_kphil(u10, 0.03, g_mks))
  call get_StokesSL_LiFoxKemper(ustar_w(3) * fx%US%m_to_Z * fx%US%T_to_s, depth * fx%US%m_to_Z, fx%GV, fx%US, &
                                CS, us_sl, La)
  call check_real(error, us_sl * fx%US%L_T_to_m_s, lf17_sl(u10, depth, 0.03, g_mks), thr=5.0e-8, rel=.true., &
                  more="LF17 Stokes drift in the branch for small root_2kz")
  ! Just above the switch, at root_2kz = 2e-3
  depth = 4.0e-6 / (2.0 * lf17_kphil(u10, 0.03, g_mks))
  call get_StokesSL_LiFoxKemper(ustar_w(3) * fx%US%m_to_Z * fx%US%T_to_s, depth * fx%US%m_to_Z, fx%GV, fx%US, &
                                CS, us_sl, La)
  call check_real(error, us_sl * fx%US%L_T_to_m_s, lf17_sl(u10, depth, 0.03, g_mks), thr=1.0e-11, rel=.true., &
                  more="LF17 Stokes drift just above the branch for small root_2kz")
  call finish(fx, CS)
end subroutine test_lf17_params

!> The Stokes drift of the Donelan et al. (1985) spectrum is the integral of the Stokes drift of each frequency,
!! 2 omega**3 S(omega) exp(2 omega**2 z / g) / g, over the frequencies, which decreases with depth.  DHH85_mid leaves
!! out the last of its 1000 frequency bands (#424), which is within the tolerance of 1e-3.
subroutine test_dhh85(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real :: us, ref, prev, zpt
  integer :: n, pass, i, j, k, I0
  character(len=80) :: lines(3, 3)

  lines(1,:) = [ character(len=80) :: 'WAVE_METHOD = "DHH85"', 'DHH85_WIND = 10.0', 'DHH85_AGE = 1.2' ]
  lines(2,:) = [ character(len=80) :: 'WAVE_METHOD = "DHH85"', 'DHH85_WIND = 14.0', 'DHH85_AGE_FP = True' ]
  lines(3,:) = [ character(len=80) :: 'WAVE_METHOD = "DHH85"', 'DHH85_AGE = 0.8', 'DHH85_MAX_WAVE_FREQ = 6.0' ]
  do pass=1,3
    call setup_waves(fx, "waves_dhh85_spec", lines(pass,:), CS)
    prev = huge(prev)
    do n=0,4
      zpt = -2.0 * real(n)
      call DHH85_mid(fx%GV, fx%US, CS, zpt * fx%US%m_to_Z, us)
      call dhh85_reference(CS%WaveWind * fx%US%L_T_to_m_s, CS%WaveAge, CS%WaveAgePeakFreq, &
                           CS%omega_min / fx%US%T_to_s, CS%omega_max / fx%US%T_to_s, g_mks, zpt, ref)
      call check_real(error, us * fx%US%L_T_to_m_s, ref, more="DHH85 Stokes drift [m s-1]", thr=1.0e-3, rel=.true.)
      call check(error, us * fx%US%L_T_to_m_s < prev, more="DHH85 Stokes drift decreases with depth")
      call check(error, us > 0.0, more="DHH85 Stokes drift is positive")
      prev = us * fx%US%L_T_to_m_s
    enddo
    call finish(fx, CS)
  enddo

  ! The profile in the model, in the x direction only, in the middle of the layers, and fixed in time if static
  call setup_waves(fx, "waves_dhh85_update", [ character(len=80) :: 'WAVE_METHOD = "DHH85"', &
      'STATIC_DHH85 = True' ], CS)
  ! DHH85_is_set has no initial value in the source, so that with STATIC_DHH85 the first update reads an undefined
  ! value and may never compute the profile (#422).  It is set here, as the source should set it.
  CS%DHH85_is_set = .false.
  call columns(fx, dz, ustar)
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
  i = fx%G%isc ; j = fx%G%jsc ; I0 = fx%G%iscB
  zpt = 0.0
  do k=1,nz
    zpt = zpt - 0.5 * dz_m(k)
    call dhh85_reference(10.0, 1.2, .false., 0.1, 10.0, g_mks, zpt, ref)
    call check_real(error, CS%Us_x(I0,j,k) * fx%US%L_T_to_m_s, ref, more="DHH85 profile in the model [m s-1]", &
                    thr=1.0e-3, rel=.true.)
    call check_real(error, CS%Us_y(i,fx%G%jscB,k), 0.0, more="DHH85 has no meridional Stokes drift", thr=1.0e-30)
    zpt = zpt - 0.5 * dz_m(k)
  enddo
  call check(error, CS%DHH85_is_set, more="the static profile is marked as set")
  call get_Langmuir_Number(ref, fx%G, fx%GV, fx%US, 1.0 * fx%US%m_to_Z, ustar(i,j), i, j, dz(i,j,:), CS)
  call check(error, ref > La_min, more="DHH85 Langmuir number is above the minimum")
  ! Once set, a static profile is not updated
  CS%Us_x(:,:,:) = 7.0 * fx%US%m_s_to_L_T
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
  call check_rel(error, CS%Us_x(I0,j,3) * fx%US%L_T_to_m_s, 7.0, "a static DHH85 profile is not updated")
  CS%StaticWaves = .false.
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
  call check(error, CS%Us_x(I0,j,3) * fx%US%L_T_to_m_s < 1.0, more="a time dependent DHH85 profile is updated")
  call finish(fx, CS)
end subroutine test_dhh85

!> The Stokes drift of the Donelan et al. (1985) spectrum at depth zpt [m s-1], by midpoint quadrature in MKS units
!! over the frequencies in a much finer partition than the model uses.
subroutine dhh85_reference(wind, age, age_fp, wmin, wmax, g, zpt, us)
  real, intent(in)  :: wind  !< The wind speed [m s-1]
  real, intent(in)  :: age   !< The wave age [nondim]
  logical, intent(in) :: age_fp !< If true, the wave age sets the peak frequency
  real, intent(in)  :: wmin  !< The minimum frequency [s-1]
  real, intent(in)  :: wmax  !< The maximum frequency [s-1]
  real, intent(in)  :: g     !< The gravitational acceleration [m s-2]
  real, intent(in)  :: zpt   !< The depth, negative below the surface [m]
  real, intent(out) :: us    !< The Stokes drift [m s-1]
  ! Local variables
  real :: wp, a, s, c, d, w, dw, spec
  integer :: n, nw

  if (age_fp) then
    wp = g / (age * wind)
  else
    wp = 2.0 * pi * 0.13 * g / wind
  endif
  a = 0.006 * age**(-0.55)
  s = 0.08 * (1.0 + 4.0 * age**3)
  c = 1.7
  if (age < 1.0) c = c - 6.0 * log10(age)
  nw = 200000
  dw = (wmax - wmin) / real(nw)
  us = 0.0
  do n=1,nw
    w = wmin + (real(n) - 0.5) * dw
    d = exp(-0.5 * (w - wp)**2 / (s**2 * wp**2))
    spec = a * g**2 / (wp * w**4) * exp(-(wp / w)**4) * c**d
    us = us + 2.0 * spec * w**3 * exp(2.0 * w**2 * zpt / g) / g * dw
  enddo
end subroutine dhh85_reference

!> Surface bands that come from the coupler through the mechanical forcing are averaged to the velocity points, with
!! the halos filled by the periodic values, the band spectrum and wind direction at tracer points are copied, the
!! wavenumbers are taken from the forcing, and the profiles follow from these bands.  The forcing varies in both
!! directions and is periodic in x like the grid.
subroutine test_coupler(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  type(mech_forcing) :: forces ! The forcing from the coupler
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real :: ex, ey ! Expected layer averaged Stokes drift [m s-1]
  real :: zt     ! The depth of the top of a layer [m]
  real :: kw(2)  ! The wavenumbers of the bands [m-1]
  integer :: i, j, k, b, I0, J0, ig, jg, ige, isd, ied, jsd, jed

  call setup_waves(fx, "waves_coupler", [ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
      'SURFBAND_SOURCE = "COUPLER"', 'STK_BAND_COUPLER = 2' ], CS)
  call columns(fx, dz, ustar)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  kw = [0.05, 0.4]
  allocate(forces%stk_wavenumbers(2), source=0.0)
  allocate(forces%UStkb(isd:ied,jsd:jed,2), source=0.0)
  allocate(forces%VStkb(isd:ied,jsd:jed,2), source=0.0)
  allocate(forces%omega_w2x(isd:ied,jsd:jed), source=0.0)
  forces%stk_wavenumbers(:) = kw(:) / fx%US%m_to_Z
  do j=jsd,jed ; do i=isd,ied
    ig = gi(fx%G,i) ; jg = gj(fx%G,j)
    do b=1,2
      forces%UStkb(i,j,b) = coupler_band(b, 1, ig, jg) * fx%US%m_s_to_L_T
      forces%VStkb(i,j,b) = coupler_band(b, 2, ig, jg) * fx%US%m_s_to_L_T
    enddo
    forces%omega_w2x(i,j) = 0.1 * real(ig + 2*jg)
  enddo ; enddo
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS, forces)
  do b=1,2
    call check_rel(error, CS%WaveNum_Cen(b) * fx%US%m_to_Z, kw(b), "wavenumber from the coupler [m-1]")
  enddo
  do b=1,2
    ! Every zonal velocity point of the rows of the domain, halos included
    do j=fx%G%jsc,fx%G%jec ; do I0=fx%G%IsdB,fx%G%IedB
      ig = gi(fx%G,I0) ; jg = gj(fx%G,j) ; ige = modulo(ig, 4) + 1
      call check_rel(error, CS%STKx0(I0,j,b) * fx%US%L_T_to_m_s, &
                     0.5 * (coupler_band(b, 1, ig, jg) + coupler_band(b, 1, ige, jg)), &
                     "zonal Stokes drift of a band at a velocity point [m s-1]")
    enddo ; enddo
    ! Every meridional velocity point away from the walls, halos included
    do J0=fx%G%JscB+1,fx%G%JecB-1 ; do i=fx%G%isd,fx%G%ied
      ig = gi(fx%G,i) ; jg = gj(fx%G,J0)
      call check_rel(error, CS%STKy0(i,J0,b) * fx%US%L_T_to_m_s, &
                     0.5 * (coupler_band(b, 2, ig, jg) + coupler_band(b, 2, ig, jg + 1)), &
                     "meridional Stokes drift of a band at a velocity point [m s-1]")
    enddo ; enddo
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      ig = gi(fx%G,i) ; jg = gj(fx%G,j)
      call check_rel(error, CS%UStk_Hb(i,j,b) * fx%US%L_T_to_m_s, coupler_band(b, 1, ig, jg), &
                     "zonal band spectrum at a tracer point")
      call check_rel(error, CS%VStk_Hb(i,j,b) * fx%US%L_T_to_m_s, coupler_band(b, 2, ig, jg), &
                     "meridional band spectrum at a tracer point")
    enddo ; enddo
  enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_rel(error, CS%Omega_w2x(i,j), 0.1 * real(gi(fx%G,i) + 2*gj(fx%G,j)), "wind direction from the coupler")
  enddo ; enddo
  ! The profiles at the velocity points follow from the bands there
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
  do j=fx%G%jsc,fx%G%jec ; do I0=fx%G%IscB,fx%G%IecB
    ig = gi(fx%G,I0) ; jg = gj(fx%G,j) ; ige = modulo(ig, 4) + 1
    zt = 0.0
    do k=1,nz
      ex = 0.0
      do b=1,2
        ex = ex + band_avg(0.5 * (coupler_band(b, 1, ig, jg) + coupler_band(b, 1, ige, jg)), kw(b), zt, dz_m(k))
      enddo
      call check_rel(error, CS%Us_x(I0,j,k) * fx%US%L_T_to_m_s, ex, "zonal Stokes drift from the coupler")
      zt = zt + dz_m(k)
    enddo
  enddo ; enddo
  do J0=fx%G%JscB+1,fx%G%JecB-1 ; do i=fx%G%isc,fx%G%iec
    ig = gi(fx%G,i) ; jg = gj(fx%G,J0)
    zt = 0.0
    do k=1,nz
      ey = 0.0
      do b=1,2
        ey = ey + band_avg(0.5 * (coupler_band(b, 2, ig, jg) + coupler_band(b, 2, ig, jg + 1)), kw(b), zt, dz_m(k))
      enddo
      call check_rel(error, CS%Us_y(i,J0,k) * fx%US%L_T_to_m_s, ey, "meridional Stokes drift from the coupler")
      zt = zt + dz_m(k)
    enddo
  enddo ; enddo
  call finish(fx, CS)
  deallocate(forces%stk_wavenumbers, forces%UStkb, forces%VStkb, forces%omega_w2x)
end subroutine test_coupler

!> The surface Stokes drift [m s-1] of band b (of 2) in direction dir (1 for x, 2 for y) from the coupler at the
!! tracer point with global indices ig and jg, which varies in both directions
real function coupler_band(b, dir, ig, jg)
  integer, intent(in) :: b   !< The band
  integer, intent(in) :: dir !< The direction, 1 for x and 2 for y
  integer, intent(in) :: ig  !< The zonal index in the global domain
  integer, intent(in) :: jg  !< The meridional index in the global domain

  if ((b == 1) .and. (dir == 1)) then
    coupler_band = 0.05 + 0.01 * real(ig) + 0.004 * real(jg)
  elseif (b == 1) then
    coupler_band = 0.03 + 0.002 * real(ig) + 0.006 * real(jg)
  elseif (dir == 1) then
    coupler_band = 0.02 + 0.005 * real(ig) - 0.003 * real(jg)
  else
    coupler_band = 0.01 - 0.004 * real(ig) + 0.002 * real(jg)
  endif
end function coupler_band

!> Set up the surface bands, wavenumber of 0.1 m-1, for the Stokes pressure gradient tests
subroutine setup_pgf(fx, name, CS, extra)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  character(len=*),        intent(in)  :: name  !< A name for the test
  type(wave_parameters_CS), pointer    :: CS !< The wave control structure, which is allocated
  character(len=*), optional, intent(in) :: extra !< A further parameter of the test

  if (present(extra)) then
    call setup_waves(fx, name, ([ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
        'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 1', 'SURFBAND_WAVENUMBERS = 0.1', 'STOKES_PGF = True', extra ]), CS)
  else
    call setup_waves(fx, name, [ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
        'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 1', 'SURFBAND_WAVENUMBERS = 0.1', 'STOKES_PGF = True' ], CS)
  endif
end subroutine setup_pgf

!> A horizontally uniform Stokes drift and Eulerian flow give the same pressure anomaly everywhere, so the
!! Stokes pressure gradient force is zero, with the robust and the original expressions.
subroutine test_pgf_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real, allocatable :: u(:,:,:), v(:,:,:), pfu(:,:,:), pfv(:,:,:)
  integer :: pass

  do pass=1,2
    if (pass == 1) call setup_pgf(fx, "waves_pgf_uniform", CS)
    if (pass == 2) call setup_pgf(fx, "waves_pgf_uniform_orig", CS, 'ROBUST_STOKES_PGF = False')
    call columns(fx, dz, ustar)
    allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=0.3 * fx%US%m_s_to_L_T)
    allocate(v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
    allocate(pfu(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=1.0)
    allocate(pfv(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=1.0)
    CS%STKx0(:,:,:) = 0.12 * fx%US%m_s_to_L_T
    CS%STKy0(:,:,:) = 0.0
    CS%Us_x(:,:,:) = 0.1 * fx%US%m_s_to_L_T
    CS%Us_y(:,:,:) = 0.0
    call Stokes_PGF(fx%G, fx%GV, fx%US, dz, u, v, pfu, pfv, CS)
    call check_real(error, maxval(abs(pfu)), 0.0, more="uniform Stokes drift gives no zonal force", thr=1.0e-30)
    call check_real(error, maxval(abs(pfv)), 0.0, more="uniform Stokes drift gives no meridional force", thr=1.0e-30)
    deallocate(u, v, pfu, pfv)
    call finish(fx, CS)
  enddo
end subroutine test_pgf_uniform

!> Fill the state of the Stokes pressure gradient tests over the data domain: thicknesses [Z ~> m] of the layers of
!! dz_pgf times col_factor, so that the top layer is thinner than 0.1 m in every column, and Lagrangian velocities
!! [L T-1 ~> m s-1] that vary in every direction.  With two bands, the first band has only a zonal and the second only
!! a meridional surface Stokes drift, both varying in both directions; the products of different bands are then 0,
!! as the source leaves them out (#419).  With one band, it has both components.  If set_profiles is
!! true, the layer Stokes drift profiles, which only enter the Eulerian velocity, are set to values that vary in every
!! direction too.  All of the fields are periodic in x, like the grid.
subroutine pgf_state(fx, CS, dz, u, v, set_profiles)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(wave_parameters_CS), pointer   :: CS !< The wave control structure, with 1 or 2 surface bands
  real, allocatable, intent(out) :: dz(:,:,:) !< The layer thicknesses [Z ~> m]
  real, allocatable, intent(out) :: u(:,:,:)  !< The zonal Lagrangian velocity [L T-1 ~> m s-1]
  real, allocatable, intent(out) :: v(:,:,:)  !< The meridional Lagrangian velocity [L T-1 ~> m s-1]
  logical,           intent(in)  :: set_profiles !< If true, set the layer Stokes drift profiles
  ! Local variables
  real, allocatable :: ustar(:,:) ! The friction velocity [Z T-1 ~> m s-1]
  real :: sx, sy ! The surface Stokes drift of the bands [m s-1]
  integer :: i, j, k, I0, J0, ig, jg, nb

  call uneven_columns(fx, dz_pgf, dz, ustar)
  allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz))
  nb = CS%NumBands
  do j=fx%G%jsd,fx%G%jed ; do I0=fx%G%IsdB,fx%G%IedB
    ig = gi(fx%G,I0) ; jg = gj(fx%G,j)
    do k=1,nz
      u(I0,j,k) = (0.3 - 0.05 * real(ig) + 0.04 * real(jg) - 0.02 * real(k)) * fx%US%m_s_to_L_T
      if (set_profiles) CS%Us_x(I0,j,k) = 0.05 * (1.0 + 0.1 * real(ig) - 0.05 * real(jg)) * exp(-0.3 * real(k)) * &
                                          fx%US%m_s_to_L_T
    enddo
    sx = 0.08 + 0.02 * real(ig) + 0.01 * real(jg)
    CS%STKx0(I0,j,1) = sx * fx%US%m_s_to_L_T
    if (nb > 1) CS%STKx0(I0,j,2:nb) = 0.0
  enddo ; enddo
  do J0=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    ig = gi(fx%G,i) ; jg = gj(fx%G,J0)
    do k=1,nz
      v(i,J0,k) = (-0.2 + 0.03 * real(ig) + 0.05 * real(jg) + 0.01 * real(k)) * fx%US%m_s_to_L_T
      if (set_profiles) CS%Us_y(i,J0,k) = 0.03 * (1.0 - 0.08 * real(ig) + 0.1 * real(jg)) * exp(-0.4 * real(k)) * &
                                          fx%US%m_s_to_L_T
    enddo
    sy = 0.04 + 0.01 * real(ig) - 0.015 * real(jg)
    CS%STKy0(i,J0,:) = 0.0
    CS%STKy0(i,J0,nb) = sy * fx%US%m_s_to_L_T
  enddo ; enddo
end subroutine pgf_state

!> The Stokes pressure anomaly [m2 s-2] at the tracer point (i,j), at the interfaces and averaged over the layers,
!! and optionally the layer average of the Lagrangian kinetic energy [m2 s-2].  The anomaly at a depth z is the
!! integral from z to the surface of u_L . du_S/dz, as in the comments of Stokes_PGF and of MOM_dynamics_split_RK2,
!! with the Eulerian velocity of each layer (its Lagrangian velocity less its Stokes drift) and the surface Stokes
!! drift of each band averaged from the velocity points to the tracer point as in Stokes_PGF, and the Stokes drift
!! u_S(z) = sum over the bands of u_S0 exp(2 k z).  Within a layer of Eulerian velocity u_E, P(z) - P(z_top) =
!! u_E . (u_S(z_top) - u_S(z)) + (|u_S(z_top)|**2 - |u_S(z)|**2) / 2, whose layer mean uses the means of exp(2 k z)
!! for each band and of exp(2 (k_l + k_m) z) for each pair of bands.
subroutine exact_pressure(fx, CS, dz, u, v, i, j, p_int, p_lay, ke_lay)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(wave_parameters_CS), pointer   :: CS !< The wave control structure
  real,    intent(in)  :: dz(fx%G%isd:,fx%G%jsd:,:)  !< The layer thicknesses [Z ~> m]
  real,    intent(in)  :: u(fx%G%IsdB:,fx%G%jsd:,:)  !< The zonal Lagrangian velocity [L T-1 ~> m s-1]
  real,    intent(in)  :: v(fx%G%isd:,fx%G%JsdB:,:)  !< The meridional Lagrangian velocity [L T-1 ~> m s-1]
  integer, intent(in)  :: i  !< The zonal index of the tracer point
  integer, intent(in)  :: j  !< The meridional index of the tracer point
  real,    intent(out) :: p_int(nz+1) !< The pressure anomaly at the interfaces [m2 s-2]
  real,    intent(out) :: p_lay(nz)   !< The layer mean of the pressure anomaly [m2 s-2]
  real, optional, intent(out) :: ke_lay(nz) !< The layer mean of the Lagrangian kinetic energy [m2 s-2]
  ! Local variables
  real :: kw(CS%NumBands) ! The wavenumbers of the bands [m-1]
  real :: sx(CS%NumBands), sy(CS%NumBands) ! The surface Stokes drift of the bands at the point [m s-1]
  real :: ue, ve ! The Eulerian velocity of a layer at the point [m s-1]
  real :: h      ! The thickness of a layer [m]
  real :: zt     ! The depth of the top of a layer [m]
  real :: ut, vt, ub, vb ! The Stokes drift at the top and the bottom of a layer [m s-1]
  real :: um, vm ! The layer mean of the Stokes drift [m s-1]
  real :: q_mean ! The layer mean of the square of the Stokes drift [m2 s-2]
  real :: ksum   ! The sum of twice the wavenumbers of two bands [m-1]
  integer :: k, l, m, nb

  nb = CS%NumBands
  do l=1,nb
    kw(l) = CS%WaveNum_Cen(l) * fx%US%m_to_Z
    sx(l) = 0.5 * (CS%STKx0(i-1,j,l) * fx%G%mask2dCu(i-1,j) + CS%STKx0(i,j,l) * fx%G%mask2dCu(i,j)) * &
            fx%US%L_T_to_m_s
    sy(l) = 0.5 * (CS%STKy0(i,j-1,l) * fx%G%mask2dCv(i,j-1) + CS%STKy0(i,j,l) * fx%G%mask2dCv(i,j)) * &
            fx%US%L_T_to_m_s
  enddo
  p_int(1) = 0.0 ; zt = 0.0
  do k=1,nz
    h = dz(i,j,k) * fx%US%Z_to_m
    ue = 0.5 * ((u(i-1,j,k) - CS%Us_x(i-1,j,k)) * fx%G%mask2dCu(i-1,j) + &
                (u(i,j,k) - CS%Us_x(i,j,k)) * fx%G%mask2dCu(i,j)) * fx%US%L_T_to_m_s
    ve = 0.5 * ((v(i,j-1,k) - CS%Us_y(i,j-1,k)) * fx%G%mask2dCv(i,j-1) + &
                (v(i,j,k) - CS%Us_y(i,j,k)) * fx%G%mask2dCv(i,j)) * fx%US%L_T_to_m_s
    ut = 0.0 ; vt = 0.0 ; ub = 0.0 ; vb = 0.0 ; um = 0.0 ; vm = 0.0 ; q_mean = 0.0
    do l=1,nb
      ut = ut + sx(l) * exp(-2.0 * kw(l) * zt) ; vt = vt + sy(l) * exp(-2.0 * kw(l) * zt)
      ub = ub + sx(l) * exp(-2.0 * kw(l) * (zt + h)) ; vb = vb + sy(l) * exp(-2.0 * kw(l) * (zt + h))
      um = um + sx(l) * exp(-2.0 * kw(l) * zt) * ref_omexp_x(2.0 * kw(l) * h)
      vm = vm + sy(l) * exp(-2.0 * kw(l) * zt) * ref_omexp_x(2.0 * kw(l) * h)
      do m=1,nb
        ksum = 2.0 * (kw(l) + kw(m))
        q_mean = q_mean + (sx(l) * sx(m) + sy(l) * sy(m)) * exp(-ksum * zt) * ref_omexp_x(ksum * h)
      enddo
    enddo
    p_lay(k) = p_int(k) + (ue * (ut - um) + ve * (vt - vm)) + 0.5 * ((ut**2 + vt**2) - q_mean)
    p_int(k+1) = p_int(k) + (ue * (ut - ub) + ve * (vt - vb)) + 0.5 * ((ut**2 + vt**2) - (ub**2 + vb**2))
    if (present(ke_lay)) ke_lay(k) = 0.5 * (ue**2 + ve**2) + (ue * um + ve * vm) + 0.5 * q_mean
    zt = zt + h
  enddo
end subroutine exact_pressure

!> Whatever the sign of the force and the expression for the pressure of a layer, the Stokes pressure gradient force
!! is the difference of a pressure field at the tracer points across each face, divided by the spacing, with the
!! same sign everywhere.  So with thicknesses, flows and surface Stokes drift that vary in both directions and are
!! periodic in x, the zonal forces times the spacings add up to zero along each row (whose 4 faces close a periodic
!! loop), and the forces around the four faces between any four neighboring tracer points add up to zero, as the
!! pressure at each tracer point found for the zonal force is the one found for the meridional force.  The robust
!! and the original expressions give the same force in layers that are thicker than 0.1 m on both sides, and the
!! force is zero on the closed faces of the walls.  The pressure of a layer and the sign of the force are checked in
!! test_MOM_wave_interface_bugs (#419 and #420), and the interface pressures in the
!! diagnostic test.  STOKES_PGF only uses the surface bands, so that it gives no force with the other wave methods
!! (a question in #421), which is not tested.
subroutine test_pgf_pressure_field(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:) ! Thicknesses [Z ~> m]
  real, allocatable :: u(:,:,:), v(:,:,:) ! The Lagrangian velocities [L T-1 ~> m s-1]
  real, allocatable :: pfu(:,:,:), pfv(:,:,:) ! The Stokes pressure gradient forces [L T-2 ~> m s-2]
  real, allocatable :: pfu1(:,:,:), pfv1(:,:,:) ! The forces from the robust expressions [L T-2 ~> m s-2]
  real :: fmax ! The largest pressure difference across a face [m2 s-2]
  real :: total ! A sum of pressure differences [m2 s-2]
  integer :: i, j, k, I0, J0, pass

  do pass=1,2
    if (pass == 1) call setup_waves(fx, "waves_pgf_field", [ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
        'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 2', 'SURFBAND_WAVENUMBERS = 0.05, 0.3', 'STOKES_PGF = True' ], CS)
    if (pass == 2) call setup_waves(fx, "waves_pgf_field_orig", [ character(len=80) :: &
        'WAVE_METHOD = "SURFACE_BANDS"', 'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 2', &
        'SURFBAND_WAVENUMBERS = 0.05, 0.3', 'STOKES_PGF = True', 'ROBUST_STOKES_PGF = False' ], CS)
    call pgf_state(fx, CS, dz, u, v, .true.)
    allocate(pfu, mold=u) ; allocate(pfv, mold=v)
    call Stokes_PGF(fx%G, fx%GV, fx%US, dz, u, v, pfu, pfv, CS)
    fmax = 0.0
    do k=1,nz ; do j=fx%G%jsc,fx%G%jec ; do I0=fx%G%isc,fx%G%iec
      fmax = max(fmax, abs(pfu(I0,j,k) * fx%G%dxCu(I0,j)) * fx%US%L_T_to_m_s**2)
    enddo ; enddo ; enddo
    call check(error, fmax > 1.0e-4, more="the zonal Stokes pressure gradient force is not small")
    ! The sum along each periodic row
    do k=1,nz ; do j=fx%G%jsc,fx%G%jec
      total = 0.0
      do I0=fx%G%isc,fx%G%iec ; total = total + pfu(I0,j,k) * fx%G%dxCu(I0,j) * fx%US%L_T_to_m_s**2 ; enddo
      call check_real(error, total, 0.0, thr=1.0e-13 * fmax, &
                      more="the zonal Stokes pressure differences add up to zero along a periodic row")
    enddo ; enddo
    ! The sum around each loop of four faces between tracer points (i,j), (i+1,j), (i+1,j+1) and (i,j+1)
    do k=1,nz ; do J0=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec-1
      total = ((pfu(i,J0,k) * fx%G%dxCu(i,J0) + pfv(i+1,J0,k) * fx%G%dyCv(i+1,J0)) - &
               (pfu(i,J0+1,k) * fx%G%dxCu(i,J0+1) + pfv(i,J0,k) * fx%G%dyCv(i,J0))) * fx%US%L_T_to_m_s**2
      call check_real(error, total, 0.0, thr=1.0e-13 * fmax, &
                      more="the Stokes pressure differences add up to zero around four faces")
    enddo ; enddo ; enddo
    call check(error, maxval(abs(pfv(fx%G%isc:fx%G%iec,fx%G%jsc,:))) * fx%US%L_T2_to_m_s2 > 1.0e-10, &
               more="the meridional Stokes pressure gradient force is not zero")
    call check_real(error, maxval(abs(pfv(:,fx%G%JscB,:))) + maxval(abs(pfv(:,fx%G%JecB,:))), 0.0, &
                    more="no Stokes pressure gradient force on the closed faces of the walls", thr=1.0e-30)
    if (pass == 1) then
      allocate(pfu1, source=pfu) ; allocate(pfv1, source=pfv)
    else
      ! The original expressions divide the integral over a layer by max(0.1 m, h) (L1815 of the source), so they
      ! differ from the robust ones in the top layer, which is thinner than 0.1 m.  Whether that floor should stay
      ! once the pressure of a layer is corrected is a question in #419, so that layer is not compared.
      do k=2,nz
        do j=fx%G%jsc,fx%G%jec ; do I0=fx%G%IscB,fx%G%IecB
          call check_real(error, pfu(I0,j,k) * fx%G%dxCu(I0,j) * fx%US%L_T_to_m_s**2, &
                          pfu1(I0,j,k) * fx%G%dxCu(I0,j) * fx%US%L_T_to_m_s**2, thr=1.0e-11 * fmax, &
                          more="the original and robust expressions give the same zonal force in thick layers")
        enddo ; enddo
        do J0=fx%G%JscB,fx%G%JecB ; do i=fx%G%isc,fx%G%iec
          call check_real(error, pfv(i,J0,k) * fx%G%dyCv(i,J0) * fx%US%L_T_to_m_s**2, &
                          pfv1(i,J0,k) * fx%G%dyCv(i,J0) * fx%US%L_T_to_m_s**2, thr=1.0e-11 * fmax, &
                          more="the original and robust expressions give the same meridional force in thick layers")
        enddo ; enddo
      enddo
    endif
    deallocate(pfu, pfv)
    call finish(fx, CS)
  enddo
end subroutine test_pgf_pressure_field

!> Fill the state of the example of the Stokes pressure in #419: horizontally uniform columns of
!! layers of dz_col, an Eulerian flow of 0.3 m s-1 in x, no Stokes drift profile, and surface Stokes drift in x
!! that grows by 0.05 m s-1 per cell, in bands whose shares of it are frac, so that the surface Stokes drift
!! averaged to the tracer points is 0.1 m s-1 at isc and 0.15 m s-1 at isc+1.
subroutine column_state(fx, CS, frac, dz, u, v)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(wave_parameters_CS), pointer   :: CS !< The wave control structure
  real,              intent(in)  :: frac(:)   !< The share of each band in the surface Stokes drift [nondim]
  real, allocatable, intent(out) :: dz(:,:,:) !< The layer thicknesses [Z ~> m]
  real, allocatable, intent(out) :: u(:,:,:)  !< The zonal Lagrangian velocity [L T-1 ~> m s-1]
  real, allocatable, intent(out) :: v(:,:,:)  !< The meridional Lagrangian velocity [L T-1 ~> m s-1]
  integer :: k, b, I0

  allocate(dz(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz))
  do k=1,nz ; dz(:,:,k) = dz_col(k) * fx%US%m_to_Z ; enddo
  allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=0.3 * fx%US%m_s_to_L_T)
  allocate(v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  CS%Us_x(:,:,:) = 0.0 ; CS%Us_y(:,:,:) = 0.0 ; CS%STKy0(:,:,:) = 0.0
  do b=1,size(frac) ; do I0=fx%G%IsdB,fx%G%IedB
    CS%STKx0(I0,:,b) = frac(b) * (0.125 + 0.05 * real(I0 - fx%G%isc)) * fx%US%m_s_to_L_T
  enddo ; enddo
end subroutine column_state

!> The Stokes pressure of a layer, whose difference across a face gives the force, should be the layer mean of the
!! pressure anomaly at the tracer point.  The source uses P_top + sum_l [A_l e_t omx(2 k h) + B_l e_t**2 omx(4 k h)]
!! (the layer mean of the increments, where the increment of the pressure from the top of the layer is
!! A_l e_t (1 - e(z)) + B_l e_t**2 (1 - e(z)**2), which needs 1 - omx), so that its layer pressures are wrong
!! (#419).  The magnitude of the force times the spacing is compared with the difference of the
!! exact layer means, whatever the sign of the force, in the example of the issue (layers of 1 cm to 50 m), and
!! with the uneven columns and flows of the pressure field test, with the robust expressions in every layer and with
!! the original ones below the top layer, which is thinner than their 0.1 m floor.  This fails until the issue is
!! fixed.
subroutine test_bug_pgf_layer_mean(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:) ! Thicknesses [Z ~> m]
  real, allocatable :: u(:,:,:), v(:,:,:) ! The Lagrangian velocities [L T-1 ~> m s-1]
  real, allocatable :: pfu(:,:,:), pfv(:,:,:) ! The Stokes pressure gradient forces [L T-2 ~> m s-2]
  real :: p_int(nz+1), p_lay(nz) ! The pressure anomaly at interfaces and of layers at one point [m2 s-2]
  real :: q_int(nz+1), q_lay(nz) ! The pressure anomaly at interfaces and of layers at the next point [m2 s-2]
  real :: fmax ! The largest pressure difference across a face [m2 s-2]
  real :: dmax_u, dmax_v ! The largest differences of the zonal and meridional forces times the spacing from
                         ! the differences of the layer means [m2 s-2]
  integer :: i, j, k, I0, J0, pass, k0

  call setup_pgf(fx, "waves_bug_pgf_mean", CS)
  call column_state(fx, CS, [1.0], dz, u, v)
  allocate(pfu, mold=u) ; allocate(pfv, mold=v)
  call Stokes_PGF(fx%G, fx%GV, fx%US, dz, u, v, pfu, pfv, CS)
  i = fx%G%isc ; j = fx%G%jsc
  call exact_pressure(fx, CS, dz, u, v, i, j, p_int, p_lay)
  call exact_pressure(fx, CS, dz, u, v, i+1, j, q_int, q_lay)
  do k=1,nz
    call check_real(error, abs(pfu(i,j,k) * fx%G%dxCu(i,j)) * fx%US%L_T_to_m_s**2, abs(q_lay(k) - p_lay(k)), &
        thr=1.0e-9, rel=.true., more="the Stokes force times the spacing is the difference of the layer mean "//&
        "pressures, in the example of #419")
  enddo
  deallocate(pfu, pfv)
  call finish(fx, CS)

  do pass=1,2
    if (pass == 1) call setup_waves(fx, "waves_bug_pgf_mean2", [ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
        'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 2', 'SURFBAND_WAVENUMBERS = 0.05, 0.3', 'STOKES_PGF = True' ], CS)
    if (pass == 2) call setup_waves(fx, "waves_bug_pgf_mean3", [ character(len=80) :: &
        'WAVE_METHOD = "SURFACE_BANDS"', 'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 2', &
        'SURFBAND_WAVENUMBERS = 0.05, 0.3', 'STOKES_PGF = True', 'ROBUST_STOKES_PGF = False' ], CS)
    k0 = pass
    call pgf_state(fx, CS, dz, u, v, .true.)
    allocate(pfu, mold=u) ; allocate(pfv, mold=v)
    call Stokes_PGF(fx%G, fx%GV, fx%US, dz, u, v, pfu, pfv, CS)
    fmax = 0.0
    do k=1,nz ; do j=fx%G%jsc,fx%G%jec ; do I0=fx%G%isc,fx%G%iec
      fmax = max(fmax, abs(pfu(I0,j,k) * fx%G%dxCu(I0,j)) * fx%US%L_T_to_m_s**2)
    enddo ; enddo ; enddo
    ! The largest difference over the faces between tracer points of the domain
    dmax_u = 0.0 ; dmax_v = 0.0
    do j=fx%G%jsc,fx%G%jec ; do I0=fx%G%isc,fx%G%iec-1
      call exact_pressure(fx, CS, dz, u, v, I0, j, p_int, p_lay)
      call exact_pressure(fx, CS, dz, u, v, I0+1, j, q_int, q_lay)
      do k=k0,nz
        dmax_u = max(dmax_u, abs(abs(pfu(I0,j,k) * fx%G%dxCu(I0,j)) * fx%US%L_T_to_m_s**2 - abs(q_lay(k) - p_lay(k))))
      enddo
    enddo ; enddo
    do J0=fx%G%jsc,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
      call exact_pressure(fx, CS, dz, u, v, i, J0, p_int, p_lay)
      call exact_pressure(fx, CS, dz, u, v, i, J0+1, q_int, q_lay)
      do k=k0,nz
        dmax_v = max(dmax_v, abs(abs(pfv(i,J0,k) * fx%G%dyCv(i,J0)) * fx%US%L_T_to_m_s**2 - abs(q_lay(k) - p_lay(k))))
      enddo
    enddo ; enddo
    call check_real(error, dmax_u, 0.0, thr=1.0e-9 * fmax, more="the zonal Stokes force times the spacing is the "//&
                    "difference of the layer mean pressures, with uneven columns and flows")
    call check_real(error, dmax_v, 0.0, thr=1.0e-9 * fmax, more="the meridional Stokes force times the spacing is "//&
                    "the difference of the layer mean pressures, with uneven columns and flows")
    deallocate(pfu, pfv)
    call finish(fx, CS)
  enddo
end subroutine test_bug_pgf_layer_mean

!> Splitting a band into two bands with the same wavenumber and half of its surface Stokes drift each does not
!! change the Stokes drift, so it should not change the Stokes pressure gradient force.  The source sums
!! |u_S0|**2 / 2 over the bands, without the products of different bands in |u_S|**2 / 2, so that the force
!! changes (#419).  This fails until the issue is fixed.
subroutine test_bug_pgf_bands(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:) ! Thicknesses [Z ~> m]
  real, allocatable :: u(:,:,:), v(:,:,:) ! The Lagrangian velocities [L T-1 ~> m s-1]
  real, allocatable :: pfu(:,:,:), pfv(:,:,:) ! The Stokes pressure gradient forces [L T-2 ~> m s-2]
  real, allocatable :: pf1(:,:,:) ! The zonal force with one band [L T-2 ~> m s-2]
  integer :: k, i, j

  call setup_pgf(fx, "waves_bug_pgf_band1", CS)
  call column_state(fx, CS, [1.0], dz, u, v)
  allocate(pfu, mold=u) ; allocate(pfv, mold=v)
  call Stokes_PGF(fx%G, fx%GV, fx%US, dz, u, v, pfu, pfv, CS)
  allocate(pf1, source=pfu)
  deallocate(pfu, pfv)
  call finish(fx, CS)
  call setup_waves(fx, "waves_bug_pgf_band2", [ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
      'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 2', 'SURFBAND_WAVENUMBERS = 0.1, 0.1', 'STOKES_PGF = True' ], CS)
  call column_state(fx, CS, [0.5, 0.5], dz, u, v)
  allocate(pfu, mold=u) ; allocate(pfv, mold=v)
  call Stokes_PGF(fx%G, fx%GV, fx%US, dz, u, v, pfu, pfv, CS)
  i = fx%G%isc ; j = fx%G%jsc
  call check(error, abs(pf1(i,j,1)) > 0.0, more="the force of one band is not zero")
  do k=1,nz
    call check_real(error, pfu(i,j,k) * fx%US%L_T2_to_m_s2, pf1(i,j,k) * fx%US%L_T2_to_m_s2, thr=1.0e-12, &
        rel=.true., more="splitting a band into two equal bands does not change the Stokes pressure force")
  enddo
  deallocate(pfu, pfv)
  call finish(fx, CS)
end subroutine test_bug_pgf_bands

!> The Stokes pressure gradient force is minus the gradient of the Stokes pressure anomaly, the integral from the
!! depth to the surface of u_L . du_S/dz, as in the comments of MOM_dynamics_split_RK2 (PFu_Stokes = -d/dx int_r
!! (u_L*duS/dr)): with the Craik-Leibovich vortex force written for the Lagrangian velocity, the pressure of the
!! Eulerian equations is the hydrostatic pressure plus this anomaly, up to a part that does not depend on depth.
!! The source uses +(P_r - P_l) / dx (#420).  Two checks:
!!  - Deep in a column, where the Stokes drift has decayed (exp(-2 k z) < 2e-8), every expression for the pressure
!!    of a layer gives the anomaly there, which does not depend on how the layer means are found, so that the
!!    force times the spacing should be minus its difference.
!!  - With a uniform Eulerian flow and no rotation, P + |u_L|**2 / 2 does not depend on depth, so the sum of the
!!    force and minus the gradient of the layer mean of the Lagrangian kinetic energy is the same in every layer.
!!    This needs both the sign and the layer means (#419) to be right.
!! This fails until the issues are fixed.
subroutine test_bug_pgf_sign(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:) ! Thicknesses [Z ~> m]
  real, allocatable :: u(:,:,:), v(:,:,:) ! The Lagrangian velocities [L T-1 ~> m s-1]
  real, allocatable :: pfu(:,:,:), pfv(:,:,:) ! The Stokes pressure gradient forces [L T-2 ~> m s-2]
  real :: p_int(nz+1), p_lay(nz), ke_l(nz) ! Pressure anomalies and kinetic energy at one point [m2 s-2]
  real :: q_int(nz+1), q_lay(nz), ke_r(nz) ! Pressure anomalies and kinetic energy at the next point [m2 s-2]
  real :: total(nz) ! The force times the spacing less the difference of kinetic energy [m2 s-2]
  real, parameter :: dz_deep(nz) = [1.0, 4.0, 10.0, 15.0, 30.0] ! Layer thicknesses that put the top of the
                                   ! bottom layer at 30 m, where exp(2 k z) = 1.5e-8 [m]
  integer :: i, j, k

  call setup_waves(fx, "waves_bug_pgf_sign", [ character(len=80) :: 'WAVE_METHOD = "SURFACE_BANDS"', &
      'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 1', 'SURFBAND_WAVENUMBERS = 0.3', 'STOKES_PGF = True' ], CS)
  call column_state(fx, CS, [1.0], dz, u, v)
  do k=1,nz ; dz(:,:,k) = dz_deep(k) * fx%US%m_to_Z ; enddo
  allocate(pfu, mold=u) ; allocate(pfv, mold=v)
  call Stokes_PGF(fx%G, fx%GV, fx%US, dz, u, v, pfu, pfv, CS)
  i = fx%G%isc ; j = fx%G%jsc
  call exact_pressure(fx, CS, dz, u, v, i, j, p_int, p_lay)
  call exact_pressure(fx, CS, dz, u, v, i+1, j, q_int, q_lay)
  call check(error, abs(q_int(nz+1) - p_int(nz+1)) > 1.0e-3, more="the deep pressure anomaly varies")
  call check_real(error, pfu(i,j,nz) * fx%G%dxCu(i,j) * fx%US%L_T_to_m_s**2, -(q_int(nz) - p_int(nz)), thr=1.0e-6, &
      rel=.true., more="deep in the column, the Stokes force times the spacing is minus the difference of the anomaly")
  deallocate(pfu, pfv)
  call finish(fx, CS)

  call setup_pgf(fx, "waves_bug_pgf_balance", CS)
  call column_state(fx, CS, [1.0], dz, u, v)
  allocate(pfu, mold=u) ; allocate(pfv, mold=v)
  call Stokes_PGF(fx%G, fx%GV, fx%US, dz, u, v, pfu, pfv, CS)
  call exact_pressure(fx, CS, dz, u, v, i, j, p_int, p_lay, ke_l)
  call exact_pressure(fx, CS, dz, u, v, i+1, j, q_int, q_lay, ke_r)
  do k=1,nz
    total(k) = pfu(i,j,k) * fx%G%dxCu(i,j) * fx%US%L_T_to_m_s**2 - (ke_r(k) - ke_l(k))
  enddo
  do k=1,nz-1
    call check_real(error, total(k), total(nz), thr=1.0e-8, rel=.true., more="with a uniform Eulerian flow, the "//&
        "Stokes force less the gradient of the Lagrangian kinetic energy is the same in every layer")
  enddo
  deallocate(pfu, pfv)
  call finish(fx, CS)
end subroutine test_bug_pgf_sign

!> The explicit mixing of Stokes drift should only move momentum between layers, so the momentum of each column
!! at a velocity point should not change, and the two bottom layers should exchange momentum through the interface
!! between them.  The source only uses the flux below a layer if k < ke-1, which leaves out the flux through the
!! interface above the bottom layer from the layer above it (#423, and see #151).  This fails until
!! the issue is fixed.
subroutine test_bug_stokes_mixing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: h(:,:,:), dz(:,:,:) ! Thicknesses [H ~> m or kg m-2] and [Z ~> m]
  real, allocatable :: u(:,:,:), v(:,:,:) ! Velocities [L T-1 ~> m s-1]
  real :: du(nz)    ! The expected change of the velocity [m s-1]
  real :: h_vel(nz) ! The thicknesses at a velocity point [m]
  real :: dt        ! The time step [s]
  integer :: j, k, I0, ig, jg

  call setup_waves(fx, "waves_bug_stokes_mixing", [ character(len=80) :: 'WAVE_METHOD = "EFACTOR"' ], CS)
  call mixing_state(fx, CS, h, dz)
  allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=0.0)
  allocate(v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  dt = 100.0
  call StokesMixing(fx%G, fx%GV, dt * fx%US%s_to_T, h, dz, u, v, CS)
  j = fx%G%jsc ; I0 = fx%G%isc
  ig = gi(fx%G,I0) ; jg = gj(fx%G,j)
  call mixing_change(1, ig, jg, modulo(ig, 4) + 1, jg, dt, du, h_vel)
  call check_real(error, sum(u(I0,j,:) * h_vel(:)) * fx%US%L_T_to_m_s, 0.0, thr=1.0e-10 * abs(du(1) * h_vel(1)), &
                  more="Stokes mixing conserves the momentum of the column")
  do k=nz-1,nz
    call check_real(error, u(I0,j,k) * fx%US%L_T_to_m_s, du(k), more="Stokes mixing of the two bottom layers", &
                    thr=1.0e-10, rel=.true.)
  enddo
  call finish(fx, CS)
end subroutine test_bug_stokes_mixing

!> The two branches of the Stokes drift of Li et al. (2017) should agree where they switch, at root_2kz = 1e-3.
!! The series of the branch for small root_2kz has the coefficient 1.0839648 for root_2kz**2, where the Taylor
!! series of r2 + r4 gives 1.2839648 (#424), so that the two differ by 2e-7 of the Stokes drift there.
!! With the right coefficient, they differ by O(root_2kz**4).  This fails until the issue is fixed.
subroutine test_bug_lf17_branches(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real :: u10_L  ! The 10 m wind speed [L T-1 ~> m s-1]
  real :: depth  ! The averaging depth [m]
  real :: us_lo, us_hi ! The surface layer Stokes drift on either side of the switch [L T-1 ~> m s-1]
  real :: La     ! The Langmuir number [nondim]
  real :: kph    ! The peak wavenumber [m-1]

  call setup_waves(fx, "waves_bug_lf17", [ character(len=80) :: 'WAVE_METHOD = "LF17"' ], CS)
  call ust_2_u10_coare3p5(ustar_mks * sqrt(Rho0_mks / 1.225) * fx%US%m_to_Z * fx%US%T_to_s, u10_L, fx%GV, fx%US, CS)
  kph = lf17_kphil(u10_L * fx%US%L_T_to_m_s, 0.0246, g_mks)
  depth = (1.0e-3 * (1.0 - 1.0e-9))**2 / (2.0 * kph)
  call get_StokesSL_LiFoxKemper(ustar_mks * fx%US%m_to_Z * fx%US%T_to_s, depth * fx%US%m_to_Z, fx%GV, fx%US, CS, &
                                us_lo, La)
  depth = (1.0e-3 * (1.0 + 1.0e-9))**2 / (2.0 * kph)
  call get_StokesSL_LiFoxKemper(ustar_mks * fx%US%m_to_Z * fx%US%T_to_s, depth * fx%US%m_to_Z, fx%GV, fx%US, CS, &
                                us_hi, La)
  call check_real(error, us_lo * fx%US%L_T_to_m_s, us_hi * fx%US%L_T_to_m_s, thr=1.0e-10, rel=.true., &
                  more="the two branches of the LF17 Stokes drift agree where they switch")
  call finish(fx, CS)
end subroutine test_bug_lf17_branches

!> On an f-plane the Coriolis-Stokes acceleration is -f z-hat cross u_s: du/dt = f v_s and dv/dt = -f u_s, found
!! at velocity points from the Stokes drift of the neighboring points of the other component.
subroutine test_coriolis_stokes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: h(:,:,:), u(:,:,:), v(:,:,:), u0(:,:,:), v0(:,:,:)
  real :: dt, fa, fb, expect, a1, b1, c1, a2, b2, c2, sc
  integer :: i, j, k, I0, J0

  call setup_waves(fx, "waves_coriolis_stokes", [ character(len=80) :: 'WAVE_METHOD = "EFACTOR"' ], CS)
  allocate(h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz), source=1.0)
  allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=0.1 * fx%US%m_s_to_L_T)
  allocate(v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=-0.2 * fx%US%m_s_to_L_T)
  allocate(u0, source=u) ; allocate(v0, source=v)
  a1 = 0.10 ; b1 = 0.01 ; c1 = 0.02 ; a2 = 0.05 ; b2 = -0.01 ; c2 = 0.03
  do k=1,nz
    sc = 1.0 + 0.1 * real(k)
    do j=fx%G%jsd,fx%G%jed ; do I0=fx%G%IsdB,fx%G%IedB
      CS%Us_x(I0,j,k) = sc * (a1 + b1 * real(I0) + c1 * real(j)) * fx%US%m_s_to_L_T
    enddo ; enddo
    do J0=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      CS%Us_y(i,J0,k) = sc * (a2 + b2 * real(J0) + c2 * real(i)) * fx%US%m_s_to_L_T
    enddo ; enddo
  enddo
  dt = 600.0
  call check(error, fx%G%CoriolisBu(fx%G%iscB,fx%G%jscB) * fx%US%s_to_T > 1.0e-4, more="the Coriolis parameter is set")
  call CoriolisStokes(fx%G, fx%GV, dt * fx%US%s_to_T, h, u, v, CS)
  do k=1,nz
    sc = 1.0 + 0.1 * real(k)
    do j=fx%G%jsc,fx%G%jec ; do I0=fx%G%iscB,fx%G%iecB
      fa = fx%G%CoriolisBu(I0,j-1) * fx%US%s_to_T ; fb = fx%G%CoriolisBu(I0,j) * fx%US%s_to_T
      ! The meridional Stokes drift averaged to the u-point from the four surrounding points
      expect = dt * 0.5 * sc * ((a2 + b2 * real(j-1) + c2 * (real(I0) + 0.5)) * fa + &
                                (a2 + b2 * real(j)   + c2 * (real(I0) + 0.5)) * fb)
      call check_real(error, (u(I0,j,k) - u0(I0,j,k)) * fx%US%L_T_to_m_s, expect, &
          more="Coriolis-Stokes tendency of u", &
                      thr=1.0e-10, rel=.true.)
    enddo ; enddo
    do J0=fx%G%jscB,fx%G%jecB ; do i=fx%G%isc,fx%G%iec
      fa = fx%G%CoriolisBu(i-1,J0) * fx%US%s_to_T ; fb = fx%G%CoriolisBu(i,J0) * fx%US%s_to_T
      expect = -dt * 0.5 * sc * ((a1 + b1 * real(i-1) + c1 * (real(J0) + 0.5)) * fa + &
                                 (a1 + b1 * real(i)   + c1 * (real(J0) + 0.5)) * fb)
      call check_real(error, (v(i,J0,k) - v0(i,J0,k)) * fx%US%L_T_to_m_s, expect, &
          more="Coriolis-Stokes tendency of v", &
                      thr=1.0e-10, rel=.true.)
    enddo ; enddo
  enddo
  ! With no Stokes drift there is no change
  CS%Us_x(:,:,:) = 0.0 ; CS%Us_y(:,:,:) = 0.0
  u0(:,:,:) = u(:,:,:) ; v0(:,:,:) = v(:,:,:)
  call CoriolisStokes(fx%G, fx%GV, dt * fx%US%s_to_T, h, u, v, CS)
  call check_real(error, maxval(abs(u - u0)) + maxval(abs(v - v0)), 0.0, more="no Stokes drift gives no change", &
                  thr=1.0e-30)
  call finish(fx, CS)
end subroutine test_coriolis_stokes

!> Fill the state of the Stokes mixing tests: thicknesses [H ~> m or kg m-2] and [Z ~> m] that vary in both
!! horizontal directions, a Stokes viscosity at the interfaces that varies in every direction, and Stokes drift
!! profiles that vary in every direction, with a different vertical profile for the meridional drift
subroutine mixing_state(fx, CS, h, dz)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(wave_parameters_CS), pointer   :: CS !< The wave control structure
  real, allocatable, intent(out) :: h(:,:,:)  !< The layer thicknesses [H ~> m or kg m-2]
  real, allocatable, intent(out) :: dz(:,:,:) !< The layer thicknesses [Z ~> m]
  ! Local variables
  real, allocatable :: ustar(:,:) ! The friction velocity [Z T-1 ~> m s-1]
  integer :: i, j, k, I0, J0

  call uneven_columns(fx, dz_m, dz, ustar)
  allocate(h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz))
  if (allocated(CS%KvS)) deallocate(CS%KvS)
  allocate(CS%KvS(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz))
  do k=1,nz ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    h(i,j,k) = dz_m(k) * col_factor(gi(fx%G,i), gj(fx%G,j)) * fx%GV%m_to_H
    CS%KvS(i,j,k) = mixing_kv(gi(fx%G,i), gj(fx%G,j), k) * fx%GV%m2_s_to_HZ_T
  enddo ; enddo ; enddo
  do k=1,nz
    do j=fx%G%jsd,fx%G%jed ; do I0=fx%G%IsdB,fx%G%IedB
      CS%Us_x(I0,j,k) = mixing_us(1, gi(fx%G,I0), gj(fx%G,j), k) * fx%US%m_s_to_L_T
    enddo ; enddo
    do J0=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      CS%Us_y(i,J0,k) = mixing_us(2, gi(fx%G,i), gj(fx%G,J0), k) * fx%US%m_s_to_L_T
    enddo ; enddo
  enddo
end subroutine mixing_state

!> The Stokes viscosity [m2 s-1] at the top interface of layer k of the column with global indices ig and jg
real function mixing_kv(ig, jg, k)
  integer, intent(in) :: ig !< The zonal index in the global domain
  integer, intent(in) :: jg !< The meridional index in the global domain
  integer, intent(in) :: k  !< The layer

  mixing_kv = 0.02 * (1.0 + 0.1 * real(ig) - 0.05 * real(jg)) * (1.0 + 0.3 * real(k))
end function mixing_kv

!> The Stokes drift [m s-1] of layer k in direction dir (1 for x, 2 for y) at the velocity point with global
!! indices ig and jg in the Stokes mixing tests
real function mixing_us(dir, ig, jg, k)
  integer, intent(in) :: dir !< The direction, 1 for x and 2 for y
  integer, intent(in) :: ig  !< The zonal index in the global domain
  integer, intent(in) :: jg  !< The meridional index in the global domain
  integer, intent(in) :: k   !< The layer
  real, parameter :: us(nz) = [0.20, 0.12, 0.07, 0.04, 0.02] ! A profile of Stokes drift [m s-1]

  if (dir == 1) then
    mixing_us = us(k) * (1.0 + 0.05 * real(ig) + 0.03 * real(jg))
  else
    mixing_us = 0.5 * us(nz+1-k) * (1.0 - 0.04 * real(ig) + 0.05 * real(jg))
  endif
end function mixing_us

!> The expected change [m s-1] of the velocity of each layer at the velocity point between the columns at the global
!! indices (ig1, jg1) and (ig2, jg2) from Stokes mixing in a time step dt [s] with the Stokes drift of direction dir:
!! the flux K du_s/dz through each interface, with the viscosity of the interface, the thicknesses and the distance
!! between the layer centers averaged to the velocity point, divided by the thickness of the layer.  All interfaces
!! between layers have a flux, and the surface and the bottom have none.
subroutine mixing_change(dir, ig1, jg1, ig2, jg2, dt, du, h_vel)
  integer, intent(in)  :: dir !< The direction, 1 for x and 2 for y
  integer, intent(in)  :: ig1 !< The zonal index of the first column in the global domain
  integer, intent(in)  :: jg1 !< The meridional index of the first column in the global domain
  integer, intent(in)  :: ig2 !< The zonal index of the second column in the global domain
  integer, intent(in)  :: jg2 !< The meridional index of the second column in the global domain
  real,    intent(in)  :: dt  !< The time step [s]
  real,    intent(out) :: du(nz)    !< The change of the velocity of each layer [m s-1]
  real,    intent(out) :: h_vel(nz) !< The thickness of each layer at the velocity point [m]
  ! Local variables
  real :: flux(nz+1) ! The downward flux of momentum through each interface [m2 s-2]
  real :: kv ! The viscosity at an interface at the velocity point [m2 s-1]
  integer :: k

  call face_thicknesses(dz_m, ig1, jg1, ig2, jg2, h_vel)
  flux(:) = 0.0
  do k=2,nz
    kv = 0.5 * (mixing_kv(ig1, jg1, k) + mixing_kv(ig2, jg2, k))
    if (dir == 1) then
      flux(k) = kv * (mixing_us(1, ig1, jg1, k-1) - mixing_us(1, ig1, jg1, k)) / (0.5 * (h_vel(k) + h_vel(k-1)))
    else
      flux(k) = kv * (mixing_us(2, ig1, jg1, k-1) - mixing_us(2, ig1, jg1, k)) / (0.5 * (h_vel(k) + h_vel(k-1)))
    endif
  enddo
  do k=1,nz ; du(k) = dt * (flux(k) - flux(k+1)) / h_vel(k) ; enddo
end subroutine mixing_change

!> The explicit mixing of Stokes drift moves momentum between layers with the flux K du_s/dz at each interface, with
!! the viscosity, the thicknesses and the distance between the layer centers averaged to the velocity points, which
!! is checked with thicknesses, viscosities and drifts that vary in every direction.  A uniform Stokes drift is not
!! mixed, and without viscosity nothing changes.  The source leaves out the flux through the interface above the
!! bottom layer from the layer above it, so the two bottom layers are checked in test_MOM_wave_interface_bugs
!! (#423), and here only the layers above them.
subroutine test_stokes_mixing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: h(:,:,:), dz(:,:,:) ! Thicknesses [H ~> m or kg m-2] and [Z ~> m]
  real, allocatable :: u(:,:,:), v(:,:,:) ! Velocities [L T-1 ~> m s-1]
  real :: du(nz)    ! The expected change of the velocity [m s-1]
  real :: h_vel(nz) ! The thicknesses at a velocity point [m]
  real :: dt        ! The time step [s]
  integer :: i, j, k, I0, J0, ig, jg

  call setup_waves(fx, "waves_stokes_mixing", [ character(len=80) :: 'WAVE_METHOD = "EFACTOR"' ], CS)
  call mixing_state(fx, CS, h, dz)
  allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz), source=0.0)
  allocate(v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz), source=0.0)
  dt = 100.0
  call StokesMixing(fx%G, fx%GV, dt * fx%US%s_to_T, h, dz, u, v, CS)
  do j=fx%G%jsc,fx%G%jec ; do I0=fx%G%IscB,fx%G%IecB
    ig = gi(fx%G,I0) ; jg = gj(fx%G,j)
    call mixing_change(1, ig, jg, modulo(ig, 4) + 1, jg, dt, du, h_vel)
    do k=1,nz-2
      call check_real(error, u(I0,j,k) * fx%US%L_T_to_m_s, du(k), more="Stokes mixing of u", thr=1.0e-10, rel=.true.)
    enddo
    ! The top three layers exchange momentum between themselves with the same fluxes, so that the momentum of the
    ! three layers changes only by the flux through the base of the third layer.
    call check_real(error, sum(u(I0,j,1:3) * h_vel(1:3)) * fx%US%L_T_to_m_s, sum(du(1:3) * h_vel(1:3)), &
                    more="momentum of the top three layers changes only by the flux through their base", &
                    thr=1.0e-10 * abs(du(3) * h_vel(3)))
  enddo ; enddo
  do J0=fx%G%JscB+1,fx%G%JecB-1 ; do i=fx%G%isc,fx%G%iec
    ig = gi(fx%G,i) ; jg = gj(fx%G,J0)
    call mixing_change(2, ig, jg, ig, jg + 1, dt, du, h_vel)
    do k=1,nz-2
      call check_real(error, v(i,J0,k) * fx%US%L_T_to_m_s, du(k), more="Stokes mixing of v", thr=1.0e-10, rel=.true.)
    enddo
  enddo ; enddo
  call check(error, maxval(abs(u)) > 0.0, more="the Stokes mixing changes the velocity")
  ! A uniform Stokes drift is not mixed
  u(:,:,:) = 0.0 ; v(:,:,:) = 0.0
  CS%Us_x(:,:,:) = 0.1 * fx%US%m_s_to_L_T ; CS%Us_y(:,:,:) = -0.1 * fx%US%m_s_to_L_T
  call StokesMixing(fx%G, fx%GV, dt * fx%US%s_to_T, h, dz, u, v, CS)
  call check_real(error, maxval(abs(u)) + maxval(abs(v)), 0.0, more="a uniform Stokes drift is not mixed", thr=1.0e-30)
  ! With no viscosity nothing is mixed
  call mixing_state(fx, CS, h, dz)
  CS%KvS(:,:,:) = 0.0
  call StokesMixing(fx%G, fx%GV, dt * fx%US%s_to_T, h, dz, u, v, CS)
  call check_real(error, maxval(abs(u)) + maxval(abs(v)), 0.0, more="no Stokes viscosity gives no mixing", thr=1.0e-30)
  call finish(fx, CS)
end subroutine test_stokes_mixing

!> The tendency of the Stokes drift between dynamics steps is found only on dynamics steps, from the profile of the
!! previous dynamics step, which is registered for the restart files
subroutine test_ddt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  type(MOM_restart_CS), pointer :: rcs => NULL() ! The restart control structure
  real, allocatable :: dz(:,:,:), ustar(:,:), us1(:,:,:)
  real :: dt
  integer :: k

  call test_fixture_init(fx, "waves_ddt", [ character(len=80) :: 'USE_WAVES = True', 'STOKES_DDT = True', &
      'WAVE_METHOD = "SURFACE_BANDS"', 'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 1', &
      'SURFBAND_WAVENUMBERS = 0.1', 'SURFBAND_STOKES_X = 0.1', 'SURFBAND_STOKES_Y = 0.05' ])
  call restart_init(fx%PF, rcs)
  call waves_register_restarts(CS, fx%G%HI, fx%GV, fx%US, fx%PF, rcs)
  call check(error, allocated(CS%Us_x_prev) .and. allocated(CS%Us_y_prev), more="the previous profiles are allocated")
  call check(error, lbound(CS%Us_x_prev, 1), fx%G%IsdB, more="the previous profile has the bounds of the u grid")
  call check(error, size(CS%Us_y_prev, 3), nz, more="the previous profile has a layer for each layer")
  call MOM_wave_interface_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, CS, fx%diag)
  call columns(fx, dz, ustar)
  dt = 100.0 * fx%US%s_to_T
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, dt, .false.)
  call check_real(error, maxval(abs(CS%ddt_Us_x)), 0.0, more="no tendency without a dynamics step", thr=1.0e-30)
  call check_real(error, maxval(abs(CS%Us_x_prev)), 0.0, &
      more="the previous profile is not updated off dynamics steps", &
                  thr=1.0e-30)
  allocate(us1, source=CS%Us_x)
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, dt, .true.)
  do k=1,nz
    call check_real(error, CS%ddt_Us_x(fx%G%iscB,fx%G%jsc,k) * fx%US%L_T2_to_m_s2, &
                    us1(fx%G%iscB,fx%G%jsc,k) * fx%US%L_T_to_m_s / 100.0, &
                        more="the first tendency is the drift over dt", &
                    thr=1.0e-12, rel=.true.)
    call check_real(error, CS%ddt_Us_y(fx%G%isc,fx%G%jscB,k) * fx%US%L_T2_to_m_s2, &
                    CS%Us_y(fx%G%isc,fx%G%jscB,k) * fx%US%L_T_to_m_s / 100.0, more="the first meridional tendency", &
                    thr=1.0e-12, rel=.true.)
  enddo
  call check_real_array(error, CS%Us_x_prev(fx%G%iscB,fx%G%jsc,:) * fx%US%L_T_to_m_s, &
                        CS%Us_x(fx%G%iscB,fx%G%jsc,:) * fx%US%L_T_to_m_s, &
                            more="the previous profile is the current one", &
                        thr=1.0e-30)
  ! Doubling the surface Stokes drift doubles the profile, so the tendency is the previous profile over dt
  CS%STKx0(:,:,:) = 2.0 * CS%STKx0(:,:,:) ; CS%STKy0(:,:,:) = 2.0 * CS%STKy0(:,:,:)
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, dt, .true.)
  do k=1,nz
    call check_real(error, CS%ddt_Us_x(fx%G%iscB,fx%G%jsc,k) * fx%US%L_T2_to_m_s2, &
                    us1(fx%G%iscB,fx%G%jsc,k) * fx%US%L_T_to_m_s / 100.0, &
                        more="the second tendency is the change over dt", &
                    thr=1.0e-12, rel=.true.)
  enddo
  call restart_end(rcs)
  call Waves_end(CS)
  call test_fixture_end(fx)
end subroutine test_ddt

!> The wave properties are queried by band, and Waves_end frees the control structure
subroutine test_query_end(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  integer :: nb
  real :: kw(4)

  call setup_bands(fx, "waves_query", CS)
  call query_wave_properties(CS)
  call query_wave_properties(CS, NumBands=nb)
  call check(error, nb, 2, more="number of bands")
  kw(:) = -1.0
  call query_wave_properties(CS, Wavenumbers=kw)
  call check_rel(error, kw(1) * fx%US%m_to_Z, 0.05, "first wavenumber")
  call check_real(error, kw(3), -1.0, more="only the bands are filled", thr=1.0e-30)
  allocate(CS%Freq_Cen(2)) ; allocate(CS%KvS(1,1,1))
  call Waves_end(CS)
  call check(error, associated(CS), .false., more="Waves_end frees the control structure")
  call test_fixture_end(fx)
end subroutine test_query_end

!> With the diagnostics requested, they are registered, posted by the Stokes drift update and the pressure force,
!! and written with the expected values, and the results do not change if the diagnostics are off.  The surface
!! bands, the thicknesses and the flow vary in every direction.  The files are read back after the diagnostics end,
!! with the averaging interval ending after one day, so that the single file of the diag_table is written.  The
!! fields at the velocity points are compared with the arrays of the control structure and the arrays that
!! Stokes_PGF returns, which other tests check, as the diagnostics are written in single precision.  The pressure
!! anomaly at the interfaces is compared with the integral of u_L . du_S/dz, and the layer pressure with the
!! zonal force, whatever its sign.  La_turbulent is not requested, as it is registered on the data domain but
!! posted from an array on the compute domain (#37).
subroutine test_diagnostics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  type(MOM_restart_CS), pointer :: rcs => NULL() ! The restart control structure
  real, allocatable :: dz(:,:,:) ! Thicknesses [Z ~> m]
  real, allocatable :: ustar(:,:) ! The friction velocity [Z T-1 ~> m s-1]
  real, allocatable :: u(:,:,:), v(:,:,:) ! The Lagrangian velocities [L T-1 ~> m s-1]
  real, allocatable :: pfu(:,:,:), pfv(:,:,:) ! The Stokes pressure gradient forces [L T-2 ~> m s-2]
  real, allocatable :: prev_x(:,:,:), prev_y(:,:,:) ! The Stokes drift of the previous step [L T-1 ~> m s-1]
  real, allocatable :: us_off(:,:,:), vs_off(:,:,:) ! The Stokes drift without the diagnostics [L T-1 ~> m s-1]
  real, allocatable :: pfu_off(:,:,:), pfv_off(:,:,:) ! The forces without the diagnostics [L T-2 ~> m s-2]
  real, allocatable :: la_off(:,:) ! The Langmuir number without the diagnostics [nondim]
  real, allocatable :: want(:,:,:) ! The expected values at the output points, in MKS units [various]
  real, allocatable :: vals(:)    ! The values in the file, in MKS units [various]
  real :: p_int(nz+1), p_lay(nz) ! The pressure anomaly at interfaces and of layers [m2 s-2]
  real :: dt_s     ! The time step [s]
  real :: lhs, rhs ! The zonal force times the spacing and the difference of layer pressures [m2 s-2]
  real :: s_sum    ! The sum of the products of these [m4 s-4]
  real :: dmax, scale ! The largest difference and the largest magnitude of these [m2 s-2]
  integer :: ids(12) ! The diagnostic ids
  integer :: i, j, k, I0, J0, is, ie, js, je, Isq, Ieq, Jsq, Jeq, ncid, n, ni, nj, pass

  call test_fixture_init(fx, "waves_diags", [ character(len=80) :: 'USE_WAVES = True', 'STOKES_DDT = True', &
      'STOKES_PGF = True', 'WAVE_METHOD = "SURFACE_BANDS"', 'SURFBAND_SOURCE = "INPUT"', 'SURFBAND_NB = 2', &
      'SURFBAND_WAVENUMBERS = 0.05, 0.3' ])
  call restart_init(fx%PF, rcs)
  call waves_register_restarts(CS, fx%G%HI, fx%GV, fx%US, fx%PF, rcs)
  call MOM_wave_interface_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, CS, fx%diag)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  Isq = fx%G%IscB ; Ieq = fx%G%IecB ; Jsq = fx%G%JscB ; Jeq = fx%G%JecB
  ids = [ CS%id_surfacestokes_x, CS%id_surfacestokes_y, CS%id_3dstokes_x, CS%id_3dstokes_y, &
          CS%id_ddt_3dstokes_x, CS%id_ddt_3dstokes_y, CS%id_3dstokes_x_from_ddt, CS%id_3dstokes_y_from_ddt, &
          CS%id_PFu_Stokes, CS%id_PFv_Stokes, CS%id_P_deltaStokes_L, CS%id_P_deltaStokes_i ]
  call check(error, count(ids > 0), 12, more="every requested diagnostic is registered")
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
  dt_s = 100.0
  allocate(prev_x, mold=CS%Us_x) ; allocate(prev_y, mold=CS%Us_y)
  do k=1,nz
    do j=fx%G%jsd,fx%G%jed ; do I0=fx%G%IsdB,fx%G%IedB
      prev_x(I0,j,k) = 0.01 * real(gi(fx%G,I0) + 2*gj(fx%G,j) + k) * fx%US%m_s_to_L_T
    enddo ; enddo
    do J0=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      prev_y(i,J0,k) = -0.01 * real(2*gi(fx%G,i) + gj(fx%G,J0) - k) * fx%US%m_s_to_L_T
    enddo ; enddo
  enddo

  do pass=1,2
    ! The first pass is without the diagnostics, the second with them.
    if (pass == 1) then
      CS%id_surfacestokes_x = -1 ; CS%id_surfacestokes_y = -1 ; CS%id_3dstokes_x = -1 ; CS%id_3dstokes_y = -1
      CS%id_ddt_3dstokes_x = -1 ; CS%id_ddt_3dstokes_y = -1 ; CS%id_3dstokes_x_from_ddt = -1
      CS%id_3dstokes_y_from_ddt = -1 ; CS%id_PFu_Stokes = -1 ; CS%id_PFv_Stokes = -1
      CS%id_P_deltaStokes_L = -1 ; CS%id_P_deltaStokes_i = -1
    else
      CS%id_surfacestokes_x = ids(1) ; CS%id_surfacestokes_y = ids(2) ; CS%id_3dstokes_x = ids(3)
      CS%id_3dstokes_y = ids(4) ; CS%id_ddt_3dstokes_x = ids(5) ; CS%id_ddt_3dstokes_y = ids(6)
      CS%id_3dstokes_x_from_ddt = ids(7) ; CS%id_3dstokes_y_from_ddt = ids(8) ; CS%id_PFu_Stokes = ids(9)
      CS%id_PFv_Stokes = ids(10) ; CS%id_P_deltaStokes_L = ids(11) ; CS%id_P_deltaStokes_i = ids(12)
      call enable_averaging(dt_s, set_time(172800), fx%diag)
    endif
    call pgf_state(fx, CS, dz, u, v, .false.)
    allocate(ustar(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      ustar(i,j) = col_ustar(gi(fx%G,i), gj(fx%G,j)) * (fx%US%m_to_Z * fx%US%T_to_s)
    enddo ; enddo
    CS%Us_x_prev(:,:,:) = prev_x(:,:,:) ; CS%Us_y_prev(:,:,:) = prev_y(:,:,:)
    CS%Us_x_from_ddt(:,:,:) = 0.5 * prev_x(:,:,:) ; CS%Us_y_from_ddt(:,:,:) = 0.5 * prev_y(:,:,:)
    call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, dt_s * fx%US%s_to_T, .true.)
    allocate(pfu, mold=u) ; allocate(pfv, mold=v)
    call Stokes_PGF(fx%G, fx%GV, fx%US, dz, u, v, pfu, pfv, CS)
    if (pass == 1) then
      allocate(us_off, source=CS%Us_x) ; allocate(vs_off, source=CS%Us_y) ; allocate(la_off, source=CS%La_turb)
      allocate(pfu_off, source=pfu) ; allocate(pfv_off, source=pfv)
      deallocate(pfu, pfv, ustar)
    endif
  enddo
  call disable_averaging(fx%diag)
  call check_real(error, maxval(abs(CS%Us_x - us_off)) + maxval(abs(CS%Us_y - vs_off)), 0.0, thr=0.0, &
                  more="the Stokes drift is unchanged by the diagnostics")
  call check_real(error, maxval(abs(CS%La_turb - la_off)), 0.0, thr=0.0, &
                  more="the Langmuir number is unchanged by the diagnostics")
  call check_real(error, maxval(abs(pfu - pfu_off)) + maxval(abs(pfv - pfv_off)), 0.0, thr=0.0, &
                  more="the Stokes forces are unchanged by the diagnostics")
  call check(error, maxval(abs(pfu)) > 0.0, more="the zonal force is not zero")
  call check(error, maxval(abs(CS%Us_y)) > 0.0, more="the meridional Stokes drift is not zero")

  call diag_mediator_end(set_time(172800), fx%diag, end_diag_manager=.true.)
  if (nf90_open("unit_test_diags.nc", NF90_NOWRITE, ncid) /= NF90_NOERR) then
    call check(error, .false., more="the diagnostic file unit_test_diags.nc is written")
  else
    ! The surface Stokes drift is the sum of the bands
    allocate(want(Isq:Ieq,js:je,1))
    do j=js,je ; do I0=Isq,Ieq ; want(I0,j,1) = sum(CS%STKx0(I0,j,:)) * fx%US%L_T_to_m_s ; enddo ; enddo
    call check_file("surface_stokes_x", want, fx%G%mask2dCu(Isq:Ieq,js:je))
    deallocate(want) ; allocate(want(is:ie,Jsq:Jeq,1))
    do J0=Jsq,Jeq ; do i=is,ie ; want(i,J0,1) = sum(CS%STKy0(i,J0,:)) * fx%US%L_T_to_m_s ; enddo ; enddo
    call check_file("surface_stokes_y", want, fx%G%mask2dCv(is:ie,Jsq:Jeq))
    ! The profiles, their tendencies from the previous step, and the profiles from the tendencies
    call check_file("3d_stokes_x", CS%Us_x(Isq:Ieq,js:je,:) * fx%US%L_T_to_m_s, fx%G%mask2dCu(Isq:Ieq,js:je))
    call check_file("3d_stokes_y", CS%Us_y(is:ie,Jsq:Jeq,:) * fx%US%L_T_to_m_s, fx%G%mask2dCv(is:ie,Jsq:Jeq))
    call check_file("dudt_Stokes", (CS%Us_x(Isq:Ieq,js:je,:) - prev_x(Isq:Ieq,js:je,:)) * &
                    (fx%US%L_T_to_m_s / dt_s), fx%G%mask2dCu(Isq:Ieq,js:je))
    call check_file("dvdt_Stokes", (CS%Us_y(is:ie,Jsq:Jeq,:) - prev_y(is:ie,Jsq:Jeq,:)) * &
                    (fx%US%L_T_to_m_s / dt_s), fx%G%mask2dCv(is:ie,Jsq:Jeq))
    call check_file("3d_stokes_x_from_ddt", 0.5 * prev_x(Isq:Ieq,js:je,:) * fx%US%L_T_to_m_s, &
                    fx%G%mask2dCu(Isq:Ieq,js:je))
    call check_file("3d_stokes_y_from_ddt", 0.5 * prev_y(is:ie,Jsq:Jeq,:) * fx%US%L_T_to_m_s, &
                    fx%G%mask2dCv(is:ie,Jsq:Jeq))
    call check_file("PFu_Stokes", pfu(Isq:Ieq,js:je,:) * fx%US%L_T2_to_m_s2, fx%G%mask2dCu(Isq:Ieq,js:je))
    call check_file("PFv_Stokes", pfv(is:ie,Jsq:Jeq,:) * fx%US%L_T2_to_m_s2, fx%G%mask2dCv(is:ie,Jsq:Jeq))
    ! The pressure anomaly at the interfaces is the integral of u_L . du_S/dz from the surface, which does not
    ! depend on how the layer pressures are found.  The two bands are orthogonal, so that the products of different
    ! bands, which the source leaves out (#419), are zero.
    deallocate(want) ; allocate(want(is:ie,js:je,nz+1))
    do j=js,je ; do i=is,ie
      call exact_pressure(fx, CS, dz, u, v, i, j, p_int, p_lay)
      want(i,j,:) = p_int(:)
    enddo ; enddo
    call check_file("P_deltaStokes_i", want, fx%G%mask2dT(is:ie,js:je))
    ! The layer pressures are those whose differences give the zonal force, with one sign or the other.
    call read_var(ncid, "P_deltaStokes_L", vals, n)
    ni = ie - is + 1 ; nj = je - js + 1
    call check(error, n, ni * nj * nz, more="the number of values of P_deltaStokes_L in the file")
    if (n == ni * nj * nz) then
      s_sum = 0.0 ; scale = 0.0 ; dmax = 0.0
      do pass=1,2 ; do k=1,nz ; do j=js,je ; do i=is,ie-1
        lhs = pfu(i,j,k) * fx%G%dxCu(i,j) * fx%US%L_T_to_m_s**2
        rhs = vals(i-is+2 + ni*(j-js) + ni*nj*(k-1)) - vals(i-is+1 + ni*(j-js) + ni*nj*(k-1))
        if (pass == 1) s_sum = s_sum + lhs * rhs
        if (pass == 1) scale = max(scale, abs(lhs))
        if (pass == 2) dmax = max(dmax, abs(lhs - sign(1.0, s_sum) * rhs))
      enddo ; enddo ; enddo ; enddo
      call check_real(error, dmax, 0.0, thr=1.0e-5 * scale, &
                      more="the differences of P_deltaStokes_L are the zonal force times the spacing, with one sign")
      call check(error, scale > 0.0, more="the zonal force is not zero")
    endif
    if (nf90_close(ncid) /= NF90_NOERR) call check(error, .false., more="the diagnostic file is closed")
  endif
  call restart_end(rcs)
  call Waves_end(CS)
  call test_fixture_end(fx)

contains

  !> Check that a diagnostic in the file has the expected values at the unmasked points, to the single precision
  !! of the file relative to the largest expected value, and the missing value at the masked points
  subroutine check_file(name, expected, mask)
    character(len=*), intent(in) :: name !< The name of the diagnostic
    real,             intent(in) :: expected(:,:,:) !< The expected values at the output points, in MKS units [a]
    real,             intent(in) :: mask(:,:) !< The mask of the output points [nondim]
    real, allocatable :: fvals(:) ! The values in the file [a]
    real :: fmax, err ! The largest expected magnitude and the largest difference [a]
    integer :: nv, n_bad, mi, mj, ii, jj, kk ! The number of values, of misplaced missing values, and indices

    call read_var(ncid, name, fvals, nv)
    mi = size(expected, 1) ; mj = size(expected, 2)
    call check(error, nv, size(expected), more="the number of values of "//name//" in the file")
    if (nv /= size(expected)) return
    fmax = 0.0 ; err = 0.0 ; n_bad = 0
    do kk=1,size(expected, 3) ; do jj=1,mj ; do ii=1,mi
      if (mask(ii,jj) > 0.0) then
        fmax = max(fmax, abs(expected(ii,jj,kk)))
        err = max(err, abs(fvals(ii + mi*(jj-1) + mi*mj*(kk-1)) - expected(ii,jj,kk)))
        if (fvals(ii + mi*(jj-1) + mi*mj*(kk-1)) > 0.5*missing) n_bad = n_bad + 1
      elseif (abs(fvals(ii + mi*(jj-1) + mi*mj*(kk-1)) - missing) > 1.0e-6*missing) then
        n_bad = n_bad + 1
      endif
    enddo ; enddo ; enddo
    call check(error, n_bad, 0, more="the masked points of "//name//", and only these, have the missing value")
    call check(error, fmax > 0.0, more="the diagnostic "//name//" is not zero")
    call check_real(error, err, 0.0, thr=1.0e-6 * fmax, more="the values of "//name//" in the file")
  end subroutine check_file
end subroutine test_diagnostics

!> Delete the files that write_stokes_files writes, which are in the working directory
subroutine remove_stokes_files()
  call remove_files([character(len=40) :: "stokes_bands.nc", "bands_wavenumber.nc", "bands_frequency.nc", &
                     "INPUT/grid_spec.nc", "data_table"])
end subroutine remove_stokes_files

!> The surface Stokes drift of band b in the data file, in the x or y direction, at the tracer point of global
!! indices i and j [m s-1].  The point (2,2) has a land value, which is larger than the largest speed.
real function stokes_data(b, dir, i, j)
  integer, intent(in) :: b   !< The band, 1 or 2
  integer, intent(in) :: dir !< The direction, 1 for x and 2 for y
  integer, intent(in) :: i   !< The zonal index of the tracer point, 1 to 4
  integer, intent(in) :: j   !< The meridional index of the tracer point, 1 to 3

  if ((b == 1) .and. (dir == 1)) then
    stokes_data = 0.05 + 0.01 * real(i) + 0.002 * real(j)
  elseif ((b == 1) .and. (dir == 2)) then
    stokes_data = 0.02 + 0.003 * real(i) - 0.001 * real(j)
  elseif (dir == 1) then
    stokes_data = 0.03 + 0.004 * real(i)
  else
    stokes_data = 0.01 + 0.002 * real(j)
  endif
  if ((i == 2) .and. (j == 2) .and. (b == 1) .and. (dir == 1)) stokes_data = 99.0
end function stokes_data

!> Write the files of the surface Stokes drift by band and the data table that points to them.  The file
!! of the Stokes drift has the four fields Usx1, Usy1, Usx2 and Usy2 on the model grid.  The band file
!! has the wavenumbers, or the frequencies [s-1] of two bands.
subroutine write_stokes_files(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  ! Local variables
  character(len=4), parameter :: name(4) = ["Usx1", "Usy1", "Usx2", "Usy2"] ! The names of the fields
  real :: a(4,3,1) ! The field to write [m s-1]
  integer :: ncid, dim_x, dim_y, dim_t, var_x, var_y, var_t, var_f(4) ! NetCDF identifiers
  integer :: dim_b, var_b ! NetCDF identifiers for the bands
  real :: ga(4,3), gb(4,3), va(5,4), vb(5,4) ! The longitude and latitude of the tracer points and vertices [degrees]
  integer :: dim_xc, dim_yc, var_xc, var_yc, var_g(4) ! NetCDF identifiers for the grid specification
  integer :: i, j, n, unit

  call nc_check(nf90_create("stokes_bands.nc", NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "lon", 4, dim_x)) ; call nc_check(nf90_def_dim(ncid, "lat", 3, dim_y))
  call nc_check(nf90_def_dim(ncid, "Time", NF90_UNLIMITED, dim_t))
  call nc_check(nf90_def_var(ncid, "lon", NF90_DOUBLE, [dim_x], var_x))
  call nc_check(nf90_put_att(ncid, var_x, "cartesian_axis", "X"))
  call nc_check(nf90_put_att(ncid, var_x, "units", "degrees_E"))
  call nc_check(nf90_def_var(ncid, "lat", NF90_DOUBLE, [dim_y], var_y))
  call nc_check(nf90_put_att(ncid, var_y, "cartesian_axis", "Y"))
  call nc_check(nf90_put_att(ncid, var_y, "units", "degrees_N"))
  call nc_check(nf90_def_var(ncid, "Time", NF90_DOUBLE, [dim_t], var_t))
  call nc_check(nf90_put_att(ncid, var_t, "cartesian_axis", "T"))
  call nc_check(nf90_put_att(ncid, var_t, "units", "days since 2001-01-01 00:00:00"))
  call nc_check(nf90_put_att(ncid, var_t, "calendar", "gregorian"))
  do n=1,4
    call nc_check(nf90_def_var(ncid, name(n), NF90_DOUBLE, [dim_x, dim_y, dim_t], var_f(n)))
    call nc_check(nf90_put_att(ncid, var_f(n), "units", "m s-1"))
  enddo
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_x, [1.0, 2.0, 3.0, 4.0]))
  call nc_check(nf90_put_var(ncid, var_y, [1.0, 2.0, 3.0]))
  call nc_check(nf90_put_var(ncid, var_t, [0.0]))
  do n=1,4
    do j=1,3 ; do i=1,4
      a(i,j,1) = stokes_data((n+1)/2, 2 - modulo(n,2), i, j)
    enddo ; enddo
    call nc_check(nf90_put_var(ncid, var_f(n), a))
  enddo
  call nc_check(nf90_close(ncid))

  ! The wavenumbers of the bands, in a variable with the name of its dimension
  call nc_check(nf90_create("bands_wavenumber.nc", NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "wavenumber", 2, dim_b))
  call nc_check(nf90_def_var(ncid, "wavenumber", NF90_DOUBLE, [dim_b], var_b))
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_b, [0.05, 0.4]))
  call nc_check(nf90_close(ncid))
  ! The frequencies of the bands, in the same way, so that the wavenumbers are omega**2 / g with omega = 2 pi f.
  call nc_check(nf90_create("bands_frequency.nc", NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "frequency", 2, dim_b))
  call nc_check(nf90_def_var(ncid, "frequency", NF90_DOUBLE, [dim_b], var_b))
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_b, [0.1, 0.3]))
  call nc_check(nf90_close(ncid))

  ! The grid specification that data override needs, in the old format, with vertices on a 100 km grid
  call execute_command_line("mkdir -p INPUT")
  call nc_check(nf90_create("INPUT/grid_spec.nc", NF90_CLOBBER, ncid))
  call nc_check(nf90_def_dim(ncid, "grid_x_T", 4, dim_x)) ; call nc_check(nf90_def_dim(ncid, "grid_y_T", 3, dim_y))
  call nc_check(nf90_def_dim(ncid, "grid_x_C", 5, dim_xc)) ; call nc_check(nf90_def_dim(ncid, "grid_y_C", 4, dim_yc))
  call nc_check(nf90_def_var(ncid, "grid_x_T", NF90_DOUBLE, [dim_x], var_x))
  call nc_check(nf90_put_att(ncid, var_x, "cartesian_axis", "X"))
  call nc_check(nf90_def_var(ncid, "grid_y_T", NF90_DOUBLE, [dim_y], var_y))
  call nc_check(nf90_put_att(ncid, var_y, "cartesian_axis", "Y"))
  call nc_check(nf90_def_var(ncid, "grid_x_C", NF90_DOUBLE, [dim_xc], var_xc))
  call nc_check(nf90_put_att(ncid, var_xc, "cartesian_axis", "X"))
  call nc_check(nf90_def_var(ncid, "grid_y_C", NF90_DOUBLE, [dim_yc], var_yc))
  call nc_check(nf90_put_att(ncid, var_yc, "cartesian_axis", "Y"))
  call nc_check(nf90_def_var(ncid, "geolon_t", NF90_DOUBLE, [dim_x, dim_y], var_g(1)))
  call nc_check(nf90_def_var(ncid, "geolat_t", NF90_DOUBLE, [dim_x, dim_y], var_g(2)))
  call nc_check(nf90_def_var(ncid, "geolon_vert_t", NF90_DOUBLE, [dim_xc, dim_yc], var_g(3)))
  call nc_check(nf90_def_var(ncid, "geolat_vert_t", NF90_DOUBLE, [dim_xc, dim_yc], var_g(4)))
  call nc_check(nf90_enddef(ncid))
  call nc_check(nf90_put_var(ncid, var_x, [1.0, 2.0, 3.0, 4.0]))
  call nc_check(nf90_put_var(ncid, var_y, [1.0, 2.0, 3.0]))
  call nc_check(nf90_put_var(ncid, var_xc, [0.5, 1.5, 2.5, 3.5, 4.5]))
  call nc_check(nf90_put_var(ncid, var_yc, [0.5, 1.5, 2.5, 3.5]))
  do j=1,3 ; do i=1,4 ; ga(i,j) = real(i) ; gb(i,j) = real(j) ; enddo ; enddo
  call nc_check(nf90_put_var(ncid, var_g(1), ga)) ; call nc_check(nf90_put_var(ncid, var_g(2), gb))
  do j=1,4 ; do i=1,5 ; va(i,j) = real(i) - 0.5 ; vb(i,j) = real(j) - 0.5 ; enddo ; enddo
  call nc_check(nf90_put_var(ncid, var_g(3), va)) ; call nc_check(nf90_put_var(ncid, var_g(4), vb))
  call nc_check(nf90_close(ncid))

  open(newunit=unit, file="data_table", status="replace", action="write")
  do n=1,4
    write(unit, '(a)') '"OCN", "'//name(n)//'", "'//name(n)//'", "stokes_bands.nc", .true., 1.0'
  enddo
  close(unit)
end subroutine write_stokes_files

!> The Stokes drift of the bands from a file is read with data override: land values that are larger than
!! SURFBAND_OVERRIDE_LAND_SPEED are zeroed, and the values at tracer points are averaged to the velocity points.
subroutine test_dataover_wavenumber(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real, allocatable :: dz(:,:,:), ustar(:,:) ! Thicknesses [Z ~> m] and friction velocity [Z T-1 ~> m s-1]
  real :: expect, tx(0:5,0:4), ty(0:5,0:4), zt, ex
  integer :: i, j, I0, b, k, iw, ig, jg

  call test_fixture_init(fx, "waves_dataover_wn", [ character(len=80) :: 'USE_WAVES = True', &
      'WAVE_METHOD = "SURFACE_BANDS"', 'SURFBAND_SOURCE = "DATAOVERRIDE"', &
      'SURFBAND_FILENAME = "bands_wavenumber.nc"', 'SURFBAND_OVERRIDE_LAND_SPEED = 10.0' ])
  call set_calendar_type(GREGORIAN)
  call remove_stokes_files()
  call write_stokes_files(fx)
  allocate(CS)
  call MOM_wave_interface_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, CS, fx%diag)
  call check(error, CS%DataSource, 1, more="data override source")
  call check(error, trim(CS%SurfBandFileName), "bands_wavenumber.nc", more="band file name")
  call check_rel(error, CS%land_speed * fx%US%L_T_to_m_s, 10.0, "land speed [m s-1]")
  call columns(fx, dz, ustar)
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
  call check(error, CS%NumBands, 2, more="the number of bands is that of the file")
  call check(error, CS%PartitionMode, 0, more="the file has wavenumbers")
  call check_rel(error, CS%WaveNum_Cen(1) * fx%US%m_to_Z, 0.05, "first wavenumber from the file [m-1]")
  call check_rel(error, CS%WaveNum_Cen(2) * fx%US%m_to_Z, 0.4, "second wavenumber from the file [m-1]")
  do b=1,2
    ! The data at tracer points, with the zonal periodicity in the halo and land values removed
    tx(:,:) = 0.0 ; ty(:,:) = 0.0
    do j=1,3 ; do i=0,5
      iw = modulo(i-1, 4) + 1
      tx(i,j) = stokes_data(b, 1, iw, j) ; ty(i,j) = stokes_data(b, 2, iw, j)
      if ((abs(tx(i,j)) > 10.0) .or. (abs(ty(i,j)) > 10.0)) then ; tx(i,j) = 0.0 ; ty(i,j) = 0.0 ; endif
    enddo ; enddo
    do j=fx%G%jsc,fx%G%jec ; do I0=fx%G%iscB,fx%G%iecB
      ig = I0 - fx%G%isc + 1 ; jg = j - fx%G%jsc + 1  ! The indices in the global domain, from 0 to 4 and 1 to 3
      expect = 0.5 * (tx(ig,jg) + tx(ig+1,jg))
      call check_real(error, CS%STKx0(I0,j,b) * fx%US%L_T_to_m_s, expect, &
          more="zonal Stokes drift of a band from the file", &
                      thr=1.0e-12)
    enddo ; enddo
    do j=fx%G%jsc,fx%G%jsc+1 ; do i=fx%G%isc,fx%G%iec
      ig = i - fx%G%isc + 1 ; jg = j - fx%G%jsc + 1
      expect = 0.5 * (ty(ig,jg) + ty(ig,jg+1))
      call check_real(error, CS%STKy0(i,j,b) * fx%US%L_T_to_m_s, expect, &
          more="meridional Stokes drift of a band from the file", &
                      thr=1.0e-12)
    enddo ; enddo
  enddo
  ! The profiles follow from the bands
  call Update_Stokes_Drift(fx%G, fx%GV, fx%US, CS, dz, ustar, 60.0 * fx%US%s_to_T, .false.)
  I0 = fx%G%isc + 2 ; j = fx%G%jsc
  zt = 0.0
  do k=1,nz
    ex = 0.0
    do b=1,2
      ex = ex + band_avg(0.5 * (stokes_data(b,1,3,1) + stokes_data(b,1,4,1)), kw_file(b), zt, dz_m(k))
    enddo
    call check_rel(error, CS%Us_x(I0,j,k) * fx%US%L_T_to_m_s, ex, "layer averaged Stokes drift from the file")
    zt = zt + dz_m(k)
  enddo
  call finish(fx, CS)
  call remove_stokes_files()
end subroutine test_dataover_wavenumber

!> Bands given by frequency in the file have the wavenumbers (2 pi f)**2 / g, and with HOMOGENIZE_SURFBANDS the
!! Stokes drift of each band is the area mean of the file's values at every tracer point.
subroutine test_dataover_freq(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(wave_parameters_CS), pointer :: CS => NULL() ! The wave control structure
  real :: avgx, avgy, kb
  integer :: i, j, I0, b, n

  call test_fixture_init(fx, "waves_dataover_freq", [ character(len=80) :: 'USE_WAVES = True', &
      'WAVE_METHOD = "SURFACE_BANDS"', 'SURFBAND_SOURCE = "DATAOVERRIDE"', &
      'SURFBAND_FILENAME = "bands_frequency.nc"', 'HOMOGENIZE_SURFBANDS = True' ])
  call set_calendar_type(GREGORIAN)
  call remove_stokes_files()
  call write_stokes_files(fx)
  allocate(CS)
  call MOM_wave_interface_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, CS, fx%diag)
  call check(error, CS%Homogenize_Surfbands, more="homogenization")
  call Update_Surface_Waves(fx%G, fx%GV, fx%US, fx%Time, set_time(60), CS)
  call check(error, CS%PartitionMode, 1, more="the file has frequencies")
  call check(error, CS%NumBands, 2, more="the number of bands is that of the file")
  do b=1,2
    kb = (2.0 * pi * fr_file(b))**2 / g_mks
    call check_rel(error, CS%WaveNum_Cen(b) * fx%US%m_to_Z, kb, "wavenumber of a band of the file [m-1]")
    call check_rel(error, CS%Freq_Cen(b) / fx%US%T_to_s, 2.0 * pi * fr_file(b), "frequency of a band [s-1]")
  enddo
  do b=1,2
    avgx = 0.0 ; avgy = 0.0 ; n = 0
    do j=1,3 ; do i=1,4
      if (.not.((abs(stokes_data(b,1,i,j)) > 10.0) .or. (abs(stokes_data(b,2,i,j)) > 10.0))) then
        avgx = avgx + stokes_data(b,1,i,j) ; avgy = avgy + stokes_data(b,2,i,j)
      endif
      n = n + 1
    enddo ; enddo
    avgx = avgx / real(n) ; avgy = avgy / real(n)
    do j=fx%G%jsc,fx%G%jec ; do I0=fx%G%iscB,fx%G%iecB
      call check_real(error, CS%STKx0(I0,j,b) * fx%US%L_T_to_m_s, avgx, more="homogenized zonal Stokes drift", &
                      thr=1.0e-12)
    enddo ; enddo
    do j=fx%G%jsc,fx%G%jsc+1 ; do i=fx%G%isc,fx%G%iec
      call check_real(error, CS%STKy0(i,j,b) * fx%US%L_T_to_m_s, avgy, more="homogenized meridional Stokes drift", &
                      thr=1.0e-12)
    enddo ; enddo
  enddo
  call finish(fx, CS)
  call remove_stokes_files()
end subroutine test_dataover_freq

end module MOM_wave_interface_tests
