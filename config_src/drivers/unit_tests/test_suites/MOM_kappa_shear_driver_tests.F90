! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the initialization and the horizontal drivers of the Jackson, Hallberg and Legg (2008)
!! shear-driven mixing parameterization, which call the single-column kernels that are tested in
!! MOM_kappa_shear_tests on every column of the model grid.
!!
!! The tests use the shared grid of the test fixture (a flat 4 x 3 x 5 Cartesian grid, reentrant in x, with
!! ROTATION = "beta" but F_0 = BETA = 0 by default, so that the Coriolis parameter is 0 except in the driver
!! test_MOM_kappa_shear_driver_beta, which sets F_0 = 1e-4 s-1 and BETA = 2e-11 m-1 s-1), a linear equation of
!! state, rho = 1000 - 0.2 T + 0.8 S (or WRIGHT_FULL for the tests of the surface pressure), and mostly
!! horizontally uniform profiles with a uniform shear and stratification, so that the Richardson number of the
!! profile is set directly.  The expected diffusivities are found by calling the column kernel on the same
!! columns (or on the vertex columns that are averaged independently from horizontally varying fields), or are
!! limiting cases (no shear, high Richardson number) that need no reference value.  Inputs are set in MKS
!! units and converted with the unit scaling and the vertical grid of the fixture, and results are compared
!! in MKS units, so that running the suite with dimensional rescaling tests dimensional consistency.
module MOM_kappa_shear_driver_tests

use MOM_EOS, only : EOS_type, EOS_init
use MOM_grid, only : ocean_grid_type
use MOM_kappa_shear, only : Kappa_shear_CS, kappa_shear_init, kappa_shear_is_used, kappa_shear_at_vertex
use MOM_kappa_shear, only : Calculate_kappa_shear, Calc_kappa_shear_vertex, kappa_shear_column
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, to_string, unittest_type

implicit none ; private

public :: collect_tests, collect_tests_nonbous, collect_tests_beta, collect_thickness_mean_tests
! These are shared with the tests of the diagnostics in MOM_kappa_shear_diags_tests.
public :: set_up_state, set_profile, run_tracer_driver, run_vertex_driver, kernel_column, kernel_mapped
public :: f2_tracer, dt_s, eos_lines

real, parameter :: dt_s = 900.0 !< The time step used for the tests [s]
character(len=60), parameter :: eos_lines(1) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"' ] !< The
                       !! parameters of the equation of state for tests that use it

contains

!> Collect the tests of the kappa-shear initialization and drivers
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("init with default parameters", test_init_defaults), &
    new_unittest("init with USE_JACKSON_PARAM false", test_init_unused), &
    new_unittest("init reads and rescales every parameter", test_init_overrides), &
    new_unittest("init default of the background diffusivity follows KD", test_init_kd_defaults), &
    new_unittest("kappa_shear_is_used and kappa_shear_at_vertex", test_is_used), &
    new_unittest("tracer-point driver agrees with the column kernel", test_driver_vs_kernel), &
    new_unittest("tracer-point driver with a surface pressure", test_driver_psurf), &
    new_unittest("tracer-point driver Richardson number regimes", test_driver_regimes), &
    new_unittest("tracer-point driver reference diffusivities in MKS units", test_driver_reference), &
    new_unittest("tracer-point driver is unchanged by swapping u and v", test_driver_swap_uv), &
    new_unittest("tracer-point driver parameter options match the kernel", test_driver_options), &
    new_unittest("tracer-point driver merges massless layers", test_driver_massless), &
    new_unittest("tracer-point driver leaves land points at zero", test_driver_land), &
    new_unittest("tracer-point driver debugging output does not change results", test_driver_debug), &
    new_unittest("vertex driver agrees with the column kernel", test_vertex_vs_kernel), &
    new_unittest("vertex driver averaging options", test_vertex_averaging), &
    new_unittest("vertex driver agrees with the tracer-point driver", test_vertex_vs_tracer), &
    new_unittest("vertex driver at coastlines and land", test_vertex_coast), &
    new_unittest("vertex driver options that do not change uniform answers", test_vertex_options), &
    new_unittest("vertex driver merges massless layers", test_vertex_massless), &
    new_unittest("drivers without temperature use the layer densities", test_no_temperature), &
    new_unittest("tracer-point driver merges thin, massless and mixed layers", test_driver_merging), &
    new_unittest("tracer-point driver surface pressure with WRIGHT_FULL", test_driver_psurf_eos), &
    new_unittest("vertex driver surface pressure at a coast with WRIGHT_FULL", test_vertex_psurf_coast), &
    new_unittest("vertex driver with a Prandtl number of 2.5", test_vertex_prandtl), &
    new_unittest("vertex driver averages horizontally varying fields", test_vertex_horizontal_variation), &
    new_unittest("vertex driver arithmetic and geometric means at a coast", test_vertex_coast_means) ]
end subroutine collect_tests

!> Collect the tests for the non-Boussinesq mode, which are all of them except the one with reference values in MKS
!! units that were derived for the Boussinesq layer thicknesses
subroutine collect_tests_nonbous(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests
  type(unittest_type), allocatable :: all_tests(:) ! All of the tests

  call collect_tests(all_tests)
  tests = [ all_tests(1:8), all_tests(10:) ]
end subroutine collect_tests_nonbous

!> Collect the tests for a grid with a nonzero Coriolis parameter, which are all of them except the one with
!! reference values that were derived for f = 0
subroutine collect_tests_beta(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  call collect_tests_nonbous(tests)
end subroutine collect_tests_beta

!> Collect the tests that use VERTEX_SHEAR_THICKNESS_MEAN.  With that option Calc_kappa_shear_vertex writes
!! h_vert and reads h_2d at k = nz+1, beyond the bounds of these arrays (#139), which is harmless in an
!! optimized build but stops a build with bounds checking, so these tests are kept in their own drivers so that
!! the other tests of the drivers can run with bounds checking.
subroutine collect_thickness_mean_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("vertex driver thickness-weighted averaging options", test_vertex_thickness_averaging), &
    new_unittest("vertex driver geometric mean over a massless interface", test_vertex_geomean_massless), &
    new_unittest("vertex driver thickness-weighted means at a coast", test_vertex_coast_thickness_means) ]
end subroutine collect_thickness_mean_tests

!> Set the control structure, the equation of state and the thermodynamic state for a test.
subroutine set_up_state(fx, CS, EOS, tv, T3, S3)
  type(test_fixture_type),       intent(inout) :: fx !< The model setup, with the parameters of the test
  type(Kappa_shear_CS), pointer                :: CS !< The kappa shear control structure
  type(EOS_type),         target, intent(out)  :: EOS !< The equation of state
  type(thermo_var_ptrs),  intent(out)          :: tv !< The thermodynamic state
  real, allocatable, target,    intent(out)    :: T3(:,:,:) !< Temperature, which tv points to [C ~> degC]
  real, allocatable, target,    intent(out)    :: S3(:,:,:) !< Salinity, which tv points to [S ~> ppt]
  logical :: used ! True if the module is used

  nullify(CS)
  used = kappa_shear_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call EOS_init(fx%PF, EOS, fx%US)
  allocate(T3(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  allocate(S3(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
  tv%eqn_of_state => EOS
  tv%T => T3 ; tv%S => S3
end subroutine set_up_state

!> Set up the profiles of a column of uniform layers with a uniform shear in the zonal velocity,
!! du/dz = shear with u = 0 at the surface, and a uniform stratification with squared buoyancy
!! frequency N2, in the internal units of the model.  Only temperature varies in the vertical.
subroutine set_profile(fx, dz, shear, N2, hk, uk, vk, Tk, Sk)
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  real,                    intent(in)  :: dz    !< The thickness of each layer [m]
  real,                    intent(in)  :: shear !< The vertical shear of the zonal velocity [s-1]
  real,                    intent(in)  :: N2    !< The squared buoyancy frequency [s-2]
  real,                    intent(out) :: hk(:) !< The layer thicknesses [H ~> m or kg m-2]
  real,                    intent(out) :: uk(:) !< The zonal velocity [L T-1 ~> m s-1]
  real,                    intent(out) :: vk(:) !< The meridional velocity [L T-1 ~> m s-1]
  real,                    intent(out) :: Tk(:) !< The temperature [C ~> degC]
  real,                    intent(out) :: Sk(:) !< The salinity [S ~> ppt]
  real :: g, rho0   ! The gravitational acceleration [m s-2] and Boussinesq reference density [kg m-3]
  real :: dbuoy_dT  ! The change in buoyancy with temperature, 0.2 g / rho0 [m s-2 degC-1]
  real :: zc        ! The depth of the center of a layer [m]
  integer :: k

  g = fx%GV%g_Earth_Z_T2 * (fx%US%Z_to_m * fx%US%s_to_T**2)
  rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  dbuoy_dT = 0.2 * g / rho0
  do k=1,fx%GV%ke
    zc = (real(k) - 0.5) * dz
    hk(k) = dz * fx%GV%m_to_H
    uk(k) = (shear * zc) * fx%US%m_s_to_L_T
    vk(k) = 0.0
    Tk(k) = (20.0 - (N2 / dbuoy_dT) * zc) * fx%US%degC_to_C
    Sk(k) = 35.0 * fx%US%ppt_to_S
  enddo
end subroutine set_profile

!> Fill a 3-d array on tracer points with a profile that is uniform in the horizontal.
subroutine spread_profile(fx, profile, field)
  type(test_fixture_type), intent(in)  :: fx         !< The model setup
  real,                    intent(in)  :: profile(:) !< The vertical profile [A]
  real, allocatable,       intent(out) :: field(:,:,:) !< The field on tracer points [A]
  integer :: k

  allocate(field(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, size(profile)))
  do k=1,size(profile) ; field(:,:,k) = profile(k) ; enddo
end subroutine spread_profile

!> The squared Coriolis parameter that Calculate_kappa_shear uses for the column at a tracer point
real function f2_tracer(G, i, j)
  type(test_fixture_type), intent(in) :: G !< The model setup
  integer,                 intent(in) :: i !< The i-index of the tracer point
  integer,                 intent(in) :: j !< The j-index of the tracer point

  f2_tracer = 0.25 * ((G%G%Coriolis2Bu(i,j) + G%G%Coriolis2Bu(i-1,j-1)) + &
                      (G%G%Coriolis2Bu(i,j-1) + G%G%Coriolis2Bu(i-1,j)))
end function f2_tracer

!> Call the column kernel for a column of nz layers with no merged layers, in the way that the drivers do.
subroutine kernel_column(fx, CS, tv, hk, uk, vk, Tk, Sk, f2, pres, dt, kappa_avg, tke_avg, tke, &
                         N2_init, S2_init, N2_mean, S2_mean)
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  type(Kappa_shear_CS),    pointer     :: CS    !< The kappa shear control structure
  type(thermo_var_ptrs),   intent(in)  :: tv    !< The thermodynamic state
  real,                    intent(in)  :: hk(:) !< The layer thicknesses [H ~> m or kg m-2]
  real,                    intent(in)  :: uk(:) !< The zonal velocity [L T-1 ~> m s-1]
  real,                    intent(in)  :: vk(:) !< The meridional velocity [L T-1 ~> m s-1]
  real,                    intent(in)  :: Tk(:) !< The temperature [C ~> degC]
  real,                    intent(in)  :: Sk(:) !< The salinity [S ~> ppt]
  real,                    intent(in)  :: f2    !< The squared Coriolis parameter [T-2 ~> s-2]
  real,                    intent(in)  :: pres  !< The surface pressure [R L2 T-2 ~> Pa]
  real,                    intent(in)  :: dt    !< The time step [T ~> s]
  real,                    intent(out) :: kappa_avg(:) !< The time-averaged diffusivity [H Z T-1 ~> m2 s-1]
  real,                    intent(out) :: tke_avg(:) !< The time-averaged TKE [Z2 T-2 ~> m2 s-2]
  real,                    intent(out) :: tke(:) !< The latest estimate of TKE [Z2 T-2 ~> m2 s-2]
  real,          optional, intent(out) :: N2_init(:) !< The initial squared buoyancy frequency [T-2 ~> s-2]
  real,          optional, intent(out) :: S2_init(:) !< The initial squared shear [T-2 ~> s-2]
  real,          optional, intent(out) :: N2_mean(:) !< The time-averaged squared buoyancy frequency [T-2 ~> s-2]
  real,          optional, intent(out) :: S2_mean(:) !< The time-averaged squared shear [T-2 ~> s-2]
  real :: kappa(size(hk)+1), dz(size(hk)) ! The first guess at diffusivity [H Z T-1 ~> m2 s-1], and dz [Z ~> m]
  real, dimension(size(hk)+1) :: N2_i, S2_i, N2_m, S2_m ! The squared buoyancy frequency and shear [T-2 ~> s-2]

  kappa(:) = CS%kappa_seed
  dz(:) = hk(:) * fx%GV%H_to_Z
  call kappa_shear_column(kappa, tke, dt, size(hk), f2, pres, hk, dz, uk*hk, vk*hk, Tk*hk, Sk*hk, kappa_avg, &
                          tke_avg, N2_i, S2_i, N2_m, S2_m, tv, CS, fx%GV, fx%US)
  if (present(N2_init)) N2_init(:) = N2_i(:)
  if (present(S2_init)) S2_init(:) = S2_i(:)
  if (present(N2_mean)) N2_mean(:) = N2_m(:)
  if (present(S2_mean)) S2_mean(:) = S2_m(:)
end subroutine kernel_column

!> Run Calculate_kappa_shear on horizontally uniform columns and return the interior diffusivity, TKE and
!! viscosity in MKS units.
subroutine run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv, psurf)
  type(test_fixture_type), intent(in)    :: fx    !< The model setup
  type(Kappa_shear_CS),    pointer       :: CS    !< The kappa shear control structure
  type(thermo_var_ptrs),   intent(in)    :: tv    !< The thermodynamic state
  real,                    intent(in)    :: hk(:) !< The layer thicknesses [H ~> m or kg m-2]
  real,                    intent(in)    :: uk(:) !< The zonal velocity [L T-1 ~> m s-1]
  real,                    intent(in)    :: vk(:) !< The meridional velocity [L T-1 ~> m s-1]
  real,                    intent(in)    :: Tk(:) !< The temperature [C ~> degC]
  real,                    intent(in)    :: Sk(:) !< The salinity [S ~> ppt]
  real, allocatable,       intent(out)   :: kappa(:,:,:) !< The diffusivity [m2 s-1]
  real, allocatable,       intent(out)   :: tke(:,:,:)   !< The turbulent kinetic energy [m2 s-2]
  real, allocatable,       intent(out)   :: kv(:,:,:)    !< The viscosity [m2 s-1]
  real, optional,          intent(in)    :: psurf !< A uniform surface pressure [R L2 T-2 ~> Pa]
  ! Local variables
  real, allocatable :: u3(:,:,:), v3(:,:,:), h3(:,:,:) ! The 3-d state [various]
  real, allocatable :: kap(:,:,:), tk3(:,:,:), kvi(:,:,:) ! Internal-unit results [various]
  real, pointer :: ps(:,:) ! The surface pressure [R L2 T-2 ~> Pa], or null
  integer :: k, nz

  nz = fx%GV%ke
  call spread_profile(fx, hk, h3) ; call spread_profile(fx, uk, u3) ; call spread_profile(fx, vk, v3)

  allocate(kap(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz+1), source=0.0)
  allocate(tk3(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz+1), source=0.0)
  allocate(kvi(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz+1), source=0.0)
  nullify(ps)
  if (present(psurf)) then
    allocate(ps(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed)) ; ps(:,:) = psurf
  endif
  if (associated(tv%T)) then
    do k=1,nz ; tv%T(:,:,k) = Tk(k) ; tv%S(:,:,k) = Sk(k) ; enddo
  endif
  call Calculate_kappa_shear(u3, v3, h3, tv, ps, kap, tk3, kvi, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, CS)
  allocate(kappa, mold=kap) ; allocate(tke, mold=tk3) ; allocate(kv, mold=kvi) ! These keep the bounds of the grid.
  kappa(:,:,:) = kap(:,:,:) * fx%GV%HZ_T_to_m2_s
  tke(:,:,:) = tk3(:,:,:) * (fx%US%Z_to_m**2 * fx%US%s_to_T**2)
  kv(:,:,:) = kvi(:,:,:) * fx%GV%HZ_T_to_m2_s
  if (associated(ps)) deallocate(ps)
end subroutine run_tracer_driver

!> Check the default values of the parameters, in MKS units, and that the module reports that it is used.
subroutine test_init_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  logical :: used ! True if the module is used

  call test_fixture_init(fx, "ks_init_defaults", [character(len=60) :: 'USE_JACKSON_PARAM = True'])
  nullify(CS)
  used = kappa_shear_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call check(error, used, .true., more="USE_JACKSON_PARAM = True is used")
  call check(error, associated(CS), .true., more="the control structure is allocated")
  call check_real(error, CS%RiNo_crit, 0.25, more="default RINO_CRIT")
  call check_real(error, CS%Shearmix_rate, 0.089, more="default SHEARMIX_RATE")
  call check_real(error, CS%FRi_curvature, -0.97, more="default FRI_CURVATURE")
  call check_real(error, CS%C_N, 0.24, more="default TKE_N_DECAY_CONST")
  call check_real(error, CS%C_S, 0.14, more="default TKE_SHEAR_DECAY_CONST")
  call check_real(error, CS%lambda, 0.82, more="default KAPPA_BUOY_SCALE_COEF")
  call check_real(error, CS%lambda2_N_S, 0.0, more="default KAPPA_N_OVER_S_SCALE_COEF2")
  call check_real(error, CS%lz_rescale, 1.0, more="default LZ_RESCALE")
  call check_real(error, CS%kappa_tol_err, 0.1, more="default KAPPA_SHEAR_TOL_ERR")
  call check_real(error, CS%Prandtl_turb, 1.0, more="default PRANDTL_TURB")
  call check_real(error, CS%kappa_src_max_chg, 10.0, more="default KAPPA_SHEAR_MAX_KAP_SRC_CHG")
  call check_real(error, CS%TKE_bg, 0.0, more="default TKE_BACKGROUND")
  call check_real(error, CS%vel_underflow, 0.0, more="default VEL_UNDERFLOW")
  call check(error, CS%max_RiNo_it, 50, more="default MAX_RINO_IT")
  call check(error, CS%max_KS_it, 13, more="default MAX_KAPPA_SHEAR_IT")
  ! The background diffusivity is the greater of KD (0 here) and 1e-7 m2 s-1, the seed is 1 m2 s-1, and the
  ! truncation value is 1% of the background.
  call check_real(error, CS%kappa_0 * fx%GV%HZ_T_to_m2_s, 1.0e-7, more="default KD_KAPPA_SHEAR_0 [m2 s-1]", &
                  thr=1.0e-15)
  call check_real(error, CS%kappa_seed * fx%GV%HZ_T_to_m2_s, 1.0, more="default KD_SEED_KAPPA_SHEAR [m2 s-1]", &
                  thr=1.0e-12)
  call check_real(error, CS%kappa_trunc * fx%GV%HZ_T_to_m2_s, 1.0e-9, more="default KD_TRUNC_KAPPA_SHEAR [m2 s-1]", &
                  thr=1.0e-17)
  call check(error, CS%nkml, 1, more="mixed layer is not merged when the grid has no mixed layers")
  call check(error, CS%eliminate_massless, .true., more="default KAPPA_SHEAR_ELIM_MASSLESS")
  call check(error, CS%KS_at_vertex, .false., more="default VERTEX_SHEAR")
  call check(error, CS%VS_ThicknessMean, .false., more="default VERTEX_SHEAR_THICKNESS_MEAN")
  call check(error, CS%VS_GeometricMean, .false., more="default VERTEX_SHEAR_GEOMETRIC_MEAN")
  call check(error, CS%dKdQ_iteration_bug, .false., more="default KAPPA_SHEAR_ITER_BUG")
  call check(error, CS%all_layer_TKE_bug, .false., more="default KAPPA_SHEAR_ALL_LAYER_TKE_BUG")
  call check(error, CS%restrictive_tolerance_check, .false., more="default USE_RESTRICTIVE_TOLERANCE_CHECK")
  call check(error, CS%debug, .false., more="default DEBUG")
  call check(error, associated(CS%diag), .true., more="the diagnostic handle is stored")
  deallocate(CS)
  call test_fixture_end(fx)
end subroutine test_init_defaults

!> Without USE_JACKSON_PARAM the init function returns false, after reading the parameters but without
!! registering diagnostics.
subroutine test_init_unused(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  logical :: used ! True if the module is used

  call test_fixture_init(fx, "ks_init_unused", [character(len=60) :: 'USE_JACKSON_PARAM = False', &
                                                'RINO_CRIT = 0.3'])
  nullify(CS)
  used = kappa_shear_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call check(error, used, .false., more="USE_JACKSON_PARAM = False is not used")
  call check(error, associated(CS), .true., more="the control structure is allocated even if unused")
  call check_real(error, CS%RiNo_crit, 0.3, more="parameters are still read when unused")
  call check(error, associated(CS%diag), .false., more="the diagnostic handle is not stored when unused")
  call check(error, CS%id_Kd_shear <= 0, .true., more="no diagnostics are registered when unused")
  deallocate(CS)
  call test_fixture_end(fx)
end subroutine test_init_unused

!> Every parameter that is set in the parameter file is read, with the scaling of its units.
subroutine test_init_overrides(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  logical :: used ! True if the module is used

  call test_fixture_init(fx, "ks_init_overrides", [character(len=60) :: &
      'USE_JACKSON_PARAM = True', 'VERTEX_SHEAR = True', 'VERTEX_SHEAR_VISCOSITY_BUG = True', &
      'VERTEX_SHEAR_OBC_BUG = False', 'VERTEX_SHEAR_GEOMETRIC_MEAN = True', &
      'VERTEX_SHEAR_THICKNESS_MEAN = True', 'VERTEX_SHEAR_GEOMETRIC_MEAN_KDMIN = 2.0e-6', &
      'RINO_CRIT = 0.35', 'SHEARMIX_RATE = 0.085', 'MAX_RINO_IT = 20', 'KD_KAPPA_SHEAR_0 = 3.0e-7', &
      'KD_SEED_KAPPA_SHEAR = 0.5', 'KD_TRUNC_KAPPA_SHEAR = 2.0e-9', 'FRI_CURVATURE = -0.9', &
      'TKE_N_DECAY_CONST = 0.26', 'TKE_SHEAR_DECAY_CONST = 0.13', 'KAPPA_BUOY_SCALE_COEF = 0.85', &
      'KAPPA_N_OVER_S_SCALE_COEF2 = 0.5', 'LZ_RESCALE = 0.7', 'KAPPA_SHEAR_TOL_ERR = 0.01', &
      'TKE_BACKGROUND = 1.0e-9', 'KAPPA_SHEAR_ELIM_MASSLESS = False', 'MAX_KAPPA_SHEAR_IT = 7', &
      'PRANDTL_TURB = 2.5', 'VEL_UNDERFLOW = 1.0e-20', 'KAPPA_SHEAR_MAX_KAP_SRC_CHG = 5.0', &
      'DEBUG_KAPPA_SHEAR = True', 'KAPPA_SHEAR_VERTEX_PSURF_BUG = True', 'KAPPA_SHEAR_ITER_BUG = True', &
      'KAPPA_SHEAR_ALL_LAYER_TKE_BUG = True', 'USE_RESTRICTIVE_TOLERANCE_CHECK = True'])
  nullify(CS)
  used = kappa_shear_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call check(error, used, .true., more="the module is used")
  call check(error, CS%KS_at_vertex, .true., more="VERTEX_SHEAR")
  call check(error, CS%VS_viscosity_bug, .true., more="VERTEX_SHEAR_VISCOSITY_BUG")
  call check(error, CS%vertex_shear_OBC_bug, .false., more="VERTEX_SHEAR_OBC_BUG")
  call check(error, CS%VS_GeometricMean, .true., more="VERTEX_SHEAR_GEOMETRIC_MEAN")
  call check(error, CS%VS_ThicknessMean, .true., more="VERTEX_SHEAR_THICKNESS_MEAN")
  call check_real(error, CS%VS_GeoMean_Kdmin * fx%GV%HZ_T_to_m2_s, 2.0e-6, more="KDMIN [m2 s-1]", thr=1.0e-15)
  call check_real(error, CS%RiNo_crit, 0.35, more="RINO_CRIT")
  call check_real(error, CS%Shearmix_rate, 0.085, more="SHEARMIX_RATE")
  call check(error, CS%max_RiNo_it, 20, more="MAX_RINO_IT")
  call check_real(error, CS%kappa_0 * fx%GV%HZ_T_to_m2_s, 3.0e-7, more="KD_KAPPA_SHEAR_0 [m2 s-1]", thr=1.0e-15)
  call check_real(error, CS%kappa_seed * fx%GV%HZ_T_to_m2_s, 0.5, more="KD_SEED_KAPPA_SHEAR [m2 s-1]", thr=1.0e-12)
  call check_real(error, CS%kappa_trunc * fx%GV%HZ_T_to_m2_s, 2.0e-9, more="KD_TRUNC_KAPPA_SHEAR [m2 s-1]", &
                  thr=1.0e-17)
  call check_real(error, CS%FRi_curvature, -0.9, more="FRI_CURVATURE")
  call check_real(error, CS%C_N, 0.26, more="TKE_N_DECAY_CONST")
  call check_real(error, CS%C_S, 0.13, more="TKE_SHEAR_DECAY_CONST")
  call check_real(error, CS%lambda, 0.85, more="KAPPA_BUOY_SCALE_COEF")
  call check_real(error, CS%lambda2_N_S, 0.5, more="KAPPA_N_OVER_S_SCALE_COEF2")
  call check_real(error, CS%lz_rescale, 0.7, more="LZ_RESCALE")
  call check_real(error, CS%kappa_tol_err, 0.01, more="KAPPA_SHEAR_TOL_ERR")
  call check_real(error, CS%TKE_bg * (fx%US%Z_to_m**2 * fx%US%s_to_T**2), 1.0e-9, more="TKE_BACKGROUND [m2 s-2]", &
                  thr=1.0e-18)
  call check(error, CS%eliminate_massless, .false., more="KAPPA_SHEAR_ELIM_MASSLESS")
  call check(error, CS%max_KS_it, 7, more="MAX_KAPPA_SHEAR_IT")
  call check_real(error, CS%Prandtl_turb, 2.5, more="PRANDTL_TURB")
  call check_real(error, CS%vel_underflow * fx%US%L_T_to_m_s, 1.0e-20, more="VEL_UNDERFLOW [m s-1]", thr=1.0e-29)
  call check_real(error, CS%kappa_src_max_chg, 5.0, more="KAPPA_SHEAR_MAX_KAP_SRC_CHG")
  call check(error, CS%debug, .true., more="DEBUG_KAPPA_SHEAR turns on debugging")
  call check(error, CS%psurf_bug, .true., more="KAPPA_SHEAR_VERTEX_PSURF_BUG")
  call check(error, CS%dKdQ_iteration_bug, .true., more="KAPPA_SHEAR_ITER_BUG")
  call check(error, CS%all_layer_TKE_bug, .true., more="KAPPA_SHEAR_ALL_LAYER_TKE_BUG")
  call check(error, CS%restrictive_tolerance_check, .true., more="USE_RESTRICTIVE_TOLERANCE_CHECK")
  deallocate(CS)
  call test_fixture_end(fx)
end subroutine test_init_overrides

!> The default background diffusivity is the greater of KD and 1e-7 m2 s-1, and the default truncation
!! value is 1% of the background diffusivity that is set.
subroutine test_init_kd_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  logical :: used ! True if the module is used

  call test_fixture_init(fx, "ks_init_kd", [character(len=60) :: 'USE_JACKSON_PARAM = True', 'KD = 2.0e-5'])
  nullify(CS)
  used = kappa_shear_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call check_real(error, CS%kappa_0 * fx%GV%HZ_T_to_m2_s, 2.0e-5, more="KD larger than 1e-7 sets the default", &
                  thr=1.0e-13)
  call check_real(error, CS%kappa_trunc * fx%GV%HZ_T_to_m2_s, 2.0e-7, more="truncation is 1% of the background", &
                  thr=1.0e-15)
  deallocate(CS)
  call test_fixture_end(fx)
end subroutine test_init_kd_defaults

!> The query functions read USE_JACKSON_PARAM and VERTEX_SHEAR, and vertex shear is only reported if the
!! scheme is used.
subroutine test_is_used(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup

  call test_fixture_init(fx, "ks_used_none")
  call check(error, kappa_shear_is_used(fx%PF), .false., more="is_used by default")
  call check(error, kappa_shear_at_vertex(fx%PF), .false., more="at_vertex by default")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "ks_used_tracer", [character(len=60) :: 'USE_JACKSON_PARAM = True'])
  call check(error, kappa_shear_is_used(fx%PF), .true., more="is_used with USE_JACKSON_PARAM")
  call check(error, kappa_shear_at_vertex(fx%PF), .false., more="at_vertex without VERTEX_SHEAR")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "ks_used_vertex", [character(len=60) :: 'USE_JACKSON_PARAM = True', &
                                                'VERTEX_SHEAR = True'])
  call check(error, kappa_shear_is_used(fx%PF), .true., more="is_used with vertex shear")
  call check(error, kappa_shear_at_vertex(fx%PF), .true., more="at_vertex with VERTEX_SHEAR")
  call test_fixture_end(fx)

  call test_fixture_init(fx, "ks_used_vertex_off", [character(len=60) :: 'USE_JACKSON_PARAM = False', &
                                                    'VERTEX_SHEAR = True'])
  call check(error, kappa_shear_is_used(fx%PF), .false., more="is_used with USE_JACKSON_PARAM = False")
  call check(error, kappa_shear_at_vertex(fx%PF), .false., more="VERTEX_SHEAR is ignored if the scheme is off")
  call test_fixture_end(fx)
end subroutine test_is_used

!> Every interior column of a horizontally uniform state has the diffusivity, TKE and viscosity that the
!! column kernel gives, with the Coriolis parameter of that column, and the diffusivity is zero at the
!! surface and bottom interfaces.  The columns in a row are identical.
subroutine test_driver_vs_kernel(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:), kexp(:), texp(:), tlast(:) ! Profiles and expected
  integer :: i, j, nz

  call test_fixture_init(fx, "ks_driver_kernel", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz), kexp(nz+1), texp(nz+1), tlast(nz+1))
  ! Ri = N2 / S2 = 0.05, which mixes
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call kernel_column(fx, CS, tv, hk, uk, vk, Tk, Sk, f2_tracer(fx, i, j) , 0.0, dt_s*fx%US%s_to_T, kexp, texp, tlast)
    call check_real_array(error, kappa(i,j,:), kexp * fx%GV%HZ_T_to_m2_s, thr=1.0e-12, &
                          more="diffusivity of column "//to_string(i)//","//to_string(j)//" matches the kernel")
    call check_real_array(error, tke(i,j,:), texp * (fx%US%Z_to_m**2 * fx%US%s_to_T**2), thr=1.0e-14, &
                          more="TKE of column "//to_string(i)//","//to_string(j)//" matches the kernel")
    call check_real_array(error, kv(i,j,:), kappa(i,j,:), thr=0.0, &
                          more="viscosity is the diffusivity for a Prandtl number of 1")
    call check_real(error, kappa(i,j,1), 0.0, more="no diffusivity at the surface", thr=0.0)
    call check_real(error, kappa(i,j,nz+1), 0.0, more="no diffusivity at the bottom", thr=0.0)
    call check(error, all(kappa(i,j,2:nz) > 0.0), .true., more="interior diffusivity is positive for Ri = 0.05")
  enddo ; enddo
  ! The only horizontal dependence is through the Coriolis parameter, which varies only with y (and is 0 except
  ! in the beta-plane driver), so the columns in a row are the same.
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc+1,fx%G%iec
    call check_real_array(error, kappa(i,j,:), kappa(fx%G%isc,j,:), thr=0.0, &
                          more="columns of row "//to_string(j)//" are identical")
  enddo ; enddo
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_driver_vs_kernel

!> The surface pressure is passed to the column kernel, and with a linear incompressible equation of state it
!! does not change the answer.
subroutine test_driver_psurf(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: k_ps(:,:,:), t_ps(:,:,:), kv_ps(:,:,:) ! Results with a surface pressure
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles [various]
  integer :: nz

  call test_fixture_init(fx, "ks_driver_psurf", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, k_ps, t_ps, kv_ps, psurf=1.0e5*fx%US%Pa_to_RL2_T2)
  call check_real_array(error, k_ps(fx%G%isc,fx%G%jsc,:), kappa(fx%G%isc,fx%G%jsc,:), thr=1.0e-15, &
                        more="surface pressure does not change a linear incompressible EOS answer")
  call check_real_array(error, t_ps(fx%G%isc,fx%G%jsc,:), tke(fx%G%isc,fx%G%jsc,:), thr=1.0e-18, &
                        more="surface pressure does not change TKE with a linear EOS")
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_driver_psurf

!> Mixing occurs at every interior interface for Richardson numbers below the critical value of 0.25 and
!! not at all above it or without shear, whether through the stratification or the shear that is set.
subroutine test_driver_regimes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles [various]
  real :: Ri_set(5) ! Richardson numbers of the profiles [nondim]
  real :: shear ! The vertical shear [s-1]
  integer :: n, nz, i, j

  call test_fixture_init(fx, "ks_driver_regimes", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  shear = 0.02
  Ri_set = [0.01, 0.1, 0.3, 1.0, 100.0]
  do n=1,5
    call set_profile(fx, 10.0, shear, Ri_set(n) * shear**2, hk, uk, vk, Tk, Sk)
    call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      if (Ri_set(n) < 0.25) then
        call check(error, all(kappa(i,j,2:nz) > 1.0e-6), .true., &
                   more="mixing at all interior interfaces for Ri = "//to_string(Ri_set(n)))
      else
        call check_real_array(error, kappa(i,j,:), spread(0.0, 1, nz+1), thr=0.0, &
                              more="no mixing for Ri = "//to_string(Ri_set(n)))
      endif
    enddo ; enddo
  enddo

  ! A stable stratification with no shear at all gives no mixing and TKE at its floor of 1e-20 m2 s-2.
  call set_profile(fx, 10.0, 0.0, 1.0e-5, hk, uk, vk, Tk, Sk)
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  call check_real_array(error, kappa(fx%G%isc,fx%G%jsc,:), spread(0.0, 1, nz+1), thr=0.0, more="no shear, no mixing")
  call check_real_array(error, tke(fx%G%isc,fx%G%jsc,:), spread(1.0e-20, 1, nz+1), thr=1.0e-30, &
                        more="no shear leaves the TKE at its floor")
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_driver_regimes

!> Run the tracer-point driver and check each interior column against the column kernel with the same control
!! structure: the diffusivity, the TKE (the time average, or the latest estimate if the bug flag asks for it)
!! and the viscosity, which is the Prandtl number times the diffusivity.
subroutine check_driver_vs_kernel(error, fx, CS, tv, hk, uk, vk, Tk, Sk, label, psurf)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  type(Kappa_shear_CS),    pointer     :: CS    !< The kappa shear control structure
  type(thermo_var_ptrs),   intent(in)  :: tv    !< The thermodynamic state
  real,                    intent(in)  :: hk(:) !< The layer thicknesses [H ~> m or kg m-2]
  real,                    intent(in)  :: uk(:) !< The zonal velocity [L T-1 ~> m s-1]
  real,                    intent(in)  :: vk(:) !< The meridional velocity [L T-1 ~> m s-1]
  real,                    intent(in)  :: Tk(:) !< The temperature [C ~> degC]
  real,                    intent(in)  :: Sk(:) !< The salinity [S ~> ppt]
  character(len=*),        intent(in)  :: label !< Context for any failure
  real, optional,          intent(in)  :: psurf !< A uniform surface pressure [R L2 T-2 ~> Pa]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results from the driver [m2 s-1], [m2 s-2], [m2 s-1]
  real :: kexp(size(hk)+1), texp(size(hk)+1), tlast(size(hk)+1) ! Kernel results [H Z T-1], [Z2 T-2], [Z2 T-2]
  real :: pres ! The surface pressure [R L2 T-2 ~> Pa]
  integer :: i, j

  pres = 0.0 ; if (present(psurf)) pres = psurf
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv, psurf)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call kernel_column(fx, CS, tv, hk, uk, vk, Tk, Sk, f2_tracer(fx, i, j), pres, dt_s*fx%US%s_to_T, &
                       kexp, texp, tlast)
    if (CS%all_layer_TKE_bug) texp(:) = tlast(:)
    call check_real_array(error, kappa(i,j,:), kexp * fx%GV%HZ_T_to_m2_s, thr=1.0e-12, &
                          more=label//": diffusivity of column "//to_string(i)//","//to_string(j))
    call check_real_array(error, tke(i,j,:), texp * (fx%US%Z_to_m**2 * fx%US%s_to_T**2), thr=1.0e-14, &
                          more=label//": TKE of column "//to_string(i)//","//to_string(j))
    call check_real_array(error, kv(i,j,:), CS%Prandtl_turb * kappa(i,j,:), thr=1.0e-12, &
                          more=label//": viscosity is Prandtl times diffusivity")
  enddo ; enddo
end subroutine check_driver_vs_kernel

!> The diffusivities of a sheared column, with Ri = 0.05, in MKS units do not depend on the units that the
!! model uses (the rescaled driver of this suite runs the same test), and are checked against the values that
!! the model gives in the unscaled case with f = 0.  The reference values were taken from the unrescaled run and
!! are checked to an absolute tolerance of 1e-7 m2 s-1 (about 4e-7 relative to the largest value), far below the
!! 10% tolerance of the iteration, so that a change in the algorithm or in the units that it works in is
!! detected.  This test is left out of the non-Boussinesq and beta-plane drivers.
subroutine test_driver_reference(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles [various]
  real, parameter :: kappa_ref(6) = [0.0, 0.145234451254086, 0.235188604772040, 0.235188416875952, &
                                     0.145233818771662, 0.0] !< The reference diffusivity [m2 s-1]
  real, parameter :: tke_ref(6) = [1.0e-20, 1.656850877285438e-2, 2.226834983745093e-2, 2.226832007561131e-2, &
                                   1.656838795352566e-2, 1.0e-20] !< The reference TKE [m2 s-2]
  integer :: nz

  call test_fixture_init(fx, "ks_driver_reference", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  call check_real_array(error, kappa(fx%G%isc,fx%G%jsc,:), kappa_ref, thr=1.0e-7, more="reference diffusivity [m2 s-1]")
  call check_real_array(error, tke(fx%G%isc,fx%G%jsc,:), tke_ref, thr=1.0e-9, more="reference TKE [m2 s-2]")
  ! The Coriolis parameter is the only difference between rows, and it is 0 in the drivers that run this test.
  call check_real_array(error, kappa(fx%G%isc,fx%G%jec,:), kappa_ref, thr=1.0e-7, more="reference, northern row")
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_driver_reference

!> Only the magnitude of the velocity difference matters, so a shear in v, or a reversed shear, gives the same
!! diffusivity as the same shear in u.
subroutine test_driver_swap_uv(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: k_swap(:,:,:), t_swap(:,:,:), kv_swap(:,:,:) ! Results with the velocities changed
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles [various]
  integer :: nz, i, j

  call test_fixture_init(fx, "ks_driver_swap", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  call run_tracer_driver(fx, CS, tv, hk, vk, uk, Tk, Sk, k_swap, t_swap, kv_swap)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, k_swap(i,j,:), kappa(i,j,:), thr=1.0e-12, more="swapping u and v, diffusivity")
    call check_real_array(error, t_swap(i,j,:), tke(i,j,:), thr=1.0e-14, more="swapping u and v, TKE")
  enddo ; enddo
  call run_tracer_driver(fx, CS, tv, hk, -uk, vk, Tk, Sk, k_swap, t_swap, kv_swap)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, k_swap(i,j,:), kappa(i,j,:), thr=1.0e-12, more="reversing u, diffusivity")
  enddo ; enddo
  ! Moving the whole column at a constant velocity changes nothing, because only the shear matters
  call run_tracer_driver(fx, CS, tv, hk, uk + 2.0*fx%US%m_s_to_L_T, vk, Tk, Sk, k_swap, t_swap, kv_swap)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, k_swap(i,j,2:nz), kappa(i,j,2:nz), thr=1.0e-4*maxval(kappa(i,j,:)), &
                          more="adding a uniform velocity, interior diffusivity")
  enddo ; enddo
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_driver_swap_uv

!> Parameter options that the driver passes through to the column kernel give the kernel's results.
subroutine test_driver_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles [various]
  integer :: nz

  call test_fixture_init(fx, "ks_driver_prandtl", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                   'PRANDTL_TURB = 2.5']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  call check_driver_vs_kernel(error, fx, CS, tv, hk, uk, vk, Tk, Sk, "Prandtl number 2.5")
  deallocate(CS) ; call test_fixture_end(fx)

  call test_fixture_init(fx, "ks_driver_tke_bug", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                   'KAPPA_SHEAR_ALL_LAYER_TKE_BUG = True']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  call check_driver_vs_kernel(error, fx, CS, tv, hk, uk, vk, Tk, Sk, "latest TKE estimate")
  deallocate(CS) ; call test_fixture_end(fx)

  call test_fixture_init(fx, "ks_driver_iter_bug", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                    'KAPPA_SHEAR_ITER_BUG = True', &
                                                    'USE_RESTRICTIVE_TOLERANCE_CHECK = True', 'LZ_RESCALE = 0.5']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  call check_driver_vs_kernel(error, fx, CS, tv, hk, uk, vk, Tk, Sk, "iteration bug, restrictive tolerance")
  deallocate(CS) ; call test_fixture_end(fx)

  ! Without merging, a column in which no layer is massless is the same as with merging.
  call test_fixture_init(fx, "ks_driver_no_merge", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                    'KAPPA_SHEAR_ELIM_MASSLESS = False']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  call check(error, CS%eliminate_massless, .false., more="massless layers are not merged")
  call check_driver_vs_kernel(error, fx, CS, tv, hk, uk, vk, Tk, Sk, "no merging of massless layers")
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_driver_options

!> Layers with no mass are merged with their neighbors, and their interfaces take the values of the merged
!! column, whose result is that of the column kernel on the layers that have mass.  The velocity and
!! temperature in a massless layer do not matter.
subroutine test_driver_massless(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles [various]
  real :: kexp(4+1), texp(4+1), tlast(4+1) ! The kernel result for the four layers with mass [various]
  integer :: m_set(2) ! The index of the massless layer
  integer :: n, m, K, i, j, nz, iK(6)
  real :: kfull(6), tfull(6) ! The expected values at all interfaces [m2 s-1], [m2 s-2]
  logical :: keep(5)

  call test_fixture_init(fx, "ks_driver_massless", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  m_set = [3, 5]
  do n=1,2
    m = m_set(n)
    call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
    keep(:) = .true. ; keep(m) = .false.
    ! The massless layer has no thickness and implausible properties.
    hk(m) = 0.0 ; uk(m) = 7.0 * fx%US%m_s_to_L_T ; Tk(m) = 50.0 * fx%US%degC_to_C
    call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
    do K=1,nz+1 ; iK(K) = K ; if (K > m) iK(K) = K-1 ; enddo
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call kernel_column(fx, CS, tv, pack(hk, keep), pack(uk, keep), pack(vk, keep), pack(Tk, keep), pack(Sk, keep), &
                         f2_tracer(fx, i, j), 0.0, dt_s*fx%US%s_to_T, kexp, texp, tlast)
      kfull(:) = kexp(iK(:)) * fx%GV%HZ_T_to_m2_s
      tfull(:) = texp(iK(:)) * (fx%US%Z_to_m**2 * fx%US%s_to_T**2)
      call check_real_array(error, kappa(i,j,:), kfull, thr=1.0e-12, &
                            more="diffusivity with massless layer "//to_string(m))
      call check_real_array(error, tke(i,j,:), tfull, thr=1.0e-14, more="TKE with massless layer "//to_string(m))
    enddo ; enddo
    ! The two interfaces on either side of the massless layer have the value of the merged column
    call check_real(error, kappa(fx%G%isc,fx%G%jsc,m), kappa(fx%G%isc,fx%G%jsc,m+1), thr=1.0e-14, &
                    more="interfaces of the massless layer "//to_string(m)//" are the same")
  enddo
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_driver_massless

!> A land point has no diffusivity, TKE or viscosity, and the ocean points are not affected by it.
subroutine test_driver_land(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: k_ocean(:,:,:), t_ocean(:,:,:), kv_ocean(:,:,:) ! Results with no land
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles [various]
  integer :: nz, i, j, il, jl

  call test_fixture_init(fx, "ks_driver_land", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, k_ocean, t_ocean, kv_ocean)
  il = fx%G%isc + 1 ; jl = fx%G%jsc + 1
  fx%G%mask2dT(il,jl) = 0.0
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  fx%G%mask2dT(il,jl) = 1.0 ! Restore the shared grid
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if ((i == il) .and. (j == jl)) then
      call check_real_array(error, kappa(i,j,:), spread(0.0, 1, nz+1), thr=0.0, more="no diffusivity on land")
      call check_real_array(error, tke(i,j,:), spread(0.0, 1, nz+1), thr=0.0, more="no TKE on land")
      call check_real_array(error, kv(i,j,:), spread(0.0, 1, nz+1), thr=0.0, more="no viscosity on land")
    else
      call check_real_array(error, kappa(i,j,:), k_ocean(i,j,:), thr=0.0, more="ocean diffusivity beside land")
    endif
  enddo ; enddo
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_driver_land

!> With the debugging parameter on, checksums are written but the results are the same.
subroutine test_driver_debug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: k_dbg(:,:,:), t_dbg(:,:,:), kv_dbg(:,:,:) ! Results with debugging
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles [various]
  integer :: nz, i, j

  call test_fixture_init(fx, "ks_driver_nodebug", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  deallocate(CS) ; call test_fixture_end(fx)
  call test_fixture_init(fx, "ks_driver_debug", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                 'DEBUG_KAPPA_SHEAR = True']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  call check(error, CS%debug, .true., more="debugging is on")
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, k_dbg, t_dbg, kv_dbg)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, k_dbg(i,j,:), kappa(i,j,:), thr=0.0, more="debugging does not change diffusivity")
    call check_real_array(error, t_dbg(i,j,:), tke(i,j,:), thr=0.0, more="debugging does not change TKE")
  enddo ; enddo
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_driver_debug

!> Run Calc_kappa_shear_vertex on horizontally uniform columns, with the diffusivity at tracer points, and the
!! TKE and viscosity at vertices, returned in MKS units.
subroutine run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv, psurf)
  type(test_fixture_type), intent(in)    :: fx    !< The model setup
  type(Kappa_shear_CS),    pointer       :: CS    !< The kappa shear control structure
  type(thermo_var_ptrs),   intent(in)    :: tv    !< The thermodynamic state
  real,                    intent(in)    :: hk(:) !< The layer thicknesses [H ~> m or kg m-2]
  real,                    intent(in)    :: uk(:) !< The zonal velocity [L T-1 ~> m s-1]
  real,                    intent(in)    :: vk(:) !< The meridional velocity [L T-1 ~> m s-1]
  real,                    intent(in)    :: Tk(:) !< The temperature [C ~> degC]
  real,                    intent(in)    :: Sk(:) !< The salinity [S ~> ppt]
  real, allocatable,       intent(out)   :: kappa(:,:,:) !< The diffusivity at tracer points [m2 s-1]
  real, allocatable,       intent(out)   :: tke(:,:,:)   !< The turbulent kinetic energy at vertices [m2 s-2]
  real, allocatable,       intent(out)   :: kv(:,:,:)    !< The viscosity at vertices [m2 s-1]
  real, optional,          intent(in)    :: psurf !< A uniform surface pressure [R L2 T-2 ~> Pa]
  ! Local variables
  real, allocatable :: u3(:,:,:), v3(:,:,:), h3(:,:,:), T3(:,:,:), S3(:,:,:) ! The 3-d state [various]
  real, allocatable :: ps(:,:) ! The surface pressure [R L2 T-2 ~> Pa]
  integer :: k, nz

  nz = fx%GV%ke
  call spread_profile(fx, hk, h3) ; call spread_profile(fx, Tk, T3) ; call spread_profile(fx, Sk, S3)
  allocate(u3(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, nz), v3(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nz))
  do k=1,nz ; u3(:,:,k) = uk(k) ; v3(:,:,k) = vk(k) ; enddo
  if (present(psurf)) then
    allocate(ps(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed)) ; ps(:,:) = psurf
    call run_vertex_fields(fx, CS, tv, h3, u3, v3, T3, S3, kappa, tke, kv, psurf2d=ps)
  else
    call run_vertex_fields(fx, CS, tv, h3, u3, v3, T3, S3, kappa, tke, kv)
  endif
end subroutine run_vertex_driver

!> The kernel result for the layers that have mass, mapped to the interfaces of the full column in the way that
!! the drivers do when they merge massless layers into the layer above, in MKS units.
subroutine kernel_mapped(fx, CS, tv, hk, uk, vk, Tk, Sk, keep, f2, pres, kmks, tmks, n2_init, s2_init, &
                         n2_mean, s2_mean)
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  type(Kappa_shear_CS),    pointer     :: CS    !< The kappa shear control structure
  type(thermo_var_ptrs),   intent(in)  :: tv    !< The thermodynamic state
  real,                    intent(in)  :: hk(:) !< The layer thicknesses [H ~> m or kg m-2]
  real,                    intent(in)  :: uk(:) !< The zonal velocity [L T-1 ~> m s-1]
  real,                    intent(in)  :: vk(:) !< The meridional velocity [L T-1 ~> m s-1]
  real,                    intent(in)  :: Tk(:) !< The temperature [C ~> degC]
  real,                    intent(in)  :: Sk(:) !< The salinity [S ~> ppt]
  logical,                 intent(in)  :: keep(:) !< True for the layers that are not massless
  real,                    intent(in)  :: f2    !< The squared Coriolis parameter [T-2 ~> s-2]
  real,                    intent(in)  :: pres  !< The surface pressure [R L2 T-2 ~> Pa]
  real,                    intent(out) :: kmks(:) !< The diffusivity at the interfaces of the full column [m2 s-1]
  real,                    intent(out) :: tmks(:) !< The TKE at the interfaces of the full column [m2 s-2]
  real,          optional, intent(out) :: n2_init(:) !< The initial squared buoyancy frequency [s-2]
  real,          optional, intent(out) :: s2_init(:) !< The initial squared shear [s-2]
  real,          optional, intent(out) :: n2_mean(:) !< The time-averaged squared buoyancy frequency [s-2]
  real,          optional, intent(out) :: s2_mean(:) !< The time-averaged squared shear [s-2]
  real :: kexp(count(keep)+1), texp(count(keep)+1), tlast(count(keep)+1) ! Kernel results [various]
  real, dimension(count(keep)+1) :: N2_i, S2_i, N2_m, S2_m ! The squared buoyancy frequency and shear [T-2 ~> s-2]
  integer :: K, Kc

  call kernel_column(fx, CS, tv, pack(hk, keep), pack(uk, keep), pack(vk, keep), pack(Tk, keep), pack(Sk, keep), &
                     f2, pres, dt_s*fx%US%s_to_T, kexp, texp, tlast, N2_i, S2_i, N2_m, S2_m)
  if (CS%all_layer_TKE_bug .and. all(keep)) texp(:) = tlast(:)
  ! Interface K is at the top of layer K, so it is the interface after the layers that have mass above it.
  do K=1,size(hk)+1
    Kc = count(keep(1:K-1)) + 1
    kmks(K) = kexp(Kc) * fx%GV%HZ_T_to_m2_s
    tmks(K) = texp(Kc) * (fx%US%Z_to_m**2 * fx%US%s_to_T**2)
    if (present(n2_init)) n2_init(K) = N2_i(Kc) * fx%US%s_to_T**2
    if (present(s2_init)) s2_init(K) = S2_i(Kc) * fx%US%s_to_T**2
    if (present(n2_mean)) n2_mean(K) = N2_m(Kc) * fx%US%s_to_T**2
    if (present(s2_mean)) s2_mean(K) = S2_m(Kc) * fx%US%s_to_T**2
  enddo
end subroutine kernel_mapped

!> The vertex columns that have open faces on all sides have the diffusivity, TKE and viscosity that the
!! column kernel gives, with the Coriolis parameter of the vertex, and the diffusivity at a tracer point
!! with four such vertices is their mean.  The TKE is the time average, or the latest estimate if the bug flag
!! asks for it.
subroutine test_vertex_vs_kernel(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles [various]
  real, allocatable :: kexp(:), texp(:), kvert(:,:) ! Kernel results [m2 s-1], [m2 s-2]
  real :: kmean(6) ! The mean of the diffusivities at the four vertices [m2 s-1]
  character(len=60) :: flag(2) ! The setting of the TKE flag
  logical, allocatable :: keep(:) ! True for layers with mass
  integer :: nz, i, j, I0, J0, a, n

  flag = [character(len=60) :: 'KAPPA_SHEAR_ALL_LAYER_TKE_BUG = False', 'KAPPA_SHEAR_ALL_LAYER_TKE_BUG = True']
  do n=1,2
    call test_fixture_init(fx, "ks_vertex_kernel_"//to_string(n), ([character(len=60) :: eos_lines, &
                           'USE_JACKSON_PARAM = True', 'VERTEX_SHEAR = True', flag(n)]))
    call set_up_state(fx, CS, EOS, tv, T3, S3)
    call check(error, CS%KS_at_vertex, .true., more="vertex shear is on")
    nz = fx%GV%ke
    if (n == 1) allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz), kexp(nz+1), texp(nz+1), kvert(nz+1,4), keep(nz))
    keep(:) = .true.
    call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
    call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
    ! The vertices (I,J) with I = isc..iec-1 and J = jsc..jec-1 have open u and v faces on all sides.
    do J0=fx%G%jsc,fx%G%jec-1 ; do I0=fx%G%isc,fx%G%iec-1
      call kernel_mapped(fx, CS, tv, hk, uk, vk, Tk, Sk, keep, fx%G%Coriolis2Bu(I0,J0), 0.0, kexp, texp)
      call check_real_array(error, tke(I0,J0,:), texp, thr=1.0e-14, &
                            more="vertex TKE of "//to_string(I0)//","//to_string(J0)//" matches the kernel")
      call check_real_array(error, kv(I0,J0,:), kexp, thr=1.0e-12, &
                            more="vertex viscosity of "//to_string(I0)//","//to_string(J0)//" matches the kernel")
    enddo ; enddo
    ! Tracer points with four such vertices, (i-1,j-1), (i,j), (i-1,j) and (i,j-1)
    do j=fx%G%jsc+1,fx%G%jec-1 ; do i=fx%G%isc+1,fx%G%iec-1
      do a=1,4
        I0 = i - 1 + mod(a-1, 2) ; J0 = j - 1 + (a-1)/2
        call kernel_mapped(fx, CS, tv, hk, uk, vk, Tk, Sk, keep, fx%G%Coriolis2Bu(I0,J0), 0.0, kvert(:,a), texp)
      enddo
      kmean(:) = 0.25 * ((kvert(:,1) + kvert(:,2)) + (kvert(:,3) + kvert(:,4)))
      kmean(1) = 0.0 ; kmean(nz+1) = 0.0 ! The surface and bottom values are zeroed in the tracer-point average
      call check_real_array(error, kappa(i,j,:), kmean, thr=1.0e-12, &
                            more="tracer-point diffusivity is the vertex mean, "//to_string(i)//","//to_string(j))
      call check(error, all(kappa(i,j,2:nz) > 1.0e-6), .true., more="vertex shear mixes at all interior interfaces")
    enddo ; enddo
    deallocate(CS) ; call test_fixture_end(fx)
  enddo
end subroutine test_vertex_vs_kernel

!> A massless layer in the vertex columns is merged with the layer above it, so the columns have the diffusivity
!! of the kernel on the layers that have mass, at the interfaces on either side of the massless layer too.
subroutine test_vertex_massless(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles [various]
  real, allocatable :: kexp(:), texp(:) ! Kernel results [m2 s-1], [m2 s-2]
  logical, allocatable :: keep(:) ! True for layers with mass
  integer :: m_set(2) ! The index of the massless layer
  integer :: nz, I0, J0, n, m

  call test_fixture_init(fx, "ks_vertex_massless", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                    'VERTEX_SHEAR = True']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz), kexp(nz+1), texp(nz+1), keep(nz))
  m_set = [3, 5]
  do n=1,2
    m = m_set(n)
    call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
    keep(:) = .true. ; keep(m) = .false.
    hk(m) = 0.0 ; uk(m) = 7.0 * fx%US%m_s_to_L_T ; Tk(m) = 50.0 * fx%US%degC_to_C
    call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
    do J0=fx%G%jsc,fx%G%jec-1 ; do I0=fx%G%isc,fx%G%iec-1
      call kernel_mapped(fx, CS, tv, hk, uk, vk, Tk, Sk, keep, fx%G%Coriolis2Bu(I0,J0), 0.0, kexp, texp)
      call check_real_array(error, kv(I0,J0,:), kexp, thr=1.0e-12, &
                            more="vertex diffusivity with massless layer "//to_string(m))
      call check_real_array(error, tke(I0,J0,:), texp, thr=1.0e-14, &
                            more="vertex TKE with massless layer "//to_string(m))
    enddo ; enddo
  enddo
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_vertex_massless

!> With a thickness-weighted geometric mean, an interface at which all four vertices have no thickness above or
!! below it uses the unweighted geometric mean, which is the same as the weighted one for uniform columns.
!! This uses VERTEX_SHEAR_THICKNESS_MEAN, so it runs into #139 (see collect_thickness_mean_tests).
subroutine test_vertex_geomean_massless(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles [various]
  real, parameter :: kd_min = 1.0e-6 ! The floor on vertex diffusivities in the geometric mean [m2 s-1]
  real :: kexp ! The expected mean diffusivity [m2 s-1]
  integer :: nz, i, j, K

  call test_fixture_init(fx, "ks_vertex_geomean_massless", ([character(len=60) :: eos_lines, &
        'USE_JACKSON_PARAM = True', 'VERTEX_SHEAR = True', 'VERTEX_SHEAR_THICKNESS_MEAN = True', &
        'VERTEX_SHEAR_GEOMETRIC_MEAN = True', 'VERTEX_SHEAR_GEOMETRIC_MEAN_KDMIN = 1.0e-6']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  ! Layers 2 and 3 are massless, so interface 3 has no thickness on either side of it.
  hk(2) = 0.0 ; hk(3) = 0.0
  call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    do K=2,nz
      kexp = (product(max([kv(i-1,j-1,K), kv(i,j,K), kv(i-1,j,K), kv(i,j-1,K)], kd_min)))**0.25
      call check_real(error, kappa(i,j,K), kexp, rel=.true., thr=1.0e-10, &
                      more="geometric mean at interface "//to_string(K)//" of "//to_string(i)//","//to_string(j))
    enddo
  enddo ; enddo
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_vertex_geomean_massless

!> The diffusivity at tracer points is the arithmetic mean of the four surrounding vertex diffusivities, which
!! are the viscosities for a Prandtl number of 1, or their geometric mean, with a floor, if the geometric mean
!! is chosen.  Because the layer thicknesses and the profiles are uniform, all four vertices have the same value
!! and thickness weighting does not change either mean, so this only checks that the options run and give the
!! uniform value; check_coast_means distinguishes the means.
subroutine check_vertex_averaging(error, thickness_mean)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  logical, intent(in) :: thickness_mean !< If true, check the thickness-weighted means
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles [various]
  character(len=60) :: opts(4,2) ! The averaging options of each case
  character(len=20) :: names(4) ! The case names
  real :: kexp ! The expected mean diffusivity [m2 s-1]
  real :: kfl(4) ! The vertex diffusivities with a floor [m2 s-1]
  real, parameter :: kd_min = 1.0e-6 ! The floor on vertex diffusivities in the geometric mean [m2 s-1]
  logical :: geometric ! True for the geometric mean cases
  integer :: n, n0, nz, i, j, K

  opts(:,1) = [character(len=60) :: 'VERTEX_SHEAR_THICKNESS_MEAN = False', 'VERTEX_SHEAR_THICKNESS_MEAN = False', &
                                    'VERTEX_SHEAR_THICKNESS_MEAN = True', 'VERTEX_SHEAR_THICKNESS_MEAN = True']
  opts(:,2) = [character(len=60) :: 'VERTEX_SHEAR_GEOMETRIC_MEAN = False', 'VERTEX_SHEAR_GEOMETRIC_MEAN = True', &
                                    'VERTEX_SHEAR_GEOMETRIC_MEAN = False', 'VERTEX_SHEAR_GEOMETRIC_MEAN = True']
  names = [character(len=20) :: 'arithmetic', 'geometric', 'thickness weighted', 'thickness geometric']
  n0 = 1 ; if (thickness_mean) n0 = 3
  do n=n0,n0+1
    call test_fixture_init(fx, "ks_vertex_avg_"//to_string(n), ([character(len=60) :: eos_lines, &
        'USE_JACKSON_PARAM = True', 'VERTEX_SHEAR = True', opts(n,1), opts(n,2), &
        'VERTEX_SHEAR_GEOMETRIC_MEAN_KDMIN = 1.0e-6']))
    call set_up_state(fx, CS, EOS, tv, T3, S3)
    geometric = CS%VS_GeometricMean
    nz = fx%GV%ke
    if (n == n0) allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
    call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
    call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_real(error, kappa(i,j,1), 0.0, thr=0.0, more=trim(names(n))//": no diffusivity at the surface")
      call check_real(error, kappa(i,j,nz+1), 0.0, thr=0.0, more=trim(names(n))//": no diffusivity at the bottom")
      do K=2,nz
        kfl(:) = [kv(i-1,j-1,K), kv(i,j,K), kv(i-1,j,K), kv(i,j-1,K)]
        if (geometric) then
          kexp = (product(max(kfl, kd_min)))**0.25
        else
          kexp = 0.25 * ((kfl(1) + kfl(2)) + (kfl(3) + kfl(4)))
        endif
        call check_real(error, kappa(i,j,K), kexp, rel=.true., thr=1.0e-10, more=trim(names(n))// &
                        ": tracer-point diffusivity from the vertex values at "//to_string(i)//","//to_string(j)// &
                        ",K="//to_string(K))
      enddo
    enddo ; enddo
    deallocate(CS) ; call test_fixture_end(fx)
  enddo
end subroutine check_vertex_averaging

!> The arithmetic and geometric means of uniform vertex diffusivities at tracer points
subroutine test_vertex_averaging(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_vertex_averaging(error, .false.)
end subroutine test_vertex_averaging

!> The thickness-weighted means of uniform vertex diffusivities at tracer points.  These use
!! VERTEX_SHEAR_THICKNESS_MEAN, so they run into #139 (see collect_thickness_mean_tests).
subroutine test_vertex_thickness_averaging(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_vertex_averaging(error, .true.)
end subroutine test_vertex_thickness_averaging

!> For uniform fields the vertex driver and the tracer-point driver differ only by the way that the Coriolis
!! parameter is used: the tracer-point column uses the mean f2 of the four vertices, while the vertex driver
!! averages the diffusivities of the four vertex columns, each with its own f2.  With f = 0 the diffusivities in
!! the interior agree to roundoff, and on the beta-plane (f2 of about 1e-8 s-2, compared with N2 = 2e-5 s-2) the
!! difference is second order in the small variation of f2 between the vertices, so they are checked to a
!! relative 1e-9.
subroutine test_vertex_vs_tracer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: kap_v(:,:,:), tke_v(:,:,:), kv_v(:,:,:) ! Results of the vertex driver
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles [various]
  integer :: nz, i, j

  call test_fixture_init(fx, "ks_vertex_vs_tracer_t", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  deallocate(CS) ; call test_fixture_end(fx)
  call test_fixture_init(fx, "ks_vertex_vs_tracer_v", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                       'VERTEX_SHEAR = True']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kap_v, tke_v, kv_v)
  do j=fx%G%jsc+1,fx%G%jec-1 ; do i=fx%G%isc+1,fx%G%iec-1
    call check_real_array(error, kap_v(i,j,2:nz), kappa(i,j,2:nz), thr=1.0e-9*maxval(kappa(i,j,:)), &
                          more="vertex and tracer-point diffusivities agree at "//to_string(i)//","//to_string(j))
  enddo ; enddo
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_vertex_vs_tracer

!> Set a block of land of 2 x 2 tracer cells, with the masks at the faces and vertices that go with it, in the
!! shared grid, whose cells are (is:is+1, js:js+1), so that the vertex (is,js) is surrounded by land and the
!! vertices around the block are on a coast.  The saved masks are used to restore the grid.
subroutine set_land_block(G, mT, mCu, mCv, mBu)
  type(ocean_grid_type), intent(inout) :: G !< The shared grid
  real, allocatable, intent(out) :: mT(:,:)  !< The saved tracer-point mask [nondim]
  real, allocatable, intent(out) :: mCu(:,:) !< The saved mask at u-points [nondim]
  real, allocatable, intent(out) :: mCv(:,:) !< The saved mask at v-points [nondim]
  real, allocatable, intent(out) :: mBu(:,:) !< The saved mask at vertices [nondim]
  integer :: i, j

  mT = G%mask2dT ; mCu = G%mask2dCu ; mCv = G%mask2dCv ; mBu = G%mask2dBu
  do j=G%jsc,G%jsc+1 ; do i=G%isc,G%isc+1 ; G%mask2dT(i,j) = 0.0 ; enddo ; enddo
  do j=G%jsc-1,G%jec+1 ; do i=G%isc-1,G%iec
    G%mask2dCu(i,j) = G%mask2dT(i,j) * G%mask2dT(i+1,j)
  enddo ; enddo
  do j=G%jsc-1,G%jec ; do i=G%isc-1,G%iec+1
    G%mask2dCv(i,j) = G%mask2dT(i,j) * G%mask2dT(i,j+1)
  enddo ; enddo
  do j=G%jsc-1,G%jec ; do i=G%isc-1,G%iec
    G%mask2dBu(i,j) = (G%mask2dT(i,j) * G%mask2dT(i+1,j)) * (G%mask2dT(i,j+1) * G%mask2dT(i+1,j+1))
  enddo ; enddo
end subroutine set_land_block

!> Vertices on a coastline have the viscosity and TKE masked out if the bug flag is set, a vertex that is
!! surrounded by land has no viscosity or TKE, and the other vertices are not affected by the flag.
!! Both velocity components are sheared, because only the components at open faces reach a coastal vertex.
subroutine test_vertex_coast(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: k_bug(:,:,:), tke_bug(:,:,:), kv_bug(:,:,:) ! Results with the viscosity bug
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles [various]
  real, allocatable :: mT(:,:), mCu(:,:), mCv(:,:), mBu(:,:) ! The saved masks [nondim]
  integer :: nz, is, js

  call test_fixture_init(fx, "ks_vertex_coast", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                 'VERTEX_SHEAR = True']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  is = fx%G%isc ; js = fx%G%jsc
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  vk(:) = uk(:)
  call set_land_block(fx%G, mT, mCu, mCv, mBu)
  call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  deallocate(CS) ; call test_fixture_end(fx)

  call test_fixture_init(fx, "ks_vertex_coast_bug", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                     'VERTEX_SHEAR = True', 'VERTEX_SHEAR_VISCOSITY_BUG = True']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, k_bug, tke_bug, kv_bug)
  deallocate(CS)
  ! Restore the shared grid, whose masks other tests use.
  fx%G%mask2dT(:,:) = mT(:,:) ; fx%G%mask2dCu(:,:) = mCu(:,:) ; fx%G%mask2dCv(:,:) = mCv(:,:)
  fx%G%mask2dBu(:,:) = mBu(:,:)
  call test_fixture_end(fx)

  ! The vertex (is+1,js+1) is next to the land block and is a coastal vertex, which has a viscosity and TKE
  ! unless the bug is on.  The vertex (is+2,js+1) has open faces and ocean cells on all sides, so is not changed.
  call check(error, all(kv(is+1,js+1,2:nz) > 0.0), .true., more="a coastal vertex has a viscosity without the bug")
  call check(error, all(tke(is+1,js+1,:) > 0.0), .true., more="a coastal vertex has TKE without the bug")
  call check_real_array(error, kv_bug(is+1,js+1,:), spread(0.0, 1, nz+1), thr=0.0, &
                        more="the bug zeroes the viscosity on a coastal vertex")
  call check_real_array(error, tke_bug(is+1,js+1,:), spread(0.0, 1, nz+1), thr=0.0, &
                        more="the bug zeroes the TKE on a coastal vertex")
  call check(error, all(kv(is+2,js+1,2:nz) > 0.0), .true., more="an ocean vertex has a viscosity")
  call check_real_array(error, kv_bug(is+2,js+1,:), kv(is+2,js+1,:), thr=0.0, &
                        more="the bug does not change an ocean vertex")
  call check_real_array(error, tke_bug(is+2,js+1,:), tke(is+2,js+1,:), thr=0.0, &
                        more="the bug does not change ocean TKE")
  ! With uniform fields the masked averages give the coastal vertex the same column as the ocean vertex in the
  ! same row, so their results agree to round-off.
  call check_real_array(error, kv(is+1,js+1,:), kv(is+2,js+1,:), thr=1.0e-12*maxval(kv(is+2,js+1,:)), &
                        more="a coastal vertex has the viscosity of an ocean vertex for uniform fields")
  call check_real_array(error, tke(is+1,js+1,:), tke(is+2,js+1,:), thr=1.0e-12*maxval(tke(is+2,js+1,:)), &
                        more="a coastal vertex has the TKE of an ocean vertex for uniform fields")
  ! The vertex that is surrounded by land is not calculated, with or without the bug.
  call check_real_array(error, kv(is,js,:), spread(0.0, 1, nz+1), thr=0.0, more="a land vertex has no viscosity")
  call check_real_array(error, tke(is,js,:), spread(0.0, 1, nz+1), thr=0.0, more="a land vertex has no TKE")
  call check_real_array(error, kv_bug(is,js,:), spread(0.0, 1, nz+1), thr=0.0, &
                        more="a land vertex has no viscosity, bug")
  ! The land cells have no diffusivity, and the ocean cells that touch the land block are mixed by their ocean vertices.
  call check_real_array(error, kappa(is,js,:), spread(0.0, 1, nz+1), thr=0.0, more="no diffusivity in a land cell")
  call check(error, all(kappa(is+2,js+1,2:nz) > 0.0), .true., more="a coastal ocean cell is mixed")
end subroutine test_vertex_coast

!> Options that do not change the answers for a grid with no open boundaries, extra masking of the thicknesses
!! at velocity points, the choice of the mask in the average of surface pressure, debugging checksums and not
!! merging layers when none is massless, give the same diffusivities, and so does the surface pressure with a
!! linear equation of state.
subroutine test_vertex_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: k_alt(:,:,:), tke_alt(:,:,:), kv_alt(:,:,:) ! Results with the options
  real, allocatable :: k_ps(:,:,:), tke_ps(:,:,:), kv_ps(:,:,:) ! Results with a surface pressure
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles [various]
  integer :: nz, i, j

  call test_fixture_init(fx, "ks_vertex_opt_ref", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                   'VERTEX_SHEAR = True']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, k_ps, tke_ps, kv_ps, psurf=1.0e5*fx%US%Pa_to_RL2_T2)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, k_ps(i,j,:), kappa(i,j,:), thr=1.0e-12, &
                          more="surface pressure and a linear EOS, "//to_string(i)//","//to_string(j))
  enddo ; enddo
  deallocate(CS) ; call test_fixture_end(fx)

  call test_fixture_init(fx, "ks_vertex_opt_noelim", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                      'VERTEX_SHEAR = True', 'KAPPA_SHEAR_ELIM_MASSLESS = False']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, k_alt, tke_alt, kv_alt)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, k_alt(i,j,:), kappa(i,j,:), thr=1.0e-12, &
                          more="no merging of massless layers, diffusivity "//to_string(i)//","//to_string(j))
  enddo ; enddo
  deallocate(CS) ; call test_fixture_end(fx)

  call test_fixture_init(fx, "ks_vertex_opt_alt", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                   'VERTEX_SHEAR = True', 'VERTEX_SHEAR_OBC_BUG = False', &
                                                   'KAPPA_SHEAR_VERTEX_PSURF_BUG = True', 'DEBUG_KAPPA_SHEAR = True']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  call check(error, CS%vertex_shear_OBC_bug, .false., more="the extra masking is on")
  call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, k_alt, tke_alt, kv_alt, psurf=1.0e5*fx%US%Pa_to_RL2_T2)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, k_alt(i,j,:), kappa(i,j,:), thr=1.0e-12, &
                          more="extra masking, pressure and debugging, diffusivity "//to_string(i)//","//to_string(j))
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real_array(error, tke_alt(i,j,:), tke(i,j,:), thr=1.0e-14, more="options, TKE")
  enddo ; enddo
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_vertex_options

!> Without temperature the drivers take the layer densities from the vertical grid, so the stratification is
!! that of the layer densities.  A density difference of 0.05 kg m-3 per layer is Ri = 0.12 for the shear used
!! here, which mixes, and a difference of 1 kg m-3 is Ri = 2.4, which does not.  The results are those of the
!! column kernel, for both drivers.
subroutine test_no_temperature(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state, with no temperature
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:), rho(:) ! The profiles
  real, allocatable :: Rlay_save(:) ! The layer densities of the shared vertical grid [R ~> kg m-3]
  real :: kexp(6), texp(6) ! Kernel results [m2 s-1], [m2 s-2]
  real :: drho(2) ! The density difference between layers [kg m-3]
  integer :: nz, n, i, j, I0, J0, mrg
  logical :: keep(5)

  call test_fixture_init(fx, "ks_no_temperature", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                   'VERTEX_SHEAR = True']))
  nullify(CS)
  call check(error, kappa_shear_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS), .true., more="init")
  call EOS_init(fx%PF, EOS, fx%US)
  tv%eqn_of_state => EOS
  nz = fx%GV%ke
  keep(:) = .true.
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz), rho(nz))
  Rlay_save = fx%GV%Rlay(:)
  drho = [0.05, 1.0]
  do mrg=1,2 ! With and without the merging of massless layers, which does nothing here
  CS%eliminate_massless = (mrg == 1)
  do n=1,2
    call set_profile(fx, 10.0, 0.02, 0.0, hk, uk, vk, Tk, Sk)
    do i=1,nz ; rho(i) = (1020.0 + drho(n) * real(i-1)) * fx%US%kg_m3_to_R ; enddo
    fx%GV%Rlay(:) = rho(:)
    ! The kernel takes the layer density in place of temperature and salinity
    call run_tracer_driver(fx, CS, tv, hk, uk, vk, rho, rho, kappa, tke, kv)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call kernel_mapped(fx, CS, tv, hk, uk, vk, rho, rho, keep, f2_tracer(fx, i, j), 0.0, kexp, texp)
      call check_real_array(error, kappa(i,j,:), kexp, thr=1.0e-12, more="tracer-point diffusivity from densities")
      call check_real_array(error, tke(i,j,:), texp, thr=1.0e-14, more="tracer-point TKE from densities")
      if (n == 1) then
        call check(error, all(kappa(i,j,2:nz) > 1.0e-6), .true., more="density-stratified column mixes for Ri = 0.12")
      else
        call check_real_array(error, kappa(i,j,:), spread(0.0, 1, nz+1), thr=0.0, more="no mixing for Ri = 2.4")
      endif
    enddo ; enddo
    call run_vertex_driver(fx, CS, tv, hk, uk, vk, rho, rho, kappa, tke, kv)
    do J0=fx%G%jsc,fx%G%jec-1 ; do I0=fx%G%isc,fx%G%iec-1
      call kernel_mapped(fx, CS, tv, hk, uk, vk, rho, rho, keep, fx%G%Coriolis2Bu(I0,J0), 0.0, kexp, texp)
      call check_real_array(error, kv(I0,J0,:), kexp, thr=1.0e-12, more="vertex diffusivity from densities")
    enddo ; enddo
  enddo ! n-loop over density differences
  enddo ! mrg-loop over merging
  fx%GV%Rlay(:) = Rlay_save(:) ! Restore the shared vertical grid
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_no_temperature

!> Run Calc_kappa_shear_vertex on 3-d fields and return the diffusivity at tracer points, and the TKE and
!! viscosity at vertices, in MKS units.
subroutine run_vertex_fields(fx, CS, tv, h3, u3, v3, T3, S3, kappa, tke, kv, psurf2d)
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  type(Kappa_shear_CS),    pointer     :: CS    !< The kappa shear control structure
  type(thermo_var_ptrs),   intent(in)  :: tv    !< The thermodynamic state
  real, intent(in) :: h3(fx%G%isd:,fx%G%jsd:,:)  !< The layer thicknesses [H ~> m or kg m-2]
  real, intent(in) :: u3(fx%G%IsdB:,fx%G%jsd:,:) !< The zonal velocity [L T-1 ~> m s-1]
  real, intent(in) :: v3(fx%G%isd:,fx%G%JsdB:,:) !< The meridional velocity [L T-1 ~> m s-1]
  real, intent(in) :: T3(fx%G%isd:,fx%G%jsd:,:)  !< The temperature [C ~> degC]
  real, intent(in) :: S3(fx%G%isd:,fx%G%jsd:,:)  !< The salinity [S ~> ppt]
  real, allocatable,       intent(out) :: kappa(:,:,:) !< The diffusivity at tracer points [m2 s-1]
  real, allocatable,       intent(out) :: tke(:,:,:)   !< The turbulent kinetic energy at vertices [m2 s-2]
  real, allocatable,       intent(out) :: kv(:,:,:)    !< The viscosity at vertices [m2 s-1]
  real, optional, intent(in) :: psurf2d(fx%G%isd:,fx%G%jsd:) !< The surface pressure [R L2 T-2 ~> Pa]
  ! Local variables
  real, allocatable :: kap(:,:,:), tk3(:,:,:), kvi(:,:,:) ! Internal-unit results [various]
  real, pointer :: ps(:,:) ! The surface pressure [R L2 T-2 ~> Pa], or null
  integer :: nz

  nz = fx%GV%ke
  allocate(kap(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, nz+1), source=0.0)
  allocate(tk3(fx%G%IsdB:fx%G%IedB, fx%G%JsdB:fx%G%JedB, nz+1), source=0.0)
  allocate(kvi(fx%G%IsdB:fx%G%IedB, fx%G%JsdB:fx%G%JedB, nz+1), source=0.0)
  nullify(ps)
  if (present(psurf2d)) then
    allocate(ps(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed)) ; ps(:,:) = psurf2d(:,:)
  endif
  call Calc_kappa_shear_vertex(u3, v3, h3, T3, S3, tv, ps, kap, tk3, kvi, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, CS)
  allocate(kappa, mold=kap) ; allocate(tke, mold=tk3) ; allocate(kv, mold=kvi) ! These keep the bounds of the grid.
  kappa(:,:,:) = kap(:,:,:) * fx%GV%HZ_T_to_m2_s
  tke(:,:,:) = tk3(:,:,:) * (fx%US%Z_to_m**2 * fx%US%s_to_T**2)
  kv(:,:,:) = kvi(:,:,:) * fx%GV%HZ_T_to_m2_s
  if (associated(ps)) deallocate(ps)
end subroutine run_vertex_fields

!> Set layer thicknesses that vary between columns and between layers, in a way that is not symmetric,
!! h = hk (1 + 0.1 (i - isc) + 0.05 (j - jsc) k), on the whole data domain.
subroutine varying_thickness(fx, hk, h3)
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  real,                    intent(in)  :: hk(:) !< The reference layer thicknesses [H ~> m or kg m-2]
  real, allocatable,       intent(out) :: h3(:,:,:) !< The layer thicknesses [H ~> m or kg m-2]
  integer :: i, j, k

  allocate(h3(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, size(hk)))
  do k=1,size(hk) ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    h3(i,j,k) = hk(k) * (1.0 + 0.1*real(i-fx%G%isc) + 0.05*real((j-fx%G%jsc)*k))
  enddo ; enddo ; enddo
end subroutine varying_thickness

!> The kernel result for a column of nz layers in which layers that are thinner than the thickness that the drivers
!! treat as massless, dz_massless = 0.1 sqrt(kappa_0 dt), or that follow a massless layer, or that are within the
!! top CS%nkml layers, are merged with the layer above, with thickness-weighted averages of the velocities and
!! tracers, mapped back to the interfaces of the full column in MKS units.  An interface within a merged layer
!! takes the value that is interpolated linearly in thickness between the interfaces of the merged layer.
subroutine kernel_merged(fx, CS, tv, hk, uk, vk, Tk, Sk, f2, pres, kmks, tmks)
  type(test_fixture_type), intent(in)  :: fx    !< The model setup
  type(Kappa_shear_CS),    pointer     :: CS    !< The kappa shear control structure
  type(thermo_var_ptrs),   intent(in)  :: tv    !< The thermodynamic state
  real,                    intent(in)  :: hk(:) !< The layer thicknesses [H ~> m or kg m-2]
  real,                    intent(in)  :: uk(:) !< The zonal velocity [L T-1 ~> m s-1]
  real,                    intent(in)  :: vk(:) !< The meridional velocity [L T-1 ~> m s-1]
  real,                    intent(in)  :: Tk(:) !< The temperature [C ~> degC]
  real,                    intent(in)  :: Sk(:) !< The salinity [S ~> ppt]
  real,                    intent(in)  :: f2    !< The squared Coriolis parameter [T-2 ~> s-2]
  real,                    intent(in)  :: pres  !< The surface pressure [R L2 T-2 ~> Pa]
  real,                    intent(out) :: kmks(:) !< The diffusivity at the interfaces of the full column [m2 s-1]
  real,                    intent(out) :: tmks(:) !< The TKE at the interfaces of the full column [m2 s-2]
  real :: hc(size(hk)), uc(size(hk)), vc(size(hk)), Tc(size(hk)), Sc(size(hk)) ! The merged column [various]
  real :: kexp(size(hk)+1), texp(size(hk)+1), tlast(size(hk)+1) ! Kernel results [H Z T-1], [Z2 T-2], [Z2 T-2]
  real :: kf(size(hk)+1) ! The fractional position of an interface within a merged layer [nondim]
  real :: h_above        ! The thickness of the merged layer above an interface [H ~> m or kg m-2]
  real :: dz_massless    ! The thickness of a layer that is treated as massless [H ~> m or kg m-2]
  integer :: kc(size(hk)+1) ! The merged layer that contains each interface
  integer :: k, nz, nc

  nz = size(hk)
  dz_massless = 0.1*sqrt((fx%US%Z_to_m*fx%GV%m_to_H) * ((dt_s*fx%US%s_to_T) * CS%kappa_0))
  hc(:) = 0.0 ; uc(:) = 0.0 ; vc(:) = 0.0 ; Tc(:) = 0.0 ; Sc(:) = 0.0
  nc = 1
  do k=1,nz
    if ((k > CS%nkml) .and. (hc(nc) > 0.0) .and. (hk(k) > dz_massless)) nc = nc + 1
    kc(k) = nc
    hc(nc) = hc(nc) + hk(k)
    uc(nc) = uc(nc) + uk(k)*hk(k) ; vc(nc) = vc(nc) + vk(k)*hk(k)
    Tc(nc) = Tc(nc) + Tk(k)*hk(k) ; Sc(nc) = Sc(nc) + Sk(k)*hk(k)
  enddo
  kc(nz+1) = nc + 1
  do k=1,nc
    uc(k) = uc(k) / hc(k) ; vc(k) = vc(k) / hc(k) ; Tc(k) = Tc(k) / hc(k) ; Sc(k) = Sc(k) / hc(k)
  enddo
  kf(:) = 0.0 ; h_above = hk(1)
  do k=2,nz
    if (kc(k) > kc(k-1)) then
      h_above = hk(k)
    else
      kf(k) = h_above / hc(kc(k)) ; h_above = h_above + hk(k)
    endif
  enddo
  call kernel_column(fx, CS, tv, hc(1:nc), uc(1:nc), vc(1:nc), Tc(1:nc), Sc(1:nc), f2, pres, dt_s*fx%US%s_to_T, &
                     kexp(1:nc+1), texp(1:nc+1), tlast(1:nc+1))
  do k=1,nz+1
    if (kf(k) == 0.0) then
      kmks(k) = kexp(kc(k)) ; tmks(k) = texp(kc(k))
    else
      kmks(k) = (1.0-kf(k)) * kexp(kc(k)) + kf(k) * kexp(kc(k)+1)
      tmks(k) = (1.0-kf(k)) * texp(kc(k)) + kf(k) * texp(kc(k)+1)
    endif
  enddo
  kmks(:) = kmks(:) * fx%GV%HZ_T_to_m2_s
  tmks(:) = tmks(:) * (fx%US%Z_to_m**2 * fx%US%s_to_T**2)
end subroutine kernel_merged

!> The tracer-point driver merges a massless top layer into the layer below it, so that the interface between
!! them takes the surface value of 0, a layer that is thinner than the massless thickness of the driver
!! (0.1 sqrt(kappa_0 dt), about 9.5e-4 m here) into the layer above it, with interpolation of the diffusivity at
!! the interface within the merged layer, but not a thicker layer, and the top GV%nkml layers if
!! KAPPA_SHEAR_MERGE_ML is true.  The results are those of the kernel on the merged columns (kernel_merged).
subroutine test_driver_merging(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles [various]
  real, allocatable :: kexp(:), texp(:), kall(:), tall(:) ! The expected results [m2 s-1] and [m2 s-2]
  character(len=40) :: label ! The name of the case
  integer :: n, nz, i, j, nkml_save

  nz = 5 ; allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz), kexp(nz+1), texp(nz+1), kall(nz+1), tall(nz+1))
  do n=1,5
    if (n == 5) then
      call test_fixture_init(fx, "ks_driver_merge_"//to_string(n), ([character(len=60) :: eos_lines, &
                             'USE_JACKSON_PARAM = True', 'KAPPA_SHEAR_MERGE_ML = False']))
    else
      call test_fixture_init(fx, "ks_driver_merge_"//to_string(n), ([character(len=60) :: eos_lines, &
                             'USE_JACKSON_PARAM = True']))
    endif
    nkml_save = fx%GV%nkml
    if (n >= 4) fx%GV%nkml = 2 ! The shared vertical grid has no mixed layers, so two are set here.
    call set_up_state(fx, CS, EOS, tv, T3, S3)
    fx%GV%nkml = nkml_save
    call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
    select case (n)
      case (1) ; label = "massless top layer"
        hk(1) = 0.0 ; uk(1) = 7.0 * fx%US%m_s_to_L_T ; Tk(1) = 50.0 * fx%US%degC_to_C
      case (2) ; label = "thin layer 3 of 1e-4 m"
        hk(3) = 1.0e-4 * fx%GV%m_to_H ; uk(3) = 7.0 * fx%US%m_s_to_L_T
      case (3) ; label = "layer 3 of 3e-3 m"
        hk(3) = 3.0e-3 * fx%GV%m_to_H
      case (4) ; label = "two merged mixed layers"
        call check(error, CS%nkml, 2, more="KAPPA_SHEAR_MERGE_ML merges the GV%nkml mixed layers")
      case (5) ; label = "unmerged mixed layers"
        call check(error, CS%nkml, 1, more="KAPPA_SHEAR_MERGE_ML = False does not merge the mixed layers")
    end select
    call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call kernel_merged(fx, CS, tv, hk, uk, vk, Tk, Sk, f2_tracer(fx, i, j), 0.0, kexp, texp)
      call check_real_array(error, kappa(i,j,:), kexp, thr=1.0e-10*maxval(kexp), &
                            more=trim(label)//": diffusivity of column "//to_string(i)//","//to_string(j))
      call check_real_array(error, tke(i,j,:), texp, thr=1.0e-10*maxval(texp), &
                            more=trim(label)//": TKE of column "//to_string(i)//","//to_string(j))
    enddo ; enddo
    i = fx%G%isc ; j = fx%G%jsc
    call kernel_column(fx, CS, tv, hk, uk, vk, Tk, Sk, f2_tracer(fx, i, j), 0.0, dt_s*fx%US%s_to_T, kall, tall, texp)
    kall(:) = kall(:) * fx%GV%HZ_T_to_m2_s
    select case (n)
      case (1)
        call check_real(error, kappa(i,j,2), 0.0, thr=0.0, &
                        more="the interface below a massless top layer takes the surface value")
      case (2)
        call check(error, abs(kappa(i,j,3) - kappa(i,j,4)) < 1.0e-4*kappa(i,j,4), .true., &
                   more="the interface above a thin layer is interpolated almost to the one below it")
      case (3, 5)
        call check_real_array(error, kappa(i,j,:), kall, thr=1.0e-10*maxval(kall), &
                              more=trim(label)//": no layers are merged")
      case (4)
        call check_real(error, kappa(i,j,2), 0.5*kappa(i,j,3), thr=1.0e-10*kappa(i,j,3), &
                        more="the interface between the merged mixed layers is half way to the one below")
    end select
    deallocate(CS) ; call test_fixture_end(fx)
  enddo
end subroutine test_driver_merging

!> With a compressible equation of state (WRIGHT_FULL) the surface pressure changes the thermal expansion, and so
!! the stratification and the diffusivity, by several percent for a pressure of 2e7 Pa.  The tracer-point driver
!! passes the surface pressure of each column to the kernel, so that each column matches the kernel with that
!! pressure, and the diffusivity differs from that without the pressure.
subroutine test_driver_psurf_eos(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results without a surface pressure [various]
  real, allocatable :: k_ps(:,:,:), t_ps(:,:,:), kv_ps(:,:,:) ! Results with a surface pressure [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles [various]
  real :: ps ! The surface pressure [R L2 T-2 ~> Pa]
  real :: dev ! The largest fractional change in the diffusivity [nondim]
  integer :: nz, i, j

  call test_fixture_init(fx, "ks_driver_psurf_eos", [character(len=60) :: 'EQN_OF_STATE = "WRIGHT_FULL"', &
                         'USE_JACKSON_PARAM = True'])
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  ps = 2.0e7 * fx%US%Pa_to_RL2_T2
  call check_driver_vs_kernel(error, fx, CS, tv, hk, uk, vk, Tk, Sk, "WRIGHT_FULL with a surface pressure", psurf=ps)
  call check_driver_vs_kernel(error, fx, CS, tv, hk, uk, vk, Tk, Sk, "WRIGHT_FULL without a surface pressure")
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  call run_tracer_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, k_ps, t_ps, kv_ps, psurf=ps)
  i = fx%G%isc ; j = fx%G%jsc
  dev = maxval(abs(k_ps(i,j,2:nz) - kappa(i,j,2:nz)) / kappa(i,j,2:nz))
  call check(error, dev > 0.01, .true., &
             more="the surface pressure changes the diffusivity with WRIGHT_FULL, by "//to_string(dev))
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_driver_psurf_eos

!> At a coastal vertex the surface pressure is the mean of the pressures of the ocean cells around it, or, with
!! KAPPA_SHEAR_VERTEX_PSURF_BUG, the mean of all four cells, including land, which matters with a compressible
!! equation of state.  The land block has a surface pressure of 0 and the ocean 2e7 Pa.  The coastal vertex
!! (is+1,js+1) has three ocean cells, and with horizontally uniform profiles its column is the uniform column,
!! so it matches the kernel with a pressure of 2e7 Pa, or 1.5e7 Pa with the bug, while an interior vertex
!! matches the kernel with 2e7 Pa either way.
subroutine test_vertex_psurf_coast(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles [various]
  real, allocatable :: h3(:,:,:), u3(:,:,:), v3(:,:,:), Tf(:,:,:), Sf(:,:,:) ! The 3-d state [various]
  real, allocatable :: ps(:,:) ! The surface pressure [R L2 T-2 ~> Pa]
  real, allocatable :: mT(:,:), mCu(:,:), mCv(:,:), mBu(:,:) ! The saved masks [nondim]
  real, allocatable :: kexp(:), texp(:), kbug(:) ! Expected values [m2 s-1] and [m2 s-2]
  real :: p_ocean ! The surface pressure over the ocean [R L2 T-2 ~> Pa]
  character(len=60) :: flag(2) ! The setting of the bug flag
  logical, allocatable :: keep(:) ! True for layers with mass
  integer :: nz, is, js, n, k

  flag = [character(len=60) :: 'KAPPA_SHEAR_VERTEX_PSURF_BUG = False', 'KAPPA_SHEAR_VERTEX_PSURF_BUG = True']
  do n=1,2
    call test_fixture_init(fx, "ks_vertex_psurf_"//to_string(n), [character(len=60) :: &
                           'EQN_OF_STATE = "WRIGHT_FULL"', 'USE_JACKSON_PARAM = True', 'VERTEX_SHEAR = True', flag(n)])
    call set_up_state(fx, CS, EOS, tv, T3, S3)
    is = fx%G%isc ; js = fx%G%jsc ; nz = fx%GV%ke
    if (n == 1) allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz), kexp(nz+1), texp(nz+1), kbug(nz+1), keep(nz))
    keep(:) = .true.
    call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
    call spread_profile(fx, hk, h3) ; call spread_profile(fx, Tk, Tf) ; call spread_profile(fx, Sk, Sf)
    allocate(u3(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, nz), v3(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nz))
    do k=1,nz ; u3(:,:,k) = uk(k) ; v3(:,:,k) = uk(k) ; enddo
    call set_land_block(fx%G, mT, mCu, mCv, mBu)
    p_ocean = 2.0e7 * fx%US%Pa_to_RL2_T2
    allocate(ps(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed)) ; ps(:,:) = p_ocean
    ps(is:is+1,js:js+1) = 0.0
    call run_vertex_fields(fx, CS, tv, h3, u3, v3, Tf, Sf, kappa, tke, kv, psurf2d=ps)
    call kernel_mapped(fx, CS, tv, hk, uk, uk, Tk, Sk, keep, fx%G%Coriolis2Bu(is+1,js+1), p_ocean, kexp, texp)
    call kernel_mapped(fx, CS, tv, hk, uk, uk, Tk, Sk, keep, fx%G%Coriolis2Bu(is+1,js+1), 0.75*p_ocean, kbug, texp)
    call check(error, maxval(abs(kbug(2:nz) - kexp(2:nz)) / kexp(2:nz)) > 1.0e-3, .true., &
               more="the land pressure changes the coastal vertex enough to be detected")
    if (n == 2) kexp(:) = kbug(:)
    call check_real_array(error, kv(is+1,js+1,:), kexp, thr=1.0e-10*maxval(kexp), &
                          more="coastal vertex surface pressure, "//trim(flag(n)))
    call kernel_mapped(fx, CS, tv, hk, uk, uk, Tk, Sk, keep, fx%G%Coriolis2Bu(is+2,js+1), p_ocean, kexp, texp)
    call check_real_array(error, kv(is+2,js+1,:), kexp, thr=1.0e-10*maxval(kexp), &
                          more="ocean vertex surface pressure, "//trim(flag(n)))
    deallocate(CS, u3, v3, ps)
    fx%G%mask2dT(:,:) = mT(:,:) ; fx%G%mask2dCu(:,:) = mCu(:,:) ; fx%G%mask2dCv(:,:) = mCv(:,:)
    fx%G%mask2dBu(:,:) = mBu(:,:)
    call test_fixture_end(fx)
  enddo
end subroutine test_vertex_psurf_coast

!> With a Prandtl number of 2.5 the vertex viscosity is 2.5 times the kernel diffusivity, while the diffusivity
!! at tracer points is the mean of the vertex diffusivities, not of the viscosities.
subroutine test_vertex_prandtl(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles [various]
  real, allocatable :: kexp(:), texp(:), kmean(:) ! Kernel results and their mean [m2 s-1], [m2 s-2]
  logical, allocatable :: keep(:) ! True for layers with mass
  integer :: nz, i, j, I0, J0, a

  call test_fixture_init(fx, "ks_vertex_prandtl", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                   'VERTEX_SHEAR = True', 'PRANDTL_TURB = 2.5']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz), kexp(nz+1), texp(nz+1), kmean(nz+1), keep(nz))
  keep(:) = .true.
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  call run_vertex_driver(fx, CS, tv, hk, uk, vk, Tk, Sk, kappa, tke, kv)
  do J0=fx%G%jsc,fx%G%jec-1 ; do I0=fx%G%isc,fx%G%iec
    call kernel_mapped(fx, CS, tv, hk, uk, vk, Tk, Sk, keep, fx%G%Coriolis2Bu(I0,J0), 0.0, kexp, texp)
    call check_real_array(error, kv(I0,J0,:), 2.5*kexp, thr=1.0e-12*maxval(2.5*kexp), &
                          more="vertex viscosity is 2.5 times the kernel diffusivity")
  enddo ; enddo
  do j=fx%G%jsc+1,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
    kmean(:) = 0.0
    do a=1,4
      I0 = i - 1 + mod(a-1, 2) ; J0 = j - 1 + (a-1)/2
      call kernel_mapped(fx, CS, tv, hk, uk, vk, Tk, Sk, keep, fx%G%Coriolis2Bu(I0,J0), 0.0, kexp, texp)
      kmean(:) = kmean(:) + 0.25*kexp(:)
    enddo
    kmean(1) = 0.0 ; kmean(nz+1) = 0.0
    call check_real_array(error, kappa(i,j,:), kmean, thr=1.0e-12*maxval(kmean), &
                          more="tracer-point diffusivity is the mean vertex diffusivity with a Prandtl number of 2.5")
  enddo ; enddo
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_vertex_prandtl

!> With velocities, temperatures and thicknesses that vary between columns, each vertex column is made from the
!! thickness-weighted means of the two velocities on its faces in each direction (with the thicknesses at the
!! faces), and of the tracers in the four cells around it, and the mean thicknesses of those cells.  The vertex
!! viscosities are those of the kernel on that column, and they differ between vertices.
subroutine test_vertex_horizontal_variation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The reference profiles [various]
  real, allocatable :: h3(:,:,:), u3(:,:,:), v3(:,:,:), Tf(:,:,:), Sf(:,:,:) ! The 3-d state [various]
  real, allocatable :: hc(:), uc(:), vc(:), Tc(:), Sc(:) ! The expected vertex column [various]
  real, allocatable :: kexp(:), texp(:), kmean(:) ! Kernel results [m2 s-1], [m2 s-2]
  logical, allocatable :: keep(:) ! True for layers with mass
  real :: hu1, hu2, hv1, hv2 ! Thicknesses at the faces next to a vertex [H ~> m or kg m-2]
  real :: hsum ! The total thickness of the four cells around a vertex [H ~> m or kg m-2]
  integer :: nz, i, j, k, I0, J0

  call test_fixture_init(fx, "ks_vertex_hvar", ([character(len=60) :: eos_lines, 'USE_JACKSON_PARAM = True', &
                                                'VERTEX_SHEAR = True']))
  call set_up_state(fx, CS, EOS, tv, T3, S3)
  nz = fx%GV%ke
  allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz), hc(nz), uc(nz), vc(nz), Tc(nz), Sc(nz))
  allocate(kexp(nz+1), texp(nz+1), kmean(nz+1), keep(nz))
  keep(:) = .true.
  call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
  call varying_thickness(fx, hk, h3)
  call spread_profile(fx, Sk, Sf) ; call spread_profile(fx, Tk, Tf)
  allocate(u3(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, nz), v3(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nz))
  do k=1,nz
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
      u3(i,j,k) = uk(k) * (1.0 + 0.1*real(j-fx%G%jsc))
    enddo ; enddo
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      v3(i,j,k) = 0.5 * uk(k) * (1.0 + 0.1*real(i-fx%G%isc))
    enddo ; enddo
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      Tf(i,j,k) = Tk(k) * (1.0 + 0.02*real((i-fx%G%isc) + 2*(j-fx%G%jsc)))
    enddo ; enddo
  enddo
  call run_vertex_fields(fx, CS, tv, h3, u3, v3, Tf, Sf, kappa, tke, kv)
  ! The vertices (I,J) with J = jsc..jec-1 are surrounded by ocean; the domain is reentrant in x.
  do J0=fx%G%jsc,fx%G%jec-1 ; do I0=fx%G%isc,fx%G%iec
    i = I0 ; j = J0
    do k=1,nz
      hu1 = 0.5*(h3(i,j,k) + h3(i+1,j,k)) ; hu2 = 0.5*(h3(i,j+1,k) + h3(i+1,j+1,k))
      hv1 = 0.5*(h3(i,j,k) + h3(i,j+1,k)) ; hv2 = 0.5*(h3(i+1,j,k) + h3(i+1,j+1,k))
      uc(k) = (u3(I0,j,k)*hu1 + u3(I0,j+1,k)*hu2) / (hu1 + hu2)
      vc(k) = (v3(i,J0,k)*hv1 + v3(i+1,J0,k)*hv2) / (hv1 + hv2)
      hsum = (h3(i,j,k) + h3(i+1,j+1,k)) + (h3(i+1,j,k) + h3(i,j+1,k))
      Tc(k) = ((h3(i,j,k)*Tf(i,j,k) + h3(i+1,j+1,k)*Tf(i+1,j+1,k)) + &
               (h3(i+1,j,k)*Tf(i+1,j,k) + h3(i,j+1,k)*Tf(i,j+1,k))) / hsum
      Sc(k) = Sk(k)
      hc(k) = 0.25 * hsum
    enddo
    call kernel_mapped(fx, CS, tv, hc, uc, vc, Tc, Sc, keep, fx%G%Coriolis2Bu(I0,J0), 0.0, kexp, texp)
    call check_real_array(error, kv(I0,J0,:), kexp, thr=1.0e-10*maxval(kexp), &
                          more="vertex viscosity from averaged fields at "//to_string(I0)//","//to_string(J0))
    call check_real_array(error, tke(I0,J0,:), texp, thr=1.0e-10*maxval(texp), &
                          more="vertex TKE from averaged fields at "//to_string(I0)//","//to_string(J0))
  enddo ; enddo
  ! The test is only meaningful if the vertex columns differ.
  call check(error, abs(kv(fx%G%isc,fx%G%jsc,3) - kv(fx%G%isc+1,fx%G%jsc+1,3)) > 0.01*kv(fx%G%isc,fx%G%jsc,3), &
             .true., more="the vertex viscosities vary horizontally")
  ! The tracer-point diffusivity is the arithmetic mean of the four vertex values.
  do j=fx%G%jsc+1,fx%G%jec-1 ; do i=fx%G%isc,fx%G%iec
    kmean(:) = 0.25 * ((kv(i-1,j-1,:) + kv(i,j,:)) + (kv(i-1,j,:) + kv(i,j-1,:)))
    kmean(1) = 0.0 ; kmean(nz+1) = 0.0
    call check_real_array(error, kappa(i,j,:), kmean, thr=1.0e-12*maxval(kmean), &
                          more="tracer-point mean of varying vertex values at "//to_string(i)//","//to_string(j))
  enddo ; enddo
  deallocate(CS) ; call test_fixture_end(fx)
end subroutine test_vertex_horizontal_variation

!> The expected diffusivity at the tracer point (i,j) and interface K from the vertex diffusivities kvert [m2 s-1]
!! and the vertex thicknesses hv [H ~> m or kg m-2], with the averaging options of the control structure.
real function expected_tracer_mean(fx, CS, kvert, hv, i, j, K, kd_min)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(Kappa_shear_CS),    pointer    :: CS !< The kappa shear control structure
  real, intent(in) :: kvert(fx%G%IsdB:,fx%G%JsdB:,:) !< The vertex diffusivities [m2 s-1]
  real, intent(in) :: hv(fx%G%IsdB:,fx%G%JsdB:,:) !< The vertex thicknesses [H ~> m or kg m-2]
  integer, intent(in) :: i !< The i-index of the tracer point
  integer, intent(in) :: j !< The j-index of the tracer point
  integer, intent(in) :: K !< The interface index
  real,    intent(in) :: kd_min !< The floor on the vertex diffusivities in a geometric mean [m2 s-1]
  real :: kc(4) ! The diffusivities at the SW, NE, NW and SE vertices [m2 s-1]
  real :: wt(4) ! The thicknesses at the SW, NE, NW and SE vertices around the interface [H ~> m or kg m-2]
  integer :: Iv(4), Jv(4), a

  Iv = [i-1, i, i-1, i] ; Jv = [j-1, j, j, j-1]
  do a=1,4
    kc(a) = kvert(Iv(a),Jv(a),K)
    wt(a) = 0.5 * (hv(Iv(a),Jv(a),K) + hv(Iv(a),Jv(a),K-1))
  enddo
  if (CS%VS_ThicknessMean .and. CS%VS_GeometricMean) then
    if (sum(wt) > 0.0) then
      expected_tracer_mean = product(max(kc, kd_min)**(wt / sum(wt)))
    else
      expected_tracer_mean = product(max(kc, kd_min))**0.25
    endif
  elseif (CS%VS_ThicknessMean) then
    expected_tracer_mean = sum(kc * wt) / sum(wt)
  elseif (CS%VS_GeometricMean) then
    expected_tracer_mean = product(max(kc, kd_min))**0.25
  else
    expected_tracer_mean = 0.25 * sum(kc)
  endif
  expected_tracer_mean = fx%G%mask2dT(i,j) * expected_tracer_mean
end function expected_tracer_mean

!> Check the tracer-point diffusivities with one or two averaging options near the land block, where the four
!! vertices around a cell have very different diffusivities, and with thicknesses that vary between columns.
!! The vertex (is+1,js-1), between the block and the southern wall, has no open face, so its diffusivity is 0,
!! and the ocean cell (is+2,js) averages it with three nonzero vertices, so that the floor of the geometric mean
!! binds there and the four means differ greatly.  The vertex thicknesses are the masked means of the
!! thicknesses of the cells around them.
subroutine check_coast_means(error, thickness_mean)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  logical, intent(in) :: thickness_mean !< If true, check the thickness-weighted means
  type(test_fixture_type) :: fx ! The model setup
  type(Kappa_shear_CS), pointer :: CS ! The kappa shear control structure
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable, target :: T3(:,:,:), S3(:,:,:) ! Temperature and salinity that tv points to [various]
  real, allocatable :: kappa(:,:,:), tke(:,:,:), kv(:,:,:) ! Results [various]
  real, allocatable :: hk(:), uk(:), vk(:), Tk(:), Sk(:) ! The profiles [various]
  real, allocatable :: h3(:,:,:), u3(:,:,:), v3(:,:,:), Tf(:,:,:), Sf(:,:,:) ! The 3-d state [various]
  real, allocatable :: hv(:,:,:) ! The vertex thicknesses [H ~> m or kg m-2]
  real, allocatable :: mT(:,:), mCu(:,:), mCv(:,:), mBu(:,:) ! The saved masks [nondim]
  real, parameter :: kd_min = 1.0e-6 ! The floor on vertex diffusivities in the geometric mean [m2 s-1]
  real :: kexp ! The expected diffusivity [m2 s-1]
  real :: msum ! The number of ocean cells around a vertex [nondim]
  character(len=60) :: opts(4,2) ! The averaging options of each case
  character(len=20) :: names(4) ! The case names
  integer :: n, n0, nz, i, j, k, is, js, I0, J0

  opts(:,1) = [character(len=60) :: 'VERTEX_SHEAR_THICKNESS_MEAN = False', 'VERTEX_SHEAR_THICKNESS_MEAN = False', &
                                    'VERTEX_SHEAR_THICKNESS_MEAN = True', 'VERTEX_SHEAR_THICKNESS_MEAN = True']
  opts(:,2) = [character(len=60) :: 'VERTEX_SHEAR_GEOMETRIC_MEAN = False', 'VERTEX_SHEAR_GEOMETRIC_MEAN = True', &
                                    'VERTEX_SHEAR_GEOMETRIC_MEAN = False', 'VERTEX_SHEAR_GEOMETRIC_MEAN = True']
  names = [character(len=20) :: 'arithmetic', 'geometric', 'thickness weighted', 'thickness geometric']
  n0 = 1 ; if (thickness_mean) n0 = 3
  do n=n0,n0+1
    call test_fixture_init(fx, "ks_vertex_coast_mean_"//to_string(n), ([character(len=60) :: eos_lines, &
        'USE_JACKSON_PARAM = True', 'VERTEX_SHEAR = True', opts(n,1), opts(n,2), &
        'VERTEX_SHEAR_GEOMETRIC_MEAN_KDMIN = 1.0e-6']))
    call set_up_state(fx, CS, EOS, tv, T3, S3)
    is = fx%G%isc ; js = fx%G%jsc ; nz = fx%GV%ke
    if (n == n0) allocate(hk(nz), uk(nz), vk(nz), Tk(nz), Sk(nz))
    call set_profile(fx, 10.0, 0.02, 0.05 * 0.02**2, hk, uk, vk, Tk, Sk)
    call varying_thickness(fx, hk, h3)
    call spread_profile(fx, Tk, Tf) ; call spread_profile(fx, Sk, Sf)
    allocate(u3(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed, nz), v3(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB, nz))
    do k=1,nz ; u3(:,:,k) = uk(k) ; v3(:,:,k) = uk(k) ; enddo
    call set_land_block(fx%G, mT, mCu, mCv, mBu)
    call run_vertex_fields(fx, CS, tv, h3, u3, v3, Tf, Sf, kappa, tke, kv)
    allocate(hv(fx%G%IsdB:fx%G%IedB, fx%G%JsdB:fx%G%JedB, nz), source=0.0)
    do k=1,nz ; do J0=fx%G%jsc-1,fx%G%jec ; do I0=fx%G%isc-1,fx%G%iec
      msum = (fx%G%mask2dT(I0,J0) + fx%G%mask2dT(I0+1,J0+1)) + (fx%G%mask2dT(I0+1,J0) + fx%G%mask2dT(I0,J0+1))
      if (msum > 0.0) hv(I0,J0,k) = ((fx%G%mask2dT(I0,J0)*h3(I0,J0,k) + fx%G%mask2dT(I0+1,J0+1)*h3(I0+1,J0+1,k)) + &
                         (fx%G%mask2dT(I0+1,J0)*h3(I0+1,J0,k) + fx%G%mask2dT(I0,J0+1)*h3(I0,J0+1,k))) / msum
    enddo ; enddo ; enddo
    ! The test is only meaningful if the vertices around the cell (is+2,js) differ greatly.
    call check_real_array(error, kv(is+1,js-1,:), spread(0.0, 1, nz+1), thr=0.0, &
                          more="the vertex between the land block and the wall has no diffusivity")
    call check(error, all(kv(is+2,js,2:nz) > 0.01), .true., more="the ocean vertex next to the coast mixes")
    call check(error, abs(kv(is+2,js,3) - kv(is+1,js,3)) > 1.0e-3*kv(is+2,js,3), .true., &
               more="the vertices on either side of a coastal cell differ")
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec ; do K=2,nz
      kexp = expected_tracer_mean(fx, CS, kv, hv, i, j, K, kd_min)
      call check_real(error, kappa(i,j,K), kexp, thr=1.0e-10*max(kexp, 1.0e-20), more=trim(names(n))// &
                      ": tracer-point diffusivity at "//to_string(i)//","//to_string(j)//",K="//to_string(K))
    enddo ; enddo ; enddo
    if (CS%VS_GeometricMean) then
      call check(error, kappa(is+2,js,3) < 0.5*0.25*(kv(is+2,js,3) + kv(is+1,js,3) + kv(is+2,js-1,3)), .true., &
                 more=trim(names(n))//": the floor binds in the geometric mean next to the coast")
    endif
    deallocate(CS, u3, v3, hv)
    fx%G%mask2dT(:,:) = mT(:,:) ; fx%G%mask2dCu(:,:) = mCu(:,:) ; fx%G%mask2dCv(:,:) = mCv(:,:)
    fx%G%mask2dBu(:,:) = mBu(:,:)
    call test_fixture_end(fx)
  enddo
end subroutine check_coast_means

!> The arithmetic and geometric means of the vertex diffusivities at tracer points next to a coast
subroutine test_vertex_coast_means(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_coast_means(error, .false.)
end subroutine test_vertex_coast_means

!> The thickness-weighted arithmetic and geometric means of the vertex diffusivities at tracer points next to a
!! coast.  These use VERTEX_SHEAR_THICKNESS_MEAN, so they run into #139 (see collect_thickness_mean_tests).
subroutine test_vertex_coast_thickness_means(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_coast_means(error, .true.)
end subroutine test_vertex_coast_thickness_means

end module MOM_kappa_shear_driver_tests
