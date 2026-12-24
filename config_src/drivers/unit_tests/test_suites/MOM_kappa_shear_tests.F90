! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the single-column kernels of the Jackson, Hallberg and Legg (2008) shear-driven mixing
!! parameterization: the implicit projection of the column state, the iterative solver for the
!! diffusivity and turbulent kinetic energy, and the time-stepping loop that drives them.
!!
!! The tests use a Boussinesq vertical grid with thicknesses in m, no unit rescaling, a reference
!! density of 1000 kg m-3, g = 9.8 m s-2 and a linear equation of state, rho = 1000 - 0.2 T + 0.8 S, so that
!! the buoyancy derivative with temperature is dbuoy_dT = 0.2*9.8/1000 = 1.96e-3 m s-2 degC-1 and N2 is
!! hand-calculable.  The control structure is filled with the documented default parameter values.
module MOM_kappa_shear_tests

use MOM_kappa_shear, only : Kappa_shear_CS, kappa_shear_column, calculate_projected_state, find_kappa_tke
use MOM_EOS, only : EOS_type, EOS_manual_init, EOS_LINEAR
use MOM_unit_scaling, only : unit_scale_type, unit_no_scaling_init, unit_scaling_end
use MOM_variables, only : thermo_var_ptrs
use MOM_verticalGrid, only : verticalGrid_type
use testdrive, only : error_type, new_unittest, to_string, unittest_type
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail
use, intrinsic :: ieee_arithmetic, only : ieee_is_finite

implicit none ; private

public :: collect_tests, collect_mean_tests

real, parameter :: g_earth = 9.8 !< The gravitational acceleration [m s-2]
real, parameter :: rho0 = 1000.0 !< The Boussinesq reference density [kg m-3]
real, parameter :: dbuoy_dT = 1.96e-3 !< The buoyancy change with temperature, g*0.2/rho0 [m s-2 degC-1]
real, parameter :: dbuoy_dS = -7.84e-3 !< The buoyancy change with salinity, -g*0.8/rho0 [m s-2 ppt-1]
real, parameter :: f2_test = 1.0e-8 !< A squared Coriolis parameter used for the tests [s-2]

contains

!> Collect the kappa-shear tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("projected state with dt=0 gives the initial N2 and S2", test_project_dt0), &
    new_unittest("projected state leaves a uniform column alone", test_project_uniform), &
    new_unittest("projected state of two layers matches the closed form", test_project_two_layer), &
    new_unittest("projected state conserves heat and salt and creates no extrema", test_project_conservation), &
    new_unittest("projected state with huge diffusivity homogenizes the column", test_project_homogenize), &
    new_unittest("projected state limited to a range matches the full column", test_project_range), &
    new_unittest("projected state removes velocities below the underflow threshold", test_project_underflow), &
    new_unittest("find_kappa_tke returns zero without a source", test_fkt_no_source), &
    new_unittest("find_kappa_tke source term as a function of Ri", test_fkt_source_formula), &
    new_unittest("find_kappa_tke gives bounded positive kappa in a sheared column", test_fkt_sheared), &
    new_unittest("find_kappa_tke result is a fixed point within kappa_tol_err", test_fkt_fixed_point), &
    new_unittest("find_kappa_tke dKdQ iteration bug flag", test_fkt_iter_bug), &
    new_unittest("kappa_shear_column with no shear and stable stratification", test_column_no_shear), &
    new_unittest("kappa_shear_column initial N2 and S2 of a linear profile", test_column_initial_n2_s2), &
    new_unittest("kappa_shear_column mixes for low Ri and not for high Ri", test_column_ri_regimes), &
    new_unittest("kappa_shear_column kappa is monotone in shear and N2", test_column_monotone), &
    new_unittest("kappa_shear_column is unchanged by reversing the velocity", test_column_velocity_sign), &
    new_unittest("kappa_shear_column is Galilean invariant without background diffusion", test_column_galilean), &
    new_unittest("kappa_shear_column vertical flip symmetry", test_column_flip), &
    new_unittest("kappa_shear_column outputs are finite and non-negative", test_column_finite), &
    new_unittest("kappa_shear_column with very thin layers", test_column_thin_layers), &
    new_unittest("kappa_shear_column iteration controls", test_column_iteration_controls), &
    new_unittest("kappa_shear_column grows with the boundary length rescaling", test_column_lz_rescale), &
    new_unittest("projected state of two layers with a no-slip bottom", test_project_two_layer_noslip), &
    new_unittest("find_kappa_tke solution satisfies the discrete kappa and TKE equations", test_fkt_residuals), &
    new_unittest("kappa_shear_column one iteration is the predictor-corrector average", test_column_one_iteration), &
    new_unittest("kappa_shear_column reference values", test_column_reference), &
    new_unittest("kappa_shear_column background diffusion with a no-slip bottom", test_column_background), &
    new_unittest("kappa_shear_column with a single layer", test_column_single_layer), &
    new_unittest("kappa_shear_column in non-Boussinesq mode", test_column_nonbous), &
    new_unittest("kappa_shear_column is invariant under dimensional rescaling", test_column_rescaled), &
    new_unittest("kappa_shear_column long-step reference values with a shear layer", test_column_reference_long), &
    new_unittest("kappa_shear_column with the restrictive check converges to a small-step solution", &
                 test_column_restrictive_check) ]
end subroutine collect_tests

!> Collect the tests of the time-averaged N2 and S2 that kappa_shear_column returns for the diagnostics.  These
!! fail on purpose, because of a bug that is described in #285, so they are run by a separate driver.
subroutine collect_mean_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("kappa_shear_column N2_mean and S2_mean without shear mixing", test_column_mean_no_mixing) ]
end subroutine collect_mean_tests

!> Fill a control structure with the default values of the run-time parameters of MOM_kappa_shear.
subroutine set_default_CS(CS)
  type(Kappa_shear_CS), intent(out) :: CS !< The kappa shear control structure

  CS%RiNo_crit = 0.25 ; CS%Shearmix_rate = 0.089 ; CS%FRi_curvature = -0.97
  CS%C_N = 0.24 ; CS%C_S = 0.14 ; CS%lambda = 0.82 ; CS%lambda2_N_S = 0.0 ; CS%lz_rescale = 1.0
  CS%TKE_bg = 0.0 ; CS%kappa_0 = 1.0e-7 ; CS%kappa_seed = 1.0
  CS%kappa_trunc = 0.01 * CS%kappa_0 ! The default is 1% of KD_KAPPA_SHEAR_0.
  CS%kappa_tol_err = 0.1 ; CS%Prandtl_turb = 1.0 ; CS%nkml = 1
  CS%max_RiNo_it = 50 ; CS%max_KS_it = 13
  CS%dKdQ_iteration_bug = .false. ; CS%eliminate_massless = .true.
  CS%vel_underflow = 0.0 ; CS%kappa_src_max_chg = 10.0
  CS%restrictive_tolerance_check = .false.
end subroutine set_default_CS

!> Set up the vertical grid, unit scaling and equation of state for a column of nz layers.
subroutine set_up_fixtures(nz, GV, US, EOS)
  integer,                 intent(in)  :: nz  !< The number of layers
  type(verticalGrid_type), intent(out) :: GV  !< The vertical grid, which is Boussinesq with H in m
  type(unit_scale_type),   pointer     :: US  !< The unit scaling, with no rescaling
  type(EOS_type),          intent(out) :: EOS !< A linear equation of state

  GV%ke = nz
  GV%g_Earth = g_earth ; GV%g_Earth_Z_T2 = g_earth ; GV%Rho0 = rho0 ; GV%g_Earth_rho_Bous = g_earth / rho0
  GV%Boussinesq = .true. ; GV%semi_Boussinesq = .true.
  GV%H_to_Z = 1.0 ; GV%H_to_RZ = rho0
  nullify(US)
  call unit_no_scaling_init(US)
  call EOS_manual_init(EOS, form_of_EOS=EOS_LINEAR, Rho_T0_S0=1000., dRho_dT=-0.2, dRho_dS=0.8, dRho_dp=0.0)
end subroutine set_up_fixtures

!> Run kappa_shear_column on a column with layer thicknesses h and the given layer-mean properties.
!! The thicknesses are the same in thickness and height units.
subroutine solve_column(nz, h, u, v, T, S, dt, CS, kappa_avg, tke_avg, tke, N2_init, S2_init, N2_mean, S2_mean)
  integer, intent(in) :: nz !< The number of layers
  real,    intent(in) :: h(nz) !< The layer thicknesses [m]
  real,    intent(in) :: u(nz) !< The zonal velocity [m s-1]
  real,    intent(in) :: v(nz) !< The meridional velocity [m s-1]
  real,    intent(in) :: T(nz) !< The temperature [degC]
  real,    intent(in) :: S(nz) !< The salinity [ppt]
  real,    intent(in) :: dt    !< The time step [s]
  type(Kappa_shear_CS), pointer :: CS !< The kappa shear control structure
  real, intent(out) :: kappa_avg(nz+1) !< The time-averaged diffusivity [m2 s-1]
  real, intent(out) :: tke_avg(nz+1) !< The time-averaged turbulent kinetic energy [m2 s-2]
  real, intent(out) :: tke(nz+1) !< The latest estimate of turbulent kinetic energy [m2 s-2]
  real, intent(out) :: N2_init(nz+1) !< The initial buoyancy frequency squared [s-2]
  real, intent(out) :: S2_init(nz+1) !< The initial squared shear [s-2]
  real, intent(out) :: N2_mean(nz+1) !< The time-averaged buoyancy frequency squared [s-2]
  real, intent(out) :: S2_mean(nz+1) !< The time-averaged squared shear [s-2]
  ! Local variables
  type(verticalGrid_type) :: GV ! The vertical grid
  type(unit_scale_type), pointer :: US ! The unit scaling
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, target :: T3d(1,1,nz) ! Temperature in the form that tv expects [degC]
  real :: kappa(nz+1) ! The first guess at diffusivity, which is the seed value [m2 s-1]

  call set_up_fixtures(nz, GV, US, EOS)
  T3d(1,1,:) = T(:)
  tv%T => T3d ; tv%eqn_of_state => EOS
  kappa(:) = CS%kappa_seed
  call kappa_shear_column(kappa, tke, dt, nz, f2_test, 0.0, h, h, u*h, v*h, T*h, S*h, kappa_avg, tke_avg, &
                          N2_init, S2_init, N2_mean, S2_mean, tv, CS, GV, US)
  call unit_scaling_end(US)
end subroutine solve_column

!> Set up a column of nz layers of equal thickness dz with a uniform shear in the zonal velocity, du/dz = shear
!! [s-1] with u = 0 at the surface, and a uniform stratification with a squared buoyancy frequency N2 [s-2].
subroutine linear_column(nz, dz, shear, N2, h, u, v, T, S)
  integer, intent(in)  :: nz    !< The number of layers
  real,    intent(in)  :: dz    !< The layer thickness [m]
  real,    intent(in)  :: shear !< The vertical shear of the zonal velocity [s-1]
  real,    intent(in)  :: N2    !< The squared buoyancy frequency [s-2]
  real,    intent(out) :: h(nz) !< The layer thicknesses [m]
  real,    intent(out) :: u(nz) !< The zonal velocity [m s-1]
  real,    intent(out) :: v(nz) !< The meridional velocity [m s-1]
  real,    intent(out) :: T(nz) !< The temperature [degC]
  real,    intent(out) :: S(nz) !< The salinity [ppt]
  integer :: k

  do k=1,nz
    h(k) = dz
    u(k) = shear * ((real(k) - 0.5) * dz)
    ! Buoyancy increases downward by N2 per meter, and only temperature changes.
    T(k) = 20.0 - (N2 / dbuoy_dT) * ((real(k) - 0.5) * dz)
  enddo
  v(:) = 0.0 ; S(:) = 35.0
end subroutine linear_column

!> Check that every element of a vector is finite and not negative.
subroutine check_nonnegative_finite(error, x, label)
  type(error_type), allocatable, intent(inout) :: error !< Failure, if any
  real,             intent(in) :: x(:)  !< The values being tested [A]
  character(len=*), intent(in) :: label !< Context added to any failure message
  integer :: n

  do n=1,size(x)
    if (.not.ieee_is_finite(x(n))) then
      call fail(error, label//": element "//to_string(n)//" is not finite", to_string(x(n)))
      return
    elseif (x(n) < 0.0) then
      call fail(error, label//": element "//to_string(n)//" is negative", to_string(x(n)))
      return
    endif
  enddo
end subroutine check_nonnegative_finite

!> With dt = 0 the state is unchanged, and N2 and S2 are the finite differences at interfaces, with N2 not
!! negative and both zero at the top and bottom.
subroutine test_project_dt0(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  real :: dz(4), Idz(5), kappa(5), dbT(5), dbS(5) ! Layer thicknesses, inverse spacings and inputs [various]
  real :: u0(4), v0(4), T0(4), S0(4), u(4), v(4), T(4), Sal(4), N2(5), S2(5) ! The state and outputs [various]

  call set_up_fixtures(4, GV, US, EOS)
  dz = [1., 2., 3., 4.]
  Idz = [2./1., 2./3., 2./5., 2./7., 2./4.]
  kappa = 1.0 ; dbT = 2.0 ; dbS = 0.5
  u0 = [0., 1., 3., 2.] ; v0 = [1., 0., 0., 2.] ; T0 = [10., 9., 9.5, 8.] ; S0 = [35., 35.2, 35., 34.8]
  N2 = -1.0 ; S2 = -1.0 ; u = 0.0 ; v = 0.0 ; T = 0.0 ; Sal = 0.0
  call calculate_projected_state(kappa, u0, v0, T0, S0, 0.0, 4, dz, Idz, dbT, dbS, 0.0, u, v, T, Sal, N2, S2, GV, US)

  call check_real_array(error, u, u0, more="u is unchanged for dt=0", thr=0.)
  call check_real_array(error, v, v0, more="v is unchanged for dt=0", thr=0.)
  call check_real_array(error, T, T0, more="T is unchanged for dt=0", thr=0.)
  call check_real_array(error, Sal, S0, more="S is unchanged for dt=0", thr=0.)
  ! The shear at an interface is |du|^2 / (distance between layer centers)^2, with distances 3/2*..., i.e.
  ! the inverse distance I_dz = [2/3, 2/5, 2/7] between centers at interfaces 2, 3 and 4:
  ! S2(2) = (1+1) (2/3)^2 = 8/9, S2(3) = 4 (2/5)^2 = 16/25 and S2(4) = (1+4) (2/7)^2 = 20/49.
  call check_real_array(error, S2, [0., 8./9., 16./25., 20./49., 0.], more="S2", thr=1.e-14)
  ! N2 = I_dz (dbuoy_dT dT + dbuoy_dS dS): at interface 2 (2/3)(2*1 + 0.5*(-0.2)) = 1.9*2/3, at interface 3
  ! the sum is 2*(-0.5) + 0.5*0.2 = -0.9 < 0, so N2 is clipped to 0, and at 4 it is (2/7)(2*1.5 + 0.5*0.2).
  call check_real_array(error, N2, [0., 1.9*2./3., 0., 3.1*2./7., 0.], more="N2", thr=1.e-14)
  call unit_scaling_end(US)
end subroutine test_project_dt0

!> A uniform column is a steady state of diffusion, with no shear and no stratification.
subroutine test_project_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  real :: dz(5), Idz(6), kappa(6), dbT(6), dbS(6) ! Layer thicknesses, inverse spacings and inputs [various]
  real :: u0(5), v0(5), T0(5), S0(5), u(5), v(5), T(5), Sal(5), N2(6), S2(6) ! The state and outputs [various]

  call set_up_fixtures(5, GV, US, EOS)
  dz = [1., 2., 3., 2., 1.]
  Idz(1) = 2./dz(1) ; Idz(2:5) = 2. / (dz(1:4) + dz(2:5)) ; Idz(6) = 2./dz(5)
  kappa = [0., 0.1, 1., 10., 0.3, 0.] ; dbT = 2.0 ; dbS = 0.5
  u0 = 0.3 ; v0 = -0.7 ; T0 = 12. ; S0 = 34.
  call calculate_projected_state(kappa, u0, v0, T0, S0, 100.0, 5, dz, Idz, dbT, dbS, 0.0, u, v, T, Sal, N2, S2, GV, US)
  ! The no-slip bottom boundary condition only applies if kappa(nz+1) is not 0, which is not the case here.
  call check_real_array(error, u, u0, more="uniform u", thr=1.e-14)
  call check_real_array(error, v, v0, more="uniform v", thr=1.e-14)
  call check_real_array(error, T, T0, more="uniform T", thr=1.e-13)
  call check_real_array(error, Sal, S0, more="uniform S", thr=1.e-13)
  call check_real_array(error, S2, [0., 0., 0., 0., 0., 0.], more="S2 is 0", thr=1.e-14)
  call check_real_array(error, N2, [0., 0., 0., 0., 0., 0.], more="N2 is 0", thr=1.e-14)
  call unit_scaling_end(US)
end subroutine test_project_uniform

!> For two layers with only the middle interface mixing, the implicit solution is available in closed form:
!! the difference of any quantity between the layers is reduced by 1 / (1 + a (1/dz1 + 1/dz2)), with
!! a = dt kappa I_dz, and the thickness-weighted mean is conserved.
subroutine test_project_two_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  real :: dz(2), Idz(3), kappa(3), dbT(3), dbS(3) ! Layer thicknesses, inverse spacings and inputs [various]
  real :: u0(2), v0(2), T0(2), S0(2), u(2), v(2), T(2), Sal(2), N2(3), S2(3) ! The state and outputs [various]
  real :: dt, a, f ! The time step [s], the coupling [m], and the reduction factor of differences [nondim]
  real :: mean_u, mean_v, mean_T, mean_S ! The thickness-weighted means [various]
  real :: du, dv, dTe, dSa ! The expected differences between the layers after mixing [various]
  real :: w1, w2 ! The thickness weights of the two layers [nondim]

  call set_up_fixtures(2, GV, US, EOS)
  dz = [2., 6.] ; Idz = [1., 2./8., 1.] ; kappa = [0., 0.5, 0.] ; dt = 10.0
  dbT = 2.0 ; dbS = -3.0
  u0 = [1.0, -0.5] ; v0 = [0.3, 0.9] ; T0 = [15., 12.] ; S0 = [35., 34.]
  call calculate_projected_state(kappa, u0, v0, T0, S0, dt, 2, dz, Idz, dbT, dbS, 0.0, u, v, T, Sal, N2, S2, GV, US)

  a = dt * (kappa(2) * Idz(2)) ! = 10 * 0.5 * 0.25 = 1.25
  f = 1.0 / (1.0 + a * ((1.0/dz(1)) + (1.0/dz(2))))
  w1 = dz(1) / (dz(1) + dz(2)) ; w2 = dz(2) / (dz(1) + dz(2))
  mean_u = w1*u0(1) + w2*u0(2) ; mean_v = w1*v0(1) + w2*v0(2)
  mean_T = w1*T0(1) + w2*T0(2) ; mean_S = w1*S0(1) + w2*S0(2)
  du = f * (u0(1) - u0(2)) ; dv = f * (v0(1) - v0(2)) ; dTe = f * (T0(1) - T0(2)) ; dSa = f * (S0(1) - S0(2))
  call check_real_array(error, u, [mean_u + w2*du, mean_u - w1*du], more="u", thr=1.e-14)
  call check_real_array(error, v, [mean_v + w2*dv, mean_v - w1*dv], more="v", thr=1.e-14)
  call check_real_array(error, T, [mean_T + w2*dTe, mean_T - w1*dTe], more="T", thr=1.e-13)
  call check_real_array(error, Sal, [mean_S + w2*dSa, mean_S - w1*dSa], more="S", thr=1.e-13)
  call check_real(error, S2(2), ((du*du) + (dv*dv)) * Idz(2)**2, more="S2", thr=1.e-14)
  call check_real(error, N2(2), max(0.0, Idz(2) * (dbT(2)*dTe + dbS(2)*dSa)), more="N2", thr=1.e-14)
  call check_real_array(error, [S2(1), S2(3), N2(1), N2(3)], [0., 0., 0., 0.], more="boundary N2 and S2", thr=0.)
  call unit_scaling_end(US)
end subroutine test_project_two_layer

!> Implicit diffusion with insulating boundaries conserves the thickness-weighted sums of T and S, and with
!! kappa = 0 at the bottom it also conserves momentum, and by the maximum principle of the implicit scheme
!! (its matrix is an M-matrix) it cannot create new extrema in any of the fields.
subroutine test_project_conservation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  integer, parameter :: nz = 8 ! The number of layers
  real :: dz(nz), Idz(nz+1), kappa(nz+1), dbT(nz+1), dbS(nz+1) ! Layer thicknesses, inverse spacings, inputs
  real :: u0(nz), v0(nz), T0(nz), S0(nz), u(nz), v(nz), T(nz), Sal(nz), N2(nz+1), S2(nz+1) ! State and outputs
  real :: tol ! A tolerance for conservation of sums that are of order 100, with a few operations per layer [various]
  integer :: k, pass

  call set_up_fixtures(nz, GV, US, EOS)
  do k=1,nz
    dz(k) = 0.5 + 0.7*real(k) ; u0(k) = sin(1.3*real(k)) ; v0(k) = cos(0.7*real(k)) + 0.2
    T0(k) = 25. - 1.5*real(k) + sin(2.1*real(k)) ; S0(k) = 35. + cos(1.9*real(k))
  enddo
  Idz(1) = 2./dz(1) ; Idz(2:nz) = 2. / (dz(1:nz-1) + dz(2:nz)) ; Idz(nz+1) = 2./dz(nz)
  dbT = 1.e-3 ; dbS = -1.e-3
  tol = 1.0e-12
  do pass = 1, 2
    kappa = [0., 0.02, 0.5, 3., 0.001, 1., 40., 0.2, 0.]
    if (pass == 2) kappa(nz+1) = 5.0 ! This makes the bottom boundary condition for velocities no-slip.
    call calculate_projected_state(kappa, u0, v0, T0, S0, 50.0, nz, dz, Idz, dbT, dbS, 0.0, u, v, T, Sal, N2, S2, &
                                   GV, US)

    call check_real(error, sum(dz*T), sum(dz*T0), more="heat is conserved, pass "//to_string(pass), thr=tol)
    call check_real(error, sum(dz*Sal), sum(dz*S0), more="salt is conserved, pass "//to_string(pass), thr=tol)
    if (pass == 1) then
      call check_real(error, sum(dz*u), sum(dz*u0), more="zonal momentum is conserved", thr=tol)
      call check_real(error, sum(dz*v), sum(dz*v0), more="meridional momentum is conserved", thr=tol)
    endif
    call check_bounded(error, T, minval(T0), maxval(T0), "T extrema, pass "//to_string(pass))
    call check_bounded(error, Sal, minval(S0), maxval(S0), "S extrema, pass "//to_string(pass))
    if (pass == 1) then
      call check_bounded(error, u, minval(u0), maxval(u0), "u extrema, pass 1")
      call check_bounded(error, v, minval(v0), maxval(v0), "v extrema, pass 1")
    else
      ! With no-slip bottom boundary conditions the fields are relaxed toward 0 at the bottom.
      call check_bounded(error, u, min(0., minval(u0)), max(0., maxval(u0)), "u extrema, pass 2")
      call check_bounded(error, v, min(0., minval(v0)), max(0., maxval(v0)), "v extrema, pass 2")
    endif
  enddo
  call unit_scaling_end(US)
end subroutine test_project_conservation

!> Check that all elements of x are in [lo, hi], to within round-off.
subroutine check_bounded(error, x, lo, hi, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  real,             intent(in) :: x(:)  !< The values being tested [A]
  real,             intent(in) :: lo    !< The lower bound [A]
  real,             intent(in) :: hi    !< The upper bound [A]
  character(len=*), intent(in) :: label !< Context added to any failure message
  real :: slack ! Allowed round-off excursion [A]

  slack = 1.0e-13 * max(abs(lo), abs(hi), 1.0)
  call check_real(error, minval(x), max(minval(x), lo - slack), more=label//": minimum "//to_string(minval(x))// &
                  " is below "//to_string(lo), thr=0.)
  call check_real(error, maxval(x), min(maxval(x), hi + slack), more=label//": maximum "//to_string(maxval(x))// &
                  " is above "//to_string(hi), thr=0.)
end subroutine check_bounded

!> With an enormous diffusivity the whole column is homogenized to its thickness-weighted mean, so that
!! the shear and stratification vanish.
subroutine test_project_homogenize(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  integer, parameter :: nz = 6 ! The number of layers
  real :: dz(nz), Idz(nz+1), kappa(nz+1), dbT(nz+1), dbS(nz+1) ! Layer thicknesses, inverse spacings, inputs
  real :: u0(nz), v0(nz), T0(nz), S0(nz), u(nz), v(nz), T(nz), Sal(nz), N2(nz+1), S2(nz+1) ! State and outputs
  integer :: k

  call set_up_fixtures(nz, GV, US, EOS)
  do k=1,nz
    dz(k) = 1.0 + 0.5*real(k) ; u0(k) = 0.1*real(k)**2 ; v0(k) = 1.0 - 0.3*real(k)
    T0(k) = 20. - real(k) ; S0(k) = 34. + 0.2*real(k)
  enddo
  Idz(1) = 2./dz(1) ; Idz(2:nz) = 2. / (dz(1:nz-1) + dz(2:nz)) ; Idz(nz+1) = 2./dz(nz)
  dbT = 1.e-3 ; dbS = -1.e-3
  kappa(:) = 1.0e8 ; kappa(1) = 0.0 ; kappa(nz+1) = 0.0
  call calculate_projected_state(kappa, u0, v0, T0, S0, 1.0, nz, dz, Idz, dbT, dbS, 0.0, u, v, T, Sal, N2, S2, GV, US)
  ! The differences remain of order dz/(dt kappa I_dz) ~ 1e-8 relative, so 1e-6 is a conservative tolerance.
  call check_real_array(error, u, [(sum(dz*u0)/sum(dz), k=1,nz)], more="u is the column mean", thr=1.e-6)
  call check_real_array(error, v, [(sum(dz*v0)/sum(dz), k=1,nz)], more="v is the column mean", thr=1.e-6)
  call check_real_array(error, T, [(sum(dz*T0)/sum(dz), k=1,nz)], more="T is the column mean", thr=1.e-6)
  call check_real_array(error, Sal, [(sum(dz*S0)/sum(dz), k=1,nz)], more="S is the column mean", thr=1.e-6)
  call check_real_array(error, S2, [(0.0, k=1,nz+1)], more="S2 vanishes", thr=1.e-9)
  call check_real_array(error, N2, [(0.0, k=1,nz+1)], more="N2 vanishes", thr=1.e-8)
  call unit_scaling_end(US)
end subroutine test_project_homogenize

!> If only the interfaces ks_int to ke_int have a nonzero diffusivity, passing that range gives the same
!! mixed layers as the full-column calculation, and layers outside the range are not touched.
subroutine test_project_range(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  integer, parameter :: nz = 8 ! The number of layers
  real :: dz(nz), Idz(nz+1), kappa(nz+1), dbT(nz+1), dbS(nz+1) ! Layer thicknesses, inverse spacings, inputs
  real :: u0(nz), v0(nz), T0(nz), S0(nz) ! The initial state [various]
  real :: u(nz), v(nz), T(nz), Sal(nz), N2(nz+1), S2(nz+1) ! The full-column results [various]
  real :: ur(nz), vr(nz), Tr(nz), Sr(nz), N2r(nz+1), S2r(nz+1) ! The results restricted to a range [various]
  integer :: k

  call set_up_fixtures(nz, GV, US, EOS)
  do k=1,nz
    dz(k) = 1.0 + 0.3*real(k) ; u0(k) = sin(1.1*real(k)) ; v0(k) = cos(0.9*real(k))
    T0(k) = 20. - 1.2*real(k) + 0.3*sin(3.0*real(k)) ; S0(k) = 35. + 0.1*real(k)
  enddo
  Idz(1) = 2./dz(1) ; Idz(2:nz) = 2. / (dz(1:nz-1) + dz(2:nz)) ; Idz(nz+1) = 2./dz(nz)
  dbT = 1.e-3 ; dbS = -1.e-3
  kappa = 0.0 ; kappa(4) = 0.3 ; kappa(5) = 2.0 ; kappa(6) = 0.1

  call calculate_projected_state(kappa, u0, v0, T0, S0, 30.0, nz, dz, Idz, dbT, dbS, 0.0, u, v, T, Sal, N2, S2, GV, US)
  ! The restricted version only sets layers ks-1 to ke, where ks_int=4 and ke_int=6, so set the others as they
  ! should be: unmixed.
  ur = u0 ; vr = v0 ; Tr = T0 ; Sr = S0 ; N2r = 0. ; S2r = 0.
  call calculate_projected_state(kappa, u0, v0, T0, S0, 30.0, nz, dz, Idz, dbT, dbS, 0.0, ur, vr, Tr, Sr, N2r, S2r, &
                                 GV, US, ks_int=4, ke_int=6)
  call check_real_array(error, ur, u, more="u restricted to a range", thr=1.e-14)
  call check_real_array(error, vr, v, more="v restricted to a range", thr=1.e-14)
  call check_real_array(error, Tr, T, more="T restricted to a range", thr=1.e-13)
  call check_real_array(error, Sr, Sal, more="S restricted to a range", thr=1.e-13)
  ! Interfaces 3 to 7 border the layers that were worked on.
  call check_real_array(error, S2r(3:7), S2(3:7), more="S2 restricted to a range", thr=1.e-14)
  call check_real_array(error, N2r(3:7), N2(3:7), more="N2 restricted to a range", thr=1.e-14)
  call unit_scaling_end(US)
end subroutine test_project_range

!> Velocity components smaller in magnitude than the underflow threshold are set to 0.
subroutine test_project_underflow(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  real :: dz(3), Idz(4), kappa(4), dbT(4), dbS(4) ! Layer thicknesses, inverse spacings and inputs [various]
  real :: u0(3), v0(3), T0(3), S0(3), u(3), v(3), T(3), Sal(3), N2(4), S2(4) ! The state and outputs [various]

  call set_up_fixtures(3, GV, US, EOS)
  dz = 1.0 ; Idz = [2., 1., 1., 2.] ; kappa = [0., 0.0, 0.0, 0.] ; dbT = 1.0 ; dbS = 0.0
  u0 = [0.01, -0.02, 0.5] ; v0 = [-0.5, 0.04, 0.06] ; T0 = 10. ; S0 = 35.
  call calculate_projected_state(kappa, u0, v0, T0, S0, 0.0, 3, dz, Idz, dbT, dbS, 0.05, u, v, T, Sal, N2, S2, GV, US)
  call check_real_array(error, u, [0., 0., 0.5], more="u below the threshold is 0", thr=0.)
  call check_real_array(error, v, [-0.5, 0., 0.06], more="v below the threshold is 0", thr=0.)
  ! With a nonzero kappa and dt, the same threshold applies to the result.
  kappa = [0., 1.0e-3, 1.0e-3, 0.]
  u0 = [0.01, 0.01, 0.01]
  call calculate_projected_state(kappa, u0, v0, T0, S0, 1.0, 3, dz, Idz, dbT, dbS, 0.05, u, v, T, Sal, N2, S2, GV, US)
  call check_real_array(error, u, [0., 0., 0.], more="u below the threshold after mixing is 0", thr=0.)
  call unit_scaling_end(US)
end subroutine test_project_underflow

!> Set up the grid-dependent arguments of find_kappa_tke for nz layers of thickness dz in a Boussinesq model,
!! following the construction in kappa_shear_column for uniform thicknesses.
subroutine set_up_fkt_grid(nz, dz, Idz, h_Int, dz_Int, dz_h_Int, I_L2_bdry)
  integer, intent(in)  :: nz  !< The number of layers
  real,    intent(in)  :: dz  !< The thickness of each layer [m]
  real,    intent(out) :: Idz(nz) !< The inverse of the layer thicknesses [m-1]
  real,    intent(out) :: h_Int(nz+1) !< The thickness associated with each interface [m]
  real,    intent(out) :: dz_Int(nz+1) !< The distance associated with each interface [m]
  real,    intent(out) :: dz_h_Int(nz+1) !< The ratio of distance to thickness, 1 when Boussinesq [nondim]
  real,    intent(out) :: I_L2_bdry(nz+1) !< The inverse of the squared boundary distance [m-2]
  real :: D, zt ! The total depth and the depth of an interface [m]
  integer :: K

  Idz(:) = 1.0 / dz
  ! Half of each of the two layers around an interface belongs to the interface, and the top and bottom
  ! interfaces have no thickness, but the ends are extended to account for the full thickness of layers.
  h_Int(1) = 0. ; h_Int(2:nz) = dz ; h_Int(2) = 1.5*dz ; h_Int(nz) = h_Int(nz) + 0.5*dz ; h_Int(nz+1) = 0.
  if (nz == 2) h_Int(2) = 2.0*dz
  dz_Int = h_Int ; dz_h_Int = 1.0
  D = real(nz)*dz
  I_L2_bdry(1) = 0. ; I_L2_bdry(nz+1) = 0.
  do K=2,nz
    zt = real(K-1)*dz
    I_L2_bdry(K) = (D / (zt * (D - zt)))**2
  enddo
end subroutine set_up_fkt_grid

!> If Ri >= Ri_crit everywhere, there is no source of kappa and the result is zero diffusivity, no
!! diffusivity-to-TKE ratio, and the TKE is the minimum value, max(TKE_bg, 1e-20 m2 s-2).
subroutine test_fkt_no_source(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 6 ! The number of layers
  real :: N2(nz+1), S2(nz+1), kappa_in(nz+1), Idz(nz), h_Int(nz+1), dz_Int(nz+1), dz_h_Int(nz+1), I_L2(nz+1) ! Inputs
  real :: K_Q(nz+1), tke(nz+1), kappa(nz+1), ksrc(nz+1), lsrc(nz+1) ! Outputs
  integer :: pass, K

  call set_up_fixtures(nz, GV, US, EOS)
  allocate(CS) ; call set_default_CS(CS)
  call set_up_fkt_grid(nz, 4.0, Idz, h_Int, dz_Int, dz_h_Int, I_L2)
  do pass = 1, 2
    S2 = 1.0e-4 ; N2 = 4.0 * (CS%RiNo_crit * S2) ! Ri = 4 Ri_crit.
    if (pass == 2) then ; S2 = 0.0 ; N2 = 0.0 ; endif ! No shear and no stratification: Ri is not < Ri_crit.
    kappa_in = 1.0 ; K_Q = 5.0
    call find_kappa_tke(N2, S2, kappa_in, Idz, h_Int, dz_Int, dz_h_Int, I_L2, f2_test, nz, CS, GV, US, K_Q, tke, &
                        kappa, &
                        ksrc, lsrc)
    call check_real_array(error, kappa, [(0.0, K=1,nz+1)], more="kappa is 0, pass "//to_string(pass), thr=0.)
    call check_real_array(error, K_Q, [(0.0, K=1,nz+1)], more="K_Q is 0, pass "//to_string(pass), thr=0.)
    call check_real_array(error, ksrc, [(0.0, K=1,nz+1)], more="kappa_src is 0, pass "//to_string(pass), thr=0.)
    call check_real_array(error, lsrc, [(0.0, K=1,nz+1)], more="local_src is 0, pass "//to_string(pass), thr=0.)
    call check_real_array(error, tke, [(1.0e-20, K=1,nz+1)], more="TKE is the minimum, pass "//to_string(pass), thr=0.)
  enddo
  deallocate(CS) ; call unit_scaling_end(US)
end subroutine test_fkt_no_source

!> The source of kappa is 2 Shearmix_rate sqrt(S2) (Ri_crit - Ri) / (Ri_crit + FRi_curvature Ri), which is
!! 2 rate S at Ri = 0, vanishes at Ri = Ri_crit and is exactly 0 for Ri >= Ri_crit and at the boundaries.
subroutine test_fkt_source_formula(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 6 ! The number of layers
  real :: N2(nz+1), S2(nz+1), kappa_in(nz+1), Idz(nz), h_Int(nz+1), dz_Int(nz+1), dz_h_Int(nz+1), I_L2(nz+1) ! Inputs
  real :: K_Q(nz+1), tke(nz+1), kappa(nz+1), ksrc(nz+1), lsrc(nz+1) ! Outputs
  real :: s0 ! The source at zero Richardson number [s-1]
  real :: Rc ! The critical Richardson number [nondim]

  call set_up_fixtures(nz, GV, US, EOS)
  allocate(CS) ; call set_default_CS(CS)
  Rc = CS%RiNo_crit
  call set_up_fkt_grid(nz, 4.0, Idz, h_Int, dz_Int, dz_h_Int, I_L2)
  S2 = 1.0e-4
  ! Interface 2 has Ri = 0, interface 3 has Ri = Ri_crit/2, 4 has Ri = Ri_crit, 5 has 2 Ri_crit, 6 has Ri = 0.
  N2 = Rc * S2 * [0., 0., 0.5, 1.0, 2.0, 0., 0.]
  kappa_in = 1.0 ; K_Q = 0.0
  call find_kappa_tke(N2, S2, kappa_in, Idz, h_Int, dz_Int, dz_h_Int, I_L2, f2_test, nz, CS, GV, US, K_Q, tke, kappa, &
                      ksrc, lsrc)
  s0 = 2.0 * 0.089 * 1.0e-2 ! 2 Shearmix_rate sqrt(S2) with sqrt(S2) = 1e-2 s-1.
  ! At Ri = Ri_crit/2: (Ri_crit - Ri_crit/2) / (Ri_crit + FRi_curvature Ri_crit/2) = 0.5 / (1 - 0.485).
  call check_real_array(error, ksrc, [0., s0, s0*(0.5/(1.0 - 0.485)), 0., 0., s0, 0.], &
                        more="kappa_src as a function of Ri", thr=1.e-16)
  ! The sum of the local sources contains kappa_src and background-diffusion and diffusive terms that
  ! cannot be negative, so the local source is at least the kappa source.
  call check_real(error, minval(lsrc(2:nz) - ksrc(2:nz)), max(0.0, minval(lsrc(2:nz) - ksrc(2:nz))), &
                  more="local_src >= kappa_src", thr=0.0)
  deallocate(CS) ; call unit_scaling_end(US)
end subroutine test_fkt_source_formula

!> Solve the standard sheared column with find_kappa_tke to a given tolerance.
subroutine solve_fkt(CS, GV, US, nz, dz, S2v, N2v, K_Q, tke, kappa, ksrc, lsrc, kappa_in)
  type(Kappa_shear_CS), pointer :: CS !< The kappa shear control structure
  type(verticalGrid_type), intent(in) :: GV !< The vertical grid
  type(unit_scale_type), intent(in) :: US !< The unit scaling
  integer, intent(in) :: nz !< The number of layers
  real,    intent(in) :: dz !< The layer thickness [m]
  real,    intent(in) :: S2v !< The uniform squared shear at interior interfaces [s-2]
  real,    intent(in) :: N2v !< The uniform squared buoyancy frequency at interior interfaces [s-2]
  real,    intent(inout) :: K_Q(nz+1) !< The diffusivity divided by TKE, which is set if kappa_in is not
                           !! present [s m-2 or equivalent]
  real,    intent(out) :: tke(nz+1) !< The turbulent kinetic energy [m2 s-2]
  real,    intent(out) :: kappa(nz+1) !< The diffusivity [m2 s-1]
  real,    intent(out) :: ksrc(nz+1) !< The kappa source [s-1]
  real,    intent(out) :: lsrc(nz+1) !< The local source [s-1]
  real, optional, intent(in) :: kappa_in(nz+1) !< The first guess at kappa, by default the seed value [m2 s-1]
  real :: N2(nz+1), S2(nz+1), kap0(nz+1), Idz(nz), h_Int(nz+1), dz_Int(nz+1), dz_h_Int(nz+1), I_L2(nz+1)

  call set_up_fkt_grid(nz, dz, Idz, h_Int, dz_Int, dz_h_Int, I_L2)
  S2 = S2v ; N2 = N2v ; S2(1) = 0. ; S2(nz+1) = 0. ; N2(1) = 0. ; N2(nz+1) = 0.
  kap0 = CS%kappa_seed ; if (present(kappa_in)) kap0 = kappa_in
  call find_kappa_tke(N2, S2, kap0, Idz, h_Int, dz_Int, dz_h_Int, I_L2, f2_test, nz, CS, GV, US, K_Q, tke, kappa, &
                      ksrc, lsrc)
end subroutine solve_fkt

!> A uniformly sheared and weakly stratified column gives positive, finite diffusivities at all interior
!! interfaces, none at the boundaries, TKE above its floor and a consistent diffusivity-to-TKE ratio.
subroutine test_fkt_sheared(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 8 ! The number of layers
  real :: K_Q(nz+1), tke(nz+1), kappa(nz+1), ksrc(nz+1), lsrc(nz+1) ! Outputs
  integer :: K

  call set_up_fixtures(nz, GV, US, EOS)
  allocate(CS) ; call set_default_CS(CS)
  K_Q = 0.0
  call solve_fkt(CS, GV, US, nz, 4.0, 1.0e-4, 1.0e-6, K_Q, tke, kappa, ksrc, lsrc)
  call check_real(error, kappa(1), 0.0, more="no diffusivity at the surface", thr=0.)
  call check_real(error, kappa(nz+1), 0.0, more="no diffusivity at the bottom", thr=0.)
  call check_nonnegative_finite(error, kappa, "kappa")
  call check_nonnegative_finite(error, tke, "tke")
  call check_nonnegative_finite(error, K_Q, "K_Q")
  do K=2,nz
    call check(error, kappa(K) > 0.0, more="kappa("//to_string(K)//") is positive at Ri = 0.01, got "// &
               to_string(kappa(K)))
    ! K_Q is the diffusivity divided by TKE where there is mixing.
    call check_real(error, K_Q(K), kappa(K) / tke(K), more="K_Q = kappa / tke at "//to_string(K), &
                    thr=1.e-10 * (kappa(K) / tke(K)), rel=.false.)
  enddo
  do K=1,nz+1
    call check(error, tke(K) >= 1.0e-20, more="TKE at "//to_string(K)//" is at least the floor of 1e-20")
  enddo
  deallocate(CS) ; call unit_scaling_end(US)
end subroutine test_fkt_sheared

!> The converged diffusivity is a fixed point of the solver to within the tolerance kappa_tol_err:
!! restarting from it changes it by less than that tolerance, and it agrees with a much more tightly
!! converged solution.
subroutine test_fkt_fixed_point(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 8 ! The number of layers
  real :: K_Q(nz+1), tke(nz+1), kappa(nz+1), ksrc(nz+1), lsrc(nz+1) ! Outputs
  real :: K_Q2(nz+1), tke2(nz+1), kappa2(nz+1) ! Outputs restarted from the solution
  real :: K_Q3(nz+1), tke3(nz+1), kappa3(nz+1) ! Outputs with a tight tolerance
  real :: dev_restart, dev_tight ! The largest fractional changes in kappa in the two cases [nondim]

  call set_up_fixtures(nz, GV, US, EOS)
  allocate(CS) ; call set_default_CS(CS)
  K_Q = 0.0
  call solve_fkt(CS, GV, US, nz, 4.0, 1.0e-4, 1.0e-6, K_Q, tke, kappa, ksrc, lsrc)
  K_Q2 = K_Q
  call solve_fkt(CS, GV, US, nz, 4.0, 1.0e-4, 1.0e-6, K_Q2, tke2, kappa2, ksrc, lsrc, kappa_in=kappa)
  dev_restart = maxval(abs(kappa2(2:nz) - kappa(2:nz)) / kappa(2:nz))
  call check_real(error, dev_restart, 0.0, more="restarting from the solution changes kappa by at most kappa_tol_err", &
                  thr=CS%kappa_tol_err)

  CS%kappa_tol_err = 1.0e-8 ; K_Q3 = 0.0
  call solve_fkt(CS, GV, US, nz, 4.0, 1.0e-4, 1.0e-6, K_Q3, tke3, kappa3, ksrc, lsrc)
  dev_tight = maxval(abs(kappa(2:nz) - kappa3(2:nz)) / kappa3(2:nz))
  call check_real(error, dev_tight, 0.0, more="the default solution is close to the converged one", &
                  thr=0.02)
  deallocate(CS) ; call unit_scaling_end(US)
end subroutine test_fkt_fixed_point

!> The dKdQ_iteration_bug flag selects a dimensionally inconsistent factor, 1 m in place of dz_Int, in the
!! Jacobian of the Newton's method iteration, which find_kappa_tke may use whenever kappa_tol_err is below the
!! threshold of 0.2 at which it switches to Newton's method (not only for tight tolerances).  The flag changes
!! only the path to the solution, not the equations that are solved, so with dz_Int = 1 m at every interior
!! interface the two settings are bitwise identical, while with 20 m layers they differ by more than round-off
!! (about 2e-6 here) but agree to within the tolerance of the iteration, which is 1e-6 here.  (With uniform 1 m
!! layers dz_Int is 1.5 m at interfaces 2 and nz, so that case is not the one where the two are identical.)
subroutine test_fkt_iter_bug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 8 ! The number of layers
  real :: K_Q(nz+1), tke_fix(nz+1), tke_bug(nz+1), kappa_fix(nz+1), kappa_bug(nz+1), ksrc(nz+1), lsrc(nz+1) ! Outputs
  real :: N2(nz+1), S2(nz+1), kappa_in(nz+1), Idz(nz), h_Int(nz+1), dz_Int(nz+1), dz_h_Int(nz+1), I_L2(nz+1) ! Inputs
  real :: dev ! The largest fractional difference in the diffusivity [nondim]

  call set_up_fixtures(nz, GV, US, EOS)
  allocate(CS) ; call set_default_CS(CS)
  CS%kappa_tol_err = 1.0e-6

  ! A grid with h_Int = dz_Int = 1 m at every interior interface.
  call set_up_fkt_grid(nz, 1.0, Idz, h_Int, dz_Int, dz_h_Int, I_L2)
  h_Int(2:nz) = 1.0 ; dz_Int(2:nz) = 1.0
  S2 = 1.0e-4 ; N2 = 1.0e-6 ; S2(1) = 0. ; S2(nz+1) = 0. ; N2(1) = 0. ; N2(nz+1) = 0.
  kappa_in = CS%kappa_seed
  CS%dKdQ_iteration_bug = .false. ; K_Q = 0.0
  call find_kappa_tke(N2, S2, kappa_in, Idz, h_Int, dz_Int, dz_h_Int, I_L2, f2_test, nz, CS, GV, US, K_Q, tke_fix, &
                      kappa_fix, ksrc, lsrc)
  CS%dKdQ_iteration_bug = .true. ; K_Q = 0.0
  call find_kappa_tke(N2, S2, kappa_in, Idz, h_Int, dz_Int, dz_h_Int, I_L2, f2_test, nz, CS, GV, US, K_Q, tke_bug, &
                      kappa_bug, ksrc, lsrc)
  call check(error, minval(kappa_fix(2:nz)) > 0.0, more="the column with dz_Int = 1 m mixes")
  call check_real_array(error, kappa_bug, kappa_fix, more="the bug flag with dz_Int = 1 m, kappa", thr=0.)
  call check_real_array(error, tke_bug, tke_fix, more="the bug flag with dz_Int = 1 m, TKE", thr=0.)

  ! Uniform 20 m layers
  CS%dKdQ_iteration_bug = .false. ; K_Q = 0.0
  call solve_fkt(CS, GV, US, nz, 20.0, 1.0e-4, 1.0e-6, K_Q, tke_fix, kappa_fix, ksrc, lsrc)
  CS%dKdQ_iteration_bug = .true. ; K_Q = 0.0
  call solve_fkt(CS, GV, US, nz, 20.0, 1.0e-4, 1.0e-6, K_Q, tke_bug, kappa_bug, ksrc, lsrc)
  call check(error, minval(kappa_fix(2:nz)) > 0.0, more="the column with 20 m layers mixes")
  if (allocated(error)) then ; deallocate(CS) ; call unit_scaling_end(US) ; return ; endif
  dev = maxval(abs(kappa_fix(2:nz) - kappa_bug(2:nz)) / kappa_fix(2:nz))
  call check(error, dev > 1.0e-9, more="the bug flag changes the iteration with 20 m layers, by "//to_string(dev))
  call check_real(error, dev, 0.0, more="both settings converge to the same solution with 20 m layers", &
                  thr=10.0*CS%kappa_tol_err)
  deallocate(CS) ; call unit_scaling_end(US)
end subroutine test_fkt_iter_bug

!> With no shear, and a stable stratification, there is no shear-driven mixing and the TKE is at its floor.
!! With u = v = 0 the initial shear is exactly zero.
subroutine test_column_no_shear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: kappa_avg(nz+1), tke_avg(nz+1), tke(nz+1), N2_init(nz+1), S2_init(nz+1), N2_mean(nz+1), S2_mean(nz+1)
  integer :: K

  allocate(CS) ; call set_default_CS(CS)
  call linear_column(nz, 4.0, 0.0, 1.0e-4, h, u, v, T, S)
  call solve_column(nz, h, u, v, T, S, 900.0, CS, kappa_avg, tke_avg, tke, N2_init, S2_init, N2_mean, S2_mean)
  call check_real_array(error, kappa_avg, [(0.0, K=1,nz+1)], more="no diffusivity", thr=0.)
  call check_real_array(error, S2_init, [(0.0, K=1,nz+1)], more="no initial shear", thr=0.)
  ! The TKE is the floor, 1e-20 m2 s-2.  This is zero for any practical purpose.
  call check_real_array(error, tke_avg, [(1.0e-20, K=1,nz+1)], more="TKE is at its floor", thr=1.e-30)

  ! Uniform velocity in a stably stratified column has no shear except for the no-slip bottom boundary
  ! layer, which is weak.
  u = 0.3 ; v = -0.2
  call solve_column(nz, h, u, v, T, S, 900.0, CS, kappa_avg, tke_avg, tke, N2_init, S2_init, N2_mean, S2_mean)
  call check_real_array(error, kappa_avg, [(0.0, K=1,nz+1)], more="no diffusivity with uniform flow", thr=0.)
  call check_real_array(error, S2_init(1:nz), [(0.0, K=1,nz)], more="negligible shear with uniform flow", thr=1.e-9)
  deallocate(CS)
end subroutine test_column_no_shear

!> Without background diffusivity a linear velocity profile has an initial S2 of shear^2 and a linear
!! temperature profile has an N2 of N2 at every interior interface and 0 at the top and bottom.
subroutine test_column_initial_n2_s2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: kappa_avg(nz+1), tke_avg(nz+1), tke(nz+1), N2_init(nz+1), S2_init(nz+1), N2_mean(nz+1), S2_mean(nz+1)
  real :: shear, N2 ! The shear [s-1] and squared buoyancy frequency [s-2] of the column
  integer :: K

  shear = 0.02 ; N2 = 4.0e-6
  allocate(CS) ; call set_default_CS(CS)
  call linear_column(nz, 4.0, shear, N2, h, u, v, T, S)

  CS%kappa_0 = 0.0 ; CS%kappa_trunc = 0.0
  call solve_column(nz, h, u, v, T, S, 900.0, CS, kappa_avg, tke_avg, tke, N2_init, S2_init, N2_mean, S2_mean)
  call check_real_array(error, S2_init, [0., (shear**2, K=2,nz), 0.], more="S2 of a linear profile, no background", &
                        thr=1.e-14)
  call check_real_array(error, N2_init, [0., (N2, K=2,nz), 0.], more="N2 of a linear profile, no background", &
                        thr=1.e-14)

  ! With the background diffusivity the profiles are changed by diffusion only close to the boundaries,
  ! where the profile is not a steady solution: the fractional change in the layer next to the boundary is
  ! of order kappa_0 dt / dz^2 ~ 6e-6, and in the next layer it is the square of that.
  CS%kappa_0 = 1.0e-7 ; CS%kappa_trunc = 1.0e-9
  call solve_column(nz, h, u, v, T, S, 900.0, CS, kappa_avg, tke_avg, tke, N2_init, S2_init, N2_mean, S2_mean)
  call check_real_array(error, S2_init(4:nz-2), [(shear**2, K=4,nz-2)], more="S2 of a linear profile, interior", &
                        thr=1.e-9*shear**2)
  call check_real_array(error, N2_init(4:nz-2), [(N2, K=4,nz-2)], more="N2 of a linear profile, interior", &
                        thr=1.e-9*N2)
  deallocate(CS)
end subroutine test_column_initial_n2_s2

!> For Ri well below Ri_crit there is mixing throughout the sheared column, and for Ri above Ri_crit
!! there is none.
subroutine test_column_ri_regimes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: kappa_avg(nz+1), tke_avg(nz+1), tke(nz+1), N2_init(nz+1), S2_init(nz+1), N2_mean(nz+1), S2_mean(nz+1)
  real :: shear, S2, Ri_set(3) ! The shear [s-1], its square [s-2] and some Richardson numbers [nondim]
  integer :: K, n

  shear = 0.02 ; S2 = shear**2
  allocate(CS) ; call set_default_CS(CS)

  ! Ri = 0.01, 0.05 and 0.2 are all below the critical value of 0.25, so that mixing occurs.
  Ri_set = [0.01, 0.05, 0.2]
  do n=1,3
    call linear_column(nz, 4.0, shear, Ri_set(n)*S2, h, u, v, T, S)
    call solve_column(nz, h, u, v, T, S, 900.0, CS, kappa_avg, tke_avg, tke, N2_init, S2_init, N2_mean, S2_mean)
    call check_real(error, kappa_avg(1), 0.0, more="no surface diffusivity", thr=0.)
    call check_real(error, kappa_avg(nz+1), 0.0, more="no bottom diffusivity", thr=0.)
    call check_nonnegative_finite(error, kappa_avg, "kappa, Ri="//to_string(Ri_set(n)))
    do K=2,nz
      call check(error, kappa_avg(K) > 0.0, more="kappa("//to_string(K)//") is positive for Ri = "// &
                 to_string(Ri_set(n))//", got "//to_string(kappa_avg(K)))
    enddo
  enddo

  ! Ri = 0.3, 1 and 100 are all above the critical value of 0.25.
  Ri_set = [0.3, 1.0, 100.0]
  do n=1,3
    call linear_column(nz, 4.0, shear, Ri_set(n)*S2, h, u, v, T, S)
    call solve_column(nz, h, u, v, T, S, 900.0, CS, kappa_avg, tke_avg, tke, N2_init, S2_init, N2_mean, S2_mean)
    call check_real_array(error, kappa_avg, [(0.0, K=1,nz+1)], more="no mixing for Ri = "//to_string(Ri_set(n)), thr=0.)
  enddo
  deallocate(CS)
end subroutine test_column_ri_regimes

!> Increasing the shear, or reducing the stratification, lowers the Richardson number and cannot reduce
!! the column maximum diffusivity (or the column integral of it).
subroutine test_column_monotone(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  integer, parameter :: ns = 5 ! The number of cases in each sweep
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: kappa_avg(nz+1), tke_avg(nz+1), tke(nz+1), N2_init(nz+1), S2_init(nz+1), N2_mean(nz+1), S2_mean(nz+1)
  real :: shear_set(ns), N2_set(ns) ! The parameters of the two sweeps [s-1] and [s-2]
  real :: kmax(ns), ksum(ns) ! The column maximum and integral of kappa in each case [m2 s-1] and [m2 s-1]
  integer :: n, sweep

  allocate(CS) ; call set_default_CS(CS)
  shear_set = [0.005, 0.01, 0.02, 0.04, 0.08]
  N2_set = [1.0e-2, 1.0e-3, 1.0e-4, 1.0e-5, 1.0e-6]
  do sweep=1,2
    do n=1,ns
      if (sweep == 1) then ! Shear is increased at a fixed N2 = 1e-5.
        call linear_column(nz, 4.0, shear_set(n), 1.0e-5, h, u, v, T, S)
      else ! N2 is decreased at a fixed shear of 0.02 s-1, so that S2 = 4e-4 s-2.
        call linear_column(nz, 4.0, 0.02, N2_set(n), h, u, v, T, S)
      endif
      call solve_column(nz, h, u, v, T, S, 900.0, CS, kappa_avg, tke_avg, tke, N2_init, S2_init, N2_mean, S2_mean)
      kmax(n) = maxval(kappa_avg) ; ksum(n) = sum(kappa_avg)
    enddo
    do n=2,ns
      call check(error, kmax(n) >= kmax(n-1), more="max kappa does not decrease along sweep "//to_string(sweep)// &
                 ", case "//to_string(n)//": "//to_string(kmax(n-1))//" then "//to_string(kmax(n)))
      call check(error, ksum(n) >= ksum(n-1), more="summed kappa does not decrease along sweep "//to_string(sweep)// &
                 ", case "//to_string(n)//": "//to_string(ksum(n-1))//" then "//to_string(ksum(n)))
    enddo
    ! The two ends differ: the weakest forcing does not mix and the strongest does.
    call check(error, kmax(1) == 0.0, more="the weakest forcing of sweep "//to_string(sweep)//" does not mix")
    call check(error, kmax(ns) > 0.0, more="the strongest forcing of sweep "//to_string(sweep)//" mixes")
  enddo
  deallocate(CS)
end subroutine test_column_monotone

!> The diffusivity depends on the velocity only through the squared shear, so reversing the sign of the
!! velocity, or swapping its components, leaves it unchanged.
subroutine test_column_velocity_sign(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: ka(nz+1), ta(nz+1), t0(nz+1), n2i(nz+1), s2i(nz+1), n2m(nz+1), s2m(nz+1) ! Reference results
  real :: kb(nz+1), tb(nz+1), tkb(nz+1), n2ib(nz+1), s2ib(nz+1), n2mb(nz+1), s2mb(nz+1) ! Results to compare
  real :: thr ! The tolerance [m2 s-1]
  integer :: k

  allocate(CS) ; call set_default_CS(CS)
  call linear_column(nz, 4.0, 0.02, 4.0e-6, h, u, v, T, S)
  do k=1,nz ; v(k) = 0.01*sin(1.7*real(k)) ; u(k) = u(k) + 0.03*cos(0.6*real(k)) ; enddo
  call solve_column(nz, h, u, v, T, S, 900.0, CS, ka, ta, t0, n2i, s2i, n2m, s2m)
  thr = 1.0e-12 * maxval(ka)
  call check(error, maxval(ka) > 0.0, more="the reference case mixes")

  call solve_column(nz, h, -u, -v, T, S, 900.0, CS, kb, tb, tkb, n2ib, s2ib, n2mb, s2mb)
  call check_real_array(error, kb, ka, more="kappa with reversed velocity", thr=thr)
  call check_real_array(error, tb, ta, more="TKE with reversed velocity", thr=1.e-12*maxval(ta))

  call solve_column(nz, h, v, u, T, S, 900.0, CS, kb, tb, tkb, n2ib, s2ib, n2mb, s2mb)
  call check_real_array(error, kb, ka, more="kappa with swapped components", thr=thr)
  deallocate(CS)
end subroutine test_column_velocity_sign

!> A constant added to the velocity does not change the shear, so with no background diffusion (which
!! creates a no-slip bottom boundary layer in the velocity that does depend on its absolute value) the
!! diffusivity is unchanged.
subroutine test_column_galilean(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: ka(nz+1), ta(nz+1), t0(nz+1), n2i(nz+1), s2i(nz+1), n2m(nz+1), s2m(nz+1) ! Reference results
  real :: kb(nz+1), tb(nz+1), tkb(nz+1), n2ib(nz+1), s2ib(nz+1), n2mb(nz+1), s2mb(nz+1) ! Results to compare
  integer :: k

  allocate(CS) ; call set_default_CS(CS)
  CS%kappa_0 = 0.0 ; CS%kappa_trunc = 0.0
  call linear_column(nz, 4.0, 0.02, 4.0e-6, h, u, v, T, S)
  do k=1,nz ; v(k) = 0.01*sin(1.7*real(k)) ; enddo
  call solve_column(nz, h, u, v, T, S, 900.0, CS, ka, ta, t0, n2i, s2i, n2m, s2m)
  call check(error, maxval(ka) > 0.0, more="the reference case mixes")
  call solve_column(nz, h, u + 2.5, v - 0.7, T, S, 900.0, CS, kb, tb, tkb, n2ib, s2ib, n2mb, s2mb)
  ! The velocities lose about 1e-16 * 2.5 to round-off, which is a relative change of 1e-14 in the shear.
  call check_real_array(error, kb, ka, more="kappa with added mean velocity", thr=1.e-9*maxval(ka))
  call check_real_array(error, tb, ta, more="TKE with added mean velocity", thr=1.e-9*maxval(ta))
  deallocate(CS)
end subroutine test_column_galilean

!> Mirroring the column about its midpoint, with the stratification mirrored consistently so that it
!! remains stable, gives the mirrored diffusivity.
subroutine test_column_flip(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: ka(nz+1), ta(nz+1), t0(nz+1), n2i(nz+1), s2i(nz+1), n2m(nz+1), s2m(nz+1) ! Reference results
  real :: kb(nz+1), tb(nz+1), tkb(nz+1), n2ib(nz+1), s2ib(nz+1), n2mb(nz+1), s2mb(nz+1) ! Results to compare
  integer :: k

  allocate(CS) ; call set_default_CS(CS)
  CS%kappa_0 = 0.0 ; CS%kappa_trunc = 0.0 ! The background diffusion applies a no-slip condition at the bottom only.
  do k=1,nz
    h(k) = 2.0 + 0.5*real(k) ; u(k) = 0.4 * tanh((real(k) - 5.5) / 2.0) ; v(k) = 0.1*cos(0.8*real(k))
    T(k) = 20. - 0.5*real(k) - 0.3*sin(1.1*real(k))**2 ; S(k) = 35.0
  enddo
  call solve_column(nz, h, u, v, T, S, 900.0, CS, ka, ta, t0, n2i, s2i, n2m, s2m)
  call check(error, maxval(ka) > 0.0, more="the reference case mixes")
  ! The mirror image has T' = -T, which keeps the stratification stable as it is turned upside down.
  call solve_column(nz, h(nz:1:-1), u(nz:1:-1), v(nz:1:-1), -T(nz:1:-1), S, 900.0, CS, kb, tb, tkb, n2ib, s2ib, &
                    n2mb, s2mb)
  call check_real_array(error, n2ib, n2i(nz+1:1:-1), more="the initial N2 is mirrored", thr=1.e-12*maxval(n2i))
  call check_real_array(error, s2ib, s2i(nz+1:1:-1), more="the initial S2 is mirrored", thr=1.e-12*maxval(s2i))
  call check_real_array(error, kb, ka(nz+1:1:-1), more="kappa is mirrored", thr=1.e-9*maxval(ka))
  deallocate(CS)
end subroutine test_column_flip

!> Over a range of shears, stratifications, thicknesses and time steps, all outputs are finite and the
!! diffusivities, TKE, N2 and S2 are not negative.
subroutine test_column_finite(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 8 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: ka(nz+1), ta(nz+1), tk(nz+1), n2i(nz+1), s2i(nz+1), n2m(nz+1), s2m(nz+1) ! Results [various]
  real :: shear_set(4), N2_set(4), dz_set(3), dt_set(3) ! The cases to test
  character(len=60) :: label ! A label describing the case
  integer :: i, j, k, m

  allocate(CS) ; call set_default_CS(CS)
  shear_set = [0.0, 1.0e-3, 0.05, 1.0] ; N2_set = [0.0, 1.0e-6, 1.0e-4, 1.0]
  dz_set = [0.5, 10.0, 200.0] ; dt_set = [10.0, 1800.0, 86400.0]
  do i=1,4 ; do j=1,4 ; do k=1,3 ; do m=1,3
    call linear_column(nz, dz_set(k), shear_set(i), N2_set(j), h, u, v, T, S)
    call solve_column(nz, h, u, v, T, S, dt_set(m), CS, ka, ta, tk, n2i, s2i, n2m, s2m)
    label = "shear "//to_string(shear_set(i))//", N2 "//to_string(N2_set(j))//", dz "//to_string(dz_set(k))// &
            ", dt "//to_string(dt_set(m))
    call check_nonnegative_finite(error, ka, "kappa_avg, "//trim(label))
    call check_nonnegative_finite(error, ta, "tke_avg, "//trim(label))
    call check_nonnegative_finite(error, tk, "tke, "//trim(label))
    call check_nonnegative_finite(error, n2i, "N2_init, "//trim(label))
    call check_nonnegative_finite(error, s2i, "S2_init, "//trim(label))
    call check_nonnegative_finite(error, n2m, "N2_mean, "//trim(label))
    call check_nonnegative_finite(error, s2m, "S2_mean, "//trim(label))
  enddo ; enddo ; enddo ; enddo
  deallocate(CS)
end subroutine test_column_finite

!> Very thin layers, such as those left when a layer collapses, do not produce NaNs or negative values.
subroutine test_column_thin_layers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 8 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: ka(nz+1), ta(nz+1), tk(nz+1), n2i(nz+1), s2i(nz+1), n2m(nz+1), s2m(nz+1) ! Results [various]
  real :: thin(4) ! The thicknesses of the thinned layers [m]
  integer :: n

  allocate(CS) ; call set_default_CS(CS)
  thin = [1.0e-2, 1.0e-4, 1.0e-6, 1.0e-9]
  do n=1,4
    call linear_column(nz, 4.0, 0.02, 4.0e-6, h, u, v, T, S)
    h(4) = thin(n) ; h(6) = thin(n)
    call solve_column(nz, h, u, v, T, S, 900.0, CS, ka, ta, tk, n2i, s2i, n2m, s2m)
    call check_nonnegative_finite(error, ka, "kappa_avg, thin layers "//to_string(thin(n)))
    call check_nonnegative_finite(error, ta, "tke_avg, thin layers "//to_string(thin(n)))
    call check_nonnegative_finite(error, n2i, "N2_init, thin layers "//to_string(thin(n)))
    call check_nonnegative_finite(error, s2i, "S2_init, thin layers "//to_string(thin(n)))
  enddo
  deallocate(CS)
end subroutine test_column_thin_layers

!> Changing the iteration controls with the default (less restrictive) check of the time steps changes the
!! solution by only a little: more permitted iterations or a tighter tolerance give the same column to within a
!! loose bound, and any control setting still gives finite non-negative output.  This is not a check of the
!! accuracy of the time integration: with the default KAPPA_SHEAR_MAX_KAP_SRC_CHG of 10 the check of the time
!! steps permits large changes in the kappa source, so that tightening kappa_tol_err does not converge kappa
!! toward the small-step solution (see test_column_restrictive_check, where this column's time-averaged kappa from
!! a small-step integration is about 5 times smaller).
subroutine test_column_iteration_controls(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: ka(nz+1), ta(nz+1), tk(nz+1), n2i(nz+1), s2i(nz+1), n2m(nz+1), s2m(nz+1) ! The default results
  real :: kb(nz+1), tb(nz+1), tkb(nz+1) ! The results with another control setting
  real :: dev ! The fractional difference in the column integral of kappa [nondim]
  real :: dev_max(6) ! The largest acceptable fractional difference for each setting [nondim]
  real :: ksum(6) ! The column integral of kappa for each setting [m2 s-1]
  integer :: n

  allocate(CS) ; call set_default_CS(CS)
  call linear_column(nz, 4.0, 0.05, 1.0e-5, h, u, v, T, S)
  call solve_column(nz, h, u, v, T, S, 21600.0, CS, ka, ta, tk, n2i, s2i, n2m, s2m)
  call check(error, maxval(ka) > 0.0, more="the default case mixes")

  ! A single iteration (1) takes the whole 6 h time step at once, which is a crude approximation.  Raising the
  ! maximum number of iterations (2) or reducing the RiNo iterations (4) makes no difference here, and a
  ! tighter tolerance (3, 5 and 6) changes kappa by less than 15%.
  dev_max = [0.5, 0.01, 0.15, 0.01, 0.15, 0.15]
  do n=1,6
    call set_default_CS(CS)
    select case (n)
      case (1) ; CS%max_KS_it = 1
      case (2) ; CS%max_KS_it = 40
      case (3) ; CS%kappa_tol_err = 1.0e-3
      case (4) ; CS%max_RiNo_it = 3
      case (5) ; CS%dKdQ_iteration_bug = .true. ; CS%kappa_tol_err = 1.0e-6
      case (6) ; CS%kappa_tol_err = 1.0e-6
    end select
    call solve_column(nz, h, u, v, T, S, 21600.0, CS, kb, tb, tkb, n2i, s2i, n2m, s2m)
    call check_nonnegative_finite(error, kb, "kappa, iteration setting "//to_string(n))
    call check_nonnegative_finite(error, tb, "tke, iteration setting "//to_string(n))
    ksum(n) = sum(kb)
    dev = abs(ksum(n) - sum(ka)) / sum(ka)
    call check_real(error, dev, 0.0, more="fractional change in summed kappa for iteration setting "//to_string(n), &
                    thr=dev_max(n))
  enddo
  ! The dKdQ bug flag only changes the Jacobian of the Newton's method iteration, so with a tight tolerance both
  ! settings converge to the same column; that the flag changes the iteration at all is checked in
  ! test_fkt_iter_bug.
  call check_real(error, ksum(5), ksum(6), more="the dKdQ bug flag does not change a tightly converged column", &
                  thr=1.0e-4*ksum(6))
  deallocate(CS)
end subroutine test_column_iteration_controls

!> Integrate the shear mixing in a Boussinesq column of nz layers of thickness dz over a time dt with nsteps
!! equal steps of a first-order scheme: kappa is found from the state at the start of each step with
!! find_kappa_tke at a tight tolerance and then used for an implicit step of the velocities and tracers.  Return
!! the average of kappa over the steps, which converges to the time-averaged kappa of the semi-discrete equations
!! as the number of steps increases.  There is no background diffusivity.
subroutine small_step_kappa(nz, dz, u0, v0, T0, S0, dt, nsteps, kappa_avg)
  integer, intent(in)  :: nz     !< The number of layers
  real,    intent(in)  :: dz     !< The layer thickness [m]
  real,    intent(in)  :: u0(nz) !< The initial zonal velocity [m s-1]
  real,    intent(in)  :: v0(nz) !< The initial meridional velocity [m s-1]
  real,    intent(in)  :: T0(nz) !< The initial temperature [degC]
  real,    intent(in)  :: S0(nz) !< The initial salinity [ppt]
  real,    intent(in)  :: dt     !< The time step [s]
  integer, intent(in)  :: nsteps !< The number of small steps
  real,    intent(out) :: kappa_avg(nz+1) !< The time-averaged diffusivity [m2 s-1]
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  type(Kappa_shear_CS), pointer :: CS
  real :: u(nz), v(nz), T(nz), S(nz), ut(nz), vt(nz), Tt(nz), St(nz) ! The state and the next state [various]
  real :: h(nz) ! The layer thicknesses [m]
  real :: Idz(nz), h_Int(nz+1), dz_Int(nz+1), dz_h_Int(nz+1), I_L2(nz+1), I_dz_int(nz+1) ! The grid [various]
  real :: dbT(nz+1), dbS(nz+1) ! The buoyancy derivatives [m s-2 degC-1] and [m s-2 ppt-1]
  real :: N2(nz+1), S2(nz+1) ! The squared buoyancy frequency and shear [s-2]
  real :: kappa(nz+1), kappa_0(nz+1) ! The diffusivity and a zero diffusivity [m2 s-1]
  real :: K_Q(nz+1) ! The ratio of kappa to TKE [s]
  real :: tke(nz+1) ! The TKE [m2 s-2]
  integer :: n

  allocate(CS) ; call set_default_CS(CS) ; CS%kappa_tol_err = 1.0e-6
  call set_up_fixtures(nz, GV, US, EOS)
  call set_up_fkt_grid(nz, dz, Idz, h_Int, dz_Int, dz_h_Int, I_L2)
  call set_up_column_grid(nz, dz, I_dz_int, dbT, dbS)
  h(:) = dz ; u(:) = u0(:) ; v(:) = v0(:) ; T(:) = T0(:) ; S(:) = S0(:)
  K_Q(:) = 0.0 ; kappa(:) = CS%kappa_seed ; kappa_0(:) = 0.0 ; kappa_avg(:) = 0.0
  do n=1,nsteps
    call calculate_projected_state(kappa_0, u, v, T, S, 0.0, nz, h, I_dz_int, dbT, dbS, 0.0, ut, vt, Tt, St, &
                                   N2, S2, GV, US)
    call find_kappa_tke(N2, S2, kappa, Idz, h_Int, dz_Int, dz_h_Int, I_L2, f2_test, nz, CS, GV, US, K_Q, tke, kappa)
    kappa_avg(:) = kappa_avg(:) + kappa(:) / real(nsteps)
    call calculate_projected_state(kappa, u, v, T, S, dt/real(nsteps), nz, h, I_dz_int, dbT, dbS, 0.0, &
                                   ut, vt, Tt, St, N2, S2, GV, US)
    u(:) = ut(:) ; v(:) = vt(:) ; T(:) = Tt(:) ; S(:) = St(:)
  enddo
  deallocate(CS) ; call unit_scaling_end(US)
end subroutine small_step_kappa

!> With USE_RESTRICTIVE_TOLERANCE_CHECK the time steps of kappa_shear_column are limited by kappa_tol_err, so
!! that its time-averaged kappa converges to that of an independent small-step integration of the same column
!! (small_step_kappa) as kappa_tol_err is reduced.  The column of test_column_iteration_controls (Ri = 0.004, 6 h)
!! is used.  The small-step column integrals of kappa with 216, 2160 and 21600 steps are 0.2391, 0.2323 and
!! 0.2317 m2 s-1, and the column with the restrictive check gives 0.260, 0.2415 and 0.2347 m2 s-1 for
!! kappa_tol_err = 1e-2, 1e-3 and 1e-4 (with enough iterations), while the default check gives about 1.2 m2 s-1.
subroutine test_column_restrictive_check(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: ka(nz+1), ta(nz+1), tk(nz+1), n2i(nz+1), s2i(nz+1), n2m(nz+1), s2m(nz+1) ! Results [various]
  real :: k_ref(nz+1) ! The time-averaged kappa from the small-step integration [m2 s-1]
  real :: err(3) ! The fractional errors of the column integral of kappa [nondim]
  real :: tol(3) ! The values of kappa_tol_err [nondim]
  integer :: n

  call linear_column(nz, 4.0, 0.05, 1.0e-5, h, u, v, T, S)
  call small_step_kappa(nz, 4.0, u, v, T, S, 21600.0, 2160, k_ref)
  allocate(CS)
  tol = [1.0e-2, 1.0e-3, 1.0e-4]
  do n=1,3
    call set_default_CS(CS)
    CS%restrictive_tolerance_check = .true. ; CS%kappa_tol_err = tol(n) ; CS%max_KS_it = 400
    call solve_column(nz, h, u, v, T, S, 21600.0, CS, ka, ta, tk, n2i, s2i, n2m, s2m)
    call check_nonnegative_finite(error, ka, "kappa with the restrictive check")
    err(n) = abs(sum(ka) - sum(k_ref)) / sum(k_ref)
  enddo
  call check(error, (err(2) < err(1)) .and. (err(3) < err(2)), &
             more="the restrictive check converges as kappa_tol_err is reduced")
  call check_real(error, err(1), 0.0, more="error with the restrictive check and kappa_tol_err = 1e-2", thr=0.2)
  call check_real(error, err(3), 0.0, more="error with the restrictive check and kappa_tol_err = 1e-4", thr=0.03)
  deallocate(CS)
end subroutine test_column_restrictive_check

!> Increasing the length-scale rescaling lz_rescale, which weakens the damping by nearby boundaries (I_L2_bdry is
!! divided by lz_rescale**2), increases the diffusivity substantially in a thin mixing column.
subroutine test_column_lz_rescale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: ka(nz+1), ta(nz+1), tk(nz+1), n2i(nz+1), s2i(nz+1), n2m(nz+1), s2m(nz+1) ! The reference results
  real :: kb(nz+1), tb(nz+1)  ! The results with a different rescaling
  integer :: K

  allocate(CS) ; call set_default_CS(CS)
  call linear_column(nz, 4.0, 0.02, 4.0e-6, h, u, v, T, S)
  call solve_column(nz, h, u, v, T, S, 900.0, CS, ka, ta, tk, n2i, s2i, n2m, s2m)
  CS%lz_rescale = 3.0
  call solve_column(nz, h, u, v, T, S, 900.0, CS, kb, tb, tk, n2i, s2i, n2m, s2m)
  ! The boundary length term limits the mixing in this column, so that the larger length scale more than doubles
  ! kappa (from a maximum of 0.166 to 0.382 m2 s-1, and from a column sum of 1.01 to 2.51 m2 s-1), and the checks
  ! require a change by at least a factor of 1.5, far more than round-off or the iteration tolerance.
  call check(error, maxval(kb) > 1.5*maxval(ka), more="max kappa with lz_rescale = 3 ("//to_string(maxval(kb))// &
             ") exceeds 1.5 times the value for 1 ("//to_string(maxval(ka))//")")
  call check(error, sum(kb) > 1.5*sum(ka), more="summed kappa with lz_rescale = 3 ("//to_string(sum(kb))// &
             ") exceeds 1.5 times the value for 1 ("//to_string(sum(ka))//")")
  deallocate(CS)
end subroutine test_column_lz_rescale

!> For two layers with only the middle interface mixing for T and S, and with a bottom diffusivity that applies a
!! no-slip condition to the velocities, the implicit solution for the velocities is that of the 2 x 2 system
!!   (dz1 + a) u1 - a u2 = dz1 u01  and  -a u1 + (dz2 + a + b) u2 = dz2 u02,
!! with a = dt kappa(2) I_dz(2) and b = dt kappa(3) I_dz(3), while T and S have insulating boundaries, so b does not
!! change them.  Note that within kappa_shear_column the bottom diffusivity that calculate_projected_state sees is
!! always 0, because find_kappa_tke sets kappa(nz+1) = 0, so this no-slip condition is only used directly; whether
!! the shear-driven mixing was meant to see a no-slip bottom is not clear from the code, so it is not tested.
subroutine test_project_two_layer_noslip(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  real :: dz(2), Idz(3), kappa(3), dbT(3), dbS(3) ! Layer thicknesses, inverse spacings and inputs [various]
  real :: u0(2), v0(2), T0(2), S0(2), u(2), v(2), T(2), Sal(2), N2(3), S2(3) ! The state and outputs [various]
  real :: dt, a, b ! The time step [s] and the couplings across the middle interface and the bottom [m]
  real :: det ! The determinant of the 2 x 2 system for the velocities [m2]
  real :: ue(2), ve(2) ! The expected velocities [m s-1]
  real :: f, w1, w2, mean_T ! The reduction factor of differences, the thickness weights [nondim] and mean T [degC]

  call set_up_fixtures(2, GV, US, EOS)
  dz = [2., 6.] ; Idz = [1., 2./8., 1./3.] ; kappa = [0., 0.5, 0.6] ; dt = 10.0
  dbT = 2.0 ; dbS = -3.0
  u0 = [1.0, -0.5] ; v0 = [0.3, 0.9] ; T0 = [15., 12.] ; S0 = [35., 34.]
  call calculate_projected_state(kappa, u0, v0, T0, S0, dt, 2, dz, Idz, dbT, dbS, 0.0, u, v, T, Sal, N2, S2, GV, US)

  a = dt * (kappa(2) * Idz(2)) ! = 1.25 m
  b = dt * (kappa(3) * Idz(3)) ! = 2 m
  det = (dz(1) + a) * (dz(2) + a + b) - a**2
  ue(1) = (dz(1)*u0(1) * (dz(2) + a + b) + a * dz(2)*u0(2)) / det
  ue(2) = ((dz(1) + a) * dz(2)*u0(2) + a * dz(1)*u0(1)) / det
  ve(1) = (dz(1)*v0(1) * (dz(2) + a + b) + a * dz(2)*v0(2)) / det
  ve(2) = ((dz(1) + a) * dz(2)*v0(2) + a * dz(1)*v0(1)) / det
  call check_real_array(error, u, ue, more="u with a no-slip bottom", thr=1.e-14)
  call check_real_array(error, v, ve, more="v with a no-slip bottom", thr=1.e-14)
  call check_real(error, S2(2), ((ue(1)-ue(2))**2 + (ve(1)-ve(2))**2) * Idz(2)**2, more="S2 with a no-slip bottom", &
                  thr=1.e-14)
  ! The tracers are as in the closed form without the bottom diffusivity.
  f = 1.0 / (1.0 + a * ((1.0/dz(1)) + (1.0/dz(2))))
  w1 = dz(1) / (dz(1) + dz(2)) ; w2 = dz(2) / (dz(1) + dz(2))
  mean_T = w1*T0(1) + w2*T0(2)
  call check_real_array(error, T, [mean_T + w2*f*(T0(1) - T0(2)), mean_T - w1*f*(T0(1) - T0(2))], &
                        more="T is insulated at the bottom", thr=1.e-13)
  call unit_scaling_end(US)
end subroutine test_project_two_layer_noslip

!> Find the largest residuals of the discrete kappa and TKE equations that find_kappa_tke solves, evaluated from
!! the documented equations with the returned diffusivity and TKE, normalized by the largest kappa source term,
!! h_Int K_src, and the largest shear production of TKE, h_Int kappa S2.  The kappa residual is only evaluated at
!! interfaces with a nonzero diffusivity, because the diffusivity is truncated to 0 where it would be smaller
!! than kappa_trunc.  The equations at interface K are
!!   h_Int (K_src - I_Ld2 kappa) + Idz(k-1) (kappa(K-1) - kappa(K)) - Idz(k) (kappa(K) - kappa(K+1)) = 0, with
!!   I_Ld2 = dz_h_Int (N2 / lambda^2 + f2) / TKE + I_L2_bdry, and
!!   h_Int (dz_h_Int ((kappa + kappa_0) S2 - kappa N2) - (TKE - TKE_bg) sqrt(C_N^2 N2 + C_S^2 S2))
!!     - aQ(k) (TKE(K) - TKE(K+1)) + aQ(k-1) (TKE(K-1) - TKE(K)) = 0, with aQ(k) = (mean kappa + kappa_0) Idz(k).
subroutine fkt_residuals(error, CS, nz, N2, S2, Idz, h_Int, dz_h_Int, I_L2, f2, kappa, tke, res_K, res_Q)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  type(Kappa_shear_CS), intent(in) :: CS !< The kappa shear control structure
  integer, intent(in)  :: nz             !< The number of layers
  real,    intent(in)  :: N2(nz+1)       !< The squared buoyancy frequency [s-2]
  real,    intent(in)  :: S2(nz+1)       !< The squared shear [s-2]
  real,    intent(in)  :: Idz(nz)        !< The inverse layer thicknesses [m-1]
  real,    intent(in)  :: h_Int(nz+1)    !< The thicknesses associated with interfaces [m]
  real,    intent(in)  :: dz_h_Int(nz+1) !< The ratio of distance to thickness [nondim]
  real,    intent(in)  :: I_L2(nz+1)     !< The inverse squared distance to the boundaries [m-2]
  real,    intent(in)  :: f2             !< The squared Coriolis parameter [s-2]
  real,    intent(in)  :: kappa(nz+1)    !< The diffusivity from find_kappa_tke [m2 s-1]
  real,    intent(in)  :: tke(nz+1)      !< The TKE from find_kappa_tke [m2 s-2]
  real,    intent(out) :: res_K          !< The normalized residual of the kappa equation [nondim]
  real,    intent(out) :: res_Q          !< The normalized residual of the TKE equation [nondim]
  real :: Rc        ! The critical Richardson number [nondim]
  real :: ksrc      ! The kappa source [s-1]
  real :: I_Ld2     ! The inverse squared decay length [m-2]
  real :: aQ_a, aQ_b ! The TKE couplings above and below an interface [m s-1]
  real :: decay     ! The TKE decay rate [s-1]
  real :: err_K, norm_K ! The largest kappa residual and source [m s-1]
  real :: err_Q, norm_Q ! The largest TKE residual and production [m3 s-3]
  integer :: K

  Rc = CS%RiNo_crit
  err_K = 0.0 ; norm_K = 0.0 ; err_Q = 0.0 ; norm_Q = 0.0
  do K=2,nz
    ksrc = 0.0
    if (N2(K) < Rc*S2(K)) ksrc = (2.0 * CS%Shearmix_rate * sqrt(S2(K))) * &
                                 ((Rc*S2(K) - N2(K)) / (Rc*S2(K) + CS%FRi_curvature*N2(K)))
    norm_K = max(norm_K, h_Int(K)*ksrc)
    norm_Q = max(norm_Q, h_Int(K)*(dz_h_Int(K)*(kappa(K)*S2(K))))
    if (kappa(K) > 0.0) then
      I_Ld2 = dz_h_Int(K) * (N2(K) / CS%lambda**2 + f2) / tke(K) + I_L2(K)
      err_K = max(err_K, abs(h_Int(K)*(ksrc - I_Ld2*kappa(K)) + Idz(K-1)*(kappa(K-1) - kappa(K)) - &
                             Idz(K)*(kappa(K) - kappa(K+1))))
    endif
    aQ_a = (0.5*(kappa(K-1) + kappa(K)) + CS%kappa_0) * Idz(K-1)
    aQ_b = (0.5*(kappa(K) + kappa(K+1)) + CS%kappa_0) * Idz(K)
    decay = sqrt(CS%C_N**2 * N2(K) + CS%C_S**2 * S2(K))
    err_Q = max(err_Q, abs(h_Int(K)*(dz_h_Int(K)*((kappa(K) + CS%kappa_0)*S2(K) - kappa(K)*N2(K)) - &
                                     (tke(K) - CS%TKE_bg)*decay) - &
                           (aQ_b*(tke(K) - tke(K+1)) - aQ_a*(tke(K-1) - tke(K)))))
  enddo
  res_K = 0.0 ; res_Q = 0.0
  if ((norm_K > 0.0) .and. (norm_Q > 0.0)) then
    res_K = err_K / norm_K ; res_Q = err_Q / norm_Q
  else
    call fail(error, "fkt_residuals: the column has no kappa source or no shear production")
  endif
end subroutine fkt_residuals

!> With a tight tolerance the diffusivity and TKE that find_kappa_tke returns satisfy the discrete kappa and TKE
!! equations (see fkt_residuals) to round-off, for 1 m and 20 m layers that mix throughout, and for a column that
!! mixes only in its interior, where the solver truncates the diffusivity to 0 above and below the mixing and
!! works on part of the column in its Newton's method iterations.  With the default tolerance of 0.1 the TKE
!! equation is only satisfied to about 1e-2, so the tolerance is tightened to 1e-6 here.
subroutine test_fkt_residuals(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real :: N2(nz+1), S2(nz+1), kappa_in(nz+1), Idz(nz), h_Int(nz+1), dz_Int(nz+1), dz_h_Int(nz+1), I_L2(nz+1) ! Inputs
  real :: K_Q(nz+1), tke(nz+1), kappa(nz+1), ksrc(nz+1), lsrc(nz+1) ! Outputs
  real :: dz_set(3) ! The layer thicknesses of the cases [m]
  real :: res_K, res_Q ! The normalized residuals of the two equations [nondim]
  integer :: n, K

  call set_up_fixtures(nz, GV, US, EOS)
  allocate(CS) ; call set_default_CS(CS)
  CS%kappa_tol_err = 1.0e-6
  dz_set = [1.0, 20.0, 4.0]
  do n=1,3
    call set_up_fkt_grid(nz, dz_set(n), Idz, h_Int, dz_Int, dz_h_Int, I_L2)
    S2 = 1.0e-4 ; N2 = 1.0e-6 ! Ri = 0.01
    ! In the third case only interfaces 5 to 7 have Ri = 0.05 < Ri_crit, and the rest have Ri = 2.
    if (n == 3) then ; N2 = 2.0e-4 ; N2(5:7) = 5.0e-6 ; endif
    S2(1) = 0. ; S2(nz+1) = 0. ; N2(1) = 0. ; N2(nz+1) = 0.
    kappa_in = CS%kappa_seed ; K_Q = 0.0
    call find_kappa_tke(N2, S2, kappa_in, Idz, h_Int, dz_Int, dz_h_Int, I_L2, f2_test, nz, CS, GV, US, K_Q, tke, &
                        kappa, ksrc, lsrc)
    if (n == 3) then
      call check(error, (kappa(2) == 0.0) .and. (kappa(nz) == 0.0) .and. (minval(kappa(5:7)) > 0.0), &
                 more="the third case mixes only in the interior")
    else
      call check(error, minval(kappa(2:nz)) > 0.0, more="case "//to_string(n)//" mixes at all interior interfaces")
    endif
    call fkt_residuals(error, CS, nz, N2, S2, Idz, h_Int, dz_h_Int, I_L2, f2_test, kappa, tke, res_K, res_Q)
    call check_real(error, res_K, 0.0, more="residual of the kappa equation, case "//to_string(n), thr=1.0e-10)
    call check_real(error, res_Q, 0.0, more="residual of the TKE equation, case "//to_string(n), thr=1.0e-10)
    ! The diffusivity is either 0 or at least kappa_trunc.
    do K=1,nz+1
      if (kappa(K) > 0.0) call check(error, kappa(K) >= CS%kappa_trunc, &
                                     more="kappa("//to_string(K)//") is not below kappa_trunc, case "//to_string(n))
    enddo
  enddo
  deallocate(CS) ; call unit_scaling_end(US)
end subroutine test_fkt_residuals

!> Set the inverse spacings of the layer centers and the buoyancy derivatives that kappa_shear_column uses for a
!! Boussinesq column of nz layers of thickness dz with the linear equation of state of these tests.
subroutine set_up_column_grid(nz, dz, I_dz_int, dbT, dbS)
  integer, intent(in)  :: nz  !< The number of layers
  real,    intent(in)  :: dz  !< The thickness of each layer [m]
  real,    intent(out) :: I_dz_int(nz+1) !< The inverse distances between layer centers [m-1]
  real,    intent(out) :: dbT(nz+1) !< The buoyancy derivative with temperature [m s-2 degC-1]
  real,    intent(out) :: dbS(nz+1) !< The buoyancy derivative with salinity [m s-2 ppt-1]

  I_dz_int(:) = 1.0 / dz ; I_dz_int(1) = 2.0 / dz ; I_dz_int(nz+1) = 2.0 / dz
  ! These are found in the same way as in the equation of state, so that they have the same round-off.
  dbT(:) = 0.2 * (g_earth / rho0) ; dbS(:) = -(0.8 * (g_earth / rho0))
end subroutine set_up_column_grid

!> With a single permitted iteration (max_KS_it = 1) kappa_shear_column takes the whole time step at once with
!! a predictor-corrector step, which is reproduced here with the public kernels that it calls: the kappa from
!! the initial state (kappa_out), a prediction of kappa (kappa_pred) after a step with kappa_out, a correction
!! after a step with the mean of the two (kappa_mid), and the averages of the final estimates.  The time-averaged
!! kappa and TKE are the means of the initial and corrected estimates, and the averaged N2 and S2 are those after
!! the step with kappa_mid.  Without background diffusion the initial state is the input state.
subroutine test_column_one_iteration(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US
  type(EOS_type) :: EOS
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real, parameter :: dz = 4.0 ! The layer thickness [m]
  real, parameter :: dt = 900.0 ! The time step [s]
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: ka(nz+1), ta(nz+1), tk(nz+1), n2i(nz+1), s2i(nz+1), n2m(nz+1), s2m(nz+1) ! Results [various]
  real :: Idz(nz), h_Int(nz+1), dz_Int(nz+1), dz_h_Int(nz+1), I_L2(nz+1), I_dz_int(nz+1) ! The grid [various]
  real :: dbT(nz+1), dbS(nz+1) ! The buoyancy derivatives [m s-2 degC-1] and [m s-2 ppt-1]
  real :: N2(nz+1), S2(nz+1) ! The squared buoyancy frequency and shear [s-2]
  real :: kap0(nz+1), K_Q(nz+1), K_Q_tmp(nz+1) ! The seed diffusivity [m2 s-1] and kappa/TKE [s]
  real :: tke(nz+1), tke_pred(nz+1) ! The initial and predicted TKE [m2 s-2]
  real :: kappa_out(nz+1), kappa_pred(nz+1), kappa_mid(nz+1) ! Estimates of the diffusivity [m2 s-1]
  real :: ksrc(nz+1), lsrc(nz+1) ! The kappa source and local source [s-1]
  real :: ut(nz), vt(nz), Tt(nz), St(nz) ! The projected state [various]
  integer :: K, ks, ke

  allocate(CS) ; call set_default_CS(CS)
  CS%max_KS_it = 1 ; CS%kappa_0 = 0.0
  call linear_column(nz, dz, 0.02, 0.05*0.02**2, h, u, v, T, S)
  call solve_column(nz, h, u, v, T, S, dt, CS, ka, ta, tk, n2i, s2i, n2m, s2m)

  call set_up_fixtures(nz, GV, US, EOS)
  call set_up_fkt_grid(nz, dz, Idz, h_Int, dz_Int, dz_h_Int, I_L2)
  call set_up_column_grid(nz, dz, I_dz_int, dbT, dbS)
  kap0(:) = CS%kappa_seed ; K_Q(:) = 0.0 ; N2(:) = 0.0 ; S2(:) = 0.0
  ut = 0.0 ; vt = 0.0 ; Tt = 0.0 ; St = 0.0
  call calculate_projected_state(kap0, u, v, T, S, 0.0, nz, h, I_dz_int, dbT, dbS, 0.0, ut, vt, Tt, St, N2, S2, GV, US)
  call check_real_array(error, n2i, N2, more="initial N2", thr=1.e-12*maxval(N2))
  call check_real_array(error, s2i, S2, more="initial S2", thr=1.e-12*maxval(S2))
  call find_kappa_tke(N2, S2, kap0, Idz, h_Int, dz_Int, dz_h_Int, I_L2, f2_test, nz, CS, GV, US, K_Q, tke, kappa_out, &
                      ksrc, lsrc)
  call check(error, minval(kappa_out(2:nz)) > 0.0, more="the column mixes at all interior interfaces")
  if (allocated(error)) then ; deallocate(CS) ; call unit_scaling_end(US) ; return ; endif
  ks = 2 ; ke = nz
  call calculate_projected_state(kappa_out, u, v, T, S, dt, nz, h, I_dz_int, dbT, dbS, 0.0, ut, vt, Tt, St, N2, S2, &
                                 GV, US, ks_int=ks, ke_int=ke)
  K_Q_tmp(:) = K_Q(:)
  call find_kappa_tke(N2, S2, kappa_out, Idz, h_Int, dz_Int, dz_h_Int, I_L2, f2_test, nz, CS, GV, US, K_Q_tmp, &
                      tke_pred, kappa_pred)
  kappa_mid(:) = 0.5*(kappa_out(:) + kappa_pred(:))
  call calculate_projected_state(kappa_mid, u, v, T, S, dt, nz, h, I_dz_int, dbT, dbS, 0.0, ut, vt, Tt, St, N2, S2, &
                                 GV, US, ks_int=ks, ke_int=ke)
  call find_kappa_tke(N2, S2, kappa_out, Idz, h_Int, dz_Int, dz_h_Int, I_L2, f2_test, nz, CS, GV, US, K_Q, &
                      tke_pred, kappa_pred)
  call check_real_array(error, ka, [(0.5*(kappa_out(K) + kappa_pred(K)), K=1,nz+1)], &
                        more="kappa_avg is the mean of the initial and corrected kappa", thr=1.e-14*maxval(ka))
  call check_real_array(error, ta, [(0.5*(tke_pred(K) + tke(K)), K=1,nz+1)], &
                        more="tke_avg is the mean of the initial and corrected TKE", thr=1.e-14*maxval(ta))
  call check_real_array(error, tk, tke, more="tke is the initial estimate", thr=1.e-14*maxval(tke))
  ! The column recovers the velocities and tracers by dividing their integrals by the thicknesses, and the
  ! resulting round-off in T is amplified in the small differences that give N2, hence the larger tolerance.
  call check_real_array(error, n2m, N2, more="N2_mean is N2 after the corrector step", thr=1.e-11*maxval(N2))
  call check_real_array(error, s2m, S2, more="S2_mean is S2 after the corrector step", thr=1.e-11*maxval(S2))
  deallocate(CS) ; call unit_scaling_end(US)
end subroutine test_column_one_iteration

!> The time-averaged results of a sheared and stratified column with Ri = 0.05 that mixes at every interior
!! interface throughout the time step, with the default parameters, are compared with reference values from the
!! current code, to a relative tolerance of 1e-10, which is far below the 10% tolerance of the iteration, so that
!! any change of the answers of this kernel, including those in the time stepping of the iteration, is detected.
!! The values were checked for plausibility: kappa and TKE are 0 and at the 1e-20 m2 s-2 floor at the boundaries
!! and symmetric about the middle of the column to within the iteration tolerance, and N2_mean and S2_mean are
!! below the initial N2 = 2e-5 s-2 and S2 = 4e-4 s-2, which the mixing reduces.
subroutine test_column_reference(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: ka(nz+1), ta(nz+1), tk(nz+1), n2i(nz+1), s2i(nz+1), n2m(nz+1), s2m(nz+1) ! Results [various]
  real, parameter :: kappa_ref(nz+1) = [ 0.0, & !< The reference time-averaged diffusivity [m2 s-1]
      4.0413766204775499e-02, 8.6107914425005150e-02, 1.2262348132644989e-01, 1.4569499394547564e-01, &
      1.5355288986339349e-01, 1.4569470334585333e-01, 1.2262288218636298e-01, 8.6106947075966805e-02, &
      4.0412205436994794e-02, 0.0 ]
  real, parameter :: tke_ref(nz+1) = [ 1.0e-20, & !< The reference time-averaged TKE [m2 s-2]
      6.6086345861400952e-03, 1.0255235897524586e-02, 1.2504049691176385e-02, 1.3784513176515249e-02, &
      1.4203302933904437e-02, 1.3784479674944627e-02, 1.2503977858927293e-02, 1.0255109508010262e-02, &
      6.6083786049212570e-03, 1.0e-20 ]
  real, parameter :: n2_ref(nz+1) = [ 0.0, & !< The reference time-averaged N2 [s-2]
      1.4842536092060004e-05, 1.2903341085432632e-05, 1.2151874592375551e-05, 1.1818611658676981e-05, &
      1.1721246960188448e-05, 1.1818617838740802e-05, 1.2151893129282068e-05, 1.2903401955391945e-05, &
      1.4842901060351290e-05, 0.0 ]
  real, parameter :: s2_ref(nz+1) = [ 0.0, & !< The reference time-averaged S2 [s-2]
      2.2030055634370650e-04, 1.6649588697377032e-04, 1.4766766726636847e-04, 1.3967907187423386e-04, &
      1.3738690922196823e-04, 1.3967861199937694e-04, 1.4766654407918426e-04, 1.6649346418477003e-04, &
      2.2029561394096024e-04, 0.0 ]

  allocate(CS) ; call set_default_CS(CS)
  call linear_column(nz, 4.0, 0.02, 0.05*0.02**2, h, u, v, T, S)
  call solve_column(nz, h, u, v, T, S, 900.0, CS, ka, ta, tk, n2i, s2i, n2m, s2m)
  call check_real_array(error, ka, kappa_ref, more="reference kappa_avg", thr=1.e-10*maxval(kappa_ref))
  call check_real_array(error, ta, tke_ref, more="reference tke_avg", thr=1.e-10*maxval(tke_ref))
  call check_real_array(error, n2m, n2_ref, more="reference N2_mean", thr=1.e-10*maxval(n2_ref))
  call check_real_array(error, s2m, s2_ref, more="reference S2_mean", thr=1.e-10*maxval(s2_ref))
  deallocate(CS)
end subroutine test_column_reference

!> Pin the time-averaged diffusivity, TKE, N2 and S2 of kappa_shear_column for a column of 20 layers of 4 m with
!! a shear layer (shear 0.04 s-1, Ri = 0.05) in the top 8 layers above a strongly stratified layer
!! (N2 = 1e-4 s-2) without shear, with a large background diffusivity (kappa_0 = 1e-4 m2 s-1) and a 6-hour time
!! step.  Unlike the column of test_column_reference, this one takes many substeps, so the choice of the substep
!! lengths (the tolerances and their margin) matters, the diffusivity nearly vanishes in the stratified layer and
!! increases again in the bottom boundary layer that the background diffusivity creates, and in some iterations
!! the diffusivity is truncated and tapered at the edges of the mixing zones.  The values are those of the code
!! when the test was written, so this test detects any change of the answers; the tolerance of 1e-9 of the
!! maximum allows for differences in roundoff between compilers.
subroutine test_column_reference_long(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 20 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: ka(nz+1), ta(nz+1), tk(nz+1), n2i(nz+1), s2i(nz+1), n2m(nz+1), s2m(nz+1) ! Results [various]
  real, parameter :: kappa_ref(nz+1) = [ 0.0, & !< The reference time-averaged diffusivity [m2 s-1]
      6.4861922198549147e-03, 1.3026661741926826e-02, 1.8042529469620597e-02, 2.1072288620395913e-02, &
      2.2153275685308720e-02, 2.0798679584231542e-02, 1.7382560074194902e-02, 1.2699228595149393e-02, &
      8.6064113053719755e-03, 5.4751329137927990e-03, 3.0198818947223794e-03, 1.6487787544038775e-03, &
      7.3016854239616119e-04, 1.8996014760863314e-04, 8.5977698017751140e-06, 1.6881941937729445e-05, &
      2.2884036427400331e-04, 7.4502075295489721e-04, 1.9289520763583836e-03, 0.0 ]
  real, parameter :: tke_ref(nz+1) = [ 9.9999999999999979e-21, & !< The reference time-averaged TKE [m2 s-2]
      1.5400898713307022e-03, 2.3685893416387537e-03, 2.8528252615295968e-03, 3.1019138035476203e-03, &
      3.1618959179858948e-03, 3.0139783747723924e-03, 2.6231677799673546e-03, 2.0362176905733319e-03, &
      1.4796679554682729e-03, 1.0002946188810635e-03, 5.9120623663192699e-04, 3.1731642341069024e-04, &
      1.3609104943354883e-04, 3.5132377968620271e-05, 2.9155063142872548e-06, 5.4430884823973787e-06, &
      5.5983816419426200e-05, 2.0519264616211878e-04, 4.6089753249212184e-04, 9.9999999999999979e-21 ]
  real, parameter :: n2_ref(nz+1) = [ 0.0, & !< The reference time-averaged N2 [s-2]
      2.2030618326420546e-05, 1.8275230894628619e-05, 2.3185755027208515e-05, 2.3617378841538338e-05, &
      2.2083746188936424e-05, 2.9760980826961442e-05, 3.1512877098193126e-05, 3.2925182652031135e-05, &
      5.9915639675156077e-05, 8.1534957394399648e-05, 1.0380991253284839e-04, 1.0491747207496861e-04, &
      1.1670749113673433e-04, 1.3456669017497037e-04, 1.2137137018419417e-04, 1.1141083913472749e-04, &
      9.0515523334300845e-05, 5.8197284585566225e-05, 1.9016918545791927e-05, 0.0 ]
  real, parameter :: s2_ref(nz+1) = [ 0.0, & !< The reference time-averaged S2 [s-2]
      1.0548459213793518e-04, 7.1008774126087623e-05, 9.7277017321429607e-05, 9.0665169386978036e-05, &
      7.3346650233422619e-05, 1.1131042649848702e-04, 1.0571798172618985e-04, 9.0180825740547249e-05, &
      2.1273439800620385e-04, 2.3684677963723962e-04, 1.8827487529782868e-04, 8.4027197404429988e-05, &
      4.6901613647650845e-05, 1.9975765866542654e-05, 1.1380751791595150e-06, 4.4562732733412941e-06, &
      4.8969429889467887e-05, 1.3006605267162880e-04, 7.0205019159474906e-05, 0.0 ]
  integer :: k

  allocate(CS) ; call set_default_CS(CS)
  CS%kappa_0 = 1.0e-4 ; CS%kappa_trunc = 0.01 * CS%kappa_0
  call linear_column(nz, 4.0, 0.04, 0.05*0.04**2, h, u, v, T, S)
  do k=9,nz
    u(k) = u(8)
    T(k) = T(8) - (1.0e-4 / dbuoy_dT) * (real(k-8) * 4.0)
  enddo
  call solve_column(nz, h, u, v, T, S, 21600.0, CS, ka, ta, tk, n2i, s2i, n2m, s2m)
  call check_real_array(error, ka, kappa_ref, more="long-step reference kappa_avg", thr=1.e-9*maxval(kappa_ref))
  call check_real_array(error, ta, tke_ref, more="long-step reference tke_avg", thr=1.e-9*maxval(tke_ref))
  call check_real_array(error, n2m, n2_ref, more="long-step reference N2_mean", thr=1.e-9*maxval(n2_ref))
  call check_real_array(error, s2m, s2_ref, more="long-step reference S2_mean", thr=1.e-9*maxval(s2_ref))
  deallocate(CS)
end subroutine test_column_reference_long

!> Solve the tridiagonal system of a time step of implicit diffusion of the field x0 in a column of nz layers of
!! thickness dz, with the coupling a(K) across interface K and no flux through the surface; a(nz+1) couples the
!! bottom layer to a value of 0 below the bottom, so that a(nz+1) > 0 is a no-slip condition.  This is a plain
!! Gaussian elimination of the system h x(k) + a(K) (x(k) - x(k-1)) + a(K+1) (x(k) - x(k+1)) = h x0(k).
subroutine implicit_diffusion(nz, dz, a, x0, x)
  integer, intent(in)  :: nz        !< The number of layers
  real,    intent(in)  :: dz        !< The layer thickness [m]
  real,    intent(in)  :: a(nz+1)   !< The couplings across interfaces [m]
  real,    intent(in)  :: x0(nz)    !< The initial field [A]
  real,    intent(out) :: x(nz)     !< The field after the time step [A]
  real :: diag(nz), upper(nz), rhs(nz) ! The diagonal [m], upper diagonal [m] and right-hand side [A m]
  real :: m ! An elimination factor [nondim]
  integer :: k

  do k=1,nz
    diag(k) = dz + a(k+1) ; if (k > 1) diag(k) = diag(k) + a(k)
    upper(k) = 0.0 ; if (k < nz) upper(k) = -a(k+1)
    rhs(k) = dz * x0(k)
  enddo
  do k=2,nz ! The lower diagonal element of row k is -a(k).
    m = -a(k) / diag(k-1)
    diag(k) = diag(k) - m * upper(k-1)
    rhs(k) = rhs(k) - m * rhs(k-1)
  enddo
  x(nz) = rhs(nz) / diag(nz)
  do k=nz-1,1,-1
    x(k) = (rhs(k) - upper(k) * x(k+1)) / diag(k)
  enddo
end subroutine implicit_diffusion

!> Before the shear mixing is found, kappa_shear_column applies a time step of the background diffusivity
!! kappa_0, with a no-slip bottom boundary condition for the velocities and insulating boundaries for T and S.
!! With a large background diffusivity, a uniform velocity and a strong stratification that does not mix, the
!! initial N2 and S2 are those of the state after that step, which is found here by solving the implicit
!! diffusion equations independently, and they include the shear of the bottom boundary layer.
subroutine test_column_background(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real, parameter :: dz = 4.0 ! The layer thickness [m]
  real, parameter :: dt = 900.0 ! The time step [s]
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: ka(nz+1), ta(nz+1), tk(nz+1), n2i(nz+1), s2i(nz+1), n2m(nz+1), s2m(nz+1) ! Results [various]
  real :: a_vel(nz+1), a_tr(nz+1) ! The couplings for the velocities and the tracers [m]
  real :: ue(nz), ve(nz), Te(nz) ! The expected state after the background diffusion [various]
  real :: N2e(nz+1), S2e(nz+1) ! The expected N2 and S2 [s-2]
  integer :: K

  allocate(CS) ; call set_default_CS(CS)
  CS%kappa_0 = 1.0e-2 ; CS%kappa_trunc = 1.0e-4
  call linear_column(nz, dz, 0.0, 1.0e-2, h, u, v, T, S)
  u(:) = 0.3 ; v(:) = -0.2
  call solve_column(nz, h, u, v, T, S, dt, CS, ka, ta, tk, n2i, s2i, n2m, s2m)
  ! The coupling is k0 dt / (distance between layer centers), and dz/2 to the no-slip bottom.
  a_tr(:) = (CS%kappa_0 * dt) / dz ; a_tr(1) = 0.0 ; a_tr(nz+1) = 0.0
  a_vel(:) = a_tr(:) ; a_vel(nz+1) = (CS%kappa_0 * dt) * (2.0 / dz)
  call implicit_diffusion(nz, dz, a_vel, u, ue)
  call implicit_diffusion(nz, dz, a_vel, v, ve)
  call implicit_diffusion(nz, dz, a_tr, T, Te)
  N2e(:) = 0.0 ; S2e(:) = 0.0
  do K=2,nz
    S2e(K) = ((ue(K-1) - ue(K))**2 + (ve(K-1) - ve(K))**2) / dz**2
    N2e(K) = max(0.0, dbuoy_dT * (Te(K-1) - Te(K)) / dz)
  enddo
  call check(error, S2e(nz) > 1.0e-5, more="the bottom boundary layer is sheared")
  call check_real_array(error, s2i, S2e, more="S2 after the background diffusion", thr=1.e-12*maxval(S2e))
  call check_real_array(error, n2i, N2e, more="N2 after the background diffusion", thr=1.e-12*maxval(N2e))
  call check_real_array(error, ka, [(0.0, K=1,nz+1)], more="no shear mixing", thr=0.)
  deallocate(CS)
end subroutine test_column_background

!> A column with a single layer has no interior interfaces, so there is no shear mixing and the TKE is at its
!! floor of 1e-20 m2 s-2.
subroutine test_column_single_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Kappa_shear_CS), pointer :: CS
  real :: h(1), u(1), v(1), T(1), S(1) ! The column [various]
  real :: ka(2), ta(2), tk(2), n2i(2), s2i(2), n2m(2), s2m(2) ! Results [various]

  allocate(CS) ; call set_default_CS(CS)
  h = 10.0 ; u = 0.5 ; v = -0.3 ; T = 15.0 ; S = 35.0
  call solve_column(1, h, u, v, T, S, 900.0, CS, ka, ta, tk, n2i, s2i, n2m, s2m)
  call check_real_array(error, ka, [0.0, 0.0], more="no diffusivity in a single layer", thr=0.)
  call check_real_array(error, ta, [1.0e-20, 1.0e-20], more="TKE at its floor in a single layer", thr=1.e-30)
  call check_real_array(error, n2i, [0.0, 0.0], more="no N2 in a single layer", thr=0.)
  call check_real_array(error, s2i, [0.0, 0.0], more="no S2 in a single layer", thr=0.)
  deallocate(CS)
end subroutine test_column_single_layer

!> Run kappa_shear_column on a non-Boussinesq column of nz layers of thickness dz [m], whose mass per unit area
!! is rho_c dz, so that the thicknesses in [H ~> kg m-2] are rho_c times those in m.  The diffusivities of the
!! control structure are scaled by rho_c, to be in [Pa s], and the diffusivity that is returned is in [Pa s].
subroutine solve_nonbous_column(nz, dz, rho_c, u, v, T, S, CS, kappa_avg, tke_avg, N2_init, N2_mean)
  integer, intent(in) :: nz  !< The number of layers
  real,    intent(in) :: dz  !< The layer thickness [m]
  real,    intent(in) :: rho_c !< The ratio of mass per unit area to thickness [kg m-3]
  real,    intent(in) :: u(nz) !< The zonal velocity [m s-1]
  real,    intent(in) :: v(nz) !< The meridional velocity [m s-1]
  real,    intent(in) :: T(nz) !< The temperature [degC]
  real,    intent(in) :: S(nz) !< The salinity [ppt]
  type(Kappa_shear_CS), pointer :: CS !< The kappa shear control structure, with diffusivities in [m2 s-1]
  real, intent(out) :: kappa_avg(nz+1) !< The time-averaged diffusivity [Pa s]
  real, intent(out) :: tke_avg(nz+1) !< The time-averaged TKE [m2 s-2]
  real, intent(out) :: N2_init(nz+1) !< The initial N2 [s-2]
  real, intent(out) :: N2_mean(nz+1) !< The time-averaged N2 [s-2]
  type(verticalGrid_type) :: GV ! The vertical grid
  type(unit_scale_type), pointer :: US ! The unit scaling
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  type(Kappa_shear_CS), pointer :: CSn ! A copy of the control structure with diffusivities in [Pa s]
  real, target :: T3d(1,1,nz) ! Temperature in the form that tv expects [degC]
  real :: hm(nz), dzl(nz) ! The layer masses [kg m-2] and thicknesses [m]
  real :: kappa(nz+1), tke(nz+1), S2_init(nz+1), S2_mean(nz+1) ! Other results [various]

  call set_up_fixtures(nz, GV, US, EOS)
  GV%Boussinesq = .false. ; GV%semi_Boussinesq = .false. ; GV%H_to_RZ = 1.0 ; GV%H_to_Z = 1.0 / rho0
  allocate(CSn) ; CSn = CS
  CSn%kappa_0 = rho_c * CS%kappa_0 ; CSn%kappa_seed = rho_c * CS%kappa_seed ; CSn%kappa_trunc = rho_c * CS%kappa_trunc
  T3d(1,1,:) = T(:)
  tv%T => T3d ; tv%eqn_of_state => EOS
  dzl(:) = dz ; hm(:) = rho_c * dz
  kappa(:) = CSn%kappa_seed
  call kappa_shear_column(kappa, tke, 900.0, nz, f2_test, 0.0, hm, dzl, u*hm, v*hm, T*hm, S*hm, kappa_avg, tke_avg, &
                          N2_init, S2_init, N2_mean, S2_mean, tv, CSn, GV, US)
  deallocate(CSn) ; call unit_scaling_end(US)
end subroutine solve_nonbous_column

!> In non-Boussinesq mode the buoyancy derivatives come from the specific volume, dbuoy_dT = g rho dSpV_dT =
!! 0.2 g / rho and dbuoy_dS = -0.8 g / rho for the linear equation of state at the interface density rho, so the
!! initial N2 is known in closed form when there is no background diffusion.  The equations are written in terms
!! of masses per unit area, so scaling the masses of all layers by 2, with the same thicknesses, scales the
!! diffusivities in [Pa s] by 2 and leaves the TKE and N2 unchanged.
subroutine test_column_nonbous(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real, parameter :: dz = 4.0 ! The layer thickness [m]
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: ka1(nz+1), ta1(nz+1), n2i1(nz+1), n2m1(nz+1) ! Results with a density of 1024 kg m-3 [various]
  real :: ka2(nz+1), ta2(nz+1), n2i2(nz+1), n2m2(nz+1) ! Results with twice the mass [various]
  real :: N2e(nz+1) ! The expected initial N2 [s-2]
  real :: rho_int ! The density at an interface [kg m-3]
  integer :: K

  allocate(CS) ; call set_default_CS(CS)
  call linear_column(nz, dz, 0.02, 0.05*0.02**2, h, u, v, T, S)
  do K=1,nz ; S(K) = 35.0 + 0.002*real(K) ; enddo ! Salinity increases downward, which is stable.
  CS%kappa_0 = 0.0
  call solve_nonbous_column(nz, dz, 1024.0, u, v, T, S, CS, ka1, ta1, n2i1, n2m1)
  N2e(:) = 0.0
  do K=2,nz
    rho_int = 1000.0 - 0.2*(0.5*(T(K-1) + T(K))) + 0.8*(0.5*(S(K-1) + S(K)))
    N2e(K) = (g_earth / rho_int) * (0.2*(T(K-1) - T(K)) - 0.8*(S(K-1) - S(K))) / dz
  enddo
  call check_real_array(error, n2i1, N2e, more="non-Boussinesq initial N2", thr=1.e-12*maxval(N2e))

  CS%kappa_0 = 1.0e-7
  call solve_nonbous_column(nz, dz, 1024.0, u, v, T, S, CS, ka1, ta1, n2i1, n2m1)
  call solve_nonbous_column(nz, dz, 2048.0, u, v, T, S, CS, ka2, ta2, n2i2, n2m2)
  call check(error, minval(ka1(2:nz)) > 0.0, more="the non-Boussinesq column mixes")
  call check_real_array(error, ka2, 2.0*ka1, more="diffusivity with twice the mass", thr=1.e-12*maxval(2.0*ka1))
  call check_real_array(error, ta2, ta1, more="TKE with twice the mass", thr=1.e-12*maxval(ta1))
  call check_real_array(error, n2i2, n2i1, more="initial N2 with twice the mass", thr=1.e-12*maxval(n2i1))
  call check_real_array(error, n2m2, n2m1, more="mean N2 with twice the mass", thr=1.e-12*maxval(n2m1))
  deallocate(CS)
end subroutine test_column_nonbous

!> Running kappa_shear_column with the depth, horizontal length, time and thickness units all rescaled by different
!! powers of 2 gives the same results in MKS units as the unscaled column, so that a conversion factor that is
!! missing or wrong in the kernels (such as L_to_Z in the shear, or the scaling of g/rho0) is detected.
subroutine test_column_rescaled(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Kappa_shear_CS), pointer :: CS, CSr ! The control structures for the unscaled and rescaled columns
  integer, parameter :: nz = 10 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: ka(nz+1), ta(nz+1), tk(nz+1), n2i(nz+1), s2i(nz+1), n2m(nz+1), s2m(nz+1) ! Unscaled results [various]
  real :: kb(nz+1), tb(nz+1), tkb(nz+1), n2ib(nz+1), s2ib(nz+1), n2mb(nz+1), s2mb(nz+1) ! Rescaled results [various]
  type(verticalGrid_type) :: GV ! The rescaled vertical grid
  type(unit_scale_type), pointer :: US ! The rescaled unit scaling
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, target :: T3d(1,1,nz) ! Temperature in the form that tv expects [degC]
  real :: hr(nz), dzr(nz), ur(nz), vr(nz) ! The rescaled thicknesses [H ~> m], [Z ~> m] and velocities [L T-1 ~> m s-1]
  real :: kappa(nz+1) ! The first guess at the diffusivity [H Z T-1 ~> m2 s-1]
  real :: m_to_Z, m_to_L, s_to_T, m_to_H ! The rescaling factors [Z m-1], [L m-1], [T s-1] and [H m-1]
  real :: HZ_T_to_m2_s ! The conversion of diffusivities to MKS [m2 T H-1 Z-1 s-1]
  integer :: k

  allocate(CS) ; call set_default_CS(CS)
  call linear_column(nz, 4.0, 0.02, 0.05*0.02**2, h, u, v, T, S)
  do k=1,nz ; v(k) = 0.01*sin(1.7*real(k)) ; enddo
  call solve_column(nz, h, u, v, T, S, 900.0, CS, ka, ta, tk, n2i, s2i, n2m, s2m)
  call check(error, minval(ka(2:nz)) > 0.0, more="the unscaled column mixes")

  m_to_Z = 2.0**11 ; m_to_L = 2.0**(-7) ; s_to_T = 2.0**5 ; m_to_H = 2.0**(-3)
  call set_up_fixtures(nz, GV, US, EOS)
  US%m_to_Z = m_to_Z ; US%Z_to_m = 1.0 / m_to_Z ; US%m_to_L = m_to_L ; US%L_to_m = 1.0 / m_to_L
  US%s_to_T = s_to_T ; US%T_to_s = 1.0 / s_to_T
  US%Z_to_L = US%Z_to_m * US%m_to_L ; US%L_to_Z = US%L_to_m * US%m_to_Z
  US%L_T_to_m_s = US%L_to_m * US%s_to_T ; US%m_s_to_L_T = US%m_to_L * US%T_to_s
  US%L_T2_to_m_s2 = US%L_to_m * US%s_to_T**2
  US%Z2_T_to_m2_s = US%Z_to_m**2 * US%s_to_T ; US%m2_s_to_Z2_T = US%m_to_Z**2 * US%T_to_s
  US%RL2_T2_to_Pa = US%R_to_kg_m3 * US%L_T_to_m_s**2 ; US%Pa_to_RL2_T2 = US%kg_m3_to_R * US%m_s_to_L_T**2
  GV%H_to_Z = m_to_Z / m_to_H ; GV%H_to_RZ = rho0 * GV%H_to_Z
  GV%g_Earth = g_earth * (m_to_L**2 / (m_to_Z * s_to_T**2)) ; GV%g_Earth_Z_T2 = g_earth * (m_to_Z / s_to_T**2)
  GV%g_Earth_rho_Bous = GV%g_Earth / rho0
  HZ_T_to_m2_s = s_to_T / (m_to_H * m_to_Z)

  allocate(CSr) ; call set_default_CS(CSr)
  CSr%kappa_0 = CS%kappa_0 / HZ_T_to_m2_s ; CSr%kappa_seed = CS%kappa_seed / HZ_T_to_m2_s
  CSr%kappa_trunc = CS%kappa_trunc / HZ_T_to_m2_s
  T3d(1,1,:) = T(:)
  tv%T => T3d ; tv%eqn_of_state => EOS
  hr(:) = h(:) * m_to_H ; dzr(:) = h(:) * m_to_Z
  ur(:) = u(:) * (m_to_L / s_to_T) ; vr(:) = v(:) * (m_to_L / s_to_T)
  kappa(:) = CSr%kappa_seed
  call kappa_shear_column(kappa, tkb, 900.0*s_to_T, nz, f2_test/s_to_T**2, 0.0, hr, dzr, ur*hr, vr*hr, T*hr, S*hr, &
                          kb, tb, n2ib, s2ib, n2mb, s2mb, tv, CSr, GV, US)
  call unit_scaling_end(US)
  call check_real_array(error, kb*HZ_T_to_m2_s, ka, more="rescaled kappa_avg [m2 s-1]", thr=1.e-12*maxval(ka))
  call check_real_array(error, tb*(s_to_T/m_to_Z)**2, ta, more="rescaled tke_avg [m2 s-2]", thr=1.e-12*maxval(ta))
  call check_real_array(error, tkb*(s_to_T/m_to_Z)**2, tk, more="rescaled tke [m2 s-2]", thr=1.e-12*maxval(tk))
  call check_real_array(error, n2ib*s_to_T**2, n2i, more="rescaled N2_init [s-2]", thr=1.e-12*maxval(n2i))
  call check_real_array(error, s2ib*s_to_T**2, s2i, more="rescaled S2_init [s-2]", thr=1.e-12*maxval(s2i))
  call check_real_array(error, n2mb*s_to_T**2, n2m, more="rescaled N2_mean [s-2]", thr=1.e-12*maxval(n2m))
  call check_real_array(error, s2mb*s_to_T**2, s2m, more="rescaled S2_mean [s-2]", thr=1.e-12*maxval(s2m))
  deallocate(CS, CSr)
end subroutine test_column_rescaled

!> The N2_mean and S2_mean that kappa_shear_column returns are documented as time averages over the time step, and
!! are posted as the N2_shear_mean and S2_shear_mean diagnostics ("averaged over timestep").  In a stratified column
!! with Ri = 1 > Ri_crit there is no shear mixing, so the state does not change after the initial step of
!! background diffusion, and the averages should be the initial N2 and S2.  They are 0, because the time of the
!! step without mixing is not added to the averages (#285), so this test fails until that is fixed.
subroutine test_column_mean_no_mixing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Kappa_shear_CS), pointer :: CS
  integer, parameter :: nz = 10 ! The number of layers
  real :: h(nz), u(nz), v(nz), T(nz), S(nz) ! The column [various]
  real :: ka(nz+1), ta(nz+1), tk(nz+1), n2i(nz+1), s2i(nz+1), n2m(nz+1), s2m(nz+1) ! Results [various]

  allocate(CS) ; call set_default_CS(CS)
  call linear_column(nz, 4.0, 0.02, 1.0*0.02**2, h, u, v, T, S)
  call solve_column(nz, h, u, v, T, S, 900.0, CS, ka, ta, tk, n2i, s2i, n2m, s2m)
  call check(error, maxval(ka) == 0.0, more="the column with Ri = 1 does not mix")
  call check(error, minval(n2i(2:nz)) > 0.0, more="the column is stratified")
  call check_real_array(error, n2m, n2i, more="N2_mean is the initial N2 without mixing (#285)", &
                        thr=1.e-12*maxval(n2i))
  call check_real_array(error, s2m, s2i, more="S2_mean is the initial S2 without mixing (#285)", &
                        thr=1.e-12*maxval(s2i))
  deallocate(CS)
end subroutine test_column_mean_no_mixing

end module MOM_kappa_shear_tests
