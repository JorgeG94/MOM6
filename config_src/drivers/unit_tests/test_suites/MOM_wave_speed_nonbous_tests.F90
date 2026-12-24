! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the baroclinic wave speed calculations in wave_speed and wave_speeds in the semi-Boussinesq and
!! fully non-Boussinesq modes of the model, in which the layer thicknesses are masses per unit area.
!!
!! The drivers of these tests run the model grid in one of these two modes, with and without dimensional
!! rescaling.  The columns are described by layer densities, which are either given directly as layer target
!! densities or set through the temperatures or salinities of an equation of state.  The formulas for the wave
!! speeds use the masses per unit area m of the layers as their thicknesses, with a reduced gravity per unit mass
!! g' in m4 kg-1 s-2, so that c^2 = g' m1 m2 / (m1 + m2) for two layers.  In the semi-Boussinesq mode
!! g' = g (rho2 - rho1) / rho0**2, which gives the speeds of the Boussinesq model for layers of thicknesses
!! m / rho0.  In the fully non-Boussinesq mode g' is g times the change in specific volume, g (1/rho1 - 1/rho2)
!! for layer target densities, or g (rho2 - rho1) / rho_int**2 with the linear equation of state, in which the
!! derivative of the specific volume is taken at the density rho_int of the interface between the two layers of
!! the column before any layers are merged.  The heights of the layers, which set the buoyancy frequency and the
!! horizontal velocity structures of wave_speeds, are m / rho0, or m times the layer-mean specific volume when
!! that is set.  Columns of uneven layers, merged columns and a nonlinear equation of state are compared with an
!! independent reference solver (bisection with a Sturm count for the eigenvalues and the three-term recurrence
!! of the rows for the structures).  Inputs are set in MKS units and results are compared in MKS units.
module MOM_wave_speed_nonbous_tests

use MOM_EOS, only : EOS_type, EOS_init, calculate_density, calculate_density_derivs
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_variables, only : thermo_var_ptrs
use MOM_wave_speed, only : wave_speed, wave_speeds, wave_speed_init, wave_speed_CS
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_bug_tests

!> The thermodynamic state and layer thicknesses for a test
type :: wave_state
  type(EOS_type) :: EOS                    !< The equation of state
  type(thermo_var_ptrs) :: tv              !< The thermodynamic state
  real, allocatable :: T(:,:,:)            !< Temperature [C ~> degC]
  real, allocatable :: S(:,:,:)            !< Salinity [S ~> ppt]
  real, allocatable :: h(:,:,:)            !< Layer thicknesses [H ~> m or kg m-2]
end type wave_state

!> The outputs of wave_speeds
type :: ws_out
  real, allocatable :: w(:,:,:,:)   !< Vertical velocity profiles [nondim]
  real, allocatable :: u(:,:,:,:)   !< Horizontal velocity profiles [Z-1 ~> m-1]
  real, allocatable :: cn(:,:,:)    !< Wave speeds [L T-1 ~> m s-1]
  real, allocatable :: umax(:,:,:)  !< Maximum of u [Z-1 ~> m-1]
  real, allocatable :: ubot(:,:,:)  !< Bottom value of u [Z-1 ~> m-1]
  real, allocatable :: Nb(:,:)      !< Bottom buoyancy frequency [T-1 ~> s-1]
  real, allocatable :: iw2(:,:,:)   !< Integral of w^2 [H ~> m or kg m-2]
  real, allocatable :: iU2(:,:,:)   !< Integral of u^2 [H Z-2 ~> m-1 or kg m-4]
  real, allocatable :: iN2w2(:,:,:) !< Integral of N^2 w^2 [H T-2 ~> m s-2 or kg m-2 s-2]
end type ws_out

!> A reference solution for the baroclinic modes of a column of layers, in MKS units
type :: ref_modes
  real, allocatable :: c(:)     !< The speeds of the modes [m s-1]
  real, allocatable :: w(:,:)   !< The vertical velocity structures at the interfaces [nondim]
  real, allocatable :: u(:,:)   !< The horizontal velocity structures in the layers [m-1]
  real, allocatable :: iU2(:)   !< The integrals of u^2 over the mass of the column [kg m-4]
  real, allocatable :: iN2w2(:) !< The integrals of N^2 w^2 over the mass of the column [kg m-2 s-2]
  real, allocatable :: zc(:)    !< The mass per unit area above each interface [kg m-2]
  real, allocatable :: mc(:)    !< The masses per unit area of the layers [kg m-2]
  real :: Nb = 0.0              !< The buoyancy frequency at the bottom [s-1]
  real :: Mtot = 0.0            !< The mass per unit area of the column [kg m-2]
end type ref_modes

character(len=60), parameter :: eos_lines(4) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1035.', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8' ] !< The parameters of the linear equation of
                       !! state, in which the density of a layer is 1035 - 0.2 T + 0.8 S [kg m-3]
character(len=60), parameter :: eos_ts_lines(4) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8' ] !< The parameters of the linear equation of
                       !! state of the columns whose density is set by their salinity, 1000 - 0.2 T + 0.8 S [kg m-3]
real, parameter :: T_salt = 10.0 !< The temperature of the columns whose density is set by salinity [degC]
real, parameter :: pi = 4.0 * atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]

contains

!> Collect the tests of the wave speed calculations
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("two-layer first mode speed has the closed form", test_two_layer), &
    new_unittest("wave_speeds two-layer column has analytic structures", test_two_layer_structure), &
    new_unittest("uniform stratification gives the discrete cosine eigenvalues", test_uniform_modes), &
    new_unittest("convective and massless layers are merged", test_merging), &
    new_unittest("equivalent barotropic mode with monotonic N2", test_ebt_mono_N2), &
    new_unittest("backtracking merges and wave_speeds with layer densities", test_backtrack_merging), &
    new_unittest("all outputs of four modes against a reference solver", test_higher_modes), &
    new_unittest("layer heights from the layer-mean specific volume, with a halo", test_spv_heights), &
    new_unittest("WRIGHT_FULL equation of state with salinity and a merged layer", test_wright_salinity), &
    new_unittest("merging tolerances, the thin-layer limit and min_speed", test_merge_limits), &
    new_unittest("a thin layer at the bottom of a stable column is merged", test_thin_bottom_layer) ]
end subroutine collect_tests

!> Collect the tests of known bugs in the wave speed calculations, which fail until the bugs are fixed
subroutine collect_bug_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("wave_speed backtracking with layer densities and a thin layer (#430)", &
                 test_bug_backtrack_thin), &
    new_unittest("wave_speed backtracking tolerance with layer densities (#430)", &
                 test_bug_backtrack_tol) ]
end subroutine collect_bug_tests

!> The reference density of the model [kg m-3]
real function rho0_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  rho0_mks = fx%GV%Rho0 * fx%US%R_to_kg_m3
end function rho0_mks

!> The gravitational acceleration [m s-2]
real function g_mks(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  g_mks = fx%GV%g_Earth_Z_T2 * (fx%US%Z_to_m * fx%US%s_to_T**2)
end function g_mks

!> The fully non-Boussinesq mode of the model
logical function non_bous(fx)
  type(test_fixture_type), intent(in) :: fx !< The model setup

  non_bous = .not.(fx%GV%Boussinesq .or. fx%GV%semi_Boussinesq)
end function non_bous

!> The reduced gravity per unit mass per unit area across an interface between a layer of density rho_up above
!! one of density rho_dn, as it is used with layer thicknesses that are masses per unit area [m4 kg-1 s-2]
real function gprime_ref(fx, rho_up, rho_dn, use_EOS, rho_int)
  type(test_fixture_type), intent(in) :: fx      !< The model setup
  real,                    intent(in) :: rho_up  !< The density of the upper layer [kg m-3]
  real,                    intent(in) :: rho_dn  !< The density of the lower layer [kg m-3]
  logical,                 intent(in) :: use_EOS !< If true, the densities are from the linear equation of state
  real,          optional, intent(in) :: rho_int !< The density at which the derivative of the specific volume is
                                                 !! taken with the equation of state in the fully non-Boussinesq
                                                 !! mode, by default the mean of rho_up and rho_dn [kg m-3]
  real :: r_int ! The density at the interface [kg m-3]

  if (fx%GV%semi_Boussinesq) then
    gprime_ref = (g_mks(fx) * (rho_dn - rho_up)) / rho0_mks(fx)**2
  elseif (use_EOS) then
    r_int = 0.5 * (rho_up + rho_dn) ; if (present(rho_int)) r_int = rho_int
    gprime_ref = (g_mks(fx) * (rho_dn - rho_up)) / r_int**2
  else
    gprime_ref = (g_mks(fx) * (rho_dn - rho_up)) / (rho_up * rho_dn)
  endif
end function gprime_ref

!> The density of a layer below one of density rho_up that gives a reduced gravity gp, the inverse of gprime_ref
!! [kg m-3]
real function rho_below(fx, rho_up, gp, use_EOS, rho_int)
  type(test_fixture_type), intent(in) :: fx      !< The model setup
  real,                    intent(in) :: rho_up  !< The density of the upper layer [kg m-3]
  real,                    intent(in) :: gp      !< The reduced gravity per unit mass [m4 kg-1 s-2]
  logical,                 intent(in) :: use_EOS !< If true, the densities are from the linear equation of state
  real,                    intent(in) :: rho_int !< The density at which the derivative of the specific volume is
                                                 !! taken with the equation of state [kg m-3]

  if (fx%GV%semi_Boussinesq) then
    rho_below = rho_up + (gp * rho0_mks(fx)**2) / g_mks(fx)
  elseif (use_EOS) then
    rho_below = rho_up + (gp * rho_int**2) / g_mks(fx)
  else
    rho_below = 1.0 / (1.0 / rho_up - gp / g_mks(fx))
  endif
end function rho_below

!> The reduced gravities per unit mass across the interfaces of a column, with gp(1) = 0 at the surface
!! [m4 kg-1 s-2]
function gp_col(fx, rho, use_EOS, rho_int) result(gp)
  type(test_fixture_type), intent(in) :: fx         !< The model setup
  real,                    intent(in) :: rho(:)     !< The layer densities [kg m-3]
  logical,                 intent(in) :: use_EOS    !< If true, the densities are from the linear equation of state
  real,          optional, intent(in) :: rho_int(:) !< The densities at the interfaces at which the derivatives of
                                                    !! specific volume are taken, by default the means of the
                                                    !! densities above and below [kg m-3]
  real :: gp(size(rho)) !< The reduced gravity across each interface [m4 kg-1 s-2]
  integer :: K

  gp(1) = 0.0
  do K=2,size(rho)
    if (present(rho_int)) then
      gp(K) = gprime_ref(fx, rho(K-1), rho(K), use_EOS, rho_int(K))
    else
      gp(K) = gprime_ref(fx, rho(K-1), rho(K), use_EOS)
    endif
  enddo
end function gp_col

!> The densities of a column whose top layer has the density rho1 and whose interfaces have the given steps in
!! density [kg m-3] in the semi-Boussinesq mode, or in specific volume [1e-6 m3 kg-1] in the fully
!! non-Boussinesq mode, so that the reduced gravities with layer densities are proportional to the steps.
function rho_from_steps(fx, rho1, steps) result(rho)
  type(test_fixture_type), intent(in) :: fx       !< The model setup
  real,                    intent(in) :: rho1     !< The density of the top layer [kg m-3]
  real,                    intent(in) :: steps(:) !< The steps across the interfaces [kg m-3] or [1e-6 m3 kg-1]
  real :: rho(size(steps)+1) !< The layer densities [kg m-3]
  integer :: k

  rho(1) = rho1
  do k=2,size(rho)
    if (fx%GV%semi_Boussinesq) then
      rho(k) = rho(k-1) + steps(k-1)
    else
      rho(k) = 1.0 / (1.0 / rho(k-1) - 1.0e-6 * steps(k-1))
    endif
  enddo
end function rho_from_steps

!> The means of adjacent values, at the interfaces between layers, with 0 at the surface
function mids(v) result(vi)
  real, intent(in) :: v(:)      !< Layer values [A]
  real :: vi(size(v))           !< The means at the interfaces below the top one [A]
  integer :: K

  vi(1) = 0.0
  do K=2,size(v) ; vi(K) = 0.5 * (v(K-1) + v(K)) ; enddo
end function mids

!> Allocate the state of a test, point the thermodynamics at the equation of state if it is used, and
!! set every column to layers with the given masses and densities, which are set with the temperature of the
!! equation of state of eos_lines, the salinity of that of eos_ts_lines, or the layer target densities.
subroutine set_column(fx, st, mass, rho, use_EOS, salt)
  type(test_fixture_type),  intent(inout) :: fx      !< The model setup, with the parameters of the test
  type(wave_state), target, intent(inout) :: st      !< The state to set up
  real,                     intent(in)    :: mass(:) !< The layer masses per unit area [kg m-2]
  real,                     intent(in)    :: rho(:)  !< The layer densities [kg m-3]
  logical,                  intent(in)    :: use_EOS !< If true, set temperatures or salinities, otherwise
                                                     !! target densities
  logical,        optional, intent(in)    :: salt    !< If true, set the densities with the salinity of the
                                                     !! equation of state of eos_ts_lines at T_salt
  logical :: by_salt
  integer :: k

  by_salt = .false. ; if (present(salt)) by_salt = salt
  if (.not.allocated(st%h)) then
    allocate(st%T(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
    allocate(st%S(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
    allocate(st%h(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), source=0.0)
    call EOS_init(fx%PF, st%EOS, fx%US)
  endif
  if (use_EOS) then
    st%tv%eqn_of_state => st%EOS
    st%tv%T => st%T ; st%tv%S => st%S
  else
    nullify(st%tv%eqn_of_state) ; nullify(st%tv%T) ; nullify(st%tv%S)
  endif
  do k=1,fx%GV%ke
    st%h(:,:,k) = mass(k) * fx%GV%kg_m2_to_H
    if (use_EOS .and. by_salt) then
      st%T(:,:,k) = T_salt * fx%US%degC_to_C
      st%S(:,:,k) = ((rho(k) - (1000.0 - 0.2 * T_salt)) / 0.8) * fx%US%ppt_to_S
    elseif (use_EOS) then
      st%T(:,:,k) = ((1035.0 - rho(k)) / 0.2) * fx%US%degC_to_C
      st%S(:,:,k) = 0.0
    else
      fx%GV%Rlay(k) = rho(k) * fx%US%kg_m3_to_R
    endif
  enddo
end subroutine set_column

!> Allocate the outputs of wave_speeds in a ws_out type and calculate them
subroutine run_ws(fx, st, CS, nmodes, o, halo)
  type(test_fixture_type), intent(in)    :: fx     !< The model setup
  type(wave_state),        intent(in)    :: st     !< The thermodynamic state and layer thicknesses
  type(wave_speed_CS),     intent(in)    :: CS     !< The wave speed control structure
  integer,                 intent(in)    :: nmodes !< The number of modes
  type(ws_out),            intent(inout) :: o      !< The outputs of wave_speeds
  integer, optional,       intent(in)    :: halo   !< The halo size to pass to wave_speeds
  integer :: isd, ied, jsd, jed, nz

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  if (allocated(o%cn)) then ; if (size(o%cn, 3) /= nmodes) then
    deallocate(o%w, o%u, o%cn, o%umax, o%ubot, o%Nb, o%iw2, o%iU2, o%iN2w2)
  endif ; endif
  if (.not.allocated(o%cn)) then
    allocate(o%w(isd:ied,jsd:jed,nz+1,nmodes), o%u(isd:ied,jsd:jed,nz,nmodes))
    allocate(o%cn(isd:ied,jsd:jed,nmodes), o%umax(isd:ied,jsd:jed,nmodes), o%ubot(isd:ied,jsd:jed,nmodes))
    allocate(o%Nb(isd:ied,jsd:jed), o%iw2(isd:ied,jsd:jed,nmodes), o%iU2(isd:ied,jsd:jed,nmodes))
    allocate(o%iN2w2(isd:ied,jsd:jed,nmodes))
  endif
  call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, nmodes, o%cn, CS, o%w, o%u, o%umax, o%ubot, o%Nb, o%iw2, &
                   o%iU2, o%iN2w2, halo_size=halo)
end subroutine run_ws

!> Find the m-th smallest eigenvalue, and the eigenvector, of a tridiagonal matrix whose row k is
!! -sub(k) x(k-1) + dg(k) x(k) - sup(k) x(k+1) = lam x(k), with sub(k) sup(k-1) > 0, so that the matrix is similar
!! to a symmetric one.  The eigenvalue is found by bisection with the Sturm count of the eigenvalues below a
!! value, and the eigenvector, normalized so that x(1) = 1, by the three-term recurrence of the rows.  This is
!! a different method from that of MOM_wave_speed, which uses Newton iterations of the determinant and inverse
!! iteration for the eigenvector.
subroutine ref_eigen(sub, sup, dg, m, lam, x)
  real,    intent(in)  :: sub(:) !< The negated lower diagonal, with sub(1) = 0 [s2 m-2]
  real,    intent(in)  :: sup(:) !< The negated upper diagonal, whose last value is not used [s2 m-2]
  real,    intent(in)  :: dg(:)  !< The diagonal [s2 m-2]
  integer, intent(in)  :: m      !< The number of the eigenvalue, counted from the smallest
  real,    intent(out) :: lam    !< The eigenvalue [s2 m-2]
  real,    intent(out) :: x(:)   !< The eigenvector [nondim]
  real :: lo, hi, mid ! The bounds of the eigenvalue and their mean [s2 m-2]
  real :: q           ! The ratio of successive leading principal minors of the matrix minus mid [s2 m-2]
  integer :: n, k, it, nbelow

  n = size(dg)
  ! All eigenvalues are positive and smaller than the largest sum of the magnitudes in a row (Gershgorin).
  lo = 0.0 ; hi = 0.0
  do k=1,n ; hi = max(hi, dg(k) + abs(sub(k)) + abs(sup(k))) ; enddo
  do it=1,400
    mid = 0.5*(lo + hi)
    nbelow = 0 ; q = 1.0
    do k=1,n
      if (k == 1) then
        q = dg(1) - mid
      else
        if (q == 0.0) q = epsilon(mid) * mid
        q = (dg(k) - mid) - (sub(k) * sup(k-1)) / q
      endif
      if (q < 0.0) nbelow = nbelow + 1
    enddo
    if (nbelow >= m) then ; hi = mid ; else ; lo = mid ; endif
    if (hi - lo <= 2.0*epsilon(hi)*hi) exit
  enddo
  lam = 0.5*(lo + hi)
  x(1) = 1.0
  if (n > 1) x(2) = ((dg(1) - lam) * x(1)) / sup(1)
  do k=2,n-1
    x(k+1) = ((dg(k) - lam) * x(k) - sub(k) * x(k-1)) / sup(k)
  enddo
end subroutine ref_eigen

!> The squared buoyancy frequency at an interface as wave_speeds finds it from the reduced gravity per unit mass
!! and the masses and heights of the layers above and below the interface [s-2]
real function N2_ref(fx, gp, m_up, m_dn, dz_up, dz_dn)
  type(test_fixture_type), intent(in) :: fx    !< The model setup
  real,                    intent(in) :: gp    !< The reduced gravity per unit mass [m4 kg-1 s-2]
  real,                    intent(in) :: m_up  !< The mass per unit area of the layer above [kg m-2]
  real,                    intent(in) :: m_dn  !< The mass per unit area of the layer below [kg m-2]
  real,                    intent(in) :: dz_up !< The height of the layer above [m]
  real,                    intent(in) :: dz_dn !< The height of the layer below [m]

  if (fx%GV%semi_Boussinesq) then
    ! N2 = g (rho2 - rho1) / rho0 / dz, with the distance dz between the layer centers.
    N2_ref = (2.0 * rho0_mks(fx) * gp) / (dz_up + dz_dn)
  else
    ! N2 = g dSpV / dz * (mass between the layer centers / dz)
    N2_ref = (2.0 * gp * (m_up + m_dn)) / (dz_up + dz_dn)**2
  endif
end function N2_ref

!> Find the reference speeds and structures of the first nm baroclinic modes of a column of layers, with a rigid
!! lid and a flat bottom, normalized and integrated as in wave_speeds, in MKS units.  The interface displacements w
!! satisfy  (w(K-1) - w(K)) / (g'(K) m(k-1)) + (w(K+1) - w(K)) / (g'(K) m(k)) = -w(K) / c^2  at the interior
!! interfaces, with w = 0 at the top and bottom, and are normalized so that the trapezoidal integral of w^2 over
!! the masses of the layers is half the mass of the column, with w(2) > 0.  Then u = (w(k) - w(k+1)) / dz(k)
!! with the heights dz of the layers, and the buoyancy frequency N2_ref is extended to the top and bottom.
subroutine ref_wave_modes(fx, mass, gp, dz, nm, r)
  type(test_fixture_type), intent(in) :: fx      !< The model setup
  real,    intent(in)  :: mass(:) !< The masses per unit area of the layers [kg m-2]
  real,    intent(in)  :: gp(:)   !< The reduced gravity across the interfaces, gp(K) for K=2..nc [m4 kg-1 s-2]
  real,    intent(in)  :: dz(:)   !< The heights of the layers [m]
  integer, intent(in)  :: nm      !< The number of modes, at most nc-1
  type(ref_modes), intent(out) :: r !< The reference solution
  real :: sub(size(mass)-1), sup(size(mass)-1), dg(size(mass)-1) ! The matrix of the problem [s2 m-2]
  real :: x(size(mass)-1)  ! An eigenvector [nondim]
  real :: N2(size(mass)+1) ! The buoyancy frequency at the interfaces [s-2]
  real :: lam              ! An eigenvalue [s2 m-2]
  real :: w2               ! The integral of w^2 before normalization [kg m-2]
  integer :: nc, K, m

  nc = size(mass)
  allocate(r%c(nm), r%w(nc+1,nm), r%u(nc,nm), r%iU2(nm), r%iN2w2(nm), r%zc(nc+1), r%mc(nc))
  r%mc(:) = mass(:)
  r%zc(1) = 0.0
  do K=2,nc+1 ; r%zc(K) = r%zc(K-1) + mass(K-1) ; enddo
  r%Mtot = r%zc(nc+1)
  sub(:) = 0.0 ; sup(:) = 0.0
  do K=2,nc
    dg(K-1) = 1.0 / (gp(K) * mass(K-1)) + 1.0 / (gp(K) * mass(K))
    if (K > 2) sub(K-1) = 1.0 / (gp(K) * mass(K-1))
    sup(K-1) = 1.0 / (gp(K) * mass(K))
    N2(K) = N2_ref(fx, gp(K), mass(K-1), mass(K), dz(K-1), dz(K))
  enddo
  N2(1) = N2(2) ; N2(nc+1) = N2(nc)
  r%Nb = sqrt(N2(nc+1))
  do m=1,nm
    call ref_eigen(sub, sup, dg, m, lam, x)
    r%c(m) = 1.0 / sqrt(lam)
    r%w(1,m) = 0.0 ; r%w(2:nc,m) = x(1:nc-1) ; r%w(nc+1,m) = 0.0
    w2 = 0.0
    do K=1,nc ; w2 = w2 + 0.5*(r%w(K,m)**2 + r%w(K+1,m)**2) * mass(K) ; enddo
    r%w(:,m) = r%w(:,m) * sqrt((0.5 * r%Mtot) / w2)
    r%iU2(m) = 0.0 ; r%iN2w2(m) = 0.0
    do K=1,nc
      r%u(K,m) = (r%w(K,m) - r%w(K+1,m)) / dz(K)
      r%iU2(m) = r%iU2(m) + r%u(K,m)**2 * mass(K)
      r%iN2w2(m) = r%iN2w2(m) + 0.5*(r%w(K,m)**2 * N2(K) + r%w(K+1,m)**2 * N2(K+1)) * mass(K)
    enddo
  enddo
end subroutine ref_wave_modes

!> Find the reference speed and structure of the equivalent barotropic mode of a column of layers, as in
!! wave_speed: the pressure modes p satisfy  (p(k-1) - p(k)) / (g'(K) m(k)) + (p(k+1) - p(k)) / (g'(K+1) m(k))
!! = -p(k) / c^2, with no flux at the surface and p = -p(nc) one layer below the bottom, across a reduced gravity
!! equal to that of the deepest interface.  The structure is normalized by its surface value.
subroutine ref_ebt_mode(mass, gp, c, ms)
  real, intent(in)  :: mass(:) !< The masses per unit area of the layers [kg m-2]
  real, intent(in)  :: gp(:)   !< The reduced gravity across the interfaces, gp(K) for K=2..nc [m4 kg-1 s-2]
  real, intent(out) :: c       !< The speed of the mode [m s-1]
  real, intent(out) :: ms(:)   !< The structure of the mode in each layer [nondim]
  real :: sub(size(mass)), sup(size(mass)), dg(size(mass)) ! The matrix of the problem [s2 m-2]
  real :: lam ! The eigenvalue [s2 m-2]
  integer :: nc, k

  nc = size(mass)
  sub(:) = 0.0 ; sup(:) = 0.0
  do k=2,nc ; sub(k) = 1.0 / (gp(k) * mass(k)) ; enddo
  do k=1,nc-1 ; sup(k) = 1.0 / (gp(k+1) * mass(k)) ; enddo
  do k=1,nc-1 ; dg(k) = sub(k) + sup(k) ; enddo
  dg(nc) = 3.0 * sub(nc)
  call ref_eigen(sub, sup, dg, 1, lam, ms)
  c = 1.0 / sqrt(lam)
end subroutine ref_ebt_mode

!> The text of a small integer
function ichar_str(n) result(s)
  integer, intent(in) :: n !< The integer
  character(len=:), allocatable :: s !< Its text
  character(len=12) :: buf

  write(buf, '(i0)') n
  s = trim(buf)
end function ichar_str

!> Compare the outputs of wave_speeds at a point with a reference solution for the column of merged layers.  The
!! vertical velocities are linearly interpolated in mass to the interfaces of the model layers, and the horizontal
!! velocities of the model layers in each merged layer are compared through their mass-weighted sum.
subroutine check_ref(error, fx, o, i, j, h, grp, r, tol_c, tol_s, more, struct_modes)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type), intent(in) :: fx     !< The model setup
  type(ws_out),            intent(in) :: o      !< The outputs of wave_speeds
  integer,                 intent(in) :: i      !< The i-index of the point
  integer,                 intent(in) :: j      !< The j-index of the point
  real,                    intent(in) :: h(:)   !< The masses per unit area of the model layers [kg m-2]
  integer,                 intent(in) :: grp(:) !< The merged layer that contains each model layer
  type(ref_modes),         intent(in) :: r      !< The reference solution
  real,                    intent(in) :: tol_c  !< The relative tolerance of the speeds [nondim]
  real,                    intent(in) :: tol_s  !< The tolerance of the structures, relative to their
                                                !! magnitudes [nondim]
  character(len=*),        intent(in) :: more   !< A description of the case
  integer,       optional, intent(in) :: struct_modes(:) !< The modes whose structures are checked, by default all
  real :: wint(size(h)+1) ! The reference w at the model interfaces [nondim]
  real :: z               ! The mass per unit area above a model interface [kg m-2]
  real :: hu              ! The mass-weighted sum of u in a merged layer [kg m-3]
  real :: umax            ! The largest reference value of u for a mode [m-1]
  real :: Z_to_mks        ! The factor that converts the units of u to m-1 [m-1 Z]
  real :: H_to_mks        ! The factor that converts thicknesses to kg m-2 [kg m-2 H-1 ~> 1]
  character(len=:), allocatable :: mm ! The description of a mode
  integer :: m, K, kc, nm, n

  nm = size(r%c)
  Z_to_mks = fx%US%m_to_Z ; H_to_mks = fx%GV%H_to_kg_m2
  call check_real(error, o%Nb(i,j) * fx%US%s_to_T, r%Nb, thr=1.0e-12, rel=.true., more=more//": Nb")
  do m=1,nm
    mm = more//": mode "//ichar_str(m)
    call check_real(error, o%cn(i,j,m) * fx%US%L_T_to_m_s, r%c(m), thr=tol_c, rel=.true., more=mm//" speed")
  enddo
  do n=1,nm
    m = n ; if (present(struct_modes)) then ; if (n > size(struct_modes)) exit ; m = struct_modes(n) ; endif
    mm = more//": mode "//ichar_str(m)
    z = 0.0 ; kc = 1
    do K=1,size(h)+1
      if (K > 1) z = z + h(K-1)
      do while ((kc < size(r%mc)) .and. (z > r%zc(kc+1)))
        kc = kc + 1
      enddo
      wint(K) = r%w(kc,m) + (r%w(kc+1,m) - r%w(kc,m)) * ((z - r%zc(kc)) / r%mc(kc))
    enddo
    call check_real_array(error, o%w(i,j,:,m), wint, thr=tol_s, more=mm//" w")
    umax = maxval(abs(r%u(:,m)))
    do kc=1,size(r%mc)
      hu = 0.0
      do K=1,size(h) ; if (grp(K) == kc) hu = hu + h(K) * o%u(i,j,K,m) * Z_to_mks ; enddo
      call check_real(error, hu, r%mc(kc) * r%u(kc,m), thr=tol_s * umax * r%mc(kc), &
                      more=mm//" u in merged layer "//ichar_str(kc))
    enddo
    call check_real(error, o%umax(i,j,m) * Z_to_mks, umax, thr=tol_s, rel=.true., more=mm//" maximum of u")
    call check_real(error, o%ubot(i,j,m) * Z_to_mks, r%u(size(r%mc),m), thr=tol_s * umax, more=mm//" bottom u")
    call check_real(error, o%iw2(i,j,m) * H_to_mks, 0.5 * r%Mtot, thr=tol_s, rel=.true., &
                    more=mm//" integral of w^2")
    call check_real(error, o%iU2(i,j,m) * (H_to_mks * Z_to_mks**2), r%iU2(m), thr=tol_s, rel=.true., &
                    more=mm//" integral of u^2")
    call check_real(error, o%iN2w2(i,j,m) * (H_to_mks * fx%US%s_to_T**2), r%iN2w2(m), thr=tol_s, &
                    rel=.true., more=mm//" integral of N^2 w^2")
  enddo
end subroutine check_ref

!> The estimate of the squared first mode speed that a column of (filtered) layers is compared with a floor in
!! wave_speed and wave_speeds: the sum over the stable interfaces of g' times the masses above and below over the
!! total mass with the better estimate, or of g' times the mean mass of the adjacent layers without it [m2 s-2]
real function c2_est(fx, mass, rho, use_EOS, better)
  type(test_fixture_type), intent(in) :: fx      !< The model setup
  real,                    intent(in) :: mass(:) !< The layer masses per unit area [kg m-2]
  real,                    intent(in) :: rho(:)  !< The layer densities [kg m-3]
  logical,                 intent(in) :: use_EOS !< If true, the densities are from the linear equation of state
  logical,                 intent(in) :: better  !< If true, use the better estimate
  real :: z, Mtot ! The mass above an interface and the total mass [kg m-2]
  real :: gp      ! A reduced gravity [m4 kg-1 s-2]
  integer :: K

  Mtot = 0.0
  do K=1,size(mass) ; Mtot = Mtot + mass(K) ; enddo
  c2_est = 0.0 ; z = 0.0
  do K=2,size(mass)
    z = z + mass(K-1)
    gp = max(0.0, gprime_ref(fx, rho(K-1), rho(K), use_EOS))
    if (better) then
      c2_est = c2_est + gp * ((z * (Mtot - z)) / Mtot)
    else
      c2_est = c2_est + gp * (0.5 * (mass(K-1) + mass(K)))
    endif
  enddo
end function c2_est

!> Check the first mode speed of columns with two water masses against c^2 = g' m1 m2 / (m1 + m2)
subroutine test_two_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: cg(:,:)       ! The first mode speeds [L T-1 ~> m s-1]
  real, allocatable :: Rlay_save(:)  ! The layer target densities of the fixture [R ~> kg m-3]
  real :: mass(5), rho(5) ! Layer masses per unit area [kg m-2] and densities [kg m-3]
  real :: gp     ! The reduced gravity [m4 kg-1 s-2]
  real :: m1, m2 ! The masses per unit area of the water masses [kg m-2]
  integer :: is, js, ib, ic, ie
  logical :: use_EOS, better

  call test_fixture_init(fx, "wave_nb_two_layer", eos_lines)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(Rlay_save, source=fx%GV%Rlay)
  mass(:) = [50., 150., 100., 100., 100.] * rho0_mks(fx)
  do ie=1,2
    use_EOS = (ie == 1)
    do ic=1,2
      if (ic == 1) rho(:) = [1026.0, 1026.0, 1027.5, 1027.5, 1027.5]  ! Water masses of 200 and 300 m
      if (ic == 2) rho(:) = [1026.0, 1028.0, 1028.0, 1028.0, 1028.0]  ! Water masses of 50 and 450 m
      call set_column(fx, st, mass, rho, use_EOS)
      m1 = sum(mass(1:merge(2, 1, ic==1)))
      m2 = sum(mass(merge(3, 2, ic==1):5))
      gp = gprime_ref(fx, rho(1), rho(5), use_EOS)
      do ib=1,2
        better = (ib == 2)
        call wave_speed_init(CS, fx%GV, better_speed_est=better)
        call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
        ! With one interface the determinant is linear in the eigenvalue, so the first Newton step is exact.
        call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, sqrt((gp * m1 * m2) / (m1 + m2)), thr=1.0e-12, &
                        rel=.true., more="two water masses, EOS="//merge("T", "F", use_EOS)//", case "// &
                        merge("1", "2", ic==1)//", better_est="//merge("T", "F", better))
      enddo
    enddo
  enddo
  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)
end subroutine test_two_layer

!> Check all of the outputs of wave_speeds for a column with two water masses in the semi-Boussinesq or
!! non-Boussinesq modes against their closed forms
subroutine test_two_layer_structure(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  type(ws_out) :: o
  real :: mass(5), rho(5) ! Masses per unit area [kg m-2] and densities [kg m-3]
  real :: gp       ! The reduced gravity [m4 kg-1 s-2]
  real :: m1, m2   ! The masses per unit area of the water masses [kg m-2]
  real :: dz1, dz2 ! The heights of the water masses [m]
  real :: N2       ! The squared buoyancy frequency at the interface [s-2]
  real :: wref(6)  ! The expected vertical velocity structure [nondim]
  real :: uref(5)  ! The expected horizontal velocity structure [m-1]
  real :: z        ! The mass per unit area above an interface [kg m-2]
  integer :: k, is, js

  call test_fixture_init(fx, "wave_nb_structure", eos_lines)
  is = fx%G%isc ; js = fx%G%jsc
  call wave_speed_init(CS, fx%GV, c1_thresh=0.0)
  mass(:) = 100.0 * rho0_mks(fx)
  rho(:) = [1026.0, 1026.0, 1026.0, 1028.0, 1028.0]
  call set_column(fx, st, mass, rho, .true.)
  call run_ws(fx, st, CS, 3, o)

  m1 = 3.0 * mass(1) ; m2 = 2.0 * mass(1)
  gp = gprime_ref(fx, rho(1), rho(5), .true.)
  dz1 = m1 / rho0_mks(fx) ; dz2 = m2 / rho0_mks(fx)  ! Without a layer-mean specific volume, Z = H / rho0
  N2 = N2_ref(fx, gp, m1, m2, dz1, dz2)
  call check_real(error, o%cn(is,js,1) * fx%US%L_T_to_m_s, sqrt((gp * m1 * m2) / (m1 + m2)), thr=1e-12, &
                  rel=.true., more="mode 1 speed of two water masses")
  ! There are no higher modes in two layers.
  call check_real(error, abs(o%cn(is,js,2)) + abs(o%cn(is,js,3)), 0.0, thr=0.0, more="no higher modes in two layers")
  do k=1,6
    z = mass(1) * real(k-1)
    wref(k) = merge(z / m1, (m1 + m2 - z) / m2, z <= m1)
  enddo
  call check_real_array(error, o%w(is,js,:,1), wref, thr=1e-12, more="w profile is piecewise linear in mass")
  ! The trapezoidal integral of w^2 over the mass is half the mass of the column, so that the maximum of w is 1,
  ! and u = (w(K) - w(K+1)) / dz is -1 / dz1 in the upper water mass and 1 / dz2 in the lower one.
  do k=1,5 ; uref(k) = merge(-1.0 / dz1, 1.0 / dz2, k <= 3) ; enddo
  call check_real_array(error, o%u(is,js,:,1) * fx%US%m_to_Z, uref, thr=1e-12 / dz2, more="u profile")
  call check_real(error, o%umax(is,js,1) * fx%US%m_to_Z, 1.0 / dz2, thr=1e-12, rel=.true., more="maximum of u")
  call check_real(error, o%ubot(is,js,1) * fx%US%m_to_Z, 1.0 / dz2, thr=1e-12, rel=.true., more="bottom u value")
  call check_real(error, o%iw2(is,js,1) * fx%GV%H_to_kg_m2, 0.5 * (m1 + m2), thr=1e-12, rel=.true., &
                  more="w^2 is normalized to half the mass")
  call check_real(error, o%iU2(is,js,1) * (fx%GV%H_to_kg_m2 * fx%US%m_to_Z**2), m1 / dz1**2 + m2 / dz2**2, &
                  thr=1e-12, rel=.true., more="integral of u^2 over the mass")
  ! w^2 is 1 at the interface and 0 at the top and bottom, where N2 is extended from the interface.
  call check_real(error, o%iN2w2(is,js,1) * (fx%GV%H_to_kg_m2 * fx%US%s_to_T**2), 0.5 * N2 * (m1 + m2), &
                  thr=1e-12, rel=.true., more="integral of N^2 w^2 over the mass")
  ! N^2 = 2 g' (m1 + m2) / (dz1 + dz2)^2 for the fully non-Boussinesq mode and 2 rho0 g' / (dz1 + dz2) otherwise
  call check_real(error, (o%Nb(is,js) * fx%US%s_to_T)**2, &
                  merge(2.0 * rho0_mks(fx) * gp / (dz1 + dz2), 2.0 * gp * (m1 + m2) / (dz1 + dz2)**2, &
                        fx%GV%semi_Boussinesq), thr=1e-12, rel=.true., more="buoyancy frequency")
  call test_fixture_end(fx)
end subroutine test_two_layer_structure

!> Check the first four mode speeds of a uniformly stratified column against the discrete eigenvalues.  The
!! densities are set so that the reduced gravity is the same at every interface with layer densities, and with
!! the equation of state in the semi-Boussinesq mode.  With the equation of state in the fully non-Boussinesq mode
!! the specific volume is differentiated at the mean density of each interface, so that the reduced gravities
!! differ slightly, and the column is compared with the reference solver.
subroutine test_uniform_modes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  type(ws_out) :: o
  type(ref_modes) :: r
  real, allocatable :: cg(:,:)       ! The first mode speeds [L T-1 ~> m s-1]
  real, allocatable :: Rlay_save(:)  ! The layer target densities of the fixture [R ~> kg m-3]
  real :: mass(5), rho(5) ! Masses per unit area [kg m-2] and densities [kg m-3]
  real :: gp(5)   ! The reduced gravities [m4 kg-1 s-2]
  real :: cref    ! A closed-form speed [m s-1]
  real :: tol_c   ! The relative tolerance of the speeds [nondim]
  integer :: n, is, js, ib, ie
  logical :: use_EOS, better
  character(len=:), allocatable :: desc

  call test_fixture_init(fx, "wave_nb_uniform", eos_lines)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(Rlay_save, source=fx%GV%Rlay)
  mass(:) = 80.0 * rho0_mks(fx)
  ! Uniform steps in density in the semi-Boussinesq mode, and in specific volume otherwise
  rho(:) = rho_from_steps(fx, 1026.0, [1.5, 1.5, 1.5, 1.5])
  do ie=1,2
    use_EOS = (ie == 1)
    call set_column(fx, st, mass, rho, use_EOS)
    gp(:) = gp_col(fx, rho, use_EOS)
    call ref_wave_modes(fx, mass, gp, mass / rho0_mks(fx), 4, r)
    do ib=1,2
      better = (ib == 2)
      desc = "EOS="//merge("T", "F", use_EOS)//", better_est="//merge("T", "F", better)
      ! The Newton iterations stop when the last step is below wave_speed_tol (1e-9) of the eigenvalue with
      ! the better estimate, and below 1e-3 without it, after which the errors of the first mode are below
      ! 1e-12 and 1e-7.  The higher modes of wave_speeds are refined until a step is below the tolerance times the
      ! eigenvalue of mode 1, with bisection steps where Newton steps leave their bracket, and their errors are
      ! up to 1e-9 with the better estimate.
      tol_c = merge(1.0e-10, 1.0e-6, better)
      call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=better, wave_speed_tol=1.0e-9)
      call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
      call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, r%c(1), thr=tol_c, rel=.true., &
                      more="wave_speed gives the speed of mode 1, "//desc)
      ! In the fully non-Boussinesq mode without an equation of state and without the better estimate, wave_speeds
      ! returns zero speeds (#109).
      if (non_bous(fx) .and. .not.(use_EOS .or. better)) cycle
      call run_ws(fx, st, CS, 4, o)
      if (fx%GV%semi_Boussinesq .or. .not.use_EOS) then
        do n=1,4
          cref = sqrt((gp(2) * mass(1)) / (2.0 * (1.0 - cos(real(n) * pi / 5.0))))
          call check_real(error, o%cn(is,js,n) * fx%US%L_T_to_m_s, cref, thr=merge(tol_c, 100.0*tol_c, n==1), &
                          rel=.true., &
                          more="mode "//ichar_str(n)//" speed is the discrete cosine eigenvalue, "//desc)
        enddo
      endif
      ! Only the structures of modes 1 and 3 are checked, as those of the antisymmetric modes 2 and 4 of this
      ! symmetric column are not eigenvectors (#426).
      call check_ref(error, fx, o, is, js, mass, [1, 2, 3, 4, 5], r, tol_c=merge(1.0e-8, 1.0e-6, better), &
                     tol_s=1.0e-11, more=desc, &
                     struct_modes=[1, 3])
    enddo
  enddo
  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)
end subroutine test_uniform_modes

!> Check that columns with convective instabilities and massless layers give the speeds and structures of the
!! columns of merged layers.  The merged layer takes the mean density of the unstable pair, and with an equation
!! of state in the fully non-Boussinesq mode the derivative of specific volume is taken at the interface below
!! the original pair, so that the columns differ from a column of the merged layers by that derivative.
subroutine test_merging(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  type(ws_out) :: o
  type(ref_modes) :: r
  real, allocatable :: cg(:,:)       ! The first mode speeds [L T-1 ~> m s-1]
  real, allocatable :: Rlay_save(:)  ! The layer target densities of the fixture [R ~> kg m-3]
  real :: rho0           ! The reference density [kg m-3]
  real :: mass(5), rho(5) ! Masses per unit area [kg m-2] and densities [kg m-3] of the model layers
  real :: mc(3), rc(3), ri(3) ! The masses [kg m-2], densities [kg m-3] and interface densities [kg m-3] of the
                              ! merged layers
  integer :: grp(5)      ! The merged layer of each model layer
  integer :: is, js, ib, ie, ic
  logical :: use_EOS, better
  character(len=:), allocatable :: desc

  call test_fixture_init(fx, "wave_nb_merging", eos_lines)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(Rlay_save, source=fx%GV%Rlay)
  rho0 = rho0_mks(fx)
  mc(:) = [200., 100., 200.] * rho0 ; rc(:) = [1027., 1028., 1030.]
  do ic=1,3
    select case (ic)
    case (1)
      ! A clean column of three water masses
      mass(:) = 100.0 * rho0 ; rho(:) = [1027., 1027., 1028., 1030., 1030.] ; grp(:) = [1, 1, 2, 3, 3]
      ri(:) = [0.0, 1027.5, 1029.0]
    case (2)
      ! The upper pair is unstable and is merged into a layer of density 1027, with the derivative of specific
      ! volume at the interface below it at 1027 instead of 1027.5.
      mass(:) = 100.0 * rho0 ; rho(:) = [1028., 1026., 1028., 1030., 1030.] ; grp(:) = [1, 1, 2, 3, 3]
      ri(:) = [0.0, 1027.0, 1029.0]
    case (3)
      ! The massless layers are merged into the layers above them before the interfaces are found.
      mass(:) = [200., 0., 100., 0., 200.] * rho0 ; rho(:) = [1027., 1000., 1028., 1000., 1030.]
      grp(:) = [1, 1, 2, 2, 3] ; ri(:) = [0.0, 1027.5, 1029.0]
    end select
    do ie=1,2
      use_EOS = (ie == 1)
      call set_column(fx, st, mass, rho, use_EOS)
      call ref_wave_modes(fx, mc, gp_col(fx, rc, use_EOS, ri), mc / rho0, 2, r)
      do ib=1,2
        better = (ib == 2)
        desc = "column "//ichar_str(ic)//", EOS="//merge("T", "F", use_EOS)//", better_est="//merge("T", "F", better)
        call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=better, wave_speed_tol=1.0e-9)
        call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
        call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, r%c(1), thr=merge(1.0e-10, 1.0e-6, better), &
                        rel=.true., more="wave_speed, "//desc)
        if (non_bous(fx) .and. .not.(use_EOS .or. better)) cycle  ! wave_speeds gives zero speeds here (#109).
        call run_ws(fx, st, CS, 2, o)
        call check_ref(error, fx, o, is, js, mass, grp, r, tol_c=merge(1.0e-8, 1.0e-6, better), tol_s=1.0e-11, &
                       more="wave_speeds, "//desc)
      enddo
    enddo
  enddo
  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)
end subroutine test_merging

!> Check the monotonic N2 options of the equivalent barotropic mode against a reference solver, in a column of
!! uneven layers where the estimate of N2, g' / hw with the mean mass hw of the layers on either side of an
!! interface, decreases and then increases at two interfaces.  Below a depth (as a mass per unit area) or in a
!! lower fraction of the water column (of the mass of the column in the fully non-Boussinesq mode and of the depth
!! of the bathymetry in the semi-Boussinesq mode), an N2 that is larger than the smallest one above is limited to
!! that value.
subroutine test_ebt_mono_N2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: cg(:,:)       ! The speeds [L T-1 ~> m s-1]
  real, allocatable :: ms(:,:,:)     ! The mode structures [nondim]
  real, allocatable :: Rlay_save(:)  ! The layer target densities of the fixture [R ~> kg m-3]
  real :: rho0          ! The reference density [kg m-3]
  real :: mass(5), rho(5) ! Masses per unit area [kg m-2] and densities [kg m-3]
  real :: hw(5)         ! The mean masses per unit area of the layers around each interface [kg m-2]
  real :: gp(5), gpl(5) ! The reduced gravities, without and with the limits [m4 kg-1 s-2]
  real :: cref, c_free  ! The reference speed and the speed without limits [m s-1]
  real :: msref(5)      ! The reference structure [nondim]
  integer :: lim(5)     ! The interface whose N2 limits that of each interface, or 0
  integer :: K, is, js, ie, ib, ic
  logical :: use_EOS, better
  character(len=:), allocatable :: desc

  call test_fixture_init(fx, "wave_nb_mono", eos_lines)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), ms(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke))
  allocate(Rlay_save, source=fx%GV%Rlay)
  rho0 = rho0_mks(fx)
  ! A column of 600 m (of mass), shallower than the 1000 m bathymetry, with interfaces at 100, 250, 400 and 500 m
  ! and hw = 125, 150, 125 and 100 m.  The steps of 1.25, 1.2, 1.5 and 1.6 give N2 in the ratios 0.01, 0.008,
  ! 0.012 and 0.016, which increases at the last two interfaces.  The first layer is thinner than the second, so
  ! that the first interface is not limited when it is below the limit, whether N2 there is compared with
  ! g' / m(1) (as in wave_speed) or with g' / hw (#429).
  mass(:) = [100., 150., 150., 100., 100.] * rho0
  hw(:) = mids(mass)
  rho(:) = rho_from_steps(fx, 1026.0, [1.25, 1.2, 1.5, 1.6])
  call check_real(error, (fx%G%bathyT(is,js) + fx%G%meanSL(is,js)) * fx%US%Z_to_m, 1000.0, thr=1.0e-12, rel=.true., &
                  more="the bathymetry is 1000 m deep")
  do ie=1,2
    use_EOS = (ie == 1)
    call set_column(fx, st, mass, rho, use_EOS)
    gp(:) = gp_col(fx, rho, use_EOS)
    do ib=1,2
      better = (ib == 2)
      call wave_speed_init(CS, fx%GV, use_ebt_mode=.true., better_speed_est=better, wave_speed_tol=1.0e-9)
      do ic=1,6
        ! modal_structure is always given (see #35)
        select case (ic)
        case (1)
          call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, mono_N2_column_fraction=0.0, mono_N2_depth=-1.0, &
                          modal_structure=ms)
          lim(:) = 0
        case (2)
          ! All interfaces are below the limit, so the last two are limited to the N2 of the second one.
          call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, mono_N2_depth=0.0, modal_structure=ms)
          lim(:) = [0, 0, 0, 3, 3]
        case (3)
          ! Only the last interface (at 500 m) is below 450 m, where it is limited to the N2 of the one at 400 m.
          ! The depth is a mass per unit area; as a height in m it would be below the column.
          call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, mono_N2_depth=450.0 * rho0 * fx%GV%kg_m2_to_H, &
                          modal_structure=ms)
          lim(:) = [0, 0, 0, 0, 4]
        case (4)
          ! The interfaces at 400 and 500 m are in the lower 300 m of the 600 m column, and limited to the N2 at
          ! 250 m, but only the one at 500 m is in the lower 550 m of the 1000 m bathymetry, and it is limited to
          ! the N2 at 400 m.
          call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, mono_N2_column_fraction=0.55, modal_structure=ms)
          if (fx%GV%semi_Boussinesq) then
            lim(:) = [0, 0, 0, 0, 4]
          else
            lim(:) = [0, 0, 0, 3, 3]
          endif
        case (5)
          ! The interfaces at 400 and 500 m are below 300 m.
          call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, mono_N2_depth=300.0 * rho0 * fx%GV%kg_m2_to_H, &
                          modal_structure=ms)
          lim(:) = [0, 0, 0, 3, 3]
        case (6)
          ! Only the interface at 500 m is in the lower 150 m of the 600 m column, while the one at 400 m is
          ! above it although the layer below it reaches that fraction.  The column is above the lower 250 m of
          ! the 1000 m bathymetry.
          call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, mono_N2_column_fraction=0.25, modal_structure=ms)
          if (fx%GV%semi_Boussinesq) then
            lim(:) = 0
          else
            lim(:) = [0, 0, 0, 0, 4]
          endif
        end select
        gpl(:) = gp(:)
        do K=2,5 ; if (lim(K) > 0) gpl(K) = (gp(lim(K)) * hw(K)) / hw(lim(K)) ; enddo
        call ref_ebt_mode(mass, gpl, cref, msref)
        if (ic == 1) c_free = cref
        desc = "case "//ichar_str(ic)//", EOS="//merge("T", "F", use_EOS)//", better_est="//merge("T", "F", better)
        ! The structure is iterated along with the eigenvalue and converges more slowly with the better estimate.
        call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cref, thr=merge(1.0e-10, 1.0e-6, better), rel=.true., &
                        more="equivalent barotropic speed, "//desc)
        call check_real_array(error, ms(is,js,:), msref, thr=1.0e-9, more="equivalent barotropic structure, "//desc)
        if (maxval(lim) > 0) call check(error, cref < 0.99 * c_free, more="the limits slow the mode, "//desc)
      enddo
    enddo
  enddo
  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)
end subroutine test_ebt_mono_N2

!> Check that a layer that is merged with the one above it is merged in turn with the one above that
!! when the merged layer has the same density, and that wave_speeds merges layers in the same way, both
!! with an equation of state and with layer target densities.
subroutine test_backtrack_merging(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  type(ws_out) :: o
  type(ref_modes) :: r
  real, allocatable :: cg(:,:)       ! The first mode speeds [L T-1 ~> m s-1]
  real, allocatable :: Rlay_save(:)  ! The layer target densities of the fixture [R ~> kg m-3]
  real :: rho0     ! The reference density [kg m-3]
  real :: mass(5)  ! Masses per unit area [kg m-2]
  real :: gp(2)    ! The reduced gravities of the merged column [m4 kg-1 s-2]
  real :: tol_c    ! The relative tolerance of the speeds [nondim]
  integer :: is, js, ib, ie, ic
  logical :: use_EOS, better
  character(len=:), allocatable :: desc

  call test_fixture_init(fx, "wave_nb_backtrack", eos_lines)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(Rlay_save, source=fx%GV%Rlay)
  rho0 = rho0_mks(fx)
  mass(:) = 100.0 * rho0
  do ie=1,2
    use_EOS = (ie == 1)
    do ib=1,2
      better = (ib == 2)
      tol_c = merge(1.0e-10, 1.0e-6, better)
      call wave_speed_init(CS, fx%GV, better_speed_est=better, c1_thresh=0.0, wave_speed_tol=1.0e-9)
      do ic=1,2
        desc = "EOS="//merge("T", "F", use_EOS)//", better_est="//merge("T", "F", better)
        if (ic == 1) then
          ! The clean column has two water masses of 300 and 200 m of densities 1026 and 1030.
          call set_column(fx, st, mass, [1026., 1026., 1026., 1030., 1030.], use_EOS)
          gp(:) = gp_col(fx, [1026., 1030.], use_EOS, [0.0, 1028.0])
          desc = "clean column, "//desc
        else
          ! Layers 2 and 3 have a mean density of 1026, which is also that of layer 1, so all three are merged.
          ! With an equation of state in the fully non-Boussinesq mode, the reduced gravity is
          ! g * 4 / 1027.5**2, with the derivative of specific volume at the interface below the original layers.
          call set_column(fx, st, mass, [1026., 1027., 1025., 1030., 1030.], use_EOS)
          gp(:) = gp_col(fx, [1026., 1030.], use_EOS, [0.0, 1027.5])
          desc = "backtracking, "//desc
        endif
        call ref_wave_modes(fx, [300., 200.] * rho0, gp, [300., 200.], 1, r)
        call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
        call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, r%c(1), thr=tol_c, rel=.true., more="wave_speed, "//desc)
        ! In the fully non-Boussinesq mode with layer densities, wave_speeds sums the density differences in places
        ! where it should use the differences in specific volume (#109): with these zero sums, no layers are merged
        ! in the backtracking, and without the better estimate no speed is found.  Those cases are not tested
        ! here, and a merge that needs no backtracking is tested below.
        if (non_bous(fx) .and. .not.use_EOS) cycle
        call run_ws(fx, st, CS, 1, o)
        call check_ref(error, fx, o, is, js, mass, [1, 1, 1, 2, 2], r, tol_c=merge(1.0e-8, 1.0e-6, better), &
                       tol_s=1.0e-11, &
                       more="wave_speeds, "//desc)
      enddo
      if (non_bous(fx) .and. better .and. .not.use_EOS) then
        ! Layer 3 is lighter than layer 2 and is merged with it into a layer of density 1029, which is stable
        ! with respect to layer 1, so no backtracking is needed.
        call set_column(fx, st, mass, [1026., 1030., 1028., 1032., 1032.], use_EOS)
        call ref_wave_modes(fx, [100., 200., 200.] * rho0, gp_col(fx, [1026., 1029., 1032.], use_EOS), &
                            [100., 200., 200.], 2, r)
        call run_ws(fx, st, CS, 2, o)
        call check_ref(error, fx, o, is, js, mass, [1, 2, 2, 3, 3], r, tol_c=1.0e-8, tol_s=1.0e-11, &
                       more="wave_speeds layer densities merge without backtracking")
      endif
    enddo
  enddo
  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)
end subroutine test_backtrack_merging

!> Compare all outputs of the first four modes of wave_speeds and the speed of wave_speed with the reference solver
!! in columns of uneven layers
subroutine test_higher_modes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  type(ws_out) :: o
  type(ref_modes) :: r
  real, allocatable :: cg(:,:)       ! The first mode speeds [L T-1 ~> m s-1]
  real, allocatable :: Rlay_save(:)  ! The layer target densities of the fixture [R ~> kg m-3]
  real :: rho0                ! The reference density [kg m-3]
  real :: mass(5,2), rho(5,2) ! The masses per unit area [kg m-2] and densities [kg m-3] of the columns
  real :: tol_c               ! The relative tolerance of the speeds [nondim]
  integer :: is, js, ic, ie, ib
  logical :: use_EOS, better
  character(len=:), allocatable :: desc

  call test_fixture_init(fx, "wave_nb_higher", eos_lines)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(Rlay_save, source=fx%GV%Rlay)
  rho0 = rho0_mks(fx)
  mass(:,1) = [30., 70., 150., 250., 500.] * rho0 ; rho(:,1) = [1026.0, 1026.8, 1027.6, 1028.2, 1028.9]
  mass(:,2) = [120., 40., 300., 90., 450.] * rho0 ; rho(:,2) = [1025.5, 1026.5, 1027.3, 1027.7, 1028.5]
  do ic=1,2
    do ie=1,2
      use_EOS = (ie == 1)
      call set_column(fx, st, mass(:,ic), rho(:,ic), use_EOS)
      call ref_wave_modes(fx, mass(:,ic), gp_col(fx, rho(:,ic), use_EOS), mass(:,ic) / rho0, 4, r)
      do ib=1,2
        better = (ib == 2)
        desc = "column "//ichar_str(ic)//", EOS="//merge("T", "F", use_EOS)//", better_est="//merge("T", "F", better)
        ! The higher modes are refined until a step is below the tolerance times the eigenvalue of mode 1, which
        ! is smaller than theirs.
        tol_c = merge(1.0e-8, 1.0e-6, better)
        call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=better, wave_speed_tol=1.0e-9)
        call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
        call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, r%c(1), thr=merge(1.0e-10, 1.0e-6, better), &
                        rel=.true., more="wave_speed, "//desc)
        if (non_bous(fx) .and. .not.(use_EOS .or. better)) cycle  ! wave_speeds gives zero speeds here (#109).
        call run_ws(fx, st, CS, 4, o)
        ! The structures are found from the speeds, so their errors without the better estimate are larger.
        call check_ref(error, fx, o, is, js, mass(:,ic), [1, 2, 3, 4, 5], r, tol_c=tol_c, &
                       tol_s=merge(1.0e-11, 1.0e-9, better), more=desc)
      enddo
    enddo
  enddo
  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)
end subroutine test_higher_modes

!> Check that the heights of the layers in wave_speeds are found from the layer-mean specific volume when it is
!! set, in the halo as well when wave_speeds is called with a halo.  The heights set N2, Nb and u and so the
!! integrals of u^2 and N2 w^2, while w is normalized and interpolated with the masses of the layers.  The two
!! layers of the same water in the column are merged, and their different specific volumes (as with the in-situ
!! densities at different pressures) give the height of the merged layer.
subroutine test_spv_heights(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  type(ws_out) :: o
  type(ref_modes) :: r
  real, allocatable :: Rlay_save(:)  ! The layer target densities of the fixture [R ~> kg m-3]
  real, allocatable :: mask_save(:,:) ! The land mask of the fixture [nondim]
  real :: rho0          ! The reference density [kg m-3]
  real :: mass(5), rho(5) ! The masses per unit area [kg m-2] and densities [kg m-3] of the layers
  real :: rho_situ(5)   ! The layer-mean in-situ densities [kg m-3]
  real :: dz(5)         ! The heights of the layers [m]
  integer :: is, ie, js, je, ie2, k, ip
  logical :: use_EOS
  character(len=:), allocatable :: desc

  call test_fixture_init(fx, "wave_nb_spv", eos_lines)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  allocate(Rlay_save, source=fx%GV%Rlay)
  allocate(mask_save, source=fx%G%mask2dT)
  rho0 = rho0_mks(fx)
  mass(:) = [60., 140., 100., 200., 300.] * rho0
  rho(:) = [1026.0, 1027.0, 1027.0, 1028.2, 1029.5]
  rho_situ(:) = [1026.3, 1027.6, 1028.4, 1030.1, 1033.0]
  do k=1,5 ; dz(k) = mass(k) / rho_situ(k) ; enddo
  ! Treat the halo points next to the domain as ocean
  fx%G%mask2dT(is-1,:) = 1.0 ; fx%G%mask2dT(ie+1,:) = 1.0 ; fx%G%mask2dT(:,js-1) = 1.0 ; fx%G%mask2dT(:,je+1) = 1.0
  call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=.true., wave_speed_tol=1.0e-9)
  do ie2=1,2
    use_EOS = (ie2 == 1)
    call set_column(fx, st, mass, rho, use_EOS)
    allocate(st%tv%SpV_avg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke))
    do k=1,5 ; st%tv%SpV_avg(:,:,k) = (1.0 / rho_situ(k)) * fx%US%R_to_kg_m3 ; enddo
    st%tv%valid_SpV_halo = 1
    call ref_wave_modes(fx, [mass(1), mass(2) + mass(3), mass(4), mass(5)], &
                        gp_col(fx, [rho(1), rho(2), rho(4), rho(5)], use_EOS, [0.0, 1026.5, 1027.6, 1028.85]), &
                        [dz(1), dz(2) + dz(3), dz(4), dz(5)], 3, r)
    call run_ws(fx, st, CS, 3, o, halo=1)
    do ip=1,3
      select case (ip)
      case (1) ; desc = "interior point"
      case (2) ; desc = "halo point to the southwest"
      case (3) ; desc = "halo point to the northeast"
      end select
      desc = desc//", EOS="//merge("T", "F", use_EOS)
      select case (ip)
      case (1)
        call check_ref(error, fx, o, is, js, mass, [1, 2, 2, 3, 4], r, tol_c=1.0e-8, tol_s=1.0e-11, more=desc)
      case (2)
        call check_ref(error, fx, o, is-1, js-1, mass, [1, 2, 2, 3, 4], r, tol_c=1.0e-8, tol_s=1.0e-11, more=desc)
      case (3)
        call check_ref(error, fx, o, ie+1, je+1, mass, [1, 2, 2, 3, 4], r, tol_c=1.0e-8, tol_s=1.0e-11, more=desc)
      end select
    enddo
    deallocate(st%tv%SpV_avg) ; st%tv%valid_SpV_halo = -1
  enddo
  fx%G%mask2dT(:,:) = mask_save(:,:)
  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)
end subroutine test_spv_heights

!> Check a deep column with the WRIGHT_FULL equation of state, in which the upper two layers, with different
!! temperatures and salinities, are convectively unstable and merged.  The reduced gravities use the derivatives of
!! specific volume (in the fully non-Boussinesq mode) or of density (in the semi-Boussinesq mode) with temperature
!! and salinity at the mean temperature and salinity and the pressure of each interface of the column before the
!! merge, with the derivatives of an interface staying with it when the layers above it are merged.
subroutine test_wright_salinity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  type(ws_out) :: o
  type(ref_modes) :: r
  real, allocatable :: cg(:,:) ! The first mode speeds [L T-1 ~> m s-1]
  real :: rho0, g     ! The reference density [kg m-3] and the gravitational acceleration [m s-2]
  real :: mass(5)     ! The masses per unit area of the model layers [kg m-2]
  real, parameter :: Tk(5) = [10., 14., 8., 4., 2.]        ! Layer temperatures [degC]
  real, parameter :: Sk(5) = [35., 35.3, 35.2, 34.9, 34.8] ! Layer salinities [ppt]
  real :: mc(4), Tc(4), Sc(4) ! The masses [kg m-2], temperatures [degC] and salinities [ppt] of the merged layers
  real :: gp(4)       ! The reduced gravities across the interfaces of the merged layers [m4 kg-1 s-2]
  real :: p           ! The pressure at an interface [R L2 T-2 ~> Pa]
  real :: rho         ! The in-situ density at an interface [R ~> kg m-3]
  real :: dRdT, dRdS  ! The derivatives of density [R C-1 ~> kg m-3 degC-1] and [R S-1 ~> kg m-3 ppt-1]
  real :: dRdT_mks, dRdS_mks ! The derivatives of density [kg m-3 degC-1] and [kg m-3 ppt-1]
  real :: rho_mks     ! The in-situ density at an interface [kg m-3]
  integer :: is, js, ib, k, K2
  logical :: better
  character(len=:), allocatable :: desc

  call test_fixture_init(fx, "wave_nb_wright", [character(len=40) :: 'EQN_OF_STATE = "WRIGHT_FULL"'])
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  rho0 = rho0_mks(fx) ; g = g_mks(fx)
  mass(:) = [100., 100., 400., 600., 800.] * rho0
  call set_column(fx, st, mass, [1026., 1026., 1026., 1026., 1026.], .true.)
  do k=1,5
    st%T(:,:,k) = Tk(k) * fx%US%degC_to_C ; st%S(:,:,k) = Sk(k) * fx%US%ppt_to_S
  enddo
  ! The upper layer is colder and fresher than the one below it, and denser, so they are merged.
  mc(:) = [mass(1) + mass(2), mass(3), mass(4), mass(5)]
  Tc(:) = [12., 8., 4., 2.] ; Sc(:) = [35.15, 35.2, 34.9, 34.8]
  gp(1) = 0.0
  do K2=2,4
    ! Interface K2 of the merged column is interface K2+1 of the model column, below a mass of sum(mass(1:K2)).
    p = (g * sum(mass(1:K2))) * fx%US%Pa_to_RL2_T2
    call calculate_density_derivs(0.5*(Tk(K2) + Tk(K2+1)) * fx%US%degC_to_C, &
                                  0.5*(Sk(K2) + Sk(K2+1)) * fx%US%ppt_to_S, p, dRdT, dRdS, st%EOS)
    call calculate_density(0.5*(Tk(K2) + Tk(K2+1)) * fx%US%degC_to_C, &
                           0.5*(Sk(K2) + Sk(K2+1)) * fx%US%ppt_to_S, p, rho, st%EOS)
    dRdT_mks = dRdT * (fx%US%R_to_kg_m3 * fx%US%degC_to_C) ; dRdS_mks = dRdS * (fx%US%R_to_kg_m3 * fx%US%ppt_to_S)
    rho_mks = rho * fx%US%R_to_kg_m3
    if (fx%GV%semi_Boussinesq) then
      gp(K2) = (g / rho0**2) * (dRdT_mks * (Tc(K2) - Tc(K2-1)) + dRdS_mks * (Sc(K2) - Sc(K2-1)))
    else
      ! The derivatives of specific volume are -1/rho^2 times those of density.
      gp(K2) = (g / rho_mks**2) * (dRdT_mks * (Tc(K2) - Tc(K2-1)) + dRdS_mks * (Sc(K2) - Sc(K2-1)))
    endif
  enddo
  call check(error, minval(gp(2:4)) > 0.0, more="the merged column is stable")
  call ref_wave_modes(fx, mc, gp, mc / rho0, 3, r)
  do ib=1,2
    better = (ib == 2)
    desc = "WRIGHT_FULL, better_est="//merge("T", "F", better)
    call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=better, wave_speed_tol=1.0e-9)
    call run_ws(fx, st, CS, 3, o)
    call check_ref(error, fx, o, is, js, mass, [1, 1, 2, 3, 4], r, tol_c=merge(1.0e-8, 1.0e-6, better), &
                   tol_s=1.0e-11, more=desc)
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
    call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, r%c(1), thr=merge(1.0e-10, 1.0e-6, better), rel=.true., &
                    more="wave_speed, "//desc)
  enddo
  call test_fixture_end(fx)
end subroutine test_wright_salinity

!> Check the limits below which layers are merged, with columns 10% below and above each limit: a weak density
!! step that is set by salinity, the stability of a merged layer with the layer above in the backtracking, and
!! a thin layer.  Also check that min_speed sets a floor on both estimates of the squared first mode speed.
subroutine test_merge_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  type(ws_out) :: o
  type(ref_modes) :: r
  real, allocatable :: cg(:,:)       ! The first mode speeds [L T-1 ~> m s-1]
  real, allocatable :: Rlay_save(:)  ! The layer target densities of the fixture [R ~> kg m-3]
  real :: rho0       ! The reference density [kg m-3]
  real :: mass(5), rho(5) ! The masses per unit area [kg m-2] and densities [kg m-3] of the model layers
  real, allocatable :: mc(:), rc(:), ri(:) ! The masses [kg m-2], densities [kg m-3] and interface densities
                                           ! [kg m-3] of the merged layers
  integer, allocatable :: grp(:) ! The merged layer of each model layer
  real :: tol        ! The wave_speed_tol of a case [nondim]
  real :: d_lim      ! The weak step at the limit [kg m-3] or [1e-6 m3 kg-1]
  real :: fac        ! The ratio of a value to its limit [nondim]
  real :: gp_lim     ! The reduced gravity at the limit [m4 kg-1 s-2]
  real :: gp_sum     ! A sum of reduced gravities times masses [m2 s-2]
  real :: r45        ! The density of the merged bottom pair [kg m-3]
  real :: th, hmin   ! The mass of the thin layer and the limit of merging thin layers [kg m-2]
  real :: r1m, rm    ! The densities of layers that are merged with the thin layer [kg m-3]
  real :: est_k, est_m ! The estimates of the squared speed with the thin layer kept or merged [m2 s-2]
  real :: c2_floor   ! The floor of the squared first mode speed [m2 s-2]
  integer :: is, js, ie, ib, ia, nm
  logical :: use_EOS, better, below, zero
  character(len=:), allocatable :: desc

  call test_fixture_init(fx, "wave_nb_merge_limits", eos_ts_lines)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(Rlay_save, source=fx%GV%Rlay)
  rho0 = rho0_mks(fx)
  do ie=1,2 ; do ib=1,2 ; do ia=1,2
    use_EOS = (ie == 1) ; better = (ib == 2) ; below = (ia == 1) ; fac = merge(0.9, 1.1, below)
    desc = merge("below", "above", below)//" the limit, EOS="//merge("T", "F", use_EOS)//", better_est="// &
           merge("T", "F", better)

    ! Two layers are merged if the step between them times a thickness is less than twice tol_merge times
    ! the sum used in the estimate of the first mode speed.  In a column of five layers of 200 m with steps
    ! (with layer densities, or density steps in the semi-Boussinesq mode) of 4, d, 4 - d and 4, this sum is
    ! 200 m times the steps without the better estimate, with tol_merge = 1e-3 and the sum of the two masses,
    ! 400 m.  With the better estimate, the sum is 160 * 4 + 240 * d + 240 * (4 - d) + 160 * 4 = 2240 m times a
    ! step, tol_merge = wave_speed_tol / nz and the thickness is the product of the two masses over the total,
    ! 40 m.  The steps of the equation of state differ from these by 4e-6 of the step in the fully non-Boussinesq
    ! mode.  The densities are set with the salinity.  A merge near the limit changes the speeds by about
    ! tol_merge, so the default wave_speed_tol of 1e-3 is used, with which the speeds are found to 1e-7.
    tol = 1.0e-3
    if (better) then
      d_lim = (2.0 * (tol / 5.0) * 2240.0) / 40.0
    else
      d_lim = (2.0 * 1.0e-3 * 2400.0) / 400.0
    endif
    call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=better, wave_speed_tol=tol, min_speed=0.0)
    mass(:) = 200.0 * rho0
    rho(:) = rho_from_steps(fx, 1026.0, [4.0, fac*d_lim, 4.0 - fac*d_lim, 4.0])
    call set_column(fx, st, mass, rho, use_EOS, salt=.true.)
    if (below) then
      mc = [200., 400., 200., 200.] * rho0 ; rc = [rho(1), 0.5*(rho(2) + rho(3)), rho(4), rho(5)]
      ri = [0.0, 0.5*(rho(1) + rho(2)), 0.5*(rho(3) + rho(4)), 0.5*(rho(4) + rho(5))] ; grp = [1, 2, 2, 3, 4]
    else
      mc = mass ; rc = rho ; ri = mids(rho) ; grp = [1, 2, 3, 4, 5]
    endif
    call check_merged(error, "small step "//desc)

    ! After a merge, the merged layer is merged with the one above if the step between them times a thickness is
    ! less than tol_merge (without the factor of 2) times the sum.  In a column of five layers of 200 m, the
    ! lowest is lighter than the one above, and they are merged into a layer of 400 m whose step from the third
    ! layer is near this limit.  The unstable interface is not in the sum, which is 160, 240 and 240 m times the
    ! three stable steps with the better estimate, or 200 m times them without it.  The thickness is the product
    ! of the masses of 400 and 200 m over the total, 80 m, or their sum, 600 m.
    rho(1:4) = rho_from_steps(fx, 1026.0, [2.0, 2.0, 2.0])
    if (better) then
      gp_sum = 160.0 * gprime_ref(fx, rho(1), rho(2), use_EOS) + 240.0 * gprime_ref(fx, rho(2), rho(3), use_EOS) + &
               240.0 * gprime_ref(fx, rho(3), rho(4), use_EOS)
      gp_lim = ((tol / 5.0) * gp_sum) / 80.0
    else
      gp_sum = 200.0 * (gprime_ref(fx, rho(1), rho(2), use_EOS) + gprime_ref(fx, rho(2), rho(3), use_EOS) + &
                        gprime_ref(fx, rho(3), rho(4), use_EOS))
      gp_lim = (1.0e-3 * gp_sum) / 600.0
    endif
    ! With the equation of state, the derivative of specific volume is that of the interface between layers 3 and 4.
    r45 = rho_below(fx, rho(3), fac * gp_lim, use_EOS, 0.5*(rho(3) + rho(4)))
    rho(5) = 2.0 * r45 - rho(4)
    call set_column(fx, st, mass, rho, use_EOS, salt=.true.)
    if (below) then
      mc = [200., 200., 600.] * rho0 ; rc = [rho(1), rho(2), (rho(3) + 2.0 * r45) / 3.0]
      ri = [0.0, 0.5*(rho(1) + rho(2)), 0.5*(rho(2) + rho(3))] ; grp = [1, 2, 3, 3, 3]
    else
      mc = [200., 200., 200., 400.] * rho0 ; rc = [rho(1), rho(2), rho(3), r45]
      ri = [0.0, 0.5*(rho(1) + rho(2)), 0.5*(rho(2) + rho(3)), 0.5*(rho(3) + rho(4))] ; grp = [1, 2, 3, 4, 4]
    endif
    ! In the fully non-Boussinesq mode with layer densities, wave_speeds does not backtrack (#109), and wave_speed
    ! uses twice tol_merge in the backtracking (#430, tested in test_MOM_wave_speed_nonbous_bugs).
    ! The weak interface above the limit gives a slow third mode that is beyond the range of the search of
    ! wave_speeds, which ends at half the speed of the first mode divided by the number of modes.
    if (.not.(non_bous(fx) .and. .not.use_EOS)) then
      call check_merged(error, "backtracking "//desc, nmodes=2)
    elseif (below) then
      call check_merged(error, "backtracking "//desc, ws_only=.true.)
    endif
  enddo ; enddo ; enddo

  ! A layer is merged with the one above it if it is not thicker than the total mass times tol_Hfrac / nz, with
  ! tol_Hfrac = 1e-4 without the better estimate or 0.1 wave_speed_tol with it, 1 cm for a column of 500 m
  ! here.  The thin layer has a large density anomaly so that the layer it joins makes a difference.  Without the
  ! better estimate, if it is kept, it is statically unstable with the layer below it, so these two are merged,
  ! and the reduced gravity above the merged layer uses the derivative at the interface above the thin layer.
  ! With the better estimate, a kept thin layer is merged with the layer above by tol_merge in any case, as the
  ! density difference is multiplied by the product of the masses, but the estimate of the first mode speed uses
  ! the layers before this merge, and it includes the large step above a kept thin layer.  A floor between the
  ! two estimates then gives zero speeds if the thin layer was merged first.
  do ie=1,2 ; do ib=1,2 ; do ia=1,2
    use_EOS = (ie == 1) ; better = (ib == 2) ; below = (ia == 1) ; fac = merge(0.9, 1.1, below)
    desc = "thin layer "//merge("below", "above", below)//" the limit, EOS="//merge("T", "F", use_EOS)// &
           ", better_est="//merge("T", "F", better)
    hmin = (500.0 * rho0 * 1.0e-4) / 5.0
    th = fac * hmin
    mass(:) = [100.0 * rho0, th, 200.0 * rho0 - th, 100.0 * rho0, 100.0 * rho0]
    rho(:) = [1026., 1046., 1027., 1028., 1029.]
    call set_column(fx, st, mass, rho, use_EOS, salt=.true.)
    r1m = (mass(1) * rho(1) + th * rho(2)) / (mass(1) + th)
    est_m = c2_est(fx, [mass(1) + th, mass(3), mass(4), mass(5)], [r1m, rho(3), rho(4), rho(5)], use_EOS, better)
    est_k = c2_est(fx, mass, rho, use_EOS, better)
    c2_floor = 0.0 ; if (better) c2_floor = sqrt(est_m * est_k)
    tol = 1.0e-3
    call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=better, wave_speed_tol=tol, &
                         min_speed=sqrt(c2_floor) * fx%US%m_s_to_L_T)
    zero = below .and. better
    if (below .or. better) then
      mc = [mass(1) + th, mass(3), mass(4), mass(5)] ; rc = [r1m, rho(3), rho(4), rho(5)] ; grp = [1, 1, 2, 3, 4]
      ri = mids(rc)
      if (.not.below) ri(2) = 0.5*(rho(2) + rho(3))
    else
      rm = (th * rho(2) + mass(3) * rho(3)) / (th + mass(3))
      mc = [mass(1), th + mass(3), mass(4), mass(5)] ; rc = [rho(1), rm, rho(4), rho(5)] ; grp = [1, 2, 2, 3, 4]
      ri = [0.0, 0.5*(rho(1) + rho(2)), 0.5*(rho(3) + rho(4)), 0.5*(rho(4) + rho(5))]
    endif
    call check_merged(error, desc, expect_zero=zero)
  enddo ; enddo ; enddo

  ! The estimate of the squared first mode speed is compared with min_speed**2, below which all speeds are zero.
  do ie=1,2 ; do ib=1,2 ; do ia=1,2
    use_EOS = (ie == 1) ; better = (ib == 2) ; below = (ia == 1) ; fac = merge(0.9, 1.1, below)
    desc = "floor "//merge("below", "above", below)//" the estimate, EOS="//merge("T", "F", use_EOS)// &
           ", better_est="//merge("T", "F", better)
    mass(:) = [50., 150., 100., 120., 80.] * rho0
    rho(:) = [1026.0, 1026.7, 1027.5, 1028.0, 1028.8]
    call set_column(fx, st, mass, rho, use_EOS, salt=.true.)
    tol = merge(1.0e-9, 1.0e-3, better)
    call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=better, wave_speed_tol=tol, &
                         min_speed=sqrt(fac * c2_est(fx, mass, rho, use_EOS, better)) * fx%US%m_s_to_L_T)
    mc = mass ; rc = rho ; ri = mids(rho) ; grp = [1, 2, 3, 4, 5]
    call check_merged(error, desc, expect_zero=.not.below)
  enddo ; enddo ; enddo

  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)
contains
  !> Compare wave_speed and wave_speeds with the reference solution of the merged column in mc, rc and ri, or
  !! check that they give zeros
  subroutine check_merged(error, more, expect_zero, ws_only, nmodes)
    type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
    character(len=*),           intent(in) :: more        !< A description of the case
    logical,          optional, intent(in) :: expect_zero !< If true, the speeds are zero
    logical,          optional, intent(in) :: ws_only     !< If true, only check wave_speed
    integer,          optional, intent(in) :: nmodes      !< The number of modes to check, by default 3
    real :: tol_c ! The relative tolerance of the speeds [nondim]
    logical :: zeros, no_ws

    zeros = .false. ; if (present(expect_zero)) zeros = expect_zero
    no_ws = .false. ; if (present(ws_only)) no_ws = ws_only
    ! The speeds are found to 1e-7 when the iterations stop at 1e-3 of the eigenvalue.
    tol_c = merge(1.0e-8, 1.0e-6, better .and. (tol < 1.0e-6))
    nm = 3 ; if (present(nmodes)) nm = nmodes
    nm = min(nm, size(mc) - 1)
    call ref_wave_modes(fx, mc, gp_col(fx, rc, use_EOS, ri), mc / rho0, nm, r)
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
    if (zeros) then
      call check_real(error, cg(is,js), 0.0, thr=0.0, more="wave_speed gives zero, "//more)
    else
      call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, r%c(1), thr=merge(1.0e-10, 1.0e-6, tol < 1.0e-6), &
                      rel=.true., more="wave_speed, "//more)
    endif
    if (no_ws) return
    if (non_bous(fx) .and. .not.(use_EOS .or. better)) return  ! wave_speeds gives zero speeds here (#109).
    call run_ws(fx, st, CS, nm, o)
    if (zeros) then
      call check_real(error, maxval(abs(o%cn(is,js,:))) + abs(o%Nb(is,js)) + maxval(abs(o%w(is,js,:,:))) + &
                      maxval(abs(o%iw2(is,js,:))), 0.0, thr=0.0, more="wave_speeds gives zeros, "//more)
    else
      call check_ref(error, fx, o, is, js, mass, grp, r, tol_c=tol_c, tol_s=1.0e-9, more="wave_speeds, "//more)
    endif
  end subroutine check_merged
end subroutine test_merge_limits

!> Check a stable column with a thin layer at the bottom that is a little denser than the layer above it.  With
!! the better estimate the thin layer is merged with the layer above it, as the step between them is multiplied
!! by the product of their masses, and the merged layer is stable with respect to the layers above it.  Without the
!! better estimate the step is multiplied by the sum of the masses and a layer that is thicker than the limit of
!! 1 cm for 500 m is kept.
subroutine test_thin_bottom_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  type(ws_out) :: o
  type(ref_modes) :: r
  real, allocatable :: cg(:,:)       ! The first mode speeds [L T-1 ~> m s-1]
  real, allocatable :: Rlay_save(:)  ! The layer target densities of the fixture [R ~> kg m-3]
  real :: rho0       ! The reference density [kg m-3]
  real :: mass(5)    ! The masses per unit area of the model layers [kg m-2]
  real, parameter :: rho(5) = [1026., 1027., 1028., 1028.5, 1029.] ! The layer densities [kg m-3]
  real, parameter :: thin(4) = [0.005, 0.02, 0.05, 0.1] ! The heights of the thin layer [m]
  real :: rm         ! The density of the merged bottom layer [kg m-3]
  real :: ri4        ! The density at which the derivative of specific volume above the merged layer is
                     ! taken [kg m-3]
  integer :: is, js, ie, ib, it
  logical :: use_EOS, better, merged
  character(len=:), allocatable :: desc

  call test_fixture_init(fx, "wave_nb_thin_bottom", eos_lines)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(Rlay_save, source=fx%GV%Rlay)
  rho0 = rho0_mks(fx)
  do ie=1,2 ; do ib=1,2 ; do it=1,4
    use_EOS = (ie == 1) ; better = (ib == 2)
    desc = "thin layer case "//ichar_str(it)//", EOS="//merge("T", "F", use_EOS)//", better_est="// &
           merge("T", "F", better)
    mass(:) = [100., 100., 100., 200., thin(it)] * rho0
    call set_column(fx, st, mass, [rho(1), rho(2), rho(3), rho(4), rho(5)], use_EOS)
    ! The default tolerances set the limits of the merging.
    call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=better, wave_speed_tol=1.0e-3)
    merged = better .or. (it == 1)
    rm = (mass(4) * rho(4) + mass(5) * rho(5)) / (mass(4) + mass(5))
    ! The layer thinner than 1 cm is merged before the interfaces are found, and the other ones after.
    ri4 = 0.5 * (rho(3) + rho(4)) ; if (it == 1) ri4 = 0.5 * (rho(3) + rm)
    if (merged) then
      call ref_wave_modes(fx, [mass(1), mass(2), mass(3), mass(4) + mass(5)], &
                          gp_col(fx, [rho(1), rho(2), rho(3), rm], use_EOS, [0.0, 1026.5, 1027.5, ri4]), &
                          [mass(1), mass(2), mass(3), mass(4) + mass(5)] / rho0, 3, r)
    else
      call ref_wave_modes(fx, mass, gp_col(fx, rho, use_EOS), mass / rho0, 3, r)
    endif
    ! In the fully non-Boussinesq mode with layer densities and the better estimate, the backtracking of
    ! wave_speed merges the layers above (#430, tested in test_MOM_wave_speed_nonbous_bugs).
    if (.not.(non_bous(fx) .and. better .and. .not.use_EOS)) then
      call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
      call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, r%c(1), thr=1.0e-6, rel=.true., more="wave_speed, "//desc)
    endif
    if (non_bous(fx) .and. .not.(use_EOS .or. better)) cycle  ! wave_speeds gives zero speeds here (#109).
    call run_ws(fx, st, CS, 3, o)
    if (merged) then
      call check_ref(error, fx, o, is, js, mass, [1, 2, 3, 4, 4], r, tol_c=1.0e-6, tol_s=1.0e-9, &
                     more="wave_speeds, "//desc)
    else
      call check_ref(error, fx, o, is, js, mass, [1, 2, 3, 4, 5], r, tol_c=1.0e-6, tol_s=1.0e-9, &
                     more="wave_speeds, "//desc)
    endif
  enddo ; enddo ; enddo
  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)
end subroutine test_thin_bottom_layer

!> Check wave_speed with the better estimate and layer densities in a stable column with a thin layer at the
!! bottom (that of test_thin_bottom_layer).  The thin layer is merged with the layer above it, and the merged
!! layer is stable with respect to the layers above, but in the fully non-Boussinesq mode the backtracking test
!! multiplies the steps between the layers above by the mass of the thin layer instead of their own masses
!! (MOM_wave_speed.F90, the "nonBous .and. better_est" branch of the backtracking without an equation of state), so
!! that they are merged as well, and the speeds are zero or too small (#430).
subroutine test_bug_backtrack_thin(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  type(ref_modes) :: r
  real, allocatable :: cg(:,:)       ! The first mode speeds [L T-1 ~> m s-1]
  real, allocatable :: Rlay_save(:)  ! The layer target densities of the fixture [R ~> kg m-3]
  real :: rho0       ! The reference density [kg m-3]
  real :: mass(5)    ! The masses per unit area of the model layers [kg m-2]
  real, parameter :: rho(5) = [1026., 1027., 1028., 1028.5, 1029.] ! The layer densities [kg m-3]
  real, parameter :: thin(3) = [0.02, 0.05, 0.1] ! The heights of the thin layer [m]
  real :: rm         ! The density of the merged bottom layer [kg m-3]
  integer :: it

  call test_fixture_init(fx, "wave_nb_bug_thin")
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(Rlay_save, source=fx%GV%Rlay)
  rho0 = rho0_mks(fx)
  call wave_speed_init(CS, fx%GV, better_speed_est=.true.)
  do it=1,3
    mass(:) = [100., 100., 100., 200., thin(it)] * rho0
    call set_column(fx, st, mass, [rho(1), rho(2), rho(3), rho(4), rho(5)], .false.)
    rm = (mass(4) * rho(4) + mass(5) * rho(5)) / (mass(4) + mass(5))
    call ref_wave_modes(fx, [mass(1), mass(2), mass(3), mass(4) + mass(5)], &
                        gp_col(fx, [rho(1), rho(2), rho(3), rm], .false.), &
                        [mass(1), mass(2), mass(3), mass(4) + mass(5)] / rho0, 1, r)
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
    call check_real(error, cg(fx%G%isc,fx%G%jsc) * fx%US%L_T_to_m_s, r%c(1), thr=1.0e-6, rel=.true., &
                    more="wave_speed with a thin bottom layer, case "//ichar_str(it))
  enddo
  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)
end subroutine test_bug_backtrack_thin

!> Check the limit of the backtracking of wave_speed with layer densities, with the column of test_merge_limits
!! in which the merged bottom pair is 10% above the limit, so that it should not be merged with the layer above.
!! In the fully non-Boussinesq mode the backtracking test without an equation of state uses twice tol_merge,
!! unlike the other branches of the same test (#430), so that the layers are merged.
subroutine test_bug_backtrack_tol(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  type(ref_modes) :: r
  real, allocatable :: cg(:,:)       ! The first mode speeds [L T-1 ~> m s-1]
  real, allocatable :: Rlay_save(:)  ! The layer target densities of the fixture [R ~> kg m-3]
  real :: rho0       ! The reference density [kg m-3]
  real :: mass(5), rho(5) ! The masses per unit area [kg m-2] and densities [kg m-3] of the model layers
  real :: gp_lim     ! The reduced gravity at the limit [m4 kg-1 s-2]
  real :: gp_sum     ! A sum of reduced gravities times masses [m2 s-2]
  real :: r45        ! The density of the merged bottom pair [kg m-3]
  integer :: ib
  logical :: better

  call test_fixture_init(fx, "wave_nb_bug_tol")
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(Rlay_save, source=fx%GV%Rlay)
  rho0 = rho0_mks(fx)
  mass(:) = 200.0 * rho0
  do ib=1,2
    better = (ib == 2)
    call wave_speed_init(CS, fx%GV, better_speed_est=better, wave_speed_tol=1.0e-3)
    rho(1:4) = rho_from_steps(fx, 1026.0, [2.0, 2.0, 2.0])
    if (better) then
      gp_sum = 160.0 * gprime_ref(fx, rho(1), rho(2), .false.) + 240.0 * gprime_ref(fx, rho(2), rho(3), .false.) + &
               240.0 * gprime_ref(fx, rho(3), rho(4), .false.)
      gp_lim = ((1.0e-3 / 5.0) * gp_sum) / 80.0
    else
      gp_sum = 200.0 * (gprime_ref(fx, rho(1), rho(2), .false.) + gprime_ref(fx, rho(2), rho(3), .false.) + &
                        gprime_ref(fx, rho(3), rho(4), .false.))
      gp_lim = (1.0e-3 * gp_sum) / 600.0
    endif
    r45 = rho_below(fx, rho(3), 1.1 * gp_lim, .false., 0.0)
    rho(5) = 2.0 * r45 - rho(4)
    call set_column(fx, st, mass, rho, .false.)
    call ref_wave_modes(fx, [200., 200., 200., 400.] * rho0, gp_col(fx, [rho(1), rho(2), rho(3), r45], .false.), &
                        [200., 200., 200., 400.], 1, r)
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
    call check_real(error, cg(fx%G%isc,fx%G%jsc) * fx%US%L_T_to_m_s, r%c(1), thr=1.0e-6, rel=.true., &
                    more="wave_speed 10% above the backtracking limit, better_est="//merge("T", "F", better))
  enddo
  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)
end subroutine test_bug_backtrack_tol

end module MOM_wave_speed_nonbous_tests
