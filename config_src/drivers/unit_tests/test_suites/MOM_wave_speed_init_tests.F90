! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the baroclinic wave speed calculations in wave_speed and wave_speeds on the model grid of the
!! test fixture, with a linear or the full Wright equation of state or with layer target densities.
!!
!! The columns are built so that the eigenvalue problem has an analytic solution.  A column with two
!! distinct water masses has c^2 = g' h1 h2 / (h1 + h2) for its first mode, and a column of uniform
!! layers with a uniform stratification has the eigenvalues of a discrete second-difference operator,
!! c_n^2 = g' h / (2 (1 - cos(n pi / kc))) for kc layers, with mode structures w_n(K) = sin(n pi (K-1) / kc)
!! when they are normalized as in wave_speeds.  Columns of uneven layers, merged columns and a nonlinear equation
!! of state are compared with an independent reference solver (bisection with a Sturm count for the eigenvalues
!! and the three-term recurrence of the rows for the structures).  The inputs are set in MKS units and converted
!! with the unit scaling and the vertical grid of the fixture, and the results are compared in MKS units, so that
!! running the suite with dimensional rescaling tests dimensional consistency.
module MOM_wave_speed_init_tests

use MOM_EOS, only : EOS_type, EOS_init, calculate_density_derivs
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_variables, only : thermo_var_ptrs
use MOM_wave_speed, only : wave_speed, wave_speeds, wave_speed_init, wave_speed_set_param, wave_speed_CS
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
  real, allocatable :: iU2(:)   !< The integrals of u^2 [m-1]
  real, allocatable :: iN2w2(:) !< The integrals of N^2 w^2 [m s-2]
  real, allocatable :: zc(:)    !< The depths of the interfaces [m]
  real, allocatable :: hc(:)    !< The thicknesses of the layers [m]
  real :: Nb = 0.0              !< The buoyancy frequency at the bottom [s-1]
  real :: Htot = 0.0            !< The depth of the column [m]
end type ref_modes

character(len=60), parameter :: eos_lines(4) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8' ] !< The parameters of the linear equation of
                       !! state, in which the density of a layer is 1000 - 0.2 T + 0.8 S [kg m-3]
real, parameter :: drho_dT = 0.2 !< The magnitude of the change in density with temperature [kg m-3 degC-1]
real, parameter :: drho_dS = 0.8 !< The change in density with salinity [kg m-3 ppt-1]
real, parameter :: pi = 4.0 * atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]

contains

!> Collect the tests of the wave speed calculations
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("two-layer first mode speed has the closed form", test_two_layer), &
    new_unittest("wave_speeds two-layer column has analytic structures", test_two_layer_structure), &
    new_unittest("unstratified and convective columns have no wave speed", test_unstratified), &
    new_unittest("min_speed floors the first mode speed", test_min_speed), &
    new_unittest("uniform stratification gives the discrete cosine eigenvalues", test_uniform_modes), &
    new_unittest("uniform stratification mode structures and integrals", test_uniform_structure), &
    new_unittest("wave_speeds bug flags and mode threshold", test_wave_speeds_flags), &
    new_unittest("equivalent barotropic mode in uniform stratification", test_ebt_uniform), &
    new_unittest("equivalent barotropic mode with monotonic N2", test_ebt_mono_N2), &
    new_unittest("land points and halo regions", test_land_and_halo), &
    new_unittest("layer densities without an equation of state", test_layer_density), &
    new_unittest("convective and massless layers are merged", test_merging), &
    new_unittest("wave_speed agrees with wave_speeds in a general column", test_general_column), &
    new_unittest("backtracking merges of layers in the column", test_backtrack_merging), &
    new_unittest("wave_speeds with layer densities and a halo", test_wave_speeds_density), &
    new_unittest("wave_speeds in columns with merged layers", test_merged_modes), &
    new_unittest("wave_speeds and wave_speed agree with a reference solver", test_reference_columns), &
    new_unittest("wave_speed_tol and min_speed with both speed estimates", test_tolerance_and_floor), &
    new_unittest("equivalent barotropic mode against a reference solver", test_ebt_reference), &
    new_unittest("thin layers and small steps are merged at their limits", test_merge_limits), &
    new_unittest("merged layers with different salinities", test_merged_salinity), &
    new_unittest("WRIGHT_FULL equation of state with a merged layer", test_wright_eos) ]
end subroutine collect_tests

!> Allocate the thermodynamic state of a test and set up its equation of state
subroutine init_state(fx, st, use_EOS)
  type(test_fixture_type),    intent(inout) :: fx     !< The model setup, with the parameters of the test
  type(wave_state), target,   intent(inout) :: st     !< The state to set up
  logical,                    intent(in)    :: use_EOS !< If true, point the thermodynamics at an equation
                                                      !! of state
  integer :: isd, ied, jsd, jed, nz

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  allocate(st%T(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%S(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%h(isd:ied,jsd:jed,nz), source=0.0)
  if (use_EOS) then
    call EOS_init(fx%PF, st%EOS, fx%US)
    st%tv%eqn_of_state => st%EOS
    st%tv%T => st%T ; st%tv%S => st%S
  endif
end subroutine init_state

!> Set every column to the same layer thicknesses, temperatures and salinities, given in MKS units
subroutine set_column(fx, st, dz, Tk, Sk)
  type(test_fixture_type),    intent(in)    :: fx    !< The model setup
  type(wave_state),           intent(inout) :: st    !< The state to set
  real,                       intent(in)    :: dz(:) !< The layer thicknesses [m]
  real,                       intent(in)    :: Tk(:) !< The layer temperatures [degC]
  real, optional,             intent(in)    :: Sk(:) !< The layer salinities [ppt]
  integer :: k

  do k=1,fx%GV%ke
    st%h(:,:,k) = dz(k) * fx%GV%m_to_H
    st%T(:,:,k) = Tk(k) * fx%US%degC_to_C
    st%S(:,:,k) = 0.0
    if (present(Sk)) st%S(:,:,k) = Sk(k) * fx%US%ppt_to_S
  enddo
end subroutine set_column

!> The reduced gravity across an interface with a given density difference, in MKS units [m s-2]
real function gprime_mks(fx, drho)
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  real,                    intent(in) :: drho !< The density difference across the interface [kg m-3]

  gprime_mks = ((fx%GV%g_Earth_Z_T2 * (fx%US%Z_to_m * fx%US%s_to_T**2)) * drho) / (fx%GV%Rho0 * fx%US%R_to_kg_m3)
end function gprime_mks

!> The squared first mode speed of a column with two layers of thicknesses h1 and h2 and a reduced gravity
!! gp between them, [m2 s-2]
real function c2_two_layer(gp, h1, h2)
  real, intent(in) :: gp !< The reduced gravity across the interface [m s-2]
  real, intent(in) :: h1 !< The thickness of the upper layer [m]
  real, intent(in) :: h2 !< The thickness of the lower layer [m]

  c2_two_layer = (gp * h1 * h2) / (h1 + h2)
end function c2_two_layer

!> Check that the speeds in all ocean points of the grid match an expected speed that depends on the column
subroutine check_speeds(error, fx, cg, ref, more, rel)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type), intent(in) :: fx   !< The model setup
  real,                    intent(in) :: cg(fx%G%isd:,fx%G%jsd:) !< The wave speeds [L T-1 ~> m s-1]
  real,                    intent(in) :: ref(fx%G%isd:,fx%G%jsd:) !< The expected speeds [m s-1]
  character(len=*),        intent(in) :: more !< A description of the case
  real,                    intent(in) :: rel  !< The relative tolerance [nondim]
  integer :: i, j

  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, cg(i,j) * fx%US%L_T_to_m_s, ref(i,j), thr=rel, rel=.true., &
                    more=more//": speed at i="//ichar_str(i-fx%G%isc+1)//" j="//ichar_str(j-fx%G%jsc+1))
  enddo ; enddo
end subroutine check_speeds

!> The text of a small integer
function ichar_str(n) result(s)
  integer, intent(in) :: n !< The integer
  character(len=:), allocatable :: s !< Its text
  character(len=12) :: buf

  write(buf, '(i0)') n
  s = trim(buf)
end function ichar_str

!> Check the first mode speed of columns with two water masses against c^2 = g' h1 h2 / (h1 + h2)
subroutine test_two_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: cg(:,:), ref(:,:)
  real :: dzs(5, 3)   ! Layer thicknesses of the three cases [m]
  integer :: nup(3)   ! The number of layers in the upper water mass of each case
  real :: dT(3)       ! The temperature difference between the water masses of each case [degC]
  real :: Tk(5)       ! The layer temperatures [degC]
  real :: gp, h1, h2  ! The reduced gravity [m s-2] and the thicknesses of the water masses [m]
  integer :: ic, i, j, k, ib
  logical :: better

  call test_fixture_init(fx, "wave_two_layer", eos_lines)
  call init_state(fx, st, .true.)
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), ref(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  dzs(:,1) = [50., 150., 100., 100., 100.] ; nup(1) = 2 ; dT(1) = 4.0   ! Water masses of 200 and 300 m
  dzs(:,2) = [50., 150., 100., 100., 100.] ; nup(2) = 1 ; dT(2) = 1.0    ! 50 and 450 m
  dzs(:,3) = [100., 100., 100., 100., 100.] ; nup(3) = 4 ; dT(3) = 9.0  ! 400 and 100 m

  do ib=1,2
    better = (ib == 2)
    call wave_speed_init(CS, fx%GV, better_speed_est=better)
    do ic=1,3
      Tk(:) = 0.0 ; Tk(1:nup(ic)) = dT(ic)
      call set_column(fx, st, dzs(:,ic), Tk)
      ! Make the temperature difference depend on the position so that each column is solved separately
      do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
        st%T(i,j,1:nup(ic)) = dT(ic) * (1.0 + 0.25*real(i-fx%G%isc)) * fx%US%degC_to_C
        h1 = sum(dzs(1:nup(ic),ic)) ; h2 = sum(dzs(nup(ic)+1:5,ic))
        gp = gprime_mks(fx, drho_dT * dT(ic) * (1.0 + 0.25*real(i-fx%G%isc)))
        ref(i,j) = sqrt(c2_two_layer(gp, h1, h2))
      enddo ; enddo
      call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
      call check_speeds(error, fx, cg, ref, "case "//ichar_str(ic)//" better_est="//merge("T", "F", better), &
                        rel=1.0e-9)
    enddo
  enddo
  call test_fixture_end(fx)
end subroutine test_two_layer

!> Check the mode structures and integrals that wave_speeds returns for a column with two water masses, for
!! which the first mode has w = z / h1 above the interface and (H - z) / h2 below it.
subroutine test_two_layer_structure(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: w(:,:,:,:), u(:,:,:,:), cn(:,:,:), umax(:,:,:), ubot(:,:,:), Nb(:,:)
  real, allocatable :: iw2(:,:,:), iU2(:,:,:), iN2w2(:,:,:)
  real, parameter :: dz(5) = [100., 100., 100., 100., 100.] ! Layer thicknesses [m]
  real :: Tk(5)       ! The layer temperatures [degC]
  real :: gp, h1, h2, H  ! The reduced gravity [m s-2], the water mass thicknesses and total depth [m]
  real :: wref(6), uref(5) ! Expected vertical velocity [nondim] and its derivative [m-1] profiles
  real :: z           ! The depth of an interface [m]
  integer :: k, is, js, nmodes

  call test_fixture_init(fx, "wave_two_layer_struct", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc ; nmodes = 3
  call wave_speed_init(CS, fx%GV, c1_thresh=0.0)
  Tk = [5., 5., 5., 0., 0.]
  call set_column(fx, st, dz, Tk)
  call alloc_outputs(fx, nmodes, w, u, cn, umax, ubot, Nb, iw2, iU2, iN2w2)
  call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, nmodes, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)

  h1 = 300.0 ; h2 = 200.0 ; H = 500.0
  gp = gprime_mks(fx, drho_dT * 5.0)
  call check_real(error, cn(is,js,1) * fx%US%L_T_to_m_s, sqrt(c2_two_layer(gp, h1, h2)), thr=1e-9, rel=.true., &
                  more="mode 1 speed of two water masses")
  call check_real(error, cn(is,js,2) * fx%US%L_T_to_m_s, 0.0, thr=0.0, more="no second mode in two layers")
  call check_real(error, cn(is,js,3) * fx%US%L_T_to_m_s, 0.0, thr=0.0, more="no third mode in two layers")
  do k=1,6
    z = 100.0 * real(k-1)
    wref(k) = merge(z / h1, (H - z) / h2, z <= h1)
  enddo
  call check_real_array(error, w(is,js,:,1), wref, thr=1e-9, &
                        more="w profile of the first mode is piecewise linear")
  uref(:) = [(merge(-1.0 / h1, 1.0 / h2, k <= 3), k=1,5)]
  call check_real_array(error, u(is,js,:,1) * fx%US%m_to_Z, uref, thr=1e-12, &
                        more="u profile is minus dw/dz")
  call check_real(error, ubot(is,js,1) * fx%US%m_to_Z, 1.0 / h2, thr=1e-9, rel=.true., more="bottom u value")
  call check_real(error, umax(is,js,1) * fx%US%m_to_Z, 1.0 / h2, thr=1e-9, rel=.true., &
                  more="maximum of u is in the thinner water mass")
  call check_real(error, iw2(is,js,1) * fx%GV%H_to_m, 0.5 * H, thr=1e-9, rel=.true., &
                  more="w^2 is normalized to half the depth")
  call check_real(error, iU2(is,js,1) * (fx%GV%H_to_m * fx%US%m_to_Z**2), (1.0 / h1) + (1.0 / h2), thr=1e-9, &
                  rel=.true., more="integral of u^2")
  call check_real(error, Nb(is,js) * fx%US%s_to_T, sqrt((2.0 * gp) / H), thr=1e-9, rel=.true., &
                  more="buoyancy frequency from g' / mean thickness")
  call check_real(error, iN2w2(is,js,1) * (fx%GV%H_to_m * fx%US%s_to_T**2), gp, thr=1e-9, rel=.true., &
                  more="integral of N^2 w^2 is N^2 H / 2 = g'")
  call test_fixture_end(fx)
end subroutine test_two_layer_structure

!> Allocate the output arrays of wave_speeds
subroutine alloc_outputs(fx, nmodes, w, u, cn, umax, ubot, Nb, iw2, iU2, iN2w2)
  type(test_fixture_type),  intent(in) :: fx !< The model setup
  integer,                  intent(in) :: nmodes !< The number of modes
  real, allocatable, intent(out) :: w(:,:,:,:)   !< Vertical velocity profiles [nondim]
  real, allocatable, intent(out) :: u(:,:,:,:)   !< Horizontal velocity profiles [Z-1 ~> m-1]
  real, allocatable, intent(out) :: cn(:,:,:)    !< Wave speeds [L T-1 ~> m s-1]
  real, allocatable, intent(out) :: umax(:,:,:)  !< Maximum of u [Z-1 ~> m-1]
  real, allocatable, intent(out) :: ubot(:,:,:)  !< Bottom value of u [Z-1 ~> m-1]
  real, allocatable, intent(out) :: Nb(:,:)      !< Bottom buoyancy frequency [T-1 ~> s-1]
  real, allocatable, intent(out) :: iw2(:,:,:)   !< Integral of w^2 [H ~> m or kg m-2]
  real, allocatable, intent(out) :: iU2(:,:,:)   !< Integral of u^2 [H Z-2 ~> m-1 or kg m-4]
  real, allocatable, intent(out) :: iN2w2(:,:,:) !< Integral of N^2 w^2 [H T-2 ~> m s-2 or kg m-2 s-2]
  integer :: isd, ied, jsd, jed, nz

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  allocate(w(isd:ied,jsd:jed,nz+1,nmodes), u(isd:ied,jsd:jed,nz,nmodes))
  allocate(cn(isd:ied,jsd:jed,nmodes), umax(isd:ied,jsd:jed,nmodes), ubot(isd:ied,jsd:jed,nmodes))
  allocate(Nb(isd:ied,jsd:jed), iw2(isd:ied,jsd:jed,nmodes), iU2(isd:ied,jsd:jed,nmodes))
  allocate(iN2w2(isd:ied,jsd:jed,nmodes))
end subroutine alloc_outputs

!> Allocate the outputs of wave_speeds in a ws_out type and calculate them
subroutine run_ws(fx, st, CS, nmodes, o, halo)
  type(test_fixture_type), intent(in)    :: fx     !< The model setup
  type(wave_state),        intent(in)    :: st     !< The thermodynamic state and layer thicknesses
  type(wave_speed_CS),     intent(in)    :: CS     !< The wave speed control structure
  integer,                 intent(in)    :: nmodes !< The number of modes
  type(ws_out),            intent(inout) :: o      !< The outputs of wave_speeds
  integer, optional,       intent(in)    :: halo   !< The halo size to pass to wave_speeds

  if (allocated(o%cn)) then
    if (size(o%cn, 3) /= nmodes) deallocate(o%cn)
  endif
  if (.not.allocated(o%cn)) &
    call alloc_outputs(fx, nmodes, o%w, o%u, o%cn, o%umax, o%ubot, o%Nb, o%iw2, o%iU2, o%iN2w2)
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

!> Find the reference speeds and structures of the first nm baroclinic modes of a column of layers, with a rigid
!! lid and a flat bottom, normalized and integrated as in wave_speeds, in MKS units for a Boussinesq model.  The
!! interface displacements w satisfy  (w(K-1) - w(K)) / (g'(K) hc(k-1)) + (w(K+1) - w(K)) / (g'(K) hc(k))
!! = -w(K) / c^2  at the interior interfaces, with w = 0 at the top and bottom, and are normalized so that the
!! trapezoidal integral of w^2 is half the depth, with w(2) > 0.  Then u = (w(k) - w(k+1)) / hc(k), and the
!! buoyancy frequency is N2(K) = 2 g'(K) / (hc(k-1) + hc(k)), extended to the top and bottom.
subroutine ref_wave_modes(hc, gp, nm, r)
  real,    intent(in)  :: hc(:) !< The thicknesses of the layers [m]
  real,    intent(in)  :: gp(:) !< The reduced gravity across the interfaces, gp(K) for K=2..nc [m s-2]
  integer, intent(in)  :: nm    !< The number of modes, at most nc-1
  type(ref_modes), intent(out) :: r !< The reference solution
  real :: sub(size(hc)-1), sup(size(hc)-1), dg(size(hc)-1) ! The matrix of the problem [s2 m-2]
  real :: x(size(hc)-1)  ! An eigenvector [nondim]
  real :: N2(size(hc)+1) ! The buoyancy frequency at the interfaces [s-2]
  real :: lam            ! An eigenvalue [s2 m-2]
  real :: w2             ! The integral of w^2 before normalization [m]
  integer :: nc, K, m

  nc = size(hc)
  allocate(r%c(nm), r%w(nc+1,nm), r%u(nc,nm), r%iU2(nm), r%iN2w2(nm), r%zc(nc+1), r%hc(nc))
  r%hc(:) = hc(:)
  r%zc(1) = 0.0
  do K=2,nc+1 ; r%zc(K) = r%zc(K-1) + hc(K-1) ; enddo
  r%Htot = r%zc(nc+1)
  sub(:) = 0.0 ; sup(:) = 0.0
  do K=2,nc
    dg(K-1) = 1.0 / (gp(K) * hc(K-1)) + 1.0 / (gp(K) * hc(K))
    if (K > 2) sub(K-1) = 1.0 / (gp(K) * hc(K-1))
    sup(K-1) = 1.0 / (gp(K) * hc(K))
    N2(K) = (2.0 * gp(K)) / (hc(K-1) + hc(K))
  enddo
  N2(1) = N2(2) ; N2(nc+1) = N2(nc)
  r%Nb = sqrt(N2(nc+1))
  do m=1,nm
    call ref_eigen(sub, sup, dg, m, lam, x)
    r%c(m) = 1.0 / sqrt(lam)
    r%w(1,m) = 0.0 ; r%w(2:nc,m) = x(1:nc-1) ; r%w(nc+1,m) = 0.0
    w2 = 0.0
    do K=1,nc ; w2 = w2 + 0.5*(r%w(K,m)**2 + r%w(K+1,m)**2) * hc(K) ; enddo
    r%w(:,m) = r%w(:,m) * sqrt((0.5 * r%Htot) / w2)
    r%iU2(m) = 0.0 ; r%iN2w2(m) = 0.0
    do K=1,nc
      r%u(K,m) = (r%w(K,m) - r%w(K+1,m)) / hc(K)
      r%iU2(m) = r%iU2(m) + r%u(K,m)**2 * hc(K)
      r%iN2w2(m) = r%iN2w2(m) + 0.5*(r%w(K,m)**2 * N2(K) + r%w(K+1,m)**2 * N2(K+1)) * hc(K)
    enddo
  enddo
end subroutine ref_wave_modes

!> Find the reference speed and structure of the equivalent barotropic mode of a column of layers, as in
!! wave_speed: the pressure modes p satisfy  (p(k-1) - p(k)) / (g'(K) hc(k)) + (p(k+1) - p(k)) / (g'(K+1) hc(k))
!! = -p(k) / c^2, with no flux at the surface and p = -p(nc) one layer below the bottom, across a reduced gravity
!! equal to that of the deepest interface.  The structure is normalized by its surface value.
subroutine ref_ebt_mode(hc, gp, c, ms)
  real, intent(in)  :: hc(:) !< The thicknesses of the layers [m]
  real, intent(in)  :: gp(:) !< The reduced gravity across the interfaces, gp(K) for K=2..nc [m s-2]
  real, intent(out) :: c     !< The speed of the mode [m s-1]
  real, intent(out) :: ms(:) !< The structure of the mode in each layer [nondim]
  real :: sub(size(hc)), sup(size(hc)), dg(size(hc)) ! The matrix of the problem [s2 m-2]
  real :: lam ! The eigenvalue [s2 m-2]
  integer :: nc, k

  nc = size(hc)
  sub(:) = 0.0 ; sup(:) = 0.0
  do k=2,nc ; sub(k) = 1.0 / (gp(k) * hc(k)) ; enddo
  do k=1,nc-1 ; sup(k) = 1.0 / (gp(k+1) * hc(k)) ; enddo
  do k=1,nc-1 ; dg(k) = sub(k) + sup(k) ; enddo
  dg(nc) = 3.0 * sub(nc)
  call ref_eigen(sub, sup, dg, 1, lam, ms)
  c = 1.0 / sqrt(lam)
end subroutine ref_ebt_mode

!> Compare the outputs of wave_speeds at a point with a reference solution for the column of merged layers.  The
!! vertical velocities are linearly interpolated to the interfaces of the model layers, and the horizontal
!! velocities of the model layers in each merged layer are compared through their thickness-weighted sum.
subroutine check_ref(error, fx, o, i, j, h, grp, r, tol_c, tol_s, more)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(test_fixture_type), intent(in) :: fx     !< The model setup
  type(ws_out),            intent(in) :: o      !< The outputs of wave_speeds
  integer,                 intent(in) :: i      !< The i-index of the point
  integer,                 intent(in) :: j      !< The j-index of the point
  real,                    intent(in) :: h(:)   !< The thicknesses of the model layers [m]
  integer,                 intent(in) :: grp(:) !< The merged layer that contains each model layer
  type(ref_modes),         intent(in) :: r      !< The reference solution
  real,                    intent(in) :: tol_c  !< The relative tolerance of the speeds [nondim]
  real,                    intent(in) :: tol_s  !< The tolerance of the structures, relative to their
                                                !! magnitudes [nondim]
  character(len=*),        intent(in) :: more   !< A description of the case
  real :: wint(size(h)+1) ! The reference w at the model interfaces [nondim]
  real :: z               ! The depth of a model interface [m]
  real :: hu              ! The thickness-weighted sum of u in a merged layer [nondim]
  real :: umax            ! The largest reference value of u for a mode [m-1]
  real :: Z_to_mks        ! The factor that converts the units of u to m-1 [m-1 Z]
  character(len=:), allocatable :: mm ! The description of a mode
  integer :: m, K, kc, nm

  nm = size(r%c)
  Z_to_mks = fx%US%m_to_Z
  call check_real(error, o%Nb(i,j) * fx%US%s_to_T, r%Nb, thr=1.0e-12, rel=.true., more=more//": Nb")
  do m=1,nm
    mm = more//": mode "//ichar_str(m)
    call check_real(error, o%cn(i,j,m) * fx%US%L_T_to_m_s, r%c(m), thr=tol_c, rel=.true., more=mm//" speed")
    z = 0.0 ; kc = 1
    do K=1,size(h)+1
      if (K > 1) z = z + h(K-1)
      do while ((kc < size(r%hc)) .and. (z > r%zc(kc+1)))
        kc = kc + 1
      enddo
      wint(K) = r%w(kc,m) + (r%w(kc+1,m) - r%w(kc,m)) * ((z - r%zc(kc)) / r%hc(kc))
    enddo
    call check_real_array(error, o%w(i,j,:,m), wint, thr=tol_s, more=mm//" w")
    umax = maxval(abs(r%u(:,m)))
    do kc=1,size(r%hc)
      hu = 0.0
      do K=1,size(h) ; if (grp(K) == kc) hu = hu + h(K) * o%u(i,j,K,m) * Z_to_mks ; enddo
      call check_real(error, hu, r%hc(kc) * r%u(kc,m), thr=tol_s * umax * r%hc(kc), &
                      more=mm//" u in merged layer "//ichar_str(kc))
    enddo
    call check_real(error, o%umax(i,j,m) * Z_to_mks, umax, thr=tol_s, rel=.true., more=mm//" maximum of u")
    call check_real(error, o%ubot(i,j,m) * Z_to_mks, r%u(size(r%hc),m), thr=tol_s * umax, more=mm//" bottom u")
    call check_real(error, o%iw2(i,j,m) * fx%GV%H_to_m, 0.5 * r%Htot, thr=tol_s, rel=.true., &
                    more=mm//" integral of w^2")
    call check_real(error, o%iU2(i,j,m) * (fx%GV%H_to_m * Z_to_mks**2), r%iU2(m), thr=tol_s, rel=.true., &
                    more=mm//" integral of u^2")
    call check_real(error, o%iN2w2(i,j,m) * (fx%GV%H_to_m * fx%US%s_to_T**2), r%iN2w2(m), thr=tol_s, &
                    rel=.true., more=mm//" integral of N^2 w^2")
  enddo
end subroutine check_ref

!> The better estimate of the squared first mode speed of a column with a linear equation of state and uniform
!! salinity, the sum of g' times the distances of each interface from the top and bottom over the depth [m2 s-2]
real function c2_better_est(fx, hf, Tf)
  type(test_fixture_type), intent(in) :: fx    !< The model setup
  real,                    intent(in) :: hf(:) !< The layer thicknesses [m]
  real,                    intent(in) :: Tf(:) !< The layer temperatures [degC]
  real :: z ! The depth of an interface [m]
  integer :: K

  c2_better_est = 0.0 ; z = 0.0
  do K=2,size(hf)
    z = z + hf(K-1)
    c2_better_est = c2_better_est + (z * (sum(hf) - z) / sum(hf)) * &
                                    gprime_mks(fx, max(0.0, drho_dT * (Tf(K-1) - Tf(K))))
  enddo
end function c2_better_est

!> The reduced gravities across the interfaces of a column with a linear equation of state, [m s-2]
function gp_linear(fx, Tk, Sk) result(gp)
  type(test_fixture_type), intent(in) :: fx    !< The model setup
  real,                    intent(in) :: Tk(:) !< The layer temperatures [degC]
  real,                    intent(in) :: Sk(:) !< The layer salinities [ppt]
  real :: gp(size(Tk)) !< The reduced gravity across each interface below the first [m s-2]
  integer :: K

  gp(1) = 0.0
  do K=2,size(Tk)
    gp(K) = gprime_mks(fx, drho_dT * (Tk(K-1) - Tk(K)) + drho_dS * (Sk(K) - Sk(K-1)))
  enddo
end function gp_linear

!> Check that columns without stable stratification have zero wave speed and mode structure
subroutine test_unstratified(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: cg(:,:), ms(:,:,:)
  real, parameter :: dz(5) = [100., 100., 100., 100., 100.] ! Layer thicknesses [m]
  integer :: is, js

  call test_fixture_init(fx, "wave_unstratified", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), ms(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke))
  call wave_speed_init(CS, fx%GV, use_ebt_mode=.true.)

  call set_column(fx, st, dz, [3., 3., 3., 3., 3.])
  cg(:,:) = -1.0 ; ms(:,:,:) = -1.0
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, modal_structure=ms)
  call check_real(error, cg(is,js), 0.0, thr=0.0, more="uniform temperature gives zero speed")
  call check_real_array(error, ms(is,js,:), [0., 0., 0., 0., 0.], thr=0.0, more="and zero modal structure")

  call set_column(fx, st, dz, [0., 1., 2., 3., 4.])  ! Warmer (lighter) water below colder water
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, modal_structure=ms)
  call check_real(error, cg(is,js), 0.0, thr=0.0, more="statically unstable column gives zero speed")
  call check_real_array(error, ms(is,js,:), [0., 0., 0., 0., 0.], thr=0.0, &
                        more="statically unstable column gives zero modal structure")
  call test_fixture_end(fx)
end subroutine test_unstratified

!> Check that min_speed sets a floor below which the first mode speed is returned as zero
subroutine test_min_speed(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: cg(:,:)
  real, parameter :: dz(5) = [100., 100., 100., 100., 100.] ! Layer thicknesses [m]
  real :: gp, est ! The reduced gravity [m s-2] and the initial estimate of the squared speed [m2 s-2]
  integer :: is, js

  call test_fixture_init(fx, "wave_min_speed", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  call set_column(fx, st, dz, [2., 2., 0., 0., 0.])
  gp = gprime_mks(fx, drho_dT * 2.0)
  ! The initial estimate of c^2 sums g' times the mean of the thicknesses of the layers on either side of
  ! each interface, which is g' * 100 m here as only one of the layers' interfaces has a density difference
  est = 100.0 * gp

  call wave_speed_init(CS, fx%GV, min_speed=0.99*sqrt(est) * fx%US%m_s_to_L_T)
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
  call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, sqrt(c2_two_layer(gp, 200., 300.)), thr=1e-9, rel=.true., &
                  more="speed above the floor is returned")
  call wave_speed_set_param(CS, min_speed=1.01*sqrt(est) * fx%US%m_s_to_L_T)
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
  call check_real(error, cg(is,js), 0.0, thr=0.0, more="speed whose estimate is below the floor is zero")
  call test_fixture_end(fx)
end subroutine test_min_speed

!> Set a column of 5 equal layers with a uniform temperature difference between layers, in MKS units
subroutine set_uniform_N(fx, st, dz, dT)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(wave_state),        intent(inout) :: st !< The state to set
  real,                    intent(in)    :: dz !< The layer thickness [m]
  real,                    intent(in)    :: dT !< The temperature decrease from each layer to the next [degC]
  real :: Tk(5), dzk(5)
  integer :: k

  do k=1,5 ; Tk(k) = dT * real(5-k) ; dzk(k) = dz ; enddo
  call set_column(fx, st, dzk, Tk)
end subroutine set_uniform_N

!> Check the first four mode speeds of a uniformly stratified column against the discrete eigenvalues
subroutine test_uniform_modes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: w(:,:,:,:), u(:,:,:,:), cn(:,:,:), umax(:,:,:), ubot(:,:,:), Nb(:,:)
  real, allocatable :: iw2(:,:,:), iU2(:,:,:), iN2w2(:,:,:), cg(:,:)
  real :: gp, dz, cref, cprev ! Reduced gravity [m s-2], layer thickness [m], reference and previous speeds [m s-1]
  integer :: n, is, js, ib
  logical :: better

  call test_fixture_init(fx, "wave_uniform_modes", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  call alloc_outputs(fx, 4, w, u, cn, umax, ubot, Nb, iw2, iU2, iN2w2)
  dz = 80.0
  call set_uniform_N(fx, st, dz, 1.5)
  gp = gprime_mks(fx, drho_dT * 1.5)
  do ib=1,2
    better = (ib == 2)
    call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=better)
    call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 4, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
    cprev = huge(1.0)
    do n=1,4
      cref = sqrt((gp * dz) / (2.0 * (1.0 - cos(real(n) * pi / 5.0))))
      ! The Newton iterations stop when the last step is below 1e-3 of the eigenvalue, after which the error is
      ! of order 1e-6 (see test_reference_columns).
      call check_real(error, cn(is,js,n) * fx%US%L_T_to_m_s, cref, thr=1.0e-6, rel=.true., &
                      more="mode "//ichar_str(n)//" speed, better_est="//merge("T", "F", better))
      call check(error, cn(is,js,n) * fx%US%L_T_to_m_s < cprev, more="mode "//ichar_str(n)//" is slower")
      cprev = cn(is,js,n) * fx%US%L_T_to_m_s
    enddo
    ! The first mode approaches N H / pi as the number of layers increases, from above
    call check_real(error, cn(is,js,1) * fx%US%L_T_to_m_s, sqrt(gp / dz) * 5.0 * dz / pi, thr=2.0e-2, rel=.true., &
                    more="mode 1 speed is close to the continuous N H / pi")
    call check(error, cn(is,js,1) * fx%US%L_T_to_m_s > sqrt(gp / dz) * 5.0 * dz / pi, &
               more="mode 1 speed of the discrete column exceeds N H / pi")
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
    call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cn(is,js,1) * fx%US%L_T_to_m_s, thr=1.0e-6, rel=.true., &
                    more="wave_speed gives the speed of mode 1 of wave_speeds")
  enddo
  call test_fixture_end(fx)
end subroutine test_uniform_modes

!> Check the mode structures, orthogonality and integrals of the modes of a uniformly stratified column
subroutine test_uniform_structure(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: w(:,:,:,:), u(:,:,:,:), cn(:,:,:), umax(:,:,:), ubot(:,:,:), Nb(:,:)
  real, allocatable :: iw2(:,:,:), iU2(:,:,:), iN2w2(:,:,:)
  real :: gp, dz, N2, wref(6), uref(5), dot, cmks ! Parameters and reference profiles in MKS units
  integer :: n, k, is, js

  call test_fixture_init(fx, "wave_uniform_structure", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  call alloc_outputs(fx, 3, w, u, cn, umax, ubot, Nb, iw2, iU2, iN2w2)
  dz = 80.0
  call set_uniform_N(fx, st, dz, 1.5)
  gp = gprime_mks(fx, drho_dT * 1.5)
  N2 = gp / dz
  call wave_speed_init(CS, fx%GV, c1_thresh=0.0)
  call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 3, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)

  call check_real(error, Nb(is,js) * fx%US%s_to_T, sqrt(N2), thr=1e-9, rel=.true., more="bottom N from g' / dz")
  ! Only the structures of modes 1 and 3 are checked.  The structures of the higher modes are found by inverse
  ! iteration from a uniform first guess, which has no component of the antisymmetric mode 2 of this symmetric
  ! column, so that the structure returned for mode 2 is not an eigenvector, although its speed is correct
  ! (#426, checked in test_MOM_wave_speed_init_bugs).
  do n=1,3,2
    do k=1,6 ; wref(k) = sin((real(n) * pi * real(k-1)) / 5.0) ; enddo
    call check_real_array(error, w(is,js,:,n), wref, thr=1.0e-9, more="mode "//ichar_str(n)//" w = sin(n pi z / H)")
    do k=1,5 ; uref(k) = (wref(k) - wref(k+1)) / dz ; enddo
    call check_real_array(error, u(is,js,:,n) * fx%US%m_to_Z, uref, thr=1.0e-9 / dz, &
                          more="mode "//ichar_str(n)//" u = -dw/dz")
    call check_real(error, ubot(is,js,n) * fx%US%m_to_Z, u(is,js,5,n) * fx%US%m_to_Z, thr=1e-9, rel=.true., &
                    more="mode "//ichar_str(n)//" bottom u")
    call check_real(error, umax(is,js,n) * fx%US%m_to_Z, maxval(abs(u(is,js,:,n))) * fx%US%m_to_Z, thr=1e-9, &
                    rel=.true., more="mode "//ichar_str(n)//" maximum of u")
    call check_real(error, iw2(is,js,n) * fx%GV%H_to_m, 2.5 * dz, thr=1e-9, rel=.true., &
                    more="mode "//ichar_str(n)//" integral of w^2 is H / 2")
    call check_real(error, iN2w2(is,js,n) * (fx%GV%H_to_m * fx%US%s_to_T**2), N2 * 2.5 * dz, thr=1e-9, rel=.true., &
                    more="mode "//ichar_str(n)//" integral of N^2 w^2")
    ! For eigenvectors of the discrete problem, the integral of u^2 is (integral of N^2 w^2) / c^2
    cmks = cn(is,js,n) * fx%US%L_T_to_m_s
    call check_real(error, iU2(is,js,n) * (fx%GV%H_to_m * fx%US%m_to_Z**2), &
                    (N2 * 2.5 * dz) / cmks**2, thr=2.0e-6, rel=.true., &
                    more="mode "//ichar_str(n)//" integral of u^2")
  enddo
  dot = sum(w(is,js,:,1) * w(is,js,:,3))
  call check_real(error, dot, 0.0, thr=1.0e-9, more="modes 1 and 3 are orthogonal")
  call test_fixture_end(fx)
end subroutine test_uniform_structure

!> Check the options of wave_speeds for the speed threshold, the indexing bug and the Newton bug
subroutine test_wave_speeds_flags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: w(:,:,:,:), u(:,:,:,:), cn(:,:,:), umax(:,:,:), ubot(:,:,:), Nb(:,:)
  real, allocatable :: iw2(:,:,:), iU2(:,:,:), iN2w2(:,:,:)
  real, allocatable :: cn_ref(:), ubot_ref(:), umax_ref(:), iU2_ref(:), iw2_ref(:)
  real :: c1 ! The mode 1 speed [m s-1]
  integer :: is, js, n

  call test_fixture_init(fx, "wave_flags", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  call alloc_outputs(fx, 3, w, u, cn, umax, ubot, Nb, iw2, iU2, iN2w2)
  call set_uniform_N(fx, st, 80.0, 1.5)

  call wave_speed_init(CS, fx%GV, c1_thresh=0.0)
  call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 3, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
  cn_ref = cn(is,js,:) * fx%US%L_T_to_m_s ; ubot_ref = ubot(is,js,:) ; umax_ref = umax(is,js,:)
  iU2_ref = iU2(is,js,:) ; iw2_ref = iw2(is,js,:)
  c1 = cn_ref(1)

  ! With the indexing bug, the outputs for modes 2 and 3 are stored one index too low.  The maximum and bottom
  ! values are overwritten, while the integrals are accumulated, so that index 1 has the sum of modes 1 and 2
  call wave_speed_set_param(CS, wave_speeds_indexing_bug=.true.)
  call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 3, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
  call check_real_array(error, cn(is,js,:) * fx%US%L_T_to_m_s, cn_ref, thr=1e-9, &
                        more="speeds are not changed by the indexing bug")
  call check_real(error, ubot(is,js,1), ubot_ref(2), thr=1e-9, rel=.true., more="bug: mode 2 u_struct_bot at index 1")
  call check_real(error, ubot(is,js,2), ubot_ref(3), thr=1e-9, rel=.true., more="bug: mode 3 u_struct_bot at index 2")
  call check_real(error, ubot(is,js,3), 0.0, thr=0.0, more="bug: nothing is stored at index 3")
  call check_real(error, umax(is,js,1), umax_ref(2), thr=1e-9, rel=.true., more="bug: mode 2 u_struct_max at index 1")
  call check_real(error, iU2(is,js,1), iU2_ref(1) + iU2_ref(2), thr=1e-9, rel=.true., &
                  more="bug: int_U2 at index 1 is the sum of modes 1 and 2")
  call check_real(error, iU2(is,js,2), iU2_ref(3), thr=1e-9, rel=.true., more="bug: mode 3 int_U2 at index 2")
  call check_real(error, iw2(is,js,1), iw2_ref(1) + iw2_ref(2), thr=1e-9, rel=.true., &
                  more="bug: int_w2 at index 1 is the sum of modes 1 and 2")
  call wave_speed_set_param(CS, wave_speeds_indexing_bug=.false.)

  ! The unsafeguarded Newton iteration of the legacy code still finds the roots for this smooth case
  call wave_speed_set_param(CS, wave_speeds_newton_bug=.true.)
  call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 3, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
  do n=1,3
    call check_real(error, cn(is,js,n) * fx%US%L_T_to_m_s, cn_ref(n), thr=1.0e-6, rel=.true., &
                    more="Newton bug: mode "//ichar_str(n)//" speed")
  enddo
  call wave_speed_set_param(CS, wave_speeds_newton_bug=.false.)

  ! Higher modes are not calculated if the first mode is slower than the threshold
  call wave_speed_set_param(CS, c1_thresh=1.01 * c1 * fx%US%m_s_to_L_T)
  call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 3, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
  call check_real(error, cn(is,js,1) * fx%US%L_T_to_m_s, c1, thr=1e-9, rel=.true., more="mode 1 with a high threshold")
  call check_real(error, cn(is,js,2), 0.0, thr=0.0, more="mode 2 is zero below the threshold")
  call check_real(error, cn(is,js,3), 0.0, thr=0.0, more="mode 3 is zero below the threshold")
  call wave_speed_set_param(CS, c1_thresh=0.99 * c1 * fx%US%m_s_to_L_T)
  call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 3, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
  call check_real(error, cn(is,js,2) * fx%US%L_T_to_m_s, cn_ref(2), thr=1e-9, rel=.true., &
                  more="mode 2 is found above the threshold")
  call test_fixture_end(fx)
end subroutine test_wave_speeds_flags

!> Check the equivalent barotropic mode of a uniformly stratified column.  Its pressure modes have a
!! no-flux condition at the surface and a condition w_6 = -w_5 at the bottom, so that the matrix has
!! eigenvalues 2 (1 - cos(theta)) / (g' h) with theta = (2 j + 1) pi / 10, and the first mode structure is
!! cos((k - 1/2) theta) normalized by its top value.
subroutine test_ebt_uniform(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: cg(:,:), ms(:,:,:), ms18(:,:,:)
  real :: gp, dz, cref, msref(5) ! Reduced gravity [m s-2], layer thickness [m], speed [m s-1], structure [nondim]
  integer :: k, is, js, ib

  call test_fixture_init(fx, "wave_ebt_uniform", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(ms(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke), ms18(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke))
  dz = 80.0
  call set_uniform_N(fx, st, dz, 1.5)
  gp = gprime_mks(fx, drho_dT * 1.5)
  cref = sqrt((gp * dz) / (2.0 * (1.0 - cos(pi / 10.0))))
  do k=1,5 ; msref(k) = cos((real(k) - 0.5) * pi / 10.0) / cos(0.5 * pi / 10.0) ; enddo

  do ib=1,3
    ! The structure of each layer is the same for either remapping, as the grid is not changed
    if (ib == 1) call wave_speed_init(CS, fx%GV, use_ebt_mode=.true., better_speed_est=.false., &
                                      remap_answers_2018=.true.)
    if (ib == 2) call wave_speed_init(CS, fx%GV, use_ebt_mode=.true., better_speed_est=.true., &
                                      remap_answers_2018=.false., om4_remap_via_sub_cells=.false.)
    if (ib == 3) call wave_speed_init(CS, fx%GV, use_ebt_mode=.true., remap_answer_date=20181231)
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, modal_structure=ms)
    call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cref, thr=1.0e-6, rel=.true., &
                    more="equivalent barotropic speed, case "//ichar_str(ib))
    call check_real_array(error, ms(is,js,:), msref, thr=1.0e-9, &
                          more="equivalent barotropic structure, case "//ichar_str(ib))
    if (ib == 1) ms18(:,:,:) = ms(:,:,:)
  enddo
  call check_real_array(error, ms(is,js,:), ms18(is,js,:), thr=1.0e-12, more="2018 and later remapping agree")

  ! The baroclinic mode in the default.  Its modal_structure is not requested, as wave_speed would then use the
  ! undefined values Igu(1) and Igl(1) in tdma6, so that the speed and structure depend on memory
  ! (#425; see also #35, wave_speed writes to an absent modal_structure in this mode).
  call wave_speed_set_param(CS, use_ebt_mode=.false.)
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
  call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, sqrt((gp * dz) / (2.0 * (1.0 - cos(pi / 5.0)))), &
                  thr=1.0e-6, rel=.true., more="baroclinic speed when the default is changed")
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, use_ebt_mode=.true., modal_structure=ms)
  call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cref, thr=1.0e-6, rel=.true., &
                  more="use_ebt_mode argument overrides the default")
  call test_fixture_end(fx)
end subroutine test_ebt_uniform

!> Check that the monotonic N2 options of the equivalent barotropic mode replace an N2 that increases
!! with depth by the smaller value above it, so that the speed is that of a column with uniform N2.
subroutine test_ebt_mono_N2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: cg(:,:), ms(:,:,:)
  real :: gp, dz, cref, c_free ! Reduced gravity [m s-2], thickness [m], speeds [m s-1]
  real :: Tk(5)
  integer :: is, js

  call test_fixture_init(fx, "wave_ebt_mono", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), ms(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke))
  dz = 200.0  ! The column fills the 1000 m depth, which sets the lower fraction of the column
  gp = gprime_mks(fx, drho_dT * 1.0)
  cref = sqrt((gp * dz) / (2.0 * (1.0 - cos(pi / 10.0))))

  ! Temperature steps of 1, 1, 3 and 3 degC give N2 that triples at the third interface
  Tk = [8., 7., 6., 3., 0.]
  call set_column(fx, st, [dz, dz, dz, dz, dz], Tk)
  call wave_speed_init(CS, fx%GV, use_ebt_mode=.true.)
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, modal_structure=ms)
  c_free = cg(is,js) * fx%US%L_T_to_m_s
  call check(error, c_free > 1.05 * cref, more="without limiting, the stronger N2 at depth speeds up the mode")

  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, mono_N2_column_fraction=0.5, &
                  modal_structure=ms)
  call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cref, thr=1.0e-6, rel=.true., &
                  more="N2 limited in the lower half of the column by an argument")
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, mono_N2_depth=0.0, &
                  modal_structure=ms)
  call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cref, thr=1.0e-6, rel=.true., &
                  more="N2 limited below a depth by an argument")
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, mono_N2_depth=4.5 * dz * fx%GV%m_to_H, &
                  modal_structure=ms)
  call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, c_free, thr=1.0e-6, rel=.true., &
                  more="N2 limiting below a depth that is deeper than the column changes nothing")
  call wave_speed_set_param(CS, mono_N2_column_fraction=0.5)
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, modal_structure=ms)
  call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cref, thr=1.0e-6, rel=.true., &
                  more="N2 limited in the lower half of the column by the control structure")
  call wave_speed_set_param(CS, mono_N2_column_fraction=0.0, mono_N2_depth=0.0)
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, modal_structure=ms)
  call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cref, thr=1.0e-6, rel=.true., &
                  more="N2 limited below a depth by the control structure")
  call test_fixture_end(fx)
end subroutine test_ebt_mono_N2

!> Check that land points have zero speed and that the halo size sets the points that are calculated
subroutine test_land_and_halo(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: cg(:,:), ms(:,:,:), mask_save(:,:)
  real :: cref ! The expected speed [m s-1]
  integer :: is, ie, js, je, i, j

  call test_fixture_init(fx, "wave_land_halo", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(ms(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke))
  allocate(mask_save, source=fx%G%mask2dT)
  call set_column(fx, st, [100., 100., 100., 100., 100.], [4., 4., 0., 0., 0.])
  cref = sqrt(c2_two_layer(gprime_mks(fx, drho_dT * 4.0), 200., 300.))
  call wave_speed_init(CS, fx%GV, use_ebt_mode=.true.)

  fx%G%mask2dT(is,js) = 0.0
  ms(:,:,:) = -1.0
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, modal_structure=ms)
  call check_real(error, cg(is,js), 0.0, thr=0.0, more="land point has zero speed")
  call check_real_array(error, ms(is,js,:), [0., 0., 0., 0., 0.], thr=0.0, more="land point has zero structure")
  call check(error, cg(is+1,js) > 0.0, more="neighboring ocean point has a speed")
  fx%G%mask2dT(:,:) = mask_save(:,:)

  ! Treat the halo points next to the domain as ocean
  fx%G%mask2dT(is-1,:) = 1.0 ; fx%G%mask2dT(ie+1,:) = 1.0 ; fx%G%mask2dT(:,js-1) = 1.0 ; fx%G%mask2dT(:,je+1) = 1.0
  cg(:,:) = -1.0
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, halo_size=1, use_ebt_mode=.false.)
  do j=js-1,je+1 ; do i=is-1,ie+1
    call check_real(error, cg(i,j) * fx%US%L_T_to_m_s, cref, thr=1e-9, rel=.true., &
                    more="halo of 1 includes point "//ichar_str(i)//","//ichar_str(j))
  enddo ; enddo
  call check_real(error, cg(is-2,js), -1.0, thr=0.0, more="point outside the halo is not set")
  call check_real(error, cg(is,js-2), -1.0, thr=0.0, more="point beyond the halo in j is not set")
  fx%G%mask2dT(:,:) = mask_save(:,:)
  call test_fixture_end(fx)
end subroutine test_land_and_halo

!> Check the wave speed of a column that is described by its layer target densities instead of an
!! equation of state
subroutine test_layer_density(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: cg(:,:), ms(:,:,:)
  real, allocatable :: Rlay_save(:)  ! The layer target densities of the fixture [R ~> kg m-3]
  real :: gp, cref ! Reduced gravity [m s-2] and the expected speed [m s-1]
  integer :: is, js, ib

  call test_fixture_init(fx, "wave_layer_density")
  call init_state(fx, st, .false.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), ms(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke))
  allocate(Rlay_save, source=fx%GV%Rlay)
  call set_column(fx, st, [100., 100., 100., 100., 100.], [0., 0., 0., 0., 0.])
  fx%GV%Rlay(:) = [1026., 1026., 1027.5, 1027.5, 1027.5] * fx%US%kg_m3_to_R
  gp = gprime_mks(fx, 1.5)
  cref = sqrt(c2_two_layer(gp, 200., 300.))
  do ib=1,2
    call wave_speed_init(CS, fx%GV, better_speed_est=(ib==2))
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
    call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cref, thr=1e-9, rel=.true., &
                    more="speed from layer densities, case "//ichar_str(ib))
  enddo

  ! Uniformly stratified layer densities, with the equivalent barotropic mode
  fx%GV%Rlay(:) = [1026., 1027., 1028., 1029., 1030.] * fx%US%kg_m3_to_R
  gp = gprime_mks(fx, 1.0)
  do ib=1,2
    call wave_speed_init(CS, fx%GV, use_ebt_mode=.true., better_speed_est=(ib==2))
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, modal_structure=ms)
    call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, sqrt((gp * 100.) / (2.0 * (1.0 - cos(pi / 10.0)))), &
                    thr=1.0e-6, rel=.true., more="equivalent barotropic speed from layer densities, case "// &
                    ichar_str(ib))
  enddo
  ! A column of layers with a uniform target density is neutral
  fx%GV%Rlay(:) = 1026.0 * fx%US%kg_m3_to_R
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, modal_structure=ms)
  call check_real(error, cg(is,js), 0.0, thr=0.0, more="uniform layer densities give zero speed")
  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)
end subroutine test_layer_density

!> Check that columns with convective instabilities, massless layers or layers of the same water give the same
!! speeds as the columns after the merging of these layers
subroutine test_merging(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: cg(:,:)
  real :: c_clean, c_unstable, c_massless ! Speeds of the columns [m s-1]
  integer :: is, js, ib

  call test_fixture_init(fx, "wave_merging", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  do ib=1,2
    call wave_speed_init(CS, fx%GV, better_speed_est=(ib==2))
    ! The clean column has layers of 11, 11, 10, 5 and 5 degC
    call set_column(fx, st, [100., 100., 100., 100., 100.], [11., 11., 10., 5., 5.])
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
    c_clean = cg(is,js) * fx%US%L_T_to_m_s
    call check(error, c_clean > 0.0, more="clean column has a speed")

    ! The upper two layers of 10 and 12 degC are unstable and are merged into a layer of 11 degC
    call set_column(fx, st, [100., 100., 100., 100., 100.], [10., 12., 10., 5., 5.])
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
    c_unstable = cg(is,js) * fx%US%L_T_to_m_s
    call check_real(error, c_unstable, c_clean, thr=1e-9, rel=.true., &
                    more="unstable layers are merged, case "//ichar_str(ib))

    ! Massless layers are merged into their neighbors without changing the solution
    call set_column(fx, st, [200., 0., 100., 0., 200.], [11., 3., 10., 5., 5.])
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
    c_massless = cg(is,js) * fx%US%L_T_to_m_s
    call check_real(error, c_massless, c_clean, thr=1e-9, rel=.true., &
                    more="massless layers are merged, case "//ichar_str(ib))
  enddo
  call test_fixture_end(fx)
end subroutine test_merging

!> Check that wave_speed and wave_speeds agree on a column with varying thicknesses, temperatures and
!! salinities, and that the speeds are independent of the order of arithmetic in the solver
subroutine test_general_column(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: w(:,:,:,:), u(:,:,:,:), cn(:,:,:), umax(:,:,:), ubot(:,:,:), Nb(:,:)
  real, allocatable :: iw2(:,:,:), iU2(:,:,:), iN2w2(:,:,:), cg(:,:)
  real :: cprev ! The speed of the previous mode [m s-1]
  integer :: is, js, ib, n

  call test_fixture_init(fx, "wave_general", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  call alloc_outputs(fx, 4, w, u, cn, umax, ubot, Nb, iw2, iU2, iN2w2)
  call set_column(fx, st, [30., 70., 150., 250., 500.], [18., 16., 12., 8., 4.], [35., 35.2, 35.0, 34.9, 34.8])
  do ib=1,2
    call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=(ib==2))
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
    call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 4, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
    call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cn(is,js,1) * fx%US%L_T_to_m_s, thr=1.0e-6, rel=.true., &
                    more="wave_speed and wave_speeds mode 1, case "//ichar_str(ib))
    cprev = cn(is,js,1) * fx%US%L_T_to_m_s
    call check(error, cprev > 0.5 .and. cprev < 5.0, more="mode 1 speed is oceanic")
    do n=2,4
      call check(error, cn(is,js,n) * fx%US%L_T_to_m_s < cprev, more="mode "//ichar_str(n)//" is slower")
      call check(error, cn(is,js,n) > 0.0, more="mode "//ichar_str(n)//" is found")
      cprev = cn(is,js,n) * fx%US%L_T_to_m_s
    enddo
    call check_real(error, iw2(is,js,1) * fx%GV%H_to_m, 0.5 * 1000.0, thr=1e-9, rel=.true., &
                    more="w^2 is normalized to half the depth")
  enddo
  call test_fixture_end(fx)
end subroutine test_general_column

!> Check that a layer that is merged with the one above it in turn is merged into the layer above that
!! one when the merged layer has the same density, for columns in which three upper layers have a mean
!! density that is uniform and in which the speeds are those of two water masses
subroutine test_backtrack_merging(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: w(:,:,:,:), u(:,:,:,:), cn(:,:,:), umax(:,:,:), ubot(:,:,:), Nb(:,:)
  real, allocatable :: iw2(:,:,:), iU2(:,:,:), iN2w2(:,:,:), cg(:,:), Rlay_save(:)
  real :: gp, cref  ! The reduced gravity [m s-2] and the speed of the two water masses [m s-1]
  integer :: is, js, ib, ie

  call test_fixture_init(fx, "wave_backtrack", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(Rlay_save, source=fx%GV%Rlay)
  call alloc_outputs(fx, 2, w, u, cn, umax, ubot, Nb, iw2, iU2, iN2w2)
  gp = gprime_mks(fx, drho_dT * 10.0)
  cref = sqrt(c2_two_layer(gp, 300., 200.))
  do ie=1,2
    do ib=1,2
      call wave_speed_init(CS, fx%GV, better_speed_est=(ib==2), c1_thresh=0.0)
      if (ie == 1) then
        ! Layers 2 and 3 have a mean temperature of 10 degC, as does layer 1, so that all three are merged
        call set_column(fx, st, [100., 100., 100., 100., 100.], [10., 9., 11., 0., 0.])
        st%tv%eqn_of_state => st%EOS
        st%tv%T => st%T ; st%tv%S => st%S
      else
        call set_column(fx, st, [100., 100., 100., 100., 100.], [0., 0., 0., 0., 0.])
        fx%GV%Rlay(:) = [1026., 1027., 1025., 1030., 1030.] * fx%US%kg_m3_to_R
        nullify(st%tv%eqn_of_state) ; nullify(st%tv%T) ; nullify(st%tv%S)
        gp = gprime_mks(fx, 4.0)
        cref = sqrt(c2_two_layer(gp, 300., 200.))
      endif
      call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
      call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cref, thr=1e-9, rel=.true., &
                      more="wave_speed with backtracking, EOS="//merge("T", "F", ie==1)//", case "//ichar_str(ib))
      call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 2, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
      call check_real(error, cn(is,js,1) * fx%US%L_T_to_m_s, cref, thr=1e-9, rel=.true., &
                      more="wave_speeds with backtracking, EOS="//merge("T", "F", ie==1)//", case "//ichar_str(ib))
    enddo
  enddo
  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)
end subroutine test_backtrack_merging

!> Check the mode speeds and structures of wave_speeds for columns described by layer densities, and the
!! calculation of speeds in a halo
subroutine test_wave_speeds_density(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: w(:,:,:,:), u(:,:,:,:), cn(:,:,:), umax(:,:,:), ubot(:,:,:), Nb(:,:)
  real, allocatable :: iw2(:,:,:), iU2(:,:,:), iN2w2(:,:,:), Rlay_save(:), mask_save(:,:)
  real :: gp, dz, cref ! The reduced gravity [m s-2], layer thickness [m] and expected speed [m s-1]
  integer :: is, ie, js, je, i, j, n, ib

  call test_fixture_init(fx, "wave_speeds_density")
  call init_state(fx, st, .false.)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  allocate(Rlay_save, source=fx%GV%Rlay)
  allocate(mask_save, source=fx%G%mask2dT)
  call alloc_outputs(fx, 4, w, u, cn, umax, ubot, Nb, iw2, iU2, iN2w2)
  dz = 80.0
  call set_column(fx, st, [dz, dz, dz, dz, dz], [0., 0., 0., 0., 0.])
  fx%GV%Rlay(:) = [1026.0, 1027.5, 1029.0, 1030.5, 1032.0] * fx%US%kg_m3_to_R
  gp = gprime_mks(fx, 1.5)
  do ib=1,2
    call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=(ib==2))
    call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 4, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
    do n=1,4
      cref = sqrt((gp * dz) / (2.0 * (1.0 - cos(real(n) * pi / 5.0))))
      call check_real(error, cn(is,js,n) * fx%US%L_T_to_m_s, cref, thr=1.0e-6, rel=.true., &
                      more="mode "//ichar_str(n)//" speed from layer densities, case "//ichar_str(ib))
    enddo
    call check_real(error, Nb(is,js) * fx%US%s_to_T, sqrt(gp / dz), thr=1e-9, rel=.true., &
                    more="bottom N from layer densities")
    call check_real(error, w(is,js,2,1), sin(pi / 5.0), thr=1.0e-9, more="mode 1 structure from layer densities")
  enddo

  ! Calculate the speeds in a halo of one point that is treated as ocean
  fx%G%mask2dT(is-1,:) = 1.0 ; fx%G%mask2dT(ie+1,:) = 1.0 ; fx%G%mask2dT(:,js-1) = 1.0 ; fx%G%mask2dT(:,je+1) = 1.0
  cn(:,:,:) = -1.0
  call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 4, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2, halo_size=1)
  ! The heights of the layers in the halo, which set Nb and u, are only calculated with the halo size.
  do j=js-1,je+1 ; do i=is-1,ie+1
    call check_real(error, cn(i,j,1), cn(is,js,1), thr=1e-9, rel=.true., &
                    more="halo point "//ichar_str(i)//","//ichar_str(j)//" has the speed of the interior")
    call check_real(error, Nb(i,j), Nb(is,js), thr=1e-12, rel=.true., &
                    more="halo point "//ichar_str(i)//","//ichar_str(j)//" has the Nb of the interior")
    call check_real_array(error, u(i,j,:,1) * fx%US%m_to_Z, u(is,js,:,1) * fx%US%m_to_Z, &
                          thr=1e-12 * maxval(abs(u(is,js,:,1) * fx%US%m_to_Z)), &
                          more="halo point "//ichar_str(i)//","//ichar_str(j)//" has the u of the interior")
  enddo ; enddo
  fx%G%mask2dT(:,:) = mask_save(:,:)

  ! A land point has zero outputs, while its neighbors are calculated
  fx%G%mask2dT(is,js) = 0.0
  call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 4, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
  call check_real(error, maxval(abs(cn(is,js,:))) + maxval(abs(w(is,js,:,:))) + maxval(abs(u(is,js,:,:))) + &
                  maxval(abs(umax(is,js,:))) + maxval(abs(ubot(is,js,:))) + abs(Nb(is,js)) + &
                  maxval(abs(iw2(is,js,:))) + maxval(abs(iU2(is,js,:))) + maxval(abs(iN2w2(is,js,:))), &
                  0.0, thr=0.0, more="wave_speeds outputs are zero at a land point")
  call check_real(error, cn(is+1,js,1), cn(is,js+1,1), thr=1e-12, rel=.true., &
                  more="ocean points next to the land point are calculated")
  call check(error, cn(is+1,js,4) > 0.0, more="mode 4 is found next to the land point")
  fx%G%mask2dT(:,:) = mask_save(:,:)
  fx%GV%Rlay(:) = Rlay_save(:)
  call test_fixture_end(fx)
end subroutine test_wave_speeds_density

!> Check the mode speeds and structures of wave_speeds for a column in which the two upper layers are merged,
!! so that there are 4 layers of 100 m with a uniform stratification below the merged layer.  The structures
!! are interpolated back to the layers of the model.
subroutine test_merged_modes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: w(:,:,:,:), u(:,:,:,:), cn(:,:,:), umax(:,:,:), ubot(:,:,:), Nb(:,:)
  real, allocatable :: iw2(:,:,:), iU2(:,:,:), iN2w2(:,:,:)
  real :: gp, dz, cref, wref(6), zint(6) ! The reduced gravity [m s-2], layer thickness [m], expected speed
                                          ! [m s-1], expected structure [nondim] and interface depths [m]
  integer :: is, js, n, k

  call test_fixture_init(fx, "wave_merged_modes", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  call alloc_outputs(fx, 3, w, u, cn, umax, ubot, Nb, iw2, iU2, iN2w2)
  dz = 100.0
  call set_column(fx, st, [50., 50., 100., 100., 100.], [6., 6., 4.5, 3., 1.5])
  gp = gprime_mks(fx, drho_dT * 1.5)
  zint(:) = [0., 50., 100., 200., 300., 400.]
  call wave_speed_init(CS, fx%GV, c1_thresh=0.0)
  call wave_speeds(st%h, st%tv, fx%G, fx%GV, fx%US, 3, cn, CS, w, u, umax, ubot, Nb, iw2, iU2, iN2w2)
  do n=1,3
    cref = sqrt((gp * dz) / (2.0 * (1.0 - cos(real(n) * pi / 4.0))))
    call check_real(error, cn(is,js,n) * fx%US%L_T_to_m_s, cref, thr=1.0e-6, rel=.true., &
                    more="mode "//ichar_str(n)//" speed with 4 merged layers")
  enddo
  do n=1,3,2
    ! Linear interpolation between the nodes sin(n pi j / 4) at 100 m spacing, with 100 m in the merged layer
    do k=1,6 ; wref(k) = sin((real(n) * pi * zint(k)) / 400.0) ; enddo
    wref(2) = 0.5 * sin(real(n) * pi / 4.0)
    call check_real_array(error, w(is,js,:,n), wref, thr=1.0e-9, more="mode "//ichar_str(n)//" structure")
  enddo
  ! The velocity structure below the merged layers is that of the bottom layer all the way down
  call check_real(error, u(is,js,5,2), ubot(is,js,2), thr=1e-9, rel=.true., more="mode 2 bottom u")
  call test_fixture_end(fx)
end subroutine test_merged_modes

!> Compare wave_speeds and wave_speed with an independent eigenvalue solver in columns of uneven layers, for all
!! of the outputs of all modes
subroutine test_reference_columns(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  type(ws_out) :: o
  type(ref_modes) :: r
  real, allocatable :: cg(:,:) ! The first mode speeds from wave_speed [L T-1 ~> m s-1]
  real :: dz(5,2), Tk(5,2), Sk(5,2) ! The layer thicknesses [m], temperatures [degC] and salinities [ppt]
  integer :: ic, ib, is, js
  logical :: better

  call test_fixture_init(fx, "wave_reference", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  dz(:,1) = [30., 70., 150., 250., 500.] ; Tk(:,1) = [18., 16., 12., 8., 4.] ; Sk(:,1) = [35., 35.2, 35.0, 34.9, 34.8]
  dz(:,2) = [120., 40., 300., 90., 450.] ; Tk(:,2) = [20., 15., 11., 9., 5.] ; Sk(:,2) = 35.0
  do ic=1,2
    call set_column(fx, st, dz(:,ic), Tk(:,ic), Sk(:,ic))
    call ref_wave_modes(dz(:,ic), gp_linear(fx, Tk(:,ic), Sk(:,ic)), 4, r)
    do ib=1,2
      better = (ib == 2)
      call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=better)
      call run_ws(fx, st, CS, 4, o)
      ! The speeds are found by Newton iterations that stop when the last step is below 1e-3 of the eigenvalue.
      ! They converge quadratically, so that the error after that step is of order 1e-6 of the eigenvalue, and
      ! it is below 3e-7 of the speed in the columns of this suite.  The structures are found by inverse
      ! iteration, which converges much faster than the eigenvalues, to errors below 1e-10.
      call check_ref(error, fx, o, is, js, dz(:,ic), [1, 2, 3, 4, 5], r, tol_c=1.0e-6, tol_s=1.0e-9, &
                     more="column "//ichar_str(ic)//" better_est="//merge("T", "F", better))
      call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
      call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, r%c(1), thr=1.0e-6, rel=.true., &
                      more="wave_speed in column "//ichar_str(ic)//" better_est="//merge("T", "F", better))
    enddo
  enddo
  call test_fixture_end(fx)
end subroutine test_reference_columns

!> Check that wave_speed_tol sets the accuracy of the speeds with the better speed estimate, and that min_speed
!! sets a floor on the estimate of the first mode speed in wave_speeds and with the better estimate
subroutine test_tolerance_and_floor(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  type(ws_out) :: o
  type(ref_modes) :: r
  real, allocatable :: cg(:,:) ! The first mode speeds from wave_speed [L T-1 ~> m s-1]
  real :: est(2) ! The estimates of the squared first mode speed of the two-layer column [m2 s-2]
  real :: c1     ! The first mode speed of the two-layer column [m s-1]
  real :: gp     ! The reduced gravity of the two-layer column [m s-2]
  real :: fac    ! A factor of the floor relative to the estimate [nondim]
  integer :: is, js, ib, ia, n
  logical :: better, above

  call test_fixture_init(fx, "wave_tolerance", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  ! The column of the first case of test_merged_salinity, in which the error of the first mode speed with the
  ! better estimate and the default tolerance of 1e-3 is 2e-7.
  call set_column(fx, st, [150., 50., 200., 300., 300.], [10., 12., 8., 4., 0.], [35., 35.2, 35., 35., 35.])
  call ref_wave_modes([200., 200., 300., 300.], gp_linear(fx, [10.5, 8., 4., 0.], [35.05, 35., 35., 35.]), 3, r)
  ! wave_speed_tol is only used with the better estimate.  The Newton iterations stop when the step is below
  ! wave_speed_tol times the eigenvalue, and the error after the last step is much smaller than that.
  call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=.true., wave_speed_tol=1.0e-9)
  call run_ws(fx, st, CS, 3, o)
  do n=1,3
    call check_real(error, o%cn(is,js,n) * fx%US%L_T_to_m_s, r%c(n), thr=1.0e-9, rel=.true., &
                    more="mode "//ichar_str(n)//" speed with wave_speed_tol = 1e-9")
  enddo
  call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
  call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, r%c(1), thr=1.0e-9, rel=.true., &
                  more="wave_speed with wave_speed_tol = 1e-9")

  ! For two water masses of 200 and 300 m, the estimate of c^2 is g' times the mean of the thicknesses on either
  ! side of the interface (100 m) without the better estimate, or exactly c^2 = g' h1 h2 / H with it.
  call set_column(fx, st, [100., 100., 100., 100., 100.], [4., 4., 0., 0., 0.])
  gp = gprime_mks(fx, drho_dT * 4.0)
  c1 = sqrt(c2_two_layer(gp, 200., 300.))
  est(1) = 100.0 * gp ; est(2) = c1**2
  do ib=1,2
    better = (ib == 2)
    do ia=1,2
      above = (ia == 1)
      fac = merge(0.99, 1.01, above)
      call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=better, &
                           min_speed=fac * sqrt(est(ib)) * fx%US%m_s_to_L_T)
      call run_ws(fx, st, CS, 2, o)
      call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
      if (above) then
        call check_real(error, o%cn(is,js,1) * fx%US%L_T_to_m_s, c1, thr=1.0e-9, rel=.true., &
                        more="wave_speeds above the floor, better_est="//merge("T", "F", better))
        call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, c1, thr=1.0e-9, rel=.true., &
                        more="wave_speed above the floor, better_est="//merge("T", "F", better))
      else
        call check_real(error, maxval(abs(o%cn(is,js,:))) + abs(o%Nb(is,js)) + maxval(abs(o%w(is,js,:,:))) + &
                        maxval(abs(o%iw2(is,js,:))), 0.0, thr=0.0, &
                        more="wave_speeds below the floor gives zeros, better_est="//merge("T", "F", better))
        call check_real(error, cg(is,js), 0.0, thr=0.0, &
                        more="wave_speed below the floor gives zero, better_est="//merge("T", "F", better))
      endif
    enddo
  enddo
  call test_fixture_end(fx)
end subroutine test_tolerance_and_floor

!> Check the equivalent barotropic mode of wave_speed against a reference solver in a column of uneven layers,
!! and the limits of N2 inside the column and in a column that is shallower than the bathymetry
subroutine test_ebt_reference(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  real, allocatable :: cg(:,:), ms(:,:,:) ! Speeds [L T-1 ~> m s-1] and mode structures [nondim]
  real :: dz(5), Tk(5)  ! Layer thicknesses [m] and temperatures [degC]
  real :: steps(4)      ! The temperature steps across the interfaces after limiting [degC]
  real :: gp(5)         ! Reduced gravities [m s-2]
  real :: cref, msref(5) ! The reference speed [m s-1] and structure [nondim]
  real :: D             ! The depth of the bathymetry [m]
  integer :: is, js, ib, ic, K
  logical :: better

  call test_fixture_init(fx, "wave_ebt_reference", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), ms(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed, fx%GV%ke))
  D = (fx%G%bathyT(is,js) + fx%G%meanSL(is,js)) * fx%US%Z_to_m

  ! Uneven layers, without limits on N2
  dz = [50., 150., 300., 200., 300.] ; Tk = [15., 12., 10., 7., 4.]
  call set_column(fx, st, dz, Tk)
  gp = gp_linear(fx, Tk, [(0.0, K=1,5)])
  call ref_ebt_mode(dz, gp, cref, msref)
  do ib=1,2
    better = (ib == 2)
    call wave_speed_init(CS, fx%GV, use_ebt_mode=.true., better_speed_est=better)
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, modal_structure=ms)
    call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cref, thr=1.0e-6, rel=.true., &
                    more="equivalent barotropic speed with uneven layers, better_est="//merge("T", "F", better))
    call check_real_array(error, ms(is,js,:), msref, thr=1.0e-9, &
                          more="equivalent barotropic structure, better_est="//merge("T", "F", better))
  enddo

  ! N2 = g' / hw, with hw the mean thickness of the layers on either side of an interface, is limited so
  ! that it does not increase with depth below a depth or in a lower fraction of the water column.
  call wave_speed_init(CS, fx%GV, use_ebt_mode=.true.)
  do ic=1,4
    select case (ic)
    case (1)
      ! A column of 600 m that is shallower than the 1000 m bathymetry, with interfaces at 100, 250, 400 and
      ! 500 m.  The fraction is of the depth of the bathymetry, so that only the interface at 500 m, below
      ! 1000 m - 0.55 * 1000 m, is limited, and not the one at 400 m, as it would be with a fraction of the
      ! column.  N2 is 0.01, 0.008, 0.012 and 0.016 times g' per degC: steps of 1.25, 1.2, 1.5 and 1.6 degC
      ! with hw = 125, 150, 125 and 100 m.  The last step is limited to N2 = 0.012 degC m-1, or 1.2 degC.
      dz = [100., 150., 150., 100., 100.] ; steps = [1.25, 1.2, 1.5, 1.6]
      call set_steps()
      call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, mono_N2_column_fraction=0.55, modal_structure=ms)
      steps(4) = 1.2
    case (2)
      ! A column of 1000 m with interfaces at 200, 400, 600 and 800 m and N2 limited below 500 m.
      dz = [200., 200., 200., 200., 200.] ; steps = [1., 3., 2., 3.]
      call set_steps()
      call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, mono_N2_depth=500.0 * fx%GV%m_to_H, &
                      modal_structure=ms)
      steps(4) = 2.0
    case (3)
      ! The same column with N2 limited below 300 m, so that it is limited to its value at 200 m.
      steps = [1., 3., 2., 3.]
      call set_steps()
      call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, mono_N2_depth=300.0 * fx%GV%m_to_H, &
                      modal_structure=ms)
      steps(2:4) = 1.0
    case (4)
      ! The same column with N2 limited in the lower half of the column, below 500 m.
      steps = [1., 3., 2., 3.]
      call set_steps()
      call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS, mono_N2_column_fraction=0.5, modal_structure=ms)
      steps(4) = 2.0
    end select
    gp(1) = 0.0
    do K=2,5 ; gp(K) = gprime_mks(fx, drho_dT * steps(K-1)) ; enddo
    call ref_ebt_mode(dz, gp, cref, msref)
    call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, cref, thr=1.0e-6, rel=.true., &
                    more="speed with limited N2, case "//ichar_str(ic))
    call check_real_array(error, ms(is,js,:), msref, thr=1.0e-9, more="structure with limited N2, case "//ichar_str(ic))
  enddo
  ! When the first interface is below the limit, its N2 is compared with g' / hc(1) instead of g' / hw (a
  ! question in #429), so the columns above have that interface above the limit or equal layers.
  call check_real(error, D, 1000.0, thr=1.0e-12, rel=.true., more="the bathymetry of case 1 is 1000 m deep")
  call test_fixture_end(fx)
contains
  !> Set the column temperatures from the temperature steps
  subroutine set_steps()
    integer :: k2
    Tk(5) = 0.0
    do k2=4,1,-1 ; Tk(k2) = Tk(k2+1) + steps(k2) ; enddo
    call set_column(fx, st, dz, Tk)
  end subroutine set_steps
end subroutine test_ebt_reference

!> Check the limits below which thin layers and small density differences are merged, with columns 10% below
!! and above each limit, and that a thin layer in the interior of the column is merged into the layer above it
subroutine test_merge_limits(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  type(ws_out) :: o
  type(ref_modes) :: r
  real, allocatable :: cg(:,:) ! The first mode speeds from wave_speed [L T-1 ~> m s-1]
  real :: th         ! The thickness of the thin layer [m]
  real :: hmin       ! The thickness below which a layer is merged with the one above [m]
  real :: dTs        ! A small temperature step [degC]
  real :: dTs_lim    ! The temperature step below which two layers are merged [degC]
  real :: tol        ! The wave_speed_tol of the case [nondim]
  real :: T1         ! The temperature of the top layer after merging [degC]
  real :: Tm         ! The temperature of a merged layer [degC]
  real :: Tthin      ! The temperature of the thin layer [degC]
  real :: c2_floor   ! The floor of the squared first mode speed [m2 s-2]
  real :: h(5)       ! Model layer thicknesses [m]
  real, allocatable :: hc(:), Tc(:) ! The thicknesses [m] and temperatures [degC] of the merged layers
  integer, allocatable :: grp(:) ! The merged layer of each model layer
  integer :: is, js, ib, ia, n
  logical :: better, below
  character(len=:), allocatable :: desc

  call test_fixture_init(fx, "wave_merge_limits", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  ! A layer is merged with the one above it if it is not thicker than the total thickness times tol_Hfrac / nz,
  ! with tol_Hfrac = 1e-4 or 0.1 wave_speed_tol with the better estimate.  The thin layer of the column of
  ! 1000 m has a large temperature anomaly so that the layer it joins makes a difference.  Without the better
  ! estimate, if it is kept, it is statically unstable with the layer below it, so these two are merged.  With
  ! the better estimate, a kept thin layer is merged with the layer above by tol_merge in any case, as the
  ! density difference is multiplied by the product of the thicknesses, but the estimate of the first mode speed
  ! uses the layers before this merge, and it includes the large density step above a kept thin layer.  A
  ! floor between the two estimates then gives zero speeds if the thin layer was merged first.
  Tthin = -100.0
  do ib=1,2
    better = (ib == 2)
    tol = merge(1.0e-4, 1.0e-3, better)
    hmin = 1000.0 * merge(0.1*tol, 1.0e-4, better) / 5.0
    do ia=1,2
      below = (ia == 1)
      th = merge(0.9, 1.1, below) * hmin
      h = [200., th, 400. - th, 200., 200.]
      call set_column(fx, st, h, [12., Tthin, 8., 4., 0.])
      T1 = (200.0 * 12.0 + th * Tthin) / (200.0 + th)
      if (better) then
        c2_floor = sqrt(c2_better_est(fx, [200. + th, 400. - th, 200., 200.], [T1, 8., 4., 0.]) * &
                        c2_better_est(fx, h, [12., Tthin, 8., 4., 0.]))
        call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=better, wave_speed_tol=tol, &
                             min_speed=sqrt(c2_floor) * fx%US%m_s_to_L_T)
      else
        call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=better, wave_speed_tol=tol)
      endif
      if (below .or. better) then
        hc = [200. + th, 400. - th, 200., 200.] ; Tc = [T1, 8., 4., 0.] ; grp = [1, 1, 2, 3, 4]
      else
        Tm = (th * Tthin + (400.0 - th) * 8.0) / 400.0
        hc = [200., 400., 200., 200.] ; Tc = [12., Tm, 4., 0.] ; grp = [1, 2, 2, 3, 4]
      endif
      call ref_wave_modes(hc, gp_linear(fx, Tc, [(0.0, n=1,4)]), 3, r)
      call run_ws(fx, st, CS, 3, o)
      call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
      desc = "thin layer "//merge("below", "above", below)//" the limit, better_est="//merge("T", "F", better)
      if (below .and. better) then
        call check_real(error, maxval(abs(o%cn(is,js,:))) + abs(cg(is,js)), 0.0, thr=0.0, &
                        more="the estimate is below the floor with a "//desc)
      else
        call check_ref(error, fx, o, is, js, h, grp, r, tol_c=1.0e-6, tol_s=1.0e-9, more=desc)
        call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, r%c(1), thr=1.0e-6, rel=.true., &
                        more="wave_speed, "//desc)
      endif
    enddo
  enddo

  ! Two layers are merged if the density difference between them times a thickness is less than twice tol_merge
  ! times the sum used in the estimate of the first mode speed.  In a column of five layers of 200 m with
  ! temperature steps of 4, dTs, 4 - dTs and 4 degC, this sum is 200 m times 0.2 kg m-3 degC-1 times 12 degC
  ! with tol_merge = 1e-3, and the thickness is the sum of the two layers, 400 m.  With the better estimate,
  ! the sum is 0.2 kg m-3 degC-1 times (160 * 4 + 240 * 4 + 160 * 4) degC m, tol_merge is wave_speed_tol / nz,
  ! and the thickness is the product of the two layers over the total, 40 m.
  do ib=1,2
    better = (ib == 2)
    if (better) then
      dTs_lim = (2.0 * (1.0e-3 / 5.0) * (drho_dT * 2240.0)) / (drho_dT * 40.0)
    else
      dTs_lim = (2.0 * 1.0e-3 * (200.0 * drho_dT * 12.0)) / (drho_dT * 400.0)
    endif
    ! wave_speed_init only changes the parameters that are given, so those of the cases above are reset.
    call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=better, wave_speed_tol=1.0e-3, min_speed=0.0)
    do ia=1,2
      below = (ia == 1)
      dTs = merge(0.9, 1.1, below) * dTs_lim
      h = [200., 200., 200., 200., 200.]
      call set_column(fx, st, h, [12., 8., 8. - dTs, 4., 0.])
      if (below) then
        hc = [200., 400., 200., 200.] ; Tc = [12., 8. - 0.5*dTs, 4., 0.] ; grp = [1, 2, 2, 3, 4]
      else
        hc = h ; Tc = [12., 8., 8. - dTs, 4., 0.] ; grp = [1, 2, 3, 4, 5]
      endif
      call ref_wave_modes(hc, gp_linear(fx, Tc, [(0.0, n=1,size(Tc))]), 3, r)
      call run_ws(fx, st, CS, 3, o)
      desc = "small step "//merge("below", "above", below)//" the limit, better_est="//merge("T", "F", better)
      call check_ref(error, fx, o, is, js, h, grp, r, tol_c=1.0e-6, tol_s=1.0e-9, more=desc)
    enddo
  enddo
  call test_fixture_end(fx)
end subroutine test_merge_limits

!> Check columns in which layers with different salinities are merged, after a convective instability and
!! with backtracking, and the structures of the higher modes in the model layers of a merged layer
subroutine test_merged_salinity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  type(ws_out) :: o
  type(ref_modes) :: r
  real, allocatable :: cg(:,:) ! The first mode speeds from wave_speed [L T-1 ~> m s-1]
  real :: h(5), Tk(5), Sk(5) ! Model layer thicknesses [m], temperatures [degC] and salinities [ppt]
  real, allocatable :: hc(:), Tc(:), Sc(:) ! The merged layer thicknesses [m], temperatures [degC] and
                                           ! salinities [ppt]
  integer, allocatable :: grp(:) ! The merged layer of each model layer
  integer :: is, js, ib, ic, nm
  logical :: better
  character(len=:), allocatable :: desc

  call test_fixture_init(fx, "wave_merged_salinity", eos_lines)
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  do ic=1,3
    select case (ic)
    case (1)
      ! The second layer is lighter than the first (density anomalies of 26 and 25.76 kg m-3) and they are
      ! merged into a layer of 200 m at 10.5 degC and 35.05 ppt.
      h = [150., 50., 200., 300., 300.] ; Tk = [10., 12., 8., 4., 0.] ; Sk = [35., 35.2, 35., 35., 35.]
      hc = [200., 200., 300., 300.] ; Tc = [10.5, 8., 4., 0.] ; Sc = [35.05, 35., 35., 35.]
      grp = [1, 1, 2, 3, 4] ; nm = 3
    case (2)
      ! The third layer is lighter than the second, and the merged layer (12 degC, 35.5 ppt) has the density of
      ! the first one (26 kg m-3), so that it is merged with it in turn.  The two lower layers are the same
      ! water, so that there are two layers of 300 and 200 m.
      h = [100., 100., 100., 100., 100.] ; Tk = [10., 11., 13., 0., 0.] ; Sk = [35., 35.6, 35.4, 35., 35.]
      hc = [300., 200.] ; Tc = [34.0/3.0, 0.] ; Sc = [106.0/3.0, 35.] ; grp = [1, 1, 1, 2, 2] ; nm = 1
    case (3)
      ! The third and fourth layers are the same water, and are merged into a layer of 200 m in the interior.
      h = [100., 150., 120., 80., 250.] ; Tk = [14., 10., 7., 7., 3.] ; Sk = [35.1, 35., 34.9, 34.9, 34.8]
      hc = [100., 150., 200., 250.] ; Tc = [14., 10., 7., 3.] ; Sc = [35.1, 35., 34.9, 34.8]
      grp = [1, 2, 3, 3, 4] ; nm = 3
    end select
    call set_column(fx, st, h, Tk, Sk)
    call ref_wave_modes(hc, gp_linear(fx, Tc, Sc), nm, r)
    do ib=1,2
      better = (ib == 2)
      call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=better)
      call run_ws(fx, st, CS, nm, o)
      desc = "merged column "//ichar_str(ic)//", better_est="//merge("T", "F", better)
      call check_ref(error, fx, o, is, js, h, grp, r, tol_c=1.0e-6, tol_s=1.0e-9, more=desc)
      call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
      call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, r%c(1), thr=1.0e-6, rel=.true., more="wave_speed, "//desc)
    enddo
  enddo
  call test_fixture_end(fx)
end subroutine test_merged_salinity

!> Check a column with the full Wright equation of state and a convective merge of the upper two layers.  The
!! reduced gravities use the derivatives of density at the pressure, temperature and salinity of the interfaces
!! of the layers before the merge, with the derivatives of each interface staying with it when layers above it
!! are merged.
subroutine test_wright_eos(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  type(ws_out) :: o
  type(ref_modes) :: r
  real, allocatable :: cg(:,:) ! The first mode speeds from wave_speed [L T-1 ~> m s-1]
  real, parameter :: h(5) = [100., 100., 400., 600., 800.] ! Model layer thicknesses [m]
  real, parameter :: Tk(5) = [10., 14., 8., 4., 2.]         ! Layer temperatures [degC]
  real, parameter :: Sk(5) = [35., 35., 35.2, 34.9, 34.8]   ! Layer salinities [ppt]
  real :: hc(4), Tc(4), Sc(4) ! The merged layer thicknesses [m], temperatures [degC] and salinities [ppt]
  real :: gp(4)       ! The reduced gravities across the interfaces of the merged layers [m s-2]
  real :: z           ! The depth of an interface [m]
  real :: p           ! The pressure at an interface [R L2 T-2 ~> Pa]
  real :: dRdT, dRdS  ! The derivatives of density [R C-1 ~> kg m-3 degC-1] and [R S-1 ~> kg m-3 ppt-1]
  real :: rho0, g     ! The Boussinesq density [kg m-3] and the gravitational acceleration [m s-2]
  integer :: is, js, ib, K
  logical :: better

  call test_fixture_init(fx, "wave_wright", [character(len=40) :: 'EQN_OF_STATE = "WRIGHT_FULL"'])
  call init_state(fx, st, .true.)
  is = fx%G%isc ; js = fx%G%jsc
  allocate(cg(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  call set_column(fx, st, h, Tk, Sk)
  rho0 = fx%GV%Rho0 * fx%US%R_to_kg_m3
  g = fx%GV%g_Earth_Z_T2 * (fx%US%Z_to_m * fx%US%s_to_T**2)
  ! The upper layer is colder than the one below it, so they are merged.
  hc = [200., 400., 600., 800.] ; Tc = [12., 8., 4., 2.] ; Sc = [35., 35.2, 34.9, 34.8]
  gp(1) = 0.0
  do K=2,4
    ! Interface K of the merged column is interface K+1 of the model column, at a depth of sum(h(1:K)).
    z = sum(h(1:K))
    p = (rho0 * g * z) * fx%US%Pa_to_RL2_T2
    call calculate_density_derivs(0.5*(Tk(K) + Tk(K+1)) * fx%US%degC_to_C, 0.5*(Sk(K) + Sk(K+1)) * fx%US%ppt_to_S, &
                                  p, dRdT, dRdS, st%EOS)
    gp(K) = (g / rho0) * ((dRdT * fx%US%R_to_kg_m3 * fx%US%degC_to_C) * (Tc(K) - Tc(K-1)) + &
                          (dRdS * fx%US%R_to_kg_m3 * fx%US%ppt_to_S) * (Sc(K) - Sc(K-1)))
  enddo
  call ref_wave_modes(hc, gp, 3, r)
  do ib=1,2
    better = (ib == 2)
    call wave_speed_init(CS, fx%GV, c1_thresh=0.0, better_speed_est=better)
    call run_ws(fx, st, CS, 3, o)
    call check_ref(error, fx, o, is, js, h, [1, 1, 2, 3, 4], r, tol_c=1.0e-6, tol_s=1.0e-9, &
                   more="WRIGHT_FULL, better_est="//merge("T", "F", better))
    call wave_speed(st%h, st%tv, fx%G, fx%GV, fx%US, cg, CS)
    call check_real(error, cg(is,js) * fx%US%L_T_to_m_s, r%c(1), thr=1.0e-6, rel=.true., &
                    more="wave_speed with WRIGHT_FULL, better_est="//merge("T", "F", better))
  enddo
  call test_fixture_end(fx)
end subroutine test_wright_eos

!> Collect the tests of known bugs in the wave speed calculations, which fail until the bugs are fixed
subroutine collect_bug_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("structure of mode 2 in a symmetric column (#426)", test_bug_mode2_structure), &
    new_unittest("two modes in one search interval are found (#427)", test_bug_skipped_modes) ]
end subroutine collect_bug_tests

!> Check the structures of all modes of the symmetric column of test_uniform_structure.  The inverse iteration for
!! the higher modes of wave_speeds starts from a uniform first guess, which has no component of mode 2 in this
!! column, so that mode 2 has the structure of mode 1 or 3 (#426).
subroutine test_bug_mode2_structure(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  type(ws_out) :: o
  type(ref_modes) :: r
  real, parameter :: dz(5) = [80., 80., 80., 80., 80.] ! Layer thicknesses [m]
  real, parameter :: Tk(5) = [6., 4.5, 3., 1.5, 0.]    ! Layer temperatures [degC]

  call test_fixture_init(fx, "wave_bug_mode2", eos_lines)
  call init_state(fx, st, .true.)
  call set_column(fx, st, dz, Tk)
  call ref_wave_modes(dz, gp_linear(fx, Tk, [0., 0., 0., 0., 0.]), 3, r)
  call wave_speed_init(CS, fx%GV, c1_thresh=0.0)
  call run_ws(fx, st, CS, 3, o)
  call check_ref(error, fx, o, fx%G%isc, fx%G%jsc, dz, [1, 2, 3, 4, 5], r, tol_c=1.0e-6, tol_s=1.0e-9, &
                 more="symmetric column")
  call test_fixture_end(fx)
end subroutine test_bug_mode2_structure

!> Check the speeds of a column in which modes 2 and 3 are in the same interval of the search for the sign changes
!! of the determinant, with steps of half the first eigenvalue, so that neither is found (#427).  The
!! column has layers of 50, 2000, 2000 and 50 m (the third is two model layers of the same water) with
!! temperature steps of 5, 0.25 and 5 degC.
subroutine test_bug_skipped_modes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(wave_state), target :: st
  type(wave_speed_CS) :: CS
  type(ws_out) :: o
  type(ref_modes) :: r
  real, parameter :: dz(5) = [50., 2000., 1000., 1000., 50.] ! Layer thicknesses [m]
  real, parameter :: Tk(5) = [10.25, 5.25, 5., 5., 0.]       ! Layer temperatures [degC]
  integer :: n

  call test_fixture_init(fx, "wave_bug_skip", eos_lines)
  call init_state(fx, st, .true.)
  call set_column(fx, st, dz, Tk)
  call ref_wave_modes([50., 2000., 2000., 50.], gp_linear(fx, [10.25, 5.25, 5., 0.], [0., 0., 0., 0.]), 3, r)
  call wave_speed_init(CS, fx%GV, c1_thresh=0.0)
  call run_ws(fx, st, CS, 3, o)
  do n=1,3
    call check_real(error, o%cn(fx%G%isc,fx%G%jsc,n) * fx%US%L_T_to_m_s, r%c(n), thr=1.0e-6, rel=.true., &
                    more="mode "//ichar_str(n)//" speed")
  enddo
  call test_fixture_end(fx)
end subroutine test_bug_skipped_modes

end module MOM_wave_speed_init_tests
