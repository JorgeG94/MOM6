! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the full convective adjustment.
!!
!! Most tests use the shared grid of the test fixture (flat 4 x 3 x 5 Cartesian) with a linear equation of state,
!! rho = 1000 - 0.2 T + 0.8 S.  With this equation of state, the density change across an interface is
!! -0.2 dT + 0.8 dS, and any column with a density that is not increasing downward is unstable.  Convective
!! adjustment mixes unstable regions until they are neutral, so that a region that mixes completely has the
!! thickness-weighted mean temperature and salinity of the layers in it.  Some tests use layers of different
!! thicknesses, so that the layers above and below an interface can not be confused.  The mixing conserves the heat
!! and the salt, which are checked, and the adjusted columns must be stable, which is also checked.  A family of
!! profiles is compared with a plain convective adjustment that merges adjacent unstable blocks of layers.
!!
!! The stability is judged with the derivatives of the locally referenced density at each interface, at the pressure
!! of the interface plus any surface pressure, and from profiles that may be smoothed.  With the linear equation of
!! state none of this matters, so three tests use the nonlinear WRIGHT_FULL equation of state with columns of two
!! water masses whose stability changes with the temperature and pressure at which the derivatives are evaluated
!! (thermobaricity and cabbeling).  The tests check, with the equation of state itself, that the columns have this
!! property.  Each column then either is unchanged or mixes to the mean of the layers that are unstable.
module MOM_full_convection_tests

use MOM_EOS, only : EOS_type, EOS_init, calculate_density_derivs
use MOM_full_convection, only : full_convection
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_variables, only : thermo_var_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: layer_m = 20.0    !< The default thickness of each layer, in m or the equivalent in kg m-2 [m]
real, parameter :: h_uneq(5) = [10.0, 30.0, 15.0, 40.0, 25.0] !< Unequal layer thicknesses [m]
real, parameter :: tol = 1.0e-11     !< The tolerance for the temperatures and salinities, which are of order 10
                                     !! [degC] or [ppt], and which mix with weights that sum to 1 [nondim]
character(len=60), parameter :: eos_lines(4) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8'] !< The parameters of the linear equation of state
character(len=60), parameter :: wright_lines(1) = [ character(len=60) :: 'EQN_OF_STATE = "WRIGHT_FULL"' ] !< The
                                     !! parameters of a nonlinear equation of state

contains

!> Collect the tests of the full convection
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("stable columns are unchanged", test_stable), &
    new_unittest("a fully unstable column mixes completely", test_unstable), &
    new_unittest("an unstable region mixes without disturbing the stable water", test_partial), &
    new_unittest("salinity that stabilizes is stable and that which does not is mixed", test_salinity), &
    new_unittest("an exactly neutral interface between different waters is not mixed", test_neutral), &
    new_unittest("a column that is unstable at the bottom mixes upward", test_bottom_unstable), &
    new_unittest("columns of a row that need different passes are adjusted independently", test_columns), &
    new_unittest("a land point copies the properties", test_land), &
    new_unittest("the columns of the halo are adjusted when a halo is given", test_halo), &
    new_unittest("a surface pressure can make a column unstable through thermobaricity", test_surface_pressure), &
    new_unittest("the stability is judged at the pressure of each interface", test_interface_pressure), &
    new_unittest("the stability is judged at the mean properties of each interface", test_interface_mean), &
    new_unittest("the stability is judged on the smoothed profiles", test_smoothing), &
    new_unittest("every column of a family of profiles matches a plain convective adjustment", test_sweep) ]
end subroutine collect_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> Set up the thermodynamic state of every column from lists of temperatures, salinities and optionally thicknesses,
!! and allocate the work arrays.
subroutine set_up(fx, EOS, h, tv, T_adj, S_adj, Tcol, Scol, hcol)
  type(test_fixture_type), intent(in)  :: fx !< The model setup, with the parameters of the test
  type(EOS_type), target,  intent(out) :: EOS !< The equation of state
  real, allocatable,       intent(out) :: h(:,:,:) !< The layer thicknesses [H ~> m or kg m-2]
  type(thermo_var_ptrs),   intent(out) :: tv !< The thermodynamic state, whose arrays are allocated here
  real, allocatable,       intent(out) :: T_adj(:,:,:) !< The adjusted temperatures [C ~> degC]
  real, allocatable,       intent(out) :: S_adj(:,:,:) !< The adjusted salinities [S ~> ppt]
  real,                    intent(in)  :: Tcol(5) !< The temperatures of the layers in every column [degC]
  real,                    intent(in)  :: Scol(5) !< The salinities of the layers in every column [ppt]
  real,          optional, intent(in)  :: hcol(5) !< The thicknesses of the layers in every column, by default
                                                  !! layer_m, in m or the equivalent in kg m-2 [m]
  ! Local variables
  integer :: i, j, isd, ied, jsd, jed, nz

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  call EOS_init(fx%PF, EOS, fx%US)
  allocate(h(isd:ied,jsd:jed,nz), source=layer_m*fx%GV%m_to_H)
  allocate(T_adj(isd:ied,jsd:jed,nz), source=0.0)
  allocate(S_adj(isd:ied,jsd:jed,nz), source=0.0)
  allocate(tv%T(isd:ied,jsd:jed,nz), source=0.0)
  allocate(tv%S(isd:ied,jsd:jed,nz), source=0.0)
  do j=jsd,jed ; do i=isd,ied
    call set_column(fx, h, tv, i, j, Tcol, Scol, hcol)
  enddo ; enddo
  tv%eqn_of_state => EOS
end subroutine set_up

!> Set the temperatures, salinities and optionally the thicknesses of one column
subroutine set_column(fx, h, tv, i, j, Tcol, Scol, hcol)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  real,                    intent(inout) :: h(fx%G%isd:,fx%G%jsd:,:) !< The layer thicknesses [H ~> m or kg m-2]
  type(thermo_var_ptrs),   intent(inout) :: tv !< The thermodynamic state
  integer,                 intent(in)    :: i  !< The i-index of the column
  integer,                 intent(in)    :: j  !< The j-index of the column
  real,                    intent(in)    :: Tcol(5) !< The temperatures of the layers [degC]
  real,                    intent(in)    :: Scol(5) !< The salinities of the layers [ppt]
  real,          optional, intent(in)    :: hcol(5) !< The thicknesses of the layers, in m or the equivalent in
                                                    !! kg m-2 [m]

  tv%T(i,j,:) = Tcol(:) * fx%US%degC_to_C
  tv%S(i,j,:) = Scol(:) * fx%US%ppt_to_S
  if (present(hcol)) h(i,j,:) = hcol(:) * fx%GV%m_to_H
end subroutine set_column

!> Release the arrays of the thermodynamic state that set_up allocated
subroutine clean_up(tv)
  type(thermo_var_ptrs), intent(inout) :: tv !< The thermodynamic state

  deallocate(tv%T, tv%S)
end subroutine clean_up

!> Check that the adjusted state of every column of the computational domain has the same heat and salt as the
!! initial state
subroutine check_conservative(error, fx, h, tv, T_adj, S_adj)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: h(fx%G%isd:,fx%G%jsd:,:) !< The layer thicknesses [H ~> m or kg m-2]
  type(thermo_var_ptrs),   intent(in) :: tv !< The initial thermodynamic state
  real,                    intent(in) :: T_adj(fx%G%isd:,fx%G%jsd:,:) !< The adjusted temperatures [C ~> degC]
  real,                    intent(in) :: S_adj(fx%G%isd:,fx%G%jsd:,:) !< The adjusted salinities [S ~> ppt]
  ! Local variables
  integer :: i, j

  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, sum(h(i,j,:) * T_adj(i,j,:)), sum(h(i,j,:) * tv%T(i,j,:)), &
                    thr=1.0e-11, rel=.true., more="the heat of the column is conserved")
    call check_real(error, sum(h(i,j,:) * S_adj(i,j,:)), sum(h(i,j,:) * tv%S(i,j,:)), &
                    thr=1.0e-11, rel=.true., more="the salt of the column is conserved")
  enddo ; enddo
end subroutine check_conservative

!> Check that the adjusted state is statically stable with the linear equation of state, and has the same heat and
!! salt as the initial state
subroutine check_stable_conservative(error, fx, h, tv, T_adj, S_adj)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: h(fx%G%isd:,fx%G%jsd:,:) !< The layer thicknesses [H ~> m or kg m-2]
  type(thermo_var_ptrs),   intent(in) :: tv !< The initial thermodynamic state
  real,                    intent(in) :: T_adj(fx%G%isd:,fx%G%jsd:,:) !< The adjusted temperatures [C ~> degC]
  real,                    intent(in) :: S_adj(fx%G%isd:,fx%G%jsd:,:) !< The adjusted salinities [S ~> ppt]
  ! Local variables
  real :: drho ! The density change across an interface [kg m-3]
  integer :: i, j, k

  call check_conservative(error, fx, h, tv, T_adj, S_adj)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec ; do k=2,fx%GV%ke
    drho = -0.2 * (T_adj(i,j,k) - T_adj(i,j,k-1)) * fx%US%C_to_degC + &
            0.8 * (S_adj(i,j,k) - S_adj(i,j,k-1)) * fx%US%S_to_ppt
    call check(error, drho >= -1.0e-9, more="the density does not decrease downward")
  enddo ; enddo ; enddo
end subroutine check_stable_conservative

!> Check the adjusted temperatures, and optionally the salinities, of one column against expected values
subroutine check_column(error, fx, T_adj, S_adj, i, j, T_exp, S_exp, note)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: T_adj(fx%G%isd:,fx%G%jsd:,:) !< The adjusted temperatures [C ~> degC]
  real,                    intent(in) :: S_adj(fx%G%isd:,fx%G%jsd:,:) !< The adjusted salinities [S ~> ppt]
  integer,                 intent(in) :: i  !< The i-index of the column
  integer,                 intent(in) :: j  !< The j-index of the column
  real,                    intent(in) :: T_exp(5) !< The expected temperatures [degC]
  real,          optional, intent(in) :: S_exp(5) !< The expected salinities [ppt]
  character(len=*),        intent(in) :: note !< A description of the column for failure messages
  ! Local variables
  integer :: k

  do k=1,5
    call check_real(error, T_adj(i,j,k) * fx%US%C_to_degC, T_exp(k), thr=tol, more=note//" [degC]")
    if (present(S_exp)) &
      call check_real(error, S_adj(i,j,k) * fx%US%S_to_ppt, S_exp(k), thr=tol, more=note//" [ppt]")
  enddo
end subroutine check_column

!> The local density change downward across an interface between waters with the given temperatures and salinities,
!! with the derivatives of the equation of state at the given temperature, salinity and pressure.  Only its sign is
!! used, as it is in the internal units of the model [R ~> kg m-3].
real function local_drho(fx, EOS, T_a, S_a, T_b, S_b, T_e, S_e, p_e)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  type(EOS_type),          intent(in) :: EOS !< The equation of state
  real,                    intent(in) :: T_a !< The temperature above [degC]
  real,                    intent(in) :: S_a !< The salinity above [ppt]
  real,                    intent(in) :: T_b !< The temperature below [degC]
  real,                    intent(in) :: S_b !< The salinity below [ppt]
  real,                    intent(in) :: T_e !< The temperature at which the derivatives are evaluated [degC]
  real,                    intent(in) :: S_e !< The salinity at which the derivatives are evaluated [ppt]
  real,                    intent(in) :: p_e !< The pressure at which the derivatives are evaluated [Pa]
  ! Local variables
  real :: dR_dT ! The derivative of density with temperature [R C-1 ~> kg m-3 degC-1]
  real :: dR_dS ! The derivative of density with salinity [R S-1 ~> kg m-3 ppt-1]

  call calculate_density_derivs(T_e*fx%US%degC_to_C, S_e*fx%US%ppt_to_S, &
                                p_e*fx%US%kg_m3_to_R*fx%US%m_s_to_L_T**2, dR_dT, dR_dS, EOS)
  local_drho = dR_dT * ((T_b - T_a)*fx%US%degC_to_C) + dR_dS * ((S_b - S_a)*fx%US%ppt_to_S)
end function local_drho

!> The pressure at the bottom of a number of layers of the same thickness, without a surface pressure [Pa]
real function layer_pressure(fx, thick_m, n)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: thick_m !< The thickness of each layer, in m or the equivalent in
                                                 !! kg m-2 [m]
  integer,                 intent(in) :: n  !< The number of layers

  layer_pressure = real(n) * (thick_m*fx%GV%m_to_H) * (fx%GV%H_to_RZ*fx%GV%g_Earth) * &
                   (fx%US%R_to_kg_m3*fx%US%L_T_to_m_s**2)
end function layer_pressure

!> One of four profiles with equal layer thicknesses that need different numbers and directions of passes over the
!! interfaces, all with a uniform salinity of 35 ppt, and the expected adjusted temperatures.
subroutine pass_profile(n, Tcol, T_exp)
  integer, intent(in)  :: n        !< The number of the profile, of which only mod(n, 4) is used
  real,    intent(out) :: Tcol(5)  !< The temperatures of the profile [degC]
  real,    intent(out) :: T_exp(5) !< The expected adjusted temperatures [degC]

  select case (mod(n, 4))
    case (0)
      ! Interfaces 3 and 5 are unstable.  The passes are downward, upward and downward again, so the result comes from
      ! the return pass of the downward setup, and the whole column mixes to the mean temperature of 10.4 degC.
      Tcol = [8.0, 8.0, 12.0, 8.0, 16.0] ; T_exp(:) = 10.4
    case (1)
      ! The top two layers mix to 4 degC, which is warmer than the layers below.
      Tcol = [3.0, 5.0, 0.0, -1.0, -2.0] ; T_exp = [4.0, 4.0, 0.0, -1.0, -2.0]
    case (2)
      ! A stable profile
      Tcol = [12.0, 10.0, 8.0, 6.0, 4.0] ; T_exp = Tcol
    case default
      ! The bottom two layers mix to 7 degC, which is colder than the layer above.
      Tcol = [20.0, 16.0, 12.0, 4.0, 10.0] ; T_exp = [20.0, 16.0, 12.0, 7.0, 7.0]
  end select
end subroutine pass_profile

! ----------------------------------------------------------------------------------------------------------------
!  Tests with the linear equation of state
! ----------------------------------------------------------------------------------------------------------------

!> A column with a temperature that decreases downward is stable, so the temperatures and salinities are unchanged.
subroutine test_stable(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), T_adj(:,:,:), S_adj(:,:,:) ! Thicknesses [H], and the adjusted temperature [C]
                         ! and salinity [S]
  real, pointer :: p_surf(:,:) => NULL() ! No surface pressure [R L2 T-2 ~> Pa]
  integer :: i, j

  call test_fixture_init(fx, "fc_stable", eos_lines)
  call set_up(fx, EOS, h, tv, T_adj, S_adj, [12.0, 10.0, 8.0, 6.0, 4.0], [35.0, 35.0, 35.0, 35.0, 35.0], h_uneq)
  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_column(error, fx, T_adj, S_adj, i, j, [12.0, 10.0, 8.0, 6.0, 4.0], [35.0, 35.0, 35.0, 35.0, 35.0], &
                      "a stable profile is unchanged")
  enddo ; enddo
  call clean_up(tv)
  call test_fixture_end(fx)
end subroutine test_stable

!> A temperature that increases downward by 2 degC per layer, which with a uniform salinity is unstable at every
!! interface, mixes to the mean temperature of 6 degC with equal layers, and to the thickness-weighted mean of
!! (10*2 + 30*4 + 15*6 + 40*8 + 25*10) / 120 = 800/120 degC with the unequal layers.
subroutine test_unstable(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), T_adj(:,:,:), S_adj(:,:,:) ! Thicknesses [H], and the adjusted temperature [C]
                         ! and salinity [S]
  real, pointer :: p_surf(:,:) => NULL() ! No surface pressure [R L2 T-2 ~> Pa]
  real :: T_mean ! The expected mixed temperature [degC]
  integer :: i, j, n

  call test_fixture_init(fx, "fc_unstable", eos_lines)
  do n=1,2
    if (n == 1) then
      call set_up(fx, EOS, h, tv, T_adj, S_adj, [2.0, 4.0, 6.0, 8.0, 10.0], [35.0, 35.0, 35.0, 35.0, 35.0])
      T_mean = 6.0
    else
      call set_up(fx, EOS, h, tv, T_adj, S_adj, [2.0, 4.0, 6.0, 8.0, 10.0], [35.0, 35.0, 35.0, 35.0, 35.0], h_uneq)
      T_mean = 800.0 / 120.0
    endif
    call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      call check_column(error, fx, T_adj, S_adj, i, j, spread(T_mean, 1, 5), [35.0, 35.0, 35.0, 35.0, 35.0], &
                        "an unstable column mixes to the mean temperature")
    enddo ; enddo
    call check_stable_conservative(error, fx, h, tv, T_adj, S_adj)
    call clean_up(tv)
  enddo
  call test_fixture_end(fx)
end subroutine test_unstable

!> With layers that are 10, 30, 15, 40 and 25 m thick, the top two layers, at 3 and 5 degC, are unstable and mix to
!! (10*3 + 30*5) / 40 = 4.5 degC, which is warmer than the layers below, at 0, -1 and -2 degC, so those layers are
!! not changed.
subroutine test_partial(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), T_adj(:,:,:), S_adj(:,:,:) ! Thicknesses [H], and the adjusted temperature [C]
                         ! and salinity [S]
  real, pointer :: p_surf(:,:) => NULL() ! No surface pressure [R L2 T-2 ~> Pa]
  integer :: i, j

  call test_fixture_init(fx, "fc_partial", eos_lines)
  call set_up(fx, EOS, h, tv, T_adj, S_adj, [3.0, 5.0, 0.0, -1.0, -2.0], [35.0, 35.0, 35.0, 35.0, 35.0], h_uneq)
  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_column(error, fx, T_adj, S_adj, i, j, [4.5, 4.5, 0.0, -1.0, -2.0], note="the temperature")
  enddo ; enddo
  call check_stable_conservative(error, fx, h, tv, T_adj, S_adj)
  call clean_up(tv)
  call test_fixture_end(fx)
end subroutine test_partial

!> A temperature that increases downward by 2 degC and a salinity that increases by 1 ppt per layer gives a density
!! change of -0.2*2 + 0.8*1 = 0.4 kg m-3 per interface, which is stable.  If the salinity increases by only 0.25 ppt
!! per layer the density change is -0.4 + 0.2 = -0.2 kg m-3, which is unstable and mixes everything to a mean
!! temperature of 6 degC and a mean salinity of 35.5 ppt.
subroutine test_salinity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), T_adj(:,:,:), S_adj(:,:,:) ! Thicknesses [H], and the adjusted temperature [C]
                         ! and salinity [S]
  real, pointer :: p_surf(:,:) => NULL() ! No surface pressure [R L2 T-2 ~> Pa]
  integer :: i, j

  call test_fixture_init(fx, "fc_salinity", eos_lines)
  call set_up(fx, EOS, h, tv, T_adj, S_adj, [2.0, 4.0, 6.0, 8.0, 10.0], [35.0, 36.0, 37.0, 38.0, 39.0])
  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_column(error, fx, T_adj, S_adj, i, j, [2.0, 4.0, 6.0, 8.0, 10.0], [35.0, 36.0, 37.0, 38.0, 39.0], &
                      "a column that is stabilized by salinity is unchanged")
  enddo ; enddo
  call clean_up(tv)

  call set_up(fx, EOS, h, tv, T_adj, S_adj, [2.0, 4.0, 6.0, 8.0, 10.0], [35.0, 35.25, 35.5, 35.75, 36.0])
  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_column(error, fx, T_adj, S_adj, i, j, spread(6.0, 1, 5), spread(35.5, 1, 5), "the mixed column")
  enddo ; enddo
  call check_stable_conservative(error, fx, h, tv, T_adj, S_adj)
  call clean_up(tv)
  call test_fixture_end(fx)
end subroutine test_salinity

!> The interface between water at 10 degC and 35 ppt above water at 12 degC and 35.5 ppt is exactly neutral
!! (-0.2*2 + 0.8*0.5 = 0), and neutral interfaces are not mixed, as only interfaces where the density decreases
!! downward are unstable.  The temperature and salinity differences and the layer thicknesses are exact binary
!! numbers, so the density difference is exactly zero in every unit system.
subroutine test_neutral(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), T_adj(:,:,:), S_adj(:,:,:) ! Thicknesses [H], and the adjusted temperature [C]
                         ! and salinity [S]
  real, pointer :: p_surf(:,:) => NULL() ! No surface pressure [R L2 T-2 ~> Pa]
  integer :: i, j

  call test_fixture_init(fx, "fc_neutral", eos_lines)
  call set_up(fx, EOS, h, tv, T_adj, S_adj, [10.0, 10.0, 12.0, 12.0, 12.0], [35.0, 35.0, 35.5, 35.5, 35.5])
  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_column(error, fx, T_adj, S_adj, i, j, [10.0, 10.0, 12.0, 12.0, 12.0], [35.0, 35.0, 35.5, 35.5, 35.5], &
                      "a column with a neutral interface is unchanged")
  enddo ; enddo
  call clean_up(tv)
  call test_fixture_end(fx)
end subroutine test_neutral

!> With layers that are 10, 30, 15, 40 and 25 m thick, only the bottom two layers, at 4 and 10 degC, are unstable.
!! They mix to (40*4 + 25*10) / 65 = 410/65 degC, which is colder than the 12 degC layer above them, so the rest of
!! the column is stable and unchanged.
subroutine test_bottom_unstable(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), T_adj(:,:,:), S_adj(:,:,:) ! Thicknesses [H], and the adjusted temperature [C]
                         ! and salinity [S]
  real, pointer :: p_surf(:,:) => NULL() ! No surface pressure [R L2 T-2 ~> Pa]
  integer :: i, j

  call test_fixture_init(fx, "fc_bottom", eos_lines)
  call set_up(fx, EOS, h, tv, T_adj, S_adj, [20.0, 16.0, 12.0, 4.0, 10.0], [35.0, 35.0, 35.0, 35.0, 35.0], h_uneq)
  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_column(error, fx, T_adj, S_adj, i, j, [20.0, 16.0, 12.0, 410.0/65.0, 410.0/65.0], &
                      note="the temperature")
  enddo ; enddo
  call check_stable_conservative(error, fx, h, tv, T_adj, S_adj)
  call clean_up(tv)
  call test_fixture_end(fx)
end subroutine test_bottom_unstable

!> The columns of the domain have four different profiles, which need different passes over the interfaces, so that
!! the columns of a row stop iterating at different times and end on different passes.  The profiles are arranged
!! differently in each row, and every column gets its own expected result.
subroutine test_columns(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), T_adj(:,:,:), S_adj(:,:,:) ! Thicknesses [H], and the adjusted temperature [C]
                         ! and salinity [S]
  real, pointer :: p_surf(:,:) => NULL() ! No surface pressure [R L2 T-2 ~> Pa]
  real :: Tcol(5), T_exp(5) ! The temperatures of a column and their expected adjusted values [degC]
  real :: S35(5) ! A uniform salinity [ppt]
  integer :: i, j

  call test_fixture_init(fx, "fc_columns", eos_lines)
  S35(:) = 35.0
  call set_up(fx, EOS, h, tv, T_adj, S_adj, [12.0, 10.0, 8.0, 6.0, 4.0], S35)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    call pass_profile(i + 2*j, Tcol, T_exp)
    call set_column(fx, h, tv, i, j, Tcol, S35)
  enddo ; enddo
  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call pass_profile(i + 2*j, Tcol, T_exp)
    call check_column(error, fx, T_adj, S_adj, i, j, T_exp, S35, "each column is adjusted on its own")
  enddo ; enddo
  call check_stable_conservative(error, fx, h, tv, T_adj, S_adj)
  call clean_up(tv)
  call test_fixture_end(fx)
end subroutine test_columns

!> A point that is masked as land gets the initial temperature and salinity unchanged, although its column is
!! unstable, while the ocean point next to it mixes to 6 degC and 35.2 ppt.
subroutine test_land(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), T_adj(:,:,:), S_adj(:,:,:) ! Thicknesses [H], and the adjusted temperature [C]
                         ! and salinity [S]
  real, pointer :: p_surf(:,:) => NULL() ! No surface pressure [R L2 T-2 ~> Pa]
  real :: mask_save ! The mask at the point that is made land [nondim]
  integer :: k, is, js

  call test_fixture_init(fx, "fc_land", eos_lines)
  ! The density changes by -0.2*2 + 0.8*0.1 = -0.32 kg m-3 at each interface.
  call set_up(fx, EOS, h, tv, T_adj, S_adj, [2.0, 4.0, 6.0, 8.0, 10.0], [35.0, 35.1, 35.2, 35.3, 35.4])
  is = fx%G%isc ; js = fx%G%jsc
  mask_save = fx%G%mask2dT(is,js) ; fx%G%mask2dT(is,js) = 0.0
  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
  fx%G%mask2dT(is,js) = mask_save
  do k=1,5
    call check_real(error, T_adj(is,js,k), tv%T(is,js,k), thr=0.0, more="the temperature at a land point is copied")
    call check_real(error, S_adj(is,js,k), tv%S(is,js,k), thr=0.0, more="the salinity at a land point is copied")
  enddo
  call check_column(error, fx, T_adj, S_adj, is+1, js, spread(6.0, 1, 5), spread(35.2, 1, 5), &
                    "the adjacent ocean point is mixed")
  call clean_up(tv)
  call test_fixture_end(fx)
end subroutine test_land

!> With a halo width of 1, as in the call from the vertex shear code, the columns of the first halo row and column
!! are adjusted too, or copied where they are land.  The columns have the four profiles of test_columns, arranged so
!! that the halo columns differ from their interior neighbors.
subroutine test_halo(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), T_adj(:,:,:), S_adj(:,:,:) ! Thicknesses [H], and the adjusted temperature [C]
                         ! and salinity [S]
  real, pointer :: p_surf(:,:) => NULL() ! No surface pressure [R L2 T-2 ~> Pa]
  real :: Tcol(5), T_exp(5) ! The temperatures of a column and their expected adjusted values [degC]
  real :: S35(5) ! A uniform salinity [ppt]
  integer :: i, j, is, ie, js, je, n_ocean

  call test_fixture_init(fx, "fc_halo", eos_lines)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec
  S35(:) = 35.0
  call set_up(fx, EOS, h, tv, T_adj, S_adj, [12.0, 10.0, 8.0, 6.0, 4.0], S35)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    call pass_profile(3*i + j, Tcol, T_exp)
    call set_column(fx, h, tv, i, j, Tcol, S35)
  enddo ; enddo
  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 1)
  n_ocean = 0
  do j=js-1,je+1 ; do i=is-1,ie+1
    call pass_profile(3*i + j, Tcol, T_exp)
    if (fx%G%mask2dT(i,j) > 0.0) then
      call check_column(error, fx, T_adj, S_adj, i, j, T_exp, S35, "a column of the domain or the first halo")
      if ((i < is) .or. (i > ie) .or. (j < js) .or. (j > je)) n_ocean = n_ocean + 1
    else
      call check_column(error, fx, T_adj, S_adj, i, j, Tcol, S35, "a land column of the halo is copied")
    endif
  enddo ; enddo
  ! The grid is reentrant in the x-direction, so the halo columns to the east and west are ocean.
  call check(error, n_ocean >= 2*(je-js+1), more="the halo has columns of ocean")
  call clean_up(tv)
  call test_fixture_end(fx)
end subroutine test_halo

! ----------------------------------------------------------------------------------------------------------------
!  Tests with a nonlinear equation of state
! ----------------------------------------------------------------------------------------------------------------

!> Cold, fresh water at 0 degC and 34.5 ppt in the top two layers lies over warmer, saltier water at 2 degC and
!! 34.74 ppt.  Every mixture of the two waters lies on the line with dS/dT = 0.12 ppt degC-1, so an interface is
!! unstable if -dRho_dT / dRho_dS > 0.12 ppt degC-1 where its derivatives are evaluated.  This ratio grows with the
!! temperature and with the pressure (thermobaricity).  At the pressures of the column itself every interface is
!! stable, so the column is unchanged, but with a surface pressure of 2e7 Pa every interface is unstable, so the
!! column mixes to the mean of 1.2 degC and 34.644 ppt.
subroutine test_surface_pressure(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), T_adj(:,:,:), S_adj(:,:,:) ! Thicknesses [H], and the adjusted temperature [C]
                         ! and salinity [S]
  real, pointer :: p_surf(:,:) => NULL() ! The surface pressure [R L2 T-2 ~> Pa]
  real, parameter :: Tcol(5) = [0.0, 0.0, 2.0, 2.0, 2.0]          ! Temperatures [degC]
  real, parameter :: Scol(5) = [34.5, 34.5, 34.74, 34.74, 34.74]  ! Salinities [ppt]
  real :: p_bot  ! The pressure at the bottom of the column without a surface pressure [Pa]
  integer :: i, j

  call test_fixture_init(fx, "fc_surface_pressure", wright_lines)
  call set_up(fx, EOS, h, tv, T_adj, S_adj, Tcol, Scol)
  ! Check that the waters have the property that is described above, at the extremes of the temperatures and the
  ! pressures at which the derivatives can be evaluated.
  p_bot = layer_pressure(fx, layer_m, 5)
  call check(error, local_drho(fx, EOS, 0.0, 34.5, 2.0, 34.74, 2.0, 34.74, p_bot) > 0.0, &
             more="the waters are stable at the warm end at the pressures of the column")
  call check(error, local_drho(fx, EOS, 0.0, 34.5, 2.0, 34.74, 0.0, 34.5, 2.0e7) < 0.0, &
             more="the waters are unstable at the cold end with the surface pressure")

  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_column(error, fx, T_adj, S_adj, i, j, Tcol, Scol, "the column is stable without a surface pressure")
  enddo ; enddo

  allocate(p_surf(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), source=2.0e7*fx%US%kg_m3_to_R*fx%US%m_s_to_L_T**2)
  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_column(error, fx, T_adj, S_adj, i, j, spread(1.2, 1, 5), spread(34.644, 1, 5), &
                      "the column mixes completely with a large surface pressure")
  enddo ; enddo
  call check_conservative(error, fx, h, tv, T_adj, S_adj)
  deallocate(p_surf)
  call clean_up(tv)
  call test_fixture_end(fx)
end subroutine test_surface_pressure

!> With layers that are 400 m thick, cold water at 0 degC and 34.5 ppt in the top four layers lies over warmer water
!! at 2 degC and 34.75 ppt.  As in test_surface_pressure, an interface between mixtures of the two waters is unstable
!! where -dRho_dT / dRho_dS > 0.125 ppt degC-1.  At the pressure of the bottom interface, about 1.6e7 Pa, and the
!! mean of the waters, it is unstable, so the bottom two layers mix to 1 degC and 34.625 ppt.  The interface above
!! it, at about 1.2e7 Pa and with the derivatives of the cold water, is stable, so the rest of the column is unchanged.
!! At the surface the bottom interface would be stable.
subroutine test_interface_pressure(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), T_adj(:,:,:), S_adj(:,:,:) ! Thicknesses [H], and the adjusted temperature [C]
                         ! and salinity [S]
  real, pointer :: p_surf(:,:) => NULL() ! No surface pressure [R L2 T-2 ~> Pa]
  real, parameter :: thick = 400.0 ! The thickness of the layers [m]
  integer :: i, j

  call test_fixture_init(fx, "fc_interface_pressure", wright_lines)
  call set_up(fx, EOS, h, tv, T_adj, S_adj, [0.0, 0.0, 0.0, 0.0, 2.0], [34.5, 34.5, 34.5, 34.5, 34.75], &
              spread(thick, 1, 5))
  call check(error, local_drho(fx, EOS, 0.0, 34.5, 2.0, 34.75, 1.0, 34.625, layer_pressure(fx, thick, 4)) < 0.0, &
             more="the bottom interface is unstable at its pressure")
  call check(error, local_drho(fx, EOS, 0.0, 34.5, 2.0, 34.75, 0.0, 34.5, layer_pressure(fx, thick, 3)) > 0.0, &
             more="the interface above it is stable at its pressure")
  call check(error, local_drho(fx, EOS, 0.0, 34.5, 2.0, 34.75, 1.0, 34.625, 0.0) > 0.0, &
             more="the bottom interface would be stable at the surface")

  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_column(error, fx, T_adj, S_adj, i, j, [0.0, 0.0, 0.0, 1.0, 1.0], [34.5, 34.5, 34.5, 34.625, 34.625], &
                      "only the bottom two layers mix")
  enddo ; enddo
  call check_conservative(error, fx, h, tv, T_adj, S_adj)
  call clean_up(tv)
  call test_fixture_end(fx)
end subroutine test_interface_pressure

!> With the WRIGHT_FULL equation of state, the thermal expansion grows with temperature, so whether an interface
!! between cold fresh water and warm salty water below it is unstable depends on the temperature at which the
!! derivatives are taken.  full_convection takes them at the mean of the two layers.  The salinity step below 0 degC
!! and 34.5 ppt water is 0.143 ppt in the odd columns, which are unstable at the mean (1 degC) but would be stable
!! with the derivatives of the layer above, and 0.175 ppt in the even columns, which are stable at the mean but would
!! be unstable with the derivatives of the layer below (2 degC).
subroutine test_interface_mean(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), T_adj(:,:,:), S_adj(:,:,:) ! Thicknesses [H], and the adjusted temperature [C]
                         ! and salinity [S]
  real, pointer :: p_surf(:,:) => NULL() ! No surface pressure [R L2 T-2 ~> Pa]
  real, parameter :: T_col(5) = [0.0, 2.0, 0.0, 0.0, 0.0] ! The temperatures of the columns [degC]
  real, parameter :: S_odd(5) = [34.5, 34.643, 35.5, 36.0, 36.5] ! The salinities of the odd columns [ppt]
  real, parameter :: S_even(5) = [34.5, 34.675, 35.5, 36.0, 36.5] ! The salinities of the even columns [ppt]
  real :: S_mix ! The salinity of the top two layers of an odd column once mixed [ppt]
  real :: p_int ! The pressure at the top interface [R L2 T-2 ~> Pa]
  integer :: i, j

  call test_fixture_init(fx, "fc_interface_mean", wright_lines)
  call set_up(fx, EOS, h, tv, T_adj, S_adj, T_col, S_odd)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if (mod(i-fx%G%isc, 2) == 1) call set_column(fx, h, tv, i, j, T_col, S_even)
  enddo ; enddo
  p_int = layer_pressure(fx, layer_m, 1)
  S_mix = 0.5*(S_odd(1) + S_odd(2))
  call check(error, local_drho(fx, EOS, 0.0, S_odd(1), 2.0, S_odd(2), 1.0, S_mix, p_int) < 0.0, &
             more="the odd columns are unstable at the mean properties")
  call check(error, local_drho(fx, EOS, 0.0, S_odd(1), 2.0, S_odd(2), 0.0, S_odd(1), p_int) > 0.0, &
             more="the odd columns would be stable with the properties of the layer above")
  call check(error, local_drho(fx, EOS, 0.0, S_even(1), 2.0, S_even(2), 1.0, 0.5*(S_even(1) + S_even(2)), &
                               p_int) > 0.0, &
             more="the even columns are stable at the mean properties")
  call check(error, local_drho(fx, EOS, 0.0, S_even(1), 2.0, S_even(2), 2.0, S_even(2), p_int) < 0.0, &
             more="the even columns would be unstable with the properties of the layer below")

  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    if (mod(i-fx%G%isc, 2) == 1) then
      call check_column(error, fx, T_adj, S_adj, i, j, T_col, S_even, "an even column is unchanged")
    else
      call check_column(error, fx, T_adj, S_adj, i, j, [1.0, 1.0, T_col(3:5)], [S_mix, S_mix, S_odd(3:5)], &
                        "the top two layers of an odd column mix")
    endif
  enddo ; enddo
  call check_conservative(error, fx, h, tv, T_adj, S_adj)
  call clean_up(tv)
  call test_fixture_end(fx)
end subroutine test_interface_mean

!> Warm, salty water at 20 degC and 37.4 ppt in the top layer lies over cold, fresher water at 0 degC and 34 ppt.
!! Mixtures of the two waters lie on the line with dS/dT = 0.17 ppt degC-1, so the interface is unstable where
!! -dRho_dT / dRho_dS < 0.17 ppt degC-1 (cabbeling).  Without smoothing the derivatives at the interface are those at
!! the mean of the two layers, 10 degC, where it is stable, so the column is unchanged.  With a very large smoothing
!! diffusivity the smoothed profiles are uniform at the column mean of 4 degC and 34.68 ppt, where every interface is
!! unstable, so the column mixes to that mean.
subroutine test_smoothing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), T_adj(:,:,:), S_adj(:,:,:) ! Thicknesses [H], and the adjusted temperature [C]
                         ! and salinity [S]
  real, pointer :: p_surf(:,:) => NULL() ! No surface pressure [R L2 T-2 ~> Pa]
  real, parameter :: Tcol(5) = [20.0, 0.0, 0.0, 0.0, 0.0]     ! Temperatures [degC]
  real, parameter :: Scol(5) = [37.4, 34.0, 34.0, 34.0, 34.0] ! Salinities [ppt]
  real :: Kddt ! A smoothing diffusivity times a time step [H Z ~> m2 or kg m-1]
  real :: p_bot  ! The pressure at the bottom of the column [Pa]
  integer :: i, j

  call test_fixture_init(fx, "fc_smoothing", wright_lines)
  call set_up(fx, EOS, h, tv, T_adj, S_adj, Tcol, Scol)
  p_bot = layer_pressure(fx, layer_m, 5)
  call check(error, local_drho(fx, EOS, 20.0, 37.4, 0.0, 34.0, 10.0, 35.7, 0.0) > 0.0, &
             more="the interface is stable with the unsmoothed derivatives at the surface")
  call check(error, local_drho(fx, EOS, 20.0, 37.4, 0.0, 34.0, 10.0, 35.7, p_bot) > 0.0, &
             more="the interface is stable with the unsmoothed derivatives at the bottom")
  call check(error, local_drho(fx, EOS, 20.0, 37.4, 0.0, 34.0, 4.0, 34.68, p_bot) < 0.0, &
             more="the interface is unstable with the derivatives of the mean water")

  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_column(error, fx, T_adj, S_adj, i, j, Tcol, Scol, "the column is stable without smoothing")
  enddo ; enddo

  Kddt = 1.0e8 * (fx%GV%m_to_H * fx%US%m_to_Z)
  call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, Kddt, 0)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_column(error, fx, T_adj, S_adj, i, j, spread(4.0, 1, 5), spread(34.68, 1, 5), &
                      "the column mixes completely with a large smoothing")
  enddo ; enddo
  call check_conservative(error, fx, h, tv, T_adj, S_adj)
  call clean_up(tv)
  call test_fixture_end(fx)
end subroutine test_smoothing

! ----------------------------------------------------------------------------------------------------------------
!  A family of profiles
! ----------------------------------------------------------------------------------------------------------------

!> Every column of a family of profiles, with three temperatures (8, 11 and 14 degC) and two salinities (35 and
!! 35.37 ppt) for each of the five layers, is made statically stable without changing its heat or salt, and matches
!! a plain convective adjustment.  The steps of temperature and salinity are chosen so that no blocks of different
!! water in the plain adjustment have exactly the same density, as roundoff would decide whether such blocks mix.
!! A column with such blocks would only be checked for stability and conservation, and there are none.  The family
!! is run with unequal thicknesses that are rotated from column to column, and with two sets of thicknesses with
!! vanished layers, which are common in ALE runs.  Each call adjusts a different profile in every column of the
!! computational domain.  The family contains columns in which the upward pass over the interfaces finds unstable
!! interfaces that the downward pass did not, and columns that end on either pass.
subroutine test_sweep(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(EOS_type), target :: EOS ! The equation of state
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real, allocatable :: h(:,:,:), T_adj(:,:,:), S_adj(:,:,:) ! Thicknesses [H], and the adjusted temperature [C]
                         ! and salinity [S]
  real, pointer :: p_surf(:,:) => NULL() ! No surface pressure [R L2 T-2 ~> Pa]
  real, parameter :: h_sets(5,3) = reshape([10.0, 30.0, 15.0, 40.0, 25.0, 20.0, 0.0, 20.0, 0.0, 20.0, &
                                            0.0, 0.0, 20.0, 20.0, 0.0], [5,3]) ! Sets of thicknesses [m]
  real :: Tcol(5), Scol(5), hcol(5) ! The temperatures [degC], salinities [ppt] and thicknesses [m] of a column
  real :: T_ref(5), S_ref(5) ! The temperatures [degC] and salinities [ppt] of the plain adjustment
  logical :: neutral ! True if the plain adjustment has blocks with the same density
  character(len=40) :: counts ! The number of columns, for a message
  integer :: n, n_prof, n_set, i, j, k
  integer :: n_bad, n_wrong, n_tie, n_cols ! The numbers of columns that are unstable or not conservative, that
                         ! differ from the plain adjustment, that have neutral blocks, and that are checked

  call test_fixture_init(fx, "fc_sweep", eos_lines)
  call set_up(fx, EOS, h, tv, T_adj, S_adj, [8.0, 8.0, 8.0, 8.0, 8.0], [35.0, 35.0, 35.0, 35.0, 35.0])
  n_prof = 3**5 * 2**5
  n_bad = 0 ; n_wrong = 0 ; n_tie = 0 ; n_cols = 0
  do n_set=1,3
    n = 0
    do while (n < n_prof)
      do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
        call family_profile(mod(n, n_prof), Tcol, Scol)
        hcol(:) = h_sets(:,n_set)
        if (n_set == 1) hcol(:) = cshift(hcol, mod(n, 5))
        call set_column(fx, h, tv, i, j, Tcol, Scol, hcol)
        n = n + 1
      enddo ; enddo
      call full_convection(fx%G, fx%GV, fx%US, h, tv, T_adj, S_adj, p_surf, 0.0, 0)
      do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
        n_cols = n_cols + 1
        if (column_is_bad(fx, h, tv, T_adj, S_adj, i, j)) n_bad = n_bad + 1
        call plain_adjustment(h(i,j,:), tv%T(i,j,:)*fx%US%C_to_degC, tv%S(i,j,:)*fx%US%S_to_ppt, &
                              T_ref, S_ref, neutral)
        if (neutral) then
          n_tie = n_tie + 1
        else
          do k=1,5 ; if (h(i,j,k) > 0.0) then
            if ((abs(T_adj(i,j,k)*fx%US%C_to_degC - T_ref(k)) > 1.0e-9) .or. &
                (abs(S_adj(i,j,k)*fx%US%S_to_ppt - S_ref(k)) > 1.0e-9)) then
              n_wrong = n_wrong + 1 ; exit
            endif
          endif ; enddo
        endif
      enddo ; enddo
    enddo
  enddo
  call check(error, n_bad, 0, more="no column of the family is unstable or fails to conserve its heat and salt")
  call check(error, n_wrong, 0, more="every column without neutral blocks matches the plain convective adjustment")
  write(counts, '(a,i0,a)') " (", n_cols, " columns)"
  call check(error, n_tie, 0, more="no column has neutral blocks of different water, so every column is compared "//&
             "with the plain adjustment"//trim(counts))
  call clean_up(tv)
  call test_fixture_end(fx)
end subroutine test_sweep

!> The temperatures and salinities of profile n of the family of test_sweep, with three temperatures and two
!! salinities for each layer
subroutine family_profile(n, Tcol, Scol)
  integer, intent(in)  :: n       !< The number of the profile, from 0 to 3**5 * 2**5 - 1
  real,    intent(out) :: Tcol(5) !< The temperatures of the layers [degC]
  real,    intent(out) :: Scol(5) !< The salinities of the layers [ppt]
  ! Local variables
  integer :: n_T, n_S, k

  n_T = n / 2**5 ; n_S = mod(n, 2**5)
  do k=1,5
    Tcol(k) = 8.0 + 3.0 * real(mod(n_T, 3)) ; n_T = n_T / 3
    Scol(k) = 35.0 + 0.37 * real(iand(ishft(n_S, -(k-1)), 1))
  enddo
end subroutine family_profile

!> A plain convective adjustment of a column with the linear equation of state: going down the column, each layer
!! with mass is added as a new block, and while the block above the newest block is denser than it, the two are
!! merged into a block with their mass-weighted mean temperature and salinity.  Layers without mass are not part
!! of any block, and their adjusted values are not set.
subroutine plain_adjustment(h, T, S, T_adj, S_adj, neutral)
  real,    intent(in)  :: h(:)  !< The layer thicknesses, in any units of mass per unit area [a]
  real,    intent(in)  :: T(:)  !< The temperatures [degC]
  real,    intent(in)  :: S(:)  !< The salinities [ppt]
  real,    intent(out) :: T_adj(:) !< The adjusted temperatures [degC]
  real,    intent(out) :: S_adj(:) !< The adjusted salinities [ppt]
  logical, intent(out) :: neutral  !< True if two adjacent blocks of different water have the same density to
                                   !! within 1e-9 kg m-3
  ! Local variables
  real :: m(size(h)), mT(size(h)), mS(size(h)) ! The mass [a], heat [a degC] and salt [a ppt] of the blocks
  integer :: first(size(h)) ! The first layer of each block
  integer :: nb, k, b ! The number of blocks, a layer and a block

  nb = 0
  do k=1,size(h)
    if (h(k) <= 0.0) cycle
    nb = nb + 1 ; m(nb) = h(k) ; mT(nb) = h(k)*T(k) ; mS(nb) = h(k)*S(k) ; first(nb) = k
    do while (nb > 1)
      if (rho_lin(mT(nb-1)/m(nb-1), mS(nb-1)/m(nb-1)) <= rho_lin(mT(nb)/m(nb), mS(nb)/m(nb))) exit
      m(nb-1) = m(nb-1) + m(nb) ; mT(nb-1) = mT(nb-1) + mT(nb) ; mS(nb-1) = mS(nb-1) + mS(nb) ; nb = nb - 1
    enddo
  enddo
  ! Adjacent blocks of the same water give the same result whether they mix or not, so they are not counted.
  neutral = .false.
  do b=2,nb
    if (abs(rho_lin(mT(b-1)/m(b-1), mS(b-1)/m(b-1)) - rho_lin(mT(b)/m(b), mS(b)/m(b))) < 1.0e-9) then
      if (abs(mT(b-1)/m(b-1) - mT(b)/m(b)) + abs(mS(b-1)/m(b-1) - mS(b)/m(b)) > 1.0e-9) neutral = .true.
    endif
  enddo
  T_adj(:) = 0.0 ; S_adj(:) = 0.0
  do b=1,nb
    do k=first(b),size(h)
      if (b < nb) then ; if (k >= first(b+1)) exit ; endif
      T_adj(k) = mT(b) / m(b) ; S_adj(k) = mS(b) / m(b)
    enddo
  enddo
end subroutine plain_adjustment

!> The density of the linear equation of state, less 1000 kg m-3 [kg m-3]
real function rho_lin(T, S)
  real, intent(in) :: T !< The temperature [degC]
  real, intent(in) :: S !< The salinity [ppt]

  rho_lin = -0.2*T + 0.8*S
end function rho_lin

!> True if the adjusted state of a column is not statically stable, or its heat or salt differ from those of the
!! initial state
logical function column_is_bad(fx, h, tv, T_adj, S_adj, i, j)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: h(fx%G%isd:,fx%G%jsd:,:) !< The layer thicknesses [H ~> m or kg m-2]
  type(thermo_var_ptrs),   intent(in) :: tv !< The initial thermodynamic state
  real,                    intent(in) :: T_adj(fx%G%isd:,fx%G%jsd:,:) !< The adjusted temperatures [C ~> degC]
  real,                    intent(in) :: S_adj(fx%G%isd:,fx%G%jsd:,:) !< The adjusted salinities [S ~> ppt]
  integer,                 intent(in) :: i  !< The i-index of the column
  integer,                 intent(in) :: j  !< The j-index of the column
  ! Local variables
  real :: drho ! The density change across an interface [kg m-3]
  integer :: k

  column_is_bad = abs(sum(h(i,j,:) * (T_adj(i,j,:) - tv%T(i,j,:)))) > 1.0e-11 * sum(h(i,j,:) * abs(tv%T(i,j,:)))
  if (abs(sum(h(i,j,:) * (S_adj(i,j,:) - tv%S(i,j,:)))) > 1.0e-11 * sum(h(i,j,:) * abs(tv%S(i,j,:)))) &
    column_is_bad = .true.
  do k=2,fx%GV%ke
    drho = -0.2 * (T_adj(i,j,k) - T_adj(i,j,k-1)) * fx%US%C_to_degC + &
            0.8 * (S_adj(i,j,k) - S_adj(i,j,k-1)) * fx%US%S_to_ppt
    if (drho < -1.0e-9) column_is_bad = .true.
  enddo
end function column_is_bad

end module MOM_full_convection_tests
