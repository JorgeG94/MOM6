! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the seawater freezing point expressions in MOM_TFreeze and their use via calculate_TFreeze
!! in MOM_EOS.
!!
!! The linear expression is checked against exact values, the Millero (1978) expression against the
!! published check values and an independent evaluation of its terms, and the TEOS-10 expressions
!! against the Gibbs SeaWater (GSW) library and its documented polynomial fit accuracy.  Properties
!! that every form must satisfy (monotonicity, consistency of the scalar and array interfaces, and
!! leaving elements outside of the requested index range alone) are checked for all four forms, and the
!! dimensional rescaling and the salinity and temperature conversions in calculate_TFreeze are checked
!! with the options that EOS_set_test_options provides.  The defaults that EOS_init sets for these
!! conversions are checked through a parameter file by the tests that collect_init_tests gives, which need
!! the infrastructure of the test fixture and so have a driver of their own.
!!
!! Known bugs, shown by deliberately failing checks:
!!  - bug #198: with conservative temperature and absolute salinity, calculate_TFreeze_array and
!!    calculate_TFreeze_1d convert the whole array from potential to conservative temperature, including the
!!    elements outside of the requested index range.
!!  - bug #199: calculate_TFreeze_teos10 skips salinities below -1e-10 as missing values, but passes
!!    salinities between -1e-10 and 0 to the GSW library, which gives NaN for any negative salinity.
!!
!! A further problem that is documented but not checked, because its effect is not deterministic: the scalar
!! form of calculate_TFreeze_teos10 returns an uninitialized value when the salinity is a missing value, as
!! the array form that it calls leaves its local result unset (bug #200, see test_teos10_missing).
module MOM_TFreeze_tests

use MOM_EOS, only : EOS_type, EOS_init, EOS_manual_init, EOS_set_test_options, calculate_TFreeze
use MOM_EOS, only : TFREEZE_LINEAR, TFREEZE_MILLERO, TFREEZE_TEOS10, TFREEZE_TEOSPOLY
use MOM_TFreeze, only : calculate_TFreeze_linear, calculate_TFreeze_Millero
use MOM_TFreeze, only : calculate_TFreeze_teos10, calculate_TFreeze_TEOS_poly
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use gsw_mod_toolbox, only : gsw_ct_freezing_exact, gsw_ct_freezing_poly, gsw_t_freezing_exact
use gsw_mod_toolbox, only : gsw_pt_from_t, gsw_sr_from_sp, gsw_sp_from_sr, gsw_ct_from_pt
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, check_real, check_real_array

implicit none ; private

public :: collect_tests, collect_init_tests

integer, parameter :: nS = 8 !< The number of salinities in the test grid [nondim]
integer, parameter :: nP = 6 !< The number of pressures in the test grid [nondim]
integer, parameter :: nG = nS*nP !< The number of points in the test grid [nondim]
!> The salinities of the test grid, which span the range of open-ocean and sea-ice-affected seawater [ppt]
real, parameter :: S_vals(nS) = (/ 0.0, 2.5, 10.0, 20.0, 30.0, 35.0, 38.0, 40.0 /)
!> The pressures of the test grid, which span the sea surface to 10000 dbar [Pa]
real, parameter :: p_vals(nP) = (/ 0.0, 1.0e6, 5.0e6, 2.0e7, 5.0e7, 1.0e8 /)

real, parameter :: lin_T0 = 0.0125  !< The freezing point at S=0 and p=0 used for the linear expression [degC]
real, parameter :: lin_dS = -0.0575 !< The salinity derivative used for the linear expression [degC ppt-1]
real, parameter :: lin_dp = -7.5e-8 !< The pressure derivative used for the linear expression [degC Pa-1]
real, parameter :: sentinel = -777.0 !< A value that marks elements that must not be modified [degC]

!> The names of the freezing point expressions, in the order of form_ids
character(len=10), parameter :: form_names(4) = (/ "LINEAR    ", "MILLERO_78", "TEOS10    ", "TEOS_POLY " /)

contains

!> Collect the freezing point tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("linear: exact values from the coefficients", test_linear_exact), &
    new_unittest("linear: increments are exactly the coefficients", test_linear_increments), &
    new_unittest("Millero: published check values", test_millero_published), &
    new_unittest("Millero: independent evaluation of the terms and the pressure term", test_millero_terms), &
    new_unittest("Millero: potential temperature pressure term against GSW", test_millero_potential_vs_gsw), &
    new_unittest("TEOS10: agrees with GSW conservative temperature freezing point", test_teos10_vs_gsw), &
    new_unittest("TEOS10: negative salinity is skipped as a missing value", test_teos10_missing), &
    new_unittest("TEOS10: a tiny negative salinity gives a finite freezing point (bug #199)", &
                 test_teos10_tiny_negative), &
    new_unittest("TEOS_POLY: agrees with the GSW polynomial", test_poly_vs_gsw_poly), &
    new_unittest("TEOS_POLY: within the documented fit error of TEOS10", test_poly_fit_accuracy), &
    new_unittest("all forms: freezing point at S=0 and p=0", test_zero_point), &
    new_unittest("all forms: freezing point decreases with salinity and pressure", test_monotonic), &
    new_unittest("all forms: scalar and array interfaces agree and respect the index range", test_interfaces), &
    new_unittest("calculate_TFreeze: scalar, 1-d and array interfaces agree with the forms", test_eos_interfaces), &
    new_unittest("calculate_TFreeze: elements outside the index range are not modified (bug #198)", &
                 test_eos_range), &
    new_unittest("calculate_TFreeze: dimensional rescaling", test_eos_rescaling), &
    new_unittest("calculate_TFreeze: conservative temperature and absolute salinity", test_eos_conT_absS), &
    new_unittest("calculate_TFreeze: salinity and temperature conversion flags", test_eos_conversion_flags) ]
end subroutine collect_tests

!> Collect the tests of the freezing point settings of EOS_init, which read a parameter file through the
!! test fixture, so the driver that runs them starts the infrastructure.
subroutine collect_init_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("EOS_init: LINEAR and MILLERO_78 default to practical salinity and potential temperature", &
                 test_init_defaults_prac_pot), &
    new_unittest("EOS_init: TEOS10 and TEOS_POLY default to absolute salinity and conservative temperature", &
                 test_init_defaults_abs_con), &
    new_unittest("EOS_init: TFREEZE_S_IS_PRACS and TFREEZE_T_IS_POTT override the defaults", &
                 test_init_override), &
    new_unittest("EOS_init: without conservative temperature and absolute salinity there is no conversion", &
                 test_init_no_conT_absS) ]
end subroutine collect_init_tests

!> Fill the salinities and pressures of the test grid, with salinity varying fastest.
subroutine fill_grid(S, p)
  real, intent(out) :: S(nG) !< Salinities [ppt]
  real, intent(out) :: p(nG) !< Pressures [Pa]

  integer :: i, k ! Indices of the salinity and pressure
  do k=1,nP ; do i=1,nS
    S(i + (k-1)*nS) = S_vals(i)
    p(i + (k-1)*nS) = p_vals(k)
  enddo ; enddo
end subroutine fill_grid

!> Return the label for a check at a given point.
function pt_label(name, what, S, p) result(label)
  character(len=*), intent(in) :: name !< The name of the freezing point expression
  character(len=*), intent(in) :: what !< The quantity being checked
  real,             intent(in) :: S    !< Salinity [ppt]
  real,             intent(in) :: p    !< Pressure [Pa]
  character(len=:), allocatable :: label !< The label

  character(len=120) :: buf ! A buffer for the formatted label
  write(buf, '(a," ",a," at S=",f7.3,", p=",es10.3)') trim(name), what, S, p
  label = trim(buf)
end function pt_label

!> Calculate the freezing point of one of the four forms for a range of an array.
subroutine tf_array(form, S, p, T, start, npts)
  integer,            intent(in)    :: form  !< The enumerated form of the freezing point expression
  real, dimension(:), intent(in)    :: S     !< Salinity [ppt]
  real, dimension(:), intent(in)    :: p     !< Pressure [Pa]
  real, dimension(:), intent(inout) :: T     !< The freezing point [degC]
  integer,            intent(in)    :: start !< The first index to work on
  integer,            intent(in)    :: npts  !< The number of values to calculate

  select case (form)
    case (TFREEZE_LINEAR) ; call calculate_TFreeze_linear(S, p, T, start, npts, lin_T0, lin_dS, lin_dp)
    case (TFREEZE_MILLERO) ; call calculate_TFreeze_Millero(S, p, T, start, npts)
    case (TFREEZE_TEOS10) ; call calculate_TFreeze_teos10(S, p, T, start, npts)
    case (TFREEZE_TEOSPOLY) ; call calculate_TFreeze_TEOS_poly(S, p, T, start, npts)
  end select
end subroutine tf_array

!> Calculate the freezing point of one of the four forms for scalar arguments.
real function tf_scalar(form, S, p)
  integer, intent(in) :: form !< The enumerated form of the freezing point expression
  real,    intent(in) :: S    !< Salinity [ppt]
  real,    intent(in) :: p    !< Pressure [Pa]

  select case (form)
    case (TFREEZE_LINEAR) ; call calculate_TFreeze_linear(S, p, tf_scalar, lin_T0, lin_dS, lin_dp)
    case (TFREEZE_MILLERO) ; call calculate_TFreeze_Millero(S, p, tf_scalar)
    case (TFREEZE_TEOS10) ; call calculate_TFreeze_teos10(S, p, tf_scalar)
    case (TFREEZE_TEOSPOLY) ; call calculate_TFreeze_TEOS_poly(S, p, tf_scalar)
  end select
end function tf_scalar

!> Return the enumerated form of the freezing point expression with index n.
integer function form_id(n)
  integer, intent(in) :: n !< The index of the expression in form_names

  select case (n)
    case (1) ; form_id = TFREEZE_LINEAR
    case (2) ; form_id = TFREEZE_MILLERO
    case (3) ; form_id = TFREEZE_TEOS10
    case default ; form_id = TFREEZE_TEOSPOLY
  end select
end function form_id

!> Set up an equation of state structure with the given freezing point form.
subroutine init_EOS(EOS, form)
  type(EOS_type), intent(inout) :: EOS  !< The equation of state structure to set up
  integer,        intent(in)    :: form !< The enumerated form of the freezing point expression

  call EOS_manual_init(EOS, form_of_TFreeze=form, TFr_S0_P0=lin_T0, dTFr_dS=lin_dS, dTFr_dp=lin_dp)
end subroutine init_EOS

!> Return true if a freezing point expression takes practical salinity and gives potential temperature, which
!! is the default that EOS_init sets for the LINEAR and MILLERO_78 expressions, whereas the TEOS10 and
!! TEOS_POLY expressions take absolute salinity and give conservative temperature.
logical function prac_pot_default(form)
  integer, intent(in) :: form !< The enumerated form of the freezing point expression

  prac_pot_default = .not.((form == TFREEZE_TEOS10) .or. (form == TFREEZE_TEOSPOLY))
end function prac_pot_default

!> Set whether an equation of state structure uses conservative temperature and absolute salinity, with the
!! salinity and temperature conversion flags set to the defaults of EOS_init for the freezing point expression.
!! All three flags are set, as EOS_manual_init does not reset them.
subroutine set_conT_absS(EOS, form, use_conT_absS)
  type(EOS_type), intent(inout) :: EOS  !< The equation of state structure
  integer,        intent(in)    :: form !< The enumerated form of the freezing point expression
  logical,        intent(in)    :: use_conT_absS !< True to use conservative temperature and absolute salinity

  call EOS_set_test_options(EOS, use_conT_absS=use_conT_absS, TFreeze_S_is_pracS=prac_pot_default(form), &
                            TFreeze_T_is_potT=prac_pot_default(form))
end subroutine set_conT_absS

!> The freezing points that calculate_TFreeze should give, with the conversion flags set to the defaults of
!! EOS_init.  With conservative temperature and absolute salinity, the LINEAR and MILLERO_78 expressions are
!! evaluated with the practical salinity and their potential temperature is converted to conservative temperature,
!! while the TEOS10 and TEOS_POLY expressions are evaluated directly with the absolute salinity.
subroutine expected_TFreeze(form, S, p, use_conT_absS, T)
  integer,            intent(in)  :: form !< The enumerated form of the freezing point expression
  real, dimension(:), intent(in)  :: S    !< Salinity, absolute if use_conT_absS is true [ppt]
  real, dimension(:), intent(in)  :: p    !< Pressure [Pa]
  logical,            intent(in)  :: use_conT_absS !< True if conservative temperature and absolute salinity are used
  real, dimension(:), intent(out) :: T    !< The freezing point, conservative if use_conT_absS is true [degC]

  integer :: n

  if (use_conT_absS .and. prac_pot_default(form)) then
    do n=1,size(S)
      T(n) = gsw_ct_from_pt(S(n), tf_scalar(form, gsw_sp_from_sr(S(n)), p(n)))
    enddo
  else
    call tf_array(form, S, p, T, 1, size(S))
  endif
end subroutine expected_TFreeze

!> The linear expression gives exactly TFr_S0_P0 + dTFr_dS*S + dTFr_dp*p.
subroutine test_linear_exact(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: S(nG), p(nG) ! The salinity [ppt] and pressure [Pa] of the grid
  real :: T(nG)        ! The freezing point [degC]
  real :: Ts           ! The scalar freezing point [degC]
  ! The coefficients are exactly representable in decimal to a few ulp, so the sum of the three terms
  ! (each of magnitude up to ~10 degC) is exact to a few ulp of 10 degC.
  real, parameter :: tol = 8.0 * 10.0 * epsilon(1.0) ! The tolerance [degC]
  integer :: n

  call fill_grid(S, p)
  call calculate_TFreeze_linear(S, p, T, 1, nG, lin_T0, lin_dS, lin_dp)
  do n=1,nG
    call check_real(error, T(n), lin_T0 + (lin_dS*S(n) + lin_dp*p(n)), thr=tol, &
                    more=pt_label("LINEAR", "array", S(n), p(n)))
  enddo

  ! A hand-evaluated value: 0.0125 - 0.0575*30 - 7.5e-8*2e7 = 0.0125 - 1.725 - 1.5
  call calculate_TFreeze_linear(30.0, 2.0e7, Ts, lin_T0, lin_dS, lin_dp)
  call check_real(error, Ts, -3.2125, thr=tol, more="LINEAR scalar at S=30, p=2e7")

  ! At S=0 and p=0 the result is the constant term.
  call calculate_TFreeze_linear(0.0, 0.0, Ts, lin_T0, lin_dS, lin_dp)
  call check_real(error, Ts, lin_T0, thr=0.0, more="LINEAR scalar at S=0, p=0")
end subroutine test_linear_exact

!> A change of salinity or pressure changes the linear expression by exactly the coefficient times the change.
subroutine test_linear_increments(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: T0, T1 ! Freezing points [degC]
  ! The differences of values of magnitude up to ~5 degC are exact to a few ulp of 5 degC.
  real, parameter :: tol = 8.0 * 5.0 * epsilon(1.0) ! The tolerance [degC]
  integer :: i

  do i=1,nS-1
    call calculate_TFreeze_linear(S_vals(i), 1.0e7, T0, lin_T0, lin_dS, lin_dp)
    call calculate_TFreeze_linear(S_vals(i+1), 1.0e7, T1, lin_T0, lin_dS, lin_dp)
    call check_real(error, T1 - T0, lin_dS * (S_vals(i+1) - S_vals(i)), thr=tol, more="LINEAR salinity increment")
  enddo
  do i=1,nP-1
    call calculate_TFreeze_linear(20.0, p_vals(i), T0, lin_T0, lin_dS, lin_dp)
    call calculate_TFreeze_linear(20.0, p_vals(i+1), T1, lin_T0, lin_dS, lin_dp)
    call check_real(error, T1 - T0, lin_dp * (p_vals(i+1) - p_vals(i)), thr=tol, more="LINEAR pressure increment")
  enddo
end subroutine test_linear_increments

!> The Millero (1978) expression reproduces the published freezing point values.
!!
!! The values are from UNESCO (1983), "Algorithms for computation of fundamental properties of seawater"
!! (Fofonoff and Millard, UNESCO Tech. Pap. in Mar. Sci. 44), Eq. 29 and its check value: the freezing
!! temperature at S=40 and p=500 dbar is -2.588567 degC.  That formula has an in-situ pressure term of
!! -7.53e-8 Pa-1 whereas MOM_TFreeze uses -7.75e-8 Pa-1 to give a potential temperature, so the in-situ
!! check value is adjusted by (7.53 - 7.75)e-8 * p.  The freezing point at S=35 and p=0 is -1.922 degC.
subroutine test_millero_published(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: T ! The freezing point [degC]
  ! The published values are given to 1e-6 degC (the UNESCO value) and to 1e-3 degC (-1.922), and the
  ! UNESCO value was computed from the same coefficients, so the first is checked to its last digit (it is
  ! 4.7e-7 different from the value evaluated here) and the second to its rounding of 5e-4.
  real, parameter :: tol_unesco = 1.0e-6 ! The tolerance for the UNESCO check value [degC]
  real, parameter :: tol_round3 = 5.0e-4 ! The tolerance for the 3 digit check value [degC]

  call calculate_TFreeze_Millero(40.0, 5.0e6, T)
  call check_real(error, T, -2.588567 + (7.53e-8 - 7.75e-8)*5.0e6, thr=tol_unesco, &
                  more="MILLERO_78 at S=40, p=500 dbar (UNESCO check value, adjusted to potential temperature)")

  call calculate_TFreeze_Millero(35.0, 0.0, T)
  call check_real(error, T, -1.922, thr=tol_round3, more="MILLERO_78 at S=35, p=0 (published -1.922)")
end subroutine test_millero_published

!> The Millero expression equals its terms evaluated with powers instead of a Horner form, and its pressure
!! dependence is exactly linear.
subroutine test_millero_terms(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: S(nG), p(nG) ! The salinity [ppt] and pressure [Pa] of the grid
  real :: T(nG), T0(nG) ! The freezing point at the grid pressure and at p=0 [degC]
  real :: Ts ! The scalar freezing point [degC]
  real :: expected ! The expected freezing point [degC]
  ! The terms have magnitude up to ~10 degC, and the two evaluations differ in order of operations, so the
  ! difference is bounded by a few tens of ulp of 10 degC.
  real, parameter :: tol = 64.0 * 10.0 * epsilon(1.0) ! The tolerance [degC]
  integer :: n

  call fill_grid(S, p)
  call calculate_TFreeze_Millero(S, p, T, 1, nG)
  call calculate_TFreeze_Millero(S, 0.0*p, T0, 1, nG)
  do n=1,nG
    expected = (-0.0575 * S(n) + 1.710523e-3 * S(n)**1.5) - 2.154996e-4 * S(n)**2 - 7.75e-8 * p(n)
    call check_real(error, T(n), expected, thr=tol, more=pt_label("MILLERO_78", "terms", S(n), p(n)))
    ! The change due to pressure is exactly the pressure coefficient times the pressure.
    call check_real(error, T(n) - T0(n), -7.75e-8 * p(n), thr=tol, &
                    more=pt_label("MILLERO_78", "pressure term", S(n), p(n)))
  enddo

  ! The S**1.5 term is evaluated as S*sqrt(max(S, 0)), so it is zero for negative salinities, which give a finite
  ! value: S*(cS1 + cS2*S).
  call calculate_TFreeze_Millero(-1.0, 0.0, Ts)
  call check_real(error, Ts, -1.0 * (-0.0575 - 2.154996e-4 * (-1.0)), thr=tol, more="MILLERO_78 at S=-1, p=0")
end subroutine test_millero_terms

!> The potential temperature pressure coefficient of the Millero expression is correct at 35 PSU and 500 dbar.
!!
!! The documentation of calculate_TFreeze_Millero states that the pressure coefficient is correct for potential
!! temperature at the freezing point at 35 PSU and 5e6 Pa.  Here the potential temperature at the freezing
!! point is found from the GSW library (the exact in-situ freezing temperature of seawater with the absolute
!! salinity of 35 PSU, converted to potential temperature).
subroutine test_millero_potential_vs_gsw(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: SA ! The absolute salinity of 35 PSU [g kg-1]
  real :: t_fr ! The in-situ freezing temperature [degC]
  real :: pt_fr ! The potential temperature at the freezing point [degC]
  real :: T ! The Millero freezing point [degC]
  ! The Millero (1978) fit and the TEOS-10 Gibbs function differ by a few mK.  At this point the GSW
  ! potential temperature of the freezing point minus its in-situ temperature is -9.75e-3 degC, and the
  ! Millero value minus the GSW potential temperature is -2.81e-3 degC, so the tolerance of 3 mK has a
  ! margin of only 0.19 mK.  The in-situ coefficient of 7.53e-8 Pa-1 would raise the Millero value by
  ! 1.1e-2 degC (11 mK), to 8.2 mK above the GSW value, and omitting the pressure term altogether would
  ! put it 0.38 degC above, so either would fail this check.
  real, parameter :: tol = 3.0e-3 ! The tolerance [degC]

  SA = gsw_sr_from_sp(35.0)
  t_fr = gsw_t_freezing_exact(SA, 500.0, 0.0)
  pt_fr = gsw_pt_from_t(SA, t_fr, 500.0, 0.0)
  call calculate_TFreeze_Millero(35.0, 5.0e6, T)
  call check_real(error, T, pt_fr, thr=tol, more="MILLERO_78 against GSW potential temperature at S=35, p=500 dbar")
end subroutine test_millero_potential_vs_gsw

!> The TEOS10 expression is the conservative temperature of the exact GSW freezing point.
!!
!! gsw_ct_freezing_exact is itself gsw_ct_from_t of gsw_t_freezing_exact (the in-situ freezing temperature,
!! from a fixed number of modified Newton-Raphson steps that start from the GSW polynomial), and gsw_ct_from_t
!! converts the in-situ temperature to potential temperature with gsw_pt0_from_t and that to conservative
!! temperature with gsw_ct_from_pt.  So, beyond the direct comparison, it is checked that the result is the
!! conservative rather than the potential temperature of the in-situ freezing point, and that it is recovered
!! from the potential temperature that gsw_pt_from_t gives, which is a separate iterative calculation.
subroutine test_teos10_vs_gsw(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: S(nG), p(nG) ! The salinity [ppt] and pressure [Pa] of the grid
  real :: T(nG) ! The freezing point [degC]
  real :: Ts ! The scalar freezing point [degC]
  real :: t_fr ! The in-situ freezing temperature [degC]
  real :: pt_fr ! The potential temperature referenced to the surface at the freezing point [degC]
  ! The routine and the direct GSW call evaluate the same function of the same arguments.
  real, parameter :: tol_same = 1.0e-13 ! The tolerance for the same function [degC]
  ! The potential temperatures from gsw_pt_from_t and gsw_pt0_from_t are each found by two modified Newton-Raphson
  ! steps.  They are observed to give identical conservative temperatures on this grid, and the tolerance
  ! allows for roundoff differences.
  real, parameter :: tol_path = 1.0e-12 ! The tolerance for the two paths to the conservative temperature [degC]
  ! On the grid, the conservative temperature of the freezing point differs from its potential temperature by
  ! between 4.8e-4 degC (at S=38, 500 dbar) and 0.52 degC (at S=0, 10000 dbar).
  real, parameter :: min_ct_pt_diff = 1.0e-4 ! The smallest difference that is expected [degC]
  integer :: n

  call fill_grid(S, p)
  call calculate_TFreeze_teos10(S, p, T, 1, nG)
  do n=1,nG
    call check_real(error, T(n), gsw_ct_freezing_exact(S(n), p(n)*1.0e-4, 0.0), thr=tol_same, &
                    more=pt_label("TEOS10", "against gsw_ct_freezing_exact", S(n), p(n)))
    t_fr = gsw_t_freezing_exact(S(n), p(n)*1.0e-4, 0.0)
    pt_fr = gsw_pt_from_t(S(n), t_fr, p(n)*1.0e-4, 0.0)
    call check(error, abs(T(n) - pt_fr) > min_ct_pt_diff, &
               more=pt_label("TEOS10", "is the potential instead of the conservative temperature", S(n), p(n)))
    call check_real(error, T(n), gsw_ct_from_pt(S(n), pt_fr), thr=tol_path, &
                    more=pt_label("TEOS10", "against gsw_ct_from_pt of the potential freezing point", S(n), p(n)))
  enddo

  ! The scalar form with a hand-picked point: absolute salinity of 35 g kg-1 at 1000 dbar.
  call calculate_TFreeze_teos10(35.0, 1.0e7, Ts)
  call check_real(error, Ts, gsw_ct_freezing_exact(35.0, 1000.0, 0.0), thr=tol_same, &
                  more="TEOS10 scalar at S=35, p=1000 dbar")
end subroutine test_teos10_vs_gsw

!> A negative salinity below -1e-10 is treated as a missing value by the array form, which leaves the output
!! unchanged.  The threshold lets negative salinities between -1e-10 and 0 through to the GSW library, which
!! gives NaN for them (bug #199, see test_teos10_tiny_negative).
!!
!! The scalar form is not checked with a missing value: it copies the result of the array form for a local
!! array of one element, which the array form does not set for a missing value, so the scalar form returns an
!! uninitialized value (valgrind reports "Conditional jump or move depends on uninitialised value(s)" where the
!! result is used, with the value created by a stack allocation in calculate_TFreeze_teos10_scalar).  That
!! value is whatever is on the stack, so no check of it would fail reliably (bug #200).
subroutine test_teos10_missing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: S(3), p(3), T(3) ! The salinity [ppt], pressure [Pa] and freezing point [degC]

  S = (/ 35.0, -1.0, 0.0 /) ; p = (/ 1.0e6, 1.0e6, 1.0e6 /) ; T = sentinel
  call calculate_TFreeze_teos10(S, p, T, 1, 3)
  call check_real(error, T(2), sentinel, thr=0.0, more="TEOS10 freezing point at S=-1 should be unchanged")
  call check_real(error, T(1), gsw_ct_freezing_exact(35.0, 100.0, 0.0), thr=1.0e-13, &
                  more="TEOS10 at S=35 beside a missing value")
  call check_real(error, T(3), gsw_ct_freezing_exact(0.0, 100.0, 0.0), thr=1.0e-13, &
                  more="TEOS10 at S=0 beside a missing value")
end subroutine test_teos10_missing

!> A negative salinity between -1e-10 and 0 is not treated as a missing value by calculate_TFreeze_teos10, so
!! it should give a finite freezing point, but it is passed to gsw_ct_freezing_exact, which gives NaN for any
!! negative salinity (bug #199).
!!
!! Such a salinity is zero to within roundoff, so the expected value is the freezing point at S=0.  The
!! freezing point changes with salinity by ~-0.06 degC ppt-1 near S=0, so a salinity of -5e-11 ppt changes it
!! by only ~3e-12 degC, and 1e-10 degC is a generous tolerance for whether a fix evaluates the expression at
!! S=0 or extrapolates it to the negative salinity.  The TEOS_POLY expression does the latter, evaluating its
!! square root term with max(S, 0), and is checked in the same way.
subroutine test_teos10_tiny_negative(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: S(2), p(2), T(2) ! The salinity [ppt], pressure [Pa] and freezing point [degC]
  real :: Ts ! The scalar freezing point [degC]
  real :: T_S0 ! The freezing point at S=0 [degC]
  real, parameter :: S_tiny = -5.0e-11 ! A negative salinity above the missing value threshold [ppt]
  real, parameter :: tol = 1.0e-10 ! The tolerance [degC]

  call calculate_TFreeze_TEOS_poly(S_tiny, 1.0e6, Ts)
  call calculate_TFreeze_TEOS_poly(0.0, 1.0e6, T_S0)
  call check_real(error, Ts, T_S0, thr=tol, more="TEOS_POLY at S=-5e-11 against S=0, p=100 dbar")

  T_S0 = gsw_ct_freezing_exact(0.0, 100.0, 0.0)
  S = (/ S_tiny, 0.0 /) ; p = (/ 1.0e6, 1.0e6 /) ; T = sentinel
  call calculate_TFreeze_teos10(S, p, T, 1, 2)
  call check_real(error, T(1), T_S0, thr=tol, &
                  more="TEOS10 array at S=-5e-11, p=100 dbar, against S=0 (NaN from GSW, bug #199)")
  call check_real(error, T(2), T_S0, thr=1.0e-13, more="TEOS10 array at S=0, p=100 dbar")
  call calculate_TFreeze_teos10(S_tiny, 1.0e6, Ts)
  call check_real(error, Ts, T_S0, thr=tol, &
                  more="TEOS10 scalar at S=-5e-11, p=100 dbar, against S=0 (NaN from GSW, bug #199)")
end subroutine test_teos10_tiny_negative

!> The TEOS_POLY expression is a rescaled and refactored version of the GSW polynomial.
subroutine test_poly_vs_gsw_poly(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: S(nG), p(nG) ! The salinity [ppt] and pressure [Pa] of the grid
  real :: T(nG) ! The freezing point [degC]
  ! The polynomials have the same coefficients (to within the rounding of the rescaled constants) but
  ! different groupings, with terms of magnitude up to ~10 degC, so they agree to a few hundred ulp.
  real, parameter :: tol = 500.0 * 10.0 * epsilon(1.0) ! The tolerance [degC]
  integer :: n

  call fill_grid(S, p)
  call calculate_TFreeze_TEOS_poly(S, p, T, 1, nG)
  do n=1,nG
    call check_real(error, T(n), gsw_ct_freezing_poly(S(n), p(n)*1.0e-4, 0.0), thr=tol, &
                    more=pt_label("TEOS_POLY", "against gsw_ct_freezing_poly", S(n), p(n)))
  enddo
end subroutine test_poly_vs_gsw_poly

!> The polynomial fit differs from the exact TEOS-10 freezing point by no more than its documented error.
!!
!! The header of gsw_ct_freezing_poly states that the error of the fit ranges between -5e-4 K and 6e-4 K
!! when compared with the conservative temperature of the exact freezing temperature (McDougall et al.,
!! 2014, Ocean Sci. 10, and the TEOS-10 GSW manual).  At the greatest pressure of the grid (10000 dbar),
!! the fit is observed to differ from the exact value by up to -5.9e-4 K (at S=2.5), slightly outside the
!! documented range, so there only a looser bound of 1e-3 K is checked.
subroutine test_poly_fit_accuracy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: S(nG), p(nG) ! The salinity [ppt] and pressure [Pa] of the grid
  real :: Tpoly(nG), Texact(nG) ! The freezing points of the two forms [degC]
  real :: diff ! The polynomial minus the exact freezing point [degC]
  ! The documented range of the fit error [degC] and a margin for the roundoff of both evaluations.
  real, parameter :: err_lo = -5.0e-4, err_hi = 6.0e-4, margin = 1.0e-9 ! [degC]
  real, parameter :: err_deep = 1.0e-3 ! The bound on the magnitude of the fit error at 10000 dbar [degC]
  integer :: n

  call fill_grid(S, p)
  call calculate_TFreeze_TEOS_poly(S, p, Tpoly, 1, nG)
  call calculate_TFreeze_teos10(S, p, Texact, 1, nG)
  do n=1,nG
    diff = Tpoly(n) - Texact(n)
    if (p(n) < 0.9e8) then
      call check(error, (diff >= err_lo - margin) .and. (diff <= err_hi + margin), &
                 more=pt_label("TEOS_POLY", "minus TEOS10 outside [-5e-4, 6e-4]", S(n), p(n)))
    else
      call check(error, abs(diff) <= err_deep, &
                 more=pt_label("TEOS_POLY", "minus TEOS10 greater than 1e-3", S(n), p(n)))
    endif
  enddo
end subroutine test_poly_fit_accuracy

!> The freezing points at S=0 and p=0.
subroutine test_zero_point(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: T ! The freezing point [degC]
  ! The freezing point of pure water at the sea surface is ~0 degC; for conservative temperature the
  ! value is ~0.018 degC, because the conservative temperature of pure water at 0 degC is ~0.018 degC.
  real, parameter :: TF00 = 0.017947064327968736 ! The constant term of the polynomial (c0 of GSW) [degC]

  T = tf_scalar(TFREEZE_LINEAR, 0.0, 0.0)
  call check_real(error, T, lin_T0, thr=0.0, more="LINEAR at S=0, p=0")

  T = tf_scalar(TFREEZE_MILLERO, 0.0, 0.0)
  call check_real(error, T, 0.0, thr=0.0, more="MILLERO_78 at S=0, p=0")

  T = tf_scalar(TFREEZE_TEOSPOLY, 0.0, 0.0)
  call check_real(error, T, TF00, thr=0.0, more="TEOS_POLY at S=0, p=0")

  T = tf_scalar(TFREEZE_TEOS10, 0.0, 0.0)
  call check_real(error, T, TF00, thr=6.0e-4 + 1.0e-9, more="TEOS10 at S=0, p=0 within the fit error of TEOS_POLY")
  call check_real(error, T, gsw_ct_freezing_exact(0.0, 0.0, 0.0), thr=1.0e-13, more="TEOS10 at S=0, p=0 against GSW")
end subroutine test_zero_point

!> Every form decreases with increasing salinity and with increasing pressure.
subroutine test_monotonic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: T(nG) ! The freezing point on the grid [degC]
  real :: S(nG), p(nG) ! The salinity [ppt] and pressure [Pa] of the grid
  integer :: f, i, k, n ! Indices of the form, salinity and pressure, and a grid point

  call fill_grid(S, p)
  do f=1,4
    call tf_array(form_id(f), S, p, T, 1, nG)
    do k=1,nP ; do i=1,nS-1
      n = i + (k-1)*nS
      call check(error, T(n+1) < T(n), more=pt_label(form_names(f), "does not decrease with salinity", S(n), p(n)))
    enddo ; enddo
    do k=1,nP-1 ; do i=1,nS
      n = i + (k-1)*nS
      call check(error, T(n+nS) < T(n), more=pt_label(form_names(f), "does not decrease with pressure", S(n), p(n)))
    enddo ; enddo
  enddo
end subroutine test_monotonic

!> For every form the scalar and array interfaces are bitwise identical, and the array interface only modifies
!! the elements of the index range.
subroutine test_interfaces(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  real :: S(nG), p(nG) ! The salinity [ppt] and pressure [Pa] of the grid
  real :: Tfull(nG), Tsub(nG) ! The freezing points for the full array and for a sub-range [degC]
  real :: expected(nG) ! The expected freezing points [degC]
  integer, parameter :: i0 = 10, np = 20 ! The start and the number of points in the sub-range [nondim]
  integer :: f, n

  call fill_grid(S, p)
  do f=1,4
    Tfull(:) = sentinel
    call tf_array(form_id(f), S, p, Tfull, 1, nG)
    do n=1,nG
      expected(n) = tf_scalar(form_id(f), S(n), p(n))
    enddo
    call check_real_array(error, Tfull, expected, thr=0.0, more=trim(form_names(f))//" array against scalar")

    Tsub(:) = sentinel
    call tf_array(form_id(f), S, p, Tsub, i0, np)
    expected(:) = sentinel ; expected(i0:i0+np-1) = Tfull(i0:i0+np-1)
    call check_real_array(error, Tsub, expected, thr=0.0, &
                          more=trim(form_names(f))//" sub-range 10:29 (elements outside must be unchanged)")

    ! A zero-length range changes nothing.
    Tsub(:) = sentinel
    call tf_array(form_id(f), S, p, Tsub, 5, 0)
    call check_real_array(error, Tsub, 0.0*Tsub + sentinel, thr=0.0, more=trim(form_names(f))//" zero-length range")
  enddo
end subroutine test_interfaces

!> The calculate_TFreeze scalar, 1-d and array interfaces give the result of the underlying form.
subroutine test_eos_interfaces(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(EOS_type) :: EOS ! The equation of state structure
  real :: S(nG), p(nG) ! The salinity [ppt] and pressure [Pa] of the grid
  real :: expected(nG) ! The expected freezing points [degC]
  real :: T1(nG), Ta(nG) ! The freezing points from the 1-d and array interfaces [degC]
  real :: Ts(nG) ! The freezing points from the scalar interface [degC]
  integer :: f, n

  call fill_grid(S, p)
  do f=1,4
    call init_EOS(EOS, form_id(f))
    call tf_array(form_id(f), S, p, expected, 1, nG)
    T1(:) = sentinel ; Ta(:) = sentinel
    call calculate_TFreeze(S, p, T1, EOS)
    call calculate_TFreeze(S, p, Ta, 1, nG, EOS)
    do n=1,nG
      call calculate_TFreeze(S(n), p(n), Ts(n), EOS)
    enddo
    call check_real_array(error, T1, expected, thr=0.0, more=trim(form_names(f))//" calculate_TFreeze 1-d")
    call check_real_array(error, Ta, expected, thr=0.0, more=trim(form_names(f))//" calculate_TFreeze array")
    call check_real_array(error, Ts, expected, thr=0.0, more=trim(form_names(f))//" calculate_TFreeze scalar")
  enddo
end subroutine test_eos_interfaces

!> calculate_TFreeze only modifies the elements within the requested range, both without and with conservative
!! temperature and absolute salinity (with the conversion flags set to the defaults of EOS_init).
!!
!! With conservative temperature and absolute salinity, the LINEAR and MILLERO_78 expressions give a potential
!! temperature that calculate_TFreeze_1d and calculate_TFreeze_array convert to conservative temperature, but they
!! convert the whole array rather than the requested range, so the elements outside the range are changed
!! (bug #198): the sentinel of -777 becomes gsw_ct_from_pt(S, -777), ~3.6e6.  The TEOS10 and TEOS_POLY
!! expressions need no conversion, so they are not affected.
subroutine test_eos_range(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(EOS_type) :: EOS ! The equation of state structure
  real :: S(nG), p(nG) ! The salinity [ppt] and pressure [Pa] of the grid
  real :: Tfull(nG), T1(nG), Ta(nG) ! The freezing points [degC]
  real :: expected(nG) ! The expected freezing points [degC]
  integer, parameter :: i0 = 10, i1 = 29 ! The first and last indices of the range [nondim]
  character(len=:), allocatable :: label ! The start of the failure messages
  character(len=:), allocatable :: bug ! A note of the known bug for the cases that it affects
  integer :: c, f
  logical :: conT_absS ! True if conservative temperature and absolute salinity are used

  call fill_grid(S, p)
  do c=1,2 ; do f=1,4
    conT_absS = (c == 2)
    call init_EOS(EOS, form_id(f))
    call set_conT_absS(EOS, form_id(f), conT_absS)
    call expected_TFreeze(form_id(f), S, p, conT_absS, Tfull)
    expected(:) = sentinel ; expected(i0:i1) = Tfull(i0:i1)
    label = trim(form_names(f)) ; bug = ""
    if (conT_absS) then
      label = label//" with conservative temperature and absolute salinity,"
      if (prac_pot_default(form_id(f))) bug = " (bug #198)"
    endif
    T1(:) = sentinel ; Ta(:) = sentinel
    call calculate_TFreeze(S, p, T1, EOS, dom=(/ i0, i1 /))
    call calculate_TFreeze(S, p, Ta, i0, i1-i0+1, EOS)
    call check_real_array(error, T1, expected, thr=0.0, more=label//" calculate_TFreeze 1-d with dom"//bug)
    call check_real_array(error, Ta, expected, thr=0.0, &
                          more=label//" calculate_TFreeze array with start, npts"//bug)
  enddo ; enddo
end subroutine test_eos_range

!> calculate_TFreeze with dimensionally rescaled arguments gives correspondingly rescaled results, both without
!! and with conservative temperature and absolute salinity (with the conversion flags set to the defaults of
!! EOS_init, so that the salinity and temperature conversions are used by the LINEAR and MILLERO_78 expressions).
!!
!! The factors are powers of two so that the rescaling is exact: a model pressure of p/4 is p Pa,
!! a model salinity of 2*S is S ppt, and a model temperature is 8 times the temperature in degC.  The
!! salinity conversions in calculate_TFreeze rescale the absolute salinity to ppt for the GSW functions and
!! the practical salinity back to model units, so with exact rescaling the results are bitwise identical
!! to those found in unscaled units.
subroutine test_eos_rescaling(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(EOS_type) :: EOS ! The equation of state structure
  real :: S(nG), p(nG) ! The salinity [ppt] and pressure [Pa] of the grid
  real :: S_model(nG), p_model(nG) ! The salinity [S ~> ppt] and pressure [R L2 T-2 ~> Pa] of the grid
  real :: expected(nG) ! The expected freezing points [degC]
  real :: expected_model(nG) ! The expected freezing points [C ~> degC]
  real :: T1(nG), Ta(nG), Ts(nG), Tp(nG) ! The freezing points from the different interfaces [C ~> degC]
  character(len=:), allocatable :: label ! The start of the failure messages
  integer :: c, f, n
  logical :: conT_absS ! True if conservative temperature and absolute salinity are used

  call fill_grid(S, p)
  S_model(:) = 2.0 * S(:) ; p_model(:) = 0.25 * p(:)
  do c=1,2 ; do f=1,4
    conT_absS = (c == 2)
    call init_EOS(EOS, form_id(f))
    call EOS_set_test_options(EOS, RL2_T2_to_Pa=4.0, S_to_ppt=0.5, degC_to_C=8.0)
    call set_conT_absS(EOS, form_id(f), conT_absS)
    call expected_TFreeze(form_id(f), S, p, conT_absS, expected)
    expected_model(:) = 8.0 * expected(:)
    label = trim(form_names(f))
    if (conT_absS) label = label//" with conservative temperature and absolute salinity,"

    T1(:) = sentinel
    call calculate_TFreeze(S_model, p_model, T1, EOS)
    call check_real_array(error, T1, expected_model, thr=0.0, more=label//" rescaled 1-d interface")

    do n=1,nG
      call calculate_TFreeze(S_model(n), p_model(n), Ts(n), EOS, scale_from_EOS=.true.)
      ! With only the pressure scale given, salinity and temperature are in ppt and degC.
      call calculate_TFreeze(S(n), p_model(n), Tp(n), EOS, pres_scale=4.0)
    enddo
    call check_real_array(error, Ts, expected_model, thr=0.0, more=label//" rescaled scalar, scale_from_EOS")
    call check_real_array(error, Tp, expected, thr=0.0, more=label//" scalar with pres_scale")

    ! The array interface takes salinity in ppt and returns degC, with only the pressure rescaled.
    Ta(:) = sentinel
    call calculate_TFreeze(S, p_model, Ta, 1, nG, EOS, pres_scale=4.0)
    call check_real_array(error, Ta, expected, thr=0.0, more=label//" array with pres_scale")
  enddo ; enddo
end subroutine test_eos_rescaling

!> With conservative temperature and absolute salinity, the freezing point expression is evaluated with practical
!! salinity and the result is converted from potential to conservative temperature.
subroutine test_eos_conT_absS(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(EOS_type) :: EOS ! The equation of state structure
  real :: S(nG), p(nG) ! The absolute salinity [ppt] and pressure [Pa] of the grid
  real :: SP(nG) ! The practical salinity [ppt]
  real :: Tpot(nG) ! The freezing potential temperature [degC]
  real :: expected(nG) ! The expected conservative temperature freezing point [degC]
  real :: T1(nG), Ta(nG), Ts(nG) ! The freezing points from the different interfaces [degC]
  integer :: f, n

  call fill_grid(S, p)
  do n=1,nG ; SP(n) = gsw_sp_from_sr(S(n)) ; enddo
  do f=1,2 ! The expressions that are defined in terms of practical salinity and potential temperature
    call init_EOS(EOS, form_id(f))
    call EOS_set_test_options(EOS, use_conT_absS=.true.)
    call tf_array(form_id(f), SP, p, Tpot, 1, nG)
    do n=1,nG ; expected(n) = gsw_ct_from_pt(S(n), Tpot(n)) ; enddo

    T1(:) = sentinel ; Ta(:) = sentinel
    call calculate_TFreeze(S, p, T1, EOS)
    call calculate_TFreeze(S, p, Ta, 1, nG, EOS)
    do n=1,nG ; call calculate_TFreeze(S(n), p(n), Ts(n), EOS) ; enddo
    call check_real_array(error, T1, expected, thr=0.0, more=trim(form_names(f))//" conT_absS 1-d")
    call check_real_array(error, Ta, expected, thr=0.0, more=trim(form_names(f))//" conT_absS array")
    call check_real_array(error, Ts, expected, thr=0.0, more=trim(form_names(f))//" conT_absS scalar")
  enddo
end subroutine test_eos_conT_absS

!> The flags that say whether the freezing point expression uses practical salinity and gives potential
!! temperature control the conversions when conservative temperature and absolute salinity are in use.
subroutine test_eos_conversion_flags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  type(EOS_type) :: EOS ! The equation of state structure
  real :: S(nG), p(nG) ! The absolute salinity [ppt] and pressure [Pa] of the grid
  real :: expected(nG) ! The expected freezing points [degC]
  real :: T1(nG), Ts(nG) ! The freezing points from the 1-d and scalar interfaces [degC]
  integer :: n

  call fill_grid(S, p)

  ! TEOS10 is defined in terms of absolute salinity and gives a conservative temperature, so with both
  ! flags false the result is the GSW freezing point directly.
  call init_EOS(EOS, TFREEZE_TEOS10)
  call EOS_set_test_options(EOS, use_conT_absS=.true., TFreeze_S_is_pracS=.false., TFreeze_T_is_potT=.false.)
  do n=1,nG ; expected(n) = gsw_ct_freezing_exact(S(n), p(n)*1.0e-4, 0.0) ; enddo
  call calculate_TFreeze(S, p, T1, EOS)
  do n=1,nG ; call calculate_TFreeze(S(n), p(n), Ts(n), EOS) ; enddo
  call check_real_array(error, T1, expected, thr=1.0e-13, more="TEOS10 with absolute salinity and conservative T, 1-d")
  call check_real_array(error, Ts, expected, thr=1.0e-13, &
                        more="TEOS10 with absolute salinity and conservative T, scalar")

  ! The linear expression with the salinity conversion but not the temperature conversion.
  call init_EOS(EOS, TFREEZE_LINEAR)
  call EOS_set_test_options(EOS, use_conT_absS=.true., TFreeze_S_is_pracS=.true., TFreeze_T_is_potT=.false.)
  do n=1,nG ; expected(n) = tf_scalar(TFREEZE_LINEAR, gsw_sp_from_sr(S(n)), p(n)) ; enddo
  call calculate_TFreeze(S, p, T1, EOS)
  do n=1,nG ; call calculate_TFreeze(S(n), p(n), Ts(n), EOS) ; enddo
  call check_real_array(error, T1, expected, thr=0.0, more="LINEAR with salinity conversion only, 1-d")
  call check_real_array(error, Ts, expected, thr=0.0, more="LINEAR with salinity conversion only, scalar")

  ! The linear expression with the temperature conversion but not the salinity conversion.
  call EOS_set_test_options(EOS, TFreeze_S_is_pracS=.false., TFreeze_T_is_potT=.true.)
  do n=1,nG ; expected(n) = gsw_ct_from_pt(S(n), tf_scalar(TFREEZE_LINEAR, S(n), p(n))) ; enddo
  call calculate_TFreeze(S, p, T1, EOS)
  do n=1,nG ; call calculate_TFreeze(S(n), p(n), Ts(n), EOS) ; enddo
  call check_real_array(error, T1, expected, thr=0.0, more="LINEAR with temperature conversion only, 1-d")
  call check_real_array(error, Ts, expected, thr=0.0, more="LINEAR with temperature conversion only, scalar")
end subroutine test_eos_conversion_flags

!> Set up an equation of state with EOS_init from a parameter file with the given lines, through the test
!! fixture and with its dimensional rescaling, and check that the rescaled 1-d and scalar interfaces of
!! calculate_TFreeze give the expected freezing points.  The rescaling factors of the fixture are powers of two,
!! so the results are bitwise identical to those found in unscaled units.
subroutine check_init_TFreeze(error, name, params, use_conT_absS, form, prac_pot)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  character(len=*), intent(in) :: name      !< A name for the parameter file and the failure messages
  character(len=*), intent(in) :: params(:) !< Lines of MOM_input text that set the freezing point
  logical,          intent(in) :: use_conT_absS !< The use_conT_absS argument to EOS_init
  integer,          intent(in) :: form      !< The enumerated form of the freezing point expression that is set
  logical,          intent(in) :: prac_pot  !< True if the expression is expected to be evaluated with practical
                                            !! salinity and its result converted from potential temperature

  type(test_fixture_type) :: fx ! The parameter file and the shared unit scaling
  type(EOS_type) :: EOS ! The equation of state structure
  real :: S(nG), p(nG) ! The salinity [ppt] and pressure [Pa] of the grid
  real :: S_model(nG) ! The salinity of the grid [S ~> ppt]
  real :: p_model(nG) ! The pressure of the grid [R L2 T-2 ~> Pa]
  real :: expected(nG) ! The expected freezing points [C ~> degC]
  real :: T1(nG), Ts(nG) ! The freezing points from the 1-d and scalar interfaces [C ~> degC]
  integer :: n

  call fill_grid(S, p)
  call test_fixture_init(fx, name, params)
  call EOS_init(fx%PF, EOS, fx%US, use_conT_absS=use_conT_absS)
  if (use_conT_absS .and. prac_pot) then
    do n=1,nG
      expected(n) = gsw_ct_from_pt(S(n), tf_scalar(form, gsw_sp_from_sr(S(n)), p(n)))
    enddo
  else
    call tf_array(form, S, p, expected, 1, nG)
  endif
  do n=1,nG
    expected(n) = fx%US%degC_to_C * expected(n)
    S_model(n) = fx%US%ppt_to_S * S(n) ; p_model(n) = fx%US%Pa_to_RL2_T2 * p(n)
  enddo

  T1(:) = sentinel
  call calculate_TFreeze(S_model, p_model, T1, EOS)
  do n=1,nG ; call calculate_TFreeze(S_model(n), p_model(n), Ts(n), EOS, scale_from_EOS=.true.) ; enddo
  call check_real_array(error, T1, expected, thr=0.0, more=name//" through EOS_init, 1-d")
  call check_real_array(error, Ts, expected, thr=0.0, more=name//" through EOS_init, scalar")
  call test_fixture_end(fx)
end subroutine check_init_TFreeze

!> With conservative temperature and absolute salinity, EOS_init sets TFREEZE_S_IS_PRACS and TFREEZE_T_IS_POTT
!! to true by default for the LINEAR and MILLERO_78 expressions, so the absolute salinity is converted to
!! practical salinity for them and their potential temperature to conservative temperature.
subroutine test_init_defaults_prac_pot(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_init_TFreeze(error, "TFreeze_init_linear", ([character(len=40) :: 'TFREEZE_FORM = "LINEAR"', &
          'TFREEZE_S0_P0 = 0.0125', 'DTFREEZE_DS = -0.0575', 'DTFREEZE_DP = -7.5e-8']), &
          .true., TFREEZE_LINEAR, .true.)
  call check_init_TFreeze(error, "TFreeze_init_millero", ([character(len=40) :: 'TFREEZE_FORM = "MILLERO_78"']), &
          .true., TFREEZE_MILLERO, .true.)
end subroutine test_init_defaults_prac_pot

!> With conservative temperature and absolute salinity, EOS_init sets TFREEZE_S_IS_PRACS and TFREEZE_T_IS_POTT
!! to false by default for the TEOS10 and TEOS_POLY expressions, which are evaluated directly with the absolute
!! salinity and give conservative temperature.
subroutine test_init_defaults_abs_con(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_init_TFreeze(error, "TFreeze_init_teos10", ([character(len=40) :: 'TFREEZE_FORM = "TEOS10"']), &
          .true., TFREEZE_TEOS10, .false.)
  call check_init_TFreeze(error, "TFreeze_init_teos_poly", ([character(len=40) :: 'TFREEZE_FORM = "TEOS_POLY"']), &
          .true., TFREEZE_TEOSPOLY, .false.)
end subroutine test_init_defaults_abs_con

!> TFREEZE_S_IS_PRACS and TFREEZE_T_IS_POTT set in the parameter file take precedence over the defaults.
subroutine test_init_override(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_init_TFreeze(error, "TFreeze_init_teos10_prac_pot", ([character(len=40) :: &
          'TFREEZE_FORM = "TEOS10"', 'TFREEZE_S_IS_PRACS = True', 'TFREEZE_T_IS_POTT = True']), &
          .true., TFREEZE_TEOS10, .true.)
  call check_init_TFreeze(error, "TFreeze_init_millero_abs_con", ([character(len=40) :: &
          'TFREEZE_FORM = "MILLERO_78"', 'TFREEZE_S_IS_PRACS = False', 'TFREEZE_T_IS_POTT = False']), &
          .true., TFREEZE_MILLERO, .false.)
end subroutine test_init_override

!> Without conservative temperature and absolute salinity, the expressions are evaluated directly with the model
!! salinity whatever the conversion flags are.
subroutine test_init_no_conT_absS(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_init_TFreeze(error, "TFreeze_init_millero_no_conv", ([character(len=40) :: &
          'TFREEZE_FORM = "MILLERO_78"']), .false., TFREEZE_MILLERO, .true.)
  call check_init_TFreeze(error, "TFreeze_init_teos10_no_conv", ([character(len=40) :: &
          'TFREEZE_FORM = "TEOS10"', 'TFREEZE_S_IS_PRACS = True', 'TFREEZE_T_IS_POTT = True']), &
          .false., TFREEZE_TEOS10, .true.)
end subroutine test_init_no_conT_absS

end module MOM_TFreeze_tests
