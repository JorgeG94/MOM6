! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the CFC cap tracer package.
module MOM_CFC_cap_tests

use MOM_CFC_cap, only : comp_CFC_schmidt, get_solubility
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, check_real

implicit none ; private

public :: collect_tests

contains

!> Collect the CFC cap tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("schmidt number calculation", test_schmidt), &
    new_unittest("solubility at 1 degC and 10 ppt", test_solubility_cold), &
    new_unittest("solubility at 20 degC and 35 ppt", test_solubility_warm), &
    new_unittest("solubility decreases with temperature and salinity", test_solubility_monotonic), &
    new_unittest("schmidt numbers are clipped at -2 and 40 degC", test_schmidt_clip), &
    new_unittest("solubility is zero on land", test_solubility_land) ]
end subroutine collect_tests

!> Check the Schmidt numbers at 20 degC against the values of the fits of Wanninkhof (2014),
!! doi:10.4319/lom.2014.12.351, which are 3579.2 - 222.63*20 + 7.5749*20**2 - 0.14595*20**3 + 0.0011874*20**4 =
!! 1178.944 for CFC11 and 1187.5 for CFC12, and which round to the 1179 and 1188 of his Table 1.  The rounded
!! values are not used, because 1187.5 is exactly half way to 1188, so a check against 1188 with a tolerance of 0.5
!! passed or failed with the rounding of the sum.
subroutine test_schmidt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: sc_11, sc_12 ! Schmidt numbers of CFC11 and CFC12 [nondim]

  call comp_CFC_schmidt(20.0, sc_11, sc_12)
  call check_real(error, sc_11, 1178.944, more="CFC11 Schmidt number at 20 degC", thr=1.0e-9)
  call check_real(error, sc_12, 1187.5, more="CFC12 Schmidt number at 20 degC", thr=1.0e-9)
end subroutine test_schmidt

!> The temperature is clipped to the range of -2 to 40 degC before the fits are evaluated.
subroutine test_schmidt_clip(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: sc_11, sc_12, ref_11, ref_12 ! Schmidt numbers of CFC11 and CFC12 [nondim]

  call comp_CFC_schmidt(40.0, ref_11, ref_12)
  call comp_CFC_schmidt(50.0, sc_11, sc_12)
  call check_real(error, sc_11, ref_11, more="CFC11 Schmidt number at 50 degC is that at 40 degC", thr=0.0)
  call check_real(error, sc_12, ref_12, more="CFC12 Schmidt number at 50 degC is that at 40 degC", thr=0.0)
  call check(error, abs(ref_11 - 492.784) < 1.0e-9, more="CFC11 Schmidt number at 40 degC")
  call check(error, abs(ref_12 - 472.26) < 1.0e-9, more="CFC12 Schmidt number at 40 degC")
  call comp_CFC_schmidt(-2.0, ref_11, ref_12)
  call comp_CFC_schmidt(-5.0, sc_11, sc_12)
  call check_real(error, sc_11, ref_11, more="CFC11 Schmidt number at -5 degC is that at -2 degC", thr=0.0)
  call check_real(error, sc_12, ref_12, more="CFC12 Schmidt number at -5 degC is that at -2 degC", thr=0.0)
end subroutine test_schmidt_clip

!> The solubilities are multiplied by the ocean mask, so they are zero on land.
subroutine test_solubility_land(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: alpha_11, alpha_12 ! Solubilities of CFC11 and CFC12 [mol kg-1 atm-1]

  alpha_11 = 1.0 ; alpha_12 = 1.0
  call get_solubility(alpha_11, alpha_12, (20.0 + 273.15) * 0.01, 35.0, 0.0)
  call check_real(error, alpha_11, 0.0, more="CFC11 solubility on land", thr=0.0)
  call check_real(error, alpha_12, 0.0, more="CFC12 solubility on land", thr=0.0)
end subroutine test_solubility_land

!> Check the CFC solubility function for SST = 1.0 C and SSS = 10 psu.  The expected values here and for the warm
!! case are carried over from the unit test that was in the CFC module, which evaluated the solubility function of
!! Warner and Weiss (1985) with these arguments, so they are not an independent derivation.
subroutine test_solubility_cold(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: alpha_11, alpha_12 ! Solubilities of CFC11 and CFC12 [mol kg-1 atm-1]
  real :: ta  ! A test value of temperature [hectoKelvin]
  real :: sal ! A test value of salinity [ppt]

  ta = max(0.01, (1.0 + 273.15) * 0.01) ; sal = 10.
  call get_solubility(alpha_11, alpha_12, ta, sal, 1.0)
  call check_real(error, alpha_11, 3.238e-2, more="CFC11 solubility at 1 degC, 10 ppt", thr=5.0e-6)
  call check_real(error, alpha_12, 7.943e-3, more="CFC12 solubility at 1 degC, 10 ppt", thr=5.0e-6)
end subroutine test_solubility_cold

!> Check the CFC solubility function for SST = 20.0 C and SSS = 35 psu.
subroutine test_solubility_warm(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: alpha_11, alpha_12 ! Solubilities of CFC11 and CFC12 [mol kg-1 atm-1]
  real :: ta  ! A test value of temperature [hectoKelvin]
  real :: sal ! A test value of salinity [ppt]

  ta = max(0.01, (20.0 + 273.15) * 0.01) ; sal = 35.
  call get_solubility(alpha_11, alpha_12, ta, sal, 1.0)
  ! These are the values of the function with more digits than those of the old test (8.8145e-3 and 2.4462e-3), so
  ! that a change to the evaluation of the exponential and logarithm is seen.
  call check_real(error, alpha_11, 8.814458242196e-3, more="CFC11 solubility at 20 degC, 35 ppt", thr=1.0e-12, &
                  rel=.true.)
  call check_real(error, alpha_12, 2.446152066045e-3, more="CFC12 solubility at 20 degC, 35 ppt", thr=1.0e-12, &
                  rel=.true.)
end subroutine test_solubility_warm

!> The solubility of CFCs in water decreases as the water gets warmer or saltier, which is checked as an independent
!! property of the function over a range of temperatures and salinities.
subroutine test_solubility_monotonic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: alpha_11(5), alpha_12(5) ! Solubilities of CFC11 and CFC12 at 5 temperatures or salinities [mol kg-1 atm-1]
  real :: ta  ! A test value of temperature [hectoKelvin]
  real :: sal ! A test value of salinity [ppt]
  integer :: n

  do n=1,5
    ta = max(0.01, (5.0*real(n) + 273.15) * 0.01) ; sal = 35.0
    call get_solubility(alpha_11(n), alpha_12(n), ta, sal, 1.0)
  enddo
  call check(error, all(alpha_11(2:5) < alpha_11(1:4)) .and. all(alpha_12(2:5) < alpha_12(1:4)), &
             more="solubility decreases with temperature at 5 to 25 degC")
  call check(error, all(alpha_11 > 0.0) .and. all(alpha_12 > 0.0), more="solubility is positive")
  do n=1,5
    ta = (10.0 + 273.15) * 0.01 ; sal = 10.0 * real(n-1)
    call get_solubility(alpha_11(n), alpha_12(n), ta, sal, 1.0)
  enddo
  ! The decrease with salinity follows from the sign of the salinity term, (e3*ta + e2)*ta + e1, which is about
  ! -0.011 for both gases from 0 to 40 degC, so this is a check of a physical property more than of the code.
  call check(error, all(alpha_11(2:5) < alpha_11(1:4)) .and. all(alpha_12(2:5) < alpha_12(1:4)), &
             more="solubility decreases with salinity at 0 to 40 ppt")
end subroutine test_solubility_monotonic

end module MOM_CFC_cap_tests
