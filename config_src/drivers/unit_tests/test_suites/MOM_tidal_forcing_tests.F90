! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the grid-free astronomical and tidal-constituent routines of MOM_tidal_forcing.
module MOM_tidal_forcing_tests

use MOM_tidal_forcing, only : astro_longitudes, astro_longitudes_init, eq_phase, nodal_fu, tidal_frequency
use MOM_time_manager, only : time_type, set_date, set_calendar_type, GREGORIAN
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, check_real

implicit none ; private

public :: collect_tests

real, parameter :: PI = 4.0 * atan(1.0) !< 3.14159... [nondim]
real, parameter :: DEG = PI / 180.0 !< Converts degrees to radians [rad degree-1]
integer, parameter :: NC = 10 !< The number of constituents known to the routines
!> Constituent names
character(len=2), parameter :: names(NC) = [ "M2", "S2", "N2", "K2", "K1", "O1", "P1", "Q1", "MF", "MM" ]
!> Tidal species (number of cycles per lunar/solar day), which is the multiple of the solar day
!! frequency that is removed from the angular frequency to give the rate of change of eq_phase [nondim]
integer, parameter :: species(NC) = [ 2, 2, 2, 2, 1, 1, 1, 1, 0, 0 ]

contains

!> Collect the tidal forcing tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("frequencies match published speeds", test_freq_published), &
    new_unittest("S2 and K2 frequency relations", test_freq_s2), &
    new_unittest("frequencies satisfy Doodson identities", test_freq_identities), &
    new_unittest("frequencies from the longitude rates", test_freq_astro), &
    new_unittest("longitudes at 1900-01-01 epoch", test_long_epoch), &
    new_unittest("longitudes at J2000 vs Meeus", test_long_meeus), &
    new_unittest("longitude daily rates", test_long_rates), &
    new_unittest("longitude quadratic terms over 1799-2000", test_long_quadratic), &
    new_unittest("longitudes are reduced modulo 2pi", test_long_reduced), &
    new_unittest("eq_phase Doodson combinations", test_eq_phase_doodson), &
    new_unittest("eq_phase at zero longitudes", test_eq_phase_zero), &
    new_unittest("eq_phase rate matches frequency", test_eq_phase_rate), &
    new_unittest("nodal f at N=0 and 180", test_nodal_f_nodes), &
    new_unittest("nodal u at N=0, 90, 180, 270", test_nodal_u), &
    new_unittest("nodal f and u are 2pi periodic", test_nodal_periodic), &
    new_unittest("nodal solar and shared constituents", test_nodal_shared), &
    new_unittest("nodal f and u vs Schureman formulas", test_nodal_schureman) ]
end subroutine collect_tests

!> Wrap an angle difference onto (-pi, pi]
real function wrap(a)
  real, intent(in) :: a !< An angle [rad]
  wrap = a - (2.0 * PI) * nint(a / (2.0 * PI))
end function wrap

!> Angular frequencies against standard published constituent speeds.
subroutine test_freq_published(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Published speeds [rad s-1] from the standard IHO/Schureman tables, e.g. M2 28.9841042 deg/hr,
  ! K1 15.0410686 deg/hr, i.e. speed [deg/hr] * (pi/180) / 3600 (as in tide tables, and in Table I.4 of
  ! Kowalik and Luick, 2019).
  real :: pub(NC) ! Published speeds [deg hr-1]
  integer :: n
  pub = [ 28.9841042, 30.0, 28.4397295, 30.0821373, 15.0410686, 13.9430356, 14.9589314, 13.3986609, &
          1.0980331, 0.5443747 ]
  do n = 1, NC
    ! The code values differ from these speeds by at most 2.3e-11 rad s-1 (K2), then 1.5e-11 (MF) and
    ! 1.2e-11 (K1), and by less than 5e-12 for the others, so the tolerance is 2.5e-11 rad s-1, i.e. about
    ! 5.2e-6 deg/hr or 0.045 degrees of phase per year.
    call check_real(error, tidal_frequency(names(n)), pub(n) * (DEG / 3600.0), thr=2.5e-11, &
                    more="tidal_frequency("//names(n)//")")
  enddo
end subroutine test_freq_published

!> S2 is exactly one cycle per half solar day.
subroutine test_freq_s2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Code value is 1.4544410e-4, the rounded value of 2 pi / 43200 s (resolution 1e-11, difference 4.3e-12).
  call check_real(error, tidal_frequency("S2"), 2.0 * PI / 43200.0, thr=6.0e-12, more="S2 vs 2pi/43200")
  ! The code values of K2 and K1 have the same digits, so K2 = 2 K1 holds to roundoff.
  call check_real(error, tidal_frequency("K2"), 2.0 * tidal_frequency("K1"), thr=1.0e-18, more="K2 = 2 K1")
end subroutine test_freq_s2

!> Combinations of constituents following from their Doodson numbers.
subroutine test_freq_identities(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: M2, N2, K1, O1, Q1, MM ! Frequencies [rad s-1]
  real :: tol ! Tolerance [rad s-1] allowing for the rounding of the code values: MF and MM are given to 1e-10
              ! (the others to 1e-11), so identities with them can be off by half of that, 5e-11, plus the
              ! rounding of the other terms.  The largest difference is 4e-11 (MF = 2 K1 - M2).
  tol = 6.0e-11
  M2 = tidal_frequency("M2") ; N2 = tidal_frequency("N2") ; K1 = tidal_frequency("K1")
  O1 = tidal_frequency("O1") ; Q1 = tidal_frequency("Q1") ; MM = tidal_frequency("MM")
  ! N2 = M2 - (s - p) = M2 - MM; Q1 = O1 - MM
  call check_real(error, N2, M2 - MM, thr=tol, more="N2 = M2 - MM")
  call check_real(error, Q1, O1 - MM, thr=tol, more="Q1 = O1 - MM")
  ! M2 = K1 + O1 (Doodson: 2 tau = (tau + s) + (tau - s))
  call check_real(error, M2, K1 + O1, thr=tol, more="M2 = K1 + O1")
  ! S2 = K1 + P1 (15 + h and 15 - h deg/hr)
  call check_real(error, tidal_frequency("S2"), K1 + tidal_frequency("P1"), thr=tol, more="S2 = K1 + P1")
  ! MF = 2 s = (S2 - M2) + 2 h = 2 K1 - M2, since S2 - M2 = 2 (s - h) and K1 = 15 + h deg/hr
  call check_real(error, tidal_frequency("MF"), 2.0 * K1 - M2, thr=tol, more="MF = 2 K1 - M2")
end subroutine test_freq_identities

!> The frequencies equal the Doodson combinations of the rates of the longitudes in astro_longitudes_init, which
!! ties the two sets of constants in the source together.
subroutine test_freq_astro(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: w  ! Rate of the hour angle of the mean sun, one cycle per solar day [rad s-1]
  real :: s, h, p ! Rates of the mean longitudes of the moon, sun and lunar perigee [rad s-1]
  real :: e(NC) ! Expected frequencies [rad s-1]
  real :: cent  ! One Julian century [s]
  integer :: n
  cent = 36525.0 * 86400.0
  w = 2.0 * PI / 86400.0
  ! The linear coefficients of astro_longitudes_init (Kowalik and Luick Eq. I.71), in degrees per Julian century.
  ! The quadratic terms change these rates by less than 1e-17 rad s-1 within two centuries of 1900.
  s = 481267.8906 * DEG / cent ; h = 36000.7689 * DEG / cent ; p = 4069.0340 * DEG / cent
  ! Doodson numbers, matching the combinations in eq_phase plus species times w:
  ! M2 2(w-s+h), S2 2w, N2 2w-3s+2h+p, K2 2w+2h, K1 w+h, O1 w-2s+h, P1 w-h, Q1 w-3s+h+p, MF 2s, MM s-p
  e = [ 2.0 * ((w - s) + h), 2.0 * w, ((2.0 * w - 3.0 * s) + 2.0 * h) + p, 2.0 * (w + h), &
        w + h, (w - 2.0 * s) + h, w - h, ((w - 3.0 * s) + h) + p, 2.0 * s, s - p ]
  do n = 1, NC
    ! These differ from the code values by at most 2.3e-11 rad s-1 (K2), as do the published speeds.
    call check_real(error, tidal_frequency(names(n)), e(n), thr=2.5e-11, &
                    more="tidal_frequency("//names(n)//") vs longitude rates")
  enddo
end subroutine test_freq_astro

!> Longitudes at the 1900-01-01 epoch equal the constant terms of the Schureman polynomials.
subroutine test_long_epoch(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(astro_longitudes) :: lon
  call set_calendar_type(GREGORIAN)
  call astro_longitudes_init(set_date(1900, 1, 1, 0, 0, 0), lon)
  ! Constant terms of Eq. I.71 of Kowalik and Luick (2019) / Schureman (1958), in degrees.
  call check_real(error, lon%s, 277.0248 * DEG, thr=1.0e-12, more="s at 1900-01-01")
  call check_real(error, lon%h, 280.1895 * DEG, thr=1.0e-12, more="h at 1900-01-01")
  call check_real(error, lon%p, 334.3853 * DEG, thr=1.0e-12, more="p at 1900-01-01")
  call check_real(error, lon%N, 259.1568 * DEG, thr=1.0e-12, more="N at 1900-01-01")
end subroutine test_long_epoch

!> Longitudes at J2000.0 (2000-01-01 12:00) agree with Meeus' independent mean elements.
subroutine test_long_meeus(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(astro_longitudes) :: lon
  real :: tol ! Tolerance [rad]
  call set_calendar_type(GREGORIAN)
  call astro_longitudes_init(set_date(2000, 1, 1, 12, 0, 0), lon)
  ! Meeus, Astronomical Algorithms (2nd ed.) Ch. 22 and 47 at J2000.0: Moon mean longitude 218.3165,
  ! Sun mean longitude 280.4665 (Ch. 25), perigee 83.3532, ascending node 125.0445 degrees. Schureman's
  ! older, differently fitted polynomials agree to ~0.012 degrees (moon), so use 0.02 degree tolerance.
  tol = 0.02 * DEG
  call check_real(error, wrap(lon%s - 218.3165 * DEG), 0.0, thr=tol, more="s at J2000")
  call check_real(error, wrap(lon%h - 280.4665 * DEG), 0.0, thr=tol, more="h at J2000")
  call check_real(error, wrap(lon%p - 83.3532 * DEG), 0.0, thr=tol, more="p at J2000")
  call check_real(error, wrap(lon%N - 125.0445 * DEG), 0.0, thr=tol, more="N at J2000")
end subroutine test_long_meeus

!> Advancing by a known interval shifts the longitudes by the published rates.
subroutine test_long_rates(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(astro_longitudes) :: l0, l1
  real :: tol ! Tolerance [rad]
  call set_calendar_type(GREGORIAN)
  call astro_longitudes_init(set_date(1990, 3, 1, 0, 0, 0), l0)
  call astro_longitudes_init(set_date(1990, 3, 2, 0, 0, 0), l1)
  ! Linear rates over one day [deg day-1], from the Schureman coefficients per Julian century / 36525:
  ! s 13.1763965, h 0.9856473, p 0.1114041, N -0.0529539. At T = 0.9 the quadratic terms add 2 c T / 36525 deg/day,
  ! which is 5.1e-7 for p (c = -0.0103), 1.0e-7 for N, 5.4e-8 for s and 1.5e-8 for h; with the rounding of the
  ! rates above (at most 2.3e-7 for s) the largest difference is 5.3e-7 deg (p), within the tolerance of 1e-6 deg.
  tol = 1.0e-6 * DEG
  call check_real(error, wrap(l1%s - l0%s), 13.1763965 * DEG, thr=tol, more="s daily rate")
  call check_real(error, wrap(l1%h - l0%h), 0.9856473 * DEG, thr=tol, more="h daily rate")
  call check_real(error, wrap(l1%p - l0%p), 0.1114041 * DEG, thr=tol, more="p daily rate")
  call check_real(error, wrap(l1%N - l0%N), -0.0529539 * DEG, thr=tol, more="N daily rate")
  ! Over 365 days the sun advances 365 * 0.9856473 = 359.7612 degrees, i.e. 360 degrees less 0.2388 degrees
  call astro_longitudes_init(set_date(1990, 1, 1, 0, 0, 0), l0)
  call astro_longitudes_init(set_date(1991, 1, 1, 0, 0, 0), l1)
  ! The tolerance of 1e-4 deg covers rate rounding (4e-5 deg) and the quadratic term (1e-5 deg)
  call check_real(error, wrap(l1%h - l0%h), (365.0 * 0.9856473 - 360.0) * DEG, thr=1.0e-4 * DEG, &
                  more="h over 365 days")
end subroutine test_long_rates

!> The second difference of the longitudes over three dates one Julian century apart, centred on the 1900 epoch,
!! isolates their quadratic terms: f(1) - 2 f(0) + f(-1) = 2 c for f(T) = a + b T + c T**2.  This also uses a
!! date before 1900, as the model does with TIDE_USE_EQ_PHASE and no TIDE_REF_DATE (0001-01-01).
subroutine test_long_quadratic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(astro_longitudes) :: lm, l0, lp ! Longitudes at T = -1, 0 and 1 Julian centuries
  real :: tol ! Tolerance [rad]
  call set_calendar_type(GREGORIAN)
  ! 1799-12-31, 1900-01-01 and 2000-01-02 are 36525 days apart.
  call astro_longitudes_init(set_date(1799, 12, 31, 0, 0, 0), lm)
  call astro_longitudes_init(set_date(1900, 1, 1, 0, 0, 0), l0)
  call astro_longitudes_init(set_date(2000, 1, 2, 0, 0, 0), lp)
  ! Quadratic coefficients as coded from Kowalik and Luick Eq. I.71 [degrees century-2]: s +0.0011, h +3.031e-4,
  ! p -0.0103 and N +0.0021; the signs agree with Schureman (1958) Table 1 (+9.09", +1.089", -37.24" and +7.58").
  ! Roundoff in the reduction of angles of up to 5e5 degrees is about 1e-10 degrees.
  tol = 1.0e-9 * DEG
  call check_real(error, wrap((lp%s - l0%s) - (l0%s - lm%s)), 2.0 * 0.0011 * DEG, thr=tol, more="s second difference")
  call check_real(error, wrap((lp%h - l0%h) - (l0%h - lm%h)), 2.0 * 3.031e-4 * DEG, thr=tol, &
                  more="h second difference")
  call check_real(error, wrap((lp%p - l0%p) - (l0%p - lm%p)), -2.0 * 0.0103 * DEG, thr=tol, more="p second difference")
  call check_real(error, wrap((lp%N - l0%N) - (l0%N - lm%N)), 2.0 * 0.0021 * DEG, thr=tol, more="N second difference")
end subroutine test_long_quadratic

!> All longitudes are reduced to magnitude below 2 pi (s, h, p are in [0, 2 pi) for dates after 1900).  The node
!! longitude N decreases with time and, because of Fortran mod semantics, becomes negative after about 1913;
!! the code comment claiming [0, 2 pi) is therefore not strictly true for N, which is harmless for trigonometry.
subroutine test_long_reduced(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(astro_longitudes) :: lon
  integer :: y, bad
  call set_calendar_type(GREGORIAN)
  bad = 0
  do y = 1900, 2100, 7
    call astro_longitudes_init(set_date(y, 6, 15, 0, 0, 0), lon)
    if (lon%s < 0.0 .or. lon%s >= 2.0 * PI) bad = bad + 1
    if (lon%h < 0.0 .or. lon%h >= 2.0 * PI) bad = bad + 1
    if (lon%p < 0.0 .or. lon%p >= 2.0 * PI) bad = bad + 1
    if (abs(lon%N) >= 2.0 * PI) bad = bad + 1
  enddo
  call check(error, bad, 0, more="number of longitudes not reduced modulo 2pi")
end subroutine test_long_reduced

!> eq_phase equals the documented Doodson-number combinations (Kowalik and Luick Table I.4).
subroutine test_eq_phase_doodson(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(astro_longitudes) :: l
  real :: e(NC) ! Expected phases [rad]
  integer :: n
  ! Distinct values make each coefficient identifiable
  l%s = 1.0 ; l%h = 0.3 ; l%p = 0.07 ; l%N = 0.0
  e = [ 2.0 * (l%h - l%s), 0.0, (-3.0 * l%s + 2.0 * l%h) + l%p, 2.0 * l%h, &
        l%h + PI / 2.0, (-2.0 * l%s + l%h) - PI / 2.0, -l%h - PI / 2.0, &
        ((-3.0 * l%s + l%h) + l%p) - PI / 2.0, 2.0 * l%s, l%s - l%p ]
  do n = 1, NC
    call check_real(error, eq_phase(names(n), l), e(n), thr=1.0e-14, more="eq_phase("//names(n)//")")
  enddo
end subroutine test_eq_phase_doodson

!> With all longitudes zero only the +-90 degree offsets of the diurnal constituents remain.
subroutine test_eq_phase_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(astro_longitudes) :: l
  integer :: n
  real :: e(NC) ! Expected phases [rad]
  l%s = 0.0 ; l%h = 0.0 ; l%p = 0.0 ; l%N = 0.0
  e = [ 0.0, 0.0, 0.0, 0.0, 0.5 * PI, -0.5 * PI, -0.5 * PI, -0.5 * PI, 0.0, 0.0 ]
  do n = 1, NC
    call check_real(error, eq_phase(names(n), l), e(n), thr=1.0e-14, more="eq_phase zero "//names(n))
  enddo
end subroutine test_eq_phase_zero

!> The rate of change of eq_phase is the constituent frequency minus species times the solar-day rate.
subroutine test_eq_phase_rate(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(astro_longitudes) :: l0, l1
  real :: dphi, expected ! Phase change over a day and its expected value [rad]
  integer :: n
  call set_calendar_type(GREGORIAN)
  call astro_longitudes_init(set_date(1995, 5, 5, 0, 0, 0), l0)
  call astro_longitudes_init(set_date(1995, 5, 6, 0, 0, 0), l1)
  do n = 1, NC
    dphi = wrap(eq_phase(names(n), l1) - eq_phase(names(n), l0))
    expected = wrap((tidal_frequency(names(n)) - real(species(n)) * (2.0 * PI / 86400.0)) * 86400.0)
    ! The frequencies are rounded to <=1e-10 rad/s, giving <= 1e-5 rad over 86400 s
    call check_real(error, dphi, expected, thr=2.0e-5, more="eq_phase daily change "//names(n))
  enddo
end subroutine test_eq_phase_rate

!> Amplitude factors at the nodes (Kowalik and Luick Table I.6: f = a + b cos N).
subroutine test_nodal_f_nodes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: a(NC), b(NC) ! Constant and cos(N) coefficients [nondim]
  real :: f, u ! Nodal factor [nondim] and phase [rad]
  integer :: n
  a = [ 1.0, 1.0, 1.0, 1.024, 1.006, 1.009, 1.0, 1.009, 1.043, 1.0 ]
  b = [ -0.037, 0.0, -0.037, 0.286, 0.115, 0.187, 0.0, 0.187, 0.414, -0.130 ]
  do n = 1, NC
    call nodal_fu(names(n), 0.0, f, u)
    call check_real(error, f, a(n) + b(n), thr=1.0e-14, more="f at N=0 "//names(n))
    call nodal_fu(names(n), PI, f, u)
    call check_real(error, f, a(n) - b(n), thr=1.0e-14, more="f at N=180 "//names(n))
    call nodal_fu(names(n), 0.5 * PI, f, u)
    call check_real(error, f, a(n), thr=1.0e-14, more="f at N=90 "//names(n))
  enddo
end subroutine test_nodal_f_nodes

!> Phase corrections: zero at N=0 and 180, extreme at 90 and 270 with opposite signs.
subroutine test_nodal_u(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: amp(NC) ! Phase amplitude at N=90 [degrees] (Kowalik and Luick Table I.6)
  real :: f, u ! Nodal factor [nondim] and phase [rad]
  integer :: n
  amp = [ -2.1, 0.0, -2.1, -17.7, -8.9, 10.8, 0.0, 10.8, -23.7, 0.0 ]
  do n = 1, NC
    call nodal_fu(names(n), 0.0, f, u)
    call check_real(error, u, 0.0, thr=1.0e-14, more="u at N=0 "//names(n))
    call nodal_fu(names(n), PI, f, u)
    call check_real(error, u, 0.0, thr=1.0e-14, more="u at N=180 "//names(n))
    call nodal_fu(names(n), 0.5 * PI, f, u)
    call check_real(error, u, amp(n) * DEG, thr=1.0e-14, more="u at N=90 "//names(n))
    call nodal_fu(names(n), 1.5 * PI, f, u)
    call check_real(error, u, -amp(n) * DEG, thr=1.0e-14, more="u at N=270 "//names(n))
  enddo
end subroutine test_nodal_u

!> f and u are periodic in N with period 2 pi.
subroutine test_nodal_periodic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: f0, u0, f1, u1 ! Nodal factors [nondim] and phases [rad]
  integer :: n, k
  do n = 1, NC
    do k = 0, 7
      call nodal_fu(names(n), 0.4 + 0.7 * real(k), f0, u0)
      call nodal_fu(names(n), (0.4 + 0.7 * real(k)) + 2.0 * PI, f1, u1)
      ! cos/sin of arguments differing by 2 pi agree to a few ulp (arguments below 10 rad)
      call check_real(error, f1, f0, thr=1.0e-14, more="f periodic "//names(n))
      call check_real(error, u1, u0, thr=1.0e-14, more="u periodic "//names(n))
    enddo
  enddo
end subroutine test_nodal_periodic

!> Solar constituents are unmodulated, and constituents sharing a nodal group are identical.
subroutine test_nodal_shared(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: f, u, f2, u2 ! Nodal factors [nondim] and phases [rad]
  integer :: k
  real :: N ! Node longitude [rad]
  do k = 0, 12
    N = 0.5 * real(k)
    call nodal_fu("S2", N, f, u)
    call check_real(error, f, 1.0, thr=0.0, more="S2 f")
    call check_real(error, u, 0.0, thr=0.0, more="S2 u")
    call nodal_fu("P1", N, f, u)
    call check_real(error, f, 1.0, thr=0.0, more="P1 f")
    call check_real(error, u, 0.0, thr=0.0, more="P1 u")
    call nodal_fu("M2", N, f, u) ; call nodal_fu("N2", N, f2, u2)
    call check_real(error, f2, f, thr=0.0, more="N2 f = M2 f")
    call check_real(error, u2, u, thr=0.0, more="N2 u = M2 u")
    call nodal_fu("O1", N, f, u) ; call nodal_fu("Q1", N, f2, u2)
    call check_real(error, f2, f, thr=0.0, more="Q1 f = O1 f")
    call check_real(error, u2, u, thr=0.0, more="Q1 u = O1 u")
    call nodal_fu("MM", N, f, u)
    call check_real(error, u, 0.0, thr=0.0, more="MM u")
  enddo
end subroutine test_nodal_shared

!> The amplitude factors f and phase corrections u of Schureman (1958) for the lunar constituents, as functions of
!! the node longitude N.  The fits in Table I.6 of Kowalik and Luick, which the source uses, approximate these.
subroutine schureman_fu(constit, N, f, u)
  character(len=2), intent(in)  :: constit !< Tidal constituent: M2, O1, MF, MM, K1 or K2
  real,             intent(in)  :: N       !< Longitude of the ascending node of the moon [rad]
  real,             intent(out) :: f       !< Amplitude factor [nondim]
  real,             intent(out) :: u       !< Phase correction [rad]
  ! Local variables
  real :: om, inc ! Obliquity of the ecliptic and inclination of the lunar orbit to the ecliptic [rad]
  real :: I_lun   ! Inclination of the lunar orbit to the equator [rad]
  real :: a, b    ! Half sums and differences of angles, (N - xi + nu) / 2 and (N - xi - nu) / 2 [rad]
  real :: nu, xi  ! Right ascension of the lunar intersection and longitude in the moon's orbit of it [rad]
  om = 23.452 * DEG ; inc = 5.145 * DEG ! Schureman (1958) obliquity and lunar orbit inclination
  ! Schureman (1958) eq. 191 and 78: cos I = cos(om) cos(inc) - sin(om) sin(inc) cos(N)
  I_lun = acos((cos(om) * cos(inc)) - (sin(om) * sin(inc) * cos(N)))
  ! Napier's analogies for the spherical triangle of the equator, ecliptic and lunar orbit give nu and xi
  a = atan2(cos(0.5 * (om - inc)) * sin(0.5 * N), cos(0.5 * (om + inc)) * cos(0.5 * N))
  b = atan2(sin(0.5 * (om - inc)) * sin(0.5 * N), sin(0.5 * (om + inc)) * cos(0.5 * N))
  nu = a - b ; xi = N - (a + b)
  ! Schureman (1958) Table 2, with his formulas 227 and 235 for f of K1 and K2
  select case (constit)
    case ("M2")
      f = cos(0.5 * I_lun)**4 / 0.9154 ; u = 2.0 * (xi - nu)
    case ("O1")
      f = (sin(I_lun) * cos(0.5 * I_lun)**2) / 0.3800 ; u = 2.0 * xi - nu
    case ("MF")
      f = sin(I_lun)**2 / 0.1578 ; u = -2.0 * xi
    case ("MM")
      f = (2.0 / 3.0 - sin(I_lun)**2) / 0.5021 ; u = 0.0
    case ("K1")
      f = sqrt((0.8965 * sin(2.0 * I_lun)**2 + 0.6001 * sin(2.0 * I_lun) * cos(nu)) + 0.1006)
      u = -atan2(sin(2.0 * I_lun) * sin(nu), sin(2.0 * I_lun) * cos(nu) + 0.3347)
    case ("K2")
      f = sqrt((19.0444 * sin(I_lun)**4 + 2.7702 * sin(I_lun)**2 * cos(2.0 * nu)) + 0.0981)
      u = -atan2(sin(I_lun)**2 * sin(2.0 * nu), sin(I_lun)**2 * cos(2.0 * nu) + 0.0727)
    case default
      f = 1.0 ; u = 0.0
  end select
end subroutine schureman_fu

!> The fits used for the nodal terms agree with Schureman's formulas over a full cycle of N, to within the
!! accuracy of the fits.  The phase corrections reach 24 degrees, so this confirms the signs and sizes of all
!! the coefficients.  N2 and Q1 share the terms of M2 and O1 (test_nodal_shared).
subroutine test_nodal_schureman(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: NS = 6 ! The number of constituents compared
  character(len=2), parameter :: cn(NS) = [ "M2", "O1", "MF", "MM", "K1", "K2" ] ! Constituent names
  real :: tol_f(NS) ! Tolerances for f [nondim]
  real :: tol_u(NS) ! Tolerances for u [degrees]
  real :: f, u, f_sch, u_sch ! Nodal factors [nondim] and phases [rad] from the source and from Schureman
  real :: df_max, du_max ! Largest differences of f [nondim] and of u [rad] over the cycle
  real :: N ! Node longitude [rad]
  integer :: n_c, k
  ! The largest differences over a 1-degree grid of N are, for f, 0.00083 (M2), 0.0163 (O1), 0.00515 (MF),
  ! 0.00147 (MM), 0.00929 (K1) and 0.00926 (K2), and for u 0.041, 1.504, 3.023, 0, 0.714 and 0.689 degrees.
  ! These are the errors of the one-term fits in the table; the tolerances are a little above them.
  tol_f = [ 0.0009, 0.017, 0.0055, 0.0016, 0.0097, 0.0097 ]
  tol_u = [ 0.045, 1.55, 3.1, 0.0, 0.75, 0.72 ]
  do n_c = 1, NS
    df_max = 0.0 ; du_max = 0.0
    do k = 0, 359
      N = real(k) * DEG
      call nodal_fu(cn(n_c), N, f, u)
      call schureman_fu(cn(n_c), N, f_sch, u_sch)
      df_max = max(df_max, abs(f - f_sch))
      du_max = max(du_max, abs(wrap(u - u_sch)))
    enddo
    call check_real(error, df_max, 0.0, thr=tol_f(n_c), more="max |f - f_Schureman| over N for "//cn(n_c))
    call check_real(error, du_max / DEG, 0.0, thr=tol_u(n_c), more="max |u - u_Schureman| [deg] over N for "//cn(n_c))
  enddo
end subroutine test_nodal_schureman

end module MOM_tidal_forcing_tests
