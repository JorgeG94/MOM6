! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the spherical harmonic transforms in MOM_spherical_harmonics.
!!
!! The tests use the shared grid of the test fixture, which the driver sets to be a global spherical grid of 96 x 48
!! cells of 3.75 degrees.  The expected values are the real spherical harmonics with the normalization of the
!! module, P_nm(t) {cos,sin}(m lon), where t is the colatitude and 2 pi times the integral of P_nm(t)**2 sin(t) dt
!! from 0 to pi is 1 (so the integral of the square of each harmonic over the sphere is 1 for m=0 and 1/2 for m>0),
!! with no Condon-Shortley phase.  With c = cos(t) and s = sin(t) these are
!!   P_00 = sqrt(1/(4 pi)),                  P_10 = sqrt(3/(4 pi)) c,             P_11 = sqrt(3/(8 pi)) s,
!!   P_20 = sqrt(5/(16 pi)) (3c^2 - 1),      P_21 = sqrt(15/(8 pi)) s c,          P_22 = sqrt(15/(32 pi)) s^2,
!!   P_30 = sqrt(7/(16 pi)) (5c^3 - 3c),     P_31 = sqrt(21/(64 pi)) s (5c^2 - 1),
!!   P_32 = sqrt(105/(32 pi)) s^2 c,         P_33 = sqrt(35/(64 pi)) s^3,
!!   P_40 = 3/16 sqrt(1/pi) (35c^4 - 30c^2 + 3),  P_41 = 3/8 sqrt(5/pi) s (7c^3 - 3c),
!!   P_42 = 3/8 sqrt(5/(2 pi)) s^2 (7c^2 - 1),    P_43 = 3/8 sqrt(35/pi) s^3 c,   P_44 = 3/16 sqrt(35/(2 pi)) s^4.
!! The inverse transform is a sum of these harmonics, with weight 2 for order m > 0, so it is checked pointwise to
!! roundoff.  The forward transform is a sum over the cells of the grid of the field times each harmonic times the
!! area of the cell, so it is checked against the exact integrals with the tolerance of the midpoint rule in
!! latitude.  The sum is exact in longitude for these orders, but the area of a cell of the spherical grid is the
!! product of its widths, R^2 cos(lat) dlon dlat, so the areas add up to the area of the sphere times
!! (dlat/2)/sin(dlat/2) = 1 + dlat**2/24 + ... = 1 + 1.785e-4.  This is the midpoint rule for the integral of cos(lat)
!! in latitude, and its error is largest for the order m=0, whose integrands do not vanish at the poles.
!!
!! Each test uses its own control structure and does not reuse it after spherical_harmonics_end: that routine leaves
!! the control structure marked as initialized, so a second call to spherical_harmonics_init returns at once and the
!! next transform reads deallocated arrays and crashes (#313).  The transforms are only called with
!! Nd <= SAL_HARMONICS_DEGREE, because nothing checks that Nd is in range and a larger Nd reads outside the arrays
!! of the control structure (#314).
!!
!! The drivers run on one PE only: the test fixture is not safe on several PEs (every PE writes the same parameter
!! file), so the calls of sum_across_PEs and the layout invariance of the reproducing sums are not tested here.
module MOM_spherical_harmonics_tests

use MOM_spherical_harmonics, only : spherical_harmonics_init, spherical_harmonics_end, order2index, calc_lmax
use MOM_spherical_harmonics, only : spherical_harmonics_forward, spherical_harmonics_inverse, sht_CS
use MOM_grid, only : ocean_grid_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail, to_string
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

real, parameter :: PI = 4.0 * atan(1.0) !< 3.14159... [nondim]
real, parameter :: DEG = PI / 180.0 !< Converts degrees to radians [rad degree-1]
real, parameter :: DLAT = 3.75 * DEG !< The width in latitude of the cells of the grid of the drivers [rad]
integer, parameter :: Nd = 4 !< The maximum degree of the transforms in the tests [nondim]
integer, parameter :: Lm = 15 !< The number of harmonics for degree Nd, (Nd+1)*(Nd+2)/2 [nondim]
integer, parameter :: Lm2 = 6 !< The number of harmonics for degree 2 [nondim]
!> The tolerance for the error of the midpoint rule in latitude in the forward transform of harmonics of order m=0
!! and degree up to 4 with a coefficient of order 1 [nondim].  The rule has an error of (dlat**2/24) times the
!! derivatives of the integrand at the poles.  The largest errors measured on the grid of the drivers are 1.6e-3 in
!! the transforms of single harmonics and 1.3e-3 in the round trip.
real, parameter :: rule_tol0 = 2.0e-3
!> The tolerance for the error of the midpoint rule in latitude in the forward transform of harmonics of order m>0
!! and degree up to 4 with a coefficient of order 1 [nondim].  The integrands vanish at the poles as sin(t)**(2m+1),
!! so the error is of order dlat**4 or smaller.  The largest errors measured on the grid of the drivers are 3.0e-6
!! in the transforms of single harmonics and 1.4e-6 in the round trip.
real, parameter :: rule_tol1 = 1.0e-5
!> The tolerance for roundoff in a sum over the cells of coefficients of order 1 [nondim]
real, parameter :: sum_tol = 1.0e-13

contains

!> Collect the spherical harmonics tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("number and index of the harmonics", test_indices), &
    new_unittest("inverse transform of every harmonic", test_inverse_known), &
    new_unittest("forward transform of low degree harmonics", test_forward_known), &
    new_unittest("forward transform of every harmonic", test_forward_all), &
    new_unittest("forward transform of the constant", test_forward_constant), &
    new_unittest("round trip of a band-limited field", test_round_trip), &
    new_unittest("reduced degree transforms", test_reduced_degree), &
    new_unittest("reproducing sums and rescaling", test_reproducing), &
    new_unittest("reproducing sums of cancelling large values", test_reproducing_cancel), &
    new_unittest("reproducing sums of a field without symmetries", test_reproducing_general) ]
end subroutine collect_tests

!> The index of the harmonic of degree n and order m, when the maximum degree is Nmax [nondim]
integer function idx(n, m, Nmax)
  integer, intent(in) :: n    !< The degree [nondim]
  integer, intent(in) :: m    !< The order [nondim]
  integer, intent(in) :: Nmax !< The maximum degree [nondim]
  idx = order2index(m, Nmax) + (n - m)
end function idx

!> The closed form of the normalized associated Legendre function of degree n <= 4 and order m, as in the
!! description of this module [nondim]
real function legendre(n, m, c, s)
  integer, intent(in) :: n !< The degree, 0 to 4 [nondim]
  integer, intent(in) :: m !< The order, 0 to n [nondim]
  real,    intent(in) :: c !< The cosine of colatitude [nondim]
  real,    intent(in) :: s !< The sine of colatitude [nondim]

  select case (10*n + m)
    case (0) ; legendre = sqrt(1.0/(4.0*PI))
    case (10) ; legendre = sqrt(3.0/(4.0*PI)) * c
    case (11) ; legendre = sqrt(3.0/(8.0*PI)) * s
    case (20) ; legendre = sqrt(5.0/(16.0*PI)) * (3.0*c**2 - 1.0)
    case (21) ; legendre = sqrt(15.0/(8.0*PI)) * (s * c)
    case (22) ; legendre = sqrt(15.0/(32.0*PI)) * s**2
    case (30) ; legendre = sqrt(7.0/(16.0*PI)) * (5.0*c**3 - 3.0*c)
    case (31) ; legendre = sqrt(21.0/(64.0*PI)) * (s * (5.0*c**2 - 1.0))
    case (32) ; legendre = sqrt(105.0/(32.0*PI)) * (s**2 * c)
    case (33) ; legendre = sqrt(35.0/(64.0*PI)) * s**3
    case (40) ; legendre = (3.0/16.0) * sqrt(1.0/PI) * ((35.0*c**4 - 30.0*c**2) + 3.0)
    case (41) ; legendre = (3.0/8.0) * sqrt(5.0/PI) * (s * (7.0*c**3 - 3.0*c))
    case (42) ; legendre = (3.0/8.0) * sqrt(5.0/(2.0*PI)) * (s**2 * (7.0*c**2 - 1.0))
    case (43) ; legendre = (3.0/8.0) * sqrt(35.0/PI) * (s**3 * c)
    case (44) ; legendre = (3.0/16.0) * sqrt(35.0/(2.0*PI)) * s**4
    case default ; legendre = 0.0 ! This is not used.
  end select
end function legendre

!> Set var to the harmonic of degree n and order m on the compute domain, with the cosine (part=1) or sine
!! (part=2) factor in longitude, times the factor fac, and to 0 in the halos.
subroutine set_harmonic(G, n, m, part, fac, var)
  type(ocean_grid_type), intent(in)  :: G    !< The ocean's grid structure
  integer,               intent(in)  :: n    !< The degree [nondim]
  integer,               intent(in)  :: m    !< The order [nondim]
  integer,               intent(in)  :: part !< 1 for the cosine factor or 2 for the sine factor [nondim]
  real,                  intent(in)  :: fac  !< A factor for the harmonic [nondim]
  real,                  intent(inout) :: var(G%isd:,G%jsd:) !< The harmonic [nondim]
  ! Local variables
  real :: ct, st, lon ! The cosine and sine of colatitude [nondim] and the longitude [rad]
  integer :: i, j

  var(:,:) = 0.0
  do j=G%jsc,G%jec ; do i=G%isc,G%iec
    ct = sin(G%geoLatT(i,j) * DEG) ; st = cos(G%geoLatT(i,j) * DEG) ; lon = G%geoLonT(i,j) * DEG
    if (part == 1) then
      var(i,j) = fac * legendre(n, m, ct, st) * cos(real(m) * lon)
    else
      var(i,j) = fac * legendre(n, m, ct, st) * sin(real(m) * lon)
    endif
  enddo ; enddo
end subroutine set_harmonic

!> Check that a field matches the expected field to within an absolute tolerance at every point of the compute
!! domain, with one failure message that gives the number of mismatches and the largest difference.
subroutine check_field(error, G, var, expect, thr, more)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(ocean_grid_type), intent(in) :: G      !< The ocean's grid structure
  real,                  intent(in) :: var(G%isd:,G%jsd:)    !< The field being tested [A]
  real,                  intent(in) :: expect(G%isd:,G%jsd:) !< The expected field [A]
  real,                  intent(in) :: thr    !< The absolute tolerance [A]
  character(len=*),      intent(in) :: more   !< Context added to any failure message
  ! Local variables
  real :: diff, max_diff ! A difference and the largest difference [A]
  integer :: i, j, n_bad

  n_bad = 0 ; max_diff = 0.0
  do j=G%jsc,G%jec ; do i=G%isc,G%iec
    diff = abs(var(i,j) - expect(i,j))
    if (.not.(diff <= thr)) n_bad = n_bad + 1  ! This is true for a NaN.
    if (diff > max_diff) max_diff = diff
  enddo ; enddo
  if (n_bad > 0) call fail(error, "Field mismatch", to_string(n_bad)//" points differ by more than "// &
                           to_string(thr)//", the largest difference is "//to_string(max_diff), more)
end subroutine check_field

!> The tolerance for the forward transform of an integrand of order m with a coefficient of order 1 [nondim]
real function rule_tol(m)
  integer, intent(in) :: m !< The order [nondim]
  rule_tol = rule_tol1 ; if (m == 0) rule_tol = rule_tol0
end function rule_tol

!> Check the number of harmonics and the order of their indices: the harmonics are stored for each order m in
!! turn, with degree n=m,...,Nd, so the index of order m+1 follows that of order m by Nd+1-m.
subroutine test_indices(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer :: Nmax, m, n_count

  do Nmax=0,6
    call check(error, calc_lmax(Nmax), ((Nmax+1)*(Nmax+2))/2, more="number of harmonics for degree "//to_string(Nmax))
    call check(error, order2index(0, Nmax), 1, more="first index for degree "//to_string(Nmax))
    n_count = 0
    do m=0,Nmax
      call check(error, order2index(m, Nmax), n_count + 1, &
                 more="index of order "//to_string(m)//" for degree "//to_string(Nmax))
      n_count = n_count + (Nmax + 1 - m)
    enddo
    call check(error, n_count, calc_lmax(Nmax), more="sum of harmonics over orders for degree "//to_string(Nmax))
  enddo
end subroutine test_indices

!> The inverse transform of a single unit coefficient is the corresponding harmonic, times 2 for m>0, for each of
!! the 15 harmonics up to degree 4 with its cosine and sine coefficients.  The sine coefficients of order 0
!! multiply sin(0) = 0.
subroutine test_inverse_known(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sht_CS) :: sht ! The spherical harmonics control structure
  real, allocatable :: var(:,:), expect(:,:) ! The harmonic from the transform and its exact value [nondim]
  real :: Re(Lm), Im(Lm) ! The coefficients [nondim]
  real :: m_fac ! The weight of the harmonic in the inverse transform [nondim]
  integer :: m, n, part

  call test_fixture_init(fx, "sht_inverse", [character(len=40) :: "SAL_HARMONICS_DEGREE = 4"])
  call spherical_harmonics_init(fx%G, fx%PF, sht)
  allocate(var(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), expect(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))

  do m=0,Nd ; do n=m,Nd ; do part=1,2
    Re(:) = 0.0 ; Im(:) = 0.0
    if (part == 1) then ; Re(idx(n,m,Nd)) = 1.0 ; else ; Im(idx(n,m,Nd)) = 1.0 ; endif
    m_fac = 2.0 ; if (m == 0) m_fac = 1.0
    call set_harmonic(fx%G, n, m, part, m_fac, expect)
    call spherical_harmonics_inverse(fx%G, sht, Re, Im, var)
    call check_field(error, fx%G, var, expect, thr=1.0e-13, more="inverse of unit "// &
                     trim(merge("cosine", "sine  ", part==1))//" coefficient n="//to_string(n)//" m="//to_string(m))
  enddo ; enddo ; enddo

  call spherical_harmonics_end(sht)
  call test_fixture_end(fx)
end subroutine test_inverse_known

!> The forward transform of a function is the integral over the sphere of its product with each normalized harmonic
!! (cosine and sine factors without the factor of 2 of the inverse transform), which is evaluated here analytically.
subroutine test_forward_known(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sht_CS) :: sht ! The spherical harmonics control structure
  real, allocatable :: var(:,:) ! The field to transform [nondim]
  real :: Re(Lm), Im(Lm) ! The coefficients [nondim]
  real :: ct, st, lon ! The cosine and sine of colatitude and the longitude [nondim], [rad]
  integer :: i, j, c

  call test_fixture_init(fx, "sht_forward", [character(len=40) :: "SAL_HARMONICS_DEGREE = 4"])
  call spherical_harmonics_init(fx%G, fx%PF, sht)
  allocate(var(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  var(:,:) = 0.0

  do c=1,6
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      ct = sin(fx%G%geoLatT(i,j) * DEG) ; st = cos(fx%G%geoLatT(i,j) * DEG) ; lon = fx%G%geoLonT(i,j) * DEG
      select case (c)
        case (1) ; var(i,j) = ct                          ! Y_10 / sqrt(3/(4 pi))
        case (2) ; var(i,j) = st * cos(lon)               ! Y_11 (cosine) / sqrt(3/(8 pi))
        case (3) ; var(i,j) = st * sin(lon)               ! Y_11 (sine) / sqrt(3/(8 pi))
        case (4) ; var(i,j) = 3.0*ct**2 - 1.0             ! Y_20 / sqrt(5/(16 pi))
        case (5) ; var(i,j) = st * ct * cos(lon)          ! Y_21 (cosine) / sqrt(15/(8 pi))
        case (6) ; var(i,j) = st**2 * sin(2.0*lon)        ! Y_22 (sine) / sqrt(15/(32 pi))
      end select
    enddo ; enddo
    call spherical_harmonics_forward(fx%G, sht, var, Re, Im)
    select case (c)
      case (1)
        ! The integral of cos(t)**2 over the sphere is 4 pi / 3
        call check_real(error, Re(idx(1,0,Nd)), sqrt(3.0/(4.0*PI)) * (4.0*PI/3.0), rel=.true., thr=rule_tol0, &
                        more="forward S_10 of cos(colatitude)")
      case (2)
        call check_real(error, Re(idx(1,1,Nd)), sqrt(3.0/(8.0*PI)) * (4.0*PI/3.0), rel=.true., thr=rule_tol1, &
                        more="forward S_11 cosine of sin(colatitude)*cos(lon)")
        call check_real(error, Im(idx(1,1,Nd)), 0.0, thr=1.0e-12, more="forward S_11 sine of a cosine")
      case (3)
        call check_real(error, Im(idx(1,1,Nd)), sqrt(3.0/(8.0*PI)) * (4.0*PI/3.0), rel=.true., thr=rule_tol1, &
                        more="forward S_11 sine of sin(colatitude)*sin(lon)")
        call check_real(error, Re(idx(1,1,Nd)), 0.0, thr=1.0e-12, more="forward S_11 cosine of a sine")
      case (4)
        ! The integral of (3 cos(t)**2 - 1)**2 over the sphere is 4 pi * 4/5
        call check_real(error, Re(idx(2,0,Nd)), sqrt(5.0/(16.0*PI)) * (4.0*PI*0.8), rel=.true., thr=rule_tol0, &
                        more="forward S_20")
      case (5)
        ! The integral of (sin(t) cos(t) cos(lon))**2 over the sphere is (4/15) * pi
        call check_real(error, Re(idx(2,1,Nd)), sqrt(15.0/(8.0*PI)) * (4.0*PI/15.0), rel=.true., thr=rule_tol1, &
                        more="forward S_21 cosine")
      case (6)
        ! The integral of (sin(t)**2 sin(2 lon))**2 over the sphere is (16/15) * pi
        call check_real(error, Im(idx(2,2,Nd)), sqrt(15.0/(32.0*PI)) * (16.0*PI/15.0), rel=.true., thr=rule_tol1, &
                        more="forward S_22 sine")
    end select
    ! The coefficients of the other harmonics that are orthogonal to the field are small, and the
    ! imaginary part of the m=0 modes is exactly zero because sin(0)=0.
    call check_real_array(error, Im(1:idx(Nd,0,Nd)), [(0.0, i=1,idx(Nd,0,Nd))], thr=1.0e-12, &
                          more="the sine coefficients of order 0 are zero")
  enddo

  call spherical_harmonics_end(sht)
  call test_fixture_end(fx)
end subroutine test_forward_known

!> The forward transform of each of the 15 harmonics up to degree 4, with its cosine or sine factor, is 1 (m=0) or
!! 1/2 (m>0) in its own coefficient and 0 in all the others, to the accuracy of the midpoint rule for coefficients
!! of the same order and to roundoff for the others.
subroutine test_forward_all(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sht_CS) :: sht ! The spherical harmonics control structure
  real, allocatable :: var(:,:) ! The field to transform [nondim]
  real :: Re(Lm), Im(Lm) ! The coefficients [nondim]
  real :: Re_x(Lm), Im_x(Lm) ! The exact coefficients [nondim]
  integer :: m, n, part, m2, n2, l2

  call test_fixture_init(fx, "sht_forward_all", [character(len=40) :: "SAL_HARMONICS_DEGREE = 4"])
  call spherical_harmonics_init(fx%G, fx%PF, sht)
  allocate(var(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))

  do m=0,Nd ; do n=m,Nd ; do part=1,2
    if ((m == 0) .and. (part == 2)) cycle  ! This harmonic is 0.
    call set_harmonic(fx%G, n, m, part, 1.0, var)
    call spherical_harmonics_forward(fx%G, sht, var, Re, Im)
    Re_x(:) = 0.0 ; Im_x(:) = 0.0
    if (part == 1) then
      Re_x(idx(n,m,Nd)) = 0.5 ; if (m == 0) Re_x(idx(n,m,Nd)) = 1.0
    else
      Im_x(idx(n,m,Nd)) = 0.5
    endif
    do m2=0,Nd ; do n2=m2,Nd
      l2 = idx(n2, m2, Nd)
      call check_real(error, Re(l2), Re_x(l2), thr=rule_tol(m2), more="cosine coefficient n="//to_string(n2)// &
                      " m="//to_string(m2)//" of the "//trim(merge("cosine", "sine  ", part==1))// &
                      " harmonic n="//to_string(n)//" m="//to_string(m))
      call check_real(error, Im(l2), Im_x(l2), thr=rule_tol(m2), more="sine coefficient n="//to_string(n2)// &
                      " m="//to_string(m2)//" of the "//trim(merge("cosine", "sine  ", part==1))// &
                      " harmonic n="//to_string(n)//" m="//to_string(m))
    enddo ; enddo
  enddo ; enddo ; enddo

  call spherical_harmonics_end(sht)
  call test_fixture_end(fx)
end subroutine test_forward_all

!> The forward transform of a constant field c is c*sqrt(4 pi) times the sum of the areas of the cells divided by the
!! area of the sphere in the (0,0) harmonic, and the other harmonics are orthogonal to it to the accuracy of the
!! midpoint rule in latitude, or to roundoff for the orders m>0.
subroutine test_forward_constant(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sht_CS) :: sht ! The spherical harmonics control structure
  real, allocatable :: var(:,:) ! The field to transform [nondim]
  real :: Re(Lm), Im(Lm) ! The coefficients [nondim]
  integer :: m, n

  call test_fixture_init(fx, "sht_constant", [character(len=40) :: "SAL_HARMONICS_DEGREE = 4"])
  call spherical_harmonics_init(fx%G, fx%PF, sht)
  allocate(var(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  var(:,:) = 3.0

  call spherical_harmonics_forward(fx%G, sht, var, Re, Im)
  ! The areas of the cells add up to the area of the sphere times (dlat/2)/sin(dlat/2) = 1 + 1.785e-4.
  call check_real(error, Re(1), 3.0 * sqrt(4.0*PI) * ((0.5*DLAT) / sin(0.5*DLAT)), rel=.true., thr=1.0e-13, &
                  more="S_00 of a constant")
  do m=0,Nd ; do n=m,Nd
    if (n == 0) cycle
    ! Odd degrees cancel by symmetry, even degrees of order 0 are small because of the midpoint rule (the field is
    ! 3 sqrt(4 pi) = 10.6 times Y_00, and the largest of these coefficients is 5.7e-3, for n=4), and the orders m>0
    ! vanish in the sum in longitude.
    if (m == 0) then
      call check_real(error, Re(idx(n,m,Nd)), 0.0, thr=1.0e-2, &
                      more="orthogonality of a constant to harmonic n="//to_string(n)//" m=0")
    else
      call check_real(error, Re(idx(n,m,Nd)), 0.0, thr=1.0e-12, &
                      more="orthogonality of a constant to harmonic n="//to_string(n)//" m="//to_string(m))
    endif
    call check_real(error, Im(idx(n,m,Nd)), 0.0, thr=1.0e-12, &
                    more="sine coefficient of a constant, n="//to_string(n)//" m="//to_string(m))
  enddo ; enddo

  call spherical_harmonics_end(sht)
  call test_fixture_end(fx)
end subroutine test_forward_constant

!> A field built by the inverse transform from arbitrary coefficients of degree up to Nd is returned
!! to those coefficients by the forward transform, to the accuracy of the midpoint rule: the harmonics
!! are orthonormal for the weighted sum.
subroutine test_round_trip(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sht_CS) :: sht ! The spherical harmonics control structure
  real, allocatable :: var(:,:) ! The field [nondim]
  real :: Re(Lm), Im(Lm) ! The coefficients to invert [nondim]
  real :: Re2(Lm), Im2(Lm) ! The coefficients of the forward transform [nondim]
  integer :: l, m, n

  call test_fixture_init(fx, "sht_roundtrip", [character(len=40) :: "SAL_HARMONICS_DEGREE = 4"])
  call spherical_harmonics_init(fx%G, fx%PF, sht)
  allocate(var(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))

  do m=0,Nd ; do n=m,Nd
    l = idx(n, m, Nd)
    Re(l) = 1.0 / real(1 + n + 2*m) ; Im(l) = 0.5 / real(2 + n)
    if (m == 0) Im(l) = 0.0
  enddo ; enddo
  call spherical_harmonics_inverse(fx%G, sht, Re, Im, var)
  call spherical_harmonics_forward(fx%G, sht, var, Re2, Im2)
  ! The weight of 2 of the inverse transform for m>0 cancels the factor 1/2 of the integral of cos(m lon)**2.
  do m=0,Nd ; do n=m,Nd
    l = idx(n, m, Nd)
    call check_real(error, Re2(l), Re(l), thr=rule_tol(m), &
                    more="round trip cosine coefficient n="//to_string(n)//" m="//to_string(m))
    call check_real(error, Im2(l), Im(l), thr=rule_tol(m), &
                    more="round trip sine coefficient n="//to_string(n)//" m="//to_string(m))
  enddo ; enddo

  call spherical_harmonics_end(sht)
  call test_fixture_end(fx)
end subroutine test_round_trip

!> Transforms to a degree below the maximum degree of the module use the same harmonics, stored with a
!! different index.
subroutine test_reduced_degree(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sht_CS) :: sht ! The spherical harmonics control structure
  real, allocatable :: var(:,:), var_r(:,:), var_p(:,:) ! The field, its inverse transform to degree 2 and
                                          ! the inverse transform of the degree 2 coefficients to degree Nd [nondim]
  real :: Re(Lm), Im(Lm) ! The coefficients of the transform to degree Nd [nondim]
  real :: Re2(Lm2), Im2(Lm2) ! The coefficients of the transform to degree 2 [nondim]
  real :: Re_p(Lm), Im_p(Lm) ! The coefficients with those above degree 2 removed [nondim]
  integer :: i, j, m, n

  call test_fixture_init(fx, "sht_reduced", [character(len=40) :: "SAL_HARMONICS_DEGREE = 4"])
  call spherical_harmonics_init(fx%G, fx%PF, sht)
  allocate(var(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), var_r(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  allocate(var_p(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  var(:,:) = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    var(i,j) = 2.0 + sin(fx%G%geoLatT(i,j)*DEG) + cos(fx%G%geoLatT(i,j)*DEG)**2 * cos(2.0*fx%G%geoLonT(i,j)*DEG) &
               + 0.3 * cos(fx%G%geoLatT(i,j)*DEG)**4 * sin(4.0*fx%G%geoLonT(i,j)*DEG)
  enddo ; enddo

  call spherical_harmonics_forward(fx%G, sht, var, Re, Im)
  call spherical_harmonics_forward(fx%G, sht, var, Re2, Im2, Nd=2)
  Re_p(:) = 0.0 ; Im_p(:) = 0.0
  do m=0,2 ; do n=m,2
    call check_real(error, Re2(idx(n,m,2)), Re(idx(n,m,Nd)), thr=1.0e-12, &
                    more="degree 2 cosine coefficient n="//to_string(n)//" m="//to_string(m))
    call check_real(error, Im2(idx(n,m,2)), Im(idx(n,m,Nd)), thr=1.0e-12, &
                    more="degree 2 sine coefficient n="//to_string(n)//" m="//to_string(m))
    Re_p(idx(n,m,Nd)) = Re(idx(n,m,Nd)) ; Im_p(idx(n,m,Nd)) = Im(idx(n,m,Nd))
  enddo ; enddo

  ! The inverse to degree 2 of the degree 2 coefficients is the inverse to degree Nd with the others set to 0.
  call spherical_harmonics_inverse(fx%G, sht, Re2, Im2, var_r, Nd=2)
  call spherical_harmonics_inverse(fx%G, sht, Re_p, Im_p, var_p)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    call check_real(error, var_r(i,j), var_p(i,j), thr=1.0e-12, more="inverse transform to degree 2")
  enddo ; enddo

  call spherical_harmonics_end(sht)
  call test_fixture_end(fx)
end subroutine test_reduced_degree

!> The forward transform with reproducing sums agrees with the simple sums to roundoff, and with the field
!! multiplied by 2**(-200) and tmp_scale = 2**200, the coefficients are exactly 2**(-200) times as large.  Without
!! tmp_scale, the terms of the sums would be below the resolution of the reproducing sums, which is about 2**(-138).
subroutine test_reproducing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx, fxr ! The test fixtures, with simple and reproducing sums
  type(sht_CS) :: sht, shtr ! The spherical harmonics control structures
  real, allocatable :: var(:,:), var_s(:,:) ! The field [a] and the field in units 2**200 times smaller [A]
  real :: Re(Lm), Im(Lm) ! The coefficients with simple sums [a]
  real :: Rer(Lm), Imr(Lm) ! The coefficients with reproducing sums [a]
  real :: Res(Lm), Ims(Lm) ! The coefficients with reproducing sums, rescaled [A]
  real, parameter :: sc = 2.0**(-200) ! The ratio of the units of var_s to the units of var [A a-1]
  integer :: i, j

  call test_fixture_init(fx, "sht_simple", [character(len=40) :: "SAL_HARMONICS_DEGREE = 4"])
  call test_fixture_init(fxr, "sht_repro", [character(len=40) :: "SAL_HARMONICS_DEGREE = 4", &
                                            "SHT_REPRODUCING_SUM = True"])
  call spherical_harmonics_init(fx%G, fx%PF, sht)
  call spherical_harmonics_init(fxr%G, fxr%PF, shtr)
  allocate(var(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), var_s(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  var(:,:) = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    var(i,j) = 1.5 + sin(fx%G%geoLatT(i,j)*DEG) * cos(fx%G%geoLonT(i,j)*DEG) &
               + 0.4 * cos(fx%G%geoLatT(i,j)*DEG)**2 * sin(3.0*fx%G%geoLonT(i,j)*DEG)
  enddo ; enddo
  var_s(:,:) = sc * var(:,:)

  call spherical_harmonics_forward(fx%G, sht, var, Re, Im)
  call spherical_harmonics_forward(fxr%G, shtr, var, Rer, Imr)
  call spherical_harmonics_forward(fxr%G, shtr, var_s, Res, Ims, tmp_scale=1.0/sc)
  call check_real_array(error, Rer, Re, thr=sum_tol, more="reproducing and simple cosine coefficients")
  call check_real_array(error, Imr, Im, thr=sum_tol, more="reproducing and simple sine coefficients")
  ! Each term of the sums is scaled by a power of 2, so the rescaled sums are identical.
  call check_real_array(error, Res / sc, Rer, more="rescaled reproducing cosine coefficients")
  call check_real_array(error, Ims / sc, Imr, more="rescaled reproducing sine coefficients")

  call spherical_harmonics_end(sht)
  call spherical_harmonics_end(shtr)
  call test_fixture_end(fx)
  call test_fixture_end(fxr)
end subroutine test_reproducing

!> With reproducing sums, the forward transform of a field with 2**60, 1 and -2**60 in three neighbouring cells of
!! a row has the coefficients of order 0 of the 1 alone, as the terms of the two large values have the same weights
!! and cancel exactly.  A simple sum along the row loses the 1.
subroutine test_reproducing_cancel(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(sht_CS) :: sht ! The spherical harmonics control structure
  real, allocatable :: var(:,:), var1(:,:) ! The field with three values and with the 1 alone [nondim]
  real :: Re(Lm), Im(Lm) ! The coefficients of var [nondim]
  real :: Re1(Lm), Im1(Lm) ! The coefficients of var1 [nondim]
  integer :: i0, j0, n

  call test_fixture_init(fx, "sht_cancel", [character(len=40) :: "SAL_HARMONICS_DEGREE = 4", &
                                            "SHT_REPRODUCING_SUM = True"])
  call spherical_harmonics_init(fx%G, fx%PF, sht)
  allocate(var(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed), var1(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  i0 = fx%G%isc + 10 ; j0 = fx%G%jsc + 30
  var(:,:) = 0.0 ; var1(:,:) = 0.0
  var(i0,j0) = 2.0**60 ; var(i0+1,j0) = 1.0 ; var(i0+2,j0) = -2.0**60
  var1(i0+1,j0) = 1.0

  call spherical_harmonics_forward(fx%G, sht, var, Re, Im)
  call spherical_harmonics_forward(fx%G, sht, var1, Re1, Im1)
  ! The reproducing sums are exact sums of the terms, rounded to a resolution far below the size of the terms of
  ! the 1, so the results are identical.
  do n=0,Nd
    if (.not.(abs(Re1(idx(n,0,Nd))) > 1.0e-6)) call fail(error, "The coefficient n="//to_string(n)// &
                    " m=0 of a single cell is too small for the test to be useful")
    call check_real(error, Re(idx(n,0,Nd)), Re1(idx(n,0,Nd)), thr=0.0, &
                    more="cosine coefficient n="//to_string(n)//" m=0 with cancelling large values")
  enddo

  call spherical_harmonics_end(sht)
  call test_fixture_end(fx)
end subroutine test_reproducing_cancel

!> A field without symmetries, 1.5 + sin(0.07 i + 0.05 j), has non-zero coefficients of every degree and order up
!! to 4, which agree with reproducing and with simple sums to roundoff, for the full degree and for a reduced
!! degree Nd.  With reproducing sums, the coefficients of the reduced degree are the sums of the same terms as those
!! of the full degree, so they are identical.
subroutine test_reproducing_general(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx, fxr ! The test fixtures, with simple and reproducing sums
  type(sht_CS) :: sht, shtr ! The spherical harmonics control structures
  real, allocatable :: var(:,:) ! The field [nondim]
  real :: Re(Lm), Im(Lm) ! The coefficients with simple sums [nondim]
  real :: Rer(Lm), Imr(Lm) ! The coefficients with reproducing sums [nondim]
  real :: Re_d(Lm), Im_d(Lm) ! The coefficients to a reduced degree with simple sums [nondim]
  real :: Rer_d(Lm), Imr_d(Lm) ! The coefficients to a reduced degree with reproducing sums [nondim]
  character(len=40) :: ctx ! The degree and order of a coefficient
  integer :: i, j, m, n, l, Nr

  call test_fixture_init(fx, "sht_gen_simple", [character(len=40) :: "SAL_HARMONICS_DEGREE = 4"])
  call test_fixture_init(fxr, "sht_gen_repro", [character(len=40) :: "SAL_HARMONICS_DEGREE = 4", &
                                                "SHT_REPRODUCING_SUM = True"])
  call spherical_harmonics_init(fx%G, fx%PF, sht)
  call spherical_harmonics_init(fxr%G, fxr%PF, shtr)
  allocate(var(fx%G%isd:fx%G%ied, fx%G%jsd:fx%G%jed))
  var(:,:) = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    var(i,j) = 1.5 + sin(0.07*real(i + fx%G%idg_offset) + 0.05*real(j + fx%G%jdg_offset))
  enddo ; enddo

  call spherical_harmonics_forward(fx%G, sht, var, Re, Im)
  call spherical_harmonics_forward(fxr%G, shtr, var, Rer, Imr)
  do m=0,Nd ; do n=m,Nd
    l = idx(n, m, Nd) ; ctx = " n="//to_string(n)//" m="//to_string(m)
    if (.not.(abs(Re(l)) > 1.0e-4)) call fail(error, "The field has too small a cosine coefficient"//trim(ctx))
    if (m > 0) then ; if (.not.(abs(Im(l)) > 1.0e-4)) &
      call fail(error, "The field has too small a sine coefficient"//trim(ctx)) ; endif
    call check_real(error, Rer(l), Re(l), thr=sum_tol, more="reproducing and simple cosine coefficient"//trim(ctx))
    call check_real(error, Imr(l), Im(l), thr=sum_tol, more="reproducing and simple sine coefficient"//trim(ctx))
  enddo ; enddo

  do Nr=0,Nd-1
    Re_d(:) = 0.0 ; Im_d(:) = 0.0 ; Rer_d(:) = 0.0 ; Imr_d(:) = 0.0
    call spherical_harmonics_forward(fx%G, sht, var, Re_d, Im_d, Nd=Nr)
    call spherical_harmonics_forward(fxr%G, shtr, var, Rer_d, Imr_d, Nd=Nr)
    do m=0,Nr ; do n=m,Nr
      l = idx(n, m, Nr) ; ctx = " n="//to_string(n)//" m="//to_string(m)//" Nd="//to_string(Nr)
      call check_real(error, Rer_d(l), Re_d(l), thr=sum_tol, &
                      more="reproducing and simple cosine coefficient"//trim(ctx))
      call check_real(error, Imr_d(l), Im_d(l), thr=sum_tol, &
                      more="reproducing and simple sine coefficient"//trim(ctx))
      call check_real(error, Rer_d(l), Rer(idx(n,m,Nd)), thr=0.0, &
                      more="reproducing cosine coefficient for a reduced and the full degree"//trim(ctx))
      call check_real(error, Imr_d(l), Imr(idx(n,m,Nd)), thr=0.0, &
                      more="reproducing sine coefficient for a reduced and the full degree"//trim(ctx))
    enddo ; enddo
  enddo

  call spherical_harmonics_end(sht)
  call spherical_harmonics_end(shtr)
  call test_fixture_end(fx)
  call test_fixture_end(fxr)
end subroutine test_reproducing_general

end module MOM_spherical_harmonics_tests
