! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the bracketed Newton-bisection eigenvalue solver used in the baroclinic wave speed code.
module MOM_wave_speed_tests

use MOM_wave_speed, only : tridiag_det, bracketed_newton_step, tdma6
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, check_real

implicit none ; private

public :: collect_tests

contains

!> Collect the wave speed solver tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("bracketed newton step edge cases", test_newton_step_edge_cases), &
    new_unittest("uniform stratification modes", test_uniform_stratification_modes), &
    new_unittest("near extremum column convergence", test_near_extremum_column), &
    new_unittest("tridiagonal solver with a lambda that is an exact pole", test_tdma6_exact_pole), &
    new_unittest("tridiagonal solver with 5 rows and a zero pivot in row 3", test_tdma6_five_rows), &
    new_unittest("determinant rescaling leaves the ratio of det to ddet", test_det_rescaling), &
    new_unittest("determinant of an uneven matrix agrees with its pivots", test_det_uneven_matrix), &
    new_unittest("determinant rescaling with nonzero off-diagonals", test_det_rescaling_offdiag), &
    new_unittest("roots of an uneven column agree with the pivot count", test_uneven_column_roots) ]
end subroutine collect_tests

!> Check the edge cases of a single bracketed Newton-bisection step.
subroutine test_newton_step_edge_cases(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: lam_n ! Eigenvalue estimate [s2 m-2]
  real :: dlam ! Eigenvalue update increment [s2 m-2]
  real :: xl_b, xr_b ! Active bracket endpoints [s2 m-2]
  real :: tol_num ! Floating-point comparison tolerance [s2 m-2]
  real :: big_val ! Large finite value near sqrt(huge) to test overflow safety [A]

  tol_num = 100.0 * epsilon(1.0)

  ! 1a. ddet == 0.0 (exact local extremum): must bisect cleanly without NaN
  xl_b = 1.0 ; xr_b = 1.5 ; lam_n = 1.0
  call bracketed_newton_step(lam_n, -1.0, 0.0, .false., 1, xl_b, xr_b, dlam)
  call check_real(error, lam_n, 1.25, more="1a (ddet==0) lam_n", thr=tol_num)
  call check_real(error, dlam, 0.25, more="1a (ddet==0) dlam", thr=tol_num)

  ! 1b. det == 0.0 (exact root, even with ddet == 0.0): must keep lam_n and return dlam == 0
  xl_b = 1.0 ; xr_b = 1.5 ; lam_n = 1.2
  call bracketed_newton_step(lam_n, 0.0, 0.0, .false., 1, xl_b, xr_b, dlam)
  call check_real(error, lam_n, 1.2, more="1b (det==0) lam_n", thr=tol_num)
  call check_real(error, dlam, 0.0, more="1b (det==0) dlam", thr=0.)
  call check_real(error, xl_b, lam_n, more="1b (det==0) xl_b", thr=0.)
  call check_real(error, xr_b, lam_n, more="1b (det==0) xr_b", thr=0.)

  ! 1c. Right overshoot (Newton step +2.0 exceeds xr_b=1.5): must fall back to bisection
  xl_b = 1.0 ; xr_b = 1.5 ; lam_n = 1.0
  call bracketed_newton_step(lam_n, -1.0, 0.5, .false., 1, xl_b, xr_b, dlam)
  call check_real(error, lam_n, 1.25, more="1c (right overshoot) lam_n", thr=tol_num)

  ! 1d. Wrong-sign derivative (Newton step -0.5 exits left of xl_b=1.0): must bisect
  xl_b = 1.0 ; xr_b = 1.5 ; lam_n = 1.0
  call bracketed_newton_step(lam_n, -1.0, -2.0, .false., 1, xl_b, xr_b, dlam)
  call check_real(error, lam_n, 1.25, more="1d (left exit) lam_n", thr=tol_num)

  ! 1e. Well-behaved interior Newton step: must match exact Newton update lam_n - det/ddet
  xl_b = 1.0 ; xr_b = 1.5 ; lam_n = 1.0
  call bracketed_newton_step(lam_n, -0.2, 1.0, .false., 1, xl_b, xr_b, dlam)
  call check_real(error, lam_n, 1.2, more="1e (interior Newton) lam_n", thr=tol_num)
  call check_real(error, dlam, 0.2, more="1e (interior Newton) dlam", thr=tol_num)

  ! 1f. Very large det and ddet, as the rescaled determinant can have: the Newton step must still be taken.
  ! The sign test does not multiply the linearized determinants at the two ends of the bracket.  If it did, the
  ! product would overflow to -Infinity here, which still has the right sign, so this case only shows that
  ! large values give no NaN or spurious bisection.  Case 1h tells a product apart from the sign test.
  big_val = sqrt(huge(1.0))
  xl_b = 1.0 ; xr_b = 1.5 ; lam_n = 1.0
  call bracketed_newton_step(lam_n, -10.0 * big_val, 100.0 * big_val, .false., 1, xl_b, xr_b, dlam)
  call check_real(error, lam_n, 1.1, more="1f (large det and ddet) lam_n", thr=tol_num)

  ! 1g. Active bracket shrinking on itt > 1 (both right and left shrink cases)
  xl_b = 1.0 ; xr_b = 1.5 ; lam_n = 1.3
  call bracketed_newton_step(lam_n, 0.1, 1.0, .false., 2, xl_b, xr_b, dlam)
  call check_real(error, xr_b, 1.3, more="1g-right xr_b", thr=tol_num)
  call check_real(error, lam_n, 1.2, more="1g-right lam_n", thr=tol_num)
  xl_b = 1.0 ; xr_b = 1.5 ; lam_n = 1.2
  call bracketed_newton_step(lam_n, -0.1, 1.0, .false., 2, xl_b, xr_b, dlam)
  call check_real(error, xl_b, 1.2, more="1g-left xl_b", thr=tol_num)
  call check_real(error, lam_n, 1.3, more="1g-left lam_n", thr=tol_num)

  ! 1h. Very small det and ddet: the Newton step to 1.1 must be taken.  The product of the linearized
  ! determinants at the two ends of the bracket, 1e-170 * (-4e-170), would underflow to 0 and give bisection (1.25).
  xl_b = 1.0 ; xr_b = 1.5 ; lam_n = 1.0
  call bracketed_newton_step(lam_n, -1.0e-170, 1.0e-169, .false., 1, xl_b, xr_b, dlam)
  call check_real(error, lam_n, 1.1, more="1h (small det and ddet) lam_n", thr=tol_num)

  ! 1i. On the first iteration the bracket is left alone, even though det(lam_n) > 0 would otherwise move xr_b.
  xl_b = 1.0 ; xr_b = 1.5 ; lam_n = 1.3
  call bracketed_newton_step(lam_n, 0.1, 1.0, .false., 1, xl_b, xr_b, dlam)
  call check_real(error, xl_b, 1.0, more="1i (first iteration) xl_b", thr=0.)
  call check_real(error, xr_b, 1.5, more="1i (first iteration) xr_b", thr=0.)
  call check_real(error, lam_n, 1.2, more="1i (first iteration) lam_n", thr=tol_num)

  ! 1j. A determinant that falls through the root (det_bl_pos = .true.): the Newton step must be taken.
  xl_b = 1.0 ; xr_b = 1.5 ; lam_n = 1.0
  call bracketed_newton_step(lam_n, 0.2, -1.0, .true., 1, xl_b, xr_b, dlam)
  call check_real(error, lam_n, 1.2, more="1j (falling det) lam_n", thr=tol_num)
  call check_real(error, dlam, 0.2, more="1j (falling det) dlam", thr=tol_num)
  ! With a negative det at lam_n = 1.3 the root is to the left, so xr_b moves to 1.3 before the Newton step.
  xl_b = 1.0 ; xr_b = 1.5 ; lam_n = 1.3
  call bracketed_newton_step(lam_n, -0.1, -1.0, .true., 2, xl_b, xr_b, dlam)
  call check_real(error, xl_b, 1.0, more="1j-right (falling det) xl_b", thr=0.)
  call check_real(error, xr_b, 1.3, more="1j-right (falling det) xr_b", thr=tol_num)
  call check_real(error, lam_n, 1.2, more="1j-right (falling det) lam_n", thr=tol_num)

  ! 1k. Bisection after the bracket has shrunk to (1.0, 1.4): dlam is the step from lam_n, not from xl_b.
  xl_b = 1.0 ; xr_b = 1.5 ; lam_n = 1.4
  call bracketed_newton_step(lam_n, 0.1, 0.0, .false., 2, xl_b, xr_b, dlam)
  call check_real(error, xr_b, 1.4, more="1k (bisection from inside) xr_b", thr=tol_num)
  call check_real(error, lam_n, 1.2, more="1k (bisection from inside) lam_n", thr=tol_num)
  call check_real(error, dlam, -0.2, more="1k (bisection from inside) dlam", thr=tol_num)

  ! 1l. A Newton step that rounds onto the end of the bracket must bisect, as it does not land strictly inside
  ! (xl_b, xr_b), which is how the source documents the safeguard.  From lam_n = 1 + 2**-52 the step of
  ! -(1 - 2**-10) * 2**-52 passes the sign test, as f_l = 2**-62 > 0, but 1 + 2**-62 rounds to xl_b = 1.0.
  xl_b = 1.0 ; xr_b = 1.5 ; lam_n = 1.0 + epsilon(1.0)
  call bracketed_newton_step(lam_n, (1.0 - 2.0**(-10)) * epsilon(1.0), 1.0, .false., 1, xl_b, xr_b, dlam)
  call check_real(error, lam_n, 1.25, more="1l (Newton step onto xl_b) lam_n", thr=tol_num)
end subroutine test_newton_step_edge_cases

!> Check that the solver finds the analytical eigenvalues of modes 2 to 4 for uniform stratification.
subroutine test_uniform_stratification_modes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: kc_unif = 10   ! Number of layers for uniform-stratification test
  integer, parameter :: max_itt = 30   ! Maximum root-finding iterations
  real, parameter :: tol_solve = 0.001 ! Fractional eigenvalue tolerance [nondim]
  real, parameter :: c2_scale = 1.0 / (4096.0 * 4096.0) ! Row scaling factor [nondim]
  real :: Igu_u(kc_unif), Igl_u(kc_unif) ! Tridiagonal off-diagonals for uniform test [s2 m-2]
  real :: lam_1              ! Mode-1 eigenvalue [s2 m-2]
  real :: lam_n              ! Mode-n eigenvalue estimate [s2 m-2]
  real :: lam_true           ! Analytical eigenvalue [s2 m-2]
  real :: lam_prev           ! Previous mode eigenvalue for ordering check [s2 m-2]
  real :: dlam               ! Eigenvalue update increment [s2 m-2]
  real :: xl_b, xr_b         ! Active bracket endpoints [s2 m-2]
  real :: xbl, xbr           ! Initial bracket endpoints [s2 m-2]
  real :: det, ddet          ! Determinant and derivative in dynamically rescaled units [A]
  real :: det_l, ddet_l      ! Determinant and derivative at the left check point in rescaled units [A]
  real :: pi                 ! Pi [nondim]
  logical :: det_bl_pos      ! True if det(xbl) > 0
  character(len=16) :: mode_label ! A label for the mode being tested
  integer :: m, itt

  pi = 4.0 * atan(1.0)
  Igu_u(:) = 1.0
  Igl_u(:) = 1.0
  lam_1 = 2.0 * (1.0 - cos(pi / real(kc_unif)))
  lam_prev = lam_1
  do m=2,4
    write(mode_label, '("mode ",i0)') m
    lam_true = 2.0 * (1.0 - cos((real(m) * pi) / real(kc_unif)))
    xbl = lam_true - (0.15 * lam_1)
    xbr = lam_true + (0.25 * lam_1)
    call tridiag_det(Igu_u, Igl_u, 2, kc_unif, xbl, det_l, ddet_l, row_scale=c2_scale)
    det_bl_pos = (det_l > 0.0)
    xl_b = xbl ; xr_b = xbr ; lam_n = xbl
    do itt=1,max_itt
      call tridiag_det(Igu_u, Igl_u, 2, kc_unif, lam_n, det, ddet, row_scale=c2_scale)
      call bracketed_newton_step(lam_n, det, ddet, det_bl_pos, itt, xl_b, xr_b, dlam)
      if (abs(dlam) < tol_solve * lam_1) exit
    enddo
    call check_real(error, lam_n, lam_true, more=trim(mode_label)//" eigenvalue", thr=tol_solve * lam_1)
    call check(error, lam_n > lam_prev, more=trim(mode_label)//" eigenvalue exceeds that of the previous mode")
    call check(error, (lam_n >= xbl) .and. (lam_n <= xbr), &
               more=trim(mode_label)//" eigenvalue is within the initial bracket")
    lam_prev = lam_n
  enddo
end subroutine test_uniform_stratification_modes

!> Check the convergence of the solver for a near-extremum 49-layer column where the legacy Newton
!! iteration diverges.
subroutine test_near_extremum_column(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: kc_path = 49   ! Number of layers for near-extremum column test
  integer, parameter :: max_itt = 30   ! Maximum root-finding iterations
  real, parameter :: tol_solve = 0.001 ! Fractional eigenvalue tolerance [nondim]
  real, parameter :: c2_scale = 1.0 / (4096.0 * 4096.0) ! Row scaling factor [nondim]
  real :: Igu_p(kc_path), Igl_p(kc_path) ! Tridiagonal off-diagonals for pathological test [s2 m-2]
  real :: Hc(kc_path)        ! Layer thicknesses for pathological test [m]
  real :: z_int(kc_path+1)   ! Interface depths for pathological test [m]
  real :: gprime(kc_path)    ! Interface reduced gravities for pathological test [m s-2]
  real :: speed2_tot         ! Initial overestimate of mode-1 wave speed squared [m2 s-2]
  real :: lam_1              ! Mode-1 eigenvalue [s2 m-2]
  real :: lam_n              ! Mode-n eigenvalue estimate [s2 m-2]
  real :: lam_old            ! Legacy unsafeguarded Newton eigenvalue estimate [s2 m-2]
  real :: dlam               ! Eigenvalue update increment [s2 m-2]
  real :: xl_b, xr_b         ! Active bracket endpoints [s2 m-2]
  real :: xbl, xbr           ! Initial bracket endpoints [s2 m-2]
  real :: lam_lo, lam_hi     ! Bisection endpoints for locating det extremum [s2 m-2]
  real :: lam_mid, lam_min   ! Midpoint and located local extremum of det [s2 m-2]
  real :: det, ddet          ! Determinant and derivative in dynamically rescaled units [A]
  real :: det_l, det_r       ! Determinant at left/right check points in rescaled units [A]
  real :: ddet_l             ! Derivative of determinant at left check point in rescaled units [A]
  real :: arg                ! Nondimensional Gaussian depth argument [nondim]
  real :: N2_val             ! Buoyancy frequency squared [s-2]
  real :: eps_list(4)        ! Relative offsets past local minimum [nondim]
  real :: ratio              ! The reference value of det/ddet, which is not used here [s2 m-2]
  logical :: det_bl_pos      ! True if det(xbl) > 0
  character(len=16) :: eps_label ! A label for the offset being tested
  integer :: n_below_l, n_below_r ! The numbers of eigenvalues below lam_n -/+ the tolerance
  integer :: k, itt, ieps

  Hc(1) = 200.0
  do k=2,kc_path
    Hc(k) = 90.0
  enddo
  z_int(1) = 0.0
  do k=1,kc_path
    z_int(k+1) = z_int(k) + Hc(k)
  enddo
  Igu_p(:) = 0.0
  Igl_p(:) = 0.0
  gprime(:) = 0.0
  speed2_tot = 0.0
  do k=2,kc_path
    arg = (z_int(k) - 500.0) / 300.0
    N2_val = 3.0e-7 + (5.0e-6 * exp(-(arg * arg)))
    gprime(k) = N2_val * (0.5 * (Hc(k-1) + Hc(k)))
    Igl_p(k) = 1.0 / (gprime(k) * Hc(k))
    Igu_p(k) = 1.0 / (gprime(k) * Hc(k-1))
    speed2_tot = speed2_tot + (gprime(k) * (Hc(k-1) + Hc(k)))
  enddo

  ! Solve for mode 1 using the safeguarded mode-1 iteration
  lam_1 = 1.0 / speed2_tot
  do itt=1,max_itt
    call tridiag_det(Igu_p, Igl_p, 2, kc_path, lam_1, det, ddet, row_scale=c2_scale)
    if ((ddet >= 0.0) .or. (-det > -0.5 * lam_1 * ddet)) then
      lam_1 = 0.5 * lam_1
      dlam = -lam_1
    else
      dlam = - det / ddet
      lam_1 = lam_1 + dlam
    endif
    if (abs(dlam) < tol_solve * lam_1) exit
  enddo

  ! Locate local minimum of det between lam_1 and lam_2 where ddet crosses 0 from - to +
  lam_lo = 1.1 * lam_1
  lam_hi = 2.5 * lam_1
  do itt=1,60
    lam_mid = 0.5 * (lam_lo + lam_hi)
    call tridiag_det(Igu_p, Igl_p, 2, kc_path, lam_mid, det, ddet, row_scale=c2_scale)
    if (ddet < 0.0) then
      lam_lo = lam_mid
    else
      lam_hi = lam_mid
    endif
  enddo
  lam_min = lam_hi
  xbr = 3.5 * lam_1

  eps_list = (/ 0.015228, 1.0e-3, 1.0e-6, 1.0e-9 /)
  do ieps=1,4
    write(eps_label, '("ieps=",i0)') ieps
    xbl = lam_min + (eps_list(ieps) * lam_1)
    call tridiag_det(Igu_p, Igl_p, 2, kc_path, xbl, det_l, ddet_l, row_scale=c2_scale)
    det_bl_pos = (det_l > 0.0)

    ! Confirm the legacy unsafeguarded Newton loop escapes the bracket at eps=1e-6
    if (ieps == 3) then
      lam_old = xbl
      do itt=1,max_itt
        call tridiag_det(Igu_p, Igl_p, 2, kc_path, lam_old, det, ddet, row_scale=c2_scale)
        if (ddet == 0.0) exit
        dlam = - det / ddet
        lam_old = lam_old + dlam
        if (abs(dlam) < tol_solve * lam_1) exit
      enddo
      call check(error, .not.((lam_old >= xbl) .and. (lam_old <= xbr)), &
                 more="legacy Newton iteration escapes the bracket at "//trim(eps_label))
    endif

    ! Run safeguarded Newton-bisection
    xl_b = xbl ; xr_b = xbr ; lam_n = xbl
    do itt=1,max_itt
      call tridiag_det(Igu_p, Igl_p, 2, kc_path, lam_n, det, ddet, row_scale=c2_scale)
      call bracketed_newton_step(lam_n, det, ddet, det_bl_pos, itt, xl_b, xr_b, dlam)
      if (abs(dlam) < tol_solve * lam_1) exit
    enddo

    ! Verify convergence, bracket containment, ordering (c2 < c1), and root sign change
    call tridiag_det(Igu_p, Igl_p, 2, kc_path, lam_n - (tol_solve * lam_1), det_l, ddet_l, row_scale=c2_scale)
    call tridiag_det(Igu_p, Igl_p, 2, kc_path, lam_n + (tol_solve * lam_1), det_r, ddet_l, row_scale=c2_scale)
    call check(error, abs(dlam) < tol_solve * lam_1, more="final step is converged, "//trim(eps_label))
    call check(error, (lam_n >= xbl) .and. (lam_n <= xbr), more="eigenvalue is within the bracket, "//trim(eps_label))
    call check(error, lam_n > lam_1, more="eigenvalue exceeds the mode-1 eigenvalue, "//trim(eps_label))
    call check(error, .not.((det_l /= 0.0) .and. (det_r /= 0.0) .and. ((det_l > 0.0) .eqv. (det_r > 0.0))), &
               more="determinant changes sign across the root, "//trim(eps_label))
    ! The root is that of mode 2: one eigenvalue lies below it and two below the far side of it.
    call pivot_reference(Igu_p, Igl_p, 2, kc_path, lam_n - (tol_solve * lam_1), ratio, n_below_l)
    call pivot_reference(Igu_p, Igl_p, 2, kc_path, lam_n + (tol_solve * lam_1), ratio, n_below_r)
    call check(error, n_below_l, 1, more="number of eigenvalues below the mode 2 root, "//trim(eps_label))
    call check(error, n_below_r, 2, more="number of eigenvalues below the far side of the mode 2 root, "// &
               trim(eps_label))
  enddo
end subroutine test_near_extremum_column

!> Check that the Thomas algorithm in tdma6 perturbs a scalar that makes a pivot exactly zero, and then solves
!! the system for the perturbed scalar, by comparing with the solution of the 2 x 2 system by Cramer's rule.
subroutine test_tdma6_exact_pole(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: a(2), c(2)   ! The lower and upper diagonals [s2 m-2]
  real :: y(2)         ! The right hand side on entry and the solution on exit [m2 s-2]
  real :: lam_use      ! The perturbed value of lam [s2 m-2]
  real :: det_m        ! The determinant of the matrix [s4 m-4]
  real :: x1, x2       ! The expected solution [m2 s-2]

  ! In the first case the second pivot, (a2+c2) - lam - a2*c1/((a1+c1) - lam) = 4 - 1 - 3*2/2, is exactly zero
  a = [1., 3.] ; c = [2., 1.]
  y = [1., 2.]
  call tdma6(2, a, c, 1.0, y)
  lam_use = (1. + 1.e-5) * 1.0
  ! The matrix is [ (a1+c1)-lam, -c1 ; -a2, (a2+c2)-lam ]
  det_m = (((a(1)+c(1)) - lam_use) * ((a(2)+c(2)) - lam_use)) - (c(1) * a(2))
  x1 = ((1. * ((a(2)+c(2)) - lam_use)) + (c(1) * 2.)) / det_m
  x2 = ((((a(1)+c(1)) - lam_use) * 2.) + (a(2) * 1.)) / det_m
  call check_real(error, y(1), x1, thr=1.0e-8*abs(x1), more="tdma6 exact pole in row 2, x1")
  call check_real(error, y(2), x2, thr=1.0e-8*abs(x2), more="tdma6 exact pole in row 2, x2")

  ! In the second case the first pivot, (a1+c1) - lam, is exactly zero
  a = [1., 3.] ; c = [2., 1.]
  y = [1., 2.]
  call tdma6(2, a, c, 3.0, y)
  lam_use = (1. + 1.e-5) * 3.0
  det_m = (((a(1)+c(1)) - lam_use) * ((a(2)+c(2)) - lam_use)) - (c(1) * a(2))
  x1 = ((1. * ((a(2)+c(2)) - lam_use)) + (c(1) * 2.)) / det_m
  x2 = ((((a(1)+c(1)) - lam_use) * 2.) + (a(2) * 1.)) / det_m
  call check_real(error, y(1), x1, thr=1.0e-8*abs(x1), more="tdma6 exact pole in row 1, x1")
  call check_real(error, y(2), x2, thr=1.0e-8*abs(x2), more="tdma6 exact pole in row 1, x2")
end subroutine test_tdma6_exact_pole

!> Check tdma6 for a system of 5 rows by the residual of the system.  In the first case the third pivot is
!! exactly zero, so that the earlier rows are redone with the perturbed scalar before the solution continues, and
!! the back substitution uses the values for rows other than the first.  The second case takes the normal path.
subroutine test_tdma6_five_rows(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: a(5), c(5)   ! The lower and upper diagonals [s2 m-2]
  real :: rhs(5)       ! The right hand side [nondim]
  real :: y(5)         ! The right hand side on entry and the solution on exit [m2 s-2]
  real :: lam_use      ! The value of lam for which the system is solved [s2 m-2]
  real :: res_max      ! The largest magnitude of the residual of the system [nondim]
  real :: tol_res      ! The tolerance for the residual relative to the largest solution value [s2 m-2]
  character(len=24) :: label ! A label for the case being tested
  integer :: k, icase

  rhs = [1., -2., 0.5, 3., -1.]
  do icase=1,2
    a = [1., 3., 2., 1.5, 0.7] ; c = [2., 2., 3., 0.8, 1.1]
    if (icase == 1) then
      ! The pivots are (a1+c1)-lam = 2, (a2+c2)-lam - a2*c1/2 = 1 and (a3+c3)-lam - a3*c2/1 = 0 exactly, so lam is
      ! perturbed to (1 + 1e-5) lam.  The third pivot then becomes about -1.1e-4 and the fourth about 4.1e4, so the
      ! rounding errors in the residual can be of order epsilon * 4e4 times the solution.
      label = "zero pivot in row 3"
      lam_use = (1. + 1.e-5) * 1.0
      tol_res = 1.0e-10
    else
      ! The pivots are 2, 1, 1, -4.7 and about 0.92, with no perturbation of lam.
      label = "no zero pivot"
      c(3) = 4.
      lam_use = 1.0
      tol_res = 1.0e-13
    endif
    y(:) = rhs(:)
    call tdma6(5, a, c, 1.0, y)
    call check(error, all(abs(y(:)) <= huge(1.0)), more="tdma6 solution is finite, "//trim(label))
    ! The matrix has (a(k)+c(k)) - lam on the diagonal, -a(k) below it and -c(k) above it.
    res_max = abs(rhs(1) - ((((a(1)+c(1)) - lam_use) * y(1)) - (c(1) * y(2))))
    do k=2,4
      res_max = max(res_max, abs(rhs(k) - ((((a(k)+c(k)) - lam_use) * y(k)) - ((a(k) * y(k-1)) + (c(k) * y(k+1))))))
    enddo
    res_max = max(res_max, abs(rhs(5) - ((((a(5)+c(5)) - lam_use) * y(5)) - (a(5) * y(4)))))
    call check_real(error, res_max, 0.0, thr=tol_res * maxval(abs(y(:))), more="tdma6 residual for 5 rows, "// &
                    trim(label))
  enddo
end subroutine test_tdma6_five_rows

!> Check that the dynamic rescaling of the determinant in tridiag_det, which is triggered by determinants that
!! are larger or smaller than 2**40, leaves the ratio det/ddet that is used by the Newton iteration unchanged.
!! For a diagonal matrix with n equal diagonal elements d, det/ddet = -d/n.
subroutine test_det_rescaling(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: a(8), c(8)    ! The off-diagonals, which are zero [s2 m-2]
  real :: det, ddet     ! The determinant and its derivative in rescaled units [various]
  real :: d             ! The diagonal element [s2 m-2]
  integer :: ie

  a(:) = 0. ; c(:) = 0.
  do ie=1,2
    d = merge(4096., 1./4096., ie == 1)
    call tridiag_det(a, c, 1, 6, -d, det, ddet, 1.0)
    call check_real(error, det/ddet, -d/6., thr=1.0e-12*d, more="det/ddet is unchanged by rescaling, "// &
                    merge("large", "small", ie == 1))
    call check(error, (abs(det) < 1.0e12) .and. (abs(det) > 1.0e-12), more="the determinant is rescaled, "// &
               merge("large", "small", ie == 1))
  enddo
end subroutine test_det_rescaling

!> Set up an uneven 14-row matrix and nine values of lam on either side of its eigenvalues, for the tests of
!! the determinant against its pivots.
subroutine uneven_matrix(a, c, lams)
  real, intent(out) :: a(14)   !< The lower diagonal [s2 m-2]
  real, intent(out) :: c(14)   !< The upper diagonal [s2 m-2]
  real, intent(out) :: lams(9) !< Values of lam below, between and above the eigenvalues [s2 m-2]

  a = [0.8, 2.5, 1.3, 3.1, 0.6, 1.9, 2.2, 0.9, 1.6, 2.8, 1.1, 0.7, 2.4, 1.5]
  c = [1.7, 0.9, 2.6, 1.2, 3.0, 0.8, 1.4, 2.1, 0.5, 1.8, 2.7, 1.3, 0.6, 2.0]
  ! The eigenvalues are between 0.04 and 7.3, so there are from 0 to all 14 (or 13) eigenvalues below these.
  lams = [-0.5, 0.05, 0.3, 1.0, 2.0, 3.0, 4.5, 6.0, 9.0]
end subroutine uneven_matrix

!> Check the determinant of an uneven matrix and its derivative from tridiag_det against its pivots, for
!! rows starting at 1 and 2 and nine values of lam.  The off-diagonal entries of the matrix all differ, so an error
!! in the indices of the off-diagonal terms changes the results.
subroutine test_det_uneven_matrix(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: a(14), c(14) ! The lower and upper diagonals [s2 m-2]
  real :: lams(9)      ! The values of lam [s2 m-2]
  integer :: ks, il

  call uneven_matrix(a, c, lams)
  do ks=1,2 ; do il=1,9
    call check_det_against_pivots(error, a, c, ks, 14, lams(il), 1.0)
  enddo ; enddo
end subroutine test_det_uneven_matrix

!> Check that the rescaling of the determinant in tridiag_det also leaves det/ddet unchanged when the
!! off-diagonal terms are not zero, so that the rescaled values of the determinant and its derivative for the
!! previous row are used.  A row scale of 2**20 makes the determinant too large every two rows, and 2**-20 makes it
!! too small.
subroutine test_det_rescaling_offdiag(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: a(14), c(14) ! The lower and upper diagonals [s2 m-2]
  real :: lams(9)      ! The values of lam [s2 m-2]
  real :: scales(2)    ! The row scales [nondim]
  integer :: ks, il, is

  call uneven_matrix(a, c, lams)
  scales = [2.0**20, 2.0**(-20)]
  do is=1,2 ; do ks=1,2 ; do il=1,9
    call check_det_against_pivots(error, a, c, ks, 14, lams(il), scales(is))
  enddo ; enddo ; enddo
end subroutine test_det_rescaling_offdiag

!> Compare det/ddet from tridiag_det with 1 / sum(p'(k)/p(k)) from the pivots p(k), check that det has the sign of
!! the product of the pivots and that det is within the range that the rescaling keeps it in.
subroutine check_det_against_pivots(error, a, c, ks, ke, lam, row_scale)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real,    intent(in) :: a(:)      !< The lower diagonal [s2 m-2]
  real,    intent(in) :: c(:)      !< The upper diagonal [s2 m-2]
  integer, intent(in) :: ks        !< The first row
  integer, intent(in) :: ke        !< The last row
  real,    intent(in) :: lam       !< The value subtracted from the diagonal [s2 m-2]
  real,    intent(in) :: row_scale !< The row scale [nondim]
  ! Local variables
  real :: det, ddet   ! The determinant and its derivative in rescaled units [various]
  real :: ratio       ! The reference value of det/ddet [s2 m-2]
  integer :: n_below  ! The number of negative pivots, which is the number of eigenvalues below lam
  character(len=48) :: label ! A label for the case being tested

  write(label, '("ks=",i0,", lam=",f5.2,", row_scale=",es8.1)') ks, lam, row_scale
  call tridiag_det(a, c, ks, ke, lam, det, ddet, row_scale)
  call pivot_reference(a, c, ks, ke, lam, ratio, n_below)
  ! The reference agrees to about 3e-14 of the ratio, which is between 7e-4 and 1.4 in magnitude here.
  call check_real(error, det/ddet, ratio, thr=1.0e-12, rel=.true., more="det/ddet, "//trim(label))
  call check(error, (det < 0.0) .eqv. (mod(n_below, 2) == 1), more="sign of det, "//trim(label))
  call check(error, (abs(det) <= 2.0**40) .and. (abs(det) >= 2.0**(-40)), &
             more="det is within the rescaling limits, "//trim(label))
end subroutine check_det_against_pivots

!> Find the pivots p(k) of the matrix with diagonal (a(k)+c(k)) - lam, lower diagonal -a(k) and upper diagonal
!! -c(k-1), from rows ks to ke, and return 1 / sum(p'(k)/p(k)), which is det/ddet, and the number of negative
!! pivots.  As a(k)*c(k-1) > 0 the matrix is similar to a symmetric one, so the number of negative pivots is the
!! number of eigenvalues below lam (Sylvester's law of inertia).
subroutine pivot_reference(a, c, ks, ke, lam, ratio, n_neg)
  real,    intent(in)  :: a(:)  !< The lower diagonal [s2 m-2]
  real,    intent(in)  :: c(:)  !< The upper diagonal [s2 m-2]
  integer, intent(in)  :: ks    !< The first row
  integer, intent(in)  :: ke    !< The last row
  real,    intent(in)  :: lam   !< The value subtracted from the diagonal [s2 m-2]
  real,    intent(out) :: ratio !< The ratio of the determinant to its derivative with lam [s2 m-2]
  integer, intent(out) :: n_neg !< The number of negative pivots
  ! Local variables
  real :: piv      ! The pivot of the current row [s2 m-2]
  real :: dpiv     ! The derivative of the pivot with lam [nondim]
  real :: sum_rel  ! The sum of dpiv/piv over the rows so far [m2 s-2]
  real :: off_prod ! The product of the off-diagonal terms a(k)*c(k-1) [s4 m-4]
  integer :: k

  piv = (a(ks) + c(ks)) - lam
  dpiv = -1.0
  sum_rel = dpiv / piv
  n_neg = 0 ; if (piv < 0.0) n_neg = 1
  do k=ks+1,ke
    off_prod = a(k) * c(k-1)
    ! p(k) = (a(k)+c(k)) - lam - a(k)*c(k-1)/p(k-1), so p'(k) = -1 + a(k)*c(k-1)*p'(k-1)/p(k-1)**2.
    dpiv = -1.0 + ((off_prod * dpiv) / (piv * piv))
    piv = ((a(k) + c(k)) - lam) - (off_prod / piv)
    sum_rel = sum_rel + (dpiv / piv)
    if (piv < 0.0) n_neg = n_neg + 1
  enddo
  ratio = 1.0 / sum_rel
end subroutine pivot_reference

!> Check that the safeguarded Newton iteration finds the eigenvalues of modes 2 to 5 of an uneven 20-layer column
!! to a tight tolerance and in a few iterations, against eigenvalues found by bisection with the number of
!! negative pivots.  The determinant rises through the roots of modes 2 and 4 and falls through those of modes 3
!! and 5.  Bisection alone would need about 35 iterations for this tolerance.
subroutine test_uneven_column_roots(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: kc = 20        ! Number of layers
  integer, parameter :: max_itt = 30   ! Maximum root-finding iterations
  integer, parameter :: itt_limit = 10 ! The largest number of iterations that passes; at most 7 are needed
  real, parameter :: tol_solve = 1.0e-8 ! Fractional eigenvalue tolerance [nondim]
  real, parameter :: c2_scale = 1.0 / (4096.0 * 4096.0) ! Row scaling factor [nondim]
  real :: Igu(kc), Igl(kc)   ! Tridiagonal off-diagonals [s2 m-2]
  real :: Hc(kc)             ! Layer thicknesses [m]
  real :: gprime(kc)         ! Interface reduced gravities [m s-2]
  real :: lam_ref(6)         ! The eigenvalues of modes 1 to 6 found by bisection [s2 m-2]
  real :: lam_lo, lam_hi     ! The ends of the bisection interval [s2 m-2]
  real :: lam_mid            ! The middle of the bisection interval [s2 m-2]
  real :: lam_n              ! Mode-n eigenvalue estimate [s2 m-2]
  real :: dlam               ! Eigenvalue update increment [s2 m-2]
  real :: xl_b, xr_b         ! Active bracket endpoints [s2 m-2]
  real :: xbl, xbr           ! Initial bracket endpoints [s2 m-2]
  real :: det, ddet          ! Determinant and derivative in dynamically rescaled units [A]
  real :: ratio              ! The reference value of det/ddet, which is not used here [s2 m-2]
  logical :: det_bl_pos      ! True if det(xbl) > 0
  character(len=16) :: mode_label ! A label for the mode being tested
  integer :: n_below         ! The number of eigenvalues below a value of lam
  integer :: k, m, itt, n_itt

  Igu(:) = 0.0 ; Igl(:) = 0.0
  do k=1,kc
    Hc(k) = 20.0 + 15.0 * real(mod(7*k, 11))
  enddo
  do k=2,kc
    gprime(k) = (1.0e-3 * (0.2 + (0.3 * real(mod(5*k, 9))))) * exp(-real(k) / 8.0)
    Igl(k) = 1.0 / (gprime(k) * Hc(k))
    Igu(k) = 1.0 / (gprime(k) * Hc(k-1))
  enddo

  ! Find the eigenvalue of mode m as the smallest lam with m eigenvalues at or below it.
  do m=1,6
    lam_lo = 0.0 ; lam_hi = 1.0
    do itt=1,60
      call pivot_reference(Igu, Igl, 2, kc, lam_hi, ratio, n_below)
      if (n_below >= m) exit
      lam_hi = 2.0 * lam_hi
    enddo
    do itt=1,100
      lam_mid = 0.5 * (lam_lo + lam_hi)
      call pivot_reference(Igu, Igl, 2, kc, lam_mid, ratio, n_below)
      if (n_below >= m) then
        lam_hi = lam_mid
      else
        lam_lo = lam_mid
      endif
    enddo
    lam_ref(m) = lam_hi
  enddo

  do m=2,5
    write(mode_label, '("mode ",i0)') m
    ! The initial bracket runs between the midpoints to the eigenvalues of the neighboring modes.
    xbl = 0.5 * (lam_ref(m-1) + lam_ref(m))
    xbr = 0.5 * (lam_ref(m) + lam_ref(m+1))
    call tridiag_det(Igu, Igl, 2, kc, xbl, det, ddet, row_scale=c2_scale)
    det_bl_pos = (det > 0.0)
    xl_b = xbl ; xr_b = xbr ; lam_n = xbl
    n_itt = max_itt + 1
    do itt=1,max_itt
      call tridiag_det(Igu, Igl, 2, kc, lam_n, det, ddet, row_scale=c2_scale)
      call bracketed_newton_step(lam_n, det, ddet, det_bl_pos, itt, xl_b, xr_b, dlam)
      if (abs(dlam) < tol_solve * lam_ref(1)) then
        n_itt = itt ; exit
      endif
    enddo
    ! The root is within the last step of lam_n, which is a Newton step, so it is within the solver tolerance;
    ! the agreement is usually about 1e-15.  Bisection alone would need about 26 iterations for this tolerance.
    ! The tolerance is not tighter because once lam_n is at the root to within rounding, the next Newton step
    ! is less than half a unit in the last place, rounds onto the end of the bracket, and is replaced by a
    ! bisection of the whole bracket (see #432).  With a tolerance of 1e-10, mode 3 reached
    ! the root at its 4th iteration with a step just above the tolerance, and then bisected for 26 iterations.
    call check_real(error, lam_n, lam_ref(m), thr=tol_solve * lam_ref(1), &
                    more=trim(mode_label)//" eigenvalue agrees with bisection")
    call check(error, n_itt <= itt_limit, more=trim(mode_label)//" converges in at most 10 iterations")
  enddo
end subroutine test_uneven_column_roots

end module MOM_wave_speed_tests
