! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the online least-squares harmonic analysis in MOM_harmonic_analysis.
!!
!! HA_accum accumulates the normal equations (F'F) x = F'd of a least-squares fit of the series d(t) to the basis
!! {1, fn_k cos(w_k t + p_k + u_k), fn_k sin(w_k t + p_k + u_k)}, and HA_solver solves them by Cholesky
!! decomposition.  The tests exercise these two routines directly on synthetic signals made from the same basis,
!! for which the least-squares solution is the exact set of coefficients, so no output file or grid is needed.
!! The accumulation stops short of HA_write because the end of the analysis window is placed far beyond the data.
!!
!! The tests that collect_rescaled_tests gives run the fits with the internal units of time rescaled by 2**5, so that
!! the conversion of the model time to [T] in HA_accum is tested: the frequencies are stored in [T-1] as HA_init
!! stores them, and the signals are built in seconds, so a missing or wrong conversion changes every argument of the
!! basis functions.  As the rescaling is by a power of 2, the rescaled fits are bitwise identical to the others.
!!
!! What is not tested here:
!!  - The end of the analysis window, where HA_accum calls HA_write, de-registers the field (key = 'none') and
!!    releases its arrays, which is reached when CS%time_end - Time <= dt.  HA_write stops the program in this build,
!!    which uses the FMS2 infrastructure (issue #44), and it needs a grid with a domain, so the trigger, the
!!    de-registration and the release are not exercised.  A regression in the return for samples after the window
!!    (Time > CS%time_end) would reach HA_write and stop the driver, rather than fail a check.
!!  - An analysis window that starts before the reference time CS%time_ref.  HA_accum uses old_time < 0 as the flag
!!    for the first sample of a field, so when the first sample is before the reference time the next sample
!!    re-initializes the field and stops the program with "Attempting to allocate already allocated variable"
!!    (issue #254).  The window and the reference time are never compared in HA_init, so this happens
!!    when TIDE_REF_DATE is later than the start of the analysis.  As this stops the program, it is only documented.
module MOM_harmonic_analysis_tests

use MOM_grid, only : ocean_grid_type
use MOM_harmonic_analysis, only : HA_accum, HA_register, HA_solver, harmonic_analysis_CS, HA_type
use MOM_time_manager, only : time_type, set_time
use MOM_unit_scaling, only : unit_scale_type, unit_no_scaling_init, unit_scaling_end
use MOM_tidal_forcing, only : tidal_frequency
use MOM_testdrive_utils, only : check, check_real, check_real_array
use testdrive, only : error_type, new_unittest, unittest_type, to_string

implicit none ; private

public :: collect_tests, collect_rescaled_tests

real, parameter :: pi = 4.0 * atan(1.0) !< The ratio of the circumference to the diameter of a circle [nondim]
real, parameter :: hour = 3600.0 !< The number of seconds in an hour [s]
real, parameter :: day = 86400.0 !< The number of seconds in a day [s]
integer, parameter :: ni = 2 !< The number of points in the first dimension of the test fields
integer, parameter :: nj = 3 !< The number of points in the second dimension of the test fields
integer, parameter :: t_power = 5 !< The power of 2 by which the rescaled tests rescale the units of time
real, parameter :: fit_tol = 1.0e-12 !< Tolerance on recovered coefficients of order 1 [A].  The signals are exactly
                                     !! in the span of the basis, so the error is the round-off of the accumulated
                                     !! sums of up to 2500 products and of the Cholesky solve.  The 2-norm condition
                                     !! number of F'F is about 2.2 for the four-constituent windows of these tests,
                                     !! and the largest error measured is 1.1e-14, so this leaves a margin of ~100.

contains

!> Collect the harmonic analysis tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("solver recovers a known SPD system", test_solver_spd), &
    new_unittest("solver uses only the lower triangle", test_solver_lower_only), &
    new_unittest("solver identity and diagonal systems", test_solver_diagonal), &
    new_unittest("register adds a field to the list", test_register), &
    new_unittest("FtF is orthogonal over whole periods", test_ftf_orthogonal), &
    new_unittest("FtF matches direct sums", test_ftf_direct), &
    new_unittest("fit recovers mean and constituents exactly", test_fit_exact), &
    new_unittest("constant field has no harmonics", test_constant), &
    new_unittest("fit with phase offsets and nodal factors", test_fit_nodal), &
    new_unittest("fit is independent of the analysis window", test_window_independent), &
    new_unittest("time shift rotates the coefficients", test_time_shift), &
    new_unittest("fit is linear in the data", test_linearity), &
    new_unittest("unfitted distant constituent has small effect", test_unfitted_far), &
    new_unittest("unfitted near constituent has larger effect", test_unfitted_near), &
    new_unittest("samples outside the window are ignored", test_window_ignored), &
    new_unittest("unregistered key is ignored", test_unregistered_key), &
    new_unittest("two fields are accumulated separately", test_two_fields), &
    new_unittest("fit with times far from the reference time", test_far_times) ]
end subroutine collect_tests

!> Collect the tests that accumulate the fits with the internal units of time rescaled by 2**t_power.
subroutine collect_rescaled_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("FtF matches direct sums, rescaled time", test_ftf_direct_rs), &
    new_unittest("fit recovers mean and constituents exactly, rescaled time", test_fit_exact_rs), &
    new_unittest("fit with phase offsets and nodal factors, rescaled time", test_fit_nodal_rs), &
    new_unittest("fit is independent of the analysis window, rescaled time", test_window_independent_rs), &
    new_unittest("time shift rotates the coefficients, rescaled time", test_time_shift_rs), &
    new_unittest("two fields are accumulated separately, rescaled time", test_two_fields_rs), &
    new_unittest("fit with times far from the reference time, rescaled time", test_far_times_rs) ]
end subroutine collect_rescaled_tests

!> Allocate a unit scaling type, with the units of time rescaled by 2**t_power if rescaled is true.  Only the
!! factors for time are set for the rescaling, as they are the only ones that the accumulation uses.
subroutine init_US(US, rescaled)
  type(unit_scale_type), pointer :: US !< A dimensional unit scaling type, which is allocated here
  logical, intent(in) :: rescaled !< If true, rescale the units of time

  call unit_no_scaling_init(US)
  if (rescaled) then
    US%T_to_s = 2.0**t_power ; US%s_to_T = 2.0**(-t_power)
  endif
end subroutine init_US

!> The model time at t seconds after the start of the calendar, which is the reference time of the tests
function time_at(t) result(Time)
  real, intent(in) :: t !< The time, a whole number of seconds [s]
  type(time_type) :: Time !< The model time
  ! Local variables
  integer :: days ! The whole number of days in t

  days = floor(t / day)
  Time = set_time(nint(t - (day * days)), days=days)
end function time_at

!> The frequency of the constituent k [rad s-1], from the frequency in [T-1 ~> s-1] that HA_accum uses
real function om_s(CS, k)
  type(harmonic_analysis_CS), intent(in) :: CS !< The control structure with the constituent properties
  integer, intent(in) :: k !< A constituent index

  om_s = CS%freq(k) * CS%US%s_to_T
end function om_s

!> Set up a control structure for nc constituents with the given frequencies, phases and nodal factors, with
!! the analysis window from t=0 to far in the future and the reference time at t=0.
subroutine setup_cs(CS, om, ph, fn, un, US)
  type(harmonic_analysis_CS), intent(out) :: CS !< The control structure to set up
  real, intent(in) :: om(:) !< Constituent frequencies [rad s-1], which are stored in [T-1 ~> s-1]
  real, intent(in) :: ph(:) !< Constituent phases at t=0 [rad]
  real, intent(in) :: fn(:) !< Nodal amplitude factors [nondim]
  real, intent(in) :: un(:) !< Nodal phase shifts [rad]
  type(unit_scale_type), intent(in) :: US !< A dimensional unit scaling type
  ! Local variables
  integer :: nc ! The number of constituents

  nc = size(om)
  CS%nc = nc ; CS%length = 0
  CS%HAready = .true.
  allocate(CS%freq(nc)) ; CS%freq(:) = om(:) * US%T_to_s
  allocate(CS%phase0(nc), source=ph)
  allocate(CS%tide_fn(nc), source=fn)
  allocate(CS%tide_un(nc), source=un)
  allocate(CS%const_name(nc)) ; CS%const_name(:) = "XX"
  CS%US = US
  CS%time_ref = set_time(0)
  CS%time_start = set_time(0)
  CS%time_end = set_time(2000000000) ! Far beyond any data so HA_write is never reached
  allocate(CS%list) ; nullify(CS%list%next)
  call HA_register("ssh", "h", CS)
end subroutine setup_cs

!> The value of the synthetic signal at time t, built from the same basis as the least-squares fit.
real function signal(CS, t, m, a, b, xom, xamp)
  type(harmonic_analysis_CS), intent(in) :: CS !< The control structure with the constituent properties
  real, intent(in) :: t !< Time since the reference time [s]
  real, intent(in) :: m !< The mean [A]
  real, intent(in) :: a(:) !< The cosine coefficients [A]
  real, intent(in) :: b(:) !< The sine coefficients [A]
  real, optional, intent(in) :: xom !< Frequency of an extra unfitted cosine constituent [rad s-1]
  real, optional, intent(in) :: xamp !< Amplitude of the extra constituent [A]
  ! Local variables
  real :: arg ! The argument of the trigonometric functions [rad]
  integer :: k ! A constituent index

  signal = m
  do k=1,CS%nc
    arg = (om_s(CS, k) * t) + (CS%phase0(k) + CS%tide_un(k))
    signal = signal + CS%tide_fn(k) * ((a(k) * cos(arg)) + (b(k) * sin(arg)))
  enddo
  if (present(xom)) signal = signal + (xamp * cos(xom * t))
end function signal

!> Feed nt samples of ssh(i,j,t) = pattern(i,j) * signal(t - tshift), at interval dtime starting at t0, to HA_accum
!! and return the fitted coefficients and the reference field.
subroutine accumulate(CS, G, t0, dtime, nt, m, a, b, x, ref, tshift, xom, xamp, scalef)
  type(harmonic_analysis_CS), intent(inout) :: CS !< The control structure
  type(ocean_grid_type), intent(in) :: G !< The (unused) grid
  real, intent(in) :: t0 !< The time of the first sample [s]
  real, intent(in) :: dtime !< The sampling interval [s]
  integer, intent(in) :: nt !< The number of samples
  real, intent(in) :: m !< The mean [A]
  real, intent(in) :: a(:) !< The cosine coefficients [A]
  real, intent(in) :: b(:) !< The sine coefficients [A]
  real, allocatable, intent(out) :: x(:,:,:) !< The fitted coefficients [A]
  real, allocatable, intent(out) :: ref(:,:) !< The reference field, the first sample [A]
  real, optional, intent(in) :: tshift !< A delay applied to the signal [s]
  real, optional, intent(in) :: xom !< Frequency of an extra unfitted constituent [rad s-1]
  real, optional, intent(in) :: xamp !< Amplitude of the extra constituent [A]
  real, optional, intent(in) :: scalef !< A factor multiplying the whole field [nondim]
  ! Local variables
  real :: data(ni,nj) ! The field passed to the accumulator [A]
  real :: pattern(ni,nj) ! The spatial pattern multiplying the signal [nondim]
  real :: t, sig, delay, sf ! A time [s], the signal value [A], the delay [s], the scale factor [nondim]
  integer :: i, j, n
  type(HA_type), pointer :: ha1 ! The accumulator of the field

  delay = 0.0 ; if (present(tshift)) delay = tshift
  sf = 1.0 ; if (present(scalef)) sf = scalef
  do j=1,nj ; do i=1,ni ; pattern(i,j) = 1.0 + (0.5 * i) + (0.25 * j) ; enddo ; enddo
  do n=0,nt-1
    t = t0 + (n * dtime)
    if (present(xom)) then
      sig = signal(CS, t - delay, m, a, b, xom, xamp)
    else
      sig = signal(CS, t - delay, m, a, b)
    endif
    data(:,:) = sf * pattern(:,:) * sig
    call HA_accum("ssh", data, time_at(t), G, CS)
  enddo
  ha1 => CS%list%this
  allocate(x(ni,nj,(2*CS%nc)+1))
  call HA_solver(ha1, CS%nc, ha1%FtF, x)
  allocate(ref(ni,nj)) ; ref(:,:) = ha1%ref(:,:)
end subroutine accumulate

!> Return the normal pattern(i,j) used by accumulate
real function pat(i, j)
  integer, intent(in) :: i !< First index
  integer, intent(in) :: j !< Second index
  pat = 1.0 + (0.5 * i) + (0.25 * j)
end function pat

!> Check that the fitted coefficients x equal pattern * (m, a, b), where the mean is checked after the reference
!! field is added back as HA_write does.
subroutine check_coeffs(error, x, ref, m, a, b, tol, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  real, intent(in) :: x(:,:,:) !< The fitted coefficients [A]
  real, intent(in) :: ref(:,:) !< The reference field [A]
  real, intent(in) :: m !< The expected mean [A]
  real, intent(in) :: a(:) !< The expected cosine coefficients [A]
  real, intent(in) :: b(:) !< The expected sine coefficients [A]
  real, intent(in) :: tol !< The tolerance [A]
  character(len=*), intent(in) :: label !< A label for failure messages
  ! Local variables
  integer :: i, j, k
  character(len=40) :: pt

  do j=1,size(x,2) ; do i=1,size(x,1)
    write(pt,'(a,i0,a,i0)') " point ", i, ",", j
    call check_real(error, x(i,j,1) + ref(i,j), pat(i,j) * m, more=label//pt//" mean", thr=tol)
    do k=1,size(a)
      call check_real(error, x(i,j,2*k), pat(i,j) * a(k), more=label//pt//" cos coefficient", thr=tol)
      call check_real(error, x(i,j,(2*k)+1), pat(i,j) * b(k), more=label//pt//" sin coefficient", thr=tol)
    enddo
  enddo ; enddo
end subroutine check_coeffs

!> A synthetic set of four principal constituents (M2, S2, K1, O1) with zero phases and no nodal terms.
subroutine four_constituents(CS, US)
  type(harmonic_analysis_CS), intent(out) :: CS !< The control structure
  type(unit_scale_type), intent(in) :: US !< A dimensional unit scaling type

  call setup_cs(CS, (/tidal_frequency("M2"), tidal_frequency("S2"), tidal_frequency("K1"), tidal_frequency("O1")/), &
                (/0.0, 0.0, 0.0, 0.0/), (/1.0, 1.0, 1.0, 1.0/), (/0.0, 0.0, 0.0, 0.0/), US)
end subroutine four_constituents

!> Cholesky solution of FtF x = FtSSH for an FtF = M'M built from a known matrix, with a known solution.
subroutine test_solver_spd(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(HA_type), pointer :: ha1 ! A field with the bounds and right hand side
  real :: M(7,5), FtF(5,5) ! A matrix of full column rank and F'F [nondim]
  real :: xt(5), x(2,2,5) ! The true solution and the solved one [A]
  integer :: i, j, k, nc

  nc = 2
  do j=1,5 ; do i=1,7 ; M(i,j) = cos(real((3*i) + (7*j))) + merge(2.0, 0.0, i == j) ; enddo ; enddo
  FtF = matmul(transpose(M), M)
  allocate(ha1)
  ha1%is = 1 ; ha1%ie = 2 ; ha1%js = 1 ; ha1%je = 2
  allocate(ha1%FtSSH(2,2,5))
  do j=1,2 ; do i=1,2
    do k=1,5 ; xt(k) = real(k) * (1.0 + (0.1 * i) - (0.2 * j)) ; enddo
    do k=1,5 ; ha1%FtSSH(i,j,k) = sum(FtF(k,:) * xt(:)) ; enddo
  enddo ; enddo
  call HA_solver(ha1, nc, FtF, x)
  do j=1,2 ; do i=1,2
    do k=1,5 ; xt(k) = real(k) * (1.0 + (0.1 * i) - (0.2 * j)) ; enddo
    ! The 2-norm condition number of FtF is 23.6, and the measured error is 2.2e-15 for values of up to ~5.
    call check_real_array(error, x(i,j,:), xt, more="SPD solution", thr=1.0e-11)
  enddo ; enddo
  deallocate(ha1%FtSSH) ; deallocate(ha1)
end subroutine test_solver_spd

!> Only the diagonal and the entries below it of FtF are read, as documented for HA_accum.
subroutine test_solver_lower_only(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(HA_type), pointer :: ha1 ! A field with the bounds and right hand side
  real :: FtF(3,3), FtFg(3,3) ! A symmetric positive definite matrix and a copy with a garbage upper triangle
  real :: xt(3), x(1,1,3) ! The true and solved solutions [A]
  integer :: k

  FtF = reshape((/4.0, 1.0, 0.5,  1.0, 3.0, -0.25,  0.5, -0.25, 2.0/), (/3,3/))
  FtFg = FtF
  FtFg(1,2) = 1.0e30 ; FtFg(1,3) = -7.0e29 ; FtFg(2,3) = 3.0e31
  xt = (/1.5, -2.0, 0.75/)
  allocate(ha1)
  ha1%is = 1 ; ha1%ie = 1 ; ha1%js = 1 ; ha1%je = 1
  allocate(ha1%FtSSH(1,1,3))
  do k=1,3 ; ha1%FtSSH(1,1,k) = sum(FtF(k,:) * xt(:)) ; enddo
  call HA_solver(ha1, 1, FtFg, x)
  ! Exact arithmetic is only perturbed by round-off of a few times 1e-16 for this well conditioned matrix.
  call check_real_array(error, x(1,1,:), xt, more="solution with garbage in the upper triangle", thr=1.0e-13)
  deallocate(ha1%FtSSH) ; deallocate(ha1)
end subroutine test_solver_lower_only

!> The identity matrix returns the right hand side and a diagonal one divides by the diagonal.
subroutine test_solver_diagonal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(HA_type), pointer :: ha1 ! A field with the bounds and right hand side
  real :: FtF(5,5), x(2,1,5) ! The matrix and the solution [A]
  integer :: k

  allocate(ha1)
  ha1%is = 1 ; ha1%ie = 2 ; ha1%js = 1 ; ha1%je = 1
  allocate(ha1%FtSSH(2,1,5))
  do k=1,5 ; ha1%FtSSH(1,1,k) = real(k) - 3.0 ; ha1%FtSSH(2,1,k) = 0.1 * k ; enddo
  FtF = 0.0 ; do k=1,5 ; FtF(k,k) = 1.0 ; enddo
  call HA_solver(ha1, 2, FtF, x)
  call check_real_array(error, x(1,1,:), ha1%FtSSH(1,1,:), more="identity, point 1", thr=0.0)
  call check_real_array(error, x(2,1,:), ha1%FtSSH(2,1,:), more="identity, point 2", thr=0.0)

  do k=1,5 ; FtF(k,k) = real(k * k) ; enddo
  call HA_solver(ha1, 2, FtF, x)
  do k=1,5
    ! sqrt(k^2) = k exactly for these integers, so the error is the rounding of tmp1 = 1/L(m,m), which the
    ! solver applies twice, and of the products with it, a few ulp of the quotient.
    call check_real(error, x(1,1,k), (real(k) - 3.0) / real(k * k), more="diagonal system, point 1", thr=1.0e-14)
    call check_real(error, x(2,1,k), (0.1 * k) / real(k * k), more="diagonal system, point 2", thr=1.0e-14)
  enddo
  deallocate(ha1%FtSSH) ; deallocate(ha1)
end subroutine test_solver_diagonal

!> Registering a field makes it the head of the list and increments the field count.
subroutine test_register(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type

  call unit_no_scaling_init(US)
  call setup_cs(CS, (/1.0e-4/), (/0.0/), (/1.0/), (/0.0/), US)
  call check(error, CS%length, 1, more="one field is registered")
  call check(error, trim(CS%list%this%key) == "ssh", .true., more="the first key")
  call check(error, CS%list%this%grid == "h", .true., more="the first grid")
  call HA_register("ubt", "u", CS)
  call check(error, CS%length, 2, more="two fields are registered")
  call check(error, trim(CS%list%this%key) == "ubt", .true., more="the newest field is the head of the list")
  call check(error, trim(CS%list%next%this%key) == "ssh", .true., more="the older field is next")
  CS%HAready = .false.
  call HA_register("vbt", "v", CS)
  call check(error, CS%length, 2, more="no registration if the analysis is not ready")
  call unit_scaling_end(US)
end subroutine test_register

!> Over a whole number of periods of one constituent the basis functions 1, cos and sin are orthogonal and
!! the squared norms of cos and sin are N/2.  This checks the orthogonality within a single constituent: over the
!! whole periods of one constituent the products with other constituents do not vanish, which is why the fits of
!! several constituents need the full normal equations.
subroutine test_ftf_orthogonal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: x(:,:,:), ref(:,:) ! Fitted coefficients and reference [A]
  integer :: nt ! The number of samples

  call unit_no_scaling_init(US)
  ! A 12 hour period sampled hourly gives 12 samples per period; 8 periods give 96 samples.
  call setup_cs(CS, (/2.0 * pi / (12.0 * hour)/), (/0.0/), (/1.0/), (/0.0/), US)
  nt = 96
  call accumulate(CS, G, 0.0, hour, nt, 1.0, (/1.0/), (/1.0/), x, ref)
  ! The sums of sines and cosines over whole periods vanish to ~1e-15 per term.
  call check_real(error, CS%list%this%FtF(1,1), real(nt), more="FtF(1,1) = N", thr=0.0)
  call check_real(error, CS%list%this%FtF(2,1), 0.0, more="sum cos", thr=1.0e-12)
  call check_real(error, CS%list%this%FtF(3,1), 0.0, more="sum sin", thr=1.0e-12)
  call check_real(error, CS%list%this%FtF(2,2), real(nt) / 2.0, more="sum cos^2", thr=1.0e-12)
  call check_real(error, CS%list%this%FtF(3,3), real(nt) / 2.0, more="sum sin^2", thr=1.0e-12)
  call check_real(error, CS%list%this%FtF(3,2), 0.0, more="sum sin*cos", thr=1.0e-12)
  call unit_scaling_end(US)
end subroutine test_ftf_orthogonal

!> The accumulated FtF equals the lower triangle of the sums of products computed independently.  (The upper
!! triangle is not used by the solver, and the cos-sin product of each constituent is accumulated above the diagonal
!! as well as below it, so only the lower triangle is checked.)
subroutine run_ftf_direct(error, rescaled)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical, intent(in) :: rescaled !< If true, rescale the units of time
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: x(:,:,:), ref(:,:) ! Fitted coefficients and reference [A]
  real :: F(5), expected(5,5) ! One row of the basis functions and the expected FtF [nondim]
  real :: t, arg ! The time [s] and the argument [rad]
  integer :: n, nt, r, c, k
  character(len=40) :: lbl

  call init_US(US, rescaled)
  call setup_cs(CS, (/tidal_frequency("M2"), tidal_frequency("K1")/), (/0.3, -1.1/), (/0.95, 1.07/), &
                (/0.05, -0.2/), US)
  nt = 200
  call accumulate(CS, G, 5.0 * hour, 1.5 * hour, nt, 0.5, (/1.0, 0.5/), (/0.2, -0.4/), x, ref)
  expected = 0.0
  do n=0,nt-1
    t = (5.0 * hour) + (n * 1.5 * hour)
    F(1) = 1.0
    do k=1,2
      arg = (om_s(CS, k) * t) + (CS%phase0(k) + CS%tide_un(k))
      F((2*k)) = CS%tide_fn(k) * cos(arg) ; F((2*k)+1) = CS%tide_fn(k) * sin(arg)
    enddo
    do r=1,5 ; do c=1,r ; expected(r,c) = expected(r,c) + (F(r) * F(c)) ; enddo ; enddo
  enddo
  do r=1,5 ; do c=1,r
    write(lbl,'(a,i0,a,i0,a)') "FtF(", r, ",", c, ")"
    ! The same products are summed, so the difference is only the rounding of the sum (~1e-14 of 200).
    call check_real(error, CS%list%this%FtF(r,c), expected(r,c), more=trim(lbl), thr=1.0e-11)
  enddo ; enddo
  call unit_scaling_end(US)
end subroutine run_ftf_direct

!> Run run_ftf_direct without rescaling
subroutine test_ftf_direct(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_ftf_direct(error, .false.)
end subroutine test_ftf_direct

!> Run run_ftf_direct with the units of time rescaled
subroutine test_ftf_direct_rs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_ftf_direct(error, .true.)
end subroutine test_ftf_direct_rs

!> A signal made of a mean and cosines and sines at the fitted frequencies over many periods is recovered exactly.
subroutine run_fit_exact(error, rescaled)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical, intent(in) :: rescaled !< If true, rescale the units of time
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: x(:,:,:), ref(:,:) ! Fitted coefficients and reference [A]
  real :: a(4), b(4) ! The coefficients [A]

  call init_US(US, rescaled)
  call four_constituents(CS, US)
  a = (/1.0, -0.4, 0.3, 0.12/) ; b = (/-0.5, 0.7, 0.25, -0.35/)
  ! 60 days sampled hourly
  call accumulate(CS, G, 0.0, hour, 1440, 2.5, a, b, x, ref)
  call check_coeffs(error, x, ref, 2.5, a, b, fit_tol, "M2,S2,K1,O1 + mean")
  call unit_scaling_end(US)
end subroutine run_fit_exact

!> Run run_fit_exact without rescaling
subroutine test_fit_exact(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_fit_exact(error, .false.)
end subroutine test_fit_exact

!> Run run_fit_exact with the units of time rescaled
subroutine test_fit_exact_rs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_fit_exact(error, .true.)
end subroutine test_fit_exact_rs

!> A constant field has a zero fit of all constituents and a mean equal to the constant.
subroutine test_constant(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: x(:,:,:), ref(:,:) ! Fitted coefficients and reference [A]
  real :: z(4) ! Zero coefficients [A]

  call unit_no_scaling_init(US)
  call four_constituents(CS, US)
  z = 0.0
  call accumulate(CS, G, 0.0, hour, 1440, 7.0, z, z, x, ref)
  ! The data minus the reference is exactly zero, so the fit is exactly zero.
  call check_coeffs(error, x, ref, 7.0, z, z, 0.0, "constant field")
  call unit_scaling_end(US)
end subroutine test_constant

!> Nonzero equilibrium phases and nodal amplitude and phase factors are part of the basis.
subroutine run_fit_nodal(error, rescaled)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical, intent(in) :: rescaled !< If true, rescale the units of time
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: x(:,:,:), ref(:,:) ! Fitted coefficients and reference [A]
  real :: a(3), b(3) ! The coefficients [A]

  call init_US(US, rescaled)
  call setup_cs(CS, (/tidal_frequency("M2"), tidal_frequency("K1"), tidal_frequency("O1")/), &
                (/2.0, -0.7, 4.1/), (/0.963, 1.12, 1.05/), (/-0.036, 0.15, 0.19/), US)
  a = (/1.2, 0.3, -0.6/) ; b = (/0.4, -0.8, 0.5/)
  call accumulate(CS, G, 0.0, hour, 1440, -1.0, a, b, x, ref)
  call check_coeffs(error, x, ref, -1.0, a, b, fit_tol, "phases and nodal factors")
  call unit_scaling_end(US)
end subroutine run_fit_nodal

!> Run run_fit_nodal without rescaling
subroutine test_fit_nodal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_fit_nodal(error, .false.)
end subroutine test_fit_nodal

!> Run run_fit_nodal with the units of time rescaled
subroutine test_fit_nodal_rs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_fit_nodal(error, .true.)
end subroutine test_fit_nodal_rs

!> The recovered coefficients do not depend on when the analysis window starts, how long it is, or the sampling
!! interval, provided that the signal is in the span of the basis.
subroutine run_window_independent(error, rescaled)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical, intent(in) :: rescaled !< If true, rescale the units of time
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: x(:,:,:), ref(:,:) ! Fitted coefficients and reference [A]
  real :: a(4), b(4) ! The coefficients [A]
  real :: t0(3), dts(3) ! The start times [s] and sampling intervals [s]
  integer :: nts(3), w
  character(len=40) :: lbl

  call init_US(US, rescaled)
  a = (/1.0, -0.4, 0.3, 0.12/) ; b = (/-0.5, 0.7, 0.25, -0.35/)
  t0 = (/0.0, 123.0 * day, 777.0 * day + 1800.0/) ; dts = (/hour, 2.0 * hour, 1800.0/)
  nts = (/1000, 700, 2500/)
  do w=1,3
    call four_constituents(CS, US)
    call accumulate(CS, G, t0(w), dts(w), nts(w), 0.75, a, b, x, ref)
    write(lbl,'(a,i0)') "window ", w
    ! The sample times reach 7.2e7 s, but the basis functions of the test and of HA_accum have the same arguments,
    ! so the error is still only the round-off of the sums and the solve.
    call check_coeffs(error, x, ref, 0.75, a, b, fit_tol, trim(lbl))
  enddo
  call unit_scaling_end(US)
end subroutine run_window_independent

!> Run run_window_independent without rescaling
subroutine test_window_independent(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_window_independent(error, .false.)
end subroutine test_window_independent

!> Run run_window_independent with the units of time rescaled
subroutine test_window_independent_rs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_window_independent(error, .true.)
end subroutine test_window_independent_rs

!> A signal delayed by tau has the same amplitude and the coefficients of each constituent are rotated by w*tau.
subroutine run_time_shift(error, rescaled)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical, intent(in) :: rescaled !< If true, rescale the units of time
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: x(:,:,:), ref(:,:) ! Fitted coefficients and reference [A]
  real :: a(4), b(4), a2(4), b2(4) ! The original and expected rotated coefficients [A]
  real :: tau, delta ! The delay [s] and the phase rotation [rad]
  integer :: k

  call init_US(US, rescaled)
  a = (/1.0, -0.4, 0.3, 0.12/) ; b = (/-0.5, 0.7, 0.25, -0.35/)
  tau = 3.7 * hour
  call four_constituents(CS, US)
  do k=1,4
    delta = om_s(CS, k) * tau
    a2(k) = (a(k) * cos(delta)) - (b(k) * sin(delta))
    b2(k) = (a(k) * sin(delta)) + (b(k) * cos(delta))
  enddo
  call accumulate(CS, G, 0.0, hour, 1440, 0.0, a, b, x, ref, tshift=tau)
  call check_coeffs(error, x, ref, 0.0, a2, b2, fit_tol, "rotated coefficients")
  do k=1,4
    call check_real(error, hypot(x(1,1,2*k), x(1,1,(2*k)+1)) / pat(1,1), hypot(a(k), b(k)), &
                    more="amplitude is unchanged by a delay", thr=fit_tol)
  enddo
  call unit_scaling_end(US)
end subroutine run_time_shift

!> Run run_time_shift without rescaling
subroutine test_time_shift(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_time_shift(error, .false.)
end subroutine test_time_shift

!> Run run_time_shift with the units of time rescaled
subroutine test_time_shift_rs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_time_shift(error, .true.)
end subroutine test_time_shift_rs

!> Fitting a linear combination of two signals gives the same combination of the fits.
subroutine test_linearity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(harmonic_analysis_CS) :: CS1, CS2, CS3 ! The control structures
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: x1(:,:,:), x2(:,:,:), x3(:,:,:), r1(:,:), r2(:,:), r3(:,:) ! Fits and references [A]
  real :: a(4), b(4), a2(4), b2(4) ! Coefficients [A]
  real :: xom ! The frequency of an unfitted constituent [rad s-1]
  integer :: k

  call unit_no_scaling_init(US)
  a = (/1.0, -0.4, 0.3, 0.12/) ; b = (/-0.5, 0.7, 0.25, -0.35/)
  a2 = (/0.2, 0.9, -0.1, 0.6/) ; b2 = (/0.3, -0.2, 0.8, 0.1/)
  xom = tidal_frequency("N2") ! An unfitted constituent, so that the fits are least-squares fits to non-basis data
  call four_constituents(CS1, US) ; call four_constituents(CS2, US) ; call four_constituents(CS3, US)
  call accumulate(CS1, G, 0.0, hour, 800, 1.0, a, b, x1, r1, xom=xom, xamp=0.3)
  call accumulate(CS2, G, 0.0, hour, 800, -2.0, a2, b2, x2, r2, xom=xom, xamp=-0.5)
  ! 2.5 * (first field) - 1.5 * (second field), built from data scaled by the factors: the signal is linear in
  ! (m, a, b, xamp), so sum the signals with the combined parameters.
  call accumulate(CS3, G, 0.0, hour, 800, (2.5 * 1.0) + (-1.5 * (-2.0)), (2.5 * a) - (1.5 * a2), &
                  (2.5 * b) - (1.5 * b2), x3, r3, xom=xom, xamp=(2.5 * 0.3) - (1.5 * (-0.5)))
  ! The mean is x(:,:,1) + ref, and the reference is also linear in the data, so compare x(:,:,1) directly.
  do k=1,9
    ! Round-off of the accumulation and solve, amplified by the condition number (see fit_tol).
    call check_real_array(error, reshape(x3(:,:,k) - ((2.5 * x1(:,:,k)) - (1.5 * x2(:,:,k))), (/ni*nj/)), &
                          (/(0.0, k=1,ni*nj)/), more="linear combination of fits", thr=fit_tol)
  enddo
  call unit_scaling_end(US)
end subroutine test_linearity

!> An unfitted constituent far in frequency from all fitted ones has only a small effect on the fit.
subroutine test_unfitted_far(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: x(:,:,:), ref(:,:) ! Fitted coefficients and reference [A]
  real :: a(4), b(4) ! The coefficients [A]
  real :: amp, errmax ! The unfitted amplitude and the largest coefficient error [A]
  integer :: i, j, k

  call unit_no_scaling_init(US)
  a = (/1.0, -0.4, 0.3, 0.12/) ; b = (/-0.5, 0.7, 0.25, -0.35/)
  amp = 0.5
  call four_constituents(CS, US)
  ! An M4 signal (twice the M2 frequency) is separated by at least 0.8e-4 rad/s from every fitted frequency, which
  ! is over 100 times the resolution 2*pi/T of the 60 day window, so its leakage into any coefficient is only
  ! a fraction of 1/(w T) ~ 1e-3 of its amplitude (measured: 1.6e-3).
  call accumulate(CS, G, 0.0, hour, 1440, 0.0, a, b, x, ref, xom=2.0 * tidal_frequency("M2"), xamp=amp)
  errmax = 0.0
  do k=2,9 ; do j=1,nj ; do i=1,ni
    errmax = max(errmax, abs(x(i,j,k) - (pat(i,j) * merge(a(k/2), b(k/2), mod(k,2) == 0))) / pat(i,j))
  enddo ; enddo ; enddo
  call check(error, errmax < 0.005 * amp, .true., &
             more="far unfitted constituent changed a coefficient by more than 0.5% of its amplitude, error / " // &
             "amplitude = "//to_string(errmax / amp))
  call unit_scaling_end(US)
end subroutine test_unfitted_far

!> An unfitted constituent close to a fitted one (N2 near M2) leaks far more than a distant one.
subroutine test_unfitted_near(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: x(:,:,:), ref(:,:) ! Fitted coefficients and reference [A]
  real :: a(4), b(4) ! The coefficients [A]
  real :: amp, errnear, errfar ! The unfitted amplitude and the M2 coefficient errors [A]

  call unit_no_scaling_init(US)
  a = (/1.0, -0.4, 0.3, 0.12/) ; b = (/-0.5, 0.7, 0.25, -0.35/)
  amp = 0.5
  call four_constituents(CS, US)
  call accumulate(CS, G, 0.0, hour, 1440, 0.0, a, b, x, ref, xom=tidal_frequency("N2"), xamp=amp)
  errnear = hypot(x(1,1,2) - (pat(1,1) * a(1)), x(1,1,3) - (pat(1,1) * b(1))) / pat(1,1)
  call four_constituents(CS, US)
  call accumulate(CS, G, 0.0, hour, 1440, 0.0, a, b, x, ref, xom=2.0 * tidal_frequency("M2"), xamp=amp)
  errfar = hypot(x(1,1,2) - (pat(1,1) * a(1)), x(1,1,3) - (pat(1,1) * b(1))) / pat(1,1)
  call check(error, errnear > 10.0 * errfar, .true., &
             more="N2 (unfitted, near M2) should perturb M2 more than 10 times as much as M4, M2 error / amplitude = " &
             //to_string(errnear / amp)//" and "//to_string(errfar / amp))
  call unit_scaling_end(US)
end subroutine test_unfitted_near

!> Samples before the start or after the end of the window, and when analysis is disabled, change nothing.
subroutine test_window_ignored(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real :: data(ni,nj) ! The field [A]
  real :: ftf11 ! The accumulated number of samples [nondim]

  call unit_no_scaling_init(US)
  call four_constituents(CS, US)
  CS%time_start = set_time(10 * 3600) ; CS%time_end = set_time(20 * 3600)
  data = 1.0
  call HA_accum("ssh", data, set_time(5 * 3600), G, CS)
  call check(error, .not.allocated(CS%list%this%FtF), .true., more="accumulated a sample before the window start")
  call HA_accum("ssh", data, set_time(10 * 3600), G, CS)
  call HA_accum("ssh", data, set_time(12 * 3600), G, CS)
  call HA_accum("ssh", data, set_time(14 * 3600), G, CS)
  ftf11 = CS%list%this%FtF(1,1)
  call check_real(error, ftf11, 3.0, more="three samples in the window", thr=0.0)
  call HA_accum("ssh", data, set_time(21 * 3600), G, CS) ! After the end
  call check_real(error, CS%list%this%FtF(1,1), 3.0, more="sample after the window", thr=0.0)
  CS%HAready = .false.
  call HA_accum("ssh", data, set_time(15 * 3600), G, CS)
  call check_real(error, CS%list%this%FtF(1,1), 3.0, more="analysis disabled", thr=0.0)
  call unit_scaling_end(US)
end subroutine test_window_ignored

!> A field whose key was not registered is not accumulated and does not disturb registered fields.
subroutine test_unregistered_key(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real :: data(ni,nj) ! The field [A]

  call unit_no_scaling_init(US)
  call four_constituents(CS, US)
  data = 1.0
  call HA_accum("bsl", data, set_time(3600), G, CS)
  call check(error, .not.allocated(CS%list%this%FtF), .true., more="accumulated an unregistered key")
  call HA_accum("ssh", data, set_time(3600), G, CS)
  call HA_accum("bsl", data, set_time(7200), G, CS)
  call check_real(error, CS%list%this%FtF(1,1), 1.0, more="only the registered field is accumulated", thr=0.0)
  call unit_scaling_end(US)
end subroutine test_unregistered_key

!> Two fields that are registered in the same control structure are found by their keys and accumulated in their
!! own arrays, with their own sizes and numbers of samples, and the fits of both recover their own coefficients.
subroutine run_two_fields(error, rescaled)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical, intent(in) :: rescaled !< If true, rescale the units of time
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  type(HA_type), pointer :: hs, hu ! The accumulators of the two fields
  real :: ssh(ni,nj), ubt(ni+1,nj) ! The two fields, which have different sizes [A]
  real, allocatable :: xs(:,:,:), xu(:,:,:) ! The fitted coefficients of the two fields [A]
  real :: as(4), bs(4), au(4), bu(4) ! The coefficients of the two signals [A]
  real :: t, sig_s, sig_u ! A time [s] and the values of the two signals [A]
  integer :: i, j, n, nt, nskip

  call init_US(US, rescaled)
  as = (/1.0, -0.4, 0.3, 0.12/) ; bs = (/-0.5, 0.7, 0.25, -0.35/)
  au = (/-0.3, 0.8, 0.05, 0.4/) ; bu = (/0.6, 0.1, -0.7, 0.2/)
  call four_constituents(CS, US)
  call HA_register("ubt", "u", CS)
  ! The second field starts later, so that the numbers of samples of the two fields differ.
  nt = 1440 ; nskip = 240
  do n=0,nt-1
    t = n * hour
    sig_s = signal(CS, t, 2.5, as, bs) ; sig_u = signal(CS, t, -0.8, au, bu)
    do j=1,nj ; do i=1,ni ; ssh(i,j) = pat(i,j) * sig_s ; enddo ; enddo
    do j=1,nj ; do i=1,ni+1 ; ubt(i,j) = pat(i,j) * sig_u ; enddo ; enddo
    call HA_accum("ssh", ssh, time_at(t), G, CS)
    if (n >= nskip) call HA_accum("ubt", ubt, time_at(t), G, CS)
  enddo
  hu => CS%list%this ; hs => CS%list%next%this
  call check(error, trim(hu%key) == "ubt" .and. trim(hs%key) == "ssh", .true., more="the keys of the two fields")
  call check_real(error, hs%FtF(1,1), real(nt), more="the number of samples of the first field", thr=0.0)
  call check_real(error, hu%FtF(1,1), real(nt - nskip), more="the number of samples of the second field", thr=0.0)
  call check(error, hu%ie, ni+1, more="the size of the second field")
  call check(error, hs%ie, ni, more="the size of the first field")
  allocate(xs(ni,nj,9), xu(ni+1,nj,9))
  call HA_solver(hs, CS%nc, hs%FtF, xs)
  call HA_solver(hu, CS%nc, hu%FtF, xu)
  call check_coeffs(error, xs, hs%ref, 2.5, as, bs, fit_tol, "first field")
  call check_coeffs(error, xu, hu%ref, -0.8, au, bu, fit_tol, "second field")
  call unit_scaling_end(US)
end subroutine run_two_fields

!> Run run_two_fields without rescaling
subroutine test_two_fields(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_two_fields(error, .false.)
end subroutine test_two_fields

!> Run run_two_fields with the units of time rescaled
subroutine test_two_fields_rs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_two_fields(error, .true.)
end subroutine test_two_fields_rs

!> With the default reference date of HA_init, the first day of year 1, a run in about the year 2000 has times of
!! about 6.3e10 s since the reference time, and arguments of the basis functions of about 1e7 rad.  The fit is
!! still exact, as the signal is built from the same basis.
subroutine run_far_times(error, rescaled)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical, intent(in) :: rescaled !< If true, rescale the units of time
  type(harmonic_analysis_CS) :: CS ! The control structure
  type(ocean_grid_type) :: G ! The unused grid
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: x(:,:,:), ref(:,:) ! Fitted coefficients and reference [A]
  real :: a(4), b(4) ! The coefficients [A]
  real :: t0 ! The time of the first sample [s]

  call init_US(US, rescaled)
  call four_constituents(CS, US)
  a = (/1.0, -0.4, 0.3, 0.12/) ; b = (/-0.5, 0.7, 0.25, -0.35/)
  t0 = (730000.0 * day) + (5.0 * hour)
  CS%time_start = time_at(t0)
  CS%time_end = time_at(t0 + (100.0 * day))
  call accumulate(CS, G, t0, hour, 1440, 0.4, a, b, x, ref)
  call check_coeffs(error, x, ref, 0.4, a, b, fit_tol, "times of 6.3e10 s")
  call unit_scaling_end(US)
end subroutine run_far_times

!> Run run_far_times without rescaling
subroutine test_far_times(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_far_times(error, .false.)
end subroutine test_far_times

!> Run run_far_times with the units of time rescaled
subroutine test_far_times_rs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_far_times(error, .true.)
end subroutine test_far_times_rs

end module MOM_harmonic_analysis_tests
