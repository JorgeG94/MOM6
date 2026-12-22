! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the streaming band-pass filter in MOM_streaming_filter.
!!
!! Filt_accum advances, with a time step dt (the interval between calls), the ODEs of Xu and Zaron (2024),
!!
!!     ds/dt = w * u1,        du1/dt = -w * (s - alpha * u) - alpha * w * u1,
!!
!! (written as c1 = w*dt, c2 = 1 - alpha*c1 in the code), driven by the model field u.  In the Laplace domain this is
!! the band-pass filter H(s) = alpha*w*s / (s^2 + alpha*w*s + w^2), with unit gain and zero phase at s = i*w, zero
!! gain at zero frequency and at infinite frequency, and with H(i*Omega) = H(i*w^2/Omega) in magnitude.
!! The time-stepped scheme is a linear, time-invariant recurrence for the state (s, u1), so its steady-state response
!! to a sinusoid is known exactly in closed form for the discrete steps, and the tests compare with that as well as
!! with the continuous H.  Here the control structure is filled in by hand.  Filt_register and Filt_init, which
!! depend on the restart and parameter file machinery, and the restart of the filters are tested with the fixture
!! in MOM_streaming_filter_init_tests.
module MOM_streaming_filter_tests

use MOM_streaming_filter, only : Filt_accum, Filter_CS
use MOM_time_manager, only : time_type, set_time
use MOM_unit_scaling, only : unit_scale_type, unit_no_scaling_init, unit_scaling_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

integer, parameter :: ni = 2 !< The number of points in the first dimension of the test fields
integer, parameter :: nj = 3 !< The number of points in the second dimension of the test fields
real, parameter :: pi = 4.0 * atan(1.0) !< The ratio of the circumference to the diameter of a circle [nondim]
real, parameter :: w_f = 2.0 * pi / 1000.0 !< The filter target frequency, for a period of 1000 s [rad s-1]
real, parameter :: alpha0 = 0.5 !< The bandwidth parameter of the filters in most tests [nondim]
integer, parameter :: n_spin = 60000 !< The number of steps of a steady-state run.  The transients decay by
                                     !! sqrt(1 - alpha*w*dt) per step, at about alpha*w/2 = 1.6e-3 s-1, so they are
                                     !! e^-94 of the initial transient at the end of the run and e^-82 at the start
                                     !! of the measuring window.
integer, parameter :: n_win = 8000 !< The number of steps at the end of the run used to measure the response, a
                                   !! multiple of each of the test periods 250, 500, 1000 and 2000 [steps].
real, parameter :: eps = 1.0e-9 !< The tolerance for comparisons with exact discrete expressions [nondim].  The
                                !! transient is at most e^-82 and the lock-in sums 8000 terms (~1e-13 rounding).

contains

!> Collect the filter tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  ! The pointer test is first, as the other tests stop with a null pointer if Filt_accum does not set it.
  tests = [ &
    new_unittest("output pointer refers to the filter state", test_pointer), &
    new_unittest("first two steps match the hand recurrence", test_first_steps), &
    new_unittest("repeated call at the same time does not step", test_same_time), &
    new_unittest("unit gain and zero phase at the target frequency", test_target_gain), &
    new_unittest("s1 is the quadrature of u1 at the target", test_quadrature), &
    new_unittest("constant input is rejected", test_constant), &
    new_unittest("steady state matches the exact discrete transfer function", test_discrete_transfer), &
    new_unittest("steady state approximates the continuous transfer function", test_continuous_transfer), &
    new_unittest("steady state with model-like time steps matches the discrete response", test_model_steps), &
    new_unittest("far-off frequencies are attenuated", test_attenuation), &
    new_unittest("gain is symmetric under Omega -> w^2/Omega", test_gain_symmetry), &
    new_unittest("larger alpha gives a wider band", test_bandwidth), &
    new_unittest("superposition", test_superposition), &
    new_unittest("time invariance", test_time_invariance), &
    new_unittest("points are filtered independently and linearly", test_pointwise_linear), &
    new_unittest("filters in one structure are independent", test_filters_independent) ]
end subroutine collect_tests

!> Set up a control structure for nf filters on a 2 by 3 grid with all state variables zero.
subroutine setup_filter(CS, om, alpha)
  type(Filter_CS), intent(out) :: CS !< The filter control structure
  real, intent(in) :: om(:) !< The target frequencies [rad s-1]
  real, intent(in) :: alpha(:) !< The bandwidth parameters [nondim]

  CS%nf = size(om)
  CS%is = 1 ; CS%ie = ni ; CS%js = 1 ; CS%je = nj
  allocate(CS%filter_omega(CS%nf), source=om)
  allocate(CS%filter_alpha(CS%nf), source=alpha)
  allocate(CS%s1(ni,nj,CS%nf), source=0.0)
  allocate(CS%u1(ni,nj,CS%nf), source=0.0)
end subroutine setup_filter

!> Step the filter n=0..N times, dt seconds apart (by default 1 s), with input u(n,:,:), and return the output of
!! filter k at point (1,1) and (ni,nj) in y(n,1:2) and the state s1 in ys(n,1:2).
subroutine run_filter(CS, US, u, k, y, ys, dt)
  type(Filter_CS), target, intent(inout) :: CS !< The filter control structure
  type(unit_scale_type), intent(in) :: US !< A dimensional unit scaling type
  real, intent(in) :: u(0:,:,:) !< The input field at each step [A]
  integer, intent(in) :: k !< The filter whose output is returned
  real, intent(out) :: y(0:,:) !< The filtered field at the two points [A]
  real, optional, intent(out) :: ys(0:,:) !< The dummy variable at the two points [A]
  integer, optional, intent(in) :: dt !< The time step [s], by default 1
  ! Local variables
  real, dimension(:,:,:), pointer :: u1 => NULL() ! The filter output [A]
  integer :: n, dt_s ! The step number and the time step [s]

  dt_s = 1 ; if (present(dt)) dt_s = dt
  do n=0,ubound(u,1)
    call Filt_accum(u(n,:,:), u1, set_time(n * dt_s), US, CS)
    y(n,1) = u1(1,1,k) ; y(n,2) = u1(ni,nj,k)
    if (present(ys)) then ; ys(n,1) = CS%s1(1,1,k) ; ys(n,2) = CS%s1(ni,nj,k) ; endif
  enddo
end subroutine run_filter

!> The spatial pattern of the test input [nondim]
real function pat(i, j)
  integer, intent(in) :: i !< First index
  integer, intent(in) :: j !< Second index
  pat = 1.0 + (0.5 * i) + (0.25 * j)
end function pat

!> Drive a filter of target frequency w_f (or w) and bandwidth alpha with cos(2 pi n / period) at steps n of 1 s
!! (or dt) until steady state and return the complex amplitudes (relative to cos) of u1 and s1 measured by lock-in
!! over the final n_win (or nwin) of the n_spin (or nspin) steps.
subroutine measure(period, alpha, hu, hs, w, dt, nspin, nwin)
  real, intent(in) :: period !< The period of the drive [steps]
  real, intent(in) :: alpha !< The filter bandwidth parameter [nondim]
  complex(kind=kind(1.0)), intent(out) :: hu !< The complex amplitude of u1 per unit input amplitude [nondim]
  complex(kind=kind(1.0)), intent(out) :: hs !< The complex amplitude of s1 per unit input amplitude [nondim]
  real, optional, intent(in) :: w !< The filter target frequency, by default w_f [rad s-1]
  integer, optional, intent(in) :: dt !< The time step, by default 1 [s]
  integer, optional, intent(in) :: nspin !< The number of steps, by default n_spin
  integer, optional, intent(in) :: nwin !< The number of final steps in the lock-in sums, by default n_win; it must
                                        !! be a multiple of period
  ! Local variables
  type(Filter_CS) :: CS
  type(unit_scale_type), pointer :: US => NULL()
  real, allocatable :: u(:,:,:), y(:,:), ys(:,:)
  real :: th, ru, iu, rs, is_ ! The drive phase increment [rad] and the lock-in sums [A]
  real :: w_t ! The filter target frequency [rad s-1]
  integer :: n, i, j, dt_s, ns, nw ! Indices, the time step [s] and the numbers of steps

  w_t = w_f ; if (present(w)) w_t = w
  dt_s = 1 ; if (present(dt)) dt_s = dt
  ns = n_spin ; if (present(nspin)) ns = nspin
  nw = n_win ; if (present(nwin)) nw = nwin
  call unit_no_scaling_init(US)
  call setup_filter(CS, (/w_t/), (/alpha/))
  allocate(u(0:ns,ni,nj), y(0:ns,2), ys(0:ns,2))
  th = 2.0 * pi / period
  do n=0,ns ; do j=1,nj ; do i=1,ni ; u(n,i,j) = cos(th * n) ; enddo ; enddo ; enddo
  call run_filter(CS, US, u, 1, y, ys, dt=dt_s)
  ru = 0.0 ; iu = 0.0 ; rs = 0.0 ; is_ = 0.0
  do n=ns-nw+1,ns
    ru = ru + (y(n,1) * cos(th * n)) ; iu = iu - (y(n,1) * sin(th * n))
    rs = rs + (ys(n,1) * cos(th * n)) ; is_ = is_ - (ys(n,1) * sin(th * n))
  enddo
  hu = cmplx(2.0 * ru / nw, 2.0 * iu / nw, kind=kind(1.0))
  hs = cmplx(2.0 * rs / nw, 2.0 * is_ / nw, kind=kind(1.0))
  call unit_scaling_end(US)
end subroutine measure

!> The continuous band-pass transfer function H(i*Omega) for target frequency w and bandwidth alpha [nondim]
function h_cont(Omega, w, alpha) result(h)
  real, intent(in) :: Omega !< The drive frequency [rad s-1]
  real, intent(in) :: w !< The target frequency [rad s-1]
  real, intent(in) :: alpha !< The bandwidth parameter [nondim]
  complex(kind=kind(1.0)) :: h
  h = cmplx(0.0, alpha * w * Omega, kind=kind(1.0)) / cmplx((w * w) - (Omega * Omega), alpha * w * Omega, &
                                                            kind=kind(1.0))
end function h_cont

!> The exact discrete transfer functions of u1 and s1 for the time step of 1 s, for the input cos(theta n) applied at
!! step n and the state advanced by Filt_accum as s <- s + c1*u1 ; u1 <- -c1*(s - alpha*u) + c2*u1.  For a time
!! step dt, pass w*dt as w.
subroutine h_disc(theta, w, alpha, hu, hs)
  real, intent(in) :: theta !< The drive phase per step [rad]
  real, intent(in) :: w !< The target frequency [rad s-1], or w*dt [nondim] for a time step dt
  real, intent(in) :: alpha !< The bandwidth parameter [nondim]
  complex(kind=kind(1.0)), intent(out) :: hu !< The transfer function of u1 [nondim]
  complex(kind=kind(1.0)), intent(out) :: hs !< The transfer function of s1 [nondim]
  ! Local variables
  complex(kind=kind(1.0)) :: z, det
  real :: c1, c2 ! The filter coefficients for a step of 1 s [nondim]

  c1 = w ; c2 = 1.0 - (alpha * c1)
  z = cmplx(cos(theta), sin(theta), kind=kind(1.0))
  ! The recurrence x_n = A x_{n-1} + B u_n, with A = [[1, c1], [-c1, c2-c1^2]] and B = (0, alpha*c1), has the
  ! steady state X = z (zI - A)^-1 B for u_n = z^n.
  det = ((z - 1.0) * (z - c2 + (c1 * c1))) + (c1 * c1)
  hu = z * alpha * c1 * (z - 1.0) / det
  hs = z * alpha * c1 * c1 / det
end subroutine h_disc

!> From zero state the first call only records the time; then each step follows the hand-derived recurrence.
subroutine test_first_steps(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Filter_CS), target :: CS ! The filter
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, dimension(:,:,:), pointer :: u1 => NULL() ! The output [A]
  real :: u(ni,nj), c1, c2, s_1, u_1, s_2, u_2 ! The input [A] and hand computed values
  real :: w, al ! The filter frequency [rad s-1] and bandwidth [nondim]

  call unit_no_scaling_init(US)
  w = 0.01 ; al = 0.7
  call setup_filter(CS, (/w, 3.0 * w/), (/al, 0.2/))
  u = 4.0
  call Filt_accum(u, u1, set_time(10), US, CS)
  call check_real(error, maxval(abs(CS%u1)) + maxval(abs(CS%s1)), 0.0, more="first call must not step", thr=0.0)
  ! Step 1 of filter 1, dt = 5 s: s = 0, u1 = -c1 (0 - al u) = al c1 u
  call Filt_accum(u, u1, set_time(15), US, CS)
  c1 = w * 5.0 ; c2 = 1.0 - (al * c1)
  s_1 = 0.0 ; u_1 = al * c1 * 4.0
  call check_real(error, CS%s1(1,1,1), s_1, more="s1 after step 1", thr=0.0)
  call check_real(error, u1(2,3,1), u_1, more="u1 after step 1", thr=1.0e-15)
  ! Step 2, dt = 2 s, with a different input
  u = -1.0
  call Filt_accum(u, u1, set_time(17), US, CS)
  c1 = w * 2.0 ; c2 = 1.0 - (al * c1)
  s_2 = (c1 * u_1) + s_1
  u_2 = (-c1 * (s_2 - (al * (-1.0)))) + (c2 * u_1)
  call check_real(error, CS%s1(1,2,1), s_2, more="s1 after step 2", thr=1.0e-15)
  call check_real(error, u1(1,2,1), u_2, more="u1 after step 2", thr=1.0e-15)
  ! The second filter used its own frequency and bandwidth
  c1 = 3.0 * w * 5.0 ; u_1 = 0.2 * c1 * 4.0 ! Filter 2 after step 1
  c1 = 3.0 * w * 2.0 ; c2 = 1.0 - (0.2 * c1)
  s_2 = c1 * u_1
  u_2 = (-c1 * (s_2 - (0.2 * (-1.0)))) + (c2 * u_1)
  call check_real(error, CS%s1(1,1,2), s_2, more="filter 2 s1 after step 2", thr=1.0e-15)
  call check_real(error, u1(1,1,2), u_2, more="filter 2 u1 after step 2", thr=1.0e-15)
  call unit_scaling_end(US)
end subroutine test_first_steps

!> Calling again with the same time does not advance the state, even if the input changes, and the next step is
!! taken from the time stored before the repeated call.
subroutine test_same_time(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Filter_CS), target :: CS ! The filter
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, dimension(:,:,:), pointer :: u1 => NULL() ! The output [A]
  real :: u(ni,nj) ! The input [A]
  real :: u_before(ni,nj,1), s_before(ni,nj,1) ! The saved output and dummy variable [A]
  real :: s_exp(ni,nj), u_exp(ni,nj) ! The hand computed dummy variable and output after the next step [A]
  real :: c1, c2 ! The filter coefficients for the next step [nondim]

  call unit_no_scaling_init(US)
  call setup_filter(CS, (/w_f/), (/alpha0/))
  u = 1.0
  call Filt_accum(u, u1, set_time(0), US, CS)
  call Filt_accum(u, u1, set_time(1), US, CS)
  call Filt_accum(u, u1, set_time(2), US, CS)
  u_before = CS%u1 ; s_before = CS%s1
  u = 17.0
  call Filt_accum(u, u1, set_time(2), US, CS)
  call check_real_array(error, reshape(CS%u1, (/ni*nj/)), reshape(u_before, (/ni*nj/)), more="u1 at the same time", &
                        thr=0.0)
  call check_real_array(error, reshape(CS%s1, (/ni*nj/)), reshape(s_before, (/ni*nj/)), more="s1 at the same time", &
                        thr=0.0)
  ! The next call, at 5 s, steps with dt = 3 s from the state and time before the repeated call.
  u = -2.0
  call Filt_accum(u, u1, set_time(5), US, CS)
  c1 = w_f * 3.0 ; c2 = 1.0 - (alpha0 * c1)
  s_exp(:,:) = (c1 * u_before(:,:,1)) + s_before(:,:,1)
  u_exp(:,:) = (-c1 * (s_exp(:,:) - (alpha0 * u(:,:)))) + (c2 * u_before(:,:,1))
  call check(error, maxval(abs(u_exp - u_before(:,:,1))) > 1.0e-3, "the next step should change u1")
  call check_real_array(error, reshape(CS%s1, (/ni*nj/)), reshape(s_exp, (/ni*nj/)), more="s1 after the next step", &
                        thr=1.0e-15)
  call check_real_array(error, reshape(CS%u1, (/ni*nj/)), reshape(u_exp, (/ni*nj/)), more="u1 after the next step", &
                        thr=1.0e-15)
  call unit_scaling_end(US)
end subroutine test_same_time

!> At the target frequency the steady-state gain is 1 with no phase shift, to within the O(w*dt) error of the scheme.
subroutine test_target_gain(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  complex(kind=kind(1.0)) :: hu, hs ! The measured amplitudes [nondim]

  call measure(1000.0, alpha0, hu, hs)
  ! The first-order scheme with c1 = w*dt = 6.3e-3 changes the gain and phase by a few times c1.
  call check_real(error, abs(hu), 1.0, more="gain at the target", thr=2.0e-2)
  call check_real(error, aimag(log(hu)), 0.0, more="phase at the target [rad]", thr=2.0e-2)
end subroutine test_target_gain

!> s1 is the imaginary complement of u1: at the target it is the integral of w*u1, i.e. sin if u1 is cos.
subroutine test_quadrature(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  complex(kind=kind(1.0)) :: hu, hs ! The measured amplitudes [nondim]

  call measure(1000.0, alpha0, hu, hs)
  ! sin(theta n) has the lock-in amplitude -i relative to cos; the tolerance is the scheme error (see above).
  call check_real(error, real(hs), 0.0, more="in-phase part of s1", thr=2.0e-2)
  call check_real(error, aimag(hs), -1.0, more="quadrature part of s1", thr=2.0e-2)
end subroutine test_quadrature

!> A constant input gives zero filtered output, and s1 tends to alpha times the constant.
subroutine test_constant(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Filter_CS), target :: CS ! The filter
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: u(:,:,:), y(:,:), ys(:,:)

  call unit_no_scaling_init(US)
  call setup_filter(CS, (/w_f/), (/alpha0/))
  allocate(u(0:n_spin,ni,nj), y(0:n_spin,2), ys(0:n_spin,2))
  u = 3.0
  call run_filter(CS, US, u, 1, y, ys)
  ! The e-folding time of the transient is 2/(alpha w) = 640 s, and e^-94 is far below round-off.
  call check_real(error, y(n_spin,1), 0.0, more="u1 for a constant input", thr=1.0e-12)
  call check_real(error, ys(n_spin,1), alpha0 * 3.0, more="s1 for a constant input of 3", thr=1.0e-12)
  call unit_scaling_end(US)
end subroutine test_constant

!> The steady-state responses at several frequencies agree with the exact discrete expressions.
subroutine test_discrete_transfer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  complex(kind=kind(1.0)) :: hu, hs, eu, es ! The measured and expected amplitudes [nondim]
  real :: periods(4) ! The test periods [steps]
  integer :: p
  character(len=40) :: lbl

  periods = (/250.0, 500.0, 1000.0, 2000.0/)
  do p=1,4
    call measure(periods(p), alpha0, hu, hs)
    call h_disc(2.0 * pi / periods(p), w_f, alpha0, eu, es)
    write(lbl,'(a,f6.0)') "period ", periods(p)
    call check_real(error, real(hu), real(eu), more=trim(lbl)//" Re u1", thr=eps)
    call check_real(error, aimag(hu), aimag(eu), more=trim(lbl)//" Im u1", thr=eps)
    call check_real(error, real(hs), real(es), more=trim(lbl)//" Re s1", thr=eps)
    call check_real(error, aimag(hs), aimag(es), more=trim(lbl)//" Im s1", thr=eps)
  enddo
end subroutine test_discrete_transfer

!> The steady-state responses approximate the continuous transfer function for w*dt << 1.
subroutine test_continuous_transfer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  complex(kind=kind(1.0)) :: hu, hs, hc ! The measured and continuous amplitudes [nondim]
  real :: periods(4) ! The test periods [steps]
  integer :: p
  character(len=40) :: lbl

  periods = (/250.0, 500.0, 1000.0, 2000.0/)
  do p=1,4
    call measure(periods(p), alpha0, hu, hs)
    hc = h_cont(2.0 * pi / periods(p), w_f, alpha0)
    write(lbl,'(a,f6.0)') "period ", periods(p)
    ! The scheme is first order in w*dt = 6.3e-3.  The largest difference, 6.3e-3, is at the target frequency
    ! (a phase lead of w*dt), and it is below 2.3e-3 at the other periods.
    call check_real(error, abs(hu - hc), 0.0, more=trim(lbl)//" |H_disc - H_cont|", thr=1.0e-2)
  enddo
end subroutine test_continuous_transfer

!> With model-like time steps the steady-state responses still agree with the exact discrete expressions.  Here a
!! filter with a period of 12 hours is stepped every 1800 s (24 steps per period, w*dt = 0.26), the only test in this
!! file with steps of more than 5 s.
subroutine test_model_steps(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  complex(kind=kind(1.0)) :: hu, hs, eu, es ! The measured and expected amplitudes [nondim]
  real :: periods(3) ! The input periods of 6, 12 and 18 hours [steps]
  real :: w12 ! The target frequency of a filter with a period of 12 hours [rad s-1]
  integer, parameter :: dt = 1800 ! The time step [s]
  integer, parameter :: nspin = 2400 ! The number of steps
  integer, parameter :: nwin = 720 ! The number of steps in the lock-in sums, a multiple of 12, 24 and 36
  integer :: p
  character(len=40) :: lbl

  w12 = 2.0 * pi / 43200.0
  periods = (/12.0, 24.0, 36.0/)
  ! The transients decay by sqrt(1 - alpha*w*dt) = e^-0.070 per step, so they are e^-118 of the initial transient
  ! at the start of the lock-in window.
  ! At the target (24 steps) the discrete response has a gain of 0.998 and a phase lead of 15.6 degrees, about
  ! w*dt, where the continuous filter has 1 and 0.  Whether this lead is intended is asked in #322;
  ! this test checks only that the scheme follows its own exact discrete response.
  ! The differences are below 1.4e-15; the tolerance allows for the rounding of th*n (up to ~1e-13 rad) in the input.
  do p=1,3
    call measure(periods(p), alpha0, hu, hs, w=w12, dt=dt, nspin=nspin, nwin=nwin)
    call h_disc(2.0 * pi / periods(p), w12 * real(dt), alpha0, eu, es)
    write(lbl,'(a,f4.0,a)') "period ", periods(p), " steps"
    call check_real(error, real(hu), real(eu), more=trim(lbl)//" Re u1", thr=1.0e-12)
    call check_real(error, aimag(hu), aimag(eu), more=trim(lbl)//" Im u1", thr=1.0e-12)
    call check_real(error, real(hs), real(es), more=trim(lbl)//" Re s1", thr=1.0e-12)
    call check_real(error, aimag(hs), aimag(es), more=trim(lbl)//" Im s1", thr=1.0e-12)
  enddo
end subroutine test_model_steps

!> Frequencies well away from the target are attenuated.
subroutine test_attenuation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  complex(kind=kind(1.0)) :: hu, hs ! The measured amplitudes [nondim]
  real :: g4, g2, g05 ! The gains at 4, 2 and 0.5 times the target frequency [nondim]

  call measure(250.0, alpha0, hu, hs) ; g4 = abs(hu)
  call measure(500.0, alpha0, hu, hs) ; g2 = abs(hu)
  call measure(2000.0, alpha0, hu, hs) ; g05 = abs(hu)
  ! With alpha = 0.5 the continuous gains are 0.132 (4w), 0.316 (2w) and 0.316 (w/2), the bounds leave 15% margin.
  call check(error, g4 < 0.15, "gain at 4 w is not below 0.15")
  call check(error, g2 < 0.37, "gain at 2 w is not below 0.37")
  call check(error, g05 < 0.37, "gain at w/2 is not below 0.37")
  call check(error, g4 < g2, "gain should fall further from the target")
end subroutine test_attenuation

!> The continuous gain obeys |H(Omega)| = |H(w^2 / Omega)|; the discrete scheme obeys it approximately.
subroutine test_gain_symmetry(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  complex(kind=kind(1.0)) :: hu, hs ! The measured amplitudes [nondim]
  real :: g2, g05 ! The gains at 2 and 0.5 times the target frequency [nondim]

  call measure(500.0, alpha0, hu, hs) ; g2 = abs(hu)
  call measure(2000.0, alpha0, hu, hs) ; g05 = abs(hu)
  ! The two differ by the O(w*dt) error of the scheme, at most about g2*w*dt = 2e-3; the difference is 7.5e-4.
  call check_real(error, g2, g05, more="gain at 2w vs w/2", thr=2.0e-3)
end subroutine test_gain_symmetry

!> A larger alpha widens the band, so the gain away from the target is larger.
subroutine test_bandwidth(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  complex(kind=kind(1.0)) :: hu, hs ! The measured amplitudes [nondim]
  real :: g(3) ! The gains for alpha = 0.25, 0.5 and 1 [nondim]

  call measure(500.0, 0.25, hu, hs) ; g(1) = abs(hu)
  call measure(500.0, 0.5, hu, hs) ; g(2) = abs(hu)
  call measure(500.0, 1.0, hu, hs) ; g(3) = abs(hu)
  call check(error, (g(1) < g(2)) .and. (g(2) < g(3)), "gain at 2w should increase with alpha")
  ! The continuous gains are alpha*2/sqrt(9 + 4 alpha^2) for Omega = 2 w.
  call check_real(error, g(3), 2.0 / sqrt(13.0), more="gain at 2w for alpha = 1", thr=0.05)
  call check_real(error, g(1), 0.5 / sqrt(9.25), more="gain at 2w for alpha = 0.25", thr=0.05)
end subroutine test_bandwidth

!> The response to a sum of inputs is the sum of the responses.
subroutine test_superposition(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Filter_CS) :: CS1, CS2, CS3 ! The filters
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: u1(:,:,:), u2(:,:,:), u3(:,:,:), y1(:,:), y2(:,:), y3(:,:)
  integer, parameter :: nn = 5000 ! The number of steps
  integer :: n

  call unit_no_scaling_init(US)
  allocate(u1(0:nn,ni,nj), u2(0:nn,ni,nj), u3(0:nn,ni,nj), y1(0:nn,2), y2(0:nn,2), y3(0:nn,2))
  do n=0,nn
    u1(n,:,:) = cos(2.0 * pi * n / 400.0) + 0.3
    u2(n,:,:) = sin(2.0 * pi * n / 1000.0) * exp(-real(n) / 3000.0)
    u3(n,:,:) = (2.0 * u1(n,:,:)) - (3.0 * u2(n,:,:))
  enddo
  call setup_filter(CS1, (/w_f/), (/alpha0/)) ; call setup_filter(CS2, (/w_f/), (/alpha0/))
  call setup_filter(CS3, (/w_f/), (/alpha0/))
  call run_filter(CS1, US, u1, 1, y1) ; call run_filter(CS2, US, u2, 1, y2) ; call run_filter(CS3, US, u3, 1, y3)
  ! The recurrence is linear, so the two sides differ only by round-off (~1e-16 per step, bounded growth).
  call check_real(error, maxval(abs(y3 - ((2.0 * y1) - (3.0 * y2)))), 0.0, more="max |u1(sum) - sum of u1|", &
                  thr=1.0e-13)
  call check(error, maxval(abs(y3)) > 0.05, "the test signal should produce a non-trivial output")
  call unit_scaling_end(US)
end subroutine test_superposition

!> Delaying the input by m steps delays the output by m steps.
subroutine test_time_invariance(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Filter_CS) :: CS1, CS2 ! The filters
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: u1(:,:,:), u2(:,:,:), y1(:,:), y2(:,:)
  integer, parameter :: nn = 4000, m = 137 ! The number of steps and the delay [steps]
  integer :: n

  call unit_no_scaling_init(US)
  allocate(u1(0:nn,ni,nj), u2(0:nn,ni,nj), y1(0:nn,2), y2(0:nn,2))
  u1 = 0.0 ; u2 = 0.0
  ! The first call at n=0 does not step, so the input starts at n=1.
  do n=1,nn-m ; u1(n,:,:) = cos(2.0 * pi * n / 300.0) + (0.001 * n) ; enddo
  do n=1,nn-m ; u2(n+m,:,:) = u1(n,:,:) ; enddo
  call setup_filter(CS1, (/w_f/), (/alpha0/)) ; call setup_filter(CS2, (/w_f/), (/alpha0/))
  call run_filter(CS1, US, u1, 1, y1) ; call run_filter(CS2, US, u2, 1, y2)
  ! Zero input from zero state leaves the state exactly zero, after which the operations are identical.
  call check_real(error, maxval(abs(y2(0:m,:))), 0.0, more="output before the delayed input starts", thr=0.0)
  call check_real(error, maxval(abs(y2(m+1:nn,:) - y1(1:nn-m,:))), 0.0, more="max |delayed - original|", thr=1.0e-14)
  call unit_scaling_end(US)
end subroutine test_time_invariance

!> The filter acts independently at each point, and scaling a point's input scales its output.
subroutine test_pointwise_linear(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Filter_CS), target :: CS, CSr ! The filters with the patterned and the uniform input
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, dimension(:,:,:), pointer :: u1 => NULL(), u1r => NULL() ! The filter outputs [A]
  real :: u(ni,nj), ur(ni,nj) ! The patterned and the uniform input [A]
  real :: y(ni,nj), yr(ni,nj) ! The outputs with the patterned and the uniform input [A]
  real :: max_pat ! The largest difference between the output and pat times the uniform-input output [A]
  real :: max_same ! The largest difference between the points of the uniform-input output [A]
  real :: max_ref ! The largest magnitude of the uniform-input output [A]
  integer, parameter :: nn = 3000 ! The number of steps
  integer :: n, i, j

  call unit_no_scaling_init(US)
  call setup_filter(CS, (/w_f/), (/alpha0/)) ; call setup_filter(CSr, (/w_f/), (/alpha0/))
  max_pat = 0.0 ; max_same = 0.0 ; max_ref = 0.0
  do n=0,nn
    ur(:,:) = cos(2.0 * pi * n / 700.0) + 0.5
    do j=1,nj ; do i=1,ni ; u(i,j) = pat(i,j) * ur(i,j) ; enddo ; enddo
    call Filt_accum(u, u1, set_time(n), US, CS) ; y(:,:) = u1(:,:,1)
    call Filt_accum(ur, u1r, set_time(n), US, CSr) ; yr(:,:) = u1r(:,:,1)
    ! Every point is compared, so a point that is skipped or that uses the input of another point is detected:
    ! with the uniform input all points must agree, and with the pattern each must be pat(i,j) times that.
    do j=1,nj ; do i=1,ni
      max_pat = max(max_pat, abs(y(i,j) - (pat(i,j) * yr(i,j))))
      max_same = max(max_same, abs(yr(i,j) - yr(1,1)))
    enddo ; enddo
    max_ref = max(max_ref, abs(yr(1,1)))
  enddo
  call check_real(error, max_pat, 0.0, more="max over all points of |u1 - pat * u1(uniform input)|", thr=1.0e-14)
  call check_real(error, max_same, 0.0, more="max over all points of |u1(i,j) - u1(1,1)| for a uniform input", &
                  thr=1.0e-14)
  call check(error, max_ref > 0.05, "the test signal should produce a non-trivial output")
  call unit_scaling_end(US)
end subroutine test_pointwise_linear

!> Each filter in a structure with several filters evolves exactly as it would on its own.
subroutine test_filters_independent(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Filter_CS) :: CS2, CSa, CSb ! The filters
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, allocatable :: u(:,:,:), y2a(:,:), y2b(:,:), ya(:,:), yb(:,:)
  integer, parameter :: nn = 3000 ! The number of steps
  integer :: n

  call unit_no_scaling_init(US)
  allocate(u(0:nn,ni,nj), y2a(0:nn,2), y2b(0:nn,2), ya(0:nn,2), yb(0:nn,2))
  do n=0,nn ; u(n,:,:) = cos(2.0 * pi * n / 700.0) + (0.2 * sin(2.0 * pi * n / 90.0)) ; enddo
  call setup_filter(CS2, (/w_f, 2.5 * w_f/), (/alpha0, 0.9/))
  call run_filter(CS2, US, u, 1, y2a)
  call setup_filter(CS2, (/w_f, 2.5 * w_f/), (/alpha0, 0.9/))
  call run_filter(CS2, US, u, 2, y2b)
  call setup_filter(CSa, (/w_f/), (/alpha0/)) ; call run_filter(CSa, US, u, 1, ya)
  call setup_filter(CSb, (/2.5 * w_f/), (/0.9/)) ; call run_filter(CSb, US, u, 1, yb)
  call check_real(error, maxval(abs(y2a - ya)), 0.0, more="filter 1 alone vs together", thr=0.0)
  call check_real(error, maxval(abs(y2b - yb)), 0.0, more="filter 2 alone vs together", thr=0.0)
  call check(error, maxval(abs(y2a - y2b)) > 1.0e-3, "the two filters should give different outputs")
  call unit_scaling_end(US)
end subroutine test_filters_independent

!> Filt_accum returns a pointer to the filter output held in the control structure.
subroutine test_pointer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(Filter_CS), target :: CS ! The filter
  type(unit_scale_type), pointer :: US => NULL() ! A dimensional unit scaling type
  real, dimension(:,:,:), pointer :: u1 => NULL() ! The output [A]
  real :: u(ni,nj) ! The input [A]

  call unit_no_scaling_init(US)
  call setup_filter(CS, (/w_f/), (/alpha0/))
  u = 1.0
  ! The pointer is set by every call: the first, which only records the time, one that steps, and one at the same
  ! time, which does not step.
  call Filt_accum(u, u1, set_time(0), US, CS)
  call check(error, associated(u1, CS%u1), "u1 is not associated with the filter state after the first call")
  nullify(u1)
  call Filt_accum(u, u1, set_time(3), US, CS)
  call check(error, associated(u1, CS%u1), "u1 is not associated with the filter state after a step")
  nullify(u1)
  call Filt_accum(u, u1, set_time(3), US, CS)
  call check(error, associated(u1, CS%u1), "u1 is not associated with the filter state after a call at the same time")
  call unit_scaling_end(US)
end subroutine test_pointer

end module MOM_streaming_filter_tests
