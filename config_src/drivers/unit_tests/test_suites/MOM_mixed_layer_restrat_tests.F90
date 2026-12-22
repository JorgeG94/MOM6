! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the mixed-layer restratification parameterization.
module MOM_mixed_layer_restrat_tests

use MOM_mixed_layer_restrat, only : mu, xi, rmean2ts
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check_real

implicit none ; private

public :: collect_tests

contains

!> Collect the mixed-layer restratification tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("mu shape function", test_mu), &
    new_unittest("xi structure function", test_xi), &
    new_unittest("rmean2ts running mean", test_rmean2ts) ]
end subroutine collect_tests

!> Check the stream function shape function mu(z).
subroutine test_mu(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_real(error, mu(3., 0.), 0., more="mu(3)=0", thr=0.)
  call check_real(error, mu(0., 0.), 0., more="mu(0)=0", thr=0.)
  call check_real(error, mu(-0.25, 0.), 0.7946428571428572, more="mu(-0.25)=0.7946...", thr=epsilon(1.))
  call check_real(error, mu(-0.5, 0.), 1., more="mu(-0.5)=1", thr=0.)
  call check_real(error, mu(-0.75, 0.), 0.7946428571428572, more="mu(-0.75)=0.7946...", thr=epsilon(1.))
  call check_real(error, mu(-1., 0.), 0., more="mu(-1)=0", thr=0.)
  call check_real(error, mu(-3., 0.), 0., more="mu(-3)=0", thr=0.)
  call check_real(error, mu(-0.5, 0.5), 1., more="mu(-0.5,0.5)=1", thr=0.)
  call check_real(error, mu(-1., 0.5), 0.25, more="mu(-1,0.5)=0.25", thr=0.)
  call check_real(error, mu(-1.5, 0.5), 0., more="mu(-1.5,0.5)=0", thr=0.)
  ! With dh = 0.1, as configurations use, the tail is xp = (-sigma - 1/2) / (1/2 + dh) and
  ! dd = (1 - xp**2 (3 - 2 xp))**1.2.
  ! At sigma = -1, xp = 5/6 and 1 - xp**2 (3 - 2 xp) = 2/27, where the Fox-Kemper profile is zero, so that only the
  ! tail can give mu = (2/27)**1.2.  At sigma = -1.05, below the mixed layer, xp = 11/12 and the cubic is 17/864.
  ! These pin the exponent 1 + 2 dh and the cubic, which a point with dh = 0.5 (exponent 2, xp = 1/2) does not.  The
  ! values are worked out to 40 digits; the tolerance allows for the roundoff of xp, which the cubic amplifies by up
  ! to 6 xp (1 - xp) / (1 - xp**2 (3 - 2 xp)), and for the power.
  call check_real(error, mu(-1., 0.1), 4.4014875505333416e-02, more="mu(-1,0.1)=(2/27)**1.2", &
                  thr=1.0e-14, rel=.true.)
  call check_real(error, mu(-1.05, 0.1), 8.9685496074021262e-03, more="mu(-1.05,0.1)=(17/864)**1.2", &
                  thr=1.0e-13, rel=.true.)
  ! In the upper half of the mixed layer the tail does not apply, whatever dh is.
  call check_real(error, mu(-0.25, 0.1), 0.7946428571428572, more="mu(-0.25,0.1)=mu(-0.25,0)", &
                  thr=epsilon(1.))
end subroutine test_mu

!> Check the Zhang et al. (2023) structure function xi(z).
subroutine test_xi(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_real(error, xi(0., .false.), 0., more="xi(0)=0", thr=0.)
  call check_real(error, xi(-0.75, .false.), 1., more="xi(-0.75)=1", thr=4.*epsilon(1.))
  call check_real(error, xi(-3., .false.), 0., more="xi(-3)=0", thr=0.)
  call check_real(error, xi(-0.75, .true.), 0., more="xi(-0.75,reach_bottom)=0", thr=0.)
  ! Points away from the peak pin the width of the Gaussian, xi = -(4/3) sigma exp(0.5 - (8/9) sigma**2), which is
  ! 2 exp(-1.5) at sigma = -1.5.  The values are worked out to 40 digits for the double precision arguments, and the
  ! tolerance allows for the roundoff of the exponent, which is up to about 5 in magnitude.
  call check_real(error, xi(-1.5, .false.), 4.4626032029685966e-01, more="xi(-1.5)=2 exp(-1.5)", &
                  thr=32.*epsilon(1.), rel=.true.)
  call check_real(error, xi(-2.4, .false.), 3.1528947395799235e-02, more="xi(-2.4)", &
                  thr=32.*epsilon(1.), rel=.true.)
  ! The structure function is cut off below sigma = -2.5, where it has fallen to about 2% of its peak.  These points
  ! on either side of the cutoff document the truncation.
  call check_real(error, xi(-2.49, .false.), 2.2120838037746090e-02, more="xi(-2.49), just above the cutoff", &
                  thr=32.*epsilon(1.), rel=.true.)
  call check_real(error, xi(-2.51, .false.), 0., more="xi(-2.51)=0, just below the cutoff", thr=0.)
  call check_real(error, xi(-1.5, .true.), 0., more="xi(-1.5,reach_bottom)=0", thr=0.)
end subroutine test_xi

!> Check the two time-scale running mean function.
subroutine test_rmean2ts(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_real(error, rmean2ts(3., 2., 0., 0., 3.), 3., more="rmean2ts(3,2,0,0,3)=3", thr=0.)
  call check_real(error, rmean2ts(1., 2., 0., 0., 3.), 1., more="rmean2ts(1,2,0,0,3)=1", thr=0.)
  call check_real(error, rmean2ts(4., 0., 3., 0., 1.), 1., more="rmean2ts(4,0,3,0,1)=1", thr=0.)
  call check_real(error, rmean2ts(0., 4., 0., 3., 1.), 3., more="rmean2ts(0,4,0,3,1)=3", thr=0.)
  ! With both time scales nonzero, only the one for the direction of the change may be used: a growing signal is
  ! averaged with tau_growing = 3 (weights 3/4 and 1/4) and a decaying signal with tau_decaying = 3 here.
  call check_real(error, rmean2ts(4., 0., 3., 5., 1.), 1., more="rmean2ts(4,0,3,5,1)=1", thr=0.)
  call check_real(error, rmean2ts(0., 4., 5., 3., 1.), 3., more="rmean2ts(0,4,5,3,1)=3", thr=0.)
  call check_real(error, rmean2ts(10., 2., 3., 5., 1.), 4., more="rmean2ts(10,2,3,5,1)=4", thr=0.)
  ! A decaying signal with tau_decaying = 5 has the weights 5/6 and 1/6.
  call check_real(error, rmean2ts(2., 10., 3., 5., 1.), 52./6., more="rmean2ts(2,10,3,5,1)=52/6", &
                  thr=4.*epsilon(1.)*(52./6.))
end subroutine test_rmean2ts

end module MOM_mixed_layer_restrat_tests
