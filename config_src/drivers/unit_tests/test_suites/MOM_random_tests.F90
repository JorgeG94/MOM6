! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the gridded pseudo-random number generator.
!!
!! MOM_random is the standard 32-bit Mersenne Twister (MT19937), seeded like init_genrand() of the
!! reference implementation, and returns an unsigned 32-bit output n as the real number n/(2^32-1).
!! For the same 32-bit seed, numpy.random.RandomState(seed).randint(0, 2**32, dtype=numpy.uint32)
!! returns the same sequence of integers n, so the exact values pinned here were verified
!! independently with NumPy's RandomState (MT19937).  The normally distributed numbers of
!! random_norm and random_2d_norm are sums of 12 such values minus 0.5, which were reproduced from
!! the NumPy integers by summing in the same order as the source.  The seeds that MOM_random
!! derives from the model time and the grid indices were reproduced from the source formulas.
!!
!! The seeds of the halo points in the j-direction are not tested: seed_from_index clamps the
!! global j-index at 0 in the southern halo and applies a hard-coded tripolar fold in the northern
!! halo, whatever the grid topology (issue #134).  What these seeds should be depends on the
!! topology, which the horizontal index type does not hold, so the current values are not pinned.
!!
!! The seeding in MOM_random relies on signed 32-bit integer products wrapping on overflow, which the Fortran
!! standard does not guarantee: with gfortran -ftrapv, the first call of a constructor aborts (#295).
!! Being compiler-dependent, this is not tested, but a fix that changed the sequence would fail the exact values.
module MOM_random_tests

use MOM_hor_index, only : hor_index_type
use MOM_random, only : PRNG, random_0d_constructor, random_01, random_norm
use MOM_random, only : random_2d_constructor, random_2d_01, random_2d_norm
use MOM_random, only : seed_from_index, seed_from_time
use MOM_time_manager, only : time_type, set_date, set_calendar_type, JULIAN
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, check_real, check_real_array

implicit none ; private

public :: collect_tests

contains

!> Collect the pseudo-random number generator tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("time based seeds", test_time_seeds), &
    new_unittest("prng reproducibility", test_prng_sequence), &
    new_unittest("index based seeds", test_index_seeds), &
    new_unittest("gridded generator values", test_gridded_values), &
    new_unittest("statistical distributions", test_statistics) ]
end subroutine collect_tests

!> Check the seeds that are derived from the model time.
subroutine test_time_seeds(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(time_type) :: Time ! Model time

  ! random_0d_constructor combines these seeds with its seed argument by ieor, so 1903/11/21 13:47:29 with
  ! seed 1 and 1903/11/22 13:47:29 with seed 2 both seed the twister with 212584340 and give the same stream.
  ! This is a weakness of the scalar constructor (which nothing in src uses at present), so it is not tested.
  call set_calendar_type(JULIAN)
  Time = set_date(1903, 11, 21, 13, 47, 29)
  call check(error, seed_from_time(Time), 212584341, more="time seed 1903/11/21 13:47:29")
  Time = set_date(1903, 11, 22, 13, 47, 29)
  call check(error, seed_from_time(Time), 212584342, more="time seed 1903/11/22 13:47:29")
  Time = set_date(1903, 11, 21, 13, 47, 30)
  call check(error, seed_from_time(Time), 212596634, more="time seed 1903/11/21 13:47:30")
end subroutine test_time_seeds

!> Check the values and reproducibility of the scalar generator.  The expected values are exact: each is an
!! unsigned 32-bit output of MT19937 divided by 2^32-1, verified with NumPy's RandomState (see the module notes).
subroutine test_prng_sequence(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(PRNG) :: test_rng ! Generator
  type(time_type) :: Time ! Model time
  real :: r1, r2 ! Some random numbers [nondim]
  real :: r624, r1000 ! The 624th and 1000th random numbers of a sequence [nondim]
  integer :: n ! The position in the sequence

  call set_calendar_type(JULIAN)
  Time = set_date(1903, 11, 21, 13, 47, 30)

  ! Generate a random number, r1, from the twister seeded with ieor(212596634, 1) = 212596635
  call random_0d_constructor(test_rng, Time, 1)
  r1 = random_01(test_rng)
  call check_real(error, r1, mt_value(204144143.d0), more="first call", thr=0.)

  ! Check that we get a different number, r2, on a second call
  r2 = random_01(test_rng)
  call check_real(error, r2, mt_value(1165180569.d0), more="consecutive test", thr=0.)

  ! The state is updated in blocks of 624 values, in two loops and a final element.  The 624th value comes from
  ! the final element of the first update, and the 1000th from the second loop of the second update.
  r624 = -999. ; r1000 = -999.
  do n = 3, 1000
    r2 = random_01(test_rng)
    if (n == 624) r624 = r2
    if (n == 1000) r1000 = r2
  enddo
  call check_real(error, r624, mt_value(3234741819.d0), more="624th value", thr=0.)
  call check_real(error, r1000, mt_value(579103850.d0), more="1000th value", thr=0.)

  ! Check that we can reproduce r1 by resetting the seed
  call random_0d_constructor(test_rng, Time, 1)
  r2 = random_01(test_rng)
  call check_real(error, r2, r1, more="reproduce test", thr=0.)

  ! A normal random number is the sum of the next 12 values minus 0.5, here values 1 to 12 of the same sequence
  call random_0d_constructor(test_rng, Time, 1)
  r2 = random_norm(test_rng)
  call check_real(error, r2, real(-1.7258230440145876d0), more="first normal value", thr=0.)

  ! Check that we get a different number, r2, with a different seed but same date (seed 212596632)
  call random_0d_constructor(test_rng, Time, 2)
  r2 = random_01(test_rng)
  call check_real(error, r2, mt_value(3073085492.d0), more="different seed test", thr=0.)

  ! Check that we get a different number, r2, for a different date but same seed (seed 201322391)
  Time = set_date(1903, 11, 21, 13, 0, 29)
  call random_0d_constructor(test_rng, Time, 1)
  r2 = random_01(test_rng)
  call check_real(error, r2, mt_value(4108854179.d0), more="different date test", thr=0.)
end subroutine test_prng_sequence

!> Check the seeds that are derived from the grid indices, in the i-halos and on a tile of a decomposed domain.
subroutine test_index_seeds(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(hor_index_type) :: HI ! A fake horizontal index type for the whole domain
  type(hor_index_type) :: HI_tile ! A fake horizontal index type for a tile of a decomposed domain
  integer, parameter :: ni = 6 ! The number of columns in the fake domain
  integer, parameter :: nj = 9 ! The number of rows in the fake domain
  integer :: i, j ! Seeds, then loop indices
  integer :: n_bad ! The number of tile points whose seeds differ from those of the whole domain

  call fake_hor_index(HI, ni, nj, ni+1, nj+1, 0, 0)

  i = seed_from_index(HI, 1, 1)
  call check(error, i, 1, more="seed from index (1,1)")
  j = seed_from_index(HI, ni+1, 1)
  call check(error, j, i, more="seed from index (n+1,1)")
  i = seed_from_index(HI, ni, 1)
  call check(error, i, 6, more="seed from index (n,1)")
  j = seed_from_index(HI, 0, 1)
  call check(error, j, i, more="seed from index (0,1)")
  i = seed_from_index(HI, 1, nj)
  call check(error, i, 49, more="seed from index (1,n)")
  i = seed_from_index(HI, ni, nj)
  call check(error, i, 54, more="seed from index (n,n)")
  ! The seeds of the rows j = 0 and j = nj+1 are not tested (issue #134, see the module notes).

  ! On a tile whose point (i,j) is the point (i+2,j+6) of the whole domain, the seeds depend only on the global
  ! indices.  With ni = 6, an offset of 3 would not detect a sign error in idg_offset.
  call fake_hor_index(HI_tile, ni, nj, 4, 4, 2, 6)
  call check(error, seed_from_index(HI_tile, 1, 1), 39, more="tile seed from index (1,1)")
  n_bad = 0
  do j = HI_tile%jsd, HI_tile%jed ; do i = HI_tile%isd, HI_tile%ied
    if (seed_from_index(HI_tile, i, j) /= seed_from_index(HI, i+2, j+6)) n_bad = n_bad + 1
  enddo ; enddo
  call check(error, n_bad, 0, more="tile seeds, halos included, are those of the whole domain")
end subroutine test_index_seeds

!> Check exact values of the gridded generator, that calling its constructor again restarts the streams, and that
!! its values do not depend on the domain decomposition.  The values are exact, and were verified with NumPy's
!! RandomState (see the module notes).
subroutine test_gridded_values(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(PRNG) :: rng ! Generator for the whole domain
  type(PRNG) :: tile_rng ! Generator for a tile of a decomposed domain
  type(time_type) :: Time ! Model time
  integer, parameter :: ni = 6 ! The number of columns in the fake domain
  integer, parameter :: nj = 9 ! The number of rows in the fake domain
  type(hor_index_type) :: HI ! A fake horizontal index type for the whole domain
  type(hor_index_type) :: HI_tile ! A fake horizontal index type for a tile of a decomposed domain
  real, allocatable :: r_uni(:,:)  ! Uniform random numbers on the whole domain [nondim]
  real, allocatable :: r_norm(:,:) ! Normal random numbers on the whole domain [nondim]
  real, allocatable :: r_tmp(:,:)  ! Random numbers on the whole domain after a restart [nondim]
  real, allocatable :: r_tile(:,:) ! Random numbers on the tile [nondim]

  call set_calendar_type(JULIAN)
  call fake_hor_index(HI, ni, nj, ni+1, nj+1, 0, 0)
  allocate(r_uni(HI%isd:HI%ied,HI%jsd:HI%jed), r_norm(HI%isd:HI%ied,HI%jsd:HI%jed))
  allocate(r_tmp(HI%isd:HI%ied,HI%jsd:HI%jed))

  ! The twister of cell (i,j) is seeded with ieor(ieor(seed_from_time(Time)*9007, 123), seed*7993), where seed is
  ! the index seed i + ni*(j-1) of cell (i,j).
  Time = set_date(1903, 11, 21, 13, 0, 29)
  call random_2d_constructor(rng, HI, Time, 123)
  r_uni(:,:) = -999. ! Use -999. to detect unset values
  call random_2d_01(rng, HI, r_uni)
  call check(error, .not.any(abs(r_uni(:,:)+999.)<=0.), more="2d all values set")
  call check(error, minval(r_uni(:,:)) >= 0., more="2d all values >= 0")
  call check(error, maxval(r_uni(:,:)) <= 1., more="2d all values <= 1")
  call check_real(error, r_uni(1,1), mt_value(1198363249.d0), more="2d uniform value at (1,1)", thr=0.)
  call check_real(error, r_uni(ni,nj), mt_value(2245775187.d0), more="2d uniform value at (6,9)", thr=0.)
  ! The seeds of the halo points follow the periodic global indices in x, so the east and west halos copy the
  ! opposite edges.  The rows j = 0 and j = nj+1 are not tested (issue #134, see the module notes).
  call check_real_array(error, r_uni(0,1:nj), r_uni(ni,1:nj), thr=0.0, more="2d, west halo is the east edge")
  call check_real_array(error, r_uni(ni+1,1:nj), r_uni(1,1:nj), thr=0.0, more="2d, east halo is the west edge")

  ! The normal values use the next 12 values of each stream, values 2 to 13.
  r_norm(:,:) = -999.
  call random_2d_norm(rng, HI, r_norm)
  call check(error, .not.any(abs(r_norm(:,:)+999.)<=0.), more="2d normal all values set")
  call check_real(error, r_norm(1,1), real(0.3921132777799184d0), more="2d normal value at (1,1)", thr=0.)
  call check_real(error, r_norm(ni,nj), real(0.08569452634213831d0), more="2d normal value at (6,9)", thr=0.)

  ! Calling the constructor again restarts every stream, which is needed for reproducibility across restarts.
  call random_2d_constructor(rng, HI, Time, 123)
  call random_2d_01(rng, HI, r_tmp)
  call check_real_array(error, reshape(r_tmp, [size(r_tmp)]), reshape(r_uni, [size(r_uni)]), thr=0., &
                        more="2d uniform values repeat after the constructor is called again")
  call random_2d_norm(rng, HI, r_tmp)
  call check_real_array(error, reshape(r_tmp, [size(r_tmp)]), reshape(r_norm, [size(r_norm)]), thr=0., &
                        more="2d normal values repeat after the constructor is called again")

  ! A tile with a 1-point halo whose point (i,j) is the point (i+2,j+6) of the whole domain gets the same random
  ! numbers at the same global points, halos included, as the whole domain.  The tile's row j = 4 is the row
  ! j = nj+1 of the whole domain, but this compares the two decompositions with each other at the same global
  ! point, and does not depend on what the seed of that row is (issue #134).
  call fake_hor_index(HI_tile, ni, nj, 4, 4, 2, 6)
  allocate(r_tile(HI_tile%isd:HI_tile%ied,HI_tile%jsd:HI_tile%jed))
  call random_2d_constructor(tile_rng, HI_tile, Time, 123)
  call random_2d_01(tile_rng, HI_tile, r_tile)
  call check_real_array(error, reshape(r_tile, [size(r_tile)]), reshape(r_uni(2:6,6:10), [25]), thr=0., &
                        more="2d uniform values on a tile are those of the whole domain")
  call random_2d_norm(tile_rng, HI_tile, r_tile)
  call check_real_array(error, reshape(r_tile, [size(r_tile)]), reshape(r_norm(2:6,6:10), [25]), thr=0., &
                        more="2d normal values on a tile are those of the whole domain")

  deallocate(r_uni, r_norm, r_tmp, r_tile)
end subroutine test_gridded_values

!> Check the statistics of large samples from the scalar and 2d uniform and normal generators.
!!
!! These are statistical rather than exact tests.  They continue the random sequence from one generator in
!! sequence, so they must be kept together and in this order.  Each limit is n_sig = 4 standard errors of its
!! statistic for independent random numbers with the target distribution, so that a legitimate change of the
!! seeds is unlikely to fail here: in a NumPy simulation with ideal random numbers, about 1 in 2000 seeds fails at
!! least one of these 10 checks, while about half failed the earlier limits of about 2 standard errors.  The
!! exact values in the other tests are what detect changes to the generator.
subroutine test_statistics(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(PRNG) :: test_rng ! Generator
  type(time_type) :: Time ! Model time
  real :: r1, r2, r3 ! Some random numbers and re-used work variables [nondim]
  real :: mean, var, ar1, std ! Some statistics [nondim]
  integer, parameter :: n_samples = 800 ! The number of samples from the scalar generators
  integer, parameter :: ni = 6 ! The number of columns in the fake domain
  integer, parameter :: nj = 9 ! The number of rows in the fake domain
  real, parameter :: n_sig = 4. ! The number of standard errors in the limits [nondim]
  ! The standard error of a sample standard deviation s of n values, normalized by the expected standard deviation,
  ! is about sqrt((kurt - 1)/(4 n)), where kurt is the kurtosis of the distribution.  The kurtosis is 9/5 for a
  ! uniform distribution, which gives sqrt(1/(5 n)), and 3 - 1/10 for the sum of 12 uniform numbers, which gives
  ! sqrt(1.9/(4 n)).  The normalized mean and lag-1 autocorrelation have a standard error of 1.
  real, parameter :: se_std_uni = sqrt(1./5.)  ! sqrt(n) times the standard error of a normalized uniform
                                               ! standard deviation [nondim]
  real, parameter :: se_std_norm = sqrt(1.9/4.) ! sqrt(n) times the standard error of a normalized normal
                                                ! standard deviation [nondim]
  integer :: i ! A loop index
  type(hor_index_type) :: HI ! A fake horizontal index type for the whole domain
  real, allocatable :: r2d(:,:) ! Random numbers [nondim]

  call set_calendar_type(JULIAN)
  call fake_hor_index(HI, ni, nj, ni+1, nj+1, 0, 0)

  ! Initialize the generator in the same way as in the last test of the scalar generator
  Time = set_date(1903, 11, 21, 13, 0, 29)
  call random_0d_constructor(test_rng, Time, 1)
  r2 = random_01(test_rng)

  ! Check statistics of large samples for uniform generator
  mean = 0. ; var = 0. ; ar1 = 0. ; r2 = 0.
  do i = 1, n_samples
    r1 = random_01(test_rng) - 0.5
    mean = mean + r1
    var = var + r1**2
    ar1 = ar1 + r1*r2
    r2 = r1 ! Keep copy of last value
  enddo
  mean = mean / real(n_samples) ! Expected mean is 0
  var = var / real(n_samples) ! Expected variance is 1/12
  ar1 = ar1 / real(n_samples-1) ! Lag-1 autocovariance, from n_samples-1 products
  std = sqrt(var) ! Expected std is sqrt(1/12)
  r2 = mean*sqrt(real(12*n_samples)) ! Normalized error in mean
  r3 = std*sqrt(12.) ! Normalized standard deviation
  r1 = ( ar1 * sqrt(real(n_samples-1)) ) / var ! Normalized lag-1 autocorrelation
  call check_real(error, r2, 0., more="n>>1, mean within 4 sigma [uniform]", thr=n_sig)
  call check_real(error, r3, 1., more="n>>1, std ~ 1/sqrt(12) [uniform]", &
                  thr=n_sig*se_std_uni/sqrt(real(n_samples)))
  call check_real(error, r1, 0., more="n>>1, AR1 within 4 sigma [uniform]", thr=n_sig)

  ! Check statistics of large samples for normal generator
  mean = 0. ; var = 0. ; ar1 = 0. ; r2 = 0.
  do i = 1, n_samples
    r1 = random_norm(test_rng)
    mean = mean + r1
    var = var + r1**2
    ar1 = ar1 + r1*r2
    r2 = r1 ! Keep copy of last value for AR calculation
  enddo
  mean = mean / real(n_samples)
  var = var / real(n_samples)
  ar1 = ar1 / real(n_samples-1) ! Lag-1 autocovariance, from n_samples-1 products
  std = sqrt(var)
  r2 = mean*sqrt(real(n_samples)) ! Normalized error in mean
  r3 = std ! Normalized standard deviation
  r1 = ( ar1 * sqrt(real(n_samples-1)) ) / var ! Normalized lag-1 autocorrelation
  call check_real(error, r2, 0., more="n>>1, mean within 4 sigma [norm]", thr=n_sig)
  call check_real(error, r3, 1., more="n>>1, std ~ 1 [norm]", thr=n_sig*se_std_norm/sqrt(real(n_samples)))
  call check_real(error, r1, 0., more="n>>1, AR1 within 4 sigma [norm]", thr=n_sig)

  ! Check 2d random number generator 0..1
  allocate( r2d(HI%isd:HI%ied,HI%jsd:HI%jed) )
  call random_2d_constructor(test_rng, HI, Time, 123)
  call random_2d_01(test_rng, HI, r2d)
  mean = sum( r2d(1:ni,1:nj) - 0.5 )/real(ni*nj)
  var = sum( (r2d(1:ni,1:nj) - 0.5 - mean)**2 )/real(ni*nj)
  std = sqrt(var)
  r2 = mean*sqrt(real(12*ni*nj)) ! Normalized error in mean
  r3 = std*sqrt(12.) ! Normalized standard deviation
  call check_real(error, r2, 0., more="2d, mean within 4 sigma [uniform]", thr=n_sig)
  call check_real(error, r3, 1., more="2d, std ~ 1/sqrt(12) [uniform]", thr=n_sig*se_std_uni/sqrt(real(ni*nj)))

  ! Check 2d normal random number generator
  call random_2d_norm(test_rng, HI, r2d)
  mean = sum( r2d(1:ni,1:nj) )/real(ni*nj)
  var = sum( r2d(1:ni,1:nj)**2 )/real(ni*nj)
  std = sqrt(var)
  r2 = mean*sqrt(real(ni*nj)) ! Normalized error in mean
  r3 = std ! Normalized standard deviation
  call check_real(error, r2, 0., more="2d, mean within 4 sigma [norm]", thr=n_sig)
  call check_real(error, r3, 1., more="2d, std ~ 1 [norm]", thr=n_sig*se_std_norm/sqrt(real(ni*nj)))

  deallocate(r2d)
end subroutine test_statistics

!> The real number that MOM_random returns for the unsigned 32-bit output n of its Mersenne Twister, n/(2^32-1).
!! The division is done in double precision, as in MOM_random, so the result is exact for any default real kind.
real function mt_value(n)
  double precision, intent(in) :: n !< The unsigned 32-bit integer, stored exactly in a double [nondim]

  mt_value = real(n / 4294967295.d0)
end function mt_value

!> Fake a tile of a decomposed domain with a one-point halo starting at index 0 (isd = jsd = 0), so that the
!! seeds depend only on the global indices.
subroutine fake_hor_index(HI, ni, nj, ied, jed, idg_offset, jdg_offset)
  type(hor_index_type), intent(out) :: HI !< The fake horizontal index type
  integer,              intent(in)  :: ni !< The number of columns in the global domain
  integer,              intent(in)  :: nj !< The number of rows in the global domain
  integer,              intent(in)  :: ied !< The upper i-bound of the data domain of the tile
  integer,              intent(in)  :: jed !< The upper j-bound of the data domain of the tile
  integer,              intent(in)  :: idg_offset !< The offset from the local to the global i-index
  integer,              intent(in)  :: jdg_offset !< The offset from the local to the global j-index

  HI%isd = 0
  HI%ied = ied
  HI%jsd = 0
  HI%jed = jed
  HI%niglobal = ni
  HI%njglobal = nj
  HI%idg_offset = idg_offset
  HI%jdg_offset = jdg_offset
end subroutine fake_hor_index

end module MOM_random_tests
