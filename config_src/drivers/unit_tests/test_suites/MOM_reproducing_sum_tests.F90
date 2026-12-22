! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the reproducing sums in MOM_coms.
!!
!! The tests share a distributed domain, which is set up (along with FMS and MPI) by
!! reproducing_sum_tests_init() and torn down by reproducing_sum_tests_end(), both of which must be
!! called by the driver program, before and after the tests are run respectively.
!!
!! Apart from the comparison with the standard sum, every check is exact.  The sums of integers, which
!! may be scaled by a power of two, have exact answers, but so does a plain sum of them in any order, so
!! these checks can not tell a reproducing sum from a plain one.  The order-sensitive checks are those of
!! the reordered random numbers and of the values of both signs that span 40 powers of two, which a plain
!! sum in another order or with another decomposition would change.  The sums of arrays that are larger
!! than one block of the overflow-checked sum are done on each PE alone.  The independence from the
!! decomposition is only tested when the driver runs on more than one PE.
module MOM_reproducing_sum_tests

use MOM_coms, only : PE_here, root_PE, num_PEs, reproducing_sum, reproducing_sum_EFP
use MOM_coms, only : EFP_type, EFP_real_diff, real_to_EFP
use MOM_domains, only : MOM_domain_type, create_MOM_domain, MOM_infra_init, MOM_infra_end
use MOM_domains, only : MOM_define_layout
use MOM_error_handler, only : MOM_set_verbosity
use MOM_hor_index, only : hor_index_type, hor_index_init
use testdrive, only : error_type, new_unittest, unittest_type, to_string
use MOM_testdrive_utils, only : check, check_real, set_failure_hook

implicit none ; private

public :: collect_tests, reproducing_sum_tests_init, reproducing_sum_tests_end

integer, parameter :: n_global(2) = (/200, 300/) !< Global i-, j- dimensions of domain (h-points)
integer, parameter :: n_repeat = 100 !< Number of times to repeat the reordering and summing

type(MOM_domain_type), pointer :: Domain => NULL() !< Ocean model domain shared by the tests
type(hor_index_type) :: HI !< A hor_index_type for array extents, shared by the tests

contains

!> Collect the reproducing sum tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("standard vs reproducing sum", test_standard_vs_reproducing), &
    new_unittest("fast vs reproducing sum", test_fast_vs_reproducing), &
    new_unittest("exact sum of integers", test_exact_integer_sum), &
    new_unittest("reordered integers", test_reordered_integers), &
    new_unittest("reordered random numbers", test_reordered_random), &
    new_unittest("arrays of more than one block", test_block_partitioning), &
    new_unittest("integers scaled by powers of two", test_scaled_integers), &
    new_unittest("independence from the decomposition", test_decomposition_independence) ]
end subroutine collect_tests

!> Initialize FMS and MPI and create the domain used by the tests.
subroutine reproducing_sum_tests_init()
  integer :: io_unit ! i/o unit for creating input.nml (sigh)
  integer :: layout(2) ! PE count in i-, j- directions

  ! FMS requires the file "input.nml" to exist ...
  open(newunit=io_unit, file="input.nml", status="replace", action="write")
  close(io_unit) ! ... but an empty input.nml is sufficient

  call MOM_infra_init()
  call MOM_set_verbosity(2)

  ! Setup distributed domain
  call MOM_define_layout(n_global, num_PEs(), layout)
  call create_MOM_domain(Domain, n_global, (/2,2/), (/.false.,.false./), .false., layout)
  call hor_index_init(Domain, HI)

  ! If a test fails, input.nml is removed and MPI and FMS are stopped before the program stops.
  call set_failure_hook(reproducing_sum_tests_end)
end subroutine reproducing_sum_tests_init

!> Remove the "input.nml" file created to boot FMS and shut down the infrastructure.
subroutine reproducing_sum_tests_end()
  integer :: io_unit ! i/o unit for deleting input.nml

  if (PE_here() == root_PE()) then ! Can only delete the file once (i.e. on root PE)
    open(newunit=io_unit, file="input.nml", status="replace", action="write")
    close(io_unit, status="delete") ! we could leave this in place but that would be untidy
  endif

  call MOM_infra_end()
end subroutine reproducing_sum_tests_end

!> Check that the standard and reproducing sums differ only by round off, if at all.
subroutine test_standard_vs_reproducing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, allocatable :: array(:,:) ! An array with values to sum over [A]
  real :: tot_std, tot_R ! Sums via different methods [A]
  real :: likely_error ! Likely round off error from a random walk of round off errors [A]

  call make_topography(array)
  tot_std = reproducing_sum(array, HI%isc, HI%iec, HI%jsc, HI%jec, reproducing=.false.)
  tot_R = reproducing_sum(array, HI%isc, HI%iec, HI%jsc, HI%jec)
  ! The reproducing sum is exact to far below the round off error of the standard sum.  likely_error is
  ! only a statistical estimate of that round off error, but the data are fixed: the difference is 0.14 of
  ! it on 1 PE and at most 0.17 of it on 2 to 16 PEs, so a factor of 10 leaves a wide margin.  The strict
  ! bound, the sum of the largest round off error of each addition, is 140 times likely_error and would not
  ! notice a relative error of 1e-12 in the standard sum, which this tolerance does.
  likely_error = abs(tot_R) * epsilon(tot_R) * sqrt( real( n_global(1) * n_global(2) ) )
  call check_real(error, tot_std, tot_R, thr=10.0*likely_error, &
                  more="standard sum "//to_string(tot_std)//" vs reproducing sum "//to_string(tot_R)// &
                       ", difference "//to_string(tot_std - tot_R)//", 10 times the likely error "// &
                       to_string(10.0*likely_error))
end subroutine test_standard_vs_reproducing

!> Check that the fast and checked reproducing sums are identical, unless too many values are summed.
subroutine test_fast_vs_reproducing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, allocatable :: array(:,:) ! An array with values to sum over [A]
  real :: tot_R, tot_fastR ! Sums via different methods [A]

  call make_topography(array)
  tot_R = reproducing_sum(array, HI%isc, HI%iec, HI%jsc, HI%jec)
  tot_fastR = reproducing_sum(array, HI%isc, HI%iec, HI%jsc, HI%jec, overflow_check=.false.)
  call check_real(error, tot_fastR, tot_R, thr=0.0, &
                  more="fast reproducing sum "//to_string(tot_fastR)//" vs reproducing sum "//to_string(tot_R)// &
                       ", difference "//to_string(tot_fastR - tot_R)//", relative "// &
                       to_string((tot_fastR - tot_R) / tot_R))
end subroutine test_fast_vs_reproducing

!> Check that the reproducing sum gives the exact answer for the values 1, 2, ..., N.
!!
!! Every partial sum of these values is an integer below 2**53, so a plain sum in any order is exact too, and
!! this test can not tell the reproducing sum from a plain one.  It is a check of an exact answer.
subroutine test_exact_integer_sum(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, allocatable :: array(:,:) ! An array with values to sum over [A]
  real :: tot_R ! The reproducing sum [A]
  real :: tot_exact ! The analytic sum [A]
  integer :: N ! The total number of points

  allocate( array(HI%isd:HI%ied,HI%jsd:HI%jed), source=0. )
  call fill_with_integers(array)
  N = n_global(1) * n_global(2)
  tot_exact = 0.5 * real(N) * real(N + 1)
  tot_R = reproducing_sum(array, HI%isc, HI%iec, HI%jsc, HI%jec)
  call check_real(error, tot_R, tot_exact, thr=0.0, &
                  more="sum_k=1^N k = "//to_string(tot_R)//" but N(N+1)/2 = "//to_string(tot_exact))
end subroutine test_exact_integer_sum

!> Check that the sum of the values 1, 2, ..., N is unchanged by repeated random reordering.
!!
!! As for test_exact_integer_sum, a plain sum of these values is exact in any order, so this can not tell the
!! two methods apart; the order-sensitive check is test_reordered_random.
subroutine test_reordered_integers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, allocatable :: array(:,:) ! An array with values to sum over [A]
  real :: tot_R ! The reproducing sum [A]
  real :: tot_exact ! The analytic sum [A]
  real :: max_diff ! The largest difference from the analytic sum over all reorderings [A]
  integer :: N ! The total number of points
  integer :: n_rep ! Loop counter

  allocate( array(HI%isd:HI%ied,HI%jsd:HI%jed), source=0. )
  call fill_with_integers(array)
  N = n_global(1) * n_global(2)
  tot_exact = 0.5 * real(N) * real(N + 1)
  max_diff = 0.
  do n_rep = 1, n_repeat
    call randomly_swap_elements(array)
    tot_R = reproducing_sum(array, HI%isc, HI%iec, HI%jsc, HI%jec)
    max_diff = max(max_diff, abs(tot_R - tot_exact))
  enddo
  call check_real(error, max_diff, 0.0, thr=0.0, &
                  more="reordering changed sum by up to "//to_string(max_diff)//" from "//to_string(tot_exact)// &
                       " in "//to_string(n_repeat)//" reorderings")
end subroutine test_reordered_integers

!> Check that the sum of random numbers is unchanged by repeated random reordering.  A plain sum of
!! these values changes with the order, so this test tells a reproducing sum from a plain one.
subroutine test_reordered_random(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, allocatable :: array(:,:) ! An array with values to sum over [A]
  real :: tot_R ! The reproducing sum [A]
  real :: tot_ref ! The reproducing sum before any reordering, used as the true value [A]
  real :: max_diff ! The largest difference from the reference sum over all reorderings [A]
  integer :: n_rep ! Loop counter

  allocate( array(HI%isd:HI%ied,HI%jsd:HI%jed), source=0. )
  call random_number( array ) ! This will also fill the halos but they will be ignored
  tot_ref = reproducing_sum(array, HI%isc, HI%iec, HI%jsc, HI%jec)
  max_diff = 0.
  do n_rep = 1, n_repeat
    call randomly_swap_elements(array)
    tot_R = reproducing_sum(array, HI%isc, HI%iec, HI%jsc, HI%jec)
    max_diff = max(max_diff, abs(tot_R - tot_ref))
  enddo
  call check_real(error, max_diff, 0.0, thr=0.0, &
                  more="reordering changed sum by up to "//to_string(max_diff)//" from "//to_string(tot_ref)// &
                       " in "//to_string(n_repeat)//" reorderings")
end subroutine test_reordered_random

!> Check the overflow-checked sums of arrays with more points than one block can hold, which are split
!! into blocks in i (140000x1) or in j (300x500 and 1x140000).  Each PE sums its own copy of the array.
!! The sum of 1, 2, ..., m is exact.  Each of m values of 1 - 2**-46 fills the lowest bin that it uses, so the
!! sum of more than 2**17 of them overflows that bin unless the blocks are summed separately and carried, and
!! the difference of the sum from m is exactly -m*2**-46.  The values are surrounded by a halo of large
!! values that are not part of the sum.
subroutine test_block_partitioning(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: n_shapes = 3 ! The number of array shapes that are tested
  integer, parameter :: shapes(2,n_shapes) = reshape([140000, 1, 300, 500, 1, 140000], [2, n_shapes])
    ! The i- and j-sizes of the summed part of each array
  real, parameter :: halo_value = 2.0**40 ! The value of the points that are not summed [A]
  real, allocatable :: array(:,:) ! An array with values to sum over and a halo of 1 point [A]
  type(EFP_type) :: EFP_sum ! The sum of the values in extended fixed point form [A]
  real :: tot_R ! The reproducing sum [A]
  real :: diff ! The difference of the sum of the values 1 - 2**-46 from the number of values [A]
  character(len=:), allocatable :: shape_str ! The shape of the summed part of an array, for messages
  integer :: ni, nj, m ! The sizes of the summed part of an array and its number of points
  integer :: err ! The error code returned by the sums
  integer :: i, j, n ! Loop indices

  do n=1,n_shapes
    ni = shapes(1,n) ; nj = shapes(2,n) ; m = ni * nj
    shape_str = to_string(ni)//"x"//to_string(nj)
    allocate( array(ni+2,nj+2), source=halo_value )

    do j=1,nj ; do i=1,ni
      array(i+1,j+1) = real(i + ni*(j-1))
    enddo ; enddo
    tot_R = reproducing_sum(array, isr=2, ier=ni+1, jsr=2, jer=nj+1, only_on_PE=.true., err=err)
    call check(error, err, 0, more="error code of the sum of 1, 2, ..., m on "//shape_str)
    call check_real(error, tot_R, 0.5*real(m)*real(m+1), thr=0.0, &
                    more="sum of 1, 2, ..., m on "//shape_str//" vs m(m+1)/2")

    array(2:ni+1,2:nj+1) = 1.0 - 2.0**(-46)
    EFP_sum = reproducing_sum_EFP(array, isr=2, ier=ni+1, jsr=2, jer=nj+1, only_on_PE=.true., err=err)
    call check(error, err, 0, more="error code of the sum of 1 - 2**-46 on "//shape_str)
    diff = EFP_real_diff(EFP_sum, real_to_EFP(real(m)))
    call check_real(error, diff, -real(m)*2.0**(-46), thr=0.0, &
                    more="sum of 1 - 2**-46 on "//shape_str//" minus m vs -m*2**-46")
    deallocate(array)
  enddo
end subroutine test_block_partitioning

!> Check the checked and fast reproducing sums of the values 1, 2, ..., N scaled by powers of two from 2**-100
!! to 2**100, with both signs.  The sums are exact, and the values reach the signs and every bin of the
!! extended fixed point numbers, from the most significant to the least significant.
subroutine test_scaled_integers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: n_scales = 4 ! The number of scaling factors
  real, parameter :: scales(n_scales) = [2.0**(-100), 2.0**(-20), 2.0**50, 2.0**100] ! The scaling factors [A]
  real, allocatable :: base(:,:) ! The values 1, 2, ..., N [nondim]
  real, allocatable :: array(:,:) ! The scaled values to sum over [A]
  real :: tot_R, tot_fastR ! The checked and fast reproducing sums [A]
  real :: tot_exact ! The analytic sum [A]
  character(len=:), allocatable :: case_str ! A description of the sign and scale, for messages
  integer :: N ! The total number of points
  integer :: n_s, sgn ! The index of the scaling factor and the sign

  allocate( base(HI%isd:HI%ied,HI%jsd:HI%jed), source=0. )
  allocate( array(HI%isd:HI%ied,HI%jsd:HI%jed), source=0. )
  call fill_with_integers(base)
  N = n_global(1) * n_global(2)

  do n_s=1,n_scales ; do sgn=-1,1,2
    case_str = to_string(sgn)//" * "//to_string(scales(n_s))
    array(:,:) = (real(sgn) * scales(n_s)) * base(:,:)
    tot_exact = (real(sgn) * scales(n_s)) * (0.5 * real(N) * real(N + 1))
    tot_R = reproducing_sum(array, HI%isc, HI%iec, HI%jsc, HI%jec)
    tot_fastR = reproducing_sum(array, HI%isc, HI%iec, HI%jsc, HI%jec, overflow_check=.false.)
    call check_real(error, tot_R, tot_exact, thr=0.0, &
                    more="sum of k = 1..N times "//case_str//" vs N(N+1)/2 times the same")
    call check_real(error, tot_fastR, tot_exact, thr=0.0, &
                    more="fast sum of k = 1..N times "//case_str//" vs N(N+1)/2 times the same")
  enddo ; enddo
end subroutine test_scaled_integers

!> Check that the distributed sum of values of both signs that span 40 powers of two equals the sum of the
!! global array of the same values on each PE alone, and that the sum of the global array is unchanged when
!! the order of the array is reversed.  A plain sum of these values depends on the order and the
!! decomposition.  With one PE the first comparison only checks the use of the global indices.
subroutine test_decomposition_independence(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, allocatable :: global(:,:) ! The values at every point of the global domain [A]
  real, allocatable :: array(:,:) ! The values on this PE's part of the domain [A]
  real :: tot_global ! The checked reproducing sum of the global array on this PE alone [A]
  real :: tot_reversed ! The sum of the global array in the reversed order on this PE alone [A]
  real :: tot_fast_global ! The fast reproducing sum of the global array on this PE alone [A]
  real :: tot_R, tot_fastR ! The checked and fast distributed reproducing sums [A]
  integer :: i, j, ig, jg ! Local and global indices

  allocate( global(n_global(1),n_global(2)) )
  do jg=1,n_global(2) ; do ig=1,n_global(1)
    global(ig,jg) = mixed_value(ig, jg)
  enddo ; enddo
  allocate( array(HI%isd:HI%ied,HI%jsd:HI%jed), source=0. )
  do j=HI%jsc,HI%jec ; do i=HI%isc,HI%iec
    array(i,j) = global(i + HI%idg_offset, j + HI%jdg_offset)
  enddo ; enddo

  tot_global = reproducing_sum(global, only_on_PE=.true.)
  tot_reversed = reproducing_sum(global(n_global(1):1:-1,n_global(2):1:-1), only_on_PE=.true.)
  tot_fast_global = reproducing_sum(global, overflow_check=.false., only_on_PE=.true.)
  tot_R = reproducing_sum(array, HI%isc, HI%iec, HI%jsc, HI%jec)
  tot_fastR = reproducing_sum(array, HI%isc, HI%iec, HI%jsc, HI%jec, overflow_check=.false.)

  call check_real(error, tot_reversed, tot_global, thr=0.0, &
                  more="sum of the reversed global array vs the global array, on one PE")
  call check_real(error, tot_fast_global, tot_global, thr=0.0, &
                  more="fast vs checked sum of the global array, on one PE")
  call check_real(error, tot_R, tot_global, thr=0.0, &
                  more="distributed sum on "//to_string(num_PEs())//" PEs vs sum of the global array on one PE")
  call check_real(error, tot_fastR, tot_global, thr=0.0, &
                  more="fast distributed sum on "//to_string(num_PEs())//" PEs vs sum of the global array on one PE")
end subroutine test_decomposition_independence

!> A value of either sign at a global point, with a 21-bit mantissa and an exponent from -20 to 19,
!! so that the values span 40 powers of two [A]
real function mixed_value(ig, jg)
  integer, intent(in) :: ig !< The global i-index, from 1
  integer, intent(in) :: jg !< The global j-index, from 1
  ! Local variables
  integer :: mantissa_bits ! The 20 fractional bits of the mantissa
  integer :: expon ! The power of two of the value
  real :: sgn ! The sign of the value [nondim]

  mantissa_bits = mod(7919*ig + 104729*jg, 2**20)
  expon = mod(ig + 7*jg, 40) - 20
  sgn = 1.0 ; if (mod(3*ig + 5*jg, 7) < 3) sgn = -1.0
  mixed_value = sgn * (1.0 + real(mantissa_bits) * 2.0**(-20)) * 2.0**expon
end function mixed_value

!> Allocate an array on the data domain and fill it with spatial data reminiscent of benchmark topography
subroutine make_topography(array)
  real, allocatable, intent(out) :: array(:,:) !< The values to be summed [A]

  allocate( array(HI%isd:HI%ied,HI%jsd:HI%jed), source=0. )
  call generate_array_of_values(array)
end subroutine make_topography

!> Fill an array with the values 1, 2, ..., Ni*Nj, numbered by global position
subroutine fill_with_integers(array)
  real, intent(inout) :: array(HI%isd:HI%ied,HI%jsd:HI%jed) !< Array of values [A]
  ! Local variables
  integer :: i, j, ig, jg ! Spatial indices

  do j = HI%jsc, HI%jec ; do i = HI%isc, HI%iec
    jg = j + HI%jdg_offset - 1 ! 0 .. Nj-1
    ig = i + HI%idg_offset - 1 ! 0 .. Ni-1
    array(i,j) = 1 + ig + n_global(1) * jg
  enddo ; enddo
end subroutine fill_with_integers

!> Randomly swap elements within the computational domain of an array.
!!
!! The swaps are between points on the same PE, so with more than one PE this does not test the
!! independence of the sum from the decomposition, which test_decomposition_independence does. Any point
!! of the computational domain, including the last row and column, can be chosen.
subroutine randomly_swap_elements(array)
  real, intent(inout) :: array(HI%isd:HI%ied,HI%jsd:HI%jed) !< Array of values to play with [A]
  ! Local variables
  integer :: n_swaps ! Number of swaps to perform
  integer :: i0, j0, i1, j1, iter ! Indices and counter
  real :: r(4) ! Random numbers [nondim]
  real :: v ! Value being swapped [A]

  n_swaps = ( HI%iec - HI%isc + 1 ) * ( HI%jec - HI%jsc + 1 )
  do iter = 1, n_swaps
    do
      call random_number( r ) ! Random numbers 0..1
      i0 = HI%isc + min( int( r(1) * real( HI%iec - HI%isc + 1 ) ), HI%iec - HI%isc )
      j0 = HI%jsc + min( int( r(2) * real( HI%jec - HI%jsc + 1 ) ), HI%jec - HI%jsc )
      i1 = HI%isc + min( int( r(3) * real( HI%iec - HI%isc + 1 ) ), HI%iec - HI%isc )
      j1 = HI%jsc + min( int( r(4) * real( HI%jec - HI%jsc + 1 ) ), HI%jec - HI%jsc )
      if (i0 /= i1 .or. j0 /= j1) exit ! Repeat dice roll if points are the same
    enddo
    v = array(i0,j0)
    array(i0,j0) = array(i1,j1)
    array(i1,j1) = v
  enddo
end subroutine randomly_swap_elements

!> Generate some "spatial" data, reminiscent of benchmark topography
subroutine generate_array_of_values(D)
  real, intent(out) :: D(HI%isd:HI%ied,HI%jsd:HI%jed) !< Ocean bottom depth [m]
  ! Local variables
  real :: PI ! 3.1415926... calculated as 4*atan(1) [nondim]
  real :: x ! A fractional position in the x-direction [nondim]
  real :: y ! A fractional position in the y-direction [nondim]
  integer :: i, j ! Loop indices

  PI = 4.0*atan(1.0)

  !  Calculate the depth of the bottom.
  do concurrent( j=HI%jsc:HI%jec, i=HI%isc:HI%iec )
    x = real( i + HI%idg_offset ) / real( n_global(1) )
    y = real( j + HI%jdg_offset ) / real( n_global(2) )
    D(i,j) = -3000.0  * ( y*(1.0 + 0.6*cos(4.0*PI*x)) &
                          + 0.75*exp(-6.0*y) &
                          + 0.05*cos(10.0*PI*x) - 0.7 )
    if (D(i,j) > 3000.0) D(i,j) = 3000.0
    if (D(i,j) < 1.) D(i,j) = 0.
  enddo

end subroutine generate_array_of_values

end module MOM_reproducing_sum_tests
