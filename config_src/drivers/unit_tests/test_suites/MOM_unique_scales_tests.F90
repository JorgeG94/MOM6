! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the tools that check the uniqueness of dimensional scaling factors.
!!
!! The messages that check_scaling_uniqueness and non_unique_scales write with MOM_mesg are captured from the
!! standard output unit, where FMS writes them on the root PE, and compared with the expected messages.
module MOM_unique_scales_tests

use MOM_error_handler, only : MOM_set_verbosity, MOM_get_verbosity, is_root_pe
use MOM_unique_scales, only : check_scaling_uniqueness, scales_to_powers, encode_dim_powers, non_unique_scales
use MOM_unique_scales, only : int_array_msg
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, remove_file
use, intrinsic :: iso_fortran_env, only : output_unit

implicit none ; private

public :: collect_tests, collect_known_bug_tests

integer, parameter :: line_len = 256  !< The length of a line of output that is captured
integer, parameter :: max_lines = 50  !< The maximum number of lines of output that are captured
integer, parameter :: msg_len = 96    !< The length of the expected messages
character(len=*), parameter :: capture_file = "MOM_unique_scales_tests_mesg.out" !< Receives the captured output

contains


!> Collect the unique-scaling tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("scales_to_powers exact powers of two", test_powers_exact), &
    new_unittest("scales_to_powers sign and zero", test_powers_sign_zero), &
    new_unittest("scales_to_powers non powers", test_powers_nonexact), &
    new_unittest("scales_to_powers tolerance", test_powers_tolerance), &
    new_unittest("encode_dim_powers simple descriptors", test_encode_simple), &
    new_unittest("encode_dim_powers repeated and unknown", test_encode_repeat_unknown), &
    new_unittest("encode_dim_powers without a marker", test_encode_no_marker), &
    new_unittest("encode_dim_powers after an equals sign", test_encode_equals), &
    new_unittest("non_unique_scales of a unique set", test_unique_set), &
    new_unittest("non_unique_scales of colliding pairs", test_collision_pair), &
    new_unittest("non_unique_scales of three-way collision", test_collision_triple), &
    new_unittest("non_unique_scales with too few scales", test_too_few_scales), &
    new_unittest("non_unique_scales merges equivalent combinations", test_merged_combinations), &
    new_unittest("non_unique_scales saturates", test_cost_saturation), &
    new_unittest("int_array_msg formatting", test_int_array_msg), &
    new_unittest("scales_to_powers over a wide range", test_powers_range), &
    new_unittest("encode_dim_powers unusual descriptors", test_encode_unusual), &
    new_unittest("non_unique_scales with negative powers", test_negative_powers), &
    new_unittest("non_unique_scales sums merged weights", test_merged_weights), &
    new_unittest("check_scaling_uniqueness worked example", test_check_worked_example), &
    new_unittest("check_scaling_uniqueness without messages", test_check_quiet), &
    new_unittest("check_scaling_uniqueness keeps unscaled dimensions", test_check_unscaled), &
    new_unittest("check_scaling_uniqueness at verbosity 4", test_check_verbose) ]
end subroutine collect_tests

!> Collect the tests of the correct behavior of check_scaling_uniqueness where it has the known bug
!! #373 (with only one dimension rescaled, the scales are reported as not unique).
!! These tests fail on purpose until the bug is fixed.
subroutine collect_known_bug_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("check_scaling_uniqueness with fewer than two scales", test_check_one_scale) ]
end subroutine collect_known_bug_tests

!> Exact powers of two are returned as their exponents.
subroutine test_powers_exact(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer :: p(7) ! Powers of two found
  integer :: n ! A loop index
  character(len=3) :: lbl ! Label of the element

  call scales_to_powers([1.0, 2.0, 0.5, 1024.0, 0.25, 2.0**30, 2.0**(-20)], p)
  call check(error, p(1), 0, more='scale 1')
  call check(error, p(2), 1, more='scale 2')
  call check(error, p(3), -1, more='scale 0.5')
  call check(error, p(4), 10, more='scale 1024')
  call check(error, p(5), -2, more='scale 0.25')
  call check(error, p(6), 30, more='scale 2^30')
  call check(error, p(7), -20, more='scale 2^-20')

  ! 2^n for a range of n round-trips.
  do n = -40, 40, 7
    call scales_to_powers([2.0**n], p(1:1))
    write(lbl, '(I3)') n
    call check(error, p(1), n, more='round trip of 2^'//lbl)
  enddo
end subroutine test_powers_exact

!> The sign of a scale is ignored, and a zero scale returns 0.
subroutine test_powers_sign_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer :: p(3) ! Powers of two found

  call scales_to_powers([-8.0, -0.125, 0.0], p)
  call check(error, p(1), 3, more='scale -8')
  call check(error, p(2), -3, more='scale -0.125')
  call check(error, p(3), 0, more='scale 0')
end subroutine test_powers_sign_zero

!> Scales that are not powers of two return 0.
subroutine test_powers_nonexact(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer :: p(5) ! Powers of two found

  call scales_to_powers([3.0, 10.0, 0.1, 1.5, 1.0e3], p)
  call check(error, all(p == 0), .true., more='3, 10, 0.1, 1.5 and 1000 are not powers of 2')
end subroutine test_powers_nonexact

!> A scale within a relative 6.5e-7 of a power of two is accepted, but 7.5e-7 or 1e-3 away is not.  The code
!! tolerance is 1e-6 in the base 2 logarithm, which is a relative difference of 1e-6*log(2) = 6.93e-7 in the scale.
subroutine test_powers_tolerance(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer :: p(8) ! Powers of two found

  call scales_to_powers([4.0*(1.0 + 1.0e-8), 4.0*(1.0 - 1.0e-8), 4.0*(1.0 + 1.0e-3), 0.5*(1.0 - 1.0e-3), &
                         4.0*(1.0 + 6.5e-7), 0.5*(1.0 - 6.5e-7), 4.0*(1.0 + 7.5e-7), 0.5*(1.0 - 7.5e-7)], p)
  call check(error, p(1), 2, more='4*(1+1e-8)')
  call check(error, p(2), 2, more='4*(1-1e-8)')
  call check(error, p(3), 0, more='4*(1+1e-3)')
  call check(error, p(4), 0, more='0.5*(1-1e-3)')
  call check(error, p(5), 2, more='4*(1+6.5e-7)')
  call check(error, p(6), -1, more='0.5*(1-6.5e-7)')
  call check(error, p(7), 0, more='4*(1+7.5e-7)')
  call check(error, p(8), 0, more='0.5*(1-7.5e-7)')
end subroutine test_powers_tolerance

!> Check the parsing of typical MOM6 unit descriptors.
subroutine test_encode_simple(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=2), parameter :: key(4) = [character(len=2) :: "Z", "L", "T", "R"] ! Dimension names
  integer :: dp(4) ! The powers of each dimension in the key

  call encode_dim_powers("[Z T-1 ~> m s-1]", key, dp)
  call check(error, int_array_msg(dp), "1 0 -1 0", more='[Z T-1 ~> m s-1]')
  call encode_dim_powers("[L2 T-2 ~> m2 s-2]", key, dp)
  call check(error, int_array_msg(dp), "0 2 -2 0", more='[L2 T-2 ~> m2 s-2]')
  call encode_dim_powers("[R L2 Z T-2 ~> J m-2]", key, dp)
  call check(error, int_array_msg(dp), "1 2 -2 1", more='[R L2 Z T-2 ~> J m-2]')
  call encode_dim_powers("[R-1 Z3 ~> m3 kg-1]", key, dp)
  call check(error, int_array_msg(dp), "3 0 0 -1", more='[R-1 Z3 ~> m3 kg-1]')
  call encode_dim_powers("[L-12 T10 ~> m-12 s10]", key, dp)
  call check(error, int_array_msg(dp), "0 -12 10 0", more='two-digit exponents')
end subroutine test_encode_simple

!> Repeated dimensions accumulate their powers, and names that are not in the key are ignored.
subroutine test_encode_repeat_unknown(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=2), parameter :: key(3) = [character(len=2) :: "Z", "L", "T"] ! Dimension names
  integer :: dp(3) ! The powers of each dimension in the key

  call encode_dim_powers("[L L2 T-1 ~> m3 s-1]", key, dp)
  call check(error, int_array_msg(dp), "0 3 -1", more='repeated L')
  call encode_dim_powers("[L Q2 H-1 T ~> m]", key, dp)
  call check(error, int_array_msg(dp), "0 1 1", more='unknown names Q and H')
  call encode_dim_powers("[Z L-1 Z-1 ~> m]", key, dp)
  call check(error, int_array_msg(dp), "0 -1 0", more='cancelling powers of Z')
end subroutine test_encode_repeat_unknown

!> A descriptor without "~>" encodes to all zeros, even if it contains key names.
subroutine test_encode_no_marker(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=2), parameter :: key(3) = [character(len=2) :: "Z", "L", "T"] ! Dimension names
  integer :: dp(3) ! The powers of each dimension in the key

  dp(:) = 5
  call encode_dim_powers("[Z L T]", key, dp)
  call check(error, int_array_msg(dp), "0 0 0", more='no ~> in descriptor')
  dp(:) = 5
  call encode_dim_powers("", key, dp)
  call check(error, int_array_msg(dp), "0 0 0", more='empty descriptor')
  dp(:) = 5
  call encode_dim_powers("[ ~> m]", key, dp)
  call check(error, int_array_msg(dp), "0 0 0", more='descriptor with no dimensions')
end subroutine test_encode_no_marker

!> Text before the last "=" within the brackets is not parsed, and the leading bracket is optional.
subroutine test_encode_equals(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=2), parameter :: key(3) = [character(len=2) :: "Z", "L", "T"] ! Dimension names
  integer :: dp(3) ! The powers of each dimension in the key

  call encode_dim_powers("[Z3 = L T-1 ~> m s-1]", key, dp)
  call check(error, int_array_msg(dp), "0 1 -1", more='text before = is skipped')
  call encode_dim_powers("Z2 T-1 ~> m2 s-1", key, dp)
  call check(error, int_array_msg(dp), "2 0 -1", more='no leading bracket')
end subroutine test_encode_equals

!> A set of combinations that all scale differently has no overlap cost.
subroutine test_unique_set(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=8), parameter :: descs(3) = [character(len=8) :: "L", "T", "Z"] ! Descriptions of the combinations
  integer :: list(3,3) ! The powers of Z, L and T in each combination
  integer :: wts(3) ! The weight of each combination

  ! Columns are the combinations: L = (0,1,0), T = (0,0,1), Z = (1,0,0) in the order (Z, L, T).
  list = reshape([0, 1, 0,  0, 0, 1,  1, 0, 0], [3, 3])
  wts = [2, 3, 5]
  ! For scales (Z, L, T) = (1, 2, 4) the net powers are Z: 1, L: 2 and T: 4, which are all different.
  call check(error, non_unique_scales([1, 2, 4], list, descs, wts, silent=.true.), 0, more='scales 1 2 4')
  ! Zero scales for some dimensions are not rescaled, which is fine so long as the others differ.
  call check(error, non_unique_scales([0, 1, 2], list, descs, wts, silent=.true.), 0, more='scales 0 1 2')
end subroutine test_unique_set

!> Two combinations that rescale by the same total power have a cost of the product of their weights.
subroutine test_collision_pair(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=8), parameter :: descs(2) = [character(len=8) :: "L", "T"] ! Descriptions of the combinations
  integer :: list(2,2) ! The powers of L and T in each combination
  integer :: wts(2) ! The weight of each combination

  list = reshape([1, 0,  0, 1], [2, 2])
  wts = [3, 5]
  call check(error, non_unique_scales([1, 1], list, descs, wts, silent=.true.), 15, more='L and T both scale by 2^1')
  call check(error, non_unique_scales([-3, -3], list, descs, wts, silent=.true.), 15, more='L and T both scale by 2^-3')
  call check(error, non_unique_scales([1, 2], list, descs, wts, silent=.true.), 0, more='L and T by 2^1 and 2^2')

  ! The combination "L2" with scale 2^1 gives 2^2, which collides with T at scale 2^2, and the cost is symmetric.
  list = reshape([2, 0,  0, 1], [2, 2])
  call check(error, non_unique_scales([1, 2], list, descs, wts, silent=.true.), 15, more='L2 and T at 2^1 and 2^2')
  wts = [5, 3]
  call check(error, non_unique_scales([1, 2], list, descs, wts, silent=.true.), 15, more='swapped weights')
end subroutine test_collision_pair

!> Three mutually colliding combinations have a cost that is the sum over the three pairs.
subroutine test_collision_triple(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=8), parameter :: descs(3) = [character(len=8) :: "Z", "L", "T"] ! Descriptions of the combinations
  integer :: list(3,3) ! The powers of Z, L and T in each combination
  integer :: wts(3) ! The weight of each combination

  list = reshape([1, 0, 0,  0, 1, 0,  0, 0, 1], [3, 3])
  wts = [2, 3, 5]
  call check(error, non_unique_scales([1, 1, 1], list, descs, wts, silent=.true.), 2*3 + 2*5 + 3*5, &
             more='three-way collision')
  ! With T moved to another power, only the Z-L pair collides.
  call check(error, non_unique_scales([1, 1, 2], list, descs, wts, silent=.true.), 2*3, more='Z-L collision only')
end subroutine test_collision_triple

!> With fewer than two nonzero scales, the routine returns its -9999 sentinel and does not evaluate overlaps.
!! check_scaling_uniqueness takes this sentinel as a nonzero cost, which is #373 (see
!! test_check_one_scale).
subroutine test_too_few_scales(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=8), parameter :: descs(2) = [character(len=8) :: "L", "T"] ! Descriptions of the combinations
  integer :: list(2,2) ! The powers of L and T in each combination
  integer :: wts(2) ! The weight of each combination

  list = reshape([1, 0,  0, 1], [2, 2])
  wts = [3, 5]
  call check(error, non_unique_scales([0, 0], list, descs, wts, silent=.true.), -9999, more='no scaling')
  call check(error, non_unique_scales([2, 0], list, descs, wts, silent=.true.), -9999, more='one scaling')
end subroutine test_too_few_scales

!> Combinations with identical powers, or that differ only in unscaled dimensions, are merged and do
!! not count as collisions.
subroutine test_merged_combinations(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=8), parameter :: descs(3) = [character(len=8) :: "A", "B", "C"] ! Descriptions of the combinations
  integer :: list(3,3) ! The powers of Z, L and T in each combination
  integer :: wts(3) ! The weight of each combination

  wts = [2, 3, 7]
  ! A and B are the same combination, and C differs from them.
  list = reshape([1, 0, 0,  1, 0, 0,  0, 1, 0], [3, 3])
  call check(error, non_unique_scales([1, 2, 0], list, descs, wts, silent=.true.), 0, more='identical combinations')
  ! A and B differ only in the unscaled dimension T (scale 0), so they merge and are not counted against
  ! each other, even though both rescale as 2^1.  C = L rescales as 2^2.
  list = reshape([1, 0, 0,  1, 0, 4,  0, 1, 0], [3, 3])
  call check(error, non_unique_scales([1, 2, 0], list, descs, wts, silent=.true.), 0, more='differ only in unscaled T')
  ! C is the same combination as A, so all three merge.
  list = reshape([1, 0, 0,  1, 0, 4,  1, 0, 0], [3, 3])
  call check(error, non_unique_scales([1, 2, 0], list, descs, wts, silent=.true.), 0, more='all three merge')
  ! With T also scaled by 2^4, combinations that differ in a scaled dimension do not merge.  Here A = Z
  ! rescales as 1, B = Z T as 1 + 4 = 5, and C = Z^5 as 5, so B and C collide with a cost of 3*7.
  list = reshape([1, 0, 0,  1, 0, 1,  5, 0, 0], [3, 3])
  call check(error, non_unique_scales([1, 2, 4], list, descs, wts, silent=.true.), 3*7, more='B and C collide at 5')
end subroutine test_merged_combinations

!> The overlap cost is limited to 99999999.  The limit is applied only after the product of two weights, which
!! overflows for weights above 46340 (two weights of 60000 give -694967296), so the weights here are kept below
!! that.  This is part of #374; MOM6 can not reach it, because all of its weights add up to 3228.
subroutine test_cost_saturation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=8), parameter :: descs(2) = [character(len=8) :: "L", "T"] ! Descriptions of the combinations
  integer :: list(2,2) ! The powers of L and T in each combination
  integer :: wts(2) ! The weight of each combination

  list = reshape([1, 0,  0, 1], [2, 2])
  wts = [10000, 10000]
  call check(error, non_unique_scales([1, 1], list, descs, wts, silent=.true.), 99999999, more='weights 1e4 and 1e4')
  wts = [9999, 10001]
  call check(error, non_unique_scales([1, 1], list, descs, wts, silent=.true.), 99999999, more='product 99999999')
  wts = [9000, 10000]
  call check(error, non_unique_scales([1, 1], list, descs, wts, silent=.true.), 90000000, more='product 9e7')
end subroutine test_cost_saturation

!> Check the formatting of integer arrays as space-separated strings.
subroutine test_int_array_msg(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer :: empty(0) ! An empty array

  call check(error, trim(int_array_msg([1, -2, 30])), "1 -2 30", more='[1 -2 30]')
  call check(error, trim(int_array_msg([7])), "7", more='single element')
  call check(error, trim(int_array_msg([0, 0, 0, 0])), "0 0 0 0", more='zeros')
  call check(error, trim(int_array_msg([-2147483647, 2147483647])), "-2147483647 2147483647", more='extreme values')
  ! The result is padded to 16 characters per element.
  call check(error, len(int_array_msg([1, 2, 3])), 48, more='length of result for three elements')
  call check(error, len(int_array_msg(empty)), 0, more='length of result for no elements')
end subroutine test_int_array_msg

!> Powers of two far beyond those that MOM6 uses (up to 2^40) are found, up to 2^1000 and down to 2^-1000.
subroutine test_powers_range(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer :: p(2) ! Powers of two found
  integer :: n ! A loop index
  character(len=5) :: lbl ! Label of the power

  do n = -1000, 1000, 40
    call scales_to_powers([2.0**n, -(2.0**n)], p)
    write(lbl, '(I5)') n
    call check(error, p(1), n, more='round trip of 2^'//adjustl(lbl))
    call check(error, p(2), n, more='round trip of -2^'//adjustl(lbl))
  enddo
end subroutine test_powers_range

!> Descriptors with text before the bracket, several equals signs or spaces, names that only start like a name
!! in the key, and exponents that are not integers.
subroutine test_encode_unusual(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=2), parameter :: key(3) = [character(len=2) :: "Z", "L", "T"] ! Dimension names
  integer :: dp(3) ! The powers of each dimension in the key

  call encode_dim_powers("A velocity Z L [L T-1 ~> m s-1]", key, dp)
  call check(error, int_array_msg(dp), "0 1 -1", more='text before the bracket is skipped')
  call encode_dim_powers("A speed Z = L [Z2 = L T-1 ~> m s-1]", key, dp)
  call check(error, int_array_msg(dp), "0 1 -1", more='text before the bracket and before = is skipped')
  call encode_dim_powers("[Z = L2 = T ~> s]", key, dp)
  call check(error, int_array_msg(dp), "0 0 1", more='only the text after the last = is parsed')
  call encode_dim_powers("[  Z    L2   T-1  ~> m3 s-1]", key, dp)
  call check(error, int_array_msg(dp), "1 2 -1", more='several spaces')
  call encode_dim_powers("[Zeta L Tz2 ~> m]", key, dp)
  call check(error, int_array_msg(dp), "0 1 0", more='names that start like Z and T are not Z or T')
  call encode_dim_powers("[L1.5 T ~> m1.5 s]", key, dp)
  call check(error, int_array_msg(dp), "0 0 1", more='L1.5 is ignored')
end subroutine test_encode_unusual

!> Combinations with negative powers: with scales L = 3 and T = -3, both L T-1 and L2 rescale as 2^6 and collide,
!! while L (2^3) and T (2^-3) do not.
subroutine test_negative_powers(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=8), parameter :: descs(4) = [character(len=8) :: "L T-1", "L2", "L", "T"] ! The combinations
  integer :: list(2,4) ! The powers of L and T in each combination
  integer :: wts(4) ! The weight of each combination

  list = reshape([1, -1,  2, 0,  1, 0,  0, 1], [2, 4])
  wts = [2, 3, 5, 7]
  call check(error, non_unique_scales([3, -3], list, descs, wts, silent=.true.), 2*3, more='L T-1 and L2 collide')
  ! With T = 3 instead, L T-1 rescales as 2^0, and L and T collide.
  call check(error, non_unique_scales([3, 3], list, descs, wts, silent=.true.), 5*7, more='L and T collide')
end subroutine test_negative_powers

!> The weights of merged combinations are added, and the cost uses the sums.  With scales Z = 2 and L = 2 and T
!! unscaled, Z, Z T4 and Z T2 merge, and they all collide with L, so the cost is (2+3+7)*11 = 132.
subroutine test_merged_weights(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=8), parameter :: descs(4) = [character(len=8) :: "Z", "Z T4", "Z T2", "L"] ! The combinations
  integer :: list(3,4) ! The powers of Z, L and T in each combination

  list = reshape([1, 0, 0,  1, 0, 4,  1, 0, 2,  0, 1, 0], [3, 4])
  ! Increasing weights move the sum to the later combination.
  call check(error, non_unique_scales([2, 2, 0], list, descs, [2, 3, 7, 11], silent=.true.), (2+3+7)*11, &
             more='weights 2, 3, 7 and 11')
  ! Decreasing weights keep the sum in the first combination.
  call check(error, non_unique_scales([2, 2, 0], list, descs, [7, 3, 2, 11], silent=.true.), (7+3+2)*11, &
             more='weights 7, 3, 2 and 11')
  ! With T also scaled, only Z collides with L.
  call check(error, non_unique_scales([2, 2, 1], list, descs, [2, 3, 7, 11], silent=.true.), 2*11, &
             more='T scaled by 2^1')
end subroutine test_merged_weights

!> The example of three dimensions Z, L and T with weights 2, 3 and 5, all scaled by 2^1.  The cost is
!! 2*3 + 2*5 + 3*5 = 31.  Searching powers from -4 to 4, the first iteration changes T, which leaves only the Z-L
!! collision (cost 6, while changing Z leaves 15 and changing L leaves 10), to 2, the smallest change.  The
!! second iteration then changes Z to -1 (Z = 2 would collide with T, and Z = -1 is the first of the powers that
!! change Z by 2 and remove the last collision, which L = -1 or 3 would also do).
subroutine test_check_worked_example(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=2), parameter :: key(3) = [character(len=2) :: "Z", "L", "T"] ! Dimension names
  character(len=8), parameter :: descs(3) = [character(len=8) :: "[Z ~> m]", "[L ~> m]", "[T ~> s]"] ! Units

  call check_messages(error, "worked example", 3, descs, [2, 3, 5], key, [1, 1, 1], &
         [character(len=msg_len) :: "TEST: The dimensional scaling factors are not unique.", &
          "TEST: Suggested improved scales: Z_RESCALE_POWER = -1 T_RESCALE_POWER = 2", &
          "TEST: Scaling overlaps reduced from 31 with original scales to 0 with suggested scales."], max_powers=4)
  ! Without max_powers, or with it 0, there is no search.
  call check_messages(error, "no max_powers", 3, descs, [2, 3, 5], key, [1, 1, 1], &
         [character(len=msg_len) :: "TEST: The dimensional scaling factors are not unique."])
  call check_messages(error, "max_powers = 0", 3, descs, [2, 3, 5], key, [1, 1, 1], &
         [character(len=msg_len) :: "TEST: The dimensional scaling factors are not unique."], max_powers=0)
  ! With the weights reversed, the first iteration changes Z to 2 (leaving the L-T collision, cost 6), and the
  ! second changes L to -1.
  call check_messages(error, "reversed weights", 3, descs, [5, 3, 2], key, [1, 1, 1], &
         [character(len=msg_len) :: "TEST: The dimensional scaling factors are not unique.", &
          "TEST: Suggested improved scales: Z_RESCALE_POWER = 2 L_RESCALE_POWER = -1", &
          "TEST: Scaling overlaps reduced from 31 with original scales to 0 with suggested scales."], max_powers=4)
end subroutine test_check_worked_example

!> Nothing is written below verbosity 3, or if the scales are unique.
subroutine test_check_quiet(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=2), parameter :: key(3) = [character(len=2) :: "Z", "L", "T"] ! Dimension names
  character(len=8), parameter :: descs(3) = [character(len=8) :: "[Z ~> m]", "[L ~> m]", "[T ~> s]"] ! Units

  call check_messages(error, "verbosity 2", 2, descs, [2, 3, 5], key, [1, 1, 1], &
                      [character(len=msg_len) ::], max_powers=4)
  call check_messages(error, "unique scales", 3, descs, [2, 3, 5], key, [1, 2, 3], &
                      [character(len=msg_len) ::], max_powers=4)
  call check_messages(error, "unique scales at verbosity 4", 4, descs, [2, 3, 5], key, [1, 2, 3], &
                      [character(len=msg_len) ::], max_powers=4)
end subroutine test_check_quiet

!> Dimensions that are not rescaled are not given a scale in the suggestion, and they do not distinguish
!! combinations.
subroutine test_check_unscaled(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=2), parameter :: key(3) = [character(len=2) :: "Z", "L", "T"] ! Dimension names
  character(len=8), parameter :: descs(3) = [character(len=8) :: "[Z ~> m]", "[L ~> m]", "[T ~> s]"] ! Units
  character(len=12), parameter :: descs2(2) = [character(len=12) :: "[Z L ~> m2]", "[T ~> s]"] ! Units

  ! Z and L collide (cost 2*3), and the first change that separates them is Z = 2 (Z = -1 and L = -1 would
  ! change the power by 2).  T is not rescaled, so it is not suggested.
  call check_messages(error, "T unscaled", 3, descs, [2, 3, 5], key, [1, 1, 0], &
         [character(len=msg_len) :: "TEST: The dimensional scaling factors are not unique.", &
          "TEST: Suggested improved scales: Z_RESCALE_POWER = 2", &
          "TEST: Scaling overlaps reduced from 6 with original scales to 0 with suggested scales."], max_powers=4)
  ! Z L and T collide (cost 2*3) through L and T, as Z is not rescaled, and only L = 2 or T = 2 can separate
  ! them; L comes first in the key.
  call check_messages(error, "Z unscaled", 3, descs2, [2, 3], key, [0, 1, 1], &
         [character(len=msg_len) :: "TEST: The dimensional scaling factors are not unique.", &
          "TEST: Suggested improved scales: L_RESCALE_POWER = 2", &
          "TEST: Scaling overlaps reduced from 6 with original scales to 0 with suggested scales."], max_powers=4)
end subroutine test_check_unscaled

!> At verbosity 4 and above, the pairs of combinations that collide are also written, both with the original
!! scales and with the suggested ones.
subroutine test_check_verbose(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=2), parameter :: key(3) = [character(len=2) :: "Z", "L", "T"] ! Dimension names
  character(len=8), parameter :: descs(3) = [character(len=8) :: "[Z ~> m]", "[L ~> m]", "[T ~> s]"] ! Units
  character(len=8), parameter :: descs2(2) = [character(len=8) :: "[L ~> m]", "[T ~> s]"] ! Units
  character(len=msg_len), parameter :: LZ = "The factors [L ~> m] and [Z ~> m] both scale to 1 for the given powers."
  character(len=msg_len), parameter :: TZ = "The factors [T ~> s] and [Z ~> m] both scale to 1 for the given powers."
  character(len=msg_len), parameter :: TL = "The factors [T ~> s] and [L ~> m] both scale to 1 for the given powers."
  character(len=msg_len), parameter :: not_unique = "TEST: The dimensional scaling factors are not unique."
  character(len=line_len) :: lines(max_lines) ! The captured messages
  character(len=line_len) :: stdout_name ! The file that the standard output unit was connected to
  integer :: n_lines ! The number of captured messages
  integer :: cost ! The cost returned by non_unique_scales
  integer :: n_root ! 1 on the root PE, where the messages are written, or 0

  n_root = 0 ; if (is_root_pe()) n_root = 1

  call check_messages(error, "two combinations", 4, descs2, [3, 5], key, [1, 1, 1], [TL, not_unique])
  call check_messages(error, "worked example at verbosity 4", 4, descs, [2, 3, 5], key, [1, 1, 1], &
         [LZ, TZ, TL, not_unique, &
          "TEST: Suggested improved scales: Z_RESCALE_POWER = -1 T_RESCALE_POWER = 2                     ", &
          "TEST: Scaling overlaps reduced from 31 with original scales to 0 with suggested scales.         "], &
         max_powers=4)

  ! With powers from -1 to 1, the best is T = -1, which leaves the Z-L collision with a cost of 6.  The collision
  ! that remains is written before the suggestion, which is #374, so the order of these messages
  ! is not tested.
  call capture_messages(4, descs, [2, 3, 5], key, [1, 1, 1], lines, n_lines, max_powers=1)
  call check(error, n_lines, 7*n_root, more='remaining collision: number of messages')
  call check(error, count(lines(1:n_lines) == LZ), 2*n_root, more='remaining collision: Z-L written twice')
  call check(error, count(lines(1:n_lines) == TZ), n_root, more='remaining collision: Z-T written once')
  call check(error, count(lines(1:n_lines) == TL), n_root, more='remaining collision: L-T written once')
  call check(error, count(lines(1:n_lines) == not_unique), n_root, more='remaining collision: not unique')
  call check(error, count(lines(1:n_lines) == "TEST: Suggested improved scales: T_RESCALE_POWER = -1"), n_root, &
             more='remaining collision: suggestion')
  call check(error, count(lines(1:n_lines) == &
                    "TEST: Scaling overlaps reduced from 31 with original scales to 6 with suggested scales."), &
             n_root, more='remaining collision: reduction')

  ! non_unique_scales writes the collisions unless silent is true.
  call capture_start(stdout_name)
  cost = non_unique_scales([1, 1], reshape([1, 0,  0, 1], [2, 2]), descs2, [3, 5])
  call capture_end(stdout_name, lines, n_lines)
  call check(error, cost, 15, more='non_unique_scales without silent')
  call check(error, n_lines, n_root, more='non_unique_scales without silent: number of messages')
  if (n_lines >= 1) call check(error, trim(lines(1)), trim(TL), more='non_unique_scales without silent')
  call capture_start(stdout_name)
  cost = non_unique_scales([1, 1], reshape([1, 0,  0, 1], [2, 2]), descs2, [3, 5], silent=.false.)
  call capture_end(stdout_name, lines, n_lines)
  call check(error, n_lines, n_root, more='non_unique_scales with silent=.false.: number of messages')
  call capture_start(stdout_name)
  cost = non_unique_scales([1, 1], reshape([1, 0,  0, 1], [2, 2]), descs2, [3, 5], silent=.true.)
  call capture_end(stdout_name, lines, n_lines)
  call check(error, n_lines, 0, more='non_unique_scales with silent=.true.: number of messages')

  ! Combinations that are merged into another are not written: with scales Z = 2, L = 2 and T unscaled, Z, Z T4
  ! and Z T2 are merged into Z T2, which has the largest weight, and only its collision with L is written.
  call capture_start(stdout_name)
  cost = non_unique_scales([2, 2, 0], reshape([1, 0, 0,  1, 0, 4,  1, 0, 2,  0, 1, 0], [3, 4]), &
                           [character(len=8) :: "Z", "Z T4", "Z T2", "L"], [2, 3, 7, 11], silent=.false.)
  call capture_end(stdout_name, lines, n_lines)
  call check(error, n_lines, n_root, more='merged combinations: number of messages')
  if (n_lines >= 1) call check(error, trim(lines(1)), "The factors L and Z T2 both scale to 2 for the given powers.", &
                               more='merged combinations')
end subroutine test_check_verbose

!> With only one dimension rescaled, combinations that differ in that dimension scale differently, and those that
!! do not are merged, so the scales are unique and nothing should be written.  Instead non_unique_scales returns
!! -9999, which check_scaling_uniqueness takes as a nonzero cost, and it writes that the scales are not unique,
!! with no suggestion.  This is #373, and this test fails on purpose until it is fixed.
subroutine test_check_one_scale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=2), parameter :: key(3) = [character(len=2) :: "Z", "L", "T"] ! Dimension names
  character(len=12), parameter :: descs(4) = &
      [character(len=12) :: "[Z ~> m]", "[L ~> m]", "[T ~> s]", "[L T-1 ~> m]"] ! Units

  call check_messages(error, "only T rescaled #373", 3, descs, [2, 3, 5, 7], key, [0, 0, 11], &
                      [character(len=msg_len) ::], max_powers=4)
  call check_messages(error, "only L rescaled #373", 3, descs, [2, 3, 5, 7], key, [0, 3, 0], &
                      [character(len=msg_len) ::])
end subroutine test_check_one_scale

!> Run check_scaling_uniqueness with the component "TEST" at a verbosity level, and check that it writes exactly
!! the expected messages, in order.
subroutine check_messages(error, label, verbosity, descs, weights, key, scales, expected, max_powers)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*),  intent(in) :: label      !< A label for the case
  integer,           intent(in) :: verbosity  !< The verbosity level to use
  character(len=*),  intent(in) :: descs(:)   !< The descriptions for each combination of units
  integer,           intent(in) :: weights(:) !< The weights for each combination
  character(len=*),  intent(in) :: key(:)     !< The key for the unit scaling
  integer,           intent(in) :: scales(:)  !< The powers of 2 that give the scaling for each unit in key
  character(len=*),  intent(in) :: expected(:) !< The expected messages, without the "NOTE: " from FMS
  integer, optional, intent(in) :: max_powers !< The maximum range of powers of 2 to search
  character(len=line_len) :: lines(max_lines) ! The captured messages
  integer :: n_lines ! The number of captured messages
  integer :: n_expected ! The number of messages expected on this PE
  integer :: n ! A message index
  character(len=3) :: num ! The number of a message

  call capture_messages(verbosity, descs, weights, key, scales, lines, n_lines, max_powers)
  ! Only the root PE writes the messages.
  n_expected = size(expected) ; if (.not.is_root_pe()) n_expected = 0
  if (n_lines > n_expected) then
    call check(error, n_lines, n_expected, more=label//': the number of messages, with the first extra one "'//&
               trim(lines(n_expected+1))//'"')
  else
    call check(error, n_lines, n_expected, more=label//': the number of messages')
  endif
  do n=1,min(n_lines, n_expected)
    write(num, '(I3)') n
    call check(error, trim(lines(n)), trim(expected(n)), more=label//': message '//adjustl(num))
  enddo
end subroutine check_messages

!> Run check_scaling_uniqueness with the component "TEST" at a verbosity level, and return the messages that it
!! writes.  The verbosity is restored afterwards.
subroutine capture_messages(verbosity, descs, weights, key, scales, lines, n_lines, max_powers)
  integer,           intent(in) :: verbosity  !< The verbosity level to use
  character(len=*),  intent(in) :: descs(:)   !< The descriptions for each combination of units
  integer,           intent(in) :: weights(:) !< The weights for each combination
  character(len=*),  intent(in) :: key(:)     !< The key for the unit scaling
  integer,           intent(in) :: scales(:)  !< The powers of 2 that give the scaling for each unit in key
  character(len=line_len), intent(out) :: lines(max_lines) !< The messages that were written
  integer,           intent(out) :: n_lines   !< The number of messages
  integer, optional, intent(in) :: max_powers !< The maximum range of powers of 2 to search
  character(len=line_len) :: stdout_name ! The file that the standard output unit was connected to
  integer :: old_verbosity ! The verbosity before this call

  old_verbosity = MOM_get_verbosity()
  call MOM_set_verbosity(verbosity, may_reset=.true.)
  call capture_start(stdout_name)
  call check_scaling_uniqueness("TEST", descs, weights, key, scales, max_powers)
  call capture_end(stdout_name, lines, n_lines)
  call MOM_set_verbosity(old_verbosity, may_reset=.true.)
end subroutine capture_messages

!> Send the output of the standard output unit, where FMS writes the messages of MOM_mesg on the root PE, to a file.
!! This is capture_start of MOM_forcing_type_tests for the standard output unit.  When the unit is reconnected
!! (in capture_end) to a regular file that the standard error also writes to, as with "> file 2>&1" without
!! mpirun, later output to the standard error can overwrite part of the output; with mpirun, as in .testing,
!! the output goes through pipes and is complete.
subroutine capture_start(stdout_name)
  character(len=*), intent(out) :: stdout_name !< The file that the standard output unit was connected to, if any
  logical :: named ! True if the unit has a name that it can be reopened by

  stdout_name = ''
  inquire(unit=output_unit, named=named)
  if (named) inquire(unit=output_unit, name=stdout_name)
  close(output_unit)
  call remove_file(capture_file)
  open(unit=output_unit, file=capture_file, status='replace', action='write')
end subroutine capture_start

!> Reconnect the standard output unit and read back the messages that were written to the file, which is deleted.
!! Blank lines are skipped, and the "NOTE: " (or "NOTE from PE n: ") that FMS writes before each message is removed.
subroutine capture_end(stdout_name, lines, n_lines)
  character(len=*),        intent(inout) :: stdout_name !< The file that the standard output unit was connected to
  character(len=line_len), intent(out)   :: lines(max_lines) !< The messages
  integer,                 intent(out)   :: n_lines     !< The number of messages
  character(len=line_len) :: line ! A line of output
  integer :: unit, ios, i
  logical :: there ! True if the file that the unit was connected to exists

  close(output_unit)
  ! The unit is reconnected to the file that it was connected to, and it appends to it so that output that was
  ! redirected to a log is not overwritten.  The preconnected unit can have a name that is not a file, like 'stdout'
  ! with gfortran when the unit is not a terminal.
  there = .false.
  if (len_trim(stdout_name) > 0) inquire(file=trim(stdout_name), exist=there)
  if (.not.there) stdout_name = '/dev/stdout'
  ! A pipe or a terminal can not be positioned, so it is opened without a position if appending fails.
  open(unit=output_unit, file=trim(stdout_name), status='old', action='write', position='append', iostat=ios)
  if (ios /= 0) open(unit=output_unit, file=trim(stdout_name), status='old', action='write')
  lines(:) = '' ; n_lines = 0
  open(newunit=unit, file=capture_file, status='old', action='read')
  do
    read(unit, '(a)', iostat=ios) line
    if (ios /= 0) exit
    if (len_trim(line) == 0) cycle
    if (line(1:4) == 'NOTE') then
      i = index(line, ': ')
      if (i > 0) line = line(i+2:)
    endif
    n_lines = min(n_lines + 1, max_lines)
    lines(n_lines) = line
  enddo
  close(unit, status='delete')
end subroutine capture_end

end module MOM_unique_scales_tests
