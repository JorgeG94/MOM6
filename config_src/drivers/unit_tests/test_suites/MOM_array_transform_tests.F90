! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Test the routines of MOM_array_transform independently of model startup: the rotationally
!! symmetric sums, the rotation of arrays, array pairs and vectors by quarter turns, and the
!! allocation of arrays on rotated index maps.
!!
!! The expected results of the rotations are found from an explicit index map, not from other
!! routines of MOM_array_transform.  A rotation by one quarter turn of an m by n array A_in
!! gives the n by m array B with B(i,j) = A_in(j,n+1-i), so that two quarter turns give
!! B(i,j) = A_in(m+1-i,n+1-j) and three give B(i,j) = A_in(m+1-j,i).  The arrays are not square
!! and their elements are all distinct, so that any confusion of the axes or of the elements
!! is detected.
module MOM_array_transform_tests

use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, fail, to_string
use MOM_array_transform, only : rotate_array, rotate_array_pair, rotate_vector
use MOM_array_transform, only : allocate_rotated_array, symmetric_sum

implicit none ; private

public :: collect_tests

integer, parameter :: max_size = 13 !< Maximum array dimension in the symmetric-sum tests
integer, parameter :: ni = 3 !< First dimension of the unrotated arrays in the rotation tests
integer, parameter :: nj = 5 !< Second dimension of the unrotated arrays in the rotation tests,
                             !! which differs from ni so that a confusion of the axes is detected
integer, parameter :: n_turns = 9 !< The number of values of turns that are tested
integer, parameter :: turn_list(n_turns) = [-3, -2, -1, 0, 1, 2, 3, 4, 5]
  !< The numbers of quarter turns that are tested, including some that must be reduced modulo 4
real, parameter :: sentinel = -999.0 !< A value that no rotated array element should have [A]

contains

!> Collect the symmetric-sum and rotation tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("symmetric_sum compared with naive sum", test_sum_accuracy), &
    new_unittest("symmetric_sum 90-degree rotation", test_rotation_90), &
    new_unittest("symmetric_sum 180-degree rotation", test_rotation_180), &
    new_unittest("symmetric_sum 270-degree rotation", test_rotation_270), &
    new_unittest("rotate_array real 2d", test_rotate_array_2d), &
    new_unittest("rotate_array real 3d", test_rotate_array_3d), &
    new_unittest("rotate_array real 4d", test_rotate_array_4d), &
    new_unittest("rotate_array integer", test_rotate_array_integer), &
    new_unittest("rotate_array logical", test_rotate_array_logical), &
    new_unittest("rotate_array compositions", test_rotate_array_composition), &
    new_unittest("rotate_array_pair real 2d", test_rotate_pair_2d), &
    new_unittest("rotate_array_pair real 3d", test_rotate_pair_3d), &
    new_unittest("rotate_array_pair integer", test_rotate_pair_integer), &
    new_unittest("rotate_vector real 2d", test_rotate_vector_2d), &
    new_unittest("rotate_vector real 3d", test_rotate_vector_3d), &
    new_unittest("rotate_vector real 4d", test_rotate_vector_4d), &
    new_unittest("allocate_rotated_array real 2d", test_allocate_rotated_2d), &
    new_unittest("allocate_rotated_array real 3d", test_allocate_rotated_3d), &
    new_unittest("allocate_rotated_array real 4d", test_allocate_rotated_4d), &
    new_unittest("allocate_rotated_array integer", test_allocate_rotated_integer) ]
end subroutine collect_tests

!> Fill an array with inexact values of alternating sign and of magnitudes that vary by up to four
!! orders of magnitude, so that changes in the order of the additions change the rounding of sums.
subroutine fill_array(array)
  real, intent(out) :: array(max_size,max_size) !< Test values [A]
  ! Local variables
  real, parameter :: powers_of_ten(0:4) = [1.0, 10.0, 100.0, 1000.0, 10000.0] ! Magnitude scales [nondim]
  integer :: i, j ! Array indices

  do j = 1, max_size ; do i = 1, max_size
    array(i,j) = (1.0 / (2.0*(j*max_size + i) + 1.0)) * powers_of_ten(modulo(7*i + 3*j, 5))
    if (modulo(i+j, 2) == 0) array(i,j) = -array(i,j)
  enddo ; enddo
end subroutine fill_array

!> Compare every subarray's symmetric sum against a naive sum.
subroutine test_sum_accuracy(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  real :: array(max_size,max_size) ! Test values [A]
  real :: actual, naive, abs_sum, tol ! Sums and their tolerance [A]
  integer :: i, j, n, m ! Array indices and subarray dimensions
  character(len=160) :: message ! Failure context

  call fill_array(array)
  do n = 1, max_size ; do m = 1, max_size
    actual = symmetric_sum(array(1:n,1:m))
    naive = 0.0
    abs_sum = 0.0
    do j = 1, m ; do i = 1, n
      naive = naive + array(i,j)
      abs_sum = abs_sum + abs(array(i,j))
    enddo ; enddo
    ! In any order, the rounding error of a sum of N values is at most (N-1)*epsilon/2 times the sum
    ! of their absolute values, so this bounds the difference between the two sums.  This is far
    ! smaller than any of the values, so that any value that is omitted or added twice is detected.
    tol = real(n*m - 1) * (epsilon(abs_sum) * abs_sum)
    write(message,'(i0," x ",i0," symmetric vs naive sum, sum=",es13.5," diff=",es13.5)') &
        n, m, actual, naive - actual
    call check(error, abs(actual - naive) <= tol, more=trim(message))
  enddo ; enddo
end subroutine test_sum_accuracy

!> Check invariance under a 90-degree rotation.
subroutine test_rotation_90(error)
  type(error_type), allocatable, intent(out) :: error !< Failure, if any

  call check_rotation(error, 1)
end subroutine test_rotation_90

!> Check invariance under a 180-degree rotation.
subroutine test_rotation_180(error)
  type(error_type), allocatable, intent(out) :: error !< Failure, if any

  call check_rotation(error, 2)
end subroutine test_rotation_180

!> Check invariance under a 270-degree rotation.
subroutine test_rotation_270(error)
  type(error_type), allocatable, intent(out) :: error !< Failure, if any

  call check_rotation(error, 3)
end subroutine test_rotation_270

!> Compare every subarray's symmetric sum with its rotated counterpart.
subroutine check_rotation(error, turns)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer, intent(in) :: turns !< Number of quarter turns
  ! Local variables
  real :: array(max_size,max_size), rotated(max_size,max_size) ! Test values [A]
  real :: actual, rotated_sum ! Original and rotated sums [A]
  integer :: n, m ! Subarray dimensions
  character(len=160) :: message ! Failure context

  if ((turns < 1) .or. (turns > 3)) then
    call fail(error, "Invalid number of quarter turns")
    return
  endif

  call fill_array(array)
  call rotate_array(array, turns, rotated)
  do n = 1, max_size ; do m = 1, max_size
    actual = symmetric_sum(array(1:n,1:m))
    select case (turns)
      case (1)
        rotated_sum = symmetric_sum(rotated(max_size+1-m:max_size,1:n))
      case (2)
        rotated_sum = symmetric_sum(rotated(max_size+1-n:max_size,max_size+1-m:max_size))
      case default ! turns == 3
        rotated_sum = symmetric_sum(rotated(1:m,max_size+1-n:max_size))
    end select
    write(message,'(i0," x ",i0," with ",i0," degree rotation, sum=",es13.5," diff=",es13.5)') &
        n, m, 90*turns, actual, rotated_sum - actual
    call check(error, actual == rotated_sum, more=trim(message))
  enddo ; enddo
end subroutine check_rotation

!> Find the indices of the element of an unrotated m by n array that a rotation by a number of
!! quarter turns moves to element (i,j) of the rotated array.
subroutine source_index(turns, m, n, i, j, i_src, j_src)
  integer, intent(in)  :: turns !< Number of quarter turns, which may be negative or above 3
  integer, intent(in)  :: m     !< First dimension of the unrotated array
  integer, intent(in)  :: n     !< Second dimension of the unrotated array
  integer, intent(in)  :: i     !< First index in the rotated array
  integer, intent(in)  :: j     !< Second index in the rotated array
  integer, intent(out) :: i_src !< First index in the unrotated array
  integer, intent(out) :: j_src !< Second index in the unrotated array

  select case (modulo(turns, 4))
    case (0)
      i_src = i ; j_src = j
    case (1)
      i_src = j ; j_src = n + 1 - i
    case (2)
      i_src = m + 1 - i ; j_src = n + 1 - j
    case default ! Three quarter turns
      i_src = m + 1 - j ; j_src = i
  end select
end subroutine source_index

!> Return the shape of an m by n array after a number of quarter turns.
function rotated_shape(m, n, turns) result(sz)
  integer, intent(in) :: m     !< First dimension of the unrotated array
  integer, intent(in) :: n     !< Second dimension of the unrotated array
  integer, intent(in) :: turns !< Number of quarter turns
  integer :: sz(2) !< The dimensions of the rotated array

  if (modulo(turns, 2) == 0) then
    sz(:) = [m, n]
  else
    sz(:) = [n, m]
  endif
end function rotated_shape

!> Return a description of a routine and number of quarter turns for failure messages.
function case_label(routine, turns) result(label)
  character(len=*), intent(in) :: routine !< The name of the routine being tested
  integer,          intent(in) :: turns   !< Number of quarter turns
  character(len=:), allocatable :: label  !< The description

  label = routine//" turns="//to_string(turns)
end function case_label

!> Return a description of an element of a rotated array for failure messages.
function element_label(label, i, j) result(desc)
  character(len=*), intent(in) :: label  !< A description of the routine, turns and array
  integer,          intent(in) :: i      !< First index of the element
  integer,          intent(in) :: j      !< Second index of the element
  character(len=:), allocatable :: desc  !< The description

  desc = label//" element ("//to_string(i)//","//to_string(j)//")"
end function element_label

!> Fill a 2d array with distinct values, offset + 10 i + j, from which an element can be identified.
subroutine fill_2d(A, offset)
  real, intent(out) :: A(:,:) !< The array to fill [A]
  real, intent(in)  :: offset !< An offset that distinguishes this array from others [A]
  ! Local variables
  integer :: i, j ! Array indices

  do j = 1, size(A, 2) ; do i = 1, size(A, 1)
    A(i,j) = offset + real(10*i + j)
  enddo ; enddo
end subroutine fill_2d

!> Fill a 3d array with distinct values, offset + 100 k + 10 i + j.
subroutine fill_3d(A, offset)
  real, intent(out) :: A(:,:,:) !< The array to fill [A]
  real, intent(in)  :: offset   !< An offset that distinguishes this array from others [A]
  ! Local variables
  integer :: k ! Array index

  do k = 1, size(A, 3)
    call fill_2d(A(:,:,k), offset + real(100*k))
  enddo
end subroutine fill_3d

!> Fill a 4d array with distinct values, offset + 1000 l + 100 k + 10 i + j.
subroutine fill_4d(A, offset)
  real, intent(out) :: A(:,:,:,:) !< The array to fill [A]
  real, intent(in)  :: offset     !< An offset that distinguishes this array from others [A]
  ! Local variables
  integer :: l ! Array index

  do l = 1, size(A, 4)
    call fill_3d(A(:,:,:,l), offset + real(1000*l))
  enddo
end subroutine fill_4d

!> Fill a 2d integer array with distinct values, offset + 10 i + j.
subroutine fill_int(A, offset)
  integer, intent(out) :: A(:,:) !< The array to fill
  integer, intent(in)  :: offset !< An offset that distinguishes this array from others
  ! Local variables
  integer :: i, j ! Array indices

  do j = 1, size(A, 2) ; do i = 1, size(A, 1)
    A(i,j) = offset + 10*i + j
  enddo ; enddo
end subroutine fill_int

!> Check that the shape and every element of B are those of A_in rotated by a number of quarter turns
!! and multiplied by factor.
subroutine check_rotated_real(error, A_in, B, turns, factor, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real,             intent(in) :: A_in(:,:) !< The unrotated array [A]
  real,             intent(in) :: B(:,:)    !< The rotated array returned by the routine being tested [A]
  integer,          intent(in) :: turns     !< Number of quarter turns
  real,             intent(in) :: factor    !< The expected change of sign, 1 or -1 [nondim]
  character(len=*), intent(in) :: label     !< A description of the routine, turns and array
  ! Local variables
  integer :: sz(2) ! The expected shape of B
  integer :: i, j, i_src, j_src ! Indices in B and in A_in

  sz(:) = rotated_shape(size(A_in, 1), size(A_in, 2), turns)
  if ((size(B, 1) /= sz(1)) .or. (size(B, 2) /= sz(2))) then
    call fail(error, "Rotated array shape mismatch", more=label)
    return
  endif
  do j = 1, sz(2) ; do i = 1, sz(1)
    call source_index(turns, size(A_in, 1), size(A_in, 2), i, j, i_src, j_src)
    call check(error, B(i,j), factor*A_in(i_src,j_src), more=element_label(label, i, j), thr=0.0)
  enddo ; enddo
end subroutine check_rotated_real

!> Check that the shape and every element of the integer array B are those of A_in rotated by a
!! number of quarter turns.
subroutine check_rotated_int(error, A_in, B, turns, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: A_in(:,:) !< The unrotated array
  integer,          intent(in) :: B(:,:)    !< The rotated array returned by the routine being tested
  integer,          intent(in) :: turns     !< Number of quarter turns
  character(len=*), intent(in) :: label     !< A description of the routine, turns and array
  ! Local variables
  integer :: sz(2) ! The expected shape of B
  integer :: i, j, i_src, j_src ! Indices in B and in A_in

  sz(:) = rotated_shape(size(A_in, 1), size(A_in, 2), turns)
  if ((size(B, 1) /= sz(1)) .or. (size(B, 2) /= sz(2))) then
    call fail(error, "Rotated array shape mismatch", more=label)
    return
  endif
  do j = 1, sz(2) ; do i = 1, sz(1)
    call source_index(turns, size(A_in, 1), size(A_in, 2), i, j, i_src, j_src)
    call check(error, B(i,j), A_in(i_src,j_src), more=element_label(label, i, j))
  enddo ; enddo
end subroutine check_rotated_int

!> Check the rotated pair (A, B) of the arrays (A_in, B_in), either as a pair of scalar arrays on
!! staggered grids, which swap for odd numbers of quarter turns, or as the components of a vector.
!! For a vector, a counterclockwise quarter turn takes the components (u, v) to (-v, u).
subroutine check_rotated_pair(error, A_in, B_in, A, B, turns, is_vector, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real,             intent(in) :: A_in(:,:) !< The first unrotated array [A]
  real,             intent(in) :: B_in(:,:) !< The second unrotated array [A]
  real,             intent(in) :: A(:,:)    !< The first rotated array returned by the routine [A]
  real,             intent(in) :: B(:,:)    !< The second rotated array returned by the routine [A]
  integer,          intent(in) :: turns     !< Number of quarter turns
  logical,          intent(in) :: is_vector !< If true, the arrays are the components of a vector
  character(len=*), intent(in) :: label     !< A description of the routine, turns and arrays
  ! Local variables
  real :: factor_A, factor_B ! The expected changes of sign of A and B [nondim]
  logical :: swap ! True if the arrays are expected to swap

  select case (modulo(turns, 4))
    case (0) ! (u, v) -> (u, v)
      swap = .false. ; factor_A = 1.0 ; factor_B = 1.0
    case (1) ! (u, v) -> (-v, u)
      swap = .true. ; factor_A = -1.0 ; factor_B = 1.0
    case (2) ! (u, v) -> (-u, -v)
      swap = .false. ; factor_A = -1.0 ; factor_B = -1.0
    case default ! Three quarter turns: (u, v) -> (v, -u)
      swap = .true. ; factor_A = 1.0 ; factor_B = -1.0
  end select
  if (.not.is_vector) then
    factor_A = 1.0 ; factor_B = 1.0
  endif

  if (swap) then
    call check_rotated_real(error, B_in, A, turns, factor_A, label//" first array")
    call check_rotated_real(error, A_in, B, turns, factor_B, label//" second array")
  else
    call check_rotated_real(error, A_in, A, turns, factor_A, label//" first array")
    call check_rotated_real(error, B_in, B, turns, factor_B, label//" second array")
  endif
end subroutine check_rotated_pair

!> Test rotate_array for a non-square 2d real array.
subroutine test_rotate_array_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  real :: A_in(ni,nj) ! The unrotated array [A]
  real, allocatable :: B(:,:) ! The rotated array [A]
  integer :: sz(2) ! The shape of the rotated array
  integer :: n, turns ! The index of the number of quarter turns, and that number

  call fill_2d(A_in, 0.0)
  do n = 1, n_turns
    turns = turn_list(n)
    sz(:) = rotated_shape(ni, nj, turns)
    allocate(B(sz(1),sz(2))) ; B(:,:) = sentinel
    call rotate_array(A_in, turns, B)
    call check_rotated_real(error, A_in, B, turns, 1.0, case_label("rotate_array_real_2d", turns))
    deallocate(B)
  enddo
end subroutine test_rotate_array_2d

!> Test rotate_array for a 3d real array, which is rotated in its first two dimensions.
subroutine test_rotate_array_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  integer, parameter :: nk = 4 ! The third dimension of the array
  real :: A_in(ni,nj,nk) ! The unrotated array [A]
  real, allocatable :: B(:,:,:) ! The rotated array [A]
  integer :: sz(2) ! The shape of each rotated layer
  integer :: k, n, turns ! A layer index, the index of the number of quarter turns, and that number

  call fill_3d(A_in, 0.0)
  do n = 1, n_turns
    turns = turn_list(n)
    sz(:) = rotated_shape(ni, nj, turns)
    allocate(B(sz(1),sz(2),nk)) ; B(:,:,:) = sentinel
    call rotate_array(A_in, turns, B)
    do k = 1, nk
      call check_rotated_real(error, A_in(:,:,k), B(:,:,k), turns, 1.0, &
          case_label("rotate_array_real_3d", turns)//" k="//to_string(k))
    enddo
    deallocate(B)
  enddo
end subroutine test_rotate_array_3d

!> Test rotate_array for a 4d real array, which is rotated in its first two dimensions.
subroutine test_rotate_array_4d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  integer, parameter :: nk = 2, nl = 3 ! The third and fourth dimensions of the array
  real :: A_in(ni,nj,nk,nl) ! The unrotated array [A]
  real, allocatable :: B(:,:,:,:) ! The rotated array [A]
  integer :: sz(2) ! The shape of each rotated layer
  integer :: k, l, n, turns ! Indices of the extra dimensions and of the number of quarter turns,
                            ! and that number

  call fill_4d(A_in, 0.0)
  do n = 1, n_turns
    turns = turn_list(n)
    sz(:) = rotated_shape(ni, nj, turns)
    allocate(B(sz(1),sz(2),nk,nl)) ; B(:,:,:,:) = sentinel
    call rotate_array(A_in, turns, B)
    do l = 1, nl ; do k = 1, nk
      call check_rotated_real(error, A_in(:,:,k,l), B(:,:,k,l), turns, 1.0, &
          case_label("rotate_array_real_4d", turns)//" k="//to_string(k)//" l="//to_string(l))
    enddo ; enddo
    deallocate(B)
  enddo
end subroutine test_rotate_array_4d

!> Test rotate_array for a non-square 2d integer array.
subroutine test_rotate_array_integer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  integer :: A_in(ni,nj) ! The unrotated array
  integer, allocatable :: B(:,:) ! The rotated array
  integer :: sz(2) ! The shape of the rotated array
  integer :: n, turns ! The index of the number of quarter turns, and that number

  call fill_int(A_in, 0)
  do n = 1, n_turns
    turns = turn_list(n)
    sz(:) = rotated_shape(ni, nj, turns)
    allocate(B(sz(1),sz(2))) ; B(:,:) = -999
    call rotate_array(A_in, turns, B)
    call check_rotated_int(error, A_in, B, turns, case_label("rotate_array_integer", turns))
    deallocate(B)
  enddo
end subroutine test_rotate_array_integer

!> Test rotate_array for a non-square 2d logical array, by rotating arrays in which only one
!! element is true and checking that only the expected element of the rotated array is true.
subroutine test_rotate_array_logical(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  logical :: A_in(ni,nj) ! The unrotated array
  logical, allocatable :: B(:,:) ! The rotated array
  integer :: sz(2) ! The shape of the rotated array
  integer :: i, j, i_src, j_src ! Indices in the rotated and unrotated arrays
  integer :: p, q ! The indices of the true element of the unrotated array
  integer :: n, turns ! The index of the number of quarter turns, and that number
  character(len=:), allocatable :: label ! Failure context

  do q = 1, nj ; do p = 1, ni
    A_in(:,:) = .false. ; A_in(p,q) = .true.
    do n = 1, n_turns
      turns = turn_list(n)
      sz(:) = rotated_shape(ni, nj, turns)
      allocate(B(sz(1),sz(2))) ; B(:,:) = .true.
      call rotate_array(A_in, turns, B)
      label = case_label("rotate_array_logical", turns)//" true at ("//to_string(p)//","//to_string(q)//")"
      do j = 1, sz(2) ; do i = 1, sz(1)
        call source_index(turns, ni, nj, i, j, i_src, j_src)
        call check(error, B(i,j), (i_src == p) .and. (j_src == q), more=element_label(label, i, j))
      enddo ; enddo
      deallocate(B)
    enddo
  enddo ; enddo
end subroutine test_rotate_array_logical

!> Test that four quarter turns, or a number of quarter turns followed by the same number in the
!! opposite direction, restore the original array, and that numbers of quarter turns that differ
!! by 4 give the same result.
subroutine test_rotate_array_composition(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  real :: A_in(ni,nj), A_even(ni,nj), A_odd(nj,ni) ! The unrotated array and rotated arrays [A]
  real, allocatable :: B(:,:), C(:,:) ! Rotated arrays [A]
  integer :: sz(2) ! The shape of a rotated array
  integer :: n, turns ! A counter and a number of quarter turns

  call fill_2d(A_in, 0.0)

  ! Four successive quarter turns restore the original array.
  A_even(:,:) = A_in(:,:)
  do n = 1, 2
    A_odd(:,:) = sentinel
    call rotate_array(A_even, 1, A_odd)
    A_even(:,:) = sentinel
    call rotate_array(A_odd, 1, A_even)
  enddo
  call check_rotated_real(error, A_in, A_even, 0, 1.0, "rotate_array_real_2d four successive turns=1")

  do turns = -3, 3
    sz(:) = rotated_shape(ni, nj, turns)
    allocate(B(sz(1),sz(2)), C(sz(1),sz(2)))

    ! A rotation followed by the opposite rotation restores the original array.
    B(:,:) = sentinel ; A_even(:,:) = sentinel
    call rotate_array(A_in, turns, B)
    call rotate_array(B, -turns, A_even)
    call check_rotated_real(error, A_in, A_even, 0, 1.0, &
        case_label("rotate_array_real_2d", turns)//" then turns="//to_string(-turns))

    ! Numbers of quarter turns that differ by 4 give the same rotation.
    C(:,:) = sentinel
    call rotate_array(A_in, turns + 4, C)
    call check(error, all(C(:,:) == B(:,:)), &
        more=case_label("rotate_array_real_2d", turns+4)//" differs from turns="//to_string(turns))
    C(:,:) = sentinel
    call rotate_array(A_in, turns - 4, C)
    call check(error, all(C(:,:) == B(:,:)), &
        more=case_label("rotate_array_real_2d", turns-4)//" differs from turns="//to_string(turns))
    deallocate(B, C)
  enddo
end subroutine test_rotate_array_composition

!> Test rotate_array_pair for a pair of non-square 2d real arrays.
subroutine test_rotate_pair_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  real :: A_in(ni,nj), B_in(ni,nj) ! The unrotated arrays [A]
  real, allocatable :: A(:,:), B(:,:) ! The rotated arrays [A]
  integer :: sz(2) ! The shape of the rotated arrays
  integer :: n, turns ! The index of the number of quarter turns, and that number

  call fill_2d(A_in, 0.0) ; call fill_2d(B_in, 500.0)
  do n = 1, n_turns
    turns = turn_list(n)
    sz(:) = rotated_shape(ni, nj, turns)
    allocate(A(sz(1),sz(2)), B(sz(1),sz(2))) ; A(:,:) = sentinel ; B(:,:) = sentinel
    call rotate_array_pair(A_in, B_in, turns, A, B)
    call check_rotated_pair(error, A_in, B_in, A, B, turns, .false., &
        case_label("rotate_array_pair_real_2d", turns))
    deallocate(A, B)
  enddo
end subroutine test_rotate_pair_2d

!> Test rotate_array_pair for a pair of 3d real arrays.
subroutine test_rotate_pair_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  integer, parameter :: nk = 4 ! The third dimension of the arrays
  real :: A_in(ni,nj,nk), B_in(ni,nj,nk) ! The unrotated arrays [A]
  real, allocatable :: A(:,:,:), B(:,:,:) ! The rotated arrays [A]
  integer :: sz(2) ! The shape of each rotated layer
  integer :: k, n, turns ! A layer index, the index of the number of quarter turns, and that number

  call fill_3d(A_in, 0.0) ; call fill_3d(B_in, 5000.0)
  do n = 1, n_turns
    turns = turn_list(n)
    sz(:) = rotated_shape(ni, nj, turns)
    allocate(A(sz(1),sz(2),nk), B(sz(1),sz(2),nk)) ; A(:,:,:) = sentinel ; B(:,:,:) = sentinel
    call rotate_array_pair(A_in, B_in, turns, A, B)
    do k = 1, nk
      call check_rotated_pair(error, A_in(:,:,k), B_in(:,:,k), A(:,:,k), B(:,:,k), turns, .false., &
          case_label("rotate_array_pair_real_3d", turns)//" k="//to_string(k))
    enddo
    deallocate(A, B)
  enddo
end subroutine test_rotate_pair_3d

!> Test rotate_array_pair for a pair of non-square 2d integer arrays.
subroutine test_rotate_pair_integer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  integer :: A_in(ni,nj), B_in(ni,nj) ! The unrotated arrays
  integer, allocatable :: A(:,:), B(:,:) ! The rotated arrays
  integer :: sz(2) ! The shape of the rotated arrays
  integer :: n, turns ! The index of the number of quarter turns, and that number

  call fill_int(A_in, 0) ; call fill_int(B_in, 500)
  do n = 1, n_turns
    turns = turn_list(n)
    sz(:) = rotated_shape(ni, nj, turns)
    allocate(A(sz(1),sz(2)), B(sz(1),sz(2))) ; A(:,:) = -999 ; B(:,:) = -999
    call rotate_array_pair(A_in, B_in, turns, A, B)
    if (modulo(turns, 2) == 0) then
      call check_rotated_int(error, A_in, A, turns, case_label("rotate_array_pair_integer", turns)//" first array")
      call check_rotated_int(error, B_in, B, turns, case_label("rotate_array_pair_integer", turns)//" second array")
    else ! The arrays swap for odd numbers of quarter turns.
      call check_rotated_int(error, B_in, A, turns, case_label("rotate_array_pair_integer", turns)//" first array")
      call check_rotated_int(error, A_in, B, turns, case_label("rotate_array_pair_integer", turns)//" second array")
    endif
    deallocate(A, B)
  enddo
end subroutine test_rotate_pair_integer

!> Test rotate_vector for the components of a 2d vector on a C-grid, whose u-component array has an
!! extra point in the first dimension and whose v-component array has an extra point in the second,
!! and test that a rotation followed by the opposite rotation restores the original components.
subroutine test_rotate_vector_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  real :: u_in(ni+1,nj), v_in(ni,nj+1) ! The unrotated components [A]
  real :: u_back(ni+1,nj), v_back(ni,nj+1) ! The components rotated back to the original grid [A]
  real, allocatable :: u(:,:), v(:,:) ! The rotated components [A]
  integer :: sz_u(2), sz_v(2) ! The shapes of the rotated components
  integer :: n, turns ! The index of the number of quarter turns, and that number

  call fill_2d(u_in, 0.0) ; call fill_2d(v_in, 500.0)
  do n = 1, n_turns
    turns = turn_list(n)
    ! For odd numbers of quarter turns, the rotated u-component is found from the v-component.
    if (modulo(turns, 2) == 0) then
      sz_u(:) = rotated_shape(ni+1, nj, turns) ; sz_v(:) = rotated_shape(ni, nj+1, turns)
    else
      sz_u(:) = rotated_shape(ni, nj+1, turns) ; sz_v(:) = rotated_shape(ni+1, nj, turns)
    endif
    allocate(u(sz_u(1),sz_u(2)), v(sz_v(1),sz_v(2))) ; u(:,:) = sentinel ; v(:,:) = sentinel
    call rotate_vector(u_in, v_in, turns, u, v)
    call check_rotated_pair(error, u_in, v_in, u, v, turns, .true., case_label("rotate_vector_real_2d", turns))

    u_back(:,:) = sentinel ; v_back(:,:) = sentinel
    call rotate_vector(u, v, -turns, u_back, v_back)
    call check(error, all(u_back(:,:) == u_in(:,:)) .and. all(v_back(:,:) == v_in(:,:)), &
        more=case_label("rotate_vector_real_2d", turns)//" then turns="//to_string(-turns)//&
             " does not restore the vector")
    deallocate(u, v)
  enddo
end subroutine test_rotate_vector_2d

!> Test rotate_vector for the components of a 3d vector.
subroutine test_rotate_vector_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  integer, parameter :: nk = 4 ! The third dimension of the arrays
  real :: u_in(ni,nj,nk), v_in(ni,nj,nk) ! The unrotated components [A]
  real, allocatable :: u(:,:,:), v(:,:,:) ! The rotated components [A]
  integer :: sz(2) ! The shape of each rotated layer
  integer :: k, n, turns ! A layer index, the index of the number of quarter turns, and that number

  call fill_3d(u_in, 0.0) ; call fill_3d(v_in, 5000.0)
  do n = 1, n_turns
    turns = turn_list(n)
    sz(:) = rotated_shape(ni, nj, turns)
    allocate(u(sz(1),sz(2),nk), v(sz(1),sz(2),nk)) ; u(:,:,:) = sentinel ; v(:,:,:) = sentinel
    call rotate_vector(u_in, v_in, turns, u, v)
    do k = 1, nk
      call check_rotated_pair(error, u_in(:,:,k), v_in(:,:,k), u(:,:,k), v(:,:,k), turns, .true., &
          case_label("rotate_vector_real_3d", turns)//" k="//to_string(k))
    enddo
    deallocate(u, v)
  enddo
end subroutine test_rotate_vector_3d

!> Test rotate_vector for the components of a 4d vector.
subroutine test_rotate_vector_4d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  integer, parameter :: nk = 2, nl = 3 ! The third and fourth dimensions of the arrays
  real :: u_in(ni,nj,nk,nl), v_in(ni,nj,nk,nl) ! The unrotated components [A]
  real, allocatable :: u(:,:,:,:), v(:,:,:,:) ! The rotated components [A]
  integer :: sz(2) ! The shape of each rotated layer
  integer :: k, l, n, turns ! Indices of the extra dimensions and of the number of quarter turns,
                            ! and that number

  call fill_4d(u_in, 0.0) ; call fill_4d(v_in, 5000.0)
  do n = 1, n_turns
    turns = turn_list(n)
    sz(:) = rotated_shape(ni, nj, turns)
    allocate(u(sz(1),sz(2),nk,nl), v(sz(1),sz(2),nk,nl)) ; u(:,:,:,:) = sentinel ; v(:,:,:,:) = sentinel
    call rotate_vector(u_in, v_in, turns, u, v)
    do l = 1, nl ; do k = 1, nk
      call check_rotated_pair(error, u_in(:,:,k,l), v_in(:,:,k,l), u(:,:,k,l), v(:,:,k,l), turns, .true., &
          case_label("rotate_vector_real_4d", turns)//" k="//to_string(k)//" l="//to_string(l))
    enddo ; enddo
    deallocate(u, v)
  enddo
end subroutine test_rotate_vector_4d

!> Check the bounds of an array that allocate_rotated_array has allocated, and return true if
!! they are as expected.
function check_bounds(error, lbnd, ubnd, lb_expect, ub_expect, label) result(ok)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: lbnd(:)      !< The lower bounds of the allocated array
  integer,          intent(in) :: ubnd(:)      !< The upper bounds of the allocated array
  integer,          intent(in) :: lb_expect(:) !< The expected lower bounds
  integer,          intent(in) :: ub_expect(:) !< The expected upper bounds
  character(len=*), intent(in) :: label        !< A description of the routine and turns
  logical :: ok !< True if the bounds are as expected
  ! Local variables
  integer :: d ! A dimension index

  ok = .true.
  do d = 1, size(lb_expect)
    call check(error, lbnd(d), lb_expect(d), more=label//" lbound of dimension "//to_string(d))
    call check(error, ubnd(d), ub_expect(d), more=label//" ubound of dimension "//to_string(d))
    if ((lbnd(d) /= lb_expect(d)) .or. (ubnd(d) /= ub_expect(d))) ok = .false.
  enddo
end function check_bounds

!> Test allocate_rotated_array for a 2d real array with lower bounds other than 1, by checking the
!! bounds of the allocated array, whose two dimensions swap for odd numbers of quarter turns, and
!! the contents after rotate_array fills it.
subroutine test_allocate_rotated_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  integer, parameter :: lb(2) = [-1, 2] ! The lower bounds of the unrotated array
  integer, parameter :: ub(2) = [lb(1)+ni-1, lb(2)+nj-1] ! The upper bounds of the unrotated array
  real :: A_in(lb(1):ub(1),lb(2):ub(2)) ! The unrotated array [A]
  real, allocatable :: A(:,:) ! The array on the rotated index map [A]
  integer :: n, turns ! The index of the number of quarter turns, and that number
  logical :: ok ! True if the bounds are as expected
  character(len=:), allocatable :: label ! Failure context

  call fill_2d(A_in, 0.0)
  do n = 1, n_turns
    turns = turn_list(n)
    label = case_label("allocate_rotated_array_real_2d", turns)
    call allocate_rotated_array(A_in, lb, turns, A)
    if (.not.allocated(A)) then
      call fail(error, "Array not allocated", more=label) ; cycle
    endif
    if (modulo(turns, 2) == 0) then
      ok = check_bounds(error, lbound(A), ubound(A), lb, ub, label)
    else
      ok = check_bounds(error, lbound(A), ubound(A), [lb(2), lb(1)], [ub(2), ub(1)], label)
    endif
    if (ok) then
      A(:,:) = sentinel ; call rotate_array(A_in, turns, A)
      call check_rotated_real(error, A_in, A, turns, 1.0, label//" then rotate_array")
    endif
    deallocate(A)
  enddo
end subroutine test_allocate_rotated_2d

!> Test allocate_rotated_array for a 3d real array with lower bounds other than 1.
subroutine test_allocate_rotated_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  integer, parameter :: nk = 4 ! The third dimension of the array
  integer, parameter :: lb(3) = [0, -2, 3] ! The lower bounds of the unrotated array
  integer, parameter :: ub(3) = [lb(1)+ni-1, lb(2)+nj-1, lb(3)+nk-1] ! The upper bounds of the unrotated array
  real :: A_in(lb(1):ub(1),lb(2):ub(2),lb(3):ub(3)) ! The unrotated array [A]
  real, allocatable :: A(:,:,:) ! The array on the rotated index map [A]
  integer :: k, n, turns ! A layer index, the index of the number of quarter turns, and that number
  logical :: ok ! True if the bounds are as expected
  character(len=:), allocatable :: label ! Failure context

  call fill_3d(A_in, 0.0)
  do n = 1, n_turns
    turns = turn_list(n)
    label = case_label("allocate_rotated_array_real_3d", turns)
    call allocate_rotated_array(A_in, lb, turns, A)
    if (.not.allocated(A)) then
      call fail(error, "Array not allocated", more=label) ; cycle
    endif
    if (modulo(turns, 2) == 0) then
      ok = check_bounds(error, lbound(A), ubound(A), lb, ub, label)
    else
      ok = check_bounds(error, lbound(A), ubound(A), [lb(2), lb(1), lb(3)], [ub(2), ub(1), ub(3)], label)
    endif
    if (ok) then
      A(:,:,:) = sentinel ; call rotate_array(A_in, turns, A)
      do k = lb(3), ub(3)
        call check_rotated_real(error, A_in(:,:,k), A(:,:,k), turns, 1.0, &
            label//" then rotate_array k="//to_string(k))
      enddo
    endif
    deallocate(A)
  enddo
end subroutine test_allocate_rotated_3d

!> Test allocate_rotated_array for a 4d real array with lower bounds other than 1.
subroutine test_allocate_rotated_4d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  integer, parameter :: nk = 2, nl = 3 ! The third and fourth dimensions of the array
  integer, parameter :: lb(4) = [0, -2, 3, -1] ! The lower bounds of the unrotated array
  integer, parameter :: ub(4) = [lb(1)+ni-1, lb(2)+nj-1, lb(3)+nk-1, lb(4)+nl-1]
    ! The upper bounds of the unrotated array
  real :: A_in(lb(1):ub(1),lb(2):ub(2),lb(3):ub(3),lb(4):ub(4)) ! The unrotated array [A]
  real, allocatable :: A(:,:,:,:) ! The array on the rotated index map [A]
  integer :: k, l, n, turns ! Indices of the extra dimensions and of the number of quarter turns,
                            ! and that number
  logical :: ok ! True if the bounds are as expected
  character(len=:), allocatable :: label ! Failure context

  call fill_4d(A_in, 0.0)
  do n = 1, n_turns
    turns = turn_list(n)
    label = case_label("allocate_rotated_array_real_4d", turns)
    call allocate_rotated_array(A_in, lb, turns, A)
    if (.not.allocated(A)) then
      call fail(error, "Array not allocated", more=label) ; cycle
    endif
    if (modulo(turns, 2) == 0) then
      ok = check_bounds(error, lbound(A), ubound(A), lb, ub, label)
    else
      ok = check_bounds(error, lbound(A), ubound(A), [lb(2), lb(1), lb(3), lb(4)], &
                        [ub(2), ub(1), ub(3), ub(4)], label)
    endif
    if (ok) then
      A(:,:,:,:) = sentinel ; call rotate_array(A_in, turns, A)
      do l = lb(4), ub(4) ; do k = lb(3), ub(3)
        call check_rotated_real(error, A_in(:,:,k,l), A(:,:,k,l), turns, 1.0, &
            label//" then rotate_array k="//to_string(k)//" l="//to_string(l))
      enddo ; enddo
    endif
    deallocate(A)
  enddo
end subroutine test_allocate_rotated_4d

!> Test allocate_rotated_array for a 2d integer array with lower bounds other than 1.
subroutine test_allocate_rotated_integer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  integer, parameter :: lb(2) = [-1, 2] ! The lower bounds of the unrotated array
  integer, parameter :: ub(2) = [lb(1)+ni-1, lb(2)+nj-1] ! The upper bounds of the unrotated array
  integer :: A_in(lb(1):ub(1),lb(2):ub(2)) ! The unrotated array
  integer, allocatable :: A(:,:) ! The array on the rotated index map
  integer :: n, turns ! The index of the number of quarter turns, and that number
  logical :: ok ! True if the bounds are as expected
  character(len=:), allocatable :: label ! Failure context

  call fill_int(A_in, 0)
  do n = 1, n_turns
    turns = turn_list(n)
    label = case_label("allocate_rotated_array_integer", turns)
    call allocate_rotated_array(A_in, lb, turns, A)
    if (.not.allocated(A)) then
      call fail(error, "Array not allocated", more=label) ; cycle
    endif
    if (modulo(turns, 2) == 0) then
      ok = check_bounds(error, lbound(A), ubound(A), lb, ub, label)
    else
      ok = check_bounds(error, lbound(A), ubound(A), [lb(2), lb(1)], [ub(2), ub(1)], label)
    endif
    if (ok) then
      A(:,:) = -999 ; call rotate_array(A_in, turns, A)
      call check_rotated_int(error, A_in, A, turns, label//" then rotate_array")
    endif
    deallocate(A)
  enddo
end subroutine test_allocate_rotated_integer

end module MOM_array_transform_tests
