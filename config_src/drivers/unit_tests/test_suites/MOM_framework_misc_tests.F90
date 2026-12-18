! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of small utilities of the framework that were not reached by other tests: the allocation of pointers and
!! allocatable arrays that are allocated only once, rotation of logical arrays, of 4-d vectors and of the index
!! range of integer arrays, the counter-based random numbers, the string container, and the report of the
!! verbosity level, with a smoke test of the call tree.
module MOM_framework_misc_tests

use MOM_array_transform, only : rotate_array, rotate_vector, allocate_rotated_array
use MOM_error_handler, only : MOM_set_verbosity, MOM_get_verbosity, MOM_verbose_enough
use MOM_error_handler, only : callTree_enter, callTree_leave, callTree_waypoint
use MOM_random, only : random_01_CB
use posix, only : mkdir, chmod, getppid, sleep, stat, stat_buf
use MOM_safe_alloc, only : safe_alloc_ptr, safe_alloc_alloc
use MOM_testdrive_utils, only : check, check_real, check_int_array, to_string
use MOM_unit_testing, only : string
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the tests of the small utilities
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("safe allocation of pointers and arrays", test_safe_alloc), &
      new_unittest("safe allocation of 2-d and 3-d arrays by index bounds", test_safe_alloc_bounds), &
      new_unittest("rotation of logical arrays", test_rotate_logical), &
      new_unittest("rotation of 4-d vectors", test_rotate_vector_4d), &
      new_unittest("index range of rotated integer arrays", test_alloc_rotated), &
      new_unittest("counter-based random numbers", test_random_cb), &
      new_unittest("string container", test_string), &
      new_unittest("verbosity, with a smoke test of the call tree", test_verbosity), &
      new_unittest("posix directories and process calls", test_posix) &
      ]
end subroutine collect_tests

!> Arrays that are allocated once, and left unchanged by a second request
subroutine test_safe_alloc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, pointer :: p1(:) => NULL() ! A 1-d array that is allocated [a]
  real, pointer :: p3(:,:,:) => NULL() ! A 3-d array that is allocated [a]
  real, allocatable :: a3(:,:,:) ! An allocatable 3-d array [a]

  call safe_alloc_ptr(p1, 4)
  call check(error, size(p1), 4, more="a pointer to a 1-d array allocated by size")
  call check(error, lbound(p1, 1), 1, more="the lower bound of a 1-d array allocated by size")
  call check_real(error, sum(p1), 0.0, more="a 1-d array is initialized to zero", thr=0.0)
  p1(2) = 3.0
  call safe_alloc_ptr(p1, 9)
  call check(error, size(p1), 4, more="a 1-d array that is allocated is not changed by another request")
  call check_real(error, p1(2), 3.0, more="the values of an allocated 1-d array are kept", thr=0.0)
  deallocate(p1) ; p1 => NULL()
  call safe_alloc_ptr(p1, -1, 3)
  call check(error, lbound(p1, 1), -1, more="the lower bound of a 1-d array allocated by bounds")
  call check(error, ubound(p1, 1), 3, more="the upper bound of a 1-d array allocated by bounds")
  deallocate(p1)

  call safe_alloc_ptr(p3, 2, 3, 4)
  call check(error, size(p3), 24, more="a pointer to a 3-d array allocated by sizes")
  call check(error, size(p3, 3), 4, more="the third size of a 3-d array allocated by sizes")
  p3(2,3,4) = 7.0
  call safe_alloc_ptr(p3, 5, 5, 5)
  call check_real(error, p3(2,3,4), 7.0, more="the values of an allocated 3-d array are kept", thr=0.0)
  deallocate(p3) ; p3 => NULL()
  call safe_alloc_ptr(p3, 0, 1, 2, 4, -1, 1)
  call check(error, lbound(p3, 3), -1, more="the lower bound of a 3-d array allocated by bounds")
  call check(error, ubound(p3, 2), 4, more="the upper bound of a 3-d array allocated by bounds")
  call check(error, size(p3), 2*3*3, more="the size of a 3-d array allocated by bounds")
  p3(1,3,0) = 2.0
  call safe_alloc_ptr(p3, 0, 9, 2, 9, -1, 9)
  call check_real(error, p3(1,3,0), 2.0, more="the values of a 3-d array allocated by bounds are kept", thr=0.0)
  deallocate(p3)

  call safe_alloc_alloc(a3, 1, 2, 0, 2, 3, 5)
  call check(error, size(a3), 2*3*3, more="the size of an allocatable 3-d array allocated by bounds")
  call check(error, lbound(a3, 2), 0, more="the lower bound of an allocatable 3-d array")
  call check_real(error, sum(a3), 0.0, more="an allocatable 3-d array is initialized to zero", thr=0.0)
  a3(2,2,5) = 1.5
  call safe_alloc_alloc(a3, 1, 7, 0, 7, 3, 7)
  call check_real(error, a3(2,2,5), 1.5, more="the values of an allocated allocatable array are kept", thr=0.0)
end subroutine test_safe_alloc

!> The forms of the safe allocation that most of the model uses, which allocate a 2-d pointer, a 3-d pointer
!! with a size for its third dimension, or a 2-d allocatable array from the starting and ending indices: the
!! bounds are those that are given, the values start at zero, and a second request leaves the array unchanged.
!! The 2-d pointer allocated from two sizes and the allocatable 3-d array with a size for its third dimension are
!! tested in MOM_diag_mediator_tests.
subroutine test_safe_alloc_bounds(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, pointer :: p2(:,:) => NULL() ! A pointer to a 2-d array [a]
  real, pointer :: p3(:,:,:) => NULL() ! A pointer to a 3-d array [a]
  real, allocatable :: a2(:,:) ! An allocatable 2-d array [a]

  ! Each bound differs from the others and the two horizontal sizes differ (4 and 5), so that a bound taken from
  ! the wrong argument changes the bounds that are checked.  Each allocation follows the release of an array of
  ! the same size that was filled with nonzero values, so that a missing initialization to zero is seen.
  call fill_released_memory(4*5)
  call safe_alloc_ptr(p2, -1, 2, 0, 4)
  call check_int_array(error, [lbound(p2), ubound(p2)], [-1, 0, 2, 4], &
                       more="the bounds of a 2-d pointer array allocated by index bounds")
  call check(error, count(p2 /= 0.0), 0, more="a 2-d pointer array allocated by index bounds is set to zero")
  p2(2,4) = 6.0
  call safe_alloc_ptr(p2, 1, 9, 1, 9)
  call check_int_array(error, [lbound(p2), ubound(p2)], [-1, 0, 2, 4], &
                       more="the bounds of an allocated 2-d pointer array are not changed by another request")
  call check_real(error, p2(2,4), 6.0, more="the values of an allocated 2-d pointer array are kept", thr=0.0)
  deallocate(p2)

  call fill_released_memory(4*5*3)
  call safe_alloc_ptr(p3, -1, 2, 0, 4, 3)
  call check_int_array(error, [lbound(p3), ubound(p3)], [-1, 0, 1, 2, 4, 3], &
                       more="the bounds of a 3-d pointer array allocated by index bounds and a size")
  call check(error, count(p3 /= 0.0), 0, more="a 3-d pointer array allocated by index bounds is set to zero")
  p3(-1,0,3) = 2.5
  call safe_alloc_ptr(p3, 1, 9, 1, 9, 9)
  call check_int_array(error, [lbound(p3), ubound(p3)], [-1, 0, 1, 2, 4, 3], &
                       more="the bounds of an allocated 3-d pointer array are not changed by another request")
  call check_real(error, p3(-1,0,3), 2.5, more="the values of an allocated 3-d pointer array are kept", thr=0.0)
  deallocate(p3)

  call fill_released_memory(4*5)
  call safe_alloc_alloc(a2, -1, 2, 0, 4)
  call check_int_array(error, [lbound(a2), ubound(a2)], [-1, 0, 2, 4], &
                       more="the bounds of an allocatable 2-d array allocated by index bounds")
  call check(error, count(a2 /= 0.0), 0, more="an allocatable 2-d array allocated by index bounds is set to zero")
  a2(0,1) = -4.0
  call safe_alloc_alloc(a2, 1, 9, 1, 9)
  call check_int_array(error, [lbound(a2), ubound(a2)], [-1, 0, 2, 4], &
                       more="the bounds of an allocated 2-d allocatable array are not changed by another request")
  call check_real(error, a2(0,1), -4.0, more="the values of an allocated 2-d allocatable array are kept", thr=0.0)
end subroutine test_safe_alloc_bounds

!> Allocate an array of n nonzero values and release it.  The next allocation of an array of the same size is
!! then likely to reuse that memory (glibc reuses the last released block of a size first, as do many other
!! allocators), so that an array that is not initialized shows nonzero values instead of passing by chance with
!! memory that happens to be zero.  This only makes such a failure more likely to be seen: the checks are right
!! whatever memory is reused.
subroutine fill_released_memory(n)
  integer, intent(in) :: n !< The number of values in the array
  real, allocatable, volatile :: tmp(:) ! An array of nonzero values, which is volatile so that the
                                        ! values are stored even though they are never read [a]

  allocate(tmp(n))
  tmp(:) = 1.0
  deallocate(tmp)
end subroutine fill_released_memory

!> Rotation of logical arrays by each number of quarter turns
subroutine test_rotate_logical(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical :: a(2,3), r1(3,2), r2(2,3), r3(3,2), r0(2,3)
  integer :: i, j, nbad(4)

  do j=1,3 ; do i=1,2 ; a(i,j) = (modulo(3*i + 5*j, 4) < 2) ; enddo ; enddo
  call rotate_array(a, 0, r0)
  call rotate_array(a, 1, r1)
  call rotate_array(a, 2, r2)
  call rotate_array(a, 3, r3)
  nbad(:) = 0
  do j=1,3 ; do i=1,2
    if (r0(i,j) .neqv. a(i,j)) nbad(1) = nbad(1) + 1
    if (r1(3+1-j,i) .neqv. a(i,j)) nbad(2) = nbad(2) + 1
    if (r2(2+1-i,3+1-j) .neqv. a(i,j)) nbad(3) = nbad(3) + 1
    if (r3(j,2+1-i) .neqv. a(i,j)) nbad(4) = nbad(4) + 1
  enddo ; enddo
  call check(error, nbad(1), 0, more="logical array rotated by no turns")
  call check(error, nbad(2), 0, more="logical array rotated by one turn")
  call check(error, nbad(3), 0, more="logical array rotated by two turns")
  call check(error, nbad(4), 0, more="logical array rotated by three turns")
  call check(error, count(a), count(r1), more="rotation of a logical array keeps the number of true values")
end subroutine test_rotate_logical

!> Rotation of 4-d vectors by each number of quarter turns.  A rotation by a quarter turn moves the vector (u, v)
!! at each point to (-v, u) at the rotated point, by three quarter turns to (v, -u), and by a half turn to (-u, -v).
subroutine test_rotate_vector_4d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: u(2,3,2,2), v(2,3,2,2) ! The components of a vector [a]
  real :: ur(2,3,2,2), vr(2,3,2,2) ! The components rotated by an even number of turns [a]
  real :: uq(3,2,2,2), vq(3,2,2,2) ! The components rotated by an odd number of turns [a]
  integer :: i, j, k, l, nbad

  do l=1,2 ; do k=1,2 ; do j=1,3 ; do i=1,2
    u(i,j,k,l) = real(i + 10*j + 100*k + 1000*l)
    v(i,j,k,l) = -real(2*i + 7*j + 50*k + 500*l)
  enddo ; enddo ; enddo ; enddo
  call rotate_vector(u, v, 2, ur, vr)
  nbad = 0
  do l=1,2 ; do k=1,2 ; do j=1,3 ; do i=1,2
    if (ur(i,j,k,l) /= -u(2+1-i,3+1-j,k,l)) nbad = nbad + 1
    if (vr(i,j,k,l) /= -v(2+1-i,3+1-j,k,l)) nbad = nbad + 1
  enddo ; enddo ; enddo ; enddo
  call check(error, nbad, 0, more="4-d vector rotated by a half turn")
  call rotate_vector(u, v, 0, ur, vr)
  call check_real(error, maxval(abs(ur - u)) + maxval(abs(vr - v)), 0.0, more="4-d vector rotated by no turn", thr=0.0)

  ! The point (i,j) moves to (3+1-j,i) with one turn and to (j,2+1-i) with three turns, as for the logical arrays.
  call rotate_vector(u, v, 1, uq, vq)
  nbad = 0
  do l=1,2 ; do k=1,2 ; do j=1,3 ; do i=1,2
    if (uq(3+1-j,i,k,l) /= -v(i,j,k,l)) nbad = nbad + 1
    if (vq(3+1-j,i,k,l) /= u(i,j,k,l)) nbad = nbad + 1
  enddo ; enddo ; enddo ; enddo
  call check(error, nbad, 0, more="4-d vector rotated by a quarter turn")
  call rotate_vector(u, v, 3, uq, vq)
  nbad = 0
  do l=1,2 ; do k=1,2 ; do j=1,3 ; do i=1,2
    if (uq(j,2+1-i,k,l) /= v(i,j,k,l)) nbad = nbad + 1
    if (vq(j,2+1-i,k,l) /= -u(i,j,k,l)) nbad = nbad + 1
  enddo ; enddo ; enddo ; enddo
  call check(error, nbad, 0, more="4-d vector rotated by three quarter turns")
end subroutine test_rotate_vector_4d

!> The index range of integer arrays that are allocated on the rotated index map: an odd number of turns
!! exchanges the index ranges of the two dimensions, and an even number keeps them.
subroutine test_alloc_rotated(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer :: a(0:2,1:4) ! The reference array [nondim]
  integer, allocatable :: r(:,:) ! The array with rotated indices [nondim]
  integer :: expected(4) ! The expected lower and upper bounds of r [nondim]
  integer :: turns ! The number of quarter turns [nondim]

  a(:,:) = 0
  do turns=0,3
    call allocate_rotated_array(a, [0, 1], turns, r)
    if (modulo(turns, 2) == 0) then
      expected(:) = [0, 1, 2, 4]
    else
      expected(:) = [1, 0, 4, 2]
    endif
    call check_int_array(error, [lbound(r), ubound(r)], expected, &
                         more="the lower and upper bounds of an array rotated by "//to_string(turns)//" turns")
    deallocate(r)
  enddo
end subroutine test_alloc_rotated

!> The random numbers that depend only on a counter and a key
subroutine test_random_cb(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: r1, r2, r3 ! Random numbers [nondim]
  real :: r_sum ! The sum of random numbers [nondim]
  integer :: n ! The counter of the random numbers
  integer :: nbad ! The number of random numbers outside of the range [0, 1)

  ! random_01_CB relies on the wrapping of signed 64-bit integer overflow in its products and on the narrowing of
  ! a value of up to 2**32-1 to a default integer, both of which the Fortran standard leaves to the processor.
  ! Its first product, (ctr+1)*(key+65536), is also a default integer, which overflows once it exceeds 2**31-1
  ! (for example with ctr = 40000 and key = 5000).  gfortran wraps all of these by default, but stops the program
  ! with -ftrapv; the values checked here assume wrapping.
  r1 = random_01_CB(1, 11)
  r2 = random_01_CB(1, 11)
  call check_real(error, r1, r2, more="the same counter and key give the same number", thr=0.0)
  r3 = random_01_CB(2, 11)
  call check(error, r3 /= r1, .true., more="another counter gives another number")
  r3 = random_01_CB(1, 12)
  call check(error, r3 /= r1, .true., more="another key gives another number")
  r_sum = 0.0 ; nbad = 0
  do n=1,200
    r1 = random_01_CB(n, 5)
    if ((r1 < 0.0) .or. (r1 >= 1.0)) nbad = nbad + 1
    r_sum = r_sum + r1
  enddo
  call check(error, nbad, 0, more="every number is at least 0 and less than 1")
  ! The mean of 200 independent numbers that are uniform on [0, 1) is 0.5 with a standard deviation of 0.020.
  ! For key 5 it is 0.4396, one of the 3 lowest of keys 1 to 2000, whose means range from 0.431 to 0.566.
  call check(error, abs(r_sum / 200.0 - 0.5) < 0.1, .true., more="the mean of 200 numbers is 0.5 +/- 0.1")
end subroutine test_random_cb

!> The string container, made from characters or from integers
subroutine test_string(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(string) :: s(2) ! Strings made from characters
  type(string) :: n ! A string made from an integer

  s = string(["alpha", "beta "])
  call check(error, s(1)%s, "alpha", more="the first string of an array of characters")
  call check(error, s(2)%s, "beta ", more="the second string of an array of characters")
  n = string(12345)
  call check(error, n%s, "12345", more="a string made from a positive integer")
  n = string(-27)
  call check(error, n%s, "-27", more="a string made from a negative integer")
  n = string(7)
  call check(error, n%s, "7", more="a string made from a single digit")
  ! string(0) is not tested because it stops the program: init_string_int sizes its buffer from log10(abs(n)),
  ! which is -infinity for 0.  With -ffpe-trap=invalid this raises SIGFPE; without it, the length overflows to a
  ! negative value, the buffer has no characters, and the write stops with "End of record".  The most negative
  ! integer fails the same way, because its absolute value overflows.
end subroutine test_string

!> The test of whether the verbosity is sufficient, and a smoke test of the call tree, which only checks that its
!! calls run and write their messages: its indentation level is private to MOM_error_handler, so nothing about the
!! levels that are entered and left is checked.
subroutine test_verbosity(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer :: verb0 ! The verbosity when the test is started [nondim]

  verb0 = MOM_get_verbosity()
  call MOM_set_verbosity(4, may_reset=.true.)
  call check(error, MOM_verbose_enough(4), .true., more="verbose enough at the level that is set")
  call check(error, MOM_verbose_enough(5), .false., more="not verbose enough above the level that is set")
  call check(error, MOM_get_verbosity(), 4, more="the verbosity that was set")
  call MOM_set_verbosity(7, may_reset=.true.)
  call callTree_enter("framework misc enter")
  call callTree_enter("framework misc loop ", 3)
  call callTree_waypoint("framework misc waypoint", 2)
  call callTree_leave("framework misc loop ")
  call callTree_leave("framework misc enter")
  ! The level is restored, but the private flag that records that the verbosity was set stays true, so a later
  ! call to MOM_set_verbosity without may_reset in the same program would not change the level.
  call MOM_set_verbosity(verb0, may_reset=.true.)
  call check(error, MOM_get_verbosity(), verb0, more="the verbosity is restored")
end subroutine test_verbosity

!> The POSIX interfaces to make a directory, change its mode, find the parent process and sleep
subroutine test_posix(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=*), parameter :: dir = "framework_misc_posix_dir" ! The name of the directory that is made
  type(stat_buf) :: buf ! The status of the directory, which is not read
  integer :: cmd_status ! The exit status of a shell command [nondim]

  ! The modes are read back with find, as -maxdepth and an exact -perm mode work with both GNU and BSD find.  The
  ! mode given to mkdir is reduced by the umask, which leaves 0700 unchanged unless it removes permissions of the
  ! owner.  The test is run in the working directory, and the directory is removed before and after it.
  call execute_command_line("rmdir "//dir//" > /dev/null 2>&1")
  call check(error, mkdir(dir, 448), 0, more="a directory is made with mode 0700")
  call check(error, stat(dir, buf), 0, more="the directory that was made exists")
  call execute_command_line("find "//dir//" -maxdepth 0 -perm 700 2> /dev/null | grep -q .", exitstat=cmd_status)
  call check(error, cmd_status, 0, more="the directory that was made has mode 0700")
  call check(error, mkdir(dir, 448), -1, more="a directory that exists cannot be made again")
  call check(error, chmod(dir, 493), 0, more="the mode of the directory is changed to 0755")
  call execute_command_line("find "//dir//" -maxdepth 0 -perm 755 2> /dev/null | grep -q .", exitstat=cmd_status)
  call check(error, cmd_status, 0, more="the directory has mode 0755 after it is changed")
  call check(error, chmod(dir//"_missing", 493), -1, more="the mode of a missing directory cannot be changed")
  call execute_command_line("rmdir "//dir//" > /dev/null 2>&1")
  call check(error, stat(dir, buf), -1, more="the directory is removed at the end")
  ! getppid_posix declares its result as a C long, while pid_t is a 32-bit int on Linux and macOS, so the C ABI
  ! leaves the upper half of the result unspecified.  It works in practice because setting the 32-bit result
  ! register clears its upper half on x86-64 and AArch64, and a process identifier is never negative.
  call check(error, getppid() > 0, .true., more="the parent process has a positive identifier")
  call check(error, sleep(0), 0, more="a sleep of no time is not interrupted")
end subroutine test_posix

end module MOM_framework_misc_tests
