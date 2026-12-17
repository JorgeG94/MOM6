! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the dynamically growing diagnostic buffers.
module MOM_diag_buffers_tests

use MOM_diag_buffers, only : diag_buffer_2d, diag_buffer_3d
use testdrive, only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, check_real_array, check_int_array

implicit none ; private

public :: collect_tests

contains

!> Collect the diagnostic buffer tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("2d buffer is empty when new", test_new_2d), &
    new_unittest("2d buffer growth", test_grow_2d), &
    new_unittest("2d buffer fill value", test_fill_value_2d), &
    new_unittest("2d buffer store", test_store_2d), &
    new_unittest("2d buffer reuse", test_reuse_2d), &
    new_unittest("2d buffer keeps data when it grows", test_grow_keeps_data_2d), &
    new_unittest("2d buffer stores twice under one id", test_same_id_2d), &
    new_unittest("2d extents from an array", test_extents_from_array_2d), &
    new_unittest("2d extents from an array with lbound 0", test_extents_from_offset_array_2d), &
    new_unittest("3d buffer is empty when new", test_new_3d), &
    new_unittest("3d buffer growth", test_grow_3d), &
    new_unittest("3d buffer fill value", test_fill_value_3d), &
    new_unittest("3d buffer store", test_store_3d), &
    new_unittest("3d buffer reuse", test_reuse_3d), &
    new_unittest("3d buffer keeps data when it grows", test_grow_keeps_data_3d), &
    new_unittest("3d buffer posts columns under one id", test_same_id_3d), &
    new_unittest("3d extents from an array", test_extents_from_array_3d), &
    new_unittest("3d extents from an array with lbound 0", test_extents_from_offset_array_3d), &
    new_unittest("3d reused slot starts at the fill value", test_reuse_fill_value_3d) ]
end subroutine collect_tests

!> Ensure properties of a newly initialized 2d buffer.
subroutine test_new_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(diag_buffer_2d) :: buffer ! The buffer being tested

  call check(error, .not.allocated(buffer%buffer), "new buffer has no allocated buffer")
  call check(error, .not.allocated(buffer%ids), "new buffer has no allocated ids")
  call check(error, buffer%length == 0, "new buffer has zero length")
end subroutine test_new_2d

!> Test the growing of a 2d buffer.
subroutine test_grow_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(diag_buffer_2d) :: buffer ! The buffer being tested
  integer, parameter :: is=1, ie=2, js=3, je=6 ! The horizontal extents of the buffer
  integer :: i ! A loop index
  character(len=24) :: label ! A description of the check

  call buffer%set_horizontal_extents(is=is, ie=ie, js=js, je=je)
  ! Grow the buffer 3 times
  do i=1,3
    call buffer%grow()
    write(label, '(a,i0)') "grow step ", i
    call check(error, buffer%length == i, trim(label)//": length")
    call check(error, lbound(buffer%buffer(i)%field, 1) == is, trim(label)//": lbound i")
    call check(error, ubound(buffer%buffer(i)%field, 1) == ie, trim(label)//": ubound i")
    call check(error, lbound(buffer%buffer(i)%field, 2) == js, trim(label)//": lbound j")
    call check(error, ubound(buffer%buffer(i)%field, 2) == je, trim(label)//": ubound j")
  enddo
end subroutine test_grow_2d

!> Test that growing a new 2d buffer fills the array with a set fill value.
subroutine test_fill_value_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(diag_buffer_2d) :: buffer ! The buffer being tested
  integer, parameter :: is=1, ie=2, js=3, je=6 ! The horizontal extents of the buffer
  real, parameter :: fill_value = -123.456 ! An arbitrary fill value [arbitrary]
  integer :: n ! A loop index

  call buffer%set_horizontal_extents(is=is, ie=ie, js=js, je=je)
  call buffer%set_fill_value(fill_value)
  call buffer%grow()
  call check_real_array(error, reshape(buffer%buffer(1)%field, [size(buffer%buffer(1)%field)]), &
                        [(fill_value, n=1,size(buffer%buffer(1)%field))], more="2d fill value", thr=0.)
end subroutine test_fill_value_2d

!> Seed the random number generator with a fixed seed, so that a failure can be reproduced.
subroutine seed_random()
  integer :: n, k ! The size of the seed and an index
  integer, allocatable :: seed(:) ! The seed

  call random_seed(size=n)
  allocate(seed(n))
  seed = [(37*k + 11, k=1,n)]
  call random_seed(put=seed)
end subroutine seed_random

!> Test storing a 2d buffer based on a unique id.
subroutine test_store_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(diag_buffer_2d) :: buffer ! The buffer being tested
  integer, parameter :: is=1, ie=2, js=3, je=6, nlen=3 ! The horizontal extents and number of buffers
  integer :: i, slot ! A loop index and a slot in the buffer
  real, dimension(nlen,is:ie,js:je) :: test_2d ! A test array [arbitrary]
  character(len=24) :: label ! A description of the check

  call seed_random()
  call random_number(test_2d)
  call buffer%set_horizontal_extents(is=is, ie=ie, js=js, je=je)

  do i=1,nlen
    call buffer%store(test_2d(i,:,:), i*3)
    slot = buffer%find_buffer_slot(i*3)
    write(label, '(a,i0)') "stored array ", i
    call check_real_array(error, reshape(buffer%buffer(slot)%field(:,:), [size(test_2d(i,:,:))]), &
                          reshape(test_2d(i,:,:), [size(test_2d(i,:,:))]), more=trim(label), thr=0.)
  enddo
end subroutine test_store_2d

!> Test the reuse of a 2d buffer.  Fill it first like test_store_2d.  Then loop through again, but
!! use the slots of the buffer in the following order: 2, 1, 3.
subroutine test_reuse_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(diag_buffer_2d) :: buffer ! The buffer being tested
  integer, parameter :: is=1, ie=2, js=3, je=6, nlen=3 ! The horizontal extents and number of buffers
  integer :: i, new_i, new_id ! A loop index, a reused slot, and the id stored in that slot
  real, dimension(nlen, is:ie, js:je) :: test_2d_first, test_2d_second ! Two test arrays [arbitrary]
  integer, parameter :: reorder(3) = [2,1,3] ! The order in which slots are reused
  character(len=24) :: label ! A description of the check

  call seed_random()
  call random_number(test_2d_first)
  call random_number(test_2d_second)

  call buffer%set_horizontal_extents(is=is, ie=ie, js=js, je=je)

  do i=1,nlen
    call buffer%store(test_2d_first(i,:,:), id=i*3)
  enddo

  do i=1,nlen
    new_i = reorder(i)
    ! id and new_id are multiplied by primes to make sure they are unique
    new_id = i*7
    call buffer%mark_available(id=reorder(i)*3)
    call buffer%store(test_2d_second(i,:,:), id=new_id)
    write(label, '(a,i0)') "reused slot for id ", new_id
    call check(error, buffer%find_buffer_slot(new_id) == new_i, trim(label))
    test_2d_first(new_i,:,:) = test_2d_second(i,:,:)
  enddo
  call check(error, size(buffer%ids) == 3, "number of ids after reuse")
  if (size(buffer%ids) == 3) then
    call check(error, all(buffer%ids == [14, 7, 21]), "ids after reuse")
  endif
  do i=1,nlen
    write(label, '(a,i0)') "data in slot ", i
    call check_real_array(error, reshape(buffer%buffer(i)%field(:,:), [size(test_2d_first(i,:,:))]), &
                          reshape(test_2d_first(i,:,:), [size(test_2d_first(i,:,:))]), more=trim(label), thr=0.)
  enddo
end subroutine test_reuse_2d

!> Test that the data already stored in a 2d buffer, and the ids of its slots, survive each later
!! growth of the buffer, which copies the earlier slots into a larger array of slots.
subroutine test_grow_keeps_data_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(diag_buffer_2d) :: buffer ! The buffer being tested
  integer, parameter :: is=1, ie=2, js=3, je=6, nlen=4 ! The horizontal extents and number of slots
  real, dimension(nlen,is:ie,js:je) :: test_2d ! The arrays stored under each id [arbitrary]
  integer :: i, n, slot ! Loop indices and a slot in the buffer
  character(len=40) :: label ! A description of the check

  call seed_random()
  call random_number(test_2d)
  call buffer%set_horizontal_extents(is=is, ie=ie, js=js, je=je)

  call buffer%store(test_2d(1,:,:), 5)
  ! Each store under a new id makes the buffer grow by one slot.
  do i=2,nlen
    call buffer%store(test_2d(i,:,:), 5*i)
    write(label, '(a,i0)') "after growing to length ", i
    call check(error, buffer%length, i, more=trim(label))
    call check(error, size(buffer%ids), i, more=trim(label)//": size of ids")
    if (size(buffer%ids) == i) &
      call check_int_array(error, buffer%ids, [(5*n, n=1,i)], more=trim(label)//": earlier ids kept")
    slot = buffer%find_buffer_slot(5)
    call check(error, slot, 1, more=trim(label)//": slot of the first id")
    if (slot > 0) &
      call check_real_array(error, reshape(buffer%buffer(slot)%field(:,:), [size(test_2d(1,:,:))]), &
                            reshape(test_2d(1,:,:), [size(test_2d(1,:,:))]), &
                            more=trim(label)//": first array kept", thr=0.)
  enddo
  do i=1,nlen
    slot = buffer%find_buffer_slot(5*i)
    write(label, '(a,i0)') "final data in slot ", i
    call check(error, slot, i, more=trim(label))
    if (slot > 0) &
      call check_real_array(error, reshape(buffer%buffer(slot)%field(:,:), [size(test_2d(i,:,:))]), &
                            reshape(test_2d(i,:,:), [size(test_2d(i,:,:))]), more=trim(label), thr=0.)
  enddo
end subroutine test_grow_keeps_data_2d

!> Test storing twice under an id that already has a slot, as the piecemeal diagnostics do for
!! every column or point they post.  The same slot must be used, the buffer must not grow, and
!! the other slots must be left alone.
subroutine test_same_id_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(diag_buffer_2d) :: buffer ! The buffer being tested
  integer, parameter :: is=1, ie=2, js=3, je=6, nlen=3 ! The horizontal extents and number of slots
  real, dimension(nlen,is:ie,js:je) :: test_2d ! The arrays stored under each id [arbitrary]
  real, dimension(is:ie,js:je) :: expected ! The expected contents of the slot for id 6 [arbitrary]
  real, dimension(is:ie,js:je) :: new_2d ! An array stored a second time under id 6 [arbitrary]
  real, parameter :: marker = -42.5 ! A value written into one element of a slot [arbitrary]
  integer :: i, slot, slot_6 ! A loop index, a slot in the buffer and the slot of id 6
  character(len=40) :: label ! A description of the check

  call seed_random()
  call random_number(test_2d)
  call random_number(new_2d)
  call buffer%set_horizontal_extents(is=is, ie=ie, js=js, je=je)
  do i=1,nlen
    call buffer%store(test_2d(i,:,:), 3*i)
  enddo
  call check(error, buffer%length, nlen, more="length after storing under three ids")
  if (buffer%length /= nlen) return
  slot_6 = buffer%find_buffer_slot(6)
  call check(error, slot_6, 2, more="slot of id 6")
  if (slot_6 /= 2) return

  ! Write one element of the slot, then ask for the slot of the same id again.
  buffer%buffer(slot_6)%field(ie,je) = marker
  expected(:,:) = test_2d(2,:,:) ; expected(ie,je) = marker
  slot = buffer%check_capacity_by_id(6)
  call check(error, slot, slot_6, more="check_capacity_by_id with an id that has a slot")
  call check(error, buffer%length, nlen, more="length after check_capacity_by_id with the same id")
  call check(error, size(buffer%ids), nlen, more="size of ids after check_capacity_by_id with the same id")
  if (size(buffer%ids) == nlen) &
    call check_int_array(error, buffer%ids, [3, 6, 9], more="ids after check_capacity_by_id with the same id")
  call check_real_array(error, reshape(buffer%buffer(slot_6)%field(:,:), [size(expected)]), &
                        reshape(expected, [size(expected)]), more="slot of id 6 left alone", thr=0.)

  ! Storing again under the same id replaces the contents of the same slot.
  call buffer%store(new_2d, 6)
  call check(error, buffer%find_buffer_slot(6), slot_6, more="slot of id 6 after storing again")
  call check(error, buffer%length, nlen, more="length after storing again under id 6")
  call check_real_array(error, reshape(buffer%buffer(slot_6)%field(:,:), [size(new_2d)]), &
                        reshape(new_2d, [size(new_2d)]), more="slot of id 6 after storing again", thr=0.)
  do i=1,nlen,2
    write(label, '(a,i0)') "other slot left alone: ", i
    call check_real_array(error, reshape(buffer%buffer(i)%field(:,:), [size(test_2d(i,:,:))]), &
                          reshape(test_2d(i,:,:), [size(test_2d(i,:,:))]), more=trim(label), thr=0.)
  enddo
end subroutine test_same_id_2d

!> Test setting the extents and fill value of a 2d buffer from an array, as set_piecemeal_extents
!! does with the diagnostic masks.  Like the tracer-point masks, this array starts at index 1.
subroutine test_extents_from_array_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(diag_buffer_2d) :: buffer ! The buffer being tested
  type(diag_buffer_2d) :: buffer_no_fill ! A buffer whose extents are set without a fill value
  real, dimension(:,:), allocatable, target :: mask ! An array like a tracer-point mask [nondim]
  real, dimension(:,:), pointer :: mask_ptr ! A pointer to mask, like the masks in the diag_ctrl type [nondim]
  real, parameter :: fill_value = -123.456 ! An arbitrary fill value [arbitrary]
  integer :: n, slot ! A loop index and a slot in the buffer

  allocate(mask(1:6,1:4)) ; mask(:,:) = 1.
  mask_ptr => mask
  call buffer%set_extents_from_array(mask_ptr, fill_value)
  slot = buffer%check_capacity_by_id(2)
  slot = buffer%check_capacity_by_id(4)
  call check(error, slot, 2, more="slot of the second id")
  call check(error, buffer%length, 2, more="length")
  do n=1,2
    call check(error, lbound(buffer%buffer(slot)%field, n), lbound(mask_ptr, n), more="lbound")
    call check(error, ubound(buffer%buffer(slot)%field, n), ubound(mask_ptr, n), more="ubound")
  enddo
  call check_real_array(error, reshape(buffer%buffer(slot)%field, [size(buffer%buffer(slot)%field)]), &
                        [(fill_value, n=1,size(buffer%buffer(slot)%field))], more="fill value in a new slot", thr=0.)

  ! Without a fill value, the default of 0 is used.
  call buffer_no_fill%set_extents_from_array(mask_ptr)
  slot = buffer_no_fill%check_capacity_by_id(2)
  call check_real_array(error, reshape(buffer_no_fill%buffer(slot)%field, [size(buffer_no_fill%buffer(slot)%field)]), &
                        [(0., n=1,size(buffer_no_fill%buffer(slot)%field))], more="default fill value", thr=0.)
  deallocate(mask)
end subroutine test_extents_from_array_2d

!> Test setting the extents of a 2d buffer from an array whose lower bounds are 0, as are those of
!! the q-point masks with symmetric memory.  The buffer must have the same bounds as the array,
!! because the piecemeal diagnostics write into it with the model's indices.
subroutine test_extents_from_offset_array_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(diag_buffer_2d) :: buffer ! The buffer being tested
  real, dimension(:,:), allocatable, target :: mask ! An array like a q-point mask [nondim]
  real, dimension(:,:), pointer :: mask_ptr ! A pointer to mask, like the masks in the diag_ctrl type [nondim]
  real, parameter :: fill_value = -123.456 ! An arbitrary fill value [arbitrary]
  integer :: n, slot ! A loop index and a slot in the buffer

  allocate(mask(0:5,0:3)) ; mask(:,:) = 1.
  mask_ptr => mask
  call buffer%set_extents_from_array(mask_ptr, fill_value)
  slot = buffer%check_capacity_by_id(2)
  call check(error, slot, 1, more="slot of the first id")
  if (slot /= 1) return
  ! Known bug #225: the array is an assumed-shape dummy argument, so its lower bounds are always 1.
  do n=1,2
    call check(error, lbound(buffer%buffer(slot)%field, n), lbound(mask_ptr, n), &
               more="lbound matches the array (bug #225)")
    call check(error, ubound(buffer%buffer(slot)%field, n), ubound(mask_ptr, n), &
               more="ubound matches the array (bug #225)")
    call check(error, size(buffer%buffer(slot)%field, n), size(mask_ptr, n), more="size matches the array")
  enddo
  call check_real_array(error, reshape(buffer%buffer(slot)%field, [size(buffer%buffer(slot)%field)]), &
                        [(fill_value, n=1,size(buffer%buffer(slot)%field))], more="fill value in a new slot", thr=0.)
  deallocate(mask)
end subroutine test_extents_from_offset_array_2d

!> Ensure properties of a newly initialized 3d buffer.
subroutine test_new_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(diag_buffer_3d) :: buffer ! The buffer being tested

  call check(error, .not.allocated(buffer%buffer), "new buffer has no allocated buffer")
  call check(error, .not.allocated(buffer%ids), "new buffer has no allocated ids")
  call check(error, buffer%length == 0, "new buffer has zero length")
end subroutine test_new_3d

!> Test the growing of a 3d buffer.
subroutine test_grow_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(diag_buffer_3d) :: buffer ! The buffer being tested
  integer, parameter :: is=1, ie=2, js=3, je=6, ks=1, ke=10 ! The extents of the buffer
  integer :: i ! A loop index
  character(len=24) :: label ! A description of the check

  call buffer%set_horizontal_extents(is=is, ie=ie, js=js, je=je)
  call buffer%set_vertical_extent(ks=ks, ke=ke)
  ! Grow the buffer 3 times
  do i=1,3
    call buffer%grow()
    write(label, '(a,i0)') "grow step ", i
    call check(error, buffer%length == i, trim(label)//": length")
    call check(error, lbound(buffer%buffer(i)%field, 1) == is, trim(label)//": lbound i")
    call check(error, ubound(buffer%buffer(i)%field, 1) == ie, trim(label)//": ubound i")
    call check(error, lbound(buffer%buffer(i)%field, 2) == js, trim(label)//": lbound j")
    call check(error, ubound(buffer%buffer(i)%field, 2) == je, trim(label)//": ubound j")
    call check(error, lbound(buffer%buffer(i)%field, 3) == ks, trim(label)//": lbound k")
    call check(error, ubound(buffer%buffer(i)%field, 3) == ke, trim(label)//": ubound k")
  enddo
end subroutine test_grow_3d

!> Test that growing a new 3d buffer fills the array with a set fill value.
subroutine test_fill_value_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(diag_buffer_3d) :: buffer ! The buffer being tested
  integer, parameter :: is=1, ie=2, js=3, je=6, ks=1, ke=10 ! The extents of the buffer
  real, parameter :: fill_value = -123.456 ! An arbitrary fill value [arbitrary]
  integer :: n ! A loop index

  call buffer%set_horizontal_extents(is=is, ie=ie, js=js, je=je)
  call buffer%set_vertical_extent(ks=ks, ke=ke)
  call buffer%set_fill_value(fill_value)
  call buffer%grow()
  call check_real_array(error, reshape(buffer%buffer(1)%field, [size(buffer%buffer(1)%field)]), &
                        [(fill_value, n=1,size(buffer%buffer(1)%field))], more="3d fill value", thr=0.)
end subroutine test_fill_value_3d

!> Test storing a 3d buffer based on a unique id.
subroutine test_store_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(diag_buffer_3d) :: buffer ! The buffer being tested
  integer, parameter :: is=1, ie=2, js=3, je=6, ks=1, ke=10, nlen=3 ! The extents and number of buffers
  integer :: i, slot ! A loop index and a slot in the buffer
  real, dimension(nlen,is:ie,js:je,ks:ke) :: test_3d ! A test array [arbitrary]
  character(len=24) :: label ! A description of the check

  call seed_random()
  call random_number(test_3d)
  call buffer%set_horizontal_extents(is=is, ie=ie, js=js, je=je)
  call buffer%set_vertical_extent(ks=ks, ke=ke)

  do i=1,nlen
    call buffer%store(test_3d(i,:,:,:), i*3)
    slot = buffer%find_buffer_slot(i*3)
    write(label, '(a,i0)') "stored array ", i
    call check_real_array(error, reshape(buffer%buffer(slot)%field(:,:,:), [size(test_3d(i,:,:,:))]), &
                          reshape(test_3d(i,:,:,:), [size(test_3d(i,:,:,:))]), more=trim(label), thr=0.)
  enddo
end subroutine test_store_3d

!> Test the reuse of a 3d buffer.  Fill it first like test_store_3d.  Then loop through again, but
!! use the slots of the buffer in the following order: 2, 1, 3.
subroutine test_reuse_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(diag_buffer_3d) :: buffer ! The buffer being tested
  integer, parameter :: is=1, ie=2, js=3, je=6, ks=1, ke=10, nlen=3 ! The extents and number of buffers
  integer :: i, new_i, new_id ! A loop index, a reused slot, and the id stored in that slot
  real, dimension(nlen, is:ie, js:je, ks:ke) :: test_3d_first, test_3d_second ! Two test arrays [arbitrary]
  integer, parameter :: reorder(3) = [2,1,3] ! The order in which slots are reused
  character(len=24) :: label ! A description of the check

  call seed_random()
  call random_number(test_3d_first)
  call random_number(test_3d_second)

  call buffer%set_horizontal_extents(is=is, ie=ie, js=js, je=je)
  call buffer%set_vertical_extent(ks=ks, ke=ke)

  do i=1,nlen
    call buffer%store(test_3d_first(i,:,:,:), id=i*3)
  enddo

  do i=1,nlen
    new_i = reorder(i)
    ! id and new_id are multiplied by primes to make sure they are unique
    new_id = i*7
    call buffer%mark_available(id=reorder(i)*3)
    call buffer%store(test_3d_second(i,:,:,:), id=new_id)
    write(label, '(a,i0)') "reused slot for id ", new_id
    call check(error, buffer%find_buffer_slot(new_id) == new_i, trim(label))
    test_3d_first(new_i,:,:,:) = test_3d_second(i,:,:,:)
  enddo
  call check(error, size(buffer%ids) == 3, "number of ids after reuse")
  if (size(buffer%ids) == 3) then
    call check(error, all(buffer%ids == [14, 7, 21]), "ids after reuse")
  endif
  do i=1,nlen
    write(label, '(a,i0)') "data in slot ", i
    call check_real_array(error, reshape(buffer%buffer(i)%field(:,:,:), [size(test_3d_first(i,:,:,:))]), &
                          reshape(test_3d_first(i,:,:,:), [size(test_3d_first(i,:,:,:))]), more=trim(label), thr=0.)
  enddo
end subroutine test_reuse_3d

!> Test that the data already stored in a 3d buffer, and the ids of its slots, survive each later
!! growth of the buffer, which copies the earlier slots into a larger array of slots.
subroutine test_grow_keeps_data_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(diag_buffer_3d) :: buffer ! The buffer being tested
  integer, parameter :: is=1, ie=2, js=3, je=6, ks=1, ke=5, nlen=4 ! The extents and number of slots
  real, dimension(nlen,is:ie,js:je,ks:ke) :: test_3d ! The arrays stored under each id [arbitrary]
  integer :: i, n, slot ! Loop indices and a slot in the buffer
  character(len=40) :: label ! A description of the check

  call seed_random()
  call random_number(test_3d)
  call buffer%set_horizontal_extents(is=is, ie=ie, js=js, je=je)
  call buffer%set_vertical_extent(ks=ks, ke=ke)

  call buffer%store(test_3d(1,:,:,:), 5)
  ! Each store under a new id makes the buffer grow by one slot.
  do i=2,nlen
    call buffer%store(test_3d(i,:,:,:), 5*i)
    write(label, '(a,i0)') "after growing to length ", i
    call check(error, buffer%length, i, more=trim(label))
    call check(error, size(buffer%ids), i, more=trim(label)//": size of ids")
    if (size(buffer%ids) == i) &
      call check_int_array(error, buffer%ids, [(5*n, n=1,i)], more=trim(label)//": earlier ids kept")
    slot = buffer%find_buffer_slot(5)
    call check(error, slot, 1, more=trim(label)//": slot of the first id")
    if (slot > 0) &
      call check_real_array(error, reshape(buffer%buffer(slot)%field(:,:,:), [size(test_3d(1,:,:,:))]), &
                            reshape(test_3d(1,:,:,:), [size(test_3d(1,:,:,:))]), &
                            more=trim(label)//": first array kept", thr=0.)
  enddo
  do i=1,nlen
    slot = buffer%find_buffer_slot(5*i)
    write(label, '(a,i0)') "final data in slot ", i
    call check(error, slot, i, more=trim(label))
    if (slot > 0) &
      call check_real_array(error, reshape(buffer%buffer(slot)%field(:,:,:), [size(test_3d(i,:,:,:))]), &
                            reshape(test_3d(i,:,:,:), [size(test_3d(i,:,:,:))]), more=trim(label), thr=0.)
  enddo
end subroutine test_grow_keeps_data_3d

!> Test posting a 3d diagnostic one column at a time, as post_data_3d_by_column does: each column
!! asks check_capacity_by_id for the slot of the same id, which must not change or grow the buffer,
!! and must leave the columns already written alone.  One column is never written, like a land
!! column, and keeps the fill value.
subroutine test_same_id_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(diag_buffer_3d) :: buffer ! The buffer being tested
  real, dimension(:,:,:), allocatable, target :: mask ! An array like a tracer-point mask [nondim]
  real, dimension(:,:,:), pointer :: mask_ptr ! A pointer to mask, like the masks in the diag_ctrl type [nondim]
  real, dimension(4,3,5) :: test_3d ! The columns that are posted [arbitrary]
  real, dimension(4,3,5) :: other_3d ! An array stored under another id [arbitrary]
  real, parameter :: fill_value = -123.456 ! An arbitrary fill value [arbitrary]
  integer :: i, j, slot, first_slot ! Loop indices, a slot in the buffer and the first slot given to id 11
  logical :: same_slot ! True if every column was given the same slot

  call seed_random()
  call random_number(test_3d)
  call random_number(other_3d)
  allocate(mask(1:4,1:3,1:5)) ; mask(:,:,:) = 1.
  mask_ptr => mask
  call buffer%set_extents_from_array(mask_ptr, fill_value)
  ! Another diagnostic already holds a slot in this buffer.  The shape is checked before any data
  ! is copied, so that a buffer with the wrong extents gives a failure rather than a crash.
  slot = buffer%check_capacity_by_id(4)
  call check(error, all(shape(buffer%buffer(slot)%field) == shape(other_3d)), "shape of the slot of id 4")
  if (.not.all(shape(buffer%buffer(slot)%field) == shape(other_3d))) return
  buffer%buffer(slot)%field(:,:,:) = other_3d(:,:,:)

  first_slot = buffer%check_capacity_by_id(11)
  call check(error, first_slot, 2, more="first slot of id 11")
  if (first_slot /= 2) return
  same_slot = .true.
  do j=1,3 ; do i=1,4
    if ((i == 1) .and. (j == 1)) cycle  ! This column is never written.
    slot = buffer%check_capacity_by_id(11)
    same_slot = same_slot .and. (slot == first_slot)
    if (slot == first_slot) buffer%buffer(slot)%field(i,j,:) = test_3d(i,j,:)
  enddo ; enddo
  call check(error, same_slot, "every column of id 11 is given the same slot")
  call check(error, buffer%length, 2, more="length after posting every column")
  call check(error, size(buffer%ids), 2, more="size of ids after posting every column")
  if (size(buffer%ids) == 2) &
    call check_int_array(error, buffer%ids, [4, 11], more="ids after posting every column")

  test_3d(1,1,:) = fill_value
  call check_real_array(error, reshape(buffer%buffer(first_slot)%field, [size(test_3d)]), &
                        reshape(test_3d, [size(test_3d)]), more="every column of id 11", thr=0.)
  call check_real_array(error, reshape(buffer%buffer(1)%field, [size(other_3d)]), &
                        reshape(other_3d, [size(other_3d)]), more="slot of id 4 left alone", thr=0.)
  deallocate(mask)
end subroutine test_same_id_3d

!> Test setting the extents and fill value of a 3d buffer from an array, as set_piecemeal_extents
!! does with the diagnostic masks.  Like the tracer-point masks, this array starts at index 1.
subroutine test_extents_from_array_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(diag_buffer_3d) :: buffer ! The buffer being tested
  real, dimension(:,:,:), allocatable, target :: mask ! An array like a tracer-point mask at interfaces [nondim]
  real, dimension(:,:,:), pointer :: mask_ptr ! A pointer to mask, like the masks in the diag_ctrl type [nondim]
  real, parameter :: fill_value = -123.456 ! An arbitrary fill value [arbitrary]
  integer :: n, slot ! A loop index and a slot in the buffer

  allocate(mask(1:6,1:4,1:5)) ; mask(:,:,:) = 1.
  mask_ptr => mask
  call buffer%set_extents_from_array(mask_ptr, fill_value)
  slot = buffer%check_capacity_by_id(2)
  slot = buffer%check_capacity_by_id(4)
  call check(error, slot, 2, more="slot of the second id")
  call check(error, buffer%length, 2, more="length")
  do n=1,3
    call check(error, lbound(buffer%buffer(slot)%field, n), lbound(mask_ptr, n), more="lbound")
    call check(error, ubound(buffer%buffer(slot)%field, n), ubound(mask_ptr, n), more="ubound")
  enddo
  call check_real_array(error, reshape(buffer%buffer(slot)%field, [size(buffer%buffer(slot)%field)]), &
                        [(fill_value, n=1,size(buffer%buffer(slot)%field))], more="fill value in a new slot", thr=0.)
  deallocate(mask)
end subroutine test_extents_from_array_3d

!> Test setting the extents of a 3d buffer from an array whose first lower bound is 0, as is that
!! of the u-point masks with symmetric memory.  The buffer must have the same bounds as the array,
!! because post_data_3d_by_column writes into it with the model's indices.
subroutine test_extents_from_offset_array_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(diag_buffer_3d) :: buffer ! The buffer being tested
  real, dimension(:,:,:), allocatable, target :: mask ! An array like a u-point mask [nondim]
  real, dimension(:,:,:), pointer :: mask_ptr ! A pointer to mask, like the masks in the diag_ctrl type [nondim]
  real, parameter :: fill_value = -123.456 ! An arbitrary fill value [arbitrary]
  integer :: n, slot ! A loop index and a slot in the buffer

  allocate(mask(0:5,1:4,1:3)) ; mask(:,:,:) = 1.
  mask_ptr => mask
  call buffer%set_extents_from_array(mask_ptr, fill_value)
  slot = buffer%check_capacity_by_id(2)
  call check(error, slot, 1, more="slot of the first id")
  if (slot /= 1) return
  ! Known bug #225: the array is an assumed-shape dummy argument, so its lower bounds are always 1.
  ! With symmetric memory, a piecemeal diagnostic on u-, v- or q-point axes would then be written one
  ! face off, and out of bounds at I = IsdB.
  do n=1,3
    call check(error, lbound(buffer%buffer(slot)%field, n), lbound(mask_ptr, n), &
               more="lbound matches the array (bug #225)")
    call check(error, ubound(buffer%buffer(slot)%field, n), ubound(mask_ptr, n), &
               more="ubound matches the array (bug #225)")
    call check(error, size(buffer%buffer(slot)%field, n), size(mask_ptr, n), more="size matches the array")
  enddo
  call check_real_array(error, reshape(buffer%buffer(slot)%field, [size(buffer%buffer(slot)%field)]), &
                        [(fill_value, n=1,size(buffer%buffer(slot)%field))], more="fill value in a new slot", thr=0.)
  deallocate(mask)
end subroutine test_extents_from_offset_array_3d

!> Test that a slot that is reused after mark_available starts at the fill value, as a new slot
!! does, so that the points a piecemeal diagnostic does not write are the same on every step.
!! Known bug #226: check_capacity_by_id reuses a free slot with its previous contents, so the
!! points that are not written keep the values posted earlier, either by the same diagnostic on an
!! earlier step or by another diagnostic that shares the buffer of an axes group.
subroutine test_reuse_fill_value_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(diag_buffer_3d) :: buffer ! The buffer being tested
  real, dimension(:,:,:), allocatable, target :: mask ! An array like a tracer-point mask [nondim]
  real, dimension(:,:,:), pointer :: mask_ptr ! A pointer to mask, like the masks in the diag_ctrl type [nondim]
  real, dimension(3,2,4) :: step_1, step_2 ! The values posted on two steps [arbitrary]
  real, dimension(3,2,4) :: expected ! The expected contents of the reused slot [arbitrary]
  real, parameter :: fill_value = -123.456 ! An arbitrary fill value [arbitrary]
  integer :: i, j, k, slot ! Loop indices and a slot in the buffer

  call seed_random()
  call random_number(step_1)
  call random_number(step_2)
  allocate(mask(1:3,1:2,1:4)) ; mask(:,:,:) = 1.
  mask_ptr => mask

  ! One diagnostic posted point by point, writing every point on the first step but only the top two
  ! layers on the second, after the first step has been posted and its slot marked available.
  call buffer%set_extents_from_array(mask_ptr, fill_value)
  slot = buffer%check_capacity_by_id(7)
  call check(error, all(shape(buffer%buffer(slot)%field) == shape(step_1)), "shape of the slot of id 7")
  if (.not.all(shape(buffer%buffer(slot)%field) == shape(step_1))) return
  do k=1,4 ; do j=1,2 ; do i=1,3
    buffer%buffer(slot)%field(i,j,k) = step_1(i,j,k)
  enddo ; enddo ; enddo
  call buffer%mark_available(7)
  slot = buffer%check_capacity_by_id(7)
  call check(error, slot, 1, more="slot reused on the second step")
  call check(error, buffer%length, 1, more="length on the second step")
  if (slot /= 1) return
  expected(:,:,:) = fill_value
  do k=1,2 ; do j=1,2 ; do i=1,3
    buffer%buffer(slot)%field(i,j,k) = step_2(i,j,k)
    expected(i,j,k) = step_2(i,j,k)
  enddo ; enddo ; enddo
  call check_real_array(error, reshape(buffer%buffer(slot)%field, [size(expected)]), &
                        reshape(expected, [size(expected)]), &
                        more="points not written on the second step have the fill value (bug #226)", thr=0.)

  ! Two diagnostics that share the buffer of one axes group: the second one reuses the slot of the
  ! first after it has been posted, but writes only the columns with i = 1.
  call buffer%mark_available(7)
  slot = buffer%check_capacity_by_id(3)
  buffer%buffer(slot)%field(:,:,:) = step_1(:,:,:)
  call buffer%mark_available(3)
  slot = buffer%check_capacity_by_id(8)
  call check(error, slot, 1, more="slot reused by another id")
  call check(error, buffer%length, 1, more="length after reuse by another id")
  if (slot /= 1) return
  expected(:,:,:) = fill_value
  do j=1,2
    buffer%buffer(slot)%field(1,j,:) = step_2(1,j,:)
    expected(1,j,:) = step_2(1,j,:)
  enddo
  call check_real_array(error, reshape(buffer%buffer(slot)%field, [size(expected)]), &
                        reshape(expected, [size(expected)]), &
                        more="points not written by another id have the fill value (bug #226)", thr=0.)
  deallocate(mask)
end subroutine test_reuse_fill_value_3d

end module MOM_diag_buffers_tests
