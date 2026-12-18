! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the extended fixed point sums of MOM_coms: the sums of 1-d, 2-d and 3-d arrays with the options to
!! return error codes instead of stopping, to skip the overflow checks, to sum on one PE or to undo a scaling, the
!! sums by layer, the non-reproducing sums that return extended fixed point values, the arithmetic on extended
!! fixed point numbers, the sums of extended fixed point numbers across PEs and the flag for overflows that the
!! module keeps.
!!
!! Most of the values that are summed are multiples of 1/8 of modest size, so that every sum is exact and equals the
!! sum that is worked out here by hand in an order that differs from the order of the sums of the module.  The tests
!! hold on any number of PEs: every PE sums the same values unless a test says otherwise, so a sum across the PEs is
!! the number of PEs times the sum on one PE.
!!
!! The error codes that the sums return are the sum of these bits, which the source does not document:
!!   1 - the largest magnitude of the values is too large to be summed safely on this many PEs (3-d sums only),
!!   2 - an overflow, either of a value that has no extended fixed point form or of the sum of the values,
!!   4 - a NaN among the values.
module MOM_coms_more_tests

use MOM_coms, only : reproducing_sum, reproducing_sum_EFP, EFP_type, EFP_to_real, real_to_EFP, EFP_real_diff
use MOM_coms, only : EFP_sum_across_PEs, EFP_plus, EFP_minus, query_EFP_overflow_error, reset_EFP_overflow_error
use MOM_coms, only : operator(+), operator(-), assignment(=)
use MOM_coms, only : MOM_infra_init, MOM_infra_end, num_PEs, PE_here, root_PE, sum_across_PEs
use MOM_testdrive_utils, only : check, check_real, check_real_array, set_failure_hook, remove_file, to_string
use iso_fortran_env, only : int64
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, coms_more_tests_init, coms_more_tests_end

logical :: made_input_nml = .false. !< True if coms_more_tests_init created input.nml, which is then removed
logical :: infra_started = .false.  !< True once MPI and FMS have been started

!> The real value of the unit of the first, most significant, of the integers of an extended fixed point
!! number, 2**92 [nondim]
real, parameter :: top_unit = 2.0**92

contains

!> Collect the tests of the sums
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("extended fixed point sums of 1-d arrays", test_efp_1d), &
      new_unittest("extended fixed point sums of 2-d arrays", test_efp_2d), &
      new_unittest("sums of 2-d arrays that are not reproducing", test_sum_2d_plain), &
      new_unittest("sums of 3-d arrays, by layer and with error codes", test_sum_3d), &
      new_unittest("conversion and arithmetic of extended fixed point numbers", test_efp_arithmetic), &
      new_unittest("the module's flag for overflows", test_overflow_flag), &
      new_unittest("sums of extended fixed point numbers across PEs", test_efp_across_PEs) &
      ]
end subroutine collect_tests

!> Start MPI and FMS, which the sums across PEs need.  FMS requires the file input.nml to exist, but an empty one
!! is enough.  An existing file is left alone and is not removed at the end.  MPI is not running yet, so every PE
!! does this, and several PEs may find that the file is missing; status="replace" lets all of them write the same
!! empty file.  No other files are written.
subroutine coms_more_tests_init()
  integer :: io_unit ! A file unit for creating input.nml
  integer :: n_made  ! The number of PEs that created input.nml

  inquire(file="input.nml", exist=made_input_nml)
  made_input_nml = .not.made_input_nml
  if (made_input_nml) then
    open(newunit=io_unit, file="input.nml", status="replace", action="write")
    close(io_unit)
  endif

  call MOM_infra_init()
  infra_started = .true.
  ! The root PE removes input.nml at the end if any PE created it.
  n_made = 0 ; if (made_input_nml) n_made = 1
  call sum_across_PEs(n_made)
  made_input_nml = (n_made > 0)
  ! If a test fails, MPI and FMS are stopped before the program stops.
  call set_failure_hook(coms_more_tests_end)
end subroutine coms_more_tests_init

!> Remove the input.nml file created to start FMS and stop MPI and FMS.
subroutine coms_more_tests_end()
  if (.not.infra_started) return
  if (PE_here() == root_PE()) then ! The file can only be removed once, so this is done on the root PE.
    if (made_input_nml) call remove_file("input.nml")
  endif
  call MOM_infra_end()
  infra_started = .false.
end subroutine coms_more_tests_end

!> A quiet NaN, created without arithmetic [a]
real function nan_value()
  nan_value = transfer(9221120237041090560_int64, 1.0)
end function nan_value

!> The number of PEs, as a real number [nondim]
real function npes()
  npes = real(num_PEs())
end function npes

!> The position of this PE in the list of PEs, counting from 1 for the root PE, as a real number [nondim]
real function pe_number()
  pe_number = real(PE_here() - root_PE() + 1)
end function pe_number

!> The largest magnitude that a value can have before the reproducing sums on this many PEs report it, which is
!! the unit of the first integer of an extended fixed point number times the bound on that integer, huge/num_PEs,
!! that keeps its sum across the PEs from overflowing [a]
real function per_PE_limit()
  per_PE_limit = top_unit * real(huge(1_int64) / int(num_PEs(), int64))
end function per_PE_limit

!> Sums of 1-d arrays in extended fixed point format, which can be scaled, skip the check for overflow,
!! be done on one PE and report errors with a code
subroutine test_efp_1d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EFP_type) :: e
  real :: a(5) ! The values that are summed [a]
  real :: v(4) ! Values whose sum in floating point depends on the order of the terms [a]
  real :: big(4) ! Values that are too large to be summed [a]
  real :: fwd, bwd ! Floating point sums of v from the first term and from the last term [a]
  integer :: i, err

  a = [1.5, 2.25, -0.75, 1024.0, 0.125]
  ! The sum 1027.125 does not depend on the order of the terms.  Every PE has the same values.
  e = reproducing_sum_EFP(a)
  call check_real(error, EFP_to_real(e), 1027.125*npes(), more="sum of a 1-d array", thr=0.0)
  e = reproducing_sum_EFP(a(5:1:-1))
  call check_real(error, EFP_to_real(e), 1027.125*npes(), more="sum of a 1-d array in the opposite order", thr=0.0)

  ! In floating point, the sum of these values depends on the order of the terms, as 1e16 + 1 rounds to 1e16.
  v = [1.0e16, 1.0, -1.0e16, 1.0]
  fwd = 0.0 ; do i=1,4 ; fwd = fwd + v(i) ; enddo
  bwd = 0.0 ; do i=4,1,-1 ; bwd = bwd + v(i) ; enddo
  call check(error, (fwd == 1.0) .and. (bwd == 0.0), .true., &
             more="the floating point sums of the order-sensitive values differ: "//to_string(fwd)//" "//to_string(bwd))
  e = reproducing_sum_EFP(v)
  call check_real(error, EFP_to_real(e), 2.0*npes(), more="exact sum of order-sensitive values", thr=0.0)
  e = reproducing_sum_EFP(v(4:1:-1))
  call check_real(error, EFP_to_real(e), 2.0*npes(), &
                  more="exact sum of order-sensitive values in the opposite order", thr=0.0)

  e = reproducing_sum_EFP(a, overflow_check=.false.)
  call check_real(error, EFP_to_real(e), 1027.125*npes(), &
                  more="sum of a 1-d array without checking for overflow", thr=0.0)
  e = reproducing_sum_EFP(a, only_on_PE=.true.)
  call check_real(error, EFP_to_real(e), 1027.125, more="sum of a 1-d array on one PE", thr=0.0)
  ! With values that differ between PEs, the sum on one PE is that PE's own sum.
  e = reproducing_sum_EFP(pe_number()*a, only_on_PE=.true.)
  call check_real(error, EFP_to_real(e), 1027.125*pe_number(), &
                  more="sum on one PE of a 1-d array that differs between PEs", thr=0.0)
  e = reproducing_sum_EFP(pe_number()*a)
  call check_real(error, EFP_to_real(e), 1027.125*(0.5*npes()*(npes() + 1.0)), &
                  more="sum across PEs of a 1-d array that differs between PEs", thr=0.0)
  e = reproducing_sum_EFP(a, unscale=0.5)
  call check_real(error, EFP_to_real(e), 513.5625*npes(), &
                  more="sum of a 1-d array with the scaling undone by 0.5", thr=0.0)
  e = reproducing_sum_EFP(a, overflow_check=.false., unscale=4.0)
  call check_real(error, EFP_to_real(e), 4108.5*npes(), &
                  more="sum of a 1-d array with the scaling undone by 4, without checking for overflow", thr=0.0)

  ! With an error code, nothing stops and the result is zero for a sum that fails.  The 1-d and 2-d sums only
  ! report overflows (2) and NaNs (4), not the magnitude of the largest value (1).
  e = reproducing_sum_EFP(a, err=err)
  call check(error, err, 0, more="no error code for a sum that works")
  call check_real(error, EFP_to_real(e), 1027.125*npes(), more="sum of a 1-d array with an error code", thr=0.0)
  e = reproducing_sum_EFP([1.0, nan_value()], err=err)
  call check(error, err, 4, more="a NaN in a 1-d array is reported with the code 4")
  call check_real(error, EFP_to_real(e), 0.0, more="the sum of a 1-d array with a NaN is zero", thr=0.0)
  e = reproducing_sum_EFP([1.0e50, 1.0], err=err)
  call check(error, err, 2, more="a value in a 1-d array that is too large is reported with the code 2")
  call check_real(error, EFP_to_real(e), 0.0, more="the sum of a 1-d array that overflows is zero", thr=0.0)

  ! Each of these values has an extended fixed point form, as it is below 2**92 * huge(1_int64) (about 2**155,
  ! max_efp_float in MOM_coms.F90), but their sum, 2**156, is too large to be represented.  The first integers of
  ! their extended fixed point forms, 2**62 each, are added in increment_block_ints (MOM_coms.F90 L836) with no
  ! guard against the overflow of a 64-bit integer, so the sum of the four wraps around to exactly 0.  The check of
  ! the sum in carry_overflow (L937) then sees 0 and reports nothing, so the sum is silently zero with err = 0 on
  ! any number of PEs.  The overflow should be reported with the code 2.
  big(:) = 2.0**154
  e = reproducing_sum_EFP(big, err=err)
  call check(error, err, 2, &
             more="an overflow of the sum of values that can each be represented is reported (bug #212)")
end subroutine test_efp_1d

!> Sums of 2-d arrays in extended fixed point format over sub-arrays, with options and error codes
subroutine test_efp_2d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EFP_type) :: e
  real :: a(4,3) ! The values that are summed [a]
  real :: s_all, s_sub ! The sums on one PE of all the values and of those of the sub-array [a]
  integer :: i, j, err

  s_all = 0.0 ; s_sub = 0.0
  do j=1,3 ; do i=1,4
    a(i,j) = 0.125 * real(i + 7*j) - 1.0
  enddo ; enddo
  do i=1,4 ; do j=1,3 ; s_all = s_all + a(i,j) ; enddo ; enddo
  do j=2,3 ; do i=2,3 ; s_sub = s_sub + a(i,j) ; enddo ; enddo

  e = reproducing_sum_EFP(a)
  call check_real(error, EFP_to_real(e), s_all*npes(), more="sum of a 2-d array", thr=0.0)
  e = reproducing_sum_EFP(a, isr=2, ier=3, jsr=2, jer=3)
  call check_real(error, EFP_to_real(e), s_sub*npes(), more="sum of a part of a 2-d array", thr=0.0)
  e = reproducing_sum_EFP(a, isr=2, ier=3, jsr=2, jer=3, only_on_PE=.true.)
  call check_real(error, EFP_to_real(e), s_sub, more="sum on one PE of a part of a 2-d array", thr=0.0)
  e = reproducing_sum_EFP(pe_number()*a, only_on_PE=.true.)
  call check_real(error, EFP_to_real(e), s_all*pe_number(), &
                  more="sum on one PE of a 2-d array that differs between PEs", thr=0.0)
  e = reproducing_sum_EFP(a, overflow_check=.false.)
  call check_real(error, EFP_to_real(e), s_all*npes(), &
                  more="sum of a 2-d array without checking for overflow", thr=0.0)
  e = reproducing_sum_EFP(a, overflow_check=.false., unscale=0.25, err=err)
  call check(error, err, 0, more="no error code for a 2-d sum that works")
  call check_real(error, EFP_to_real(e), 0.25*s_all*npes(), more="2-d sum without the check and with a scale", &
                  thr=0.0)
  a(2,2) = nan_value()
  e = reproducing_sum_EFP(a, err=err)
  call check(error, err, 4, more="a NaN in a 2-d array is reported with the code 4")
  call check_real(error, EFP_to_real(e), 0.0, more="the sum of a 2-d array with a NaN is zero", thr=0.0)
  a(2,2) = 1.0e50
  e = reproducing_sum_EFP(a, err=err)
  call check(error, err, 2, more="a value in a 2-d array that is too large is reported with the code 2")
  call check_real(error, EFP_to_real(e), 0.0, more="the sum of a 2-d array that overflows is zero", thr=0.0)
end subroutine test_efp_2d

!> Sums of 2-d arrays that are not done in a reproducing way, which can also return the extended fixed point value
subroutine test_sum_2d_plain(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EFP_type) :: e
  real :: a(3,3) ! The values that are summed [a]
  real :: s      ! The sum of the values on one PE [a]
  real :: r      ! A sum that is returned [a]
  integer :: i, j, err

  s = 0.0
  do j=1,3 ; do i=1,3
    a(i,j) = 0.5 * real(i - j) + 0.125 * real(i*j)
  enddo ; enddo
  do j=1,3 ; do i=1,3 ; s = s + a(i,j) ; enddo ; enddo

  call check_real(error, reproducing_sum(a, reproducing=.false.), s*npes(), more="non-reproducing sum", thr=0.0)
  call check_real(error, reproducing_sum(a, reproducing=.false., only_on_PE=.true.), s, &
                  more="non-reproducing sum on one PE", thr=0.0)
  call check_real(error, reproducing_sum(pe_number()*a, reproducing=.false., only_on_PE=.true.), s*pe_number(), &
                  more="non-reproducing sum on one PE of an array that differs between PEs", thr=0.0)
  call check_real(error, reproducing_sum(a, reproducing=.false., unscale=2.0), s*npes(), &
                  more="non-reproducing sum with a scale is returned in the units of the array", thr=0.0)
  call check_real(error, reproducing_sum(a, reproducing=.false., EFP_sum=e, err=err), s*npes(), &
                  more="non-reproducing sum with the extended fixed point value", thr=0.0)
  call check_real(error, EFP_to_real(e), s*npes(), &
                  more="the extended fixed point value of a non-reproducing sum", thr=0.0)
  call check(error, err, 0, more="no error code for a non-reproducing sum that works")
  call check_real(error, reproducing_sum(a, reproducing=.false., EFP_sum=e), s*npes(), &
                  more="non-reproducing sum with the extended fixed point value and no error code", thr=0.0)

  ! With unscale, the reproducing sum returns its result in the scaled units of the array, but its extended fixed
  ! point value holds the sum of the values with the scaling undone (unscale*array): it is the value from
  ! reproducing_EFP_sum_2d (MOM_coms.F90 L398 and L400), and the 3-d sums do the same (L594, with only the real
  ! sums rescaled at L602-609; see test_sum_3d).
  r = reproducing_sum(a, unscale=2.0, EFP_sum=e)
  call check_real(error, r, s*npes(), more="reproducing 2-d sum with a scale is in the units of the array", thr=0.0)
  call check_real(error, EFP_to_real(e), 2.0*s*npes(), &
                  more="the extended fixed point value of a reproducing 2-d sum holds the unscaled sum", thr=0.0)
  ! The non-reproducing sum should only change how the sum is done, and the debugging output at L430 writes
  ! sum*descale next to the integers of this value, but its extended fixed point value is made from sum
  ! (L414 and L426), which has been rescaled to the units of the array at L408.  So with unscale=2 it holds half
  ! of what the reproducing sum returns.
  r = reproducing_sum(a, reproducing=.false., unscale=2.0, EFP_sum=e)
  call check_real(error, r, s*npes(), more="non-reproducing 2-d sum with a scale is in the units of the array", &
                  thr=0.0)
  call check_real(error, EFP_to_real(e), 2.0*s*npes(), &
                  more="the extended fixed point value of a non-reproducing sum holds the unscaled sum "// &
                       "(bug #211)", thr=0.0)
  ! For the same reason, the check for overflow at L414 is applied to the scaled sum, not to the unscaled sum that
  ! the extended fixed point value should hold.  Here the unscaled value, 1e50, is too large to be represented,
  ! which the reproducing sum reports, but the non-reproducing sum does not.
  a(2,2) = 1.0e40
  r = reproducing_sum(a, unscale=1.0e10, err=err)
  call check(error, err, 2, more="an unscaled value in a reproducing 2-d sum that is too large is reported")
  r = reproducing_sum(a, reproducing=.false., unscale=1.0e10, EFP_sum=e, err=err)
  call check(error, err, 2, &
             more="an unscaled sum that is too large is reported by the non-reproducing sum (bug #211)")

  ! The non-reproducing sum reports an overflow or a NaN in the sum with an error code
  a(2,2) = 1.0e50
  r = reproducing_sum(a, reproducing=.false., EFP_sum=e, err=err)
  call check(error, err, 2, more="an overflow in a non-reproducing sum is reported with the code 2")
  a(2,2) = nan_value()
  r = reproducing_sum(a, reproducing=.false., EFP_sum=e, err=err)
  call check(error, err, 4, more="a NaN in a non-reproducing sum is reported with the code 4")
end subroutine test_sum_2d_plain

!> Sums of 3-d arrays: by layer, with the layer sums in extended fixed point format, and with error codes
subroutine test_sum_3d(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EFP_type) :: e, el(3)
  real :: a(3,2,3) ! The values that are summed [a]
  real :: layer(3) ! The sums of the layers on one PE [a]
  real :: sums(3) ! The sums of the layers that the routine returns [a]
  real :: s ! The sum of all of the values on one PE [a]
  real :: part ! The sum of a part of the values on one PE [a]
  real :: r ! A sum that is returned [a]
  real :: near(2,1,1) ! Two values near the largest that can be summed on this many PEs [a]
  integer :: i, j, k, err

  layer(:) = 0.0
  do k=1,3 ; do j=1,2 ; do i=1,3
    a(i,j,k) = 0.125 * real(i + 3*j + 11*k) - 2.0
  enddo ; enddo ; enddo
  do k=1,3 ; do j=1,2 ; do i=1,3 ; layer(k) = layer(k) + a(i,j,k) ; enddo ; enddo ; enddo
  s = (layer(1) + layer(2)) + layer(3)
  part = 0.0
  do k=1,3 ; do i=2,3 ; part = part + a(i,1,k) ; enddo ; enddo

  call check_real(error, reproducing_sum(a), s*npes(), more="sum of a 3-d array", thr=0.0)
  call check_real(error, reproducing_sum(a, unscale=2.0), s*npes(), &
                  more="sum of a 3-d array with a scale is returned in the units of the array", thr=0.0)
  call check_real(error, reproducing_sum(a, unscale=2.0, EFP_sum=e), s*npes(), &
                  more="sum of a 3-d array with a scale and the extended fixed point sum", thr=0.0)
  call check_real(error, EFP_to_real(e), 2.0*s*npes(), &
                  more="the extended fixed point sum of a 3-d array holds the unscaled sum", thr=0.0)
  call check_real(error, reproducing_sum(a, isr=2, ier=3, jsr=1, jer=1), part*npes(), &
                  more="sum of a part of a 3-d array", thr=0.0)
  call check_real(error, reproducing_sum(a, sums=sums, EFP_sum=e, EFP_lay_sums=el), s*npes(), &
                  more="sum of a 3-d array with the sums of its layers", thr=0.0)
  call check_real_array(error, sums, layer*npes(), more="the sums of the layers", thr=0.0)
  call check_real(error, EFP_to_real(e), s*npes(), &
                  more="the extended fixed point sum of a 3-d array with layer sums", thr=0.0)
  call check_real(error, EFP_to_real(el(2)), layer(2)*npes(), &
                  more="the extended fixed point sum of one layer", thr=0.0)
  call check_real(error, reproducing_sum(a, sums=sums, unscale=0.5, err=err), s*npes(), &
                  more="sum of a 3-d array with the sums of its layers and a scale", thr=0.0)
  call check_real_array(error, sums, layer*npes(), more="the sums of the layers with a scale", thr=0.0)
  call check(error, err, 0, more="no error code for a sum of layers that works")
  call check_real(error, reproducing_sum(a, EFP_lay_sums=el, only_on_PE=.true.), s, &
                  more="sum of a 3-d array on one PE with the extended fixed point sums of the layers", thr=0.0)
  call check_real(error, EFP_to_real(el(3)), layer(3), more="the extended fixed point sum of the last layer", thr=0.0)
  call check_real(error, reproducing_sum(pe_number()*a, only_on_PE=.true.), s*pe_number(), &
                  more="sum on one PE of a 3-d array that differs between PEs", thr=0.0)
  call check_real(error, reproducing_sum(a, err=err), s*npes(), more="sum of a 3-d array with an error code", thr=0.0)
  call check(error, err, 0, more="no error code for a 3-d sum that works")

  ! Values with 3/8 of the largest magnitude that can be summed on this many PEs, whose sum across the PEs
  ! (3/4 of the bound on each PE times the number of PEs) can still be represented
  near(:,1,1) = 0.375 * per_PE_limit()
  call check_real(error, reproducing_sum(near, err=err), 0.75*per_PE_limit()*npes(), &
                  more="sum of values near the largest that can be summed on this many PEs")
  call check(error, err, 0, more="no error code for a sum of values near the largest that can be summed")
  ! With 3/4 of the largest magnitude, each value can be summed, but their sum on one PE is too large to be summed
  ! across the PEs, which is reported with the code 2 alone.  On one PE the sum would overflow a 64-bit integer
  ! instead (see test_efp_1d), so this is only checked on several PEs.
  if (num_PEs() > 1) then
    near(:,1,1) = 0.75 * per_PE_limit()
    r = reproducing_sum(near, err=err)
    call check(error, err, 2, more="a sum on one PE that is too large to be summed across PEs has the code 2")
    r = reproducing_sum(near, sums=sums(1:1), err=err)
    call check(error, err, 2, more="a sum of a layer on one PE that is too large has the code 2")
  endif

  ! Errors are reported with codes, and the sums that fail are zero.  A value that is too large is reported both
  ! because of its magnitude (1) and as an overflow (2).
  a(2,1,2) = nan_value()
  r = reproducing_sum(a, err=err)
  call check(error, err, 4, more="a NaN in a 3-d array is reported with the code 4")
  call check_real(error, r, 0.0, more="the sum of a 3-d array with a NaN is zero", thr=0.0)
  r = reproducing_sum(a, sums=sums, err=err)
  call check(error, err, 4, more="a NaN in a 3-d array with layer sums is reported with the code 4")
  call check_real_array(error, sums, [0.0, 0.0, 0.0], more="the layer sums with a NaN are zero", thr=0.0)
  a(2,1,2) = 1.0e50
  r = reproducing_sum(a, err=err)
  call check(error, err, 3, more="a value in a 3-d array that is too large is reported with the code 3")
  call check_real(error, r, 0.0, more="the sum of a 3-d array that overflows is zero", thr=0.0)
  r = reproducing_sum(a, sums=sums, err=err)
  call check(error, err, 3, more="a value that is too large with layer sums is reported with the code 3")
  call check_real_array(error, sums, [0.0, 0.0, 0.0], more="the layer sums that overflow are zero", thr=0.0)
end subroutine test_sum_3d

!> Conversion of reals to extended fixed point numbers and their arithmetic
subroutine test_efp_arithmetic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EFP_type) :: x, y, z
  logical :: over, isnan

  x = real_to_EFP(5.5) ; y = real_to_EFP(2.25)
  call check_real(error, EFP_real_diff(x, y), 3.25, more="the difference of two extended fixed point numbers", thr=0.0)
  z = x - y
  call check_real(error, EFP_to_real(z), 3.25, more="the difference as an operator", thr=0.0)
  z = x + y
  call check_real(error, EFP_to_real(z), 7.75, more="the sum as an operator", thr=0.0)
  z = EFP_plus(x, y) ; call check_real(error, EFP_to_real(z), 7.75, more="the sum as a function", thr=0.0)
  z = EFP_minus(y, x) ; call check_real(error, EFP_to_real(z), -3.25, more="the difference as a function", thr=0.0)
  call check_real(error, EFP_real_diff(y, x), -3.25, more="the difference of two numbers is antisymmetric", thr=0.0)
  ! Sums that carry between the integers of the extended fixed point numbers
  x = real_to_EFP(2.0**46 - 0.5) ; y = real_to_EFP(0.75) ; z = x + y
  call check_real(error, EFP_to_real(z), 2.0**46 + 0.25, more="a sum that carries into the next integer", thr=0.0)
  x = real_to_EFP(-3.0*2.0**50) ; y = real_to_EFP(0.5) ; z = x + y
  call check_real(error, EFP_to_real(z), -3.0*2.0**50 + 0.5, &
                  more="a sum of numbers of opposite signs and different magnitudes", thr=0.0)

  ! Values that cannot be represented are flagged and not stopped on when the flags are asked for
  over = .false. ; isnan = .false.
  z = real_to_EFP(nan_value(), overflow=over, is_NaN=isnan)
  call check(error, isnan, .true., more="a NaN is flagged by real_to_EFP")
  over = .false. ; isnan = .false.
  z = real_to_EFP(1.0e50, overflow=over, is_NaN=isnan)
  call check(error, over, .true., more="a value that is too large is flagged by real_to_EFP")
  call check(error, isnan, .false., more="a value that is too large is not a NaN")
  over = .false.
  z = real_to_EFP(3.0, overflow=over)
  call check(error, over, .false., more="a value that can be represented is not flagged")
  call check_real(error, EFP_to_real(z), 3.0, more="a value that is converted and converted back", thr=0.0)
end subroutine test_efp_arithmetic

!> The module's flag for overflows, which the arithmetic on extended fixed point numbers sets, can be queried and
!! reset.  Every reproducing sum and every sum across PEs clears the flag when it starts (MOM_coms.F90 L182, L274,
!! L413, L518, L566, L1115 and L1166), as it uses the flag for its own overflows, so the flag only reports the
!! overflows since the last of these sums.  This is how the source is written, so it is checked here.
subroutine test_overflow_flag(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EFP_type) :: x, y, z, e
  real :: big ! A value that can be represented, but twice which cannot be [a]
  integer :: err

  ! 0.75 * 2**138 can be converted, as it is below 2**46 * 2**92, but twice it is not.
  big = 0.75 * 2.0**138
  call reset_EFP_overflow_error()
  call check(error, query_EFP_overflow_error(), .false., more="the overflow flag is reset")
  x = real_to_EFP(big) ; y = real_to_EFP(-big)
  call check(error, query_EFP_overflow_error(), .false., more="the overflow flag is not set by conversions")
  z = x + y
  call check(error, query_EFP_overflow_error(), .false., more="the overflow flag is not set by a sum that works")
  z = x + x
  call check(error, query_EFP_overflow_error(), .true., more="the overflow flag is set by a sum that overflows")
  call reset_EFP_overflow_error()
  call check(error, query_EFP_overflow_error(), .false., more="the overflow flag is reset after an overflow")
  z = x - y
  call check(error, query_EFP_overflow_error(), .true., &
             more="the overflow flag is set by a difference that overflows")
  z = x - x
  call check(error, query_EFP_overflow_error(), .true., &
             more="the overflow flag stays set through arithmetic that works")
  ! The flag is cleared by a reproducing sum, here one that works.
  e = reproducing_sum_EFP([1.0, 2.0])
  call check(error, query_EFP_overflow_error(), .false., more="the overflow flag is cleared by a reproducing sum")
  ! The flag is set by a reproducing sum that overflows and reports it with an error code.
  e = reproducing_sum_EFP([1.0e50, 1.0], err=err)
  call check(error, query_EFP_overflow_error(), .true., more="the overflow flag is set by a sum that overflows")
  call reset_EFP_overflow_error()
  call check(error, query_EFP_overflow_error(), .false., more="the overflow flag is reset after a sum")
end subroutine test_overflow_flag

!> Sums of extended fixed point numbers across PEs, with their error flags and the overflow argument, which
!! keeps its value unless the sum overflows
subroutine test_efp_across_PEs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(EFP_type) :: x, list(2)
  real :: v ! A value that, on more than one PE, is too large to be summed across the PEs [a]
  logical :: over, errs(2), err_val
  integer :: err

  list(1) = real_to_EFP(1.25) ; list(2) = real_to_EFP(-0.5*pe_number())
  call EFP_sum_across_PEs(list, 2, errors=errs)
  call check(error, any(errs), .false., more="no errors in the sums of a list across PEs")
  call check_real(error, EFP_to_real(list(1)), 1.25*npes(), more="the first sum of a list across PEs", thr=0.0)
  call check_real(error, EFP_to_real(list(2)), -0.25*npes()*(npes() + 1.0), &
                  more="the second sum of a list across PEs, which differs between PEs", thr=0.0)
  ! The overflow argument keeps its value, whatever that is, if nothing overflows.
  list(1) = real_to_EFP(1.25) ; list(2) = real_to_EFP(-0.5)
  over = .true.
  call EFP_sum_across_PEs(list, 2, overflow=over)
  call check(error, over, .true., more="the overflow argument of a list sum that works keeps the value true")
  over = .false.
  call EFP_sum_across_PEs(list, 2, overflow=over)
  call check(error, over, .false., more="the overflow argument of a list sum that works keeps the value false")

  x = real_to_EFP(0.75*pe_number())
  call EFP_sum_across_PEs(x, error=err_val)
  call check(error, err_val, .false., more="no error in the sum of a value across PEs")
  call check_real(error, EFP_to_real(x), 0.375*npes()*(npes() + 1.0), &
                  more="the sum of a value that differs between PEs across PEs", thr=0.0)
  x = real_to_EFP(0.75)
  over = .true.
  call EFP_sum_across_PEs(x, overflow=over)
  call check(error, over, .true., more="the overflow argument of a sum that works keeps the value true")
  over = .false.
  call EFP_sum_across_PEs(x, overflow=over)
  call check(error, over, .false., more="the overflow argument of a sum that works keeps the value false")
  call check_real(error, EFP_to_real(x), 0.75*npes()*npes(), more="the sum of a value across PEs twice", thr=0.0)

  ! A value with 3/4 of the largest magnitude that can be summed on this many PEs is summed on each PE, which works,
  ! but on more than one PE its sum across the PEs is too large, which is reported.  On one PE the sum across PEs
  ! is the value itself.
  v = 0.75 * per_PE_limit()
  x = reproducing_sum_EFP([v], only_on_PE=.true., err=err)
  call check(error, err, 0, more="a value near the largest that can be summed on one PE is summed")
  call EFP_sum_across_PEs(x, error=err_val)
  call check(error, err_val, (num_PEs() > 1), more="an overflow of a sum of a value across PEs is reported")
  if (num_PEs() == 1) call check_real(error, EFP_to_real(x), v, more="the sum of a large value on one PE", thr=0.0)
  x = reproducing_sum_EFP([v], only_on_PE=.true.)
  over = .false.
  call EFP_sum_across_PEs(x, overflow=over)
  call check(error, over, (num_PEs() > 1), more="an overflow of a sum across PEs sets the overflow argument")
  call check(error, query_EFP_overflow_error(), (num_PEs() > 1), &
             more="an overflow of a sum across PEs sets the module's overflow flag")
  ! The sum that overflows comes first, so that its error is not carried over to the next sum of the list.
  list(1) = reproducing_sum_EFP([v], only_on_PE=.true.) ; list(2) = real_to_EFP(1.25)
  over = .false.
  call EFP_sum_across_PEs(list, 2, errors=errs, overflow=over)
  call check(error, errs(1), (num_PEs() > 1), more="an overflow of a sum of a list across PEs is reported")
  call check(error, errs(2), .false., more="no error in the sum of a list across PEs after a sum that overflows")
  call check(error, over, (num_PEs() > 1), more="an overflow of a list sum across PEs sets the overflow argument")
  call check_real(error, EFP_to_real(list(2)), 1.25*npes(), &
                  more="the sum of a list across PEs whose other sum overflows", thr=0.0)
end subroutine test_efp_across_PEs

end module MOM_coms_more_tests
