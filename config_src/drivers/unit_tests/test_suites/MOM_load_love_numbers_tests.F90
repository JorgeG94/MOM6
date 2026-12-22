! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the stored load Love numbers.
module MOM_load_love_numbers_tests

use MOM_load_love_numbers, only : get_love_numbers, lmax, h_CM, l_CM, k_CM
use testdrive, only : error_type, new_unittest, skip_test, unittest_type
use MOM_testdrive_utils, only : check, check_real, check_real_array

use, intrinsic :: iso_fortran_env, only : int64

implicit none ; private

public :: collect_tests

! Reference degree 1 Love numbers in the CF frame [nondim].  These are the results of the conversion in
! get_love_numbers as compiled, not the exact values of the conversion of the decimal table entries (k1_ref, for
! example, is about 25 ULP from 0.0260137818, as k_love(1) comes from a cancellation against 1).  They are compared
! with an absolute tolerance of a few ULP of 1 for that reason.
real, parameter :: h1_ref = -0.25986397620000001 !< The degree 1 h in the CF frame [nondim]
real, parameter :: l1_ref = 0.12993198810000001  !< The degree 1 l in the CF frame [nondim]
real, parameter :: k1_ref = 0.026013781799999913 !< The degree 1 k in the CF frame [nondim]

contains

!> Collect the load Love number tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("stored table checksums", test_checksums), &
    new_unittest("get_love_numbers returns stored values", test_stored_values), &
    new_unittest("degree 1 numbers in the CF frame", test_degree_1), &
    new_unittest("get_love_numbers below the maximum stored degree", test_small_degrees) ]
end subroutine collect_tests

!> Check the stored Love numbers for all degrees bitwise against reference checksums.
subroutine test_checksums(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Reference checksums of the bit patterns of the stored Love numbers in the CM frame
  integer(kind=int64), parameter :: h_chksum = 8923640887951479_int64
  integer(kind=int64), parameter :: l_chksum = 4497336149065008_int64
  integer(kind=int64), parameter :: k_chksum = 8913297571643176_int64

  ! The checksums are of 8-byte bit patterns, so skip the test otherwise.
  if (storage_size(h_CM) /= 64) then
    call skip_test(error, "The checksums assume 8-byte reals.")
    return
  endif

  call check(error, chksum(h_CM) == h_chksum, "h_CM checksum "//i8_string(chksum(h_CM))// &
             ", reference "//i8_string(h_chksum))
  call check(error, chksum(l_CM) == l_chksum, "l_CM checksum "//i8_string(chksum(l_CM))// &
             ", reference "//i8_string(l_chksum))
  call check(error, chksum(k_CM) == k_chksum, "k_CM checksum "//i8_string(chksum(k_CM))// &
             ", reference "//i8_string(k_chksum))
end subroutine test_checksums

!> Check that get_love_numbers returns the stored values exactly for all degrees but 1.
subroutine test_stored_values(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, dimension(0:lmax) :: h_love, l_love, k_love ! Load Love numbers in the CF frame [nondim]

  call get_love_numbers(lmax, h_love, l_love, k_love)

  call check_real_array(error, h_love(0:0), h_CM(0:0), more="h_love at degree 0", thr=0.)
  call check_real_array(error, h_love(2:), h_CM(2:), more="h_love at degrees 2 and above", thr=0.)
  call check_real_array(error, l_love(0:0), l_CM(0:0), more="l_love at degree 0", thr=0.)
  call check_real_array(error, l_love(2:), l_CM(2:), more="l_love at degrees 2 and above", thr=0.)
  call check_real_array(error, k_love(0:0), k_CM(0:0), more="k_love at degree 0", thr=0.)
  call check_real_array(error, k_love(2:), k_CM(2:), more="k_love at degrees 2 and above", thr=0.)
end subroutine test_stored_values

!> Check the degree 1 numbers converted to the CF frame within a round-off tolerance.
!!
!! The conversion of k (MOM_load_love_numbers.F90, get_love_numbers) uses -1 for the degree 1 k in the CM frame,
!! rather than the stored k_CM(1), so the test also checks that the stored value is -1, which the conversion relies
!! on if the table is ever regenerated in another frame.
subroutine test_degree_1(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, dimension(0:lmax) :: h_love, l_love, k_love ! Load Love numbers in the CF frame [nondim]
  real :: tol ! Tolerance for the degree 1 Love numbers, which depend on compiler arithmetic [nondim]

  call get_love_numbers(lmax, h_love, l_love, k_love)

  tol = 4.0 * epsilon(tol)
  call check_real(error, h_love(1), h1_ref, more="h_love(1)", thr=tol)
  call check_real(error, l_love(1), l1_ref, more="l_love(1)", thr=tol)
  call check_real(error, k_love(1), k1_ref, more="k_love(1)", thr=tol)
  call check_real(error, k_CM(1), -1.0, thr=0.0, &
                  more="k_CM(1) is -1, which get_love_numbers assumes in its conversion of k_love(1)")
end subroutine test_degree_1

!> Check get_love_numbers for maximum degrees below the maximum stored degree, as the model uses it: its only
!! caller, calc_love_scaling in MOM_self_attr_load, asks for SAL_HARMONICS_DEGREE, which is 0 by default and much less
!! than lmax in practice.  For each maximum degree the arrays have exactly the requested size.  All of the degrees but
!! 1 must be the stored values for the same degrees, and degree 1, which is only returned when the maximum degree is
!! at least 1, must be converted to the CF frame as with the full table.  A maximum degree above lmax is not requested:
!! that is a FATAL error, which the test-drive harness cannot capture, and with set_skip_mpi(.true.), as this suite
!! runs, MOM_error returns from a FATAL error, after which get_love_numbers would read past the end of the tables.
subroutine test_small_degrees(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer, parameter :: nmaxes(7) = [0, 1, 2, 3, 360, lmax-1, lmax] ! The maximum degrees that are requested
  real, allocatable :: h_love(:), l_love(:), k_love(:) ! Load Love numbers in the CF frame [nondim]
  real :: tol ! Tolerance for the degree 1 Love numbers, which depend on compiler arithmetic [nondim]
  character(len=:), allocatable :: lab ! A description of the request
  integer :: m, nmax

  tol = 4.0 * epsilon(tol)
  do m=1,size(nmaxes)
    nmax = nmaxes(m)
    lab = "nmax = "//i8_string(int(nmax, kind=int64))//": "
    allocate(h_love(0:nmax), l_love(0:nmax), k_love(0:nmax))
    call get_love_numbers(nmax, h_love, l_love, k_love)
    call check_real(error, h_love(0), h_CM(0), thr=0.0, more=lab//"h_love at degree 0")
    call check_real(error, l_love(0), l_CM(0), thr=0.0, more=lab//"l_love at degree 0")
    call check_real(error, k_love(0), k_CM(0), thr=0.0, more=lab//"k_love at degree 0")
    if (nmax >= 1) then
      call check_real(error, h_love(1), h1_ref, thr=tol, more=lab//"h_love(1)")
      call check_real(error, l_love(1), l1_ref, thr=tol, more=lab//"l_love(1)")
      call check_real(error, k_love(1), k1_ref, thr=tol, more=lab//"k_love(1)")
    endif
    if (nmax >= 2) then
      call check_real_array(error, h_love(2:nmax), h_CM(2:nmax), thr=0., more=lab//"h_love at degrees 2 and above")
      call check_real_array(error, l_love(2:nmax), l_CM(2:nmax), thr=0., more=lab//"l_love at degrees 2 and above")
      call check_real_array(error, k_love(2:nmax), k_CM(2:nmax), thr=0., more=lab//"k_love at degrees 2 and above")
    endif
    deallocate(h_love, l_love, k_love)
  enddo
end subroutine test_small_degrees

!> Returns the checksum of the bit patterns of an array of Love numbers.
integer(kind=int64) function chksum(love)
  real, dimension(0:lmax), intent(in) :: love !< Love numbers for degrees 0 to lmax [nondim]
  ! Local variables
  integer(kind=int64) :: bits ! The bit pattern of a Love number
  integer :: n ! A degree

  chksum = 0
  do n=0,lmax
    bits = transfer(love(n), bits)
    chksum = chksum + int(n+1, kind=int64) * (ibits(bits, 0, 32) + 2_int64 * ibits(bits, 32, 32))
  enddo
end function chksum

!> Returns the decimal representation of a 64-bit integer.
function i8_string(val) result(str)
  integer(kind=int64), intent(in) :: val !< The integer to convert
  character(len=:), allocatable :: str   !< The decimal representation of val
  character(len=24) :: buf ! A buffer for the formatted integer

  write(buf, '(i0)') val
  str = trim(buf)
end function i8_string

end module MOM_load_love_numbers_tests
