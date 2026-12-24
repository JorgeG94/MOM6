! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the frequency-dependent linear wave drag of MOM_wave_drag.
!!
!! The drag coefficients of four filters, M2, S2, K1 and O1, are written to a file on the model grid as functions of
!! the global indices that are periodic in i, as the grid is, and the coefficients that a test uses are read through
!! the real I/O code by naming their variables in its parameters.  The filtered velocities are also functions of the
!! global indices that are periodic in i, which vary in i, in j and with the filter, so that the averages of the four
!! velocities around a point in the off-diagonal (tensor) terms distinguish every one of the four points and the
!! filter that they are taken from.  The velocities are set only on the computational domain, with a large value in
!! the halos, so that the halo update of wave_drag_calc is needed to give the drag at the points next to the halos,
!! where the expected value uses the periodic velocities.  The expected drag is the sum over the active filters of the
!! products of the velocity and the coefficient where the diagonal coefficient is positive and the point is wet, plus
!! the products of the averaged velocities and the off-diagonal coefficients of the filters that have them, evaluated
!! by hand in MKS units, so that a run with dimensional rescaling tests the consistency of the units.  One u-point is
!! made land during each test, the diagonal coefficients of M2 are negative at a u-point and at a v-point and zero at
!! others, and the off-diagonal coefficients have both signs.
!!
!! The coefficients are only read without quarter turns of the grid.  With INDEX_TURNS = 1 (or 3), wave_drag_init
!! stops with an FMS FATAL error, "The data is not on the compute domain or the data domain", as MOM_read_data reads a
!! u-point field into an array with the shape of the v-points of the input grid without exchanging the u and v
!! variables (#417; this is the same problem as #252 for MOM_read_vector), so that case is not tested.
!!
!! A separate driver (test_MOM_wave_drag_tripolar) runs collect_tripolar_tests on a grid with a tripolar fold, where
!! the components of the velocities change sign across the fold.  It fails on purpose until #416 is fixed,
!! as wave_drag_calc updates the halos of the velocities as a pair of scalars.
module MOM_wave_drag_tests

use MOM_io, only : create_MOM_file, MOM_write_field, MOM_field, MOM_infra_file, vardesc, var_desc, SINGLE_FILE
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, remove_files, to_string
use MOM_wave_drag, only : wave_drag_init, wave_drag_calc, wave_drag_CS
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_tripolar_tests

character(len=*), parameter :: drag_file = "wave_drag_coefs.nc" !< The file of drag coefficients
!> The names of the filters whose coefficients are in the file
character(len=*), parameter :: filter_names(4) = [ character(len=2) :: "M2", "S2", "K1", "O1" ]
!> The suffixes of the names of the variables of the diagonal u and v and the off-diagonal uv and vu coefficients
character(len=*), parameter :: suffix(4) = [ character(len=2) :: "u", "v", "uv", "vu" ]
real, parameter :: halo_val = 1.0e10 !< The velocity in the halos before the drag is calculated [m s-1]

contains

!> Collect the wave drag tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("diagonal drag from two filters and one with a scale of 0", test_diagonal), &
    new_unittest("tensor drag of two filters", test_tensor), &
    new_unittest("tensor drag of S2 and diagonal drag of M2", test_tensor_s2), &
    new_unittest("tensor drag of S2 without M2", test_tensor_s2_only), &
    new_unittest("default scale and incomplete sets of names", test_names), &
    new_unittest("no file means no drag", test_no_file) ]
end subroutine collect_tests

!> Collect the test of the tensor drag across a tripolar fold, which fails until #416 is fixed.  The
!! driver that calls this sets up a tripolar grid with 8 cells in i.
subroutine collect_tripolar_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("tensor drag across a tripolar fold (#416)", test_tripolar_fold) ]
end subroutine collect_tripolar_tests

!> A global index that is periodic in a number of points, in the range 1 to ni [nondim]
integer function per(n, ni)
  integer, intent(in) :: n  !< The global index [nondim]
  integer, intent(in) :: ni !< The number of points in the period [nondim]
  per = modulo(n-1, ni) + 1
end function per

!> The coefficient of a drag variable in m s-1, by filter, kind and periodic global indices of the point [m s-1].  The
!! diagonal coefficients are positive except for the diagonal coefficients of M2 at four points, and the off-diagonal
!! coefficients have both signs.
real function coef(f, k, ig, jg)
  integer, intent(in) :: f  !< The filter number, 1 to 4 [nondim]
  integer, intent(in) :: k  !< The kind of coefficient, 1 to 4 for u, v, uv and vu [nondim]
  integer, intent(in) :: ig !< The periodic global i-index of the point, 1 to 4 [nondim]
  integer, intent(in) :: jg !< The global j-index of the point [nondim]

  if (k <= 2) then
    coef = 0.25 * (real(f) + 0.5*real(k)) * ((1.0 + 0.1*real(ig)) + 0.05*real(jg))
    if ((f == 1) .and. (jg == 1)) then
      ! A negative coefficient and a zero coefficient at one u-point and one v-point each do not contribute.
      if ((k == 1) .and. (ig == 1)) coef = -1.0
      if ((k == 1) .and. (ig == 2)) coef = 0.0
      if ((k == 2) .and. (ig == 3)) coef = -0.5
      if ((k == 2) .and. (ig == 4)) coef = 0.0
    endif
  else
    coef = 0.1 * (real(f) + 0.25*real(k)) * ((0.3 - 0.2*real(ig)) + 0.05*real(jg))
  endif
end function coef

!> The filtered zonal velocity of filter c at a u-point, by the periodic global indices of the point [m s-1]
real function u_vel(c, Ig, jg)
  integer, intent(in) :: c  !< The filter number [nondim]
  integer, intent(in) :: Ig !< The periodic global I-index of the point, 1 to 4 [nondim]
  integer, intent(in) :: jg !< The global j-index of the point [nondim]
  real, parameter :: pu(4) = [0.3, -1.1, 2.0, 0.6] ! The variation in i [m s-1]

  u_vel = (pu(Ig) * (1.0 + 0.5*real(c)) + 0.3*real(c)) + 0.25*real(c+1)*real(jg)
end function u_vel

!> The filtered meridional velocity of filter c at a v-point, by the periodic global indices of the point [m s-1]
real function v_vel(c, ig, Jg)
  integer, intent(in) :: c  !< The filter number [nondim]
  integer, intent(in) :: ig !< The periodic global i-index of the point, 1 to 4 [nondim]
  integer, intent(in) :: Jg !< The global J-index of the point [nondim]
  real, parameter :: pv(4) = [1.7, -0.4, 0.9, -2.3] ! The variation in i [m s-1]

  v_vel = (pv(ig) * (1.0 + 0.25*real(c)) - 0.2*real(c)) + 0.15*real(c+2)*real(Jg)
end function v_vel

!> Write the four drag coefficients of each of the filters M2, S2, K1 and O1 on the u- and v-points, as given by coef,
!! or set to the same value everywhere if uniform is present.
subroutine write_coefs(fx, uniform)
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  real,          optional, intent(in) :: uniform !< A value for every coefficient [m s-1]
  ! Local variables
  type(vardesc) :: vars(16) ! The descriptions of the variables
  type(MOM_field) :: fields(16) ! The fields in the file
  type(MOM_infra_file) :: io ! The I/O handle of the file
  real, allocatable :: a(:,:) ! A field to write [m s-1]
  integer :: n, f, k, i, j, ni
  character(len=1) :: grid ! The position of a variable, 'u' or 'v'

  ni = fx%G%ieg - fx%G%isg + 1
  do n=1,16
    f = (n-1)/4 + 1 ; k = mod(n-1, 4) + 1
    grid = 'v' ; if (mod(k, 2) == 1) grid = 'u'
    vars(n) = var_desc(trim(filter_names(f))//trim(suffix(k)), "m s-1", "A drag coefficient for the unit tests", &
                       hor_grid=grid, z_grid='1', t_grid='1')
  enddo
  call remove_files(([character(len=40) :: drag_file]))
  call create_MOM_file(io, drag_file, vars, 16, fields, SINGLE_FILE, G=fx%G, GV=fx%GV)
  do n=1,16
    f = (n-1)/4 + 1 ; k = mod(n-1, 4) + 1
    if (mod(k, 2) == 1) then
      allocate(a(fx%G%IsdB:fx%G%IedB, fx%G%jsd:fx%G%jed))
    else
      allocate(a(fx%G%isd:fx%G%ied, fx%G%JsdB:fx%G%JedB))
    endif
    do j=lbound(a,2),ubound(a,2) ; do i=lbound(a,1),ubound(a,1)
      if (present(uniform)) then
        a(i,j) = uniform
      else
        a(i,j) = coef(f, k, per(i + fx%G%idg_offset, ni), j + fx%G%jdg_offset)
      endif
    enddo ; enddo
    call MOM_write_field(io, fields(n), fx%G%Domain, a)
    deallocate(a)
  enddo
  call io%close()
end subroutine write_coefs

!> Calculate the drag of a set of filtered velocities that are set only on the computational domain and compare it
!! with the hand calculation, with one u-point made land during the calculation.
subroutine drag_checks(error, fx, CS, scales, tensor, label)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  type(test_fixture_type), intent(in) :: fx !< The test fixture
  type(wave_drag_CS),      intent(in) :: CS !< The wave drag control structure
  real,                    intent(in) :: scales(:) !< The scale factors of the filters whose diagonal coefficients
                                                   !! are expected to be read, or 0 for the others [nondim]
  logical,                 intent(in) :: tensor(:) !< True for the filters whose off-diagonal terms are expected
  character(len=*),        intent(in) :: label !< A label for the checks
  ! Local variables
  real, pointer :: u(:,:,:) => NULL() ! Filtered zonal velocities [L T-1 ~> m s-1]
  real, pointer :: v(:,:,:) => NULL() ! Filtered meridional velocities [L T-1 ~> m s-1]
  ! The drag is in [H L T-2 ~> m2 s-2 or kg m-1 s-2]; the comments of drag_u and drag_v in wave_drag_calc give
  ! [L2 T-2 ~> m2 s-2] (#418).
  real, allocatable :: drag_u(:,:) ! The drag at u-points [H L T-2 ~> m2 s-2]
  real, allocatable :: drag_v(:,:) ! The drag at v-points [H L T-2 ~> m2 s-2]
  real :: expect   ! The expected drag [m2 s-2]
  real :: mag      ! The sum of the magnitudes of the terms of the expected drag [m2 s-2]
  real :: term     ! A term of the expected drag [m2 s-2]
  real :: vel_avg  ! The average of four velocities [m s-1]
  real :: vel_mag  ! The average of the magnitudes of four velocities [m s-1]
  real :: cf       ! A diagonal coefficient [m s-1]
  real :: unit_conv ! The conversion of the drag to m2 s-2 [m2 s-2 H-1 L-1 T2 ~> 1]
  real :: mask_save ! The value of mask2dCu at the point that is made land [nondim]
  integer :: i, j, c, nf, ni, ig, jg, Im, jm
  real, parameter :: tol = 32.0 * epsilon(1.0) ! The tolerance relative to the magnitude of the terms [nondim]

  nf = size(scales)
  associate (G => fx%G, US => fx%US, GV => fx%GV)
    ni = G%ieg - G%isg + 1
    allocate(u(G%IsdB:G%IedB, G%jsd:G%jed, nf), v(G%isd:G%ied, G%JsdB:G%JedB, nf))
    allocate(drag_u(G%IsdB:G%IedB, G%jsd:G%jed), drag_v(G%isd:G%ied, G%JsdB:G%JedB))
    u(:,:,:) = halo_val * US%m_s_to_L_T ; v(:,:,:) = halo_val * US%m_s_to_L_T
    do c=1,nf
      do j=G%jsc,G%jec ; do I=G%IscB,G%IecB
        u(I,j,c) = u_vel(c, per(I + G%idg_offset, ni), j + G%jdg_offset) * US%m_s_to_L_T
      enddo ; enddo
      do J=G%JscB,G%JecB ; do i=G%isc,G%iec
        v(i,J,c) = v_vel(c, per(i + G%idg_offset, ni), J + G%jdg_offset) * US%m_s_to_L_T
      enddo ; enddo
    enddo
    ! One wet u-point with positive coefficients is made land while the drag is calculated.
    Im = G%IscB + 2 ; jm = G%jsc + 1
    mask_save = G%mask2dCu(Im,jm)
    G%mask2dCu(Im,jm) = 0.0
    call wave_drag_calc(u, v, drag_u, drag_v, G, CS)
    unit_conv = US%L_to_m * GV%H_to_m * US%s_to_T**2

    do j=G%jsc,G%jec ; do I=G%IscB,G%IecB
      ig = I + G%idg_offset ; jg = j + G%jdg_offset
      expect = 0.0 ; mag = 0.0
      do c=1,nf
        if (scales(c) <= 0.0) cycle
        cf = coef(c, 1, per(ig, ni), jg)
        if ((G%mask2dCu(I,j) > 0.0) .and. (cf > 0.0)) then
          term = scales(c) * u_vel(c, per(ig, ni), jg) * cf
          expect = expect + term ; mag = mag + abs(term)
          if (tensor(c)) then
            ! The cells to the west and east of the u-point have global indices ig and ig+1.
            vel_avg = 0.25 * ((v_vel(c, per(ig+1, ni), jg) + v_vel(c, per(ig, ni), jg-1)) + &
                              (v_vel(c, per(ig, ni), jg) + v_vel(c, per(ig+1, ni), jg-1)))
            vel_mag = 0.25 * ((abs(v_vel(c, per(ig+1, ni), jg)) + abs(v_vel(c, per(ig, ni), jg-1))) + &
                              (abs(v_vel(c, per(ig, ni), jg)) + abs(v_vel(c, per(ig+1, ni), jg-1))))
            expect = expect + scales(c) * vel_avg * coef(c, 3, per(ig, ni), jg)
            mag = mag + scales(c) * vel_mag * abs(coef(c, 3, per(ig, ni), jg))
          endif
        endif
      enddo
      call check_real(error, drag_u(I,j) * unit_conv, expect, thr=tol*mag, &
                      more=label//" drag_u at I="//trim(to_string(I))//" j="//trim(to_string(j)))
    enddo ; enddo
    do J=G%JscB,G%JecB ; do i=G%isc,G%iec
      ig = i + G%idg_offset ; jg = J + G%jdg_offset
      expect = 0.0 ; mag = 0.0
      do c=1,nf
        if (scales(c) <= 0.0) cycle
        cf = coef(c, 2, per(ig, ni), jg)
        if ((G%mask2dCv(i,J) > 0.0) .and. (cf > 0.0)) then
          term = scales(c) * v_vel(c, per(ig, ni), jg) * cf
          expect = expect + term ; mag = mag + abs(term)
          if (tensor(c)) then
            ! The faces to the west and east of the v-point have global indices ig-1 and ig.
            vel_avg = 0.25 * ((u_vel(c, per(ig-1, ni), jg) + u_vel(c, per(ig, ni), jg+1)) + &
                              (u_vel(c, per(ig, ni), jg) + u_vel(c, per(ig-1, ni), jg+1)))
            vel_mag = 0.25 * ((abs(u_vel(c, per(ig-1, ni), jg)) + abs(u_vel(c, per(ig, ni), jg+1))) + &
                              (abs(u_vel(c, per(ig, ni), jg)) + abs(u_vel(c, per(ig-1, ni), jg+1))))
            expect = expect + scales(c) * vel_avg * coef(c, 4, per(ig, ni), jg)
            mag = mag + scales(c) * vel_mag * abs(coef(c, 4, per(ig, ni), jg))
          endif
        endif
      enddo
      call check_real(error, drag_v(i,J) * unit_conv, expect, thr=tol*mag, &
                      more=label//" drag_v at i="//trim(to_string(i))//" J="//trim(to_string(J)))
    enddo ; enddo
    G%mask2dCu(Im,jm) = mask_save
    deallocate(u, v, drag_u, drag_v)
  end associate
end subroutine drag_checks

!> Set up a fixture with the given parameters, write the coefficients, initialize the wave drag and check the drag
subroutine drag_case(error, name, params, scales, tensor)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures
  character(len=*), intent(in) :: name      !< The name of the test
  character(len=*), intent(in) :: params(:) !< Lines of MOM_input text for the test
  real,             intent(in) :: scales(:) !< The scale factors of the filters whose diagonal coefficients are
                                            !! expected to be read, or 0 for the others [nondim]
  logical,          intent(in) :: tensor(:) !< True for the filters whose off-diagonal terms are expected
  ! Local variables
  type(test_fixture_type) :: fx ! The test fixture
  type(wave_drag_CS) :: CS ! The wave drag control structure

  call test_fixture_init(fx, name, params)
  call write_coefs(fx)
  call wave_drag_init(fx%PF, drag_file, fx%G, fx%GV, fx%US, CS)
  call drag_checks(error, fx, CS, scales, tensor, name)
  call test_fixture_end(fx)
  call remove_files(([character(len=40) :: drag_file]))
end subroutine drag_case

!> Two active filters with only diagonal drag, with scale factors of 2.0 and 0.5, and a third whose scale factor of
!! 0 means that its coefficients are not read.
subroutine test_diagonal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call drag_case(error, "wave_drag_diag", [character(len=60) :: 'N_FILTERS = 3', 'FILTER_NAMES = "M2 S2 K1"', &
      'BT_M2_DRAG_U = "M2u"', 'BT_M2_DRAG_V = "M2v"', 'BT_M2_DRAG_SCALE = 2.0', &
      'BT_S2_DRAG_U = "S2u"', 'BT_S2_DRAG_V = "S2v"', 'BT_S2_DRAG_SCALE = 0.5', &
      'BT_K1_DRAG_U = "K1u"', 'BT_K1_DRAG_V = "K1v"', 'BT_K1_DRAG_SCALE = 0.0'], &
      [2.0, 0.5, 0.0], [.false., .false., .false.])
end subroutine test_diagonal

!> Both filters have off-diagonal terms, with different scale factors.
subroutine test_tensor(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call drag_case(error, "wave_drag_tensor", [character(len=60) :: 'N_FILTERS = 2', 'FILTER_NAMES = "M2 S2"', &
      'BT_M2_DRAG_U = "M2u"', 'BT_M2_DRAG_V = "M2v"', 'BT_M2_DRAG_UV = "M2uv"', 'BT_M2_DRAG_VU = "M2vu"', &
      'BT_M2_DRAG_SCALE = 2.0', 'BT_S2_DRAG_U = "S2u"', 'BT_S2_DRAG_V = "S2v"', 'BT_S2_DRAG_UV = "S2uv"', &
      'BT_S2_DRAG_VU = "S2vu"', 'BT_S2_DRAG_SCALE = 1.5'], [2.0, 1.5], [.true., .true.])
end subroutine test_tensor

!> The second filter has off-diagonal terms and the first has only diagonal drag.
subroutine test_tensor_s2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call drag_case(error, "wave_drag_tensor_s2", [character(len=60) :: 'N_FILTERS = 2', 'FILTER_NAMES = "M2 S2"', &
      'BT_M2_DRAG_U = "M2u"', 'BT_M2_DRAG_V = "M2v"', 'BT_M2_DRAG_SCALE = 2.0', &
      'BT_S2_DRAG_U = "S2u"', 'BT_S2_DRAG_V = "S2v"', 'BT_S2_DRAG_UV = "S2uv"', 'BT_S2_DRAG_VU = "S2vu"', &
      'BT_S2_DRAG_SCALE = 1.5'], [2.0, 1.5], [.false., .true.])
end subroutine test_tensor_s2

!> The second filter has off-diagonal terms and the first has no coefficients.
subroutine test_tensor_s2_only(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call drag_case(error, "wave_drag_tensor_s2_only", [character(len=60) :: 'N_FILTERS = 2', &
      'FILTER_NAMES = "M2 S2"', 'BT_S2_DRAG_U = "S2u"', 'BT_S2_DRAG_V = "S2v"', 'BT_S2_DRAG_UV = "S2uv"', &
      'BT_S2_DRAG_VU = "S2vu"', 'BT_S2_DRAG_SCALE = 1.5'], [0.0, 1.5], [.false., .true.])
end subroutine test_tensor_s2_only

!> A filter without a scale factor has the default of 1, filters with only one of the names of the diagonal
!! coefficients have no drag, even with both off-diagonal names, and a filter with only one of the names of the
!! off-diagonal coefficients has only diagonal drag.
subroutine test_names(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call drag_case(error, "wave_drag_names", [character(len=60) :: 'N_FILTERS = 4', 'FILTER_NAMES = "M2 S2 K1 O1"', &
      'BT_M2_DRAG_U = "M2u"', 'BT_M2_DRAG_V = "M2v"', &
      'BT_S2_DRAG_U = "S2u"', 'BT_S2_DRAG_UV = "S2uv"', 'BT_S2_DRAG_VU = "S2vu"', 'BT_S2_DRAG_SCALE = 2.0', &
      'BT_K1_DRAG_V = "K1v"', 'BT_K1_DRAG_UV = "K1uv"', 'BT_K1_DRAG_VU = "K1vu"', 'BT_K1_DRAG_SCALE = 2.0', &
      'BT_O1_DRAG_U = "O1u"', 'BT_O1_DRAG_V = "O1v"', 'BT_O1_DRAG_UV = "O1uv"', 'BT_O1_DRAG_SCALE = 0.5'], &
      [1.0, 0.0, 0.0, 0.5], [.false., .false., .false., .false.])
end subroutine test_names

!> With no file of coefficients, the drag is zero.
subroutine test_no_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(wave_drag_CS) :: CS ! The wave drag control structure
  real, pointer :: u(:,:,:) => NULL() ! Filtered zonal velocities [L T-1 ~> m s-1]
  real, pointer :: v(:,:,:) => NULL() ! Filtered meridional velocities [L T-1 ~> m s-1]
  real, allocatable :: drag_u(:,:) ! The drag at u-points [H L T-2 ~> m2 s-2]
  real, allocatable :: drag_v(:,:) ! The drag at v-points [H L T-2 ~> m2 s-2]

  call test_fixture_init(fx, "wave_drag_none", [character(len=60) :: 'N_FILTERS = 2', 'FILTER_NAMES = "M2 S2"'])
  call wave_drag_init(fx%PF, "", fx%G, fx%GV, fx%US, CS)
  associate (G => fx%G)
    allocate(u(G%IsdB:G%IedB, G%jsd:G%jed, 2), v(G%isd:G%ied, G%JsdB:G%JedB, 2))
    allocate(drag_u(G%IsdB:G%IedB, G%jsd:G%jed), drag_v(G%isd:G%ied, G%JsdB:G%JedB))
    u(:,:,:) = 3.0 * fx%US%m_s_to_L_T ; v(:,:,:) = -2.0 * fx%US%m_s_to_L_T
    drag_u(:,:) = 7.0 ; drag_v(:,:) = 7.0
    call wave_drag_calc(u, v, drag_u, drag_v, G, CS)
    call check_real(error, maxval(abs(drag_u)), 0.0, thr=0.0, more="no drag at u points without a file")
    call check_real(error, maxval(abs(drag_v)), 0.0, thr=0.0, more="no drag at v points without a file")
    deallocate(u, v, drag_u, drag_v)
  end associate
  call test_fixture_end(fx)
end subroutine test_no_file

!> Tensor drag on a grid with a tripolar fold, with all coefficients 1.  The two halves of the row of v-points on the
!! fold are the same points, seen from either side of the fold, where the components of vectors change sign, so the
!! meridional velocities on the fold are set to be antisymmetric about the middle of the row, as they are in the model,
!! and the average of the four u velocities around a v-point on the fold takes the two u velocities across the fold
!! as the u velocities of the top row at the reflected points with their signs changed.  The drag at a point on the
!! fold and at its reflection are then equal and opposite.  The drag at the u-points, which uses the v velocities on
!! the fold, and the drag at the v-points below the fold are checked too.  This fails on purpose until
!! #416 is fixed: wave_drag_calc updates the halos of the filtered velocities with To_All+SCALAR_PAIR
!! (MOM_wave_drag.F90, L144), which does not change their sign at the fold.
subroutine test_tripolar_fold(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  type(test_fixture_type) :: fx ! The test fixture
  type(wave_drag_CS) :: CS ! The wave drag control structure
  real, pointer :: u(:,:,:) => NULL() ! Filtered zonal velocities [L T-1 ~> m s-1]
  real, pointer :: v(:,:,:) => NULL() ! Filtered meridional velocities [L T-1 ~> m s-1]
  real, allocatable :: drag_u(:,:) ! The drag at u-points [H L T-2 ~> m2 s-2]
  real, allocatable :: drag_v(:,:) ! The drag at v-points [H L T-2 ~> m2 s-2]
  real :: expect    ! The expected drag [m2 s-2]
  real :: sgn       ! The sign of the u velocities in the row to the north of a v-point [nondim]
  real :: mag       ! The sum of the magnitudes of the terms of the expected drag [m2 s-2]
  real :: vel(4)    ! The four velocities around a point that are averaged [m s-1]
  real :: unit_conv ! The conversion of the drag to m2 s-2 [m2 s-2 H-1 L-1 T2 ~> 1]
  integer :: i, j, ni, nj, ig, jg, Ig_n, Im1_n
  real, parameter :: tol = 32.0 * epsilon(1.0) ! The tolerance relative to the magnitude of the terms [nondim]

  call test_fixture_init(fx, "wave_drag_tripolar", [character(len=60) :: 'N_FILTERS = 1', 'FILTER_NAMES = "M2"', &
      'BT_M2_DRAG_U = "M2u"', 'BT_M2_DRAG_V = "M2v"', 'BT_M2_DRAG_UV = "M2uv"', 'BT_M2_DRAG_VU = "M2vu"'])
  call write_coefs(fx, uniform=1.0)
  call wave_drag_init(fx%PF, drag_file, fx%G, fx%GV, fx%US, CS)
  associate (G => fx%G, US => fx%US, GV => fx%GV)
    ni = G%ieg - G%isg + 1 ; nj = G%jeg - G%jsg + 1
    call check(error, mod(ni, 2) == 0, .true., more="a tripolar grid has an even number of points in i")
    allocate(u(G%IsdB:G%IedB, G%jsd:G%jed, 1), v(G%isd:G%ied, G%JsdB:G%JedB, 1))
    allocate(drag_u(G%IsdB:G%IedB, G%jsd:G%jed), drag_v(G%isd:G%ied, G%JsdB:G%JedB))
    u(:,:,:) = halo_val * US%m_s_to_L_T ; v(:,:,:) = halo_val * US%m_s_to_L_T
    do j=G%jsc,G%jec ; do I=G%IscB,G%IecB
      u(I,j,1) = fold_u(per(I + G%idg_offset, ni), j + G%jdg_offset) * US%m_s_to_L_T
    enddo ; enddo
    do J=G%JscB,G%JecB ; do i=G%isc,G%iec
      v(i,J,1) = fold_v(per(i + G%idg_offset, ni), J + G%jdg_offset) * US%m_s_to_L_T
    enddo ; enddo
    call wave_drag_calc(u, v, drag_u, drag_v, G, CS)
    unit_conv = US%L_to_m * GV%H_to_m * US%s_to_T**2

    do j=G%jsc,G%jec ; do I=G%IscB,G%IecB
      ig = I + G%idg_offset ; jg = j + G%jdg_offset
      ! The drag at the two ends of the top row uses the v velocities in the i-halos of the row on the fold, which a
      ! halo update as a vector sets to the periodic values with their signs changed at both ends, and as a pair of
      ! scalars at the western end (the tests of MOM_domains do not check these points either), so these two points
      ! are not checked.
      if ((jg == nj) .and. ((I == G%IscB) .or. (I == G%IecB))) cycle
      call check(error, G%mask2dCu(I,j) > 0.0, .true., &
                 more="tripolar u-point is wet at I="//trim(to_string(I))//" j="//trim(to_string(j)))
      vel(1) = fold_v(per(ig+1, ni), jg) ; vel(2) = fold_v(per(ig, ni), jg-1)
      vel(3) = fold_v(per(ig, ni), jg) ; vel(4) = fold_v(per(ig+1, ni), jg-1)
      expect = fold_u(per(ig, ni), jg) + 0.25 * ((vel(1) + vel(2)) + (vel(3) + vel(4)))
      mag = abs(fold_u(per(ig, ni), jg)) + 0.25 * ((abs(vel(1)) + abs(vel(2))) + (abs(vel(3)) + abs(vel(4))))
      call check_real(error, drag_u(I,j) * unit_conv, expect, thr=tol*mag, &
                      more="tripolar drag_u at I="//trim(to_string(I))//" j="//trim(to_string(j)))
    enddo ; enddo
    do J=G%JscB+1,G%JecB ; do i=G%isc,G%iec
      ig = i + G%idg_offset ; jg = J + G%jdg_offset
      call check(error, G%mask2dCv(i,J) > 0.0, .true., &
                 more="tripolar v-point is wet at i="//trim(to_string(i))//" J="//trim(to_string(J)))
      if (jg < nj) then
        sgn = 1.0 ; Ig_n = ig ; Im1_n = ig - 1
      else
        ! The u-points to the north of the fold are reflections of the u-points with global I-index ni-I in the top
        ! row, with their signs changed.
        sgn = -1.0 ; Ig_n = ni - ig ; Im1_n = ni - (ig - 1)
      endif
      vel(1) = fold_u(per(ig-1, ni), jg) ; vel(2) = sgn * fold_u(per(Ig_n, ni), min(jg+1, nj))
      vel(3) = fold_u(per(ig, ni), jg) ; vel(4) = sgn * fold_u(per(Im1_n, ni), min(jg+1, nj))
      expect = fold_v(per(ig, ni), jg) + 0.25 * ((vel(1) + vel(2)) + (vel(3) + vel(4)))
      mag = abs(fold_v(per(ig, ni), jg)) + 0.25 * ((abs(vel(1)) + abs(vel(2))) + (abs(vel(3)) + abs(vel(4))))
      call check_real(error, drag_v(i,J) * unit_conv, expect, thr=tol*mag, &
                      more="tripolar drag_v at i="//trim(to_string(i))//" J="//trim(to_string(J)))
    enddo ; enddo
    deallocate(u, v, drag_u, drag_v)
  end associate
  call test_fixture_end(fx)
  call remove_files(([character(len=40) :: drag_file]))

contains

  !> The zonal velocity at a u-point on the tripolar grid, by its periodic global I-index and global j-index, which is
  !! (I - 1)**2 + 1 in the top row, with 100 m s-1 less in each row below it [m s-1]
  real function fold_u(Ig, jg)
    integer, intent(in) :: Ig !< The periodic global I-index of the point [nondim]
    integer, intent(in) :: jg !< The global j-index of the point [nondim]
    fold_u = (real((Ig - 1)**2) + 1.0) - 100.0 * real(nj - jg)
  end function fold_u

  !> The meridional velocity at a v-point on the tripolar grid, by its periodic global i-index and global J-index,
  !! which on the fold is antisymmetric about the middle of the row [m s-1]
  real function fold_v(ig, Jg)
    integer, intent(in) :: ig !< The periodic global i-index of the point [nondim]
    integer, intent(in) :: Jg !< The global J-index of the point [nondim]
    if (Jg == nj) then
      fold_v = 2.0 * real(ig) - real(ni + 1)
    else
      fold_v = 0.5 * real(ig) + real(Jg)
    endif
  end function fold_v
end subroutine test_tripolar_fold

end module MOM_wave_drag_tests
