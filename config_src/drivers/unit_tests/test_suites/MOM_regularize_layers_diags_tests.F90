! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Test of the diagnostic of the regularization of the near-surface layers, the maximum thickness deficit ratio on the
!! faces around each column.  The module is initialized once with the diagnostic requested and run on columns that
!! differ strongly in both directions, with the diagnostic on and off, and the results must be bitwise identical.
!! The posted ratios are read back from the diagnostic file and compared with their closed form.
!!
!! The 100 m deep columns have three mixed and buffer layers of the same thickness a, which varies from column to
!! column, over two interior layers of (100 m - 3a)/2 each.  For a face between columns with mixed and buffer layers
!! of a and b, the thickness deficit is 3 * 0.5*(a-b)**2/(a+b) for the mixed and buffer layers plus
!! 0.5*(3(a-b))**2/(200 m - 3(a+b)) for the aggregated interior, and the normalizing thickness is the mean depth of
!! 100 m, so the ratio is 0.58357 for 26 m and 1 m, and 0.76063 for 30 m and 1 m.  The ratio of a column is the
!! largest of the ratios on its four faces, and the faces on the walls of the domain have no ratio.  The columns
!! (i to the east, j to the north) are
!!
!!     j=3:  10  20  30  10      ratios 0.23188 (S)  0.37643 (S)     0.37500 (E)  0.37500 (W)
!!     j=2:  26   1  26  10      ratios 0.58357 (E)  0.58357 (W, E)  0.58357 (W)  0.37500 (S)
!!     j=1:  30   1  30  30      ratios 0.76063 (E)  0.76063 (W, E)  0.76063 (W)  0.37500 (N)
!!
!! where the letters give the faces that set the ratio of a column.  Each of the four faces is the only one that sets
!! the ratio of some column, so that a face that is left out of the maximum, or a meridional ratio that is scaled,
!! changes the posted values.  The first row has ratios above h_def_tol3 = 0.65, so its thick columns detrain into the
!! interior as well as its thin column entraining from it.  The ratios of the second row are between h_def_tol1 = 0.5
!! and h_def_tol3, so its thin column only entrains, and the ratios of the third row are below h_def_tol1, so it is
!! not regularized.  The buffer layer has the density of the fourth layer, so that it can detrain into it, and the
!! temperature and salinity differ between the layers.
module MOM_regularize_layers_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : check_var, post_secs
use MOM_entrain_diffusive_tests, only : ed_state, set_up_state, clean_up_state, set_bulk, restore_bulk, dt_s
use MOM_regularize_layers, only : regularize_layers_CS
use MOM_regularize_layers_tests, only : init_reg, run_reg
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, remove_file
use MOM_time_manager, only : set_time
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

integer, parameter :: ni = 4 !< The number of columns of the global domain in the i-direction
integer, parameter :: nj = 3 !< The number of columns of the global domain in the j-direction
integer, parameter :: nkmb = 3 !< The number of mixed and buffer layers
!> The thickness of each mixed and buffer layer in the columns of the global domain [m], by rows from the south
real, parameter :: h_ml(ni,nj) = reshape([ 30.0,  1.0, 30.0, 30.0, &
                                           26.0,  1.0, 26.0, 10.0, &
                                           10.0, 20.0, 30.0, 10.0 ], [ni, nj])
real, parameter :: depth_m = 100.0 !< The depth of every column [m]

contains

!> Collect the test of the diagnostic
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("the deficit ratio diagnostic is posted and does not change the layers", test_diags) ]
end subroutine collect_tests

!> The thickness deficit ratio on a face between two columns whose mixed and buffer layers are a_m and b_m thick
!! [nondim], from its closed form for the columns of this test
real function face_ratio(a_m, b_m)
  real, intent(in) :: a_m !< The thickness of each mixed and buffer layer on one side of the face [m]
  real, intent(in) :: b_m !< The thickness of each mixed and buffer layer on the other side of the face [m]
  real :: h_int_a, h_int_b ! The thicknesses of the interior on the two sides [m]
  real :: deficit ! The thickness deficit [m]
  real :: norm ! The normalizing thickness, the mean of the thicknesses on the two sides [m]

  h_int_a = depth_m - nkmb*a_m ; h_int_b = depth_m - nkmb*b_m
  deficit = nkmb * (0.5*(a_m - b_m)**2 / (a_m + b_m)) + 0.5*(h_int_a - h_int_b)**2 / (h_int_a + h_int_b)
  norm = nkmb * (0.5*(a_m + b_m)) + 0.5*(h_int_a + h_int_b)
  face_ratio = deficit / norm
end function face_ratio

!> Set the temperature of layer k in every column to T_degC [degC] and the salinity so that the density of the
!! layer is rho_mks [kg m-3], with the linear equation of state of the test, rho = 1037 - 0.2*T + 0.8*S
subroutine set_layer(fx, st, k, T_degC, rho_mks)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(ed_state),          intent(inout) :: st !< The state, whose temperature and salinity are set
  integer,                 intent(in)    :: k  !< The layer
  real,                    intent(in)    :: T_degC  !< The temperature [degC]
  real,                    intent(in)    :: rho_mks !< The density [kg m-3]

  st%tv%T(:,:,k) = T_degC * fx%US%degC_to_C
  st%tv%S(:,:,k) = ((rho_mks - (1037.0 - 0.2*T_degC)) / 0.8) * fx%US%ppt_to_S
end subroutine set_layer

!> Set the thicknesses of the columns from h_ml by their global indices.  The halo columns take the thicknesses of the
!! nearest columns of the domain, which only matters in that they are defined, as the faces on the walls are masked.
subroutine set_up_columns_2d(fx, st)
  type(test_fixture_type), intent(in)    :: fx !< The model setup
  type(ed_state),          intent(inout) :: st !< The state, whose thicknesses are set
  integer :: i, j, k, ig, jg ! Local and global indices
  real :: h_int ! The thickness of each interior layer [m]

  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    ig = min(max(i + fx%G%idg_offset, 1), ni) ; jg = min(max(j + fx%G%jdg_offset, 1), nj)
    do k=1,nkmb ; st%h(i,j,k) = h_ml(ig,jg) * fx%GV%m_to_H ; enddo
    h_int = (depth_m - nkmb*h_ml(ig,jg)) / real(fx%GV%ke - nkmb)
    do k=nkmb+1,fx%GV%ke ; st%h(i,j,k) = h_int * fx%GV%m_to_H ; enddo
  enddo ; enddo
end subroutine set_up_columns_2d

!> Run the regularization with and without the diagnostic, and check the posted diagnostic
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(regularize_layers_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: h0(:,:,:), T0(:,:,:), S0(:,:,:) ! The state before [H ~> m or kg m-2], [C ~> degC], [S ~> ppt]
  real, allocatable :: h_on(:,:,:) ! The thicknesses after the run with the diagnostic [H ~> m or kg m-2]
  real, allocatable :: T_on(:,:,:) ! The temperatures after the run with the diagnostic [C ~> degC]
  real, allocatable :: S_on(:,:,:) ! The salinities after the run with the diagnostic [S ~> ppt]
  real, allocatable :: ea_on(:,:,:), eb_on(:,:,:) ! The entrainments of the run with the diagnostic [H ~> m or kg m-2]
  real :: expected(ni,nj,1) ! The expected deficit ratios in the diagnostic file [nondim]
  real :: rat_w, rat_e, rat_s, rat_n ! The deficit ratios on the four faces of a column [nondim]
  integer :: id_save ! The saved diagnostic id
  integer :: nkml_s, nkmb_s ! The saved numbers of layers
  integer :: i, j, jg, is, ie, nz, ncid, ierr
  character(len=1) :: row ! The global index of a row as text

  call test_fixture_init(fx, "reg_diags", [character(len=60) :: 'EQN_OF_STATE = "LINEAR"', 'RHO_T0_S0 = 1037.0', &
      'DRHO_DT = -0.2', 'DRHO_DS = 0.8', 'RHO_0 = 1035.0', 'REGULARIZE_SURFACE_LAYERS = True'])
  nz = fx%GV%ke
  call check(error, (fx%G%ieg - fx%G%isg + 1 == ni) .and. (fx%G%jeg - fx%G%jsg + 1 == nj) .and. (nz == 5), &
             more="the domain has 4 by 3 columns of 5 layers, as the expected values assume")
  if (allocated(error)) then
    call test_fixture_end(fx) ; return
  endif
  call set_bulk(fx, 2, nkmb, nkml_s, nkmb_s)
  call init_reg(fx, CS)
  call check(error, CS%id_def_rat > 0, .true., more="the deficit ratio diagnostic is registered")
  id_save = CS%id_def_rat
  call set_up_state(fx, st, 0.0)
  call set_layer(fx, st, 1, 20.0, 1034.0) ; call set_layer(fx, st, 2, 16.0, 1034.2)
  call set_layer(fx, st, 3, 12.0, fx%GV%Rlay(4)*fx%US%R_to_kg_m3)
  call set_layer(fx, st, 4, 8.0, fx%GV%Rlay(4)*fx%US%R_to_kg_m3)
  call set_layer(fx, st, 5, 4.0, fx%GV%Rlay(5)*fx%US%R_to_kg_m3)
  call set_up_columns_2d(fx, st)
  allocate(h0, source=st%h) ; allocate(T0, source=st%tv%T) ; allocate(S0, source=st%tv%S)

  call enable_averaging(dt_s, set_time(post_secs), fx%diag)
  call run_reg(fx, st, CS)
  call disable_averaging(fx%diag)
  allocate(h_on, source=st%h) ; allocate(T_on, source=st%tv%T) ; allocate(S_on, source=st%tv%S)
  allocate(ea_on, source=st%ea) ; allocate(eb_on, source=st%eb)
  call check(error, maxval(abs(h_on - h0)) > 0.0, .true., more="the columns were regularized")
  call check(error, maxval(abs(T_on - T0)) > 0.0, .true., more="the temperatures were changed")
  call check(error, maxval(abs(S_on - S0)) > 0.0, .true., more="the salinities were changed")
  ! Water moves upward across the base of the buffer layers only by the entrainment from the interior, and downward
  ! into the interior layers only by the detrainment from the buffer layers.
  do jg=1,nj
    j = jg - fx%G%jdg_offset ! The local index of the row
    if ((j < fx%G%jsc) .or. (j > fx%G%jec)) cycle
    is = fx%G%isc ; ie = fx%G%iec
    write(row, '(I1)') jg
    if (jg <= 2) then
      call check(error, maxval(eb_on(is:ie,j,nkmb)) > 0.0, .true., more="a thin column entrains from the interior "//&
                 "in row "//row)
    else
      call check_real(error, maxval(abs(h_on(is:ie,j,:) - h0(is:ie,j,:))), 0.0, thr=0.0, &
                      more="the third row, whose ratios are below the threshold, is not regularized")
    endif
    if (jg == 1) then
      call check(error, maxval(ea_on(is:ie,j,nkmb+1:nz)) > 0.0, .true., &
                 more="the thick columns of the first row detrain into the interior")
    else
      call check_real(error, maxval(ea_on(is:ie,j,nkmb+1:nz)), 0.0, thr=0.0, &
                      more="no column detrains in row "//row)
    endif
  enddo

  ! The second run starts from the same state, without the diagnostic.
  CS%id_def_rat = -1
  st%h(:,:,:) = h0(:,:,:) ; st%tv%T(:,:,:) = T0(:,:,:) ; st%tv%S(:,:,:) = S0(:,:,:)
  call run_reg(fx, st, CS)
  call check_real(error, maxval(abs(st%h - h_on)), 0.0, thr=0.0, more="thicknesses do not depend on the diagnostic")
  call check_real(error, maxval(abs(st%tv%T - T_on)), 0.0, thr=0.0, more="temperatures do not depend on the diagnostic")
  call check_real(error, maxval(abs(st%tv%S - S_on)), 0.0, thr=0.0, more="salinities do not depend on the diagnostic")
  call check_real(error, maxval(abs(st%ea - ea_on)) + maxval(abs(st%eb - eb_on)), 0.0, thr=0.0, &
                  more="entrainments do not depend on the diagnostic")
  CS%id_def_rat = id_save

  ! The closed form of the ratios, checked against the values worked out by hand
  call check_real(error, face_ratio(26.0, 1.0), 0.58357, thr=1.0e-5, more="the closed form for 26 m and 1 m")
  call check_real(error, face_ratio(30.0, 1.0), 0.76063, thr=1.0e-5, more="the closed form for 30 m and 1 m")
  do j=1,nj ; do i=1,ni
    rat_w = 0.0 ; rat_e = 0.0 ; rat_s = 0.0 ; rat_n = 0.0
    if (i > 1) rat_w = face_ratio(h_ml(i-1,j), h_ml(i,j))
    if (i < ni) rat_e = face_ratio(h_ml(i,j), h_ml(i+1,j))
    if (j > 1) rat_s = face_ratio(h_ml(i,j-1), h_ml(i,j))
    if (j < nj) rat_n = face_ratio(h_ml(i,j), h_ml(i,j+1))
    expected(i,j,1) = max(rat_w, rat_e, rat_s, rat_n)
  enddo ; enddo

  ! Close the diagnostics, which writes them to the output file, and read the ratio back.
  call diag_mediator_end(set_time(post_secs), fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call check_var(error, ncid, "deficit_ratio", expected)
    ierr = nf90_close(ncid)
  endif
  call remove_file("unit_test_diags.nc")

  call restore_bulk(fx, nkml_s, nkmb_s)
  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_diags

end module MOM_regularize_layers_diags_tests
