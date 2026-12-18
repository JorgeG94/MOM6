! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the initialization of a neural network from a netCDF file, with its normalization and its self test.
module MOM_ANN_file_tests

use MOM_ANN, only : ANN_CS, ANN_init, ANN_apply_vector_oi, ANN_apply_array_sio, ANN_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, collect_error, fail
use MOM_io_tests, only : remove_files
use netcdf, only : nf90_create, nf90_def_dim, nf90_def_var, nf90_enddef, nf90_put_var, nf90_close
use netcdf, only : nf90_clobber, nf90_double, nf90_int, nf90_noerr, nf90_strerror
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the tests of the neural network files
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("neural network read from a file with normalization", test_ann_file), &
      new_unittest("neural network read from a file without normalization", test_ann_file_plain), &
      new_unittest("neural network read from a file with only the input means and output norms", &
                   test_ann_file_in_means_out_norms), &
      new_unittest("neural network read from a file with only the input norms and output means", &
                   test_ann_file_in_norms_out_means) &
      ]
end subroutine collect_tests

!> Write a file with a network of two inputs, three hidden neurons and one output, with any of the four
!! normalization fields and with or without the test data.  If a netCDF call fails, a failure that names
!! the call is added to error, so a test should not read the file if error is allocated on return.
subroutine write_ann_file(fn, error, input_means, input_norms, output_means, output_norms, test_data)
  character(len=*), intent(in) :: fn !< The name of the file
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  logical, intent(in) :: input_means  !< If true, write the means of the inputs
  logical, intent(in) :: input_norms  !< If true, write the standard deviations of the inputs
  logical, intent(in) :: output_means !< If true, write the means of the outputs
  logical, intent(in) :: output_norms !< If true, write the standard deviations of the outputs
  logical, intent(in) :: test_data    !< If true, write the test data x_test and y_test
  ! Local variables
  type(error_type), allocatable :: nc_error ! The first failed netCDF call, if any
  integer :: ncid, d_one, d_i0, d_o0, d_i1, d_o1, d_n, d_l, d_x, d_y ! The file and dimension IDs
  integer :: v_nl, v_ls, v_im, v_in, v_om, v_on, v_a0, v_b0, v_a1, v_b1, v_xt, v_yt ! Variable IDs

  call nc_ok(nf90_create(fn, nf90_clobber, ncid), "nf90_create")
  call nc_ok(nf90_def_dim(ncid, "one", 1, d_one), "nf90_def_dim(one)")
  call nc_ok(nf90_def_dim(ncid, "i0", 2, d_i0), "nf90_def_dim(i0)")
  call nc_ok(nf90_def_dim(ncid, "o0", 3, d_o0), "nf90_def_dim(o0)")
  call nc_ok(nf90_def_dim(ncid, "i1", 3, d_i1), "nf90_def_dim(i1)")
  call nc_ok(nf90_def_dim(ncid, "o1", 1, d_o1), "nf90_def_dim(o1)")
  call nc_ok(nf90_def_dim(ncid, "n2", 2, d_n), "nf90_def_dim(n2)")
  call nc_ok(nf90_def_dim(ncid, "nl", 3, d_l), "nf90_def_dim(nl)")
  call nc_ok(nf90_def_dim(ncid, "nx", 2, d_x), "nf90_def_dim(nx)")
  call nc_ok(nf90_def_dim(ncid, "ny", 1, d_y), "nf90_def_dim(ny)")
  call nc_ok(nf90_def_var(ncid, "num_layers", nf90_int, [d_one], v_nl), "nf90_def_var(num_layers)")
  call nc_ok(nf90_def_var(ncid, "layer_sizes", nf90_int, [d_l], v_ls), "nf90_def_var(layer_sizes)")
  call nc_ok(nf90_def_var(ncid, "A0", nf90_double, [d_o0, d_i0], v_a0), "nf90_def_var(A0)")
  call nc_ok(nf90_def_var(ncid, "b0", nf90_double, [d_o0], v_b0), "nf90_def_var(b0)")
  call nc_ok(nf90_def_var(ncid, "A1", nf90_double, [d_o1, d_i1], v_a1), "nf90_def_var(A1)")
  call nc_ok(nf90_def_var(ncid, "b1", nf90_double, [d_o1], v_b1), "nf90_def_var(b1)")
  if (input_means) &
    call nc_ok(nf90_def_var(ncid, "input_means", nf90_double, [d_n], v_im), "nf90_def_var(input_means)")
  if (input_norms) &
    call nc_ok(nf90_def_var(ncid, "input_norms", nf90_double, [d_n], v_in), "nf90_def_var(input_norms)")
  if (output_means) &
    call nc_ok(nf90_def_var(ncid, "output_means", nf90_double, [d_o1], v_om), "nf90_def_var(output_means)")
  if (output_norms) &
    call nc_ok(nf90_def_var(ncid, "output_norms", nf90_double, [d_o1], v_on), "nf90_def_var(output_norms)")
  if (test_data) then
    call nc_ok(nf90_def_var(ncid, "x_test", nf90_double, [d_x], v_xt), "nf90_def_var(x_test)")
    call nc_ok(nf90_def_var(ncid, "y_test", nf90_double, [d_y], v_yt), "nf90_def_var(y_test)")
  endif
  call nc_ok(nf90_enddef(ncid), "nf90_enddef")
  call nc_ok(nf90_put_var(ncid, v_nl, [3]), "nf90_put_var(num_layers)")
  call nc_ok(nf90_put_var(ncid, v_ls, [2, 3, 1]), "nf90_put_var(layer_sizes)")
  ! The weights A0 are [[1, 0], [0, 1], [1, 1]] of 3 outputs and 2 inputs, and A1 is [[1, -1, 2]]
  call nc_ok(nf90_put_var(ncid, v_a0, reshape([1.0, 0.0, 1.0, 0.0, 1.0, 1.0], [3, 2])), "nf90_put_var(A0)")
  call nc_ok(nf90_put_var(ncid, v_b0, [0.0, -5.0, 0.5]), "nf90_put_var(b0)")
  call nc_ok(nf90_put_var(ncid, v_a1, reshape([1.0, -1.0, 2.0], [1, 3])), "nf90_put_var(A1)")
  call nc_ok(nf90_put_var(ncid, v_b1, [0.25]), "nf90_put_var(b1)")
  if (input_means) call nc_ok(nf90_put_var(ncid, v_im, [1.0, 2.0]), "nf90_put_var(input_means)")
  if (input_norms) call nc_ok(nf90_put_var(ncid, v_in, [2.0, 4.0]), "nf90_put_var(input_norms)")
  if (output_means) call nc_ok(nf90_put_var(ncid, v_om, [10.0]), "nf90_put_var(output_means)")
  if (output_norms) call nc_ok(nf90_put_var(ncid, v_on, [3.0]), "nf90_put_var(output_norms)")
  if (test_data) then
    call nc_ok(nf90_put_var(ncid, v_xt, [3.0, 6.0]), "nf90_put_var(x_test)")
    call nc_ok(nf90_put_var(ncid, v_yt, [28.75]), "nf90_put_var(y_test)")
  endif
  call nc_ok(nf90_close(ncid), "nf90_close")

  call collect_error(error, nc_error)

  contains

  !> Record a failure that names a netCDF call that has failed and gives the netCDF error message, unless an
  !! earlier call has already failed, as the calls on a file after a failure usually fail too
  subroutine nc_ok(rc, call_name)
    integer,          intent(in) :: rc        !< The status that the netCDF call returned
    character(len=*), intent(in) :: call_name !< The netCDF call and the name of what it defines or writes

    if (rc == nf90_noerr) return
    if (allocated(nc_error)) return
    call fail(nc_error, "the netCDF call "//call_name//" failed in writing "//trim(fn), trim(nf90_strerror(rc)))
  end subroutine nc_ok
end subroutine write_ann_file

!> A network that is read from a file with the means and norms of the inputs and outputs, which also has test data that
!! the network reproduces
subroutine test_ann_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ANN_CS) :: ann
  real :: y(1)    ! The output of the network [a]
  real :: x4(4,2) ! Four sets of the two inputs of the network [a]
  real :: y4(4,1) ! The outputs of the network for the four sets of inputs [a]

  call remove_files([character(len=40) :: "ann_file_norm.nc"])
  call write_ann_file("ann_file_norm.nc", error, input_means=.true., input_norms=.true., &
                      output_means=.true., output_norms=.true., test_data=.true.)
  if (allocated(error)) return
  call ANN_init(ann, "ann_file_norm.nc")
  call check(error, ann%parameters, 4 + (2*3 + 3) + (3*1 + 1) + 2, &
             more="the number of parameters, which is counted from layer_sizes, so that layer_sizes was read")
  ! The inputs (3, 6) are normalized to ((3-1)/2, (6-2)/4) = (1, 1), so that the hidden neurons are
  ! (1, 1-5, 1+1+0.5) = (1, -4, 2.5), which become (1, 0, 2.5) after the rectifier, so that the output is
  ! (1 + 0 + 5 + 0.25) * 3 + 10 = 28.75
  call ANN_apply_vector_oi([3.0, 6.0], y, ann)
  call check_real(error, y(1), 28.75, more="the output of the network that is read from a file", thr=1.0e-12)
  ! An input of (1, 2) is normalized to zero, so that the hidden neurons are (0, -5, 0.5) and the output is
  ! (0 + 0 + 1 + 0.25) * 3 + 10 = 13.75
  call ANN_apply_vector_oi([1.0, 2.0], y, ann)
  call check_real(error, y(1), 13.75, more="the output of the network at the mean of the inputs", thr=1.0e-12)
  ! An input of (3, 2) is normalized to (1, 0), so that the hidden neurons are (1, -5, 1.5), which become (1, 0, 1.5),
  ! so that the output is (1 + 0 + 3 + 0.25) * 3 + 10 = 22.75
  call ANN_apply_vector_oi([3.0, 2.0], y, ann)
  call check_real(error, y(1), 22.75, more="the output with one input at its mean and one a norm above", thr=1.0e-12)
  ! An input of (-19, 42) is normalized to (-10, 10), so that the hidden neurons are (-10, 5, 0.5), which become
  ! (0, 5, 0.5), so that the output layer gives 0 - 5 + 1 + 0.25 = -3.75 and the output is -3.75 * 3 + 10 = -1.25.
  ! This would be 0 * 3 + 10 = 10 if the rectifier were applied to the output layer too.
  call ANN_apply_vector_oi([-19.0, 42.0], y, ann)
  call check_real(error, y(1), -1.25, &
                  more="a negative output of the last layer, which has no rectifier", thr=1.0e-12)
  ! The production code applies the network to arrays, with the same outputs for each set of inputs
  x4(:,:) = reshape([3.0, 1.0, 3.0, -19.0, 6.0, 2.0, 2.0, 42.0], [4, 2])
  call ANN_apply_array_sio(4, x4, y4, ann)
  call check_real_array(error, y4(:,1), [28.75, 13.75, 22.75, -1.25], &
                        more="the outputs of ANN_apply_array_sio with normalization", thr=1.0e-12)
  call ANN_end(ann)
  call remove_files([character(len=40) :: "ann_file_norm.nc"])
end subroutine test_ann_file

!> A network that is read from a file that does not have normalization, so that the defaults are used
subroutine test_ann_file_plain(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ANN_CS) :: ann
  real :: y(1)    ! The output of the network [a]
  real :: x3(3,2) ! Three sets of the two inputs of the network [a]
  real :: y3(3,1) ! The outputs of the network for the three sets of inputs [a]

  call remove_files([character(len=40) :: "ann_file_plain.nc"])
  call write_ann_file("ann_file_plain.nc", error, input_means=.false., input_norms=.false., &
                      output_means=.false., output_norms=.false., test_data=.false.)
  if (allocated(error)) return
  call ANN_init(ann, "ann_file_plain.nc")
  ! The hidden neurons are (3, 6-5, 3+6+0.5) = (3, 1, 9.5), so that the output is 3 - 1 + 19 + 0.25 = 21.25
  call ANN_apply_vector_oi([3.0, 6.0], y, ann)
  call check_real(error, y(1), 21.25, more="the output without normalization", thr=1.0e-12)
  call ANN_apply_vector_oi([0.0, 0.0], y, ann)
  ! The hidden neurons of zero inputs are (0, -5, 0.5), which become (0, 0, 0.5), so that the output is 1 + 0.25
  call check_real(error, y(1), 1.25, &
                  more="the output of zero inputs without normalization", thr=1.0e-12)
  ! The hidden neurons of (-10, 10) are (-10, 5, 0.5), which become (0, 5, 0.5), so that the output is
  ! 0 - 5 + 1 + 0.25 = -3.75, which would be 0 if the rectifier were applied to the output layer too
  call ANN_apply_vector_oi([-10.0, 10.0], y, ann)
  call check_real(error, y(1), -3.75, &
                  more="a negative output without normalization, as the last layer has no rectifier", thr=1.0e-12)
  x3(:,:) = reshape([3.0, 0.0, -10.0, 6.0, 0.0, 10.0], [3, 2])
  call ANN_apply_array_sio(3, x3, y3, ann)
  call check_real_array(error, y3(:,1), [21.25, 1.25, -3.75], &
                        more="the outputs of ANN_apply_array_sio without normalization", thr=1.0e-12)
  call check(error, ann%parameters, 4 + (2*3 + 3) + (3*1 + 1) + 2, &
             more="the number of parameters, which is counted from layer_sizes, so that layer_sizes was read")
  call ANN_end(ann)
  call remove_files([character(len=40) :: "ann_file_plain.nc"])
end subroutine test_ann_file_plain

!> A network that is read from a file with the means of the inputs and the norms of the outputs but not the others,
!! so that the norms of the inputs keep their default of 1 and the means of the outputs their default of 0
subroutine test_ann_file_in_means_out_norms(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ANN_CS) :: ann
  real :: y(1) ! The output of the network [a]

  call remove_files([character(len=40) :: "ann_file_in_means_out_norms.nc"])
  call write_ann_file("ann_file_in_means_out_norms.nc", error, input_means=.true., input_norms=.false., &
                      output_means=.false., output_norms=.true., test_data=.false.)
  if (allocated(error)) return
  call ANN_init(ann, "ann_file_in_means_out_norms.nc")
  ! The inputs (3, 6) become (3-1, 6-2) = (2, 4), so that the hidden neurons are (2, 4-5, 2+4+0.5) = (2, -1, 6.5),
  ! which become (2, 0, 6.5), so that the output is (2 - 0 + 13 + 0.25) * 3 + 0 = 45.75.  With the input norms of
  ! the full file this would be 6.25 * 3 = 18.75, and with its output means it would be 55.75.
  call ANN_apply_vector_oi([3.0, 6.0], y, ann)
  call check_real(error, y(1), 45.75, more="the output with only the input means and output norms", thr=1.0e-12)
  ! An input of (1, 2) becomes zero, so that the hidden neurons are (0, -5, 0.5) and the output is 1.25 * 3 = 3.75
  call ANN_apply_vector_oi([1.0, 2.0], y, ann)
  call check_real(error, y(1), 3.75, more="the output at the input means, with only the output norms", thr=1.0e-12)
  call ANN_end(ann)
  call remove_files([character(len=40) :: "ann_file_in_means_out_norms.nc"])
end subroutine test_ann_file_in_means_out_norms

!> A network that is read from a file with the norms of the inputs and the means of the outputs but not the others,
!! so that the means of the inputs keep their default of 0 and the norms of the outputs their default of 1
subroutine test_ann_file_in_norms_out_means(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(ANN_CS) :: ann
  real :: y(1) ! The output of the network [a]

  call remove_files([character(len=40) :: "ann_file_in_norms_out_means.nc"])
  call write_ann_file("ann_file_in_norms_out_means.nc", error, input_means=.false., input_norms=.true., &
                      output_means=.true., output_norms=.false., test_data=.false.)
  if (allocated(error)) return
  call ANN_init(ann, "ann_file_in_norms_out_means.nc")
  ! The inputs (3, 6) become (3/2, 6/4) = (1.5, 1.5), so that the hidden neurons are (1.5, 1.5-5, 1.5+1.5+0.5)
  ! = (1.5, -3.5, 3.5), which become (1.5, 0, 3.5), so that the output is (1.5 - 0 + 7 + 0.25) * 1 + 10 = 18.75.
  ! With the input means of the full file this would be 16.25, and with its output norms it would be 36.25.
  call ANN_apply_vector_oi([3.0, 6.0], y, ann)
  call check_real(error, y(1), 18.75, more="the output with only the input norms and output means", thr=1.0e-12)
  ! Zero inputs stay zero, so that the hidden neurons are (0, -5, 0.5) and the output is 1.25 + 10 = 11.25
  call ANN_apply_vector_oi([0.0, 0.0], y, ann)
  call check_real(error, y(1), 11.25, more="the output of zero inputs, with only the output means", thr=1.0e-12)
  call ANN_end(ann)
  call remove_files([character(len=40) :: "ann_file_in_norms_out_means.nc"])
end subroutine test_ann_file_in_norms_out_means

end module MOM_ANN_file_tests
