! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the MOM6 wrappers of the coupler types (MOM_coupler_types, via MOM_couplertype_infra and the FMS
!! coupler_types_mod).
!!
!! The coupler types are normally populated from a field table, which a unit test does not have.  Instead,
!! these tests build a 1-d parent type by hand, by setting the public components of the FMS type (set,
!! num_bcs, bc(:), and within each boundary condition its name, flux_type, num_fields and field(:)%name).
!! This relies on FMS internals, but not on anything beyond the public components of the FMS types, and
!! every place that does so says so.  The 2-d and 3-d types are then made from this parent by the MOM6
!! spawn wrappers, so that their bookkeeping and the allocation of their arrays are done by FMS itself,
!! and the copy, increment, rescale, set and extract wrappers act on real data.  The values in the types
!! are set and read directly (another use of the public FMS components) so that each operation is tested
!! independently of the others.  All of the values are small integers times powers of 2, so the results
!! must match exactly.
!!
!! The rotation of data by set_coupler_type_data and extract_coupler_type_data is tested against an
!! explicit index map, not against MOM_array_transform: a quarter turn of an m by n array A gives the
!! n by m array B with B(a,b) = A(b,n+1-a).
module MOM_coupler_types_tests

use MOM_coupler_types, only : coupler_1d_bc_type, coupler_2d_bc_type, coupler_3d_bc_type
use MOM_coupler_types, only : coupler_type_spawn, coupler_type_destructor, coupler_type_initialized
use MOM_coupler_types, only : coupler_type_copy_data, coupler_type_increment_data, coupler_type_rescale_data
use MOM_coupler_types, only : set_coupler_type_data, extract_coupler_type_data
use MOM_coupler_types, only : ind_flux, ind_alpha, ind_csurf
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real_array, to_string
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

integer, parameter :: n_bcs = 2    !< The number of boundary conditions in the hand-built parent type
integer, parameter :: n_fields = 2 !< The number of fields in each boundary condition of the parent type
character(len=*), parameter :: gas_flux = "air_sea_gas_flux"     !< The flux type of the first boundary condition
character(len=*), parameter :: deposition = "air_sea_deposition" !< The flux type of the second boundary condition
!> The flux types of the boundary conditions in the parent type
character(len=24), parameter :: flux_types(n_bcs) = [character(len=24) :: gas_flux, deposition]
!> The names of the boundary conditions in the parent type
character(len=8), parameter :: bc_names(n_bcs) = [character(len=8) :: "gas", "dep"]
!> The names of the fields of the boundary conditions in the parent type
character(len=8), parameter :: field_names(n_fields,n_bcs) = &
    reshape([character(len=8) :: "alpha", "csurf", "flux", "depo"], [n_fields, n_bcs])

contains

!> Collect the tests of the coupler types
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("coupler types that are not set", test_unset_types), &
      new_unittest("spawning set coupler types without boundary conditions", test_empty_spawns), &
      new_unittest("spawning coupler types with boundary conditions", test_spawned_fields), &
      new_unittest("setting and extracting coupler type data", test_set_extract), &
      new_unittest("copying coupler type data", test_copy_data), &
      new_unittest("incrementing and rescaling coupler type data", test_increment_rescale), &
      new_unittest("rotated setting and extraction of coupler type data", test_rotated_data) &
      ]
end subroutine collect_tests

!> The wrappers pass types that are not set through without initializing them and without failing.
!! A spawn with as_needed returns at once if its parent is not set (FMS CT_spawn_*), and without
!! as_needed the same spawns would be fatal errors; the operations on data loop over no boundary
!! conditions, as num_bcs is 0.
subroutine test_unset_types(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(coupler_1d_bc_type) :: c1
  type(coupler_2d_bc_type) :: a2, b2
  type(coupler_3d_bc_type) :: a3, b3
  real, allocatable :: weights(:,:,:) ! Weights for the layers of a 3-d type [nondim]
  integer :: idim(4), jdim(4), kdim(2)

  call test_fixture_init(fx, "coupler_unset")
  call grid_extents(fx, idim, jdim, kdim)
  call check(error, coupler_type_initialized(c1), .false., more="a 1-d coupler type is not initialized at first")
  call check(error, coupler_type_initialized(a2), .false., more="a 2-d coupler type is not initialized at first")
  call check(error, coupler_type_initialized(a3), .false., more="a 3-d coupler type is not initialized at first")

  call coupler_type_spawn(c1, b2, idim, jdim, as_needed=.true.)
  call check(error, coupler_type_initialized(b2), .false., more="a 2-d type spawned from a 1-d type that is not set")
  call coupler_type_spawn(a2, b2, idim, jdim, suffix="_a", as_needed=.true.)
  call check(error, coupler_type_initialized(b2), .false., more="a 2-d type spawned from a 2-d type that is not set")
  call coupler_type_spawn(a3, b2, idim, jdim, as_needed=.true.)
  call check(error, coupler_type_initialized(b2), .false., more="a 2-d type spawned from a 3-d type that is not set")
  call coupler_type_spawn(c1, b3, idim, jdim, kdim, as_needed=.true.)
  call check(error, coupler_type_initialized(b3), .false., more="a 3-d type spawned from a 1-d type that is not set")
  call coupler_type_spawn(a2, b3, idim, jdim, kdim, as_needed=.true.)
  call check(error, coupler_type_initialized(b3), .false., more="a 3-d type spawned from a 2-d type that is not set")
  call coupler_type_spawn(a3, b3, idim, jdim, kdim, as_needed=.true.)
  call check(error, coupler_type_initialized(b3), .false., more="a 3-d type spawned from a 3-d type that is not set")

  allocate(weights(idim(3)-idim(2)+1, jdim(3)-jdim(2)+1, kdim(2)-kdim(1)+1), source=0.25)
  call coupler_type_copy_data(a2, b2)
  call coupler_type_copy_data(a3, b3)
  call coupler_type_copy_data(a2, b3)
  call coupler_type_increment_data(a2, b2)
  call coupler_type_increment_data(a3, b3)
  call coupler_type_increment_data(a3, weights, b2)
  call coupler_type_rescale_data(a2, 2.0)
  call coupler_type_rescale_data(a3, 2.0)
  call check(error, coupler_type_initialized(a2), .false., more="a 2-d source or rescaled type stays uninitialized")
  call check(error, coupler_type_initialized(a3), .false., more="a 3-d source or rescaled type stays uninitialized")
  call check(error, coupler_type_initialized(b2), .false., more="a 2-d copied or incremented type stays uninitialized")
  call check(error, coupler_type_initialized(b3), .false., more="a 3-d copied or incremented type stays uninitialized")

  call coupler_type_destructor(c1)
  call coupler_type_destructor(a2)
  call coupler_type_destructor(b2)
  call check(error, coupler_type_initialized(c1), .false., more="a destroyed 1-d type is not initialized")
  call check(error, coupler_type_initialized(a2), .false., more="a destroyed 2-d type is not initialized")
  call check(error, coupler_type_initialized(b2), .false., more="a destroyed 2-d target type is not initialized")
  ! MOM6 has no coupler_type_destructor for 3-d types (MOM_coupler_types.F90 L42-44 and
  ! MOM_couplertype_infra.F90 L42-44), although FMS has CT_destructor_3d, so a3 and b3 are not destroyed.
  call test_fixture_end(fx)
end subroutine test_unset_types

!> Spawns from a parent that is set but has no boundary conditions take the full path through FMS
!! CT_spawn_*, which records the index extents in the new type and marks it as set.
subroutine test_empty_spawns(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(coupler_1d_bc_type) :: c1
  type(coupler_2d_bc_type) :: a2, b2, x2
  type(coupler_3d_bc_type) :: a3, b3, x3
  integer :: idim(4), jdim(4), kdim(2)    ! The extents of the shared grid
  integer :: idim2(4), jdim2(4), kdim2(2) ! Other extents, for spawns from 2-d and 3-d parents

  call test_fixture_init(fx, "coupler_empty")
  call grid_extents(fx, idim, jdim, kdim)
  idim2 = [0, 2, 5, 8] ; jdim2 = [2, 3, 5, 6] ; kdim2 = [0, 3]

  ! Setting the set flag of the parent relies on an FMS internal; its num_bcs is 0 by default.
  c1%set = .true.
  call coupler_type_spawn(c1, b2, idim, jdim, suffix="_b", as_needed=.true.)
  call check_extents_2d(error, b2, idim, jdim, 0, "2-d type spawned from an empty 1-d type")
  call coupler_type_spawn(c1, b3, idim, jdim, kdim)
  call check_extents_3d(error, b3, idim, jdim, kdim, 0, "3-d type spawned from an empty 1-d type")
  call coupler_type_spawn(b2, a2, idim2, jdim2, suffix="_a")
  call check_extents_2d(error, a2, idim2, jdim2, 0, "2-d type spawned from an empty 2-d type")
  call coupler_type_spawn(b2, a3, idim2, jdim2, kdim2)
  call check_extents_3d(error, a3, idim2, jdim2, kdim2, 0, "3-d type spawned from an empty 2-d type")
  call coupler_type_spawn(b3, x2, idim2, jdim2)
  call check_extents_2d(error, x2, idim2, jdim2, 0, "2-d type spawned from an empty 3-d type")
  call coupler_type_spawn(b3, x3, idim2, jdim2, kdim2, suffix="_x")
  call check_extents_3d(error, x3, idim2, jdim2, kdim2, 0, "3-d type spawned from an empty 3-d type")

  ! With as_needed, a spawn into a type that is already set does nothing.
  call coupler_type_spawn(c1, b2, idim2, jdim2, as_needed=.true.)
  call check_extents_2d(error, b2, idim, jdim, 0, "2-d type respawned with as_needed")
  call coupler_type_spawn(a2, b3, idim2, jdim2, kdim2, as_needed=.true.)
  call check_extents_3d(error, b3, idim, jdim, kdim, 0, "3-d type respawned with as_needed")

  call coupler_type_destructor(b2)
  call check(error, coupler_type_initialized(b2), .false., more="a destroyed empty 2-d type is not initialized")
  call coupler_type_destructor(c1)
  call check(error, coupler_type_initialized(c1), .false., more="a destroyed empty 1-d type is not initialized")
  call coupler_type_destructor(a2) ; call coupler_type_destructor(x2)
  call test_fixture_end(fx)
end subroutine test_empty_spawns

!> Spawns from a parent with boundary conditions copy the boundary conditions, add the suffix to the
!! names of the fields, and allocate zeroed arrays of values over the data domain and layers.
subroutine test_spawned_fields(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(coupler_1d_bc_type) :: c1
  type(coupler_2d_bc_type) :: a2, b2, x2
  type(coupler_3d_bc_type) :: a3, b3, x3
  integer :: idim(4), jdim(4), kdim(2)

  call test_fixture_init(fx, "coupler_spawn")
  call grid_extents(fx, idim, jdim, kdim)
  call build_parent(c1)

  call coupler_type_spawn(c1, b2, idim, jdim, suffix="_b2")
  call check_spawned_2d(error, b2, idim, jdim, "_b2", "2-d type spawned from a 1-d type")
  call coupler_type_spawn(c1, b3, idim, jdim, kdim, suffix="_b3")
  call check_spawned_3d(error, b3, idim, jdim, kdim, "_b3", "3-d type spawned from a 1-d type")
  call coupler_type_spawn(b2, a2, idim, jdim, suffix="_a2")
  call check_spawned_2d(error, a2, idim, jdim, "_b2_a2", "2-d type spawned from a 2-d type")
  call coupler_type_spawn(b2, a3, idim, jdim, kdim, suffix="_a3")
  call check_spawned_3d(error, a3, idim, jdim, kdim, "_b2_a3", "3-d type spawned from a 2-d type")
  call coupler_type_spawn(b3, x2, idim, jdim, suffix="_x2")
  call check_spawned_2d(error, x2, idim, jdim, "_b3_x2", "2-d type spawned from a 3-d type")
  call coupler_type_spawn(b3, x3, idim, jdim, kdim, suffix="_x3")
  call check_spawned_3d(error, x3, idim, jdim, kdim, "_b3_x3", "3-d type spawned from a 3-d type")

  call coupler_type_destructor(b2)
  call check(error, coupler_type_initialized(b2), .false., more="a destroyed 2-d type is not initialized")
  call check(error, b2%num_bcs, 0, more="a destroyed 2-d type has no boundary conditions")
  call coupler_type_destructor(c1)
  call check(error, coupler_type_initialized(c1), .false., more="a destroyed 1-d type is not initialized")
  call coupler_type_destructor(a2) ; call coupler_type_destructor(x2)
  ! There is no MOM6 destructor for the 3-d types a3, b3 and x3 (see test_unset_types).
  call test_fixture_end(fx)
end subroutine test_spawned_fields

!> set_coupler_type_data and extract_coupler_type_data without rotation, with their choices of
!! field, scaling, halo and array extents.
subroutine test_set_extract(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(coupler_1d_bc_type) :: c1
  type(coupler_2d_bc_type) :: s2
  real, allocatable :: arr_c(:,:)  ! An array on the computational domain [arbitrary]
  real, allocatable :: arr_d(:,:)  ! An array on the data domain [arbitrary]
  real, allocatable :: expect(:,:) ! The expected values on the data domain [arbitrary]
  logical, allocatable :: halo1(:,:) ! True within a halo of width 1 of the computational domain
  integer :: idim(4), jdim(4), kdim(2)
  integer :: i, j, isd, isc, iec, jsd, jsc, jec

  call test_fixture_init(fx, "coupler_set_extract")
  call grid_extents(fx, idim, jdim, kdim)
  isd = idim(1) ; isc = idim(2) ; iec = idim(3) ; jsd = jdim(1) ; jsc = jdim(2) ; jec = jdim(3)
  call build_parent(c1)
  call coupler_type_spawn(c1, s2, idim, jdim)
  halo1 = halo_mask(idim, jdim, 1)

  allocate(arr_c(iec-isc+1, jec-jsc+1), arr_d(idim(4)-isd+1, jdim(4)-jsd+1))
  do j=1,size(arr_c,2) ; do i=1,size(arr_c,1) ; arr_c(i,j) = 500.0 + 10.0*i + j ; enddo ; enddo
  do j=1,size(arr_d,2) ; do i=1,size(arr_d,1) ; arr_d(i,j) = 700.0 + 10.0*i + j ; enddo ; enddo

  ! By default the surface concentration is set, in the computational domain of an array of its size.
  call set_coupler_type_data(arr_c, 1, s2)
  expect = 0.0 * pattern_2d(idim, jdim, 1, 1)
  expect(isc-isd+1:iec-isd+1, jsc-jsd+1:jec-jsd+1) = arr_c(:,:)
  call check_values_2d(error, s2, 1, ind_csurf, expect, "set by default")
  call check_values_2d(error, s2, 1, ind_alpha, 0.0*expect, "not set by default")
  ! The solubility is set with solubility=.true., here with scaling.
  call set_coupler_type_data(arr_c, 1, s2, solubility=.true., scale_factor=0.5)
  call check_values_2d(error, s2, 1, ind_alpha, 0.5*expect, "set as a scaled solubility")
  ! A field of another boundary condition is set over a halo from an array on the data domain.
  call set_coupler_type_data(arr_d, 2, s2, field_index=2, halo_size=1, idim=idim, jdim=jdim)
  expect = merge(arr_d, 0.0, halo1)
  call check_values_2d(error, s2, 2, 2, expect, "set with field_index, halo_size, idim and jdim")
  call check_values_2d(error, s2, 2, 1, 0.0*expect, "not set by a set of another field")

  ! By default the flux (field ind_flux, the solubility above) is extracted to an array of the computational size.
  call extract_coupler_type_data(s2, 1, arr_c)
  deallocate(expect) ; allocate(expect(size(arr_c,1), size(arr_c,2)))
  do j=1,size(arr_c,2) ; do i=1,size(arr_c,1) ; expect(i,j) = 0.5 * (500.0 + 10.0*i + j) ; enddo ; enddo
  call check_real_array(error, pack(arr_c, .true.), pack(expect, .true.), more="extracted by default")
  ! Extract a field over a halo, with scaling, to an array on the data domain.
  call set_values_2d(s2, idim, jdim, 1.0)
  call extract_coupler_type_data(s2, 2, arr_d, scale_factor=2.0, halo_size=1, idim=idim, jdim=jdim, field_index=1)
  expect = 2.0 * pattern_2d(idim, jdim, 2, 1)
  call check_real_array(error, pack(arr_d, halo1), pack(expect, halo1), &
                        more="extracted with field_index, scale_factor, halo_size, idim and jdim")

  call coupler_type_destructor(s2) ; call coupler_type_destructor(c1)
  call test_fixture_end(fx)
end subroutine test_set_extract

!> coupler_type_copy_data for 2-d, 3-d and 2-d to 3-d types, with their choices of boundary
!! conditions, fields, halos and layers.
subroutine test_copy_data(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(coupler_1d_bc_type) :: c1
  type(coupler_2d_bc_type) :: s2, d2
  type(coupler_3d_bc_type) :: s3, d3
  logical, allocatable :: comp(:,:)  ! True in the computational domain
  logical, allocatable :: halo1(:,:) ! True within a halo of width 1 of the computational domain
  integer :: idim(4), jdim(4), kdim(2)
  integer :: k, n, m

  call test_fixture_init(fx, "coupler_copy")
  call grid_extents(fx, idim, jdim, kdim)
  call build_parent(c1)
  call coupler_type_spawn(c1, s2, idim, jdim) ; call coupler_type_spawn(c1, d2, idim, jdim)
  call coupler_type_spawn(c1, s3, idim, jdim, kdim) ; call coupler_type_spawn(c1, d3, idim, jdim, kdim)
  comp = halo_mask(idim, jdim, 0) ; halo1 = halo_mask(idim, jdim, 1)
  call set_values_2d(s2, idim, jdim, 1.0)
  call set_values_3d(s3, idim, jdim, kdim, 1.0)

  ! By default every field is copied, in the computational domain only.
  call coupler_type_copy_data(s2, d2)
  do n=1,n_bcs ; do m=1,n_fields
    call check_values_2d(error, d2, n, m, merge(pattern_2d(idim, jdim, n, m), 0.0, comp), "copied 2-d data")
  enddo ; enddo
  ! A single field over a halo
  call set_values_2d(d2, idim, jdim, 0.0)
  call coupler_type_copy_data(s2, d2, halo_size=1, bc_index=2, field_index=1)
  do n=1,n_bcs ; do m=1,n_fields
    call check_values_2d(error, d2, n, m, merge(pattern_2d(idim, jdim, n, m), 0.0, halo1 .and. (n==2) .and. (m==1)), &
                         "2-d data copied with halo_size, bc_index and field_index")
  enddo ; enddo
  ! The boundary conditions that are copied may be chosen by their flux types and pass_through_ice.
  call set_values_2d(d2, idim, jdim, 0.0)
  call coupler_type_copy_data(s2, d2, only_flux_type=deposition)
  call check_copied_bcs_2d(error, d2, idim, jdim, comp, [.false., .true.], "2-d data copied with only_flux_type")
  call set_values_2d(d2, idim, jdim, 0.0)
  call coupler_type_copy_data(s2, d2, exclude_flux_type=deposition)
  call check_copied_bcs_2d(error, d2, idim, jdim, comp, [.true., .false.], "2-d data copied with exclude_flux_type")
  call set_values_2d(d2, idim, jdim, 0.0)
  call coupler_type_copy_data(s2, d2, pass_through_ice=.false.)
  call check_copied_bcs_2d(error, d2, idim, jdim, comp, [.false., .true.], "2-d data copied with pass_through_ice")

  ! 3-d data
  call coupler_type_copy_data(s3, d3)
  do k=kdim(1),kdim(2) ; do n=1,n_bcs ; do m=1,n_fields
    call check_values_3d(error, d3, n, m, k, merge(pattern_2d(idim, jdim, n, m, k), 0.0, comp), "copied 3-d data")
  enddo ; enddo ; enddo
  call set_values_3d(d3, idim, jdim, kdim, 0.0)
  call coupler_type_copy_data(s3, d3, halo_size=1, bc_index=1, field_index=2)
  do k=kdim(1),kdim(2) ; do n=1,n_bcs ; do m=1,n_fields
    call check_values_3d(error, d3, n, m, k, &
        merge(pattern_2d(idim, jdim, n, m, k), 0.0, halo1 .and. (n==1) .and. (m==2)), &
        "3-d data copied with halo_size, bc_index and field_index")
  enddo ; enddo ; enddo
  call set_values_3d(d3, idim, jdim, kdim, 0.0)
  call coupler_type_copy_data(s3, d3, only_flux_type=gas_flux, pass_through_ice=.true.)
  do k=kdim(1),kdim(2) ; do n=1,n_bcs ; do m=1,n_fields
    call check_values_3d(error, d3, n, m, k, merge(pattern_2d(idim, jdim, n, m, k), 0.0, comp .and. (n==1)), &
                         "3-d data copied with only_flux_type and pass_through_ice")
  enddo ; enddo ; enddo
  call set_values_3d(d3, idim, jdim, kdim, 0.0)
  call coupler_type_copy_data(s3, d3, exclude_flux_type=gas_flux)
  do k=kdim(1),kdim(2) ; do n=1,n_bcs ; do m=1,n_fields
    call check_values_3d(error, d3, n, m, k, merge(pattern_2d(idim, jdim, n, m, k), 0.0, comp .and. (n==2)), &
                         "3-d data copied with exclude_flux_type")
  enddo ; enddo ; enddo

  ! 2-d data copied into some of the layers of a 3-d type.  FMS CT_copy_data_2d_3d takes the larger
  ! of var%ke and ind3_end as the last layer, so ind3_end is given as var%ke here.
  call set_values_3d(d3, idim, jdim, kdim, 0.0)
  call coupler_type_copy_data(s2, d3, bc_index=2, ind3_start=2, ind3_end=kdim(2))
  do k=kdim(1),kdim(2) ; do n=1,n_bcs ; do m=1,n_fields
    call check_values_3d(error, d3, n, m, k, merge(pattern_2d(idim, jdim, n, m), 0.0, comp .and. (n==2) .and. (k>=2)), &
                         "2-d data copied into layers 2 and below of a 3-d type with bc_index")
  enddo ; enddo ; enddo

  call coupler_type_destructor(s2) ; call coupler_type_destructor(d2) ; call coupler_type_destructor(c1)
  call test_fixture_end(fx)
end subroutine test_copy_data

!> coupler_type_increment_data in its three forms, and coupler_type_rescale_data for 2-d and 3-d types
subroutine test_increment_rescale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(coupler_1d_bc_type) :: c1
  type(coupler_2d_bc_type) :: s2, d2
  type(coupler_3d_bc_type) :: s3, d3
  real, allocatable :: weights(:,:,:) ! Weights for the layers of a 3-d type [nondim]
  real, allocatable :: expect(:,:)    ! The expected values on the data domain [arbitrary]
  real :: wt_k(5)                     ! The weights of the layers, which sum to 1 [nondim]
  logical, allocatable :: comp(:,:)  ! True in the computational domain
  logical, allocatable :: halo1(:,:) ! True within a halo of width 1 of the computational domain
  integer :: idim(4), jdim(4), kdim(2)
  integer :: k, n, m

  call test_fixture_init(fx, "coupler_increment")
  call grid_extents(fx, idim, jdim, kdim)
  call build_parent(c1)
  call coupler_type_spawn(c1, s2, idim, jdim) ; call coupler_type_spawn(c1, d2, idim, jdim)
  call coupler_type_spawn(c1, s3, idim, jdim, kdim) ; call coupler_type_spawn(c1, d3, idim, jdim, kdim)
  comp = halo_mask(idim, jdim, 0) ; halo1 = halo_mask(idim, jdim, 1)

  ! 2-d increments, weighted, over a halo
  call set_values_2d(s2, idim, jdim, 1.0) ; call set_values_2d(d2, idim, jdim, 3.0)
  call coupler_type_increment_data(s2, d2, halo_size=1, scale_factor=0.5, scale_prev=2.0)
  do n=1,n_bcs ; do m=1,n_fields
    call check_values_2d(error, d2, n, m, merge(6.5, 3.0, halo1) * pattern_2d(idim, jdim, n, m), &
                         "2-d data incremented with halo_size, scale_factor and scale_prev")
  enddo ; enddo

  ! 3-d increments, weighted, over a halo, of one flux type
  call set_values_3d(s3, idim, jdim, kdim, 1.0) ; call set_values_3d(d3, idim, jdim, kdim, 3.0)
  call coupler_type_increment_data(s3, d3, halo_size=1, scale_factor=0.5, scale_prev=2.0, only_flux_type=gas_flux)
  do k=kdim(1),kdim(2) ; do n=1,n_bcs ; do m=1,n_fields
    call check_values_3d(error, d3, n, m, k, merge(6.5, 3.0, halo1 .and. (n==1)) * pattern_2d(idim, jdim, n, m, k), &
                         "3-d data incremented with halo_size, scale_factor, scale_prev and only_flux_type")
  enddo ; enddo ; enddo
  call set_values_3d(d3, idim, jdim, kdim, 3.0)
  call coupler_type_increment_data(s3, d3, exclude_flux_type=gas_flux)
  do k=kdim(1),kdim(2) ; do n=1,n_bcs ; do m=1,n_fields
    call check_values_3d(error, d3, n, m, k, merge(4.0, 3.0, comp .and. (n==2)) * pattern_2d(idim, jdim, n, m, k), &
                         "3-d data incremented with exclude_flux_type")
  enddo ; enddo ; enddo

  ! 2-d data incremented by a weighted sum over the layers of 3-d data, over a halo, with weights on the data domain
  wt_k(:) = [0.5, 0.25, 0.125, 0.0625, 0.0625]
  allocate(weights(idim(4)-idim(1)+1, jdim(4)-jdim(1)+1, kdim(2)-kdim(1)+1))
  do k=1,size(weights,3) ; weights(:,:,k) = wt_k(k) ; enddo
  call set_values_2d(d2, idim, jdim, 3.0)
  call coupler_type_increment_data(s3, weights, d2, halo_size=1)
  do n=1,n_bcs ; do m=1,n_fields
    expect = 3.0 * pattern_2d(idim, jdim, n, m)
    do k=kdim(1),kdim(2)
      expect = merge(expect + wt_k(k) * pattern_2d(idim, jdim, n, m, k), expect, halo1)
    enddo
    call check_values_2d(error, d2, n, m, expect, "2-d data incremented by weighted 3-d data with halo_size")
  enddo ; enddo

  ! Rescaling acts in the computational domain, except that a scale of 0 zeros the whole arrays.
  call set_values_2d(s2, idim, jdim, 1.0)
  call coupler_type_rescale_data(s2, 0.25)
  do n=1,n_bcs ; do m=1,n_fields
    call check_values_2d(error, s2, n, m, merge(0.25, 1.0, comp) * pattern_2d(idim, jdim, n, m), "rescaled 2-d data")
  enddo ; enddo
  call coupler_type_rescale_data(s2, 0.0)
  do n=1,n_bcs ; do m=1,n_fields
    call check_values_2d(error, s2, n, m, 0.0 * pattern_2d(idim, jdim, n, m), "2-d data rescaled by 0")
  enddo ; enddo
  call set_values_3d(s3, idim, jdim, kdim, 1.0)
  call coupler_type_rescale_data(s3, 2.0)
  do k=kdim(1),kdim(2) ; do n=1,n_bcs ; do m=1,n_fields
    call check_values_3d(error, s3, n, m, k, merge(2.0, 1.0, comp) * pattern_2d(idim, jdim, n, m, k), &
                         "rescaled 3-d data")
  enddo ; enddo ; enddo
  call coupler_type_rescale_data(s3, 0.0)
  do k=kdim(1),kdim(2) ; do n=1,n_bcs ; do m=1,n_fields
    call check_values_3d(error, s3, n, m, k, 0.0 * pattern_2d(idim, jdim, n, m, k), "3-d data rescaled by 0")
  enddo ; enddo ; enddo

  call coupler_type_destructor(s2) ; call coupler_type_destructor(d2) ; call coupler_type_destructor(c1)
  call test_fixture_end(fx)
end subroutine test_increment_rescale

!> set_coupler_type_data and extract_coupler_type_data with arrays on a grid rotated by quarter turns
!! relative to the coupler types, whose data are never rotated.  The shared grid has 4 by 3 points, so
!! the arrays with an odd number of quarter turns and no idim and jdim use a type on a square domain.
subroutine test_rotated_data(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(coupler_1d_bc_type) :: c1
  type(coupler_2d_bc_type) :: r2, q2
  real, allocatable :: arr(:,:)    ! An array on the rotated grid [arbitrary]
  real, allocatable :: expect(:,:) ! The expected values [arbitrary]
  logical, allocatable :: mask(:,:) ! True where values are compared
  integer :: idim(4), jdim(4), kdim(2)
  integer :: sq_dim(4)               ! The extents of both dimensions of the square domain
  integer :: isd, isc, iec, ied, jsd, jsc, jec, jed, turns

  call test_fixture_init(fx, "coupler_rotated")
  call grid_extents(fx, idim, jdim, kdim)
  isd = idim(1) ; isc = idim(2) ; iec = idim(3) ; ied = idim(4)
  jsd = jdim(1) ; jsc = jdim(2) ; jec = jdim(3) ; jed = jdim(4)
  sq_dim = [-1, 1, 3, 5]
  call build_parent(c1)
  call coupler_type_spawn(c1, r2, idim, jdim)
  call coupler_type_spawn(c1, q2, sq_dim, sq_dim)

  ! Arrays on the data domain of the rotated grid, with idim and jdim given as the extents of the rotated
  ! grid, as MOM6 tracer packages do.  Half a turn is tested over a halo, with scaling.
  do turns=1,3
    call set_values_2d(r2, idim, jdim, 0.0)
    arr = rotated_pattern(turns, isd, ied, jsd, jed)
    if (modulo(turns, 2) == 1) then
      call set_coupler_type_data(arr, 1, r2, idim=jdim, jdim=idim, turns=turns)
      expect = merge(pattern_2d(idim, jdim, 0, 0), 0.0, halo_mask(idim, jdim, 0))
    else
      call set_coupler_type_data(arr, 1, r2, idim=idim, jdim=jdim, turns=turns, halo_size=1, scale_factor=0.5)
      expect = merge(0.5*pattern_2d(idim, jdim, 0, 0), 0.0, halo_mask(idim, jdim, 1))
    endif
    call check_values_2d(error, r2, 1, ind_csurf, expect, "set from a data-domain array with idim, jdim and turns="// &
                         trim(to_string(turns)))
  enddo
  ! Arrays on the computational domain without idim and jdim.  set_coupler_type_data rotates the array
  ! into array_unrot but then sets the field from the unrotated array_in (MOM_coupler_types.F90 L492-494).
  call set_values_2d(r2, idim, jdim, 0.0)
  arr = rotated_pattern(2, isc, iec, jsc, jec)
  call set_coupler_type_data(arr, 1, r2, turns=2)
  expect = merge(pattern_2d(idim, jdim, 0, 0), 0.0, halo_mask(idim, jdim, 0))
  call check_values_2d(error, r2, 1, ind_csurf, expect, &
                       "set from a computational-domain array with turns=2 (bug #217)")
  call set_values_2d(q2, sq_dim, sq_dim, 0.0)
  arr = rotated_pattern(1, sq_dim(2), sq_dim(3), sq_dim(2), sq_dim(3))
  call set_coupler_type_data(arr, 1, q2, turns=1)
  expect = merge(pattern_2d(sq_dim, sq_dim, 0, 0), 0.0, halo_mask(sq_dim, sq_dim, 0))
  call check_values_2d(error, q2, 1, ind_csurf, expect, &
                       "set from a square computational-domain array with turns=1 (bug #217)")

  ! Extraction of the flux (field ind_flux) to arrays on the rotated grid, compared where they are set
  deallocate(arr)
  call set_values_2d(r2, idim, jdim, 1.0, unique=.true.)
  call set_values_2d(q2, sq_dim, sq_dim, 1.0, unique=.true.)
  do turns=1,3
    if (modulo(turns, 2) == 1) then
      allocate(arr(jed-jsd+1, ied-isd+1), source=-1.0)
      call extract_coupler_type_data(r2, 1, arr, idim=jdim, jdim=idim, turns=turns)
      expect = rotated_pattern(turns, isd, ied, jsd, jed)
      mask = rotated_mask(turns, idim, jdim, 0)
    else
      allocate(arr(ied-isd+1, jed-jsd+1), source=-1.0)
      call extract_coupler_type_data(r2, 1, arr, idim=idim, jdim=jdim, turns=turns, halo_size=1, scale_factor=2.0)
      expect = 2.0 * rotated_pattern(turns, isd, ied, jsd, jed)
      mask = rotated_mask(turns, idim, jdim, 1)
    endif
    call check_real_array(error, pack(arr, mask), pack(expect, mask), &
                          more="extracted to a data-domain array with idim, jdim and turns="//trim(to_string(turns)))
    deallocate(arr)
  enddo
  allocate(arr(iec-isc+1, jec-jsc+1), source=-1.0)
  call extract_coupler_type_data(r2, 1, arr, turns=2, scale_factor=2.0)
  expect = 2.0 * rotated_pattern(2, isc, iec, jsc, jec)
  call check_real_array(error, pack(arr, .true.), pack(expect, .true.), &
                        more="extracted to a computational-domain array with turns=2")
  deallocate(arr)
  allocate(arr(sq_dim(3)-sq_dim(2)+1, sq_dim(3)-sq_dim(2)+1), source=-1.0)
  call extract_coupler_type_data(q2, 1, arr, turns=3)
  expect = rotated_pattern(3, sq_dim(2), sq_dim(3), sq_dim(2), sq_dim(3))
  call check_real_array(error, pack(arr, .true.), pack(expect, .true.), &
                        more="extracted to a square computational-domain array with turns=3")

  call coupler_type_destructor(r2) ; call coupler_type_destructor(q2) ; call coupler_type_destructor(c1)
  call test_fixture_end(fx)
end subroutine test_rotated_data

!> Build a 1-d coupler type with n_bcs boundary conditions of n_fields fields each.  This sets the public
!! components of the FMS coupler_1d_bc_type directly, as the FMS routines that populate it need a field table,
!! and so relies on FMS internals.  The first boundary condition passes through the ice and the second does not.
subroutine build_parent(c1)
  type(coupler_1d_bc_type), intent(inout) :: c1 !< The type to build
  integer :: n, m

  c1%set = .true.
  c1%num_bcs = n_bcs
  allocate(c1%bc(n_bcs))
  do n=1,n_bcs
    c1%bc(n)%name = bc_names(n)
    c1%bc(n)%flux_type = flux_types(n)
    c1%bc(n)%implementation = "test"
    c1%bc(n)%use_atm_pressure = .false.
    c1%bc(n)%use_10m_wind_speed = .false.
    c1%bc(n)%pass_through_ice = (n == 1)
    c1%bc(n)%num_fields = n_fields
    allocate(c1%bc(n)%field(n_fields))
    do m=1,n_fields
      c1%bc(n)%field(m)%name = field_names(m,n)
      ! The FMS destructor deallocates the values of every field.
      allocate(c1%bc(n)%field(m)%values(1), source=0.0)
    enddo
  enddo
end subroutine build_parent

!> The index extents of the shared grid, as the coupler types use them
subroutine grid_extents(fx, idim, jdim, kdim)
  type(test_fixture_type), intent(in)  :: fx      !< The test fixture
  integer,                 intent(out) :: idim(4) !< The i-direction data and computational extents
  integer,                 intent(out) :: jdim(4) !< The j-direction data and computational extents
  integer,                 intent(out) :: kdim(2) !< The extents of the layers

  idim = [fx%G%isd, fx%G%isc, fx%G%iec, fx%G%ied]
  jdim = [fx%G%jsd, fx%G%jsc, fx%G%jec, fx%G%jed]
  kdim = [1, fx%GV%ke]
end subroutine grid_extents

!> A distinct value for each boundary condition, field, point and layer [arbitrary]
elemental real function pattern(n, m, i, j, k)
  integer, intent(in) :: n !< The boundary condition, or 0
  integer, intent(in) :: m !< The field, or 0
  integer, intent(in) :: i !< The i-index
  integer, intent(in) :: j !< The j-index
  integer, intent(in) :: k !< The layer, or 0

  pattern = real(1000*n + 100*m + 10*i + j + 10000*k + 200)
end function pattern

!> The values of pattern() on the data domain, in an array starting at 1 [arbitrary]
function pattern_2d(idim, jdim, n, m, k) result(vals)
  integer,           intent(in) :: idim(4) !< The i-direction data and computational extents
  integer,           intent(in) :: jdim(4) !< The j-direction data and computational extents
  integer,           intent(in) :: n       !< The boundary condition
  integer,           intent(in) :: m       !< The field
  integer, optional, intent(in) :: k       !< The layer, 0 by default
  real :: vals(idim(4)-idim(1)+1, jdim(4)-jdim(1)+1) ! The values [arbitrary]
  integer :: i, j, kk

  kk = 0 ; if (present(k)) kk = k
  do j=jdim(1),jdim(4) ; do i=idim(1),idim(4)
    vals(i-idim(1)+1, j-jdim(1)+1) = pattern(n, m, i, j, kk)
  enddo ; enddo
end function pattern_2d

!> True on the data domain within a halo of a given width of the computational domain
function halo_mask(idim, jdim, halo) result(mask)
  integer, intent(in) :: idim(4) !< The i-direction data and computational extents
  integer, intent(in) :: jdim(4) !< The j-direction data and computational extents
  integer, intent(in) :: halo    !< The width of the halo
  logical :: mask(idim(4)-idim(1)+1, jdim(4)-jdim(1)+1) ! The mask
  integer :: i, j

  do j=jdim(1),jdim(4) ; do i=idim(1),idim(4)
    mask(i-idim(1)+1, j-jdim(1)+1) = (i >= idim(2)-halo) .and. (i <= idim(3)+halo) .and. &
                                     (j >= jdim(2)-halo) .and. (j <= jdim(3)+halo)
  enddo ; enddo
end function halo_mask

!> The unrotated indices of the element (a,b) of an array on a grid rotated by a number of quarter turns,
!! where the array covers the unrotated index ranges i0:i1 and j0:j1.
subroutine unrotated_index(turns, a, b, i0, i1, j0, j1, i, j)
  integer, intent(in)  :: turns  !< The number of quarter turns, 0 to 3
  integer, intent(in)  :: a, b   !< The indices in the rotated array, starting at 1
  integer, intent(in)  :: i0, i1 !< The range of unrotated i-indices covered by the array
  integer, intent(in)  :: j0, j1 !< The range of unrotated j-indices covered by the array
  integer, intent(out) :: i, j   !< The unrotated indices

  select case (turns)
    case (1) ; i = i0 - 1 + b ; j = j1 + 1 - a
    case (2) ; i = i1 + 1 - a ; j = j1 + 1 - b
    case (3) ; i = i1 + 1 - b ; j = j0 - 1 + a
    case default ; i = i0 - 1 + a ; j = j0 - 1 + b
  end select
end subroutine unrotated_index

!> The values of pattern(0,0,i,j,0) over the unrotated index ranges i0:i1 and j0:j1, in an array on a grid
!! rotated by a number of quarter turns [arbitrary]
function rotated_pattern(turns, i0, i1, j0, j1) result(vals)
  integer, intent(in) :: turns  !< The number of quarter turns, 0 to 3
  integer, intent(in) :: i0, i1 !< The range of unrotated i-indices
  integer, intent(in) :: j0, j1 !< The range of unrotated j-indices
  real, allocatable :: vals(:,:) ! The values [arbitrary]
  integer :: a, b, i, j

  if (modulo(turns, 2) == 1) then
    allocate(vals(j1-j0+1, i1-i0+1))
  else
    allocate(vals(i1-i0+1, j1-j0+1))
  endif
  do b=1,size(vals,2) ; do a=1,size(vals,1)
    call unrotated_index(turns, a, b, i0, i1, j0, j1, i, j)
    vals(a,b) = pattern(0, 0, i, j, 0)
  enddo ; enddo
end function rotated_pattern

!> True where an array on the rotated data domain maps to the unrotated computational domain or a halo of it
function rotated_mask(turns, idim, jdim, halo) result(mask)
  integer, intent(in) :: turns   !< The number of quarter turns, 0 to 3
  integer, intent(in) :: idim(4) !< The unrotated i-direction data and computational extents
  integer, intent(in) :: jdim(4) !< The unrotated j-direction data and computational extents
  integer, intent(in) :: halo    !< The width of the halo
  logical, allocatable :: mask(:,:) ! The mask
  integer :: a, b, i, j

  if (modulo(turns, 2) == 1) then
    allocate(mask(jdim(4)-jdim(1)+1, idim(4)-idim(1)+1))
  else
    allocate(mask(idim(4)-idim(1)+1, jdim(4)-jdim(1)+1))
  endif
  do b=1,size(mask,2) ; do a=1,size(mask,1)
    call unrotated_index(turns, a, b, idim(1), idim(4), jdim(1), jdim(4), i, j)
    mask(a,b) = (i >= idim(2)-halo) .and. (i <= idim(3)+halo) .and. (j >= jdim(2)-halo) .and. (j <= jdim(3)+halo)
  enddo ; enddo
end function rotated_mask

!> Set every value of a 2-d type over its data domain to a multiple of pattern(), directly through the
!! public components of the FMS type, which relies on an FMS internal.
subroutine set_values_2d(var, idim, jdim, factor, unique)
  type(coupler_2d_bc_type), intent(inout) :: var     !< The type to set
  integer,                  intent(in)    :: idim(4) !< The i-direction data and computational extents
  integer,                  intent(in)    :: jdim(4) !< The j-direction data and computational extents
  real,                     intent(in)    :: factor  !< The multiple of pattern() to set [nondim]
  logical,        optional, intent(in)    :: unique  !< If true, use pattern(0,0,i,j,0) in every field
  integer :: n, m
  logical :: same ! True if every field gets the same values

  same = .false. ; if (present(unique)) same = unique
  do n=1,var%num_bcs ; do m=1,var%bc(n)%num_fields
    if (same) then
      var%bc(n)%field(m)%values(:,:) = factor * pattern_2d(idim, jdim, 0, 0)
    else
      var%bc(n)%field(m)%values(:,:) = factor * pattern_2d(idim, jdim, n, m)
    endif
  enddo ; enddo
end subroutine set_values_2d

!> Set every value of a 3-d type over its data domain and layers to a multiple of pattern(), directly
!! through the public components of the FMS type, which relies on an FMS internal.
subroutine set_values_3d(var, idim, jdim, kdim, factor)
  type(coupler_3d_bc_type), intent(inout) :: var     !< The type to set
  integer,                  intent(in)    :: idim(4) !< The i-direction data and computational extents
  integer,                  intent(in)    :: jdim(4) !< The j-direction data and computational extents
  integer,                  intent(in)    :: kdim(2) !< The extents of the layers
  real,                     intent(in)    :: factor  !< The multiple of pattern() to set [nondim]
  integer :: k, n, m

  do n=1,var%num_bcs ; do m=1,var%bc(n)%num_fields ; do k=kdim(1),kdim(2)
    var%bc(n)%field(m)%values(:,:,k) = factor * pattern_2d(idim, jdim, n, m, k)
  enddo ; enddo ; enddo
end subroutine set_values_3d

!> Check the values of one field of a 2-d type over its data domain, read through the public
!! components of the FMS type.
subroutine check_values_2d(error, var, n, m, expect, more)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(coupler_2d_bc_type), intent(in) :: var         !< The type to check
  integer,                  intent(in) :: n           !< The boundary condition
  integer,                  intent(in) :: m           !< The field
  real,                     intent(in) :: expect(:,:) !< The expected values on the data domain [arbitrary]
  character(len=*),         intent(in) :: more        !< Context for any failure

  call check_real_array(error, pack(var%bc(n)%field(m)%values, .true.), pack(expect, .true.), &
                        more="bc "//trim(to_string(n))//", field "//trim(to_string(m))//": "//more)
end subroutine check_values_2d

!> Check the values of one layer of one field of a 3-d type over its data domain, read through the
!! public components of the FMS type.
subroutine check_values_3d(error, var, n, m, k, expect, more)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(coupler_3d_bc_type), intent(in) :: var         !< The type to check
  integer,                  intent(in) :: n           !< The boundary condition
  integer,                  intent(in) :: m           !< The field
  integer,                  intent(in) :: k           !< The layer
  real,                     intent(in) :: expect(:,:) !< The expected values on the data domain [arbitrary]
  character(len=*),         intent(in) :: more        !< Context for any failure

  call check_real_array(error, pack(var%bc(n)%field(m)%values(:,:,k), .true.), pack(expect, .true.), &
                        more="bc "//trim(to_string(n))//", field "//trim(to_string(m))// &
                        ", layer "//trim(to_string(k))//": "//more)
end subroutine check_values_3d

!> Check that the boundary conditions of a 2-d type were or were not copied from the values of
!! pattern() in the computational domain.
subroutine check_copied_bcs_2d(error, var, idim, jdim, comp, copied, more)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(coupler_2d_bc_type), intent(in) :: var         !< The type to check
  integer,                  intent(in) :: idim(4)     !< The i-direction data and computational extents
  integer,                  intent(in) :: jdim(4)     !< The j-direction data and computational extents
  logical,                  intent(in) :: comp(:,:)   !< True in the computational domain
  logical,                  intent(in) :: copied(:)   !< True for each boundary condition that is copied
  character(len=*),         intent(in) :: more        !< Context for any failure
  integer :: n, m

  do n=1,n_bcs ; do m=1,n_fields
    call check_values_2d(error, var, n, m, merge(pattern_2d(idim, jdim, n, m), 0.0, comp .and. copied(n)), more)
  enddo ; enddo
end subroutine check_copied_bcs_2d

!> Check the bookkeeping of a 2-d type made by a spawn
subroutine check_extents_2d(error, var, idim, jdim, num_bcs, more)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(coupler_2d_bc_type), intent(in) :: var     !< The type to check
  integer,                  intent(in) :: idim(4) !< The expected i-direction data and computational extents
  integer,                  intent(in) :: jdim(4) !< The expected j-direction data and computational extents
  integer,                  intent(in) :: num_bcs !< The expected number of boundary conditions
  character(len=*),         intent(in) :: more    !< Context for any failure

  call check(error, coupler_type_initialized(var), .true., more=more//" is initialized")
  call check(error, var%num_bcs, num_bcs, more=more//" num_bcs")
  call check(error, all([var%isd, var%isc, var%iec, var%ied] == idim), &
             more=more//" has i-extents "//ints_string([var%isd, var%isc, var%iec, var%ied])// &
                  ", expected "//ints_string(idim))
  call check(error, all([var%jsd, var%jsc, var%jec, var%jed] == jdim), &
             more=more//" has j-extents "//ints_string([var%jsd, var%jsc, var%jec, var%jed])// &
                  ", expected "//ints_string(jdim))
end subroutine check_extents_2d

!> Check the bookkeeping of a 3-d type made by a spawn
subroutine check_extents_3d(error, var, idim, jdim, kdim, num_bcs, more)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(coupler_3d_bc_type), intent(in) :: var     !< The type to check
  integer,                  intent(in) :: idim(4) !< The expected i-direction data and computational extents
  integer,                  intent(in) :: jdim(4) !< The expected j-direction data and computational extents
  integer,                  intent(in) :: kdim(2) !< The expected extents of the layers
  integer,                  intent(in) :: num_bcs !< The expected number of boundary conditions
  character(len=*),         intent(in) :: more    !< Context for any failure

  call check(error, coupler_type_initialized(var), .true., more=more//" is initialized")
  call check(error, var%num_bcs, num_bcs, more=more//" num_bcs")
  call check(error, all([var%isd, var%isc, var%iec, var%ied] == idim), &
             more=more//" has i-extents "//ints_string([var%isd, var%isc, var%iec, var%ied])// &
                  ", expected "//ints_string(idim))
  call check(error, all([var%jsd, var%jsc, var%jec, var%jed] == jdim), &
             more=more//" has j-extents "//ints_string([var%jsd, var%jsc, var%jec, var%jed])// &
                  ", expected "//ints_string(jdim))
  call check(error, var%ks, kdim(1), more=more//" ks")
  call check(error, var%ke, kdim(2), more=more//" ke")
end subroutine check_extents_3d

!> Check a 2-d type spawned from the parent built by build_parent: its extents, boundary conditions,
!! the names of its fields and the extents and values of their arrays.
subroutine check_spawned_2d(error, var, idim, jdim, suffix, more)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(coupler_2d_bc_type), intent(in) :: var     !< The type to check
  integer,                  intent(in) :: idim(4) !< The expected i-direction data and computational extents
  integer,                  intent(in) :: jdim(4) !< The expected j-direction data and computational extents
  character(len=*),         intent(in) :: suffix  !< The expected suffix of the names of the fields
  character(len=*),         intent(in) :: more    !< Context for any failure
  integer :: n, m

  call check_extents_2d(error, var, idim, jdim, n_bcs, more)
  if (.not.associated(var%bc)) then
    call check(error, .false., more=more//" has no array of boundary conditions") ; return
  endif
  call check(error, size(var%bc), n_bcs, more=more//" size of bc")
  do n=1,min(n_bcs, size(var%bc))
    call check(error, trim(var%bc(n)%name), trim(bc_names(n)), more=more//" bc name")
    call check(error, trim(var%bc(n)%flux_type), trim(flux_types(n)), &
               more=more//" flux_type")
    call check(error, var%bc(n)%pass_through_ice .eqv. (n == 1), more=more//" pass_through_ice")
    call check(error, var%bc(n)%num_fields, n_fields, more=more//" num_fields")
    do m=1,min(n_fields, var%bc(n)%num_fields)
      call check(error, trim(var%bc(n)%field(m)%name), trim(field_names(m,n))//suffix, more=more//" field name")
      call check(error, all(lbound(var%bc(n)%field(m)%values) == [idim(1), jdim(1)]) .and. &
                        all(ubound(var%bc(n)%field(m)%values) == [idim(4), jdim(4)]), &
                 more=more//" bounds of the values of bc "//trim(to_string(n))//" field "//trim(to_string(m)))
      call check(error, all(var%bc(n)%field(m)%values == 0.0), more=more//" values are zero")
    enddo
  enddo
end subroutine check_spawned_2d

!> Check a 3-d type spawned from the parent built by build_parent: its extents, boundary conditions,
!! the names of its fields and the extents and values of their arrays.
subroutine check_spawned_3d(error, var, idim, jdim, kdim, suffix, more)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  type(coupler_3d_bc_type), intent(in) :: var     !< The type to check
  integer,                  intent(in) :: idim(4) !< The expected i-direction data and computational extents
  integer,                  intent(in) :: jdim(4) !< The expected j-direction data and computational extents
  integer,                  intent(in) :: kdim(2) !< The expected extents of the layers
  character(len=*),         intent(in) :: suffix  !< The expected suffix of the names of the fields
  character(len=*),         intent(in) :: more    !< Context for any failure
  integer :: n, m

  call check_extents_3d(error, var, idim, jdim, kdim, n_bcs, more)
  if (.not.associated(var%bc)) then
    call check(error, .false., more=more//" has no array of boundary conditions") ; return
  endif
  call check(error, size(var%bc), n_bcs, more=more//" size of bc")
  do n=1,min(n_bcs, size(var%bc))
    call check(error, trim(var%bc(n)%name), trim(bc_names(n)), more=more//" bc name")
    call check(error, trim(var%bc(n)%flux_type), trim(flux_types(n)), &
               more=more//" flux_type")
    call check(error, var%bc(n)%pass_through_ice .eqv. (n == 1), more=more//" pass_through_ice")
    call check(error, var%bc(n)%num_fields, n_fields, more=more//" num_fields")
    do m=1,min(n_fields, var%bc(n)%num_fields)
      call check(error, trim(var%bc(n)%field(m)%name), trim(field_names(m,n))//suffix, more=more//" field name")
      call check(error, all(lbound(var%bc(n)%field(m)%values) == [idim(1), jdim(1), kdim(1)]) .and. &
                        all(ubound(var%bc(n)%field(m)%values) == [idim(4), jdim(4), kdim(2)]), &
                 more=more//" bounds of the values of bc "//trim(to_string(n))//" field "//trim(to_string(m)))
      call check(error, all(var%bc(n)%field(m)%values == 0.0), more=more//" values are zero")
    enddo
  enddo
end subroutine check_spawned_3d

!> A list of integers as a string
function ints_string(vals) result(str)
  integer, intent(in) :: vals(:) !< The integers
  character(len=:), allocatable :: str ! The list
  integer :: n

  str = "["
  do n=1,size(vals)
    str = str//trim(to_string(vals(n)))
    if (n < size(vals)) str = str//", "
  enddo
  str = str//"]"
end function ints_string

end module MOM_coupler_types_tests
