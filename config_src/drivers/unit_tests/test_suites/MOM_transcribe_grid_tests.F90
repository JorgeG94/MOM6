! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the copies between the dynamic horizontal grid and the ocean grid, MOM_transcribe_grid.
!!
!! The shared grid of the tests is copied to a dynamic horizontal grid, which is given topographic depths at the
!! velocity points, and that is copied to a second ocean grid with a reference height and back.  In another test,
!! which does not depend on the values of the shared grid, every field of a dynamic grid is given its own values,
!! with junk in the periodic halos of the fields whose halos are updated, and is copied to an ocean grid with a
!! reference height and back; every field of both copies is compared, including the halos.  The point queries are
!! tried on the cells of the shared grid and on a cell whose corners are moved.
!!
!! The tests of collect_known_bug_tests fail on purpose until the bugs #370 (the porous barrier
!! heights are shifted by the reference height with the wrong sign) and #371 (copies between grids
!! with halos of different widths take their values from the wrong points) are fixed.
module MOM_transcribe_grid_tests

use MOM_domains, only : clone_MOM_domain, deallocate_MOM_domain, MOM_domain_type
use MOM_dyn_horgrid, only : dyn_horgrid_type, create_dyn_horgrid, destroy_dyn_horgrid
use MOM_grid, only : ocean_grid_type, MOM_grid_init, MOM_grid_end, isPointInCell, get_global_grid_size
use MOM_hor_index, only : hor_index_type, hor_index_init
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real, fail, to_string
use MOM_transcribe_grid, only : copy_dyngrid_to_MOM_grid, copy_MOM_grid_to_dyngrid
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_known_bug_tests

!>@{ The positions of the fields on the grid: tracer, u, v and corner points
integer, parameter :: POS_T = 1, POS_U = 2, POS_V = 3, POS_B = 4
!>@}
!> The number of two-dimensional fields that the copies between the grids copy
integer, parameter :: n_fields = 48

contains

!> Collect the tests of the grid transcriptions
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("grids copied there and back", test_round_trip), &
            new_unittest("every field copied there and back, with the halos", test_every_field), &
            new_unittest("points in cells and the global size", test_queries) ]
end subroutine collect_tests

!> Collect the tests that fail on purpose until the bugs #370 and #371 in
!! MOM_transcribe_grid are fixed
subroutine collect_known_bug_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("porous barrier heights are shifted as heights (#370)", &
                         test_porous_heights), &
            new_unittest("copies between grids with different halo widths (#371)", &
                         test_halo_widths) ]
end subroutine collect_known_bug_tests

!> Check that a field equals the expected values exactly at every point of two arrays of the same shape, whose
!! first elements are at the indices i0 and j0, and report the number of differences and the first of them.
!! Sections with the real bounds of the fields are passed, so that the indices of the report are right.
subroutine check_field(error, actual, expected, i0, j0, more)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real,             intent(in) :: actual(:,:)   !< The field [A]
  real,             intent(in) :: expected(:,:) !< The expected values [A]
  integer,          intent(in) :: i0   !< The i-index of the first element of the arrays
  integer,          intent(in) :: j0   !< The j-index of the first element of the arrays
  character(len=*), intent(in) :: more !< What is checked
  ! Local variables
  integer :: i, j, n_bad, i_bad, j_bad ! Indices in the arrays, the number of differences and the first of them

  if ((size(actual,1) /= size(expected,1)) .or. (size(actual,2) /= size(expected,2))) then
    call fail(error, "Field shape mismatch", more) ; return
  endif
  n_bad = 0 ; i_bad = 1 ; j_bad = 1
  do j=1,size(actual,2) ; do i=1,size(actual,1)
    ! This is also true for a NaN.
    if (.not.(actual(i,j) == expected(i,j))) then
      n_bad = n_bad + 1
      if (n_bad == 1) then ; i_bad = i ; j_bad = j ; endif
    endif
  enddo ; enddo
  if (n_bad > 0) call fail(error, "Field mismatch", more//": "//to_string(n_bad)//" of "// &
      to_string(size(actual))//" values differ; the first is at i = "//to_string(i0+i_bad-1)//", j = "// &
      to_string(j0+j_bad-1)//", expected "//to_string(expected(i_bad,j_bad))//" but got "// &
      to_string(actual(i_bad,j_bad)))
end subroutine check_field

!> Copy a grid to a dynamic grid, to an ocean grid with a different reference height, and back
subroutine test_round_trip(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(shared_grid_copy) :: saved ! The shared grid before this test changes its porous barriers
  type(ocean_grid_type) :: G2 ! The second ocean grid, with a reference height
  type(dyn_horgrid_type), pointer :: dB => NULL(), dC => NULL() ! The dynamic grids copied from the first and second
  real :: dZ ! The reference height of the second grid [Z ~> m]
  real :: dx0 ! A scale for metrics [L ~> m]
  integer :: i, j, ic, jc, ib, jb, ie, je, iB1, jB1

  call test_fixture_init(fx, "transcribe_grid", [character(len=40) :: "REFERENCE_HEIGHT = 25.0"])
  call save_shared_grid(fx, saved)
  associate (G => fx%G, US => fx%US)
    ! Make the porous barrier heights of the first grid not trivial.
    do j=G%jsd,G%jed ; do i=G%IsdB,G%IedB
      G%porous_DminU(i,j) = -(900.0 + real(i)) * US%m_to_Z ; G%porous_DmaxU(i,j) = -(300.0 + real(j)) * US%m_to_Z
      G%porous_DavgU(i,j) = -(600.0 + real(i+j)) * US%m_to_Z
    enddo ; enddo
    do j=G%JsdB,G%JedB ; do i=G%isd,G%ied
      G%porous_DminV(i,j) = -(950.0 + real(i)) * US%m_to_Z ; G%porous_DmaxV(i,j) = -(350.0 + real(j)) * US%m_to_Z
      G%porous_DavgV(i,j) = -(650.0 + real(i+j)) * US%m_to_Z
    enddo ; enddo

    ! The first grid to the first dynamic grid
    call create_dyn_horgrid(dB, G%HI, bathymetry_at_vel=.true.)
    call clone_MOM_domain(G%Domain, dB%Domain)
    call copy_MOM_grid_to_dyngrid(G, dB, US)
    ic = G%isc ; ie = G%iec ; jc = G%jsc ; je = G%jec ; iB1 = G%IscB ; jB1 = G%JscB
    ib = G%IecB ; jb = G%JecB
    call check(error, .not.dB%bathymetry_at_vel, .true., more="the depths at velocity points are copied from the grid")
    call check_field(error, dB%dxT(ic:ie,jc:je), G%dxT(ic:ie,jc:je), ic, jc, "dxT is copied")
    call check_field(error, dB%dyT(ic:ie,jc:je), G%dyT(ic:ie,jc:je), ic, jc, "dyT is copied")
    call check_field(error, dB%areaT(ic:ie,jc:je), G%areaT(ic:ie,jc:je), ic, jc, "areaT is copied")
    call check_field(error, dB%geoLonT(ic:ie,jc:je), G%geoLonT(ic:ie,jc:je), ic, jc, "geoLonT is copied")
    call check_field(error, dB%geoLatT(ic:ie,jc:je), G%geoLatT(ic:ie,jc:je), ic, jc, "geoLatT is copied")
    call check_field(error, dB%dxCu(iB1:ib,jc:je), G%dxCu(iB1:ib,jc:je), iB1, jc, "dxCu is copied")
    call check_field(error, dB%dyCu(iB1:ib,jc:je), G%dyCu(iB1:ib,jc:je), iB1, jc, "dyCu is copied")
    call check_field(error, dB%dxCv(ic:ie,jB1:jb), G%dxCv(ic:ie,jB1:jb), ic, jB1, "dxCv is copied")
    call check_field(error, dB%dyCv(ic:ie,jB1:jb), G%dyCv(ic:ie,jB1:jb), ic, jB1, "dyCv is copied")
    call check_field(error, dB%dxBu(iB1:ib,jB1:jb), G%dxBu(iB1:ib,jB1:jb), iB1, jB1, "dxBu is copied")
    call check_field(error, dB%areaBu(iB1:ib,jB1:jb), G%areaBu(iB1:ib,jB1:jb), iB1, jB1, "areaBu is copied")
    call check_field(error, dB%CoriolisBu(iB1:ib,jB1:jb), G%CoriolisBu(iB1:ib,jB1:jb), iB1, jB1, &
                     "CoriolisBu is copied")
    call check_field(error, dB%Coriolis2Bu(iB1:ib,jB1:jb), G%Coriolis2Bu(iB1:ib,jB1:jb), iB1, jB1, &
                     "Coriolis2Bu is copied")
    call check_field(error, dB%mask2dT(ic:ie,jc:je), G%mask2dT(ic:ie,jc:je), ic, jc, "mask2dT is copied")
    call check_field(error, dB%mask2dCu(iB1:ib,jc:je), G%mask2dCu(iB1:ib,jc:je), iB1, jc, "mask2dCu is copied")
    call check_field(error, dB%mask2dCv(ic:ie,jB1:jb), G%mask2dCv(ic:ie,jB1:jb), ic, jB1, "mask2dCv is copied")
    call check_field(error, dB%mask2dBu(iB1:ib,jB1:jb), G%mask2dBu(iB1:ib,jB1:jb), iB1, jB1, "mask2dBu is copied")
    ! The shared grid has no reference height, so its depths and heights are copied as they are.  The shifts by a
    ! reference height are tested below and in test_every_field.
    call check_real(error, G%Z_ref, 0.0, thr=0.0, more="the shared grid has no reference height")
    call check_field(error, dB%bathyT(ic:ie,jc:je), G%bathyT(ic:ie,jc:je), ic, jc, "bathyT is copied")
    call check_field(error, dB%porous_DminU(iB1:ib,jc:je), G%porous_DminU(iB1:ib,jc:je), iB1, jc, &
                     "porous_DminU is copied")
    call check_field(error, dB%porous_DmaxV(ic:ie,jB1:jb), G%porous_DmaxV(ic:ie,jB1:jb), ic, jB1, &
                     "porous_DmaxV is copied")
    call check_real(error, dB%max_depth, G%max_depth, thr=0.0, more="the maximum depth is copied")
    call check_real(error, maxval(abs(dB%IdxT(ic:ie,jc:je) * dB%dxT(ic:ie,jc:je) - 1.0)), 0.0, thr=1.0e-14, &
                    more="the inverse grid spacing is derived from the grid spacing")

    ! Set the depths at the velocity points of the dynamic grid, and copy to the second ocean grid.  They are
    ! periodic in i, as the grid is reentrant.
    do j=dB%jsd,dB%jed ; do i=dB%IsdB,dB%IedB
      dB%Dblock_u(i,j) = (700.0 + 3.0*real(modulo(i,4)) + real(j)) * US%m_to_Z
      dB%Dopen_u(i,j) = (200.0 + real(modulo(i,4)) + 5.0*real(j)) * US%m_to_Z
    enddo ; enddo
    do j=dB%JsdB,dB%JedB ; do i=dB%isd,dB%ied
      dB%Dblock_v(i,j) = (710.0 + 3.0*real(modulo(i,4)) + 2.0*real(j)) * US%m_to_Z
      dB%Dopen_v(i,j) = (210.0 + 2.0*real(modulo(i,4)) + 5.0*real(j)) * US%m_to_Z
    enddo ; enddo
    dB%bathymetry_at_vel = .true.
    call clone_MOM_domain(G%Domain, G2%Domain)
    call MOM_grid_init(G2, fx%PF, fx%US, G%HI, bathymetry_at_vel=.true.)
    ! MOM_grid_init does not rescale REFERENCE_HEIGHT (#102), so it is 25.0 in any units.  It is not compared with
    ! the value in the parameter file here, only checked to be non-zero.
    call check(error, G2%Z_ref /= 0.0, .true., more="the second grid has a reference height")
    dZ = G2%Z_ref
    call copy_dyngrid_to_MOM_grid(dB, G2, US)
    call check(error, G2%bathymetry_at_vel, .true., more="the second grid has depths at velocity points")
    ! The depths are shifted by -Z_ref.  The shift of the porous barrier heights is tested in test_porous_heights.
    call check_field(error, G2%Dblock_u(iB1:ib,jc:je), dB%Dblock_u(iB1:ib,jc:je) - dZ, iB1, jc, &
                     "Dblock_u is shifted by the reference height")
    call check_field(error, G2%Dopen_u(iB1:ib,jc:je), dB%Dopen_u(iB1:ib,jc:je) - dZ, iB1, jc, &
                     "Dopen_u is shifted by the reference height")
    call check_field(error, G2%Dblock_v(ic:ie,jB1:jb), dB%Dblock_v(ic:ie,jB1:jb) - dZ, ic, jB1, &
                     "Dblock_v is shifted by the reference height")
    call check_field(error, G2%Dopen_v(ic:ie,jB1:jb), dB%Dopen_v(ic:ie,jB1:jb) - dZ, ic, jB1, &
                     "Dopen_v is shifted by the reference height")
    call check_field(error, G2%bathyT(ic:ie,jc:je), dB%bathyT(ic:ie,jc:je) - dZ, ic, jc, &
                     "bathyT is shifted by the reference height of the second grid")
    call check_field(error, G2%meanSL(ic:ie,jc:je), dB%meanSL(ic:ie,jc:je) + dZ, ic, jc, &
                     "meanSL is shifted by the reference height of the second grid")
    dx0 = G%dxT(ic,jc)
    call check_real(error, maxval(abs(G2%IdxT(ic:ie,jc:je) * G2%dxT(ic:ie,jc:je) - 1.0)), 0.0, thr=1.0e-14, &
                    more="the inverse grid spacing of the second grid is derived from its grid spacing")
    call check_real(error, G2%dxT(ic,jc), dx0, thr=0.0, more="the grid spacing is copied to the second grid")

    ! And back to a dynamic grid, which has to be as the one it was made from.
    call create_dyn_horgrid(dC, G%HI, bathymetry_at_vel=.true.)
    call clone_MOM_domain(G%Domain, dC%Domain)
    call copy_MOM_grid_to_dyngrid(G2, dC, US)
    call check(error, dC%bathymetry_at_vel, .true., more="the depths at velocity points are copied back")
    call check_field(error, dC%Dblock_u(iB1:ib,jc:je), dB%Dblock_u(iB1:ib,jc:je), iB1, jc, "Dblock_u round trip")
    call check_field(error, dC%Dopen_u(iB1:ib,jc:je), dB%Dopen_u(iB1:ib,jc:je), iB1, jc, "Dopen_u round trip")
    call check_field(error, dC%Dblock_v(ic:ie,jB1:jb), dB%Dblock_v(ic:ie,jB1:jb), ic, jB1, "Dblock_v round trip")
    call check_field(error, dC%Dopen_v(ic:ie,jB1:jb), dB%Dopen_v(ic:ie,jB1:jb), ic, jB1, "Dopen_v round trip")
    call check_field(error, dC%bathyT(ic:ie,jc:je), dB%bathyT(ic:ie,jc:je), ic, jc, "bathyT round trip")
    call check_field(error, dC%meanSL(ic:ie,jc:je), dB%meanSL(ic:ie,jc:je), ic, jc, "meanSL round trip")
    call check_field(error, dC%porous_DminU(iB1:ib,jc:je), dB%porous_DminU(iB1:ib,jc:je), iB1, jc, &
                     "porous_DminU round trip")
    call check_field(error, dC%porous_DmaxU(iB1:ib,jc:je), dB%porous_DmaxU(iB1:ib,jc:je), iB1, jc, &
                     "porous_DmaxU round trip")
    call check_field(error, dC%porous_DavgV(ic:ie,jB1:jb), dB%porous_DavgV(ic:ie,jB1:jb), ic, jB1, &
                     "porous_DavgV round trip")
    call check_field(error, dC%areaT(ic:ie,jc:je), dB%areaT(ic:ie,jc:je), ic, jc, "areaT round trip")
    call check_field(error, dC%dxBu(iB1:ib,jB1:jb), dB%dxBu(iB1:ib,jB1:jb), iB1, jB1, "dxBu round trip")
    call check_field(error, dC%dyCu(iB1:ib,jc:je), dB%dyCu(iB1:ib,jc:je), iB1, jc, "dyCu round trip")
    call check_field(error, dC%IareaCv(ic:ie,jB1:jb), dB%IareaCv(ic:ie,jB1:jb), ic, jB1, "IareaCv round trip")
    call check_field(error, dC%CoriolisBu(iB1:ib,jB1:jb), dB%CoriolisBu(iB1:ib,jB1:jb), iB1, jB1, &
                     "CoriolisBu round trip")
    call check_field(error, dC%mask2dBu(iB1:ib,jB1:jb), dB%mask2dBu(iB1:ib,jB1:jb), iB1, jB1, &
                     "mask2dBu round trip")
    call check_field(error, dC%geoLonBu(iB1:ib,jB1:jb), dB%geoLonBu(iB1:ib,jB1:jb), iB1, jB1, &
                     "geoLonBu round trip")
    call check_real(error, maxval(abs(dC%gridLonT(dC%isg:dC%ieg) - G%gridLonT(G%isg:G%ieg))) + &
                    maxval(abs(dC%gridLatT(dC%jsg:dC%jeg) - G%gridLatT(G%jsg:G%jeg))), 0.0, thr=0.0, &
                    more="the one-dimensional coordinates are copied")
    call check_real(error, dC%areaT_global, G%areaT_global, thr=0.0, more="the global area is copied")
    call check_real(error, dC%len_lat, G%len_lat, thr=0.0, more="the extent in latitude is copied")

    call MOM_grid_end(G2)
    call deallocate_MOM_domain(G2%Domain)
    call destroy_dyn_horgrid(dB)
    call destroy_dyn_horgrid(dC)
  end associate
  call restore_shared_grid(fx, saved)
  call test_fixture_end(fx)
end subroutine test_round_trip

!> Point to the copies of the two-dimensional field number n in a dynamic grid and in an ocean grid, and describe
!! the field.  The list has every two-dimensional field that the copies copy.
subroutine field_info(n, dG, oG, pd, po, name, pos, z_shift, updated)
  integer,                        intent(in)    :: n   !< The number of the field, from 1 to n_fields
  type(dyn_horgrid_type), target, intent(inout) :: dG  !< A dynamic grid
  type(ocean_grid_type),  target, intent(inout) :: oG  !< An ocean grid
  real, dimension(:,:),   pointer               :: pd  !< The field in the dynamic grid [various]
  real, dimension(:,:),   pointer               :: po  !< The field in the ocean grid [various]
  character(len=*),               intent(out)   :: name !< The name of the field
  integer,                        intent(out)   :: pos  !< The position of the field, POS_T, POS_U, POS_V or POS_B
  integer,                        intent(out)   :: z_shift !< The change of the field in a copy to an ocean grid
                                       !! with a reference height Z_ref: 0 for none, -1 for the depths, which are
                                       !! shifted by -Z_ref, 1 for the mean sea level, shifted by +Z_ref, and 2 for
                                       !! the porous barrier heights, which are shifted by the magnitude of Z_ref,
                                       !! with a sign that is tested in test_porous_heights (#370)
  logical,                        intent(out)   :: updated !< True if the halos of the copy are updated, so that
                                       !! the periodic halos of the source can hold junk

  z_shift = 0 ; updated = .true.
  select case (n)
  ! Tracer points
  case (1) ; pd => dG%geoLonT ; po => oG%geoLonT ; name = "geoLonT" ; pos = POS_T
  case (2) ; pd => dG%geoLatT ; po => oG%geoLatT ; name = "geoLatT" ; pos = POS_T
  case (3) ; pd => dG%dxT ; po => oG%dxT ; name = "dxT" ; pos = POS_T
  case (4) ; pd => dG%dyT ; po => oG%dyT ; name = "dyT" ; pos = POS_T
  case (5) ; pd => dG%areaT ; po => oG%areaT ; name = "areaT" ; pos = POS_T
  case (6) ; pd => dG%bathyT ; po => oG%bathyT ; name = "bathyT" ; pos = POS_T ; z_shift = -1
  case (7) ; pd => dG%meanSL ; po => oG%meanSL ; name = "meanSL" ; pos = POS_T ; z_shift = 1
  case (8) ; pd => dG%dF_dx ; po => oG%dF_dx ; name = "dF_dx" ; pos = POS_T
  case (9) ; pd => dG%dF_dy ; po => oG%dF_dy ; name = "dF_dy" ; pos = POS_T
  case (10) ; pd => dG%sin_rot ; po => oG%sin_rot ; name = "sin_rot" ; pos = POS_T
  case (11) ; pd => dG%cos_rot ; po => oG%cos_rot ; name = "cos_rot" ; pos = POS_T
  case (12) ; pd => dG%mask2dT ; po => oG%mask2dT ; name = "mask2dT" ; pos = POS_T
  ! u points.  The halos of geoLonCu and of the porous barriers are not updated after the copies, while those of
  ! geoLonT are (#372).
  case (13) ; pd => dG%geoLonCu ; po => oG%geoLonCu ; name = "geoLonCu" ; pos = POS_U ; updated = .false.
  case (14) ; pd => dG%geoLatCu ; po => oG%geoLatCu ; name = "geoLatCu" ; pos = POS_U
  case (15) ; pd => dG%dxCu ; po => oG%dxCu ; name = "dxCu" ; pos = POS_U
  case (16) ; pd => dG%dyCu ; po => oG%dyCu ; name = "dyCu" ; pos = POS_U
  case (17) ; pd => dG%dy_Cu ; po => oG%dy_Cu ; name = "dy_Cu" ; pos = POS_U
  case (18) ; pd => dG%porous_DminU ; po => oG%porous_DminU ; name = "porous_DminU" ; pos = POS_U
    z_shift = 2 ; updated = .false.
  case (19) ; pd => dG%porous_DmaxU ; po => oG%porous_DmaxU ; name = "porous_DmaxU" ; pos = POS_U
    z_shift = 2 ; updated = .false.
  case (20) ; pd => dG%porous_DavgU ; po => oG%porous_DavgU ; name = "porous_DavgU" ; pos = POS_U
    z_shift = 2 ; updated = .false.
  case (21) ; pd => dG%mask2dCu ; po => oG%mask2dCu ; name = "mask2dCu" ; pos = POS_U
  case (22) ; pd => dG%OBCmaskCu ; po => oG%OBCmaskCu ; name = "OBCmaskCu" ; pos = POS_U
  case (23) ; pd => dG%areaCu ; po => oG%areaCu ; name = "areaCu" ; pos = POS_U
  case (24) ; pd => dG%IareaCu ; po => oG%IareaCu ; name = "IareaCu" ; pos = POS_U
  ! v points
  case (25) ; pd => dG%geoLonCv ; po => oG%geoLonCv ; name = "geoLonCv" ; pos = POS_V ; updated = .false.
  case (26) ; pd => dG%geoLatCv ; po => oG%geoLatCv ; name = "geoLatCv" ; pos = POS_V
  case (27) ; pd => dG%dxCv ; po => oG%dxCv ; name = "dxCv" ; pos = POS_V
  case (28) ; pd => dG%dyCv ; po => oG%dyCv ; name = "dyCv" ; pos = POS_V
  case (29) ; pd => dG%dx_Cv ; po => oG%dx_Cv ; name = "dx_Cv" ; pos = POS_V
  case (30) ; pd => dG%porous_DminV ; po => oG%porous_DminV ; name = "porous_DminV" ; pos = POS_V
    z_shift = 2 ; updated = .false.
  case (31) ; pd => dG%porous_DmaxV ; po => oG%porous_DmaxV ; name = "porous_DmaxV" ; pos = POS_V
    z_shift = 2 ; updated = .false.
  case (32) ; pd => dG%porous_DavgV ; po => oG%porous_DavgV ; name = "porous_DavgV" ; pos = POS_V
    z_shift = 2 ; updated = .false.
  case (33) ; pd => dG%mask2dCv ; po => oG%mask2dCv ; name = "mask2dCv" ; pos = POS_V
  case (34) ; pd => dG%OBCmaskCv ; po => oG%OBCmaskCv ; name = "OBCmaskCv" ; pos = POS_V
  case (35) ; pd => dG%areaCv ; po => oG%areaCv ; name = "areaCv" ; pos = POS_V
  case (36) ; pd => dG%IareaCv ; po => oG%IareaCv ; name = "IareaCv" ; pos = POS_V
  ! Corner points.  geoLonBu is updated only beyond a halo as wide as that of the source, so not at all here
  ! (#372).
  case (37) ; pd => dG%geoLonBu ; po => oG%geoLonBu ; name = "geoLonBu" ; pos = POS_B ; updated = .false.
  case (38) ; pd => dG%geoLatBu ; po => oG%geoLatBu ; name = "geoLatBu" ; pos = POS_B
  case (39) ; pd => dG%dxBu ; po => oG%dxBu ; name = "dxBu" ; pos = POS_B
  case (40) ; pd => dG%dyBu ; po => oG%dyBu ; name = "dyBu" ; pos = POS_B
  case (41) ; pd => dG%areaBu ; po => oG%areaBu ; name = "areaBu" ; pos = POS_B
  case (42) ; pd => dG%CoriolisBu ; po => oG%CoriolisBu ; name = "CoriolisBu" ; pos = POS_B
  case (43) ; pd => dG%Coriolis2Bu ; po => oG%Coriolis2Bu ; name = "Coriolis2Bu" ; pos = POS_B
  case (44) ; pd => dG%mask2dBu ; po => oG%mask2dBu ; name = "mask2dBu" ; pos = POS_B
  ! The depths at velocity points
  case (45) ; pd => dG%Dblock_u ; po => oG%Dblock_u ; name = "Dblock_u" ; pos = POS_U ; z_shift = -1
  case (46) ; pd => dG%Dopen_u ; po => oG%Dopen_u ; name = "Dopen_u" ; pos = POS_U ; z_shift = -1
  case (47) ; pd => dG%Dblock_v ; po => oG%Dblock_v ; name = "Dblock_v" ; pos = POS_V ; z_shift = -1
  case (48) ; pd => dG%Dopen_v ; po => oG%Dopen_v ; name = "Dopen_v" ; pos = POS_V ; z_shift = -1
  case default
    error stop "MOM_transcribe_grid_tests: field_info called with an unknown field number"
  end select
end subroutine field_info

!> The value that the field number n is given at the point i, j, which is periodic in i with the period of the
!! global domain, as the grid is reentrant in i, and differs between fields and between the points of a period
!! [various]
real function field_value(n, i, j, HI)
  integer,              intent(in) :: n  !< The number of the field
  integer,              intent(in) :: i  !< The i-index of the point
  integer,              intent(in) :: j  !< The j-index of the point
  type(hor_index_type), intent(in) :: HI !< The index ranges of the grid

  field_value = real(1000*n + 10*modulo(i - HI%isc, HI%ieg - HI%isg + 1) + (j - HI%JsdB))
end function field_value

!> True if the point i, j of a field at the position pos is in the part of the halo that a halo update fills on a
!! grid that is reentrant in i but not in j: beyond the computational domain in i, but within it in j.
logical function in_periodic_halo(i, j, pos, HI)
  integer,              intent(in) :: i   !< The i-index of the point
  integer,              intent(in) :: j   !< The j-index of the point
  integer,              intent(in) :: pos !< The position of the field, POS_T, POS_U, POS_V or POS_B
  type(hor_index_type), intent(in) :: HI  !< The index ranges of the grid
  ! Local variables
  integer :: is, ie, js, je ! The computational domain at the position of the field

  is = HI%isc ; ie = HI%iec ; js = HI%jsc ; je = HI%jec
  if ((pos == POS_U) .or. (pos == POS_B)) then ; is = HI%IscB ; ie = HI%IecB ; endif
  if ((pos == POS_V) .or. (pos == POS_B)) then ; js = HI%JscB ; je = HI%JecB ; endif
  in_periodic_halo = ((i < is) .or. (i > ie)) .and. ((j >= js) .and. (j <= je))
end function in_periodic_halo

!> Check that the derived inverse metrics of a copy are the reciprocals of its metrics everywhere.  The metrics of
!! the tests are all positive.
subroutine check_inverse(error, inv, metric, more)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real,             intent(in) :: inv(:,:)    !< The inverse of a metric [A-1]
  real,             intent(in) :: metric(:,:) !< The metric [A]
  character(len=*), intent(in) :: more        !< What is checked
  ! Local variables
  real, allocatable :: recip(:,:) ! The reciprocals of the metric [A-1]
  integer :: i, j

  allocate(recip(size(metric,1),size(metric,2)))
  do j=1,size(metric,2) ; do i=1,size(metric,1)
    recip(i,j) = 1.0 / metric(i,j)
  enddo ; enddo
  call check_field(error, inv, recip, 1, 1, more//" (indices from 1)")
end subroutine check_inverse

!> Give every field of a dynamic grid its own values, with junk in the periodic halos of the fields whose halos are
!! updated after a copy, copy it to an ocean grid with a reference height, put junk in the same halos there, and copy
!! that back to a second dynamic grid.  Every field of both copies is compared with the values it was given,
!! including the halos, with the shifts of the depths and heights by the reference height.  So are the axes, the
!! scalars and the strings.  Only the index ranges, the domain and the unit scaling of the shared grid are used.
subroutine test_every_field(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ocean_grid_type), target :: G2 ! The ocean grid, with a reference height
  type(dyn_horgrid_type), pointer :: dA => NULL() ! The dynamic grid that is copied to G2
  type(dyn_horgrid_type), pointer :: dC => NULL() ! The dynamic grid that G2 is copied to
  real, dimension(:,:), pointer :: pA => NULL() ! A field of dA [various]
  real, dimension(:,:), pointer :: pO => NULL() ! The same field of G2 [various]
  real, dimension(:,:), pointer :: pC => NULL() ! The same field of dC [various]
  real, allocatable :: expect(:,:) ! The values that a field of dA is given [various]
  real, allocatable :: actual(:,:) ! The values of a copy, or their shifts [various]
  real :: dZ ! The reference height of G2 [Z ~> m]
  real :: junk ! A value for the halos that the copies have to overwrite [various]
  character(len=16) :: name ! The name of a field
  integer :: n, i, j, pos, z_shift, i0, j0
  logical :: updated ! True if the halos of a field are updated after a copy

  call test_fixture_init(fx, "transcribe_grid_fields", [character(len=40) :: "REFERENCE_HEIGHT = 25.0"])
  associate (HI => fx%G%HI, US => fx%US)
    call create_dyn_horgrid(dA, HI, bathymetry_at_vel=.true.)
    call clone_MOM_domain(fx%G%Domain, dA%Domain)
    call create_dyn_horgrid(dC, HI, bathymetry_at_vel=.true.)
    call clone_MOM_domain(fx%G%Domain, dC%Domain)
    call clone_MOM_domain(fx%G%Domain, G2%Domain)
    call MOM_grid_init(G2, fx%PF, fx%US, HI, bathymetry_at_vel=.true.)
    ! MOM_grid_init does not rescale REFERENCE_HEIGHT (#102), so only its being non-zero is checked.
    dZ = G2%Z_ref
    call check(error, dZ /= 0.0, .true., more="the ocean grid has a reference height")

    ! Every field of dA, with junk in the periodic halos of those that are updated
    do n=1,n_fields
      call field_info(n, dA, G2, pA, pO, name, pos, z_shift, updated)
      junk = -real(1000*n + 999)
      do j=lbound(pA,2),ubound(pA,2) ; do i=lbound(pA,1),ubound(pA,1)
        pA(i,j) = field_value(n, i, j, HI)
        if (updated) then ; if (in_periodic_halo(i, j, pos, HI)) pA(i,j) = junk ; endif
      enddo ; enddo
    enddo
    do i=dA%isg,dA%ieg ; dA%gridLonT(i) = 10.0 + real(i) ; enddo
    do j=dA%jsg,dA%jeg ; dA%gridLatT(j) = 20.0 + real(j) ; enddo
    do i=dA%isg-1,dA%ieg ; dA%gridLonB(i) = 30.0 + real(i) ; enddo
    do j=dA%jsg-1,dA%jeg ; dA%gridLatB(j) = 40.0 + real(j) ; enddo
    dA%x_axis_units = "x-axis units" ; dA%y_axis_units = "y-axis units"
    dA%x_ax_unit_short = "xs" ; dA%y_ax_unit_short = "ys"
    dA%grid_unit_to_L = 3.0 ; dA%areaT_global = 5.0 ; dA%IareaT_global = 7.0
    dA%south_lat = -11.0 ; dA%west_lon = -13.0 ; dA%len_lat = 17.0 ; dA%len_lon = 19.0
    dA%Rad_Earth_L = 23.0 ; dA%max_depth = 29.0

    call copy_dyngrid_to_MOM_grid(dA, G2, US)

    ! Every field of G2, everywhere
    do n=1,n_fields
      call field_info(n, dA, G2, pA, pO, name, pos, z_shift, updated)
      i0 = lbound(pO,1) ; j0 = lbound(pO,2)
      allocate(expect(i0:ubound(pO,1),j0:ubound(pO,2)), actual(i0:ubound(pO,1),j0:ubound(pO,2)))
      do j=j0,ubound(pO,2) ; do i=i0,ubound(pO,1)
        expect(i,j) = field_value(n, i, j, HI) ; actual(i,j) = pO(i,j)
      enddo ; enddo
      select case (z_shift)
      case (-1) ; expect(:,:) = expect(:,:) - dZ
      case (1) ; expect(:,:) = expect(:,:) + dZ
      case (2)
        ! Only the size of the shift is compared here, as the sign is wrong (#370).
        do j=j0,ubound(pO,2) ; do i=i0,ubound(pO,1)
          actual(i,j) = abs(pO(i,j) - expect(i,j)) ; expect(i,j) = abs(dZ)
        enddo ; enddo
      end select
      if (z_shift == 2) then
        call check_field(error, actual, expect, i0, j0, &
                         trim(name)//" is copied to the ocean grid, shifted by the size of the reference height")
      else
        call check_field(error, actual, expect, i0, j0, trim(name)//" is copied to the ocean grid")
      endif
      deallocate(expect, actual)
    enddo
    call check_real(error, maxval(abs(G2%gridLonT(G2%isg:G2%ieg) - dA%gridLonT(dA%isg:dA%ieg))), 0.0, thr=0.0, &
                    more="gridLonT is copied to the ocean grid")
    call check_real(error, maxval(abs(G2%gridLatT(G2%jsg:G2%jeg) - dA%gridLatT(dA%jsg:dA%jeg))), 0.0, thr=0.0, &
                    more="gridLatT is copied to the ocean grid")
    call check_real(error, maxval(abs(G2%gridLonB(G2%IsgB:G2%IegB) - dA%gridLonB(dA%isg-1:dA%ieg))), 0.0, &
                    thr=0.0, more="gridLonB is copied to the ocean grid")
    call check_real(error, maxval(abs(G2%gridLatB(G2%JsgB:G2%JegB) - dA%gridLatB(dA%jsg-1:dA%jeg))), 0.0, &
                    thr=0.0, more="gridLatB is copied to the ocean grid")
    call check(error, G2%x_axis_units, "x-axis units", more="x_axis_units is copied to the ocean grid")
    call check(error, G2%y_axis_units, "y-axis units", more="y_axis_units is copied to the ocean grid")
    call check(error, G2%x_ax_unit_short, "xs", more="x_ax_unit_short is copied to the ocean grid")
    call check(error, G2%y_ax_unit_short, "ys", more="y_ax_unit_short is copied to the ocean grid")
    call check_real(error, G2%grid_unit_to_L, 3.0, thr=0.0, more="grid_unit_to_L is copied to the ocean grid")
    call check_real(error, G2%areaT_global, 5.0, thr=0.0, more="areaT_global is copied to the ocean grid")
    call check_real(error, G2%IareaT_global, 7.0, thr=0.0, more="IareaT_global is copied to the ocean grid")
    call check_real(error, G2%south_lat, -11.0, thr=0.0, more="south_lat is copied to the ocean grid")
    call check_real(error, G2%west_lon, -13.0, thr=0.0, more="west_lon is copied to the ocean grid")
    call check_real(error, G2%len_lat, 17.0, thr=0.0, more="len_lat is copied to the ocean grid")
    call check_real(error, G2%len_lon, 19.0, thr=0.0, more="len_lon is copied to the ocean grid")
    call check_real(error, G2%Rad_Earth_L, 23.0, thr=0.0, more="Rad_Earth_L is copied to the ocean grid")
    call check_real(error, G2%max_depth, 29.0, thr=0.0, more="max_depth is copied to the ocean grid")
    call check_inverse(error, G2%IdxT, G2%dxT, "IdxT of the ocean grid")
    call check_inverse(error, G2%IdyT, G2%dyT, "IdyT of the ocean grid")
    call check_inverse(error, G2%IareaT, G2%areaT, "IareaT of the ocean grid")
    call check_inverse(error, G2%IdxCu, G2%dxCu, "IdxCu of the ocean grid")
    call check_inverse(error, G2%IdyCu, G2%dyCu, "IdyCu of the ocean grid")
    call check_inverse(error, G2%IdxCv, G2%dxCv, "IdxCv of the ocean grid")
    call check_inverse(error, G2%IdyCv, G2%dyCv, "IdyCv of the ocean grid")
    call check_inverse(error, G2%IdxBu, G2%dxBu, "IdxBu of the ocean grid")
    call check_inverse(error, G2%IdyBu, G2%dyBu, "IdyBu of the ocean grid")
    call check_inverse(error, G2%IareaBu, G2%areaBu, "IareaBu of the ocean grid")

    ! Junk in the periodic halos of the fields of G2 that are updated, which the copy back has to overwrite
    do n=1,n_fields
      call field_info(n, dA, G2, pA, pO, name, pos, z_shift, updated)
      if (.not.updated) cycle
      junk = -real(1000*n + 998)
      do j=lbound(pO,2),ubound(pO,2) ; do i=lbound(pO,1),ubound(pO,1)
        if (in_periodic_halo(i, j, pos, HI)) pO(i,j) = junk
      enddo ; enddo
    enddo

    ! Junk in the scalars of dC, which the copy back has to overwrite
    dC%x_axis_units = "junk" ; dC%y_axis_units = "junk" ; dC%x_ax_unit_short = "junk" ; dC%y_ax_unit_short = "junk"
    dC%grid_unit_to_L = -1.0 ; dC%areaT_global = -1.0 ; dC%IareaT_global = -1.0 ; dC%south_lat = -1.0
    dC%west_lon = -1.0 ; dC%len_lat = -1.0 ; dC%len_lon = -1.0 ; dC%Rad_Earth_L = -1.0 ; dC%max_depth = -1.0
    dC%gridLonT(:) = -1.0 ; dC%gridLatT(:) = -1.0 ; dC%gridLonB(:) = -1.0 ; dC%gridLatB(:) = -1.0

    call copy_MOM_grid_to_dyngrid(G2, dC, US)

    ! Every field of dC, everywhere, is as it was given in dA.
    do n=1,n_fields
      call field_info(n, dC, G2, pC, pO, name, pos, z_shift, updated)
      i0 = lbound(pC,1) ; j0 = lbound(pC,2)
      allocate(expect(i0:ubound(pC,1),j0:ubound(pC,2)))
      do j=j0,ubound(pC,2) ; do i=i0,ubound(pC,1) ; expect(i,j) = field_value(n, i, j, HI) ; enddo ; enddo
      call check_field(error, pC, expect, i0, j0, trim(name)//" is as it was after the round trip")
      deallocate(expect)
    enddo
    call check_real(error, maxval(abs(dC%gridLonT(dC%isg:dC%ieg) - dA%gridLonT(dA%isg:dA%ieg))), 0.0, thr=0.0, &
                    more="gridLonT is as it was after the round trip")
    call check_real(error, maxval(abs(dC%gridLatT(dC%jsg:dC%jeg) - dA%gridLatT(dA%jsg:dA%jeg))), 0.0, thr=0.0, &
                    more="gridLatT is as it was after the round trip")
    call check_real(error, maxval(abs(dC%gridLonB(dC%isg-1:dC%ieg) - dA%gridLonB(dA%isg-1:dA%ieg))), 0.0, &
                    thr=0.0, more="gridLonB is as it was after the round trip")
    call check_real(error, maxval(abs(dC%gridLatB(dC%jsg-1:dC%jeg) - dA%gridLatB(dA%jsg-1:dA%jeg))), 0.0, &
                    thr=0.0, more="gridLatB is as it was after the round trip")
    call check(error, dC%x_axis_units, "x-axis units", more="x_axis_units is as it was after the round trip")
    call check(error, dC%y_axis_units, "y-axis units", more="y_axis_units is as it was after the round trip")
    call check(error, dC%x_ax_unit_short, "xs", more="x_ax_unit_short is as it was after the round trip")
    call check(error, dC%y_ax_unit_short, "ys", more="y_ax_unit_short is as it was after the round trip")
    call check_real(error, dC%grid_unit_to_L, 3.0, thr=0.0, more="grid_unit_to_L is as it was after the round trip")
    call check_real(error, dC%areaT_global, 5.0, thr=0.0, more="areaT_global is as it was after the round trip")
    call check_real(error, dC%IareaT_global, 7.0, thr=0.0, more="IareaT_global is as it was after the round trip")
    call check_real(error, dC%south_lat, -11.0, thr=0.0, more="south_lat is as it was after the round trip")
    call check_real(error, dC%west_lon, -13.0, thr=0.0, more="west_lon is as it was after the round trip")
    call check_real(error, dC%len_lat, 17.0, thr=0.0, more="len_lat is as it was after the round trip")
    call check_real(error, dC%len_lon, 19.0, thr=0.0, more="len_lon is as it was after the round trip")
    call check_real(error, dC%Rad_Earth_L, 23.0, thr=0.0, more="Rad_Earth_L is as it was after the round trip")
    call check_real(error, dC%max_depth, 29.0, thr=0.0, more="max_depth is as it was after the round trip")
    call check_inverse(error, dC%IdxT, dC%dxT, "IdxT of the copy back")
    call check_inverse(error, dC%IdyT, dC%dyT, "IdyT of the copy back")
    call check_inverse(error, dC%IareaT, dC%areaT, "IareaT of the copy back")
    call check_inverse(error, dC%IdxCu, dC%dxCu, "IdxCu of the copy back")
    call check_inverse(error, dC%IdyCu, dC%dyCu, "IdyCu of the copy back")
    call check_inverse(error, dC%IdxCv, dC%dxCv, "IdxCv of the copy back")
    call check_inverse(error, dC%IdyCv, dC%dyCv, "IdyCv of the copy back")
    call check_inverse(error, dC%IdxBu, dC%dxBu, "IdxBu of the copy back")
    call check_inverse(error, dC%IdyBu, dC%dyBu, "IdyBu of the copy back")
    call check_inverse(error, dC%IareaBu, dC%areaBu, "IareaBu of the copy back")

    ! Whether there are depths at the velocity points is copied both ways, also when it is false.
    dA%bathymetry_at_vel = .false.
    call copy_dyngrid_to_MOM_grid(dA, G2, US)
    call check(error, G2%bathymetry_at_vel, .false., &
               more="the ocean grid has no depths at velocity points when the dynamic grid has none")
    call copy_MOM_grid_to_dyngrid(G2, dC, US)
    call check(error, dC%bathymetry_at_vel, .false., &
               more="the dynamic grid has no depths at velocity points when the ocean grid has none")
    ! MOM_grid_end releases the depths at the velocity points only if they are used.
    G2%bathymetry_at_vel = .true.

    call MOM_grid_end(G2)
    call deallocate_MOM_domain(G2%Domain)
    call destroy_dyn_horgrid(dA)
    call destroy_dyn_horgrid(dC)
  end associate
  call test_fixture_end(fx)
end subroutine test_every_field

!> The center of a cell is in the cell and not in its four neighbors, a point far to the west is in no cell, and the
!! global size is the size of the global index range.  A cell whose corners are moved to the middles of the sides of
!! the original cell, a diamond, has its center but not the points near the four corners of its bounding box.
subroutine test_queries(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  integer :: i, j, ni, nj, n_in, n
  real :: x, y ! The coordinates of a point [km]
  real :: xw, xe, ys, yn ! The coordinates of the sides of a cell before its corners are moved [km]
  real :: xc, yc ! The coordinates of the center of that cell [km]
  real :: lon_save(4), lat_save(4) ! The coordinates of the corners of that cell [km]
  real :: fx_pt(4), fy_pt(4) ! The positions of points near the corners as fractions of the cell size [nondim]

  call test_fixture_init(fx, "grid_queries")
  associate (G => fx%G)
    call get_global_grid_size(G, ni, nj)
    call check(error, ni, G%ieg - G%isg + 1, more="the global size in i is the size of the global index range")
    call check(error, nj, G%jeg - G%jsg + 1, more="the global size in j is the size of the global index range")
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      x = G%geoLonT(i,j) ; y = G%geoLatT(i,j)
      call check(error, isPointInCell(G, i, j, x, y), .true., more="the center of cell "//to_string(i)//", "// &
                 to_string(j)//" is in the cell")
      ! geoLonT - geoLonBu(i-1) is half a cell width.
      call check(error, isPointInCell(G, i, j, x - 10.0 * (G%geoLonT(i,j) - G%geoLonBu(i-1,j)), y), .false., &
                 more="a point five cell widths west of the center of cell "//to_string(i)//", "//to_string(j)// &
                 " is not in it")
      n_in = 0
      if (i < G%iec) then ; if (isPointInCell(G, i+1, j, x, y)) n_in = n_in + 1 ; endif
      if (j < G%jec) then ; if (isPointInCell(G, i, j+1, x, y)) n_in = n_in + 1 ; endif
      if (i > G%isc) then ; if (isPointInCell(G, i-1, j, x, y)) n_in = n_in + 1 ; endif
      if (j > G%jsc) then ; if (isPointInCell(G, i, j-1, x, y)) n_in = n_in + 1 ; endif
      call check(error, n_in, 0, more="the center of cell "//to_string(i)//", "//to_string(j)// &
                 " is not in the cells to the east, north, west and south")
    enddo ; enddo

    ! Move the corners of a cell to the middles of the sides of the cell, which leaves its bounding box as it was.
    i = G%isc + 1 ; j = G%jsc + 1
    lon_save(:) = [G%geoLonBu(i-1,j-1), G%geoLonBu(i,j-1), G%geoLonBu(i,j), G%geoLonBu(i-1,j)]
    lat_save(:) = [G%geoLatBu(i-1,j-1), G%geoLatBu(i,j-1), G%geoLatBu(i,j), G%geoLatBu(i-1,j)]
    xw = G%geoLonBu(i-1,j-1) ; xe = G%geoLonBu(i,j-1) ; ys = G%geoLatBu(i-1,j-1) ; yn = G%geoLatBu(i-1,j)
    xc = 0.5*(xw + xe) ; yc = 0.5*(ys + yn)
    G%geoLonBu(i-1,j-1) = xc ; G%geoLatBu(i-1,j-1) = ys  ! The southwest corner, to the middle of the south side
    G%geoLonBu(i,j-1) = xe ; G%geoLatBu(i,j-1) = yc      ! The southeast corner, to the middle of the east side
    G%geoLonBu(i,j) = xc ; G%geoLatBu(i,j) = yn          ! The northeast corner, to the middle of the north side
    G%geoLonBu(i-1,j) = xw ; G%geoLatBu(i-1,j) = yc      ! The northwest corner, to the middle of the west side
    call check(error, isPointInCell(G, i, j, xc, yc), .true., more="the center of the diamond is in it")
    call check(error, isPointInCell(G, i, j, xw + 0.3*(xe - xw), yc), .true., &
               more="a point inside the diamond, near its west corner, is in it")
    ! Points at a tenth of the cell size from each corner of the bounding box, each of them outside one side of the
    ! diamond, southwest, southeast, northeast and northwest
    fx_pt(:) = [0.1, 0.9, 0.9, 0.1] ; fy_pt(:) = [0.1, 0.1, 0.9, 0.9]
    do n=1,4
      x = xw + fx_pt(n)*(xe - xw) ; y = ys + fy_pt(n)*(yn - ys)
      call check(error, isPointInCell(G, i, j, x, y), .false., more="a point near corner "//to_string(n)// &
                 " of the bounding box of the diamond, outside it, is not in it")
    enddo
    G%geoLonBu(i-1,j-1) = lon_save(1) ; G%geoLonBu(i,j-1) = lon_save(2)
    G%geoLonBu(i,j) = lon_save(3) ; G%geoLonBu(i-1,j) = lon_save(4)
    G%geoLatBu(i-1,j-1) = lat_save(1) ; G%geoLatBu(i,j-1) = lat_save(2)
    G%geoLatBu(i,j) = lat_save(3) ; G%geoLatBu(i-1,j) = lat_save(4)
  end associate
  call test_fixture_end(fx)
end subroutine test_queries

!> The porous barrier heights are heights, positive upward, as the mean sea level is, so a copy to an ocean grid with
!! a reference height Z_ref adds Z_ref to them, as it does to the mean sea level and to the height of the bottom,
!! -bathyT, and a copy from that grid subtracts it.  A barrier that reaches down to the bottom still does so after a
!! copy.  This fails on purpose: the copies shift the heights the other way (#370).
subroutine test_porous_heights(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(ocean_grid_type) :: G2 ! The ocean grid, with a reference height
  type(dyn_horgrid_type), pointer :: dA => NULL() ! The dynamic grid that is copied to G2
  type(dyn_horgrid_type), pointer :: dC => NULL() ! The dynamic grid that G2 is copied to
  real :: dZ ! The reference height of G2 [Z ~> m]
  integer :: is, ie, js, je, Isq, Ieq, Jsq, Jeq

  call test_fixture_init(fx, "transcribe_grid_porous", [character(len=40) :: "REFERENCE_HEIGHT = 25.0"])
  associate (HI => fx%G%HI, US => fx%US)
    is = HI%isc ; ie = HI%iec ; js = HI%jsc ; je = HI%jec
    Isq = HI%IscB ; Ieq = HI%IecB ; Jsq = HI%JscB ; Jeq = HI%JecB
    call create_dyn_horgrid(dA, HI)
    call clone_MOM_domain(fx%G%Domain, dA%Domain)
    ! A basin 1000 m deep with barriers from the bottom up to 400 m below the surface
    dA%bathyT(:,:) = 1000.0*US%m_to_Z ; dA%meanSL(:,:) = 0.0
    dA%porous_DminU(:,:) = -1000.0*US%m_to_Z ; dA%porous_DmaxU(:,:) = -400.0*US%m_to_Z
    dA%porous_DavgU(:,:) = -700.0*US%m_to_Z
    dA%porous_DminV(:,:) = -1000.0*US%m_to_Z ; dA%porous_DmaxV(:,:) = -400.0*US%m_to_Z
    dA%porous_DavgV(:,:) = -700.0*US%m_to_Z
    call clone_MOM_domain(fx%G%Domain, G2%Domain)
    call MOM_grid_init(G2, fx%PF, fx%US, HI)
    dZ = G2%Z_ref
    call check(error, dZ /= 0.0, .true., more="the ocean grid has a reference height")
    call copy_dyngrid_to_MOM_grid(dA, G2, US)
    call check_real(error, G2%porous_DminU(Isq,js), -G2%bathyT(is,js), thr=0.0, &
                    more="a barrier that reaches the bottom still does so in the ocean grid")
    call check_field(error, G2%porous_DminU(Isq:Ieq,js:je), dA%porous_DminU(Isq:Ieq,js:je) + dZ, Isq, js, &
                     "porous_DminU is shifted up by the reference height, as meanSL is")
    call check_field(error, G2%porous_DmaxU(Isq:Ieq,js:je), dA%porous_DmaxU(Isq:Ieq,js:je) + dZ, Isq, js, &
                     "porous_DmaxU is shifted up by the reference height, as meanSL is")
    call check_field(error, G2%porous_DavgU(Isq:Ieq,js:je), dA%porous_DavgU(Isq:Ieq,js:je) + dZ, Isq, js, &
                     "porous_DavgU is shifted up by the reference height, as meanSL is")
    call check_field(error, G2%porous_DminV(is:ie,Jsq:Jeq), dA%porous_DminV(is:ie,Jsq:Jeq) + dZ, is, Jsq, &
                     "porous_DminV is shifted up by the reference height, as meanSL is")
    call check_field(error, G2%porous_DmaxV(is:ie,Jsq:Jeq), dA%porous_DmaxV(is:ie,Jsq:Jeq) + dZ, is, Jsq, &
                     "porous_DmaxV is shifted up by the reference height, as meanSL is")
    call check_field(error, G2%porous_DavgV(is:ie,Jsq:Jeq), dA%porous_DavgV(is:ie,Jsq:Jeq) + dZ, is, Jsq, &
                     "porous_DavgV is shifted up by the reference height, as meanSL is")

    ! The other way, from an ocean grid whose barrier heights are relative to its reference height
    G2%porous_DminU(:,:) = -G2%bathyT(is,js) ; G2%porous_DmaxU(:,:) = -400.0*US%m_to_Z + dZ
    G2%porous_DminV(:,:) = -G2%bathyT(is,js) ; G2%porous_DmaxV(:,:) = -400.0*US%m_to_Z + dZ
    call create_dyn_horgrid(dC, HI)
    call clone_MOM_domain(fx%G%Domain, dC%Domain)
    call copy_MOM_grid_to_dyngrid(G2, dC, US)
    call check_real(error, dC%porous_DminU(Isq,js), -dC%bathyT(is,js), thr=0.0, &
                    more="a barrier that reaches the bottom still does so in the dynamic grid")
    call check_field(error, dC%porous_DmaxU(Isq:Ieq,js:je), G2%porous_DmaxU(Isq:Ieq,js:je) - dZ, Isq, js, &
                     "porous_DmaxU is shifted down by the reference height of the ocean grid, as meanSL is")
    call check_field(error, dC%porous_DminV(is:ie,Jsq:Jeq), G2%porous_DminV(is:ie,Jsq:Jeq) - dZ, is, Jsq, &
                     "porous_DminV is shifted down by the reference height of the ocean grid, as meanSL is")

    call MOM_grid_end(G2)
    call deallocate_MOM_domain(G2%Domain)
    call destroy_dyn_horgrid(dA)
    call destroy_dyn_horgrid(dC)
  end associate
  call test_fixture_end(fx)
end subroutine test_porous_heights

!> The value that a field is given at the global indices ig, jg in test_halo_widths, which differs between the
!! fields and the points [various]
real function global_value(n, ig, jg)
  integer, intent(in) :: n  !< The number of the field
  integer, intent(in) :: ig !< The global i-index of the point
  integer, intent(in) :: jg !< The global j-index of the point

  global_value = real(1000*n + 10*ig + jg)
end function global_value

!> Copies between a dynamic grid and an ocean grid whose halos have different widths keep every value at the same
!! global indices.  The dynamic grid has halos of 3 points and the ocean grid of 2, and then the ocean grid has halos
!! of 3 points and the dynamic grid of 2.  Only the computational domains of the copies are compared.  This fails on
!! purpose: the copies take each value from the point that is offset by the difference of the halo widths the wrong
!! way, two cells away from the right one (#371).  The copies also read outside the arrays of the
!! source then, at the first row and column of the halos, which go only into halo points that are not compared.
!! A source with narrower halos than the destination stops the model with a FATAL error, although the comment
!! before the halo updates of MOM_transcribe_grid says that this case is supported, so it is not tried here.
subroutine test_halo_widths(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The test fixture
  type(MOM_domain_type), pointer :: Domain3 => NULL() ! A domain with halos of 3 points
  type(hor_index_type) :: HI3 ! The index ranges with halos of 3 points
  type(ocean_grid_type) :: oG ! An ocean grid with halos of 2 points
  type(ocean_grid_type) :: oG3 ! An ocean grid with halos of 3 points
  type(dyn_horgrid_type), pointer :: dG => NULL() ! A dynamic grid
  real, allocatable :: expect(:,:) ! The values of the computational domain at its global indices [various]
  integer :: i, j, io, jo, id, jd

  call test_fixture_init(fx, "transcribe_grid_halos")
  associate (G => fx%G, US => fx%US)
    call clone_MOM_domain(G%Domain, Domain3, halo_size=3)
    call hor_index_init(Domain3, HI3)

    ! A dynamic grid with halos of 3 points to an ocean grid with halos of 2 points
    call create_dyn_horgrid(dG, HI3)
    call clone_MOM_domain(Domain3, dG%Domain)
    call clone_MOM_domain(G%Domain, oG%Domain)
    call MOM_grid_init(oG, fx%PF, fx%US, G%HI)
    call check(error, dG%isc - dG%isd, oG%isc - oG%isd + 1, more="the dynamic grid has the wider halos")
    io = oG%idg_offset ; jo = oG%jdg_offset ; id = dG%idg_offset ; jd = dG%jdg_offset
    do j=dG%jsd,dG%jed ; do i=dG%isd,dG%ied ; dG%dxT(i,j) = global_value(1, i+id, j+jd) ; enddo ; enddo
    do j=dG%jsd,dG%jed ; do i=dG%IsdB,dG%IedB ; dG%dxCu(i,j) = global_value(2, i+id, j+jd) ; enddo ; enddo
    do j=dG%JsdB,dG%JedB ; do i=dG%isd,dG%ied ; dG%dyCv(i,j) = global_value(3, i+id, j+jd) ; enddo ; enddo
    do j=dG%JsdB,dG%JedB ; do i=dG%IsdB,dG%IedB ; dG%areaBu(i,j) = global_value(4, i+id, j+jd) ; enddo ; enddo
    call copy_dyngrid_to_MOM_grid(dG, oG, US)
    allocate(expect(oG%isc:oG%iec,oG%jsc:oG%jec))
    do j=oG%jsc,oG%jec ; do i=oG%isc,oG%iec ; expect(i,j) = global_value(1, i+io, j+jo) ; enddo ; enddo
    call check_field(error, oG%dxT(oG%isc:oG%iec,oG%jsc:oG%jec), expect, oG%isc, oG%jsc, &
                     "dxT is copied to the ocean grid with narrower halos at the same global indices")
    deallocate(expect) ; allocate(expect(oG%IscB:oG%IecB,oG%jsc:oG%jec))
    do j=oG%jsc,oG%jec ; do i=oG%IscB,oG%IecB ; expect(i,j) = global_value(2, i+io, j+jo) ; enddo ; enddo
    call check_field(error, oG%dxCu(oG%IscB:oG%IecB,oG%jsc:oG%jec), expect, oG%IscB, oG%jsc, &
                     "dxCu is copied to the ocean grid with narrower halos at the same global indices")
    deallocate(expect) ; allocate(expect(oG%isc:oG%iec,oG%JscB:oG%JecB))
    do j=oG%JscB,oG%JecB ; do i=oG%isc,oG%iec ; expect(i,j) = global_value(3, i+io, j+jo) ; enddo ; enddo
    call check_field(error, oG%dyCv(oG%isc:oG%iec,oG%JscB:oG%JecB), expect, oG%isc, oG%JscB, &
                     "dyCv is copied to the ocean grid with narrower halos at the same global indices")
    deallocate(expect) ; allocate(expect(oG%IscB:oG%IecB,oG%JscB:oG%JecB))
    do j=oG%JscB,oG%JecB ; do i=oG%IscB,oG%IecB ; expect(i,j) = global_value(4, i+io, j+jo) ; enddo ; enddo
    call check_field(error, oG%areaBu(oG%IscB:oG%IecB,oG%JscB:oG%JecB), expect, oG%IscB, oG%JscB, &
                     "areaBu is copied to the ocean grid with narrower halos at the same global indices")
    deallocate(expect)
    call MOM_grid_end(oG)
    call deallocate_MOM_domain(oG%Domain)
    call destroy_dyn_horgrid(dG)

    ! An ocean grid with halos of 3 points to a dynamic grid with halos of 2 points
    call clone_MOM_domain(Domain3, oG3%Domain)
    call MOM_grid_init(oG3, fx%PF, fx%US, HI3)
    call create_dyn_horgrid(dG, G%HI)
    call clone_MOM_domain(G%Domain, dG%Domain)
    io = oG3%idg_offset ; jo = oG3%jdg_offset ; id = dG%idg_offset ; jd = dG%jdg_offset
    do j=oG3%jsd,oG3%jed ; do i=oG3%isd,oG3%ied ; oG3%dxT(i,j) = global_value(1, i+io, j+jo) ; enddo ; enddo
    do j=oG3%jsd,oG3%jed ; do i=oG3%IsdB,oG3%IedB ; oG3%dxCu(i,j) = global_value(2, i+io, j+jo) ; enddo ; enddo
    do j=oG3%JsdB,oG3%JedB ; do i=oG3%isd,oG3%ied ; oG3%dyCv(i,j) = global_value(3, i+io, j+jo) ; enddo ; enddo
    do j=oG3%JsdB,oG3%JedB ; do i=oG3%IsdB,oG3%IedB ; oG3%areaBu(i,j) = global_value(4, i+io, j+jo) ; enddo ; enddo
    call copy_MOM_grid_to_dyngrid(oG3, dG, US)
    allocate(expect(dG%isc:dG%iec,dG%jsc:dG%jec))
    do j=dG%jsc,dG%jec ; do i=dG%isc,dG%iec ; expect(i,j) = global_value(1, i+id, j+jd) ; enddo ; enddo
    call check_field(error, dG%dxT(dG%isc:dG%iec,dG%jsc:dG%jec), expect, dG%isc, dG%jsc, &
                     "dxT is copied to the dynamic grid with narrower halos at the same global indices")
    deallocate(expect) ; allocate(expect(dG%IscB:dG%IecB,dG%jsc:dG%jec))
    do j=dG%jsc,dG%jec ; do i=dG%IscB,dG%IecB ; expect(i,j) = global_value(2, i+id, j+jd) ; enddo ; enddo
    call check_field(error, dG%dxCu(dG%IscB:dG%IecB,dG%jsc:dG%jec), expect, dG%IscB, dG%jsc, &
                     "dxCu is copied to the dynamic grid with narrower halos at the same global indices")
    deallocate(expect) ; allocate(expect(dG%isc:dG%iec,dG%JscB:dG%JecB))
    do j=dG%JscB,dG%JecB ; do i=dG%isc,dG%iec ; expect(i,j) = global_value(3, i+id, j+jd) ; enddo ; enddo
    call check_field(error, dG%dyCv(dG%isc:dG%iec,dG%JscB:dG%JecB), expect, dG%isc, dG%JscB, &
                     "dyCv is copied to the dynamic grid with narrower halos at the same global indices")
    deallocate(expect) ; allocate(expect(dG%IscB:dG%IecB,dG%JscB:dG%JecB))
    do j=dG%JscB,dG%JecB ; do i=dG%IscB,dG%IecB ; expect(i,j) = global_value(4, i+id, j+jd) ; enddo ; enddo
    call check_field(error, dG%areaBu(dG%IscB:dG%IecB,dG%JscB:dG%JecB), expect, dG%IscB, dG%JscB, &
                     "areaBu is copied to the dynamic grid with narrower halos at the same global indices")
    deallocate(expect)
    call MOM_grid_end(oG3)
    call deallocate_MOM_domain(oG3%Domain)
    call destroy_dyn_horgrid(dG)
    call deallocate_MOM_domain(Domain3)
  end associate
  call test_fixture_end(fx)
end subroutine test_halo_widths

end module MOM_transcribe_grid_tests
