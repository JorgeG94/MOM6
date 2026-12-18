! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics mediator when the diagnostics are written as checksums, with the diagnostic axes labelled by
!! the indices of the grid, using the model that is built for the tests of the diagnostic remapping.
!!
!! With DIAG_AS_CHKSUM the diagnostics are not sent to the diagnostics manager but their checksums are written to a text
!! file, one line for each post of each variant of a diagnostic.  The tests post fields of every dimension and every
!! staggering and check the lines of the file: the same data gives the same checksum, different data gives another
!! one, the means that are written are the expected ones and each line ends with the time of the post.  There are
!! lines for the native diagnostics, for their variants on the diagnostic vertical coordinates and for their horizontal
!! averages, but none for the downsampled diagnostics, which are not registered in checksum mode.
module MOM_diag_mediator_chksum_tests

use MOM_diag_mediator, only : register_diag_field, register_scalar_field, register_static_field, post_data
use MOM_diag_mediator, only : post_data_1d_k, enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator, only : diag_mediator_close_registration
use MOM_diag_mediator_remap_tests, only : build_model, G_r, GV_r, diag_r, h_r
use MOM_testdrive_utils, only : check, check_real, remove_file
use MOM_time_manager, only : set_time, time_type
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests

contains

!> Collect the tests of the checksum diagnostics
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("diagnostics as checksums", test_chksums) &
      ]
end subroutine collect_tests

!> Find the checksums or the means that are written for a diagnostic.  Each post gives a line of the mean, minimum and
!! maximum, then a line with the checksum "c=", and both end with the name of the diagnostic and the time.
subroutine find_values(lines, n, key, chk, means)
  character(len=200), intent(in) :: lines(:) !< The lines of the file
  integer,            intent(in) :: n !< The number of lines
  character(len=*),   intent(in) :: key !< The name of the diagnostic and the end of its name, with a space
  integer, allocatable, intent(out) :: chk(:) !< The checksums of the posts [nondim]
  real, allocatable,    intent(out) :: means(:) !< The means of the posts [a]
  integer :: m, ip, ios, c
  real :: v_real ! A mean from the file [a]

  allocate(chk(0), means(0))
  do m=1,n
    if (index(lines(m), key) == 0) cycle
    ip = index(lines(m), "c=")
    if (ip > 0) then
      read(lines(m)(ip+2:), *, iostat=ios) c
      if (ios == 0) chk = [chk, c]
    endif
    ip = index(lines(m), "mean=")
    if (ip > 0) then
      read(lines(m)(ip+5:), *, iostat=ios) v_real
      if (ios == 0) means = [means, v_real]
    endif
  enddo
end subroutine find_values

!> Post diagnostics on all kinds of axes as checksums and check the lines that are written.
subroutine test_chksums(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  integer :: id(14) ! The ids of the diagnostics
  integer :: id_many(110) ! The ids of many scalar diagnostics, more than the number that the diagnostics hold at first
  character(len=20) :: name ! The name of a diagnostic
  character(len=5) :: coords(3) ! The names of the diagnostic vertical coordinates
  character(len=40) :: pre ! The module name of the diagnostics on a diagnostic vertical coordinate, with its end
  real, allocatable :: f3(:,:,:), fu3(:,:,:), fv3(:,:,:), fq3(:,:,:) ! Fields in layers [H ~> m or kg m-2]
  real, allocatable :: f2(:,:), fu2(:,:), fv2(:,:), fq2(:,:) ! Fields without layers [H ~> m or kg m-2]
  real, allocatable :: fi3(:,:,:) ! A field at interfaces that is the depth plus a constant in each column [m]
  real :: f1(5) ! A profile [H ~> m or kg m-2]
  character(len=200), allocatable :: lines(:)
  integer :: i, j, k, n, u, ios, c, m, ln, n_bad
  logical :: truncated ! True if the file has more lines than can be read
  type(time_type) :: t_post

  call remove_file("chksum_diag") ! The file that the diagnostics write the checksums to
  call build_model()
  ! The expected means of the u- and v-point diagnostics below hold for any memory, because the checksums take the
  ! means over the h-point computational domain, but this is the memory that is tested.
  call check(error, G_r%symmetric, .true., more="the grid of the tests has symmetric memory")
  ! The domain is zonally reentrant but not meridionally, so all u faces are wet and the northern v faces are land.
  call check(error, G_r%mask2dCu(G_r%iec,G_r%jsc) == 1.0, .true., more="the eastern u faces are wet (reentrant)")
  call check(error, G_r%mask2dCv(G_r%isc,G_r%jec) == 0.0, .true., more="the northern v faces are land")
  ! The rows of the halo to the south and north of the domain are land, where the diagnostic coordinates have no
  ! thickness.  The state of the remap tests has the same thicknesses there as in the ocean, but a model has vanished
  ! layers over land, which is what the remapping of the v faces between the ocean and the land assumes.
  h_r(:,G_r%jsd:G_r%jsc-1,:) = 0.0 ; h_r(:,G_r%jec+1:G_r%jed,:) = 0.0
  t_post = set_time(86400)
  allocate(f3(G_r%isd:G_r%ied, G_r%jsd:G_r%jed, GV_r%ke), f2(G_r%isd:G_r%ied, G_r%jsd:G_r%jed))
  allocate(fu3(G_r%IsdB:G_r%IedB, G_r%jsd:G_r%jed, GV_r%ke), fu2(G_r%IsdB:G_r%IedB, G_r%jsd:G_r%jed))
  allocate(fv3(G_r%isd:G_r%ied, G_r%JsdB:G_r%JedB, GV_r%ke), fv2(G_r%isd:G_r%ied, G_r%JsdB:G_r%JedB))
  allocate(fq3(G_r%IsdB:G_r%IedB, G_r%JsdB:G_r%JedB, GV_r%ke), fq2(G_r%IsdB:G_r%IedB, G_r%JsdB:G_r%JedB))
  allocate(fi3(G_r%isd:G_r%ied, G_r%jsd:G_r%jed, GV_r%ke+1))
  do k=1,GV_r%ke ; do j=G_r%jsd,G_r%jed ; do i=G_r%isd,G_r%ied
    f3(i,j,k) = 100.0*real(k) + 10.0*real(j) + real(i)
  enddo ; enddo ; enddo
  f2(:,:) = f3(:,:,1)
  do k=1,GV_r%ke
    do j=G_r%jsd,G_r%jed ; do I=G_r%IsdB,G_r%IedB
      fu3(I,j,k) = 100.0*real(k) + 10.0*real(j) + real(I)
    enddo ; enddo
    do J=G_r%JsdB,G_r%JedB ; do i=G_r%isd,G_r%ied
      fv3(i,J,k) = 100.0*real(k) + 10.0*real(J) + real(i)
    enddo ; enddo
    do J=G_r%JsdB,G_r%JedB ; do I=G_r%IsdB,G_r%IedB
      fq3(I,J,k) = 100.0*real(k) + 10.0*real(J) + real(I)
    enddo ; enddo
  enddo
  fu2(:,:) = fu3(:,:,1) ; fv2(:,:) = fv3(:,:,1) ; fq2(:,:) = fq3(:,:,1)
  f1(:) = [(real(k), k=1,5)]
  ! The interfaces of the state are at depths of 0, 100, 200, 400, 700 and 1000 m in the domain.
  do j=G_r%jsd,G_r%jed ; do i=G_r%isd,G_r%ied
    fi3(i,j,1) = 10.0*real(j) + real(i)
    do K=1,GV_r%ke
      fi3(i,j,K+1) = fi3(i,j,K) + GV_r%H_to_m*h_r(i,j,k)
    enddo
  enddo ; enddo

  id(1) = register_scalar_field('ocean_model', 'cs_scalar', set_time(0), diag_r, 'A scalar', 'm')
  id(2) = register_diag_field('ocean_model', 'cs_TL', diag_r%axesTL, set_time(0), 'Layers at tracer points', 'm')
  id(3) = register_diag_field('ocean_model', 'cs_CuL', diag_r%axesCuL, set_time(0), 'Layers at u points', 'm')
  id(4) = register_diag_field('ocean_model', 'cs_CvL', diag_r%axesCvL, set_time(0), 'Layers at v points', 'm')
  id(5) = register_diag_field('ocean_model', 'cs_BL', diag_r%axesBL, set_time(0), 'Layers at q points', 'm')
  id(6) = register_diag_field('ocean_model', 'cs_T1', diag_r%axesT1, set_time(0), 'Tracer points', 'm')
  id(7) = register_diag_field('ocean_model', 'cs_Cu1', diag_r%axesCu1, set_time(0), 'u points', 'm')
  id(8) = register_diag_field('ocean_model', 'cs_Cv1', diag_r%axesCv1, set_time(0), 'v points', 'm')
  id(9) = register_diag_field('ocean_model', 'cs_B1', diag_r%axesB1, set_time(0), 'q points', 'm')
  id(10) = register_diag_field('ocean_model', 'cs_ZL', diag_r%axesZL, set_time(0), 'A profile of layers', 'm')
  id(11) = register_static_field('ocean_model', 'cs_static', diag_r%axesT1, 'A static field', 'm')
  id(12) = register_diag_field('ocean_model', 'cs_TLc', diag_r%axesTL, set_time(0), 'Layers that are converted', &
                               'm', conversion=2.0)
  id(13) = register_diag_field('ocean_model', 'cs_Cu1c', diag_r%axesCu1, set_time(0), 'u points that are converted', &
                               'm', conversion=2.0)
  id(14) = register_diag_field('ocean_model', 'cs_Ti', diag_r%axesTi, set_time(0), 'Interfaces at tracer points', 'm')
  do k=1,size(id_many)
    write(name, '("cs_many_",i0)') k
    id_many(k) = register_scalar_field('ocean_model', trim(name), set_time(0), diag_r, 'One of many scalars', 'm')
  enddo
  call diag_mediator_close_registration(diag_r)
  call check(error, all(id_many(2:) > id_many(:size(id_many)-1)) .and. (id_many(1) > 0), .true., &
             more="more diagnostics than the first allocation are registered with increasing ids")
  call check(error, all(id(:) > 0), .true., more="every diagnostic that is registered has a positive id")
  call check(error, diag_r%index_space_axes, .true., more="the axes are in index space")

  ! The static field is posted before the averaging is enabled, when the end time of the diagnostics has not been set,
  ! so the time at the end of its line is not checked (see #162).
  call post_data(id(11), f2, diag_r, is_static=.true.)
  call enable_averaging(86400.0, t_post, diag_r)
  call post_data(id(1), 4.5, diag_r)
  call post_data(id_many(110), 7.25, diag_r)
  call post_data(id(2), f3, diag_r) ; call post_data(id(2), f3, diag_r) ; call post_data(id(2), 2.0*f3, diag_r)
  call post_data(id(3), fu3, diag_r) ; call post_data(id(4), fv3, diag_r) ; call post_data(id(5), fq3, diag_r)
  call post_data(id(6), f2, diag_r) ; call post_data(id(6), f2, diag_r) ; call post_data(id(6), 3.0*f2, diag_r)
  call post_data(id(7), fu2, diag_r) ; call post_data(id(8), fv2, diag_r) ; call post_data(id(9), fq2, diag_r)
  call post_data_1d_k(id(10), f1, diag_r)
  call post_data(id(12), f3, diag_r) ; call post_data(id(13), fu2, diag_r)
  call post_data(id(14), fi3, diag_r)
  call disable_averaging(diag_r)
  call diag_mediator_end(t_post, diag_r, end_diag_manager=.true.)

  allocate(lines(500)) ; n = 0 ; truncated = .false.
  open(newunit=u, file="chksum_diag", status='old', action='read', iostat=ios)
  call check(error, ios, 0, more="the file of checksums can be opened")
  if (ios == 0) then
    do
      if (n == size(lines)) then
        read(u, '(a)', iostat=ios) name
        truncated = (ios == 0)
        exit
      endif
      read(u, '(a)', iostat=ios) lines(n+1)
      if (ios /= 0) exit
      n = n + 1
    enddo
    close(u)
  endif
  call check(error, n > 20, .true., more="the file of checksums has lines for the posts")
  call check(error, truncated, .false., more="all the lines of the file of checksums are read")

  ! Each line of a post in the averaging interval ends with the days and seconds of its end time.
  n_bad = 0
  do m=1,n
    if (index(lines(m), "ocean_model-cs_static ") > 0) cycle
    ln = len_trim(lines(m))
    if (ln < 4) then
      n_bad = n_bad + 1
    elseif (lines(m)(ln-3:ln) /= " 1 0") then
      n_bad = n_bad + 1
    endif
  enddo
  call check(error, n_bad, 0, more="number of lines that do not end with the time of the post, 1 0")
  ! The downsampled diagnostics are not registered in checksum mode, so they have no lines.
  n_bad = 0
  do m=1,n ; if (index(lines(m), "_d2-") > 0) n_bad = n_bad + 1 ; enddo
  call check(error, n_bad, 0, more="number of lines of downsampled diagnostics, as ocean_model_d2-")

  ! Fields posted on the native grid: the first two posts are the same and the third is twice the field.  The fields
  ! are 100k + 10j + i, and the computational indices are 3 to 6, so their means are 149.5 in the first layer and
  ! 349.5 over the five layers.  The u- and v-point means are taken over the h-point computational domain, as are the
  ! q-point ones, so they are the same.
  call check_posts("ocean_model-cs_TL ", [349.5, 349.5, 699.0], "tracer layers")
  call check_posts("ocean_model-cs_T1 ", [149.5, 149.5, 448.5], "tracer points")
  call check_posts("ocean_model-cs_TL_xyave ", [349.5, 349.5, 699.0], "area mean of tracer layers")
  call check_one("ocean_model-cs_scalar ", 4.5, "scalar")
  call check_one("ocean_model-cs_many_110 ", 7.25, "the last of many scalars")
  call check_one("ocean_model-cs_static ", 149.5, "static field")
  call check_one("ocean_model-cs_ZL ", 3.0, "profile")
  call check_one("ocean_model-cs_Cu1 ", 149.5, "u points")
  call check_one("ocean_model-cs_Cv1 ", 149.5, "v points")
  call check_one("ocean_model-cs_B1 ", 149.5, "q points")
  call check_one("ocean_model-cs_CuL ", 349.5, "u layers")
  call check_one("ocean_model-cs_CvL ", 349.5, "v layers")
  call check_one("ocean_model-cs_BL ", 349.5, "q layers")
  ! The horizontal averages are weighted by the wet faces.  All the u faces are wet, but the northern v faces (J=6)
  ! are land, so the mean of the v-point average is over J from 3 to 5.  The q-point layers have no average.
  call check_one("ocean_model-cs_CuL_xyave ", 349.5, "area mean of u layers")
  call check_one("ocean_model-cs_CvL_xyave ", 344.5, "area mean of v layers, without the land faces")
  call check_none("ocean_model-cs_BL_xyave ", "area mean of q layers")
  ! A conversion factor of 2 doubles the means of the field and of its average
  call check_one("ocean_model-cs_TLc ", 699.0, "converted tracer layers")
  call check_one("ocean_model-cs_TLc_xyave ", 699.0, "area mean of converted tracer layers")
  call check_one("ocean_model-cs_Cu1c ", 299.0, "converted u points")
  ! The mean of the depths of the interfaces is 400 m, and that of 10j + i is 49.5.
  call check_one("ocean_model-cs_Ti ", 449.5, "tracer interfaces")
  call check_one("ocean_model-cs_Ti_xyave ", 449.5, "area mean of tracer interfaces")

  ! The same fields on the diagnostic coordinates.  The column is 100, 100, 200, 300 and 300 m thick over a flat bottom
  ! at 1000 m, and the layers of the diagnostic coordinates have equal thicknesses, so the mean of the layers is the
  ! mean that is weighted by thickness, which the remapping conserves: 360 + 10j + i in each column, with a mean of
  ! 409.5.  The field at interfaces is interpolated and is linear in depth, so its means are the mean of the depths of
  ! the equally spaced interfaces, 500 m, plus 49.5.  The q-point fields are not remapped.
  coords(:) = [character(len=5) :: "z", "sigma", "zu"]
  do c=1,3
    pre = "ocean_model_"//trim(coords(c))//"-"
    call check_posts(trim(pre)//"cs_TL ", [409.5, 409.5, 819.0], trim(coords(c))//" tracer layers")
    ! Doubling a field changes only the exponents, and the sums of the bits of the averages on the z* coordinate
    ! happen to be the same for both fields (79), so the means alone tell the posts of the averages apart.
    call check_posts(trim(pre)//"cs_TL_xyave ", [409.5, 409.5, 819.0], "area mean of "//trim(coords(c))//" layers", &
                     differ=.false.)
    call check_one(trim(pre)//"cs_CuL ", 409.5, trim(coords(c))//" u layers")
    call check_one(trim(pre)//"cs_CuL_xyave ", 409.5, "area mean of "//trim(coords(c))//" u layers")
    ! The mask of the remapped v faces is set where either side is wet, so the northern faces between the ocean and
    ! the land are remapped too, from half of the column of the state onto half of the diagnostic column, which
    ! conserves their mean as well.  Their average is over the wet faces, J from 3 to 5: 360 + 40 + 4.5.
    call check_one(trim(pre)//"cs_CvL ", 409.5, trim(coords(c))//" v layers")
    call check_one(trim(pre)//"cs_CvL_xyave ", 404.5, "area mean of "//trim(coords(c))//" v layers")
    call check_one(trim(pre)//"cs_TLc ", 819.0, trim(coords(c))//" converted tracer layers")
    call check_one(trim(pre)//"cs_TLc_xyave ", 819.0, "area mean of "//trim(coords(c))//" converted layers")
    call check_one(trim(pre)//"cs_Ti ", 549.5, trim(coords(c))//" tracer interfaces")
    call check_one(trim(pre)//"cs_Ti_xyave ", 549.5, "area mean of "//trim(coords(c))//" tracer interfaces")
    call check_none(trim(pre)//"cs_BL ", trim(coords(c))//" q layers")
  enddo
  call remove_file("chksum_diag")

contains

  !> Check the three posts of a diagnostic: the first two have the same checksum and the third another one, and the
  !! means of all three
  subroutine check_posts(key, expect_means, label, differ)
    character(len=*), intent(in) :: key !< The name of the diagnostic, with its end
    real,             intent(in) :: expect_means(3) !< The means of the three posts [a]
    character(len=*), intent(in) :: label !< A label for the checks
    logical, optional, intent(in) :: differ !< If false, the checksum of the third post is not checked
    integer, allocatable :: chk(:)
    real, allocatable :: mn(:) ! The means that are written [a]
    logical :: do_differ

    do_differ = .true. ; if (present(differ)) do_differ = differ
    call find_values(lines, n, key, chk, mn)
    call check(error, size(chk), 3, more="number of checksums of the posts of "//label)
    if (size(chk) == 3) then
      call check(error, chk(1) == chk(2), .true., more="the same data has the same checksum: "//label)
      if (do_differ) &
        call check(error, chk(3) /= chk(1), .true., more="different data has a different checksum: "//label)
    endif
    call check(error, size(mn), 3, more="number of means of the posts of "//label)
    if (size(mn) == 3) &
      call check(error, count(abs(mn - expect_means) > 1.0e-9*maxval(abs(expect_means))), 0, &
                 more="means that are written for "//label)
  end subroutine check_posts

  !> Check the one post of a diagnostic, with its mean
  subroutine check_one(key, expect_mean, label)
    character(len=*), intent(in) :: key !< The name of the diagnostic, with its end
    real,             intent(in) :: expect_mean !< The mean of the post [a]
    character(len=*), intent(in) :: label !< A label for the checks
    integer, allocatable :: chk(:)
    real, allocatable :: mn(:) ! The means that are written [a]

    call find_values(lines, n, key, chk, mn)
    call check(error, size(chk), 1, more="number of checksums of the post of "//label)
    call check(error, size(mn), 1, more="number of means of the post of "//label)
    if (size(mn) == 1) &
      call check_real(error, mn(1), expect_mean, more="mean that is written for "//label, thr=1.0e-9*abs(expect_mean))
  end subroutine check_one

  !> Check that no line is written for a diagnostic
  subroutine check_none(key, label)
    character(len=*), intent(in) :: key !< The name of the diagnostic, with its end
    character(len=*), intent(in) :: label !< A label for the checks
    integer, allocatable :: chk(:)
    real, allocatable :: mn(:) ! The means that are written [a]

    call find_values(lines, n, key, chk, mn)
    call check(error, size(chk) + size(mn), 0, more="number of lines that are written for "//label)
  end subroutine check_none

end subroutine test_chksums

end module MOM_diag_mediator_chksum_tests
