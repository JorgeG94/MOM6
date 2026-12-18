! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnosis of the buoyancy flux and work done by diapycnal diffusivities.
!!
!! The buoyancy flux at an interface is -N2*Kd, and its integral over a layer is its mean over the layer
!! interfaces times the layer thickness.  The tests also check which diffusivity arrays are allocated for
!! each of the requestable diagnostics, with what bounds and initial values, and that no diagnostics are
!! registered without an equation of state.  The drivers request every diagnostic that KdWork_init can
!! register, so that a registration that is done before the test of the equation of state is seen.
!!
!! diagnoseKdWork does no unit conversion, so the rescaled driver only checks the conversions of the test
!! itself.  The conversions of the posted diagnostics are checked by MOM_diagnose_KdWork_diags_tests.
module MOM_diagnose_KdWork_tests

use MOM_diagnose_KdWork, only : vbf_CS, diagnoseKdWork, Allocate_VBF_CS, Deallocate_VBF_CS, KdWork_init, KdWork_end
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_int_array
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, requested_diagnostics

!> The processes in the order of their diffusivities in vbf_CS, as they appear in the names of the ids
character(len=*), parameter :: process(14) = [ character(len=10) :: 'BBL', 'ePBL', 'KS', 'bkgnd', 'ddiff_temp', &
    'ddiff_salt', 'leak', 'quad', 'itidal', 'Froude', 'slope', 'lowmode', 'Niku', 'itides' ]
!> The names of the diffusivities in vbf_CS, in their order there
character(len=*), parameter :: kd_name(14) = [ character(len=10) :: 'Kd_BBL', 'Kd_ePBL', 'Kd_KS', 'Kd_bkgnd', &
    'Kd_ddiff_T', 'Kd_ddiff_S', 'Kd_leak', 'Kd_quad', 'Kd_itidal', 'Kd_Froude', 'Kd_slope', 'Kd_lowmode', &
    'Kd_Niku', 'Kd_itides' ]
!> The parts of the names of the ids of the total, salt and temperature fluxes
character(len=*), parameter :: total_part(3) = [ character(len=5) :: '', '_salt', '_temp' ]
!> The parts of the names of the ids of the fluxes at the interfaces and their layer, column and global integrals
character(len=*), parameter :: integral_part(4) = [ character(len=4) :: '', '_dz', '_idz', '_idV' ]
!> The number of diagnostic ids in vbf_CS, 4 for each of the 3 total fluxes and of the 14 processes
integer, parameter :: n_ids = 68
!> The added note for the check that issue #69 makes fail
character(len=*), parameter :: issue_69 = " (issue #69: Allocate_VBF_CS tests id_Bdif_idV_ddiff_salt twice and " // &
    "not id_Bdif_idz_ddiff_salt, so Kd_ddiff_S is not allocated for that diagnostic although it is used for it)"

contains

!> Collect the tests of the diagnosis of the work done by diffusivities
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
      new_unittest("buoyancy flux and layer integral", test_diagnose), &
      new_unittest("no equation of state", test_no_eos), &
      new_unittest("allocation by diagnostic", test_allocation), &
      new_unittest("allocation for id_Bdif_idz_ddiff_salt", test_allocation_idz_ddiff_salt) ]
end subroutine collect_tests

!> Every diagnostic that KdWork_init can register, as module:field, in the order of id_list
function requested_diagnostics() result(fields)
  character(len=60) :: fields(n_ids) !< The diagnostics, as module:field
  character(len=:), allocatable :: proc ! The name of a process in the name of its diagnostics
  integer :: m, n ! Indices of the integrals and of the total fluxes or processes

  do n=1,3 ; do m=1,4
    fields(4*(n-1)+m) = 'ocean_model:Bflx'//trim(total_part(n))//'_dia_diff'//trim(integral_part(m))
  enddo ; enddo
  do n=1,14
    proc = trim(process(n))
    if (proc == 'ddiff_temp') proc = 'ddiff_heat'
    do m=1,4
      fields(12+4*(n-1)+m) = 'ocean_model:Bflx_dia_diff'//trim(integral_part(m))//'_'//proc
    enddo
  enddo
end function requested_diagnostics

!> The buoyancy flux is -N2*Kd at the interior interfaces and zero at the top and bottom, even where N2 and Kd are
!! not, and the layer integral is the mean of the two interface fluxes times the thickness, whatever the units.
subroutine test_diagnose(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  real, allocatable :: N2(:,:,:) ! Buoyancy frequency squared at the interfaces [T-2 ~> s-2]
  real, allocatable :: Kd(:,:,:) ! Diffusivity at the interfaces [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real, allocatable :: B(:,:,:) ! Buoyancy flux at the interfaces [H Z T-3 ~> m2 s-3 or W m-3]
  real, allocatable :: Bdz(:,:,:) ! Layer integral of the buoyancy flux [H Z2 T-3 ~> m3 s-3 or W m-2]
  real, allocatable :: dz(:,:,:) ! Layer thicknesses [Z ~> m]
  real :: N2_s(6), Kd_m(6), dz_m(5) ! Interface N2 [s-2], diffusivities [m2 s-1] and layer thicknesses [m]
  real :: expect(6), expect_dz(5) ! The expected fluxes [m2 s-3] and layer integrals [m3 s-3]
  real :: cf ! Conversion of the flux from internal units to m2 s-3 [m2 s-3 H-1 Z-1 T3 ~> 1]
  integer :: i, j, k, isd, ied, jsd, jed, isc, iec, jsc, jec

  call test_fixture_init(fx, "kdwork_diagnose")
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  isc = fx%G%isc ; iec = fx%G%iec ; jsc = fx%G%jsc ; jec = fx%G%jec
  allocate(N2(isd:ied,jsd:jed,6), Kd(isd:ied,jsd:jed,6), B(isd:ied,jsd:jed,6), Bdz(isd:ied,jsd:jed,5), &
           dz(isd:ied,jsd:jed,5))
  ! N2 and Kd are not zero at the top and bottom, so that the flux there is zero only because it is set so.
  N2_s = [ 3.0e-5, 1.0e-5, 2.0e-5, 4.0e-5, 8.0e-5, 6.0e-5 ]
  Kd_m = [ 4.0e-4, 1.0e-4, 2.0e-4, 3.0e-4, 5.0e-4, 7.0e-4 ]
  dz_m = [ 10.0, 20.0, 40.0, 80.0, 160.0 ]
  do k=1,6 ; do j=jsd,jed ; do i=isd,ied
    N2(i,j,k) = N2_s(k) * (fx%US%T_to_s**2) * (1.0 + 0.1*real(i-isc))
    Kd(i,j,k) = Kd_m(k) * fx%GV%m_to_H * fx%US%m_to_Z * fx%US%T_to_s
  enddo ; enddo ; enddo
  do k=1,5 ; dz(:,:,k) = dz_m(k) * fx%US%m_to_Z ; enddo
  cf = fx%GV%H_to_m * fx%US%Z_to_m * (fx%US%s_to_T**3)
  do k=1,6
    expect(k) = -N2_s(k) * Kd_m(k)
    if ((k == 1) .or. (k == 6)) expect(k) = 0.0
  enddo
  do k=1,5 ; expect_dz(k) = 0.5 * (expect(k) + expect(k+1)) * dz_m(k) ; enddo

  ! Without dz only the interface flux is returned
  B(:,:,:) = 1.0
  call diagnoseKdWork(fx%G, fx%GV, N2, Kd, B)
  do k=1,6
    call check_real(error, B(isc,jsc,k) * cf, expect(k), thr=1.0e-12*maxval(abs(expect)), &
                    more="interface buoyancy flux is -N2*Kd inside and 0 at the top and bottom, interface "// &
                    char(48+k))
  enddo
  call check_real(error, maxval(abs(B(isc:iec,jsc:jec,1))) + maxval(abs(B(isc:iec,jsc:jec,6))), 0.0, thr=0.0, &
                  more="no buoyancy flux through the top and bottom anywhere, although N2 and Kd are not zero there")
  call check_real(error, B(isc+2,jsc+1,3) * cf, expect(3) * 1.2, thr=1.0e-12*maxval(abs(expect)), &
                  more="the buoyancy flux follows the N2 variation in i")

  ! With dz the layer integrals are returned
  Bdz(:,:,:) = 1.0
  call diagnoseKdWork(fx%G, fx%GV, N2, Kd, B, dz=dz, Bdif_flx_dz=Bdz)
  do k=1,5
    call check_real(error, Bdz(isc,jsc,k) * cf * fx%US%Z_to_m, expect_dz(k), &
                    thr=1.0e-12*maxval(abs(expect_dz)), more="layer integral of the flux, layer "//char(48+k))
  enddo
  call check_real(error, sum(Bdz(isc,jsc,:)) * cf * fx%US%Z_to_m, sum(expect_dz), &
                  thr=1.0e-12*maxval(abs(expect_dz)), more="column integral of the flux")

  ! A zero diffusivity does no work.  B and Bdz still hold the results above, so this also checks that every
  ! point of the compute domain is set.
  Kd(:,:,:) = 0.0
  call diagnoseKdWork(fx%G, fx%GV, N2, Kd, B, dz=dz, Bdif_flx_dz=Bdz)
  call check_real(error, maxval(abs(B(isc:iec,jsc:jec,:))) + maxval(abs(Bdz(isc:iec,jsc:jec,:))), 0.0, thr=0.0, &
                  more="no work without diffusivity")

  deallocate(N2, Kd, B, Bdz, dz)
  call test_fixture_end(fx)
end subroutine test_diagnose

!> Without an equation of state nothing is registered, no calculation is requested, no diffusivity is allocated
!! and the structure is allocated and released.
subroutine test_no_eos(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(vbf_CS), pointer :: V => NULL() ! The buoyancy flux diagnostic structure
  integer :: ids(n_ids) ! The diagnostic ids
  logical :: used ! True if any of the diagnostics are on
  integer :: m

  call test_fixture_init(fx, "kdwork_no_eos")
  used = .true.
  call KdWork_init(fx%Time, fx%G, fx%GV, fx%US, .false., fx%diag, V, used)
  call check(error, associated(V), .true., more="the structure is allocated")
  call check(error, used, .false., more="no diagnostics are used without an equation of state")
  call check(error, V%do_bflx_salt .or. V%do_bflx_temp .or. V%do_bflx_salt_dz .or. V%do_bflx_temp_dz, .false., &
             more="no buoyancy flux calculations are flagged")
  ids = id_list(V)
  do m=1,n_ids
    call check(error, ids(m), -1, more=id_name(m)//" is not registered without an equation of state")
  enddo
  call check_int_array(error, assoc_flags(V), onehot(0), more="no diffusivity is allocated")
  call KdWork_end(V)
  call check(error, associated(V), .false., more="the structure is released")
  call test_fixture_end(fx)
end subroutine test_no_eos

!> Each requested diagnostic of each diffusivity allocates the array of that diffusivity and no other, with the
!! bounds of the data domain and the interfaces and filled with zeros, and the diagnostics of the total fluxes
!! allocate nothing.  Nothing is allocated when nothing is requested.  Each case sets one id, and check_alloc
!! checks that it is the named one and sets it back.  The case of id_Bdif_idz_ddiff_salt, which issue #69 makes
!! fail, is in test_allocation_idz_ddiff_salt.
subroutine test_allocation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(vbf_CS) :: V ! The buoyancy flux diagnostic structure

  call test_fixture_init(fx, "kdwork_alloc")
  call check_alloc(error, fx, V, 0, "")
  ! The total fluxes use the total diffusivities that are passed to KdWork_Diagnostics.
  V%id_Bdif = 1 ; call check_alloc(error, fx, V, 0, "id_Bdif")
  V%id_Bdif_dz = 1 ; call check_alloc(error, fx, V, 0, "id_Bdif_dz")
  V%id_Bdif_idz = 1 ; call check_alloc(error, fx, V, 0, "id_Bdif_idz")
  V%id_Bdif_idV = 1 ; call check_alloc(error, fx, V, 0, "id_Bdif_idV")
  V%id_Bdif_salt = 1 ; call check_alloc(error, fx, V, 0, "id_Bdif_salt")
  V%id_Bdif_salt_dz = 1 ; call check_alloc(error, fx, V, 0, "id_Bdif_salt_dz")
  V%id_Bdif_salt_idz = 1 ; call check_alloc(error, fx, V, 0, "id_Bdif_salt_idz")
  V%id_Bdif_salt_idV = 1 ; call check_alloc(error, fx, V, 0, "id_Bdif_salt_idV")
  V%id_Bdif_temp = 1 ; call check_alloc(error, fx, V, 0, "id_Bdif_temp")
  V%id_Bdif_temp_dz = 1 ; call check_alloc(error, fx, V, 0, "id_Bdif_temp_dz")
  V%id_Bdif_temp_idz = 1 ; call check_alloc(error, fx, V, 0, "id_Bdif_temp_idz")
  V%id_Bdif_temp_idV = 1 ; call check_alloc(error, fx, V, 0, "id_Bdif_temp_idV")
  ! Each process allocates its own diffusivity.
  V%id_Bdif_BBL = 1 ; call check_alloc(error, fx, V, 1, "id_Bdif_BBL")
  V%id_Bdif_dz_BBL = 1 ; call check_alloc(error, fx, V, 1, "id_Bdif_dz_BBL")
  V%id_Bdif_idz_BBL = 1 ; call check_alloc(error, fx, V, 1, "id_Bdif_idz_BBL")
  V%id_Bdif_idV_BBL = 1 ; call check_alloc(error, fx, V, 1, "id_Bdif_idV_BBL")
  V%id_Bdif_ePBL = 1 ; call check_alloc(error, fx, V, 2, "id_Bdif_ePBL")
  V%id_Bdif_dz_ePBL = 1 ; call check_alloc(error, fx, V, 2, "id_Bdif_dz_ePBL")
  V%id_Bdif_idz_ePBL = 1 ; call check_alloc(error, fx, V, 2, "id_Bdif_idz_ePBL")
  V%id_Bdif_idV_ePBL = 1 ; call check_alloc(error, fx, V, 2, "id_Bdif_idV_ePBL")
  V%id_Bdif_KS = 1 ; call check_alloc(error, fx, V, 3, "id_Bdif_KS")
  V%id_Bdif_dz_KS = 1 ; call check_alloc(error, fx, V, 3, "id_Bdif_dz_KS")
  V%id_Bdif_idz_KS = 1 ; call check_alloc(error, fx, V, 3, "id_Bdif_idz_KS")
  V%id_Bdif_idV_KS = 1 ; call check_alloc(error, fx, V, 3, "id_Bdif_idV_KS")
  V%id_Bdif_bkgnd = 1 ; call check_alloc(error, fx, V, 4, "id_Bdif_bkgnd")
  V%id_Bdif_dz_bkgnd = 1 ; call check_alloc(error, fx, V, 4, "id_Bdif_dz_bkgnd")
  V%id_Bdif_idz_bkgnd = 1 ; call check_alloc(error, fx, V, 4, "id_Bdif_idz_bkgnd")
  V%id_Bdif_idV_bkgnd = 1 ; call check_alloc(error, fx, V, 4, "id_Bdif_idV_bkgnd")
  V%id_Bdif_ddiff_temp = 1 ; call check_alloc(error, fx, V, 5, "id_Bdif_ddiff_temp")
  V%id_Bdif_dz_ddiff_temp = 1 ; call check_alloc(error, fx, V, 5, "id_Bdif_dz_ddiff_temp")
  V%id_Bdif_idz_ddiff_temp = 1 ; call check_alloc(error, fx, V, 5, "id_Bdif_idz_ddiff_temp")
  V%id_Bdif_idV_ddiff_temp = 1 ; call check_alloc(error, fx, V, 5, "id_Bdif_idV_ddiff_temp")
  V%id_Bdif_ddiff_salt = 1 ; call check_alloc(error, fx, V, 6, "id_Bdif_ddiff_salt")
  V%id_Bdif_dz_ddiff_salt = 1 ; call check_alloc(error, fx, V, 6, "id_Bdif_dz_ddiff_salt")
  ! id_Bdif_idz_ddiff_salt (issue #69) is checked in test_allocation_idz_ddiff_salt.
  V%id_Bdif_idV_ddiff_salt = 1 ; call check_alloc(error, fx, V, 6, "id_Bdif_idV_ddiff_salt")
  V%id_Bdif_leak = 1 ; call check_alloc(error, fx, V, 7, "id_Bdif_leak")
  V%id_Bdif_dz_leak = 1 ; call check_alloc(error, fx, V, 7, "id_Bdif_dz_leak")
  V%id_Bdif_idz_leak = 1 ; call check_alloc(error, fx, V, 7, "id_Bdif_idz_leak")
  V%id_Bdif_idV_leak = 1 ; call check_alloc(error, fx, V, 7, "id_Bdif_idV_leak")
  V%id_Bdif_quad = 1 ; call check_alloc(error, fx, V, 8, "id_Bdif_quad")
  V%id_Bdif_dz_quad = 1 ; call check_alloc(error, fx, V, 8, "id_Bdif_dz_quad")
  V%id_Bdif_idz_quad = 1 ; call check_alloc(error, fx, V, 8, "id_Bdif_idz_quad")
  V%id_Bdif_idV_quad = 1 ; call check_alloc(error, fx, V, 8, "id_Bdif_idV_quad")
  V%id_Bdif_itidal = 1 ; call check_alloc(error, fx, V, 9, "id_Bdif_itidal")
  V%id_Bdif_dz_itidal = 1 ; call check_alloc(error, fx, V, 9, "id_Bdif_dz_itidal")
  V%id_Bdif_idz_itidal = 1 ; call check_alloc(error, fx, V, 9, "id_Bdif_idz_itidal")
  V%id_Bdif_idV_itidal = 1 ; call check_alloc(error, fx, V, 9, "id_Bdif_idV_itidal")
  V%id_Bdif_Froude = 1 ; call check_alloc(error, fx, V, 10, "id_Bdif_Froude")
  V%id_Bdif_dz_Froude = 1 ; call check_alloc(error, fx, V, 10, "id_Bdif_dz_Froude")
  V%id_Bdif_idz_Froude = 1 ; call check_alloc(error, fx, V, 10, "id_Bdif_idz_Froude")
  V%id_Bdif_idV_Froude = 1 ; call check_alloc(error, fx, V, 10, "id_Bdif_idV_Froude")
  V%id_Bdif_slope = 1 ; call check_alloc(error, fx, V, 11, "id_Bdif_slope")
  V%id_Bdif_dz_slope = 1 ; call check_alloc(error, fx, V, 11, "id_Bdif_dz_slope")
  V%id_Bdif_idz_slope = 1 ; call check_alloc(error, fx, V, 11, "id_Bdif_idz_slope")
  V%id_Bdif_idV_slope = 1 ; call check_alloc(error, fx, V, 11, "id_Bdif_idV_slope")
  V%id_Bdif_lowmode = 1 ; call check_alloc(error, fx, V, 12, "id_Bdif_lowmode")
  V%id_Bdif_dz_lowmode = 1 ; call check_alloc(error, fx, V, 12, "id_Bdif_dz_lowmode")
  V%id_Bdif_idz_lowmode = 1 ; call check_alloc(error, fx, V, 12, "id_Bdif_idz_lowmode")
  V%id_Bdif_idV_lowmode = 1 ; call check_alloc(error, fx, V, 12, "id_Bdif_idV_lowmode")
  V%id_Bdif_Niku = 1 ; call check_alloc(error, fx, V, 13, "id_Bdif_Niku")
  V%id_Bdif_dz_Niku = 1 ; call check_alloc(error, fx, V, 13, "id_Bdif_dz_Niku")
  V%id_Bdif_idz_Niku = 1 ; call check_alloc(error, fx, V, 13, "id_Bdif_idz_Niku")
  V%id_Bdif_idV_Niku = 1 ; call check_alloc(error, fx, V, 13, "id_Bdif_idV_Niku")
  V%id_Bdif_itides = 1 ; call check_alloc(error, fx, V, 14, "id_Bdif_itides")
  V%id_Bdif_dz_itides = 1 ; call check_alloc(error, fx, V, 14, "id_Bdif_dz_itides")
  V%id_Bdif_idz_itides = 1 ; call check_alloc(error, fx, V, 14, "id_Bdif_idz_itides")
  V%id_Bdif_idV_itides = 1 ; call check_alloc(error, fx, V, 14, "id_Bdif_idV_itides")
  call test_fixture_end(fx)
end subroutine test_allocation

!> The diagnostic of the column integral of the buoyancy flux due to the double diffusion of salt allocates
!! Kd_ddiff_S, which KdWork_Diagnostics uses for it.  Issue #69 makes this fail.
subroutine test_allocation_idz_ddiff_salt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(vbf_CS) :: V ! The buoyancy flux diagnostic structure

  call test_fixture_init(fx, "kdwork_alloc_69")
  V%id_Bdif_idz_ddiff_salt = 1 ; call check_alloc(error, fx, V, 6, "id_Bdif_idz_ddiff_salt", note=issue_69)
  call test_fixture_end(fx)
end subroutine test_allocation_idz_ddiff_salt

!> Check that the one id that is set in V is the named one, or that none is if the name is blank, then allocate
!! the diffusivities and check that only diffusivity n (or none if n is 0) is allocated, that every allocated
!! diffusivity has the bounds isd:ied, jsd:jed, 1:nz+1 and is filled with zeros, and that all of them are released.
!! V is then left with no ids set.  Each allocated diffusivity is filled with ones before it is released, so that
!! an allocation without a zero fill is likely to be given that memory and seen.
subroutine check_alloc(error, fx, V, n, name, note)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type),    intent(in)    :: fx   !< The model setup
  type(vbf_CS),               intent(inout) :: V    !< The structure, with at most one id set
  integer,                    intent(in)    :: n    !< The index of the diffusivity that should be allocated, or 0
  character(len=*),           intent(in)    :: name !< The name of the id that is set, or blank for none
  character(len=*), optional, intent(in)    :: note !< An addition to the failure message for the allocations
  ! Local variables
  type(vbf_CS) :: unset ! A structure with no ids set and nothing allocated
  real, pointer :: Kd(:,:,:) ! One of the diffusivities [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  character(len=:), allocatable :: request, what ! Descriptions of the case and of what it allocates
  integer :: ids(n_ids) ! The diagnostic ids
  integer :: k, m

  ids = id_list(V)
  if (len_trim(name) == 0) then
    request = "no diagnostic"
    call check(error, count(ids > 0), 0, more="test setup: no id is set for the case with no diagnostic")
  else
    request = name
    m = maxloc(ids, 1)
    call check(error, (count(ids > 0) == 1) .and. (id_name(m) == name), .true., &
               more="test setup: the case for "//name//" sets that id and no other")
  endif
  what = "nothing" ; if (n > 0) what = "only "//trim(kd_name(n))
  if (present(note)) what = what//note

  call Allocate_VBF_CS(fx%G, fx%GV, V)
  call check_int_array(error, assoc_flags(V), onehot(n), more=request//" allocates "//what)
  do k=1,14
    Kd => kd_array(V, k)
    if (.not.associated(Kd)) cycle
    call check_int_array(error, [lbound(Kd), ubound(Kd)], &
                         [fx%G%isd, fx%G%jsd, 1, fx%G%ied, fx%G%jed, fx%GV%ke+1], &
                         more=trim(kd_name(k))//" has the bounds isd:ied, jsd:jed, 1:nz+1 for "//request)
    call check(error, all(Kd(:,:,:) == 0.0), .true., more=trim(kd_name(k))//" starts at zero for "//request)
    Kd(:,:,:) = 1.0
  enddo
  call Deallocate_VBF_CS(V)
  call check_int_array(error, assoc_flags(V), onehot(0), more="everything is released after "//request)
  unset%Kd_add = 0.0
  V = unset
end subroutine check_alloc

!> Return 1 for each diffusivity array that is associated and 0 otherwise, in the order of the fields in vbf_CS.
function assoc_flags(V) result(flags)
  type(vbf_CS), intent(in) :: V !< The buoyancy flux diagnostic structure
  integer :: flags(14) !< 1 for each associated diffusivity array
  integer :: n

  flags(:) = 0
  do n=1,14
    if (associated(kd_array(V, n))) flags(n) = 1
  enddo
end function assoc_flags

!> Return a pointer to diffusivity n of V, in the order of the fields in vbf_CS, with its bounds.
function kd_array(V, n) result(Kd)
  type(vbf_CS), intent(in) :: V !< The buoyancy flux diagnostic structure
  integer,      intent(in) :: n !< The index of the diffusivity
  real, pointer :: Kd(:,:,:) !< Diffusivity n, or null if it is not allocated [H Z T-1 ~> m2 s-1 or kg m-1 s-1]

  select case (n)
    case (1) ; Kd => V%Kd_BBL
    case (2) ; Kd => V%Kd_ePBL
    case (3) ; Kd => V%Kd_KS
    case (4) ; Kd => V%Kd_bkgnd
    case (5) ; Kd => V%Kd_ddiff_T
    case (6) ; Kd => V%Kd_ddiff_S
    case (7) ; Kd => V%Kd_leak
    case (8) ; Kd => V%Kd_quad
    case (9) ; Kd => V%Kd_itidal
    case (10) ; Kd => V%Kd_Froude
    case (11) ; Kd => V%Kd_slope
    case (12) ; Kd => V%Kd_lowmode
    case (13) ; Kd => V%Kd_Niku
    case (14) ; Kd => V%Kd_itides
    case default ; error stop "MOM_diagnose_KdWork_tests: kd_array called with an index outside 1 to 14"
  end select
end function kd_array

!> Return an array of 14 zeros with a one in position n, or no one if n is 0.
function onehot(n) result(flags)
  integer, intent(in) :: n !< The position of the one, or 0
  integer :: flags(14) !< The result

  flags(:) = 0 ; if (n > 0) flags(n) = 1
end function onehot

!> Return every diagnostic id in V: those of the total, salt and temperature fluxes and their integrals, then
!! those of each process in the order of the diffusivities, as named by id_name.
function id_list(V) result(ids)
  type(vbf_CS), intent(in) :: V !< The buoyancy flux diagnostic structure
  integer :: ids(n_ids) !< The diagnostic ids

  ids = [ V%id_Bdif, V%id_Bdif_dz, V%id_Bdif_idz, V%id_Bdif_idV, &
          V%id_Bdif_salt, V%id_Bdif_salt_dz, V%id_Bdif_salt_idz, V%id_Bdif_salt_idV, &
          V%id_Bdif_temp, V%id_Bdif_temp_dz, V%id_Bdif_temp_idz, V%id_Bdif_temp_idV, &
          V%id_Bdif_BBL, V%id_Bdif_dz_BBL, V%id_Bdif_idz_BBL, V%id_Bdif_idV_BBL, &
          V%id_Bdif_ePBL, V%id_Bdif_dz_ePBL, V%id_Bdif_idz_ePBL, V%id_Bdif_idV_ePBL, &
          V%id_Bdif_KS, V%id_Bdif_dz_KS, V%id_Bdif_idz_KS, V%id_Bdif_idV_KS, &
          V%id_Bdif_bkgnd, V%id_Bdif_dz_bkgnd, V%id_Bdif_idz_bkgnd, V%id_Bdif_idV_bkgnd, &
          V%id_Bdif_ddiff_temp, V%id_Bdif_dz_ddiff_temp, V%id_Bdif_idz_ddiff_temp, V%id_Bdif_idV_ddiff_temp, &
          V%id_Bdif_ddiff_salt, V%id_Bdif_dz_ddiff_salt, V%id_Bdif_idz_ddiff_salt, V%id_Bdif_idV_ddiff_salt, &
          V%id_Bdif_leak, V%id_Bdif_dz_leak, V%id_Bdif_idz_leak, V%id_Bdif_idV_leak, &
          V%id_Bdif_quad, V%id_Bdif_dz_quad, V%id_Bdif_idz_quad, V%id_Bdif_idV_quad, &
          V%id_Bdif_itidal, V%id_Bdif_dz_itidal, V%id_Bdif_idz_itidal, V%id_Bdif_idV_itidal, &
          V%id_Bdif_Froude, V%id_Bdif_dz_Froude, V%id_Bdif_idz_Froude, V%id_Bdif_idV_Froude, &
          V%id_Bdif_slope, V%id_Bdif_dz_slope, V%id_Bdif_idz_slope, V%id_Bdif_idV_slope, &
          V%id_Bdif_lowmode, V%id_Bdif_dz_lowmode, V%id_Bdif_idz_lowmode, V%id_Bdif_idV_lowmode, &
          V%id_Bdif_Niku, V%id_Bdif_dz_Niku, V%id_Bdif_idz_Niku, V%id_Bdif_idV_Niku, &
          V%id_Bdif_itides, V%id_Bdif_dz_itides, V%id_Bdif_idz_itides, V%id_Bdif_idV_itides ]
end function id_list

!> Return the name in vbf_CS of id m of id_list
function id_name(m) result(name)
  integer, intent(in) :: m !< The index of the id in id_list
  character(len=:), allocatable :: name !< The name of the id

  if (m <= 12) then
    name = 'id_Bdif'//trim(total_part((m-1)/4 + 1))//trim(integral_part(mod(m-1, 4) + 1))
  else
    name = 'id_Bdif'//trim(integral_part(mod(m-13, 4) + 1))//'_'//trim(process((m-13)/4 + 1))
  endif
end function id_name

end module MOM_diagnose_KdWork_tests
