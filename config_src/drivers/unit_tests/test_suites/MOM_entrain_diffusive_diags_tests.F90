! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the diffusive entrainment, the effective diffusivity (Kd_effective) and the work done
!! by diapycnal diffusion (diff_work).
!!
!! test_diags initializes the module once, with both diagnostics requested, and runs it in seven cases that reach
!! every branch of the posting code (MOM_entrain_diffusive.F90 lines 832-920):
!!   1. no bulk mixed layer, Boussinesq, with T and S: the work from the density difference dRho
!!   2. no bulk mixed layer, Boussinesq, without an equation of state: the work from the target densities
!!   3. no bulk mixed layer, non-Boussinesq, with T and S and the specific volume of the layers (tv%SpV_avg), which
!!      converts the diffusivity to thickness units with the specific volume (lines 268-281)
!!   4. no bulk mixed layer, non-Boussinesq, with T and S: the work from the specific volume difference dSpV
!!   5. and 6. a bulk mixed layer with two mixed and buffer layers, Boussinesq and non-Boussinesq, with T and S
!!   7. as case 5, but with the buffer layer at 1036.3 kg m-3 and layer 3 only 0.01 m thick, so that the buffer layer
!!      entrains layer 3 and kb = 4 (as in test_bulk_thin_layer of the main suite): the work across the top of
!!      layer 3 is then zero, and that across the top of layer 4 is from the density difference with the buffer layer
!! The non-Boussinesq cases also turn off GV%Semi_Boussinesq, so the ratio of the density differences (line 299)
!! comes from the target densities.  The cases with T and S all start from set_up_bulk_state, in which layers 1
!! and 2 are at 1034 and 1034.5 kg m-3, lighter than their targets of 1035 and 1035.5 kg m-3, so without a bulk
!! mixed layer (cases 1, 3 and 4) the correction of the layer densities (lines 703-830) is active as well; for
!! example ea(2) is about 0.009 m in case 1 against 0.090 m in case 2.
!!
!! Each run is repeated with the diagnostics turned off, which must give bitwise identical entrainment, so the
!! diagnostics only observe the results.  Each case posts at its own time, one output interval of the diag_table
!! after the last, so the diagnostic file has one record for each case, and the posted values are read back and
!! compared with values computed here from the entrainment of the run:
!!  - diff_work(K) = 0.5 g / dt dRho (ea(k) (h(k) + ea(k)) + eb(k-1) (h(k-1) + eb(k-1))), with dRho the difference
!!    of the target densities without an equation of state, the difference of the densities of the layers in the
!!    Boussinesq form, and -Rho0^2 times the difference of the specific volumes, from the derivatives at the mean
!!    temperature and salinity, in the non-Boussinesq form.  With a bulk mixed layer, the difference at the top of
!!    layer kb is taken from the deepest buffer layer, and the work at the tops of the interior layers above kb is 0.
!!  - Kd_effective = MAX(dtKd, Kd_here) / dt, which is the input diffusivity in every layer (see below).  With the
!!    specific volume of case 3 it is the input diffusivity times rho(k) / Rho0, as dtKd is converted to thickness
!!    units with the specific volume of the layer, and back to m2 s-1 with GV%H_to_m, which uses Rho0.
!! The two forms of the work with T and S, from dRho with GV%H_to_Z**2 and from dSpV with GV%H_to_RZ**2, are also
!! compared with each other in cases 1 and 4 and in cases 5 and 6, which have the same entrainment up to roundoff.
!! They differ by the factor (Rho0 / rho)^2, which is at most 0.35% here.
!!
!! Kd_effective is the input diffusivity in these cases whether or not Kd_here has the factor of 2 that it seems
!! to lack (#241).  In an interior layer k > kb, the flux F = eb(k) is updated (lines 560-567) to the root of
!! (F / I2p2dsp1_ds - fm)^2 = fm^2 + grats dtKd, with fm = F(k-1) - h(k) + r(k+1) F(k+1) and r = dsp1_ds(k).  As
!! hnew = h(k) + (ea(k) - eb(k-1)) + (eb(k) - ea(k+1)) = (1 + r) F - fm and 1 / I2p2dsp1_ds = 2 (1 + r), this is
!! 2 F hnew = I2p2dsp1_ds grats dtKd, and I2p2dsp1_ds grats = (0.5 / (1 + r)) 2 (1 + r) (1 + 1/r) = 1 + 1/r, so a
!! converged flux has F hnew = dtKd (1 + 1/r) / 2.  Kd_here = F hnew / (I2p2dsp1_ds grats) (line 836) is then
!! exactly dtKd / 2, and the MAX at line 840 always gives dtKd, while the inversion of the relation, which gives
!! dtKd back, is 2 F hnew / (I2p2dsp1_ds grats).  With the factor of 2, Kd_here is still at most dtKd here, to within
!! the convergence tolerance, which is far below the single precision of the file: the fluxes here converge and are
!! not limited, and the density correction of layer 2 in cases 1, 3 and 4 leaves the thickness of layer 2 unchanged
!! (as r = 1) and makes that of layer 3 smaller.  test_kd_effective, run by test_MOM_entrain_diffusive_diags_kdeff,
!! has a correction that makes a layer thicker, which the factor of 2 would show.  Layer kb of a bulk mixed layer
!! (layer 3 in cases 5 and 6) is different: its flux comes from determine_Ea_kb, with F hnew = dtKd dS_Lay / dS_kbp1
!! and dS_Lay = (dS_kb + dS_kbp1) / 2 from the actual density differences above and below the layer, so the
!! inversion there, 2 F hnew / (1 + dS_kb / dS_kbp1), is dtKd as well.  Line 836 uses 1 + 1/r = 2 there instead of
!! 1 + dS_kb / dS_kbp1, which is about 4 in cases 5 and 6, so it gives 0.997 dtKd without the factor of 2 and twice
!! that with it: the factor of 2 belongs to the layers below kb only.
module MOM_entrain_diffusive_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : read_var, post_secs
use MOM_entrain_diffusive, only : entrain_diffusive_CS
use MOM_entrain_diffusive_tests, only : ed_state, set_up_state, clean_up_state, init_ed, run_ed, new_thickness
use MOM_entrain_diffusive_tests, only : Kd_mks_ref, dt_s, base_lines, set_bulk, restore_bulk, set_up_bulk_state
use MOM_entrain_diffusive_tests, only : set_layer_density
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real
use MOM_time_manager, only : set_time
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_kdeff_tests

integer, parameter :: ncase = 7 !< The number of cases of test_diags
logical, parameter :: case_bulk(ncase) = [.false., .false., .false., .false., .true., .true., .true.] !< True for
                                                 !! the cases with a bulk mixed layer
logical, parameter :: case_bous(ncase) = [.true., .true., .false., .false., .true., .false., .true.] !< True for
                                                 !! the Boussinesq cases
logical, parameter :: case_tv(ncase) = [.true., .false., .true., .true., .true., .true., .true.] !< True for the
                                                 !! cases with temperature, salinity and an equation of state
logical, parameter :: case_spv(ncase) = [.false., .false., .true., .false., .false., .false., .false.] !< True for
                                                 !! the cases with the specific volume of the layers
logical, parameter :: case_thin(ncase) = [.false., .false., .false., .false., .false., .false., .true.] !< True for
                                                 !! the case in which the buffer layer entrains a thin layer 3
integer, parameter :: day_secs = 86400 !< The output interval of the diag_table [s]
real, parameter :: posted_rtol = 1.0e-6 !< The tolerance of the values in the file, which are written in single
                                        !! precision, relative to the expected values [nondim]
real, parameter :: form_rtol = 1.0e-2 !< The tolerance of the comparison of the dRho and dSpV forms of the work,
                                      !! which differ by (Rho0 / rho)^2, at most 0.35% here [nondim]
real, parameter :: rho_T0_S0 = 1037.0 !< RHO_T0_S0 of the linear equation of state of base_lines [kg m-3]
real, parameter :: drho_dT = -0.2 !< DRHO_DT of the linear equation of state of base_lines [kg m-3 degC-1]
real, parameter :: drho_dS = 0.8  !< DRHO_DS of the linear equation of state of base_lines [kg m-3 ppt-1]

contains

!> Collect the test of the diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("entrainment diagnostics are posted with the expected values and do not change the "//&
                         "entrainment", test_diags) ]
end subroutine collect_tests

!> Collect the test of the effective diffusivity of a layer that is made thicker by the density correction, which
!! fails until #241 is fixed
subroutine collect_kdeff_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("the effective diffusivity shows the larger diffusivity of a layer that the density "//&
                         "correction makes thicker", test_kd_effective) ]
end subroutine collect_kdeff_tests

!> Run the entrainment with the diagnostics for every case, compare with the run without them, and compare the
!! posted values with the values expected from the entrainment
subroutine test_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: ea_on(:,:,:), eb_on(:,:,:) ! The entrainment with the diagnostics [H ~> m or kg m-2]
  real, allocatable :: Kd_want(:,:,:,:) ! The expected effective diffusivity of each case [m2 s-1]
  real, allocatable :: work_want(:,:,:,:) ! The expected work of each case [W m-2]
  real, allocatable :: vals(:) ! Values read from the file [various]
  real :: Rho0_mks ! The Boussinesq reference density [kg m-3]
  real :: form_diff ! The largest relative difference between the two forms of the work [nondim]
  logical :: bous_save, semi_save ! The saved values of the Boussinesq and semi-Boussinesq flags
  integer :: nkml_s, nkmb_s ! The saved numbers of mixed layers
  integer :: id_Kd_save, id_work_save ! The diagnostic ids
  integer :: n ! A case index
  integer :: i, j, k, is, ie, js, je, nz, nKd, nwork, nread, ncid, ierr
  character(len=60) :: label ! A description of the case

  call test_fixture_init(fx, "ed_diags", base_lines)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  Rho0_mks = fx%GV%Rho0 * fx%US%R_to_kg_m3
  ! The module is initialized as with a bulk mixed layer, to register the diagnostics once.  The runs without a bulk
  ! mixed layer switch it off in the control structure.
  call set_bulk(fx, 1, 2, nkml_s, nkmb_s)
  call init_ed(fx, CS)
  call check(error, CS%id_Kd > 0, .true., more="the effective diffusivity diagnostic is registered")
  call check(error, CS%id_diff_work > 0, .true., more="the diffusive work diagnostic is registered")
  id_Kd_save = CS%id_Kd ; id_work_save = CS%id_diff_work
  bous_save = fx%GV%Boussinesq ; semi_save = fx%GV%Semi_Boussinesq
  call check(error, bous_save .and. semi_save, .true., more="the shared grid is Boussinesq")
  call set_up_bulk_state(fx, st, Kd_mks_ref, 2)
  allocate(ea_on, mold=st%ea) ; allocate(eb_on, mold=st%eb)
  allocate(Kd_want(is:ie,js:je,nz,ncase), work_want(is:ie,js:je,nz+1,ncase), source=0.0)

  do n=1,ncase
    CS%bulkmixedlayer = case_bulk(n)
    fx%GV%nk_rho_varies = merge(2, 0, case_bulk(n))
    fx%GV%Boussinesq = case_bous(n) ; fx%GV%Semi_Boussinesq = case_bous(n)
    write(label, '("case ",i1,": bulk ",l1,", Boussinesq ",l1,", T and S ",l1,", SpV ",l1,", thin ",l1)') &
        n, case_bulk(n), case_bous(n), case_tv(n), case_spv(n), case_thin(n)
    if (case_thin(n)) then
      call set_layer_density(fx, st, 2, 1036.3)
      st%h(:,:,3) = 0.01 * fx%GV%m_to_H
    endif
    if (case_spv(n)) then
      ! The specific volume of each layer is that of its density in the equation of state.
      allocate(st%tv%SpV_avg(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz), source=0.0)
      do k=1,nz ; do j=js,je ; do i=is,ie
        st%tv%SpV_avg(i,j,k) = 1.0 / (rho_mks(fx, st, i, j, k) * fx%US%kg_m3_to_R)
      enddo ; enddo ; enddo
    endif
    CS%id_Kd = id_Kd_save ; CS%id_diff_work = id_work_save
    call enable_averaging(dt_s*fx%US%s_to_T, set_time(post_secs + (n-1)*day_secs), fx%diag)
    call run_ed(fx, st, CS, case_tv(n))
    call disable_averaging(fx%diag)
    ea_on(:,:,:) = st%ea(:,:,:) ; eb_on(:,:,:) = st%eb(:,:,:)
    CS%id_Kd = -1 ; CS%id_diff_work = -1
    call run_ed(fx, st, CS, case_tv(n))
    call check_real(error, sum(abs(st%ea - ea_on)), 0.0, thr=0.0, &
                    more=trim(label)//": ea does not depend on the diagnostics")
    call check_real(error, sum(abs(st%eb - eb_on)), 0.0, thr=0.0, &
                    more=trim(label)//": eb does not depend on the diagnostics")
    call check(error, sum(abs(ea_on)) > 0.0, .true., more=trim(label)//": the entrainment is not zero")
    if (case_bulk(n)) call check(error, all(st%kb(is:ie,js:je) == merge(4, 3, case_thin(n))), .true., &
                                 more=trim(label)//": the top interior layer is layer 3, or 4 if layer 3 is thin")

    ! The expected values, from the entrainment of the run
    do k=1,nz ; do j=js,je ; do i=is,ie
      Kd_want(i,j,k,n) = Kd_mks_ref
      if (case_spv(n)) Kd_want(i,j,k,n) = Kd_mks_ref * (rho_mks(fx, st, i, j, k) / Rho0_mks)
    enddo ; enddo ; enddo
    call expected_work(fx, st, case_tv(n), case_bous(n), fx%GV%nk_rho_varies, work_want(:,:,:,n))
    if (case_spv(n)) deallocate(st%tv%SpV_avg)
  enddo

  fx%GV%Boussinesq = bous_save ; fx%GV%Semi_Boussinesq = semi_save
  call restore_bulk(fx, nkml_s, nkmb_s)

  ! Close the diagnostics, which writes the output, and read the posted values back, one record for each case.
  call diag_mediator_end(set_time(post_secs + (ncase-1)*day_secs), fx%diag, end_diag_manager=.true.)
  nKd = (ie-is+1) * (je-js+1) * nz ; nwork = (ie-is+1) * (je-js+1) * (nz+1)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call read_var(ncid, "time", vals, nread)
    call check(error, nread, ncase, more="the number of records in the file")
    if (nread == ncase) call check(error, all(vals(2:ncase) > vals(1:ncase-1)), .true., &
                                   more="the records are in the order of the cases")
    call read_var(ncid, "Kd_effective", vals, nread)
    call check(error, nread, ncase*nKd, more="the number of values of Kd_effective in the file")
    if (nread == ncase*nKd) then
      do n=1,ncase
        write(label, '("case ",i1)') n
        call check_record(error, vals((n-1)*nKd+1:n*nKd), pack(Kd_want(:,:,:,n), .true.), &
                          "Kd_effective, "//trim(label))
      enddo
    endif
    call read_var(ncid, "diff_work", vals, nread)
    call check(error, nread, ncase*nwork, more="the number of values of diff_work in the file")
    if (nread == ncase*nwork) then
      do n=1,ncase
        write(label, '("case ",i1)') n
        call check(error, any(abs(work_want(:,:,2:nz,n)) > 0.0), .true., &
                   more="the expected work is not zero, "//trim(label))
        call check_record(error, vals((n-1)*nwork+1:n*nwork), pack(work_want(:,:,:,n), .true.), &
                          "diff_work, "//trim(label))
      enddo
      ! The posted dSpV forms of the work (cases 4 and 6) are compared with the posted dRho forms (cases 1 and 5).
      form_diff = max(max_rel_diff(vals(3*nwork+1:4*nwork), vals(1:nwork)), &
                      max_rel_diff(vals(5*nwork+1:6*nwork), vals(4*nwork+1:5*nwork)))
      call check(error, form_diff < form_rtol, .true., &
                 more="the posted dRho and dSpV forms of the work agree to within 1% (cases 1 and 4, 5 and 6)")
      call check(error, form_diff > 1.0e-4, .true., &
                 more="the posted dRho and dSpV forms of the work differ by the factor (Rho0 / rho)^2")
    endif
    ierr = nf90_close(ncid)
  endif

  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_diags

!> Without a bulk mixed layer, layers at their target densities, except layer 3, which is 0.25 kg m-3 lighter than
!! its target.  The density correction then raises eb(3) and lowers ea(3) by the same amount F_cor (lines 824-825), so
!! that the thickness of layer 2 after the entrainment is F_cor larger than with the converged flux alone, while its
!! flux F(2) = eb(2) is not corrected (ea(2) = r eb(2)).  The applied diffusivity of layer 2 times the time step,
!! 2 F hnew / (1 + 1/r), which is the dtKd that the flux relation gives for this F and hnew (see the module
!! documentation), is then larger than dtKd, by about F_cor / hnew = 0.4%.  Kd_effective, the larger of the input
!! and the applied diffusivity, should show it, but Kd_here at line 836 lacks a factor of 2, so it only shows
!! applied diffusivities that are more than twice the input (#241).
subroutine test_kd_effective(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(entrain_diffusive_CS) :: CS ! The control structure
  type(ed_state), target :: st ! The state
  real, allocatable :: Kd_want(:,:,:) ! The expected effective diffusivity [m2 s-1]
  real, allocatable :: vals(:) ! Values read from the file [m2 s-1]
  real :: dsp1_ds ! The ratio of the density differences across the interfaces below and above layer 2 [nondim]
  real :: Kd_applied ! The diffusivity applied in layer 2 [m2 s-1]
  real :: Kd_ratio ! The smallest ratio of the applied to the input diffusivity in layer 2 [nondim]
  integer :: i, j, is, ie, js, je, nz, nread, ncid, ierr

  call test_fixture_init(fx, "ed_kdeff", base_lines)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  call init_ed(fx, CS)
  call check(error, CS%id_Kd > 0, .true., more="the effective diffusivity diagnostic is registered")
  call set_up_state(fx, st, Kd_mks_ref)
  call set_layer_density(fx, st, 3, fx%GV%Rlay(3)*fx%US%R_to_kg_m3 - 0.25)
  call enable_averaging(dt_s*fx%US%s_to_T, set_time(post_secs), fx%diag)
  call run_ed(fx, st, CS, use_tv=.true.)
  call disable_averaging(fx%diag)

  ! The expected diffusivity is the input diffusivity, except in layer 2.
  allocate(Kd_want(is:ie,js:je,nz), source=Kd_mks_ref)
  dsp1_ds = (fx%GV%Rlay(3) - fx%GV%Rlay(2)) / (fx%GV%Rlay(2) - fx%GV%Rlay(1))
  Kd_ratio = huge(Kd_ratio)
  do j=js,je ; do i=is,ie
    call check_real(error, st%ea(i,j,2), dsp1_ds * st%eb(i,j,2), rel=.true., thr=1.0e-12, &
                    more="ea(2) = r eb(2), so the flux of layer 2 is not corrected")
    Kd_applied = (2.0 * st%eb(i,j,2) * new_thickness(st, i, j, 2, nz)) * fx%GV%H_to_m**2 / &
                 ((1.0 + 1.0/dsp1_ds) * dt_s)
    Kd_want(i,j,2) = max(Kd_mks_ref, Kd_applied)
    Kd_ratio = min(Kd_ratio, Kd_applied / Kd_mks_ref)
  enddo ; enddo
  call check(error, (Kd_ratio > 1.001) .and. (Kd_ratio < 2.0), .true., &
             more="the applied diffusivity of layer 2 is between 1.001 and 2 times the input diffusivity")

  call diag_mediator_end(set_time(post_secs), fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call read_var(ncid, "Kd_effective", vals, nread)
    call check(error, nread, size(Kd_want), more="the number of values of Kd_effective in the file")
    if (nread == size(Kd_want)) &
      call check_record(error, vals, pack(Kd_want, .true.), "Kd_effective, the larger of the input and the "//&
                        "applied diffusivity, (#241)")
    ierr = nf90_close(ncid)
  endif

  call clean_up_state(st)
  call test_fixture_end(fx)
end subroutine test_kd_effective

!> The density of layer k in column (i,j) from the linear equation of state of base_lines [kg m-3]
real function rho_mks(fx, st, i, j, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  type(ed_state),          intent(in) :: st !< The state
  integer,                 intent(in) :: i  !< The i-index of the column
  integer,                 intent(in) :: j  !< The j-index of the column
  integer,                 intent(in) :: k  !< The layer

  rho_mks = rho_T0_S0 + (drho_dT * (st%tv%T(i,j,k) * fx%US%C_to_degC) + drho_dS * (st%tv%S(i,j,k) * fx%US%S_to_ppt))
end function rho_mks

!> The work done by diapycnal diffusion across each interface that the posting code should give, from the
!! entrainment of the run, as described in the module documentation [W m-2]
subroutine expected_work(fx, st, use_tv, bous, kmb, work)
  type(test_fixture_type), intent(in)  :: fx     !< The model setup
  type(ed_state),          intent(in)  :: st     !< The state, after the entrainment
  logical,                 intent(in)  :: use_tv !< If true, the run had temperature, salinity and an equation of state
  logical,                 intent(in)  :: bous   !< If true, the run was Boussinesq
  integer,                 intent(in)  :: kmb    !< The number of mixed and buffer layers
  real, dimension(fx%G%isc:,fx%G%jsc:,:), intent(out) :: work !< The expected work at each interface [W m-2]
  ! Local variables
  real :: g_mks    ! The gravitational acceleration [m s-2]
  real :: Rho0_mks ! The Boussinesq reference density [kg m-3]
  real :: drho     ! The density difference across the interface, or its equivalent [kg m-3]
  real :: rho_mean ! The density at the mean temperature and salinity of the two layers [kg m-3]
  real :: ea_m, eb_m, h_k, h_km1 ! ea(k), eb(k-1), h(k) and h(k-1) [m]
  integer :: i, j, k, ka, nz

  nz = fx%GV%ke
  g_mks = fx%GV%g_Earth_Z_T2 * fx%US%Z_to_m * fx%US%s_to_T**2
  Rho0_mks = fx%GV%Rho0 * fx%US%R_to_kg_m3
  work(:,:,:) = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec ; do k=2,nz
    ! The layer above the interface, which is the deepest buffer layer at the top of layer kb.
    ka = k-1
    if (use_tv .and. (k == st%kb(i,j))) ka = kmb
    if (.not.use_tv) then
      drho = (fx%GV%Rlay(k) - fx%GV%Rlay(k-1)) * fx%US%R_to_kg_m3
    elseif ((k > kmb) .and. (k < st%kb(i,j))) then
      drho = 0.0
    elseif (bous) then
      drho = rho_mks(fx, st, i, j, k) - rho_mks(fx, st, i, j, ka)
    else
      ! With a linear equation of state, the density at the mean temperature and salinity is the mean density, and
      ! -Rho0^2 dSpV = Rho0^2 (rho(k) - rho(ka)) / rho_mean^2.
      rho_mean = 0.5 * (rho_mks(fx, st, i, j, k) + rho_mks(fx, st, i, j, ka))
      drho = (Rho0_mks / rho_mean)**2 * (rho_mks(fx, st, i, j, k) - rho_mks(fx, st, i, j, ka))
    endif
    ea_m = st%ea(i,j,k) * fx%GV%H_to_m ; eb_m = st%eb(i,j,k-1) * fx%GV%H_to_m
    h_k = st%h(i,j,k) * fx%GV%H_to_m ; h_km1 = st%h(i,j,k-1) * fx%GV%H_to_m
    work(i,j,k) = (0.5 * g_mks / dt_s) * drho * ((ea_m * (h_k + ea_m)) + (eb_m * (h_km1 + eb_m)))
  enddo ; enddo ; enddo
end subroutine expected_work

!> The largest difference between two sets of values relative to the second, over the points where the second is
!! not zero [nondim]
real function max_rel_diff(a, b)
  real, dimension(:), intent(in) :: a !< A set of values [A]
  real, dimension(:), intent(in) :: b !< The reference values [A]
  integer :: m ! The index of a value

  max_rel_diff = 0.0
  do m=1,size(b) ; if (b(m) /= 0.0) then
    max_rel_diff = max(max_rel_diff, abs(a(m) - b(m)) / abs(b(m)))
  endif ; enddo
end function max_rel_diff

!> Check that the values of one record of a diagnostic in the file, which has single precision, are within a
!! relative tolerance of posted_rtol of the expected values at every point
subroutine check_record(error, vals, want, name)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real,             intent(in) :: vals(:) !< The values in the file [a]
  real,             intent(in) :: want(:) !< The expected values in the order of the file [a]
  character(len=*), intent(in) :: name    !< The name of the diagnostic and the case
  ! Local variables
  character(len=80) :: first ! The values at the first point that differs
  integer :: m ! The index of the first value that differs

  first = ""
  do m=1,size(want) ; if (abs(vals(m) - want(m)) > posted_rtol*abs(want(m))) then
    write(first, '(a,i4,a,es14.7,a,es14.7,a)') " (first: point ", m, ", ", vals(m), " in the file, expected ", &
                                             want(m), ")"
    exit
  endif ; enddo
  call check(error, count(abs(vals - want) > posted_rtol*abs(want)), 0, &
             more="the number of values of "//trim(name)//" that differ from the expected values"//trim(first))
end subroutine check_record

end module MOM_entrain_diffusive_diags_tests
