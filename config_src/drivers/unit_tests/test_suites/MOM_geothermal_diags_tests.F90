! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diagnostics of the geothermal heating.
!!
!! The drivers that run these tests request every diagnostic that geothermal_init registers (the static heat flux,
!! the buoyancy flux and the tendencies of heat, temperature and thickness).  They are posted when averaging is
!! enabled, which the tests do.  FMS stops a program that registers a requested diagnostic twice, so each driver has
!! a single test.  The diagnostic manager is closed at the end of a test, which writes the posted values to the file
!! unit_test_diags.nc, and these are read back and compared with the values that follow from the model state before
!! and after the heating.  The diag_table that the test fixture writes asks for instantaneous values, so the file
!! holds the values of the last post of each diagnostic.
!!
!! The column has layers 3 to 5 at their target densities as isopycnal layers below two layers of variable density.
!! The heat flux is 100 W m-2 over the bottom 30 m, and GEOTHERMAL_DRHO_DT_INPLACE = -0.5 kg m-3 degC-1, so that the
!! entraining heating warms the layers in place by 60% of the heat (with the linear equation of state, dRho_dT is
!! -0.2 kg m-3 degC-1) and uses the rest to move water up, from layer 5 into layer 4 and from layer 4 into layer 3.
!! The heat, temperature and thickness tendencies then all have nonzero values in several layers.
module MOM_geothermal_diags_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : read_var, post_secs
use MOM_EOS, only : EOS_type, EOS_init
use MOM_geothermal, only : geothermal_CS, geothermal_init, geothermal_end
use MOM_geothermal, only : geothermal_in_place, geothermal_entraining
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real
use MOM_time_manager, only : time_type, set_time
use MOM_variables, only : thermo_var_ptrs
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_heat_tendency_tests

real, parameter :: dt_s = 1800.0     !< The time step used for the test [s]
real, parameter :: Cp_mks = 3992.0   !< The heat capacity used for the tests [J kg-1 degC-1]
real, parameter :: Q_mks = 100.0     !< The geothermal heat flux used for the tests [W m-2]
real, parameter :: posted_rtol = 1.0e-6 !< The tolerance of the values in the file, which are written in single
                                     !! precision, relative to the largest expected value of a field [nondim]
character(len=60), parameter :: params_lines(7) = [ character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
    'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8', 'GEOTHERMAL_SCALE = 100.0', &
    'GEOTHERMAL_THICKNESS = 30.0', 'GEOTHERMAL_DRHO_DT_INPLACE = -0.5'] !< The parameters of the linear equation of
                                     !! state and the heating

!> The model state that the routines work on
type :: geo_diag_state
  real, allocatable :: h(:,:,:)    !< Layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: ea(:,:,:)   !< Entrainment from above [H ~> m or kg m-2]
  real, allocatable :: eb(:,:,:)   !< Entrainment from below [H ~> m or kg m-2]
  real, allocatable :: T0(:,:,:)   !< The initial temperatures [C ~> degC]
  real, allocatable :: h0(:,:,:)   !< The initial thicknesses [H ~> m or kg m-2]
  real, allocatable :: BFlx(:,:)   !< The buoyancy flux [Z2 T-3 ~> m2 s-3]
  type(thermo_var_ptrs) :: tv      !< The thermodynamic state
  type(EOS_type) :: EOS            !< The equation of state
  type(shared_grid_copy) :: gcopy  !< The copy of the shared grids that is restored at the end
end type geo_diag_state

contains

!> Collect the test of the geothermal diagnostics
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("geothermal diagnostics", test_geothermal_diags) ]
end subroutine collect_tests

!> Collect the test of the heat tendency of the entraining heating, which fails until #265 is
!! fixed
subroutine collect_heat_tendency_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("the heat tendency of the entraining heating", test_entraining_heat_tendency) ]
end subroutine collect_heat_tendency_tests

!> Initialize the heating and set up the state, with layers 3 to 5 at densities of 1025, 1026 and 1027 kg m-3, which
!! are their target densities, below two layers of variable density.
subroutine set_up(fx, CS, st)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(geothermal_CS),             intent(inout) :: CS !< The control structure
  type(geo_diag_state),    target, intent(inout) :: st !< The state, which is allocated here
  ! Local variables
  integer :: k, isd, ied, jsd, jed

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  call geothermal_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS, .false.)
  call EOS_init(fx%PF, st%EOS, fx%US)
  allocate(st%h(isd:ied,jsd:jed,5), source=20.0*fx%GV%m_to_H)
  allocate(st%ea(isd:ied,jsd:jed,5), source=0.0)
  allocate(st%eb(isd:ied,jsd:jed,5), source=0.0)
  allocate(st%tv%T(isd:ied,jsd:jed,5), source=0.0)
  allocate(st%tv%S(isd:ied,jsd:jed,5), source=35.0*fx%US%ppt_to_S)
  allocate(st%tv%internal_heat(isd:ied,jsd:jed), source=0.0)
  allocate(st%BFlx(isd:ied,jsd:jed), source=0.0)
  call save_shared_grid(fx, st%gcopy)
  fx%GV%nk_rho_varies = 2
  do k=1,5
    st%tv%T(:,:,k) = ((1028.0 - (1022.0 + real(k))) / 0.2) * fx%US%degC_to_C
    fx%GV%Rlay(k) = (1022.0 + real(k)) * fx%US%kg_m3_to_R
  enddo
  st%tv%eqn_of_state => st%EOS
  st%tv%C_p = Cp_mks * fx%US%J_kg_to_Q * fx%US%C_to_degC
  st%tv%P_Ref = 0.0
  st%T0 = st%tv%T ; st%h0 = st%h
end subroutine set_up

!> Put the state back to its initial values
subroutine reset(st)
  type(geo_diag_state), intent(inout) :: st !< The state

  st%tv%T(:,:,:) = st%T0(:,:,:) ; st%h(:,:,:) = st%h0(:,:,:)
  st%tv%internal_heat(:,:) = 0.0 ; st%ea(:,:,:) = 0.0 ; st%eb(:,:,:) = 0.0 ; st%BFlx(:,:) = 0.0
end subroutine reset

!> Release the state and the heating, and restore the shared grids
subroutine clean_up(fx, CS, st)
  type(test_fixture_type), intent(inout) :: fx !< The model setup
  type(geothermal_CS),     intent(inout) :: CS !< The control structure
  type(geo_diag_state),    intent(inout) :: st !< The state

  call restore_shared_grid(fx, st%gcopy)
  deallocate(st%tv%T, st%tv%S, st%tv%internal_heat)
  call geothermal_end(CS)
end subroutine clean_up

!> Check that the heat recorded in internal_heat at every point of the computational domain is the heat flux times
!! the time step over the heat capacity, which is independent of the reference density
subroutine check_internal_heat(error, fx, Q, note)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: Q(fx%G%isd:,fx%G%jsd:) !< The internal heat [C R Z ~> degC kg m-2]
  character(len=*),        intent(in) :: note !< A description of the heating for failure messages

  call check(error, count(abs(Q(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec) * &
                                  (fx%US%C_to_degC * fx%US%R_to_kg_m3 * fx%US%Z_to_m) - Q_mks*dt_s/Cp_mks) > &
                              1.0e-9 * Q_mks*dt_s/Cp_mks), 0, &
             more="the heat applied "//note//" at every point is Q dt / Cp [kg degC m-2]")
end subroutine check_internal_heat

!> Check that the values of a diagnostic of the computational domain in the file, which has single precision, are
!! within posted_rtol of the largest of the expected values at every point, and return the values that were read
subroutine check_posted(error, ncid, name, want, vals)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,                    intent(in)  :: ncid    !< The netCDF file
  character(len=*),           intent(in)  :: name    !< The name of the diagnostic
  real,                       intent(in)  :: want(:) !< The expected values in the order of the file [a]
  real, allocatable,          intent(out) :: vals(:) !< The values in the file [a]
  ! Local variables
  integer :: n ! The number of values in the file

  call read_var(ncid, name, vals, n)
  call check(error, n, size(want), more="the number of values of "//trim(name)//" in the file")
  if (n /= size(want)) then
    if (allocated(vals)) deallocate(vals)
    allocate(vals(size(want)), source=0.0)
    return
  endif
  call check(error, maxval(abs(want)) > 0.0, more="the expected values of "//trim(name)//" are not all zero")
  call check(error, count(abs(vals - want) > posted_rtol*maxval(abs(want))), 0, &
             more="the number of values of "//trim(name)//" in the file that differ from the expected values")
end subroutine check_posted

!> The column sums of the values of a 3-d field of the computational domain in the order of the file
function column_sums(vals, ncol, nz)
  real,    intent(in) :: vals(:) !< The values in the order of the file [a]
  integer, intent(in) :: ncol    !< The number of columns
  integer, intent(in) :: nz      !< The number of layers
  real :: column_sums(ncol)      !< The sums over the layers of each column [a]

  column_sums(:) = sum(reshape(vals, [ncol, nz]), dim=2)
end function column_sums

!> The diagnostics are registered, posting them does not change the heating in place or the entraining heating, and
!! the posted values are those that follow from the state before and after the heating.  The diagnostics that both
!! forms of the heating post are posted last by one form of the heating, so that the file holds the buoyancy flux
!! and the heat tendency of the heating in place, and the temperature and thickness tendencies of the entraining
!! heating.  The heat tendency of the entraining heating is checked by test_entraining_heat_tendency, which fails
!! (#265).
!!
!! internal_heat_temp_tendency is registered with v_extensive=.true., although a temperature tendency is intensive
!! and the other temperature tendencies are not registered that way.  This only matters for output on a remapped
!! vertical coordinate, which the test fixture does not offer, so it is not checked here.
subroutine test_geothermal_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(geothermal_CS) :: CS ! The control structure
  type(geo_diag_state), target :: st ! The state
  real, allocatable :: T_on(:,:,:), h_on(:,:,:), Q_on(:,:), B_on(:,:) ! The temperatures [C ~> degC], thicknesses
                         ! [H ~> m or kg m-2], internal heat [C R Z ~> degC kg m-2] and buoyancy flux
                         ! [Z2 T-3 ~> m2 s-3] of the heating in place with the diagnostics
  real, allocatable :: T_e_on(:,:,:), h_e_on(:,:,:), Q_e_on(:,:) ! The same for the entraining heating
  real, allocatable :: want(:,:,:) ! Expected values of a diagnostic, in MKS units [various]
  real, allocatable :: vals(:) ! Values read from the file, in MKS units [various]
  real :: B_mks ! The expected buoyancy flux [m2 s-3]
  type(time_type) :: t_post ! The time at the end of the averaging interval
  integer :: ids(4) ! The ids of the diagnostics
  integer :: is, ie, js, je, ncol, ncid, ierr

  call test_fixture_init(fx, "geo_diags", params_lines)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; ncol = (ie-is+1)*(je-js+1)
  call set_up(fx, CS, st)
  call check(error, CS%id_geothermal_buoyancy_flux > 0, more="the buoyancy flux is registered")
  call check(error, CS%id_internal_heat_heat_tendency > 0, more="the heat tendency is registered")
  call check(error, CS%id_internal_heat_temp_tendency > 0, more="the temperature tendency is registered")
  call check(error, CS%id_internal_heat_h_tendency > 0, more="the thickness tendency is registered")
  ids = [ CS%id_geothermal_buoyancy_flux, CS%id_internal_heat_heat_tendency, CS%id_internal_heat_temp_tendency, &
          CS%id_internal_heat_h_tendency ]

  t_post = set_time(post_secs)
  call enable_averaging(dt_s, t_post, fx%diag)
  ! The entraining heating with every diagnostic, whose heat and temperature tendencies are posted again below
  call geothermal_entraining(st%h, st%tv, dt_s*fx%US%s_to_T, st%ea, st%eb, fx%G, fx%GV, fx%US, CS)
  T_e_on = st%tv%T ; h_e_on = st%h ; Q_e_on = st%tv%internal_heat
  ! The heating in place, whose buoyancy flux and heat tendency stay in the file
  call reset(st)
  call geothermal_in_place(st%h, st%tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, CS, st%BFlx)
  T_on = st%tv%T ; h_on = st%h ; Q_on = st%tv%internal_heat ; B_on = st%BFlx
  ! The entraining heating without the heat tendency, whose temperature and thickness tendencies stay in the file
  call reset(st)
  CS%id_internal_heat_heat_tendency = -1
  call geothermal_entraining(st%h, st%tv, dt_s*fx%US%s_to_T, st%ea, st%eb, fx%G, fx%GV, fx%US, CS)
  call check_real(error, sum(abs(st%tv%T - T_e_on)) + sum(abs(st%h - h_e_on)), 0.0, thr=0.0, &
                  more="the entraining heating does not depend on the heat tendency diagnostic")

  ! Repeat with the diagnostics turned off
  CS%id_geothermal_buoyancy_flux = -1 ; CS%id_internal_heat_heat_tendency = -1
  CS%id_internal_heat_temp_tendency = -1 ; CS%id_internal_heat_h_tendency = -1
  call reset(st)
  call geothermal_in_place(st%h, st%tv, dt_s*fx%US%s_to_T, fx%G, fx%GV, fx%US, CS, st%BFlx)
  call check_real(error, sum(abs(st%tv%T - T_on)), 0.0, thr=0.0, &
                  more="in place temperatures do not depend on the diagnostics")
  call check_real(error, sum(abs(st%h - h_on)), 0.0, thr=0.0, &
                  more="in place thicknesses do not depend on the diagnostics")
  call check_real(error, sum(abs(st%tv%internal_heat - Q_on)), 0.0, thr=0.0, &
                  more="in place internal heat does not depend on the diagnostics")
  call check_real(error, sum(abs(st%BFlx - B_on)), 0.0, thr=0.0, &
                  more="buoyancy flux does not depend on the diagnostics")
  call reset(st)
  call geothermal_entraining(st%h, st%tv, dt_s*fx%US%s_to_T, st%ea, st%eb, fx%G, fx%GV, fx%US, CS)
  call check_real(error, sum(abs(st%tv%T - T_e_on)), 0.0, thr=0.0, &
                  more="entraining temperatures do not depend on the diagnostics")
  call check_real(error, sum(abs(st%h - h_e_on)), 0.0, thr=0.0, &
                  more="entraining thicknesses do not depend on the diagnostics")
  call check_real(error, sum(abs(st%tv%internal_heat - Q_e_on)), 0.0, thr=0.0, &
                  more="entraining internal heat does not depend on the diagnostics")
  call disable_averaging(fx%diag)
  CS%id_geothermal_buoyancy_flux = ids(1) ; CS%id_internal_heat_heat_tendency = ids(2)
  CS%id_internal_heat_temp_tendency = ids(3) ; CS%id_internal_heat_h_tendency = ids(4)

  call check_internal_heat(error, fx, Q_on, "in place")
  call check_internal_heat(error, fx, Q_e_on, "by the entraining heating")
  call check(error, sum(abs(T_on - st%T0)) > 0.0, more="the heating in place changed the temperature")
  call check(error, sum(abs(h_e_on(is:ie,js:je,:) - st%h0(is:ie,js:je,:))) > 0.0, &
             more="the entraining heating moved water")

  ! Close the diagnostics, which writes the output, and read it back.
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call check_posted(error, ncid, "geo_heat", spread(Q_mks, 1, ncol), vals)
    ! With the linear equation of state, B = -g / Rho0**2 dRho_dT Q / Cp with dRho_dT = -0.2 kg m-3 degC-1.
    B_mks = fx%GV%g_Earth_Z_T2 * (fx%US%Z_to_m * fx%US%s_to_T**2) / (fx%GV%Rho0 * fx%US%R_to_kg_m3)**2 * &
            0.2 * (Q_mks / Cp_mks)
    call check_posted(error, ncid, "geo_bflx", spread(B_mks, 1, ncol), vals)
    ! The heat tendency of the heating in place is the change in the heat of each layer per unit time.
    want = Cp_mks * (st%h0(is:ie,js:je,:) * fx%GV%H_to_kg_m2) * &
           ((T_on(is:ie,js:je,:) - st%T0(is:ie,js:je,:)) * fx%US%C_to_degC) / dt_s
    call check_posted(error, ncid, "internal_heat_heat_tendency", pack(want, .true.), vals)
    call check(error, count(abs(column_sums(vals, ncol, 5) - Q_mks) > 1.0e-5*Q_mks), 0, &
               more="the heat tendency of the heating in place sums over each column to the heat flux")
    want = ((T_e_on(is:ie,js:je,:) - st%T0(is:ie,js:je,:)) * fx%US%C_to_degC) / dt_s
    call check_posted(error, ncid, "internal_heat_temp_tendency", pack(want, .true.), vals)
    want = ((h_e_on(is:ie,js:je,:) - st%h0(is:ie,js:je,:)) * fx%GV%H_to_MKS) / dt_s
    call check_posted(error, ncid, "internal_heat_h_tendency", pack(want, .true.), vals)
    call check(error, count(abs(column_sums(vals, ncol, 5)) > 1.0e-6*maxval(abs(vals))), 0, &
               more="the thickness tendency of the entraining heating sums to zero over each column")
    ierr = nf90_close(ncid)
  endif

  call clean_up(fx, CS, st)
  call test_fixture_end(fx)
end subroutine test_geothermal_diags

!> The heat tendency of the entraining heating should be the change in the heat of each layer per unit time, and
!! should sum over each column to the heat flux of 100 W m-2.  geothermal_entraining sets the heat tendency of a
!! layer only when it works on that layer, and stops at layer 4 when the heat runs out, so the heat that is moved into
!! layer 3 is not counted, and the tendency sums to about zero.  This fails until #265 is fixed.
subroutine test_entraining_heat_tendency(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(geothermal_CS) :: CS ! The control structure
  type(geo_diag_state), target :: st ! The state
  real, allocatable :: want(:,:,:) ! Expected values of the heat tendency [W m-2]
  real, allocatable :: vals(:) ! Values read from the file [W m-2]
  type(time_type) :: t_post ! The time at the end of the averaging interval
  integer :: is, ie, js, je, ncol, ncid, ierr

  call test_fixture_init(fx, "geo_diags_heat_tendency", params_lines)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; ncol = (ie-is+1)*(je-js+1)
  call set_up(fx, CS, st)
  t_post = set_time(post_secs)
  call enable_averaging(dt_s, t_post, fx%diag)
  call geothermal_entraining(st%h, st%tv, dt_s*fx%US%s_to_T, st%ea, st%eb, fx%G, fx%GV, fx%US, CS)
  call disable_averaging(fx%diag)
  call check_internal_heat(error, fx, st%tv%internal_heat, "by the entraining heating")
  want = Cp_mks * ((st%h(is:ie,js:je,:) * st%tv%T(is:ie,js:je,:) - st%h0(is:ie,js:je,:) * st%T0(is:ie,js:je,:)) * &
                   (fx%GV%H_to_kg_m2 * fx%US%C_to_degC)) / dt_s
  call check(error, count(abs(sum(want, dim=3) - Q_mks) > 1.0e-6*Q_mks), 0, &
             more="the change in the heat of each column per unit time is the heat flux")

  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call check_posted(error, ncid, "internal_heat_heat_tendency", pack(want, .true.), vals)
    call check(error, count(abs(column_sums(vals, ncol, 5) - Q_mks) > 1.0e-5*Q_mks), 0, &
               more="the heat tendency of the entraining heating sums over each column to the heat flux "//&
                    "(#265)")
    ierr = nf90_close(ncid)
  endif

  call clean_up(fx, CS, st)
  call test_fixture_end(fx)
end subroutine test_entraining_heat_tendency

end module MOM_geothermal_diags_tests
