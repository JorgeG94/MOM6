! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Further tests of the integrated diagnostics of MOM_sum_output: the list of depths that is used for the available
!! potential energy (created from a variable bottom depth, written to a file, read back, and updated when its
!! checksums are missing or do not match), the minimum increment between its depths, land cells, cells of equal
!! depth and of different areas, the headers, the time units, the dates and the numbers of the text file, the
!! truncation count, restarting from an earlier run, and the budgets for the less common kinds of net input.
!!
!! The expected values are found here from the definitions of the quantities, in MKS units, for a Boussinesq,
!! semi-Boussinesq or non-Boussinesq vertical grid, as set by the driver.  Each test reads the netCDF version of the
!! file of diagnostics, which is in MKS units, so the tests can also run with rescaled units.
!!
!! The FATAL stops of write_energy are not tested, as they end the program.  Its message for an excessive energy does
!! not include the values it computes, and it uses the control structure before checking that it is associated
!! (#327).
module MOM_sum_output_more_tests

use MOM_forcing_type, only : forcing
use MOM_diag_mediator_tests, only : read_var
use MOM_sum_output, only : sum_output_CS, MOM_sum_output_init, MOM_sum_output_end, write_energy, accumulate_net_input
use MOM_sum_output_tests, only : f_h, f_u, f_v, f_g, f_T, f_S, chk, check_var_n, Cp_m, Rho0_m
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail, remove_file
use MOM_time_manager, only : set_time, set_calendar_type, get_calendar_type, NOLEAP
use MOM_tracer_flow_control, only : tracer_flow_control_CS
use MOM_variables, only : thermo_var_ptrs, surface
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite, nf90_create, nf90_def_dim, nf90_def_var
use netcdf, only : nf90_enddef, nf90_put_var, nf90_double, nf90_clobber
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_restart_values_tests

character(len=*), parameter :: dl_file = "sum_output_depth_list.nc" !< The file of the list of depths

contains

!> Collect the tests of the integrated diagnostics
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("totals with a variable depth and the list of depths", test_depth_list), &
      new_unittest("list of depths with missing or different checksums", test_depth_list_checksums), &
      new_unittest("list of depths with a minimum increment between its depths", test_depth_list_min_inc), &
      new_unittest("totals with a land cell, cells of equal depth and areas that vary", test_land_and_areas), &
      new_unittest("time units, dates and truncations in the text file", test_text_file), &
      new_unittest("time unit of a day and a large step in the text file with thermodynamics", test_text_thermo), &
      new_unittest("large times in the text file", test_text_large_times), &
      new_unittest("restart with an existing file", test_restart_append), &
      new_unittest("budgets with the less common net inputs", test_extra_inputs) &
      ]
end subroutine collect_tests

!> Collect the test of the values that a restarted run appends to the netCDF file of an earlier run, which fails
!! until the bug #326 is fixed: reopen_MOM_file leaves the conversion factors of the fields undefined.
subroutine collect_restart_values_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ new_unittest("values of both records of a file that a restarted run appends to", test_restart_values) ]
end subroutine collect_restart_values_tests

!> The depth of the bottom of a cell [m] for the flat depth (mode 0) of the shared grid, a variable depth with distinct
!! depths in every cell (mode 1), that depth plus 100 m (mode 2), or the depth of mode 1 with the depth of the second
!! cell of the first row (985 m) in the first cell of the second row as well (mode 3), which is used with the deepest
!! cell (1000 m) as land.
real function depth_m(fx, i, j, mode)
  type(test_fixture_type), intent(in) :: fx !< The fixture
  integer, intent(in) :: i !< The zonal index
  integer, intent(in) :: j !< The meridional index
  integer, intent(in) :: mode !< The kind of depth

  depth_m = 1000.0
  if (mode >= 1) depth_m = 1000.0 - 15.0*real(i - fx%G%isc) - 40.0*real(j - fx%G%jsc)
  if (mode == 2) depth_m = depth_m + 100.0
  if ((mode == 3) .and. (i == fx%G%isc) .and. (j == fx%G%jsc+1)) depth_m = 985.0
end function depth_m

!> Set the bathymetry of the shared grid to a depth, in the grid arrays.  The depths of the 12 cells are distinct,
!! as 15 di + 40 dj is different for all di in 0:3 and dj in 0:2.
subroutine set_bathy(fx, mode)
  type(test_fixture_type), intent(inout) :: fx !< The fixture
  integer, intent(in) :: mode !< The kind of depth
  integer :: i, j

  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    fx%G%bathyT(i,j) = (depth_m(fx, i, j, mode) * fx%US%m_to_Z) - fx%G%Z_ref
  enddo ; enddo
end subroutine set_bathy

!> Make the deepest cell of mode 3 land and give the cells areas that vary, keeping the mask and the areas of the
!! shared grid (with their reciprocals) in saved so that they can be restored.  The area of a cell is that of the
!! shared grid times 1 + 0.25 di + 0.1 dj, which is different in every cell.
subroutine set_land_and_areas(fx, saved)
  type(test_fixture_type), intent(inout) :: fx !< The fixture
  real, allocatable, intent(inout) :: saved(:,:,:) !< The mask [nondim], areas [L2 ~> m2] and inverse areas
                                                   !! [L-2 ~> m-2] of the shared grid
  integer :: i, j

  if (allocated(saved)) deallocate(saved)
  allocate(saved(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,3))
  saved(:,:,1) = fx%G%mask2dT(:,:) ; saved(:,:,2) = fx%G%areaT(:,:) ; saved(:,:,3) = fx%G%IareaT(:,:)
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    fx%G%areaT(i,j) = saved(i,j,2) * (1.0 + (0.25*real(i - fx%G%isc) + 0.1*real(j - fx%G%jsc)))
    fx%G%IareaT(i,j) = 1.0 / fx%G%areaT(i,j)
  enddo ; enddo
  fx%G%mask2dT(fx%G%isc,fx%G%jsc) = 0.0 ; fx%G%IareaT(fx%G%isc,fx%G%jsc) = 0.0
end subroutine set_land_and_areas

!> Restore the mask and the areas of the shared grid that set_land_and_areas changed, and release the copy
subroutine restore_land_and_areas(fx, saved)
  type(test_fixture_type), intent(inout) :: fx !< The fixture
  real, allocatable, intent(inout) :: saved(:,:,:) !< The mask [nondim], areas [L2 ~> m2] and inverse areas
                                                   !! [L-2 ~> m-2] of the shared grid

  fx%G%mask2dT(:,:) = saved(:,:,1) ; fx%G%areaT(:,:) = saved(:,:,2) ; fx%G%IareaT(:,:) = saved(:,:,3)
  deallocate(saved)
end subroutine restore_land_and_areas

!> Set up a fixture, its state and a module in internal units, for a bathymetry that is set first.  For the
!! bathymetry of mode 3 the deepest cell is land and the areas vary, and the mask and areas of the shared grid are
!! kept in saved, which must then be present.
subroutine prep(fx, name, params, h, u, v, CS, tfc, ntrunc, bathy_mode, start_time, saved)
  type(test_fixture_type), intent(inout) :: fx !< The fixture
  character(len=*),        intent(in)    :: name !< The name of the test, which is also the name of the file
  character(len=*),        intent(in)    :: params(:) !< Lines of MOM_input text for this test
  real, allocatable,       intent(out)   :: h(:,:,:) !< The layer thicknesses [H ~> m or kg m-2]
  real, allocatable,       intent(out)   :: u(:,:,:) !< The zonal velocity [L T-1 ~> m s-1]
  real, allocatable,       intent(out)   :: v(:,:,:) !< The meridional velocity [L T-1 ~> m s-1]
  type(sum_output_CS),     pointer       :: CS !< The control structure of the module
  type(tracer_flow_control_CS), pointer  :: tfc !< The tracer flow control structure, with no packages
  integer, target,         intent(inout) :: ntrunc !< The number of truncations of the velocity
  integer,                 intent(in)    :: bathy_mode !< The kind of depth
  integer,                 intent(in)    :: start_time !< The start time of the run [s]
  real, allocatable, optional, intent(inout) :: saved(:,:,:) !< The mask [nondim], areas [L2 ~> m2] and inverse
                                                   !! areas [L-2 ~> m-2] of the shared grid, kept for mode 3
  integer :: i, j, k

  call test_fixture_init(fx, name, ([character(len=60) :: 'DT = 600.', 'ENERGYFILE = '//name, params]))
  allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
  allocate(h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  do k=1,fx%GV%ke
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
      u(i,j,k) = f_u(i, j, k) * fx%US%m_s_to_L_T
    enddo ; enddo
    do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      v(i,j,k) = f_v(i, j, k) * fx%US%m_s_to_L_T
    enddo ; enddo
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      h(i,j,k) = f_h(i, j, k) * fx%GV%m_to_H
    enddo ; enddo
  enddo
  call set_bathy(fx, bathy_mode)
  if (bathy_mode == 3) then
    if (.not.present(saved)) error stop "prep: the bathymetry of mode 3 needs the argument saved"
    call set_land_and_areas(fx, saved)
  endif
  nullify(CS) ; allocate(tfc)
  call MOM_sum_output_init(fx%G, fx%GV, fx%US, fx%PF, "./", ntrunc, set_time(start_time), CS)
end subroutine prep

!> Open the netCDF file of the integrated diagnostics of a run
subroutine open_stats(name, ncid, ierr)
  character(len=*), intent(in)  :: name !< The name of the run
  integer,          intent(out) :: ncid !< The netCDF file
  integer,          intent(out) :: ierr !< A netCDF error code, which is nf90_noerr if the file is open

  ierr = nf90_open(trim(name)//".stats.nc", nf90_nowrite, ncid)
  if (ierr /= nf90_noerr) ierr = nf90_open(trim(name)//".nc", nf90_nowrite, ncid)
end subroutine open_stats

!> Check one variable in the file of a run against expected values, with the name of the run in the label
subroutine chk_t(error, ncid, tag, name, w, use)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: tag !< The run, for the labels
  character(len=*), intent(in) :: name !< The name of the variable
  real,             intent(in) :: w(:) !< The expected values [a]
  logical, optional, intent(in) :: use(:) !< If present, only the values for which this is true are checked
  real, allocatable :: values(:) ! The values in the file [a]
  integer :: n ! The number of values in the file

  call read_var(ncid, name, values, n)
  if (n < 0) then
    call fail(error, trim(tag)//": variable "//trim(name)//" is not in the stats file")
    return
  endif
  call check(error, n, size(w), more=trim(tag)//": number of values of "//trim(name))
  if (n /= size(w)) return
  if (present(use)) then
    where (.not.use(:)) values(:) = w(:)
  endif
  ! The tolerance is relative to the largest expected value, as the budgets are differences of terms of
  ! similar size, and it is 1e-6 because the depth of the fluid (H0) is found from a list of depths with a
  ! resolution of about 1e-7 of the depth.
  call check_real_array(error, values, w, thr=1.0e-6*maxval(abs(w)), &
             more=trim(tag)//": every value of "//trim(name)//" is as expected")
end subroutine chk_t

!> The expected totals of the state of the tests with the thicknesses times hfac, for the bathymetry of a mode, the
!! reduced gravities gp [m s-2] and the layer densities rl [kg m-3].
!!
!! The open area of a cell is its area times its mask, so a land cell does not count.  The mass of a cell is Rho0
!! times its thickness times its open area in every kind of vertical grid, and the kinetic energy of a layer is a
!! quarter of that mass times the sum of the squares of the velocities at its four faces.  The thickness of the fluid
!! of a layer is its thickness in a Boussinesq model and its mass per unit area over the layer density otherwise, so the
!! depth of the fluid below an interface is known.  The zero of the potential energy of an interface is the depth Z0 at
!! which the open volume of the ocean below it is the volume of the fluid below the interface, which is found by
!! bisection.  The available potential energy of an interface is half of the open area times the (reference)
!! density times the reduced gravity times the difference of the squares of the height of the fluid above Z0 and of
!! the depth that Z0 is below the bottom, and the mean of the densities of the layers on either side of the interface
!! is used in a model with no reference density.
subroutine expect(fx, mode, gp, rl, hfac, mass_lay, ke_lay, pe, Z0, saltT, heatT)
  type(test_fixture_type), intent(in) :: fx !< The fixture
  integer, intent(in)  :: mode !< The kind of depth
  real,    intent(in)  :: gp(:) !< The reduced gravities of the interfaces [m s-2]
  real,    intent(in)  :: rl(:) !< The layer densities [kg m-3]
  real,    intent(in)  :: hfac !< The factor by which the thicknesses of f_h are multiplied [nondim]
  real,    intent(out) :: mass_lay(:) !< The mass of each layer [kg]
  real,    intent(out) :: ke_lay(:) !< The kinetic energy of each layer [J]
  real,    intent(out) :: pe(:) !< The available potential energy of each interface [J]
  real,    intent(out) :: Z0(:) !< The depth of zero available potential energy of each interface [m]
  real,    intent(out) :: saltT !< The total salt [kg]
  real,    intent(out) :: heatT !< The total heat [J]
  real, allocatable :: hb(:,:,:) ! The depth of the fluid below each interface [m]
  real, allocatable :: area(:,:) ! The open area of each cell [m2]
  real :: hk ! The thickness of a layer of a cell, as a thickness in a Boussinesq model [m]
  real :: dz ! The thickness of the fluid of a layer [m]
  real :: vol ! The volume of fluid below an interface [m3]
  real :: lo, hi, mid ! The range and middle of the bisection for Z0 [m]
  real :: f ! The difference of the open volume below mid and the fluid volume [m3]
  real :: D, hint, hbot ! The bottom depth, height of the fluid above Z0 and depth of the bottom below Z0 [m]
  real :: dens ! The density used for the available potential energy [kg m-3]
  integer :: i, j, k, it, is, ie, js, je, nz

  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = size(mass_lay)
  allocate(hb(is:ie,js:je,nz+1), area(is:ie,js:je))
  do j=js,je ; do i=is,ie
    area(i,j) = fx%G%mask2dT(i,j) * fx%G%areaT(i,j) * fx%US%L_to_m**2
  enddo ; enddo
  mass_lay(:) = 0.0 ; ke_lay(:) = 0.0 ; pe(:) = 0.0 ; saltT = 0.0 ; heatT = 0.0
  do j=js,je ; do i=is,ie
    hb(i,j,nz+1) = 0.0
    do k=nz,1,-1
      hk = hfac * f_h(i,j,k)
      dz = hk ; if (.not.fx%GV%Boussinesq) dz = hk * Rho0_m / rl(k)
      hb(i,j,k) = hb(i,j,k+1) + dz
      mass_lay(k) = mass_lay(k) + Rho0_m*hk*area(i,j)
      ke_lay(k) = ke_lay(k) + 0.25*Rho0_m*hk*area(i,j) * ( &
          (f_u(i-1,j,k)**2 + f_u(i,j,k)**2) + (f_v(i,j-1,k)**2 + f_v(i,j,k)**2) )
      saltT = saltT + 1.0e-3 * f_S(i,j,k) * Rho0_m*hk*area(i,j)
      heatT = heatT + Cp_m * f_T(i,j,k) * Rho0_m*hk*area(i,j)
    enddo
  enddo ; enddo
  do k=1,nz
    vol = 0.0
    do j=js,je ; do i=is,ie ; vol = vol + area(i,j)*hb(i,j,k) ; enddo ; enddo
    lo = 0.0 ; hi = 2000.0
    do it=1,200
      mid = 0.5*(lo + hi) ; f = -vol
      do j=js,je ; do i=is,ie ; f = f + area(i,j)*max(depth_m(fx, i, j, mode) - mid, 0.0) ; enddo ; enddo
      if (f > 0.0) then ; lo = mid ; else ; hi = mid ; endif
    enddo
    Z0(k) = 0.5*(lo + hi)
    do j=js,je ; do i=is,ie
      D = depth_m(fx, i, j, mode)
      hint = Z0(k) + (hb(i,j,k) - D) ; hbot = max(Z0(k) - D, 0.0)
      dens = Rho0_m
      if (.not.(fx%GV%Boussinesq .or. fx%GV%semi_Boussinesq)) then
        dens = rl(1) ; if (k > 1) dens = 0.5*(rl(k) + rl(k-1))
      endif
      pe(k) = pe(k) + 0.5*area(i,j)*dens*gp(k)*(hint**2 - hbot**2)
    enddo ; enddo
  enddo
  pe(nz+1) = 0.0
  ! The module gives the bottom interface the second deepest depth of its list (DL%depth(2) in write_energy), which is
  ! that of the flat bottom if all are the same, but 985 m rather than 1000 m for mode 1.  Whether this or the deepest
  ! depth (where there is no open volume below) is intended is the question #328, so the tests do not
  ! check the value of the bottom interface; the deepest depth of the bathymetry is given here, but not used.
  Z0(nz+1) = 1000.0 ; if (mode == 2) Z0(nz+1) = 1100.0
end subroutine expect

!> Run the module for one output at the start time with the state of the tests, with the reduced gravities and
!! layer densities that the expected values use, and optionally for a second output a day later with the thicknesses
!! times hfac2, and then check the totals in the file against the expected values.  The layer densities are 1020 to
!! 1040 kg m-3, rather than the reference density of the shared grid, so that the potential energy depends on the
!! density that is used for each interface in a model that is not Boussinesq.
subroutine run_and_check(error, name, params, mode, tag, bathy_for_run, checks, hfac2)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: name !< The name of the run
  character(len=*), intent(in) :: params(:) !< Lines of MOM_input text
  integer, intent(in) :: mode !< The kind of depth that the expected values use
  character(len=*), intent(in) :: tag !< A label for the checks
  integer, intent(in) :: bathy_for_run !< The kind of depth that the module sees
  integer, intent(in) :: checks !< The checks: 0 for the mass, kinetic energy, salt and heat; 1 also for the depths
                                !! of zero potential energy (H0); 2 also for H0, the potential energy and the energy
  real, optional, intent(in) :: hfac2 !< If present, the thicknesses of a second output are times this [nondim]
  type(test_fixture_type) :: fx
  type(sum_output_CS), pointer :: CS => NULL()
  type(tracer_flow_control_CS), pointer :: tfc => NULL()
  type(thermo_var_ptrs) :: tv
  real, allocatable :: h(:,:,:), u(:,:,:), v(:,:,:)
  real, allocatable :: h2(:,:,:) ! The thicknesses of the second output [H ~> m or kg m-2]
  real, allocatable, target :: Tt(:,:,:), St(:,:,:)
  real, allocatable :: gp0(:), gp(:) ! The reduced gravities of the grid [L2 Z-1 T-2 ~> m s-2] and of the tests [m s-2]
  real, allocatable :: rl0(:) ! The layer densities of the grid [R ~> kg m-3]
  real, allocatable :: saved(:,:,:) ! The mask [nondim], areas [L2 ~> m2] and inverse areas [L-2 ~> m-2] of the grid
  real :: rl(5) ! The layer densities of the tests [kg m-3]
  real :: hf(2) ! The factors for the thicknesses of each output [nondim]
  real :: mass_lay(5,2), ke_lay(5,2) ! The mass [kg] and kinetic energy [J] of each layer of each output
  real :: pe(6,2), Z0(6,2) ! The potential energy [J] and the depth of zero potential energy [m] of each interface
  real :: saltT(2), heatT(2) ! The total salt [kg] and heat [J] of each output
  real :: en(2) ! The total energy of each output [J]
  logical :: use_h0(6,2) ! False for the bottom interface, whose H0 is not checked (#328)
  integer, target :: ntrunc
  integer :: i, j, k, nz, ncid, ierr, nout, m

  ntrunc = 0
  call prep(fx, name, params, h, u, v, CS, tfc, ntrunc, bathy_for_run, 0, saved)
  nz = fx%GV%ke
  allocate(Tt, St, mold=h)
  do k=1,nz ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    Tt(i,j,k) = f_T(i,j,k) * fx%US%degC_to_C ; St(i,j,k) = f_S(i,j,k) * fx%US%ppt_to_S
  enddo ; enddo ; enddo
  tv%T => Tt ; tv%S => St ; tv%C_p = Cp_m * fx%US%J_kg_to_Q * fx%US%C_to_degC
  allocate(gp0, source=fx%GV%g_prime) ; allocate(gp(nz+1))
  do k=1,nz+1 ; gp(k) = 0.1 / real(k*k) ; enddo
  fx%GV%g_prime(:) = gp(:) * (fx%US%m_to_L**2 / fx%US%m_to_Z) / fx%US%s_to_T**2
  allocate(rl0, source=fx%GV%Rlay)
  do k=1,nz ; rl(k) = 1020.0 + 5.0*real(k-1) ; fx%GV%Rlay(k) = rl(k) * fx%US%kg_m3_to_R ; enddo
  nout = 1 ; hf(:) = 1.0
  call write_energy(u, v, h, tv, set_time(0), 0, fx%G, fx%GV, fx%US, CS, tfc)
  if (present(hfac2)) then
    nout = 2 ; hf(2) = hfac2
    allocate(h2, source=h)
    do k=1,nz ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      h2(i,j,k) = hfac2 * h(i,j,k)
    enddo ; enddo ; enddo
    call write_energy(u, v, h2, tv, set_time(86400), 1, fx%G, fx%GV, fx%US, CS, tfc)
  endif
  call MOM_sum_output_end(CS)
  fx%GV%g_prime(:) = gp0(:) ; fx%GV%Rlay(:) = rl0(:)
  do m=1,nout
    call expect(fx, mode, gp, rl, hf(m), mass_lay(:,m), ke_lay(:,m), pe(:,m), Z0(:,m), saltT(m), heatT(m))
    en(m) = sum(ke_lay(:,m)) + sum(pe(:,m))
  enddo
  if (allocated(saved)) call restore_land_and_areas(fx, saved)
  call set_bathy(fx, 0)

  call open_stats(name, ncid, ierr)
  call check(error, ierr == nf90_noerr, .true., more=trim(tag)//": the stats file can be opened")
  if (ierr == nf90_noerr) then
    call chk_t(error, ncid, tag, "Mass_lay", [mass_lay(:,1:nout)])
    call chk_t(error, ncid, tag, "KE", [ke_lay(:,1:nout)])
    call chk_t(error, ncid, tag, "Salt", saltT(1:nout))
    call chk_t(error, ncid, tag, "Heat", heatT(1:nout))
    use_h0(:,:) = .true. ; use_h0(nz+1,:) = .false.
    if (checks >= 1) call chk_t(error, ncid, tag, "H0", [Z0(:,1:nout)], use=[use_h0(:,1:nout)])
    if (checks >= 2) then
      call chk_t(error, ncid, tag, "APE", [pe(:,1:nout)])
      call chk_t(error, ncid, tag, "En", en(1:nout))
    endif
    ierr = nf90_close(ncid)
  endif
  call test_fixture_end(fx)
end subroutine run_and_check

!> Read the three lists of a file of depths
subroutine read_list(name, depth, area, vol, n)
  character(len=*), intent(in) :: name !< The file of depths
  real, allocatable, intent(out) :: depth(:) !< The depths [m]
  real, allocatable, intent(out) :: area(:) !< The open areas at the depths [m2]
  real, allocatable, intent(out) :: vol(:) !< The open volumes below the depths [m3]
  integer, intent(out) :: n !< The number of entries, or -1 if the file cannot be read
  integer :: ncid, ierr, nvals, na, nv

  n = -1
  ierr = nf90_open(name, nf90_nowrite, ncid)
  if (ierr /= nf90_noerr) return
  call read_var(ncid, "depth", depth, nvals) ; call read_var(ncid, "area", area, na)
  call read_var(ncid, "vol_below", vol, nv)
  ierr = nf90_close(ncid)
  if ((nvals > 0) .and. (na == nvals) .and. (nv == nvals)) n = nvals
end subroutine read_list

!> Check the totals of a state with a variable bottom depth, where the depth list is created and written, and then
!! read by a second run, and a third run with another depth and the file with the old depths and no checksums required.
!!
!! The expected list has the depths in decreasing order, with the area of the cells that are at least that deep and
!! the volume of the ocean below that depth, which each increase by the area times the change of depth.  Reading the
!! file gives the same available potential energy as creating it.  A file whose checksums do not match is used as it
!! is when they are not required, so the depths of zero potential energy (H0) are those of the list of the first
!! depths, which are not those of a new list of the depths that the module sees.  Its potential energy is not
!! checked, as it uses the depths that the module sees with the list of the first depths.
subroutine test_depth_list(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, allocatable :: depth(:), area(:), vol(:)
  real :: dsort(12), cell, d_new
  integer :: n, i, j, k, m
  type(test_fixture_type) :: fx
  logical :: here

  call remove_file(dl_file)
  ! The first run creates the file, and the second reads it back.
  call run_and_check(error, "stats_dl_create", ([character(len=60) :: 'READ_DEPTH_LIST = True', &
                     'DEPTH_LIST_FILE = '//dl_file]), 1, "create list", 1, 2)
  inquire(file=dl_file, exist=here)
  call check(error, here, .true., more="the depth list file is created")
  call read_list(dl_file, depth, area, vol, n)
  call check(error, n > 0, .true., more="the depth list file can be read")
  if (n > 0) then
    call test_fixture_init(fx, "stats_dl_cells", [character(len=60) :: 'DT = 600.'])
    m = 0
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec ; m = m + 1 ; dsort(m) = depth_m(fx, i, j, 1) ; enddo ; enddo
    cell = fx%G%areaT(fx%G%isc,fx%G%jsc) * fx%US%L_to_m**2
    call test_fixture_end(fx)
    ! The depths in decreasing order
    do k=1,11 ; do m=1,12-k
      if (dsort(m) < dsort(m+1)) then ; d_new = dsort(m) ; dsort(m) = dsort(m+1) ; dsort(m+1) = d_new ; endif
    enddo ; enddo
    call check(error, n, 14, more="entries in the depth list of 12 distinct depths (12 plus the 2 added at the end)")
    if (n == 14) then
      call check(error, count(abs(depth(1:12) - dsort) > 1.0e-6), 0, more="depths in the list are the sorted depths")
      call check(error, count(abs(area(1:12) - cell*[(real(k), k=1,12)]) > 1.0e-6*cell), 0, &
                 more="open area at each depth in the list")
      call check_real(error, vol(1), 0.0, more="no volume below the deepest depth", thr=1.0e-9)
      do k=1,11
        call check_real(error, vol(k+1) - vol(k), area(k)*(depth(k) - depth(k+1)), &
                        more="volume between depths in the list", thr=1.0e-6*cell*1.0e3)
      enddo
    endif
  endif
  ! With the default REQUIRE_DEPTH_LIST_CHECKSUMS = True, depth_list_setup tests UPDATE_DEPTH_LIST_CHECKSUMS, which
  ! is then never read and so is undefined (valgrind reports it, #327).  The result is the same either
  ! way, so this run does not depend on it.
  call run_and_check(error, "stats_dl_read", ([character(len=60) :: 'READ_DEPTH_LIST = True', &
                     'DEPTH_LIST_FILE = '//dl_file]), 1, "read list", 1, 2)
  ! Another depth with a stale list, which does not require matching checksums, uses the list from the file, so
  ! H0 is that of the list of mode 1 (a module that builds a new list would give the deeper depths of mode 2).
  call run_and_check(error, "stats_dl_stale", ([character(len=60) :: 'READ_DEPTH_LIST = True', &
                     'DEPTH_LIST_FILE = '//dl_file, 'REQUIRE_DEPTH_LIST_CHECKSUMS = False']), 1, &
                     "stale list", 2, 1)
  call read_list(dl_file, depth, area, vol, n)
  call check(error, n > 0, .true., more="the stale depth list can still be read")
  if (n > 0) call check_real(error, depth(1), 1000.0, more="the stale depth list file is not changed", thr=1.0e-9)
end subroutine test_depth_list

!> Check how the depth list file is updated: a file with checksums that do not match the bathymetry, or no
!! checksums, is rewritten when that is allowed, and then holds the depths of the current bathymetry.
!!
!! The file is written for the depths of mode 1 plus 100 m.  A run with the depths of mode 1 and the update of the
!! checksums replaces it, so its deepest depth is 1000 m rather than 1100 m, and its results are those of the
!! new list.  A copy with no attributes is used as it is if there is no update, and is replaced if there is.
subroutine test_depth_list_checksums(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, allocatable :: depth(:), area(:), vol(:)
  integer :: n

  call remove_file(dl_file) ; call remove_file("sum_output_copy.nc")
  call run_and_check(error, "stats_dlc_make", ([character(len=60) :: 'READ_DEPTH_LIST = True', &
                     'DEPTH_LIST_FILE = '//dl_file]), 2, "make list of mode 2", 2, 2)
  call read_list(dl_file, depth, area, vol, n)
  call check(error, n > 0, .true., more="the list of mode 2 is written")
  if (n > 0) call check_real(error, depth(1), 1100.0, more="the deepest depth of the list of mode 2", thr=1.0e-9)

  ! A copy without checksums, which is used with a warning when no update is allowed.
  call write_without_attributes("sum_output_copy.nc", depth, area, vol, n)
  call run_and_check(error, "stats_dlc_nochk", [character(len=60) :: 'READ_DEPTH_LIST = True', &
                     'DEPTH_LIST_FILE = sum_output_copy.nc', 'REQUIRE_DEPTH_LIST_CHECKSUMS = False'], 2, &
                     "list with no checksums is used", 2, 2)
  ! The same file with the depths of mode 1 and the update of checksums is replaced
  call run_and_check(error, "stats_dlc_update", [character(len=60) :: 'READ_DEPTH_LIST = True', &
                     'DEPTH_LIST_FILE = sum_output_copy.nc', 'REQUIRE_DEPTH_LIST_CHECKSUMS = False', &
                     'UPDATE_DEPTH_LIST_CHECKSUMS = True'], 1, "list with no checksums is replaced", 1, 2)
  call read_list("sum_output_copy.nc", depth, area, vol, n)
  call check(error, n > 0, .true., more="the replaced list can be read")
  if (n > 0) call check_real(error, depth(1), 1000.0, more="the deepest depth of the replaced list", thr=1.0e-9)

  ! The file of mode 2 does not match the bathymetry of mode 1 either
  call run_and_check(error, "stats_dlc_mismatch", ([character(len=60) :: 'READ_DEPTH_LIST = True', &
                     'DEPTH_LIST_FILE = '//dl_file, 'REQUIRE_DEPTH_LIST_CHECKSUMS = False', &
                     'UPDATE_DEPTH_LIST_CHECKSUMS = True']), 1, "list with checksums that do not match", 1, 2)
  call read_list(dl_file, depth, area, vol, n)
  call check(error, n > 0, .true., more="the list that did not match can be read")
  if (n > 0) call check_real(error, depth(1), 1000.0, more="the deepest depth of the list that did not match", &
                             thr=1.0e-9)
end subroutine test_depth_list_checksums

!> Check the list of depths with a minimum increment of 32 m between its depths (DEPTH_LIST_MIN_INC).  Sorted, the 12
!! depths of mode 1 are 1000, 985, 970, 960, 955, 945, 930, 920, 915, 905, 890 and 875 m.  After the deepest depth, a
!! depth gets an entry when the next depth is more than the increment above the depth that follows the last entry, and
!! the shallowest depth always gets one, so the entries are 1000, 970, 930, 890 and 875 m, and then the shallowest
!! depth once more at the end of the list.  The area and the volume of each entry are exact: the area of the cells that
!! are at least as deep as its depth, and the volume of the ocean below its depth.
subroutine test_depth_list_min_inc(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  character(len=*), parameter :: inc_file = "sum_output_depth_list_inc.nc" ! The file of the list
  real, parameter :: d_ex(5) = [1000.0, 970.0, 930.0, 890.0, 875.0] ! The expected depths of the entries [m]
  real, allocatable :: depth(:), area(:), vol(:) ! The depths [m], areas [m2] and volumes below [m3] in the file
  real :: dcell(12) ! The depths of the cells [m]
  real :: cell      ! The area of a cell [m2]
  real :: a_ex, v_ex ! The expected area [m2] and volume [m3] of an entry
  type(test_fixture_type) :: fx
  integer :: n, i, j, k, m

  call remove_file(inc_file)
  call run_and_check(error, "stats_dl_inc", ([character(len=60) :: 'READ_DEPTH_LIST = True', &
                     'DEPTH_LIST_FILE = '//inc_file, 'DEPTH_LIST_MIN_INC = 32.0']), 1, "list with an increment", 1, 0)
  call test_fixture_init(fx, "stats_dl_inc_cells", [character(len=60) :: 'DT = 600.'])
  m = 0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec ; m = m + 1 ; dcell(m) = depth_m(fx, i, j, 1) ; enddo ; enddo
  cell = fx%G%areaT(fx%G%isc,fx%G%jsc) * fx%US%L_to_m**2
  call test_fixture_end(fx)
  call read_list(inc_file, depth, area, vol, n)
  call check(error, n, 6, more="entries in the depth list with an increment of 32 m (5, and 1 added at the end)")
  if (n == 6) then
    do k=1,5
      a_ex = 0.0 ; v_ex = 0.0
      do m=1,12
        if (dcell(m) >= d_ex(k)) a_ex = a_ex + cell
        v_ex = v_ex + cell*max(dcell(m) - d_ex(k), 0.0)
      enddo
      call check_real(error, depth(k), d_ex(k), more="depth of an entry of the list with an increment", thr=1.0e-9)
      call check_real(error, area(k), a_ex, more="area of an entry of the list with an increment", thr=1.0e-9*a_ex)
      call check_real(error, vol(k), v_ex, more="volume of an entry of the list with an increment", &
                      thr=1.0e-9*cell*1.0e3)
    enddo
    call check_real(error, depth(6), 875.0, more="depth of the entry at the end of the list", thr=1.0e-9)
  endif
end subroutine test_depth_list_min_inc

!> Check the totals of two outputs of a state with a land cell, two cells of the same depth and cells of different
!! areas (mode 3, with the deepest cell as land), where the second output, a day after the first, has layers that are
!! 0.4 times as thick.  The list of depths has to use the mask and the area of each cell, and the totals the mask,
!! and the entries of the list that are used for the depths of zero potential energy change between the outputs.
subroutine test_land_and_areas(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_and_check(error, "stats_land", ([character(len=60) :: 'READ_DEPTH_LIST = False']), 3, &
                     "land, equal depths and areas", 3, 2, hfac2=0.4)
end subroutine test_land_and_areas

!> Write a file with a depth list in the format of the module, but without the checksums
subroutine write_without_attributes(name, depth, area, vol, n)
  character(len=*), intent(in) :: name !< The file
  real, intent(in) :: depth(:) !< The depths [m]
  real, intent(in) :: area(:) !< The areas [m2]
  real, intent(in) :: vol(:) !< The volumes [m3]
  integer, intent(in) :: n !< The number of entries
  integer :: ncid, dimid, vid(3), ierr

  ierr = nf90_create(name, nf90_clobber, ncid)
  ierr = nf90_def_dim(ncid, "list", n, dimid)
  ierr = nf90_def_var(ncid, "depth", nf90_double, [dimid], vid(1))
  ierr = nf90_def_var(ncid, "area", nf90_double, [dimid], vid(2))
  ierr = nf90_def_var(ncid, "vol_below", nf90_double, [dimid], vid(3))
  ierr = nf90_enddef(ncid)
  ierr = nf90_put_var(ncid, vid(1), depth) ; ierr = nf90_put_var(ncid, vid(2), area)
  ierr = nf90_put_var(ncid, vid(3), vol)
  ierr = nf90_close(ncid)
end subroutine write_without_attributes

!> Read the lines of a text file
subroutine read_lines(name, lines, n)
  character(len=*), intent(in) :: name !< The file
  character(len=400), allocatable, intent(out) :: lines(:) !< The lines
  integer, intent(out) :: n !< The number of lines, or -1 if the file cannot be opened
  integer :: u, ios

  n = -1
  allocate(lines(20))
  open(newunit=u, file=name, status='old', action='read', iostat=ios)
  if (ios /= 0) return
  n = 0
  do
    read(u, '(a)', iostat=ios) lines(n+1)
    if (ios /= 0) exit
    n = n + 1
    if (n >= 20) exit
  enddo
  close(u)
end subroutine read_lines

!> Read the number that follows a label in a line of the text file, up to the next comma or the end of the line
subroutine text_value(line, label, val, ok)
  character(len=*), intent(in)  :: line  !< The line of the text file
  character(len=*), intent(in)  :: label !< The text just before the number, with its comma and spaces
  real,             intent(out) :: val   !< The number [a]
  logical,          intent(out) :: ok    !< True if the label was found and the number could be read
  integer :: ip, ie, ios ! The start and end of the number, and an error code

  val = 0.0 ; ok = .false.
  ip = index(line, label)
  if (ip == 0) return
  ip = ip + len(label)
  ie = index(line(ip:), ",")
  if (ie == 0) then ; ie = len_trim(line) ; else ; ie = ip + ie - 2 ; endif
  if (ie < ip) return
  read(line(ip:ie), *, iostat=ios) val
  ok = (ios == 0)
end subroutine text_value

!> Check the numbers of a data line of the text file of a model with temperature and salinity against the values of
!! the same output (record) in the netCDF file.  Each number is compared to within half of a unit of its last digit:
!! the energy per unit mass En, the maximum CFL number, the sea level SL (minus the depth of zero potential energy of
!! the surface), the mass M, the mean salinity S [ppt] and temperature T [degC], and the errors of the mass relative to
!! the total mass (Me), of the salinity (Se) [ppt] and of the temperature (Te) [degC].
subroutine check_text_line(error, line, ncid, rec, tag)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*), intent(in) :: line !< The data line of the text file
  integer,          intent(in) :: ncid !< The netCDF file
  integer,          intent(in) :: rec  !< The record of the netCDF file for this line
  character(len=*), intent(in) :: tag  !< A label for the checks
  character(len=4), parameter :: labels(9) = [character(len=4) :: "En", "CFL", "SL", "M", "S", "T", "Me", "Se", "Te"]
  real, allocatable :: en(:), cfl(:), H0(:), mass(:), salt(:), heat(:), m_an(:), s_an(:), h_an(:) ! Values in the file
                       ! [J], [nondim], [m], [kg], [kg], [J], [kg], [kg] and [J]
  real :: want(9) ! The expected numbers [various]
  real :: tol(9)  ! The tolerances of the numbers [various]
  real :: val     ! A number in the text file [various]
  integer :: n(9), m, n_int ! The numbers of values in the file, a counter and the number of interfaces
  logical :: ok

  call read_var(ncid, "En", en, n(1)) ; call read_var(ncid, "max_CFL_trans", cfl, n(2))
  call read_var(ncid, "H0", H0, n(3)) ; call read_var(ncid, "Mass", mass, n(4))
  call read_var(ncid, "Salt", salt, n(5)) ; call read_var(ncid, "Heat", heat, n(6))
  call read_var(ncid, "Mass_anom", m_an, n(7)) ; call read_var(ncid, "Salt_anom", s_an, n(8))
  call read_var(ncid, "Heat_anom", h_an, n(9))
  if (any(n(:) < rec) .or. (n(3) < 1)) then
    call fail(error, trim(tag)//": the netCDF file does not have the values of record "//char(48+rec))
    return
  endif
  n_int = n(3) / n(4)
  want(1) = en(rec) / mass(rec) ; tol(1) = 1.0e-12*abs(want(1))  ! ES22.16
  want(2) = cfl(rec) ; tol(2) = 5.01e-6  ! F8.5
  want(3) = -H0((rec-1)*n_int + 1) ; tol(3) = 5.01e-5*abs(want(3))  ! ES11.4
  want(4) = mass(rec) ; tol(4) = 5.01e-6*abs(want(4))  ! ES11.5
  want(5) = 1000.0*salt(rec) / mass(rec) ; tol(5) = 5.01e-5  ! f8.4
  want(6) = heat(rec) / (Cp_m*mass(rec)) ; tol(6) = 5.01e-5  ! f8.4
  want(7) = m_an(rec) / mass(rec) ; tol(7) = 5.01e-3*abs(want(7))  ! ES9.2
  want(8) = 1000.0*s_an(rec) / mass(rec) ; tol(8) = 5.01e-3*abs(want(8))  ! ES9.2
  want(9) = h_an(rec) / (Cp_m*mass(rec)) ; tol(9) = 5.01e-3*abs(want(9))  ! ES9.2
  do m=1,9
    call text_value(line, ", "//trim(labels(m))//" ", val, ok)
    call check(error, ok, .true., more=trim(tag)//": the number "//trim(labels(m))//" can be read from the text file")
    if (ok) call check_real(error, val, want(m), thr=tol(m), &
                            more=trim(tag)//": the number "//trim(labels(m))//" is that of the netCDF file")
  enddo
end subroutine check_text_line

!> Check the text file of a model with temperature and salinity, with a time unit that is within a second of a day
!! but not exactly a day, so that the header names the unit as days, and an ISO date and a step number above a
!! million.  The temperature and salinity are uniform, so their means are those values.
subroutine test_text_thermo(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(sum_output_CS), pointer :: CS => NULL()
  type(tracer_flow_control_CS), pointer :: tfc => NULL()
  type(thermo_var_ptrs) :: tv
  real, allocatable :: h(:,:,:), u(:,:,:), v(:,:,:)
  real, allocatable, target :: Tt(:,:,:), St(:,:,:)
  character(len=400), allocatable :: lines(:)
  integer, target :: ntrunc
  integer :: n, cal_old, ncid, ierr

  cal_old = get_calendar_type()
  call set_calendar_type(NOLEAP)
  call remove_file("stats_thermo_text")
  ntrunc = 0
  call prep(fx, "stats_thermo_text", [character(len=60) :: 'TIMEUNIT = 86399.0', 'ISO_DATE_STAMPED_STDOUT = True'], &
            h, u, v, CS, tfc, ntrunc, 0, 0)
  allocate(Tt, St, mold=h)
  Tt(:,:,:) = 10.0 * fx%US%degC_to_C ; St(:,:,:) = 35.0 * fx%US%ppt_to_S
  tv%T => Tt ; tv%S => St ; tv%C_p = Cp_m * fx%US%J_kg_to_Q * fx%US%C_to_degC
  call write_energy(u, v, h, tv, set_time(0), 0, fx%G, fx%GV, fx%US, CS, tfc)
  call write_energy(u, v, h, tv, set_time(86400*10), 1500000, fx%G, fx%GV, fx%US, CS, tfc)
  call MOM_sum_output_end(CS)

  call read_lines("stats_thermo_text", lines, n)
  call check(error, n, 4, more="lines in the text file with thermodynamics")
  if (n == 4) then
    call check(error, index(lines(2), "[days]") > 0, .true., more="the time unit within a second of a day is days")
    call check(error, index(lines(3), "00010101T000000") > 0, .true., more="the first line has the ISO date")
    call check(error, index(lines(4), "00010111T000000") > 0, .true., more="the second line has the ISO date")
    call check(error, index(lines(4), "1500000,") > 0, .true., more="the step number above a million is written")
    call check(error, index(lines(3), ", S 35.0000, T 10.0000") > 0, .true., &
               more="the first line has the mean salinity and temperature")
    call check(error, index(lines(4), ", S 35.0000, T 10.0000") > 0, .true., &
               more="the second line has the mean salinity and temperature")
  endif
  call open_stats("stats_thermo_text", ncid, ierr)
  call check(error, ierr == nf90_noerr, .true., more="the stats file of the thermodynamic text test can be opened")
  if (ierr == nf90_noerr) then
    call chk_t(error, ncid, "86399", "Time", [0.0, 864000.0/86399.0])
    ierr = nf90_close(ncid)
  endif
  call test_fixture_end(fx)
  call set_calendar_type(cal_old)
end subroutine test_text_thermo

!> Check the text file with a time unit of a second for times of a thousand days and a million days, for which the
!! time is written with other formats than the ordinary ones, with temperature and salinity and no date stamp.
subroutine test_text_large_times(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(sum_output_CS), pointer :: CS => NULL()
  type(tracer_flow_control_CS), pointer :: tfc => NULL()
  type(thermo_var_ptrs) :: tv
  real, allocatable :: h(:,:,:), u(:,:,:), v(:,:,:)
  real, allocatable, target :: Tt(:,:,:), St(:,:,:)
  character(len=400), allocatable :: lines(:)
  integer, target :: ntrunc
  integer :: n, ncid, ierr

  call remove_file("stats_large_times")
  ntrunc = 0
  call prep(fx, "stats_large_times", [character(len=60) :: 'TIMEUNIT = 1.0'], h, u, v, CS, tfc, ntrunc, 0, 0)
  allocate(Tt, St, mold=h)
  Tt(:,:,:) = 10.0 * fx%US%degC_to_C ; St(:,:,:) = 35.0 * fx%US%ppt_to_S
  tv%T => Tt ; tv%S => St ; tv%C_p = Cp_m * fx%US%J_kg_to_Q * fx%US%C_to_degC
  call write_energy(u, v, h, tv, set_time(0), 0, fx%G, fx%GV, fx%US, CS, tfc)
  call write_energy(u, v, h, tv, set_time(0, days=2000), 1, fx%G, fx%GV, fx%US, CS, tfc)
  call write_energy(u, v, h, tv, set_time(0, days=2000000), 2, fx%G, fx%GV, fx%US, CS, tfc)
  call MOM_sum_output_end(CS)

  call read_lines("stats_large_times", lines, n)
  call check(error, n, 5, more="lines in the text file with large times")
  if (n == 5) then
    call check(error, index(lines(2), "[seconds]") > 0, .true., more="the time unit of one second")
    call check(error, index(lines(4), "172800000.000") > 0, .true., more="a time of 2000 days is written in seconds")
    call check(error, index(lines(5), "1.728000000E+11") > 0, .true., &
               more="a time of two million days is written in the exponential format")
  endif
  call open_stats("stats_large_times", ncid, ierr)
  call check(error, ierr == nf90_noerr, .true., more="the stats file of the large times test can be opened")
  if (ierr == nf90_noerr) then
    call chk_t(error, ncid, "1", "Time", [0.0, 172800000.0, 1.728e11])
    ierr = nf90_close(ncid)
  endif
  call test_fixture_end(fx)
end subroutine test_text_large_times

!> Check the text file and the times, for each of the time units with their own label in the second line of the
!! header (seconds, hours, years and another unit) with an ISO date of the no-leap calendar, a model without
!! temperature and salinity, and a velocity that has been truncated.
!!
!! The first line of the header gives the names of the columns and the second gives the units.  The times in the
!! netCDF file are in the time unit, so the second output, one day after the first, is a day over the time unit.
!! The data lines have the number of truncations, the ISO date, and the mass to 6 digits.  The number of truncations
!! is written to the netCDF file and then reset to zero.
subroutine test_text_file(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(sum_output_CS), pointer :: CS => NULL()
  type(tracer_flow_control_CS), pointer :: tfc => NULL()
  type(thermo_var_ptrs) :: tv
  real, allocatable :: h(:,:,:), u(:,:,:), v(:,:,:)
  character(len=400), allocatable :: lines(:)
  character(len=20) :: labels(4), unit_str(4), name
  real :: tu(4), mass, mfile
  integer, target :: ntrunc
  integer :: m, n, ncid, ierr, ip, cal_old, nz, k, i, j

  tu = [1.0, 3600.0, 3.15e7, 7200.0]
  labels = [character(len=20) :: "[seconds]", "[hours]", "[years]", "[7.20E+03 s]"]
  unit_str = [character(len=20) :: "1.0", "3600.0", "3.15e7", "7200.0"]
  cal_old = get_calendar_type()
  call set_calendar_type(NOLEAP)
  do m=1,4
    write(name, '("stats_text",i1)') m
    call remove_file(trim(name))
    ntrunc = 3
    call prep(fx, trim(name), ([character(len=60) :: 'TIMEUNIT = '//trim(unit_str(m)), 'MAXTRUNC = 5', &
              'ISO_DATE_STAMPED_STDOUT = True', 'ENABLE_THERMODYNAMICS = False', 'CALCULATE_APE = False']), &
              h, u, v, CS, tfc, ntrunc, 0, 0)
    call write_energy(u, v, h, tv, set_time(0), 0, fx%G, fx%GV, fx%US, CS, tfc)
    call check(error, ntrunc, 0, more="the count of truncations is reset by the output")
    call write_energy(u, v, h, tv, set_time(86400), 1, fx%G, fx%GV, fx%US, CS, tfc)
    call MOM_sum_output_end(CS)
    nz = fx%GV%ke
    mass = 0.0
    do k=1,nz ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      mass = mass + Rho0_m*f_h(i,j,k) * fx%G%areaT(i,j) * fx%US%L_to_m**2
    enddo ; enddo ; enddo

    call read_lines(trim(name), lines, n)
    call check(error, n, 4, more="lines in the text file of time unit "//trim(unit_str(m)))
    if (n == 4) then
      call check(error, index(lines(1), "Step,") > 0 .and. index(lines(1), "Truncs") > 0, .true., &
                 more="the first line of the header of the text file names the columns")
      call check(error, index(lines(2), trim(labels(m))) > 0, .true., &
                 more="the second line of the header has the units "//trim(labels(m)))
      call check(error, index(lines(3), "00010101T000000") > 0, .true., more="the first line has the ISO date")
      call check(error, index(lines(4), "00010102T000000") > 0, .true., &
                 more="the second line has the ISO date of a day later")
      call check(error, index(lines(3), "     3, En") > 0, .true., more="the first line has the 3 truncations")
      call check(error, index(lines(4), "     0, En") > 0, .true., more="the second line has no truncations")
      ip = index(lines(3), ", Mass ")
      call check(error, ip > 0, .true., more="the first line has the mass of a model with no thermodynamics")
      if (ip > 0) then
        read(lines(3)(ip+7:ip+17), '(es11.5)', iostat=ierr) mfile
        call check(error, ierr, 0, more="the mass in the text file can be read")
        call check_real(error, mfile, mass, more="the mass in the text file", thr=2.0e-5*mass)
      endif
    endif
    call open_stats(trim(name), ncid, ierr)
    call check(error, ierr == nf90_noerr, .true., more="the stats file of the text test can be opened")
    if (ierr == nf90_noerr) then
      call chk_t(error, ncid, trim(unit_str(m)), "Time", [0.0, 86400.0/tu(m)])
      call chk_t(error, ncid, trim(unit_str(m)), "Ntrunc", [3.0, 0.0])
      ierr = nf90_close(ncid)
    endif
    call test_fixture_end(fx)
  enddo
  call set_calendar_type(cal_old)
end subroutine test_text_file

!> Check that a run that starts after the start time appends to the text file and to the netCDF file of an earlier
!! run: the first run writes at the start time and the second at one day later, and the files have both.  The values
!! that the second run writes to the netCDF file are wrong (#326), so they are checked by
!! test_restart_values, in a driver of its own that fails until that is fixed.
subroutine test_restart_append(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(sum_output_CS), pointer :: CS => NULL()
  type(tracer_flow_control_CS), pointer :: tfc => NULL()
  type(thermo_var_ptrs) :: tv
  real, allocatable :: h(:,:,:), u(:,:,:), v(:,:,:)
  character(len=400), allocatable :: lines(:)
  integer, target :: ntrunc
  integer :: n, ncid, ierr, run

  call remove_file("stats_restart")
  ntrunc = 0
  do run=1,2
    call prep(fx, "stats_restart", [character(len=60) :: 'ENABLE_THERMODYNAMICS = False', 'CALCULATE_APE = False'], &
              h, u, v, CS, tfc, ntrunc, 0, 0)
    call write_energy(u, v, h, tv, set_time(86400*(run-1)), run-1, fx%G, fx%GV, fx%US, CS, tfc)
    call MOM_sum_output_end(CS)
    call test_fixture_end(fx)
  enddo
  call read_lines("stats_restart", lines, n)
  call check(error, n, 4, more="lines in the text file after the restart: 2 of header and 2 of data")
  call open_stats("stats_restart", ncid, ierr)
  call check(error, ierr == nf90_noerr, .true., more="the stats file of the restart can be opened")
  if (ierr == nf90_noerr) then
    call check_var_n(error, ncid, "Mass", 2)
    call chk_t(error, ncid, "restart", "Time", [0.0, 1.0])
    ierr = nf90_close(ncid)
  endif
end subroutine test_restart_append

!> Check the values that a run that starts after the start time appends to the netCDF file of an earlier run.  Both
!! runs write the same state, so both records must have the same mass, kinetic energy and total energy, which are
!! those of the state.  This fails until the bug #326 is fixed: reopen_MOM_file gets the fields of
!! the file it reopens from get_file_fields, which sets only their names, so their conversion factors are undefined,
!! and every value of the second run is multiplied by whatever they hold (8.3e-138 kg for a mass of 1.38e16 kg here).
subroutine test_restart_values(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(sum_output_CS), pointer :: CS => NULL()
  type(tracer_flow_control_CS), pointer :: tfc => NULL()
  type(thermo_var_ptrs) :: tv
  real, allocatable :: h(:,:,:), u(:,:,:), v(:,:,:)
  real :: gp(6) ! The reduced gravities, which are not used as there is no potential energy [m s-2]
  real :: rl(5) ! The layer densities of the shared grid [kg m-3]
  real :: mass_lay(5), ke_lay(5) ! The mass [kg] and kinetic energy [J] of each layer
  real :: pe(6), Z0(6) ! The potential energy [J] and depth of zero potential energy [m] of each interface, not used
  real :: saltT, heatT ! The total salt [kg] and heat [J], not used
  integer, target :: ntrunc
  integer :: k, ncid, ierr, run

  call remove_file("stats_restart_values")
  ntrunc = 0 ; gp(:) = 0.0
  do run=1,2
    call prep(fx, "stats_restart_values", [character(len=60) :: 'ENABLE_THERMODYNAMICS = False', &
              'CALCULATE_APE = False'], h, u, v, CS, tfc, ntrunc, 0, 0)
    call write_energy(u, v, h, tv, set_time(86400*(run-1)), run-1, fx%G, fx%GV, fx%US, CS, tfc)
    call MOM_sum_output_end(CS)
    do k=1,5 ; rl(k) = fx%GV%Rlay(k) * fx%US%R_to_kg_m3 ; enddo
    call expect(fx, 0, gp, rl, 1.0, mass_lay, ke_lay, pe, Z0, saltT, heatT)
    call test_fixture_end(fx)
  enddo
  call open_stats("stats_restart_values", ncid, ierr)
  call check(error, ierr == nf90_noerr, .true., more="the stats file of the restart can be opened")
  if (ierr == nf90_noerr) then
    call chk_t(error, ncid, "restart values", "Time", [0.0, 1.0])
    call chk_t(error, ncid, "restart values", "Mass", [sum(mass_lay), sum(mass_lay)])
    call chk_t(error, ncid, "restart values", "Mass_lay", [mass_lay, mass_lay])
    call chk_t(error, ncid, "restart values", "KE", [ke_lay, ke_lay])
    call chk_t(error, ncid, "restart values", "En", [sum(ke_lay), sum(ke_lay)])
    ierr = nf90_close(ncid)
  endif
end subroutine test_restart_values

!> Check the budgets of a state with no salinity or temperature, so that the totals do not change and the anomalies are
!! minus the net input, for sea ice melt and its heat, the heat of the water fluxes, the heat content of the net
!! input of water given by the temperature at which it is added, and the internal heat.  Each number of the text file
!! is compared with the netCDF file, as the anomalies are not zero.
!!
!! Each net input is accumulated over a time step and the anomaly at the next output is its opposite.  In a model
!! that is not Boussinesq the anomaly of mass also has the mass of the salt that was added, which is the salt input in
!! ppt kg over 1000.
subroutine test_extra_inputs(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(sum_output_CS), pointer :: CS => NULL()
  type(tracer_flow_control_CS), pointer :: tfc => NULL()
  type(thermo_var_ptrs) :: tv
  type(forcing) :: fl, fl0
  type(surface) :: sfc
  real, allocatable :: h(:,:,:), u(:,:,:), v(:,:,:)
  real, allocatable, target :: Tt(:,:,:), St(:,:,:), tpe(:,:), ih(:,:)
  real :: area, gsum, fwA, heatA, saltA, heatB, mass_adj
  character(len=400), allocatable :: lines(:)
  integer, target :: ntrunc
  integer :: i, j, k, nz, ncid, ierr, n
  real, parameter :: dt_in = 1800.0 ! The time over which the fluxes are accumulated [s]
  real, parameter :: sm = 2.0e-6, shm = 3.0, salf = 2.0e-6 ! Melt [kg m-2 s-1], its heat [W m-2], salt flux [kg m-2 s-1]
  real, parameter :: hc(8) = [-1.0, 0.5, 0.2, -0.3, 0.1, -0.05, 0.02, -0.01] ! Heat of the water fluxes [W m-2]
  real, parameter :: tp = 6.0e-3, ihv = 4.0e-3 ! Temperature times net water input and internal heat [degC kg m-2]

  ntrunc = 0
  call prep(fx, "stats_extra", [character(len=60) :: 'WRITE_TRACER_MIN_MAX = True'], h, u, v, CS, tfc, ntrunc, 0, 0)
  nz = fx%GV%ke
  allocate(Tt, St, mold=h) ; Tt(:,:,:) = 0.0 ; St(:,:,:) = 0.0
  tv%T => Tt ; tv%S => St ; tv%C_p = Cp_m * fx%US%J_kg_to_Q * fx%US%C_to_degC
  allocate(tpe(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), ih(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  allocate(sfc%SST(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed)) ; sfc%SST(:,:) = 0.0
  allocate(fl%seaice_melt, fl%seaice_melt_heat, fl%salt_flux, fl%heat_content_evap, fl%heat_content_lprec, &
           fl%heat_content_cond, fl%heat_content_fprec, fl%heat_content_lrunoff, fl%heat_content_frunoff, &
           fl%heat_content_lrunoff_glc, fl%heat_content_frunoff_glc, mold=tpe)
  area = fx%G%areaT(fx%G%isc,fx%G%jsc) * fx%US%L_to_m**2
  gsum = 0.0
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    fl%seaice_melt(i,j) = sm*f_g(i,j) * fx%US%kg_m2s_to_RZ_T
    fl%seaice_melt_heat(i,j) = shm*f_g(i,j) * fx%US%W_m2_to_QRZ_T
    fl%salt_flux(i,j) = salf*f_g(i,j) * fx%US%kg_m2s_to_RZ_T
    fl%heat_content_evap(i,j) = hc(1)*f_g(i,j) * fx%US%W_m2_to_QRZ_T
    fl%heat_content_lprec(i,j) = hc(2)*f_g(i,j) * fx%US%W_m2_to_QRZ_T
    fl%heat_content_cond(i,j) = hc(3)*f_g(i,j) * fx%US%W_m2_to_QRZ_T
    fl%heat_content_fprec(i,j) = hc(4)*f_g(i,j) * fx%US%W_m2_to_QRZ_T
    fl%heat_content_lrunoff(i,j) = hc(5)*f_g(i,j) * fx%US%W_m2_to_QRZ_T
    fl%heat_content_frunoff(i,j) = hc(6)*f_g(i,j) * fx%US%W_m2_to_QRZ_T
    fl%heat_content_lrunoff_glc(i,j) = hc(7)*f_g(i,j) * fx%US%W_m2_to_QRZ_T
    fl%heat_content_frunoff_glc(i,j) = hc(8)*f_g(i,j) * fx%US%W_m2_to_QRZ_T
    tpe(i,j) = tp*f_g(i,j) * fx%US%degC_to_C * fx%US%kg_m3_to_R * fx%US%m_to_Z
    ih(i,j) = ihv*f_g(i,j) * fx%US%degC_to_C * fx%US%kg_m3_to_R * fx%US%m_to_Z
  enddo ; enddo
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec ; gsum = gsum + f_g(i,j) ; enddo ; enddo

  call write_energy(u, v, h, tv, set_time(0), 0, fx%G, fx%GV, fx%US, CS, tfc)
  call accumulate_net_input(fl, sfc, tv, dt_in*fx%US%s_to_T, fx%G, fx%US, CS)
  call write_energy(u, v, h, tv, set_time(86400), 1, fx%G, fx%GV, fx%US, CS, tfc)
  ! The second period has the water inflow times its temperature, with no heat content of the fluxes, and heat
  ! from inside the ocean.
  tv%TempxPmE => tpe ; tv%internal_heat => ih
  call accumulate_net_input(fl0, sfc, tv, dt_in*fx%US%s_to_T, fx%G, fx%US, CS)
  call write_energy(u, v, h, tv, set_time(172800), 2, fx%G, fx%GV, fx%US, CS, tfc)
  call MOM_sum_output_end(CS)

  fwA = dt_in*area*gsum*sm
  saltA = dt_in*area*gsum*salf
  heatA = dt_in*area*gsum*(shm + sum(hc))
  heatB = Cp_m*area*gsum*(tp + ihv)
  mass_adj = 0.0 ; if (.not.fx%GV%Boussinesq) mass_adj = saltA
  call open_stats("stats_extra", ncid, ierr)
  call check(error, ierr == nf90_noerr, .true., more="the stats file of the extra inputs can be opened")
  if (ierr == nf90_noerr) then
    call check_var_n(error, ncid, "Mass", 3)
    call chk_t(error, ncid, "extra", "Mass_chg", [0.0, 0.0, 0.0])
    call chk_t(error, ncid, "extra", "Mass_anom", [0.0, -(fwA + mass_adj), 0.0])
    call chk_t(error, ncid, "extra", "Salt_anom", [0.0, -saltA, 0.0])
    call chk_t(error, ncid, "extra", "Heat_anom", [0.0, -heatA, -heatB])
    call chk_t(error, ncid, "extra", "Salt", [0.0, 0.0, 0.0])
    ! Each data line of the text file has the numbers of the same output in the netCDF file.
    call read_lines("stats_extra", lines, n)
    call check(error, n, 5, more="lines in the text file of the extra inputs: 2 of header and 3 of data")
    if (n == 5) then
      do k=1,3
        call check_text_line(error, lines(2+k), ncid, k, "extra inputs, line "//char(48+k))
      enddo
    endif
    ierr = nf90_close(ncid)
  endif
  call test_fixture_end(fx)
end subroutine test_extra_inputs

end module MOM_sum_output_more_tests
