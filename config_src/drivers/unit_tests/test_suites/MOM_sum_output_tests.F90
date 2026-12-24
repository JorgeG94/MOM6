! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the globally integrated diagnostics of MOM_sum_output, which are written to the ocean.stats files: the
!! total mass, the kinetic and available potential energies, the salt and heat contents, the CFL numbers, the
!! budgets of mass, salt and heat that use the net input through the surface and the times at which output is written.
!!
!! The state is made from polynomials of the grid indices.  Each test runs the module and then reads the
!! netCDF version of the file, ocean.stats.nc, which is in MKS units, and compares each variable with the value that
!! is found here from the definition of the quantity, in MKS units, so that the tests also check the unit conversions
!! and can be run with rescaled units.
module MOM_sum_output_tests

use MOM_forcing_type, only : forcing
use MOM_diag_mediator_tests, only : read_var
use MOM_grid, only : ocean_grid_type
use MOM_sum_output, only : sum_output_CS, MOM_sum_output_init, MOM_sum_output_end, write_energy, accumulate_net_input
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real_array, fail
use MOM_time_manager, only : time_type, set_time, operator(+)
use MOM_tracer_flow_control, only : tracer_flow_control_CS
use MOM_variables, only : thermo_var_ptrs, surface
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, f_h, f_u, f_v, f_T, f_S, f_g, chk, check_var_n, Cp_m, dt_m, Rho0_m

real, parameter :: Cp_m = 3992.0    !< The heat capacity of sea water used by the tests [J kg-1 degC-1]
real, parameter :: dt_m = 600.0     !< The time step that is given to the module for the CFL numbers [s]
real, parameter :: Rho0_m = 1035.0  !< The reference density of the Boussinesq model [kg m-3]

contains

!> Collect the tests of the integrated diagnostics
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The tests

  testsuite = [ &
      new_unittest("mass, energies, salt and heat of a state", test_totals), &
      new_unittest("budgets with the net input at the surface", test_budgets), &
      new_unittest("CFL numbers of the flow through single faces", test_cfl), &
      new_unittest("times of the output with a geometric interval", test_geometric), &
      new_unittest("times of the output with a geometric interval from a later first call", test_geometric_late), &
      new_unittest("times of the output from a later first call", test_times_late), &
      new_unittest("times of the output with calls that miss the output times", test_times_uneven), &
      new_unittest("times of the output with a forcing time step", test_times_forcing), &
      new_unittest("state without thermodynamics or potential energy", test_simple) &
      ]
end subroutine collect_tests

!> The thickness of layer k [m]
real function f_h(i, j, k)
  integer, intent(in) :: i !< The zonal index
  integer, intent(in) :: j !< The meridional index
  integer, intent(in) :: k !< The layer
  f_h = 10.0 + 3.0*real(k) + 0.5*real(i) + 0.25*real(j)
end function f_h

!> The zonal velocity at a u-point [m s-1]
real function f_u(I, j, k)
  integer, intent(in) :: I !< The zonal index of the u-point
  integer, intent(in) :: j !< The meridional index
  integer, intent(in) :: k !< The layer
  f_u = 0.01*(real(k) + 0.3*real(I) - 0.2*real(j) - 2.0)
end function f_u

!> The meridional velocity at a v-point [m s-1]
real function f_v(i, J, k)
  integer, intent(in) :: i !< The zonal index
  integer, intent(in) :: J !< The meridional index of the v-point
  integer, intent(in) :: k !< The layer
  f_v = -0.012*(real(k) - 0.25*real(i) + 0.35*real(J) - 3.0)
end function f_v

!> The temperature [degC]
real function f_T(i, j, k)
  integer, intent(in) :: i !< The zonal index
  integer, intent(in) :: j !< The meridional index
  integer, intent(in) :: k !< The layer
  f_T = 20.0 - 2.0*real(k) + 0.1*real(i) - 0.05*real(j)
end function f_T

!> The salinity [ppt]
real function f_S(i, j, k)
  integer, intent(in) :: i !< The zonal index
  integer, intent(in) :: j !< The meridional index
  integer, intent(in) :: k !< The layer
  f_S = 34.0 + 0.2*real(k) + 0.01*real(i) + 0.02*real(j)
end function f_S

!> A horizontal pattern that multiplies the fluxes through the surface [nondim]
real function f_g(i, j)
  integer, intent(in) :: i !< The zonal index
  integer, intent(in) :: j !< The meridional index
  f_g = 1.0 + 0.01*real(i) + 0.02*real(j)
end function f_g

!> A factor that varies the area of the cells for the tests that need cells of different sizes [nondim]
real function f_area(i, j)
  integer, intent(in) :: i !< The zonal index
  integer, intent(in) :: j !< The meridional index
  f_area = 1.0 + 0.1*real(i) + 0.05*real(j)
end function f_area

!> Check one scalar or profile in the stats file against the expected values.  The profile has the values of every
!! record that has been written, in the order of the file.  The values are compared to within a relative round-off of
!! 1e-12 of the largest magnitude, as the file holds double precision numbers.  The totals of heat are larger than the
!! missing value of the diagnostic files, so the comparison does not use that of the diagnostics.
subroutine chk(error, ncid, name, w)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: name !< The name of the variable
  real,             intent(in) :: w(:) !< The expected values [a]
  real, allocatable :: values(:) ! The values in the file [a]
  integer :: n ! The number of values in the file

  call read_var(ncid, name, values, n)
  if (n < 0) then
    call fail(error, "Variable "//trim(name)//" is not in the stats file or could not be read")
    return
  endif
  call check(error, n, size(w), more="number of values of "//trim(name)//" in the stats file")
  if (n /= size(w)) return
  ! The tolerance is relative to the largest expected value, as the budgets are differences of terms of
  ! similar size.  The values in the file are double precision, and with the flat bottom of these tests the
  ! depths of zero available potential energy (H0) follow directly from the volume and the area, so the
  ! tolerance only allows for round-off, with some margin for other compilers.
  call check_real_array(error, values, w, thr=1.0e-12*maxval(abs(w)), &
             more="every value of "//trim(name)//" in the stats file is as expected")
end subroutine chk

!> Set up the module for a model with the given parameters, and the state that the tests share, in internal units.
subroutine setup(fx, name, params, h_m, u, v, h, CS, tfc, ntrunc, areaT0, IareaT0)
  type(test_fixture_type), intent(inout) :: fx !< The fixture
  character(len=*),        intent(in)    :: name !< The name of the test, which is also the name of the file
  character(len=*),        intent(in)    :: params(:) !< Lines of MOM_input text for this test
  real, allocatable,       intent(out)   :: h_m(:,:,:) !< The layer thicknesses in the grid arrays [m]
  real, allocatable,       intent(out)   :: u(:,:,:) !< The zonal velocity [L T-1 ~> m s-1]
  real, allocatable,       intent(out)   :: v(:,:,:) !< The meridional velocity [L T-1 ~> m s-1]
  real, allocatable,       intent(out)   :: h(:,:,:) !< The layer thicknesses [H ~> m or kg m-2]
  type(sum_output_CS),     pointer       :: CS !< The control structure of the module
  type(tracer_flow_control_CS), pointer  :: tfc !< The tracer flow control structure, with no packages
  integer, target,         intent(inout) :: ntrunc !< The number of truncations of the velocity
  real, allocatable, optional, intent(out) :: areaT0(:,:)  !< If present, the cell areas of the grid are multiplied
                                                  !! by f_area before the module is set up, and this is a copy
                                                  !! of the original areas, to be restored by the test [L2 ~> m2]
  real, allocatable, optional, intent(out) :: IareaT0(:,:) !< A copy of the original inverse cell areas of the grid,
                                                  !! which are changed with the areas [L-2 ~> m-2]
  integer :: i, j, k

  call test_fixture_init(fx, name, ([character(len=60) :: 'DT = 600.', 'ENERGYFILE = '//name, params]))
  allocate(u(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(v(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
  allocate(h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(h_m, mold=h)
  do k=1,fx%GV%ke
    do j=fx%G%jsd,fx%G%jed ; do I=fx%G%IsdB,fx%G%IedB
      u(I,j,k) = f_u(I, j, k) * fx%US%m_s_to_L_T
    enddo ; enddo
    do J=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
      v(i,J,k) = f_v(i, J, k) * fx%US%m_s_to_L_T
    enddo ; enddo
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      h_m(i,j,k) = f_h(i, j, k) ; h(i,j,k) = h_m(i,j,k) * fx%GV%m_to_H
    enddo ; enddo
  enddo
  if (present(areaT0) .and. present(IareaT0)) then
    allocate(areaT0, source=fx%G%areaT) ; allocate(IareaT0, source=fx%G%IareaT)
    do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
      fx%G%areaT(i,j) = areaT0(i,j) * f_area(i, j) ; fx%G%IareaT(i,j) = 1.0 / fx%G%areaT(i,j)
    enddo ; enddo
  endif
  nullify(CS) ; allocate(tfc)
  call MOM_sum_output_init(fx%G, fx%GV, fx%US, fx%PF, "./", ntrunc, set_time(0), CS)
end subroutine setup

!> Check the total mass, the energies, the CFL numbers, the salt and the heat of a state in a Boussinesq model.
!!
!! The mass of a layer is the density Rho0 times the thicknesses times the areas of the cells.  The kinetic energy of
!! a layer is a quarter of the mass of each cell times the sum of the squares of the velocities at its four faces.
!! All of the cells of the grid are ocean, with a flat bottom at 1000 m, so that the list of depths has only that
!! depth and the depth of the zero available potential energy of an interface is 1000 m less the mean over the cells of
!! the depth of the fluid below the interface.  The available potential energy of an interface is then half of the
!! reduced gravity times Rho0 times the area times the sum over the cells of the squares of the departures of the
!! depth of the fluid below the interface from that mean.  The CFL numbers are the largest |u| dt / dx
!! over the faces, as the cells are uniform.  Salt and heat are the sums of the masses of the cells times the
!! salinity, and times the temperature and the heat capacity.  Nothing has changed between the first call and the
!! first output, so all the changes and the anomalies in the budgets of the first call are zero.
subroutine test_totals(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(sum_output_CS), pointer :: CS => NULL()
  type(tracer_flow_control_CS), pointer :: tfc => NULL()
  type(thermo_var_ptrs) :: tv
  real, allocatable :: h_m(:,:,:), u(:,:,:), v(:,:,:), h(:,:,:), T3(:,:,:), S3(:,:,:)
  real, allocatable, target :: Tt(:,:,:), St(:,:,:)
  real, allocatable :: gp(:), gp0(:)
  real :: area, dx, mass_lay(5), ke_lay(5), pe(6), hmean, dev, mt
  real :: Z0(6), saltT, heatT, cfl_t
  integer, target :: ntrunc
  integer :: i, j, k, is, ie, js, je, nz, ncid, ierr, I1, J1
  real :: hbel(5)

  ntrunc = 0
  ! The extrema of the tracers that WRITE_TRACER_MIN_MAX(_LOC) asks for are only printed to stdout, and are not
  ! checked here: the aim is only to run this code.  array_global_min_max, which finds them, is tested in
  ! MOM_spatial_means_tests.F90.
  call setup(fx, "stats_totals", [character(len=60) :: 'WRITE_TRACER_MIN_MAX = True', &
             'WRITE_TRACER_MIN_MAX_LOC = True'], h_m, u, v, h, CS, tfc, ntrunc)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  allocate(Tt, St, mold=h) ; allocate(T3, S3, mold=h)
  do k=1,nz ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    T3(i,j,k) = f_T(i,j,k) ; S3(i,j,k) = f_S(i,j,k)
  enddo ; enddo ; enddo
  Tt(:,:,:) = T3(:,:,:) * fx%US%degC_to_C ; St(:,:,:) = S3(:,:,:) * fx%US%ppt_to_S
  tv%T => Tt ; tv%S => St ; tv%C_p = Cp_m * fx%US%J_kg_to_Q * fx%US%C_to_degC
  call check(error, fx%GV%Boussinesq, .true., more="the grid is Boussinesq")
  ! The reduced gravities of the interfaces [m s-2] are put in the vertical grid and restored at the end
  allocate(gp0, source=fx%GV%g_prime) ; allocate(gp(nz+1))
  do k=1,nz+1 ; gp(k) = 0.1 / real(k*k) ; enddo
  fx%GV%g_prime(:) = gp(:) * (fx%US%m_to_L**2 / fx%US%m_to_Z) / fx%US%s_to_T**2

  call write_energy(u, v, h, tv, set_time(0), 0, fx%G, fx%GV, fx%US, CS, tfc)
  call MOM_sum_output_end(CS)
  fx%GV%g_prime(:) = gp0(:)

  area = fx%G%areaT(is,js) * fx%US%L_to_m**2
  dx = fx%G%dxCu(is,js) * fx%US%L_to_m
  ierr = nf90_open("stats_totals.stats.nc", nf90_nowrite, ncid)
  if (ierr /= nf90_noerr) ierr = nf90_open("stats_totals.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, .true., more="the stats file can be opened")
  if (ierr /= nf90_noerr) then ; call test_fixture_end(fx) ; return ; endif

  mass_lay(:) = 0.0 ; ke_lay(:) = 0.0 ; pe(:) = 0.0 ; saltT = 0.0 ; heatT = 0.0 ; hbel(:) = 0.0
  do k=1,nz
    do j=js,je ; do i=is,ie
      mass_lay(k) = mass_lay(k) + Rho0_m*h_m(i,j,k)*area
      ke_lay(k) = ke_lay(k) + 0.25*Rho0_m*h_m(i,j,k)*area * ( &
          (f_u(i-1,j,k)**2 + f_u(i,j,k)**2) + (f_v(i,j-1,k)**2 + f_v(i,j,k)**2) )
      saltT = saltT + 1.0e-3 * f_S(i,j,k) * Rho0_m*h_m(i,j,k)*area
      heatT = heatT + Cp_m * f_T(i,j,k) * Rho0_m*h_m(i,j,k)*area
    enddo ; enddo
  enddo
  ! The depth of the fluid below an interface, and its mean over the cells, give the zero of the available energy
  Z0(nz+1) = 1000.0
  do k=nz,1,-1
    hmean = 0.0
    do j=js,je ; do i=is,ie ; hmean = hmean + sum(h_m(i,j,k:nz)) ; enddo ; enddo
    hmean = hmean / real((ie-is+1)*(je-js+1))
    Z0(k) = 1000.0 - hmean
    pe(k) = 0.0
    do j=js,je ; do i=is,ie
      dev = sum(h_m(i,j,k:nz)) - hmean
      pe(k) = pe(k) + 0.5*Rho0_m*gp(k)*area*dev**2
    enddo ; enddo
  enddo
  pe(nz+1) = 0.0
  cfl_t = 0.0
  do k=1,nz
    do j=js,je ; do I1=fx%G%IscB,fx%G%IecB
      cfl_t = max(cfl_t, abs(f_u(I1,j,k))*dt_m/dx)
    enddo ; enddo
    do J1=fx%G%JscB,fx%G%JecB ; do i=is,ie
      cfl_t = max(cfl_t, abs(f_v(i,J1,k))*dt_m/(fx%G%dyCv(i,J1)*fx%US%L_to_m))
    enddo ; enddo
  enddo
  mt = sum(mass_lay)

  call chk(error, ncid, "Mass_lay", mass_lay)
  call chk(error, ncid, "Mass", [mt])
  call chk(error, ncid, "KE", ke_lay)
  call chk(error, ncid, "APE", pe)
  call chk(error, ncid, "En", [sum(ke_lay) + sum(pe)])
  call chk(error, ncid, "H0", Z0)
  call chk(error, ncid, "Mass_chg", [0.0])
  call chk(error, ncid, "Mass_anom", [0.0])
  call chk(error, ncid, "max_CFL_trans", [cfl_t])
  call chk(error, ncid, "max_CFL_lin", [cfl_t])
  call chk(error, ncid, "Salt", [saltT])
  call chk(error, ncid, "Heat", [heatT])
  call chk(error, ncid, "Salt_chg", [0.0])
  call chk(error, ncid, "Heat_chg", [0.0])
  call chk(error, ncid, "Salt_anom", [0.0])
  call chk(error, ncid, "Heat_anom", [0.0])
  call chk(error, ncid, "Ntrunc", [0.0])
  ierr = nf90_close(ncid)
  call test_fixture_end(fx)
end subroutine test_totals

!> Check the anomalies in the budgets of mass, salt and heat, which are the changes of the totals between outputs
!! less the net input through the surface that accumulate_net_input found since the last output.
!!
!! The cells have different areas.  The first output is at the start time.  Then the thicknesses are increased, the
!! net input through the surface is accumulated by two calls with different time steps, and a second output is written
!! one day later.  The thicknesses are then increased again with another pattern, the net input is accumulated once
!! more, and a third output is written one day after the second.  The module does not write a record at a call
!! between the first two times, when the model time is before the next time of output.  The changes and the inputs of
!! each output are those since the previous output, so the totals of the previous output must be updated and the
!! inputs reset at each output.  The expected net input of water of a call is the area, the time step and the sum of
!! the fluxes of each of the fields of water.  The input of heat of a call is that of the radiation, latent and
!! sensible heat, the heat of the fresh water at the sea surface temperature and the added heat, all times the time
!! step, and the frazil heat, which is added at every call.  The input of salt is 1000 times the flux of salt, in ppt
!! kg.  The changes in the totals are those of the added mass at the original temperature and salinity.
subroutine test_budgets(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(sum_output_CS), pointer :: CS => NULL()
  type(tracer_flow_control_CS), pointer :: tfc => NULL()
  type(thermo_var_ptrs) :: tv
  type(forcing) :: fl
  type(surface) :: sfc
  real, allocatable :: h_m(:,:,:) ! The initial layer thicknesses [m]
  real, allocatable :: u(:,:,:)   ! The zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)   ! The meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: h(:,:,:), h2(:,:,:), h3(:,:,:) ! The layer thicknesses of the three outputs [H ~> m or kg m-2]
  real, allocatable :: areaT0(:,:)  ! The original cell areas of the grid [L2 ~> m2]
  real, allocatable :: IareaT0(:,:) ! The original inverse cell areas of the grid [L-2 ~> m-2]
  real, allocatable, target :: Tt(:,:,:) ! The temperature [C ~> degC]
  real, allocatable, target :: St(:,:,:) ! The salinity [S ~> ppt]
  real, allocatable, target :: frz(:,:)  ! The frazil heat [Q R Z ~> J m-2]
  real :: area     ! The area of a cell [m2]
  real :: dM       ! The mass added to a layer of a cell [kg]
  real :: dh       ! The thickness added to a layer of a cell [m]
  real :: fw_rate  ! The net input of fresh water per unit time [kg s-1]
  real :: heat_rate ! The net input of heat per unit time, without the frazil heat [W]
  real :: heat_frz ! The frazil heat that is added at each call [J]
  real :: salt_rate ! The net input of salt per unit time [ppt kg s-1]
  real :: mass(3)  ! The total masses of the three outputs [kg]
  real :: chg_mass(2), chg_salt(2), chg_heat(2) ! The changes of mass [kg], of salt [ppt kg] and of heat [J]
                   ! between the outputs
  real :: fw_in(2), salt_in(2), heat_in(2) ! The net inputs of water [kg], salt [ppt kg] and heat [J]
                   ! between the outputs
  real :: SST, fw, sw, lw, lat, sens, hadd, salf ! The base values of the sea surface temperature [degC], of the
                   ! fluxes of water [kg m-2 s-1], heat [W m-2] and salt [kg m-2 s-1]
  integer, target :: ntrunc
  integer :: i, j, k, m, is, ie, js, je, nz, ncid, ierr
  real, parameter :: dt_in(3) = [3600.0, 1800.0, 7200.0] ! The time steps of the three calls that
                   ! accumulate the fluxes [s], two before the second output and one before the third
  integer, parameter :: n_call(2) = [2, 1] ! The numbers of calls that accumulate the fluxes before the
                   ! second and the third outputs

  ntrunc = 0
  call setup(fx, "stats_budget", [character(len=60) :: 'WRITE_STOCKS = True'], h_m, u, v, h, CS, tfc, ntrunc, &
             areaT0, IareaT0)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  allocate(Tt(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz), St(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,nz))
  do k=1,nz ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    Tt(i,j,k) = f_T(i,j,k) * fx%US%degC_to_C ; St(i,j,k) = f_S(i,j,k) * fx%US%ppt_to_S
  enddo ; enddo ; enddo
  tv%T => Tt ; tv%S => St ; tv%C_p = Cp_m * fx%US%J_kg_to_Q * fx%US%C_to_degC
  allocate(frz(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  tv%frazil => frz
  allocate(sfc%SST(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed))
  allocate(fl%evap, fl%lprec, fl%fprec, fl%vprec, fl%lrunoff, fl%lrunoff_glc, fl%frunoff, fl%frunoff_glc, &
           mold=frz)
  allocate(fl%sw, fl%lw, fl%latent, fl%sens, fl%heat_added, fl%salt_flux, mold=frz)
  SST = 12.0 ; fw = 3.5e-5 ; sw = 120.0 ; lw = -60.0 ; lat = -30.0 ; sens = -5.0 ; hadd = 7.0 ; salf = 1.0e-6
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    sfc%SST(i,j) = (SST + 0.1*real(i)) * fx%US%degC_to_C
    fl%evap(i,j) = -2.0e-5*f_g(i,j) * fx%US%kg_m2s_to_RZ_T
    fl%lprec(i,j) = 3.0e-5*f_g(i,j) * fx%US%kg_m2s_to_RZ_T
    fl%vprec(i,j) = 1.0e-5*f_g(i,j) * fx%US%kg_m2s_to_RZ_T
    fl%fprec(i,j) = 0.5e-5*f_g(i,j) * fx%US%kg_m2s_to_RZ_T
    fl%lrunoff(i,j) = 0.2e-5*f_g(i,j) * fx%US%kg_m2s_to_RZ_T
    fl%lrunoff_glc(i,j) = 0.1e-5*f_g(i,j) * fx%US%kg_m2s_to_RZ_T
    fl%frunoff(i,j) = 0.3e-5*f_g(i,j) * fx%US%kg_m2s_to_RZ_T
    fl%frunoff_glc(i,j) = 0.4e-5*f_g(i,j) * fx%US%kg_m2s_to_RZ_T
    fl%sw(i,j) = sw*f_g(i,j) * fx%US%W_m2_to_QRZ_T ; fl%lw(i,j) = lw*f_g(i,j) * fx%US%W_m2_to_QRZ_T
    fl%latent(i,j) = lat*f_g(i,j) * fx%US%W_m2_to_QRZ_T ; fl%sens(i,j) = sens*f_g(i,j) * fx%US%W_m2_to_QRZ_T
    fl%heat_added(i,j) = hadd*f_g(i,j) * fx%US%W_m2_to_QRZ_T
    fl%salt_flux(i,j) = salf*f_g(i,j) * fx%US%kg_m2s_to_RZ_T
    ! The frazil heat is in J m-2, which is Q R Z in internal units
    frz(i,j) = 2.0e3*f_g(i,j) * fx%US%J_kg_to_Q * fx%US%kg_m3_to_R * fx%US%m_to_Z
  enddo ; enddo

  allocate(h2, h3, mold=h)
  do k=1,nz ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    h2(i,j,k) = h(i,j,k) + dh_budget(1, i, j, k) * fx%GV%m_to_H
    h3(i,j,k) = h2(i,j,k) + dh_budget(2, i, j, k) * fx%GV%m_to_H
  enddo ; enddo ; enddo

  call write_energy(u, v, h, tv, set_time(0), 0, fx%G, fx%GV, fx%US, CS, tfc)
  ! Nothing is written at a time between the outputs
  call write_energy(u, v, h, tv, set_time(43200), 1, fx%G, fx%GV, fx%US, CS, tfc)
  call accumulate_net_input(fl, sfc, tv, dt_in(1)*fx%US%s_to_T, fx%G, fx%US, CS)
  call accumulate_net_input(fl, sfc, tv, dt_in(2)*fx%US%s_to_T, fx%G, fx%US, CS)
  call write_energy(u, v, h2, tv, set_time(86400), 2, fx%G, fx%GV, fx%US, CS, tfc)
  call accumulate_net_input(fl, sfc, tv, dt_in(3)*fx%US%s_to_T, fx%G, fx%US, CS)
  call write_energy(u, v, h3, tv, set_time(172800), 3, fx%G, fx%GV, fx%US, CS, tfc)
  call MOM_sum_output_end(CS)

  mass(:) = 0.0 ; chg_mass(:) = 0.0 ; chg_salt(:) = 0.0 ; chg_heat(:) = 0.0
  fw_rate = 0.0 ; heat_rate = 0.0 ; heat_frz = 0.0 ; salt_rate = 0.0
  do j=js,je ; do i=is,ie
    area = fx%G%areaT(i,j) * fx%US%L_to_m**2
    ! The net input of fresh water of this cell is the sum of its fluxes
    fw_rate = fw_rate + area*f_g(i,j)*fw
    heat_rate = heat_rate + area*f_g(i,j)*((sw + lw) + (lat + sens) + hadd) &
                          + Cp_m*(SST + 0.1*real(i))*(area*f_g(i,j)*fw)
    heat_frz = heat_frz + area*2.0e3*f_g(i,j)
    salt_rate = salt_rate + area*f_g(i,j)*1000.0*salf
    do k=1,nz
      mass(1) = mass(1) + Rho0_m*h_m(i,j,k)*area
      dh = 0.0
      do m=1,2
        dh = dh + dh_budget(m, i, j, k)
        mass(m+1) = mass(m+1) + Rho0_m*(h_m(i,j,k) + dh)*area
        dM = Rho0_m*area*dh_budget(m, i, j, k)
        chg_mass(m) = chg_mass(m) + dM
        chg_salt(m) = chg_salt(m) + f_S(i,j,k)*dM
        chg_heat(m) = chg_heat(m) + Cp_m*f_T(i,j,k)*dM
      enddo
    enddo
  enddo ; enddo
  fw_in(1) = (dt_in(1) + dt_in(2))*fw_rate ; fw_in(2) = dt_in(3)*fw_rate
  salt_in(1) = (dt_in(1) + dt_in(2))*salt_rate ; salt_in(2) = dt_in(3)*salt_rate
  heat_in(1) = (dt_in(1) + dt_in(2))*heat_rate + real(n_call(1))*heat_frz
  heat_in(2) = dt_in(3)*heat_rate + real(n_call(2))*heat_frz
  fx%G%areaT(:,:) = areaT0(:,:) ; fx%G%IareaT(:,:) = IareaT0(:,:)

  ierr = nf90_open("stats_budget.stats.nc", nf90_nowrite, ncid)
  if (ierr /= nf90_noerr) ierr = nf90_open("stats_budget.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, .true., more="the stats file can be opened")
  if (ierr /= nf90_noerr) then ; call test_fixture_end(fx) ; return ; endif
  call check_var_n(error, ncid, "Mass", 3)
  call chk(error, ncid, "Mass", mass)
  call chk(error, ncid, "Mass_chg", [0.0, chg_mass])
  call chk(error, ncid, "Mass_anom", [0.0, chg_mass - fw_in])
  call chk(error, ncid, "Salt_chg", [0.0, 1.0e-3*chg_salt])
  call chk(error, ncid, "Salt_anom", [0.0, 1.0e-3*(chg_salt - salt_in)])
  call chk(error, ncid, "Heat_chg", [0.0, chg_heat])
  call chk(error, ncid, "Heat_anom", [0.0, chg_heat - heat_in])
  ierr = nf90_close(ncid)
  call test_fixture_end(fx)
end subroutine test_budgets

!> The thickness that is added to a layer before the second (m=1) or the third (m=2) output of the test of the
!! budgets [m]
real function dh_budget(m, i, j, k)
  integer, intent(in) :: m !< The interval between outputs
  integer, intent(in) :: i !< The zonal index
  integer, intent(in) :: j !< The meridional index
  integer, intent(in) :: k !< The layer
  if (m == 1) then
    dh_budget = 0.01*(1.0 + 0.1*real(i))
  else
    dh_budget = 0.02*(1.0 + 0.05*real(j)) + 0.003*real(k)
  endif
end function dh_budget

!> Check that a variable has the expected number of records in the file
subroutine check_var_n(error, ncid, name, n_expect)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  integer,          intent(in) :: ncid !< The netCDF file
  character(len=*), intent(in) :: name !< The name of the variable
  integer,          intent(in) :: n_expect !< The expected number of values
  real, allocatable :: values(:) ! The values in the file [a]
  integer :: n ! The number of values in the file

  call read_var(ncid, name, values, n)
  call check(error, n, n_expect, more="number of records of "//trim(name)//" in the stats file")
end subroutine check_var_n

!> Check the times at which records are written when the interval between outputs starts at 0.1875 day and doubles
!! with each output until the sequence reaches the end of the first regular interval of one day.
!!
!! The model calls write_energy every half hour for three and a half days.  The first call writes and sets the next
!! output a first interval later.  At each output the module adds the interval to the time of that output and then
!! doubles the interval, so the outputs are at 0.1875 day, then 0.1875 + 0.1875 = 0.375 day and 0.375 + 0.375 = 0.75
!! day.  The next one, 0.75 + 0.75 = 1.5 days, would be past the end of the geometric sequence at the end of the first
!! regular interval, 1 day, so the output is at 1 day, and the later outputs are every day.
subroutine test_geometric(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_output_times(error, "stats_geometric", [character(len=60) :: 'ENERGYSAVEDAYS_GEOMETRIC = 0.1875'], &
                          0, 1800, 302400, [0.0, 0.1875, 0.375, 0.75, 1.0, 2.0, 3.0])
end subroutine test_geometric

!> Check the times of the output with a geometric interval when the first call is after the start time.
!!
!! The first call, at 1.25 days with the start at 0, writes, and the geometric sequence starts there with an interval
!! of 0.125 day, so the outputs are at 1.375, 1.5 and 1.75 days.  The next one, 1.75 + 0.5 = 2.25 days, would be past
!! the end of the geometric sequence, which is the end of the regular interval of the first call, at 2 days.  Then
!! the outputs are every day.
subroutine test_geometric_late(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_output_times(error, "stats_geometric_late", [character(len=60) :: 'ENERGYSAVEDAYS_GEOMETRIC = 0.125'], &
                          108000, 3600, 302400, [1.25, 1.375, 1.5, 1.75, 2.0, 3.0])
end subroutine test_geometric_late

!> Check the times of the output without a geometric interval when the first call is after the start time.  The
!! first call, at 0.25 day, writes, and the later outputs are at whole days after the start time.
subroutine test_times_late(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_output_times(error, "stats_times_late", [character(len=60) :: ], &
                          21600, 3600, 216000, [0.25, 1.0, 2.0])
end subroutine test_times_late

!> Check the times of the output when the calls are 7 hours apart, so that they do not fall on the times of output.
!! The output is written at the first call that is not before the time of output (less a second), and the next time
!! of output is the next whole day after the previous time of output, not after the call that wrote.  The records are
!! at 0, 28, 49 and 77 hours.
subroutine test_times_uneven(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_output_times(error, "stats_times_uneven", [character(len=60) :: ], &
                          0, 25200, 302400, [0.0, 28.0/24.0, 49.0/24.0, 77.0/24.0])
end subroutine test_times_uneven

!> Check the times of the output when the forcing time step is given.  The output is written at the first call that
!! is within half of the forcing time step, 1600 s, of the time of output.  With calls every 43000 s, the calls at
!! 86000 s and 172000 s are within 800 s of the outputs at 1 and 2 days (the second exactly at that distance), and
!! write, while without the forcing time step the first of them would not.
subroutine test_times_forcing(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_output_times(error, "stats_times_forcing", [character(len=60) :: ], &
                          0, 43000, 215000, [0.0, 86000.0/86400.0, 172000.0/86400.0], dt_forcing_s=1600)
end subroutine test_times_forcing

!> Call write_energy at regular times with a model without thermodynamics, starting at time 0, and check the times
!! of the records of the stats file.  When the first call is after the start time, the module appends to an existing
!! file, so any file from an earlier run is deleted first.
subroutine check_output_times(error, name, params, t_first, dt_call, t_last, expected, dt_forcing_s)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=*),  intent(in) :: name        !< The name of the test, which is also the name of the file
  character(len=*),  intent(in) :: params(:)   !< Lines of MOM_input text for this test, in addition to those of
                                               !! a model without thermodynamics and with ENERGYSAVEDAYS = 1
  integer,           intent(in) :: t_first     !< The time of the first call [s]
  integer,           intent(in) :: dt_call     !< The time between the calls [s]
  integer,           intent(in) :: t_last      !< The time after which there are no more calls [s]
  real,              intent(in) :: expected(:) !< The expected times of the records [day]
  integer, optional, intent(in) :: dt_forcing_s !< The forcing time step that is given to write_energy [s]
  type(test_fixture_type) :: fx
  type(sum_output_CS), pointer :: CS => NULL()
  type(tracer_flow_control_CS), pointer :: tfc => NULL()
  type(thermo_var_ptrs) :: tv
  real, allocatable :: h_m(:,:,:) ! The layer thicknesses [m]
  real, allocatable :: u(:,:,:)   ! The zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)   ! The meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: h(:,:,:)   ! The layer thicknesses [H ~> m or kg m-2]
  integer, target :: ntrunc
  integer :: n, t, ncid, ierr, unit, ios

  ! Remove the files of an earlier run, to which the module would append
  open(newunit=unit, file=trim(name)//".nc", status="old", iostat=ios)
  if (ios == 0) close(unit, status="delete")
  open(newunit=unit, file=trim(name), status="old", iostat=ios)
  if (ios == 0) close(unit, status="delete")

  ntrunc = 0
  call setup(fx, name, [character(len=60) :: 'ENERGYSAVEDAYS = 1.0', 'ENABLE_THERMODYNAMICS = False', &
             'CALCULATE_APE = False', params], h_m, u, v, h, CS, tfc, ntrunc)
  n = 0 ; t = t_first
  do while (t <= t_last)
    if (present(dt_forcing_s)) then
      call write_energy(u, v, h, tv, set_time(t), n, fx%G, fx%GV, fx%US, CS, tfc, dt_forcing=set_time(dt_forcing_s))
    else
      call write_energy(u, v, h, tv, set_time(t), n, fx%G, fx%GV, fx%US, CS, tfc)
    endif
    n = n + 1 ; t = t + dt_call
  enddo
  call MOM_sum_output_end(CS)

  ierr = nf90_open(trim(name)//".nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, .true., more="the stats file of "//trim(name)//" can be opened")
  if (ierr /= nf90_noerr) then ; call test_fixture_end(fx) ; return ; endif
  call check_var_n(error, ncid, "Mass", size(expected))
  call chk(error, ncid, "Time", expected)
  ierr = nf90_close(ncid)
  call test_fixture_end(fx)
end subroutine check_output_times

!> Check the two CFL numbers when the flow is through a single face, a different face with a different sign for
!! each of five outputs, and the inverse areas of the cells and the inverse distances between the cell centers vary.
!!
!! The transport-based number is |u| dt dy_Cu / area of the cell upwind of the face, and the linear one is
!! |u| dt / dxCu, and similarly for the meridional flow.  The flows are eastward through the last zonal face of a row,
!! westward through the first zonal face (on the western edge of the domain), northward and southward through
!! interior meridional faces, as the open face lengths dx_Cv are zero at the southern and northern walls, and
!! southward through a meridional face on the southern wall, where only the linear number is not zero.
subroutine test_cfl(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(sum_output_CS), pointer :: CS => NULL()
  type(tracer_flow_control_CS), pointer :: tfc => NULL()
  type(thermo_var_ptrs) :: tv
  real, allocatable :: h_m(:,:,:) ! The layer thicknesses [m]
  real, allocatable :: u(:,:,:)   ! The zonal velocity [L T-1 ~> m s-1]
  real, allocatable :: v(:,:,:)   ! The meridional velocity [L T-1 ~> m s-1]
  real, allocatable :: h(:,:,:)   ! The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: IareaT0(:,:) ! The original inverse cell areas of the grid [L-2 ~> m-2]
  real, allocatable :: IdxCu0(:,:)  ! The original inverse zonal distances at u-points [L-1 ~> m-1]
  real, allocatable :: IdyCv0(:,:)  ! The original inverse meridional distances at v-points [L-1 ~> m-1]
  real :: cfl_trans(5) ! The expected transport-based CFL numbers of the outputs [nondim]
  real :: cfl_lin(5)   ! The expected linear CFL numbers of the outputs [nondim]
  real :: vel          ! The speed through the face of an output [m s-1]
  real :: dist         ! The distance that the flow travels in a time step [L ~> m]
  integer :: face_i(5), face_j(5), face_k(5) ! The indices of the face with flow of each output
  integer :: up_i(5), up_j(5)                ! The indices of the cell upwind of that face
  logical :: zonal(5)  ! True if the flow of an output is through a zonal face
  integer, target :: ntrunc
  integer :: i, j, m, ncid, ierr

  ntrunc = 0
  call setup(fx, "stats_cfl", [character(len=60) :: 'ENABLE_THERMODYNAMICS = False', 'CALCULATE_APE = False'], &
             h_m, u, v, h, CS, tfc, ntrunc)
  allocate(IareaT0, source=fx%G%IareaT) ; allocate(IdxCu0, source=fx%G%IdxCu) ; allocate(IdyCv0, source=fx%G%IdyCv)
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    fx%G%IareaT(i,j) = IareaT0(i,j) * (1.0 + 0.1*real(i) + 0.07*real(j))
  enddo ; enddo
  do j=fx%G%jsd,fx%G%jed ; do I=fx%G%IsdB,fx%G%IedB
    fx%G%IdxCu(I,j) = IdxCu0(I,j) * (0.5 + 0.03*real(I) + 0.02*real(j))
  enddo ; enddo
  do J=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    fx%G%IdyCv(i,J) = IdyCv0(i,J) * (0.6 + 0.02*real(i) + 0.04*real(J))
  enddo ; enddo

  ! Eastward through the last zonal face, westward through the first one, northward and southward through interior
  ! meridional faces and southward through a face on the southern wall.
  zonal(:) = [.true., .true., .false., .false., .false.]
  face_i(:) = [fx%G%IecB, fx%G%IscB, fx%G%isc+1, fx%G%iec, fx%G%isc]
  face_j(:) = [fx%G%jsc, fx%G%jec, fx%G%jsc, fx%G%jsc+1, fx%G%JscB]
  face_k(:) = [2, fx%GV%ke, 1, 3, 4]
  up_i(:) = [fx%G%IecB, fx%G%IscB+1, fx%G%isc+1, fx%G%iec, fx%G%isc]
  up_j(:) = [fx%G%jsc, fx%G%jec, fx%G%jsc, fx%G%jsc+2, fx%G%JscB+1]
  do m=1,5
    vel = 0.05 * real(m)
    dist = vel * dt_m * fx%US%m_to_L
    if (zonal(m)) then
      cfl_trans(m) = dist * (fx%G%dy_Cu(face_i(m),face_j(m)) * fx%G%IareaT(up_i(m),up_j(m)))
      cfl_lin(m) = dist * fx%G%IdxCu(face_i(m),face_j(m))
    else
      cfl_trans(m) = dist * (fx%G%dx_Cv(face_i(m),face_j(m)) * fx%G%IareaT(up_i(m),up_j(m)))
      cfl_lin(m) = dist * fx%G%IdyCv(face_i(m),face_j(m))
    endif
    u(:,:,:) = 0.0 ; v(:,:,:) = 0.0
    if (m == 1) u(face_i(m),face_j(m),face_k(m)) = vel * fx%US%m_s_to_L_T
    if (m == 2) u(face_i(m),face_j(m),face_k(m)) = -vel * fx%US%m_s_to_L_T
    if (m == 3) v(face_i(m),face_j(m),face_k(m)) = vel * fx%US%m_s_to_L_T
    if (m >= 4) v(face_i(m),face_j(m),face_k(m)) = -vel * fx%US%m_s_to_L_T
    call write_energy(u, v, h, tv, set_time(86400*(m-1)), m-1, fx%G, fx%GV, fx%US, CS, tfc)
  enddo
  call MOM_sum_output_end(CS)
  fx%G%IareaT(:,:) = IareaT0(:,:) ; fx%G%IdxCu(:,:) = IdxCu0(:,:) ; fx%G%IdyCv(:,:) = IdyCv0(:,:)
  ! The northward and southward flows through interior faces must have nonzero transport-based numbers
  call check(error, (cfl_trans(3) > 0.0) .and. (cfl_trans(4) > 0.0), .true., &
             more="the interior meridional faces of the CFL test are open")

  ierr = nf90_open("stats_cfl.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, .true., more="the stats file can be opened")
  if (ierr /= nf90_noerr) then ; call test_fixture_end(fx) ; return ; endif
  call check_var_n(error, ncid, "Mass", 5)
  call chk(error, ncid, "max_CFL_trans", cfl_trans)
  call chk(error, ncid, "max_CFL_lin", cfl_lin)
  ierr = nf90_close(ncid)
  call test_fixture_end(fx)
end subroutine test_cfl

!> Check a model with no temperature or salinity and no calculation of the available potential energy.
!!
!! Then there are no variables of salt and heat in the file, the potential energy and the zero depths are zero, and
!! the energy is the kinetic energy of the layers, which is a quarter of the mass of each cell times the sum of the
!! squares of the velocities on its four faces.  The total mass is Rho0 times the sum of the volume of the cells.
subroutine test_simple(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(sum_output_CS), pointer :: CS => NULL()
  type(tracer_flow_control_CS), pointer :: tfc => NULL()
  type(thermo_var_ptrs) :: tv
  real, allocatable :: h_m(:,:,:), u(:,:,:), v(:,:,:), h(:,:,:), vals(:)
  integer, target :: ntrunc
  integer :: i, j, k, is, ie, js, je, nz, ncid, ierr, n
  real :: area, mt, ke_lay(5), mass_lay(5)

  ntrunc = 0
  call setup(fx, "stats_simple", [character(len=60) :: 'ENABLE_THERMODYNAMICS = False', 'CALCULATE_APE = False', &
             'ENERGYSAVEDAYS = 0.5'], h_m, u, v, h, CS, tfc, ntrunc)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  call write_energy(u, v, h, tv, set_time(0), 0, fx%G, fx%GV, fx%US, CS, tfc)
  call write_energy(u, v, h, tv, set_time(21600), 1, fx%G, fx%GV, fx%US, CS, tfc)
  call write_energy(u, v, h, tv, set_time(43200), 2, fx%G, fx%GV, fx%US, CS, tfc)
  call MOM_sum_output_end(CS)

  area = fx%G%areaT(is,js) * fx%US%L_to_m**2
  mass_lay(:) = 0.0 ; ke_lay(:) = 0.0
  do k=1,nz ; do j=js,je ; do i=is,ie
    mass_lay(k) = mass_lay(k) + Rho0_m*h_m(i,j,k)*area
    ke_lay(k) = ke_lay(k) + 0.25*Rho0_m*h_m(i,j,k)*area * ( &
        (f_u(i-1,j,k)**2 + f_u(i,j,k)**2) + (f_v(i,j-1,k)**2 + f_v(i,j,k)**2) )
  enddo ; enddo ; enddo
  mt = sum(mass_lay)

  ierr = nf90_open("stats_simple.stats.nc", nf90_nowrite, ncid)
  if (ierr /= nf90_noerr) ierr = nf90_open("stats_simple.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, .true., more="the stats file can be opened")
  if (ierr /= nf90_noerr) then ; call test_fixture_end(fx) ; return ; endif
  call check_var_n(error, ncid, "Mass", 2)
  call chk(error, ncid, "Mass", [mt, mt])
  call chk(error, ncid, "KE", [ke_lay, ke_lay])
  call chk(error, ncid, "En", [sum(ke_lay), sum(ke_lay)])
  call chk(error, ncid, "APE", [(0.0, i=1,2*(nz+1))])
  call chk(error, ncid, "H0", [(0.0, i=1,2*(nz+1))])
  call chk(error, ncid, "Mass_chg", [0.0, 0.0])
  call read_var(ncid, "Salt", vals, n)
  call check(error, n < 0, .true., more="there is no salt in the file without thermodynamics")
  ierr = nf90_close(ncid)
  call test_fixture_end(fx)
end subroutine test_simple

end module MOM_sum_output_tests
