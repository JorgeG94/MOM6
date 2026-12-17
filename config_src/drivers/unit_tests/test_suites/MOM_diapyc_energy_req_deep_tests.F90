! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the diapycnal mixing energy requirement calculation in MOM_diapyc_energy_req with a column of eight
!! layers.  The rate of energy use that the module returns is the sum over the interfaces of the top-down ordering
!! of the mixing, which these tests check with diffusion at every depth of the column.  The bottom-up, center-last
!! and halves orderings are only seen through the debugging diagnostics of the module, so a separate test, which
!! runs in a program of its own, reads them back from the diagnostic file.
!!
!! The tests use a linear equation of state, rho = 1000 - 0.2 T + 0.8 S, and layers that are 100 m thick.  When the
!! diffusivity is non-zero at a single interior interface only the two layers next to it mix, and the energy has a
!! closed form, from pair_energy in MOM_diapyc_energy_req_test_utils.  When the diffusivity is non-zero at adjacent
!! interfaces, the implicit mixing at one interface changes the layers that mix at the next one, so the energy is
!! found instead from a direct solution of the tridiagonal equations of the implicit diffusion of the column.
module MOM_diapyc_energy_req_deep_tests

use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : read_var
use MOM_diapyc_energy_req, only : diapyc_energy_req_CS, diapyc_energy_req_init, diapyc_energy_req_end
use MOM_diapyc_energy_req_test_utils, only : pair_energy, column_energy, dz_m, dt_s, drho_dT, drho_dS, rho_ref
use MOM_EOS, only : EOS_type, EOS_init
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, fail
use MOM_time_manager, only : time_type, set_time
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_ordering_tests, ordering_diagnostics
public :: collect_kd_units_tests, kd_units_diagnostics

!> The layer temperatures of a column with mixing at three adjacent interfaces [degC]
real, parameter :: T_adj(8) = [10.0, 8.0, 6.0, 6.0, 6.0, 12.0, 8.0, 8.0]
!> The interface diffusivities of the column with mixing at three adjacent interfaces [m2 s-1]
real, parameter :: Kd_adj(9) = [0.0, 1.0e-2, 1.0e-2, 3.0e-3, 0.0, 0.0, 0.0, 0.0, 0.0]

!> The reason that the check of the diffusivity diagnostic fails
character(len=*), parameter :: issue_enreq_kd = " (#235: MOM_diapyc_energy_req.F90 L1076-1077 " // &
    "registers EnReqTest_Kd with conversion=US%Z2_T_to_m2_s, but the Kd that L844 posts is in [H Z T-1 ~> " // &
    "m2 s-1 or kg m-1 s-1], so the conversion should be GV%HZ_T_to_m2_s)"

contains

!> Collect the tests of the energy requirement calculation in a deep column
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("mixing across any one interface of eight layers matches a hand calculation", &
                         test_any_interface), &
            new_unittest("mixing across two separated interfaces of eight layers is the sum of the two", &
                         test_two_interfaces), &
            new_unittest("mixing across adjacent interfaces matches a direct tridiagonal solution", &
                         test_adjacent_interfaces) ]
end subroutine collect_tests

!> Collect the test that reads back the energy requirements of the four orderings of the mixing, which has to run in
!! a program of its own, as the diagnostics manager is closed to write the file that is read.
subroutine collect_ordering_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("all four orderings of the mixing of adjacent interfaces give the tridiagonal energy", &
                         test_orderings) ]
end subroutine collect_ordering_tests

!> The diagnostics that the test of the orderings requests, as module:field
function ordering_diagnostics() result(fields)
  character(len=40) :: fields(4) !< The requested diagnostics

  fields = [character(len=40) :: 'ocean_model:EnReqTest_ERt', 'ocean_model:EnReqTest_ERb', &
            'ocean_model:EnReqTest_ERc', 'ocean_model:EnReqTest_ERh']
end function ordering_diagnostics

!> Collect the test that reads back the diffusivity diagnostic, which has to run in a program of its own, as the
!! diagnostics manager is closed to write the file that is read.
subroutine collect_kd_units_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("the diffusivity and coupling diagnostics are written in MKS units", test_kd_units) ]
end subroutine collect_kd_units_tests

!> The diagnostics that the test of the diffusivity units requests, as module:field
function kd_units_diagnostics() result(fields)
  character(len=40) :: fields(2) !< The requested diagnostics

  fields = [character(len=40) :: 'ocean_model:EnReqTest_Kd', 'ocean_model:EnReqTest_Kddt']
end function kd_units_diagnostics

!> Set up the module and the equation of state for a test of an eight-layer column
subroutine begin(fx, EOS, CS, name, ht_scaling)
  type(test_fixture_type),    intent(inout) :: fx   !< The model setup
  type(EOS_type),             intent(inout) :: EOS  !< The equation of state
  type(diapyc_energy_req_CS), pointer       :: CS   !< The control structure of the module
  character(len=*),           intent(in)    :: name !< The name of the test
  character(len=*),           intent(in)    :: ht_scaling !< The value of ENERGY_REQ_COL_HT_SCALING

  call test_fixture_init(fx, name, ([character(len=60) :: 'EQN_OF_STATE = "LINEAR"', &
                         'ENERGY_REQ_COL_HT_SCALING = '//ht_scaling]))
  nullify(CS)
  call diapyc_energy_req_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, CS)
  call EOS_init(fx%PF, EOS, fx%US)
end subroutine begin

!> The rate of energy use [W m-2] by implicit diffusion of temperature in a column of equal layers with a salinity
!! of 35 ppt, without the column height correction, from a direct solution of the tridiagonal equations
!!   (h + Kddt_h(K) + Kddt_h(K+1)) Tf(k) - Kddt_h(K) Tf(k-1) - Kddt_h(K+1) Tf(k+1) = h T0(k)
!! with the Thomas algorithm, and the sum over the layers of the mass, times the pressure at the layer center, times
!! the change in specific volume.  The diffusivities at the top and bottom interfaces are not used.
real function tridiag_energy(fx, T_m, Kd_m2s)
  type(test_fixture_type), intent(in) :: fx        !< The model setup
  real,                    intent(in) :: T_m(:)    !< The initial layer temperatures [degC]
  real,                    intent(in) :: Kd_m2s(:) !< The diffusivity at the interfaces [m2 s-1]
  ! Local variables
  real :: Kddt_h(size(Kd_m2s)) ! The diffusivity times the time step over the layer thickness [m]
  real :: c_prime(size(T_m)) ! The upper diagonal of the eliminated system, over its diagonal [nondim]
  real :: Th_prime(size(T_m)) ! The right hand side of the eliminated system, over its diagonal [degC]
  real :: Tf(size(T_m)) ! The final layer temperatures [degC]
  real :: pivot ! The diagonal of the eliminated system [m]
  real :: g_rho ! The gravitational acceleration times the Boussinesq reference density [Pa m-1]
  real :: mass ! The mass of a layer [kg m-2]
  real :: p_lay ! The pressure at the center of a layer [Pa]
  real :: dSV_dT ! The derivative of specific volume with temperature [m3 kg-1 degC-1]
  real :: PE ! The change in potential energy [J m-2]
  integer :: k, nz ! A layer index and the number of layers

  nz = size(T_m)
  Kddt_h(:) = 0.0
  do K=2,nz ; Kddt_h(K) = (dt_s * Kd_m2s(K)) / dz_m ; enddo

  ! Eliminate the lower diagonal going down the column.
  pivot = dz_m + Kddt_h(2)
  c_prime(1) = -Kddt_h(2) / pivot
  Th_prime(1) = (dz_m * T_m(1)) / pivot
  do k=2,nz
    pivot = (dz_m + (Kddt_h(K) + Kddt_h(K+1))) + Kddt_h(K) * c_prime(k-1)
    c_prime(k) = -Kddt_h(K+1) / pivot
    Th_prime(k) = (dz_m * T_m(k) + Kddt_h(K) * Th_prime(k-1)) / pivot
  enddo
  ! Substitute back up the column.
  Tf(nz) = Th_prime(nz)
  do k=nz-1,1,-1 ; Tf(k) = Th_prime(k) - c_prime(k) * Tf(k+1) ; enddo

  g_rho = (fx%GV%g_Earth * (fx%US%L_to_m**2 * fx%US%m_to_Z * fx%US%s_to_T**2)) * (fx%GV%Rho0 * fx%US%R_to_kg_m3)
  mass = fx%GV%Rho0 * fx%US%R_to_kg_m3 * dz_m
  PE = 0.0
  do k=1,nz
    p_lay = g_rho * ((real(k) - 0.5) * dz_m)
    dSV_dT = -drho_dT / ((rho_ref + drho_dT * T_m(k)) + drho_dS * 35.0)**2
    PE = PE + (mass * p_lay) * (dSV_dT * (Tf(k) - T_m(k)))
  enddo
  tridiag_energy = PE / dt_s
end function tridiag_energy

!> Diffusion across any one interface of a stable column of eight layers, with and without the column height
!! correction, is the energy of mixing the two layers next to the interface.  With the full column height
!! correction the energy of mixing a given pair of layers does not depend on its depth, as the pressure work of
!! the change in the height of the column is taken out.
subroutine test_any_interface(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(EOS_type) :: EOS ! The equation of state
  type(diapyc_energy_req_CS), pointer :: CS ! The control structure
  real :: T(8), Kd(9), E ! The layer temperatures [degC], diffusivities [m2 s-1] and energy requirement [W m-2]
  real :: E_first ! The energy requirement for the interface below the first layer [W m-2]
  real :: ht_scale ! The scaling of the column height correction [nondim]
  integer :: m, n ! A layer index and the index of the scaling
  character(len=60) :: label ! A description of the case

  do n=0,1
    ht_scale = real(n)
    if (n == 0) then
      call begin(fx, EOS, CS, "er_deep_any", '0.0')
    else
      call begin(fx, EOS, CS, "er_deep_any", '1.0')
    endif
    call check(error, fx%GV%ke, 8, more="the column has eight layers")
    E_first = 0.0
    do m=1,7
      T(:) = 10.0 ; T(m+1:) = 6.0
      Kd(:) = 0.0 ; Kd(m+1) = 1.0e-2
      E = column_energy(fx, EOS, CS, T, Kd)
      write(label, '("interface below layer ",i1,", height scaling ",i1)') m, n
      call check_real(error, E, pair_energy(fx, m, 10.0, 35.0, 6.0, 35.0, 1.0e-2, ht_scale), rel=.true., &
                      thr=1.0e-8, more="mixing energy by hand, "//trim(label)//" [W m-2]")
      call check(error, E > 0.0, .true., more="a stable column needs energy to mix, "//trim(label))
      if (m == 1) E_first = E
      if (n == 1) call check_real(error, E, E_first, rel=.true., thr=1.0e-12, &
                                  more="with the full column height correction the energy does not depend on "// &
                                  "depth, "//trim(label)//" [W m-2]")
    enddo
    call diapyc_energy_req_end(CS)
    call test_fixture_end(fx)
  enddo
end subroutine test_any_interface

!> Diffusion across two interfaces that are not neighbors mixes two separate pairs of layers, so the energy that is
!! required is the sum of the energies of the two pairs.
subroutine test_two_interfaces(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(EOS_type) :: EOS ! The equation of state
  type(diapyc_energy_req_CS), pointer :: CS ! The control structure
  real :: T(8), Kd(9), E ! The layer temperatures [degC], diffusivities [m2 s-1] and energy requirement [W m-2]

  call begin(fx, EOS, CS, "er_deep_two", '0.0')
  ! Layers 1 and 2 are at 10 and 6 degC, layers 3 to 5 are at 6 degC, and layers 6 to 8 are at 12 degC and 8 degC.
  T(:) = [10.0, 6.0, 6.0, 6.0, 6.0, 12.0, 8.0, 8.0]
  Kd(:) = 0.0 ; Kd(2) = 1.0e-2 ; Kd(7) = 3.0e-3
  E = column_energy(fx, EOS, CS, T, Kd)
  call check_real(error, E, pair_energy(fx, 1, 10.0, 35.0, 6.0, 35.0, 1.0e-2, 0.0) + &
                            pair_energy(fx, 6, 12.0, 35.0, 8.0, 35.0, 3.0e-3, 0.0), rel=.true., thr=1.0e-8, &
                  more="the energy of two separate pairs is the sum of their energies [W m-2]")
  ! The direct solution of the tridiagonal equations agrees with the hand calculation for separate pairs.
  call check_real(error, E, tridiag_energy(fx, T, Kd), rel=.true., thr=1.0e-10, &
                  more="the energy of two separate pairs from a tridiagonal solution [W m-2]")
  call diapyc_energy_req_end(CS)
  call test_fixture_end(fx)
end subroutine test_two_interfaces

!> Diffusion across three adjacent interfaces, which carries the implicit mixing at each interface into the
!! next one down the column, requires the energy from a direct solution of the tridiagonal equations of the
!! implicit diffusion.  The mixing of layers 2 and 3 acts on layer 2 after it has mixed with layer 1, so the energy is
!! not the sum of the energies of the two pairs that differ in temperature (it is about 0.2% more), and the
!! interface between layers 3 and 4, which have the same initial temperature, takes energy.
subroutine test_adjacent_interfaces(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(EOS_type) :: EOS ! The equation of state
  type(diapyc_energy_req_CS), pointer :: CS ! The control structure
  real :: E ! The energy requirement [W m-2]
  real :: E_ref ! The energy requirement from the tridiagonal solution [W m-2]
  real :: E_pairs ! The sum of the energies of the two pairs of layers that differ in temperature [W m-2]

  call begin(fx, EOS, CS, "er_deep_adjacent", '0.0')
  E = column_energy(fx, EOS, CS, T_adj, Kd_adj)
  E_ref = tridiag_energy(fx, T_adj, Kd_adj)
  call check_real(error, E, E_ref, rel=.true., thr=1.0e-10, &
                  more="the energy of mixing at adjacent interfaces from a tridiagonal solution [W m-2]")
  call check_real(error, E_ref, 0.0795045481226, rel=.true., thr=1.0e-9, &
                  more="the tridiagonal energy of mixing at adjacent interfaces [W m-2]")
  E_pairs = pair_energy(fx, 1, 10.0, 35.0, 8.0, 35.0, 1.0e-2, 0.0) + &
            pair_energy(fx, 2, 8.0, 35.0, 6.0, 35.0, 1.0e-2, 0.0)
  call check(error, E > E_pairs * (1.0 + 1.0e-3), .true., more="the mixing at adjacent interfaces interacts, "// &
             "so the energy is more than the sum of the two separate pairs")
  call diapyc_energy_req_end(CS)
  call test_fixture_end(fx)
end subroutine test_adjacent_interfaces

!> The energy requirements at the interfaces of the four orderings of the mixing in the module (top-down,
!! bottom-up, center-last and halves) differ between the interfaces of a column with mixing at adjacent interfaces,
!! but their sums over the column are all the change in potential energy of the tridiagonal solution.  The columns
!! are posted with the diagnostics of the module, which are read back from the file in J m-2.  The file is written
!! in single precision, so the sums agree to about 1e-7 of the sum of their magnitudes.  The first column, with
!! mixing at interfaces 2 to 4, is the one of test_adjacent_interfaces.  Its active interfaces are at and above the
!! central interface of the center-last ordering (K = 4), so that ordering is the same as the top-down one there, and
!! the second column, at the next output time, has mixing at interfaces 3 to 7, on both sides of the center.
subroutine test_orderings(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(EOS_type) :: EOS ! The equation of state
  type(diapyc_energy_req_CS), pointer :: CS ! The control structure
  type(time_type) :: t_post(2) ! The times of the posts of the two columns
  character(len=40) :: names(4) ! The names of the diagnostics of the four orderings
  real, allocatable :: values(:) ! The energy requirements at the interfaces from the file [J m-2]
  real :: T_col(8,2) ! The layer temperatures of the two columns [degC]
  real :: Kd_col(9,2) ! The interface diffusivities of the two columns [m2 s-1]
  real :: E ! The energy requirement that is returned [W m-2]
  real :: PE_ref(2) ! The changes in potential energy of the tridiagonal solutions in a time step [J m-2]
  real :: PE_sum ! The sum over the interfaces of the energy requirements from the file [J m-2]
  real :: PE_abs ! The sum over the interfaces of the magnitudes of the energy requirements [J m-2]
  integer :: ncid, ierr ! The netCDF file and an error code
  integer :: n, nv, K, m ! An ordering index, the number of values in the file, an interface index and a column
  character(len=12) :: label ! A description of the column

  call begin(fx, EOS, CS, "er_deep_orderings", '0.0')
  call check(error, (CS%id_ERt > 0) .and. (CS%id_ERb > 0) .and. (CS%id_ERc > 0) .and. (CS%id_ERh > 0), .true., &
             more="the energy requirements of the four orderings are requested")
  T_col(:,1) = T_adj(:) ; Kd_col(:,1) = Kd_adj(:)
  T_col(:,2) = [12.0, 11.0, 10.0, 9.0, 8.0, 7.0, 6.0, 5.0]
  Kd_col(:,2) = 0.0 ; Kd_col(3:7,2) = 1.0e-2
  t_post(1) = set_time(172800) ! The end of the first output interval
  t_post(2) = set_time(259200) ! The end of the second output interval
  do m=1,2
    PE_ref(m) = tridiag_energy(fx, T_col(:,m), Kd_col(:,m)) * dt_s
    call enable_averaging(dt_s, t_post(m), fx%diag)
    E = column_energy(fx, EOS, CS, T_col(:,m), Kd_col(:,m), may_print=.true.)
    call disable_averaging(fx%diag)
    write(label, '("column ",i1)') m
    call check_real(error, E * dt_s, PE_ref(m), rel=.true., thr=1.0e-10, &
                    more="the returned energy is that of the tridiagonal solution, "//trim(label)//" [J m-2]")
  enddo
  call diag_mediator_end(t_post(2), fx%diag, end_diag_manager=.true.)

  names = [character(len=40) :: 'EnReqTest_ERt', 'EnReqTest_ERb', 'EnReqTest_ERc', 'EnReqTest_ERh']
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    do n=1,4
      call read_var(ncid, trim(names(n)), values, nv)
      if (nv /= 2 * (fx%GV%ke + 1)) then
        call fail(error, "Diagnostic "//trim(names(n))//" is not in the output file with one value per "// &
                  "interface at each of two times")
        cycle
      endif
      do m=1,2
        PE_sum = 0.0 ; PE_abs = 0.0
        do K=1,fx%GV%ke+1
          PE_sum = PE_sum + values((m-1)*(fx%GV%ke+1) + K)
          PE_abs = PE_abs + abs(values((m-1)*(fx%GV%ke+1) + K))
        enddo
        write(label, '("column ",i1)') m
        call check_real(error, PE_sum, PE_ref(m), thr=1.0e-6*PE_abs, more="the sum over "//trim(label)// &
                        " of "//trim(names(n))//" is the tridiagonal energy [J m-2]")
      enddo
    enddo
    ierr = nf90_close(ncid)
  endif
  call diapyc_energy_req_end(CS)
  call test_fixture_end(fx)
end subroutine test_orderings

!> The diffusivity and the implicit coupling coefficient that the module posts are written in MKS units.  The
!! diffusivity is in [H Z T-1 ~> m2 s-1 or kg m-1 s-1], and it is registered with the conversion for
!! [Z2 T-1 ~> m2 s-1], so in a run in which H and Z are rescaled differently, or in a non-Boussinesq run, it is
!! written with the wrong value and the check of it fails (#235).  The coupling coefficient
!! Kd dt / dz is in [H ~> m or kg m-2], with a correct conversion.
subroutine test_kd_units(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx ! The model setup
  type(EOS_type) :: EOS ! The equation of state
  type(diapyc_energy_req_CS), pointer :: CS ! The control structure
  type(time_type) :: t_post ! The time of the post
  real, allocatable :: values(:) ! The values of a diagnostic from the file [m2 s-1] or [m]
  real :: Kddt_m(9) ! The expected coupling coefficients [m]
  real :: E ! The energy requirement that is returned [W m-2]
  integer :: ncid, ierr ! The netCDF file and an error code
  integer :: nv, K ! The number of values in the file and an interface index

  call begin(fx, EOS, CS, "er_deep_kd_units", '0.0')
  call check(error, (CS%id_Kd > 0) .and. (CS%id_Kddt > 0), .true., &
             more="the diffusivity and coupling coefficient are requested")
  t_post = set_time(172800) ! The end of the first output interval
  call enable_averaging(dt_s, t_post, fx%diag)
  E = column_energy(fx, EOS, CS, T_adj, Kd_adj, may_print=.true.)
  call disable_averaging(fx%diag)
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  call check(error, E > 0.0, .true., more="a stable column needs energy to mix")

  Kddt_m(:) = 0.0
  do K=2,8 ; Kddt_m(K) = (dt_s * Kd_adj(K)) / dz_m ; enddo
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    call read_var(ncid, 'EnReqTest_Kddt', values, nv)
    if (nv /= 9) then
      call fail(error, "Diagnostic EnReqTest_Kddt is not in the output file with one value per interface")
    else
      call check_real_array(error, values, Kddt_m, thr=1.0e-6*maxval(Kddt_m), &
                            more="the coupling coefficients Kd dt / dz in the file [m]")
    endif
    call read_var(ncid, 'EnReqTest_Kd', values, nv)
    if (nv /= 9) then
      call fail(error, "Diagnostic EnReqTest_Kd is not in the output file with one value per interface")
    else
      call check_real_array(error, values, Kd_adj, thr=1.0e-6*maxval(Kd_adj), &
                            more="the diffusivities in the file [m2 s-1]"//issue_enreq_kd)
    endif
    ierr = nf90_close(ncid)
  endif
  call diapyc_energy_req_end(CS)
  call test_fixture_end(fx)
end subroutine test_kd_units

end module MOM_diapyc_energy_req_deep_tests
