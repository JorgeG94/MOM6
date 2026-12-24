! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the options of the column solver of the energetically consistent planetary boundary layer (ePBL)
!! parameterization that the tests of MOM_energetic_PBL_tests do not use: the velocity scale of Reichl and Hallberg
!! (2018), the iteration for the depth of the boundary layer with and without bisection, the direct calculation
!! of the mixing, the scale of the transition layer, and the diagnostics of the TKE budget.
!!
!! The control structure is filled directly with the documented defaults of energetic_PBL_init, as in
!! MOM_energetic_PBL_tests, and all unit scaling factors are 1.  The checks are of the properties that every solution
!! of a stably stratified column must have: finite non-negative diffusivities that are positive above the boundary
!! layer depth and zero below it, a boundary layer that ends within the column, a TKE budget that closes, a boundary
!! layer that does not get shallower with stronger wind, and agreement between the algebraically equivalent forms of
!! the calculation.
module MOM_energetic_PBL_more_tests

use MOM_energetic_PBL, only : energetic_PBL_CS, ePBL_column_diags
use MOM_energetic_PBL, only : ePBL_column
use MOM_energetic_PBL, only : Use_Fixed_mstar, mstar_from_Ekman, mstar_from_RH18
use MOM_energetic_PBL, only : No_Langmuir, wT_from_cRoot_TKE, wT_from_RH18
use MOM_grid,          only : ocean_grid_type
use MOM_unit_scaling,  only : unit_scale_type, unit_no_scaling_init
use MOM_verticalGrid,  only : verticalGrid_type
use MOM_wave_interface, only : wave_parameters_CS
use testdrive,         only : error_type, new_unittest, unittest_type
use MOM_testdrive_utils, only : check, check_real, check_real_array
use, intrinsic :: ieee_arithmetic, only : ieee_is_finite

implicit none ; private

public :: collect_tests

real, parameter :: Rho0 = 1000.0 !< The Boussinesq reference density [kg m-3]
real, parameter :: g_Earth = 9.8 !< The gravitational acceleration [m s-2]
real, parameter :: alpha_T = 2.0e-4 !< The thermal expansion coefficient of the linear EOS [degC-1]
real, parameter :: beta_S = 7.6e-4 !< The haline contraction coefficient of the linear EOS [ppt-1]
real, parameter :: C_Ek_default = 0.085 !< Default of MSTAR2_COEF2, the Ekman rotation limit coefficient [nondim]
real, parameter :: C_stab_default = 0.3 !< Default of MSTAR2_COEF1, the stabilizing coefficient [nondim]
real, parameter :: ustars(4) = [0.003, 0.006, 0.012, 0.024] !< Friction velocities for the sweeps [m s-1]

!> The result of a single-column ePBL solution
type :: column_result_type
  real :: Kd(21)       !< The interface diffusivities [m2 s-1]
  real :: mixvel(21)   !< The mixing velocity scale [m s-1]
  real :: mixlen(21)   !< The mixing length scale [m]
  real :: MLD          !< The diagnosed mixed layer depth [m]
  type(ePBL_column_diags) :: eCD !< The column energy diagnostics
end type column_result_type

contains

!> Collect the unit tests of the options of the ePBL column solver
subroutine collect_tests(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:) !< The collection of tests

  testsuite = [ &
    new_unittest("velocity scale of Reichl and Hallberg (2018)", test_wT_RH18), &
    new_unittest("iteration without the mixed layer depth iteration", test_no_iteration), &
    new_unittest("iteration with bisection finds the same depth", test_bisection), &
    new_unittest("direct calculation and scale of the transition layer", test_direct_trans), &
    new_unittest("the TKE diagnostics do not change the solution", test_tke_diags), &
    new_unittest("the two PE calculations agree with the velocity scale of RH18", test_pe_forms_rh18) ]
end subroutine collect_tests

!> Set a control structure to the defaults documented in energetic_PBL_init (CONSTANT mstar,
!! cube-root-TKE velocity scale, the current answer date, and no Langmuir turbulence).
subroutine set_default_CS(CS)
  type(energetic_PBL_CS), intent(out) :: CS !< The control structure to fill

  CS%VonKar = 0.41 ; CS%omega = 7.2921e-5 ; CS%omega_frac = 0.0
  CS%nstar = 0.2
  CS%Use_MLD_iteration = .true. ; CS%MLD_iteration_guess = .false. ; CS%MLD_bisection = .false.
  CS%MLD_iter_bug = .false. ; CS%max_MLD_its = 20
  CS%MixLenExponent = 2.0 ; CS%MKE_to_TKE_effic = 0.0 ; CS%direct_calc = .false.
  CS%ustar_min = 0.0 ; CS%Ekman_scale_coef = 1.0 ; CS%transLay_scale = 0.1
  CS%MLD_tol = 1.0 ; CS%min_mix_len = 0.0
  CS%wT_scheme = wT_from_cRoot_TKE ; CS%wstar_ustar_coef = 1.0
  CS%vstar_surf_fac = 1.2 ; CS%vstar_scale_fac = 1.0
  CS%mstar_scheme = Use_Fixed_mstar ; CS%BBL_mstar_scheme = Use_Fixed_mstar
  CS%mstar_cap = -1.0 ; CS%TKE_decay = 2.5 ; CS%fixed_mstar = 1.2 ; CS%BBL_fixed_mstar = 1.2
  CS%C_Ek = C_Ek_default ; CS%mstar_coef = C_stab_default
  CS%RH18_mstar_cN1 = 0.275 ; CS%RH18_mstar_cN2 = 8.0 ; CS%RH18_mstar_cN3 = -5.0
  CS%RH18_mstar_cS1 = 0.2 ; CS%RH18_mstar_cS2 = 0.4
  CS%mstar_convect_coef = 0.0
  CS%Use_LT = .false. ; CS%LT_enhance_form = No_Langmuir
  CS%LT_enhance_coef = 0.447 ; CS%LT_enhance_exp = -1.33
  CS%LaC_MLD_Ek = -0.87 ; CS%LaC_MLD_Ob_stab = 0.0 ; CS%LaC_Ek_Ob_stab = 0.95
  CS%LaC_MLD_Ob_un = 0.0 ; CS%LaC_Ek_Ob_un = 0.95 ; CS%Max_Enhance_M = 5.0
  CS%eqdisc = .false. ; CS%eqdisc_v0 = .false. ; CS%eqdisc_v0h = .false.
  CS%TKE_diagnostics = .true. ; CS%debug = .false. ; CS%options_diff = 0
  CS%answer_date = 99991231 ; CS%orig_PE_calc = .true.
end subroutine set_default_CS

!> Run ePBL_column on a 20-layer, 100 m deep column of 5 m layers with a surface temperature of 20 degC
!! decreasing by dTdz per layer, uniform salinity, and a linear equation of state, with no velocity shear.
subroutine run_column(CS, ustar, Bflux, TKE_conv, dTdk, res, MLD_guess)
  type(energetic_PBL_CS), intent(in) :: CS !< The ePBL control structure
  real, intent(in) :: ustar    !< The friction velocity [m s-1]
  real, intent(in) :: Bflux    !< The surface buoyancy flux, negative for destabilizing [m2 s-3]
  real, intent(in) :: TKE_conv !< The TKE forcing of the top layer, the energy released by mixing the surface
                               !! cooling over it [J m-2]
  real, intent(in) :: dTdk     !< The temperature decrease per layer [degC]
  type(column_result_type), intent(out) :: res !< The solution
  real, optional, intent(in) :: MLD_guess !< The first guess at the mixed layer depth [m]

  integer, parameter :: nz = 20 ! The number of layers
  type(verticalGrid_type) :: GV ! The vertical grid, filled with just what the column solver uses
  type(unit_scale_type), pointer :: US !  Unit scaling, all 1
  type(ocean_grid_type) :: G ! A grid, which is only passed through (and used with Langmuir turbulence)
  type(wave_parameters_CS), pointer :: Waves => NULL() ! No wave information
  real, dimension(nz) :: h, dz, u, v, T0, S0, dSV_dT, dSV_dS, TKE_forcing ! Column state in MKS units
  real, dimension(nz+1) :: SpV_dt ! Specific volume over the time step [m3 kg-1 s-1]
  real, parameter :: dt = 3600.0 ! The time step [s]
  real, parameter :: absf = 1.0e-4 ! The Coriolis parameter [s-1]
  real :: MLD_io ! The mixed layer depth guess and result [m]
  integer :: k

  US => NULL() ; call unit_no_scaling_init(US)
  GV%ke = nz ; GV%Boussinesq = .true. ; GV%Rho0 = Rho0
  GV%H_to_RZ = Rho0 ; GV%g_Earth_Z_T2 = g_Earth ; GV%H_to_Z = 1.0 ; GV%Z_to_H = 1.0
  GV%H_subroundoff = 1.0e-20 ; GV%dZ_subroundoff = 1.0e-20

  do k=1,nz
    h(k) = 5.0 ; dz(k) = 5.0 ; u(k) = 0.0 ; v(k) = 0.0
    T0(k) = 20.0 - dTdk * real(k-1) ; S0(k) = 35.0
    dSV_dT(k) = alpha_T / Rho0 ; dSV_dS(k) = -beta_S / Rho0
    TKE_forcing(k) = 0.0
  enddo
  TKE_forcing(1) = TKE_conv
  do k=1,nz+1 ; SpV_dt(k) = 1.0 / (dt * Rho0) ; enddo

  MLD_io = -1.0 ; if (present(MLD_guess)) MLD_io = MLD_guess
  res%eCD%dTKE_wind = 0.0
  call ePBL_column(h, dz, u, v, T0, S0, dSV_dT, dSV_dS, SpV_dt, TKE_forcing, Bflux, absf, ustar, ustar, &
                   dt * Rho0 * ustar**3, dt, MLD_io, res%Kd, res%mixvel, res%mixlen, GV, US, CS, res%eCD, &
                   Waves, G, 1, 1)
  res%MLD = MLD_io
end subroutine run_column

!> Check the properties that every solution of the column must have, for a column that is forced by wind with a
!! friction velocity and, if cooling is true, also by cooling
subroutine check_column(error, res, ustar, cooling, label)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(column_result_type), intent(in) :: res !< The solution
  real,             intent(in) :: ustar   !< The friction velocity [m s-1]
  logical,          intent(in) :: cooling !< If true, there is convective forcing
  character(len=*), intent(in) :: label   !< A label for failures
  real :: z_int      ! The depth of an interface [m]
  real :: budget     ! The sum of the terms of the TKE budget, which is the TKE left at the bottom [W m-2]
  real :: budget_mag ! The largest magnitude of the terms of the TKE budget [W m-2]
  integer :: K, nbad, n_unmixed, n_mixed_below

  nbad = 0
  do K=1,21
    if (.not.(ieee_is_finite(res%Kd(K)) .and. (res%Kd(K) >= 0.0))) nbad = nbad + 1
  enddo
  call check(error, nbad, 0, more=label//": number of invalid diffusivities")
  ! The energy is used up within this stably stratified column, so the boundary layer ends above the bottom.
  call check(error, res%MLD < 100.0, more=label//": the boundary layer is shallower than the water column")
  call check(error, res%Kd(2) > 0.0, more=label//": the first interior interface is mixed")
  ! The boundary layer depth adds the part of the layer below each interface that is mixed until the energy is
  ! used up, so the interfaces above that depth are mixed and those at or below it are not mixed at all.
  n_unmixed = 0 ; n_mixed_below = 0
  do K=2,20
    z_int = 5.0 * real(K-1)
    if ((z_int < res%MLD) .and. .not.(res%Kd(K) > 0.0)) n_unmixed = n_unmixed + 1
    if ((z_int >= res%MLD) .and. (res%Kd(K) /= 0.0)) n_mixed_below = n_mixed_below + 1
  enddo
  call check(error, n_unmixed, 0, more=label//": number of unmixed interfaces above the boundary layer depth")
  call check(error, n_mixed_below, 0, more=label//": number of mixed interfaces below the boundary layer depth")
  ! The TKE budget closes: the wind (dTKE_wind), surface and convective forcing (dTKE_forcing and dTKE_conv) and
  ! the energy from the mean flow (dTKE_MKE) are used for mixing (dTKE_mixing, negative), decay as the mechanical
  ! TKE goes down (dTKE_mech_decay, negative), or are lost to the drop in the efficiency of convection
  ! (dTKE_conv_decay, which is positive for a loss, as in MOM_energetic_PBL_diags_tests).  Their sum is the TKE
  ! left at the bottom, which is zero when the boundary layer ends within the column.
  budget = ((res%eCD%dTKE_wind + res%eCD%dTKE_forcing) + (res%eCD%dTKE_MKE + res%eCD%dTKE_conv)) + &
           ((res%eCD%dTKE_mixing + res%eCD%dTKE_mech_decay) - res%eCD%dTKE_conv_decay)
  budget_mag = max(abs(res%eCD%dTKE_wind), abs(res%eCD%dTKE_forcing), abs(res%eCD%dTKE_MKE), &
                   abs(res%eCD%dTKE_conv), abs(res%eCD%dTKE_mixing), abs(res%eCD%dTKE_mech_decay), &
                   abs(res%eCD%dTKE_conv_decay))
  call check(error, abs(budget) <= 1.0e-12 * budget_mag, &
             more=label//": the TKE budget closes, sum "//trim(real_str(budget))//" W m-2")
  call check(error, -res%eCD%dTKE_mixing <= (res%eCD%dTKE_wind + res%eCD%dTKE_forcing) * (1.0 + 1.0e-9), &
             more=label//": energy used does not exceed the energy supplied")
  if (.not.cooling) &
    call check_real(error, res%eCD%dTKE_wind, 1.2 * Rho0 * ustar**3, more=label//": wind energy is mstar rho0 u*^3", &
                    thr=1.0e-9, rel=.true.)
end subroutine check_column

!> Run the sweep of friction velocities for a control structure and check the solutions, and that the boundary layer
!! deepens with stronger wind
subroutine check_sweep(error, CS, cooling, label, res_out)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(energetic_PBL_CS), intent(in) :: CS !< The control structure
  logical,          intent(in) :: cooling !< If true, there is convective forcing
  character(len=*), intent(in) :: label   !< A label for failures
  type(column_result_type), optional, intent(out) :: res_out(4) !< The solutions
  type(column_result_type) :: res(4)
  real :: Bflux, E
  integer :: n

  Bflux = 0.0 ; E = 0.0
  if (cooling) then ; Bflux = -3.0e-8 ; E = Rho0 * abs(Bflux) * 3600.0 * 2.5 ; endif
  do n=1,4
    call run_column(CS, ustars(n), Bflux, E, 0.1, res(n))
    call check_column(error, res(n), ustars(n), cooling, label//", ustar="//trim(real_str(ustars(n))))
  enddo
  do n=2,4
    call check(error, res(n)%MLD >= res(n-1)%MLD - 1.0e-9, &
               more=label//": boundary layer does not get shallower for stronger wind")
  enddo
  call check(error, res(4)%MLD > res(1)%MLD, more=label//": boundary layer is deeper for 8x stronger wind")
  if (present(res_out)) res_out = res
end subroutine check_sweep

!> The velocity scale of Reichl and Hallberg (2018), which combines the convective and the mechanical velocity scales,
!! gives valid solutions with and without cooling.  Without convection the RH18 velocity scale is
!! Surface_Scale * vstar_surf_fac * u*, where Surface_Scale decreases with depth through the boundary layer, so it
!! depends on the friction velocity and the depth rather than on the mechanical TKE as the standard (cube root of
!! TKE) scale does, and the solutions differ substantially (by about a fifth of the largest diffusivity here).
subroutine test_wT_RH18(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(energetic_PBL_CS) :: CS ! The control structure
  type(column_result_type) :: std(4), rh(4), unst

  call set_default_CS(CS)
  call check_sweep(error, CS, .false., "standard velocity scale", std)
  CS%wT_scheme = wT_from_RH18
  call check_sweep(error, CS, .false., "RH18 velocity scale, wind", rh)
  call check_sweep(error, CS, .true., "RH18 velocity scale, wind and cooling")
  call check(error, maxval(abs(rh(4)%Kd - std(4)%Kd)) > 1.0e-12, .true., &
             more="the velocity scale changes the diffusivity")
  ! The expressions of the answer dates before 20240101.  With all unit scaling factors 1 they differ from the
  ! current ones only by roundoff, so these sweeps only show that those branches give valid solutions.  That the old
  ! branches are taken is tested with dimensional rescaling by MOM_energetic_PBL_diags_tests (test_opt_scale).
  CS%answer_date = 20230101
  CS%wT_scheme = wT_from_cRoot_TKE
  call check_sweep(error, CS, .false., "old answer date, standard velocity scale")
  CS%wT_scheme = wT_from_RH18
  call check_sweep(error, CS, .true., "old answer date, RH18 velocity scale, cooling")
  ! A convectively unstable column, with warm water below cold throughout, is mixed at every interior interface
  call set_default_CS(CS)
  CS%wT_scheme = wT_from_RH18
  call run_column(CS, 0.006, 0.0, 0.0, -0.05, unst)
  call check(error, count(.not.(unst%Kd(2:20) > 0.0)), 0, &
             more="RH18: number of unmixed interfaces of an unstable column")
  call check_real(error, unst%MLD, 100.0, thr=1.0e-9, more="RH18: the boundary layer is the whole unstable column")
  CS%answer_date = 20230101
  call run_column(CS, 0.006, 0.0, 0.0, -0.05, unst)
  call check(error, count(.not.(unst%Kd(2:20) > 0.0)), 0, &
             more="old answer date, RH18: number of unmixed interfaces of an unstable column")
  call check_real(error, unst%MLD, 100.0, thr=1.0e-9, &
                  more="old answer date, RH18: the boundary layer is the whole unstable column")
end subroutine test_wT_RH18

!> Without the iteration for the depth of the boundary layer the mixing length is not reduced by a shape function of
!! the boundary layer depth, and with a constant mstar and the standard velocity scale the first guess at that depth
!! is not used at all, so the guesses of 30 m, 60 m and none (half the column) give exactly the same solution, which
!! has the properties of those that are iterated.
subroutine test_no_iteration(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(energetic_PBL_CS) :: CS ! The control structure
  type(column_result_type) :: res, res30, res60

  call set_default_CS(CS)
  CS%Use_MLD_iteration = .false. ; CS%max_MLD_its = 1
  call run_column(CS, 0.012, 0.0, 0.0, 0.1, res)
  call check_column(error, res, 0.012, .false., "no iteration")
  call run_column(CS, 0.012, 0.0, 0.0, 0.1, res30, MLD_guess=30.0)
  call run_column(CS, 0.012, 0.0, 0.0, 0.1, res60, MLD_guess=60.0)
  call check_real_array(error, res30%Kd, res%Kd, thr=0.0, more="no iteration: a 30 m guess does not change Kd")
  call check_real_array(error, res60%Kd, res%Kd, thr=0.0, more="no iteration: a 60 m guess does not change Kd")
  call check_real(error, res30%MLD, res%MLD, thr=0.0, more="no iteration: a 30 m guess does not change the depth")
  call check_real(error, res60%MLD, res%MLD, thr=0.0, more="no iteration: a 60 m guess does not change the depth")
end subroutine test_no_iteration

!> Bisection and the default iteration for the boundary layer depth find the same depth to within a few times the
!! tolerance of the iteration, MLD_tol.  Each stops when the depth found differs from the guess by less than
!! MLD_tol, so they agree to a few MLD_tol unless the depth found changes faster with the guess than the guess does.
subroutine test_bisection(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(energetic_PBL_CS) :: CS ! The control structure
  type(column_result_type) :: std, bis
  integer :: n

  call set_default_CS(CS)
  CS%MLD_tol = 0.01 ; CS%max_MLD_its = 40
  do n=1,4
    CS%MLD_bisection = .false.
    call run_column(CS, ustars(n), 0.0, 0.0, 0.1, std)
    CS%MLD_bisection = .true.
    call run_column(CS, ustars(n), 0.0, 0.0, 0.1, bis)
    call check_column(error, bis, ustars(n), .false., "bisection, ustar="//trim(real_str(ustars(n))))
    call check_real(error, bis%MLD, std%MLD, thr=5.0*CS%MLD_tol, &
                    more="bisection finds the depth of the default iteration, ustar="//trim(real_str(ustars(n))))
  enddo
end subroutine test_bisection

!> The direct calculation of the mixing gives the same solution as the iterative calculation, and the scale of the
!! transition layer gives valid solutions
subroutine test_direct_trans(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(energetic_PBL_CS) :: CS ! The control structure
  type(column_result_type) :: iter(4), direct(4) ! The iterative and direct solutions
  real :: Kd_tol ! The tolerance for the diffusivities [m2 s-1]
  integer :: n

  call set_default_CS(CS)
  ! The direct calculation is only tested with the incremental PE calculation: with the original PE calculation
  ! (EPBL_ORIGINAL_PE_CALC = True), find_Kd_from_PE_chg uses Th_a, Sh_a, Th_b and Sh_b, which are only set by
  ! the incremental calculation, so that its results depend on uninitialized memory (issue #92).
  CS%orig_PE_calc = .false.
  call check_sweep(error, CS, .false., "iterative calculation", iter)
  CS%direct_calc = .true.
  call check_sweep(error, CS, .false., "direct calculation", direct)
  ! The direct calculation solves for the diffusivity that uses the energy, while the iteration stops when its
  ! step is less than 1e-9 of the diffusivity, so they agree to well within 1e-8 of the largest diffusivity (to
  ! 1e-10 of it and 2e-11 of the depth here).
  do n=1,4
    Kd_tol = 1.0e-8 * maxval(abs(iter(n)%Kd))
    call check_real_array(error, direct(n)%Kd, iter(n)%Kd, thr=Kd_tol, &
                          more="direct vs iterative calculation of Kd, ustar="//trim(real_str(ustars(n))))
    call check_real(error, direct(n)%MLD, iter(n)%MLD, thr=1.0e-8, rel=.true., &
                    more="direct vs iterative calculation of the depth, ustar="//trim(real_str(ustars(n))))
  enddo
  ! A transition layer that is a small fraction of the boundary layer.  EPBL_TRANSITION_SCALE must be between 0 and 1
  ! when USE_MLD_ITERATION is true, or energetic_PBL_init stops with a fatal error.
  call set_default_CS(CS)
  CS%transLay_scale = 0.01
  call check_sweep(error, CS, .false., "narrow transition layer")
  CS%transLay_scale = 0.5
  call check_sweep(error, CS, .true., "wide transition layer with cooling")
end subroutine test_direct_trans

!> Turning off the TKE diagnostics gives exactly the same diffusivities and boundary layer depth
subroutine test_tke_diags(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(energetic_PBL_CS) :: CS ! The control structure
  type(column_result_type) :: with, without
  real :: Bflux, E

  call set_default_CS(CS)
  Bflux = -3.0e-8 ; E = Rho0 * abs(Bflux) * 3600.0 * 2.5
  CS%TKE_diagnostics = .true.
  call run_column(CS, 0.008, Bflux, E, 0.1, with)
  CS%TKE_diagnostics = .false.
  call run_column(CS, 0.008, Bflux, E, 0.1, without)
  call check_real_array(error, without%Kd, with%Kd, thr=0.0, more="diagnostics do not change Kd")
  call check_real(error, without%MLD, with%MLD, thr=0.0, more="diagnostics do not change the depth")
  call check(error, abs(with%eCD%dTKE_wind) > 0.0, .true., more="the wind energy is diagnosed")
end subroutine test_tke_diags

!> The two potential energy formulations give the same result with the velocity scale of RH18
subroutine test_pe_forms_rh18(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(energetic_PBL_CS) :: CS_orig, CS_new ! The control structures for the two formulations
  type(column_result_type) :: r_orig, r_new
  real :: Bflux, E

  call set_default_CS(CS_orig) ; call set_default_CS(CS_new)
  CS_orig%wT_scheme = wT_from_RH18 ; CS_new%wT_scheme = wT_from_RH18
  CS_orig%orig_PE_calc = .true. ; CS_new%orig_PE_calc = .false.
  Bflux = -3.0e-8 ; E = Rho0 * abs(Bflux) * 3600.0 * 2.5
  call run_column(CS_orig, 0.008, Bflux, E, 0.1, r_orig)
  call run_column(CS_new, 0.008, Bflux, E, 0.1, r_new)
  ! The two forms follow the same iterations, so they agree to roundoff (5e-15 of the largest diffusivity and 2e-13 m
  ! here), far within 1e-10.
  call check_real_array(error, r_new%Kd, r_orig%Kd, more="Kd, new vs original PE calculation", &
                        thr=1.0e-10*maxval(abs(r_orig%Kd)))
  call check_real(error, r_new%MLD, r_orig%MLD, more="MLD, new vs original PE calculation", thr=1.0e-10, rel=.true.)
end subroutine test_pe_forms_rh18

!> A short text version of a real, for labels
function real_str(x) result(s)
  real, intent(in) :: x !< The number to write
  character(len=24) :: s !< The text, with trailing spaces
  write(s, '(ES12.4)') x
  s = adjustl(s)
end function real_str

end module MOM_energetic_PBL_more_tests
