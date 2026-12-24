! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests for the neutral diffusion parameterization.
module MOM_neutral_diffusion_tests

use MOM_EOS, only : EOS_manual_init, EOS_LINEAR, EOS_WRIGHT_FULL, calculate_density, calculate_density_derivs
use MOM_neutral_diffusion, only : neutral_diffusion_CS
use MOM_neutral_diffusion, only : fv_diff, fvlsq_slope, interface_scalar, interpolate_for_nondim_position
use MOM_neutral_diffusion, only : find_neutral_surface_positions_continuous, absolute_positions, neutral_surface_flux
use MOM_neutral_diffusion, only : find_neutral_surface_positions_discontinuous, mark_unstable_cells
use MOM_neutral_diffusion, only : find_neutral_pos_linear
use MOM_remapping, only : remapping_CS, initialize_remapping
use testdrive, only : error_type, new_unittest, to_string, unittest_type
use MOM_testdrive_utils, only : check, check_int_array, check_real, check_real_array

implicit none ; private

public :: collect_tests

contains

!> Collect the neutral diffusion tests.
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("fv_diff", test_fv_diff), &
    new_unittest("fvlsq_slope", test_fvlsq_slope), &
    new_unittest("interface scalar", test_interface_scalar), &
    new_unittest("interpolate for nondim position", test_ifndp), &
    new_unittest("continuous identical columns", test_cont_1), &
    new_unittest("continuous right slightly cooler", test_cont_2), &
    new_unittest("continuous right slightly warmer", test_cont_3), &
    new_unittest("continuous right somewhat cooler", test_cont_4), &
    new_unittest("continuous right much cooler", test_cont_5), &
    new_unittest("continuous right with mixed layer", test_cont_6), &
    new_unittest("continuous identical columns with mixed layer", test_cont_7), &
    new_unittest("continuous right unstable mixed layer", test_cont_8), &
    new_unittest("continuous left unstable mixed layer", test_cont_9), &
    new_unittest("continuous two unstable mixed layers", test_cont_10), &
    new_unittest("discontinuous identical columns", test_disc_1), &
    new_unittest("discontinuous right slightly cooler", test_disc_2), &
    new_unittest("discontinuous left slightly cooler", test_disc_3), &
    new_unittest("discontinuous right more strongly stratified", test_disc_4), &
    new_unittest("discontinuous deep mixed layer on the right", test_disc_5), &
    new_unittest("discontinuous right unstratified column", test_disc_6), &
    new_unittest("discontinuous right unstratified column with stratified base", test_disc_7), &
    new_unittest("discontinuous identical columns with mixed layer", test_disc_8), &
    new_unittest("discontinuous left interior unstratified", test_disc_9), &
    new_unittest("discontinuous left mixed layer right unstable interior", test_disc_10), &
    new_unittest("discontinuous left thick mixed layer right unstable mixed", test_disc_11), &
    new_unittest("discontinuous unstable mixed layers left cooler", test_disc_12), &
    new_unittest("discontinuous nonlinear equation of state", test_disc_nonlinear_eos), &
    new_unittest("reference pressure of zero", test_ref_pres_zero), &
    new_unittest("find neutral pos linear", test_linear_pos) ]
end subroutine collect_tests

!> Check fv_diff, the finite-volume estimate of a normalized gradient, on a variety of grids.
subroutine test_fv_diff(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_real(error, fv_diff(1.,1.,1., 0.,1.,2.), 1., more="FV: Straight line on uniform grid", thr=0.)
  call check_real(error, fv_diff(1.,1.,0., 0.,4.,8.), 7., more="FV: Vanished right cell", thr=0.)
  call check_real(error, fv_diff(0.,1.,1., 0.,4.,8.), 7., more="FV: Vanished left cell", thr=0.)
  call check_real(error, fv_diff(1.,2.,4., 0.,3.,9.), 4., more="FV: Stretched grid", thr=0.)
  call check_real(error, fv_diff(2.,0.,2., 0.,1.,2.), 0., more="FV: Vanished middle cell", thr=0.)
  call check_real(error, fv_diff(0.,1.,0., 0.,1.,2.), 2., more="FV: Vanished on both sides", thr=0.)
  call check_real(error, fv_diff(1.,0.,0., 0.,1.,2.), 0., more="FV: Two vanished cell sides", thr=0.)
  call check_real(error, fv_diff(0.,0.,0., 0.,1.,2.), 0., more="FV: All vanished cells", thr=0.)
end subroutine test_fv_diff

!> Check fvlsq_slope, the least-squares slope estimate, on a variety of grids.
subroutine test_fvlsq_slope(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_real(error, fvlsq_slope(1.,1.,1., 0.,1.,2.), 1., more="LSQ: Straight line on uniform grid", thr=0.)
  call check_real(error, fvlsq_slope(1.,1.,0., 0.,1.,2.), 1., more="LSQ: Vanished right cell", thr=0.)
  call check_real(error, fvlsq_slope(0.,1.,1., 0.,1.,2.), 1., more="LSQ: Vanished left cell", thr=0.)
  call check_real(error, fvlsq_slope(1.,2.,4., 0.,3.,9.), 2., more="LSQ: Stretched grid", thr=0.)
  call check_real(error, fvlsq_slope(1.,0.,1., 0.,1.,2.), 2., more="LSQ: Vanished middle cell", thr=0.)
  call check_real(error, fvlsq_slope(0.,1.,0., 0.,1.,2.), 0., more="LSQ: Vanished on both sides", thr=0.)
  call check_real(error, fvlsq_slope(1.,0.,0., 0.,1.,2.), 0., more="LSQ: Two vanished cell sides", thr=0.)
  call check_real(error, fvlsq_slope(0.,0.,0., 0.,1.,2.), 0., more="LSQ: All vanished cells", thr=0.)
end subroutine test_fvlsq_slope

!> Check the interface values of a scalar calculated by interface_scalar.
subroutine test_interface_scalar(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: Tio(5)      ! Test interface temperatures [degC]
  real :: h_neglect   ! A negligible thickness in arbitrary units [arbitrary]

  h_neglect = 1.0e-30

  call interface_scalar(4, (/10.,10.,10.,10./), (/24.,18.,12.,6./), Tio, 1, h_neglect)
  call check_real_array(error, Tio, (/24.,22.5,15.,7.5,6./), &
                        more="Linear profile, linear interface temperatures", thr=0.)
  call interface_scalar(4, (/10.,10.,10.,10./), (/24.,18.,12.,6./), Tio, 2, h_neglect)
  call check_real_array(error, Tio, (/24.,22.,15.,8.,6./), &
                        more="Linear profile, PPM interface temperatures", thr=0.)
end subroutine test_interface_scalar

!> Check interpolate_for_nondim_position, which finds the position of a zero crossing in a layer.
subroutine test_ifndp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call check_real(error, interpolate_for_nondim_position(-1.0, 0.,  1.0, 1.0), 0.5, more="Check mid-point", thr=0.)
  call check_real(error, interpolate_for_nondim_position(0.0, 0.,  1.0, 1.0), 0.0, more="Check bottom", thr=0.)
  call check_real(error, interpolate_for_nondim_position(0.1, 0.,  1.1, 1.0), 0.0, more="Check below", thr=0.)
  call check_real(error, interpolate_for_nondim_position(-1.0, 0.,  0.0, 1.0), 1.0, more="Check top", thr=0.)
  call check_real(error, interpolate_for_nondim_position(-1.0, 0., -0.1, 1.0), 1.0, more="Check above", thr=0.)
  call check_real(error, interpolate_for_nondim_position(-1.0, 0.,  3.0, 1.0), 0.25, more="Check 1/4", thr=0.)
  call check_real(error, interpolate_for_nondim_position(-3.0, 0.,  1.0, 1.0), 0.75, more="Check 3/4", thr=0.)
  call check_real(error, interpolate_for_nondim_position(1.0, 0.,  1.0, 1.0), 0.0, more="Check dRho=0 below", thr=0.)
  call check_real(error, interpolate_for_nondim_position(-1.0, 0., -1.0, 1.0), 1.0, more="Check dRho=0 above", thr=0.)
  call check_real(error, interpolate_for_nondim_position(0.0, 0.,  0.0, 1.0), 0.5, more="Check dRho=0 mid", thr=0.)
  call check_real(error, interpolate_for_nondim_position(-2.0, .5,  5.0, 0.5), 0.5, more="Check dP=0", thr=0.)
end subroutine test_ifndp

!> Check the continuous neutral surface positions: identical columns.
subroutine test_cont_1(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, parameter :: Pint(4) = (/0.,10.,20.,30./) ! Interface positions in both columns [arbitrary]
  real :: PiL(8) ! Fractional positions of the neutral surfaces in the left column [nondim]
  real :: PiR(8) ! Fractional positions of the neutral surfaces in the right column [nondim]
  integer :: KoL(8) ! Indices of the interfaces above the neutral surfaces in the left column
  integer :: KoR(8) ! Indices of the interfaces above the neutral surfaces in the right column
  real :: hEff(7) ! Effective thickness between neutral surfaces [arbitrary]
  real :: Flx(7) ! Flux between pairs of neutral surfaces [arbitrary]
  real :: h_neglect ! A negligible thickness in arbitrary units [arbitrary]

  h_neglect = 1.0e-30

  call find_neutral_surface_positions_continuous(3, Pint, (/22.,18.,14.,10./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Left T and S, dRdT and dRdS
             Pint, (/22.,18.,14.,10./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Right T and S, dRdT and dRdS
             PiL, PiR, KoL, KoR, hEff)
  call check_nsp(error, KoL, KoR, PiL, PiR, hEff, &
                 (/1,1,2,2,3,3,3,3/), (/1,1,2,2,3,3,3,3/), &
                 (/0.,0.,0.,0.,0.,0.,1.,1./), &
                 (/0.,0.,0.,0.,0.,0.,1.,1./), &
                 (/0.,10.,0.,10.,0.,10.,0./), "Identical columns")
  call check_real_array(error, absolute_positions(3, 8, Pint, KoL, PiL), &
                        (/0.,0.,10.,10.,20.,20.,30.,30./), more="Identical columns: left positions", thr=0.)
  call check_real_array(error, absolute_positions(3, 8, Pint, KoR, PiR), &
                        (/0.,0.,10.,10.,20.,20.,30.,30./), more="Identical columns: right positions", thr=0.)

  call neutral_surface_flux(3, 2*3+2, 2, (/10.,10.,10./), (/10.,10.,10./), & ! nk, hL, hR
                            (/20.,16.,12./), (/20.,16.,12./), & ! Tl, Tr
                            PiL, PiR, KoL, KoR, hEff, Flx, .true., h_neglect)
  call check_real_array(error, Flx, (/0.,0.,0.,0.,0.,0.,0./), &
                        more="Identical columns, rho flux (=0)", thr=0.)
  call neutral_surface_flux(3, 2*3+2, 2, (/10.,10.,10./), (/10.,10.,10./), & ! nk, hL, hR
                            (/-1.,-1.,-1./), (/1.,1.,1./), & ! Sl, Sr
                            PiL, PiR, KoL, KoR, hEff, Flx, .true., h_neglect)
  call check_real_array(error, Flx, (/0.,20.,0.,20.,0.,20.,0./), more="Identical columns, S flux", thr=0.)
end subroutine test_cont_1

!> Check the continuous neutral surface positions: right column slightly cooler.
subroutine test_cont_2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, parameter :: Pint(4) = (/0.,10.,20.,30./) ! Interface positions in both columns [arbitrary]
  real :: PiL(8) ! Fractional positions of the neutral surfaces in the left column [nondim]
  real :: PiR(8) ! Fractional positions of the neutral surfaces in the right column [nondim]
  integer :: KoL(8) ! Indices of the interfaces above the neutral surfaces in the left column
  integer :: KoR(8) ! Indices of the interfaces above the neutral surfaces in the right column
  real :: hEff(7) ! Effective thickness between neutral surfaces [arbitrary]
  real :: Flx(7) ! Flux between pairs of neutral surfaces [arbitrary]
  real :: h_neglect ! A negligible thickness in arbitrary units [arbitrary]

  h_neglect = 1.0e-30

  call find_neutral_surface_positions_continuous(3, Pint, (/22.,18.,14.,10./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Left T and S, dRdT and dRdS
             Pint, (/20.,16.,12.,8./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Right T and S, dRdT and dRdS
             PiL, PiR, KoL, KoR, hEff)
  call check_nsp(error, KoL, KoR, PiL, PiR, hEff, &
                 (/1,1,2,2,3,3,3,3/), (/1,1,1,2,2,3,3,3/), &
                 (/0.,0.5,0.,0.5,0.,0.5,1.,1./), &
                 (/0.,0.,0.5,0.,0.5,0.,0.5,1./), &
                 (/0.,5.,5.,5.,5.,5.,0./), "Right column slightly cooler")
  call check_real_array(error, absolute_positions(3, 8, Pint, KoL, PiL), &
                        (/0.,5.,10.,15.,20.,25.,30.,30./), more="Right column slightly cooler: left positions", thr=0.)
  call check_real_array(error, absolute_positions(3, 8, Pint, KoR, PiR), &
                        (/0.,0.,5.,10.,15.,20.,25.,30./), more="Right column slightly cooler: right positions", thr=0.)

  ! The flux of a tracer with layer means of 20, 16 and 12 on the left and 26, 22 and 18 on the right, which
  ! uses the averages of the tracer over the half layers between the neutral surfaces.  The tracer is
  ! reconstructed with the continuous PPM edge values from interface_scalar, which are 20, 56/3, 40/3 and 12
  ! on the left (and 6 more on the right), as the slopes are set to 0 in the top and bottom layers.  The PPM
  ! limiter makes the top and bottom layers uniform, while the middle layer is linear from 56/3 to 40/3, so
  ! its upper and lower halves have means of 52/3 and 44/3 on the left, and 70/3 and 62/3 on the right.  The
  ! fluxes are hEff = 5 times the differences between the half-layer means, 26 - 20, 26 - 52/3, 70/3 - 44/3,
  ! 62/3 - 12 and 18 - 12.  Using the layer means instead would give 30, 50, 30, 50 and 30.  The fluxes
  ! of 130/3 are within 2 ulp (64 epsilon) of the exact values with gfortran.
  call neutral_surface_flux(3, 2*3+2, 2, (/10.,10.,10./), (/10.,10.,10./), & ! nk, hL, hR
                            (/20.,16.,12./), (/26.,22.,18./), & ! Tl, Tr
                            PiL, PiR, KoL, KoR, hEff, Flx, .true., h_neglect)
  call check_real_array(error, Flx, (/0., 30., 130./3., 130./3., 130./3., 30., 0./), &
                        more="Right column slightly cooler, flux of a linear tracer", thr=128.*epsilon(1.))
end subroutine test_cont_2

!> Check the continuous neutral surface positions: right column slightly warmer.
subroutine test_cont_3(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, parameter :: Pint(4) = (/0.,10.,20.,30./) ! Interface positions in both columns [arbitrary]
  real :: PiL(8) ! Fractional positions of the neutral surfaces in the left column [nondim]
  real :: PiR(8) ! Fractional positions of the neutral surfaces in the right column [nondim]
  integer :: KoL(8) ! Indices of the interfaces above the neutral surfaces in the left column
  integer :: KoR(8) ! Indices of the interfaces above the neutral surfaces in the right column
  real :: hEff(7) ! Effective thickness between neutral surfaces [arbitrary]

  call find_neutral_surface_positions_continuous(3, Pint, (/22.,18.,14.,10./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Left T and S, dRdT and dRdS
             Pint, (/24.,20.,16.,12./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Right T and S, dRdT and dRdS
             PiL, PiR, KoL, KoR, hEff)
  call check_nsp(error, KoL, KoR, PiL, PiR, hEff, &
                 (/1,1,1,2,2,3,3,3/), (/1,1,2,2,3,3,3,3/), &
                 (/0.,0.,0.5,0.,0.5,0.,0.5,1./), &
                 (/0.,0.5,0.,0.5,0.,0.5,1.,1./), &
                 (/0.,5.,5.,5.,5.,5.,0./), "Right column slightly warmer")
end subroutine test_cont_3

!> Check the continuous neutral surface positions: right column somewhat cooler.
subroutine test_cont_4(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, parameter :: Pint(4) = (/0.,10.,20.,30./) ! Interface positions in both columns [arbitrary]
  real :: PiL(8) ! Fractional positions of the neutral surfaces in the left column [nondim]
  real :: PiR(8) ! Fractional positions of the neutral surfaces in the right column [nondim]
  integer :: KoL(8) ! Indices of the interfaces above the neutral surfaces in the left column
  integer :: KoR(8) ! Indices of the interfaces above the neutral surfaces in the right column
  real :: hEff(7) ! Effective thickness between neutral surfaces [arbitrary]

  call find_neutral_surface_positions_continuous(3, Pint, (/22.,18.,14.,10./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Left T and S, dRdT and dRdS
             Pint, (/16.,12.,8.,4./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Right T and S, dRdT and dRdS
             PiL, PiR, KoL, KoR, hEff)
  call check_nsp(error, KoL, KoR, PiL, PiR, hEff, &
                 (/1,2,2,3,3,3,3,3/), (/1,1,1,1,2,2,3,3/), &
                 (/0.,0.,0.5,0.,0.5,1.,1.,1./), &
                 (/0.,0.,0.,0.5,0.,0.5,0.,1./), &
                 (/0.,0.,5.,5.,5.,0.,0./), "Right column somewhat cooler")
end subroutine test_cont_4

!> Check the continuous neutral surface positions: right column much cooler.
subroutine test_cont_5(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, parameter :: Pint(4) = (/0.,10.,20.,30./) ! Interface positions in both columns [arbitrary]
  real :: PiL(8) ! Fractional positions of the neutral surfaces in the left column [nondim]
  real :: PiR(8) ! Fractional positions of the neutral surfaces in the right column [nondim]
  integer :: KoL(8) ! Indices of the interfaces above the neutral surfaces in the left column
  integer :: KoR(8) ! Indices of the interfaces above the neutral surfaces in the right column
  real :: hEff(7) ! Effective thickness between neutral surfaces [arbitrary]

  call find_neutral_surface_positions_continuous(3, Pint, (/22.,18.,14.,10./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Left T and S, dRdT and dRdS
             Pint, (/9.,7.,5.,3./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Right T and S, dRdT and dRdS
             PiL, PiR, KoL, KoR, hEff)
  call check_nsp(error, KoL, KoR, PiL, PiR, hEff, &
                 (/1,2,3,3,3,3,3,3/), (/1,1,1,1,1,2,3,3/), &
                 (/0.,0.,0.,1.,1.,1.,1.,1./), &
                 (/0.,0.,0.,0.,0.,0.,0.,1./), &
                 (/0.,0.,0.,0.,0.,0.,0./), "Right column much cooler")
end subroutine test_cont_5

!> Check the continuous neutral surface positions: right column with mixed layer.
subroutine test_cont_6(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, parameter :: Pint(4) = (/0.,10.,20.,30./) ! Interface positions in both columns [arbitrary]
  real :: PiL(8) ! Fractional positions of the neutral surfaces in the left column [nondim]
  real :: PiR(8) ! Fractional positions of the neutral surfaces in the right column [nondim]
  integer :: KoL(8) ! Indices of the interfaces above the neutral surfaces in the left column
  integer :: KoR(8) ! Indices of the interfaces above the neutral surfaces in the right column
  real :: hEff(7) ! Effective thickness between neutral surfaces [arbitrary]

  call find_neutral_surface_positions_continuous(3, Pint, (/22.,18.,14.,10./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Left T and S, dRdT and dRdS
             Pint, (/14.,14.,10.,2./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Right T and S, dRdT and dRdS
             PiL, PiR, KoL, KoR, hEff)
  call check_nsp(error, KoL, KoR, PiL, PiR, hEff, &
                 (/1,2,3,3,3,3,3,3/), (/1,1,1,1,2,3,3,3/), &
                 (/0.,0.,0.,0.,0.,1.,1.,1./), &
                 (/0.,0.,0.,0.,0.,0.,0.,1./), &
                 (/0.,0.,0.,0.,10.,0.,0./), "Right column with mixed layer")
end subroutine test_cont_6

!> Check the continuous neutral surface positions: identical columns with mixed layer.
subroutine test_cont_7(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, parameter :: Pint(4) = (/0.,10.,20.,30./) ! Interface positions in both columns [arbitrary]
  real :: PiL(8) ! Fractional positions of the neutral surfaces in the left column [nondim]
  real :: PiR(8) ! Fractional positions of the neutral surfaces in the right column [nondim]
  integer :: KoL(8) ! Indices of the interfaces above the neutral surfaces in the left column
  integer :: KoR(8) ! Indices of the interfaces above the neutral surfaces in the right column
  real :: hEff(7) ! Effective thickness between neutral surfaces [arbitrary]

  call find_neutral_surface_positions_continuous(3, Pint, (/14.,14.,10.,2./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Left T and S, dRdT and dRdS
             Pint, (/14.,14.,10.,2./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Right T and S, dRdT and dRdS
             PiL, PiR, KoL, KoR, hEff)
  call check_nsp(error, KoL, KoR, PiL, PiR, hEff, &
                 (/1,1,2,2,3,3,3,3/), (/1,1,2,2,3,3,3,3/), &
                 (/0.,0.,0.,0.,0.,0.,1.,1./), &
                 (/0.,0.,0.,0.,0.,0.,1.,1./), &
                 (/0.,10.,0.,10.,0.,10.,0./), "Identical columns with mixed layer")
end subroutine test_cont_7

!> Check the continuous neutral surface positions: right column with unstable mixed layer.
subroutine test_cont_8(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, parameter :: Pint(4) = (/0.,10.,20.,30./) ! Interface positions in both columns [arbitrary]
  real :: PiL(8) ! Fractional positions of the neutral surfaces in the left column [nondim]
  real :: PiR(8) ! Fractional positions of the neutral surfaces in the right column [nondim]
  integer :: KoL(8) ! Indices of the interfaces above the neutral surfaces in the left column
  integer :: KoR(8) ! Indices of the interfaces above the neutral surfaces in the right column
  real :: hEff(7) ! Effective thickness between neutral surfaces [arbitrary]

  call find_neutral_surface_positions_continuous(3, Pint, (/14.,14.,10.,2./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Left T and S, dRdT and dRdS
             Pint, (/10.,14.,12.,4./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Right T and S, dRdT and dRdS
             PiL, PiR, KoL, KoR, hEff)
  call check_nsp(error, KoL, KoR, PiL, PiR, hEff, &
                 (/1,2,3,3,3,3,3,3/), (/1,1,1,2,3,3,3,3/), &
                 (/0.,0.,0.,0.,0.,0.,.75,1./), &
                 (/0.,0.,0.,0.,0.,0.25,1.,1./), &
                 (/0.,0.,0.,0.,0.,7.5,0./), "Right column with unstable mixed layer")
end subroutine test_cont_8

!> Check the continuous neutral surface positions: left column with unstable mixed layer.
subroutine test_cont_9(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, parameter :: Pint(4) = (/0.,10.,20.,30./) ! Interface positions in both columns [arbitrary]
  real :: PiL(8) ! Fractional positions of the neutral surfaces in the left column [nondim]
  real :: PiR(8) ! Fractional positions of the neutral surfaces in the right column [nondim]
  integer :: KoL(8) ! Indices of the interfaces above the neutral surfaces in the left column
  integer :: KoR(8) ! Indices of the interfaces above the neutral surfaces in the right column
  real :: hEff(7) ! Effective thickness between neutral surfaces [arbitrary]

  call find_neutral_surface_positions_continuous(3, Pint, (/10.,14.,12.,4./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Left T and S, dRdT and dRdS
             Pint, (/14.,14.,10.,2./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Right T and S, dRdT and dRdS
             PiL, PiR, KoL, KoR, hEff)
  call check_nsp(error, KoL, KoR, PiL, PiR, hEff, &
                 (/1,1,1,2,3,3,3,3/), (/1,2,3,3,3,3,3,3/), &
                 (/0.,0.,0.,0.,0.,0.25,1.,1./), &
                 (/0.,0.,0.,0.,0.,0.,.75,1./), &
                 (/0.,0.,0.,0.,0.,7.5,0./), "Left column with unstable mixed layer")
end subroutine test_cont_9

!> Check the continuous neutral surface positions: two unstable mixed layers.
subroutine test_cont_10(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real, parameter :: Pint(4) = (/0.,10.,20.,30./) ! Interface positions in both columns [arbitrary]
  real :: PiL(8) ! Fractional positions of the neutral surfaces in the left column [nondim]
  real :: PiR(8) ! Fractional positions of the neutral surfaces in the right column [nondim]
  integer :: KoL(8) ! Indices of the interfaces above the neutral surfaces in the left column
  integer :: KoR(8) ! Indices of the interfaces above the neutral surfaces in the right column
  real :: hEff(7) ! Effective thickness between neutral surfaces [arbitrary]

  call find_neutral_surface_positions_continuous(3, Pint, (/8.,12.,10.,2./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Left T and S, dRdT and dRdS
             Pint, (/10.,14.,12.,4./), (/0.,0.,0.,0./), &
             (/-1.,-1.,-1.,-1./), (/1.,1.,1.,1./), & ! Right T and S, dRdT and dRdS
             PiL, PiR, KoL, KoR, hEff)
  call check_nsp(error, KoL, KoR, PiL, PiR, hEff, &
                 (/1,1,1,1,2,3,3,3/), (/1,2,3,3,3,3,3,3/), &
                 (/0.,0.,0.,0.,0.,0.,0.75,1./), &
                 (/0.,0.,0.,0.5,0.5,0.5,1.,1./), &
                 (/0.,0.,0.,0.,0.,6.,0./), "Two unstable mixed layers")
end subroutine test_cont_10

!> Check the discontinuous neutral surface positions: identical columns.
subroutine test_disc_1(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 22.00, 18.00 /)
  TiL(2,:) = (/ 18.00, 14.00 /)
  TiL(3,:) = (/ 14.00, 10.00 /)
  TiR(1,:) = (/ 22.00, 18.00 /)
  TiR(2,:) = (/ 18.00, 14.00 /)
  TiR(3,:) = (/ 14.00, 10.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3 /), & ! KoL
    (/ 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 3 /), & ! KoR
    (/ 0.00, 0.00, 1.00, 1.00, 0.00, 0.00, 1.00, 1.00, 0.00, 0.00, 1.00, 1.00 /), & ! PoL
    (/ 0.00, 0.00, 1.00, 0.00, 0.00, 0.00, 1.00, 0.00, 0.00, 0.00, 1.00, 1.00 /), & ! PoR
    (/ 0.00, 10.00, 0.00, 0.00, 0.00, 10.00, 0.00, 0.00, 0.00, 10.00, 0.00 /), & ! hEff
    "Identical Columns")
end subroutine test_disc_1

!> Check the discontinuous neutral surface positions: right slightly cooler.  Also check the flux of a
!! tracer between the neutral surfaces, which uses its averages over parts of the layers.
subroutine test_disc_2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]
  integer :: KoL(12), KoR(12) ! Index of the layer where the interface is found in the left and right columns
  real :: PoL(12), PoR(12) ! Fractional position of neutral surface within layer KoL of the left column
                           ! or KoR of the right column [nondim]
  real :: hEff(11) ! Effective thickness between two neutral surfaces [arbitrary]
  real :: Flx(11)  ! Flux between pairs of neutral surfaces [arbitrary]
  type(remapping_CS) :: remap_CS ! The remapping control structure for the tracer reconstruction

  TiL(1,:) = (/ 22.00, 18.00 /)
  TiL(2,:) = (/ 18.00, 14.00 /)
  TiL(3,:) = (/ 14.00, 10.00 /)
  TiR(1,:) = (/ 20.00, 16.00 /)
  TiR(2,:) = (/ 16.00, 12.00 /)
  TiR(3,:) = (/ 12.00, 8.00 /)
  KoL = (/ 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 3 /)
  KoR = (/ 1, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3 /)
  PoL = (/ 0.00, 0.50, 1.00, 0.00, 0.50, 0.50, 1.00, 0.00, 0.50, 0.50, 1.00, 1.00 /)
  PoR = (/ 0.00, 0.00, 0.50, 0.50, 1.00, 0.00, 0.50, 0.50, 1.00, 0.00, 0.50, 1.00 /)
  hEff = (/ 0.00, 5.00, 0.00, 5.00, 0.00, 5.00, 0.00, 5.00, 0.00, 5.00, 0.00 /)
  call check_discontinuous(error, TiL, TiR, KoL, KoR, PoL, PoR, hEff, "Right slightly cooler")

  ! The flux of a tracer with layer means of 20, 16 and 12 on the left and 26, 22 and 18 on the right
  ! between these neutral surfaces, which are half a layer apart.  The flux is found with
  ! neutral_surface_T_eval and the PPM_H4 scheme, which has arrays for degree 2 polynomials, but with only
  ! three layers build_reconstructions_1d uses PLM.  Without boundary extrapolation (the default of
  ! NDIFF_BOUNDARY_EXTRAP), this is uniform in the top and bottom layers and linear from 18 to 14 (24 to 20
  ! on the right) in the middle layer.  The averages over the half layers between the surfaces are 20 and 26,
  ! 17 and 26, 15 and 23, 12 and 21, and 12 and 18, and the fluxes are hEff = 5 times their differences.
  ! Using the layer means instead would give 30, 50, 30, 50 and 30.
  call initialize_remapping(remap_CS, 'PPM_H4', boundary_extrapolation=.false.)
  call neutral_surface_flux(3, 12, 2, (/10.,10.,10./), (/10.,10.,10./), & ! nk, nsurf, deg, hL, hR
                            (/20.,16.,12./), (/26.,22.,18./), & ! Tl, Tr
                            PoL, PoR, KoL, KoR, hEff, Flx, .false., 1.0e-30, remap_CS, 1.0e-30)
  call check_real_array(error, Flx, (/0., 30., 0., 45., 0., 40., 0., 45., 0., 30., 0./), &
                        more="Right slightly cooler, flux of a linear tracer", thr=0.)
end subroutine test_disc_2

!> Check the discontinuous neutral surface positions: left slightly cooler.
subroutine test_disc_3(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 20.00, 16.00 /)
  TiL(2,:) = (/ 16.00, 12.00 /)
  TiL(3,:) = (/ 12.00, 8.00 /)
  TiR(1,:) = (/ 22.00, 18.00 /)
  TiR(2,:) = (/ 18.00, 14.00 /)
  TiR(3,:) = (/ 14.00, 10.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3 /), & ! KoL
    (/ 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 3 /), & ! KoR
    (/ 0.00, 0.00, 0.50, 0.50, 1.00, 0.00, 0.50, 0.50, 1.00, 0.00, 0.50, 1.00 /), & ! PoL
    (/ 0.00, 0.50, 1.00, 0.00, 0.50, 0.50, 1.00, 0.00, 0.50, 0.50, 1.00, 1.00 /), & ! PoR
    (/ 0.00, 5.00, 0.00, 5.00, 0.00, 5.00, 0.00, 5.00, 0.00, 5.00, 0.00 /), & ! hEff
    "Left slightly cooler")
end subroutine test_disc_3

!> Check the discontinuous neutral surface positions: right more strongly stratified.
subroutine test_disc_4(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 22.00, 20.00 /)
  TiL(2,:) = (/ 18.00, 16.00 /)
  TiL(3,:) = (/ 14.00, 12.00 /)
  TiR(1,:) = (/ 32.00, 24.00 /)
  TiR(2,:) = (/ 22.00, 14.00 /)
  TiR(3,:) = (/ 12.00, 4.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 1, 1, 1, 2, 2, 3, 3, 3, 3, 3 /), & ! KoL
    (/ 1, 1, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3 /), & ! KoR
    (/ 0.00, 0.00, 0.00, 0.00, 1.00, 0.00, 1.00, 0.00, 0.00, 1.00, 1.00, 1.00 /), & ! PoL
    (/ 0.00, 1.00, 0.00, 0.00, 0.25, 0.50, 0.75, 1.00, 0.00, 0.00, 0.00, 1.00 /), & ! PoR
    (/ 0.00, 0.00, 0.00, 4.00, 0.00, 4.00, 0.00, 0.00, 0.00, 0.00, 0.00 /), & ! hEff
    "Right more strongly stratified")
end subroutine test_disc_4

!> Check the discontinuous neutral surface positions: deep mixed layer on the right.
subroutine test_disc_5(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 22.00, 18.00 /)
  TiL(2,:) = (/ 18.00, 14.00 /)
  TiL(3,:) = (/ 14.00, 10.00 /)
  TiR(1,:) = (/ 14.00, 14.00 /)
  TiR(2,:) = (/ 14.00, 14.00 /)
  TiR(3,:) = (/ 12.00, 8.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 1, 1, 1, 1, 2, 2, 3, 3, 3, 3 /), & ! KoL
    (/ 1, 1, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3 /), & ! KoR
    (/ 0.00, 0.00, 0.00, 0.00, 0.00, 1.00, 0.00, 1.00, 0.00, 0.50, 1.00, 1.00 /), & ! PoL
    (/ 0.00, 1.00, 0.00, 1.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.50, 1.00 /), & ! PoR
    (/ 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 5.00, 0.00 /), & ! hEff
    "Deep Mixed layer on the right")
end subroutine test_disc_5

!> Check the discontinuous neutral surface positions: right unstratified column.
subroutine test_disc_6(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 14.00, 14.00 /)
  TiL(2,:) = (/ 14.00, 12.00 /)
  TiL(3,:) = (/ 10.00, 8.00 /)
  TiR(1,:) = (/ 14.00, 14.00 /)
  TiR(2,:) = (/ 14.00, 14.00 /)
  TiR(3,:) = (/ 14.00, 14.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 3 /), & ! KoL
    (/ 1, 1, 1, 1, 2, 2, 3, 3, 3, 3, 3, 3 /), & ! KoR
    (/ 0.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00 /), & ! PoL
    (/ 0.00, 0.00, 0.00, 1.00, 0.00, 1.00, 0.00, 1.00, 1.00, 1.00, 1.00, 1.00 /), & ! PoR
    (/ 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00 /), & ! hEff
    "Right unstratified column")
end subroutine test_disc_6

!> Check the discontinuous neutral surface positions: right unstratified column.
subroutine test_disc_7(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 14.00, 14.00 /)
  TiL(2,:) = (/ 14.00, 12.00 /)
  TiL(3,:) = (/ 10.00, 8.00 /)
  TiR(1,:) = (/ 14.00, 14.00 /)
  TiR(2,:) = (/ 14.00, 14.00 /)
  TiR(3,:) = (/ 12.00, 4.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 1, 1, 1, 1, 2, 2, 2, 3, 3, 3 /), & ! KoL
    (/ 1, 1, 1, 1, 2, 2, 3, 3, 3, 3, 3, 3 /), & ! KoR
    (/ 0.00, 1.00, 1.00, 1.00, 1.00, 1.00, 0.00, 1.00, 1.00, 0.00, 1.00, 1.00 /), & ! PoL
    (/ 0.00, 0.00, 0.00, 1.00, 0.00, 1.00, 0.00, 0.00, 0.00, 0.25, 0.50, 1.00 /), & ! PoR
    (/ 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 4.00, 0.00 /), & ! hEff
    "Right unstratified column")
end subroutine test_disc_7

!> Check the discontinuous neutral surface positions: identical columns with mixed layer.
subroutine test_disc_8(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 14.00, 14.00 /)
  TiL(2,:) = (/ 14.00, 10.00 /)
  TiL(3,:) = (/ 10.00, 2.00 /)
  TiR(1,:) = (/ 14.00, 14.00 /)
  TiR(2,:) = (/ 14.00, 10.00 /)
  TiR(3,:) = (/ 10.00, 2.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3 /), & ! KoL
    (/ 1, 1, 1, 1, 2, 2, 2, 3, 3, 3, 3, 3 /), & ! KoR
    (/ 0.00, 1.00, 1.00, 1.00, 0.00, 0.00, 1.00, 1.00, 0.00, 0.00, 1.00, 1.00 /), & ! PoL
    (/ 0.00, 0.00, 0.00, 1.00, 0.00, 0.00, 1.00, 0.00, 0.00, 0.00, 1.00, 1.00 /), & ! PoR
    (/ 0.00, 0.00, 0.00, 0.00, 0.00, 10.00, 0.00, 0.00, 0.00, 10.00, 0.00 /), & ! hEff
    "Identical columns with mixed layer")
end subroutine test_disc_8

!> Check the discontinuous neutral surface positions: left interior unstratified.
subroutine test_disc_9(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 14.00, 12.00 /)
  TiL(2,:) = (/ 10.00, 10.00 /)
  TiL(3,:) = (/ 8.00, 2.00 /)
  TiR(1,:) = (/ 14.00, 12.00 /)
  TiR(2,:) = (/ 12.00, 8.00 /)
  TiR(3,:) = (/ 8.00, 2.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 1, 1, 2, 2, 3, 3, 3, 3, 3, 3 /), & ! KoL
    (/ 1, 1, 1, 2, 2, 2, 2, 2, 2, 3, 3, 3 /), & ! KoR
    (/ 0.00, 0.00, 1.00, 1.00, 0.00, 1.00, 0.00, 0.00, 0.00, 0.00, 1.00, 1.00 /), & ! PoL
    (/ 0.00, 0.00, 1.00, 0.00, 0.00, 0.00, 0.00, 1.00, 1.00, 0.00, 1.00, 1.00 /), & ! PoR
    (/ 0.00, 10.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 10.00, 0.00 /), & ! hEff
    "Left interior unstratified")
end subroutine test_disc_9

!> Check the discontinuous neutral surface positions: left mixed layer, right unstable interior.
subroutine test_disc_10(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 12.00, 12.00 /)
  TiL(2,:) = (/ 12.00, 10.00 /)
  TiL(3,:) = (/ 10.00, 6.00 /)
  TiR(1,:) = (/ 12.00, 10.00 /)
  TiR(2,:) = (/ 10.00, 12.00 /)
  TiR(3,:) = (/ 8.00, 4.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3 /), & ! KoL
    (/ 1, 1, 1, 1, 1, 1, 2, 2, 3, 3, 3, 3 /), & ! KoR
    (/ 0.00, 1.00, 0.00, 0.00, 1.00, 0.00, 0.00, 0.00, 0.00, 0.50, 1.00, 1.00 /), & ! PoL
    (/ 0.00, 0.00, 0.00, 0.00, 1.00, 1.00, 0.00, 1.00, 0.00, 0.00, 0.50, 1.00 /), & ! PoR
    (/ 0.00, 0.00, 0.00, 10.00, 0.00, 0.00, 0.00, 0.00, 0.00, 5.00, 0.00 /), & ! hEff
    "Left mixed layer, Right unstable interior")
end subroutine test_disc_10

!> Check the discontinuous neutral surface positions: left thick mixed layer, right unstable mixed.
subroutine test_disc_11(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 14.00, 14.00 /)
  TiL(2,:) = (/ 10.00, 10.00 /)
  TiL(3,:) = (/ 8.00, 6.00 /)
  TiR(1,:) = (/ 10.00, 14.00 /)
  TiR(2,:) = (/ 16.00, 16.00 /)
  TiR(3,:) = (/ 12.00, 4.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3 /), & ! KoL
    (/ 1, 1, 1, 1, 1, 1, 2, 2, 3, 3, 3, 3 /), & ! KoR
    (/ 0.00, 1.00, 0.00, 1.00, 1.00, 1.00, 1.00, 1.00, 0.00, 0.00, 1.00, 1.00 /), & ! PoL
    (/ 0.00, 0.00, 0.00, 0.00, 0.00, 1.00, 0.00, 1.00, 0.00, 0.50, 0.75, 1.00 /), & ! PoR
    (/ 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 4.00, 0.00 /), & ! hEff
    "Left thick mixed layer, Right unstable mixed")
end subroutine test_disc_11

!> Check the discontinuous neutral surface positions: unstable mixed layers, left cooler.
subroutine test_disc_12(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  real :: TiL(3,2) ! Cell edge temperatures in the left column [degC]
  real :: TiR(3,2) ! Cell edge temperatures in the right column [degC]

  TiL(1,:) = (/ 8.00, 12.00 /)
  TiL(2,:) = (/ 12.00, 10.00 /)
  TiL(3,:) = (/ 8.00, 4.00 /)
  TiR(1,:) = (/ 10.00, 14.00 /)
  TiR(2,:) = (/ 14.00, 12.00 /)
  TiR(3,:) = (/ 10.00, 6.00 /)
  call check_discontinuous(error, TiL, TiR, &
    (/ 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3 /), & ! KoL
    (/ 1, 1, 1, 1, 2, 2, 2, 3, 3, 3, 3, 3 /), & ! KoR
    (/ 0.00, 1.00, 1.00, 1.00, 0.00, 0.00, 0.00, 1.00, 0.00, 0.00, 0.50, 1.00 /), & ! PoL
    (/ 0.00, 0.00, 0.00, 1.00, 0.00, 1.00, 1.00, 0.00, 0.00, 0.50, 1.00, 1.00 /), & ! PoR
    (/ 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 5.00, 0.00 /), & ! hEff
    "Unstable mixed layers, left cooler")
end subroutine test_disc_12

!> Check the discontinuous neutral surface positions between two columns with the full Wright equation of
!! state, which is nonlinear and compressible, at pressures of up to 3e7 Pa, with each of the three forms of
!! the density difference (DELTA_RHO_FORM) and the default method of finding the positions (method 3).  The
!! columns are set by nonlinear_eos_positions.  The three forms find different positions, and the positions
!! found with each form are checked against density differences of the same form that are calculated here
!! directly from the equation of state at the positions found.
subroutine test_disc_nonlinear_eos(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  integer, parameter :: nk = 3 ! The number of layers in each column
  character(len=14), parameter :: forms(3) = [character(len=14) :: 'full', 'mid_pressure', 'local_pressure']
  type(neutral_diffusion_CS) :: CS ! Neutral diffusion control structure
  real, dimension(nk,2) :: TiL, TiR ! Cell edge temperatures in the left and right columns [degC]
  real, dimension(nk,2) :: SiL, SiR ! Cell edge salinities in the left and right columns [ppt]
  real, dimension(nk,2) :: Pres ! Interface pressures, which are the same in both columns [Pa]
  integer :: KoL(4*nk), KoR(4*nk) ! Index of the layer where the surface is found in the left and right columns
  real :: PoL(4*nk,3), PoR(4*nk,3) ! Fractional positions of the neutral surfaces within layer KoL of the left
                                   ! column or KoR of the right column with each form [nondim]
  real :: T(2), S(2), P(2) ! Temperature [degC], salinity [ppt] and pressure [Pa] on the two sides of a surface
  real :: rho(2) ! In situ densities at the two sides of a surface [kg m-3]
  real :: dRdT(2) ! Partial derivatives of density with temperature [kg m-3 degC-1]
  real :: dRdS(2) ! Partial derivatives of density with salinity [kg m-3 ppt-1]
  real :: drho ! The density difference across a surface [kg m-3]
  real :: drho_max ! The largest magnitude of the density difference across the surfaces [kg m-3]
  real :: pos_diff ! The largest difference in the positions found with two forms [nondim]
  integer :: f, n, ks ! Indices of forms, sides and surfaces

  allocate(CS%EOS)
  call EOS_manual_init(CS%EOS, form_of_EOS=EOS_WRIGHT_FULL)
  CS%ref_pres = -1. ! Use the in situ pressures

  do f = 1, 3
    CS%delta_rho_form = forms(f)
    call nonlinear_eos_positions(CS, TiL, SiL, TiR, SiR, Pres, KoL, KoR, PoL(:,f), PoR(:,f))
    call check_int_array(error, KoL, (/ 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 3 /), trim(forms(f))//": KoL")
    call check_int_array(error, KoR, (/ 1, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3 /), trim(forms(f))//": KoR")

    ! Where a surface is within a layer on one side, it was found by searching from an interface on the other
    ! side, and the density difference of this form across it should be 0.
    drho_max = 0.
    do ks = 1, 4*nk
      if ((PoL(ks,f) > 0. .and. PoL(ks,f) < 1.) .eqv. (PoR(ks,f) > 0. .and. PoR(ks,f) < 1.)) cycle
      T(1) = TiL(KoL(ks),1) + PoL(ks,f) * (TiL(KoL(ks),2) - TiL(KoL(ks),1)) ; S(1) = SiL(KoL(ks),1)
      P(1) = Pres(KoL(ks),1) * (1. - PoL(ks,f)) + Pres(KoL(ks),2) * PoL(ks,f)
      T(2) = TiR(KoR(ks),1) + PoR(ks,f) * (TiR(KoR(ks),2) - TiR(KoR(ks),1)) ; S(2) = SiR(KoR(ks),1)
      P(2) = Pres(KoR(ks),1) * (1. - PoR(ks,f)) + Pres(KoR(ks),2) * PoR(ks,f)
      if (f == 1) then ! The difference of the densities at the mean pressure
        do n = 1, 2 ; call calculate_density(T(n), S(n), 0.5*(P(1) + P(2)), rho(n), CS%EOS) ; enddo
        drho = rho(1) - rho(2)
      else ! The mean of the derivatives at the mean pressure or at the local pressures times the differences
        do n = 1, 2
          if (f == 2) call calculate_density_derivs(T(n), S(n), 0.5*(P(1) + P(2)), dRdT(n), dRdS(n), CS%EOS)
          if (f == 3) call calculate_density_derivs(T(n), S(n), P(n), dRdT(n), dRdS(n), CS%EOS)
        enddo
        drho = 0.5 * ((dRdT(1) + dRdT(2)) * (T(1) - T(2)) + (dRdS(1) + dRdS(2)) * (S(1) - S(2)))
      endif
      drho_max = max(drho_max, abs(drho))
    enddo
    ! The largest of these is 6.7e-16 kg m-3 with gfortran.  The tolerance allows for the full form, which
    ! takes the difference of densities near 1040 kg m-3, where an ulp is 2.3e-13 kg m-3.
    call check_real(error, drho_max, 0., thr=1.e-12, &
                    more="largest density difference across the neutral surfaces, "//trim(forms(f)))
  enddo
  ! The positions found with the three forms differ by 1.9e-3 (full and mid_pressure), 4.3e-3 (full and
  ! local_pressure) and 2.4e-3 (mid_pressure and local_pressure).
  do f = 1, 3 ; do n = f+1, 3
    pos_diff = max(maxval(abs(PoL(:,f) - PoL(:,n))), maxval(abs(PoR(:,f) - PoR(:,n))))
    call check(error, pos_diff > 1.e-3, more="the positions found with "//trim(forms(f))//" and "// &
               trim(forms(n))//" differ, by "//to_string(pos_diff))
  enddo ; enddo

  deallocate(CS%EOS)
end subroutine test_disc_nonlinear_eos

!> A reference pressure of 0 (NDIFF_REF_PRES = 0) should give the same neutral surfaces as a tiny positive
!! reference pressure, as the density derivatives in the mid_pressure form and in neutral_diffusion_calc_coeffs
!! are then taken at the reference pressure (as the parameter description says: only a negative reference
!! pressure means that the local pressure is used).  The columns are those of test_disc_nonlinear_eos.
!!
!! Known bug #168: calc_delta_rho_and_derivs uses the reference pressure only if it is greater than 0
!! for the full and local_pressure forms, so with a reference pressure of exactly 0 those forms use the in
!! situ pressures.  The checks of those two forms fail until the bug is fixed, as the positions with
!! references of 0 and 1e-30 Pa differ by 0.31.  The mid_pressure form is consistent.
subroutine test_ref_pres_zero(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  ! Local variables
  integer, parameter :: nk = 3 ! The number of layers in each column
  character(len=14), parameter :: forms(3) = [character(len=14) :: 'full', 'mid_pressure', 'local_pressure']
  type(neutral_diffusion_CS) :: CS ! Neutral diffusion control structure
  real, dimension(nk,2) :: TiL, TiR ! Cell edge temperatures in the left and right columns [degC]
  real, dimension(nk,2) :: SiL, SiR ! Cell edge salinities in the left and right columns [ppt]
  real, dimension(nk,2) :: Pres ! Interface pressures, which are the same in both columns [Pa]
  integer :: KoL(4*nk,2), KoR(4*nk,2) ! Index of the layer where the surface is found in the left and right
                                      ! columns with the two reference pressures
  real :: PoL(4*nk,2), PoR(4*nk,2) ! Fractional positions of the neutral surfaces within layer KoL of the left
                                   ! column or KoR of the right column with the two reference pressures [nondim]
  integer :: f ! The index of the form

  allocate(CS%EOS)
  call EOS_manual_init(CS%EOS, form_of_EOS=EOS_WRIGHT_FULL)
  do f = 1, 3
    CS%delta_rho_form = forms(f)
    CS%ref_pres = 0.
    call nonlinear_eos_positions(CS, TiL, SiL, TiR, SiR, Pres, KoL(:,1), KoR(:,1), PoL(:,1), PoR(:,1))
    CS%ref_pres = 1.e-30
    call nonlinear_eos_positions(CS, TiL, SiL, TiR, SiR, Pres, KoL(:,2), KoR(:,2), PoL(:,2), PoR(:,2))
    call check_int_array(error, KoL(:,1), KoL(:,2), &
                         "KoL with reference pressures of 0 and 1e-30 Pa, "//trim(forms(f))//" (bug #168)")
    call check_int_array(error, KoR(:,1), KoR(:,2), &
                         "KoR with reference pressures of 0 and 1e-30 Pa, "//trim(forms(f))//" (bug #168)")
    call check_real_array(error, PoL(:,1), PoL(:,2), thr=1.e-12, &
                          more="PoL with reference pressures of 0 and 1e-30 Pa, "//trim(forms(f))//" (bug #168)")
    call check_real_array(error, PoR(:,1), PoR(:,2), thr=1.e-12, &
                          more="PoR with reference pressures of 0 and 1e-30 Pa, "//trim(forms(f))//" (bug #168)")
  enddo
  deallocate(CS%EOS)
end subroutine test_ref_pres_zero

!> Find the discontinuous neutral surface positions between two columns of three layers with linear
!! profiles of temperature and uniform salinity, with the equation of state, form of the density difference
!! and reference pressure in CS, and the default method of finding the positions (method 3).  The interfaces
!! are at pressures of 0, 1e7, 2e7 and 3e7 Pa in both columns.  The left column has T from 20 degC at the top
!! to 8 degC at the bottom and S = 35 ppt, and the right column is 6 degC cooler and 1 ppt fresher, so the
!! neutral surfaces are where the changes in T and S compensate.
subroutine nonlinear_eos_positions(CS, TiL, SiL, TiR, SiR, Pres, KoL, KoR, PoL, PoR)
  type(neutral_diffusion_CS), intent(inout) :: CS  !< Neutral diffusion control structure
  real,    intent(out) :: TiL(3,2)  !< Cell edge temperatures in the left column [degC]
  real,    intent(out) :: SiL(3,2)  !< Cell edge salinities in the left column [ppt]
  real,    intent(out) :: TiR(3,2)  !< Cell edge temperatures in the right column [degC]
  real,    intent(out) :: SiR(3,2)  !< Cell edge salinities in the right column [ppt]
  real,    intent(out) :: Pres(3,2) !< Interface pressures, which are the same in both columns [Pa]
  integer, intent(out) :: KoL(12)   !< Index of the layer where the surface is found in the left column
  integer, intent(out) :: KoR(12)   !< Index of the layer where the surface is found in the right column
  real,    intent(out) :: PoL(12)   !< Fractional positions of the surfaces in layer KoL of the left column [nondim]
  real,    intent(out) :: PoR(12)   !< Fractional positions of the surfaces in layer KoR of the right column [nondim]
  ! Local variables
  integer, parameter :: nk = 3 ! The number of layers in each column
  real, dimension(nk)   :: h ! Layer thicknesses [arbitrary]
  real, dimension(nk,2) :: ppoly_T_l, ppoly_T_r ! Linear reconstructions of T [degC]
  real, dimension(nk,2) :: ppoly_S_l, ppoly_S_r ! Linear reconstructions of S [ppt]
  logical, dimension(nk) :: stable_l, stable_r ! True where the cell is stably stratified
  real :: hEff(4*nk-1) ! Effective thickness between two neutral surfaces [arbitrary]
  integer :: k ! A layer index

  CS%neutral_pos_method = 3
  CS%max_iter = 10 ; CS%drho_tol = 0. ; CS%x_tol = 0.
  h(:) = 10.
  do k = 1, nk
    Pres(k,1) = 1.e7 * real(k-1) ; Pres(k,2) = 1.e7 * real(k)
    TiL(k,:) = (/ 24. - 4.*real(k), 20. - 4.*real(k) /) ; SiL(k,:) = 35.
    TiR(k,:) = TiL(k,:) - 6. ; SiR(k,:) = 34.
    ppoly_T_l(k,:) = (/ TiL(k,1), TiL(k,2) - TiL(k,1) /) ; ppoly_S_l(k,:) = (/ SiL(k,1), 0. /)
    ppoly_T_r(k,:) = (/ TiR(k,1), TiR(k,2) - TiR(k,1) /) ; ppoly_S_r(k,:) = (/ SiR(k,1), 0. /)
  enddo
  call mark_unstable_cells( CS, nk, TiL, SiL, Pres, stable_l )
  call mark_unstable_cells( CS, nk, TiR, SiR, Pres, stable_r )
  call find_neutral_surface_positions_discontinuous(CS, nk, Pres, h, TiL, SiL, ppoly_T_l, ppoly_S_l, &
           stable_l, Pres, h, TiR, SiR, ppoly_T_r, ppoly_S_r, stable_r, PoL, PoR, KoL, KoR, hEff)
end subroutine nonlinear_eos_positions

!> Check find_neutral_pos_linear for a variety of linearized equations of state.
subroutine test_linear_pos(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(neutral_diffusion_CS) :: CS ! Neutral diffusion control structure
  real :: root ! The exact position of a neutral surface [nondim]

  ! find_neutral_pos_linear only uses max_iter, drho_tol and x_tol from the control structure.  The
  ! equation of state, delta_rho_form, neutral_pos_method and ref_pres are set here for completeness
  ! only, as they were in the original form of these tests, and do not affect the results.
  allocate(CS%EOS)
  call EOS_manual_init(CS%EOS, form_of_EOS=EOS_LINEAR, dRho_dT=-1., dRho_dS=2.)
  ! Tests for linearized version of searching the layer for neutral surface position
  CS%delta_rho_form = 'mid_pressure'
  CS%neutral_pos_method = 1
  CS%ref_pres = -1.
  CS%max_iter = 10
  ! Unit tests require explicit initialization of tolerance
  CS%Drho_tol = 0.
  CS%x_tol = 0.

  ! EOS linear in T, uniform alpha
  call check_real(error, find_neutral_pos_linear(CS, 0., 10., 35., -0.2, 0., -0.2, 0., -0.2, 0., &
                                               (/12.,-4./), (/34.,0./)), 0.5, &
                  more="Temp Uniform Linearized Alpha/Beta", thr=2.*epsilon(1.))
  ! EOS linear in S, uniform beta
  call check_real(error, find_neutral_pos_linear(CS, 0., 10., 35., 0., 0.8, 0., 0.8, 0., 0.8, &
                                               (/12.,0./), (/34.,2./)), 0.5, &
                  more="Salt Uniform Linearized Alpha/Beta", thr=2.*epsilon(1.))
  ! EOS linear in T/S, uniform alpha/beta
  call check_real(error, find_neutral_pos_linear(CS, 0., 10., 35., -0.5, 0.5, -0.5, 0.5, -0.5, 0.5, &
                                               (/12.,-4./), (/34.,2./)), 0.5, &
                  more="Temp/salt Uniform Linearized Alpha/Beta", thr=2.*epsilon(1.))
  ! EOS linear in T, insensitive to So
  call check_real(error, find_neutral_pos_linear(CS, 0., 10., 35., -0.2, 0., -0.4, 0., -0.6, 0., &
                                               (/12.,-4./), (/34.,0./)), 0.5, &
                  more="Temp stratified Linearized Alpha/Beta", thr=2.*epsilon(1.))
  ! EOS linear in S, insensitive to T
  call check_real(error, find_neutral_pos_linear(CS, 0., 10., 35., 0., 0.8, 0., 1.0, 0., 0.5, &
                                               (/12.,0./), (/34.,2./)), 0.5, &
                  more="Salt stratified Linearized Alpha/Beta", thr=2.*epsilon(1.))

  ! In all of the cases above T and S reach T_ref and S_ref at the same point, so the root is 0.5 whatever
  ! the density derivatives are.  In the cases below the changes in T and S compensate each other, so that
  ! the root depends on the derivatives.  With T = 12 - 4 z and S = 35 + z, and uniform derivatives of
  ! -0.2 and 0.8, drho = -0.4 + 1.6 z, so the root is 0.25, which the first Newton step finds exactly.
  call check_real(error, find_neutral_pos_linear(CS, 0., 10., 35., -0.2, 0.8, -0.2, 0.8, -0.2, 0.8, &
                                               (/12.,-4./), (/35.,1./)), 0.25, &
                  more="Compensating T and S, uniform Linearized Alpha/Beta", thr=0.)
  ! With dRdT varying linearly from -0.2 at the top to -0.6 at the bottom, drho = 0.8 z**2 + 1.2 z - 0.4,
  ! whose root is (sqrt(2.72) - 1.2) / 1.6.  The rounding of S = 35 + z, where half an ulp is 16 epsilon,
  ! limits the accuracy of the root found to about 8 epsilon.  The difference is 6.25 epsilon with gfortran.
  root = (sqrt(2.72) - 1.2) / 1.6
  call check_real(error, find_neutral_pos_linear(CS, 0., 10., 35., -0.2, 0.8, -0.2, 0.8, -0.6, 0.8, &
                                               (/12.,-4./), (/35.,1./)), root, &
                  more="Compensating T and S, stratified Linearized Alpha", thr=16.*epsilon(1.))
  ! If drho is already positive at the lower bound z0, z0 is returned without iterating.  Here T = 8 + 4 z
  ! and drho = 0.4 - 0.8 z, which is 0.2 at z0 = 0.25, while iterating would find the root at 0.5.
  call check_real(error, find_neutral_pos_linear(CS, 0.25, 10., 35., -0.2, 0.8, -0.2, 0.8, -0.2, 0.8, &
                                               (/8.,4./), (/35.,0./)), 0.25, &
                  more="Lower bound already denser than the reference", thr=0.)
  ! With S = 34 + 1.25 z and dRdS varying from 0.1 at the top to 0.3 at the bottom, and a reference dRdS
  ! of 0.1, drho = 0.5 * (0.2 + 0.2 z) * (1.25 z - 1), so the root is 0.8.  The first Newton step from
  ! z = 0 goes to z = 4, outside of the layer, so a bisection step to z = 0.5 is taken instead.  The
  ! difference from the root is 4.5 epsilon with gfortran, which is limited by the rounding of S.
  call check_real(error, find_neutral_pos_linear(CS, 0., 10., 35., 0., 0.1, 0., 0.1, 0., 0.3, &
                                               (/10.,0./), (/34.,1.25/)), 0.8, &
                  more="Newton step out of the layer, converged", thr=16.*epsilon(1.))
  ! With a single iteration the result is the bisection step.
  CS%max_iter = 1
  call check_real(error, find_neutral_pos_linear(CS, 0., 10., 35., 0., 0.1, 0., 0.1, 0., 0.3, &
                                               (/10.,0./), (/34.,1.25/)), 0.5, &
                  more="Newton step out of the layer, first bisection", thr=0.)
  ! With S = 34 + z and the same derivatives, drho is exactly 0 at the bottom, so 1 is returned without
  ! iterating.  A single iteration would otherwise give a bisection step to z = 0.5, as drho_dz is 0 at z = 0.
  call check_real(error, find_neutral_pos_linear(CS, 0., 10., 35., 0., 0.1, 0., 0.1, 0., 0.3, &
                                               (/10.,0./), (/34.,1./)), 1.0, &
                  more="Neutral at the bottom of the layer", thr=0.)
  CS%max_iter = 10

  deallocate(CS%EOS)
end subroutine test_linear_pos

!> Check the neutral surface positions between two discontinuous columns, each with three layers of
!! thickness 10, a linear equation of state that depends only on temperature, and no salinity.  The
!! positions are found with each of the three values of NEUTRAL_POS_METHOD: 1 interpolates linearly
!! between the density differences at the top and bottom of a layer, 2 uses Newton's method with
!! derivatives that vary linearly within a layer, and 3 (the default) uses the full equation of state
!! with regula falsi.  With a linear equation of state and temperatures that are linear within each
!! layer, the density difference is linear in position within a layer, so all three methods find the
!! same positions.  Every expected position is a multiple of 0.25, and all three methods are exact.
subroutine check_discontinuous(error, TiL, TiR, KoL0, KoR0, PoL0, PoR0, hEff0, title)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  real,             intent(in) :: TiL(3,2)  !< Cell edge temperatures in the left column [degC]
  real,             intent(in) :: TiR(3,2)  !< Cell edge temperatures in the right column [degC]
  integer,          intent(in) :: KoL0(12)  !< Expected index of the layer in the left column
  integer,          intent(in) :: KoR0(12)  !< Expected index of the layer in the right column
  real,             intent(in) :: PoL0(12)  !< Expected fractional positions in the left column [nondim]
  real,             intent(in) :: PoR0(12)  !< Expected fractional positions in the right column [nondim]
  real,             intent(in) :: hEff0(11) !< Expected effective thicknesses between neutral surfaces [arbitrary]
  character(len=*), intent(in) :: title     !< A label for this set of checks
  ! Local variables
  integer, parameter :: nk = 3 ! The number of layers in each column
  type(neutral_diffusion_CS) :: CS ! Neutral diffusion control structure
  real, dimension(nk)   :: Sl, Sr ! Layer salinities [ppt]
  real, dimension(nk)   :: hL, hR ! Layer thicknesses [arbitrary]
  real, dimension(nk,2) :: SiL, SiR ! Cell edge salinities [ppt]
  real, dimension(nk,2) :: Pres_l, Pres_r ! Interface pressures [arbitrary]
  real, dimension(nk,2) :: ppoly_T_l, ppoly_T_r ! Linear reconstruction for T [degC]
  real, dimension(nk,2) :: ppoly_S_l, ppoly_S_r ! Linear reconstruction for S [ppt]
  logical, dimension(nk) :: stable_l, stable_r ! True where the cell is stably stratified
  integer :: KoL(12), KoR(12) ! Index of the layer where the interface is found in the left and right columns
  real :: PoL(12), PoR(12) ! Fractional position of neutral surface within layer KoL of the left column
                           ! or KoR of the right column [nondim]
  real :: hEff(11) ! Effective thickness between two neutral surfaces [arbitrary]
  integer :: k      ! A layer index
  integer :: method ! The method used to find the neutral positions within a layer

  ! Salinity is 0 for all these tests
  allocate(CS%EOS)
  call EOS_manual_init(CS%EOS, form_of_EOS=EOS_LINEAR, dRho_dT=-1., dRho_dS=0.)
  Sl(:) = 0. ; Sr(:) = 0. ; SiL(:,:) = 0. ; SiR(:,:) = 0.
  ppoly_T_l(:,:) = 0. ; ppoly_T_r(:,:) = 0.
  ppoly_S_l(:,:) = 0. ; ppoly_S_r(:,:) = 0.
  ! Initialize any control structures needed for unit tests
  CS%ref_pres = -1.

  hL = (/10.,10.,10./) ; hR = (/10.,10.,10./)
  Pres_l(1,1) = 0. ; Pres_l(1,2) = hL(1) ; Pres_r(1,1) = 0. ; Pres_r(1,2) = hR(1)
  do k = 2,nk
    Pres_l(k,1) = Pres_l(k-1,2)
    Pres_l(k,2) = Pres_l(k,1) + hL(k)
    Pres_r(k,1) = Pres_r(k-1,2)
    Pres_r(k,2) = Pres_r(k,1) + hR(k)
  enddo
  CS%delta_rho_form = 'mid_pressure'
  ! The iterative methods (2 and 3) need these, which are set as in test_linear_pos.
  CS%max_iter = 10 ; CS%drho_tol = 0. ; CS%x_tol = 0.

  call mark_unstable_cells( CS, nk, TiL, SiL, Pres_l, stable_l )
  call mark_unstable_cells( CS, nk, TiR, SiR, Pres_r, stable_r )
  do method = 1, 3
    CS%neutral_pos_method = method
    ! Method 1 does not use the reconstructions, so they are left at 0 for it, as in the original tests.
    if (method > 1) then
      do k = 1, nk
        ppoly_T_l(k,:) = (/ TiL(k,1), TiL(k,2) - TiL(k,1) /)
        ppoly_T_r(k,:) = (/ TiR(k,1), TiR(k,2) - TiR(k,1) /)
      enddo
    endif
    call find_neutral_surface_positions_discontinuous(CS, nk, Pres_l, hL, TiL, SiL, ppoly_T_l, ppoly_S_l, &
             stable_l, Pres_r, hR, TiR, SiR, ppoly_T_r, ppoly_S_r, stable_r, PoL, PoR, KoL, KoR, hEff)
    call check_nsp(error, KoL, KoR, PoL, PoR, hEff, KoL0, KoR0, PoL0, PoR0, hEff0, &
                   trim(title)//" (NEUTRAL_POS_METHOD = "//to_string(method)//")")
  enddo

  deallocate(CS%EOS)
end subroutine check_discontinuous

!> Check the output of a search for neutral surface positions against the expected values.  Every
!! comparison is exact and each of the five output arrays is reported separately.
subroutine check_nsp(error, KoL, KoR, pL, pR, hEff, KoL0, KoR0, pL0, pR0, hEff0, title)
  type(error_type), allocatable, intent(inout) :: error !< Accumulated failures for the test
  integer,          intent(in) :: KoL(:)   !< Index of first left interface above neutral surface
  integer,          intent(in) :: KoR(:)   !< Index of first right interface above neutral surface
  real,             intent(in) :: pL(:)    !< Fractional position of neutral surface within layer
                                           !! KoL of left column [nondim]
  real,             intent(in) :: pR(:)    !< Fractional position of neutral surface within layer
                                           !! KoR of right column [nondim]
  real,             intent(in) :: hEff(:)  !< Effective thickness between two neutral surfaces [arbitrary]
  integer,          intent(in) :: KoL0(:)  !< Correct value for KoL
  integer,          intent(in) :: KoR0(:)  !< Correct value for KoR
  real,             intent(in) :: pL0(:)   !< Correct value for pL [nondim]
  real,             intent(in) :: pR0(:)   !< Correct value for pR [nondim]
  real,             intent(in) :: hEff0(:) !< Correct value for hEff [arbitrary]
  character(len=*), intent(in) :: title    !< A label for this set of checks
  ! Local variables

  call check_int_array(error, KoL, KoL0, trim(title)//": KoL")
  call check_int_array(error, KoR, KoR0, trim(title)//": KoR")
  call check_real_array(error, pL, pL0, more=trim(title)//": pL", thr=0.)
  call check_real_array(error, pR, pR0, more=trim(title)//": pR", thr=0.)
  call check_real_array(error, hEff, hEff0, more=trim(title)//": hEff", thr=0.)
end subroutine check_nsp

end module MOM_neutral_diffusion_tests
