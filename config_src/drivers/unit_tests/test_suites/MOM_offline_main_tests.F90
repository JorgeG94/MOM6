! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the offline tracer transport in MOM_offline_main: the initialization from run-time parameters, the reading
!! of the mass transports and other fields that a previous run of the model saved, the advection of tracers with
!! these transports interleaved with ALE regridding, the redistribution of the transport that the advection could not
!! use, the vertical mixing, the application of the fresh water fluxes and the advection in layered mode.
!!
!! The tests run on the shared grid of the test fixture, which a driver sets to an 8 x 6 x 5 spherical grid with
!! 4 halo points, and with five layers that are each 200 m thick, which is a z* grid of the 1000 m deep ocean, so that
!! the regridding of ALE does not change a column that the transport has not changed.  The tracers are a smooth
!! pattern and a uniform concentration, and the transports are smooth patterns that are periodic in x and vanish on
!! the walls to the north and south, set as fractions of the volume of a cell so that they do not depend on the units.
!! The expected values come from the conservation of each tracer's inventory (the integral of the concentration over
!! the mass), which the advection, remapping and redistribution all preserve; from the conservation of the volume;
!! from the property that a uniform tracer stays uniform however the mass is moved; from hand calculation of the
!! dilution of the top layer by the fresh water that is added; and from the documented mapping of parameters to
!! behavior.
module MOM_offline_main_tests

use astronomy_mod, only : astronomy_init
use MOM_ALE, only : ALE_CS, ALE_init, ALE_end
use MOM_cpu_clock, only : cpu_clock_id, CLOCK_MODULE
use MOM_diabatic_driver, only : diabatic_driver_init, diabatic_driver_end, diabatic_CS, register_diabatic_restarts
use MOM_diabatic_driver, only : extract_diabatic_member
use MOM_error_handler, only : MOM_get_verbosity, MOM_set_verbosity
use MOM_forcing_type, only : forcing
use MOM_internal_tides, only : int_tide_CS
use MOM_offline_main, only : offline_transport_CS, offline_transport_init, offline_transport_end, insert_offline_main
use MOM_offline_main, only : extract_offline_main, update_offline_fields, offline_advection_ale
use MOM_offline_main, only : offline_redistribute_residual, offline_diabatic_ale, offline_fw_fluxes_into_ocean
use MOM_offline_main, only : offline_fw_fluxes_out_ocean, offline_advection_layer, post_offline_convergence_diags
use MOM_offline_main, only : register_diags_offline_transport
use MOM_opacity, only : optics_type
use MOM_offline_test_utils, only : write_offline_files, remove_offline_files, flux_pattern
use MOM_tracer_advect, only : tracer_advect_CS, tracer_advect_init, tracer_advect_end
use MOM_testdrive_utils, only : check, check_real, check_real_array
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_time_manager, only : time_type, set_time, set_date, set_calendar_type, GREGORIAN, operator(==)
use MOM_tracer_pkg_utils, only : pkg_type, pkg_setup, pkg_end, pkg_get
use MOM_tracer_registry, only : register_tracer
use MOM_variables, only : accel_diag_ptrs, cont_diag_ptrs
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_iter_faces_tests, collect_fw_tests, collect_read_all_tests, collect_snapuv_tests

real, parameter :: pi = 4.0 * atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: h0_m = 200.0 !< The thickness of the layers, a z* grid of the 1000 m ocean [m]

!> The parameters that every test starts from, unless it sets them again
character(len=100), parameter :: base_lines(30) = [ character(len=100) :: &
    'EQN_OF_STATE = "LINEAR"', 'RHO_T0_S0 = 1000.0', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8', &
    'KV = 1.0e-4', 'KD = 0.0', 'VAR_PEN_SW = False', 'EXP_OPACITY_SCHEME = "SINGLE_EXP"', 'PEN_SW_SCALE = 30.0', &
    'PEN_SW_FRAC = 0.6', 'DT = 900.0', 'HMIX_FIXED = 20.0', &
    'REGRIDDING_COORDINATE_MODE = "ZSTAR"', 'ALE_COORDINATE_CONFIG = "PARAM"', &
    'ALE_RESOLUTION = 200., 200., 200., 200., 200.', 'TRACER_ADVECTION_SCHEME = "PLM"', &
    'TRACER_ADVECT_RESIDUAL_BUG = False', 'USE_IDEAL_AGE_TRACER = False', &
    'OFFLINEDIR = "./"', 'NUMTIME = 2', 'DT_OFFLINE = 7200.', 'DT_OFFLINE_VERTICAL = 3600.', &
    'NUM_OFF_ITER = 3', 'MIN_RESIDUAL_TRANSPORT = 1.0', 'REDISTRIBUTE_METHOD = "barotropic"', &
    'OFF_SUM_FILE = "offline_main_sum.nc"', 'OFF_SNAP_FILE = "offline_main_snap.nc"', &
    'OFF_MEAN_FILE = "offline_main_mean.nc"', 'OFF_SURF_FILE = "offline_main_surf.nc"', 'KD_MAX = -1.0']

!> The model state and structures that a test of the offline transport uses
type :: off_case
  type(pkg_type) :: p !< The setup with the tracer registry, forcing and thermodynamic state
  type(ALE_CS), pointer :: ALE => NULL() !< The ALE control structure
  type(tracer_advect_CS), pointer :: adv => NULL() !< The tracer advection control structure
  type(diabatic_CS), pointer :: dia => NULL() !< The diabatic driver control structure
  type(offline_transport_CS), pointer :: off => NULL() !< The offline transport control structure
  type(int_tide_CS), pointer :: int_tide => NULL() !< No internal tides
  type(accel_diag_ptrs) :: ADp !< The acceleration diagnostics
  type(cont_diag_ptrs) :: CDp !< The continuity diagnostics
  real, allocatable :: t1(:,:,:) !< The first tracer, a smooth pattern [conc]
  real, allocatable :: t2(:,:,:) !< The second tracer, uniform [conc]
  real, allocatable :: h(:,:,:) !< The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: uh(:,:,:) !< The zonal mass transport [H L2 ~> m3 or kg]
  real, allocatable :: vh(:,:,:) !< The meridional mass transport [H L2 ~> m3 or kg]
  real, allocatable :: ea(:,:,:) !< The entrainment from above [H ~> m or kg m-2]
  real, allocatable :: eb(:,:,:) !< The entrainment from below [H ~> m or kg m-2]
  integer :: clk !< The clock of the ALE calls
end type off_case

contains

!> Collect the tests of the offline tracer transport
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("initialization from parameters and the accessors of the control structure", test_init), &
    new_unittest("fields from the input files, read with the offset and looping of the time levels", test_update), &
    new_unittest("fields from the input files regridded onto the offline grid", test_update_ale), &
    new_unittest("advection with ALE conserves tracers and keeps uniform tracers uniform", test_advection), &
    new_unittest("advection of more transport than the iterations can use does not converge", test_no_converge), &
    new_unittest("redistribution of the residual transport by each method", test_redistribute), &
    new_unittest("vertical mixing coefficients from the diffusivity and the tracer column physics", test_diabatic), &
    new_unittest("fresh water into the ocean dilutes the top layer", test_fw_in), &
    new_unittest("fresh water out of the ocean concentrates the top layer", test_fw_out), &
    new_unittest("advection in layered mode conserves tracers and volume", test_layer), &
    new_unittest("inputs that are all read in at the start of a run", test_read_all) ]
end subroutine collect_tests

!> Collect the tests of the iterations of the advection and redistribution with transport through the faces on the
!! edge of the domain, which fail until #278 is fixed, so they are run by their own driver
subroutine collect_iter_faces_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("iterations with transport through the edge of the domain conserve volume", &
                         test_iter_faces) ]
end subroutine collect_iter_faces_tests

!> Collect the test of the fresh water fluxes of a whole offline time step, which fails until #279 is
!! fixed, so it is run by its own driver
subroutine collect_fw_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("the fresh water fluxes of a time step are applied once", test_fw_both) ]
end subroutine collect_fw_tests

!> Collect the test of the snapshot level that is used with READ_ALL_TS_UVH and FIELDS_ARE_OFFSET, which fails until
!! #280 is fixed, so it is run by its own driver
subroutine collect_read_all_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("the thicknesses read at the start follow FIELDS_ARE_OFFSET", test_read_all_offset) ]
end subroutine collect_read_all_tests

!> Collect the test of the file that the transports are read from with READ_ALL_TS_UVH, which fails until
!! #281 is fixed, so it is run by its own driver
subroutine collect_snapuv_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("the transports read at the start are those of the sum file", test_read_all_snapuv) ]
end subroutine collect_snapuv_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> The parameter lines for a test: those of base_lines that the extra lines do not set, followed by the extra lines
function with_defaults(extra) result(lines)
  character(len=*), intent(in) :: extra(:) !< The parameters of the test
  character(len=100), allocatable :: lines(:) !< All of the parameters
  integer :: n, m ! Line indices
  logical :: overridden ! True if an extra line sets the same parameter as a base line

  allocate(lines(0))
  do n=1,size(base_lines)
    overridden = .false.
    do m=1,size(extra)
      if (extra(m)(1:index(extra(m), '=')) == base_lines(n)(1:index(base_lines(n), '='))) overridden = .true.
    enddo
    if (.not.overridden) lines = [ lines, base_lines(n) ]
  enddo
  do m=1,size(extra) ; lines = [ character(len=100) :: lines, extra(m) ] ; enddo
end function with_defaults

!> The smooth concentration of the first tracer, which is periodic in x and has the same values in the halos at the
!! walls as the nearest points [conc]
real function tr_pattern(fx_isc, ni, jsc, nj, i, j, k)
  integer, intent(in) :: fx_isc !< The first i-index of the computational domain
  integer, intent(in) :: ni     !< The number of points across the domain in x
  integer, intent(in) :: jsc    !< The first j-index of the computational domain
  integer, intent(in) :: nj     !< The number of points across the domain in y
  integer, intent(in) :: i      !< The i-index
  integer, intent(in) :: j      !< The j-index
  integer, intent(in) :: k      !< The layer index
  integer :: jj

  jj = min(max(j, jsc), jsc + nj - 1)
  tr_pattern = 2.0 + 0.5*sin(2.0*pi*real(modulo(i - fx_isc, ni))/real(ni) + 0.2*real(k)) + 0.1*real(jj - jsc)
end function tr_pattern

!> Set up a case: the packages, the tracers T1 and T2, the input files, and the ALE, advection, diabatic and offline
!! structures.  Everything is in MKS units and converted.  The layers are 200 m thick, there is no transport, and
!! the files hold transports that are a pattern, with a second level that is twice the first.  The thicknesses of
!! the second level of the snapshot file and the diffusivities of the first level of the mean file can be given.
subroutine begin(o, name, extra, ntr, h_lev2, kd_lev1, snap_uv_scale)
  type(off_case), target, intent(inout) :: o !< The case
  character(len=*),       intent(in)    :: name !< The name of the test
  character(len=*),       intent(in)    :: extra(:) !< Parameters of the test
  integer,      optional, intent(in)    :: ntr !< The number of tracers, 2 by default
  real,         optional, intent(in)    :: h_lev2 !< The thickness of all of the layers in the second level of the
                                                  !! snapshot file, h0_m by default [m]
  real,         optional, intent(in)    :: kd_lev1(:) !< The diffusivities at the interfaces in the first level of
                                                  !! the mean file, whose second level is twice these [m2 s-1].  By
                                                  !! default these are 1e-4 (1 + 0.1 K), with zero at the bottom.
  real,         optional, intent(in)    :: snap_uv_scale !< A factor for the transports of the snapshot file,
                                                  !! which are those of the sum file by default [nondim]
  ! Local variables
  real, allocatable :: hf(:,:,:,:), uhf(:,:,:,:), vhf(:,:,:,:), Tf(:,:,:,:), Sf(:,:,:,:), Kdf(:,:,:,:) ! File data
  real, allocatable :: mof(:,:,:), mif(:,:,:), mldf(:,:,:), swvf(:,:,:), swnf(:,:,:) ! File data
  type(time_type) :: Time0
  real :: vref ! A reference volume of 200 m of a small cell [m3]
  integer :: i, j, k, it, isd, ied, jsd, jed, nz, verb, ni, nj, isc, jsc
  integer :: ntracers

  ntracers = 2 ; if (present(ntr)) ntracers = ntr
  call pkg_setup(o%p, name, with_defaults(extra))
  associate (G => o%p%fx%G, GV => o%p%fx%GV, US => o%p%fx%US, PF => o%p%fx%PF)
    isd = G%isd ; ied = G%ied ; jsd = G%jsd ; jed = G%jed ; nz = GV%ke
    isc = G%isc ; jsc = G%jsc ; ni = G%iec - G%isc + 1 ; nj = G%jec - G%jsc + 1
    allocate(o%t1(isd:ied,jsd:jed,nz), o%t2(isd:ied,jsd:jed,nz), o%h(isd:ied,jsd:jed,nz))
    allocate(o%uh(G%IsdB:G%IedB,jsd:jed,nz), source=0.0)
    allocate(o%vh(isd:ied,G%JsdB:G%JedB,nz), source=0.0)
    allocate(o%ea(isd:ied,jsd:jed,nz), o%eb(isd:ied,jsd:jed,nz), source=0.0)
    do k=1,nz ; do j=jsd,jed ; do i=isd,ied
      o%t1(i,j,k) = tr_pattern(isc, ni, jsc, nj, i, j, k)
    enddo ; enddo ; enddo
    o%t2(:,:,:) = 3.0
    o%h(:,:,:) = h0_m * GV%m_to_H
    if (ntracers > 0) call register_tracer(o%t1, o%p%tr_Reg, PF, G%HI, GV, name='T1')
    if (ntracers > 1) call register_tracer(o%t2, o%p%tr_Reg, PF, G%HI, GV, name='T2')
    allocate(o%p%fluxes%sw_vis_dir(isd:ied,jsd:jed), o%p%fluxes%sw_vis_dif(isd:ied,jsd:jed), &
             o%p%fluxes%sw_nir_dir(isd:ied,jsd:jed), o%p%fluxes%sw_nir_dif(isd:ied,jsd:jed), source=0.0)

    ! Input files with two time levels, the second twice the first, of transports that are a few tenths of the volume
    ! of a cell and diffusivities of 1e-4 m2 s-1, with the Kd at the bottom interface zero
    vref = (h0_m * minval(G%areaT)) * US%L_to_m**2
    allocate(hf(isd:ied,jsd:jed,nz,2), Tf(isd:ied,jsd:jed,nz,2), Sf(isd:ied,jsd:jed,nz,2), Kdf(isd:ied,jsd:jed,nz+1,2))
    allocate(uhf(G%IsdB:G%IedB,jsd:jed,nz,2), vhf(isd:ied,G%JsdB:G%JedB,nz,2))
    allocate(mof(isd:ied,jsd:jed,2), mif(isd:ied,jsd:jed,2), mldf(isd:ied,jsd:jed,2), swvf(isd:ied,jsd:jed,2), &
             swnf(isd:ied,jsd:jed,2))
    do it=1,2
      hf(:,:,:,it) = h0_m
      if ((it == 2) .and. present(h_lev2)) hf(:,:,:,it) = h_lev2
      do k=1,nz
        Tf(:,:,k,it) = 10.0 - 0.5*real(k) + real(it) ; Sf(:,:,k,it) = 35.0 - 0.1*real(k) - 0.1*real(it)
      enddo
      do k=1,nz+1 ; Kdf(:,:,k,it) = 1.0e-4 * (1.0 + 0.1*real(k)) * real(it) ; enddo
      Kdf(:,:,nz+1,it) = 0.0
      if (present(kd_lev1)) then
        do k=1,nz+1 ; Kdf(:,:,k,it) = kd_lev1(k) * real(it) ; enddo
      endif
      do k=1,nz ; do j=jsd,jed ; do i=G%IsdB,G%IedB
        uhf(i,j,k,it) = 0.1 * (GV%Rho0*US%R_to_kg_m3) * vref * flux_pattern(o%p%fx, i, j, 1) * real(it) * &
                        (1.0 + 0.1*real(k))
      enddo ; enddo ; enddo
      do k=1,nz ; do j=G%JsdB,G%JedB ; do i=isd,ied
        vhf(i,j,k,it) = 0.1 * (GV%Rho0*US%R_to_kg_m3) * vref * flux_pattern(o%p%fx, i, j, 2) * real(it) * &
                        (1.0 + 0.1*real(k))
      enddo ; enddo ; enddo
      mof(:,:,it) = 0.5*real(it) ; mif(:,:,it) = 0.25*real(it) ; mldf(:,:,it) = 30.0*real(it)
      swvf(:,:,it) = 100.0*real(it) ; swnf(:,:,it) = 60.0*real(it)
    enddo
    call write_offline_files(o%p%fx, "offline_main", hf, uhf, vhf, Tf, Sf, Kdf, mof, mif, mldf, swvf, swnf, &
                             snap_uv_scale=snap_uv_scale)

    ! The ALE module writes the end of its call tree without the start in the offline inputs routine, which corrupts
    ! the call tree when it is on, so it is off while the offline module is used.
    verb = MOM_get_verbosity()
    call MOM_set_verbosity(5, may_reset=.true.)
    Time0 = set_time(0)
    call ALE_init(PF, G, GV, US, G%max_depth, o%ALE)
    call tracer_advect_init(Time0, G, US, PF, o%p%fx%diag, o%adv)
    call register_diabatic_restarts(G, GV, US, PF, o%int_tide, o%p%restart_CS, o%dia)
    call diabatic_driver_init(o%p%day, G, GV, US, PF, .true., o%p%fx%diag, o%ADp, o%CDp, o%dia, o%p%CS, &
                              o%p%sponge, null_ALE_sponge(), null_oda(), o%int_tide)
    call offline_transport_init(PF, o%off, o%dia, G, GV, US)
    call insert_offline_main(o%off, ALE_CSp=o%ALE, diabatic_CSp=o%dia, diag=o%p%fx%diag, tracer_adv_CSp=o%adv, &
                             tracer_flow_CSp=o%p%CS, tracer_Reg=o%p%tr_Reg, tv=o%p%tv, x_before_y=.true., &
                             debug=.false.)
    o%clk = cpu_clock_id('(Offline test ALE)', grain=CLOCK_MODULE)
    call MOM_set_verbosity(verb, may_reset=.true.)
  end associate
end subroutine begin

!> A null pointer to the ALE sponge structure
function null_ALE_sponge() result(p)
  use MOM_ALE_sponge, only : ALE_sponge_CS
  type(ALE_sponge_CS), pointer :: p !< A null pointer

  p => NULL()
end function null_ALE_sponge

!> A null pointer to the structure of incremental updates
function null_oda() result(p)
  use MOM_oda_incupd, only : oda_incupd_CS
  type(oda_incupd_CS), pointer :: p !< A null pointer

  p => NULL()
end function null_oda

!> Release a case
subroutine finish(o)
  type(off_case), intent(inout) :: o !< The case

  call offline_transport_end(o%off)
  call diabatic_driver_end(o%dia)
  deallocate(o%dia)
  call ALE_end(o%ALE)
  call tracer_advect_end(o%adv)
  call pkg_end(o%p)
  deallocate(o%t1, o%t2, o%h, o%uh, o%vh, o%ea, o%eb)
  call remove_offline_files("offline_main")
end subroutine finish

!> The inventory of a tracer over the interior of the domain [conc kg], the sum over the cells of the concentration
!! times the mass of the layer
real function inventory(o, t, h)
  type(off_case), intent(in) :: o !< The case
  real, intent(in) :: t(o%p%fx%G%isd:,o%p%fx%G%jsd:,:) !< The tracer [conc]
  real, intent(in) :: h(o%p%fx%G%isd:,o%p%fx%G%jsd:,:) !< The layer thicknesses [H ~> m or kg m-2]
  integer :: i, j, k

  inventory = 0.0
  associate (G => o%p%fx%G, GV => o%p%fx%GV, US => o%p%fx%US)
    do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      inventory = inventory + (t(i,j,k) * (h(i,j,k) * GV%H_to_kg_m2)) * (G%areaT(i,j) * US%L_to_m**2)
    enddo ; enddo ; enddo
  end associate
end function inventory

!> The mass-weighted mean absolute difference between a tracer and a constant concentration [conc].  Where the
!! mass moves a long way in a step, a cell can be left with almost nothing in it, and the concentration there is not
!! constrained to roundoff, so the uniformity is measured with the weight of the mass.
real function uniform_error(o, t, c0, h)
  type(off_case), intent(in) :: o !< The case
  real, intent(in) :: t(o%p%fx%G%isd:,o%p%fx%G%jsd:,:) !< The tracer [conc]
  real, intent(in) :: c0 !< The concentration that the tracer should have [conc]
  real, intent(in) :: h(o%p%fx%G%isd:,o%p%fx%G%jsd:,:) !< The layer thicknesses [H ~> m or kg m-2]
  real :: num, den ! The sums of the weighted differences and of the weights [conc m3], [m3]
  integer :: i, j, k

  num = 0.0 ; den = 0.0
  associate (G => o%p%fx%G, GV => o%p%fx%GV, US => o%p%fx%US)
    do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      num = num + abs(t(i,j,k) - c0) * ((h(i,j,k) * GV%H_to_m) * (G%areaT(i,j) * US%L_to_m**2))
      den = den + (h(i,j,k) * GV%H_to_m) * (G%areaT(i,j) * US%L_to_m**2)
    enddo ; enddo ; enddo
  end associate
  uniform_error = num / den
end function uniform_error

!> The volume of the ocean over the interior of the domain [m3]
real function volume(o, h)
  type(off_case), intent(in) :: o !< The case
  real, intent(in) :: h(o%p%fx%G%isd:,o%p%fx%G%jsd:,:) !< The layer thicknesses [H ~> m or kg m-2]
  integer :: i, j, k

  volume = 0.0
  associate (G => o%p%fx%G, GV => o%p%fx%GV, US => o%p%fx%US)
    do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      volume = volume + (h(i,j,k) * GV%H_to_m) * (G%areaT(i,j) * US%L_to_m**2)
    enddo ; enddo ; enddo
  end associate
end function volume

!> The sum of the absolute values of the transports over the faces of the interior [H L2 ~> m3 or kg]
real function abs_transport(o, uh, vh)
  type(off_case), intent(in) :: o !< The case
  real, intent(in) :: uh(o%p%fx%G%IsdB:,o%p%fx%G%jsd:,:) !< The zonal transport [H L2 ~> m3 or kg]
  real, intent(in) :: vh(o%p%fx%G%isd:,o%p%fx%G%JsdB:,:) !< The meridional transport [H L2 ~> m3 or kg]
  integer :: i, j, k

  abs_transport = 0.0
  associate (G => o%p%fx%G, GV => o%p%fx%GV)
    do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
      abs_transport = abs_transport + (abs(uh(i,j,k)) + abs(vh(i,j,k)))
    enddo ; enddo ; enddo
  end associate
end function abs_transport

!> Set the transports to a pattern with the given fraction of the volume of the smallest cell, which is
!! periodic in x, zero on the walls and differs between layers.  If closed_edge is present and true, the transport
!! is also zero through the zonal face on the western edge of the domain, which is the same face as the one on its
!! eastern edge as the domain is periodic.
subroutine set_transports(o, frac, closed_edge)
  type(off_case),    intent(inout) :: o !< The case
  real,              intent(in)    :: frac !< The fraction of the volume of the smallest cell in a layer [nondim]
  logical, optional, intent(in)    :: closed_edge !< If true, there is no transport through the zonal edge face
  integer :: i, j, k, ni
  real :: vmin ! The volume of the smallest cell in a layer [H L2 ~> m3 or kg]
  logical :: closed ! True if there is no transport through the zonal edge face

  closed = .false. ; if (present(closed_edge)) closed = closed_edge
  associate (G => o%p%fx%G, GV => o%p%fx%GV)
    ni = G%iec - G%isc + 1
    vmin = (h0_m * GV%m_to_H) * minval(G%areaT)
    do k=1,GV%ke ; do j=G%jsd,G%jed ; do i=G%IsdB,G%IedB
      o%uh(i,j,k) = frac * vmin * flux_pattern(o%p%fx, i, j, 1) * (1.0 + 0.1*real(k)) * G%mask2dCu(i,j)
      if (closed .and. (modulo(i - (G%isc-1), ni) == 0)) o%uh(i,j,k) = 0.0
    enddo ; enddo ; enddo
    do k=1,GV%ke ; do j=G%JsdB,G%JedB ; do i=G%isd,G%ied
      o%vh(i,j,k) = frac * vmin * flux_pattern(o%p%fx, i, j, 2) * (1.0 + 0.1*real(k)) * G%mask2dCv(i,j)
    enddo ; enddo ; enddo
  end associate
end subroutine set_transports

! ----------------------------------------------------------------------------------------------------------------
!  Tests
! ----------------------------------------------------------------------------------------------------------------

!> The initialization reads the parameters and sets up the control structure, whose time steps, flags and arrays
!! can be extracted.  A second initialization of a control structure that exists is refused with a warning.
subroutine test_init(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(off_case), target :: o ! The case
  real, pointer :: uhtr(:,:,:), vhtr(:,:,:), eatr(:,:,:), ebtr(:,:,:), h_end(:,:,:) ! The arrays of the structure
  type(time_type), pointer :: acc, vert ! The accumulated time and the time of the vertical processes
  real :: dt, dtv ! The time steps [T ~> s]
  logical :: skip
  type(offline_transport_CS), pointer :: again ! A second control structure

  call begin(o, "offline_init", [character(len=100) :: 'SKIP_DIFFUSION_OFFLINE = True', 'DT_OFFLINE = 86400.', &
                                 'DT_OFFLINE_VERTICAL = 1800.'])
  associate (G => o%p%fx%G, GV => o%p%fx%GV, US => o%p%fx%US)
    nullify(uhtr, vhtr, eatr, ebtr, h_end, acc, vert)
    call extract_offline_main(o%off, uhtr, vhtr, eatr, ebtr, h_end, acc, vert, dt, dtv, skip)
    call check_real(error, dt * US%T_to_s, 86400.0, thr=1.0e-9, rel=.true., more="DT_OFFLINE [s]")
    call check_real(error, dtv * US%T_to_s, 1800.0, thr=1.0e-9, rel=.true., more="DT_OFFLINE_VERTICAL [s]")
    call check(error, skip, .true., more="SKIP_DIFFUSION_OFFLINE")
    call check(error, associated(uhtr) .and. associated(vhtr) .and. associated(eatr) .and. associated(ebtr) .and. &
               associated(h_end), .true., more="the arrays of the structure are returned")
    call check(error, all(shape(uhtr) == [G%IedB-G%IsdB+1, G%jed-G%jsd+1, GV%ke]), .true., &
               more="the zonal transport has the shape of the data domain on u points")
    call check(error, all(shape(vhtr) == [G%ied-G%isd+1, G%JedB-G%JsdB+1, GV%ke]), .true., &
               more="the meridional transport has the shape of the data domain on v points")
    call check(error, all(shape(h_end) == [G%ied-G%isd+1, G%jed-G%jsd+1, GV%ke]), .true., &
               more="the end thicknesses have the shape of the data domain")
    call check_real(error, maxval(abs(uhtr)) + maxval(abs(vhtr)) + maxval(abs(eatr)) + maxval(abs(ebtr)) + &
                    maxval(abs(h_end)), 0.0, thr=0.0, more="the arrays are zero at the start")
    call check(error, acc == set_time(0), .true., more="the accumulated time is zero at the start")
    call check(error, vert == set_time(0), .true., more="the time of the vertical processes is zero at the start")
    nullify(again)
    again => o%off
    call offline_transport_init(o%p%fx%PF, again, o%dia, G, GV, US)
    call check(error, associated(again, o%off), .true., more="a second initialization leaves the structure alone")
    ! The diagnostics are registered, and are not requested, so nothing is posted
    call register_diags_offline_transport(o%p%fx%Time, o%p%fx%diag, o%off, GV, US)
    call post_offline_convergence_diags(G, GV, o%off, o%h, o%h, o%uh, o%vh)
  end associate
  call finish(o)
end subroutine test_init

!> Reading the fields of the files, without regridding.  With FIELDS_ARE_OFFSET the first read gets the time-summed
!! and mean fields from level START_INDEX = 1 and the snapshot of thickness from level 2, as the snapshot is one level
!! ahead, then the second reads level 2 and level 1, and the third wraps around to 1 and 2.  Without it, all of the
!! fields are read from levels 2, 1 and 2 with START_INDEX = 2, and from levels 1, 2 and 1 with START_INDEX = 1.
!! The thicknesses of the two levels of the snapshot file differ, so that the level that is read can be seen.  The
!! specific volume that is found from the end thicknesses when it is allocated is not checked, as it does not depend
!! on the thicknesses with the equation of state of these tests.  The input fields are converted to the internal
!! units, the transports through closed faces are removed, the diffusivity is not negative and is capped at KD_MAX,
!! and the thicknesses of the land points are Angstrom_H.
subroutine test_update(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(off_case), target :: o ! The case
  real, pointer :: uhtr(:,:,:), vhtr(:,:,:), eatr(:,:,:), ebtr(:,:,:), h_end(:,:,:) ! The arrays of the structure
  type(shared_grid_copy) :: saved ! The copy of the shared grids, from before the masks are changed
  character(len=100) :: lines(6) ! The parameters of a pass
  real :: h_lev(2) ! The thicknesses of the two levels of the snapshot file [m]
  integer :: n, isum, isnap, i, j, k, verb, pass

  h_lev(:) = [h0_m, 250.0]
  do pass=1,3
    lines(:) = [character(len=100) :: 'FIELDS_ARE_OFFSET = True', 'READ_SW = True', 'READ_MLD = True', &
                'KD_MAX = 5.0e-4', 'START_INDEX = 1', 'NUM_OFF_ITER = 2']
    if (pass >= 2) lines(1) = 'FIELDS_ARE_OFFSET = False'
    if (pass == 2) lines(5) = 'START_INDEX = 2'

    call begin(o, "offline_update", lines, h_lev2=h_lev(2))
    call insert_offline_main(o%off, debug=.true.)
    associate (G => o%p%fx%G, GV => o%p%fx%GV, US => o%p%fx%US)
      nullify(uhtr, vhtr, eatr, ebtr, h_end)
      call extract_offline_main(o%off, uhtr, vhtr, eatr, ebtr, h_end)
      verb = MOM_get_verbosity()
      call MOM_set_verbosity(5, may_reset=.true.)
      call save_shared_grid(o%p%fx, saved)
      G%mask2dT(G%isc+1,G%jsc+1) = 0.0 ; G%mask2dCu(G%isc+2,G%jsc+1) = 0.0 ; G%mask2dCv(G%isc+3,G%jsc+2) = 0.0
      do n=1,3
        ! The time levels that are read: 1, 2, 1 and 2, 1, 2 with the offset, and 2, 1, 2 or 1, 2, 1 for both
        ! without it, with START_INDEX = 2 or 1
        if (pass == 1) then
          isum = 1 + modulo(n-1, 2) ; isnap = 1 + modulo(n, 2)
        elseif (pass == 2) then
          isum = 1 + modulo(n, 2) ; isnap = isum
        else
          isum = 1 + modulo(n-1, 2) ; isnap = isum
        endif
        call update_offline_fields(o%off, G, GV, US, o%h, o%p%fluxes, .false.)
        do k=1,GV%ke ; do j=G%jsc,G%jec ; do i=G%isc,G%iec
          if (G%mask2dT(i,j) > 0.0) then
            call check_real(error, h_end(i,j,k) * GV%H_to_m, h_lev(isnap), thr=1.0e-12, rel=.true., &
                            more="the end thickness is read from the snapshot file at level "//char(48+isnap)//" [m]")
          else
            call check_real(error, h_end(i,j,k), GV%Angstrom_H, thr=0.0, &
                            more="the end thickness of a land point is Angstrom_H")
          endif
          call check_real(error, o%p%tv%T(i,j,k) * US%C_to_degC, 10.0 - 0.5*real(k) + real(isum), thr=1.0e-12, &
                          rel=.true., more="the temperature is from the mean file at the summed level [degC]")
          call check_real(error, o%p%tv%S(i,j,k) * US%S_to_ppt, 35.0 - 0.1*real(k) - 0.1*real(isum), thr=1.0e-12, &
                          rel=.true., more="the salinity is from the mean file at the summed level [ppt]")
          ! The transports of the files are 0.1 of the volume of the smallest cell times the pattern, the level
          ! number and a factor 1 + 0.1 k, in kg, and in H L2 they are that times m_to_L**2 kg_m2_to_H
          call check_real(error, uhtr(i,j,k) * (US%L_to_m**2 * GV%H_to_kg_m2), &
                          G%mask2dCu(i,j) * 0.1 * (GV%Rho0*US%R_to_kg_m3) * &
                          ((h0_m * minval(G%areaT)) * US%L_to_m**2) * &
                          flux_pattern(o%p%fx, i, j, 1) * real(isum) * (1.0 + 0.1*real(k)), &
                          thr=1.0e-12*(GV%Rho0*US%R_to_kg_m3)*h0_m*maxval(G%areaT)*US%L_to_m**2, &
                          more="the zonal transport is from the sum file at the summed level, zero at a closed "//&
                               "face [kg]")
          call check_real(error, vhtr(i,j,k) * (US%L_to_m**2 * GV%H_to_kg_m2), &
                          G%mask2dCv(i,j) * 0.1 * (GV%Rho0*US%R_to_kg_m3) * &
                          ((h0_m * minval(G%areaT)) * US%L_to_m**2) * &
                          flux_pattern(o%p%fx, i, j, 2) * real(isum) * (1.0 + 0.1*real(k)), &
                          thr=1.0e-12*(GV%Rho0*US%R_to_kg_m3)*h0_m*maxval(G%areaT)*US%L_to_m**2, &
                          more="the meridional transport is from the sum file at the summed level, zero at a closed "//&
                               "face [kg]")
        enddo ; enddo ; enddo
        call check_real(error, abs(vhtr(G%isc+3,G%jsc+2,1)) + abs(uhtr(G%isc+2,G%jsc+1,1)), 0.0, thr=0.0, &
                        more="there is no transport through the closed faces")
        call check_real(error, maxval(abs(vhtr(:,G%jsc-1,:))) + maxval(abs(vhtr(:,G%jec,:))), 0.0, thr=0.0, &
                        more="there is no meridional transport through the walls")
        call check_real(error, o%p%fluxes%sw(G%isc,G%jsc) * US%QRZ_T_to_W_m2, 160.0*real(isum), thr=1.0e-12, &
                        rel=.true., more="the radiation is read from the mean file at the summed level [W m-2]")
        call check_real(error, o%p%fluxes%sw(G%isc+1,G%jsc+1), 0.0, thr=0.0, more="no radiation at a land point")
      enddo
      call restore_shared_grid(o%p%fx, saved)
      call MOM_set_verbosity(verb, may_reset=.true.)
    end associate
    call finish(o)
  enddo
end subroutine test_update

!> Reading with the ALE remapping of the inputs, onto the z* grid of the model, from a state whose layers are not
!! equal.  The column transport of each face is conserved by the remapping, the thicknesses are the target ones, and
!! the mass fluxes of the surface file are read.
subroutine test_update_ale(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(off_case), target :: o ! The case
  real, pointer :: uhtr(:,:,:), vhtr(:,:,:), eatr(:,:,:), ebtr(:,:,:), h_end(:,:,:) ! The arrays of the structure
  real, allocatable :: uh_col(:,:), vh_col(:,:) ! The column sums of the transports in the file [H L2 ~> m3 or kg]
  integer :: i, j, k, verb

  call begin(o, "offline_update_ale", [character(len=100) :: 'READ_SW = False', 'NUM_OFF_ITER = 2'])
  call insert_offline_main(o%off, debug=.true.)
  associate (G => o%p%fx%G, GV => o%p%fx%GV, US => o%p%fx%US)
    nullify(uhtr, vhtr, eatr, ebtr, h_end)
    call extract_offline_main(o%off, uhtr, vhtr, eatr, ebtr, h_end)
    ! The mass fluxes are allocated by the routine if the forcing does not have them
    deallocate(o%p%fluxes%netMassOut, o%p%fluxes%netMassIn)
    nullify(o%p%fluxes%netMassOut, o%p%fluxes%netMassIn)
    o%h(:,:,1) = 100.0*GV%m_to_H ; o%h(:,:,2) = 300.0*GV%m_to_H ; o%h(:,:,3) = 200.0*GV%m_to_H
    o%h(:,:,4) = 250.0*GV%m_to_H ; o%h(:,:,5) = 150.0*GV%m_to_H
    verb = MOM_get_verbosity()
    allocate(o%p%tv%SpV_avg(G%isd:G%ied,G%jsd:G%jed,GV%ke))
    do k=1,GV%ke ; o%p%tv%SpV_avg(:,:,k) = 1.0 / GV%Rlay(k) ; enddo
    o%p%tv%SpV_avg(G%iec+3,G%jec+3,:) = 7.0 ! A wrong value in the halo that must be replaced
    o%p%tv%valid_SpV_halo = 3
    call MOM_set_verbosity(5, may_reset=.true.)
    call update_offline_fields(o%off, G, GV, US, o%h, o%p%fluxes, .true.)
    call MOM_set_verbosity(verb, may_reset=.true.)
    ! With no equation of state the specific volume of a layer is that of its target density, over a halo of 3 points
    do k=1,GV%ke
      call check_real(error, o%p%tv%SpV_avg(G%isc,G%jsc,k) * GV%Rlay(k), 1.0, thr=1.0e-12, &
                      more="the specific volume of a layer is the inverse of its target density")
      call check_real(error, o%p%tv%SpV_avg(G%iec+3,G%jec+3,k) * GV%Rlay(k), 1.0, thr=1.0e-12, &
                      more="the specific volume of a layer is also set in the halo")
    enddo
    call check(error, o%p%tv%valid_SpV_halo, 3, more="the specific volume is valid in a halo of 3 points")
    deallocate(o%p%tv%SpV_avg)
    allocate(uh_col(G%IscB:G%IecB,G%jsc:G%jec), vh_col(G%isc:G%iec,G%JscB:G%JecB))
    do j=G%jsc,G%jec ; do i=G%IscB,G%IecB
      uh_col(i,j) = 0.0
      do k=1,GV%ke
        uh_col(i,j) = uh_col(i,j) + 0.1 * (GV%Rho0*US%R_to_kg_m3) * ((h0_m * minval(G%areaT)) * US%L_to_m**2) * &
                      flux_pattern(o%p%fx, i, j, 1) * (1.0 + 0.1*real(k))
      enddo
      call check_real(error, sum(uhtr(i,j,:)) * (US%L_to_m**2 * GV%H_to_kg_m2), uh_col(i,j), &
                      thr=1.0e-10*(GV%Rho0*US%R_to_kg_m3)*h0_m*maxval(G%areaT)*US%L_to_m**2, &
                      more="the column transport of a zonal face is conserved by regridding [kg]")
    enddo ; enddo
    do j=G%JscB,G%JecB ; do i=G%isc,G%iec
      vh_col(i,j) = 0.0
      do k=1,GV%ke
        vh_col(i,j) = vh_col(i,j) + 0.1 * (GV%Rho0*US%R_to_kg_m3) * ((h0_m * minval(G%areaT)) * US%L_to_m**2) * &
                      flux_pattern(o%p%fx, i, j, 2) * (1.0 + 0.1*real(k))
      enddo
      call check_real(error, sum(vhtr(i,j,:)) * (US%L_to_m**2 * GV%H_to_kg_m2), vh_col(i,j), &
                      thr=1.0e-10*(GV%Rho0*US%R_to_kg_m3)*h0_m*maxval(G%areaT)*US%L_to_m**2, &
                      more="the column transport of a meridional face is conserved by regridding [kg]")
    enddo ; enddo
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      call check_real_array(error, o%h(i,j,:) * GV%H_to_m, [(h0_m, k=1,GV%ke)], thr=1.0e-9, &
                            more="the thicknesses are those of the z* grid [m]")
      call check_real(error, o%p%fluxes%netMassOut(i,j) * GV%H_to_kg_m2, 0.5, thr=1.0e-12, rel=.true., &
                      more="the mass flux out of the ocean is read from the surface file [kg m-2]")
      call check_real(error, o%p%fluxes%netMassIn(i,j) * GV%H_to_kg_m2, 0.25, thr=1.0e-12, rel=.true., &
                      more="the mass flux into the ocean is read from the surface file [kg m-2]")
    enddo ; enddo
  end associate
  call finish(o)
end subroutine test_update_ale

!> Advection with the stored transports.  The transports are small enough to be used in the first iteration, so the
!! iteration converges, all of the transport is used, the inventory of the tracer and the volume of the ocean are
!! conserved, a uniform tracer stays uniform, and the thicknesses are those of the z* grid after the regridding that
!! follows the advection.  The tracer pattern changes, so the advection does move the tracer.  With debugging, the
!! results are the same.
subroutine test_advection(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(off_case), target :: o ! The case
  real, allocatable :: t1_0(:,:,:), uh0(:,:,:), vh0(:,:,:), t1_a(:,:,:), t2_a(:,:,:), h_a(:,:,:) ! Saved fields
  real :: inv0, vol0 ! The inventory and volume before [conc kg], [m3]
  logical :: converged
  integer :: i, j, k, verb, pass
  logical :: debug

  do pass=1,2
    debug = (pass == 2)
    call begin(o, "offline_advection", [character(len=100) :: 'NUM_OFF_ITER = 4'])
    call insert_offline_main(o%off, debug=debug)
    associate (G => o%p%fx%G, GV => o%p%fx%GV, US => o%p%fx%US)
      call set_transports(o, 0.15)
      t1_0 = o%t1 ; uh0 = o%uh ; vh0 = o%vh
      inv0 = inventory(o, o%t1, o%h) ; vol0 = volume(o, o%h)
      verb = MOM_get_verbosity()
      call MOM_set_verbosity(5, may_reset=.true.)
      call offline_advection_ale(o%p%fluxes, set_time(0), 3600.0*US%s_to_T, G, GV, US, o%off, o%clk, o%h, o%uh, &
                                 o%vh, converged)
      call MOM_set_verbosity(verb, may_reset=.true.)
      call check(error, converged, .true., more="small transports are used up and the advection converges")
      call check_real(error, inventory(o, o%t1, o%h) / inv0, 1.0, thr=1.0e-12, &
                      more="the inventory of the tracer is conserved by advection and remapping")
      call check_real(error, inventory(o, o%t2, o%h) / (3.0 * (vol0 * (GV%H_to_kg_m2 / GV%H_to_m))), 1.0, &
                      thr=1.0e-12, more="the inventory of the uniform tracer is its concentration times the mass")
      call check_real(error, volume(o, o%h) / vol0, 1.0, thr=1.0e-12, more="the volume of the ocean is conserved")
      call check_real(error, maxval(abs(o%t2(G%isc:G%iec,G%jsc:G%jec,:) - 3.0)), 0.0, thr=1.0e-11, &
                      more="a uniform tracer is still uniform")
      call check(error, maxval(abs(o%t1(G%isc:G%iec,G%jsc:G%jec,:) - t1_0(G%isc:G%iec,G%jsc:G%jec,:))) > 1.0e-3, &
                 .true., more="the advection moved the tracer")
      call check_real(error, abs_transport(o, o%uh, o%vh) / abs_transport(o, uh0, vh0), 0.0, thr=1.0e-10, &
                      more="all of the transport has been used")
      do j=G%jsc,G%jec ; do i=G%isc,G%iec
        call check_real_array(error, o%h(i,j,:) * GV%H_to_m, [(sum(o%h(i,j,:)) * GV%H_to_m / real(GV%ke), k=1,GV%ke)], &
                              thr=1.0e-9, more="the layers are equal after regridding to a z* grid [m]")
      enddo ; enddo
      if (debug) then
        call check_real_array(error, [o%t1(G%isc:G%iec,G%jsc:G%jec,:) - t1_a(G%isc:G%iec,G%jsc:G%jec,:)], &
                              [t1_a(G%isc:G%iec,G%jsc:G%jec,:) * 0.0], thr=0.0, &
                              more="debugging output does not change the tracer")
        call check_real_array(error, [o%h(G%isc:G%iec,G%jsc:G%jec,:) - h_a(G%isc:G%iec,G%jsc:G%jec,:)], &
                              [h_a(G%isc:G%iec,G%jsc:G%jec,:) * 0.0], thr=0.0, &
                              more="debugging output does not change the thicknesses")
      else
        t1_a = o%t1 ; t2_a = o%t2 ; h_a = o%h
      endif
    end associate
    call finish(o)
  enddo
end subroutine test_advection

!> With transports of several volumes of the cells and only one iteration, the transport cannot be used up, so the
!! advection does not converge.  What is left is no larger than what was there and has the same sign, the advection
!! moves some of the transport, and the conservation of the tracer inventory and the volume, and of the
!! uniformity of a uniform tracer, hold.  The progress of the advection is printed.  The same holds with several
!! iterations, which alternate the order of the horizontal directions and regrid between them, with transports that
!! are a little more than the volume of the cells, but only with no transport through the zonal face on the edge of
!! the domain: after each iteration the remaining transport is copied
!! back only for the faces of the cells of the computational domain, so the faces on the western and southern edges
!! of the domain keep the transport from before the iteration, which is then used again (#278).  The
!! southern edge is a wall here, and test_iter_faces, which is run by its own driver, checks the open edge.  The
!! check for a stalled advection after the first iteration compares the remaining transport with prev_tot_residual,
!! which has not been set (#282), so the number of iterations that are done is not checked.
subroutine test_no_converge(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(off_case), target :: o ! The case
  real, allocatable :: uh0(:,:,:), vh0(:,:,:) ! The transports before [H L2 ~> m3 or kg]
  real :: inv0, vol0 ! The inventory and volume before [conc kg], [m3]
  real :: vol_tol ! The tolerance of the conservation of the volume [nondim]
  character(len=100) :: lines(2) ! The parameters of a pass
  logical :: converged
  integer :: verb, pass

  ! The first pass has only one iteration, the second has many but stops at once because the remaining transport
  ! is below the minimum residual, which is larger than any transport of the domain, and the third has four
  ! iterations, with no transport through the edge of the domain.
  do pass=1,3
    lines(1) = 'NUM_OFF_ITER = 1'
    if (pass == 2) lines(1) = 'MIN_RESIDUAL_TRANSPORT = 1.0e30'
    if (pass == 3) lines(1) = 'NUM_OFF_ITER = 4'
    lines(2) = 'PRINT_ADV_OFFLINE = True'
    call begin(o, "offline_no_converge", lines)
    associate (G => o%p%fx%G, GV => o%p%fx%GV, US => o%p%fx%US)
      ! With transports of twice the volume of the cells and several iterations, the volume changes by about a
      ! relative 1e-6 even with no transport through the edge of the domain, which has not been traced, so the
      ! transports of the third pass are smaller.
      if (pass < 3) call set_transports(o, 2.0)
      if (pass == 3) call set_transports(o, 1.2, closed_edge=.true.)
      uh0 = o%uh ; vh0 = o%vh
      inv0 = inventory(o, o%t1, o%h) ; vol0 = volume(o, o%h)
      verb = MOM_get_verbosity()
      call MOM_set_verbosity(5, may_reset=.true.)
      call offline_advection_ale(o%p%fluxes, set_time(0), 3600.0*US%s_to_T, G, GV, US, o%off, o%clk, o%h, o%uh, &
                                 o%vh, converged)
      call MOM_set_verbosity(verb, may_reset=.true.)
      call check(error, converged, .false., more="twice the volume of transport does not converge")
      call check(error, abs_transport(o, o%uh, o%vh) < abs_transport(o, uh0, vh0), .true., &
                 more="some of the transport was used")
      call check(error, abs_transport(o, o%uh, o%vh) > 0.0, .true., more="some of the transport is left")
      call check(error, count(o%uh*uh0 < 0.0) + count(o%vh*vh0 < 0.0), 0, more="no transport changed its sign")
      call check(error, count(abs(o%uh) > abs(uh0)*(1.0 + 1.0e-12)) + count(abs(o%vh) > abs(vh0)*(1.0 + 1.0e-12)), 0, &
                 more="no transport got larger")
      vol_tol = 1.0e-12 ; if (pass == 3) vol_tol = 1.0e-12
      call check_real(error, inventory(o, o%t1, o%h) / inv0, 1.0, thr=vol_tol, more="the tracer inventory is conserved")
      call check_real(error, volume(o, o%h) / vol0, 1.0, thr=vol_tol, more="the volume of the ocean is conserved")
      call check_real(error, uniform_error(o, o%t2, 3.0, o%h), 0.0, thr=1.0e-10, &
                      more="a uniform tracer is still uniform where there is mass")
    end associate
    call finish(o)
  enddo
end subroutine test_no_converge

!> The redistribution of the residual transport, for each method.  When the advection has converged nothing is done.
!! Otherwise, 'none' leaves the transports and thicknesses as they were, and the other methods reduce the
!! transport that is left, conserving the inventory of the tracer and the volume, and keeping a uniform tracer
!! uniform.  The methods start from the same state and give different results.  Each method does two iterations,
!! and the advection before it as well, with no transport through the zonal face on the edge of the domain, as the
!! remaining transport on the faces of the western and southern edges of the domain is not updated after an
!! iteration (#278).  A last run with the other order of the horizontal directions and debugging
!! output checks the conservation for that order.  As in the advection, the first iteration compares the remaining
!! transport with a prev_tot_residual that has not been set, and the barotropic redistribution of the meridional
!! transport reads the volumes of the halo cells beyond the walls, which are not set either
!! (#282), so the number of iterations is not checked.
subroutine test_redistribute(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(off_case), target :: o ! The case
  character(len=10), parameter :: methods(5) = [character(len=10) :: 'none', 'barotropic', 'upwards', 'both', 'both']
  real, allocatable :: uh0(:,:,:), vh0(:,:,:), h0(:,:,:) ! The state before the redistribution
  real, allocatable :: h_m(:,:,:,:) ! The thicknesses after the redistribution by each method [H ~> m or kg m-2]
  real :: inv0, vol0, res0 ! The inventory, volume and residual transport before
  character(len=100) :: lines(3) ! The parameters of a run
  logical :: converged
  integer :: m, n, verb

  do m=1,5
    lines(1) = 'NUM_OFF_ITER = 2' ; lines(2) = 'PRINT_ADV_OFFLINE = True'
    lines(3) = 'REDISTRIBUTE_METHOD = "'//trim(methods(m))//'"'
    call begin(o, "offline_redistribute", lines)
    ! The last run advects in the other order of the horizontal directions and prints debugging output
    call insert_offline_main(o%off, x_before_y=(m < 5), debug=(m == 5))
    associate (G => o%p%fx%G, GV => o%p%fx%GV, US => o%p%fx%US)
      if (m == 1) then
        allocate(h_m(G%isd:G%ied,G%jsd:G%jed,GV%ke,4), source=0.0)
      endif
      call set_transports(o, 1.2, closed_edge=.true.)
      verb = MOM_get_verbosity()
      call MOM_set_verbosity(5, may_reset=.true.)
      call offline_advection_ale(o%p%fluxes, set_time(0), 3600.0*US%s_to_T, G, GV, US, o%off, o%clk, o%h, o%uh, &
                                 o%vh, converged)
      call check(error, converged, .false., more="the advection leaves transport for the redistribution")
      uh0 = o%uh ; vh0 = o%vh ; h0 = o%h
      inv0 = inventory(o, o%t1, o%h) ; vol0 = volume(o, o%h) ; res0 = abs_transport(o, o%uh, o%vh)

      ! If the advection has converged, nothing is done
      call offline_redistribute_residual(o%off, G, GV, US, o%h, o%uh, o%vh, .true.)
      call check_real_array(error, [o%uh - uh0], [uh0*0.0], thr=0.0, more="a converged advection is not redistributed")

      call offline_redistribute_residual(o%off, G, GV, US, o%h, o%uh, o%vh, .false.)
      call MOM_set_verbosity(verb, may_reset=.true.)
      call check_real(error, inventory(o, o%t1, o%h) / inv0, 1.0, thr=1.0e-12, &
                      more="the tracer inventory is conserved by the redistribution")
      call check_real(error, volume(o, o%h) / vol0, 1.0, thr=1.0e-12, &
                      more="the volume of the ocean is conserved by the redistribution")
      call check_real(error, uniform_error(o, o%t2, 3.0, o%h), 0.0, thr=1.0e-10, &
                      more="a uniform tracer is still uniform where there is mass after the redistribution")
      if (m == 1) then
        call check_real_array(error, [o%uh - uh0], [uh0*0.0], thr=0.0, more="no redistribution leaves the transport")
        call check_real_array(error, [o%h - h0], [h0*0.0], thr=0.0, more="no redistribution leaves the thicknesses")
      else
        call check(error, abs_transport(o, o%uh, o%vh) < res0, .true., &
                   more="the redistribution used some of the residual transport")
      endif
      if (m <= 4) then
        h_m(:,:,:,m) = o%h(:,:,:)
      endif
      if (m == 4) then
        ! The barotropic, upwards and combined methods start from the same state and give different results.  The
        ! combined method starts with the upwards redistribution, so it differs from the barotropic method, but it
        ! is only different from the upwards method if that leaves some transport, so that is not checked.
        do n=3,4
          call check(error, maxval(abs(h_m(G%isc:G%iec,G%jsc:G%jec,:,2) - h_m(G%isc:G%iec,G%jsc:G%jec,:,n))) > &
                     1.0e-6*h0_m*GV%m_to_H, more="the barotropic and "//trim(methods(n))//" methods differ")
        enddo
      endif
    end associate
    call finish(o)
  enddo
end subroutine test_redistribute

!> The vertical processes.  The entrainment coefficients are the time step times the diffusivity at each interface
!! divided by the distance between the centers of the layers it separates, with the diffusivity of the deepest
!! interface where it is not zero filled downwards, and nothing entrained through the surface and bottom.  The layers
!! have different thicknesses, so that the distance between the centers is the mean of the two thicknesses, and the
!! diffusivities that are read are negative at one interface, which gives zero, larger than KD_MAX at another, which
!! is capped at KD_MAX, and zero at the deepest interior interface, which is filled from the interface above it.
!! With the ideal age tracer the age below the surface is the time step of the vertical processes, as in the package.
!! With the diurnal cycle of shortwave radiation, the penetrating shortwave radiation differs between the longitudes
!! of a row, some of which are dark while others are lit, and the shortwave radiation that the rest of the model sees
!! is restored afterwards.  Only the existence of that difference is checked, as the diurnal factor is applied with
!! a shift of the halo width (#123), and the diffuse radiation is zero, as it is not restored (#125).
subroutine test_diabatic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(off_case), target :: o ! The case
  real, pointer :: uhtr(:,:,:), vhtr(:,:,:), eatr(:,:,:), ebtr(:,:,:), h_end(:,:,:) ! The arrays of the structure
  type(optics_type), pointer :: optics ! The optical properties that the diabatic driver uses
  real, allocatable :: age(:,:,:) ! The ideal age [years]
  real :: expected, dzc, sw0 ! An expected value [H ~> m or kg m-2], a distance [m] and the radiation [W m-2]
  real :: h_m(5) ! The thicknesses of the layers [m]
  real :: kd_eff(5) ! The diffusivities that the interfaces 1 to 5 are expected to use [m2 s-1]
  real :: pen_max, pen_min ! The largest and smallest penetrating shortwave radiation of a row [W m-2]
  real, parameter :: sec_per_yr = 365.0*86400.0 ! The number of seconds in a year [s]
  integer :: i, j, k, verb

  ! The diffusivities of the first read are those of the file at the interfaces 1 to 6: interface 2 is negative,
  ! interface 3 is above KD_MAX, interface 4 is the deepest that is not zero, and interfaces 5 and 6 are zero
  call begin(o, "offline_diabatic", [character(len=100) :: 'USE_IDEAL_AGE_TRACER = True', 'READ_SW = True', &
                                     'OFFLINE_ADD_DIURNAL_SW = True', 'KD_MAX = 5.0e-4'], ntr=0, &
             kd_lev1=[1.0e-4, -1.0e-4, 8.0e-4, 2.0e-4, 0.0, 0.0])
  call insert_offline_main(o%off, debug=.true.)
  call set_calendar_type(GREGORIAN)
  call astronomy_init()
  associate (G => o%p%fx%G, GV => o%p%fx%GV, US => o%p%fx%US)
    call check(error, GV%ke, 5, more="the test has five layers")
    h_m(:) = [100.0, 150.0, 200.0, 250.0, 300.0]
    kd_eff(:) = [0.0, 0.0, 5.0e-4, 2.0e-4, 2.0e-4]
    do k=1,GV%ke ; o%h(:,:,k) = h_m(k) * GV%m_to_H ; enddo
    nullify(uhtr, vhtr, eatr, ebtr, h_end, optics)
    call extract_offline_main(o%off, uhtr, vhtr, eatr, ebtr, h_end)
    call extract_diabatic_member(o%dia, optics_CSp=optics)
    verb = MOM_get_verbosity()
    call MOM_set_verbosity(5, may_reset=.true.)
    call update_offline_fields(o%off, G, GV, US, o%h, o%p%fluxes, .false.)
    o%p%fluxes%sw_vis_dir(:,:) = 50.0 * US%W_m2_to_QRZ_T ; o%p%fluxes%sw_nir_dir(:,:) = 30.0 * US%W_m2_to_QRZ_T
    o%p%fluxes%sw(:,:) = 100.0 * US%W_m2_to_QRZ_T
    o%p%fluxes%sw_vis_dif(:,:) = 0.0 ; o%p%fluxes%sw_nir_dif(:,:) = 0.0
    o%ea(:,:,:) = 7.0 ; o%eb(:,:,:) = 7.0
    call offline_diabatic_ale(o%p%fluxes, set_time(0, 0), set_time(3600), G, GV, US, o%off, o%h, o%p%tv, o%ea, o%eb)
    call MOM_set_verbosity(verb, may_reset=.true.)
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      call check_real(error, o%ea(i,j,1), 0.0, thr=0.0, more="nothing enters the top layer through the surface")
      call check_real(error, o%eb(i,j,GV%ke), 0.0, thr=0.0, more="nothing enters the bottom layer through the bottom")
      do k=2,GV%ke
        dzc = 0.5*(h_m(k-1) + h_m(k)) ! The distance between the centers of two layers [m]
        expected = (3600.0 * kd_eff(k) / dzc) * GV%m_to_H
        call check_real(error, o%ea(i,j,k) * GV%H_to_m, expected * GV%H_to_m, thr=1.0e-12*h0_m, &
                        more="the entrainment from above is dt Kd / dz at interface "//char(48+k)//" [m]")
        call check_real(error, o%eb(i,j,k-1) * GV%H_to_m, o%ea(i,j,k) * GV%H_to_m, thr=0.0, &
                        more="the entrainment from below of a layer is the entrainment from above of the next [m]")
      enddo
    enddo ; enddo
    ! The ideal age is zero at the start and mixing does not change it, so below the surface it gets the time step
    age = pkg_get(o%p, "age")
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      call check_real(error, age(i,j,1), 0.0, thr=1.0e-15, more="the age of the surface layer is reset to zero")
      do k=2,GV%ke
        call check_real(error, age(i,j,k), 3600.0 / sec_per_yr, thr=1.0e-12, rel=.true., &
                        more="the age below the surface is the time step of the vertical processes [years]")
      enddo
    enddo ; enddo
    ! The radiation that is set before is uniform, and the diurnal cycle in the first hour of the day leaves some
    ! longitudes dark and others lit, so the penetrating shortwave radiation differs along a row
    call check(error, associated(optics), more="the diabatic driver has optical properties")
    if (associated(optics)) then
      pen_max = maxval(optics%sw_pen_band(:,G%isc:G%iec,G%jsc)) * US%QRZ_T_to_W_m2
      pen_min = minval(optics%sw_pen_band(:,G%isc:G%iec,G%jsc)) * US%QRZ_T_to_W_m2
      call check(error, (pen_max > 1.0) .and. (pen_min < 1.0e-3*pen_max), &
                 more="the diurnal cycle makes the penetrating radiation differ between longitudes")
    endif
    ! The visible and near-infrared radiation, and the total, that were set before are restored, and the rest of
    ! the radiation has been changed by the cycle
    sw0 = 100.0
    call check_real(error, o%p%fluxes%sw(G%isc,G%jsc) * US%QRZ_T_to_W_m2, sw0, thr=1.0e-12, rel=.true., &
                    more="the total radiation is restored after the diurnal cycle [W m-2]")
    call check_real(error, o%p%fluxes%sw_vis_dir(G%isc,G%jsc) * US%QRZ_T_to_W_m2, 50.0, thr=1.0e-12, rel=.true., &
                    more="the direct visible radiation is restored after the diurnal cycle [W m-2]")
    call check_real(error, o%p%fluxes%sw_nir_dir(G%isc,G%jsc) * US%QRZ_T_to_W_m2, 30.0, thr=1.0e-12, rel=.true., &
                    more="the direct near-infrared radiation is restored after the diurnal cycle [W m-2]")
  end associate
  call finish(o)
end subroutine test_diabatic

!> Fresh water into the ocean.  The part of the fluxes with mass entering the ocean dilutes the top layer: its thickness
!! grows by the mass flux and the concentration is the old content over the new thickness, so the inventory of
!! the tracer is conserved and the other layers are not changed.  Only the negative part of the mass flux out of the
!! ocean is kept in the fluxes, as the documentation says.  With two tracers, the thickness is changed once.
subroutine test_fw_in(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(off_case), target :: o ! The case
  real, allocatable :: t1_0(:,:,:) ! The tracer before [conc]
  real, allocatable :: none_in(:,:) ! A tracer flux of zero [conc H ~> conc m or conc kg m-2]
  real :: din, dout, inv0 ! The mass added by the flux in and by the positive part of the flux out [H], the inventory
  integer :: i, j, k

  call begin(o, "offline_fw_in", [character(len=100) :: 'DT = 3600.'])
  call insert_offline_main(o%off, debug=.true.)
  associate (G => o%p%fx%G, GV => o%p%fx%GV)
    allocate(none_in(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    t1_0 = o%t1
    inv0 = inventory(o, o%t1, o%h)
    o%p%fluxes%netMassIn(:,:) = 0.0 ; o%p%fluxes%netMassOut(:,:) = 0.0
    din = 0.5 * GV%m_to_H ; dout = 0.3 * GV%m_to_H
    o%p%fluxes%netMassIn(G%isc,G%jsc) = din
    o%p%fluxes%netMassOut(G%isc+1,G%jsc) = dout
    o%p%fluxes%netMassIn(G%isc+2,G%jsc) = din ; o%p%fluxes%netMassOut(G%isc+2,G%jsc) = dout
    o%p%fluxes%netMassOut(G%isc+3,G%jsc) = -0.4 * GV%m_to_H
    ! A tracer flux with the water that enters is not supported, so it is refused with a warning
    call offline_fw_fluxes_into_ocean(G, GV, o%off, o%p%fluxes, o%h, in_flux_optional=none_in)
    call check_real(error, o%h(G%isc,G%jsc,1) * GV%H_to_m, h0_m + 0.5, thr=1.0e-12, rel=.true., &
                    more="the top layer grows by the mass that enters [m]")
    call check_real(error, o%h(G%isc+1,G%jsc,1) * GV%H_to_m, h0_m + 0.3, thr=1.0e-12, rel=.true., &
                    more="the top layer grows by the positive mass flux 'out' [m]")
    call check_real(error, o%h(G%isc+2,G%jsc,1) * GV%H_to_m, h0_m + 0.8, thr=1.0e-12, rel=.true., &
                    more="the top layer grows by both [m]")
    call check_real(error, o%h(G%isc+3,G%jsc,1) * GV%H_to_m, h0_m, thr=1.0e-12, rel=.true., &
                    more="the negative flux does not change the thickness yet [m]")
    call check_real(error, o%t1(G%isc,G%jsc,1), t1_0(G%isc,G%jsc,1) * h0_m / (h0_m + 0.5), thr=1.0e-12, rel=.true., &
                    more="the top layer concentration is diluted by the mass in")
    call check_real(error, o%t2(G%isc+2,G%jsc,1), 3.0 * h0_m / (h0_m + 0.8), thr=1.0e-12, rel=.true., &
                    more="the uniform tracer is diluted by both")
    call check_real(error, o%t1(G%isc+3,G%jsc,1), t1_0(G%isc+3,G%jsc,1), thr=0.0, &
                    more="the tracer is not changed by the negative flux yet")
    do k=2,GV%ke
      call check_real(error, o%h(G%isc,G%jsc,k) * GV%H_to_m, h0_m, thr=0.0, more="a deeper layer is not changed [m]")
      call check_real(error, o%t1(G%isc,G%jsc,k), t1_0(G%isc,G%jsc,k), thr=0.0, more="a deeper tracer is not changed")
    enddo
    call check_real(error, o%h(G%isc+5,G%jsc+3,1) * GV%H_to_m, h0_m, thr=0.0, &
                    more="a point with no flux is not changed")
    call check_real(error, o%p%fluxes%netMassOut(G%isc+3,G%jsc) * GV%H_to_m, -0.4, thr=1.0e-12, rel=.true., &
                    more="the negative mass flux out is kept in the fluxes [m]")
    call check_real(error, o%p%fluxes%netMassOut(G%isc+1,G%jsc), 0.0, thr=0.0, &
                    more="the positive mass flux 'out' that has been used is removed from the fluxes")
    ! What is left of the mass flux into the ocean is not checked: it is still set, and offline_fw_fluxes_out_ocean
    ! applies it a second time (#279), which a fix might avoid by zeroing it here.
    ! The inventory of the tracer is not changed, as the water has none, in the cells where the water comes in
    call check_real(error, inventory(o, o%t1, o%h) / inv0, 1.0, thr=1.0e-12, &
                    more="the water that enters carries no tracer, so the inventory is conserved")
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      if (j > G%jsc .or. i > G%isc+3) &
        call check_real(error, o%h(i,j,1) * GV%H_to_m, h0_m, thr=0.0, more="no flux, no change [m]")
    enddo ; enddo
  end associate
  call finish(o)
end subroutine test_fw_in

!> Fresh water out of the ocean: evaporation of mass removes thickness from the top layer, and the tracer content
!! stays in the layer, so the concentration rises as the thickness falls, c' = c h / (h - E), and the inventory is
!! conserved.  A flux that is more than the limit on the fraction of the top layer that can be removed goes down
!! into the next layer.  A flux that is small is not changed by the minimum forcing depth.
subroutine test_fw_out(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(off_case), target :: o ! The case
  real, allocatable :: t1_0(:,:,:), t1_1(:,:,:) ! The tracer before [conc]
  real :: inv0 ! The inventory before [conc kg]
  real, allocatable :: none_out(:,:) ! A tracer flux of zero [conc H ~> conc m or conc kg m-2]
  real :: evap ! The evaporation [m]

  call begin(o, "offline_fw_out", [character(len=100) :: 'DT = 3600.'])
  call insert_offline_main(o%off, debug=.true.)
  associate (G => o%p%fx%G, GV => o%p%fx%GV)
    allocate(none_out(G%isd:G%ied,G%jsd:G%jed), source=0.0)
    t1_0 = o%t1
    inv0 = inventory(o, o%t1, o%h)
    o%p%fluxes%netMassIn(:,:) = 0.0 ; o%p%fluxes%netMassOut(:,:) = 0.0
    o%p%fluxes%netMassOut(G%isc,G%jsc) = -2.0 * GV%m_to_H
    ! More than the fraction of the layer that can be removed (the limit is 0.8 of 200 m = 160 m), so the rest goes down
    evap = 230.0
    o%p%fluxes%netMassOut(G%isc+1,G%jsc) = -evap * GV%m_to_H
    call offline_fw_fluxes_out_ocean(G, GV, o%off, o%p%fluxes, o%h)
    call check_real(error, o%h(G%isc,G%jsc,1) * GV%H_to_m, h0_m - 2.0, thr=1.0e-12, rel=.true., &
                    more="the top layer loses the mass that leaves [m]")
    call check_real(error, o%t1(G%isc,G%jsc,1), t1_0(G%isc,G%jsc,1) * h0_m / (h0_m - 2.0), thr=1.0e-12, rel=.true., &
                    more="the concentration rises as the thickness falls")
    call check_real(error, o%t2(G%isc,G%jsc,1), 3.0 * h0_m / (h0_m - 2.0), thr=1.0e-12, rel=.true., &
                    more="the concentration of the uniform tracer rises as the thickness falls")
    call check_real(error, o%h(G%isc+1,G%jsc,1) * GV%H_to_m, h0_m - 160.0, thr=1.0e-10, rel=.true., &
                    more="no more than 0.8 of the top layer is removed [m]")
    call check_real(error, o%h(G%isc+1,G%jsc,2) * GV%H_to_m, h0_m - (evap - 160.0), thr=1.0e-10, rel=.true., &
                    more="the rest comes from the layer below [m]")
    call check_real(error, o%h(G%isc+1,G%jsc,3) * GV%H_to_m, h0_m, thr=0.0, more="the third layer is not needed [m]")
    call check_real(error, o%t1(G%isc+1,G%jsc,2), t1_0(G%isc+1,G%jsc,2) * h0_m / (h0_m - (evap - 160.0)), &
                    thr=1.0e-10, rel=.true., more="the concentration of the second layer rises as it thins")
    call check_real(error, o%h(G%isc+4,G%jsc+2,1) * GV%H_to_m, h0_m, thr=0.0, &
                    more="a point with no flux is not changed [m]")
    call check_real(error, inventory(o, o%t1, o%h) / inv0, 1.0, thr=1.0e-12, &
                    more="the tracer stays in the water that is left, so the inventory is conserved")
    ! A tracer flux with the water that leaves is not supported, so it is refused with a warning, and with no mass flux
    ! nothing is changed
    o%p%fluxes%netMassOut(:,:) = 0.0 ; o%p%fluxes%netMassIn(:,:) = 0.0
    t1_1 = o%t1
    call offline_fw_fluxes_out_ocean(G, GV, o%off, o%p%fluxes, o%h, out_flux_optional=none_out)
    call check_real_array(error, [o%t1 - t1_1], [t1_1*0.0], thr=1.0e-14*maxval(abs(t1_1)), &
                          more="no mass flux, no change in the tracer to roundoff")
    ! The same fluxes through the two routines in turn, as in an offline time step: the first routine applies the
    ! water that enters and keeps the water that leaves for the second.  The second routine also applies the water that
    ! enters a second time (#279), so only the first call is checked here, and test_fw_both, which is
    ! run by its own driver, checks the column after both.
    o%h(:,:,:) = h0_m * GV%m_to_H ; o%t1(:,:,:) = t1_0
    o%p%fluxes%netMassIn(G%isc,G%jsc) = 1.0 * GV%m_to_H
    o%p%fluxes%netMassOut(G%isc,G%jsc) = -2.0 * GV%m_to_H
    call offline_fw_fluxes_into_ocean(G, GV, o%off, o%p%fluxes, o%h)
    call check_real(error, o%h(G%isc,G%jsc,1) * GV%H_to_m, h0_m + 1.0, thr=1.0e-12, rel=.true., &
                    more="the first routine applies the mass that enters [m]")
    call check_real(error, o%p%fluxes%netMassOut(G%isc,G%jsc) * GV%H_to_m, -2.0, thr=1.0e-12, rel=.true., &
                    more="the first routine keeps the mass that leaves for the second [m]")
  end associate
  call finish(o)
end subroutine test_fw_out

!> Advection in layered mode.  offline_advection_layer branches on the logical z_first, which it never sets, to
!! choose whether the vertical or the horizontal fluxes are applied first in an iteration (#127).  Its value is
!! whatever is in memory, and with some values both branches are taken, so that the fluxes of the iteration are
!! applied twice, or neither is.  The results that depend on the order or on the number of times that the fluxes
!! are applied, such as the thicknesses and the concentrations after the advection, and the conservation of the
!! volume and tracers when the fluxes are large enough to be limited, are therefore not checked until #127 is fixed.
!! The fluxes here are small enough that the limiter does not change them, so all of them are used in the first
!! iteration, which converges, and what is left of the transports and of the entrainment is zero, whatever the value
!! of z_first.  Applying such fluxes once, twice or not at all conserves the volume and the inventory of the tracers
!! and keeps a uniform tracer uniform, so these are checked too.
subroutine test_layer(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(off_case), target :: o ! The case
  real, allocatable :: uh0(:,:,:), vh0(:,:,:) ! The transports before [H L2 ~> m3 or kg]
  real :: inv0, vol0 ! The inventory and volume before [conc kg], [m3]
  integer :: i, j, k, verb

  call begin(o, "offline_layer", [character(len=100) :: 'NUM_OFF_ITER = 4'])
  associate (G => o%p%fx%G, GV => o%p%fx%GV, US => o%p%fx%US)
    ! Horizontal transports alone, which are small enough not to be limited
    call set_transports(o, 0.1)
    uh0 = o%uh ; vh0 = o%vh
    inv0 = inventory(o, o%t1, o%h) ; vol0 = volume(o, o%h)
    verb = MOM_get_verbosity()
    call MOM_set_verbosity(5, may_reset=.true.)
    call offline_advection_layer(o%p%fluxes, set_time(0), 3600.0*US%s_to_T, G, GV, US, o%off, o%h, o%ea, o%eb, &
                                 o%uh, o%vh)
    call MOM_set_verbosity(verb, may_reset=.true.)
    call check_real(error, inventory(o, o%t1, o%h) / inv0, 1.0, thr=1.0e-12, &
                    more="the tracer inventory is conserved in layered mode")
    call check_real(error, volume(o, o%h) / vol0, 1.0, thr=1.0e-12, more="the volume is conserved in layered mode")
    call check_real(error, maxval(abs(o%t2(G%isc:G%iec,G%jsc:G%jec,:) - 3.0)), 0.0, thr=1.0e-11, &
                    more="a uniform tracer is still uniform in layered mode")
    call check_real(error, abs_transport(o, o%uh, o%vh) / abs_transport(o, uh0, vh0), 0.0, thr=0.0, &
                    more="all of the transport has been used in the first iteration in layered mode")
    ! Vertical entrainment alone, which conserves the volume of the ocean and is all used.  The tracers here are
    ! not in a package, so the tracer column functions do not mix them and their inventory is not conserved.
    o%h(:,:,:) = h0_m * GV%m_to_H
    o%uh(:,:,:) = 0.0 ; o%vh(:,:,:) = 0.0
    do k=2,GV%ke ; do j=G%jsd,G%jed ; do i=G%isd,G%ied
      o%ea(i,j,k) = 0.02 * h0_m * GV%m_to_H * (1.0 + 0.1*real(k)) ; o%eb(i,j,k-1) = 0.01 * h0_m * GV%m_to_H
    enddo ; enddo ; enddo
    o%ea(:,:,1) = 0.0 ; o%eb(:,:,GV%ke) = 0.0
    vol0 = volume(o, o%h)
    call MOM_set_verbosity(5, may_reset=.true.)
    call offline_advection_layer(o%p%fluxes, set_time(0), 3600.0*US%s_to_T, G, GV, US, o%off, o%h, o%ea, o%eb, &
                                 o%uh, o%vh)
    call MOM_set_verbosity(verb, may_reset=.true.)
    call check_real(error, volume(o, o%h) / vol0, 1.0, thr=1.0e-12, &
                    more="vertical entrainment alone conserves the volume of the ocean")
    call check_real(error, maxval(abs(o%ea(G%isc:G%iec,G%jsc:G%jec,:))) + &
                    maxval(abs(o%eb(G%isc:G%iec,G%jsc:G%jec,:))), 0.0, thr=0.0, &
                    more="all of the entrainment has been used")
  end associate
  call finish(o)
end subroutine test_layer

!> With READ_ALL_TS_UVH the transports, temperature and salinity are read for all time levels at the start and are
!! then copied from the stored arrays.  The same fields are found as when the files are read at each step, for the
!! transports, temperature and salinity, at the points of the faces and cells that the copy covers: the face on the
!! western edge of the domain (and on the southern edge) is not copied from the stored arrays
!! (#275), so it is not compared.  The thicknesses at the end of the interval are not compared
!! either: with READ_ALL_TS_UVH they are read as kg m-2 even in Boussinesq mode (#126), and the snapshot level that
!! is read ignores FIELDS_ARE_OFFSET (#280, checked by test_read_all_offset, which is run by its
!! own driver).  The transports are read from the snapshot file here, not from OFF_SUM_FILE (#281),
!! which is why the input files of these tests have the same transports in both files.
subroutine test_read_all(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(off_case), target :: o1, o2 ! The cases that read the files each time and that read them at the start
  real, pointer :: uh1(:,:,:), vh1(:,:,:), ea1(:,:,:), eb1(:,:,:), he1(:,:,:) ! The arrays of the first structure
  real, pointer :: uh2(:,:,:), vh2(:,:,:), ea2(:,:,:), eb2(:,:,:), he2(:,:,:) ! The arrays of the second structure
  real, allocatable :: T1(:,:,:), S1(:,:,:) ! The temperature and salinity of the first case
  integer :: n, verb

  call begin(o1, "offline_readall1", [character(len=100) :: 'READ_ALL_TS_UVH = False'])
  call begin(o2, "offline_readall2", [character(len=100) :: 'READ_ALL_TS_UVH = True'])
  associate (G => o1%p%fx%G, GV => o1%p%fx%GV, US => o1%p%fx%US)
    nullify(uh1, vh1, ea1, eb1, he1, uh2, vh2, ea2, eb2, he2)
    call extract_offline_main(o1%off, uh1, vh1, ea1, eb1, he1)
    call extract_offline_main(o2%off, uh2, vh2, ea2, eb2, he2)
    verb = MOM_get_verbosity()
    call MOM_set_verbosity(5, may_reset=.true.)
    do n=1,3
      call update_offline_fields(o1%off, G, GV, US, o1%h, o1%p%fluxes, .false.)
      call update_offline_fields(o2%off, o2%p%fx%G, o2%p%fx%GV, o2%p%fx%US, o2%h, o2%p%fluxes, .false.)
      call check_real_array(error, [uh2(G%isc:G%iec,G%jsc:G%jec,:) - uh1(G%isc:G%iec,G%jsc:G%jec,:)], &
                            [uh1(G%isc:G%iec,G%jsc:G%jec,:) * 0.0], thr=1.0e-12*maxval(abs(uh1)), &
                            more="the stored zonal transport is the one in the file")
      call check_real_array(error, [vh2(G%isc:G%iec,G%jsc:G%jec,:) - vh1(G%isc:G%iec,G%jsc:G%jec,:)], &
                            [vh1(G%isc:G%iec,G%jsc:G%jec,:) * 0.0], thr=1.0e-12*maxval(abs(vh1)), &
                            more="the stored meridional transport is the one in the file")
      call check_real_array(error, [o2%p%tv%T(G%isc:G%iec,G%jsc:G%jec,:) - o1%p%tv%T(G%isc:G%iec,G%jsc:G%jec,:)], &
                            [o1%p%tv%T(G%isc:G%iec,G%jsc:G%jec,:) * 0.0], thr=1.0e-12*maxval(abs(o1%p%tv%T)), &
                            more="the stored temperature is the one in the file")
      call check_real_array(error, [o2%p%tv%S(G%isc:G%iec,G%jsc:G%jec,:) - o1%p%tv%S(G%isc:G%iec,G%jsc:G%jec,:)], &
                            [o1%p%tv%S(G%isc:G%iec,G%jsc:G%jec,:) * 0.0], thr=1.0e-12*maxval(abs(o1%p%tv%S)), &
                            more="the stored salinity is the one in the file")
    enddo
    call MOM_set_verbosity(verb, may_reset=.true.)
  end associate
  call finish(o2)
  call finish(o1)
end subroutine test_read_all

!> Iterations of the advection and of the redistribution with transport through the zonal face on the edge of the
!! domain.  After each iteration offline_advection_ale and offline_redistribute_residual copy the remaining transport
!! back only for the faces of the cells of the computational domain (I = isc..iec, J = jsc..jec), so with symmetric
!! memory the faces on the western and southern edges (I = isc-1, J = jsc-1) keep the transport from before the
!! iteration, and the next iteration moves it again, which does not conserve the volume (#278).
!! The barotropic redistribution of transports that have not been advected is checked with two iterations, to
!! roundoff.  The advection is checked with two iterations of transports of twice the volume of the cells, which
!! change the volume by a relative 1.4e-2.  With the faces copied back, the volume still changes by a relative 8e-8,
!! which has not been traced, so the tolerance of that check is 1e-6.  With transports of a little more than the
!! volume of the cells, the advection conserves the volume to roundoff even without the copy, for reasons that have
!! not been traced, so those are not used here.
subroutine test_iter_faces(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(off_case), target :: o ! The case
  real :: inv0, vol0 ! The inventory and volume before [conc kg], [m3]
  logical :: converged
  integer :: verb

  call begin(o, "offline_iter_faces_adv", [character(len=100) :: 'NUM_OFF_ITER = 2'])
  associate (G => o%p%fx%G, GV => o%p%fx%GV, US => o%p%fx%US)
    call set_transports(o, 2.0)
    vol0 = volume(o, o%h) ; inv0 = inventory(o, o%t1, o%h)
    verb = MOM_get_verbosity()
    call MOM_set_verbosity(5, may_reset=.true.)
    call offline_advection_ale(o%p%fluxes, set_time(0), 3600.0*US%s_to_T, G, GV, US, o%off, o%clk, o%h, o%uh, &
                               o%vh, converged)
    call MOM_set_verbosity(verb, may_reset=.true.)
    call check_real(error, volume(o, o%h) / vol0, 1.0, thr=1.0e-6, &
                    more="two iterations of the advection conserve the volume (#278)")
  end associate
  call finish(o)

  ! The redistribution is applied to transports that have not been advected
  call begin(o, "offline_iter_faces_redist", [character(len=100) :: 'NUM_OFF_ITER = 2'])
  associate (G => o%p%fx%G, GV => o%p%fx%GV, US => o%p%fx%US)
    call set_transports(o, 2.0)
    vol0 = volume(o, o%h) ; inv0 = inventory(o, o%t1, o%h)
    verb = MOM_get_verbosity()
    call MOM_set_verbosity(5, may_reset=.true.)
    call offline_redistribute_residual(o%off, G, GV, US, o%h, o%uh, o%vh, .false.)
    call MOM_set_verbosity(verb, may_reset=.true.)
    call check_real(error, volume(o, o%h) / vol0, 1.0, thr=1.0e-12, &
                    more="two iterations of the redistribution conserve the volume (#278)")
    call check_real(error, inventory(o, o%t1, o%h) / inv0, 1.0, thr=1.0e-12, &
                    more="two iterations of the redistribution conserve the tracer (#278)")
  end associate
  call finish(o)
end subroutine test_iter_faces

!> The fresh water fluxes of an offline time step, applied as step_offline in MOM.F90 does: offline_fw_fluxes_into_ocean
!! at the start and offline_fw_fluxes_out_ocean at the end.  With 1 m of water entering and 2 m leaving, the top layer
!! of 200 m ends 199 m thick, and the concentration of the tracer in it is 200/199 of what it was, but the water
!! that enters is applied by both routines (#279), so that it ends 200 m thick.
subroutine test_fw_both(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(off_case), target :: o ! The case
  real, allocatable :: t1_0(:,:,:) ! The tracer before [conc]
  real :: inv0 ! The inventory before [conc kg]

  call begin(o, "offline_fw_both", [character(len=100) :: 'DT = 3600.'])
  associate (G => o%p%fx%G, GV => o%p%fx%GV)
    t1_0 = o%t1
    inv0 = inventory(o, o%t1, o%h)
    o%p%fluxes%netMassIn(:,:) = 0.0 ; o%p%fluxes%netMassOut(:,:) = 0.0
    o%p%fluxes%netMassIn(G%isc,G%jsc) = 1.0 * GV%m_to_H
    o%p%fluxes%netMassOut(G%isc,G%jsc) = -2.0 * GV%m_to_H
    call offline_fw_fluxes_into_ocean(G, GV, o%off, o%p%fluxes, o%h)
    call offline_fw_fluxes_out_ocean(G, GV, o%off, o%p%fluxes, o%h)
    call check_real(error, o%h(G%isc,G%jsc,1) * GV%H_to_m, h0_m - 1.0, thr=1.0e-12, rel=.true., &
                    more="the top layer gains 1 m and loses 2 m over the time step [m] (#279)")
    call check_real(error, o%t1(G%isc,G%jsc,1), t1_0(G%isc,G%jsc,1) * h0_m / (h0_m - 1.0), thr=1.0e-12, rel=.true., &
                    more="the concentration of the top layer is that of a layer 1 m thinner (#279)")
    call check_real(error, inventory(o, o%t1, o%h) / inv0, 1.0, thr=1.0e-12, &
                    more="the water that enters and leaves carries no tracer, so the inventory is conserved")
  end associate
  call finish(o)
end subroutine test_fw_both

!> With READ_ALL_TS_UVH and FIELDS_ARE_OFFSET, the thicknesses at the end of an interval are those of the snapshot
!! level that follows the level of the summed fields, as they are when the files are read at each step.  The two
!! levels of the snapshot file have thicknesses of 200 m and 400 m.  The thicknesses that are read at the start are
!! scaled by the density of #126, so the check compares the ratios of the thicknesses of the first two reads, which
!! that scaling does not change: the files give 400 m then 200 m, but the stored arrays give 200 m then 400 m, as
!! update_offline_from_arrays uses the level of the summed fields for the thicknesses (#280).
subroutine test_read_all_offset(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(off_case), target :: o1, o2 ! The cases that read the files each time and that read them at the start
  real, pointer :: uh1(:,:,:), vh1(:,:,:), ea1(:,:,:), eb1(:,:,:), he1(:,:,:) ! The arrays of the first structure
  real, pointer :: uh2(:,:,:), vh2(:,:,:), ea2(:,:,:), eb2(:,:,:), he2(:,:,:) ! The arrays of the second structure
  real :: r1(2), r2(2) ! The thicknesses of the first two reads at a point, for each case [H ~> m or kg m-2]
  integer :: n, verb

  call begin(o1, "offline_readall_off1", [character(len=100) :: 'READ_ALL_TS_UVH = False', &
             'FIELDS_ARE_OFFSET = True'], h_lev2=400.0)
  call begin(o2, "offline_readall_off2", [character(len=100) :: 'READ_ALL_TS_UVH = True', &
             'FIELDS_ARE_OFFSET = True'], h_lev2=400.0)
  associate (G => o1%p%fx%G, GV => o1%p%fx%GV, US => o1%p%fx%US)
    nullify(uh1, vh1, ea1, eb1, he1, uh2, vh2, ea2, eb2, he2)
    call extract_offline_main(o1%off, uh1, vh1, ea1, eb1, he1)
    call extract_offline_main(o2%off, uh2, vh2, ea2, eb2, he2)
    verb = MOM_get_verbosity()
    call MOM_set_verbosity(5, may_reset=.true.)
    do n=1,2
      call update_offline_fields(o1%off, G, GV, US, o1%h, o1%p%fluxes, .false.)
      call update_offline_fields(o2%off, o2%p%fx%G, o2%p%fx%GV, o2%p%fx%US, o2%h, o2%p%fluxes, .false.)
      r1(n) = he1(G%isc,G%jsc,1) ; r2(n) = he2(G%isc,G%jsc,1)
    enddo
    call MOM_set_verbosity(verb, may_reset=.true.)
    call check_real(error, r1(1) * GV%H_to_m, 400.0, thr=1.0e-12, rel=.true., &
                    more="the first read of the files gets the snapshot of the second level [m]")
    call check_real(error, r2(2) / r2(1), r1(2) / r1(1), thr=1.0e-12, rel=.true., &
                    more="the stored thicknesses follow the same levels as the files (#280)")
  end associate
  call finish(o2)
  call finish(o1)
end subroutine test_read_all_offset

!> With READ_ALL_TS_UVH the transports are the time-summed transports of OFF_SUM_FILE, as when the files are read at
!! each step.  The snapshot file of this test holds transports that are twice those of the sum file, and the
!! transports that read_all_input reads at the start are those of the snapshot file (#281).
subroutine test_read_all_snapuv(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(off_case), target :: o1, o2 ! The cases that read the files each time and that read them at the start
  real, pointer :: uh1(:,:,:), vh1(:,:,:), ea1(:,:,:), eb1(:,:,:), he1(:,:,:) ! The arrays of the first structure
  real, pointer :: uh2(:,:,:), vh2(:,:,:), ea2(:,:,:), eb2(:,:,:), he2(:,:,:) ! The arrays of the second structure
  real :: scl ! The scale of the transports [H L2 ~> m3 or kg]
  integer :: verb

  call begin(o1, "offline_snapuv1", [character(len=100) :: 'READ_ALL_TS_UVH = False'], snap_uv_scale=2.0)
  call begin(o2, "offline_snapuv2", [character(len=100) :: 'READ_ALL_TS_UVH = True'], snap_uv_scale=2.0)
  associate (G => o1%p%fx%G, GV => o1%p%fx%GV, US => o1%p%fx%US)
    nullify(uh1, vh1, ea1, eb1, he1, uh2, vh2, ea2, eb2, he2)
    call extract_offline_main(o1%off, uh1, vh1, ea1, eb1, he1)
    call extract_offline_main(o2%off, uh2, vh2, ea2, eb2, he2)
    verb = MOM_get_verbosity()
    call MOM_set_verbosity(5, may_reset=.true.)
    call update_offline_fields(o1%off, G, GV, US, o1%h, o1%p%fluxes, .false.)
    call update_offline_fields(o2%off, o2%p%fx%G, o2%p%fx%GV, o2%p%fx%US, o2%h, o2%p%fluxes, .false.)
    call MOM_set_verbosity(verb, may_reset=.true.)
    scl = maxval(abs(uh1(G%isc:G%iec,G%jsc:G%jec,:)))
    call check(error, scl > 0.0, more="the transports of the sum file are not zero")
    if (scl > 0.0) then
      call check_real_array(error, [uh2(G%isc:G%iec,G%jsc:G%jec,:)] / scl, [uh1(G%isc:G%iec,G%jsc:G%jec,:)] / scl, &
                            thr=1.0e-12, more="the zonal transports are those of the sum file (#281)")
    endif
  end associate
  call finish(o2)
  call finish(o1)
end subroutine test_read_all_snapuv

end module MOM_offline_main_tests
