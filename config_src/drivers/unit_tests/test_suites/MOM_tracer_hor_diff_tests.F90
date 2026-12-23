! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of the lateral diffusion of tracers along layers, and of the epipycnal diffusion between the mixed layers
!! and the interior.
!!
!! The tests run on the shared grid of the test fixture, which a driver sets to an 8 x 6 x 5 Cartesian grid with
!! 100 km cells and 4 halo points.  As in the model, the grid is periodic in x and has walls to the north and
!! south, where the land beyond the walls has no thickness, so the flux through a wall is zero.
!!
!! The diffusion along layers is an explicit step of
!!   T(i) += Kh dt / dx**2 * (T(i-1) + T(i+1) - 2 T(i)),
!! which for a cosine mode of the tracer that fits the periodic domain, or the cell-centered cosine mode that
!! has no flux through the walls, multiplies the mode by 1 - r * 4 sin(k dx / 2)**2, with the diffusion number
!! r = Kh dt / dx**2.  The tests use this to find the diffusivity that the code applied at the u-points and at the
!! v-points, to check the way that the background diffusivity, the Eady-based diffusivity, MEKE, the resolution
!! function, the passivity and the limits combine, and to check the iterations that keep the diffusion stable.
!! The flux form conserves the content of the tracer, the sum of its concentration times the volume of each cell,
!! decreases its variance, and leaves a uniform tracer unchanged.  The epipycnal diffusion that mixes the mixed and
!! buffer layers with the layers of the same density in neighboring columns is the diffusion along the layers when
!! all columns have the same densities, and otherwise is tested for its symmetries (a section along x and along y,
!! the order of the mixed and buffer layers, a second tracer that is a linear function of the first), its fluxes,
!! conservation and the absence of new extrema.  The fluxes at the faces from the variable mixing, with fields and
!! metrics that vary, are compared with an independent calculation, and the diagnostics are read back from the file.
!! The diffusivities and the results are in MKS units, so a run with dimensional rescaling tests dimensional
!! consistency.
module MOM_tracer_hor_diff_tests

use MOM_CVMix_KPP, only : KPP_CS
use MOM_diabatic_driver, only : diabatic_CS
use MOM_diag_mediator, only : enable_averaging, disable_averaging, diag_mediator_end
use MOM_diag_mediator_tests, only : read_var, missing
use MOM_EOS, only : EOS_type, EOS_init
use MOM_lateral_mixing_coeffs, only : VarMix_CS
use MOM_MEKE_types, only : MEKE_type
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_test_fixture, only : shared_grid_copy, save_shared_grid, restore_shared_grid
use MOM_testdrive_utils, only : check, check_real
use MOM_time_manager, only : time_type, set_time
use MOM_tracer_hor_diff, only : tracer_hordiff, tracer_hor_diff_init, tracer_hor_diff_end, tracer_hor_diff_CS
use MOM_tracer_registry, only : tracer_registry_type, tracer_registry_init, register_tracer, tracer_registry_end
use MOM_variables, only : thermo_var_ptrs, vertvisc_type
use netcdf, only : nf90_open, nf90_close, nf90_noerr, nf90_nowrite
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_diag_tests, collect_diag_ebt_tests, collect_diag_const_tests
public :: collect_sqg_struct_tests, collect_ndiff_bottom_tests

real, parameter :: pi = 4.0 * atan(1.0) !< The ratio of the circumference of a circle to its diameter [nondim]
real, parameter :: dt_s = 3000.0   !< The time step of the tests [s]
real, parameter :: h0_m = 200.0    !< The thickness of the layers [m]
real, parameter :: base = 3.0      !< The mean concentration of the modes that are diffused [conc]
real, parameter :: amp = 2.0       !< The amplitude of the modes that are diffused [conc]
integer, parameter :: n_scen = 10  !< The number of scenarios of diffusivity that are tested

!> The model state that a test uses
type :: hd_state
  type(tracer_registry_type), pointer :: Reg => NULL() !< The tracer registry
  type(tracer_hor_diff_CS), pointer :: CS => NULL()    !< The diffusion control structure
  type(diabatic_CS), pointer :: diabatic => NULL()     !< No diabatic control structure, except for the
                                                       !! boundary diffusion
  type(KPP_CS), pointer :: KPP => NULL()               !< The KPP control structure that the boundary diffusion
                                                       !! needs as a boundary layer scheme
  type(EOS_type) :: EOS                    !< The equation of state
  type(thermo_var_ptrs) :: tv              !< The thermodynamic state
  type(MEKE_type) :: MEKE                  !< The MEKE fields
  type(VarMix_CS) :: VarMix                !< The variable mixing coefficients
  type(vertvisc_type) :: visc              !< The vertical viscosities, which are not used
  real, allocatable :: t1(:,:,:)           !< The first tracer [conc]
  real, allocatable :: t2(:,:,:)           !< The second tracer [conc]
  real, allocatable :: h(:,:,:)            !< The layer thicknesses [H ~> m or kg m-2]
  real, allocatable :: T(:,:,:)            !< The temperature [C ~> degC]
  real, allocatable :: S(:,:,:)            !< The salinity [S ~> ppt]
  real, allocatable :: dfx(:,:,:)          !< The zonal diffusive flux of the first tracer [conc H L2 T-1]
  real, allocatable :: dfy(:,:,:)          !< The meridional diffusive flux of the first tracer [conc H L2 T-1]
  real, allocatable :: dfx2(:,:)           !< The vertical sum of dfx [conc H L2 T-1]
  real, allocatable :: dfy2(:,:)           !< The vertical sum of dfy [conc H L2 T-1]
  real :: dt                               !< The time step [T ~> s]
  real :: dx_m                             !< The grid spacing [m]
  integer :: ni                            !< The number of cells across the domain in x
  integer :: nj                            !< The number of cells across the domain in y
end type hd_state

!> The results of the epipycnal diffusion of a section
type :: section_result
  real :: t(6,5)       !< The first tracer along the section in each layer after the diffusion [conc]
  real :: t0(6,5)      !< The first tracer along the section in each layer before the diffusion [conc]
  real :: spread       !< The largest difference of the first tracer across the section [conc]
  real :: err_div      !< The largest difference between the change of the content of a column and the convergence
                       !! of the vertically integrated fluxes, relative to the largest content of a column [nondim]
  real :: err_t2       !< The largest difference between the second tracer and 11 minus the first [conc]
  real :: err_cont     !< The change of the total content of the first tracer, relative to it [nondim]
end type section_result

contains

!> Collect the tests of the tracer diffusion
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("no diffusivity, init and end", test_off), &
    new_unittest("uniform tracers are unchanged, and content is conserved", test_conservation), &
    new_unittest("modes decay at the rate of the explicit step", test_decay), &
    new_unittest("land faces block the flux", test_land), &
    new_unittest("diffusive CFL limits and iterations", test_cfl), &
    new_unittest("diffusivities from the variable mixing", test_varmix), &
    new_unittest("diffusivities at faces between cells that differ, with varying metrics", &
                 test_face_diffusivities), &
    new_unittest("diffusive fluxes give the change in content", test_fluxes), &
    new_unittest("diffusion with prescribed diffusivities of an offline run", test_offline), &
    new_unittest("debugging output does not change results", test_debug), &
    new_unittest("epipycnal diffusion conserves content and makes no new extrema", test_epipycnal), &
    new_unittest("epipycnal diffusion options", test_epipycnal_options), &
    new_unittest("epipycnal diffusion with the same densities in all columns is diffusion along layers", &
                 test_epipycnal_same_density), &
    new_unittest("epipycnal diffusion of a section is the same along x and y and matches its fluxes", &
                 test_epipycnal_section), &
    new_unittest("neutral diffusion of flat neutral surfaces is diffusion along layers", test_neutral), &
    new_unittest("horizontal boundary diffusion conserves content and follows the vertical structure", test_hbd) ]
end subroutine collect_tests

!> Collect the test of the structure of the diffusivity with KHTR_USE_SQG_STRUCT, which fails until
!! #353 is fixed
subroutine collect_sqg_struct_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("the boundary and neutral diffusion use the structure of the diffusivity with "// &
                         "KHTR_USE_SQG_STRUCT (#353)", test_sqg_struct) ]
end subroutine collect_sqg_struct_tests

!> Collect the test of the coefficient of the last layer in the neutral diffusion, which fails until
!! #354 is fixed
subroutine collect_ndiff_bottom_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("the neutral diffusion of the last layer has the mean coefficient of its interfaces "// &
                         "(#354)", test_ndiff_bottom) ]
end subroutine collect_ndiff_bottom_tests

!> Collect the test of the diagnostics with the structure function of the diffusivity at full depth
subroutine collect_diag_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("diagnostics do not change the diffusion, full depth structure", test_diagnostics_full) ]
end subroutine collect_diag_tests

!> Collect the test of the diagnostics with the equivalent barotropic structure of the diffusivity
subroutine collect_diag_ebt_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics do not change the diffusion, EBT structure", test_diagnostics_ebt) ]
end subroutine collect_diag_ebt_tests

!> Collect the test of the diagnostics of a constant diffusivity that is limited by the diffusive CFL number
subroutine collect_diag_const_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("diagnostics of a limited constant diffusivity do not change the diffusion", &
                         test_diagnostics_constant) ]
end subroutine collect_diag_const_tests

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> The text of a real number
function real_str(x) result(s)
  real, intent(in) :: x !< The number
  character(len=:), allocatable :: s !< Its text
  character(len=40) :: buf

  write(buf, '(es24.16)') x
  s = trim(adjustl(buf))
end function real_str

!> Allocate the state, initialize the diffusion from the parameters of the fixture and register the tracers.
subroutine begin_case(fx, st, lines, ntr, flux_diags, hbd)
  type(test_fixture_type), target, intent(inout) :: fx  !< The model setup
  type(hd_state), target,  intent(inout) :: st  !< The state, which is allocated here
  character(len=*),        intent(in)    :: lines(:) !< Lines of MOM_input text
  integer,                 intent(in)    :: ntr !< The number of tracers, 1 or 2
  logical,       optional, intent(in)    :: flux_diags !< If true, the first tracer has diffusive flux arrays
  logical,       optional, intent(in)    :: hbd !< If true, give the module a boundary layer scheme, as
                                                !! the horizontal boundary diffusion needs
  ! Local variables
  real, pointer :: p_dfx(:,:,:), p_dfy(:,:,:), p_dfx2(:,:), p_dfy2(:,:) ! Pointers to the flux arrays [conc H L2 T-1]
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB, nz

  call test_fixture_init(fx, "tracer_hor_diff", lines)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed ; nz = fx%GV%ke
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB
  allocate(st%t1(isd:ied,jsd:jed,nz), source=1.0)
  allocate(st%t2(isd:ied,jsd:jed,nz), source=2.0)
  allocate(st%h(isd:ied,jsd:jed,nz), source=0.0)
  allocate(st%dfx(IsdB:IedB,jsd:jed,nz), source=0.0)
  allocate(st%dfy(isd:ied,JsdB:JedB,nz), source=0.0)
  allocate(st%dfx2(IsdB:IedB,jsd:jed), source=0.0)
  allocate(st%dfy2(isd:ied,JsdB:JedB), source=0.0)
  st%dt = dt_s * fx%US%s_to_T
  st%dx_m = fx%US%L_to_m * fx%G%dxT(fx%G%isc, fx%G%jsc)
  st%ni = fx%G%iec - fx%G%isc + 1 ; st%nj = fx%G%jec - fx%G%jsc + 1
  st%VarMix%use_variable_mixing = .false. ; st%VarMix%Resoln_scaled_KhTr = .false.
  call EOS_init(fx%PF, st%EOS, fx%US)
  call tracer_registry_init(fx%PF, st%Reg)
  if (present(hbd)) then ; if (hbd) then
    allocate(st%diabatic) ; allocate(st%KPP)
    st%diabatic%KPP_CSp => st%KPP
  endif ; endif
  call tracer_hor_diff_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%EOS, st%diabatic, st%CS)
  if (present(flux_diags)) then ; if (flux_diags) then
    p_dfx => st%dfx ; p_dfy => st%dfy ; p_dfx2 => st%dfx2 ; p_dfy2 => st%dfy2
    call register_tracer(st%t1, st%Reg, fx%PF, fx%G%HI, fx%GV, name='T1', df_x=p_dfx, df_y=p_dfy, &
                         df_2d_x=p_dfx2, df_2d_y=p_dfy2)
  else
    call register_tracer(st%t1, st%Reg, fx%PF, fx%G%HI, fx%GV, name='T1')
  endif ; else
    call register_tracer(st%t1, st%Reg, fx%PF, fx%G%HI, fx%GV, name='T1')
  endif
  if (ntr > 1) call register_tracer(st%t2, st%Reg, fx%PF, fx%G%HI, fx%GV, name='T2')
  call set_thickness(fx, st, 0.0)
end subroutine begin_case

!> Release everything that begin_case set up
subroutine end_case(fx, st)
  type(test_fixture_type), intent(inout) :: fx  !< The model setup
  type(hd_state),          intent(inout) :: st  !< The state

  call tracer_hor_diff_end(st%CS)
  call tracer_registry_end(st%Reg)
  if (associated(st%KPP)) deallocate(st%KPP)
  if (associated(st%diabatic)) deallocate(st%diabatic)
  call test_fixture_end(fx)
  deallocate(st%t1, st%t2, st%h, st%dfx, st%dfy, st%dfx2, st%dfy2)
  if (allocated(st%T)) deallocate(st%T, st%S)
  if (allocated(st%MEKE%Kh)) deallocate(st%MEKE%Kh)
  call end_varmix(st)
end subroutine end_case

!> Release the arrays of the variable mixing, if there are any
subroutine end_varmix(st)
  type(hd_state), intent(inout) :: st  !< The state

  if (allocated(st%VarMix%L2u)) deallocate(st%VarMix%L2u, st%VarMix%SN_u, st%VarMix%L2v, st%VarMix%SN_v)
  if (allocated(st%VarMix%Res_fn_h)) deallocate(st%VarMix%Res_fn_h)
  if (allocated(st%VarMix%Rd_dx_h)) deallocate(st%VarMix%Rd_dx_h)
  if (allocated(st%VarMix%khtr_struct)) deallocate(st%VarMix%khtr_struct)
  if (allocated(st%VarMix%ebt_struct)) deallocate(st%VarMix%ebt_struct)
end subroutine end_varmix

!> Set the thicknesses, which are zero on the land beyond the walls to the north and south, to values that vary
!! around the domain by the fraction amp_h of 200 m
subroutine set_thickness(fx, st, amp_h)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(hd_state),          intent(inout) :: st  !< The state
  real,                    intent(in)    :: amp_h !< The fractional variation of the thickness [nondim]
  integer :: i, j, k, iw

  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    iw = fx%G%isc + modulo(i - fx%G%isc, st%ni)
    if ((j >= fx%G%jsc) .and. (j <= fx%G%jec)) then
      st%h(i,j,k) = (h0_m * fx%GV%m_to_H) * (1.0 + amp_h*sin(2.0*pi*real(iw - fx%G%isc)/real(st%ni) + real(j + k)))
    else
      st%h(i,j,k) = 0.0
    endif
  enddo ; enddo ; enddo
end subroutine set_thickness

!> Fill a tracer with the profile that is selected, and the periodic halos in x and the nearest values in y.
!! The profiles are 1 for a uniform tracer, 2 for the cosine mode in x, 3 for the cell-centered cosine mode of
!! the domain with walls in y, which both have a mean of base and amplitude amp, and 4 for a smooth profile that
!! varies in both directions and with depth.
subroutine set_tracer(fx, st, tr, profile)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(hd_state),          intent(in)    :: st  !< The state
  real,                    intent(inout) :: tr(fx%G%isd:,fx%G%jsd:,:) !< The tracer [conc]
  integer,                 intent(in)    :: profile !< The profile to set
  integer :: i, j, k, iw, jc

  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    iw = modulo(i - fx%G%isc, st%ni) ; jc = min(max(j - fx%G%jsc, 0), st%nj - 1)
    select case (profile)
      case (1) ; tr(i,j,k) = base
      case (2) ; tr(i,j,k) = base + amp*cos(2.0*pi*(real(iw) + 0.5)/real(st%ni))
      case (3) ; tr(i,j,k) = base + amp*cos(pi*(real(jc) + 0.5)/real(st%nj))
      case default
        tr(i,j,k) = 1.0 + 0.5*sin(2.0*pi*(real(iw) + 0.5)/real(st%ni)) * cos(pi*(real(jc) + 0.5)/real(st%nj)) + &
                    0.1*real(k) + 0.2*cos(4.0*pi*(real(iw) + 0.5)/real(st%ni)) * sin(2.0*pi*real(jc)/real(st%nj))
    end select
  enddo ; enddo ; enddo
end subroutine set_tracer

!> The content of a tracer in the computational domain, the sum of the concentration times the volume of each cell
!! in all the layers [conc H L2 ~> conc m3 or conc kg]
real function content(fx, st, tr)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  type(hd_state),          intent(in) :: st  !< The state
  real,                    intent(in) :: tr(fx%G%isd:,fx%G%jsd:,:) !< The tracer [conc]
  integer :: i, j, k

  content = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    content = content + (fx%G%areaT(i,j) * st%h(i,j,k)) * tr(i,j,k)
  enddo ; enddo ; enddo
end function content

!> The variance-like measure of a tracer, the sum of the volume of each cell times the square of the concentration
!! [conc2 H L2 ~> conc2 m3 or conc2 kg]
real function square_content(fx, st, tr)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  type(hd_state),          intent(in) :: st  !< The state
  real,                    intent(in) :: tr(fx%G%isd:,fx%G%jsd:,:) !< The tracer [conc]
  integer :: i, j, k

  square_content = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    square_content = square_content + (fx%G%areaT(i,j) * st%h(i,j,k)) * tr(i,j,k)**2
  enddo ; enddo ; enddo
end function square_content

!> The largest difference between two tracers in the computational domain, in all layers or in layer k
real function max_diff(fx, a, b, k)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  real,                    intent(in) :: a(fx%G%isd:,fx%G%jsd:,:) !< One tracer [conc]
  real,                    intent(in) :: b(fx%G%isd:,fx%G%jsd:,:) !< The other tracer [conc]
  integer,       optional, intent(in) :: k  !< If present, the only layer that is compared
  integer :: i, j, kk, k1, k2

  k1 = 1 ; k2 = fx%GV%ke
  if (present(k)) then ; k1 = k ; k2 = k ; endif
  max_diff = 0.0
  do kk=k1,k2 ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    max_diff = max(max_diff, abs(a(i,j,kk) - b(i,j,kk)))
  enddo ; enddo ; enddo
end function max_diff

!> The largest difference between a tracer and the cosine mode, which has decayed to the factor f of its amplitude,
!! in all layers or in layer k
real function mode_error(fx, st, tr, profile, f, k)
  type(test_fixture_type), intent(in) :: fx  !< The model setup
  type(hd_state),          intent(in) :: st  !< The state
  real,                    intent(in) :: tr(fx%G%isd:,fx%G%jsd:,:) !< The tracer [conc]
  integer,                 intent(in) :: profile !< The profile of the mode, 2 or 3
  real,                    intent(in) :: f   !< The factor by which the amplitude of the mode has changed [nondim]
  integer,       optional, intent(in) :: k   !< If present, the only layer that is compared
  real, allocatable :: t0(:,:,:) ! The original mode [conc]

  allocate(t0(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke))
  call set_tracer(fx, st, t0, profile)
  t0(:,:,:) = base + f*(t0(:,:,:) - base)
  mode_error = max_diff(fx, tr, t0, k)
  deallocate(t0)
end function mode_error

!> The factor of the diffusivity in layer k for a vertical structure s(:) that is the same at all points.  The
!! coefficients of the neutral and boundary diffusion are at the interfaces: the surface has the full diffusivity,
!! and interface K below it has the structure of layer K-1, raised to smin if it is present (as with
!! FULL_DEPTH_KHTR_MIN).  Both schemes take the mean of the coefficients of the interfaces above and below a layer.
real function layer_factor(s, k, smin)
  real,           intent(in) :: s(:) !< The vertical structure of each layer [nondim]
  integer,        intent(in) :: k    !< The layer
  real, optional, intent(in) :: smin !< The minimum of the structure at the interfaces below the surface [nondim]
  real :: top, bot ! The factors at the interfaces above and below the layer [nondim]

  top = 1.0 ; if (k > 1) top = s(k-1)
  bot = s(k)
  if (present(smin)) then
    if (k > 1) top = max(top, smin)
    bot = max(bot, smin)
  endif
  layer_factor = 0.5*(top + bot)
end function layer_factor

!> Use the branch of tracer_hordiff for variable mixing, with none of its fields, which gives the constant diffusivity
!! KHTR when the Eady term, MEKE, the resolution function and the passivity are off.  tracer_hordiff only sets the flag
!! that selects the vertical structure of the diffusivity in that branch (#7), and the neutral diffusion, the boundary
!! diffusion and the diagnostics read it, so without this the cases that use them read an undefined flag, and crash
!! if it happens to be true, as VarMix%khtr_struct is not allocated.
subroutine avoid_undefined_struct_flag(st)
  type(hd_state), intent(inout) :: st  !< The state

  st%VarMix%use_variable_mixing = .true. ; st%VarMix%Resoln_scaled_KhTr = .false.
end subroutine avoid_undefined_struct_flag

!> The factor by which the diffusion multiplies the cosine mode in x, in one explicit step with the diffusion number
!! r, which is 1 - r (2 - 2 cos(2 pi / ni))
real function factor_x(st, r)
  type(hd_state), intent(in) :: st !< The state
  real,           intent(in) :: r  !< The diffusion number Kh dt / dx**2 [nondim]

  factor_x = 1.0 - r * (2.0 - 2.0*cos(2.0*pi/real(st%ni)))
end function factor_x

!> The factor by which the diffusion multiplies the cosine mode in y that has no flux through the walls, in one
!! explicit step with the diffusion number r, which is 1 - r (2 - 2 cos(pi / nj))
real function factor_y(st, r)
  type(hd_state), intent(in) :: st !< The state
  real,           intent(in) :: r  !< The diffusion number Kh dt / dx**2 [nondim]

  factor_y = 1.0 - r * (2.0 - 2.0*cos(pi/real(st%nj)))
end function factor_y

!> Diffuse the tracers in the state
subroutine diffuse(fx, st)
  type(test_fixture_type), intent(inout) :: fx  !< The model setup
  type(hd_state),          intent(inout) :: st  !< The state

  call tracer_hordiff(st%h, st%dt, st%MEKE, st%VarMix, st%visc, fx%G, fx%GV, fx%US, st%CS, st%Reg, st%tv)
end subroutine diffuse

!> The diffusion number of a diffusivity in m2 s-1
real function r_of(st, Kh)
  type(hd_state), intent(in) :: st !< The state
  real,           intent(in) :: Kh !< The diffusivity [m2 s-1]

  r_of = (Kh * dt_s) / st%dx_m**2
end function r_of

!> Allocate the variable mixing arrays of the state and set them to a diffusivity from the Eady growth rate that is
!! 1e5 m2 s-1 times the Eady coefficient at the zonal faces and twice that at the meridional faces, a resolution
!! function of 0.5 and the ratio of the deformation radius to the grid spacing rd_dx.
subroutine set_varmix(fx, st, rd_dx, resoln, struct, struct_k, ebt_k)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(hd_state),          intent(inout) :: st  !< The state
  real,                    intent(in)    :: rd_dx !< The ratio of the deformation radius to the grid spacing [nondim]
  logical,                 intent(in)    :: resoln !< If true, scale the diffusivity with the resolution function
  real,          optional, intent(in)    :: struct !< If present, the vertical structure function of the
                                                !! diffusivity, which is uniform with this value [nondim]
  real,          optional, intent(in)    :: struct_k(:) !< If present, the vertical structure function of the
                                                !! diffusivity in each layer, the same at all points [nondim]
  real,          optional, intent(in)    :: ebt_k(:) !< If present with struct_k, the equivalent barotropic
                                                !! structure in each layer, which is otherwise struct_k [nondim]
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB, k

  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  IsdB = fx%G%IsdB ; IedB = fx%G%IedB ; JsdB = fx%G%JsdB ; JedB = fx%G%JedB
  call end_varmix(st)
  st%VarMix%use_variable_mixing = .true. ; st%VarMix%Resoln_scaled_KhTr = resoln
  allocate(st%VarMix%L2u(IsdB:IedB,jsd:jed), source=1.0e10*fx%US%m_to_L**2)
  allocate(st%VarMix%SN_u(IsdB:IedB,jsd:jed), source=1.0e-5*fx%US%T_to_s)
  allocate(st%VarMix%L2v(isd:ied,JsdB:JedB), source=2.0e10*fx%US%m_to_L**2)
  allocate(st%VarMix%SN_v(isd:ied,JsdB:JedB), source=1.0e-5*fx%US%T_to_s)
  allocate(st%VarMix%Res_fn_h(isd:ied,jsd:jed), source=0.5)
  allocate(st%VarMix%Rd_dx_h(isd:ied,jsd:jed), source=rd_dx)
  if (present(struct)) then
    allocate(st%VarMix%khtr_struct(isd:ied,jsd:jed,fx%GV%ke), source=struct)
    allocate(st%VarMix%ebt_struct(isd:ied,jsd:jed,fx%GV%ke), source=struct)
  elseif (present(struct_k)) then
    allocate(st%VarMix%khtr_struct(isd:ied,jsd:jed,fx%GV%ke), st%VarMix%ebt_struct(isd:ied,jsd:jed,fx%GV%ke))
    do k=1,fx%GV%ke
      st%VarMix%khtr_struct(:,:,k) = struct_k(k) ; st%VarMix%ebt_struct(:,:,k) = struct_k(k)
      if (present(ebt_k)) st%VarMix%ebt_struct(:,:,k) = ebt_k(k)
    enddo
  endif
end subroutine set_varmix

! ----------------------------------------------------------------------------------------------------------------
!  Tests
! ----------------------------------------------------------------------------------------------------------------

!> With no diffusivity the tracers do not change, the first initialization of the module stays, and ending it
!! deallocates the control structure.
subroutine test_off(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  type(tracer_hor_diff_CS), pointer :: CS2 ! A second pointer to the control structure
  real, allocatable :: t0(:,:,:) ! The tracer before the diffusion [conc]

  call begin_case(fx, st, [character(len=40) :: 'KHTR = 0.0'], 2)
  call check(error, associated(st%CS), .true., more="the control structure is allocated")
  CS2 => st%CS
  call tracer_hor_diff_init(fx%Time, fx%G, fx%GV, fx%US, fx%PF, fx%diag, st%EOS, st%diabatic, st%CS)
  call check(error, associated(st%CS, CS2), .true., more="a second init keeps the control structure")
  call set_thickness(fx, st, 0.1)
  call set_tracer(fx, st, st%t1, 4)
  allocate(t0, source=st%t1)
  call diffuse(fx, st)
  call check_real(error, max_diff(fx, st%t1, t0), 0.0, thr=0.0, more="no diffusivity leaves the tracer as it was")
  call end_case(fx, st)
  call check(error, associated(st%CS), .false., more="ending the module deallocates the control structure")
end subroutine test_off

!> A uniform tracer is exactly unchanged, because the differences between cells are zero, and the diffusion of a
!! tracer with variations conserves the content, the sum of the volume times the concentration, as the flux between
!! two cells is the same for both.  It also lowers the sum of the volume times the squared concentration, since
!! the diffusion smooths the tracer, by the amount of the sum of the squared differences times the face
!! coefficients, which is positive.
subroutine test_conservation(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, allocatable :: t0(:,:,:) ! The tracer before the diffusion [conc]
  real :: c0, q0 ! The content and the square content before the diffusion [various]

  call begin_case(fx, st, ([character(len=40) :: 'KHTR = '//real_str(0.15*(1.0e10/dt_s))]), 2)
  call set_thickness(fx, st, 0.3)
  call set_tracer(fx, st, st%t1, 1)
  call set_tracer(fx, st, st%t2, 4)
  allocate(t0, source=st%t2)
  c0 = content(fx, st, st%t2) ; q0 = square_content(fx, st, st%t2)
  call diffuse(fx, st)
  call check_real(error, maxval(abs(st%t1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:) - base)), 0.0, thr=0.0, &
                  more="a uniform tracer is unchanged by diffusion")
  call check_real(error, content(fx, st, st%t2), c0, thr=1.0e-12, rel=.true., more="content is conserved")
  call check(error, max_diff(fx, st%t2, t0) > 1.0e-3, .true., more="a tracer with variations is changed")
  call check(error, square_content(fx, st, st%t2) < q0, .true., more="the diffusion lowers the variance")
  ! Concentrations that are smaller than the underflow concentration are set to zero, those that are not are kept.
  st%Reg%Tr(1)%conc_underflow = 1.0e-8
  st%t1(:,:,1:2) = 1.0e-9 ; st%t1(:,:,3:5) = 5.0e-8
  call diffuse(fx, st)
  call check_real(error, maxval(abs(st%t1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,1:2))), 0.0, thr=0.0, &
                  more="small concentrations are set to zero")
  call check_real(error, minval(st%t1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,3:5)), 5.0e-8, thr=1.0e-20, &
                  more="larger concentrations are kept")
  call end_case(fx, st)
end subroutine test_conservation

!> A cosine mode of the tracer in x, and a cosine mode in y that has no flux through the walls, are multiplied by
!! 1 - r (4 sin(k dx / 2)**2) in one step, with the diffusion number r of the diffusivity, and the mode in the
!! other direction does not affect that of the first.  The mode in x is the first tracer and that in y is the second.
subroutine test_decay(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, parameter :: Kh = 2.0e5 ! The diffusivity [m2 s-1]
  real :: r ! The diffusion number [nondim]

  call begin_case(fx, st, ([character(len=40) :: 'KHTR = '//real_str(Kh)]), 2)
  r = r_of(st, Kh)
  call set_thickness(fx, st, 0.0)
  call set_tracer(fx, st, st%t1, 2) ; call set_tracer(fx, st, st%t2, 3)
  call diffuse(fx, st)
  call check_real(error, mode_error(fx, st, st%t1, 2, factor_x(st, r)), 0.0, thr=1.0e-12, &
                  more="the zonal mode decays at the rate of the explicit step")
  call check_real(error, mode_error(fx, st, st%t2, 3, factor_y(st, r)), 0.0, thr=1.0e-12, &
                  more="the meridional mode decays at the rate of the explicit step")
  call end_case(fx, st)
end subroutine test_decay

!> The flux through the walls is zero, because the land beyond them has no thickness, even if the tracer on the
!! land is very different, so the mode in y that has no flux through the walls is the same as it would be with
!! tracer values on the land that copy those of the ocean.
subroutine test_land(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, parameter :: Kh = 2.0e5 ! The diffusivity [m2 s-1]
  integer :: j

  call begin_case(fx, st, ([character(len=40) :: 'KHTR = '//real_str(Kh)]), 2)
  call set_tracer(fx, st, st%t2, 3)
  do j=fx%G%jsd,fx%G%jsc-1 ; st%t2(:,j,:) = 1.0e3 ; enddo
  do j=fx%G%jec+1,fx%G%jed ; st%t2(:,j,:) = -1.0e3 ; enddo
  call diffuse(fx, st)
  call check_real(error, mode_error(fx, st, st%t2, 3, factor_y(st, r_of(st, Kh))), 0.0, thr=1.0e-12, &
                  more="land beyond the walls does not exchange tracer with the ocean")
  call end_case(fx, st)
end subroutine test_land

!> The number of iterations that the diffusion takes, each with a fraction of the diffusivity, follows the diffusive
!! CFL number 2 (khdt_x(I-1) + khdt_x(I) + khdt_y(J-1) + khdt_y(J)) / area = 8 r for the diffusivity here, which
!! gives ceil(8 r) iterations, and the step is the product of the factors of the iterations.  When the diffusivity
!! is limited to a CFL number of C by MAX_TR_DIFFUSION_CFL, face coefficients are limited to C / 8 times the area of
!! the cell, which is a diffusion number of C / 8, and the iterations are the next integer above C if it is checked.
subroutine test_cfl(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, parameter :: Kh = 1.2e5 ! The diffusivity [m2 s-1], which is a diffusion number of 0.036
  real :: r ! The diffusion number [nondim]

  ! A diffusion number of 0.4 gives a CFL number of 3.2, so 4 iterations of a diffusion number of 0.1
  call begin_case(fx, st, ([character(len=60) :: 'KHTR = '//real_str(0.4*(1.0e10/dt_s)), &
                           'CHECK_DIFFUSIVE_CFL = True']), 2)
  call set_tracer(fx, st, st%t1, 2) ; call set_tracer(fx, st, st%t2, 3)
  call diffuse(fx, st)
  call check_real(error, mode_error(fx, st, st%t1, 2, factor_x(st, 0.1)**4), 0.0, thr=1.0e-12, &
                  more="a CFL number of 3.2 takes 4 iterations in x")
  call check_real(error, mode_error(fx, st, st%t2, 3, factor_y(st, 0.1)**4), 0.0, thr=1.0e-12, &
                  more="a CFL number of 3.2 takes 4 iterations in y")
  call end_case(fx, st)

  ! Without a check, the diffusivity is unlimited and there is a single step
  call begin_case(fx, st, ([character(len=60) :: 'KHTR = '//real_str(0.4*(1.0e10/dt_s))]), 1)
  call set_tracer(fx, st, st%t1, 2)
  call diffuse(fx, st)
  call check_real(error, mode_error(fx, st, st%t1, 2, factor_x(st, 0.4)), 0.0, thr=1.0e-12, &
                  more="with no check there is a single step")
  call end_case(fx, st)

  ! A limit of a CFL number of 0.5 limits the diffusion number to 0.0625 and takes one iteration
  call begin_case(fx, st, ([character(len=60) :: 'KHTR = '//real_str(0.4*(1.0e10/dt_s)), &
                           'MAX_TR_DIFFUSION_CFL = 0.5']), 2)
  call set_tracer(fx, st, st%t1, 2) ; call set_tracer(fx, st, st%t2, 3)
  call diffuse(fx, st)
  call check_real(error, mode_error(fx, st, st%t1, 2, factor_x(st, 0.0625)), 0.0, thr=1.0e-12, &
                  more="a limit of CFL 0.5 limits the zonal diffusion number to 0.0625")
  call check_real(error, mode_error(fx, st, st%t2, 3, factor_y(st, 0.0625)), 0.0, thr=1.0e-12, &
                  more="a limit of CFL 0.5 limits the meridional diffusion number to 0.0625")
  call end_case(fx, st)

  ! A limit of a CFL number of 1.5 limits the diffusion number to 0.1875 and takes 2 iterations
  call begin_case(fx, st, ([character(len=60) :: 'KHTR = '//real_str(0.4*(1.0e10/dt_s)), &
                           'MAX_TR_DIFFUSION_CFL = 1.5', 'CHECK_DIFFUSIVE_CFL = True']), 2)
  call set_tracer(fx, st, st%t1, 2) ; call set_tracer(fx, st, st%t2, 3)
  call diffuse(fx, st)
  r = 0.1875 / 2.0
  call check_real(error, mode_error(fx, st, st%t1, 2, factor_x(st, r)**2), 0.0, thr=1.0e-12, &
                  more="a limit of CFL 1.5 takes 2 iterations in x")
  call check_real(error, mode_error(fx, st, st%t2, 3, factor_y(st, r)**2), 0.0, thr=1.0e-12, &
                  more="a limit of CFL 1.5 takes 2 iterations in y")
  call end_case(fx, st)

  ! A limit that is above the diffusion that is asked for changes nothing
  call begin_case(fx, st, ([character(len=60) :: 'KHTR = '//real_str(Kh), 'MAX_TR_DIFFUSION_CFL = 1.5']), 1)
  call set_tracer(fx, st, st%t1, 2)
  call diffuse(fx, st)
  call check_real(error, mode_error(fx, st, st%t1, 2, factor_x(st, 0.5*r_of(st, Kh))**2), 0.0, thr=1.0e-12, &
                  more="a limit that is not reached does not limit the diffusion, but sets 2 iterations")
  call end_case(fx, st)
end subroutine test_cfl

!> The diffusivities from the variable mixing at the faces are the sum of the background, the Eady growth rate based
!! (KHTR_SLOPE_CFF times the length scale squared times the stratification and slope), and the MEKE terms, limited
!! at the top by KHTR_MAX, scaled by the resolution function, limited at the bottom by KHTR_MIN, and then scaled by
!! the passivity, which is the larger of the minimum and the coefficient times the ratio of the deformation radius to
!! the grid spacing, and limited again.  The length scale squared times the growth rate is 1e5 m2 s-1 at zonal faces
!! and 2e5 m2 s-1 at meridional faces, the MEKE term is 0.5 * sqrt(4e4 * 4e4) = 2e4 m2 s-1, and the resolution
!! function is 0.5.  Each scenario gives the diffusivities that these formulas give, which the decay of a mode in x
!! and a mode in y show.
subroutine test_varmix(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  character(len=40) :: lines(n_scen,4) ! The parameters of the scenarios
  logical :: meke(n_scen), resoln(n_scen) ! True if the scenario uses MEKE or the resolution function
  real :: rd_dx(n_scen) ! The ratio of the deformation radius to the grid spacing [nondim]
  real :: Khu(n_scen), Khv(n_scen) ! The expected diffusivities at the zonal and meridional faces [m2 s-1]
  integer :: n

  lines(:,:) = 'KHTR_PASSIVITY_MIN = 0.5'
  meke(:) = .false. ; resoln(:) = .false. ; rd_dx(:) = 0.4
  ! 1: the background 1e5 and the Eady term 1e5 at u and 2e5 at v
  lines(1,1) = 'KHTR = 1.0e5' ; lines(1,2) = 'KHTR_SLOPE_CFF = 1.0' ; Khu(1) = 2.0e5 ; Khv(1) = 3.0e5
  ! 2: with MEKE, which adds 2e4
  lines(2,1) = 'KHTR = 1.0e5' ; lines(2,2) = 'KHTR_SLOPE_CFF = 1.0' ; meke(2) = .true. ; Khu(2) = 2.2e5 ; Khv(2) = 3.2e5
  ! 3: limited by a maximum of 2.5e5, which only affects v
  lines(3,1) = 'KHTR = 1.0e5' ; lines(3,2) = 'KHTR_SLOPE_CFF = 1.0' ; lines(3,3) = 'KHTR_MAX = 2.5e5'
  Khu(3) = 2.0e5 ; Khv(3) = 2.5e5
  ! 4: scaled by the resolution function of 0.5
  lines(4,1) = 'KHTR = 2.0e5' ; resoln(4) = .true. ; Khu(4) = 1.0e5 ; Khv(4) = 1.0e5
  ! 5: raised to a minimum of 3e5
  lines(5,1) = 'KHTR = 1.0e5' ; lines(5,3) = 'KHTR_MIN = 3.0e5' ; Khu(5) = 3.0e5 ; Khv(5) = 3.0e5
  ! 6: scaled by the passivity, which is the larger of 0.5 and 2 * 0.4
  lines(6,1) = 'KHTR = 1.0e5' ; lines(6,3) = 'KHTR_PASSIVITY_COEFF = 2.0' ; Khu(6) = 8.0e4 ; Khv(6) = 8.0e4
  ! 7: limited at 7e4 before the passivity and again after it, which gives 5.6e4
  lines(7,1) = 'KHTR = 1.0e5' ; lines(7,3) = 'KHTR_PASSIVITY_COEFF = 2.0' ; lines(7,4) = 'KHTR_MAX = 7.0e4'
  Khu(7) = 5.6e4 ; Khv(7) = 5.6e4
  ! 8: scaled by the passivity, which is the minimum of 0.5 as 2 * 0.1 is smaller
  lines(8,1) = 'KHTR = 1.0e5' ; lines(8,3) = 'KHTR_PASSIVITY_COEFF = 2.0' ; rd_dx(8) = 0.1
  Khu(8) = 5.0e4 ; Khv(8) = 5.0e4
  ! 9: only the Eady term
  lines(9,1) = 'KHTR = 0.0' ; lines(9,2) = 'KHTR_SLOPE_CFF = 1.0' ; Khu(9) = 1.0e5 ; Khv(9) = 2.0e5
  ! 10: the Eady term is raised at u to a minimum of 2.5e5
  lines(10,1) = 'KHTR = 1.0e5' ; lines(10,2) = 'KHTR_SLOPE_CFF = 1.0' ; lines(10,3) = 'KHTR_MIN = 2.5e5'
  Khu(10) = 2.5e5 ; Khv(10) = 3.0e5

  do n=1,n_scen
    call begin_case(fx, st, lines(n,:), 2)
    call set_varmix(fx, st, rd_dx(n), resoln(n))
    if (meke(n)) then
      allocate(st%MEKE%Kh(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=4.0e4*fx%US%m_to_L**2*fx%US%T_to_s)
      st%MEKE%KhTr_fac = 0.5
    endif
    call set_tracer(fx, st, st%t1, 2) ; call set_tracer(fx, st, st%t2, 3)
    call diffuse(fx, st)
    call check_real(error, mode_error(fx, st, st%t1, 2, factor_x(st, r_of(st, Khu(n)))), 0.0, thr=1.0e-12, &
                    more="zonal diffusivity of scenario "//char(48 + n/10)//char(48 + modulo(n,10)))
    call check_real(error, mode_error(fx, st, st%t2, 3, factor_y(st, r_of(st, Khv(n)))), 0.0, thr=1.0e-12, &
                    more="meridional diffusivity of scenario "//char(48 + n/10)//char(48 + modulo(n,10)))
    call end_case(fx, st)
  enddo
end subroutine test_varmix

!> Change the face widths, the distances between tracer points and the cell areas of the shared grid, which the caller
!! has saved, by factors that vary from place to place by the fraction amp, consistently with the periodicity in x.
!! The faces of the walls keep their width of zero.
subroutine vary_metrics(fx, st, amp)
  type(test_fixture_type), intent(inout) :: fx  !< The model setup
  type(hd_state),          intent(in)    :: st  !< The state
  real,                    intent(in)    :: amp !< The fractional variation of the metrics [nondim]
  integer :: i, j, iw

  do j=fx%G%jsd,fx%G%jed ; do I=fx%G%IsdB,fx%G%IedB
    iw = modulo(I - fx%G%isc, st%ni)
    fx%G%dy_Cu(I,j) = fx%G%dy_Cu(I,j) * (1.0 + amp*sin(0.8*real(iw) + 0.3*real(j)))
    fx%G%IdxCu(I,j) = fx%G%IdxCu(I,j) / (1.0 + 0.7*amp*cos(1.2*real(iw) + 0.7*real(j)))
  enddo ; enddo
  do J=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    iw = modulo(i - fx%G%isc, st%ni)
    fx%G%dx_Cv(i,J) = fx%G%dx_Cv(i,J) * (1.0 + 0.8*amp*cos(0.6*real(iw) + 0.9*real(J)))
    fx%G%IdyCv(i,J) = fx%G%IdyCv(i,J) / (1.0 + 0.5*amp*sin(1.5*real(iw) - 0.4*real(J)))
  enddo ; enddo
  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    iw = modulo(i - fx%G%isc, st%ni)
    fx%G%areaT(i,j) = fx%G%areaT(i,j) * (1.0 + amp*sin(1.4*real(iw) + 0.8*real(j)))
    fx%G%IareaT(i,j) = 0.0 ; if (fx%G%areaT(i,j) > 0.0) fx%G%IareaT(i,j) = 1.0 / fx%G%areaT(i,j)
  enddo ; enddo
end subroutine vary_metrics

!> The errors of a single step of the diffusion along layers with prescribed values of khdt at the faces: the largest
!! difference between the diagnosed fluxes and Coef (T_L - T_R) / dt, where Coef = khdt 2 h_L h_R / (h_L + h_R), and
!! between the change of the tracer and the convergence of those fluxes times dt over the volume of the cell, each
!! relative to the largest expected value.
subroutine step_errors(fx, st, t0, khdt_x, khdt_y, err_flux, err_step)
  type(test_fixture_type), intent(in)  :: fx  !< The model setup
  type(hd_state),          intent(in)  :: st  !< The state after the step, with the diagnosed fluxes
  real,                    intent(in)  :: t0(fx%G%isd:,fx%G%jsd:,:) !< The first tracer before the step [conc]
  real,                    intent(in)  :: khdt_x(fx%G%IsdB:,fx%G%jsd:) !< The expected zonal khdt [L2 ~> m2]
  real,                    intent(in)  :: khdt_y(fx%G%isd:,fx%G%JsdB:) !< The expected meridional khdt [L2 ~> m2]
  real,                    intent(out) :: err_flux !< The relative error of the fluxes [nondim]
  real,                    intent(out) :: err_step !< The relative error of the change of the tracer [nondim]
  real, allocatable :: fx_e(:,:,:), fy_e(:,:,:) ! The expected fluxes [conc H L2 T-1 ~> conc m3 s-1 or conc kg s-1]
  real :: dmax, emax, smax ! The largest differences and expected values [various]
  integer :: i, j, k

  allocate(fx_e(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(fy_e(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,fx%GV%ke), source=0.0)
  dmax = 0.0 ; emax = 0.0
  do k=1,fx%GV%ke
    do j=fx%G%jsc,fx%G%jec ; do I=fx%G%isc-1,fx%G%iec
      fx_e(I,j,k) = ((khdt_x(I,j) * (2.0*st%h(i,j,k)*st%h(i+1,j,k) / (st%h(i,j,k) + st%h(i+1,j,k)))) * &
                     (t0(i,j,k) - t0(i+1,j,k))) / st%dt
      dmax = max(dmax, abs(st%dfx(I,j,k) - fx_e(I,j,k))) ; emax = max(emax, abs(fx_e(I,j,k)))
    enddo ; enddo
    do J=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      if (khdt_y(i,J) > 0.0) fy_e(i,J,k) = ((khdt_y(i,J) * (2.0*st%h(i,j,k)*st%h(i,j+1,k) / &
                                             (st%h(i,j,k) + st%h(i,j+1,k)))) * (t0(i,j,k) - t0(i,j+1,k))) / st%dt
      dmax = max(dmax, abs(st%dfy(i,J,k) - fy_e(i,J,k))) ; emax = max(emax, abs(fy_e(i,J,k)))
    enddo ; enddo
  enddo
  err_flux = dmax / emax
  dmax = 0.0 ; smax = 0.0
  do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    emax = (st%dt * ((fx_e(I-1,j,k) - fx_e(I,j,k)) + (fy_e(i,J-1,k) - fy_e(i,J,k)))) / (fx%G%areaT(i,j) * st%h(i,j,k))
    dmax = max(dmax, abs((st%t1(i,j,k) - t0(i,j,k)) - emax)) ; smax = max(smax, abs(emax))
  enddo ; enddo ; enddo
  err_step = dmax / smax
  deallocate(fx_e, fy_e)
end subroutine step_errors

!> The diffusivity at a face from the variable mixing, as described for test_varmix, from the values of the fields
!! in the cells on either side of it [m2 s-1]
real function face_kh(Kh0, slope, meke_a, meke_b, res_a, res_b, rd_a, rd_b, Khmin, Khmax, pcoeff, pmin)
  real, intent(in) :: Kh0    !< The background diffusivity, KHTR [m2 s-1]
  real, intent(in) :: slope  !< KHTR_SLOPE_CFF times the length scale squared times the growth rate [m2 s-1]
  real, intent(in) :: meke_a !< The MEKE diffusivity times KhTr_fac on one side [m2 s-1]
  real, intent(in) :: meke_b !< The MEKE diffusivity times KhTr_fac on the other side [m2 s-1]
  real, intent(in) :: res_a  !< The resolution function on one side [nondim]
  real, intent(in) :: res_b  !< The resolution function on the other side [nondim]
  real, intent(in) :: rd_a   !< The deformation radius over the grid spacing on one side [nondim]
  real, intent(in) :: rd_b   !< The deformation radius over the grid spacing on the other side [nondim]
  real, intent(in) :: Khmin  !< KHTR_MIN [m2 s-1]
  real, intent(in) :: Khmax  !< KHTR_MAX [m2 s-1]
  real, intent(in) :: pcoeff !< KHTR_PASSIVITY_COEFF [nondim]
  real, intent(in) :: pmin   !< KHTR_PASSIVITY_MIN [nondim]

  face_kh = min(Kh0 + slope + sqrt(meke_a*meke_b), Khmax)
  face_kh = max(face_kh * (0.5*(res_a + res_b)), Khmin)
  face_kh = max(min(face_kh * max(pmin, pcoeff*(0.5*(rd_a + rd_b))), Khmax), Khmin)
end function face_kh

!> The diffusivities at the faces from the variable mixing, with a background diffusivity, the Eady term, MEKE, the
!! resolution function, the passivity, KHTR_MIN and KHTR_MAX, from fields that differ from cell to cell, so that the
!! values on both sides of a face are needed, and with limits that are reached at some faces before the passivity
!! and at others after it.  The face widths, the distances between tracer points, the cell areas and the thicknesses
!! vary too, and MAX_TR_DIFFUSION_CFL limits khdt to 0.125 C times the smaller area of the two cells at some faces.
!! The diagnosed fluxes of the single step are compared with Coef (T_L - T_R) / dt for the diffusivities from an
!! independent calculation, and the change of the tracer with the convergence of these fluxes over the cell volume.
subroutine test_face_diffusivities(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  type(shared_grid_copy) :: grid_copy ! The grid before its metrics are changed
  real, parameter :: Kh0 = 5.0e4, Khmin = 3.0e4, Khmax = 1.6e5 ! KHTR, KHTR_MIN and KHTR_MAX [m2 s-1]
  real, parameter :: cff = 0.8, fac = 0.7 ! KHTR_SLOPE_CFF and the MEKE factor KhTr_fac [nondim]
  real, parameter :: pcoeff = 2.0, pmin = 0.5 ! KHTR_PASSIVITY_COEFF and KHTR_PASSIVITY_MIN [nondim]
  real, parameter :: cfl_max = 0.5 ! MAX_TR_DIFFUSION_CFL [nondim]
  real, allocatable :: khdt_x(:,:), khdt_y(:,:) ! The expected khdt at the faces [L2 ~> m2]
  real, allocatable :: meke(:,:) ! The MEKE diffusivity times KhTr_fac [m2 s-1]
  real, allocatable :: t0(:,:,:) ! The tracer before the diffusion [conc]
  real :: Kh, Kh_nolim ! The expected diffusivity at a face, and the one with no limits [m2 s-1]
  real :: kmax ! The CFL limit of khdt at a face [L2 ~> m2]
  real :: err_flux, err_step ! The relative errors of the fluxes and of the change of the tracer [nondim]
  real :: to_L2T ! The conversion of a diffusivity from m2 s-1 to [L2 T-1 ~> m2 s-1]
  integer :: n_lim(4) ! The numbers of faces where the CFL limit, the limits before the passivity, KHTR_MAX after it,
                      ! and KHTR_MIN after it, are reached
  integer :: i, j, iw, jc, isd, ied, jsd, jed

  call begin_case(fx, st, ([character(len=60) :: 'KHTR = '//real_str(Kh0), 'KHTR_SLOPE_CFF = '//real_str(cff), &
                           'KHTR_MIN = '//real_str(Khmin), 'KHTR_MAX = '//real_str(Khmax), &
                           'KHTR_PASSIVITY_COEFF = '//real_str(pcoeff), 'KHTR_PASSIVITY_MIN = '//real_str(pmin), &
                           'MAX_TR_DIFFUSION_CFL = '//real_str(cfl_max)]), 1, flux_diags=.true.)
  isd = fx%G%isd ; ied = fx%G%ied ; jsd = fx%G%jsd ; jed = fx%G%jed
  call save_shared_grid(fx, grid_copy)
  call vary_metrics(fx, st, 0.3)
  call set_varmix(fx, st, 0.4, .true.)
  to_L2T = fx%US%m_to_L**2 * fx%US%T_to_s
  allocate(meke(isd:ied,jsd:jed))
  do j=jsd,jed ; do i=isd,ied
    iw = modulo(i - fx%G%isc, st%ni) ; jc = j - fx%G%jsc
    meke(i,j) = fac * 4.0e4 * (1.0 + 0.6*sin(1.3*real(iw) + 0.6*real(jc)))
    st%VarMix%Res_fn_h(i,j) = 0.6 + 0.35*cos(0.9*real(iw) + 0.5*real(jc))
    st%VarMix%Rd_dx_h(i,j) = 0.35 + 0.3*sin(1.1*real(iw) - 0.7*real(jc))
  enddo ; enddo
  allocate(st%MEKE%Kh(isd:ied,jsd:jed))
  st%MEKE%Kh(:,:) = (meke(:,:) / fac) * to_L2T ; st%MEKE%KhTr_fac = fac
  do j=jsd,jed ; do I=fx%G%IsdB,fx%G%IedB
    iw = modulo(I - fx%G%isc, st%ni) ; jc = j - fx%G%jsc
    st%VarMix%L2u(I,j) = 1.0e10*(1.0 + 0.4*sin(0.7*real(iw) + 0.4*real(jc))) * fx%US%m_to_L**2
    st%VarMix%SN_u(I,j) = 1.0e-5*(1.0 + 0.3*cos(1.3*real(iw) - 0.5*real(jc))) * fx%US%T_to_s
  enddo ; enddo
  do J=fx%G%JsdB,fx%G%JedB ; do i=isd,ied
    iw = modulo(i - fx%G%isc, st%ni) ; jc = J - fx%G%jsc
    st%VarMix%L2v(i,J) = 1.0e10*(1.0 + 0.4*cos(0.5*real(iw) - 0.8*real(jc))) * fx%US%m_to_L**2
    st%VarMix%SN_v(i,J) = 1.0e-5*(1.0 + 0.3*sin(1.7*real(iw) + 0.2*real(jc))) * fx%US%T_to_s
  enddo ; enddo

  ! The independent calculation of the diffusivities and of khdt
  allocate(khdt_x(fx%G%IsdB:fx%G%IedB,jsd:jed), source=0.0)
  allocate(khdt_y(isd:ied,fx%G%JsdB:fx%G%JedB), source=0.0)
  n_lim(:) = 0
  do j=fx%G%jsc,fx%G%jec ; do I=fx%G%isc-1,fx%G%iec
    Kh = face_kh(Kh0, cff*(st%VarMix%L2u(I,j)*st%VarMix%SN_u(I,j)) / to_L2T, meke(i,j), meke(i+1,j), &
                 st%VarMix%Res_fn_h(i,j), st%VarMix%Res_fn_h(i+1,j), st%VarMix%Rd_dx_h(i,j), st%VarMix%Rd_dx_h(i+1,j), &
                 Khmin, Khmax, pcoeff, pmin)
    kmax = 0.125 * cfl_max * min(fx%G%areaT(i,j), fx%G%areaT(i+1,j))
    call count_limits(cff*(st%VarMix%L2u(I,j)*st%VarMix%SN_u(I,j)) / to_L2T, meke(i,j), meke(i+1,j), &
                      st%VarMix%Res_fn_h(i,j), st%VarMix%Res_fn_h(i+1,j), st%VarMix%Rd_dx_h(i,j), &
                      st%VarMix%Rd_dx_h(i+1,j), kmax / (st%dt * to_L2T * (fx%G%dy_Cu(I,j) * fx%G%IdxCu(I,j))))
    khdt_x(I,j) = st%dt * ((Kh * to_L2T) * (fx%G%dy_Cu(I,j) * fx%G%IdxCu(I,j)))
    if (khdt_x(I,j) > kmax) then ; khdt_x(I,j) = kmax ; n_lim(1) = n_lim(1) + 1 ; endif
  enddo ; enddo
  do J=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
    Kh = face_kh(Kh0, cff*(st%VarMix%L2v(i,J)*st%VarMix%SN_v(i,J)) / to_L2T, meke(i,j), meke(i,j+1), &
                 st%VarMix%Res_fn_h(i,j), st%VarMix%Res_fn_h(i,j+1), st%VarMix%Rd_dx_h(i,j), st%VarMix%Rd_dx_h(i,j+1), &
                 Khmin, Khmax, pcoeff, pmin)
    kmax = 0.125 * cfl_max * min(fx%G%areaT(i,j), fx%G%areaT(i,j+1))
    call count_limits(cff*(st%VarMix%L2v(i,J)*st%VarMix%SN_v(i,J)) / to_L2T, meke(i,j), meke(i,j+1), &
                      st%VarMix%Res_fn_h(i,j), st%VarMix%Res_fn_h(i,j+1), st%VarMix%Rd_dx_h(i,j), &
                      st%VarMix%Rd_dx_h(i,j+1), kmax / (st%dt * to_L2T * (fx%G%dx_Cv(i,J) * fx%G%IdyCv(i,J))))
    khdt_y(i,J) = st%dt * ((Kh * to_L2T) * (fx%G%dx_Cv(i,J) * fx%G%IdyCv(i,J)))
    if (khdt_y(i,J) > kmax) then ; khdt_y(i,J) = kmax ; n_lim(1) = n_lim(1) + 1 ; endif
  enddo ; enddo
  call check(error, all(n_lim(:) > 0), .true., more="the CFL limit, the limits before the passivity, KHTR_MAX "// &
             "after it and KHTR_MIN after it are each reached at some faces, the limits after the passivity "// &
             "where the CFL limit would not hide them")
  call check(error, n_lim(1) < (st%ni + 1) * st%nj + st%ni * (st%nj + 1), .true., &
             more="the CFL limit is not reached at some faces")

  call set_thickness(fx, st, 0.3)
  call set_tracer(fx, st, st%t1, 4)
  allocate(t0, source=st%t1)
  call diffuse(fx, st)
  call step_errors(fx, st, t0, khdt_x, khdt_y, err_flux, err_step)
  call check_real(error, err_flux, 0.0, thr=1.0e-12, &
                  more="the fluxes at the faces are those of the diffusivities from the variable mixing")
  call check_real(error, err_step, 0.0, thr=1.0e-12, &
                  more="the change of the tracer is the convergence of the fluxes over the volume of the cell")
  deallocate(khdt_x, khdt_y, meke, t0)
  call restore_shared_grid(fx, grid_copy)
  call end_case(fx, st)

contains

  !> Count the faces where the limits are reached, from the terms of the diffusivity at a face
  subroutine count_limits(slope, meke_a, meke_b, res_a, res_b, rd_a, rd_b, kh_cfl)
    real, intent(in) :: slope  !< The Eady term [m2 s-1]
    real, intent(in) :: meke_a !< The MEKE term on one side [m2 s-1]
    real, intent(in) :: meke_b !< The MEKE term on the other side [m2 s-1]
    real, intent(in) :: res_a  !< The resolution function on one side [nondim]
    real, intent(in) :: res_b  !< The resolution function on the other side [nondim]
    real, intent(in) :: rd_a   !< Rd/dx on one side [nondim]
    real, intent(in) :: rd_b   !< Rd/dx on the other side [nondim]
    real, intent(in) :: kh_cfl !< The diffusivity at which the CFL limit is reached at this face [m2 s-1]
    real :: k1 ! The diffusivity before the passivity [m2 s-1]
    real :: k2 ! The diffusivity after the passivity, before the limits are applied again [m2 s-1]

    Kh_nolim = Kh0 + slope + sqrt(meke_a*meke_b)
    k1 = Kh_nolim * (0.5*(res_a + res_b))
    if ((Kh_nolim > Khmax) .or. (k1 < Khmin)) n_lim(2) = n_lim(2) + 1
    k1 = max(min(Kh_nolim, Khmax) * (0.5*(res_a + res_b)), Khmin)
    k2 = k1 * max(pmin, pcoeff*(0.5*(rd_a + rd_b)))
    if ((k2 > Khmax) .and. (k2 < kh_cfl)) n_lim(3) = n_lim(3) + 1
    if (k2 < Khmin) n_lim(4) = n_lim(4) + 1
  end subroutine count_limits
end subroutine test_face_diffusivities

!> The diffusive fluxes that are diagnosed give the change of the content of each cell, A h dT = dt (the flux
!! convergence), for several iterations and for thicknesses that vary, and the vertically integrated fluxes are the
!! sums of the fluxes in the layers.
subroutine test_fluxes(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, allocatable :: t0(:,:,:) ! The tracer before the diffusion [conc]
  real :: err_c, err_s, scale, conv ! The errors of the budgets, a scale for them and the flux convergence
  integer :: i, j, k, itt

  do itt=1,2
    call begin_case(fx, st, ([character(len=60) :: 'KHTR = '//real_str(0.2*(1.0e10/dt_s)), &
                             'CHECK_DIFFUSIVE_CFL = '//merge('True ', 'False', itt == 2)]), 1, flux_diags=.true.)
    call set_thickness(fx, st, 0.3)
    call set_tracer(fx, st, st%t1, 4)
    allocate(t0, source=st%t1)
    call diffuse(fx, st)
    err_c = 0.0 ; err_s = 0.0 ; scale = maxval(abs(st%dfx)) * st%dt
    do k=1,fx%GV%ke ; do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      conv = (st%dfx(i-1,j,k) - st%dfx(i,j,k)) + (st%dfy(i,j-1,k) - st%dfy(i,j,k))
      err_c = max(err_c, abs((fx%G%areaT(i,j) * st%h(i,j,k)) * (st%t1(i,j,k) - t0(i,j,k)) - conv*st%dt))
    enddo ; enddo ; enddo
    do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc-1,fx%G%iec
      err_s = max(err_s, abs(st%dfx2(i,j) - sum(st%dfx(i,j,:))))
    enddo ; enddo
    do j=fx%G%jsc-1,fx%G%jec ; do i=fx%G%isc,fx%G%iec
      err_s = max(err_s, abs(st%dfy2(i,j) - sum(st%dfy(i,j,:))))
    enddo ; enddo
    call check(error, scale > 0.0, .true., more="the diffusive fluxes are not zero")
    call check_real(error, err_c / scale, 0.0, thr=1.0e-11, more="the flux convergence gives the change of content")
    call check_real(error, err_s / (scale / st%dt), 0.0, thr=1.0e-12, more="the vertical sums of the fluxes")
    ! The flux through the closed faces at the walls is zero
    call check_real(error, maxval(abs(st%dfy(fx%G%isc:fx%G%iec,fx%G%jsc-1,:))) + &
                    maxval(abs(st%dfy(fx%G%isc:fx%G%iec,fx%G%jec,:))), 0.0, thr=0.0, &
                    more="no flux through the walls")
    deallocate(t0)
    call end_case(fx, st)
  enddo
end subroutine test_fluxes

!> With the diffusivities times the time step prescribed, as an offline run does, the tracers diffuse as they do
!! with the diffusivity that gives the same diffusivities times the time step, which is a diffusion number times the
!! area of a cell, different in x and in y, and the parameters of the diffusivity are not used.  KHTR must be positive
!! for tracer_hordiff to use them at all (#357).
subroutine test_offline(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, allocatable :: khdt_x(:,:), khdt_y(:,:) ! The diffusivities times the time step and the face width
                                                ! over the distance between tracer points [L2 ~> m2]
  real, parameter :: r_x = 0.08, r_y = 0.05 ! The diffusion numbers in x and in y [nondim]

  call begin_case(fx, st, [character(len=40) :: 'KHTR = 1.0'], 2)
  allocate(khdt_x(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=r_x*fx%G%areaT(fx%G%isc,fx%G%jsc))
  allocate(khdt_y(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=r_y*fx%G%areaT(fx%G%isc,fx%G%jsc))
  call set_tracer(fx, st, st%t1, 2) ; call set_tracer(fx, st, st%t2, 3)
  call tracer_hordiff(st%h, st%dt, st%MEKE, st%VarMix, st%visc, fx%G, fx%GV, fx%US, st%CS, st%Reg, st%tv, &
                      do_online_flag=.false., read_khdt_x=khdt_x, read_khdt_y=khdt_y)
  call check_real(error, mode_error(fx, st, st%t1, 2, factor_x(st, r_x)), 0.0, thr=1.0e-12, &
                  more="prescribed zonal diffusivities give the zonal decay")
  call check_real(error, mode_error(fx, st, st%t2, 3, factor_y(st, r_y)), 0.0, thr=1.0e-12, &
                  more="prescribed meridional diffusivities give the meridional decay")
  call end_case(fx, st)
end subroutine test_offline

!> Debugging checksums do not change the results.
subroutine test_debug(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, allocatable :: t0(:,:,:) ! The tracer without debugging [conc]

  call begin_case(fx, st, [character(len=40) :: 'KHTR = 1.0e5'], 1)
  call set_thickness(fx, st, 0.2) ; call set_tracer(fx, st, st%t1, 4)
  call diffuse(fx, st)
  allocate(t0, source=st%t1)
  call end_case(fx, st)
  call begin_case(fx, st, [character(len=40) :: 'KHTR = 1.0e5', 'DEBUG = True'], 1)
  call set_thickness(fx, st, 0.2) ; call set_tracer(fx, st, st%t1, 4)
  call diffuse(fx, st)
  call check_real(error, max_diff(fx, st%t1, t0), 0.0, thr=0.0, more="debugging does not change the tracer")
  call end_case(fx, st)
end subroutine test_debug

!> Set up a mixed layer, a buffer layer and three interior layers with a linear equation of state and densities that
!! vary in x, in the shared vertical grid, which is restored by restore_layers.
subroutine set_layers(fx, st, nkml_old, nkrho_old, Rlay_old, same_rho)
  type(test_fixture_type), intent(inout) :: fx  !< The model setup
  type(hd_state), target,  intent(inout) :: st  !< The state
  integer,                 intent(out)   :: nkml_old !< The number of mixed layers before this call
  integer,                 intent(out)   :: nkrho_old !< The number of layers with variable densities before
  real,                    intent(out)   :: Rlay_old(5) !< The coordinate densities before [R ~> kg m-3]
  logical,       optional, intent(in)    :: same_rho !< If present and true, the mixed and buffer layers have
                                                !! densities of 1025.3 and 1025.9 kg m-3 in every column
  integer :: i, j, k, iw, jc
  real :: rho ! The density [kg m-3]
  logical :: same ! True if the densities are the same in every column

  same = .false. ; if (present(same_rho)) same = same_rho
  nkml_old = fx%GV%nkml ; nkrho_old = fx%GV%nk_rho_varies ; Rlay_old(:) = fx%GV%Rlay(:)
  fx%GV%nkml = 1 ; fx%GV%nk_rho_varies = 2
  fx%GV%Rlay(:) = [1025.0, 1026.0, 1026.5, 1027.2, 1028.0] * fx%US%kg_m3_to_R
  allocate(st%T(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(st%S(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=35.0*fx%US%ppt_to_S)
  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    iw = modulo(i - fx%G%isc, st%ni) ; jc = min(max(j - fx%G%jsc, 0), st%nj - 1)
    ! The mixed layer is lighter than the layers below it, by an amount that varies in x and y, and the layers
    ! below it have the densities that are given for the interior.
    rho = 1025.5 + 1.5*sin(2.0*pi*real(iw)/real(st%ni) + 0.3) + 0.7*cos(pi*(real(jc) + 0.5)/real(st%nj))
    if (k == 2) rho = 1026.0 + 0.2*cos(2.0*pi*real(iw)/real(st%ni)) + 0.3*sin(2.0*pi*real(jc)/real(st%nj))
    if (k > 2) rho = fx%GV%Rlay(k) * fx%US%R_to_kg_m3
    if (same .and. (k == 1)) rho = 1025.3
    if (same .and. (k == 2)) rho = 1025.9
    ! The linear equation of state is rho = 1000 - 0.2 T + 0.8 S, with S = 35 ppt, so T = (1028 - rho) / 0.2.
    st%T(i,j,k) = ((1028.0 - rho) / 0.2) * fx%US%degC_to_C
  enddo ; enddo ; enddo
  st%tv%T => st%T ; st%tv%S => st%S ; st%tv%eqn_of_state => st%EOS ; st%tv%P_Ref = 0.0
end subroutine set_layers

!> Restore the layers of the shared vertical grid
subroutine restore_layers(fx, st, nkml_old, nkrho_old, Rlay_old)
  type(test_fixture_type), intent(inout) :: fx  !< The model setup
  type(hd_state),          intent(inout) :: st  !< The state
  integer,                 intent(in)    :: nkml_old !< The number of mixed layers before
  integer,                 intent(in)    :: nkrho_old !< The number of layers with variable densities before
  real,                    intent(in)    :: Rlay_old(5) !< The coordinate densities before [R ~> kg m-3]

  fx%GV%nkml = nkml_old ; fx%GV%nk_rho_varies = nkrho_old ; fx%GV%Rlay(:) = Rlay_old(:)
  nullify(st%tv%T, st%tv%S, st%tv%eqn_of_state)
end subroutine restore_layers

!> Epipycnal diffusion between the mixed layers and the layers below conserves the content of each tracer over all
!! the layers, a tracer that is uniform stays uniform, there are no new extrema, and a tracer with variations
!! is changed, and its variance is lowered, as the diffusion is a flux of tracer between pairs of layers
!! down their gradients.
subroutine test_epipycnal(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, allocatable :: t0(:,:,:) ! The tracer before the diffusion [conc]
  real, allocatable :: tu(:,:,:) ! A uniform tracer [conc]
  real :: Rlay_old(5) ! The coordinate densities before the test [R ~> kg m-3]
  real :: c0, q0 ! The content and square content before the diffusion [various]
  integer :: nkml_old, nkrho_old ! The numbers of layers before the test

  call begin_case(fx, st, ([character(len=60) :: 'KHTR = '//real_str(0.1*(1.0e10/dt_s)), &
                           'DIFFUSE_ML_TO_INTERIOR = True', 'EQN_OF_STATE = "LINEAR"', 'RHO_T0_S0 = 1000.', &
                           'DRHO_DT = -0.2', 'DRHO_DS = 0.8']), 2, flux_diags=.true.)
  call set_layers(fx, st, nkml_old, nkrho_old, Rlay_old)
  call set_thickness(fx, st, 0.1)
  call set_tracer(fx, st, st%t1, 1)
  call set_tracer(fx, st, st%t2, 4)
  st%Reg%Tr(1)%conc_underflow = 1.0e-30 ; st%Reg%Tr(2)%conc_underflow = 1.0e-30
  allocate(t0, source=st%t2) ; allocate(tu, source=st%t1)
  c0 = content(fx, st, st%t2) ; q0 = square_content(fx, st, st%t2)
  call diffuse(fx, st)
  call check_real(error, max_diff(fx, st%t1, tu), 0.0, thr=1.0e-13, more="a uniform tracer stays uniform")
  call check_real(error, content(fx, st, st%t2), c0, thr=1.0e-12, rel=.true., more="content is conserved")
  ! The scale of a flux is the content of a cell, base * A * h0, per time step.
  call check_real(error, maxval(abs(st%dfx2)) * st%dt, 0.0, more="the first tracer, which is uniform, has no flux", &
                  thr=1.0e-12 * (base * (fx%G%areaT(fx%G%isc,fx%G%jsc) * (h0_m*fx%GV%m_to_H))))
  call check(error, max_diff(fx, st%t2, t0) > 1.0e-4, .true., more="a tracer with variations is changed")
  call check(error, square_content(fx, st, st%t2) < q0, .true., more="the diffusion lowers the variance")
  call check(error, minval(st%t2(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) >= &
             minval(t0(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) - 1.0e-12, .true., more="no new minimum")
  call check(error, maxval(st%t2(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) <= &
             maxval(t0(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) + 1.0e-12, .true., more="no new maximum")
  call restore_layers(fx, st, nkml_old, nkrho_old, Rlay_old)
  call end_case(fx, st)
end subroutine test_epipycnal

!> Set a stratification that is the same at all points for the neutral diffusion, with a linear equation of state, so
!! that the neutral surfaces are the layers, and point the thermodynamic state at it.
subroutine set_flat_stratification(fx, st)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(hd_state), target,  intent(inout) :: st  !< The state
  integer :: i, j, k

  allocate(st%T(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=0.0)
  allocate(st%S(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed,fx%GV%ke), source=35.0*fx%US%ppt_to_S)
  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    st%T(i,j,k) = (20.0 - 3.0*real(k)) * fx%US%degC_to_C
  enddo ; enddo ; enddo
  st%tv%T => st%T ; st%tv%S => st%S ; st%tv%eqn_of_state => st%EOS ; st%tv%P_Ref = 0.0
end subroutine set_flat_stratification

!> Neutral diffusion with a stratification that is the same at all points has neutral surfaces that are the layers, so
!! it diffuses a tracer along layers.  A uniform tracer is unchanged, content is conserved, and a mode that is the same
!! in all of the layers decays by the factor that the diffusion along layers gives, in a single iteration.  With
!! KHTR_USE_EBT_STRUCT, which the neutral diffusion module reads itself, the coefficient of each layer is the mean of
!! those of the interfaces above and below it (layer_factor), for a structure that decreases with depth, both from
!! the full depth branch with KHTR_MIN raising the deepest interface, and from the branch of the equivalent barotropic
!! structure, which KHTR_MIN = 1 with FULL_DEPTH_KHTR_MIN = False selects.  KHTR_MIN = 0 would leave the choice between
!! these branches to an undefined flag (#355).
subroutine test_neutral(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, parameter :: Kh = 1.5e5 ! The diffusivity [m2 s-1]
  real, parameter :: s(5) = [0.8, 0.5, 0.2, 0.004, 0.002] ! The vertical structure of the diffusivity [nondim]
  real, allocatable :: tu(:,:,:) ! A uniform tracer [conc]
  real :: c0 ! The content before the diffusion [conc H L2 ~> conc m3 or conc kg]
  integer :: k, n, nk_chk
  character(len=40) :: opt(3) ! Parameters of the variants
  character(len=60) :: label(6) ! Labels of the variants
  real, allocatable, target :: psurf(:,:) ! The pressure at the sea surface [R L2 T-2 ~> Pa]
  real :: Kh_n, f_exp ! The diffusivity [m2 s-1] and the expected factor for the mode of a variant [nondim]
  real :: smin ! The minimum structure from KHTR_MIN at full depth [nondim]

  label = [character(len=60) :: 'plain', 'with the full depth structure', 'with the EBT structure', &
                                'iterated, surfaces recalculated', 'iterated, surfaces kept', &
                                'iterated, surfaces recalculated with a surface pressure']
  smin = 1.0e3 / Kh
  do n=1,6
    Kh_n = Kh ; if (n > 3) Kh_n = 0.4*(1.0e10/dt_s)
    opt(:) = 'KHTR_PASSIVITY_MIN = 0.5'
    if (n == 2) then
      opt(1) = 'KHTR_MIN = 1.0e3' ; opt(2) = 'FULL_DEPTH_KHTR_MIN = True' ; opt(3) = 'KHTR_USE_EBT_STRUCT = True'
    elseif (n == 3) then
      opt(1) = 'KHTR_MIN = 1.0' ; opt(2) = 'FULL_DEPTH_KHTR_MIN = False' ; opt(3) = 'KHTR_USE_EBT_STRUCT = True'
    elseif (n >= 4) then
      opt(1) = 'CHECK_DIFFUSIVE_CFL = True'
      opt(2) = 'RECALC_NEUTRAL_SURF = '//merge('True ', 'False', (n == 4) .or. (n == 6))
    endif
    call begin_case(fx, st, ([character(len=60) :: 'KHTR = '//real_str(Kh_n), 'USE_NEUTRAL_DIFFUSION = True', &
                             'EQN_OF_STATE = "LINEAR"', 'RHO_T0_S0 = 1000.', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8', &
                             opt(1), opt(2), opt(3)]), 2)
    call set_flat_stratification(fx, st)
    if (n == 6) then
      allocate(psurf(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
      st%tv%p_surf => psurf
    endif
    if ((n == 2) .or. (n == 3)) then
      call set_varmix(fx, st, 0.4, .false., struct_k=s)
    else
      call avoid_undefined_struct_flag(st)
    endif
    call set_thickness(fx, st, 0.0)
    call set_tracer(fx, st, st%t1, 2) ; call set_tracer(fx, st, st%t2, 1)
    allocate(tu, source=st%t2)
    c0 = content(fx, st, st%t1)
    call diffuse(fx, st)
    call check_real(error, max_diff(fx, st%t2, tu), 0.0, thr=1.0e-13, more="a uniform tracer stays uniform, "//label(n))
    call check_real(error, content(fx, st, st%t1), c0, thr=1.0e-12, rel=.true., more="content is conserved, "//label(n))
    if ((n == 2) .or. (n == 3)) then
      ! The coefficient of the last layer is that of the interface above it, not the mean of those above and below it
      ! (#354, which test_MOM_tracer_hor_diff_ndiff_bottom checks), so only the others are checked.
      nk_chk = fx%GV%ke - 1
      do k=1,nk_chk
        if (n == 2) then
          f_exp = factor_x(st, r_of(st, Kh) * layer_factor(s, k, smin))
        else
          f_exp = factor_x(st, r_of(st, Kh) * layer_factor(s, k))
        endif
        call check_real(error, mode_error(fx, st, st%t1, 2, f_exp, k), 0.0, thr=1.0e-10, &
                        more="a zonal mode decays with the mean coefficient of the interfaces of layer "// &
                             char(48+k)//", "//label(n))
      enddo
    else
      ! A diffusion number of 0.4 has a CFL number of 3.2, and so 4 iterations with a diffusion number of 0.1.
      f_exp = factor_x(st, r_of(st, Kh)) ; if (n >= 4) f_exp = factor_x(st, 0.1)**4
      call check_real(error, mode_error(fx, st, st%t1, 2, f_exp), 0.0, thr=1.0e-10, &
                      more="a zonal mode decays as it does with diffusion along layers, "//label(n))
    endif
    deallocate(tu)
    nullify(st%tv%T, st%tv%S, st%tv%eqn_of_state, st%tv%p_surf)
    if (allocated(psurf)) deallocate(psurf)
    call end_case(fx, st)
  enddo
end subroutine test_neutral

!> The options of the epipycnal diffusion, the form of the expressions (answer date), the limit bug, the mixed layer
!! scale factor of zero, the iterations of a strong diffusion and the check of the diffusive CFL, all conserve content
!! and make no new extrema.
subroutine test_epipycnal_options(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, allocatable :: t0(:,:,:) ! The tracer before the diffusion [conc]
  real :: Rlay_old(5) ! The coordinate densities before the test [R ~> kg m-3]
  real :: c0 ! The content before the diffusion [conc H L2 ~> conc m3 or conc kg]
  integer :: nkml_old, nkrho_old ! The numbers of layers before the test
  integer :: n
  character(len=40) :: opt(2) ! The parameters of the option
  character(len=3) :: tag ! The number of the option

  do n=1,6
    opt(:) = 'CHECK_DIFFUSIVE_CFL = False'
    select case (n)
      case (1) ; opt(1) = 'HOR_DIFF_ANSWER_DATE = 20240330' ; opt(2) = 'HOR_DIFF_LIMIT_BUG = False'
      case (2) ; opt(1) = 'HOR_DIFF_ANSWER_DATE = 20240330' ; opt(2) = 'HOR_DIFF_LIMIT_BUG = True'
      case (3) ; opt(1) = 'HOR_DIFF_ANSWER_DATE = 20250101'
      case (4) ; opt(1) = 'ML_KHTR_SCALE = 0.0'
      case (5) ; opt(1) = 'ML_KHTR_SCALE = 0.4' ; opt(2) = 'CHECK_DIFFUSIVE_CFL = True'
      case default ; opt(1) = 'MAX_TR_DIFFUSION_CFL = 0.4' ; opt(2) = 'CHECK_DIFFUSIVE_CFL = True'
    end select
    write(tag, '(i0)') n
    call begin_case(fx, st, ([character(len=60) :: 'KHTR = '//real_str(0.3*(1.0e10/dt_s)), &
                             'DIFFUSE_ML_TO_INTERIOR = True', 'EQN_OF_STATE = "LINEAR"', 'RHO_T0_S0 = 1000.', &
                             'DRHO_DT = -0.2', 'DRHO_DS = 0.8', opt(1), opt(2)]), 1)
    call set_layers(fx, st, nkml_old, nkrho_old, Rlay_old)
    call set_thickness(fx, st, 0.1)
    call set_tracer(fx, st, st%t1, 4)
    allocate(t0, source=st%t1)
    c0 = content(fx, st, st%t1)
    call diffuse(fx, st)
    call check_real(error, content(fx, st, st%t1), c0, thr=1.0e-12, rel=.true., &
                    more="content is conserved, option "//tag)
    call check(error, max_diff(fx, st%t1, t0) > 1.0e-4, .true., more="the tracer is changed, option "//tag)
    call check(error, minval(st%t1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) >= &
               minval(t0(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) - 1.0e-12, .true., more="no new minimum, option "//tag)
    call check(error, maxval(st%t1(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) <= &
               maxval(t0(fx%G%isc:fx%G%iec,fx%G%jsc:fx%G%jec,:)) + 1.0e-12, .true., more="no new maximum, option "//tag)
    deallocate(t0)
    call restore_layers(fx, st, nkml_old, nkrho_old, Rlay_old)
    call end_case(fx, st)
  enddo
end subroutine test_epipycnal_options

!> With the same densities in every column, each mixed and buffer layer is paired in the epipycnal diffusion with
!! itself in the neighboring columns, with all of its thickness, and the interior layers of equal densities have no
!! pairing, as the diffusion along layers mixes them.  The flux of a pairing of layers of thickness h is then
!! khdt h (T_L - T_R) in each iteration, the explicit step of the diffusion along the layer.  With n iterations, a
!! diffusion number r and the factor f(r) by which one step multiplies a mode, the mixed layer, which is also
!! diffused along the layer with ML_KHTR_SCALE times the diffusivity, decays by (f(ML_KHTR_SCALE r / n) f(r / n))**n,
!! the buffer layer, which is not diffused along the layer, by f(r / n)**n, and the interior layers by f(r / n)**n
!! from the diffusion along layers.  The cases are a single iteration, four iterations from the check of the CFL
!! number, and a mixed layer that is not diffused along the layer, with the older form of the expressions.
subroutine test_epipycnal_same_density(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real :: Rlay_old(5) ! The coordinate densities before the test [R ~> kg m-3]
  real :: r, s ! The diffusion number and ML_KHTR_SCALE [nondim]
  real :: fx_k, fy_k ! The expected factors of the decay of the modes in x and in y in a layer [nondim]
  integer :: nkml_old, nkrho_old ! The numbers of layers before the test
  integer :: n, k, nitt
  character(len=60) :: opt(2) ! The parameters of the case
  character(len=1) :: tag ! The number of the case

  do n=1,3
    select case (n)
      case (1) ; r = 0.1 ; s = 0.5 ; nitt = 1 ; opt(1) = 'ML_KHTR_SCALE = 0.5' ; opt(2) = 'CHECK_DIFFUSIVE_CFL = False'
      case (2) ; r = 0.4 ; s = 0.25 ; nitt = 4 ; opt(1) = 'ML_KHTR_SCALE = 0.25' ; opt(2) = 'CHECK_DIFFUSIVE_CFL = True'
      case default ; r = 0.1 ; s = 0.0 ; nitt = 1 ; opt(1) = 'ML_KHTR_SCALE = 0.0'
        opt(2) = 'HOR_DIFF_ANSWER_DATE = 20240330'
    end select
    write(tag, '(i1)') n
    call begin_case(fx, st, ([character(len=60) :: 'KHTR = '//real_str(r*(1.0e10/dt_s)), &
                             'DIFFUSE_ML_TO_INTERIOR = True', 'EQN_OF_STATE = "LINEAR"', 'RHO_T0_S0 = 1000.', &
                             'DRHO_DT = -0.2', 'DRHO_DS = 0.8', opt(1), opt(2)]), 2)
    call set_layers(fx, st, nkml_old, nkrho_old, Rlay_old, same_rho=.true.)
    call set_thickness(fx, st, 0.0)
    call set_tracer(fx, st, st%t1, 2) ; call set_tracer(fx, st, st%t2, 3)
    call diffuse(fx, st)
    do k=1,fx%GV%ke
      fx_k = factor_x(st, r/real(nitt))**nitt ; fy_k = factor_y(st, r/real(nitt))**nitt
      if (k == 1) then
        fx_k = fx_k * factor_x(st, s*r/real(nitt))**nitt ; fy_k = fy_k * factor_y(st, s*r/real(nitt))**nitt
      endif
      call check_real(error, mode_error(fx, st, st%t1, 2, fx_k, k), 0.0, thr=1.0e-12, &
                      more="the zonal mode of layer "//char(48+k)//" with the same densities in all columns, "// &
                           "case "//tag)
      call check_real(error, mode_error(fx, st, st%t2, 3, fy_k, k), 0.0, thr=1.0e-12, &
                      more="the meridional mode of layer "//char(48+k)//" with the same densities in all columns, "// &
                           "case "//tag)
    enddo
    call restore_layers(fx, st, nkml_old, nkrho_old, Rlay_old)
    call end_case(fx, st)
  enddo
end subroutine test_epipycnal_same_density

!> Close the last two columns of the domain in x with land, which has no thickness, so that there are as many ocean
!! columns in x as there are rows between the walls in y.
subroutine set_land_columns(fx, st)
  type(test_fixture_type), intent(inout) :: fx  !< The model setup
  type(hd_state),          intent(in)    :: st  !< The state
  integer :: i, j

  do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    if (modulo(i - fx%G%isc, st%ni) >= st%nj) fx%G%mask2dT(i,j) = 0.0
  enddo ; enddo
  do J=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
    if (modulo(i - fx%G%isc, st%ni) >= st%nj) fx%G%mask2dCv(i,J) = 0.0
  enddo ; enddo
  do j=fx%G%jsd,fx%G%jed ; do I=fx%G%IsdB,fx%G%IedB
    if ((modulo(I - fx%G%isc, st%ni) >= st%nj) .or. (modulo(I + 1 - fx%G%isc, st%ni) >= st%nj)) &
      fx%G%mask2dCu(I,j) = 0.0
  enddo ; enddo
end subroutine set_land_columns

!> Set a section of 6 ocean columns with uneven layer thicknesses and mixed and buffer layer densities that vary along
!! the section, in x between the land columns if along_x is true or in y between the walls otherwise, and are the
!! same across it, and tracers that vary along the section and with depth, with the second tracer 11 minus the first.
!! If swap is true, the states of the mixed layer and the buffer layer are exchanged.
subroutine set_section(fx, st, along_x, swap, flat_interior)
  type(test_fixture_type), intent(in)    :: fx  !< The model setup
  type(hd_state),          intent(inout) :: st  !< The state
  logical,                 intent(in)    :: along_x !< If true, the section is along x, otherwise along y
  logical,                 intent(in)    :: swap !< If true, exchange the mixed and buffer layers
  logical,                 intent(in)    :: flat_interior !< If true, the tracer in the interior layers is uniform
                                                !! along the section
  real :: rho ! The density [kg m-3]
  real :: p   ! The position along the section [nondim]
  integer :: i, j, k, kk, iw, jc
  logical :: ocean

  do k=1,fx%GV%ke ; do j=fx%G%jsd,fx%G%jed ; do i=fx%G%isd,fx%G%ied
    iw = modulo(i - fx%G%isc, st%ni) ; jc = j - fx%G%jsc
    ocean = (iw < st%nj) .and. (jc >= 0) .and. (jc < st%nj)
    p = real(jc) ; if (along_x) p = real(iw)
    kk = k ; if (swap .and. (k <= 2)) kk = 3 - k
    rho = fx%GV%Rlay(kk) * fx%US%R_to_kg_m3
    if (kk == 1) rho = 1026.0 + 0.9*sin(1.1*p + 0.3)
    if (kk == 2) rho = 1026.3 + 0.5*cos(0.8*p)
    st%T(i,j,k) = ((1028.0 - rho) / 0.2) * fx%US%degC_to_C
    if (ocean) then
      st%h(i,j,k) = (h0_m * fx%GV%m_to_H) * (1.0 + 0.5*sin(1.7*p + 0.9*real(kk)))
      st%t1(i,j,k) = 1.0 + 0.5*sin(0.9*p + 1.3*real(kk)) + 0.2*real(kk)
      if (flat_interior .and. (kk > 2)) st%t1(i,j,k) = 1.0 + 0.2*real(kk)
    else
      st%h(i,j,k) = 0.0 ; st%t1(i,j,k) = 0.0
    endif
    st%t2(i,j,k) = 11.0 - st%t1(i,j,k)
  enddo ; enddo ; enddo
end subroutine set_section

!> Run the epipycnal diffusion of a section along x or y, with the parameters given, and return its results.
subroutine run_section(fx, st, lines, along_x, swap, res, flat_interior)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(hd_state), target,  intent(inout) :: st   !< The state
  character(len=*),        intent(in)    :: lines(:) !< Lines of MOM_input text in addition to those of the scheme
  logical,                 intent(in)    :: along_x !< If true, the section is along x, otherwise along y
  logical,                 intent(in)    :: swap !< If true, exchange the mixed and buffer layers
  type(section_result),    intent(out)   :: res  !< The results
  logical,       optional, intent(in)    :: flat_interior !< If present and true, the tracer in the interior layers
                                                !! is uniform along the section
  type(shared_grid_copy) :: grid_copy ! The grid before the land columns are set
  real, allocatable :: t0(:,:,:) ! The first tracer before the diffusion [conc]
  real :: Rlay_old(5) ! The coordinate densities before the test [R ~> kg m-3]
  real :: dcont, conv, cmax ! The change of the content of a column, the convergence of the fluxes times the time
                            ! step, and the largest content of a column [conc H L2 ~> conc m3 or conc kg]
  real :: c0 ! The total content before the diffusion [conc H L2 ~> conc m3 or conc kg]
  integer :: nkml_old, nkrho_old ! The numbers of layers before the test
  integer :: i, j, k, p, is, js
  logical :: flat

  call begin_case(fx, st, ([character(len=60) :: 'DIFFUSE_ML_TO_INTERIOR = True', 'EQN_OF_STATE = "LINEAR"', &
                           'RHO_T0_S0 = 1000.', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8', lines]), 2, flux_diags=.true.)
  is = fx%G%isc ; js = fx%G%jsc
  call save_shared_grid(fx, grid_copy)
  call set_land_columns(fx, st)
  call set_layers(fx, st, nkml_old, nkrho_old, Rlay_old)
  flat = .false. ; if (present(flat_interior)) flat = flat_interior
  call set_section(fx, st, along_x, swap, flat)
  st%Reg%Tr(1)%conc_underflow = 1.0e-30 ; st%Reg%Tr(2)%conc_underflow = 1.0e-30
  allocate(t0, source=st%t1)
  c0 = content(fx, st, st%t1)
  call diffuse(fx, st)
  res%spread = 0.0 ; res%err_div = 0.0 ; res%err_t2 = 0.0 ; cmax = 0.0
  do j=fx%G%jsc,fx%G%jec ; do i=fx%G%isc,fx%G%iec ; if (fx%G%mask2dT(i,j) > 0.0) then
    dcont = 0.0
    do k=1,fx%GV%ke
      dcont = dcont + (fx%G%areaT(i,j) * st%h(i,j,k)) * (st%t1(i,j,k) - t0(i,j,k))
      cmax = max(cmax, (fx%G%areaT(i,j) * st%h(i,j,k)) * abs(t0(i,j,k)))
      res%err_t2 = max(res%err_t2, abs(st%t2(i,j,k) - (11.0 - st%t1(i,j,k))))
      if (along_x) then
        res%spread = max(res%spread, abs(st%t1(i,j,k) - st%t1(i,js,k)))
      else
        res%spread = max(res%spread, abs(st%t1(i,j,k) - st%t1(is,j,k)))
      endif
    enddo
    conv = st%dt * ((st%dfx2(I-1,j) - st%dfx2(I,j)) + (st%dfy2(i,J-1) - st%dfy2(i,J)))
    res%err_div = max(res%err_div, abs(dcont - conv))
  endif ; enddo ; enddo
  res%err_div = res%err_div / (real(fx%GV%ke) * cmax)
  res%err_cont = abs(content(fx, st, st%t1) - c0) / c0
  do k=1,fx%GV%ke ; do p=1,6
    if (along_x) then
      res%t(p,k) = st%t1(is+p-1,js,k) ; res%t0(p,k) = t0(is+p-1,js,k)
    else
      res%t(p,k) = st%t1(is,js+p-1,k) ; res%t0(p,k) = t0(is,js+p-1,k)
    endif
  enddo ; enddo
  deallocate(t0)
  call restore_layers(fx, st, nkml_old, nkrho_old, Rlay_old)
  call restore_shared_grid(fx, grid_copy)
  call end_case(fx, st)
end subroutine run_section

!> The epipycnal diffusion of a section with uneven layer thicknesses and densities, along x between two land columns
!! and along y between the walls, so that the two have the same columns, gives the same results in both directions.
!! The change of the content of every column is the convergence of the vertically integrated fluxes that are
!! diagnosed, the content is conserved, and a second tracer that is 11 minus the first stays so, as the scheme is
!! linear and the limits of its fluxes are symmetric.  The two forms of the expressions (HOR_DIFF_ANSWER_DATE) agree to
!! round-off.  With no diffusion of the mixed layer along the layer (ML_KHTR_SCALE = 0), the mixed and buffer layers
!! are treated alike, after they are sorted by density, so exchanging their states exchanges the results.  Finally,
!! a strong diffusion in a single step, with the interior layers uniform along the section so that only the epipycnal
!! fluxes act on them, makes no new extrema, which the limits of the fluxes of the pairings ensure.
subroutine test_epipycnal_section(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  type(section_result) :: rx, ry, rd, rs ! The results along x, along y, with the older expressions, and swapped
  character(len=60) :: kh_line ! The diffusivity
  real :: tmp(6) ! The tracer of a layer along the section [conc]
  integer :: dir

  ! A diffusion number of 0.2 is a CFL number of 1.6, so 2 iterations
  kh_line = 'KHTR = '//real_str(0.2*(1.0e10/dt_s))
  call run_section(fx, st, ([character(len=60) :: kh_line, 'ML_KHTR_SCALE = 0.5', 'CHECK_DIFFUSIVE_CFL = True']), &
                   .true., .false., rx)
  call run_section(fx, st, ([character(len=60) :: kh_line, 'ML_KHTR_SCALE = 0.5', 'CHECK_DIFFUSIVE_CFL = True']), &
                   .false., .false., ry)
  call check(error, maxval(abs(rx%t - rx%t0)) > 1.0e-3, .true., more="the epipycnal diffusion changes the section")
  call check_real(error, maxval(abs(rx%t - ry%t)), 0.0, thr=1.0e-13, &
                  more="the epipycnal diffusion of a section is the same along x and along y")
  do dir=1,2
    if (dir == 1) rd = rx
    if (dir == 2) rd = ry
    call check_real(error, rd%spread, 0.0, thr=1.0e-13, more="the section stays the same across it, "// &
                    trim(merge('along x', 'along y', dir == 1)))
    call check_real(error, rd%err_div, 0.0, thr=1.0e-13, more="the change of the content of each column is the "// &
                    "convergence of the vertically integrated fluxes, "//trim(merge('along x', 'along y', dir == 1)))
    call check_real(error, rd%err_cont, 0.0, thr=1.0e-13, more="the content is conserved, "// &
                    trim(merge('along x', 'along y', dir == 1)))
    call check_real(error, rd%err_t2, 0.0, thr=1.0e-12, more="the second tracer stays 11 minus the first, "// &
                    trim(merge('along x', 'along y', dir == 1)))
  enddo

  ! The older form of the expressions, without the limit bug, agrees to round-off.
  call run_section(fx, st, ([character(len=60) :: kh_line, 'ML_KHTR_SCALE = 0.5', 'CHECK_DIFFUSIVE_CFL = True', &
                   'HOR_DIFF_ANSWER_DATE = 20240330', 'HOR_DIFF_LIMIT_BUG = False']), .true., .false., rd)
  call check_real(error, maxval(abs(rd%t - rx%t)), 0.0, thr=1.0e-13, &
                  more="the two forms of the expressions of the epipycnal diffusion agree")

  ! Exchanging the mixed and buffer layers exchanges the results.
  call run_section(fx, st, ([character(len=60) :: kh_line, 'ML_KHTR_SCALE = 0.0']), .true., .false., rd)
  call run_section(fx, st, ([character(len=60) :: kh_line, 'ML_KHTR_SCALE = 0.0']), .true., .true., rs)
  tmp(:) = rs%t(:,1) ; rs%t(:,1) = rs%t(:,2) ; rs%t(:,2) = tmp(:)
  call check(error, maxval(abs(rd%t(:,1:2) - rd%t0(:,1:2))) > 1.0e-3, .true., &
             more="the epipycnal diffusion changes the mixed and buffer layers")
  call check_real(error, maxval(abs(rs%t - rd%t)), 0.0, thr=1.0e-13, &
                  more="exchanging the mixed and buffer layers exchanges the results")

  ! A strong diffusion in a single step, which only the epipycnal fluxes apply to the interior layers
  call run_section(fx, st, ([character(len=60) :: 'KHTR = '//real_str(1.0*(1.0e10/dt_s)), &
                   'ML_KHTR_SCALE = 0.0']), .true., .false., rd, flat_interior=.true.)
  call check(error, maxval(abs(rd%t(:,3:5) - rd%t0(:,3:5))) > 1.0e-3, .true., &
             more="a strong epipycnal diffusion changes the interior layers")
  call check(error, minval(rd%t) >= minval(rd%t0) - 1.0e-13, .true., more="a strong epipycnal diffusion makes no "// &
             "new minimum")
  call check(error, maxval(rd%t) <= maxval(rd%t0) + 1.0e-13, .true., more="a strong epipycnal diffusion makes no "// &
             "new maximum")
  call check_real(error, rd%err_cont, 0.0, thr=1.0e-13, more="a strong epipycnal diffusion conserves the content")
end subroutine test_epipycnal_section

!> Initialize the diffusion with all its diagnostics requested, with variable mixing and a vertical structure of the
!! diffusivity that decreases with depth, on a grid with metrics and thicknesses that vary, and diffuse a tracer with
!! the averaging of the diagnostics enabled.  KHTR and the Eady term give diffusivities of 1.5e5 m2 s-1 at the zonal
!! faces and 2.5e5 m2 s-1 at the meridional faces, and the CFL number is below 1, so there is a single step, whose
!! fluxes and change of the tracer are those of these diffusivities, as without diagnostics.  The diffusion along
!! layers does not use the vertical structure, which the diagnostics include (#357).  The
!! diagnostics are written by closing the diagnostics manager, and read back from the file: KHTR_u and KHTR_v are the
!! diffusivities at the faces at the surface, and times the structure of the layer above at the interfaces below it,
!! raised to KHTR_MIN with the full depth structure; KHTR_h is the same for the mean of the diffusivities of the open
!! faces of the cell; KHDT_x and KHDT_y are dt times the diffusivity times the face width over the distance between
!! tracer points; and the CFL number is 2 (khdt_x(I-1) + khdt_x(I) + khdt_y(J-1) + khdt_y(J)) / area.  The drivers
!! request KHTR_u and KHTR_v with KHTR_h, as without them KHTR_h is computed from values that a constant diffusivity
!! leaves undefined (#356).
subroutine run_diagnostics(error, full_depth)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  logical,                       intent(in)  :: full_depth !< If true, the minimum diffusivity is enforced at depth
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  type(shared_grid_copy) :: grid_copy ! The grid before its metrics are changed
  type(time_type) :: t_post ! The time at the end of the averaging interval, the end of the first output interval
  real, parameter :: s(5) = [0.8, 0.4, 0.2, 0.1, 0.02] ! The vertical structure of the diffusivity [nondim]
  real, parameter :: Khmin = 1.0e4 ! KHTR_MIN [m2 s-1]
  real, parameter :: Khu = 1.5e5, Khv = 2.5e5 ! The diffusivities at the zonal and meridional faces [m2 s-1]
  real, allocatable :: khdt_x(:,:), khdt_y(:,:) ! The expected khdt at the faces [L2 ~> m2]
  real, allocatable :: t0(:,:,:) ! The tracer before the diffusion [conc]
  real, allocatable :: want(:,:,:) ! The expected values of a diagnostic, in MKS units [various]
  real :: err_flux, err_step ! The relative errors of the fluxes and of the change of the tracer [nondim]
  real :: cfl, cfl_max ! The CFL number of a cell and its largest value [nondim]
  real :: kh_sum, nrm ! The sum of the diffusivities at the open faces of a cell [m2 s-1] and 1 over their number
  real :: smin ! The minimum structure at depth [nondim]
  integer :: i, j, k, is, ie, js, je, IscB, IecB, JscB, JecB, nz, ncid, ierr

  call begin_case(fx, st, ([character(len=60) :: 'KHTR = 5.0e4', 'KHTR_SLOPE_CFF = 1.0', &
                           'KHTR_MIN = '//real_str(Khmin), &
                           'FULL_DEPTH_KHTR_MIN = '//merge('True ', 'False', full_depth), &
                           'CHECK_DIFFUSIVE_CFL = True']), 1, flux_diags=.true.)
  is = fx%G%isc ; ie = fx%G%iec ; js = fx%G%jsc ; je = fx%G%jec ; nz = fx%GV%ke
  IscB = fx%G%IscB ; IecB = fx%G%IecB ; JscB = fx%G%JscB ; JecB = fx%G%JecB
  call save_shared_grid(fx, grid_copy)
  call vary_metrics(fx, st, 0.15)
  call set_varmix(fx, st, 0.4, .false., struct_k=s)
  allocate(khdt_x(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.0)
  allocate(khdt_y(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.0)
  do j=js,je ; do I=is-1,ie
    khdt_x(I,j) = st%dt * ((Khu * fx%US%m_to_L**2 * fx%US%T_to_s) * (fx%G%dy_Cu(I,j) * fx%G%IdxCu(I,j)))
  enddo ; enddo
  do J=js-1,je ; do i=is,ie
    khdt_y(i,J) = st%dt * ((Khv * fx%US%m_to_L**2 * fx%US%T_to_s) * (fx%G%dx_Cv(i,J) * fx%G%IdyCv(i,J)))
  enddo ; enddo
  cfl_max = 0.0
  do j=js,je ; do i=is,ie
    cfl_max = max(cfl_max, 2.0*((khdt_x(I-1,j) + khdt_x(I,j)) + (khdt_y(i,J-1) + khdt_y(i,J))) * fx%G%IareaT(i,j))
  enddo ; enddo
  call check(error, (cfl_max > 0.5) .and. (cfl_max < 1.0), .true., &
             more="the largest CFL number is below 1, so there is a single step")
  call set_thickness(fx, st, 0.3)
  call set_tracer(fx, st, st%t1, 4)
  allocate(t0, source=st%t1)
  t_post = set_time(172800)
  call enable_averaging(st%dt, t_post, fx%diag)
  call diffuse(fx, st)
  call disable_averaging(fx%diag)
  call step_errors(fx, st, t0, khdt_x, khdt_y, err_flux, err_step)
  call check_real(error, err_flux, 0.0, thr=1.0e-12, &
                  more="with diagnostics, the fluxes are those of the diffusivities without the vertical structure")
  call check_real(error, err_step, 0.0, thr=1.0e-12, &
                  more="with diagnostics, the change of the tracer is the convergence of the fluxes")

  ! Close the diagnostics, which writes the output, and read it back.
  call diag_mediator_end(t_post, fx%diag, end_diag_manager=.true.)
  ierr = nf90_open("unit_test_diags.nc", nf90_nowrite, ncid)
  call check(error, ierr == nf90_noerr, more="the diagnostic file can be opened")
  if (ierr == nf90_noerr) then
    smin = 0.0 ; if (full_depth) smin = 1.0
    allocate(want(IscB:IecB,js:je,nz+1))
    do K=1,nz+1 ; do j=js,je ; do I=IscB,IecB
      want(I,j,K) = Khu ; if (K > 1) want(I,j,K) = max(Khu*s(K-1), smin*Khmin)
    enddo ; enddo ; enddo
    call check_file("KHTR_u", want, fx%G%mask2dCu(IscB:IecB,js:je), "the diffusivities at the zonal faces [m2 s-1]")
    deallocate(want) ; allocate(want(is:ie,JscB:JecB,nz+1))
    do K=1,nz+1 ; do J=JscB,JecB ; do i=is,ie
      want(i,J,K) = Khv ; if (K > 1) want(i,J,K) = max(Khv*s(K-1), smin*Khmin)
    enddo ; enddo ; enddo
    call check_file("KHTR_v", want, fx%G%mask2dCv(is:ie,JscB:JecB), &
                    "the diffusivities at the meridional faces [m2 s-1]")
    deallocate(want) ; allocate(want(is:ie,js:je,nz+1))
    do j=js,je ; do i=is,ie
      kh_sum = Khu*(fx%G%mask2dCu(I-1,j) + fx%G%mask2dCu(I,j)) + Khv*(fx%G%mask2dCv(i,J-1) + fx%G%mask2dCv(i,J))
      nrm = 1.0 / ((fx%G%mask2dCu(I-1,j) + fx%G%mask2dCu(I,j)) + (fx%G%mask2dCv(i,J-1) + fx%G%mask2dCv(i,J)))
      want(i,j,1) = nrm*kh_sum
      do K=2,nz+1 ; want(i,j,K) = max(nrm*s(K-1)*kh_sum, smin*Khmin) ; enddo
    enddo ; enddo
    call check_file("KHTR_h", want, fx%G%mask2dT(is:ie,js:je), "the diffusivities at the tracer points [m2 s-1]")
    deallocate(want) ; allocate(want(IscB:IecB,js:je,1))
    do j=js,je ; do I=IscB,IecB ; want(I,j,1) = khdt_x(I,j)*fx%US%L_to_m**2 ; enddo ; enddo
    call check_file("KHDT_x", want, fx%G%mask2dCu(IscB:IecB,js:je), "khdt at the zonal faces [m2]")
    deallocate(want) ; allocate(want(is:ie,JscB:JecB,1))
    do J=JscB,JecB ; do i=is,ie ; want(i,J,1) = khdt_y(i,J)*fx%US%L_to_m**2 ; enddo ; enddo
    call check_file("KHDT_y", want, fx%G%mask2dCv(is:ie,JscB:JecB), "khdt at the meridional faces [m2]")
    deallocate(want) ; allocate(want(is:ie,js:je,1))
    do j=js,je ; do i=is,ie
      cfl = 2.0*((khdt_x(I-1,j) + khdt_x(I,j)) + (khdt_y(i,J-1) + khdt_y(i,J))) * fx%G%IareaT(i,j)
      want(i,j,1) = cfl
    enddo ; enddo
    call check_file("CFL_lateral_diff", want, fx%G%mask2dT(is:ie,js:je), "the diffusive CFL number [nondim]")
    deallocate(want)
    ierr = nf90_close(ncid)
  endif
  deallocate(khdt_x, khdt_y, t0)
  call restore_shared_grid(fx, grid_copy)
  call end_case(fx, st)

contains

  !> Check the values of a diagnostic in the file against the expected values at the unmasked points, to the
  !! precision of the file, and that the masked points have the missing value.
  subroutine check_file(name, expected, mask, label)
    character(len=*), intent(in) :: name !< The name of the diagnostic
    real,             intent(in) :: expected(:,:,:) !< The expected values at the output points, in MKS units [a]
    real,             intent(in) :: mask(:,:) !< The mask of the output points [nondim]
    character(len=*), intent(in) :: label !< A description of the diagnostic
    real, allocatable :: vals(:) ! The values in the file [a]
    real :: dmax ! The largest relative difference at an unmasked point [nondim]
    integer :: n, n_bad ! The number of values, and of masked values that are not missing
    integer :: ni, nj, ii, jj, kk, m ! Sizes and indices

    call read_var(ncid, name, vals, n)
    ni = size(expected, 1) ; nj = size(expected, 2)
    call check(error, n, size(expected), more="the number of values of "//name//" in the file")
    if (n /= size(expected)) return
    dmax = 0.0 ; n_bad = 0
    do kk = 1, size(expected, 3) ; do jj = 1, nj ; do ii = 1, ni
      m = ii + ni*(jj-1) + ni*nj*(kk-1)
      if (mask(ii,jj) > 0.0) then
        dmax = max(dmax, abs(vals(m) - expected(ii,jj,kk)) / abs(expected(ii,jj,kk)))
      elseif (abs(vals(m) - missing) > 1.0e-6*missing) then
        n_bad = n_bad + 1
      endif
    enddo ; enddo ; enddo
    call check(error, n_bad, 0, more="the masked points of "//name//" have the missing value")
    call check_real(error, dmax, 0.0, thr=1.0e-6, more=label)
  end subroutine check_file
end subroutine run_diagnostics

!> Run the horizontal boundary diffusion on the first tracer, with a boundary layer that is the full depth of the
!! ocean, and return the tracer, its content and its variance measure before the diffusion and after it.
subroutine run_hbd(fx, st, lines, tr_out, cont, var, struct, struct_k, ebt_k, r_k, r_al, n_itt, err_k)
  type(test_fixture_type), target, intent(inout) :: fx !< The model setup
  type(hd_state), target,  intent(inout) :: st   !< The state
  character(len=*),        intent(in)    :: lines(:) !< Lines of MOM_input text
  real, allocatable,       intent(out)   :: tr_out(:,:,:) !< The tracer after the diffusion [conc]
  real,                    intent(out)   :: cont(2) !< The content of the tracer before and after the diffusion
                                                    !! [conc H L2 ~> conc m3 or conc kg]
  real,                    intent(out)   :: var(2)  !< The variance measure of the tracer before and after the
                                                    !! diffusion [conc2 H L2 ~> conc2 m3 or conc2 kg]
  real,          optional, intent(in)    :: struct !< If present, the vertical structure of the diffusivity [nondim]
  real,          optional, intent(in)    :: struct_k(:) !< If present, the vertical structure of the diffusivity in
                                                    !! each layer [nondim]
  real,          optional, intent(in)    :: ebt_k(:) !< If present with struct_k, the equivalent barotropic structure
                                                    !! in each layer [nondim]
  real,          optional, intent(in)    :: r_k(:)  !< If present, the diffusion numbers that the mode of each layer
                                                    !! is expected to decay with in the boundary diffusion [nondim]
  real,          optional, intent(in)    :: r_al    !< The diffusion number of the diffusion along layers that
                                                    !! follows the boundary diffusion, which is needed with r_k [nondim]
  integer,       optional, intent(in)    :: n_itt   !< The number of iterations that r_k is split into, 1 by default
  real,          optional, intent(out)   :: err_k(:) !< With r_k, the largest difference from the decayed mode in
                                                    !! each layer [conc]
  integer :: n ! The number of iterations
  integer :: k

  call begin_case(fx, st, ([character(len=60) :: 'USE_HORIZONTAL_BOUNDARY_DIFFUSION = True', lines]), 1, hbd=.true.)
  if (present(struct)) then
    call set_varmix(fx, st, 0.4, .false., struct=struct)
  elseif (present(struct_k)) then
    call set_varmix(fx, st, 0.4, .false., struct_k=struct_k, ebt_k=ebt_k)
  else
    call avoid_undefined_struct_flag(st)
  endif
  allocate(st%visc%h_ML(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=1000.0*fx%GV%m_to_H)
  call set_tracer(fx, st, st%t1, 2)
  cont(1) = content(fx, st, st%t1) ; var(1) = square_content(fx, st, st%t1)
  call diffuse(fx, st)
  cont(2) = content(fx, st, st%t1) ; var(2) = square_content(fx, st, st%t1)
  allocate(tr_out, source=st%t1)
  if (present(r_k) .and. present(err_k)) then
    n = 1 ; if (present(n_itt)) n = n_itt
    do k=1,fx%GV%ke
      err_k(k) = mode_error(fx, st, st%t1, 2, (factor_x(st, r_k(k)/real(n)) * factor_x(st, r_al/real(n)))**n, k)
    enddo
  endif
  deallocate(st%visc%h_ML) ; nullify(st%visc%h_ML)
  call end_case(fx, st)
end subroutine run_hbd

!> Horizontal boundary diffusion, with a boundary layer that is the whole water column, is a flux-form diffusion
!! of the tracer between the columns, so it keeps the content of the tracer and it reduces the variance of the
!! tracer.  For a mode that is the same in all layers of equal thickness, it is the explicit step of the diffusion
!! along layers.  Without neutral diffusion, tracer_hordiff then also diffuses the tracer along layers, with the full
!! diffusivity, so the mode of each layer decays by the product of the factors of the two steps (whether diffusing
!! the boundary layer twice is intended is asked in #357).  The vertical structure of the diffusivity
!! scales the coefficient of each layer of the boundary diffusion by the mean of the factors at its interfaces
!! (layer_factor): a structure of one leaves the diffusion as it is without a structure, a structure that decreases
!! with depth gives each layer its own decay, both in the branch of the equivalent barotropic structure, which
!! KHTR_MIN = 1 with FULL_DEPTH_KHTR_MIN = False selects, and in the full depth branch, where KHTR_MIN raises the
!! deepest interfaces, and the full-depth minimum KHTR_MIN that is the diffusivity itself restores the diffusion of a
!! structure of zero.  KHTR_MIN = 0 would leave the choice between the branches to an undefined flag
!! (#355).
subroutine test_hbd(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, parameter :: s(5) = [0.8, 0.5, 0.2, 0.004, 0.002] ! The vertical structure of the diffusivity [nondim]
  real, allocatable :: t_plain(:,:,:), t_one(:,:,:), t_half(:,:,:), t_zero(:,:,:), t_full(:,:,:) ! [conc]
  real :: cont(2), var(2) ! The content and the variance measure before and after the diffusion
  real :: var_plain, var_half, var_zero ! The variance measures after the diffusion with each structure
  real :: r ! The diffusion number of the diffusivity [nondim]
  real :: smin ! The minimum structure that KHTR_MIN gives at full depth [nondim]
  real :: r_k(5)   ! The diffusion numbers of the decay of the mode in each layer [nondim]
  real :: err_k(5) ! The largest difference from the decayed mode in each layer [conc]
  character(len=60) :: kh_line ! The parameter line of the diffusivity
  character(len=60) :: ebt_lines(2) ! The parameters that select the branch of the equivalent barotropic structure
  integer :: k

  r = 0.1 ; smin = 0.01
  kh_line = 'KHTR = '//real_str(r*(1.0e10/dt_s))
  ebt_lines = [character(len=60) :: 'KHTR_MIN = 1.0', 'FULL_DEPTH_KHTR_MIN = False']
  r_k(:) = r
  call run_hbd(fx, st, ([character(len=60) :: kh_line]), tr_out=t_plain, cont=cont, var=var, r_k=r_k, r_al=r, &
               err_k=err_k)
  call check_real(error, cont(2), cont(1), rel=.true., thr=1.0e-10, &
                  more="horizontal boundary diffusion conserves the content of the tracer")
  var_plain = var(2)
  call check(error, var(2) < var(1) - 1.0e-6*var(1), .true., &
             more="horizontal boundary diffusion reduces the variance of the tracer")
  call check_real(error, maxval(err_k), 0.0, thr=1.0e-12, &
                  more="boundary diffusion of a mode, and the diffusion along layers, are explicit steps")

  ! A structure of one in every layer is no structure
  call run_hbd(fx, st, ([character(len=60) :: kh_line, ebt_lines]), struct=1.0, tr_out=t_one, cont=cont, var=var)
  call check_real(error, maxval(abs(t_one - t_plain)), 0.0, thr=1.0e-12, &
                  more="a vertical structure of one leaves the boundary diffusion as it is")
  call run_hbd(fx, st, ([character(len=60) :: kh_line, ebt_lines]), struct=0.5, tr_out=t_half, cont=cont, var=var)
  var_half = var(2)
  call run_hbd(fx, st, ([character(len=60) :: kh_line, ebt_lines]), struct=0.0, tr_out=t_zero, cont=cont, var=var)
  var_zero = var(2)
  call check(error, (var_plain < var_half) .and. (var_half < var_zero) .and. (var_zero < var(1)), .true., &
             more="a smaller vertical structure of the diffusivity leaves more variance")
  call check_real(error, cont(2), cont(1), rel=.true., thr=1.0e-10, &
                  more="the boundary diffusion with a structure of zero conserves the content")

  ! A structure that decreases with depth, layer by layer, in the branch of the equivalent barotropic structure
  do k=1,5 ; r_k(k) = r*layer_factor(s, k) ; enddo
  call run_hbd(fx, st, ([character(len=60) :: kh_line, ebt_lines]), struct_k=s, tr_out=t_half, cont=cont, var=var, &
               r_k=r_k, r_al=r, err_k=err_k)
  do k=1,5
    call check_real(error, err_k(k), 0.0, &
                    thr=1.0e-12, more="the mode of layer "//char(48+k)//" decays with the mean coefficient of "// &
                    "its interfaces, EBT structure")
  enddo
  ! and in the full depth branch, where KHTR_MIN raises the interfaces below layers 4 and 5 to 0.01 of the diffusivity
  do k=1,5 ; r_k(k) = r*layer_factor(s, k, smin) ; enddo
  call run_hbd(fx, st, ([character(len=60) :: kh_line, 'KHTR_MIN = '//real_str(smin*r*(1.0e10/dt_s)), &
                        'FULL_DEPTH_KHTR_MIN = True']), struct_k=s, tr_out=t_half, cont=cont, var=var, &
               r_k=r_k, r_al=r, err_k=err_k)
  do k=1,5
    call check_real(error, err_k(k), 0.0, &
                    thr=1.0e-12, more="the mode of layer "//char(48+k)//" decays with the mean coefficient of "// &
                    "its interfaces, full depth structure")
  enddo

  ! The full-depth minimum diffusivity, which is the diffusivity itself, restores the full diffusion
  call run_hbd(fx, st, ([character(len=60) :: kh_line, 'KHTR_MIN = '//real_str(r*(1.0e10/dt_s)), &
                        'FULL_DEPTH_KHTR_MIN = True']), struct=0.0, tr_out=t_full, cont=cont, var=var)
  call check_real(error, maxval(abs(t_full - t_plain)), 0.0, thr=1.0e-10, &
                  more="a full-depth minimum that is the diffusivity restores the boundary diffusion")

  ! A strong diffusivity is applied in several iterations, with a CFL number of 3.2 in 4 iterations
  r_k(:) = 0.4
  call run_hbd(fx, st, ([character(len=60) :: 'KHTR = '//real_str(0.4*(1.0e10/dt_s)), 'CHECK_DIFFUSIVE_CFL = True']), &
               tr_out=t_full, cont=cont, var=var, r_k=r_k, r_al=0.4, n_itt=4, err_k=err_k)
  call check_real(error, cont(2), cont(1), rel=.true., thr=1.0e-10, &
                  more="the iterated boundary diffusion conserves the content of the tracer")
  call check(error, var(2) < var_plain, .true., more="four iterations of boundary diffusion reduce the variance more")
  call check_real(error, maxval(err_k), 0.0, thr=1.0e-12, &
                  more="four iterations of boundary diffusion and of diffusion along layers are explicit steps")
end subroutine test_hbd

!> With KHTR_USE_SQG_STRUCT, the structure of the diffusivity, VarMix%khtr_struct, is the surface quasi-geostrophic
!! structure, and VarMix%ebt_struct is the equivalent barotropic structure, which is only allocated if another option
!! needs it.  Without FULL_DEPTH_KHTR_MIN, the boundary and the neutral diffusion should use khtr_struct, as the full
!! depth branch and the diagnostics do, but they use ebt_struct (#353).  Here khtr_struct is 0.25
!! and ebt_struct is 1, so each layer should decay with the mean of the factors of its interfaces for a structure of
!! 0.25 (layer_factor), but it decays as with a structure of 1.  The boundary diffusion is followed by the diffusion
!! along layers, which does not use a structure.  The last layer of the neutral diffusion is not checked
!! (#354).  These checks fail until the bug is fixed.
subroutine test_sqg_struct(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, parameter :: r = 0.1 ! The diffusion number [nondim]
  real :: s(5), e(5) ! The structure of the diffusivity and the equivalent barotropic structure [nondim]
  real :: r_k(5)   ! The diffusion numbers of the decay of the mode in each layer [nondim]
  real :: err_k(5) ! The largest difference from the decayed mode in each layer [conc]
  real, allocatable :: t_out(:,:,:) ! The tracer after the diffusion [conc]
  real :: cont(2), var(2) ! The content and the variance measure before and after the diffusion
  character(len=60) :: lines(4) ! The parameters
  integer :: k

  s(:) = 0.25 ; e(:) = 1.0
  lines = [character(len=60) :: 'KHTR = '//real_str(r*(1.0e10/dt_s)), 'KHTR_MIN = 1.0', &
           'FULL_DEPTH_KHTR_MIN = False', 'KHTR_USE_SQG_STRUCT = True']
  do k=1,5 ; r_k(k) = r*layer_factor(s, k) ; enddo
  call run_hbd(fx, st, lines, tr_out=t_out, cont=cont, var=var, struct_k=s, ebt_k=e, r_k=r_k, r_al=r, err_k=err_k)
  do k=1,5
    call check_real(error, err_k(k), 0.0, thr=1.0e-12, more="the boundary diffusion of layer "//char(48+k)// &
                    " uses the structure of the diffusivity with KHTR_USE_SQG_STRUCT (#353)")
  enddo

  call begin_case(fx, st, ([character(len=60) :: 'USE_NEUTRAL_DIFFUSION = True', 'EQN_OF_STATE = "LINEAR"', &
                           'RHO_T0_S0 = 1000.', 'DRHO_DT = -0.2', 'DRHO_DS = 0.8', lines]), 1)
  call set_flat_stratification(fx, st)
  call set_varmix(fx, st, 0.4, .false., struct_k=s, ebt_k=e)
  call set_thickness(fx, st, 0.0)
  call set_tracer(fx, st, st%t1, 2)
  call diffuse(fx, st)
  do k=1,fx%GV%ke-1
    call check_real(error, mode_error(fx, st, st%t1, 2, factor_x(st, r_k(k)), k), 0.0, thr=1.0e-10, &
                    more="the neutral diffusion of layer "//char(48+k)//" uses the structure of the diffusivity "// &
                    "with KHTR_USE_SQG_STRUCT (#353)")
  enddo
  nullify(st%tv%T, st%tv%S, st%tv%eqn_of_state)
  call end_case(fx, st)
end subroutine test_sqg_struct

!> With a vertical structure of the diffusivity that decreases with depth, the neutral diffusion of flat neutral
!! surfaces diffuses each layer with the mean of the coefficients of the interfaces above and below it (test_neutral),
!! as the boundary diffusion does for all layers (test_hbd), but not the last layer.  neutral_surface_flux takes the
!! coefficients at the interface above each neutral surface, KoL, whatever the position of the surface in the layer,
!! so the bottom of the column, which is at position 1 in layer nk, has the coefficient of interface nk rather than
!! that of interface nk+1 (#354).  With the structure here, the last layer diffuses with 0.2 of the
!! diffusivity, the coefficient of the interface above it, instead of the mean of 0.2 and 0.05.  The check of the
!! last layer fails until this is fixed; the other layers show the setup.
subroutine test_ndiff_bottom(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st
  real, parameter :: r = 0.1 ! The diffusion number [nondim]
  real, parameter :: s(5) = [0.8, 0.5, 0.3, 0.2, 0.05] ! The vertical structure of the diffusivity [nondim]
  integer :: k

  call begin_case(fx, st, ([character(len=60) :: 'KHTR = '//real_str(r*(1.0e10/dt_s)), &
                           'USE_NEUTRAL_DIFFUSION = True', 'EQN_OF_STATE = "LINEAR"', 'RHO_T0_S0 = 1000.', &
                           'DRHO_DT = -0.2', 'DRHO_DS = 0.8', 'KHTR_MIN = 1.0', 'FULL_DEPTH_KHTR_MIN = False', &
                           'KHTR_USE_EBT_STRUCT = True']), 1)
  call set_flat_stratification(fx, st)
  call set_varmix(fx, st, 0.4, .false., struct_k=s)
  call set_thickness(fx, st, 0.0)
  call set_tracer(fx, st, st%t1, 2)
  call diffuse(fx, st)
  do k=1,fx%GV%ke
    call check_real(error, mode_error(fx, st, st%t1, 2, factor_x(st, r*layer_factor(s, k)), k), 0.0, thr=1.0e-10, &
                    more="the neutral diffusion of layer "//char(48+k)//" has the mean coefficient of its "// &
                    "interfaces (#354 for layer 5)")
  enddo
  nullify(st%tv%T, st%tv%S, st%tv%eqn_of_state)
  call end_case(fx, st)
end subroutine test_ndiff_bottom

!> The diagnostics of the diffusivities are posted for a constant diffusivity that is limited by the diffusive CFL
!! number, with no variable mixing.  A limit of a CFL number of 0.5 limits the face coefficients to a diffusion number
!! of 0.5 / 8 = 0.0625, whatever the diffusivity that was asked for, and the diffusion is that of that number.
!! Without variable mixing, tracer_hordiff reads the flag of the vertical structure undefined when it posts KHTR_u,
!! KHTR_v and KHTR_h (#7), so this test crashes when the flag happens to be true.  KHTR_h also needs KHTR_u and
!! KHTR_v to be requested (#356), which the driver does.
subroutine test_diagnostics_constant(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx
  type(hd_state), target :: st

  call begin_case(fx, st, ([character(len=60) :: 'KHTR = '//real_str(0.4*(1.0e10/dt_s)), &
                           'MAX_TR_DIFFUSION_CFL = 0.5']), 2)
  call set_tracer(fx, st, st%t1, 2) ; call set_tracer(fx, st, st%t2, 3)
  call enable_averaging(st%dt, fx%Time, fx%diag)
  call diffuse(fx, st)
  call disable_averaging(fx%diag)
  call check_real(error, mode_error(fx, st, st%t1, 2, factor_x(st, 0.0625)), 0.0, thr=1.0e-12, &
                  more="with diagnostics a limit of CFL 0.5 limits the zonal diffusion number to 0.0625")
  call check_real(error, mode_error(fx, st, st%t2, 3, factor_y(st, 0.0625)), 0.0, thr=1.0e-12, &
                  more="with diagnostics a limit of CFL 0.5 limits the meridional diffusion number to 0.0625")
  call end_case(fx, st)
end subroutine test_diagnostics_constant

!> The diagnostics with the diffusivity structure that is enforced to a minimum at full depth
subroutine test_diagnostics_full(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_diagnostics(error, .true.)
end subroutine test_diagnostics_full

!> The diagnostics with the equivalent barotropic structure of the diffusivity
subroutine test_diagnostics_ebt(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any

  call run_diagnostics(error, .false.)
end subroutine test_diagnostics_ebt

end module MOM_tracer_hor_diff_tests
