! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Shear-driven mixing by a cascade of closed-form adjustments to a marginal Richardson number
module MOM_shear_adjust

use MOM_EOS,               only : calculate_density_derivs
use MOM_EOS,               only : calculate_density, calculate_specific_vol_derivs
use MOM_EOS,               only : EOS_manual_init, EOS_LINEAR
use MOM_error_handler,     only : MOM_error, FATAL
use MOM_file_parser,       only : get_param, log_version, param_file_type
use MOM_unit_scaling,      only : unit_scale_type, unit_no_scaling_init
use MOM_variables,         only : thermo_var_ptrs
use MOM_verticalGrid,      only : verticalGrid_type
use numerical_testing_type, only : testing

implicit none ; private

#include <MOM_memory.h>

public shear_adjust_column, shear_adjust_init, shear_adjust_unit_tests

! A note on unit descriptions in comments: MOM6 uses units that can be rescaled for dimensional
! consistency testing. These are noted in comments with units like Z, H, L, and T, along with
! their mks counterparts with notation like "a velocity [Z T-1 ~> m s-1]".  If the units
! vary with the Boussinesq approximation, the Boussinesq variant is given first.

!> The control structure with the parameters of the cascade shear adjustment
type, public :: shear_adjust_CS ; private
  real    :: Ri_marginal  !< The gradient Richardson number to which unstable interfaces are
                          !! restored at the end of a timestep [nondim]
  real    :: rate_coef    !< The coefficient of the shear times the squared thickness of the mixing
                          !! region in the upper bound on the diffusivity [nondim]
  integer :: coarsest_factor !< The number of layers that are merged on the coarsest grid of the
                          !! cascade, which must be a power of 2.
end type shear_adjust_CS

integer, parameter :: MIN_COARSE_LAYERS = 3 !< Merged grids with fewer layers than this are skipped.

contains

!> Find the shear-driven diffusivity in a single column with a fixed amount of work
subroutine shear_adjust_column(kappa, dt, nz, surface_pres, h_lay, dz_lay, hu, hv, hT, hS, &
                               N2_init, S2_init, tv, CS, GV, US)
  type(verticalGrid_type), intent(in)  :: GV     !< The ocean's vertical grid structure.
  real, dimension(SZK_(GV)+1), &
                           intent(out) :: kappa  !< The diffusivity to apply over the timestep at each
                                                 !! interface [H Z T-1 ~> m2 s-1 or Pa s]
  real,                    intent(in)  :: dt     !< Time increment [T ~> s]
  integer,                 intent(in)  :: nz     !< The number of layers in this column, without any
                                                 !! massless layers.
  real,                    intent(in)  :: surface_pres !< The top surface pressure [R L2 T-2 ~> Pa]
  real, dimension(SZK_(GV)), &
                           intent(in)  :: h_lay  !< The layer thicknesses [H ~> m or kg m-2]
  real, dimension(SZK_(GV)), &
                           intent(in)  :: dz_lay !< The geometric layer thicknesses [Z ~> m]
  real, dimension(SZK_(GV)), &
                           intent(in)  :: hu     !< The initial zonal velocity times
                                                 !! thickness [H L T-1 ~> m2 s-1 or kg m-1 s-1]
  real, dimension(SZK_(GV)), &
                           intent(in)  :: hv     !< The initial meridional velocity times
                                                 !! thickness [H L T-1 ~> m2 s-1 or kg m-1 s-1]
  real, dimension(SZK_(GV)), &
                           intent(in)  :: hT     !< The initial temperature times thickness
                                                 !! [C H ~> degC m or degC kg m-2] or, if temperature is
                                                 !! not a state variable, the density times
                                                 !! thickness [R H ~> kg m-2 or kg2 m-5]
  real, dimension(SZK_(GV)), &
                           intent(in)  :: hS     !< The initial salinity times
                                                 !! thickness [S H ~> ppt m or ppt kg m-2]
  real, dimension(SZK_(GV)+1), &
                           intent(out) :: N2_init !< The squared buoyancy frequency at the start of
                                                 !! the timestep [T-2 ~> s-2]
  real, dimension(SZK_(GV)+1), &
                           intent(out) :: S2_init !< The squared shear at the start of the
                                                 !! timestep [T-2 ~> s-2]
  type(thermo_var_ptrs),   intent(in)  :: tv     !< A structure containing pointers to any
                                                 !! available thermodynamic fields.  Absent fields
                                                 !! have NULL ptrs.
  type(shear_adjust_CS),   intent(in)  :: CS     !< The control structure returned by a previous
                                                 !! call to shear_adjust_init.
  type(unit_scale_type),   intent(in)  :: US     !< A dimensional unit scaling type

  ! Local variables
  real, dimension(SZK_(GV)) :: &
    h_c, dz_c, &      ! Layer thicknesses on the current grid in [H ~> m or kg m-2] and [Z ~> m]
    hu_c, hv_c, &     ! Velocities times thickness on the current grid [H L T-1 ~> m2 s-1 or kg m-1 s-1]
    hT_c, &           ! Temperature times thickness on the current grid [C H ~> degC m or degC kg m-2]
    hS_c, &           ! Salinity times thickness on the current grid [S H ~> ppt m or ppt kg m-2]
    u, v, &           ! Initial or projected velocities [L T-1 ~> m s-1]
    T, Sal            ! Initial or projected temperatures [C ~> degC] and salinities [S ~> ppt]
  real, dimension(SZK_(GV)+1) :: &
    dbuoy_dT, &       ! The partial derivative of buoyancy with temperature on the full
                      ! grid [Z T-2 C-1 ~> m s-2 degC-1]
    dbuoy_dS, &       ! The partial derivative of buoyancy with salinity on the full
                      ! grid [Z T-2 S-1 ~> m s-2 ppt-1]
    dbuoy_dT_c, &     ! dbuoy_dT on the current merged grid [Z T-2 C-1 ~> m s-2 degC-1]
    dbuoy_dS_c, &     ! dbuoy_dS on the current merged grid [Z T-2 S-1 ~> m s-2 ppt-1]
    kappa_start, &    ! The diffusivity from the previous grid at the interfaces of the current
                      ! grid [H Z T-1 ~> m2 s-1 or Pa s]
    kappa_c           ! The diffusivity on the current grid [H Z T-1 ~> m2 s-1 or Pa s]
  real :: I_h         ! The inverse of a layer thickness [H-1 ~> m-1 or m2 kg-1]
  logical :: unstable ! True if any interface has a Richardson number below the marginal value
  integer :: m        ! The number of full layers that are merged into a layer of the current grid
  integer :: m_prev   ! The merging factor of the previous grid, or 0 if this is the first grid.
  integer :: nc       ! The number of layers in the current grid
  integer :: nc_prev  ! The number of layers in the previous grid
  integer :: ratio    ! The ratio of the merging factors of the previous and current grids
  integer :: kb       ! The number of current layers between an interface and the bottom
  integer :: Kp       ! The interface of the previous grid at or below an interface
  integer :: k, kf, k_top, pass

  do K=1,GV%ke+1 ; kappa(K) = 0.0 ; N2_init(K) = 0.0 ; S2_init(K) = 0.0 ; enddo
  if (nz <= 1) return

  do k=1,nz
    I_h = 1.0 / h_lay(k)
    u(k) = I_h * hu(k) ; v(k) = I_h * hv(k)
    T(k) = I_h * hT(k) ; Sal(k) = I_h * hS(k)
  enddo
  call find_buoyancy_derivs(nz, h_lay, T, Sal, surface_pres, tv, GV, US, dbuoy_dT, dbuoy_dS)
  call find_N2_S2(nz, dz_lay, u, v, T, Sal, dbuoy_dT, dbuoy_dS, US, N2_init, S2_init)

  !   If no interface in the full column is unstable, neither is any interface of a merged grid, apart
  ! from changes in the buoyancy derivatives, so there is no mixing and nothing more to do.
  unstable = .false.
  do K=2,nz ; if (N2_init(K) < CS%Ri_marginal*S2_init(K)) unstable = .true. ; enddo
  if (.not.unstable) return

  !   Work through the grids from coarse to fine.  The full column is used twice: the first pass adds
  ! the mixing that could not be seen by the merged grids, while the second one removes any overshoot.
  m = CS%coarsest_factor ; m_prev = 0 ; nc_prev = 0
  pass = 0
  do while (pass < 2)
    if (m == 1) pass = pass + 1
    nc = (nz + m - 1) / m
    if ((m == 1) .or. (nc >= MIN_COARSE_LAYERS)) then

      ! Set the starting diffusivities by interpolating from the previous grid.
      do K=1,nc+1 ; kappa_start(K) = 0.0 ; enddo
      if (m_prev > 0) then
        ratio = m_prev / m
        do K=2,nc
          kb = nc+1 - K
          Kp = nc_prev+1 - kb/ratio
          if (mod(kb, ratio) == 0) then
            kappa_start(K) = kappa_c(Kp)
          else
            kappa_start(K) = 0.5*(kappa_c(Kp) + kappa_c(Kp-1))
          endif
        enddo
      endif

      if (m > 1) then
        ! Merge layers in groups of m, starting from the bottom.  The top group may be smaller.
        do k=1,nc
          h_c(k) = 0.0 ; dz_c(k) = 0.0 ; hu_c(k) = 0.0 ; hv_c(k) = 0.0 ; hT_c(k) = 0.0 ; hS_c(k) = 0.0
          k_top = nz+1 - (nc+1-k)*m
          do kf=max(k_top,1),k_top+m-1
            h_c(k) = h_c(k) + h_lay(kf) ; dz_c(k) = dz_c(k) + dz_lay(kf)
            hu_c(k) = hu_c(k) + hu(kf) ; hv_c(k) = hv_c(k) + hv(kf)
            hT_c(k) = hT_c(k) + hT(kf) ; hS_c(k) = hS_c(k) + hS(kf)
          enddo
          I_h = 1.0 / h_c(k)
          T(k) = I_h * hT_c(k) ; Sal(k) = I_h * hS_c(k)
        enddo
        call find_buoyancy_derivs(nc, h_c, T, Sal, surface_pres, tv, GV, US, dbuoy_dT_c, dbuoy_dS_c)
        call adjust_kappa(nc, dt, h_c, dz_c, hu_c, hv_c, hT_c, hS_c, dbuoy_dT_c, dbuoy_dS_c, &
                          kappa_start, kappa_c, CS, GV, US)
      else
        call adjust_kappa(nc, dt, h_lay, dz_lay, hu, hv, hT, hS, dbuoy_dT, dbuoy_dS, &
                          kappa_start, kappa_c, CS, GV, US)
      endif
      m_prev = m ; nc_prev = nc
    endif
    m = max(m/2, 1)
  enddo

  do K=2,nz ; kappa(K) = kappa_c(K) ; enddo

end subroutine shear_adjust_column


!> Update the diffusivity on one grid, by projecting the initial state forward over the timestep with a
!! first guess of the diffusivity, and then finding the diffusivity at each interface that would have
!! taken that interface to the marginal Richardson number, up to an upper bound set by the shear.
subroutine adjust_kappa(nz, dt, h, dz, hu, hv, hT, hS, dbuoy_dT, dbuoy_dS, kappa_in, kappa, CS, GV, US)
  integer,               intent(in)  :: nz    !< The number of layers on this grid
  real,                  intent(in)  :: dt    !< Time increment [T ~> s]
  real, dimension(nz),   intent(in)  :: h     !< Layer thicknesses [H ~> m or kg m-2]
  real, dimension(nz),   intent(in)  :: dz    !< Geometric layer thicknesses [Z ~> m]
  real, dimension(nz),   intent(in)  :: hu    !< The initial zonal velocity times
                                              !! thickness [H L T-1 ~> m2 s-1 or kg m-1 s-1]
  real, dimension(nz),   intent(in)  :: hv    !< The initial meridional velocity times
                                              !! thickness [H L T-1 ~> m2 s-1 or kg m-1 s-1]
  real, dimension(nz),   intent(in)  :: hT    !< The initial temperature times
                                              !! thickness [C H ~> degC m or degC kg m-2]
  real, dimension(nz),   intent(in)  :: hS    !< The initial salinity times
                                              !! thickness [S H ~> ppt m or ppt kg m-2]
  real, dimension(nz+1), intent(in)  :: dbuoy_dT !< The partial derivative of buoyancy with
                                              !! temperature [Z T-2 C-1 ~> m s-2 degC-1]
  real, dimension(nz+1), intent(in)  :: dbuoy_dS !< The partial derivative of buoyancy with
                                              !! salinity [Z T-2 S-1 ~> m s-2 ppt-1]
  real, dimension(nz+1), intent(in)  :: kappa_in !< The first guess of the diffusivity, which must be 0
                                              !! at the top and bottom [H Z T-1 ~> m2 s-1 or Pa s]
  real, dimension(nz+1), intent(out) :: kappa !< The updated diffusivity [H Z T-1 ~> m2 s-1 or Pa s]
  type(shear_adjust_CS), intent(in)  :: CS    !< The control structure for this module
  type(verticalGrid_type), intent(in) :: GV   !< The ocean's vertical grid structure
  type(unit_scale_type), intent(in)  :: US    !< A dimensional unit scaling type

  ! Local variables
  real, dimension(nz) :: &
    u, v, &     ! The projected velocities [L T-1 ~> m s-1]
    T, Sal, &   ! The projected temperatures [C ~> degC] and salinities [S ~> ppt]
    c1          ! A variable used by the tridiagonal solver [nondim]
  real, dimension(nz+1) :: &
    N2, S2, &   ! The projected squared buoyancy frequency and shear [T-2 ~> s-2]
    dz_mix, &   ! The thickness of the contiguous mixing region up to and including an interface [Z ~> m]
    dz_top      ! The distance from an interface to the top of the column [Z ~> m]
  real :: a_above, a_below ! The coupling across the interfaces above and below a
                ! layer over a timestep [H ~> m or kg m-2]
  real :: b1    ! The inverse of the pivot in the tridiagonal equations [H-1 ~> m-1 or m2 kg-1]
  real :: bd1   ! A term in the denominator of b1 [H ~> m or kg m-2]
  real :: d1    ! 1 - c1 in the tridiagonal equations [nondim]
  real :: dz_int  ! The distance between the centers of the layers around an interface [Z ~> m]
  real :: dz_run  ! The thickness of the contiguous mixing region around an interface [Z ~> m]
  real :: dz_run_below ! The value of dz_run at the interface below [Z ~> m]
  real :: dz_bot  ! The distance from an interface to the bottom of the column [Z ~> m]
  real :: L_mix   ! The length scale that sets the bound on the diffusivity [Z ~> m]
  real :: Z_to_H  ! The conversion from geometric to layer thickness units at an
                  ! interface [H Z-1 ~> nondim or kg m-3]
  real :: kappa_max ! The upper bound on the diffusivity [H Z T-1 ~> m2 s-1 or Pa s]
  real :: kappa_grid ! The diffusivity that would halve the differences across an isolated interface
                  ! in a timestep [H Z T-1 ~> m2 s-1 or Pa s]
  integer :: k

  ! Diffuse the initial state for a timestep with kappa_in and no fluxes through the top or bottom.
  a_above = 0.0 ; d1 = 0.0
  do k=1,nz
    a_below = 0.0
    if (k<nz) a_below = (2.0*dt*kappa_in(K+1)) / (dz(k) + dz(k+1))
    bd1 = h(k) + d1*a_above
    b1 = 1.0 / (bd1 + a_below)
    d1 = bd1 * b1 ; c1(k) = a_below * b1
    if (k==1) then
      u(k) = b1*hu(k) ; v(k) = b1*hv(k) ; T(k) = b1*hT(k) ; Sal(k) = b1*hS(k)
    else
      u(k) = b1 * (hu(k) + a_above*u(k-1)) ; v(k) = b1 * (hv(k) + a_above*v(k-1))
      T(k) = b1 * (hT(k) + a_above*T(k-1)) ; Sal(k) = b1 * (hS(k) + a_above*Sal(k-1))
    endif
    a_above = a_below
  enddo
  do k=nz-1,1,-1
    u(k) = u(k) + c1(k)*u(k+1) ; v(k) = v(k) + c1(k)*v(k+1)
    T(k) = T(k) + c1(k)*T(k+1) ; Sal(k) = Sal(k) + c1(k)*Sal(k+1)
  enddo

  call find_N2_S2(nz, dz, u, v, T, Sal, dbuoy_dT, dbuoy_dS, US, N2, S2)

  ! Find the thickness of each contiguous region of interfaces that are unstable or already mixing.
  dz_mix(1) = 0.0 ; dz_top(1) = 0.0
  do K=2,nz
    dz_top(K) = dz_top(K-1) + dz(k-1)
    if ((N2(K) < CS%Ri_marginal*S2(K)) .or. (kappa_in(K) > 0.0)) then
      dz_mix(K) = dz_mix(K-1) + 0.5*(dz(k-1) + dz(k))
    else
      dz_mix(K) = 0.0
    endif
  enddo

  kappa(1) = 0.0 ; kappa(nz+1) = 0.0
  dz_run_below = 0.0 ; dz_bot = 0.0
  do K=nz,2,-1
    dz_bot = dz_bot + dz(k)
    dz_int = 0.5*(dz(k-1) + dz(k))
    dz_run = dz_mix(K)
    if ((dz_run > 0.0) .and. (dz_run_below > 0.0)) dz_run = dz_run_below
    dz_run_below = dz_run

    if (S2(K) > 0.0) then
      Z_to_H = GV%Z_to_H
      if (.not.GV%Boussinesq) Z_to_H = (h(k-1) + h(k)) / (dz(k-1) + dz(k))
      L_mix = min(max(dz_run, dz_int), dz_top(K), dz_bot)
      kappa_max = (CS%rate_coef * sqrt(S2(K))) * (Z_to_H * (L_mix*L_mix))
      if (N2(K) > 0.0) then
        !   Diffusing an isolated interface divides its jumps by (1 + kappa/kappa_grid) and multiplies its
        ! Richardson number by the same factor.  The projected state already includes kappa_in.
        kappa_grid = (dz_int * (h(k-1)*h(k))) / (dt * (h(k-1) + h(k)))
        kappa(K) = max(0.0, min(((CS%Ri_marginal*S2(K)) * (kappa_grid + kappa_in(K))) / N2(K) - kappa_grid, &
                                kappa_max))
      else ! No diffusivity can take this interface to the marginal Richardson number.
        kappa(K) = kappa_max
      endif
    else
      kappa(K) = 0.0
    endif
  enddo

end subroutine adjust_kappa


!> Find the squared buoyancy frequency and shear at the interior interfaces of a column
subroutine find_N2_S2(nz, dz, u, v, T, Sal, dbuoy_dT, dbuoy_dS, US, N2, S2)
  integer,               intent(in)  :: nz  !< The number of layers
  real, dimension(nz),   intent(in)  :: dz  !< Geometric layer thicknesses [Z ~> m]
  real, dimension(nz),   intent(in)  :: u   !< Zonal velocity [L T-1 ~> m s-1]
  real, dimension(nz),   intent(in)  :: v   !< Meridional velocity [L T-1 ~> m s-1]
  real, dimension(nz),   intent(in)  :: T   !< Temperature [C ~> degC]
  real, dimension(nz),   intent(in)  :: Sal !< Salinity [S ~> ppt]
  real, dimension(nz+1), intent(in)  :: dbuoy_dT !< The partial derivative of buoyancy with
                                            !! temperature [Z T-2 C-1 ~> m s-2 degC-1]
  real, dimension(nz+1), intent(in)  :: dbuoy_dS !< The partial derivative of buoyancy with
                                            !! salinity [Z T-2 S-1 ~> m s-2 ppt-1]
  type(unit_scale_type), intent(in)  :: US  !< A dimensional unit scaling type
  real, dimension(nz+1), intent(inout) :: N2 !< The squared buoyancy frequency, which may be
                                            !! negative [T-2 ~> s-2]
  real, dimension(nz+1), intent(inout) :: S2 !< The squared shear [T-2 ~> s-2]

  ! Local variables
  real :: I_dz_int ! The inverse of the distance between layer centers [Z-1 ~> m-1]
  integer :: k

  do K=2,nz
    I_dz_int = 2.0 / (dz(k-1) + dz(k))
    S2(K) = (((u(k)-u(k-1))**2) + ((v(k)-v(k-1))**2)) * (US%L_to_Z*I_dz_int)**2
    N2(K) = I_dz_int * ((dbuoy_dT(K) * (T(k-1)-T(k))) + (dbuoy_dS(K) * (Sal(k-1)-Sal(k))))
  enddo

end subroutine find_N2_S2


!> Find the partial derivatives of buoyancy with temperature and salinity at interior interfaces, or
!! with density (returned via dbuoy_dT) if temperature and salinity are not state variables
subroutine find_buoyancy_derivs(nz, h, T, Sal, surface_pres, tv, GV, US, dbuoy_dT, dbuoy_dS)
  integer,               intent(in)  :: nz  !< The number of layers
  real, dimension(nz),   intent(in)  :: h   !< Layer thicknesses [H ~> m or kg m-2]
  real, dimension(nz),   intent(in)  :: T   !< Temperature [C ~> degC] or density [R ~> kg m-3]
  real, dimension(nz),   intent(in)  :: Sal !< Salinity [S ~> ppt]
  real,                  intent(in)  :: surface_pres !< The top surface pressure [R L2 T-2 ~> Pa]
  type(thermo_var_ptrs), intent(in)  :: tv  !< A structure containing pointers to any available
                                            !! thermodynamic fields.  Absent fields have NULL ptrs.
  type(verticalGrid_type), intent(in) :: GV !< The ocean's vertical grid structure
  type(unit_scale_type), intent(in)  :: US  !< A dimensional unit scaling type
  real, dimension(nz+1), intent(inout) :: dbuoy_dT !< The partial derivative of buoyancy with
                                            !! temperature [Z T-2 C-1 ~> m s-2 degC-1] or
                                            !! density [Z T-2 R-1 ~> m4 kg-1 s-2]
  real, dimension(nz+1), intent(inout) :: dbuoy_dS !< The partial derivative of buoyancy with
                                            !! salinity [Z T-2 S-1 ~> m s-2 ppt-1]

  ! Local variables
  real, dimension(nz+1) :: &
    pressure, & ! The pressure at an interface [R L2 T-2 ~> Pa]
    T_int, &    ! The temperature interpolated to an interface [C ~> degC]
    Sal_int, &  ! The salinity interpolated to an interface [S ~> ppt]
    dSpV_dT, &  ! The partial derivative of specific volume with temperature [R-1 C-1 ~> m3 kg-1 degC-1]
    dSpV_dS, &  ! The partial derivative of specific volume with salinity [R-1 S-1 ~> m3 kg-1 ppt-1]
    rho_int     ! The in situ density at an interface [R ~> kg m-3]
  real :: H_to_pres ! A conversion factor from H to pressure, Rho_0 times g in Boussinesq
                ! mode, or just g when non-Boussinesq [R L2 T-2 H-1 ~> kg m-2 s-2 or m s-2]
  real :: g_Rho0 ! A rescaled version of g/Rho_0 [Z R-1 T-2 ~> m4 kg-1 s-2]
  integer :: k

  g_Rho0 = GV%g_Earth_rho_Bous * US%L_to_Z**2

  if (associated(tv%T)) then
    H_to_pres = GV%H_to_RZ * GV%g_Earth
    pressure(1) = surface_pres
    do K=2,nz
      pressure(K) = pressure(K-1) + H_to_pres*h(k-1)
      T_int(K) = 0.5*(T(k-1) + T(k))
      Sal_int(K) = 0.5*(Sal(k-1) + Sal(k))
    enddo
    if (GV%Boussinesq .or. GV%semi_Boussinesq) then
      call calculate_density_derivs(T_int, Sal_int, pressure, dbuoy_dT, dbuoy_dS, &
                                    tv%eqn_of_state, (/2,nz/), scale=-g_Rho0)
    else
      call calculate_specific_vol_derivs(T_int, Sal_int, pressure, dSpV_dT, dSpV_dS, &
                                    tv%eqn_of_state, (/2,nz/))
      call calculate_density(T_int, Sal_int, pressure, rho_int, tv%eqn_of_state, (/2,nz/))
      do K=2,nz
        dbuoy_dT(K) = GV%g_Earth_Z_T2 * (rho_int(K) * dSpV_dT(K))
        dbuoy_dS(K) = GV%g_Earth_Z_T2 * (rho_int(K) * dSpV_dS(K))
      enddo
    endif
  elseif (GV%Boussinesq .or. GV%semi_Boussinesq) then
    do K=2,nz ; dbuoy_dT(K) = -g_Rho0 ; dbuoy_dS(K) = 0.0 ; enddo
  else
    ! In this case T is the target density of the layers.
    do K=2,nz
      dbuoy_dT(K) = -GV%g_Earth_Z_T2 / (0.5*(T(k-1) + T(k)))
      dbuoy_dS(K) = 0.0
    enddo
  endif

end subroutine find_buoyancy_derivs


!> Read the parameters of the cascade shear adjustment.  Returns true if it is to be used.
logical function shear_adjust_init(param_file, CS, use_shear_mixing)
  type(param_file_type), intent(in)    :: param_file !< A structure to parse for run-time parameters
  type(shear_adjust_CS), intent(inout) :: CS         !< The control structure for this module
  logical,               intent(in)    :: use_shear_mixing !< If false, there is no shear mixing, so
                                                     !! this module can not be used.

  ! Local variables
  ! This include declares and sets the variable "version".
# include "version_variable.h"
  character(len=40)  :: mdl = "MOM_shear_adjust"  ! This module's name.

  shear_adjust_init = .false.
  if (use_shear_mixing) &
    call get_param(param_file, mdl, "USE_SHEAR_ADJUST", shear_adjust_init, default=.false., do_not_log=.true.)
  call log_version(param_file, mdl, version, &
                 "Shear-driven mixing by a cascade of adjustments to a marginal Richardson number", &
                 all_default=.not.shear_adjust_init)
  call get_param(param_file, mdl, "USE_SHEAR_ADJUST", shear_adjust_init, &
                 "If true, find the shear-driven diffusivity by a cascade of closed-form adjustments "//&
                 "to a marginal Richardson number with a fixed cost, instead of with the iterative "//&
                 "solver of Jackson et al. (2008).  This is only used if USE_JACKSON_PARAM is true, "//&
                 "and it uses the settings there for where the calculations are done "//&
                 "(VERTEX_SHEAR), the treatment of massless layers and PRANDTL_TURB.", &
                 default=.false., do_not_log=.not.use_shear_mixing)
  shear_adjust_init = shear_adjust_init .and. use_shear_mixing

  call get_param(param_file, mdl, "SHEAR_ADJUST_RI_MARGINAL", CS%Ri_marginal, &
                 "The marginal gradient Richardson number to which unstable interfaces are restored "//&
                 "at the end of a timestep by the cascade shear adjustment.", &
                 units="nondim", default=0.25, do_not_log=.not.shear_adjust_init)
  call get_param(param_file, mdl, "SHEAR_ADJUST_RATE_COEF", CS%rate_coef, &
                 "The coefficient of the shear times the squared thickness of the mixing region in "//&
                 "the upper bound on the diffusivity from the cascade shear adjustment.", &
                 units="nondim", default=0.089, do_not_log=.not.shear_adjust_init)
  call get_param(param_file, mdl, "SHEAR_ADJUST_COARSEST_FACTOR", CS%coarsest_factor, &
                 "The number of layers that are merged on the coarsest grid of the cascade shear "//&
                 "adjustment, which must be a power of 2.", &
                 default=8, do_not_log=.not.shear_adjust_init)
  if (.not.shear_adjust_init) return

  if (CS%Ri_marginal <= 0.0) call MOM_error(FATAL, "MOM_shear_adjust.F90, shear_adjust_init: "//&
                 "SHEAR_ADJUST_RI_MARGINAL must be positive.")
  if (CS%rate_coef <= 0.0) call MOM_error(FATAL, "MOM_shear_adjust.F90, shear_adjust_init: "//&
                 "SHEAR_ADJUST_RATE_COEF must be positive.")
  if (CS%coarsest_factor < 1) then
    call MOM_error(FATAL, "MOM_shear_adjust.F90, shear_adjust_init: "//&
                 "SHEAR_ADJUST_COARSEST_FACTOR must be a positive power of 2.")
  elseif (popcnt(CS%coarsest_factor) /= 1) then
    call MOM_error(FATAL, "MOM_shear_adjust.F90, shear_adjust_init: "//&
                 "SHEAR_ADJUST_COARSEST_FACTOR must be a power of 2.")
  endif

end function shear_adjust_init

!> Unit tests of the cascade shear adjustment.  Returns true if any test fails.
logical function shear_adjust_unit_tests(verbose)
  logical, intent(in) :: verbose !< If true, write results to stdout

  ! Local variables
  integer, parameter :: nz_t = 96 ! The number of layers in the tanh profile
  integer, parameter :: nz_o = 50 ! The number of layers in the overflow profile
  ! The reference diffusivities were calculated in extended precision with an independent code.
  real, parameter :: kappa_tanh(25) = (/ &    ! Values at interfaces 35 to 59 of the tanh profile [m2 s-1]
        1.20533384279511327e-03, 4.04573460199862765e-03, 8.53846134003848588e-03, 1.45204517665179552e-02, &
        2.16273219071997543e-02, 2.95307388567901015e-02, 3.78389168650489077e-02, 4.60962313051919426e-02, &
        5.37883790737841011e-02, 6.03718847802374378e-02, 6.53261019472168858e-02, 6.82225710626613024e-02, &
        6.87983264045044646e-02, 6.70059883299339437e-02, 6.30239834306222518e-02, 5.72192879173468866e-02, &
        5.00809939465242937e-02, 4.21454348401806567e-02, 3.39358035318916007e-02, 2.59233798679546525e-02, &
        1.85089970935639024e-02, 1.20247063020404339e-02, 6.73270428582828893e-03, 2.91106102433381052e-03, &
        6.55652186678715512e-04 /)
  real, parameter :: kappa_overflow(2) = (/ & ! Values at interfaces 45 and 46 of the overflow profile [m2 s-1]
        5.07139908284883409e-02, 5.16192962123182206e-02 /)
  real, dimension(nz_t) :: h, u, v, T, S  ! Thicknesses [m], velocities [m s-1], temperatures [degC]
                                          ! and salinities [ppt], from the top down
  real, dimension(nz_t+1) :: kappa_true   ! The expected diffusivity [m2 s-1]
  real :: z    ! Height above the bottom [m]
  real :: prof ! The shape of a profile [nondim]
  type(verticalGrid_type) :: GV
  type(unit_scale_type), pointer :: US => NULL()
  type(thermo_var_ptrs) :: tv
  type(shear_adjust_CS) :: CS
  type(testing) :: test
  integer :: k

  call test%set(verbose=verbose)

  call unit_no_scaling_init(US)
  GV%Boussinesq = .true. ; GV%semi_Boussinesq = .true.
  GV%Rho0 = 1025.0 ; GV%g_Earth = 9.80665 ; GV%g_Earth_Z_T2 = GV%g_Earth
  GV%g_Earth_rho_Bous = GV%g_Earth / GV%Rho0
  GV%H_to_RZ = GV%Rho0 ; GV%Z_to_H = 1.0 ; GV%H_to_Z = 1.0
  allocate(tv%T(1,1,1), source=0.0) ! This is only used to indicate that temperature is a state variable.
  allocate(tv%eqn_of_state)
  call EOS_manual_init(tv%eqn_of_state, form_of_EOS=EOS_LINEAR, Rho_T0_S0=GV%Rho0, &
                       dRho_dT=-2.0e-4*GV%Rho0, dRho_dS=7.6e-4*GV%Rho0, dRho_dp=0.0)
  CS%Ri_marginal = 0.25 ; CS%rate_coef = 0.089 ; CS%coarsest_factor = 8

  ! A free shear layer that is well resolved by 1 m layers
  do k=1,nz_t
    z = real(nz_t - k) + 0.5
    prof = tanh((z - 50.3) / 6.0)
    h(k) = 1.0 ; u(k) = 0.2*prof ; v(k) = 0.0 ; T(k) = 10.0 + 0.34*prof ; S(k) = 35.0
  enddo
  kappa_true(:) = 0.0 ; kappa_true(35:59) = kappa_tanh(:)
  call test_column(nz_t, 600.0, kappa_true, 'Free shear layer')
  kappa_true(:) = 0.0
  call test_column(nz_t, 600.0, kappa_true, 'Stable shear layer', T_fac=10.0)

  ! A salty bottom current, with 20 m layers, shear in both directions and stratification by T and S
  do k=1,nz_o
    z = 20.0*(real(nz_o - k) + 0.5)
    prof = tanh((z - 110.0) / 20.0)
    h(k) = 20.0 ; u(k) = 0.25*(1.0 - prof) ; v(k) = 0.1*(1.0 - prof)
    T(k) = 6.0 + 0.0005*max(0.0, z - 100.0) ; S(k) = 35.0 - 0.06*prof
  enddo
  kappa_true(:) = 0.0 ; kappa_true(45:46) = kappa_overflow(:)
  call test_column(nz_o, 3600.0, kappa_true, 'Overflow')

  ! With just two layers, the full implicit step must end at the marginal Richardson number.
  h(1:2) = (/ 50.0, 30.0 /) ; u(1:2) = (/ 0.4, 0.0 /) ; v(1:2) = (/ 0.3, 0.0 /) ; S(1:2) = 35.0
  T(2) = 10.0 ; T(1) = T(2) + (0.1*0.25) / (40.0 * (2.0e-4*GV%g_Earth))
  ! The differences are reduced by a factor of 0.25 / 0.1 = 2.5 = 1 + kappa / kappa_grid.
  kappa_true(1:3) = (/ 0.0, 1.5 * ((40.0 * (50.0*30.0)) / (7200.0 * (50.0 + 30.0))), 0.0 /)
  call test_column(2, 7200.0, kappa_true, 'Isolated interface')

  shear_adjust_unit_tests = test%summarize('shear_adjust_unit_tests')

  deallocate(tv%T, tv%eqn_of_state, US)

contains

  !> Find the diffusivity for the profiles in the parent function and compare it with the right answer
  subroutine test_column(nz, dt, kappa_expected, label, T_fac)
    integer,          intent(in) :: nz !< The number of layers
    real,             intent(in) :: dt !< The timestep [s]
    real,             intent(in) :: kappa_expected(nz+1) !< The right answer [m2 s-1]
    character(len=*), intent(in) :: label !< The name of this test
    real, optional,   intent(in) :: T_fac !< A factor by which to increase the stratification [nondim]

    ! Local variables
    real, dimension(nz) :: hT ! Temperature times thickness [degC m]
    real, dimension(nz+1) :: kappa, N2, S2 ! The diffusivity [m2 s-1] and squared buoyancy frequency
                              ! and shear [s-2]

    GV%ke = nz
    hT(:) = h(1:nz)*T(1:nz) ; if (present(T_fac)) hT(:) = T_fac*hT(:)
    call shear_adjust_column(kappa, dt, nz, 0.0, h(1:nz), h(1:nz), h(1:nz)*u(1:nz), h(1:nz)*v(1:nz), &
                             hT, h(1:nz)*S(1:nz), N2, S2, tv, CS, GV, US)
    call test%real_arr(nz+1, kappa, kappa_expected, label, tol=1.0e-12)
  end subroutine test_column

end function shear_adjust_unit_tests

!> \namespace mom_shear_adjust
!!
!!   This module finds the diapycnal diffusivity that is driven by resolved shears.  It is an
!! alternative to the iterative column solver in MOM_kappa_shear, which supplies the columns with
!! any massless layers already merged and which passes the results to the rest of the model.
!!
!!   As in Jackson, Hallberg and Legg (JPO, 2008), mixing starts where the gradient Richardson
!! number is subcritical, is proportional to the shear, and stops where the flow is marginally
!! stable.  Here this is expressed as the diffusivity that takes an interface to a marginal
!! Richardson number, \f$ Ri_m \f$, by the end of an implicit timestep.  An isolated interface
!! between layers of thickness \f$ h_a \f$ and \f$ h_b \f$, with their centers separated by
!! \f$ \delta z \f$, has its differences divided by \f$ 1 + \kappa / \kappa_g \f$, with
!! \f[
!!    \kappa_g = \frac{\delta z \, h_a h_b}{\Delta t \, (h_a + h_b)} .
!! \f]
!! If the state projected with a diffusivity \f$ \kappa_0 \f$ has shear \f$ S \f$ and buoyancy
!! frequency \f$ N \f$, the diffusivity that gives \f$ Ri_m \f$ is
!! \f[
!!    \kappa = \min \left( \frac{Ri_m S^2}{N^2} (\kappa_g + \kappa_0) - \kappa_g ,
!!                         \; c_r S L^2 \right)
!! \f]
!! or 0 if this is negative.  \f$ L \f$ is the thickness of the contiguous region of interfaces
!! that are unstable or already mixing, but no more than the distance to the top or the bottom.
!!
!!   This is applied once on each of a fixed sequence of grids, in which groups of
!! SHEAR_ADJUST_COARSEST_FACTOR, ..., 4, 2, 1 and 1 layers are merged, each starting from the
!! diffusivity of the grid before.  There is no iteration to convergence, and no information is
!! retained between timesteps.  Turbulent kinetic energy is not calculated.

end module MOM_shear_adjust
