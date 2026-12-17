! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Shared setup and hand calculations for the tests of the diapycnal mixing energy requirement calculation in
!! MOM_diapyc_energy_req.
!!
!! The tests use a linear equation of state, rho = 1000 - 0.2 T + 0.8 S, and columns of equal layers that are
!! 100 m thick.  When the diffusivity is non-zero at a single interior interface, the implicit diffusion mixes only
!! the two layers next to that interface, whatever the position of the interface in the column, and the energy
!! that is required has a closed form that is found here by hand: with c = Kd dt / h**2 the temperatures and
!! salinities change by -/+ f times their differences, with f = c / (1 + 2 c), and the change in potential energy
!! is the sum over the two layers of the mass, times the pressure at the center of the layer, times the change in
!! specific volume, with the column height correction of the module when it is not scaled away.  Inputs are given
!! in MKS units and converted with the unit scaling and the vertical grid of the test fixture, and results are
!! returned in MKS units, so that running the tests with dimensional rescaling tests dimensional consistency.
module MOM_diapyc_energy_req_test_utils

use MOM_diapyc_energy_req, only : diapyc_energy_req_CS, diapyc_energy_req_calc
use MOM_EOS, only : EOS_type
use MOM_test_fixture, only : test_fixture_type
use MOM_variables, only : thermo_var_ptrs

implicit none ; private

public :: pair_energy, column_energy

real, parameter, public :: dz_m = 100.0 !< The thickness of each layer [m]
real, parameter, public :: dt_s = 1800.0 !< The time step used for the tests [s]
real, parameter, public :: drho_dT = -0.2 !< The derivative of density with temperature of the linear EOS
                                          !! [kg m-3 degC-1]
real, parameter, public :: drho_dS = 0.8 !< The derivative of density with salinity of the linear EOS
                                         !! [kg m-3 ppt-1]
real, parameter, public :: rho_ref = 1000.0 !< The density of the linear EOS at zero temperature and salinity
                                            !! [kg m-3]

contains

!> The rate of energy use [W m-2] for diffusion at the interface below layer m_lay of a column of equal layers,
!! from a hand calculation of the mixing of layer m_lay and the layer below it.  The column height correction is
!! scaled by ht_scale, as it is by ENERGY_REQ_COL_HT_SCALING.
real function pair_energy(fx, m_lay, Ta, Sa, Tb, Sb, Kd, ht_scale)
  type(test_fixture_type), intent(in) :: fx !< The model setup
  integer,                 intent(in) :: m_lay !< The layer above the interface
  real,                    intent(in) :: Ta !< The temperature of the upper layer [degC]
  real,                    intent(in) :: Sa !< The salinity of the upper layer [ppt]
  real,                    intent(in) :: Tb !< The temperature of the lower layer [degC]
  real,                    intent(in) :: Sb !< The salinity of the lower layer [ppt]
  real,                    intent(in) :: Kd !< The diffusivity at the interface [m2 s-1]
  real,                    intent(in) :: ht_scale !< The scaling of the column height correction [nondim]
  ! Local variables
  real :: c, f ! The diffusive coupling Kd dt / dz**2 and its implicit mixing fraction c/(1+2c) [nondim]
  real :: rho_a, rho_b ! The densities of the two layers [kg m-3]
  real :: mass, pa, pb, p_int ! The mass of a layer [kg m-2] and the pressures at layer centers and the interface [Pa]
  real :: g_rho ! The gravitational acceleration times the Boussinesq reference density [Pa m-1]
  real :: dTa, dTb ! The changes in temperature of the two layers [degC]
  real :: dSa, dSb ! The changes in salinity of the two layers [ppt]
  real :: dsv_a, dsv_b ! The changes in specific volume of the two layers [m3 kg-1]
  real :: PE, ht_chg ! The potential energy change [J m-2] and the scaled column height change [m]

  g_rho = (fx%GV%g_Earth * (fx%US%L_to_m**2 * fx%US%m_to_Z * fx%US%s_to_T**2)) * (fx%GV%Rho0 * fx%US%R_to_kg_m3)
  c = (Kd * dt_s) / dz_m**2
  f = c / (1.0 + 2.0 * c)
  dTa = -f * (Ta - Tb) ; dTb = f * (Ta - Tb)
  dSa = -f * (Sa - Sb) ; dSb = f * (Sa - Sb)
  rho_a = (rho_ref + drho_dT * Ta) + drho_dS * Sa
  rho_b = (rho_ref + drho_dT * Tb) + drho_dS * Sb
  dsv_a = (-drho_dT / rho_a**2) * dTa + (-drho_dS / rho_a**2) * dSa
  dsv_b = (-drho_dT / rho_b**2) * dTb + (-drho_dS / rho_b**2) * dSb
  mass = fx%GV%Rho0 * fx%US%R_to_kg_m3 * dz_m
  pa = g_rho * ((real(m_lay) - 0.5) * dz_m)
  pb = g_rho * ((real(m_lay) + 0.5) * dz_m)
  p_int = g_rho * (real(m_lay) * dz_m)
  PE = mass * (pa * dsv_a + pb * dsv_b)
  ht_chg = ht_scale * mass * (dsv_a + dsv_b)
  if (ht_chg < 0.0) PE = PE - p_int * ht_chg
  pair_energy = PE / dt_s
end function pair_energy

!> Call the energy requirement calculation for a column of the vertical grid of the model setup, with layers of
!! dz_m thickness and the temperatures T_m [degC] and salinities S_m [ppt], or 35 ppt if S_m is absent, and return
!! the rate of energy use [W m-2].  The diffusivity [m2 s-1] is given at the interfaces.  If may_print is present
!! and true, the module posts its diagnostics of the column.
real function column_energy(fx, EOS, CS, T_m, Kd_m2s, S_m, may_print)
  type(test_fixture_type),    intent(in)    :: fx !< The model setup
  type(EOS_type), target,     intent(in)    :: EOS !< The equation of state
  type(diapyc_energy_req_CS), pointer       :: CS !< The control structure of the module
  real,                       intent(in)    :: T_m(:) !< The layer temperatures [degC]
  real,                       intent(in)    :: Kd_m2s(:) !< The diffusivity at the interfaces [m2 s-1]
  real,             optional, intent(in)    :: S_m(:) !< The layer salinities [ppt], 35 ppt if absent
  logical,          optional, intent(in)    :: may_print !< If present and true, post the diagnostics
  ! Local variables
  type(thermo_var_ptrs) :: tv ! The thermodynamic state
  real :: T(size(T_m)) ! The layer temperatures [C ~> degC]
  real :: S(size(T_m)) ! The layer salinities [S ~> ppt]
  real :: h(size(T_m)) ! The layer thicknesses [H ~> m or kg m-2]
  real :: dz(size(T_m)) ! The vertical distances across the layers [Z ~> m]
  real :: Kd(size(Kd_m2s)) ! The diffusivity [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real :: energy ! The rate of energy use [R Z L2 T-3 ~> W m-2]

  tv%eqn_of_state => EOS
  T(:) = T_m(:) * fx%US%degC_to_C
  if (present(S_m)) then
    S(:) = S_m(:) * fx%US%ppt_to_S
  else
    S(:) = 35.0 * fx%US%ppt_to_S
  endif
  h(:) = dz_m * fx%GV%m_to_H ; dz(:) = dz_m * fx%US%m_to_Z
  Kd(:) = Kd_m2s(:) * fx%GV%m2_s_to_HZ_T
  call diapyc_energy_req_calc(h, dz, T, S, Kd, energy, dt_s * fx%US%s_to_T, tv, fx%G, fx%GV, fx%US, &
                              may_print=may_print, CS=CS)
  column_energy = energy * (fx%US%RZ_to_kg_m2 * fx%US%L_T_to_m_s**2 * fx%US%s_to_T)
end function column_energy

end module MOM_diapyc_energy_req_test_utils
