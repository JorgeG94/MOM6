! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Tests of MOM_variables: the arrays that allocate_surface_state allocates for each combination of options, with
!! their bounds and the tracer fields that are spawned from the gas fields, the rotation of a surface state by
!! quarter turns of the grid and back, the checksums of the thermodynamic variables and the allocation of a
!! BT_cont_type.
!!
!! A counterclockwise quarter turn of the grid moves the array element (i, j) of an m by n array to the position
!! (n+1-j, i) of the rotated array, so that the rotated array holds the element in(j, n+1-i) at (i, j) for one turn,
!! in(m+1-i, n+1-j) for two turns and in(m+1-j, i) for three.  The components of a vector (u, v) become (-v, u) for
!! each turn, so that the rotated u is -v, -u and v rotated as arrays for one, two and three turns, and the rotated v
!! is u, -v and -u.  The tracer fields of the coupler are never rotated.
!!
!! Two drivers run tests that fail on purpose until known bugs are fixed:
!! - test_MOM_variables_release (collect_release_tests) fails until #27 is fixed: deallocate_surface_state does
!!   not release the frazil and the ice shelf stresses.
!! - test_MOM_variables_fco2 (collect_fco2_tests) fails until #408 is fixed: rotate_surface_state
!!   neither allocates nor rotates the CO2 flux of MARBL.
module MOM_variables_tests

use iso_fortran_env, only : error_unit
use MOM_coupler_types, only : coupler_1d_bc_type, coupler_type_destructor, coupler_type_initialized
use MOM_domains, only : clone_MOM_domain
use MOM_grid, only : ocean_grid_type, MOM_grid_init, MOM_grid_end
use MOM_hor_index, only : hor_index_type, rotate_hor_index
use MOM_test_fixture, only : test_fixture_type, test_fixture_init, test_fixture_end
use MOM_testdrive_utils, only : check, check_real, check_real_array, check_int_array, remove_file, to_string
use MOM_unit_scaling, only : unit_scale_type
use MOM_variables, only : surface, allocate_surface_state, deallocate_surface_state, rotate_surface_state
use MOM_variables, only : thermo_var_ptrs, MOM_thermovar_chksum
use MOM_variables, only : BT_cont_type, alloc_BT_cont_type, dealloc_BT_cont_type
use testdrive, only : error_type, new_unittest, unittest_type

implicit none ; private

public :: collect_tests, collect_release_tests, collect_fco2_tests

integer, parameter :: line_len = 200  !< The length of a line of output that is captured
integer, parameter :: max_lines = 50  !< The maximum number of lines of output that are captured
!> The file that receives the output of the checksums
character(len=*), parameter :: capture_file = "MOM_variables_tests_chksum.out"

contains

!> Collect all the tests in this suite that pass with the current code
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ &
    new_unittest("the arrays of a surface state follow the options", test_allocate), &
    new_unittest("the arrays of a surface state have the bounds of the grid", test_allocate_bounds), &
    new_unittest("the options of allocate_surface_state have their defaults and act alone", &
                 test_allocate_defaults), &
    new_unittest("the tracer fields of a surface state are spawned on the unrotated computational domain", &
                 test_allocate_gas), &
    new_unittest("a surface state without temperature is rotated by quarter turns and back", test_rotate_density), &
    new_unittest("a surface state with temperature is rotated by quarter turns and back", test_rotate_temperature), &
    new_unittest("MOM_thermovar_chksum writes the unscaled statistics of the associated fields", &
                 test_thermovar_chksum), &
    new_unittest("a BT_cont_type is allocated on the faces and deallocated", test_BT_cont) ]
end subroutine collect_tests

!> Collect the test of the release of every array of a surface state, which fails until #27 is fixed
subroutine collect_release_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("deallocate_surface_state releases every array (#27)", test_release) ]
end subroutine collect_release_tests

!> Collect the test of the rotation of the CO2 flux of MARBL, which fails until #408 is fixed
subroutine collect_fco2_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< Named tests

  tests = [ new_unittest("the CO2 flux of a surface state is rotated by quarter turns and back " // &
                         "(#408)", test_rotate_fco2) ]
end subroutine collect_fco2_tests

!> The arrays that are allocated depend on whether temperature is used (SST and SSS, and frazil unless omitted, or
!! else the surface density), on the integrals (mass, and heat and salt if there is temperature), the melt potential,
!! the ice shelf stresses and the CO2 flux of the tracers of MARBL.  The velocities and the mixed layer depth and
!! sea level are always allocated, a second call changes nothing, and deallocate_surface_state releases the arrays
!! (except those of #27, which test_release checks).
subroutine test_allocate(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(surface) :: s

  call test_fixture_init(fx, "variables_allocate")
  call allocate_surface_state(s, fx%G, use_temperature=.true., do_integrals=.true., use_meltpot=.true., &
                              use_iceshelves=.true., use_MARBL_tracers=.true.)
  call check(error, allocated(s%SST) .and. allocated(s%SSS) .and. allocated(s%frazil), .true., &
             more="temperature, salinity and frazil are allocated")
  call check(error, allocated(s%sfc_density), .false., more="there is no surface density with temperature")
  call check(error, allocated(s%ocean_mass) .and. allocated(s%ocean_heat) .and. allocated(s%ocean_salt), .true., &
             more="the integrals of mass, heat and salt are allocated")
  call check(error, allocated(s%melt_potential) .and. allocated(s%taux_shelf) .and. allocated(s%tauy_shelf) .and. &
             allocated(s%fco2), .true., more="the melt potential, ice shelf stresses and CO2 flux are allocated")
  call check(error, allocated(s%Hml) .and. allocated(s%sea_lev) .and. allocated(s%u) .and. allocated(s%v), .true., &
             more="the mixed layer depth, sea level and velocities are always allocated")
  call check(error, coupler_type_initialized(s%tr_fields), .false., &
             more="there are no tracer fields without gas fields or an input state")
  call check(error, s%arrays_allocated, .true., more="the state is marked as allocated")
  s%SST(:,:) = 3.0
  call allocate_surface_state(s, fx%G, use_temperature=.false.)
  call check_real(error, s%SST(fx%G%isc,fx%G%jsc), 3.0, thr=0.0, &
                  more="a second call does not change an allocated state")
  call check(error, allocated(s%sfc_density), .false., more="a second call allocates nothing")
  call deallocate_surface_state(s)
  call check(error, s%arrays_allocated, .false., more="the state is marked as released")
  call check(error, allocated(s%SST) .or. allocated(s%SSS) .or. allocated(s%Hml) .or. allocated(s%sea_lev) .or. &
             allocated(s%u) .or. allocated(s%v), .false., &
             more="the temperature, salinity, mixed layer depth, sea level and velocities are released")
  call check(error, allocated(s%melt_potential) .or. allocated(s%ocean_mass) .or. allocated(s%ocean_heat) .or. &
             allocated(s%ocean_salt) .or. allocated(s%fco2), .false., &
             more="the melt potential, the integrals and the CO2 flux are released")
  call release_leftovers(s)

  call allocate_surface_state(s, fx%G, use_temperature=.false., do_integrals=.true., omit_frazil=.true.)
  call check(error, allocated(s%sfc_density), .true., more="the surface density is allocated without temperature")
  call check(error, allocated(s%SST) .or. allocated(s%SSS) .or. allocated(s%frazil), .false., &
             more="there is no temperature, salinity or frazil without temperature")
  call check(error, allocated(s%ocean_mass), .true., more="the mass integral is allocated without temperature")
  call check(error, allocated(s%ocean_heat) .or. allocated(s%ocean_salt), .false., &
             more="there are no heat and salt integrals without temperature")
  call check(error, allocated(s%melt_potential) .or. allocated(s%taux_shelf) .or. allocated(s%tauy_shelf) .or. &
             allocated(s%fco2), .false., more="the optional arrays are not allocated by default")
  call deallocate_surface_state(s)
  call check(error, allocated(s%sfc_density), .false., more="the surface density is released")
  call release_leftovers(s)

  call allocate_surface_state(s, fx%G, use_temperature=.false., omit_frazil=.false.)
  call check(error, allocated(s%frazil), .false., more="there is no frazil without temperature")
  call deallocate_surface_state(s)
  call release_leftovers(s)

  call allocate_surface_state(s, fx%G, use_temperature=.true., do_integrals=.false., omit_frazil=.true.)
  call check(error, allocated(s%SST) .and. allocated(s%SSS), .true., more="SST and SSS are allocated")
  call check(error, allocated(s%frazil) .or. allocated(s%ocean_mass), .false., &
             more="frazil can be omitted and the integrals skipped")
  call deallocate_surface_state(s)
  call release_leftovers(s)

  ! The description of omit_frazil in allocate_surface_state says that frazil is not allocated if it is present and
  ! false, but it is not allocated if it is true, as its name and the callers in MOM.F90 have it (#409).
  call allocate_surface_state(s, fx%G, use_temperature=.true., omit_frazil=.false.)
  call check(error, allocated(s%frazil), .true., more="frazil is allocated with omit_frazil=.false.")
  call deallocate_surface_state(s)
  call release_leftovers(s)
  call test_fixture_end(fx)
end subroutine test_allocate

!> Every array of a surface state is allocated with the bounds of the data domain of the grid at its position:
!! the tracer points, the u-points of the symmetric memory (the velocity u and ice shelf stress taux) or the
!! v-points (the velocity v and ice shelf stress tauy).
subroutine test_allocate_bounds(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(surface) :: s
  integer :: h_lo(2), h_hi(2), u_lo(2), u_hi(2), v_lo(2), v_hi(2) ! The bounds of the arrays at each position

  call test_fixture_init(fx, "variables_bounds")
  associate (G => fx%G)
    h_lo = [G%isd, G%jsd] ; h_hi = [G%ied, G%jed]
    u_lo = [G%IsdB, G%jsd] ; u_hi = [G%IedB, G%jed]
    v_lo = [G%isd, G%JsdB] ; v_hi = [G%ied, G%JedB]
    call check(error, (G%IsdB /= G%isd) .and. (G%JsdB /= G%jsd), &
               more="the grid has symmetric memory, so that the faces have other bounds than the tracer points")
    call allocate_surface_state(s, G, use_temperature=.true., do_integrals=.true., use_meltpot=.true., &
                                use_iceshelves=.true., use_MARBL_tracers=.true.)
    call check_bounds(error, s%SST, h_lo, h_hi, "SST")
    call check_bounds(error, s%SSS, h_lo, h_hi, "SSS")
    call check_bounds(error, s%frazil, h_lo, h_hi, "frazil")
    call check_bounds(error, s%Hml, h_lo, h_hi, "Hml")
    call check_bounds(error, s%sea_lev, h_lo, h_hi, "sea_lev")
    call check_bounds(error, s%melt_potential, h_lo, h_hi, "melt_potential")
    call check_bounds(error, s%ocean_mass, h_lo, h_hi, "ocean_mass")
    call check_bounds(error, s%ocean_heat, h_lo, h_hi, "ocean_heat")
    call check_bounds(error, s%ocean_salt, h_lo, h_hi, "ocean_salt")
    call check_bounds(error, s%fco2, h_lo, h_hi, "fco2")
    call check_bounds(error, s%u, u_lo, u_hi, "u")
    call check_bounds(error, s%taux_shelf, u_lo, u_hi, "taux_shelf")
    call check_bounds(error, s%v, v_lo, v_hi, "v")
    call check_bounds(error, s%tauy_shelf, v_lo, v_hi, "tauy_shelf")
    call deallocate_surface_state(s)
    call release_leftovers(s)

    call allocate_surface_state(s, G, use_temperature=.false.)
    call check_bounds(error, s%sfc_density, h_lo, h_hi, "sfc_density")
    call deallocate_surface_state(s)
    call release_leftovers(s)
  end associate
  call test_fixture_end(fx)
end subroutine test_allocate_bounds

!> Without options, a surface state has temperature, frazil and the integrals, but not the melt potential, the ice
!! shelf stresses or the CO2 flux, and each of these three options allocates only its own arrays.
subroutine test_allocate_defaults(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(surface) :: s

  call test_fixture_init(fx, "variables_defaults")
  call allocate_surface_state(s, fx%G)
  call check(error, allocated(s%SST) .and. allocated(s%SSS), .true., more="temperature is used by default")
  call check(error, allocated(s%sfc_density), .false., more="there is no surface density by default")
  call check(error, allocated(s%frazil), .true., more="frazil is allocated by default")
  call check(error, allocated(s%ocean_mass) .and. allocated(s%ocean_heat) .and. allocated(s%ocean_salt), .true., &
             more="the integrals are allocated by default")
  call check(error, allocated(s%melt_potential) .or. allocated(s%taux_shelf) .or. allocated(s%tauy_shelf) .or. &
             allocated(s%fco2), .false., &
             more="the melt potential, ice shelf stresses and CO2 flux are not allocated by default")
  call deallocate_surface_state(s)
  call release_leftovers(s)

  call allocate_surface_state(s, fx%G, use_iceshelves=.true.)
  call check(error, allocated(s%taux_shelf) .and. allocated(s%tauy_shelf), .true., &
             more="the ice shelf stresses are allocated")
  call check(error, allocated(s%melt_potential) .or. allocated(s%fco2), .false., &
             more="the ice shelves alone allocate neither the melt potential nor the CO2 flux")
  call deallocate_surface_state(s)
  call release_leftovers(s)

  call allocate_surface_state(s, fx%G, use_meltpot=.true.)
  call check(error, allocated(s%melt_potential), .true., more="the melt potential is allocated")
  call check(error, allocated(s%taux_shelf) .or. allocated(s%tauy_shelf) .or. allocated(s%fco2), .false., &
             more="the melt potential alone allocates neither the ice shelf stresses nor the CO2 flux")
  call deallocate_surface_state(s)
  call release_leftovers(s)

  call allocate_surface_state(s, fx%G, use_MARBL_tracers=.true.)
  call check(error, allocated(s%fco2), .true., more="the CO2 flux is allocated")
  call check(error, allocated(s%melt_potential) .or. allocated(s%taux_shelf) .or. allocated(s%tauy_shelf), .false., &
             more="the CO2 flux alone allocates neither the melt potential nor the ice shelf stresses")
  call deallocate_surface_state(s)
  call release_leftovers(s)
  call test_fixture_end(fx)
end subroutine test_allocate_defaults

!> The tracer fields are spawned from the gas fields or, without them, from the tracer fields of an input state, on
!! the computational domain of the grid without halos, as the coupler indexes them.  With an odd number of turns the
!! grid is the rotated one, so the two directions are exchanged to give the computational domain of the unrotated
!! grid.  Without gas fields and an input state with tracer fields there are no tracer fields.
subroutine test_allocate_gas(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(coupler_1d_bc_type) :: gas
  type(surface) :: s, s_in, s_plain
  integer :: c_lo(2), c_hi(2) ! The bounds of the computational domain

  call test_fixture_init(fx, "variables_gas")
  c_lo = [fx%G%isc, fx%G%jsc] ; c_hi = [fx%G%iec, fx%G%jec]
  call check(error, (fx%G%isc /= fx%G%jsc) .or. (fx%G%iec /= fx%G%jec), &
             more="the computational domain is not square, so that exchanged directions can be told apart")
  call build_gas_fields(gas)

  call allocate_surface_state(s, fx%G, gas_fields_ocn=gas)
  call check_tr_bounds(error, s, c_lo, c_hi, "spawned from the gas fields")
  call deallocate_surface_state(s)
  call check(error, coupler_type_initialized(s%tr_fields), .false., more="the tracer fields are released")
  call release_leftovers(s)

  call allocate_surface_state(s, fx%G, gas_fields_ocn=gas, turns=2)
  call check_tr_bounds(error, s, c_lo, c_hi, "spawned from the gas fields with two turns")
  call deallocate_surface_state(s)
  call release_leftovers(s)

  call allocate_surface_state(s, fx%G, gas_fields_ocn=gas, turns=1)
  call check_tr_bounds(error, s, [c_lo(2), c_lo(1)], [c_hi(2), c_hi(1)], "spawned from the gas fields with one turn")
  call deallocate_surface_state(s)
  call release_leftovers(s)

  call allocate_surface_state(s_in, fx%G, gas_fields_ocn=gas)
  call allocate_surface_state(s, fx%G, sfc_state_in=s_in, turns=-1)
  call check_tr_bounds(error, s, [c_lo(2), c_lo(1)], [c_hi(2), c_hi(1)], &
                       "spawned from the input state with minus one turn")
  call deallocate_surface_state(s)
  call release_leftovers(s)
  call allocate_surface_state(s, fx%G, sfc_state_in=s_in)
  call check_tr_bounds(error, s, c_lo, c_hi, "spawned from the input state")
  call deallocate_surface_state(s)
  call release_leftovers(s)

  call allocate_surface_state(s_plain, fx%G)
  call allocate_surface_state(s, fx%G, sfc_state_in=s_plain)
  call check(error, coupler_type_initialized(s%tr_fields), .false., &
             more="there are no tracer fields from an input state without them")
  call deallocate_surface_state(s)
  call release_leftovers(s)

  call deallocate_surface_state(s_in) ; call release_leftovers(s_in)
  call deallocate_surface_state(s_plain) ; call release_leftovers(s_plain)
  call coupler_type_destructor(gas)
  call test_fixture_end(fx)
end subroutine test_allocate_gas

!> A surface state without temperature, with the integrals, the melt potential, ice shelf stresses and tracer
!! fields, is rotated by quarter turns and back, as check_rotations describes.
subroutine test_rotate_density(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx

  call test_fixture_init(fx, "variables_rotate")
  call check_rotations(error, fx, use_temp=.false., T_is_conT=.false., S_is_absS=.true.)
  call test_fixture_end(fx)
end subroutine test_rotate_density

!> A surface state with temperature, salinity, frazil, the heat and salt integrals and the other fields of
!! test_rotate_density is rotated by quarter turns and back, as check_rotations describes.
subroutine test_rotate_temperature(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx

  call test_fixture_init(fx, "variables_rotate_temp")
  call check_rotations(error, fx, use_temp=.true., T_is_conT=.true., S_is_absS=.false.)
  call test_fixture_end(fx)
end subroutine test_rotate_temperature

!> A surface state on the grid of the fixture, with the integrals, melt potential, ice shelf stresses and tracer
!! fields, and with or without temperature, whose fields are the distinct integers of pattern() at every point, is
!! rotated by one, two and three quarter turns onto a new state on a grid with the rotated horizontal indices.
!! Every scalar array and each component of the velocities and ice shelf stresses must be rotated as the
!! description of the module says, and the flags of the temperature and salinity types copied.  The tracer fields
!! must keep the shape and the values of the input.  Each rotated state is then rotated back with -turns into a
!! state on the grid of the fixture that is already allocated and filled with other values, as the model does at
!! the end of extract_surface_state, and that state must be the same as the input.  With temperature and the
!! integrals, rotate_surface_state rotates SSS twice (#409), which does not change the result.
subroutine check_rotations(error, fx, use_temp, T_is_conT, S_is_absS)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(test_fixture_type), intent(inout) :: fx !< The test fixture
  logical, intent(in) :: use_temp  !< If true, the state has temperature and salinity
  logical, intent(in) :: T_is_conT !< The flag for conservative temperature of the input state
  logical, intent(in) :: S_is_absS !< The flag for absolute salinity of the input state
  type(surface) :: s_in, s_out, s_back
  type(ocean_grid_type) :: G2 ! The rotated grid
  type(hor_index_type), target :: HI2 ! The rotated horizontal indices
  type(coupler_1d_bc_type) :: gas ! The gas fields that the tracer fields are spawned from
  character(len=:), allocatable :: lbl ! A label for the number of turns
  integer :: turns

  call build_gas_fields(gas)
  call allocate_surface_state(s_in, fx%G, use_temperature=use_temp, do_integrals=.true., use_meltpot=.true., &
                              use_iceshelves=.true., gas_fields_ocn=gas)
  call fill_state(s_in, 0)
  s_in%T_is_conT = T_is_conT ; s_in%S_is_absS = S_is_absS
  call check(error, allocated(s_in%frazil), use_temp, more="the input state has frazil with temperature")

  do turns=1,3
    lbl = " ("//to_string(turns)//" turns)"
    call rotate_hor_index(fx%G%HI, turns, HI2)
    call clone_MOM_domain(fx%G%Domain, G2%Domain)
    call MOM_grid_init(G2, fx%PF, HI=HI2)
    call rotate_surface_state(s_in, s_out, G2, turns)

    call check(error, allocated(s_out%SST), use_temp, more="the rotated state has SST as the input"//lbl)
    call check(error, allocated(s_out%sfc_density), .not.use_temp, &
               more="the rotated state has a surface density as the input"//lbl)
    if (use_temp) then
      call check_rot(error, s_out%SST, s_in%SST, turns, 1.0, "SST"//lbl)
      call check_rot(error, s_out%SSS, s_in%SSS, turns, 1.0, "SSS"//lbl)
      call check_rot(error, s_out%frazil, s_in%frazil, turns, 1.0, "frazil"//lbl)
      call check_rot(error, s_out%ocean_heat, s_in%ocean_heat, turns, 1.0, "ocean_heat"//lbl)
      call check_rot(error, s_out%ocean_salt, s_in%ocean_salt, turns, 1.0, "ocean_salt"//lbl)
    else
      call check_rot(error, s_out%sfc_density, s_in%sfc_density, turns, 1.0, "sfc_density"//lbl)
      call check(error, allocated(s_out%ocean_heat) .or. allocated(s_out%ocean_salt), .false., &
                 more="the rotated state has no heat and salt integrals without temperature"//lbl)
    endif
    call check_rot(error, s_out%Hml, s_in%Hml, turns, 1.0, "Hml"//lbl)
    call check_rot(error, s_out%sea_lev, s_in%sea_lev, turns, 1.0, "sea_lev"//lbl)
    call check_rot(error, s_out%melt_potential, s_in%melt_potential, turns, 1.0, "melt_potential"//lbl)
    call check_rot(error, s_out%ocean_mass, s_in%ocean_mass, turns, 1.0, "ocean_mass"//lbl)
    call check_vector_rot(error, s_out%u, s_out%v, s_in%u, s_in%v, turns, "velocity"//lbl)
    call check_vector_rot(error, s_out%taux_shelf, s_out%tauy_shelf, s_in%taux_shelf, s_in%tauy_shelf, turns, &
                          "ice shelf stress"//lbl)
    call check(error, s_out%T_is_conT, T_is_conT, more="the flag of conservative temperature is copied"//lbl)
    call check(error, s_out%S_is_absS, S_is_absS, more="the flag of absolute salinity is copied"//lbl)
    call check_tr_fields(error, s_out, s_in, "the tracer fields keep their shape and values"//lbl)

    call allocate_surface_state(s_back, fx%G, use_temperature=use_temp, do_integrals=.true., use_meltpot=.true., &
                                use_iceshelves=.true., gas_fields_ocn=gas)
    call fill_state(s_back, 30)
    s_back%T_is_conT = .not.T_is_conT ; s_back%S_is_absS = .not.S_is_absS
    call rotate_surface_state(s_out, s_back, fx%G, -turns)
    call check_same_state(error, s_back, s_in, "rotated back into an allocated state"//lbl)

    call deallocate_surface_state(s_back) ; call release_leftovers(s_back)
    call deallocate_surface_state(s_out) ; call release_leftovers(s_out)
    call MOM_grid_end(G2)
  enddo
  call deallocate_surface_state(s_in) ; call release_leftovers(s_in)
  call coupler_type_destructor(gas)
end subroutine check_rotations

!> MOM_thermovar_chksum writes the statistics of the temperature, salinity, frazil, salt deficit and TempxPmE,
!! each of them only if it is associated, in unscaled units.  With a copy of the unit scaling in which the
!! temperature, salinity, enthalpy and mass per area are scaled by 2, 4, 8 and 16 and uniform fields, the mean,
!! minimum and maximum that are written are exactly the uniform value times 2, 4, 8*16, 16*4 and 16*2, so a
!! missing or wrong factor in any of the unscale arguments changes them.
subroutine test_thermovar_chksum(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(thermo_var_ptrs) :: tv
  type(unit_scale_type) :: US2 ! A copy of the unit scaling with factors of powers of 2
  character(len=line_len) :: lines(max_lines) ! The captured output
  character(len=line_len) :: stderr_name ! The file that the standard error unit was connected to
  integer :: n_lines
  real, parameter :: val = 1.5 ! The uniform value of every field in scaled units [various]

  call test_fixture_init(fx, "variables_chksum")
  associate (G => fx%G)
    US2 = fx%US
    US2%C_to_degC = 2.0 ; US2%S_to_ppt = 4.0 ; US2%Q_to_J_kg = 8.0 ; US2%RZ_to_kg_m2 = 16.0
    allocate(tv%T(G%isd:G%ied,G%jsd:G%jed,fx%GV%ke), source=val)
    allocate(tv%S(G%isd:G%ied,G%jsd:G%jed,fx%GV%ke), source=val)
    allocate(tv%frazil(G%isd:G%ied,G%jsd:G%jed), source=val)
    allocate(tv%salt_deficit(G%isd:G%ied,G%jsd:G%jed), source=val)
    allocate(tv%TempxPmE(G%isd:G%ied,G%jsd:G%jed), source=val)

    call capture_start(capture_file, stderr_name)
    call MOM_thermovar_chksum("vars_chk", tv, G, US2)
    call capture_end(capture_file, stderr_name, lines, n_lines)
    call check_stats(error, lines, n_lines, "vars_chk tv%T", 2.0*val)
    call check_stats(error, lines, n_lines, "vars_chk tv%S", 4.0*val)
    call check_stats(error, lines, n_lines, "vars_chk tv%frazil", 128.0*val)
    call check_stats(error, lines, n_lines, "vars_chk tv%salt_deficit", 64.0*val)
    call check_stats(error, lines, n_lines, "vars_chk tv%TempxPmE", 32.0*val)
    call check(error, count_lines(lines, n_lines, "vars_chk"), 10, &
               more="a line of statistics and a line of checksums for each of the five fields")

    deallocate(tv%S, tv%salt_deficit, tv%TempxPmE)
    call capture_start(capture_file, stderr_name)
    call MOM_thermovar_chksum("vars_two", tv, G, US2)
    call capture_end(capture_file, stderr_name, lines, n_lines)
    call check_stats(error, lines, n_lines, "vars_two tv%T", 2.0*val)
    call check_stats(error, lines, n_lines, "vars_two tv%frazil", 128.0*val)
    call check(error, count_lines(lines, n_lines, "vars_two"), 4, &
               more="only the associated temperature and frazil are written")
    deallocate(tv%T, tv%frazil)
  end associate
  call test_fixture_end(fx)
end subroutine test_thermovar_chksum

!> alloc_BT_cont_type allocates the face areas and limiting velocities on the faces of the data domain, filled with
!! zeros, and the face thicknesses with all the layers only if alloc_faces is true.  dealloc_BT_cont_type releases
!! the type, and does nothing with a type that is not associated.
subroutine test_BT_cont(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(BT_cont_type), pointer :: BT => NULL() ! The type to allocate
  integer :: u_lo(2), u_hi(2), v_lo(2), v_hi(2) ! The bounds of the arrays at u- and v-points
  integer :: nz

  call test_fixture_init(fx, "variables_BT_cont")
  associate (G => fx%G)
    nz = fx%GV%ke
    u_lo = [G%IsdB, G%jsd] ; u_hi = [G%IedB, G%jed]
    v_lo = [G%isd, G%JsdB] ; v_hi = [G%ied, G%JedB]

    call alloc_BT_cont_type(BT, G, fx%GV)
    call check(error, associated(BT), .true., more="the type is allocated")
    if (.not.associated(BT)) then
      call test_fixture_end(fx) ; return
    endif
    call check_bounds(error, BT%FA_u_WW, u_lo, u_hi, "FA_u_WW")
    call check_bounds(error, BT%FA_u_W0, u_lo, u_hi, "FA_u_W0")
    call check_bounds(error, BT%FA_u_E0, u_lo, u_hi, "FA_u_E0")
    call check_bounds(error, BT%FA_u_EE, u_lo, u_hi, "FA_u_EE")
    call check_bounds(error, BT%uBT_WW, u_lo, u_hi, "uBT_WW")
    call check_bounds(error, BT%uBT_EE, u_lo, u_hi, "uBT_EE")
    call check_bounds(error, BT%FA_v_SS, v_lo, v_hi, "FA_v_SS")
    call check_bounds(error, BT%FA_v_S0, v_lo, v_hi, "FA_v_S0")
    call check_bounds(error, BT%FA_v_N0, v_lo, v_hi, "FA_v_N0")
    call check_bounds(error, BT%FA_v_NN, v_lo, v_hi, "FA_v_NN")
    call check_bounds(error, BT%vBT_SS, v_lo, v_hi, "vBT_SS")
    call check_bounds(error, BT%vBT_NN, v_lo, v_hi, "vBT_NN")
    call check(error, all(BT%FA_u_WW == 0.0) .and. all(BT%FA_u_W0 == 0.0) .and. all(BT%FA_u_E0 == 0.0) .and. &
               all(BT%FA_u_EE == 0.0) .and. all(BT%uBT_WW == 0.0) .and. all(BT%uBT_EE == 0.0), .true., &
               more="the arrays at u-points are zero")
    call check(error, all(BT%FA_v_SS == 0.0) .and. all(BT%FA_v_S0 == 0.0) .and. all(BT%FA_v_N0 == 0.0) .and. &
               all(BT%FA_v_NN == 0.0) .and. all(BT%vBT_SS == 0.0) .and. all(BT%vBT_NN == 0.0), .true., &
               more="the arrays at v-points are zero")
    call check(error, allocated(BT%h_u) .or. allocated(BT%h_v), .false., &
               more="the face thicknesses are not allocated by default")
    call dealloc_BT_cont_type(BT)
    call check(error, associated(BT), .false., more="the type is released")
    ! A type that is still associated would make the next allocation fatal.
    if (associated(BT)) BT => NULL()
    call dealloc_BT_cont_type(BT)
    call check(error, associated(BT), .false., more="a type that is not associated is left alone")

    call alloc_BT_cont_type(BT, G, fx%GV, alloc_faces=.false.)
    call check(error, allocated(BT%h_u) .or. allocated(BT%h_v), .false., &
               more="the face thicknesses are not allocated with alloc_faces=.false.")
    call dealloc_BT_cont_type(BT)
    call check(error, associated(BT), .false., more="the type without face thicknesses is released")
    if (associated(BT)) BT => NULL()

    call alloc_BT_cont_type(BT, G, fx%GV, alloc_faces=.true.)
    call check(error, allocated(BT%h_u) .and. allocated(BT%h_v), .true., &
               more="the face thicknesses are allocated with alloc_faces=.true.")
    if (allocated(BT%h_u)) then
      call check_int_array(error, [lbound(BT%h_u), ubound(BT%h_u)], [u_lo, 1, u_hi, nz], &
                           more="h_u is at the u-points of every layer")
      call check(error, all(BT%h_u == 0.0), .true., more="h_u is zero")
    endif
    if (allocated(BT%h_v)) then
      call check_int_array(error, [lbound(BT%h_v), ubound(BT%h_v)], [v_lo, 1, v_hi, nz], &
                           more="h_v is at the v-points of every layer")
      call check(error, all(BT%h_v == 0.0), .true., more="h_v is zero")
    endif
    call dealloc_BT_cont_type(BT)
    call check(error, associated(BT), .false., more="the type with face thicknesses is released")
  end associate
  call test_fixture_end(fx)
end subroutine test_BT_cont

!> deallocate_surface_state releases every array of a surface state.  This fails until #27 is fixed: the frazil and
!! the ice shelf stresses stay allocated, so that the memory is kept and a later allocation of the same state would
!! fail.
subroutine test_release(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(surface) :: s

  call test_fixture_init(fx, "variables_release")
  call allocate_surface_state(s, fx%G, use_temperature=.true., do_integrals=.true., use_meltpot=.true., &
                              use_iceshelves=.true., use_MARBL_tracers=.true.)
  call deallocate_surface_state(s)
  call check(error, allocated(s%frazil), .false., more="the frazil is released (#27)")
  call check(error, allocated(s%taux_shelf), .false., more="the ice shelf stress taux is released (#27)")
  call check(error, allocated(s%tauy_shelf), .false., more="the ice shelf stress tauy is released (#27)")
  call release_leftovers(s)
  call test_fixture_end(fx)
end subroutine test_release

!> The CO2 flux of MARBL is a field of the surface state at tracer points, which rotate_surface_state must
!! allocate in a new state and rotate, and rotate back into an allocated state, like the other fields.  This fails
!! until #408 is fixed: rotate_surface_state does not pass use_MARBL_tracers to
!! allocate_surface_state and does not rotate fco2, so the CO2 flux that MARBL sets on the rotated grid in
!! extract_surface_state (MOM.F90) never reaches the surface state of the driver.
subroutine test_rotate_fco2(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type) :: fx
  type(surface) :: s_in, s_out, s_rot, s_back
  type(ocean_grid_type) :: G2 ! The rotated grid
  type(hor_index_type), target :: HI2 ! The rotated horizontal indices
  character(len=:), allocatable :: lbl ! A label for the number of turns
  integer :: turns

  call test_fixture_init(fx, "variables_rotate_fco2")
  call allocate_surface_state(s_in, fx%G, use_MARBL_tracers=.true.)
  call fill_state(s_in, 0)
  do turns=1,3
    lbl = " ("//to_string(turns)//" turns, #408)"
    call rotate_hor_index(fx%G%HI, turns, HI2)
    call clone_MOM_domain(fx%G%Domain, G2%Domain)
    call MOM_grid_init(G2, fx%PF, HI=HI2)
    call rotate_surface_state(s_in, s_out, G2, turns)
    call check_rot(error, s_out%fco2, s_in%fco2, turns, 1.0, "the CO2 flux of a new state is rotated"//lbl)

    ! A state on the rotated grid that has the CO2 flux is rotated back into an allocated state.
    call allocate_surface_state(s_rot, G2, use_MARBL_tracers=.true.)
    call fill_state(s_rot, 0)
    call allocate_surface_state(s_back, fx%G, use_MARBL_tracers=.true.)
    call fill_state(s_back, 30)
    call rotate_surface_state(s_rot, s_back, fx%G, -turns)
    call check_rot(error, s_back%fco2, s_rot%fco2, -turns, 1.0, &
                   "the CO2 flux is rotated back into an allocated state"//lbl)

    call deallocate_surface_state(s_back) ; call release_leftovers(s_back)
    call deallocate_surface_state(s_rot) ; call release_leftovers(s_rot)
    call deallocate_surface_state(s_out) ; call release_leftovers(s_out)
    call MOM_grid_end(G2)
  enddo
  call deallocate_surface_state(s_in) ; call release_leftovers(s_in)
  call test_fixture_end(fx)
end subroutine test_rotate_fco2

! ----------------------------------------------------------------------------------------------------------------
!  Helpers
! ----------------------------------------------------------------------------------------------------------------

!> Release the arrays that deallocate_surface_state leaves allocated (#27): the frazil and the ice shelf stresses
!! are not released by it (MOM_variables.F90, deallocate_surface_state), so that a later allocation of the same
!! state would fail for them, and the state would also keep memory.  test_release checks that they are released,
!! and this can go once #27 is fixed.
subroutine release_leftovers(s)
  type(surface), intent(inout) :: s !< The surface state to clean up

  if (allocated(s%frazil)) deallocate(s%frazil)
  if (allocated(s%taux_shelf)) deallocate(s%taux_shelf)
  if (allocated(s%tauy_shelf)) deallocate(s%tauy_shelf)
end subroutine release_leftovers

!> Build gas fields with one boundary condition of one field, as the coupler would.  This sets the public
!! components of the FMS coupler_1d_bc_type directly, as the FMS routines that populate it need a field table.
subroutine build_gas_fields(gas)
  type(coupler_1d_bc_type), intent(inout) :: gas !< The gas fields to build

  gas%set = .true.
  gas%num_bcs = 1
  allocate(gas%bc(1))
  gas%bc(1)%name = "gas"
  gas%bc(1)%flux_type = "air_sea_gas_flux"
  gas%bc(1)%implementation = "test"
  gas%bc(1)%use_atm_pressure = .false.
  gas%bc(1)%use_10m_wind_speed = .false.
  gas%bc(1)%pass_through_ice = .false.
  gas%bc(1)%num_fields = 1
  allocate(gas%bc(1)%field(1))
  gas%bc(1)%field(1)%name = "csurf"
  ! The FMS destructor deallocates the values of every field.
  allocate(gas%bc(1)%field(1)%values(1), source=0.0)
end subroutine build_gas_fields

!> A distinct value for each field k at each position (i, j) of an array that starts at 1 [arbitrary]
elemental real function pattern(k, i, j)
  integer, intent(in) :: k !< The number of the field
  integer, intent(in) :: i !< The first index, counted from 1
  integer, intent(in) :: j !< The second index, counted from 1

  pattern = real(10000*k + 100*i + j)
end function pattern

!> Fill an array with the values of pattern() for a field
subroutine fill(a, k)
  real,    intent(inout) :: a(:,:) !< The array to fill [arbitrary]
  integer, intent(in)    :: k      !< The number of the field
  integer :: i, j

  do j=1,size(a, 2) ; do i=1,size(a, 1)
    a(i,j) = pattern(k, i, j)
  enddo ; enddo
end subroutine fill

!> Fill every allocated array of a surface state, and its tracer fields, with the values of pattern() for a different
!! field number each, starting after k0
subroutine fill_state(s, k0)
  type(surface), intent(inout) :: s  !< The surface state to fill
  integer,       intent(in)    :: k0 !< The offset of the field numbers

  if (allocated(s%SST)) call fill(s%SST, k0+1)
  if (allocated(s%SSS)) call fill(s%SSS, k0+2)
  if (allocated(s%sfc_density)) call fill(s%sfc_density, k0+3)
  if (allocated(s%Hml)) call fill(s%Hml, k0+4)
  if (allocated(s%u)) call fill(s%u, k0+5)
  if (allocated(s%v)) call fill(s%v, k0+6)
  if (allocated(s%sea_lev)) call fill(s%sea_lev, k0+7)
  if (allocated(s%frazil)) call fill(s%frazil, k0+8)
  if (allocated(s%melt_potential)) call fill(s%melt_potential, k0+9)
  if (allocated(s%ocean_mass)) call fill(s%ocean_mass, k0+10)
  if (allocated(s%ocean_heat)) call fill(s%ocean_heat, k0+11)
  if (allocated(s%ocean_salt)) call fill(s%ocean_salt, k0+12)
  if (allocated(s%taux_shelf)) call fill(s%taux_shelf, k0+13)
  if (allocated(s%tauy_shelf)) call fill(s%tauy_shelf, k0+14)
  if (allocated(s%fco2)) call fill(s%fco2, k0+15)
  if (coupler_type_initialized(s%tr_fields)) call fill(s%tr_fields%bc(1)%field(1)%values, k0+16)
end subroutine fill_state

!> The array a rotated by a number of counterclockwise quarter turns, as the description of the module says
function rotated(a, turns) result(b)
  real,    intent(in) :: a(:,:) !< The array to rotate [arbitrary]
  integer, intent(in) :: turns  !< The number of quarter turns
  real, allocatable   :: b(:,:) !< The rotated array [arbitrary]
  integer :: m, n, i, j, qt

  m = size(a, 1) ; n = size(a, 2) ; qt = modulo(turns, 4)
  if (modulo(qt, 2) == 0) then
    allocate(b(m,n))
  else
    allocate(b(n,m))
  endif
  do j=1,size(b, 2) ; do i=1,size(b, 1)
    select case (qt)
      case (0) ; b(i,j) = a(i,j)
      case (1) ; b(i,j) = a(j,n+1-i)
      case (2) ; b(i,j) = a(m+1-i,n+1-j)
      case default ; b(i,j) = a(m+1-j,i)
    end select
  enddo ; enddo
end function rotated

!> Check that an array is allocated and holds sgn times the input array rotated by a number of quarter turns
subroutine check_rot(error, actual, a_in, turns, sgn, more)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real, allocatable, intent(in) :: actual(:,:) !< The rotated array [arbitrary]
  real,              intent(in) :: a_in(:,:)   !< The array before the rotation [arbitrary]
  integer,           intent(in) :: turns       !< The number of quarter turns
  real,              intent(in) :: sgn         !< The sign that the rotation gives to the values [nondim]
  character(len=*),  intent(in) :: more        !< A description of the array
  real, allocatable :: expected(:,:) ! The expected rotated array [arbitrary]

  if (.not.allocated(actual)) then
    call check(error, .false., more=more//": the array is allocated")
    return
  endif
  expected = rotated(a_in, turns)
  expected(:,:) = sgn * expected(:,:)
  call check_int_array(error, shape(actual), shape(expected), more=more//": the shape is rotated")
  if (any(shape(actual) /= shape(expected))) return
  call check_real_array(error, pack(actual, .true.), pack(expected, .true.), more=more)
end subroutine check_rot

!> Check the components of a vector that is rotated by a number of quarter turns, which become (-v, u) for each
!! turn
subroutine check_vector_rot(error, u_out, v_out, u_in, v_in, turns, more)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real, allocatable, intent(in) :: u_out(:,:) !< The rotated first component [arbitrary]
  real, allocatable, intent(in) :: v_out(:,:) !< The rotated second component [arbitrary]
  real,              intent(in) :: u_in(:,:)  !< The first component before the rotation [arbitrary]
  real,              intent(in) :: v_in(:,:)  !< The second component before the rotation [arbitrary]
  integer,           intent(in) :: turns      !< The number of quarter turns
  character(len=*),  intent(in) :: more       !< A description of the vector

  select case (modulo(turns, 4))
    case (1)
      call check_rot(error, u_out, v_in, turns, -1.0, more//": the x-component is -y")
      call check_rot(error, v_out, u_in, turns, 1.0, more//": the y-component is x")
    case (2)
      call check_rot(error, u_out, u_in, turns, -1.0, more//": the x-component is -x")
      call check_rot(error, v_out, v_in, turns, -1.0, more//": the y-component is -y")
    case (3)
      call check_rot(error, u_out, v_in, turns, 1.0, more//": the x-component is y")
      call check_rot(error, v_out, u_in, turns, -1.0, more//": the y-component is -x")
    case default
      call check_rot(error, u_out, u_in, turns, 1.0, more//": the x-component is x")
      call check_rot(error, v_out, v_in, turns, 1.0, more//": the y-component is y")
  end select
end subroutine check_vector_rot

!> Check that an array is allocated exactly when a reference array is, and then with the same bounds and values
subroutine check_same(error, actual, expected, more)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real, allocatable, intent(in) :: actual(:,:)   !< The array to check [arbitrary]
  real, allocatable, intent(in) :: expected(:,:) !< The reference array [arbitrary]
  character(len=*),  intent(in) :: more          !< A description of the array

  call check(error, allocated(actual), allocated(expected), more=more//": allocated as the reference")
  if (.not.allocated(actual)) return
  if (.not.allocated(expected)) return
  call check_int_array(error, [lbound(actual), ubound(actual)], [lbound(expected), ubound(expected)], &
                       more=more//": the bounds of the reference")
  if (any(shape(actual) /= shape(expected))) return
  call check_real_array(error, pack(actual, .true.), pack(expected, .true.), more=more)
end subroutine check_same

!> Check that every array, the flags and the tracer fields of a surface state are the same as those of a reference
subroutine check_same_state(error, s, ref, more)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(surface),    intent(in) :: s    !< The surface state to check
  type(surface),    intent(in) :: ref  !< The reference surface state
  character(len=*), intent(in) :: more !< A description of the state

  call check_same(error, s%SST, ref%SST, "SST "//more)
  call check_same(error, s%SSS, ref%SSS, "SSS "//more)
  call check_same(error, s%sfc_density, ref%sfc_density, "sfc_density "//more)
  call check_same(error, s%Hml, ref%Hml, "Hml "//more)
  call check_same(error, s%u, ref%u, "u "//more)
  call check_same(error, s%v, ref%v, "v "//more)
  call check_same(error, s%sea_lev, ref%sea_lev, "sea_lev "//more)
  call check_same(error, s%frazil, ref%frazil, "frazil "//more)
  call check_same(error, s%melt_potential, ref%melt_potential, "melt_potential "//more)
  call check_same(error, s%ocean_mass, ref%ocean_mass, "ocean_mass "//more)
  call check_same(error, s%ocean_heat, ref%ocean_heat, "ocean_heat "//more)
  call check_same(error, s%ocean_salt, ref%ocean_salt, "ocean_salt "//more)
  call check_same(error, s%taux_shelf, ref%taux_shelf, "taux_shelf "//more)
  call check_same(error, s%tauy_shelf, ref%tauy_shelf, "tauy_shelf "//more)
  call check_same(error, s%fco2, ref%fco2, "fco2 "//more)
  call check(error, s%T_is_conT, ref%T_is_conT, more="T_is_conT "//more)
  call check(error, s%S_is_absS, ref%S_is_absS, more="S_is_absS "//more)
  call check_tr_fields(error, s, ref, "tracer fields "//more)
end subroutine check_same_state

!> Check that the tracer fields of a surface state have one boundary condition of one field, with the bounds and
!! values of those of a reference state
subroutine check_tr_fields(error, s, ref, more)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(surface),    intent(in) :: s    !< The surface state to check
  type(surface),    intent(in) :: ref  !< The reference surface state
  character(len=*), intent(in) :: more !< A description of the tracer fields

  call check(error, coupler_type_initialized(s%tr_fields), .true., more=more//": the tracer fields are set")
  if (.not.coupler_type_initialized(s%tr_fields)) return
  call check(error, s%tr_fields%num_bcs, 1, more=more//": one boundary condition")
  if (s%tr_fields%num_bcs /= 1) return
  call check(error, s%tr_fields%bc(1)%num_fields, 1, more=more//": one field")
  if (s%tr_fields%bc(1)%num_fields /= 1) return
  associate (a => s%tr_fields%bc(1)%field(1)%values, b => ref%tr_fields%bc(1)%field(1)%values)
    call check_int_array(error, [lbound(a), ubound(a)], [lbound(b), ubound(b)], more=more//": the bounds")
    if (all(shape(a) == shape(b))) &
      call check_real_array(error, pack(a, .true.), pack(b, .true.), more=more//": the values")
  end associate
end subroutine check_tr_fields

!> Check the bounds of the single tracer field of a surface state
subroutine check_tr_bounds(error, s, lo, hi, more)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  type(surface),    intent(in) :: s     !< The surface state to check
  integer,          intent(in) :: lo(2) !< The expected lower bounds
  integer,          intent(in) :: hi(2) !< The expected upper bounds
  character(len=*), intent(in) :: more  !< A description of the tracer fields

  call check(error, coupler_type_initialized(s%tr_fields), .true., more=more//": the tracer fields are set")
  if (.not.coupler_type_initialized(s%tr_fields)) return
  call check(error, s%tr_fields%num_bcs, 1, more=more//": one boundary condition")
  if (s%tr_fields%num_bcs /= 1) return
  call check(error, trim(s%tr_fields%bc(1)%name), "gas", more=more//": the name of the boundary condition")
  call check(error, trim(s%tr_fields%bc(1)%field(1)%name), "csurf", more=more//": the name of the field")
  associate (a => s%tr_fields%bc(1)%field(1)%values)
    call check_int_array(error, [lbound(a), ubound(a)], [lo, hi], &
                         more=more//": the bounds of the unrotated computational domain")
  end associate
end subroutine check_tr_bounds

!> Check that a 2-d array is allocated with the given bounds
subroutine check_bounds(error, a, lo, hi, name)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  real, allocatable, intent(in) :: a(:,:) !< The array to check [arbitrary]
  integer,           intent(in) :: lo(2)  !< The expected lower bounds
  integer,           intent(in) :: hi(2)  !< The expected upper bounds
  character(len=*),  intent(in) :: name   !< The name of the array

  call check(error, allocated(a), .true., more=name//" is allocated")
  if (.not.allocated(a)) return
  call check_int_array(error, [lbound(a), ubound(a)], [lo, hi], more="the bounds of "//name)
end subroutine check_bounds

!> Check that the captured output has a line of statistics for a field, whose mean, minimum and maximum all have the
!! expected value
subroutine check_stats(error, lines, n_lines, tag, expected)
  type(error_type), allocatable, intent(inout) :: error !< All failures, if any
  character(len=line_len), intent(in) :: lines(max_lines) !< The captured output
  integer,                 intent(in) :: n_lines  !< The number of captured lines
  character(len=*),        intent(in) :: tag      !< The message at the end of the line of the field
  real,                    intent(in) :: expected !< The expected mean, minimum and maximum [various]
  real :: stats(3) ! The mean, minimum and maximum that are written [various]
  integer :: n, p, q, r, len_line, ios
  logical :: found

  found = .false.
  do n=1,n_lines
    len_line = len_trim(lines(n))
    if (len_line < len(tag)) cycle
    if (lines(n)(len_line-len(tag)+1:len_line) /= tag) cycle
    p = index(lines(n), 'mean=') ; q = index(lines(n), 'min=') ; r = index(lines(n), 'max=')
    if ((p == 0) .or. (q < p) .or. (r < q)) cycle
    found = .true.
    read(lines(n)(p+5:q-1), *, iostat=ios) stats(1)
    if (ios == 0) read(lines(n)(q+4:r-1), *, iostat=ios) stats(2)
    if (ios == 0) read(lines(n)(r+4:), *, iostat=ios) stats(3)
    call check(error, ios, 0, more="the statistics of "//tag//" can be read")
    if (ios == 0) call check_real_array(error, stats, [expected, expected, expected], &
                                        more="the mean, minimum and maximum of "//tag//" are unscaled")
    exit
  enddo
  call check(error, found, .true., more="the statistics of "//tag//" are written")
end subroutine check_stats

!> The number of captured lines that contain a string
integer function count_lines(lines, n_lines, str)
  character(len=line_len), intent(in) :: lines(max_lines) !< The captured output
  integer,                 intent(in) :: n_lines !< The number of captured lines
  character(len=*),        intent(in) :: str     !< The string to look for
  integer :: n

  count_lines = 0
  do n=1,n_lines
    if (index(lines(n), str) > 0) count_lines = count_lines + 1
  enddo
end function count_lines

!> Send the output of the standard error unit, where the checksums are written, to a file.  This is
!! capture_start of MOM_forcing_type_tests.
subroutine capture_start(filename, stderr_name)
  character(len=*), intent(in)  :: filename    !< The name of the file that receives the output
  character(len=*), intent(out) :: stderr_name !< The file that the standard error unit was connected to, if any
  logical :: named ! True if the unit has a name that it can be reopened by

  stderr_name = ''
  inquire(unit=error_unit, named=named)
  if (named) inquire(unit=error_unit, name=stderr_name)
  close(error_unit)
  call remove_file(filename)
  open(unit=error_unit, file=filename, status='replace', action='write')
end subroutine capture_start

!> Reconnect the standard error unit and read back the lines that were written to the file, which is deleted.  This
!! is capture_end of MOM_forcing_type_tests.
subroutine capture_end(filename, stderr_name, lines, n_lines)
  character(len=*),        intent(in)    :: filename    !< The name of the file that received the output
  character(len=*),        intent(inout) :: stderr_name !< The file that the standard error unit was connected to
  character(len=line_len), intent(out)   :: lines(max_lines) !< The lines of output
  integer,                 intent(out)   :: n_lines     !< The number of lines of output
  integer :: unit, ios
  logical :: there ! True if the file that the unit was connected to exists

  close(error_unit)
  ! The unit is reconnected to the file that it was connected to, and it appends to it so that output that was
  ! redirected to a log is not overwritten.  The preconnected unit can have a name that is not a file, like 'stderr'.
  there = .false.
  if (len_trim(stderr_name) > 0) inquire(file=trim(stderr_name), exist=there)
  if (.not.there) stderr_name = '/dev/stderr'
  ! A pipe can not be positioned, so it is opened without a position if appending fails.
  open(unit=error_unit, file=trim(stderr_name), status='old', action='write', position='append', iostat=ios)
  if (ios /= 0) open(unit=error_unit, file=trim(stderr_name), status='old', action='write')
  lines(:) = '' ; n_lines = 0
  open(newunit=unit, file=filename, status='old', action='read')
  do
    read(unit, '(a)', iostat=ios) lines(min(n_lines+1, max_lines))
    if (ios /= 0) exit
    n_lines = min(n_lines + 1, max_lines)
  enddo
  close(unit, status='delete')
end subroutine capture_end

end module MOM_variables_tests
