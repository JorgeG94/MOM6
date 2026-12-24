! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Further tests of the horizontal viscosity that need more structures than the tests of MOM_hor_visc_tests: the
!! modification of the shearing strain at open boundaries and the GM+E backscatter that is driven by the barotropic
!! velocities and the isopycnal height diffusivity.  They use the helpers of MOM_hor_visc_tests on the same grid.
!! The tests with open boundaries are last in the suite, because horizontal_viscosity saves the value of its local
!! variable apply_OBC (which is initialized in its declaration) from the first call with open boundaries, and a
!! call without them after that fails (#45).
!!
!! The grid is uniform with square cells, so the metric factors of the strain at open boundaries (such as the
!! DY_dxBu * IdyCv * dxBu of the specified strain) cancel and are not tested; a grid with dx /= dy would be needed.
module MOM_hor_visc_more_tests

use MOM_barotropic, only : barotropic_CS
use MOM_hor_visc_tests, only : hv_state, hv_setup, hv_run, hv_finish, set_uy_flow, cmp_u, cmp_v, alloc_u, alloc_v
use MOM_hor_visc_tests, only : lam, x_cell, y_cell, x_face, n_i, n_j, grid_mks
use MOM_open_boundary, only : ocean_OBC_type, open_boundary_end
use MOM_open_boundary_tests, only : begin_case, obc_case
use MOM_dyn_horgrid, only : destroy_dyn_horgrid
use MOM_test_fixture, only : test_fixture_type
use MOM_testdrive_utils, only : check, check_real
use MOM_thickness_diffuse, only : thickness_diffuse_CS
use testdrive, only : error_type, new_unittest, unittest_type, to_string

implicit none ; private

public :: collect_tests

real, parameter :: pi = 4.0 * atan(1.0)  !< The ratio of the circumference of a circle to its diameter [nondim]

contains

!> Collect the tests of this suite
subroutine collect_tests(tests)
  type(unittest_type), allocatable, intent(out) :: tests(:) !< The tests in this suite

  tests = [ &
    new_unittest("GM+E backscatter from barotropic velocity and isopycnal diffusivity", test_gme), &
    new_unittest("divergence damping viscosity and its bounds", test_div_damp), &
    new_unittest("shearing strain at open boundaries", test_obc_strain), &
    new_unittest("biharmonic stresses at open boundaries", test_obc_biharmonic) ]
end subroutine collect_tests

!> The divergence damping viscosity is Kd = c D**2 |S| with the Smagorinsky constant c, the grid spacing D and the
!! strain magnitude |S|, which is the divergence-free tension of the flow, and the isotropic stress -Kd div times the
!! thickness is added to the Laplacian stress.  For the zonal flow u = a x**2 / 2 (or the meridional flow
!! v = a y**2 / 2) the divergence and the tension are both a x (a y) at the cell centers, so the acceleration of the
!! face between cells i and i+1 is (Kd(i+1) div(i+1) - Kd(i) div(i)) / D, from the sum of the Laplacian stress
!! (which adds Kh a) and the divergence damping stress.  The viscosity is limited to what is stable for the time step,
!! Kmax = HORVISC_BOUND_COEF D**2 / (8 dt) on a square grid, less the Laplacian viscosity when there is one, by
!! BOUND_KH, with the same result when the biharmonic viscosity is also present.  The resolution function scales Kd
!! before the bound.  With c = 100 the bound binds in some cells and not in others, which case 1 checks is so when
!! the bound is turned off.
!!
!! Cases 8 and 9 add a biharmonic viscosity Ah that is larger than its own limit, for the flow u = b x**3 / 6 (or
!! v = b y**3 / 6), whose second derivative is b x, so that the biharmonic stress Ah b only gives an acceleration
!! where Ah varies.  With BOUND_KH and BOUND_AH the biharmonic viscosity is limited to the fraction of its limit that
!! the Laplacian and divergence damping viscosities leave, Ah = (1 - (Kh + Kd) / Kmax) Ah_max, which is zero where
!! the divergence damping is limited.  The expected stress at a cell center is then
!! (Kh + Kd) div - Ah d(Del2 u)/dx, with the derivatives taken as differences of the velocities.
subroutine test_div_damp(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(hv_state), target :: st ! The state
  real, parameter :: a_div = 4.0e-11 ! The curvature of the velocity [m-1 s-1]
  real, parameter :: b_div = 1.0e-16 ! The third derivative of the velocity of cases 8 and 9 [m-2 s-1]
  real, parameter :: kh0 = 6.0e6 ! The Laplacian viscosity of the cases that have one [m2 s-1]
  real, parameter :: ah0 = 1.0e20 ! The biharmonic viscosity of the cases that have one [m4 s-1]
  real, parameter :: dt = 100.0 ! The time step of the test [s]
  real, parameter :: rfn = 0.4 ! The resolution function for the scaled case [nondim]
  real, parameter :: csm(9) = [100.0, 100.0, 100.0, 100.0, 100.0, 0.15, 100.0, 100.0, 100.0] ! Smagorinsky
                                 ! constants [nondim]
  real :: dxm, dym, dd ! The grid spacings and the spacing in the direction of the flow [m]
  real :: kmax, kd, kl ! The limit of the viscosity, the divergence damping and Laplacian viscosities [m2 s-1]
  real :: ahmax ! The limit of the biharmonic viscosity [m4 s-1]
  real :: rem ! The fraction of the limit that is left for the biharmonic viscosity [nondim]
  real :: ex, err, scale, bh_scale ! An expected acceleration, the largest error, the largest expected acceleration
                                   ! and the largest biharmonic part of the expected acceleration [m s-2]
  real :: w(-3:20) ! The velocity on the faces, indexed by the cell to their west or south [m s-1]
  real :: dv(-2:20) ! The divergence at the cell centers [s-1]
  real :: del2(-2:20) ! The second derivative of the velocity on the faces [m-1 s-1]
  real :: dkd(-2:20) ! The divergence damping viscosity at the cell centers [m2 s-1]
  real :: tstr(-2:20) ! The stress at the cell centers that the acceleration is the difference of [m2 s-2]
  real :: tbh(-2:20) ! The biharmonic part of tstr [m2 s-2]
  real :: kd_free_max ! The largest divergence damping viscosity of case 1, which is not limited [m2 s-1]
  character(len=80) :: lines(8) ! The parameters of the cases
  logical :: lap, bih ! True if the case has a Laplacian or a biharmonic viscosity (which is zero in cases 4 and 5)
  integer :: icase, idir, i, j, k, n, r, i0, ie, j0, je, ri, rj

  do icase=1,9
    lap = any(icase == [3, 4, 7, 8]) ; bih = any(icase == [4, 5, 8, 9])
    lines(1) = 'LAPLACIAN = '//merge('True ', 'False', lap)
    lines(2) = 'BIHARMONIC = '//merge('True ', 'False', bih)
    lines(3) = 'DIV_DAMP = True'
    lines(4) = 'DIV_DAMP_SMAG_CONST = '//to_string(csm(icase))
    lines(5) = 'BOUND_KH = '//merge('False', 'True ', icase == 1)
    lines(6) = 'HORVISC_BOUND_COEF = 1.0'
    lines(7) = 'KH = '//to_string(kh0)
    lines(8) = 'AH = '//to_string(merge(ah0, 0.0, icase >= 8))
    do idir=1,2
      call hv_setup(fx, st, "hv_divdamp"//to_string(icase)//to_string(idir), ([character(len=80) :: lines]))
      if ((icase == 6) .or. (icase == 7)) then
        st%VarMix%use_variable_mixing = .true. ; st%VarMix%Resoln_scaled_div_damp = (icase == 6)
        allocate(st%VarMix%Res_fn_h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=rfn)
        allocate(st%VarMix%Res_fn_q(fx%G%IsdB:fx%G%IedB,fx%G%JsdB:fx%G%JedB), source=rfn)
      endif
      call grid_mks(fx, dxm, dym)
      dd = dxm ; if (idir == 2) dd = dym
      st%um(:,:) = 0.0 ; st%vm(:,:) = 0.0
      if (idir == 1) then
        do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
          if (icase >= 8) then ; st%um(i,j) = b_div * x_face(fx, i)**3 / 6.0
          else ; st%um(i,j) = 0.5 * a_div * x_face(fx, i)**2 ; endif
        enddo ; enddo
      else
        do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
          if (icase >= 8) then ; st%vm(i,j) = b_div * (real(j - fx%G%jsc + 1) * dym)**3 / 6.0
          else ; st%vm(i,j) = 0.5 * a_div * (real(j - fx%G%jsc + 1) * dym)**2 ; endif
        enddo ; enddo
      endif
      call hv_run(fx, st)
      kmax = 0.125 * dxm**2 / dt
      ahmax = 0.5 * dxm**4 / (32.0 * dt)
      ! The velocities on the faces, the divergence and the viscosities at the cell centers and the stresses,
      ! indexed from 1 at the first cell or the face to its east or north
      n = n_i(fx) ; if (idir == 2) n = n_j(fx)
      do r=-3,n+3
        if (idir == 1) then ; w(r) = st%um(fx%G%isc+r-1,fx%G%jsc)
        else ; w(r) = st%vm(fx%G%isc,fx%G%jsc+r-1) ; endif
      enddo
      dv(:) = 0.0 ; del2(:) = 0.0 ; dkd(:) = 0.0 ; tstr(:) = 0.0 ; tbh(:) = 0.0
      do r=-2,n+3 ; dv(r) = (w(r) - w(r-1)) / dd ; enddo
      do r=-2,n+2 ; del2(r) = (dv(r+1) - dv(r)) / dd ; enddo
      kd_free_max = 0.0
      do r=-1,n+2
        kd = csm(icase) * dxm**2 * abs(dv(r))
        if (icase == 6) kd = rfn * kd
        if ((r >= 1) .and. (r <= n)) kd_free_max = max(kd_free_max, kd)
        kl = 0.0 ; if (lap) kl = kh0
        rem = 1.0
        if (icase /= 1) then
          if (kl + kd >= kmax) then ; rem = 0.0
          else ; rem = 1.0 - (kl + kd) / kmax ; endif
          kd = min(kd, max(kmax - kl, 0.0))
        endif
        dkd(r) = kd
        if (icase >= 8) tbh(r) = -min(ah0, rem * ahmax) * (del2(r) - del2(r-1)) / dd
        tstr(r) = (kl + kd) * dv(r) + tbh(r)
      enddo
      if (icase == 1) call check(error, kd_free_max > kmax, .true., more="the unlimited divergence damping "//&
                                 "viscosity of case 1 exceeds the limit, direction "//to_string(idir))
      err = 0.0 ; scale = 0.0 ; bh_scale = 0.0
      i0 = 2 ; ie = n - 2 ; j0 = 2 ; je = n_j(fx) - 1
      if (idir == 2) then ; i0 = 2 ; ie = n_i(fx) - 1 ; j0 = 2 ; je = n - 2 ; endif
      do k=1,fx%GV%ke
        do j=fx%G%jsc+j0-1,fx%G%jsc+je-1 ; do i=fx%G%isc+i0-1,fx%G%isc+ie-1
          ri = i - fx%G%isc + 1 ; rj = j - fx%G%jsc + 1 ! The indices of the cell to the west or south of the face
          if (idir == 1) then
            ex = (tstr(ri+1) - tstr(ri)) / dd
            err = max(err, abs(st%diffu(i,j,k) * fx%US%L_T2_to_m_s2 - ex))
            bh_scale = max(bh_scale, abs(tbh(ri+1) - tbh(ri)) / dd)
          else
            ex = (tstr(rj+1) - tstr(rj)) / dd
            err = max(err, abs(st%diffv(i,j,k) * fx%US%L_T2_to_m_s2 - ex))
            bh_scale = max(bh_scale, abs(tbh(rj+1) - tbh(rj)) / dd)
          endif
          scale = max(scale, abs(ex))
        enddo ; enddo
      enddo
      call check_real(error, err, 0.0, thr=1.0e-7 * scale, more="divergence damping acceleration, case "// &
                      to_string(icase)//", direction "//to_string(idir))
      call check(error, scale > 0.0, .true., more="the divergence damping acceleration is not zero, case "// &
                 to_string(icase)//", direction "//to_string(idir))
      if (icase >= 8) call check(error, bh_scale > 1.0e3 * (1.0e-7 * scale), .true., &
                          more="the limited biharmonic viscosity changes the acceleration, case "// &
                          to_string(icase)//", direction "//to_string(idir))
      call hv_finish(fx, st)
    enddo
  enddo
end subroutine test_div_damp

!> The shearing strain at the vertices of an open boundary segment is replaced by the option OBC_STRAIN_CONFIG.
!! With a Laplacian viscosity Kh, a flow u = S y has the strain S at every vertex and gives no acceleration away
!! from the walls, and so does a flow v = S x.  If the strain at a segment is set to zero, the stress is zero there
!! and the acceleration of the cells on both sides is Kh (S(I) - S(I-1)) / dx for the meridional flow, and the same
!! with y for the zonal flow, which have opposite signs in the two cells.  The zero option removes the strain
!! from both components, and the freeslip option only the part that is the derivative of the velocity along the
!! segment, which is du/dy at the northern and southern segments and dv/dx at the eastern and western segments.  So
!! the strain from u = S y is removed at eastern and western segments only by the zero option, the strain at
!! northern and southern segments by both options, and without the option the segment changes nothing.
!! Each of the four directions of segment is tried.
subroutine test_obc_strain(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(hv_state), target :: st ! The state
  type(obc_case) :: oc ! The open boundaries and the copy of the grid that they use
  type(ocean_OBC_type), pointer :: OBC => NULL() ! The open boundaries
  real, parameter :: kh = 1.0e3 ! The Laplacian viscosity [m2 s-1]
  real, parameter :: shear = 1.0e-5 ! The shear of the flow [s-1]
  character(len=9), parameter :: cfg(6) = [character(len=9) :: 'none', 'zero', 'freeslip', 'computed', 'specified', &
                                             'specified'] ! Strain options
  character(len=20), parameter :: seg(5) = [character(len=20) :: 'I=3,J=0:N,SIMPLE', 'I=3,J=0:N,SIMPLE', &
                                            'J=4,I=N:0,SIMPLE', 'I=2,J=N:0,SIMPLE', 'J=4,I=0:N,SIMPLE'] !< Segments
  character(len=12), parameter :: nam(5) = [character(len=12) :: 'E, u(y)', 'E, v(x)', 'N, u(y)', 'W, v(x)', 'S, u(y)']
  logical, parameter :: v_flow(5) = [.false., .true., .false., .true., .false.] ! True if the flow is v = S x
  real, allocatable :: expu(:,:), expv(:,:) ! The expected accelerations [m s-2]
  real :: dxm, dym ! The grid spacings [m]
  real :: s_seg ! The strain at the segment [s-1]
  character(len=30) :: lab ! The label of the case
  real :: c_new ! The strain component that the computed or specified options give the segment [s-1]
  real :: tv ! The velocity tangential to the segment that is given to the computed option [m s-1]
  integer :: n, m, i, j, io, jo, ic ! Loop indices, offsets of the grid indices and the face index of the segment

  do m=1,5
    do n=1,6
      call begin_case(fx, "hv_obc_strain"//to_string(m)//to_string(n), ([character(len=100) :: 'DT = 100.0', &
                      'LAPLACIAN = True', 'BIHARMONIC = False', 'KH = '//to_string(kh), &
                      'OBC_NUMBER_OF_SEGMENTS = 1', 'OBC_SEGMENT_001 = "'//trim(seg(m))//'"', &
                      'OBC_STRAIN_CONFIG = "'//trim(cfg(n))//'"', &
                      'OBC_SPECIFIED_STRAIN_BUG = '//merge('True ', 'False', n == 6)]), oc)
      OBC => oc%OBC
      lab = trim(cfg(n)) ; if (n == 6) lab = trim(lab)//' with the bug'
      call hv_setup(fx, st, "unused", [character(len=60) ::], opened=.true.)
      call grid_mks(fx, dxm, dym)
      io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
      if (v_flow(m)) then
        st%um(:,:) = 0.0
        do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied ; st%vm(i,j) = shear * x_cell(fx, i) ; enddo ; enddo
      else
        call set_uy_flow(fx, st, shear, 0.0, 1)
      endif
      ! The computed option takes the strain component across the segment from twice the difference between the
      ! tangential velocity of the segment and the velocity in the adjacent cell, divided by the cell width, so
      ! that tv is chosen to give the strain component c_new.  The specified option uses the gradient directly,
      ! but only when OBC_SPECIFIED_STRAIN_BUG is false, so that the last case, with the bug, changes nothing.
      c_new = 2.0 * shear
      if (n == 4) then
        select case (m)
          case (1) ; tv = 0.5 * c_new * dxm
          case (2) ; tv = shear * x_cell(fx, io+3) + 0.5 * c_new * dxm
          case (3) ; tv = shear * y_cell(fx, jo+4) + 0.5 * c_new * dym
          case (4) ; tv = shear * x_cell(fx, io+3) - 0.5 * c_new * dxm
          case (5) ; tv = shear * y_cell(fx, jo+5) - 0.5 * c_new * dym
        end select
        OBC%segment(1)%tangential_vel(:,:,:) = tv * fx%US%m_s_to_L_T
      elseif (n >= 5) then
        OBC%segment(1)%tangential_grad(:,:,:) = c_new * fx%US%T_to_s
      endif
      call hv_run(fx, st, OBC=OBC)
      ! The strain at the segment: removed by the zero option, and by the freeslip option for the derivative of
      ! the velocity along the segment.
      s_seg = shear
      if (n == 2) s_seg = 0.0
      if ((n == 3) .and. (m /= 1)) s_seg = 0.0 ! Except for u(y) at an eastern segment, which is not removed
      ! The computed and specified options replace the component across the segment, and u(y) has the other
      ! component du/dy = shear at the eastern segment.
      if ((n >= 4) .and. (n <= 5)) s_seg = c_new + merge(shear, 0.0, m == 1)
      call alloc_u(fx, expu) ; call alloc_v(fx, expv)
      select case (m)
        case (1, 2, 4)
          ic = io + merge(2, 3, m == 4)
          do j=jo+3,jo+5
            expv(ic,j) = kh * (s_seg - shear) / dxm
            expv(ic+1,j) = kh * (shear - s_seg) / dxm
          enddo
          call cmp_v(error, fx, st, expv, 3, 5, "OBC strain "//trim(lab)//", segment "//trim(nam(m)), 1.0e-7, &
                     atol=1.0e-12)
        case (3, 5)
          expu(:,jo+4) = kh * (s_seg - shear) / dym
          expu(:,jo+5) = kh * (shear - s_seg) / dym
          call cmp_u(error, fx, st, expu, 4, 5, "OBC strain "//trim(lab)//", segment "//trim(nam(m)), 1.0e-7, &
                     atol=1.0e-12)
      end select
      ! Where the segment changes the strain, the model gives at least half of the expected acceleration next to it.
      if ((s_seg /= shear) .and. (m /= 3) .and. (m /= 5)) &
        call check(error, abs(st%diffv(ic,jo+3,1) * fx%US%L_T2_to_m_s2) > 0.5 * abs(kh * (s_seg - shear) / dxm), &
                   .true., more="the segment changes the strain, case "//trim(lab)//", segment "//trim(nam(m)))
      if ((s_seg /= shear) .and. ((m == 3) .or. (m == 5))) &
        call check(error, abs(st%diffu(io+1,jo+4,1) * fx%US%L_T2_to_m_s2) > 0.5 * abs(kh * (s_seg - shear) / dym), &
                   .true., more="the segment changes the strain, case "//trim(lab)//", segment "//trim(nam(m)))
      deallocate(expu, expv)
      call hv_finish(fx, st)
      call open_boundary_end(oc%OBC)
      call destroy_dyn_horgrid(oc%dG)
    enddo
  enddo
end subroutine test_obc_strain

!> The GM+E backscatter adds the stress GME_efficiency (min(H / GME_H0, 1))**2 KH_GME times the barotropic strain, with
!! KH_GME the isopycnal height diffusivity, which reduces the viscosity.  For a barotropic flow u = U cos(pi y / Ly)
!! of the same form as the baroclinic flow, a uniform diffusivity and a Laplacian viscosity Kh, the flow is damped at
!! the rate (Kh - c) lambda, with c = GME_EFFICIENCY (H / GME_H0)**2 KH_GME for a column of thickness H less than
!! GME_H0.  Making the column 3 times as thick (H / GME_H0 = 1.5) takes the factor from 0.25 to its limit of one
!! (not 2.25), and a strong KH_GME is limited by GME_LIMITER.
!!
!! Cases 4 and 5 use a flow u(x) = U cos(2 pi x / Lx), whose barotropic tension gives the GME stress at the cell
!! centers, with diffusivities that vary in both directions.  The coefficient at a cell center is the efficiency
!! times the average of KH_GME on its four faces, and it is zero in the cells next to the walls, which have a land
!! face.  The stress at the cell centers is -(Kh - c) du/dx, and the acceleration is minus its zonal difference.
subroutine test_gme(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(hv_state), target :: st ! The state
  type(barotropic_CS) :: BT ! The barotropic structure, with the barotropic velocities
  type(thickness_diffuse_CS) :: TD ! The isopycnal diffusivity structure
  real, parameter :: kh = 1.0e3 ! The Laplacian viscosity [m2 s-1]
  real, parameter :: kh_gme = 3.0e3 ! The isopycnal height diffusivity [m2 s-1]
  real, parameter :: effic = 0.8 ! The efficiency of the backscatter [nondim]
  real, parameter :: h0 = 1000.0 ! The depth that the backscatter tapers over [m]
  real, allocatable :: expu(:,:) ! The expected zonal acceleration [m s-2]
  real, allocatable :: khu(:,:), khv(:,:) ! The isopycnal height diffusivities at u and v points [m2 s-1]
  real, allocatable :: coef_h(:,:) ! The backscatter coefficient at the cell centers [m2 s-1]
  real :: dxm, dym, lx, ly ! The grid spacings and the size of the domain [m]
  real :: coef ! The backscatter coefficient c [m2 s-1]
  real :: taper ! The factor of the depth taper [nondim]
  real :: str_e, str_w ! The stresses at the cell centers east and west of a face [m2 s-2]
  integer :: icase, nz, i, j, k

  do icase=1,5
    call hv_setup(fx, st, "hv_gme"//to_string(icase), ([character(len=60) :: 'LAPLACIAN = True', &
                  'BIHARMONIC = False', 'KH = '//to_string(kh), 'USE_GME = True', 'SPLIT = True', &
                  'GME_NUM_SMOOTHINGS = 0', 'GME_EFFICIENCY = '//to_string(effic), 'GME_H0 = '//to_string(h0), &
                  merge('GME_LIMITER = 1.0e2', 'GME_LIMITER = 1.0e7', icase == 3)]))
    nz = fx%GV%ke
    call grid_mks(fx, dxm, dym) ; lx = real(n_i(fx)) * dxm ; ly = real(n_j(fx)) * dym
    allocate(BT%ubtav(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=0.0)
    allocate(BT%vbtav(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=0.0)
    allocate(khu(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed), source=kh_gme)
    allocate(khv(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB), source=kh_gme)
    if (icase >= 4) then
      ! Diffusivities that vary in x on the u faces and in y on the v faces, which are periodic in x
      do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
        khu(i,j) = kh_gme * (1.0 + 0.5 * cos(2.0*pi*x_face(fx, i)/lx + 0.4))
      enddo ; enddo
      do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied
        khv(i,j) = kh_gme * (1.0 + 0.3 * real(j - fx%G%jsc))
      enddo ; enddo
    endif
    allocate(TD%KH_u_GME(fx%G%IsdB:fx%G%IedB,fx%G%jsd:fx%G%jed,nz+1))
    allocate(TD%KH_v_GME(fx%G%isd:fx%G%ied,fx%G%JsdB:fx%G%JedB,nz+1))
    do k=1,nz+1
      TD%KH_u_GME(:,:,k) = khu(:,:) * fx%US%m_to_L**2*fx%US%T_to_s
      TD%KH_v_GME(:,:,k) = khv(:,:) * fx%US%m_to_L**2*fx%US%T_to_s
    enddo
    if ((icase == 2) .or. (icase == 5)) st%h(:,:,:) = 3.0 * st%h(:,:,:) ! The column is 1500 m thick
    taper = (real(nz) * 100.0 / h0)**2 ; if ((icase == 2) .or. (icase == 5)) taper = 1.0
    call alloc_u(fx, expu)
    if (icase <= 3) then
      call set_uy_flow(fx, st, 0.0, 0.5, 1)
      BT%ubtav(:,:) = st%um(:,:) * fx%US%m_s_to_L_T
      call hv_run(fx, st, BT=BT, TD=TD)
      select case (icase)
        case (1) ; coef = effic * taper * kh_gme
        case (2) ; coef = effic * kh_gme
        case (3) ; coef = 1.0e2
      end select
      expu(:,:) = -(kh - coef) * lam(pi / ly, dym) * st%um(:,:)
      call cmp_u(error, fx, st, expu, 2, n_j(fx)-1, "GME case "//to_string(icase), 1.0e-6)
    else
      st%vm(:,:) = 0.0
      do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB
        st%um(i,j) = 0.4 * cos(2.0*pi*x_face(fx, i)/lx)
      enddo ; enddo
      BT%ubtav(:,:) = st%um(:,:) * fx%US%m_s_to_L_T
      call hv_run(fx, st, BT=BT, TD=TD)
      allocate(coef_h(fx%G%isd:fx%G%ied,fx%G%jsd:fx%G%jed), source=0.0)
      do j=fx%G%jsc+1,fx%G%jec-1 ; do i=fx%G%isd+1,fx%G%ied
        coef_h(i,j) = effic * taper * 0.25 * ((khu(i,j) + khu(i-1,j)) + (khv(i,j) + khv(i,j-1)))
      enddo ; enddo
      do j=fx%G%jsc,fx%G%jec ; do i=fx%G%IscB,fx%G%IecB
        str_e = -(kh - coef_h(i+1,j)) * (st%um(i+1,j) - st%um(i,j)) / dxm
        str_w = -(kh - coef_h(i,j)) * (st%um(i,j) - st%um(i-1,j)) / dxm
        expu(i,j) = -(str_e - str_w) / dxm
      enddo ; enddo
      call cmp_u(error, fx, st, expu, 1, n_j(fx), "GME of a tension, case "//to_string(icase), 1.0e-6)
      deallocate(coef_h)
    endif
    deallocate(expu, khu, khv, BT%ubtav, BT%vbtav, TD%KH_u_GME, TD%KH_v_GME)
    call hv_finish(fx, st)
  enddo
end subroutine test_gme

!> With a biharmonic viscosity, the zero and freeslip options of OBC_STRAIN_CONFIG remove the strain at the vertices
!! of a segment, as for the Laplacian viscosity, and also the derivative of the Laplacian of the velocity there, so
!! that the biharmonic stress at the segment is zero.  For the flow u = b y**3 / 6 at a northern segment (or
!! v = b x**3 / 6 at an eastern segment) the strain is the derivative along the segment, which both options remove,
!! and away from the segment and the walls the biharmonic stress Ah b is uniform and gives no acceleration.  The
!! expected accelerations are found from the differences of the velocities across the rows (or columns), with the
!! strain at the walls set to zero, and with the strain and the derivative of the Laplacian set to zero at the
!! segment by the two options.  Without the option the segment changes nothing.
subroutine test_obc_biharmonic(error)
  type(error_type), allocatable, intent(out) :: error !< All failures, if any
  type(test_fixture_type), target :: fx ! The model setup
  type(hv_state), target :: st ! The state
  type(obc_case) :: oc ! The open boundaries and the copy of the grid that they use
  type(ocean_OBC_type), pointer :: OBC => NULL() ! The open boundaries
  real, parameter :: ah = 1.0e13 ! The biharmonic viscosity [m4 s-1]
  real, parameter :: b3 = 1.0e-16 ! The third derivative of the velocity [m-2 s-1]
  character(len=9), parameter :: cfg(3) = [character(len=9) :: 'none', 'zero', 'freeslip'] ! Strain options
  character(len=20), parameter :: seg(2) = [character(len=20) :: 'J=4,I=N:0,SIMPLE', 'I=3,J=0:N,SIMPLE'] ! Segments
  real :: err, scale ! The largest error and the largest expected acceleration [m s-2]
  real :: w(-3:20)   ! The velocity along the line across the segment [m s-1]
  real :: sh(-3:20)  ! The strain at the vertices along the line [s-1]
  real :: del2(-3:20) ! The Laplacian of the velocity along the line [m-1 s-1]
  real :: dd2(-3:20) ! The derivative of the Laplacian at the vertices along the line [m-2 s-1]
  real :: ex(-3:20)  ! The expected acceleration along the line [m s-2]
  real :: dxm, dym, dl ! The grid spacings and the spacing along the line [m]
  character(len=40) :: lab ! The label of the case
  integer :: m, n, i, j, r, nl, rs, io, jo ! The case indices, grid indices, the length of the line, the vertex of
                                         ! the segment along the line and the offsets of the grid indices

  do m=1,2
    do n=1,3
      call begin_case(fx, "hv_obc_bih"//to_string(m)//to_string(n), ([character(len=100) :: 'DT = 100.0', &
                      'LAPLACIAN = False', 'BIHARMONIC = True', 'AH = '//to_string(ah), &
                      'OBC_NUMBER_OF_SEGMENTS = 1', 'OBC_SEGMENT_001 = "'//trim(seg(m))//'"', &
                      'OBC_STRAIN_CONFIG = "'//trim(cfg(n))//'"']), oc)
      OBC => oc%OBC
      lab = trim(cfg(n))//merge(', northern segment', ', eastern segment ', m == 1)
      call hv_setup(fx, st, "unused", [character(len=60) ::], opened=.true.)
      call grid_mks(fx, dxm, dym)
      io = fx%G%isc - 1 ; jo = fx%G%jsc - 1
      st%um(:,:) = 0.0 ; st%vm(:,:) = 0.0
      if (m == 1) then
        do j=fx%G%jsd,fx%G%jed ; do i=fx%G%IsdB,fx%G%IedB ; st%um(i,j) = b3 * y_cell(fx, j)**3 / 6.0 ; enddo ; enddo
      else
        do j=fx%G%JsdB,fx%G%JedB ; do i=fx%G%isd,fx%G%ied ; st%vm(i,j) = b3 * x_cell(fx, i)**3 / 6.0 ; enddo ; enddo
      endif
      call hv_run(fx, st, OBC=OBC)
      ! The line runs across the segment, through the rows (cells 1 to nl, with the vertices 0 to nl between them).
      w(:) = 0.0 ; sh(:) = 0.0 ; del2(:) = 0.0 ; dd2(:) = 0.0 ; ex(:) = 0.0
      if (m == 1) then
        nl = n_j(fx) ; rs = 4 ; dl = dym
        do r=-2,nl+3 ; w(r) = st%um(fx%G%isc,jo+r) ; enddo
        do r=1,nl-1 ; sh(r) = (w(r+1) - w(r)) / dl ; enddo ! The strain is zero at the walls, r = 0 and nl.
      else
        nl = n_i(fx) ; rs = 3 ; dl = dxm
        do r=-2,nl+3 ; w(r) = st%vm(io+r,fx%G%jsc) ; enddo
        do r=-2,nl+2 ; sh(r) = (w(r+1) - w(r)) / dl ; enddo ! The zonal direction is periodic with no walls.
      endif
      if (n >= 2) sh(rs) = 0.0
      do r=-1,nl+2 ; del2(r) = (sh(r) - sh(r-1)) / dl ; enddo
      do r=-1,nl+1 ; dd2(r) = (del2(r+1) - del2(r)) / dl ; enddo
      if (m == 1) then ; dd2(0) = 0.0 ; dd2(nl) = 0.0 ; endif ! The stress is zero at the walls.
      if (n >= 2) dd2(rs) = 0.0
      do r=0,nl+1 ; ex(r) = -ah * (dd2(r) - dd2(r-1)) / dl ; enddo
      ! The rows (or columns) next to the walls feel the zero strain and stress there, which the line includes, but
      ! also the walls' effect on the derivatives along the segment, so only the middle of the domain is compared.
      ! The ends of the northern segment are left out as well: there the strain at the vertex beyond the end of the
      ! segment is not set to zero, which changes the stress at the ends of the segment with the freeslip option.
      err = 0.0 ; scale = 0.0
      if (m == 1) then
        do j=jo+3,jo+nl-2 ; do i=fx%G%IscB+1,fx%G%IecB-1
          err = max(err, abs(st%diffu(i,j,1) * fx%US%L_T2_to_m_s2 - ex(j-jo)))
          scale = max(scale, abs(ex(j-jo)))
        enddo ; enddo
      else
        do j=fx%G%jsc+1,fx%G%jec-2 ; do i=fx%G%isc,fx%G%iec
          err = max(err, abs(st%diffv(i,j,1) * fx%US%L_T2_to_m_s2 - ex(i-io)))
          scale = max(scale, abs(ex(i-io)))
        enddo ; enddo
      endif
      ! Without the option the expected acceleration is zero to within roundoff in the differences of the cubic flow.
      call check_real(error, err, 0.0, thr=1.0e-7*scale + 1.0e-18, more="biharmonic OBC strain, "//trim(lab))
      if (n >= 2) call check(error, scale > 1.0e-9, .true., more="the segment gives an acceleration, "//trim(lab))
      call hv_finish(fx, st)
      call open_boundary_end(oc%OBC)
      call destroy_dyn_horgrid(oc%dG)
    enddo
  enddo
end subroutine test_obc_biharmonic

end module MOM_hor_visc_more_tests
