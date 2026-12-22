! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Driver for the test of the range of a bottom boundary layer of zero thickness in the horizontal boundary
!! diffusion, which is expected to fail until #269 is fixed.
program test_MOM_hor_bnd_diffusion_bottom_zeta

use MOM_domains, only : MOM_infra_init, MOM_infra_end
use MOM_hor_bnd_diffusion_tests, only : collect_bottom_zeta_tests
use MOM_testdrive_utils, only : run_unit_test_driver, set_failure_hook

implicit none

integer :: io_unit ! i/o unit for creating input.nml

! This driver does not call set_skip_mpi(.true.), because with that set a FATAL error from MOM_error is only written
! out and the code under test carries on, so a test that triggers one would still pass.  Once MOM_infra_init has
! started MPI and FMS, a FATAL error stops this program with a nonzero status, so that it fails.

! The FMS infrastructure requires the file "input.nml" to exist, but an empty input.nml is sufficient.
open(newunit=io_unit, file="input.nml", status="replace", action="write")
close(io_unit)

call MOM_infra_init()
! If a test fails, MPI and FMS are stopped before the program stops.
call set_failure_hook(MOM_infra_end)

call run_unit_test_driver(collect_bottom_zeta_tests, "test_MOM_hor_bnd_diffusion_bottom_zeta")

call MOM_infra_end()

end program test_MOM_hor_bnd_diffusion_bottom_zeta
