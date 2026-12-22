# MOM6 Unit Tests
#
# Builds the test-drive based unit tests: one executable per test_*.F90 driver
# in this directory, all sharing the test suite modules in test_suites/.
#
# Each driver is a standalone program that calls run_unit_test_driver() from
# MOM_testdrive_utils with the collect_tests entry point of the suite(s) it
# exercises.  The suites use the internals that mom6_core exposes only when it
# is compiled with -DMOM6_UNIT_TEST (visibility only: the numerical results of
# the model are bitwise identical with and without that define).
#
# Every test runs in its own working directory, because programs that use the
# test fixture write FMS and parameter files to their working directory.

#------------------------------------------------------------------------------
# Shared library of test suites
#------------------------------------------------------------------------------

add_library(mom6_test_suites STATIC)
add_library(MOM6::test_suites ALIAS mom6_test_suites)

set(SUITE_MOD_DIR ${CMAKE_CURRENT_BINARY_DIR}/mod)
set_target_properties(mom6_test_suites PROPERTIES
  Fortran_MODULE_DIRECTORY ${SUITE_MOD_DIR}
  POSITION_INDEPENDENT_CODE ON
)

# The drivers compile against the suite modules (e.g. MOM_checksums_tests)
target_include_directories(mom6_test_suites PUBLIC
  $<BUILD_INTERFACE:${SUITE_MOD_DIR}>
)

file(GLOB MOM6_TEST_SUITE_SOURCES
  ${CMAKE_CURRENT_SOURCE_DIR}/test_suites/*.F90
)
target_sources(mom6_test_suites PRIVATE ${MOM6_TEST_SUITE_SOURCES})

# mom6_core is PUBLIC so its module directory and link interface (FMS, MPI,
# NetCDF) reach the drivers, and PUBLIC MOM6_UNIT_TEST reaches the suites.
target_link_libraries(mom6_test_suites PUBLIC mom6_core test-drive::test-drive)

# The TFreeze suite uses the GSW library directly; the other suites reach
# external packages only through mom6_core.
target_link_libraries(mom6_test_suites PRIVATE gsw)

#------------------------------------------------------------------------------
# One executable per test driver
#------------------------------------------------------------------------------

file(GLOB MOM6_UNIT_TEST_DRIVERS
  ${CMAKE_CURRENT_SOURCE_DIR}/test_*.F90
)

foreach(driver ${MOM6_UNIT_TEST_DRIVERS})
  get_filename_component(test_name ${driver} NAME_WE)

  add_executable(${test_name} ${driver})
  target_link_libraries(${test_name} PRIVATE
    mom6_core mom6_test_suites test-drive::test-drive
  )
endforeach()

#------------------------------------------------------------------------------
# Test registration
#------------------------------------------------------------------------------

# Tests that must also run on two ranks, mirroring .testing/Makefile.  The
# 1-rank run always happens; for these tests the 2-rank run covers reductions
# and root-only output paths.
set(MOM6_TWO_RANK_TESTS
  test_MOM_file_parser
  test_MOM_checksums
  test_MOM_coms_more
  test_reproducing_sum
)

# The wrapper script removes the transient files a test writes to its working
# directory so that ctest re-runs start from a clean slate.
configure_file(
  ${CMAKE_SOURCE_DIR}/cmake/run_mom6_unit_test.sh.in
  ${CMAKE_BINARY_DIR}/run_mom6_unit_test.sh
  FILE_PERMISSIONS OWNER_READ OWNER_WRITE OWNER_EXECUTE
                   GROUP_READ GROUP_EXECUTE
                   WORLD_READ WORLD_EXECUTE
)

set(MOM6_UNIT_TEST_WORK ${CMAKE_BINARY_DIR}/unit_test_work)

# A test that crashes can hang instead of exiting on some systems (e.g. when the
# backtrace handler deadlocks after a segmentation fault), which would stall the
# whole ctest run.  Every test is given a time limit; the slowest tests take well
# under a minute.  Set to 0 to disable.
set(MOM6_UNIT_TEST_TIMEOUT 300 CACHE STRING
  "Time limit in seconds for each MOM6 unit test (0 for none)")

foreach(driver ${MOM6_UNIT_TEST_DRIVERS})
  get_filename_component(test_name ${driver} NAME_WE)

  set(workdir ${MOM6_UNIT_TEST_WORK}/${test_name})
  file(MAKE_DIRECTORY ${workdir})

  add_test(NAME ${test_name}
    COMMAND ${CMAKE_BINARY_DIR}/run_mom6_unit_test.sh
            ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1
            $<TARGET_FILE:${test_name}>
    WORKING_DIRECTORY ${workdir}
  )
  set_tests_properties(${test_name} PROPERTIES
    LABELS "unit"
    TIMEOUT ${MOM6_UNIT_TEST_TIMEOUT}
  )

  if(test_name IN_LIST MOM6_TWO_RANK_TESTS)
    # The 2-rank run has its own working directory, so that it can run at the
    # same time as the 1-rank run under ctest -j without sharing files.
    set(workdir_p2 ${MOM6_UNIT_TEST_WORK}/${test_name}_p2)
    file(MAKE_DIRECTORY ${workdir_p2})
    add_test(NAME ${test_name}_p2
      COMMAND ${CMAKE_BINARY_DIR}/run_mom6_unit_test.sh
              ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
              $<TARGET_FILE:${test_name}>
      WORKING_DIRECTORY ${workdir_p2}
    )
    set_tests_properties(${test_name}_p2 PROPERTIES
      LABELS "unit;mpi"
      PROCESSORS 2
      TIMEOUT ${MOM6_UNIT_TEST_TIMEOUT}
    )
  endif()
endforeach()
