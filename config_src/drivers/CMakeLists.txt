# MOM6 Drivers
#
# This file controls which driver executables are built.
# - solo_driver: Standalone MOM6 ocean-only executable

# Solo driver (ocean-only standalone executable)
if(MOM6_SOLO)
  add_subdirectory(solo_driver)
endif()

# Unit tests (test-drive based, one executable per test_*.F90 driver)
if(MOM6_UNIT_TESTS)
  add_subdirectory(unit_tests)
endif()
