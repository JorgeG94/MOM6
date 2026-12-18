# Findtest-drive.cmake - Fetch the test-drive unit test framework
#
# test-drive (https://github.com/fortran-lang/test-drive) is the testing
# framework used by the unit tests in config_src/drivers/unit_tests.
#
# The pinned revision is the same commit as the pkg/test-drive submodule used
# by the .testing (autotools) build, so both build paths exercise identical
# framework code.  A SHA is a stronger pin than a tag (tags can be moved), and
# v0.6.1 -- the newest release at the time of pinning -- must be avoided:
# its quad-precision complex checks need _FortranACAbsF128, which the LLVM
# Flang runtime does not provide.
set(_td_url "https://github.com/fortran-lang/test-drive")
set(_td_rev "791484a79a24cbc00be6f74e53c6e030cb75efe2")

# Do NOT build test-drive's own test suite: it costs build time, registers in
# our ctest listing, and a failure there fails our build for a reason that is
# not ours.  test-drive consults TESTDRIVE_BUILD_TESTING, falling back to
# BUILD_TESTING; force both off before the subdirectory is added.
set(BUILD_TESTING OFF CACHE BOOL "Build a dependency's own test suite" FORCE)
set(TESTDRIVE_BUILD_TESTING OFF CACHE BOOL "Build test-drive's own tests" FORCE)

include(FetchContent)

message(STATUS "Fetching test-drive from ${_td_url} (rev: ${_td_rev})")
FetchContent_Declare(test-drive
  GIT_REPOSITORY ${_td_url}
  GIT_TAG ${_td_rev}
  GIT_PROGRESS TRUE
)
FetchContent_MakeAvailable(test-drive)

# Sanity check: this revision of test-drive exports an INTERFACE library
# named `test-drive` and an alias with a single colon (`test-drive:test-drive`),
# but not the conventional `test-drive::test-drive` target name.  Create the
# namespaced target ourselves so consumers can link it uniformly.
if(NOT TARGET test-drive::test-drive)
  add_library(test-drive::test-drive INTERFACE IMPORTED)
  target_link_libraries(test-drive::test-drive INTERFACE test-drive)
endif()

unset(_td_url)
unset(_td_rev)
