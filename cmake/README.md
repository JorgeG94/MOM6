# MOM6 CMake Build

## Quick Start

```bash
git submodule init 
git submodule update 
mkdir build && cd build
cmake .. -DCMAKE_BUILD_TYPE=Debug
make -j
```

## Options

| Option | Default | Description |
|--------|---------|-------------|
| `MOM6_SOLO` | ON | Build solo driver executable |
| `MOM6_ASYMMETRIC` | OFF | Use asymmetric memory layout |
| `MOM6_OPENMP` | OFF | Enable OpenMP |
| `MOM6_FMS1` | OFF | Use FMS1 I/O (legacy) |
| `MOM6_UNIT_TESTS` | ON | Build the unit tests in `config_src/drivers/unit_tests` |
| `FMS_GIT_URL` | JorgeG94/FMS | FMS repository to fetch |
| `FMS_GIT_TAG` | cmake/nvhpc-2026.03 | FMS branch/tag/commit to fetch |
| `FMS_OMPOFFLOAD` | ON with NVHPC | Build FMS with GPU offload flags |
| `MOM6_GPU_ARCH` | (empty) | NVHPC GPU compute capability passed as `-gpu=<value>` to MOM6, FMS and the link, e.g. `cc90`, `cc80,cc90`, `ccnative` |

## Dependencies

- MPI (required)
- NetCDF C and Fortran (required)
- FMS (fetched automatically)
- test-drive (fetched automatically, only when `MOM6_UNIT_TESTS=ON`)

If NetCDF isn't found automatically:
```bash
cmake .. -DCMAKE_PREFIX_PATH=/path/to/netcdf
```

## Unit tests

With `MOM6_UNIT_TESTS=ON` (the default), every `test_*.F90` driver in
`config_src/drivers/unit_tests` becomes an executable linked against
`mom6_core`, the shared `test_suites` library and the test-drive framework.
`mom6_core` is then compiled with `-DMOM6_UNIT_TEST`, which only widens the
visibility of internal routines and types so the suites can exercise them; it
does not change any numerical result.

```bash
ctest -j 4                  # run the whole unit test suite, 4 tests at a time
ctest -R test_MOM_EOS       # run a single test
ctest -L mpi                # re-run the multi-rank variants
ctest --output-on-failure   # show the output of the tests that fail
```

Each test runs via `mpirun -n 1` in its own working directory under
`build/unit_test_work/`, because tests that use the test fixture write FMS and
parameter files to their working directory; a small wrapper script
(`build/run_mom6_unit_test.sh`) clears those transient files before each run so
re-runs start from a clean slate.  `test_MOM_file_parser`, `test_MOM_checksums`
and `test_MOM_coms_more` additionally run with two ranks (suffixed `_p2`, with
the label `mpi` and their own working directories), mirroring the `.testing`
Makefile rules.

Every test has a time limit of `MOM6_UNIT_TEST_TIMEOUT` seconds (300 by
default, 0 for none), so that a test that hangs, for example after a crash on a
system where the backtrace handler deadlocks, fails instead of stalling the run.

Some drivers fail on purpose: each has a check that fails until the issue it
cites is fixed (the message of the failing check names the issue), and a few
drivers stop early because of known crashes.  The `.testing` CI on the fork
lists the same set of expected failures.

The `pkg/test-drive` submodule (used by the `.testing` autotools build) and the
CMake fetch pin the same test-drive commit, so both build paths exercise
identical framework code.

## Structure

- `cmake/` - CMake modules (compiler flags, FMS/test-drive fetching, etc.)
- `src/*/CMakeLists.txt` - Source files per subdirectory
- `config_src/drivers/solo_driver/` - Standalone executable
- `config_src/drivers/unit_tests/` - Unit test executables (with `MOM6_UNIT_TESTS=ON`)

FMS is fetched via FetchContent and built as part of the project.
