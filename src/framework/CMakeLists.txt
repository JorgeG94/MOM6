target_sources(mom6_core PRIVATE
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_array_transform.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_ANN.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_checksums.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_coms.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_coupler_types.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_cpu_clock.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_data_override.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_diag_mediator.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_diag_buffers.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_diag_remap.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_document.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_domains.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_dyn_horgrid.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_ensemble_manager.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_error_handler.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_file_parser.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_get_input.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_hor_index.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_horizontal_regridding.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_interpolate.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_intrinsic_functions.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/intrinsics/MOM_exp.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/intrinsics/MOM_exp_data_n128.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/intrinsics/MOM_log.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/intrinsics/MOM_log_data_n128.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_io.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_io_file.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_murmur_hash.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_netcdf.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_random.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_restart.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_safe_alloc.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_string_functions.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_time_manager.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_unique_scales.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_unit_scaling.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_unit_testing.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/MOM_write_cputime.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/numerical_testing_type.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/posix.F90
  ${CMAKE_CURRENT_SOURCE_DIR}/testing/MOM_file_parser_tests.F90
)

# posix.F90 binds to C library symbols whose names and buffer sizes are found
# by cmake/MOM6Posix.cmake, as ac/configure.ac does for the Makefile build.
include(MOM6Posix)
mom6_add_posix_definitions(mom6_core ${CMAKE_CURRENT_SOURCE_DIR}/posix.F90)
