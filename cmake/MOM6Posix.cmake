# Detect the C library symbols and buffer sizes used by src/framework/posix.F90.
#
# This mirrors the POSIX checks in ac/configure.ac.  Without them, posix.h
# falls back to "*_missing" symbols and to a 200-byte jump buffer, so that
# setjmp-based code (for example the error trapping used by the unit tests of
# MOM_file_parser) stops with "sigsetjmp() is not implemented in this build".
#
# Sets the cache variables MOM6_SETJMP_NAME, MOM6_LONGJMP_NAME,
# MOM6_SIGSETJMP_NAME, MOM6_SIGLONGJMP_NAME, MOM6_SIZEOF_JMP_BUF and
# MOM6_SIZEOF_SIGJMP_BUF, and the function mom6_add_posix_definitions(target source).

include(CheckFunctionExists)
include(CheckTypeSize)

# Return the first symbol in the list that links, or the fallback.
function(_mom6_first_symbol out fallback)
  set(found "${fallback}")
  foreach(sym ${ARGN})
    string(MAKE_C_IDENTIFIER "MOM6_HAVE_${sym}" have_var)
    check_function_exists(${sym} ${have_var})
    if(${have_var})
      set(found "${sym}")
      break()
    endif()
  endforeach()
  set(${out} "${found}" PARENT_SCOPE)
endfunction()

if(NOT DEFINED MOM6_SIGSETJMP_NAME)
  _mom6_first_symbol(_setjmp     setjmp_missing     setjmp)
  _mom6_first_symbol(_longjmp    longjmp_missing    longjmp)
  # sigsetjmp is a macro for __sigsetjmp in glibc, so try both.
  _mom6_first_symbol(_sigsetjmp  sigsetjmp_missing  sigsetjmp __sigsetjmp)
  _mom6_first_symbol(_siglongjmp siglongjmp_missing siglongjmp)
  set(MOM6_SETJMP_NAME     "${_setjmp}"     CACHE STRING "C symbol bound to setjmp in posix.F90")
  set(MOM6_LONGJMP_NAME    "${_longjmp}"    CACHE STRING "C symbol bound to longjmp in posix.F90")
  set(MOM6_SIGSETJMP_NAME  "${_sigsetjmp}"  CACHE STRING "C symbol bound to sigsetjmp in posix.F90")
  set(MOM6_SIGLONGJMP_NAME "${_siglongjmp}" CACHE STRING "C symbol bound to siglongjmp in posix.F90")
endif()

set(CMAKE_EXTRA_INCLUDE_FILES setjmp.h)
check_type_size(jmp_buf MOM6_SIZEOF_JMP_BUF)
check_type_size(sigjmp_buf MOM6_SIZEOF_SIGJMP_BUF)
unset(CMAKE_EXTRA_INCLUDE_FILES)

message(STATUS "MOM6 POSIX: setjmp=${MOM6_SETJMP_NAME} longjmp=${MOM6_LONGJMP_NAME} "
               "sigsetjmp=${MOM6_SIGSETJMP_NAME} siglongjmp=${MOM6_SIGLONGJMP_NAME} "
               "sizeof(jmp_buf)=${MOM6_SIZEOF_JMP_BUF} sizeof(sigjmp_buf)=${MOM6_SIZEOF_SIGJMP_BUF}")

# Add the definitions to one source file (posix.F90) of a target, so that only
# that file is recompiled when they change.
function(mom6_add_posix_definitions target source)
  set(defs
    SETJMP_NAME="${MOM6_SETJMP_NAME}"
    LONGJMP_NAME="${MOM6_LONGJMP_NAME}"
    SIGSETJMP_NAME="${MOM6_SIGSETJMP_NAME}"
    SIGLONGJMP_NAME="${MOM6_SIGLONGJMP_NAME}"
  )
  if(MOM6_SIZEOF_JMP_BUF)
    list(APPEND defs SIZEOF_JMP_BUF=${MOM6_SIZEOF_JMP_BUF})
  endif()
  if(MOM6_SIZEOF_SIGJMP_BUF)
    list(APPEND defs SIZEOF_SIGJMP_BUF=${MOM6_SIZEOF_SIGJMP_BUF})
  endif()
  set_property(SOURCE ${source} TARGET_DIRECTORY ${target}
               APPEND PROPERTY COMPILE_DEFINITIONS ${defs})
endfunction()
