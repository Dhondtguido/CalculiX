# =============================================================================
# CMake project: CalculiX
#
# Changelog:
#   Date        Change                        Author
#   2026-10-08  Introduced CMake              Christoph WOELFLE
# =============================================================================

# patching hooks
# CCX_SOURCE_EXCLUDES       : list of src/<basename> to remove (e.g. "utemp.f")
# CCX_SOURCE_ADDITIONS      : absolute paths of extra source files to compile
# CCX_EXTRA_COMPILE_DEFS    : additional compile definitions
# CCX_EXTRA_COMPILE_OPTIONS : additional compile options
# CCX_EXTRA_INCLUDE         : additional include directories
# CCX_EXTRA_LIBS            : additional link libraries

cmake_minimum_required(VERSION 3.28)

project(CalculiX LANGUAGES C Fortran)

# options
option(CALCULIX_INT64 "build CalculiX with 64-bit integers (ILP64)" OFF)
option(SPOOLES "enable SPOOLES solver" ON)
option(CCX_SPOOLES_MT "enable multithreaded SPOOLES (MinGW LP64)" OFF)
if(CCX_SPOOLES_MT AND (NOT MINGW OR NOT SPOOLES OR CALCULIX_INT64))
  message(FATAL_ERROR "CCX_SPOOLES_MT requires MinGW, SPOOLES=ON and LP64 indices")
endif()
option(PARDISO "enable Pardiso solver" OFF)
option(PASTIX "enable PaStiX solver" OFF)
option(PASTIX4CALCULIX "enable forked PaStiX4CalculiX solver" OFF)
option(MKL "use Intel OneAPI MKL (BLAS/LAPACK)" OFF)
option(CCX_FULL_STATIC "link MinGW dependencies statically (except optional PARDISO)" OFF)

if(CCX_FULL_STATIC)
  if(NOT MINGW OR NOT CMAKE_C_COMPILER_ID STREQUAL "GNU" OR
     NOT CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    message(FATAL_ERROR "CCX_FULL_STATIC requires MinGW GCC and gfortran (MSYS2 UCRT64)")
  endif()
  if(MKL OR PASTIX4CALCULIX OR NOT PASTIX)
    message(FATAL_ERROR
      "CCX_FULL_STATIC requires PASTIX=ON, MKL=OFF and PASTIX4CALCULIX=OFF. "
      "PARDISO may be enabled separately.")
  endif()
  if(CALCULIX_INT64 AND SPOOLES)
    message(FATAL_ERROR "SPOOLES does not support 64-bit integer indices; disable SPOOLES for ILP64.")
  elseif(NOT CALCULIX_INT64 AND NOT SPOOLES)
    message(FATAL_ERROR "The LP64 static profile currently requires SPOOLES=ON.")
  endif()
endif()

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
include(FLAGS)

# glob sources
file(GLOB_RECURSE SOURCES CONFIGURE_DEPENDS
  "${CMAKE_CURRENT_SOURCE_DIR}/src/*.c"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/*.f"
)
# remove entry point and includes
list(REMOVE_ITEM SOURCES
  "${CMAKE_CURRENT_SOURCE_DIR}/src/CalculiX.c"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/gauss.f"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/xlocal.f"
)
# PaStiX v6.4.0 compatibility: substitute src/pastix.c
if(PASTIX)
  list(APPEND CCX_SOURCE_EXCLUDES "pastix.c")
  set(_ccx_pastix_binding "${CMAKE_CURRENT_SOURCE_DIR}/cmake/compat/pastix/v6.4.0/pastix.c")
  if(CCX_FULL_STATIC)
    include(PrepareWindowsPastix)
    ccx_prepare_windows_pastix("${_ccx_pastix_binding}" _ccx_pastix_binding)
  endif()
  list(APPEND CCX_SOURCE_ADDITIONS "${_ccx_pastix_binding}")
endif()

# process source patching hooks
foreach(_f IN LISTS CCX_SOURCE_EXCLUDES)
  list(REMOVE_ITEM SOURCES "${CMAKE_CURRENT_SOURCE_DIR}/src/${_f}")
endforeach()
list(APPEND SOURCES ${CCX_SOURCE_ADDITIONS})

# machinery for updating of build time info in the binaries
set(CCX_BUILD_TIMESTAMP "${CMAKE_CURRENT_BINARY_DIR}/build.timestamp")
set(CCX_BUILD_TIMESTAMP_DEPS "${CMAKE_CURRENT_SOURCE_DIR}/src/CalculiX.c" ${SOURCES})
list(REMOVE_ITEM CCX_BUILD_TIMESTAMP_DEPS "${CMAKE_CURRENT_SOURCE_DIR}/src/buildinfo.c")
add_custom_command(
  OUTPUT "${CCX_BUILD_TIMESTAMP}"
  COMMAND ${CMAKE_COMMAND} -E touch ${CCX_BUILD_TIMESTAMP}
  DEPENDS ${CCX_BUILD_TIMESTAMP_DEPS}
)
add_custom_target(ccx_buildtime ALL DEPENDS "${CCX_BUILD_TIMESTAMP}")
set_source_files_properties(
  "${CMAKE_CURRENT_SOURCE_DIR}/src/buildinfo.c"
  PROPERTIES OBJECT_DEPENDS "${CCX_BUILD_TIMESTAMP}"
)

if(CCX_FULL_STATIC)
  add_library(ccx STATIC ${SOURCES})
else()
  add_library(ccx ${SOURCES})
endif()

# MinGW and macOS gfortran use the existing Linux Fortran name-mangling convention.
if((MINGW OR APPLE) AND CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  set(CCX_ARCH Linux)
else()
  set(CCX_ARCH ${CMAKE_SYSTEM_NAME})
endif()
target_compile_definitions(ccx PUBLIC
  ARCH=${CCX_ARCH}
  MATRIXSTORAGE
)
target_link_libraries(ccx PUBLIC flags)

add_executable(CalculiX src/CalculiX.c)
if(NOT CCX_FULL_STATIC)
  target_link_libraries(CalculiX PRIVATE ccx ${CCX_EXTRA_LIBS} ccx)  # ccx twice on link line so CCX_EXTRA_LIB can use any symbol from ccx
endif()

# process compilation and linking patching hooks
if(CCX_EXTRA_COMPILE_DEFS)
  target_compile_definitions(ccx PUBLIC ${CCX_EXTRA_COMPILE_DEFS})
endif()
if(CCX_EXTRA_INCLUDE)
  target_include_directories(ccx PUBLIC ${CCX_EXTRA_INCLUDE})
endif()
if(CCX_EXTRA_COMPILE_OPTIONS)
  target_compile_options(ccx PUBLIC ${CCX_EXTRA_COMPILE_OPTIONS})
endif()

# integer type
if(CALCULIX_INT64)
  message(STATUS "CalculiX integer size: 64-bit (ILP64)")
  target_compile_definitions(ccx PUBLIC INTSIZE64)
else()
  message(STATUS "CalculiX integer size: 32-bit (LP64)")
endif()

# OpenMP
find_package(OpenMP REQUIRED COMPONENTS C Fortran)
if(NOT CCX_FULL_STATIC)
  target_link_libraries(ccx PUBLIC OpenMP::OpenMP_C OpenMP::OpenMP_Fortran)
  if(MINGW)
    find_package(Threads REQUIRED)
    target_link_libraries(ccx PUBLIC Threads::Threads)
  endif()
endif()

# BLAS/LAPACK
if(MKL)
  if(NOT CMAKE_Fortran_COMPILER_ID MATCHES "^Intel")
    message(FATAL_ERROR "MKL requires an Intel oneAPI compiler: its OpenMP runtime (libiomp5) "
      "must match the compiler's, otherwise two OpenMP runtimes get linked into CalculiX.")
  endif()
  if(CALCULIX_INT64)
    set(MKL_INTERFACE ilp64)
  else()
    set(MKL_INTERFACE lp64)
  endif()
  find_package(MKL CONFIG REQUIRED)
  message(STATUS "Found Intel MKL: ${MKL_ROOT}")
  target_link_libraries(ccx PUBLIC MKL::MKL)
elseif(NOT CCX_FULL_STATIC)
  if(MINGW AND NOT CALCULIX_INT64 AND NOT DEFINED BLA_SIZEOF_INTEGER)
    set(BLA_SIZEOF_INTEGER 4)
  endif()
  if(CALCULIX_INT64)
    message(WARNING "building with CALCULIX_INT64=ON but MKL not found\n assert BLAS/LAPACK is ILP64 to avoid ABI mismatch")
  endif()
  find_package(BLAS REQUIRED)
  find_package(LAPACK REQUIRED)
  target_link_libraries(ccx PUBLIC
    BLAS::BLAS
    LAPACK::LAPACK
  )
endif()

# ARPACK
if(NOT CCX_FULL_STATIC)
  if((MINGW AND NOT CALCULIX_INT64) OR (APPLE AND (ARPACK_LIBRARY_FILE OR ARPACK_LIBRARY_DIR)))
    # MSYS2 also ships ARPACK with 64-bit integers. Select the LP64
    # library via the existing FindARPACK module instead of its config package.
    # On macOS, honor an explicitly selected Homebrew ARPACK library.
    find_package(ARPACK MODULE REQUIRED)
  else()
    find_package(arpackng CONFIG)
    if(NOT arpackng_FOUND)
      find_package(ARPACK CONFIG)
      if(NOT ARPACK_FOUND)
        find_package(ARPACK MODULE REQUIRED)
      endif()
    endif()
  endif()
  target_link_libraries(ccx PUBLIC ARPACK::ARPACK)
endif()
target_compile_definitions(ccx PUBLIC ARPACK)

# SPOOLES
if(SPOOLES)
  if(NOT CCX_FULL_STATIC)
    if(CCX_SPOOLES_MT)
      # Use the same installation for both SPOOLES archives and headers.
      find_package(SPOOLES MODULE REQUIRED)
      target_link_libraries(ccx PUBLIC SPOOLES::MT)
    else()
      find_package(SPOOLES CONFIG QUIET)
      if(NOT SPOOLES_FOUND)
        find_package(SPOOLES MODULE REQUIRED)
      endif()
      target_link_libraries(ccx PUBLIC SPOOLES::SPOOLES)
    endif()
  endif()
  target_compile_definitions(ccx PUBLIC SPOOLES)
  if(CCX_SPOOLES_MT)
    target_compile_definitions(ccx PRIVATE "$<$<COMPILE_LANGUAGE:C>:USE_MT=1>")
    message(STATUS "SPOOLES: multithreaded LP64 backend enabled")
  endif()
endif()

# PARDISO
if(PARDISO)
  if(CCX_FULL_STATIC)
    target_compile_definitions(ccx PUBLIC PARDISO)
  elseif(NOT MKL_FOUND)
    message(FATAL_ERROR "MKL is required for builds with PARDISO")
  else()
    target_compile_definitions(ccx PRIVATE PARDISO)
  endif()
endif()

# PaStiX
if(PASTIX OR PASTIX4CALCULIX)
  if(PASTIX AND PASTIX4CALCULIX)
    message(FATAL_ERROR
      "PaStiX and PaStiX4CalculiX are mutually exclusive."
    )
  endif()
  if(NOT CALCULIX_INT64)
    if(CCX_FULL_STATIC)
      message(STATUS "PaStiX LP64: Windows static CPU-only profile; limited numerical test coverage")
    else()
      message(WARNING
        "PaStiX with CALCULIX_INT64=OFF is an untested combination outside the Windows static CPU-only profile.")
    endif()
  endif()
  if(NOT CCX_FULL_STATIC)
    if(PASTIX)
      find_package(PASTIX CONFIG REQUIRED)
    elseif(PASTIX4CALCULIX)
      find_package(PASTIX4CALCULIX MODULE REQUIRED)
    endif()
    target_link_libraries(ccx PUBLIC PASTIX::pastix)
  endif()
  target_compile_definitions(ccx PUBLIC PASTIX)
endif()

# Use explicit archives rather than imported targets that may refer to DLLs.
if(CCX_FULL_STATIC)
  if(CALCULIX_INT64)
    # Avoid the mixed-precision STRSM crash observed with PaStiX 6.4.0
    # and OpenBLAS64 on Windows. Do not change the existing Linux builds.
    target_compile_definitions(ccx PRIVATE CCX_PASTIX_FORCE_DOUBLE)
  endif()
  include(StaticWindows)
  if(PARDISO)
    include(DynamicPardiso)
  endif()
endif()
