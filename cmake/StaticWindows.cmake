# Full-static link profile for GCC/gfortran on MSYS2 UCRT64.
# Use matching LP64 or ILP64 archives from the selected MinGW prefix.

if(NOT CCX_FULL_STATIC OR NOT MINGW)
  message(FATAL_ERROR "StaticWindows.cmake requires CCX_FULL_STATIC=ON and MinGW")
endif()
if(NOT PASTIX OR (CALCULIX_INT64 AND SPOOLES))
  message(FATAL_ERROR "MSYS2 static profile requires PaStiX; ILP64 excludes SPOOLES.")
endif()
if(CALCULIX_INT64)
  set(_ccx_index_bytes 8)
  set(_ccx_arpack arpack_64)
  set(_ccx_openblas openblas_64)
else()
  set(_ccx_index_bytes 4)
  set(_ccx_arpack arpack)
  set(_ccx_openblas openblas)
endif()
if(DEFINED BLA_SIZEOF_INTEGER AND NOT BLA_SIZEOF_INTEGER STREQUAL "${_ccx_index_bytes}")
  message(FATAL_ERROR "BLA_SIZEOF_INTEGER must match CALCULIX_INT64 in the static profile.")
endif()

# Compiler: C:/msys64/ucrt64/bin/gcc.exe -> prefix C:/msys64/ucrt64.
get_filename_component(_ccx_gcc_bin "${CMAKE_C_COMPILER}" DIRECTORY)
get_filename_component(_ccx_gcc_prefix "${_ccx_gcc_bin}" DIRECTORY)
set(CCX_STATIC_PREFIX "${_ccx_gcc_prefix}" CACHE PATH
  "MSYS2 UCRT64 toolchain prefix")
set(CCX_STATIC_LIBDIR "${CCX_STATIC_PREFIX}/lib" CACHE PATH
  "MSYS2 UCRT64 static archive directory")

# PaStiX and its bundled SPM can come from a separate CPU-only installation.
# Keep the headers and all three solver archives from the same build.
set(CCX_STATIC_PASTIX_PREFIX "${CCX_STATIC_PREFIX}" CACHE PATH
  "Prefix of the matching static PaStiX installation")
if(CCX_STATIC_PASTIX_PREFIX STREQUAL CCX_STATIC_PREFIX)
  set(_ccx_pastix_default_libdir "${CCX_STATIC_LIBDIR}")
else()
  set(_ccx_pastix_default_libdir "${CCX_STATIC_PASTIX_PREFIX}/lib")
endif()
set(CCX_STATIC_PASTIX_LIBDIR "${_ccx_pastix_default_libdir}" CACHE PATH
  "Directory containing the matching static PaStiX and SPM archives")

message(STATUS "CalculiX: full-static MSYS2 build, libdir=${CCX_STATIC_LIBDIR}")
message(STATUS "CalculiX: static PaStiX, libdir=${CCX_STATIC_PASTIX_LIBDIR}")

if(NOT EXISTS "${CCX_STATIC_PASTIX_PREFIX}/include/pastix.h" OR
   NOT EXISTS "${CCX_STATIC_PASTIX_PREFIX}/include/spm.h")
  message(FATAL_ERROR "Matching PaStiX/SPM headers not found under CCX_STATIC_PASTIX_PREFIX")
endif()
target_include_directories(ccx BEFORE PUBLIC "${CCX_STATIC_PASTIX_PREFIX}/include")

target_include_directories(ccx PUBLIC
  "${CCX_STATIC_PREFIX}/include"
  "${CCX_STATIC_PREFIX}/include/spooles"
)

# Find OpenMP for feature checking, but do not link imported OpenMP targets;
# they would reintroduce libgomp.dll.a into the final link line.
target_compile_options(ccx PUBLIC
  "$<$<COMPILE_LANGUAGE:C>:-fopenmp>"
  "$<$<COMPILE_LANGUAGE:Fortran>:-fopenmp>"
)

set(_ccx_win_archive_names
  ${_ccx_arpack}
  pastix
  pastix_kernels
  spm
  hwloc
  ltdl
  scotch
  scotcherr
  z
  ${_ccx_openblas}
  gomp
  gfortran
  quadmath
)
if(CALCULIX_INT64)
  # The ILP64 helper uses SCOTCH64 only, not the LP64 METIS library.
  list(APPEND _ccx_win_archive_names bz2 lzma)
else()
  list(PREPEND _ccx_win_archive_names spooles metis)
  if(CCX_SPOOLES_MT)
    if(NOT EXISTS "${CCX_STATIC_PREFIX}/include/spooles/MT/spoolesMT.h")
      message(FATAL_ERROR "Missing matching SPOOLES MT headers")
    endif()
    list(PREPEND _ccx_win_archive_names spoolesMT)
  endif()
endif()

set(_ccx_win_archives "")
foreach(_name IN LISTS _ccx_win_archive_names)
  if(_name MATCHES "^(pastix|pastix_kernels|spm)$")
    set(_path "${CCX_STATIC_PASTIX_LIBDIR}/lib${_name}.a")
  else()
    set(_path "${CCX_STATIC_LIBDIR}/lib${_name}.a")
  endif()
  if(NOT EXISTS "${_path}")
    message(FATAL_ERROR "Missing required static archive: ${_path}")
  endif()
  list(APPEND _ccx_win_archives "${_path}")
endforeach()

# The stock MSYS2 PaStiX archive may depend on StarPU, which in turn can
# depend on OpenCL and other DLLs. Reject this dependency at configure time
# rather than silently adding import libraries to the full-static profile.
execute_process(
  COMMAND "${CMAKE_NM}" -u "${CCX_STATIC_PASTIX_LIBDIR}/libpastix.a"
  RESULT_VARIABLE _ccx_pastix_nm_result
  OUTPUT_VARIABLE _ccx_pastix_undefined
  ERROR_VARIABLE _ccx_pastix_nm_error
)
if(NOT _ccx_pastix_nm_result STREQUAL "0")
  message(FATAL_ERROR "Cannot inspect static PaStiX archive: ${_ccx_pastix_nm_error}")
endif()
if(_ccx_pastix_undefined MATCHES "pastix_starpu_init|pastix_starpu_finalize|starpu_sparse_matrix_init")
  message(FATAL_ERROR
    "Static PaStiX requires StarPU. For a self-contained CalculiX executable, "
    "build PaStiX 6.4.0 with PASTIX_WITH_STARPU=OFF and "
    "set CCX_STATIC_PASTIX_PREFIX to that installation (see INSTALL.md).")
endif()
unset(_ccx_pastix_undefined)

# Verify matching PaStiX, SPM and SCOTCH integer headers.
include(CheckCSourceCompiles)
unset(CCX_PASTIX_MATCHING_INTEGER_HEADERS CACHE)
set(_ccx_saved_required_includes "${CMAKE_REQUIRED_INCLUDES}")
set(CMAKE_REQUIRED_INCLUDES "${CCX_STATIC_PASTIX_PREFIX}/include;${CCX_STATIC_PREFIX}/include")
check_c_source_compiles(
  "#include <pastix.h>\n#include <spm.h>\n#include <scotch.h>\n_Static_assert(sizeof(pastix_int_t) == ${_ccx_index_bytes}, \"PaStiX integer size mismatch\");\n_Static_assert(sizeof(spm_int_t) == ${_ccx_index_bytes}, \"SPM integer size mismatch\");\n_Static_assert(sizeof(SCOTCH_Num) == ${_ccx_index_bytes}, \"SCOTCH integer size mismatch\");\nint main(void) {return 0;}\n"
  CCX_PASTIX_MATCHING_INTEGER_HEADERS)
set(CMAKE_REQUIRED_INCLUDES "${_ccx_saved_required_includes}")
if(NOT CCX_PASTIX_MATCHING_INTEGER_HEADERS)
  message(FATAL_ERROR "PaStiX, SPM and SCOTCH headers must all match the CalculiX integer size (${_ccx_index_bytes} bytes).")
endif()

# CMake can append the implicit libraries detected during the Fortran
# compiler probe to a C-driven link. An explicit -lgcc_s on that list
# is not overridden by the driver's -static-libgcc option.
# Resolve the compiler's own static GCC/SEH archives without relying on
# the unversioned MSYS2 library directory.
foreach(_archive IN ITEMS libgcc.a libgcc_eh.a)
  execute_process(
    COMMAND "${CMAKE_C_COMPILER}" "-print-file-name=${_archive}"
    RESULT_VARIABLE _ccx_gcc_result
    OUTPUT_VARIABLE _ccx_gcc_archive
    OUTPUT_STRIP_TRAILING_WHITESPACE
  )
  if(NOT _ccx_gcc_result STREQUAL "0" OR
     NOT IS_ABSOLUTE "${_ccx_gcc_archive}" OR
     NOT EXISTS "${_ccx_gcc_archive}")
    message(FATAL_ERROR "Missing GCC static runtime archive: ${_archive}")
  endif()
  file(TO_CMAKE_PATH "${_ccx_gcc_archive}" _ccx_gcc_archive)
  list(APPEND _ccx_win_archives "${_ccx_gcc_archive}")
  message(STATUS "CalculiX: static GCC runtime ${_ccx_gcc_archive}")
endforeach()

# Keep this adjustment local to the full-static MinGW build. Remove
# explicit shared GCC runtime entries, but retain other implicit
# platform libraries and their ordering.
foreach(_lang IN ITEMS C Fortran)
  message(STATUS "CalculiX: ${_lang} implicit libraries before static filtering: ${CMAKE_${_lang}_IMPLICIT_LINK_LIBRARIES}")
  list(FILTER CMAKE_${_lang}_IMPLICIT_LINK_LIBRARIES EXCLUDE REGEX
    "(^|[/\\\\])(-l)?(lib)?gcc_s(_seh|_sjlj|_dw2)?(-1)?([.]dll([.]a)?|[.]a|[.]lib)?$")
  message(STATUS "CalculiX: ${_lang} implicit libraries after static filtering: ${CMAKE_${_lang}_IMPLICIT_LINK_LIBRARIES}")
endforeach()

# CMake 3.28+ RESCAN groups archives as --start-group / --end-group on
# MinGW/GNU ld, reproducing the known working manual link command.
string(JOIN "," _ccx_win_link_group ccx ${CCX_EXTRA_LIBS} ${_ccx_win_archives})
target_link_libraries(CalculiX PRIVATE
  "$<LINK_GROUP:RESCAN,${_ccx_win_link_group}>"
  mingwthrd
  pthread
  m
  gdi32
)
target_link_options(CalculiX PRIVATE
  -static
  -static-libgcc
  -static-libgfortran
  -static-libstdc++
)
