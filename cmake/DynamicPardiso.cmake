# Dynamic Intel oneMKL PARDISO alongside the static CalculiX dependency set.
# This file is included only with CCX_FULL_STATIC=ON and PARDISO=ON.
# MKL=OFF intentionally retains static OpenBLAS for BLAS/LAPACK.

if(NOT CCX_FULL_STATIC OR NOT PARDISO OR MKL)
  message(FATAL_ERROR
    "DynamicPardiso.cmake requires CCX_FULL_STATIC=ON, PARDISO=ON, MKL=OFF")
endif()

set(CCX_PARDISO_LINK_LIBRARY "" CACHE FILEPATH
  "Intel oneMKL runtime import library (mkl_rt.lib or libmkl_rt.dll.a)")
set(CCX_PARDISO_INCLUDE_DIR "" CACHE PATH
  "Directory containing Intel oneMKL mkl_service.h")

# An optional convenience if MKLROOT is defined (without guessing the binary).
if(NOT CCX_PARDISO_INCLUDE_DIR AND DEFINED ENV{MKLROOT})
  find_path(_ccx_mkl_service_dir NAMES mkl_service.h
    HINTS "$ENV{MKLROOT}/include" NO_DEFAULT_PATH)
  if(_ccx_mkl_service_dir)
    set(CCX_PARDISO_INCLUDE_DIR "${_ccx_mkl_service_dir}" CACHE PATH
      "Directory containing Intel oneMKL mkl_service.h" FORCE)
  endif()
endif()

if(NOT CCX_PARDISO_LINK_LIBRARY OR NOT IS_ABSOLUTE "${CCX_PARDISO_LINK_LIBRARY}"
   OR NOT EXISTS "${CCX_PARDISO_LINK_LIBRARY}")
  message(FATAL_ERROR
    "Dynamic PARDISO needs an absolute path to an existing oneMKL link library. "
    "Set -DCCX_PARDISO_LINK_LIBRARY=C:/path/to/mkl_rt.lib "
    "(or libmkl_rt.dll.a). This is an IMPORT library, not a static MKL archive.")
endif()
if(NOT CCX_PARDISO_LINK_LIBRARY MATCHES "(\\.dll\\.a|\\.lib)$")
  message(FATAL_ERROR
    "Windows PARDISO expects an import library (.lib or .dll.a). "
    "Do not pass an MKL static archive or DLL; generate an import library if needed.")
endif()
if(NOT CCX_PARDISO_INCLUDE_DIR OR
   NOT EXISTS "${CCX_PARDISO_INCLUDE_DIR}/mkl_service.h")
  message(FATAL_ERROR
    "Missing mkl_service.h. Set -DCCX_PARDISO_INCLUDE_DIR=C:/path/to/mkl/include")
endif()

# CalculiX src/pardiso.c directly includes mkl_service.h, calls
# mkl_domain_set_num_threads(), and calls the Fortran pardiso_ ABI.
target_include_directories(ccx PRIVATE "${CCX_PARDISO_INCLUDE_DIR}")

include(CheckCSourceCompiles)
unset(CCX_HAS_MKL_SERVICE_H CACHE)
set(_ccx_mkl_old_includes "${CMAKE_REQUIRED_INCLUDES}")
set(CMAKE_REQUIRED_INCLUDES "${CCX_PARDISO_INCLUDE_DIR}")
check_c_source_compiles(
  "#include <mkl_service.h>\nint main(void) { (void)MKL_DOMAIN_PARDISO; return 0; }\n"
  CCX_HAS_MKL_SERVICE_H)
set(CMAKE_REQUIRED_INCLUDES "${_ccx_mkl_old_includes}")
if(NOT CCX_HAS_MKL_SERVICE_H)
  message(FATAL_ERROR
    "The selected MKL headers do not expose MKL_DOMAIN_PARDISO")
endif()

# Order matters: this import library is AFTER ccx and the static RESCAN group.
# All other dependencies remain static. MKL's own dependent DLLs are dynamic.
target_link_libraries(CalculiX PRIVATE "${CCX_PARDISO_LINK_LIBRARY}")

message(STATUS
  "CalculiX: mixed static + dynamic PARDISO: ${CCX_PARDISO_LINK_LIBRARY}")
if(CALCULIX_INT64)
  set(_ccx_mkl_interface ILP64)
else()
  set(_ccx_mkl_interface LP64)
endif()
message(STATUS
  "At run time set MKL_INTERFACE_LAYER=${_ccx_mkl_interface} and "
  "MKL_THREADING_LAYER=SEQUENTIAL (avoids Intel OpenMP alongside static libgomp). "
  "Sequential MKL PARDISO will not use multiple MKL threads. "
  "Make the corresponding oneMKL DLL(s) available via PATH/loader search path.")
