include_guard(GLOBAL)

# user overrides
set(ARPACK_ROOT "" CACHE PATH "Prefix where ARPACK is installed")
set(ARPACK_LIBRARY_FILE "" CACHE FILEPATH "Full path to libarpack")
set(ARPACK_LIBRARY_DIR "" CACHE FILEPATH "Deprecated alias: full path to libarpack")
if(ARPACK_LIBRARY_DIR AND ARPACK_LIBRARY_FILE AND NOT ARPACK_LIBRARY_DIR STREQUAL ARPACK_LIBRARY_FILE)
  message(FATAL_ERROR "Conflicting ARPACK_LIBRARY_DIR and ARPACK_LIBRARY_FILE paths")
endif()
if(NOT ARPACK_LIBRARY_FILE AND ARPACK_LIBRARY_DIR)
  set(ARPACK_LIBRARY_FILE "${ARPACK_LIBRARY_DIR}")
endif()

# resolve library
if(ARPACK_LIBRARY_FILE)

  if(NOT EXISTS "${ARPACK_LIBRARY_FILE}")
    message(FATAL_ERROR "ARPACK_LIBRARY_FILE does not exist: ${ARPACK_LIBRARY_FILE}")
  endif()

  set(_arpack_lib "${ARPACK_LIBRARY_FILE}")

else()

  find_library(_arpack_lib
    NAMES arpack arpack_ng
    HINTS
    ${ARPACK_ROOT}
    PATH_SUFFIXES
    lib lib64 lib/x86_64-linux-gnu
  )

endif()

include(FindPackageHandleStandardArgs)

find_package_handle_standard_args(ARPACK
  REQUIRED_VARS _arpack_lib
)

if(NOT ARPACK_FOUND)
  message(FATAL_ERROR
    "ARPACK not found.\n"
    "Please provide either:\n"
    "  -DARPACK_LIBRARY_FILE=/path/to/libarpack\n"
    "or\n"
    "  -DARPACK_ROOT=/path/to/arpack/root\n"
  )
endif()

if(ARPACK_FOUND AND NOT TARGET ARPACK::ARPACK)

  add_library(ARPACK::ARPACK UNKNOWN IMPORTED)

  set_target_properties(ARPACK::ARPACK PROPERTIES
    IMPORTED_LOCATION "${_arpack_lib}"
  )

endif()
