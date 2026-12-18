# Keep the upstream CalculiX PaStiX binding unchanged in the source tree.
# Apply the historical Windows static workaround to a private build copy only.
function(ccx_prepare_windows_pastix original output_var)
  find_program(CCX_PATCH_EXECUTABLE NAMES patch REQUIRED)
  get_filename_component(_original_dir "${original}" DIRECTORY)
  set(_patch "${CMAKE_CURRENT_FUNCTION_LIST_DIR}/patches/pastix-6.4.0/windows-ccx-binding.patch")
  set(_work "${CMAKE_CURRENT_BINARY_DIR}/generated/pastix-patch")
  set(_output "${CMAKE_CURRENT_BINARY_DIR}/generated/pastix/pastix.c")
  file(MAKE_DIRECTORY "${_work}" "${CMAKE_CURRENT_BINARY_DIR}/generated/pastix")
  # Track both original and patch; recreate a clean private copy on configure.
  configure_file("${original}" "${_work}/pastix.c" COPYONLY)
  configure_file("${_patch}" "${_work}/windows-ccx-binding.patch" COPYONLY)
  foreach(_mode IN ITEMS check apply)
    set(_args --batch --forward --fuzz=0)
    if(_mode STREQUAL "check")
      list(APPEND _args --dry-run)
    endif()
    execute_process(
      COMMAND "${CCX_PATCH_EXECUTABLE}" ${_args} pastix.c windows-ccx-binding.patch
      WORKING_DIRECTORY "${_work}"
      RESULT_VARIABLE _result
      OUTPUT_VARIABLE _stdout
      ERROR_VARIABLE _stderr
    )
    if(NOT _result STREQUAL "0")
      message(FATAL_ERROR "Windows PaStiX binding patch (${_mode}) failed: ${_stdout}\n${_stderr}")
    endif()
  endforeach()
  # Keep the final timestamp if the generated content is unchanged.
  configure_file("${_work}/pastix.c" "${_output}" COPYONLY)
  # Original binding includes ../../../../src/*.h relative to its directory.
  set_property(SOURCE "${_output}" APPEND PROPERTY INCLUDE_DIRECTORIES "${_original_dir}")
  message(STATUS "Windows PaStiX: using private build-directory compatibility binding")
  set(${output_var} "${_output}" PARENT_SCOPE)
endfunction()
