add_library(flags INTERFACE)

# Integer ABI and preprocessing must be consistent across configurations.
target_compile_options(flags INTERFACE
  "$<$<AND:$<BOOL:${CALCULIX_INT64}>,$<COMPILE_LANG_AND_ID:Fortran,GNU>>:-fdefault-integer-8>"
  "$<$<AND:$<BOOL:${CALCULIX_INT64}>,$<COMPILE_LANG_AND_ID:Fortran,LLVMFlang,IntelLLVM,Intel>>:-i8>"
  "$<$<AND:$<CONFIG:Release,RelWithDebInfo,Debug>,$<COMPILE_LANG_AND_ID:Fortran,GNU,LLVMFlang>>:-cpp>"
  "$<$<AND:$<CONFIG:Release,RelWithDebInfo,Debug>,$<COMPILE_LANG_AND_ID:Fortran,IntelLLVM,Intel>>:-fpp>"
  "$<$<AND:$<CONFIG:Release,RelWithDebInfo>,$<COMPILE_LANG_AND_ID:C,IntelLLVM>>:-fpic>"
  "$<$<AND:$<CONFIG:Release,RelWithDebInfo>,$<COMPILE_LANG_AND_ID:Fortran,IntelLLVM>>:-fpic>"

  # Preserve the existing optimized-with-debug profile.
  "$<$<AND:$<CONFIG:RelWithDebInfo>,$<COMPILE_LANG_AND_ID:C,GNU,Clang,AppleClang,IntelLLVM,Intel>>:-O3;-fno-omit-frame-pointer>"
  "$<$<AND:$<CONFIG:RelWithDebInfo>,$<COMPILE_LANG_AND_ID:Fortran,GNU,LLVMFlang,IntelLLVM,Intel>>:-O3;-fno-omit-frame-pointer>"

  "$<$<AND:$<CONFIG:Debug>,$<COMPILE_LANG_AND_ID:C,GNU,Clang,AppleClang,IntelLLVM,Intel>>:-Wall>"
  "$<$<AND:$<CONFIG:Debug>,$<COMPILE_LANG_AND_ID:Fortran,GNU,LLVMFlang,IntelLLVM,Intel>>:-Wall>"
  "$<$<AND:$<CONFIG:Debug>,$<COMPILE_LANG_AND_ID:C,IntelLLVM>>:-fpic;-fno-omit-frame-pointer;-fsanitize=address>"
  "$<$<AND:$<CONFIG:Debug>,$<COMPILE_LANG_AND_ID:Fortran,IntelLLVM>>:-fpic;-fno-omit-frame-pointer;-fsanitize=address>"
)
target_link_options(flags INTERFACE
  "$<$<AND:$<CONFIG:Debug>,$<LINK_LANG_AND_ID:C,IntelLLVM>>:-fsanitize=address>"
  "$<$<AND:$<CONFIG:Debug>,$<LINK_LANG_AND_ID:Fortran,IntelLLVM>>:-fsanitize=address>"
)
