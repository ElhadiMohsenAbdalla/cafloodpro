#----------------------------------------------------------------
# Generated CMake target import file for configuration "Release".
#----------------------------------------------------------------

# Commands may need to know the format version.
set(CMAKE_IMPORT_FILE_VERSION 1)

# Import target "OpenSWMMCore::openswmm_legacy_engine" for configuration "Release"
set_property(TARGET OpenSWMMCore::openswmm_legacy_engine APPEND PROPERTY IMPORTED_CONFIGURATIONS RELEASE)
set_target_properties(OpenSWMMCore::openswmm_legacy_engine PROPERTIES
  IMPORTED_IMPLIB_RELEASE "${_IMPORT_PREFIX}/lib/openswmm.legacy.engine.lib"
  IMPORTED_LOCATION_RELEASE "${_IMPORT_PREFIX}/bin/openswmm.legacy.engine.dll"
  )

list(APPEND _cmake_import_check_targets OpenSWMMCore::openswmm_legacy_engine )
list(APPEND _cmake_import_check_files_for_OpenSWMMCore::openswmm_legacy_engine "${_IMPORT_PREFIX}/lib/openswmm.legacy.engine.lib" "${_IMPORT_PREFIX}/bin/openswmm.legacy.engine.dll" )

# Import target "OpenSWMMCore::openswmm_legacy_output" for configuration "Release"
set_property(TARGET OpenSWMMCore::openswmm_legacy_output APPEND PROPERTY IMPORTED_CONFIGURATIONS RELEASE)
set_target_properties(OpenSWMMCore::openswmm_legacy_output PROPERTIES
  IMPORTED_IMPLIB_RELEASE "${_IMPORT_PREFIX}/lib/openswmm.legacy.output.lib"
  IMPORTED_LOCATION_RELEASE "${_IMPORT_PREFIX}/bin/openswmm.legacy.output.dll"
  )

list(APPEND _cmake_import_check_targets OpenSWMMCore::openswmm_legacy_output )
list(APPEND _cmake_import_check_files_for_OpenSWMMCore::openswmm_legacy_output "${_IMPORT_PREFIX}/lib/openswmm.legacy.output.lib" "${_IMPORT_PREFIX}/bin/openswmm.legacy.output.dll" )

# Import target "OpenSWMMCore::openswmm_engine" for configuration "Release"
set_property(TARGET OpenSWMMCore::openswmm_engine APPEND PROPERTY IMPORTED_CONFIGURATIONS RELEASE)
set_target_properties(OpenSWMMCore::openswmm_engine PROPERTIES
  IMPORTED_IMPLIB_RELEASE "${_IMPORT_PREFIX}/lib/openswmm.engine.lib"
  IMPORTED_LOCATION_RELEASE "${_IMPORT_PREFIX}/bin/openswmm.engine.dll"
  )

list(APPEND _cmake_import_check_targets OpenSWMMCore::openswmm_engine )
list(APPEND _cmake_import_check_files_for_OpenSWMMCore::openswmm_engine "${_IMPORT_PREFIX}/lib/openswmm.engine.lib" "${_IMPORT_PREFIX}/bin/openswmm.engine.dll" )

# Commands beyond this point should not need to know the version.
set(CMAKE_IMPORT_FILE_VERSION)
