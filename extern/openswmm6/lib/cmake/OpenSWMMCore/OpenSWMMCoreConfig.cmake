
####### Expanded from @PACKAGE_INIT@ by configure_package_config_file() #######
####### Any changes to this file will be overwritten by the next CMake run ####
####### The input file was OpenSWMMCoreConfig.cmake.in                            ########

get_filename_component(PACKAGE_PREFIX_DIR "${CMAKE_CURRENT_LIST_DIR}/../../../" ABSOLUTE)

macro(set_and_check _var _file)
  set(${_var} "${_file}")
  if(NOT EXISTS "${_file}")
    message(FATAL_ERROR "File or directory ${_file} referenced by variable ${_var} does not exist !")
  endif()
endmacro()

macro(check_required_components _NAME)
  foreach(comp ${${_NAME}_FIND_COMPONENTS})
    if(NOT ${_NAME}_${comp}_FOUND)
      if(${_NAME}_FIND_REQUIRED_${comp})
        set(${_NAME}_FOUND FALSE)
      endif()
    endif()
  endforeach()
endmacro()

####################################################################################

include(CMakeFindDependencyMacro)

# Platform-specific dependencies
if(UNIX AND NOT APPLE)
    find_dependency(Threads)
endif()

# Include the targets file
include("${CMAKE_CURRENT_LIST_DIR}/OpenSWMMCoreTargets.cmake")

# Provide portable variables for consumers
set_and_check(OpenSWMMCore_INCLUDE_DIR "${PACKAGE_PREFIX_DIR}/include")
set_and_check(OpenSWMMCore_LIB_DIR "${PACKAGE_PREFIX_DIR}/lib")

# Set convenience variables
set(OpenSWMMCore_INCLUDE_DIRS "${OpenSWMMCore_INCLUDE_DIR}")
set(OpenSWMMCore_LIBRARY_DIRS "${OpenSWMMCore_LIB_DIR}")
set(OpenSWMMCore_VERSION "6.0.0")

# Check required components
check_required_components(OpenSWMMCore)
