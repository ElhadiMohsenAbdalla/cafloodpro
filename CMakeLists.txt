########### ADD CAFLOOD application ###############

# Application that performs a 2D flood modelling using cellular
# automata model(s) and it is implemented using the CAAPI.

# The sources are grouped in three directories under src:
#   common   the command line, the setup file and the simulation store,
#   caflood  the surface model and its input/output managers,
#   cafswmm  the coupling with a sewer model.
# The CA functions are in the ca directory and the third party sewer
# libraries are in extern.

### Set up the application configuration
cmake_policy(SET CMP0054 NEW)

option(ENABLE_SWMM6 "Enable OpenSWMM6 support" OFF)

# The exchange writes the water depth of the cell of a node. With this
# off it writes through the pointer of the buffer, which is the fastest
# way when the memory is that of the host. With it on it goes through
# the applyExchange CA function and reads the cells through the point
# list of the buffer, which is the only way when the buffers live in
# the memory of a device. It is needed by the OpenCL implementation and
# costs a little on the others.
option(CAFSWMM_KERNEL_EXCHANGE
  "Apply the surface/sewer exchange through the applyExchange CA function" OFF)

if(CAFSWMM_KERNEL_EXCHANGE)
  if(WIN32)
    add_definitions( /DCAFSWMM_KERNEL_EXCHANGE )
  else()
    add_definitions( -DCAFSWMM_KERNEL_EXCHANGE )
  endif()
  message(STATUS
    "[${CAAPI_APP_NAME}]: the exchange goes through the applyExchange CA function")
endif()

# The main source of the app.
set(CAAPI_APP_MAIN "src/main.cpp")

# The source of the app. The files are listed one by one rather than
# globbed so that a new file is not picked up silently without the
# cache being regenerated.
set(CAAPI_APP_SOURCES
  src/common/ArgsData.cpp
  src/common/Setup.cpp

  src/caflood/CAFlood.cpp
  src/caflood/GDAL_Functions.cpp
  src/caflood/Inflow.cpp
  src/caflood/Rain.cpp
  src/caflood/RasterGrid.cpp
  src/caflood/SpatialTemporal.cpp
  src/caflood/SpatialTemporalDense.cpp
  src/caflood/TSPlot.cpp
  src/caflood/TimePlot.cpp
  src/caflood/WaterBalanceCSVLogger.cpp
  src/caflood/WaterLevel.cpp
  src/caflood/postProc.cpp
  src/caflood/preProc.cpp
  src/caflood/terrainInfo.cpp

  src/cafswmm/CAFSWMM.cpp
  src/cafswmm/CouplingController.cpp
  src/cafswmm/FootprintBuilder.cpp
  src/cafswmm/SewerManager.cpp
  src/cafswmm/Swmm5Engine.cpp
  src/cafswmm/SwmmInpReader.cpp
)

# The headers of the app.
set(CAAPI_APP_HEADERS
  src/common/ArgsData.hpp
  src/common/Setup.hpp
  src/common/SetupSchema.hpp
  src/common/SimulationStore.hpp
  src/common/caFloodpro_app.h

  src/caflood/CAFlood.hpp
  src/caflood/GDAL_Functions.hpp
  src/caflood/Inflow.hpp
  src/caflood/Rain.hpp
  src/caflood/RasterGrid.hpp
  src/caflood/SpatialTemporal.hpp
  src/caflood/SpatialTemporalDense.hpp
  src/caflood/TSPlot.hpp
  src/caflood/TimePlot.hpp
  src/caflood/WaterBalanceCSVLogger.hpp
  src/caflood/WaterLevel.hpp

  src/cafswmm/CAFSWMM.hpp
  src/cafswmm/CouplingController.hpp
  src/cafswmm/FootprintBuilder.hpp
  src/cafswmm/ISwmmEngine.hpp
  src/cafswmm/SewerManager.hpp
  src/cafswmm/Swmm5Engine.hpp
  src/cafswmm/SwmmInpReader.hpp
)

# The OpenSWMM6 engine is optional since it needs a library that is
# not distributed for every platform. Asking for it where the library
# does not exist would compile the engine against headers that are
# never found, so it is refused here instead.
if(ENABLE_SWMM6 AND NOT WIN32)
  message(WARNING
    "[${CAAPI_APP_NAME}]: ENABLE_SWMM6 is only supported on Windows, "
    "where the OpenSWMM 6 library is distributed. Building with SWMM 5 only.")
  set(ENABLE_SWMM6 OFF)
endif()

if(ENABLE_SWMM6)
  list(APPEND CAAPI_APP_SOURCES src/cafswmm/Swmm6Engine.cpp)
  list(APPEND CAAPI_APP_HEADERS src/cafswmm/Swmm6Engine.hpp)
endif()

# The data
set(CAAPI_APP_DATA "NEWS;LICENSE;AUTHORS;Version.txt;CMakeLists.txt")

# Find the CA functions
set(CAAPI_APP_CAFUNCTIONS)
set(CAAPI_IMPL_HEADERS)


############# ADD SWMM directory ##################################

###########################################################
# OpenSWMM5
###########################################################

include_directories(${CMAKE_CURRENT_SOURCE_DIR}/extern/swmm5)




####################### Net CDF rainFall ###########################

SET(CAAPI_NETCDF_OPTION OFF CACHE BOOL "Enable GDAL or not?")

if(CAAPI_NETCDF_OPTION)


    find_path (NETCDF_INCLUDES_C netcdf.h HINTS NETCDF_DIR NETCDF_DIR)
    message(" inc =  ${NETCDF_INCLUDES_C}  ")
    find_library (NETCDF_LIBRARIES_C  NAMES netcdf)
    message(" lib =  ${NETCDF_LIBRARIES_C}  ")

#find_path(NETCDF_INCLUDES_CXX NAMES netcdf
#        HINTS ${NETCDF_CXX_ROOT} PATH_SUFFIXES include)
#    find_library(NETCDF_LIBRARIES_CXX NAMES netcdf_c++4 netcdf-cxx4
#        HINTS ${NETCDF_CXX_ROOT} PATH_SUFFIXES lib)



    # add definition to activate code segments
    if (WIN32)
        add_definitions( /DCAAPI_NETCDF_OPTION=1 )
    else()
        add_definitions( -DCAAPI_NETCDF_OPTION=1 )
    endif()

    # Add the directory with the GDAL includes
    #list(APPEND CAAPI_HEADERS ${GDAL_INCLUDE_DIR})
    # Add the needed directories into the compilation
    #include_directories(${netCDF_INCLUDE_DIR})
    #MESSAGE("[${netCDF_INCLUDE_DIR}]: netCDF_INCLUDE_DIR")
    include_directories(${NETCDF_INCLUDES_C})
    list(APPEND CAAPI_HEADERS ${NETCDF_INCLUDES_C})

    #ADD_LIBRARY(netCDF_LIBRARIES STATIC IMPORTED)

    # Add the GDAL libraries
    #MESSAGE("[${CAAPI_IMPL_LIBRARIES}]: CAAPI_IMPL_LIBRARIES")
    #list(APPEND CAAPI_IMPL_LIBRARIES ${netCDF_LIBRARIES})
    #MESSAGE("[${netCDF_LIBRARIES}]: netCDF_LIBRARIES")
    #MESSAGE("[${CAAPI_IMPL_LIBRARIES}]: CAAPI_IMPL_LIBRARIES")

    list(APPEND CAAPI_IMPL_LIBRARIES ${NETCDF_LIBRARIES_C})



ENDIF(CAAPI_NETCDF_OPTION)



########################## GDAL  ##########################

if(CAAPI_NETCDF_OPTION)
    SET(CAAPI_GDAL_OPTION ON BOOL "Enable GDAL as must be used with NetCDF")
else(CAAPI_NETCDF_OPTION)
    SET(CAAPI_GDAL_OPTION OFF CACHE BOOL "Enable GDAL or not?")
ENDIF(CAAPI_NETCDF_OPTION)


if(CAAPI_GDAL_OPTION)

    # Find the required GDAL libraries and headers
    find_package( GDAL REQUIRED )

    # add definition to activate code segments
    if (WIN32)
        add_definitions( /DCAAPI_GDAL_OPTION=1 )
    else()
        add_definitions( -DCAAPI_GDAL_OPTION=1 )
    endif()

    # Add the directory with the GDAL includes
    list(APPEND CAAPI_HEADERS ${GDAL_INCLUDE_DIR})
    # Add the needed directories into the compilation
    include_directories(${GDAL_INCLUDE_DIR})

    # Add the GDAL libraries
    #MESSAGE("[${CAAPI_IMPL_LIBRARIES}]: CAAPI_IMPL_LIBRARIES")
    list(APPEND CAAPI_IMPL_LIBRARIES ${GDAL_LIBRARY})
    #MESSAGE("[${GDAL_LIBRARY}]: GDAL_LIBRARY")
    #MESSAGE("[${CAAPI_IMPL_LIBRARIES}]: CAAPI_IMPL_LIBRARIES")



ENDIF(CAAPI_GDAL_OPTION)

###########################################################

# CAFUNCTIONS
CAAPI_add_source_dir(CAfunctions "${CMAKE_CURRENT_SOURCE_DIR}/ca/*.ca" CAAPI_APP_CAFUNCTIONS)

# The application headers are included by name and not by path, so
# every source directory has to be on the include path. The CA
# functions too: CA_2D_INCLUDE(name) expands to an include of name.ca,
# so the ca directory has to be there as well.
include_directories(${CMAKE_CURRENT_SOURCE_DIR})
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/src/common)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/src/caflood)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/src/cafswmm)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/ca)

# Execute the module that manage ca for the specific implementation
if(EXISTS "${CAAPI_SPECIFIC_IMPL_DIR}/extra/CAAPI_ca.cmake")

  include("${CAAPI_SPECIFIC_IMPL_DIR}/extra/CAAPI_ca.cmake")

  CAAPI_ca("${CAAPI_SPECIFIC_IMPL_DIR}" CAAPI_IMPL_HEADERS CAAPI_APP_CAFUNCTIONS)
endif()

# check for 32/64bit
if( CMAKE_SIZEOF_VOID_P EQUAL 8 )
    #MESSAGE( "64 bits compiler detected" )
    SET( EX_PLATFORM 64 )
    SET( EX_PLATFORM_NAME "x64" )
	SET( CAAPI_APP_BITNAME "_64" )
else( CMAKE_SIZEOF_VOID_P EQUAL 8 )
    #MESSAGE( "32 bits compiler detected" )
    SET( EX_PLATFORM 32 )
    SET( EX_PLATFORM_NAME "x86" )
	SET( CAAPI_APP_BITNAME "" )
endif( CMAKE_SIZEOF_VOID_P EQUAL 8 )

# decide device app name extension
if( CAAPI_DEVICE STREQUAL  "GPU" )
    SET( CAAPI_APP_DEVICENAME "_GPU" )
else( CAAPI_DEVICE STREQUAL  "GPU" )
    SET( CAAPI_APP_DEVICENAME "" )
endif( CAAPI_DEVICE STREQUAL  "GPU" )

# The exe name of the app.
set(CAAPI_APP_EXE_SHORT  "cafloodpro")
set(CAAPI_APP_DLL_SHORT "${CAAPI_APP_EXE_SHORT}_API")

set(CAAPI_APP_EXE "${CAAPI_APP_EXE_SHORT}${CAAPI_APP_DEVICENAME}${CAAPI_APP_BITNAME}")
set(CAAPI_APP_DLL "${CAAPI_APP_DLL_SHORT}${CAAPI_APP_DEVICENAME}${CAAPI_APP_BITNAME}")

#MESSAGE("[${CAAPI_APP_EXE}]: CAAPI_APP_EXE")
#MESSAGE("[${CAAPI_APP_DLL}]: CAAPI_APP_DLL")

# Set up the custom target name
set(CAAPI_APP_CUSTOM_TARGET "${CAAPI_APP_EXE}_do_impl_headers")

# Create the target that make the eventual implementation headers
# necessary.
add_custom_target(${CAAPI_APP_CUSTOM_TARGET} DEPENDS
  ${CAAPI_IMPL_HEADERS} ${CAAPI_HEADERS} ${CAAPI_APP_CAFUNCTIONS})

# Add the executable to the project using the specified source files.
add_executable("${CAAPI_APP_EXE}" "${CAAPI_APP_MAIN}"
  ${CAAPI_APP_SOURCES} ${CAAPI_SOURCES}
  ${CAAPI_APP_CAFUNCTIONS} ${CAAPI_HEADERS} ${CAAPI_APP_HEADERS})
add_dependencies("${CAAPI_APP_EXE}" ${CAAPI_APP_CUSTOM_TARGET})

# The coupling uses a few features of C++14. The framework sets the
# standard to C++11 for everything, so it is raised here for this
# target alone and nothing outside the application is affected.
set_target_properties("${CAAPI_APP_EXE}" PROPERTIES
  CXX_STANDARD 14
  CXX_STANDARD_REQUIRED ON)
# The OpenCL implementation of the framework carries its own copy of the
# OpenCL C++ bindings in extra/CL/cl.hpp. It is of the 1.1 era and spells
# its typedefs with macros that the 2.x and 3.0 headers removed, so it no
# longer parses against a current SDK. extern/clcompat.h brings the macros
# back as empty, which is what they were on the platforms the bindings were
# written for, and it is forced in ahead of everything else. The header
# guards every macro it sets, so an older SDK that still defines them is
# left alone.
if(CAAPI_IMPL_SHORTNAME STREQUAL "OCL1LVNSG")
  target_compile_definitions("${CAAPI_APP_EXE}" PRIVATE
    CL_TARGET_OPENCL_VERSION=120
    CL_USE_DEPRECATED_OPENCL_1_1_APIS
    CL_USE_DEPRECATED_OPENCL_1_2_APIS)
  if(MSVC)
    target_compile_options("${CAAPI_APP_EXE}" PRIVATE
      /FI"${CMAKE_CURRENT_SOURCE_DIR}/extern/clcompat.h")
  else()
    target_compile_options("${CAAPI_APP_EXE}" PRIVATE
      -include "${CMAKE_CURRENT_SOURCE_DIR}/extern/clcompat.h")
  endif()
  message(STATUS
    "[${CAAPI_APP_NAME}]: the bundled cl.hpp is built with extern/clcompat.h")
endif()

target_link_libraries("${CAAPI_APP_EXE}" ${CAAPI_IMPL_LIBRARIES} )
if(WIN32)
  target_link_libraries("${CAAPI_APP_EXE}" wsock32 ws2_32)
endif()

# Keep the directory grouping in the generated IDE projects.
source_group(TREE "${CMAKE_CURRENT_SOURCE_DIR}/src" PREFIX "src"
  FILES ${CAAPI_APP_MAIN} ${CAAPI_APP_SOURCES} ${CAAPI_APP_HEADERS})


# Link SWMM library
if(WIN32)
    target_link_libraries("${CAAPI_APP_EXE}"
        ${CMAKE_CURRENT_SOURCE_DIR}/extern/swmm5/swmm5.lib
    )
endif()

if(UNIX AND NOT APPLE)
    target_link_libraries("${CAAPI_APP_EXE}"
        ${CMAKE_CURRENT_SOURCE_DIR}/extern/swmm5/linux/libswmm5.so
    )
endif()


###########################################################
# OpenSWMM6
###########################################################

if(ENABLE_SWMM6 AND WIN32)

    target_include_directories("${CAAPI_APP_EXE}" PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/extern/openswmm6/include
    )

    target_link_libraries("${CAAPI_APP_EXE}"
        ${CMAKE_CURRENT_SOURCE_DIR}/extern/openswmm6/lib/openswmm.engine.lib
    )

endif()

###########################################################
# Copy OpenSWMM6 DLL next to executable
###########################################################

if(ENABLE_SWMM6 AND WIN32)

    add_custom_command(
        TARGET "${CAAPI_APP_EXE}"
        POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
        "${CMAKE_CURRENT_SOURCE_DIR}/extern/openswmm6/bin/openswmm.engine.dll"
        $<TARGET_FILE_DIR:${CAAPI_APP_EXE}>
    )

endif()
# --- Copy the SWMM 5 DLLs next to the executable ---
# swmm5.dll was built against the Microsoft OpenMP runtime, which is
# distributed with it and has to sit beside the executable as well.
if(WIN32)
  add_custom_command(TARGET "${CAAPI_APP_EXE}" POST_BUILD
      COMMAND ${CMAKE_COMMAND} -E copy_if_different
      "${CMAKE_CURRENT_SOURCE_DIR}/extern/swmm5/swmm5.dll"
      $<TARGET_FILE_DIR:${CAAPI_APP_EXE}>
      COMMAND ${CMAKE_COMMAND} -E copy_if_different
      "${CMAKE_CURRENT_SOURCE_DIR}/extern/swmm5/vcomp140.dll"
      $<TARGET_FILE_DIR:${CAAPI_APP_EXE}>
  )
endif()

# --- The same on Linux ---
# The library is linked by its path in the source tree, which the linker
# writes into the executable, so a copy of the executable on its own
# cannot find it. The library is copied next to the executable and the
# run path is set to the directory the executable is in, so the pair can
# be moved together, as the Windows build already allows.
if(UNIX AND NOT APPLE)
  add_custom_command(TARGET "${CAAPI_APP_EXE}" POST_BUILD
      COMMAND ${CMAKE_COMMAND} -E copy_if_different
      "${CMAKE_CURRENT_SOURCE_DIR}/extern/swmm5/linux/libswmm5.so"
      $<TARGET_FILE_DIR:${CAAPI_APP_EXE}>
  )
  set_target_properties("${CAAPI_APP_EXE}" PROPERTIES
      BUILD_RPATH   "$ORIGIN"
      INSTALL_RPATH "$ORIGIN"
  )
endif()



#MESSAGE("[${CAAPI_IMPL_LIBRARIES}]: CAAPI_IMPL_LIBRARIES")

### MPI ###

if(MPI_COMPILE_FLAGS)
	set_target_properties(${CAAPI_APP_EXE} PROPERTIES
    COMPILE_FLAGS "${MPI_COMPILE_FLAGS}")
endif()

if(MPI_LINK_FLAGS)
	set_target_properties(${CAAPI_APP_EXE} PROPERTIES
	LINK_FLAGS "${MPI_LINK_FLAGS}")
endif()


########################## VERSION  ##########################

file(STRINGS "Version.txt" CAAPI_APP_VERSION)

# Show the version number
message(STATUS "[${CAAPI_APP_NAME}]: Version ${CAAPI_APP_VERSION}")

if (WIN32)
  add_definitions( /DCAAPI_APP_VERSION=${CAAPI_APP_VERSION} )
  add_definitions( /DCAAPI_APP_NAME=${CAAPI_APP_NAME} )
else()
  add_definitions( -DCAAPI_APP_VERSION=${CAAPI_APP_VERSION} )
  add_definitions( -DCAAPI_APP_NAME=${CAAPI_APP_NAME} )
endif()


########################## INFO  ##########################

# Number of files
list(LENGTH  CAAPI_APP_CAFUNCTIONS   __num_ca)
list(LENGTH  CAAPI_APP_DATA    __num_data)
list(LENGTH  CAAPI_APP_HEADERS __num_headers)
list(LENGTH  CAAPI_APP_SOURCES __num_sources)
MATH(EXPR __num_sources "${__num_sources}+1")
message(STATUS "[${CAAPI_APP_NAME}]: File #: Source (${__num_sources}) Headers (${__num_headers}) CA (${__num_ca}) Data (${__num_data})")



add_definitions(-DCAFUNCSDLL_EXPORTS)

include(GenerateExportHeader)
