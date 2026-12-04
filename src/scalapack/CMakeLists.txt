cmake_minimum_required(VERSION 3.16)

set(SCALAPACK_VERSION "2.2.3")

list(PREPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/CMAKE")

include(CMakeDependentOption)

set(BUILD_TESTING OFF)

set(CMAKE_C_STANDARD 17)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

# Build options
option(SCALAPACK_BUILD_SINGLE "Build single precision real" OFF)
option(SCALAPACK_BUILD_DOUBLE "Build double precision real" ON)
cmake_dependent_option(SCALAPACK_BUILD_COMPLEX "Build single precision complex"
                       OFF "SCALAPACK_BUILD_SINGLE" OFF)
cmake_dependent_option(SCALAPACK_BUILD_COMPLEX16 "Build double precision complex"
                       ON "SCALAPACK_BUILD_DOUBLE" OFF)

if(UNIX AND CMAKE_Fortran_COMPILER_ID STREQUAL "Intel")
  string(APPEND CMAKE_Fortran_FLAGS " -fltconsistency -fp_port")
endif()

# Set default build type
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE
      "Release"
      CACHE STRING "Build type" FORCE)
  # Set the possible values of build type for cmake-gui
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release"
                                               "RelWithDebInfo")
endif()

message(STATUS "Build single precision real: ${SCALAPACK_BUILD_SINGLE}")
message(STATUS "Build double precision real: ${SCALAPACK_BUILD_DOUBLE}")
message(STATUS "Build single precision complex: ${SCALAPACK_BUILD_COMPLEX}")
message(STATUS "Build double precision complex: ${SCALAPACK_BUILD_COMPLEX16}")

# Platform/compiler checks used by the BLACS implementation.
include(CheckBLACSCompilerFlags)
checkblacscompilerflags()
include(FortranMangling)
add_compile_definitions("${CDEFS}")

find_package(MPI REQUIRED COMPONENTS C)

# ScaLAPACK and BLACS objects are folded into the SciFortran library.
add_library(scalapack OBJECT)
set(SCALAPACK_FORTRAN_TARGET scalapack)
set_target_properties(scalapack PROPERTIES POSITION_INDEPENDENT_CODE ON)

target_link_libraries(scalapack PRIVATE MPI::MPI_C)

# Each source directory contributes directly to the canonical target(s).
add_subdirectory(BLACS)
add_subdirectory(TOOLS)
add_subdirectory(PBLAS)
add_subdirectory(REDIST)
add_subdirectory(SRC)

