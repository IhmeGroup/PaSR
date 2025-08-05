cmake_minimum_required(VERSION 3.15)
set(TARGET_NAME pasr)
project(${TARGET_NAME})

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Use CACHE PATH and FORCE to ensure the variable is properly set
set(CANTERA_ROOT "" CACHE PATH "Path to Cantera installation directory")
if(NOT CANTERA_ROOT)
    message(FATAL_ERROR "Please provide the path to the Cantera installation directory.")
endif()

# Find dependencies
find_package(OpenMP)
find_package(BLAS REQUIRED)

# Explicitly find Cantera components instead of relying on find_package(yaml-cpp)
find_library(CANTERA_LIB cantera HINTS ${CANTERA_ROOT}/lib REQUIRED)
find_library(YAML_CPP_LIB yaml-cpp HINTS ${CANTERA_ROOT}/lib REQUIRED)

# Include directories
include_directories(${CANTERA_ROOT}/include)

# Executable
add_executable(${TARGET_NAME}
    src/pasr.cpp
    src/common.h
    src/PartiallyStirredReactor.h
    src/PartiallyStirredReactor.cpp
    src/Particle.h
    src/Particle.cpp
    src/Injector.h
    src/Injector.cpp
    src/Histogram.h
    src/Histogram.cpp)

# Target properties
target_include_directories(${TARGET_NAME} PUBLIC ${CANTERA_ROOT}/include)
target_link_directories(${TARGET_NAME} PUBLIC ${CANTERA_ROOT}/lib)  # Changed from build/lib to lib

# Link libraries - explicitly use the ones we found
target_link_libraries(${TARGET_NAME}
    PRIVATE  # Changed from PUBLIC to PRIVATE to avoid propagating dependencies
    ${CANTERA_LIB}
    ${YAML_CPP_LIB}
    ${CMAKE_DL_LIBS}
    ${BLAS_LIBRARIES})

# OpenMP handling
if(OpenMP_CXX_FOUND)
    target_link_libraries(${TARGET_NAME} PRIVATE OpenMP::OpenMP_CXX)
endif()

# Ensure the executable knows where to find its libraries at runtime
set_target_properties(${TARGET_NAME} PROPERTIES
    INSTALL_RPATH "${CANTERA_ROOT}/lib"
    BUILD_WITH_INSTALL_RPATH TRUE)

install(TARGETS ${TARGET_NAME} DESTINATION bin)
