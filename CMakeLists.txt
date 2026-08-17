cmake_minimum_required (VERSION 3.5.1)

project(demo CXX)
set(CMAKE_CXX_STANDARD 17)

option(BUILD_STATIC "Set to ON to include static versions of the library" OFF)

find_package(HEXL 1.2.6 REQUIRED HINTS "${PROJECT_SOURCE_DIR}/openfhe-configurator/openfhe-staging/install/lib/cmake")

find_package(OpenMP REQUIRED)

find_package(OpenFHE CONFIG REQUIRED
    PATHS "${PROJECT_SOURCE_DIR}/openfhe-configurator/openfhe-staging/openfhe-development/build"
    NO_DEFAULT_PATH
)

if (OpenFHE_FOUND)
    message(STATUS "FOUND PACKAGE OpenFHE")
    message(STATUS "OpenFHE Version: ${BASE_OPENFHE_VERSION}")
    message(STATUS "OpenFHE installed as shared libraries: ${OpenFHE_SHARED}")
    message(STATUS "OpenFHE include files location: ${OpenFHE_INCLUDE}")
    message(STATUS "OpenFHE lib files location: ${OpenFHE_LIBDIR}")
    message(STATUS "OpenFHE Native Backend size: ${OpenFHE_NATIVE_SIZE}")
else()
    message(FATAL_ERROR "PACKAGE OpenFHE NOT FOUND")
endif()

# Use the compiler flags from OpenFHE
set(CMAKE_CXX_FLAGS ${OpenFHE_CXX_FLAGS})

# Include paths for OpenFHE + (optionally) OpenMP
include_directories(
    ${OPENMP_INCLUDES}
    ${OpenFHE_INCLUDE}
    ${OpenFHE_INCLUDE}/third-party/include
    ${OpenFHE_INCLUDE}/core
    ${OpenFHE_INCLUDE}/pke
    ${OpenFHE_INCLUDE}/binfhe
)

# # Where to find libraries
link_directories(
    ${OpenFHE_LIBDIR}
    ${OPENMP_LIBRARIES}
)

# Handle static vs. shared linking with OpenFHE
if(BUILD_STATIC)
    set(CMAKE_EXE_LINKER_FLAGS "${OpenFHE_EXE_LINKER_FLAGS} -static")
else()
    set(CMAKE_EXE_LINKER_FLAGS "${OpenFHE_EXE_LINKER_FLAGS}")
endif()

### Libraries
# Core
add_library(DFPSICORE
    ${PROJECT_SOURCE_DIR}/core/ctx.cpp
    ${PROJECT_SOURCE_DIR}/core/exp_powers.cpp
    ${PROJECT_SOURCE_DIR}/core/matmul.cpp
    ${PROJECT_SOURCE_DIR}/core/poly.cpp
    ${PROJECT_SOURCE_DIR}/core/polyeval.cpp
)
target_include_directories(DFPSICORE PUBLIC ${PROJECT_SOURCE_DIR})


# Link OpenFHE
target_link_libraries(DFPSICORE PUBLIC 
    ${OpenFHE_SHARED_LIBRARIES} HEXL::hexl OpenMP::OpenMP_CXX
)


# Hamming 
add_library(DFPSIHAM
    ${PROJECT_SOURCE_DIR}/hamming/receiver.cpp
    ${PROJECT_SOURCE_DIR}/hamming/sender.cpp
    ${PROJECT_SOURCE_DIR}/hamming/utils.cpp
    ${PROJECT_SOURCE_DIR}/hamming/test.cpp
)
target_include_directories(DFPSIHAM PUBLIC ${PROJECT_SOURCE_DIR})
target_link_libraries(DFPSIHAM PUBLIC DFPSICORE)

# Cosine
add_library(DFPSICOS
    ${PROJECT_SOURCE_DIR}/cosine/receiver.cpp
    ${PROJECT_SOURCE_DIR}/cosine/sender.cpp
    ${PROJECT_SOURCE_DIR}/cosine/utils.cpp
    ${PROJECT_SOURCE_DIR}/cosine/test.cpp
)
target_include_directories(DFPSICOS PUBLIC ${PROJECT_SOURCE_DIR})
target_link_libraries(DFPSICOS PUBLIC DFPSICORE)


# Main executables
add_executable(main_ham
    ${PROJECT_SOURCE_DIR}/src/main_ham.cpp
)

target_include_directories(main_ham PUBLIC 
    ${PROJECT_SOURCE_DIR}/core
    ${PROJECT_SOURCE_DIR}/hamming
)
target_link_libraries(main_ham PRIVATE DFPSIHAM)

add_executable(main_cos
    ${PROJECT_SOURCE_DIR}/src/main_cos.cpp
)

target_include_directories(main_cos PUBLIC 
    ${PROJECT_SOURCE_DIR}/core
    ${PROJECT_SOURCE_DIR}/cosine
)
target_link_libraries(main_cos PRIVATE DFPSICOS)
