cmake_minimum_required(VERSION 3.16.3)

project(DFPSI LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

option(BUILD_STATIC "Set to ON to link against static OpenFHE libraries" OFF)

# Default dependency prefix produced by ./build_openfhe.sh.
# Users with an external installation can override this with
# -DDFPSI_OPENFHE_ROOT=<prefix>, or pass OpenFHE_DIR/HEXL_DIR directly.
set(
    DFPSI_OPENFHE_ROOT
    "${PROJECT_SOURCE_DIR}/openfhe-configurator/openfhe-staging/install"
    CACHE PATH "OpenFHE/HEXL installation prefix"
)

find_package(OpenMP REQUIRED)

find_package(
    OpenFHE CONFIG REQUIRED
    HINTS "${DFPSI_OPENFHE_ROOT}/lib/OpenFHE"
)

# OpenFHE's HEXL-enabled package exports OpenFHE_INTEL_HEXL_HINT_DIR.
# Keep fallbacks for the default configurator install layout as well.  A
# separately installed HEXL remains supported even when OpenFHE itself was
# built without the HEXL backend.
find_package(
    HEXL 1.2.6 CONFIG REQUIRED
    HINTS
        "${OpenFHE_INTEL_HEXL_HINT_DIR}"
        "${DFPSI_OPENFHE_ROOT}/lib/cmake"
        "${DFPSI_OPENFHE_ROOT}/lib/cmake/hexl"
)

if(NOT TARGET HEXL::hexl)
    message(FATAL_ERROR "Intel HEXL not found")
endif()

message(STATUS "Found OpenFHE ${BASE_OPENFHE_VERSION}")
message(STATUS "OpenFHE include directory: ${OpenFHE_INCLUDE}")
message(STATUS "OpenFHE library directory: ${OpenFHE_LIBDIR}")
message(STATUS "OpenFHE native backend size: ${OpenFHE_NATIVE_SIZE}")
message(STATUS "Intel HEXL support in OpenFHE: ${OpenFHE_WITH_INTEL_HEXL}")

# OpenFHE publishes compiler/linker flags through its package config.
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenFHE_CXX_FLAGS}")

include_directories(
    ${OpenFHE_INCLUDE}
    ${OpenFHE_INCLUDE}/third-party/include
    ${OpenFHE_INCLUDE}/core
    ${OpenFHE_INCLUDE}/core/include
    ${OpenFHE_INCLUDE}/pke
    ${OpenFHE_INCLUDE}/binfhe
)

link_directories(${OpenFHE_LIBDIR})

# Preserve the repository's static/shared build mode.  This follows the
# OpenFHE-HEXL user CMake pattern: static DFPSI linking requires an OpenFHE
# installation that was itself built with static libraries enabled.
if(BUILD_STATIC)
    set(DFPSI_OPENFHE_LIBRARIES ${OpenFHE_STATIC_LIBRARIES})
    set(
        CMAKE_EXE_LINKER_FLAGS
        "${CMAKE_EXE_LINKER_FLAGS} ${OpenFHE_EXE_LINKER_FLAGS} -static"
    )
else()
    set(DFPSI_OPENFHE_LIBRARIES ${OpenFHE_SHARED_LIBRARIES})
    set(
        CMAKE_EXE_LINKER_FLAGS
        "${CMAKE_EXE_LINKER_FLAGS} ${OpenFHE_EXE_LINKER_FLAGS}"
    )
endif()

add_library(DFPSICORE
    core/ctx.cpp
    core/exp_powers.cpp
    core/matmul.cpp
    core/poly.cpp
    core/polyeval.cpp
)

target_include_directories(
    DFPSICORE
    PUBLIC ${PROJECT_SOURCE_DIR}
)

target_link_libraries(
    DFPSICORE
    PUBLIC
        ${DFPSI_OPENFHE_LIBRARIES}
        HEXL::hexl
        OpenMP::OpenMP_CXX
)

add_library(DFPSIHAM
    hamming/receiver.cpp
    hamming/sender.cpp
    hamming/utils.cpp
    hamming/test.cpp
)

target_include_directories(
    DFPSIHAM
    PUBLIC ${PROJECT_SOURCE_DIR}
)

target_link_libraries(
    DFPSIHAM
    PUBLIC DFPSICORE
)

add_library(DFPSICOS
    cosine/receiver.cpp
    cosine/sender.cpp
    cosine/utils.cpp
    cosine/test.cpp
)

target_include_directories(
    DFPSICOS
    PUBLIC ${PROJECT_SOURCE_DIR}
)

target_link_libraries(
    DFPSICOS
    PUBLIC DFPSICORE
)

add_executable(main_ham src/main_ham.cpp)
target_link_libraries(main_ham PRIVATE DFPSIHAM)

add_executable(main_cos src/main_cos.cpp)
target_link_libraries(main_cos PRIVATE DFPSICOS)

add_executable(main_misc src/main_misc.cpp)
target_link_libraries(main_misc PRIVATE DFPSICORE DFPSIHAM DFPSICOS)
