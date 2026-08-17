cmake_minimum_required(VERSION 3.16)

project(DFPSI LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Default dependency prefix produced by ./build_openfhe.sh.
# Users with an external installation can override this with
# -DDFPSI_OPENFHE_ROOT=<prefix>,
# or pass -DOpenFHE_DIR=<directory containing OpenFHEConfig.cmake>.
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

if(NOT OpenFHE_WITH_INTEL_HEXL)
    message(FATAL_ERROR
        "DFPSI expects an OpenFHE build with Intel HEXL enabled. "
        "Build the bundled dependency path with ./build_openfhe.sh or point "
        "DFPSI_OPENFHE_ROOT/OpenFHE_DIR to a HEXL-enabled installation."
    )
endif()

# OpenFHE's HEXL-enabled package exports OpenFHE_INTEL_HEXL_HINT_DIR.
# Keep fallbacks for the default configurator install layout as well.
find_package(
    HEXL 1.2.6 CONFIG REQUIRED
    HINTS
        "${OpenFHE_INTEL_HEXL_HINT_DIR}"
        "${DFPSI_OPENFHE_ROOT}/lib/cmake"
        "${DFPSI_OPENFHE_ROOT}/lib/cmake/hexl"
)

message(STATUS "Found OpenFHE ${BASE_OPENFHE_VERSION}")
message(STATUS "OpenFHE include directory: ${OpenFHE_INCLUDE}")
message(STATUS "OpenFHE library directory: ${OpenFHE_LIBDIR}")
message(STATUS "OpenFHE native backend size: ${OpenFHE_NATIVE_SIZE}")
message(STATUS "Intel HEXL support: ${OpenFHE_WITH_INTEL_HEXL}")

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

set(DFPSI_OPENFHE_LIBRARIES ${OpenFHE_SHARED_LIBRARIES})

set(
    CMAKE_EXE_LINKER_FLAGS
    "${CMAKE_EXE_LINKER_FLAGS} ${OpenFHE_EXE_LINKER_FLAGS}"
)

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