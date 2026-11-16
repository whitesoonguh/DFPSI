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

# libsodium: ChaCha20 keystream for the random words of the randbfv samplers
find_path(SODIUM_INCLUDE_DIR sodium.h)
find_library(SODIUM_LIBRARY sodium)
if(NOT SODIUM_INCLUDE_DIR OR NOT SODIUM_LIBRARY)
    message(FATAL_ERROR "libsodium not found (headers and library; e.g. apt install libsodium-dev)")
endif()

# The install built by ./build_openfhe.sh comes first, even when OpenFHE_DIR, OpenFHE_ROOT or
# CMAKE_PREFIX_PATH in the environment point to another OpenFHE; otherwise the default search.
find_package(
    OpenFHE CONFIG QUIET
    PATHS "${DFPSI_OPENFHE_ROOT}/lib/OpenFHE"
    NO_DEFAULT_PATH
)
if(NOT OpenFHE_FOUND)
    find_package(
        OpenFHE CONFIG REQUIRED
        HINTS "${DFPSI_OPENFHE_ROOT}/lib/OpenFHE"
    )
endif()

# randbfv needs the t | Q patch of randbfv/openfhe_patch/patch_t_divides_q.py (applied by
# build_openfhe.sh); with an unpatched OpenFHE, randbfv/ does not compile (no GetQDivtModq)
set(DFPSI_RNS_HEADER "${OpenFHE_INCLUDE}/pke/schemerns/rns-cryptoparameters.h")
if(NOT EXISTS "${DFPSI_RNS_HEADER}")
    message(FATAL_ERROR "OpenFHE header not found: ${DFPSI_RNS_HEADER}")
endif()
file(STRINGS "${DFPSI_RNS_HEADER}" DFPSI_TQ_PATCH REGEX "GetQDivtModq")
if(NOT DFPSI_TQ_PATCH)
    message(FATAL_ERROR
        "The OpenFHE found at ${OpenFHE_DIR} is not patched for t | Q (randbfv). "
        "Build it with ./build_openfhe.sh (installs to ${DFPSI_OPENFHE_ROOT}), or pass "
        "-DDFPSI_OPENFHE_ROOT=<install prefix of an OpenFHE built by build_openfhe.sh>. "
        "If build/ was configured before, delete build/CMakeCache.txt first.")
endif()
message(STATUS "OpenFHE t | Q patch (randbfv): found in ${DFPSI_RNS_HEADER}")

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

# Randomized (ciphertext-simulatable) BFV on OpenFHE, see randbfv/randbfv.h.
# Requires OpenFHE patched with randbfv/openfhe_patch/patch_t_divides_q.py.
add_library(RANDBFV
    randbfv/bounds.cpp
    randbfv/context.cpp
    randbfv/ops.cpp
    randbfv/sampler.cpp
)

target_include_directories(
    RANDBFV
    PUBLIC ${PROJECT_SOURCE_DIR}
    PRIVATE ${SODIUM_INCLUDE_DIR}
)

target_link_libraries(
    RANDBFV
    PUBLIC
        ${DFPSI_OPENFHE_LIBRARIES}
        HEXL::hexl
        OpenMP::OpenMP_CXX
        quadmath
        ${SODIUM_LIBRARY}
)

add_executable(test_randbfv randbfv/test_randbfv.cpp)
target_link_libraries(test_randbfv PRIVATE RANDBFV)

add_library(DFPSICORE
    core/bounds_e.cpp
    core/ctx.cpp
    core/exp_powers.cpp
    core/matmul.cpp
    core/poly.cpp
    core/polyeval.cpp
    core/check_e.cpp
    core/ctx_e.cpp
    core/eval_e.cpp
    core/precomp_e.cpp
)

target_include_directories(
    DFPSICORE
    PUBLIC ${PROJECT_SOURCE_DIR}
)

target_link_libraries(
    DFPSICORE
    PUBLIC
        RANDBFV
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
