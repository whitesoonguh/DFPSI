# syntax=docker/dockerfile:1
#
# DFPSI — HEXL-enabled OpenFHE with 1 x 40-bit noise flooding, plus DFPSI.
#
#   docker build -t dfpsi .
#   docker run --rm -it dfpsi
#
# OpenFHE is built in its own layer, so touching DFPSI sources does not
# trigger a rebuild of the library.

FROM ubuntu:24.04 AS openfhe

ARG DEBIAN_FRONTEND=noninteractive
ARG JOBS=4

RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential \
        cmake \
        git \
        python3 \
        libomp-dev \
        autoconf \
        ca-certificates \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /dfpsi

# Only the OpenFHE build script — keeps this layer independent of DFPSI sources.
COPY build_openfhe.sh ./
RUN chmod +x build_openfhe.sh && ./build_openfhe.sh

# ---------------------------------------------------------------------------

FROM ubuntu:24.04

ARG DEBIAN_FRONTEND=noninteractive
ARG JOBS=4

RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential \
        cmake \
        libomp-dev \
        ca-certificates \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /dfpsi

# Prebuilt OpenFHE + HEXL, at the exact path CMakeLists.txt expects.
COPY --from=openfhe /dfpsi/openfhe-configurator ./openfhe-configurator

COPY CMakeLists.txt ./
COPY core/    ./core/
COPY cosine/  ./cosine/
COPY hamming/ ./hamming/
COPY src/     ./src/
COPY scripts/ ./scripts/

RUN chmod +x scripts/*.sh

# Match the native build instructions and benchmark configuration:
# always build the DFPSI executables in Release mode.
RUN cmake -S . -B build \
        -DCMAKE_BUILD_TYPE=Release \
    && cmake --build build -j"${JOBS}"

# OpenFHE and HEXL are shared libraries living in the staging tree.
ENV LD_LIBRARY_PATH=/dfpsi/openfhe-configurator/openfhe-staging/install/lib:/dfpsi/openfhe-configurator/openfhe-staging/openfhe-development/build/lib

# Start at the repository root so that the commands documented in README
# (./build/main_*, ./scripts/*) work unchanged inside the container.
WORKDIR /dfpsi

CMD ["/bin/bash"]