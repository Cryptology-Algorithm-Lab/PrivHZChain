FROM ubuntu:24.04

ENV DEBIAN_FRONTEND=noninteractive

# Toolchain: gcc-13 (24.04 default), cmake, git.
# OpenMP ships with gcc (libgomp); BLS12-381 path in mcl needs no GMP.
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential \
        cmake \
        git \
        ca-certificates \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app

# Project sources (CMakeLists, include/, src/). .dockerignore drops build/ and mcl/.
COPY . /app

# Vendored mcl: add_subdirectory(mcl) expects ./mcl. Fetched at build time so it
# never has to live in your tree, pinned to one commit so that every build
# (server and laptop) uses the same mcl.
ARG MCL_COMMIT=ccdc0d7fe0ec0e62fd4557a8a88ce15342bad135
RUN git init -q /app/mcl \
    && git -C /app/mcl remote add origin https://github.com/herumi/mcl \
    && git -C /app/mcl fetch -q --depth 1 origin ${MCL_COMMIT} \
    && git -C /app/mcl checkout -q FETCH_HEAD

# Configure + build (compiles mcl incl. the IFMA msm_avx unit, then the project).
RUN cmake -S /app -B /app/build -DCMAKE_BUILD_TYPE=Release \
    && cmake --build /app/build -j"$(nproc)"
