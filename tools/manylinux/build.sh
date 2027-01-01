#!/usr/bin/env bash
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Inside the manylinux_2_34 image (tools/manylinux/Dockerfile; tools/build_wheel.sh with LUNORBIT_WHEEL_MANYLINUX=1): the
# source copied from /src (mounted read only) without its build trees, the wheel built with GCC 16.2 and, with
# LUNORBIT_WHEEL_CUDA=13 (or 1), NVIDIA's CUDA 13.5, with LUNORBIT_WHEEL_CUDA=12 CUDA 12.9 (its host compiler the image's GCC 14),
# GCC's unwinder the system's libgcc_s (below), then tagged manylinux_2_34 by auditwheel, which refuses a wheel that
# needs a newer glibc, libgcc_s or libstdc++ or a library outside the policy, into /out.
set -euo pipefail
mkdir -p /tmp/work
tar -C /src --exclude=./build --exclude=./dist --exclude=./oracle/cache --exclude=./.cache -cf - . | tar -C /tmp/work -xf -
cd /tmp/work
export CMAKE_ARGS="-DCMAKE_TOOLCHAIN_FILE=/tmp/work/cmake/toolchains/gcc16.cmake -DCMAKE_MAKE_PROGRAM=/usr/bin/ninja-build -G Ninja"
# The compiler's cache, where tools/build_wheel.sh mounted its directory at /ccache: the sources are at the same path
# in every container and CCACHE_BASEDIR makes the paths under it relative, so a unit compiled once with the same
# options is not compiled again, by a later build or by another kind's (the kinds' build directories are as deep).
# The copies above are seconds old, which ccache would take for files still being written.
if command -v ccache > /dev/null && [[ -d /ccache && -w /ccache ]]; then
    export CCACHE_DIR=/ccache CCACHE_BASEDIR=/tmp/work CCACHE_MAXSIZE="${LUNORBIT_WHEEL_CCACHE_SIZE:-20G}"
    export CCACHE_SLOPPINESS=include_file_ctime,include_file_mtime
    CMAKE_ARGS+=" -DCMAKE_CXX_COMPILER_LAUNCHER=ccache -DCMAKE_CUDA_COMPILER_LAUNCHER=ccache"
    ccache --zero-stats > /dev/null
fi
# GCC's unwinder the system's libgcc_s (LUNORBIT_SHARED_LIBGCC): -lgcc_s finds this linker script first, as RHEL's own GCC
# and gcc-toolset find theirs: the system's libgcc_s.so.1 (GCC 11's, its symbol versions to GCC_7.0.0, which
# manylinux_2_34 allows), and what it lacks (GCC 16's libgcc_s has GCC_12.0.0 to 14.0.0) from GCC 16's libgcc.a.
mkdir -p /tmp/libgcc
echo "GROUP ( /usr/lib64/libgcc_s.so.1 $(/opt/gcc-16.2/bin/gcc -print-libgcc-file-name) )" > /tmp/libgcc/libgcc_s.so
CMAKE_ARGS+=" -DLUNORBIT_SHARED_LIBGCC=ON -DCMAKE_MODULE_LINKER_FLAGS=-L/tmp/libgcc -DCMAKE_SHARED_LINKER_FLAGS=-L/tmp/libgcc"
# nvcc compiles a file for each of the wheel's architectures (six or seven), --threads of them at once, each a ptxas of
# 2 to 7 GB: with --threads=0 (all at once) three files took 73 GB and the whole machine with them (2026-12-13). Ninja
# counts an nvcc as one job whatever its threads, so two by default (one at a time peaks at 26 GB and is slow).
nvcc_threads=${LUNORBIT_NVCC_THREADS:-2}
case "${LUNORBIT_WHEEL_CUDA:-0}" in
    1 | 13)
        CMAKE_ARGS+=" -DCMAKE_CUDA_COMPILER=/usr/local/cuda-13.5/bin/nvcc -DCMAKE_CUDA_FLAGS=--threads=${nvcc_threads}"
        ;;
    12)
        # pyproject.toml's override for CUDA 12 sets the device's architectures and its C++20.
        CMAKE_ARGS+=" -DCMAKE_CUDA_COMPILER=/usr/local/cuda-12.9/bin/nvcc -DCMAKE_CUDA_FLAGS=--threads=${nvcc_threads}"
        CMAKE_ARGS+=" -DCMAKE_CUDA_HOST_COMPILER=/opt/rh/gcc-toolset-14/root/usr/bin/g++"
        ;;
    *)
        unset LUNORBIT_WHEEL_CUDA
        ;;
esac
export CMAKE_BUILD_PARALLEL_LEVEL="${JOBS:-8}"
# The build's requirements (pyproject.toml's) in an environment at a fixed path, and the build without pip's isolation:
# pip would put them in a directory of a new name each time, and nanobind's headers and sources with them, so that the
# binding's units (28 of 194) would never come from the cache. The container is the isolation.
/opt/python/cp312-cp312/bin/python -m venv /tmp/build-env
/tmp/build-env/bin/python - > /tmp/build-requirements.txt <<'PYTHON'
import tomllib

with open("pyproject.toml", "rb") as file:
    print("\n".join(tomllib.load(file)["build-system"]["requires"]))
PYTHON
/tmp/build-env/bin/python -m pip install --quiet --disable-pip-version-check -r /tmp/build-requirements.txt
/tmp/build-env/bin/python -m pip wheel --disable-pip-version-check --no-deps --no-build-isolation -w /tmp/dist .
auditwheel repair --plat manylinux_2_34_x86_64 -w /out /tmp/dist/lunorbit-*.whl
ls -la /out
if [[ -n "${CCACHE_DIR:-}" ]]; then
    ccache --show-stats | grep -E 'Hits|Misses|Uncacheable|Cache size' || true
fi
if [[ -r /sys/fs/cgroup/memory.peak ]]; then
    echo "the container's memory peak: $(($(cat /sys/fs/cgroup/memory.peak) / 1000000)) MB"
fi
