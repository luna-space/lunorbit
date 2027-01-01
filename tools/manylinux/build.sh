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
/opt/python/cp312-cp312/bin/python -m pip wheel --no-deps -w /tmp/dist .
auditwheel repair --plat manylinux_2_34_x86_64 -w /out /tmp/dist/lunorbit-*.whl
ls -la /out
if [[ -r /sys/fs/cgroup/memory.peak ]]; then
    echo "the container's memory peak: $(($(cat /sys/fs/cgroup/memory.peak) / 1000000)) MB"
fi
