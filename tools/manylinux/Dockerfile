# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# The image lunorbit's manylinux_2_34 wheels are built in (tools/build_wheel.sh with LUNORBIT_WHEEL_MANYLINUX=1), for
# Oracle Linux 10, whose glibc is 2.39, and RHEL 9 too: AlmaLinux 9's glibc 2.34, the wheels tagged manylinux_2_34
# (GCC's unwinder the system's libgcc_s, LUNORBIT_SHARED_LIBGCC: GCC 16's linked in calls _dl_find_object,
# GLIBC_2.35): RHEL, Oracle Linux and Rocky 9 and 10, Ubuntu 22.04 and later, Debian 12 and later. GCC 16.2 built
# here from the same release and options as the workstation's (ADR-0025: no distribution of glibc 2.34 ships GCC 16),
# and NVIDIA's CUDA 13.5 compiler and runtime for RHEL 9; CUDA 12.9's beside them (the wheel with CUDA 12 for Volta,
# which CUDA 13 no longer builds, and for drivers older than CUDA 13's 580), whose nvcc takes the image's
# gcc-toolset-14 as its host compiler (it stops at GCC 14). Local only, never pushed:
#
#   cp gcc-16.2.0.tar.xz tools/manylinux/   (GCC's release from a GNU mirror, verified by its signature; not in git)
#   docker build -t lunorbit-manylinux-2-34:gcc16.2-cuda13.5-12.9 --build-arg JOBS=18 tools/manylinux
FROM quay.io/pypa/manylinux_2_34_x86_64@sha256:daa74293b2efd9aa893ef8f180d763f42e340261ab02296c5c9e6bf2656dfebb AS base

RUN dnf install -y gmp-devel mpfr-devel libmpc-devel ninja-build && dnf clean all

RUN dnf config-manager --add-repo https://developer.download.nvidia.com/compute/cuda/repos/rhel9/x86_64/cuda-rhel9.repo \
    && dnf install -y cuda-nvcc-13-5 cuda-cudart-devel-13-5 \
    && dnf clean all

FROM base AS gcc
ARG JOBS=18
COPY gcc-16.2.0.tar.xz /tmp/gcc.tar.xz
RUN mkdir /tmp/gcc /tmp/gcc-build \
    && tar -xf /tmp/gcc.tar.xz -C /tmp/gcc --strip-components=1 \
    && cd /tmp/gcc-build \
    && /tmp/gcc/configure --prefix=/opt/gcc-16.2 --enable-languages=c,c++ --disable-multilib \
        --enable-checking=release --disable-bootstrap \
    && make -j"${JOBS}" \
    && make install-strip \
    && rm -rf /tmp/gcc /tmp/gcc-build /tmp/gcc.tar.xz

ENV LUNORBIT_GCC_ROOT=/opt/gcc-16.2

# After GCC's layer, so that adding it did not rebuild GCC.
RUN dnf install -y cuda-nvcc-12-9 cuda-cudart-devel-12-9 && dnf clean all

# The compiler's cache (EPEL's ccache; tools/manylinux/build.sh uses it where tools/build_wheel.sh mounted a
# directory for it). After the other layers, so that adding it rebuilt none of them.
RUN dnf install -y ccache && dnf clean all
