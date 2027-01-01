#!/usr/bin/env bash
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Builds the lunorbit wheel (pyproject.toml; ADR-0004, ADR-0029; roadmap A9.1) with the GCC 16 toolchain, then checks it
# in a fresh venv: the module imports, python/tests and the examples run against the installed package when
# oracle/cache holds the test data (the gcc preset downloads it), the console script lunorbit-od runs the guide's run
# file, and the guide's first script and lunorbit-data's catalogue run without any. The tests run side by side
# (tools/wheel_tests.py, LUNORBIT_WHEEL_TEST_JOBS processes, 12): all of them in the first interpreter, and in the
# others, where the module and the engine in it are the same file, the unit tests alone. Each part's time is printed.
#
#   tools/build_wheel.sh                 -> dist/lunorbit-<version>+cpu-cp312-abi3-linux_x86_64.whl (no CUDA)
#   LUNORBIT_WHEEL_PYTHONS="3.12 3.14" tools/build_wheel.sh   the interpreters the wheel is checked in (uv's; the
#                                                 default is 3.12, 3.13 and 3.14). One wheel serves them all: the
#                                                 module is built with 3.12 against Python's stable ABI (cp312-abi3)
#   LUNORBIT_WHEEL_CUDA=13 tools/build_wheel.sh       the wheel with CUDA 13 (spec 0029: device="gpu"; 1 says the same),
#                                                 the kind that is released as lunorbit, under the plain version:
#                                                 dist/lunorbit-<version>-cp312-abi3-linux_x86_64.whl
#   LUNORBIT_WHEEL_MANYLINUX=1 tools/build_wheel.sh   either, built in the manylinux_2_34 image (tools/manylinux) and
#                                                 tagged manylinux_2_34_x86_64: glibc 2.34 and later (RHEL, Oracle
#                                                 Linux and Rocky 9 and 10, Ubuntu 22.04 and later, Debian 12 and later)
#   LUNORBIT_WHEEL_CUDA=12 LUNORBIT_WHEEL_MANYLINUX=1 tools/build_wheel.sh
#                                                 the wheel with CUDA 12 (the image alone): +cuda12, Volta to Hopper, a
#                                                 driver of CUDA 12 or later (525 and later, the minor versions' rule)
#
# The wheel is tagged linux_x86_64, not manylinux: it is linked against this machine's glibc (Ubuntu 26.04) with
# libstdc++ linked in, so it runs on the same or a newer glibc, such as a worker image based on the same Ubuntu. The
# wheels with CUDA (pyproject.toml's overrides) have the CUDA runtime linked in as well: CUDA 13's needs an NVIDIA
# driver for CUDA 13 (580 and later) and a device of compute capability 7.5 (Turing) or later, CUDA 12's a driver for
# CUDA 12 and a device of 7.0 (Volta) to 9.0 (Hopper; later ones by its PTX), and neither anything of the CUDA toolkit.
# Each kind replaces its own in dist/ and leaves the others.
#
# The image's container has a memory cap of its own, LUNORBIT_WHEEL_MEMORY (64g, no swap), and 8 jobs
# (CMAKE_BUILD_PARALLEL_LEVEL): a systemd scope around this script does not reach the container's processes. Over the
# cap the build fails, not the machine. Not beside a gate: their memory adds up.
# The container's compiles go through ccache, its directory kept on this machine between the builds and shared by
# the three kinds (LUNORBIT_WHEEL_CCACHE, by default lunorbit-wheel-ccache in the user's cache directory; 20 GB at
# most, LUNORBIT_WHEEL_CCACHE_SIZE): what did not change since the last build is not compiled again.
set -euo pipefail
cd "$(dirname "$0")/.."

# A setting under the engine's former name would be ignored in silence (ADR-0034).
if former=$(compgen -e | grep '^NGFD_'); then
    echo "settings are LUNORBIT_* since 0.66.0 (they were NGFD_*): ${former//$'\n'/, }" >&2
    exit 1
fi

# The stable ABI's floor builds the module; every interpreter named checks it.
python_version=3.12
read -r -a checked <<<"${LUNORBIT_WHEEL_PYTHONS:-3.12 3.13 3.14}"
export CMAKE_ARGS="-DCMAKE_TOOLCHAIN_FILE=${PWD}/cmake/toolchains/gcc16.cmake -DCMAKE_CXX_COMPILER_LAUNCHER=ccache"
case "${LUNORBIT_WHEEL_CUDA:-0}" in
    1 | 13)
        export LUNORBIT_WHEEL_CUDA=13
        CMAKE_ARGS+=" -DCMAKE_CUDA_COMPILER=${LUNORBIT_NVCC:-/usr/local/cuda-13.5/bin/nvcc} -DCMAKE_CUDA_COMPILER_LAUNCHER=ccache"
        kind=cuda13
        ;;
    12)
        if [[ "${LUNORBIT_WHEEL_MANYLINUX:-0}" != 1 ]]; then
            echo "the wheel with CUDA 12 is built in the manylinux image alone: LUNORBIT_WHEEL_MANYLINUX=1" >&2
            exit 1
        fi
        export LUNORBIT_WHEEL_CUDA=12
        kind=cuda12
        ;;
    *)
        unset LUNORBIT_WHEEL_CUDA
        kind=cpu
        ;;
esac

# Each part's seconds, printed at the end as tools/check.sh prints its own.
parts=()
part_start=${SECONDS}
part_done() {
    parts+=("$(printf '%6d s  %s' $((SECONDS - part_start)) "$1")")
    part_start=${SECONDS}
}

out=build/wheel-out-${kind}
rm -rf "${out}"
if [[ "${LUNORBIT_WHEEL_MANYLINUX:-0}" == 1 ]]; then
    image=lunorbit-manylinux-2-34:gcc16.2-cuda13.5-12.9
    if ! docker image inspect "${image}" >/dev/null 2>&1; then
        echo "no image ${image}: build it as tools/manylinux/Dockerfile says" >&2
        exit 1
    fi
    mkdir -p "${out}"
    memory=${LUNORBIT_WHEEL_MEMORY:-64g}
    ccache=${LUNORBIT_WHEEL_CCACHE:-${XDG_CACHE_HOME:-${HOME}/.cache}/lunorbit-wheel-ccache}
    mkdir -p "${ccache}"
    docker run --rm --cpuset-cpus "${LUNORBIT_WHEEL_CPUS:-0-24}" --memory "${memory}" --memory-swap "${memory}" \
        --user "$(id -u):$(id -g)" -e HOME=/tmp -e LUNORBIT_WHEEL_CUDA -e LUNORBIT_NVCC_THREADS -e JOBS="${CMAKE_BUILD_PARALLEL_LEVEL:-8}" \
        -e LUNORBIT_WHEEL_CCACHE_SIZE -v "${PWD}:/src:ro" -v "${PWD}/${out}:/out" -v "${ccache}:/ccache" "${image}" \
        bash /src/tools/manylinux/build.sh
else
    uv build --wheel --python "${python_version}" --out-dir "${out}" .
fi
built=$(ls "${out}"/lunorbit-*.whl)
mkdir -p dist
# The version's mark says the kind (pyproject.toml): none for CUDA 13, +cpu, +cuda12.
if [[ ${kind} != cuda13 ]]; then
    rm -f dist/lunorbit-*+"${kind}"-*.whl
else
    find dist -maxdepth 1 -name 'lunorbit-*.whl' ! -name '*+*' -delete
fi
mv "${built}" dist/
wheel=dist/$(basename "${built}")
rm -rf "${out}"
part_done "the build"

tests=()
for interpreter in "${checked[@]}"; do
    echo "== the wheel in Python ${interpreter}"
    venv=$(mktemp -d)/venv
    uv venv --quiet --python "${interpreter}" "${venv}"
    uv pip install --quiet --python "${venv}/bin/python" "${wheel}"
    "${venv}/bin/python" -c 'import lunorbit; print("lunorbit", lunorbit.__version__, "from", lunorbit.__file__, "cuda", lunorbit.cuda, lunorbit.cuda_devices())'
    if [[ ${kind} != cpu ]]; then
        # The runtime linked in: no libcudart to find on the other machine; the driver's libcuda alone, at run time.
        module=$(ls "${venv}"/lib/python*/site-packages/lunorbit/_lunorbit*.so)
        if ldd "${module}" | grep -q libcudart; then
            echo "the wheel with CUDA links libcudart dynamically: ${module}" >&2
            exit 1
        fi
        "${venv}/bin/python" -c 'import lunorbit, sys; sys.exit(0 if lunorbit.cuda else 1)'
    fi
    # The newest glibc symbol version the module needs: what a machine's glibc must be at least.
    module=$(ls "${venv}"/lib/python*/site-packages/lunorbit/_lunorbit*.so)
    echo "the module needs glibc $(objdump -T "${module}" | grep -o 'GLIBC_[0-9.]*' | sort -uV | tail -1 | cut -d_ -f2) or later"
    # The licences the wheel says it carries (THIRD_PARTY_NOTICES.md: "each binary package carries them").
    licences=$(ls -d "${venv}"/lib/python*/site-packages/lunorbit-*.dist-info/licenses)
    for text in LICENSE THIRD_PARTY_NOTICES.md licenses/*.txt; do
        if [[ ! -f ${licences}/${text} ]]; then
            echo "the wheel does not carry ${text}" >&2
            exit 1
        fi
    done
    # The guide's first script, its part that needs no file, and the command of the public data's catalogue (spec 0042
    # section 4.7): what a new user runs first.
    "${venv}/bin/python" examples/first.py > /dev/null
    "${venv}/bin/lunorbit-data" list > /dev/null
    if [[ -f oracle/cache/de432s.bsp ]]; then
        LUNORBIT_SOURCE_DIR=${PWD} LUNORBIT_DE432S=${PWD}/oracle/cache/de432s.bsp LUNORBIT_IERS_TABLES_DIR=${PWD}/oracle/cache \
            "${venv}/bin/python" tools/wheel_tests.py --jobs "${LUNORBIT_WHEEL_TEST_JOBS:-12}" "${tests[@]}"
        "${venv}/bin/python" examples/orbit_determination.py examples/leo_drag.yaml > /dev/null
        # The console script of the wheel (spec 0018).
        "${venv}/bin/lunorbit-od" --version
        "${venv}/bin/lunorbit-od" examples/leo_od.yaml --directory "$(dirname "${venv}")/products"
    else
        echo "oracle/cache has no test data: the Python tests were not run (build the gcc preset once)"
    fi
    rm -rf "$(dirname "${venv}")"
    part_done "the checks in Python ${interpreter}"
    # The regression tests are the engine's, which the next interpreter loads from the same file.
    tests=(--unit)
done
printf '%s\n' "${parts[@]}"
echo "wheel: ${wheel}"
