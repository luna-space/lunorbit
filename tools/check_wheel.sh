#!/usr/bin/env bash
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# A released wheel as a new user's machine meets it (the release's workflow, before PyPI; any machine by hand):
#
#   tools/check_wheel.sh WHEEL [VERSION]
#
# The file is the released kind (the name lunorbit, the plain version: no local mark, and VERSION where given; the
# stable ABI's tag and manylinux's); then, in each interpreter of LUNORBIT_WHEEL_PYTHONS (uv's: 3.12, 3.13 and 3.14
# by default): it installs into a new environment with NumPy alone; the module imports and says that version; it
# is the build with CUDA and lists the devices without failing (none on a machine without a driver, where
# everything runs on the host); the guide's first script, the data catalogue's command and the orbit
# determination's command run. tools/build_wheel.sh runs the Python tests on the wheel where it is built.
set -euo pipefail
wheel=$(realpath "$1")
want=${2:-}
cd "$(dirname "$0")/.."

name=$(basename "${wheel}")
version=$(cut -d- -f2 <<<"${name}")
if [[ ${name} != lunorbit-*.whl || ${version} == *+* ]]; then
    echo "${name}: not the released kind (lunorbit, a version without a local mark)" >&2
    exit 1
fi
if [[ ${name} != *-cp312-abi3-manylinux_*_x86_64.whl ]]; then
    echo "${name}: not the released kind (the stable ABI of CPython 3.12, a manylinux platform)" >&2
    exit 1
fi
if [[ -n ${want} && ${version} != "${want}" ]]; then
    echo "${name}: version ${version}, expected ${want}" >&2
    exit 1
fi
echo "sha256 $(sha256sum "${wheel}" | cut -d' ' -f1)  ${name}"

work=$(mktemp -d)
trap 'rm -rf "${work}"' EXIT
read -r -a interpreters <<<"${LUNORBIT_WHEEL_PYTHONS:-3.12 3.13 3.14}"
for interpreter in "${interpreters[@]}"; do
    venv=${work}/venv-${interpreter}
    uv venv --quiet --python "${interpreter}" "${venv}"
    uv pip install --quiet --python "${venv}/bin/python" "${wheel}"
    "${venv}/bin/python" - "${version}" <<'PY'
import sys

import lunorbit

devices = lunorbit.cuda_devices()
print("python", sys.version.split()[0], "lunorbit", lunorbit.__version__, "cuda", lunorbit.cuda,
      "devices", [d["name"] for d in devices])
if lunorbit.__version__ != sys.argv[1]:
    sys.exit(f"the module says {lunorbit.__version__}, the file {sys.argv[1]}")
if not lunorbit.cuda:
    sys.exit("the released wheel is the build with CUDA: this one is not")
PY
    "${venv}/bin/python" examples/first.py > /dev/null
    "${venv}/bin/lunorbit-data" list > /dev/null
    "${venv}/bin/lunorbit-od" --version
done
echo "wheel ok: ${name}"
