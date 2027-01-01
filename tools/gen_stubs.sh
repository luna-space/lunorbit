#!/usr/bin/env bash
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# The Python module's type stubs (spec 0032 section 8.2): nanobind's stubgen on a build's module (the gate preset's by
# default), into python/lunorbit/_lunorbit/ (the module's __init__.pyi and its submodules'), without the values of
# attributes (the version, `cuda`), so that one set serves every wheel. Private names are included (-P): the public
# signatures name the classes of the private areas `_orbits`, `_problem`, `_transfer`, `_od`, `_plan` and `_products`
# (the natives of lunorbit.orbits and the other Python modules, spec 0042 sections 4.4 and 4.5), and the package's own
# Python modules call the private functions. A
# submodule that is gone leaves its stub behind: remove it by hand. Run after changing the bindings, then commit;
# python/tests/test_stubs.py checks they are current.
#   tools/gen_stubs.sh [build directory]
set -euo pipefail
cd "$(dirname "$0")/.."
build=${1:-build/release} # the module with the transfer design (LUNORBIT_TRANSFER_DESIGN, the release preset alone)
python=${LUNORBIT_PYTHON:-.venv-python/bin/python}
PYTHONPATH="${build}/python" "${python}" -m nanobind.stubgen -q -m lunorbit._lunorbit -r -P --exclude-values -O python/lunorbit
