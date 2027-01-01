# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Build options (ADR-0009 profiles, ADR-0019 reproducibility, ADR-0024 tooling).

option(LUNORBIT_BUILD_TESTS  "Build unit tests" ON)
option(LUNORBIT_WERROR       "Treat warnings as errors" OFF)
option(LUNORBIT_ENABLE_CUDA  "Build CUDA kernels and GPU tests (ADR-0018)" OFF)
option(LUNORBIT_HARDENED     "Hardened standard library assertions (ADR-0024)" OFF)
option(LUNORBIT_PYTHON       "Build the Python bindings (ADR-0004; needs Python 3.12+ with nanobind)" OFF)
option(LUNORBIT_UNITY_BUILD  "Compile the test files and the Python module in batches (unity builds; cmake/LunorbitComponent.cmake)" OFF)
option(LUNORBIT_REFLECTION   "Check every field table against its type by C++26 reflection (GCC 16 -freflection; spec 0032 increment 1.9)" OFF)
# The averaged low-thrust transfer design and what serves it (specs 0028 to 0031, the electric orbit raising's: the
# collocation, phases, the hybrid and joint transfers, the attitude, multiple shooting in the full dynamics, the
# samples, the design's law for a trajectory; their device kernels, tests and Python bindings). On by default, so that
# a wheel has it; the presets build it in `release` alone, where its regression tests run, and the everyday gate
# leaves out its heaviest units.
option(LUNORBIT_TRANSFER_DESIGN "Build the averaged low-thrust transfer design (specs 0028 to 0031)" ON)
set(LUNORBIT_SANITIZE "" CACHE STRING "Sanitizers: '', 'address,undefined' or 'thread'")
# Components whose tests a preset leaves out (math;time-frames;dynamics;problem;estimation;products): the device's
# preset builds and runs the device's tests and the Python module's alone (the others' are the other presets'), the
# on-board cross build leaves out the ground components' (the optimiser, the estimation, the products: minutes each
# under QEMU, and not what the on-board profile is for). Their tier-K headers are still compiled in every preset.
set(LUNORBIT_SKIP_TESTS "" CACHE STRING "Components whose tests are not built (a list)")
set(LUNORBIT_PROFILE "ground" CACHE STRING "Deployment profile: ground or onboard (ADR-0009)")
set_property(CACHE LUNORBIT_PROFILE PROPERTY STRINGS ground onboard)

# CALCEPH (ADR-0014): optional ground backend and in-process test oracle (spec 0002). Built from
# source as an external project; not available in the on-board profile or when cross compiling.
if(LUNORBIT_PROFILE STREQUAL "onboard" OR CMAKE_CROSSCOMPILING)
    set(_lunorbit_calceph_default OFF)
else()
    set(_lunorbit_calceph_default ON)
endif()
option(LUNORBIT_WITH_CALCEPH "Build CALCEPH (ground backend, test oracle)" ${_lunorbit_calceph_default})

if(LUNORBIT_PROFILE STREQUAL "onboard")
    # On-board profile: tier K only, C++23, no exceptions/RTTI in checked code.
    set(LUNORBIT_HOST_CXX_STANDARD 23)
    if(LUNORBIT_ENABLE_CUDA)
        message(FATAL_ERROR "LUNORBIT_ENABLE_CUDA is not allowed in the onboard profile")
    endif()
    if(LUNORBIT_WITH_CALCEPH)
        message(FATAL_ERROR "LUNORBIT_WITH_CALCEPH is not allowed in the onboard profile")
    endif()
else()
    set(LUNORBIT_HOST_CXX_STANDARD 26)
endif()
