# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Clang 22 host toolchain (ADR-0025): second compiler, clang-tidy, sanitizers.
find_program(LUNORBIT_CLANGXX NAMES clang++-22 clang++ REQUIRED)
find_program(LUNORBIT_CLANG NAMES clang-22 clang REQUIRED)
set(CMAKE_CXX_COMPILER "${LUNORBIT_CLANGXX}" CACHE FILEPATH "")
set(CMAKE_C_COMPILER "${LUNORBIT_CLANG}" CACHE FILEPATH "")
