# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Compiler flags. Global flags (apply to dependencies too): floating-point
# rules, sanitizers, hardening. Warnings only for lunorbit targets (lunorbit_warnings).

# --- Floating point (ADR-0019): no FMA contraction, no fast-math ------------
add_compile_options(
    "$<$<COMPILE_LANGUAGE:C,CXX>:-ffp-contract=off>"
    "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false;-Xcompiler=-ffp-contract=off>")

# --- CUDA: constexpr standard library in device code (ADR-0025) ---------------
# Lets tier-K code use std::array and other constexpr std functions on the device.
add_compile_options("$<$<COMPILE_LANGUAGE:CUDA>:--expt-relaxed-constexpr>")

# --- Sanitizers (ADR-0021) ----------------------------------------------------
if(LUNORBIT_SANITIZE)
    set(_san "-fsanitize=${LUNORBIT_SANITIZE};-fno-omit-frame-pointer")
    if(LUNORBIT_SANITIZE MATCHES "undefined")
        list(APPEND _san "-fno-sanitize-recover=undefined")
    endif()
    add_compile_options("$<$<COMPILE_LANGUAGE:C,CXX>:${_san}>")
    add_link_options("${_san}")
endif()

# --- Hardened standard library (ADR-0024) -------------------------------------
if(LUNORBIT_HARDENED)
    add_compile_definitions(_GLIBCXX_ASSERTIONS)
endif()

# --- Warnings for lunorbit code ------------------------------------------------
add_library(lunorbit_warnings INTERFACE)
add_library(lunorbit::warnings ALIAS lunorbit_warnings)
target_compile_options(lunorbit_warnings INTERFACE
    "$<$<COMPILE_LANGUAGE:CXX>:-Wall;-Wextra;-Wpedantic;-Wconversion;-Wsign-conversion;-Wshadow;-Wdouble-promotion;-Wundef>"
    "$<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=-Wall,-Wextra>")
if(LUNORBIT_WERROR)
    target_compile_options(lunorbit_warnings INTERFACE
        "$<$<COMPILE_LANGUAGE:CXX>:-Werror>"
        "$<$<COMPILE_LANGUAGE:CUDA>:-Werror=all-warnings>")
endif()

# --- Field tables checked by reflection (spec 0032 increment 1.9) ------------
# lunorbit's own targets in C++26 only (not the C++23 tier-K checks): describe.hpp checks each table's entries against its
# type's members where __cpp_impl_reflection is defined.
if(LUNORBIT_REFLECTION)
    if(NOT CMAKE_CXX_COMPILER_ID STREQUAL "GNU" OR CMAKE_CXX_COMPILER_VERSION VERSION_LESS 16)
        message(FATAL_ERROR "LUNORBIT_REFLECTION needs GCC 16 or later (-freflection)")
    endif()
    if(NOT LUNORBIT_HOST_CXX_STANDARD EQUAL 26)
        message(FATAL_ERROR "LUNORBIT_REFLECTION needs C++26 (not the onboard profile)")
    endif()
    target_compile_options(lunorbit_warnings INTERFACE
        "$<$<AND:$<COMPILE_LANGUAGE:CXX>,$<STREQUAL:$<TARGET_PROPERTY:CXX_STANDARD>,26>>:-freflection>")
endif()
