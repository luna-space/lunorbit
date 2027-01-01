# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
lunorbit_add_test(lunorbit_math_tests UNITY_BATCH 12
    SOURCES test_chebyshev.cpp test_dual.cpp test_dual_storage.cpp test_vector_ops.cpp test_vector_dual.cpp
            test_boundary.cpp test_roots.cpp test_format.cpp test_ad.cpp test_config.cpp test_variables.cpp
            test_sha256.cpp test_config_mechanism.cpp test_config_tables.cpp
    LIBS lunorbit::math lunorbit::config)

if(LUNORBIT_ENABLE_CUDA)
    # Kernels live in their own library; the Catch2 test (C++) calls a host
    # launcher, so Catch2 never goes through nvcc.
    add_library(lunorbit_math_cuda_kernels STATIC cuda/chebyshev_kernels.cu cuda/dual_kernels.cu)
    target_link_libraries(lunorbit_math_cuda_kernels PUBLIC lunorbit::math PRIVATE lunorbit_warnings)
    set_target_properties(lunorbit_math_cuda_kernels PROPERTIES CUDA_SEPARABLE_COMPILATION OFF)
    find_package(CUDAToolkit REQUIRED)
    target_link_libraries(lunorbit_math_cuda_kernels PUBLIC CUDA::cudart)

    lunorbit_add_test(lunorbit_math_cuda_tests
        SOURCES cuda/test_chebyshev_cuda.cpp cuda/test_dual_cuda.cpp
        LIBS lunorbit_math_cuda_kernels)
endif()

if(LUNORBIT_REFLECTION)
    # Spec 0032 increment 1.9: a table out of its type's order does not compile, and the error names the entry and
    # the member (a compile that must fail; its output is the test's).
    add_test(NAME lunorbit_config_reflection_order
        COMMAND ${CMAKE_CXX_COMPILER} -std=c++26 -freflection -fsyntax-only -I${PROJECT_SOURCE_DIR}/src/lunorbit-math/include
                ${CMAKE_CURRENT_SOURCE_DIR}/reflection_out_of_order.cpp)
    set_tests_properties(lunorbit_config_reflection_order PROPERTIES
        PASS_REGULAR_EXPRESSION "Describe< test_reflection::Swapped >: entry 0 \\('name'\\) is not member 0 \\('duration'\\)")
endif()
