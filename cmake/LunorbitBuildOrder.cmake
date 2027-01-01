# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# The heaviest targets' compiles started first (the roadmap, "The full gate in 20 to 30 minutes").
#
# Ninja (1.13) starts the ready commands deepest first, counted in commands to the end of the build, and takes no
# account of their durations (checked 2026-12-12). A host library's objects lie under a library, a test executable or
# the Python module, so they went first, and the Python module's and the test executables' unity batches, the
# longest units (up to 281 s and 9 GB), last: the full gate's last minutes ran on half its jobs. Here a chain of
# stamp commands (`cmake -E touch`) hangs after each listed target's objects, the first target deepest, so that they
# start first, in the order given; tools/mem_launcher.py then admits them longest first within the memory budget.

# lunorbit_build_first(<target>...): the targets heaviest first. A target that does not exist or is not built by
# default (EXCLUDE_FROM_ALL: the host libraries, which the cross build must not compile) is left out.
function(lunorbit_build_first)
    set(targets "")
    foreach(t IN LISTS ARGN)
        if(TARGET ${t})
            get_target_property(excluded ${t} EXCLUDE_FROM_ALL)
            if(NOT excluded)
                list(APPEND targets ${t})
            endif()
        endif()
    endforeach()
    list(LENGTH targets n)
    if(n EQUAL 0)
        return()
    endif()
    # Deeper than any other object: a host library's lie under at most a few libraries, a link and the module.
    math(EXPR length "${n} + 12")
    set(previous "")
    set(dir "${CMAKE_BINARY_DIR}/build_order")
    foreach(i RANGE 1 ${length})
        set(depends ${previous})
        if(i LESS_EQUAL n)
            math(EXPR index "${i} - 1")
            list(GET targets ${index} t)
            list(APPEND depends "$<TARGET_OBJECTS:${t}>")
        endif()
        add_custom_command(OUTPUT "${dir}/${i}.stamp"
            COMMAND "${CMAKE_COMMAND}" -E touch "${dir}/${i}.stamp"
            DEPENDS ${depends}
            COMMENT ""
            VERBATIM)
        set(previous "${dir}/${i}.stamp")
    endforeach()
    add_custom_target(lunorbit_build_order ALL DEPENDS "${previous}")
endfunction()
