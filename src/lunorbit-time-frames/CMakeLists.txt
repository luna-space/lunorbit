# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# lunorbit-time-frames: epochs and time scales, frames, SPK reading and ephemeris evaluation (ADR-0010,
# ADR-0014, spec 0002).
lunorbit_add_component(time_frames)
target_link_libraries(lunorbit_time_frames INTERFACE lunorbit::math)

if(LUNORBIT_BUILD_TESTS AND NOT "time-frames" IN_LIST LUNORBIT_SKIP_TESTS)
    add_subdirectory(tests)
endif()
