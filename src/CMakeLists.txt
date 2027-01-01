# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Components in layer order (ADR-0010): a component may depend only on
# components listed before it.
add_subdirectory(lunorbit-math)
add_subdirectory(lunorbit-time-frames)
add_subdirectory(lunorbit-dynamics)
add_subdirectory(lunorbit-problem)
add_subdirectory(lunorbit-estimation)
add_subdirectory(lunorbit-products)
add_subdirectory(lunorbit-gpu)
