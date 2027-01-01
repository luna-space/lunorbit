// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Allocation counting for the zero-allocation tests (ADR-0028 item 6; spec 0003 test 10): the test binary
// replaces the global operator new (alloc_counter.cpp) and counts calls on the current thread.
#include <cstddef>

namespace lunorbit::dynamics::test
{

// Number of operator new calls on this thread since the program started.
std::size_t allocation_count() noexcept;

} // namespace lunorbit::dynamics::test
