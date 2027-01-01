// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Dynamic derivative storage (ADR-0006, item 2): any number of columns, heap-allocated; lunad's (lunad/dynamic.hpp,
// ADR-0031), forwarded into lunorbit::math. Tier H (host only). Intended for derivatives with many global columns at
// derivative boundaries and in the problem layer, not for model code. Allocation failure terminates (Dual operations
// are noexcept); a workspace arena (ADR-0007) replaces the default allocator later.

#include "lunorbit/math/derivative_storage.hpp"

#include "lunad/dynamic.hpp"

namespace lunorbit::math
{

using lunad::Dynamic;
using lunad::DynamicStorage;

} // namespace lunorbit::math
