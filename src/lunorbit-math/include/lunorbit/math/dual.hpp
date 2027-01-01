// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Forward-mode AD: Dual< V, G > with a scalar value type (spec 0004, eqs. (1)-(4); ADR-0005, ADR-0006): lunad's
// (lunad/dual.hpp, ADR-0031), forwarded into lunorbit::math. Tier K (ADR-0025): header-only, no exceptions,
// device-callable; no allocation with the Static and Bounded storage policies (derivative_storage.hpp). Vector-valued
// duals: vector_dual.hpp.
//
// - Value parts are computed with exactly the operations of the plain T computation, so the value of a Dual result is
//   bitwise equal to the T result (spec 0004; ADR-0019).
// - Comparisons compare value parts only and return MaskOf< T >; use select() to choose between whole Duals.
// - Nesting (Dual< Dual< double, Static< M > >, Static< N > >) gives second derivatives.
// - Operands may have different column counts (Bounded, Dynamic); missing columns are zero.
// - Implicit conversion from T and from the primal type (exact: zero derivative part); explicit only from integers;
//   none from other floating-point types (double for float-based Duals).

#include "lunorbit/math/derivative_storage.hpp"
#include "lunorbit/math/real.hpp"

#include "lunad/dual.hpp"

namespace lunorbit::math
{

using lunad::ConstantOf;
using lunad::Dual;

} // namespace lunorbit::math
