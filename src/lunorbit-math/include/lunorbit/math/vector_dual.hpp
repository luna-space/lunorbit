// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Vector-valued duals (ADR-0006, item 2; spec 0004): Dual< Vec< S, M >, G > holds a value vector and one contiguous
// M x columns Jacobian (structure of arrays); lunad's (lunad/vector_dual.hpp, ADR-0031), forwarded into lunorbit::math.
// Used by integrators, derivative boundaries, frame transformations and STM composition; model code works on
// Vec< Dual< S, G >, M > (array of structures) and converts at the boundary with to_elements / from_elements.
// Tier K (ADR-0025) for Static and Bounded storage; Dynamic storage is host only.

#include "lunorbit/math/derivative_storage.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/real.hpp"

#include "lunad/vector_dual.hpp"

namespace lunorbit::math
{

using lunad::from_elements;
using lunad::to_elements;
using lunad::VectorDual;

} // namespace lunorbit::math
