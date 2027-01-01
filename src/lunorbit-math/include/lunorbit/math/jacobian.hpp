// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Vectors of duals as model code uses them (Vec< Dual< S, G >, M >): seeding independent variables, and reading
// value parts, Jacobians and gradients back (spec 0004, eqs. (5), (6)); lunad's (lunad/jacobian.hpp, ADR-0031),
// forwarded into lunorbit::math. Tier K for Static and Bounded storage.
//
//   const auto x = seed< Dual< double, Static< 6 > > >( x0 ); // x0 as variables 0 .. 5
//   const auto y = f( x );
//   const Mat6d phi = jacobian( y );                 // row i: derivatives of y[i]

#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/vector_dual.hpp"

#include "lunad/jacobian.hpp"

namespace lunorbit::math
{

using lunad::gradient;
using lunad::jacobian;
using lunad::seed;
using lunad::values;

} // namespace lunorbit::math
