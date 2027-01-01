// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Derivatives of a function in one call (tier H; the user interface's analysis, option A): lunad's
// (lunad/derivatives.hpp, ADR-0031), forwarded into lunorbit::ad.
//
//   const auto accel = []( const auto& r, const auto& mu ) { return acceleration( r, mu ); };
//   const auto [a, da_dr, da_dmu] = lunorbit::ad::jacobian( accel, r, mu );       // value, then one block per input
//   const auto [a2, da_dr2] = lunorbit::ad::jacobian( accel, r, lunorbit::ad::constant( mu ) );
//   const auto [u, du_dr] = lunorbit::ad::gradient( potential, r );
//   const auto [y, dy] = lunorbit::ad::derivative( f, 0.7 );
//
// The inputs are doubles or fixed-size vectors of doubles (Vec< double, N >); constant( x ) passes x unchanged and
// is not differentiated. Each differentiated input gets its own columns of a Dual< double, Static< K > >, K the
// total input size: no heap, the cost of seeding by hand. The function must be generic over the scalar type and
// return a scalar or a fixed-size vector (not an Eigen expression that refers to its locals).

#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/jacobian.hpp"

#include "lunad/derivatives.hpp"

namespace lunorbit::ad
{

using lunad::Constant;
using lunad::constant;
using lunad::derivative;
using lunad::gradient;
using lunad::jacobian;

} // namespace lunorbit::ad
