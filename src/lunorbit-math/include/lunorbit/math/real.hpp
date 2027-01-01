// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The Real concept and the elementary functions of lunorbit's scalar types (ADR-0005): lunad's (lunad/real.hpp,
// ADR-0031), forwarded into lunorbit::math. Tier K (ADR-0025): header-only, no allocation, no exceptions,
// device-callable.
//
// Every scalar type T (double, float, Dual< T, G >, later Taylor, Lanes, ...) specialises RealTraits< T > (lunad's:
// a specialisation is made in namespace lunad). Generic code calls the function templates, never std:: functions
// and never RealTraits directly:
// - lunorbit code (inside namespace lunorbit) calls them unqualified: sqrt( x ), select( m, a, b ). The
// using-declarations at
//   the end of this header put them into namespace lunorbit, where unqualified lookup finds them before the C library's
//   global ::sqrt( double ), also for double, which has no associated namespace for argument-dependent lookup.
// - Code outside lunorbit qualifies them: lunorbit::sqrt( x ) (or lunad::sqrt( x )). A using-directive (using namespace
//   lunorbit;) is not enough: the C library's non-template ::sqrt( double ) then wins for double.
// - Inside a class with members of the same names (RealTraits specialisations), calls are qualified (lunad::sqrt),
//   or the member would be found.
//
// primal( x ) is where a decision must not depend on derivatives (step-size control, spec 0003 rule 1); select is
// used instead of `if` on data values (ADR-0005, rule 3). The elementary functions of double are the platform's (glibc
// on the host, libdevice under nvcc); LUNORBIT_REPRODUCIBLE_MATH (ADR-0019) will route them to a pinned correctly
// rounded library.

#include "lunad/real.hpp"

namespace lunorbit::math
{

using lunad::HasRealTraits;
using lunad::MaskOf;
using lunad::PrimalOf;
using lunad::Real;
using lunad::RealTraits;

using lunad::abs;
using lunad::acos;
using lunad::asin;
using lunad::atan;
using lunad::atan2;
using lunad::cbrt;
using lunad::cos;
using lunad::cube;
using lunad::exp;
using lunad::log;
using lunad::pow;
using lunad::primal;
using lunad::select;
using lunad::sin;
using lunad::sqrt;
using lunad::square;
using lunad::tan;

} // namespace lunorbit::math

namespace lunorbit
{

// Unqualified calls in lunorbit code find these first (see the top of this header).
using math::abs;
using math::acos;
using math::asin;
using math::atan;
using math::atan2;
using math::cbrt;
using math::cos;
using math::cube;
using math::exp;
using math::log;
using math::pow;
using math::primal;
using math::select;
using math::sin;
using math::sqrt;
using math::square;
using math::tan;

} // namespace lunorbit
