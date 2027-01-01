// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Derivative storage policies for Dual< V, G > (ADR-0006, item 2; spec 0004): lunad's (lunad/storage.hpp, ADR-0031),
// forwarded into lunorbit::math. Tier K (ADR-0025). The host-only Dynamic policy is in lunorbit/math/host/dynamic.hpp.
//
// A policy G provides `template< class T > using Storage = ...`, a container of derivative columns with size(),
// resize( n ), operator[]( i ), get( i ) (zero for i >= size()) and merged_size( a, b ), and `is_static`. Columns
// beyond size() read as zero, so a constant (zero columns) combines with a variable (n columns) without special cases.

#include "lunad/storage.hpp"

namespace lunorbit::math
{

using lunad::Bounded;
using lunad::BoundedStorage;
using lunad::DerivativePolicy;
using lunad::Static;
using lunad::StaticStorage;

} // namespace lunorbit::math
