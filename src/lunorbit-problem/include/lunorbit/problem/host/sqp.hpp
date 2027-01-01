// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Our own optimiser, the dense SQP (spec 0021 revision 6, increment 6), tier H: LUNOPT's (third_party/lunopt,
// ADR-0030), its names in lunorbit::problem.
#include <utility>

#include "lunorbit/problem/host/dense.hpp"
#include "lunorbit/problem/host/qp.hpp"

#include "lunopt/ad.hpp"
#include "lunopt/sqp.hpp"

namespace lunorbit::problem
{

using lunopt::KktFactor;
using lunopt::linear_objective;
using lunopt::minimise;
using lunopt::Objective;
using lunopt::ObjectiveValue;
using lunopt::sqp_heading;
using lunopt::sqp_line;
using lunopt::SqpCounters;
using lunopt::SqpIteration;
using lunopt::SqpOptions;
using lunopt::SqpResult;
using lunopt::SqpStop;
using lunopt::stop_name;

// lunopt::objective_by_ad with lunorbit's dual numbers (dense.hpp).
template< class F >
[[nodiscard]] Objective objective_by_ad( F f )
{
    return lunopt::objective_by_ad< Duals >( std::move( f ) );
}

} // namespace lunorbit::problem
