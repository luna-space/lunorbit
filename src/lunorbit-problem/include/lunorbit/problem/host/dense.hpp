// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The problem interface in its dense form (ADR-0016; spec 0021 (10), increment 2), tier H: LUNOPT's
// (third_party/lunopt, ADR-0030), its names in lunorbit::problem.
#include <cstddef>
#include <utility>

#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/host/dynamic.hpp"

#include "lunopt/ad.hpp"
#include "lunopt/dense.hpp"

namespace lunorbit::problem
{

using lunopt::Constraint;
using lunopt::DenseProblem;
using lunopt::Evaluate;
using lunopt::Evaluation;
using lunopt::values;
using lunopt::Variable;

// lunorbit's dual numbers for LUNOPT's automatic differentiation (lunopt/ad.hpp): the model code is written for them.
using AdScalar = math::Dual< double, math::Dynamic >;

struct Duals
{
    using First = AdScalar;
    using Second = math::Dual< AdScalar, math::Dynamic >;
};

// lunopt::by_ad with lunorbit's dual numbers: `f` takes the unknowns as a std::vector< T > for T = double and AdScalar.
template< class F >
[[nodiscard]] Evaluate by_ad( F f, std::size_t m )
{
    return lunopt::by_ad< Duals >( std::move( f ), m );
}

} // namespace lunorbit::problem
