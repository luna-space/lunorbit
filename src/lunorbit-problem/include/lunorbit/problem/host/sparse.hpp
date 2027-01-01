// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The problem interface in its sparse form (spec 0028 increment 4, (21) to (23)), tier H: LUNOPT's (third_party/lunopt,
// ADR-0030), its names in lunorbit::problem.
#include <cstddef>
#include <utility>
#include <vector>

#include "lunorbit/problem/host/dense.hpp"
#include "lunorbit/problem/host/sqp.hpp"

#include "lunopt/ad.hpp"
#include "lunopt/sparse.hpp"

namespace lunorbit::problem
{

using lunopt::SparseDerivatives;
using lunopt::SparseEvaluation;
using lunopt::SparseHessian;
using lunopt::SparseMatrix;
using lunopt::SparseProblem;
using lunopt::SparseValues;

// lunopt::sparse_by_ad with lunorbit's dual numbers (dense.hpp).
template< class G, class F >
[[nodiscard]] SparseProblem sparse_by_ad(
    std::vector< Variable > variables, std::vector< Constraint > constraints, G g, F f )
{
    return lunopt::sparse_by_ad< Duals >(
        std::move( variables ), std::move( constraints ), std::move( g ), std::move( f ) );
}

} // namespace lunorbit::problem
