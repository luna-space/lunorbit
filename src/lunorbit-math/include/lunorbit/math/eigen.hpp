// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Eigen integration (ADR-0015): lunorbit vector and matrix aliases; Eigen::NumTraits for scalar duals (spec 0004), so
// that Eigen fixed-size vectors and matrices of duals work, are lunad's (lunad/eigen.hpp, ADR-0031). Tier K (ADR-0025):
// fixed-size Eigen types only in model code.
//
// Model code uses lunorbit::math::dot, squared_norm, norm and cross (vector_ops.hpp), not Eigen's
// reductions (ADR-0006, item 4).

#include <type_traits>

#include <Eigen/Core>

#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/real.hpp"

#include "lunad/eigen.hpp"

namespace lunorbit
{

template< class T, int R, int C >
using Mat = Eigen::Matrix< T, R, C >;

template< class T, int N >
using Vec = Eigen::Matrix< T, N, 1 >;

template< class T >
using Vec3 = Vec< T, 3 >;

template< class T >
using Vec6 = Vec< T, 6 >;

template< class T >
using Mat3 = Mat< T, 3, 3 >;

template< class T >
using Mat6 = Mat< T, 6, 6 >;

// The scalar type of a vector or matrix (also a reference or an expression), for generic lambdas:
//   []( const auto& x ) { using T = lunorbit::ScalarOf< decltype( x ) >; ... }
template< class X >
using ScalarOf = std::remove_cvref_t< X >::Scalar;

// double versions (Eigen's Vector3d naming)
using Vec3d = Vec3< double >;
using Vec6d = Vec6< double >;
using Mat3d = Mat3< double >;
using Mat6d = Mat6< double >;

} // namespace lunorbit
