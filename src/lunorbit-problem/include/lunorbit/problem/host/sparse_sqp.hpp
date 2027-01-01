// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The sparse SQP (spec 0028 increment 4, (22), (23); revisions 15 and 26), tier H: LUNOPT's (third_party/lunopt,
// ADR-0030), its names in lunorbit::problem.
#include "lunorbit/problem/host/sparse.hpp"
#include "lunorbit/problem/host/sqp.hpp"

#include "lunopt/sparse_sqp.hpp"

namespace lunorbit::problem
{

using lunopt::minimise_sparse;

} // namespace lunorbit::problem
