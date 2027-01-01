// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The dense solver (spec 0021 (11) to (13)), tier H: LUNOPT's (third_party/lunopt, ADR-0030), its names in
// lunorbit::problem.
#include "lunorbit/problem/host/dense.hpp"

#include "lunopt/dense_solver.hpp"

namespace lunorbit::problem
{

using lunopt::Method;
using lunopt::solve;
using lunopt::SolveOptions;
using lunopt::SolveResult;

} // namespace lunorbit::problem
