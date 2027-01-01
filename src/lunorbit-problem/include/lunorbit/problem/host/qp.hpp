// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The QP of the dense SQP (spec 0021 (16)), tier H: LUNOPT's (third_party/lunopt, ADR-0030), its names in
// lunorbit::problem.
#include "lunopt/qp.hpp"

namespace lunorbit::problem
{

using lunopt::QpOptions;
using lunopt::QpResult;
using lunopt::solve_qp;

} // namespace lunorbit::problem
