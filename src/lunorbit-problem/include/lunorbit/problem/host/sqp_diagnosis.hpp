// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The sparse SQP's diagnosis (spec 0028 revision 14, (53)), tier H: LUNOPT's (third_party/lunopt, ADR-0030), its names
// in lunorbit::problem.
#include "lunorbit/problem/host/sparse.hpp"
#include "lunorbit/problem/host/sqp.hpp"

#include "lunopt/sqp_diagnosis.hpp"

namespace lunorbit::problem
{

using lunopt::describe;
using lunopt::diagnose;
using lunopt::SqpConstraintFamily;
using lunopt::SqpConstraintReport;
using lunopt::SqpDiagnosis;
using lunopt::SqpUnknownFamily;
using lunopt::SqpUnknownReport;

} // namespace lunorbit::problem
