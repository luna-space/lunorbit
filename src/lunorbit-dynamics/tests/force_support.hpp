// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The drag and the radiation pressure of a model against a reference file's rows (spec 0014 tests 3 and 11): the
// checks that test_drag.cpp and test_srp.cpp make on oracle/independent/data/force_reference.json (the terms in
// mpmath on ERFA's Earth rotation and CSPICE's Sun and Moon: oracle/independent/gen_force_reference.py), declared
// here for the tests that make them on another file of the same form.
#include "json_reader.hpp"

namespace lunorbit::dynamics::test
{

// A model of drag alone (the spacecraft and the atmosphere of spec 0014 test 8, ITRF with EOP of zero) against the
// file's `cases`: each acceleration within `limit` of the reference's, relative to it.
void check_model_drag( const Json& reference, double limit );

// A model of radiation pressure alone (the spacecraft of spec 0014 test 16, the Earth and the Moon as occulters)
// against the file's `srp_cases`: each acceleration within a limit of the reference's, relative to the unshadowed
// magnitude, in sunlight and in the shadows.
void check_model_srp( const Json& reference, double sunlit_limit, double shadow_limit );

} // namespace lunorbit::dynamics::test
