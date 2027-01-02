// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// An orbit read at any epoch it covers, as the tracking's simulator (lunorbit.od.simulate_tracking) and the products'
// passes, pointing and TLE fit ask: a flight's or an estimate's own stored steps, or an ephemeris message interpolated.
// What it reads is held by it. Its class is bound with the products' natives (passes.cpp).
#pragma once

#include <expected>
#include <functional>
#include <string>
#include <vector>

#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit_python
{

struct PyOrbitStates
{
    using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;
    // About the Earth in ICRF [km, km/s]; an error outside the orbit. Called without the GIL.
    std::function< std::expected< lunorbit::Vec6d, lunorbit::Error >( const Tdb& ) > at;
    Tdb start;
    std::vector< std::string > about{}; // the bodies its dynamics' centres are, the Earth apart; NOLINT
};

} // namespace lunorbit_python
