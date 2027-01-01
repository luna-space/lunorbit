// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The integrator's options described (spec 0032 section 6.7, increment 3.9), tier H: the field table of
// dynamics::Options, every field optional with its default.
#include <string_view>
#include <tuple>

#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/units.hpp"

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::Options >
{
    using T = lunorbit::dynamics::Options;
    static constexpr std::string_view name = "IntegratorOptions";
    static constexpr std::string_view doc = "DOP853's tolerances and limits (spec 0003).";
    static constexpr auto fields = std::tuple{
        field( "rtol", &T::rtol, "The relative tolerance." ).optional().positive(),
        field( "atol", &T::atol, "The absolute tolerance." ).optional().positive(),
        field( "h_max", &T::h_max, "The largest step; 0: no limit.", units::time ).optional().at_least( 0.0 ),
        field( "h_initial", &T::h_initial, "The first step; 0: automatic.", units::time ).optional().at_least( 0.0 ),
        field( "max_steps", &T::max_steps, "Accepted and rejected steps at most." ).optional().at_least( 1.0 ),
        field( "event_tolerance", &T::event_tolerance, "The events' epochs' accuracy.", units::time )
            .optional()
            .positive(),
        field( "reserve", &T::reserve, "The steps expected (a stored trajectory's)." ).optional(),
    };
};
