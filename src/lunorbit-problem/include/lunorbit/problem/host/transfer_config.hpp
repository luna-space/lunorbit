// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The averaged design's setups described (spec 0032 section 6.7, increment 3.9), tier H: the field tables of
// TransferTarget, PathConstraint, TransferSetup, PhaseSetup and PhasedSetup (spec 0028), from which their reader,
// writer, comparison and Python methods come. The types are spec 0028's, unchanged: a value that NaN marks as free
// or open is left out of a file (`nan_when_absent`).
#include <array>
#include <string_view>
#include <tuple>

#include "lunorbit/dynamics/host/averaged_config.hpp"
#include "lunorbit/dynamics/host/integrate_config.hpp"
#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/host/config/units.hpp"
#include "lunorbit/problem/host/phases.hpp"
#include "lunorbit/problem/host/transfer.hpp"

template<>
struct lunorbit::config::Choices< lunorbit::problem::PathFunction >
{
    using F = lunorbit::problem::PathFunction;
    static constexpr std::array names{
        Choice< F >{ .value = F::PerigeeRadius,
                     .name = "perigee_radius",
                     .doc = "p / ( 1 + e ) [km], e smoothed at the circle." },
        Choice< F >{
            .value = F::ApogeeRadius, .name = "apogee_radius", .doc = "p / ( 1 - e ) [km], e smoothed at the circle." },
        Choice< F >{ .value = F::SemiMajorAxis, .name = "semi_major_axis", .doc = "The mean semi-major axis [km]." },
        Choice< F >{ .value = F::Eccentricity, .name = "eccentricity", .doc = "The mean eccentricity." },
        Choice< F >{ .value = F::Inclination, .name = "inclination", .doc = "The mean inclination [rad]." },
        Choice< F >{ .value = F::SunAngle,
                     .name = "sun_angle",
                     .doc = "The thrust's line off the Sun's over each point's revolution [rad] (spec 0028 (88))." },
    };
};

template<>
struct lunorbit::config::Choices< lunorbit::problem::FractionForm >
{
    using F = lunorbit::problem::FractionForm;
    static constexpr std::array names{
        Choice< F >{ .value = F::Given, .name = "given", .doc = "The model's fraction." },
        Choice< F >{ .value = F::One, .name = "one", .doc = "One free fraction for the transfer or the phase." },
        Choice< F >{ .value = F::PerNode, .name = "nodes", .doc = "A free fraction per costate node." },
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::problem::TransferTarget >
{
    using T = lunorbit::problem::TransferTarget;
    static constexpr std::string_view name = "TransferTarget";
    static constexpr std::string_view doc =
        "A transfer's target (or its start) by mean elements (spec 0028 (14), (25), (58)): a value left out is free, "
        "a range's end left out open.";
    static constexpr auto fields = std::tuple{
        field( "a", &T::a, "The semi-major axis; left out: free.", units::length ).nan_when_absent(),
        field( "e", &T::e, "The eccentricity; left out: free." ).nan_when_absent(),
        field( "i", &T::i, "The inclination; left out: free.", units::angle ).nan_when_absent(),
        field( "aop", &T::aop, "The argument of perigee; left out: free.", units::angle ).nan_when_absent(),
        field( "raan", &T::raan, "The node; left out: free.", units::angle ).nan_when_absent(),
        field( "tolerance_a", &T::tolerance_a, "a's tolerance.", units::length ).optional().positive(),
        field( "tolerance_e", &T::tolerance_e, "e's tolerance." ).optional().positive(),
        field( "tolerance_i", &T::tolerance_i, "i's tolerance.", units::angle ).optional().positive(),
        field( "node_rate", &T::node_rate, "The node's drift.", units::angular_rate ).optional(),
        field( "perigee_rate", &T::perigee_rate, "The argument of perigee's drift.", units::angular_rate ).optional(),
        field( "a_min", &T::a_min, "a's range's lower end; left out: open.", units::length ).nan_when_absent(),
        field( "a_max", &T::a_max, "a's range's upper end; left out: open.", units::length ).nan_when_absent(),
        field( "e_min", &T::e_min, "e's range's lower end; left out: open." ).nan_when_absent(),
        field( "e_max", &T::e_max, "e's range's upper end; left out: open." ).nan_when_absent(),
        field( "i_min", &T::i_min, "i's range's lower end; left out: open.", units::angle ).nan_when_absent(),
        field( "i_max", &T::i_max, "i's range's upper end; left out: open.", units::angle ).nan_when_absent(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::problem::PathConstraint >
{
    using T = lunorbit::problem::PathConstraint;
    static constexpr std::string_view name = "PathConstraint";
    static constexpr std::string_view doc =
        "A function of the averaged state held within [ min, max ] along the collocation (spec 0028 (82), (88), "
        "(91)), in the function's internal unit.";
    static constexpr auto fields = std::tuple{
        field( "function", &T::function, "The function." ),
        field( "min", &T::min, "The lower bound; left out: open." ).nan_when_absent(),
        field( "max", &T::max, "The upper bound; left out: open." ).nan_when_absent(),
        field( "margin", &T::margin, "sun_angle's margin (its aggregate's sharpness).", units::angle )
            .optional()
            .positive(),
        field( "places", &T::places, "Shares of the time where it holds; empty: every point.", units::ratio )
            .optional()
            .between( 0.0, 1.0 ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::problem::TransferSetup >
{
    using T = lunorbit::problem::TransferSetup;
    static constexpr std::string_view name = "TransferSetup";
    static constexpr std::string_view doc =
        "A transfer (spec 0028 (12) to (14), (36) to (38), (56), (82)): the averaged model, the start's averaged "
        "state, the target, the costate nodes, the integration, the duration and the fraction's form.";
    static constexpr auto fields = std::tuple{
        field( "model", &T::model, "The averaged model." ),
        field( "x0", &T::x0, "The start's averaged state: p [km], f, g, h, k, the mass [kg]." ),
        field( "target", &T::target, "The target's mean elements." ),
        field( "start", &T::start, "The start given by its elements (the collocation's); none: x0, fixed." ),
        field( "nodes", &T::nodes, "The costate nodes." ).optional().at_least( 2.0 ),
        field( "gauge", &T::gauge, "The costate of ln p at every node: +1 raises, -1 lowers." ).optional(),
        field( "integration", &T::integration, "The first guess's propagation." ).optional(),
        field( "duration", &T::duration, "The duration; 0: free (the fastest).", units::time )
            .optional()
            .at_least( 0.0 ),
        field( "fraction", &T::fraction, "The fraction's form." ).optional(),
        field( "fraction_min", &T::fraction_min, "A free fraction's lower bound.", units::ratio ).optional(),
        field( "fraction_max", &T::fraction_max, "A free fraction's upper bound.", units::ratio ).optional(),
        field( "path", &T::path, "Path constraints (the collocation's)." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::problem::PhaseSetup >
{
    using T = lunorbit::problem::PhaseSetup;
    static constexpr std::string_view name = "PhaseSetup";
    static constexpr std::string_view doc =
        "One phase of a transfer of phases (spec 0028 (46)): its model, law, mesh, fraction, duration's bounds and "
        "first guess.";
    static constexpr auto fields = std::tuple{
        field( "model", &T::model, "The phase's averaged model." ),
        field( "nodes", &T::nodes, "The law's nodes; 0: a coast." ).optional(),
        field( "intervals", &T::intervals, "The mesh's intervals (a multiple of nodes - 1)." ).optional(),
        field( "fraction", &T::fraction, "The fraction's form." ).optional(),
        field( "fraction_min", &T::fraction_min, "A free fraction's lower bound.", units::ratio ).optional(),
        field( "fraction_max", &T::fraction_max, "A free fraction's upper bound.", units::ratio ).optional(),
        field( "fraction_joined", &T::fraction_joined, "The fraction the phase before's (spec 0028 (66))." ).optional(),
        field( "duration_min", &T::duration_min, "The duration's lower bound.", units::time ).optional(),
        field( "duration_max", &T::duration_max, "The duration's upper bound.", units::time ).optional(),
        field( "guess_nodes", &T::guess_nodes, "The first guess's costates, five a node." ).optional(),
        field( "guess_duration", &T::guess_duration, "The first guess's duration; 0: none.", units::time ).optional(),
        field( "guess_fractions", &T::guess_fractions, "The first guess's fractions.", units::ratio ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::problem::PhasedSetup >
{
    using T = lunorbit::problem::PhasedSetup;
    static constexpr std::string_view name = "PhasedSetup";
    static constexpr std::string_view doc =
        "A transfer of phases (spec 0028 (46) to (48)): the start, the target, the phases in order, the total "
        "duration.";
    static constexpr auto fields = std::tuple{
        field( "x0", &T::x0, "The start's averaged state: p [km], f, g, h, k, the mass [kg]." ),
        field( "target", &T::target, "The target's mean elements, after the total duration." ),
        field( "phases", &T::phases, "The phases, in order." ),
        field( "duration", &T::duration, "The total duration; 0: free (the least time).", units::time )
            .optional()
            .at_least( 0.0 ),
        field( "integration", &T::integration, "The first guess's propagation." ).optional(),
        field( "threads", &T::threads, "Threads; 0: the hardware's." ).optional(),
    };
};
