// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The averaged dynamics' constants described (spec 0032 section 6.7, increment 3.9), tier H: the field tables of
// AveragedDrag, AveragedBodies and AveragedModel (spec 0028), from which their reader, writer, comparison and Python
// methods come. The types are spec 0028's, unchanged.
#include <array>
#include <string_view>
#include <tuple>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/host/config/units.hpp"

template<>
struct lunorbit::config::Choices< lunorbit::dynamics::Placement >
{
    static constexpr std::array names{
        Choice< lunorbit::dynamics::Placement >{ .value = lunorbit::dynamics::Placement::Nodes,
                                                 .name = "nodes",
                                                 .doc =
                                                     "Thrust arcs centred on the nodes, the coasts at the antinodes." },
        Choice< lunorbit::dynamics::Placement >{ .value = lunorbit::dynamics::Placement::Effectivity,
                                                 .name = "effectivity",
                                                 .doc = "The coasts where the thrust is least effective." },
    };
};

template<>
struct lunorbit::config::Choices< lunorbit::dynamics::AveragedCenter >
{
    static constexpr std::array names{
        Choice< lunorbit::dynamics::AveragedCenter >{ .value = lunorbit::dynamics::AveragedCenter::Earth,
                                                      .name = "earth",
                                                      .doc = "About the Earth: the Sun's and the Moon's pulls." },
        Choice< lunorbit::dynamics::AveragedCenter >{ .value = lunorbit::dynamics::AveragedCenter::Moon,
                                                      .name = "moon",
                                                      .doc = "About the Moon: the Sun's and the Earth's pulls." },
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::AveragedDrag >
{
    using T = lunorbit::dynamics::AveragedDrag;
    static constexpr std::string_view name = "AveragedDrag";
    static constexpr std::string_view doc =
        "Drag in the averaged dynamics: an exponential atmosphere rotating about the frame's z.";
    static constexpr auto fields = std::tuple{
        field( "cd_area", &T::cd_area, "c_D A; 0: no drag.", units::area ).optional().at_least( 0.0 ),
        field( "reference_height", &T::reference_height, "The density's reference height.", units::length ).optional(),
        field( "reference_density", &T::reference_density, "The density at the reference height.", units::density )
            .optional()
            .at_least( 0.0 ),
        field( "scale_height", &T::scale_height, "The density's scale height.", units::length ).optional().positive(),
        field( "rotation", &T::rotation, "The atmosphere's rate about the frame's z.", units::angular_rate ).optional(),
        field( "flattening", &T::flattening, "The body's flattening (the height to first order in it)." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::AveragedBodies >
{
    using T = lunorbit::dynamics::AveragedBodies;
    static constexpr std::string_view name = "AveragedBodies";
    static constexpr std::string_view doc =
        "The Sun and the Moon in the averaged dynamics by the low-precision series; about the Moon the Sun and the "
        "Earth.";
    static constexpr auto fields = std::tuple{
        field( "sun", &T::sun, "The Sun's gravitational parameter; 0: no pull.", units::gravitational_parameter )
            .optional()
            .at_least( 0.0 ),
        field(
            "moon", &T::moon, "The Moon's gravitational parameter about the Earth; 0: no pull.",
            units::gravitational_parameter )
            .optional()
            .at_least( 0.0 ),
        field( "epoch", &T::epoch, "The rates' time origin: seconds of TDB past J2000.0.", units::time ).optional(),
        field( "frame", &T::frame, "The rotation from EME2000 to the transfer's axes, by rows." ).optional(),
        field( "center", &T::center, "The body the dynamics are about." ).optional(),
        field(
            "earth", &T::earth, "The Earth's gravitational parameter about the Moon; 0: no pull.",
            units::gravitational_parameter )
            .optional()
            .at_least( 0.0 ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::AveragedModel >
{
    using T = lunorbit::dynamics::AveragedModel;
    static constexpr std::string_view name = "AveragedModel";
    static constexpr std::string_view doc = "The averaged dynamics' constants.";
    static constexpr auto fields = std::tuple{
        field( "mu", &T::mu, "The central body's gravitational parameter.", units::gravitational_parameter ).positive(),
        field( "j2", &T::j2, "J2, unnormalised; 0: none." ).optional(),
        field( "radius", &T::radius, "J2's and J3's reference radius.", units::length ).optional().at_least( 0.0 ),
        field( "thrust", &T::thrust, "The engine's thrust; 0: a coast.", units::force ).at_least( 0.0 ),
        field( "exhaust", &T::exhaust, "The exhaust velocity g0 Isp.", units::velocity ).at_least( 0.0 ),
        field( "samples", &T::samples, "The points over a revolution." ).optional().at_least( 1.0 ),
        field( "fraction", &T::fraction, "The thrust's share of each revolution's time.", units::ratio )
            .optional()
            .above( 0.0 )
            .at_most( 1.0 ),
        field( "switch_width", &T::switch_width, "The switch's radius over its score's spread (kappa)." )
            .optional()
            .positive(),
        field( "placement", &T::placement, "Where the coasts go." ).optional(),
        field( "pointing_r", &T::pointing_r, "The pointing error about R (out of the plane).", units::angle )
            .optional(),
        field( "pointing_t", &T::pointing_t, "The pointing error about T.", units::angle ).optional(),
        field( "pointing_n", &T::pointing_n, "The pointing error about N (within the plane).", units::angle )
            .optional(),
        field( "bias_p", &T::bias_p, "A constant rate added to p's.", units::velocity ).optional(),
        field( "bias_f", &T::bias_f, "A constant rate added to f's [1/s]." ).optional(),
        field( "bias_g", &T::bias_g, "A constant rate added to g's [1/s]." ).optional(),
        field( "bias_h", &T::bias_h, "A constant rate added to h's [1/s]." ).optional(),
        field( "bias_k", &T::bias_k, "A constant rate added to k's [1/s]." ).optional(),
        field( "j3", &T::j3, "J3, unnormalised; 0: none." ).optional(),
        field( "drag", &T::drag, "Drag, averaged numerically; c_D A 0: none." ).optional(),
        field(
            "bodies", &T::bodies,
            "The Sun and the Moon (about the Moon the Sun and the Earth); none pulling and no "
            "epoch: none." )
            .optional(),
        field( "eclipses", &T::eclipses, "The engine off in the body's shadow." ).optional(),
        field( "shadow_width", &T::shadow_width, "The shadow's edge, in points." ).optional().positive(),
        field( "sun_exclusion", &T::sun_exclusion, "The engine off within this angle of the Sun's line.", units::angle )
            .optional()
            .at_least( 0.0 ),
        field( "exclusion_width", &T::exclusion_width, "The zone's edge, in points." ).optional().positive(),
    };
};
