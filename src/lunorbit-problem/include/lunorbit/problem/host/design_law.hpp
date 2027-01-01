// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// A law from a design (spec 0032 section 7.9, increment 4.9 part (c)): the `costates` law of an averaged design's
// result (spec 0028's collocation), for a trajectory's arc to fly it in the full dynamics. The caller composes the arc:
// its start the osculating state of the design's start (dynamics::coasting_state), its duration and fraction these,
// its rows the target's mean elements at its end.
#include <cstddef>
#include <expected>
#include <format>
#include <optional>
#include <span>
#include <string>
#include <utility>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/host/config/names.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/problem/host/collocation.hpp"
#include "lunorbit/problem/host/transfer.hpp"

namespace lunorbit::problem
{

// The law, the design's duration [s], its thrust fraction (1: on throughout) and whether its engine is off in the
// shadow (the arc's `eclipses: coast`, spec 0041 2.6).
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct DesignLaw
{
    dynamics::CostatesLaw law{};
    double duration{ 0.0 };
    double fraction{ 1.0 };
    bool eclipses{ false };
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::design_law_impl
{

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "problem.design_law", .message = std::move( message ) };
}

// What the flight has no counterpart of (section 7.9): a fraction per node, arcs placed by effectivity, the Sun's zone,
// a pointing error, the hybrid's biases. The shadow it has (spec 0041 2.6).
[[nodiscard]] inline std::optional< Error > refused( const TransferSetup& setup )
{
    const dynamics::AveragedModel& m = setup.model;
    if ( setup.fraction == FractionForm::PerNode )
    {
        return error( "a design with a fraction per node: the flight's fraction is one over its arc" );
    }
    if ( m.placement != dynamics::Placement::Nodes && ( m.fraction < 1.0 || setup.fraction != FractionForm::Given ) )
    {
        return error( "a design whose thrust arcs are placed by effectivity: the flight centres them on the nodes" );
    }
    if ( m.sun_exclusion > 0.0 )
    {
        return error( "a design with a zone about the Sun's line: the flight has none" );
    }
    if ( m.pointing_r != 0.0 || m.pointing_t != 0.0 || m.pointing_n != 0.0 )
    {
        return error( "a design with a pointing error: the flight's law has none" );
    }
    if ( m.bias_p != 0.0 || m.bias_f != 0.0 || m.bias_g != 0.0 || m.bias_h != 0.0 || m.bias_k != 0.0 )
    {
        return error( "a design with the hybrid's biases: the flight's dynamics are the full model's own" );
    }
    return std::nullopt;
}

} // namespace detail::design_law_impl

// The law of a design's nodes (K >= 2, equally spaced in its normalised time, in the axes `axes` of the design's
// elements), every node free or every one fixed; the duration and the fraction (the model's where given, the design's
// one free fraction where it has one); with eclipses, `eclipses` (the arc's `eclipses: coast`, the threshold 1/2, the
// design's logistic's middle). A design the flight cannot fly as it was designed is refused.
[[nodiscard]] std::expected< DesignLaw, Error > design_law(
    const TransferSetup& setup, std::span< const dynamics::Costates< double > > nodes,
    std::span< const double > fractions, double duration, const config::Ref< dynamics::UniverseAxes >& axes,
    bool free );

// The same from a collocation's result.
[[nodiscard]] std::expected< DesignLaw, Error > design_law(
    const TransferSetup& setup, const CollocationResult& result, const config::Ref< dynamics::UniverseAxes >& axes,
    bool free );

} // namespace lunorbit::problem
