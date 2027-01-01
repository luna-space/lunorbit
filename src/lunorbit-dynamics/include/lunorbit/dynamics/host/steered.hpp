// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The law of spec 0028 flown in the full dynamics (increment 3, (16)), tier H: the model's dynamics plus the thrust
// steered by the costates given in time, on the osculating state, over the falling mass; a switched model as the
// model's dynamics are, so that the shadow's contacts still end the steps (as the planner's finite burns, spec 0027
// increment 4). With a thrust fraction below one, the thrust is switched by the design's switch at the osculating true
// longitude, and the mass is the design's (35); with eclipses in the design, the thrust is off in the flight model's
// own shadow (76), the mass the design's too.
#include <cstddef>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/host/averaged.hpp"
#include "lunorbit/dynamics/steered_flight.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// L: the law's scalar (double; a dual where the flight's partials to the law are wanted, spec 0028 (62), the state then
// of the same dual).
template< class F, class L = double >
struct Steered
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;
    using Error = F::Error;
    using Mode = F::Mode;
    static constexpr std::size_t switch_count = F::switch_count;
    static constexpr bool continuous_switches = true;

    const F* f{ nullptr };
    const AdjointNodes< L >* law{ nullptr };
    double mu{ 0.0 };     // km^3/s^2, of the elements the law reads
    double thrust{ 0.0 }; // kN
    double flow{ 0.0 };   // kg/s
    double mass{ 0.0 };   // kg at `start`
    Tdb start{};
    // Spec 0028 (35): the design's switch and state in time; none: the thrust on throughout, the mass linear in time.
    const SwitchTable* coasting{ nullptr };
    const AveragedModel* model{ nullptr }; // the design's (its switch's score, its eclipses)

    [[nodiscard]] bool switched() const noexcept { return model->fraction < 1.0 || !law->fractions.empty(); }

    // Spec 0031 increment 1: the tier-K flight over spans of the law and the table (one implementation).
    [[nodiscard]] SteeredFlight< F, L > flight() const noexcept
    {
        SwitchView design;
        if ( coasting != nullptr )
        {
            design = SwitchView{ .epochs = coasting->epochs, .entries = coasting->entries };
        }
        return SteeredFlight< F, L >{
            .f = f,
            .law = LawView< L >{ .epochs = law->epochs, .values = law->values, .fractions = law->fractions },
            .mu = mu,
            .thrust = thrust,
            .flow = flow,
            .mass = mass,
            .start = start,
            .design = design,
            .model = model,
            .coasting = false
        };
    }

    template< math::Real S, math::Real Dt >
    [[nodiscard]] Expected< Vec< S, 6 >, Error > operator()(
        const Tdb& t_ref, const Dt& dt, const Vec< S, 6 >& x ) const
    {
        return flight()( t_ref, dt, x );
    }

    template< math::Real S, math::Real Dt >
    [[nodiscard]] Expected< Vec< S, 6 >, Error > operator()(
        const Tdb& t_ref, const Dt& dt, const Vec< S, 6 >& x, const Mode& /*mode*/ ) const
    {
        return ( *this )( t_ref, dt, x );
    }

    [[nodiscard]] bool has_contacts() const noexcept { return f->has_contacts(); }

    template< math::Real S, math::Real Dt >
    [[nodiscard]] auto switching( const Tdb& t_ref, const Dt& dt, const Vec< S, 6 >& x ) const
    {
        return f->switching( t_ref, dt, x );
    }

    [[nodiscard]] Mode next_mode( const Mode& m, std::size_t j, bool rising ) const noexcept
    {
        return f->next_mode( m, j, rising );
    }
};
// NOLINTEND(readability-redundant-member-init)

} // namespace lunorbit::dynamics
