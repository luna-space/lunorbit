// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Spec 0031 (1) to (4), increment 3, tier K: one sample's flight of a commanded law from plain data, the same function
// on the host's threads (host/sample_batch.hpp) and on a device's thread (lunorbit-gpu's samples.cu): its start, its
// true spacecraft's thrust and flow, its mass, its end, its design (the averaged model with its own thrust, exhaust and
// pointing error) and its slice of the batch's switch tables; DOP853 with the contacts as the host's
// dynamics::integrate flies it (spec 0003; the events' settings its defaults), no trajectory kept.
#include <cstdint>
#include <span>

#include "lunorbit/config.hpp"
#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/events.hpp"
#include "lunorbit/dynamics/integration.hpp"
#include "lunorbit/dynamics/steered_flight.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// Spec 0031 (1), (2): a sample as it flies. Its osculating start at the batch's t0 (the transfer's frame); its true
// spacecraft's thrust [kN] and the design's flow [kg/s] (the fraction's share of thrust over exhaust velocity: the
// design's mass falls at it, spec 0028 (29)); its mass at t0 [kg]; its end (the law's, or its cut, spec 0028 (64));
// its design's averaged model (the switch's score, the eclipses, its pointing error (41)); its design's switch table,
// `count` entries from `first` in the batch's tables (0: the thrust on throughout, the mass linear in time).
struct SampleFlight
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

    Vec6d x0{ Vec6d::Zero() };
    double thrust{ 0.0 };
    double flow{ 0.0 };
    double mass{ 0.0 };
    Tdb end{};
    AveragedModel model{};
    std::uint32_t first{ 0 };
    std::uint32_t count{ 0 };
};

// Spec 0031 (4): a sample's end: the osculating state at its end, the integrator's accepted steps and right-hand side
// evaluations, and its error (status Ok: flown).
template< class E >
struct SampleEnd
{
    Vec6d x{ Vec6d::Zero() };
    std::int64_t steps{ 0 };
    std::int64_t evaluations{ 0 };
    IntegrationError< E > error{};
};
// NOLINTEND(readability-redundant-member-init)

// Spec 0031 (3), (4): the sample flown in the dynamics f (the model's, in the transfer's axes) under the law, from t0
// to its end; `epochs` and `entries`: the batch's switch tables, of which the sample's slice is its design's switch.
// The steps are those of dynamics::integrate's flight of the same SteeredFlight (dop853_start, then the event loop
// that ends steps at the contacts where f has them), so the end is flown_transfer's to the bit on the same machine.
template< class F, class L = double >
[[nodiscard]] LUNORBIT_HD SampleEnd< typename F::Error > fly_sample(
    const F& f, const LawView< L >& law, double mu, const SampleFlight& sample,
    std::span< const time_frames::Epoch< time_frames::TimeScale::TDB > > epochs, std::span< const SwitchEntry > entries,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t0, const Dop853Settings& settings ) noexcept
{
    using S = time_frames::TimeScale;
    const SwitchView design{ .epochs = epochs.subspan( sample.first, sample.count ),
                             .entries = entries.subspan( sample.first, sample.count ) };
    const SteeredFlight< F, L > flight{ .f = &f,
                                        .law = law,
                                        .mu = mu,
                                        .thrust = sample.thrust,
                                        .flow = sample.flow,
                                        .mass = sample.mass,
                                        .start = t0,
                                        .design = design,
                                        .model = &sample.model,
                                        .coasting = false };
    SampleEnd< typename F::Error > out{ .x = sample.x0 };
    const auto start = dop853_start( flight, settings, t0, sample.x0, sample.end, 0.0 );
    if ( !start )
    {
        out.error = start.error();
        return out;
    }
    Dop853Workspace< double, 6 > ws{};
    const auto end = dop853_integrate_contacts(
        flight, settings, sample.end, *start, ws, []( const Dop853Segment< double, 6, S::TDB >& /*segment*/ ) {} );
    if ( !end )
    {
        out.error = end.error();
        return out;
    }
    out.x = end->x;
    out.steps = end->accepted;
    out.evaluations = end->evaluations;
    return out;
}

} // namespace lunorbit::dynamics
