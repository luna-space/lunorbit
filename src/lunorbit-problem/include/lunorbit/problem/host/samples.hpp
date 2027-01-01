// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Spec 0031 increment 2, tier H: a commanded law flown by many samples on the host's threads, each one fly_transfer's
// flight (flown_transfer) of its own start, mass and true spacecraft (its design's switch built from them, as the
// operations simulator's truth flies a week), cut where its own `until` says.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <optional>
#include <span>
#include <thread>
#include <vector>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/host/averaged.hpp"
#include "lunorbit/dynamics/host/equinoctial_means.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/sample_batch.hpp"
#include "lunorbit/dynamics/sample_flight.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/problem/host/transfer.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::problem
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// Spec 0031 (1): a sample's true spacecraft: the thrust's and the exhaust velocity's scales, the pointing error as
// executed [rad, RTN] (the design model's pointing_r, _t, _n in its place).
struct SampleSpacecraft
{
    double thrust{ 1.0 };
    double exhaust{ 1.0 };
    Vec3d pointing{ Vec3d::Zero() };
};

// A sample: its osculating start (the transfer's frame), its mass, its spacecraft, its cut [s from t0; 0: the law's
// end].
struct FlightSample
{
    Vec6d x0{ Vec6d::Zero() };
    double mass{ 0.0 };
    SampleSpacecraft spacecraft{};
    double until{ 0.0 };
};
// NOLINTEND(readability-redundant-member-init)

// The setup as the sample flies it: the model's thrust and exhaust velocity scaled, its pointing error the sample's,
// x0's mass the sample's (the design's switch is built from them: spec 0031 (2)).
[[nodiscard]] TransferSetup sample_setup( const TransferSetup& s, const FlightSample& sample );

// Spec 0031 (1) to (4): every sample's flight of the law of `nodes` over `duration` from t0 in the dynamics f (the
// model's, in the transfer's axes), a sample a task over `threads` (0: the hardware's); each the same as
// flown_transfer( f, sample_setup( s, sample ), nodes, duration, t0, sample.x0, options, fractions, sample.until ).
template< class F >
[[nodiscard]] std::vector< std::expected< FlownTransfer, Error > > fly_samples(
    const F& f, const TransferSetup& s, const std::vector< dynamics::Costates< double > >& nodes, double duration,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t0, std::span< const FlightSample > samples,
    const dynamics::EquinoctialMeanOptions& options = {}, const std::vector< double >& fractions = {},
    unsigned threads = 0 )
{
    std::vector< std::expected< FlownTransfer, Error > > out(
        samples.size(), std::unexpected{ Error{ .component = "problem.samples", .message = "not flown" } } );
    const std::size_t n = samples.size();
    const std::size_t workers = std::min< std::size_t >(
        threads > 0 ? threads : std::max( 1U, std::thread::hardware_concurrency() ), std::max< std::size_t >( n, 1 ) );
    const auto work = [&]( std::size_t w )
    {
        for ( std::size_t k = w; k < n; k += workers )
        {
            const FlightSample& sample = samples[k];
            out[k] = flown_transfer(
                f, sample_setup( s, sample ), nodes, duration, t0, sample.x0, options, fractions, sample.until );
        }
    };
    {
        std::vector< std::jthread > pool;
        for ( std::size_t w = 1; w < workers; ++w )
        {
            pool.emplace_back( work, w );
        }
        work( 0 );
    }
    return out;
}

// Compiled once for the model's dynamics, plain and turned (ADR-0033; src/transfers.cpp).
extern template std::vector< std::expected< FlownTransfer, Error > > fly_samples(
    const dynamics::ModelDynamics< double >&, const TransferSetup&, const std::vector< dynamics::Costates< double > >&,
    double, const time_frames::Epoch< time_frames::TimeScale::TDB >&, std::span< const FlightSample >,
    const dynamics::EquinoctialMeanOptions&, const std::vector< double >&, unsigned );
extern template std::vector< std::expected< FlownTransfer, Error > > fly_samples(
    const dynamics::Rotated< dynamics::ModelDynamics< double > >&, const TransferSetup&,
    const std::vector< dynamics::Costates< double > >&, double,
    const time_frames::Epoch< time_frames::TimeScale::TDB >&, std::span< const FlightSample >,
    const dynamics::EquinoctialMeanOptions&, const std::vector< double >&, unsigned );

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// Spec 0031 increment 3: the samples as a batch for an executor (dynamics::SampleFlights: the host's threads or a
// device), the design's mass at each one's end (flown_transfer's end_mass), and the samples refused before their
// flight (their outcome then their start at t0).
struct SampleBatchOf
{
    dynamics::SampleBatch batch{};
    std::vector< double > masses{};
    std::vector< std::optional< Error > > refused{};
};
// NOLINTEND(readability-redundant-member-init)

// Spec 0031 (1), (2): the law of `nodes` over `duration` from t0 (with `fractions`, spec 0028 (36)) and each sample
// as flown_transfer flies it: its design sample_setup's (its thrust, exhaust velocity and pointing error, its mass),
// that design's switch table from the setup's start mean, its flow the design's, its end its cut (`until` > 0) or the
// law's; the tables built a sample a task over `threads` (0: the hardware's). `model`: the flight's (a design with
// eclipses needs its shadow, spec 0028 (76); the zone about the Sun's line is refused, (87)).
[[nodiscard]] std::expected< SampleBatchOf, Error > sample_batch(
    const dynamics::Model& model, const TransferSetup& s, const std::vector< dynamics::Costates< double > >& nodes,
    double duration, const time_frames::Epoch< time_frames::TimeScale::TDB >& t0,
    std::span< const FlightSample > samples, const std::vector< double >& fractions = {}, unsigned threads = 0 );

} // namespace lunorbit::problem
