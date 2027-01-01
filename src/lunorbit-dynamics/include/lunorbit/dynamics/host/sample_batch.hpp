// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Spec 0031 increment 3, tier H: the samples of one commanded law as plain data (SampleBatch; made by
// lunorbit::problem::sample_batch from a transfer's setup) and their flights on an executor (SampleFlights): the host's
// threads here, a CUDA device in lunorbit-gpu (lunorbit::gpu::DeviceSamples). Both fly each sample by fly_sample.
#include <algorithm>
#include <cstddef>
#include <expected>
#include <format>
#include <span>
#include <thread>
#include <vector>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/model.hpp"
#include "lunorbit/dynamics/sample_flight.hpp"
#include "lunorbit/dynamics/steered_flight.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// Spec 0031 (1), (2): the samples of one commanded law, ready to fly: the law's nodes in time (its costates and its
// fractions, shared), mu of the elements the law reads, the flights' start t0, the samples, and their switch tables
// one after another (each sample's slice by its `first` and `count`).
struct SampleBatch
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

    std::vector< Tdb > law_epochs{};
    std::vector< Costates< double > > law_values{};
    std::vector< double > law_fractions{};
    double mu{ 0.0 };
    Tdb t0{};
    std::vector< SampleFlight > flights{};
    std::vector< Tdb > switch_epochs{};
    std::vector< SwitchEntry > switch_entries{};

    [[nodiscard]] LawView< double > law() const noexcept
    {
        return LawView< double >{ .epochs = law_epochs, .values = law_values, .fractions = law_fractions };
    }
};
// NOLINTEND(readability-redundant-member-init)

// A sample's end in a model's dynamics (its error a ModelError's where the model failed).
using SampleOutcome = SampleEnd< ModelError >;

// Whether a batch is whole: a law of two nodes or more, its fractions none, one or one a node, the tables as long as
// each other and every sample's slice inside them, every end at or after t0.
[[nodiscard]] inline std::expected< void, Error > check_batch( const SampleBatch& batch )
{
    const auto refused = [&]( const char* what )
    { return std::unexpected{ Error{ .component = "dynamics.samples", .message = what } }; };
    if ( batch.law_epochs.size() < 2 || batch.law_values.size() != batch.law_epochs.size() ||
         ( batch.law_fractions.size() > 1 && batch.law_fractions.size() != batch.law_epochs.size() ) )
    {
        return refused( "a law of two nodes or more, its fractions none, one or one a node" );
    }
    if ( batch.switch_epochs.size() != batch.switch_entries.size() )
    {
        return refused( "as many switch epochs as entries" );
    }
    for ( const SampleFlight& s : batch.flights )
    {
        if ( std::size_t{ s.first } + s.count > batch.switch_entries.size() )
        {
            return refused( "a sample's switch table inside the batch's tables" );
        }
        if ( s.end < batch.t0 )
        {
            return refused( "a sample's end before the batch's t0" );
        }
    }
    return {};
}

// A batch's flights on an executor: every sample in the model's nominal dynamics turned by q (its rows the transfer's
// axes in the model's frame, as Rotated), DOP853 with `settings`, each one's end in `out` (the batch's size). A sample
// that fails has its error in its outcome; the call fails only where the batch or the executor does. Not thread-safe:
// one call at a time.
class SampleFlights
{
public:
    SampleFlights() = default;
    virtual ~SampleFlights() = default;

    [[nodiscard]] virtual const Model& model() const noexcept = 0;
    [[nodiscard]] virtual std::expected< void, Error > fly(
        const SampleBatch& batch, const Mat3d& q, const Dop853Settings& settings, std::span< SampleOutcome > out ) = 0;

protected:
    SampleFlights( const SampleFlights& ) = default;
    SampleFlights& operator=( const SampleFlights& ) = default;
    SampleFlights( SampleFlights&& ) = default;
    SampleFlights& operator=( SampleFlights&& ) = default;
};

// The host's threads: a sample a task over `threads` (0: the hardware's); the same ends whatever the threads.
class HostSampleFlights final : public SampleFlights
{
public:
    explicit HostSampleFlights( const Model& model, unsigned threads = 0 ) noexcept
        : model_{ &model }
        , threads_{ threads }
    {
    }

    [[nodiscard]] const Model& model() const noexcept override { return *model_; }

    [[nodiscard]] std::expected< void, Error > fly(
        const SampleBatch& batch, const Mat3d& q, const Dop853Settings& settings,
        std::span< SampleOutcome > out ) override
    {
        if ( out.size() != batch.flights.size() )
        {
            return std::unexpected{ Error{
                .component = "dynamics.samples",
                .message = std::format( "{} samples and room for {} ends", batch.flights.size(), out.size() ) } };
        }
        if ( const auto whole = check_batch( batch ); !whole )
        {
            return whole;
        }
        const auto f = model_->dynamics();
        const Rotated< ModelDynamics< double > > turned{ .f = &f, .q = q };
        const LawView< double > law = batch.law();
        const std::size_t n = batch.flights.size();
        const std::size_t workers = std::min< std::size_t >(
            threads_ > 0 ? threads_ : std::max( 1U, std::thread::hardware_concurrency() ),
            std::max< std::size_t >( n, 1 ) );
        const auto work = [&]( std::size_t w )
        {
            for ( std::size_t k = w; k < n; k += workers )
            {
                out[k] = fly_sample(
                    turned, law, batch.mu, batch.flights[k], batch.switch_epochs, batch.switch_entries, batch.t0,
                    settings );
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
        return {};
    }

private:
    const Model* model_;
    unsigned threads_;
};

} // namespace lunorbit::dynamics
