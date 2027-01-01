// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Spec 0032 section 9.4: one body's state about another from the ephemerides a model loaded, for a state or a function
// about a centre other than its dynamics'. The chain is resolved once into spec 0007's blocks over each interval the
// files cover, then evaluated at an epoch and an offset: a dual offset carries the body's velocity and acceleration.
// Section 11.3: in a three-body dynamics the bodies are on the model's circles instead.
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/three_body.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/format.hpp"
#include "lunorbit/time_frames/host/spk_chains.hpp"
#include "lunorbit/time_frames/host/spk_kernels.hpp"
#include "lunorbit/time_frames/spk_chain.hpp"
#include "lunorbit/time_frames/time_error.hpp"

namespace lunorbit::dynamics
{

class BodyChain
{
public:
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

    // The chain of `target` about `center` (NAIF ids, named for the errors) in `kernels`, which the pointer's owner
    // keeps alive; an error where the files connect them nowhere.
    [[nodiscard]] static std::expected< BodyChain, std::string > resolve(
        std::shared_ptr< const time_frames::SpkKernels > kernels, std::int32_t target, std::int32_t center,
        std::string target_name, std::string center_name )
    {
        BodyChain out;
        out.kernels_ = std::move( kernels );
        out.target_ = std::move( target_name );
        out.center_ = std::move( center_name );
        const std::span< const time_frames::SpkSegment > table = out.kernels_->segments();
        out.coverage_ = time_frames::pair_coverage( table, target, center );
        if ( out.coverage_.empty() )
        {
            return std::unexpected{ std::format(
                "the universe's ephemerides hold no chain of {} about {}", out.target_, out.center_ ) };
        }
        for ( const auto& [et0, et1] : out.coverage_ )
        {
            auto pair = time_frames::resolve_point_pair( table, target, center, et0, et1, out.blocks_, out.links_ );
            if ( !pair )
            {
                return std::unexpected{ pair.error().message };
            }
            out.pairs_.push_back( *pair );
        }
        return out;
    }

    // Section 11.3: `target`'s state about `center` on a three-body model's circles from their epoch, (1) and (3).
    [[nodiscard]] static BodyChain circular(
        const CircularBodies& circles, const Tdb& epoch, CircularBody target, CircularBody center,
        std::string target_name, std::string center_name )
    {
        BodyChain out;
        out.target_ = std::move( target_name );
        out.center_ = std::move( center_name );
        out.circles_ = Circles{ .bodies = circles, .epoch = epoch, .target = target, .center = center };
        return out;
    }

    // The target's state about the centre at t + dt [km, km/s]; an error outside the files' coverage.
    template< math::Real T >
    [[nodiscard]] std::expected< Vec6< T >, std::string > state( const Tdb& t, const T& dt ) const
    {
        auto s = state_at( t, dt );
        if ( !s )
        {
            return std::unexpected{ std::format(
                "the universe's ephemerides of {} about {} do not reach {} + {} s", target_, center_, t,
                primal( dt ) ) };
        }
        return *s;
    }

    // The same without its message, for the integrator's event search (spec 0032 section 10.6), which must not throw.
    template< math::Real T >
    [[nodiscard]] std::expected< Vec6< T >, time_frames::TimeError > state_at(
        const Tdb& t, const T& dt ) const noexcept
    {
        if ( circles_ )
        {
            const T seconds = T{ ( t - circles_->epoch ).to_seconds() } + dt;
            return Vec6< T >{ circular_state( circles_->bodies, circles_->target, seconds ) -
                              circular_state( circles_->bodies, circles_->center, seconds ) };
        }
        const double et = time_frames::spk_et( t, primal( dt ) );
        for ( std::size_t k = 0; k < coverage_.size(); ++k )
        {
            if ( et < coverage_[k].first || coverage_[k].second < et )
            {
                continue;
            }
            const time_frames::ChainTable table{
                .images = kernels_->images(), .segments = kernels_->segments(), .blocks = blocks_, .links = links_
            };
            const auto s = time_frames::pair_state( table, pairs_[k], t, dt );
            if ( !s )
            {
                break;
            }
            Vec6< T > out;
            for ( int i = 0; i < 6; ++i )
            {
                out[i] = ( *s )[static_cast< std::size_t >( i )];
            }
            return out;
        }
        return std::unexpected{ time_frames::TimeError::OutsideEphemerides };
    }

    // The chain as a tier-K view (spec 0032 section 10.3's rotating axes): the kernels' images and segments, the blocks
    // and links, and a pair per interval the files cover. Spans of buffers: taken where the kernels' model is, they
    // stay valid as it moves, while it and this chain live. On the circles none.
    [[nodiscard]] time_frames::ChainTable table() const noexcept
    {
        if ( !kernels_ )
        {
            return {};
        }
        return time_frames::ChainTable{
            .images = kernels_->images(), .segments = kernels_->segments(), .blocks = blocks_, .links = links_
        };
    }

    [[nodiscard]] std::span< const time_frames::PointPair > pairs() const noexcept { return pairs_; }

private:
    struct Circles
    {
        CircularBodies bodies{};
        Tdb epoch{}; // NOLINT(readability-redundant-member-init): a designated initialiser's member
        CircularBody target{ CircularBody::Secondary };
        CircularBody center{ CircularBody::Barycentre };
    };

    BodyChain() = default;

    std::optional< Circles > circles_; // section 11.3; none: the ephemerides
    std::shared_ptr< const time_frames::SpkKernels > kernels_;
    std::string target_;
    std::string center_;
    std::vector< std::pair< double, double > > coverage_; // ET, sorted; a pair each
    std::vector< time_frames::ChainBlock > blocks_;
    std::vector< time_frames::ChainLink > links_;
    std::vector< time_frames::PointPair > pairs_;
};

} // namespace lunorbit::dynamics
