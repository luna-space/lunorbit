// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// A set of loaded binary PCK files (spec 0034 section 2.1): the files read, their segments in load order (a later
// file's first), the body frames' rotations. Tier H (ADR-0025): owns the images; immutable after loading, so
// concurrent const queries are safe (ADR-0007). Evaluation is the tier-K code in pck.hpp.

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/axes.hpp"
#include "lunorbit/time_frames/daf.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"
#include "lunorbit/time_frames/host/spk_kernels.hpp"
#include "lunorbit/time_frames/pck.hpp"
#include "lunorbit/time_frames/spk.hpp"
#include "lunorbit/time_frames/spk_chain.hpp"

namespace lunorbit::time_frames
{

class PckKernels
{
public:
    // Loads a binary PCK file; later loads take precedence over earlier ones (SPICE's rule).
    std::expected< void, Error > load_file( const std::filesystem::path& path )
    {
        auto bytes = read_kernel_file( path, component );
        if ( !bytes )
        {
            return std::unexpected{ bytes.error() };
        }
        return load_image( std::move( *bytes ), path.string() );
    }

    // Loads a binary PCK from memory.
    std::expected< void, Error > load_image( std::vector< std::byte > bytes, std::string name )
    {
        auto owned = std::make_unique< std::vector< std::byte > >( std::move( bytes ) );
        const auto image = DafImage::open( *owned );
        if ( !image )
        {
            return std::unexpected{ Error{ .component = component,
                                           .message = name + ": " + describe( image.error() ) } };
        }
        const auto count = read_pck_segments( *image, {} );
        if ( !count )
        {
            return std::unexpected{ Error{ .component = component,
                                           .message = name + ": " + describe( count.error() ) } };
        }
        const auto index = static_cast< std::uint16_t >( images_.size() );
        const std::size_t first = table_.size();
        table_.resize( first + *count );
        const auto read = read_pck_segments( *image, std::span{ table_ }.subspan( first ), index );
        if ( !read )
        {
            table_.resize( first );
            return std::unexpected{ Error{ .component = component,
                                           .message = name + ": " + describe( read.error() ) } };
        }
        buffers_.push_back( std::move( owned ) );
        images_.push_back( *image );
        names_.push_back( std::move( name ) );
        return {};
    }

    // The tier-K view (valid while this object lives and loads nothing more).
    [[nodiscard]] PckTable table() const noexcept
    {
        return PckTable{ .images = std::span{ images_ }, .segments = std::span{ table_ } };
    }

    // The angles ( phi, delta, w ) [rad] of the body frame `frame` (its class id) at t_ref + dt.
    template< math::Real T = double >
    std::expected< std::array< T, 3 >, Error > angles(
        std::int32_t frame, const Epoch< TimeScale::TDB >& t_ref, const T& dt = T{ 0.0 } ) const
    {
        const auto a = pck_angles( table(), frame, t_ref, dt );
        if ( !a )
        {
            return std::unexpected{ error( a.error(), frame, t_ref, primal( dt ) ) };
        }
        return *a;
    }

    // (1): the rotation from ICRF to the body frame and its rate at t_ref + dt.
    template< math::Real T = double >
    std::expected< AxesTransform< T >, Error > transform(
        std::int32_t frame, const Epoch< TimeScale::TDB >& t_ref, const T& dt = T{ 0.0 } ) const
    {
        const auto a = pck_transform( table(), frame, t_ref, dt );
        if ( !a )
        {
            return std::unexpected{ error( a.error(), frame, t_ref, primal( dt ) ) };
        }
        return *a;
    }

    // The rotation from ICRF to a frame fixed in a PCK frame (spec 0034 (2)) and its rate at t_ref + dt.
    template< math::Real T = double >
    std::expected< AxesTransform< T >, Error > transform(
        const PckFrame& frame, const Epoch< TimeScale::TDB >& t_ref, const T& dt = T{ 0.0 } ) const
    {
        const auto a = pck_frame_transform( table(), frame, t_ref, dt );
        if ( !a )
        {
            return std::unexpected{ error( a.error(), frame.pck, t_ref, primal( dt ) ) };
        }
        return *a;
    }

    // The body frames' class ids that the files hold, ascending.
    [[nodiscard]] std::vector< std::int32_t > frames() const
    {
        std::vector< std::int32_t > out;
        out.reserve( table_.size() );
        for ( const SpkSegment& s : table_ )
        {
            out.push_back( s.target );
        }
        std::ranges::sort( out );
        const auto [first, last] = std::ranges::unique( out );
        out.erase( first, last );
        return out;
    }

    [[nodiscard]] std::span< const SpkSegment > segments() const noexcept { return table_; }

    [[nodiscard]] std::span< const DafImage > images() const noexcept { return images_; }

    [[nodiscard]] const std::string& name( std::size_t image ) const { return names_[image]; }

private:
    static constexpr const char* component = "time_frames.pck";

    // The error of an evaluation, with the segment's type or frame where it is refused for them.
    [[nodiscard]] Error error( DafError e, std::int32_t frame, const Epoch< TimeScale::TDB >& t_ref, double dt ) const
    {
        std::string what = describe( e );
        const SpkSegment* s = find_pck_segment( table_, frame, spk_et( t_ref, dt ) );
        if ( e == DafError::UnsupportedType && s != nullptr )
        {
            what = "unsupported PCK segment type " + std::to_string( s->type ) + " (type 2 is read)";
        }
        else if ( e == DafError::UnsupportedFrame && s != nullptr )
        {
            what = "unsupported reference frame " + std::to_string( s->frame ) + " (J2000, 1, is read)";
        }
        else if ( e == DafError::NoCoverage )
        {
            what = "no orientation data";
        }
        return Error{ .component = component,
                      .message = what + " for the body frame " + std::to_string( frame ) + " at " +
                                 format_epoch( t_ref ) + " + " + std::to_string( dt ) + " s" };
    }

    std::vector< std::unique_ptr< std::vector< std::byte > > > buffers_; // stable addresses for the views
    std::vector< DafImage > images_;
    std::vector< SpkSegment > table_;
    std::vector< std::string > names_;
};

} // namespace lunorbit::time_frames
