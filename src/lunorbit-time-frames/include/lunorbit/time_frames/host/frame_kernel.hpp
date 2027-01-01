// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Frames of a NAIF frame kernel (spec 0034 section 2.2), tier H: a frame's id from its name, and a frame resolved to
// the binary PCK frame it is fixed in, or to ICRF, with the fixed rotations (2) of the TK frames between them composed.
//
// FRAME_<name> gives a frame's id, FRAME_<id>_CLASS its class: 2 a PCK frame (FRAME_<id>_CLASS_ID the class id of its
// binary PCK's segments), 4 a TK frame, fixed relative to TKFRAME_<id>_RELATIVE (a name) by TKFRAME_<id>_SPEC
// 'ANGLES' (TKFRAME_<id>_ANGLES about TKFRAME_<id>_AXES in TKFRAME_<id>_UNITS) or 'MATRIX' (TKFRAME_<id>_MATRIX); the
// TKFRAME_ keys by the frame's name are read too, as SPICE's. J2000 (1) and ECLIPJ2000 (17) are built in.
#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <string>
#include <string_view>

#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/axes.hpp"
#include "lunorbit/time_frames/host/text_kernel.hpp"
#include "lunorbit/time_frames/pck.hpp"

namespace lunorbit::time_frames
{

namespace detail::frame_kernel_impl
{

inline constexpr const char* component = "time_frames.frame_kernel";

// The deepest chain of TK frames followed (a cycle ends there).
inline constexpr int max_depth = 16;

[[nodiscard]] inline std::unexpected< Error > fail( const TextKernel& kernel, std::string message )
{
    return std::unexpected{ Error{ .component = component, .message = std::move( message ), .source = kernel.file } };
}

// A single number, or a single string, of a key.
[[nodiscard]] inline const double* number( const TextKernel& kernel, const std::string& key )
{
    const KernelValue* v = kernel.find( key );
    return v != nullptr && v->numbers.size() == 1 && v->strings.empty() ? v->numbers.data() : nullptr;
}

[[nodiscard]] inline const std::string* text( const TextKernel& kernel, const std::string& key )
{
    const KernelValue* v = kernel.find( key );
    return v != nullptr && v->strings.size() == 1 && v->numbers.empty() ? v->strings.data() : nullptr;
}

[[nodiscard]] inline std::string upper( std::string s )
{
    for ( char& c : s )
    {
        if ( c >= 'a' && c <= 'z' )
        {
            c = static_cast< char >( c - 'a' + 'A' );
        }
    }
    return s;
}

// A TK frame's key by its id, else by its name (SPICE reads both).
[[nodiscard]] inline const KernelValue* tk_key(
    const TextKernel& kernel, std::int32_t id, std::string_view name, std::string_view what )
{
    const KernelValue* v = kernel.find( std::format( "TKFRAME_{}_{}", id, what ) );
    return v != nullptr || name.empty() ? v : kernel.find( std::format( "TKFRAME_{}_{}", name, what ) );
}

// Radians per unit of TKFRAME_<id>_UNITS.
[[nodiscard]] inline double radians_per( std::string_view units )
{
    constexpr double degree = pi / 180.0;
    if ( units == "RADIANS" )
    {
        return 1.0;
    }
    if ( units == "DEGREES" )
    {
        return degree;
    }
    if ( units == "ARCMINUTES" )
    {
        return degree / 60.0;
    }
    if ( units == "ARCSECONDS" )
    {
        return degree / 3600.0;
    }
    if ( units == "HOURANGLE" )
    {
        return 15.0 * degree;
    }
    if ( units == "MINUTEANGLE" )
    {
        return 15.0 * degree / 60.0;
    }
    if ( units == "SECONDANGLE" )
    {
        return 15.0 * degree / 3600.0;
    }
    return 0.0;
}

[[nodiscard]] inline Mat3d axis_rotation( int axis, double a )
{
    if ( axis == 1 )
    {
        return rotation_x( a );
    }
    if ( axis == 2 )
    {
        return rotation_y( a );
    }
    return rotation_z( a );
}

// (2)'s M of a TK frame: from its relative frame to it.
[[nodiscard]] inline std::expected< Mat3d, Error > tk_matrix(
    const TextKernel& kernel, std::int32_t id, const std::string& name )
{
    const KernelValue* spec = tk_key( kernel, id, name, "SPEC" );
    if ( spec == nullptr || spec->strings.size() != 1 )
    {
        return fail( kernel, std::format( "frame {} ({}): TKFRAME_{}_SPEC missing", name, id, id ) );
    }
    const std::string kind = upper( spec->strings[0] );
    if ( kind == "MATRIX" )
    {
        // SPICE's matrix from the TK frame to the relative one, listed column by column: M's rows.
        const KernelValue* m = tk_key( kernel, id, name, "MATRIX" );
        if ( m == nullptr || m->numbers.size() != 9 )
        {
            return fail( kernel, std::format( "frame {} ({}): TKFRAME_{}_MATRIX is not 9 numbers", name, id, id ) );
        }
        Mat3d out;
        for ( int k = 0; k < 9; ++k )
        {
            out( k / 3, k % 3 ) = m->numbers[static_cast< std::size_t >( k )];
        }
        return out;
    }
    if ( kind != "ANGLES" )
    {
        return fail(
            kernel, std::format(
                        "frame {} ({}): TKFRAME_{}_SPEC '{}' is not read ('ANGLES' and 'MATRIX' are)", name, id, id,
                        spec->strings[0] ) );
    }
    const KernelValue* angles = tk_key( kernel, id, name, "ANGLES" );
    const KernelValue* axes = tk_key( kernel, id, name, "AXES" );
    const KernelValue* units = tk_key( kernel, id, name, "UNITS" );
    if ( angles == nullptr || angles->numbers.size() != 3 || axes == nullptr || axes->numbers.size() != 3 )
    {
        return fail(
            kernel, std::format( "frame {} ({}): TKFRAME_{}_ANGLES and _AXES must be 3 numbers each", name, id, id ) );
    }
    const double scale =
        units != nullptr && units->strings.size() == 1 ? radians_per( upper( units->strings[0] ) ) : 0.0;
    if ( scale == 0.0 )
    {
        return fail(
            kernel, std::format( "frame {} ({}): TKFRAME_{}_UNITS missing or not an angle's unit", name, id, id ) );
    }
    // (2): M = ( R_ax1( a1 ) R_ax2( a2 ) R_ax3( a3 ) )^T.
    Mat3d product = Mat3d::Identity();
    for ( std::size_t k = 0; k < 3; ++k )
    {
        const double axis = axes->numbers[k];
        if ( axis != 1.0 && axis != 2.0 && axis != 3.0 )
        {
            return fail( kernel, std::format( "frame {} ({}): TKFRAME_{}_AXES must be 1, 2 or 3", name, id, id ) );
        }
        product = detail::axes_impl::product(
            product, axis_rotation( static_cast< int >( axis ), angles->numbers[k] * scale ) );
    }
    return Mat3d{ product.transpose() };
}

} // namespace detail::frame_kernel_impl

// The id of a frame by its name: FRAME_<name> of the kernel, or J2000's (1) and ECLIPJ2000's (17).
[[nodiscard]] inline std::expected< std::int32_t, Error > frame_id( const TextKernel& kernel, std::string_view name )
{
    using namespace detail::frame_kernel_impl;
    const std::string key = upper( std::string{ name } );
    if ( key == "J2000" )
    {
        return 1;
    }
    if ( key == "ECLIPJ2000" )
    {
        return 17;
    }
    const double* id = number( kernel, "FRAME_" + key );
    if ( id == nullptr )
    {
        return fail( kernel, std::format( "frame '{}' is not defined (FRAME_{} missing)", name, key ) );
    }
    return static_cast< std::int32_t >( *id );
}

// The frame `id` resolved to the binary PCK frame it is fixed in, or to ICRF (`pck` 0), the fixed rotations (2) of the
// TK frames between composed (spec 0034 section 2.2).
[[nodiscard]] inline std::expected< PckFrame, Error > pck_frame( const TextKernel& kernel, std::int32_t id )
{
    using namespace detail::frame_kernel_impl;
    PckFrame out{};
    const std::int32_t first = id;
    for ( int depth = 0; depth < max_depth; ++depth )
    {
        if ( id == 1 )
        {
            return out;
        }
        if ( id == 17 )
        {
            out.fixed = detail::axes_impl::product( out.fixed, ecliptic_j2000().r );
            return out;
        }
        const double* kind = number( kernel, std::format( "FRAME_{}_CLASS", id ) );
        const std::string* named = text( kernel, std::format( "FRAME_{}_NAME", id ) );
        const std::string name = named != nullptr ? *named : std::string{};
        if ( kind == nullptr )
        {
            return fail( kernel, std::format( "frame {}: FRAME_{}_CLASS missing", id, id ) );
        }
        if ( *kind == 2.0 )
        {
            const double* class_id = number( kernel, std::format( "FRAME_{}_CLASS_ID", id ) );
            if ( class_id == nullptr )
            {
                return fail( kernel, std::format( "frame {} ({}): FRAME_{}_CLASS_ID missing", name, id, id ) );
            }
            out.pck = static_cast< std::int32_t >( *class_id );
            return out;
        }
        if ( *kind != 4.0 )
        {
            return fail(
                kernel,
                std::format(
                    "frame {} ({}): class {} is not read (2, a PCK frame, and 4, a TK frame, are)", name, id, *kind ) );
        }
        const auto m = tk_matrix( kernel, id, name );
        if ( !m )
        {
            return std::unexpected{ m.error() };
        }
        out.fixed = detail::axes_impl::product( out.fixed, *m );
        const KernelValue* relative = tk_key( kernel, id, name, "RELATIVE" );
        if ( relative == nullptr || relative->strings.size() != 1 )
        {
            return fail( kernel, std::format( "frame {} ({}): TKFRAME_{}_RELATIVE missing", name, id, id ) );
        }
        const auto next = frame_id( kernel, relative->strings[0] );
        if ( !next )
        {
            return std::unexpected{ next.error() };
        }
        id = *next;
    }
    return fail(
        kernel,
        std::format( "frame {}: more than {} TK frames relative to one another (a cycle?)", first, max_depth ) );
}

[[nodiscard]] inline std::expected< PckFrame, Error > pck_frame( const TextKernel& kernel, std::string_view name )
{
    const auto id = frame_id( kernel, name );
    if ( !id )
    {
        return std::unexpected{ id.error() };
    }
    return pck_frame( kernel, *id );
}

} // namespace lunorbit::time_frames
