// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Python's lunorbit.universe, lunorbit.trajectory and the native part of lunorbit.problem (spec 0032 increments 3.8 and
// 4.8, spec 0042 sections 4.2, 4.3 and 4.5): the universe's, the trajectory's and the problem's classes generated from
// their field tables (the same fields, documentation and defaults as the documents), their files, the arcs' plan, the
// flight with what it answers and its partials (spec 0032 sections 5 and 6), propagate, the scenario and the solve
// (section 7). References are names (str), choices their names (str); an adjustable value is an Adjustable, or a
// number where it is fixed.
#include "lunorbit/problem/host/scenario.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <filesystem>
#include <format>
#include <functional>
#include <memory>
#include <mutex>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <thread>
#include <tuple>
#include <utility>
#include <variant>
#include <vector>

#include <Eigen/Core>
#include <nanobind/eigen/dense.h>
#include <nanobind/make_iterator.h>
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/bind_vector.h>
#include <nanobind/stl/filesystem.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/variant.h>
#include <nanobind/stl/vector.h>

#include "lunorbit/dynamics/drag.hpp"
#include "lunorbit/dynamics/host/arc_plan.hpp"
#include "lunorbit/dynamics/host/state_jacobians.hpp"
#include "lunorbit/dynamics/host/trajectory_config.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/trajectory_variables.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/estimation/host/geocentric.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/names.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/problem/host/crossings.hpp"
#include "lunorbit/problem/host/flight_partials.hpp"
#include "lunorbit/problem/host/problem_config.hpp"
#include "lunorbit/problem/host/problem_rows.hpp"
#include "lunorbit/problem/host/scenario_problem.hpp"
#include "lunorbit/problem/host/scenario_solve.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/epoch.hpp"

#ifdef LUNORBIT_PYTHON_CUDA
#include "lunorbit/gpu/host/device.hpp"
#endif

#include "common.hpp"
#include "described.hpp"
#include "intervals.hpp"
#include "orbit_states.hpp"
#include "universe.hpp"
#include "universe_model.hpp"

// Lists of the universe's and the trajectory's entries as Python sequence classes, so that u.bodies.append( ... ) and
// t.timeline[0].end = ... change the description.
NB_MAKE_OPAQUE( std::vector< lunorbit::dynamics::UniverseBody > )
NB_MAKE_OPAQUE( std::vector< lunorbit::dynamics::UniverseThruster > )
NB_MAKE_OPAQUE( std::vector< lunorbit::dynamics::UniverseSpacecraft > )
NB_MAKE_OPAQUE( std::vector< lunorbit::dynamics::UniverseDynamics > )
NB_MAKE_OPAQUE( std::vector< lunorbit::dynamics::UniverseAxes > )
NB_MAKE_OPAQUE( std::vector< lunorbit::dynamics::UniverseStation > )
NB_MAKE_OPAQUE( std::vector< lunorbit::dynamics::TimelineEntry > )
NB_MAKE_OPAQUE( std::vector< lunorbit::problem::ConstraintDescription > )
NB_MAKE_OPAQUE( std::vector< lunorbit::problem::MatchingDescription > )

namespace nanobind::detail
{

// A reference (spec 0032 increment 1.7) is its name.
template< class T >
struct type_caster< lunorbit::config::Ref< T > >
{
    NB_TYPE_CASTER( lunorbit::config::Ref< T >, const_name( "str" ) )

    bool from_python( handle src, uint8_t /*flags*/, cleanup_list* /*cleanup*/ ) noexcept
    {
        Py_ssize_t size = 0;
        const char* text = PyUnicode_AsUTF8AndSize( src.ptr(), &size );
        if ( text == nullptr )
        {
            PyErr_Clear();
            return false;
        }
        value.name.assign( text, static_cast< std::size_t >( size ) );
        return true;
    }

    static handle from_cpp(
        const lunorbit::config::Ref< T >& r, rv_policy /*policy*/, cleanup_list* /*cleanup*/ ) noexcept
    {
        return PyUnicode_FromStringAndSize( r.name.data(), static_cast< Py_ssize_t >( r.name.size() ) );
    }
};

template<>
struct type_caster< lunorbit::dynamics::ThrustFrame > : ChoiceCaster< lunorbit::dynamics::ThrustFrame >
{
};
template<>
struct type_caster< lunorbit::dynamics::ArcEclipses > : ChoiceCaster< lunorbit::dynamics::ArcEclipses >
{
};
template<>
struct type_caster< lunorbit::dynamics::ArcEventKind > : ChoiceCaster< lunorbit::dynamics::ArcEventKind >
{
};
template<>
struct type_caster< lunorbit::dynamics::Crossing > : ChoiceCaster< lunorbit::dynamics::Crossing >
{
};
template<>
struct type_caster< lunorbit::dynamics::AxesType > : ChoiceCaster< lunorbit::dynamics::AxesType >
{
};
template<>
struct type_caster< lunorbit::dynamics::AsymptoteDirection > : ChoiceCaster< lunorbit::dynamics::AsymptoteDirection >
{
};
template<>
struct type_caster< lunorbit::dynamics::EntryType > : ChoiceCaster< lunorbit::dynamics::EntryType >
{
};
template<>
struct type_caster< lunorbit::problem::PointFunction > : ChoiceCaster< lunorbit::problem::PointFunction >
{
};
template<>
struct type_caster< lunorbit::problem::ArcEnd > : ChoiceCaster< lunorbit::problem::ArcEnd >
{
};
template<>
struct type_caster< lunorbit::problem::Goal > : ChoiceCaster< lunorbit::problem::Goal >
{
};
template<>
struct type_caster< lunorbit::problem::MatchElements > : ChoiceCaster< lunorbit::problem::MatchElements >
{
};
template<>
struct type_caster< lunorbit::problem::QuasiNewton > : ChoiceCaster< lunorbit::problem::QuasiNewton >
{
};

} // namespace nanobind::detail

namespace lunorbit_python
{
// The file's own names in a namespace of their own (a unity build's, LUNORBIT_UNITY_BUILD); the module's entry forwards
// to them below.
namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;
namespace pr = lunorbit::problem;

// Every error of a document or a check, one a line.
[[noreturn]] void raise_all( const std::vector< lunorbit::Error >& errors )
{
    std::string text;
    for ( const lunorbit::Error& e : errors )
    {
        text += std::format( "{}{}", text.empty() ? "" : "\n", e );
    }
    throw ErrorException{ text };
}

template< class T >
T unwrap_all( std::expected< T, std::vector< lunorbit::Error > > r )
{
    if ( !r )
    {
        raise_all( r.error() );
    }
    return std::move( *r );
}

[[nodiscard]] std::string direction_name( dyn::ArcDirection d )
{
    return d == dyn::ArcDirection::Forward ? "forward" : "backward";
}

// An adjustable value's repr: Adjustable(7000.0, free=True, min=..., ...).
template< class V, class F >
[[nodiscard]] std::string adjustable_repr( const cfg::Adjustable< V >& a, std::string_view name, const F& text )
{
    std::string out = std::format( "{}({}", name, text( a.value ) );
    if ( a.free )
    {
        out += ", free=True";
    }
    if ( a.min )
    {
        out += std::format( ", min={}", text( *a.min ) );
    }
    if ( a.max )
    {
        out += std::format( ", max={}", text( *a.max ) );
    }
    if ( a.scale )
    {
        out += std::format( ", scale={}", *a.scale );
    }
    return out + ")";
}

// An adjustable value copied and pickled by its five members (described.hpp's bind_copies, without a table).
template< class T >
void bind_adjustable_copies( nb::class_< cfg::Adjustable< T > >& c )
{
    using A = cfg::Adjustable< T >;
    // Its value, whether it is free, min, max, its scale.
    using State = std::tuple< T, bool, std::optional< T >, std::optional< T >, std::optional< double > >;
    c.def( "copy", []( const A& a ) { return A{ a }; } )
        .def( "__copy__", []( const A& a ) { return A{ a }; } )
        .def(
            "__deepcopy__", []( const A& a, const nb::handle& /*memo*/ ) { return A{ a }; }, "memo"_a )
        .def( "__getstate__", []( const A& a ) { return State{ a.value, a.free, a.min, a.max, a.scale }; } )
        .def(
            "__setstate__",
            []( A& self, const State& state )
            {
                const auto& [value, free, min, max, scale] = state;
                new ( &self ) A{ .value = value, .free = free, .min = min, .max = max, .scale = scale };
            } );
}

void bind_adjustable( nb::module_& m )
{
    using A = cfg::Adjustable<>;
    nb::class_< A > adjustable(
        m, "Adjustable",
        "A value an optimisation may change, in the field's internal unit (km, s, kg, rad, kN): its value, whether it "
        "is free, its bounds (None: unbounded) and its scale (None: the field's). A number where an Adjustable is "
        "expected is a fixed value." );
    adjustable
        .def(
            "__init__",
            []( A* self, double value, bool free, std::optional< double > min, std::optional< double > max,
                std::optional< double > scale )
            { new ( self ) A{ .value = value, .free = free, .min = min, .max = max, .scale = scale }; },
            "value"_a, "free"_a = false, "min"_a = nb::none(), "max"_a = nb::none(), "scale"_a = nb::none() )
        .def( nb::init_implicit< double >() )
        .def_rw( "value", &A::value )
        .def_rw( "free", &A::free )
        .def_rw( "min", &A::min )
        .def_rw( "max", &A::max )
        .def_rw( "scale", &A::scale )
        .def( "__float__", []( const A& a ) { return a.value; } )
        .def( "__eq__", []( const A& a, const A& b ) { return cfg::same( a, b ); } )
        .def(
            "__repr__", []( const A& a )
            { return adjustable_repr( a, "Adjustable", []( double v ) { return std::format( "{}", v ); } ); } );
    bind_adjustable_copies( adjustable );

    using E = cfg::Adjustable< Tdb >;
    nb::class_< E > adjustable_epoch(
        m, "AdjustableEpoch",
        "An epoch an optimisation may change: its value, whether it is free, its bounds (epochs; None: unbounded) and "
        "its scale [s]. An Epoch where an AdjustableEpoch is expected is a fixed one." );
    adjustable_epoch
        .def(
            "__init__",
            []( E* self, const Tdb& value, bool free, std::optional< Tdb > min, std::optional< Tdb > max,
                std::optional< double > scale )
            { new ( self ) E{ .value = value, .free = free, .min = min, .max = max, .scale = scale }; },
            "value"_a, "free"_a = false, "min"_a = nb::none(), "max"_a = nb::none(), "scale"_a = nb::none() )
        .def( nb::init_implicit< Tdb >() )
        .def_rw( "value", &E::value )
        .def_rw( "free", &E::free )
        .def_rw( "min", &E::min )
        .def_rw( "max", &E::max )
        .def_rw( "scale", &E::scale )
        .def( "__eq__", []( const E& a, const E& b ) { return cfg::same( a, b ); } )
        .def(
            "__repr__",
            []( const E& a )
            {
                return adjustable_repr(
                    a, "AdjustableEpoch",
                    []( const Tdb& t ) { return nb::cast< std::string >( nb::repr( nb::cast( t ) ) ); } );
            } );
    bind_adjustable_copies( adjustable_epoch );

    m.def( "fixed", []( double v ) { return cfg::fixed( v ); }, "value"_a, "A fixed value." );
    m.def(
        "free", []( double v, std::optional< double > min, std::optional< double > max, std::optional< double > scale )
        { return A{ .value = v, .free = true, .min = min, .max = max, .scale = scale }; }, "value"_a,
        "min"_a = nb::none(), "max"_a = nb::none(), "scale"_a = nb::none(),
        "A free value (its first guess), with its bounds and scale where given." );
}

// A line that does not read: its text, where and why.
[[noreturn]] void raise_line( std::string_view what, std::string_view text, const cfg::LineError& e )
{
    raise(
        lunorbit::Error{ .component = "python.scenario",
                         .message = std::format( "{} '{}': at {}: {}", what, text, e.offset + 1, e.message ) } );
}

template< class T >
[[nodiscard]] T from_line( std::string_view what, std::string_view text )
{
    auto v = cfg::Line< T >::read( text, cfg::Unit{} );
    if ( !v )
    {
        raise_line( what, text, v.error() );
    }
    return std::move( *v );
}

template< class T >
[[nodiscard]] std::optional< std::string > line_of( const T& v )
{
    return cfg::Line< T >::write( v, cfg::Unit{} );
}

// ---- the universe (spec 0042 section 4.2) --------------------------------------------------------------------------

using TdbEpoch = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;
// Many epochs: a sequence of them, or a grid read as its start and its seconds (epoch.hpp).
using TdbEpochs = EpochList< lunorbit::time_frames::TimeScale::TDB >;

// Arrays in C order (spec 0042 convention 3): a row an epoch, a matrix by rows.
using StateRows = Eigen::Matrix< double, Eigen::Dynamic, 6, Eigen::RowMajor >;
using Rotation = Eigen::Matrix< double, 3, 3, Eigen::RowMajor >;
using Transform = Eigen::Matrix< double, 6, 6, Eigen::RowMajor >;
template< Eigen::Index N >
using Stack = nb::ndarray< nb::numpy, double, nb::shape< -1, N, N > >;

// The transforms' upper left N x N blocks, one after another: n x 6 x 6 the transforms, n x 3 x 3 their rotations.
template< Eigen::Index N >
[[nodiscard]] Stack< N > stacked( const std::vector< lunorbit::Mat6d >& transforms )
{
    constexpr auto side = static_cast< std::size_t >( N );
    const std::size_t n = transforms.size();
    auto values = std::make_unique< double[] >( n * side * side ); // NOLINT(*-avoid-c-arrays): the array's buffer
    std::size_t at = 0;
    for ( const lunorbit::Mat6d& t : transforms )
    {
        for ( Eigen::Index i = 0; i < N; ++i )
        {
            for ( Eigen::Index j = 0; j < N; ++j )
            {
                values[at++] = t( i, j );
            }
        }
    }
    // The array owns the buffer through a capsule.
    double* data = values.release();
    const nb::capsule owner{ data, []( void* held ) noexcept { delete[] static_cast< double* >( held ); } }; // NOLINT
    return Stack< N >{ data, { n, side, side }, owner };
}

// What a universe prints as (spec 0042 section 4.9 (8)): its name and the names of what it holds; its whole document is
// write()'s.
[[nodiscard]] std::string universe_repr( const dyn::UniverseDescription& u )
{
    std::string held;
    const auto names = [&held]( std::string_view what, const auto& entries )
    {
        std::string list;
        for ( const auto& e : entries )
        {
            list += ( list.empty() ? "" : ", " ) + e.name;
        }
        if ( !list.empty() )
        {
            held += std::format( "{}{} {}", held.empty() ? "" : "; ", what, list );
        }
    };
    names( "bodies", u.bodies );
    names( "axes", u.axes );
    names( "stations", u.stations );
    names( "spacecraft", u.spacecraft );
    names( "dynamics", u.dynamics );
    return std::format( "Universe('{}'{}{})", u.name, held.empty() ? "" : ": ", held );
}

// The body-fixed axes a position is given in: the ones named, or the only ones the universe has.
[[nodiscard]] const dyn::UniverseAxes& body_fixed_axes(
    const dyn::UniverseDescription& u, const std::optional< std::string >& named )
{
    const auto fixed = [&named]( const dyn::UniverseAxes& a )
    { return a.type == dyn::AxesType::BodyFixed && ( !named || a.name == *named ); };
    const auto found = std::ranges::find_if( u.axes, fixed );
    if ( found == u.axes.end() )
    {
        throw nb::value_error(
            ( named ? std::format( "the universe has no body-fixed axes '{}'", *named )
                    : std::string{ "the universe has no body-fixed axes, which a station's position is given in" } )
                .c_str() );
    }
    if ( !named && std::find_if( std::next( found ), u.axes.end(), fixed ) != u.axes.end() )
    {
        throw nb::value_error( "the universe has several body-fixed axes: name the position's, axes=" );
    }
    return *found;
}

// The station at a position along a body's axes: geodetic on the body's own shape, which its place is computed from
// again, so that the position is the one given whatever the shape.
[[nodiscard]] dyn::UniverseStation station_at(
    const dyn::UniverseDescription& u, const std::string& name, const lunorbit::Vec3d& position,
    const std::optional< std::string >& axes, double mask )
{
    const dyn::UniverseAxes& fixed = body_fixed_axes( u, axes );
    const auto body = std::ranges::find( u.bodies, fixed.body.name, &dyn::UniverseBody::name );
    const std::optional< dyn::ShapeDescription > shape = body == u.bodies.end() ? std::nullopt : body->shape;
    if ( !shape )
    {
        throw nb::value_error(
            std::format(
                "'{}' has no shape to place a station on: give the body its shape, or its radii by a constants' kernel",
                fixed.body.name )
                .c_str() );
    }
    const double radius = position.norm();
    const double size = shape->equatorial_radius;
    if ( std::isnan( radius ) || radius <= 0.5 * size || radius >= 2.0 * size )
    {
        throw nb::value_error(
            std::format(
                "the position of '{}' is {:.6g} km from {}'s centre: coordinates in km?", name, radius,
                fixed.body.name )
                .c_str() );
    }
    const dyn::GeodeticPoint< double > g = dyn::geodetic_point< double >(
        { position[0], position[1], position[2] }, { .equatorial_radius = size, .flattening = shape->flattening } );
    return { .name = name,
             .body = fixed.body,
             .axes = { .name = fixed.name },
             .latitude = std::atan2( g.sin_latitude, g.cos_latitude ),
             .longitude = std::atan2( position[1], position[0] ),
             .height = g.height,
             .mask = mask,
             .horizon = {} };
}

// The universe's classes and the stations' functions' neighbours in lunorbit.universe.
void bind_universe( nb::module_& m )
{
    bind_described< dyn::ConstantSources >( m, "ConstantSources" );
    bind_described< dyn::UniverseBody >( m, "Body" );
    bind_described< dyn::UniverseThruster >( m, "Thruster" );
    auto thruster_list =
        nb::bind_vector< std::vector< dyn::UniverseThruster >, nb::rv_policy::reference_internal >( m, "ThrusterList" );
    bind_described< dyn::UniverseSpacecraft >( m, "Spacecraft" );
    bind_described< dyn::UniverseDynamics >( m, "Dynamics" );
    auto body_list =
        nb::bind_vector< std::vector< dyn::UniverseBody >, nb::rv_policy::reference_internal >( m, "BodyList" );
    auto spacecraft_list = nb::bind_vector< std::vector< dyn::UniverseSpacecraft >, nb::rv_policy::reference_internal >(
        m, "SpacecraftList" );
    auto dynamics_list =
        nb::bind_vector< std::vector< dyn::UniverseDynamics >, nb::rv_policy::reference_internal >( m, "DynamicsList" );
    bind_described< dyn::UniverseAxes >( m, "Axes" );
    auto axes_list =
        nb::bind_vector< std::vector< dyn::UniverseAxes >, nb::rv_policy::reference_internal >( m, "AxesList" );
    bind_described< dyn::HorizonPointDescription >( m, "HorizonPoint" );
    bind_described< dyn::UniverseStation >( m, "Station" );
    auto station_list =
        nb::bind_vector< std::vector< dyn::UniverseStation >, nb::rv_policy::reference_internal >( m, "StationList" );
    bind_names( thruster_list, "thruster" );
    bind_names( body_list, "body" );
    bind_names( spacecraft_list, "spacecraft" );
    bind_names( dynamics_list, "dynamics" );
    bind_names( axes_list, "axes" );
    bind_names( station_list, "station" );

    // What a universe's object keeps (universe.hpp): no public name, a script never holds one (spec 0042 section 4.5).
    [[maybe_unused]] const nb::class_< dyn::FlightModels > kept(
        m, "_Kept",
        "What a universe's files are read into and the models built from them, kept by the universe's object between "
        "calls and shared with the universes made from it. Threads may share it." );

    // The universe's object keeps its models in its dictionary (universe.hpp), which is why it has one; no other
    // attribute is taken, so that a field's name misspelt is refused as on every described class.
    auto universe = bind_described< dyn::UniverseDescription >( m, "Universe", nb::dynamic_attr() );
    // Its copy shares what it keeps (the described classes' own copy would not).
    nb::delattr( universe, "__repr__" );
    universe.def( "__repr__", &universe_repr );
    const auto shared_copy = []( const UniverseArg& u ) { return UniverseOut{ .description = *u, .kept = u.kept }; };
    nb::delattr( universe, "copy" );
    nb::delattr( universe, "__copy__" );
    nb::delattr( universe, "__deepcopy__" );
    universe.def(
        "copy", shared_copy,
        "A copy, which shares what this one keeps of its files and models (told apart by what they are built from)." );
    universe.def( "__copy__", shared_copy );
    universe.def(
        "__deepcopy__", []( const UniverseArg& u, const nb::handle& /*memo*/ )
        { return UniverseOut{ .description = *u, .kept = u.kept }; }, "memo"_a );
    universe.def(
        "__setattr__",
        []( nb::handle self, nb::handle name, nb::handle value )
        {
            std::vector< std::string > fields;
            cfg::for_each_field< dyn::UniverseDescription >( [&fields]( const auto& f )
                                                             { fields.emplace_back( f.key ); } );
            const auto given = nb::cast< std::string >( nb::str( name ) );
            if ( std::ranges::find( fields, given ) == fields.end() )
            {
                throw nb::attribute_error(
                    std::format( "Universe has no field '{}'{}", given, cfg::did_you_mean( given, fields ) ).c_str() );
            }
            if ( PyObject_GenericSetAttr( self.ptr(), name.ptr(), value.ptr() ) != 0 )
            {
                throw nb::python_error();
            }
        },
        "name"_a, "value"_a.none() );

    universe
        .def_static(
            "load",
            []( const std::filesystem::path& path )
            {
                const nb::gil_scoped_release release;
                return unwrap_all( dyn::load_universe( path ) );
            },
            "path"_a,
            "A universe file read and resolved (see resolved), its relative paths taken against its directory and made "
            "absolute there, so that it serves from anywhere. Every error collected (lunorbit.Error, one a line)." )
        .def_static(
            "read", []( std::string_view text, std::string_view file )
            { return unwrap_all( dyn::read_universe( text, file ) ); }, "text"_a, nb::kw_only(), "file"_a = "",
            "A universe from YAML text, as written: not resolved (see resolved). Every error collected "
            "(lunorbit.Error, one a line); `file` names the text in them." )
        .def(
            "resolved",
            []( const UniverseArg& u, const std::optional< std::filesystem::path >& directory )
            {
                const nb::gil_scoped_release release;
                dyn::UniverseDescription out =
                    unwrap_all( dyn::resolve_universe( *u, directory.value_or( std::filesystem::path{} ) ) );
                if ( directory )
                {
                    dyn::absolute_paths( out, *directory );
                }
                return UniverseOut{ .description = std::move( out ), .kept = u.kept };
            },
            "directory"_a = nb::none(),
            "A copy with every body's NAIF id, and gm and radius from the NAIF text kernels where the body gives "
            "none; every dynamics' bodies and every named axes checked. With `directory`, relative paths are taken "
            "against it and made absolute there, as load does with the file's; without, they stay as written. A "
            "universe built or changed by hand is resolved before it is evaluated or flown." )
        .def(
            "write", []( const dyn::UniverseDescription& u ) { return dyn::write_universe( u ); },
            "Its document: block-style YAML that read reads back to the same universe." )
        .def(
            "save", []( const dyn::UniverseDescription& u, const std::filesystem::path& path )
            { save_document( dyn::write_universe( u ), path, "python.universe" ); }, "path"_a,
            "Its document written to a file (see write)." )
        .def_static( "schema", &dyn::universe_schema, "The JSON Schema of universe documents." );

    // The dynamics that named axes are read through: the one given, else the universe's first.
    const auto through = []( const dyn::UniverseDescription& u, const std::optional< std::string >& dynamics )
    { return dynamics.value_or( u.dynamics.empty() ? std::string{} : u.dynamics.front().name ); };
    const char* state_doc =
        "The state of `point` about `center` at an epoch, [x, y, z, vx, vy, vz] in km and km/s along `axes`: each of "
        "the two a body or a station of the universe by its name, the axes icrf (the default) or one of the "
        "universe's. In axes that turn, the velocity is the one relative to them. Geometric: no light time. A list or "
        "a grid of epochs gives a row an epoch, the files read once. Named axes are read through `dynamics` (the "
        "universe's first by default). The universe resolved (load, resolved).";
    universe
        .def(
            "state",
            [through](
                const UniverseArg& u, std::string_view point, const TdbEpoch& epoch, std::string_view center,
                std::string_view axes, const std::optional< std::string >& dynamics )
            {
                const nb::gil_scoped_release release;
                return unwrap(
                           dyn::point_states(
                               *u, point, center, axes, through( *u, dynamics ), { &epoch, 1 }, u.kept ) )
                    .front();
            },
            "point"_a, "epoch"_a, nb::kw_only(), "center"_a, "axes"_a = "icrf", "dynamics"_a = nb::none(), state_doc )
        .def(
            "state",
            [through](
                const UniverseArg& u, std::string_view point, const TdbEpochs& epochs, std::string_view center,
                std::string_view axes, const std::optional< std::string >& dynamics )
            {
                const nb::gil_scoped_release release;
                const std::vector< lunorbit::Vec6d > states = unwrap(
                    dyn::point_states( *u, point, center, axes, through( *u, dynamics ), epochs.epochs, u.kept ) );
                StateRows out( static_cast< Eigen::Index >( states.size() ), 6 );
                for ( std::size_t k = 0; k < states.size(); ++k )
                {
                    out.row( static_cast< Eigen::Index >( k ) ) = states[k].transpose();
                }
                return out;
            },
            "point"_a, "epoch"_a, nb::kw_only(), "center"_a, "axes"_a = "icrf", "dynamics"_a = nb::none() );

    universe.def(
        "station_at", &station_at, "name"_a, "position"_a, nb::kw_only(), "axes"_a = nb::none(), "mask"_a = 0.0,
        "The station at `position`, [x, y, z] in km along a body's body-fixed `axes` (the universe's only ones where "
        "none are named), as the station solutions give them in ITRF: its latitude, longitude and height on that "
        "body's own shape, to be added with `stations.append`. `mask` [rad], the lowest elevation it tracks at. The "
        "universe resolved (load, resolved)." );

    const auto transforms = [through](
                                const UniverseArg& u, std::string_view source, std::string_view target,
                                std::span< const TdbEpoch > epochs, const std::optional< std::string >& dynamics )
    {
        const nb::gil_scoped_release release;
        return unwrap( dyn::axes_between( *u, source, target, through( *u, dynamics ), epochs, u.kept ) );
    };
    universe
        .def(
            "rotation",
            [transforms](
                const UniverseArg& u, std::string_view source, std::string_view target, const TdbEpoch& epoch,
                const std::optional< std::string >& dynamics )
            {
                return Rotation{
                    transforms( u, source, target, std::span{ &epoch, 1 }, dynamics ).front().topLeftCorner< 3, 3 >()
                };
            },
            "source"_a, "target"_a, "epoch"_a, nb::kw_only(), "dynamics"_a = nb::none(),
            "The 3 x 3 matrix R that takes a vector's components along the axes `source` into the axes `target` at an "
            "epoch, v_target = R v_source; a list or a grid of epochs gives n x 3 x 3. Each icrf or one of the "
            "universe's axes, read through `dynamics` (the universe's first by default)." )
        .def(
            "rotation",
            [transforms](
                const UniverseArg& u, std::string_view source, std::string_view target, const TdbEpochs& epochs,
                const std::optional< std::string >& dynamics )
            { return stacked< 3 >( transforms( u, source, target, epochs.epochs, dynamics ) ); },
            "source"_a, "target"_a, "epoch"_a, nb::kw_only(), "dynamics"_a = nb::none() )
        .def(
            "transform",
            [transforms](
                const UniverseArg& u, std::string_view source, std::string_view target, const TdbEpoch& epoch,
                const std::optional< std::string >& dynamics )
            { return Transform{ transforms( u, source, target, std::span{ &epoch, 1 }, dynamics ).front() }; },
            "source"_a, "target"_a, "epoch"_a, nb::kw_only(), "dynamics"_a = nb::none(),
            "The 6 x 6 matrix [[R, 0], [R_dot, R]] that takes a state [km, km/s] along the axes `source` into the "
            "axes `target` at an epoch, the velocity relative to each (SPICE's sxform), R as rotation's; a list or a "
            "grid of epochs gives n x 6 x 6." )
        .def(
            "transform",
            [transforms](
                const UniverseArg& u, std::string_view source, std::string_view target, const TdbEpochs& epochs,
                const std::optional< std::string >& dynamics )
            { return stacked< 6 >( transforms( u, source, target, epochs.epochs, dynamics ) ); },
            "source"_a, "target"_a, "epoch"_a, nb::kw_only(), "dynamics"_a = nb::none() );

    universe.def(
        "model_description",
        []( const dyn::UniverseDescription& u, std::string_view dynamics,
            const std::optional< std::string >& spacecraft, double mass )
        {
            return unwrap(
                dyn::model_description(
                    u, dynamics, spacecraft ? std::optional< std::string_view >{ *spacecraft } : std::nullopt, mass ) );
        },
        "dynamics"_a, nb::kw_only(), "spacecraft"_a = nb::none(), "mass"_a = 0.0,
        "The model description (lunorbit.model.ModelDescription) of one of the resolved universe's dynamics, to "
        "change before it is built: its bodies, span, parameters and forces, the universe's ephemerides and Earth "
        "orientation; with a spacecraft of the universe, its thrusters and `mass` [kg] as the model's spacecraft. Its "
        "data files' paths are the universe's (Universe.load's are absolute). `model` gives the model itself." );
    universe.def(
        "model",
        []( const UniverseArg& u, const std::optional< std::string >& dynamics,
            const std::optional< std::string >& spacecraft, std::optional< double > mass )
        {
            const nb::gil_scoped_release release;
            return universe_model( u, dynamics, spacecraft, mass, "model" ).model;
        },
        "dynamics"_a = nb::none(), nb::kw_only(), "spacecraft"_a = nb::none(), "mass"_a = nb::none(),
        "The model of one of the resolved universe's dynamics, built: the one a flight of `spacecraft` flies in from "
        "`mass` [kg], kept by the universe, so that a second call gives the same model. `dynamics` and `spacecraft` "
        "are the universe's first where none is named; `mass` is needed where it acts (a dynamics with drag or "
        "radiation pressure). A universe without a spacecraft gives the dynamics' model alone, where no term has a "
        "mass. For what takes a built model: the transfer design's flights (lunorbit.transfer), lunorbit.model's "
        "propagations." );
}

// The arcs' ends and the timeline's entries (spec 0032 section 12.1).
void bind_timeline( nb::module_& m )
{
    using End = dyn::EndCondition;
    using Epoch = cfg::Adjustable< Tdb >;
    const auto end_line = []( const std::string& text )
    {
        auto v = cfg::Line< End >::read( text, cfg::units::time );
        if ( !v )
        {
            raise_line( "EndCondition", text, v.error() );
        }
        return std::move( *v );
    };
    nb::class_< End >(
        m, "EndCondition",
        "Where an arc's propagation stops, flown forward or backward: one of a duration (an Adjustable in seconds, 0 "
        "or more), an epoch (an AdjustableEpoch) and an event (an ArcEvent). EndCondition('60 d'), "
        "EndCondition('2030-01-01T00:00:00 TDB') and EndCondition('apogee') read its line; a string where an "
        "EndCondition is expected is read as its line." )
        .def(
            "__init__",
            [end_line](
                End* self, std::optional< std::string > line, std::optional< cfg::Adjustable<> > duration,
                std::optional< Epoch > epoch, std::optional< dyn::ArcEvent > event )
            {
                const int given = ( duration ? 1 : 0 ) + ( epoch ? 1 : 0 ) + ( event ? 1 : 0 );
                if ( line && given > 0 )
                {
                    throw nb::type_error( "EndCondition: its line or one of duration=, epoch= and event=, not both" );
                }
                if ( line )
                {
                    new ( self ) End{ end_line( *line ) };
                    return;
                }
                if ( given != 1 )
                {
                    throw nb::type_error( "EndCondition: one of duration=, epoch= and event=" );
                }
                new ( self ) End{ .duration = duration, .epoch = epoch, .event = std::move( event ) };
            },
            "line"_a = nb::none(), nb::kw_only(), "duration"_a = nb::none(), "epoch"_a = nb::none(),
            "event"_a = nb::none() )
        .def_static( "from_line", end_line, "text"_a, "An end from its line." )
        .def(
            "line", []( const End& e ) { return cfg::Line< End >::write( e, cfg::units::time ); },
            "Its line (None where only its long form says it: an event's other occurrence)." )
        .def_prop_rw(
            "duration", []( const End& e ) { return e.duration; },
            []( End& e, std::optional< cfg::Adjustable<> > d ) { e.duration = d; } )
        .def_prop_rw(
            "epoch", []( const End& e ) { return e.epoch; }, []( End& e, std::optional< Epoch > t ) { e.epoch = t; } )
        .def_prop_rw(
            "event", []( const End& e ) { return e.event; },
            []( End& e, std::optional< dyn::ArcEvent > v ) { e.event = std::move( v ); } )
        .def( "__eq__", []( const End& a, const End& b ) { return cfg::same( a, b ); } )
        .def(
            "__repr__",
            []( const End& e )
            {
                const auto line = cfg::Line< End >::write( e, cfg::units::time );
                return line ? std::format( "EndCondition('{}')", *line )
                            : std::format(
                                  "EndCondition(event={})", nb::cast< std::string >( nb::repr(
                                                                nb::cast( e.event.value_or( dyn::ArcEvent{} ) ) ) ) );
            } );
    nb::implicitly_convertible< std::string, End >();

    bind_described< dyn::TimelineEntry >( m, "TimelineEntry" );
    auto timeline_list =
        nb::bind_vector< std::vector< dyn::TimelineEntry >, nb::rv_policy::reference_internal >( m, "TimelineList" );
    bind_names( timeline_list, "timeline entry" );
    using Entry = dyn::TimelineEntry;
    // Their values as the entry's fields take them: a number, an object, or the document's form (spec 0042 section
    // 4.10 (1)).
    using EpochArg = FieldArg< Epoch, DocumentForm::Line >;
    using ValueArg = FieldArg< cfg::Adjustable<>, DocumentForm::Line >;
    using OptionalArg = FieldArg< std::optional< cfg::Adjustable<> >, DocumentForm::Line >;
    m.def(
        "Control",
        []( std::string name, EpochArg epoch, ValueArg mass,
            FieldArg< dyn::OrbitDescription, DocumentForm::Mapping > orbit )
        {
            return Entry{ .name = std::move( name ),
                          .type = dyn::EntryType::Control,
                          .epoch = member_value( "Control", &Entry::epoch, epoch.given ),
                          .mass = member_value( "Control", &Entry::mass, mass.given ),
                          .orbit = member_value( "Control", &Entry::orbit, orbit.given ) };
        },
        "name"_a, "epoch"_a, "mass"_a, "orbit"_a,
        "A control point: a state where propagations start, its epoch, mass [kg] and orbit." );
    m.def(
        "Arc",
        []( std::string name, cfg::Ref< dyn::UniverseDynamics > dynamics, End end,
            std::optional< dyn::ArcThrust > thrust )
        {
            return Entry{ .name = std::move( name ),
                          .type = dyn::EntryType::Flight,
                          .dynamics = std::move( dynamics ),
                          .thrust = std::move( thrust ),
                          .end = std::move( end ) };
        },
        "name"_a, "dynamics"_a, "end"_a, "thrust"_a = nb::none(),
        "An arc in flight: its dynamics, until its end (a duration, an epoch or an event, flown forward or backward), "
        "its thrust (None: a coast)." );
    m.def(
        "Impulse",
        []( std::string name, OptionalArg delta_v,
            FieldArg< std::optional< dyn::ThrustLaw >, DocumentForm::Mapping > law,
            std::optional< cfg::Ref< dyn::UniverseThruster > > thruster, OptionalArg mass_drop )
        {
            return Entry{ .name = std::move( name ),
                          .type = dyn::EntryType::Impulse,
                          .delta_v = member_value( "Impulse", &Entry::delta_v, delta_v.given ),
                          .law = member_value( "Impulse", &Entry::law, law.given ),
                          .thruster = std::move( thruster ),
                          .mass_drop = member_value( "Impulse", &Entry::mass_drop, mass_drop.given ) };
        },
        "name"_a, "delta_v"_a = nb::none(), "law"_a = nb::none(), "thruster"_a = nb::none(), "mass_drop"_a = nb::none(),
        "An impulse: delta_v [km/s] along its law, the mass by its thruster's rocket equation or less its drop [kg]." );
    m.def(
        "Match", []( std::string name ) { return Entry{ .name = std::move( name ), .type = dyn::EntryType::Match }; },
        "name"_a, "A match: where a forward and a backward propagation meet." );
}

// An orbit's state at epochs (spec 0042 section 4.4 (9)): the engine's orbit_states, named axes through `dynamics`
// (the universe's first by default, as Universe.state's).
template< class Orbit >
void bind_orbit_state( nb::class_< Orbit >& orbit )
{
    const auto states = []( const Orbit& o, const UniverseArg& u, std::span< const TdbEpoch > epochs,
                            const std::optional< std::string >& center, std::string_view axes,
                            const std::optional< std::string >& dynamics )
    {
        const nb::gil_scoped_release release;
        const dyn::UniverseDescription& universe = *u;
        const std::string through =
            dynamics.value_or( universe.dynamics.empty() ? std::string{} : universe.dynamics.front().name );
        return unwrap(
            dyn::orbit_states(
                universe, dyn::OrbitDescription{ o }, center.value_or( std::string{} ), axes, through, epochs,
                u.kept ) );
    };
    orbit
        .def(
            "state",
            [states](
                const Orbit& o, const UniverseArg& u, const TdbEpoch& epoch, const std::optional< std::string >& center,
                std::string_view axes, const std::optional< std::string >& dynamics )
            { return states( o, u, { &epoch, 1 }, center, axes, dynamics ).front(); },
            "universe"_a, "epoch"_a, nb::kw_only(), "center"_a = nb::none(), "axes"_a = "icrf",
            "dynamics"_a = nb::none(),
            "The state the orbit is at an epoch, [x, y, z, vx, vy, vz] in km and km/s about `center` (the orbit's own "
            "by default) along `axes` (icrf by default, or one of the universe's; in axes that turn, the velocity "
            "relative to them): what a flight from a control point of this orbit starts at, to the bit where its "
            "dynamics are about the orbit's centre. Keplerian elements and an asymptote take their frame as fixed at "
            "the epoch; a Cartesian orbit's velocity is relative to its frame. A list or a grid of epochs gives a row "
            "an epoch. Named axes are read through `dynamics` (the universe's first by default). The universe "
            "resolved (load, resolved); the values as written, free or fixed." )
        .def(
            "state",
            [states](
                const Orbit& o, const UniverseArg& u, const TdbEpochs& epochs,
                const std::optional< std::string >& center, std::string_view axes,
                const std::optional< std::string >& dynamics )
            {
                const std::vector< lunorbit::Vec6d > rows = states( o, u, epochs.epochs, center, axes, dynamics );
                StateRows out( static_cast< Eigen::Index >( rows.size() ), 6 );
                for ( std::size_t k = 0; k < rows.size(); ++k )
                {
                    out.row( static_cast< Eigen::Index >( k ) ) = rows[k].transpose();
                }
                return out;
            },
            "universe"_a, "epoch"_a, nb::kw_only(), "center"_a = nb::none(), "axes"_a = "icrf",
            "dynamics"_a = nb::none() );
}

// The orbit of a state about `center` along the axes `frame`, every value fixed.
[[nodiscard]] dyn::CartesianOrbit cartesian_orbit( const lunorbit::Vec6d& x, std::string center, std::string frame )
{
    using lunorbit::config::fixed;
    return dyn::CartesianOrbit{ .center = { std::move( center ) },
                                .frame = { std::move( frame ) },
                                .x = fixed( x[0] ),
                                .y = fixed( x[1] ),
                                .z = fixed( x[2] ),
                                .vx = fixed( x[3] ),
                                .vy = fixed( x[4] ),
                                .vz = fixed( x[5] ) };
}

// Six finite numbers of a sequence or an array; a ValueError that says what they are where they are not.
[[nodiscard]] lunorbit::Vec6d six_numbers( const std::vector< double >& values, std::string_view what )
{
    if ( values.size() != 6 )
    {
        throw nb::value_error( std::format( "{} is 6 numbers: got {}", what, values.size() ).c_str() );
    }
    if ( const auto bad = std::ranges::find_if( values, []( double v ) { return !std::isfinite( v ); } );
         bad != values.end() )
    {
        throw nb::value_error( std::format( "{} is 6 finite numbers: got {}", what, *bad ).c_str() );
    }
    return lunorbit::Vec6d{ values[0], values[1], values[2], values[3], values[4], values[5] };
}

// Spec 0042 section 4.12 (2): what a direction's local solar time takes of the Earth: at each epoch the UT1 time of day
// [s, in [0, 86400)] and the rotation from ICRF's axes into ITRF's, from the Earth orientation table of `dynamics`.
struct EarthRotation
{
    Eigen::VectorXd ut1;
    std::vector< lunorbit::Mat6d > rotations; // the rotation in the upper left block, as stacked() reads it
};

[[nodiscard]] EarthRotation earth_rotation(
    const UniverseArg& u, std::span< const TdbEpoch > epochs, const std::optional< std::string >& dynamics )
{
    namespace tf = lunorbit::time_frames;
    const dyn::UniverseDescription& universe = *u;
    const auto fail = []( std::string message, std::string path )
    {
        raise(
            lunorbit::Error{
                .component = "python.orbits", .message = std::move( message ), .path = std::move( path ) } );
    };
    if ( !universe.earth_orientation )
    {
        fail( "a local time needs the universe's earth_orientation", "earth_orientation" );
    }
    const std::string through =
        dynamics.value_or( universe.dynamics.empty() ? std::string{} : universe.dynamics.front().name );
    const auto model = unwrap( dyn::axes_model( universe, through, u.kept ) );
    const tf::EarthOrientationTable table = model->earth_orientation();
    EarthRotation out{ .ut1 = Eigen::VectorXd( static_cast< Eigen::Index >( epochs.size() ) ), .rotations = {} };
    out.rotations.reserve( epochs.size() );
    for ( std::size_t k = 0; k < epochs.size(); ++k )
    {
        const auto values = tf::earth_orientation_values( table, epochs[k], 0.0 );
        const auto rotation = tf::itrf_to_icrf( table, epochs[k] );
        if ( !values || !rotation )
        {
            fail(
                std::format(
                    "no Earth orientation at {} in the dynamics '{}': {}", epochs[k], through,
                    describe( values ? rotation.error() : values.error() ) ),
                std::format( "epochs[{}]", k ) );
        }
        // The seconds from 2000-01-01T00:00:00 UT1, of which the whole days go first.
        constexpr double day = 86400.0;
        const tf::SplitSeconds noon = tf::spk_time( epochs[k] ); // from J2000.0, 43 200 s later
        const double whole = noon.whole + 0.5 * day;
        const double seconds = ( whole - day * std::floor( whole / day ) ) + noon.fraction + values->ut1_minus_tdb;
        out.ut1[static_cast< Eigen::Index >( k )] = seconds - day * std::floor( seconds / day );
        lunorbit::Mat6d t = lunorbit::Mat6d::Zero();
        t.topLeftCorner< 3, 3 >() = rotation->r.transpose();
        out.rotations.push_back( t );
    }
    return out;
}

// lunorbit.orbits' classes (spec 0042 section 4.4), in its native area: the documents' orbits, each with the state
// it is at an epoch, and the orbits of six numbers.
void bind_orbits( nb::module_& orbits )
{
    using lunorbit::config::fixed;
    auto keplerian = bind_described< dyn::KeplerianOrbit >( orbits, "KeplerianOrbit" );
    auto cartesian = bind_described< dyn::CartesianOrbit >( orbits, "CartesianOrbit" );
    auto asymptote = bind_described< dyn::AsymptoteOrbit >( orbits, "AsymptoteOrbit" );
    bind_orbit_state( keplerian );
    bind_orbit_state( cartesian );
    bind_orbit_state( asymptote );
    keplerian.def_static(
        "of",
        []( const std::vector< double >& row, std::string center, std::string frame )
        {
            const lunorbit::Vec6d elements = six_numbers( row, "a row of keplerian elements" );
            return dyn::KeplerianOrbit{ .center = { std::move( center ) },
                                        .frame = { std::move( frame ) },
                                        .semi_major_axis = fixed( elements[0] ),
                                        .eccentricity = fixed( elements[1] ),
                                        .inclination = fixed( elements[2] ),
                                        .node = fixed( elements[3] ),
                                        .argument_of_perigee = fixed( elements[4] ),
                                        .true_anomaly = fixed( elements[5] ) };
        },
        "elements"_a, nb::kw_only(), "center"_a, "frame"_a,
        "The orbit of a row of lunorbit.orbits' `keplerian` form (a [km], e, i, raan, aop, ta [rad]) about the body "
        "`center` in the axes `frame` (icrf or one of the universe's), every value fixed." );
    cartesian.def_static(
        "of", []( const std::vector< double >& row, std::string center, std::string frame )
        { return cartesian_orbit( six_numbers( row, "a state" ), std::move( center ), std::move( frame ) ); },
        "state"_a, nb::kw_only(), "center"_a, "frame"_a = "icrf",
        "The orbit of a state [x, y, z, vx, vy, vz] in km and km/s about the body `center` along the axes `frame` "
        "(icrf by default; in axes that turn, the velocity relative to them), every value fixed." );
    orbits.def(
        "_earth_rotation",
        []( const UniverseArg& u, const TdbEpochs& epochs, const std::optional< std::string >& dynamics )
        {
            EarthRotation r;
            {
                const nb::gil_scoped_release release;
                r = earth_rotation( u, epochs.epochs, dynamics );
            }
            return std::pair{ r.ut1, stacked< 3 >( r.rotations ) };
        },
        "universe"_a, "epochs"_a, "dynamics"_a = nb::none(),
        "At each epoch the UT1 time of day [s] and the 3 x 3 rotation from ICRF into ITRF, by the universe's "
        "earth_orientation through `dynamics` (the first by default)." );
}

// lunorbit.trajectory's timeline and its trajectory (spec 0042 section 4.3); the orbits are lunorbit.orbits' (section
// 4.4). The trajectory's class, for the methods that need the flight's types (bind_flight).
[[nodiscard]] nb::class_< dyn::TrajectoryDescription > bind_trajectory( nb::module_& m, nb::module_& orbits )
{
    bind_orbits( orbits );
    bind_described< dyn::AlongTrackLaw >( m, "AlongTrackLaw" );
    bind_described< dyn::SphericalLaw >( m, "SphericalLaw" );
    bind_described< dyn::StereographicLaw >( m, "StereographicLaw" );

    using N = dyn::CostateNode;
    nb::class_< N >(
        m, "CostateNode",
        "A node of a costates law: the five costates of ( ln p, f, g, h, k ), whether it is free (it moves on its "
        "sphere: four unknowns about its direction) and their scale (None: 1). A string where a CostateNode is "
        "expected is read as its line, '[~|=] l_lnp l_f l_g l_h l_k [| SCALE]'." )
        .def(
            "__init__",
            []( N* self, const nb::object& value, bool free, std::optional< double > scale )
            {
                if ( nb::isinstance< nb::str >( value ) )
                {
                    new ( self ) N{ from_line< N >( "CostateNode", nb::cast< std::string >( value ) ) };
                    return;
                }
                new ( self )
                    N{ .value = nb::cast< lunorbit::Vec< double, 5 > >( value ), .free = free, .scale = scale };
            },
            "value"_a, "free"_a = false, "scale"_a = nb::none() )
        .def_prop_rw(
            "value", []( const N& n ) { return n.value; },
            []( N& n, const lunorbit::Vec< double, 5 >& v )
            {
                n.value = v;
                n.sphere.reset();
            } )
        .def_rw( "free", &N::free )
        .def_rw( "scale", &N::scale )
        .def(
            "line", []( const N& n ) { return line_of( n ); }, "Its line." )
        .def( "__eq__", []( const N& a, const N& b ) { return cfg::same( a, b ); } )
        .def(
            "__repr__", []( const N& n ) { return std::format( "CostateNode('{}')", line_of( n ).value_or( "" ) ); } );
    nb::implicitly_convertible< std::string, N >();
    bind_described< dyn::CostatesLaw >( m, "CostatesLaw" );
    bind_described< dyn::ArcThrust >( m, "ArcThrust" );

    nb::class_< dyn::ArcEvent >(
        m, "ArcEvent",
        "The event that ends an arc ('apogee', 'perigee', 'ascending_node', 'descending_node', 'function') and which "
        "of its occurrences (1: the first after the arc's origin). A node is of the named axes' equator ('icrf' or "
        "the universe's axes), required for a node and refused for the others. A function's event: the function "
        "reaching `value` (in its internal unit) about `body`, in `axes` where it has them, 'rising', 'falling' or "
        "'either'; or its line, ArcEvent('Moon.radial_velocity = 0 km/s rising'). A string where an ArcEvent is "
        "expected is read as an event's name or its line." )
        .def(
            "__init__",
            []( dyn::ArcEvent* self, const std::string& event, std::optional< cfg::Ref< dyn::UniverseAxes > > axes,
                std::int32_t occurrence, std::optional< pr::PointFunction > function,
                std::optional< cfg::Ref< dyn::UniverseBody > > body,
                std::optional< cfg::Ref< dyn::UniverseStation > > station, std::optional< double > value,
                std::optional< dyn::Crossing > direction )
            {
                const auto kind = cfg::Scalar< dyn::ArcEventKind >::read( event );
                const bool keywords = function || body || station || value || direction;
                if ( !kind && !keywords && !axes )
                {
                    auto e = from_line< dyn::ArcEvent >( "ArcEvent", event );
                    e.occurrence = occurrence;
                    new ( self ) dyn::ArcEvent{ std::move( e ) };
                    return;
                }
                if ( !kind )
                {
                    raise( lunorbit::Error{ .component = "python.scenario", .message = kind.error() } );
                }
                if ( *kind != dyn::ArcEventKind::Function && keywords )
                {
                    raise(
                        lunorbit::Error{ .component = "python.scenario",
                                         .message =
                                             "only a function's event has a function, a body, a station, a value and a "
                                             "direction" } );
                }
                if ( *kind == dyn::ArcEventKind::Function && ( !function || !value ) )
                {
                    raise(
                        lunorbit::Error{ .component = "python.scenario",
                                         .message = "a function's event names its function and its value" } );
                }
                new ( self ) dyn::ArcEvent{ .event = *kind,
                                            .axes = std::move( axes ),
                                            .occurrence = occurrence,
                                            .function = function.value_or( pr::PointFunction::Radius ),
                                            .body = std::move( body ),
                                            .station = std::move( station ),
                                            .value = value.value_or( 0.0 ),
                                            .direction = direction.value_or( dyn::Crossing::Either ) };
            },
            "event"_a, "axes"_a = nb::none(), "occurrence"_a = 1, "function"_a = nb::none(), "body"_a = nb::none(),
            "station"_a = nb::none(), "value"_a = nb::none(), "direction"_a = nb::none() )
        .def_static(
            "from_line", []( const std::string& text ) { return from_line< dyn::ArcEvent >( "ArcEvent", text ); },
            "text"_a,
            "The event from its line: its name, a node's with its axes (ascending_node(icrf)), or a function's, "
            "[BODY.]FUNCTION[(AXES)] = VALUE [rising | falling | either]." )
        .def(
            "line", []( const dyn::ArcEvent& e ) { return line_of( e ); },
            "Its line in the internal units; None where only the long form says it (an occurrence after the "
            "first)." )
        .def_rw( "event", &dyn::ArcEvent::event )
        .def_prop_rw(
            "axes", []( const dyn::ArcEvent& e ) { return e.axes; },
            []( dyn::ArcEvent& e, std::optional< cfg::Ref< dyn::UniverseAxes > > axes )
            { e.axes = std::move( axes ); } )
        .def_rw( "occurrence", &dyn::ArcEvent::occurrence )
        .def_rw( "function", &dyn::ArcEvent::function )
        .def_prop_rw(
            "body", []( const dyn::ArcEvent& e ) { return e.body; },
            []( dyn::ArcEvent& e, std::optional< cfg::Ref< dyn::UniverseBody > > body )
            { e.body = std::move( body ); } )
        .def_prop_rw(
            "station", []( const dyn::ArcEvent& e ) { return e.station; },
            []( dyn::ArcEvent& e, std::optional< cfg::Ref< dyn::UniverseStation > > station )
            { e.station = std::move( station ); } )
        .def_rw( "value", &dyn::ArcEvent::value )
        .def_rw( "direction", &dyn::ArcEvent::direction )
        .def( "__eq__", []( const dyn::ArcEvent& a, const dyn::ArcEvent& b ) { return cfg::same( a, b ); } )
        .def(
            "__repr__",
            []( const dyn::ArcEvent& e )
            {
                if ( e.reached() )
                {
                    dyn::ArcEvent first = e;
                    first.occurrence = 1;
                    return std::format(
                        "ArcEvent('{}', occurrence={})", line_of( first ).value_or( "" ), e.occurrence );
                }
                const auto event = nb::cast< std::string >( nb::cast( e.event ) );
                if ( e.axes )
                {
                    return std::format( "ArcEvent('{}', axes='{}', occurrence={})", event, e.axes->name, e.occurrence );
                }
                return std::format( "ArcEvent('{}', occurrence={})", event, e.occurrence );
            } );
    nb::implicitly_convertible< std::string, dyn::ArcEvent >();

    bind_timeline( m );
    using T = dyn::TrajectoryDescription;
    auto trajectory = bind_described< T >( m, "Trajectory" );
    trajectory
        .def_static(
            "load", []( const std::filesystem::path& path, const dyn::UniverseDescription& universe )
            { return unwrap_all( dyn::load_trajectory( path, universe ) ); }, "path"_a, "universe"_a,
            "The trajectory of a file, read with its universe (its names), every error collected (lunorbit.Error, one "
            "a line)." )
        .def_static(
            "read", []( std::string_view text, const dyn::UniverseDescription& universe, std::string_view file )
            { return unwrap_all( dyn::read_trajectory( text, universe, file ) ); }, "text"_a, "universe"_a,
            nb::kw_only(), "file"_a = "",
            "A trajectory from YAML text, read with its universe (its names), every error collected; `file` names it "
            "in the errors." )
        .def(
            "write", []( const T& t ) { return dyn::write_trajectory( t ); },
            "Its document: block-style YAML that read reads back to the same trajectory." )
        .def(
            "save", []( const T& t, const std::filesystem::path& path )
            { save_document( dyn::write_trajectory( t ), path, "python.trajectory" ); }, "path"_a,
            "Its document written to a file (see write)." )
        .def_static( "schema", &dyn::trajectory_schema, "The JSON Schema of trajectory documents." )
        .def(
            "check",
            []( const T& t, const dyn::UniverseDescription& universe )
            {
                std::vector< std::string > out;
                for ( const lunorbit::Error& e : dyn::check_trajectory( t, universe ) )
                {
                    out.push_back( std::format( "{}", e ) );
                }
                return out;
            },
            "universe"_a,
            "Every rule and reference broken in that universe, one message each; empty: it can be flown." )
        .def(
            "plan", []( const T& t ) { return unwrap_all( dyn::arc_plan( t ) ); },
            "Each arc's direction and origin, the chains flown from each state, the meetings." );
    return trajectory;
}

void bind_plan( nb::module_& m )
{
    nb::class_< dyn::PlannedArc >(
        m, "PlannedArc", "An arc's direction and its origin (the boundary it is flown from)." )
        .def_prop_ro( "direction", []( const dyn::PlannedArc& a ) { return direction_name( a.direction ); } )
        .def_ro( "origin", &dyn::PlannedArc::origin )
        .def_ro( "from_state", &dyn::PlannedArc::from_state );
    nb::class_< dyn::ArcChain >( m, "ArcChain", "Arcs flown one after another from one state, in the order flown." )
        .def_prop_ro( "direction", []( const dyn::ArcChain& c ) { return direction_name( c.direction ); } )
        .def_ro( "state", &dyn::ArcChain::state )
        .def_ro( "arcs", &dyn::ArcChain::arcs );
    nb::class_< dyn::Meeting >(
        m, "Meeting",
        "Where two propagations meet: the boundary, the forward side's arc, and the backward side's (None: the state "
        "at the boundary)." )
        .def_ro( "boundary", &dyn::Meeting::boundary )
        .def_ro( "forward_arc", &dyn::Meeting::forward_arc )
        .def_ro( "backward_arc", &dyn::Meeting::backward_arc );
    nb::class_< dyn::ArcPlan >( m, "ArcPlan", "The arcs' directions, the chains flown from each state, the meetings." )
        .def_ro( "arcs", &dyn::ArcPlan::arcs )
        .def_ro( "states", &dyn::ArcPlan::states )
        .def_ro( "chains", &dyn::ArcPlan::chains )
        .def_ro( "meetings", &dyn::ArcPlan::meetings );
}

// ---- the flight (spec 0042 section 4.3) ----------------------------------------------------------------------------

using Partials = std::optional< Eigen::Matrix< double, 8, Eigen::Dynamic > >;

// The flight's options, fly's and propagate's alike.
struct FlyOptions
{
    double rtol{ 1e-12 };
    double atol{ 1e-12 };
    double max_step{ 0.0 }; // [s]; 0: no limit
    double event_tolerance{ 1e-9 };
    double event_search{ 100.0 * 86'400.0 };
    std::size_t threads{ 1 };
    bool partials{ false };
    std::size_t nodes{ 6 };
    std::string device{ "cpu" };
    bool dense{ true };
};

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them

// A flight flown again with partials for names (spec 0042 section 4.3, part 3): the names of `to` and the epochs it
// was asked at, what they are on the flight, and the flight.
struct KeptPartials
{
    std::vector< std::string > to{};
    std::vector< Tdb > epochs{};
    std::shared_ptr< const pr::PartialsSetup > setup{};
    std::shared_ptr< const pr::EpochPlaces > places{};
    std::shared_ptr< const dyn::TrajectoryFlight > flown{};
};

// A flight's last one, kept for the next call with the same names, and how many were flown.
struct PartialsCache
{
    std::mutex mutex{};
    KeptPartials kept{};
    std::size_t flights{ 0 };
};

struct PyFlownArc
{
    std::string name{};
    std::string direction{};
    dyn::FlightEnd start{};
    dyn::FlightEnd end{};
    double on_time{ 0.0 };
    std::size_t switches{ 0 };
    std::vector< std::pair< Tdb, bool > > engine{}; // spec 0041 (5)
    Partials start_partials{};
    Partials end_partials{};
};

// A flight's arcs, by number or by name.
struct PyFlownArcs
{
    std::vector< PyFlownArc > arcs{};
};

struct PyMeeting
{
    std::size_t boundary{ 0 };
    double epoch{ 0.0 };
    lunorbit::Vec3d position{ lunorbit::Vec3d::Zero() };
    lunorbit::Vec3d velocity{ lunorbit::Vec3d::Zero() };
    double mass{ 0.0 };
    Partials partials{};
};

struct PyFlight
{
    PyFlownArcs arcs{};
    std::vector< PyMeeting > meetings{};
    std::vector< dyn::TrajectoryVariable > variables{};
    // What it was flown from, as it was then, and what the universe's files were read into.
    std::shared_ptr< const dyn::UniverseDescription > universe{};
    std::shared_ptr< const dyn::TrajectoryDescription > trajectory{};
    std::shared_ptr< dyn::FlightModels > models{};
    // The engine's flight: flown dense, with its stored steps (its values at epochs, its crossings).
    std::shared_ptr< const dyn::TrajectoryFlight > flown{};
    bool dense{ false };
    // How it was flown, and its flight with partials by name: the copies of a flight share one.
    FlyOptions options{};
    std::shared_ptr< PartialsCache > asked{};
};
// NOLINTEND(readability-redundant-member-init)

[[nodiscard]] Partials dense_partials( const dyn::EndPartials& p, std::size_t n, bool partials )
{
    if ( !partials )
    {
        return std::nullopt;
    }
    return dyn::dense( p, n );
}

[[nodiscard]] std::vector< std::pair< Tdb, bool > > engine_changes( const dyn::FlownArc& a )
{
    std::vector< std::pair< Tdb, bool > > out;
    out.reserve( a.engine.size() );
    for ( const dyn::EngineChange& c : a.engine )
    {
        out.emplace_back( c.epoch, c.on );
    }
    return out;
}

// The engine's flight of a trajectory as Python's: each arc with its name (arc k is the timeline's k-th).
[[nodiscard]] PyFlight convert( dyn::TrajectoryFlight f, const dyn::TrajectoryDescription& t, bool partials )
{
    const std::size_t n = f.variables.size();
    const dyn::Timeline timeline = dyn::timeline_of( t );
    PyFlight out{ .arcs = {},
                  .meetings = {},
                  .variables = f.variables,
                  .universe = {},
                  .trajectory = {},
                  .models = {},
                  .flown = {},
                  .dense = false,
                  .options = {},
                  .asked = std::make_shared< PartialsCache >() };
    for ( std::size_t k = 0; k < f.arcs.size(); ++k )
    {
        const dyn::FlownArc& a = f.arcs[k];
        out.arcs.arcs.push_back(
            PyFlownArc{ .name = k < timeline.size() ? timeline[k].name : std::string{},
                        .direction = direction_name( a.direction ),
                        .start = a.start,
                        .end = a.end,
                        .on_time = a.on_time,
                        .switches = a.switches,
                        .engine = engine_changes( a ),
                        .start_partials = dense_partials( a.start_partials, n, partials ),
                        .end_partials = dense_partials( a.end_partials, n, partials ) } );
    }
    for ( const dyn::MeetingGap& g : f.meetings )
    {
        out.meetings.push_back(
            PyMeeting{ .boundary = g.boundary,
                       .epoch = g.epoch,
                       .position = g.position,
                       .velocity = g.velocity,
                       .mass = g.mass,
                       .partials = dense_partials( g.partials, n, partials ) } );
    }
    out.flown = std::make_shared< const dyn::TrajectoryFlight >( std::move( f ) );
    return out;
}

#ifdef LUNORBIT_PYTHON_CUDA
// A device's node-Jacobian batch of a model in its own axes, owning its executor.
class DeviceStateJacobians final : public dyn::StateJacobianBatch
{
public:
    DeviceStateJacobians( lunorbit::gpu::DeviceExecutor executor, std::vector< double > p )
        : executor_{ std::move( executor ) }
        , turned_{ executor_, lunorbit::Mat3d::Identity(), std::move( p ) }
    {
    }

    DeviceStateJacobians( const DeviceStateJacobians& ) = delete;
    DeviceStateJacobians& operator=( const DeviceStateJacobians& ) = delete;
    DeviceStateJacobians( DeviceStateJacobians&& ) = delete;
    DeviceStateJacobians& operator=( DeviceStateJacobians&& ) = delete;
    ~DeviceStateJacobians() override = default;

    [[nodiscard]] std::expected< void, lunorbit::Error > evaluate(
        std::span< const Node > nodes, std::span< dyn::StateJacobian > out ) override
    {
        return turned_.evaluate( nodes, out );
    }

private:
    lunorbit::gpu::DeviceExecutor executor_;
    dyn::TurnedStateJacobians turned_;
};
#endif

// The batch `device` asks for: 'cpu' none (each arc's nodes on its thread), 'cpu-batch' the host's threads, 'gpu' the
// device's (a build with CUDA).
[[nodiscard]] dyn::StateJacobianFactory batches( const std::string& device, std::size_t threads )
{
    if ( device == "cpu" )
    {
        return {};
    }
    if ( device == "cpu-batch" )
    {
        return dyn::host_state_jacobians( threads > 0 ? threads : std::max( 1U, std::thread::hardware_concurrency() ) );
    }
    if ( device != "gpu" )
    {
        raise(
            lunorbit::Error{ .component = "python.scenario",
                             .message = std::format( "device '{}': 'cpu', 'cpu-batch' or 'gpu'", device ) } );
    }
#ifdef LUNORBIT_PYTHON_CUDA
    return []( const dyn::Model& model, std::span< const double > p )
               -> std::expected< std::unique_ptr< dyn::StateJacobianBatch >, lunorbit::Error >
    {
        auto uploaded = lunorbit::gpu::DeviceModel::upload( model );
        if ( !uploaded )
        {
            return std::unexpected{ uploaded.error() };
        }
        auto executor = lunorbit::gpu::DeviceExecutor::create( *uploaded );
        if ( !executor )
        {
            return std::unexpected{ executor.error() };
        }
        return std::make_unique< DeviceStateJacobians >(
            std::move( *executor ), std::vector< double >( p.begin(), p.end() ) );
    };
#else
    raise(
        lunorbit::Error{
            .component = "python.scenario",
            .message =
                "device 'gpu': this build of lunorbit has no CUDA (LUNORBIT_ENABLE_CUDA; lunorbit.cuda is False)" } );
#endif
}

// A trajectory flown in a universe (spec 0032 section 6.4): the flight holds copies of both, as they were, and what
// the universe's files were read into (the universe's own store).
[[nodiscard]] PyFlight fly( const UniverseArg& universe, const dyn::TrajectoryDescription& t, const FlyOptions& o )
{
    const KeptModels& models = universe.kept;
    auto from = std::make_shared< const dyn::UniverseDescription >( *universe );
    auto trajectory = std::make_shared< const dyn::TrajectoryDescription >( t );
    const dyn::FlightSettings settings{
        .options = { .rtol = o.rtol, .atol = o.atol, .h_max = o.max_step, .event_tolerance = o.event_tolerance },
        .keep_solutions = o.dense,
        .threads = o.threads,
        .event_search = o.event_search,
        .partials = o.partials,
        .nodes = o.nodes,
        .batch = batches( o.device, o.threads ),
        .models = models
    };
    const nb::gil_scoped_release release;
    PyFlight out =
        convert( unwrap_all( dyn::fly_trajectory( *from, *trajectory, settings ) ), *trajectory, o.partials );
    out.universe = std::move( from );
    out.trajectory = std::move( trajectory );
    out.models = models;
    out.dense = o.dense;
    out.options = o;
    return out;
}

// ---- a flight's functions (spec 0037 section 3, spec 0040 section 5) ---------------------------------------------

// The engine reads functions as a document's named lines, and a name is letters and digits: each line is named f1,
// f2, ... there, and an error says the line as it was given.
[[nodiscard]] std::vector< std::pair< std::string, std::string > > numbered( const std::vector< std::string >& lines )
{
    std::vector< std::pair< std::string, std::string > > out;
    out.reserve( lines.size() );
    for ( std::size_t k = 0; k < lines.size(); ++k )
    {
        out.emplace_back( std::format( "f{}", k + 1 ), lines[k] );
    }
    return out;
}

// The number K of a name "<prefix>K..." made by `numbered` (0: not one).
[[nodiscard]] std::size_t number_after( std::string_view text, std::string_view prefix )
{
    if ( !text.starts_with( prefix ) )
    {
        return 0;
    }
    std::size_t k = 0;
    for ( std::size_t i = prefix.size(); i < text.size() && text[i] >= '0' && text[i] <= '9'; ++i )
    {
        k = 10 * k + static_cast< std::size_t >( text[i] - '0' );
    }
    return k;
}

template< class T >
T unwrap_lines( std::expected< T, std::vector< lunorbit::Error > > r, const std::vector< std::string >& lines )
{
    if ( r )
    {
        return std::move( *r );
    }
    std::string text;
    for ( const lunorbit::Error& e : r.error() )
    {
        const std::size_t k = number_after( e.path, "functions.f" );
        std::string what = e.path.empty() ? e.message : std::format( "{}: {}", e.path, e.message );
        if ( k >= 1 && k <= lines.size() )
        {
            what = std::format( "'{}': {}", lines[k - 1], e.message );
        }
        text += std::format( "{}{}", text.empty() ? "" : "\n", what );
    }
    throw ErrorException{ text };
}

// The state's six components fail alike (an unknown centre, axes that are not the universe's): what failed, once.
template< class T >
T unwrap_once( std::expected< T, std::vector< lunorbit::Error > > r )
{
    if ( r )
    {
        return std::move( *r );
    }
    std::vector< std::string > said;
    for ( const lunorbit::Error& e : r.error() )
    {
        std::string what = e.path.empty() || e.path.starts_with( "functions." )
                               ? e.message
                               : std::format( "{}: {}", e.path, e.message );
        if ( std::ranges::find( said, what ) == said.end() )
        {
            said.push_back( std::move( what ) );
        }
    }
    std::string text;
    for ( const std::string& what : said )
    {
        text += std::format( "{}{}", text.empty() ? "" : "\n", what );
    }
    throw ErrorException{ text };
}

// A dense flight's engine flight, or why it has none to ask.
[[nodiscard]] const dyn::TrajectoryFlight& steps_of( const PyFlight& f )
{
    if ( !f.dense )
    {
        throw nb::value_error(
            "the flight holds its arcs' ends alone (dense=False): fly it with dense=True to ask it at epochs" );
    }
    return *f.flown;
}

// Each function's values at the epochs: a row a function, a column an epoch.
[[nodiscard]] std::vector< std::vector< double > > values_at(
    const PyFlight& f, const std::vector< std::string >& heads, std::span< const Tdb > epochs )
{
    const dyn::TrajectoryFlight& flown = steps_of( f );
    const nb::gil_scoped_release release;
    const auto described = unwrap_lines(
        pr::flight_functions( numbered( heads ), *f.universe, *f.trajectory, pr::FunctionForm::Value ), heads );
    return unwrap_lines( pr::function_values( *f.universe, *f.trajectory, flown, described, epochs, f.models ), heads );
}

// The centre a flight's states are about where none is asked for (spec 0042 section 4.9 (5)): its dynamics', where its
// arcs have one in common.
[[nodiscard]] std::string center_of( const PyFlight& f )
{
    std::vector< std::string > centers;
    for ( const dyn::TimelineEntry& e : f.trajectory->timeline )
    {
        const auto d = std::ranges::find( f.universe->dynamics, e.dynamics.name, &dyn::UniverseDynamics::name );
        if ( d != f.universe->dynamics.end() && std::ranges::find( centers, d->center.name ) == centers.end() )
        {
            centers.push_back( d->center.name );
        }
    }
    if ( centers.size() != 1 )
    {
        std::string names;
        for ( const std::string& name : centers )
        {
            names += ( names.empty() ? "" : ", " ) + name;
        }
        throw nb::type_error(
            std::format( "state: the flight's arcs are about several centres ({}): give center=", names ).c_str() );
    }
    return centers.front();
}

// The state's components about a centre along axes at the epochs, spec 0042 (4): a row a component.
[[nodiscard]] std::vector< std::vector< double > > state_at(
    const PyFlight& f, const std::optional< std::string >& about, std::string_view axes, std::span< const Tdb > epochs )
{
    const std::string center = about ? *about : center_of( f );
    const dyn::TrajectoryFlight& flown = steps_of( f );
    std::vector< std::string > heads;
    for ( const std::string_view component : { "x", "y", "z", "vx", "vy", "vz" } )
    {
        heads.push_back( std::format( "{}.{}({})", center, component, axes ) );
    }
    const nb::gil_scoped_release release;
    const auto described =
        unwrap_once( pr::flight_functions( numbered( heads ), *f.universe, *f.trajectory, pr::FunctionForm::Value ) );
    return unwrap_once( pr::function_values( *f.universe, *f.trajectory, flown, described, epochs, f.models ) );
}

// A flight's stretches in dynamics about another body than the Earth, and the bodies.
struct AwayFromEarth
{
    std::vector< std::pair< Tdb, Tdb > > spans;
    std::vector< std::string > about;
};

[[nodiscard]] AwayFromEarth away_from_earth( const PyFlight& f )
{
    namespace of = dyn::detail::trajectory_impl;
    AwayFromEarth out;
    const dyn::Timeline timeline = dyn::timeline_of( *f.trajectory );
    for ( std::size_t k = 0; k < std::min( timeline.size(), f.flown->arcs.size() ); ++k )
    {
        const auto* const in = of::flight_dynamics( timeline, k );
        const auto* const dynamics = in == nullptr ? nullptr : of::named( f.universe->dynamics, in->name );
        const auto* const center =
            dynamics == nullptr ? nullptr : of::named( f.universe->bodies, dynamics->center.name );
        if ( center == nullptr || center->naif_id == 399 )
        {
            continue;
        }
        out.spans.emplace_back( f.flown->arcs[k].start.epoch, f.flown->arcs[k].end.epoch );
        if ( std::ranges::find( out.about, center->name ) == out.about.end() )
        {
            out.about.push_back( center->name );
        }
    }
    return out;
}

// The flight's state at any epoch about the Earth, `earth` the universe's name of it, set up once; `seen`: where its
// dynamics are about another body, in the coordinates of the Earth's stations (spec 0043, "About another body").
[[nodiscard]] PyOrbitStates states_of( const PyFlight& f, const std::string& earth, const Tdb& start, bool seen )
{
    struct Held
    {
        PyFlight flight; // the shared parts: no step is copied
        pr::FlightFunctions functions;
    };
    std::vector< std::string > heads;
    for ( const std::string_view component : { "x", "y", "z", "vx", "vy", "vz" } )
    {
        heads.push_back( std::format( "{}.{}(icrf)", earth, component ) );
    }
    const dyn::TrajectoryFlight& flown = steps_of( f );
    const nb::gil_scoped_release release;
    const auto described =
        unwrap_once( pr::flight_functions( numbered( heads ), *f.universe, *f.trajectory, pr::FunctionForm::Value ) );
    auto held = std::make_shared< const Held >(
        f, unwrap_once( pr::FlightFunctions::make( *f.universe, *f.trajectory, flown, described, f.models ) ) );
    AwayFromEarth away = away_from_earth( f );
    PyOrbitStates out{ .at = [held]( const Tdb& t ) -> std::expected< lunorbit::Vec6d, lunorbit::Error >
                       {
                           lunorbit::Vec6d x;
                           const auto ok = held->functions.at( t, { x.data(), 6 } );
                           return ok ? std::expected< lunorbit::Vec6d, lunorbit::Error >{ x }
                                     : std::unexpected{ ok.error() };
                       },
                       .start = start,
                       .about = std::move( away.about ) };
    if ( seen && !away.spans.empty() )
    {
        const auto from = unwrap( lunorbit::estimation::Geocentre::from( *f.universe, earth, f.models ) );
        out.at = [plain = out.at, turned = from.seen( out.at ), spans = std::move( away.spans )]( const Tdb& t )
        {
            const bool elsewhere =
                std::ranges::any_of( spans, [&]( const auto& s ) { return s.first <= t && t <= s.second; } );
            return elsewhere ? turned( t ) : plain( t );
        };
    }
    return out;
}

// The times a condition holds along the flight (spec 0042 (5), (6)).
[[nodiscard]] PyIntervals intervals_at( const PyFlight& f, const std::string& condition, double step, double tolerance )
{
    const dyn::TrajectoryFlight& flown = steps_of( f );
    const std::vector< std::string > lines{ condition };
    const nb::gil_scoped_release release;
    const auto described = unwrap_lines(
        pr::flight_functions( numbered( lines ), *f.universe, *f.trajectory, pr::FunctionForm::Condition ), lines );
    const auto found = unwrap_lines(
        pr::function_intervals(
            *f.universe, *f.trajectory, flown, described, { .step = step, .tolerance = tolerance }, f.models ),
        lines );
    return engine_intervals( found.front() );
}

// Each function at its line's point of the trajectory.
[[nodiscard]] std::vector< double > values_at_points( const PyFlight& f, const std::vector< std::string >& lines )
{
    const nb::gil_scoped_release release;
    return unwrap_lines( pr::point_values( numbered( lines ), *f.universe, *f.trajectory, *f.flown, f.models ), lines );
}

// Rows of values as arrays in C order (spec 0042 convention 3): a row an epoch, a column a function.
using ValueRows = Eigen::Matrix< double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor >;

// ---- a flight's partials by name (spec 0042 section 4.3, part 3) -------------------------------------------------

// One name or several.
using Names = std::variant< std::string, std::vector< std::string > >;

[[nodiscard]] std::vector< std::string > asked_names( const Names& given )
{
    if ( const auto* one = std::get_if< std::string >( &given ) )
    {
        return { *one };
    }
    return std::get< std::vector< std::string > >( given );
}

// The index I of a path "<prefix>[I]..." (none: another path).
[[nodiscard]] std::optional< std::size_t > index_at( std::string_view path, std::string_view prefix )
{
    if ( !path.starts_with( prefix ) || path.size() < prefix.size() + 3 || path[prefix.size()] != '[' )
    {
        return std::nullopt;
    }
    std::size_t k = 0;
    std::size_t i = prefix.size() + 1;
    for ( ; i < path.size() && path[i] >= '0' && path[i] <= '9'; ++i )
    {
        k = 10 * k + static_cast< std::size_t >( path[i] - '0' );
    }
    return i > prefix.size() + 1 && i < path.size() && path[i] == ']' ? std::optional{ k } : std::nullopt;
}

// The partials' errors, at `of[i]` and `to[j]`, as the names given there.
[[noreturn]] void raise_asked(
    const std::vector< lunorbit::Error >& errors, const std::vector< std::string >& of,
    const std::vector< std::string >& to )
{
    std::string text;
    for ( const lunorbit::Error& e : errors )
    {
        std::string what = e.path.empty() ? e.message : std::format( "{}: {}", e.path, e.message );
        if ( const auto i = index_at( e.path, "of" ); i && *i < of.size() )
        {
            what = std::format( "'{}': {}", of[*i], e.message );
        }
        else if ( const auto j = index_at( e.path, "to" ); j && *j < to.size() )
        {
            what = std::format( "'{}': {}", to[*j], e.message );
        }
        text += std::format( "{}{}", text.empty() ? "" : "\n", what );
    }
    throw ErrorException{ text };
}

template< class T >
T unwrap_asked(
    std::expected< T, std::vector< lunorbit::Error > > r, const std::vector< std::string >& of,
    const std::vector< std::string >& to )
{
    if ( !r )
    {
        raise_asked( r.error(), of, to );
    }
    return std::move( *r );
}

// The flight flown again with partials (pass 1 to the same bits, then pass 2: spec 0009) for the columns `to` and the
// states at `epochs`, with the options it was flown with; or its last such flight where that was for the same names
// and epochs (or for the same names, where none is asked now). Called without the GIL.
[[nodiscard]] KeptPartials partials_flight(
    const PyFlight& f, const std::vector< std::string >& to, std::span< const Tdb > epochs )
{
    PartialsCache& cache = *f.asked;
    const std::scoped_lock lock{ cache.mutex };
    const KeptPartials& kept = cache.kept;
    if ( kept.flown && kept.to == to && ( epochs.empty() || std::ranges::equal( kept.epochs, epochs ) ) )
    {
        return kept;
    }
    auto setup = std::make_shared< const pr::PartialsSetup >(
        unwrap_asked( pr::partials_setup( *f.universe, *f.trajectory, to ), {}, to ) );
    auto places = std::make_shared< const pr::EpochPlaces >(
        epochs.empty() ? pr::EpochPlaces{} : unwrap_all( pr::epoch_places( *f.trajectory, *f.flown, epochs ) ) );
    const FlyOptions& o = f.options;
    const dyn::FlightSettings settings{
        .options = { .rtol = o.rtol, .atol = o.atol, .h_max = o.max_step, .event_tolerance = o.event_tolerance },
        .keep_solutions = false,
        .threads = o.threads,
        .event_search = o.event_search,
        .partials = true,
        .nodes = o.nodes,
        .batch = batches( o.device, o.threads ),
        .places = places->places,
        .models = f.models,
        .columns = setup->columns
    };
    auto flown = dyn::fly_trajectory( setup->universe, setup->trajectory, settings );
    if ( !flown )
    {
        raise_asked( pr::as_asked( *setup, std::move( flown.error() ) ), {}, to );
    }
    cache.kept = KeptPartials{ .to = to,
                               .epochs = std::vector< Tdb >( epochs.begin(), epochs.end() ),
                               .setup = std::move( setup ),
                               .places = std::move( places ),
                               .flown = std::make_shared< const dyn::TrajectoryFlight >( std::move( *flown ) ) };
    ++cache.flights;
    return cache.kept;
}

// The partials of points of the trajectory and of functions at points: a row each (a point six), a column each name.
[[nodiscard]] ValueRows point_partials(
    const PyFlight& f, const std::vector< std::string >& of, const std::vector< std::string >& to )
{
    const nb::gil_scoped_release release;
    const KeptPartials kept = partials_flight( f, to, {} );
    return unwrap_asked( pr::partial_rows( *kept.setup, *kept.flown, of, f.models ), of, to ).partials;
}

// The partials of the states at epochs, each epoch held: six rows an epoch.
[[nodiscard]] ValueRows epoch_partials(
    const PyFlight& f, std::span< const Tdb > epochs, const std::vector< std::string >& to )
{
    (void)steps_of( f );
    const nb::gil_scoped_release release;
    const KeptPartials kept = partials_flight( f, to, epochs );
    return unwrap_asked( pr::epoch_rows( *kept.setup, *kept.flown, *kept.places ), {}, to ).partials;
}

// Six rows an epoch as n x 6 x columns.
using EpochStack = nb::ndarray< nb::numpy, double, nb::shape< -1, 6, -1 > >;

[[nodiscard]] EpochStack by_epochs( const ValueRows& rows )
{
    const auto count = static_cast< std::size_t >( rows.size() );
    auto values = std::make_unique< double[] >( count ); // NOLINT(*-avoid-c-arrays): the array's buffer
    std::copy_n( rows.data(), count, values.get() );
    // The array owns the buffer through a capsule.
    double* data = values.release();
    const nb::capsule owner{ data, []( void* held ) noexcept { delete[] static_cast< double* >( held ); } }; // NOLINT
    return EpochStack{ data,
                       { static_cast< std::size_t >( rows.rows() ) / 6, 6, static_cast< std::size_t >( rows.cols() ) },
                       owner };
}

[[nodiscard]] Eigen::VectorXd as_vector( const std::vector< double >& values )
{
    return Eigen::Map< const Eigen::VectorXd >( values.data(), static_cast< Eigen::Index >( values.size() ) );
}

[[nodiscard]] ValueRows by_epoch( const std::vector< std::vector< double > >& values, std::size_t epochs )
{
    ValueRows out( static_cast< Eigen::Index >( epochs ), static_cast< Eigen::Index >( values.size() ) );
    for ( std::size_t i = 0; i < values.size(); ++i )
    {
        out.col( static_cast< Eigen::Index >( i ) ) = as_vector( values[i] );
    }
    return out;
}

// One function of each row's values at one epoch.
[[nodiscard]] Eigen::VectorXd firsts( const std::vector< std::vector< double > >& values )
{
    Eigen::VectorXd out( static_cast< Eigen::Index >( values.size() ) );
    for ( std::size_t i = 0; i < values.size(); ++i )
    {
        out( static_cast< Eigen::Index >( i ) ) = values[i].front();
    }
    return out;
}

// Names and their lines from a dictionary, in its order.
struct Named
{
    std::vector< std::string > names{}; // NOLINT(readability-redundant-member-init)
    std::vector< std::string > lines{}; // NOLINT(readability-redundant-member-init)
};

[[nodiscard]] Named named_of( const nb::dict& given )
{
    Named out;
    for ( const auto& [name, line] : given )
    {
        out.names.push_back( nb::cast< std::string >( name ) );
        out.lines.push_back( nb::cast< std::string >( line ) );
    }
    return out;
}

// A crossing's line, and the way it is crossed where the line names one (spec 0042 section 4.9 (8)): ' rising' or
// ' falling' after its value, as an arc's end has it.
struct CrossingLine
{
    std::string line;
    std::optional< bool > rising;
};

[[nodiscard]] CrossingLine crossing_line( std::string_view given )
{
    for ( const auto& [word, rising] :
          { std::pair{ std::string_view{ " rising" }, true }, std::pair{ std::string_view{ " falling" }, false } } )
    {
        if ( given.ends_with( word ) )
        {
            given.remove_suffix( word.size() );
            return { .line = std::string{ given }, .rising = rising };
        }
    }
    return { .line = std::string{ given }, .rising = std::nullopt };
}

// Each line's crossings along the flight, in time order, each named as given.
[[nodiscard]] std::vector< pr::Crossing > crossings_of(
    const PyFlight& f, const std::vector< std::string >& names, const std::vector< std::string >& given, double step,
    double tolerance )
{
    const dyn::TrajectoryFlight& flown = steps_of( f );
    std::vector< std::string > lines;
    std::vector< std::optional< bool > > ways;
    for ( const std::string& line : given )
    {
        CrossingLine one = crossing_line( line );
        lines.push_back( std::move( one.line ) );
        ways.push_back( one.rising );
    }
    std::vector< pr::Crossing > found;
    {
        const nb::gil_scoped_release release;
        const auto described = unwrap_lines(
            pr::flight_functions( numbered( lines ), *f.universe, *f.trajectory, pr::FunctionForm::Crossing ), lines );
        found = unwrap_lines(
            pr::function_crossings(
                *f.universe, *f.trajectory, flown, described, { .step = step, .tolerance = tolerance }, f.models ),
            lines );
    }
    std::erase_if(
        found,
        [&]( const pr::Crossing& c )
        {
            const std::size_t k = number_after( c.function, "f" );
            return k >= 1 && k <= ways.size() && ways[k - 1] && c.rising != *ways[k - 1];
        } );
    for ( pr::Crossing& c : found )
    {
        if ( const std::size_t k = number_after( c.function, "f" ); k >= 1 && k <= names.size() )
        {
            c.function = names[k - 1];
        }
    }
    return found;
}

// ---- propagate (spec 0042 section 4.3)
// -------------------------------------------------------------------------------

// Where a propagated orbit ends: a number of seconds, an epoch, or an arc's end; and as it is given, a text too.
using Until = std::variant< double, Tdb, dyn::EndCondition >;
using GivenUntil = std::variant< double, std::string, Tdb, dyn::EndCondition >;

// A text is an epoch of any scale or an arc's end by its line; one that is neither is a ValueError that says why, as
// an epoch where it begins as a date does and as a line elsewhere (spec 0042 section 4.9 (9)). A fixed duration is its
// number of seconds, so that '6 h' and 21600.0 end at the same epoch (section 4.10 (5)).
[[nodiscard]] Until until_of( GivenUntil given )
{
    const auto* text = std::get_if< std::string >( &given );
    if ( text == nullptr )
    {
        return std::visit(
            []< class T >( T&& v ) -> Until
            {
                if constexpr ( std::same_as< std::remove_cvref_t< T >, std::string > )
                {
                    std::unreachable();
                }
                else
                {
                    return std::forward< T >( v );
                }
            },
            std::move( given ) );
    }
    const auto epoch = parse_epoch_text( *text );
    if ( epoch )
    {
        return engine_epoch< lunorbit::time_frames::TimeScale::TDB >( *epoch );
    }
    auto end = cfg::Line< dyn::EndCondition >::read( *text, cfg::units::time );
    if ( end && end->duration && !end->duration->free )
    {
        return end->duration->value;
    }
    if ( end )
    {
        return std::move( *end );
    }
    const bool date = text->size() > 4 && ( *text )[4] == '-' &&
                      std::ranges::all_of( text->substr( 0, 4 ), []( char c ) { return c >= '0' && c <= '9'; } );
    throw nb::value_error( ( date ? "propagate: until: " + epoch.error()
                                  : std::format(
                                        "propagate: until: '{}' is no arc's end: at {}: {}; or an epoch, or a number "
                                        "of seconds",
                                        *text, end.error().offset + 1, end.error().message ) )
                               .c_str() );
}

// What a propagated orbit starts from: an orbit with its centre and axes, or a state's six numbers.
using Start = std::variant< dyn::OrbitDescription, std::vector< double > >;

// The start as an orbit (spec 0042 section 4.9 (4)): six numbers are about the dynamics' centre along ICRF's axes.
[[nodiscard]] dyn::OrbitDescription start_orbit(
    const dyn::UniverseDescription& universe, const Start& start, const std::optional< std::string >& dynamics )
{
    if ( const auto* orbit = std::get_if< dyn::OrbitDescription >( &start ) )
    {
        return *orbit;
    }
    const lunorbit::Vec6d x = six_numbers( std::get< std::vector< double > >( start ), "propagate: a state" );
    const auto d = dynamics ? std::ranges::find( universe.dynamics, *dynamics, &dyn::UniverseDynamics::name )
                            : universe.dynamics.begin();
    // A dynamics the universe has not is refused where the trajectory is made, with the names.
    return cartesian_orbit( x, d == universe.dynamics.end() ? std::string{} : d->center.name, "icrf" );
}

// The one-arc trajectory of a state: the control point `start` and the arc `name` after it, or the arc and the control
// point `end` after it where it is flown backward (asked for, or the end an epoch before the start's or a negative
// number of seconds).
[[nodiscard]] dyn::TrajectoryDescription orbit_trajectory(
    const dyn::UniverseDescription& universe, const dyn::OrbitDescription& orbit, const Tdb& epoch, const Until& until,
    std::optional< double > mass, const std::optional< std::string >& dynamics,
    const std::optional< std::string >& spacecraft, const std::optional< dyn::ArcThrust >& thrust, bool backward,
    const std::string& name )
{
    const auto refuse = []( const std::string& message )
    { raise( lunorbit::Error{ .component = "python.trajectory", .message = "propagate: " + message } ); };
    if ( !dynamics && universe.dynamics.empty() )
    {
        refuse( "the universe has no dynamics to fly in" );
    }
    const std::string in = dynamics ? *dynamics : universe.dynamics.front().name;
    std::string craft;
    if ( spacecraft )
    {
        craft = *spacecraft;
    }
    else if ( !universe.spacecraft.empty() )
    {
        craft = universe.spacecraft.front().name;
    }

    dyn::EndCondition end;
    if ( const auto* seconds = std::get_if< double >( &until ) )
    {
        if ( !std::isfinite( *seconds ) )
        {
            refuse( std::format( "until {} s is not a time", *seconds ) );
        }
        backward = backward || *seconds < 0.0;
        end.duration = cfg::fixed( std::abs( *seconds ) );
    }
    else if ( const auto* at = std::get_if< Tdb >( &until ) )
    {
        backward = backward || *at < epoch;
        end.epoch = cfg::fixed( *at );
    }
    else
    {
        end = std::get< dyn::EndCondition >( until );
        backward = backward || ( end.epoch && end.epoch->value < epoch );
    }

    // The mass where it acts: with a thrust, and in a dynamics with a term that has one (spec 0026).
    if ( !mass )
    {
        const auto found = std::ranges::find( universe.dynamics, in, &dyn::UniverseDynamics::name );
        const bool acts =
            thrust.has_value() ||
            ( found != universe.dynamics.end() &&
              std::ranges::any_of(
                  found->forces, []( const dyn::ForceDescription& f )
                  { return std::visit( []( const auto& x ) { return requires { x.mass_parameter; }; }, f ); } ) );
        if ( acts )
        {
            refuse( "the mass acts here (a thrust, or a dynamics with drag or radiation pressure): give mass= [kg]" );
        }
    }

    // The control point is the flight's end it is at (spec 0042 section 4.3, part 3).
    dyn::TimelineEntry control{ .name = backward ? "end" : "start",
                                .type = dyn::EntryType::Control,
                                .epoch = cfg::fixed( epoch ),
                                .mass = cfg::fixed( mass.value_or( 1.0 ) ),
                                .orbit = orbit };
    dyn::TimelineEntry arc{ .name = name,
                            .type = dyn::EntryType::Flight,
                            .dynamics = { .name = in },
                            .thrust = thrust,
                            .end = std::move( end ) };
    dyn::TrajectoryDescription t{ .name = name, .spacecraft = { .name = craft }, .timeline = {} };
    if ( backward )
    {
        t.timeline = { std::move( arc ), std::move( control ) };
    }
    else
    {
        t.timeline = { std::move( control ), std::move( arc ) };
    }
    return t;
}

const char* const fly_options_doc =
    "Each arc is flown in its direction in its dynamics, with its law's thrust over the mass, for its duration or "
    "until its event; the chains on `threads` threads (0: the hardware's), the same bits for any number. `dense` (the "
    "default): the flight holds its steps and answers at any epoch within it (state, mass, value, crossings); "
    "without, its arcs' ends alone, three evaluations a step fewer. `rtol` and `atol` are the steps' tolerances and "
    "`max_step` the largest step [s] (None: the tolerances alone; in a field of a high degree they do not see its "
    "small waves between two evaluations: 60 s in a low orbit). With `partials`, each end's and each meeting's "
    "partials by the variables: `device` 'cpu' each arc's nodes on its thread, 'cpu-batch' each dynamics' nodes in "
    "one batch on the host's threads, 'gpu' on the device (a build with CUDA, lunorbit.cuda). What the universe's "
    "files are read into is kept by the universe for the next call.";

void bind_propagate( nb::module_& m )
{
    m.def(
        "propagate",
        []( const UniverseArg& universe, const Start& start, const GivenEpoch& from, GivenUntil given,
            std::optional< double > mass, const std::optional< std::string >& dynamics,
            const std::optional< std::string >& spacecraft, const std::optional< dyn::ArcThrust >& thrust,
            bool backward, const std::string& name, double rtol, double atol, std::optional< double > max_step,
            double event_tolerance, double event_search, std::size_t threads, bool partials, std::size_t nodes,
            const std::string& device, bool dense )
        {
            const dyn::OrbitDescription orbit = start_orbit( *universe, start, dynamics );
            Until until = until_of( std::move( given ) );
            const Tdb epoch = engine_epoch< lunorbit::time_frames::TimeScale::TDB >( from.epoch );
            // A number of seconds is counted in the epoch's own scale, as Python's `epoch + seconds` is: from an
            // epoch of another scale than the dynamics' the flight ends at that epoch (TDB's seconds are not UTC's:
            // 45 microseconds over three days), from one in TDB the arc's end is the duration.
            if ( const auto* seconds = std::get_if< double >( &until );
                 seconds != nullptr && std::isfinite( *seconds ) && from.epoch.scale != Scale::TDB )
            {
                const auto end = shifted( from.epoch, backward ? -std::abs( *seconds ) : *seconds );
                if ( !end )
                {
                    raise(
                        lunorbit::Error{ .component = "python.trajectory", .message = "propagate: " + end.error() } );
                }
                until = engine_epoch< lunorbit::time_frames::TimeScale::TDB >( *end );
            }
            return fly(
                universe,
                orbit_trajectory( *universe, orbit, epoch, until, mass, dynamics, spacecraft, thrust, backward, name ),
                FlyOptions{ .rtol = rtol,
                            .atol = atol,
                            .max_step = largest_step( max_step ),
                            .event_tolerance = event_tolerance,
                            .event_search = event_search,
                            .threads = threads,
                            .partials = partials,
                            .nodes = nodes,
                            .device = device,
                            .dense = dense } );
        },
        "universe"_a, "orbit"_a, "epoch"_a, "until"_a, nb::kw_only(), "mass"_a = nb::none(), "dynamics"_a = nb::none(),
        "spacecraft"_a = nb::none(), "thrust"_a = nb::none(), "backward"_a = false, "name"_a = "orbit",
        "rtol"_a = 1e-12, "atol"_a = 1e-12, "max_step"_a = nb::none(), "event_tolerance"_a = 1e-9,
        "event_search"_a = 100.0 * 86'400.0, "threads"_a = 1, "partials"_a = false, "nodes"_a = 6, "device"_a = "cpu",
        "dense"_a = true,
        "An orbit flown from a state: `orbit` (a Keplerian, Cartesian or asymptote orbit with its centre and axes, or "
        "six numbers, the position [km] and the velocity [km/s] about the dynamics' centre along ICRF's axes) at "
        "`epoch`, until an epoch, for a length (seconds, or a text with its unit, '3 d': to `epoch + seconds`, "
        "counted in the epoch's own scale), or to an arc's end by its line ('apogee', 'Moon.radial_velocity = 0 km/s "
        "rising') or as an EndCondition (its duration is the dynamics', TDB). `mass` [kg] is needed where it acts (a "
        "thrust, a dynamics with drag or radiation pressure); left out elsewhere, 1 kg is flown. `dynamics` and "
        "`spacecraft` are the universe's, its first of each by default (a universe needs a spacecraft only where a "
        "thruster or a mass acts); `thrust` an ArcThrust. `backward` flies back from the state, as an epoch before "
        "the start's or a negative number of seconds does without it. The flight is that of the trajectory it writes, "
        "a control point 'start' and the arc `name`, or flown backward the arc and the control point 'end' "
        "(flight.trajectory), with fly's options." );
}

void bind_flight_ends( nb::module_& m )
{
    nb::class_< dyn::TrajectoryVariable >(
        m, "Variable",
        "A free value, a column of the partials: its path (the key's address), value, bounds and scale in the "
        "internal units (an epoch's as seconds from its value)." )
        .def_ro( "path", &dyn::TrajectoryVariable::path )
        .def_ro( "value", &dyn::TrajectoryVariable::value )
        .def_ro( "min", &dyn::TrajectoryVariable::min )
        .def_ro( "max", &dyn::TrajectoryVariable::max )
        .def_ro( "scale", &dyn::TrajectoryVariable::scale )
        .def_ro( "epoch", &dyn::TrajectoryVariable::epoch, "An epoch's value; None: not an epoch." );
    nb::class_< dyn::FlightEnd >(
        m, "FlightEnd", "An arc's end: its epoch, its state [km, km/s] about its dynamics' centre, its mass [kg]." )
        .def_ro( "epoch", &dyn::FlightEnd::epoch )
        .def_ro( "x", &dyn::FlightEnd::x )
        .def_ro( "mass", &dyn::FlightEnd::mass );
    nb::class_< PyFlownArc >(
        m, "FlownArc",
        "An arc flown: its name, its direction ('forward' or 'backward'), its two ends (start the earlier), the "
        "engine's time on [s] and its switches, `engine` the engine's state at the arc's origin and at each switch "
        "( epoch, on ) in the order flown (empty where it does not switch); with partials, each end's rows ( x, "
        "mass, epoch [s] ) by the variables (8 x n)." )
        .def_ro( "name", &PyFlownArc::name )
        .def_ro( "direction", &PyFlownArc::direction )
        .def_ro( "start", &PyFlownArc::start )
        .def_ro( "end", &PyFlownArc::end )
        .def_ro( "on_time", &PyFlownArc::on_time )
        .def_ro( "switches", &PyFlownArc::switches )
        .def_ro( "engine", &PyFlownArc::engine )
        .def_ro( "start_partials", &PyFlownArc::start_partials )
        .def_ro( "end_partials", &PyFlownArc::end_partials )
        .def(
            "__repr__",
            []( const PyFlownArc& a )
            {
                return std::format(
                    "FlownArc('{}', {}, {} to {})", a.name, a.direction, brief_text( python_epoch( a.start.epoch ) ),
                    brief_text( python_epoch( a.end.epoch ) ) );
            } );
}

// A flight's arcs' names, in their order; and names as one text.
[[nodiscard]] std::vector< std::string > names_of( const PyFlownArcs& a )
{
    std::vector< std::string > names;
    names.reserve( a.arcs.size() );
    for ( const PyFlownArc& arc : a.arcs )
    {
        names.push_back( arc.name );
    }
    return names;
}

[[nodiscard]] std::string comma_joined( const std::vector< std::string >& names )
{
    std::string out;
    for ( const std::string& n : names )
    {
        out += out.empty() ? n : ", " + n;
    }
    return out;
}

// A flight's arc by its number (from the end where negative) and by its name.
[[nodiscard]] const PyFlownArc& arc_at( const PyFlownArcs& a, std::ptrdiff_t k )
{
    const auto n = static_cast< std::ptrdiff_t >( a.arcs.size() );
    const std::ptrdiff_t at = k < 0 ? k + n : k;
    if ( at < 0 || at >= n )
    {
        throw nb::index_error( std::format( "arc {} of {}", k, n ).c_str() );
    }
    return a.arcs[static_cast< std::size_t >( at )];
}

[[nodiscard]] const PyFlownArc& arc_named( const PyFlownArcs& a, std::string_view name )
{
    const auto found = std::ranges::find( a.arcs, name, &PyFlownArc::name );
    if ( found == a.arcs.end() )
    {
        const std::vector< std::string > names = names_of( a );
        throw nb::key_error(
            std::format(
                "no arc named '{}' (flown: {}){}", name, comma_joined( names ), cfg::did_you_mean( name, names ) )
                .c_str() );
    }
    return *found;
}

void bind_flown_arcs( nb::module_& m )
{
    nb::class_< PyFlownArcs >(
        m, "FlownArcs", "A flight's arcs in the timeline's order: by number, or by an arc's name (arcs['raise'])." )
        .def( "__len__", []( const PyFlownArcs& a ) { return a.arcs.size(); } )
        .def( "__getitem__", &arc_at, "index"_a, nb::rv_policy::reference_internal )
        .def( "__getitem__", &arc_named, "name"_a, nb::rv_policy::reference_internal, "The arc of that name." )
        .def(
            "__getitem__",
            []( nb::handle self, const nb::slice& slice )
            {
                // The flight's own arcs, as by number: a slice's arc is the arc its number gives (`is`).
                const auto& a = nb::cast< const PyFlownArcs& >( self );
                const auto [start, stop, step, length] = slice.compute( a.arcs.size() );
                nb::typed< nb::list, PyFlownArc > out;
                for ( std::size_t i = 0; i < length; ++i )
                {
                    const auto at = static_cast< std::size_t >( start + static_cast< Py_ssize_t >( i ) * step );
                    out.append( nb::cast( &a.arcs[at], nb::rv_policy::reference_internal, self ) );
                }
                return out;
            },
            "slice"_a )
        .def(
            "__iter__", []( const PyFlownArcs& a )
            { return nb::make_iterator( nb::type< PyFlownArcs >(), "iterator", a.arcs.begin(), a.arcs.end() ); },
            nb::keep_alive< 0, 1 >() )
        .def(
            "__contains__", []( const PyFlownArcs& a, std::string_view name )
            { return std::ranges::find( a.arcs, name, &PyFlownArc::name ) != a.arcs.end(); }, "name"_a )
        .def(
            "__contains__", []( const PyFlownArcs& /*arcs*/, nb::handle /*other*/ ) { return false; }, "other"_a )
        .def( "names", &names_of, "The arcs' names, in their order." )
        .def(
            "__repr__",
            []( const PyFlownArcs& a ) { return std::format( "FlownArcs({})", comma_joined( names_of( a ) ) ); } );
}

void bind_flight_events( nb::module_& m )
{
    nb::class_< PyMeeting >(
        m, "MeetingGap",
        "A meeting's gaps, the backward side's less the forward side's: epoch [s], position [km], velocity [km/s], "
        "mass [kg]; with partials, their rows ( position, velocity, mass, epoch ) by the variables (8 x n)." )
        .def_ro( "boundary", &PyMeeting::boundary )
        .def_ro( "epoch", &PyMeeting::epoch )
        .def_ro( "position", &PyMeeting::position )
        .def_ro( "velocity", &PyMeeting::velocity )
        .def_ro( "mass", &PyMeeting::mass )
        .def_ro( "partials", &PyMeeting::partials );
    nb::class_< pr::Crossing >(
        m, "Crossing",
        "A function's crossing of its value along a flight: the function as it was asked (its name, or its line), "
        "the flown arc's index, the epoch, rising or falling." )
        .def_ro( "function", &pr::Crossing::function )
        .def_ro( "arc", &pr::Crossing::arc )
        .def_ro( "epoch", &pr::Crossing::epoch )
        .def_ro( "rising", &pr::Crossing::rising )
        .def_prop_ro( "direction", []( const pr::Crossing& c ) { return c.rising ? "rising" : "falling"; } )
        .def(
            "__repr__",
            []( const pr::Crossing& c )
            {
                return std::format(
                    "Crossing({}, arc {}, {}, {})", c.function, c.arc, brief_text( python_epoch( c.epoch ) ),
                    c.rising ? "rising" : "falling" );
            } );
}

void bind_flight_class( nb::module_& m )
{
    // The earliest and the latest of the arcs' ends.
    const auto first_of = []( const PyFlight& f ) -> const dyn::FlightEnd&
    { return std::ranges::min_element( f.arcs.arcs, {}, []( const PyFlownArc& a ) { return a.start.epoch; } )->start; };
    const auto last_of = []( const PyFlight& f ) -> const dyn::FlightEnd&
    { return std::ranges::max_element( f.arcs.arcs, {}, []( const PyFlownArc& a ) { return a.end.epoch; } )->end; };
    const char* const value_doc =
        "A function's value: one of the engine's point functions by its head, as a problem's constraint names it "
        "('Earth.height', 'Earth.inclination(icrf)', 'kiruna.elevation', 'Moon.light'), in its internal unit (an "
        "angle's in ( -pi, pi ]). With `epoch`, at that epoch on the flight (a number) or at each of many (n "
        "numbers); a list of heads gives a column each (k numbers, or n x k), a dictionary of names to heads a "
        "dictionary of the names to those. An epoch at two arcs' boundary is the later arc's, one between two arcs "
        "that meet to within 0.1 s the nearer's end. Without `epoch`, each function at the point of the trajectory "
        "its line names: 'Moon.beta @ llo', 'epoch @ llo since tli.end' (an epoch's seconds from 2000-01-01T00:00:00 "
        "TDB), which a flight without its steps answers too.";
    const char* const crossings_doc =
        "Where a function crosses a value along the flight, in time order: a line, 'Moon.penumbra = 0 rad', a list of "
        "lines, or a dictionary of names to lines (each Crossing's `function` the name, else the line). A line that "
        "ends with 'rising' or 'falling' ('Earth.radial_velocity = 0 km/s rising', the perigees) has the crossings "
        "that way alone. The function is sampled at the stored steps and at most `step` [s] apart, each sign change "
        "refined by Brent's method to `tolerance` [s]; a crossing and its way back within one sample's interval are "
        "not seen.";
    const char* const partials_doc =
        "The partials of what the flight holds against what it was flown from, each by name: an array with a row each "
        "of `of` and a column each of `to`, in the order asked and the internal units. `of`: a point of the "
        "trajectory (a control point's name, 'ARC.start', 'ARC.end', or 'start' and 'end', the flight's own ends "
        "where no control point has the name), six rows, the position and the velocity there about the arc's centre "
        "along ICRF [km, km/s]; a function at a point as `value` takes one ('Earth.semi_major_axis @ raise.end', "
        "'mass @ kick.end'), a row; a list of those, or a dictionary of names to them, their rows one after another; "
        "an epoch, the state's six rows at that epoch held (a flight with its steps); many epochs, n x 6 x columns. "
        "`to`, a name or a list: a control point's name, six columns, its state as a whole (the position and the "
        "velocity it starts the flight with); 'POINT.epoch' [s] and 'POINT.mass' [kg]; a value of the trajectory by "
        "its path as `variables` writes one ('timeline.raise.end', 'spacecraft.sat.thrusters.hall.thrust'), free or "
        "fixed in the document; a parameter of the dynamics ('Cd', or 'DYNAMICS.Cd' where two dynamics have one of "
        "the name). The flight flies its trajectory again with partials for the columns asked, with the options it "
        "was flown with, and keeps that flight for the next call with the same names: `flight.partials( 'end', "
        "to='start' )` is the state transition matrix of a flight of propagate.";
    nb::class_< PyFlight >(
        m, "Flight",
        "A trajectory flown: its arcs, the meetings, the variables, what it was flown from; flown dense, the "
        "spacecraft's state, its mass and any function's value at epochs, and the crossings; its partials by name." )
        .def_prop_ro(
            "universe",
            []( const PyFlight& f )
            {
                nb::object universe = nb::cast( dyn::UniverseDescription{ *f.universe } );
                // The copy keeps what the flight's universe read: asked again, it reads no file.
                const nb::object kept = nb::cast( f.models );
                if ( PyObject_GenericSetAttr( universe.ptr(), nb::str( kept_attribute ).ptr(), kept.ptr() ) != 0 )
                {
                    throw nb::python_error();
                }
                return universe;
            },
            "The universe it was flown in, as it was then (a copy)." )
        .def_prop_ro(
            "trajectory", []( const PyFlight& f ) { return dyn::TrajectoryDescription{ *f.trajectory }; },
            "The trajectory it is the flight of, as it was then (a copy)." )
        .def_ro( "arcs", &PyFlight::arcs, nb::rv_policy::reference_internal, "The arcs, by number or by name." )
        .def_ro( "meetings", &PyFlight::meetings )
        .def_ro( "variables", &PyFlight::variables )
        .def_prop_ro( "start", first_of, "The earliest of its arcs' ends." )
        .def_prop_ro( "end", last_of, "The latest of its arcs' ends." )
        .def_ro( "dense", &PyFlight::dense, "Whether it holds its steps: its answers at epochs and its crossings." )
        .def(
            "__getstate__",
            []( const PyFlight& /*f*/ ) -> nb::object
            {
                throw nb::type_error(
                    "a flight is not pickled: pickle its trajectory and its universe, and fly them again "
                    "(flight.trajectory.fly( flight.universe ), the same bits)" );
            } )
        .def(
            "state",
            []( const PyFlight& f, const Tdb& epoch, const std::optional< std::string >& center, std::string_view axes )
            { return lunorbit::Vec6d{ firsts( state_at( f, center, axes, { &epoch, 1 } ) ) }; }, "epoch"_a,
            nb::kw_only(), "center"_a = nb::none(), "axes"_a = "icrf",
            "The spacecraft's state at an epoch, [x, y, z, vx, vy, vz] in km and km/s, about the body `center` (the "
            "centre of the flight's dynamics where it is left out; needed where its arcs are about several) along "
            "`axes` (icrf, the default, or one of the universe's): the stored steps' state, about another centre "
            "through the universe's ephemerides; in axes that turn, the velocity relative to them. A list or a grid "
            "of epochs gives a row an epoch." )
        .def(
            "state",
            []( const PyFlight& f, const TdbEpochs& epochs, const std::optional< std::string >& center,
                std::string_view axes )
            { return by_epoch( state_at( f, center, axes, epochs.epochs ), epochs.epochs.size() ); },
            "epoch"_a, nb::kw_only(), "center"_a = nb::none(), "axes"_a = "icrf" )
        .def(
            "_states", [first_of]( const PyFlight& f, const std::string& earth, bool seen )
            { return states_of( f, earth, first_of( f ).epoch, seen ); }, "earth"_a, "seen"_a = false )
        .def(
            "mass", []( const PyFlight& f, const Tdb& epoch )
            { return values_at( f, { "mass" }, { &epoch, 1 } ).front().front(); }, "epoch"_a,
            "The spacecraft's mass [kg] at an epoch; a list or a grid of epochs gives an array." )
        .def(
            "mass", []( const PyFlight& f, const TdbEpochs& epochs )
            { return as_vector( values_at( f, { "mass" }, epochs.epochs ).front() ); }, "epoch"_a )
        .def(
            "value", []( const PyFlight& f, const std::string& function, const Tdb& epoch )
            { return values_at( f, { function }, { &epoch, 1 } ).front().front(); }, "function"_a, "epoch"_a,
            value_doc )
        .def(
            "value", []( const PyFlight& f, const std::string& function, const TdbEpochs& epochs )
            { return as_vector( values_at( f, { function }, epochs.epochs ).front() ); }, "function"_a, "epoch"_a )
        .def(
            "value", []( const PyFlight& f, const std::vector< std::string >& function, const Tdb& epoch )
            { return firsts( values_at( f, function, { &epoch, 1 } ) ); }, "function"_a, "epoch"_a )
        .def(
            "value", []( const PyFlight& f, const std::vector< std::string >& function, const TdbEpochs& epochs )
            { return by_epoch( values_at( f, function, epochs.epochs ), epochs.epochs.size() ); }, "function"_a,
            "epoch"_a )
        .def(
            "value",
            []( const PyFlight& f, const nb::dict& function, const Tdb& epoch )
            {
                const Named named = named_of( function );
                const auto values = values_at( f, named.lines, { &epoch, 1 } );
                nb::dict out;
                for ( std::size_t i = 0; i < named.names.size(); ++i )
                {
                    out[nb::cast( named.names[i] )] = values[i].front();
                }
                return out;
            },
            "function"_a, "epoch"_a )
        .def(
            "value",
            []( const PyFlight& f, const nb::dict& function, const TdbEpochs& epochs )
            {
                const Named named = named_of( function );
                const auto values = values_at( f, named.lines, epochs.epochs );
                nb::dict out;
                for ( std::size_t i = 0; i < named.names.size(); ++i )
                {
                    out[nb::cast( named.names[i] )] = nb::cast( as_vector( values[i] ) );
                }
                return out;
            },
            "function"_a, "epoch"_a )
        .def(
            "value", []( const PyFlight& f, const std::string& function )
            { return values_at_points( f, { function } ).front(); }, "function"_a )
        .def(
            "value", []( const PyFlight& f, const std::vector< std::string >& function )
            { return as_vector( values_at_points( f, function ) ); }, "function"_a )
        .def(
            "value",
            []( const PyFlight& f, const nb::dict& function )
            {
                const Named named = named_of( function );
                const std::vector< double > values = values_at_points( f, named.lines );
                nb::dict out;
                for ( std::size_t i = 0; i < named.names.size(); ++i )
                {
                    out[nb::cast( named.names[i] )] = values[i];
                }
                return out;
            },
            "function"_a )
        .def(
            "crossings", []( const PyFlight& f, const std::string& line, double step, double tolerance )
            { return crossings_of( f, { line }, { line }, step, tolerance ); }, "line"_a, nb::kw_only(),
            "step"_a = 300.0, "tolerance"_a = 1e-3, crossings_doc )
        .def(
            "crossings", []( const PyFlight& f, const std::vector< std::string >& line, double step, double tolerance )
            { return crossings_of( f, line, line, step, tolerance ); }, "line"_a, nb::kw_only(), "step"_a = 300.0,
            "tolerance"_a = 1e-3 )
        .def(
            "crossings",
            []( const PyFlight& f, const nb::dict& line, double step, double tolerance )
            {
                const Named named = named_of( line );
                return crossings_of( f, named.names, named.lines, step, tolerance );
            },
            "line"_a, nb::kw_only(), "step"_a = 300.0, "tolerance"_a = 1e-3 )
        .def(
            "intervals", &intervals_at, "condition"_a, nb::kw_only(), "step"_a = 300.0, "tolerance"_a = 1e-3,
            "The times within the flight when a condition holds, an interval set: a function within a range, written "
            "as a constraint's line without its place, 'Earth.light >= 0.5', 'kiruna.elevation >= 10 deg', "
            "'Earth.height in (300 km, 400 km)'. The function is sampled at the stored steps and at most `step` [s] "
            "apart, each change refined to `tolerance` [s]: a condition that holds, or fails, for less than a "
            "sample's interval can be missed. An angle with one bound holds within half a turn of it "
            "('Earth.true_anomaly >= 0 deg': from the perigee to the apogee). Arcs that join end to start are one "
            "run: an interval goes on across their boundary." )
        .def(
            "partials",
            []( const PyFlight& f, const std::string& of, const Names& to )
            {
                // An epoch's text is an epoch: no point's name and no function's line reads as one.
                if ( const auto epoch = parse_epoch_text( of ); epoch && !of.contains( '@' ) )
                {
                    const Tdb at = engine_epoch< lunorbit::time_frames::TimeScale::TDB >( *epoch );
                    return epoch_partials( f, { &at, 1 }, asked_names( to ) );
                }
                return point_partials( f, { of }, asked_names( to ) );
            },
            "of"_a, "to"_a, partials_doc )
        .def(
            "partials",
            []( const PyFlight& f, const std::vector< std::string >& of, const Names& to )
            {
                // Epochs' texts are epochs (convention 2): the epochs' overload takes them.
                const auto epoch = []( const std::string& s ) { return !s.contains( '@' ) && parse_epoch_text( s ); };
                if ( !of.empty() && std::ranges::all_of( of, epoch ) )
                {
                    throw nb::next_overload();
                }
                return point_partials( f, of, asked_names( to ) );
            },
            "of"_a, "to"_a )
        .def(
            "partials", []( const PyFlight& f, const nb::dict& of, const Names& to )
            { return point_partials( f, named_of( of ).lines, asked_names( to ) ); }, "of"_a, "to"_a )
        .def(
            "partials", []( const PyFlight& f, const Tdb& of, const Names& to )
            { return epoch_partials( f, { &of, 1 }, asked_names( to ) ); }, "of"_a, "to"_a )
        .def(
            "partials", []( const PyFlight& f, const TdbEpochs& of, const Names& to )
            { return by_epochs( epoch_partials( f, of.epochs, asked_names( to ) ) ); }, "of"_a, "to"_a )
        .def_prop_ro(
            "_partials_flights",
            []( const PyFlight& f )
            {
                const std::scoped_lock lock{ f.asked->mutex };
                return f.asked->flights;
            },
            "How many flights with partials `partials` has flown (the tests')." )
        .def_prop_ro(
            "span", []( const PyFlight& f ) { return engine_intervals( pr::flight_span( *f.flown ) ); },
            "The times the flight covers, an interval set: an interval for each run of arcs that join end to start "
            "(two arcs that meet to within 0.1 s join). `flight.span - flight.intervals( ... )` is when a condition "
            "does not hold." )
        .def(
            "__repr__",
            [first_of, last_of]( const PyFlight& f )
            {
                return std::format(
                    "Flight('{}', {} arc{}, {} to {}{})", f.trajectory->name, f.arcs.arcs.size(),
                    f.arcs.arcs.size() == 1 ? "" : "s", brief_text( python_epoch( first_of( f ).epoch ) ),
                    brief_text( python_epoch( last_of( f ).epoch ) ), f.dense ? "" : ", its ends alone" );
            } );
}

void bind_trajectory_methods( nb::class_< dyn::TrajectoryDescription >& trajectory )
{
    using T = dyn::TrajectoryDescription;
    trajectory
        .def(
            "variables", []( const T& t, const dyn::UniverseDescription& universe )
            { return dyn::trajectory_variables( universe, t ); }, "universe"_a,
            "Its free values in the document's order, then the thrusters' an arc uses: the partials' columns." )
        .def(
            "with_values",
            []( const T& t, const UniverseArg& from, const nb::dict& values )
            {
                const dyn::UniverseDescription& universe = *from;
                const std::vector< dyn::TrajectoryVariable > variables = dyn::trajectory_variables( universe, t );
                std::vector< double > x;
                x.reserve( variables.size() );
                for ( const dyn::TrajectoryVariable& v : variables )
                {
                    x.push_back( v.value );
                }
                for ( const auto& [key, value] : values )
                {
                    const auto path = nb::cast< std::string >( key );
                    const auto at = std::ranges::find( variables, path, &dyn::TrajectoryVariable::path );
                    if ( at == variables.end() )
                    {
                        throw nb::value_error( std::format( "with_values: no free value at '{}'", path ).c_str() );
                    }
                    x[static_cast< std::size_t >( at - variables.begin() )] =
                        at->epoch ? ( nb::cast< Tdb >( value ) - *at->epoch ).to_seconds()
                                  : nb::cast< double >( value );
                }
                auto moved = unwrap( dyn::with_values( universe, t, x ) );
                return std::pair{ UniverseOut{ .description = std::move( moved.universe ), .kept = from.kept },
                                  std::move( moved.trajectory ) };
            },
            "universe"_a, "values"_a,
            "The universe and the trajectory with free values set by their paths (variables), a number in its "
            "internal unit or an Epoch; the others keep theirs. The universe shares what the given one keeps." )
        .def(
            "fly",
            []( const T& t, const UniverseArg& universe, double rtol, double atol, std::optional< double > max_step,
                double event_tolerance, double event_search, std::size_t threads, bool partials, std::size_t nodes,
                const std::string& device, bool dense )
            {
                return fly(
                    universe, t,
                    FlyOptions{ .rtol = rtol,
                                .atol = atol,
                                .max_step = largest_step( max_step ),
                                .event_tolerance = event_tolerance,
                                .event_search = event_search,
                                .threads = threads,
                                .partials = partials,
                                .nodes = nodes,
                                .device = device,
                                .dense = dense } );
            },
            "universe"_a, nb::kw_only(), "rtol"_a = 1e-12, "atol"_a = 1e-12, "max_step"_a = nb::none(),
            "event_tolerance"_a = 1e-9, "event_search"_a = 100.0 * 86'400.0, "threads"_a = 1, "partials"_a = false,
            "nodes"_a = 6, "device"_a = "cpu", "dense"_a = true,
            keep( std::string{ "The trajectory flown in a universe: its Flight. " } + fly_options_doc ) );
}

// ---- the problem, the scenario and the solve (spec 0032 increment 4.8) ---------------------------------------------

void bind_flight( nb::module_& m, nb::class_< dyn::TrajectoryDescription >& trajectory )
{
    bind_flight_ends( m );
    bind_flown_arcs( m );
    bind_flight_events( m );
    bind_flight_class( m );
    bind_trajectory_methods( trajectory );
    bind_propagate( m );
}

void bind_points( nb::module_& m )
{
    nb::class_< pr::ArcPoint >(
        m, "ArcPoint",
        "A point of the trajectory: an arc's start or end, ArcPoint('raise', 'end') or its line "
        "ArcPoint('raise.end'); or a control point, by its name, ArcPoint('slot'). A string where an ArcPoint is "
        "expected is read as its line." )
        .def(
            "__init__",
            []( pr::ArcPoint* self, const std::string& arc, std::optional< pr::ArcEnd > end )
            {
                new ( self ) pr::ArcPoint{ end ? pr::ArcPoint{ .arc = { .name = arc }, .end = *end }
                                               : from_line< pr::ArcPoint >( "ArcPoint", arc ) };
            },
            "arc"_a, "end"_a = nb::none() )
        .def_prop_rw(
            "arc", []( const pr::ArcPoint& p ) { return p.arc; },
            []( pr::ArcPoint& p, cfg::Ref< dyn::TimelineEntry > arc ) { p.arc = std::move( arc ); } )
        .def_rw( "end", &pr::ArcPoint::end )
        .def( "__eq__", []( const pr::ArcPoint& a, const pr::ArcPoint& b ) { return cfg::same( a, b ); } )
        .def( "__copy__", []( const pr::ArcPoint& p ) { return p; } )
        .def(
            "__deepcopy__", []( const pr::ArcPoint& p, const nb::handle& /*memo*/ ) { return p; }, "memo"_a )
        .def( "__getstate__", []( const pr::ArcPoint& p ) { return line_of( p ).value_or( "" ); } )
        .def(
            "__setstate__", []( pr::ArcPoint& self, const std::string& line )
            { new ( &self ) pr::ArcPoint{ from_line< pr::ArcPoint >( "ArcPoint", line ) }; } )
        .def(
            "__repr__",
            []( const pr::ArcPoint& p ) { return std::format( "ArcPoint('{}')", line_of( p ).value_or( "" ) ); } );
    nb::implicitly_convertible< std::string, pr::ArcPoint >();

    using O = pr::ObjectiveDescription;
    nb::class_< O > objective(
        m, "Objective",
        "The objective: a function at a point, minimised or maximised, or delta_v without a point, the sum over the "
        "impulses; its scale in the function's internal unit (None: the solver's objective_scale)." );
    bind_copies( objective );
    objective
        .def(
            "__init__",
            []( O* self, pr::Goal goal, pr::PointFunction function, std::optional< pr::ArcPoint > at,
                std::optional< cfg::Ref< dyn::UniverseBody > > body,
                std::optional< cfg::Ref< dyn::UniverseAxes > > axes, bool mean, std::optional< double > scale,
                std::optional< cfg::Ref< dyn::UniverseStation > > station )
            {
                new ( self ) O{ .goal = goal,
                                .function = function,
                                .body = std::move( body ),
                                .station = std::move( station ),
                                .axes = std::move( axes ),
                                .mean = mean,
                                .at = std::move( at ),
                                .scale = scale };
            },
            "goal"_a, "function"_a, "at"_a = nb::none(), "body"_a = nb::none(), "axes"_a = nb::none(), "mean"_a = false,
            "scale"_a = nb::none(), "station"_a = nb::none() )
        .def_static(
            "from_line", []( const std::string& text ) { return from_line< O >( "Objective", text ); }, "text"_a,
            "The objective from its line, GOAL FUNCTION @ ARC.start|end or @ CONTROL, or 'minimise delta_v'." )
        .def(
            "line", []( const O& o ) { return line_of( o ); },
            "Its line in the internal units; None where only the long form says it." )
        .def_rw( "goal", &O::goal )
        .def_rw( "function", &O::function )
        .def_prop_rw(
            "body", []( const O& o ) { return o.body; },
            []( O& o, std::optional< cfg::Ref< dyn::UniverseBody > > body ) { o.body = std::move( body ); } )
        .def_prop_rw(
            "station", []( const O& o ) { return o.station; },
            []( O& o, std::optional< cfg::Ref< dyn::UniverseStation > > station )
            { o.station = std::move( station ); } )
        .def_prop_rw(
            "axes", []( const O& o ) { return o.axes; },
            []( O& o, std::optional< cfg::Ref< dyn::UniverseAxes > > axes ) { o.axes = std::move( axes ); } )
        .def_rw( "mean", &O::mean )
        .def_prop_rw(
            "at", []( const O& o ) { return o.at; },
            []( O& o, std::optional< pr::ArcPoint > at ) { o.at = std::move( at ); } )
        .def_rw( "scale", &O::scale )
        .def( "__eq__", []( const O& a, const O& b ) { return cfg::same( a, b ); } )
        .def( "copy", []( const O& o ) { return O{ o }; } )
        .def(
            "__repr__",
            []( const O& o )
            {
                const auto line = line_of( o );
                return line ? std::format( "Objective.from_line('{}')", *line ) : std::string{ "Objective(...)" };
            } );
}

void bind_problem( nb::module_& m )
{
    using C = pr::ConstraintDescription;
    auto constraint = bind_described< C >( m, "Constraint" );
    constraint
        .def_static(
            "from_line",
            []( const std::string& name, const std::string& text )
            {
                C c = from_line< C >( "Constraint", text );
                c.name = name;
                return c;
            },
            "name"_a, "text"_a,
            "A constraint from its line, FUNCTION RELATION PLACE [| TOLERANCE], its values read in the units written." )
        .def(
            "line", []( const C& c ) { return line_of( c ); },
            "Its line in the internal units; None where only the long form says it." );
    auto constraints = nb::bind_vector< std::vector< C >, nb::rv_policy::reference_internal >( m, "ConstraintList" );
    bind_names( constraints, "constraint" );
    bind_described< pr::MatchingDescription >( m, "Matching" );
    nb::bind_vector< std::vector< pr::MatchingDescription >, nb::rv_policy::reference_internal >( m, "MatchingList" );
    bind_described< pr::SolverDescription >( m, "Solver" );
    using P = pr::ProblemDescription;
    bind_described< P >( m, "Problem" )
        .def_static(
            "load",
            []( const std::filesystem::path& path, const dyn::UniverseDescription& universe,
                const dyn::TrajectoryDescription& t ) { return unwrap_all( pr::load_problem( path, universe, t ) ); },
            "path"_a, "universe"_a, "trajectory"_a,
            "The problem of a file, read with its universe and its trajectory (their names), every error collected "
            "(lunorbit.Error, one a line)." )
        .def_static(
            "read",
            []( std::string_view text, const dyn::UniverseDescription& universe, const dyn::TrajectoryDescription& t,
                std::string_view file ) { return unwrap_all( pr::read_problem( text, universe, t, file ) ); },
            "text"_a, "universe"_a, "trajectory"_a, nb::kw_only(), "file"_a = "",
            "A problem from YAML text, read with its universe and its trajectory (their names), every error "
            "collected; `file` names it in the errors." )
        .def(
            "write", []( const P& problem ) { return pr::write_problem( problem ); },
            "Its document: block-style YAML that read reads back to the same problem." )
        .def(
            "save", []( const P& problem, const std::filesystem::path& path )
            { save_document( pr::write_problem( problem ), path, "python.problem" ); }, "path"_a,
            "Its document written to a file (see write)." )
        .def_static( "schema", &pr::problem_schema, "The JSON Schema of problem documents." )
        .def(
            "check",
            []( const P& problem, const dyn::UniverseDescription& universe, const dyn::TrajectoryDescription& t )
            {
                std::vector< std::string > out;
                for ( const lunorbit::Error& e : pr::check_problem( problem, t, universe ) )
                {
                    out.push_back( std::format( "{}", e ) );
                }
                return out;
            },
            "universe"_a, "trajectory"_a,
            "Every rule and reference broken against that universe and trajectory, one message each; empty: it can be "
            "solved." );
}

// A scenario's Python object: the document, and what its universe's files are read into (universe.hpp), which the
// universe it shows and its solutions share (spec 0042 section 4.5).
struct PyScenario
{
    pr::Scenario scenario{};
    KeptModels kept{ std::make_shared< dyn::FlightModels >() };
};

// A scenario's universe as its Python object: the member itself (a change through it changes the scenario), with
// what the scenario keeps.
[[nodiscard]] nb::object shown_universe( nb::handle owner, dyn::UniverseDescription& universe, const KeptModels& kept )
{
    nb::object shown = nb::cast( &universe, nb::rv_policy::reference_internal, owner );
    share_kept( shown, kept );
    return shown;
}

constexpr const char* universe_getter = "def universe(self, /) -> lunorbit._lunorbit.universe.Universe";

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct PySolution
{
    PyScenario scenario{};
    std::vector< dyn::TrajectoryVariable > variables{};
    std::string stop{};
    bool converged{ false };
    bool met{ false };
    int iterations{ 0 };
    int evaluations{ 0 };
    std::vector< pr::SqpIteration > history{};
    std::optional< double > objective{};
    std::vector< pr::SolvedRow > rows{};
    Eigen::MatrixXd jacobian{};
    int place_rounds{ 0 };
    std::optional< pr::PlaceExcursion > excursion{};
};
// NOLINTEND(readability-redundant-member-init)

[[nodiscard]] PySolution convert( pr::ScenarioSolution s, PyScenario answer )
{
    return PySolution{ .scenario = std::move( answer ),
                       .variables = std::move( s.variables ),
                       .stop = std::string{ pr::stop_name( s.stop ) },
                       .converged = s.converged,
                       .met = s.met,
                       .iterations = s.iterations,
                       .evaluations = s.evaluations,
                       .history = std::move( s.history ),
                       .objective = s.objective,
                       .rows = std::move( s.rows ),
                       .jacobian = std::move( s.jacobian ),
                       .place_rounds = s.place_rounds,
                       .excursion = std::move( s.excursion ) };
}

// A Python callable as the solver's report of each iteration, the GIL taken for each call (the solve runs without
// it); none: quiet.
[[nodiscard]] std::function< void( const pr::SqpIteration& ) > reporter( const std::optional< nb::callable >& progress )
{
    if ( !progress )
    {
        return {};
    }
    return [&f = *progress]( const pr::SqpIteration& it )
    {
        const nb::gil_scoped_acquire gil;
        f( it );
    };
}

struct SolveArguments
{
    double rtol{ 1e-12 };
    double atol{ 1e-12 };
    double max_step{ 0.0 }; // [s]; 0: no limit
    double event_tolerance{ 1e-9 };
    double event_search{ 100.0 * 86'400.0 };
    std::size_t threads{ 1 };
    std::size_t nodes{ 6 };
    std::string device{ "cpu" };
    std::shared_ptr< dyn::FlightModels > models;
};

[[nodiscard]] pr::SolveSettings solve_settings(
    const SolveArguments& a, const std::optional< nb::callable >& progress, std::vector< pr::LinearRow > linear )
{
    return pr::SolveSettings{ .flight = { .options = { .rtol = a.rtol,
                                                       .atol = a.atol,
                                                       .h_max = a.max_step,
                                                       .event_tolerance = a.event_tolerance },
                                          .threads = a.threads,
                                          .event_search = a.event_search,
                                          .nodes = a.nodes,
                                          .batch = batches( a.device, a.threads ),
                                          .models = a.models },
                              .progress = reporter( progress ),
                              .linear = std::move( linear ) };
}

constexpr const char* solve_doc =
    "The problem solved: the trajectory's free values the unknowns, the rows and the objective from flights with "
    "their partials, LUNOPT's sparse SQP on quasi-Newton updates, rounds of places where a constraint over an arc "
    "leaves its range. The flights as a trajectory's fly (`rtol`, `atol`, `max_step`, `event_tolerance`, "
    "`event_search`, `threads`, `nodes`, `device`); `progress`, where given, is called with each SqpIteration as it "
    "ends; `linear`, "
    "LinearRows on the unknowns held beside the problem's rows (a driver's, such as pseudo-arclength continuation's "
    "step). What the universe's files are read into is the universe's to keep, and the answer's universe shares it. "
    "Without the GIL.";

// fly() of what holds a trajectory and its universe (spec 0042 section 4.10 (3)): `scenario_of` a PyScenario.
template< class C, class ScenarioOf >
void bind_scenario_fly( nb::class_< C >& c, ScenarioOf scenario_of, const char* doc )
{
    c.def(
        "fly",
        [scenario_of](
            const C& self, double rtol, double atol, std::optional< double > max_step, double event_tolerance,
            double event_search, std::size_t threads, bool partials, std::size_t nodes, const std::string& device,
            bool dense )
        {
            const PyScenario& s = scenario_of( self );
            return fly(
                UniverseArg{ .description = &s.scenario.universe, .kept = s.kept }, s.scenario.trajectory,
                FlyOptions{ .rtol = rtol,
                            .atol = atol,
                            .max_step = largest_step( max_step ),
                            .event_tolerance = event_tolerance,
                            .event_search = event_search,
                            .threads = threads,
                            .partials = partials,
                            .nodes = nodes,
                            .device = device,
                            .dense = dense } );
        },
        nb::kw_only(), "rtol"_a = 1e-12, "atol"_a = 1e-12, "max_step"_a = nb::none(), "event_tolerance"_a = 1e-9,
        "event_search"_a = 100.0 * 86'400.0, "threads"_a = 1, "partials"_a = false, "nodes"_a = 6, "device"_a = "cpu",
        "dense"_a = true, keep( std::string{ doc } + fly_options_doc ) );
}

// After the classes its solve's signature names (LinearRow, Solution).
void bind_scenario_document( nb::module_& m )
{
    nb::class_< PyScenario > scenario(
        m, "Scenario",
        "A scenario: a universe, a trajectory and an optional problem. The universe and the trajectory are members (a "
        "change through them changes the scenario); the problem is a copy, assigned back to change it. A scenario "
        "read keeps the texts it was read from, so that write writes a value unchanged as read and a changed one in "
        "its units as read." );
    scenario
        .def(
            "__init__",
            []( PyScenario* self, const UniverseArg& universe, dyn::TrajectoryDescription trajectory,
                std::optional< pr::ProblemDescription > problem )
            {
                new ( self ) PyScenario{ .scenario = { .universe = *universe,
                                                       .trajectory = std::move( trajectory ),
                                                       .problem = std::move( problem ),
                                                       .texts = {} },
                                         .kept = universe.kept };
            },
            "universe"_a, "trajectory"_a, "problem"_a = nb::none() )
        .def_static(
            "load",
            []( const std::filesystem::path& path )
            {
                const nb::gil_scoped_release release;
                return PyScenario{ .scenario = unwrap_all( pr::load_scenario( path ) ) };
            },
            "path"_a,
            "The scenario of a file, its parts' paths relative to its directory, every error collected and each "
            "located in its own file (lunorbit.Error, one a line)." )
        .def_static(
            "read",
            []( std::string_view text, std::string_view file )
            {
                const nb::gil_scoped_release release;
                return PyScenario{ .scenario = unwrap_all( pr::read_scenario( text, file ) ) };
            },
            "text"_a, nb::kw_only(), "file"_a = "",
            "A scenario from YAML text, its parts read in order, every error collected; `file` names the scenario, "
            "and its directory is where the parts' paths start." )
        .def(
            "write", []( const PyScenario& s ) { return pr::write_scenario( s.scenario ); },
            "Its document with the three parts in place, which read reads back to the same descriptions." )
        .def(
            "save", []( const PyScenario& s, const std::filesystem::path& path )
            { save_document( pr::write_scenario( s.scenario ), path, "python.problem" ); }, "path"_a,
            "Its document written to a file (see write)." )
        .def_static( "schema", &pr::scenario_schema, "The JSON Schema of scenario documents." )
        .def_prop_rw(
            "universe",
            []( nb::handle self )
            {
                auto& s = nb::cast< PyScenario& >( self );
                return shown_universe( self, s.scenario.universe, s.kept );
            },
            []( PyScenario& s, const UniverseArg& universe )
            {
                s.scenario.universe = *universe;
                s.kept = universe.kept;
            },
            nb::for_getter( nb::sig( universe_getter ) ) )
        .def_prop_rw(
            "trajectory", []( PyScenario& s ) -> dyn::TrajectoryDescription& { return s.scenario.trajectory; },
            []( PyScenario& s, dyn::TrajectoryDescription t ) { s.scenario.trajectory = std::move( t ); },
            nb::rv_policy::reference_internal )
        .def_prop_rw(
            "problem", []( const PyScenario& s ) { return s.scenario.problem; },
            []( PyScenario& s, std::optional< pr::ProblemDescription > p ) { s.scenario.problem = std::move( p ); } )
        .def(
            "variables", []( const PyScenario& s ) { return pr::variables( s.scenario ); },
            "Its free values in the document's order: path, value, bounds and scale, before anything runs." )
        .def(
            "solve",
            []( const PyScenario& s, double rtol, double atol, std::optional< double > max_step, double event_tolerance,
                double event_search, std::size_t threads, std::size_t nodes, const std::string& device,
                const std::optional< nb::callable >& progress, std::vector< pr::LinearRow > linear )
            {
                const pr::SolveSettings settings = solve_settings(
                    { .rtol = rtol,
                      .atol = atol,
                      .max_step = largest_step( max_step ),
                      .event_tolerance = event_tolerance,
                      .event_search = event_search,
                      .threads = threads,
                      .nodes = nodes,
                      .device = device,
                      .models = s.kept },
                    progress, std::move( linear ) );
                const nb::gil_scoped_release release;
                pr::ScenarioSolution solved = unwrap_all( pr::solve( s.scenario, settings ) );
                pr::Scenario answer = pr::solved_scenario( s.scenario, solved );
                return convert( std::move( solved ), PyScenario{ .scenario = std::move( answer ), .kept = s.kept } );
            },
            nb::kw_only(), "rtol"_a = 1e-12, "atol"_a = 1e-12, "max_step"_a = nb::none(), "event_tolerance"_a = 1e-9,
            "event_search"_a = 100.0 * 86'400.0, "threads"_a = 1, "nodes"_a = 6, "device"_a = "cpu",
            "progress"_a = nb::none(), "linear"_a = std::vector< pr::LinearRow >{},
            keep(
                std::string{ "The scenario solved, as lunorbit.solve solves its three parts; the answer's scenario "
                             "keeps the texts this one was read from. " } +
                solve_doc ) )
        .def( "copy", []( const PyScenario& s ) { return PyScenario{ s }; } )
        .def( "__copy__", []( const PyScenario& s ) { return PyScenario{ s }; } )
        .def(
            "__deepcopy__", []( const PyScenario& s, const nb::handle& /*memo*/ ) { return PyScenario{ s }; },
            "memo"_a )
        .def(
            "__getstate__",
            []( const PyScenario& s )
            {
                const pr::Scenario& d = s.scenario;
                return nb::make_tuple(
                    to_python( cfg::write( d.universe ) ), to_python( cfg::write( d.trajectory ) ),
                    d.problem ? nb::object( to_python( cfg::write( *d.problem ) ) ) : nb::none() );
            } )
        .def(
            "__setstate__",
            []( PyScenario& self, const nb::tuple& state )
            {
                // The texts it was read from are not carried: its values are written in the internal units.
                pr::Scenario s{ .universe = from_document< dyn::UniverseDescription >( state[0] ),
                                .trajectory = from_document< dyn::TrajectoryDescription >( state[1] ),
                                .problem = {},
                                .texts = {} };
                if ( !state[2].is_none() )
                {
                    s.problem = from_document< pr::ProblemDescription >( state[2] );
                }
                new ( &self ) PyScenario{ .scenario = std::move( s ) };
            } )
        .def(
            "__repr__",
            []( const PyScenario& s )
            {
                return std::format(
                    "Scenario(universe='{}', trajectory='{}', problem={})", s.scenario.universe.name,
                    s.scenario.trajectory.name,
                    s.scenario.problem ? std::format( "'{}'", s.scenario.problem->name ) : std::string{ "None" } );
            } );
    bind_scenario_fly(
        scenario, std::identity{}, "Its trajectory flown in its universe, its problem left aside: its Flight. " );
}

void bind_linear( nb::module_& m )
{
    nb::class_< pr::LinearTerm >(
        m, "LinearTerm",
        "A term of a linear row: an unknown by its path (Solution.variables, Scenario.variables), its "
        "coefficient and its reference value, the value in the unknown's internal unit." )
        .def(
            "__init__",
            []( pr::LinearTerm* t, std::string path, double coefficient, double reference )
            {
                new ( t )
                    pr::LinearTerm{ .path = std::move( path ), .coefficient = coefficient, .reference = reference };
            },
            "path"_a, "coefficient"_a, "reference"_a = 0.0 )
        .def_rw( "path", &pr::LinearTerm::path )
        .def_rw( "coefficient", &pr::LinearTerm::coefficient )
        .def_rw( "reference", &pr::LinearTerm::reference )
        .def(
            "__repr__", []( const pr::LinearTerm& t )
            { return std::format( "LinearTerm('{}', {}, reference={})", t.path, t.coefficient, t.reference ); } );
    nb::class_< pr::LinearRow >(
        m, "LinearRow",
        "A linear row on the unknowns: sum_k c_k ( u_k - u0_k ) = value within its tolerance, held beside the "
        "problem's rows by solve( ..., linear= ) and last in the solution's rows and Jacobian. A driver's row, not a "
        "mission's: pseudo-arclength continuation's step along a family's tangent." )
        .def(
            "__init__",
            []( pr::LinearRow* r, std::string name, std::vector< pr::LinearTerm > terms, double value,
                double tolerance )
            {
                new ( r ) pr::LinearRow{
                    .name = std::move( name ), .terms = std::move( terms ), .value = value, .tolerance = tolerance
                };
            },
            "name"_a, "terms"_a, "value"_a = 0.0, "tolerance"_a = 1e-9 )
        .def_rw( "name", &pr::LinearRow::name )
        .def_prop_rw(
            "terms", []( const pr::LinearRow& r ) { return r.terms; },
            []( pr::LinearRow& r, std::vector< pr::LinearTerm > terms ) { r.terms = std::move( terms ); } )
        .def_rw( "value", &pr::LinearRow::value )
        .def_rw( "tolerance", &pr::LinearRow::tolerance )
        .def(
            "__repr__", []( const pr::LinearRow& r )
            { return std::format( "LinearRow('{}', {} terms, value={})", r.name, r.terms.size(), r.value ); } );
}

void bind_solve( nb::module_& m )
{
    bind_linear( m );
    nb::class_< pr::SolvedRow >(
        m, "SolvedRow",
        "A row at the answer: its name (constraints.NAME, NAME[k] at a place, a meeting's), its value and bounds in "
        "the function's internal unit, its tolerance, and its violation in tolerances (0 within its bounds)." )
        .def_ro( "name", &pr::SolvedRow::name )
        .def_ro( "value", &pr::SolvedRow::value )
        .def_ro( "lower", &pr::SolvedRow::lower )
        .def_ro( "upper", &pr::SolvedRow::upper )
        .def_ro( "tolerance", &pr::SolvedRow::tolerance )
        .def_ro( "violation", &pr::SolvedRow::violation )
        .def(
            "__repr__", []( const pr::SolvedRow& r )
            { return std::format( "SolvedRow('{}', value={}, violation={})", r.name, r.value, r.violation ); } );
    nb::class_< pr::PlaceExcursion >(
        m, "PlaceExcursion",
        "The largest excursion sampled between a constraint's places over an arc: the constraint (constraints.NAME), "
        "its share of the arc's time, the function's value there and its excess in tolerances." )
        .def_ro( "name", &pr::PlaceExcursion::name )
        .def_ro( "share", &pr::PlaceExcursion::share )
        .def_ro( "value", &pr::PlaceExcursion::value )
        .def_ro( "excess", &pr::PlaceExcursion::excess );
    // The solution's class before the scenario's, whose solve gives one, and its members after, as `scenario` is one.
    nb::class_< PySolution > solution(
        m, "Solution",
        "A solved scenario: the descriptions at the answer, its variables there, why the solver stopped, the "
        "iterations and the history over the rounds, the objective's function at its point, each row by name (the "
        "linear rows last), the rows' Jacobian by the variables there (`jacobian`, a row each of `rows`, a column each "
        "of `variables`, internal units), the rounds that added places and the largest excursion left between the "
        "places; `scenario` the answer with the solved scenario's problem and texts, to write. The answer's universe "
        "shares what the solved one keeps of its files, so a flight of the answer reads none again." );
    bind_scenario_document( m );
    bind_scenario_fly(
        solution, []( const PySolution& s ) -> const PyScenario& { return s.scenario; },
        "The answer's trajectory flown in its universe: its Flight. " );
    solution
        .def_prop_ro(
            "universe",
            []( nb::handle self )
            {
                auto& s = nb::cast< PySolution& >( self );
                return shown_universe( self, s.scenario.scenario.universe, s.scenario.kept );
            },
            nb::sig( universe_getter ) )
        .def_prop_ro(
            "trajectory", []( const PySolution& s ) -> const dyn::TrajectoryDescription&
            { return s.scenario.scenario.trajectory; }, nb::rv_policy::reference_internal )
        .def_ro( "scenario", &PySolution::scenario )
        .def_ro( "variables", &PySolution::variables )
        .def_ro( "stop", &PySolution::stop )
        .def_ro( "converged", &PySolution::converged )
        .def_ro( "met", &PySolution::met )
        .def_ro( "iterations", &PySolution::iterations )
        .def_ro( "evaluations", &PySolution::evaluations )
        .def_ro( "history", &PySolution::history )
        .def_ro( "objective", &PySolution::objective )
        .def_ro( "rows", &PySolution::rows )
        .def_prop_ro(
            "jacobian", []( const PySolution& s ) -> Eigen::MatrixXd { return s.jacobian; },
            "The rows' partials by the variables at the answer: a row each of `rows`, a column each of `variables`, "
            "in their internal units." )
        .def_ro( "place_rounds", &PySolution::place_rounds )
        .def_ro( "excursion", &PySolution::excursion )
        .def(
            "row",
            []( const PySolution& s, std::string_view name ) -> const pr::SolvedRow&
            {
                const auto r = std::ranges::find( s.rows, name, &pr::SolvedRow::name );
                if ( r == s.rows.end() )
                {
                    throw nb::key_error( std::format( "no row '{}'", name ).c_str() );
                }
                return *r;
            },
            "name"_a, nb::rv_policy::reference_internal, "The row of that name." )
        .def(
            "variable",
            []( const PySolution& s, std::string_view path ) -> const dyn::TrajectoryVariable&
            {
                const auto v = std::ranges::find( s.variables, path, &dyn::TrajectoryVariable::path );
                if ( v == s.variables.end() )
                {
                    throw nb::key_error( std::format( "no variable '{}'", path ).c_str() );
                }
                return *v;
            },
            "path"_a, nb::rv_policy::reference_internal, "The variable at that path." )
        .def(
            "__repr__",
            []( const PySolution& s )
            {
                return std::format(
                    "Solution(stop='{}', iterations={}, met={})", s.stop, s.iterations, s.met ? "True" : "False" );
            } );

    m.def(
        "solve",
        []( const UniverseArg& universe, const dyn::TrajectoryDescription& t,
            const std::optional< pr::ProblemDescription >& problem, double rtol, double atol,
            std::optional< double > max_step, double event_tolerance, double event_search, std::size_t threads,
            std::size_t nodes, const std::string& device, const std::optional< nb::callable >& progress,
            std::vector< pr::LinearRow > linear )
        {
            const pr::SolveSettings settings = solve_settings(
                { .rtol = rtol,
                  .atol = atol,
                  .max_step = largest_step( max_step ),
                  .event_tolerance = event_tolerance,
                  .event_search = event_search,
                  .threads = threads,
                  .nodes = nodes,
                  .device = device,
                  .models = universe.kept },
                progress, std::move( linear ) );
            const nb::gil_scoped_release release;
            pr::ScenarioSolution solved =
                unwrap_all( pr::solve( *universe, t, problem.value_or( pr::ProblemDescription{} ), settings ) );
            pr::Scenario answer{ .universe = solved.universe, .trajectory = solved.trajectory, .problem = problem };
            return convert( std::move( solved ), PyScenario{ .scenario = std::move( answer ), .kept = universe.kept } );
        },
        "universe"_a, "trajectory"_a, "problem"_a = nb::none(), nb::kw_only(), "rtol"_a = 1e-12, "atol"_a = 1e-12,
        "max_step"_a = nb::none(), "event_tolerance"_a = 1e-9, "event_search"_a = 100.0 * 86'400.0, "threads"_a = 1,
        "nodes"_a = 6, "device"_a = "cpu", "progress"_a = nb::none(), "linear"_a = std::vector< pr::LinearRow >{},
        keep( std::string{ solve_doc } + " Without a problem, the trajectory's meetings alone." ) );
}

void bind_all( nb::module_& parent )
{
    // lunorbit.universe (spec 0042 section 4.2), made by the module's init for the stations' functions,
    // lunorbit.trajectory (section 4.3), whose adjustable values the universe's thrusters have too, and the native
    // areas of lunorbit.orbits (section 4.4) and lunorbit.problem (section 4.5: the problem, the scenario, the solve).
    auto universe = nb::borrow< nb::module_ >( parent.attr( "universe" ) );
    auto trajectory = nb::borrow< nb::module_ >( parent.attr( "trajectory" ) );
    auto orbits = nb::borrow< nb::module_ >( parent.attr( "_orbits" ) );
    auto m = nb::borrow< nb::module_ >( parent.attr( "_problem" ) );
    bind_adjustable( trajectory );
    bind_universe( universe );
    auto described = bind_trajectory( trajectory, orbits );
    bind_plan( trajectory );
    bind_flight( trajectory, described );
    bind_points( m );
    bind_problem( m );
    bind_solve( m );
}

} // namespace
} // namespace lunorbit_unity_id

void bind_scenario( nb::module_& m )
{
    lunorbit_unity_id::bind_all( m );
}

} // namespace lunorbit_python
