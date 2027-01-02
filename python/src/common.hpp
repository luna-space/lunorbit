// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// What the binding sources share (python/src): nanobind's casters, lunorbit::Error as the Python exception
// lunorbit.Error, the integrator from the Python keywords, and Python's epoch with the casters of the engine's
// (epoch.hpp).
#include <algorithm>
#include <array>
#include <cmath>
#include <expected>
#include <filesystem>
#include <format>
#include <fstream>
#include <ios>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

// Every caster any binding uses, here for every file: one that a file lacks does not fail to compile. Its type then
// converts at run time or not, by which file's instance of the same template the linker kept.
#include <nanobind/eigen/dense.h>
#include <nanobind/nanobind.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/filesystem.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/variant.h>
#include <nanobind/stl/vector.h>

#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_config.hpp"
#include "lunorbit/dynamics/stormer_cowell.hpp"
#include "lunorbit/estimation/host/od.hpp"
#include "lunorbit/estimation/host/prediction.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/config.hpp"

#include "epoch.hpp"
#include "lunopt/error.hpp"

// Lists of paths are the PathList class (module.cpp binds it), one caster for the type across the module: declared
// here once for every file (in a unity build two declarations would meet in one unit).
NB_MAKE_OPAQUE( std::vector< std::filesystem::path > )

// Lists of descriptions are bound as Python sequence classes, so that d.bodies.append( ... ) changes d (module.cpp
// binds them; the scenario's dynamics hold parameters and forces too, scenario.cpp).
NB_MAKE_OPAQUE( std::vector< lunorbit::dynamics::BodyDescription > )
NB_MAKE_OPAQUE( std::vector< lunorbit::dynamics::ParameterDescription > )
NB_MAKE_OPAQUE( std::vector< lunorbit::dynamics::ForceDescription > )

namespace nanobind::detail
{

// A choice (spec 0032 increment 1.1) is its name (a constructor's unknown name: described.hpp's field_value names the
// choices). Its specialisations derive from it, in nanobind's namespace as its casters are; one for each choice
// type, declared once across the module (scenario.cpp has the scenario's).
template< class E >
struct ChoiceCaster // NOLINT(misc-use-internal-linkage): the base of type_caster specialisations
{
    NB_TYPE_CASTER( E, const_name( "str" ) )

    bool from_python( handle src, uint8_t /*flags*/, cleanup_list* /*cleanup*/ ) noexcept
    {
        Py_ssize_t size = 0;
        const char* text = PyUnicode_AsUTF8AndSize( src.ptr(), &size );
        if ( text == nullptr )
        {
            PyErr_Clear();
            return false;
        }
        const std::string_view name{ text, static_cast< std::size_t >( size ) };
        const auto& names = lunorbit::config::Choices< E >::names;
        const auto* c = std::ranges::find_if( names, [&]( const auto& n ) { return n.name == name; } );
        if ( c == names.end() )
        {
            return false;
        }
        value = c->value;
        return true;
    }

    static handle from_cpp( E e, rv_policy /*policy*/, cleanup_list* /*cleanup*/ ) noexcept
    {
        for ( const auto& c : lunorbit::config::Choices< E >::names )
        {
            if ( c.value == e )
            {
                return PyUnicode_FromStringAndSize( c.name.data(), static_cast< Py_ssize_t >( c.name.size() ) );
            }
        }
        return PyUnicode_FromString( "" );
    }
};

// A vector of a fixed length is taken from an array, as Eigen's caster takes it, or from a list or another sequence of
// as many numbers; given back as an array (spec 0042 section 4.13 (4)). The two lengths below are the module's.
template< int N, class Name_ >
struct VectorCaster // NOLINT(misc-use-internal-linkage): the base of type_caster specialisations
{
    using Vector = Eigen::Matrix< double, N, 1 >;
    NB_TYPE_CASTER( Vector, Name_::text )

    bool from_python( handle src, uint32_t flags, cleanup_list* cleanup ) noexcept
    {
        make_caster< array_for_eigen_t< Vector, const double > > array;
        if ( array.from_python( src, flags & ~cast_flags::accepts_none, cleanup ) )
        {
            std::copy_n( array.value.data(), N, value.data() );
            return true;
        }
        // Only where a conversion is allowed, so that an overload that takes the argument as it is goes before.
        if ( ( flags & cast_flags::convert ) == 0 || PySequence_Check( src.ptr() ) == 0 ||
             PyUnicode_Check( src.ptr() ) != 0 || PyBytes_Check( src.ptr() ) != 0 )
        {
            PyErr_Clear();
            return false;
        }
        bool numbers = PySequence_Size( src.ptr() ) == N;
        for ( int i = 0; numbers && i < N; ++i )
        {
            PyObject* const item = PySequence_GetItem( src.ptr(), i );
            value[i] = item != nullptr ? PyFloat_AsDouble( item ) : 0.0;
            numbers = item != nullptr && PyErr_Occurred() == nullptr;
            Py_XDECREF( item );
        }
        PyErr_Clear();
        return numbers;
    }

    static handle from_cpp( const Vector& v, rv_policy policy, cleanup_list* cleanup ) noexcept
    {
        using Array = array_for_eigen_t< Vector >;
        const std::array< std::size_t, 1 > shape{ static_cast< std::size_t >( N ) };
        const std::array< std::int64_t, 1 > strides{ 1 };
        object owner;
        rv_policy p = infer_policy< const Vector& >( policy );
        if ( p == rv_policy::move )
        {
            p = rv_policy::copy;
        }
        else if ( p == rv_policy::reference_internal )
        {
            if ( cleanup == nullptr || cleanup->self() == nullptr )
            {
                return handle();
            }
            owner = borrow( cleanup->self() );
            p = rv_policy::reference;
        }
        // NOLINTNEXTLINE(cppcoreguidelines-pro-type-const-cast): an array that refers to a member writes to it
        object o = steal(
            make_caster< Array >::from_cpp(
                Array( const_cast< double* >( v.data() ), 1, shape.data(), owner, strides.data() ), p, cleanup ) );
        return o.release();
    }

    // A value a function returns is gone when the array is read: its numbers are always copied, a property's too, whose
    // policy refers to its object.
    static handle from_cpp( Vector&& v, rv_policy /*policy*/, cleanup_list* cleanup ) noexcept
    {
        return from_cpp( static_cast< const Vector& >( v ), rv_policy::copy, cleanup );
    }

    static handle from_cpp( const Vector* v, rv_policy policy, cleanup_list* cleanup ) noexcept
    {
        return v != nullptr ? from_cpp( *v, policy, cleanup ) : none().release();
    }
};

// The types as signatures print them: text, as nanobind copies what stands between the two names.
struct Vector3Name
{
    static constexpr auto text = io_name(
        "collections.abc.Sequence[float] | typing.Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), "
        "order='C')]",
        "typing.Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')]" );
};

struct Vector6Name
{
    static constexpr auto text = io_name(
        "collections.abc.Sequence[float] | typing.Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(6), "
        "order='C')]",
        "typing.Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(6), order='C')]" );
};

template<>
struct type_caster< lunorbit::Vec3d > : VectorCaster< 3, Vector3Name >
{
};

template<>
struct type_caster< lunorbit::Vec6d > : VectorCaster< 6, Vector6Name >
{
};

// A field's axes (spec 0035), in the model's descriptions and the universe's.
template<>
struct type_caster< lunorbit::dynamics::AxesModel > : ChoiceCaster< lunorbit::dynamics::AxesModel >
{
};

} // namespace nanobind::detail

namespace lunorbit_python
{

namespace nb = nanobind;

using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;
using Gps = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::GPS >;

// lunorbit::Error as a Python exception (lunorbit.Error, registered by the module).
struct ErrorException : std::runtime_error
{
    using std::runtime_error::runtime_error;
};

[[noreturn]] inline void raise( const lunorbit::Error& e )
{
    throw ErrorException{ std::format( "{}", e ) };
}

template< class T >
T unwrap( std::expected< T, lunorbit::Error > r )
{
    if ( !r )
    {
        raise( r.error() );
    }
    return std::move( *r );
}

// The same for LUNOPT's errors (the optimisers', ADR-0030).
template< class T >
T unwrap( std::expected< T, lunopt::Error > r )
{
    if ( !r )
    {
        raise( lunorbit::Error( r.error() ) );
    }
    return std::move( *r );
}

// The largest step from the Python keyword max_step, None no limit (the engine's 0).
[[nodiscard]] inline double largest_step( std::optional< double > max_step )
{
    if ( max_step && !( *max_step > 0.0 && std::isfinite( *max_step ) ) )
    {
        raise(
            lunorbit::Error{
                .component = "dynamics.propagate",
                .message = std::format(
                    "max_step {}: the largest step is a positive number of seconds, None for no limit", *max_step ) } );
    }
    return max_step.value_or( 0.0 );
}

// The integrator from the Python keywords: DOP853 with rtol and atol (default 1e-12) and its largest step max_step, or
// Stormer-Cowell with step, order and, for its DOP853 start and end piece, rtol and atol (default 1e-13).
using Integrator = std::variant< lunorbit::dynamics::Options, lunorbit::dynamics::StormerCowellSettings >;

inline Integrator integrator(
    const std::string& method, std::optional< double > rtol, std::optional< double > atol, std::optional< double > step,
    int order, std::optional< double > max_step )
{
    if ( method == "dop853" )
    {
        if ( step )
        {
            raise(
                lunorbit::Error{ .component = "dynamics.propagate",
                                 .message = "step is a setting of method='stormer_cowell'; dop853's largest step is "
                                            "max_step" } );
        }
        return lunorbit::dynamics::Options{ .rtol = rtol.value_or( 1e-12 ),
                                            .atol = atol.value_or( 1e-12 ),
                                            .h_max = largest_step( max_step ) };
    }
    if ( method == "stormer_cowell" )
    {
        if ( max_step )
        {
            raise(
                lunorbit::Error{ .component = "dynamics.propagate",
                                 .message =
                                     "max_step is a setting of method='dop853'; stormer_cowell's step is step" } );
        }
        lunorbit::dynamics::StormerCowellSettings s{ .step = step.value_or( 0.0 ), .order = order }; // 0: the step rule
        s.start.rtol = rtol.value_or( s.start.rtol );
        s.start.atol = atol.value_or( s.start.atol );
        return s;
    }
    raise(
        lunorbit::Error{ .component = "dynamics.propagate",
                         .message = std::format( "unknown method '{}': 'dop853' or 'stormer_cowell'", method ) } );
}

// Python's Epoch (time.cpp; the type and its casters are epoch.hpp's).
void bind_time( nb::module_& m );

// An OD result and the model it refers to (spec 0042 section 4.5, part 3), shared: a copy and a prediction of it hold
// both, so that a result outlives what made it. `model` owns the model (a universe's kept one, a run's result) or, for
// a Model's Python object, points at it (the binding then keeps that object alive). Shared by estimation.cpp,
// products.cpp and runs.cpp.
// With stations' tracking among its measurements (spec 0043), `tracking` holds them by their stations' names
// (tracking.hpp).
struct PyTracking;
struct PyOdResult
{
    std::shared_ptr< const lunorbit::dynamics::Model > model;
    std::shared_ptr< const lunorbit::estimation::OdResult > result;
    std::shared_ptr< const PyTracking > tracking{};
    Scale scale{ Scale::UTC }; // the arc's end was given in: a prediction's length counts in it

    [[nodiscard]] const lunorbit::estimation::OdResult& r() const noexcept { return *result; }
};

// A prediction, with the OD result it continues and that one's model (the engine's holds pointers to both).
struct PyPrediction
{
    PyOdResult od;
    std::shared_ptr< const lunorbit::estimation::Prediction > prediction;

    [[nodiscard]] const lunorbit::estimation::Prediction& p() const noexcept { return *prediction; }
};

// A document's text written to a file (a described class's save).
inline void save_document( const std::string& text, const std::filesystem::path& path, const char* component )
{
    const nb::gil_scoped_release release;
    std::ofstream out{ path, std::ios::binary };
    out << text;
    out.close();
    if ( !out )
    {
        raise(
            lunorbit::Error{ .component = component, .message = std::format( "cannot write '{}'", path.string() ) } );
    }
}

// The OEM messages (products.cpp), and the prediction with its OEM into lunorbit.od's native area (bound after the
// messages' classes and before the estimation, whose signatures name it).
void bind_products( nb::module_& m );
void bind_prediction( nb::module_& od );

// Ground stations' tracking (tracking.cpp, spec 0043) into lunorbit.od's native area, before the estimation, whose
// signatures name it.
void bind_tracking( nb::module_& od );

// The orbit determination (estimation.cpp) into lunorbit.od's native area (spec 0042 section 4.5, part 3); the model's
// own helper (itrf_to_icrf) into lunorbit.model (part 5).
void bind_estimation( nb::module_& model_area, nb::module_& od );

// OD runs and plans from files (runs.cpp), into lunorbit.od's and lunorbit.plan's native areas.
void bind_runs( nb::module_& od, nb::module_& plan );

// Ground station geometry (stations.cpp).
void bind_stations( nb::module_& m );

// Interval sets of epochs (intervals.cpp), into lunorbit.trajectory.
void bind_intervals( nb::module_& m );

// The mean elements over a nodal period of a model's orbit (elements.cpp), into lunorbit.model.
void bind_elements( nb::module_& m );
void bind_orbit_functions( nb::module_& m ); // orbits.cpp: lunorbit.orbits' rows (spec 0042 section 4.4)

// Ground station passes from files (passes.cpp).
void bind_passes( nb::module_& m );

// TLEs and OMMs fitted to an ephemeris (tle.cpp).
void bind_tle( nb::module_& m );

// Orbit events from files (events.cpp).
void bind_events( nb::module_& m );

// An ephemeris converted and its OPM, from files (ephemeris.cpp).
void bind_ephemeris( nb::module_& m );
// solver.cpp: the SQP's report and diagnosis, the CUDA devices (every build, with or without the transfer design).
void bind_solver( nb::module_& m, nb::module_& problem );

// transfers.cpp: low-thrust transfers on the averaged dynamics (spec 0028).
void bind_transfers( nb::module_& m );

// scenario.cpp: the scenario documents (spec 0032) in their areas: lunorbit.universe, lunorbit.trajectory, and the
// native parts of lunorbit.orbits and lunorbit.problem.
void bind_scenario( nb::module_& m );

// tables.cpp: each document kind's table document, for lunorbit.config (spec 0032 section 8.2).
void bind_tables( nb::module_& m );
void bind_printed( const nb::module_& m );

} // namespace lunorbit_python
