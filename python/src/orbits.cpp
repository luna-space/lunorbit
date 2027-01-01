// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Python bindings of lunorbit.orbits' functions on numbers (spec 0042 section 4.4): a state's elements by form and
// back, the anomalies, the Eckstein-Ustinov mean elements and Lambert's problem. The functions here are private and
// take rows; python/lunorbit/orbits.py gives them their public forms (6 numbers or n x 6, numbers or arrays). The
// documents' orbits, in the same native module, are scenario.cpp's.
#include <cmath>
#include <cstddef>
#include <format>
#include <limits>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <nanobind/eigen/dense.h>
#include <nanobind/nanobind.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>
#include <nanobind/stl/vector.h>

#include "lunorbit/dynamics/eckstein_ustinov.hpp"
#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/host/lambert.hpp"
#include "lunorbit/dynamics/host/orbit_forms.hpp"
#include "lunorbit/host/config/suggest.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"

#include "common.hpp"

namespace lunorbit_python
{
// The file's own names in a namespace of their own (a unity build's: see elements.cpp).
namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;
using namespace nb::literals;

using Rows6 = Eigen::Matrix< double, Eigen::Dynamic, 6, Eigen::RowMajor >;
using Rows3 = Eigen::Matrix< double, Eigen::Dynamic, 3, Eigen::RowMajor >;

[[noreturn]] void fail( std::string message, std::string path = {} )
{
    raise(
        lunorbit::Error{ .component = "python.orbits", .message = std::move( message ), .path = std::move( path ) } );
}

// A row's error among many: at its row.
template< class T >
T at_row( std::expected< T, lunorbit::Error > r, Eigen::Index row, Eigen::Index rows )
{
    if ( !r && rows > 1 )
    {
        r.error().path = std::format( "[{}]", row );
    }
    return unwrap( std::move( r ) );
}

dyn::ElementForm form_of( std::string_view name )
{
    const auto form = dyn::form_named( name );
    if ( !form )
    {
        fail(
            std::format(
                "'{}' is no form of elements: keplerian, equinoctial, circular{}", name,
                lunorbit::config::did_you_mean( name, dyn::form_names ) ) );
    }
    return *form;
}

dyn::Anomaly anomaly_of( std::string_view name )
{
    const auto anomaly = dyn::anomaly_named( name );
    if ( !anomaly )
    {
        fail(
            std::format(
                "'{}' is no anomaly: true, eccentric, mean{}", name,
                lunorbit::config::did_you_mean( name, dyn::anomaly_names ) ) );
    }
    return *anomaly;
}

dyn::ZonalJ2Field field( double j2, double radius )
{
    // Written so that NaN is refused too.
    const bool valid = j2 > 0.0 && j2 < 0.1 && radius > 0.0;
    if ( !valid )
    {
        fail( std::format( "j2 {} and radius {} km: J2 unnormalised (1.0826e-3 for the Earth)", j2, radius ) );
    }
    return dyn::ZonalJ2Field{ .j2 = j2, .radius = radius };
}

lunorbit::Vec6d six( double a, double b, double c, double d, double e, double f )
{
    lunorbit::Vec6d out;
    out << a, b, c, d, e, f;
    return out;
}

// Each row through `one`, a row's error at its row.
template< class F >
Rows6 by_row( const Rows6& rows, const F& one )
{
    Rows6 out( rows.rows(), 6 );
    for ( Eigen::Index k = 0; k < rows.rows(); ++k )
    {
        out.row( k ) = at_row( one( lunorbit::Vec6d{ rows.row( k ).transpose() } ), k, rows.rows() ).transpose();
    }
    return out;
}

using Expected6 = std::expected< lunorbit::Vec6d, lunorbit::Error >;

// Spec 0021 (5a) to (5f) on rows: a, ex, ey, i, raan and the mean argument of latitude.
Expected6 mean_row( const lunorbit::Vec6d& x, double mu, const dyn::ZonalJ2Field& j2 )
{
    if ( const auto el = dyn::form_elements( x, mu, dyn::ElementForm::Circular ); !el )
    {
        return std::unexpected{ el.error() }; // the state's own checks
    }
    const auto m = dyn::analytical_mean_elements( x, mu, j2 );
    return six( m.a, m.ex, m.ey, m.i, m.raan, m.lambda );
}

Expected6 osculating_row( const lunorbit::Vec6d& m, double mu, const dyn::ZonalJ2Field& j2 )
{
    if ( !( mu > 0.0 ) || !( m[0] > 0.0 ) || !( std::hypot( m[1], m[2] ) < 1.0 ) )
    {
        return std::unexpected{ lunorbit::Error{
            .component = "python.orbits",
            .message = std::format(
                "mean elements of a bound orbit about a body: a {} km, e {} and mu {} km^3/s^2", m[0],
                std::hypot( m[1], m[2] ), mu ) } };
    }
    return dyn::analytical_mean_state(
        dyn::NonsingularElements< double >{
            .a = m[0], .ex = m[1], .ey = m[2], .i = m[3], .raan = m[4], .lambda = m[5] },
        mu, j2 );
}

void bind_forms( nb::module_& m )
{
    m.def(
        "_forms",
        []
        {
            nb::dict out;
            for ( std::size_t k = 0; k < dyn::form_names.size(); ++k )
            {
                nb::list columns;
                for ( const std::string_view c : dyn::form_columns( static_cast< dyn::ElementForm >( k ) ) )
                {
                    columns.append( nb::str( c.data(), c.size() ) );
                }
                out[nb::str( dyn::form_names[k].data(), dyn::form_names[k].size() )] = nb::tuple( columns );
            }
            return out;
        },
        "Each form's six columns, by its name." );
    m.def(
        "_elements",
        []( const Rows6& states, double mu, std::string_view form )
        {
            const dyn::ElementForm f = form_of( form );
            return by_row( states, [&]( const lunorbit::Vec6d& x ) { return dyn::form_elements( x, mu, f ); } );
        },
        "states"_a, "mu"_a, "form"_a, "Each row's elements in the form (dynamics::form_elements)." );
    m.def(
        "_state",
        []( const Rows6& elements, double mu, std::string_view form )
        {
            const dyn::ElementForm f = form_of( form );
            return by_row( elements, [&]( const lunorbit::Vec6d& el ) { return dyn::form_state( el, mu, f ); } );
        },
        "elements"_a, "mu"_a, "form"_a, "Each row's state (dynamics::form_state)." );
    m.def(
        "_anomaly",
        []( const Eigen::VectorXd& values, const Eigen::VectorXd& e, std::string_view of, std::string_view to )
        {
            const dyn::Anomaly from = anomaly_of( of );
            const dyn::Anomaly into = anomaly_of( to );
            if ( values.size() != e.size() )
            {
                fail( "as many eccentricities as anomalies" );
            }
            Eigen::VectorXd out( values.size() );
            for ( Eigen::Index k = 0; k < values.size(); ++k )
            {
                out[k] = at_row( dyn::anomaly( values[k], e[k], from, into ), k, values.size() );
            }
            return out;
        },
        "values"_a, "e"_a, "of"_a, "to"_a, "Each anomaly as another (dynamics::anomaly)." );
    m.def(
        "_mean_elements",
        []( const Rows6& states, double mu, double j2, double radius )
        {
            const dyn::ZonalJ2Field f = field( j2, radius );
            return by_row( states, [&]( const lunorbit::Vec6d& x ) { return mean_row( x, mu, f ); } );
        },
        "states"_a, "mu"_a, "j2"_a, "radius"_a, "Each row's Eckstein-Ustinov mean elements (spec 0021 (5a) to (5f))." );
    m.def(
        "_osculating_state",
        []( const Rows6& mean, double mu, double j2, double radius )
        {
            const dyn::ZonalJ2Field f = field( j2, radius );
            return by_row( mean, [&]( const lunorbit::Vec6d& el ) { return osculating_row( el, mu, f ); } );
        },
        "mean"_a, "mu"_a, "j2"_a, "radius"_a, "Each row of mean elements as its state: _mean_elements' inverse." );
    m.def(
        "_mean_argument_of_latitude",
        []( const Rows6& circular )
        {
            Eigen::VectorXd out( circular.rows() );
            for ( Eigen::Index k = 0; k < circular.rows(); ++k )
            {
                const auto r = circular.row( k );
                out[k] = dyn::mean_argument_of_latitude(
                    dyn::Elements< double >{ .a = r[0], .ex = r[1], .ey = r[2], .i = r[3], .raan = r[4], .u = r[5] } );
            }
            return out;
        },
        "circular"_a, "aop + M of each row of circular elements (spec 0021 (5e))." );
}

// The problem's solution with those revolutions on that path: an error where the time allows none.
dyn::LambertSolution one_solution(
    const lunorbit::Vec3d& r1, const lunorbit::Vec3d& r2, double tof, double mu, int revolutions, bool low_path,
    bool prograde )
{
    if ( revolutions < 0 )
    {
        fail( std::format( "revolutions {}: 0 or more", revolutions ) );
    }
    const auto all = unwrap(
        dyn::lambert( r1, r2, tof, mu, dyn::LambertOptions{ .revolutions = revolutions, .prograde = prograde } ) );
    for ( const dyn::LambertSolution& s : all )
    {
        if ( s.revolutions == revolutions && ( revolutions == 0 || s.low_path == low_path ) )
        {
            return s;
        }
    }
    fail(
        std::format(
            "no transfer of {} full revolution{} in {} s: the time is too short for it", revolutions,
            revolutions == 1 ? "" : "s", tof ) );
}

void bind_lambert( nb::module_& m )
{
    using S = dyn::LambertSolution;
    nb::class_< S >(
        m, "LambertSolution",
        "One solution of Lambert's problem (spec 0042 section 4.4): the velocities at r1 and r2 [km/s], its full "
        "revolutions, and which of a revolution count's pair it is." )
        .def_ro( "v1", &S::v1, "The velocity at r1 [km/s]." )
        .def_ro( "v2", &S::v2, "The velocity at r2 [km/s]." )
        .def_ro( "revolutions", &S::revolutions, "The full revolutions." )
        .def_ro( "low_path", &S::low_path, "The low path of its revolutions' pair (the direct solution: True)." )
        .def_ro( "iterations", &S::iterations, "Householder's iterations it took." )
        .def(
            "__repr__",
            []( const S& s )
            {
                return std::format(
                    "LambertSolution(v1=[{}, {}, {}], v2=[{}, {}, {}], revolutions={}, low_path={})", s.v1[0], s.v1[1],
                    s.v1[2], s.v2[0], s.v2[1], s.v2[2], s.revolutions, s.low_path ? "True" : "False" );
            } );
    m.def(
        "_lambert_solutions",
        []( const lunorbit::Vec3d& r1, const lunorbit::Vec3d& r2, double tof, double mu, int revolutions,
            bool prograde )
        {
            if ( revolutions < 0 )
            {
                fail( std::format( "revolutions {}: 0 or more", revolutions ) );
            }
            return unwrap(
                dyn::lambert(
                    r1, r2, tof, mu, dyn::LambertOptions{ .revolutions = revolutions, .prograde = prograde } ) );
        },
        "r1"_a, "r2"_a, "tof"_a, "mu"_a, "revolutions"_a, "prograde"_a,
        "Every solution of one problem with up to that many revolutions (dynamics::lambert)." );
    m.def(
        "_lambert_one",
        []( const lunorbit::Vec3d& r1, const lunorbit::Vec3d& r2, double tof, double mu, int revolutions, bool low_path,
            bool prograde )
        {
            const S s = one_solution( r1, r2, tof, mu, revolutions, low_path, prograde );
            return std::pair{ s.v1, s.v2 };
        },
        "r1"_a, "r2"_a, "tof"_a, "mu"_a, "revolutions"_a, "low_path"_a, "prograde"_a,
        "One problem's solution with those revolutions on that path: ( v1, v2 ), an error where there is none." );
    m.def(
        "_lambert_rows",
        []( const Rows3& r1, const Rows3& r2, const Eigen::VectorXd& tof, double mu, int revolutions, bool low_path,
            bool prograde, int threads )
        {
            if ( r1.rows() != r2.rows() || r1.rows() != tof.size() )
            {
                fail( "as many rows of r1 as of r2, and as many times" );
            }
            if ( threads < 1 )
            {
                fail( std::format( "threads {}: 1 or more", threads ) );
            }
            const auto n = static_cast< std::size_t >( r1.rows() );
            std::vector< lunorbit::Vec3d > from( n );
            std::vector< lunorbit::Vec3d > to( n );
            for ( std::size_t k = 0; k < n; ++k )
            {
                from[k] = r1.row( static_cast< Eigen::Index >( k ) ).transpose();
                to[k] = r2.row( static_cast< Eigen::Index >( k ) ).transpose();
            }
            std::vector< std::optional< S > > found;
            {
                const nb::gil_scoped_release release;
                found = dyn::lambert_rows(
                    from, to, std::span< const double >{ tof.data(), n }, mu,
                    dyn::LambertChoice{ .revolutions = revolutions, .low_path = low_path, .prograde = prograde },
                    static_cast< unsigned >( threads ) );
            }
            const double nan = std::numeric_limits< double >::quiet_NaN();
            Rows3 v1 = Rows3::Constant( r1.rows(), 3, nan );
            Rows3 v2 = Rows3::Constant( r1.rows(), 3, nan );
            for ( std::size_t k = 0; k < n; ++k )
            {
                if ( const auto& s = found[k] )
                {
                    v1.row( static_cast< Eigen::Index >( k ) ) = s->v1.transpose();
                    v2.row( static_cast< Eigen::Index >( k ) ) = s->v2.transpose();
                }
            }
            return std::pair{ std::move( v1 ), std::move( v2 ) };
        },
        "r1"_a, "r2"_a, "tof"_a, "mu"_a, "revolutions"_a, "low_path"_a, "prograde"_a, "threads"_a,
        "A row a problem (dynamics::lambert_rows): ( v1, v2 ), NaN in the rows without a solution." );
}

void bind_orbit_functions( nb::module_& m )
{
    bind_forms( m );
    bind_lambert( m );
}

} // namespace
} // namespace lunorbit_unity_id

void bind_orbit_functions( nb::module_& m )
{
    lunorbit_unity_id::bind_orbit_functions( m );
}

} // namespace lunorbit_python
