// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Python bindings of the mean elements averaged over a nodal period of a model's orbit (spec 0021, increment 1),
// into lunorbit.model (spec 0042 section 4.5, part 5). The
// elements of a state in a form and the analytical mean elements are lunorbit.orbits' (orbits.cpp; spec 0042 section
// 4.4). Units as in C++: km, km/s, radians, seconds.
#include "lunorbit/dynamics/elements.hpp"

#include <cmath>
#include <numbers>
#include <string>
#include <utility>

#include <nanobind/eigen/dense.h>
#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>

#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/mean_elements.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"

#include "common.hpp"

namespace lunorbit_python
{
// The file's own names in a namespace of their own: in a unity build (LUNORBIT_UNITY_BUILD) lunorbit_unity_id is a name
// of this file's, so that the bindings' helpers do not meet; the module's entry points forward to them below.
namespace lunorbit_unity_id
{
namespace
{

namespace
{

namespace dyn = lunorbit::dynamics;
namespace tf = lunorbit::time_frames;
using namespace nb::literals;

[[noreturn]] void fail( std::string message )
{
    raise( lunorbit::Error{ .component = "dynamics.python", .message = std::move( message ) } );
}

using Mean = dyn::MeanElements< double, tf::TimeScale::TDB >;

} // namespace

void bind_elements( nb::module_& m )
{
    using El = dyn::Elements< double >;
    nb::class_< Mean >( m, "MeanElements", "Elements averaged over a nodal period (spec 0021 (3), (4))." )
        .def_prop_ro(
            "elements",
            []( const Mean& mean )
            {
                const El& el = mean.elements;
                lunorbit::Vec6d row;
                row << el.a, el.ex, el.ey, el.i, el.raan, el.u;
                return row;
            },
            "The averages as a row of lunorbit.orbits' `circular` form: a, ex, ey, i, raan, u; raan and u belong to "
            "`epoch`." )
        .def_ro( "epoch", &Mean::epoch, "The middle of the period." )
        .def_ro( "start", &Mean::start, "The ascending node the period starts at." )
        .def_ro( "end", &Mean::end, "The next ascending node." )
        .def_ro( "period", &Mean::period, "The nodal period [s]." );

    m.def(
        "mean_elements",
        []( const dyn::Model& model, const Tdb& t0, const lunorbit::Vec6d& x0, double mu, int panels )
        {
            // Two revolutions and a quarter hold an ascending node and the period after it, whatever the phase.
            const El el = dyn::elements( x0, mu );
            if ( !( el.a > 0.0 ) )
            {
                fail( "mean_elements: the state is not on a bound orbit" );
            }
            const double revolution = 2.0 * std::numbers::pi * std::sqrt( el.a * el.a * el.a / mu );
            const auto span = tf::Duration::nearest( 2.25 * revolution );
            if ( !span )
            {
                fail( "mean_elements: the orbit's period" );
            }
            const auto sol = lunorbit::integrate( model.dynamics(), t0, x0, t0 + *span );
            if ( !sol )
            {
                raise( sol.error() );
            }
            return unwrap( dyn::mean_elements( *sol, mu, dyn::MeanOptions{ .panels = panels } ) );
        },
        "model"_a, "t0"_a, "x0"_a, "mu"_a, nb::kw_only(), "panels"_a = 96, nb::call_guard< nb::gil_scoped_release >(),
        "The mean elements of the model's orbit from x0 at t0 (ICRF): the osculating elements averaged over the first "
        "nodal period after t0, from one ascending node to the next (spec 0021 (3), (4)); `panels` of eight "
        "Gauss-Legendre nodes." );
}

} // namespace
} // namespace lunorbit_unity_id

void bind_elements( nb::module_& m )
{
    lunorbit_unity_id::bind_elements( m );
}

} // namespace lunorbit_python
