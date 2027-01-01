// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// What the plain result classes print as (spec 0042 section 4.10 (6)): the class and the few attributes that say what
// an object is, from one table. A class whose printed form says it in its own words has its own __repr__ where it is
// bound; python/tests/test_document_values.py walks the public modules for one without any.
#include <array>
#include <cstddef>
#include <format>
#include <string>
#include <string_view>

#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>

#include "common.hpp"
#include "epoch.hpp"

namespace lunorbit_python
{

inline namespace lunorbit_unity_id
{
namespace
{

// A list, or an array's axis, of more entries is printed as its length.
constexpr std::size_t shown_entries = 6;

// NOLINTBEGIN(misc-no-recursion): as deep as the lists nest
std::string shown( nb::handle value );

// The entries of a short list.
std::string shown_list( nb::handle list )
{
    std::string out = "[";
    for ( const nb::handle entry : list )
    {
        out += std::format( "{}{}", out.size() > 1 ? ", " : "", shown( entry ) );
    }
    return out + "]";
}

// A list by its entries or its length, one of epochs with its first and its last.
std::string shown_sequence( nb::handle list )
{
    const std::size_t n = nb::len( list );
    if ( n <= shown_entries )
    {
        return shown_list( list );
    }
    const nb::object first = list[0];
    const nb::object last = list[n - 1];
    if ( nb::isinstance< PyEpoch >( first ) )
    {
        return std::format( "<{}, {} to {}>", n, shown( first ), shown( last ) );
    }
    return std::format( "<{}>", n );
}

// An attribute's value, short: a number to nine digits, an epoch to the microsecond, an array of a few numbers by them
// and a larger one by its shape.
std::string shown( nb::handle value )
{
    if ( nb::isinstance< nb::float_ >( value ) )
    {
        return std::format( "{:.9g}", nb::cast< double >( value ) );
    }
    if ( nb::isinstance< PyEpoch >( value ) )
    {
        return brief_text( nb::cast< const PyEpoch& >( value ) );
    }
    if ( nb::hasattr( value, "shape" ) && nb::hasattr( value, "tolist" ) )
    {
        const nb::object shape = value.attr( "shape" );
        if ( nb::len( shape ) == 1 && nb::cast< std::size_t >( shape[0] ) <= shown_entries )
        {
            return shown_list( value.attr( "tolist" )() );
        }
        return std::format( "<array {}>", nb::cast< std::string >( nb::str( shape ) ) );
    }
    const bool text = nb::isinstance< nb::str >( value );
    if ( !text && !nb::isinstance< nb::dict >( value ) && nb::hasattr( value, "__len__" ) &&
         nb::hasattr( value, "__getitem__" ) )
    {
        return shown_sequence( value );
    }
    return nb::cast< std::string >( nb::repr( value ) );
}
// NOLINTEND(misc-no-recursion)

// A class by its module under lunorbit._lunorbit and its name, and the attributes its objects print; one that is None
// is left out.
struct Printed
{
    consteval Printed(
        std::string_view module_name, std::string_view class_name, std::array< std::string_view, 7 > names )
        : module{ module_name }
        , name{ class_name }
        , attributes{ names }
    {
    }

    std::string_view module;
    std::string_view name;
    std::array< std::string_view, 7 > attributes;
};

constexpr std::array printed{
    Printed{ "trajectory", "ArcChain", { "direction", "state", "arcs" } },
    Printed{ "trajectory", "ArcPlan", { "arcs", "states", "chains", "meetings" } },
    Printed{ "trajectory", "FlightEnd", { "epoch", "x", "mass" } },
    Printed{ "trajectory", "Meeting", { "boundary", "forward_arc", "backward_arc" } },
    Printed{ "trajectory", "MeetingGap", { "boundary", "epoch", "position", "velocity", "mass" } },
    Printed{ "trajectory", "PlannedArc", { "direction", "origin", "from_state" } },
    Printed{ "trajectory", "Variable", { "path", "value", "min", "max", "scale", "epoch" } },
    Printed{ "_problem", "PlaceExcursion", { "name", "value", "excess", "share" } },
    Printed{ "_problem", "SqpConstraintFamily", { "family", "count", "violation", "worst", "price", "priciest" } },
    Printed{ "_problem", "SqpConstraintReport", { "name", "violation", "multiplier", "price" } },
    Printed{ "_problem",
             "SqpDiagnosis",
             { "constraints", "rank", "violated", "priced", "at_bounds", "unsettled", "dependent" } },
    Printed{
        "_problem", "SqpIteration", { "iteration", "objective", "infeasibility", "stationarity", "step", "alpha" } },
    Printed{ "_problem", "SqpUnknownFamily", { "family", "count", "at_bounds", "residual", "unsettled" } },
    Printed{ "_problem", "SqpUnknownReport", { "name", "value", "residual", "bound" } },
    Printed{ "_transfer", "AttitudeLimits", { "rate", "acceleration" } },
    Printed{ "_transfer",
             "AttitudeRevolution",
             { "converged", "met", "stop", "iterations", "power", "pointing", "coast_pointing" } },
    Printed{ "_transfer",
             "AttitudeTransfer",
             { "converged", "met", "stop", "iterations", "alone_duration", "power", "pointing" } },
    Printed{ "_transfer", "AveragedBodies", { "center", "epoch", "sun_gm", "moon_gm", "earth_gm" } },
    Printed{ "_transfer", "AveragedModel", { "mu", "radius", "j2", "thrust", "exhaust", "fraction", "pointing" } },
    Printed{ "_transfer", "CoastingState", { "x", "iterations", "residual" } },
    Printed{ "_transfer", "DesignLaw", { "duration", "fraction", "eclipses" } },
    Printed{ "_transfer", "FlownSamples", { "ends", "masses", "steps", "failures" } },
    Printed{ "_transfer",
             "FullShootingTransfer",
             { "converged", "met", "stop", "iterations", "duration", "propellant", "violations" } },
    Printed{
        "_transfer", "HybridStep", { "solve", "duration", "propellant", "mismatch", "agreement", "converged", "met" } },
    Printed{ "_transfer", "HybridTransfer", { "agreed", "steps", "design" } },
    Printed{ "_transfer", "JointTransfer", { "converged", "met", "iterations", "duration", "propellant" } },
    Printed{ "_transfer", "Overshoot", { "top", "hold", "miss" } },
    Printed{ "_transfer", "PhaseSetup", { "nodes", "intervals", "fraction", "duration_min", "duration_max" } },
    Printed{ "_transfer", "PhasedSetup", { "x0", "target", "phases", "duration" } },
    Printed{ "_transfer", "TransferSensitivity", { "duration", "nodes", "states", "residual" } },
    Printed{ "_transfer", "TransferSetup", { "x0", "target", "duration", "fraction", "nodes" } },
    Printed{ "_transfer", "TransferTarget", { "a", "e", "i", "aop", "raan", "node_rate", "perigee_rate" } },
    Printed{ "_od", "FixSet", { "epochs", "sigma_r", "sigma_v" } },
    Printed{ "_od", "Iteration", { "rms", "edited", "step" } },
    Printed{ "_od", "Manoeuvre", { "epoch", "delta_v", "sigma", "estimated", "delta_mass", "specific_impulse" } },
    Printed{ "_od", "ManoeuvreResult", { "epoch", "delta_v", "sigma", "significance", "estimated" } },
    Printed{ "_od", "OdResult", { "converged", "iterations", "rms", "measurements", "edited", "x0", "parameters" } },
    Printed{ "_od", "Prediction", { "start", "end", "columns", "parameters" } },
    Printed{ "_od", "RunResult", { "directory", "od", "prediction" } },
    Printed{ "_od", "SegmentStatistics", { "start", "end", "fixes", "residual_rms_rtn", "residual_mean_rtn" } },
    Printed{ "_od", "Sp3File", { "version", "agency", "frame", "time_system", "satellites" } },
    Printed{ "_od", "Sp3Satellite", { "id", "epochs" } },
    Printed{ "_products", "OemHeader", { "version", "originator", "creation_date", "message_id" } },
    Printed{ "_products",
             "OemMetadata",
             { "object_name", "object_id", "center_name", "ref_frame", "time_system", "start_time", "stop_time" } },
    Printed{ "_products", "OemSegment", { "metadata", "epochs" } },
    Printed{ "model", "Arc", {} },
    Printed{ "model", "Derivatives", { "x", "phi", "psi" } },
    Printed{ "model", "MeanElements", { "epoch", "elements", "period" } },
    Printed{ "model", "Model", { "span", "parameter_names" } },
    Printed{ "model", "SegmentDerivatives", { "x", "phi", "psi" } },
    Printed{ "model", "SegmentedArc", { "epochs", "steps", "evaluations" } },
    Printed{ "model", "Trajectory", { "start", "end", "steps", "evaluations" } },
};

void bind_printed( const nb::module_& m )
{
    for ( const Printed& p : printed )
    {
        if ( !nb::hasattr( m, p.module.data() ) )
        {
            continue; // the transfer design's area, which a build without LUNORBIT_TRANSFER_DESIGN has not
        }
        const nb::object type = m.attr( p.module.data() ).attr( p.name.data() );
        type.attr( "__repr__" ) = nb::cpp_function(
            [&p]( nb::handle self )
            {
                std::string out;
                for ( const std::string_view attribute : p.attributes )
                {
                    if ( attribute.empty() )
                    {
                        break;
                    }
                    if ( const nb::object value = self.attr( attribute.data() ); !value.is_none() )
                    {
                        out += std::format( "{}{}={}", out.empty() ? "" : ", ", attribute, shown( value ) );
                    }
                }
                return std::format( "{}({})", p.name, out );
            },
            nb::scope( type ), nb::name( "__repr__" ), nb::is_method(), nb::sig( "def __repr__(self) -> str" ) );
    }
}

} // namespace
} // namespace lunorbit_unity_id

void bind_printed( const nb::module_& m )
{
    lunorbit_unity_id::bind_printed( m );
}

} // namespace lunorbit_python
