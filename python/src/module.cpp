// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Python bindings (ADR-0004; spec 0007, "Python"), nanobind; orbit determination in estimation.cpp. The description
// classes are generated from the field tables of lunorbit::config (describe.hpp), like the YAML reader and writer and
// the JSON Schema, so Python, files and C++ describe models with the same fields (ADR-0011 item 2). Errors are raised
// as lunorbit.Error with the formatted lunorbit::Error (ADR-0008 item 7). Long calls (build, load, propagation) release
// the GIL (ADR-0004 item 4).
#include <charconv>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <expected>
#include <filesystem>
#include <format>
#include <map>
#include <optional>
#include <ranges>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <variant>
#include <vector>

#include <nanobind/eigen/dense.h>
#include <nanobind/nanobind.h>
#include <nanobind/stl/bind_vector.h>
#include <nanobind/stl/filesystem.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>
#include <nanobind/stl/variant.h>
#include <nanobind/stl/vector.h>

#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_boundary.hpp"
#include "lunorbit/dynamics/host/model_config.hpp"
#include "lunorbit/dynamics/host/segments.hpp"
#include "lunorbit/dynamics/host/stormer_cowell.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/stormer_cowell.hpp"
#include "lunorbit/estimation/host/fixes.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/node.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/host/config/units.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/host/dynamic.hpp"
#include "lunorbit/math/host/variables.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/config.hpp"

#include "common.hpp"
#include "described.hpp"

namespace nb = nanobind;
namespace dyn = lunorbit::dynamics;
namespace tf = lunorbit::time_frames;
using namespace nb::literals;

namespace
{

using lunorbit_python::ErrorException;
using lunorbit_python::Integrator;
using lunorbit_python::integrator;
using lunorbit_python::raise;
using lunorbit_python::Tdb;
using lunorbit_python::unwrap;

using lunorbit_python::bind_described;

// ---- propagation results --------------------------------------------------------------------------------------

using Dop853Path = dyn::Trajectory< double, 6, tf::TimeScale::TDB >;
using StormerCowellPath = dyn::StormerCowellTrajectory< double, 6, tf::TimeScale::TDB >;

// What Trajectory shows of either path.
Tdb end_epoch( const Dop853Path& p )
{
    return p.end.t;
}
Tdb end_epoch( const StormerCowellPath& p )
{
    return p.end;
}
lunorbit::Vec6d end_state( const Dop853Path& p )
{
    return p.end.x;
}
lunorbit::Vec6d end_state( const StormerCowellPath& p )
{
    return p.x_end;
}
std::int64_t steps( const Dop853Path& p )
{
    return p.end.accepted;
}
std::int64_t steps( const StormerCowellPath& p )
{
    return p.total_steps();
}
std::int64_t evaluations( const Dop853Path& p )
{
    return p.end.evaluations;
}
std::int64_t evaluations( const StormerCowellPath& p )
{
    return p.evaluations;
}

// A propagated arc: DOP853's or Stormer-Cowell's (spec 0013).
struct PyTrajectory
{
    std::variant< Dop853Path, StormerCowellPath > trajectory;
};

struct PyArc
{
    std::variant< dyn::ModelArc< lunorbit::math::Dynamic, false >, dyn::ModelArc< lunorbit::math::Dynamic, true > > arc;
};

// The state of a segmented arc and its derivatives at an epoch (spec 0014, "Segments").
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct SegmentDerivatives
{
    lunorbit::Vec6d x{ lunorbit::Vec6d::Zero() };
    lunorbit::Mat6d phi{ lunorbit::Mat6d::Zero() };
    lunorbit::Vec6d chi{ lunorbit::Vec6d::Zero() };
    std::map< std::string, Eigen::MatrixXd > psi{}; // by parameter: one column, or one per segment
};
// NOLINTEND(readability-redundant-member-init)

using SegmentedPath = std::variant<
    dyn::SegmentedArc< lunorbit::math::Dynamic, false >, dyn::SegmentedArc< lunorbit::math::Dynamic, true > >;

// A segmented arc with the variables of its inputs: x0, t0 (with epoch partials) and every model parameter.
struct PySegmentedArc
{
    SegmentedPath arc;
    lunorbit::ad::Variables<> vars;
    std::vector< std::string > parameters;
    bool epoch{ false };

    [[nodiscard]] SegmentDerivatives at( const Tdb& epoch_at ) const
    {
        const auto x = std::visit( [&]( const auto& a ) { return unwrap( a.state( epoch_at ) ); }, arc );
        SegmentDerivatives out{ .x = lunorbit::math::values( x ), .phi = unwrap( vars.at( x, "x0" ) ) };
        if ( epoch )
        {
            out.chi = unwrap( vars.at( x, "t0" ) ).col( 0 );
        }
        for ( const auto& name : parameters )
        {
            out.psi[name] = unwrap( vars.at( x, name ) );
        }
        return out;
    }
};

// The variables of a segmented propagation, and the model's parameter names.
struct SegmentInputs
{
    lunorbit::ad::Variables<> vars;
    std::vector< std::string > parameters;
};

// The variables of a segmented propagation: x0, t0 (with epoch), and each model parameter: a vector of one value
// per segment for those in `segments`, otherwise a scalar from `parameters` or its nominal value.
SegmentInputs segment_variables(
    const dyn::Model& model, const lunorbit::Vec6d& x0, std::size_t count,
    const std::map< std::string, std::vector< double > >& segments, const std::map< std::string, double >& parameters,
    bool epoch )
{
    const auto fail = []( std::string message )
    { raise( lunorbit::Error{ .component = "dynamics.segments", .message = std::move( message ) } ); };
    for ( const auto& name : std::views::keys( segments ) )
    {
        if ( !model.parameter_index( name ) )
        {
            fail( std::format( "unknown parameter '{}' in segments", name ) );
        }
        if ( parameters.contains( name ) )
        {
            fail( std::format( "parameter '{}' in both segments and parameters", name ) );
        }
    }
    for ( const auto& name : std::views::keys( parameters ) )
    {
        if ( !model.parameter_index( name ) )
        {
            fail( std::format( "unknown parameter '{}'", name ) );
        }
    }
    SegmentInputs out;
    out.vars.add( "x0", x0 );
    if ( epoch )
    {
        out.vars.add( "t0", 0.0 );
    }
    const auto& described = model.description().parameters;
    for ( std::size_t k = 0; k < described.size(); ++k )
    {
        const std::string& name = described[k].name;
        out.parameters.push_back( name );
        if ( const auto s = segments.find( name ); s != segments.end() )
        {
            if ( s->second.size() != count )
            {
                fail( std::format( "segments['{}'] has {} values for {} segments", name, s->second.size(), count ) );
            }
            out.vars.add( name, std::span< const double >{ s->second } );
            continue;
        }
        const auto v = parameters.find( name );
        out.vars.add( name, v != parameters.end() ? v->second : model.parameters()[k] );
    }
    return out;
}

// Spec 0014, "Segments": propagate_segments with the variables of segment_variables.
PySegmentedArc propagate_segments_py(
    const dyn::Model& model, const Tdb& t0, const lunorbit::Vec6d& x0, const Tdb& t1,
    const std::vector< Tdb >& boundaries, const std::map< std::string, std::vector< double > >& segments,
    const std::map< std::string, double >& parameters, bool epoch, const Integrator& settings )
{
    using Global = lunorbit::math::Dual< double, lunorbit::math::Dynamic >;
    const std::size_t count = boundaries.size() + 1;
    SegmentInputs in = segment_variables( model, x0, count, segments, parameters, epoch );
    const auto x0_elements = unwrap( in.vars.elements( "x0" ) );
    lunorbit::Vec< Global, 6 > x0v;
    for ( int i = 0; i < 6; ++i )
    {
        x0v[i] = x0_elements[static_cast< std::size_t >( i )];
    }
    const auto p = unwrap( dyn::segment_parameter_values( model, in.vars, count ) );
    SegmentedPath arc = std::visit(
        [&]( const auto& s ) -> SegmentedPath
        {
            if ( epoch )
            {
                const Global t0v = unwrap( in.vars.scalar( "t0" ) );
                return unwrap( dyn::propagate_segments( model, t0, t0v, x0v, p, boundaries, t1, s ) );
            }
            return unwrap( dyn::propagate_segments( model, t0, x0v, p, boundaries, t1, s ) );
        },
        settings );
    return PySegmentedArc{
        .arc = std::move( arc ), .vars = std::move( in.vars ), .parameters = std::move( in.parameters ), .epoch = epoch
    };
}

} // namespace

NB_MODULE( _lunorbit, m )
{
    m.doc() = "lunorbit: flight dynamics. The universe, the trajectory and its flight, problems, orbit determination, "
              "products: each in its module.";
    m.attr( "__version__" ) = LUNORBIT_VERSION; // the CMake project's version (python/CMakeLists.txt)
    // A text that is no line of the type it is given for is an exception where it is taken, not a print on stderr too.
    nb::set_implicit_cast_warnings( false );
    // Registers the Python exception type lunorbit.Error for ErrorException.
    const nb::exception< ErrorException > error_type( m, "Error", PyExc_RuntimeError );

    // Epochs (spec 0042 section 4.1): before everything that takes or gives one.
    lunorbit_python::bind_time( m );

    // lunorbit.universe (spec 0042 section 4.2): the forces and their parts here (part 5 of section 4.5: what a
    // universe's dynamics and a model's are made of), then the stations' functions; the universe's classes by the
    // scenario's binder (which needs lunorbit.trajectory's adjustable values first).
    nb::module_ universe = m.def_submodule(
        "universe",
        "The universe: its bodies, axes, stations, spacecraft and dynamics with their forces, read from and written "
        "to its document, and evaluated: a point's state about another along named axes, the rotation and the "
        "transform between two axes; the stations' geometry." );
    // lunorbit.model (spec 0042 section 4.5, part 5): the engine's model, outside the interface's front.
    nb::module_ model = m.def_submodule(
        "model",
        "The engine's model: what a universe's dynamics builds (Universe.model). Its description and file (the model "
        "files the run and plan files name), the built Model, and the propagations of a model: with dense output, "
        "with partials to the start, the parameters and the epoch, and in segments. A script flies a universe "
        "(lunorbit.propagate, lunorbit.trajectory); this is the layer under it, for the model files, the transfer "
        "design's flights and the engine's own checks." );

    // Descriptions (the same types, fields and documentation as the documents'). The forces and their parts.
    bind_described< dyn::ShapeDescription >( universe, "Shape" );
    bind_described< dyn::ParameterDescription >( universe, "Parameter" );
    bind_described< dyn::PointMass >( universe, "PointMass" );
    bind_described< dyn::ZonalJ2 >( universe, "ZonalJ2" );
    bind_described< dyn::ThirdBody >( universe, "ThirdBody" );
    bind_described< dyn::SphericalHarmonics >( universe, "SphericalHarmonics" );
    bind_described< dyn::ExponentialAtmosphere >( universe, "ExponentialAtmosphere" );
    bind_described< dyn::Nrlmsise00Atmosphere >( universe, "Nrlmsise00Atmosphere" );
    bind_described< dyn::Drag >( universe, "Drag" );
    bind_described< dyn::SolarRadiationPressure >( universe, "SolarRadiationPressure" );
    bind_described< dyn::Empirical >( universe, "Empirical" );
    bind_described< dyn::Thrust >( universe, "Thrust" );
    bind_described< dyn::SolidTides >( universe, "SolidTides" );
    bind_described< dyn::CircularThreeBody >( universe, "CircularThreeBody" ); // spec 0032 section 11.2
    bind_described< dyn::Bicircular >( universe, "Bicircular" );
    bind_described< dyn::EarthOrientationDescription >( universe, "EarthOrientation" );
    bind_described< dyn::SpanDescription >( universe, "Span" );
    // Elements by reference, so that d.bodies[0].gm = ... changes d (a reference is valid until the list changes
    // size, as in C++).
    auto named = nb::bind_vector< std::vector< dyn::ParameterDescription >, nb::rv_policy::reference_internal >(
        universe, "ParameterList" );
    lunorbit_python::bind_names( named, "parameter" );
    nb::bind_vector< std::vector< dyn::ForceDescription >, nb::rv_policy::reference_internal >( universe, "ForceList" );
    nb::bind_vector< std::vector< std::filesystem::path > >( universe, "PathList" );

    // The model's own description: its body, spacecraft and dynamics are other types than the universe's.
    bind_described< dyn::BodyDescription >( model, "Body" );
    bind_described< dyn::ThrusterDescription >( model, "Thruster" );
    bind_described< dyn::SpacecraftDescription >( model, "Spacecraft" );
    nb::bind_vector< std::vector< dyn::BodyDescription >, nb::rv_policy::reference_internal >( model, "BodyList" );
    bind_described< dyn::DynamicsDescription >( model, "Dynamics" );
    auto description = bind_described< dyn::ModelDescription >( model, "ModelDescription" );

    // Models.
    nb::class_< dyn::Model >( model, "Model", "A built model: immutable, shareable between threads." )
        .def_static(
            "load", []( const std::filesystem::path& path ) { return unwrap( dyn::load_model( path ) ); }, "path"_a,
            nb::call_guard< nb::gil_scoped_release >(),
            "A model file read and built; its data files' paths relative to the file." )
        .def_prop_ro(
            "parameters", []( const dyn::Model& built )
            { return std::vector< double >( built.parameters().begin(), built.parameters().end() ); },
            "Nominal parameter values, in index order." )
        .def_prop_ro(
            "parameter_names",
            []( const dyn::Model& built )
            {
                std::vector< std::string > names;
                for ( const auto& p : built.description().parameters )
                {
                    names.push_back( p.name );
                }
                return names;
            } )
        .def( "parameter_index", &dyn::Model::parameter_index, "name"_a )
        .def_prop_ro( "span", &dyn::Model::span, "The span the model covers; None: no limit." )
        .def_prop_ro( "description", []( const dyn::Model& built ) { return built.description(); } );

    // The description's document (spec 0042 section 2, convention 1). No load: a description read from a path would
    // have lost the directory its data files are relative to by the time it is built (Model.load reads and builds).
    description
        .def_static(
            "read", []( std::string_view text, std::string_view file )
            { return unwrap( dyn::read_model( text, file ) ); }, "text"_a, nb::kw_only(), "file"_a = "",
            "A model description from YAML text; `file` names the text in an error." )
        .def( "write", &dyn::write_model, "Its document: YAML text that read reads back to the same description." )
        .def(
            "save", []( const dyn::ModelDescription& d, const std::filesystem::path& path )
            { lunorbit_python::save_document( dyn::write_model( d ), path, "python.model" ); }, "path"_a,
            "Its document written to a file (see write)." )
        .def_static( "schema", &dyn::model_schema, "The JSON Schema of model files." )
        .def(
            "build",
            []( const dyn::ModelDescription& d, const std::optional< std::filesystem::path >& directory )
            {
                const nb::gil_scoped_release release;
                return unwrap( dyn::build( d, { .base_directory = directory.value_or( std::filesystem::path{} ) } ) );
            },
            nb::kw_only(), "directory"_a = nb::none(),
            "The description checked and its model built; relative data files' paths are taken against `directory` "
            "(the working directory where none is given)." );

    m.def(
        "quantity",
        []( std::string_view text, std::string_view unit )
        {
            const auto v = lunorbit::config::parse_quantity_in( text, unit );
            if ( !v )
            {
                throw nb::value_error( v.error().c_str() );
            }
            return *v;
        },
        "text"_a, "unit"_a,
        "The value of 'value unit' text in the unit given, as lunorbit's files read units: quantity('10000 km', 'km') "
        "is 10000.0, quantity('0.3 N', 'mN') 300.0, quantity('53 deg', 'rad') 0.925...; symbols m, cm, mm, km, au, s, "
        "min, h, d, Hz, kHz, MHz, GHz, kg, g, N, mN, kN, rad, deg, with powers and one '/'. Decimal prefixes apply to "
        "the text (a value in its own unit reads exactly). ValueError for a missing unit, another dimension, an "
        "unknown symbol or a bad number." );

    // Propagation.
    nb::class_< PyTrajectory >( model, "Trajectory", "A propagated arc with dense output." )
        .def_prop_ro(
            "start", []( const PyTrajectory& t )
            { return std::visit( []( const auto& p ) { return p.start; }, t.trajectory ); } )
        .def_prop_ro(
            "end", []( const PyTrajectory& t )
            { return std::visit( []( const auto& p ) { return end_epoch( p ); }, t.trajectory ); } )
        .def_prop_ro(
            "x", []( const PyTrajectory& t )
            { return std::visit( []( const auto& p ) { return end_state( p ); }, t.trajectory ); }, "The final state." )
        .def_prop_ro(
            "steps", []( const PyTrajectory& t )
            { return std::visit( []( const auto& p ) { return steps( p ); }, t.trajectory ); },
            "Accepted steps (Stormer-Cowell: its steps and the DOP853 steps of its start and end piece)." )
        .def_prop_ro(
            "evaluations", []( const PyTrajectory& t )
            { return std::visit( []( const auto& p ) { return evaluations( p ); }, t.trajectory ); },
            "Evaluations of the dynamics." )
        .def(
            "state",
            []( const PyTrajectory& t, const Tdb& epoch )
            {
                return std::visit(
                    [&]( const auto& p ) { return lunorbit::Vec6d{ unwrap( p.state( epoch ) ) }; }, t.trajectory );
            },
            "epoch"_a, "The state at an epoch of the arc (dense output)." );
    model.def(
        "propagate",
        []( const dyn::Model& built, const Tdb& t0, const lunorbit::Vec6d& x0, const Tdb& t1, const std::string& method,
            std::optional< double > step, int order, std::optional< double > rtol, std::optional< double > atol,
            std::optional< double > max_step )
        {
            const auto f = built.dynamics();
            return std::visit(
                [&]< class I >( const I& settings )
                {
                    if constexpr ( std::same_as< I, dyn::Options > )
                    {
                        const dyn::Dop853Settings dop853{ .rtol = settings.rtol,
                                                          .atol = settings.atol,
                                                          .h_max = settings.h_max };
                        return PyTrajectory{ unwrap( dyn::propagate( f, dop853, t0, x0, t1 ) ) };
                    }
                    else
                    {
                        auto s = settings;
                        if ( s.step == 0.0 )
                        {
                            s.step = unwrap( dyn::stormer_cowell_step( built, x0, s.order ) );
                        }
                        return PyTrajectory{ unwrap( dyn::propagate_stormer_cowell( f, s, t0, x0, t1 ) ) };
                    }
                },
                integrator( method, rtol, atol, step, order, max_step ) );
        },
        "model"_a, "t0"_a, "x0"_a, "t1"_a, nb::kw_only(), "method"_a = "dop853", "step"_a = nb::none(), "order"_a = 10,
        "rtol"_a = nb::none(), "atol"_a = nb::none(), "max_step"_a = nb::none(),
        nb::call_guard< nb::gil_scoped_release >(),
        "Propagates x0 = (r [km], v [km/s]) from t0 to t1 with the nominal parameters. method='dop853' (default: rtol "
        "= atol = 1e-12, and `max_step`, the largest step [s], None: the tolerance alone) or 'stormer_cowell' (a fixed "
        "step in seconds, by default from the step rule for orders 8, 10 and 12; the order 4 to 14; rtol and atol of "
        "its DOP853 start and end piece, default 1e-13)." );

    nb::class_< dyn::LocalDerivatives >( model, "Derivatives", "The state and its derivatives at an epoch of an arc." )
        .def_ro( "x", &dyn::LocalDerivatives::x )
        .def_ro( "phi", &dyn::LocalDerivatives::phi, "d x / d x0 (the state transition matrix)" )
        .def_ro( "psi", &dyn::LocalDerivatives::psi, "d x / d p, one column per model parameter" )
        .def_ro( "chi", &dyn::LocalDerivatives::chi, "d x / d t0 (zero without epoch partials)" );
    nb::class_< PyArc >( model, "Arc", "A propagated arc with derivatives with respect to x0, the parameters and t0." )
        .def(
            "at", []( const PyArc& a, const Tdb& epoch )
            { return std::visit( [&]( const auto& arc ) { return unwrap( arc.local( epoch ) ); }, a.arc ); }, "epoch"_a,
            "The state, the STM and the parameter (and epoch) derivatives at an epoch of the arc." );
    model.def(
        "propagate_derivatives",
        []( const dyn::Model& built, const Tdb& t0, const lunorbit::Vec6d& x0, const Tdb& t1,
            const std::map< std::string, double >& parameters, bool epoch, const std::string& method,
            std::optional< double > step, int order, std::optional< double > rtol, std::optional< double > atol,
            std::optional< double > max_step )
        {
            using Global = lunorbit::math::Dual< double, lunorbit::math::Dynamic >;
            lunorbit::ad::Variables vars;
            const auto x0v = vars.add( "x0", x0 );
            std::vector< Global > p;
            for ( const double v : built.parameters() )
            {
                p.emplace_back( v );
            }
            for ( const auto& [name, value] : parameters )
            {
                const auto k = built.parameter_index( name );
                if ( !k )
                {
                    raise(
                        lunorbit::Error{ .component = "dynamics.model",
                                         .message = std::format( "unknown parameter '{}'", name ) } );
                }
                p[*k] = Global{ value };
            }
            const auto settings = integrator( method, rtol, atol, step, order, max_step );
            return std::visit(
                [&]( const auto& s )
                {
                    if ( epoch )
                    {
                        const auto t0v = vars.add( "t0", 0.0 );
                        return PyArc{ unwrap( dyn::propagate_boundary( built, t0, t0v, x0v, p, t1, s ) ) };
                    }
                    return PyArc{ unwrap( dyn::propagate_boundary( built, t0, x0v, p, t1, s ) ) };
                },
                settings );
        },
        "model"_a, "t0"_a, "x0"_a, "t1"_a, nb::kw_only(), "parameters"_a = std::map< std::string, double >{},
        "epoch"_a = false, "method"_a = "dop853", "step"_a = nb::none(), "order"_a = 10, "rtol"_a = nb::none(),
        "atol"_a = nb::none(), "max_step"_a = nb::none(), nb::keep_alive< 0, 1 >(),
        nb::call_guard< nb::gil_scoped_release >(),
        "Propagates with derivatives with respect to x0, every model parameter (values from `parameters`, nominal "
        "otherwise) and, with epoch=True, the initial epoch. method, step, order, rtol, atol and max_step as for "
        "propagate." );

    nb::class_< SegmentDerivatives >(
        model, "SegmentDerivatives", "The state of a segmented arc and its derivatives at an epoch." )
        .def_ro( "x", &SegmentDerivatives::x )
        .def_ro( "phi", &SegmentDerivatives::phi, "d x / d x0 (the state transition matrix)" )
        .def_ro( "chi", &SegmentDerivatives::chi, "d x / d t0 (zero without epoch partials)" )
        .def_ro(
            "psi", &SegmentDerivatives::psi,
            "d x / d p by parameter name: one column, or one per segment for a parameter in `segments`" );
    nb::class_< PySegmentedArc >( model, "SegmentedArc", "An arc in segments, with parameter values per segment." )
        .def_prop_ro(
            "epochs",
            []( const PySegmentedArc& a ) { return std::visit( []( const auto& arc ) { return arc.epochs; }, a.arc ); },
            "t0, the boundaries and t1." )
        .def_prop_ro(
            "steps", []( const PySegmentedArc& a )
            { return std::visit( []( const auto& arc ) { return arc.accepted(); }, a.arc ); },
            "Accepted steps of all segments." )
        .def_prop_ro(
            "evaluations", []( const PySegmentedArc& a )
            { return std::visit( []( const auto& arc ) { return arc.evaluations(); }, a.arc ); },
            "Evaluations of the dynamics." )
        .def( "at", &PySegmentedArc::at, "epoch"_a, "The state and its derivatives at an epoch of the arc." );
    model.def(
        "propagate_segments",
        []( const dyn::Model& built, const Tdb& t0, const lunorbit::Vec6d& x0, const Tdb& t1,
            const std::vector< Tdb >& boundaries, const std::map< std::string, std::vector< double > >& segments,
            const std::map< std::string, double >& parameters, bool epoch, const std::string& method,
            std::optional< double > step, int order, std::optional< double > rtol, std::optional< double > atol,
            std::optional< double > max_step )
        {
            return propagate_segments_py(
                built, t0, x0, t1, boundaries, segments, parameters, epoch,
                integrator( method, rtol, atol, step, order, max_step ) );
        },
        "model"_a, "t0"_a, "x0"_a, "t1"_a, nb::kw_only(), "boundaries"_a = std::vector< Tdb >{},
        "segments"_a = std::map< std::string, std::vector< double > >{},
        "parameters"_a = std::map< std::string, double >{}, "epoch"_a = false, "method"_a = "dop853",
        "step"_a = nb::none(), "order"_a = 10, "rtol"_a = nb::none(), "atol"_a = nb::none(), "max_step"_a = nb::none(),
        nb::keep_alive< 0, 1 >(), nb::call_guard< nb::gil_scoped_release >(),
        "Propagates in segments split at `boundaries` (epochs strictly between t0 and t1), with derivatives with "
        "respect to x0, every model parameter and, with epoch=True, the initial epoch. A parameter in `segments` "
        "takes one value per segment (len(boundaries) + 1 values); the others one value, from `parameters` or "
        "nominal. method, step, order, rtol, atol and max_step as for propagate." );

    // lunorbit.products' native area (spec 0042 section 4.5, part 4): the orbit ephemeris message's classes here,
    // before the signatures that name them (a prediction's `oem`, the passes, the TLE's fit); the passes, the TLEs,
    // the events and the ephemerides below; the public module is python/lunorbit/products.py.
    nb::module_ products = m.def_submodule( "_products", "The native part of lunorbit.products: see that module." );
    lunorbit_python::bind_products( products );
    // The stations' functions (lunorbit.universe, made above).
    lunorbit_python::bind_stations( universe );
    // lunorbit.trajectory (spec 0042 section 4.3), filled by the scenario's binder after the interval sets, which
    // the flight's signatures name.
    nb::module_ trajectory = m.def_submodule(
        "trajectory",
        "The trajectory: a spacecraft's timeline of control points, arcs, impulses and matches, read from and written "
        "to its document, and flown; propagate, the flight of one orbit from a state; the flight, which answers for "
        "the spacecraft's state, its mass and any function's value at epochs, for the crossings and for the times a "
        "condition holds, as interval sets." );
    lunorbit_python::bind_intervals( trajectory );
    // lunorbit.orbits' native area (spec 0042 section 4.4): the rows' functions here, the documents' orbits by the
    // scenario's binder; the public module is python/lunorbit/orbits.py, which adds what is written in Python.
    nb::module_ orbits = m.def_submodule( "_orbits", "The native part of lunorbit.orbits: see that module." );
    lunorbit_python::bind_orbit_functions( orbits );
    lunorbit_python::bind_elements( model );
    lunorbit_python::bind_passes( products );
    lunorbit_python::bind_tle( products );
    lunorbit_python::bind_events( products );
    lunorbit_python::bind_ephemeris( products );
    // lunorbit.problem's native area (spec 0042 section 4.5): the solver's report here, the problem, the scenario
    // and the solve by the scenario's binder; the public module is python/lunorbit/problem.py, with the tools
    // written in Python (scans, drafts, finite burns).
    nb::module_ problem = m.def_submodule( "_problem", "The native part of lunorbit.problem: see that module." );
    lunorbit_python::bind_solver( m, problem );
#ifdef LUNORBIT_PYTHON_TRANSFERS
    // lunorbit.transfer's native area (spec 0042 section 4.5, part 2), in the builds with the transfer design alone
    // (LUNORBIT_TRANSFER_DESIGN, python/CMakeLists.txt); the public module is python/lunorbit/transfer.py.
    nb::module_ transfer = m.def_submodule( "_transfer", "The native part of lunorbit.transfer: see that module." );
    lunorbit_python::bind_transfers( transfer );
#endif
    lunorbit_python::bind_scenario( m );
    // lunorbit.od's and lunorbit.plan's native areas (spec 0042 section 4.5, part 3), after the classes their
    // signatures name (the universe, the documents' orbits, the OEM): the prediction before the result that gives it;
    // the public modules are python/lunorbit/od.py and plan.py.
    nb::module_ od = m.def_submodule( "_od", "The native part of lunorbit.od: see that module." );
    nb::module_ plan = m.def_submodule( "_plan", "The native part of lunorbit.plan: see that module." );
    lunorbit_python::bind_prediction( od );
    lunorbit_python::bind_tracking( od );
    lunorbit_python::bind_estimation( model, od );
    lunorbit_python::bind_runs( od, plan );
    lunorbit_python::bind_tables( m );
    // The generated classes' constructors, with their signatures, once every class is bound (spec 0032 section 8.2).
    lunorbit_python::finish_described();
    lunorbit_python::bind_printed( m );
}
