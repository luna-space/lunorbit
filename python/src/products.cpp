// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Python bindings of lunorbit.products' orbit ephemeris messages (spec 0017; spec 0042 section 4.5, part 4): CCSDS OEM
// messages (their structure, read and written by the documents' methods, time tags as epochs, interpolation), the
// grid and the message of a flight's states (lunorbit.products.oem's natives), and lunorbit.od's Prediction, the
// predicted orbit with its covariance and its OEM (part 3). Time tags are text in the segment's time system
// ("2026-10-01T00:00:00.000000000").
#include "lunorbit/estimation/host/products.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <map>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <nanobind/eigen/dense.h>
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/bind_vector.h>
#include <nanobind/stl/filesystem.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>
#include <nanobind/stl/vector.h>

#include "lunorbit/estimation/host/prediction.hpp"
#include "lunorbit/estimation/host/run.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/calendar.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

#include "common.hpp"

// The segments by reference (oem.segments[0].metadata.object_name = ... changes the message).
NB_MAKE_OPAQUE( std::vector< lunorbit::time_frames::OemSegment > )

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

namespace est = lunorbit::estimation;
namespace tf = lunorbit::time_frames;
using namespace nb::literals;

[[noreturn]] void fail( std::string message )
{
    raise( lunorbit::Error{ .component = "estimation.python", .message = std::move( message ) } );
}

using Rows3 = Eigen::Matrix< double, Eigen::Dynamic, 3, Eigen::RowMajor >;
using Rows6 = Eigen::Matrix< double, Eigen::Dynamic, 6, Eigen::RowMajor >;

constexpr int tag_digits = 9; // time tags as text in Python: to the nanosecond

std::string text( const tf::DateTime& t )
{
    return tf::format_time_tag( t, tag_digits );
}

tf::DateTime tag( std::string_view s )
{
    return unwrap( tf::parse_time_tag( s ) );
}

// A message's step as its whole seconds: 60 and 60.0 (lunorbit.MINUTE) alike.
std::int64_t whole_seconds( double step )
{
    constexpr double most = 1e15; // every whole number below it is a double's and an integer's
    if ( !( std::abs( step ) < most ) || std::floor( step ) != step )
    {
        fail( std::format( "step {} s: the time tags are a whole number of seconds apart", step ) );
    }
    return static_cast< std::int64_t >( step );
}

std::optional< std::string > optional_text( const std::optional< tf::DateTime >& t )
{
    return t ? std::optional< std::string >{ text( *t ) } : std::nullopt;
}

std::optional< tf::DateTime > optional_tag( const std::optional< std::string >& s )
{
    return s ? std::optional< tf::DateTime >{ tag( *s ) } : std::nullopt;
}

// A time tag property of T (DateTime member M) as text.
template< class T, tf::DateTime T::* M >
void tag_property( nb::class_< T >& c, const char* name, const char* doc )
{
    c.def_prop_rw(
        name, []( const T& x ) { return text( x.*M ); }, []( T& x, std::string_view s ) { x.*M = tag( s ); }, doc );
}

template< class T, std::optional< tf::DateTime > T::* M >
void optional_tag_property( nb::class_< T >& c, const char* name, const char* doc )
{
    c.def_prop_rw(
        name, []( const T& x ) { return optional_text( x.*M ); },
        []( T& x, const std::optional< std::string >& s ) { x.*M = optional_tag( s ); }, doc );
}

void bind_header( nb::module_& m )
{
    nb::class_< tf::OemHeader > c( m, "OemHeader", "The header of an OEM (CCSDS 502.0-B-3, table 5-2)." );
    c.def( nb::init<>() )
        .def_rw( "version", &tf::OemHeader::version, "'3.0' or '2.0' are written; '1.0' is also read." )
        .def_rw( "comments", &tf::OemHeader::comments )
        .def_rw( "classification", &tf::OemHeader::classification, "Version 3.0 only; '': none." )
        .def_rw( "originator", &tf::OemHeader::originator )
        .def_rw( "message_id", &tf::OemHeader::message_id, "Version 3.0 only; '': none." );
    tag_property< tf::OemHeader, &tf::OemHeader::creation_date >( c, "creation_date", "UTC, as text." );
}

void bind_metadata( nb::module_& m )
{
    nb::class_< tf::OemMetadata > c( m, "OemMetadata", "The metadata of an OEM segment (table 5-3)." );
    c.def( nb::init<>() )
        .def_rw( "comments", &tf::OemMetadata::comments )
        .def_rw( "object_name", &tf::OemMetadata::object_name )
        .def_rw( "object_id", &tf::OemMetadata::object_id )
        .def_rw( "center_name", &tf::OemMetadata::center_name )
        .def_rw( "ref_frame", &tf::OemMetadata::ref_frame )
        .def_rw( "time_system", &tf::OemMetadata::time_system )
        .def_rw( "interpolation", &tf::OemMetadata::interpolation, "LAGRANGE, HERMITE, LINEAR, ...; '': none." )
        .def_rw( "interpolation_degree", &tf::OemMetadata::interpolation_degree );
    tag_property< tf::OemMetadata, &tf::OemMetadata::start_time >( c, "start_time", "In the time system." );
    tag_property< tf::OemMetadata, &tf::OemMetadata::stop_time >( c, "stop_time", "In the time system." );
    optional_tag_property< tf::OemMetadata, &tf::OemMetadata::ref_frame_epoch >( c, "ref_frame_epoch", "Or None." );
    optional_tag_property< tf::OemMetadata, &tf::OemMetadata::useable_start_time >(
        c, "useable_start_time", "Or None." );
    optional_tag_property< tf::OemMetadata, &tf::OemMetadata::useable_stop_time >( c, "useable_stop_time", "Or None." );
}

void bind_segment( nb::module_& m )
{
    nb::class_< tf::OemSegment >(
        m, "OemSegment", "A metadata block, its ephemeris data and its covariance data; states in REF_FRAME." )
        .def( nb::init<>() )
        .def_rw( "metadata", &tf::OemSegment::metadata )
        .def_rw( "comments", &tf::OemSegment::comments, "At the start of the ephemeris data." )
        .def_rw( "covariance_comments", &tf::OemSegment::covariance_comments )
        .def_prop_ro(
            "epochs",
            []( const tf::OemSegment& s )
            {
                std::vector< std::string > out;
                out.reserve( s.states.size() );
                for ( const auto& x : s.states )
                {
                    out.push_back( text( x.epoch ) );
                }
                return out;
            },
            "The time tags of the states, as text." )
        .def_prop_ro(
            "states",
            []( const tf::OemSegment& s )
            {
                Rows6 out( static_cast< Eigen::Index >( s.states.size() ), 6 );
                for ( std::size_t i = 0; i < s.states.size(); ++i )
                {
                    out.row( static_cast< Eigen::Index >( i ) ) = s.states[i].x.transpose();
                }
                return out;
            },
            "Positions and velocities, one row per state [km, km/s]." )
        .def(
            "set_states",
            []( tf::OemSegment& s, const std::vector< std::string >& epochs, const Rows6& states )
            {
                if ( static_cast< Eigen::Index >( epochs.size() ) != states.rows() )
                {
                    throw nb::value_error(
                        std::format( "{} time tags for {} states", epochs.size(), states.rows() ).c_str() );
                }
                std::vector< tf::OemState > out;
                out.reserve( epochs.size() );
                for ( std::size_t i = 0; i < epochs.size(); ++i )
                {
                    out.push_back(
                        tf::OemState{ .epoch = tag( epochs[i] ),
                                      .x = states.row( static_cast< Eigen::Index >( i ) ).transpose(),
                                      .acceleration = {} } );
                }
                s.states = std::move( out );
            },
            "epochs"_a, "states"_a,
            "The ephemeris data replaced: a row of `states` [km, km/s] in REF_FRAME at each of the time tags `epochs`, "
            "in TIME_SYSTEM and ascending; no accelerations." )
        .def_prop_ro(
            "accelerations",
            []( const tf::OemSegment& s ) -> std::optional< Rows3 >
            {
                Rows3 out( static_cast< Eigen::Index >( s.states.size() ), 3 );
                for ( std::size_t i = 0; i < s.states.size(); ++i )
                {
                    if ( !s.states[i].acceleration )
                    {
                        return std::nullopt;
                    }
                    out.row( static_cast< Eigen::Index >( i ) ) = s.states[i].acceleration->transpose();
                }
                return out;
            },
            "Accelerations, one row per state [km/s^2]; None unless every state has one." )
        .def_prop_ro(
            "covariance_epochs",
            []( const tf::OemSegment& s )
            {
                std::vector< std::string > out;
                out.reserve( s.covariances.size() );
                for ( const auto& c : s.covariances )
                {
                    out.push_back( text( c.epoch ) );
                }
                return out;
            } )
        .def_prop_ro(
            "covariance_frames",
            []( const tf::OemSegment& s )
            {
                std::vector< std::string > out;
                out.reserve( s.covariances.size() );
                for ( const auto& c : s.covariances )
                {
                    out.push_back( c.frame.empty() ? s.metadata.ref_frame : c.frame );
                }
                return out;
            },
            "COV_REF_FRAME of each matrix (REF_FRAME when not given)." )
        .def_prop_ro(
            "covariances",
            []( const tf::OemSegment& s )
            {
                std::vector< lunorbit::Mat6d > out;
                out.reserve( s.covariances.size() );
                for ( const auto& c : s.covariances )
                {
                    out.push_back( c.matrix );
                }
                return out;
            },
            "6x6 matrices [km^2, km^2/s, km^2/s^2]." )
        .def(
            "epoch",
            []( const tf::OemSegment& s, std::size_t i )
            {
                if ( i >= s.states.size() )
                {
                    throw nb::index_error();
                }
                return unwrap( tf::oem_epoch( s.states[i].epoch, s.metadata.time_system ) );
            },
            "i"_a, "The time tag of state i as an Epoch (TDB; spec 0017 (1))." )
        .def(
            "interpolate",
            []( const tf::OemSegment& s, std::string_view t ) { return unwrap( tf::interpolate( s, tag( t ) ) ); },
            "tag"_a, "The state at a time tag (text, in the time system) by the segment's Lagrange interpolation." )
        .def(
            "state",
            []( const tf::OemSegment& s, const Tdb& t )
            {
                const auto label = unwrap( tf::oem_time_tag( t, s.metadata.time_system ) );
                return unwrap( tf::interpolate( s, label ) );
            },
            "t"_a, "The state at an Epoch (TDB) by the segment's Lagrange interpolation." );
    nb::bind_vector< std::vector< tf::OemSegment >, nb::rv_policy::reference_internal >( m, "OemSegmentList" );
}

// Many epochs: a sequence of them, or a grid read as its start and its seconds (epoch.hpp).
using TdbEpochs = EpochList< tf::TimeScale::TDB >;
using Stack6 = nb::ndarray< nb::numpy, double, nb::shape< -1, 6, 6 > >;

// The prediction (spec 0042 section 4.5, part 3): what OdResult.predict gives, with its OEM as a method.
void bind_prediction( nb::module_& od )
{
    nb::class_< PyPrediction >(
        od, "Prediction",
        "The predicted orbit and its covariance (spec 0017 (2) to (4)): what OdResult.predict gives. It holds the "
        "result it continues." )
        .def_prop_ro(
            "arc_start", []( const PyPrediction& p ) { return p.p().t0; }, "The OD arc's start." )
        .def_prop_ro(
            "start", []( const PyPrediction& p ) { return p.p().from; }, "Where the prediction starts." )
        .def_prop_ro(
            "end", []( const PyPrediction& p ) { return p.p().to; }, "Where it ends." )
        .def_prop_ro(
            "columns", []( const PyPrediction& p ) { return p.p().columns; },
            "The OD's columns of q, then 'consider:<name>' per consider parameter." )
        .def_prop_ro(
            "parameters", []( const PyPrediction& p ) { return p.p().parameters; },
            "The prediction's parameter values by name (eq. (3))." )
        .def(
            "state", []( const PyPrediction& p, const Tdb& epoch ) { return unwrap( p.p().state( epoch ) ); },
            "epoch"_a,
            "The state at an epoch in [arc_start, end], about the dynamics' centre in ICRF [km, km/s]; a list or a "
            "grid of epochs gives a row an epoch." )
        .def(
            "state",
            []( const PyPrediction& p, const TdbEpochs& epochs )
            {
                Rows6 out( static_cast< Eigen::Index >( epochs.epochs.size() ), 6 );
                for ( std::size_t i = 0; i < epochs.epochs.size(); ++i )
                {
                    out.row( static_cast< Eigen::Index >( i ) ) = unwrap( p.p().state( epochs.epochs[i] ) ).transpose();
                }
                return out;
            },
            "epoch"_a )
        .def(
            "covariance", []( const PyPrediction& p, const Tdb& epoch )
            { return Eigen::Matrix< double, 6, 6, Eigen::RowMajor >{ unwrap( p.p().state_covariance( epoch ) ) }; },
            "epoch"_a,
            "The state's 6 x 6 covariance at an epoch (ICRF), eq. (4); a list or a grid of epochs gives n x 6 x 6." )
        .def(
            "covariance",
            []( const PyPrediction& p, const TdbEpochs& epochs )
            {
                const std::size_t n = epochs.epochs.size();
                auto values = std::make_unique< double[] >( n * 36 ); // NOLINT(*-avoid-c-arrays): the array's buffer
                std::size_t at = 0;
                for ( const Tdb& epoch : epochs.epochs )
                {
                    const lunorbit::Mat6d c = unwrap( p.p().state_covariance( epoch ) );
                    for ( Eigen::Index i = 0; i < 6; ++i )
                    {
                        for ( Eigen::Index j = 0; j < 6; ++j )
                        {
                            values[at++] = c( i, j );
                        }
                    }
                }
                // The array owns the buffer through a capsule.
                double* data = values.release();
                const nb::capsule owner{ data, []( void* held ) noexcept
                                         { delete[] static_cast< double* >( held ); } }; // NOLINT
                return Stack6{ data, { n, 6, 6 }, owner };
            },
            "epoch"_a )
        .def(
            "oem",
            []( const PyPrediction& p, const Tdb& start, const Tdb& stop, const std::string& object_name,
                const std::string& originator, double step, int covariance_every, const std::string& time_system,
                const std::string& frame, const std::string& itrf_name, const std::string& covariance_frame,
                const std::string& object_id, const std::optional< std::string >& creation_date,
                const std::string& version, int interpolation_degree, const std::vector< std::string >& comments )
            {
                if ( frame != "GCRF" && frame != "ITRF" )
                {
                    fail( std::format( "frame '{}': 'GCRF' or 'ITRF'", frame ) );
                }
                if ( covariance_frame != "RTN" && covariance_frame != "REF_FRAME" )
                {
                    fail( std::format( "covariance_frame '{}': 'RTN' or 'REF_FRAME'", covariance_frame ) );
                }
                const est::OemProductSettings s{
                    .start = start,
                    .stop = stop,
                    .step = whole_seconds( step ),
                    .covariance_every = covariance_every,
                    .time_system = time_system,
                    .frame = frame == "GCRF" ? est::OemFrame::Gcrf : est::OemFrame::Itrf,
                    .itrf_name = itrf_name,
                    .covariance_frame =
                        covariance_frame == "RTN" ? est::CovarianceFrame::Rtn : est::CovarianceFrame::Reference,
                    .object_name = object_name,
                    .object_id = object_id,
                    .originator = originator,
                    .creation_date = creation_date ? tag( *creation_date ) : est::utc_now(),
                    .version = version,
                    .interpolation_degree = interpolation_degree,
                    .comments = comments,
                };
                return unwrap( est::oem_product( p.p(), s ) );
            },
            "start"_a, "stop"_a, nb::kw_only(), "object_name"_a, "originator"_a, "step"_a = 60.0,
            "covariance_every"_a = 5, "time_system"_a = "UTC", "frame"_a = "GCRF", "itrf_name"_a = "ITRF2000",
            "covariance_frame"_a = "RTN", "object_id"_a = "UNKNOWN", "creation_date"_a = nb::none(),
            "version"_a = "3.0", "interpolation_degree"_a = 8, "comments"_a = std::vector< std::string >{},
            nb::call_guard< nb::gil_scoped_release >(),
            "The prediction over [start, stop] as an OEM of one segment (spec 0017, 'The product'): time tags every "
            "`step` seconds (a whole number) of `time_system` (UTC, TAI, TT, GPS or TDB), states in GCRF or ITRF "
            "(REF_FRAME `itrf_name`), a covariance at every `covariance_every`-th tag in RTN or REF_FRAME, LAGRANGE "
            "interpolation of the degree (0: none); creation_date (UTC, text) defaults to now." );
}

} // namespace

// A segment's first and last state as epochs.
struct SegmentSpan
{
    Tdb start;
    Tdb stop;
};

std::vector< SegmentSpan > spans_of( const tf::Oem& o )
{
    if ( o.segments.empty() )
    {
        fail( "a message without segments" );
    }
    std::vector< SegmentSpan > out;
    out.reserve( o.segments.size() );
    for ( const tf::OemSegment& s : o.segments )
    {
        if ( s.states.empty() )
        {
            fail( "a segment without states" );
        }
        out.push_back(
            { .start = unwrap( tf::oem_epoch( s.states.front().epoch, s.metadata.time_system ) ),
              .stop = unwrap( tf::oem_epoch( s.states.back().epoch, s.metadata.time_system ) ) } );
    }
    return out;
}

// The message's state at an epoch: its segment's interpolation, the later segment's where two meet; 1 us of slack
// at a segment's ends for the round trip of TDB and the time tags (spec 0017, "Interpolation").
lunorbit::Vec6d state_in( const tf::Oem& o, std::span< const SegmentSpan > spans, const Tdb& t )
{
    const tf::Duration slack = tf::Duration::from_microseconds( 1 );
    for ( std::size_t k = spans.size(); k-- > 0; )
    {
        if ( t < spans[k].start - slack || spans[k].stop + slack < t )
        {
            continue;
        }
        const tf::OemSegment& s = o.segments[k];
        const Tdb inside = std::clamp( t, spans[k].start, spans[k].stop );
        return unwrap( tf::interpolate( s, unwrap( tf::oem_time_tag( inside, s.metadata.time_system ) ) ) );
    }
    fail( std::format( "{} is in none of the message's segments", t ) );
}

est::OemFrame frame_named( const std::string& frame )
{
    if ( frame != "GCRF" && frame != "ITRF" )
    {
        fail( std::format( "frame '{}': 'GCRF' or 'ITRF'", frame ) );
    }
    return frame == "GCRF" ? est::OemFrame::Gcrf : est::OemFrame::Itrf;
}

void bind_products( nb::module_& m )
{
    bind_header( m );
    bind_metadata( m );
    bind_segment( m );
    nb::class_< tf::Oem >(
        m, "Oem",
        "A CCSDS Orbit Ephemeris Message (spec 0017): its header and its segments. `load` and `read` give one from a "
        "KVN file or its text, `write` and `save` the text; lunorbit.products.oem makes a flight's, a prediction's "
        "`oem` its own." )
        .def( nb::init<>() )
        .def_rw( "header", &tf::Oem::header )
        .def_rw( "segments", &tf::Oem::segments )
        .def_static(
            "load", []( const std::filesystem::path& p ) { return unwrap( tf::read_oem( p ) ); }, "path"_a,
            "An OEM from a KVN file (versions 1.0, 2.0 and 3.0)." )
        .def_static(
            "read", []( std::string_view s ) { return unwrap( tf::parse_oem( s ) ); }, "text"_a,
            "An OEM from KVN text (versions 1.0, 2.0 and 3.0)." )
        .def(
            "write", []( const tf::Oem& o, int digits )
            { return unwrap( tf::format_oem( o, { .epoch_digits = digits } ) ); }, nb::kw_only(), "epoch_digits"_a = 6,
            "The message as KVN text, the time tags with `epoch_digits` decimals of a second; an error for what the "
            "standard forbids." )
        .def(
            "save",
            []( const tf::Oem& o, const std::filesystem::path& p, int digits )
            {
                if ( auto r = tf::write_oem( p, o, { .epoch_digits = digits } ); !r )
                {
                    raise( r.error() );
                }
            },
            "path"_a, nb::kw_only(), "epoch_digits"_a = 6, "The message written as a KVN file (see write)." )
        .def(
            "__repr__",
            []( const tf::Oem& o )
            {
                std::size_t states = 0;
                for ( const tf::OemSegment& g : o.segments )
                {
                    states += g.states.size();
                }
                if ( o.segments.empty() || o.segments.front().states.empty() || o.segments.back().states.empty() )
                {
                    return std::format( "Oem({} segments, {} states)", o.segments.size(), states );
                }
                const tf::OemSegment& first = o.segments.front();
                return std::format(
                    "Oem({}, {} segment{}, {} states, {} to {} {})", first.metadata.object_name, o.segments.size(),
                    o.segments.size() == 1 ? "" : "s", states, text( first.states.front().epoch ),
                    text( o.segments.back().states.back().epoch ), first.metadata.time_system );
            } )
        .def_prop_ro(
            "start", []( const tf::Oem& o ) { return spans_of( o ).front().start; }, "Its first state's epoch." )
        .def_prop_ro(
            "stop", []( const tf::Oem& o ) { return spans_of( o ).back().stop; }, "Its last state's epoch." )
        .def(
            "state",
            []( const tf::Oem& o, const Tdb& epoch )
            {
                const auto spans = spans_of( o );
                return state_in( o, spans, epoch );
            },
            "epoch"_a,
            "The state at an epoch by its segment's interpolation (the later segment's where two meet), "
            "[x, y, z, vx, vy, vz] in km and km/s about the segment's centre in its frame; a list or a grid of "
            "epochs gives a row an epoch." )
        .def(
            "state",
            []( const tf::Oem& o, const TdbEpochs& epochs )
            {
                const auto spans = spans_of( o );
                Rows6 out( static_cast< Eigen::Index >( epochs.epochs.size() ), 6 );
                for ( std::size_t i = 0; i < epochs.epochs.size(); ++i )
                {
                    out.row( static_cast< Eigen::Index >( i ) ) = state_in( o, spans, epochs.epochs[i] ).transpose();
                }
                return out;
            },
            "epoch"_a );

    // lunorbit.products.oem's natives (spec 0042 section 4.5, part 4, (1)): the grid's epochs, then the message of
    // the states the flight has there.
    m.def(
        "_oem_epochs",
        []( const Tdb& start, const Tdb& stop, double step, const std::string& time_system )
        {
            const est::OemProductSettings s{
                .start = start, .stop = stop, .step = whole_seconds( step ), .time_system = time_system
            };
            const auto tags = unwrap( est::oem_tags( s ) );
            std::vector< Tdb > out;
            out.reserve( tags.size() );
            for ( const est::OemTag& tag : tags )
            {
                // The grid's ends within 1 us of start and stop: kept inside (the round trip of spec 0017 (1)).
                out.push_back( std::clamp( tag.epoch, start, stop ) );
            }
            return out;
        },
        "start"_a, "stop"_a, nb::kw_only(), "step"_a, "time_system"_a,
        "The epochs of an OEM's time tags (spec 0017, 'The product'): whole multiples of `step` seconds of "
        "`time_system` from the first at or after `start` to the last at or before `stop`." );
    m.def(
        "_states_oem",
        []( const Rows6& states, const Tdb& start, const Tdb& stop, double step, const std::string& time_system,
            const std::string& center, const std::string& frame, const std::string& itrf_name,
            const std::string& object_name, const std::string& originator, const std::string& object_id,
            const std::optional< std::string >& creation_date, const std::string& version, int interpolation_degree,
            const std::vector< std::string >& comments, const std::vector< Tdb >& breaks )
        {
            const est::OemProductSettings s{
                .start = start,
                .stop = stop,
                .step = whole_seconds( step ),
                .covariance_every = 0,
                .time_system = time_system,
                .frame = frame_named( frame ),
                .itrf_name = itrf_name,
                .object_name = object_name,
                .object_id = object_id,
                .originator = originator,
                .creation_date = creation_date ? tag( *creation_date ) : est::utc_now(),
                .version = version,
                .interpolation_degree = interpolation_degree,
                .comments = comments,
                .breaks = breaks,
            };
            std::vector< lunorbit::Vec6d > rows;
            rows.reserve( static_cast< std::size_t >( states.rows() ) );
            for ( Eigen::Index i = 0; i < states.rows(); ++i )
            {
                rows.emplace_back( states.row( i ).transpose() );
            }
            return unwrap( est::states_oem( s, rows, center ) );
        },
        "states"_a, "start"_a, "stop"_a, nb::kw_only(), "step"_a, "time_system"_a, "center"_a, "frame"_a, "itrf_name"_a,
        "object_name"_a, "originator"_a, "object_id"_a, "creation_date"_a, "version"_a, "interpolation_degree"_a,
        "comments"_a, "breaks"_a,
        "The message of states at _oem_epochs' time tags, a row each as the message writes them (about `center`, in "
        "`frame`); a new segment at the first tag at or after each of `breaks`." );
}

} // namespace
} // namespace lunorbit_unity_id

void bind_products( nb::module_& m )
{
    lunorbit_unity_id::bind_products( m );
}

void bind_prediction( nb::module_& od )
{
    lunorbit_unity_id::bind_prediction( od );
}

} // namespace lunorbit_python
