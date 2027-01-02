// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The crossings of functions along a flight and their values at epochs (spec 0037 section 3).
#include "lunorbit/problem/host/crossings.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "lunorbit/math/roots.hpp"
#include "lunorbit/problem/host/problem_config.hpp"
#include "lunorbit/problem/host/problem_rows.hpp"

namespace lunorbit::problem
{

namespace
{

using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;
namespace ri = detail::rows_impl;

[[nodiscard]] Error error( std::string path, std::string message )
{
    return Error{ .component = "problem.crossings", .message = std::move( message ), .path = std::move( path ) };
}

// The trajectory's flown arcs' names in the timeline's order (a flight's arcs).
[[nodiscard]] std::vector< std::string > arc_names( const dynamics::TrajectoryDescription& t )
{
    std::vector< std::string > out;
    for ( const dynamics::TimelineEntry& e : t.timeline )
    {
        if ( e.arc() )
        {
            out.push_back( e.name );
        }
    }
    return out;
}

// A YAML single-quoted scalar.
[[nodiscard]] std::string yaml_quoted( std::string_view text )
{
    std::string out = "'";
    for ( const char ch : text )
    {
        out += ch;
        if ( ch == '\'' )
        {
            out += '\'';
        }
    }
    return out + "'";
}

// Each function at each arc (function i, arc k: entry i * arcs + k) set up as a problem's constraint at the arc's
// start: its point's body, station, axes and chains in the arc's dynamics. Impulses' arcs are set up and never sampled.
[[nodiscard]] std::expected< RowsSetup, std::vector< Error > > setup_of(
    const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& trajectory,
    const std::vector< ConstraintDescription >& functions, const std::vector< std::string >& arcs,
    const std::shared_ptr< dynamics::FlightModels >& models )
{
    // A trajectory whose control points follow flights has meetings, whose tolerances a problem gives; the crossings
    // and values read none of their rows.
    ProblemDescription p{ .name = "crossings", .matching = MatchingDescription{ .position = 1.0, .velocity = 1.0 } };
    for ( const ConstraintDescription& f : functions )
    {
        for ( const std::string& arc : arcs )
        {
            ConstraintDescription c = f;
            c.at = ArcPoint{ .arc = { arc }, .end = ArcEnd::Start };
            c.since.reset();
            c.over.reset();
            c.places.reset();
            p.constraints.push_back( std::move( c ) );
        }
    }
    auto s = rows_setup( p, trajectory, universe, models );
    if ( !s )
    {
        std::vector< Error > out = s.error();
        for ( Error& e : out )
        {
            if ( e.path.starts_with( "constraints." ) )
            {
                e.path = "functions." + e.path.substr( std::string_view{ "constraints." }.size() );
            }
        }
        return std::unexpected{ std::move( out ) };
    }
    return s;
}

// The arc's stored steps' epochs in time order, as seconds from the arc's start, and the samples between them at most
// `step` apart.
[[nodiscard]] std::vector< double > samples_of( const dynamics::FlownArc& arc, double step )
{
    const Tdb t0 = arc.start.epoch;
    const double span = ( arc.end.epoch - t0 ).to_seconds();
    std::vector< double > steps{ 0.0, span };
    for ( const auto& piece : arc.solution )
    {
        for ( const auto& segment : piece.segments )
        {
            steps.push_back( ( segment.t - t0 ).to_seconds() );
        }
        steps.push_back( ( piece.end.t - t0 ).to_seconds() );
    }
    std::ranges::sort( steps );
    const auto [first, last] = std::ranges::unique( steps );
    steps.erase( first, last );
    std::vector< double > out;
    out.reserve( steps.size() );
    for ( std::size_t i = 0; i + 1 < steps.size(); ++i )
    {
        const double gap = steps[i + 1] - steps[i];
        const auto parts = static_cast< std::size_t >( std::ceil( gap / step ) );
        for ( std::size_t j = 0; j < std::max< std::size_t >( parts, 1 ); ++j )
        {
            out.push_back(
                steps[i] +
                gap * static_cast< double >( j ) / static_cast< double >( std::max< std::size_t >( parts, 1 ) ) );
        }
    }
    out.push_back( steps.back() );
    return out;
}

[[nodiscard]] Tdb at_seconds( const Tdb& t0, double s )
{
    const auto d = time_frames::Duration::nearest( s );
    return d ? t0 + *d : t0;
}

// A head `[mean] [BODY.]FUNCTION[(AXES)]` with a relation the problem's reader takes (a value is read as `= 0` in its
// function's unit, an epoch's at 2000-01-01T00:00:00 TDB; an angle's values then about 0, in ( -pi, pi ]); a head whose
// function is unknown left with `= 0` for the reader's error.
[[nodiscard]] std::string valued( const std::string& head, bool change = false )
{
    std::string_view f = head;
    f = f.substr( 0, f.find( '(' ) );
    while ( !f.empty() && f.back() == ' ' )
    {
        f.remove_suffix( 1 );
    }
    if ( const auto dot = f.rfind( '.' ); dot != std::string_view::npos )
    {
        f = f.substr( dot + 1 );
    }
    if ( const auto space = f.rfind( ' ' ); space != std::string_view::npos )
    {
        f = f.substr( space + 1 );
    }
    const auto function = config::Scalar< PointFunction >::read( f );
    if ( !function )
    {
        return head + " = 0";
    }
    if ( *function == PointFunction::Epoch )
    {
        return head + ( change ? " = 0 s" : " = 2000-01-01T00:00:00 TDB" );
    }
    const config::Unit& unit = dynamics::traits( *function ).unit;
    return unit.none() || unit.symbol == "1" ? head + " = 0" : std::format( "{} = 0 {}", head, unit.symbol );
}

// A problem's errors at `constraints.NAME` as the caller's functions'.
[[nodiscard]] std::vector< Error > as_functions( std::vector< Error > errors )
{
    constexpr std::string_view constraints = "constraints";
    for ( Error& e : errors )
    {
        if ( e.path.starts_with( constraints ) )
        {
            e.path = "functions" + e.path.substr( constraints.size() );
        }
    }
    return errors;
}

[[nodiscard]] int sign_of( double g )
{
    return static_cast< int >( g > 0.0 ) - static_cast< int >( g < 0.0 );
}

// A constraint's function along an arc by the seconds from the arc's start, for Brent's method: it takes a function
// that does not throw, and the evaluation may (it allocates), so a failure is kept for after the search.
class ArcFunction
{
public:
    ArcFunction( const ri::ConstraintSetup& c, const dynamics::FlownArc& arc )
        : c_{ &c }
        , arc_{ &arc }
        , earliest_{ std::min( arc.start.epoch, arc.end.epoch ) }
        , latest_{ std::max( arc.start.epoch, arc.end.epoch ) }
    {
    }

    // The arc's end in seconds is rounded: where that is beyond the last stored step, the end itself.
    [[nodiscard]] Tdb epoch_of( double s ) const
    {
        return std::clamp( at_seconds( arc_->start.epoch, s ), earliest_, latest_ );
    }

    // The function's value (an angle's about the constraint's reference); NaN once an evaluation has failed.
    [[nodiscard]] double at( double s ) noexcept
    {
        try
        {
            const auto v = ri::sampled_at( *c_, *arc_, epoch_of( s ) );
            if ( v )
            {
                return *v;
            }
            failed_ = v.error();
        }
        catch ( ... )
        {
            thrown_ = true;
        }
        failing_ = true;
        return std::numeric_limits< double >::quiet_NaN();
    }

    [[nodiscard]] bool failing() const noexcept { return failing_; }

    // What failed, at the function's name; none: every evaluation gave its value.
    [[nodiscard]] std::expected< void, Error > outcome( const std::string& name ) const
    {
        if ( thrown_ )
        {
            return std::unexpected{ error( "functions." + name, "an evaluation failed while locating a crossing" ) };
        }
        if ( failing_ )
        {
            Error e = failed_;
            e.path = "functions." + name;
            return std::unexpected{ std::move( e ) };
        }
        return {};
    }

private:
    const ri::ConstraintSetup* c_;
    const dynamics::FlownArc* arc_;
    Tdb earliest_;
    Tdb latest_;
    Error failed_{};
    bool failing_{ false };
    bool thrown_{ false };
};

// One function's crossings along one arc.
[[nodiscard]] std::expected< void, Error > arc_crossings(
    const ri::ConstraintSetup& c, const std::string& name, const dynamics::FlownArc& arc, std::size_t k, double value,
    const CrossingSettings& settings, std::vector< Crossing >& out )
{
    const bool wraps = dynamics::traits( c.point.function ).wraps;
    ArcFunction f{ c, arc };
    const auto epoch_of = [&]( double s ) { return f.epoch_of( s ); };
    const auto g = [&]( double s ) noexcept -> double { return f.at( s ) - value; };
    const std::vector< double > s = samples_of( arc, settings.step );
    double a = s.front();
    double ga = g( a );
    for ( std::size_t i = 1; i < s.size() && !f.failing(); ++i )
    {
        const double b = s[i];
        const double gb = g( b );
        if ( f.failing() )
        {
            break;
        }
        const int sa = sign_of( ga );
        const int sb = sign_of( gb );
        const bool crossed = sa * sb < 0 || ( sb == 0 && sa != 0 );
        // An angle's sign change across its wrap (half a turn from the value) is no crossing.
        const bool across_wrap = wraps && std::abs( ga ) + std::abs( gb ) >= std::numbers::pi;
        if ( crossed && !across_wrap )
        {
            const math::BrentResult r = math::brent_root( g, a, b, ga, gb, settings.tolerance, 200 );
            if ( f.failing() )
            {
                break;
            }
            if ( !r.converged )
            {
                return std::unexpected{ error(
                    "functions." + name,
                    std::format( "a crossing between {} and {} did not converge", epoch_of( a ), epoch_of( b ) ) ) };
            }
            out.push_back( Crossing{ .function = name, .arc = k, .epoch = epoch_of( r.x ), .rising = sa < 0 } );
        }
        a = b;
        ga = gb;
    }
    return f.outcome( name );
}

// A stretch of an arc where a condition holds, and whether it reaches the arc's earlier and later ends.
struct Stretch
{
    Tdb start;
    Tdb end;
    bool from_start{ false };
    bool to_end{ false };
};

// An end of a condition's range: the function's value there (an angle's counted on without its wrap), and whether
// the condition starts to hold as the function rises through it.
struct RangeEnd
{
    double value{ 0.0 };
    bool enters_rising{ false };
};

// The ends of a range between two values of the function, in the order they are passed.
struct RangeEnds
{
    std::array< RangeEnd, 2 > ends{};
    std::size_t count{ 0 };
};

constexpr double turn = 2.0 * std::numbers::pi;

// A condition's range of the function's values (spec 0042 (5), (6)). An angle is on the circle: with one bound it
// holds over the half turn on the bound's side, and its samples are taken less than half a turn apart, so that the
// angle is counted on continuously from one to the next.
class Range
{
public:
    explicit Range( const ri::ConstraintSetup& c )
        : wraps_{ dynamics::traits( c.point.function ).wraps }
        , low_{ wraps_ && !std::isfinite( c.lower ) ? c.upper - std::numbers::pi : c.lower }
        , high_{ wraps_ && !std::isfinite( c.upper ) ? c.lower + std::numbers::pi : c.upper }
        , around_{ wraps_ && high_ - low_ >= turn }
    {
    }

    [[nodiscard]] bool wraps() const noexcept { return wraps_; }

    [[nodiscard]] bool holds( double p ) const noexcept
    {
        if ( !wraps_ )
        {
            return p >= low_ && p <= high_;
        }
        const double m = p - low_;
        return around_ || m - turn * std::floor( m / turn ) <= high_ - low_;
    }

    // The ends from one value to another, in the order they are passed: at most one of each.
    [[nodiscard]] RangeEnds between( double pa, double pb ) const noexcept
    {
        RangeEnds found;
        if ( around_ )
        {
            return found; // the whole circle
        }
        const double least = std::min( pa, pb );
        const double most = std::max( pa, pb );
        add( found, low_, true, least, most );
        add( found, high_, false, least, most );
        if ( found.count == 2 && after( found.ends[0], found.ends[1], pb > pa ) )
        {
            std::swap( found.ends[0], found.ends[1] );
        }
        return found;
    }

private:
    void add( RangeEnds& found, double bound, bool enters_rising, double least, double most ) const noexcept
    {
        if ( !std::isfinite( bound ) )
        {
            return;
        }
        const double value = wraps_ ? bound + turn * std::ceil( ( least - bound ) / turn ) : bound;
        if ( value >= least && value <= most )
        {
            found.ends.at( found.count ) = RangeEnd{ .value = value, .enters_rising = enters_rising };
            ++found.count;
        }
    }

    // Whether x is passed after y. At one value the end that is entered comes first: a range of no width holds at an
    // instant.
    [[nodiscard]] static bool after( const RangeEnd& x, const RangeEnd& y, bool rising ) noexcept
    {
        if ( x.value == y.value )
        {
            return ( y.enters_rising == rising ) && ( x.enters_rising != rising );
        }
        return rising ? x.value > y.value : x.value < y.value;
    }

    bool wraps_;
    double low_;
    double high_;
    bool around_;
};

// A sample of a function along an arc: its place [s], the function's value there, and the value counted on from the
// arc's first sample (an angle's without its wrap; any other function's the value itself).
struct Sample
{
    double s{ 0.0 };
    double v{ 0.0 };
    double p{ 0.0 };
};

// Where between two samples the function passes a range's end, looked for from `from` on (the sample `a`, or the end
// passed before in the same step).
[[nodiscard]] std::expected< double, Error > passed_at(
    ArcFunction& f, const std::string& name, bool wraps, const Sample& a, const Sample& b, double from, double value,
    double tolerance )
{
    if ( value == b.p )
    {
        return b.s;
    }
    if ( value == a.p )
    {
        return from;
    }
    const auto g = [&]( double x ) noexcept -> double
    {
        const double v = f.at( x );
        return ( wraps ? a.p + std::remainder( v - a.v, turn ) : v ) - value;
    };
    const double gf = from == a.s ? a.p - value : g( from );
    const double gb = b.p - value;
    if ( f.failing() || gf == 0.0 || ( gf < 0.0 ) == ( gb < 0.0 ) )
    {
        return from;
    }
    const math::BrentResult r = math::brent_root( g, from, b.s, gf, gb, tolerance, 200 );
    if ( !f.failing() && !r.converged )
    {
        return std::unexpected{ error(
            "functions." + name,
            std::format( "a change between {} and {} did not converge", f.epoch_of( a.s ), f.epoch_of( b.s ) ) ) };
    }
    return r.x;
}

// The stretches of an arc found so far, and the one open.
struct Stretches
{
    std::vector< Stretch >* found{ nullptr };
    bool inside{ false };
    bool from_start{ true };
    Tdb opened;

    // The condition starts or stops holding.
    void change( const Tdb& at )
    {
        if ( inside )
        {
            found->push_back( Stretch{ .start = opened, .end = at, .from_start = from_start, .to_end = false } );
        }
        else
        {
            opened = at;
            from_start = false;
        }
        inside = !inside;
    }

    // The arc's later end.
    void close( const Tdb& end ) const
    {
        if ( inside )
        {
            found->push_back( Stretch{ .start = opened, .end = end, .from_start = from_start, .to_end = true } );
        }
    }
};

// The changes between two samples: each end of the range the function passes, where the condition's state changes
// by it.
[[nodiscard]] std::expected< void, Error > changes_between(
    ArcFunction& f, const std::string& name, const Range& range, const Sample& a, const Sample& b, double tolerance,
    Stretches& stretches )
{
    if ( b.p == a.p )
    {
        return {};
    }
    const bool rising = b.p > a.p;
    const RangeEnds passed = range.between( a.p, b.p );
    double from = a.s;
    for ( std::size_t j = 0; j < passed.count && !f.failing(); ++j )
    {
        const RangeEnd& end = passed.ends.at( j );
        if ( ( end.enters_rising == rising ) == stretches.inside )
        {
            continue; // it holds already, or does not
        }
        const auto at = passed_at( f, name, range.wraps(), a, b, from, end.value, tolerance );
        if ( !at )
        {
            return std::unexpected{ at.error() };
        }
        if ( !f.failing() )
        {
            stretches.change( f.epoch_of( *at ) );
            from = *at;
        }
    }
    return {};
}

// Where one condition holds along one arc (spec 0042 (5), (6)): where the function is within its bounds. Each bound
// is located on its own, so that a function which passes through the whole range between two samples (the light
// across a penumbra) is found; one that enters and leaves by the same bound between two samples is not.
[[nodiscard]] std::expected< void, Error > arc_stretches(
    const ri::ConstraintSetup& c, const std::string& name, const dynamics::FlownArc& arc,
    const CrossingSettings& settings, std::vector< Stretch >& out )
{
    const Range range{ c };
    ArcFunction f{ c, arc };
    const std::vector< double > s = samples_of( arc, settings.step );
    Sample a{ .s = s.front(), .v = f.at( s.front() ), .p = 0.0 };
    a.p = a.v;
    Stretches stretches{ .found = &out, .inside = range.holds( a.p ), .from_start = true, .opened = f.epoch_of( a.s ) };
    for ( std::size_t i = 1; i < s.size() && !f.failing(); ++i )
    {
        Sample b{ .s = s[i], .v = f.at( s[i] ), .p = 0.0 };
        if ( f.failing() )
        {
            break;
        }
        b.p = range.wraps() ? a.p + std::remainder( b.v - a.v, turn ) : b.v;
        if ( auto ok = changes_between( f, name, range, a, b, settings.tolerance, stretches ); !ok )
        {
            return ok;
        }
        a = b;
    }
    if ( !f.failing() )
    {
        stretches.close( f.epoch_of( s.back() ) );
    }
    return f.outcome( name );
}

// Two arcs meet where the later starts within this of the earlier's end [s]: a trajectory's file rounds its epochs
// and durations, so the two sides of a meeting are milliseconds apart.
constexpr double meeting = 0.1;

// The flown arcs that last, in time order: each one's index, its earlier and its later end.
struct Lasting
{
    std::size_t arc{ 0 };
    Tdb earliest;
    Tdb latest;
};

[[nodiscard]] std::vector< Lasting > lasting_arcs( const dynamics::TrajectoryFlight& flight )
{
    std::vector< Lasting > out;
    for ( std::size_t k = 0; k < flight.arcs.size(); ++k )
    {
        const dynamics::FlownArc& arc = flight.arcs[k];
        if ( arc.start.epoch != arc.end.epoch ) // an impulse is an instant
        {
            out.push_back(
                Lasting{ .arc = k,
                         .earliest = std::min( arc.start.epoch, arc.end.epoch ),
                         .latest = std::max( arc.start.epoch, arc.end.epoch ) } );
        }
    }
    std::ranges::stable_sort( out, []( const Lasting& x, const Lasting& y ) { return x.earliest < y.earliest; } );
    return out;
}

[[nodiscard]] bool joins( const Tdb& reached, const Tdb& next )
{
    return ( next - reached ).to_seconds() <= meeting;
}

// Intervals in time order, those that overlap or touch joined, single epochs left out.
[[nodiscard]] std::vector< FlightInterval > joined( std::vector< FlightInterval > found )
{
    std::ranges::stable_sort(
        found, []( const FlightInterval& x, const FlightInterval& y ) { return x.start < y.start; } );
    std::vector< FlightInterval > out;
    for ( const FlightInterval& i : found )
    {
        if ( !( i.start < i.end ) )
        {
            continue;
        }
        if ( !out.empty() && !( out.back().end < i.start ) )
        {
            out.back().end = std::max( out.back().end, i.end );
        }
        else
        {
            out.push_back( i );
        }
    }
    return out;
}

[[nodiscard]] std::expected< void, Error > kept(
    const dynamics::TrajectoryFlight& flight, std::size_t k, const std::string& name )
{
    const dynamics::FlownArc& arc = flight.arcs[k];
    if ( arc.solution.empty() && arc.end.epoch != arc.start.epoch )
    {
        return std::unexpected{ error(
            "timeline." + name, "the flight has no stored steps: fly it with keep_solutions (Python: dense=True)" ) };
    }
    return {};
}

} // namespace

namespace
{

constexpr std::string_view crossing_form = "a crossing is of a value: FUNCTION = VALUE";
constexpr std::string_view condition_form =
    "a condition is a function within a range: FUNCTION >= MIN, FUNCTION <= MAX or FUNCTION in (MIN, MAX)";

// Whether a line has a relation after its head: '=' (in '<=' and '>=' too) or a range's ' in '.
[[nodiscard]] bool related( std::string_view line )
{
    return line.contains( '=' ) || line.contains( " in " );
}

} // namespace

std::expected< std::vector< ConstraintDescription >, std::vector< Error > > flight_functions(
    const std::vector< std::pair< std::string, std::string > >& lines, const dynamics::UniverseDescription& universe,
    const dynamics::TrajectoryDescription& trajectory, FunctionForm form )
{
    const std::vector< std::string > arcs = arc_names( trajectory );
    if ( arcs.empty() )
    {
        return std::unexpected{ std::vector{ error( "timeline", "the trajectory has no arc" ) } };
    }
    const bool values = form == FunctionForm::Value;
    std::vector< Error > unrelated;
    std::string text = "schema_version: 1\nkind: problem\nname: functions\nconstraints:\n";
    for ( const auto& [name, line] : lines )
    {
        if ( !values && !related( line ) )
        {
            // The reader would say what it found in the relation's place: the point added below.
            unrelated.push_back( error(
                "functions." + name, std::string{ form == FunctionForm::Crossing ? crossing_form : condition_form } ) );
        }
        const std::string place = std::format( " @ {}.start", arcs.front() );
        text += std::format( "  {}: {}\n", name, yaml_quoted( ( values ? valued( line ) : line ) + place ) );
    }
    if ( !unrelated.empty() )
    {
        return std::unexpected{ std::move( unrelated ) };
    }
    // The meetings' tolerances, as setup_of's.
    text += "matching:\n  elements: cartesian\n  position: 1 km\n  velocity: 1 km/s\n";
    auto p = read_problem( text, universe, trajectory );
    if ( !p )
    {
        return std::unexpected{ as_functions( std::move( p.error() ) ) };
    }
    std::vector< Error > out;
    for ( const ConstraintDescription& c : p->constraints )
    {
        const std::string path = "functions." + c.name;
        if ( c.mean )
        {
            out.push_back( error( path, "a mean is not a function of a stored step's state: no crossings or values" ) );
        }
        else if ( c.function == PointFunction::DeltaV )
        {
            out.push_back( error( path, "delta_v is an impulse's, an instant: no crossings or values" ) );
        }
        else if ( form == FunctionForm::Crossing && !c.equal )
        {
            out.push_back( error( path, std::string{ crossing_form } ) );
        }
        else if ( form == FunctionForm::Condition && c.equal )
        {
            out.push_back( error(
                path, std::format(
                          "a function reaches a value at instants, which are its crossings: {}", condition_form ) ) );
        }
    }
    if ( !out.empty() )
    {
        return std::unexpected{ std::move( out ) };
    }
    return std::move( p->constraints );
}

std::expected< std::vector< Crossing >, std::vector< Error > > function_crossings(
    const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& trajectory,
    const dynamics::TrajectoryFlight& flight, const std::vector< ConstraintDescription >& functions,
    const CrossingSettings& settings, const std::shared_ptr< dynamics::FlightModels >& models )
{
    const std::vector< std::string > arcs = arc_names( trajectory );
    if ( arcs.size() != flight.arcs.size() )
    {
        return std::unexpected{ std::vector{ error(
            "", std::format( "the flight has {} arcs, the trajectory {}", flight.arcs.size(), arcs.size() ) ) } };
    }
    std::vector< Error > errors;
    for ( const ConstraintDescription& f : functions )
    {
        if ( !f.equal )
        {
            errors.push_back( error( "functions." + f.name, std::string{ crossing_form } ) );
        }
    }
    for ( std::size_t k = 0; k < arcs.size(); ++k )
    {
        if ( auto ok = kept( flight, k, arcs[k] ); !ok )
        {
            errors.push_back( ok.error() );
            break;
        }
    }
    if ( !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }
    const auto setup = setup_of( universe, trajectory, functions, arcs, models );
    if ( !setup )
    {
        return std::unexpected{ setup.error() };
    }
    std::vector< Crossing > out;
    for ( std::size_t i = 0; i < functions.size(); ++i )
    {
        for ( std::size_t k = 0; k < arcs.size(); ++k )
        {
            const dynamics::FlownArc& arc = flight.arcs[k];
            if ( arc.solution.empty() )
            {
                continue; // an impulse
            }
            const auto& c = setup->constraints[i * arcs.size() + k];
            const double value = functions[i].equal.value_or( 0.0 ); // every one has its value: checked above
            if ( auto found = arc_crossings( c, functions[i].name, arc, k, value, settings, out ); !found )
            {
                return std::unexpected{ std::vector{ found.error() } };
            }
        }
    }
    std::ranges::stable_sort( out, []( const Crossing& x, const Crossing& y ) { return x.epoch < y.epoch; } );
    return out;
}

std::vector< FlightInterval > flight_span( const dynamics::TrajectoryFlight& flight )
{
    std::vector< FlightInterval > out;
    for ( const Lasting& a : lasting_arcs( flight ) )
    {
        if ( !out.empty() && joins( out.back().end, a.earliest ) )
        {
            out.back().end = std::max( out.back().end, a.latest );
        }
        else
        {
            out.push_back( FlightInterval{ .start = a.earliest, .end = a.latest } );
        }
    }
    return out;
}

namespace
{

// What stops a search for intervals before it starts: a line that is no condition, an arc whose steps were not kept.
[[nodiscard]] std::vector< Error > condition_errors(
    const dynamics::TrajectoryFlight& flight, const std::vector< ConstraintDescription >& conditions,
    const std::vector< std::string >& arcs )
{
    std::vector< Error > errors;
    for ( const ConstraintDescription& c : conditions )
    {
        if ( c.equal || ( !c.min && !c.max ) )
        {
            errors.push_back( error( "functions." + c.name, std::string{ condition_form } ) );
        }
    }
    for ( std::size_t k = 0; k < arcs.size(); ++k )
    {
        if ( auto ok = kept( flight, k, arcs[k] ); !ok )
        {
            errors.push_back( ok.error() );
            break;
        }
    }
    return errors;
}

// An arc's stretches after those of the arcs before it: its first, from the arc's start, goes on with the last where
// that reached its arc's end and the two arcs meet.
void add_stretches( const std::vector< Stretch >& stretches, bool meets, std::vector< FlightInterval >& found )
{
    for ( std::size_t j = 0; j < stretches.size(); ++j )
    {
        const Stretch& s = stretches[j];
        if ( j == 0 && s.from_start && meets )
        {
            found.back().end = std::max( found.back().end, s.end );
        }
        else
        {
            found.push_back( FlightInterval{ .start = s.start, .end = s.end } );
        }
    }
}

} // namespace

std::expected< std::vector< std::vector< FlightInterval > >, std::vector< Error > > function_intervals(
    const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& trajectory,
    const dynamics::TrajectoryFlight& flight, const std::vector< ConstraintDescription >& conditions,
    const CrossingSettings& settings, const std::shared_ptr< dynamics::FlightModels >& models )
{
    const std::vector< std::string > arcs = arc_names( trajectory );
    if ( arcs.size() != flight.arcs.size() )
    {
        return std::unexpected{ std::vector{ error(
            "", std::format( "the flight has {} arcs, the trajectory {}", flight.arcs.size(), arcs.size() ) ) } };
    }
    if ( std::vector< Error > errors = condition_errors( flight, conditions, arcs ); !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }
    const auto setup = setup_of( universe, trajectory, conditions, arcs, models );
    if ( !setup )
    {
        return std::unexpected{ setup.error() };
    }
    const std::vector< Lasting > lasting = lasting_arcs( flight );
    std::vector< std::vector< FlightInterval > > out;
    out.reserve( conditions.size() );
    for ( std::size_t i = 0; i < conditions.size(); ++i )
    {
        std::vector< FlightInterval > found;
        bool open = false; // the last stretch reaches its arc's end
        Tdb reached{};
        for ( const Lasting& a : lasting )
        {
            std::vector< Stretch > stretches;
            const auto& c = setup->constraints[i * arcs.size() + a.arc];
            if ( auto ok = arc_stretches( c, conditions[i].name, flight.arcs[a.arc], settings, stretches ); !ok )
            {
                return std::unexpected{ std::vector{ ok.error() } };
            }
            add_stretches( stretches, open && joins( reached, a.earliest ), found );
            // An arc with no stretch at all ends what was open before it.
            open = !stretches.empty() && stretches.back().to_end;
            reached = a.latest;
        }
        out.push_back( joined( std::move( found ) ) );
    }
    return out;
}

namespace
{

// An epoch's place on a flight: its arc and the epoch there.
struct Place
{
    std::size_t arc{ 0 };
    Tdb epoch;
};

// The place of an epoch between two arcs that meet to within 0.1 s, the nearer's end: a trajectory's file rounds its
// epochs and durations, so the two sides of a meeting are milliseconds apart. None: no such arcs.
[[nodiscard]] std::optional< Place > between_arcs( const dynamics::TrajectoryFlight& flight, const Tdb& epoch )
{
    std::optional< Place > before;
    std::optional< Place > after;
    for ( std::size_t k = 0; k < flight.arcs.size(); ++k )
    {
        const dynamics::FlownArc& arc = flight.arcs[k];
        if ( arc.solution.empty() )
        {
            continue;
        }
        if ( arc.end.epoch < epoch && ( !before || before->epoch < arc.end.epoch ) )
        {
            before = Place{ .arc = k, .epoch = arc.end.epoch };
        }
        if ( epoch < arc.start.epoch && ( !after || arc.start.epoch < after->epoch ) )
        {
            after = Place{ .arc = k, .epoch = arc.start.epoch };
        }
    }
    if ( before && after && ( after->epoch - before->epoch ).to_seconds() <= meeting )
    {
        return ( epoch - before->epoch ).to_seconds() < ( after->epoch - epoch ).to_seconds() ? before : after;
    }
    return std::nullopt;
}

// The last arc that starts at or before the epoch and holds it (the later at a boundary). An epoch that misses every
// arc by no more than its rounding is at the end it misses: begin + ( end - begin ) * 1.0 is the end only to the
// rounding of a double. Else between two arcs that meet. None: outside the flight.
[[nodiscard]] std::optional< Place > place_of( const dynamics::TrajectoryFlight& flight, const Tdb& epoch )
{
    constexpr double rounding = 1e-6; // [s]
    for ( std::size_t k = flight.arcs.size(); k-- > 0; )
    {
        const dynamics::FlownArc& arc = flight.arcs[k];
        if ( !arc.solution.empty() && !( epoch < arc.start.epoch ) && !( arc.end.epoch < epoch ) )
        {
            return Place{ .arc = k, .epoch = epoch };
        }
    }
    for ( std::size_t k = flight.arcs.size(); k-- > 0; )
    {
        const dynamics::FlownArc& arc = flight.arcs[k];
        for ( const Tdb& end : { arc.start.epoch, arc.end.epoch } )
        {
            if ( !arc.solution.empty() && std::abs( ( epoch - end ).to_seconds() ) <= rounding )
            {
                return Place{ .arc = k, .epoch = end };
            }
        }
    }
    return between_arcs( flight, epoch );
}

} // namespace

std::expected< FlightFunctions, std::vector< Error > > FlightFunctions::make(
    const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& trajectory,
    const dynamics::TrajectoryFlight& flight, const std::vector< ConstraintDescription >& functions,
    const std::shared_ptr< dynamics::FlightModels >& models )
{
    const std::vector< std::string > arcs = arc_names( trajectory );
    if ( arcs.size() != flight.arcs.size() || arcs.empty() )
    {
        return std::unexpected{ std::vector{ error(
            "", std::format( "the flight has {} arcs, the trajectory {}", flight.arcs.size(), arcs.size() ) ) } };
    }
    for ( std::size_t k = 0; k < arcs.size(); ++k )
    {
        if ( auto ok = kept( flight, k, arcs[k] ); !ok )
        {
            return std::unexpected{ std::vector{ ok.error() } };
        }
    }
    auto setup = setup_of( universe, trajectory, functions, arcs, models );
    if ( !setup )
    {
        return std::unexpected{ setup.error() };
    }
    std::vector< std::string > names;
    names.reserve( functions.size() );
    for ( const ConstraintDescription& f : functions )
    {
        names.push_back( f.name );
    }
    return FlightFunctions{ flight, std::move( *setup ), std::move( names ) };
}

std::expected< void, Error > FlightFunctions::at( const Tdb& epoch, std::span< double > out ) const
{
    const std::optional< Place > place = place_of( *flight_, epoch );
    if ( !place )
    {
        return std::unexpected{ error(
            "", std::format(
                    "{} is outside the flight ({} to {})", epoch, flight_->arcs.front().start.epoch,
                    flight_->arcs.back().end.epoch ) ) };
    }
    const std::size_t arcs = flight_->arcs.size();
    for ( std::size_t i = 0; i < names_.size(); ++i )
    {
        const auto v =
            ri::sampled_at( setup_.constraints[i * arcs + place->arc], flight_->arcs[place->arc], place->epoch );
        if ( !v )
        {
            Error e = v.error();
            e.path = "functions." + names_[i];
            return std::unexpected{ std::move( e ) };
        }
        out[i] = *v;
    }
    return {};
}

std::expected< std::vector< std::vector< double > >, std::vector< Error > > function_values(
    const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& trajectory,
    const dynamics::TrajectoryFlight& flight, const std::vector< ConstraintDescription >& functions,
    std::span< const Tdb > epochs, const std::shared_ptr< dynamics::FlightModels >& models )
{
    const auto f = FlightFunctions::make( universe, trajectory, flight, functions, models );
    if ( !f )
    {
        return std::unexpected{ f.error() };
    }
    std::vector< std::vector< double > > out( functions.size(), std::vector< double >( epochs.size(), 0.0 ) );
    std::vector< double > row( functions.size(), 0.0 );
    for ( std::size_t j = 0; j < epochs.size(); ++j )
    {
        if ( auto ok = f->at( epochs[j], row ); !ok )
        {
            Error e = std::move( ok.error() );
            e.path = e.path.empty() ? std::format( "epochs[{}]", j ) : e.path;
            return std::unexpected{ std::vector{ std::move( e ) } };
        }
        for ( std::size_t i = 0; i < functions.size(); ++i )
        {
            out[i][j] = row[i];
        }
    }
    return out;
}

std::optional< FlightPlace > flight_place( const dynamics::TrajectoryFlight& flight, const Tdb& epoch )
{
    const std::optional< Place > place = place_of( flight, epoch );
    if ( !place )
    {
        return std::nullopt;
    }
    return FlightPlace{ .arc = place->arc, .epoch = place->epoch };
}

std::expected< std::vector< double >, std::vector< Error > > point_values(
    const std::vector< std::pair< std::string, std::string > >& lines, const dynamics::UniverseDescription& universe,
    const dynamics::TrajectoryDescription& trajectory, const dynamics::TrajectoryFlight& flight,
    const std::shared_ptr< dynamics::FlightModels >& models )
{
    const auto rows = point_rows( lines, universe, trajectory, flight, models );
    if ( !rows )
    {
        return std::unexpected{ rows.error() };
    }
    std::vector< double > out;
    out.reserve( rows->size() );
    for ( const ProblemRow& row : *rows )
    {
        out.push_back( row.value );
    }
    return out;
}

std::expected< std::vector< ProblemRow >, std::vector< Error > > point_rows(
    const std::vector< std::pair< std::string, std::string > >& lines, const dynamics::UniverseDescription& universe,
    const dynamics::TrajectoryDescription& trajectory, const dynamics::TrajectoryFlight& flight,
    const std::shared_ptr< dynamics::FlightModels >& models )
{
    std::string text = "schema_version: 1\nkind: problem\nname: functions\nconstraints:\n";
    std::vector< Error > errors;
    for ( const auto& [name, line] : lines )
    {
        const auto at = line.find( '@' );
        if ( at == std::string::npos )
        {
            errors.push_back(
                error( "functions." + name, "a function at a point of the trajectory: FUNCTION @ POINT" ) );
            continue;
        }
        std::string head = line.substr( 0, at );
        head.erase( head.find_last_not_of( ' ' ) + 1 );
        const std::string point = line.substr( at );
        const std::string read = valued( head, point.contains( " since " ) ) + " " + point;
        text += std::format( "  {}: {}\n", name, yaml_quoted( read ) );
    }
    if ( !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }
    // The meetings' tolerances, as setup_of's.
    text += "matching:\n  elements: cartesian\n  position: 1 km\n  velocity: 1 km/s\n";
    auto p = read_problem( text, universe, trajectory );
    if ( !p )
    {
        return std::unexpected{ as_functions( std::move( p.error() ) ) };
    }
    const auto setup = rows_setup( *p, trajectory, universe, models );
    if ( !setup )
    {
        return std::unexpected{ as_functions( setup.error() ) };
    }
    auto rows = problem_rows( *setup, flight );
    if ( !rows )
    {
        return std::unexpected{ as_functions( { rows.error() } ) };
    }
    std::vector< ProblemRow > out = std::move( rows->rows );
    out.resize( lines.size() ); // the constraints' rows first, in their order
    return out;
}

} // namespace lunorbit::problem
