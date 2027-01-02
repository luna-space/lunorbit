// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in the headers below.
#include "lunorbit/estimation/host/od.hpp"

#include "lunorbit/estimation/host/fixes.hpp"
#include "lunorbit/estimation/host/fixes_file.hpp"
#include "lunorbit/estimation/host/prediction.hpp"
#include "lunorbit/estimation/host/products.hpp"

namespace lunorbit::estimation
{

FixSet fixes_from_sp3( const time_frames::Sp3Satellite& satellite, double sigma_r, double sigma_v )
{
    FixSet out{ .epochs = {}, .positions = {}, .velocities = {}, .sigma_r = sigma_r, .sigma_v = sigma_v };
    bool velocities = !satellite.records.empty();
    for ( const auto& record : satellite.records )
    {
        out.epochs.push_back( record.t );
        out.positions.push_back( record.r );
        velocities = velocities && record.v.has_value();
    }
    if ( velocities )
    {
        for ( const auto& record : satellite.records )
        {
            out.velocities.push_back( record.v.value_or( Vec3d::Zero() ) );
        }
    }
    return out;
}

FixSet fixes_within( const FixSet& fixes, const Tdb& t0, const Tdb& t1 )
{
    FixSet out{ .epochs = {}, .positions = {}, .velocities = {}, .sigma_r = fixes.sigma_r, .sigma_v = fixes.sigma_v };
    for ( std::size_t i = 0; i < fixes.epochs.size(); ++i )
    {
        const Tdb tau = tdb_of( fixes.epochs[i] );
        if ( tau < t0 || t1 < tau )
        {
            continue;
        }
        out.epochs.push_back( fixes.epochs[i] );
        out.positions.push_back( fixes.positions[i] );
        if ( !fixes.velocities.empty() )
        {
            out.velocities.push_back( fixes.velocities[i] );
        }
    }
    return out;
}

std::expected< Vec6d, Error > polynomial_state(
    const dynamics::Model& model, const FixSet& fixes, const Tdb& t0, const InitialStateSettings& settings )
{
    const auto fail = []( std::string message ) -> std::expected< Vec6d, Error >
    { return std::unexpected{ Error{ .component = "estimation.initial_state", .message = std::move( message ) } }; };
    const auto table = model.earth_orientation();
    if ( table.count == 0 )
    {
        return fail( "the model needs earth_orientation for fixes in ITRF" );
    }
    if ( settings.degree < 3 || !( time_frames::Duration{} < settings.window ) )
    {
        return fail( "the degree must be at least 3 and the window positive" );
    }
    const double w = settings.window.to_seconds();
    std::vector< double > s; // ( tau - t0 ) / window, in [ -1, 1 ]
    std::vector< Vec3d > r;  // ICRF
    for ( std::size_t i = 0; i < fixes.epochs.size(); ++i )
    {
        const Tdb tau = tdb_of( fixes.epochs[i] );
        const double dt = ( tau - t0 ).to_seconds();
        if ( std::abs( dt ) > w )
        {
            continue;
        }
        const auto map = itrf_map( table, tau );
        if ( !map )
        {
            return std::unexpected{ map.error() };
        }
        s.push_back( dt / w );
        r.emplace_back( map->r * fixes.positions[i] );
    }
    if ( s.size() < 6 )
    {
        return fail(
            std::format( "{} fixes within {} of {}; the polynomial needs at least 6", s.size(), settings.window, t0 ) );
    }
    const auto degree =
        std::min( static_cast< Eigen::Index >( settings.degree ), static_cast< Eigen::Index >( s.size() ) - 3 );
    // Columns s^0 .. s^degree: the value at t0 is the coefficient of s^0, the rate that of s^1 over the window.
    const auto m = static_cast< Eigen::Index >( s.size() );
    Eigen::MatrixXd a( m, degree + 1 );
    Eigen::MatrixXd b( m, 3 );
    for ( Eigen::Index i = 0; i < m; ++i )
    {
        double power = 1.0;
        for ( Eigen::Index j = 0; j <= degree; ++j )
        {
            a( i, j ) = power;
            power *= s[static_cast< std::size_t >( i )];
        }
        b.row( i ) = r[static_cast< std::size_t >( i )].transpose();
    }
    const Eigen::MatrixXd c = a.householderQr().solve( b );
    Vec6d x;
    x.head< 3 >() = c.row( 0 ).transpose();
    x.tail< 3 >() = c.row( 1 ).transpose() / w;
    return x;
}

std::expected< FixSet, Error > simulate_fixes(
    const dynamics::Model& model, const Tdb& t0, const Vec6d& x0, std::span< const Gps > epochs, const Noise& noise,
    std::uint64_t seed )
{
    const auto fail = []( std::string message ) -> std::expected< FixSet, Error >
    { return std::unexpected{ Error{ .component = "estimation.simulate", .message = std::move( message ) } }; };
    const auto table = model.earth_orientation();
    if ( table.count == 0 )
    {
        return fail( "the model needs earth_orientation for fixes in ITRF" );
    }
    if ( epochs.empty() )
    {
        return fail( "no epochs" );
    }
    std::vector< Tdb > tau;
    tau.reserve( epochs.size() );
    for ( std::size_t i = 0; i < epochs.size(); ++i )
    {
        tau.push_back( tdb_of( epochs[i] ) );
        if ( tau.back() < t0 || ( i > 0 && !( epochs[i - 1] < epochs[i] ) ) )
        {
            return fail( std::format( "epoch {} at {} is before t0 or not after the previous one", i, epochs[i] ) );
        }
    }
    const dynamics::Dop853Settings settings{ .rtol = 1e-13, .atol = 1e-13 };
    const auto path = dynamics::propagate( model.dynamics(), settings, t0, x0, tau.back() );
    if ( !path )
    {
        return std::unexpected{ path.error() };
    }
    Gaussian gauss{ seed };
    FixSet out{ .epochs = { epochs.begin(), epochs.end() },
                .positions = {},
                .velocities = {},
                .sigma_r = noise.sigma_r,
                .sigma_v = noise.sigma_v };
    out.positions.reserve( epochs.size() );
    for ( std::size_t i = 0; i < epochs.size(); ++i )
    {
        const auto map = itrf_map( table, tau[i] );
        if ( !map )
        {
            return std::unexpected{ map.error() };
        }
        const auto x = path->state( tau[i] );
        if ( !x )
        {
            return std::unexpected{ x.error() };
        }
        const Vec6d fix = to_itrf( *map, with_offset( Vec6d{ *x }, noise.antenna ) );
        Vec3d r = fix.head< 3 >();
        for ( int k = 0; k < 3; ++k )
        {
            r[k] += noise.sigma_r * gauss();
        }
        if ( noise.outlier_fraction > 0.0 && gauss.uniform() <= noise.outlier_fraction )
        {
            const Vec3d direction{ gauss(), gauss(), gauss() };
            r += noise.outlier_size * direction.normalized();
        }
        out.positions.push_back( r );
        if ( noise.velocities )
        {
            Vec3d v = fix.tail< 3 >();
            for ( int k = 0; k < 3; ++k )
            {
                v[k] += noise.sigma_v * gauss();
            }
            out.velocities.push_back( v );
        }
    }
    return out;
}

} // namespace lunorbit::estimation

namespace lunorbit::estimation
{

std::expected< FixSet, Error > parse_fixes_csv(
    std::string_view text, double sigma_r, double sigma_v, std::string_view file )
{
    using namespace detail::fixes_file_impl;
    FixSet out{ .epochs = {}, .positions = {}, .velocities = {}, .sigma_r = sigma_r, .sigma_v = sigma_v };
    std::optional< Columns > columns;
    std::size_t n = 0;
    std::size_t first = 0;
    while ( first < text.size() )
    {
        const std::size_t end = std::min( text.find( '\n', first ), text.size() );
        const std::string_view line = trim( text.substr( first, end - first ) );
        first = end + 1;
        ++n;
        if ( line.empty() )
        {
            continue;
        }
        std::expected< void, Error > ok;
        if ( line.front() == '#' )
        {
            ok = comment( line, file, n );
        }
        else if ( !columns )
        {
            auto h = header( line, file, n );
            if ( !h )
            {
                return std::unexpected{ h.error() };
            }
            columns = *h;
        }
        else
        {
            ok = record( line, *columns, file, n, out );
        }
        if ( !ok )
        {
            return std::unexpected{ ok.error() };
        }
    }
    if ( !columns )
    {
        return std::unexpected{ error( file, n, "no header line" ) };
    }
    return out;
}

std::expected< FixSet, Error > read_fixes_csv( const std::filesystem::path& path, double sigma_r, double sigma_v )
{
    std::ifstream in{ path, std::ios::binary };
    if ( !in )
    {
        return std::unexpected{ Error{ .component = "estimation.fixes_file",
                                       .message = std::format( "cannot open '{}'", path.string() ) } };
    }
    const std::string text{ std::istreambuf_iterator< char >{ in }, std::istreambuf_iterator< char >{} };
    return parse_fixes_csv( text, sigma_r, sigma_v, path.string() );
}

std::string format_fixes_csv( const FixSet& fixes )
{
    using namespace detail::fixes_file_impl;
    const bool v = !fixes.velocities.empty();
    std::string out = "# fixes\n# frame: ITRF\n# units: km, km/s\n";
    out += v ? "epoch,x,y,z,vx,vy,vz\n" : "epoch,x,y,z\n";
    for ( std::size_t i = 0; i < fixes.epochs.size(); ++i )
    {
        const Vec3d& r = fixes.positions[i];
        out += std::format( "{},{:.9f},{:.9f},{:.9f}", epoch_text( fixes.epochs[i] ), r[0], r[1], r[2] );
        if ( v )
        {
            const Vec3d& w = fixes.velocities[i];
            out += std::format( ",{:.12f},{:.12f},{:.12f}", w[0], w[1], w[2] );
        }
        out += '\n';
    }
    return out;
}

std::expected< void, Error > write_fixes_csv( const std::filesystem::path& path, const FixSet& fixes )
{
    std::ofstream out{ path, std::ios::binary };
    out << format_fixes_csv( fixes );
    if ( !out )
    {
        return std::unexpected{ Error{ .component = "estimation.fixes_file",
                                       .message = std::format( "cannot write '{}'", path.string() ) } };
    }
    return {};
}

} // namespace lunorbit::estimation

namespace lunorbit::estimation
{

std::optional< std::string > mass_change_problem( const Manoeuvre& m )
{
    if ( !std::isfinite( m.delta_mass ) || m.delta_mass > 0.0 )
    {
        return "delta_mass is the mass change of the burn: negative";
    }
    if ( !std::isfinite( m.specific_impulse ) || m.specific_impulse < 0.0 )
    {
        return "specific_impulse must be positive";
    }
    if ( m.delta_mass != 0.0 && m.specific_impulse != 0.0 )
    {
        return "delta_mass or specific_impulse, not both";
    }
    return std::nullopt;
}

namespace detail::od_impl
{

bool decide_tracking_edits( const OdProblem& p, const OdSettings& s, bool first, Linearisation& out )
{
    const auto& measured = p.tracking.measurements;
    bool changed = false;
    for ( const TrackingKind kind : tracking_kinds )
    {
        std::vector< std::size_t > of_kind;
        std::vector< double > e;
        for ( std::size_t i = 0; i < measured.size(); ++i )
        {
            if ( measured[i].kind == kind )
            {
                of_kind.push_back( i );
                e.push_back( std::abs( out.tracking[i].residual ) / measured[i].sigma );
            }
        }
        double& threshold = out.tracking_thresholds[static_cast< std::size_t >( kind )];
        threshold = edit_threshold( e, s.edit, 1 ) * ( first ? first_edit_factor : 1.0 );
        const auto used = edits( e, threshold, s.edit_cap );
        for ( std::size_t k = 0; k < of_kind.size(); ++k )
        {
            bool& before = out.tracking[of_kind[k]].used;
            changed = changed || before != used[k];
            before = used[k];
        }
    }
    return changed;
}

namespace
{

// The number of a measurement's bias among the problem's.
[[nodiscard]] std::optional< std::size_t > bias_of( const OdProblem& p, const TrackingMeasurement& m )
{
    const auto b = std::ranges::find_if(
        p.biases, [&]( const TrackingBias& x ) { return x.station == m.station && x.kind == m.kind; } );
    return b == p.biases.end() ? std::nullopt : std::optional{ static_cast< std::size_t >( b - p.biases.begin() ) };
}

// Every measurement as the orbit has it, its residual with its bias at q.
[[nodiscard]] std::expected< std::vector< TrackingValue >, Error > observe(
    const OdProblem& p, const Layout& l, const Eigen::VectorXd& q, Linearisation& out )
{
    const std::vector< TrackingMeasurement >& measured = p.tracking.measurements;
    const auto table = p.model->earth_orientation();
    const StateAt arc = [&]( const Tdb& t ) { return out.arc.values( t ); };
    const StateAt at = p.geocentric ? p.geocentric( arc ) : arc;
    std::vector< TrackingValue > values;
    values.reserve( measured.size() );
    out.tracking.reserve( measured.size() );
    for ( std::size_t i = 0; i < measured.size(); ++i )
    {
        const TrackingMeasurement& m = measured[i];
        auto h = tracking_value( p.tracking, i, table, at, p.raisers );
        if ( !h )
        {
            return std::unexpected{ error(
                std::format(
                    "tracking measurement {} ({} at {}, received at {}): {}; keep those whose signal met the "
                    "spacecraft inside the arc (tracking_within; in Python, tracking.within( start, end ), whose "
                    "margin is the "
                    "signal's way)",
                    i, tracking_kind_name( m.kind ), p.tracking.stations[m.station].name, m.epoch,
                    h.error().message ) ) };
        }
        double bias = 0.0;
        if ( const auto b = bias_of( p, m ) )
        {
            const Eigen::Index j = l.biases[*b];
            bias = j >= 0 ? q[j] : p.biases[*b].value;
        }
        out.tracking.push_back(
            { .residual = tracking_residual( m.kind, m.value, h->value + bias ), .elevation = h->elevation } );
        values.push_back( std::move( *h ) );
    }
    return values;
}

// (6), (7): a measurement's partials to the arc's columns, n of them.
[[nodiscard]] std::expected< Eigen::VectorXd, Error > partials_of(
    const TrackingValue& value, const Linearisation& lin, Eigen::Index n )
{
    Eigen::VectorXd out = Eigen::VectorXd::Zero( n );
    for ( std::size_t place = 0; place < value.count; ++place )
    {
        const auto x = lin.arc.state( value.places[place].epoch );
        if ( !x )
        {
            return std::unexpected{ x.error() };
        }
        for ( int c = 0; c < 6; ++c )
        {
            const double g = value.places[place].gradient[c];
            const auto width = std::min( static_cast< Eigen::Index >( ( *x )[c].columns() ), n );
            for ( Eigen::Index j = 0; j < width; ++j )
            {
                out[j] += g * ( *x )[c].d[static_cast< std::size_t >( j )];
            }
        }
    }
    return out;
}

} // namespace

std::expected< void, Error > track(
    const OdProblem& p, const OdSettings& s, const Layout& l, const Eigen::VectorXd& q, bool first,
    const Linearisation* frozen, Linearisation& out )
{
    const std::vector< TrackingMeasurement >& measured = p.tracking.measurements;
    out.tracking_thresholds.fill( std::numeric_limits< double >::infinity() );
    if ( measured.empty() )
    {
        return {};
    }
    const auto values = observe( p, l, q, out );
    if ( !values )
    {
        return std::unexpected{ values.error() };
    }
    if ( frozen != nullptr )
    {
        out.tracking_thresholds = frozen->tracking_thresholds;
        for ( std::size_t i = 0; i < measured.size(); ++i )
        {
            out.tracking[i].used = frozen->tracking[i].used;
        }
    }
    else
    {
        decide_tracking_edits( p, s, first, out );
    }
    const auto n = static_cast< Eigen::Index >( l.names.size() );
    for ( std::size_t i = 0; i < measured.size(); ++i )
    {
        if ( !out.tracking[i].used )
        {
            ++out.edited;
            continue;
        }
        auto partials = partials_of( ( *values )[i], out, n );
        if ( !partials )
        {
            return std::unexpected{ partials.error() };
        }
        if ( const auto b = bias_of( p, measured[i] ); b && l.biases[*b] >= 0 )
        {
            ( *partials )[l.biases[*b]] = 1.0;
        }
        const double w = 1.0 / measured[i].sigma;
        auto row = out.srif.row();
        for ( Eigen::Index j = 0; j < n; ++j )
        {
            row( j ) = w * ( *partials )[j] * l.scale[j];
        }
        row( n ) = w * out.tracking[i].residual;
        out.measured_sum += row( n ) * row( n );
        ++out.measurements;
    }
    return {};
}

namespace
{

// A step of Gauss-Newton from a linearisation: the unknowns' change, and its size in their formal sigmas (7).
struct Change
{
    Eigen::VectorXd q;
    double size{ 0.0 };
};

[[nodiscard]] double in_sigmas( const Eigen::VectorXd& delta, const Eigen::MatrixXd& covariance )
{
    return ( delta.array().abs() / covariance.diagonal().array().sqrt() ).maxCoeff();
}

[[nodiscard]] std::expected< Change, Error > step_of( Linearisation& lin, const Layout& l )
{
    if ( auto e = deficiency( lin.srif, l ) )
    {
        return std::unexpected{ *e };
    }
    const auto delta = lin.srif.solve();
    const auto p = lin.srif.covariance();
    if ( !delta || !p )
    {
        return std::unexpected{ delta ? p.error() : delta.error() };
    }
    return Change{ .q = l.scale.cwiseProduct( *delta ), .size = in_sigmas( *delta, *p ) };
}

// The step of the state alone, the other unknowns held: [ U | z ] is triangular and the state comes first, so that its
// own corner is the information about it. After step_of, which checks the rank.
[[nodiscard]] Change state_step_of( const Linearisation& lin, const Layout& l )
{
    const Eigen::MatrixXd& info = lin.srif.information();
    const auto corner = info.topLeftCorner( 6, 6 ).triangularView< Eigen::Upper >();
    const Eigen::VectorXd delta = corner.solve( info.col( info.cols() - 1 ).head( 6 ) );
    const Eigen::MatrixXd inverse = corner.solve( Eigen::MatrixXd::Identity( 6, 6 ) );
    Change out{ .q = Eigen::VectorXd::Zero( l.scale.size() ),
                .size = in_sigmas( delta, inverse * inverse.transpose() ) };
    out.q.head( 6 ) = l.scale.head( 6 ).cwiseProduct( delta );
    return out;
}

// In formal sigmas: beyond what the measurements' noise or an edit moves.
constexpr double far_step = 100.0;

// From a first state far off what tracking sees of its error would go into the dynamics' parameters too, a drag
// coefficient of thousands: the state alone is corrected until it is near. Fixes are linear enough in it.
[[nodiscard]] Change step_taken( const OdProblem& p, const Layout& l, const Linearisation& lin, const Change& whole )
{
    if ( p.tracking.measurements.empty() )
    {
        return whole;
    }
    const Change state = state_step_of( lin, l );
    return state.size > far_step ? state : whole;
}

// The linearisation after a step, and q moved by it. A step from far off may lead farther still, or out of what can be
// computed: a part of it does not, as its direction is one of descent, and it is halved, six times at most.
[[nodiscard]] std::expected< Linearisation, Error > linearise_after(
    const OdProblem& p, const OdSettings& s, const Prepared& prep, const Linearisation& lin, const Change& step,
    bool freeze, Eigen::VectorXd& q )
{
    constexpr int halvings = 6;
    const Eigen::VectorXd from = q;
    for ( int k = 0;; ++k )
    {
        q = from + std::ldexp( 1.0, -k ) * step.q;
        auto next = linearise( p, s, prep, q, false, freeze ? &lin : nullptr );
        const bool farther = !next || next->rms() > lin.rms();
        if ( !farther || !( step.size > far_step ) || k == halvings )
        {
            return next;
        }
    }
}

// Why no step could be taken; after steps from far off the unknown the error names is not the reason.
[[nodiscard]] Error lost( Error e, const std::vector< Iteration >& history, double rms )
{
    if ( !history.empty() && history.back().step > far_step )
    {
        e.message = std::format(
            "the first state is too far off: after {} {} the RMS is {:.3g} sigma, and {}", history.size(),
            history.size() == 1 ? "step" : "steps", rms, e.message );
    }
    return e;
}

} // namespace

} // namespace detail::od_impl

std::expected< OdResult, Error > estimate( const OdProblem& problem, const OdSettings& settings )
{
    constexpr int tracking_edit_reviews = 3;
    using namespace detail::od_impl;
    auto prep = prepare( problem, settings );
    if ( !prep )
    {
        return std::unexpected{ prep.error() };
    }
    const Layout& l = prep->layout;
    Eigen::VectorXd q = l.prior;
    auto first = linearise( problem, settings, *prep, q, true );
    if ( !first )
    {
        return std::unexpected{ first.error() };
    }
    std::optional< Linearisation > lin{ std::move( *first ) };
    std::vector< Iteration > history;
    int reviews = 0;
    int allowed = settings.max_iterations;
    for ( int k = 1; k <= allowed; ++k )
    {
        const auto step = step_of( *lin, l );
        if ( !step )
        {
            return std::unexpected{ lost( step.error(), history, lin->rms() ) };
        }
        history.push_back( { .rms = lin->rms(), .edited = lin->edited, .step = step->size } );
        // Revision 8: after edit_iterations linearisations besides the first, the edits are frozen.
        auto next = linearise_after(
            problem, settings, *prep, *lin, step_taken( problem, l, *lin, *step ), k > settings.edit_iterations, q );
        if ( !next )
        {
            return std::unexpected{ next.error() };
        }
        const bool same_edits = next->same_edits( *lin );
        lin.emplace( std::move( *next ) );
        if ( step->size < settings.epsilon && same_edits )
        {
            // Spec 0043: the tracking's edits were decided while the orbit was still off, kilometres where the first
            // state was given. At the orbit found they are decided again, and the fit goes on where they change.
            if ( reviews < tracking_edit_reviews && decide_tracking_edits( problem, settings, false, *lin ) )
            {
                ++reviews;
                allowed = k + settings.max_iterations; // the fit with other edits is one of its own
                auto reviewed = linearise( problem, settings, *prep, q, false, &*lin );
                if ( !reviewed )
                {
                    return std::unexpected{ reviewed.error() };
                }
                lin.emplace( std::move( *reviewed ) );
                continue;
            }
            return result( problem, *prep, q, antenna_at( problem, l, q ), std::move( *lin ), k, std::move( history ) );
        }
    }
    // Revision 8: the last linearisation as the result, not converged; an error only where its RMS is not finite.
    if ( !std::isfinite( lin->rms() ) )
    {
        return std::unexpected{ error(
            std::format(
                "no convergence after {} iterations (last step {:.3g} sigma)", allowed,
                history.empty() ? 0.0 : history.back().step ) ) };
    }
    auto out =
        result( problem, *prep, q, antenna_at( problem, l, q ), std::move( *lin ), allowed, std::move( history ) );
    if ( out )
    {
        out->converged = false;
    }
    return out;
}

std::expected< Vec6d, Error > initial_state(
    const dynamics::Model& model, const FixSet& fixes, const Tdb& t0, const InitialStateSettings& settings )
{
    const auto x = polynomial_state( model, fixes, t0, settings );
    if ( !x || !( time_frames::Duration{} < settings.refine ) )
    {
        return x;
    }
    const Tdb t1 = t0 + settings.refine;
    const OdProblem problem{ .model = &model, .t0 = t0, .t1 = t1, .x0 = *x, .fixes = fixes_within( fixes, t0, t1 ) };
    const auto od = estimate( problem );
    if ( !od )
    {
        return std::unexpected{ Error{
            .component = "estimation.initial_state",
            .message = std::format( "refining over {}: {}", settings.refine, od.error().message ) } };
    }
    return od->x0;
}

} // namespace lunorbit::estimation

namespace lunorbit::estimation
{

std::expected< Prediction, Error > predict(
    const dynamics::Model& model, const OdResult& od, const PredictionSettings& settings )
{
    using namespace detail::prediction_impl;
    const Tdb from = settings.from.value_or( od.arc.epochs.empty() ? Tdb{} : od.arc.epochs.back() );
    if ( auto ok = check( model, od, settings, from ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    const auto x_from = od.arc.state( from );
    if ( !x_from )
    {
        return std::unexpected{ x_from.error() };
    }
    // Spec 0019 (5): the mass the arc has at t_p, with the columns of its burns.
    std::optional< Global > relative;
    if ( !od.arc.mass_ratio.empty() )
    {
        relative = od.arc.relative_mass_at( from ); // spec 0027 (3): with what a burn before t_p spent
    }
    return assemble(
        model, settings, od.arc.epochs.front(), from, *x_from, od.columns, od.covariance, &od,
        [&]( std::size_t k ) { return parameter( model, od, settings, from, k ); }, relative );
}

std::expected< Prediction, Error > predict_from_state(
    const dynamics::Model& model, const StateStart& start, const PredictionSettings& settings )
{
    using namespace detail::prediction_impl;
    if ( settings.from && *settings.from != start.epoch )
    {
        return std::unexpected{ error( "a prediction from a state starts at the state's epoch" ) };
    }
    if ( auto ok = check_settings( model, settings, start.epoch ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    const auto& described = model.description().parameters;
    for ( const auto& [name, value] : start.parameters )
    {
        if ( std::ranges::find( described, name, &dynamics::ParameterDescription::name ) == described.end() )
        {
            return std::unexpected{ error( std::format( "'{}' is not a parameter of the model", name ) ) };
        }
    }
    std::optional< Global > relative;
    if ( start.mass != 0.0 )
    {
        const auto scales = dynamics::mass_scales( model );
        if ( !scales || !( start.mass > 0.0 ) )
        {
            return std::unexpected{ error(
                std::format(
                    "a start with a mass of {} kg: {}", start.mass,
                    scales ? std::string{ "it must be positive" } : scales.error().message ) ) };
        }
        relative = Global{ start.mass / scales->mass };
    }
    Vec< Global, 6 > x;
    std::vector< std::string > columns;
    for ( int i = 0; i < 6; ++i )
    {
        x[i] = Global{ start.x[i] };
        x[i].d.resize( 6 );
        x[i].d[static_cast< std::size_t >( i )] = 1.0;
        columns.push_back( std::format( "x0[{}]", i ) );
    }
    return assemble(
        model, settings, start.epoch, start.epoch, x, std::move( columns ), Eigen::MatrixXd{ start.covariance },
        nullptr,
        [&]( std::size_t k )
        {
            const std::string& name = described[k].name;
            if ( const auto v = settings.values.find( name ); v != settings.values.end() )
            {
                return Global{ v->second };
            }
            if ( const auto v = start.parameters.find( name ); v != start.parameters.end() )
            {
                return Global{ v->second };
            }
            return Global{ model.parameters()[k] };
        },
        relative );
}

} // namespace lunorbit::estimation

namespace lunorbit::estimation
{

std::expected< std::vector< OemTag >, Error > oem_tags( const OemProductSettings& s )
{
    using namespace detail::products_impl;
    const auto labels = grid( s );
    if ( !labels )
    {
        return std::unexpected{ labels.error() };
    }
    std::vector< OemTag > out;
    out.reserve( labels->size() );
    for ( const std::int64_t label : *labels )
    {
        const auto tag = time_frames::detail::calendar_from_offset( Duration::from_seconds( label ) );
        const auto t = time_frames::oem_epoch( tag, s.time_system, s.leap_seconds );
        if ( !t )
        {
            return std::unexpected{ t.error() };
        }
        out.push_back( { .tag = tag, .epoch = *t } );
    }
    return out;
}

namespace
{

// The product's segments (spec 0019): `add( i, tag, segment )` writes tag i's data into the segment; the first tag
// after a break starts a new segment, and a tag at the break belongs to the earlier one, or with `later` to the new
// one; the metadata about `center`.
template< class Add >
[[nodiscard]] std::expected< time_frames::Oem, Error > segmented(
    const OemProductSettings& s, std::span< const OemTag > tags, std::string_view center, bool later, const Add& add )
{
    std::vector< Tdb > breaks = s.breaks;
    std::ranges::sort( breaks );
    time_frames::Oem out;
    time_frames::OemSegment g;
    std::size_t next_break = 0;
    for ( std::size_t i = 0; i < tags.size(); ++i )
    {
        bool new_segment = false;
        while ( next_break < breaks.size() &&
                ( breaks[next_break] < tags[i].epoch || ( later && breaks[next_break] == tags[i].epoch ) ) )
        {
            new_segment = true;
            ++next_break;
        }
        if ( new_segment && !g.states.empty() )
        {
            g.metadata = segment_metadata( center, s, g );
            out.segments.push_back( std::move( g ) );
            g = time_frames::OemSegment{};
        }
        if ( auto ok = add( i, tags[i].tag, g ); !ok )
        {
            return std::unexpected{ ok.error() };
        }
    }
    g.metadata = segment_metadata( center, s, g );
    out.segments.push_back( std::move( g ) );
    out.header = { .version = s.version, .creation_date = s.creation_date, .originator = s.originator };
    return out;
}

} // namespace

std::expected< time_frames::Oem, Error > oem_product( const Prediction& p, const OemProductSettings& s )
{
    using namespace detail::products_impl;
    if ( auto ok = check( p, s ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    const auto tags = oem_tags( s );
    if ( !tags )
    {
        return std::unexpected{ tags.error() };
    }
    auto out = segmented(
        s, *tags, p.model->description().dynamics.center, false,
        [&]( std::size_t i, const time_frames::DateTime& tag, time_frames::OemSegment& g )
        {
            const bool covariance = s.covariance_every > 0 && i % static_cast< std::size_t >( s.covariance_every ) == 0;
            return sample( p, s, tag, covariance, g );
        } );
    if ( !out )
    {
        return out;
    }
    for ( auto& segment : out->segments )
    {
        if ( !segment.covariances.empty() )
        {
            segment.covariance_comments.push_back( covariance_comment( p ) );
        }
    }
    return out;
}

std::expected< time_frames::Oem, Error > states_oem(
    const OemProductSettings& s, std::span< const Vec6d > states, std::string_view center )
{
    using namespace detail::products_impl;
    if ( s.object_name.empty() || s.originator.empty() )
    {
        return std::unexpected{ error( "object_name and originator are required" ) };
    }
    if ( s.interpolation_degree < 0 )
    {
        return std::unexpected{ error( "interpolation_degree must not be negative" ) };
    }
    if ( center.empty() )
    {
        return std::unexpected{ error( "the states' centre is required" ) };
    }
    const auto tags = oem_tags( s );
    if ( !tags )
    {
        return std::unexpected{ tags.error() };
    }
    if ( states.size() != tags->size() )
    {
        return std::unexpected{ error(
            std::format( "{} states for the grid's {} time tags", states.size(), tags->size() ) ) };
    }
    return segmented(
        s, *tags, center, true,
        [&]( std::size_t i, const time_frames::DateTime& tag,
             time_frames::OemSegment& g ) -> std::expected< void, Error >
        {
            g.states.push_back( { .epoch = tag, .x = states[i] } );
            return {};
        } );
}

} // namespace lunorbit::estimation
