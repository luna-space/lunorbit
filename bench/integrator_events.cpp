// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Stormer-Cowell against DOP853 where the events are many (spec 0013, "Many events"): a
// Swarm-like orbit (460 km, 87.35 degrees) whose plane holds the Sun, so it is eclipsed on every revolution, on an
// operational model (EIGEN-5C 70 x 70, Sun and Moon, NRLMSISE-00 drag, radiation pressure with the Earth as occulter,
// solid tides), over 1, 7 and 30 days. Each integrator against DOP853 at 1e-15 with the contacts: its time (best
// of three), its evaluations, and the largest position error at the hours of the arc. Stormer-Cowell with the
// contacts restarts at each of them (spec 0014); "no contacts" hides them from both integrators (the shadow is still
// in the force), as a long ballistic propagation without eclipse events would.
//
//     lunorbit_integrator_events <model.yaml>     (a model file with those terms)
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <functional>
#include <numbers>
#include <print>
#include <string>
#include <vector>

#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_boundary.hpp"
#include "lunorbit/dynamics/host/model_config.hpp"
#include "lunorbit/dynamics/host/stormer_cowell.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"

namespace
{

namespace dyn = lunorbit::dynamics;
namespace tf = lunorbit::time_frames;
using lunorbit::Vec6d;
using Tdb = tf::Epoch< tf::TimeScale::TDB >;
using Clock = std::chrono::steady_clock;

// The model's dynamics without its contact functions: the shadow stays in the force, no step ends at a contact.
struct NoContacts
{
    using Error = dyn::ModelError;
    dyn::ModelDynamics< double > f{};

    template< lunorbit::math::Real T, lunorbit::math::Real Dt >
        requires std::constructible_from< T, Dt >
    [[nodiscard]] auto operator()( const Tdb& t_ref, const Dt& dt, const lunorbit::Vec< T, 6 >& x ) const noexcept
    {
        return f( t_ref, dt, x );
    }
};

struct Run
{
    std::function< Vec6d( const Tdb& ) > state;
    long long evaluations{ 0 };
    std::size_t restarts{ 0 };
};

template< class Make >
double best_ms( const Make& make, Run& run )
{
    double best = 1e300;
    for ( int k = 0; k < 3; ++k )
    {
        const auto begin = Clock::now();
        run = make();
        best = std::min( best, std::chrono::duration< double, std::milli >( Clock::now() - begin ).count() );
    }
    return best;
}

template< class F >
Run dop853( const F& f, const Tdb& t0, const Vec6d& x0, const Tdb& t1, double tol )
{
    auto sol = dyn::integrate( f, t0, x0, t1, dyn::Options{ .rtol = tol, .atol = tol, .max_steps = 100'000'000 } );
    if ( !sol )
    {
        throw std::runtime_error( "DOP853: " + sol.error().message );
    }
    auto shared = std::make_shared< typename decltype( sol )::value_type >( std::move( *sol ) );
    return Run{ .state = [shared]( const Tdb& t ) { return shared->state( t ).value(); },
                .evaluations = shared->evaluations };
}

template< class F >
Run stormer_cowell( const F& f, double step, int order, const Tdb& t0, const Vec6d& x0, const Tdb& t1 )
{
    const dyn::StormerCowellSettings s{ .step = step, .order = order };
    auto traj = dyn::propagate_stormer_cowell( f, s, t0, x0, t1 );
    if ( !traj )
    {
        throw std::runtime_error( "Stormer-Cowell: " + traj.error().message );
    }
    auto shared = std::make_shared< typename decltype( traj )::value_type >( std::move( *traj ) );
    return Run{ .state = [shared]( const Tdb& t ) { return shared->state( t ).value(); },
                .evaluations = shared->evaluations,
                .restarts = shared->restarts.size() };
}

double largest_error( const Run& run, const Run& reference, const Tdb& t0, int hours )
{
    double worst = 0.0;
    for ( int h = 1; h <= hours; ++h )
    {
        const Tdb t = t0 + tf::Duration::from_hours( h );
        worst = std::max( worst, ( run.state( t ) - reference.state( t ) ).head< 3 >().norm() * 1e3 );
    }
    return worst;
}

int run( int argc, char** argv )
{
    if ( argc != 2 )
    {
        std::println( stderr, "usage: lunorbit_integrator_events <model.yaml>" );
        return 2;
    }
    const std::filesystem::path model_path = argv[1];
    const Tdb t0 = tf::parse_epoch< tf::TimeScale::TDB >( "2026-09-02T00:00:00 TDB" ).value();
    auto description =
        dyn::read_model( lunorbit::config::read_file( model_path ).value(), model_path.string() ).value();
    description.dynamics.span =
        dyn::SpanDescription{ .start = t0 - tf::Duration::from_days( 1 ), .end = t0 + tf::Duration::from_days( 31 ) };
    const auto model =
        dyn::build( std::move( description ), dyn::BuildOptions{ .base_directory = model_path.parent_path() } );
    if ( !model )
    {
        std::println( stderr, "{}", model.error() );
        return 1;
    }
    // The plane holds the Sun of 2026-09-02 (right ascension about 161.4 degrees): beta near zero.
    constexpr double deg = std::numbers::pi / 180.0;
    const Vec6d x0 = dyn::state(
        dyn::Elements< double >{
            .a = 6378.137 + 460.0, .ex = 0.0, .ey = 0.001, .i = 87.35 * deg, .raan = 161.4 * deg, .u = 0.0 },
        398600.4415 );
    const auto f = model->dynamics();
    const NoContacts plain{ .f = f };
    std::println(
        "{:>26} {:>5} {:>10} {:>11} {:>9} {:>14}", "integrator", "days", "time [ms]", "evaluations", "restarts",
        "largest [m]" );
    for ( const int days : { 1, 7, 30 } )
    {
        const Tdb t1 = t0 + tf::Duration::from_days( days );
        const Run reference = dop853( f, t0, x0, t1, 1e-15 );
        const auto row = [&]( const std::string& name, const auto& make )
        {
            Run r;
            const double ms = days == 30 ? [&]
            {
                const auto begin = Clock::now();
                r = make();
                return std::chrono::duration< double, std::milli >( Clock::now() - begin ).count();
            }()
                                         : best_ms( make, r );
            std::println(
                "{:>26} {:>5} {:>10.1f} {:>11} {:>9} {:>14.6f}", name, days, ms, r.evaluations, r.restarts,
                largest_error( r, reference, t0, 24 * days ) );
            std::fflush( stdout );
        };
        for ( const double tol : { 1e-9, 1e-10, 1e-11, 1e-12, 1e-13 } )
        {
            row( std::format( "DOP853 {:.0e}", tol ), [&] { return dop853( f, t0, x0, t1, tol ); } );
        }
        for ( const int order : { 10, 12 } )
        {
            const double h = dyn::stormer_cowell_step( *model, x0, order ).value();
            row( std::format( "SC k={} h={}s", order, h ), [&] { return stormer_cowell( f, h, order, t0, x0, t1 ); } );
        }
        for ( const double tol : { 1e-11, 1e-13 } )
        {
            row( std::format( "DOP853 {:.0e} no contacts", tol ), [&] { return dop853( plain, t0, x0, t1, tol ); } );
        }
        for ( const int order : { 10, 12 } )
        {
            const double h = dyn::stormer_cowell_step( *model, x0, order ).value();
            row( std::format( "SC k={} h={}s no contacts", order, h ),
                 [&] { return stormer_cowell( plain, h, order, t0, x0, t1 ); } );
        }
    }
    return 0;
}

} // namespace

int main( int argc, char** argv )
{
    try
    {
        return run( argc, argv );
    }
    catch ( const std::exception& e )
    {
        std::fputs( "lunorbit_integrator_events: ", stderr );
        std::fputs( e.what(), stderr );
        std::fputs( "\n", stderr );
        return 1;
    }
}
