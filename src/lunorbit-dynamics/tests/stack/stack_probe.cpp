// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// On-board stack budget probes (ADR-0025): the on-board call patterns of the dynamics, built by the on-board
// preset with its compiler and options plus -fcallgraph-info=su. tools/check_stack.py adds up the deepest call
// chain of each probe and checks it against the budget.
//
// Each probe propagates a whole arc and keeps on its own stack everything the arc needs (DOP853 workspace, dense
// segment, Lobatto sweep state), so its figure is the stack the calling task must provide. The model is the
// built model of spec 0007 (ephemeris chains, point masses, parameters); C is the local column capacity.
#include <cstddef>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/events.hpp"
#include "lunorbit/dynamics/integration.hpp"
#include "lunorbit/dynamics/lobatto.hpp"
#include "lunorbit/dynamics/model.hpp"
#include "lunorbit/dynamics/stormer_cowell.hpp"
#include "lunorbit/dynamics/stormer_cowell_tableau.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::stack_probe
{

using dynamics::Dop853Segment;
using dynamics::Dop853Settings;
using dynamics::Dop853State;
using dynamics::Dop853Workspace;
using dynamics::IntegrationStatus;
using dynamics::LobattoSweep;
using dynamics::LobattoTableau;
using dynamics::ModelDynamics;
using dynamics::StormerCowellSegment;
using dynamics::StormerCowellSettings;
using dynamics::StormerCowellState;
using time_frames::TimeScale;
using Tdb = time_frames::Epoch< TimeScale::TDB >;
template< std::size_t C >
using Local = math::Dual< double, math::Static< C > >;

// Co-propagation: DOP853 on the state and C local columns, with dense output (as for event location).
template< std::size_t C >
double copropagation(
    const ModelDynamics< Local< C > >& f, const Dop853Settings& settings,
    const Dop853State< Local< C >, 6, TimeScale::TDB >& start, const Tdb& t_end ) noexcept
{
    Dop853Workspace< Local< C >, 6 > ws{};
    double last = 0.0;
    const auto end = dynamics::dop853_integrate(
        f, settings, t_end, start, ws,
        [&]( const Dop853Segment< Local< C >, 6, TimeScale::TDB >& segment ) { last = segment.r[0][0].v; } );
    return end ? end->x[0].v + last : last;
}

// Co-propagation with the shadow's contacts as events (spec 0014): the same arc for a model with SRP and occulters,
// whose steps end at the contacts.
template< std::size_t C >
double contacts(
    const ModelDynamics< Local< C > >& f, const Dop853Settings& settings,
    const Dop853State< Local< C >, 6, TimeScale::TDB >& start, const Tdb& t_end ) noexcept
{
    Dop853Workspace< Local< C >, 6 > ws{};
    double last = 0.0;
    const auto end = dynamics::dop853_integrate_contacts(
        f, settings, t_end, start, ws,
        [&]( const Dop853Segment< Local< C >, 6, TimeScale::TDB >& segment ) { last = segment.r[0][0].v; } );
    return end ? end->x[0].v + last : last;
}

// The staggered two-pass form (spec 0009): DOP853 on the state alone, and a Lobatto step on C columns as each
// pass-1 step is accepted.
template< std::size_t C >
double staggered(
    const LobattoTableau& tableau, const ModelDynamics< double >& f, const ModelDynamics< Local< C > >& fl,
    const Dop853Settings& settings, const Dop853State< double, 6, TimeScale::TDB >& start, const Tdb& t_end ) noexcept
{
    Dop853Workspace< double, 6 > ws{};
    LobattoSweep< C, TimeScale::TDB > sweep;
    bool ok = true;
    const auto end = dynamics::dop853_integrate(
        f, settings, t_end, start, ws, [&]( const Dop853Segment< double, 6, TimeScale::TDB >& segment )
        { ok = ok && dynamics::lobatto_sweep< C >( tableau, fl, sweep, segment ).status == IntegrationStatus::Ok; } );
    if ( !end || !ok )
    {
        return 0.0;
    }
    ok = dynamics::lobatto_sweep_end< C >( tableau, fl, sweep, end->x ).status == IntegrationStatus::Ok;
    return ok ? sweep.l( 0, 0 ) : 0.0;
}

// Co-propagation with Stormer-Cowell (spec 0013): the DOP853 start and end piece, and the multistep steps with dense
// output, on the state and C local columns.
template< std::size_t C >
double stormer_cowell(
    const ModelDynamics< Local< C > >& f, const dynamics::stormer_cowell::Tableau& tableau,
    const StormerCowellSettings& settings, const Tdb& t0, const Vec< Local< C >, 6 >& x0, const Tdb& t_end ) noexcept
{
    Dop853Workspace< Local< C >, 6 > ws{};
    StormerCowellState< Local< C >, 6, TimeScale::TDB > state{};
    double last = 0.0;
    const auto piece = [&]( const Dop853Segment< Local< C >, 6, TimeScale::TDB >& segment )
    { last = segment.r[0][0].v; };
    if ( dynamics::stormer_cowell_start( f, settings, t0, x0, t_end, 0.0, ws, piece, state ).status !=
         IntegrationStatus::Ok )
    {
        return 0.0;
    }
    if ( dynamics::stormer_cowell_integrate(
             f, tableau, settings, t_end, state,
             [&]( const StormerCowellSegment< Local< C >, 6, TimeScale::TDB >& segment ) { last = segment.x1[0].v; } )
             .status != IntegrationStatus::Ok )
    {
        return last;
    }
    const auto end = dynamics::stormer_cowell_finish( f, settings, state, t_end, ws, piece );
    return end ? end->x[0].v + last : last;
}

// The entry points that tools/check_stack.py measures: lunorbit::stack_probe::<pattern>_<C>.
#define LUNORBIT_STACK_PROBE( C )                                                                                      \
    double copropagation_##C(                                                                                          \
        const ModelDynamics< Local< C > >& f, const Dop853Settings& settings,                                          \
        const Dop853State< Local< C >, 6, TimeScale::TDB >& start, const Tdb& t_end ) noexcept                         \
    {                                                                                                                  \
        return copropagation< C >( f, settings, start, t_end );                                                        \
    }                                                                                                                  \
    double contacts_##C(                                                                                               \
        const ModelDynamics< Local< C > >& f, const Dop853Settings& settings,                                          \
        const Dop853State< Local< C >, 6, TimeScale::TDB >& start, const Tdb& t_end ) noexcept                         \
    {                                                                                                                  \
        return contacts< C >( f, settings, start, t_end );                                                             \
    }                                                                                                                  \
    double staggered_##C(                                                                                              \
        const LobattoTableau& tableau, const ModelDynamics< double >& f, const ModelDynamics< Local< C > >& fl,        \
        const Dop853Settings& settings, const Dop853State< double, 6, TimeScale::TDB >& start,                         \
        const Tdb& t_end ) noexcept                                                                                    \
    {                                                                                                                  \
        return staggered< C >( tableau, f, fl, settings, start, t_end );                                               \
    }                                                                                                                  \
    double stormer_cowell_##C(                                                                                         \
        const ModelDynamics< Local< C > >& f, const dynamics::stormer_cowell::Tableau& tableau,                        \
        const StormerCowellSettings& settings, const Tdb& t0, const Vec< Local< C >, 6 >& x0,                          \
        const Tdb& t_end ) noexcept                                                                                    \
    {                                                                                                                  \
        return stormer_cowell< C >( f, tableau, settings, t0, x0, t_end );                                             \
    }

LUNORBIT_STACK_PROBE( 8 )
LUNORBIT_STACK_PROBE( 16 )
LUNORBIT_STACK_PROBE( 24 )

#undef LUNORBIT_STACK_PROBE

} // namespace lunorbit::stack_probe
