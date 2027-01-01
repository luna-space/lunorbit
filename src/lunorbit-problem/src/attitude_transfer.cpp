// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/problem/host/attitude_transfer.hpp.
#include "lunorbit/problem/host/attitude_transfer.hpp"

namespace lunorbit::problem
{

std::expected< AttitudeTransferProblem, Error > attitude_transfer_problem(
    const AttitudeTransferSetup& s, const CollocationResult& alone )
{
    namespace impl = detail::attitude_transfer_impl;
    namespace ci = detail::collocation_impl;
    const auto& model = s.transfer.transfer.model;
    const bool switched = model.fraction < 1.0 || s.transfer.transfer.fraction != FractionForm::Given;
    const bool coasting = switched || dynamics::detail::averaged_impl::limited( model );
    if ( coasting && s.batch != nullptr )
    {
        return std::unexpected{ impl::error(
            "the blocks' batch takes continuous thrust: the model's fraction 1, no eclipses, no free fraction (spec "
            "0029 increment 4 on the threads)" ) };
    }
    if ( !( s.weight >= 0.0 ) )
    {
        return std::unexpected{ impl::error( "a weight of the power lost of at least 0 (spec 0029 (13))" ) };
    }
    if ( s.transfer.place_rounds > 0 )
    {
        return std::unexpected{ impl::error(
            "the joint problem holds the path constraints at their places as given: no rounds of places (spec 0028 "
            "(92))" ) };
    }
    // Revision 13 (35): the transfer with the places lifted (the alone's unknowns, then the lifts at its interpolants).
    CollocationSetup lifted = s.transfer;
    lifted.lifted = s.places;
    auto start = collocation_start( lifted );
    if ( !start )
    {
        return std::unexpected{ start.error() };
    }
    const Eigen::Index transfer = start->data->unknowns() - start->data->lifted();
    if ( alone.sqp.z.size() != transfer )
    {
        return std::unexpected{ impl::error( "the transfer alone: an optimum of the setup's transfer" ) };
    }
    Eigen::VectorXd zt = Eigen::VectorXd::Zero( start->data->unknowns() );
    zt.head( transfer ) = alone.sqp.z;
    ci::set_lifts( *start->data, zt );
    auto joint = std::make_shared< impl::Joint >();
    joint->trajectory = start->data;
    joint->problem = collocation_problem( start->data );
    joint->nt = start->data->unknowns();
    joint->mt = start->data->equations();
    joint->coasting = coasting;
    joint->switched = switched;
    joint->model = model;
    joint->lifted = !s.places.empty();
    const ci::Data& d = *start->data;
    const ci::Unpacked ut = ci::unpack( d, zt );
    const std::vector< ci::PlaceInputs > inputs = impl::block_inputs( d, ut );
    const std::size_t points = inputs.size();
    impl::fix_suns( *joint, inputs );
    auto [problems, solved, failures] = impl::first_solves( s, d, inputs );
    AttitudeTransferProblem out{};
    std::vector< Eigen::VectorXd > blocks;
    for ( std::size_t k = 0; k < points; ++k )
    {
        if ( !problems[k] )
        {
            return std::unexpected{ impl::error(
                std::format( "{} {}: {}", joint->lifted ? "place" : "point", k, problems[k].error().message ) ) };
        }
        if ( !failures[k].empty() )
        {
            return std::unexpected{ impl::error(
                std::format( "{} {}'s attitude alone: {}", joint->lifted ? "place" : "point", k, failures[k] ) ) };
        }
        joint->blocks.push_back( problems[k]->data );
        blocks.push_back( problems[k]->z );
        if ( auto& r = solved[k]; r.has_value() )
        {
            out.first.push_back( std::move( r.value() ) );
        }
    }
    joint->na = joint->blocks.front()->unknowns();
    joint->ma = joint->blocks.front()->equations();
    joint->batch = s.batch;
    for ( const auto& a : joint->blocks )
    {
        const Vec3d& sun = a->points.front().sun;
        joint->revolutions.push_back(
            dynamics::AttitudeBatchRevolution{ .revolution = impl::revolution_of( *a, d ),
                                               .sun = { sun[0], sun[1], sun[2] } } );
    }
    const auto f0 = joint->problem.objective( zt );
    if ( !f0 )
    {
        return std::unexpected{ f0.error() };
    }
    joint->weight = s.weight * std::max( std::fabs( f0->f ), 1e-300 ) / static_cast< double >( points );
    Eigen::VectorXd z( joint->unknowns() );
    z.head( joint->nt ) = zt;
    for ( std::size_t k = 0; k < points; ++k )
    {
        z.segment( joint->first( k ), joint->na ) = blocks[k];
    }
    const std::shared_ptr< const impl::Joint > data = joint;
    out.problem = impl::joint_problem( data );
    out.z = std::move( z );
    out.data = data;
    return out;
}

SqpOptions attitude_transfer_options()
{
    return SqpOptions{ .optimality = 1e-6, .negligible = 1e-9 };
}

std::expected< AttitudeTransferResult, Error > attitude_transfer(
    const AttitudeTransferSetup& s, const SqpOptions& options )
{
    namespace impl = detail::attitude_transfer_impl;
    const auto& model = s.transfer.transfer.model;
    const bool switched = model.fraction < 1.0 || s.transfer.transfer.fraction != FractionForm::Given;
    const std::vector< double > widths =
        switched && !s.widths.empty() ? s.widths : std::vector< double >{ model.switch_width };
    if ( std::ranges::any_of( widths, []( double width ) { return !( width > 0.0 ); } ) )
    {
        return std::unexpected{ impl::error( "the switch's widths: above 0 (spec 0029 (25))" ) };
    }
    AttitudeTransferSetup step = s;
    step.transfer.transfer.model.switch_width = widths.front();
    auto first = impl::solve_width( step, options );
    if ( !first )
    {
        return std::unexpected{ first.error() };
    }
    impl::WidthSolve last = std::move( *first );
    std::vector< AttitudeTransferStep > steps;
    steps.push_back( impl::step_of( widths.front(), last ) );
    for ( std::size_t i = 1; i < widths.size(); ++i )
    {
        // Warm: the law, the duration and the fractions of the transfer alone before.
        step.transfer.transfer.model.switch_width = widths[i];
        step.transfer.guess_nodes = last.alone.nodes;
        step.transfer.guess_duration = last.alone.outcome.duration;
        step.transfer.guess_fractions = last.alone.fractions;
        auto next = impl::solve_width( step, options );
        if ( !next )
        {
            return std::unexpected{ next.error() };
        }
        last = std::move( *next );
        steps.push_back( impl::step_of( widths[i], last ) );
    }
    return impl::transfer_result( step, std::move( last ), std::move( steps ) );
}

} // namespace lunorbit::problem
