// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Parameters at the propagator boundary (spec 0007 increment 3, tests 14 and 15): Phi, Psi and chi of a model arc
// against the augmented state, the model without parameters and a co-propagation of all global columns; named
// parameter values. Stormer-Cowell arcs against DOP853 arcs (spec 0013 increment 2b).
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <span>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_boundary.hpp"
#include "lunorbit/dynamics/host/propagator_boundary.hpp"
#include "lunorbit/dynamics/host/stormer_cowell.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/stormer_cowell.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/host/dynamic.hpp"
#include "lunorbit/math/host/variables.hpp"
#include "lunorbit/math/jacobian.hpp"
#include "lunorbit/time_frames/duration.hpp"

#include "slice_support.hpp"
#include "test_models.hpp"

namespace lunorbit_unity_id
{

using lunorbit::Mat;
using lunorbit::Mat6d;
using lunorbit::Vec;
using lunorbit::Vec6d;
using lunorbit::dynamics::Dop853Settings;
using lunorbit::dynamics::Model;
using lunorbit::dynamics::ModelDescription;
using lunorbit::dynamics::ParameterDescription;
using lunorbit::dynamics::PointMass;
using lunorbit::dynamics::ZonalJ2;
using lunorbit::dynamics::test::ParametrizedSlice;
using lunorbit::dynamics::test::slice_data;
using lunorbit::dynamics::test::slice_description;
using lunorbit::dynamics::test::Tdb;
using lunorbit::dynamics::test::vec6;
using lunorbit::time_frames::Duration;

namespace
{

using Global = lunorbit::math::Dual< double, lunorbit::math::Dynamic >;
using D2 = lunorbit::math::Dual< double, lunorbit::math::Static< 2 > >;

constexpr lunorbit::dynamics::Options options{ .rtol = 1e-13, .atol = 1e-13 };
constexpr Dop853Settings settings{ .rtol = 1e-13, .atol = 1e-13 };

// The slice model J2ThirdBody with its point mass and J2 scaled by parameters (spec 0007 test 3).
Model scaled_model()
{
    ModelDescription d = slice_description( "J2ThirdBody" );
    d.parameters = { ParameterDescription{ .name = "earth_gm_scale" }, ParameterDescription{ .name = "j2_scale" } };
    std::get< PointMass >( d.dynamics.forces[0] ).scale = "earth_gm_scale";
    std::get< ZonalJ2 >( d.dynamics.forces[1] ).scale = "j2_scale";
    auto m = lunorbit::dynamics::build( std::move( d ) );
    REQUIRE( m );
    return std::move( *m );
}

Model plain_model()
{
    auto m = lunorbit::dynamics::build( slice_description( "J2ThirdBody" ) );
    REQUIRE( m );
    return std::move( *m );
}

double max_relative( const Eigen::MatrixXd& a, const Eigen::MatrixXd& b )
{
    return ( a - b ).cwiseAbs().maxCoeff() / b.cwiseAbs().maxCoeff();
}

bool identical( const Vec6d& a, const Vec6d& b )
{
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        if ( std::bit_cast< std::uint64_t >( a[i] ) != std::bit_cast< std::uint64_t >( b[i] ) )
        {
            return false;
        }
    }
    return true;
}

} // namespace

TEST_CASE( "Model boundary: Phi, Psi and the chained columns (spec 0007 test 14)", "[model][boundary]" )
{
    const auto& data = slice_data();
    const Model model = scaled_model();
    const Model plain = plain_model();
    const Vec6d x0 = vec6( data.reference["scenarios"][0]["x0_km_kms"] );
    const Tdb t1 = data.t0 + Duration::from_days( 1 );

    lunorbit::ad::Variables vars;
    const auto x0v = vars.add( "x0", x0 );
    vars.add( "earth_gm_scale", 1.0 );
    vars.add( "j2_scale", 1.0 );
    const auto p = lunorbit::dynamics::parameter_values( model, vars );
    REQUIRE( p );
    const auto arc = lunorbit::dynamics::propagate_boundary( model, data.t0, x0v, *p, t1, options );
    REQUIRE( arc );
    CHECK( arc->local_columns() == 8 );
    const auto local = arc->local( t1 );
    REQUIRE( local );

    // Values: bitwise the double propagation.
    const auto nominal = lunorbit::dynamics::propagate( model.dynamics(), settings, data.t0, x0, t1 );
    REQUIRE( nominal );
    CHECK( identical( local->x, nominal->end.x ) );
    CHECK( arc->accepted() == nominal->end.accepted );

    // Phi: the model without parameters (the parameter columns do not change the state columns).
    const std::vector< Global > none;
    const auto plain_arc = lunorbit::dynamics::propagate_boundary( plain, data.t0, x0v, none, t1, options );
    REQUIRE( plain_arc );
    const auto plain_local = plain_arc->local( t1 );
    REQUIRE( plain_local );
    CHECK( local->phi == plain_local->phi );

    // Psi: the augmented state ( x, p ) of spec 0004 test 10, tolerances scaled by sqrt( 6 / 8 ) for the same
    // steps (spec 0007 test 3).
    const ParametrizedSlice augmented{ .slice = data.dynamics( "J2ThirdBody" ) };
    const double scale = std::sqrt( 6.0 / 8.0 );
    const Dop853Settings settings8{ .rtol = settings.rtol * scale, .atol = settings.atol * scale };
    Vec< D2, 8 > x8;
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        x8[i] = D2{ x0[i] };
    }
    x8[6] = D2::variable( 1.0, 0 );
    x8[7] = D2::variable( 1.0, 1 );
    const auto reference = lunorbit::dynamics::propagate( augmented, settings8, data.t0, x8, t1 );
    REQUIRE( reference );
    CHECK( reference->end.accepted == arc->accepted() );
    const Mat< double, 6, 2 > psi_reference = lunorbit::math::jacobian( reference->end.x ).topRows< 6 >();
    CHECK( max_relative( local->psi, psi_reference ) <= 1e-12 );

    // Chained global columns, eq. (6): the blocks are Phi and Psi (identity inputs), and they equal a
    // co-propagation of all global columns.
    const auto x1 = arc->state( t1 );
    REQUIRE( x1 );
    CHECK( vars.at( *x1, "x0" ).value() == local->phi );
    CHECK( vars.at( *x1, { "earth_gm_scale", "j2_scale" } ).value() == local->psi );
    const auto co = lunorbit::dynamics::propagate(
        model.dynamics( std::span< const Global >{ *p } ).value(), settings, data.t0, x0v, t1 );
    REQUIRE( co );
    const Eigen::MatrixXd co_blocks = vars.at( co->end.x, { "x0", "earth_gm_scale", "j2_scale" } ).value();
    CHECK( max_relative( vars.at( *x1, { "x0", "earth_gm_scale", "j2_scale" } ).value(), co_blocks ) <= 1e-12 );

    // Global columns that are combinations: x0 depending on an element vector e (x0 = A e), chained exactly.
    lunorbit::ad::Variables outer;
    const auto e = outer.add( "e", Vec< double, 2 >{ 1.0, 2.0 } );
    Vec< Global, 6 > x0e;
    for ( int i = 0; i < 6; ++i )
    {
        x0e[i] = Global{ x0[i] } + ( 0.5 * static_cast< double >( i ) ) * ( e[0] - 1.0 ) + ( e[1] - 2.0 );
    }
    const auto arc_e = lunorbit::dynamics::propagate_boundary(
        model, data.t0, x0e, std::vector< Global >{ Global{ 1.0 }, Global{ 1.0 } }, t1, options );
    REQUIRE( arc_e );
    Eigen::Matrix< double, 6, 2 > a;
    for ( int i = 0; i < 6; ++i )
    {
        a( i, 0 ) = 0.5 * static_cast< double >( i );
        a( i, 1 ) = 1.0;
    }
    CHECK( max_relative( outer.at( arc_e->state( t1 ).value(), "e" ).value(), local->phi * a ) <= 1e-15 );
}

TEST_CASE( "Model boundary: epoch partials with parameter columns (spec 0007 test 14)", "[model][boundary]" )
{
    const auto& data = slice_data();
    const Model model = scaled_model();
    const Model plain = plain_model();
    const Vec6d x0 = vec6( data.reference["scenarios"][0]["x0_km_kms"] );
    const Tdb t1 = data.t0 + Duration::from_days( 1 );

    lunorbit::ad::Variables vars;
    const auto x0v = vars.add( "x0", x0 );
    const auto t0v = vars.add( "t0", 0.0 );
    vars.add( "j2_scale", 1.0 );
    const auto p = lunorbit::dynamics::parameter_values( model, vars ).value();
    const auto arc = lunorbit::dynamics::propagate_boundary( model, data.t0, t0v, x0v, p, t1, options );
    REQUIRE( arc );
    CHECK( arc->local_columns() == 9 );
    const auto local = arc->local( t1 ).value();

    // chi and Phi equal those of the model without parameters, through this boundary and through the
    // spec 0004 boundary on SliceDynamics (bitwise the same right-hand sides).
    const auto plain_arc =
        lunorbit::dynamics::propagate_boundary( plain, data.t0, t0v, x0v, std::vector< Global >{}, t1, options );
    REQUIRE( plain_arc );
    const auto plain_local = plain_arc->local( t1 ).value();
    CHECK( local.chi == plain_local.chi );
    CHECK( local.phi == plain_local.phi );
    const auto slice = data.dynamics( "J2ThirdBody" );
    const auto spec4 = lunorbit::dynamics::propagate_boundary( slice, settings, data.t0, t0v, x0v, t1 );
    REQUIRE( spec4 );
    const auto x1_spec4 = spec4->state( slice, t1 );
    REQUIRE( x1_spec4 );
    CHECK( vars.at( *x1_spec4, "t0" ).value() == local.chi );

    // The global columns: x0, t0, then the one parameter given by name (earth_gm_scale stays a constant).
    const auto x1 = arc->state( t1 ).value();
    CHECK( vars.at( x1, "t0" ).value() == local.chi );
    CHECK( vars.at( x1, "j2_scale" ).value() == local.psi.col( 1 ) );
    CHECK( x1[0].columns() == vars.columns() );
}

TEST_CASE( "Model boundary: named parameter values (spec 0007 test 15)", "[model][boundary]" )
{
    const Model model = scaled_model();
    using Values = std::vector< double >;
    CHECK( model.parameter_values< double >( { { "j2_scale", 2.0 } } ).value() == Values{ 1.0, 2.0 } );
    CHECK( model.parameter_values< double >( {} ).value() == Values{ 1.0, 1.0 } );
    CHECK( model.parameter_values< double >( { { "nope", 2.0 } } ).error().message == "unknown parameter 'nope'" );
    CHECK(
        model.parameter_values< double >( { { "j2_scale", 2.0 }, { "j2_scale", 3.0 } } ).error().message ==
        "parameter 'j2_scale' given twice" );

    lunorbit::ad::Variables vars;
    vars.add( "earth_gm_scale", Vec< double, 2 >{ 1.0, 1.0 } );
    CHECK(
        lunorbit::dynamics::parameter_values( model, vars ).error().message ==
        "variable 'earth_gm_scale' has 2 columns, not 1" );

    // Parameters not named are constants at their nominal values.
    lunorbit::ad::Variables only_x0;
    only_x0.add( "x0", Vec6d::Zero().eval() );
    const auto p = lunorbit::dynamics::parameter_values( model, only_x0 ).value();
    REQUIRE( p.size() == 2 );
    CHECK( p[0].v == 1.0 );
    CHECK( p[0].columns() == 0 );

    // Wrong counts.
    const auto& data = slice_data();
    const Vec< Global, 6 > x0;
    CHECK(
        lunorbit::dynamics::propagate_boundary( model, data.t0, x0, std::vector< Global >{ Global{ 1.0 } }, data.t0 )
            .error()
            .message == "1 parameter values for 2 parameters" );
}

TEST_CASE(
    "Model boundary: Stormer-Cowell arcs with parameter and epoch columns (spec 0013 increment 2b)",
    "[model][boundary][stormer_cowell]" )
{
    const auto& data = slice_data();
    const Model model = scaled_model();
    const Vec6d x0 = vec6( data.reference["scenarios"][0]["x0_km_kms"] );
    const Tdb t1 = data.t0 + Duration::from_seconds( 86'407 ); // not on the grid: an end piece
    const lunorbit::dynamics::StormerCowellSettings sc{ .step = 60.0, .order = 10 };

    lunorbit::ad::Variables vars;
    const auto x0v = vars.add( "x0", x0 );
    const auto t0v = vars.add( "t0", 0.0 );
    vars.add( "earth_gm_scale", 1.0 );
    vars.add( "j2_scale", 1.0 );
    const auto p = lunorbit::dynamics::parameter_values( model, vars ).value();
    const auto arc = lunorbit::dynamics::propagate_boundary( model, data.t0, t0v, x0v, p, t1, sc );
    REQUIRE( arc );
    CHECK( arc->stormer_cowell() );
    CHECK( arc->local_columns() == 9 );
    const auto reference = lunorbit::dynamics::propagate_boundary( model, data.t0, t0v, x0v, p, t1, options );
    REQUIRE( reference );
    CHECK( !reference->stormer_cowell() );

    // Values: bitwise the plain Stormer-Cowell run on the model's double dynamics (rule 1, and the epoch offset's
    // value is 0).
    const auto plain = lunorbit::dynamics::propagate_stormer_cowell( model.dynamics(), sc, data.t0, x0, t1 );
    REQUIRE( plain );
    const auto at_end = arc->local( t1 ).value();
    CHECK( identical( at_end.x, plain->x_end ) );
    CHECK( arc->accepted() == plain->total_steps() );
    CHECK( arc->evaluations() == plain->evaluations );
    CHECK( arc->evaluations() < reference->evaluations() / 3 );

    // x, Phi, Psi and chi against DOP853 at 1e-13, at the end and at an epoch between grid epochs.
    for ( const Tdb& t : { data.t0 + Duration::from_seconds( 21'630 ), t1 } )
    {
        const auto a = arc->local( t ).value();
        const auto b = reference->local( t ).value();
        INFO(
            "position " << ( a.x - b.x ).head< 3 >().norm() << " km, Phi " << max_relative( a.phi, b.phi ) << ", Psi "
                        << max_relative( a.psi, b.psi ) << ", chi " << max_relative( a.chi, b.chi ) );
        CHECK( ( a.x - b.x ).head< 3 >().norm() < 1e-7 );
        CHECK( max_relative( a.phi, b.phi ) < 1e-9 );
        CHECK( max_relative( a.psi, b.psi ) < 1e-9 );
        CHECK( max_relative( a.chi, b.chi ) < 1e-9 );
    }

    // The global columns, eq. (6).
    const auto x1 = arc->state( t1 ).value();
    CHECK( vars.at( x1, "x0" ).value() == at_end.phi );
    CHECK( vars.at( x1, "t0" ).value() == at_end.chi );
    CHECK( vars.at( x1, { "earth_gm_scale", "j2_scale" } ).value() == at_end.psi );

    // Without epoch partials: the same Phi and Psi.
    const auto arc8 = lunorbit::dynamics::propagate_boundary( model, data.t0, x0v, p, t1, sc );
    REQUIRE( arc8 );
    CHECK( arc8->local_columns() == 8 );
    const auto local8 = arc8->local( t1 ).value();
    CHECK( identical( local8.x, at_end.x ) );
    CHECK( max_relative( local8.phi, at_end.phi ) <= 1e-12 );

    // Step 0: the step rule (spec 0013, "The step rule"), here J2 and point masses: h n_p = 0.055 at most, a divisor
    // of 3600 s. The arc stays within 1 cm of DOP853.
    const double rule = lunorbit::dynamics::stormer_cowell_step( model, x0, 10 ).value();
    const double n_p = std::sqrt( data.earth.mu / std::pow( x0.head< 3 >().norm(), 3 ) ); // near-circular
    INFO( "rule step " << rule << " s, h n " << rule * n_p );
    CHECK( 3600.0 / rule == std::round( 3600.0 / rule ) );
    CHECK( rule * n_p <= 0.056 );
    CHECK( rule * n_p > 0.03 );
    const auto ruled = lunorbit::dynamics::propagate_boundary(
        model, data.t0, x0v, p, t1, lunorbit::dynamics::StormerCowellSettings{} );
    REQUIRE( ruled );
    const auto by_hand = lunorbit::dynamics::propagate_stormer_cowell(
        model.dynamics(), lunorbit::dynamics::StormerCowellSettings{ .step = rule }, data.t0, x0, t1 );
    REQUIRE( by_hand );
    CHECK( ruled->accepted() == by_hand->total_steps() );
    CHECK( ( ruled->local( t1 ).value().x - reference->local( t1 ).value().x ).head< 3 >().norm() < 1e-5 );

    // Settings errors come back as errors.
    const auto bad = lunorbit::dynamics::propagate_boundary(
        model, data.t0, x0v, p, t1, lunorbit::dynamics::StormerCowellSettings{ .step = -1.0 } );
    REQUIRE( !bad );
    CHECK( bad.error().component == "dynamics.stormer_cowell" );
    const auto no_rule = lunorbit::dynamics::propagate_boundary(
        model, data.t0, x0v, p, t1, lunorbit::dynamics::StormerCowellSettings{ .order = 6 } );
    REQUIRE( !no_rule );
    CHECK( no_rule.error().message == "the step rule is for orders 8, 10 and 12, not 6" );
}

} // namespace lunorbit_unity_id
