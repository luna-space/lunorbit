// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The plan's files (spec 0021 increment 3, test 10): the description round trip and the committed schemas; a plan
// from an OD run's products (the guide's example), its document, its OEM; failures by stage with the error document.
#include <cmath>
#include <filesystem>
#include <format>
#include <fstream>
#include <iterator>
#include <numbers>
#include <random>
#include <string>
#include <string_view>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "lunorbit/estimation/host/plan_config.hpp"
#include "lunorbit/estimation/host/plan_run.hpp"
#include "lunorbit/estimation/host/run.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

namespace lunorbit_unity_id
{

using namespace lunorbit::estimation;
using Catch::Matchers::ContainsSubstring;

namespace
{

Gps gps( std::string_view text )
{
    return lunorbit::time_frames::parse_epoch< lunorbit::time_frames::TimeScale::GPS >( text ).value();
}

std::string text_of( const std::filesystem::path& path )
{
    std::ifstream in{ path, std::ios::binary };
    return { std::istreambuf_iterator< char >{ in }, std::istreambuf_iterator< char >{} };
}

std::filesystem::path fresh_directory( std::string_view name )
{
    const auto dir =
        std::filesystem::temp_directory_path() / std::format( "lunorbit_plan_{}_{}", name, std::random_device{}() );
    std::filesystem::remove_all( dir );
    std::filesystem::create_directories( dir );
    return dir;
}

// The guide's OD run into `directory`; its result document.
std::filesystem::path od_result( const std::filesystem::path& directory )
{
    const std::filesystem::path examples{ LUNORBIT_EXAMPLES_DIR };
    auto d = read_run( text_of( examples / "leo_od.yaml" ), "leo_od.yaml" ).value();
    d.model = examples / d.model;
    for ( auto& f : d.fixes.files )
    {
        f = examples / f;
    }
    d.products.directory = directory / "od";
    const auto r = run( d );
    INFO( ( r ? std::string{} : std::format( "{}", r.error() ) ) );
    REQUIRE( r );
    return r->document.products.result;
}

PlanDescription plan_of( const std::filesystem::path& result, const std::filesystem::path& directory )
{
    PlanDescription p;
    p.name = "upkeep";
    p.model = std::filesystem::path{ LUNORBIT_EXAMPLES_DIR } / "leo_empirical.yaml";
    p.start = PlanStartDescription{ .previous = result, .parameters = { "Cd" } };
    p.window = { .start = gps( "2026-01-01T12:10:00 GPS" ), .end = gps( "2026-01-01T18:00:00 GPS" ) };
    p.targets.semi_major_axis = SemiMajorAxisTarget{ .delta = 0.05 };
    p.prediction = PlanPredictionDescription{
        .duration = 6.0 * 3600.0,
        .consider = { { .name = "Cd", .sigma = 0.3 } },
        .burn_sigma = RtnVelocityDescription{ .radial = 0.0, .along_track = 1e-6, .cross_track = 0.0 },
    };
    p.products = PlanProductsDescription{
        .directory = directory / "plan",
        .oem = OemDescription{ .file = "plan.oem", .object_name = "EXAMPLE", .originator = "LUNORBIT" },
    };
    return p;
}

} // namespace

TEST_CASE( "Plan files: the description round trips; the committed schemas (spec 0021 test 10)", "[estimation][plan]" )
{
    PlanDescription d = plan_of( "a/result.json", "out" );
    d.strategy = "along_track_pair";
    d.elements = "analytical";
    d.place = PlanPlaceDescription{ .argument_of_latitude = 1.25 };
    d.targets.eccentricity_vector = EccentricityVectorTarget{ .ex = 0.0, .delta_ey = 2e-4, .tolerance = 1e-6 };
    d.targets.node = EpochAngleTarget{ .epoch = gps( "2026-01-02T00:00:00 GPS" ), .delta = 1e-4 };
    d.targets.phase = EpochAngleTarget{ .epoch = gps( "2026-01-02T00:00:00 GPS" ), .value = 1.0, .absolute = true };
    d.targets.ground_track = GroundTrackTarget{ .revolution = 3, .delta = -2e-4 };
    d.targets.inclination = AngleTarget{ .delta = 1e-5 };
    const std::string text = write_plan( d );
    const auto back = read_plan( text, "plan.yaml" );
    INFO( text );
    REQUIRE( back );
    CHECK( write_plan( *back ) == text );
    REQUIRE( back->targets.eccentricity_vector.has_value() );
    CHECK( back->targets.eccentricity_vector.value_or( EccentricityVectorTarget{} ).delta_ey == 2e-4 );
    INFO(
        "regenerate: build/gcc/src/lunorbit-estimation/tests/lunorbit_print_run_schema plan > "
        "schema/plan.schema.json" );
    CHECK( plan_schema() == text_of( LUNORBIT_PLAN_SCHEMA_PATH ) );
    CHECK( plan_result_schema() == text_of( LUNORBIT_PLAN_RESULT_SCHEMA_PATH ) );
}

TEST_CASE( "Plan: from an OD run's products, one burn for +50 m of mean a (spec 0021 test 10)", "[estimation][plan]" )
{
    const auto dir = fresh_directory( "run" );
    const auto result = od_result( dir );
    const std::filesystem::path file = dir / "plan.yaml";
    {
        std::ofstream out{ file };
        out << write_plan( plan_of( result, dir ) );
    }
    const auto planned = plan_file_reporting( file );
    INFO( ( planned ? std::string{} : planned.error().error.message ) );
    REQUIRE( planned );
    const PlanDocument& doc = planned->document;
    REQUIRE( doc.burns.size() == 1 );
    CHECK( gps( "2026-01-01T12:10:00 GPS" ) < doc.burns[0].epoch );
    CHECK( doc.burns[0].epoch < gps( "2026-01-01T18:00:00 GPS" ) );
    CHECK( doc.burns[0].along_track > 0.0 );
    REQUIRE( doc.targets.size() == 1 );
    const PlanTargetRecord& a = doc.targets[0];
    CHECK( a.name == "a" );
    CHECK( std::fabs( a.wanted - a.before - 0.05 ) < 1e-9 );
    CHECK( a.met );
    CHECK( a.sigma > 0.0 );
    CHECK( a.sigma_start > 0.0 );
    CHECK( a.sigma_consider > 0.0 );
    CHECK( a.sigma_burns > 0.0 );
    CHECK( doc.start.previous );
    CHECK( doc.start.covariance );
    CHECK( doc.solver.method == "newton" );
    CHECK( doc.inputs.size() >= 4 ); // the plan, the previous result and OEM, the model and its data
    // The document reads back; the OEM has a segment before and one after the burn.
    const auto back = read_plan_result( text_of( doc.products.plan ) );
    REQUIRE( back );
    CHECK( back->burns[0].along_track == doc.burns[0].along_track );
    const auto oem = lunorbit::time_frames::read_oem( doc.products.oem ).value();
    CHECK( oem.segments.size() == 2 );
    CHECK_FALSE( std::filesystem::exists( dir / "plan" / "error.json" ) );
}

TEST_CASE( "Plan: a failure names its stage and leaves the error document (spec 0021 test 10)", "[estimation][plan]" )
{
    const auto dir = fresh_directory( "failures" );
    PlanDescription d = plan_of( dir / "missing.json", dir );
    d.strategy = "spiral";
    const auto write = [&]( const PlanDescription& p )
    {
        std::ofstream out{ dir / "plan.yaml" };
        out << write_plan( p );
    };
    write( d );
    auto planned = plan_file_reporting( dir / "plan.yaml" );
    REQUIRE_FALSE( planned );
    CHECK( planned.error().stage == PlanStage::Description );
    CHECK( planned.error().error.path == "strategy" );
    const auto error = read_error( text_of( dir / "plan" / "error.json" ) );
    REQUIRE( error );
    CHECK( error->stage == "description" );
    // The start: a result document that does not exist.
    d.strategy = "along_track";
    write( d );
    planned = plan_file_reporting( dir / "plan.yaml" );
    REQUIRE_FALSE( planned );
    CHECK( planned.error().stage == PlanStage::Start );
    CHECK_THAT( planned.error().error.path, ContainsSubstring( "start.previous" ) );
}

TEST_CASE( "Plan: a cross-track burn for the inclination, from a file (spec 0021 revision 5)", "[estimation][plan]" )
{
    const auto dir = fresh_directory( "cross" );
    const auto result = od_result( dir );
    PlanDescription d = plan_of( result, dir );
    d.strategy = "cross_track";
    d.targets = PlanTargetsDescription{ .inclination = AngleTarget{ .delta = 1e-5, .tolerance = 1e-8 } };
    {
        std::ofstream out{ dir / "plan.yaml" };
        out << write_plan( d );
    }
    const auto planned = plan_file_reporting( dir / "plan.yaml" );
    INFO( ( planned ? std::string{} : planned.error().error.message ) );
    REQUIRE( planned );
    const PlanDocument& doc = planned->document;
    REQUIRE( doc.burns.size() == 1 );
    CHECK( doc.burns[0].along_track == 0.0 );
    CHECK( doc.burns[0].cross_track != 0.0 );
    CHECK( std::fabs( doc.burns[0].argument_of_latitude ) < 1e-9 ); // at the ascending node
    REQUIRE( doc.targets.size() == 1 );
    CHECK( doc.targets[0].name == "i" );
    CHECK( doc.targets[0].met );
}

TEST_CASE( "Plan files: listed burns, optimised (spec 0021 test 17)", "[estimation][plan][optimise]" )
{
    // The description with the strategy burns and the optimisation round-trips.
    PlanDescription d = plan_of( "a/result.json", "out" );
    d.strategy = "burns";
    d.burns = { { .place = "ascending_node" },
                { .place = "argument_of_latitude", .argument_of_latitude = 1.0, .direction = "cross_track" },
                { .place = "half_revolution_later", .direction = "along_track" } };
    d.burns[1].free_latitude = true;
    d.optimise = true;
    d.max_delta_v = 2e-3;
    const std::string text = write_plan( d );
    INFO( text );
    CHECK( text.contains( "burns:\n  - place: ascending_node\n  - place: argument_of_latitude\n" ) ); // block style
    CHECK( text.contains(
        "  - place: argument_of_latitude\n    argument_of_latitude: 1 rad\n    free_latitude: true\n"
        "    direction: cross_track\n" ) );
    CHECK( text.contains( "optimise: true\nmax_delta_v: 0.002 km/s\n" ) );
    const auto back = read_plan( text, "plan.yaml" );
    REQUIRE( back );
    CHECK( write_plan( *back ) == text );

    // From the guide's OD: the inclination offered a burn at the node and one 60 degrees on, both of free direction;
    // the optimum leaves the second at nothing.
    const auto dir = fresh_directory( "optimised" );
    PlanDescription p = plan_of( od_result( dir ), dir );
    p.strategy = "burns";
    p.burns = { { .place = "ascending_node" },
                { .place = "argument_of_latitude", .argument_of_latitude = std::numbers::pi / 3.0 } };
    p.optimise = true;
    p.targets = PlanTargetsDescription{ .inclination = AngleTarget{ .delta = 1e-5, .tolerance = 1e-8 } };
    {
        std::ofstream out{ dir / "plan.yaml" };
        out << write_plan( p );
    }
    const auto planned = plan_file_reporting( dir / "plan.yaml" );
    INFO( ( planned ? std::string{} : planned.error().error.message ) );
    REQUIRE( planned );
    const PlanDocument& doc = planned->document;
    REQUIRE( doc.optimisation );
    const PlanOptimisationRecord& o = doc.optimisation.value_or( PlanOptimisationRecord{} );
    UNSCOPED_INFO(
        "optimised: " << o.total_delta_v * 1e5 << " cm/s against " << o.least_norm * 1e5 << ", " << o.iterations
                      << " iterations" );
    CHECK( o.solver == "sqp" );
    CHECK( o.converged );
    CHECK( o.met );
    CHECK( o.total_delta_v < 0.85 * o.least_norm );
    REQUIRE( doc.burns.size() == 2 );
    CHECK( std::hypot( doc.burns[1].radial, doc.burns[1].along_track, doc.burns[1].cross_track ) < 1e-9 );
    CHECK( doc.targets[0].met );
    const auto read_back = read_plan_result( text_of( doc.products.plan ) );
    REQUIRE( read_back );
    CHECK( read_back->optimisation.has_value() );

    // Errors name their field.
    const auto refused = [&]( const PlanDescription& changed )
    {
        std::ofstream out{ dir / "bad.yaml" };
        out << write_plan( changed );
        out.close();
        const auto r = plan_file_reporting( dir / "bad.yaml" );
        return r ? std::string{} : r.error().error.path;
    };
    PlanDescription bad = p;
    bad.burns.clear();
    CHECK( refused( bad ) == "burns" );
    bad = p;
    bad.burns[1].direction = "sideways";
    CHECK( refused( bad ) == "burns[1].direction" );
    bad = p;
    bad.burns[0].place = "half_revolution_later";
    CHECK( refused( bad ) == "burns[0].place" );
    bad = p;
    bad.burns[0].free_latitude = true;
    CHECK( refused( bad ) == "burns[0].free_latitude" );
    bad = p;
    bad.optimise = false;
    bad.max_delta_v = 1e-3;
    CHECK( refused( bad ) == "max_delta_v" );
#ifndef LUNORBIT_WITH_IPOPT
    bad = p;
    bad.solver = "ipopt";
    CHECK( refused( bad ) == "solver" );
#endif
    bad = p;
    bad.strategy = "along_track";
    CHECK( refused( bad ) == "burns" );
}

TEST_CASE( "Plan files: finite burns (spec 0027 test 17)", "[estimation][plan][optimise][finite]" )
{
    // The guide's model with a spacecraft of 100 kg and its thruster "main" (1 N, Isp 220 s), the data's paths made
    // absolute so that the file can live in the test's directory.
    const std::filesystem::path examples{ LUNORBIT_EXAMPLES_DIR };
    const auto dir = fresh_directory( "finite" );
    auto m = lunorbit::dynamics::read_model( text_of( examples / "leo_empirical.yaml" ) ).value();
    auto orientation = m.earth_orientation.value_or( lunorbit::dynamics::EarthOrientationDescription{} );
    for ( auto& table : orientation.precession_nutation )
    {
        table = examples / table;
    }
    orientation.eop = examples / orientation.eop;
    m.earth_orientation = orientation;
    std::get< lunorbit::dynamics::Drag >( m.dynamics.forces[2] ).mass = 0.0; // the spacecraft's
    m.spacecraft = lunorbit::dynamics::SpacecraftDescription{
        .mass = 100.0, .thrusters = { { .name = "main", .thrust = 1e-3, .specific_impulse = 220.0 } }
    };
    {
        std::ofstream out{ dir / "model.yaml" };
        out << lunorbit::dynamics::write_model( m );
    }

    // One along-track burn for +1 km of mean a, finite.
    PlanDescription p = plan_of( od_result( dir ), dir );
    p.model = dir / "model.yaml";
    p.optimise = true;
    p.finite = PlanFiniteDescription{ .thruster = "main" };
    p.targets.semi_major_axis = SemiMajorAxisTarget{ .delta = 1.0 };
    PlanPredictionDescription prediction = p.prediction.value_or( PlanPredictionDescription{} );
    prediction.burn_sigma.reset();
    prediction.thrust_sigma = ThrustVectorDescription{ .along_track = 1e-5 };
    p.prediction = prediction;
    const std::string text = write_plan( p );
    INFO( text );
    CHECK( text.contains( "finite:\n  thruster: main\n" ) );
    CHECK( write_plan( read_plan( text, "plan.yaml" ).value() ) == text );
    {
        std::ofstream out{ dir / "plan.yaml" };
        out << text;
    }
    const auto planned = plan_file_reporting( dir / "plan.yaml" );
    INFO( ( planned ? std::string{} : std::format( "{}", planned.error().error ) ) );
    REQUIRE( planned );
    const PlanDocument& doc = planned->document;
    REQUIRE( doc.burns.size() == 1 );
    const BurnRecord& b = doc.burns[0];
    REQUIRE( b.start );
    REQUIRE( b.end );
    const double duration = b.duration.value_or( 0.0 );
    const double c = standard_gravity * 220.0;
    UNSCOPED_INFO(
        "17: " << duration << " s, dv " << std::hypot( b.radial, b.along_track, b.cross_track ) * 1e5 << " cm/s, "
               << b.propellant.value_or( 0.0 ) << " kg" );
    CHECK( duration > 30.0 );
    CHECK( std::abs( b.propellant.value_or( 0.0 ) - 1e-3 * duration / c ) < 1e-9 );
    CHECK( std::abs( b.mass_before.value_or( 0.0 ) - 100.0 ) < 1e-12 );
    CHECK( b.thrust.value_or( std::vector< double >{} ).size() == 3 );
    CHECK( doc.targets[0].met );
    REQUIRE( doc.optimisation );
    const PlanOptimisationRecord& o = doc.optimisation.value_or( PlanOptimisationRecord{} );
    CHECK( o.converged );
    CHECK( o.total_delta_v >= o.impulsive.value_or( 1.0 ) * ( 1.0 - 1e-12 ) ); // here met at the first guess
    CHECK( std::abs( o.propellant.value_or( 0.0 ) - b.propellant.value_or( 0.0 ) ) < 1e-12 );
    CHECK( doc.targets[0].sigma_burns > 0.0 ); // the thrust's execution sigma
    // The ephemeris breaks at the burn's start and end.
    const auto oem = lunorbit::time_frames::read_oem( doc.products.oem ).value();
    CHECK( oem.segments.size() >= 2 );
    const auto read_back = read_plan_result( text_of( doc.products.plan ) );
    REQUIRE( read_back );
    CHECK( read_back->burns[0].duration.has_value() );

    // Errors name their field.
    const auto refused = [&]( const PlanDescription& changed )
    {
        std::ofstream out{ dir / "bad.yaml" };
        out << write_plan( changed );
        out.close();
        const auto r = plan_file_reporting( dir / "bad.yaml" );
        return r ? std::string{} : r.error().error.path;
    };
    PlanDescription bad = p;
    bad.optimise = false;
    CHECK( refused( bad ) == "finite" );
    bad = p;
    bad.finite = PlanFiniteDescription{ .thruster = "spare" };
    CHECK( refused( bad ) == "finite.thruster" );
    bad = p;
    bad.model = examples / "leo_empirical.yaml"; // no spacecraft block
    CHECK( refused( bad ) == "finite.thruster" );
    bad = p;
    bad.finite = PlanFiniteDescription{ .thruster = "main", .thrust = -1e-3 };
    CHECK( refused( bad ) == "finite" );
    bad = p;
    PlanPredictionDescription both = prediction;
    both.burn_sigma = RtnVelocityDescription{ .along_track = 1e-6 };
    bad.prediction = both;
    CHECK( refused( bad ) == "prediction.burn_sigma" );
    bad = p;
    bad.finite.reset();
    CHECK( refused( bad ) == "prediction.thrust_sigma" );
}

} // namespace lunorbit_unity_id
