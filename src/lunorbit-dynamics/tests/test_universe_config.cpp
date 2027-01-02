// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Universe documents (lunorbit/dynamics/host/universe_config.hpp; spec 0032 increment 2.3).
#include <filesystem>
#include <format>
#include <fstream>
#include <iterator>
#include <optional>
#include <string>
#include <string_view>
#include <variant>

#include <catch2/catch_test_macros.hpp>
#include <unistd.h>

#include "lunorbit/config.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_config.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/dynamics/model.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/units.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/config.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace cfg = lunorbit::config;
namespace dyn = lunorbit::dynamics;

// The examples' universe (`reports/scenario-examples/earth.yaml`), its paths shortened.
constexpr std::string_view earth = R"(schema_version: 1
kind: universe
name: earth
constants:
  - gm_de440.tpc
  - pck00011.tpc
ephemerides:
  - de440s.bsp
bodies:
  - name: Earth
    j2: 1.0826359e-3
  - Moon
  - Sun
spacecraft:
  - name: sat
    thrusters:
      - name: hall
        thrust: 46 mN
        specific_impulse: = 1300 s in (1200 s, 1400 s)
dynamics:
  - name: full
    center: Earth
    forces:
      - type: spherical_harmonics
        body: Earth
        field: EIGEN-5C.gfc
        degree: 20
        order: 20
      - type: third_body
        body: Moon
      - type: third_body
        body: Sun
  - name: j2
    center: Earth
    forces:
      - type: point_mass
        body: Earth
      - type: zonal_j2
        body: Earth
)";

// The universe with `from` (its first occurrence) replaced by `to`.
[[nodiscard]] std::string with( std::string_view from, std::string_view to )
{
    std::string s{ earth };
    const std::size_t at = s.find( from );
    REQUIRE( at != std::string::npos );
    return s.replace( at, from.size(), to );
}

[[nodiscard]] std::string errors_of( std::string_view yaml )
{
    const auto u = dyn::read_universe( yaml, "earth.yaml" );
    return u ? std::string{ "(read)" } : cfg::errors_text( u.error() );
}

[[nodiscard]] std::string text_of( const std::filesystem::path& path )
{
    std::ifstream in( path, std::ios::binary );
    return { std::istreambuf_iterator< char >( in ), std::istreambuf_iterator< char >() };
}

// The kernels of increment 2.4's test and its universe file, in a directory of their own.
class Files
{
public:
    Files()
    {
        std::filesystem::create_directories( dir_ );
        write( "gm.tpc", "\\begindata\nBODY399_GM = ( 398600.435436 )\nBODY301_GM = ( 4902.800066 )\n\\begintext\n" );
        write(
            "radii.tpc",
            "\\begindata\nBODY399_RADII = ( 6378.1366 6378.1366 6356.7519 )\nBODY10_GM = ( 132712440041.93938 )\n"
            "\\begintext\n" );
        write( "other.tpc", "\\begindata\nBODY301_GM = ( 4902.8 )\n\\begintext\n" );
    }

    void write( std::string_view name, std::string_view text ) const
    {
        std::ofstream( dir_ / name, std::ios::binary ) << text;
    }

    // The universe written as `earth.yaml` and loaded; its errors with the directory left out.
    [[nodiscard]] std::expected< dyn::UniverseDescription, std::string > load( std::string_view text ) const
    {
        write( "earth.yaml", text );
        const auto u = dyn::load_universe( dir_ / "earth.yaml" );
        if ( u )
        {
            return *u;
        }
        std::string errors = cfg::errors_text( u.error() );
        const std::string prefix = ( dir_ / "" ).string();
        for ( std::size_t at = errors.find( prefix ); at != std::string::npos; at = errors.find( prefix ) )
        {
            errors.erase( at, prefix.size() );
        }
        return std::unexpected{ errors };
    }

private:
    std::filesystem::path dir_ =
        std::filesystem::temp_directory_path() / std::format( "lunorbit_universe_constants_{}", ::getpid() );
};

constexpr std::string_view constants = R"(schema_version: 1
kind: universe
name: earth
constants:
  - gm.tpc
  - radii.tpc
bodies:
  - name: Earth
    j2: 1.0826359e-3
  - Moon
  - Sun
dynamics:
  - name: j2
    center: Earth
    forces:
      - type: point_mass
        body: Earth
      - type: zonal_j2
        body: Earth
      - type: third_body
        body: Moon
      - type: third_body
        body: Sun
)";

// The constants' universe with `from` replaced by `to`.
[[nodiscard]] std::string constants_with( std::string_view from, std::string_view to )
{
    std::string s{ constants };
    const std::size_t at = s.find( from );
    REQUIRE( at != std::string::npos );
    return s.replace( at, from.size(), to );
}

} // namespace

TEST_CASE( "Universe documents: read, written, read back (spec 0032 increment 2.3)", "[universe][config]" )
{
    const auto u = dyn::read_universe( earth, "earth.yaml" );
    REQUIRE( u );
    CHECK( u->name == "earth" );
    CHECK( u->constants.size() == 2 );
    CHECK( u->ephemerides.size() == 1 );
    REQUIRE( u->bodies.size() == 3 );
    CHECK( u->bodies[0].name == "Earth" );
    CHECK( u->bodies[0].j2 == 1.0826359e-3 );
    CHECK( !u->bodies[0].gm );
    CHECK( u->bodies[1].name == "Moon" );
    CHECK( !u->bodies[1].naif_id );
    REQUIRE( u->spacecraft.size() == 1 );
    REQUIRE( u->spacecraft[0].thrusters.size() == 1 );
    const dyn::UniverseThruster& hall = u->spacecraft[0].thrusters[0];
    CHECK( hall.name == "hall" );
    CHECK( !hall.thrust.free );
    CHECK( hall.thrust.value == cfg::parse_quantity( "46 mN", cfg::units::force ).value() );
    CHECK( hall.specific_impulse.min == 1200.0 );
    REQUIRE( u->dynamics.size() == 2 );
    CHECK( u->dynamics[0].center == cfg::Ref< dyn::UniverseBody >{ .name = "Earth" } );
    CHECK( u->dynamics[0].forces.size() == 3 );
    CHECK( std::holds_alternative< dyn::ZonalJ2 >( u->dynamics[1].forces[1] ) );

    // Written: the kind after the version, a body by its name alone, an adjustable value's sign where it is needed.
    const std::string text = dyn::write_universe( *u );
    CHECK( text.starts_with( "schema_version: 1\nkind: universe\nname: earth\n" ) );
    CHECK( text.find( "\n  - Moon\n" ) != std::string::npos );
    CHECK( text.find( "thrust: 4.6e-05 kN\n" ) != std::string::npos ); // the field's unit (stage 4: as read)
    CHECK( text.find( "specific_impulse: = 1300 s in (1200 s, 1400 s)\n" ) != std::string::npos );
    const auto back = dyn::read_universe( text, "written.yaml" );
    REQUIRE( back );
    CHECK( cfg::same( *back, *u ) );

    // The API: the same types, written as a file would be.
    dyn::UniverseDescription made{ .name = "kepler" };
    made.bodies.push_back( dyn::UniverseBody{ .name = "Earth", .gm = 398'600.4418 } );
    made.dynamics.push_back(
        dyn::UniverseDynamics{
            .name = "two_body", .center = { .name = "Earth" }, .forces = { dyn::PointMass{ .body = "Earth" } } } );
    const std::string kepler = dyn::write_universe( made );
    CHECK( kepler.find( "center: Earth\n" ) != std::string::npos );
    const auto read_back = dyn::read_universe( kepler );
    REQUIRE( read_back );
    CHECK( cfg::same( *read_back, made ) );
}

TEST_CASE( "Universe documents: errors, every one located (spec 0032 increment 2.3)", "[universe][config]" )
{
    CHECK(
        errors_of( with( "kind: universe\n", "" ) ) ==
        "earth.yaml:1:1: config: missing key 'kind' (expected 'kind: universe')" );
    CHECK(
        errors_of( with( "  - Sun\n", "  - Moon\n" ) ) ==
        "earth.yaml:13:5: config: bodies.Moon: duplicate name 'Moon' (the first at line 12)" );
    CHECK(
        errors_of( with( "    center: Earth\n", "    center: Eart\n" ) ) ==
        "earth.yaml:22:13: config: dynamics.full.center: no Body named 'Eart' (defined: Earth, Moon, Sun); did you "
        "mean 'Earth'?" );
    CHECK(
        errors_of( with( "thrust: 46 mN", "thrust: 46 mN in (, )" ) ) ==
        "earth.yaml:18:26: config: spacecraft.sat.thrusters.hall.thrust: no bound given; leave out 'in (, )' (a free "
        "value without bounds is '~ 46 mN')" );
    CHECK(
        errors_of( with( "thrust: 46 mN", "thrust: -46 mN" ) ) ==
        "earth.yaml:18:17: config: spacecraft.sat.thrusters.hall.thrust: -4.6e-05 kN must be greater than 0 kN" );
    CHECK(
        errors_of( with( "  - Sun\n", "  - name: Sun\n    gm: 1 km\n" ) ) ==
        "earth.yaml:14:9: config: bodies.Sun.gm: unit 'km' is a length, expected a gravitational parameter "
        "(km^3/s^2)" );

    // Collected, in the order of the file.
    std::string two = with( "    center: Earth\n", "    center: Eart\n" );
    two.replace( two.find( "thrust: 46 mN" ), 13, "thrust: 46 mN in (, )" );
    CHECK(
        errors_of( two ) ==
        "earth.yaml:18:26: config: spacecraft.sat.thrusters.hall.thrust: no bound given; leave out 'in (, )' (a free "
        "value without bounds is '~ 46 mN')\n"
        "earth.yaml:22:13: config: dynamics.full.center: no Body named 'Eart' (defined: Earth, Moon, Sun); did you "
        "mean 'Earth'?" );
}

TEST_CASE( "Universe documents: the constants from the kernels (spec 0032 increment 2.4)", "[universe][config]" )
{
    const Files files;
    const auto u = files.load( constants );
    REQUIRE( u );
    const dyn::UniverseBody& earth_body = u->bodies[0];
    CHECK( earth_body.naif_id == 399 );
    CHECK( earth_body.gm == 398'600.435436 );
    CHECK( earth_body.radius == 6378.1366 );
    CHECK( earth_body.j2 == 1.0826359e-3 );
    REQUIRE( earth_body.sources );
    CHECK( earth_body.sources.value_or( dyn::ConstantSources{} ).gm == std::filesystem::path{ "gm.tpc" } );
    CHECK( earth_body.sources.value_or( dyn::ConstantSources{} ).radius == std::filesystem::path{ "radii.tpc" } );
    CHECK( u->bodies[1].naif_id == 301 );
    CHECK( u->bodies[1].gm == 4902.800066 );
    CHECK( !u->bodies[1].radius );
    CHECK( u->bodies[2].gm == 132'712'440'041.93938 );
    // The data files' paths absolute against the file's directory, so that its flights build wherever they run.
    REQUIRE( u->constants.size() == 2 );
    CHECK( u->constants[0].is_absolute() );
    CHECK( u->constants[0].filename() == "gm.tpc" );
    CHECK( std::filesystem::exists( u->constants[0] ) );

    // A value on the body replaces the kernels'.
    const auto given = files.load(
        constants_with( "    j2: 1.0826359e-3\n", "    j2: 1.0826359e-3\n    gm: 398600.4418 km^3/s^2\n" ) );
    REQUIRE( given );
    CHECK( given->bodies[0].gm == 398'600.4418 );
    CHECK( given->bodies[0].sources.value_or( dyn::ConstantSources{} ).gm == std::nullopt );
    CHECK( given->bodies[0].sources.value_or( dyn::ConstantSources{} ).radius == std::filesystem::path{ "radii.tpc" } );

    // The resolved universe: every constant on its body, its sources beside it; an input again.
    const std::string resolved = dyn::write_universe( *u );
    CHECK( resolved.find( "    naif_id: 399\n    gm: 398600.435436 km^3/s^2\n" ) != std::string::npos );
    CHECK(
        resolved.find( "    sources:\n      gm: gm.tpc\n      radius: radii.tpc\n      shape: radii.tpc\n" ) !=
        std::string::npos );
    const auto again = files.load( resolved );
    REQUIRE( again );
    CHECK( again->bodies[0].gm == earth_body.gm );
    CHECK( again->bodies[0].radius == earth_body.radius );
    CHECK( !again->bodies[0].sources ); // every constant is the body's now

    // Errors, each located.
    CHECK(
        files.load( constants_with( "  - radii.tpc\n", "  - radii.tpc\n  - other.tpc\n" ) ).error() ==
        "earth.yaml:11:5: dynamics.universe: bodies.Moon: BODY301_GM is 4902.800066 in gm.tpc and 4902.8 in "
        "other.tpc" );
    CHECK(
        files.load( constants_with( "  - radii.tpc\n", "" ) ).error() ==
        "earth.yaml:17:9: dynamics.universe: dynamics.j2.forces[1]: the zonal_j2 term needs the centre Earth's radius: "
        "give radius on the body or add a kernel that has BODY399_RADII\n"
        "earth.yaml:21:9: dynamics.universe: dynamics.j2.forces[3]: the third_body term names Sun, which needs its gm: "
        "give gm on the body or add a kernel that has BODY10_GM" );
    CHECK(
        files.load( constants_with( "  - Sun\n", "  - Sun\n  - Ceres\n" ) ).error() ==
        "earth.yaml:12:5: dynamics.universe: bodies.Ceres: no NAIF id for 'Ceres': give its naif_id" );
    CHECK( files.load( constants_with( "  - Sun\n", "  - Sun\n  - name: Ceres\n    naif_id: 2000001\n" ) ) );
    // The oblateness counted twice (spec 0042 section 4.13 (2)).
    CHECK(
        files
            .load( constants_with(
                "      - type: third_body\n        body: Moon\n",
                "      - type: spherical_harmonics\n        body: Earth\n        field: f.gfc\n        degree: 8\n"
                "        order: 8\n" ) )
            .error()
            .find( "earth.yaml:20:9: dynamics.universe: dynamics.j2.forces[2]: zonal_j2 beside spherical_harmonics" ) !=
        std::string::npos );
    CHECK(
        files.load( constants_with( "  - gm.tpc\n", "  - missing.tpc\n" ) ).error().starts_with( "earth.yaml:5:5: " ) );
}

TEST_CASE( "Universe documents: a body's shape from the kernels' radii (spec 0042 section 4.8)", "[universe][config]" )
{
    const Files files;
    const auto shape = []( const dyn::UniverseDescription& u, std::size_t body )
    { return u.bodies[body].shape.value_or( dyn::ShapeDescription{} ); };
    const auto source = []( const dyn::UniverseDescription& u, std::size_t body )
    { return u.bodies[body].sources.value_or( dyn::ConstantSources{} ).shape; };
    // The spheroid of radii.tpc's Earth (pck00011's radii); the Moon has none there.
    const auto u = files.load( constants );
    REQUIRE( u );
    REQUIRE( u->bodies[0].shape );
    CHECK( shape( *u, 0 ).equatorial_radius == 6378.1366 );
    CHECK( shape( *u, 0 ).flattening == ( 6378.1366 - 6356.7519 ) / 6378.1366 );
    CHECK( std::abs( 1.0 / shape( *u, 0 ).flattening - 298.257 ) < 1e-3 );
    CHECK( source( *u, 0 ) == std::filesystem::path{ "radii.tpc" } );
    CHECK( !u->bodies[1].shape );

    // A shape on the body replaces it, and no kernel is its source.
    const auto given = files.load( constants_with(
        "    j2: 1.0826359e-3\n", "    j2: 1.0826359e-3\n    shape:\n      equatorial_radius: 6378.137 km\n"
                                  "      flattening: 0.0033528106647474805\n" ) );
    REQUIRE( given );
    CHECK( shape( *given, 0 ).equatorial_radius == 6378.137 );
    CHECK( source( *given, 0 ) == std::nullopt );

    // Not a spheroid's radii, too few, or two kernels that differ: no shape, and the rest resolves as it did.
    const auto with_radii = [&]( std::string_view radii )
    {
        files.write( "shape.tpc", std::format( "\\begindata\nBODY301_RADII = ( {} )\n", radii ) );
        return files.load( constants_with( "  - radii.tpc\n", "  - radii.tpc\n  - shape.tpc\n" ) );
    };
    const auto sphere = with_radii( "1737.4 1737.4 1737.4" );
    REQUIRE( sphere );
    REQUIRE( sphere->bodies[1].shape );
    CHECK( shape( *sphere, 1 ).equatorial_radius == 1737.4 );
    CHECK( shape( *sphere, 1 ).flattening == 0.0 );
    for ( const char* radii : { "13.0 11.4 9.1", "1737.4", "1737.4 1737.4 1740.0", "1737.4 1737.4 0.0" } )
    {
        INFO( radii );
        const auto other = with_radii( radii );
        REQUIRE( other );
        CHECK( !other->bodies[1].shape );
        CHECK( source( *other, 1 ) == std::nullopt );
    }
    files.write( "shape.tpc", "\\begindata\nBODY399_RADII = ( 6378.1366 6378.1366 6356.7 )\n" );
    const auto differ = files.load( constants_with( "  - radii.tpc\n", "  - radii.tpc\n  - shape.tpc\n" ) );
    REQUIRE( differ );
    CHECK( differ->bodies[0].radius == 6378.1366 );
    CHECK( !differ->bodies[0].shape );
}

TEST_CASE( "Universe documents: the data files' paths made absolute (spec 0034 section 3.1)", "[universe][config]" )
{
    dyn::UniverseDescription u;
    u.constants = { "a.tpc", "/abs/b.tpc" };
    u.ephemerides = { "../c.bsp" };
    u.orientations = { "./d.bpc" };
    dyn::absolute_paths( u, "/base/dir" );
    CHECK( u.constants[0] == std::filesystem::path{ "/base/dir/a.tpc" } );
    CHECK( u.constants[1] == std::filesystem::path{ "/abs/b.tpc" } );
    CHECK( u.ephemerides[0] == std::filesystem::path{ "/base/c.bsp" } );
    CHECK( u.orientations[0] == std::filesystem::path{ "/base/dir/d.bpc" } );
    dyn::UniverseDescription here;
    here.orientations = { "o.bpc" };
    dyn::absolute_paths( here, {} );
    CHECK( here.orientations[0] == ( std::filesystem::current_path() / "o.bpc" ).lexically_normal() );
}

TEST_CASE( "Universe documents: a dynamics as a model (spec 0032 increment 2.5)", "[universe][config]" )
{
    // The slice model (`tests/data/slice_model.yaml`) as a universe, with a body its dynamics does not name.
    constexpr std::string_view slice = R"(schema_version: 1
kind: universe
name: slice
ephemerides:
  - ../../../../oracle/cache/de432s.bsp
bodies:
  - name: Earth
    gm: 398600.43541979324 km^3/s^2
    radius: 6378.1363 km
    j2: 0.0010826264572317671
  - name: Moon
    gm: 4902.8000824665905 km^3/s^2
  - name: Sun
    gm: 132712440041.93938 km^3/s^2
  - Mars
spacecraft:
  - name: sat
    thrusters:
      - name: hall
        thrust: 46 mN
        specific_impulse: 1300 s
dynamics:
  - name: J2ThirdBody
    center: Earth
    span:
      start: 2026-01-01T00:00:00 TDB
      end: 2026-01-12T00:00:00 TDB
    forces:
      - type: point_mass
        body: Earth
      - type: zonal_j2
        body: Earth
      - type: third_body
        body: Moon
        indirect_oblateness: true
      - type: third_body
        body: Sun
        indirect_oblateness: true
)";
    const auto read = dyn::read_universe( slice, "slice.yaml" );
    REQUIRE( read );
    const auto universe = dyn::resolve_universe( *read );
    REQUIRE( universe );
    const auto m = dyn::model_description( *universe, "J2ThirdBody" );
    REQUIRE( m );
    const auto file = dyn::read_model( cfg::read_file( LUNORBIT_SLICE_MODEL_PATH ).value(), "slice_model.yaml" );
    REQUIRE( file );
    CHECK( cfg::same( *m, *file ) ); // Mars left out

    // Built, the slice model file's right-hand sides to the bit.
    const auto built = dyn::build(
        *m, dyn::BuildOptions{ .base_directory = std::filesystem::path{ LUNORBIT_SLICE_MODEL_PATH }.parent_path() } );
    REQUIRE( built );
    const auto loaded = dyn::load_model( LUNORBIT_SLICE_MODEL_PATH );
    REQUIRE( loaded );
    const auto f = built->dynamics();
    const auto g = loaded->dynamics();
    const auto t0 = cfg::Scalar< lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB > >::read(
        "2026-01-01T00:00:00 TDB" );
    REQUIRE( t0 );
    lunorbit::Vec6d x;
    x << 7000.0, 100.0, -300.0, 0.1, 7.5, 1.0;
    for ( const double dt : { 0.0, 3600.0, 5.0 * 86400.0 } )
    {
        const auto a = f( *t0, dt, x );
        const auto b = g( *t0, dt, x );
        REQUIRE( a );
        REQUIRE( b );
        CHECK( *a == *b );
    }

    // With a spacecraft: its thrusters and the mass at the arc's start.
    const auto crafted = dyn::model_description( *universe, "J2ThirdBody", "sat", 1200.0 );
    REQUIRE( crafted );
    const dyn::SpacecraftDescription craft = crafted->spacecraft.value_or( dyn::SpacecraftDescription{} );
    CHECK( craft.mass == 1200.0 );
    REQUIRE( craft.thrusters.size() == 1 );
    CHECK( craft.thrusters[0].thrust == cfg::parse_quantity( "46 mN", cfg::units::force ).value() );
    CHECK( craft.thrusters[0].specific_impulse == 1300.0 );

    // What does not exist.
    CHECK(
        std::format( "{}", dyn::model_description( *universe, "J2ThirdBdy" ).error() ) ==
        "dynamics.universe: dynamics: no dynamics named 'J2ThirdBdy' (defined: J2ThirdBody); did you mean "
        "'J2ThirdBody'?" );
    CHECK(
        std::format( "{}", dyn::model_description( *universe, "J2ThirdBody", "sta", 1.0 ).error() ) ==
        "dynamics.universe: spacecraft: no spacecraft named 'sta' (defined: sat); did you mean 'sat'?" );
}

TEST_CASE( "Universe documents: the committed schema is current (spec 0032 increment 2.3)", "[universe][config]" )
{
    const std::string schema = dyn::universe_schema();
    INFO( "regenerate: lunorbit_print_model_schema universe > schema/universe.schema.json" );
    CHECK( text_of( LUNORBIT_UNIVERSE_SCHEMA_PATH ) == schema );
    CHECK( schema.find( R"("const": "universe")" ) != std::string::npos );
    CHECK( schema.find( R"("$ref": "#/$defs/AdjustableValue")" ) != std::string::npos );
}

} // namespace lunorbit_unity_id
