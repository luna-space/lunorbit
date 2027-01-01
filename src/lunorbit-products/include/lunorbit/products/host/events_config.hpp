// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The events' files (spec 0024, "The file contract"; ADR-0029): the events description (YAML, read and written
// through the field tables, with a schema) and the events document (JSON) that `lunorbit-events` leaves. A failed run
// leaves the error document of spec 0018 increment 4, its stage one of description, model, orbit, prediction,
// events, products. The orbit, the window and the orbit's record are the passes' (spec 0022).
#include <cstdint>
#include <expected>
#include <filesystem>
#include <optional>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

#include "lunorbit/dynamics/host/model_config.hpp"
#include "lunorbit/estimation/host/run_config.hpp"
#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/units.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/products/host/passes_config.hpp"

namespace lunorbit::products
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them

struct GroundTrackDescription
{
    double step{ 60.0 }; // [s]
};

struct EventsProductsDescription
{
    std::filesystem::path directory{ "." };
    std::filesystem::path events{ "events.json" };
    std::filesystem::path ground_track{ "ground_track.csv" };
    std::optional< estimation::OemDescription > oem{}; // the predicted orbit's OEM; none: orbit.oem, GCRF, UTC
};

struct EventsDescription
{
    std::string name{};
    PassesOrbitDescription orbit{};
    std::vector< std::filesystem::path > ephemerides{}; // the Sun and the Earth (SPK), with orbit.ephemeris
    std::optional< dynamics::EarthOrientationDescription > earth_orientation{};
    std::optional< PassesWindowDescription > window{};
    double step{ 10.0 }; // [s]
    std::int32_t first_orbit{ 1 };
    std::optional< GroundTrackDescription > ground_track{};
    EventsProductsDescription products{};
};

// --- The events document ------------------------------------------------------------------------------------------

struct EclipseRecord
{
    std::string penumbra_start{}; // UTC; empty: the orbit starts inside the eclipse
    std::string umbra_start{};    // UTC; empty: no umbra, or it began before the orbit
    std::string umbra_end{};
    std::string penumbra_end{};
    std::string start{}; // UTC: the penumbra's start, or the cut
    std::string end{};
    double duration{ 0.0 };       // [s]
    double umbra_duration{ 0.0 }; // [s]
    bool cut_start{ false };
    bool cut_end{ false };
};

struct NodeRecord
{
    std::string epoch{}; // UTC
    bool ascending{ false };
    double longitude{ 0.0 };        // rad
    double local_solar_time{ 0.0 }; // h
    double beta{ 0.0 };             // rad
    std::int32_t orbit{ 0 };
};

struct RevolutionRecord
{
    std::int32_t number{ 0 };
    std::string start{}; // UTC
    std::string end{};
    double period{ 0.0 };
    double eclipse{ 0.0 };
    double umbra{ 0.0 };
    double sunlit_share{ 0.0 };
    double beta{ 0.0 };
};

struct EventsProductsRecord
{
    std::filesystem::path events{};
    std::filesystem::path ground_track{};
    std::filesystem::path oem{};
};

struct EventsDocument
{
    std::string engine_version{};
    std::string name{};
    std::string created{};
    std::vector< estimation::InputRecord > inputs{};
    PassesOrbitRecord orbit{};
    double step{ 0.0 };
    std::vector< EclipseRecord > eclipses{};
    std::vector< NodeRecord > nodes{};
    std::vector< RevolutionRecord > orbits{};
    std::int32_t ground_points{ 0 };
    EventsProductsRecord products{};
    double seconds{ 0.0 };
};

// NOLINTEND(readability-redundant-member-init)

inline constexpr int events_schema_version = 1;
inline constexpr int events_result_schema_version = 1;

} // namespace lunorbit::products

// --- Field tables ---------------------------------------------------------------------------------------------------

template<>
struct lunorbit::config::Describe< lunorbit::products::GroundTrackDescription >
{
    using T = lunorbit::products::GroundTrackDescription;
    static constexpr std::string_view name = "GroundTrack";
    static constexpr std::string_view doc =
        "The ground track's table (spec 0024 (8), (9)): from each stretch's start every step, and at its end.";
    static constexpr auto fields = std::tuple{
        field( "step", &T::step, "The table's step.", units::time ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::EventsProductsDescription >
{
    using T = lunorbit::products::EventsProductsDescription;
    static constexpr std::string_view name = "EventsProducts";
    static constexpr std::string_view doc = "The products and where they go.";
    static constexpr auto fields = std::tuple{
        field( "directory", &T::directory, "Relative to the directory of the events file; created if missing." )
            .optional(),
        field( "events", &T::events, "The events document (JSON)." ).optional(),
        field( "ground_track", &T::ground_track, "The ground track (CSV), with `ground_track`." ).optional(),
        field( "oem", &T::oem, "The predicted orbit's OEM; none: orbit.oem in GCRF and UTC." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::EventsDescription >
{
    using T = lunorbit::products::EventsDescription;
    static constexpr std::string_view name = "Events";
    static constexpr std::string_view kind = "events";
    static constexpr std::string_view doc =
        "Orbit events (spec 0024): eclipses, node crossings with the beta angle, orbits, the ground track.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "A name, in the events document." ).optional(),
        field( "orbit", &T::orbit, "The orbit." ),
        field(
            "ephemerides", &T::ephemerides,
            "SPK files with the Sun and the Earth; with `orbit.previous` none takes the model's." )
            .optional(),
        field(
            "earth_orientation", &T::earth_orientation,
            "ITRF to ICRF (spec 0011); none: the model's (with `orbit.previous`)." ),
        field( "window", &T::window, "A window narrower than the orbit." ),
        field( "step", &T::step, "The sampling step of the search (spec 0024, 'Finding the events').", units::time )
            .optional(),
        field( "first_orbit", &T::first_orbit, "The number of the orbit the first ascending node begins." ).optional(),
        field( "ground_track", &T::ground_track, "The ground track's table; none: none." ),
        field( "products", &T::products, "The products." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::EclipseRecord >
{
    using T = lunorbit::products::EclipseRecord;
    static constexpr std::string_view name = "Eclipse";
    static constexpr std::string_view doc =
        "An eclipse by the Earth (spec 0024 (3)): its contacts in UTC, empty where it has none or is cut.";
    static constexpr auto fields = std::tuple{
        field( "penumbra_start", &T::penumbra_start, "The penumbra's start; empty: the orbit starts inside it." )
            .optional(),
        field( "umbra_start", &T::umbra_start, "The umbra's start; empty: none, or before the orbit." ).optional(),
        field( "umbra_end", &T::umbra_end, "The umbra's end; empty: none, or after the orbit." ).optional(),
        field( "penumbra_end", &T::penumbra_end, "The penumbra's end; empty: the orbit ends inside it." ).optional(),
        field( "start", &T::start, "Its first instant (UTC): the penumbra's start, or the orbit's." ),
        field( "end", &T::end, "Its last instant (UTC): the penumbra's end, or the orbit's." ),
        field( "duration", &T::duration, "From start to end [s]." ),
        field( "umbra_duration", &T::umbra_duration, "The time in the umbra inside it [s]." ),
        field( "cut_start", &T::cut_start, "The orbit starts inside the eclipse." ),
        field( "cut_end", &T::cut_end, "The orbit ends inside the eclipse." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::NodeRecord >
{
    using T = lunorbit::products::NodeRecord;
    static constexpr std::string_view name = "Node";
    static constexpr std::string_view doc = "A crossing of the equator (spec 0024 (4)-(7)).";
    static constexpr auto fields = std::tuple{
        field( "epoch", &T::epoch, "When (UTC)." ),
        field( "ascending", &T::ascending, "Northwards (true) or southwards." ),
        field( "longitude", &T::longitude, "East of Greenwich [rad]." ),
        field( "local_solar_time", &T::local_solar_time, "The local apparent solar time there [h]." ),
        field( "beta", &T::beta, "The Sun's elevation above the orbit's plane [rad]." ),
        field( "orbit", &T::orbit, "The number of the orbit it lies in; an ascending node begins one." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::RevolutionRecord >
{
    using T = lunorbit::products::RevolutionRecord;
    static constexpr std::string_view name = "Orbit";
    static constexpr std::string_view doc = "An orbit from an ascending node to the next.";
    static constexpr auto fields = std::tuple{
        field( "number", &T::number, "Its number, counted from the first ascending node." ),
        field( "start", &T::start, "Its ascending node (UTC)." ),
        field( "end", &T::end, "The next ascending node (UTC)." ),
        field( "period", &T::period, "The nodal period [s]." ),
        field( "eclipse", &T::eclipse, "The time in eclipse inside it, penumbra and umbra [s]." ),
        field( "umbra", &T::umbra, "The time in the umbra inside it [s]." ),
        field( "sunlit_share", &T::sunlit_share, "1 - eclipse / period." ),
        field( "beta", &T::beta, "The beta angle at its start [rad]." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::EventsProductsRecord >
{
    using T = lunorbit::products::EventsProductsRecord;
    static constexpr std::string_view name = "EventsProductsRecord";
    static constexpr std::string_view doc = "The products written.";
    static constexpr auto fields = std::tuple{
        field( "events", &T::events, "The events document." ),
        field( "ground_track", &T::ground_track, "The ground track; empty: none." ).optional(),
        field( "oem", &T::oem, "The predicted orbit's OEM; empty: none." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::EventsDocument >
{
    using T = lunorbit::products::EventsDocument;
    static constexpr std::string_view name = "EventsDocument";
    static constexpr std::string_view kind = "events_result";
    static constexpr std::string_view doc = "What `lunorbit-events` found (spec 0024, 'The file contract').";
    static constexpr auto fields = std::tuple{
        field( "engine_version", &T::engine_version, "The lunorbit that made it." ),
        field( "name", &T::name, "The description's name." ).optional(),
        field( "created", &T::created, "When (UTC)." ),
        field( "inputs", &T::inputs, "The input files with their checksums." ),
        field( "orbit", &T::orbit, "The orbit." ),
        field( "step", &T::step, "The sampling step [s]." ),
        field( "eclipses", &T::eclipses, "The eclipses in time order." ),
        field( "nodes", &T::nodes, "The node crossings in time order." ),
        field( "orbits", &T::orbits, "The whole orbits, from ascending node to ascending node." ),
        field( "ground_points", &T::ground_points, "The rows of the ground track's table; 0: none." ),
        field( "products", &T::products, "The products." ),
        field( "seconds", &T::seconds, "Wall-clock time [s]." ),
    };
};

namespace lunorbit::products
{

// An events description from YAML text; `file` names it in errors.
[[nodiscard]] std::expected< EventsDescription, Error > read_events(
    std::string_view yaml, config::ReadContext& context );

[[nodiscard]] std::expected< EventsDescription, Error > read_events(
    std::string_view yaml, std::string_view file = {} );

// Block-style YAML that read_events reads back to the same description.
[[nodiscard]] std::string write_events( const EventsDescription& description );

[[nodiscard]] std::string events_schema();

// The events document as JSON, and back.
[[nodiscard]] std::string write_events_result( const EventsDocument& document );

[[nodiscard]] std::expected< EventsDocument, Error > read_events_result(
    std::string_view json, std::string_view file = {} );

[[nodiscard]] std::string events_result_schema();

} // namespace lunorbit::products

// The result documents' writer compiled once (ADR-0033; the Python module writes them as mappings).
extern template lunorbit::config::Node lunorbit::config::write_document(
    const lunorbit::products::EventsDocument&, int, const lunorbit::config::TextsRead* );
