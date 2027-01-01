// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The passes' files (spec 0022, "The file contract"; ADR-0029): the passes description (YAML, read and written through
// the field tables, with a schema) and the passes document (JSON) that `lunorbit-passes` leaves. A failed run leaves
// the error document of spec 0018 increment 4, its stage one of description, model, orbit, prediction, passes,
// products.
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
#include "lunorbit/products/host/orbit.hpp"

namespace lunorbit::products
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them

struct HorizonPointDescription
{
    double azimuth{ 0.0 };   // rad, from north towards east
    double elevation{ 0.0 }; // rad
};

// A ground station (spec 0022 (1), (6)): geodetic on WGS84, its mask, its downlink frequency for the Doppler.
struct StationDescription
{
    std::string name{};
    double latitude{ 0.0 };  // rad
    double longitude{ 0.0 }; // rad, east
    double height{ 0.0 };    // km above the ellipsoid
    double mask{ 0.0 };      // rad
    std::vector< HorizonPointDescription > horizon{};
    double downlink_frequency{ 0.0 }; // Hz; 0: none
};

// The orbit: an ephemeris given, or a prediction from a run's result document and model.
struct PassesOrbitDescription
{
    std::optional< std::filesystem::path > ephemeris{};
    std::optional< std::filesystem::path > previous{};
    std::optional< std::filesystem::path > model{};
    double duration{ 86400.0 }; // [s] of prediction, at most seven days
};

struct PassesWindowDescription
{
    Gps start{};
    Gps end{};
};

struct PointingDescription
{
    double step{ 10.0 }; // [s]
};

struct PassesProductsDescription
{
    std::filesystem::path directory{ "." };
    std::filesystem::path passes{ "passes.json" };
    std::filesystem::path pointing{ "pointing.csv" };
    std::optional< estimation::OemDescription > oem{}; // the predicted orbit's OEM; none: orbit.oem, GCRF, UTC
};

struct PassesDescription
{
    std::string name{};
    PassesOrbitDescription orbit{};
    std::string light_time{ "none" };
    std::optional< dynamics::EarthOrientationDescription > earth_orientation{};
    std::vector< StationDescription > stations{};
    double step{ 10.0 }; // [s]
    std::optional< PassesWindowDescription > window{};
    std::optional< PointingDescription > pointing{};
    PassesProductsDescription products{};
};

// --- The passes document ------------------------------------------------------------------------------------------

struct PassRecord
{
    std::string aos{};   // UTC; empty: the orbit starts inside the pass
    std::string tca{};   // UTC: the highest elevation
    std::string los{};   // UTC; empty: the orbit ends inside the pass
    std::string start{}; // UTC: the first instant in view, the AOS or the orbit's start
    std::string end{};   // UTC: the last, the LOS or the orbit's end
    double start_azimuth{ 0.0 };
    double tca_azimuth{ 0.0 };
    double end_azimuth{ 0.0 };
    double max_elevation{ 0.0 };
    double min_range{ 0.0 };
    double duration{ 0.0 };
    bool cut_start{ false };
    bool cut_end{ false };
};

struct StationPassesRecord
{
    std::string name{};
    std::vector< PassRecord > passes{};
};

struct PassesOrbitRecord
{
    std::string source{}; // ephemeris or prediction
    std::string start{};  // UTC
    std::string end{};    // UTC
    std::int32_t segments{ 0 };
    std::optional< double > position_sigma_end{}; // km: the predicted orbit's position standard deviation at its end
};

struct PassesProductsRecord
{
    std::filesystem::path passes{};
    std::filesystem::path pointing{};
    std::filesystem::path oem{};
};

struct PassesDocument
{
    std::string engine_version{};
    std::string name{};
    std::string created{};
    std::vector< estimation::InputRecord > inputs{};
    PassesOrbitRecord orbit{};
    std::string light_time{};
    double step{ 0.0 };
    std::vector< StationPassesRecord > stations{};
    PassesProductsRecord products{};
    double seconds{ 0.0 };
};

// NOLINTEND(readability-redundant-member-init)

inline constexpr int passes_schema_version = 1;
inline constexpr int passes_result_schema_version = 1;

} // namespace lunorbit::products

// --- Field tables ---------------------------------------------------------------------------------------------------

template<>
struct lunorbit::config::Describe< lunorbit::products::HorizonPointDescription >
{
    using T = lunorbit::products::HorizonPointDescription;
    static constexpr std::string_view name = "HorizonPoint";
    static constexpr std::string_view doc = "A point of a station's horizon: the lowest elevation towards an azimuth.";
    static constexpr auto fields = std::tuple{
        field( "azimuth", &T::azimuth, "From north towards east.", units::angle ),
        field( "elevation", &T::elevation, "The lowest elevation tracked there.", units::angle ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::StationDescription >
{
    using T = lunorbit::products::StationDescription;
    static constexpr std::string_view name = "Station";
    static constexpr std::string_view doc = "A ground station (spec 0022 (1), (6)): geodetic on WGS84, fixed in ITRF.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "Its name, unique in the description." ),
        field( "latitude", &T::latitude, "Geodetic latitude.", units::angle ),
        field( "longitude", &T::longitude, "Longitude, east of Greenwich.", units::angle ),
        field( "height", &T::height, "Above the WGS84 ellipsoid.", units::length ),
        field( "mask", &T::mask, "The lowest elevation it tracks at.", units::angle ).optional(),
        field(
            "horizon", &T::horizon,
            "The mask by azimuth instead: straight lines between the points, round "
            "through north." )
            .optional(),
        field(
            "downlink_frequency", &T::downlink_frequency, "For the pointing table's Doppler; 0: none.",
            units::frequency )
            .optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::PassesOrbitDescription >
{
    using T = lunorbit::products::PassesOrbitDescription;
    static constexpr std::string_view name = "PassesOrbit";
    static constexpr std::string_view doc = "The orbit: an ephemeris (a CCSDS OEM), or a prediction from a run's "
                                            "result document with the model, written as "
                                            "an OEM beside the passes.";
    static constexpr auto fields = std::tuple{
        field( "ephemeris", &T::ephemeris, "An OEM; relative to the directory of the passes file." ),
        field( "previous", &T::previous, "A run's result document: its prediction is continued for `duration`." ),
        field( "model", &T::model, "The run's model file, with `previous`." ),
        field(
            "duration", &T::duration, "With `previous`: how far from the run's prediction start, at most 7 days.",
            units::time )
            .optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::PassesWindowDescription >
{
    using T = lunorbit::products::PassesWindowDescription;
    static constexpr std::string_view name = "PassesWindow";
    static constexpr std::string_view doc = "A window narrower than the orbit.";
    static constexpr auto fields = std::tuple{
        field( "start", &T::start, "The window's start (GPS)." ),
        field( "end", &T::end, "The window's end (GPS)." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::PointingDescription >
{
    using T = lunorbit::products::PointingDescription;
    static constexpr std::string_view name = "Pointing";
    static constexpr std::string_view doc = "The pointing table: within each pass, on a grid from its start.";
    static constexpr auto fields = std::tuple{
        field( "step", &T::step, "The table's step.", units::time ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::PassesProductsDescription >
{
    using T = lunorbit::products::PassesProductsDescription;
    static constexpr std::string_view name = "PassesProducts";
    static constexpr std::string_view doc = "The products and where they go.";
    static constexpr auto fields = std::tuple{
        field( "directory", &T::directory, "Relative to the directory of the passes file; created if missing." )
            .optional(),
        field( "passes", &T::passes, "The passes document (JSON)." ).optional(),
        field( "pointing", &T::pointing, "The pointing table (CSV), with `pointing`." ).optional(),
        field( "oem", &T::oem, "The predicted orbit's OEM; none: orbit.oem in GCRF and UTC." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::PassesDescription >
{
    using T = lunorbit::products::PassesDescription;
    static constexpr std::string_view name = "Passes";
    static constexpr std::string_view kind = "passes";
    static constexpr std::string_view doc =
        "Ground station passes (spec 0022): the orbit, the light time, the stations, the sampling, the products.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "A name, in the passes document." ).optional(),
        field( "orbit", &T::orbit, "The orbit." ),
        field( "light_time", &T::light_time, "none (geometric), receive (a downlink) or transmit (an uplink)." )
            .optional(),
        field(
            "earth_orientation", &T::earth_orientation,
            "ITRF to ICRF (spec 0011); none: the model's (with `previous`). Needed for an orbit in GCRF and for light "
            "time." ),
        field( "stations", &T::stations, "The stations." ),
        field( "step", &T::step, "The sampling step of the search (spec 0022, 'The method').", units::time ).optional(),
        field( "window", &T::window, "A window narrower than the orbit." ),
        field( "pointing", &T::pointing, "The pointing table; none: none." ),
        field( "products", &T::products, "The products." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::PassRecord >
{
    using T = lunorbit::products::PassRecord;
    static constexpr std::string_view name = "Pass";
    static constexpr std::string_view doc = "A pass: AOS, TCA and LOS in UTC, what the station sees then.";
    static constexpr auto fields = std::tuple{
        field( "aos", &T::aos, "Acquisition of signal (UTC); empty: the orbit starts inside the pass." ).optional(),
        field( "tca", &T::tca, "The highest elevation (UTC)." ),
        field( "los", &T::los, "Loss of signal (UTC); empty: the orbit ends inside the pass." ).optional(),
        field( "start", &T::start, "The first instant in view (UTC): the AOS, or the orbit's start." ),
        field( "end", &T::end, "The last instant in view (UTC): the LOS, or the orbit's end." ),
        field( "start_azimuth", &T::start_azimuth, "The azimuth at the start [rad]." ),
        field( "tca_azimuth", &T::tca_azimuth, "The azimuth at the TCA [rad]." ),
        field( "end_azimuth", &T::end_azimuth, "The azimuth at the end [rad]." ),
        field( "max_elevation", &T::max_elevation, "The highest elevation [rad]." ),
        field( "min_range", &T::min_range, "The least range [km]." ),
        field( "duration", &T::duration, "From start to end [s]." ),
        field( "cut_start", &T::cut_start, "The orbit starts inside the pass." ),
        field( "cut_end", &T::cut_end, "The orbit ends inside the pass." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::StationPassesRecord >
{
    using T = lunorbit::products::StationPassesRecord;
    static constexpr std::string_view name = "StationPasses";
    static constexpr std::string_view doc = "A station's passes in time order.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "The station." ),
        field( "passes", &T::passes, "Its passes." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::PassesOrbitRecord >
{
    using T = lunorbit::products::PassesOrbitRecord;
    static constexpr std::string_view name = "PassesOrbitRecord";
    static constexpr std::string_view doc = "The orbit the passes come from.";
    static constexpr auto fields = std::tuple{
        field( "source", &T::source, "ephemeris or prediction." ),
        field( "start", &T::start, "Its start (UTC)." ),
        field( "end", &T::end, "Its end (UTC)." ),
        field( "segments", &T::segments, "Its segments (a burn starts one)." ),
        field(
            "position_sigma_end", &T::position_sigma_end,
            "A prediction's position standard deviation at its end [km]." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::PassesProductsRecord >
{
    using T = lunorbit::products::PassesProductsRecord;
    static constexpr std::string_view name = "PassesProductsRecord";
    static constexpr std::string_view doc = "The products written.";
    static constexpr auto fields = std::tuple{
        field( "passes", &T::passes, "The passes document." ),
        field( "pointing", &T::pointing, "The pointing table; empty: none." ).optional(),
        field( "oem", &T::oem, "The predicted orbit's OEM; empty: none." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::PassesDocument >
{
    using T = lunorbit::products::PassesDocument;
    static constexpr std::string_view name = "PassesDocument";
    static constexpr std::string_view kind = "passes_result";
    static constexpr std::string_view doc = "What `lunorbit-passes` found (spec 0022, 'The file contract').";
    static constexpr auto fields = std::tuple{
        field( "engine_version", &T::engine_version, "The lunorbit that made it." ),
        field( "name", &T::name, "The description's name." ).optional(),
        field( "created", &T::created, "When (UTC)." ),
        field( "inputs", &T::inputs, "The input files with their checksums." ),
        field( "orbit", &T::orbit, "The orbit." ),
        field( "light_time", &T::light_time, "none, receive or transmit." ),
        field( "step", &T::step, "The sampling step [s]." ),
        field( "stations", &T::stations, "Each station's passes." ),
        field( "products", &T::products, "The products." ),
        field( "seconds", &T::seconds, "Wall-clock time [s]." ),
    };
};

namespace lunorbit::products
{

// A passes description from YAML text; `file` names it in errors.
[[nodiscard]] std::expected< PassesDescription, Error > read_passes(
    std::string_view yaml, config::ReadContext& context );

[[nodiscard]] std::expected< PassesDescription, Error > read_passes(
    std::string_view yaml, std::string_view file = {} );

// Block-style YAML that read_passes reads back to the same description.
[[nodiscard]] std::string write_passes( const PassesDescription& description );

[[nodiscard]] std::string passes_schema();

// The passes document as JSON, and back.
[[nodiscard]] std::string write_passes_result( const PassesDocument& document );

[[nodiscard]] std::expected< PassesDocument, Error > read_passes_result(
    std::string_view json, std::string_view file = {} );

[[nodiscard]] std::string passes_result_schema();

} // namespace lunorbit::products

// The result documents' writer compiled once (ADR-0033; the Python module writes them as mappings).
extern template lunorbit::config::Node lunorbit::config::write_document(
    const lunorbit::products::PassesDocument&, int, const lunorbit::config::TextsRead* );
