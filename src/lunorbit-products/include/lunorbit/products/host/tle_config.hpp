// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The TLE's files (spec 0023, "The file contract"; ADR-0029): the description (YAML, through the field tables, with a
// schema) and the document (JSON) that `lunorbit-tle` leaves beside the TLE and the OMM. A failed run leaves the error
// document of spec 0018 increment 4, its stage one of description, orbit, fit, products.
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
#include "lunorbit/host/product_name.hpp"
#include "lunorbit/products/host/orbit.hpp"

namespace lunorbit::products
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them

struct TleOrbitDescription
{
    std::optional< std::filesystem::path > ephemeris{};
    std::optional< std::filesystem::path > previous{}; // a run's result document: its prediction continued
    std::optional< std::filesystem::path > model{};    // the run's model file, with previous
    double duration{ 2.0 * 86400.0 };                  // [s] with previous: two days (spec 0023, "The span")
    std::optional< Gps > start{};                      // none: the orbit's start
    std::optional< Gps > end{};                        // none: its end
};

struct TleFitDescription
{
    double step{ 60.0 };          // [s]
    std::optional< Gps > epoch{}; // none: the span's start
    std::string bstar{ "estimated" };
    double bstar_value{ 0.0 }; // [1/Earth radii]: held at with bstar: fixed
};

struct TleObjectDescription
{
    std::string name{};
    std::int32_t norad_id{ 99999 };
    std::string international_designator{}; // YYYY-NNNP{PP} or the TLE's YYNNNP{PP}; empty: none
    std::string classification{ "U" };
    std::int32_t element_set{ 1 };
    std::int32_t revolution{ 0 };
};

struct TleProductsDescription
{
    std::filesystem::path directory{ "." };
    std::filesystem::path document{ "tle.json" };
    std::filesystem::path tle{ "elements.tle" };
    std::filesystem::path omm{ "elements.omm" };
    std::filesystem::path oem{ "orbit.oem" }; // the continued prediction, with orbit.previous
    std::string omm_version{ "3.0" };
    std::string originator{ product_originator };
};

struct TleDescription
{
    std::string name{};
    TleOrbitDescription orbit{};
    dynamics::EarthOrientationDescription earth_orientation{};
    TleFitDescription fit{};
    TleObjectDescription object{};
    TleProductsDescription products{};
};

// --- The document ---------------------------------------------------------------------------------------------------

struct TleElementsRecord
{
    std::string epoch{};       // UTC
    double mean_motion{ 0.0 }; // rev/day
    double eccentricity{ 0.0 };
    double inclination{ 0.0 }; // deg
    double node{ 0.0 };
    double argument_of_perigee{ 0.0 };
    double mean_anomaly{ 0.0 };
    double bstar{ 0.0 }; // 1/Earth radii
};

struct TleErrorsRecord
{
    double rms{ 0.0 }; // km
    std::vector< double > rms_rtn{};
    double largest{ 0.0 };
    double at_end{ 0.0 };
};

struct TleFitRecord
{
    std::string start{}; // UTC
    std::string end{};
    std::int32_t samples{ 0 };
    std::int32_t iterations{ 0 };
    bool converged{ false };
    bool cut{ false };
    std::string bstar{};
    TleErrorsRecord fitted{};
    TleErrorsRecord rounded{};
};

struct TleProductsRecord
{
    std::filesystem::path document{};
    std::filesystem::path tle{};
    std::filesystem::path omm{};
    std::filesystem::path oem{};
};

struct TleOrbitRecord
{
    std::string source{};                         // ephemeris or prediction
    std::string start{};                          // UTC
    std::string end{};                            // UTC
    std::optional< double > position_sigma_end{}; // km: a prediction's position standard deviation at its end
};

struct TleDocument
{
    std::string engine_version{};
    std::string name{};
    std::string created{};
    std::vector< estimation::InputRecord > inputs{};
    TleOrbitRecord orbit{};
    TleElementsRecord elements{};
    TleFitRecord fit{};
    std::vector< std::string > tle{}; // the three lines
    TleProductsRecord products{};
    double seconds{ 0.0 };
};

// NOLINTEND(readability-redundant-member-init)

inline constexpr int tle_schema_version = 1;
inline constexpr int tle_result_schema_version = 1;

} // namespace lunorbit::products

// --- Field tables ---------------------------------------------------------------------------------------------------

template<>
struct lunorbit::config::Describe< lunorbit::products::TleOrbitDescription >
{
    using T = lunorbit::products::TleOrbitDescription;
    static constexpr std::string_view name = "TleOrbit";
    static constexpr std::string_view doc =
        "The orbit the elements are fitted to: an ephemeris (a CCSDS OEM), or a run's prediction continued from "
        "its result document with the model and written as an OEM beside the elements; and the span.";
    static constexpr auto fields = std::tuple{
        field( "ephemeris", &T::ephemeris, "An OEM; relative to the directory of the description." ),
        field( "previous", &T::previous, "A run's result document: its prediction is continued for `duration`." ),
        field( "model", &T::model, "The run's model file, with `previous`." ),
        field(
            "duration", &T::duration,
            "With `previous`: how far from the run's prediction start, at most 7 days; two days when not given "
            "(the drag term needs more than one).",
            units::time )
            .optional(),
        field( "start", &T::start, "The span's start (GPS); none: the orbit's." ),
        field( "end", &T::end, "The span's end (GPS); none: the orbit's, or its first segment break." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::TleFitDescription >
{
    using T = lunorbit::products::TleFitDescription;
    static constexpr std::string_view name = "TleFit";
    static constexpr std::string_view doc = "The fit (spec 0023 (3)).";
    static constexpr auto fields = std::tuple{
        field( "step", &T::step, "The ephemeris sampled every step.", units::time ).optional(),
        field(
            "epoch", &T::epoch, "The elements' epoch (GPS), rounded to the TLE's 1e-8 day; none: the span's start." ),
        field( "bstar", &T::bstar, "estimated, or fixed at bstar_value." ).optional(),
        field( "bstar_value", &T::bstar_value, "B* [1/Earth radii]: held at, or the first guess." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::TleObjectDescription >
{
    using T = lunorbit::products::TleObjectDescription;
    static constexpr std::string_view name = "TleObject";
    static constexpr std::string_view doc = "The object's identifiers in the TLE and the OMM.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "The title line and OBJECT_NAME." ).optional(),
        field( "norad_id", &T::norad_id, "The catalogue number (0 to 339 999; 99999: none)." ).optional(),
        field(
            "international_designator", &T::international_designator,
            "YYYY-NNNP{PP} (or the TLE's YYNNNP{PP}); empty: none." )
            .optional(),
        field( "classification", &T::classification, "U, C or S." ).optional(),
        field( "element_set", &T::element_set, "The element set number (0 to 9999)." ).optional(),
        field( "revolution", &T::revolution, "The revolution number at the epoch (0: unknown)." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::TleProductsDescription >
{
    using T = lunorbit::products::TleProductsDescription;
    static constexpr std::string_view name = "TleProducts";
    static constexpr std::string_view doc = "The products and where they go.";
    static constexpr auto fields = std::tuple{
        field( "directory", &T::directory, "Relative to the directory of the description; created if missing." )
            .optional(),
        field( "document", &T::document, "The document (JSON)." ).optional(),
        field( "tle", &T::tle, "The TLE, three lines." ).optional(),
        field( "omm", &T::omm, "The OMM (KVN)." ).optional(),
        field( "oem", &T::oem, "With orbit.previous: the continued prediction (a CCSDS OEM, GCRF, UTC)." ).optional(),
        field( "omm_version", &T::omm_version, "3.0 or 2.0." ).optional(),
        field( "originator", &T::originator, "The OMM's ORIGINATOR." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::TleDescription >
{
    using T = lunorbit::products::TleDescription;
    static constexpr std::string_view name = "Tle";
    static constexpr std::string_view kind = "tle";
    static constexpr std::string_view doc =
        "SGP4's elements fitted to an ephemeris, written as a TLE and an OMM (spec 0023).";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "A name, in the document." ).optional(),
        field( "orbit", &T::orbit, "The orbit: an ephemeris, or a run's prediction continued." ),
        field( "earth_orientation", &T::earth_orientation, "ITRF to TEME's sidereal time and pole (spec 0011)." ),
        field( "fit", &T::fit, "The fit." ).optional(),
        field( "object", &T::object, "The object's identifiers." ).optional(),
        field( "products", &T::products, "The products." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::TleElementsRecord >
{
    using T = lunorbit::products::TleElementsRecord;
    static constexpr std::string_view name = "TleElements";
    static constexpr std::string_view doc = "The fitted mean elements, unrounded (the OMM's).";
    static constexpr auto fields = std::tuple{
        field( "epoch", &T::epoch, "The epoch (UTC)." ),
        field( "mean_motion", &T::mean_motion, "Kozai's mean motion [rev/day]." ),
        field( "eccentricity", &T::eccentricity, "The eccentricity." ),
        field( "inclination", &T::inclination, "[deg]" ),
        field( "node", &T::node, "The right ascension of the ascending node [deg]." ),
        field( "argument_of_perigee", &T::argument_of_perigee, "[deg]" ),
        field( "mean_anomaly", &T::mean_anomaly, "[deg]" ),
        field( "bstar", &T::bstar, "B* [1/Earth radii]." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::TleErrorsRecord >
{
    using T = lunorbit::products::TleErrorsRecord;
    static constexpr std::string_view name = "TleErrors";
    static constexpr std::string_view doc = "Position errors against the ephemeris over the span [km].";
    static constexpr auto fields = std::tuple{
        field( "rms", &T::rms, "3-D RMS." ),
        field( "rms_rtn", &T::rms_rtn, "RMS radial, along-track, cross-track." ),
        field( "largest", &T::largest, "The largest 3-D error." ),
        field( "at_end", &T::at_end, "The 3-D error at the span's end." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::TleFitRecord >
{
    using T = lunorbit::products::TleFitRecord;
    static constexpr std::string_view name = "TleFitRecord";
    static constexpr std::string_view doc = "How the elements were fitted, and how well they hold the ephemeris.";
    static constexpr auto fields = std::tuple{
        field( "start", &T::start, "The span's start (UTC)." ),
        field( "end", &T::end, "Its end (UTC)." ),
        field( "samples", &T::samples, "The ephemeris's samples." ),
        field( "iterations", &T::iterations, "Gauss-Newton's iterations." ),
        field( "converged", &T::converged, "Whether it converged." ),
        field( "cut", &T::cut, "The span stops at a segment break (a burn)." ),
        field( "bstar", &T::bstar, "estimated or fixed." ),
        field( "fitted", &T::fitted, "The errors of the fitted elements (the OMM's)." ),
        field( "rounded", &T::rounded, "The errors of the elements as the TLE writes them." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::TleProductsRecord >
{
    using T = lunorbit::products::TleProductsRecord;
    static constexpr std::string_view name = "TleProductsRecord";
    static constexpr std::string_view doc = "The products written.";
    static constexpr auto fields = std::tuple{
        field( "document", &T::document, "The document." ),
        field( "tle", &T::tle, "The TLE." ),
        field( "omm", &T::omm, "The OMM." ),
        field( "oem", &T::oem, "The continued prediction's OEM; empty: none." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::TleOrbitRecord >
{
    using T = lunorbit::products::TleOrbitRecord;
    static constexpr std::string_view name = "TleOrbitRecord";
    static constexpr std::string_view doc = "The orbit the elements were fitted to.";
    static constexpr auto fields = std::tuple{
        field( "source", &T::source, "ephemeris, or prediction: a run's prediction continued." ),
        field( "start", &T::start, "Its first state (UTC)." ),
        field( "end", &T::end, "Its last state (UTC)." ),
        field(
            "position_sigma_end", &T::position_sigma_end,
            "A prediction's position standard deviation at its end [km]." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::TleDocument >
{
    using T = lunorbit::products::TleDocument;
    static constexpr std::string_view name = "TleDocument";
    static constexpr std::string_view kind = "tle_result";
    static constexpr std::string_view doc = "What `lunorbit-tle` fitted (spec 0023, 'The file contract').";
    static constexpr auto fields = std::tuple{
        field( "engine_version", &T::engine_version, "The lunorbit that made it." ),
        field( "name", &T::name, "The description's name." ).optional(),
        field( "created", &T::created, "When (UTC)." ),
        field( "inputs", &T::inputs, "The input files with their checksums." ),
        field( "orbit", &T::orbit, "The orbit the elements were fitted to." ).optional(),
        field( "elements", &T::elements, "The fitted elements." ),
        field( "fit", &T::fit, "The fit and its errors." ),
        field( "tle", &T::tle, "The TLE's three lines." ),
        field( "products", &T::products, "The products." ),
        field( "seconds", &T::seconds, "Wall-clock time [s]." ),
    };
};

namespace lunorbit::products
{

[[nodiscard]] std::expected< TleDescription, Error > read_tle_description(
    std::string_view yaml, config::ReadContext& context );

[[nodiscard]] std::expected< TleDescription, Error > read_tle_description(
    std::string_view yaml, std::string_view file = {} );

[[nodiscard]] std::string write_tle_description( const TleDescription& description );

[[nodiscard]] std::string tle_schema();

[[nodiscard]] std::string write_tle_result( const TleDocument& document );

[[nodiscard]] std::expected< TleDocument, Error > read_tle_result( std::string_view json, std::string_view file = {} );

[[nodiscard]] std::string tle_result_schema();

} // namespace lunorbit::products

// The result documents' writer compiled once (ADR-0033; the Python module writes them as mappings).
extern template lunorbit::config::Node lunorbit::config::write_document(
    const lunorbit::products::TleDocument&, int, const lunorbit::config::TextsRead* );
