// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The files of an ephemeris converted and of a state as an OPM (spec 0025, "The file contract"; ADR-0029): the
// description (YAML, read and written through the field tables, with a schema) and the document (JSON) that
// `lunorbit-ephemeris` leaves. A failed run leaves the error document of spec 0018 increment 4, its stage one of
// description, orbit, conversion, products. The window and the orbit's record are the passes' (spec 0022).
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

// One ephemeris of several joined: the piece of it written, from `start` up to but not including `end`.
struct EphemerisPieceDescription
{
    std::filesystem::path file{};
    std::optional< Gps > start{};
    std::optional< Gps > end{};
};

struct ConversionOrbitDescription
{
    std::filesystem::path ephemeris{};                      // one ephemeris, or:
    std::vector< EphemerisPieceDescription > ephemerides{}; // several, joined
};

struct ConvertedOemDescription
{
    std::string frame{}; // GCRF or ITRF; empty: as it is
    std::string itrf_name{ "ITRF2000" };
    double step{ 0.0 }; // [s], whole seconds; 0: the ephemeris's own time tags
    bool covariance{ true };
    std::optional< PassesWindowDescription > window{};
};

struct OpmSpacecraftDescription
{
    double mass{ 0.0 };      // [kg]; 0: not given
    double drag_area{ 0.0 }; // [km^2]; 0: not given
    std::optional< double > drag_coefficient{};
    double srp_area{ 0.0 }; // [km^2]; 0: not given
    std::optional< double > srp_coefficient{};
};

// An impulsive manoeuvre for the OPM (spec 0025 revision 3): the velocity change in the orbit's RTN axes and the
// mass change, which the standard wants of every manoeuvre given.
struct OpmManoeuvreDescription
{
    Gps epoch{};
    double radial{ 0.0 }; // [km/s]
    double along_track{ 0.0 };
    double cross_track{ 0.0 };
    double delta_mass{ 0.0 }; // [kg], negative
};

struct OpmDescription
{
    Gps epoch{};
    std::string frame{}; // GCRF or ITRF; empty: as it is
    std::string itrf_name{ "ITRF2000" };
    double gm{ 0.0 }; // [km^3/s^2]; 0: no Keplerian elements
    bool covariance{ true };
    std::optional< OpmSpacecraftDescription > spacecraft{};
    std::vector< OpmManoeuvreDescription > manoeuvres{};
    std::vector< std::string > comments{}; // after lunorbit's own
};

struct EphemerisProductsDescription
{
    std::filesystem::path directory{ "." };
    std::filesystem::path document{ "ephemeris.json" };
    std::filesystem::path oem{ "ephemeris.oem" };
    std::filesystem::path opm{ "state.opm" };
};

struct EphemerisDescription
{
    std::string name{};
    ConversionOrbitDescription orbit{};
    std::optional< dynamics::EarthOrientationDescription > earth_orientation{};
    std::string originator{}; // empty: the ephemeris's
    std::optional< ConvertedOemDescription > oem{};
    std::optional< OpmDescription > opm{};
    EphemerisProductsDescription products{};
};

// --- The document -------------------------------------------------------------------------------------------------

struct ConvertedOemRecord
{
    std::string frame{}; // REF_FRAME of the first segment written
    double step{ 0.0 };  // [s]; 0: the ephemeris's own time tags
    std::int32_t segments{ 0 };
    std::int32_t states{ 0 };
    std::int32_t covariances{ 0 };
    std::string start{}; // UTC
    std::string end{};
};

struct OpmRecord
{
    std::string epoch{}; // UTC
    std::string frame{}; // REF_FRAME
    bool elements{ false };
    bool covariance{ false };
    std::int32_t manoeuvres{ 0 };
};

struct EphemerisProductsRecord
{
    std::filesystem::path document{};
    std::filesystem::path oem{};
    std::filesystem::path opm{};
};

struct EphemerisDocument
{
    std::string engine_version{};
    std::string name{};
    std::string created{};
    std::vector< estimation::InputRecord > inputs{};
    PassesOrbitRecord orbit{};
    std::optional< ConvertedOemRecord > oem{};
    std::optional< OpmRecord > opm{};
    EphemerisProductsRecord products{};
    double seconds{ 0.0 };
};

// NOLINTEND(readability-redundant-member-init)

inline constexpr int ephemeris_schema_version = 1;
inline constexpr int ephemeris_result_schema_version = 1;

} // namespace lunorbit::products

// --- Field tables ---------------------------------------------------------------------------------------------------

template<>
struct lunorbit::config::Describe< lunorbit::products::EphemerisPieceDescription >
{
    using T = lunorbit::products::EphemerisPieceDescription;
    static constexpr std::string_view name = "EphemerisPiece";
    static constexpr std::string_view doc =
        "One ephemeris of several joined (spec 0025, 'Several ephemerides'): the piece of it that is written.";
    static constexpr auto fields = std::tuple{
        field( "file", &T::file, "A CCSDS OEM in GCRF or ITRF (spec 0017)." ),
        field( "start", &T::start, "The piece's start; none: the ephemeris's first tag." ),
        field( "end", &T::end, "The piece's end, not included; none: to the ephemeris's last tag." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::ConversionOrbitDescription >
{
    using T = lunorbit::products::ConversionOrbitDescription;
    static constexpr std::string_view name = "ConversionOrbit";
    static constexpr std::string_view doc = "The orbit: an ephemeris, or several joined.";
    static constexpr auto fields = std::tuple{
        field( "ephemeris", &T::ephemeris, "A CCSDS OEM in GCRF or ITRF (spec 0017)." ).optional(),
        field(
            "ephemerides", &T::ephemerides,
            "Several ephemerides, each with the piece of it written, in time order: joined into one OEM." )
            .optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::ConvertedOemDescription >
{
    using T = lunorbit::products::ConvertedOemDescription;
    static constexpr std::string_view name = "ConvertedOem";
    static constexpr std::string_view doc =
        "The ephemeris written again (spec 0025, 'The conversion'): its frame, its step, a window, its covariances.";
    static constexpr auto fields = std::tuple{
        field( "frame", &T::frame, "GCRF or ITRF (eqs. (1), (2)); none: each segment's own." ).optional(),
        field( "itrf_name", &T::itrf_name, "REF_FRAME of a segment mapped to the Earth-fixed frame." ).optional(),
        field( "step", &T::step, "Time tags on whole multiples of it; none: the ephemeris's own.", units::time )
            .optional(),
        field( "covariance", &T::covariance, "The covariances between the tags written (eqs. (3), (4)), or none." )
            .optional(),
        field( "window", &T::window, "A window narrower than the ephemeris." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::OpmSpacecraftDescription >
{
    using T = lunorbit::products::OpmSpacecraftDescription;
    static constexpr std::string_view name = "OpmSpacecraft";
    static constexpr std::string_view doc = "The OPM's spacecraft parameters: those given are written.";
    static constexpr auto fields = std::tuple{
        field( "mass", &T::mass, "MASS.", units::mass ).optional(),
        field( "drag_area", &T::drag_area, "DRAG_AREA.", units::area ).optional(),
        field( "drag_coefficient", &T::drag_coefficient, "DRAG_COEFF." ),
        field( "srp_area", &T::srp_area, "SOLAR_RAD_AREA.", units::area ).optional(),
        field( "srp_coefficient", &T::srp_coefficient, "SOLAR_RAD_COEFF." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::OpmManoeuvreDescription >
{
    using T = lunorbit::products::OpmManoeuvreDescription;
    static constexpr std::string_view name = "OpmManoeuvre";
    static constexpr std::string_view doc =
        "An impulsive manoeuvre written into the OPM (MAN_DURATION 0, MAN_REF_FRAME RTN): the velocity change in the "
        "orbit's RTN axes and the mass change, which the standard wants of every manoeuvre.";
    static constexpr auto fields = std::tuple{
        field( "epoch", &T::epoch, "MAN_EPOCH_IGNITION." ),
        field( "radial", &T::radial, "MAN_DV_1.", units::velocity ).optional(),
        field( "along_track", &T::along_track, "MAN_DV_2.", units::velocity ).optional(),
        field( "cross_track", &T::cross_track, "MAN_DV_3.", units::velocity ).optional(),
        field( "delta_mass", &T::delta_mass, "MAN_DELTA_MASS: the mass change of the burn, negative.", units::mass ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::OpmDescription >
{
    using T = lunorbit::products::OpmDescription;
    static constexpr std::string_view name = "Opm";
    static constexpr std::string_view doc =
        "A state of the ephemeris as a CCSDS Orbit Parameter Message (spec 0025, 'The OPM').";
    static constexpr auto fields = std::tuple{
        field( "epoch", &T::epoch, "The state's epoch, inside the ephemeris." ),
        field( "frame", &T::frame, "GCRF or ITRF (eqs. (1), (2)); none: the ephemeris's." ).optional(),
        field( "itrf_name", &T::itrf_name, "REF_FRAME of a state mapped to the Earth-fixed frame." ).optional(),
        field(
            "gm", &T::gm, "The centre's GM: the osculating Keplerian elements are written with it (eq. (5)).",
            units::gravitational_parameter )
            .optional(),
        field( "covariance", &T::covariance, "The covariance the ephemeris has at the epoch, if it has one." )
            .optional(),
        field( "spacecraft", &T::spacecraft, "The spacecraft parameters." ),
        field(
            "manoeuvres", &T::manoeuvres,
            "Impulsive manoeuvres as the OPM's manoeuvre parameters, their epochs increasing; with one, "
            "spacecraft.mass must be given." )
            .optional(),
        field( "comments", &T::comments, "Comment lines of the OPM's header, after lunorbit's own." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::EphemerisProductsDescription >
{
    using T = lunorbit::products::EphemerisProductsDescription;
    static constexpr std::string_view name = "EphemerisProducts";
    static constexpr std::string_view doc = "The products and where they go.";
    static constexpr auto fields = std::tuple{
        field( "directory", &T::directory, "Relative to the directory of the description; created if missing." )
            .optional(),
        field( "document", &T::document, "The document (JSON)." ).optional(),
        field( "oem", &T::oem, "The ephemeris written (CCSDS OEM), with `oem`." ).optional(),
        field( "opm", &T::opm, "The state (CCSDS OPM), with `opm`." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::EphemerisDescription >
{
    using T = lunorbit::products::EphemerisDescription;
    static constexpr std::string_view name = "Ephemeris";
    static constexpr std::string_view kind = "ephemeris";
    static constexpr std::string_view doc =
        "An ephemeris converted and a state of it as an OPM (spec 0025): at least one of `oem` and `opm`.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "A name, in the document." ).optional(),
        field( "orbit", &T::orbit, "The orbit." ),
        field( "earth_orientation", &T::earth_orientation, "ITRF to ICRF (spec 0011): where a frame changes." ),
        field( "originator", &T::originator, "ORIGINATOR of what is written; none: the ephemeris's." ).optional(),
        field( "oem", &T::oem, "The ephemeris written again; none: none." ),
        field( "opm", &T::opm, "A state as an OPM; none: none." ),
        field( "products", &T::products, "The products." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::ConvertedOemRecord >
{
    using T = lunorbit::products::ConvertedOemRecord;
    static constexpr std::string_view name = "ConvertedOemRecord";
    static constexpr std::string_view doc = "The ephemeris written.";
    static constexpr auto fields = std::tuple{
        field( "frame", &T::frame, "REF_FRAME of its first segment." ),
        field( "step", &T::step, "The step asked for [s]; 0: the ephemeris's own time tags." ),
        field( "segments", &T::segments, "Its segments." ),
        field( "states", &T::states, "Its states." ),
        field( "covariances", &T::covariances, "Its covariances." ),
        field( "start", &T::start, "Its first time tag (UTC)." ),
        field( "end", &T::end, "Its last time tag (UTC)." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::OpmRecord >
{
    using T = lunorbit::products::OpmRecord;
    static constexpr std::string_view name = "OpmRecord";
    static constexpr std::string_view doc = "The OPM written.";
    static constexpr auto fields = std::tuple{
        field( "epoch", &T::epoch, "The state's epoch (UTC)." ),
        field( "frame", &T::frame, "REF_FRAME." ),
        field( "elements", &T::elements, "Whether it has the osculating Keplerian elements." ),
        field( "covariance", &T::covariance, "Whether it has a covariance: the ephemeris has one at the epoch." ),
        field( "manoeuvres", &T::manoeuvres, "The manoeuvres it gives." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::EphemerisProductsRecord >
{
    using T = lunorbit::products::EphemerisProductsRecord;
    static constexpr std::string_view name = "EphemerisProductsRecord";
    static constexpr std::string_view doc = "The products written.";
    static constexpr auto fields = std::tuple{
        field( "document", &T::document, "The document." ),
        field( "oem", &T::oem, "The ephemeris; empty: none." ).optional(),
        field( "opm", &T::opm, "The OPM; empty: none." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::products::EphemerisDocument >
{
    using T = lunorbit::products::EphemerisDocument;
    static constexpr std::string_view name = "EphemerisDocument";
    static constexpr std::string_view kind = "ephemeris_result";
    static constexpr std::string_view doc = "What `lunorbit-ephemeris` wrote (spec 0025, 'The file contract').";
    static constexpr auto fields = std::tuple{
        field( "engine_version", &T::engine_version, "The lunorbit that made it." ),
        field( "name", &T::name, "The description's name." ).optional(),
        field( "created", &T::created, "When (UTC)." ),
        field( "inputs", &T::inputs, "The input files with their checksums." ),
        field( "orbit", &T::orbit, "The orbit." ),
        field( "oem", &T::oem, "The ephemeris written; none: none asked for." ),
        field( "opm", &T::opm, "The OPM written; none: none asked for." ),
        field( "products", &T::products, "The products." ),
        field( "seconds", &T::seconds, "Wall-clock time [s]." ),
    };
};

namespace lunorbit::products
{

// A description from YAML text; `file` names it in errors.
[[nodiscard]] std::expected< EphemerisDescription, Error > read_ephemeris(
    std::string_view yaml, config::ReadContext& context );

[[nodiscard]] std::expected< EphemerisDescription, Error > read_ephemeris(
    std::string_view yaml, std::string_view file = {} );

// Block-style YAML that read_ephemeris reads back to the same description.
[[nodiscard]] std::string write_ephemeris( const EphemerisDescription& description );

[[nodiscard]] std::string ephemeris_schema();

// The document as JSON, and back.
[[nodiscard]] std::string write_ephemeris_result( const EphemerisDocument& document );

[[nodiscard]] std::expected< EphemerisDocument, Error > read_ephemeris_result(
    std::string_view json, std::string_view file = {} );

[[nodiscard]] std::string ephemeris_result_schema();

} // namespace lunorbit::products

// The result documents' writer compiled once (ADR-0033; the Python module writes them as mappings).
extern template lunorbit::config::Node lunorbit::config::write_document(
    const lunorbit::products::EphemerisDocument&, int, const lunorbit::config::TextsRead* );
