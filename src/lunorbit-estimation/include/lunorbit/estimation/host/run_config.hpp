// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Run descriptions and result documents (spec 0018, "The run description", "The result document"), tier H: the
// types, their field tables (spec 0007; the YAML or JSON reader and writer, the JSON Schema and the Python classes
// come from them), read_run / write_run / run_schema, read_result / result_schema and read_error / error_schema. Epochs
// of the description are in GPS time, the fixes' scale; the document's are written in their own scales.
#include <cstdint>
#include <expected>
#include <filesystem>
#include <optional>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <variant>
#include <vector>

#include "lunorbit/estimation/host/fixes.hpp"
#include "lunorbit/estimation/host/od.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/emit.hpp"
#include "lunorbit/host/config/schema.hpp"
#include "lunorbit/host/config/units.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/time_frames/host/config.hpp"

namespace lunorbit::estimation
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them

// --- The run description ------------------------------------------------------------------------------------------

// A state in ICRF: a position [km] and a velocity [km/s].
struct StateDescription
{
    double x{ 0.0 };
    double y{ 0.0 };
    double z{ 0.0 };
    double vx{ 0.0 };
    double vy{ 0.0 };
    double vz{ 0.0 };
};

struct ArcDescription
{
    Gps start{};
    Gps end{};
};

// Segments by a length (spec 0015's segment_boundaries) or by explicit boundaries inside the arc.
struct SegmentsDescription
{
    double length{ 0.0 }; // [s]; 0: boundaries
    std::vector< Gps > boundaries{};
    std::int32_t min_fixes{ 1 }; // boundaries are merged until every segment has this many fixes
};

struct FixesDescription
{
    std::vector< std::filesystem::path > files{};
    std::string satellite{}; // SP3 files only
    double step{ 0.0 };      // [s]; 0: every fix
    double sigma_r{ 0.0 };   // [km]
    double sigma_v{ 0.0 };   // [km/s]
    bool use_velocities{ false };
};

struct RtnDescription
{
    double radial{ 0.0 }; // [km]
    double along_track{ 0.0 };
    double cross_track{ 0.0 };
};

struct AntennaDescription
{
    double radial{ 0.0 }; // [km]
    double along_track{ 0.0 };
    double cross_track{ 0.0 };
    std::string estimated{}; // letters of RTN
    std::optional< RtnDescription > sigma{};
};

struct Dop853Description
{
    double rtol{ 1e-12 };
    double atol{ 1e-12 };
};

struct StormerCowellDescription
{
    double step{ 0.0 }; // [s]; 0: the step rule
    std::int32_t order{ 10 };
};

using IntegratorDescription = std::variant< Dop853Description, StormerCowellDescription >;

struct SettingsDescription
{
    IntegratorDescription integrator{ Dop853Description{} };
    std::int32_t max_iterations{ 10 };
    double epsilon{ 1e-2 };
    double edit{ 4.0 };
    std::int32_t edit_iterations{ 3 }; // spec 0015 revision 8
    double edit_cap{ 0.1 };            // spec 0015 revision 8
};

struct NamedValue
{
    std::string name{};
    double value{ 0.0 };
};

struct NamedSigma
{
    std::string name{};
    double sigma{ 0.0 };
};

// A consider parameter of the prediction (spec 0017 (4)): its standard deviation, or (revision 2) a share of its
// value in the prediction.
struct ConsiderDescription
{
    std::string name{};
    double sigma{ 0.0 };
    double relative{ 0.0 };
};

struct PredictionDescription
{
    double duration{ 0.0 };      // [s] after `from`
    std::optional< Gps > from{}; // none: the arc's end
    std::vector< NamedValue > values{};
    std::vector< ConsiderDescription > consider{};
    double mean_over{ 6.0 * 3600.0 }; // [s]
    double covariance_scale{ 1.0 };
};

struct OemDescription
{
    std::filesystem::path file{};
    std::string object_name{};
    std::string object_id{ "UNKNOWN" };
    std::string originator{};
    std::string time_system{ "UTC" };
    double step{ 60.0 }; // [s]
    std::int32_t covariance_every{ 5 };
    std::string frame{ "GCRF" };
    std::string covariance_frame{ "RTN" };
    std::int32_t interpolation_degree{ 8 };
    std::optional< Gps > start{};
    std::optional< Gps > stop{};
    double start_before_end{ 0.0 }; // [s]: the first tag this long before the arc's end; 0: none
    std::vector< std::string > comments{};
};

// Three velocities in the orbit's RTN axes [km/s], or for a manoeuvre in ICRF (spec 0027) its x, y, z.
struct RtnVelocityDescription
{
    double radial{ 0.0 };
    double along_track{ 0.0 };
    double cross_track{ 0.0 };
    double x{ 0.0 };
    double y{ 0.0 };
    double z{ 0.0 };
};

// Spec 0027: a finite burn's thrust [kN] in the orbit's RTN axes, or in ICRF (x, y, z).
struct ThrustVectorDescription
{
    double radial{ 0.0 };
    double along_track{ 0.0 };
    double cross_track{ 0.0 };
    double x{ 0.0 };
    double y{ 0.0 };
    double z{ 0.0 };
};

// Spec 0027: one level of a finite burn's thrust profile, until a time after the burn's start [s]; 0: the burn's end
// (the last step only).
struct ProfileStepDescription
{
    double until{ 0.0 };
    double level{ 1.0 };
};

// Spec 0027: an a priori of the velocity change a finite burn executed [km/s], with its standard deviation.
struct DeltaVDescription
{
    double value{ 0.0 };
    double sigma{ 0.0 };
};

// A manoeuvre (spec 0019): at a GPS epoch inside the arc, estimated from these values as the initial and a priori
// values, or applied as given; after the arc's end, planned, applied in the prediction. Impulsive: dv in RTN, or in
// ICRF with frame "icrf" (spec 0027, wheel off-loading); its mass change, eqs. (3), (4): delta_mass or
// specific_impulse. Finite with a duration (spec 0027): the thrust of the spacecraft's thruster in the frame over
// [epoch, epoch + duration], with an optional profile and an a priori of the dv executed.
struct ManoeuvreDescription
{
    Gps epoch{};
    std::string frame{ "rtn" }; // rtn or icrf
    double radial{ 0.0 };       // [km/s]
    double along_track{ 0.0 };
    double cross_track{ 0.0 };
    double x{ 0.0 }; // [km/s], frame icrf
    double y{ 0.0 };
    double z{ 0.0 };
    std::optional< RtnVelocityDescription > sigma{};
    bool estimated{ true };
    double delta_mass{ 0.0 };                                // [kg], negative; 0: none
    double specific_impulse{ 0.0 };                          // [s]; 0: none
    double duration{ 0.0 };                                  // [s]; positive: a finite burn (spec 0027)
    std::string thruster{};                                  // the spacecraft's thruster of a finite burn
    std::optional< ThrustVectorDescription > thrust{};       // [kN]
    std::optional< ThrustVectorDescription > thrust_sigma{}; // [kN]; none: none, or from delta_v
    std::vector< ProfileStepDescription > profile{};         // none: level 1 throughout
    std::optional< DeltaVDescription > delta_v{};
};

// The previous run's products as this run's start and a priori (spec 0018, "previous").
struct PreviousDescription
{
    std::filesystem::path result{};
    bool x0{ true };
    bool covariance{ false };
    std::vector< std::string > parameters{};
    bool antenna{ false };
};

struct ProductsDescription
{
    std::filesystem::path directory{ "." };
    std::filesystem::path result{ "result.json" };
    std::filesystem::path residuals{ "residuals.csv" }; // empty: none
    std::optional< OemDescription > oem{};
};

struct RunDescription
{
    std::string name{};
    std::filesystem::path model{};
    ArcDescription arc{};
    std::optional< SegmentsDescription > segments{};
    FixesDescription fixes{};
    std::optional< StateDescription > x0{};
    std::optional< StateDescription > x0_sigma{};
    std::vector< Estimated > estimated{};
    std::optional< AntennaDescription > antenna{};
    std::vector< ManoeuvreDescription > manoeuvres{};
    std::optional< PreviousDescription > previous{};
    SettingsDescription settings{};
    std::optional< PredictionDescription > prediction{};
    ProductsDescription products{};
};

// --- The result document ------------------------------------------------------------------------------------------

struct InputRecord
{
    std::string role{};
    std::filesystem::path path{};
    std::string sha256{};
};

struct ArcRecord
{
    Gps start{};
    Gps end{};
    Tdb t0{};
    Tdb t1{};
    std::vector< Tdb > boundaries{};
    std::int32_t segments{ 1 };
};

struct FixesRecord
{
    std::int32_t count{ 0 };
    std::int32_t used{ 0 };
    std::int32_t edited{ 0 };
    double sigma_r{ 0.0 };
    double sigma_v{ 0.0 };
    bool use_velocities{ false };
    Gps first{};
    Gps last{};
    double largest_gap{ 0.0 }; // [s]
};

struct PreviousRecord
{
    std::filesystem::path result{};
    std::filesystem::path oem{};
    bool x0{ false };
    bool covariance{ false };
    std::vector< std::string > parameters{};
    bool antenna{ false };
};

struct ParameterRecord
{
    std::string name{};
    std::vector< double > values{};
    std::vector< std::int32_t > first_segment{}; // spec 0015 (4a): the first segment of each value; none: no steps
};

struct AntennaRecord
{
    double radial{ 0.0 };
    double along_track{ 0.0 };
    double cross_track{ 0.0 };
    std::string estimated{};
};

struct EstimateRecord
{
    std::vector< std::string > columns{};
    std::vector< double > q{};
    std::vector< double > sigma{};
    std::vector< std::vector< double > > covariance{};
    std::vector< double > x0{};
    std::vector< double > x0_initial{}; // the initial and a priori state
    std::vector< ParameterRecord > parameters{};
    AntennaRecord antenna{};
};

struct ManoeuvreRecord
{
    Tdb epoch{};
    std::string frame{ "rtn" };           // rtn or icrf (spec 0027)
    std::vector< double > delta_v{};      // in the frame [km/s]
    std::vector< double > sigma{};        // formal [km/s]; 0 when applied as given
    std::vector< double > significance{}; // |dv| / sigma per component
    bool estimated{ true };
    bool planned{ false };    // after the arc's end: applied in the prediction, sigma as given
    double delta_mass{ 0.0 }; // [kg]; with mass, where the run models a mass change (spec 0019 (3), (4))
    double mass{ 0.0 };       // [kg], after the burn
};

// Spec 0027: a finite burn as estimated, applied or planned.
struct FiniteBurnRecord
{
    Tdb start{};
    Tdb end{};
    std::string thruster{};
    std::string frame{ "rtn" };
    std::vector< double > thrust{};       // [kN] in the frame, at level 1
    std::vector< double > sigma{};        // formal [kN]; 0 when applied as given
    std::vector< double > significance{}; // |F| / sigma per component
    bool estimated{ true };
    bool planned{ false };
    double mass_before{ 0.0 }; // [kg]
    double mass_after{ 0.0 };  // [kg]
    double propellant{ 0.0 };  // [kg]
    double delta_v{ 0.0 };     // [km/s], the rocket equation
    // Spec 0027 (8), (9): the part of the burn this run holds, in its arc and its prediction; the masses, the
    // propellant and the velocity change are of that part.
    Tdb part_start{};
    Tdb part_end{};
    bool continued{ false }; // its part after the arc's end predicted with the arc's estimate
};

struct SegmentRecord
{
    Tdb start{};
    Tdb end{};
    std::int32_t fixes{ 0 };
    std::vector< double > residual_rms_rtn{};
    std::vector< double > residual_mean_rtn{};
};

struct IterationRecord
{
    double rms{ 0.0 };
    std::int32_t edited{ 0 };
    double step{ 0.0 };
};

struct StatisticsRecord
{
    double rms{ 0.0 };
    std::optional< double > variance_factor{};
    std::int32_t measurements{ 0 };
    std::int32_t iterations{ 0 };
    bool converged{ true }; // spec 0015 revision 8
    std::optional< double > edit_threshold{};
    std::vector< IterationRecord > history{};
    std::vector< double > residual_rms_rtn{};
    std::vector< double > residual_mean_rtn{};
    std::vector< SegmentRecord > segments{}; // spec 0019, "Detection"
};

struct PredictionRecord
{
    Tdb from{};
    Tdb to{};
    std::vector< NamedValue > parameters{};
    double covariance_scale{ 1.0 };
    std::vector< NamedSigma > consider{};
    double mass_end{ 0.0 }; // [kg] at `to`, where the run models the mass (spec 0027); 0: none
};

struct ProductsRecord
{
    std::filesystem::path result{};
    std::filesystem::path residuals{};
    std::filesystem::path oem{};
};

struct RunDocument
{
    std::string engine_version{};
    std::string name{};
    std::string created{};
    std::vector< InputRecord > inputs{};
    ArcRecord arc{};
    FixesRecord fixes{};
    EstimateRecord estimate{};
    StatisticsRecord statistics{};
    std::optional< PredictionRecord > prediction{};
    std::vector< ManoeuvreRecord > manoeuvres{};
    std::vector< FiniteBurnRecord > burns{}; // spec 0027
    std::optional< PreviousRecord > previous{};
    ProductsRecord products{};
    double seconds{ 0.0 };
};

// What a failed run leaves (spec 0018, "The error document"): the stage at which it stopped and the lunorbit::Error.
struct RunErrorDocument
{
    std::string engine_version{};
    std::string name{};
    std::string created{};
    std::string stage{};
    std::string component{};
    std::string message{};
    std::string path{};
    std::string source{};
    std::string text{};
};

// NOLINTEND(readability-redundant-member-init)

inline constexpr int run_schema_version = 1;
inline constexpr int result_schema_version = 1;
inline constexpr int error_schema_version = 1;

} // namespace lunorbit::estimation

// --- Field tables ---------------------------------------------------------------------------------------------------

template<>
struct lunorbit::config::Describe< lunorbit::estimation::StateDescription >
{
    using T = lunorbit::estimation::StateDescription;
    static constexpr std::string_view name = "State";
    static constexpr std::string_view doc = "A state in ICRF: the position and the velocity.";
    static constexpr auto fields = std::tuple{
        field( "x", &T::x, "Position, x.", units::length ),     field( "y", &T::y, "Position, y.", units::length ),
        field( "z", &T::z, "Position, z.", units::length ),     field( "vx", &T::vx, "Velocity, x.", units::velocity ),
        field( "vy", &T::vy, "Velocity, y.", units::velocity ), field( "vz", &T::vz, "Velocity, z.", units::velocity ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::ArcDescription >
{
    using T = lunorbit::estimation::ArcDescription;
    static constexpr std::string_view name = "Arc";
    static constexpr std::string_view doc = "The arc, in GPS time.";
    static constexpr auto fields = std::tuple{
        field( "start", &T::start, "First epoch; t0 is its TDB epoch." ),
        field( "end", &T::end, "Last epoch; t1 is its TDB epoch." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::SegmentsDescription >
{
    using T = lunorbit::estimation::SegmentsDescription;
    static constexpr std::string_view name = "Segments";
    static constexpr std::string_view doc =
        "The arc's segments (spec 0014): by a length from the start (a last segment shorter than half the length "
        "joins the one before it), or by boundaries.";
    static constexpr auto fields = std::tuple{
        field( "length", &T::length, "Segment length; 0: boundaries.", units::time ).optional(),
        field( "boundaries", &T::boundaries, "Interior boundaries, increasing, inside the arc (GPS)." ).optional(),
        field(
            "min_fixes", &T::min_fixes,
            "Boundaries are removed, each segment merged into the one before it, until every segment has this many "
            "fixes." )
            .optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::FixesDescription >
{
    using T = lunorbit::estimation::FixesDescription;
    static constexpr std::string_view name = "Fixes";
    static constexpr std::string_view doc = "The navigation fixes: files, sampling and weighting.";
    static constexpr auto fields = std::tuple{
        field(
            "files", &T::files,
            "SP3 files (with `satellite`) or fixes files (spec 0018), all of one kind, in time order; relative "
            "paths resolve against the directory of the run file." ),
        field( "satellite", &T::satellite, "The satellite's ID in the SP3 files, such as L47." ).optional(),
        field(
            "step", &T::step,
            "Sampling: a fix is kept when its GPS seconds from 2000-01-01T00:00:00 GPS are a whole multiple of "
            "the step, to a millisecond; 0: every fix.",
            units::time )
            .optional(),
        field( "sigma_r", &T::sigma_r, "Standard deviation of the positions, per axis.", units::length ),
        field(
            "sigma_v", &T::sigma_v, "Standard deviation of the velocities, per axis; needed with use_velocities.",
            units::velocity )
            .optional(),
        field( "use_velocities", &T::use_velocities, "Fit the velocities as well as the positions." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::RtnDescription >
{
    using T = lunorbit::estimation::RtnDescription;
    static constexpr std::string_view name = "Rtn";
    static constexpr std::string_view doc = "Three lengths in the orbit's radial, along-track and cross-track axes.";
    static constexpr auto fields = std::tuple{
        field( "radial", &T::radial, "Radial.", units::length ),
        field( "along_track", &T::along_track, "Along-track.", units::length ),
        field( "cross_track", &T::cross_track, "Cross-track.", units::length ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::AntennaDescription >
{
    using T = lunorbit::estimation::AntennaDescription;
    static constexpr std::string_view name = "Antenna";
    static constexpr std::string_view doc =
        "The fixes' offset from the centre of mass in the orbit's RTN axes (spec 0015 (2a)): known, or estimated "
        "from these values as the initial and a priori values.";
    static constexpr auto fields = std::tuple{
        field( "radial", &T::radial, "Radial offset.", units::length ),
        field(
            "along_track", &T::along_track, "Along-track offset (barely observable: known, or with a sigma).",
            units::length ),
        field( "cross_track", &T::cross_track, "Cross-track offset.", units::length ),
        field( "estimated", &T::estimated, "The components estimated, as letters of RTN, such as RN." ).optional(),
        field( "sigma", &T::sigma, "A priori standard deviations of the estimated components; 0: none." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::Dop853Description >
{
    using T = lunorbit::estimation::Dop853Description;
    static constexpr std::string_view name = "Dop853";
    static constexpr std::string_view doc = "DOP853 (spec 0003) with relative and absolute tolerances.";
    static constexpr std::string_view tag = "dop853";
    static constexpr auto fields = std::tuple{
        field( "rtol", &T::rtol, "Relative tolerance." ).optional(),
        field( "atol", &T::atol, "Absolute tolerance." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::StormerCowellDescription >
{
    using T = lunorbit::estimation::StormerCowellDescription;
    static constexpr std::string_view name = "StormerCowell";
    static constexpr std::string_view doc = "Stormer-Cowell at a fixed step (spec 0013).";
    static constexpr std::string_view tag = "stormer_cowell";
    static constexpr auto fields = std::tuple{
        field( "step", &T::step, "The step; 0: the step rule.", units::time ).optional(),
        field( "order", &T::order, "The order." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::SettingsDescription >
{
    using T = lunorbit::estimation::SettingsDescription;
    static constexpr std::string_view name = "Settings";
    static constexpr std::string_view doc = "The estimator's settings (spec 0015).";
    static constexpr auto fields = std::tuple{
        field( "integrator", &T::integrator, "The integrator." ).optional(),
        field(
            "max_iterations", &T::max_iterations,
            "Gauss-Newton iterations; beyond them the last is the result, not converged (spec 0015 revision 8)." )
            .optional(),
        field( "epsilon", &T::epsilon, "Convergence: the largest step in formal standard deviations." ).optional(),
        field( "edit", &T::edit, "Editing threshold k (spec 0015 (8)); 0: no editing." ).optional(),
        field(
            "edit_iterations", &T::edit_iterations,
            "Linearisations after the first that decide the edits; then they are frozen (spec 0015 revision 8)." )
            .optional(),
        field(
            "edit_cap", &T::edit_cap,
            "The largest share of the fixes edited, those with the largest residuals; 0: no cap (spec 0015 "
            "revision 8)." )
            .optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::NamedValue >
{
    using T = lunorbit::estimation::NamedValue;
    static constexpr std::string_view name = "NamedValue";
    static constexpr std::string_view doc = "A model parameter's value, by name, in the parameter's own unit.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "The parameter." ),
        field( "value", &T::value, "Its value." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::NamedSigma >
{
    using T = lunorbit::estimation::NamedSigma;
    static constexpr std::string_view name = "NamedSigma";
    static constexpr std::string_view doc = "A model parameter's standard deviation, by name, in its own unit.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "The parameter." ),
        field( "sigma", &T::sigma, "Its standard deviation." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::ConsiderDescription >
{
    using T = lunorbit::estimation::ConsiderDescription;
    static constexpr std::string_view name = "Consider";
    static constexpr std::string_view doc =
        "A consider parameter of the prediction (spec 0017 (4)): its standard deviation in its own unit, or a share "
        "of its value in the prediction (revision 2).";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "The parameter." ),
        field( "sigma", &T::sigma, "Its standard deviation." ).optional(),
        field(
            "relative", &T::relative,
            "Its standard deviation as a share of its value in the prediction (0.075: 7.5 %); in place of sigma." )
            .optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::Estimated >
{
    using T = lunorbit::estimation::Estimated;
    static constexpr std::string_view name = "Estimated";
    static constexpr std::string_view doc =
        "A model parameter to estimate: one value for the arc, or one per segment; its initial value is also its a "
        "priori value.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "The parameter." ),
        field( "per_segment", &T::per_segment, "One value per segment." ).optional(),
        field( "value", &T::value, "Initial and a priori value; none: the model's nominal value." ),
        field( "sigma", &T::sigma, "A priori standard deviation, in the parameter's unit; 0: none." ).optional(),
        field(
            "step", &T::step,
            "With per_segment: one value per step of this length from the arc's start, for the segments whose "
            "middle the step holds (spec 0015 (4a)); none: one value per segment.",
            units::time )
            .optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::PredictionDescription >
{
    using T = lunorbit::estimation::PredictionDescription;
    static constexpr std::string_view name = "Prediction";
    static constexpr std::string_view doc = "The prediction past the arc and its covariance (spec 0017).";
    static constexpr auto fields = std::tuple{
        field( "duration", &T::duration, "How far past `from` the prediction runs.", units::time ),
        field( "from", &T::from, "Where it starts, inside the arc (GPS); none: the arc's end." ),
        field( "values", &T::values, "Parameters given for the prediction (spec 0017 (3))." ).optional(),
        field( "consider", &T::consider, "Consider parameters: standard deviations, not estimated (spec 0017 (4))." )
            .optional(),
        field(
            "mean_over", &T::mean_over,
            "A parameter estimated per segment: the mean over the segments of this time before `from`.", units::time )
            .optional(),
        field( "covariance_scale", &T::covariance_scale, "k: the formal covariance times k squared." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::OemDescription >
{
    using T = lunorbit::estimation::OemDescription;
    static constexpr std::string_view name = "OemProduct";
    static constexpr std::string_view doc = "The ephemeris as a CCSDS OEM (spec 0017, 'The product').";
    static constexpr auto fields = std::tuple{
        field( "file", &T::file, "The file, in the products' directory." ),
        field( "object_name", &T::object_name, "OBJECT_NAME." ),
        field( "object_id", &T::object_id, "OBJECT_ID, such as the international designator." ).optional(),
        field( "originator", &T::originator, "ORIGINATOR." ),
        field( "time_system", &T::time_system, "UTC, TAI, TT, GPS or TDB." ).optional(),
        field( "step", &T::step, "Time tags every step, on whole multiples of it.", units::time ).optional(),
        field( "covariance_every", &T::covariance_every, "A covariance at every n-th tag; 0: none." ).optional(),
        field( "frame", &T::frame, "GCRF or ITRF." ).optional(),
        field( "covariance_frame", &T::covariance_frame, "RTN or REF_FRAME." ).optional(),
        field( "interpolation_degree", &T::interpolation_degree, "LAGRANGE interpolation degree; 0: none." ).optional(),
        field( "start", &T::start, "First tag (GPS); none: the prediction's start, or the arc's." ),
        field( "stop", &T::stop, "Last tag (GPS); none: the prediction's end, or the arc's." ),
        field(
            "start_before_end", &T::start_before_end,
            "The first tag this long before the arc's end, inside the arc, so that a consecutive run finds its t0; "
            "not with `start`.",
            units::time )
            .optional(),
        field( "comments", &T::comments, "Comments in the metadata." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::RtnVelocityDescription >
{
    using T = lunorbit::estimation::RtnVelocityDescription;
    static constexpr std::string_view name = "RtnVelocity";
    static constexpr std::string_view doc =
        "Three velocities in the orbit's radial, along-track and cross-track axes; for a manoeuvre in ICRF (spec "
        "0027), x, y and z instead.";
    static constexpr auto fields = std::tuple{
        field( "radial", &T::radial, "Radial.", units::velocity ).optional(),
        field( "along_track", &T::along_track, "Along-track.", units::velocity ).optional(),
        field( "cross_track", &T::cross_track, "Cross-track.", units::velocity ).optional(),
        field( "x", &T::x, "ICRF x.", units::velocity ).optional(),
        field( "y", &T::y, "ICRF y.", units::velocity ).optional(),
        field( "z", &T::z, "ICRF z.", units::velocity ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::ThrustVectorDescription >
{
    using T = lunorbit::estimation::ThrustVectorDescription;
    static constexpr std::string_view name = "ThrustVector";
    static constexpr std::string_view doc =
        "A finite burn's thrust (spec 0027) in the orbit's radial, along-track and cross-track axes, or in ICRF (x, "
        "y, z), by the manoeuvre's frame.";
    static constexpr auto fields = std::tuple{
        field( "radial", &T::radial, "Radial.", units::force ).optional(),
        field( "along_track", &T::along_track, "Along-track.", units::force ).optional(),
        field( "cross_track", &T::cross_track, "Cross-track.", units::force ).optional(),
        field( "x", &T::x, "ICRF x.", units::force ).optional(),
        field( "y", &T::y, "ICRF y.", units::force ).optional(),
        field( "z", &T::z, "ICRF z.", units::force ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::ProfileStepDescription >
{
    using T = lunorbit::estimation::ProfileStepDescription;
    static constexpr std::string_view name = "ProfileStep";
    static constexpr std::string_view doc = "One level of a finite burn's thrust profile (spec 0027).";
    static constexpr auto fields = std::tuple{
        field(
            "until", &T::until, "Until this time after the burn's start; absent: the burn's end (the last step only).",
            units::time )
            .optional(),
        field( "level", &T::level, "The thrust's level, a share of the burn's thrust in [0, 1]." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::DeltaVDescription >
{
    using T = lunorbit::estimation::DeltaVDescription;
    static constexpr std::string_view name = "DeltaVPrior";
    static constexpr std::string_view doc =
        "An a priori of the velocity change a finite burn executed (spec 0027): its thrust's magnitude by the rocket "
        "equation, the direction as given.";
    static constexpr auto fields = std::tuple{
        field( "value", &T::value, "The velocity change.", units::velocity ),
        field( "sigma", &T::sigma, "Its standard deviation.", units::velocity ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::ManoeuvreDescription >
{
    using T = lunorbit::estimation::ManoeuvreDescription;
    static constexpr std::string_view name = "Manoeuvre";
    static constexpr std::string_view doc =
        "A manoeuvre (spec 0019) at an epoch inside the arc, estimated from these values as the initial and a priori "
        "values, or applied as given; after the arc's end, planned, applied in the prediction. Impulsive: the "
        "velocity change in the orbit's RTN axes, or in ICRF (x, y, z) with frame icrf; its mass change is "
        "delta_mass or comes from specific_impulse, with neither the mass stays. Finite, with a duration (spec "
        "0027): the thrust of the spacecraft's thruster in the frame over the duration, with an optional profile of "
        "levels and an a priori of the velocity change executed; the propellant from the thruster's specific "
        "impulse.";
    static constexpr auto fields = std::tuple{
        field( "epoch", &T::epoch, "The epoch (GPS); of a finite burn, its start." ),
        field( "frame", &T::frame, "rtn (the default) or icrf (wheel off-loading)." ).optional(),
        field( "radial", &T::radial, "Radial component.", units::velocity ).optional(),
        field( "along_track", &T::along_track, "Along-track component.", units::velocity ).optional(),
        field( "cross_track", &T::cross_track, "Cross-track component.", units::velocity ).optional(),
        field( "x", &T::x, "ICRF x component (frame icrf).", units::velocity ).optional(),
        field( "y", &T::y, "ICRF y component.", units::velocity ).optional(),
        field( "z", &T::z, "ICRF z component.", units::velocity ).optional(),
        field( "sigma", &T::sigma, "A priori standard deviations of the components; none: none." ),
        field( "estimated", &T::estimated, "Estimated (true) or applied as given." ).optional(),
        field(
            "delta_mass", &T::delta_mass,
            "The mass change of the burn, negative: the propellant spent as reported (spec 0019 (3)).", units::mass )
            .optional(),
        field(
            "specific_impulse", &T::specific_impulse,
            "The thruster's specific impulse: the mass change by the rocket equation from the burn's own velocity "
            "change, the estimated one where it is estimated (spec 0019 (4)).",
            units::time )
            .optional(),
        field( "duration", &T::duration, "A finite burn's duration (spec 0027); absent: an impulse.", units::time )
            .optional(),
        field( "thruster", &T::thruster, "A finite burn's thruster, one of the model's spacecraft's." ).optional(),
        field( "thrust", &T::thrust, "A finite burn's thrust in the frame, at level 1." ),
        field(
            "thrust_sigma", &T::thrust_sigma,
            "A priori standard deviations of the thrust's components; none: from delta_v, or none." ),
        field( "profile", &T::profile, "The thrust's levels over the burn; none: level 1 throughout." ).optional(),
        field( "delta_v", &T::delta_v, "An a priori of the velocity change executed." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::PreviousDescription >
{
    using T = lunorbit::estimation::PreviousDescription;
    static constexpr std::string_view name = "Previous";
    static constexpr std::string_view doc =
        "The previous run's products as this run's start and a priori (spec 0018): its result document, whose OEM "
        "(GCRF, with a covariance) must cover this run's t0.";
    static constexpr auto fields = std::tuple{
        field( "result", &T::result, "The previous result document; relative to the directory of the run file." ),
        field( "x0", &T::x0, "x0 from the previous OEM at t0." ).optional(),
        field( "covariance", &T::covariance, "The a priori covariance of x0 from the OEM's covariance nearest to t0." )
            .optional(),
        field(
            "parameters", &T::parameters,
            "Estimated parameters whose initial and a priori value is the previous estimate (the last segment's)." )
            .optional(),
        field( "antenna", &T::antenna, "The offset's values from the previous estimate." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::ProductsDescription >
{
    using T = lunorbit::estimation::ProductsDescription;
    static constexpr std::string_view name = "Products";
    static constexpr std::string_view doc = "The products and where they go.";
    static constexpr auto fields = std::tuple{
        field( "directory", &T::directory, "Relative to the directory of the run file; created if missing." )
            .optional(),
        field( "result", &T::result, "The result document (JSON)." ).optional(),
        field( "residuals", &T::residuals, "The residuals table; empty: none." ).optional(),
        field( "oem", &T::oem, "The ephemeris as an OEM." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::RunDescription >
{
    using T = lunorbit::estimation::RunDescription;
    static constexpr std::string_view name = "Run";
    static constexpr std::string_view kind = "run";
    static constexpr std::string_view doc =
        "An OD run (spec 0018): the model, the arc, the fixes, what is estimated, the products.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "A name, in the result." ).optional(),
        field( "model", &T::model, "The model file (spec 0007); its relative paths resolve against its directory." ),
        field( "arc", &T::arc, "The arc." ),
        field( "segments", &T::segments, "Segments; none: one." ),
        field( "fixes", &T::fixes, "The fixes." ),
        field( "x0", &T::x0, "The initial state at t0; none: from the fixes (spec 0015, 'Initial state')." ),
        field( "x0_sigma", &T::x0_sigma, "A priori standard deviations of x0; none: no a priori." ),
        field( "estimated", &T::estimated, "The model parameters to estimate; the others stay nominal." ).optional(),
        field( "antenna", &T::antenna, "The fixes' offset from the centre of mass." ),
        field( "manoeuvres", &T::manoeuvres, "Impulsive manoeuvres at epochs inside the arc (spec 0019)." ).optional(),
        field( "previous", &T::previous, "The previous run's products as the start and a priori." ),
        field( "settings", &T::settings, "The estimator's settings." ).optional(),
        field( "prediction", &T::prediction, "The prediction past the arc." ),
        field( "products", &T::products, "The products." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::InputRecord >
{
    using T = lunorbit::estimation::InputRecord;
    static constexpr std::string_view name = "Input";
    static constexpr std::string_view doc = "An input file with its checksum.";
    static constexpr auto fields = std::tuple{
        field( "role", &T::role, "run, model, fixes, ephemeris, precession_nutation, eop, space_weather, field." ),
        field( "path", &T::path, "As resolved." ),
        field( "sha256", &T::sha256, "SHA-256 of the file, hex." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::ArcRecord >
{
    using T = lunorbit::estimation::ArcRecord;
    static constexpr std::string_view name = "ArcRecord";
    static constexpr std::string_view doc = "The arc as run.";
    static constexpr auto fields = std::tuple{
        field( "start", &T::start, "GPS." ),
        field( "end", &T::end, "GPS." ),
        field( "t0", &T::t0, "TDB." ),
        field( "t1", &T::t1, "TDB." ),
        field( "boundaries", &T::boundaries, "Interior segment boundaries (TDB)." ).optional(),
        field( "segments", &T::segments, "Number of segments." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::FixesRecord >
{
    using T = lunorbit::estimation::FixesRecord;
    static constexpr std::string_view name = "FixesRecord";
    static constexpr std::string_view doc = "The fixes as used.";
    static constexpr auto fields = std::tuple{
        field( "count", &T::count, "In the arc, after sampling." ),
        field( "used", &T::used, "Fitted." ),
        field( "edited", &T::edited, "Edited out." ),
        field( "sigma_r", &T::sigma_r, "[km]" ),
        field( "sigma_v", &T::sigma_v, "[km/s]" ),
        field( "use_velocities", &T::use_velocities, "Velocities fitted." ),
        field( "first", &T::first, "The first fix (GPS)." ),
        field( "last", &T::last, "The last fix (GPS)." ),
        field( "largest_gap", &T::largest_gap, "The largest interval between consecutive fixes [s]." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::PreviousRecord >
{
    using T = lunorbit::estimation::PreviousRecord;
    static constexpr std::string_view name = "PreviousRecord";
    static constexpr std::string_view doc = "What was taken from the previous run.";
    static constexpr auto fields = std::tuple{
        field( "result", &T::result, "Its result document." ),
        field( "oem", &T::oem, "Its OEM." ),
        field( "x0", &T::x0, "x0 taken from the OEM." ),
        field( "covariance", &T::covariance, "The a priori covariance taken from the OEM." ),
        field( "parameters", &T::parameters, "Parameters whose values were taken." ).optional(),
        field( "antenna", &T::antenna, "The offset's values taken." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::ParameterRecord >
{
    using T = lunorbit::estimation::ParameterRecord;
    static constexpr std::string_view name = "ParameterRecord";
    static constexpr std::string_view doc =
        "An estimated parameter: one value, or one per segment, or one per step of its own.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "The parameter." ),
        field( "values", &T::values, "Its values." ),
        field(
            "first_segment", &T::first_segment,
            "For a parameter with steps of its own (spec 0015 (4a)): the first segment of each value." )
            .optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::AntennaRecord >
{
    using T = lunorbit::estimation::AntennaRecord;
    static constexpr std::string_view name = "AntennaRecord";
    static constexpr std::string_view doc = "The fixes' offset in RTN [km], estimated or known.";
    static constexpr auto fields = std::tuple{
        field( "radial", &T::radial, "[km]" ),
        field( "along_track", &T::along_track, "[km]" ),
        field( "cross_track", &T::cross_track, "[km]" ),
        field( "estimated", &T::estimated, "The components estimated, as letters of RTN." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::EstimateRecord >
{
    using T = lunorbit::estimation::EstimateRecord;
    static constexpr std::string_view name = "Estimate";
    static constexpr std::string_view doc = "The estimates (spec 0015): q with its covariance.";
    static constexpr auto fields = std::tuple{
        field( "columns", &T::columns, "The names of the columns of q." ),
        field( "q", &T::q, "The estimates." ),
        field( "sigma", &T::sigma, "Their formal standard deviations." ),
        field( "covariance", &T::covariance, "The formal covariance of q, by rows." ),
        field( "x0", &T::x0, "The state at t0 in ICRF [km, km/s]." ),
        field( "x0_initial", &T::x0_initial, "The initial and a priori state at t0 [km, km/s]." ),
        field( "parameters", &T::parameters, "The estimated parameters by name." ).optional(),
        field( "antenna", &T::antenna, "The fixes' offset." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::ManoeuvreRecord >
{
    using T = lunorbit::estimation::ManoeuvreRecord;
    static constexpr std::string_view name = "ManoeuvreRecord";
    static constexpr std::string_view doc = "A manoeuvre as estimated or applied (spec 0019).";
    static constexpr auto fields = std::tuple{
        field( "epoch", &T::epoch, "TDB." ),
        field( "frame", &T::frame, "rtn (the default) or icrf: the axes of delta_v (spec 0027)." ).optional(),
        field( "delta_v", &T::delta_v, "In the frame's axes [km/s]." ),
        field( "sigma", &T::sigma, "Formal standard deviations [km/s]; 0 when applied as given." ),
        field( "significance", &T::significance, "|delta_v| / sigma per component." ),
        field( "estimated", &T::estimated, "Estimated, or applied as given." ),
        field(
            "planned", &T::planned,
            "After the arc's end: applied in the prediction, with the sigma given as its uncertainty." )
            .optional(),
        field(
            "delta_mass", &T::delta_mass,
            "The mass change of the burn [kg], where the run models a mass change (spec 0019 (3), (4))." )
            .optional(),
        field( "mass", &T::mass, "The mass after the burn [kg], where the run models a mass change." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::FiniteBurnRecord >
{
    using T = lunorbit::estimation::FiniteBurnRecord;
    static constexpr std::string_view name = "FiniteBurnRecord";
    static constexpr std::string_view doc = "A finite burn as estimated, applied or planned (spec 0027).";
    static constexpr auto fields = std::tuple{
        field( "start", &T::start, "TDB: the burn's start, as described." ),
        field( "end", &T::end, "TDB: its end, as described." ),
        field( "thruster", &T::thruster, "The spacecraft's thruster." ),
        field( "frame", &T::frame, "rtn or icrf: the thrust's axes." ),
        field( "thrust", &T::thrust, "The thrust at level 1 [kN]." ),
        field( "sigma", &T::sigma, "Formal standard deviations [kN]; 0 when applied as given." ),
        field( "significance", &T::significance, "|thrust| / sigma per component." ),
        field( "estimated", &T::estimated, "Estimated, or applied as given." ),
        field( "planned", &T::planned, "After the arc's end: applied in the prediction." ).optional(),
        field( "mass_before", &T::mass_before, "The mass at the burn's start [kg]." ),
        field( "mass_after", &T::mass_after, "The mass at its end [kg]." ),
        field( "propellant", &T::propellant, "The propellant it spent [kg]." ),
        field( "delta_v", &T::delta_v, "Its velocity change by the rocket equation [km/s]." ),
        field(
            "part_start", &T::part_start,
            "TDB: where the part of the burn this run holds starts (the arc's start for a burn across it; spec 0027 "
            "(8)). The masses, the propellant and the velocity change are of that part." )
            .optional(),
        field(
            "part_end", &T::part_end,
            "TDB: where that part ends (the arc's end for a burn across it without a prediction, the prediction's "
            "end for one across that)." )
            .optional(),
        field(
            "continued", &T::continued,
            "Its part after the arc's end predicted with the thrust the arc determined (spec 0027 (9))." )
            .optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::SegmentRecord >
{
    using T = lunorbit::estimation::SegmentRecord;
    static constexpr std::string_view name = "SegmentRecord";
    static constexpr std::string_view doc = "The position residuals of the fixes used in one segment, RTN [km].";
    static constexpr auto fields = std::tuple{
        field( "start", &T::start, "TDB." ),
        field( "end", &T::end, "TDB." ),
        field( "fixes", &T::fixes, "Fixes used in the segment." ),
        field( "residual_rms_rtn", &T::residual_rms_rtn, "RMS [km]." ),
        field( "residual_mean_rtn", &T::residual_mean_rtn, "Mean [km]." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::IterationRecord >
{
    using T = lunorbit::estimation::IterationRecord;
    static constexpr std::string_view name = "Iteration";
    static constexpr std::string_view doc = "One Gauss-Newton iteration.";
    static constexpr auto fields = std::tuple{
        field( "rms", &T::rms, "Weighted RMS at its linearisation point." ),
        field( "edited", &T::edited, "Fixes edited there." ),
        field( "step", &T::step, "Its largest step in formal standard deviations." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::StatisticsRecord >
{
    using T = lunorbit::estimation::StatisticsRecord;
    static constexpr std::string_view name = "Statistics";
    static constexpr std::string_view doc = "The fit's statistics (spec 0015).";
    static constexpr auto fields = std::tuple{
        field( "rms", &T::rms, "Weighted RMS of the fitted components (1: as their sigma)." ),
        field( "variance_factor", &T::variance_factor, "J( q ) / ( m - n + n_a ); none when undefined." ),
        field( "measurements", &T::measurements, "Fitted components." ),
        field( "iterations", &T::iterations, "Gauss-Newton steps." ),
        field(
            "converged", &T::converged,
            "Whether eq. (7) held; false: the last of max_iterations is the result (spec 0015 revision 8)." )
            .optional(),
        field(
            "edit_threshold", &T::edit_threshold,
            "The editing threshold of the last iteration; none without editing." ),
        field( "history", &T::history, "The iterations." ).optional(),
        field( "residual_rms_rtn", &T::residual_rms_rtn, "RMS of the position residuals of the fixes used, RTN [km]." ),
        field( "residual_mean_rtn", &T::residual_mean_rtn, "Their mean [km]." ),
        field( "segments", &T::segments, "The same per segment (spec 0019, 'Detection')." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::PredictionRecord >
{
    using T = lunorbit::estimation::PredictionRecord;
    static constexpr std::string_view name = "PredictionRecord";
    static constexpr std::string_view doc = "The prediction as computed (spec 0017).";
    static constexpr auto fields = std::tuple{
        field( "from", &T::from, "TDB." ),
        field( "to", &T::to, "TDB." ),
        field( "parameters", &T::parameters, "The prediction's parameter values." ).optional(),
        field( "covariance_scale", &T::covariance_scale, "k." ),
        field( "consider", &T::consider, "The consider parameters' standard deviations." ).optional(),
        field( "mass_end", &T::mass_end, "The mass at `to` [kg], where the run models it (spec 0027)." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::ProductsRecord >
{
    using T = lunorbit::estimation::ProductsRecord;
    static constexpr std::string_view name = "ProductsRecord";
    static constexpr std::string_view doc = "The products as written.";
    static constexpr auto fields = std::tuple{
        field( "result", &T::result, "This document." ),
        field( "residuals", &T::residuals, "The residuals table; empty: none." ).optional(),
        field( "oem", &T::oem, "The OEM; empty: none." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::RunDocument >
{
    using T = lunorbit::estimation::RunDocument;
    static constexpr std::string_view name = "Result";
    static constexpr std::string_view kind = "result";
    static constexpr std::string_view doc = "The result of an OD run (spec 0018).";
    static constexpr auto fields = std::tuple{
        field( "engine_version", &T::engine_version, "The library's version." ),
        field( "name", &T::name, "The run's name." ).optional(),
        field( "created", &T::created, "When it was written (UTC)." ),
        field( "inputs", &T::inputs, "The input files with their checksums." ),
        field( "arc", &T::arc, "The arc." ),
        field( "fixes", &T::fixes, "The fixes." ),
        field( "estimate", &T::estimate, "The estimates." ),
        field( "statistics", &T::statistics, "The statistics." ),
        field( "prediction", &T::prediction, "The prediction, when asked for." ),
        field( "manoeuvres", &T::manoeuvres, "The manoeuvres as estimated or applied (spec 0019)." ).optional(),
        field( "burns", &T::burns, "The finite burns as estimated, applied or planned (spec 0027)." ).optional(),
        field( "previous", &T::previous, "What was taken from the previous run, when given." ),
        field( "products", &T::products, "The products." ),
        field( "seconds", &T::seconds, "Wall time of the run." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::RunErrorDocument >
{
    using T = lunorbit::estimation::RunErrorDocument;
    static constexpr std::string_view name = "Error";
    static constexpr std::string_view kind = "error";
    static constexpr std::string_view doc = "What a failed OD run leaves (spec 0018).";
    static constexpr auto fields = std::tuple{
        field( "engine_version", &T::engine_version, "The library's version." ),
        field( "name", &T::name, "The run's name; absent when the description could not be read." ).optional(),
        field( "created", &T::created, "When it was written (UTC)." ),
        field(
            "stage", &T::stage,
            "Where the run stopped: description, model, fixes, previous, estimation, prediction or products." ),
        field( "component", &T::component, "The component that reported the error." ),
        field( "message", &T::message, "What failed." ),
        field( "path", &T::path, "The description's entry, e.g. fixes.files[1]; absent: none." ).optional(),
        field( "source", &T::source, "Where that entry is in the run file, file:line:column." ).optional(),
        field( "text", &T::text, "The error as one line, as printed." ),
    };
};

namespace lunorbit::estimation
{

// A run description from YAML text; `file` names it in errors.
[[nodiscard]] std::expected< RunDescription, Error > read_run( std::string_view yaml, config::ReadContext& context );

[[nodiscard]] std::expected< RunDescription, Error > read_run( std::string_view yaml, std::string_view file = {} );

// Block-style YAML that read_run reads back to the same description, bit for bit.
[[nodiscard]] std::string write_run( const RunDescription& description );

[[nodiscard]] std::string run_schema();

// The result document as JSON, and back (JSON is YAML).
[[nodiscard]] std::string write_result( const RunDocument& document );

[[nodiscard]] std::expected< RunDocument, Error > read_result( std::string_view json, std::string_view file = {} );

[[nodiscard]] std::string result_schema();

// The error document as JSON, and back.
[[nodiscard]] std::string write_error( const RunErrorDocument& document );

[[nodiscard]] std::expected< RunErrorDocument, Error > read_error( std::string_view json, std::string_view file = {} );

[[nodiscard]] std::string error_schema();

} // namespace lunorbit::estimation

// The result documents' writer compiled once (ADR-0033; the Python module writes them as mappings).
extern template lunorbit::config::Node lunorbit::config::write_document(
    const lunorbit::estimation::RunDocument&, int, const lunorbit::config::TextsRead* );
extern template lunorbit::config::Node lunorbit::config::write_document(
    const lunorbit::estimation::RunErrorDocument&, int, const lunorbit::config::TextsRead* );
