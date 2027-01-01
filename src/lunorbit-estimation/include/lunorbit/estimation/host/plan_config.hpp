// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The plan's files (spec 0021, "The file contract"; ADR-0029): the plan description (YAML, read and written through
// the field tables, with a schema) and the plan document (JSON) that `lunorbit-plan` leaves. A failed plan leaves the
// error document of spec 0018 increment 4, its stage one of description, model, start, plan, prediction, products.
#include <cstdint>
#include <expected>
#include <filesystem>
#include <optional>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

#include "lunorbit/estimation/host/run_config.hpp"
#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/units.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/host/error.hpp"

namespace lunorbit::estimation
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them

// Where the plan starts: a run's result document (its OEM at the window's start, the covariance there, estimated
// parameters' values), or a state at the window's start with standard deviations.
struct PlanStartDescription
{
    std::optional< std::filesystem::path > previous{};
    std::vector< std::string > parameters{};
    bool covariance{ true };
    std::optional< StateDescription > state{};
    std::optional< StateDescription > sigma{};
};

struct PlanWindowDescription
{
    Gps start{};
    Gps end{};
};

// The mean semi-major axis after the burns: a value (0: none), or the present one plus `delta`.
struct SemiMajorAxisTarget
{
    double value{ 0.0 };      // km
    double delta{ 0.0 };      // km
    double tolerance{ 1e-3 }; // km
};

// Where the first burn is: an argument of latitude (none: the first ascending node).
struct PlanPlaceDescription
{
    double argument_of_latitude{ 0.0 }; // rad
};

// The mean eccentricity vector ( e cos omega, e sin omega ) after the burns: values, or the present ones plus deltas.
struct EccentricityVectorTarget
{
    std::optional< double > ex{};
    std::optional< double > ey{};
    std::optional< double > delta_ex{};
    std::optional< double > delta_ey{};
    double tolerance{ 1e-7 };
};

// An angle target (spec 0021 revision 5): the present value plus `delta`, or `value` when `absolute`.
struct AngleTarget
{
    double delta{ 0.0 }; // rad
    double value{ 0.0 }; // rad
    bool absolute{ false };
    double tolerance{ 1.0e-7 }; // rad
};

// The mean right ascension of the node, or the mean argument of latitude, at an epoch.
struct EpochAngleTarget
{
    Gps epoch{};
    double delta{ 0.0 };
    double value{ 0.0 };
    bool absolute{ false };
    double tolerance{ 1.0e-7 };
};

// The ITRF longitude of the `revolution`-th ascending node after the burns.
struct GroundTrackTarget
{
    std::int32_t revolution{ 15 };
    double delta{ 0.0 };
    double value{ 0.0 };
    bool absolute{ false };
    double tolerance{ 1.0e-6 };
};

struct PlanTargetsDescription
{
    std::optional< SemiMajorAxisTarget > semi_major_axis{};
    std::optional< EccentricityVectorTarget > eccentricity_vector{};
    std::optional< AngleTarget > inclination{};
    std::optional< EpochAngleTarget > node{};
    std::optional< EpochAngleTarget > phase{};
    std::optional< GroundTrackTarget > ground_track{};
};

struct PlanPredictionDescription
{
    double duration{ 86400.0 }; // [s] after the window's start
    std::vector< NamedSigma > consider{};
    std::optional< RtnVelocityDescription > burn_sigma{};
    std::optional< ThrustVectorDescription > thrust_sigma{}; // spec 0027 increment 4: finite burns' [kN], RTN
    double covariance_scale{ 1.0 };
};

struct PlanProductsDescription
{
    std::filesystem::path directory{ "." };
    std::filesystem::path plan{ "plan.json" };
    std::optional< OemDescription > oem{};
};

// Spec 0021 revision 6: a burn of the strategy `burns`: its place and direction.
struct PlanBurnDescription
{
    std::string place{ "ascending_node" }; // ascending_node, argument_of_latitude, half_revolution_later
    double argument_of_latitude{ 0.0 };    // rad, for argument_of_latitude
    bool free_latitude{ false };           // argument_of_latitude: an unknown, from that value
    std::string direction{ "free" };       // free, radial, along_track, cross_track
};

// Spec 0027 increment 4: the plan's burns as finite burns of a thruster of the model's spacecraft block.
struct PlanFiniteDescription
{
    std::string thruster{};
    double thrust{ 0.0 };       // [kN]; 0: the thruster's
    double max_duration{ 0.0 }; // [s] each burn's at most; 0: by max_delta_v, else a quarter of a revolution
};

struct PlanDescription
{
    std::string name{};
    std::filesystem::path model{};
    PlanStartDescription start{};
    PlanWindowDescription window{};
    std::string elements{ "numerical" };
    std::string strategy{ "along_track" };
    std::optional< PlanPlaceDescription > place{};   // the first burn's; none: the first ascending node
    std::vector< PlanBurnDescription > burns{};      // the strategy `burns` (revision 6)
    bool optimise{ false };                          // revision 6: the least sum | dv |, (14)
    std::string solver{ "sqp" };                     // sqp, or ipopt where built with it
    double max_delta_v{ 0.0 };                       // [km/s] each burn's at most, optimised; 0: none
    std::optional< PlanFiniteDescription > finite{}; // spec 0027 increment 4
    PlanTargetsDescription targets{};
    std::optional< PlanPredictionDescription > prediction{};
    PlanProductsDescription products{};
};

// --- The plan document -------------------------------------------------------------------------------------------

struct BurnRecord
{
    Gps epoch{};
    double radial{ 0.0 };
    double along_track{ 0.0 };
    double cross_track{ 0.0 };
    double argument_of_latitude{ 0.0 };
    // Spec 0027 increment 4, a finite burn's (none for an impulse; `epoch` is its centre, the velocity change the
    // rocket equation's along its direction there).
    std::optional< Gps > start{};
    std::optional< Gps > end{};
    std::optional< double > duration{};              // [s]
    std::optional< std::vector< double > > thrust{}; // [kN] in RTN at its centre
    std::optional< double > mass_before{};           // [kg]
    std::optional< double > mass_after{};            // [kg]
    std::optional< double > propellant{};            // [kg]
};

struct PlanTargetRecord
{
    std::string name{};
    double before{ 0.0 };
    double wanted{ 0.0 };
    double after{ 0.0 };
    double tolerance{ 0.0 };
    bool met{ false };
    double sigma{ 0.0 };
    double sigma_start{ 0.0 };
    double sigma_consider{ 0.0 };
    double sigma_burns{ 0.0 };
};

struct PlanSolverRecord
{
    std::string method{};
    std::int32_t iterations{ 0 };
    std::int32_t evaluations{ 0 };
    bool converged{ false };
    bool met{ false };
};

// Spec 0021 revision 6: the optimisation, (14).
struct PlanOptimisationRecord
{
    std::string solver{};
    double total_delta_v{ 0.0 }; // [km/s]
    double least_norm{ 0.0 };    // [km/s] the least-norm plan's sum | dv |, the first guess
    std::int32_t iterations{ 0 };
    std::int32_t evaluations{ 0 };
    double stationarity{ 0.0 };
    bool converged{ false };
    bool met{ false };
    std::optional< double > impulsive{};  // [km/s] spec 0027 increment 4: the impulsive optimum, the first guess
    std::optional< double > propellant{}; // [kg] the finite burns'
};

struct PlanStartRecord
{
    Gps epoch{};
    bool previous{ false };
    bool covariance{ false };
    std::vector< std::string > parameters{};
};

struct PlanProductsRecord
{
    std::filesystem::path plan{};
    std::filesystem::path oem{};
};

struct PlanDocument
{
    std::string engine_version{};
    std::string name{};
    std::string created{};
    std::vector< InputRecord > inputs{};
    std::string strategy{};
    std::string elements{};
    PlanStartRecord start{};
    std::vector< BurnRecord > burns{};
    double total_delta_v{ 0.0 };
    std::vector< PlanTargetRecord > targets{};
    PlanSolverRecord solver{};
    std::optional< PlanOptimisationRecord > optimisation{};
    PlanProductsRecord products{};
    double seconds{ 0.0 };
};

// NOLINTEND(readability-redundant-member-init)

inline constexpr int plan_schema_version = 1;
inline constexpr int plan_result_schema_version = 1;

} // namespace lunorbit::estimation

// --- Field tables ---------------------------------------------------------------------------------------------------

template<>
struct lunorbit::config::Describe< lunorbit::estimation::PlanStartDescription >
{
    using T = lunorbit::estimation::PlanStartDescription;
    static constexpr std::string_view name = "PlanStart";
    static constexpr std::string_view doc =
        "Where the plan starts: a run's result document (its OEM at the window's start, the covariance there, "
        "estimated parameters' values), or a state at the window's start (ICRF).";
    static constexpr auto fields = std::tuple{
        field( "previous", &T::previous, "A run's result document; relative to the directory of the plan file." ),
        field(
            "parameters", &T::parameters,
            "Estimated parameters whose values come from that run (the last "
            "segment's)." )
            .optional(),
        field( "covariance", &T::covariance, "The OEM's covariance nearest the start as the start's uncertainty." )
            .optional(),
        field( "state", &T::state, "The state at the window's start (ICRF), instead of `previous`." ),
        field( "sigma", &T::sigma, "Its standard deviations; none: none." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::PlanWindowDescription >
{
    using T = lunorbit::estimation::PlanWindowDescription;
    static constexpr std::string_view name = "PlanWindow";
    static constexpr std::string_view doc = "When the burns may be: they are placed after `start` and before `end`.";
    static constexpr auto fields = std::tuple{
        field( "start", &T::start, "The window's start (GPS); the plan's start." ),
        field( "end", &T::end, "The window's end (GPS)." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::SemiMajorAxisTarget >
{
    using T = lunorbit::estimation::SemiMajorAxisTarget;
    static constexpr std::string_view name = "SemiMajorAxisTarget";
    static constexpr std::string_view doc = "The mean semi-major axis after the burns: a value, or the present plus a "
                                            "change.";
    static constexpr auto fields = std::tuple{
        field( "value", &T::value, "The value; 0: none (then `delta`).", units::length ).optional(),
        field( "delta", &T::delta, "The change from the present mean value.", units::length ).optional(),
        field( "tolerance", &T::tolerance, "Met within this.", units::length ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::EccentricityVectorTarget >
{
    using T = lunorbit::estimation::EccentricityVectorTarget;
    static constexpr std::string_view name = "EccentricityVectorTarget";
    static constexpr std::string_view doc =
        "The mean eccentricity vector (e cos(omega), e sin(omega)) after the burns: values, or the present plus "
        "changes; a frozen orbit's values, for instance.";
    static constexpr auto fields = std::tuple{
        field( "ex", &T::ex, "e cos(omega)." ),
        field( "ey", &T::ey, "e sin(omega)." ),
        field( "delta_ex", &T::delta_ex, "The change of e cos(omega) from the present." ),
        field( "delta_ey", &T::delta_ey, "The change of e sin(omega) from the present." ),
        field( "tolerance", &T::tolerance, "Each component met within this." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::AngleTarget >
{
    using T = lunorbit::estimation::AngleTarget;
    static constexpr std::string_view name = "AngleTarget";
    static constexpr std::string_view doc = "An angle after the burns: the present one plus a change, or a value.";
    static constexpr auto fields = std::tuple{
        field( "delta", &T::delta, "The change from the present value.", units::angle ).optional(),
        field( "value", &T::value, "The value, with absolute: true.", units::angle ).optional(),
        field( "absolute", &T::absolute, "value rather than delta." ).optional(),
        field( "tolerance", &T::tolerance, "Met within this.", units::angle ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::EpochAngleTarget >
{
    using T = lunorbit::estimation::EpochAngleTarget;
    static constexpr std::string_view name = "EpochAngleTarget";
    static constexpr std::string_view doc =
        "A mean angle at an epoch after the burns (ICRF): the present one plus a change, or a value.";
    static constexpr auto fields = std::tuple{
        field( "epoch", &T::epoch, "The epoch (GPS)." ),
        field( "delta", &T::delta, "The change from the value without the burns.", units::angle ).optional(),
        field( "value", &T::value, "The value, with absolute: true.", units::angle ).optional(),
        field( "absolute", &T::absolute, "value rather than delta." ).optional(),
        field( "tolerance", &T::tolerance, "Met within this.", units::angle ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::GroundTrackTarget >
{
    using T = lunorbit::estimation::GroundTrackTarget;
    static constexpr std::string_view name = "GroundTrackTarget";
    static constexpr std::string_view doc =
        "The geographic longitude of an ascending node after the burns: the present one plus a change, or a value.";
    static constexpr auto fields = std::tuple{
        field( "revolution", &T::revolution, "Which ascending node after the burns." ).optional(),
        field( "delta", &T::delta, "The change from the longitude without the burns.", units::angle ).optional(),
        field( "value", &T::value, "The longitude, with absolute: true.", units::angle ).optional(),
        field( "absolute", &T::absolute, "value rather than delta." ).optional(),
        field( "tolerance", &T::tolerance, "Met within this.", units::angle ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::PlanTargetsDescription >
{
    using T = lunorbit::estimation::PlanTargetsDescription;
    static constexpr std::string_view name = "PlanTargets";
    static constexpr std::string_view doc = "What the burns are to reach (spec 0021 (9)); at least one.";
    static constexpr auto fields = std::tuple{
        field( "semi_major_axis", &T::semi_major_axis, "The mean semi-major axis." ),
        field( "eccentricity_vector", &T::eccentricity_vector, "The mean eccentricity vector." ),
        field( "inclination", &T::inclination, "The mean inclination (revision 5)." ),
        field( "node", &T::node, "The mean right ascension of the node at an epoch (revision 5)." ),
        field( "phase", &T::phase, "The mean argument of latitude at an epoch (revision 5)." ),
        field( "ground_track", &T::ground_track, "An ascending node's geographic longitude (revision 5)." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::PlanPredictionDescription >
{
    using T = lunorbit::estimation::PlanPredictionDescription;
    static constexpr std::string_view name = "PlanPrediction";
    static constexpr std::string_view doc =
        "The orbit with the plan's burns from the start (spec 0019 revision 3), and what its uncertainty comes from.";
    static constexpr auto fields = std::tuple{
        field( "duration", &T::duration, "How far past the start.", units::time ).optional(),
        field( "consider", &T::consider, "Consider parameters: standard deviations (Cd, for instance)." ).optional(),
        field( "burn_sigma", &T::burn_sigma, "Each burn's execution standard deviations in RTN; none: none." ),
        field(
            "thrust_sigma", &T::thrust_sigma,
            "Finite burns (spec 0027 increment 4): each burn's thrust's execution standard deviations in RTN, in "
            "place of burn_sigma; none: none." ),
        field( "covariance_scale", &T::covariance_scale, "k: the start's covariance times k squared." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::PlanProductsDescription >
{
    using T = lunorbit::estimation::PlanProductsDescription;
    static constexpr std::string_view name = "PlanProducts";
    static constexpr std::string_view doc = "The plan's products and where they go.";
    static constexpr auto fields = std::tuple{
        field( "directory", &T::directory, "Relative to the directory of the plan file; created if missing." )
            .optional(),
        field( "plan", &T::plan, "The plan document (JSON)." ).optional(),
        field( "oem", &T::oem, "The orbit with the burns as an OEM; none: none." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::PlanPlaceDescription >
{
    using T = lunorbit::estimation::PlanPlaceDescription;
    static constexpr std::string_view name = "PlanPlace";
    static constexpr std::string_view doc = "Where the first burn is on the orbit.";
    static constexpr auto fields = std::tuple{
        field( "argument_of_latitude", &T::argument_of_latitude, "The argument of latitude.", units::angle ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::PlanDescription >
{
    using T = lunorbit::estimation::PlanDescription;
    static constexpr std::string_view name = "Plan";
    static constexpr std::string_view kind = "plan";
    static constexpr std::string_view doc =
        "A manoeuvre plan (spec 0021): the model, the start, the window, the strategy that names the burns, the "
        "targets, the products.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "A name, in the plan document." ).optional(),
        field( "model", &T::model, "The model file (spec 0007); its relative paths resolve against its directory." ),
        field( "start", &T::start, "Where the plan starts." ),
        field( "window", &T::window, "When the burns may be." ),
        field(
            "elements", &T::elements,
            "The targets' mean elements: numerical (averaged over a nodal period) or "
            "analytical (Eckstein-Ustinov)." )
            .optional(),
        field(
            "strategy", &T::strategy,
            "along_track (one burn), along_track_pair (two, half a revolution apart; with the eccentricity vector, "
            "at a free argument of latitude), cross_track (one burn: at the node, or for the node target a "
            "quarter revolution on) or burns (as listed in `burns`)." )
            .optional(),
        field(
            "place", &T::place,
            "The first burn's place; none: the first ascending node after the window's "
            "start." ),
        field( "burns", &T::burns, "The strategy burns: each burn's place and direction (spec 0021 revision 6)." )
            .optional(),
        field(
            "optimise", &T::optimise,
            "Minimise the sum of the burns' magnitudes from the least-norm plan (spec 0021 (14)); false: the "
            "least-norm plan." )
            .optional(),
        field( "solver", &T::solver, "The optimiser: sqp (lunorbit's own) or ipopt (where lunorbit is built with it)." )
            .optional(),
        field(
            "max_delta_v", &T::max_delta_v, "Each optimised burn's largest magnitude; absent: none.", units::velocity )
            .optional(),
        field(
            "finite", &T::finite,
            "The burns as finite burns of a thruster of the model's spacecraft block, centred on their places, their "
            "durations and directions optimised (spec 0027 increment 4; needs optimise: true)." ),
        field( "targets", &T::targets, "The targets." ),
        field( "prediction", &T::prediction, "The orbit with the burns, and the uncertainty's sources." ),
        field( "products", &T::products, "The products." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::BurnRecord >
{
    using T = lunorbit::estimation::BurnRecord;
    static constexpr std::string_view name = "Burn";
    static constexpr std::string_view doc = "A planned burn: its epoch and velocity change in RTN.";
    static constexpr auto fields = std::tuple{
        field( "epoch", &T::epoch, "The epoch (GPS)." ),
        field( "radial", &T::radial, "Radial [km/s]." ),
        field( "along_track", &T::along_track, "Along-track [km/s]." ),
        field( "cross_track", &T::cross_track, "Cross-track [km/s]." ),
        field( "argument_of_latitude", &T::argument_of_latitude, "Where it is on the orbit [rad]." ),
        field( "start", &T::start, "A finite burn's start (GPS)." ),
        field( "end", &T::end, "A finite burn's end (GPS)." ),
        field( "duration", &T::duration, "A finite burn's duration [s]." ),
        field( "thrust", &T::thrust, "A finite burn's thrust in RTN at its centre [kN]." ),
        field( "mass_before", &T::mass_before, "The mass at a finite burn's start [kg]." ),
        field( "mass_after", &T::mass_after, "The mass at its end [kg]." ),
        field( "propellant", &T::propellant, "The propellant it spends [kg]." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::PlanTargetRecord >
{
    using T = lunorbit::estimation::PlanTargetRecord;
    static constexpr std::string_view name = "PlanTarget";
    static constexpr std::string_view doc =
        "A target: before the burns, wanted, after them, and its standard deviation after them with each source's.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "a [km], ex, ey." ),
        field( "before", &T::before, "The mean value without the burns." ),
        field( "wanted", &T::wanted, "The value wanted." ),
        field( "after", &T::after, "The mean value with the burns." ),
        field( "tolerance", &T::tolerance, "Met within this." ),
        field( "met", &T::met, "Whether it is met." ),
        field( "sigma", &T::sigma, "The standard deviation after the burns." ),
        field( "sigma_start", &T::sigma_start, "That of the start's uncertainty alone." ),
        field( "sigma_consider", &T::sigma_consider, "That of the consider parameters alone." ),
        field( "sigma_burns", &T::sigma_burns, "That of the burns' execution alone." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::PlanBurnDescription >
{
    using T = lunorbit::estimation::PlanBurnDescription;
    static constexpr std::string_view name = "PlanBurn";
    static constexpr std::string_view doc = "A burn of the strategy burns (spec 0021 revision 6).";
    static constexpr auto fields = std::tuple{
        field(
            "place", &T::place,
            "ascending_node (the first after the window's start or the burn before), argument_of_latitude (its "
            "first crossing) or half_revolution_later (half a turn after the burn before)." ),
        field( "argument_of_latitude", &T::argument_of_latitude, "For argument_of_latitude.", units::angle ).optional(),
        field(
            "free_latitude", &T::free_latitude,
            "For argument_of_latitude: the latitude is an unknown, from that value." )
            .optional(),
        field(
            "direction", &T::direction,
            "free (the three components; optimised, the stereographic direction) or one axis: radial, "
            "along_track, cross_track." )
            .optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::PlanOptimisationRecord >
{
    using T = lunorbit::estimation::PlanOptimisationRecord;
    static constexpr std::string_view name = "PlanOptimisation";
    static constexpr std::string_view doc = "The least sum of the burns' magnitudes (spec 0021 (14)).";
    static constexpr auto fields = std::tuple{
        field( "solver", &T::solver, "sqp or ipopt." ),
        field( "total_delta_v", &T::total_delta_v, "The optimum's sum of magnitudes [km/s]." ),
        field( "least_norm", &T::least_norm, "The least-norm plan's, the first guess [km/s]." ),
        field( "iterations", &T::iterations, "Iterations." ),
        field( "evaluations", &T::evaluations, "Evaluations of the targets." ),
        field( "stationarity", &T::stationarity, "The scaled stationarity reached, relative." ),
        field( "converged", &T::converged, "Whether the optimiser converged." ),
        field( "met", &T::met, "Whether every target is met." ),
        field(
            "impulsive", &T::impulsive,
            "Finite burns: the impulsive optimum's sum of magnitudes, their first guess [km/s]." ),
        field( "propellant", &T::propellant, "Finite burns: the propellant they spend [kg]." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::PlanFiniteDescription >
{
    using T = lunorbit::estimation::PlanFiniteDescription;
    static constexpr std::string_view name = "PlanFinite";
    static constexpr std::string_view doc =
        "Finite burns of a thruster (spec 0027 increment 4): each burn centred on its place, its duration and "
        "direction optimised for the least propellant.";
    static constexpr auto fields = std::tuple{
        field( "thruster", &T::thruster, "The thruster of the model's spacecraft block." ),
        field( "thrust", &T::thrust, "The thrust; absent: the thruster's.", units::force ).optional(),
        field(
            "max_duration", &T::max_duration,
            "Each burn's longest; absent: by max_delta_v, else a quarter of a revolution.", units::time )
            .optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::PlanSolverRecord >
{
    using T = lunorbit::estimation::PlanSolverRecord;
    static constexpr std::string_view name = "PlanSolver";
    static constexpr std::string_view doc = "How the plan was found (spec 0021 (11) to (13)).";
    static constexpr auto fields = std::tuple{
        field( "method", &T::method, "newton, least_norm or least_squares." ),
        field( "iterations", &T::iterations, "Iterations." ),
        field( "evaluations", &T::evaluations, "Evaluations of the targets." ),
        field( "converged", &T::converged, "Whether the solver converged." ),
        field( "met", &T::met, "Whether every target is met." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::PlanStartRecord >
{
    using T = lunorbit::estimation::PlanStartRecord;
    static constexpr std::string_view name = "PlanStartRecord";
    static constexpr std::string_view doc = "Where the plan started.";
    static constexpr auto fields = std::tuple{
        field( "epoch", &T::epoch, "The start (GPS)." ),
        field( "previous", &T::previous, "From a run's products." ),
        field( "covariance", &T::covariance, "With a covariance." ),
        field( "parameters", &T::parameters, "Parameters taken from the run." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::PlanProductsRecord >
{
    using T = lunorbit::estimation::PlanProductsRecord;
    static constexpr std::string_view name = "PlanProductsRecord";
    static constexpr std::string_view doc = "The products written.";
    static constexpr auto fields = std::tuple{
        field( "plan", &T::plan, "The plan document." ),
        field( "oem", &T::oem, "The OEM; empty: none." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::estimation::PlanDocument >
{
    using T = lunorbit::estimation::PlanDocument;
    static constexpr std::string_view name = "PlanDocument";
    static constexpr std::string_view kind = "plan_result";
    static constexpr std::string_view doc = "What `lunorbit-plan` found (spec 0021, 'The file contract').";
    static constexpr auto fields = std::tuple{
        field( "engine_version", &T::engine_version, "The lunorbit that made it." ),
        field( "name", &T::name, "The plan's name." ).optional(),
        field( "created", &T::created, "When (UTC)." ),
        field( "inputs", &T::inputs, "The input files with their checksums." ),
        field( "strategy", &T::strategy, "The strategy." ),
        field( "elements", &T::elements, "The targets' mean elements." ),
        field( "start", &T::start, "Where it started." ),
        field( "burns", &T::burns, "The burns." ),
        field( "total_delta_v", &T::total_delta_v, "The sum of the burns' magnitudes [km/s]." ),
        field( "targets", &T::targets, "The targets." ),
        field( "solver", &T::solver, "How it was found." ),
        field( "optimisation", &T::optimisation, "The optimisation, where asked for (spec 0021 (14))." ),
        field( "products", &T::products, "The products." ),
        field( "seconds", &T::seconds, "Wall-clock time [s]." ),
    };
};

namespace lunorbit::estimation
{

// A plan description from YAML text; `file` names it in errors.
[[nodiscard]] std::expected< PlanDescription, Error > read_plan( std::string_view yaml, config::ReadContext& context );

[[nodiscard]] std::expected< PlanDescription, Error > read_plan( std::string_view yaml, std::string_view file = {} );

// Block-style YAML that read_plan reads back to the same description.
[[nodiscard]] std::string write_plan( const PlanDescription& description );

[[nodiscard]] std::string plan_schema();

// The plan document as JSON, and back.
[[nodiscard]] std::string write_plan_result( const PlanDocument& document );

[[nodiscard]] std::expected< PlanDocument, Error > read_plan_result(
    std::string_view json, std::string_view file = {} );

[[nodiscard]] std::string plan_result_schema();

} // namespace lunorbit::estimation

// The result documents' writer compiled once (ADR-0033; the Python module writes them as mappings).
extern template lunorbit::config::Node lunorbit::config::write_document(
    const lunorbit::estimation::PlanDocument&, int, const lunorbit::config::TextsRead* );
