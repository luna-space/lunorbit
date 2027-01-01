// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the transfers' solves and flights in the full dynamics, instantiated for the model's
// dynamics and for those turned into a transfer's axes (the kinds their callers pass: the tests and the Python
// module), and declared `extern template` in their headers.
#include "lunorbit/problem/host/full_shooting.hpp"
#include "lunorbit/problem/host/hybrid.hpp"
#include "lunorbit/problem/host/samples.hpp"
#include "lunorbit/problem/host/transfer.hpp"

namespace lunorbit::problem
{

template std::expected< FullShootingResult, Error > full_shooting(
    const dynamics::ModelDynamics< double >&, const FullShootingSetup&, const SqpOptions& );
template std::expected< FullShootingResult, Error > full_shooting(
    const dynamics::Rotated< dynamics::ModelDynamics< double > >&, const FullShootingSetup&, const SqpOptions& );

template std::expected< HybridResult, Error > hybrid_transfer(
    const dynamics::ModelDynamics< double >&, const HybridSetup&, const SqpOptions& );
template std::expected< HybridResult, Error > hybrid_transfer(
    const dynamics::Rotated< dynamics::ModelDynamics< double > >&, const HybridSetup&, const SqpOptions& );

template std::expected< JointResult, Error > joint_transfer(
    const dynamics::ModelDynamics< double >&, const HybridSetup&, const SqpOptions& );
template std::expected< JointResult, Error > joint_transfer(
    const dynamics::Rotated< dynamics::ModelDynamics< double > >&, const HybridSetup&, const SqpOptions& );

template std::expected< FlownTransfer, Error > flown_transfer(
    const dynamics::ModelDynamics< double >&, const TransferSetup&, const std::vector< dynamics::Costates< double > >&,
    double, const Tdb&, const Vec6d&, const dynamics::EquinoctialMeanOptions&, const std::vector< double >&, double,
    FlightSwitch, double );
template std::expected< FlownTransfer, Error > flown_transfer(
    const dynamics::Rotated< dynamics::ModelDynamics< double > >&, const TransferSetup&,
    const std::vector< dynamics::Costates< double > >&, double, const Tdb&, const Vec6d&,
    const dynamics::EquinoctialMeanOptions&, const std::vector< double >&, double, FlightSwitch, double );

template std::vector< std::expected< FlownTransfer, Error > > fly_samples(
    const dynamics::ModelDynamics< double >&, const TransferSetup&, const std::vector< dynamics::Costates< double > >&,
    double, const time_frames::Epoch< time_frames::TimeScale::TDB >&, std::span< const FlightSample >,
    const dynamics::EquinoctialMeanOptions&, const std::vector< double >&, unsigned );
template std::vector< std::expected< FlownTransfer, Error > > fly_samples(
    const dynamics::Rotated< dynamics::ModelDynamics< double > >&, const TransferSetup&,
    const std::vector< dynamics::Costates< double > >&, double,
    const time_frames::Epoch< time_frames::TimeScale::TDB >&, std::span< const FlightSample >,
    const dynamics::EquinoctialMeanOptions&, const std::vector< double >&, unsigned );

} // namespace lunorbit::problem
