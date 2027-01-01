// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Lambert's problem (spec 0036 section 6; spec 0042 section 4.4), tier H, compiled once (ADR-0033; src/lambert.cpp):
// the conics from r1 to r2 in a given time about a body. Izzo's method (2015, "Revisiting Lambert's problem",
// Celestial Mechanics and Dynamical Astronomy 121): the problem in Lancaster and Blanchard's variable x with lambda
// from the chord and the semi-perimeter, the time of flight T( x ) in Lagrange's form (Battin's hypergeometric series
// near the parabola, x = 1), Householder's third-order iterations from Izzo's first guesses, the velocities from x by
// the paper's closing equations.
#include <expected>
#include <optional>
#include <span>
#include <vector>

#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"

namespace lunorbit::dynamics
{

// One solution: the velocities at r1 and r2 [km/s], its full revolutions, and which of a revolution count's pair it
// is (the direct one: the low path).
struct LambertSolution
{
    Vec3d v1{ Vec3d::Zero() };
    Vec3d v2{ Vec3d::Zero() };
    int revolutions{ 0 };
    bool low_path{ true };
    int iterations{ 0 };
};

struct LambertOptions
{
    int revolutions{ 0 };      // solutions with up to that many full revolutions
    bool prograde{ true };     // the transfer's angular momentum along +z (a transfer angle above pi otherwise)
    double tolerance{ 1e-13 }; // of x, between two iterations
    int max_iterations{ 35 };
};

// Every solution from r1 to r2 [km] in `tof` [s] about a body of gm `mu` [km^3/s^2]: the direct one, then a low and a
// high path for each count of revolutions that the time allows. Refused: a time or a gm that is not positive, r1 and
// r2 along one line (the plane is not defined), iterations that do not converge.
[[nodiscard]] std::expected< std::vector< LambertSolution >, Error > lambert(
    const Vec3d& r1, const Vec3d& r2, double tof, double mu, const LambertOptions& options = {} );

// Which solution of a problem: its revolutions, its path, its sense.
struct LambertChoice
{
    int revolutions{ 0 };
    bool low_path{ true };
    bool prograde{ true };
};

// One solution each of many problems (a row a problem, one time each), on `threads` threads to the same bits: none
// where a problem has no such solution or is refused.
[[nodiscard]] std::vector< std::optional< LambertSolution > > lambert_rows(
    std::span< const Vec3d > r1, std::span< const Vec3d > r2, std::span< const double > tof, double mu,
    const LambertChoice& choice = {}, unsigned threads = 1 );

} // namespace lunorbit::dynamics
