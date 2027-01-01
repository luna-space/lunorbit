// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Spec 0042 section 4.4: six numbers and a body's gm. A state's elements in a named form and back, and the anomalies;
// tier H, compiled once (ADR-0033; src/orbit_forms.cpp). The forms' formulas are tier K's (elements.hpp,
// equinoctial.hpp); here are the forms by name, their checks and the angles' range.
#include <array>
#include <cstdint>
#include <expected>
#include <optional>
#include <string_view>

#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"

namespace lunorbit::dynamics
{

// Keplerian: a, e, i, raan, aop, ta. Equinoctial: p, f, g, h, k, L (spec 0028 (1)). Circular: a, ex, ey, i, raan, u
// (spec 0021 (1)). Lengths in the state's unit, angles in radians.
enum class ElementForm : std::uint8_t
{
    Keplerian,
    Equinoctial,
    Circular
};

enum class Anomaly : std::uint8_t
{
    True,
    Eccentric, // the hyperbolic anomaly beyond e = 1
    Mean
};

// The forms' and the anomalies' names (`keplerian`, `equinoctial`, `circular`; `true`, `eccentric`, `mean`), a form's
// six columns, and the form or the anomaly of a name (none: not one's).
inline constexpr std::array< std::string_view, 3 > form_names{ "keplerian", "equinoctial", "circular" };
inline constexpr std::array< std::string_view, 3 > anomaly_names{ "true", "eccentric", "mean" };
[[nodiscard]] std::array< std::string_view, 6 > form_columns( ElementForm form ) noexcept;
[[nodiscard]] std::optional< ElementForm > form_named( std::string_view name ) noexcept;
[[nodiscard]] std::optional< Anomaly > anomaly_named( std::string_view name ) noexcept;

// The elements of the state ( r, v ) about a body of gm mu, in the form: angles within ( -pi, pi ], the inclination
// within [ 0, pi ]. Refused: mu not positive, no position, a position and a velocity along one line (no plane), in
// the forms with a semi-major axis the parabola, and in the equinoctial form an inclination of 180 degrees.
[[nodiscard]] std::expected< Vec6d, Error > form_elements( const Vec6d& state, double mu, ElementForm form );

// The state of elements in the form: the inverse. Refused: mu not positive; a and e that are neither an ellipse's
// (a > 0, e < 1) nor a hyperbola's (a < 0, e > 1); p not positive; a true anomaly, argument of latitude or longitude
// beyond a hyperbola's asymptote.
[[nodiscard]] std::expected< Vec6d, Error > form_state( const Vec6d& elements, double mu, ElementForm form );

// An anomaly of an orbit of eccentricity e as another: Kepler's equation M = E - e sin E (M = e sinh H - H beyond
// e = 1) by Newton's method kept within the root's bracket, to rounding. An ellipse's anomalies within ( -pi, pi ].
// Refused: e negative or 1 (the parabola's are not given), a true anomaly beyond a hyperbola's asymptote.
[[nodiscard]] std::expected< double, Error > anomaly( double value, double e, Anomaly of, Anomaly to );

} // namespace lunorbit::dynamics
