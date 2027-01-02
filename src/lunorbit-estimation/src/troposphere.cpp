// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The neutral atmosphere on a station's signals (spec 0043, "The troposphere").
#include "lunorbit/estimation/host/troposphere.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace lunorbit::estimation
{

namespace
{

constexpr double degree = std::numbers::pi / 180.0;

// Values at the latitudes 15, 30, 45, 60 and 75 deg: the year's mean, and the amplitude of its cosine.
struct Seasonal
{
    std::array< double, 5 > mean;
    std::array< double, 5 > amplitude;
};

// Collins (1999), Table: at sea level, the pressure [hPa], the temperature [K], the water vapour's pressure [hPa], the
// temperature's lapse rate [K/m] and the vapour's (without unit).
constexpr Seasonal pressure{ .mean = { 1013.25, 1017.25, 1015.75, 1011.75, 1013.00 },
                             .amplitude = { 0.0, -3.75, -2.25, -1.75, -0.50 } };
constexpr Seasonal temperature{ .mean = { 299.65, 294.15, 283.15, 272.15, 263.65 },
                                .amplitude = { 0.0, 7.0, 11.0, 15.0, 14.5 } };
constexpr Seasonal vapour{ .mean = { 26.31, 21.79, 11.66, 6.78, 4.11 }, .amplitude = { 0.0, 8.85, 7.24, 5.36, 3.39 } };
constexpr Seasonal lapse{ .mean = { 6.30e-3, 6.05e-3, 5.58e-3, 5.39e-3, 4.53e-3 },
                          .amplitude = { 0.0, 0.25e-3, 0.32e-3, 0.81e-3, 0.62e-3 } };
constexpr Seasonal vapour_lapse{ .mean = { 2.77, 3.15, 2.57, 1.81, 1.55 },
                                 .amplitude = { 0.0, 0.33, 0.46, 0.74, 0.30 } };

// Niell (1996), Tables 3 and 4: the hydrostatic mapping's coefficients and the wet one's.
constexpr Seasonal hydrostatic_a{ .mean = { 1.2769934e-3, 1.2683230e-3, 1.2465397e-3, 1.2196049e-3, 1.2045996e-3 },
                                  .amplitude = { 0.0, 1.2709626e-5, 2.6523662e-5, 3.4000452e-5, 4.1202191e-5 } };
constexpr Seasonal hydrostatic_b{ .mean = { 2.9153695e-3, 2.9152299e-3, 2.9288445e-3, 2.9022565e-3, 2.9024912e-3 },
                                  .amplitude = { 0.0, 2.1414979e-5, 3.0160779e-5, 7.2562722e-5, 11.723375e-5 } };
constexpr Seasonal hydrostatic_c{ .mean = { 62.610505e-3, 62.837393e-3, 63.721774e-3, 63.824265e-3, 64.258455e-3 },
                                  .amplitude = { 0.0, 9.0128400e-5, 4.3497037e-5, 84.795348e-5, 170.37206e-5 } };
constexpr Seasonal wet_a{ .mean = { 5.8021897e-4, 5.6794847e-4, 5.8118019e-4, 5.9727542e-4, 6.1641693e-4 },
                          .amplitude = {} };
constexpr Seasonal wet_b{ .mean = { 1.4275268e-3, 1.5138625e-3, 1.4572752e-3, 1.5007428e-3, 1.7599082e-3 },
                          .amplitude = {} };
constexpr Seasonal wet_c{ .mean = { 4.3472961e-2, 4.6729510e-2, 4.3908931e-2, 4.4626982e-2, 5.4736038e-2 },
                          .amplitude = {} };

// Linear in the latitude between the tables', held beyond the first and the last; `season` the yearly cosine.
struct Place
{
    std::size_t from{ 0 };
    double share{ 0.0 };
    double season{ 0.0 };

    [[nodiscard]] double of( const Seasonal& s ) const noexcept
    {
        const double mean = s.mean[from] + share * ( s.mean[from + 1] - s.mean[from] );
        const double amplitude = s.amplitude[from] + share * ( s.amplitude[from + 1] - s.amplitude[from] );
        return mean - amplitude * season;
    }
};

[[nodiscard]] Place placed( double latitude, double day ) noexcept
{
    const double at = std::clamp( std::abs( latitude ) / ( 15.0 * degree ) - 1.0, 0.0, 4.0 );
    const auto from = std::min( static_cast< std::size_t >( at ), std::size_t{ 3 } );
    // The coldest day: 28 January in the north, half a year later in the south.
    const double coldest = latitude < 0.0 ? 28.0 + 365.25 / 2.0 : 28.0;
    return { .from = from,
             .share = at - static_cast< double >( from ),
             .season = std::cos( 2.0 * std::numbers::pi * ( day - coldest ) / 365.25 ) };
}

} // namespace

Air climate( double latitude, double height, double day ) noexcept
{
    constexpr double k1 = 77.604;   // K/hPa
    constexpr double k2 = 382000;   // K^2/hPa
    constexpr double gas = 287.054; // J/(kg K), dry air's
    constexpr double gm = 9.784;    // m/s^2, at the air column's centre of mass
    constexpr double g = 9.80665;
    const Place here = placed( latitude, day );
    const double p = here.of( pressure );
    const double t = here.of( temperature );
    const double e = here.of( vapour );
    const double beta = here.of( lapse );
    const double lambda = here.of( vapour_lapse );
    // Brought to the height: the temperature falls by beta, the pressures as its share's powers.
    const double share = 1.0 - beta * height * 1e3 / t;
    const double power = g / ( gas * beta );
    const double hydrostatic = 1e-6 * k1 * gas * p / gm; // [m], at sea level
    const double wet = 1e-6 * k2 * gas / ( gm * ( lambda + 1.0 ) - beta * gas ) * e / t;
    const double t_here = t * share;
    return { .hydrostatic = 1e-3 * hydrostatic * std::pow( share, power ),
             .wet = 1e-3 * wet * std::pow( share, ( lambda + 1.0 ) * power - 1.0 ),
             .hydrostatic_mapping = { .a = here.of( hydrostatic_a ),
                                      .b = here.of( hydrostatic_b ),
                                      .c = here.of( hydrostatic_c ) },
             .wet_mapping = { .a = here.of( wet_a ), .b = here.of( wet_b ), .c = here.of( wet_c ) },
             .height = height,
             .refractivity = 1e-6 * ( k1 * p * std::pow( share, power ) / t_here +
                                      k2 * e * std::pow( share, ( lambda + 1.0 ) * power ) / ( t_here * t_here ) ) };
}

} // namespace lunorbit::estimation
