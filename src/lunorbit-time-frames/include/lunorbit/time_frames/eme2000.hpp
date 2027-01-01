// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// EME2000, the dynamical mean equator and equinox of J2000.0, against the GCRF (spec 0042 section 4.10 (5)): the frame
// bias B of Kaplan, "The IAU Resolutions on Astronomical Reference Systems, Time Scales, and Earth Rotation Models", US
// Naval Observatory Circular 179 (2005), section 3.5, with the offsets of the pole and of the equinox that it takes
// from the IERS Conventions (2003),
//     B = R1( -eta0 ) R2( xi0 ) R3( d_alpha0 ),   r_EME2000 = B r_GCRF:
// a turn by 23 mas, 0.8 m at 7000 km and 4.7 m at the geostationary radius. (The FK5 catalogue's own axes have other
// offsets, and a slow spin; a message's EME2000 is not they.) Tier K.
#include "lunorbit/config.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/axes.hpp"

namespace lunorbit::time_frames
{

// The GCRF's axes to EME2000's: constant.
[[nodiscard]] LUNORBIT_HD inline Mat3< double > gcrf_to_eme2000() noexcept
{
    constexpr double milliarcsecond = 4.848136811095359935899141e-9; // [rad]
    constexpr double xi0 = -16.6170 * milliarcsecond;
    constexpr double eta0 = -6.8192 * milliarcsecond;
    constexpr double d_alpha0 = -14.6 * milliarcsecond;
    return detail::axes_impl::product(
        detail::axes_impl::product( rotation_x( -eta0 ), rotation_y( xi0 ) ), rotation_z( d_alpha0 ) );
}

} // namespace lunorbit::time_frames
