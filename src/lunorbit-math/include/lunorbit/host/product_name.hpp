// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// What a file made for others says it was made by (ADR-0034, decision 7): the library's own name is an internal one.
#include <string_view>

namespace lunorbit
{

inline constexpr std::string_view product_name{ "Luna Space's flight dynamics engine" };
inline constexpr std::string_view product_originator{
    "LUNA SPACE"
}; // a CCSDS message's ORIGINATOR where none is given

} // namespace lunorbit
