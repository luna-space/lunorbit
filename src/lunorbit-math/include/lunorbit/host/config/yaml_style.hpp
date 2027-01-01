// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Where a YAML text uses flow style (`{a: 1}`, `[a, b]`), for readers that take block style only (spec 0032 section
// 8.4: the case files of the analysis); tier H, compiled with the parser (target lunorbit::config,
// src/config_yaml.cpp).
#include <expected>
#include <string_view>
#include <vector>

#include "lunorbit/host/config/node.hpp"
#include "lunorbit/host/error.hpp"

namespace lunorbit::config
{

// The 1-based positions of the flow-style mappings and sequences in one YAML document, in document order (an inner
// one after the one holding it); none for block style throughout. A text that does not parse: parse_yaml's error.
[[nodiscard]] std::expected< std::vector< Position >, Error > flow_style(
    std::string_view text, std::string_view file = {} );

} // namespace lunorbit::config
