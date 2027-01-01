// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Reading YAML into a document tree (spec 0007, "YAML library"), tier H, compiled (target lunorbit::config). The
// YAML library (rapidyaml) stays inside src/config_yaml.cpp (ADR-0020 item 7).
#include <expected>
#include <filesystem>
#include <string>
#include <string_view>

#include "lunorbit/host/config/node.hpp"
#include "lunorbit/host/error.hpp"

namespace lunorbit::config
{

// One YAML document as a tree with 1-based positions; `file` names the text in positions and messages.
// Plain empty, ~ and null values are NodeKind::Null. Anchors, aliases and tags are errors.
[[nodiscard]] std::expected< Node, Error > parse_yaml( std::string_view text, std::string_view file = {} );

// A result document as a tree. The engine's version was written under its former name's key, `ngfd_version`, before
// 0.66.0 (ADR-0034): that key at the top reads as `engine_version`.
[[nodiscard]] std::expected< Node, Error > parse_result( std::string_view text, std::string_view file = {} );

// The whole file as text.
[[nodiscard]] std::expected< std::string, Error > read_file( const std::filesystem::path& file );

} // namespace lunorbit::config
