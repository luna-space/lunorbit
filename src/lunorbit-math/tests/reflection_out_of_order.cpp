// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Spec 0032 increment 1.9: a field table out of its type's order does not compile where the tables are checked by
// reflection (LUNORBIT_REFLECTION), and the error names the entry and the member. Never built: the test
// lunorbit_config_reflection_order (CMakeLists.txt) compiles it and expects that message.
#include <string>

#include "lunorbit/host/config/describe.hpp"

namespace test_reflection
{
struct Swapped
{
    double duration{};
    std::string name;
};
} // namespace test_reflection

template<>
struct lunorbit::config::Describe< test_reflection::Swapped >
{
    static constexpr std::string_view name = "Swapped";
    static constexpr std::string_view doc = "A table whose entries are not in its members' order.";
    static constexpr auto fields = std::tuple{
        field( "name", &test_reflection::Swapped::name, "The name." ),
        field( "duration", &test_reflection::Swapped::duration, "The duration.", units::time ),
    };
};

void visit()
{
    lunorbit::config::for_each_field< test_reflection::Swapped >( []( const auto& /*field*/ ) {} );
}
