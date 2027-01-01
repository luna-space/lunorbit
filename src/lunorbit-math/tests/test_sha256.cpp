// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// SHA-256 (spec 0018 test 8): FIPS 180-4's examples (appendix B) and the NIST long message, in one update and in
// pieces; a file.
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <string>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/host/sha256.hpp"

namespace lunorbit_unity_id
{

TEST_CASE( "SHA-256 against FIPS 180-4 (spec 0018 test 8)", "[sha256]" )
{
    CHECK( lunorbit::sha256_hex( "" ) == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855" );
    CHECK( lunorbit::sha256_hex( "abc" ) == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad" );
    CHECK(
        lunorbit::sha256_hex( "abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq" ) ==
        "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1" );
    // A million "a", in pieces that straddle the blocks.
    lunorbit::Sha256 s;
    const std::string piece( 1000, 'a' );
    for ( int i = 0; i < 1000; ++i )
    {
        s.update( piece );
    }
    CHECK( s.hex() == "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0" );
    // 55, 56 and 64 bytes: the padding's edge cases, against the same digests computed in one piece.
    for ( const std::size_t n :
          { std::size_t{ 55 }, std::size_t{ 56 }, std::size_t{ 63 }, std::size_t{ 64 }, std::size_t{ 65 } } )
    {
        const std::string text( n, 'x' );
        lunorbit::Sha256 a;
        a.update( text.substr( 0, n / 2 ) );
        a.update( text.substr( n / 2 ) );
        CHECK( a.hex() == lunorbit::sha256_hex( text ) );
    }
    // A file.
    const auto path = std::filesystem::temp_directory_path() / "lunorbit_sha256_test.txt";
    {
        std::ofstream out{ path, std::ios::binary };
        out << "abc";
    }
    CHECK( lunorbit::sha256_file( path ).value() == lunorbit::sha256_hex( "abc" ) );
    std::filesystem::remove( path );
    CHECK_FALSE( lunorbit::sha256_file( "/nonexistent/file" ) );
}

} // namespace lunorbit_unity_id
