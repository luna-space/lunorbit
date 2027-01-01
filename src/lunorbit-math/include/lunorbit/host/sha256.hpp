// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// SHA-256 (FIPS 180-4, section 6.2), tier H: checksums of input files in the products (spec 0018, ADR-0019): with the
// run description, they identify what a product was computed from.
//
//   const std::string hex = lunorbit::sha256_hex( "abc" );                 // "ba7816bf..."
//   const auto file_hex = lunorbit::sha256_file( "model.yaml" ).value();
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <format>
#include <fstream>
#include <span>
#include <string>
#include <string_view>

#include "lunorbit/host/error.hpp"

namespace lunorbit
{

class Sha256
{
public:
    void update( std::span< const std::byte > bytes ) noexcept
    {
        for ( const std::byte b : bytes )
        {
            block_[fill_++] = static_cast< std::uint8_t >( b );
            if ( fill_ == 64 )
            {
                compress();
                fill_ = 0;
            }
            ++length_;
        }
    }

    void update( std::string_view text ) noexcept { update( std::as_bytes( std::span{ text.data(), text.size() } ) ); }

    // The digest of what was updated so far, as 64 lowercase hex digits (padding on a copy: update may go on).
    [[nodiscard]] std::string hex() const
    {
        Sha256 s = *this;
        const std::uint64_t bits = s.length_ * 8;
        std::array< std::uint8_t, 1 > one{ 0x80 };
        s.update( std::as_bytes( std::span{ one } ) );
        s.length_ -= 1;
        while ( s.fill_ != 56 )
        {
            std::array< std::uint8_t, 1 > zero{ 0 };
            s.update( std::as_bytes( std::span{ zero } ) );
            s.length_ -= 1;
        }
        std::array< std::uint8_t, 8 > tail{};
        for ( std::size_t i = 0; i < 8; ++i )
        {
            tail[i] = static_cast< std::uint8_t >( bits >> ( 56 - 8 * i ) );
        }
        s.update( std::as_bytes( std::span{ tail } ) );
        std::string out;
        for ( const std::uint32_t h : s.state_ )
        {
            out += std::format( "{:08x}", h );
        }
        return out;
    }

private:
    static constexpr std::array< std::uint32_t, 64 > k{
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
        0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
        0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
        0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
        0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
        0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
        0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2
    };

    // Section 6.2.2 on one 512-bit block.
    void compress() noexcept
    {
        std::array< std::uint32_t, 64 > w{};
        for ( std::size_t t = 0; t < 16; ++t )
        {
            w[t] = ( std::uint32_t{ block_[4 * t] } << 24 ) | ( std::uint32_t{ block_[4 * t + 1] } << 16 ) |
                   ( std::uint32_t{ block_[4 * t + 2] } << 8 ) | std::uint32_t{ block_[4 * t + 3] };
        }
        for ( std::size_t t = 16; t < 64; ++t )
        {
            const std::uint32_t s0 = std::rotr( w[t - 15], 7 ) ^ std::rotr( w[t - 15], 18 ) ^ ( w[t - 15] >> 3 );
            const std::uint32_t s1 = std::rotr( w[t - 2], 17 ) ^ std::rotr( w[t - 2], 19 ) ^ ( w[t - 2] >> 10 );
            w[t] = w[t - 16] + s0 + w[t - 7] + s1;
        }
        std::array< std::uint32_t, 8 > v = state_;
        for ( std::size_t t = 0; t < 64; ++t )
        {
            const std::uint32_t s1 = std::rotr( v[4], 6 ) ^ std::rotr( v[4], 11 ) ^ std::rotr( v[4], 25 );
            const std::uint32_t ch = ( v[4] & v[5] ) ^ ( ~v[4] & v[6] );
            const std::uint32_t t1 = v[7] + s1 + ch + k[t] + w[t];
            const std::uint32_t s0 = std::rotr( v[0], 2 ) ^ std::rotr( v[0], 13 ) ^ std::rotr( v[0], 22 );
            const std::uint32_t maj = ( v[0] & v[1] ) ^ ( v[0] & v[2] ) ^ ( v[1] & v[2] );
            const std::uint32_t t2 = s0 + maj;
            v[7] = v[6];
            v[6] = v[5];
            v[5] = v[4];
            v[4] = v[3] + t1;
            v[3] = v[2];
            v[2] = v[1];
            v[1] = v[0];
            v[0] = t1 + t2;
        }
        for ( std::size_t i = 0; i < 8; ++i )
        {
            state_[i] += v[i];
        }
    }

    std::array< std::uint32_t, 8 > state_{ 0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
                                           0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19 };
    std::array< std::uint8_t, 64 > block_{};
    std::size_t fill_{ 0 };
    std::uint64_t length_{ 0 }; // bytes
};

[[nodiscard]] inline std::string sha256_hex( std::string_view text )
{
    Sha256 s;
    s.update( text );
    return s.hex();
}

[[nodiscard]] inline std::expected< std::string, Error > sha256_file( const std::filesystem::path& path )
{
    std::ifstream in{ path, std::ios::binary };
    if ( !in )
    {
        return std::unexpected{ Error{ .component = "sha256",
                                       .message = std::format( "cannot open '{}'", path.string() ) } };
    }
    Sha256 s;
    std::array< char, 65536 > buffer{};
    while ( in.read( buffer.data(), static_cast< std::streamsize >( buffer.size() ) ) || in.gcount() > 0 )
    {
        s.update( std::as_bytes( std::span{ buffer.data(), static_cast< std::size_t >( in.gcount() ) } ) );
    }
    return s.hex();
}

} // namespace lunorbit
