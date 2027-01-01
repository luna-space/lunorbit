// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// NAIF DAF container on an in-memory image (spec 0002: DAF file layout, parser requirements 1-3), of SPK files and of
// binary PCK files (spec 0034 section 2.1).
// Tier K (ADR-0025): no allocation, no exceptions, no I/O; a malformed image never causes an
// out-of-bounds read. Runs on the host and on board; GPU kernels use packs instead (spec 0002).
//
// Layout (NAIF DAF Required Reading): 1024-byte records. Record 1 is the file record: LOCIDW (8 chars,
// "DAF/SPK "), ND and NI (int32), LOCIFN (60 chars), FWARD, BWARD, FREE (int32), LOCFMT (8 chars,
// "LTL-IEEE" / "BIG-IEEE"), PRENUL (603 bytes), FTPSTR (28 bytes), PSTNUL. Summary records form a
// doubly linked list starting at FWARD: 3 control doubles (next, previous, count) followed by
// summaries of ND doubles and NI int32 packed into (NI + 1) / 2 doubles. Addresses are 1-based
// double-word indices into the file.

#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>

#include "lunorbit/config.hpp"
#include "lunorbit/expected.hpp"

namespace lunorbit::time_frames
{

namespace detail::daf_impl
{

// std::byteswap's (C++23), for the device's C++20 too (nvcc 12, spec 0031's wheels): the same bits.
template< class U >
[[nodiscard]] LUNORBIT_HD constexpr U byteswap( U u ) noexcept
{
    U out{ 0 };
    for ( std::size_t k = 0; k < sizeof( U ); ++k )
    {
        out = static_cast< U >( ( out << 8U ) | ( ( u >> ( 8U * k ) ) & U{ 0xFF } ) );
    }
    return out;
}
static_assert( byteswap( std::uint32_t{ 0x01020304U } ) == 0x04030201U );
static_assert( byteswap( std::uint64_t{ 0x0102030405060708ULL } ) == 0x0807060504030201ULL );

} // namespace detail::daf_impl

// Errors of the DAF and SPK readers (one enum for both levels; ADR-0008: small trivially copyable
// enums in tier K). `ok` doubles as the success value of status-only functions.
enum class [[nodiscard]] DafError : std::uint8_t
{
    Ok = 0,
    ImageSize,               // empty, or not a whole number of 1024-byte records
    NotADaf,                 // LOCIDW does not start with "DAF/"
    UnsupportedFormat,       // LOCFMT other than LTL-IEEE / BIG-IEEE (e.g. VAX)
    BadNdNi,                 // ND / NI out of range (SPK: ND = 2, NI = 6; PCK: ND = 2, NI = 5)
    FtpCorrupted,            // FTP validation string present but altered (ASCII-mode transfer)
    BadFileRecord,           // FWARD / BWARD / FREE out of range
    SummaryRecordOutOfRange, // summary list points outside the image
    SummaryListCycle,        // summary list does not terminate
    BadSummaryCount,         // summary count not an integer in range
    NotAnSpk,                // DAF of another kind (e.g. PCK)
    SegmentOutOfRange,       // segment addresses outside the image or inconsistent
    BadDirectory,            // type 2/3 directory inconsistent with the segment
    BadRecord,               // record MID not finite or RADIUS not positive
    NonfiniteCoefficients,   // NaN or infinity in a record
    TooManyCoefficients,     // more coefficients per component than supported
    TableTooSmall,           // caller's segment table has too little capacity
    UnsupportedType,         // segment type other than 2 and 3 (route to CALCEPH on the ground)
    UnsupportedFrame,        // frame other than J2000 (1) and ECLIPJ2000 (17)
    NoCoverage,              // no segment covers the epoch
    ChainTooLong,            // centre chain deeper than supported (or cyclic)
    NotAPck,                 // DAF of another kind than a binary PCK (spec 0034)
};

// Short English description, for logs and tier-H error messages.
LUNORBIT_HD constexpr const char* describe( DafError e ) noexcept
{
    switch ( e )
    {
    case DafError::Ok:
        return "ok";
    case DafError::ImageSize:
        return "image is not a whole number of 1024-byte DAF records";
    case DafError::NotADaf:
        return "not a DAF file (identification word)";
    case DafError::UnsupportedFormat:
        return "unsupported binary format (not LTL-IEEE or BIG-IEEE)";
    case DafError::BadNdNi:
        return "unexpected ND/NI";
    case DafError::FtpCorrupted:
        return "FTP validation string corrupted (file transferred in text mode?)";
    case DafError::BadFileRecord:
        return "file record pointers out of range";
    case DafError::SummaryRecordOutOfRange:
        return "summary record outside the file";
    case DafError::SummaryListCycle:
        return "summary record list does not terminate";
    case DafError::BadSummaryCount:
        return "invalid summary count";
    case DafError::NotAnSpk:
        return "DAF is not an SPK file";
    case DafError::SegmentOutOfRange:
        return "segment addresses outside the file";
    case DafError::BadDirectory:
        return "segment directory inconsistent";
    case DafError::BadRecord:
        return "record midpoint or radius invalid";
    case DafError::NonfiniteCoefficients:
        return "non-finite coefficients";
    case DafError::TooManyCoefficients:
        return "too many coefficients per component";
    case DafError::TableTooSmall:
        return "segment table capacity too small";
    case DafError::UnsupportedType:
        return "unsupported SPK segment type";
    case DafError::UnsupportedFrame:
        return "unsupported reference frame";
    case DafError::NoCoverage:
        return "no ephemeris coverage";
    case DafError::ChainTooLong:
        return "centre chain too long";
    case DafError::NotAPck:
        return "DAF is not a binary PCK file";
    }
    return "unknown";
}

enum class ByteOrder : std::uint8_t
{
    Little,
    Big,
};

inline constexpr std::size_t daf_record_bytes{ 1024 };
inline constexpr std::size_t daf_record_words{ 128 };
inline constexpr std::size_t daf_max_nd{ 8 };
inline constexpr std::size_t daf_max_ni{ 16 };

// FTP validation string (FTPSTR) at bytes 699..726 of the file record.
inline constexpr std::array< unsigned char, 28 > daf_ftp_string{ 'F',  'T',  'P',  'S',  'T',  'R',  ':',
                                                                 '\r', ':',  '\n', ':',  '\r', '\n', ':',
                                                                 '\r', 0x00, ':',  0x81, ':',  0x10, 0xce,
                                                                 ':',  'E',  'N',  'D',  'F',  'T',  'P' };

// One summary: ND doubles (SPK: start, end) and NI integers (SPK: target, centre, frame, type, first
// and last address).
struct DafSummary
{
    std::array< double, daf_max_nd > d{};
    std::array< std::int32_t, daf_max_ni > i{};
};

// Read-only view of a DAF image. Copyable; the image must outlive the view.
class DafImage
{
public:
    DafImage() = default;

    // Validates the file record (spec 0002, parser requirement 3, file-level part).
    [[nodiscard]] static Expected< DafImage, DafError > open( std::span< const std::byte > image ) noexcept
    {
        DafImage f{};
        f.bytes_ = image;
        if ( image.empty() || image.size() % daf_record_bytes != 0 )
        {
            return Unexpected{ DafError::ImageSize };
        }
        if ( !f.chars_equal( 0, "DAF/" ) )
        {
            return Unexpected{ DafError::NotADaf };
        }
        for ( std::size_t k{ 0 }; k < 4; ++k )
        {
            f.kind_[k] = static_cast< char >( image[4 + k] );
        }

        // Byte order from LOCFMT; files older than LOCFMT have blanks there: infer from ND.
        if ( f.chars_equal( 88, "LTL-IEEE" ) )
        {
            f.order_ = ByteOrder::Little;
        }
        else if ( f.chars_equal( 88, "BIG-IEEE" ) )
        {
            f.order_ = ByteOrder::Big;
        }
        else if ( f.chars_equal( 88, "VAX-" ) )
        {
            return Unexpected{ DafError::UnsupportedFormat };
        }
        else
        {
            f.order_ = ByteOrder::Little;
            f.swap_ = std::endian::native != std::endian::little;
            const std::int32_t nd_little{ f.int32_at( 8 ) };
            f.order_ = nd_little >= 0 && nd_little <= 124 ? ByteOrder::Little : ByteOrder::Big;
        }
        f.swap_ = ( f.order_ == ByteOrder::Little ) != ( std::endian::native == std::endian::little );

        const std::int32_t nd{ f.int32_at( 8 ) };
        const std::int32_t ni{ f.int32_at( 12 ) };
        if ( nd < 0 || ni < 2 || std::cmp_greater( nd, daf_max_nd ) || std::cmp_greater( ni, daf_max_ni ) )
        {
            return Unexpected{ DafError::BadNdNi };
        }
        f.nd_ = static_cast< std::size_t >( nd );
        f.ni_ = static_cast< std::size_t >( ni );

        // FTP string: checked when present (absent in files older than the FTP check).
        if ( f.chars_equal( 699, "FTPSTR:" ) )
        {
            for ( std::size_t k{ 0 }; k < daf_ftp_string.size(); ++k )
            {
                if ( static_cast< unsigned char >( image[699 + k] ) != daf_ftp_string[k] )
                {
                    return Unexpected{ DafError::FtpCorrupted };
                }
            }
        }

        const std::int32_t fward{ f.int32_at( 76 ) };
        const std::int32_t bward{ f.int32_at( 80 ) };
        const std::int32_t free{ f.int32_at( 84 ) };
        const auto records{ static_cast< std::int64_t >( f.records() ) };
        if ( fward < 2 || fward > records || bward < 2 || bward > records || free < 1 ||
             static_cast< std::int64_t >( free ) > records * static_cast< std::int64_t >( daf_record_words ) + 1 )
        {
            return Unexpected{ DafError::BadFileRecord };
        }
        f.fward_ = static_cast< std::size_t >( fward );
        return f;
    }

    [[nodiscard]] LUNORBIT_HD std::span< const std::byte > bytes() const noexcept { return bytes_; }

    // The same image read from a copy of bytes() at another address (e.g. in device memory, which the host
    // cannot validate). Precondition: `copy` holds the same bytes.
    [[nodiscard]] LUNORBIT_HD DafImage with_bytes( std::span< const std::byte > copy ) const noexcept
    {
        DafImage f{ *this };
        f.bytes_ = copy;
        return f;
    }

    [[nodiscard]] ByteOrder byte_order() const noexcept { return order_; }

    [[nodiscard]] std::size_t nd() const noexcept { return nd_; }

    [[nodiscard]] std::size_t ni() const noexcept { return ni_; }

    // File kind from LOCIDW, e.g. "SPK " or "PCK ".
    [[nodiscard]] bool is_kind( const char ( &kind )[5] ) const noexcept // NOLINT(*-avoid-c-arrays): literal
    {
        for ( std::size_t k{ 0 }; k < 4; ++k )
        {
            if ( kind_[k] != kind[k] )
            {
                return false;
            }
        }
        return true;
    }

    [[nodiscard]] std::size_t records() const noexcept { return bytes_.size() / daf_record_bytes; }

    [[nodiscard]] LUNORBIT_HD std::size_t words() const noexcept { return bytes_.size() / 8; }

    [[nodiscard]] std::size_t first_summary_record() const noexcept { return fward_; }

    // Double word at 1-based address. Precondition: 1 <= address <= words() (validated by callers).
    [[nodiscard]] LUNORBIT_HD double word( std::size_t address ) const noexcept
    {
        return double_at( ( address - 1 ) * 8 );
    }

    // Calls f( const DafSummary& ) -> DafError for every summary in list order; stops at the first error
    // returned by f. The list is validated first (record numbers in range, termination, counts), so f
    // never runs on a malformed list.
    template< class F >
    [[nodiscard]] DafError for_each_summary( const F& f ) const noexcept
    {
        if ( const DafError e{ validate_summary_list() }; e != DafError::Ok )
        {
            return e;
        }
        const std::size_t summary_words{ nd_ + ( ni_ + 1 ) / 2 };
        for ( std::size_t record{ fward_ }; record != 0; )
        {
            const std::size_t base{ ( record - 1 ) * daf_record_bytes };
            const auto count{ static_cast< std::size_t >( double_at( base + 16 ) ) };
            for ( std::size_t k{ 0 }; k < count; ++k )
            {
                const std::size_t s{ base + 24 + k * summary_words * 8 };
                DafSummary summary{};
                for ( std::size_t j{ 0 }; j < nd_; ++j )
                {
                    summary.d[j] = double_at( s + j * 8 );
                }
                for ( std::size_t j{ 0 }; j < ni_; ++j )
                {
                    summary.i[j] = int32_at( s + nd_ * 8 + j * 4 );
                }
                if ( const DafError e{ f( summary ) }; e != DafError::Ok )
                {
                    return e;
                }
            }
            record = static_cast< std::size_t >( double_at( base ) );
        }
        return DafError::Ok;
    }

    // Walks the summary record list without reading summaries: every record number in range, the list
    // terminates (no more summary records than records), counts are integers that fit a record.
    [[nodiscard]] DafError validate_summary_list() const noexcept
    {
        const std::size_t summary_words{ nd_ + ( ni_ + 1 ) / 2 };
        const std::size_t per_record{ ( daf_record_words - 3 ) / summary_words };
        std::size_t visited{ 0 };
        for ( std::size_t record{ fward_ }; record != 0; )
        {
            if ( record < 2 || record > records() )
            {
                return DafError::SummaryRecordOutOfRange;
            }
            if ( ++visited > records() )
            {
                return DafError::SummaryListCycle;
            }
            const std::size_t base{ ( record - 1 ) * daf_record_bytes };
            const double next{ double_at( base ) };
            if ( !is_count( double_at( base + 16 ), per_record ) )
            {
                return DafError::BadSummaryCount;
            }
            if ( !is_count( next, records() ) )
            {
                return DafError::SummaryRecordOutOfRange;
            }
            record = static_cast< std::size_t >( next );
        }
        return DafError::Ok;
    }

    // Raw readers with byte-order conversion. Precondition: offset + size <= bytes().size().
    [[nodiscard]] LUNORBIT_HD double double_at( std::size_t offset ) const noexcept
    {
        return std::bit_cast< double >( load< std::uint64_t >( offset ) );
    }

    [[nodiscard]] LUNORBIT_HD std::int32_t int32_at( std::size_t offset ) const noexcept
    {
        return std::bit_cast< std::int32_t >( load< std::uint32_t >( offset ) );
    }

private:
    template< class U >
    [[nodiscard]] LUNORBIT_HD U load( std::size_t offset ) const noexcept
    {
        std::array< std::byte, sizeof( U ) > raw{};
        for ( std::size_t k{ 0 }; k < sizeof( U ); ++k )
        {
            raw[k] = bytes_[offset + k];
        }
        const U u{ std::bit_cast< U >( raw ) };
        return swap_ ? detail::daf_impl::byteswap( u ) : u;
    }

    template< std::size_t N >
    [[nodiscard]] bool chars_equal(
        std::size_t offset,
        const char ( &text )[N] ) const noexcept // NOLINT(*-avoid-c-arrays): literal
    {
        for ( std::size_t k{ 0 }; k + 1 < N; ++k )
        {
            if ( static_cast< char >( bytes_[offset + k] ) != text[k] )
            {
                return false;
            }
        }
        return true;
    }

    // A non-negative integer value not above max, stored as a double.
    [[nodiscard]] static bool is_count( double x, std::size_t max ) noexcept
    {
        return std::isfinite( x ) && x >= 0.0 && x <= static_cast< double >( max ) && std::floor( x ) == x;
    }

    std::span< const std::byte > bytes_;
    std::array< char, 4 > kind_{};
    ByteOrder order_{ ByteOrder::Little };
    bool swap_{ false };
    std::size_t nd_{ 0 };
    std::size_t ni_{ 0 };
    std::size_t fward_{ 0 };
};

} // namespace lunorbit::time_frames
