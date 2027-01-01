// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Replaced global allocation functions that count allocations per thread (ADR-0028 open question:
// replaced operator new in the test binaries).
#include "alloc_counter.hpp"

#include <cstddef>
#include <cstdlib>
#include <new>

namespace
{

thread_local std::size_t count = 0; // NOLINT(*-avoid-non-const-global-variables): the counter itself

void* allocate( std::size_t n )
{
    ++count;
    if ( void* p{ std::malloc( n == 0 ? 1 : n ) } ) // NOLINT(*-no-malloc,*-owning-memory)
    {
        return p;
    }
    throw std::bad_alloc{};
}

void* allocate_aligned( std::size_t n, std::align_val_t al )
{
    ++count;
    const auto a = static_cast< std::size_t >( al );
    const std::size_t size = ( ( n == 0 ? 1 : n ) + a - 1 ) / a * a; // aligned_alloc: a multiple of a
    if ( void* p{ std::aligned_alloc( a, size ) } )                  // NOLINT(*-no-malloc,*-owning-memory)
    {
        return p;
    }
    throw std::bad_alloc{};
}

} // namespace

std::size_t lunorbit::dynamics::test::allocation_count() noexcept
{
    return count;
}

// NOLINTBEGIN(*-no-malloc,*-owning-memory,misc-new-delete-overloads)
void* operator new( std::size_t n )
{
    return allocate( n );
}

void* operator new[]( std::size_t n )
{
    return allocate( n );
}

void* operator new( std::size_t n, std::align_val_t al )
{
    return allocate_aligned( n, al );
}

void* operator new[]( std::size_t n, std::align_val_t al )
{
    return allocate_aligned( n, al );
}

void operator delete( void* p, std::align_val_t /*al*/ ) noexcept
{
    std::free( p );
}

void operator delete[]( void* p, std::align_val_t /*al*/ ) noexcept
{
    std::free( p );
}

void operator delete( void* p, std::size_t /*n*/, std::align_val_t /*al*/ ) noexcept
{
    std::free( p );
}

void operator delete[]( void* p, std::size_t /*n*/, std::align_val_t /*al*/ ) noexcept
{
    std::free( p );
}

void operator delete( void* p ) noexcept
{
    std::free( p );
}

void operator delete[]( void* p ) noexcept
{
    std::free( p );
}

void operator delete( void* p, std::size_t /*n*/ ) noexcept
{
    std::free( p );
}

void operator delete[]( void* p, std::size_t /*n*/ ) noexcept
{
    std::free( p );
}
// The nothrow forms too: every replaceable form must use the same allocator, or a sanitizer's own operator new
// pairs with this file's operator delete.
void* operator new( std::size_t n, const std::nothrow_t& /*tag*/ ) noexcept
{
    ++count;
    return std::malloc( n == 0 ? 1 : n );
}

void* operator new[]( std::size_t n, const std::nothrow_t& /*tag*/ ) noexcept
{
    ++count;
    return std::malloc( n == 0 ? 1 : n );
}

void* operator new( std::size_t n, std::align_val_t al, const std::nothrow_t& /*tag*/ ) noexcept
{
    const auto a = static_cast< std::size_t >( al );
    ++count;
    return std::aligned_alloc( a, ( ( n == 0 ? 1 : n ) + a - 1 ) / a * a );
}

void* operator new[]( std::size_t n, std::align_val_t al, const std::nothrow_t& /*tag*/ ) noexcept
{
    const auto a = static_cast< std::size_t >( al );
    ++count;
    return std::aligned_alloc( a, ( ( n == 0 ? 1 : n ) + a - 1 ) / a * a );
}

void operator delete( void* p, const std::nothrow_t& /*tag*/ ) noexcept
{
    std::free( p );
}

void operator delete[]( void* p, const std::nothrow_t& /*tag*/ ) noexcept
{
    std::free( p );
}

void operator delete( void* p, std::align_val_t /*al*/, const std::nothrow_t& /*tag*/ ) noexcept
{
    std::free( p );
}

void operator delete[]( void* p, std::align_val_t /*al*/, const std::nothrow_t& /*tag*/ ) noexcept
{
    std::free( p );
}
// NOLINTEND(*-no-malloc,*-owning-memory,misc-new-delete-overloads)
