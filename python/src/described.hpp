// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Described types in Python (ADR-0011, spec 0007 "Files and API parity"): document trees <-> Python objects, and the
// classes generated from the field tables (keyword constructors, fields, repr, to_dict / from_dict); shared by
// module.cpp (models) and runs.cpp (OD runs).
#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <deque>
#include <filesystem>
#include <format>
#include <functional>
#include <string>
#include <string_view>
#include <system_error>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include <nanobind/nanobind.h>

#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/node.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/host/config/suggest.hpp"
#include "lunorbit/host/config/tables.hpp"
#include "lunorbit/time_frames/host/config.hpp"

#include "common.hpp"
#include "epoch.hpp"

namespace lunorbit_python
{

namespace cfg = lunorbit::config;
using namespace nanobind::literals;

// Docstrings must outlive the module's types.
inline const char* keep( std::string text )
{
    static std::deque< std::string > store;
    return store.emplace_back( std::move( text ) ).c_str();
}

// ---- document trees <-> Python objects (dictionaries, lists, str, int, float, bool, None) -------------------

// Recursive over the tree (as deep as the description).
inline nb::object to_python( const cfg::Node& n ) // NOLINT(misc-no-recursion)
{
    switch ( n.kind )
    {
    case cfg::NodeKind::Null:
        return nb::none();
    case cfg::NodeKind::Scalar:
    {
        if ( n.quoted )
        {
            return nb::str( n.scalar.c_str() );
        }
        if ( n.scalar == "true" || n.scalar == "false" )
        {
            return nb::bool_( n.scalar == "true" );
        }
        std::int64_t i = 0;
        const auto [end, ec] = std::from_chars( n.scalar.data(), n.scalar.data() + n.scalar.size(), i );
        if ( ec == std::errc{} && end == n.scalar.data() + n.scalar.size() )
        {
            return nb::int_( i );
        }
        return nb::float_( cfg::Scalar< double >::read( n.scalar ).value_or( 0.0 ) );
    }
    case cfg::NodeKind::Map:
    {
        nb::dict d;
        for ( const cfg::Entry& e : n.entries )
        {
            d[e.key.c_str()] = to_python( e.value );
        }
        return d;
    }
    case cfg::NodeKind::Seq:
    {
        nb::list l;
        for ( const cfg::Node& item : n.items )
        {
            l.append( to_python( item ) );
        }
        return l;
    }
    }
    return nb::none();
}

// Recursive over nested dictionaries and lists.
inline cfg::Node from_python( nb::handle h ) // NOLINT(misc-no-recursion)
{
    if ( h.is_none() )
    {
        return cfg::Node{};
    }
    if ( nb::isinstance< nb::bool_ >( h ) )
    {
        return cfg::plain( nb::cast< bool >( h ) ? "true" : "false" );
    }
    if ( nb::isinstance< nb::int_ >( h ) )
    {
        return cfg::plain( nb::cast< std::string >( nb::str( h ) ) );
    }
    if ( nb::isinstance< nb::float_ >( h ) )
    {
        return cfg::plain( cfg::format_double( nb::cast< double >( h ) ) );
    }
    if ( nb::isinstance< nb::str >( h ) )
    {
        return cfg::quoted( nb::cast< std::string >( h ) );
    }
    if ( nb::isinstance< PyEpoch >( h ) )
    {
        return cfg::quoted( epoch_text( nb::cast< PyEpoch >( h ) ) ); // in its own scale: the field's reader checks it
    }
    if ( nb::isinstance< nb::dict >( h ) )
    {
        cfg::Node m = cfg::map();
        for ( auto [key, value] : nb::borrow< nb::dict >( h ) )
        {
            cfg::add( m, nb::cast< std::string >( nb::str( key ) ), from_python( value ) );
        }
        return m;
    }
    if ( nb::isinstance< nb::list >( h ) || nb::isinstance< nb::tuple >( h ) )
    {
        cfg::Node s = cfg::seq();
        for ( const nb::handle item : h )
        {
            s.items.push_back( from_python( item ) );
        }
        return s;
    }
    throw nb::type_error(
        std::format( "cannot convert {} to a description value", nb::cast< std::string >( nb::str( h.type() ) ) )
            .c_str() );
}

// ---- description classes from the field tables ----------------------------------------------------------------

// A field's name in Python (spec 0042 section 4.5, part 3): its key, with an underscore after it where the key is a
// keyword of Python (a prediction's `from`), which can be neither an attribute nor a keyword argument. to_dict and
// from_dict keep the document's key.
inline std::string python_name( std::string_view key )
{
    static constexpr std::array< std::string_view, 35 > keywords{
        "False", "None",     "True",  "and",    "as",   "assert", "async",  "await",    "break",
        "class", "continue", "def",   "del",    "elif", "else",   "except", "finally",  "for",
        "from",  "global",   "if",    "import", "in",   "is",     "lambda", "nonlocal", "not",
        "or",    "pass",     "raise", "return", "try",  "while",  "with",   "yield"
    };
    std::string name{ key };
    if ( std::ranges::find( keywords, key ) != keywords.end() )
    {
        name += '_';
    }
    return name;
}

template< class T >
std::string repr( const T& v, std::string_view name )
{
    std::string out = std::format( "{}(", name );
    bool first = true;
    const nb::object self = nb::cast( v );
    cfg::for_each_field< T >(
        [&]( const auto& f )
        {
            const std::string field = python_name( f.key );
            out += std::format(
                "{}{}={}", first ? "" : ", ", field,
                nb::cast< std::string >( nb::repr( self.attr( field.c_str() ) ) ) );
            first = false;
        } );
    return out + ")";
}

// What a field takes beside its own type's Python values (spec 0042 section 4.10 (1)): what its key holds in a
// document, where that is more than the value itself.
enum class DocumentForm : std::uint8_t
{
    None,
    Text,     // a quantity with its unit: "7000 km"
    Texts,    // a list of them
    Line,     // a type's line, or its long form's mapping
    Lines,    // a list of them
    Keyed,    // a mapping from names to lines or long forms
    Mapping,  // a type's fields
    Mappings, // a list of them, an entry with a name also by its name alone
};

template< class M >
struct without_optional : std::type_identity< M >
{
};
template< class M >
struct without_optional< std::optional< M > > : std::type_identity< M >
{
};

// The form of a field of type M; `marked`: the field has a unit, or its list is keyed by name.
template< class M >
consteval DocumentForm document_form( bool marked )
{
    using V = without_optional< M >::type;
    if constexpr ( std::same_as< V, double > )
    {
        return marked ? DocumentForm::Text : DocumentForm::None;
    }
    else if constexpr ( std::same_as< V, std::vector< double > > )
    {
        return marked ? DocumentForm::Texts : DocumentForm::None;
    }
    else if constexpr ( cfg::Lined< V > )
    {
        return DocumentForm::Line;
    }
    else if constexpr ( cfg::is_vector_v< V > )
    {
        using Item = V::value_type;
        if constexpr ( cfg::Lined< Item > )
        {
            return marked ? DocumentForm::Keyed : DocumentForm::Lines;
        }
        else
        {
            return cfg::Described< Item > || cfg::is_variant_v< Item > ? DocumentForm::Mappings : DocumentForm::None;
        }
    }
    else
    {
        return cfg::Described< V > || cfg::is_variant_v< V > ? DocumentForm::Mapping : DocumentForm::None;
    }
}

// The form in a signature, after the field's own type.
template< DocumentForm Form >
consteval auto form_name()
{
    using nb::detail::const_name;
    if constexpr ( Form == DocumentForm::Text )
    {
        return const_name( " | str" );
    }
    else if constexpr ( Form == DocumentForm::Texts )
    {
        return const_name( " | collections.abc.Sequence[str]" );
    }
    else if constexpr ( Form == DocumentForm::Line )
    {
        return const_name( " | str | dict" );
    }
    else if constexpr ( Form == DocumentForm::Lines || Form == DocumentForm::Mappings )
    {
        return const_name( " | collections.abc.Sequence[str | dict]" );
    }
    else if constexpr ( Form == DocumentForm::Keyed )
    {
        return const_name( " | dict[str, str | dict]" );
    }
    else if constexpr ( Form == DocumentForm::Mapping )
    {
        return const_name( " | dict" );
    }
    else
    {
        return const_name( "" );
    }
}

// Whether a value has the form's kind: a text, a mapping, a list.
[[nodiscard]] inline bool has_form( DocumentForm form, nb::handle value )
{
    const bool text = nb::isinstance< nb::str >( value );
    const bool mapping = nb::isinstance< nb::dict >( value );
    const bool list = nb::isinstance< nb::list >( value ) || nb::isinstance< nb::tuple >( value );
    switch ( form )
    {
    case DocumentForm::None:
        return false;
    case DocumentForm::Text:
        return text;
    case DocumentForm::Line:
        return text || mapping;
    case DocumentForm::Keyed:
    case DocumentForm::Mapping:
        return mapping;
    case DocumentForm::Texts:
    case DocumentForm::Lines:
    case DocumentForm::Mappings:
        return list;
    }
    return false;
}

// Whether a field's form is the marked one (document_form).
template< class F >
[[nodiscard]] constexpr bool is_marked( const F& f )
{
    return !f.unit.none() || f.by_key;
}

// A value set to a field of type M: as it is given, for field_value to take or to say why not; its type is M's in the
// signature and the stubs, with the document's form.
template< class M, DocumentForm Form = DocumentForm::None >
struct FieldArg
{
    nb::handle given{};
};

// Why a text is no epoch, in the words of what reads one (the shortest way from a date without a scale to one with it);
// none where the field holds something else, where the text would read, or where it is more than an epoch (a line with
// bounds or a sign, whose reader says which part is wrong).
template< class M >
[[nodiscard]] std::optional< std::string > epoch_refusal( nb::handle value )
{
    using V = without_optional< M >::type;
    if constexpr ( std::same_as< V, Tdb > || std::same_as< V, cfg::Adjustable< Tdb > > )
    {
        const auto text = nb::cast< std::string >( value );
        const auto read = parse_epoch_text( text );
        return read || text.find_first_of( "~=(|" ) != std::string::npos ? std::nullopt : std::optional{ read.error() };
    }
    return std::nullopt;
}

// A value as a field's type takes it from Python: a choice, or one of several types, by its name (an unknown name is a
// TypeError with the choices and the nearest), anything else by its caster; none where that does not take it.
template< class M >
std::optional< M > python_value( std::string_view type, std::string_view key, nb::handle value )
{
    if constexpr ( cfg::Chosen< M > )
    {
        if ( nb::isinstance< nb::str >( value ) )
        {
            const auto e = cfg::Scalar< M >::read( nb::cast< std::string >( value ) );
            if ( !e )
            {
                throw nb::type_error( std::format( "{}: {}: {}", type, key, e.error() ).c_str() );
            }
            return *e;
        }
    }
    else if constexpr ( cfg::is_variant_v< M > )
    {
        // One of several types by its name alone, as a file takes it (a thrust's `law="along_track"`): the types
        // whose fields may all be left out.
        if ( nb::isinstance< nb::str >( value ) )
        {
            M out{};
            cfg::ReadContext context{};
            if ( auto r = cfg::read( from_python( value ), std::string{ key }, out, context ); !r )
            {
                throw nb::type_error( std::format( "{}: {}: {}", type, key, r.error().message ).c_str() );
            }
            return out;
        }
    }
    else if constexpr ( cfg::is_optional_v< M > )
    {
        // An optional choice (a universe axes' `model`): its choices named as a choice's are; so an optional one of
        // several types.
        using V = M::value_type;
        if constexpr ( cfg::Chosen< V > || cfg::is_variant_v< V > )
        {
            if ( nb::isinstance< nb::str >( value ) )
            {
                return std::optional< M >{ std::in_place, python_value< V >( type, key, value ) };
            }
        }
    }
    M out{};
    return nb::try_cast< M >( value, out ) ? std::optional< M >{ std::in_place, std::move( out ) } : std::nullopt;
}

// A field's value as its key holds it in a document, by the documents' own reader, in the field's unit and against its
// limits; else what is wrong, each place by its key.
template< class T, class F >
[[nodiscard]] std::expected< typename F::member_type, std::string > document_value( const F& f, nb::handle value )
{
    cfg::Node n = cfg::map();
    cfg::add( n, std::string{ f.key }, from_python( value ) );
    T holder{};
    cfg::ReadContext context{ .collect = true };
    const auto read = cfg::detail::codec_impl::read_field( n, "", f, holder, context, {} );
    if ( read )
    {
        return std::move( holder.*( f.member ) );
    }
    std::string why = context.errors.empty() ? std::format( "{}: {}", read.error().path, read.error().message ) : "";
    for ( const auto& [at, e] : context.errors )
    {
        // A text has no lines: its position is the offset in it.
        why += std::format(
            "{}{}: {}{}", why.empty() ? "" : "; ", e.path, at.column > 0 ? std::format( "at {}: ", at.column + 1 ) : "",
            e.message );
    }
    return std::unexpected{ why };
}

// What is given to a field as its value: what its type takes from Python, then what its key holds in a document (a
// ValueError with the reader's words where it does not read), else a TypeError with the field.
template< class T, class F >
typename F::member_type field_value( std::string_view type, const F& f, nb::handle value )
{
    using M = F::member_type;
    const std::string key = python_name( f.key );
    if ( auto v = python_value< M >( type, key, value ) )
    {
        return std::move( *v );
    }
    const DocumentForm form = is_marked( f ) ? document_form< M >( true ) : document_form< M >( false );
    const bool text = nb::isinstance< nb::str >( value );
    if ( has_form( form, value ) )
    {
        auto read = document_value< T >( f, value );
        if ( read )
        {
            return std::move( *read );
        }
        const auto epoch = text ? epoch_refusal< M >( value ) : std::nullopt;
        throw nb::value_error(
            ( epoch ? std::format( "{}: {}: {}", type, key, *epoch ) : std::format( "{}: {}", type, read.error() ) )
                .c_str() );
    }
    if ( const auto epoch = text ? epoch_refusal< M >( value ) : std::nullopt )
    {
        throw nb::value_error( std::format( "{}: {}: {}", type, key, *epoch ).c_str() );
    }
    throw nb::type_error(
        std::format( "{}: {}: cannot take {}", type, key, nb::cast< std::string >( nb::repr( value ) ) ).c_str() );
}

// The same for a function's argument that becomes an object's field, found by its member (Impulse's `delta_v`).
template< class T, class M >
M member_value( std::string_view type, M T::* member, nb::handle value )
{
    std::optional< M > out;
    cfg::for_each_field< T >(
        [&]( const auto& f )
        {
            if constexpr ( std::same_as< typename std::remove_cvref_t< decltype( f ) >::member_type, M > )
            {
                if ( f.member == member )
                {
                    out.emplace( field_value< T >( type, f, value ) );
                }
            }
        } );
    return std::move( out ).value();
}

// A described value from what to_python made of it: a file's mapping, or the line of a type that has one.
template< class T >
T from_document( nb::handle d )
{
    T out{};
    cfg::ReadContext context{};
    if ( auto r = cfg::read( from_python( d ), "", out, context ); !r )
    {
        raise( r.error() );
    }
    return out;
}

// Copied and pickled as Python's own objects are (spec 0042 section 4.9 (2)): copy.copy and copy.deepcopy give what
// copy() gives, and a pickle holds the fields as a file's (to_dict).
template< class T >
void bind_copies( nb::class_< T >& c )
{
    c.def( "__copy__", []( const T& v ) { return T{ v }; } );
    c.def( "__deepcopy__", []( const T& v, const nb::handle& /*memo*/ ) { return T{ v }; }, "memo"_a );
    c.def( "__getstate__", []( const T& v ) { return to_python( cfg::write( v ) ); } );
    c.def( "__setstate__", []( T& self, nb::handle state ) { new ( &self ) T{ from_document< T >( state ) }; } );
}

// What every class with a field table has: == (bitwise), copy, to_dict and from_dict (the file's mapping). The
// averaged design's classes (transfers.cpp) take these alone, beside their own constructors (spec 0032 section 6.7).
template< class T >
nb::class_< T >& bind_table_methods( nb::class_< T >& c )
{
    c.def( "__eq__", []( const T& a, const T& b ) { return cfg::same( a, b ); } );
    c.def( "copy", []( const T& v ) { return T{ v }; } );
    bind_copies( c );
    c.def(
        "to_dict", []( const T& v ) { return to_python( cfg::write( v ) ); },
        "The fields as a dictionary, as in a file (values with units as text; defaults left out)." );
    c.def_static(
        "from_dict", []( nb::handle d ) { return from_document< T >( d ); }, "d"_a,
        "From a dictionary with the fields of a file (values with units as text)." );
    c.def_static(
        "table", []() { return to_python( cfg::tables< T >() ); },
        "The field table as data: this type's and every type it reaches." );
    return c;
}

// ---- the generated constructors' signatures (spec 0032 section 8.2) -------------------------------------------

// The constructors waiting for their signatures: defined once every class is bound (finish_described), so that a
// field's type names the class bound for it wherever in the module that is.
inline std::vector< std::function< void() > >& pending_constructors()
{
    static std::vector< std::function< void() > > pending;
    return pending;
}

template< class M >
std::string annotation();

template< class... A >
std::string alternatives( std::type_identity< std::variant< A... > > /*type*/ )
{
    // By its name alone too, where a type's fields may all be left out (field_value).
    std::string out = ( cfg::by_tag_alone< A >() || ... ) ? "str" : "";
    ( ( out += ( out.empty() ? "" : " | " ) + annotation< A >() ), ... );
    return out;
}

// A member type's Python annotation, as a keyword argument takes it: the class bound for it, else the value it is
// cast from (a choice and a reference by name).
template< class M >
std::string annotation()
{
    if constexpr ( cfg::is_optional_v< M > )
    {
        return annotation< typename M::value_type >() + " | None";
    }
    else
    {
        const nb::handle bound = nb::type< M >();
        const std::string name = bound.is_valid() ? nb::cast< std::string >( nb::type_name( bound ) ) : std::string{};
        if constexpr ( cfg::is_vector_v< M > )
        {
            const std::string items =
                std::format( "collections.abc.Sequence[{}]", annotation< typename M::value_type >() );
            return name.empty() ? items : std::format( "{} | {}", name, items );
        }
        else if constexpr ( cfg::is_variant_v< M > )
        {
            return alternatives( std::type_identity< M >{} );
        }
        else if constexpr ( cfg::FixedMatrix< M > )
        {
            return "numpy.typing.ArrayLike";
        }
        else if constexpr ( std::same_as< M, double > )
        {
            return "float";
        }
        else if constexpr ( std::same_as< M, bool > )
        {
            return "bool";
        }
        else if constexpr ( std::integral< M > )
        {
            return "int";
        }
        else if constexpr ( std::same_as< M, std::string > || cfg::is_ref_v< M > )
        {
            return "str";
        }
        else if constexpr ( std::same_as< M, std::filesystem::path > )
        {
            return "str | os.PathLike";
        }
        else if constexpr ( cfg::Chosen< M > )
        {
            return name.empty() ? std::string{ "str" } : std::format( "str | {}", name );
        }
        else
        {
            return name.empty() ? std::string{ "object" } : name;
        }
    }
}

// A field's annotation: its type's and the document's form (DocumentForm), None last.
template< class M >
std::string field_annotation( bool marked )
{
    using V = without_optional< M >::type;
    const std::string form = marked ? std::string{ form_name< document_form< M >( true ) >().text }
                                    : std::string{ form_name< document_form< M >( false ) >().text };
    return annotation< V >() + form + ( cfg::is_optional_v< M > ? " | None" : "" );
}

// A field's default in the signature: the value of a number, a flag, a text, a choice (its name) or an absent
// optional, else `...`.
template< class M >
std::string default_text( const M& v )
{
    if constexpr ( cfg::is_optional_v< M > )
    {
        if ( !v )
        {
            return "None";
        }
        return "...";
    }
    else if constexpr (
        std::same_as< M, double > || std::same_as< M, bool > || std::same_as< M, std::string > ||
        (std::integral< M > && !std::same_as< M, bool >))
    {
        if constexpr ( std::same_as< M, double > )
        {
            if ( !std::isfinite( v ) )
            {
                return "...";
            }
        }
        return nb::cast< std::string >( nb::repr( nb::cast( v ) ) );
    }
    else if constexpr ( cfg::Chosen< M > )
    {
        return nb::cast< std::string >( nb::repr( nb::str( cfg::Scalar< M >::write( v ).scalar.c_str() ) ) );
    }
    else
    {
        return "...";
    }
}

// def __init__(self, *, key: type = default, ...) -> None, from the table; a type without fields takes nothing (a bare
// star before nothing is not Python).
template< class T >
std::string constructor_signature()
{
    std::string fields;
    const T defaults{};
    cfg::for_each_field< T >(
        [&]( const auto& f )
        {
            using M = std::remove_cvref_t< decltype( f ) >::member_type;
            fields += std::format(
                ", {}: {} = {}", python_name( f.key ), field_annotation< M >( is_marked( f ) ),
                default_text( defaults.*( f.member ) ) );
        } );
    return std::format( "def __init__(self{}{}) -> None", fields.empty() ? "" : ", *", fields );
}

// Defines the constructors waiting for their signatures; module init calls it after every class is bound.
inline void finish_described()
{
    for ( const auto& define : pending_constructors() )
    {
        define();
    }
    pending_constructors().clear();
}

// The generated constructor: every field a keyword argument (a choice by its name, anything else by its caster),
// omitted ones at their defaults; its signature from the table.
template< class T >
void define_constructor( nb::class_< T >& c )
{
    c.def(
        "__init__",
        []( T* self, const nb::kwargs& kwargs )
        {
            new ( self ) T{};
            for ( auto [key, value] : kwargs )
            {
                const auto k = nb::cast< std::string >( key );
                bool known = false;
                cfg::for_each_field< T >(
                    [&]( const auto& f )
                    {
                        if ( python_name( f.key ) == k )
                        {
                            self->*( f.member ) = field_value< T >( cfg::Describe< T >::name, f, value );
                            known = true;
                        }
                    } );
                if ( !known )
                {
                    throw nb::type_error(
                        std::format( "{}: unknown field '{}'", cfg::Describe< T >::name, k ).c_str() );
                }
            }
        },
        nb::sig( keep( constructor_signature< T >() ) ) );
}

template< class T, class... Options >
nb::class_< T > bind_described( nb::module_& m, const char* name, const Options&... options )
{
    // `options`: nanobind's own for the class (nb::dynamic_attr() for the universe's kept models).
    nb::class_< T > c( m, name, keep( std::string{ cfg::Describe< T >::doc } ), options... );
    // Name( field=value, ... ): every field is a keyword argument; omitted ones keep their defaults. Defined by
    // finish_described, with its signature from the table.
    pending_constructors().emplace_back( [c]() mutable { define_constructor< T >( c ); } );
    cfg::for_each_field< T >(
        [&]( const auto& f )
        {
            const std::string doc =
                f.unit.none() ? std::string{ f.doc } : std::format( "{} [{}]", f.doc, f.unit.symbol );
            using M = std::remove_cvref_t< decltype( std::declval< T& >().*f.member ) >;
            const auto define = [&]< DocumentForm Form >( std::integral_constant< DocumentForm, Form > /*form*/ )
            {
                // `field`: an entry of Describe< T >'s own table, which outlives the class.
                c.def_prop_rw(
                    keep( python_name( f.key ) ), [p = f.member]( const T& v ) -> const M& { return v.*p; },
                    [field = &f, name]( T& v, FieldArg< M, Form > value )
                    { v.*( field->member ) = field_value< T >( name, *field, value.given ); }, keep( doc ) );
            };
            constexpr DocumentForm marked = document_form< M >( true );
            constexpr DocumentForm unmarked = document_form< M >( false );
            if ( marked == unmarked || is_marked( f ) )
            {
                define( std::integral_constant< DocumentForm, marked >{} );
            }
            else
            {
                define( std::integral_constant< DocumentForm, unmarked >{} );
            }
        } );
    c.def( "__repr__", [name]( const T& v ) { return repr( v, name ); } );
    bind_table_methods( c );
    return c;
}

// A list of named entries by a name (spec 0042 section 4.2): its entry, whether it has one, the names.
template< class T >
void bind_names( nb::class_< std::vector< T > >& list, const char* what )
{
    list.def(
            "__getitem__",
            [what]( std::vector< T >& entries, std::string_view name ) -> T&
            {
                const auto found = std::ranges::find( entries, name, &T::name );
                if ( found == entries.end() )
                {
                    std::vector< std::string > names;
                    std::string defined;
                    for ( const T& e : entries )
                    {
                        defined += defined.empty() ? e.name : ", " + e.name;
                        names.push_back( e.name );
                    }
                    throw nb::key_error(
                        std::format(
                            "no {} named '{}' ({}){}", what, name,
                            defined.empty() ? "none defined" : "defined: " + defined, cfg::did_you_mean( name, names ) )
                            .c_str() );
                }
                return *found;
            },
            "name"_a, nb::rv_policy::reference_internal, "The entry of that name." )
        .def(
            "__contains__", []( const std::vector< T >& entries, std::string_view name )
            { return std::ranges::find( entries, name, &T::name ) != entries.end(); }, "name"_a )
        .def(
            "__contains__", []( const std::vector< T >& /*entries*/, nb::handle /*other*/ ) { return false; },
            "other"_a )
        .def(
            "names",
            []( const std::vector< T >& entries )
            {
                std::vector< std::string > names;
                names.reserve( entries.size() );
                for ( const T& e : entries )
                {
                    names.push_back( e.name );
                }
                return names;
            },
            "The entries' names, in their order." );
}

} // namespace lunorbit_python

namespace nanobind::detail
{

// None is a value where it is one of the field's.
template< class M, lunorbit_python::DocumentForm Form >
struct has_arg_defaults< lunorbit_python::FieldArg< M, Form > > : has_arg_defaults< M >
{
};

template< class M, lunorbit_python::DocumentForm Form >
struct type_caster< lunorbit_python::FieldArg< M, Form > >
{
    // Its type's name and the form's; an optional field's own type, nanobind writing the `| None` of an argument that
    // takes None. The value is taken as it is given: NB_TYPE_CASTER's members with a type of two parameters.
    using Given = lunorbit_python::FieldArg< M, Form >;
    NB_TYPE_CASTER( Given, make_caster< remove_opt_mono_t< M > >::Name + lunorbit_python::form_name< Form >() )

    bool from_python( handle src, uint32_t /*flags*/, cleanup_list* /*cleanup*/ ) noexcept
    {
        value.given = src;
        return true;
    }
};

} // namespace nanobind::detail
