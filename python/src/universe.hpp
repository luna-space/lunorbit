// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// A universe as a binding's argument (spec 0042 section 4.2): the description, and what its Python object keeps of
// the files it read and the models it built (dynamics::FlightModels), made at the first use and held in the object's
// dictionary, so that it lives and dies with the object. A binding that takes a `UniverseArg` in a
// `const dyn::UniverseDescription&`'s place has both, and its signature still names the class. A universe made from
// another (a copy, the resolved one, one with values set, a solution's) is returned as a `UniverseOut` and shares
// what the first keeps (section 4.5): the kept models are told apart by what they are built from, so a changed
// copy never flies another's.
#pragma once

#include <memory>
#include <utility>

#include <nanobind/nanobind.h>
#include <nanobind/stl/shared_ptr.h>

#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/universe.hpp"

namespace lunorbit_python
{

using KeptModels = std::shared_ptr< lunorbit::dynamics::FlightModels >;

// The attribute that holds a universe's kept models: no field's name, and no other attribute is taken (the class
// refuses them, scenario.cpp).
inline constexpr const char* kept_attribute = "_kept";

// What the universe's object keeps, made now where it has nothing yet. Called with the GIL; a Python error is raised
// where the object has no dictionary (no class but Universe is given here).
[[nodiscard]] inline KeptModels kept_models( nanobind::handle universe )
{
    namespace nb = nanobind;
    const nb::str name{ kept_attribute };
    if ( PyObject* found = PyObject_GetAttr( universe.ptr(), name.ptr() ); found != nullptr )
    {
        return nb::cast< KeptModels >( nb::steal( found ) );
    }
    PyErr_Clear();
    KeptModels kept = std::make_shared< lunorbit::dynamics::FlightModels >();
    const nb::object held = nb::cast( kept );
    // Past the class's own __setattr__, which takes fields alone.
    if ( PyObject_GenericSetAttr( universe.ptr(), name.ptr(), held.ptr() ) != 0 )
    {
        throw nb::python_error();
    }
    return kept;
}

// What an object keeps, given: a universe made from another, a scenario's universe. With the GIL.
inline void share_kept( nanobind::handle object, const KeptModels& kept )
{
    namespace nb = nanobind;
    if ( !kept )
    {
        return;
    }
    const nb::str name{ kept_attribute };
    const nb::object held = nb::cast( kept );
    if ( PyObject_GenericSetAttr( object.ptr(), name.ptr(), held.ptr() ) != 0 )
    {
        throw nb::python_error();
    }
}

// A universe a binding returns, with the kept models of the one it was made from.
struct UniverseOut
{
    lunorbit::dynamics::UniverseDescription description{};
    KeptModels kept{};
};

struct UniverseArg
{
    const lunorbit::dynamics::UniverseDescription* description{ nullptr };
    KeptModels kept{};

    [[nodiscard]] const lunorbit::dynamics::UniverseDescription& operator*() const noexcept { return *description; }
};

} // namespace lunorbit_python

namespace nanobind::detail
{

template<>
struct type_caster< lunorbit_python::UniverseArg >
{
    using Described = make_caster< lunorbit::dynamics::UniverseDescription >;

    // The class named as nanobind names it (epoch.hpp: text, not a type's placeholder).
    NB_TYPE_CASTER( lunorbit_python::UniverseArg, const_name( "lunorbit._lunorbit.universe.Universe" ) )

    bool from_python( handle src, uint8_t flags, cleanup_list* cleanup ) noexcept
    {
        Described described;
        if ( src.is_none() || !described.from_python( src, flags, cleanup ) )
        {
            return false;
        }
        value.description = &described.operator lunorbit::dynamics::UniverseDescription&();
        try
        {
            value.kept = lunorbit_python::kept_models( src );
        }
        catch ( ... )
        {
            PyErr_Clear();
            return false;
        }
        return true;
    }

    static handle from_cpp( const lunorbit_python::UniverseArg& u, rv_policy policy, cleanup_list* cleanup ) noexcept
    {
        return Described::from_cpp( *u.description, policy, cleanup );
    }
};

template<>
struct type_caster< lunorbit_python::UniverseOut >
{
    using Described = make_caster< lunorbit::dynamics::UniverseDescription >;

    NB_TYPE_CASTER( lunorbit_python::UniverseOut, const_name( "lunorbit._lunorbit.universe.Universe" ) )

    // Returned alone: no binding takes one.
    bool from_python( handle, uint8_t, cleanup_list* ) noexcept { return false; }

    static handle from_cpp( lunorbit_python::UniverseOut&& u, rv_policy, cleanup_list* cleanup ) noexcept
    {
        const handle made = Described::from_cpp( std::move( u.description ), rv_policy::move, cleanup );
        if ( !made.is_valid() )
        {
            return made;
        }
        try
        {
            lunorbit_python::share_kept( made, u.kept );
        }
        catch ( ... )
        {
            PyErr_Clear(); // the universe then keeps its own
        }
        return made;
    }

    static handle from_cpp( const lunorbit_python::UniverseOut& u, rv_policy policy, cleanup_list* cleanup ) noexcept
    {
        return from_cpp( lunorbit_python::UniverseOut{ u }, policy, cleanup );
    }
};

} // namespace nanobind::detail
