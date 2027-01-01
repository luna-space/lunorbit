// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Python bindings shared by every solve (the scenario's, spec 0032, and the transfer design's, specs 0028 to 0031):
// the sparse SQP's report of an iteration and its diagnosis (spec 0028 revision 14 and (53)), and the CUDA devices
// of this build (lunorbit.cuda, cuda_devices). Built with or without LUNORBIT_TRANSFER_DESIGN.
#include <format>
#include <string>

#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include "lunorbit/problem/host/sparse_sqp.hpp"
#include "lunorbit/problem/host/sqp_diagnosis.hpp"

#include "common.hpp"

#ifdef LUNORBIT_PYTHON_CUDA
#include "lunorbit/gpu/host/device.hpp"
#endif

namespace lunorbit_python
{
// The file's own names in a namespace of their own (LUNORBIT_UNITY_BUILD), the module's entry point forwarding below.
namespace lunorbit_unity_id
{
namespace
{

namespace pr = lunorbit::problem;

// Spec 0028 revision 14 and (53): the SQP's report of an iteration, and the diagnosis.
void bind_report( nb::module_& m )
{
    nb::class_< pr::SqpIteration >(
        m, "SqpIteration",
        "One iteration of the sparse SQP (spec 0028 revision 14): the point's objective, infeasibility (the largest "
        "constraint's violation over its tolerance: 1 or less is met) and stationarity (19); the step from it: its "
        "length, alpha (the share the line search took; 0: the last row), taken (how LUNOPT 0.4.0's filter took the "
        "step: 'f' for the objective, 'h' for the violation, ' ' none), the regularisation; hessian (evaluated anew "
        "after the step); the evaluations so far and the seconds since the start; restoration (an iteration of LUNOPT "
        "0.3.0's feasibility restoration, ADR-0030), fallback (an iteration of LUNOPT 0.12.0's feasibility fallback). "
        "penalty is 0: the l1 merit's penalty until LUNOPT 0.4.0, kept for the readers of older wheels. str() is its "
        "line of the log (sqp_heading())." )
        .def_ro( "iteration", &pr::SqpIteration::iteration )
        .def_ro( "objective", &pr::SqpIteration::objective )
        .def_ro( "infeasibility", &pr::SqpIteration::infeasibility )
        .def_ro( "stationarity", &pr::SqpIteration::stationarity )
        .def_ro( "step", &pr::SqpIteration::step )
        .def_ro( "alpha", &pr::SqpIteration::alpha )
        .def_ro( "regularisation", &pr::SqpIteration::regularisation )
        .def_prop_ro( "taken", []( const pr::SqpIteration& it ) { return std::string( 1, it.taken ); } )
        .def_prop_ro( "penalty", []( const pr::SqpIteration& ) { return 0.0; } )
        .def_ro( "hessian", &pr::SqpIteration::hessian )
        .def_ro( "evaluations", &pr::SqpIteration::evaluations )
        .def_ro( "seconds", &pr::SqpIteration::seconds )
        .def_ro( "restoration", &pr::SqpIteration::restoration )
        .def_ro( "fallback", &pr::SqpIteration::fallback )
        .def( "__str__", []( const pr::SqpIteration& it ) { return pr::sqp_line( it ); } );
    m.def( "sqp_heading", &pr::sqp_heading, "The heading of the SQP's log, above str( SqpIteration )'s lines." );
    nb::class_< pr::SqpConstraintReport >(
        m, "SqpConstraintReport",
        "A constraint in the diagnosis: name, violation (( g - target ) / tolerance), multiplier (d f / d target), "
        "price (| lambda | tolerance)." )
        .def_ro( "name", &pr::SqpConstraintReport::name )
        .def_ro( "violation", &pr::SqpConstraintReport::violation )
        .def_ro( "multiplier", &pr::SqpConstraintReport::multiplier )
        .def_ro( "price", &pr::SqpConstraintReport::price );
    nb::class_< pr::SqpUnknownReport >(
        m, "SqpUnknownReport",
        "An unknown in the diagnosis: name, value, residual (its stationarity residual, relative; at a bound the "
        "bound's multiplier), bound ('lower', 'upper' or '')." )
        .def_ro( "name", &pr::SqpUnknownReport::name )
        .def_ro( "value", &pr::SqpUnknownReport::value )
        .def_ro( "residual", &pr::SqpUnknownReport::residual )
        .def_ro( "bound", &pr::SqpUnknownReport::bound );
    nb::class_< pr::SqpConstraintFamily >(
        m, "SqpConstraintFamily",
        "A family of constraints (their names without indices): count, the worst violation and the highest price, "
        "and which." )
        .def_ro( "family", &pr::SqpConstraintFamily::family )
        .def_ro( "count", &pr::SqpConstraintFamily::count )
        .def_ro( "violation", &pr::SqpConstraintFamily::violation )
        .def_ro( "worst", &pr::SqpConstraintFamily::worst )
        .def_ro( "price", &pr::SqpConstraintFamily::price )
        .def_ro( "priciest", &pr::SqpConstraintFamily::priciest );
    nb::class_< pr::SqpUnknownFamily >(
        m, "SqpUnknownFamily",
        "A family of unknowns: count, at_bounds, the largest stationarity residual (relative) and which." )
        .def_ro( "family", &pr::SqpUnknownFamily::family )
        .def_ro( "count", &pr::SqpUnknownFamily::count )
        .def_ro( "at_bounds", &pr::SqpUnknownFamily::at_bounds )
        .def_ro( "residual", &pr::SqpUnknownFamily::residual )
        .def_ro( "unsettled", &pr::SqpUnknownFamily::unsettled );
    nb::class_< pr::SqpDiagnosis >(
        m, "SqpDiagnosis",
        "What holds an optimisation back at its last point (spec 0028 (53)): the families of constraints and "
        "unknowns; the constraints violated (the worst first) and priced (the highest first: the prohibitive ones); "
        "the unknowns at a bound and unsettled; the constraints' Jacobian's rank, the constraints it finds dependent, "
        "the unknowns nothing depends on; least_squares where the multipliers are the least-squares ones. str() is "
        "the text." )
        .def_ro( "constraint_families", &pr::SqpDiagnosis::constraint_families )
        .def_ro( "unknown_families", &pr::SqpDiagnosis::unknown_families )
        .def_ro( "least_squares", &pr::SqpDiagnosis::least_squares )
        .def_ro( "violated", &pr::SqpDiagnosis::violated )
        .def_ro( "priced", &pr::SqpDiagnosis::priced )
        .def_ro( "at_bounds", &pr::SqpDiagnosis::at_bounds )
        .def_ro( "unsettled", &pr::SqpDiagnosis::unsettled )
        .def_ro( "constraints", &pr::SqpDiagnosis::constraints )
        .def_ro( "rank", &pr::SqpDiagnosis::rank )
        .def_ro( "dependent", &pr::SqpDiagnosis::dependent )
        .def_ro( "unused", &pr::SqpDiagnosis::unused )
        .def( "__str__", []( const pr::SqpDiagnosis& d ) { return pr::describe( d ); } );
}

// The CUDA devices of this build (spec 0029; device='gpu').
void bind_devices( nb::module_& m )
{
    m.attr( "cuda" ) =
#ifdef LUNORBIT_PYTHON_CUDA
        true;
#else
        false;
#endif
    m.def(
        "cuda_devices",
        []
        {
            nb::list out;
#ifdef LUNORBIT_PYTHON_CUDA
            for ( int k = 0; k < lunorbit::gpu::device_count(); ++k )
            {
                const auto info = lunorbit::gpu::device_info( k );
                if ( !info )
                {
                    continue;
                }
                nb::dict d;
                d["index"] = info->index;
                d["name"] = info->name;
                d["compute_capability"] = std::format( "{}.{}", info->compute_major, info->compute_minor );
                d["multiprocessors"] = info->multiprocessors;
                d["memory_bytes"] = info->memory_bytes;
                out.append( d );
            }
#endif
            return out;
        },
        "The CUDA devices `device='gpu'` can use: for each its index, name, compute capability, multiprocessors and "
        "memory [bytes]. Empty where lunorbit is built without CUDA (lunorbit.cuda False), without a driver or without "
        "a "
        "device." );
}

void bind_solver( nb::module_& m, nb::module_& problem )
{
    bind_report( problem );
    bind_devices( m );
}

} // namespace
} // namespace lunorbit_unity_id

void bind_solver( nb::module_& m, nb::module_& problem )
{
    lunorbit_unity_id::bind_solver( m, problem );
}

} // namespace lunorbit_python
