# Automatic differentiation

lunorbit computes exact derivatives of your code with **dual numbers**
(forward-mode automatic differentiation): numbers that carry derivative
columns along with their value, updated by the chain rule in every operation.
No finite-difference steps, no hand-written partials.

The usual way in is `lunorbit::ad`: one call evaluates a function and returns its
value and its derivatives with respect to each input. The dual numbers it uses
are described further down, for when you need them directly.

The complete program is [`examples/autodiff.cpp`](../../examples/autodiff.cpp).
Headers: `lunorbit/math/host/ad.hpp` (`lunorbit::ad`), `lunorbit/math/eigen.hpp` (vectors such as
`Vec3d`), `lunorbit/math/real.hpp` and `lunorbit/math/vector_ops.hpp` (functions),
`lunorbit/math/host/format.hpp` (printing).

## 1. Write the function once, for any scalar type

<!-- example: examples/autodiff.cpp#functions -->
```cpp
// Written once for any scalar type: double, or a dual number that carries derivatives along.
const auto f = []( const auto& x ) { return lunorbit::sin( x ) * lunorbit::exp( 0.5 * x ); };

// Potential and acceleration of a point mass, with the gravitational parameter as an input.
const auto potential = []( const auto& r, const auto& mu ) { return mu / lunorbit::norm( r ); };

const auto acceleration = []( const auto& r, const auto& mu )
{
    using T = lunorbit::ScalarOf< decltype( r ) >;
    const T r2 = lunorbit::squared_norm( r );
    const T k = -mu / ( r2 * lunorbit::sqrt( r2 ) );
    return Vec3< T >{ k * r };
};
```

The functions are generic lambdas: `auto` parameters let them run with `double`
and with dual numbers. Rules:

- **lunorbit's functions:** `lunorbit::sin`, `lunorbit::sqrt`, `lunorbit::exp`, `lunorbit::norm`,
  `lunorbit::squared_norm` and so on, never `std::sin`. They work for every scalar
  type. Write them qualified: after `using namespace lunorbit;`, an unqualified
  `sin( x )` with a `double` calls the C library's `sin` instead.
- **Constants as `double` literals:** `0.5 * x`, `2.0 * x`. With a dual number,
  an integer (`2 * x`) does not compile, on purpose.
- **Return a vector, not an expression of local variables.** `return Vec3< T >{
  k * r };`, not `return k * r;`: an Eigen expression would refer to `k` after
  the function returned. `lunorbit::ScalarOf< decltype( r ) >` names the scalar type
  of a vector argument.
- **Generic lambdas, not function templates.** `lunorbit::ad` takes the function as an
  argument, and C++ cannot pass a function template by name. Wrap one in a
  lambda: `[]( const auto& r ) { return my_template( r ); }`.

## 2. Derivative of a scalar function

<!-- example: examples/autodiff.cpp#derivative -->
```cpp
const auto [y, dy] = lunorbit::ad::derivative( f, 0.7 );
std::println( "f(0.7) = {:.15f}, f'(0.7) = {:.15f}", y, dy );
```

```
f(0.7) = 0.914188414188808, f'(0.7) = 1.542456934864908
  exact f'(0.7) = 1.542456934864908
```

The result unpacks into the value and the derivative.

## 3. Gradient

<!-- example: examples/autodiff.cpp#gradient -->
```cpp
const double mu = 398600.4415;           // km^3/s^2
const Vec3d r{ 7000.0, 1000.0, -500.0 }; // km
const auto [u, du_dr] = lunorbit::ad::gradient( potential, r, lunorbit::ad::constant( mu ) );
std::println( "grad U = {:.12e}", du_dr ); // equals the acceleration
```

```
grad U = [-7.833064745231e-03, -1.119009249319e-03, 5.595046246594e-04]
a      = [-7.833064745231e-03, -1.119009249319e-03, 5.595046246594e-04]
```

- `lunorbit::ad::constant( mu )` passes `mu` without differentiating it.
- For a vector input, the derivative is a vector of the same size: here the
  gradient of the potential, which is the acceleration.

## 4. Jacobian

<!-- example: examples/autodiff.cpp#jacobian -->
```cpp
const auto [a, da_dr] = lunorbit::ad::jacobian( acceleration, r, lunorbit::ad::constant( mu ) );
std::println( "da/dr row 0 = {:.6e}, trace = {:.1e}", da_dr.row( 0 ), da_dr.trace() );
```

```
da/dr row 0 = [2.154510e-06, 4.676457e-07, -2.338228e-07], trace = 0.0e+00
```

A vector function of a vector input gives a matrix: row `i` holds the
derivatives of output `i`. The value comes first, as before.

## 5. Several inputs

<!-- example: examples/autodiff.cpp#parameter -->
```cpp
const auto [a2, da_dr2, da_dmu] = lunorbit::ad::jacobian( acceleration, r, mu );
std::println( "da/dmu = {:.6e}", da_dmu ); // a / mu
```

```
da/dmu = [-1.965142e-08, -2.807346e-09, 1.403673e-09]
a / mu = [-1.965142e-08, -2.807346e-09, 1.403673e-09]
```

There is one derivative block per input that is not a `constant`, in order.
Each has the shape that fits:

| Output | Input | Block |
|---|---|---|
| scalar | scalar | `double` |
| scalar | `Vec< double, n >` | `Vec< double, n >` |
| `Vec< T, m >` | scalar | `Vec< double, m >` |
| `Vec< T, m >` | `Vec< double, n >` | `Mat< double, m, n >` |

The cost is one evaluation of the function with as many derivative columns as
the inputs have components. The columns are counted at compile time, so
nothing is allocated. Any function works, including a whole propagation: see
[the state transition matrix](propagation.md#6-state-transition-matrix).

## 6. Under the hood: dual numbers

`lunorbit::ad` evaluates the function once with dual numbers. You can use them
directly:

<!-- example: examples/autodiff.cpp#dual -->
```cpp
using D1 = math::Dual< double, math::Static< 1 > >; // value and one derivative column
const D1 x = D1::variable( 0.7, 0 );                // x = 0.7 is variable 0: dx/dx = 1
const D1 fx = f( x );
std::println( "f(x) = {:.6f}: value {:.6f}, derivative {:.6f}", fx, fx.v, fx.d[0] );
```

```
f(x) = 0.914188 [1.542457]: value 0.914188, derivative 1.542457
```

- `Dual< double, Static< N > >` holds a value `v` and `N` derivative columns
  `d[0] .. d[N-1]`.
- `D::variable( value, i )` makes an independent variable: derivative 1 in
  column `i`.
- A dual number prints as its value followed by its derivative columns.

For vectors, `seed` makes each element a variable, and `jacobian` and `values`
read the result back:

<!-- example: examples/autodiff.cpp#seed -->
```cpp
using D3 = math::Dual< double, math::Static< 3 > >;
const Vec3< D3 > rd = math::seed< D3 >( r ); // r[0], r[1], r[2] are variables 0, 1, 2
const Vec3< D3 > ad = acceleration( rd, mu );
const Mat3d j = math::jacobian( ad );      // row i: derivatives of a[i]
const Vec3d a_values = math::values( ad ); // bitwise equal to acceleration( r, mu )
```

The value parts are **bitwise** the result of the same function in `double`.
Requesting derivatives never changes the values (spec 0004, test 2).

## 7. Second derivatives

A dual number whose value type is itself a dual number carries second
derivatives:

<!-- example: examples/autodiff.cpp#second-derivative -->
```cpp
using Inner = math::Dual< double, math::Static< 1 > >;
using Outer = math::Dual< Inner, math::Static< 1 > >;
const Outer x2 = Outer::variable( Inner::variable( 0.7, 0 ), 0 );
const Outer y2 = f( x2 );
std::println( "f'(0.7) = {:.15f}, f''(0.7) = {:.15f}", y2.d[0].v, y2.d[0].d[0] );
```

```
f'(0.7) = 1.542456934864908, f''(0.7) = 0.399721417128898
```

## 8. Choosing the derivative storage

The second template argument of `Dual` sets how the derivative columns are
stored:

| Storage | Columns | Where | Use |
|---|---|---|---|
| `Static< N >` | exactly `N`, fixed at compile time | everywhere (GPU, on board) | the default, and what `lunorbit::ad` uses: fastest, no allocation |
| `Bounded< Max >` | up to `Max`, count set at run time | everywhere | the count is known only at run time but is bounded |
| `Dynamic` | any number, heap-allocated | host only (`lunorbit/math/host/dynamic.hpp`) | many columns, e.g. all parameters of an orbit determination |

The function code is the same for all three:

<!-- example: examples/autodiff.cpp#bounded -->
```cpp
using DB = math::Dual< double, math::Bounded< 8 > >; // up to 8 columns, count chosen at run time
const Vec3< DB > rb = math::seed< DB >( r, 0, 3 );   // 3 columns
const auto jb = math::jacobian( acceleration( rb, mu ) );
```

## Things to know

- **Comparisons look at values only.** `x < y` compares `x.v < y.v`. A branch
  such as `if ( x > 0.0 )` gives the derivative of the branch taken. lunorbit
  model code avoids branches on values altogether and uses
  `lunorbit::select( mask, a, b )`, so the same code also runs on SIMD lanes and
  GPUs (ADR-0005).
- **Cost** grows roughly in proportion to the number of columns. For the orbit
  force model, 6 columns cost about 8 times the `double` computation
  (spec 0005).
- **No `std::` functions** on generic types. `std::sqrt( x )` with a dual does
  not compile.

## Further

- Vector-valued duals (one Jacobian matrix for a whole vector):
  `lunorbit/math/vector_dual.hpp`.
- Derivative boundaries: a function evaluated with a few local columns, with
  the chain rule applied to many global ones (`lunorbit/math/boundary.hpp`;
  spec 0004, "Derivative boundaries").
- The arithmetic rules and tests: spec 0004.
