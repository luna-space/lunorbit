# lunorbit C++ coding style

Formatting is fixed by `.clang-format` (clang-format 22) and checked by
`tools/check.sh`; naming and many correctness rules by `.clang-tidy`. This page
records the rules a tool cannot fully enforce.

## Layout (clang-format)

- Opening braces on their own line (Allman), 4-space indent, 120 columns.
- Spaces inside parentheses, template angle brackets and braced lists:
  `f( a, b )`, `if ( x )`, `std::array< double, 3 >`, `T x{ 0.0 }`.
  Empty parentheses stay `f()`; C-style casts are not used.
- CUDA kernel launches must be fenced, otherwise the chevrons are split:

  ```cpp
  // clang-format off
  kernel<<<grid, block>>>( args );
  // clang-format on
  ```

## Naming (clang-tidy)

Types and enumerators `CamelCase` (PascalCase): `Crossing::Rising`,
`IntegrationStatus::DynamicsFailed`; an enumerator that is itself an acronym
keeps its capitals (`TimeScale::TDB`). Functions, variables and namespaces
`snake_case`; namespaces `lunorbit::<component>`. Tier-K headers in `include/lunorbit/<component>/`,
tier-H headers in `include/lunorbit/<component>/host/` (ADR-0025).

## Initialisation

A variable that takes **one value or the result of an expression** is
initialised with `=`, so formulas read as formulas:

```cpp
const T rn = math::sqrt( r2 );
const double tkp1 = 2.0 * tau * tk - tkm1;
const auto vd = chebyshev_sum_and_derivative( ... );
double tk = tau;
T b1 = 0.0;                          // generic scalar: exact, implicit conversion
for ( std::size_t k = 0; k < n; ++k )
```

**Braces construct** an object from its parts, through an explicit
constructor, or value-initialise it:

```cpp
LaunchResult r{};                      // value-initialised
const Vec3< T > s{ x, y, z };          // several constructor arguments
std::mt19937_64 rng{ 42 };             // explicit constructor
Interval iv{ .start = t0, .end = t1 }; // designated initialisers for aggregates
bool ok{ false };                      // default member initialisers
```

`=` does not reject narrowing by itself. All presets compile with
`-Wconversion -Wsign-conversion -Werror` (`cmake/LunorbitCompilerFlags.cmake`),
which rejects `int n = 2.5` and `double x = some_int64`. Intended conversions
are written as `static_cast`.

Exceptions and traps:

1. **Constructors that `std::initializer_list` would hijack.** For standard
   containers, braces select the list constructor. Use parentheses for count,
   count-and-value and iterator-range constructors, and comment the intent:

   ```cpp
   std::vector< double > c( n );         // n zeros
   std::vector< double > c( n, 1.0 );    // n ones; { n, 1.0 } is two elements
   std::vector< double > v( first, last );
   ```

   Class template argument deduction with braces has the same trap:
   `std::vector{ a.begin(), a.end() }` is a vector of two iterators.
2. **`auto x = { e }`** is an `std::initializer_list`; write `auto x = e`.
3. **Intended conversions** are written as `static_cast`, not hidden by
   parentheses or braces: `const auto kd = static_cast< double >( k );`.
4. **Eigen expressions and `auto`:** `const auto s = a + b;` keeps an
   expression template that refers to `a` and `b`. Name the type
   (`const Vec3< T > s = a + b;`) or call `.eval()`.

Rules for lunorbit's own types, so braces stay unambiguous:

- Value types (scalars such as `Dual`, vectors, matrices, states) have **no
  `std::initializer_list` constructors**. Fixed-size types take their elements
  through constructors with a fixed number of parameters, or are aggregates.
  Tier K cannot include `<initializer_list>` anyway (ADR-0025 allow-list).
- Converting constructors from `double` in generic scalar types are
  `constexpr` and not `explicit` only when the conversion is exact
  (e.g. `Dual< double, N >` from `double`: value with zero derivative part);
  everything else is `explicit`.
- Default member initialisers use braces: `bool ok{ false };`.

## Numerical code

- Elementary functions unqualified: `sqrt( x )`, `sin( x )`, `select( m, a, b )`,
  never `std::` (ADR-0005, ADR-0019). Using-declarations in namespace `lunorbit`
  (`lunorbit/math/real.hpp`, `lunorbit/math/vector_ops.hpp`) make lunorbit code find them
  before the C library's global functions, also for `double`. Exceptions:
  - inside classes with members of the same names (`RealTraits`
    specialisations), qualify `lunorbit::math::sqrt`, or the member is found;
  - code outside namespace `lunorbit` (examples, user code) writes `lunorbit::sqrt( x )`.
    `using namespace lunorbit;` is not enough: the C library's `sqrt( double )` would
    then win for `double`.
- Powers: `square( x )` and `cube( x )` instead of `x * x`, `x * x * x` or
  `pow( x, 2.0 )`. Same bits as the products, clearer, and cheaper derivative
  parts for AD types.
- Vector and matrix types: `Vec< T, N >`, `Vec3< T >`, `Vec6< T >`, `Mat3< T >`,
  `Mat6< T >` in generic code; `Vec3d`, `Vec6d`, `Mat3d`, `Mat6d` for `double`
  (`lunorbit/math/eigen.hpp`).
- Durations from constants as literals (`using namespace
  lunorbit::time_frames::literals;`): `1_day`, `12_h`, `90_min`, `0.1_s`, `250_ms`.
  They are exact, also for decimal fractions (spec 0006, "Literals").
- Fixed-size storage: `std::array` (also in tier K; ADR-0025).
- Vector reductions in model code: `dot`, `squared_norm`, `norm`, `cross`
  (`lunorbit::math`, fixed summation order), not Eigen's `dot()` / `norm()`
  (ADR-0006, item 4).
- Element-wise and block operations as Eigen expressions, not component by
  component (ADR-0006, item 4):

  ```cpp
  a += ab;                          // not a[0] = a[0] + ab[0]; ...
  dx.head< 3 >() = x.tail< 3 >();   // not dx[0] = x[3]; ...
  dx.tail< 3 >() = a;
  ```

## Other rules

From the architecture decisions (ADRs): generic scalar code and
branch-free model code (ADR-0005), tier K vs tier H (ADR-0025), no implicit
FMA contraction and no fast-math (ADR-0019), errors (ADR-0008).
