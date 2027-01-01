# Integration and orbit propagation

`lunorbit::integrate` solves an ordinary differential equation in one call, like
SciPy's `solve_ivp` or MATLAB's `ode45`: a function, the initial time and
state, the end time, options, and optionally stop conditions. It uses the
DOP853 integrator (8th order, adaptive steps, dense output). This page starts
with a plain ODE, then propagates an Earth orbit:
- adding the Moon and Sun;
- the same model as a YAML file;
- computing the state transition matrix and derivatives with respect to
  model parameters;
- a multistep integrator for long orbit arcs;
- atmospheric drag;
- solar radiation pressure with shadows;
- empirical accelerations with a value per segment of the arc;
- the solid Earth tides;
- stopping at an event and finding events afterwards;
- writing your own dynamics.

The complete program is
[`examples/propagation.cpp`](../../examples/propagation.cpp). Run it with the
paths to the JPL ephemeris file and to the model files of sections 5, 9 and
10:

```
build/release/examples/example_propagation oracle/cache/de432s.bsp examples/earth_orbit.yaml examples/leo_drag.yaml \
    examples/leo_srp.yaml
```

Headers: `lunorbit/dynamics/host/integrate.hpp` (`lunorbit::integrate`), for orbits
`lunorbit/dynamics/slice_dynamics.hpp`, `lunorbit/dynamics/host/model.hpp`,
`lunorbit/dynamics/host/model_config.hpp` (model files),
`lunorbit/dynamics/host/segments.hpp` (arcs in segments) and
`lunorbit/time_frames/host/epoch_text.hpp`, and the `host/format.hpp` headers for
printing.

## 1. Any ODE

<!-- example: examples/propagation.cpp#ode -->
```cpp
// Any ODE: x'' = -x as x = ( position, velocity ), written for any scalar type.
const auto oscillator = []( const auto& x )
{
    using T = lunorbit::ScalarOf< decltype( x ) >;
    return Vec< T, 2 >{ x[1], -x[0] };
};
const auto sol = lunorbit::integrate( oscillator, 0.0, Vec< double, 2 >{ 1.0, 0.0 }, 10.0 ).value();
std::println( "x(10) = {:.12f} (cos 10 = {:.12f})", sol.end.x[0], std::cos( 10.0 ) );
std::println( "x(2.5) = {:.12f} from the dense output", sol.state( 2.5 ).value()[0] );
```

```
x(10) = -0.839071529077 (cos 10 = -0.839071529076)
x(2.5) = -0.801143615544 from the dense output
```

`lunorbit::integrate( f, t0, x0, t1, options, stop conditions... )`:
- **`f`** can be written as `f( x )`, `f( t, x )` or `f( t_ref, dt, x )` (the
  last is for time-dependent models with exact epochs, section 15). It returns
  the derivative vector, or `lunorbit::Expected< vector, Error >` when it can fail.
  `lunorbit::ScalarOf< decltype( x ) >` is the scalar type, so the same function
  works with dual numbers.
- **Times** are `double` seconds, as here, or exact epochs, as below.
- **The result** is a `std::expected`: a solution, or an error with a message.
  `.value()` throws on an error, which is fine in a script. The solution
  holds:
  - `end`: the final epoch and state;
  - `state( t )`: the state at any time of the interval, from the dense
    output;
  - `steps`, `rejected`, `evaluations`: counters.

## 2. Orbits: epochs, force model, initial state

<!-- example: examples/propagation.cpp#setup -->
```cpp
// Epochs are exact (attoseconds); text input in any supported time scale.
const Tdb t0 = tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-01T00:00:00 TDB" ).value();
const Tdb t1 = t0 + 1_day;

// Earth point mass and J2 (spec 0001).
const dyn::EarthField earth{ .mu = 398600.4415, .radius = 6378.1363, .j2 = 1.0826359e-3 };
const dyn::SliceDynamics two_body_j2{ .earth = earth };

// Initial state in km and km/s (Earth-centred ICRF): a 400 km orbit, 51.6 deg inclination, at its
// ascending node.
Vec6d x0;
x0 << 6778.137, 0.0, 0.0, 0.0, 4.766, 6.009;
```

Here `dyn` is `lunorbit::dynamics`, `tf` is `lunorbit::time_frames`, `Tdb` is
`tf::Epoch< tf::TimeScale::TDB >`, and `Vec6d` is a 6-vector of `double`. The
program has `using namespace lunorbit::time_frames::literals;` for durations such as
`1_day`.

- **Epochs** are exact: an integer count of attoseconds since
  2000-01-01T00:00:00 in their time scale. Adding durations is exact, and no
  precision is lost however far the epoch is from 2000. The time scale is part
  of the type, so mixing TDB and UTC does not compile.
- **Durations** are exact too. The literals `1_day`, `12_h`, `90_min`, `30_s`,
  `0.1_s`, `250_ms` are converted at compile time without rounding: `0.1_s`
  is exactly 10¹⁷ attoseconds.
- **`SliceDynamics`** is a small hand-written force model: Earth point mass
  and J2. Section 4 builds a model with the Moon and Sun from a description.
  States are Earth-centred ICRF positions and velocities in km and km/s.

## 3. Propagate

<!-- example: examples/propagation.cpp#propagate -->
```cpp
const auto traj = lunorbit::integrate( two_body_j2, t0, x0, t1 );
if ( !traj )
{
    std::println( stderr, "propagation failed: {}", traj.error() );
    return 1;
}
print_state( "x(t1), point mass + J2", traj->end.x );
std::println( "steps: {} accepted, {} rejected", traj->steps, traj->rejected );
print_state( "x(t0 + 12 h)", traj->state( t0 + 12_h ).value() ); // dense output
```

```
x(t1), point mass + J2   r = [-6012.707661, -1599.837775, -2669.042736] km, v = [ 3.489371, -4.444283, -5.196805] km/s
steps: 782 accepted, 0 rejected
x(t0 + 12 h)             r = [ 1591.523367, -4139.804427, -5119.204340] km, v = [ 7.450689,  0.917490,  1.567200] km/s
```

The default tolerances are `rtol = atol = 1e-12` (section 16). Propagating
backwards works the same way: pass an end epoch before `t0`.

**Printing.** The `host/format.hpp` headers of `lunorbit-math`, `lunorbit-time-frames` and
`lunorbit-dynamics` make vectors, matrices, epochs, durations and errors work with
`std::format`. The program's helper:

<!-- example: examples/propagation.cpp#print-state -->
```cpp
// Vectors, epochs and durations format with std::format (lunorbit/.../host/format.hpp); the spec applies to each
// element.
void print_state( std::string_view label, const Vec6d& x )
{
    std::println( "{:<24} r = {:12.6f} km, v = {:9.6f} km/s", label, x.head< 3 >(), x.tail< 3 >() );
}
```

## 4. Add the Moon and Sun

Third bodies need their positions from an ephemeris. A model description
lists the ephemeris files, the bodies and the force terms, and `build` turns it
into a `Model`:

<!-- example: examples/propagation.cpp#third-bodies -->
```cpp
// Moon and Sun from a JPL ephemeris file (SPK), in a model built from a description. The build checks it, loads
// the file and resolves the ephemeris chains once. Forces are summed in the order written.
dyn::ModelDescription description{
    .ephemerides = { kernel_path },
    .bodies = { { .name = "Earth", .naif_id = 399, .gm = earth.mu, .radius = earth.radius, .j2 = earth.j2 },
                { .name = "Moon", .naif_id = 301, .gm = 4902.800066 },
                { .name = "Sun", .naif_id = 10, .gm = 132712440041.93938 } },
    .dynamics = { .center = "Earth",
                  .span = dyn::SpanDescription{ .start = t0, .end = t1 },
                  .forces = { dyn::PointMass{ .body = "Earth" }, dyn::ZonalJ2{ .body = "Earth" },
                              dyn::ThirdBody{ .body = "Moon", .indirect_oblateness = true },
                              dyn::ThirdBody{ .body = "Sun", .indirect_oblateness = true } } }
};
const auto model = dyn::build( std::move( description ) );
if ( !model )
{
    std::println( stderr, "{}", model.error() );
    return 1;
}
const auto full = model->dynamics();

const auto perturbed = lunorbit::integrate( full, t0, x0, t1 ).value();
print_state( "x(t1), with Moon and Sun", perturbed.end.x );
```

- **Bodies** have names, used by the force terms, and NAIF IDs, used in the
  ephemeris files (Moon 301, Sun 10, Earth 399). `gm` is in km³/s², `radius`
  in km.
- **Forces** have one type each: `dyn::PointMass` and `dyn::ZonalJ2` of the
  centre, and `dyn::ThirdBody`. With `indirect_oblateness`, a third body term
  also includes the body's pull on the Earth's oblateness, which accelerates
  the Earth-centred frame (spec 0001 eq. (1)). Forces are added in the order
  written.
- **Span** (optional). The model is valid from `start` to `end`. The build
  checks that the ephemeris covers it, and evaluation outside it is an error.
  Without a span, the model covers what the ephemeris files cover for its
  third bodies (de432s: 1949 to 2050); `model->span()` tells which.
- **Errors** from `build` name the entry, for example
  `dynamics.model: dynamics.forces[2].body: unknown body 'Mon'`.
- **`model->dynamics()`** is used like any other dynamics. It refers to the
  model, which must stay alive while it is used. The model is immutable, so
  one model can be shared by many propagations running in parallel
  (ADR-0028).
- **Parameters.** A force term can be scaled by a named parameter
  (`.scale = "earth_gm_scale"`, nominal value 1); section 7 shows the
  derivatives with respect to it.

## 5. The model as a file

The same model in YAML ([`examples/earth_orbit.yaml`](../../examples/earth_orbit.yaml)).
A file is a serialisation of the same description types: everything a file
can say is a field of `ModelDescription`, and every field can be written in a
file.

<!-- example: examples/earth_orbit.yaml#model-file -->
```yaml
schema_version: 1
ephemerides:
  - de432s.bsp
bodies:
  - name: Earth
    naif_id: 399
    gm: 398600.4415 km^3/s^2
    radius: 6378.1363 km
    j2: 1.0826359e-3
  - name: Moon
    naif_id: 301
    gm: 4902.800066 km^3/s^2
  - name: Sun
    naif_id: 10
    gm: 132712440041.93938 km^3/s^2
dynamics:
  name: earth_orbit
  center: Earth
  span:
    start: 2026-01-01T00:00:00 TDB
    end: 2026-01-02T00:00:00 TDB
  forces:
    - type: point_mass
      body: Earth
    - type: zonal_j2
      body: Earth
    - type: third_body
      body: Moon
      indirect_oblateness: true
    - type: third_body
      body: Sun
      indirect_oblateness: true
```

- **Units.** Values with a dimension carry their unit (`6378.1363 km`).
  Other units of the same dimension are converted: `m`, `au`, `s`, `min`, `h`,
  `d`, `kg`, `g`, `rad`, `deg`, combined as in `m^3/s^2`. A missing unit or a
  unit of the wrong dimension is an error.
- **Forces** are selected by `type`: `point_mass`, `zonal_j2`, `third_body`.
- **Schema.** [`schema/model.schema.json`](../../schema/model.schema.json) is
  the JSON Schema of model files, generated from the description types.
  Editors with the YAML language server use it for completion and checks; the
  first line of the example file points to it.

In C++, read the file, change fields if needed, and build:

<!-- example: examples/propagation.cpp#model-file -->
```cpp
// The same model from a file. Files and C++ use the same description types: read the file, change fields in
// code if needed (here the ephemeris path, from the command line), then build. dyn::load_model( path ) reads
// and builds in one call, with ephemeris paths relative to the file.
auto from_file = dyn::read_model( lunorbit::config::read_file( model_path ).value(), model_path ).value();
from_file.ephemerides = { kernel_path };
const auto file_model = dyn::build( std::move( from_file ) ).value();
const auto again = lunorbit::integrate( file_model.dynamics(), t0, x0, t1 ).value();
std::println( "the model from the file gives the same state: {}", again.end.x == perturbed.end.x );
```

- `dyn::read_model( text, name )` gives the `ModelDescription`, and
  `dyn::write_model( description )` writes one, which reads back bit for bit.
- Errors point into the file, also those that `build` finds:
  `earth_orbit.yaml:31:13: dynamics.model: dynamics.forces[2].body: unknown body 'Mon'`.
- Model files need the `lunorbit::config` library (the YAML reader) besides
  `lunorbit::dynamics`.

## 6. State transition matrix

The STM `Φ = ∂x(t1)/∂x0` is the Jacobian of a function that integrates.
[`lunorbit::ad::jacobian`](autodiff.md) runs it once with dual numbers:

<!-- example: examples/propagation.cpp#stm -->
```cpp
// The state transition matrix: the derivative of the end state with respect to x0, in one call.
const auto [x1, phi] = lunorbit::ad::jacobian(
    [&]( const auto& x ) { return lunorbit::integrate( full, t0, x, t1 ).value().end.x; }, x0 );
std::println( "STM row 0: {:.3f}", phi.row( 0 ) );
```

```
STM row 0: [-136.544, -0.589, -0.649, -1173.508, -75491.999, -95319.025]
```

- The integrator chooses its steps from the values only. The derivatives are
  therefore the exact derivatives of the computed solution, and the values are
  bitwise those of the `double` run.
- Add inputs for more partials: a parameter the model takes from the lambda's
  arguments gives its column of sensitivities.
- When the initial state depends on many variables (say 20 columns, in an
  orbit determination), `dyn::propagate_boundary` propagates with only the
  arc's own columns and applies the chain rule at each output, which is 2–4×
  cheaper (`lunorbit/dynamics/host/propagator_boundary.hpp`, spec 0004 test 10).

## 7. Derivatives with respect to model parameters

Orbit determination and optimisation need the derivatives of the trajectory
with respect to model parameters as well as the initial state. Name the
derivative columns with `lunorbit::ad::Variables`, and propagate through the
**arc boundary**:

<!-- example: examples/propagation.cpp#parameters -->
```cpp
// Derivatives with respect to a model parameter, by name: here a parameter that scales the Moon's pull.
// lunorbit::ad::Variables names the derivative columns; the arc itself carries columns for x0 and the model's
// parameters only, whatever the number of variables.
dyn::ModelDescription scaled = model->description();
scaled.parameters = { { .name = "moon_scale" } };
std::get< dyn::ThirdBody >( scaled.dynamics.forces[2] ).scale = "moon_scale";
const auto scaled_model = dyn::build( std::move( scaled ) ).value();

lunorbit::ad::Variables vars;
const auto x0_var = vars.add( "x0", x0 );
vars.add( "moon_scale", 1.0 ); // the model parameter of that name
const auto p = dyn::parameter_values( scaled_model, vars ).value();
const auto boundary = dyn::propagate_boundary( scaled_model, t0, x0_var, p, t1 ).value();
const auto x_end = boundary.state( t1 ).value();
const Mat6d stm = vars.at( x_end, "x0" ).value();
const Vec6d dx_dmoon = vars.at( x_end, "moon_scale" ).value();
std::println( "d r(t1) / d moon_scale = {:.6f} km", dx_dmoon.head< 3 >() );
```

```
d r(t1) / d moon_scale = [-0.046195, 0.074229, 0.055688] km
```

- **`Variables`** gives each named value its own derivative columns: `add`
  returns the value as a dual number (or a vector of them), and `at( y, name )`
  returns the derivative block of a result, `at( y, { names } )` several side
  by side. A result that does not depend on a variable has a zero block.
- **Model parameters are matched by name**: `parameter_values( model, vars )`
  gives the values of all the model's parameters; those without a variable
  are constants at their nominal values.
- **The boundary** propagates with columns for `x0` and the model's
  parameters only, then applies the chain rule to the variables
  (`x(t).d = Φ x0.d + Ψ p.d`, spec 0007). Its cost does not grow with the
  number of variables: with 20 variables it is 6 times cheaper than carrying
  them all through the integrator. `boundary.local( t )` gives `Φ`, `Ψ` and,
  with epoch partials, `χ` directly.
- **The epoch as a variable:** `vars.add( "t0", 0.0 )` and
  `propagate_boundary( model, t0, t0_var, x0, p, t1 )` add the derivatives
  with respect to the initial epoch (spec 0004).
- **Two passes:** `dyn::propagate_two_pass( model, t0, x0, p, t1 )`
  (`lunorbit/dynamics/host/two_pass.hpp`) propagates the state first, then the
  derivatives on every step in parallel (Lobatto collocation, 6 nodes by
  default). It gives the same `local( t )` to about 1e-10 and is 1.5 times
  faster than the boundary on one thread and about 3 times on 16 (spec
  0009). `dyn::propagate_staggered( ... )` gives the values at `t1` only,
  without storing the trajectory. Switched models with stop conditions go
  through `propagate_two_pass_events` (`host/two_pass_events.hpp`), with
  the saltation at switches and the time row at the stop.

## 8. Long orbit arcs: Störmer–Cowell

For orbits, a multistep method needs far fewer evaluations of the force
model than DOP853: one per step, at a fixed step. Pass
`dyn::StormerCowellSettings` where the options go:

<!-- example: examples/propagation.cpp#stormer-cowell -->
```cpp
// The same arc with Stormer-Cowell: one evaluation per step at a fixed step, instead of DOP853's tolerance. The
// step rule chooses the step from the orbit and the force model unless the settings give one.
const auto sc = dyn::propagate_boundary( scaled_model, t0, x0_var, p, t1, dyn::StormerCowellSettings{} ).value();
const Vec6d dx_dmoon_sc = vars.at( sc.state( t1 ).value(), "moon_scale" ).value();
std::println( "d r(t1) / d moon_scale = {:.6f} km (Stormer-Cowell)", dx_dmoon_sc.head< 3 >() );
std::println(
    "step {} s; evaluations: {} against DOP853's {}", dyn::stormer_cowell_step( scaled_model, x0 ).value(),
    sc.evaluations(), boundary.evaluations() );
```

```
d r(t1) / d moon_scale = [-0.046195, 0.074229, 0.055688] km (Stormer-Cowell)
step 48 s; evaluations: 1927 against DOP853's 11732
```

- **The step:** the step rule (spec 0013, "The step rule") chooses it from
  the orbit (its mean motion at perigee) and the force model (the degree of
  the gravity field). In low orbit that is 45 to 50 s with J2 and 12 s
  with a 70 × 70 field, which kept the error within a few millimetres over
  7 days in the study's orbits. `.step` (seconds) sets it yourself, and
  `.order` the order: 10 by default, 8 and 12 also have rules,
  `dyn::stormer_cowell_step( model, x0, order )` tells the rule's step.
- **Stability:** each order is stable only up to a number of steps per
  orbit, at least 52 for order 10 and 98 for order 12. The start refuses a
  longer step (`StepTooLong`), and a run that diverges stops with the same
  error. `predicted_error()` of a Störmer–Cowell trajectory is a
  conservative bound on its error.
- **Accuracy:** in the benchmark (7 days in low orbit, Earth with J2, Moon
  and Sun) order 10 at 60 s stays within 0.5 mm of the reference run, with 8
  times fewer evaluations than DOP853 at 1e-12, which is 5 mm off. The
  start runs DOP853 at `start.rtol = atol = 1e-13` (the default): its error
  enters the whole arc.
- **Everything else is the same:** dense output at any epoch, the STM,
  parameter and epoch derivatives. Without the boundary,
  `dyn::propagate_stormer_cowell( f, settings, t0, x0, t1 )`
  (`lunorbit/dynamics/host/stormer_cowell.hpp`) propagates any second-order
  dynamics, whose state is a position and a velocity; it needs a step.
- **Not yet:** stop conditions, switched models and `lunorbit::integrate`; they
  use DOP853.

## 9. Atmospheric drag

Drag needs the Earth's shape (for the altitude), its orientation (the
atmosphere turns with the Earth) and a density model. Here in a model file,
[`examples/leo_drag.yaml`](../../examples/leo_drag.yaml):

<!-- example: examples/leo_drag.yaml#drag-file -->
```yaml
schema_version: 1
bodies:
  - name: Earth
    naif_id: 399
    gm: 398600.4415 km^3/s^2
    radius: 6378.1363 km
    j2: 1.0826359e-3
    shape:
      equatorial_radius: 6378.137 km
      flattening: 0.0033528106647474805
parameters:
  - name: Cd
    value: 2.2
earth_orientation:
  precession_nutation:
    - ../oracle/cache/tab5.2a.txt
    - ../oracle/cache/tab5.2b.txt
    - ../oracle/cache/tab5.2d.txt
  eop: ../oracle/independent/data/finals2000A_2026.txt
dynamics:
  name: leo_drag
  center: Earth
  span:
    start: 2026-01-01T00:00:00 TDB
    end: 2026-01-02T00:00:00 TDB
  forces:
    - type: point_mass
      body: Earth
    - type: zonal_j2
      body: Earth
    - type: drag
      body: Earth
      scale: Cd
      area: 1 m^2
      mass: 100 kg
      cd: 1
      atmosphere:
        type: exponential
        reference_height: 400 km
        reference_density: 3.725e-12 kg/m^3
        scale_height: 58.515 km
```

<!-- example: examples/propagation.cpp#drag -->
```cpp
// Drag: the model file adds an atmosphere to the Earth (spec 0014); c_D is the parameter Cd. One day from the
// same 400 km orbit, with the derivatives with respect to x0 and Cd by the two-pass method.
const auto drag_model = dyn::load_model( drag_path ).value();
const auto with_drag = dyn::propagate( drag_model.dynamics(), {}, t0, x0, t1 ).value();
const std::array< double, 1 > no_drag{ 0.0 }; // Cd = 0
const auto f_no_drag = drag_model.dynamics( std::span< const double >{ no_drag } ).value();
const auto without = dyn::propagate( f_no_drag, {}, t0, x0, t1 ).value();
std::println(
    "drag moves the satellite by {:.3f} km in a day", ( with_drag.end.x - without.end.x ).head< 3 >().norm() );
const auto two = dyn::propagate_two_pass( drag_model, t0, x0, drag_model.parameters(), t1 ).value();
std::println( "d r(t1) / d Cd = {:.3f} km", two.local( t1 ).value().psi.col( 0 ).head< 3 >() );
```

```
drag moves the satellite by 24.337 km in a day
d r(t1) / d Cd = [5.204, -6.365, -7.433] km
```

- **The force** is `−½ c_D (A/m) ρ |v_r| v_r`, with `v_r` the velocity
  relative to the atmosphere, which co-rotates with ITRF (spec 0014).
- **The density** is exponential in the geodetic height above the body's
  `shape` (equatorial radius and flattening): `reference_density` at
  `reference_height`, falling by e every `scale_height`. Or NRLMSISE-00,
  below.
- **`c_D` as a parameter:** `scale: Cd` with `cd: 1` makes the parameter
  `Cd` the drag coefficient itself, so its derivative column is `∂x/∂c_D`
  (about 11 km per unit after a day here; 2.2 times that is the 24 km
  drag moves the satellite). With a number in `cd` and no `scale`, the
  coefficient is fixed.
- **Needs:** the centre must be the Earth, with a `shape`, and the model
  needs `earth_orientation`. `area` takes `m^2`, the density `kg/m^3`.
- **Integrators:** all of them, with the STM and parameter derivatives:
  DOP853, the two-pass method and Störmer–Cowell (whose step rule is not
  changed by drag).

**NRLMSISE-00.** The empirical model of the thermosphere (Picone et al.,
NRL, 2002; spec 0016) gives the density from the position, the time and
the space weather: the solar flux F10.7 and the geomagnetic index ap. Its
inputs come from CelesTrak's `SW-All.csv`
(<https://celestrak.org/SpaceData/SW-All.csv>), observed values and then
45 days of predictions:

```yaml
      atmosphere:
        type: nrlmsise00
        space_weather: SW-All.csv
```

- **What it computes:** NRL's effective mass density for drag (anomalous
  oxygen included), with the 3-hour ap of the last 57 hours (NRL's "Ap
  array"); heights from 72.5 km. It is a translation of NRL's Fortran,
  equal to it to 1e-15.
- **The inputs:** at an epoch of UT1 day `d`, the F10.7 of day `d − 1`, its
  81-day mean centred on `d`, the day's Ap and the 3-hour ap. They change
  every 3 hours and every day, as NRL defines them, so the density steps
  there; integrator steps cross these points (about 0.1 m per day of LEO
  propagation at a tolerance of 1e-13; spec 0016, "Results").
- **Needs:** the file must cover the span from four days before its start
  (the ap history) to a day after its end; a forecast beyond the 45 days
  of predictions fails to build. One NRLMSISE-00 atmosphere per model.
- **Python:** `lunorbit.universe.Nrlmsise00Atmosphere( space_weather="SW-All.csv" )`.

## 10. Solar radiation pressure

Radiation pressure needs the Sun's ephemeris, and for shadows the radii of
the Sun and of the bodies that cast them (their `shape`). Here in a model
file, [`examples/leo_srp.yaml`](../../examples/leo_srp.yaml):

<!-- example: examples/leo_srp.yaml#srp-file -->
```yaml
schema_version: 1
ephemerides:
  - de432s.bsp
bodies:
  - name: Earth
    naif_id: 399
    gm: 398600.4415 km^3/s^2
    radius: 6378.1363 km
    j2: 1.0826359e-3
    shape:
      equatorial_radius: 6378.137 km
      flattening: 0.0033528106647474805
  - name: Moon
    naif_id: 301
    gm: 4902.800066 km^3/s^2
    shape:
      equatorial_radius: 1737.4 km
      flattening: 0
  - name: Sun
    naif_id: 10
    gm: 132712440041.93938 km^3/s^2
    shape:
      equatorial_radius: 695700 km
      flattening: 0
parameters:
  - name: Cr
    value: 1.3
dynamics:
  name: leo_srp
  center: Earth
  span:
    start: 2026-01-01T00:00:00 TDB
    end: 2026-01-02T00:00:00 TDB
  forces:
    - type: point_mass
      body: Earth
    - type: zonal_j2
      body: Earth
    - type: solar_radiation_pressure
      body: Sun
      scale: Cr
      area: 1 m^2
      mass: 100 kg
      cr: 1
      occulters:
        - Earth
        - Moon
```

<!-- example: examples/propagation.cpp#srp -->
```cpp
// Solar radiation pressure with the Earth's and the Moon's shadows (spec 0014); c_R is the parameter Cr. The same
// model without occulters shows the shadow's effect.
auto srp_description = dyn::read_model( lunorbit::config::read_file( srp_path ).value(), srp_path ).value();
srp_description.ephemerides = { kernel_path };
auto sunlit_description = srp_description;
std::get< dyn::SolarRadiationPressure >( sunlit_description.dynamics.forces[2] ).occulters.clear();
const auto srp_model = dyn::build( std::move( srp_description ) ).value();
const auto sunlit_model = dyn::build( std::move( sunlit_description ) ).value();
const auto in_shadow = dyn::propagate( srp_model.dynamics(), {}, t0, x0, t1 ).value();
const auto in_sunlight = dyn::propagate( sunlit_model.dynamics(), {}, t0, x0, t1 ).value();
std::println(
    "the shadow moves the satellite by {:.3f} m in a day",
    1e3 * ( in_shadow.end.x - in_sunlight.end.x ).head< 3 >().norm() );
const dyn::StormerCowellSettings multistep{ .step = dyn::stormer_cowell_step( srp_model, x0 ).value() };
const auto sc_srp = dyn::propagate_stormer_cowell( srp_model.dynamics(), multistep, t0, x0, t1 ).value();
std::println(
    "Stormer-Cowell restarts {} times at the shadow's contacts; {:.2f} mm from DOP853", sc_srp.restarts.size(),
    1e6 * ( sc_srp.x_end - in_shadow.end.x ).head< 3 >().norm() );
```

```
the shadow moves the satellite by 5.655 m in a day
Stormer-Cowell restarts 64 times at the shadow's contacts; 0.11 mm from DOP853
```

- **The force** is `c_R (A/m) P (AU/d)² ν` along the direction from the
  Sun, with `P = 4.56e-6 N/m²` at 1 AU and `ν` the visible fraction of the
  Sun's disc (spec 0014).
- **The shadow** is conical, with a penumbra: each body in `occulters` is a
  sphere of its shape's equatorial radius, and the Sun one of its own. The
  centre may be an occulter. Without `occulters`, the satellite is always in
  sunlight.
- **`c_R` as a parameter:** `scale: Cr` with `cr: 1`, as for drag.
- **Steps end at the shadow's contacts:** the passage through the penumbra
  takes seconds in LEO, much less than a step. The integrators therefore
  end their steps where the Sun's disc starts and stops being covered;
  Störmer–Cowell restarts there (`restarts` lists its pieces). Without
  this, a day in LEO was off by metres. All integrators, the STM and the
  parameter derivatives handle it. What remains is about 0.1 mm per day
  for this satellite (more over longer arcs: spec 0014, "Contacts"), and
  Störmer–Cowell's restarts cost it most of its speed in LEO with shadows.
- **Needs:** the Sun as `body` (NAIF 10), the ephemerides of the Sun and
  of the occulters, and a `shape` on the Sun and each occulter. At most one
  `solar_radiation_pressure` term.

## 11. Empirical accelerations in segments

Orbit determination absorbs what the force model misses with empirical
accelerations: constant components in the radial, along-track and
cross-track directions, with a value in each segment of the arc. A segment
is typically one orbit or a fixed length; the boundaries are epochs:

<!-- example: examples/propagation.cpp#empirical -->
```cpp
// Empirical accelerations (spec 0014): constant radial, along-track and cross-track components, each a parameter
// in km/s^2. The drag model with an along-track component that takes a value in each of 16 segments of 90 minutes;
// the derivatives with respect to x0, Cd and the component of every segment.
auto empirical = dyn::read_model( lunorbit::config::read_file( drag_path ).value(), drag_path ).value();
empirical.parameters.push_back( { .name = "aT", .value = 0.0 } );
empirical.dynamics.forces.emplace_back( dyn::Empirical{ .body = "Earth", .along_track = "aT" } );
const auto empirical_model =
    dyn::build( std::move( empirical ), { .base_directory = std::filesystem::path{ drag_path }.parent_path() } )
        .value();

std::vector< Tdb > boundaries;
for ( int k = 1; k < 16; ++k )
{
    boundaries.push_back( t0 + 90_min * k );
}
lunorbit::ad::Variables segment_vars;
const auto x0_segments = segment_vars.add( "x0", x0 );
segment_vars.add( "Cd", 2.2 );                              // one value for the arc
segment_vars.add( "aT", std::vector< double >( 16, 0.0 ) ); // one value per segment
const auto p_segments = dyn::segment_parameter_values( empirical_model, segment_vars, 16 ).value();
const auto segmented =
    dyn::propagate_segments( empirical_model, t0, x0_segments, p_segments, boundaries, t1 ).value();
const Eigen::MatrixXd d_at = segment_vars.at( segmented.state( t1 ).value(), "aT" ).value(); // 6 x 16
std::println(
    "1 um/s^2 along-track moves the satellite at t1 by {:.3f} km in the first segment, {:.3f} km in the last",
    1e-9 * d_at.col( 0 ).head< 3 >().norm(), 1e-9 * d_at.col( 15 ).head< 3 >().norm() );
```

```
1 um/s^2 along-track moves the satellite at t1 by 1.361 km in the first segment, 0.045 km in the last
```

- **The force** is the `empirical` type on the centre: `radial`,
  `along_track` and `cross_track` each name a parameter whose value is that
  component in km/s² (1e-9 km/s² is 1 µm/s²); a component left out is zero.
  The along-track direction is in the orbit plane, normal to the radius, on
  the side of the velocity. In a model file:

  ```yaml
  - type: empirical
    body: Earth
    radial: aR
    along_track: aT
    cross_track: aN
  ```
- **A value per segment:** `vars.add( name, values )` with one value per
  segment, and `segment_parameter_values( model, vars, segments )` gives each
  segment the values of all the model's parameters. A variable of one value
  (here `Cd`) is the same in every segment; parameters without a variable
  stay at their nominal values. Any parameter can take a value per segment,
  a drag coefficient as well.
- **`propagate_segments`** propagates the arc piece by piece, each piece
  with the parameter values of its segment, and chains the derivatives:
  `state( t )` carries the columns of every variable, and the columns of
  segments after `t` are zero. Each piece carries columns for `x0` and the
  model's parameters only, so the cost does not grow with the number of
  segments; a boundary costs DOP853 one shortened step, and Störmer–Cowell
  a restart.
- **Python:** `lunorbit.model.propagate_segments( model, t0, x0, t1,
  boundaries=[...], segments={ "aT": [...] } )`; `arc.at( t ).psi["aT"]` has
  one column per segment.

## 12. Solid Earth tides

The Moon and the Sun deform the Earth, and the deformation changes its
gravity field: about 1e-8 in the coefficients of degree 2, enough to move a
LEO by about 13 m in a day (11 m along-track, 8 m cross-track at 400 km).
The `solid_tides` force type models it as the IERS Conventions (2010)
prescribe (spec 0016):

```yaml
- type: solid_tides
  body: Earth
  bodies:
    - Moon
    - Sun
```

- **What it computes:** the changes of the normalised coefficients of
  degree 2 and 3 raised by each tide-raising body, and of degree 4 through
  the degree 2 tides (Step 1); the frequency dependence of the Love numbers
  over 71 tidal constituents (Step 2, `frequency_dependence: false` leaves it
  out); the solid Earth pole tide from the pole coordinates of the EOP
  (`pole_tide: false` leaves it out). The field of these changes is
  evaluated like a spherical-harmonic field of degree 4.
- **The field it applies to:** the `spherical_harmonics` field of the
  Earth, if the model has one: its GM, radius and tide system (a `zero_tide`
  field gets the permanent tide removed, Step 3; `tide_free` does not need
  it). Without one, the Earth's `gm` and `radius`, tide-free.
- **Needs:** the Earth as the centre, the model's `earth_orientation`, and
  the tide-raising bodies as bodies with a `gm` and an ephemeris.
- **Derivatives:** all integrators, with the STM, parameter derivatives and
  epoch partials; the tide's own time dependence is in the epoch partials.
- **Python:** `lunorbit.universe.SolidTides( body="Earth", bodies=["Moon", "Sun"] )`.

## 13. Stop at an event

<!-- example: examples/propagation.cpp#event -->
```cpp
// Stop at the next ascending node (z = 0, rising). The root at the initial epoch does not count, so the arc
// ends one revolution later.
const auto z = []( const auto& x ) { return x[2]; };
const auto arc = lunorbit::integrate( full, t0, x0, t1, {}, lunorbit::stop_at( z, Crossing::Rising ) ).value();
std::println( "next ascending node: {:.6} ({:.3} after t0)", arc.end.t, arc.end.t - t0 );
print_state( "x at the node", arc.end.x );
```

```
next ascending node: 2026-01-01T01:32:24.187976 TDB (5544.188 s after t0)
x at the node            r = [ 6778.029747,   -38.121676,     0.000000] km, v = [ 0.026824,  4.765925,  6.009000] km/s
```

- `lunorbit::stop_at( g, direction )` ends the integration where `g` crosses zero.
  `g` takes the same forms as `f`. The direction (`Crossing::Rising`,
  `Falling`, `Either`) is along increasing time, also when propagating
  backwards.
- Several stop conditions can be given; the first crossing ends the
  integration, and `events[0].index` tells which one. The `{}` before them
  stands for the default options.
- The event epoch is located to 1e-9 s, and the last step is redone so that it
  ends exactly there. The end state is a regular integration result, not an
  interpolation.
- If no condition is met before the end epoch, `stopped()` is false.

## 14. Find events afterwards

Events that do not change the integration (apsides, node crossings, shadow
entries) are found on the stored solution:

<!-- example: examples/propagation.cpp#find-events -->
```cpp
// Events that do not change the integration are found afterwards on the solution: apoapsis passages, where
// r . v changes from positive to negative.
const auto radial_rate = []( const auto& x )
{ return lunorbit::dot( x.template head< 3 >(), x.template tail< 3 >() ); };
const auto apoapses = lunorbit::find_events( perturbed, radial_rate, Crossing::Falling ).value();
std::println( "{} apoapsis passages, the first at {:.3}", apoapses.size(), apoapses.front().t );
```

```
15 apoapsis passages, the first at 2026-01-01T01:32:26.040 TDB
```

`lunorbit::find_events( solution, g, direction )` returns every crossing with its
epoch, its time in seconds and its direction. Each step is searched once. Two
crossings within one step are found only with `subdivisions` above 1 (a
further argument), which splits each step into that many parts.

## 15. Write your own dynamics

<!-- example: examples/propagation.cpp#own-dynamics -->
```cpp
// Two-body dynamics written by hand: x' = ( v, -mu r / |r|^3 ), for any scalar type.
const auto two_body = [mu = earth.mu]( const auto& x )
{
    using T = lunorbit::ScalarOf< decltype( x ) >;
    const Vec3< T > r = x.template head< 3 >();
    const T r2 = lunorbit::squared_norm( r );
    Vec6< T > xdot;
    xdot.template head< 3 >() = x.template tail< 3 >();
    xdot.template tail< 3 >() = -mu / ( r2 * lunorbit::sqrt( r2 ) ) * r;
    return xdot;
};
print_state( "x(t1), point mass only", lunorbit::integrate( two_body, t0, x0, t1 ).value().end.x );
```

- **Generic scalar types:** write the body as in
  [Automatic differentiation](autodiff.md), with `lunorbit::` functions, `double`
  literals and no branches on values, and return a vector (not an expression
  of local variables).
- **Parameters** are captured by the lambda (`[mu = earth.mu]`), or members
  of a function object.
- **Time.** `f( t, x )` receives the seconds since `t0`. Time-dependent models
  with ephemerides use `f( t_ref, dt, x )`: `t_ref` is the exact epoch at the
  start of the current step and `dt` a small offset in seconds. Do not convert
  `t_ref` to seconds since 2000 and add `dt`: a `double` 26 years from 2000
  resolves only about 0.1 µs.
- **Errors.** A model that can fail (an ephemeris outside its time span)
  returns `lunorbit::Expected< vector, Error >`. Its error type needs a
  `describe( Error )` function. Event functions then work in the same error
  domain without adapters.
- **No state inside the model.** It is called many times per step, in any
  order and possibly from several threads (ADR-0028).

## 16. Options

`lunorbit::integrate`'s options (`lunorbit::dynamics::Options`):

| Field | Default | Meaning |
|---|---|---|
| `rtol`, `atol` | 1e-12 | relative and absolute local error tolerance |
| `h_max` | 0 (2³⁰ s) | largest step [s] |
| `h_initial` | 0 (automatic) | first step [s] |
| `max_steps` | 1 000 000 | the integration fails beyond this many steps |
| `event_tolerance` | 1e-9 s | accuracy of event epochs |
| `reserve` | 1024 | expected number of steps (memory reserved) |

## Further

- The lower level, for custom drivers, GPU and on board: `dop853_start`,
  `dop853_step`, `dop853_event_step` (`lunorbit/dynamics/dop853.hpp`,
  `lunorbit/dynamics/events.hpp`). Models whose force changes at an event (thrust on
  and off) are switched models with internal events (spec 0003, "Events").
- The integrator, step control and time handling: spec 0003. The multistep
  integrator: spec 0013. STMs, epoch partials and derivatives through events:
  spec 0004. The force model: spec 0001. Model descriptions and their build:
  spec 0007.
