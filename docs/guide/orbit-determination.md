# Orbit determination from GNSS fixes

A LEO satellite's GNSS receiver gives navigation fixes: positions (and
velocities) in an Earth-fixed frame, time-tagged in GPS time, typically once a
second and accurate to metres. Orbit determination fits an orbit through them:
the state at the start of the arc and the parameters of the force model that
the fixes determine, by batch least squares. The fitted orbit is smoother and
more accurate than the fixes, it fills gaps, and it can be propagated beyond
the data.

This page simulates fixes from a known truth, then fits them:
- the estimation model, with empirical accelerations;
- noisy fixes with outliers;
- the initial state from the fixes;
- the estimate: the state, the drag coefficient and empirical accelerations
  per 90 minutes, with the outliers edited;
- the estimated orbit against the truth;
- the orbit predicted past the data with its covariance, as a CCSDS Orbit
  Ephemeris Message (OEM);
- the same run from a file, with its products.

The complete program is
[`examples/orbit_determination.cpp`](../../examples/orbit_determination.cpp).
Run it with the drag model file of the propagation guide:

```
build/release/examples/example_orbit_determination examples/leo_drag.yaml
```

Headers: `lunorbit/estimation/host/od.hpp` (`estimate`, `initial_state`),
`lunorbit/estimation/host/fixes.hpp` (fixes, the simulator),
`lunorbit/estimation/host/prediction.hpp` and `products.hpp` (the prediction and
its OEM), `lunorbit/estimation/host/run.hpp` (runs from files),
`lunorbit/time_frames/host/sp3.hpp` (SP3 files) and
`lunorbit/time_frames/host/oem.hpp` (OEM messages); target `lunorbit::estimation`. From
Python: [Orbit determination in Python](od.md).

## 1. Fixes

`estimation::FixSet` holds the fixes of one receiver: GPS epochs (increasing),
ITRF positions [km], optionally velocities [km/s], and the standard deviation
per axis of each (`sigma_r`, `sigma_v`). Real fixes come from SP3 files
(SP3-c or SP3-d), such as ESA Swarm's on-board navigation solutions
(`SW_OPER_GPSxNAV_1B`):

```cpp
const auto file = lunorbit::time_frames::read_sp3( "SW_OPER_GPSANAV_1B_....sp3" ).value();
const auto fixes = est::fixes_from_sp3( file.satellites[0], 2e-3, 0.0 ); // sigma_r = 2 m
const auto day = est::fixes_within( fixes, t0, t1 );                     // the fixes of [ t0, t1 ]
```

## 2. Models

The estimation model needs `earth_orientation` (the fixes are in ITRF). Here
it is the drag model of the propagation guide with empirical accelerations,
and the truth that the fixes come from differs from it in the atmosphere:

<!-- example: examples/orbit_determination.cpp#models -->
```cpp
// The estimation model: the drag model of the propagation guide with empirical accelerations. The truth: Cd 2.6
// instead of 2.2, in an atmosphere 20 % denser at 400 km whose density falls faster with height (scale height 52 km
// instead of 58.5 km), which Cd alone does not absorb.
auto description = read();
for ( const char* name : { "aR", "aT", "aN" } )
{
    description.parameters.push_back( { .name = name, .value = 0.0 } );
}
description.dynamics.forces.emplace_back(
    dyn::Empirical{ .body = "Earth", .radial = "aR", .along_track = "aT", .cross_track = "aN" } );
const auto model = dyn::build( std::move( description ), options ).value();

auto truth_description = read();
truth_description.parameters[0].value = 2.6; // Cd
auto& drag = std::get< dyn::Drag >( truth_description.dynamics.forces[2] );
auto& atmosphere = std::get< dyn::ExponentialAtmosphere >( drag.atmosphere );
atmosphere.reference_density *= 1.2;
atmosphere.scale_height = 52.0;
const auto truth = dyn::build( std::move( truth_description ), options ).value();
```

## 3. Simulated fixes

<!-- example: examples/orbit_determination.cpp#simulate -->
```cpp
// Fixes every 30 s for 12 hours: ITRF positions with 2 m of noise per axis, 1 % of them 100 m off. Fixes carry GPS
// epochs; the arc runs in TDB.
const Tdb t0 = tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-01T00:00:00 TDB" ).value();
const Tdb t1 = t0 + 12_h;
Vec6d x_true;
x_true << 6778.137, 0.0, 0.0, 0.0, 4.766, 6.009;
std::vector< Gps > epochs;
for ( Gps t = tf::parse_epoch< tf::TimeScale::GPS >( "2026-01-01T00:00:00 GPS" ).value();
      !( t1 < est::tdb_of( t ) ); t = t + 30_s )
{
    epochs.push_back( t );
}
const est::Noise noise{ .sigma_r = 2e-3, .velocities = false, .outlier_fraction = 0.01, .outlier_size = 0.1 };
const est::FixSet fixes = est::simulate_fixes( truth, t0, x_true, epochs, noise, 42 ).value();
```

- **The simulator** propagates the truth (DOP853 at 1e-13), takes the state
  at each fix's epoch to ITRF and adds Gaussian noise per axis; a fraction of
  the fixes moves by `outlier_size` in a random direction. The same seed gives
  the same fixes on every platform, up to the last bits of `log`, `sin` and
  `cos`.
- **Epochs:** a fix's GPS epoch is converted to TDB (`est::tdb_of`: GPS to TT
  exactly, then TT to TDB). Every fix must lie in the arc `[t0, t1]`.

## 4. The initial state

<!-- example: examples/orbit_determination.cpp#initial-state -->
```cpp
// A first state at t0 from the fixes: a polynomial through those of the first 10 minutes, refined by fitting the
// state alone on the model to those of the first 30 minutes.
const Vec6d x0 = est::initial_state( model, fixes, t0 ).value();
std::println(
    "initial state from the fixes: {:.1f} m and {:.1f} mm/s off", 1e3 * ( x0 - x_true ).head< 3 >().norm(),
    1e6 * ( x0 - x_true ).tail< 3 >().norm() );
```

```
initial state from the fixes: 0.7 m and 0.6 mm/s off
```

The polynomial alone (`est::polynomial_state`) is often metres and metres
per second off: the rate at the end of the data amplifies the noise, more so
with few fixes or an outlier among them. The fit on the model over 30 minutes
brings it to about a metre and a millimetre per second, so the full arc starts
close. `InitialStateSettings` sets the degree (8), the window (10 minutes) and
the refinement (30 minutes; 0 for the polynomial alone).

## 5. Estimate

<!-- example: examples/orbit_determination.cpp#estimate -->
```cpp
// The state at t0, Cd for the arc, and the empirical components per 90 minutes with an a priori sigma of 1e-8
// km/s^2 (10 um/s^2).
const est::OdProblem problem{ .model = &model,
                              .t0 = t0,
                              .t1 = t1,
                              .boundaries = est::segment_boundaries( t0, t1, 90_min ),
                              .x0 = x0,
                              .estimated = { { .name = "Cd" },
                                             { .name = "aR", .per_segment = true, .sigma = 1e-8 },
                                             { .name = "aT", .per_segment = true, .sigma = 1e-8 },
                                             { .name = "aN", .per_segment = true, .sigma = 1e-8 } },
                              .fixes = fixes };
const est::OdResult od = est::estimate( problem ).value();
for ( const auto& it : od.history )
{
    std::println( "  rms {:9.3f}, {:3} fixes edited, step {:9.3g} sigma", it.rms, it.edited, it.step );
}
const auto cd = std::ranges::find( od.columns, std::string{ "Cd" } ) - od.columns.begin();
std::println(
    "{} iterations, {} of {} fixes edited, rms {:.3f}; Cd = {:.3f} +- {:.3f}", od.iterations, od.edited,
    fixes.epochs.size(), od.rms, od.parameters.at( "Cd" )[0], std::sqrt( od.covariance( cd, cd ) ) );
```

```
  rms   332.893,   0 fixes edited, step      16.9 sigma
  rms     1.064,  26 fixes edited, step      10.8 sigma
  rms     0.998,  26 fixes edited, step  0.000141 sigma
3 iterations, 26 of 1439 fixes edited, rms 0.998; Cd = 3.463 +- 0.105
```

- **What is estimated:** always the state at `t0` (ICRF), then the
  parameters in `estimated`, with one value for the arc or one per segment
  (`per_segment`). Every other parameter of the model keeps its nominal
  value. A parameter starts from its nominal value (or `value`), which is
  also its a priori value when `sigma` is given.
- **Gauss–Newton:** each iteration propagates the arc in segments with the
  derivatives of every fix with respect to every estimated quantity, and
  solves for the step with a square-root information filter (QR, never the
  normal equations). It stops when the largest step is below 1e-2 of the
  formal standard deviation and the edited fixes did not change.
- **The rms** is that of the fixes used, in units of their sigma: about 1
  when `sigma_r` describes the fixes.
- **Editing:** a fix is edited when its residual, in units of its sigma,
  exceeds 4 times the median-scaled residual of all fixes (at least 4). The
  first iteration, whose orbit may be far off, edits only gross outliers
  (ten times that); here nothing, and from the second the 26 outliers, and
  only they.
- **Cd = 3.46, not 2.6:** in drag, `Cd` multiplies the density, and the
  truth's atmosphere is denser, so Cd takes up the difference. The empirical
  accelerations take up what Cd cannot: here the density's different fall
  with height.
- **Segments** are epochs (`segment_boundaries( t0, t1, length )` or any
  list). A parameter per segment needs fixes in every segment, or an a priori
  sigma; otherwise `estimate` names the undetermined column.
- **A parameter's own steps:** with `.per_segment = true` and a `.step` in
  seconds, a parameter has one value per step of that length, counted from
  `t0`, in place of one per segment: `{ .name = "Cd", .per_segment = true,
  .step = 3 * 3600.0 }` estimates the drag coefficient every three hours
  beside empirical accelerations per half-hour segment. A step takes the
  segments whose middle it holds; `od.steps["Cd"]` is the value's number
  for each segment. Steps of two orbits or more follow the density's slow
  changes; shorter ones take up its error within the orbit and predict
  worse (spec 0015, increment 5).

## 6. Check against the truth

<!-- example: examples/orbit_determination.cpp#check -->
```cpp
// The estimated orbit against the truth every 5 minutes, and the residuals of the fixes used in the radial,
// along-track and cross-track directions.
const auto reference = dyn::propagate( truth.dynamics(), { .rtol = 1e-13, .atol = 1e-13 }, t0, x_true, t1 ).value();
double sum = 0.0;
int n = 0;
for ( Tdb t = t0; !( t1 < t ); t = t + 5_min )
{
    const Vec6d x = od.arc.values( t ).value();
    sum += ( x.head< 3 >() - reference.state( t ).value().head< 3 >() ).squaredNorm();
    ++n;
}
std::println( "position error against the truth: {:.2f} m RMS", 1e3 * std::sqrt( sum / n ) );
Vec3d squares = Vec3d::Zero();
std::size_t used = 0;
for ( std::size_t i = 0; i < od.residuals_rtn.size(); ++i )
{
    if ( od.used[i] )
    {
        squares += od.residuals_rtn[i].cwiseAbs2();
        ++used;
    }
}
const Vec3d rms = ( squares / static_cast< double >( used ) ).cwiseSqrt() * 1e3;
std::println(
    "residuals: radial {:.2f} m, along-track {:.2f} m, cross-track {:.2f} m RMS", rms[0], rms[1], rms[2] );
```

```
position error against the truth: 0.31 m RMS
residuals: radial 2.01 m, along-track 1.93 m, cross-track 2.05 m RMS
```

The fitted orbit is 0.31 m from the truth, from fixes with 2 m of noise: it
averages 1439 fixes through the dynamics. The residuals are the fixes'
noise. `od.arc` is the estimated orbit in segments: `values( t )` gives the
state, `state( t )` the state with its derivatives with respect to every
estimated quantity.

## 7. Settings and results

`est::OdSettings`:

| Field | Default | Meaning |
|---|---|---|
| `integrator` | DOP853, 1e-12 | `dynamics::Options` or `StormerCowellSettings` (fixed step, spec 0013) |
| `max_iterations` | 10 | Gauss–Newton iterations before failing |
| `epsilon` | 1e-2 | convergence: the largest step in formal standard deviations |
| `use_velocities` | false | also fit the fixes' velocities (they need `sigma_v`) |
| `edit` | 4 | the editing threshold `k`; 0: no editing |

`est::OdResult`:

| Field | Meaning |
|---|---|
| `columns`, `q` | the names and values of the estimated quantities: `x0[0]` to `x0[5]`, then the parameters in the model's order, `aT[k]` per segment, then `antenna[R]`, `antenna[T]`, `antenna[N]` (those estimated) |
| `x0`, `parameters` | the state at `t0`; the parameters by name (one value or one per segment; `antenna`: the three components when any is estimated) |
| `antenna` | the antenna's offset in RTN [km], estimated or known |
| `covariance` | the formal covariance of `q` |
| `residuals`, `residuals_rtn` | per fix, observed minus computed in ITRF, and the position residual in radial, along-track and cross-track axes |
| `used`, `edited`, `edit_threshold` | per fix whether it was fitted; the number edited; the threshold of the last iteration |
| `rms`, `variance_factor`, `measurements` | statistics of the fit |
| `iterations`, `history` | the Gauss–Newton steps, with the rms and edits of each |
| `arc` | the estimated orbit (`values( t )`, `state( t )`) |

## 8. The prediction and its OEM

<!-- example: examples/orbit_determination.cpp#products -->
```cpp
// The orbit predicted 6 hours past the arc: Cd from the fit, the empirical accelerations 0, a consider sigma of 0.3
// on Cd for the density's error. As a CCSDS OEM: a state every minute (UTC) in GCRF, the covariance in RTN every 5
// minutes.
const auto prediction = est::predict(
                            model, od,
                            { .to = t1 + 6_h,
                              .values = { { "aR", 0.0 }, { "aT", 0.0 }, { "aN", 0.0 } },
                              .consider = { { "Cd", 0.3 } } } )
                            .value();
const auto oem = est::oem_product(
                     prediction, { .start = t1,
                                   .stop = t1 + 6_h,
                                   .object_name = "EXAMPLE",
                                   .originator = "LUNORBIT",
                                   .creation_date = tf::parse_time_tag( "2026-01-01T12:00:00" ).value() } )
                     .value();
const std::string text = tf::format_oem( oem ).value(); // or tf::write_oem( path, oem )
const auto& segment = oem.segments[0];
std::println(
    "OEM: {} states from {}, {} covariances, {} lines", segment.states.size(),
    tf::format_time_tag( segment.metadata.start_time, 0 ), segment.covariances.size(),
    std::ranges::count( text, '\n' ) );
const Mat6d& c = segment.covariances.back().matrix;
std::println(
    "at {}: sigma radial {:.1f} m, along-track {:.1f} m, cross-track {:.1f} m",
    tf::format_time_tag( segment.covariances.back().epoch, 0 ), 1e3 * std::sqrt( c( 0, 0 ) ),
    1e3 * std::sqrt( c( 1, 1 ) ), 1e3 * std::sqrt( c( 2, 2 ) ) );
```

```
OEM: 360 states from 2026-01-01T11:59:00, 72 covariances, 1027 lines
at 2026-01-01T17:54:00: sigma radial 12.0 m, along-track 214.0 m, cross-track 0.1 m
```

`est::predict( model, od, settings )` continues the estimated orbit past
`from` (default: the arc's end) to `to`, and maps the OD's covariance to
every epoch through the state's derivatives (spec 0017 (2) to (4)):

| `PredictionSettings` | Default | Meaning |
|---|---|---|
| `from`, `to` | the arc's end | where the prediction starts (inside the arc) and ends |
| `values` | none | parameters given for the prediction by name |
| `mean_over` | 6 h | a parameter estimated per segment: the mean over the segments of this time before `from` |
| `consider` | none | standard deviations of consider parameters by name: not estimated, they widen the covariance |
| `covariance_scale` | 1 | `k`: the OD's formal covariance times `k²` |
| `integrator` | DOP853, 1e-12 | as in `OdSettings` |

The result's `state( t )` and `state_covariance( t )` (ICRF) cover the fit
and the prediction. The other parameters keep their estimates, and those
not estimated keep their nominal values.

`est::oem_product( prediction, settings )` samples it into an OEM:
- time tags every `step` seconds (60) of `time_system` (UTC, TAI, TT, GPS or
  TDB), on whole multiples of the step;
- states in `OemFrame::Gcrf` or `Itrf`;
- a covariance every `covariance_every`-th tag (5) in
  `CovarianceFrame::Rtn` (the default) or `Reference`;
- `LAGRANGE` interpolation of degree 8, which reproduces a 60 s LEO
  ephemeris to 0.01 mm;
- `object_name`, `object_id`, `originator` and `creation_date`;
- `version` "3.0", or "2.0" for older readers.

`tf::format_oem`, `write_oem`, `parse_oem` and `read_oem` write and read any
OEM (KVN). The writer refuses what the standard forbids. For a partner's OEM:

```cpp
const auto partner = tf::read_oem( "partner.oem" ).value();
const auto& s = partner.segments[0];
const auto tag = tf::oem_time_tag( t, s.metadata.time_system ).value();  // a TDB epoch as a time tag
const Vec6d x = tf::interpolate( s, tag ).value();                       // Lagrange, in REF_FRAME
```

**How realistic the covariance is.** The formal covariance of a fit to
navigation fixes is too small, because the fixes' errors are correlated
over minutes. On a week of Swarm A the fit's errors against the precise
orbits are about 4 formal sigmas. With `covariance_scale = 4`:
- the fit's normalised errors are 1.2, 1.0 and 0.5 RMS in R, T and N, and
  those after 1 hour 1.05, 0.95 and 0.6;
- after 6 to 24 hours they are 0.5 to 0.75, and 1.7 in N after 12 hours.

So on that week `k = 4` alone covers the density forecast's error, and a
consider sigma on `Cd` is not needed (spec 0017, results). Other weeks
(solar activity, storms) are checked in A10.

## 9. A run from a file

The whole OD, the prediction and the products as one file, the contract of
ADR-0029 between lunorbit and a service: [`examples/leo_od.yaml`](../../examples/leo_od.yaml)
(spec 0018). It names the model file (the drag model with the empirical
term, `leo_empirical.yaml`), the fixes as a file (`leo_fixes.csv`, the
fixes simulated above, written with `write_fixes_csv`), the arc and its
segments, what is estimated, the prediction and the products:

<!-- example: examples/leo_od.yaml#run-file -->
```yaml
schema_version: 1
name: leo_od
model: leo_empirical.yaml
arc:
  start: 2026-01-01T00:00:00 GPS
  end: 2026-01-01T12:00:00 GPS
segments:
  length: 90 min
fixes:
  files:
    - leo_fixes.csv
  sigma_r: 2 m
estimated:
  - name: Cd
  - name: aR
    per_segment: true
    sigma: 1e-8
  - name: aT
    per_segment: true
    sigma: 1e-8
  - name: aN
    per_segment: true
    sigma: 1e-8
prediction:
  duration: 6 h
  values:
    - name: aR
      value: 0
    - name: aT
      value: 0
    - name: aN
      value: 0
  consider:
    - name: Cd
      sigma: 0.3
products:
  directory: products
  oem:
    file: leo_od.oem
    object_name: EXAMPLE
    originator: LUNORBIT
```

<!-- example: examples/orbit_determination.cpp#run -->
```cpp
// The same OD from a run file (spec 0018): the model with the empirical term (leo_empirical.yaml), the fixes as a
// file (leo_fixes.csv, the ones simulated above), what is estimated, the prediction and the products; the
// products' directory overridden here. `lunorbit-od examples/leo_od.yaml` does the same from the command line.
const auto run =
    est::run_file(
        drag_path.parent_path() / "leo_od.yaml", std::filesystem::temp_directory_path() / "lunorbit_leo_od" )
        .value();
const est::RunDocument& document = run.document;
std::println(
    "run {}: {} iterations, {} of {} fixes used, rms {:.3f}, Cd = {:.3f}", document.name,
    document.statistics.iterations, document.fixes.used, document.fixes.count, document.statistics.rms,
    document.estimate.parameters[0].values[0] );
std::println(
    "products: {}, {}, {}", document.products.result.filename().string(),
    document.products.residuals.filename().string(), document.products.oem.filename().string() );
std::println(
    "inputs: {} files with their SHA-256, the first {}", document.inputs.size(), document.inputs[0].role );
```

```
run leo_od: 3 iterations, 1413 of 1439 fixes used, rms 0.998, Cd = 3.469
products: result.json, residuals.csv, leo_od.oem
inputs: 7 files with their SHA-256, the first run
```

`est::run_file( path, directory )` reads the file, runs it and writes the
products into `products.directory` (or `directory`); `est::read_run` and
`est::run( description, options )` are the two halves. The result holds
the document and, behind it, the model, the `OdResult` and the
`Prediction`. An error in the file names the field and its line
(`leo_od.yaml:19:1: estimation.od: estimated: 'aR' is not a parameter of
the model`).

The products:
- **`result.json`:** the result document (`schema/result.schema.json`):
  the inputs with their SHA-256 checksums, the arc, the fixes, the
  estimates with their covariance, the statistics, the prediction's
  parameters, the products' paths. With the run file and the inputs it
  reproduces the products bit for bit, apart from the timestamps.
- **`residuals.csv`:** per fix, used or edited, the residual in ITRF and
  in RTN.
- **the OEM** of the prediction (section 8).

From the wheel's command line: `lunorbit-od examples/leo_od.yaml --directory
DIR` prints one line and exits 0. A failed run prints the error, leaves
`error.json` beside the products (the stage at which it stopped: the
description, the model, the fixes, the previous run, the estimation, the
prediction or the products) and exits 2, 3 or 4 by that stage. From
Python: `lunorbit.od.run( path, directory=... )` ([Orbit determination in Python](od.md), section 6).

**Consecutive arcs.** In operations each run starts from the previous
one. A run file names the previous run's result document, and takes from
it and from its OEM what it asks for:

```yaml
previous:
  result: ../2026-09-30/result.json
  x0: true          # the state at t0, interpolated from the previous OEM
  covariance: true  # its covariance there, as the a priori of x0
  parameters:       # initial and a priori values from the previous estimate
    - Cd
  antenna: true     # the offset's values from the previous estimate
```

For the OEM to cover the next arc's `t0` (arcs overlap by an hour or
two), the previous run writes its OEM from before its arc's end:
`products.oem.start_before_end: 3 h`. The a priori covariance of `x0`
is a full 6 × 6 matrix (`OdProblem::x0_covariance`, spec 0018 (1)); in
the API, `x0_sigma` stays the diagonal form. The document records what
was taken (`previous`), and lists the previous document and OEM among
the inputs. On the Swarm A week, chained this way, the overlaps between
consecutive arcs fall from 0.28 m to 0.20 m RMS with the a priori
covariance (spec 0018, results).

**Manoeuvres.** An orbit-maintenance burn or wheel off-loading inside
the arc is an impulsive velocity change at a known epoch (spec 0019):

```yaml
manoeuvres:
  - epoch: 2026-10-01T06:00:00 GPS
    along_track: 2 cm/s   # initial and a priori value
    sigma:
      radial: 1 cm/s
      along_track: 1 cm/s
      cross_track: 1 cm/s
    estimated: true       # false: applied as given
```

The epoch becomes a segment boundary; the three components in the
orbit's RTN axes are estimated with the rest (`dv[k][R]`, `dv[k][T]`,
`dv[k][N]`), and the document reports each manoeuvre's Δv, formal sigma
and significance, plus the residuals per segment (`statistics.segments`):
a burn missing from the description shows as residuals growing from its
segment on. An OEM written across a burn gets a new segment after it, as
the standard asks. In the API: `OdProblem::manoeuvres` and
`lunorbit.od.estimate( ..., manoeuvres=[od.Manoeuvre( epoch, delta_v=...,
sigma=..., estimated=True )] )`, the result's `manoeuvres` and
`segments`.

A burn spends propellant, and the lighter spacecraft feels the drag and
the radiation pressure more. Give the burn its mass change in one of two
ways (spec 0019, revision 4), or leave both out and the mass stays:

```yaml
manoeuvres:
  - epoch: 2026-10-01T06:00:00 GPS
    along_track: 2 cm/s
    delta_mass: -0.004 kg       # the propellant spent, as reported
  - epoch: 2026-10-01T18:00:00 GPS
    along_track: 2 cm/s
    specific_impulse: 220 s     # or the thruster's: the rocket equation on the burn's own Δv
```

The mass at the arc's start is the model's (the `mass` of its drag and
radiation pressure terms, which need their scale parameters for this);
the document reports each burn's `delta_mass` and the `mass` after it,
and the prediction goes on with the mass the arc ends with. A burn after
the arc's end is planned and changes the mass in the same way. In the
API: `Manoeuvre::delta_mass`, `::specific_impulse`, and in Python
`lunorbit.Manoeuvre( epoch, ..., delta_mass=-0.004 )`.

Wheel off-loading is fixed in inertial space rather than in the orbit's
axes: `frame: icrf` takes the components as `x`, `y`, `z` (and the
sigma's too), and the columns are `dv[k][x]`, `dv[k][y]`, `dv[k][z]`.

**Finite burns.** A burn of minutes is not an impulse: its residual
signature over the burn is metres to hundreds of metres. Give it a
`duration` and it becomes a thrust of the spacecraft's thruster over
`[epoch, epoch + duration]` (spec 0027, increment 3):

```yaml
manoeuvres:
  - epoch: 2026-10-01T06:00:00 GPS   # the burn's start
    duration: 600 s
    thruster: main                   # one of the model's spacecraft's thrusters
    frame: rtn                       # or icrf: x, y, z
    thrust:
      along_track: 1 N               # initial and a priori value, at level 1
    profile:                         # optional: the thrust's levels over the burn
      - until: 60 s
        level: 0.5
      - until: 540 s
        level: 1
      - level: 0.5                   # to the burn's end
    delta_v:                         # optional: an a priori of the Δv executed
      value: 5.4 m/s
      sigma: 0.5 m/s
    estimated: true                  # false: applied as given
```

The model needs its `spacecraft` block with the thruster (its specific
impulse gives the propellant): the run adds a thrust term for each
thruster and frame its burns use, with the parameters
`thrust.<thruster>.R`, `.T`, `.N` (or `.x`, `.y`, `.z`), zero outside
the burns, and the spacecraft's mass as the parameter `mass` where the
block names none. The burn's start, end and levels become segment
boundaries; its three components are columns of their own
(`burn[k][R]`, ...), a coast is never thrust. The a priori is the
thrust as given with `thrust_sigma`, or, with `delta_v`, the thrust's
size from the rocket equation for the burn's flow and the mass before
it, `|F| = g0 Isp m (1 − exp(−Δv / (g0 Isp))) / Δt_eff` (`Δt_eff` the
levels' time), in the thrust's direction, its sigma to first order.
The mass falls through the burn as `|F| / (g0 Isp)` (spec 0027 (3), (4)):
the document's `burns` report each burn's thrust, sigma and
significance, the mass before and after, the propellant and the Δv by
the rocket equation. A burn after the arc's end is planned: applied in
the prediction, its `thrust_sigma` the execution's uncertainty (consider
columns `plan:burn[k][T]`, ...), and the prediction's `mass_end` is the
mass it leaves. The mass itself can be a consider parameter of the
prediction (`prediction.consider` with the name `mass` and its sigma).
A burn need not fit the arc (spec 0027 increment 3d): one that started
before the arc's start is taken from there (the model's mass is the mass
at the arc's start); one that runs past the arc's end is determined from
its part inside and continued in the prediction with the thrust found,
its uncertainty from the estimate's columns; one past the prediction's
end is cut there. The document has one record per burn, with
`part_start` and `part_end` (the part the run holds, whose masses and
propellant it gives) and `continued`.
In the API: `OdProblem::burns` and `PredictionSettings::burns`
(`FiniteBurn`), the results' `burns` (`BurnResult`); in Python
`lunorbit.ManoeuvreDescription( ..., duration=600.0, thruster="main",
thrust=lunorbit.ThrustVector( along_track=1e-3 ), profile=[lunorbit.ProfileStep(
until=60.0, level=0.5 ), ...], delta_v=lunorbit.DeltaVPrior( ... ) )`.

**Gaps.** A segment without fixes would leave its empirical
accelerations undetermined: `segments.min_fixes` merges such segments
into the one before them, and the document's `arc.boundaries` are the
ones used. `fixes.first`, `fixes.last` and `fixes.largest_gap` tell how
the data covered the arc. A gap at the start is only a problem without
`previous`: the initial state from the fixes needs fixes near `t0`.

## Things to know

- **Positions only** by default: on-board navigation velocities are filtered
  and correlated with the positions. `use_velocities = true` fits them too.
- **The antenna's offset:** a navigation solution is the position of the
  antenna (and of any constant bias of the receiver), not of the centre of
  mass. `OdProblem::antenna` adds a constant offset in the orbit's radial,
  along-track and cross-track axes (spec 0015 (2a)), each component known
  or estimated:

  ```cpp
  problem.antenna = { .rtn = Vec3d{ 0.0, 0.31e-3, 0.0 },  // km: along-track known
                      .estimated = { true, false, true } }; // radial, cross-track estimated
  ```

  In Python: `estimate( ..., antenna=np.array([0, 0.31e-3, 0]),
  estimate_antenna="RN" )`, and `result.antenna`. The along-track
  component cannot be estimated from fixes: for a near-circular orbit a
  constant along-track offset looks like a shift of the orbit along its
  path, so its formal sigma is metres to tens of metres. Give it from the
  satellite's design or a calibration against precise orbits, or estimate
  it with an a priori sigma (`antenna_sigma`). On Swarm A the radial offset
  comes out at 0.25 m every day, and the along-track one known at 0.31 m
  brings the fit from 0.50 m to 0.39 m.
- **What empirical accelerations absorb:** errors of the non-gravitational
  forces (drag, radiation pressure), down to the noise. Not a missing Moon
  and Sun (their tides push the orbit cross-track once per revolution, at
  resonance) and not a truncated gravity field: model those (spec 0015,
  results).
- **Accuracy:** navigation fixes carry errors correlated over minutes, which
  a fit does not average out. On a week of ESA Swarm A (fixes of 1.85 m),
  daily arcs fit its precise orbits to 0.50 m 3D RMS, against a target of
  1 m (spec 0015, increment 3), 0.39 m with the antenna's
  offset (increment 4). There, fixes every 10 s did better than every
  second; `Cd` per arc with tight along-track and looser cross-track
  empirical accelerations per 30 minutes did best; radial ones let the
  antenna's offset into the orbit.

## Further

The measurement model, the estimator, editing and the tests: spec 0015. The
prediction, its covariance and the OEM: spec 0017. Runs from files, the fixes
file and the result document: spec 0018. Impulsive manoeuvres: spec 0019;
finite burns and the spacecraft block: spec 0027. Segments and empirical
accelerations: spec 0014 and the propagation guide, section 11.
