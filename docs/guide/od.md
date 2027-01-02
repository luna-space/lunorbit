# Orbit determination in Python

An orbit is fitted to a spacecraft's navigation fixes: the positions its GNSS receiver gives, each a few metres off,
in the Earth-fixed frame. The estimate is the state at the arc's start with the parameters of the dynamics that the
fixes can tell (a drag coefficient, empirical accelerations) and their covariance; the orbit predicted from it is
what a station or a laser terminal points by. In Python this is `lunorbit.od`. The program behind this page, run from
the repository's root:

```
PYTHONPATH=build/gate/python python examples/orbit_determination.py
```

It uses the universe of [the flights' page](flights.md),
[`examples/scenario/orbit/universe.yaml`](../../examples/scenario/orbit/universe.yaml). The method (the fixes' model,
the least squares, the editing, the prediction's covariance) is in [the C++ guide](orbit-determination.md).

Values are in the internal units throughout: km, km/s, kg, s and rad.

## 1. The universes

An estimate needs dynamics, and it takes them from a [universe](universe.md) by name, as a
[flight](flights.md) does. Here there are two universes. The truth has a drag coefficient and an atmosphere that the
estimation does not know. The estimation's has the file's values and, for what its drag gets wrong, an empirical
acceleration: three more parameters of the dynamics, in the orbit's radial, along-track and cross-track axes. Both
are copies of the file's universe, changed in Python:

<!-- example: examples/orbit_determination.py#universes -->
```python
# The flights' universe: a field of degree 8, the Moon, the Sun and a drag whose coefficient is the parameter Cd.
uni = lo.Universe.load(examples / "scenario" / "orbit" / "universe.yaml")

# The truth, which the estimation does not know: Cd 2.6 in a denser atmosphere.
truth = uni.copy()
truth.dynamics["leo"].parameters["Cd"].value = 2.6
atmosphere = truth.dynamics["leo"].forces[4].atmosphere
atmosphere.reference_density = lo.quantity("4.47e-12 kg/m^3", "kg/km^3")
atmosphere.scale_height = 52.0

# The estimation's: the universe as its file has it, with an empirical acceleration in the orbit's radial,
# along-track and cross-track axes for what its drag gets wrong.
mine = uni.copy()
leo = mine.dynamics["leo"]
for name in ("aR", "aT", "aN"):
    leo.parameters.append(lo.universe.Parameter(name=name, value=0.0))
leo.forces.append(lo.universe.Empirical(body="Earth", radial="aR", along_track="aT", cross_track="aN"))
```

A parameter of the dynamics is what an estimate can adjust: a force's field names it (`scale: Cd` in the file's
drag, `radial="aR"` here), and the estimate names it too.

## 2. The fixes

Real fixes come from a file: `od.Sp3File.load( path ).satellite( "L47" ).fixes( sigma_r=2e-3 )` from an SP3 file,
`od.FixSet.load( path, sigma_r=2e-3 )` from a CSV file of epochs and positions, or `od.FixSet( epochs, positions,
sigma_r= )` from your own arrays (n × 3, km, ITRF). `od.fixes_of( message, universe=universe, sigma_r=2e-3 )` makes an
operator's ephemeris message (`products.Oem.load( path )`, in the GCRF, EME2000 or ITRF) the fixes to fit. Here they
are simulated: `simulate_fixes` flies an [orbit](orbits.md) from an epoch in the truth universe and gives its positions
at the epochs asked in the Earth-fixed frame, with noise and, where asked, outliers.

<!-- example: examples/orbit_determination.py#simulate -->
```python
# A 150 kg spacecraft on a 400 km orbit; a fix every 30 s for 12 hours, 2 m of noise an axis, 1 % of them 100 m off.
MASS = 150.0
START = lo.Epoch("2026-03-01T00:00:00 UTC")
END = START + 12 * lo.HOUR
orbit = KeplerianOrbit(
    center="Earth", frame="equator", semi_major_axis=6778.0, eccentricity=0.001, inclination=math.radians(51.6),
    node=math.radians(30.0), argument_of_perigee=0.0, true_anomaly=0.0,
)  # fmt: skip
epochs = lo.time.grid(START, END, step=30.0)
fixes = od.simulate_fixes(truth, orbit, START, epochs, mass=MASS, sigma_r=2e-3, velocities=False,
                          outlier_fraction=0.01, outlier_size=0.1, seed=42)
print(f"{len(fixes)} fixes from {fixes.epochs[0]} to {fixes.epochs[-1]}")
```

```
1441 fixes from 2026-03-01T00:00:18 GPS to 2026-03-01T12:00:18 GPS
```

The dynamics are the universe's first and the spacecraft its first, where `dynamics=` and `spacecraft=` name none.
`mass=` is the spacecraft's mass [kg]: a universe's spacecraft has none of its own, and drag needs one. A fix set's
epochs are in GPS time; an `Epoch` carries its scale, so no conversion is needed anywhere on this page.

## 3. The estimate

<!-- example: examples/orbit_determination.py#estimate -->
```python
# The state at the start (its first guess from the fixes, where none is given), Cd for the arc, and each empirical
# component per 90 minutes with an a priori sigma.
fit = od.estimate(mine, START, END, fixes, mass=MASS, segment_length=5400.0,
                  estimated=["Cd"] + [od.Estimated(name, per_segment=True, sigma=1e-8) for name in ("aR", "aT", "aN")])
print(f"converged {fit.converged} after {fit.iterations} iterations, {fit.edited} of {len(fixes)} fixes edited, "
      f"rms {fit.rms:.3f}")
```

```
converged True after 3 iterations, 26 of 1441 fixes edited, rms 0.998
```

`estimate( universe, start, end, fixes )` fits the arc from `start` to `end` to the fixes inside it. What it
estimates beside the state at `start`:

- `estimated` lists parameters of the dynamics, by name alone (one value for the arc) or as `od.Estimated( name,
  per_segment=True, sigma=, value=, step= )`: a value per segment of the arc, an a priori sigma, a first value, or a
  value per `step` seconds.
- `segment_length` [s] cuts the arc into segments from its start; `boundaries` gives their epochs instead.
- `x0` is the first guess of the state at `start` (ICRF, about the dynamics' centre). Left out, it comes from the
  fixes: `od.initial_state( universe, fixes, start )` is that guess on its own. `x0_sigma` or `x0_covariance` hold
  the estimate to it.
- `manoeuvres` lists impulsive burns inside the arc, `od.Manoeuvre( epoch, delta_v=, sigma= )`, estimated with the
  rest.

A fix whose residual is beyond `edit` (4) times its sigma, scaled by the residuals' median, is left out: the outliers
above are found without being told. A fit that does not converge is an answer, not an error: `converged` says so.

## 4. The result, read

<!-- example: examples/orbit_determination.py#read -->
```python
# The estimate by name, with its formal sigmas; the residuals of the fixes used, in the orbit's axes.
cd = fit.columns.index("Cd")
print(f"Cd = {fit.parameters['Cd'][0]:.3f} +- {fit.sigma[cd]:.3f}; aT per segment [km/s^2]:",
      np.array2string(fit.parameters["aT"], precision=1))
used = fit.residuals_rtn[fit.used]
print("residual RMS (R, T, N):", np.round(np.sqrt((used**2).mean(axis=0)) * 1e3, 2), "m")
position = np.sqrt(np.diag(fit.covariance)[:3]) * 1e3
print(f"the start's formal sigmas: {position[0]:.2f}, {position[1]:.2f}, {position[2]:.2f} m (x, y, z in ICRF)")
```

```
Cd = 3.679 +- 0.310; aT per segment [km/s^2]: [3.8e-10 3.9e-10 3.8e-10 3.7e-10 3.7e-10 3.9e-10 4.0e-10 3.9e-10]
residual RMS (R, T, N): [2.01 1.96 2.01] m
the start's formal sigmas: 0.15, 0.32, 0.32 m (x, y, z in ICRF)
```

| | |
|---|---|
| `x0`, `parameters` | The state at the start (ICRF, about the dynamics' centre), and each estimated parameter's values by name |
| `q`, `columns` | Everything estimated as one vector, and its columns' names (`x0[0]` to `x0[5]`, `Cd`, `aT[3]`) |
| `covariance`, `sigma`, `correlations` | The formal covariance of `q`, its standard deviations and correlations |
| `residuals`, `residuals_rtn`, `used` | A row a fix: observed less computed in ITRF (n × 6), the position's in the orbit's axes (n × 3), and whether the fix was used |
| `rms`, `variance_factor`, `edited`, `edit_threshold`, `measurements` | The weighted RMS of what was fitted, and the editing |
| `converged`, `iterations`, `history` | How the iteration went |
| `boundaries`, `segments`, `steps` | The segments' boundaries as used, the residuals' statistics per segment, a stepped parameter's value in each segment |
| `manoeuvres`, `antenna` | The burns and the antenna's offset, estimated or as given |
| `state( epochs )` | The estimated orbit at one epoch of the arc (6 values) or many (n × 6), ICRF |

A weighted RMS near 1 says the residuals are as large as the fixes' sigma promised: 2 m an axis. The drag coefficient
is not the truth's 2.6 and should not be. The estimation's atmosphere is thinner, so the coefficient takes up the
density's difference; and over twelve hours a drag coefficient and a steady along-track acceleration do nearly the
same to the orbit, which the coefficient's sigma of 0.31 and the eight values of `aT`, all alike, say. The orbit is
what the fixes determine, and section 5 measures it.

## 5. Against the truth

The estimate's orbit and the truth's flight at the same epochs. The model an estimate fits in is the one a flight of
the universe flies in: where every parameter has one value for the arc, `fit.state` is what `propagate` flies from
`fit.x0` in the universe with those values.

<!-- example: examples/orbit_determination.py#check -->
```python
# Against the truth: the orbit flown in the truth universe, every 5 minutes.
flight = lo.trajectory.propagate(truth, orbit, START, END, mass=MASS, rtol=1e-13, atol=1e-13)
times = lo.time.grid(START, END, step=300.0)
apart = fit.state(times)[:, :3] - flight.state(times, center="Earth")[:, :3]
print(f"position error against the truth: {np.sqrt((apart**2).sum(axis=1).mean()) * 1e3:.2f} m RMS")
```

```
position error against the truth: 0.29 m RMS
```

## 6. The prediction and its OEM

`fit.predict( until )` flies the estimate on past the arc with its covariance. A parameter with one value keeps it;
one estimated per segment continues at the mean of its values over the arc's last `mean_hours` (6); `values` gives
any of them another value by name. The formal covariance says how well the fixes held the orbit, not what the
atmosphere does next: `consider` adds a sigma on a parameter that is not estimated again (the density's error, on the
drag coefficient), and `consider_relative` one as a share of the predicted value.

<!-- example: examples/orbit_determination.py#predict -->
```python
# The orbit predicted 6 hours past the arc: Cd from the fit, each empirical acceleration at its mean over the arc's
# last 6 hours. A consider sigma of 0.3 on Cd stands for what the density may do meanwhile.
until = END + 6 * lo.HOUR
formal = fit.predict(until)
prediction = fit.predict(until, consider={"Cd": 0.3})
later = lo.trajectory.propagate(truth, orbit, START, until, mass=MASS, rtol=1e-13, atol=1e-13)
miss = np.linalg.norm(prediction.state(until)[:3] - later.state(until, center="Earth")[:3]) * 1e3
sigma_formal = math.sqrt(np.trace(formal.covariance(until)[:3, :3])) * 1e3
sigma = math.sqrt(np.trace(prediction.covariance(until)[:3, :3])) * 1e3
print(f"after 6 hours: {miss:.0f} m from the truth; the position's sigma {sigma_formal:.0f} m formal, "
      f"{sigma:.0f} m with the consider sigma")

# As a CCSDS OEM: a state a minute (UTC) in GCRF, the covariance in RTN every 5 minutes.
oem = prediction.oem(END, until, object_name="EXAMPLE", originator="LUNORBIT", creation_date="2026-03-01T12:00:00")
text = oem.write()  # or oem.save(path)
segment = oem.segments[0]
along = math.sqrt(segment.covariances[-1][1, 1]) * 1e3
print(f"OEM: {len(segment.epochs)} states from {segment.metadata.start_time[:19]}, "
      f"{len(segment.covariances)} covariances; at {segment.covariance_epochs[-1][:19]} along-track {along:.0f} m")
```

```
after 6 hours: 20 m from the truth; the position's sigma 13 m formal, 145 m with the consider sigma
OEM: 361 states from 2026-03-01T12:00:00, 73 covariances; at 2026-03-01T18:00:00 along-track 144 m
```

A `Prediction` has `state( epochs )` and `covariance( epochs )` (6 × 6, or n × 6 × 6; ICRF) at epochs from the
arc's start to `end`; its `start` is where the prediction begins, the arc's end unless `predict( start= )` says
otherwise. `prediction.oem( start, stop, object_name=,
originator= )` is the orbit as a CCSDS Orbit Ephemeris Message with the covariance: `step` (60 s),
`covariance_every` (5 states), `frame` (`"GCRF"` or `"ITRF"`), `covariance_frame` (`"RTN"` or `"REF_FRAME"`),
`time_system`, `object_id`, `creation_date` (UTC text; now where left out), `interpolation_degree`, `comments`.
`oem.write()` is its text and `oem.save( path )` its file; the message's class is on [the products' page](products.md).
A station's passes, its pointing and a TLE take the result or the prediction itself:
`products.passes( prediction, "kiruna", universe=uni )`.

## 7. A run from a file

The command line runs determinations from run files: a YAML document that names a model
file, the fixes' files, the arc, what is estimated and the products. `od.run` is
`lunorbit-od RUN.yaml` from Python:

<!-- example: examples/orbit_determination.py#run -->
```python
# A determination from a run file, as the command line `lunorbit-od examples/leo_od.yaml` runs it: the
# file names a model file and a fixes file; the products' directory is overridden here.
run = od.run(examples / "leo_od.yaml", directory=tempfile.mkdtemp())
document = run.document
print(f"run {document['name']}: {document['statistics']['iterations']} iterations, {document['fixes']['used']} of "
      f"{document['fixes']['count']} fixes used, rms {document['statistics']['rms']:.3f}, "
      f"Cd = {document['estimate']['parameters'][0]['values'][0]:.3f}")
print("products:", sorted(document["products"]), "| inputs:", len(document["inputs"]), "files with their SHA-256")
```

```
run leo_od: 3 iterations, 1413 of 1439 fixes used, rms 0.998, Cd = 3.469
products: ['oem', 'residuals', 'result'] | inputs: 7 files with their SHA-256
```

The result has the result document as a dictionary (`document`, what `result.json` holds), the products'
`directory`, and the run's `od` (an `OdResult`) and `prediction` (a `Prediction`, or None), which work as section 4's
and 6's. A run file still names a model file, not a universe: the files are a contract with the programs that write
them and do not change with this module.

A run description is an object too, with the documents' methods: `od.RunDescription.load( path )`, `.read( text )`,
`.write()`, `.save( path )` and `.schema()`; its parts are classes of the module (`RunArc`, `Fixes`, `Segments`,
`Settings`, `Antenna`, `Previous`, `ManoeuvreDescription`, `PredictionDescription`, `Products`, `OemProduct` and the
rest), each with `to_dict` and `from_dict`. `od.read_result( path )` reads a result document back, checked;
`od.read_error( path )` the `error.json` of a run that failed.

The manoeuvre planner's runs are `lunorbit.plan`: `plan.run( path, directory= )` runs a plan file, as `lunorbit-plan`
does, and gives the plan document as a dictionary; `plan.read_result( path )`, `plan.schema()` and
`plan.result_schema()` beside it.

## Things to know

- What a call is about comes by position, every option by keyword: `od.estimate( universe, start, end, fixes,
  mass=150.0, estimated=[ "Cd" ] )`.
- In the fixes' place, or beside them in a list, `estimate` takes what ground stations measure: ranges, range rates and
  angles ([Orbits from ground stations](tracking.md)).
- A span's end is an epoch or a length from its start, in seconds or with its unit: `od.estimate( universe, start,
  "12 h", fixes )`, `fit.predict( "6 h" )`. Every fix lies inside the span: `fixes.within( start, end )` keeps those
  that do.
- A result holds what it refers to: an `OdResult` and a `Prediction` stay valid after the universe, the fixes and the
  run that made them are gone.
- `state` and `covariance` take one epoch, a list of them, or a grid from `lo.time.grid`.
- The integrator's settings are options of `estimate` and `predict`: `method` (`"dop853"` or `"stormer_cowell"`),
  `rtol`, `atol` and `max_step` (the largest step: 60 s for a field of degree 70, see
  [the methods' page](../methods/integration.md#accuracy)), or `step` and `order`.
- The receiver's antenna away from the centre of mass: `antenna=` (the fixes' offset in the orbit's radial,
  along-track and cross-track axes, km) in `simulate_fixes` and `estimate`, and `estimate_antenna="T"` to estimate
  the components named (letters of R, T, N), with `antenna_sigma=`.
- A burn's mass change is `od.Manoeuvre( ..., delta_mass= )` [kg, negative] or `specific_impulse=` [s].
- `simulate_fixes`, `initial_state` and `estimate` also take a built model in the universe's place
  (`od.estimate( model, start, end, fixes )`, with the state as six numbers in `simulate_fixes( model, epoch, x0,
  epochs )`). A coming version gives the model its place in the interface.
- A field of a run description whose name is a keyword of Python has an underscore after it:
  `PredictionDescription.from_`. The document's key is `from`.
