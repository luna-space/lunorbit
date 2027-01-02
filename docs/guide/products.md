# Orbit files, passes and TLEs

What others need of an orbit are its products: the orbit itself as a file anyone reads, the times a ground station
sees the spacecraft and where its antenna points, and a two-line element set for the tools that fly SGP4.
`lunorbit.products` makes them from a [flight](flights.md), from an [orbit determination](od.md)'s result, or from an
orbit ephemeris message that came from elsewhere. The program behind this page, run from the repository's root:

```
PYTHONPATH=build/gate/python python examples/products.py
```

It flies the [flights' page](flights.md)'s low orbit for two days in
[`examples/scenario/orbit/universe.yaml`](../../examples/scenario/orbit/universe.yaml), which has the Earth's
orientation and the two stations the products use. `lo` is `import lunorbit as lo`, and `products` is
`from lunorbit import products`.

Values are in the internal units: km, km/s, s and rad. A TLE's fields alone are in the units its lines write them
in.

## 1. A flight as an orbit ephemeris message

<!-- example: examples/products.py#oem -->
```python
# The flight as an orbit ephemeris message (a CCSDS OEM): a state a minute about the Earth in GCRF, at the whole
# minutes of UTC. The message is written to a file, or as text.
message = products.oem(
    flight, object_name="SAT", originator="LUNA SPACE", object_id="2026-001A", creation_date="2026-03-01T00:00:00"
)
message.save(file)
print(message.start.utc(), message.stop.utc(), len(message.segments), len(message.segments[0].states))
print("\n".join(message.write().splitlines()[:17]))
```

```
2026-03-01T00:00:00 UTC 2026-03-03T00:00:00 UTC 1 2881
CCSDS_OEM_VERS       = 3.0
CREATION_DATE        = 2026-03-01T00:00:00.000000
ORIGINATOR           = LUNA SPACE

META_START
OBJECT_NAME          = SAT
OBJECT_ID            = 2026-001A
CENTER_NAME          = EARTH
REF_FRAME            = GCRF
TIME_SYSTEM          = UTC
START_TIME           = 2026-03-01T00:00:00.000000
STOP_TIME            = 2026-03-03T00:00:00.000000
INTERPOLATION        = LAGRANGE
INTERPOLATION_DEGREE = 8
META_STOP

2026-03-01T00:00:00.000000  5.950546764583580e+03  3.435560452693994e+03 -1.533353426097634e+01  5.100452020482807e-01 -8.496995082493375e-01  7.555583576035944e+00
```

`products.oem( flight, object_name=, originator= )` gives an `Oem`: a CCSDS Orbit Ephemeris Message (502.0-B-3), the
orbit as states at time tags. The standard requires the two names. The tags are whole multiples of `step` seconds
(60) of the message's `time_system` (`"UTC"`, or TAI, TT, GPS, TDB): every one from the flight's start to its end,
or within a `start` and a `stop` given after the flight. The states are about
`center` (the Earth; any body of the universe) in `frame="GCRF"`, ICRF's axes, or in `"ITRF"`: the universe's
body-fixed axes of the Earth, with the velocity relative to them, as the standard means it. The other fields:
`object_id`, `creation_date` (UTC text; now where left out), `interpolation_degree` (8), `itrf_name` (the
`REF_FRAME` an ITRF message writes, `ITRF2000`), `version` and `comments`.

An impulse of the trajectory starts a new segment, as a reader must not interpolate across a jump of the velocity:
the tag at the burn, or the first after it, begins the segment with the state after the burn. A flight has no
covariance; the message with one is an orbit determination's prediction ([its page](od.md), section 6).

`message.write()` is the text and `message.save( path )` the file. The flight must hold its steps (it does unless
flown with `dense=False`) and cover the span in one run of arcs.

## 2. A message read

<!-- example: examples/products.py#read -->
```python
# A message read back, from a file or from text. Its states are the flight's at the tags; between them it
# interpolates (here by Lagrange's polynomial of degree 8), which a state a minute carries to a hundredth of a
# millimetre. A state every five minutes does not: that message is decimetres off between its tags.
read = products.Oem.load(file)
t = t0 + 6 * lo.HOUR + 30.0
print(read.state(t))
print(f"{np.linalg.norm(read.state(t)[:3] - flight.state(t, center='Earth')[:3]) * 1e6:.4f} mm from the flight")
sparse = products.oem(flight, step=300, object_name="SAT", originator="LUNA SPACE")
print(f"{np.linalg.norm(sparse.state(t)[:3] - flight.state(t, center='Earth')[:3]) * 1e3:.2f} m at a step of 300 s")

# In ITRF the states are in the universe's body-fixed axes of the Earth, the velocity relative to them.
fixed = products.oem(flight, t0, t0 + lo.HOUR, frame="ITRF", object_name="SAT", originator="LUNA SPACE")
ground, inertial = fixed.state(t0 + 600.0), flight.state(t0 + 600.0, center="Earth")
print(fixed.segments[0].metadata.ref_frame, f"{np.linalg.norm(ground[3:]):.4f} km/s over the ground,",
      f"{np.linalg.norm(inertial[3:]):.4f} km/s inertial")  # fmt: skip
```

```
[ 1.86100880e+03  2.04100720e+03 -6.29084100e+03  6.26487489e+00
  3.21066590e+00  2.89579115e+00]
0.0046 mm from the flight
0.19 m at a step of 300 s
ITRF2000 7.6913 km/s over the ground, 7.6168 km/s inertial
```

`Oem.load( path )` reads a file and `Oem.read( text )` a text: any OEM of versions 1 to 3, ours or another's. Its
`header`, its `segments` (each with `metadata`, `epochs`, `states`, and the covariances where the file has them) are
there to read and to change. `message.state( epoch )` is the state at an epoch, a row an epoch at many: at a tag the
state written, between tags the segment's own interpolation (Lagrange's polynomial of its degree, or linear), in
the segment's centre and frame. A message that names another interpolation, or none, is read and written all the
same; its states between the tags are refused. `message.start` and `message.stop` are its first and last tags as epochs.

A state a minute of a low orbit interpolates to a hundredth of a millimetre, so that message is the orbit for
every purpose below. Longer steps lose that quickly: at five minutes the same orbit is 0.2 m off between the tags.
At a tag the state is the one written, to the rounding.

In ITRF the states are in the Earth's body-fixed axes and the velocity is the one relative to them: this orbit is
retrograde, so it moves faster over the ground than in inertial axes.

## 3. A station's passes

<!-- example: examples/products.py#passes -->
```python
# A station's passes over the first day: the station is the universe's, by its name. A pass has its rise above the
# station's mask (`aos`), its set (`los`), and where it stood highest and came closest between them.
passes = products.passes(flight, "kiruna", end=t0 + lo.DAY)
print(len(passes), "passes")
for p in passes[:4]:
    up, az = math.degrees(p.highest.elevation), math.degrees(p.highest.azimuth)
    print(f"{p.aos.epoch.utc().text(1)} for {p.duration / 60.0:.1f} min: {up:4.1f} deg up at azimuth {az:5.1f} deg, "
          f"{p.closest.range:6.1f} km at the closest")  # fmt: skip
```

```
10 passes
2026-03-01T00:26:54.9 UTC for 4.7 min:  8.1 deg up at azimuth  72.2 deg, 1858.8 km at the closest
2026-03-01T01:59:44.4 UTC for 8.7 min: 30.2 deg up at azimuth  94.6 deg,  925.8 km at the closest
2026-03-01T03:33:23.9 UTC for 9.2 min: 65.9 deg up at azimuth 296.2 deg,  558.1 km at the closest
2026-03-01T05:07:10.5 UTC for 8.0 min: 21.8 deg up at azimuth 318.1 deg, 1158.2 km at the closest
```

`products.passes( flight, station )` finds the passes of one of the universe's stations on the Earth, in time
order: the spacecraft is in a pass while it stands at or above the station's mask, constant or by azimuth as the
universe's file gives it. Each `Pass` has

- `aos` and `los`, the rise and the set, found to a millisecond; `None` where the orbit (or the window) begins or
  ends inside the pass, which `cut_start` and `cut_end` say, and `start` and `end` are then the window's edge;
- `highest` and `closest`, where the elevation is the highest and the range the least;
- `duration` [s].

Each of these points is a `PassPoint`: `epoch`, `azimuth` (from north towards east), `elevation`, `range`,
`range_rate` (positive while the spacecraft recedes) and `light_time`. `start=` and `end=` narrow the window, and
`step=` (10 s) is how far apart the elevation is sampled before the edges are refined: a pass shorter than it can be
missed.

`light_time="receive"` gives what the station receives at each epoch (sent a light time earlier), `"transmit"` where
to send so that it arrives; the default is the geometry at one instant. There is no refraction.

A pass in which the spacecraft burns is one pass: the flight's own states are read on either side of an impulse. At the
impulse's own epoch `pointing` gives the range rate after it.

A flight's own events find the same times ([the flights' page](flights.md), section 8): `events.contacts` has the
bodies that can stand in the way too. The passes here are the products' method, the one `lunorbit-passes` runs, with the
light's time, and they take any orbit.

An orbit determination's `OdResult` and its `Prediction` are taken as a flight is, with the universe beside them, as
they hold none: `products.passes( prediction, "kiruna", universe=uni )`. The result covers its arc, the prediction the
arc and what follows to its end. `pointing` and `fit_tle` take them too. A station may be given by its name or as the
universe's `Station` itself.

## 4. The pointing along a pass

<!-- example: examples/products.py#pointing -->
```python
# What the station sees along a pass, at its own epochs: the angles an antenna points by, the range and its rate.
first = passes[0]
epochs = lo.time.grid(first.aos.epoch, first.los.epoch, count=5)
table = products.pointing(flight, "kiruna", epochs)
for e, (azimuth, elevation, distance, rate, _) in zip(epochs, table):
    print(f"{e.utc().text(1)} {math.degrees(azimuth):6.1f} {math.degrees(elevation):5.1f} deg {distance:7.1f} km "
          f"{rate:+.3f} km/s")  # fmt: skip
# With the light time, the station receives at an epoch what the spacecraft sent a light time before.
received = products.pointing(flight, "kiruna", epochs, light_time="receive")
shift = math.degrees(received[2, 0] - table[2, 0]) * 3600.0
print(f"light time {received[2, 4] * 1e3:.2f} ms: {shift:+.1f} arcsec in azimuth")
```

```
2026-03-01T00:26:54.9 UTC   41.4   5.0 deg  2116.5 km -3.395 km/s
2026-03-01T00:28:05.5 UTC   55.7   7.3 deg  1927.7 km -1.885 km/s
2026-03-01T00:29:16.0 UTC   72.2   8.1 deg  1858.8 km -0.031 km/s
2026-03-01T00:30:26.6 UTC   88.6   7.3 deg  1923.5 km +1.833 km/s
2026-03-01T00:31:37.2 UTC  103.1   5.0 deg  2109.4 km +3.362 km/s
light time 6.20 ms: -5.3 arcsec in azimuth
```

`products.pointing( flight, station, epochs )` is a row an epoch of the azimuth, the elevation, the range, the
range rate and the light time: `epochs` a list or a grid ([the time page](time.md)), each the station's epoch. The
mask is not applied, so an elevation may be negative. The Doppler shift of a carrier follows from the range rate:
−f · range rate / c one way.

## 5. A two-line element set

<!-- example: examples/products.py#tle -->
```python
# A two-line element set fitted to the two days: SGP4's mean elements, with B*, that keep its orbit closest to the
# flight's. The fit says how close; the TLE writes its lines.
fit = products.fit_tle(flight, name="SAT", catalog=99001, international_designator="26001A")
print(fit.tle.write(), end="")
print(f"{fit.samples} samples, converged {fit.converged}: rms {fit.rms:.3f} km, at most {fit.largest:.3f} km")
```

```
SAT
1 99001U 26001A   26060.00000000  .00000000  00000-0  28707-3 0    13
2 99001  97.4068  30.3337 0011949 293.6882  66.3145 15.24115915    05
2881 samples, converged True: rms 0.643 km, at most 1.131 km
```

`products.fit_tle( flight )` fits SGP4's mean elements to the orbit: the elements at `epoch` (the span's start where
left out) that bring SGP4's positions closest to the orbit's at samples `step` seconds (60) apart from `start` to `end`.
B*, SGP4's drag term, is estimated unless `estimate_bstar=False` holds it at `bstar`. Two days of a low orbit are a good
span: over one day B* is poorly separated from the rest. The identifiers are the TLE's: `name` (its title line),
`catalog`, `classification`, `international_designator`, `element_set`, `revolution`.

The `TleFit` has the `tle` and how well it holds: `rms` and `largest`, the position's error against the orbit over
the span [km], `rms_rtn` by axis, `at_end`, with `samples`, `converged`, `iterations`, and `cut` where the span
stopped at a break of the orbit's segments (a burn). SGP4 is an analytical theory with a simple atmosphere: a
kilometre or so over two days is what it holds of a low orbit, and no fit does better. Orbits with a period of 225
minutes or more (SGP4's deep-space branch) are refused.

## 6. SGP4's orbit from a TLE

<!-- example: examples/products.py#sgp4 -->
```python
# A TLE read from its lines, and SGP4's orbit from it: in TEME, its own frame, or through a universe's Earth
# orientation in GCRF or ITRF. Against the flight it is off by what the fit said.
tle = products.Tle.read(fit.tle.write())
print(tle.name, tle.catalog, tle.epoch, tle.inclination, tle.mean_motion)
hours = lo.time.grid(t0, t0 + 2 * lo.DAY, step=6 * lo.HOUR)
sgp4 = tle.state(hours, frame="GCRF", universe=uni)
print(np.linalg.norm(sgp4[:, :3] - flight.state(hours, center="Earth")[:, :3], axis=1).round(3))
```

```
SAT 99001 2026-03-01T00:00:00 UTC 97.4068 15.24115915
[0.636 0.626 1.112 0.692 0.223 0.707 0.813 1.12  0.435]
```

`Tle.read( text )` reads two lines, or three with the name first; `tle.write()` writes them and `tle.lines` gives
the two alone. The fields are a TLE's own, to read and to change: `inclination`, `node`, `argument_of_perigee` and
`mean_anomaly` in degrees, `mean_motion` in revolutions a day, `eccentricity`, `bstar`, and the identifiers;
`tle.epoch` is its epoch in UTC.

`tle.state( epoch )` is SGP4's state at an epoch, a row an epoch at many. SGP4's own frame is TEME, the default.
`frame="GCRF"` or `"ITRF"` with `universe=` takes it through that universe's Earth orientation, and is the state to
compare with a flight's.

## 7. The products of a message

<!-- example: examples/products.py#message -->
```python
# The products of an orbit that is no flight of ours: a message, with the universe whose station and Earth
# orientation they use.
perth = products.passes(read, "perth", universe=uni, start=t0 + lo.DAY, light_time="receive")
print(len(perth), "passes;", perth[0].aos.epoch.utc().text(1), f"{perth[0].aos.light_time * 1e3:.2f} ms")
again = products.fit_tle(read, universe=uni, start=t0, end=t0 + lo.DAY, estimate_bstar=False)
print(f"a day with B* held at zero: rms {again.rms:.3f} km")
```

```
3 passes; 2026-03-02T07:18:41.3 UTC 6.96 ms
a day with B* held at zero: rms 0.680 km
```

`passes`, `pointing` and `fit_tle` take an `Oem` in the flight's place, with `universe=`: the station, the Earth's shape
and its orientation are the universe's. The message must be about the Earth (`CENTER_NAME = EARTH`), in GCRF, EME2000 or
ITRF. A message holds only what it was given: between two of its segments, as on either side of a burn, it has no
states, and a pass there ends with one segment and starts again with the next. A flight, an estimate or a prediction
given itself has no such gap.

## 8. Runs from files

The command lines `lunorbit-passes`, `lunorbit-tle`, `lunorbit-events` and `lunorbit-ephemeris` make
their products from run files: a YAML document that names the orbit (an ephemeris, or an orbit determination's
result to continue), a model file, and what to make. From Python they are `products.run_passes( path )`,
`run_tle`, `run_events` and `run_ephemeris`, each returning its document as a dictionary and leaving its files
where the run file says, or in `directory=`. `read_passes_result` and its kin read a document back;
`passes_schema()`, `passes_result_schema()` and theirs are the JSON Schemas. Every field is in
[the reference](../reference/README.md).
