# Orbits from ground stations

A spacecraft without a GNSS receiver, or one whose receiver is in doubt, is followed from the ground: a station
measures how far it is (range), how fast that changes (Doppler) and where its antenna points. `lunorbit.od.estimate`
takes these measurements in the place of navigation fixes, or beside them. The program behind this page, run from the
repository's root:

```
PYTHONPATH=build/gate/python python examples/station_tracking.py
```

The estimation is the one of [Orbit determination in Python](od.md): the same estimate, covariance, segments,
manoeuvres and prediction. This page has what is the stations' own. The equations are in
[the methods](../methods/orbit-determination.md#ground-stations-tracking).

Values are in the internal units throughout: km, km/s, rad and s.

## 1. The stations

A station is a part of the [universe](universe.md): a place on the Earth in the Earth-fixed axes, with a mask, the
elevation below which it sees nothing. Stations come from the universe's file, or are added in Python:

<!-- example: examples/station_tracking.py#stations -->
```python
# The flights' universe has two stations, each a place on the Earth with a mask; a third is added here.
uni = lo.Universe.load(examples / "scenario" / "orbit" / "universe.yaml")
uni.stations.append(lo.universe.Station(
    name="svalbard", body="Earth", axes="itrf", latitude=math.radians(78.23), longitude=math.radians(15.39),
    height=0.45, mask=math.radians(5.0),
))  # fmt: skip

# The truth, which the estimation does not know: another drag coefficient.
truth = uni.copy()
truth.dynamics["leo"].parameters["Cd"].value = 2.6
```

## 2. What they measure

Here the measurements are simulated: `simulate_tracking` takes an orbit that has been flown and gives what each station
measures of it at the epochs asked, wherever the spacecraft stands above the station's mask. `sigma` names the kinds to
measure, each with the standard deviation of its noise:

<!-- example: examples/station_tracking.py#simulate -->
```python
# Twelve hours of a 500 km orbit, and what the stations measure of it every 10 s while it is above their masks:
# ranges to 5 m, range rates counted over 1 s to 1 mm/s, angles to a hundredth of a degree, through the air. Perth's
# ranges are all 30 m long, as a delay in its equipment would make them.
MASS = 150.0
START = lo.Epoch("2026-03-01T00:00:00 UTC")
END = START + 12 * lo.HOUR
orbit = KeplerianOrbit(
    center="Earth", frame="equator", semi_major_axis=6878.0, eccentricity=0.001, inclination=math.radians(97.4),
    node=math.radians(30.0), argument_of_perigee=0.0, true_anomaly=0.0,
)  # fmt: skip
flight = lo.propagate(truth, orbit, START, END, mass=MASS)
angle = math.radians(0.01)
tracking = od.simulate_tracking(
    flight, ["kiruna", "svalbard", "perth"], lo.time.grid(START, END, step=10.0),
    sigma={"range": 5e-3, "range_rate": 1e-6, "azimuth": angle, "elevation": angle}, count=1.0,
    biases=[od.Bias("perth", "range", 0.030)], troposphere=True, seed=7,
)  # fmt: skip
print(tracking)
for station in tracking.stations:
    print(f"  {station}: {len(tracking.of(station=station, kind='range'))} ranges")
```

```
Tracking(3338 measurements from kiruna, svalbard, perth, 2026-03-01T00:23:20 UTC to 2026-03-01T11:27:50 UTC)
  kiruna: 339 ranges
  svalbard: 418 ranges
  perth: 78 ranges
```

The kinds are:

| Kind | What it is | Unit |
|---|---|---|
| `range` | two-way: half the length of the signal's way up and down | km |
| `range_one_way` | the length of the way down | km |
| `range_rate` | the mean rate of the two-way range over the `count` seconds that end at the epoch; with a count of 0 the instant's | km/s |
| `azimuth`, `elevation` | where the antenna points: from north towards east, above the horizon | rad |
| `laser_range` | a laser's two-way range, as `range` ([section 7](#7-laser-ranges)) | km |

The epoch is the one at which the station receives the signal. The light's time is solved on the way up and down, so a
range is that of a spacecraft that moved meanwhile.

With `troposphere=True` the signals go through the air, which makes a range longer and an elevation higher: by about
25 m and 0.17° at 5° of elevation, by 5 m and 0.03° at 30°. Without it they travel in a vacuum.

The orbit may also be an estimate, a prediction or an orbit ephemeris message, with `universe=`: that is how to ask
beforehand what a campaign of two passes a day would give.

## 3. Your own measurements

Measurements of your own are columns: the epochs, the station, the kind, the values and their standard deviations. What
is the same for all is given once:

<!-- example: examples/station_tracking.py#columns -->
```python
# Measurements of your own, by columns: the epochs of reception (any scale, or text), a station and a kind for all or
# one an epoch, the values and their standard deviations [km, km/s, rad]. Two sets are joined by +.
epochs = ["2026-03-01T04:10:00 UTC", "2026-03-01T04:10:10 UTC", "2026-03-01T04:10:20 UTC"]
ranges = od.Tracking(epochs, "kiruna", "range", [1684.221, 1618.404, 1553.270], sigma=5e-3)
rates = od.Tracking(epochs, "kiruna", "range_rate", [-6.6210, -6.5491, -6.4698], sigma=1e-6, count=1.0)
mine = ranges + rates
print(mine.kind, mine.values)
```

```
['range', 'range', 'range', 'range_rate', 'range_rate', 'range_rate'] [1684.221  1618.404  1553.27     -6.621    -6.5491   -6.4698]
```

### From a station's file

Stations deliver a pass as a CCSDS Tracking Data Message, which `load` reads (the key-value form, KVN):

<!-- example: examples/station_tracking.py#message -->
```python
# A station's file: a CCSDS Tracking Data Message. It carries no standard deviations, and leaves to an agreement with
# the station whether a two-way range is the whole way up and down or half of it. Its name for the station is its own.
received = od.Tracking.load(
    examples / "station_pass.tdm", two_way="whole", stations={"KIR-1": "kiruna"},
    sigma={"range": 5e-3, "range_rate": 1e-6, "azimuth": angle, "elevation": angle},
)  # fmt: skip
print(received)
```

```
Tracking(76 measurements from kiruna, 2026-03-01T03:33:30 UTC to 2026-03-01T03:42:30 UTC)
```

It takes `RANGE`, `DOPPLER_INTEGRATED`, `DOPPLER_INSTANTANEOUS`, `ANGLE_1` and `ANGLE_2` as azimuth and elevation, and
`RECEIVE_FREQ` with the uplink's `TRANSMIT_FREQ` at a constant frequency, one-way, two-way or from station to station as
the message's `PATH` says. Tags and counts are moved to the epochs used here, and corrections that the message names and
says are not applied are applied.

The standard leaves some of a message's meaning to an agreement between the agencies. Where a message needs such an
answer and the call does not give it, the error asks for it:

- `two_way`: two-way ranges and range rates are the `"whole"` way's, up and down, or `"half"` of it;
- `delays`: the delays of the equipment that the message names are still `"included"`, and are then taken off, or the
  station has `"removed"` them;
- `turnaround`: the ratio by which the spacecraft's transponder multiplies the frequency, where the message has none;
- `sigma`: the standard deviations, for each kind in the message;
- `skip=["CLOCK_BIAS"]` leaves out a keyword that the estimate has no use for.

Signal powers, weather and the like are passed over. Ambiguous ranges, range units, differenced data, relayed signals
and ramped uplinks are refused by name. The standard asks stations not to correct for the atmosphere, so such a file
usually wants `troposphere=True` in the estimate.

`save` writes such a message, and `write` gives its text:

<!-- example: examples/station_tracking.py#save -->
```python
# The other way: tracking written as such a message, for somebody else to read. The names in it are the reader's.
mine.save(
    work / "kiruna.tdm", spacecraft="2026-001A", originator="LUNORBIT", two_way="whole", stations={"kiruna": "KIR-1"}
)
print("\n".join((work / "kiruna.tdm").read_text().splitlines()[5:22]))
```

```
COMMENT Two-way values are of the whole way, up and down.
TIME_SYSTEM          = UTC
START_TIME           = 2026-03-01T04:10:00.000000000
STOP_TIME            = 2026-03-01T04:10:20.000000000
PARTICIPANT_1        = KIR-1
PARTICIPANT_2        = 2026-001A
MODE                 = SEQUENTIAL
PATH                 = 1,2,1
TIMETAG_REF          = RECEIVE
RANGE_UNITS          = km
META_STOP

DATA_START
RANGE                = 2026-03-01T04:10:00.000000000 3368.442
RANGE                = 2026-03-01T04:10:10.000000000 3236.808
RANGE                = 2026-03-01T04:10:20.000000000 3106.54
DATA_STOP
```

`spacecraft` is the participant's name, by custom the international designator, and `two_way` says which two-way values
the reader is to have; a comment in the message says it too. The tags are UTC, at the reception, to a nanosecond
(`epoch_digits`). A message has no place for standard deviations, so the reader is told them another way, and none for a
laser's light: laser ranges are not written.

### By hand

A few conversions, for what stations deliver in other ways:

- a two-way range given as the whole way up and down, or as a time: halve it, times 299792.458 km/s;
- a Doppler shift counted over `count` seconds, of a carrier of frequency `f` that the spacecraft turns round
  coherently: the range rate is `-299792.458 * shift / (2 * f)`, with `f` the frequency received from a spacecraft
  that stands still;
- a count tagged at its middle or its start: move the epoch to its end;
- a signal sent up by another station: `uplink="svalbard"`, and the station is the one that received it.

Ask whether the station took the air's delay and refraction off already, as many do. That decides `troposphere` in the
next step.

## 4. The estimate

Tracking gives no first state by itself, so `x0` is given: the state at the arc's start about the Earth's centre (the
dynamics' centre, [section 8](#8-about-the-moon)), in ICRF. A launcher's injection report or the spacecraft's TLE is
near enough. A station's equipment often has a delay that nobody knows exactly: `biases` estimates a constant offset for
a station's measurements of one kind, with the orbit:

<!-- example: examples/station_tracking.py#estimate -->
```python
# The first state: a few kilometres off, as an injection's or an old TLE's is. The bias of Perth's ranges is
# estimated with the orbit, from 0 with an a priori sigma of 100 m; the air's delay and bending are modelled.
first = orbit.state(truth, START) + np.array([2.0, -3.0, 1.0, 2e-3, -1e-3, 2e-3])
fit = od.estimate(uni, START, END, tracking, x0=first, mass=MASS, estimated=["Cd"],
                  biases=[od.Bias("perth", "range", sigma=0.1)], troposphere=True)
print(f"converged: {fit.converged} in {fit.iterations} iterations, {fit.measurements} measurements used, "
      f"{fit.edited} edited, rms {fit.rms:.3f}")
bias, cd = fit.biases["perth.range"], fit.columns.index("Cd")
print(f"Perth's range bias: {bias.value * 1e3:.1f} +- {bias.sigma * 1e3:.1f} m; "
      f"Cd = {fit.parameters['Cd'][0]:.4f} +- {fit.sigma[cd]:.4f}")
```

```
converged: True in 8 iterations, 3338 measurements used, 0 edited, rms 0.995
Perth's range bias: 29.9 +- 0.6 m; Cd = 2.5999 +- 0.0004
```

With `troposphere=True` the measurements are taken as the antenna made them, and the delay and the bending of the air
are modelled, from the climate of each station's latitude, height and day of the year: no weather is asked for. Leave it
out for data that a station has corrected.

`od.Bias( "perth", "range", 0.030, estimated=False )` applies a bias that is known. The estimated parameters, the
segments, the empirical accelerations and the manoeuvres are as [the page on fixes](od.md) has them.

Every measurement lies inside the arc, its signal's way included: `tracking.within( start, end )` keeps those that do.
It leaves two seconds for the way, enough to 600 000 km; farther out give it more, `margin=34.0` to 10 million km.

## 5. What is left

`fit.tracking` has the residual of every measurement (`residuals`, in the order given), whether it was used (`used`)
and the elevation it was seen at (`elevations`), and by station and kind their statistics:

<!-- example: examples/station_tracking.py#residuals -->
```python
# What is left, by station and kind: the residuals' mean and RMS, and their RMS over their sigma.
for name, s in fit.tracking.statistics.items():
    unit, factor = {"range": ("m", 1e3), "range_rate": ("mm/s", 1e6)}.get(name.split(".")[1], ("deg", 180 / math.pi))
    print(f"{name:20s} {s.measurements - s.edited:4d} of {s.measurements:4d}  mean {s.mean * factor:8.4f}  "
          f"rms {s.rms * factor:7.4f} {unit:5s} normalised {s.normalised:.2f}")
```

```
kiruna.azimuth        339 of  339  mean  -0.0000  rms  0.0099 deg   normalised 0.99
kiruna.elevation      339 of  339  mean  -0.0002  rms  0.0096 deg   normalised 0.96
kiruna.range          339 of  339  mean  -0.1620  rms  5.3501 m     normalised 1.07
kiruna.range_rate     339 of  339  mean   0.0005  rms  1.0532 mm/s  normalised 1.05
perth.azimuth          78 of   78  mean  -0.0014  rms  0.0114 deg   normalised 1.14
perth.elevation        78 of   78  mean   0.0009  rms  0.0114 deg   normalised 1.14
perth.range            78 of   78  mean   0.0010  rms  4.5147 m     normalised 0.90
perth.range_rate       77 of   77  mean   0.0438  rms  1.0062 mm/s  normalised 1.01
svalbard.azimuth      418 of  418  mean   0.0007  rms  0.0100 deg   normalised 1.00
svalbard.elevation    418 of  418  mean   0.0005  rms  0.0095 deg   normalised 0.95
svalbard.range        418 of  418  mean   0.1829  rms  4.7094 m     normalised 0.94
svalbard.range_rate   417 of  417  mean   0.0071  rms  0.9653 mm/s  normalised 0.97
```

A normalised RMS of 1 says that the residuals are as large as their standard deviations say. Outliers are left out kind
by kind: a bad set of angles leaves out no range.

The truth is known here, so the error is too. What is not modelled goes into the orbit, and shows in the RMS, or it
costs measurements:

<!-- example: examples/station_tracking.py#check -->
```python
# Against the truth, every 5 minutes: the orbit as estimated, with the bias ignored, and with the air ignored.
times = lo.time.grid(START, END, step=300.0)


def error(estimate):
    """The RMS of the position's error over the arc [m]."""
    apart = estimate.state(times)[:, :3] - flight.state(times, center="Earth")[:, :3]
    return np.sqrt((apart**2).sum(axis=1).mean()) * 1e3


ignored = od.estimate(uni, START, END, tracking, x0=first, mass=MASS, estimated=["Cd"], troposphere=True)
vacuum = od.estimate(uni, START, END, tracking, x0=first, mass=MASS, estimated=["Cd"],
                     biases=[od.Bias("perth", "range", sigma=0.1)])
for name, estimate in (("as estimated", fit), ("the bias ignored", ignored), ("the air ignored", vacuum)):
    print(f"{name:16s}: position error {error(estimate):5.2f} m RMS, residuals' rms {estimate.rms:5.2f}, "
          f"{estimate.edited} edited")
```

```
as estimated    : position error  0.09 m RMS, residuals' rms  1.00, 0 edited
the bias ignored: position error  0.10 m RMS, residuals' rms  1.01, 74 edited
the air ignored : position error 36.94 m RMS, residuals' rms 36.27, 9 edited
```

Without its bias, Perth's ranges are left out as outliers, and the other measurements hold the orbit. Without the air
there is no orbit that fits. So look at both numbers, the RMS and how many of a station's measurements were left out.

## 6. Beside a receiver's fixes

`estimate` takes a list: one set of fixes and any number of trackings, each measurement weighted by its own standard
deviation. The fixes then give the first state. Here the receiver falls silent after two hours:

<!-- example: examples/station_tracking.py#fixes -->
```python
# Beside a receiver's fixes, one a minute until it fell silent after two hours: each measurement by its own sigma, and
# no first state to give.
fixes = od.simulate_fixes(truth, orbit, START, lo.time.grid(START, START + 2 * lo.HOUR, step=60.0), mass=MASS,
                          sigma_r=5e-3, velocities=False, seed=11)
both = od.estimate(uni, START, END, [fixes, tracking], mass=MASS, estimated=["Cd"],
                   biases=[od.Bias("perth", "range", sigma=0.1)], troposphere=True)
alone = od.estimate(uni, START, END, fixes, mass=MASS, estimated=["Cd"])
print(f"fixes alone {error(alone):.1f} m, with the tracking {error(both):.1f} m")
```

```
fixes alone 64.2 m, with the tracking 0.1 m
```

## 7. Laser ranges

A laser station times a pulse of light to a satellite with reflectors and back, to millimetres. Two things change at
that level. The air delays light by the weather, which the station measures with its ranges. And the station itself
moves, by up to 0.4 m in a day, with the tide that the Moon and the Sun raise in the solid Earth.

The stations come with their coordinates rather than a latitude and a longitude. `station_at` turns them into a station
on the universe's own ellipsoid:

<!-- example: examples/laser_ranging.py#stations -->
```python
# Laser stations by their coordinates [km] in the Earth-fixed axes, as a station solution gives them (ITRF, at the
# epoch of the arc). The names are the numbers the files call them by.
uni = lo.Universe.load(examples / "scenario" / "orbit" / "universe.yaml")
places = {
    "9001": [3513.6, 778.9, 5248.2],
    "9002": [-2389.0, 5043.3, -3078.5],
    "9003": [1130.7, -4831.4, 3994.1],
}
for name, position in places.items():
    uni.stations.append(uni.station_at(name, position))
```

The coordinates are those of the arc's days: a station solution gives a velocity with them, centimetres a year.

`load_crd` reads the normal points of a Consolidated Laser Ranging Data file (CRD, versions 1 and 2), the form in which
the International Laser Ranging Service hands them out. Every station in it is taken, under its number, unless
`stations={"7090": "yarragadee"}` names those wanted:

<!-- example: examples/laser_ranging.py#file -->
```python
# Half a day's normal points of a sphere covered in reflectors, 25 cm of which are between the surface they answer
# from and the centre of mass. The sigma is the data's and the models' together: 1 cm.
points = od.Tracking.load_crd(examples / "laser_points.crd", sigma=1e-5, centre_of_mass=2.51e-4)
print(points)
print(points.light[0])
```

```
Tracking(68 measurements from 9001, 9002, 9003, 2026-03-02T00:01:00.000000 UTC to 2026-03-02T11:57:00.000000 UTC)
LaserLight(wavelength=0.532, pressure=1009, temperature=284, humidity=55)
```

This file is a simulated one. The estimate is the one of section 4, with `station_tides=True` beside the air; the
universe then needs the Moon and the Sun and their ephemerides:

<!-- example: examples/laser_ranging.py#estimate -->
```python
START = lo.Epoch("2026-03-02T00:00:00 UTC")
END = START + 12 * lo.HOUR
first = np.array([-2200.0, 3592.0, 11494.0, 5.307, 2.084, 0.386])  # ICRF, a few kilometres off
fit = od.estimate(uni, START, END, points, x0=first, mass=400.0, max_step=120.0, troposphere=True, station_tides=True)
print(f"converged: {fit.converged} in {fit.iterations} iterations, rms {fit.rms:.2f}, {fit.edited} edited")
for name, s in fit.tracking.statistics.items():
    print(f"  {name}: {s.measurements} points, rms {s.rms * 1e6:.1f} mm")
print(f"position at the start: +- {np.linalg.norm(fit.sigma[:3]) * 1e6:.0f} mm")
```

```
converged: True in 4 iterations, rms 0.92, 0 edited
  9001.laser_range: 17 points, rms 7.0 mm
  9002.laser_range: 22 points, rms 9.0 mm
  9003.laser_range: 29 points, rms 10.4 mm
position at the start: +- 13 mm
```

What the two corrections are worth:

<!-- example: examples/laser_ranging.py#without -->
```python
# The same without the tide, and without the air.
rigid = od.estimate(uni, START, END, points, x0=first, mass=400.0, max_step=120.0, troposphere=True)
vacuum = od.estimate(uni, START, END, points, x0=first, mass=400.0, max_step=120.0, station_tides=True)
for name, estimate in (("without the tide", rigid), ("without the air", vacuum)):
    left = estimate.tracking.residuals[estimate.tracking.used]
    print(f"{name}: residuals {np.sqrt((left**2).mean()) * 1e3:.3f} m, {estimate.edited} edited, "
          f"the start moved by {np.linalg.norm(estimate.x0[:3] - fit.x0[:3]) * 1e3:.2f} m")
```

```
without the tide: residuals 0.072 m, 0 edited, the start moved by 0.18 m
without the air: residuals 4.128 m, 0 edited, the start moved by 14.88 m
```

Ranges of your own are a `Tracking` of the kind `"laser_range"` with their `light`, one for all or a list:
`od.LaserLight( wavelength=0.532, pressure=985.0, temperature=297.0, humidity=35.0 )`, in µm, hPa, K and %.
`simulate_tracking` takes the same `light`, and `station_tides`.

With real data the forces decide what is reached. For residuals of two centimetres on a satellite such as LAGEOS (5900
km high) the universe wants a gravity field to degree 30 or so, the solid tides, the Moon, the Sun and Venus, the
radiation pressure with `Cr` near 1.13, and an empirical acceleration once a revolution for what is left. Low satellites
ask for far more of the field and of the air.

## 8. About the Moon

The same stations follow a spacecraft about the Moon. What changes is the universe: its dynamics are about the Moon, and
it has the ephemerides of the Moon, the Earth and the Sun, and the Earth's orientation for the stations:

<!-- example: examples/scenario/lunar_tracking/universe.yaml#universe -->
```yaml
schema_version: 1
kind: universe
name: lunar-tracking
constants:
  - ../../../oracle/cache/gm_de440.tpc
  - ../../../oracle/cache/pck00011.tpc
  - ../../../oracle/cache/moon_de440_250416.tf
ephemerides:
  - ../../../oracle/cache/de440s.bsp
orientations:
  - ../../../oracle/cache/moon_pa_de440_200625.bpc
earth_orientation:
  precession_nutation:
    - ../../../oracle/cache/tab5.2a.txt
    - ../../../oracle/cache/tab5.2b.txt
    - ../../../oracle/cache/tab5.2d.txt
  eop: ../../../oracle/independent/data/finals2000A_2026.txt
bodies:
  - Earth
  - Moon
  - Sun
axes:
  - name: itrf
    type: body_fixed
    body: Earth
dynamics:
  - name: orbiter
    center: Moon
    span:
      start: 2026-02-28T00:00:00 TDB
      end: 2026-03-05T00:00:00 TDB
    forces:
      - type: point_mass
        body: Moon
      - type: spherical_harmonics
        body: Moon
        field: ../../../oracle/cache/gl1800f_200_sha.tab
        degree: 8
        order: 8
        model: pa
      - type: third_body
        body: Earth
      - type: third_body
        body: Sun
stations:
  - name: canberra
    body: Earth
    axes: itrf
    latitude: -35.398 deg
    longitude: 148.982 deg
    height: 692 m
    mask: 10 deg
  - name: goldstone
    body: Earth
    axes: itrf
    latitude: 35.338 deg
    longitude: -116.875 deg
    height: 960 m
    mask: 10 deg
  - name: madrid
    body: Earth
    axes: itrf
    latitude: 40.426 deg
    longitude: -4.254 deg
    height: 837 m
    mask: 10 deg
```

On this orbit the Moon hides the spacecraft for nearly half an hour of each two. `simulate_tracking` leaves those
measurements out: the body an orbit is about hides what is behind it, and `hidden_by=` names others, or none with `()`.

<!-- example: examples/lunar_tracking.py#simulate -->
```python
# Half a day of a polar orbit 100 km above the Moon, and what three stations measure of it each minute: ranges to 2 m,
# range rates counted over the minute to 0.1 mm/s. Behind the Moon the spacecraft is not seen.
uni = lo.Universe.load(examples / "scenario" / "lunar_tracking" / "universe.yaml")
START = lo.Epoch("2026-03-01T00:00:00 UTC")
END = START + 12 * lo.HOUR
orbit = KeplerianOrbit(
    center="Moon", frame="icrf", semi_major_axis=1837.4, eccentricity=0.001, inclination=math.radians(85.0),
    node=math.radians(40.0), argument_of_perigee=0.0, true_anomaly=0.0,
)  # fmt: skip
flight = lo.propagate(uni, orbit, START, END)
tracking = od.simulate_tracking(
    flight, ["canberra", "goldstone", "madrid"], lo.time.grid(START, END, step=60.0),
    sigma={"range": 2e-3, "range_rate": 1e-7}, count=60.0, seed=5,
)  # fmt: skip
print(tracking)
```

```
Tracking(1879 measurements from canberra, goldstone, madrid, 2026-03-01T00:01:00 UTC to 2026-03-01T12:00:00 UTC)
```

The state to start from is about the Moon's centre, and so are the estimate's:

<!-- example: examples/lunar_tracking.py#estimate -->
```python
# The first state is about the Moon's centre, a kilometre off.
first = orbit.state(uni, START) + np.array([1.0, -0.5, 0.7, 5e-4, -3e-4, 2e-4])
fit = od.estimate(uni, START, END, tracking, x0=first)
print(f"converged: {fit.converged} in {fit.iterations} iterations, {fit.measurements} measurements used, "
      f"{fit.edited} edited, rms {fit.rms:.3f}")
times = lo.time.grid(START, END, step=300.0)
apart = np.linalg.norm(fit.state(times)[:, :3] - flight.state(times)[:, :3], axis=1)
print(f"position error over the arc: {apart.max() * 1e3:.2f} m at most")
```

```
converged: True in 5 iterations, 1879 measurements used, 0 edited, rms 0.974
position error over the arc: 0.19 m at most
```

The stations' coordinates are the Earth's and the orbit's are the Solar System's: the two frames' lengths and clocks
differ enough to make a range to the Moon about 10 m longer than the ephemerides' plain difference. `estimate` and
`simulate_tracking` have that in them ([the methods](../methods/orbit-determination.md#about-another-body)); the
products' `pointing` gives the plain distance.

Here the truth and the estimate fly in the same forces. A real orbiter's tracking is fitted only as well as its forces
are known, above all the Moon's field, of which a low orbit feels many degrees more than the eight taken here.

## Things to know

- A campaign names its stations; the universe of the `estimate` has their places. The same measurements fit in another
  universe with the same stations' names.
- `tracking.of( station="perth", kind="range" )` picks measurements, and `a + b` joins two sets. Two passes of a day are
  two trackings in a list.
- One station alone sees an orbit's plane poorly: with ranges of a single pass, give `x0_sigma`, or wait for the next
  pass.
- Angles of a hundredth of a degree are 200 m at 1000 km. They help a first determination and hardly change one that has
  ranges.
- A universe's station may have its mask by azimuth (`horizon`): the simulator follows it; the estimate takes
  every measurement given, at any elevation.
- The climate's delay is good to about 5 cm straight up and half a metre at 5° of elevation; below 3° no model of this
  kind holds, so leave such measurements out. The ionosphere is not modelled: in S band it adds metres to a range by
  day, in X band a tenth of that.
- The stations are on the Earth. An orbit about another body is taken within 10 million km of the Earth.
