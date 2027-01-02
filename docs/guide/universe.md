# The universe

A universe is what a mission's flights and questions share: the bodies with their constants, the axes, the ground
stations, the spacecraft, the dynamics and the data files behind them (ephemerides, orientations, kernels). In Python
it is one object, `lunorbit.Universe`. It reads and writes its document, finds its entries by their names, and answers
where its bodies and stations are and how its axes are turned. The complete program is
[`examples/universe.py`](../../examples/universe.py), run from the repository's root:

```
PYTHONPATH=build/gate/python python examples/universe.py
```

It uses the universe of the [page about the Moon](moon.md)
([`examples/scenario/moon/universe.yaml`](../../examples/scenario/moon/universe.yaml)): the Earth, the Moon and the Sun
from DE440, the Moon's mean Earth axes, the axes that turn with the Earth and the Moon, a station near the Moon's south
pole and one at Canberra. The document's fields are in the [reference](../reference/universe.md); how to write one is on
[the scenario documents' page](scenarios.md), section 1.

## 1. A universe from its file

<!-- example: examples/universe.py#load -->
```python
# A universe is read from its file: the bodies, the axes, the stations, the dynamics and the data files behind them.
uni = lo.Universe.load(folder / "universe.yaml")
print(uni.name, uni.bodies.names(), uni.axes.names(), uni.stations.names())
moon = uni.bodies["Moon"]                       # an entry by its name
print(moon.naif_id, moon.gm, moon.shape.equatorial_radius, "Mars" in uni.bodies)
```

`lo` is `import lunorbit as lo`. `Universe.load` reads the file, takes its data files' paths against the file's own
directory, and resolves it: every body gets its NAIF id, and its gm, radius and shape from the kernels where the
document gives none; every name the document uses is checked. All of a file's errors come at once, each with its line.

The lists of named entries (`bodies`, `axes`, `stations`, `dynamics`, `spacecraft`, a spacecraft's `thrusters`) take a
name as well as a number. Values are in the internal units, km, s, kg and rad: the Moon's `gm` is in km³/s².

## 2. Where a body is

<!-- example: examples/universe.py#state -->
```python
# The Moon about the Earth in ICRF: [x, y, z, vx, vy, vz] in km and km/s.
t = lo.Epoch("2026-03-01T12:00:00 UTC")
x = uni.state("Moon", t, center="Earth")
print(x, np.linalg.norm(x[:3]))
# Along other axes: the ones that turn with the Earth and the Moon, where the Moon stays on +x.
print(uni.state("Moon", t, center="Earth", axes="earth_moon"))
```

`uni.state( point, epoch, center=..., axes="icrf" )` is the state of one point about another. The centre is always
written. The axes are `icrf` or one of the universe's own; in axes that turn, the velocity is the one relative to
them, so the Moon above hardly moves. The epoch is an `Epoch` of any scale, or its text
([the time page](time.md)). The state is geometric: where the body is at that instant, without light time.

## 3. Many epochs at once

<!-- example: examples/universe.py#many -->
```python
# A thousand epochs in one call are a thousand rows. The universe keeps the files it read: no call reads them again.
month = lo.time.grid(t, t + 27.5 * lo.DAY, count=1000)
rows = uni.state("Moon", month, center="Earth")
distance = np.linalg.norm(rows[:, :3], axis=1)
print(rows.shape, f"{distance.min():.0f} to {distance.max():.0f} km")
print("perigee:", month[int(distance.argmin())].utc().text(0))
```

A list or a grid of epochs in the epoch's place gives an array with a row an epoch. A row is the same, to the bit,
as the answer for that epoch alone.

## 4. Stations

<!-- example: examples/universe.py#station -->
```python
# A station is a point as a body is. The Earth from the Moon's south pole, along the Moon's mean Earth axes: its
# height above the horizon over the month, by the place's own vertical.
earth = uni.state("Earth", month, center="south", axes="moon_me")[:, :3]
up = uni.state("south", t, center="Moon", axes="moon_me")[:3]
elevation = np.degrees(np.arcsin(earth @ up / (np.linalg.norm(earth, axis=1) * np.linalg.norm(up))))
print(f"the Earth from the south pole: {elevation.min():.2f} to {elevation.max():.2f} deg")
# Canberra's antenna from there, in km.
print(np.linalg.norm(uni.state("canberra", t, center="south")[:3]))
```

Where a station comes by its coordinates, as the station solutions give them, `uni.station_at( "7090", [ x, y, z ] )`
makes the same object from a position in km along the body-fixed axes.

A station's name stands wherever a body's does, as the point or as the centre. It sits at its geodetic place on its
body's shape and turns with its body-fixed axes: along those axes it is at rest. What a station sees of a flight
(elevation above its mask, range, Doppler) is the flight's to answer; the scenario documents' page has it
(sections 5 and 11).

## 5. Rotations and transforms

<!-- example: examples/universe.py#rotation -->
```python
# From one set of axes into another: R takes a vector's components, v_target = R v_source.
r = uni.rotation("icrf", "moon_me", t)
pole = r[2]                                     # the Moon's pole in ICRF: the axes' z is R's third row
print(f"the Moon's pole is {np.degrees(np.arccos(pole[2])):.2f} deg from ICRF's z")
# The 6 x 6 transform takes a state with its velocity, which is then the one relative to the target axes.
transform = uni.transform("moon_me", "earth_moon", t)
in_me = uni.state("Earth", t, center="Moon", axes="moon_me")
print(transform @ in_me)                        # uni.state("Earth", t, center="Moon", axes="earth_moon")
print(uni.rotation("icrf", "moon_me", month).shape, uni.transform("icrf", "moon_me", month).shape)
```

`uni.rotation( source, target, epoch )` is the 3 x 3 matrix between two sets of axes, and `uni.transform` the 6 x 6
matrix `[[R, 0], [R_dot, R]]` for states (the form of SPICE's `sxform`). Many epochs give `n x 3 x 3` and
`n x 6 x 6`.

## 6. The document, changed and written

<!-- example: examples/universe.py#write -->
```python
# The universe is its document: built or changed in Python, written, read back. ESA's antenna at Malargüe added.
mine = uni.copy()
mine.name = "moon-with-malargue"
mine.stations.append(
    lo.universe.Station(
        name="malargue", body="Earth", axes="earth_fixed",
        latitude=math.radians(-35.776), longitude=math.radians(-69.398), height=1.55, mask=math.radians(10.0),
    )
)
text = mine.write()
print(text[text.index("  - name: malargue"):])
with tempfile.TemporaryDirectory() as out:
    mine.save(pathlib.Path(out) / "universe.yaml")
    again = lo.Universe.load(pathlib.Path(out) / "universe.yaml")
print(lo.Universe.read(text) == mine, np.linalg.norm(again.state("malargue", t, center="canberra")[:3]))
```

The classes of a universe's parts are in `lunorbit.universe` (`Body`, `Axes`, `Station`, `Spacecraft`, `Thruster`,
`Dynamics`), each with its fields as keyword arguments. `uni.write()` gives the document's text, `uni.save( path )`
writes it, and `Universe.read( text )` reads a text as written, without resolving it; `uni.resolved()` is that step
on its own, for a universe from text or built by hand. A universe loaded from a file has absolute paths to its data
files, so its document can be saved anywhere.

## 7. A wrong name

<!-- example: examples/universe.py#errors -->
```python
# A name the universe does not have is answered with the ones it has.
for ask in (lambda: uni.bodies["Mon"], lambda: uni.state("Moon", t, center="Erath"), lambda: uni.rotation("icrf", "me", t)):
    try:
        ask()
    except (KeyError, lo.Error) as error:
        print(type(error).__name__, error)
```

## Things to know

- A universe keeps what it has read and built (the ephemerides, its axes' models, the models its flights flew in), from
  the first call that needs it. A universe made from it shares that: a copy, `resolved()`, a solution's. One that is
  changed builds anew at its next call, and what the unchanged one keeps stays. A data file changed on disk meanwhile
  is not seen: load the universe again.
- The universe's own axes are read through one of its dynamics, the first unless `dynamics=` names another: the
  Earth's orientation is tabulated over a dynamics' span, so an epoch outside that span is an error, and a universe
  without a dynamics has `icrf` alone.
- A universe built or changed by hand is resolved before it is evaluated or flown (`uni.resolved()`); one from
  `Universe.load` already is.
- A body's shape, which heights, stations, drag and shadows are measured by, is the spheroid of its radii in the
  constants' kernels (`BODYnnn_RADII`), unless the document writes one. NAIF's `pck00011.tpc` has the Earth's as
  6378.1366 and 6356.7519 km; WGS 84, which a GPS receiver's heights are measured from, is larger by 0.4 m: for those
  heights write its `shape` (`equatorial_radius: 6378.137 km`, `flattening: 0.0033528106647474805`). A body whose
  radii are not a spheroid's has no shape until one is written.
- A dynamics' `span` says which epochs it covers, and a flight does not depend on it. A wide one costs time and memory:
  the Earth's orientation is tabulated over it. Coefficients of a gravity field with a yearly rate (EIGEN-5C's J2 among
  them) follow the time; the force's `epoch` holds them at one epoch instead.
- The points are bodies and stations. A spacecraft's state is its flight's.
- `lunorbit.universe` also has the stations' geometry on its own: `station_position`, `topocentric_axes`,
  `look_angles`, `mask_elevation`, `doppler_shift`.
