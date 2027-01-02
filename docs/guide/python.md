# The engine's model in Python

A script flies a universe ([`lunorbit.propagate` and the trajectory](flights.md)) and solves a [problem](problems.md) on
it. Under a universe's dynamics is the engine's model, and `lunorbit.model` shows that layer: the model description and
its file (the model files that the run and plan files name), the built model, and the propagations of a model with dense
output, with derivatives and in segments. This page is for those, and for work on the engine itself; nothing in the
other pages needs it. The classes are generated from the same field tables as C++ and the model files, so the three
never differ. The complete program is [`examples/model.py`](../../examples/model.py):

```
PYTHONPATH=build/gcc/python python examples/model.py oracle/cache examples/earth_orbit.yaml
```

## 1. Read a model file

<!-- example: examples/model.py#read -->
```python
# A model description from a file: the same types and fields as in C++ and in YAML.
d = lunorbit.model.ModelDescription.read(open(model_file).read(), file=model_file)
print(d.bodies[0])
```

```
Body(name='Earth', naif_id=399, gm=398600.4415, radius=6378.1363, j2=0.0010826359, shape=None)
```

Values are in internal units (km, s, kg, rad), as in C++: `gm` in km³/s².
`lunorbit.model.ModelDescription(...)`, `lunorbit.model.Body(...)` and the other classes take the
fields as keyword arguments, so the same model can also be written in Python. The forces and their parts
(`PointMass`, `ThirdBody`, `Parameter`, `Span`, ...) are `lunorbit.universe`'s: a universe's dynamics is made of the
same ones. A description has the documents' methods: `ModelDescription.read( text )`, `d.write()`, `d.save( path )`
and `ModelDescription.schema()`.

A universe gives the model of one of its dynamics in one call, `universe.model( "leo", mass=150.0 )`: the model a
flight of its spacecraft flies in from that mass, which the universe keeps. That is the model the transfer design's
flights take ([Low-thrust transfers](transfers.md)).

## 2. Change it and build it

<!-- example: examples/model.py#change -->
```python
# Change it in Python, here with a parameter that scales the Moon's pull, and build it.
d.parameters = [lunorbit.universe.Parameter(name="moon_scale")]
d.dynamics.forces[2] = lunorbit.universe.ThirdBody(body="Moon", scale="moon_scale", indirect_oblateness=True)
model = d.build(directory=kernels)
```

- Lists of bodies, parameters and forces are the description's own:
  `d.bodies.append(...)` and `d.bodies[0].gm = ...` change `d`.
- `build` checks the description; errors raise `lunorbit.Error` with the entry
  and, for files, the line: `dynamics.forces[2].body: unknown body 'Mon'`.

## 3. Propagate

<!-- example: examples/model.py#propagate -->
```python
t0 = lunorbit.Epoch("2026-01-01T00:00:00 TDB")
t1 = t0 + 86400.0
x0 = np.array([6778.137, 0.0, 0.0, 0.0, 4.766, 6.009])  # km, km/s
traj = lunorbit.model.propagate(model, t0, x0, t1)
print("x(t1) =", traj.x)
print("x(t0 + 1 h) =", traj.state(t0 + 3600.0))
```

States are numpy arrays; epochs are exact (`lunorbit.Epoch`), and `epoch +
seconds` and `epoch - epoch` work in seconds.

The integrator is DOP853 (`rtol` and `atol`, default 1e-12; `max_step`, the
largest step in seconds, for a field of high degree) unless you ask
for Störmer–Cowell, the multistep method for orbits (section 8 of the C++
guide):

<!-- example: examples/model.py#stormer-cowell -->
```python
# Stormer-Cowell for orbits: one evaluation per step at a fixed step, chosen by the step rule unless step= is given.
sc = lunorbit.model.propagate(model, t0, x0, t1, method="stormer_cowell")
print(f"difference to DOP853: {np.abs(sc.x[:3] - traj.x[:3]).max() * 1e3:.1e} m")
print("evaluations:", sc.evaluations, "against", traj.evaluations)
```

```
difference to DOP853: 4.8e-05 m
evaluations: 1927 against 11732
```

`step=` (seconds) and `order=` (10 by default) choose them yourself; a step
too long for the order's stability is refused. `propagate_derivatives`
takes the same `method`, `step` and `order`.

## 4. Derivatives

<!-- example: examples/model.py#derivatives -->
```python
# The STM and the derivatives with respect to every model parameter, at any epoch of the arc.
at = lunorbit.model.propagate_derivatives(model, t0, x0, t1).at(t1)
print("STM row 0:", at.phi[0])
print("d r(t1) / d moon_scale:", at.psi[:3, 0], "km")
```

```
STM row 0: [  -136.544428     -0.589125     -0.64884   -1173.508166 -75491.999056
 -95319.025054]
d r(t1) / d moon_scale: [-0.046195  0.074229  0.055688] km
```

`propagate_derivatives` carries columns for `x0` and every model parameter
through the propagation (the arc boundary of the C++ guide, section 7);
`parameters={"moon_scale": 1.1}` sets values, and `epoch=True` adds `chi`,
the derivative with respect to the initial epoch.

`propagate_segments` does the same in segments, for empirical accelerations
with a value per segment (the C++ guide, section 11):
`lunorbit.model.propagate_segments(model, t0, x0, t1, boundaries=[...],
segments={"aT": [...]})`, with one value per segment for each parameter in
`segments`. Its `at(t).psi` is a dictionary by parameter name: one column,
or one per segment.

## 5. Dictionaries

<!-- example: examples/model.py#dict -->
```python
# Descriptions convert to and from dictionaries in the file's form (values with units as text).
print(d.bodies[1].to_dict())
print(lunorbit.model.Body.from_dict({"name": "Mars", "naif_id": 4, "gm": "42828.37 km^3/s^2"}))
```

```
{'name': 'Moon', 'naif_id': 301, 'gm': '4902.800066 km^3/s^2'}
Body(name='Mars', naif_id=4, gm=42828.37, radius=0.0, j2=0.0, shape=None)
```

`to_dict()` and `from_dict()` use the form of model files, with units, so a
dictionary from Python code or JSON is checked like a file.

## 6. Orbit determination

Orbit determination from Python has a page of its own, [Orbit determination in Python](od.md): the fixes, the
estimate in a universe's dynamics, its result and prediction, the OEM and the run files are `lunorbit.od`, the
manoeuvre planner's runs `lunorbit.plan`. The products of an orbit (an orbit ephemeris message, a station's passes,
a TLE) are `lunorbit.products`, with [their own page](products.md) too.
