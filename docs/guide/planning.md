# The manoeuvre planner

Impulsive burns placed on an orbit so that its mean elements reach their targets: a height kept, a plane turned, a
ground track brought back, a phase met. The planner (`lunorbit.plan`, the command `lunorbit-plan`) works on a file: an
orbit, a window, a strategy that says how many burns and where, and targets. It gives the burns, what they reach, how
well that is known, and the orbit with them as an orbit ephemeris message. How it solves is on
[a page of its own](../methods/products.md).

The program is [`examples/planning.py`](../../examples/planning.py), the file
[`examples/leo_plan.yaml`](../../examples/leo_plan.yaml):

```
PYTHONPATH=build/gate/python python examples/planning.py examples/leo_plan.yaml
```

The planner is for a few burns on the targets of station keeping. A transfer, a rendezvous or anything with a
constraint along the way is a [problem](problems.md) on a trajectory.

## 1. The file

<!-- example: examples/leo_plan.yaml#plan -->
```yaml
schema_version: 1
kind: plan
name: raise
model: leo_drag.yaml
start:
  state:
    x: 6878 km
    y: 0 km
    z: 0 km
    vx: 0 km/s
    vy: 1.0 km/s
    vz: 7.55 km/s
  sigma:
    x: 5 m
    y: 5 m
    z: 5 m
    vx: 5 mm/s
    vy: 5 mm/s
    vz: 5 mm/s
window:
  start: 2026-01-01T01:00:00 GPS
  end: 2026-01-01T12:00:00 GPS
strategy: along_track_pair
targets:
  semi_major_axis:
    delta: 2 km
prediction:
  duration: 6 h
  consider:
    - name: Cd
      sigma: 0.3
products:
  directory: products/plan
  oem:
    file: raise.oem
    object_name: EXAMPLE
    originator: LUNORBIT
```

- **`model`** is the force model's file (`kind: model`, [its reference](../reference/model.md)), the same that an
  orbit determination takes.
- **`start`** is a state at the window's start in ICRF, with its standard deviations where they are known, or the result
  of an orbit determination: `previous: out/result.json`. The orbit and its covariance then come from that run, and so
  do the estimated parameters named under `parameters`.
- **`window`** is when burns may be. The first is at the first ascending node after its start, unless `place` gives
  another argument of latitude.
- **`strategy`** and **`targets`** say what to do; section 3 has the choices.
- **`prediction`** is how far the orbit with the burns is flown, and what its uncertainty comes from: the start's
  covariance, parameters that are known only so well (`consider`), the burns' own errors (`burn_sigma`).

## 2. Run it

<!-- example: examples/planning.py#run -->
```python
# The plan of the file, its products in a directory of our own; what it gives is the plan document, as written to
# plan.json there.
from lunorbit import plan

raised = plan.run(file, directory=out / "raise")
for burn in raised["burns"]:
    print(burn["epoch"][:19], f"{1e3 * burn['along_track']:.3f} m/s along the track")
for target in raised["targets"]:
    print(f"{target['name']}: {target['before']:.3f} -> {target['after']:.3f} km, wanted {target['wanted']:.3f},")
    print(f"  known to {1e3 * target['sigma']:.1f} m (1 sigma)")
```

```
2026-01-01T02:34:39 0.553 m/s along the track
2026-01-01T03:22:00 0.553 m/s along the track
a: 6874.437 -> 6876.437 km, wanted 6876.437,
  known to 13.6 m (1 sigma)
```

The targets are mean elements, averaged over a revolution in the model's own dynamics: the osculating semi-major axis
moves by kilometres along each orbit, and a target on it would depend on where it is read. `elements: analytical`
takes them by the Eckstein-Ustinov formulas instead.

From the shell the same file is `lunorbit-plan examples/leo_plan.yaml --directory plan_out/raise`. The plan document,
`plan.json`, has every figure above and the files it was made from; `lunorbit.plan.read_result` reads it back, and
`lunorbit.plan.result_schema()` is its JSON Schema.

## 3. Strategies and targets

| `strategy` | Its burns | For |
|---|---|---|
| `along_track` | One along the track | A height, or a phase or a ground track by way of the height |
| `along_track_pair` | Two along the track, half a revolution apart | A height with the eccentricity left as it is; with `eccentricity_vector` among the targets, both |
| `cross_track` | One across the track, at the node (for a target on the node, a quarter of a revolution later) | The inclination, the node |
| `burns` | Those listed in `burns`, each with its place and its direction: one axis, or free | Anything else |

| Target | What it is |
|---|---|
| `semi_major_axis` | The mean semi-major axis: a `value`, or a `delta` from the present one |
| `eccentricity_vector` | The mean e cos ω and e sin ω, a frozen orbit's for instance |
| `inclination` | The mean inclination |
| `node` | The mean node at an epoch |
| `phase` | The mean argument of latitude at an epoch: a place in a constellation |
| `ground_track` | The longitude of an ascending node |

With more unknowns than targets the plan is the one of the least sum of squares; `optimise: true` then makes the sum of
the burns' sizes, what the propellant pays for, as small as it can be:

<!-- example: examples/planning.py#turn -->
```python
# The same start, another strategy and another target: the plane turned by 0.01 deg by a burn across the track at the
# node. Then the burns listed, their directions free and their sum as small as it can be.
text = file.read_text().replace("model: leo_drag.yaml", f"model: {(file.parent / 'leo_drag.yaml').resolve()}")
pair, height = "strategy: along_track_pair", "  semi_major_axis:\n    delta: 2 km"
turn = "  inclination:\n    delta: 0.01 deg"
both = "strategy: burns\nburns:\n  - place: ascending_node\n  - place: half_revolution_later\noptimise: true"

(out / "turn.yaml").write_text(text.replace(pair, "strategy: cross_track").replace(height, turn))
turned = plan.run(out / "turn.yaml", directory=out / "turn")
print(f"the plane alone: {1e3 * turned['total_delta_v']:.3f} m/s")

(out / "both.yaml").write_text(text.replace(pair, both).replace(height, f"{height}\n{turn}"))
best = plan.run(out / "both.yaml", directory=out / "both")
print(f"the plane and the height: {1e3 * best['total_delta_v']:.3f} m/s in {len(best['burns'])} burns")
```

```
the plane alone: 1.328 m/s
the plane and the height: 1.728 m/s in 2 burns
```

Done apart, the two would take 2.434 m/s: each of the two burns does a part of both.

## 4. Burns of a thruster

An impulse stands for a short burn. Where the model has a spacecraft with thrusters, `finite` plans burns that last:

```yaml
optimise: true
finite:
  thruster: main
```

Each burn is centred on its place, its duration and its direction optimised for the least propellant, and the plan
says how long it lasts, what it burns, and what the impulsive plan would have been.

## Things to know

- Every key with its unit, its default and its limits is in [the plan's reference](../reference/plan.md).
- A plan whose targets cannot be met within the window or the burns' largest size still writes its document: each
  target says whether it is `met`.
- The command's exit status says where a run stopped ([the commands](commands.md)).
- The planner works in the engine's model, not in a universe: a start from an orbit determination in a universe's
  dynamics takes that dynamics' model (`universe.model( "leo" )`), written to a file with `model.save`.
