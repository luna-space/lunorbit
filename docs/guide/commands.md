# The commands

The wheel installs seven commands. Six run one file each: a description in YAML of what to compute and where its
products go, the same description the Python functions of the same names take, so a run from a script and a run
from a shell give the same files. The seventh fetches the public data files.

| Command | Its file | Writes | From Python |
|---|---|---|---|
| `lunorbit-od RUN.yaml` | [an orbit determination run](../reference/run.md) | the result document, the residuals' table, the predicted orbit as an OEM | `lunorbit.od.run` ([Orbit determination in Python](od.md)) |
| `lunorbit-plan PLAN.yaml` | [a manoeuvre plan](../reference/plan.md) | the plan document, the orbit with its burns as an OEM | `lunorbit.plan.run` ([The manoeuvre planner](planning.md)) |
| `lunorbit-passes PASSES.yaml` | [ground station passes](../reference/passes.md) | the passes document, a pointing table | `lunorbit.products.run_passes` ([Orbit files, passes and TLEs](products.md)) |
| `lunorbit-tle TLE.yaml` | [a TLE fitted to an orbit](../reference/tle.md) | the TLE, the OMM, the fit's errors | `lunorbit.products.run_tle` |
| `lunorbit-events EVENTS.yaml` | [orbit events](../reference/events.md) | the events document, a ground track's table | `lunorbit.products.run_events` |
| `lunorbit-ephemeris EPHEMERIS.yaml` | [an ephemeris converted, a state as an OPM](../reference/ephemeris.md) | the ephemeris written again, an OPM | `lunorbit.products.run_ephemeris` |
| `lunorbit-data list`, `lunorbit-data fetch DIRECTORY` | none | the public data files | `lunorbit.data` ([Getting started](getting-started.md)) |

## A run

Each of the six takes its file and, optionally, the directory its products go to in place of the file's own:

```bash
lunorbit-od examples/leo_od.yaml --directory out
```

It prints one line when it is done and exits 0. Relative paths in a file are taken against the file's own
directory, so a run works from anywhere. `--version` says the wheel's version.

## When a run fails

A failed run prints its error, leaves an error document `error.json` in the products' directory and exits with a
status that says where it stopped:

| Status | Stopped at |
|---|---|
| 1 | an error outside a run (a file that is not there, a wrong argument) |
| 2 | an input: the description, the model, the fixes, the orbit |
| 3 | the computation: the estimation, the plan, the prediction, the fit |
| 4 | the products |

A description's errors are reported all at once, each at its key and line, with the nearest name where one is
misspelt. An editor that reads JSON Schema checks a file as it is typed: each kind's schema comes from Python
(`lunorbit.od.RunDescription.schema()`, `lunorbit.plan.schema()`, `lunorbit.products.passes_schema()` and their
kin).

## The data

```bash
lunorbit-data list
lunorbit-data fetch data --set earth --set moon
lunorbit-data fetch data --file SW-All.csv
```

`fetch` without a set or a file takes the set `earth`. A file in the directory with its checksum is left; a file
its publisher updates is fetched again when it is older than a week. See [Getting started](getting-started.md).
