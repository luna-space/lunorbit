# Oracles

Reference data for lunorbit's tests, computed apart from lunorbit: by other software or from other equations.
Nothing here is linked into lunorbit; the tests read the data files alone.

| Folder | What |
|---|---|
| `independent/` | the generators (`gen_*_reference.py`) and the checks by independent readers (`check_*.py`) |
| `independent/data/` | what the generators wrote: the files the tests read |
| `slr/` | checks against real laser ranges: LAGEOS' orbit and the reflectors on the Moon (below) |
| `cache/` | downloaded kernels and data, not in version control: the build fetches what the tests need, each file with its checksum (`cmake/LunorbitDependencies.cmake`) |

## What the references are made with

- **SciPy** (`solve_ivp`'s DOP853 at tight tolerances): the propagated slice with its state transition matrices and
  epoch partials, DOP853's own runs and its events, a finite burn's arc, the three-body models.
- **SPICE** (CSPICE through SpiceyPy): states from SPK files, the bodies' orientation models, the Moon's frames and
  the places over it, elements and conics, an OPM's elements, eclipses and the Sun's geometry.
- **ERFA** (PyERFA): the time scales, the Earth's orientation, ground stations and, with mpmath, their tracking (the
  light times iterated, the rates by differences).
- **mpmath** (30 digits or more): gravity in spherical harmonics, drag, radiation pressure and the shadows, the
  anomalies, the low-thrust law's rates and their average over a revolution, a ray traced through the air for the
  troposphere's delay and bending, the laser ranges' air, the light's delay by the Earth's field and the stations' tide.
- **ERFA, CSPICE and mpmath together**: the drag and the radiation pressure of a whole model.
- **NRL's NRLMSISE-00 Fortran**, compiled with gfortran: the atmosphere (lunorbit's is a translation of it).
- **The `sgp4` package**: SGP4. **The `oem` package**: an orbit file that lunorbit wrote, read by another reader.
- **jsonschema and ruamel.yaml**: model and run files against their schemas.

Each generator's docstring says what it computes and with what, which test reads its file, how to run it and how
long it takes.

## Against real laser ranges

The references above test the equations. `slr/` tests the whole against measurements of the International Laser Ranging
Service, from the repository's root and with the Python module built:

```
python3 -I oracle/slr/fetch.py
PYTHONPATH=build/gate/python .venv-python/bin/python oracle/slr/lageos_od.py --satellite 1
PYTHONPATH=build/gate/python .venv-python/bin/python oracle/slr/llr.py
```

`fetch.py` downloads the data (4 MB) into `cache/slr/`, each file by its checksum. `lageos_od.py` determines the orbit
of a LAGEOS satellite over three days and sets it against the combined orbit of the ILRS; its results are in
`slr/results_lageos_2026-03.json`. `llr.py` computes the ranges to the five reflectors on the Moon, and fails where
more than 5 cm are left. Each takes seconds; neither is part of the tests, which use no measurements. What they give is
on [the methods' page](../docs/methods/orbit-determination.md#against-real-laser-ranges).

## The environment

The generators run in a Python environment of their own, `.venv-oracle` in the source directory. With
[uv](https://docs.astral.sh/uv/):

```
uv venv .venv-oracle --python 3.12
uv pip install --python .venv-oracle/bin/python numpy==2.5.4 scipy==1.18.1 spiceypy pyerfa==2.0.1.5 \
    calcephpy jsonschema==4.26.0 ruamel.yaml==0.19.1 oem astropy sgp4 mpmath==1.4.1
```

The gate's schema check (`tools/check.sh`) uses the same environment where it is there. Three generators set
lunorbit beside another integrator or reader and need lunorbit's Python module too (`gen_oem_sample.py`,
`gen_three_body_reference.py`, `gen_thrust_reference.py`: [python/BUILDING.md](../python/BUILDING.md)).

## Regenerate

```
.venv-oracle/bin/python oracle/independent/gen_time_reference.py
```

and likewise for the others. A generator writes its file in `independent/data/` again; `git diff` then shows
whether the reference moved. The kernels and tables the generators read are those the build put in `cache/`; NRL's
Fortran is fetched by hand into `cache/nrlmsise00/` (`tools/gen_nrlmsise00.py` names the file and checks its
SHA-256).
