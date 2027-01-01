# Building the Python bindings and the wheels

For those who build lunorbit. What the package is and how it is used is [README.md](README.md) and the
[guide](../docs/guide/README.md).

The extension module `_lunorbit` (nanobind 3.1, BSD-3) and the package `lunorbit`
(ADR-0004). Model descriptions are generated from the same field tables as
the model files and the JSON Schema (spec 0007, "Files and API parity"), so a
model written in Python, read from YAML or given as a dictionary is the same
description:

```python
import lunorbit

d = lunorbit.model.ModelDescription.read(open("examples/earth_orbit.yaml").read())   # or lunorbit.model.ModelDescription(...)
d.parameters = [lunorbit.universe.Parameter(name="moon_scale")]
d.dynamics.forces[2] = lunorbit.universe.ThirdBody(body="Moon", scale="moon_scale", indirect_oblateness=True)
model = d.build(directory="oracle/cache")

t0 = lunorbit.Epoch("2026-01-01T00:00:00 TDB")
t1 = t0 + 86400.0
traj = lunorbit.model.propagate(model, t0, x0, t1)               # x0: numpy array (km, km/s)
at = lunorbit.model.propagate_derivatives(model, t0, x0, t1).at(t1)
at.phi, at.psi                                         # STM, d x / d moon_scale
```

- Values are in internal units (km, s, kg, rad); `to_dict()` / `from_dict()`
  use the file form, with units.
- Lists of bodies, parameters and forces are the description's own lists:
  `d.bodies.append(...)` and `d.bodies[0].gm = ...` change `d`. An optional
  span is a copy: assign a new `lunorbit.universe.Span(...)` to change it.
- Errors raise `lunorbit.Error` with the message of the C++ error.

## Build

The bindings need a Python with development headers and nanobind. The
`gcc` and `clang` presets and those built on them use `.venv-python` in the
source directory, a venv or a link to one (not the sanitizer presets: an
instrumented module needs an instrumented interpreter):

```
uv venv .venv-python --python 3.12
uv pip install --python .venv-python/bin/python nanobind==3.1.0 numpy matplotlib ipykernel
```

matplotlib draws the examples' pictures and ipykernel runs their `# %%` cells in VS Code; the bindings need neither.
Without the venv, configuring warns and skips the bindings (`LUNORBIT_PYTHON`). The
module lands in `build/<preset>/python/lunorbit/`; ctest runs `python/tests`
(`PYTHONPATH=build/<preset>/python`). With GCC 16.2, libstdc++ is linked into
the module, because Python may already have loaded the older system library.

## Wheel

The package as a wheel (`pyproject.toml`, scikit-build-core; ADR-0004,
ADR-0029), for a container's image and for anyone who wants `pip
install`:

```
tools/build_wheel.sh      # dist/lunorbit-<version>+cpu-cp312-abi3-linux_x86_64.whl
```

This is the build without CUDA, its version marked `+cpu`: the wheel released as `lunorbit` under the plain
version is the one with CUDA 13 (below), which runs on the host where it finds no device.

The script builds with the GCC 16 toolchain (`CMAKE_ARGS` carries the
toolchain file to scikit-build-core), the tests off and CALCEPH off, into
`build/wheel/`; then it installs the wheel into a fresh venv, imports it
(`lunorbit.__version__` is the CMake project's version), runs `python/tests`
and the orbit-determination example against the installed package, and
runs the guide's run file through the wheel's console script, `lunorbit-od
RUN.yaml [--directory DIR]` (`lunorbit/cli.py`, spec 0018).
The module is built with Python 3.12 against Python's stable ABI (nanobind's
`STABLE_ABI`, `wheel.py-api = "cp312"`), so the one wheel, `cp312-abi3`,
serves CPython 3.12 and every later one; the script checks it in each
interpreter of `LUNORBIT_WHEEL_PYTHONS` (uv's: 3.12, 3.13 and 3.14 by
default). A binding uses the CPython calls of the limited API alone.
The tests run side by side, a process per test file
(`tools/wheel_tests.py`, `LUNORBIT_WHEEL_TEST_JOBS` at once, 12): all of
them in the first interpreter, the unit tests alone in the others, which
load the same module and the same engine in it. The script ends with each
part's time.

The wheel is tagged `linux_x86_64`, not manylinux: libstdc++ is linked in,
but the module is linked against the build machine's glibc (Ubuntu 26.04),
so it runs there and on a newer glibc, such as a worker image based on the
same Ubuntu (ADR-0004, open questions).

The wheel with CUDA (spec 0029, the roadmap's G5: `device="gpu"` on
`collocated_transfer` and `attitude_transfer`, for a machine with a GPU):

```
LUNORBIT_WHEEL_CUDA=13 tools/build_wheel.sh   # dist/lunorbit-<version>-cp312-abi3-linux_x86_64.whl (1 says 13)
```

`pyproject.toml`'s override builds it with `LUNORBIT_ENABLE_CUDA` into
`build/wheel-cuda/`, the device's code for every architecture CUDA 13 builds
(sm_75 to sm_120, and sm_120's PTX for later ones) and the CUDA runtime linked
in (`cudart_static`): the machine needs an NVIDIA driver for CUDA 13 and a
device of compute capability 7.5 or later, nothing of the toolkit. Its version
is the plain one (the kinds' marks are `pyproject.toml`'s: none, `+cpu`,
`+cuda12`); each kind replaces its own in `dist/`.
`lunorbit.cuda` is true in it, and `lunorbit.cuda_devices()` lists the devices it
finds (each its name, compute capability, multiprocessors, memory; empty
without a driver or a device, and in the build without CUDA). The script checks that
the module needs no `libcudart` and, on a machine with a device, the Python
tests solve a transfer on it to the host's answer.

The wheels for other Linux machines (Oracle Linux 10, whose glibc is 2.39; RHEL 9; a V100 and an H100 on a driver of
CUDA 12.6):

```
LUNORBIT_WHEEL_MANYLINUX=1 tools/build_wheel.sh                      # lunorbit-<version>+cpu-cp312-abi3-manylinux_2_34_x86_64.whl
LUNORBIT_WHEEL_MANYLINUX=1 LUNORBIT_WHEEL_CUDA=13 tools/build_wheel.sh   # lunorbit-<version>-cp312-abi3-manylinux_2_34_x86_64.whl
LUNORBIT_WHEEL_MANYLINUX=1 LUNORBIT_WHEEL_CUDA=12 tools/build_wheel.sh   # lunorbit-<version>+cuda12-...-manylinux_2_34_x86_64.whl
```

build them in the image `tools/manylinux/Dockerfile` makes (AlmaLinux 9's glibc 2.34, GCC 16.2 built in it from the
same release as the workstation's, CUDA 13.5 and 12.9 for RHEL 9; local, never pushed) and have auditwheel tag them:
glibc 2.34 and later, RHEL, Oracle Linux and Rocky 9 and 10, Ubuntu 22.04 and later, Debian 12 and later. GCC's
unwinder is the system's `libgcc_s` there (`LUNORBIT_SHARED_LIBGCC`): GCC 16's, linked in, calls `_dl_find_object`, which
AlmaLinux 9 carries backported under GLIBC_2.35, and pip reads RHEL 9's glibc as 2.34. The wheel with CUDA 12 is for
what CUDA 13 leaves out: Volta (compute capability 7.0, which CUDA 13 no longer builds) and drivers older than CUDA
13's 580 (a CUDA 12.9 build runs on any driver of CUDA 12, 525 and later). `pyproject.toml`'s override for it builds
sm_70 to sm_90 and sm_90's PTX for later devices, and the device's code as C++20 (`LUNORBIT_CUDA_STANDARD`), nvcc
12.9's last, with the image's GCC 14 as nvcc's host compiler (12.9 stops at GCC 14; the rest is GCC 16's). The
released wheel, `lunorbit` on PyPI, is the one with CUDA 13 built this way; the other two kinds are built for the
machines the released one does not fit.

The image's container has a memory cap of its own (`LUNORBIT_WHEEL_MEMORY`, 64 GB): over it the build fails, not the
machine. nvcc compiles a file once for each of the wheel's six or seven device architectures, 2 to 7 GB each, so they
go two at a time (`LUNORBIT_NVCC_THREADS`) and eight files side by side (`CMAKE_BUILD_PARALLEL_LEVEL`). Build the
wheels on their own, not beside a gate.

The container compiles through ccache (the image's, from EPEL), its directory kept on the host between the builds and
shared by the three kinds: `LUNORBIT_WHEEL_CCACHE`, by default `lunorbit-wheel-ccache` in the user's cache directory,
of `LUNORBIT_WHEEL_CCACHE_SIZE` at most (20 GB; the three kinds of one version take 0.2). The sources are at the same
path in every container, and so are the build's requirements, which `tools/manylinux/build.sh` installs into an
environment at a fixed path in the place of pip's isolated one (its directory has a new name each time, and nanobind's
headers and sources with it: the binding's 28 units would never come from the cache). A unit that did not change is
then not compiled again, whichever kind compiled it: the host's units are the same in the three kinds (all but
three), the device's are each CUDA's own. Measured on 0.86.0, whose wheel with CUDA 13 is 194 units and the one
without 127: from an empty cache the CUDA 13 build takes 23 minutes, the other two kinds after it 3 and 15, and with
nothing changed the three take 28, 18 and 34 seconds, so that a wheel with its checks is four and a half minutes, most
of it the longest regression class. For a build from nothing, point `LUNORBIT_WHEEL_CCACHE` at an empty directory.
