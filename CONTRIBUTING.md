# Contributing to lunorbit

Thank you for your interest. Bug reports, flights and solves that lunorbit gets wrong or slow, questions and ideas are
all welcome, as issues.

## Issues

- Report a bug: the documents or the short script that show it (the universe, the trajectory, the problem), lunorbit's
  version (`python -c "import lunorbit; print(lunorbit.__version__)"`), what happened and what you expected. A case
  that fails is often worth as much as a patch.
- lunorbit is a flight dynamics library: propagation with its partials, orbit determination, trajectory problems and
  their products, in C++ with a Python interface. Ideas are weighed by what they would do for that work; the
  optimisers are [LUNOPT](https://github.com/luna-space/lunopt)'s and the dual numbers
  [lunad](https://github.com/luna-space/lunad)'s: an issue about them belongs there.
- Security issues never go into a public issue: see [SECURITY.md](SECURITY.md).

## Pull requests

For now lunorbit takes no pull requests from outside Luna Space, and they are closed unmerged. If you would like to
contribute code, say so in an issue or write to info@lunaspace.eu first. A contribution then needs Luna Space's
contributor licence agreement, accepted once: the [Individual Contributor Licence Agreement](cla/individual.md) on your
own behalf, or the [Entity Contributor Licence Agreement](cla/entity.md) from your organisation if you contribute as
part of your work for it. You keep the copyright in your contributions; the agreement gives Luna Space a licence to use
them, including on terms other than the Mozilla Public License 2.0, and in return every public release that contains
them stays available under the MPL-2.0 or another open-source licence.

## Building and testing

lunorbit is C++26, with a C++23 subset for the code that also runs on a GPU, and a Python module (nanobind). The
compilers are GCC 16.2 (`g++-16` on the path, or a build of it in `LUNORBIT_GCC_ROOT`) and Clang 22 (clang-format,
clang-tidy); CMake 3.30 or later and Ninja. The Python tests use Python 3.12 in `.venv-python`, with nanobind 3.1.0
and numpy installed. The build downloads Eigen, rapidyaml, Catch2 and the public data files its tests read, each
checked by its SHA-256.

```bash
tools/check.sh             # the quick gate: one build with assertions, the unit tests, clang-format,
                           # clang-tidy, the layering, the guide's quoted code, the licence notices
tools/check.sh full        # every preset (the sanitizers, the device's and the cross build too)
cmake --preset gate && cmake --build --preset gate && ctest --preset gate
```

## Writing a change

- **Tests.** Every change comes with its tests: C++ beside its component in `src/<component>/tests` (Catch2), Python
  in `python/tests` (unittest). Numerical code is tested against an oracle: an analytical solution, finite
  differences, or reference data made by an independent tool (`oracle/`). The tests are compiled without
  floating-point contraction, so their figures are the same on every machine.
- **Style.** `.clang-format` and `.clang-tidy` decide (`docs/coding-style.md`): Allman braces, spaces inside brackets,
  types in `CamelCase`, functions and variables in `snake_case`. Errors are returned as `std::expected`, not
  thrown; the model code that also runs on a device allocates nothing and has no virtual functions.
- **The Python interface.** A public name added, removed or renamed gets its line in `python/public_api.yaml`
  (`python3 tools/api_inventory.py`) and its name on its module's page in `docs/api/`, and the type stubs are
  regenerated (`tools/gen_stubs.sh`).
- **The guide.** Its code blocks are regions of the programs in `examples/`, which the tests build and run
  (`tools/check_docs.py`): update the page when what it shows changes. A change to a model or a method changes its page
  in `docs/methods/` too.
- **The documentation site** is built by Sphinx from `docs/`, with the packages of `docs/requirements.txt` in
  `.venv-docs`: `.venv-docs/bin/sphinx-build -W -b html docs build/site`. The gate builds it where that folder exists.
- **Licence notice.** Each new source file starts with the MPL-2.0 notice of the existing files
  (`tools/check_notices.py --fix` writes it); the gate checks it.
- **Dependencies and other people's code.** A new dependency, or code or data taken from another project, is
  discussed in an issue first: it must be under a licence compatible with the MPL-2.0, it is identified as
  third-party work when you submit it (section 5 of the agreement), and it goes into
  [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
- **Text.** British spelling in anything a user reads ("optimiser", "licence"); LF line endings; YAML in block style.
- **Pull requests.** One change each, with a description of what changed and why, and for a change to a model or an
  algorithm, its effect on the figures its tests hold.

## Conduct

Everyone taking part follows the [code of conduct](CODE_OF_CONDUCT.md). Report a breach to info@lunaspace.eu.
