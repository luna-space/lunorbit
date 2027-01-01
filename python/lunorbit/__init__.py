# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""lunorbit: flight dynamics (Python bindings; ADR-0036, spec 0042).

The package itself holds the few names every script uses: `Epoch` with `DAY`, `HOUR` and `MINUTE`, `Universe`,
`Trajectory`, `Problem`, `propagate`, `solve`, `quantity` and `Error`. The rest is by area: `lunorbit.time`,
`universe`, `orbits`, `trajectory`, `events`, `problem`, `od`, `plan`, `products`, `transfer`, `three_body`,
`config` and `data` (the public data files a universe names, fetched). `lunorbit.model` is the engine's model under a
universe's dynamics.
"""

import sys as _sys

from ._lunorbit import *  # noqa: F401,F403
from ._lunorbit import Error, __version__  # noqa: F401
from ._lunorbit import model, trajectory, universe  # noqa: F401
from ._lunorbit.trajectory import Trajectory, propagate  # noqa: F401  (spec 0042 section 4.3: at the top level too)
from ._lunorbit.universe import Universe  # noqa: F401  (spec 0042 section 4.2: the universe, at the top level too)

# The native submodules, importable as `lunorbit.universe` and `from lunorbit.universe import ...`: the universe (spec
# 0042 section 4.2), the trajectory with its flight (section 4.3) and the engine's model (section 4.5, part 5). Before
# the package's own modules, which import from them.
_sys.modules[__name__ + ".universe"] = universe
_sys.modules[__name__ + ".trajectory"] = trajectory
_sys.modules[__name__ + ".model"] = model

from . import config  # noqa: E402,F401  (spec 0032 section 8: the tables as data)
from . import data  # noqa: E402,F401  (spec 0042 section 4.7: the public data files, fetched)
from . import events  # noqa: E402,F401  (spec 0042 section 4.3: interval sets, eclipses and contacts)
from . import od  # noqa: E402,F401  (spec 0042 section 4.5: orbit determination from navigation fixes, the run files)
from . import orbits  # noqa: E402,F401  (spec 0042 section 4.4: elements, the documents' orbits, Lambert's problem)
from . import plan  # noqa: E402,F401  (spec 0042 section 4.5: the manoeuvre planner's run)
from . import problem  # noqa: E402,F401  (spec 0042 section 4.5: the problem, the scenario, the solve and its tools)
from . import products  # noqa: E402,F401  (spec 0042 section 4.5: orbit files, passes and pointing, TLEs, the products' runs)
from . import time  # noqa: E402,F401  (spec 0042 section 4.1: epochs' grids)
from . import _lunorbit as _native  # noqa: E402

if hasattr(_native, "_transfer"):  # the builds with the transfer design: every wheel (spec 0042 section 4.5, part 2)
    from . import transfer  # noqa: F401  (the low-thrust design, its law flown, the attitude along it)
del _native
from .problem import Problem, solve  # noqa: E402,F401  (the problem and the solve, at the top level too)
from .time import DAY, HOUR, MINUTE  # noqa: E402,F401
