# Problems on a trajectory

This page says how a trajectory with free values, and a problem stated on it, become a nonlinear programme, and how
that programme is solved. It is the method behind `lunorbit.problem`: the documents `kind: problem` and
`kind: scenario`, and the functions `solve`, `scan`, `follow` and `finite_burns`. How to use them is [the guide's
page](../guide/problems.md); every key is in [the problem's reference](../reference/problem.md), every function in
[the API](../api/problem.md).

Internal units throughout: km, km/s, s, kg, rad, kN.

## The nonlinear programme

Let $x$ be the trajectory's free values. Each one has a start, bounds and a scale. The programme is

$$
\min_x\ f(x) \quad\text{subject to}\quad
g_i(x) = t_i, \qquad l_j \le g_j(x) \le u_j, \qquad x_{\min} \le x \le x_{\max} .
$$

- $f$ is a function at a point of the flight, to be made least or most, or nothing. Without an objective $f = 0$,
  and the answer is a feasible trajectory.
- The rows $g$ are the problem's constraints and the meetings of the trajectory's arcs (below).
- Each row has a tolerance $\tau_i$ in its own physical unit. It says when the row is met: $|g_i - t_i| \le \tau_i$.

A ranged row has a slack $s_j$ of its own, with $g_j(x) - s_j = 0$ and $l_j \le s_j \le u_j$. The slack starts at
the row's value, clamped to the range. Its scale is the largest change that one scale of any free value makes in the
row at the start.

**Free values.** Any value written free in the trajectory is an unknown: an element of a state, an epoch, an arc's
duration, a mass, an impulse's size or direction, a thrust fraction. So are the thrust and the specific impulse of a
thruster that an arc uses, where the universe leaves them free. An epoch is counted in seconds from its value as
written. A value's path in the document is its name (`timeline.kick.delta_v`).

**Costates.** An arc may take the law of an averaged design ([low-thrust transfers](low-thrust.md)). Only the
direction of each node's five costates matters, so a free node moves on a sphere and is four unknowns: its
stereographic coordinates about the direction as written.

**Scales.** The solver works in $\hat x = x / s$, with $s$ the scale written beside the value. A value without one
has the scale 1 in its internal unit. The scale is the step worth taking, not the size of the value: 1 m/s for a
burn, 1 km for a semi-major axis.

## Multiple shooting

A trajectory is a timeline of control points, arcs and impulses. A control point holds a state, a mass and an epoch.
Each chain of arcs is flown from a control point, and the chains are independent of each other:

- Arcs after a control point are flown forward from it, and arcs before the first one backward.
- Between two control points with a `match` between them, the arcs before the match are flown forward from the
  earlier point and those after it backward from the later point. They meet at the match.
- Between two control points without a match, the arcs are flown forward from the earlier one and meet the later
  one. With several control points this is classical multiple shooting.

Where two sides meet, the programme gains rows: the later side less the earlier side. Their names are the meeting's
name and the component (`meet.x`). A problem chooses the form in `matching`, or for one meeting in `matches`:

| `elements` | Rows | Tolerance |
|---|---|---|
| `cartesian` | $x, y, z$ and $v_x, v_y, v_z$ | `position`, `velocity` |
| `equinoctial` | $(p_b - p_a) / \max(p_a, p_b)$, then $f, g, h, k$ and $L$, the last across its wrap | `tolerance` |
| both | the mass and the epoch | `mass` (1 g), `epoch` (1 ms) |

Where the two sides are flown about different centres, the earlier side is first taken about the later side's
centre, along the ephemerides.

The meetings' rows are met within their tolerances at the answer, not at every iteration.

An impulse changes the velocity by $\Delta v\, d(r, v^-)$, with $d$ the unit direction of its law, and the mass by
the rocket equation,

$$
m^+ = m^- \exp\!\left( -\frac{\Delta v}{g_0 I_{sp}} \right), \qquad g_0 = 9.80665\ \mathrm{m/s^2} .
$$

Flown backward, $v^-$ is found from $v^- + \Delta v\, d(r, v^-) = v^+$ by Newton's method.

## Constraints

**At a point.** `FUNCTION RELATION PLACE` holds a function of the flight at an arc's start, an arc's end or a
control point. An angle is compared across its wrap. The functions and their units are [in the
guide](../guide/scenarios.md). The tolerances left out are:

| Function | Tolerance |
|---|---|
| lengths | 1 m |
| speeds | 1 mm/s |
| eccentricity | 1e-6 |
| angles | 1e-6 rad |
| mass | 1 g |
| epoch | 1 ms |
| $C_3$ | 1e-6 km²/s² |
| Jacobi constant, and the shares of light and shadow | 1e-9 |

**From one point to another.** `@ POINT since POINT` holds the difference of the function between the two points.
For `epoch` that is a duration.

**Mean elements.** With `mean`, the elements are a time average of the osculating equinoctial elements. The state is
flown without thrust in the point's own dynamics, a revolution either side, and averaged with a triangular weight
that is largest at the point. The flight has a fixed step of 1/256 of the osculating period. The partials of this
average are central differences.

**At an event.** An arc may end at an apsis, at a node, or where a function reaches a value. A constraint at the
event is a constraint at that arc's `end`. The event's time moves with the unknowns. For an event function
$\sigma(t, x) = 0$,

$$
\delta t_e = -\,\frac{\partial\sigma/\partial x \cdot \delta x}{\dot\sigma},
$$

with $\dot\sigma$ the total rate along the flight, and the partials of everything after the event carry it.

**Over an arc.** `over ARC` holds a function of the orbit along the whole arc. It becomes rows at a finite number of
places:

1. The arc is given $n = \max(2, \lceil N_p\, N_{rev} \rceil + 1)$ places, at the shares $k/(n-1)$ of its time.
   $N_p$ is `places`, 8 a revolution by default. $N_{rev}$ is the arc's time over the Keplerian period at its start.
   It is counted once, on the trajectory as written. The period is about the dynamics' centre or the function's own
   body, whichever gives more revolutions.
2. The programme is solved with a row at each place (`constraints.NAME[k]`). The places move with the arc's ends.
3. The answer is flown again and each interval between two places is sampled at its sixteenths. The worst sample is
   refined by a golden-section search.
4. Where the function leaves its range there by more than its tolerance, a place is added, and the programme is
   solved again from the answer. This repeats for at most `place_rounds` rounds, 2 by default.

`Solution.excursion` is the largest excess left between the places. The mass and the epoch are monotonic along an
arc, so they are refused here: state them at its ends.

## Exact first derivatives

The rows' values come from one flight of every chain, their Jacobian from a flight with partials. The first pass
integrates the state with the Runge-Kutta method DOP853, its two tolerances 1e-12 unless given (`rtol`, `atol`). The
second pass takes the partials over the same steps by automatic differentiation, so the partials are those of the
flight itself and not of a neighbouring one. They go through events, engine switches, impulses and the chain of arcs
([partials](partials.md)).

Each function at a point is then evaluated in dual numbers of the state, the mass and the epoch there, and chained
with the point's own partials. Only the mean elements use differences. The values are the same bits with or without
partials, and for any number of threads.

The tests compare every column of the Jacobian with central differences of the flights: within 1e-6 of the column's
largest partial, beyond the differences' own noise.

## The solver

The programme is sparse: an arc's rows depend on its own unknowns and on those of the chain before it. It is solved
by [LUNOPT](https://github.com/luna-space/lunopt), a sparse sequential quadratic programming (SQP) method whose
[documentation](https://lunopt.readthedocs.io) has the algorithm in full. In short, each iteration solves

$$
\min_p\ \nabla\hat f^{T} p + \tfrac12\, p^T (W + \delta I)\, p
\quad\text{subject to}\quad \hat J p = -\hat c, \quad \hat x_{\min} \le \hat x + p \le \hat x_{\max} ,
$$

and a filter line search (Wächter and Biegler) chooses the length of the step. Where no step is acceptable, a
restoration phase lowers the constraints' violation alone.

**The Hessian** $W$ is a quasi-Newton approximation, built from first derivatives; no second derivatives of the
flights are taken. `solver.update` chooses it: `limited_bfgs` (the default, with `memory` = 6 pairs), `damped_bfgs`
(dense) or `symmetric_rank_one`.

**Scaling.** Three scalings are kept apart:

- The unknowns are divided by their scales.
- Each row is divided by its largest partial to a scaled unknown at the start. This is the solver's own and does not
  change during the solve.
- The objective is divided by its own `scale`, or by `solver.objective_scale`, or else by its size at the start.

The tolerances $\tau_i$ are not scales. They decide when a row is met and do not weight it.

**Convergence.** The solve has converged where every row is within its tolerance and the scaled stationarity is
small against the objective's gradient,

$$
\left\| \nabla\hat f + \hat J^T \lambda - \nu \right\|_\infty \le \epsilon\, \left\| \nabla\hat f \right\|_\infty ,
\qquad \epsilon = \texttt{optimality} = 10^{-6},
$$

with $\lambda$ the rows' multipliers and $\nu$ the bounds'. It also ends where a feasible point's step is shorter
than `step_tolerance` (1e-9 scales).

**Feasibility first.** With `feasible_first`, the rows are solved without the objective, and the objective from that
answer. This helps where the first guess is far from meeting the rows.

**An end in a coast.** Where an arc's free end lies while its engine is off, a target of elements does not move with
it: the partial is zero. `arrival_margin` moves such an end, before the first iteration, into the next stretch of
thrust, by that share of the stretch.

## Why a solve stopped

`Solution.stop` is one of:

| Stop | Meaning |
|---|---|
| `converged` | Every row met, and optimal to `optimality` |
| `feasible` | Every row met, optimality not reached: the best such point found |
| `infeasible` | The violation cannot be lowered any further from here |
| `stalled` | No acceptable step |
| `iterations` | `max_iterations` (200) reached |
| `time` | `max_seconds` reached |

`Solution.met` says whether every row is within its tolerance, whatever the stop. Check both: an answer with `met`
and not `converged` is a valid trajectory that may not be the best one.

**What "infeasible" means.** The solver is local. Its restoration phase reached a point from which it lowers the
violation no further, with some row still not met. That is no proof that the problem has no solution: another start
may have one. The usual causes are a bound that holds an unknown, a target out of reach of the free values, or two
rows that ask the same thing of one unknown.

**Diagnosis.** The answer holds what is needed to tell these apart:

- `rows` has each row's value, its range, its tolerance and its `violation`, in tolerances: 1 or less is met.
- `variables` has the answer's values with their bounds. A value on its bound is the first thing to look for.
- `jacobian` has the rows' partials by the variables in internal units. A row of zeros depends on no free value. A
  column of zeros is a value that moves nothing. Proportional rows are dependent.
- `history` has the objective, the violation and the stationarity at every iteration.

## Scans and following an answer

`scan` solves one problem at each of a list of values, such as departure dates. The guess is a function of the value
that returns one draft or several. Each point is solved on its own, on its own thread, and the best of its drafts is
kept. A point is `solved`, `refused` (the guess says there is none) or `failed` (not converged, or not met).

With `carry`, each point is solved again from the answer of a neighbour that did better, until no point improves.
Free epochs are shifted by the difference between the two values. This takes points out of poor local minima where
the family of solutions is continuous. `Scan.windows` interpolates linearly between the last point within a limit
and the first one beyond it.

`follow` starts from one answer, holds one of its values at steps either side, and solves each point from the one
before. It stops where the objective is worse than `at_most`, where a solve fails, or after `count` steps. It is a
continuation in that value, so it cannot pass a fold in it. In code, a `LinearRow` (a linear combination of the free
values, held) allows a continuation in arc length, which can.

## Finite burns from impulses

`finite_burns` makes each impulse that names a thruster an arc of thrust, as the first guess of the same problem.
With $c = g_0 I_{sp}$ and $\dot m = F / c$, the rocket equation gives the duration

$$
\Delta t = \frac{m^-}{\dot m} \left( 1 - e^{-\Delta v / c} \right) .
$$

A burn of that length falls short of the impulse's orbit, because it also loses against gravity. So each burn is
flown, and:

1. its duration is extended until the orbit it reaches has the impulse's $C_3$;
2. its place about the impulse is moved by the secant method until the eccentricity vector it reaches points as the
   impulse's did, to 1e-6 rad. Where the orbit reached is nearly circular ($e < 0.01$) the burn is centred on the
   impulse.

Where the energy does not measure the burn, as in a pure plane change, the burn has the rocket equation's duration
and is centred. The coasts either side are shortened, and the burns' masses follow each other along the chain. The
durations are left free. A solve then closes the targets exactly.

`delta_v` counts impulses alone, so a problem that uses it is refused: maximise the final mass instead.

## Accuracy

Against the closed form of the Hohmann transfer, from flights with tolerances of 1e-12:

| Quantity | Within |
|---|---|
| each of the two burns | 1e-7 km/s |
| the transfer's duration | 0.01 s |
| the final mass | 1 mg |

The same transfer, flown from both ends to a match, has the same burns within 1e-7 km/s and closes its meeting
within 2 mm and 2e-6 m/s (`position` 1 mm, `velocity` 1e-6 m/s).

An answer is as good as its dynamics and its tolerances. The rows are met to the tolerances given and no better, so
tighten them where a later step needs more.

## Limits

- The solver finds a local optimum near its start. It does not search for the best of several.
- The partials describe small changes. Where an event appears or disappears as a value moves, they do not describe
  the change.
- A constraint over an arc holds at its places, and between them to the excess reported. A narrow excursion between
  two samples can be missed: raise `places`.
- The number of places is fixed by the trajectory as written. An arc that becomes much longer in the solve has fewer
  places a revolution.
- Mean elements need a bound orbit about the centre of the point's dynamics, and are refused over an arc.
- The equinoctial matching is singular at an inclination of 180 degrees, and needs the centre's gm.
- A free value without a scale has the scale 1 in its internal unit: 1 km/s for a burn, 1 s for an epoch. Write the
  scale where that is not a step worth taking.

## References

- R. H. Byrd, J. Nocedal and R. B. Schnabel, "Representations of quasi-Newton matrices and their use in limited
  memory methods", *Mathematical Programming* 63, 1994.
- E. Hairer, S. P. Nørsett and G. Wanner, *Solving Ordinary Differential Equations I: Nonstiff Problems*, second
  edition, Springer, 1993.
- J. Nocedal and S. J. Wright, *Numerical Optimization*, second edition, Springer, 2006.
- A. Wächter and L. T. Biegler, "Line search filter methods for nonlinear programming: motivation and global
  convergence", *SIAM Journal on Optimization* 16, 2005.
- A. Wächter and L. T. Biegler, "On the implementation of an interior-point filter line-search algorithm for
  large-scale nonlinear programming", *Mathematical Programming* 106, 2006.
