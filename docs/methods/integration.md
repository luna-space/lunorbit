# Integration and events

How the equations of motion are integrated, what the tolerances mean, and how events, eclipses and intervals are found.
The flights of [`lunorbit.trajectory`](../api/trajectory.md) use DOP853, and [Flights](../guide/flights.md) shows them
at work. The functions of [`lunorbit.model`](../api/model.md) and the [orbit determination](../guide/od.md) offer a
fixed-step multistep method as well. [`lunorbit.events`](../api/events.md) has the eclipses and the station contacts.

## How time is carried

An epoch is a whole number of attoseconds since 2000-01-01T00:00:00 of its time scale. The integration runs in TDB.

A step is a whole multiple of $2^{-18}$ s (3.8 µs), which is a whole number of attoseconds too. So the epochs of the
steps, $t_{n+1} = t_n + \Delta_n$, are exact: no rounding accumulates in the time, however long the arc. Only the last
step of an arc is not such a multiple. It ends exactly at the epoch asked for.

Within a step the forces are evaluated at the exact epoch $t_n$ and a small offset $c_i h$ in double precision. The
resolution of the time therefore does not depend on the date: for forces that do not depend on the time, the same arc
started in 2000, 2026 and 2100 gives the same bits.

## DOP853

DOP853 is the explicit Runge-Kutta method of order 8 by Dormand and Prince, with the embedded estimates and the step
control of Hairer, Nørsett and Wanner:

$$
\mathbf{x}_{n+1} = \mathbf{x}_n + h \sum_{i=1}^{12} b_i \mathbf{k}_i, \qquad
\mathbf{k}_i = \mathbf{f}\left( t_n + c_i h, \mathbf{x}_n + h \sum_{j<i} a_{ij} \mathbf{k}_j \right).
$$

The state $\mathbf{x}$ is the position in km and the velocity in km/s. A step takes twelve evaluations of the forces:
eleven stages, and the rates at its end, which are the first stage of the next.

### Error control

Two embedded formulas, of order 5 and 3, estimate the error of a step. With $e^{(5)}_c$ and $e^{(3)}_c$ their
differences per unit of step for component $c$, each component is scaled by

$$
s_c = \mathrm{atol} + \mathrm{rtol} \max(\lvert x_{n,c} \rvert, \lvert x_{n+1,c} \rvert),
$$

and with $E_5^2 = \sum_c (e^{(5)}_c / s_c)^2$, $E_3^2 = \sum_c (e^{(3)}_c / s_c)^2$ and $N = 6$ components the error
measure is

$$
\varepsilon = \lvert h \rvert \frac{E_5^2}{\sqrt{N (E_5^2 + 0.01 E_3^2)}}.
$$

A step is accepted where $\varepsilon \le 1$. The next step, or the repeated one, is

$$
h' = h \min\left( 6, \max\left( 0.333, 0.9 \varepsilon^{-1/8} \right) \right),
$$

and the first step accepted after a rejection is not followed by a longer one. The first step of an arc is chosen from
the size of the state and its derivatives, as Hairer, Nørsett and Wanner propose. The last is stretched by up to 1 %
where that reaches the end.

### What the tolerances mean

`rtol` and `atol` are both 1e-12 by default.

- They bound the estimated error of **one step**, not the error at the end of the flight. Step errors accumulate, and in
  an orbit an error of the energy grows along the track.
- `atol` is one number for all six components: km for the position, km/s for the velocity. At 7000 km the relative part
  for the position is 7e-9 km, so `atol` matters only where a component is near zero.
- The estimate can miss what is shorter than a step. In a low orbit a gravity field of degree 70 has periods of about
  82 s, as long as a step of DOP853 at 1e-11. There the error at the end can be much larger than the tolerance suggests.

Judge the accuracy by flying the arc again with a tighter tolerance. [Accuracy](#accuracy) has examples.

The control uses the values alone. Derivatives carried along never change a step, so a flight with
[partials](partials.md) takes the steps of the flight without.

### Dense output

Each stored step has a polynomial of order 7, which three more evaluations give. `flight.state( epoch )`, `value`,
`crossings` and `intervals` read it. The error of the polynomial within a step falls with the eighth power of the step.
A flight with `dense=False` stores no steps and answers at its ends alone.

## Shadow contacts

Radiation pressure falls to zero across the penumbra, which a low orbit crosses in about 7 s. A step of 200 s sees
almost a jump. The error estimate does not notice it: without special care an orbit at 400 km is 1.5 m off after a day,
whatever the tolerance between 1e-10 and 1e-12 (for an area of 0.01 m² per kg).

So every integration with a [shadow](forces.md#the-shadow) ends its steps at the contacts. For each occulter these are
the zeros of

$$
g_{out} = c - (a + b), \qquad g_{in} = c - \lvert b - a \rvert,
$$

with $a$, $b$ and $c$ the apparent radii of the Sun and the occulter and their separation. The accepted step across a
zero is discarded and taken again to end at the contact. The next one starts there. The force is continuous at a
contact, so nothing else changes. This happens by itself wherever the radiation pressure has `occulters`.

## The engine's switches

Thrust jumps where the engine goes on or off. An arc is therefore flown in pieces, and the engine is on throughout a
piece or off throughout it. The pieces end

- at the edges of the thrust arcs, for a `fraction` below 1;
- where the light crosses `light_threshold`, with `eclipses: coast`;
- at the nodes of a `costates` law, where its slope changes.

The first two are found as events, as the next section describes. No step straddles a switch, so the method keeps its
order on both sides of it.

## Where an arc ends

`until` in `propagate`, and an arc's `end` in a trajectory, can be an event $g(t, \mathbf{x}) = 0$:

| Event | $g$ | Direction |
|---|---|---|
| `perigee`, `apogee` | $\mathbf{r} \cdot \mathbf{v}$ about the centre of the dynamics | rising, falling |
| `ascending_node(AXES)`, `descending_node(AXES)` | $\mathbf{r} \cdot \hat{\mathbf{p}}$, with $\hat{\mathbf{p}}$ the pole of the axes | rising, falling |
| `FUNCTION = VALUE` | The function less the value | `rising`, `falling` or either |

Rising and falling refer to increasing time, also in an arc flown backward.

1. After every accepted step the sign of $g$ at its two ends is compared.
2. Where it has changed in the right direction, Brent's method finds the root on the step's dense output, to
   `event_tolerance` (1e-9 s by default).
3. The step is discarded and the integration taken again from its start to the root. The state at the end is a result of
   the integration, not of the interpolation.

A root at the start of the arc does not count: nothing is looked for within ten times `event_tolerance` of it. An
angle's jump of a full turn is not a crossing. With `occurrence` the arc goes on through the first roots to the one
asked for. Each is searched for 100 days (`event_search`), after which the flight fails.

**What can be missed.** Two roots within one step leave the sign as it was. A function that touches its value without
crossing it has no sign change either. Steps in low orbits are minutes long, and in high orbits hours.

## Crossings and intervals

`flight.crossings( "Earth.penumbra = 0 rad" )` and `flight.intervals( "kiruna.elevation >= 10 deg" )` look at a flight
after it was flown. They change nothing in it.

The function is sampled at the integrator's steps and at most `step` apart (300 s by default). Each change of sign is
refined by Brent's method on the dense output to `tolerance` (1 ms by default). What begins and ends between two
neighbouring samples is missed, so `step` must be shorter than the shortest event looked for. An angle's jump across its
wrap is not a crossing.

A condition holds from a rising crossing of its bound, or from the start of the flight if it holds there, to the next
falling one or to the end:

- With two bounds, `in (MIN, MAX)`, each bound is located on its own. A function that passes through the whole range
  between two samples is found.
- An angle with one bound holds over the half turn on the bound's side: `>= 0 deg` from 0° to 180°. Two samples must be
  less than half a turn apart.
- Arcs that meet within 0.1 s are one run, and an interval goes on across their boundary.

**Interval sets.** The result is an `Intervals`: a set of closed intervals with exact epochs as their ends. The
operations work on those epochs without rounding: `a | b` is the union, `a & b` the intersection, `a - b` what is in `a`
and not in `b`. Intervals that touch are joined. Single epochs that a difference or an intersection leaves are dropped.
`flight.span` is the set of the times covered, so `flight.span - s` is the complement.

**Eclipses.** `events.eclipses` finds the zeros of `BODY.penumbra` and `BODY.umbra` as crossings of the flight. The
deepest light is the least of 64 samples between the contacts, refined by 64 more about the least.

**Contacts.** `events.contacts` takes the intervals in which a spacecraft stands above a station's mask with no body in
the way. The geometry is instantaneous: no light time, no refraction.

## Störmer-Cowell at a fixed step

For $\ddot{\mathbf{r}} = \mathbf{a}(t, \mathbf{r}, \mathbf{v})$ a multistep method uses the accelerations of the last
$k$ steps and needs one new evaluation per step, where DOP853 needs twelve. With
$\mathbf{d}_n = \mathbf{r}_n - \mathbf{r}_{n-1}$, each step is

$$
\begin{aligned}
\text{predict:} \quad
& \mathbf{r}' = \mathbf{r}_n + \mathbf{d}_n + h^2 \sum_{q=0}^{k-1} p_q \mathbf{a}_{n-q}, \qquad
\mathbf{v}' = \mathbf{v}_n + h \sum_{q=0}^{k-1} b_q \mathbf{a}_{n-q}, \\
\text{evaluate:} \quad
& \mathbf{a}_{n+1} = \mathbf{a}(t_{n+1}, \mathbf{r}', \mathbf{v}'), \\
\text{correct:} \quad
& \mathbf{d}_{n+1} = \mathbf{d}_n + h^2 \sum_{q=0}^{k} c_q \mathbf{a}_{n+1-q}, \qquad
\mathbf{r}_{n+1} = \mathbf{r}_n + \mathbf{d}_{n+1}, \\
& \mathbf{v}_{n+1} = \mathbf{v}_n + h \sum_{q=0}^{k} m_q \mathbf{a}_{n+1-q}.
\end{aligned}
$$

The weights integrate the polynomial through the accelerations. With $\ell_q(s)$ the Lagrange basis on the $k$ past
epochs for the predictor, and on the new epoch and the $k$ past ones for the corrector, $s$ counting steps from $t_n$,

$$
p_q, c_q = \int_{-1}^{1} (1 - \lvert s \rvert) \ell_q(s) ds, \qquad
b_q, m_q = \int_0^1 \ell_q(s) ds.
$$

The position uses Störmer's and Cowell's formulas, the velocity those of Adams, Bashforth and Moulton. The global error
falls with the power $k + 1$ of the step. The sums are compensated, so their rounding does not grow with the number of
steps. Dense output integrates the same polynomial to any point of a step.

**Order.** 10 by default, 4 to 14 possible.

**Start and end.** DOP853 with both tolerances at 1e-13 covers the first $k - 1$ steps of the grid, and the last piece
where the end is not on the grid. `rtol` and `atol` set those tolerances. An arc shorter than $k$ steps is DOP853 alone.

**The step.** `step` gives it in seconds. Without it a rule chooses, for the orders 8, 10 and 12:

$$
h = \min\left( \frac{A_k}{n_p}, \frac{2\pi}{S_k n_p N} \right)
\quad \text{rounded down to a divisor of 3600 s},
$$

with $n_p = \sqrt{\mu / r_p^3}$ at the perigee of the osculating orbit and $N$ the degree of the gravity field (2 for
`zonal_j2`, 1 for a point mass). In a low orbit it gives 45 to 50 s with $J_2$ and 12 s with a field of degree 70, at
order 10.

| $k$ | $A_k$ | $S_k$ | Stable up to $h \omega$ | Steps per revolution at that limit |
|---|---|---|---|---|
| 8 | 0.040 | 8 | 0.24 | 26 |
| 10 | 0.055 | 6.5 | 0.12 | 52 |
| 12 | 0.054 | 8 | 0.064 | 98 |

**Guards.** The step is fixed, and nothing adapts it. The start refuses a step above 85 % of the stability limit, with
$\omega = \sqrt{a/r}$ at the initial state. During the run the largest difference of predictor and corrector, times the
number of steps, must stay below 1 km. That catches a run that diverges, not a step that is a little too long.

**Events.** The method restarts at every shadow contact, at about 170 evaluations each, and at every boundary of a
segmented arc, at about 144. It has no stop conditions.

**When to use it.** `method="stormer_cowell"` in `lunorbit.model.propagate`, `propagate_derivatives` and
`propagate_segments`, in `lunorbit.od`, and `integrator: stormer_cowell` in a
[run file](../reference/run.md#stormercowell). It is at its best on long arcs of near-circular orbits with few events.
An eccentric orbit pays for the step of its perigee everywhere. In an orbit determination with many short segments and
eclipses the restarts can cost more than the method saves. A flight cannot use it.

## Accuracy

The errors below are of the integration alone: the differences from a closed form, or from a run at a much tighter
tolerance with the same forces.

| Case | Setting | Largest error |
|---|---|---|
| Kepler orbit, 10 revolutions in low orbit | DOP853, 1e-13 | 7.7e-9 km |
| 400 km, field of 8 × 8 and drag, 1 day | DOP853, 1e-13 | 0.01 mm |
| The same with radiation pressure, 32 shadow passes | DOP853, 1e-13 | 0.011 mm |
| The same | Störmer-Cowell, $k = 10$, 48 s | 0.51 mm |
| Time of a node on a Kepler orbit | `event_tolerance` 1e-9 s | 1.7e-10 s |
| State at that node | | 1.3e-9 km |
| Shadow contacts, one day in a low lunar orbit, compared with SPICE | `tolerance` 1 ms | 1.6e-4 s |

A demanding case shows what the tolerances do not promise: a nearly polar orbit below 500 km, eclipsed on every
revolution, with a field of 70 × 70, the Sun and the Moon, solid tides, NRLMSISE-00 drag and radiation pressure. The
reference is DOP853 at 1e-15. After 7 days it is itself uncertain by up to 0.1 m.

| Setting | Evaluations in a day | Error after 1 day | After 7 days |
|---|---|---|---|
| DOP853, 1e-11 | 14,595 | 1.5 m | 35 m |
| DOP853, 1e-13 | 25,943 | 5.3 cm | 1.9 m |
| Störmer-Cowell, $k = 10$, 12 s | 17,471 | 1.6 mm | about 0.1 m |

**The largest step.** The tolerances alone are not enough for a gravity field of high degree. This is a nearly
circular orbit at 500 km after a day at the default tolerance of 1e-12, compared with 1e-15:

| `max_step` | Field of 8 × 8 | 40 × 40 | 70 × 70 | Time at 70 × 70 |
|---|---|---|---|---|
| none | 0.08 mm | 70 mm | 465 mm | 0.29 s |
| 90 s | 0.02 mm | 0.7 mm | 170 mm | 0.28 s |
| 75 s | 0.002 mm | 0.07 mm | 15 mm | 0.31 s |
| 60 s | 0.005 mm | 0.03 mm | 0.1 mm | 0.37 s |
| 45 s | below 0.001 mm | 0.03 mm | 0.006 mm | 0.47 s |

A field of degree $N$ has waves as short as the revolution's length over $N$. In a low orbit they pass in 140 s at
$N = 40$ and in 80 s at $N = 70$. Two thirds of that time is a good largest step: 90 s and 55 s. Every function of Python
that integrates by DOP853 has it as the keyword `max_step`, in seconds, and a run file as `max_step` of its integrator.
There is none by default.

## Limits

- **A field of high degree needs a largest step.** DOP853 chooses its steps from the error that it estimates, and it
  does not see a field's fine structure between its evaluations. Give `max_step`: the table above has what it brings.
- **Jumps that are not events.** The space weather of NRLMSISE-00 changes every three hours, and the integrator does not
  stop there. This leaves about 0.1 m per day in a low orbit.
- **The penumbra.** The steps through it leave 0.1 to 0.15 mm per day at 400 km. With a field of 70 × 70 it is about
  5 cm after 7 days.
- **Short passages.** A shadow entered and left within one step is not seen by the integrator, and an event or a
  condition shorter than the sampling is not found.
- **Collisions.** The integration does not stop at a body's surface by itself. End the arc at a height if it can fall.
- **The step rule** was derived from low orbits, near-circular and of 350 by 1500 km, over 7 days, with point masses,
  $J_2$ and a field of 70 × 70. Give `step` yourself elsewhere, and check it with half of it.

## References

- R. P. Brent, *Algorithms for Minimization without Derivatives*, Prentice-Hall, 1973.
- M. M. Berry, L. M. Healy, "Implementation of Gauss-Jackson integration for orbit propagation", *Journal of the
  Astronautical Sciences* 52 (3), 2004.
- E. Hairer, S. P. Nørsett, G. Wanner, *Solving Ordinary Differential Equations I: Nonstiff Problems*, 2nd edition,
  Springer, 1993: II.4 to II.6 (error estimates, step control, dense output), II.10 (DOP853), III.10 (Störmer's and
  Cowell's methods).
- O. Montenbruck, E. Gill, *Satellite Orbits: Models, Methods and Applications*, Springer, 2000, chapter 4.
- P. J. Prince, J. R. Dormand, "High order embedded Runge-Kutta formulae", *Journal of Computational and Applied
  Mathematics* 7, 67-75, 1981.
