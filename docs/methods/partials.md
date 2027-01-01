# Partial derivatives

How the derivatives of a flight are computed: of any state, epoch or function with respect to the initial state, the
parameters and the epochs. `flight.partials` of [`lunorbit.trajectory`](../api/trajectory.md) gives them by name
([Flights](../guide/flights.md)). The solver of [`lunorbit.problem`](../api/problem.md) and the estimator of
[`lunorbit.od`](../api/od.md) use the same derivatives.

## Automatic differentiation

The derivatives of the forces are exact to rounding. They come from forward-mode automatic differentiation with dual
numbers, by the library [lunad](https://github.com/luna-space/lunad). A dual number carries a value and its derivatives
with respect to $n$ inputs,

$$
\tilde{a} = (a, \mathbf{a}'), \qquad
\tilde{a} \tilde{b} = (a b, a \mathbf{b}' + b \mathbf{a}'), \qquad
\phi(\tilde{a}) = (\phi(a), \phi'(a) \mathbf{a}'),
$$

and every operation of a force model applies the chain rule. The same source code is compiled for plain numbers and for
dual numbers, so a force and its derivatives cannot disagree. There is no difference step to choose.

Comparisons, the step control and the search for roots look at the values alone. A flight with derivatives therefore
takes the same steps, and its states are bitwise those of the flight without.

For a few functions the derivative is given in closed form instead, and the dual numbers use it:

- **Spherical harmonics and tides:** the gradient $\mathbf{G}$ of the acceleration comes from the same recursion as the
  acceleration. With $\mathbf{R}$ the rotation from body-fixed to inertial axes, $\mathbf{a}_b$ the acceleration in
  body-fixed axes, and $\mathbf{r}'$ and $t'$ the derivatives of the position and the time,

  $$
  \mathbf{a}' = \mathbf{R} \mathbf{G} \mathbf{R}^T \mathbf{r}'
  + (\dot{\mathbf{R}} \mathbf{a}_b + \mathbf{R} \mathbf{G} \dot{\mathbf{R}}^T \mathbf{r}) t'.
  $$

  The tides add the rates of their coefficients.
- **The NRLMSISE-00 density:** the model is evaluated once in dual numbers of four columns, the position and the time,
  and the chain rule does the rest.
- **The shadow:** the area $S$ common to two discs of radii $a$ (the Sun) and $b$ (the occulter) at the separation $c$
  has the derivatives $\partial S / \partial a = 2 a \theta_a$, $\partial S / \partial b = 2 b \theta_b$ and
  $\partial S / \partial c = -2 y$. Here $\theta_a$ and $\theta_b$ are the half-angles of the common chord seen from the
  two centres, and $y$ is half its length.

## What is differentiated

Write the flight as $\mathbf{x}(t; t_0, \mathbf{x}_0, \mathbf{p})$, with $\mathbf{x}$ the position and the velocity and
$\mathbf{p}$ the parameters. Three matrices hold its first derivatives at a fixed epoch $t$:

$$
\mathbf{\Phi} = \frac{\partial \mathbf{x}}{\partial \mathbf{x}_0}, \qquad
\mathbf{\Psi} = \frac{\partial \mathbf{x}}{\partial \mathbf{p}}, \qquad
\boldsymbol{\chi} = \frac{\partial \mathbf{x}}{\partial t_0}.
$$

$\mathbf{\Phi}$ is the state transition matrix. With $\mathbf{A} = \partial \mathbf{f} / \partial \mathbf{x}$ and
$\mathbf{B} = \partial \mathbf{f} / \partial \mathbf{p}$ along the flight they satisfy the variational equations

$$
\dot{\mathbf{\Phi}} = \mathbf{A} \mathbf{\Phi}, \quad \mathbf{\Phi}(t_0) = \mathbf{I}, \qquad
\dot{\mathbf{\Psi}} = \mathbf{A} \mathbf{\Psi} + \mathbf{B}, \quad \mathbf{\Psi}(t_0) = \mathbf{0}.
$$

**The initial epoch.** $\boldsymbol{\chi}$ moves $t_0$ with the initial state's numbers held and the forces at their
true epochs: the Sun, the Moon and the Earth's rotation do not move along. It satisfies

$$
\dot{\boldsymbol{\chi}} = \mathbf{A} \boldsymbol{\chi}, \qquad
\boldsymbol{\chi}(t_0) = -\mathbf{f}(t_0, \mathbf{x}_0), \qquad \text{so} \qquad
\boldsymbol{\chi}(t) = -\mathbf{\Phi}(t) \mathbf{f}(t_0, \mathbf{x}_0).
$$

**Units.** The columns are in the library's units: km, km/s, rad, s, kg and kN for a thrust. So the block
$\partial \mathbf{r} / \partial \mathbf{v}_0$ is in s.

## Two ways to integrate them

### With the states

The integrator runs in dual numbers: the state carries its derivatives through every stage of every step. The result is
the exact derivative of the numerical solution with its steps held, which Bock calls internal numerical
differentiation. `propagate_derivatives` and `propagate_segments` of [`lunorbit.model`](../api/model.md) work in this
way, with DOP853 or the multistep method, and so does the orbit determination.

### In a second pass

A flight computes its partials in two passes.

1. The first integrates the states alone with [DOP853](integration.md#dop853) and keeps the steps with their dense
   output.
2. The second solves the variational equations along the stored steps. They are linear once the states are known.

On each step of length $h$ the second pass starts from $\mathbf{Y} = [\mathbf{I} \mid \mathbf{0}]$ and uses Lobatto IIIA
collocation with $s$ nodes $c_1 = 0, \ldots, c_s = 1$:

$$
\mathbf{Y}_i = \mathbf{Y}_1 + h \sum_{j=1}^{s} a_{ij} \mathbf{K}_j, \qquad
\mathbf{K}_j = \mathbf{A}_j \mathbf{Y}_j + [\mathbf{0} \mid \mathbf{B}_j].
$$

$\mathbf{A}_j$ and $\mathbf{B}_j$ are evaluated by dual numbers at the node's state: the step's ends, and the dense
output between them. The unknown nodes form one linear system. Its position rows are eliminated by hand, which leaves
$3 (s - 1)$ unknowns a column, 15 for six nodes, solved by elimination with partial pivoting.

The steps are then chained. With $\mathbf{L}$ the derivatives of the state by all the columns asked for, and
$\mathbf{\Phi}_k$, $\mathbf{\Psi}_k$ those of step $k$ alone,

$$
\mathbf{L}(t_{k+1}) = \mathbf{\Phi}_k \mathbf{L}(t_k) + [\mathbf{0} \mid \mathbf{\Psi}_k].
$$

- **Order.** $2 s - 2$ at the ends of the steps and $s + 1$ inside them: 10 and 7 for the six nodes of the default.
  `nodes` takes 2 to 8.
- **Cost.** Neighbouring steps share a node, so a step takes $s - 1$ evaluations of $\mathbf{A}$ and $\mathbf{B}$: five,
  against twelve stages in dual numbers.
- **Threads.** The steps do not depend on one another, so they are solved on several threads. The result is bitwise the
  same for any number of them. In a build with CUDA, `device` can move the evaluations to a graphics card.

The second pass gives the derivative of the exact flow along the computed orbit, not that of the numerical solution. The
two differ by the integration's error.

## Through events

An arc that ends at an event $g(t, \mathbf{x}, \mathbf{p}) = 0$ ends at an epoch $t_e$ that depends on the columns. With
$\mathbf{L}$ the derivatives at the nominal $t_e$ held fixed, $\mathbf{f}$ the rates there and $\mathbf{q}$ all the
columns:

$$
\dot{g} = \frac{\partial g}{\partial t} + \frac{\partial g}{\partial \mathbf{x}} \mathbf{f}, \qquad
\frac{d t_e}{d \mathbf{q}} =
-\frac{1}{\dot{g}} \left( \frac{\partial g}{\partial \mathbf{x}} \mathbf{L} + \frac{\partial g}{\partial \mathbf{q}}
\right), \qquad
\frac{d \mathbf{x}_e}{d \mathbf{q}} = \mathbf{L} + \mathbf{f} \frac{d t_e}{d \mathbf{q}}.
$$

The last equation has the time's correction: the state at the event moves because the orbit moves, and because the event
comes earlier or later. An arc that ends at a fixed epoch has no such term.

A crossing that is almost tangential has no useful derivative. It is refused where

$$
\lvert \dot{g} \rvert < 10^{-6} \left\lvert \frac{\partial g}{\partial \mathbf{x}} \right\rvert
\lvert \mathbf{f} \rvert.
$$

**Switches.** Where the engine goes on or off at an edge $s(t, \mathbf{x}, \mathbf{p}) = 0$, the rates jump from
$\mathbf{f}^-$ to $\mathbf{f}^+$ and the derivatives jump with them:

$$
\mathbf{L}^+ = \mathbf{L}^- + (\mathbf{f}^+ - \mathbf{f}^-) \frac{1}{\dot{s}^-}
\left( \frac{\partial s}{\partial \mathbf{x}} \mathbf{L}^- + \frac{\partial s}{\partial \mathbf{q}} \right), \qquad
\dot{s}^- = \frac{\partial s}{\partial t} + \frac{\partial s}{\partial \mathbf{x}} \mathbf{f}^-.
$$

In a test over three switches the transition matrix is wrong by 5e-4 without this term. The term changes derivatives
alone, not the states or the epochs of the switches.

**Shadow contacts** need no such term, as the force is continuous there.

## Partials of a flight by name

`flight.partials( of, to )` gives an array: a row for each quantity in `of`, a column for each in `to`.

```python
phi = flight.partials("end", to="start")
```

is the state transition matrix of the whole flight.

| In `of` | Rows |
|---|---|
| A point: a control point, `ARC.start`, `ARC.end`, `start`, `end` | 6: position and velocity about the arc's centre, in ICRF's axes |
| An epoch | 6, the epoch held |
| Several epochs | An array of $n \times 6 \times$ columns |
| `FUNCTION @ POINT` | 1 |

| In `to` | Columns |
|---|---|
| A control point | 6: its Cartesian state as a whole |
| `POINT.epoch`, `POINT.mass` | 1 each, per s and per kg |
| A value of the documents by its path, as `timeline.kick.delta_v` | 1, whether the value is free or fixed |
| A parameter of a dynamics, `Cd` or `DYNAMICS.Cd` | 1 |

A column's other inputs are held as the documents write them. In the column of `POINT.epoch` the orbit stays as written:
with Keplerian elements in axes that move with time, the Cartesian state changes with the epoch, and the column
includes that.

The partials are chained through everything between two points of a timeline:

- **Impulses.** $\mathbf{v}^+ = \mathbf{v}^- + \mathbf{Q}(\mathbf{x}^-) \Delta \mathbf{v}$ is differentiated whole, with
  the axes $\mathbf{Q}$ that turn with the state, and the mass by the rocket equation.
- **Burns.** The pieces between the engine's switches, each with the mass that falls linearly along it.
- **Events**, by the equations above, and changes of the centre.
- **Arcs flown backward** from a control point.

The first call for new columns flies the trajectory again with them, to the same bits. That flight is kept for the next
call.

## Checks

| Quantity | Compared with | Largest relative difference |
|---|---|---|
| $\mathbf{\Phi}$ | Central differences of the flight | 1.4e-8 |
| $\boldsymbol{\chi}$ in a low orbit | Central differences | 1.9e-7 |
| Epoch of an event | Central differences | 2.0e-8 |
| State at an event | Central differences | 1.1e-9 |
| $\mathbf{\Phi}$ over three switches | Central differences | 5.6e-9 |
| Second pass over a day, tolerance 1e-13: $\mathbf{\Phi}$, $\mathbf{\Psi}$, $\boldsymbol{\chi}$ | Derivatives with the states | 3.1e-11, 3.2e-11, 1.1e-10 |
| Six nodes | Eight nodes | 4e-13 |

Differences cannot confirm more than about eight digits, as their own error is of that size.

With a field of 70 × 70 at a tolerance of 1e-12, $\mathbf{\Phi}$ after a day is 1.7e-6 off when integrated with the
states and 8.4e-8 off from the second pass, both against a run at a much tighter tolerance. The error control does not
see the derivatives, and their integration with the states has no check of its own.

With a shadow, the two ways differ by 1.8e-5 in the column of the radiation pressure's coefficient. The steps through
the penumbra set that limit.

A check for your own flight: where no force depends on the velocity (no drag, no thrust, no empirical term) the flow
keeps volumes, so $\det \mathbf{\Phi} = 1$ between two fixed epochs.

## Limits

- **First derivatives only.**
- **Not differentiated:** the gravity field's coefficients, the Earth orientation parameters, the ephemerides, the space
  weather indices and the settings of the integrator.
- **Steps in the inputs.** The space weather changes in steps. The derivatives to an epoch leave out the jump of the
  density at a step.
- **Exponential atmosphere.** The epoch's column holds the Earth's rotation and its rate at the epoch. What is left out
  is below 1e-10 of the column.
- **Edges on an equator of date.** The derivative of the epoch of a node, or of a thrust arc's edge, leaves out the
  motion of the pole during the arc, a relative 1e-8.
- **Mean elements.** The partials of a `mean` function are central differences, not automatic differentiation.
- **Points without a derivative.** The magnitude of a thrust at zero, the geodetic height on the polar axis, a grazing
  event.
- **Structure held.** A derivative holds the order of the events. Where a small change makes an eclipse or a crossing
  appear or vanish, the derivative does not know of it.
- **Parameters.** A dynamics takes at most 16. The name `mass` belongs to the flight and cannot be one of them.

## References

- H. G. Bock, "Numerical treatment of inverse problems in chemical reaction kinetics", in *Modelling of Chemical
  Reaction Systems*, Springer Series in Chemical Physics 18, Springer, 1981.
- E. Hairer, S. P. Nørsett, G. Wanner, *Solving Ordinary Differential Equations I: Nonstiff Problems*, 2nd edition,
  Springer, 1993: II.6 (dense output), II.7 (collocation methods).
- E. Hairer, G. Wanner, *Solving Ordinary Differential Equations II: Stiff and Differential-Algebraic Problems*, 2nd
  revised edition, Springer, 1996: IV.5 (Lobatto IIIA).
- lunad, forward-mode automatic differentiation by dual numbers, <https://github.com/luna-space/lunad>.
