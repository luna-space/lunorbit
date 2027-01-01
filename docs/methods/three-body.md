# The three-body problem

This page covers the circular restricted three-body problem and what is built on it: libration points, periodic orbits
and their families, stability, invariant manifolds, two-impulse transfers and the way into the ephemerides. In Python
these are `lunorbit.three_body` and `lunorbit.manifolds` ([guide](../guide/three-body.md),
[reference](../api/three_body.md), [manifolds' reference](../api/manifolds.md)). The dynamics are the force types
`cr3bp` and `bicircular` of a [universe](../reference/universe.md).

The modules integrate nothing of their own. They write trajectories and problems, and the engine flies and solves them
([integration](integration.md), [problems](problems.md)).

## The circular restricted problem

Two bodies with the gravitational parameters $\mu_1$ and $\mu_2$ move on circles about their barycentre, at the constant
distance $l$ (Szebehely 1967). The force takes their `distance` and the `epoch` $t_0$ at which the secondary is on
ICRF's $+x$ axis. The plane of the circles is ICRF's x-y plane. Both are conventions of the model, and no ephemeris is
read.

$$
n = \sqrt{\frac{\mu_1 + \mu_2}{l^3}}, \qquad \theta = n\,(t - t_0), \qquad
\hat{\mathbf e} = (\cos\theta, \sin\theta, 0),
$$

$$
\mathbf r_1 = -\frac{\mu_2}{\mu_1 + \mu_2}\, l\,\hat{\mathbf e}, \qquad
\mathbf r_2 = \frac{\mu_1}{\mu_1 + \mu_2}\, l\,\hat{\mathbf e}, \qquad
\ddot{\mathbf r} = -\mu_1\frac{\mathbf r - \mathbf r_1}{|\mathbf r - \mathbf r_1|^3}
 - \mu_2\frac{\mathbf r - \mathbf r_2}{|\mathbf r - \mathbf r_2|^3} .
$$

The flight is integrated in this inertial form, about the barycentre, in km and s. States are given and read in the axes
that turn with the two bodies (type `rotating`), where a velocity is relative to the turning axes. Thrust may act beside
this force; no other force may.

**Units.** `System.of(universe)` holds the nondimensional units: the mass ratio $\mu = \mu_2/(\mu_1 + \mu_2)$, the
length $l^{\ast} = l$, the time $t^{\ast} = 1/n$ and the speed $l^{\ast}/t^{\ast}$. In them the primary is at
$x = -\mu$, the secondary at $x = 1 - \mu$, and the equations in the turning axes are the usual ones:

$$
\begin{aligned}
\ddot x - 2\dot y &= x - \frac{1 - \mu}{r_1^3}(x + \mu) - \frac{\mu}{r_2^3}(x - 1 + \mu), \\
\ddot y + 2\dot x &= y - \left(\frac{1 - \mu}{r_1^3} + \frac{\mu}{r_2^3}\right) y, \\
\ddot z &= -\left(\frac{1 - \mu}{r_1^3} + \frac{\mu}{r_2^3}\right) z .
\end{aligned}
$$

**The Jacobi constant** has the convention of JPL's catalogue, without the term $\mu(1 - \mu)$:

$$
C = x^2 + y^2 + 2\,\frac{1 - \mu}{r_1} + 2\,\frac{\mu}{r_2} - v^2 .
$$

`jacobi(state, mu)` takes a nondimensional state, `System.jacobi` one in km. The function `jacobi(AXES)` of a scenario
computes it at a point of a flight, with $\omega$ the axes' turning rate and $d$ the bodies' distance at that moment:

$$
C = \frac{\omega^2(x^2 + y^2) + 2(\mu_1/r_1 + \mu_2/r_2) - v^2}{(\omega d)^2} .
$$

It is a constant in the circular problem alone. In the ephemerides it is the value of the moment.

**Accuracy of the dynamics.** Against SciPy's DOP853 on the nondimensional equations in the turning axes, at tolerances
of $10^{-13}$, a flight of nine days agrees to $2 \cdot 10^{-7}$ km and $2 \cdot 10^{-12}$ km/s. Over ten revolutions of
a periodic orbit $C$ is kept to $2 \cdot 10^{-14}$.

## Libration points and the motion near them

`libration_points(mu)` finds $L_1$, $L_2$ and $L_3$ by Newton's method on $\partial\Omega/\partial x = 0$ along the x
axis, where $2\Omega = C + v^2$, to a step of $10^{-15}$. $L_4$ and $L_5$ are $(\tfrac12 - \mu, \pm\tfrac{\sqrt3}2)$.
For the Earth and the Moon in the units of JPL's catalogue $C$ there is 3.18834, 3.17216, 3.01215 and 2.98800 (the last
for both $L_4$ and $L_5$).

`linear_modes(mu, point)` gives the linear motion about a collinear point $x_L$:

$$
c_2 = \frac{1 - \mu}{|x_L + \mu|^3} + \frac{\mu}{|x_L - 1 + \mu|^3}, \qquad
\lambda^2 = \frac{c_2 - 2 + \sqrt{9c_2^2 - 8c_2}}{2}, \qquad
\omega_p^2 = \frac{2 - c_2 + \sqrt{9c_2^2 - 8c_2}}{2}, \qquad \omega_v^2 = c_2 ,
$$

the growth rate of the saddle, the in-plane and the out-of-plane frequencies. The in-plane oscillation has the ratio of
its axes $\kappa = (\omega_p^2 + 1 + 2c_2)/(2\omega_p)$. `lyapunov_guess(system, point, amplitude)` starts a planar
orbit from it, at

$$
(x, y, \dot x, \dot y) = (x_L - A,\ 0,\ 0,\ \kappa A\,\omega_p), \qquad T = 2\pi/\omega_p .
$$

## Richardson's halo

`halo_guess(system, point, amplitude_z, branch)` is Richardson's (1980) third-order solution about $L_1$ or $L_2$. Its
unit of length is $\gamma$, the point's distance from the secondary, and its origin the point. With the upper sign for
$L_1$ and the lower for $L_2$:

$$
c_m = \frac{1}{\gamma^3}\left[(\pm 1)^m \mu + (-1)^m (1 - \mu)\left(\frac{\gamma}{1 \mp \gamma}\right)^{m + 1}\right],
\qquad m = 2, 3, 4 .
$$

With $\lambda = \omega_p$, $k = \kappa$, $\tau_1 = \lambda\omega\, t/t^{\ast}$ and $\delta = \pm 1$ for the two
branches:

$$
\begin{aligned}
x &= a_{21}A_x^2 + a_{22}A_z^2 - A_x\cos\tau_1 + (a_{23}A_x^2 - a_{24}A_z^2)\cos 2\tau_1
   + (a_{31}A_x^3 - a_{32}A_xA_z^2)\cos 3\tau_1, \\
y &= kA_x\sin\tau_1 + (b_{21}A_x^2 - b_{22}A_z^2)\sin 2\tau_1 + (b_{31}A_x^3 - b_{32}A_xA_z^2)\sin 3\tau_1, \\
z &= \delta A_z\cos\tau_1 + \delta d_{21}A_xA_z(\cos 2\tau_1 - 3) + \delta(d_{32}A_zA_x^2 - d_{31}A_z^3)\cos 3\tau_1 ,
\end{aligned}
$$

$$
l_1A_x^2 + l_2A_z^2 + \lambda^2 - c_2 = 0, \qquad \omega = 1 + s_1A_x^2 + s_2A_z^2, \qquad
T = \frac{2\pi}{\lambda\omega}\, t^{\ast} .
$$

The coefficients are those of the publication. `richardson(mu, point)` returns their values (`a21` to `d32`, `s1`, `s2`,
`l1`, `l2`). The guess is the state at $\tau_1 = 0$, on the x-z plane on the primary's side. A halo is `southern` or
`northern` by the sign of $z$ at the crossing farther from the x-y plane, as in JPL's catalogue: $\tau_1 = 0$ about
$L_1$, $\tau_1 = \pi$ about $L_2$.

For the Earth and the Moon the guess, corrected with $z$ held, converges up to $A_z$ of about 50 000 km about $L_1$ and
30 000 km about $L_2$. Beyond that, continue a family or take a catalogue member.

## The catalogue of first guesses

`catalogue()` and `seed(system, family, ...)` read a selection of JPL's Three-Body Periodic Orbits that comes with the
package: 42 families of the Earth-Moon system, at most 64 members each, spread over $C$, the period, $x$ and $z$. Its
units are $\mu = 1.215058560962404 \cdot 10^{-2}$, $l^{\ast} = 389\,703.264829278$ km and
$t^{\ast} = 382\,981.289129055$ s. A seed is a guess: `correct` takes it to an orbit of the system at hand.

## Differential correction

`correct(system, guess, ...)` turns a guess into a periodic orbit. Periodic orbits come in families of one parameter, so
one condition must be added: an unknown held at its guess (`fix`), $C$ (`jacobi`) or the `period`. There are two forms.

**Half** (orbits symmetric about the x-z plane). The flight starts on the x-z plane at a right angle to it, with the
unknowns $x_0$, $z_0$ and $\dot y_0$, and ends at the next crossing of the plane. The rows are

$$
\dot x(T/2) = 0, \qquad \dot z(T/2) = 0 .
$$

By the symmetry of the problem the other half closes the orbit. A planar orbit has the first row and the unknowns $x_0$
and $\dot y_0$.

**Closed** (any orbit). The whole revolution is flown in `patches` arcs that meet. One position component, the
`section`, is held at the start, so that the place along the orbit is fixed. The unknowns are the other five components
and the period. The rows are

$$
q(T) - q(0) = 0 \quad \text{for every component } q \text{ but the section's velocity,}
$$

which is redundant: $C$ gives it, as $\partial C/\partial v_s = -2v_s$. The section is $y$ where the orbit crosses its
plane fast enough ($|\dot y| \ge 0.3\,|\mathbf v|$), else the component of the greatest speed.

Without a `form`, the half form is taken for a perpendicular guess whose next crossing is at half its period, the closed
form for any other. The unknowns are scaled by $l^{\ast}/1000$, $l^{\ast}/t^{\ast}/100$ and $t^{\ast}/100$, and the
partials come with the flight ([partials](partials.md)). The rows are solved to $10^{-13}$ in nondimensional units
(`tolerance`). Where the arithmetic does not reach that, an answer within $10^{-9}$ is accepted (`accept`), and the
orbit's `residual` says how far it is. `NotConverged` is raised where the rows are not met or the period moved by more
than a quarter, which is another orbit.

`orbit_draft` writes the same problem as files to read and change.

**Accuracy**, in the units of JPL's catalogue and against its published values:

| Orbit | Held | Agreement (relative) |
|---|---|---|
| The smallest $L_1$ Lyapunov orbit | $x$ | $\dot y$ $1.0 \cdot 10^{-10}$, period $1.1 \cdot 10^{-11}$, $C$ $3.9 \cdot 10^{-13}$, stability index $3.3 \cdot 10^{-10}$ |
| The $L_1$ Lyapunov orbit of $C$ = 3.15001683280912 | $C$ | $x$ $4.4 \cdot 10^{-15}$, $\dot y$ $8.9 \cdot 10^{-15}$, period $3.2 \cdot 10^{-14}$, stability index $1.5 \cdot 10^{-12}$ |
| 11 members of each of the 42 families | $C$ | period $8 \cdot 10^{-10}$, state $9 \cdot 10^{-9}$ at the worst |

## Stability

`monodromy(orbit)` is the partials matrix of a whole revolution, $M = \Phi(T, 0)$, in the turning axes, in km and km/s.
Its eigenvalues, the multipliers, come in reciprocal pairs, one of them the trivial pair at 1. `stability(orbit)` gives
the multipliers and, for each of the other two pairs,

$$
\nu_k = \tfrac12\left(\lambda_k + \frac1{\lambda_k}\right), \qquad
\text{index} = \max_k |\nu_k| ,
$$

the index as JPL's catalogue has it. An orbit is linearly stable where both $\nu_k$ are real and within $[-1, 1]$.
Broucke's (1969) parameters are there too:

$$
\alpha = 2 - \operatorname{tr} M, \qquad \beta = \tfrac12\left(\alpha^2 + 2 - \operatorname{tr} M^2\right) .
$$

As an example, the southern $L_2$ near-rectilinear halo orbit of 6.562 days (9:2 with the synodic month) has
$C$ = 3.04887, a perilune radius of 2936 km, an apolune radius of 71 407 km and $\nu = (-1.2564, 0.7056)$.

## Families

`continue_family(orbit, steps, ...)` follows the orbit's family by pseudo-arclength continuation. In the unknowns'
scales let $u$ be the form's unknowns without the added condition and $J$ the rows' Jacobian. The tangent $t$ is the
unit null vector, $J t = 0$. Its sign is that of the member before, $t \cdot t_{\mathrm{prev}} > 0$, and for the first
step the direction in which $C$ falls or rises (`jacobi_direction`). The next member is solved for from
$u_0 + \Delta s\, t$ with the added row

$$
t \cdot (u - u_0) = \Delta s .
$$

This passes folds of $C$ and of the period. With `parameter` a component, `jacobi` or `period` is stepped instead, the
guess extrapolated from the two members before; that stops at a fold.

The step grows by half after a member that took at most three iterations, and halves after a failure, down to a tenth of
the first. A member more than half a step from its prediction belongs to another family and counts as a failure.

Events are located by bisection to $10^{-6}$ of the step:

| Event | Where |
|---|---|
| Fold of $C$ | $\nabla C \cdot t$ changes sign |
| Bifurcation (with `stability=True`) | a $\nu_k$ crosses $+1$ |
| Period doubling (with `stability=True`) | a $\nu_k$ crosses $-1$ |

`out_of_plane(orbit, amplitude, branch)` steps from a planar orbit at a bifurcation onto the three-dimensional family.
In the Earth-Moon system the halo families leave the Lyapunov families at $C$ = 3.1743 ($L_1$) and 3.1521 ($L_2$).

## Invariant manifolds

`manifold(orbit, kind, duration=...)` flies trajectories that leave an unstable orbit without a burn (`unstable`, flown
forward) or come to it without one (`stable`, flown backward). $\mathbf w_0$ is the eigenvector of the multiplier
$\lambda$ with $|\lambda| > 1$ of a revolution flown in the strands' own direction. At a place $t$ of the orbit:

$$
\mathbf w(t) = \Phi(t, 0)\,\mathbf w_0, \qquad
\mathbf u = \operatorname{Re}\left(e^{i\alpha}\,\mathbf w(t)\right), \qquad
\mathbf x(t) = \mathbf x_{\mathrm{orbit}}(t) + d\,\frac{\mathbf u}{|\mathbf u_{\mathrm{position}}|} .
$$

- $d$ is the `displacement`, 50 km by default. With `norm="state"` the nondimensional six-vector is normalised in place
  of its position part.
- $\alpha$ is the side: 0 and $\pi$ for a real multiplier, four angles for a complex one. At the orbit's start
  $\alpha = 0$ is the side of greater $x$. With a negative multiplier the two sides change places after each revolution.
- The speed of the start is then scaled so that its $C$ is the orbit's, which the manifold has.
- `mode=1` takes the second growing direction of an orbit that has two.

A direction needs $|\lambda| > 1.001$. A strand ends after `duration` or at a body's surface. A smaller $d$ follows the
manifold more closely and takes longer to leave: halving it adds $T \ln 2/\ln|\lambda|$.

**Sections.** `Manifold.section(line, crossing)` finds each strand's crossing, by number from the orbit, of any surface
that a [point function](../reference/trajectory.md) describes: a plane of the turning axes, an apsis, a radius.

**Connections.** `connections(departure, arrival, x=...)` looks for transfers without a burn between two planar orbits
of the same $C$. On the section $x$ = const the unstable manifold of the first and the stable manifold of the second are
two closed curves in $(y, \dot y)$. Where they cross with the same sign of $\dot x$ the whole state agrees, since $C$
gives $|\dot x|$. The crossings of the curves' polylines are refined by Newton's method on the two places along the
orbits:

$$
y_u - y_s = 0, \qquad \dot y_u - \dot y_s = 0 .
$$

**Accuracy.** A strand started 1 m beside the $L_1$ or the $L_2$ Lyapunov orbit of $C$ = 3.130459 is $\lambda$ times as
far after a revolution ($\lambda$ = 985 and 1544), to $10^{-3}$. Two connections published by Tagliaferri et al. (2024),
after Barrabés et al. (2013), of 48.075 days at $C$ = 3.130459 and 52.787 days at $C$ = 3.097474, are found within
$10^{-3}$ days. Solved as one trajectory, their legs meet to better than 0.1 m and $10^{-5}$ m/s. The third connection of that
table, 75.079 days at $C$ = 3.025554, is not found: those found there take 74.477, 74.749 and 76.167 days and longer.

## Into the ephemerides

`to_ephemeris(orbit, universe, dynamics, epoch, revolutions, ...)` makes a trajectory in the ephemerides from a periodic
orbit, by multiple shooting.

**The guess.** Each revolution is cut into `patches` evenly spaced in time, by default four, the first half a spacing
after the orbit's start so that no patch is at a perilune. A nondimensional state $(\boldsymbol\rho, \boldsymbol\rho')$
is placed at its epoch in the axes that turn with the two bodies of date, about their barycentre. With
$\mathbf r, \mathbf v$ the secondary's state about the primary there:

$$
l = |\mathbf r|, \qquad \dot l = \frac{\mathbf r \cdot \mathbf v}{l}, \qquad
n = \frac{|\mathbf r \times \mathbf v|}{l^2}, \qquad
\mathbf r_{\mathrm{sc}} = l\,\boldsymbol\rho, \qquad
\mathbf v_{\mathrm{sc}} = \dot l\,\boldsymbol\rho + l\,n\,\boldsymbol\rho' .
$$

**The solve.** Every patch's six components are free, and each arc must meet the next patch to $10^{-6}$ km and
$10^{-9}$ km/s. With `free_epochs` the inner patches' epochs and all durations but the last are free too. There is no
objective: the result is the feasible trajectory reached by the least change from the guess. `EphemerisOrbit` holds the
remaining gaps, the perilunes and the apolunes. `ephemeris_draft` writes the problem as files.

**How close it comes.** The 9:2 orbit above, in the point masses of the Earth, the Moon and the Sun of DE440s with the
epochs free, was compared with the 15-year reference trajectory of Lee (2019). Over the first year its 56 perilunes have
radii within 77 km of the reference's, and apolune radii within 88 km. They come 1.3 to 3.3 hours after the reference's,
which has a burn at every apolune where the solved trajectory has none. With the epochs held the perilune radius varies
far more, from 2100 to 4500 km over ten revolutions.

## The bicircular model

The force type `bicircular` adds the Sun on a circle of radius $a_S$ about the barycentre, in the two bodies' plane
(Simó et al. 1995):

$$
n_S = \sqrt{\frac{\mu_S + \mu_1 + \mu_2}{a_S^3}}, \qquad
\mathbf r_S = a_S\,\bigl(\cos\theta_S, \sin\theta_S, 0\bigr), \qquad \theta_S = \theta_{S0} + n_S\,(t - t_0),
$$

$$
\ddot{\mathbf r} = \ddot{\mathbf r}_{\mathrm{circular\ problem}}
 - \mu_S\left(\frac{\mathbf r - \mathbf r_S}{|\mathbf r - \mathbf r_S|^3} + \frac{\mathbf r_S}{|\mathbf r_S|^3}\right) .
$$

$a_S$ is `sun_distance` and $\theta_{S0}$ is `sun_angle`, 0 by default. The model is not coherent: the two bodies stay
on their circles as if the Sun were not there. The dynamics depend on time, so $C$ is not constant and the periodic
orbits above do not exist in it; the tools for them are for `cr3bp`. Against the same SciPy integration as above,
flights of nine days agree to $10^{-6}$ km.

## Two-impulse transfers

`two_impulse_transfer(system, departure_radius, arrival_radius)` goes from a circle about the primary to a circle about
the secondary, both in the bodies' plane, in the three-body dynamics. It starts from the [patched conic](orbits.md). The
unknowns are the place on the first circle and each burn's size and in-plane direction. The coast lasts until the
closest approach to the secondary. The rows are the second circle's radius, a zero radial velocity and the circular
speed after the second burn. The sum of the two $\Delta v$ is minimised.

From 167 km above the Earth to 100 km above the Moon, de Almeida Junior et al. (2021) published an optimum of
3946.93 m/s (3134.60 and 812.33) in 4.554 days. The solve gives the same within 0.02 m/s.

## Limits

- The bodies move on circles and are point masses. There is no gravity field, no radiation pressure and no drag in the
  three-body dynamics, and the bicircular Sun stays in the bodies' plane. What needs more goes into the ephemerides.
- The catalogue's seeds are of the Earth-Moon system. For another system start from `lyapunov_guess`, `halo_guess` or
  your own state.
- Richardson's solution is of the third order in the amplitudes and serves as a guess only. About $L_3$ there is none.
- Only periodic orbits are computed, no quasi-periodic tori.
- An orbit that passes close to a body, or is very unstable, loses digits in double precision: see the `residual`.
- A manifold's strands start on its tangent, an error of the second order in the displacement.
- `connections` is for planar orbits of equal $C$. It finds the crossings its curves resolve: more strands, more
  crossings.
- A trajectory in the ephemerides is ballistic and near its guess. It is not periodic and need not stay near the orbit
  beyond the revolutions solved for.

## References

- A. K. de Almeida Junior, H. Johnston, C. Leake, D. Mortari, "Fast 2-impulse non-Keplerian orbit-transfer using the
  Theory of Functional Connections", *The European Physical Journal Plus* 136, 223, 2021.
- E. Barrabés, J. M. Mondelo, M. Ollé, "Numerical continuation of families of heteroclinic connections between periodic
  orbits in a Hamiltonian system", *Nonlinearity* 26(10), 2747–2765, 2013.
- R. Broucke, "Stability of periodic orbits in the elliptic, restricted three-body problem", *AIAA Journal* 7(6),
  1003–1009, 1969.
- D. E. Lee, *White Paper: Gateway Destination Orbit Model: A Continuous 15 Year NRHO Reference Trajectory*, NASA
  Johnson Space Center, NTRS 20190030294, 2019.
- NASA/JPL Solar System Dynamics, *Three-Body Periodic Orbits* catalogue and its API, <https://ssd.jpl.nasa.gov>, data
  retrieved 2026-12-13.
- D. L. Richardson, "Analytic construction of periodic orbits about the collinear points", *Celestial Mechanics* 22,
  241–253, 1980.
- C. Simó, G. Gómez, À. Jorba, J. Masdemont, "The bicircular model near the triangular libration points of the RTBP", in
  A. E. Roy, B. A. Steves (eds.), *From Newton to Chaos*, NATO ASI Series 336, Plenum Press, 1995.
- V. Szebehely, *Theory of Orbits: The Restricted Problem of Three Bodies*, Academic Press, 1967.
- F. Tagliaferri, E. Blazquez, G. Acciarini, D. Izzo, "Global Optimization for Trajectory Design via Invariant Manifolds
  in the Earth-Moon Circular Restricted Three-Body Problem", 29th International Symposium on Space Flight Dynamics,
  Darmstadt, 2024, arXiv:2405.18916.
