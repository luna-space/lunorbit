# Low-thrust transfers

This page says how `lunorbit.transfer` designs a low-thrust transfer of many revolutions: the averaged dynamics, the
thrust law, the collocation that optimises it, and how the design is flown and solved again in the full dynamics.
The guide's page is [Low-thrust transfers](../guide/transfers.md); every function is in [the
API](../api/transfer.md). The tool [luneor](https://github.com/luna-space/luneor) is made on this module.

Units: km, km/s, s, kg, rad, kN. $\mu$ is the central body's gravitational parameter and $c = g_0 I_{sp}$ the
exhaust velocity in km/s.

## The averaged state

The state is the mean orbit in modified equinoctial elements (Walker, Ireland and Owens 1985) and the mass,
$(p, f, g, h, k, m)$:

$$
f = e\cos(\omega+\Omega),\quad g = e\sin(\omega+\Omega),\quad h = \tan\tfrac{i}{2}\cos\Omega,\quad
k = \tan\tfrac{i}{2}\sin\Omega,\quad L = \Omega+\omega+\nu .
$$

They are regular at $e = 0$ and $i = 0$, and singular only at $i = 180$ degrees. With $w = 1 + f\cos L + g\sin L$,
$s^2 = 1 + h^2 + k^2$, $q = \sqrt{p/\mu}$ and $z = h\sin L - k\cos L$, Gauss's equations for an acceleration
$a = (a_R, a_T, a_N)$ along the radial, transverse and normal axes are

$$
\begin{aligned}
\dot p &= \frac{2pq}{w}\, a_T \\
\dot f &= q\left[ \sin L\, a_R + \frac{(w+1)\cos L + f}{w}\, a_T - \frac{g z}{w}\, a_N \right] \\
\dot g &= q\left[ -\cos L\, a_R + \frac{(w+1)\sin L + g}{w}\, a_T + \frac{f z}{w}\, a_N \right] \\
\dot h &= \frac{q s^2 \cos L}{2w}\, a_N, \qquad \dot k = \frac{q s^2 \sin L}{2w}\, a_N .
\end{aligned}
$$

**The thrust direction.** The law is five costates $\lambda$, of $(\ln p, f, g, h, k)$. Let $B(L)$ be the matrix of
the equations above with the row of $p$ divided by $p$. The thrust is along

$$
\hat u(L) = \frac{B^T \lambda}{\lvert B^T \lambda \rvert} ,
$$

the direction that raises $\lambda^T (\ln p, f, g, h, k)$ fastest at that point of the orbit. Only the direction of
$\lambda$ matters. $\lambda = (1,0,0,0,0)$ is thrust along the transverse axis. On a circle, with the costate of
$\ln p$ at 1, $\lambda_h$ and $\lambda_k$ tilt it out of the plane by a yaw $\psi$ with
$\tan\psi = \tfrac{s^2}{4}(\lambda_h\cos L + \lambda_k\sin L)$. The size $\lvert B^T\lambda\rvert$ is the point's
*effectivity*.

**The average.** The rates of $y = (\ln p, f, g, h, k)$ are averaged over the time of one revolution, with the
trapezoid rule at $N$ points uniform in the eccentric longitude $F$ (`samples`, 64 by default):

$$
\dot{\bar y} = \sum_{j=1}^{N} W_j\, \frac{T}{m}\, B(L_j)\, \hat u(L_j), \qquad
W_j = \frac{1 - f\cos F_j - g\sin F_j}{N}, \qquad \dot m = -\frac{T}{c} .
$$

The rule converges fast where the direction is smooth in $F$. It is slow where the thrust flips across the plane
twice a revolution, as in a pure plane change (1.3e-3 of the rates at 1024 points). Use 256 points with coasts or
eclipses.

## Perturbations

**J2** enters by its first-order secular rates, with $n = \sqrt{\mu/a^3}$:

$$
\dot\Omega = -\tfrac32\, n J_2 \left(\tfrac{R}{p}\right)^2 \cos i, \qquad
\dot\omega = \tfrac34\, n J_2 \left(\tfrac{R}{p}\right)^2 (5\cos^2 i - 1),
$$

which turn $(f, g)$ by $\dot\omega + \dot\Omega$ and $(h, k)$ by $\dot\Omega$.

The others are accelerations, averaged at the same $N$ points as the thrust. Each is a setting, off by default:

- **J3**, from the gradient of its zonal potential.
- **Drag**, $-\tfrac12 \rho\, (c_D A / m)\, \lvert v_r\rvert v_r$, with $v_r$ relative to an atmosphere that turns
  with the body and $\rho = \rho_0 \exp(-(h - h_0)/H)$. The height $h$ is above the ellipsoid, to first order in the
  flattening.
- **The Sun and the Moon**, $\mu_b \left( d/\lvert d\rvert^3 - s/\lvert s\rvert^3 \right)$, with $s$ the body's
  place and $d$ its place less the spacecraft's. The places come from low-precision analytical series (Montenbruck
  and Gill 2000, section 3.3.2), with the advance of the Sun's perihelion added. One place serves a whole
  revolution.

With the Sun, the Moon, eclipses or the Sun's line, the rates depend on the date as well.

## Coasts and eclipses

**The thrust fraction** $\varphi$ is the share of each revolution's time with the engine on. A score $\chi(L)$
places the thrust (`placement`):

- `nodes`: $\chi = \cos^2(L - \Omega)$, two arcs centred on the nodes, the coasts at the antinodes. For
  near-circular transfers that turn the plane. It needs an inclined orbit.
- `effectivity`: $\chi = \lvert B^T\lambda\rvert$, the coasts where the thrust does least. For eccentric orbits.

The switch is smooth, so that the problem can be differentiated twice:

$$
\sigma(L) = \frac{1}{1 + e^{-(\chi(L) - \eta)/\varepsilon}}, \qquad \langle \sigma \rangle = \varphi .
$$

$\varepsilon$ is `switch_width` (0.05) of the score's standard deviation over the revolution. The threshold $\eta$
is found by Brent's method, and its derivatives by expanding the condition on the right about the root. The thrust
and the mass flow are multiplied by $\sigma$.

**Eclipses** (`eclipses=True`) turn the engine off in the body's shadow. Let $\gamma$ be the angle between the
body's centre and the Sun, seen from the spacecraft with the Sun infinitely far, and $b = \arcsin(R/r)$ the body's
apparent radius. Inside the cylinder behind the body $\gamma < b$. The light is

$$
\nu(L) = \frac{1}{1 + e^{-(\gamma - b)/\delta}},
$$

with $\delta$ about the spacing of the quadrature's points there (times `shadow_width`), reduced where the orbit
crosses the edge obliquely. The thrust and the flow are multiplied by $\nu$, and $\varphi$ is then the share of the
time in the light.

**The Sun's line.** Two ways keep the thrust away from it:

- `sun_exclusion` turns the engine off, smoothly, where the thrust's line is within an angle of the Sun's, towards
  it or away from it.
- A path constraint `sun_angle` leaves the engine on and shapes the law. It holds the largest
  $c_j = w_j\cos^2\theta_j$ over the revolution below $\cos^2\alpha$, with $\theta_j$ the angle between the two
  lines at point $j$ and $w_j$ the thrust's weight there. The largest is taken smoothly (Kreisselmeier and
  Steinhauser 1979): $\max_j c_j + \tfrac1\rho \ln \sum_j e^{\rho (c_j - \max c)}$. It is never below the true
  largest, and $\rho$ is set so that the clearance it adds is at most `margin` (2 degrees).

## The optimisation problem

Time is normalised, $\xi = (t - t_0)/T_f \in [0, 1]$. The costates are given at $K$ nodes, uniform in $\xi$, and are
linear between them. The state at $2N_h + 1$ points (the ends and the middles of $N_h$ intervals) satisfies the
separated Hermite-Simpson equations, with $\Delta = T_f/N_h$ and $F$ the averaged rates:

$$
y_b - y_a - \tfrac{\Delta}{6}\left( F_a + 4F_m + F_b \right) = 0, \qquad
y_m - \tfrac12 (y_a + y_b) - \tfrac{\Delta}{8}\left( F_a - F_b \right) = 0 .
$$

`intervals` is $N_h$, a multiple of $K - 1$.

| Unknown | Number |
|---|---|
| the states $(p/p_0, f, g, h, k, m/m_0)$ | 6 a point |
| the costates at the nodes, unit vectors moved by stereographic coordinates | 4 a node |
| the thrust fraction, where free | 1, or 1 a node |
| the duration | 1 |

Two problems are offered:

- **The fastest** (`duration=0`): the least $T_f$ at the model's fraction.
- **The least propellant** for a given duration: the largest final mass, with the fraction free, one for the
  transfer or one a node, within `fraction_min` and `fraction_max` (0.05 and 0.95).

The target is the semi-major axis, the eccentricity and the inclination, each given, free or in a range. The node
and the argument of perigee may be given, and may drift at the target's own J2 rates. The phase along the orbit is
always free. The plane is held as $h^2 + k^2 = \tan^2\tfrac{i}{2}$ where the node is free and as $h$ and $k$ where
it is given; a circular target as $f = g = 0$. The tolerances are 1 m, 1e-6 and 1e-6 rad; the collocation's
equations are met to 1e-10 in the scaled state.

Path constraints bound the perigee's and the apogee's radius, $a$, $e$ and $i$ at every point of the mesh, or at
places of their own, with rounds that add places where a bound is left between them (`place_rounds`).

**The solve.** The Jacobian and the Hessian of the Lagrangian are exact: each point's rates are evaluated in nested
dual numbers over its state, costates, fraction and time, and chained into the sparse matrices. They go to
[LUNOPT](https://github.com/luna-space/lunopt)'s sparse SQP ([problems](problems.md#the-solver) has its convergence
test and stop reasons). The points are evaluated on threads, or on a GPU.

**The mesh.** The method is of fourth order. `collocated_transfer` keeps the mesh it is given. To judge it, compare
the last state with `law_end`, which propagates the same law with an error-controlled integrator. luneor makes this
comparison and refines the mesh until the two agree.

**Sensitivity.** With `sensitivity=True` the optimum's partials to the start's state, the mass and the thrust are
solved from the optimality system at the answer.

## The first guess

Edelbaum's transfer between circles of radii $a_0$ and $a_1$, with speeds $v_0$ and $v_1$ and a plane change
$\Delta i$:

$$
\Delta v_E = \sqrt{v_0^2 + v_1^2 - 2 v_0 v_1 \cos\left(\tfrac{\pi}{2}\Delta i\right)}, \qquad
\tan\beta_0 = \frac{\sin\left(\tfrac{\pi}{2}\Delta i\right)}{v_0/v_1 - \cos\left(\tfrac{\pi}{2}\Delta i\right)} .
$$

The costates of $(h, k)$ are along the node's direction, with the size $4\tan\beta_0/(1+\tan^2\tfrac{i}{2})$ that
gives the yaw $\beta_0$ at the nodes. Those of $(f, g)$ are along the change of eccentricity that the target asks
for, whose cost is estimated as $0.65\, v\, \lvert\Delta(f,g)\rvert$. The costate of $\ln p$ is `gauge`: $+1$ to
raise the orbit, $-1$ to lower it. The duration is the rocket equation's for the two costs together, divided by the
fraction and by the share of light at the start. The law is then propagated in the averaged dynamics, which gives
the states.

## Mean and osculating elements

The averaged state is a mean over time. `coasting_mean` takes the mean of an osculating state in any dynamics. The
state is flown a revolution back and a revolution on, without thrust, and $(p, f, g, h, k)$ is averaged with a
triangular weight, largest at the epoch and zero at the ends. `coasting_state` is the inverse: the osculating state,
at a given true longitude, whose mean is given, by the fixed point $y \leftarrow y + (\bar y^* - \bar y(y))$, until
the change is below 1e-10. `averaged_start` is the analytical alternative for near-circular orbits, from the
first-order J2 theory of Eckstein and Ustinov.

The elements are in the transfer's frame: $z$ along the Earth's celestial intermediate pole at the start, $x$ along
ICRF's $x$ projected onto that equator (`equator_axes`). The frame does not turn with time.

## The law in the full dynamics

**Flown.** `fly_transfer` integrates the osculating state in a model's own dynamics, with the thrust along $\hat u$
of the osculating elements. With `switch='design'` the engine follows the design's threshold, and the mass is the
design's. With `switch='engine'` it is a true on-off switch: on where the argument of latitude $u$ satisfies
$\cos^2 u \ge \cos^2(\pi\varphi/2)$ and, with eclipses, where the model's conical shadow leaves at least
`light_threshold` (one half) of the Sun. The model then needs a radiation pressure term with the body among its
occulters. The flight's mean at each revolution is compared with the averaged arc.

**Solved again.** `full_shooting` finds the fastest transfer in the full dynamics by multiple shooting:

- The unknowns are the costates' nodes, the duration, and the osculating equinoctial elements and the mass at the
  boundaries between segments, a day apart by default.
- Each segment is flown with exact switches, in pieces from one edge to the next. The state's jumps in rate at the
  edges are carried in the partials.
- The segments' ends match within 1e-8 ($p$ and the mass relative to the start's). The target is held on the
  coasting mean of the last state.
- The Hessian is a limited-memory BFGS update: the flights have no second derivatives.
- `stages` approaches the target in steps, where the first guess arrives far from it. Each step meets its rows
  without the objective, and the optimisation starts from the last one.

`design_law` gives the design as a thrust law for an arc of a trajectory, to fly or to solve as [a
problem](problems.md). `hybrid_transfer` and `joint_transfer` fly the first stretch (seven days by default) in the
full dynamics and average the rest.

## The attitude along the transfer

The thrust is along the body's $+Z$, and the solar array turns about the body's $Y$. With the Sun along $\hat s$ the
array collects the share

$$
P = \nu \sqrt{1 - (\hat s \cdot \hat Y)^2} .
$$

With $+Z$ on the law one freedom is left, the turn about the thrust. $\hat Y$ along $\hat u \times \hat s$ collects
all the power; this yaw steering turns fast where the thrust passes near the Sun's line, and there the body's limits
hold it back.

`attitude_over_revolution` solves one revolution of the mean orbit, and `attitudes_along` does so at the points of a
transfer. The unknowns are the quaternion $q$, the body's rates $\omega$ and its accelerations $\alpha$ at the
points of $M$ intervals in the eccentric longitude:

$$
\dot q = \tfrac12\, q \otimes (0, \omega), \qquad \dot\omega = \alpha, \qquad
\lvert\omega_i\rvert \le \omega_{\max}, \quad \lvert\alpha_i\rvert \le \alpha_{\max} .
$$

- The objective is the mean power lost over the revolution, with two small terms that smooth the accelerations
  (`slewing`, `jerk`).
- The equations are Hermite-Simpson's, with $\alpha$ linear over an interval. The revolution is periodic.
- $+Z$ is on the law at the mesh points where the thrust's weight is one half or more, and within a small `cone` at
  the midpoints. On coasts it is free. Between the two it is released smoothly.
- The limits are 0.5 deg/s and 0.01 deg/s² on each axis by default. They are limits on the motion: torques and
  inertia are not modelled.
- LUNOPT solves it, with the exact Hessian.

**When a law cannot be followed.** From one mesh point that holds the law to the next, along an arc or across a
coast, the law's direction turns by an angle in a time. With both axes across $+Z$ at their limit the body turns it
at $\sqrt2\,\omega_{\max}$ at most. Where the law asks more, no attitude exists, and the revolution is answered at
once: `refused`, its stop `infeasible`, with what was asked and where (`demand_rate`, `demand_time`,
`demand_coast`).

`attitude_transfer` solves the transfer and the attitudes together. The transfer-average power lost, times `weight`,
joins the transfer's objective. The costates stay the controls, so the body's limits change the law where it cannot
be followed.

## About the Moon

With `AveragedBodies(center='moon')` the same equations hold about the Moon. `mu`, `j2`, `j3` and `radius` are then
the Moon's, and the Earth and the Sun pull. The frame is the Moon's equator at the epoch, from `moon_equator_axes`.
A spiral down needs `gauge=-1`.

Switching the engine on leaves the orbit an eccentricity of about $2T/(m\, g_r)$, with $g_r$ the local gravity, that
the averaged state does not hold. For 0.1 mm/s² it is 2.4e-5 at 500 km above the Earth, and 9e-3 at a radius of
15000 km about the Moon. On a polar orbit about the Moon the Earth's pull then makes it grow. The averaged design is
a good first guess where this number is about 5e-3 or less at the start.

## Accuracy

Against closed forms, and against the same law flown in the full dynamics:

| Check | Result |
|---|---|
| Raise from 500 km to 1000 km, no plane change: $\Delta v$ against $v_0 - v_1$ | within 1e-6, relative |
| The same with 0.1 degrees: the plane change's cost over Edelbaum's | 0.8113; the small-angle limit is $8/\pi^2 = 0.8106$ |
| The same with 5 degrees: $\Delta v$ | 1044.01 m/s, 1.3 % below Edelbaum's 1057.66 m/s |
| The collocation's end against its law propagated, 10, 20 and 40 intervals | 0.11 m, 6.9 mm, 0.45 mm in $a$ |
| Ten days of thrust with J2: averaged less flown | 5e-4 or less of the change in $a$, 6.6e-4 of the node's drift |
| GTO to GEO with J2 (79 days): the flight's mean against the design at each revolution | 8.3 km in $a$, 1e-4 in $e$, 0.003 degrees in $i$ |
| J3 and drag, five days' coast at 500 km | drag's decay within 0.6 % |
| The Sun and the Moon, a GTO's coast of 30 days | within 1.2 % of their effect on $i$, 0.05 % on $e$ |
| The Sun's and the Moon's directions against JPL's DE432s, 2026 to 2028 | 0.01 and 0.07 degrees |
| The shadow's share of a revolution against the cylinder's, 256 points | 1e-3; 1.5e-2 within 2 degrees of grazing |

The optimum is below Edelbaum's $\Delta v$ because his yaw is constant over each half revolution, and the optimal
law varies it.

## Limits

- Averaging is of first order. J2's second-order rates and the short-period terms are left out. The flight's mean
  elements drift from the design by a few parts in $10^4$ of the change.
- The design has no phase along the orbit: it does not say where in the last revolution it arrives. The thrust's own
  short-period terms are left in the orbit when the engine stops. At GEO, with 300 mN on a tonne, they are
  of the order of 100 km in $a$.
- The thrust and the specific impulse are constant. Power is not modelled.
- Tesseral harmonics and radiation pressure are not averaged. They are in the flight and in `full_shooting`, where
  the model has them.
- The design's shadow is a cylinder with a smooth edge. Within about 2 degrees of grazing its share is uncertain.
- `full_shooting` finds the fastest transfer alone, at one fraction with the arcs at the nodes. Its $\varphi$ is a
  share of the angle, the design's a share of the time: the same on a circle only.
- An eccentric target with its argument of perigee free, from a circular start, has a circle of equal optima under
  J2, and the solve does not settle. Give the argument of perigee.
- The answers are local optima. A law with too few nodes to turn round the Sun's line does not converge: give it
  more.

## References

- T. N. Edelbaum, "Propulsion requirements for controllable satellites", *ARS Journal* 31, 1961.
- G. Kreisselmeier and R. Steinhauser, "Systematic control design by optimizing a vector performance index", *IFAC
  Symposium on Computer Aided Design of Control Systems*, Zurich, 1979.
- O. Montenbruck and E. Gill, *Satellite Orbits: Models, Methods and Applications*, Springer, 2000.
- S. Spiridonova, M. Kirschner and U. Hugentobler, "Precise mean orbital elements determination for LEO monitoring
  and maintenance", *24th International Symposium on Space Flight Dynamics*, 2014 (the theory of Eckstein and
  Ustinov).
- M. J. H. Walker, B. Ireland and J. Owens, "A set of modified equinoctial orbit elements", *Celestial Mechanics*
  36, 1985.
