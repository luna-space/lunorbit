# Orbits

This page gives the formulas behind `lunorbit.orbits`: a state's elements, the anomalies, J2's secular rates,
sun-synchronous and repeating orbits, mean elements, Lambert's problem, porkchop tables and the patched conic. The
[guide](../guide/orbits.md) shows how to call them, the [API reference](../api/orbits.md) lists them, and
[the trajectory's page](../reference/trajectory.md) has the orbits a document can name.

Units are km, km/s, rad and s. $\mu$ is the centre's gravitational parameter [km³/s²], given by the caller:
`lunorbit.orbits` knows no universe. Everything here is a two-body conic, or a conic with J2's first-order effect; a
flight in a force model is another matter ([forces](forces.md)).

## States and elements

`elements(state, mu, form)` and `state(elements, mu, form)` take one row of six numbers, or many rows. The three forms:

| Form | Six numbers | Regular at |
|---|---|---|
| `keplerian` | $a, e, i, \Omega, \omega, \nu$ | neither a circle nor an equatorial orbit |
| `circular` | $a,\ e_x = e\cos\omega,\ e_y = e\sin\omega,\ i, \Omega,\ u = \omega + \nu$ | a circle |
| `equinoctial` | $p, f, g, h, k, L$ (modified equinoctial) | a circle, $i = 0$, a parabola |

The reference plane is the x-y plane of the state's axes, and the node is counted from their x axis. Angles are given
back within $(-\pi, \pi]$, the inclination within $[0, \pi]$; any number of turns is accepted in. A hyperbola has
$a < 0$ and $e > 1$.

**Circular and keplerian.** With $\mathbf h = \mathbf r \times \mathbf v$ and
$\mathbf e = (\mathbf v \times \mathbf h)/\mu - \mathbf r/r$:

$$
\begin{aligned}
a &= \frac{1}{2/r - v^2/\mu}, & i &= \operatorname{atan2}\!\left(\sqrt{h_x^2 + h_y^2},\, h_z\right), &
\Omega &= \operatorname{atan2}(h_x, -h_y), \\
e_x &= \mathbf e \cdot \mathbf N, & e_y &= \mathbf e \cdot \mathbf Q, &
u &= \operatorname{atan2}(\mathbf r \cdot \mathbf Q,\ \mathbf r \cdot \mathbf N),
\end{aligned}
$$

$$
\mathbf N = (\cos\Omega, \sin\Omega, 0), \qquad
\mathbf Q = (-\cos i \sin\Omega,\ \cos i \cos\Omega,\ \sin i) .
$$

The keplerian form follows from these: $e = \sqrt{e_x^2 + e_y^2}$, $\omega = \operatorname{atan2}(e_y, e_x)$,
$\nu = u - \omega$. Back to a state, with $p = a\,(1 - e_x^2 - e_y^2)$:

$$
\mathbf r = \frac{p}{1 + e_x\cos u + e_y \sin u}\,(\cos u\,\mathbf N + \sin u\,\mathbf Q), \qquad
\mathbf v = \sqrt{\frac{\mu}{p}}\,\bigl(-(\sin u + e_y)\,\mathbf N + (\cos u + e_x)\,\mathbf Q\bigr) .
$$

**Modified equinoctial** (Walker, Ireland and Owens 1985). $h_x, h_y, h_z$ are the components of $\mathbf h$ as
above, $h$ and $k$ the elements:

$$
\begin{aligned}
p &= |\mathbf h|^2/\mu, & f &= e\cos(\omega + \Omega) = \mathbf e \cdot \hat{\mathbf f}, &
g &= e\sin(\omega + \Omega) = \mathbf e \cdot \hat{\mathbf g}, \\
h &= \tan\tfrac i2 \cos\Omega = \frac{-h_y}{|\mathbf h| + h_z}, &
k &= \tan\tfrac i2 \sin\Omega = \frac{h_x}{|\mathbf h| + h_z}, &
L &= \Omega + \omega + \nu = \operatorname{atan2}(\mathbf r \cdot \hat{\mathbf g},\ \mathbf r \cdot \hat{\mathbf f}),
\end{aligned}
$$

$$
\hat{\mathbf f} = \frac{1}{1 + h^2 + k^2}\begin{pmatrix} 1 + h^2 - k^2 \\ 2hk \\ -2k \end{pmatrix}, \qquad
\hat{\mathbf g} = \frac{1}{1 + h^2 + k^2}\begin{pmatrix} 2hk \\ 1 - h^2 + k^2 \\ 2h \end{pmatrix},
$$

and back, with $w = 1 + f\cos L + g\sin L$:

$$
\mathbf r = \frac pw\,(\cos L\,\hat{\mathbf f} + \sin L\,\hat{\mathbf g}), \qquad
\mathbf v = \sqrt{\frac{\mu}{p}}\,\bigl(-(g + \sin L)\,\hat{\mathbf f} + (f + \cos L)\,\hat{\mathbf g}\bigr) .
$$

**Singular cases.**

- On a circle the keplerian form gives $\omega = 0$ and $\nu = u$.
- On an equatorial orbit the node is whatever rounding makes of it. The state still reads back, as the other angles
  are counted from the same node.
- A state whose position and velocity are along one line
  ($|\mathbf r \times \mathbf v| \le 10^{-14}\, r v$) has no orbital plane and is refused.
- An exact parabola has no $a$: the `keplerian` and `circular` forms refuse it, `equinoctial` holds it.
- $i = 180°$ has no equinoctial elements and is refused.
- A true anomaly or a longitude beyond a hyperbola's asymptote is refused.

**Accuracy.** Against CSPICE's `conics` and `oscelt` on ellipses and hyperbolas, near-circular, near-equatorial and
retrograde orbits among them, states and round trips agree to $10^{-13}$ of their size. Elements agree to $10^{-12}$,
the node's error weighed by $\sin i$ and the perigee's by $e \sin i$.

`rtn_axes(state)` gives the radial, transverse and normal axes $\mathbf R = \mathbf r/r$,
$\mathbf N = \mathbf r \times \mathbf v/|\mathbf r \times \mathbf v|$, $\mathbf T = \mathbf N \times \mathbf R$.
`rtn(state, reference)` is the difference of two states along the reference's axes. The velocity part is the
difference of the inertial velocities, without the rotation of the axes.

## Orbits in a document

A document's orbit is keplerian, cartesian or by its hyperbola's asymptote (`KeplerianOrbit`, `CartesianOrbit`,
`AsymptoteOrbit`), about a body and along named axes. The asymptote's form has the periapsis radius $r_p$, the excess
speed $v_\infty$, the asymptote's direction $\hat{\mathbf S}$ and the B-plane angle $\theta$:

$$
e = 1 + \frac{r_p v_\infty^2}{\mu}, \qquad
\hat{\mathbf T} = \frac{\hat{\mathbf S} \times \hat{\mathbf z}}{|\hat{\mathbf S} \times \hat{\mathbf z}|}, \qquad
\hat{\mathbf R} = \hat{\mathbf S} \times \hat{\mathbf T}, \qquad
\hat{\mathbf B} = \cos\theta\,\hat{\mathbf T} + \sin\theta\,\hat{\mathbf R},
$$

with $\hat{\mathbf z}$ the pole of the axes.

## Kepler's equation

`anomaly(value, e, of, to)` turns one of the anomalies `true`, `eccentric` and `mean` into another. Beyond $e = 1$ the
eccentric anomaly is the hyperbolic anomaly $H$.

$$
M = E - e\sin E, \qquad E = \operatorname{atan2}\!\left(\sqrt{1 - e^2}\,\sin\nu,\ e + \cos\nu\right), \qquad
\nu = \operatorname{atan2}\!\left(\sqrt{1 - e^2}\,\sin E,\ \cos E - e\right),
$$

$$
M = e\sinh H - H, \qquad \tanh\frac H2 = \sqrt{\frac{e - 1}{e + 1}}\,\tan\frac\nu2 .
$$

Kepler's equation is solved for $|M|$ by Newton's method inside an interval that holds the root. A step that leaves the
interval is replaced by its middle, and the iteration ends at a step of $2 \cdot 10^{-16} \max(1, |x|)$, the rounding.

- Ellipse: $E \in [M, \min(M + e, \pi)]$, starting from $M + e\sin M$.
- Hyperbola: $\sinh H \in [M/e,\ M/(e - 1)]$, starting from the upper end, from where every step stays above the root.

An ellipse's anomalies are given back within $(-\pi, \pi]$. The parabola, $e = 1$, is refused. Against values computed
with mpmath the anomalies agree to $10^{-12}$, weighed by $\sqrt{|1 - e|}$.

The closed forms beside it: `period` $= 2\pi\sqrt{a^3/\mu}$, `mean_motion` $= \sqrt{\mu/|a|^3}$ and `apsides`
$= a\,(1 \mp e)$, with an infinite apoapsis for a hyperbola.

## J2's secular rates

`secular_rates(a, e, i, mu=, j2=, radius=)` gives the first-order rates of an ellipse's node, argument of perigee and
mean anomaly. `j2` is the unnormalised coefficient, $R$ the field's reference radius. With $n = \sqrt{\mu/a^3}$,
$p = a\,(1 - e^2)$ and $\kappa = J_2\,(R/p)^2$:

$$
\begin{aligned}
\dot\Omega &= -\tfrac32\, n \kappa \cos i, \\
\dot\omega &= \tfrac34\, n \kappa\,(5\cos^2 i - 1), \\
\dot M &= n\left(1 + \tfrac34\, \kappa \sqrt{1 - e^2}\,(3\cos^2 i - 1)\right) .
\end{aligned}
$$

The elements are mean elements: an osculating $a$ in a low orbit is off its mean by kilometres, and $n$ with it. What
is left out is of the second order in J2. Over a day of an orbit of $a$ = 7200 km, $e$ = 0.02 and $i$ = 30° flown with
J2 alone, the angles leave these rates by 2 to 8 · 10⁻⁴ rad.

## Sun-synchronous and repeating orbits

**The inclination.** The node's rate above, solved for the inclination at a rate $\dot\Omega_s$
(`sun_synchronous_inclination`):

$$
\cos i = -\frac{2\,\dot\Omega_s}{3\,n\kappa}, \qquad
a \le \left(\frac{3\sqrt\mu\, J_2 R^2}{2\,|\dot\Omega_s|\,(1 - e^2)^2}\right)^{2/7} .
$$

Beyond that semi-major axis, 12 353 km for a circle about the Earth, no inclination has the rate.

**The mean Sun.** $\dot\Omega_s$ is by default `MEAN_SUN`, the Earth's rotation less a turn a day: 0.9856123° a day. The
rotation, `EARTH_ROTATION`, is the rate of the Earth rotation angle, $2\pi \cdot 1.00273781191135448$ rad in a day of
UT1. Mean solar
time is UT1, so a node that moves at this rate in axes that do not rotate keeps its mean local time. The value in many
textbooks, 360° in a tropical year or 0.9856474° a day, is the Sun's rate from the moving equinox. It is 0.0128° a year
faster, 3 s of local time.

**The repeat.** A ground track closes after $N$ nodal periods in $D$ nodal days, the turns of the Earth under the
orbit's plane, when

$$
N\,(\omega_\oplus - \dot\Omega) = D\,(\dot\omega + \dot M) .
$$

`repeating_axis` solves it for $a$ by a fixed point on the mean motion $n$, the rates' J2 parts taken at the last $a$.
Each step gains a factor of the order of J2, and the iteration ends at the rounding. Without an inclination the
sun-synchronous one of each $a$ is taken, and the nodal days are then mean solar days.

**Local time.** With the direction's longitude $\lambda$ in ITRF, from the universe's Earth orientation:

$$
t_{\mathrm{mean}} = \mathrm{UT1} + \frac{\lambda}{15°/\mathrm h}, \qquad
t_{\mathrm{apparent}} = 12\ \mathrm h + \frac{\lambda - \lambda_\odot}{15°/\mathrm h} ,
$$

$\lambda_\odot$ the longitude of the Sun's geometric direction. `node_at` is the inverse, in closed form: the one
direction of the plane that lies over that longitude.

**The orbit.** `sun_synchronous` puts these together. What is asked is the mean orbit's, and the elements given are
osculating, by the terms of the next section. Where the universe's Earth has no J2 of its own, as with a field of
harmonics, it is $1.082626 \cdot 10^{-3}$.

**How long it holds.** In J2 alone, where the rates leave out the second order, the node of an orbit at 500 km moves
6 s of local time in 30 days and the track of 227 revolutions closes 0.8 km from itself after 15 days. In a field to
degree 8 with the Sun and the Moon the node moves 11 s in 15 days and the track closes within 10 km. Sentinel-2's 143
revolutions in 10 days give 786.1 km above the equator's radius, the published mean height 786 km. The apparent local
time agrees with one computed from CSPICE's Sun and ERFA's rotation within a millisecond of time, the mean one with the
IERS's UT1 within 2 µs.

## Mean elements

`mean_elements(state, mu, j2=, radius=)` removes J2's short-period terms from a state, after the theory of Ustinov
(1967) and Eckstein and Hechler (1970), in the simplified form of Spiridonova, Kirschner and Hugentobler (2014).
`osculating_state` is the inverse. The elements are regular on a circle:

$$
a, \qquad l = e\cos\omega, \qquad h = e\sin\omega, \qquad i, \qquad \Omega, \qquad \lambda = \omega + M ,
$$

in the order `a`, `ex`, `ey`, `i`, `raan` and the mean argument of latitude. With the mean elements on the right, and

$$
\varepsilon = J_2\left(\frac Ra\right)^2, \quad \beta = \sin i, \quad c = \cos i, \quad
\lambda' = 1 + \tfrac32\,\varepsilon\,(3 - 4\beta^2), \quad K = \frac{3\varepsilon}{2\lambda'} ,
$$

the osculating elements are the mean ones plus

$$
\begin{aligned}
\Delta a ={}& K a\left[(2 - \tfrac72\beta^2)\, l\cos\lambda + (2 - \tfrac52\beta^2)\, h\sin\lambda
  + \beta^2\cos 2\lambda + \tfrac72\beta^2 (l\cos 3\lambda + h\sin 3\lambda)\right] \\
 & + \tfrac34\, a\,\varepsilon^2\beta^2\left[7(2 - 3\beta^2)\cos 2\lambda + \beta^2\cos 4\lambda\right], \\
\Delta l ={}& K\left[(1 - \tfrac54\beta^2)\cos\lambda + \tfrac12(3 - 5\beta^2)\, l\cos 2\lambda
  + (2 - \tfrac32\beta^2)\, h\sin 2\lambda + \tfrac7{12}\beta^2\cos 3\lambda
  + \tfrac{17}8\beta^2 (l\cos 4\lambda + h\sin 4\lambda)\right], \\
\Delta h ={}& K\left[(1 - \tfrac74\beta^2)\sin\lambda + (1 - 3\beta^2)\, l\sin 2\lambda
  + (-\tfrac32 + 2\beta^2)\, h\cos 2\lambda + \tfrac7{12}\beta^2\sin 3\lambda
  + \tfrac{17}8\beta^2 (l\sin 4\lambda - h\cos 4\lambda)\right], \\
\Delta i ={}& \tfrac12 K\beta c\left[-l\cos\lambda + h\sin\lambda + \cos 2\lambda
  + \tfrac73 (l\cos 3\lambda + h\sin 3\lambda)\right], \\
\Delta\Omega ={}& -K c\left[\tfrac72\, l\sin\lambda - \tfrac52\, h\cos\lambda - \tfrac12\sin 2\lambda
  - \tfrac76\, l\sin 3\lambda + \tfrac76\, h\cos 3\lambda\right], \\
\Delta\lambda ={}& K\left[(7 - \tfrac{77}8\beta^2)\, l\sin\lambda + (-6 + \tfrac{55}8\beta^2)\, h\cos\lambda
  + (-\tfrac12 + \tfrac54\beta^2)\sin 2\lambda
  + (-\tfrac76 + \tfrac{77}{24}\beta^2)(l\sin 3\lambda - h\cos 3\lambda)\right] .
\end{aligned}
$$

The mean elements of a state are the fixed point of $m = \mathrm{osc} - \Delta(m)$, taken with five steps; each gains a
factor of the order of J2.

Two terms differ from the 2014 paper's print: $\lambda'$ has $\beta^2$, and $c$ is $\cos i$ and not
$\sqrt{1 - \beta^2}$, which has the wrong sign on a retrograde orbit. Both agree with the first-order terms of
Kozai (1959).

Between $\lambda$ and the argument of latitude $u$ stands the eccentric argument of latitude $F$, so that the perigee is
never needed on its own. With $b = 1/\bigl(1 + \sqrt{1 - l^2 - h^2}\bigr)$:

$$
\begin{aligned}
\lambda &= F - l\sin F + h\cos F, \\
\tfrac ra \cos u &= (1 - b h^2)\cos F + b\,h l\sin F - l, \\
\tfrac ra \sin u &= (1 - b l^2)\sin F + b\,h l\cos F - h .
\end{aligned}
$$

$F$ is found by six Newton steps, enough up to $e \approx 0.1$.

**Order.** The terms are those of the first order in J2 with the products $e J_2$, and those of $J_2^2$ in $a$ alone.
The theory takes $e$ to be of the order of J2: it is for near-circular orbits.

**Axes.** The state's x-y plane must be the equator J2 is about. For the Earth that is the equator of date. For a
universe's dynamics with the `zonal_j2` force it is ICRF's x-y plane, as that force's pole is ICRF's z.

**Accuracy**, on a day's flights with J2 alone at 500 and 800 km, inclinations of 51.6°, 87.4° and 97.4° and
$e \approx 0.001$:

| | Over the day |
|---|---|
| Osculating $a$, peak to peak | 11 to 19 km |
| Mean $a$, peak to peak | at most 0.28 m |
| Mean $i$ | at most $3.7 \cdot 10^{-7}$ rad |
| Mean $(l, h)$ | at most $8.3 \cdot 10^{-6}$ |
| Mean $\Omega$ and $\lambda$, off a straight line | at most $7.9 \cdot 10^{-7}$ and $2.1 \cdot 10^{-6}$ rad |
| Mean $a$ against its numerical average over a nodal period | at most 3.8 cm |
| State to mean elements and back | below $10^{-9}$ km |

In a real gravity field the short-period terms of the other harmonics stay in these elements: Spiridonova et al. report
hundreds of metres in $a$. `lunorbit.model.mean_elements` averages a flight numerically over a nodal period instead, in
whatever dynamics it is flown.

## Lambert's problem

`lambert(r1, r2, tof, mu, revolutions=, path=, prograde=)` finds the velocities at both ends of the conic from
$\mathbf r_1$ to $\mathbf r_2$ in the time of flight $t$, by the method of Izzo (2015). `lambert_solutions` gives every
solution up to a number of revolutions.

**The equation.** With the chord $c = |\mathbf r_2 - \mathbf r_1|$ and $s = (r_1 + r_2 + c)/2$:

$$
\lambda = \pm\sqrt{1 - c/s}, \qquad T = \sqrt{\frac{2\mu}{s^3}}\; t, \qquad y = \sqrt{1 - \lambda^2(1 - x^2)} .
$$

$\lambda$ is negative where the transfer angle is above $\pi$. Which of the two ways round is meant is said by
`prograde`: the angular momentum has a positive z component in the axes of the positions (`True`) or a negative one.
The unknown $x$ is Lancaster and Blanchard's: $1 - x^2 = s/(2a)$, so $|x| < 1$ is an ellipse, $x = 1$ the parabola and
$x > 1$ a hyperbola.

**The time of flight.** Away from the parabola by Lagrange's form, here for an ellipse with $M$ full revolutions
(a hyperbola's has the hyperbolic functions):

$$
T(x) = \frac{(\alpha - \sin\alpha) - (\beta - \sin\beta) + 2\pi M}{2\,(1 - x^2)^{3/2}}, \qquad
\alpha = 2\arccos x, \quad \beta = 2\arcsin\!\left(\lambda\sqrt{1 - x^2}\right) .
$$

Lagrange's form loses digits near the parabola. Within $|x - 1| < 0.05$ it is replaced by Battin's series:

$$
\eta = y - \lambda x, \quad S_1 = \tfrac12(1 - \lambda - x\eta), \quad
Q = \tfrac43\; {}_2F_1\!\left(3, 1; \tfrac52; S_1\right), \quad
T = \tfrac12\left(\eta^3 Q + 4\lambda\eta\right) + \frac{\pi M}{(1 - x^2)^{3/2}} .
$$

**The iteration.** $T(x) = T$ is solved by Householder's third-order step, with $\delta = T(x) - T$:

$$
x \leftarrow x - \delta\, \frac{T'^2 - \delta\, T''/2}{T'\,(T'^2 - \delta\, T'') + T'''\,\delta^2/6},
$$

$$
\begin{aligned}
(1 - x^2)\,T' &= 3Tx - 2 + 2\lambda^3 x/y, \\
(1 - x^2)\,T'' &= 3T + 5xT' + 2(1 - \lambda^2)\lambda^3/y^3, \\
(1 - x^2)\,T''' &= 7xT'' + 8T' - 6(1 - \lambda^2)\lambda^5 x/y^5 .
\end{aligned}
$$

These are $0/0$ at the parabola: within $10^{-4}$ of it a direct transfer takes Newton's step on the series' own slope.
Every iterate stays in the interval its root is in, and a step that leaves the interval is replaced by its middle. The
iteration ends at a step below $10^{-13}\max(1, |x|)$, or at the rounding of $T$.

The first guesses, with $T_{00} = \arccos\lambda + \lambda\sqrt{1 - \lambda^2}$ (the time at $x = 0$) and
$T_1 = \tfrac23(1 - \lambda^3)$ (the parabola's):

$$
x_0 = \begin{cases}
(T_{00}/T)^{2/3} - 1 & T \ge T_{00} \\[2pt]
(T/T_{00})^{\ln 2/\ln(T_1/T_{00})} - 1 & T_1 \le T < T_{00} \\[2pt]
\dfrac{5}{2}\,\dfrac{T_1\,(T_1 - T)}{T\,(1 - \lambda^5)} + 1 & T < T_1
\end{cases}
$$

**Full revolutions.** For $M \ge 1$ the time has a least value $T_{\min}(M)$ in $-1 < x < 1$, found by Halley's method
from $x = 0$. Below it there is no transfer with $M$ revolutions. Above it there are two: `path="low"` is the root below
the least time's $x$, `path="high"` the root above it. Their first guesses are $(q - 1)/(q + 1)$ with
$q = \bigl((M + 1)\pi/(8T)\bigr)^{2/3}$ for the low and $q = \bigl(8T/(M\pi)\bigr)^{2/3}$ for the high path.

**The velocities.** With $\gamma = \sqrt{\mu s/2}$, $\rho = (r_1 - r_2)/c$ and $\sigma = \sqrt{1 - \rho^2}$, the radial
and transverse components are

$$
v_{r1} = \frac{\gamma}{r_1}\bigl[(\lambda y - x) - \rho(\lambda y + x)\bigr], \quad
v_{r2} = -\frac{\gamma}{r_2}\bigl[(\lambda y - x) + \rho(\lambda y + x)\bigr], \quad
v_{t1,2} = \frac{\gamma\sigma}{r_{1,2}}\,(y + \lambda x) .
$$

**What has no answer.** Positions along one line (0 or 180° apart: the plane is not defined), a position at the centre
and a time or $\mu$ that is not positive. One problem without a solution is an `Error`; among many its row is NaN. Many
problems are solved on `threads`, with the same bits for any number of them.

**Accuracy.**

- Two states of one conic by CSPICE, up to four revolutions and in both senses: the velocities to $10^{-9}$.
- Curtis's Example 5.2 and Vallado's Example 7-5: to the digits printed, $5 \cdot 10^{-5}$ and $2 \cdot 10^{-5}$ km/s.
- 400 000 random problems with up to three revolutions, 1 254 828 solutions: all solved, in 3.03 iterations on average
  and 8 at most. Each solution was flown in quadruple precision and its miss at $\mathbf r_2$ written as a relative
  error of $\mathbf v_1$: the median is $2 \cdot 10^{-16}$, 99.9 % are within $4 \cdot 10^{-13}$ and the worst is
  $3.6 \cdot 10^{-11}$.
- With the positions nearly along one line the plane itself keeps fewer digits: 99.9 % within $7 \cdot 10^{-9}$, the
  worst $3.4 \cdot 10^{-8}$.

## Porkchop tables

`porkchop(universe, departure, arrival, departures, arrivals, center="Sun")` solves the direct Lambert problem (no full
revolution) for every pair of epochs, between the two bodies' centres from the universe's ephemerides, about `center`
with its gravitational parameter. The time of flight is the difference of the epochs in TDB. With $\mathbf v_1$ and
$\mathbf v_2$ the conic's velocities:

$$
\mathbf v_{\mathrm{dep}} = \mathbf v_1 - \mathbf v_{\mathrm{body\,1}}, \quad
C_3 = |\mathbf v_{\mathrm{dep}}|^2, \quad
\mathbf v_{\mathrm{arr}} = \mathbf v_2 - \mathbf v_{\mathrm{body\,2}}, \quad
v_\infty = |\mathbf v_{\mathrm{arr}}| ,
$$

in ICRF axes. A cell is NaN where the arrival is not after the departure or the conic does not exist. Neither body's
own gravity is in the conic, nor is any perturbation: a table is for choosing dates.

## The patched conic

`patched_conic(mu_primary, mu_secondary, distance, departure_radius, arrival_radius)` is the textbook's planar transfer
from a circle about one body to a circle about another (Bate, Mueller and White 1971, chapter 7). The secondary moves on
a circle of radius $d$ about a fixed primary, at $n = \sqrt{(\mu_1 + \mu_2)/d^3}$. Its sphere of influence
(`sphere_of_influence`) has the radius

$$
r_s = d\left(\frac{\mu_2}{\mu_1}\right)^{2/5} .
$$

**The outer leg** starts at its perigee $r_0$ with the speed $v_0$: $p = r_0^2 v_0^2/\mu_1$ and $e = p/r_0 - 1$. It
crosses the sphere at $(d - r_s\cos\lambda_1,\ r_s\sin\lambda_1)$, where $\lambda_1$ is the angle at the secondary from
its line to the primary.

**The inner leg.** With $\mathbf w$ the velocity at the crossing relative to the secondary and $h_m$ its angular
momentum about it, the hyperbola has

$$
\mathcal E = \frac{w^2}{2} - \frac{\mu_2}{r_s}, \qquad
e_m = \sqrt{1 + \frac{2\mathcal E h_m^2}{\mu_2^2}}, \qquad
r_p = \frac{h_m^2}{\mu_2\,(1 + e_m)}, \qquad v_\infty = \sqrt{2\mathcal E} .
$$

**The search.** For a departure speed, the crossing angles whose $r_p$ is the arrival's radius are found on a grid and
refined by the Illinois method; of several the one that reaches the sphere soonest is taken. The departure speed runs
from the ellipse that just reaches the sphere to 1.2 times the escape speed. With `time_of_flight` the speed that gives
this time is solved for. Without it the slowest transfer is taken, which is the one of least departure Δv. A time the
transfer cannot have is a `ValueError` that says which times it can.

The two burns are tangential, from and to circles:

$$
\Delta v_1 = v_0 - \sqrt{\frac{\mu_1}{r_0}}, \qquad
\Delta v_2 = \sqrt{v_\infty^2 + \frac{2\mu_2}{r_f}} - \sqrt{\frac{\mu_2}{r_f}} .
$$

**How good a guess it is.** From 167 km above the Earth to 100 km above the Moon it gives 3.1343 and 0.7854 km/s in
4.70 days. The optimum of the same transfer in the circular restricted three-body problem, published by de Almeida
Junior et al. (2021), is 3.1346 and 0.8123 km/s in 4.55 days. [The three-body page](three-body.md) closes it there.

## Limits

- Elements are osculating and about one body. A mean is given only by the functions named for it.
- The parabola has elements in the equinoctial form only, and no anomalies.
- `secular_rates` is of the first order in J2. It has no other harmonic, no drag and no third body, and neither have
  the sun-synchronous and the repeating orbits made from it. Frozen orbits, which need J3, are not among them.
- `mean_elements` needs $0 < J_2 < 0.1$, an ellipse of small eccentricity and the right equator, and removes J2's
  terms alone.
- A Lambert conic has no perturbations and no answer for positions exactly 180° apart. Close to 180° its plane is
  ill-defined and may tip far out of the bodies' orbits.
- A porkchop table has no escape or capture legs, no parking orbit, no flybys and no full revolutions.
- The patched conic is planar, with circular orbits of the two bodies, tangential burns and a jump of the dynamics at
  the sphere of influence. It is a first guess to be closed in a force model.

## References

- R. R. Bate, D. D. Mueller, J. E. White, *Fundamentals of Astrodynamics*, Dover, 1971.
- R. H. Battin, *An Introduction to the Mathematics and Methods of Astrodynamics*, AIAA Education Series, revised
  edition, 1999.
- H. D. Curtis, *Orbital Mechanics for Engineering Students*, 3rd edition, Butterworth-Heinemann, 2014 (Example 5.2).
- A. K. de Almeida Junior, H. Johnston, C. Leake, D. Mortari, "Fast 2-impulse non-Keplerian orbit-transfer using the
  Theory of Functional Connections", *The European Physical Journal Plus* 136, 223, 2021.
- M. C. Eckstein, F. Hechler, *A reliable derivation of the perturbations due to any zonal and tesseral harmonics of the
  geopotential for nearly-circular satellite orbits*, ESRO SR-13, 1970.
- D. Izzo, "Revisiting Lambert's problem", *Celestial Mechanics and Dynamical Astronomy* 121, 1–15, 2015.
- Y. Kozai, "The motion of a close earth satellite", *The Astronomical Journal* 64, 367–377, 1959.
- E. R. Lancaster, R. C. Blanchard, *A unified form of Lambert's theorem*, NASA TN D-5368, 1969.
- N. Spiridonova, M. Kirschner, U. Hugentobler, "Precise mean orbital elements determination for LEO monitoring and
  maintenance", 24th International Symposium on Space Flight Dynamics, Laurel, Maryland, 2014.
- B. A. Ustinov, *Cosmic Research* 5, 159, 1967.
- D. A. Vallado, *Fundamentals of Astrodynamics and Applications*, 4th edition, Microcosm Press, 2013 (Example 7-5).
- M. J. H. Walker, B. Ireland, J. Owens, "A set of modified equinoctial orbit elements", *Celestial Mechanics* 36,
  409–419, 1985.
