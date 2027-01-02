# Passes, events, TLEs and orbit files

This page says how `lunorbit.products` computes a station's passes and pointing, orbit events, SGP4 and its fit, and
the CCSDS messages, and how `lunorbit.plan` computes manoeuvres. [The guide](../guide/products.md) shows the products at
work; their names are on [the products' page](../api/products.md) and [the planner's page](../api/plan.md), the run
files' keys in [the reference](../reference/README.md).

Units are km, km/s, s and rad. The speed of light is $c$ = 299 792.458 km/s. The Earth's orientation is the
universe's ([time and frames](time-and-frames.md)).

## Passes and pointing

**The station.** With the geodetic latitude $\varphi$, longitude $\lambda$ and height $h$ on the Earth's ellipsoid
($a$, $f$; WGS84 in the run files), $e^2 = f ( 2 - f )$ and $N = a / \sqrt{ 1 - e^2 \sin^2 \varphi }$, its place in
ITRF is

$$
r_s = \left( ( N + h ) \cos \varphi \cos \lambda , \; ( N + h ) \cos \varphi \sin \lambda , \;
( N ( 1 - e^2 ) + h ) \sin \varphi \right) .
$$

**The look angles.** With $\rho$ the line from the station to the spacecraft in ITRF, $\dot\rho$ its rate in the
rotating axes, and $E, N, U$ the station's east, north and up,

$$
A = \mathrm{atan2}( \rho \cdot E , \rho \cdot N ) , \qquad
\sin h_e = \frac{ \rho \cdot U }{ | \rho | } , \qquad \dot d = \frac{ \rho \cdot \dot\rho }{ | \rho | } .
$$

The azimuth $A$ runs from north towards east, $h_e$ is the elevation, and the range rate $\dot d$ is positive while the
spacecraft recedes.

**The light time** is a setting. `none` takes both ends at one instant. With `receive` the spacecraft is taken at
$t - \tau$, with `transmit` at $t + \tau$, the station at $t$:

$$
\tau = \left| r( t \mp \tau ) - r_s( t ) \right| / c ,
$$

in ICRF's axes about the Earth, iterated from $\tau = 0$ until it changes by no more than $10^{-15}$ s (at most 10
times). The range rate has the light time's own rate in it: it is $c \dot\tau$. The line of sight is turned to ITRF at
$t$. There is no refraction, and no aberration from the station's motion.

**The passes.** The mask is a constant elevation, or a horizon: straight lines in azimuth between given points, closed
through north. The elevation above the mask is sampled every `step` (10 s) within each segment of the orbit. The
segments of a flight, an estimate or a prediction are its stretches between two impulses, and its states are its own
steps' at every epoch; those of a message are the message's, interpolated by its own degree. Each
change of sign is refined by Brent's method to 1 ms: the rise and the set. The highest elevation and the least range
are zeros of their rates, found the same way and compared with the pass's ends. A pass that the orbit or the window
cuts has no rise, or no set; none is made up. Two segments that meet, at an impulse, are one stretch to a pass.

**The Doppler shift** is one way and of first order, for a carrier $f_0$:

$$
\Delta f = - f_0 \, \dot d / c .
$$

The pointing table of a run file has it where the station gives a `downlink_frequency`; in Python it is
`lunorbit.universe.doppler_shift`.

## Orbit events

`products.run_events` finds the events of an orbit ephemeris. Every function below is sampled every `step`
(10 s) and its zeros refined to 1 ms, never across a segment's end.

**Eclipses.** With $u$ the vector from the spacecraft to the Sun and $w$ that to the Earth's centre, the apparent radii
and the separation of the two discs are

$$
\alpha = \arcsin \frac{ R_S }{ | u | } , \qquad \beta = \arcsin \frac{ R_E }{ | w | } , \qquad
\gamma = \angle ( u, w ) .
$$

The penumbra begins and ends where $\gamma = \alpha + \beta$, the umbra where $\gamma = | \beta - \alpha |$.
$R_S$ is 695 700 km and $R_E$ is 6378.137 km: the Earth is a sphere without an atmosphere. The Sun's place is the
ephemerides' geometric one.

**Nodes.** A node is a zero of $z$ in ITRF, ascending where $z$ rises. With $\lambda$ the node's longitude and
$\lambda_S$ the Sun's, the apparent local solar time in hours is

$$
\mathrm{LST} = 12 + \frac{12}{\pi} ( \lambda - \lambda_S ) \pmod{24} ,
$$

and the angle of the Sun above the orbit's plane is $\arcsin( \hat s \cdot \hat h )$, with $\hat h$ along
$r \times v$. An orbit runs from one ascending node to the next. Each has its time in eclipse and in umbra and its
share in sunlight.

**The ground track** is the geodetic latitude, longitude and height on WGS84, by Bowring's method with two iterations,
with the share of the Sun's disc in view: $1 - S / ( \pi \alpha^2 )$, $S$ the area in which the two discs overlap.

**Along a flight** the events come from the integrator's own steps, for any body, as
[the integration page](integration.md) says. `lunorbit.events.eclipses` gives the eclipses by any sphere and
`contacts` the stations' contacts, geometric, with the bodies in the way. `flight.crossings` takes any function: the
apsides are the crossings of `Earth.radial_velocity = 0 km/s`, rising at the perigee and falling at the apogee. The
events run has no apsides.

## SGP4

SGP4 is the near-Earth theory of Spacetrack Report No. 3 (Hoots and Roehrich 1980) with the corrections of Vallado,
Crawford, Hujsak and Kelso (2006), in their "improved" mode and with the constants of WGS-72:

| Constant | Value |
|---|---|
| $\mu$ | 398600.8 km³/s² |
| $R$ | 6378.135 km |
| $J_2$, $J_3$, $J_4$ | 0.001082616, −0.00000253881, −0.00000165597 |

The mean motion is Kozai's, as a TLE has it. Orbits with a period of 225 minutes or more need the deep-space theory
(SDP4) and are refused. An orbit that decays, or whose mean eccentricity leaves the theory's range, is an error.

The states are in TEME, the theory's own frame. They go to ITRF by the sidereal time of 1982 at UT1 and the polar
motion $W$,

$$
r_{ITRF} = W^T R_3 ( \theta_{GMST82} ) \, r_{TEME} ,
$$

the velocity with the Earth's mean rate, $7.292115146706979 \cdot 10^{-5}$ rad/s, and from ITRF to GCRF by the
universe's Earth orientation.

## The TLE fit

`products.fit_tle` finds the elements whose SGP4 positions are closest to an orbit's. The unknowns $p$ are the seven
mean elements ($n$, $e$, $i$, $\Omega$, $\omega$, $M$ and $B^*$), or six with $B^*$ held:

$$
\min_p \sum_k \left| r_{SGP4}( t_k ; p ) - r( t_k ) \right|^2 ,
$$

in TEME, unweighted, over samples every 60 s of the span and its end.

- The first guess is the osculating elements at the epoch. The iteration is Gauss–Newton with the Jacobian by dual
  numbers through SGP4, a QR factorisation with scaled columns, and steps halved until the sum falls.
- It has converged when the next step would move no sample by 1 µm or more in any component, or when no shorter step
  lowers the sum.
- The epoch is the span's start unless given, rounded to the format's $10^{-8}$ day; the elements are fitted at the
  rounded epoch.
- The span ends at the first break of the orbit's segments, such as a burn.
- The errors are those of the elements as the TLE's columns round them: `rms` and `largest` are of the position in
  three dimensions. `fitted_rms` and `fitted_largest` are those before the rounding.

$B^*$ is a coefficient of the fit, not the spacecraft's ballistic coefficient. It takes up whatever in the orbit looks
like drag, and may come out negative. Over one day the gravity field's nearly daily terms do; two days separate them
better.

A TLE is written with its checksums, catalogue numbers to 339 999 (Alpha-5), and zero for the two derivatives of the
mean motion, which SGP4 does not use. The run file (`products.run_tle`) writes the same fit as a CCSDS Orbit
Mean-Elements Message too (KVN, version 3.0 or 2.0; SGP4, TEME, UTC), with the elements before the TLE's rounding.

## Orbit files

**The OEM** follows CCSDS 502.0-B-3, in KVN. Versions 1.0, 2.0 and 3.0 are read, 3.0 and 2.0 written.

- **Time systems:** UTC, TAI, TT, GPS and TDB. Others are read but not converted to epochs.
- **Frames:** an OEM in any frame is read and written. The products work on states about the Earth in GCRF (or ICRF),
  EME2000, turned by the constant frame bias, and ITRF of any realisation. Differences between realisations of ITRF
  are neglected.
- **Interpolation:** Lagrange's polynomial of the segment's degree $n$ on the $n + 1$ states around the epoch, each
  component alone, or linear; never across segments. A message that names Hermite's method, or none, has no states
  between its tags.
- **Covariances** are read and written in the states' frame or in the orbit's axes (RTN). They are not interpolated.

**The conversion** (`products.run_ephemeris`) writes an ephemeris in another frame, at another step or over a shorter
span, and joins several. Between GCRF and ITRF, with $R$ the rotation from ITRF,

$$
x_{ITRF} = T x , \qquad T = \begin{bmatrix} R^T & 0 \\ \dot R^T & R^T \end{bmatrix} , \qquad
P_{ITRF} = T P \, T^T .
$$

A covariance in RTN goes through the axes of the states on both sides. An ephemeris in EME2000 is turned into the GCRF
first, by the constant frame bias; with no frame asked for, it stays in EME2000.

**The OPM** (version 3.0) is one state of an ephemeris: that of a tag, or interpolated. It can have the osculating
Keplerian elements with the $\mu$ given, the spacecraft's parameters, the covariance if the ephemeris has one at that
epoch, and impulsive manoeuvres with their mass change, which the standard requires.

## The manoeuvre planner

`lunorbit.plan` finds the burns that bring an orbit to its targets. It is made for the upkeep of low, nearly circular
orbits. The dynamics are the plan's model in full.

**The targets** $g$ are functions of the orbit after the last burn:

| Target | What is compared |
|---|---|
| `semi_major_axis`, `eccentricity_vector`, `inclination` | The mean $a$; $e \cos \omega$ and $e \sin \omega$; $i$ |
| `node`, `phase` | The mean $\Omega$, or $\omega + M$, in ICRF at a given epoch |
| `ground_track` | The ITRF longitude of the $k$-th ascending node |

The mean of the first row is the average of the osculating elements over the first nodal period that starts at least a
quarter of a revolution after the last burn, or the analytical one of Eckstein and Ustinov (`elements: analytical`).
Node and phase always use the analytical short-period terms. [The orbits' page](orbits.md) has both definitions. The
averaged elements are on ICRF's equator, the analytical ones on the Earth's equator of date. Each target is a value, or
a change from what it would be without the burns. Its tolerance is by default 1 m in $a$, $10^{-7}$ in $e$, $10^{-6}$
rad for the ground track and $10^{-7}$ rad for the other angles.

**The burns** are impulses in the orbit's axes, $v^+ = v^- + Q \Delta v$. A strategy names their places: an ascending
node, an argument of latitude (given, or free), half a revolution after the burn before. The places are found on the
orbit as it flies; their node and argument of latitude are on ICRF's equator.

**The solution.** With $J = \partial g / \partial z$ for the unknowns $z$ (the free components of the $\Delta v$ and the
free latitudes), by dual numbers through the propagation and the places' epochs, and the residual $r = g - g^*$:

| Unknowns and targets | Step |
|---|---|
| As many | Newton's: $J \delta = - r$ |
| More unknowns | The point of least $\sum z^2$ on the linearised targets; where only the $\Delta v$ are unknown, their least sum of squares |
| Fewer unknowns | Least squares, each target weighted by its tolerance; the plan says what is missed |

The first guess for $a$ and $e$ is Gauss's equations on a circular orbit, $\Delta a = 2 \Delta v_T / n$ and
$| \Delta e | = 2 \Delta v_T / v$. Steps are halved while the violation does not fall.

**The least $\Delta v$.** With `optimise: true` such a solution, each unknown weighted by its scale, is the first guess
of

$$
\min \sum_k ( s_k^+ + s_k^- ) \quad \text{subject to} \quad g = g^* , \qquad
0 \le s_k^\pm \le \Delta v_{max} ,
$$

$$
\Delta v_k = ( s_k^+ - s_k^- ) \, A_k \, \frac{ ( 2u_k , \; 2w_k , \; 1 - u_k^2 - w_k^2 ) }{ 1 + u_k^2 + w_k^2 } ,
$$

with $A_k$ the axes about the first guess's direction. The direction is a stereographic projection, so it has no
singularity near the first guess, and a burn that is not needed goes smoothly to zero. The solver is
[LUNOPT](https://github.com/luna-space/lunopt)'s dense sequential quadratic programme with a damped BFGS matrix. It
finds a local optimum.

**Finite burns** (`finite`) start from that optimum. Each is centred on its place, with a constant thrust in the
orbit's axes over the falling mass. The durations are the unknowns in the place of $s_k^\pm$, and their sum the
objective.

**The uncertainty** of each target has three parts, added as variances: the start's covariance, the consider
parameters (by central differences) and the burns' execution.

## Accuracy

| What | Against | Result |
|---|---|---|
| Rise, highest point and set | a circular polar orbit over a station at the pole, in closed form | 1 ms |
| Eclipse contacts and nodes | a two-body orbit with the Sun by CSPICE and the rotation by ERFA | 2 ms |
| SGP4 | the nine near-Earth objects of Vallado et al. (2006), 157 states | $6.3 \cdot 10^{-9}$ km, $7.1 \cdot 10^{-12}$ km/s |
| TEME to ITRF | ERFA | $7.2 \cdot 10^{-8}$ km |
| The TLE fit | an ephemeris that SGP4 made | $4 \cdot 10^{-8}$ m, 5 iterations |
| The TLE fit | the guide's simulated low orbit, two days | 0.643 km RMS, 1.131 km at most |
| The OEM's interpolation | the same orbit at steps of 60 s and 300 s, degree 8 | 0.005 mm and 0.19 m |
| The OPM's elements | CSPICE's `oscltx` | $10^{-9}$ km in $a$, $10^{-10}$° |
| A plan for +100 m in $a$ | another propagation with the burn added | within 1 m |

For SGP4 the comparison is with the independent `sgp4` package, which reproduces the paper's printed output to its
rounding. The TLE fit's second row is what the theory holds of such an orbit, not an error of the fit.

## Limits

- Elevations are geometric. Refraction makes a spacecraft near the horizon appear higher; a mask above 3° to 5° keeps
  that error small.
- A pass or an eclipse shorter than the sampling step can be missed.
- The eclipses' Earth has neither flattening nor atmosphere. Over the poles the true limb is 21 km lower than that
  sphere's, which moves a contact there by a few seconds.
- Passes, the events run, the TLE fit and the planner are for orbits about the Earth.
- An OEM segment in UTC that runs across a leap second is not interpolated correctly there. Use GPS or TAI.
- KVN is the only form of the messages; XML is not read.
- The planner has no constraints on lighting, visibility or attitude. Its averaged mean elements keep the field's
  terms of half a day, and the analytical ones keep the short-period terms of everything but $J_2$, of the order of
  100 m in $a$. The derivative of the mean $a$ to a free latitude is good to about $10^{-3}$ of itself; the targets that
  a plan reports are evaluated, and do not depend on it.

## References

- R. P. Brent, *Algorithms for Minimization without Derivatives*, Prentice-Hall, 1973.
- B. R. Bowring, "Transformation from spatial to geographical coordinates", *Survey Review* 23 (181), 1976,
  pp. 323–327.
- Consultative Committee for Space Data Systems, *Orbit Data Messages*, Recommended Standard CCSDS 502.0-B-3, 2023.
- M. C. Eckstein, F. Hechler, *A reliable derivation of the perturbations due to any zonal and tesseral harmonics of
  the geopotential for nearly-circular satellite orbits*, ESRO SR-13, 1970.
- F. R. Hoots, R. L. Roehrich, *Models for Propagation of NORAD Element Sets*, Spacetrack Report No. 3, 1980.
- G. H. Kaplan, *The IAU Resolutions on Astronomical Reference Systems, Time Scales, and Earth Rotation Models*,
  United States Naval Observatory Circular 179, 2005.
- N. Spiridonova, M. Kirschner, U. Hugentobler, "Precise mean orbital elements determination for LEO monitoring and
  maintenance", *24th International Symposium on Space Flight Dynamics*, Laurel, 2014.
- D. A. Vallado, P. Crawford, R. Hujsak, T. S. Kelso, "Revisiting Spacetrack Report #3", AIAA 2006-6753, *AIAA/AAS
  Astrodynamics Specialist Conference*, Keystone, 2006.
