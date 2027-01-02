# Orbit determination

This page says what `lunorbit.od` computes: a batch least squares fit of one arc to a spacecraft's GNSS navigation
fixes, to ground stations' tracking or to both, the covariance of the estimate, and the prediction made from it. [Orbit
determination in Python](../guide/od.md) and [Orbits from ground stations](../guide/tracking.md) show it at work, [the
API page](../api/od.md) lists its names and [the run file's reference](../reference/run.md) its keys. The dynamics are
any of [the forces](forces.md); their derivatives are on [the partials' page](partials.md).

Units are km, km/s, s, rad and kg, and kN for a thrust.

## The fixes

A fix is an epoch and a position in ITRF, with a velocity where the receiver gives one. Epochs are held in GPS time;
files may give them in UTC, TAI or TT too. One standard deviation $\sigma_r$ per axis holds for all positions of a set
and one $\sigma_v$ for all velocities. Velocities are fitted only with `use_velocities=True`.

With $R$ the rotation from ITRF to ICRF at the fix's epoch, $\dot R$ its rate, and $r, v$ the state about the Earth's
centre in ICRF's axes, the computed fix is

$$
h_r = R^T r', \qquad h_v = R^T \left( v - \dot R R^T r' \right), \qquad r' = r + Q\, o .
$$

- $Q$ has the orbit's axes as its columns, $e_R$, $e_T$ and $e_N$: $e_R = r / |r|$,
  $e_N = r \times v / |r \times v|$ and $e_T = e_N \times e_R$.
- $o$ is the offset from the centre of mass to the point the fixes belong to, the antenna's phase centre, constant in
  those axes. `antenna=` gives it; `estimate_antenna="RN"` estimates the components named. The velocity that the
  offset has because the axes turn is left out (0.3 mm/s for 0.3 m in a low orbit).
- A fix has no light time and no clock: both are part of the receiver's own solution.

An operator's ephemeris can take the place of fixes. `od.fixes_of` turns the states of an orbit ephemeris message in
GCRF, EME2000 or ITRF, or those of a flight, to ITRF. EME2000 is turned by the constant frame bias (Kaplan 2005).

## Ground stations' tracking

A tracking measurement is an epoch, the one of its reception at a station, and a value with a standard deviation of its
own (`od.Tracking`). The station is one of the universe's: a place $s$ in ITRF, from its geodetic coordinates on the
Earth's ellipsoid, so that $S(t) = R(t)\, s$ in ICRF's axes, with the same rotation as the fixes'.

**The light times.** A signal received at $t$ left the spacecraft at $t - a$; a two-way signal had left the station
$u$ that sent it up (the same one, or the one `uplink` names) at $t - a - b$:

$$
c\, a = | r( t - a ) - S( t ) | , \qquad c\, b = | r( t - a ) - S_u( t - a - b ) | .
$$

Both are solved by Newton's method to $10^{-15}$ s, with the speed of light $c$ and straight paths. The Earth's field
slows light down. A leg of the length $d$ between the distances $r_1$ and $r_2$ from the Earth's centre takes longer by

$$
\frac{ 2 \mu }{ c^3 } \ln \frac{ r_1 + r_2 + d }{ r_1 + r_2 - d } ,
$$

4 to 20 mm of range, which is added to every range and to the range rate's (IERS Conventions 2010, 11.2).

**The measurements:**

| Kind | Value | Unit |
|---|---|---|
| `range` | $\rho = c ( a + b ) / 2$, two-way: half the way up and down | km |
| `range_one_way` | $\rho = c\, a$, the spacecraft's clock taken as exact | km |
| `laser_range` | $\rho = c ( a + b ) / 2$ of a laser's light, which the spacecraft's reflectors send back | km |
| `range_rate` | $( \rho( t ) - \rho( t - T ) ) / T$ with the two-way $\rho$ and the count $T$ that ends at $t$; the derivative $\dot \rho( t )$ for $T = 0$ | km/s |
| `azimuth`, `elevation` | the angles of $r( t - a ) - S( t )$ in the station's axes at $t$: from north towards east, above the ellipsoid's horizon | rad |

A Doppler count is a `range_rate`: with an uplink at the constant frequency $f_u$ that the transponder turns round by
the ratio $M$, the mean frequency received over the count is $f = M f_u ( 1 - 2 \dot \rho / c )$, $\dot \rho$ the mean
rate above, without approximation.

**Their derivatives** follow the spacecraft to the epoch at which the signal meets it. With $n$ and $m$ the directions
from the receiving and the sending station, a change $\delta r$ of the position there changes the legs by

$$
\delta a = \frac{ n \cdot \delta r }{ c + n \cdot v } , \qquad
\delta b = \frac{ m \cdot ( \delta r - v\, \delta a ) + m \cdot \dot S_u\, \delta a }{ c - m \cdot \dot S_u } ,
$$

and the arc's own derivatives carry $\delta r$ to every unknown.

**The air** (`troposphere=True`). The neutral atmosphere lengthens each way by a hydrostatic and a wet part, each its
delay at the zenith times a mapping of the elevation $E$:

$$
d( E ) = z_h\, m_h( E ) + z_w\, m_w( E ) , \qquad
m( E ) = \frac{ 1 + \dfrac{ a }{ 1 + \dfrac{ b }{ 1 + c } } }
               { \sin E + \dfrac{ a }{ \sin E + \dfrac{ b }{ \sin E + c } } } .
$$

The coefficients $a$, $b$, $c$ are Niell's (1996), by the station's latitude and for $m_h$ by its height and the day of
the year. The zenith delays $z_h$ and $z_w$ follow from the climate: the pressure, the temperature and the water vapour
at sea level with their lapse rates, by latitude and day of the year, brought to the station's height (Collins 1999).
Together they are near 2.4 m at sea level. A two-way range gains the mean of the delays down and up, a one-way range the
delay down, a range rate the change of its range's.

The same air bends the way, so that a spacecraft is seen higher than it is, by

$$
\Delta E = ( n_0 - 1 ) \cot \Bigl( E + \frac{ 4.78 }{ E + 1.82 } \Bigr) ,
$$

with $n_0$ the refractive index at the station and the angles inside the cotangent in degrees: the plane layer's law,
its two numbers fitted to rays traced through a spherical atmosphere. Below 2° both are held at their values there.

**The air of light.** A laser's light is slowed by another air than a radio signal: the water vapour hardly matters, the
colour does, and the pressure at the station says nearly all of it. The delay of a `laser_range` is therefore computed
from the weather that the station measures with it (`od.LaserLight`: the wavelength, the pressure, the temperature and
the humidity): the zenith's by Mendes and Pavlis (2004), its mapping to the elevation by Mendes et al. (2002, FCULa), as
the IERS Conventions 2010 (9.1) recommend them for 0.355 to 1.064 µm and elevations above 3°.

**The stations' tide** (`station_tides=True`). The Moon and the Sun raise the solid Earth by up to 0.4 m and a station
with it. Its displacement in phase with them, of degree 2 and 3, is the Conventions' first step (7.1.1), with the two
bodies' places from the universe's ephemerides:

$$
\delta s = \sum_{ j } \frac{ m_j }{ M } \frac{ a_e^4 }{ R_j^3 }
\Bigl( h_2\, \hat s\, \tfrac{ 3 x^2 - 1 }{ 2 } + 3\, l_2\, x\, ( \hat R_j - x\, \hat s ) \Bigr) + \ldots ,
\qquad x = \hat R_j \cdot \hat s ,
$$

$h_2$ and $l_2$ with their small dependence on the latitude. What it leaves out, the part out of phase and that of
single tidal frequencies, is below 15 mm. The permanent part of the tide is in the displacement, as the coordinates of
ITRF, a tide-free frame, want it.

**Biases.** A constant offset of one station's measurements of one kind (`od.Bias`) is added to the computed value. It
is held at its value, or is an unknown with that value as its a priori and its $\sigma$.

### About another body

The light times above are solved in the geocentric frame, in which the stations have their coordinates. An orbit about
the Moon is integrated in the barycentric one, as the ephemerides are, and a length of the one is not a length of the
other. So the spacecraft's place in the equations above is that of the IAU's resolution B1.3 of 2000. With
$r = x + r_{Moon} - r_{Earth}$ the plain difference and $v$ its rate, $V$ and $A$ the Earth's velocity and acceleration
about the Solar System's barycentre, $U$ the Sun's potential at the Earth:

$$
X = \Bigl( 1 + L_B - L_G + \frac{ U }{ c^2 } \Bigr) r +
\frac{ 1 }{ c^2 } \Bigl( \tfrac12 V ( V \cdot r ) + r ( A \cdot r ) - \tfrac12 A r^2 + v ( V \cdot r ) \Bigr) ,
$$

$L_B = 1.550519768 \cdot 10^{-8}$ and $L_G = 6.969290134 \cdot 10^{-10}$ the rates of the time scales' definitions. At
the Moon the first term is 9.5 m, the second up to 1.9 m, the two with $A$ a centimetre, and the last 0.2 m: the
spacecraft's motion in the 0.13 ms between what is simultaneous in the two frames. What is left out, the Sun's tide on
the light, is 0.02 mm at the Moon and grows with the cube of the distance; beyond 10 million km a measurement is
refused.

An orbit whose dynamics are about the Earth is geocentric as it is. A flight that goes from the one to the other is seen
arc by arc, each in its dynamics' way: a step of some 10 m at the Moon, the modelling error of integrating there about
the Earth. A range rate counted across it has the step over its count, 0.2 m/s with a minute's: leave it out of an
estimate.

## The unknowns

The vector $q$ holds, in this order:

| Unknown | Names | Scale without an a priori $\sigma$ |
|---|---|---|
| The state at the arc's start $t_0$, in ICRF's axes, always estimated | `x0[0]` to `x0[5]` | 1 km, 1 m/s |
| Parameters of the dynamics: one value, one per segment, or one per step | `Cd`, `aT[3]` | the value's size, or 1 |
| The antenna's offset, by component | `antenna[R]` | 1 m |
| The thrust of a finite burn, three components | `burn[0][T]` | 0.1 N |
| The velocity change of an impulsive manoeuvre, three components | `dv[0][T]` | 1 cm/s |
| A station's bias in one kind of measurement | `bias[kiruna.range]` | 10 m, 1 mm/s, 0.1 mrad |

An unknown with an a priori standard deviation is scaled by it. The state keeps its own scale. Scales condition the
numbers; the solution does not depend on them.

**Segments.** `segment_length` cuts the arc from $t_0$; a last segment shorter than half the length joins the one
before. `boundaries` gives the cuts instead. A parameter estimated with `per_segment=True` is constant within each
segment. Each segment's value has the same a priori value and the same $\sigma$, independently of the others: nothing
ties a segment to its neighbour. `step=` gives a parameter steps of its own length, counted from $t_0$. A segment takes
the step that holds its middle.

**Empirical accelerations** take up what the forces miss. In the orbit's axes, with $u$ the argument of latitude on
ICRF's equator,

$$
a = \sum_{k \in \{R, T, N\}} \left( a_k + c_k \cos u + s_k \sin u \right) e_k ,
$$

each of the nine coefficients [km/s²] a parameter that may be estimated per segment.

## The least squares

With the fixes $y_i$, the weights $W_i = \mathrm{diag}( 1 / \sigma )$, and the a priori values $q_a$ with the
square root $R_a$ of their information ($R_a^T R_a = P_a^{-1}$), the estimate minimises

$$
J(q) = \sum_i \left\| W_i \left( y_i - h_i(q) \right) \right\|^2 + \left\| R_a ( q - q_a ) \right\|^2 .
$$

The a priori information is a $\sigma$ per unknown. The state takes six (`x0_sigma`) or a full covariance
(`x0_covariance`). An unknown without one is free. A run file can take the state, its covariance and the parameters'
values from an earlier run's result (`previous`).

**The iteration** is Gauss–Newton. At the iterate $q_k$ the arc is integrated with its derivatives to all unknowns
($H = \partial h / \partial q$, by forward-mode dual numbers through the integrator, no finite differences), and the
step $\delta$ solves

$$
\min_\delta \left\| \begin{bmatrix} R_a \\ W H \end{bmatrix} \delta -
\begin{bmatrix} R_a ( q_a - q_k ) \\ W ( y - h( q_k ) ) \end{bmatrix} \right\|^2 , \qquad q_{k+1} = q_k + \delta .
$$

**The solver** keeps the square root of the information and never forms the normal equations, whose condition number
is the square of this problem's. The array $[ U \mid z ]$, $U$ upper triangular, starts from the a priori rows.
Every 1000 rows of $[ W H \mid W ( y - h ) ]$ are stacked under it, and a Householder QR factorisation makes the
stack triangular again. At the end $U \delta = z$ is solved by back substitution. A diagonal element of $U$ at or below
$10^{-12}$ of the largest means that the fixes do not determine an unknown: the error names it.

**Convergence** is measured in the estimate's own uncertainty, with $\sigma_j^2 = ( U^{-1} U^{-T} )_{jj}$:

$$
\max_j \, | \delta_j | / \sigma_j < \varepsilon , \qquad \varepsilon = 10^{-2} ,
$$

and the linearisation at the new iterate must leave out the same fixes as the one before. The results are those of that
last linearisation. After `max_iterations` (20; a run file's 10) without convergence the result comes back with
`converged` false.

Tracking may be started kilometres off. While the step of the state alone is more than $100\, \sigma$ long, the state
alone is corrected and the other unknowns are held: a drag coefficient would take up what is the state's error. A step
that long which raises the residuals, or whose orbit cannot be computed, is halved, six times at most. What counts is
how far the first state's orbit runs ahead or behind by the arc's end: of 80 fits of six hours' tracking of a low orbit,
started 10 to 50 km and as many m/s off in random directions, with the drag estimated, all 73 that were less than 2600
km along the track off at the end converged, and none of the seven beyond 3000 km did (each came back as an error or
with `converged` false). From such a state, fit a shorter arc first and start the long one from its result.

The arc is integrated by DOP853 at tolerances of $10^{-12}$ (the default) or by the fixed-step Störmer–Cowell method;
see [the integrators](integration.md).

## Leaving out bad fixes

At each linearisation a fix's normalised residual is compared with the median of all of them. With $d = 3$ components
(6 with velocities),

$$
e_i = \sqrt{ \left\| W_i ( y_i - h_i ) \right\|^2 / d } , \qquad
\text{left out when} \quad e_i > k \, \max( 1, s ) , \qquad s = \mathrm{median}( e ) / m_d .
$$

- $k$ is `edit` (4 by default; 0 keeps every fix).
- $m_d = \sqrt{ \mathrm{median}( \chi^2_d ) / d }$, 0.88806 for $d = 3$ and 0.94412 for $d = 6$, makes $s$ about 1
  when the $\sigma$ describe the fixes. While the orbit is still far off, $s$ grows with the residuals, and the
  threshold with it.
- The first linearisation uses ten times the threshold. The next three (`edit_iterations`) decide anew; after them the
  choice is kept.
- At most a tenth of the fixes (`edit_cap`) is left out, those with the largest $e_i$. A larger share is a sign of a
  force or a manoeuvre that the model lacks.

A fix is left out whole, position and velocity together. Its residual is still reported.

Tracking is judged by kind: $d = 1$, $m_1 = 0.67449$, and a median and a threshold of its own for the ranges, the range
rates, the azimuths and the elevations, so that a wrong $\sigma$ or a bias in one kind leaves out nothing of another.
The cap of a tenth holds for each kind too. A first state that is kilometres off makes the early decisions poor ones, so
that the tracking's are made again at the orbit found, and the iteration goes on where they change, with
`max_iterations` anew (three times at most).

## The initial state

Without `x0` the first iterate comes from the fixes (`od.initial_state`). Those within 10 minutes of $t_0$ are rotated
to ICRF. A polynomial in time is fitted to each axis by least squares, of degree 8 or the number of fixes less 3,
whichever is lower; at least 6 fixes are needed. Its value and rate at $t_0$ are the state. The state alone is then
fitted by the method above to the first 30 minutes, with the parameters at their nominal values.

Tracking gives no first state by itself: with tracking alone `x0` is asked for. A TLE's, or the one a launcher reports,
is near enough: from 2 km and 2 m/s off the iteration converges in a few steps.

## The covariance and the statistics

The covariance of the estimate is the formal one,

$$
P = U^{-1} U^{-T} ,
$$

in the unknowns' units. It is not multiplied by anything. The result has beside it, with $m$ the number of components
of the fixes used, $n$ the number of unknowns and $n_a$ the number of those with a priori information:

- the weighted RMS, $\sqrt{ J_m / m }$, with $J_m$ the first sum of $J$;
- the variance factor $\sigma_0^2 = J / ( m - n + n_a )$: about 1 where the $\sigma$ and the model describe the fixes;
- the residuals of every fix in ITRF, and in the orbit's axes; their RMS and mean by segment;
- the correlations, and the history of the iterations.

The formal covariance counts every fix as independent. A receiver's errors are correlated over minutes, so $P$ is
optimistic for real fixes. `covariance_scale` in the prediction is the factor for that.

## Manoeuvres

**An impulsive manoeuvre** (`od.Manoeuvre`) changes the velocity at its epoch,

$$
v^+ = v^- + Q( r, v^- ) \, \Delta v ,
$$

with $\Delta v$ in the orbit's axes before the burn. It is applied as given, or estimated with the a priori value
`delta_v` and its `sigma`. Its epoch becomes a boundary of the segments. The result has the $\Delta v$, its formal
$\sigma$ and the significance $| \Delta v_c | / \sigma_c$ of each component. A run file can also give the components in
ICRF's axes.

**Its mass change** is the one reported, $m^+ = m^- + \Delta m$ (`delta_mass`, negative), or follows from the
specific impulse, with $g_0 = 9.80665$ m/s²:

$$
m^+ = m^- \exp \left( - | \Delta v | / ( g_0 I_{sp} ) \right) .
$$

In the second form the $\Delta v$ is the estimated one, and the mass carries its derivatives. Drag and radiation
pressure then act on the lighter spacecraft. Where the mass is no parameter of the dynamics, its ratio divides their
scale parameters internally, and the `Cd` reported stays the coefficient at the arc's first mass.

**A finite burn**, a manoeuvre with a duration in a run file, is a thrust $F$ constant in the orbit's or in ICRF's
axes, times the levels of a given profile $\lambda(t)$ between 0 and 1:

$$
a_F = \lambda \, F / m , \qquad \dot m = - \lambda \, | F | / ( g_0 I_{sp} ) .
$$

Its three components are estimated or applied. Where the a priori is a $\Delta v$, its thrust follows from the rocket
equation over the burn. The result has the thrust, the masses before and after, and
$\Delta v = g_0 I_{sp} \ln ( m_{before} / m_{after} )$.

## The prediction

`fit.predict( until )` continues the orbit from the arc's end, or from `start`. A parameter estimated per segment goes
on with the mean of its values over the last 6 hours (`mean_hours`), unless `values` gives another. The covariance at
$t$ is

$$
P(t) = k^2 J_q P J_q^T + J_c \Sigma_c J_c^T .
$$

- $J_q$ holds the derivatives of the state at $t$ to all unknowns, through the arc and the prediction.
- $J_c$ holds those to the consider parameters: quantities that are uncertain in the prediction and were not
  estimated as such, the drag coefficient of the coming days first. They act after the prediction's start.
  $\Sigma_c$ is the diagonal of their variances, from `consider` (absolute) or `consider_relative` (a share of the
  value).
- $k$ is `covariance_scale`.

In a run file, planned manoeuvres with a $\sigma$ are consider parameters too, for the error of their execution.

An error of a share $\epsilon$ in the drag moves a near-circular orbit along its track by about
$\tfrac{3}{2} \epsilon a_D t^2$, with $a_D$ the drag's acceleration. It grows with the square of the time, so a
prediction of hours or more needs a $\sigma$ on the drag coefficient among its consider parameters.

The prediction is written as an [orbit ephemeris message](products.md) with the covariance at every fifth tag, in the
orbit's axes or in those of the states. In the orbit's axes it is $B P B^T$, $B = \mathrm{diag}( Q^T, Q^T )$: a rotation
alone, without the axes' own rate.

## Simulated fixes

`od.simulate_fixes` integrates a truth by DOP853 at tolerances of $10^{-13}$, applies $h_r$ and $h_v$, and adds
independent Gaussian noise per axis (the Mersenne Twister and the Box–Muller transform). `outlier_fraction` of the
fixes are moved by `outlier_size` in a random direction. The same seed gives the same fixes.

`od.simulate_tracking` takes an orbit that has been flown, an estimate, a prediction or a message, solves the light
times on it, and measures each kind asked at the epochs where the spacecraft stands above the station's mask, for the
whole of the count. Its noise is made in the same way. A spacecraft behind a body (`hidden_by`, by default the one its
orbit is about, the Earth apart) is not seen: the line from the station passes the body's centre within its radius.

`od.Tracking.load_crd` reads the normal points of a laser ranging file: twice the range over $c$ is the time of flight.
A point tagged when its pulse was sent, or when it reached the satellite, is moved to its reception by that time. The
weather is interpolated between the records of its session.

## Accuracy

The laser's air, the delay by the Earth's field and the tide agree to 12 digits with computations of them in other
forms (the group refractivity as a derivative, the delay as an integral along the way, the tide as the gradient of its
potential), and the air with the published test case of the Conventions' routines.

The tracking measurements against an independent computation (the light times solved in 40-digit arithmetic on a Kepler
orbit, the stations turned by the ERFA library): ranges to 0.02 mm, range rates to $3 \cdot 10^{-8}$ m/s, angles to
$6 \cdot 10^{-12}$ rad. Their derivatives agree with central differences to $10^{-5}$ relative. A spacecraft about
the Moon is checked against light times solved in the barycentric frame, with the Sun's and the Earth's delays and the
station's clock: two-way ranges to 0.02 mm and one-way ranges to 0.1 mm, and at 1.5 million km to 1 mm and 4 mm. The
air's hydrostatic mapping is within 0.2 % of rays traced through a standard atmosphere from 5° of elevation up (1 % at
3°), its bending within 2 % from 3° up; what the climate leaves of the true weather is larger, about 5 cm at the zenith.

Against simulated fixes and tracking of low orbits:

| Case | Result |
|---|---|
| The derivatives of the fixes against central differences | $7 \cdot 10^{-10}$ relative |
| No noise, the state 1 km and 1 m/s off at the start | positions to $10^{-9}$ km after 5 iterations |
| 20 draws of the noise: mean squared error over the formal variance, per unknown | 0.94; 99 % interval 0.75 to 1.29 |
| 3 % outliers of 50 m among fixes of 2 m | exactly the outliers left out |
| A burn of 3.2 cm/s in 12 hours of 1 m fixes every 30 s | $\sigma$ of 0.03, 0.009, 0.08 mm/s in R, T, N; within 1.4 $\sigma$ |
| The prediction's $\sigma$ against 250 draws, at its start and 3.5 hours later | within 4 % and 6 % |
| Ranges, range rates and angles of three stations over 6 hours, no noise | positions to $10^{-8}$ km |
| 30 draws of that tracking's noise, the state's and the drag's errors in the formal covariance | a $\chi^2$ within its 99 % interval |

These test the estimator. With real measurements the forces, the receiver and the atmosphere on the signal's path set
the accuracy, and the residuals by segment, station and kind show it.

### Against real laser ranges

The International Laser Ranging Service (ILRS) publishes what its stations measure, to a few millimetres, and the orbits
that its analysis centres combine from it. Both satellites called LAGEOS, 5900 km up, over three days each from the
stations' ranges alone:

| Satellite, three days from | Ranges used | Left out | Residuals, RMS (median) | From the ILRS's orbit, RMS: radial | Along the track | Across |
|---|---|---|---|---|---|---|
| LAGEOS-1, 9 March 2026, 00:00 UTC | 717 | 39 | 20.3 (13.7) mm | 10 mm | 64 mm | 76 mm |
| LAGEOS-2, 9 March 2026, 00:00 UTC | 591 | 14 | 19.0 (9.2) mm | 11 mm | 103 mm | 56 mm |
| LAGEOS-1, 11 March 2026, 12:00 UTC | 682 | 27 | 22.4 (14.6) mm | 14 mm | 54 mm | 68 mm |
| LAGEOS-2, 11 March 2026, 12:00 UTC | 439 | 8 | 19.8 (9.7) mm | 13 mm | 74 mm | 52 mm |

The forces are EIGEN-5C to degree 30, the solid tides, the Moon, the Sun and Venus, the radiation pressure, and a constant
and a once-per-revolution acceleration. The stations' places, their known biases and the satellites' centres of mass are
the ILRS's. Without the stations' tide the first arc's residuals are 28.9 mm, without the air 2.9 m. Ranges alone
hardly hold the orbit's turn about the Earth's axis, which is part of the 5 to 10 cm along and across the track. The
ocean's tides and the Earth's rotation within a day are not modelled.

The Moon carries five reflectors. The ranges to them from Grasse, Wettzell and Matera of January to March 2026 test what
[another body](#about-another-body) brings, each reflector's three coordinates being fitted:

| Reflector | Ranges | RMS | RMS with the plain difference of the ephemerides |
|---|---|---|---|
| Apollo 11 | 21 | 2.2 cm | 16.4 cm |
| Apollo 14 | 21 | 2.7 cm | 15.5 cm |
| Apollo 15 | 71 | 4.0 cm | 38.5 cm |
| Luna 17 | 21 | 2.8 cm | 23.5 cm |
| Luna 21 | 20 | 1.8 cm | 14.3 cm |

The plain difference is also 10 to 11 m short on the mean, before the fit. The scripts of both are in the repository's
folder `oracle/slr`; [the page on the oracles](../../oracle/README.md#against-real-laser-ranges) says how to run them.

## Limits

- A receiver's measurements are its navigation fixes: no pseudoranges or carrier phases, and no receiver clock.
- A radio signal's delay in the air is the climate's: the measured weather is used for light alone. The ionosphere is
  not modelled; it adds metres to a range in S band, and nothing to a laser's.
- The stations stand still but for the solid tide. Their plates' motion since the coordinates' epoch (centimetres a
  year) is the caller's to add, and the load of the ocean's tides (a centimetre, a few near a coast) is left out.
- Tracking is not in the run files. CCSDS Tracking Data Messages are read and written in their key-value form.
- The estimator is a batch. There is no sequential filter and no process noise; empirical accelerations per segment
  stand in for it.
- One arc of one spacecraft is fitted at a time.
- The antenna's offset is constant in the orbit's axes, not in those of a turning spacecraft. Its along-track part is
  nearly the same as a shift of the orbit in time: 12 hours of 1 m fixes give the radial and cross-track parts to
  2.6 cm and the along-track part to 67 m. Estimate `"RN"`, or give an a priori $\sigma$.
- Parameters with the same effect cannot be told apart. `Cd` and a constant along-track acceleration are close to
  that, as are `Cd` and the mass. Give one of them an a priori $\sigma$ or hold it.
- The covariance knows the noise and the consider parameters, and no other error of the model.
- Finite burns are in run files only. In Python's `estimate` manoeuvres are impulsive.

## References

- G. E. P. Box, M. E. Muller, "A Note on the Generation of Random Normal Deviates", *The Annals of Mathematical
  Statistics* 29 (2), 1958, pp. 610–611.
- Consultative Committee for Space Data Systems, *Orbit Data Messages*, Recommended Standard CCSDS 502.0-B-3, 2023.
- E. Hairer, S. P. Nørsett, G. Wanner, *Solving Ordinary Differential Equations I: Nonstiff Problems*, 2nd edition,
  Springer, 1993 (DOP853).
- S. Hilla, *The Extended Standard Product 3 Orbit Format (SP3-c)*, National Geodetic Survey, 2010; and the format's
  version SP3-d, International GNSS Service, 2016.
- G. H. Kaplan, *The IAU Resolutions on Astronomical Reference Systems, Time Scales, and Earth Rotation Models*,
  United States Naval Observatory Circular 179, 2005.
- M. R. Pearlman et al., "The ILRS: approaching 20 years and planning for the future", *Journal of Geodesy* 93, 2019,
  pp. 2161–2180.
- G. Petit, B. Luzum (eds.), *IERS Conventions (2010)*, IERS Technical Note 36, 2010 (ITRF and its rotation to the
  celestial axes).
