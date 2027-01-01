# Orbit determination

This page says what `lunorbit.od` computes: a batch least squares fit of one arc to a spacecraft's GNSS navigation
fixes, the covariance of the estimate, and the prediction made from it. [Orbit determination in
Python](../guide/od.md) shows it at work, [the API page](../api/od.md) lists its names and [the run file's
reference](../reference/run.md) its keys. The dynamics are any of [the forces](forces.md); their derivatives are on
[the partials' page](partials.md).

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

## The unknowns

The vector $q$ holds, in this order:

| Unknown | Names | Scale without an a priori $\sigma$ |
|---|---|---|
| The state at the arc's start $t_0$, in ICRF's axes, always estimated | `x0[0]` to `x0[5]` | 1 km, 1 m/s |
| Parameters of the dynamics: one value, one per segment, or one per step | `Cd`, `aT[3]` | the value's size, or 1 |
| The antenna's offset, by component | `antenna[R]` | 1 m |
| The thrust of a finite burn, three components | `burn[0][T]` | 0.1 N |
| The velocity change of an impulsive manoeuvre, three components | `dv[0][T]` | 1 cm/s |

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
last linearisation. After `max_iterations` (10) without convergence the result comes back with `converged` false.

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

## The initial state

Without `x0` the first iterate comes from the fixes (`od.initial_state`). Those within 10 minutes of $t_0$ are rotated
to ICRF. A polynomial in time is fitted to each axis by least squares, of degree 8 or the number of fixes less 3,
whichever is lower; at least 6 fixes are needed. Its value and rate at $t_0$ are the state. The state alone is then
fitted by the method above to the first 30 minutes, with the parameters at their nominal values.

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

## Accuracy

Against simulated fixes of low orbits:

| Case | Result |
|---|---|
| The derivatives of the fixes against central differences | $7 \cdot 10^{-10}$ relative |
| No noise, the state 1 km and 1 m/s off at the start | positions to $10^{-9}$ km after 5 iterations |
| 20 draws of the noise: mean squared error over the formal variance, per unknown | 0.94; 99 % interval 0.75 to 1.29 |
| 3 % outliers of 50 m among fixes of 2 m | exactly the outliers left out |
| A burn of 3.2 cm/s in 12 hours of 1 m fixes every 30 s | $\sigma$ of 0.03, 0.009, 0.08 mm/s in R, T, N; within 1.4 $\sigma$ |
| The prediction's $\sigma$ against 250 draws, at its start and 3.5 hours later | within 4 % and 6 % |

These test the estimator. With real fixes the forces and the receiver set the accuracy, and the residuals by segment
show it.

## Limits

- The measurements are navigation fixes: no pseudoranges or carrier phases, and no receiver clock.
- The estimator is a batch. There is no sequential filter and no process noise; empirical accelerations per segment
  stand in for it.
- One arc of one spacecraft about the Earth is fitted at a time.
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
- G. Petit, B. Luzum (eds.), *IERS Conventions (2010)*, IERS Technical Note 36, 2010 (ITRF and its rotation to the
  celestial axes).
