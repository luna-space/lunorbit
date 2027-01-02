# Forces

The equations of motion of a flight, and every force a universe's dynamics can have: what is computed, with which
constants, and from which publication. The forces are classes of [`lunorbit.universe`](../api/universe.md) and entries
of a universe file's `forces` ([every key](../reference/universe.md#universedynamics)); the flights of
[`lunorbit.trajectory`](../api/trajectory.md) integrate them, as the page on [integration](integration.md) describes.

Units throughout: km, km/s, kg, s and rad. Thrust is in kN, which over kg gives km/s². A file may use other units; they
are converted when it is read.

| `type:` | Model | Source |
|---|---|---|
| `point_mass` | Newtonian gravity of the centre | |
| `zonal_j2` | The centre's $J_2$ alone, about ICRF's $z$ axis | Montenbruck and Gill (2000), section 3.2 |
| `spherical_harmonics` | The centre's field to degree and order 200, in its body-fixed axes | Montenbruck and Gill (2000), section 3.2 |
| `third_body` | Point mass of another body, direct and indirect term | Montenbruck and Gill (2000), section 3.3 |
| `solid_tides` | Solid Earth tides and the solid Earth pole tide, degrees 2 to 4 | IERS Conventions (2010), chapter 6 |
| `drag` | Constant-area drag in an atmosphere turning with the Earth; exponential or NRLMSISE-00 density | Bowring (1976); Picone et al. (2002) |
| `solar_radiation_pressure` | Constant-area radiation pressure with conical shadows | Montenbruck and Gill (2000), section 3.4 |
| `empirical` | Constant and once-per-revolution accelerations in orbital axes | |
| `thrust` | A thrust vector held in orbital axes or in ICRF, with its mass flow | |
| `cr3bp` | The circular restricted three-body problem, in inertial axes | |
| `bicircular` | The same with the Sun on a circle in the two bodies' plane | Simó et al. (1995) |

## The equations of motion

The state is the position $\mathbf{r}$ and the velocity $\mathbf{v}$ of the spacecraft relative to the centre of the
dynamics, along the axes of ICRF. The independent variable is TDB. The equations are

$$
\dot{\mathbf{r}} = \mathbf{v}, \qquad
\dot{\mathbf{v}} = \sum_k p_k \frac{m_{0,k}}{m} \mathbf{a}_k(t, \mathbf{r}, \mathbf{v}),
$$

with the terms summed in the order in which the document lists them.

- $p_k$ is the value of the parameter that the term names as its `scale`; without one it is 1. Any term but `empirical`,
  `thrust`, `cr3bp` and `bicircular` can have one. With `cd: 1` and `scale: Cd` the parameter `Cd` is the drag
  coefficient itself, and `cr: 1` with `scale: Cr` does the same for radiation pressure.
- $m_{0,k}/m$ applies to drag, radiation pressure and thrust alone. $m_{0,k}$ is the mass the term was written with and
  $m$ the spacecraft's current mass, so the term acts as its force over $m$.

The positions of the Sun, the Moon and the planets come from the ephemeris files of the universe, at the epoch of the
evaluation. They are geometric: no light time and no aberration. An epoch outside the span of the dynamics is an error,
not an extrapolation.

### The choice of the centre

The centre is one of the universe's bodies. `point_mass`, `zonal_j2`, `spherical_harmonics`, `solid_tides`, `drag`,
`empirical` and `thrust` refer to it, and their `body` must be the centre. `third_body` and `solar_radiation_pressure`
name another body. `drag` and `solid_tides` need the Earth as the centre.

The centre falls freely in the field of the other bodies, so the axes at it are not inertial. This is what the indirect
term of a [third body](#third-bodies) accounts for. A barycentre cannot be the centre, with one exception: `cr3bp` and
`bicircular` need the two bodies' barycentre as their centre.

Choose the body whose attraction dominates. The third-body term is exact about any centre, but a distant centre makes
the state's numbers large beside the distances that matter, and it turns the strongest attraction into a perturbation.
A trajectory changes the centre by giving its arcs different dynamics.

## Point mass

$$
\mathbf{a} = -\mu \frac{\mathbf{r}}{r^3}, \qquad r = \lvert\mathbf{r}\rvert,
$$

with $\mu$ the `gm` of the body. Every other gravity term of the centre leaves the central term out, so a dynamics with
`zonal_j2` or `spherical_harmonics` needs a `point_mass` beside it.

## J2 alone

$$
\mathbf{a} = -\frac{3}{2} J_2 \frac{\mu R^2}{r^5}
\begin{pmatrix}
x (1 - 5 z^2/r^2) \\
y (1 - 5 z^2/r^2) \\
z (3 - 5 z^2/r^2)
\end{pmatrix},
$$

with the body's `gm`, `radius` ($R$) and `j2`. $J_2$ is the unnormalised coefficient, $J_2 = -\sqrt{5} \bar C_{20}$.

The symmetry axis is the $z$ axis of ICRF, not the body's pole of date. For the Earth in 2026 the two are 0.145° apart.
A `spherical_harmonics` term of degree 2 and order 0 has the same form about the Earth's own axis.

`zonal_j2` and `spherical_harmonics` both contain $J_2$. One dynamics takes one of them for a body: with both, the
oblateness would count twice, and the model is refused.

## Spherical harmonics

The term adds degrees 2 to $N$ (`degree`, at most 200) and orders 0 to $M$ (`order`) of the potential

$$
U = \frac{GM}{R} \sum_{n=2}^{N} \sum_{m=0}^{\min(n,M)}
\left( \bar C_{nm} \bar V_{nm} + \bar S_{nm} \bar W_{nm} \right), \qquad
\bar V_{nm} + i \bar W_{nm} = \bar E_{nm} =
\left( \frac{R}{r} \right)^{n+1} N_{nm} P_{nm}(\sin\varphi) e^{i m \lambda},
$$

in the body-fixed axes, with $\varphi$ and $\lambda$ the planetocentric latitude and the longitude. $GM$ and $R$ are
those of the field file's own header. They scale degrees 2 and above; the central term uses the body's `gm`. Degrees 0
and 1 of the file are not used.

**Normalisation.** The coefficients are fully normalised, without the Condon-Shortley phase:

$$
N_{nm} = \sqrt{ (2 - \delta_{0m}) (2n+1) \frac{(n-m)!}{(n+m)!} }.
$$

**Recursion.** The harmonics are computed in Cartesian form, normalised throughout, with $\hat x = xR/r^2$,
$\hat y = yR/r^2$, $\hat z = zR/r^2$ and $\rho = R^2/r^2$:

$$
\begin{aligned}
\bar E_{00} &= R/r, \\
\bar E_{mm} &= \sqrt{\frac{f_m (2m+1)}{2m}} (\hat x + i \hat y) \bar E_{m-1,m-1},
\qquad f_1 = 2, \quad f_m = 1 \text{ for } m > 1, \\
\bar E_{nm} &= \sqrt{\frac{(2n-1)(2n+1)}{(n-m)(n+m)}} \hat z \bar E_{n-1,m}
- \sqrt{\frac{(2n+1)(n+m-1)(n-m-1)}{(2n-3)(n+m)(n-m)}} \rho \bar E_{n-2,m}.
\end{aligned}
$$

No factorial is evaluated, and there is no singularity at the poles. The gradient of each $\bar E_{nm}$ is a combination
of the harmonics of degree $n+1$:

$$
\begin{aligned}
R \partial_z \bar E_{nm} &= -\sqrt{\frac{(2n+1)(n+m+1)(n-m+1)}{2n+3}} \bar E_{n+1,m}, \\
R (\partial_x + i \partial_y) \bar E_{nm} &=
-\sqrt{\frac{g_m (2n+1)(n+m+1)(n+m+2)}{2n+3}} \bar E_{n+1,m+1}, \\
R (\partial_x - i \partial_y) \bar E_{nm} &=
\sqrt{\frac{h_m (2n+1)(n-m+1)(n-m+2)}{2n+3}} \bar E_{n+1,m-1} \quad (m \ge 1),
\end{aligned}
$$

with $g_0 = 1/2$, $h_1 = 2$ and every other $g_m$ and $h_m$ equal to 1. So the acceleration needs the harmonics to
degree $N+1$. The gradient of the acceleration, which the [partials](partials.md) use, applies the same identities twice
and needs degree $N+2$.

**Axes.** With $\mathbf{Q}$ the rotation from the body-fixed axes to ICRF at the epoch of the evaluation,
$\mathbf{a} = \mathbf{Q} \nabla U(\mathbf{Q}^T \mathbf{r})$. The Earth's field turns with ITRF, from the universe's
`earth_orientation`. Another body's field names its axes as `model`: `pa` or `me` for the Moon (principal axes, or mean
Earth and rotation axis), `iau` for a body's IAU rotation model. The axes must be those the field was made in, which the
file's documentation states. [Time and frames](time-and-frames.md) describes the rotations.

**Files.** ICGEM `.gfc` files and SHADR tables of the Planetary Data System, fully normalised.

**Yearly rates.** A coefficient with a reference epoch and a yearly rate in an ICGEM file (`gfct` with `trnd` or `dot`)
follows the time,

$$
\bar C_{nm}(t) = \bar C_{nm}(t_0) + \dot{\bar C}_{nm} (t - t_0) / (365.25 \text{ d}),
$$

at each evaluation's own epoch $t$, and the partials against the epoch hold the rates' part. In EIGEN-5C these are
$\bar C_{20}$, $\bar C_{30}$, $\bar C_{40}$, $\bar C_{21}$ and $\bar S_{21}$. The term's `epoch` holds them at one epoch
instead. Between two flights of a low Earth orbit whose fields are held three years apart there are 7 cm after two days.
Files with periodic terms (`acos`, `asin`) are refused.

**Tide system.** The coefficients are used as the file gives them. No conversion between tide-free, zero-tide and
mean-tide systems is made. The system is read from the file and matters to the solid tides only.

## Third bodies

With $\mathbf{s}$ the body's position relative to the centre and $\mathbf{d} = \mathbf{s} - \mathbf{r}$,

$$
\mathbf{a} = \mu_b \left( \frac{\mathbf{d}}{d^3} - \frac{\mathbf{s}}{s^3} \right).
$$

The first term is the direct attraction on the spacecraft, the second the attraction on the centre, whose acceleration
the axes share. The difference is evaluated as it is written, in double precision. It is not rearranged to avoid the
cancellation of the two terms where $r$ is small beside $s$.

`indirect_oblateness: true` adds the attraction of the body on the centre's $J_2$,

$$
\mathbf{a} = \frac{\mu_b}{\mu} \mathbf{a}_{J_2}(\mathbf{s}),
$$

with $\mathbf{a}_{J_2}$ the formula of [J2 alone](#j2-alone) and $\mu$, $R$ and $J_2$ the centre's. It is off by
default. For the Moon's pull on the Earth it is of the order of 1e-14 km/s².

Third bodies are point masses. The figure of the Earth is not modelled in a dynamics about the Moon, nor the Moon's in
one about the Earth.

## Solid tides

The attraction of the Moon and the Sun deforms the Earth, and the deformation changes its field. The term computes the
changes $\Delta\bar C_{nm}$, $\Delta\bar S_{nm}$ of degrees 2 to 4 by chapter 6 of the IERS Conventions (2010), in its
update of 1 February 2018. It then evaluates them as a field of degree and order 4 in ITRF, by the recursion above.

With $(X_j, Y_j, Z_j)$ the unit vector to body $j$ in ITRF, $\rho_j = R/s_j$ and $\mu_j = GM_j/GM$, let

$$
A_{nm} - i B_{nm} = \sum_j \mu_j \rho_j^{n+1} N_{nm} P_{nm}(Z_j) e^{-i m \lambda_j}.
$$

**Step 1**, the same Love numbers at every frequency, for degrees 2 and 3:

$$
\Delta\bar C_{nm} - i \Delta\bar S_{nm} = \frac{k_{nm}}{2n+1} (A_{nm} - i B_{nm}),
$$

and for the changes of degree 4 that the degree 2 tide raises, $m = 0, 1, 2$:

$$
\Delta\bar C_{4m} - i \Delta\bar S_{4m} = \frac{k^{(+)}_{2m}}{5} (A_{2m} - i B_{2m}).
$$

The Love numbers are those of the anelastic Earth (IERS Table 6.3):

| $n$ | $m$ | $k_{nm}$ | $k^{(+)}_{nm}$ |
|---|---|---|---|
| 2 | 0 | 0.30190 | −0.00089 |
| 2 | 1 | 0.29830 − 0.00144 i | −0.00080 |
| 2 | 2 | 0.30102 − 0.00130 i | −0.00057 |
| 3 | 0, 1, 2 | 0.093 | |
| 3 | 3 | 0.094 | |

**Step 2**, the frequency dependence of $k_{2m}$ (`frequency_dependence`, on by default). All the constituents of IERS
Tables 6.5b (21, $m = 0$), 6.5a (48, $m = 1$) and 6.5c (2, $m = 2$) are summed, with the in-phase and out-of-phase
amplitudes $ip_f$ and $op_f$:

$$
\begin{aligned}
\Delta\bar C_{20} &\mathrel{+}= \sum_f (ip_f \cos\theta_f - op_f \sin\theta_f), \\
\Delta\bar C_{21} &\mathrel{+}= \sum_f (ip_f \sin\theta_f + op_f \cos\theta_f), \qquad
\Delta\bar S_{21} \mathrel{+}= \sum_f (ip_f \cos\theta_f - op_f \sin\theta_f), \\
\Delta\bar C_{22} &\mathrel{+}= \sum_f ip_f \cos\theta_f, \qquad
\Delta\bar S_{22} \mathrel{-}= \sum_f ip_f \sin\theta_f.
\end{aligned}
$$

The argument is $\theta_f = m (\theta_g + \pi) - \sum_k N_{f,k} F_k$, with $\theta_g$ the Greenwich mean sidereal time,
$F_k$ the Delaunay arguments and $N_{f,k}$ the tables' multipliers.

**Step 3**, the permanent tide, for a field whose file says `zero_tide` only:

$$
\Delta\bar C_{20} \mathrel{-}= (4.4228 \times 10^{-8}) (-0.31460) (0.30190).
$$

**Pole tide** (`pole_tide`, on by default), with the pole's coordinates and the secular pole in arcseconds:

$$
\begin{aligned}
\Delta\bar C_{21} &\mathrel{+}= -1.333 \times 10^{-9} (m_1 + 0.0115 m_2), \\
\Delta\bar S_{21} &\mathrel{+}= -1.333 \times 10^{-9} (m_2 - 0.0115 m_1), \\
m_1 &= x_p - x_s, \qquad m_2 = -(y_p - y_s).
\end{aligned}
$$

The secular pole, in milliarcseconds with $t$ the epoch in years, is $x_s = 55.0 + 1.677 (t - 2000)$ and
$y_s = 320.5 + 3.460 (t - 2000)$.

$GM$, $R$ and the tide system are those of the `spherical_harmonics` field. It must declare itself `tide_free` or
`zero_tide`; any other value is an error. Without a field they are the body's `gm` and `radius`, and the field counts as
tide-free.

At 400 km the term moves the spacecraft by about 13 m in a day: 11 m along the track and 8 m across it.

## Drag

$$
\mathbf{a} = -\frac{1}{2} c_D \frac{A}{m} \rho \lvert\mathbf{v}_r\rvert \mathbf{v}_r, \qquad
\mathbf{v}_r = \mathbf{v} - \mathbf{W} \mathbf{r}, \qquad \mathbf{W} = \dot{\mathbf{Q}} \mathbf{Q}^T,
$$

with $c_D$, $A$ and $m$ the term's `cd`, `area` and mass, and $\mathbf{Q}$ the rotation from ITRF to ICRF. The
atmosphere turns rigidly with ITRF. There are no winds. The area does not depend on the attitude, and there is no lift.

The density depends on the geodetic height above the ellipsoid of the body's `shape`. Height and latitude are found by
Bowring's method with two iterations.

### Exponential density

$$
\rho = \rho_0 \exp\left( -\frac{h - h_0}{H} \right),
$$

with `reference_density`, `reference_height` and `scale_height`. One layer, constant in time.

### NRLMSISE-00

The density is the effective total mass density for drag of NRL's model (the output of its routine GTD7D), which
includes anomalous oxygen. Every switch of the model is on. The inputs are:

| Input | Value |
|---|---|
| Height, latitude, longitude | Geodetic, on the body's `shape` |
| Day of the year, seconds of the day | UT1 |
| Local solar time | The UT1 hours plus the longitude over 15° |
| F10.7 | Observed, of the previous day |
| Mean F10.7 | Observed, the 81-day mean centred on the day |
| Ap array | The day's Ap; the 3-hour ap at $t$ and 3, 6 and 9 hours before; the means of the eight 3-hour values from 12 to 33 and from 36 to 57 hours before |

"Observed" means not adjusted to 1 au. With `daily_ap: true` the model takes the magnetic activity from the day's Ap
alone. This is another branch of NRL's model, with coefficients of its own.

The indices come from CelesTrak's `SW-All.csv`. Its daily rows must cover the span of the dynamics from four days
before the start to a day after the end. Predicted daily rows are used as they are given. The monthly predictions at the
end of the file have no Ap and are not used.

The indices are piecewise constant, as the model defines them. The density therefore steps at 0 h UT1 and every three
hours. The integrator does not stop at those steps, which costs about 0.1 m per day in a low orbit.

## Solar radiation pressure

With $\mathbf{x} = \mathbf{r} - \mathbf{s}_\odot$ the position relative to the Sun,

$$
\mathbf{a} = \nu c_R \frac{A}{m} P \left( \frac{\mathrm{au}}{\lvert\mathbf{x}\rvert} \right)^2
\frac{\mathbf{x}}{\lvert\mathbf{x}\rvert}, \qquad
P = 4.56 \times 10^{-6} \text{ N/m}^2, \qquad \mathrm{au} = 149\ 597\ 870.7 \text{ km}.
$$

The area does not depend on the attitude. `cr` is 1 for a surface that absorbs all the light. A dynamics has at most one
such term.

### The shadow

$\nu$ is the part of the Sun's disc that the `occulters` leave visible. The list holds at most four bodies, the centre
among them or not; without it there is no shadow. Each body is a sphere of its shape's equatorial radius, and the Sun's
disc is uniformly bright.

Seen from the spacecraft, let $\mathbf{u}$ point to the Sun and $\mathbf{w}$ to the occulter. The discs' apparent radii
and their separation are

$$
a = \arcsin\frac{R_\odot}{u}, \qquad
b = \arcsin\frac{R_o}{w}, \qquad
c = \mathrm{atan2}(\lvert\mathbf{u} \times \mathbf{w}\rvert, \mathbf{u} \cdot \mathbf{w}).
$$

| Case | Condition | $\nu$ |
|---|---|---|
| Sunlight | $c \ge a + b$ | 1 |
| Umbra | $c \le b - a$ | 0 |
| Annular | $c \le a - b$ | $1 - b^2/a^2$ |
| Penumbra | otherwise | $1 - S/(\pi a^2)$ |

The overlap of the two discs, taken as flat, is

$$
\begin{aligned}
S &= a^2 \mathrm{atan2}(y, x) + b^2 \mathrm{atan2}(y, c - x) - c y, \\
x &= \frac{(c-b)(c+b) + a^2}{2c}, \qquad y = \sqrt{(a-x)(a+x)}.
\end{aligned}
$$

With arctangents in place of arccosines it stays accurate near the contacts. With several occulters $\nu$ is the product
of their factors. That is exact unless two bodies cover the same part of the Sun.

The integrator ends a step at every contact of a shadow: see [integration](integration.md#shadow-contacts).

## Empirical accelerations

With $\mathbf{n} = \mathbf{r} \times \mathbf{v}$, the axes are radial, along-track and cross-track:

$$
\hat{\mathbf{R}} = \mathbf{r}/r, \qquad \hat{\mathbf{N}} = \mathbf{n}/\lvert\mathbf{n}\rvert, \qquad
\hat{\mathbf{T}} = \hat{\mathbf{N}} \times \hat{\mathbf{R}}.
$$

The along-track axis is perpendicular to the radius. It is the velocity's direction on a circular orbit only. The
acceleration is

$$
\mathbf{a} = \sum_{e = R,T,N} (a_e + c_e \cos u + s_e \sin u) \hat{\mathbf{e}},
$$

with $u$ the argument of latitude, counted from the ascending node on ICRF's equator:

$$
\cos u = \frac{\hat R_y \hat N_x - \hat R_x \hat N_y}{\sin i}, \qquad
\sin u = \frac{\hat R_z}{\sin i}, \qquad
\sin i = \sqrt{\hat N_x^2 + \hat N_y^2}.
$$

Each of the nine numbers is a parameter of the dynamics, in km/s². The document names them: `radial`, `along_track` and
`cross_track` for the constants, with `_cos` and `_sin` after the name for the amplitudes. The once-per-revolution terms
are undefined for an orbit in ICRF's equator.

## Thrust and the mass

Thrust enters in two ways: an arc of a trajectory has an engine and a law for its direction, or a dynamics has a
`thrust` term with fixed components.

### An arc under thrust

With $F$ the thruster's `thrust`, $I_{sp}$ its `specific_impulse` and $\hat{\mathbf{d}}$ the direction of the arc's law,

$$
\mathbf{a} = \frac{F}{m} \hat{\mathbf{d}}, \qquad
\dot m = -\frac{F}{g_0 I_{sp}}, \qquad g_0 = 9.80665 \text{ m/s}^2,
$$

while the engine is on. The flow is constant, so the mass is not integrated. It is linear in time,
$m(t) = m_s + \dot m (t - t_s)$, from the epoch $t_s$ at which the engine came on. Drag and radiation pressure see the
same mass.

The laws use three axes, along ($\hat{\mathbf{A}}$), outward ($\hat{\mathbf{O}}$) and momentum ($\hat{\mathbf{H}}$). In
`rtn` and `tnw`, $\hat{\mathbf{H}} = \mathbf{r} \times \mathbf{v} / \lvert\mathbf{r} \times \mathbf{v}\rvert$, about the
centre of the arc's dynamics:

| `frame` | $\hat{\mathbf{A}}$ | $\hat{\mathbf{O}}$ | $\hat{\mathbf{H}}$ |
|---|---|---|---|
| `rtn` | $\hat{\mathbf{H}} \times \hat{\mathbf{O}}$ | $\mathbf{r}/r$ | the orbital momentum's |
| `tnw` | $\mathbf{v}/v$ | $\hat{\mathbf{A}} \times \hat{\mathbf{H}}$ | the orbital momentum's |
| `icrf` | $x$ | $y$ | $z$ |

| Law | Direction |
|---|---|
| `along_track` | $\hat{\mathbf{A}}$ of `rtn` |
| `spherical` | $\cos\beta (\cos\alpha \hat{\mathbf{A}} + \sin\alpha \hat{\mathbf{O}}) + \sin\beta \hat{\mathbf{H}}$, with $\alpha$ `in_plane` and $\beta$ `out_of_plane`; in `icrf` a right ascension and a declination |
| `stereographic` | $(2u \hat{\mathbf{O}} + 2w \hat{\mathbf{H}} + (1 - u^2 - w^2) \hat{\mathbf{A}}) / (1 + u^2 + w^2)$ |
| `costates` | Along $\lambda_p \partial(\ln p)/\partial\mathbf{v} + \sum_j \lambda_j \partial e_j/\partial\mathbf{v}$, with $p$ and $e_j = f, g, h, k$ the osculating modified equinoctial elements in the law's `axes` and the costates $\lambda$ linear in time between nodes; see [low-thrust transfers](low-thrust.md) |

**A share of each revolution.** With `fraction` $\phi$ below 1 the engine is on where
$\cos^2 u \ge \cos^2(\pi\phi/2)$, with $u$ the argument of latitude from the node on the equator of the arc's `axes`.
This gives two arcs a revolution, centred on the nodes. $\phi$ is a share of the angle, and of the time on a circular
orbit only.

**In the shadow.** With `eclipses: coast` the engine is off where $\nu$ is below `light_threshold`, one half by default.
The dynamics then needs a radiation pressure term with occulters, whose shadow factor it is. Without the key the engine
runs through eclipses.

### An impulse

An impulse adds `delta_v` along its law, in the axes of the state before it. With a thruster the mass after it is

$$
m^+ = m^- \exp\left( -\frac{\Delta v}{g_0 I_{sp}} \right).
$$

Without one the mass falls by `mass_drop`, if it is given.

### The `thrust` term of a dynamics

Three parameters in kN are the components of $\mathbf{F}$. They are held in the axes of the
[empirical accelerations](#empirical-accelerations) (`radial`, `along_track`, `cross_track`) or fixed in ICRF (`x`, `y`,
`z`). The acceleration is $\mathbf{F}/m$ and the flow $-\lvert\mathbf{F}\rvert / (g_0 I_{sp})$.

## Circular three-body models

The primary and the secondary move on circles about their barycentre, in the $xy$ plane of ICRF, at the distance $l$ of
the document. The secondary is on $+x$ at the term's `epoch` $t_0$:

$$
n = \sqrt{\frac{\mu_1 + \mu_2}{l^3}}, \qquad
\hat{\mathbf{e}} = (\cos n(t - t_0), \sin n(t - t_0), 0), \qquad
\mathbf{r}_1 = -\frac{\mu_2}{\mu_1 + \mu_2} l \hat{\mathbf{e}}, \qquad
\mathbf{r}_2 = \frac{\mu_1}{\mu_1 + \mu_2} l \hat{\mathbf{e}}.
$$

The acceleration is written in the inertial axes, so it has no centrifugal or Coriolis term:

$$
\mathbf{a} = -\mu_1 \frac{\mathbf{r} - \mathbf{r}_1}{\lvert\mathbf{r} - \mathbf{r}_1\rvert^3}
- \mu_2 \frac{\mathbf{r} - \mathbf{r}_2}{\lvert\mathbf{r} - \mathbf{r}_2\rvert^3}.
$$

`bicircular` adds the Sun on a circle of radius $a_S$ (`sun_distance`) about the barycentre, at the angle
$\theta_S + n_S (t - t_0)$ with $n_S = \sqrt{(\mu_S + \mu_1 + \mu_2)/a_S^3}$ and $\theta_S$ the `sun_angle`. Its term is
a third body's, direct and indirect.

These terms are the whole gravity of their dynamics. Only thrust may stand beside them.
[The three-body problem](three-body.md) has the periodic orbits and the turning axes.

## Accuracy

Each force is tested against an evaluation made independently of the library. The table gives the largest difference in
the tests. It says how well the equations above are evaluated, not how well they describe nature.

| Quantity | Compared with | Largest difference |
|---|---|---|
| Field of 70 × 70, acceleration | The same sums at 40 digits | 4.8e-15 relative |
| Field of degree 200 of the Moon, acceleration | The same sums in extended precision | 1.4e-14 relative |
| Field of degree 2 and order 0 | The formula of `zonal_j2` | 9.2e-16 relative |
| Tides, coefficients at 12 epochs | The IERS formulas, with ERFA's rotation and arguments and SPICE's bodies | 1.1e-19 |
| Tides, the K1 constituent | The worked example of the IERS Conventions | equal to the printed digits |
| Tides, acceleration | As the coefficients | 1.9e-11 relative |
| Geodetic height, from the ground to geostationary height | An iteration at extended precision | 1.5e-11 km |
| Density of NRLMSISE-00, 312 points from 72.5 to 1000 km | NRL's published Fortran, compiled in double precision | 1.2e-15 relative |
| Drag with the exponential density, 40 states in low orbit | An evaluation with ERFA's rotation | 1.1e-12 relative |
| Shadow factor | The overlap of the discs integrated numerically | 6.4e-14 |
| Radiation pressure, in sunlight | An evaluation with SPICE's bodies | 5.0e-16 relative |
| Radiation pressure, in shadow | The same | 3.5e-14 of the value in sunlight |

## Limits

- **Not modelled:** relativistic corrections; ocean tides, the ocean pole tide and atmospheric tides; the tides of the
  Moon; the Earth's albedo and infrared radiation; winds; lift; areas that depend on the attitude; the figure of third
  bodies.
- **Drag** is for the Earth alone. The exponential density is good near its reference height only.
- **The quality of NRLMSISE-00** depends on the indices. In a prediction they are forecasts.
- **The shadow** has no refraction or absorption in the atmosphere, no flattening of the occulter and no limb darkening
  of the Sun.
- **Undefined directions.** The orbital axes have no direction where $\mathbf{r} \times \mathbf{v} = 0$. Arcs of thrust
  about the nodes and once-per-revolution accelerations need an orbit inclined to their equator. The geodetic height's
  derivative is undefined on the polar axis itself.

## References

- B. R. Bowring, "Transformation from spatial to geographical coordinates", *Survey Review* 23 (181), 1976.
- O. Montenbruck, E. Gill, *Satellite Orbits: Models, Methods and Applications*, Springer, 2000.
- G. Petit, B. Luzum (eds.), *IERS Conventions (2010)*, IERS Technical Note 36, Verlag des Bundesamts für Kartographie
  und Geodäsie, 2010; chapter 6 in its update of 1 February 2018.
- J. M. Picone, A. E. Hedin, D. P. Drob, A. C. Aikin, "NRLMSISE-00 empirical model of the atmosphere: Statistical
  comparisons and scientific issues", *Journal of Geophysical Research* 107 (A12), 1468, 2002.
- C. Simó, G. Gómez, À. Jorba, J. Masdemont, "The bicircular model near the triangular libration points of the RTBP", in
  *From Newton to Chaos*, Plenum Press, 1995.
