# Time and frames

This page says how lunorbit holds an epoch, converts it between time scales, and turns vectors between inertial, Earth-,
Moon- and body-fixed axes, and how it reads the ephemerides. In Python this is `lunorbit.Epoch` and `lunorbit.time`
([guide](../guide/time.md), [reference](../api/time.md)) and a `Universe`'s `state`, `rotation` and `transform`
([guide](../guide/universe.md), [reference](../api/universe.md)). The keys of a universe's document are on
[its page](../reference/universe.md).

Units are km, km/s, s and rad. The elementary rotations turn the axes, not the vector:

$$
R_1(\varphi) = \begin{pmatrix} 1 & 0 & 0 \\ 0 & c & s \\ 0 & -s & c \end{pmatrix}, \quad
R_2(\varphi) = \begin{pmatrix} c & 0 & -s \\ 0 & 1 & 0 \\ s & 0 & c \end{pmatrix}, \quad
R_3(\varphi) = \begin{pmatrix} c & s & 0 \\ -s & c & 0 \\ 0 & 0 & 1 \end{pmatrix},
\quad c = \cos\varphi, \ s = \sin\varphi .
$$

## Epochs

An epoch is a duration since 2000-01-01T00:00:00 of its own time scale. The duration is two 64-bit integers, whole
seconds $s$ and attoseconds $a$:

$$
d = s + a \cdot 10^{-18}\ \mathrm{s}, \qquad 0 \le a < 10^{18} .
$$

Every duration has one representation, so equality is exact. Sums and differences of durations are integer arithmetic.
Two roundings remain, both where a Python `float` enters or leaves:

- `epoch + seconds` adds the attosecond nearest to the float (up to $4 \cdot 10^{11}$ s in size);
- `epoch - epoch` forms the exact difference and rounds it once, to the nearest float.

The engine never forms one large floating-point time. The ephemeris argument, TDB seconds past J2000.0, is passed on as
whole seconds and a fraction: a single double near $8 \cdot 10^{8}$ s resolves only $1.2 \cdot 10^{-7}$ s.

Dates are proleptic Gregorian, years 0000 to 9999 in Python, converted with Hinnant's day-count algorithm. The texts
read are the CCSDS calendar and day-of-year forms, and days since 2000-01-01T00:00:00 of the scale (`9556.5 TDB`), the
latter not in UTC.

## Time scales

| Scale | Relation | Exact |
|---|---|---|
| TAI | the base of the four atomic scales | yes |
| TT | $\mathrm{TT} = \mathrm{TAI} + 32.184\ \mathrm{s}$ | yes |
| GPS | $\mathrm{GPS} = \mathrm{TAI} - 19\ \mathrm{s}$ | yes |
| UTC | $\mathrm{UTC} = \mathrm{TAI} - \Delta\mathrm{AT}$, the IERS's leap seconds | yes |
| TDB | $\mathrm{TDB} = \mathrm{TT} + P(t)$, the series below | to about 10 µs |

**Leap seconds.** $\Delta\mathrm{AT}$ comes from a table compiled into the library: 28 entries, from 10 s on 1972-01-01
to 37 s on 2017-01-01. After the last entry its value applies. UTC before 1972 is an error. `23:59:60` is read and
written, and a day that ends in a leap second has 86 401 s.

**TDB.** The dynamics run in TDB. $P$ is the truncated series of USNO Circular 179, equation 2.6, for the geocentre,
with $t$ in Julian centuries of TT since J2000.0 and the angles in radians:

$$
\begin{aligned}
P(t) = {} & 0.001657 \sin(628.3076\,t + 6.2401) + 0.000022 \sin(575.3385\,t + 4.2970) \\
 & + 0.000014 \sin(1256.6152\,t + 6.1969) + 0.000005 \sin(606.9777\,t + 4.0212) \\
 & + 0.000005 \sin(52.9691\,t + 0.4444) + 0.000002 \sin(21.3299\,t + 5.5431) \\
 & + 0.000010\,t \sin(628.3076\,t + 4.2490) \quad [\mathrm{s}] .
\end{aligned}
$$

It is within 6.9 µs of ERFA's `dtdb` (the full Fairhead and Bretagnon series) from 1990 to 2050. 7 µs is 0.5 nrad of
Earth rotation, about 3 mm in low Earth orbit. In Python the way back, TDB to TT, inverts the series by fixed-point
iteration, so that an epoch taken to TDB and back is the same epoch. In about three of $10^{10}$ cases it is the
neighbouring value, tens of attoseconds off.

**Comparison.** Two epochs of one scale compare exactly. UTC, TAI, TT and GPS epochs compare on TAI, also exactly. An
epoch in TDB and one in another scale compare in TDB.

**Day numbers.** `Epoch.mjd`, `Epoch.jd` and `Epoch.days` are floats in the epoch's own scale. A float MJD resolves
about 1 µs, a float JD about 40 µs. In UTC the day's fraction is taken over that day's own length, as SOFA does.

**Checks.** UTC to TAI agrees with ERFA's `dtf2d` and `utctai` to $10^{-10}$ s, which is the resolution of ERFA's
two-part date. $\Delta\mathrm{AT}$ agrees with `dat` on every day from 1972 to 2026.

## Inertial axes

ICRF's axes are the inertial axes of every computation. Two other names have the same orientation here: GCRF, and frame
1 ("J2000") of the SPK and PCK files, as in SPICE.

EME2000, the mean equator and equinox of J2000.0, differs by the constant frame bias. It is used where an orbit file or
another message names it, and is not among a universe's axes:

$$
\mathbf{r}_{\mathrm{EME2000}} = B\,\mathbf{r}_{\mathrm{GCRF}}, \qquad
B = R_1(-\eta_0)\,R_2(\xi_0)\,R_3(\mathrm{d}\alpha_0),
$$

with $\xi_0 = -16.6170$ mas, $\eta_0 = -6.8192$ mas and $\mathrm{d}\alpha_0 = -14.6$ mas (Kaplan 2005, section 3.5). The
turn is 23 mas: 0.8 m at 7000 km from the Earth's centre, 4.7 m at the geostationary radius. $B$ agrees with Kaplan's
printed matrix, equation 3.4.

## The Earth: ITRF

The transformation is the CIO-based one of the IERS Conventions (2010), with the IAU 2006/2000A precession-nutation:

$$
\mathbf{r}_{\mathrm{ICRF}} = Q(t)\,R(t)\,W(t)\,\mathbf{r}_{\mathrm{ITRF}} .
$$

**Polar motion.** With $x_p$, $y_p$ the pole's coordinates, $t$ in Julian centuries since J2000.0 and the TIO locator
$s' = -47\ \text{µas} \cdot t$:

$$
W = R_3(-s')\,R_2(x_p)\,R_1(y_p) .
$$

**Earth rotation.** $R = R_3(-\theta)$ with the Earth rotation angle, $T_u$ the UT1 Julian date less 2451545.0:

$$
\theta = 2\pi\,(0.7790572732640 + 1.00273781191135448\,T_u) .
$$

Whole days and their fraction are kept apart, as in ERFA.

**Precession and nutation.** With $X$, $Y$ the coordinates of the celestial intermediate pole (CIP) and $s$ the CIO
locator:

$$
Q = \begin{pmatrix} 1 - aX^2 & -aXY & X \\ -aXY & 1 - aY^2 & Y \\ -X & -Y & 1 - a(X^2 + Y^2) \end{pmatrix} R_3(s),
\qquad a = \frac{1}{1 + \sqrt{1 - X^2 - Y^2}} .
$$

$X$, $Y$ and $s + XY/2$ are the series of the IERS's electronic tables 5.2a, 5.2b and 5.2d, every term of them: a
polynomial in $t$ plus

$$
\sum_j \sum_i \left( a_{s,i} \sin \mathrm{ARG}_i + a_{c,i} \cos \mathrm{ARG}_i \right) t^j ,
$$

$\mathrm{ARG}_i$ being integer combinations of the 14 fundamental arguments (Delaunay's five, the eight planets'
longitudes and the general precession). The observed offsets $\mathrm{d}X$, $\mathrm{d}Y$ are added to $X$ and $Y$
after $s$ is formed.

**Earth orientation parameters.** $x_p$, $y_p$, $\mathrm{UT1} - \mathrm{UTC}$, $\mathrm{d}X$ and $\mathrm{d}Y$ are read
from the IERS's `finals2000A` file, its Bulletin A columns, rapid and predicted values alike. Empty $\mathrm{d}X$,
$\mathrm{d}Y$ count as zero. Each is interpolated by a cubic (Lagrange's, through the four surrounding days), as the
IERS's routine `interp` does. The UT1 series is interpolated as $\mathrm{UT1} - \mathrm{TAI}$, which has no jump at a
leap second. An epoch outside the file, or within a day of either end, is an error. Nothing is extrapolated.

**In a flight.** Series and interpolation are evaluated before the flight, not in it. For each UTC day of the dynamics'
`span` seven quantities ($X + \mathrm{d}X$, $Y + \mathrm{d}Y$, $s$, $\mathrm{UT1} - \mathrm{TDB}$, $x_p$, $y_p$,
$\mathrm{TDB} - \mathrm{TT}$) are fitted with Chebyshev series of degree 12. An epoch outside the span is an error. The
rate $\dot{R}$ of the whole matrix is its derivative by automatic differentiation in time, not a separate formula.

**Accuracy.** Against ERFA and by self-consistency:

| Quantity | Reference | Difference |
|---|---|---|
| $X$, $Y$, 1990 to 2050 | `xys06a` | 1.9 µas, 0.06 mm on the Earth's surface |
| $s$ | `xys06a` | 0.004 µas |
| Earth rotation angle | `era00` | $4.4 \cdot 10^{-14}$ rad |
| The whole matrix | `c2ixys`, `pom00`, `c2tcio` | $1.05 \cdot 10^{-11}$ rad, 0.07 mm at 6400 km |
| The table, $\mathrm{UT1} - \mathrm{TDB}$ | the direct evaluation | $2 \cdot 10^{-13}$ s |
| The table, $X$, $Y$, $s$ | the direct evaluation | $2 \cdot 10^{-6}$ µas |
| The matrix's rate | central differences | $1.6 \cdot 10^{-13}$ rad/s |

The difference in $X$, $Y$ is the truncation of the IERS's tables at 0.1 µas a term. These figures are the
computation's. The Earth orientation parameters' own errors, above all those of predicted UT1, are larger.

## The axes a universe names

`icrf` is always there. A universe's `axes` add three types:

| `type` | $x$, $y$, $z$ | `model` |
|---|---|---|
| `body_fixed` | turning with the body | `itrf` (the Earth), `pa` or `me` (the Moon), `iau` (any body of the text PCK) |
| `equator` | $z$ along the body's pole, $x$ ICRF's $x$ projected onto the equator, $y = z \times x$ | as above; for the Earth $z$ is the CIP |
| `rotating` | $x$ from `body` to `secondary`, $z$ along their orbit's normal | none |

`equator` and `rotating` axes are of date, or fixed at an `epoch`. Fixed axes have no rate.

For the Earth's equator of date, $z = (X,\ Y,\ 1 - a(X^2 + Y^2))$. It does not follow ITRF's $z$, which polar motion
takes off the CIP (0.4 arcseconds in 2026) and around it once a day.

**Turning with two bodies.** With $\mathbf{r}$, $\mathbf{v}$ the second body's state about the first, from the
ephemerides (or from the circles of a [three-body dynamics](three-body.md)):

$$
\hat{\mathbf{x}} = \frac{\mathbf{r}}{|\mathbf{r}|}, \qquad
\hat{\mathbf{z}} = \frac{\mathbf{r} \times \mathbf{v}}{|\mathbf{r} \times \mathbf{v}|}, \qquad
\hat{\mathbf{y}} = \hat{\mathbf{z}} \times \hat{\mathbf{x}} .
$$

**States in turning axes.** With $R$ the rotation from axes A to axes B and $\dot{R}$ its rate:

$$
\begin{pmatrix} \mathbf{r}_B \\ \mathbf{v}_B \end{pmatrix} =
\begin{pmatrix} R & 0 \\ \dot{R} & R \end{pmatrix}
\begin{pmatrix} \mathbf{r}_A \\ \mathbf{v}_A \end{pmatrix} .
$$

A velocity in turning axes is thus the velocity relative to them. `Universe.transform` gives the 6 × 6 matrix,
`Universe.rotation` its $R$, `Universe.state` a body's or a station's state about `center` along `axes`. All are
geometric: no light time, no aberration.

**Stations.** A station is at rest in its body's fixed axes, at a geodetic latitude $\varphi$, longitude $\lambda$ and
height $h$ on the ellipsoid of equatorial radius $R_e$ and flattening $f$:

$$
\mathbf{r} = \begin{pmatrix} (n + h)\cos\varphi\cos\lambda \\ (n + h)\cos\varphi\sin\lambda \\
(n(1 - e^2) + h)\sin\varphi \end{pmatrix}, \qquad
n = \frac{R_e}{\sqrt{1 - e^2 \sin^2\varphi}}, \quad e^2 = f(2 - f) .
$$

## Bodies by the IAU's rotation models

Model `iau` is the form of the IAU's working group on cartographic coordinates, its constants read from a text PCK
(`BODYnnn_POLE_RA`, `_POLE_DEC`, `_PM` and the nutation-precession terms). With $T$ in Julian centuries and $d$ in days
of TDB since J2000.0:

$$
\begin{aligned}
\theta_j &= \sum_k J_{jk} T^k, &
\alpha_0 &= \sum_k a_k T^k + \sum_j A_j \sin\theta_j, \\
\delta_0 &= \sum_k b_k T^k + \sum_j B_j \cos\theta_j, &
W &= \sum_k w_k d^k + \sum_j C_j \sin\theta_j,
\end{aligned}
$$

$$
\mathbf{r}_{\mathrm{body}} = R_3(W)\,R_1(90^\circ - \delta_0)\,R_3(90^\circ + \alpha_0)\,\mathbf{r}_{\mathrm{ICRF}} .
$$

Polynomials in $\alpha_0$, $\delta_0$ and $W$ go to degree 2, and a body may have up to 32 angles
$\theta_j$ of degree 3. For the Sun, the planets and the Moon, 1952 to 2047, the rotation agrees with SPICE on
`pck00011.tpc` to the rounding of $W$: $8\varepsilon|W| + 10^{-14}$, $\varepsilon$ the double's rounding unit.

## The Moon

The Moon has two body-fixed frames, and its axes must name one:

- **`pa`**, the principal axes, in which lunar gravity fields are given;
- **`me`**, the mean Earth / polar axis frame, in which maps and sites are given.

The principal axes come from the lunar orientation integrated with the ephemeris: a binary PCK file, Chebyshev series
of three angles $\phi$, $\delta$, $w$ relative to J2000,

$$
\mathbf{r}_{\mathrm{PA}} = R_3(w)\,R_1(\delta)\,R_3(\phi)\,\mathbf{r}_{\mathrm{ICRF}} ,
$$

the rates from the series' derivatives. NAIF's frame kernel fixes ME in PA by three constant angles. For DE440:

$$
\mathbf{r}_{\mathrm{ME}} = \left( R_3(67.8526'')\,R_2(78.6944'')\,R_1(0.2785'') \right)^{\mathsf T}
\mathbf{r}_{\mathrm{PA}} .
$$

The two frames are 0.0289° apart, 875 m on the Moon's surface. A universe needs both files, `moon_pa_de440_200625.bpc`
among its `orientations` and `moon_de440_250416.tf` among its `constants`. The angles and the ephemeris then belong
together, because the frame kernel names the PCK frame it refers to. From frame kernels the library reads fixed-offset
frames, given by angles or by a matrix.

PA and ME agree with SPICE's `sxform` on the same files to rounding, $1.3 \cdot 10^{-12}$ at most over 100 epochs from
1950 to 2150.

Model `iau` also exists for the Moon. Compared with ME daily from 2000 to 2040 it is off by 72 m on average on the
surface, and by 154 m at most. Use it only where that is good enough.

## Ephemerides

SPK files (DAF, either byte order) are read natively. Two segment types are supported, in the frames J2000 and
ECLIPJ2000:

| Type | Content | Velocity |
|---|---|---|
| 2 | Chebyshev series of the position | the series' derivative |
| 3 | Chebyshev series of the position and of the velocity | its own series |

With `INIT`, `INTLEN` and $N$ the segment's start, record length and number of records, `MID` and `RADIUS` the record's,
and $t$ in TDB seconds past J2000.0:

$$
i = \min\left( \left\lfloor \frac{t - \mathrm{INIT}}{\mathrm{INTLEN}} \right\rfloor,\ N - 1 \right), \quad
\tau = \frac{t - \mathrm{MID}}{\mathrm{RADIUS}}, \quad
\mathbf{p} = \sum_k \mathbf{c}_k T_k(\tau), \quad
\mathbf{v} = \frac{1}{\mathrm{RADIUS}} \sum_k \mathbf{c}_k T_k'(\tau) ,
$$

summed by Clenshaw's recurrence. A state of one body about another is the sum of the segments up to their lowest common
centre: the Moon about the Earth is the Moon about the Earth-Moon barycentre less the Earth about it. Precedence is
SPICE's: a later file before an earlier one, a later segment of a file before an earlier one. An epoch that no segment
covers is an error.

On 4050 states of DE432s the results are SPICE's to the last bit for a single segment, and within $3.5 \cdot 10^{-16}$
relative for a chain of them. Against CALCEPH they are within $7.6 \cdot 10^{-16}$ relative, the Moon within
$1.2 \cdot 10^{-10}$ km. These figures are the reader's. The ephemerides' own errors are their publisher's to state.

## TEME

Two-line elements are in TEME, the true equator and mean equinox of date. It is used for them alone, never as a
universe's axes. The way to ITRF follows Vallado et al. (2006): the IAU 1982 mean sidereal time at UT1, then polar
motion. See [the products' page](products.md).

## Limits

- **Sub-daily Earth orientation.** The ocean tides' and libration's diurnal and semi-diurnal terms are left out: up to
  about 0.05 ms in UT1 and 0.5 mas in the pole, a few centimetres in low Earth orbit.
- **Earth orientation data.** Only `finals2000A` is read. Its Bulletin B columns and the C04 series are not.
- **TDB.** The series holds for the geocentre, to about 10 µs. The observer's topocentric terms are left out, and TCG
  and TCB are not time scales of an `Epoch`. Nor is UT1.
- **Leap seconds** after the compiled table need a new release of the library.
- **Relativity of the axes.** GCRF and ICRF are taken as one orientation, and no scale factor between the geocentric and
  the barycentric coordinates is applied.
- **Stations** do not move in their axes: no plate motion, solid tide or loading.
- **SPK and PCK types** other than those above (SPK types 1, 5, 9, 13 and 21 among them), C-kernels, dynamic frames and
  frames given by quaternions are refused by name.

## References

- G. Petit and B. Luzum (eds.), *IERS Conventions (2010)*, IERS Technical Note 36, Verlag des Bundesamts für
  Kartographie und Geodäsie, Frankfurt am Main, 2010.
- G. H. Kaplan, *The IAU Resolutions on Astronomical Reference Systems, Time Scales, and Earth Rotation Models*, United
  States Naval Observatory Circular 179, 2005.
- L. Fairhead and P. Bretagnon, "An analytical formula for the time transformation TB-TT", *Astronomy and Astrophysics*
  229, 240–247, 1990 (the reference of the TDB series, through ERFA).
- B. A. Archinal et al., "Report of the IAU Working Group on Cartographic Coordinates and Rotational Elements: 2015",
  *Celestial Mechanics and Dynamical Astronomy* 130:22, 2018.
- X X Newhall, "Numerical representation of planetary ephemerides", *Celestial Mechanics* 45, 305–310, 1989.
- NAIF, *SPK Required Reading*, *DAF Required Reading*, *PCK Required Reading* and *Frames Required Reading*, the SPICE
  Toolkit's documentation, NASA Jet Propulsion Laboratory.
- D. A. Vallado, P. Crawford, R. Hujsak and T. S. Kelso, "Revisiting Spacetrack Report #3", AIAA 2006-6753, 2006.
- CCSDS, *Time Code Formats*, CCSDS 301.0-B-4, 2010.
- H. Hinnant, *chrono-Compatible Low-Level Date Algorithms*, 2013.
- ERFA, *Essential Routines for Fundamental Astronomy*, the free version of the IAU's SOFA library (the checks).
