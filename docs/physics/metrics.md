# Spacetime metrics

SBody uses geometrized units with $G=c=M=1$, where $M$ is the central
mass. One unit of length corresponds to $GM/c^2$ and one unit of time
to $GM/c^3$. The {cpp:class}`sbody::Unit` class converts physical quantities
to these internal units.

(met-03)=
## Schwarzschild coordinates

In coordinates $(t,r,\theta,\phi)$ with signature $(-,+,+,+)$,
{cpp:class}`sbody::Schwarzschild` uses the diagonal metric

$$
g_{\mu\nu} = \operatorname{diag}\left(
-\left(1-\frac{2}{r}\right),
\left(1-\frac{2}{r}\right)^{-1},
r^2,\ r^2\sin^2\theta
\right).
$$

The radial component diverges at $r=2$ in these coordinates.
The metric tensor routine returns `DIVISION_BY_ZERO` there.

## Polar angles and azimuth

SBody can store a physical polar angle $\theta \in [0,\pi]$ in a folded
coordinate. For a position in the standard chart, the folded value is

$$
\theta' =
\begin{cases}
  \theta & 0 \leq \theta \leq \pi/2,\\
  \theta-\pi & \pi/2 < \theta < \pi.
\end{cases}
$$

At the poles, `mapTheta` stores positive zero for the north pole and
negative zero for the south pole. Both compare equal to zero, so testing
`theta < 0` loses information. Use {cpp:func}`sbody::sinTheta` and
{cpp:func}`sbody::cosTheta` to obtain the physical sine and cosine.
On reaching a pole, the state retains the incoming meridian. Crossing
the axis changes the azimuth by $\pi$ and reverses the polar rate.

(met-12)=
### Azimuthal differences

{cpp:func}`sbody::wrapToPi` reduces an angular difference to $[-\pi,\pi)$.
In particular, both $+\pi$ and $-\pi$ map to $-\pi$.

(met-04)=
## Inner products and coordinate differences

{cpp:func}`sbody::Metric::dotProduct` evaluates $g_{\mu\nu}(p)x^\mu y^\nu$
at the supplied position $p$. {cpp:func}`sbody::Metric::distanceSquare`
uses the metric at the first state and computes

$$
s^2 = g_{\mu\nu}(x)\,\Delta x^\mu\,\Delta x^\nu .
$$

The displacement uses the physical polar angle difference and the
[wrapped azimuthal difference](#met-12). With `include_time` disabled,
both operations set the time components to zero, omitting the time-space
cross terms as well. For separated points, this local contraction does
not in general give the squared length of a geodesic between them.

## Model selection

The command-line option `--metric` selects a model by name.
The {cpp:func}`sbody::createMetric` factory uses the spin, charge,
NUT parameter or post-Newtonian order as appropriate. For Kerr it selects
the Schwarzschild implementation when the absolute spin is below the
fourth root of the scalar type's machine epsilon.

See the [metric reference](../cpp/metric.rst) for the available classes.
