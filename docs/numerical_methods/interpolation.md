# Interpolation

## Linear interpolation

For two samples $(x_0,y_0)$ and $(x_1,y_1)$, `linearInterpolation`
uses the weights

$$
w_0 = \frac{x_1-x}{x_1-x_0}, \qquad
w_1 = \frac{x-x_0}{x_1-x_0}, \qquad
y(x) = w_0 y_0 + w_1 y_1.
$$

The same weights apply to every component of a vector. If $x_0=x_1$,
the routine returns the arithmetic mean $(y_0+y_1)/2$. Outside the
sample interval it extrapolates using the same line.

## Interpolating an orbit

Two nearby positions on opposite sides of the azimuthal branch cut can
have angles close to $+\pi$ and $-\pi$. Averaging those angles directly
would place the midpoint near azimuth zero.

{cpp:func}`sbody::interpolateSphericalPositionToCartesian` first converts
both eight-component states to Cartesian coordinates. If $C$ denotes this
conversion, the returned state at time $t$ is

$$
y_\mathrm{cart}(t) =
\frac{(t_1-t)C(y_0)+(t-t_0)C(y_1)}{t_1-t_0}.
$$

For equal sample times the routine averages the converted states.
See the {ref}`C++ interpolation overloads <cpp-interpolation>`
for the available output types.
