# Physics and numerics

Each row in the [orbit example](getting_started.md#sample-orbit) pairs
the state of a star with the light a distant observer receives from it.
Column numbers below start at one.

## Compare the orbit with its image

To plot the star's path, use the Cartesian coordinates $x,y,z$ in
columns 2–4. To plot the image on the observer's screen, use $\alpha,\beta$
in columns 13–14. SBody computes the screen coordinates by
[tracing a photon](cpp/view.rst) from the star to the observer.
If tracing fails, columns 13–17 are `NaN` and the orbital data remain available.

For a time series of the star's position, use the coordinate time in
column 9, in seconds. Column 1 measures the star's proper time in
[geometrized units](physics/metrics.md). Multiply it by $GM/c^3$ to
convert it to seconds, where $M$ is the central mass.

## Calculate the observed flux

For a source of known bolometric luminosity, multiply that luminosity by
the magnification in column 17 and divide by the inverse Doppler factor in
column 15. For flux density at a fixed observing frequency, the Doppler
factor instead determines where to evaluate the source spectrum.
See [flux and magnification](physics/observables.md#obs-03) for both equations.

## Estimate a position between samples

Two nearby points can have azimuths just below $+\pi$ and just above
$-\pi$. The [interpolation guide](numerical_methods/interpolation.md)
shows why SBody converts spherical states to Cartesian coordinates before
interpolating. The {ref}`C++ overloads <cpp-interpolation>` accept
several output types.

```{toctree}
:hidden:
:maxdepth: 1

physics/metrics
physics/observables
numerical_methods/interpolation
```
