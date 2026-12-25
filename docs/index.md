# SBody

SBody computes stellar orbits and traces light in black hole spacetimes.
Use it to predict where a star appears on a distant observer's screen
and how its light changes along the orbit.

## Run an example

- [Build the command-line program](getting_started.md) and
  [sample a stellar orbit](getting_started.md#sample-orbit) in Schwarzschild
  spacetime. The example writes 100 samples to a CSV file.
- [Enable the Python bindings](getting_started.md#python-bindings)
  and [trace a photon](getting_started.md#trace-photon) with `sbopy.fast_trace`
  to find its emission time and screen coordinates.

## Interpret the results

The [physics and numerics guide](methods.md) connects the orbit output to
the equations used in the calculation.

- Check the [units and coordinate conventions](physics/metrics.md) for a metric.
- Calculate [observed flux](physics/observables.md) from the source spectrum,
  frequency shift, and magnification.
- [Interpolate an orbit](numerical_methods/interpolation.md) across the
  azimuthal branch cut.

## Work with the C++ library

Browse the [C++ API reference](cpp/index.rst) or go directly to the classes
that define the [spacetime](cpp/metric.rst), evolve the
[orbit](cpp/object.rst), and [trace light to the observer](cpp/view.rst).

```{toctree}
:hidden:
:glob:
:maxdepth: 2

getting_started
methods
*/index
```
