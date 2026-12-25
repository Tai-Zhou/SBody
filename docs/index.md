# SBody

SBody computes stellar orbits and traces light in black hole spacetimes.
Run the command-line program to sample an orbit, use `sbopy` to analyze
observations in Python, or call the C++ library directly.

- [Getting started](getting_started.md) covers installation and a first orbit.
- [Spacetime metrics](physics/metrics.md) explains the coordinate and unit conventions.
- [Flux and magnification](physics/observables.md) connects the source spectrum to the measured flux.
- [Interpolation](numerical_methods/interpolation.md) describes how to sample states between integration steps.
- [C++ reference](cpp/index.rst) connects the models to their implementations.

```{toctree}
:hidden:
:maxdepth: 2

getting_started
physics/metrics
physics/observables
numerical_methods/interpolation
cpp/index
```
