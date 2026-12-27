# Getting started

## Build the command-line program

Start in the repository root with CMake 3.20 or newer, GCC 14 or newer
with C++23 support, and Boost 1.90 or newer. The first configuration
downloads CLI11 and indicators. OpenMP is optional.

```sh
cmake -S . -B build -DWITH_PYTHON=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build build --target sbody
./build/sbody --version
```

(sample-orbit)=
## Sample a stellar orbit

Run a one-hour Schwarzschild calculation with the default orbital elements.
Use a dedicated output directory because subsequent runs reuse the same filename.

```sh
./build/sbody --metric Schwarzschild --time 3600 --rec 100 --format CSV --dir data/quickstart
```

On success, `data/quickstart/mcmc test.csv` contains 100 rows of 17 values
without a header. The ninth column runs from 36 to 3600 seconds in steps
of 36 seconds. If ray tracing fails, the last five fields contain `NaN`.

| Columns (one-based) | Values |
| --- | --- |
| 1–4 | Proper time $\tau$ and Cartesian position $x,y,z$ in internal units |
| 5–8 | Derivatives of those four quantities with respect to coordinate time $t$ |
| 9 | Coordinate time in seconds |
| 10–12 | Energy, axial angular momentum and Carter constant |
| 13–14 | Screen coordinates $\alpha,\beta$ |
| 15 | Inverse Doppler factor $1/g = E_\mathrm{em}/E_\mathrm{obs}$ |
| 16 | Photon emission coordinate time in seconds with $t_\mathrm{obs}=r_\mathrm{obs}$ in internal units |
| 17 | Magnification |

Use `./build/sbody --help` to inspect the available options.
See [Spacetime metrics](physics/metrics.md) for the internal units.

(python-bindings)=
## Enable Python bindings

The default build enables `sbopy`. Use uv and a Python 3.14 environment with
development headers, pybind11 3.0 or newer and NumPy. By default the build
looks for `.venv/bin/python` in the repository root. To enable the bindings
in the build above and verify the import, run

```sh
cmake -S . -B build -DWITH_PYTHON=ON -DSBODY_PYTHON_EXECUTABLE="$PWD/.venv/bin/python"
cmake --build build --target sbopy
PYTHONPATH=build/python uv run python -c "import sbopy; print(sbopy.__version__)"
```

(trace-photon)=
### Trace a photon

Start Python with `PYTHONPATH=build/python uv run python`.
In this Schwarzschild example the observer and target lie in the equatorial
plane. Radii are in units of $GM/c^2$ and angles are in radians.

```python
from math import pi

import sbopy

ray = sbopy.fast_trace(
    r_observer=1e5, theta_observer=pi / 2,
    sin_theta_observer=1.0, cos_theta_observer=0.0,
    r_target=8.0, theta_target=pi / 2, phi_target=0.5,
)
if ray.size == 0:
    raise RuntimeError("Photon tracing failed")
state = ray[:8]
emission_time, alpha, beta = ray[8:]
```

The first eight entries describe the photon at the target. The last three
give its emission time in internal units and screen coordinates.
Reception occurs at $t_o = r_o + 2\ln r_o$ and $\lambda_o = r_o/(1-2/r_o)$.
Use $t_o - t_e$ for the propagation time, where $t_e$ is `emission_time`.
Expect $\alpha \simeq 3.867$ and $\beta$ close to zero.
