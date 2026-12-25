# SBody

[![CMake](https://github.com/Tai-Zhou/SBody/actions/workflows/cmake.yml/badge.svg)](https://github.com/Tai-Zhou/SBody/actions/workflows/cmake.yml)

SBody computes stellar orbits and traces light in black hole spacetimes.
Read the [SBody documentation](https://tai-zhou.github.io/SBody/) for build
instructions, examples, and the C++ reference.

The "S" in the name of SBody stands for "Small", "Some", and "Speed".

- [Library \& Tool](#library--tool)
  - [Required](#required)
    - [CMake](#cmake)
    - [Boost](#boost)
  - [Third-party dependencies](#third-party-dependencies)
  - [Optional](#optional)
- [Building and testing](#building-and-testing)
- [Changelog](#changelog)
- [License](#license)

## Library & Tool
### Required
#### CMake

[CMake](https://cmake.org) is an open-source, cross-platform family of tools designed to build, test and package software. SBody use CMake to get built on different platforms.
* Linux: run `apt install cmake` or download and install from [homepage](https://cmake.org).
* macOS: Install CMake via [Homebrew](https://brew.sh), with command `brew install cmake`.

#### Boost

The [Boost](https://www.boost.org) C++ Libraries are open source, peer-reviewed, portable and free.
* Linux: run `apt install libboost-all-dev` or refer to the instructions on the [homepage](https://www.boost.org/doc/user-guide/getting-started.html).
* macOS: Install Boost via [Homebrew](https://brew.sh), with command `brew install boost`.

### Third-party dependencies

The following dependencies are fetched automatically by CMake using `FetchContent`:

- **[CLI11](https://github.com/CLIUtils/CLI11)**: parse command-line options.
- **[indicators](https://github.com/p-ranav/indicators)**: show the progress bar.

### Optional

- [Doxygen](https://www.doxygen.nl): generate the documentation.
- [OpenMP](https://www.openmp.org): build parallel version.
- [Python](https://www.python.org):
  - [Breathe](https://breathe.readthedocs.io): convert the Doxygen documentation to Sphinx.
  - [NumPy](https://numpy.org): SBody output can be saved in [NPY format version 2.0](https://numpy.org/devdocs/reference/generated/numpy.lib.format.html#format-version-2-0).
  - [pybind11](https://pybind11.readthedocs.io): build Python interface.
  - [Sphinx](https://www.sphinx-doc.org): documentation shown in the webpage.

## Building and testing

CMake skips compiling the tests by default. To build SBody with the tests and run them after a successful build:

```sh
cmake -S . -B build -DBUILD_TESTING=ON
cmake --build build && (cd build && ctest --output-on-failure)
```

CMake caches `BUILD_TESTING` in the build directory. To resume building without tests, run `cmake -S . -B build -DBUILD_TESTING=OFF` once and continue using `cmake --build build`.

## Changelog
Changelog can be found [here](https://github.com/Tai-Zhou/SBody/blob/main/CHANGELOG.md).

## License
Copyright (c) 2021-2026 Tai Zhou

The program is currently distributed under the terms of the [GNU General Public License](LICENSE) (GPL).
