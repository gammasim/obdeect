# Installation

obdeect needs Python 3.14 or later. A virtual environment can contain the full simulation
chain or individual components.

```sh
python3.14 -m venv .venv
source .venv/bin/activate
python -m pip install obdeect              # all components, one version
python -m pip install obdeect-sources      # one component (also installs obdeect-stream)
obdeect --version                          # installed components and photon-stream format version
```

| Component | Package | Python module | Command |
|---|---|---|---|
| photon stream | `obdeect-stream` | `obdeect.stream` | `obdeect stream ...` |
| atmospheric propagation | `obdeect-propagation` | `obdeect.propagation` | `obdeect propagation ...` |
| gamma-ray showers | `obdeect-shower` | `obdeect.shower` | `obdeect shower ...` |
| light sources | `obdeect-sources` | `obdeect.sources` | `obdeect sources ...` |
| ray tracing | `obdeect-ray-tracing` | `obdeect.ray_tracing` | `obdeect ray-tracing ...` |
| camera response | `obdeect-camera` | `obdeect.camera` | `obdeect camera ...` |

All components share one version. On platforms without a wheel, pip builds the
extensions and needs a C++20 compiler and CMake 3.20 or later.

Plots are optional. Add the `plot` extra to install Matplotlib:

```sh
python -m pip install "obdeect-ray-tracing[plot]"
```

## From source

From a checkout, build and test all components:

```sh
cmake --preset release && cmake --build --preset release && ctest --preset release
python -m pip install -e ./src/stream -e ./src/propagation -e ./src/sources -e ./src/shower -e "./src/ray_tracing[dev]" -e ./src/camera
for c in stream propagation sources shower ray_tracing camera; do python -m pytest src/$c/python/tests; done
```

Optional CMake switches:

- `-DOBDEECT_RAY_TRACING_USE_FMA=ON` (default OFF) evaluates the aspheric mirror polynomials
  with `std::fma`. Use it only on hardware with fused multiply-add; elsewhere `std::fma` is
  emulated and slow. Results change at the rounding level.
- Results also differ in the last bits between platforms, because `std::pow`, `std::hypot`
  and the trigonometric functions differ.

### Checks before a push

[Testing and validation](testing.md) describes CI coverage, scientific validation and local test commands.

Run these from the checkout, after the build above:

1. All native tests, both labels: `ctest --preset release -LE slow`, then
   `ctest --preset release -L slow`.
2. Camera Python tests: `python -m pytest src/camera/python/tests`.
3. Stub check: `python -m pytest tests/test_stubs.py`.
4. Type check: `pre-commit run ty --all-files`.
5. C++ formatting:
   `find src -type f \( -name '*.cpp' -o -name '*.hpp' \) -print0 | xargs -0 clang-format --dry-run --Werror`.

## C++ library integration

The stream component installs its headers and a CMake package. The other components build against the
stream target of the combined build, the stream sources in `src/stream`, the copy bundled in
their source distribution, or an installed package (`obdeect_stream_DIR`, then
`python -m obdeect.stream --cmake-dir`), in this order. A source distribution carries the
stream sources of its own version, so it builds in an isolated environment. `obdeect-stream`
of the same version remains the runtime dependency.

## Documentation build

Install the root `docs` extra and all six components together from the repository root
so their development versions match.

```sh
python -m pip install ".[docs]" -e ./src/stream -e ./src/propagation -e ./src/sources \
  -e ./src/shower -e ./src/ray_tracing -e ./src/camera
sphinx-build -W --keep-going -b html docs docs/_build/html
```
