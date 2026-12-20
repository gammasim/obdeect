# Testing and validation

Across all six components, tests cover individual C++ kernels, Python interfaces,
command-line tools and the exchange of simulation data. Scientific validation compares
calculated quantities with analytical predictions and independent reference data.
For stochastic simulations, the tests distinguish reproducibility at a fixed seed from
agreement with the expected probability distribution.

## Continuous integration coverage

| Check | Components | Scope |
|---|---|---|
| Static analysis and formatting | All six | Ruff and ty for Python, clang-format and clang-tidy for C++ |
| Native tests (CTest) | All six | Release builds on Linux and macOS, with fast and slow tests run separately |
| Python tests (pytest) | All six | Public APIs, command-line tools, file formats and agreement between type stubs and compiled bindings |
| AddressSanitizer (ASan) and UndefinedBehaviorSanitizer (UBSan) | All six | Invalid memory access and undefined operations in native tests |
| ThreadSanitizer (TSan) | Propagation, ray tracing | Data races during threaded execution |
| Fused multiply-add (FMA) | Ray tracing | Numerical accuracy of aspheric mirror calculations under different rounding |

CI reruns the native tests in separate Linux Debug builds with ASan and UBSan together
or TSan alone. UBSan findings fail the test. Sanitizers can detect defects only on
execution paths that the tests exercise.

## Unit and integration tests

C++ unit tests in `src/<component>/cpp/tests` isolate individual calculations and
check boundary conditions. Python tests in `src/<component>/python/tests` exercise
the bindings and installed commands, including rejection of invalid input.

Integration tests check the data passed between stages. For example, camera tests
read EventIO output with an independent reader and compare the recorded values with
expectations calculated from the input photons and camera model. This can expose a
format error shared by the project's reader and writer.

## Scientific and numerical validation

| Method | Example |
|---|---|
| Analytical and reference tests | [Atmospheric transmission](../propagation/extinction.md) is checked against exponential attenuation at known optical depth and against independently calculated values for a tabulated atmosphere. |
| Statistical tests | A chi-square test compares counts from the ray-tracing random generator with the expected counts in equal-width bins. |
| Reproducibility tests | With fixed inputs and [random seeds](../stream/random-numbers.md), results on one platform must agree bit for bit when thread count, chunk size or photon order changes. |
| Property tests | Moving a mirror and a ray together must preserve the distance to the intersection. The hit point follows the full transformation, while the normal follows only the rotation. |

Numerical tolerances depend on the precision and physical scale of the quantity.
Reference fixtures require a documented origin and generation method. Comparisons
with sim_telarray also require matched inputs, coordinate conventions and efficiency
settings.

## Test organisation

Fixed examples and regression cases stay in the tests for each function. Dedicated
suites use the following filename prefixes in both C++ and Python. CTest labels and
pytest markers follow the filename. The suites run with the ordinary tests.

| Filename prefix | Label or marker | Scope |
|---|---|---|
| `test_properties_` | `property` | Invariants over deterministic input ranges and boundary cases |
| `test_statistics_` | `statistical` | Distributions and sampling uncertainty |
| `test_integration_` | `integration` | Interactions between components or external tools |

The labels identify dedicated suites. Individual tests in other files can also
check these relationships. Component and `slow` labels remain independent.

## Performance measurements

The CMake options `OBDEECT_STREAM_BUILD_BENCH` and `OBDEECT_RAY_TRACING_BUILD_BENCH`
enable `bench_stream` and `bench_trace`, respectively. Throughput comparisons require
the same input, compiler flags, hardware and thread count. CI sets no throughput threshold.

## Local checks

Commands run from the repository root after the [source build](installation.md#from-source).
For CI coverage, the editable install also needs the `corsika8` extra for stream,
`plot` for ray tracing and `test` for camera. CTest separates fast and slow tests.
The Python script runs each component in a separate process and requires the native tools.

```sh
pre-commit run --all-files
ctest --preset release -LE slow
ctest --preset release -L slow
bash .github/run-python-tests.sh
python -m pytest tests/test_stubs.py
```

Repeated CTest labels select their intersection. The following commands run all
native property tests, the ray-tracing subset and the Python property tests for
ray tracing, respectively.

```sh
ctest --preset release -L property
ctest --preset release -L ray_tracing -L property
python -m pytest src/ray_tracing/python/tests -m property
```

A separate build directory keeps sanitizer instrumentation out of the Release build.
This example runs the ray-tracing tests with ASan and UBSan.

```sh
cmake -S src/ray_tracing -B build/testing-ray-sanitize -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_CXX_FLAGS="-O1 -fsanitize=address,undefined -fno-sanitize-recover=undefined -fno-omit-frame-pointer"
cmake --build build/testing-ray-sanitize --parallel 4
ctest --test-dir build/testing-ray-sanitize --output-on-failure
```
