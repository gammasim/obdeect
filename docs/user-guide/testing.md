# Testing and validation

Analytical tests establish expected values. Property tests check whether physical and
geometric relationships hold across many inputs. Both matter for coordinate transformations.
A rotation can preserve lengths and map the optical axis correctly while rotating the
camera image by 180°. Checking both transverse axes reveals that error.

## Continuous integration coverage

| Check | Components | What it detects |
|---|---|---|
| Ruff, ty, clang-format, clang-tidy | All six | Formatting, type errors and suspicious code patterns |
| Native tests (CTest) | All six | C++ kernel, file format and tool regressions |
| Python tests (pytest) | All six | API, command-line and integration failures, including mismatches between bindings and type stubs |
| AddressSanitizer (ASan) | All six | Invalid memory access, including buffer overruns and use after free |
| UndefinedBehaviorSanitizer (UBSan) | All six | Undefined operations such as signed integer overflow |
| ThreadSanitizer (TSan) | Propagation, ray tracing | Data races in threaded execution |
| Fused multiply-add (FMA) build | Ray tracing | Sensitivity of aspheric mirror calculations to changes in rounding |

CI runs the native tests in Release mode on Linux and macOS. Separate Linux Debug builds
run the native tests with ASan and UBSan together, or with TSan alone. UBSan findings
fail the test. Sanitizers cover only the execution paths exercised by the tests.

## Physical and numerical checks

- **Unit tests** compare individual kernels with analytical solutions or independent
  reference values, for example [atmospheric extinction](../propagation/extinction.md).
- **Property tests** use deterministic inputs. The `vec3` test checks float and double
  precision near the poles and across the basis selection boundary. The `sphere_rows`
  test moves a mirror and ray together. The intersection distance must stay constant,
  and the hit point and normal must follow the rigid transformation.
- **Reproducibility tests** compare results bit for bit on the same platform with fixed
  [random seeds](../stream/random-numbers.md) while varying thread count, chunk size or
  photon order. Across platforms, mathematical libraries can differ in the last bits.
- **Integration tests** follow data across component boundaries. For example, an
  independent EventIO reader checks camera output. Comparisons with sim_telarray
  require matched inputs, coordinate conventions and efficiency settings.

New tests should record the input or seed on failure and justify numerical tolerances
from the precision and physical scale of the quantity. Reference fixtures need a
documented origin and generation method.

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

The geometry properties run as part of the ordinary suites and can also run separately.

```sh
ctest --preset release -R '^(vec3|sphere_rows)$'
python -m pytest src/ray_tracing/python/tests/test_stream.py -k ground_rotation
```

A separate build directory keeps sanitizer instrumentation out of the Release build.
This example runs the ray-tracing tests with ASan and UBSan.

```sh
cmake -S src/ray_tracing -B build/testing-ray-sanitize -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_CXX_FLAGS="-O1 -fsanitize=address,undefined -fno-sanitize-recover=undefined -fno-omit-frame-pointer"
cmake --build build/testing-ray-sanitize --parallel 4
ctest --test-dir build/testing-ray-sanitize --output-on-failure
```

## Performance measurements

The CMake options `OBDEECT_STREAM_BUILD_BENCH` and `OBDEECT_RAY_TRACING_BUILD_BENCH`
enable `bench_stream` and `bench_trace`, respectively. Compare throughput with the same
input, compiler flags, hardware and thread count. CI sets no throughput threshold.
