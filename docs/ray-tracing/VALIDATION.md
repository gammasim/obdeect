# Ray-tracing tests and validation

The tests in this repository check the ray-tracing implementation against analytic results,
independent calculations and regression fixtures. They cover optical intersections, reflection,
obscuration, transmission, model compilation, photon streams and loss accounting. Tests also
check that results do not depend on photon order, chunking or thread count. Native tests are in
`src/ray_tracing/cpp/tests/`; Python interface and model tests are in
`src/ray_tracing/python/tests/`.

Run the native ray-tracing tests from the repository root after configuring and building:

```sh
ctest --test-dir build --output-on-failure -L ray_tracing
python -m pytest src/ray_tracing/python/tests
```

The native tests include analytic checks for photons arriving from below and for multiple
reflections. Sphere-row tests compare tracing from the telescope sphere with plane-row tracing,
check rays starting inside the sphere, and verify path and loss accounting. The regression
fixture `src/ray_tracing/cpp/tests/data/trace_golden.inc` was generated from the former sequential
tracing implementation; it checks representative optical models and photon paths.

## Cross-tool validation

The [obdeect-validation repository](https://github.com/gammasim/obdeect-validation) maintains
cross-tool and end-to-end comparisons, performance studies, validation cases and reports with
their inputs and provenance. Consult its cases and reports for the scope and outcome of a
particular validation; a successful test suite alone does not establish scientific accuracy for
all instruments or applications.

## Floating-point precision

Intersections are computed in double precision. Results can differ in the last bits between
platforms because mathematical library functions differ. The optional
`OBDEECT_RAY_TRACING_USE_FMA` build setting can also change rounding; see
[Installation](../user-guide/installation.md#from-source).
