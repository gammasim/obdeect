# obdeect Agent Guide

## Scope

`obdeect` is one project with six components, released together under one version
(tags `vX.Y.Z`). Each component is a portable C++20 core with a thin Python interface:

- `src/stream`: photon-stream format, EventIO to and from CORSIKA and sim_telarray.
- `src/propagation`: photon propagation through the atmosphere.
- `src/shower`: simulation of Cherenkov light from gamma-ray air showers.
- `src/sources`: artificial light sources.
- `src/ray_tracing`: optical ray tracer for telescope optics and structure.
- `src/camera`: camera response, electronics, local and array triggers, readout.

Read the relevant code and tests first. Use the component pages under `docs/<component>/`
for architecture and science changes.

## Layout

Per component `src/<c>/`:

- `cpp/include/obdeect/<c>/`: C++ core headers.
- `cpp/bindings/core.cpp`: nanobind extension; the only C++ file that may depend on Python.
- `cpp/tests/`: native tests (`test_*.cpp`), shared helper `tests/native/check.hpp`, fixtures in `cpp/tests/data/`.
- `python/obdeect/<c>/`: Python boundary (API, CLI, optional plotting).
- `python/tests/`: pytest suite.

Documentation: the Sphinx sources of all components are the root `docs/` tree (one folder per
component, plus `docs/user-guide/`); there are no per-component docs folders.

Python packages: `obdeect.stream`, `.propagation`, `.sources`, `.shower`, `.ray_tracing`, `.camera`.
`pip install obdeect` installs all. CLI: `obdeect <component> <command>`.
Root `docs/changes/` is the Towncrier input for all components.

## Design rules

- Do not modify the main `README.md` unless the maintainers ask for it; otherwise suggest changes
  instead of applying them.
- Keep documentation focused on durable guidance and limitations; do not include transient status,
  historical progress reports or one-off validation results.
- Use an impersonal scientific style throughout the documentation, including component READMEs.
  Avoid direct address and second-person pronouns such as "you" and "your".
  Use descriptive headings that name the subject. Never phrase a heading as a question.
  Prefer short bullet points and tables to long paragraphs.
- Terminology: call a compiled telescope geometry and optical-response artifact an "optical model".
  In documentation, say "efficiency status", never "ledger"; say "photons in the sky frame", not
  "sky photons"; call the `--envelope` tables "efficiency bounds". Photon-stream files use `.pst`,
  never `.ps` (PostScript). Never use "pose" (a robotics term); call the translation and rotation
  of an optical element its "alignment". Never use "Russian roulette" or "roulette"; keeping a
  traced photon with probability w/B at unit weight is "unweighting".
- Keep it simple, efficient, deterministic and portable. Prefer small, explicit data
  structures and testable kernels over frameworks, global state, hidden defaults or
  abstraction in the hot path.
- Keep the core C++20 standard-library-only. Python, plotting, file formats of other
  programs and simulator dependencies belong at the boundary, never in a kernel.
- Per-photon kernels are pure functions of (chunk, parameters): no allocation, I/O,
  Python calls or virtual dispatch per photon. Use float32 SoA photon columns (or
  immutable compiled models and contiguous buffers where stated by the component).
  Write kernels as templates on the scalar type where float32 is precise enough for the
  result; the scalar version is the reference for any SIMD or GPU version. Ray-tracing
  intersections stay in double: float32 cannot resolve a micrometre hit on a mirror with a
  radius of curvature of tens of metres.
- Random numbers: counter-based (Philox), keyed on (seed, stage id, event, telescope, photon index).
- Make units, frames, random seeds, statuses, efficiencies and loss accounting explicit.
  Reject invalid or unsupported input; never silently discard fields.
- Do not hardwire CTAO names, telescope geometry, model versions, file paths or physics
  parameters into the core, the public API or defaults. Configuration comes from
  validated input data (simtools writes it). CTAO support is an explicit importer or
  versioned fixture only, never required and never an implicit fallback.
- Plotting is optional (`.[plot]`); matplotlib is never a core dependency.
- Use Python >=3.14 (as in the root `pyproject.toml`). Do not fall back to earlier versions.
- The stream format is versioned; readers reject unknown major versions.
- The EventIO reader and writer are this project's own code. Use sim_telarray only as a test reference.

## Component rules

- `stream`: Results must not depend on photon ordering, chunk size or thread count.
  Record each efficiency in the stream.
- `propagation`: Atmospheric effects are an ordered list of independent effects, each
  recorded in the efficiency status of the stream. Extinction follows `docs/propagation/extinction.md`;
  its tests hold the reference values.
- `sources`: Sources are defined by validated input (position, direction, angular,
  spectral and pulse profiles), never by hardwired device names. Sources emit at sky,
  telescope-sphere (G), telescope (T) or camera (C) level.
- `ray_tracing`: Use immutable compiled optical models and contiguous SoA buffers. After
  output buffers are sized, the per-photon path must not allocate, do I/O, call Python or
  dispatch virtually. Terminology: "optical model", not telescope-specific names.
  When renaming a public concept, update implementation symbols, imports, exception
  types, serialized keys, fixture variables and test call sites together.
  Use `docs/ray-tracing/optical-models.md` for architectural or scientific changes.
- CLI commands with a native program: `obdeect <component> <command>` runs the native C++ program
  (`program=` of the `Command` in `python/obdeect/<c>/cli.py`), not the Python function. A new or
  changed option goes into the native tool (parser, usage text, validation) and the Python
  reference together, with a test that runs the native program (`find_program`); a Python-only
  option is rejected by the installed command. Check with `obdeect <component> <command> --help`
  on a built tree, not with the Python function alone.
- `camera`: Configuration is the versioned camera model (`docs/camera/model.md`) written
  by simtools; never fill in camera values in the core. Keep the trigger-path and readout
  samples of one telescope event from one signal and noise realization. Use sim_telarray only as
  the reference for parity tests.

## Changes and validation

- Make the narrowest complete change and preserve unrelated work.
- Add a Towncrier fragment under root `docs/changes/` for changes that belong in the release notes.
  Fragments describe the major changes a user needs to know on release (new behaviour, changed
  results or interfaces), usually one per pull request; do not list every small fix or refactoring.
- Add or update a focused test for every behavioural change. Analytic kernel and primitive
  tests come before optical-model, cross-tool or performance tests.
- Results must not depend on photon ordering, block or chunk size, or thread count.
- Keep fixed examples in the functional tests. For invariants across generated inputs,
  use dedicated `test_properties_<subject>.cpp` or `.py` files. Include boundary cases,
  deterministic inputs and enough failure context to reproduce the case. Prefer independent
  physical or analytical checks when a round trip could hide matching errors.
- Dedicated `test_properties_*`, `test_statistics_*` and `test_integration_*` files receive
  the CTest labels and pytest markers `property`, `statistical` and `integration`, respectively.
  Register native files with `obdeect_add_test(... SOURCE ...)` in the component CMake list.
- Do not weaken tolerances or replace reference data to hide a discrepancy. Record
  provenance for fixtures and cross-tool comparisons. Keep examples and fixtures labelled
  and configuration-driven.

## Build, test and lint

Run from the repository root. One combined build covers all components:

```bash
# The root pyproject has no dev extra. Editable installs of the six components (-C
# editable.rebuild=true rebuilds the C++ on import), then the dev tools:
python -m pip install "scikit-build-core>=1.0" "setuptools-scm>=8" "nanobind>=3.1"
python -m pip install --no-build-isolation -C editable.rebuild=true \
  -e src/stream -e src/propagation -e src/sources -e src/shower -e "src/ray_tracing[plot]" -e src/camera
python -m pip install pytest ruff==0.17.6 pre-commit
cmake --preset release           # Release build as CI and the wheels; also: debug, sanitize, tsan, fma, tidy
cmake --build --preset release
ctest --preset release
ctest --preset release -LE slow  # fast set; -L slow runs the rest
python -m pytest src/<component>/python/tests   # e.g. src/ray_tracing
ruff format --check src
ruff check src
find src -type f \( -name '*.cpp' -o -name '*.hpp' \) -print0 | \
xargs -0 clang-format --dry-run --Werror
pre-commit run --all-files
```

If the repository's git state changes, the dev versions the components pin against each
other move with it; reinstall all six in one command instead of a single component.

Run `ruff format` before `ruff check`. A clean handoff needs both `ruff format --check src` and `ruff check src`.
Before a push, run the checks under "Checks before a push" in `docs/user-guide/installation.md`.
After renames, grep the Python files for removed symbols and run the focused tests first.

Native tests carry the component as a ctest label, and the label `slow` when they take longer
than about 5 s. A test source that is not registered in `cmake/ObdeectTests.cmake` fails the
configure step. Set `OBDEECT_REQUIRE_TOOLS=1` (CI does) so that Python tests which need the
native tools fail instead of being skipped.

Run `clang-tidy -p build <changed-file>` for changed C++ files when available.
Run the full checks for shared kernels,
interfaces, configuration or tooling changes.

CI also builds a ray-tracing Release with `-DOBDEECT_RAY_TRACING_USE_FMA=ON` and an
AddressSanitizer/UBSan Debug build (per component, `cmake -S src/<component>`).
Run them locally for floating-point kernel or memory-handling changes:

```bash
cmake -S . -B build-sanitize -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_CXX_FLAGS="-fsanitize=address,undefined -fno-sanitize-recover=undefined -fno-omit-frame-pointer" \
  -DCMAKE_EXE_LINKER_FLAGS="-fsanitize=address,undefined"
cmake --build build-sanitize --parallel
ctest --test-dir build-sanitize --output-on-failure
```

Docs build with warnings as errors (one site for all components; `docs/_build/` is ignored):

```bash
python -m pip install ".[docs]" -e ./src/stream -e ./src/propagation -e ./src/sources \
  -e ./src/shower -e ./src/ray_tracing -e ./src/camera
sphinx-build -W --keep-going -b html docs docs/_build/html
```

Autodoc imports `obdeect.ray_tracing`. CI runs
`docs/build_versions.py`, which builds the same sources per release.
Regenerate the telescope figures in `docs/_static/figures/` only with the simtools workflow
`docs/figures/telescopes.yml`, and update `telescopes-provenance.json` with them.
