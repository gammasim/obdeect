# Changelog

Changes that matter to users of obdeect. All components are released together with one version
(tags `vX.Y.Z`); the sections at the end keep the history of the former packages.

<!-- towncrier release notes start -->

## [v0.21.0] - 2027-01-01

### Added

- Write pedestal events to EventIO and allow pedestal-only runs. (#179)


## [v0.20.1] - 2026-12-28

### Fixed

- Flasher events carry the light-source Monte Carlo truth of sim_telarray (gamma primary, 1e-9 GeV), so `obdeect camera run` writes telescope (data) events with Monte Carlo truth for flasher streams instead of events read as calibration events. (#177)


## [v0.20.0] - 2026-12-28

### Added

- Dish flashers support `--frame telescope --camera-z M`. With `source_inside_telescope = 1`, `trace-stream` traces photons from emission to the camera through the telescope structure and camera window, bypassing mirrors and telescope transmission. Python exposes this path through `OpticalModel.trace_bunches(direct=True)`. The flasher preset takes one `--events` count per `--photons` value. (#175)

### Fixed

- In `obdeect sources run` and `check`, `--set` now changes only the selected event or emission, even when several share a profile or target. (#175)


## [v0.19.2] - 2026-12-27

### Fixed

- Accept wavelengths up to 1 nm past the last row of a transmission table (the row covers that nanometre). Runs with CORSIKA photons up to 1000 nm no longer stop on a table ending at 999 nm. (#167)
- Extinction of sphere rows keeps exactly horizontal photons whose float32 emission altitude rounds just below the altitude of their entry point on the telescope sphere; they were dropped as moving away. (#172)

### API Changes

- A camera window is traced by default instead of applying `camera_filter`; `--camera-window flat` keeps the previous flat-window treatment. (#168)


## [v0.19.1] - 2026-12-23

No changes for users.


## [v0.19.0] - 2026-12-22

### Added

- `obdeect stream from-corsika8` converts the Parquet output of a CORSIKA 8 Cherenkov run to a photon stream. Needs the optional `obdeect-stream[corsika8]` extra (PyArrow). (#144, #145)

### Fixed

- Direct and single-mirror photons with a weight above the response bound leave the ray tracer with a stochastically rounded integer weight (same expectation), so the camera accepts them without `--allow-weighted`. (#151)
- The ray tracer rejects malformed efficiency bounds: wavelengths must be finite and strictly increasing, with one efficiency in (0, 1] per wavelength. (#153)

### Maintenance

- The extra `obdeect[docs]` installs the dependencies for building the documentation. (#153)
- The README and component guides use consistent terminology; the citation metadata includes the Zenodo DOI. (#153)
- Mutation testing of the C++ core headers: monthly on all components, and on demand on the headers changed against a base branch. (#157, #158)
- Boundary and edge-case tests added where mutation testing showed gaps: photon-stream JSON parser, unit and GrISU conversion, light sources and camera model. (#160, #162)
- Property-based tests for all six components (CTest label and pytest marker `property`), including vector geometry, telescope pointing and mirror reflection. (#158, #159)
- Undefined behaviour found by the sanitizer tests now fails CI. (#156)

### API Changes

- `obdeect camera run` rejects camera-frame photon streams without an efficiency status (the `led` and `flasher` presets now write one). The Python implementation of the camera run is removed; the command already used the C++ program. (#154)
- An extinction table that does not cover the wavelength range of the run is an error instead of being clamped. (#154)
- Downward photons emitted below a telescope are dropped in every atmosphere geometry. (#154)
- The `led` preset applies the camera rotation of sim_telarray camera files. (#154)
- `mirror_f_scale` scales every mirror facet (sim_telarray ignores it when a mirror list is used). (#154)
- `psf.summary` replaces `effective_area_m2` with the effective area perpendicular to the optical axis (`effective_area_axis_plane_m2`) and to the source direction (`effective_area_source_plane_m2`). (#154)
- The ray-tracing status `non_sequential` is removed, and the numeric codes of `direct_focal`, `bounce_limit`, `blocked_camera_window` and `camera_window_total_reflection` drop by one. Read status codes through `STATUS_NAMES` (stored as `status_names` in the `.npz` output). Replay files of the benchmark tool without a header of status names must be regenerated. (#161)


## [v0.18.0] - 2026-12-14

### Added

- Optional camera-model keys `pixel_frame` (`"sim_telarray"`, default, or `"T"`) and `mirror_class` (1 or 2, required with `"T"`) allow a dual-mirror camera to be described in the telescope-aligned orientation. The EventIO output is unchanged. (#118)
- `obdeect stream to-photons` turns the weighted output of `obdeect propagation run --mode weighted` into unit-weight photons inside a field of view, ready for `to-grisu`, GrOptics and CARE. (#142)

### Fixed

- The camera finds the correct pixels for rotated or tilted pixels facing `-z` (dual-mirror cameras in the telescope-aligned orientation). (#118)
- `obdeect stream to-grisu --telescope-config` matches telescopes correctly north and south of the array centre; before, a telescope was not found or was swapped with its mirror image (for example VERITAS telescopes 2 and 4). (#118)
- Scattered light from sources with several telescopes is no longer too large by a factor of the number of telescopes. Such runs now require `--scattering-primaries`. (#142)

### API Changes

- The camera frame is the telescope frame translated along z, for single- and dual-mirror telescopes. Dual-mirror photons keep their direction (`cz < 0`) instead of being rotated by 180 deg; the sim_telarray output is unchanged. Older dual-mirror camera-frame streams and the dish flasher on a dual-mirror telescope are rejected. (#118)
- New camera-window parameter `flat_rim`: the ring between aperture and outer radius is traced as a transparent flat plate. (#146)


## [v0.17.1] - 2026-12-11

### Maintenance

- Camera simulation of a wide flasher, with most photons missing a flat camera, is about 7 times faster. Output is unchanged. (#139)
- New camera tests for thinned streams and for EventIO events with more than 32 telescopes. (#138)
- Wheels are built and tested in parallel for releases. (#140)


## [v0.17.0] - 2026-12-10

### Added

- `obdeect camera run --array-config` writes each shower as soon as it is complete, so memory no longer grows with the number of showers. New options: `--keep-all-events`, `--buffered` (needed if the telescope events of a shower are not contiguous in the stream) and `--tmpdir DIR` for temporary files. Output is unchanged. (#136)

### API Changes

- Camera-window absorption is configured with `camera_window_transmittance`, the transmittance of the material through the nominal window thickness. A single refractive-index value applies to all wavelengths. Set `opaque_rim` to false to trace through the rim. (#135)
- Traces can report the incident weight and the throughput of the window alone (C++: `TraceOptions::window_transmission`). (#135)


## [v0.16.2] - 2026-12-10

### Fixed

- EventIO output of `obdeect camera run` contains the correct array reuse factor `n_use` and one MC shower and event for every reuse, as in sim_telarray. Before, readers such as simtools found showers without core positions. (#133)


## [v0.16.1] - 2026-12-10

### Fixed

- The installed `obdeect camera run` command accepts `--metadata FILE.json`; in v0.16.0 it rejected the option. (#131)


## [v0.16.0] - 2026-12-10

### Added

- `obdeect camera run --metadata FILE.json` stores the simulation metadata (global and per telescope) as sim_telarray history in the EventIO file. Python: `EventioWriter.write_history`. (#129)


## [v0.15.2] - 2026-12-09

### Fixed

- The MC truth in EventIO output gives the number of photons entering the camera instead of zero for streams from artificial light sources. (#127)


## [v0.15.1] - 2026-12-09

### Added

- `obdeect camera run --trigger-only` keeps only the trigger results, which saves memory in trigger-rate and bias-curve scans. (#122)

### API Changes

- Photo-electron times (`pe_time`, `TelescopeResult.photoelectrons`) are absolute arrival times at the photosensor, as in sim_telarray, instead of times relative to the event. (#123)


## [v0.15.0] - 2026-12-09

### Added

- The EventIO output of the camera follows the content of sim_telarray files: array event, trigger information and photo-electron sums only for triggered events, the tracking position of every telescope, and the photo-electron list for events selected by `store_photoelectrons`. (#119)
- `obdeect camera run` is a C++ program, about 3 times faster, with the same results. The `.npz` output is now uncompressed. (#116)

### Fixed

- The `min_photons` cut uses the photon sum before propagation, as sim_telarray does. (#119)

### Maintenance

- The camera simulation and the ray tracer are considerably faster; results are unchanged. (#116)
- New tests check that obdeect output can be read with ctapipe. (#117)


## [v0.14.0] - 2026-12-07

### Added

- Run-level pedestal calibration errors in the digital-sum camera trigger; raw ADC samples are unchanged. (#112)
- Gaussian wavelength spectra (peak and FWHM) for ray-tracing light sources. (#113)

### Fixed

- Tilted camera pixels rotate with their module, matching sim_telarray at the pixel edges. (#111)


## [v0.13.1] - 2026-12-06

### Maintenance

- New release workflow: pushing a tag prepares the changelog and citation update; merging the resulting pull request moves the tag, creates the GitHub release and publishes to PyPI. (#107)


## [v0.13.0] - 2026-12-05

### Added

- A gamma-ray shower example (1 TeV, 20 deg zenith, four telescopes) is shipped with the package and runs with a single `obdeect shower run` command. (#102)
- Point sources with a tabulated two-dimensional angular profile (run-file kind `table_2d`; `intensity=` in the ray-tracing emitters). (#105)
- Optical models with large convex structure elements compile faster; the models are unchanged. (#103)

### API Changes

- `OpticalModel.from_records` and `OpticalModel.from_simulation_models` are replaced by the functions `optical_model_from_records` and `optical_model_from_simulation_models` in `obdeect.ray_tracing`. (#104)
- The modules `obdeect.ray_tracing.simtel_tables` and `obdeect.ray_tracing.formats` are removed; use `obdeect.ray_tracing.importers.sim_telarray`. (#104)


## [v0.12.0] - 2026-12-04

### Added

- EventIO output contains the MC truth of each event and a run header with the number of showers and their energy range; shower energies are in TeV. (#99)
- SiPM cell saturation in the camera model (`pixel_cells`). (#99)
- `obdeect camera run --telescope-model` takes one camera model per telescope, for arrays of mixed telescope types. (#99)
- `trace_emitter_blocks(frame="camera")` returns camera-frame photons (`frame="telescope"`: telescope frame). (#99)

### Fixed

- Pixels of curved cameras (SST) are assigned where the photon reaches the tilted module; before, SST photo-electron numbers were about 6 % too high. Flat cameras are unchanged. (#99)
- The photon sum weighted with quantum efficiency (`photons_atm_qe`, `weight_qe`) includes camera filter, collection efficiency and camera transmission. (#99)
- `obdeect camera run --array-config` stops with an error for a telescope missing in the array configuration. (#99)

### Maintenance

- Type information for the compiled extensions of all components. (#98)
- Faster CI for source distributions and PyPI uploads. (#97)


## [v0.11.2] - 2026-12-03

### Fixed

- Direct flasher light moving upward inside the telescope is no longer blocked by the camera body. (#95)


## [v0.11.1] - 2026-12-02

### Added

- The mean of the single photo-electron sampler and the array-trigger schema version are available to tools that write camera models. (#93)

### Maintenance

- User guide and component documentation updated for gamma-ray showers and camera simulation. (#92)


## [v0.11.0] - 2026-12-02

### Added

- **Camera:** new component `obdeect-camera` (in development) with camera models, photon detection and electronics, local and array triggers, FADC readout and EventIO input and output (`obdeect camera check` and `run`). (#86, #90)
- **Shower and sources:** Cherenkov photons from gamma-ray showers (`obdeect shower run`); lidar, laser and satellite-laser light with atmospheric scattering and Rayleigh polarization; upward and horizontal beams, wavelength spectra and camera-frame flashers. (#77, #80, #81, #85–#88)
- **Propagation:** sky-frame conversion for CORSIKA streams, air dispersion, aerosol phase functions, Rayleigh depolarisation, upward and near-horizontal photons, and `obdeect propagation pathlen` for the optical path inside the telescope. (#78, #80, #81)
- **Ray tracing:** flat or spherical camera windows, non-sequential reflections, scatter and reflectivity per element, position and orientation of optical elements, facet and segment figure errors, and photons arriving from below or from inside the telescope sphere. (#68, #80, #81, #88)
- **Photon streams:** format 1.1 (signed `cz`) and 1.2 (`path` column, telescope-sphere representation); 1.0 and 1.1 can still be read. `from-corsika` converts 3D photon bunches. The Python reader accepts path objects and standard input. (#80, #81, #83)
- **sim_telarray:** `to-simtel --bypass-optics 1|2|3`; the EventIO reader reads curved focal surfaces and tilted pixels. (#86)

### Fixed

- More accurate atmospheric refraction and dispersion near the horizon; fixed wavelengths and weighted bunches are accepted in propagation, and the efficiency status is merged correctly. (#77, #78, #83)
- Malformed photon streams, CORSIKA records, optical models and unsupported conversions are rejected instead of silently accepted. (#83)
- Ray tracing of event numbers of 256 or more, PSF effective areas of detected photons only, and photon heights on curved dual-mirror focal surfaces. (#83, #90)
- Azimuth convention of the muon and shower source presets, sampling of disc targets and seed overrides of presets. (#77, #83)
- Nanosecond timing precision and coincidence gate of array triggers. (#89)

### Maintenance

- All components are faster. (#82, #83, #89)
- Ray-tracing importers moved to `obdeect.ray_tracing.importers` (the old modules still work); the Python and command-line stream tracers share one implementation. (#83)

### Changed

- Transmission tables are interpolated linearly in wavelength by default; `--wavelength-interpolation floor` restores the sim_telarray-style row lookup. (#78)
- Models with a camera window require `obdeect ray-tracing compile --camera-window flat|sphere` (spherical windows require `camera_filter` `none`). (#68)
- Segmented optical models compiled before this release must be recompiled to compute in-telescope path lengths. (#78)
- Propagation with extinction requires `--pathlen` (Python: `pathlen_m`); zero reproduces the former default. `--observation-level` of `convert-table` is deprecated in favour of `--site-altitude`. (#83)
- Compiling a telescope without a site requires `--propagation-group-index`; `1.0` gives the previous behaviour. (#83)
- Point sources and `trace-stream` use new random keys: results for the same seed change, with the same statistical distributions. (#83)
- The C photon-stream API adds `OBDEECT_STREAM_COLUMN_PATH` (ABI version 2). (#80)
- Conversion to sim_telarray rejects upward or horizontal ground- and telescope-frame photons; GrISU conversion rejects telescope-sphere runs. (#80, #81)


## [v0.10.1] - 2026-11-20

### Fixed

- Propagation accepts near-horizontal photons whose direction cosines round to slightly above unit length. (#74)

### Maintenance

- CI runs on Ubuntu 26.04. (#73)


## [v0.10.0] - 2026-11-20

### Added

- `obdeect ray-tracing trace-stream` is a C++ program with the same options and identical output, without the Python start-up time. (#67)
- `obdeect stream to-simtel --keep-telpos-height` keeps the telescope heights, needed for array runs. (#69)

### Fixed

- Photons with near-horizontal directions are no longer rejected with "cz column does not match cx, cy". (#71)

### Maintenance

- Faster reading of photon streams from standard input. (#70)


## [v0.9.2] - 2026-11-16

### Maintenance

- New test of the version and date in `CITATION.cff`. (#64)


## [v0.9.1] - 2026-11-16

### Fixed

- Citation string in `CITATION.cff`.


## [v0.9.0] - 2026-11-16

### Added

- Earth curvature in the atmospheric extinction (`curvature` = `none`, `corsika` or `spherical`), including refraction in spherical shells. (#48, #50)
- `obdeect propagation run --telescopes ID[,ID...]` processes only the listed telescopes. (#52)
- `obdeect propagation run --threads N`; the output does not depend on N. (#55)
- `obdeect ray-tracing trace-stream --model ID=PATH`, repeated, traces several telescope types in one process. (#60)

### Fixed

- Array reuses of a shower use independent random numbers in propagation and ray tracing. (#43)
- Night-sky background photons are distributed uniformly over the telescope disc, giving an isotropic flux. (#47)
- At zenith angles above about 70 deg, photons are no longer lost behind the mirror (about 20 % at 86.8 deg for a large dish). (#59)
- Segmented telescopes without `mirror_offset` compile with an offset of zero instead of failing. (#61)
- `obdeect stream to-simtel` rejects camera- and telescope-frame streams without the atmosphere applied; use `--allow-pending-atmosphere` if sim_telarray applies it. (#58)

### Maintenance

- Photon-stream files use the extension `.pst` instead of `.ps`. (#46)
- "Ledger" is renamed to "efficiency status", also in some error messages. (#46)
- Continuous wavelengths are drawn instead of integer nm, so per-photon results of propagation and ray tracing change slightly (mean wavelength about +0.5 nm). (#41)
- Native tools exit with status 2 on usage errors and accept `--version`. (#41)
- A rewritten user guide. (#46)
- Much faster `point-source` with several telescopes (14 to 74 times for 4 to 64 telescopes), faster `trace-stream` for selected telescopes, and faster command start-up. Output is unchanged. (#52, #53, #57)
- Validation scripts moved to the obdeect-validation repository. (#51)
- Faster CI, with sanitizer tests per component; the TestPyPI channel is removed. (#39, #40)


## [0.8.0] - 2026-11-13

### Added

- `obdeect ray-tracing trace-stream` traces a photon stream through an optical model and writes camera-frame photons, applying mirror reflectivity and telescope transmission. (#36)

### Fixed

- Width of the scattered light on curved mirror facets (`mirror_reflection_random_angle`, changes at the 1e-4 level). (#35)
- Optical-model files are read correctly with a decimal-comma locale. (#35)
- Single-wavelength light sources no longer stop `trace-stream`. (#37)

### Maintenance

- Run-time improvement of `detected_only` results in ray tracing; results are unchanged. (#35)
- Thread sanitizer and clang-tidy checks in CI; `CITATION.cff` is tested against the releases. (#35)
- The former repositories gstrickd, dlufd and dlamb are merged into obdeect with their history. (#37)

### API Changes

- obdeect now contains the photon stream, propagation, light sources and ray tracing as components. `pip install obdeect` installs all; each can be installed separately (for example `obdeect-stream`). Commands are `obdeect <component> <command>`. (#37)
- Ray tracing uses the random-number keys common to all components, so results for the same seed differ from earlier releases. Photon ids must be below 2^40. (#37)


## Ray tracing (released as obdeect up to v0.7.2)

### [v0.7.2] - 2026-11-06

#### Added

- `--version` for the `obdeect` command. (#32)

#### Fixed

- Telescope axes offsets with two components are accepted. (#31)
- Source builds with Python 3.15 work, and wheels are provided for it. (#33)

#### Maintenance

- Fewer external Python dependencies. (#28)

### [v0.7.1] - 2026-11-04

#### Fixed

- The optical model includes the transverse axes offset, so that models such as SSTS design v2.0.0 can be used. (#31)

### [v0.7.0] - 2026-11-04

#### Added

- Tracing of air-shower Cherenkov photon bunches (`trace_bunches`), with the sim_telarray wavelength law and thinning, for `sim_telarray` runs with `bypass_optics`.
- Telescope axes offsets are applied in ray tracing.

#### Changed

- Matplotlib is optional: install `obdeect[plot]` for plotting.

### [v0.6.0]

#### Changed

- The PyPI distribution is named `obdeect` (`pip install obdeect`).

### [v0.5.0]

No changes to the code or the Python API.

### [v0.4.0]

The optical-model format is unchanged (`obdeect.optical-model.v2`).

#### Added

- New options of `OpticalModel.trace` (`outputs`, `detected_only`, `classify_losses`, `pool`), `ThreadPool`, `trace_many` for several telescopes and `trace_bunches`.
- `obdeect obscurers` and `OpticalModel.obscurer_hits` show which obscurers each photon meets.
- Optional fused multiply-add build (`-DOBDEECT_USE_FMA=ON`, x86-64).
- Versioned documentation site.

#### Changed

- Faster ray tracing. (Results of aspheric mirrors change only at rounding level.)
- An unsupported `telescope_transmission` is rejected with `ModelError`.

#### Fixed

- Reading of the fourth secondary-baffle value (now as in sim_telarray) and validation of photon-bunch input.

### [v0.3.0]

#### Added

- Calibration light: point sources (`emitter_photons`, `trace_emitter`, `trace_emitter_blocks`) and photons starting inside the telescope (`trace(direct=True)`).

#### Changed

- Faster tracing of segmented (SST) telescopes.

### [v0.2.1]

#### Added

- Linux arm64 wheels.

### [v0.2.0]

#### Added

- Python API and `obdeect` command (`compile`, `trace`, `plot`).
- Optical models of CTAO telescopes compiled from simulation-models, equivalent to sim_telarray.

#### Changed

- Separate seeds for detector and ray tracing.

### [v0.1.0]

- First version: C++20 ray tracer with a Python package.


## Photon stream (released as gstrickd)

### [v0.1.0] - 2026-11-08

- Photon-stream format 1.0, which connects light sources, atmosphere, optics and camera, with readers and writers in C++, Python and C.
- `corsika2ps` (CORSIKA IACT to photon stream), `ps2simtel` (to sim_telarray), `ps2grisu` (to GrISU/GrOptics), `ps-cat` and `ps-tee`.
- Reproducible random numbers, independent of thread count and chunk size.
- Wheels for Linux (x86-64, ARM) and macOS.

## Light propagation (released as dlufd)

### [v0.1.0] - 2026-11-08

- `dlufd-propagate` (`dlufd.propagate`): propagation of photons to the telescope with extinction, refraction, air travel time and optional single scattering. (#1–#5, #7)
- Geometry-only propagation with `--no-extinction`. (#9)
- `dlufd-convert-table` converts legacy extinction tables. (#14)
- Linux and macOS are supported. (#12)

## Light sources (released as dlamb)

### [v0.1.0] - 2026-11-08

- Photon streams from artificial and natural light sources: point sources, stars, flashers, LEDs, beam scans, laser beams, night-sky background and muons, in C++, Python (`dlamb.source`) and on the command line. (#1–#4)
- Direct camera-plane output of dish flashers. (#8)
- Linux and macOS are supported. (#11)
