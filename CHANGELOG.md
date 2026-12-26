# Changelog

All components are released together with one version (tags `vX.Y.Z`); the sections below keep the history of the former packages.

<!-- towncrier release notes start -->

## [v0.19.1] - 2026-12-23

No significant changes.


## [v0.19.0] - 2026-12-22

### Added

- New command `obdeect stream from-corsika8`: converts the Parquet output of a CORSIKA 8 Cherenkov run (`light.parquet` with the `corsika8.config` JSON footer metadata, `array_offsets.parquet`) to a photon stream with the records of `obdeect stream from-corsika` for a CORSIKA 1205 run. Needs the optional `obdeect-stream[corsika8]` extra (PyArrow only). (#144)
- Add a CORSIKA8 parquet reader. (#145)

### Fixed

- Direct and single-mirror photons whose weight exceeds the response bound now leave `trace_bunches` and `obdeect ray-tracing trace-stream` with an integer weight (the ratio rounded stochastically, same expectation), so the camera accepts them without `--allow-weighted`. (#151)
- The C++ ray tracer now rejects malformed upstream efficiency bounds before tracing bunches. Native and stream inputs require finite, strictly increasing wavelength nodes and an equal number of efficiency values in (0, 1]. (#153)

### Maintenance

- The README and component guides now describe the simulation pipeline and installation steps using consistent terminology. Citation metadata includes the Zenodo DOI. The new `obdeect[docs]` extra installs the documentation build dependencies. (#153)
- The sanitizer CI job now builds with `-fno-sanitize-recover=undefined`, so undefined-behaviour findings fail the job instead of only printing a diagnostic. (#156)
- A manual-only workflow (`CI-mutation`, `workflow_dispatch`) runs mull mutation testing on the core headers of one or all components, by default on the headers changed against a base ref. (#157)
- The mutation workflow also runs once a month (01:00 UTC on the 1st, night in Berlin) on all core headers of all components. (#158)
- Deterministic property-based tests now check vector normalisation, basis handedness, telescope pointing and roll, and the laws of specular reflection. They also verify that moving a mirror and a ray together preserves the distance to the intersection. (#158)
- Dedicated property-based tests now cover all six components. The `property` label in CTest and the `property` marker in pytest allow these tests to run separately or as part of the full suite. (#159)
- Added boundary and edge-case tests for the `stream` JSON parser, the photon unit conversion and the GrISU conversion, found by mutation testing. (#160)
- Add boundary and contract tests for the sources validation, densities and emission and for the camera model validation, geometry, trigger and electronics, derived from mutation-testing survivors. (#162)

### API Changes

- Changes from the December 2026 code review that alter results or interfaces:
  `obdeect camera run` rejects camera-frame photon streams without an efficiency status (the `led` and `flasher` presets now write one), and its Python reference implementation is removed (the command always ran the native program).
  An extinction table that does not cover the wavelength range of the run is an error instead of being clamped, and downward photons emitted below a telescope are dropped in every atmosphere geometry.
  The `led` preset applies the camera rotation of sim_telarray camera files, `mirror_f_scale` scales every mirror facet (unlike sim_telarray, which ignores it with a mirror list), and `psf.summary` reports the effective area both perpendicular to the optical axis and to the source direction (`effective_area_m2` is replaced). (#154)
- The retired ray-tracing status `non_sequential` is removed from `STATUS_NAMES`; the numeric codes of `direct_focal`, `bounce_limit`, `blocked_camera_window` and `camera_window_total_reflection` drop by one. Read status codes through `STATUS_NAMES` (also stored as `status_names` in the `.npz` output).
  Replay files written by `replay write` (benchmark tool) now start with a header holding the status names; older headerless files are rejected and must be regenerated. (#161)


## [v0.18.0] - 2026-12-14

### Added

- The camera model has two optional keys, `pixel_frame` (`"sim_telarray"`, the default, or `"T"`) and `mirror_class` (1 or 2, required with `"T"`). With `"T"` a dual-mirror camera is given in the telescope-aligned orientation and the EventIO writer converts it to the sim_telarray orientation; the EventIO output is unchanged. Models without the keys behave as before. With `"T"` the sign of every pixel normal must follow the mirror class (nz > 0 for class 1, nz < 0 for class 2, the direction the light travels); other models are rejected. (#118)
- New command `obdeect stream to-photons`: turns the weighted rows of `obdeect propagation run --mode weighted` into unit-weight photons inside a field of view (Poisson counts with mean `weight * keep`), ready for `to-grisu`, GrOptics and CARE. (#142)

### Fixed

- The camera pixel lookup uses the in-plane frame of the opposite normal for pixels with `nz < 0`, so a dual-mirror camera in the telescope-aligned orientation finds the same pixels as in the sim_telarray orientation (the previous branch gave wrong pixels for a rotated or tilted camera). Pixels with `nz >= 0` are unchanged.
- `obdeect stream to-grisu --telescope-config` matches stream telescopes to TLLOC lines in the GrOptics ground frame (x east, y north). It used the `P`-line frame (y south), so a telescope north or south of the array centre was not found or was matched to its mirror image across the east-west line (for example, VERITAS telescopes 2 and 4 swapped). (#118)
- Sources runs with more than one telescope write `telescope_photons_identical = 1`, and `obdeect propagation run --scattering` rejects such a run without `--scattering-primaries`. Before, the same pulse was scattered once per telescope, so the scattered signal was n times too large. (#142)

### Maintenance

- The camera frame C is the telescope frame translated along z for both mirror classes. The 180 deg rotation about x of the dual-mirror camera frame, and the matching undo in `to-simtel`, are removed: a dual-mirror photon keeps its direction (`cz < 0`) and the sim_telarray bunches are bit-identical to before. The camera and `to-simtel` check the sign of `cz` against the mirror class and reject other photons, so old dual-mirror camera-frame streams and the dish flasher on a dual-mirror telescope are rejected with an error. The `led` preset of mirror class 2 emits in the new frame. The documentation of the frames is updated. A flat camera with every pixel normal along -z uses the same fast pixel lookup as one with normals along +z. The GrISU frames are documented as in GrOptics: `P` and `S` lines x east, y south, z down; TLLOC telescope positions x east, y north, z up. (#118)

### API Changes

- Add `flat_rim` to the camera-window parameters: the ring between the aperture and outer
  radius is traced as a transparent flat plate whose faces meet the faces of the spherical cap,
  without a step. A photon leaving the glass through its edge at the outer radius is blocked. (#146)


## [v0.17.1] - 2026-12-11

### Maintenance

- Camera: tests for the skip cut of a thinned stream (minimum photon count with efficiency bounds) and for EventIO array events of more than 32 telescopes. No change of results. (#138)
- The camera skips the nearest-pixel search for a photon on the plane of a flat camera that lies outside the pixel grid or in a grid cell without pixels. A wide flasher, with most photons outside the camera, runs about 7 times faster (30 to 4 CPU s for 20 events of 1e6 photons); the output is unchanged. (#139)
- The release wheel build runs one job per wheel (Python version and platform tag) instead of building the wheels of a platform in sequence, and runs the wheel test suites in parallel with pytest-xdist. All wheels are still built and fully tested. (#140)


## [v0.17.0] - 2026-12-10

### Added

- The native `obdeect camera run` with `--array-config` decides and writes each shower as soon as it is complete (EventIO events and npz columns go to temporary files, the output is written at the end), so the memory of the telescope events no longer grows with the number of showers (a few MB of per-shower bookkeeping still do); the EventIO and npz files are unchanged. New options: `--keep-all-events` (keep every measurement of every telescope event; `--output` does too), `--buffered` (hold all telescope events and write after the run; needed for streams whose telescope events of a shower are not contiguous or that repeat an event record with other metadata, and used without `--array-config`) and `--tmpdir DIR` (temporary files, default `$TMPDIR`, else the directory of the output). Without them the native run also frees the per-pixel truth and the per-group trigger arrays of every telescope event and the samples of events that are not triggered. (#136)

### API Changes

- Configure camera-window bulk attenuation with `camera_window_transmittance`, the
  material transmittance through the nominal window thickness. A single
  refractive-index sample specifies a constant index across wavelengths.
  Traces can report the incident weight and window-only throughput. C++ callers
  of `trace_photon` can request throughput with `TraceOptions::window_transmission`. Set
  `opaque_rim` to false in the window parameters to trace through the rim. (#135)


## [v0.16.2] - 2026-12-10

### Fixed

- `obdeect camera run --eventio` writes the reuse factor `n_use` of the MC run header (the array reuses of a shower, from the core positions of the stream) instead of the number of showers, and an MC shower and MC event for every reuse of every shower, also for reuses (and showers) without a telescope event, as sim_telarray does. Readers that expect `n_use` MC events per shower (the reduced event lists of simtools) found showers with unset core positions. (#133)


## [v0.16.1] - 2026-12-10

### Fixed

- The native `obdeect camera run` (the program behind the `obdeect camera run` command) accepts `--metadata FILE.json` and writes it as sim_telarray history, as the Python `run` does. In v0.16.0 the option existed only in the Python reference, so the installed command rejected it ("unknown option"). A test now requires the same options in both implementations. (#131) (#131)


## [v0.16.0] - 2026-12-10

### Added

- `obdeect camera run --metadata FILE.json` writes the simulation metadata (global values and values per telescope) into the EventIO file as sim_telarray history (object 75, `HistoryMeta`), so that readers of sim_telarray files find the configuration of the simulation in obdeect output too. The Python `EventioWriter.write_history` writes the same blocks. (#129)


## [v0.15.2] - 2026-12-09

### Fixed

- Write the weight sum of the photons entering the camera as `photons` of the sim_telarray EventIO MC truth when the stream has no `photons_fiducial` (as for artificial light sources), instead of zero. (#127)


## [v0.15.1] - 2026-12-09

### Added

- `obdeect camera run --trigger-only` keeps only the trigger results of each event: the samples and the per-pixel photoelectron arrays are dropped as soon as the event is simulated, so memory stays small for runs where most events trigger (trigger-rate and bias-curve scans). It conflicts with `--readout-all`, `--pedestal-events`, `--array-config` and `--eventio`. (#122)

### API Changes

- Photo-electron list times (`pe_time`, `TelescopeResult.photoelectrons`) are absolute arrival times at the photosensor in the photon frame, as in sim_telarray, instead of times relative to the event time origin. (#123)


## [v0.15.0] - 2026-12-09

### Added

- `obdeect camera run` is a native C++ program (`obdeect-camera-run`) that reads the camera model JSON itself; the command starts it. It writes the same results (EventIO bit-identical, npz arrays equal) in about a third of the time, with the npz file uncompressed. (#116)
- Camera EventIO output follows the sim_telarray file content: `ArrayEvent`, `TriggerInformation` and `MCPhotoelectronSum` are written only for events in which a telescope triggered, `TrackingPosition` for every telescope of the array, `MCPhotoelectronSum` carries the photon and photo-electron counts, and the photo-electron list is stored for events selected by `store_photoelectrons`. (#119)

### Fixed

- Build the Python extension modules without nanobind's size optimization (`-Os`): the camera simulation, whose loops run inside the extension, is about 2 times faster. Results are unchanged. (#116)
- Camera: the `min_photons` cut uses the photon sum in the fiducial sphere (`photons_fiducial`, written by `from-corsika` before propagation), as sim_telarray does, instead of the weight sum after thinning and mirror reflection. (#119)

### Maintenance

- Camera: the trigger discriminator input evaluates the pulse shape only where it is non-zero, and the pulse-shape curves find their interval by walking forward over increasing times instead of bisecting. Results are bit-identical. (#116)
- The JSON reader of the optical models is shared by the components as `obdeect/stream/json.hpp`; `obdeect/ray_tracing/json.hpp` keeps the old name. (#116)
- Camera: the pulse shapes are tabulated once per event on the grids that pulse times are snapped to, the analog-sum trigger shapes each pixel once per event, the pixel lookup stops after the first ring, the single-photoelectron sampler uses a bucket index, and the readout reuses the trigger-path samples of a digital-sum camera. Results are unchanged (the tabulated shapes differ from direct evaluation by rounding, below 1e-12 relative). (#116)
- Ray tracing: the per-wavelength efficiency bound of a mirror collects its distinct reflectivity tables once, the figure-error bound of a facet is computed once in `prepare()`, and propagation looks up the envelope table through a bucket index. Results are bit-identical. (#116)
- Add tests that obdeect output can be read from ctapipe. (#117)


## [v0.14.0] - 2026-12-07

### Added

- Model run-level pedestal calibration errors in camera digital-sum triggers without changing raw ADC samples. (#112)
- Add Gaussian wavelength spectra to ray-tracing emitters using a peak wavelength and full width at half maximum. (#113)

### Fixed

- Rotate tilted camera pixel apertures with their module to match the sim_telarray edge convention. (#111)


## [v0.13.1] - 2026-12-06

### Maintenance

- Add release workflow: `git tag vX.Y.Z && git push origin vX.Y.Z` opens a pull request with the changelog and citation update; merging it moves the tag, creates the GitHub release and publishes to PyPI. (#107)


## [v0.13.0] - 2026-12-05

### Added

- Add a self-contained `shower` example (`src/shower/examples/gamma-1tev/`) with typical
  parameters (1 TeV gamma, 20° zenith, compact four-telescope array, standard atmosphere) that
  runs with a single `obdeect shower run` command and is shipped with the installed package. (#102)
- The convex hull of `convex_polyhedron` structure elements uses the exhaustive search for up to 16
  corners and an incremental algorithm above that, instead of always testing every vertex triple
  (issue #84). The face planes, their order and the model hash are unchanged. (#103)
- Two-dimensional tabulated angular profile for point sources: the run-file angular kind `table_2d`
  (`theta_x_deg`, `theta_y_deg`, `value`) gives the intensity per solid angle over the offsets of the
  emitted direction from the source axis in x and y. Sampling uses the counter-based random numbers of
  the direction stream and is deterministic. Points only, with no target. The ray-tracing point
  emitter (`emitter_photons`, `trace_emitter`, `trace_emitter_blocks`) takes the same table as
  `intensity=(theta_x_deg, theta_y_deg, value)`. (#105)

### API Changes

- Compiling an optical model moved out of the core class: `OpticalModel.from_records` and
  `OpticalModel.from_simulation_models` are replaced by `optical_model_from_records` and
  `optical_model_from_simulation_models` (importable from `obdeect.ray_tracing`), so that the core
  model no longer depends on the importers. The cubic-spline helper moved to
  `obdeect.ray_tracing.numerics`; the shim modules `obdeect.ray_tracing.simtel_tables` and
  `obdeect.ray_tracing.formats` were removed (use `obdeect.ray_tracing.importers.sim_telarray`). (#104)


## [v0.12.0] - 2026-12-04

### Added

- Camera run, EventIO output and ray tracing:

  - EventIO output carries the MC truth of each event (MC shower, MC event and photo-electron sums)
    and an MC run header with the number of simulated showers and their energy range. Reused showers
    are separate array events with their own event numbers, the MC shower block is written once per
    shower, and shower energies are in TeV.
  - SiPM cell saturation in the camera model (`pixel_cells`): the photon pulses of a pixel are scaled
    by exp(-(n-1)/pixel_cells) for n primary photo-electrons in the pixel.
  - `obdeect camera run` takes one camera model per telescope (`--telescope-model`), so that mixed
    arrays of different telescope types run in one job.
  - One camera-frame implementation for emitter blocks in the ray tracer, selected with
    `trace_emitter_blocks(frame="camera")`; `frame="telescope"` returns telescope-frame photons.

  (#99)

### Fixed

- Camera detection and MC truth:

  - Pixel assignment follows the photon to the sensitive plane of the pixel it reaches, so
    module-tilted pixels of a curved focal surface (SST) pick the module the photon hits.
    The x/y lookup on the camera plane overstated the SST photoelectrons by about 6 %.
    Flat cameras are unchanged.
  - The quantum-efficiency weighted photon sum (`photons_atm_qe`, `weight_qe`) applies the
    angle-independent cover of the camera filter, the collection efficiency and the camera
    transmission, for read-out and skipped events.
  - `obdeect camera run --array-config` fails with an error when the stream contains a telescope that
    the array configuration does not list.

  (#99)

### Maintenance

- Improve efficiency of sdist CI and run PyPI in parallel. (#97)
- Add type stubs for the native extensions (`_core`) of all six components and fix the
  library-level type errors found by `ty check`. The stubs ship in the wheels and let a type
  checker verify the Python-to-C++ boundary instead of treating every native symbol as `object`. (#98)


## [v0.11.2] - 2026-12-03

### Fixed

- Fix ray tracing of direct flasher light moving upward from inside the telescope: it is no longer blocked by the camera body obscurers of the incoming leg. (#95)


## [v0.11.1] - 2026-12-02

### Added

- Expose the camera SPE sampler mean and array-trigger schema version for camera model exporters. (#93)

### Maintenance

- Update the user guide and component documentation for gamma-ray showers and camera simulation, including pipeline frames and camera outputs. (#92)


## [v0.11.0] - 2026-12-02

### Added

- **Camera:** Add the development-stage `obdeect-camera` component, with versioned camera
  models, detection and electronics response, local and array triggers, FADC readout, and
  EventIO input and output. `obdeect camera check` validates models; `obdeect camera run`
  supports NPZ and EventIO output, stereo, calibration readout and parallel telescope
  simulation with `--workers`. (#86, #90)
- **Shower and sources:** Generate Cherenkov photon streams from gamma-ray showers in a flat
  atmosphere with `obdeect shower run`. Model lidar, laser-beam and satellite laser emissions,
  including atmospheric scattering and optional molecular Rayleigh polarization. Sources support
  upward and horizontal beams, wavelength spectra and camera-frame flasher emissions. (#77, #80,
  #81, #85, #86, #87, #88)
- **Propagation:** Add sky-frame conversion for CORSIKA streams, wavelength-dependent air
  dispersion, aerosol phase functions and Rayleigh depolarisation. Propagation and scattering
  support upward photons and telescope-sphere ground representations, including near-horizontal
  paths. `obdeect propagation pathlen` reports the in-telescope optical path. (#78, #80, #81)
- **Ray tracing:** Trace flat or spherical camera windows, including refraction, transmission
  losses and delay. Add non-sequential reflections, per-element scatter and reflectivity, rigid
  optical positions and orientations, and deterministic facet and segment figure errors. Ray tracing accepts photons
  arriving from below and from points on or inside the telescope sphere. (#68, #80, #81, #88)
- **Photon streams:** Format 1.1 supports signed `cz` directions; format 1.2 adds a `path` column
  and a telescope-sphere ground representation. Readers continue to accept formats 1.0 and 1.1.
  `from-corsika` converts 3D photon bunches. The Python reader and writer accept path-like objects,
  and the reader supports context management and standard input. (#80, #81, #83)
- **sim_telarray interoperability:** `to-simtel` supports `--bypass-optics 1|2|3` for telescope-
  and camera-frame photons. The EventIO reader decodes curved focal surfaces and tilted pixels.
  (#86)

### Changed

- Transmission tables now use linear wavelength interpolation by default. Use
  `--wavelength-interpolation floor` to reproduce the previous sim_telarray-style row lookup.
  (#78)
- Models with camera-window records require `obdeect ray-tracing compile --camera-window
  flat|sphere`; spherical windows require `camera_filter` to be `none`. Compiled segmented models
  made before the dish vertex was stored must be recompiled for in-telescope path calculations.
  (#68, #78)
- Propagation with extinction requires an explicit `--pathlen` (or Python `pathlen_m`); pass zero
  to reproduce the former default. `--observation-level` in `convert-table` is deprecated in
  favour of `--site-altitude`. (#83)
- Compiling a telescope without a site requires `--propagation-group-index`; use `1.0` for the
  previous behaviour. The corresponding Python omission is deprecated. (#83)
- Point-emitter sampling and `trace-stream` use revised random keys. Results for the same seed
  change, including downstream results, while retaining the same statistical distributions. (#83)
- The C photon-stream API adds `OBDEECT_STREAM_COLUMN_PATH` and advances to ABI version 2.
  sim_telarray conversion rejects upward or horizontal ground- and telescope-frame photons, and
  sphere rows emitted inside the sphere; GrISU conversion rejects sphere runs. (#80, #81)

### Fixed

- Improve atmospheric refraction and dispersion accuracy near the horizon, and accept fixed
  wavelengths and finite weighted bunches in propagation. Propagation summaries account for
  scattered and thinned photons, and efficiency status is merged correctly. (#77, #78, #83)
- Reject malformed photon streams, invalid CORSIKA records and unsupported conversions instead of
  silently accepting or discarding data. Stream writers enforce record nesting, and stream tools
  report write failures. Propagation and optical-model inputs are also validated more strictly.
  (#83)
- Fix ray tracing for event numbers of 256 or more, detected-only PSF effective areas, and photon
  heights on curved dual-mirror focal surfaces. (#83, #90)
- Correct the azimuth convention for muon and shower source presets, improve disc-target sampling,
  and apply preset seed overrides consistently. (#77, #83)
- Preserve nanosecond timing precision in array triggers and apply sim_telarray's coincidence-gate
  rounding allowance. Reject invalid discriminator time steps. (#89)

### Maintenance

- Improve performance across propagation, stream conversion, ray tracing, sources, shower and
  camera simulation. (#82, #83, #89)
- Move ray-tracing importers to `obdeect.ray_tracing.importers`; the former modules continue to
  re-export them. The Python and command-line stream tracers now share the native implementation.
  (#83)


## [v0.10.1] - 2026-11-20

### Fixed

- Accept near-horizontal photon directions whose float32 cosines round to cx^2 + cy^2 slightly above 1 in propagation. (#74)
- Fix building of documentation in CI for legacy obdeect versions. (#75)

### Maintenance

- Switch CI runners from ubuntu 24.04 to 26.04. (#73)


## [v0.10.0] - 2026-11-20

### Added

- `obdeect ray-tracing trace-stream` is a native program, like the other stream stages: no Python or NumPy start-up per call, and the photon loop around the tracer runs in C++. Same options and the same output stream, bit for bit, as the Python `trace_stream` (checked by `test_stream_native.py`). (#67)
- `obdeect stream to-simtel --keep-telpos-height` keeps the TELPOS height of camera-map telescopes (default: z set to 0), for array runs where sim_telarray needs the real heights. (#69)

### Fixed

- The `cz` column check of photon streams compares `cz` with `-sqrt(1 - cx^2 - cy^2)` in the squared form `cz^2` against `1 - cx^2 - cy^2`. Photons with near-horizontal directions (|cz| below about 1e-3) that a float32 stream stores as a unit vector are no longer rejected by the propagation, sources and ray-tracing stages ("cz column does not match cx, cy"). The check still requires `cz < 0`, and a clearly wrong `cz` is still rejected. (#71)

### Maintenance

- Introduce custom `StdinBuffer` to address performance issues when reading from `std::cin`. (#70)


## [v0.9.2] - 2026-11-16

### Fixed

- Fix ubuntu version in deploy runners.

### Maintenance

- Add a test for version and data in CITATION.cff. (#64)

## [v0.9.1] - 2026-11-16

### Fixed

- citation string in CITATION.cff

## [v0.9.0] - 2026-11-16

### Added

- Atmosphere stage: optional Earth curvature for the extinction airmass (`curvature` = `none`, `corsika` or `spherical`, with `earth_radius_m`); the slant optical depth replaces the plane-parallel airmass, and CORSIKA CURVED input is detected from the EVTH flag so that curvature is never applied twice. See the propagation curvature page. (#48)
- Atmosphere stage: in the `spherical` curvature mode, refraction is now applied in spherical shells. With an atmospheric profile the rays are bent and the air delay follows the bent ray (with `refraction_applied` = 1 only the air delay along the straight line is added). See the propagation curvature page. (#50)
- Atmosphere stage: `obdeect propagation run --telescopes ID[,ID...]` (Python: `telescopes=`) keeps only the listed telescopes. Their photons are not decoded; the blocks of other telescopes are dropped from the output. The kept telescopes' output is byte-identical to the full run with the other blocks removed. Not combined with scattering. `obdeect.stream.Reader(path, photon_telescopes)` skips the photons of other telescopes the same way. (#52)
- Atmosphere stage: `obdeect propagation run --threads N` runs the extinction of each chunk on N threads (default 1). The output is byte-identical for any N. (#55)
- `obdeect ray-tracing trace-stream` traces several telescopes with their own optical models in one process: `--model ID=PATH`, repeated (Python: `trace_stream({id: model, ...}, ...)`). The output is one camera-frame stream in event order, so an array no longer needs one process per telescope and a merge of their streams. Each telescope block carries the efficiency status of its model. `--model PATH` (one model for every telescope) is unchanged. (#60)

### Fixed

- Photon indices (`first_index`) now continue across CORSIKA array reuses of the same telescope and event, so the random draws of propagation and ray tracing differ between reuses. The sim_telarray writer expects the continued numbering within an event; propagation and `stage.transform` keep it in their output. (#43)
- The night-sky background sampler now places entry points uniformly over the projected telescope disc (`ri = sqrt(u)`, previously `1 - sqrt(u)`), so the flux is isotropic. The mean emission distance `E[zi]` is now 2/3. (#47)
- `obdeect stream to-simtel` now refuses a camera- or telescope-frame stream whose efficiency status does not show the atmosphere as applied: a status without `atmosphere`, or with it `pending`. Before, a stream from `obdeect ray-tracing trace-stream` built on an unpropagated CORSIKA stream was converted without the atmosphere. The error names the factor and exits with status 1. Use `--allow-pending-atmosphere` (Python: `allow_pending_atmosphere=True`) where sim_telarray applies the atmosphere in that frame. Ground-frame streams and streams without any efficiency status are unchanged. (#58)
- Ground-frame photons at grazing pointing (zenith above about 70°) were placed on an input plane above the incoming obscurers only. Where the dish reaches above that plane, photons started behind the mirror and were lost (about 20 % at zenith 86.8° for a dish reaching far above its camera). The plane now lies above the primary mirror (and the secondary if it blocks incoming light) too, and `trace_bunches` rejects a plane below such a mirror. (#59)
- Segmented telescopes without a `mirror_offset` record compile with an offset of zero, as the other telescope types already do, instead of failing with `missing parameter mirror_offset`. (#61)

### Maintenance

- Use the top-level `[[tool.dynamic-metadata]]` entries of scikit-build-core for the version and the component dependencies; the deprecation warning in the wheel builds is gone and the built metadata is unchanged. (#39)
- Faster CI: native and Python tests run in parallel jobs (native tests once per platform, Python 3.15 on one platform), sanitizers per component, FMA and ThreadSanitizer for ray tracing only, the documentation installs only the documented packages, and pull requests build wheels for one platform; jobs without compilation run on ubuntu-slim. The release publishes each PyPI project even if another upload fails; the TestPyPI channel is removed. (#40)
- Remove duplicated code between the components: one number parser, command-line helper, `Vec3`, telescope-position conversion, 1/λ² wavelength draw and CORSIKA atmosphere-profile reader now live in `obdeect-stream`. Every native tool exits with status 2 on a usage error and accepts `--version`. Propagation and ray tracing draw continuous wavelengths instead of integer nm, so their per-photon results change slightly (mean wavelength about +0.5 nm). (#41)
- Rewrote the documentation: a user guide, common landing pages for all components, separate pages for random numbers, efficiency status, GrISU export and legacy extinction tables, and no test sections. Renamed "ledger" to "efficiency status" in the code (including some error messages), and photon-stream files now use the extension `.pst` instead of `.ps`. (#46)
- Validation scripts moved to obdeect-validation (CORSIKA and stream container check, chain test, flasher, LED and IACT helpers). (#51)
- Faster `point-source` with several telescopes: the photons of an event are generated once and written for every telescope instead of once per telescope (14 to 74 times faster for 4 to 64 telescopes in the measured cases). Random draws that a fixed spectrum or a zero-width pulse does not use are skipped. The output is byte-identical for the same seed. (#52)
- Faster `trace-stream` for several telescopes: the photon reader does not decode the columns of photon chunks from telescopes that are not traced. Their headers and payload sizes are still validated, and their `frame` and `first_index` are set. Output for the traced telescopes is unchanged (byte-identical). (#53)
- Faster `obdeect <component> <command>` start-up: the command loads only its own component. Before, every call also imported NumPy through the ray-tracing component (about 0.1 s per call, most of the light-source chain overhead). Output is unchanged (byte-identical). (#57)


## [0.8.0] - 2026-11-13

### Added

- Added `obdeect ray-tracing trace-stream`: traces a photon stream (G or T photons) through an optical model and writes camera-frame (C) photons, applying the mirror-reflectivity and telescope-transmission factors of the efficiency ledger (see photon-stream docs). With `--telescope-transmission angular`, only the angular part t(θ)/t0 is applied and the on-axis value is left as the pending ledger factor `telescope_transmission_constant`. (#36)
- obdeect now contains the photon stream, atmospheric propagation, light sources and ray tracing as components. Install all of them with `pip install obdeect`, or one by one (`obdeect-stream`, `obdeect-propagation`, `obdeect-sources`, `obdeect-ray-tracing`); run them with one command, `obdeect <component> <command>`. (#37)

### Fixed

- Orthonormalise the rotation axes of the facet mirror scatter against the normal at the hit point. On curved facets the vertex tangent is not perpendicular to it, which shrank and skewed the scattered-ray width; results with `mirror_reflection_random_angle` change at the 1e-4 level for typical facets. Parse numbers in optical-model files independent of the process locale (`std::from_chars`, or the classic locale where unavailable); a decimal-comma locale no longer truncates `1.5` to `1`. (#35)
- Ray tracing draws its random numbers with the generator key shared by all components (seed, event, telescope, photon, stream); traced photons differ from earlier releases for the same seed. Photon ids must lie below 2^40. A single-wavelength light source (equal minimum and maximum wavelength) no longer stops `obdeect ray-tracing trace-stream`. (#37)

### Maintenance

- Document the mirror scatter conventions (facet rotations and polynomial-mirror slope perturbations) in the optics page. Compact the columns of `detected_only` results in parallel (the serial copy made it slower than writing every row) and compile with `-fno-math-errno` on GCC and Clang; results are unchanged. Pin all GitHub Actions by commit SHA and update them with Dependabot, take the version from the git tag only (drop the stale CMake version), bring `CITATION.cff` to the released version and test that it matches releases. Run the native tests under ThreadSanitizer and clang-tidy on tests and benchmarks in CI; the benchmark tools no longer let exceptions escape `main`. (#35)
- One repository, one version and one set of workflows: the gstrickd, dlufd and dlamb repositories are merged here with their history. (#37)


## Ray tracing (released as obdeect up to v0.7.2)

### [v0.7.2] - 2026-11-06

#### Added

- Expanded the agent guide (`AGENTS.md`) with the repository layout, CI-equivalent sanitizer and FMA build commands, pre-commit coverage, and corrected paths and references. (#27)
- Add a --version to the obdeect executable. (#32)

#### Fixed

- Accept two components for axes offsets (as expected by the simulation models). (#31)
- Include the Python headers before the standard library in the bindings, fixing source builds with Python 3.15 that failed on `_POSIX_C_SOURCE` redefinition warnings. Wheels are now also built for Python 3.15. (#33)

#### Maintenance

- Reduce external python dependencies. (#28)
- Pull-request documentation builds only build the dev pages; releases are rebuilt on `main` and tags. Changelog fragments of type `maintenance` are now accepted. (#33)


### [v0.7.1] - 2026-11-04

Bug fix release.

#### Fixed

- Support both components of the `axes_offsets` telescope parameter. The compiled optical model
  now includes the transverse offset, allowing models such as SSTS design v2.0.0 to run with
  obdeect. (#31)

### [v0.7.0] - 2026-11-04

Trace air-shower Cherenkov photons and pass them on to `sim_telarray` using the
`bypass_optics` mode.

#### Added

- Air-shower photon bunches: `trace_bunches` takes `wavelength_law=(lo_nm, hi_nm)`, an exact
  1/λ² wavelength law with sim_telarray-style truncation to integer nm. It also takes
  `normalise_transmission`. Thinning sizes the output from the photons that survive.
- Telescope axes offsets are compiled into the optical model and applied when tracing. Input
  planes below an incoming obscurer are rejected, and `max_incoming_obscurer_z_m()` reports the
  obscurer height.
- New documentation: an air-shower photons guide, batch-tracing updates, and validation results
  in `docs/VALIDATION.md`.

#### Changed

- Matplotlib is no longer a core dependency. Install `obdeect[plot]` for plotting; `obdeect plot`
  without it fails with a message saying so.
- Reduced external Python dependencies. `scipy` is no longer a dev dependency, and `astropy` is
  only needed for regenerating figures (`obdeect[figures]`).
- CI runs the Python lint through pre-commit, and the test job installs `.[plot]`.

### [v0.6.0]

#### Changed

- The PyPI distribution is named `obdeect`. Install with `pip install obdeect`.
  The repository is hosted in the `gammasim` organisation.

### [v0.5.0]

Maintenance release: CI workflows and changelog. No change to the code or the Python API.

#### Changed

- The documentation workflow uses `actions/deploy-pages` v5 (Node.js 24).
- The publishing workflow uses `actions/download-artifact` v8. A download whose hash does not
  match the expected hash now fails the workflow.
- The changelog is rebuilt from the git history for all releases from 0.1.0 on.

### [v0.4.0]

Performance release for the optical ray tracer, with additions to the Python API and the
command line. The optical-model format is unchanged (`obdeect.optical-model.v2`).

#### Added

- `OpticalModel.trace` keyword arguments `outputs`, `detected_only`, `classify_losses` and `pool`.
- `ThreadPool` (persistent worker pool) and `trace_many` (several telescopes in one call).
- `trace_bunches`, tracing of CORSIKA-style photon bunches.
- `OpticalModel.obscurer_hits` and the command `obdeect obscurers`: the obscurers on the path
  of each photon, counted as `crossed`, `first` and `sole`.
- Optional fused multiply-add build, `-DOBDEECT_USE_FMA=ON` (x86-64, `-mfma`; off by default).
- CI job that builds and tests with `OBDEECT_USE_FMA=ON`.
- Documentation site (Sphinx, MyST Markdown) with the user guide, shadowing, telescope and optical
  element descriptions, light sources, batch tracing, physics limitations and the Python API.
  Figures show the telescope structure and the deviations from sim_telarray.
- Versioned documentation: development and tagged versions are published together to GitHub Pages,
  with a version switcher.

#### Changed

- Obscurers are indexed per optical leg: a bounding-box hierarchy for every leg, and a uniform
  x-y grid for the incoming leg and for the legs after the primary, walked cell by cell along the
  ray.
- Aspheric mirrors stop at the single root of the ray when the slope bound guarantees one root.
  A root in a segment gap is a miss, without scanning the aperture. Hits are unchanged.
- Segment membership on aspheric mirrors uses a cell grid with cached verdicts.
- Asphere sag and slope are evaluated as polynomials in r² (rounding-level change).
- `telescope_transmission` is checked by `response_bound`, which raises `ModelError` for an
  unsupported transmission instead of accepting it.
- Replay comparison has tiers, used to check results across builds.
- Source comments and docstrings describe obdeect's own conventions instead of sim_telarray's.
  No change in behaviour.

#### Fixed

- Secondary baffle: a fourth value not below R1 is read as the outer radius, as in sim_telarray,
  instead of as the wall thickness. No current model uses this value.
- Bunch acceptance rejects axes that are not finite or not increasing; wavelength density nodes
  must start above 0 nm.
- A failure while starting the thread pool no longer leaves joinable threads behind; an
  exception in a task is rethrown to the caller and the remaining chunks are skipped.

### [v0.3.0]

Phase 2: calibration light.

#### Added

- Point emitters: `emitter_photons` makes weighted photons towards a target disk, with Poisson
  statistics.
- `trace_emitter` and `trace_emitter_blocks`, which trace emitter light in blocks of 250,000
  photons, so memory stays bounded.
- Direct tracing of photons that start inside the telescope (flashers), with `trace(direct=True)`.
- Documentation of the hand-off of photon bunches to sim_telarray for dual-mirror telescopes.

#### Changed

- Segment footprint frames are computed once per optical model. Results are bit-identical; SST
  tracing is about 1.7 times faster.

### [v0.2.1]

#### Added

- Linux arm64 wheels.

### [v0.2.0]

Phase 1: optical models for in-process use by simtools, with sim_telarray equivalence.

#### Added

- Python API and `obdeect` command line with `compile`, `trace` and `plot`.
- Compilation of CTAO optical models from simulation-models: mirror lists, telescope structure
  (one table with explicit shapes), telescope transmission, camera transport, patch productions.
- Photon diagnostics and CTAO validation scripts.
- Deterministic optical transport.

#### Changed

- Detector and ray-tracing seeds are separate.
- Legacy optical-model seeds are read compatibly.

#### Fixed

- Optical input validation and deterministic boundary selection.
- GCC header portability and the macOS wheel deployment target.

### [v0.1.0]

First version: a C++20 ray tracer with a Python package.

#### Added

- C++20 artificial 400-nm source, spherical primary and focal-screen tracer.
- Simple MST-inspired camera and four-mast pre-primary shadow model.
- CSV trace-path output and optional Matplotlib diagnostic plot.
- CMake, Python packaging, tests, linting CI, BSD-3-Clause license and citation metadata.

## Photon stream (released as gstrickd)

### [v0.1.0] - 2026-11-08

First functional release. gstrickd defines the photon stream that connects the modules of a
Cherenkov-telescope simulation chain (light sources, atmosphere, optics, camera), and converts
CORSIKA output into this stream and the stream into sim_telarray and GrISU/GrOptics input.

#### Added

- Photon-stream format 1.0 (`docs/format.md`): run, event and telescope records; photons as
  float32 columns (position, direction, time, emission height, weight, wavelength) in chunks of
  at most 65536 rows; frames sky, ground, telescope and camera; MC truth of runs and events; an
  efficiency status that records for each factor (atmosphere, QE, mirror reflectivity, ...)
  whether it is applied, pending or applied as an envelope. Readers reject unknown major
  versions.
- Reader and writer in C++20 (header-only, standard library only, `gstrickd/stream.hpp`), in
  Python (`gstrickd.Reader`, `gstrickd.Writer`, photon columns as NumPy arrays) and in C
  (`gstrickd/gstrickd.h`, `libgstrickd_c`) for programs in other languages;
  `gstrickd.stage.transform` for writing a processing stage in Python; conformance streams in
  `cpp/tests/data/conformance/` for testing independent implementations.
- Counter-based random numbers (Philox) keyed on seed, stage, event, telescope and photon, and
  the stage ids of all chain modules, so that results do not depend on thread count or chunk
  size.
- `corsika2ps`: CORSIKA IACT EventIO files (long, compact and split photon blocks) to a photon
  stream. The EventIO reader and writer are part of gstrickd.
- `ps2simtel`: photon stream to sim_telarray input for ground-, camera- and telescope-frame
  photons, with a camera map per telescope and the required `Bypass_Optics` value reported.
  It checks the efficiency status, so that no factor is applied twice or not at all
  (`--allow-pending`; `--scaled-factor qe` when the QE is thinned before ray tracing), writes
  the run and event headers for streams from light sources, and an atmospheric profile with
  `--atmprof`. More than 1 GB/s through a pipe.
- `ps2grisu`: ground-frame photon streams as GrISU/GrOptics photon text input, with telescope
  matching from a `TLLOC` file.
- `ps-cat` (summary and concatenation of streams) and `ps-tee` (one stream to several
  consumers). Every tool reports its version and the stream-format version with `--version`.
- Wheels for Linux (x86-64, ARM) and macOS with the C++ headers, the C library and a CMake
  package (`find_package(gstrickd 0.1)`; `python -m gstrickd --cmake-dir`, `--include-dir`,
  `--lib-dir`). Supported platforms are Linux and macOS.


### [v0.0.1] - 2026-11-07

#### Added

- Initial repository skeleton (build, packaging, CI, documentation); no functionality yet.

## Light propagation (released as dlufd)

### [v0.1.0] - 2026-11-08

First functional release of dlufd's atmospheric photon-propagation tools.

#### Added

- `dlufd-propagate` and `dlufd.propagate` process gstrickd photon streams, moving sky-frame photons to the telescope plane and applying atmospheric effects. (#4)
- Atmospheric extinction from transmission tables, wavelength assignment for photons without a wavelength, and early thinning with an efficiency envelope. Extinction can include the photon path inside each telescope, with a path length set per telescope. C++ and Python APIs are available. (#1, #7)
- Refraction and air-travel-time calculations from an `atmprof` refractive-index profile, including group-index timing. (#2)
- Optional single scattering of light-source photons using Rayleigh or Henyey-Greenstein scattering. Scattered photons are directed towards telescope spheres and use an independent random stream. Scattering is off by default. (#3, #5)
- Geometry-only propagation with `--no-extinction` (`extinction=False` in Python): assign missing wavelengths, refract photons and calculate air delay without applying extinction or thinning. Photon weights are preserved so a later stage can apply the atmosphere. (#9)
- `dlufd-convert-table` and `dlufd.convert_table` convert supported legacy extinction tables to dlufd's transmission-table format. (#14)

#### Maintenance

- Photon-stream handling uses gstrickd's shared format and atmosphere-stage identifier. CMake finds the installed package before fetching it. (#8)
- Linux and macOS are supported; Windows is not supported. (#12)


### [v0.0.1] - 2026-11-07

#### Added

- Initial repository skeleton (build, packaging, CI, documentation); no functionality yet.

## Light sources (released as dlamb)

### [v0.1.0] - 2026-11-08

The first functional release of dlamb provides a C++20 photon-generation core,
a Python API, and command-line tools for producing gstrickd photon streams from
artificial and natural light sources. Sources can be emitted in the sky, telescope,
or camera frame, with configurable geometry and angular, spectral, and pulse
profiles. This release establishes the source models and stream-writing interface;
atmospheric propagation, telescope optics, and camera simulation remain outside
dlamb's scope.

#### Added

- C++ core and Python API (`dlamb.source`) for generating photon chunks from point emitters and stars, with angular, spectral, and pulse profiles and disc or sphere targets. (#1)
- Command-line generators for flashers (`dlamb-flasher`, with dish and secondary types), LEDs (`dlamb-led`), point sources, beam scans, laser beams, night-sky background, and muon tracks. The tools write gstrickd photon streams. (#2, #3, #4)
- Direct camera-plane output for dish flashers via `dlamb-flasher --type dish --frame camera`, including straight-line propagation and the corresponding path-length time offset; documentation for using dlamb with sim_telarray. (#8)

#### Maintenance

- Build against an installed gstrickd package so stream constants and format checks use the gstrickd definitions. (#7)
- Documented source geometry, units, options, and a physics-based specification of the source models, distributions, stream records, random-number keys, and test expectations. (#9, #12)
- Reimplemented the light sources against the specification and tests. (#13)
- Supported build platforms are Linux and macOS. (#11)


### [v0.0.1] - 2026-11-07

#### Added

- Initial repository skeleton (build, packaging, CI, documentation); no functionality yet.
