# Gamma-ray showers

:::{warning}
**Development tool, not for physics.** The shower model is a parametrized approximation for
developing and testing the simulation chain. Its results must not be used for physics analyses,
performance estimates or publications. Use a full air-shower simulation such as CORSIKA instead.
:::

`obdeect shower run` simulates Cherenkov emission from gamma-ray air showers in a flat
atmosphere and writes weighted photons in the sky frame. It uses the average particle
distributions of [de Naurois and Rolland](https://arxiv.org/abs/0907.2610v3). These depend on
the first-interaction depth; remaining shower-to-shower fluctuations are not simulated. Particle
arrival delays, hadronic showers and trigger efficiencies are outside the model.

Assess the model's suitability for image-shape and timing studies against an appropriate
reference simulation.

## Example

The repository ships a self-contained example in
`src/shower/examples/gamma-1tev/` with typical values: one 1 TeV gamma at
20° zenith, a compact four-telescope array (LST-, MST- and SST-class
radii), and a standard atmosphere. Run it with a single command:

```sh
obdeect shower run src/shower/examples/gamma-1tev/run.json -o gamma-1tev.pst
```

from the repository root, or `obdeect shower run run.json -o emission.pst`
from the example directory. Installed packages carry the same directory
under `obdeect/shower/examples/`. The `README.md` there lists each value
and its provenance; the stream it produces feeds the pipeline below.

## Run configuration

Use a JSON file. Input artifact paths are relative to that file.

```json
{
  "model": "de-naurois-rolland.json",
  "atmosphere": "atmprof1.dat",
  "observation_level_m": 2156,
  "seed": 1701,
  "wavelength_nm": [300, 600],
  "events": [{
    "id": 1,
    "energy_gev": 1000,
    "zenith_deg": 20,
    "azimuth_deg": 0,
    "core_xy_m": [0, 0],
    "first_interaction_g_cm2": 35
  }],
  "telescopes": [{"id": 1, "centre_m": [100, 0, 0], "radius_m": 12}],
  "sampling": {
    "depth_strata": 64,
    "candidates_per_band_stratum": 64,
    "refraction_margin_rad": 0.002,
    "minimum_axis_cosine": 0.1
  }
}
```

The repository model artifact is at
`src/shower/models/de-naurois-rolland.json`. Its energy and zenith
limits restrict inputs. Scientific qualification is required within those
limits. The sampling settings above are illustrative. Check integration
precision and angular proposal support against forward sampling for the
atmosphere and geometry in use. The refraction margin widens the proposal
around the telescope sphere. The propagation stage applies the actual ray
bending and sphere acceptance. The minimum axis cosine excludes electron
tracks close to parallel with the shower front, where converting slant
depth to track length becomes singular. The native sampling test compares
forward and targeted estimates of both the sphere yield and a late-arrival
tail in straight-line vacuum geometry.

Positions are in metres, with axes north, west, and up. The origin is the
array centre at observation altitude. Telescope IDs start at one and occur
without gaps. The primary travel azimuth (`azimuth_deg`) is measured from
north towards west, the y axis, so it increases counterclockwise seen from
above. The sources presets measure azimuth clockwise from north towards east,
so the two conventions differ. Emission time is in nanoseconds relative to
the planar shower front at the core on the observation plane. Wavelengths
are in nanometres. The first-interaction input is slant depth in g/cm²,
measured along the primary axis.

For ensemble draws, supply a top-level `first_interaction_file` with
`{"depths_g_cm2": [...]}`. Each entry represents one equally
weighted calibration shower. Events with explicit depths use those depths.
The generated stream records the selected depth and the SHA-256 hashes of
the input artifacts. Each event record also holds `primary_id`, `energy_gev`, `zenith_rad`,
`azimuth_rad`, `core_x_m`, `core_y_m` and `first_interaction_m` (the height above sea level of the
first-interaction depth, in metres): the values that the camera EventIO writer needs for the
Monte Carlo truth blocks.

The photons of a telescope are drawn independently of those of the other telescopes (keyed on the
telescope identifier), each aimed at its own sphere. The sources component instead writes the same
photons into every telescope block; see `docs/sources`.

```sh
obdeect shower run run.json -o emission.pst
obdeect propagation run --no-extinction --profile atmprof1.dat \
    --site-altitude 2156 --ground-representation sphere --seed 42 \
    --mode weighted -i emission.pst -o arrivals.pst
```

From Python, `obdeect.shower.run.write_run(config, output)` writes the same stream from a
configuration loaded with `obdeect.shower.config.load(path)` (the command calls it). The shower
command is implemented in Python on top of the native core and has no separate native tool.

Use the same atmosphere profile in both commands. The example carries
geometrical acceptance and travel time through propagation. Supply the
site transmission when modelling extinction. The resulting ground-frame
stream can go to the existing ray tracing and camera stages.

## Physics inputs

- Geometry: flat, plane-parallel atmosphere with no Earth curvature (the run
  record sets `curvature_applied` to 0).
- Refractive index: n - 1 comes from the atmosphere profile at the emission
  altitude. The Cherenkov cone angle and yield use this n.
- Density: the profile's air density at the emission altitude, ρ (g/cm³),
  converts grammage to length: a slant depth step Δ (g/cm²) spans Δ / (100 ρ)
  metres. This sets the Cherenkov yield per depth step and the lateral
  displacements.
- Depth in the model: the particle model measures depth from first interaction
  in radiation lengths, X0 = 36.66 g/cm².
- Model range: primary energy 100 to 3000 GeV, zenith up to 40 deg
  (`primary_energy_range_gev`, `max_zenith_deg` in the model file).

## Limitations

The lateral Xr density (`lateral_x_points` in the model file) is a digitised,
rescaled trace of Figure 8 of de Naurois and Rolland. Its mean matches the
published value (0.02359), but its standard deviation is 1.39371, not the
published RMS of 1.021. The model file records this mismatch in its
provenance. Tails outside the plotted range are truncated. The model is a
research prototype, not a calibrated production model.

The model file therefore declares `"calibrated": false` (the status of a model without the field).
`obdeect shower run` prints a warning on stderr for such a model, and the run record of the stream
holds `shower_model_calibrated` (0 or 1) and the file's `shower_model_provenance`. Only a model
file that states `"calibrated": true` runs without the warning; no calibrated model is shipped.
