# Gamma-ray showers

`obdeect shower run` writes weighted Cherenkov photons in the sky frame at
emission. It simulates Cherenkov light from gamma-ray air showers in a
flat atmosphere, using the average particle distributions of
[de Naurois and Rolland](https://arxiv.org/abs/0907.2610v3). The particle
distributions depend on the first-interaction depth; the model does not simulate
the remaining shower-to-shower fluctuations. Particle arrival delays,
hadronic showers, and trigger efficiencies are outside this model.

A 12-shower CORSIKA pilot at 1 TeV and 20° zenith found two observables
outside its acceptance ranges. The mean camera image width at 50 m was
29% larger, and the mean photon arrival time at 150 m was 4.23 ns earlier.
Use that comparison to assess applicability to image-shape and timing
studies. [CORSIKA pilot and bootstrap intervals][corsika-pilot]

[corsika-pilot]: https://github.com/gammasim/obdeect-validation/blob/d4298696f66452869cd2ef9a3e1e73c0203b4e26/reports/2026-11-30-shower/README.md

## Run configuration

Use a version 1 JSON file. Input artifact paths are relative to that file.

```json
{
  "version": 1,
  "model": "de-naurois-rolland-v1.json",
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
`src/shower/models/de-naurois-rolland-v1.json`. Its energy and zenith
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
without gaps. The primary travel azimuth increases from north towards west.
Emission time is in nanoseconds relative to the planar shower front at
the core on the observation plane. Wavelengths are in nanometres. The
first-interaction input is slant depth in g/cm².

For ensemble draws, supply a top-level `first_interaction_file` with
`{"version": 1, "depths_g_cm2": [...]}`. Each entry represents one equally
weighted calibration shower. Events with explicit depths use those depths.
The generated stream records the selected depth and the SHA-256 hashes of
the input artifacts.

```sh
obdeect shower run run.json -o emission.pst
obdeect propagation run --no-extinction --profile atmprof1.dat \
    --site-altitude 2156 --ground-representation sphere --seed 42 \
    --mode weighted -i emission.pst -o arrivals.pst
```

Use the same atmosphere profile in both commands. The example carries
geometrical acceptance and travel time through propagation. Supply the
site transmission when modelling extinction. The resulting ground-frame
stream can go to the existing ray tracing and camera stages.
