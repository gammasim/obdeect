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
provenance. Truncation at the plotted limits also removes the outer tails.
Both effects limit predictions of the lateral light distribution and image width.

The supplied model declares `"calibrated": false`. Its energy and zenith limits
define the accepted inputs. They provide no guarantee of accuracy within that range.

## Sampling and geometry

Photons are sampled independently for each telescope, with directions concentrated
around its sphere. The refraction margin widens this angular range to include rays
that can bend into the sphere during propagation. Too small a margin can exclude
such rays and bias the light yield low. Comparisons with forward sampling can
test angular coverage and integration precision for a given atmosphere and geometry.

The minimum axis cosine excludes electron tracks nearly parallel to the shower
front, where the conversion from slant depth to track length becomes singular.

Positions are in metres, with axes north, west, and up. The origin is the
array centre at observation altitude. Telescope IDs start at one and occur
without gaps. The primary travel azimuth (`azimuth_deg`) is measured from
north towards west, the y axis, so it increases counterclockwise seen from
above. The sources presets measure azimuth clockwise from north towards east,
so the two conventions differ. Emission time is in nanoseconds relative to
the planar shower front at the core on the observation plane. Wavelengths
are in nanometres. The first-interaction input is slant depth in g/cm²,
measured along the primary axis.

The first-interaction depth can be fixed per event or sampled from equally weighted
calibration showers. Varying this depth changes the altitude of shower development
and hence the air density and refractive index at emission. Repeated sampling at
fixed depth probes numerical fluctuations in the light yield.

## Example

The [1 TeV example](https://github.com/gammasim/obdeect/tree/main/src/shower/examples/gamma-1tev)
includes a run configuration, model and atmosphere profile for four telescopes at 20° zenith.

```sh
obdeect shower run src/shower/examples/gamma-1tev/run.json -o emission.pst
```

[Propagation](../propagation/simulation.md) requires the same atmospheric profile for
consistent refraction and timing. Extinction requires a site transmission table.
