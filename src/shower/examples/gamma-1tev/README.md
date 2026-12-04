# Example: one TeV gamma-ray shower

A single-command shower run with typical parameters:

```sh
obdeect shower run run.json -o emission.pst
```

from this directory (from the repository root: `obdeect shower run
src/shower/examples/gamma-1tev/run.json -o gamma-1tev.pst`). The result is a
photon stream of weighted photons in the sky frame for one 1 TeV gamma-ray
shower and four telescope targets; it feeds the propagation, ray tracing and
camera stages as described in the [shower documentation](https://gammasim.github.io/obdeect/shower/index.html).

## Values

| setting | value | why |
|---|---|---|
| `observation_level_m` | 2156 | site altitude of the CTA-North production configuration |
| `wavelength_nm` | 240–1000 | standard Cherenkov wavelength range of the CORSIKA production configuration |
| energy | 1 TeV | fiducial gamma-ray energy, inside the model's 100 GeV–3 TeV range |
| zenith, azimuth | 20°, 0° | typical observation zenith (the model supports up to 40°) |
| first interaction depth | 40 g/cm² | representative value for a TeV primary; the average-shower model takes it as input |
| telescopes | 1 large (14 m), 2 medium (5.5 m), 1 small (2 m) | illustrative LST/MST/SST-class radii on a compact array |
| atmosphere | `atmosphere.dat` | standard atmosphere (see below) |
| seed | 1349 | fixed for reproducibility |

The telescope layout is illustrative, not a specific array; positions are in
metres north, west, up relative to the array centre at observation altitude.
Swap in the configuration your production setup writes (simtools) for real
runs: events, telescopes, first-interaction depths and the atmosphere are all
input data.

## Provenance

- `de-naurois-rolland-v1.json`: copy of the versioned model artifact from
  `../../models/de-naurois-rolland-v1.json` (de Naurois & Rolland,
  arXiv:0907.2610v3). The run records the file's SHA-256.
- `atmosphere.dat`: US Standard Atmosphere 1976 (CIRA-86) below 84.852 km with
  an isothermal extension above, 50 levels to 120 km. Density from the layer
  formulas, thickness the mass of the log-density spline above each level,
  refractive index from Gladstone–Dale with 0.23 cm³/g — the same interpolation
  the propagation stage applies, so the profile is used identically here and in
  `obdeect propagation run --profile atmosphere.dat`.
