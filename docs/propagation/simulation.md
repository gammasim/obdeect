# Running simulations

## Inputs

| Input | Requirement |
|---|---|
| Photons | Photon stream in the sky frame, or in frame G from CORSIKA ([frames](../stream/frames.md)) |
| Transmission table | Vertical optical depth versus height and wavelength ([format](formats.md#transmission-table)); its observation level must match `--site-altitude` within 25 m |
| Observation level | `--site-altitude M`, m a.s.l. |
| In-telescope path | `--pathlen M`, path from the telescope sphere to the focus ([extinction](extinction.md#in-telescope-path)) |
| Seed | `--seed N` |
| Atmospheric profile | Optional (`--profile`): refraction and air delay ([format](formats.md#atmospheric-profile)) |

## Air-shower and light-source photons

```sh
obdeect propagation run --transmission atm_trans_2000.dat --profile atmprof.dat \
    --site-altitude 2000 --pathlen "$(obdeect propagation pathlen optical_model.json)" \
    --envelope mirror=mirror.dat --envelope qe=qe.dat --seed 1 -i sky.pst -o ground.pst
```

- Photons are transported to the plane through the centre of each telescope sphere (frame G),
  with refraction and air delay if a profile is given.
- Photons without a wavelength get one from a 1/λ² spectrum on `--wavelength-range LO HI` (nm).
- `obdeect propagation pathlen` gives the in-telescope path from the
  [optical model](../ray-tracing/optical-models.md): the focal length (single mirror) or the
  primary–secondary–focus path (dual mirror). `--telescope-pathlen ID=M` sets it per telescope.

## Efficiency bounds and output mode

Each `--envelope NAME=FILE` is the efficiency bound E(λ) of a later factor (mirror reflectivity,
QE, …), an upper bound of its efficiency over all photons. The acceptance is p = T_atm × ΠE.

| `--mode` | Output | Use |
|---|---|---|
| `thinned` (default) | One photon of weight 1 per surviving photon (binomial draw with probability p); input bunches of at most 2048 photons | Air showers: later stages apply only ε/E |
| `weighted` | Every photon kept, weight w × p | Intense sources (laser pulses with up to 10¹⁷ photons) |

`--store-p` writes the acceptance p as an extra column.

## Refraction and dispersion

- `--profile atmprof.dat`: refraction and air delay from the atmospheric profile. Photons already
  refracted upstream (run key `refraction_applied = 1`) are not bent again; they get the air
  delay of the straight path.
- `--dispersion-reference-nm NM`: the refractivity of the profile is taken at NM, and each photon is
  refracted and delayed at its own wavelength ([dispersion](refraction.md#dispersion)).

## Earth curvature

| `--curvature` | Input | Use |
|---|---|---|
| `none` (default) | Flat-atmosphere photons | Zenith angles up to about 60° (airmass error below 0.5 %) |
| `corsika` | CORSIKA CURVED photons in frame G | Showers simulated with CURVED: only the extinction is made spherical |
| `spherical` | Flat-atmosphere photons in the sky frame | Large zenith angles: spherical extinction, emission altitude and refraction |

`--earth-radius-m` sets the radius (default 6371.315 km, as in CORSIKA). Details:
[Earth curvature](curvature.md).

## Single scattering

```sh
obdeect propagation run ... --scattering scattering.dat --scattering-points 8 \
    --scattering-primaries 1 -i laser.pst -o ground.pst
```

Light scattered once (Rayleigh and Mie) towards each telescope, for light sources such as lasers
and lidars ([scattering](scattering.md)). Requirements:

- photons in the sky frame, a run key `telescope_r_m` and no curvature mode;
- one core position per event (CORSIKA without array reuse, `CSCAT 1`);
- if all telescope blocks hold the same photons (`telescope_photons_identical`), exactly one block
  selected with `--scattering-primaries`, so the pulse is not counted several times.

## CORSIKA photons in the sky frame

CORSIKA photons arrive in frame G. Scattering needs them in the sky frame:

```sh
obdeect stream from-corsika run.iact \
  | obdeect propagation to-sky --profile atmprof.dat \
  | obdeect propagation run --scattering scattering.dat ...
```

`to-sky` projects each photon back along its arrival direction to its emission altitude and
subtracts the travel time and air delay. With a profile it requires photons refracted upstream
(`refraction_applied = 1`), for which it is exact; CORSIKA CURVED photons are rejected.

## Geometry only

`--no-extinction` transports photons to the telescope and assigns wavelengths, but applies no
extinction, efficiency bound or thinning. The atmosphere stays `pending` in the efficiency status
for a later program. It is the inverse of `to-sky`.

## Other options

| Option | Effect |
|---|---|
| `--telescopes ID,...` | Keep only these telescopes |
| `--ground-representation sphere` | Photons at the entry point on the telescope sphere instead of the telescope plane ([output](output.md#sphere-representation)) |
| `--wavelength-interpolation floor` | Transmission table read at the integer wavelength (sim_telarray convention); default linear |
| `--threads N` | Parallel extinction of photon chunks |

The run summary (photons in and out, dropped, thinned out) is written to stderr
([accounting](output.md#photon-accounting)).

## Legacy extinction tables

```sh
obdeect propagation convert-table --format kascade us76.ext --site-altitude 1800 -o atm_trans_1800.dat
```

converts CORSIKA `atmabs`, KASCADE and MODTRAN 4 and 5 tables to the transmission-table format
([formats](formats.md#legacy-tables)).

## Python

```python
import obdeect.propagation

summary = obdeect.propagation.propagate(
    "sky.pst",
    "ground.pst",
    transmission="atm_trans_2000.dat",
    site_altitude_m=2000.0,
    pathlen_m=16.0,
    profile="atmprof.dat",
    envelope={"qe": "qe.dat"},
    seed=1,
)
```

The keyword arguments follow the command-line options (`curvature`, `scattering`, `telescopes`,
`mode`, …); `obdeect.propagation.to_sky` converts frame G to the sky frame.

## Reproducibility

Seed, event, telescope and photon index fix all random draws. The output does not depend on
`--threads`, chunk size or photon order.
