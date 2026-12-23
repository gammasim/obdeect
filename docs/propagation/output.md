# Output

`obdeect propagation run` writes a photon stream in frame G: per telescope, the photons at the
plane through the centre of its telescope sphere, input of the
[ray tracing](../ray-tracing/index.md).

## Photon stream

| Column | Content |
|---|---|
| `x`, `y` | Arrival position relative to the telescope centre, m |
| `cx`, `cy`, `cz` | Arrival direction (`cz` only if the input has it) |
| `t` | Arrival time, ns (emission time + travel time + air delay) |
| `zem` | Emission altitude, m a.s.l. |
| `w` | Photons in the bunch: 1 (thinned) or w × p (weighted) |
| `wavelength` | nm |
| `p` | Acceptance, with `--store-p` |

- Run record: `refraction_applied = 1` if a profile was used, `curvature_applied = 1` in mode
  `spherical`. Telescope records: frame G.
- `telescope_end`: `photons` is the sum of the weights of the telescope's output; a
  `photons_fiducial` of the input is kept.
- Scattered photons of a telescope follow its primary photons in the same block.
- With `--telescopes`, the blocks of the other telescopes are removed.

## Sphere representation

With `--ground-representation sphere`, a photon row is the point where the photon enters the
telescope sphere (radius `telescope_r_m`), in three dimensions, with the direction and time there
and the path length `path` from the emission. A photon emitted inside the sphere (for example by a
muon) is kept at its emission point with path 0. Extinction is computed along each photon's own
chord ([extinction](extinction.md#sphere-rows)).

## Efficiency status

One `efficiency_status` record follows the run record. Example:

```text
factors                 atmosphere,wavelength,scattering,qe
atmosphere.state        applied
atmosphere.source       atm_trans_2000.dat
atmosphere.pathlen_m    [16, 16]
wavelength.state        applied
wavelength.range_nm     [250, 700]
scattering.state        applied
scattering.source       scattering.dat
qe.state                envelope
qe.source               qe.dat
qe.wavelength_nm        [200, 800]
qe.value                [0.9, 0.5]
```

| Factor | Keys |
|---|---|
| `atmosphere` | Transmission table; in-telescope path per telescope; wavelength interpolation; profile and dispersion reference wavelength, if used; `geometry` and `earth_radius_m` in the curved modes; `pending` with `--no-extinction` |
| `wavelength` | Range of the assigned wavelengths |
| `scattering` | Scattering table, points per photon, scattered telescope blocks |
| Efficiency bounds | State `envelope` with the table: later stages apply ε/E |

The input must not have the atmosphere, scattering or an efficiency bound applied already.

## Photon accounting

Each input photon has exactly one fate; the run summary gives the counts.

| Summary key | Photons |
|---|---|
| `photons_in` | Input |
| `photons_out`, `weight_out` | Output rows and their summed weight |
| `thinned_out` | Removed by the acceptance draw (atmosphere and efficiency bounds) |
| `dropped`, `dropped_by_reason` | Not reaching the telescope (below) |
| `scattered_dropped`, `scattered_thinned_out` | The same for the scattered photons |

For thinned output with unit input weights, `photons_in = photons_out + dropped + thinned_out`
exactly. For fractional weights, `thinned_out` is a draw with mean w (1 − p).

| Reason | Photons not reaching the telescope |
| --- | --- |
| `moving_away` | Downward photons emitted below the telescope plane, upward photons emitted above it |
| `horizontal` | Horizontal photons |
| `below_ground` | Emitted below the observation level |
| `turns_over` | Upward photons turned back by refraction |
| `misses_level` | Spherical mode: the line does not reach the telescope level |
| `misses_sphere` | Sphere representation: the path does not enter the telescope sphere |
| `not_bendable` | Refraction failed (not expected for valid input) |
