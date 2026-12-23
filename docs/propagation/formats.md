# Input formats

Plain-text tables; lines starting with `#` are comments unless stated otherwise.

## Transmission table

Vertical optical depth τ(λ, h) between the observation level H2 and the heights H1, in km a.s.l.:

```text
# H2= 2.000, H1=    2.050     2.100     2.200  ...  80.000   100.000
        200       1.485637  2.114315  3.092904  ...
        201       0.415112  0.731609  1.324056  ...
```

- The header line gives H2 and the H1 heights (rising above H2; at most 100 heights including H2).
- One row per integer wavelength (nm, consecutive, below 1000 nm), then one optical depth per H1
  height. Large values (99999) mark an opaque atmosphere. The optical depth of a row must not
  decrease with height.
- H2 must match `--site-altitude` within 25 m.
- τ is linear in log₁₀ h between the heights and linear in λ between the rows
  ([extinction](extinction.md)). A row w covers the wavelengths from w to below w + 1 nm; past
  the last row, its values apply. The rows must cover the wavelength range of the run in this
  sense (a table ending at 999 nm covers a range up to 1000 nm); a wavelength outside them is an
  error.

### Legacy tables

`obdeect propagation convert-table --format FORMAT IN -o OUT --site-altitude M` converts tables of
the cumulative vertical optical depth c(λ, h) into the transmission-table format,
τ(λ, h) = c(λ, h) − c(λ, h_obs), for every integer wavelength of the source (up to 999 nm).

| `--format` | Layout | Wavelengths |
|---|---|---|
| `corsika-atmabs` | Blocks: a wavelength line, then 51 values for 0 to 50 km | In the file, 5 nm steps |
| `kascade` | One row per altitude (0 km, 1 km steps), one column per wavelength | From 180 nm, 5 nm steps |
| `modtran4` | As `kascade` | From 200 nm |
| `modtran5` | As `kascade` | From 205 nm |

The heights of the output are those of the source above the observation level, refined to one eighth
of the source spacing in the lowest 6 km and points 10 m to 500 m above the observation level; between them
the log₁₀ h interpolation reproduces the source to better than 1 % of τ. `--min-wavelength`
overrides the first wavelength.

## Atmospheric profile

The atmprof format of CORSIKA; the first four columns are used:

```text
# Alt [km]   rho [g/cm^3]   thick [g/cm^2]   n-1
    0.000    1.21171e-03     1.04473e+03    2.80503e-04
    1.000    1.10668e-03     9.28757e+02    2.55945e-04
```

- 5 to 120 levels, altitude ascending; density and n − 1 positive; density and vertical column
  depth (thickness) decreasing with height; the thickness consistent with the integrated density
  within 5 %.
- n − 1 is taken at the reference wavelength of `--dispersion-reference-nm`, if given.
- Density and n − 1 are interpolated by a cubic spline in their logarithm and are exponential
  within cells of at most 3 m; integrals of n − 1 over height are exact for the interpolated
  profile. Below the table the lowest level applies; above it the atmosphere is vacuum.

## Scattering table

One row per wavelength and altitude:

```text
# wavelength_nm altitude_km tau_mol tau_aer ssa g
340 0.1 6.74679963e-01 1.74821941e-01 0.9 0.65
340 0.5 6.41775433e-01 1.33901079e-01 0.9 0.65
```

| Column | Content |
|---|---|
| `wavelength_nm` | Integer nm, consecutive |
| `altitude_km` | km a.s.l., ascending; the same altitudes for every wavelength |
| `tau_mol` | Molecular (Rayleigh) vertical optical depth from the altitude to the top |
| `tau_aer` | Aerosol (Mie) vertical optical depth from the altitude to the top |
| `ssa` | Aerosol single-scattering albedo ω, 0 to 1 |
| `g` | Aerosol asymmetry parameter, −1 < g < 1 (Henyey–Greenstein phase function) |

Rows are grouped by wavelength. Optical depths do not increase with altitude; the top altitude
must be high enough that the optical depth above it is negligible. Quantities are linear in
log₁₀ h and in λ between rows.

Optional keyword lines:

| Line | Content |
|---|---|
| `angles_deg θ_1 … θ_K` | Scattering angles of a tabulated aerosol phase function: 2 to 721 values, 0 to 180 |
| `phase λ h p_1 … p_K` | Aerosol phase function in sr⁻¹ for every (wavelength, altitude) row; normalised to 1 over 4π within 5 %, then rescaled; replaces Henyey–Greenstein |
| `depolarization ρ` | Rayleigh depolarisation factor, 0 ≤ ρ < 0.5 (default 0) |

## Efficiency bounds

`--envelope NAME=FILE`: two columns, wavelength (nm) and efficiency bound E (0 to 1), linear
between the nodes. The table must cover the wavelength range of the photons.
