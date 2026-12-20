# Atmospheric extinction

Loss of photons by molecular and aerosol absorption and scattering out of the beam, from the
tabulated vertical optical depth τ(λ, h). Light scattered *into* the beam is the subject of
[single scattering](scattering.md).

## Optical depth

The [transmission table](formats.md#transmission-table) gives τ_i(λ) at heights h_i above the
observation level H2, where τ = 0. Between the heights τ is linear in log₁₀ h:

$$
\tau(\lambda, h) = \tau_i + \frac{\log_{10} h - \log_{10} h_i}{\log_{10} h_{i+1} - \log_{10} h_i}\,
(\tau_{i+1} - \tau_i),
$$

zero below H2 and constant above the highest height. Between the integer-nm rows n and n + 1,
τ is linear in λ, τ = (1 − f) τ_n + f τ_{n+1} with f = λ − n; `--wavelength-interpolation floor`
uses row n only. A wavelength below the first or above the last row is an error: there is no
clamping and no extrapolation. A run rejects a wavelength range (below 1000 nm) that the rows do
not cover before any photon is processed.

## Transmission

A photon emitted at altitude z with wavelength λ, arriving at a telescope at altitude h_T, has the
transmission

$$
T_\mathrm{atm} = \exp\!\left[-\left(|\tau(\lambda, z) - \tau(\lambda, h_T)|\, X
  + \tau_\mathrm{focus}\right)\right],
\qquad X = \frac{1}{|c_z|}
$$

in a plane-parallel atmosphere. The same holds for upward photons emitted below the telescope. A downward photon emitted below
the telescope moves away from it and cannot arrive: it is dropped (`moving_away`).
In a spherical atmosphere X is replaced by the slant optical depth
([Earth curvature](curvature.md#slant-optical-depth)).

T_atm = 0 for photons emitted below the observation level, for λ ≥ 1000 nm and for optical depths
above 100.

### In-telescope path

The light also passes the air between the telescope sphere and the focus, a path l from the
[optical model](../ray-tracing/optical-models.md): the focal length for a single-mirror telescope,
primary to secondary to focus for a dual-mirror telescope. Its vertical optical depth is

$$
\tau_\mathrm{focus} = \tau(\lambda, h_T + l) - \tau(\lambda, h_T),
$$

a vertical-path approximation (l is a few to tens of metres).

## Near-horizontal paths

For a path with cosine |u| < 0.1 to the local vertical the airmass form is ill-conditioned. The
optical depth is then integrated along the straight chord of length L,

$$
\tau_\mathrm{chord} = \int_0^L k\bigl(h(s)\bigr)\, ds, \qquad k = \left|\frac{d\tau}{dh}\right| ,
$$

with the extinction coefficient k of the interpolated table; in a flat atmosphere this equals the
airmass form exactly. At |u| = 0.1 both agree to 10⁻⁹ in optical depth.

## Sphere rows

In the [sphere representation](output.md#sphere-representation) each row is attenuated along its
own chord, from the emission point to its entry point Q on the telescope sphere, with the altitude
of Q in place of the telescope altitude. Rows emitted inside the sphere get exp(−τ_focus) only.
For a photon entering at the height of the telescope centre the result equals the plane result
to 10⁻⁶.

## Wavelength assignment

Photons without a wavelength get one from the Cherenkov spectrum dN/dλ ∝ λ⁻² on
[λ_lo, λ_hi] (`--wavelength-range`):

$$
\lambda = \left[\frac{1}{\lambda_\mathrm{lo}} - u\left(\frac{1}{\lambda_\mathrm{lo}}
  - \frac{1}{\lambda_\mathrm{hi}}\right)\right]^{-1}, \qquad u \sim U(0, 1).
$$

## Thinning

With the efficiency bounds E(λ) of later stages (mirrors, QE, …) the acceptance is
p = T_atm(λ) ΠE(λ). A bunch of size w gives

$$
n = \mathrm{Binomial}(\lfloor w \rfloor, p) + \mathrm{Bernoulli}\bigl((w - \lfloor w \rfloor)\, p\bigr)
$$

photons of weight 1 (thinned output), or keeps weight w p (weighted output). Thinning early
reduces the number of photons to ray-trace; later stages accept each photon with ε/E, so the
product of all efficiencies is unchanged.

## Approximations

| Approximation | Effect |
|---|---|
| Plane-parallel airmass 1/\|c_z\| (mode `none`) | Overestimates the slant depth by about (H/R) tan²θ: 0.4 % at 60°, 2 % at 75°, > 10 % at 85° |
| In-telescope path | Vertical, plane-parallel path of length l |
| Sphere rows of refracted photons | Optical depth along the straight chord from emission to the sphere |
