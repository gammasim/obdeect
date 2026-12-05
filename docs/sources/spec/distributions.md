# Distributions

Header `obdeect/sources/density.hpp`, namespace `obdeect::sources`. `Uniforms = std::array<double,4>`; `sample(u)`
of 1-D shapes uses `u[0]` (complex pulse `u[0..2]`).

## LinearDensity

Unnormalised density, piecewise linear between nodes `(x_i, y_i)`, zero outside
`[x_0, x_n]`. Constructor error (`invalid_argument`): fewer than 2 nodes, size mismatch, a
non-finite value, `y < 0`, non-increasing `x`, or integral `<= 0`. Default-constructed =
empty = point mass at 0 (`sample` returns 0, `cdf` 0, `integral` 0).

- `cdf(x)`: integral from `x_0` to `x` (trapezoid per segment; within a segment
  `C_i + y_i s + k s^2/2`, `s = x - x_i`, `k` the slope); 0 below, total above.
- `sample(p)` for `p in (0,1)`: the `x` with `cdf(x) = p * integral` (solve the segment
  quadratic stably for any slope, clamp to the segment).
- `at(x)`, `maximum()`, `integral()`, `lower()`, `upper()`.
- Example: nodes `{0,1,3}`, values `{0,2,2}`: integral 5, `sample(0.1) = sqrt(0.5)`,
  `sample(0.6) = 2`, `sample(1.0) = 3`, `cdf(2) = 3`.

## Normal quantile

`normal_quantile(p)`: inverse standard-normal CDF to relative error ~1e-15 (reference:
`0.975 -> 1.959963984540054`, `1e-6 -> -4.753424308822899`, `0.5 -> 0`). Used by Gaussian
shapes: `x = mean + sigma * normal_quantile(u)`.

## 1-D shapes (pulses in ns, spectra in nm)

| Shape | Parameters | Sample from `u` | Mean / variance |
| --- | --- | --- | --- |
| Fixed | value | `value` | value / 0 |
| UniformRange | low, high | `low + (high-low) u0` | (low+high)/2 / (high-low)^2/12 |
| GaussianShape | mean, sigma | `mean + sigma * normal_quantile(u0)` | mean / sigma^2 |
| Exponential | mean, tau | `mean + tau * (-ln(1-u0) - 1)` (leading edge at mean - tau) | mean / tau^2 |
| ComplexPulse | flat, rms, decay, delay | `delay + flat (u0-0.5) + rms * normal_quantile(u1) + decay (-ln(1-u2) - 1)` | delay / flat^2/12 + rms^2 + decay^2 |
| InverseSquare | low, high | `1 / (1/low - u0 (1/low - 1/high))` (density ~ 1/lambda^2) | `ln(high/low)/(1/low-1/high)` / `(high-low)/(1/low-1/high) - mean^2` |
| Tabulated | LinearDensity | `density.sample(u0)` | from table |

`Spectrum = Fixed | UniformRange | InverseSquare | Tabulated`;
`Pulse = Fixed | UniformRange | GaussianShape | Exponential | ComplexPulse | Tabulated`. All
members `sample`, `mean`, `variance` (not Tabulated) are public. Moments agree with the sampled
values within four sigma.

## Angular profiles

The one-dimensional profiles below are axisymmetric about the source axis. The two-dimensional
table ([below](#two-dimensional-table)) is a separate geometry (`PointTable2D`), not an `Angular`.

Argument `u = 1 - cos(theta)`. Each profile has `intensity(u)` (relative per solid angle),
`maximum()`, `integral()` (over `u`), `cdf(u)` (emitted fraction below `u`), `quantile(p)`.

| Profile | intensity | integral | cdf | quantile |
| --- | --- | --- | --- | --- |
| Isotropic | 1 on [0,2] | 2 | clamp(u/2,0,1) | 2p |
| FixedAngle(u0) | none (0) | 0 | 1 if u >= u0 else 0 | u0 |
| FilledCone(u0) | 1 on [0,u0] | u0 | clamp(u/u0,0,1) | p u0 |
| Lambertian | 1-u on [0,1] | 1/2 | 2v - v^2, v = clamp(u,0,1) | 1 - sqrt(1-p) |
| TabulatedAngular(LinearDensity over u) | table | table | cdf/integral | density.sample(p) |

`Angular` is the variant of these five. Helpers `intensity_maximum`, `angle_quantile`,
`integral(Angular)`.

- `gaussian_angular_table(sigma_rad)`: intensity `exp(-theta^2/(2 sigma^2))`, nodes at
  `theta = 0, 0.05 sigma, 0.10 sigma, ...` below `theta_max = min(5 sigma, pi)`
  (nodes computed by repeated addition of `0.05 sigma` starting at 0, while `theta < theta_max`)
  plus a last node at `theta_max`; `u = 1 - cos(theta)`. Error if `sigma < 1e-12` rad or
  non-finite (message mentions 1e-12 rad). `sigma` is the 2-D r.m.s. in angle: the fitted
  `sqrt(mean(theta^2)/2)` equals sigma (sigma 5 deg within 2%). Intensity at `u(sigma)` is
  `exp(-1/2)` to 1e-3 and at `u = 0` is 1.
- `rayleigh_angular_table()`: intensity `0.5 (1 + cos^2 theta)`, nodes every 1 deg from 0 to
  180 deg (181 nodes), `u = 1 - cos(theta)`.

## Two-dimensional table

`AngularTable2D` (header `obdeect/sources/density.hpp`) with `PointTable2D` (point emissions only,
no target). It gives the intensity per solid angle at the offsets `(theta_x, theta_y)` of the emitted
direction from the source axis, in radians inside the core (degrees in the [run file](run-file.md)).

Frame. Let `a` be the unit axis and `(e_x, e_y)` the basis of `table_basis(a)`: `h = y`, or `h = x` when
`|a_y| >= 0.9`; `e_x = normalise(h x a)`; `e_y = a x e_x`. This is right-handed (`e_x x e_y = a`); for the
z axis `e_x = x` and `e_y = y`. The emitted direction is

    d = normalise(a + tan(theta_x) e_x + tan(theta_y) e_y),

so `theta_x = theta_y = 0` gives the axis, and `(d . e_x) / (d . a) = tan(theta_x)`.

Density. Intensity `I(theta_x, theta_y)` is bilinear between the nodes, zero outside the grid. The
emitted density per unit `(theta_x, theta_y)` is `I K`, with the solid-angle factor
`K = (1 + X^2)(1 + Y^2) / (1 + X^2 + Y^2)^(3/2)`, `X = tan(theta_x)`, `Y = tan(theta_y)`; this is the
gnomonic Jacobian, so `K -> 1` for small angles. Its integral over the tangent-plane square
`|X|, |Y| <= T` is `4 atan(T^2 / sqrt(1 + 2 T^2))` (checked in the native tests).

Sampling (draws of the direction stream, attempt `k` uses `philox_draw_attempt(..., attempt k)`, attempt 0
is the direction draw `u`). Each cell `(i, j)` has an envelope `M_c = max corner intensity x ((1 + a)(1 + b))^(1/4)`
with `a, b = tan^2` of the largest `|theta|` in the cell (`K <= ((1 + a)(1 + b))^(1/4)`, since
`1 + a + b >= sqrt((1 + a)(1 + b))`). An attempt chooses a cell with probability proportional to its
envelope mass `A_c M_c` (`A_c` the area in `(theta_x, theta_y)`) using `u[0]`, a point uniform in the cell
from `u[1]` and `u[2]`, and accepts it when `u[3] M_c < I K` at that point. Rejection restarts from the cell
choice. The accepted offsets have density `I K` exactly; the envelope only affects the acceptance rate. At most
`2^20` attempts (a bug guard). No per-photon allocation: the cell masses are a cumulative array built once.

Grid rules (`std::invalid_argument`, messages name the key):

- `theta_x` and `theta_y`: at least two nodes each, finite, strictly increasing, and `|theta| < 80 deg`
  at every node. The grid is for angles well below 90 deg; a larger grid is rejected.
- `value`: one row per `theta_y` node, each with one entry per `theta_x` node; finite and `>= 0`.
- The table must be positive somewhere (not all zero).
- The table is relative: it is scaled to a peak of one, so every positive scale gives the same
  samples (no overflow or underflow of the sampling envelope).

Run-file keys: [run file, angular kinds](run-file.md#angular-kinds) (`table_2d`).
