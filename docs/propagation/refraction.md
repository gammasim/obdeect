# Refraction and timing

Transport of a photon from its emission point to the telescope: geometry, ray bending and the
delay in air. The atmospheric profile gives the refractive index n(h) = 1 + ν(h).

## Transport to the telescope

Each telescope has a sphere of radius `telescope_r_m` around its centre; frame G is the
horizontal plane through that centre. A photon emitted at height z above the observation level,
with direction cosines (c_x, c_y, c_z), travels along a straight line in vacuum a distance

$$
s = \frac{|z - z_t|}{|c_z|}
$$

to the plane at telescope height z_t, and arrives at t + s/c. Without an atmospheric profile this
is the result.

- Downward photons emitted above the plane and upward photons emitted between the ground and the
  plane reach it; others are lost ([accounting](output.md#photon-accounting)).
- Photons emitted below the observation level and horizontal photons never arrive.

## Air delay

Along a straight path the extra travel time in air is

$$
\Delta t = \frac{1}{c} \int_{h_t}^{h_e} \frac{\nu(h)}{\cos\theta}\, dh ,
$$

about 4.0 ns for a vertical photon from 10 km and 5.8 ns from 20 km (observation level 2180 m).
Photons already refracted upstream (`refraction_applied = 1`, CORSIKA with refraction) get this
delay only.

## Ray bending

In a plane-parallel atmosphere the ray follows Snell's law,

$$
n(h)\,\sin\theta(h) = n(h_e)\,\sin\theta_e ,
$$

and bends towards the vertical. With respect to the straight line along the emission direction,
the arrival point moves by

$$
\Delta x = \int_{h_t}^{h_e} \bigl(\tan\theta(h) - \tan\theta_e\bigr)\, dh ,
$$

towards the point below the emission, the direction is scaled by n(h_e)/n(h_t), and the travel
time is

$$
T = \frac{1}{c} \int_{h_t}^{h_e} \frac{n(h)}{\cos\theta(h)}\, dh .
$$

| Emission height | Zenith angle | Δx | T minus vacuum straight path |
|---|---|---|---|
| 10 km | 20° | −0.18 m | +4.07 ns |
| 10 km | 60° | −3.04 m | −0.73 ns |
| 20 km | 60° | −9.32 m | −15.40 ns |
| 40 km | 60° | −12.59 m | −24.02 ns |

ECMWF profile, observation level 2180 m. At large zenith angles the delay is negative: the bent
ray is shorter than the straight line, which outweighs the lower speed in air.

- **Evaluation.** The integrals are expanded in powers of ν (six terms) with moments of the
  profile tabulated once per observation level; error below 10⁻⁶ m up to 82°. Near the horizon
  (beyond about 83–86°), where the series diverges, they are integrated numerically, so no photon
  is lost.
- **Upward photons** bend away from the vertical; a nearly horizontal one can be turned back
  before reaching the plane (`turns_over`).
- **Spherical atmosphere.** In mode `spherical` the ray is bent in spherical shells
  ([Earth curvature](curvature.md#refraction-in-a-spherical-atmosphere)); the plane-parallel
  result is its limit for an infinite Earth radius.

## Dispersion

The refractivity of the profile holds at one reference wavelength λ_ref
(`--dispersion-reference-nm`). Air refracts blue light more; with the Ciddor (1996) dry-air
formula the refractivity and the group refractivity at wavelength λ are

$$
n(\lambda) - 1 = k\,\nu, \qquad n_g(\lambda) - 1 = k_g\,\nu, \qquad
n_g = n - \lambda\,\frac{dn}{d\lambda} .
$$

| λ (λ_ref = 500 nm) | 300 nm | 400 nm | 700 nm |
|---|---|---|---|
| Phase factor k | 1.0451 | 1.0136 | 0.9886 |
| Group factor k_g | 1.1973 | 1.0907 | 1.0119 |

The ray geometry uses the phase index kν, the travel time the group index k_gν. In the
plane-parallel atmosphere the group term is added along the straight path (error of second order
in the bending, at most 0.006 ns at 300 nm). In the spherical atmosphere the integrals scale
linearly in k below 75° and are tabulated in k above 80°. Valid for 200 to 2000 nm.

## Rays to the telescope sphere

In the [sphere representation](output.md#sphere-representation) the photon is followed to its
entry point on the telescope sphere. For |c_z| ≥ 0.1 at the telescope plane the bent ray is taken
from the plane crossing and integrated to the sphere; for near-horizontal rays and rays that miss
the plane, the ray equation

$$
\frac{d\mathbf{x}}{ds} = \mathbf{d}, \qquad
\frac{d\mathbf{d}}{ds} = \frac{\nabla n - (\nabla n \cdot \mathbf{d})\,\mathbf{d}}{n}, \qquad
\frac{dt}{ds} = \frac{n_g}{c}
$$

is integrated from the emission (fourth-order Runge–Kutta, steps of at most 50 m), in a flat or
spherical atmosphere.

## Inverse transport

`obdeect propagation to-sky` moves photons of frame G back to their emission point, along the
straight line of the arrival direction:

$$
x_\mathrm{sky} = X_t + x - s\,c_x, \qquad y_\mathrm{sky} = Y_t + y - s\,c_y, \qquad
t_\mathrm{sky} = t - \frac{s}{c} - \Delta t ,
$$

with the telescope position (X_t, Y_t), s from the emission altitude `zem` and the straight-path
air delay Δt. It is exact for photons that were not bent by this stage.

## Accuracy

| Quantity | Accuracy |
|---|---|
| Plane-parallel bending, series, up to 82° | 10⁻⁶ m, 10⁻⁶ ns against numerical integration |
| Plane-parallel bending, numerical integration, 87–89° | 4 × 10⁻⁶ m, 1.4 × 10⁻⁵ ns (step halving) |
| Dispersion, plane-parallel, 300 nm | 0.006 ns |
| Dispersion, spherical, 0–85° | 7 × 10⁻⁴ relative |
| Ray integration to the sphere | 5 × 10⁻⁵ m, 2 × 10⁻⁵ ns |
| Time column (float32) | 0.002 ns at 3 × 10⁴ ns, 0.016 ns at 4 × 10⁵ ns |

## Limitations

- Upward photons below the telescope plane are bent plane-parallel also in mode `spherical`
  (error about L/R of the displacement over a path L).
- In sphere runs, the extinction of a refracted photon is computed along the straight chord.
- Inverse transport neglects the bending of the path (errors of metres at large zenith angles).
