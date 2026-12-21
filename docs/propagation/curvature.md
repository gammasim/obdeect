# Earth curvature

At large zenith angles the plane-parallel atmosphere overestimates the path through the air. The
spherical atmosphere replaces the airmass 1/|c_z| by the slant optical depth and, in mode
`spherical`, also bends the rays in spherical shells.

| Zenith angle | Error of the plane-parallel airmass, ≈ (H/R) tan²θ |
|---|---|
| 45° | 0.1 % |
| 60° | 0.4 % |
| 75° | 2 % |
| 85° | > 10 % (diverges at the horizon) |

H ≈ 8 km is the scale height, R the Earth radius.

## Modes

| `--curvature` | Input (`curvature_applied`) | Applied by this stage |
|---|---|---|
| `none` (default) | 0 | Plane-parallel airmass, straight-line geometry, plane-parallel refraction |
| `corsika` | 1: CORSIKA CURVED photons in frame G | Slant optical depth only; CORSIKA has applied geometry, refraction and timing |
| `spherical` | 0: photons in the sky frame | Emission altitude, telescope altitude and local vertical on the sphere, slant optical depth, spherical refraction and air delay |

The CORSIKA importer sets `curvature_applied` from the CURVED flag of the event header, so
curvature is neither applied twice nor forgotten. The Earth radius is 6371.315 km (`--earth-radius-m`),
as in CORSIKA; the local radius of curvature at the observatory sites differs by less than 0.5 %,
which changes the correction by less than 10⁻³ relative.

## Slant optical depth

A straight line with zenith angle θ_t at a telescope at altitude h_t keeps the invariant

$$
p = (R + h_t)\sin\theta_t, \qquad
\cos\theta(h) = \sqrt{1 - \frac{p^2}{(R + h)^2}} ,
$$

and the slant optical depth up to the emission altitude z_em is

$$
\tau_\mathrm{slant} = \int_{h_t}^{z_\mathrm{em}} \frac{1}{\cos\theta(h)}\,
\frac{d\tau}{dh}\, dh , \qquad
T = \exp\!\left[-\left(\tau_\mathrm{slant} + \tau_\mathrm{focus}\right)\right].
$$

For upward photons the integral runs from the emission up to the telescope. The integral is
computed per photon on the table segments (Gauss–Legendre, with a substitution that removes the
singularity of grazing rays). For R → ∞ it reduces to the plane-parallel
[transmission](extinction.md#transmission).

In mode `spherical` the emission altitude follows from the sphere,
z_em = |**x** − **C**| − R, with the Earth centre **C** = (0, 0, −(R + h_obs)) on the vertical
through the origin of the sky frame. Producers of photons in the sky frame use this frame: x = y = 0
is the array reference, z the height above the plane tangent to the Earth there.

## Refraction in a spherical atmosphere

The ray follows Bouguer's law,

$$
n(r)\, r \sin\theta = K, \qquad r = R + h ,
$$

with θ measured from the local radial direction. Relative to the straight vacuum line with impact
parameter b about the Earth centre (K = n_e b), between the telescope level r_t and the emission
level r_e:

$$
\begin{aligned}
\text{shift} &= r_t \int_{r_t}^{r_e} \frac{\tan\theta_\mathrm{ref} - \tan\theta_\mathrm{vac}}{r}\, dr, \\
\Delta t_\mathrm{bent} &= \frac{1}{c} \int_{r_t}^{r_e}
  \left(\frac{n}{\cos\theta_\mathrm{ref}} - \frac{1}{\cos\theta_\mathrm{vac}}\right) dr .
\end{aligned}
$$

The shift is the horizontal displacement of the arrival point towards the point below the
emission. The arrival direction follows from sin θ' / sin θ_s = n_e / n_t, with θ_s the zenith
angle of the vacuum line at the telescope level. The integrals are
tabulated in zenith angle and emission height per 10 m level of telescope altitude and
interpolated. At 80° and emission at 20 km the shift is 7 % smaller than in the plane-parallel
atmosphere (−234 m against −252 m).

## Accuracy

| Quantity | Accuracy |
|---|---|
| Slant depth, R → ∞ | Plane-parallel result to 10⁻⁶ relative |
| Refraction tables against direct quadrature | 10⁻⁶ relative; at most 0.01 m and 0.01 ns plus 10⁻³ relative |
| Refraction, R → ∞ | Plane-parallel bending to 1 mm and 10⁻³ ns |

## Limitations

- The arrival point lies on the sphere at telescope altitude, not on the tangent plane of frame G:
  0.05 m and 0.15 ns at 80°, about 2 m and 7 ns at 85° (emission at 20 km); negligible below 75°.
- The Earth is a sphere, not an ellipsoid. The local vertical of telescopes away from the array
  reference is tilted by up to (lateral distance)/R; the tilt is neglected.
- A downward photon emitted below the telescope cannot arrive (`moving_away`), in all geometries.
- The in-telescope path and the path of upward photons below the telescope plane are
  plane-parallel.
- Single scattering is plane-parallel and not available in the curved modes.
- sim_telarray uses a plane-parallel airmass ([atmospheric transmission in sim_telarray](../simtools/sim-telarray.md#atmospheric-transmission-with-bypassed-optics)).
