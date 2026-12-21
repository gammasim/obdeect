# Single scattering

Light of a primary beam (laser, lidar, light source) scattered once by molecules (Rayleigh) and
aerosols (Mie) into the telescopes. Each primary photon is scattered at N_s points along its
path; each point sends one photon to each telescope sphere. The primary photon itself is not
changed; its own extinction is applied afterwards.

## Phase functions

Molecular scattering (Rayleigh, with depolarisation factor ρ) and aerosol scattering
(Henyey–Greenstein with asymmetry parameter g, or a tabulated phase function), normalised over
4π:

$$
p_R(\theta) = \frac{3}{8\pi(2 + \gamma)}\left[(1 + \gamma) + (1 - \gamma)\cos^2\theta\right],
\quad \gamma = \frac{\rho}{2 - \rho}, \qquad
p_{HG}(\theta) = \frac{1 - g^2}{4\pi\,(1 + g^2 - 2g\cos\theta)^{3/2}} .
$$

θ is the angle between the primary direction and the direction to the telescope. In a layer
with molecular and aerosol optical depths τ'_mol, τ'_aer and aerosol single-scattering albedo ω,

$$
p_\mathrm{mix} = \frac{\tau'_\mathrm{mol}\, p_R + \omega\, \tau'_\mathrm{aer}\, p_\mathrm{aer}}
  {\tau'_\mathrm{mol} + \omega\, \tau'_\mathrm{aer}} .
$$

## Next-event estimation

The slant optical depth D_tot of the primary path (down to the observation level, or up to the top
of the scattering table) is divided into N_s segments of equal depth ΔD. In segment j a
scattering point is drawn with density ∝ e^(−D); the probability of scattering in the segment is

$$
P_j = e^{-D_j}\,\bigl(1 - e^{-\Delta D}\bigr)\,\omega_\mathrm{mix}, \qquad
\omega_\mathrm{mix} = \frac{\tau'_\mathrm{mol} + \omega\, \tau'_\mathrm{aer}}
  {\tau'_\mathrm{mol} + \tau'_\mathrm{aer}} .
$$

For a telescope sphere of radius R_t at distance d from the scattering point, the scattered
photon carries the weight

$$
w_s = w\, P_j\, p_\mathrm{mix}(\theta)\, \Omega_\mathrm{tel}\, T(P \to C), \qquad
\Omega_\mathrm{tel} = 2\pi\left(1 - \sqrt{1 - (R_t/d)^2}\right),
$$

with T(P → C) the transmission from the scattering point to the telescope centre (transmission
table, straight path). The photon is aimed at a uniform point of the projected disc of the
sphere. The sum over the segments is an unbiased estimate of the scattered light for N_s → ∞.

- Points below the telescope centre send light upwards to the sphere; light from a source below
  the telescope reaches it only this way.
- Near-horizontal primaries and paths to the telescope (|c_z| < 0.1) in sphere runs use the
  optical depth along the chord ([extinction](extinction.md#near-horizontal-paths)).
- Scattered photons have their transmission in the weight; the stage applies only the
  in-telescope part exp(−τ_focus) to them.

## Timing

The scattered photon starts at the scattering point at the time t + s/c of the primary (path s
from the emission), plus the air delay of the straight path with an atmospheric profile. The
transport to the telescope is that of all photons ([refraction and timing](refraction.md)).

## Approximations

| Approximation | Effect |
|---|---|
| Single scattering, no polarisation | Multiple scattering neglected; depolarisation enters only through the Rayleigh phase function |
| Plane-parallel atmosphere, straight paths | Not available in the curved modes |
| Discrete scattering points | Error falls as N_s⁻²: 3 × 10⁻⁴ relative at 32 points, 1.5 × 10⁻⁵ at 128 |
| Aim point on the projected disc | Differs from the exact solid angle at order (R_t/d)² |
| Tabulated phase function | Linear in cos θ between the nodes (4 × 10⁻⁴ of Henyey–Greenstein at 1° nodes) |

Memory: a chunk of up to 65 536 primaries holds `rows × points × telescopes` scattered photons at
40 bytes each in a work buffer, plus the same number in the output chunks (65 536 rows, 8 points
and 64 telescopes: about 33 million photons, 2.6 GB); the records of an event are held until its
end. Reduce the chunk size of the input or the number of telescopes for large arrays. The random
draws are keyed on the telescope of the primary block and the photon index in it, so they do not
depend on the order of the blocks or on `--scattering-primaries`.

The [satellite laser source](../sources/satellite.md) treats scattering in a spherical,
Earth-fixed geometry with polarisation.
