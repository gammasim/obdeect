# Photon properties and coordinate frames

Each row is a photon bunch: position, direction and time on a reference surface. Compare streams
only in the same frame, on the same surface and with the same
[efficiency status](efficiency-status.md).

## Physical quantities in a photon row

| Column | Unit | Physical meaning |
|---|---|---|
| `x`, `y`, `z` | m | Position relative to the frame origin |
| `cx`, `cy`, `cz` | dimensionless | Components of the unit vector along the direction of travel |
| `t` | ns | Time at the recorded position |
| `wavelength` | nm | Photon wavelength. Zero means unassigned. |
| `w` | photons | Bunch size (photons represented by this row) |
| `zem` | m above sea level | Emission altitude |
| `path` | m | Distance travelled since emission |
| `p` | dimensionless | Acceptance probability already applied, for reweighting |

- A bunch with `w = 10` contributes ten times as much as a unit-weight row to
  [a wavelength histogram](python.md).
- The same photon has different positions and times at emission and at the camera.
  Arrival-time differences include the flight time between these positions.
- Optional columns depend on the producer. See the [column specification](format.md#photon-chunk)
  for required fields and the convention when `cz` is absent.

## Frame origins and axes

| Frame | Origin | Surface of the bunch | Typical use |
|---|---|---|---|
| Sky (0) | Array centre at observation level | Emission point | Showers and light sources |
| Ground (G, 1) | Centre of each telescope's fiducial sphere | Fiducial sphere, or horizontal plane through its centre | Light arriving at a telescope |
| Telescope (T, 2) | Telescope reference point of the optical model | — | Rays along the telescope axes |
| Camera (C, 3) | Focal-surface vertex | Focal plane | Light entering the camera |

```text
Sky                  G                     T                    C
Array axes ──▶ telescope centre ──▶ telescope axes ──▶ focal surface
               shift origin         rotate axes        shift along optical axis
```

These are coordinate changes. Propagation and ray tracing also change the physical
position, arrival time and, where applicable, the direction of the ray.

- **Sky and G** use x north, y west and z up (the CORSIKA axes). For CORSIKA input, x is
  CORSIKA's x-axis: magnetic north, rotated by ARRANG (event key `array_rotation_rad`) when set.
  A sky-frame height is relative to the observation level; `zem` is above sea level.
- **G, plane** records the crossing of the horizontal plane through the sphere centre.
  Here z is zero even for telescopes at different altitudes.
- **G, sphere** records the first point inside the sphere, including the emission point
  for light produced inside it. The run key `ground_representation` distinguishes
  sphere and plane coordinates. An absent key means plane.
- **T and C** share axes. Positive z points towards the sky along the optical axis.
  At the camera, light travels with positive `cz` for a single mirror and negative
  `cz` for a dual mirror. A curved focal surface can have nonzero z.
  See [camera geometry](format.md#camera-frame-convention).

## Pointing, shower axis and photon direction

- **Pointing** (horizontal coordinates): zenith angle θ from the vertical, azimuth A from north
  through east.
- **Shower direction**: CORSIKA's φ (`azimuth_rad`) is the azimuth of the momentum, counted from
  x (north) towards y (west). A shower arriving from azimuth A has φ = 180° − A (without array
  rotation; see [event metadata](format.md#metadata)).
- **Photon direction** is the direction of travel: an on-axis photon moves along −(pointing vector).

For example, a telescope pointing west at a zenith angle of 15° has azimuth 270°.
In the ground frame its pointing vector is approximately `(0, 0.259, 0.966)`.
An incoming on-axis ray has direction `(0, −0.259, −0.966)`, or `(0, 0, −1)` in T.

Ray tracing requires the [telescope pointing](../ray-tracing/photon-stream.md#input-frames).
For external coordinate systems see [GrOptics and GrISU](grisu.md#coordinate-conversions).
