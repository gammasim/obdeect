# Efficiency status

The `efficiency_status` record lists each response factor (atmospheric transmission, mirror
reflectivity, QE, …) and whether it is already folded into the bunch sizes. Downstream stages read
it to avoid counting a factor twice.

| Stage | Physical effects |
|---|---|
| [Atmospheric propagation](../propagation/output.md#efficiency-status) | Extinction reduces direct light. Scattering can redirect light into the telescope. |
| [Ray tracing](../ray-tracing/output.md#efficiency-status) | Obscuration, mirror reflectivity and optical transmission determine which photons reach the camera. |
| Camera entrance | A traced window or a camera filter changes transmission. |
| [Detection](../camera/physics.md#photon-detection) | Quantum efficiency (QE) and the pixel response determine the photoelectron yield. |

Geometric losses (shadowing, rays missing a mirror) are not factors: they appear only in the
weight sum.

## Efficiency states

| State | Meaning | Still to apply |
|---|---|---|
| `pending` | not applied | ε(λ) |
| `envelope` | thinned with an efficiency bound ε_max(λ) ≥ ε(λ) | ε/ε_max |
| `applied` | fully applied | — |

Example: 1000 photons, QE 30 %, efficiency bound 40 %. About 400 survive the thinning, the camera
keeps 0.30/0.40 = 75 % of them: 300 p.e. (other detection factors unity). Applying the full QE
again would give 120.

## Camera input validation

For each telescope, [obdeect camera](../camera/index.md) reads the run status and
overrides individual factors with the telescope status where present.

- **QE and filter** (`qe`, `camera_filter`). The camera applies the full factor
  if absent or pending, and the remaining fraction for a bound. It rejects an
  already applied factor.
- **Atmosphere**. If the stream provides a status, it must include applied
  `atmosphere`.
- **Upstream effects**. Other named upstream factors must be applied.
  Unknown factors and unsupported bounds are rejected.
- **Output**. Detection ends the photon stream. The camera writes trigger and
  readout results without another photon efficiency record.

## Camera transmission

The constant `camera_transmission` can enter at two points.

- If the optical model includes the constant and ray tracing marks it `applied`,
  the camera skips it.
- If the factor is absent or `pending`, as for direct illumination, the camera
  uses `camera.entrance.transmission` from the camera model (from
  `telescope.camera.window.global_transmission`).
- A bound for this constant is invalid.

For external detector simulations, see the [sim_telarray efficiency checks](../simtools/sim-telarray.md#efficiency-checks).

## Record fields and validation

- `factors` lists comma-separated names, such as `atmosphere,mirror_reflectivity,qe`.
- Each factor needs a `<name>.state`. Duplicate names are invalid.
- `<name>.source` records provenance, such as a file name or model version.
- For tabulated responses, `<name>.wavelength_nm` and `<name>.value` hold
  wavelength and efficiency arrays, including any bound applied.

Where the records sit in the stream: [record order](format.md#record-order).

- Within each scope, updates must move forward in the order
  `pending` → `envelope` → `applied`. Repeated or backward states are invalid.
- Readers validate the two scopes separately before combining them. This includes
  the C++ and Python readers, `stream cat` and the converters.
- Writers do not check transitions. The Python `transform` stage additionally checks
  that its run-level updates advance the input state.
