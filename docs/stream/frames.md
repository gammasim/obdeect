# Frames and angle conventions

Three conventions meet in a chain from obdeect sources to GrOptics and CARE. Mixing them gives
photons that miss the telescope or point the wrong way, without an error.

| | obdeect streams, sim_telarray, CORSIKA | sources presets and GrOptics pointing | GrISU `P` and `S` lines | GrOptics ground (TLLOC, `arrayConfig`) |
|---|---|---|---|---|
| x axis | north | | east | east |
| y axis | west | | south | north |
| z axis | up | | down | up |
| azimuth | counterclockwise from north (shower and photon direction of travel) | clockwise from north (astronomical) | `az_g = 3 pi / 2 - az_c` for a direction of travel | |
| zenith | from up | from up | from up | |

GrOptics reads `P` and `S` lines in the GrISU (KASCADE) frame and flips y and z into its ground
frame (GrOptics `README/coordinateSystems.txt`, `GReadPhotonGrISU.cpp`).

## Conversions

- Position: `x_g = -y_c`, `y_g = -x_c` (the mapping is its own inverse). `obdeect stream to-grisu`
  applies it to photons and shower cores. The TLLOC file of `--telescope-config` is in the GrOptics
  ground frame (x east, y north): a stream telescope at `(x_c, y_c)` is matched to the line within
  0.5 m of `(x_t, y_t) = (-y_c, x_c)`.
- Direction: a unit vector of zenith `z` and astronomical azimuth `a`, in the stream frame, is
  `(sin z cos a, -sin z sin a, cos z)` ([](../sources/presets.md)).
- Pointing and shower direction: a telescope that points to zenith `z` and astronomical azimuth `a`
  receives light that travels opposite to it. In shower terms that is zenith `z` and CORSIKA
  azimuth `180 deg - a` (mod 360). Both `to-photons` and `to-grisu` take the telescope pointing
  (`--telescope-zenith`, `--telescope-azimuth`) and do this themselves.
- `--qe` of `to-grisu` is a factor, not a detector efficiency: use the fraction of photons kept
  upstream (the `photon_fraction` that `to-photons` writes), because CARE scales its efficiency by it.

## Example

A telescope at stream position `(x, y) = (-8.61, -135.48)` m pointing west at zenith 15 degrees:

| Item | Value |
|---|---|
| position in the TLLOC file (GrOptics ground, x east, y north) | `135.48 -8.61` |
| `--telescope-zenith`, `--telescope-azimuth` | `15`, `270` |
| `AzTel`, `ZnTel` of GrOptics | `270`, `15` |
| light direction in the stream (unit vector) | `(0, -0.259, -0.966)` |
| shower azimuth in the `to-grisu` header | `270` |
| direction cosines of the `S` line | `(0.259, 0)` |
