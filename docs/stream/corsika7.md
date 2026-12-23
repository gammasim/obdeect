# CORSIKA 7 IACT output

The following commands convert IACT EventIO data to a ground-frame photon stream and display its summary.

```sh
obdeect stream from-corsika run.iact > ground.pst
obdeect stream cat --summary ground.pst
```

- Each event is one shower. With shower reuse (CORSIKA CSCAT), `array_index` selects the core
  position and time offset of a telescope block.
- Each CORSIKA photon bunch becomes one row with bunch size `w`; wavelength 0 means not yet
  assigned.
- The converter preserves EventIO metadata in [records and blobs](format.md).
  The run must end with RUNE before the next RUNH. Empty or incomplete files are rejected.

## Reference surfaces for photon bunches

| IACT block | Ground representation | Position and time |
|---|---|---|
| 1205 | Plane (default) | Crossing of the horizontal plane through the telescope sphere centre |
| 1217 | Sphere | Entry into the sphere, or emission inside it |

Both use the [ground axes](frames.md). For atmospheric propagation and optical
ray tracing, follow the [air-shower pipeline](../user-guide/pipelines.md#air-showers-through-the-full-chain).
For Parquet input, use the [CORSIKA 8 converter](corsika8.md).

## CORSIKA 3D photon bunches (1217)

Block 1217 (CORSIKA IACT library, `write_tel_photons3d` in `io_simtel.c`) gives per bunch the
point A relative to the telescope sphere centre (cm), the direction **d** and the emission
distance D from A. `obdeect stream from-corsika` writes a
[G sphere row](format.md#frame-definitions) at the emission point **E** = A − D·**d**, or where its
ray enters the sphere of radius R (TELPOS):

- |E| ≤ R (emitted inside the sphere): row at E, `path` = 0.
- Otherwise: row at the entry point E + s·**d**, with s ≥ 0 the smallest root of
  |E + s·**d**| = R, `path` = s. The entry can lie beyond A (s > D).
- No such root (the ray misses the sphere or points away from it): not written; counted in
  `misses_sphere` of the run end.

t = t_A + (s − D)/c (vacuum c, t_A the CORSIKA arrival time at A) and
z_em = h_obs + z_tel + E_z (flat geometry). Columns: `x y z cx cy cz t zem w path wavelength`
(wavelength 0 = not assigned).

Conventions and errors:

- The run key `ground_representation` is `sphere`. A run may not mix 1205 and 1217 blocks; such a
  run is an error. A run with 1205 blocks is a plane run and gets no `ground_representation` key (absent means
  `plane`), so its output is unchanged.
- 1217 needs RUNH (observation level) and a TELPOS entry for each telescope it names.
- `cz` must be consistent with `cx` and `cy` (a unit vector within the float32 tolerance).
  Negative bunch sizes, negative distances and non-finite values are errors, not dropped.
- Heights are not converted for CURVED runs, as for 1205 blocks; the run key `curvature_applied`
  tells whether CORSIKA applied the curvature.
- A top-level 1217 block with indices (999, 999) is kept as a blob, as for 1205.

The bunches of the test fixture `cpp/tests/data/photons3d.iact` (provenance in
`photons3d_provenance.txt` next to it) give these conversions by hand in `test_corsika.cpp`.
