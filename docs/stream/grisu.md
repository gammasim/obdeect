# GrOptics and GrISU

GrOptics traces photons through telescope optics in the GrISU simulation chain; GrISUDet
simulates the camera. `obdeect stream to-grisu` converts a photon stream to the text format
read by GrOptics, allowing obdeect sources and propagation to feed that chain.

`obdeect stream to-grisu` writes ground-frame photons as GrISU photon text. The
atmosphere must be applied upstream and the wavelength assigned, for example by
[`obdeect propagation run`](../propagation/propagation.md). The event needs the keys of a
CORSIKA shower (`energy_gev`, `zenith_rad`, `azimuth_rad`, `first_interaction_m`): a stream
without them is rejected unless the options below supply them, and so are sphere runs.

```console
$ zstd -dc run.corsika.zst | obdeect stream from-corsika \
    | obdeect propagation run --transmission atm.dat --site-altitude 2156 --seed 1 \
        --pathlen 0 --envelope qe=qe_envelope.dat -i - -o - \
    | obdeect stream to-grisu --telescope-config TLLOC.dat > run.grisu
```

Output (one header block, then `S` and `P` lines):

```text
* HEADF  <-- Start of header flag
* Produced by obdeect stream to-grisu 0.1.0 from a photon stream written by obdeect stream from-corsika 0.1.0
* CORSIKA run number: 5
* Energy range [TeV]: 0.1 10
* Spectral slope: -2
* Primary id: 14
* Primary zenith [deg]: 20
* Primary azimuth [deg, CORSIKA]: 0
* Observation height [m]: 2200
* DATAF  <-- end of header flag
R 1
H 2200
S 1 -50 -100 0 -0.34202014 25000 -1 -1 -1
P -20.5 -11.5 -0.5 +0 +20000 +12.5 400 3 7
```

- `R` is the global QE factor (`--qe`, default 1). It is written, not applied.
- `S E_TeV x y dcos dsin h_first -1 -1 -1`: one line per shower position (per array reuse), with
  core position [m] and primary direction cosines in the GrISU frame. `h_first` is the event key
  `first_interaction_m` [m a.s.l.]. `--event-details` adds `C h_first X_first shower_id`;
  `X_first` is -1 (not carried by the stream) and `shower_id` is the event number.
- `P x y dcx dcy zem t lambda 3 tel`: one line per photon. `x`, `y` [m] are the telescope position
  plus the photon position; `zem` the emission height [m]; `t` the arrival time [ns]; `lambda` the
  wavelength [nm, integer]; `3` the emitter type (unknown); `tel` the GrISU telescope id (1-based).
- A bunch with weight above 1 is an error unless `--expand-bunches` writes copies; the weight must be
  an integer (copies are whole photons). A weight below 1 is an error: thin the photons
  upstream.
- Numbers use 9 significant digits. Values below 1e-8 in magnitude are written as 0.

A light source has no shower. For the keys the event lacks, `--primary-id`, `--energy-gev`,
`--telescope-zenith`, `--telescope-azimuth` (degrees, as the `--telescope-zenith` and
`--telescope-azimuth` of the sources presets: the direction the telescope points to, azimuth
clockwise from north) and `--first-interaction-m` give the values; a key in the stream wins. The
shower travels the opposite way: its zenith is the telescope zenith and its CORSIKA azimuth is
180 degrees minus the telescope azimuth. A primary id is also written
as the line `PTYPE: <id>` of the header, which GrOptics reads as the particle type (CARE stops
without one). The wavelength and the weights must still be assigned: the rows are physical photons
with a weight of one (or an integer weight with `--expand-bunches`). Weighted rows from
`obdeect propagation run --mode weighted` become such photons with
`obdeect stream to-photons` (below).

```console
$ obdeect stream to-grisu --primary-id 1 --energy-gev 1 \
    --telescope-zenith 15 --telescope-azimuth 270 --first-interaction-m 0 \
    --telescope-config TLLOC.dat lidar_photons.pst > lidar.grisu
```

`--qe` is the factor on the `R` line that GrOptics stores and CARE uses to scale its efficiency. Use
the fraction of photons kept upstream (0.5 after discarding half of them): CARE compensates for it.
Without `--qe`, the run key `photon_fraction` that `to-photons` writes is used, or 1.

## Unit-weight photons in the field of view

A weighted stream (`--mode weighted`) holds rows with a weight `w`, the expected number of
photons, often far above 1. GrOptics traces single photons. `obdeect stream to-photons` draws
a photon count for each row and writes that many rows of weight 1:

```console
$ obdeect stream to-photons --keep 0.5 --fov-radius 1.79 \
    --telescope-zenith 15 --telescope-azimuth 270 --seed 5 -o photons.pst weighted.pst
```

- The count is Poisson with mean `w * keep` (the rounded Gaussian approximation from a mean of
  20). The mean is exact; sampling a weight adds Poisson noise.
- `--fov-radius D` drops photons more than D degrees from the telescope axis before the draw: most
  of the weight of a scattered pulse misses the camera. The pointing is the direction the
  telescope points to (`--telescope-zenith`, `--telescope-azimuth`, both needed). Use the camera
  radius, here 1.79 degrees. The cut needs photons in the sky or ground frame (the axes of the
  pointing); telescope and camera frames are rejected. A pointing with no photons gives zero rows,
  not an error.
- `--keep` is the fraction of the photons kept (default 1). It is written to the run record as
  `photon_fraction`; if the input already has one (a thinned stream), the two multiply.
- The draws are keyed on (`--seed`, event, telescope, row index), so the result does not depend on
  how the input is split into chunks. `--max-photons` (default 1e8) stops a run that would write
  more; narrow the field of view or lower `--keep`.
- `telescope_end.photons`, the sum of the weights, becomes the number of photons written for the
  telescope; `photons_fiducial` and all other records, columns and the efficiency status are copied.

In Python: `obdeect.stream.stream_to_photons(weighted.pst, photons.pst, keep=0.5,
fov_radius_deg=1.79, telescope_zenith_deg=15, telescope_azimuth_deg=270, seed=5)`.

Frames and angles are summarised in [](frames.md). The CORSIKA ground frame (x north, y west) maps to the GrISU `P` and `S` lines (x east, y south, z down) by `x_g = -y_c`, `y_g = -x_c`, and to
TLLOC telescope positions (x east, y north, z up) by `x_t = -y_c`, `y_t = x_c`.
Azimuths map by `az_g = (3 pi / 2 - az_c) mod 2 pi`, with `az_c = atan2(cy, cx)` for photons; the
written direction cosines are `sin(ze) cos(az_g)` and `sin(ze) sin(az_g)`, with
`sin(ze) = sqrt(cx^2 + cy^2)`. The primary uses the event zenith and azimuth the same way.

`--telescope-config FILE` reads `* TLLOC id x y z offset px py` lines (x east, y north [m], the GrOptics ground frame; other
lines are comments). A stream telescope gets the `id` of the closest line within 0.5 m of its
position (transformed as above). Other telescopes are skipped and reported on stderr. Without the
file, `tel` is the stream telescope id.

In Python: `obdeect.stream.stream_to_grisu(run.pst, run.grisu, telescope_config="TLLOC.dat")`.
