# CORSIKA 8 Cherenkov output

Conversion of a CORSIKA 8 output directory requires the optional PyArrow dependency.

```sh
python -m pip install 'obdeect-stream[corsika8]'
obdeect stream from-corsika8 out/ -o run.pst
obdeect stream cat --summary run.pst
```

- The output uses the same ground plane as [CORSIKA 7 block 1205](corsika7.md).
- Each shower produces one event, with a telescope block for each telescope and array reuse.
- Without `-o`, the stream goes to standard output. The converter uses a temporary file in this
  case; it is as large as the stream, and `--tmpdir` chooses its directory.
- The output cannot overwrite an input file, even through a symbolic link.
- Input is read in batches. Grouping by telescope keeps one shower in memory,
  so peak memory depends on the largest shower.

## Inputs

- `cherenkov/light.parquet`: columns `shower`, `obsId`, `hitX`, `hitY`, `dirX`, `dirY`,
  `emissionAlt`, `wavelength`, `time`, `weight` (`uint32`, `uint32`, then `float32`). Rows are
  grouped by ascending `shower`.
- `cherenkov/array_offsets.parquet`: `shower`, `useId` (`uint32`), `xOffset`, `yOffset`,
  `areaWeight` (`float64`). Every shower needs one row per use of the array.
- The configuration is the footer key-value metadata of `cherenkov/light.parquet`, under the key
  `corsika8.config`, as a compact JSON object. It holds the Cherenkov configuration (`type`
  `Cherenkov`, `time_offset`, `n_use`, `n_tel`, `wavelength_min`, `wavelength_max`,
  `wavelength_mode`, `observers`) and a `run` section with the keys `run_number`,
  `observation_level_m`, `earth_radius_m`, `primary_id`, `energy_gev`, `zenith_rad`, `azimuth_rad`
  and `refraction_applied`. A missing metadata key, invalid JSON, missing key, column or observer
  is an error. The C8 run also writes `cherenkov/config.yaml` with the same content; it is not
  read.

## Mapping

| C8 | Stream | Note |
|---|---|---|
| `shower` | event `event_number` | the shower index is kept |
| `obsId` = use x `n_tel` + telescope | `telescope_id` = telescope + 1, `array_index` = use | photons of one telescope continue their `first_index` across uses |
| observer position, radius | telescope `x_m`, `y_m`, `z_m`, `r_m` | `z_m` = observer z minus (`earth_radius_m` + `observation_level_m`) |
| `hitX`, `hitY` | photon `x`, `y` | relative to the observer centre; the observer plane is the G plane |
| `dirX`, `dirY` | `cx`, `cy` | `cz` is implied downwards: `-sqrt(1 - cx^2 - cy^2)` |
| `time` | `t` | already corrected by `time_offset` |
| `emissionAlt` | `zem` | altitude a.s.l. |
| `weight` | `w` | |
| `wavelength` | `wavelength` | zero in `none` mode, positive and within the configured band (nm) in `sampled` mode |
| `xOffset`, `yOffset` | event `core_x_m`, `core_y_m` | unchanged, as CORSIKA 7 TELOFF: C8 displaces observers by `+offset`, so the shower core in the array frame is at `-offset` |
| `time_offset` | event `time_offset_ns` | one entry per use |

Frames. The C8 observer plane is the horizontal plane through the observer centre, so the stream
records the photons in the ground (G) plane representation (no `ground_representation` key). The
horizontal axes are used without rotation: `c8_air_shower.cpp` defines the shower direction as
`(sin θ cos φ, sin θ sin φ, -cos θ)` (lines 674-676), the same direction cosines as CORSIKA 7
`PRMPAR(3:4)` (`corsika7/src/corsika.F`, lines 9890-9891), that is x north, y west, z up. This
identity is inferred from the code, not checked against a CORSIKA 7 run. The C8 Cherenkov
module emits downward photons only (`dirZ = -cos`, `Cherenkov.inl`), so `cz` is implied.

Not in the C8 output, so not written: the event key `first_interaction_m` (the camera writes its MC truth with an unknown first-interaction height, NaN), and the run keys
`atmosphere_id` and `spectral_index`. The producer keys `area_weight` (event) and
`cherenkov_wavelength_mode` (run) are written; readers keep unknown keys. The run has a single
energy. The `photons` and `photons_fiducial` of `telescope_end` are both the sum of the stored
weights, since the C8 output holds only the photons that reach an observer.
