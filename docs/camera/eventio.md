# EventIO instrument output

The camera component writes EventIO objects in the hessio layout: a run header, telescope
descriptions, and for each selected array event a central event, read-out telescope events
(headers, ADC samples, trigger pixel lists) and tracking positions. The writer is
`src/camera/cpp/include/obdeect/camera/eventio_output.hpp`. It is a pure function of its inputs
(`CameraModel`, `TelescopeReadout` from `readout()`, `TelescopeSummary`, `ArrayTriggerConfig`,
`ArrayDecision`, `RunInfo`, `TrackingSetup`) and writes to a `std::ostream`. Framing (sync tag, item
header, extended length, containers) comes from the stream component's `obdeect/stream/eventio.hpp`.
The EventIO code is this project's own; hessio is the reference for the layouts.

The writer's objects follow the field order, types, versions and flags of the hessio writers (see
[References](#references)). The native reader decodes the writer's output, and pyeventio's
`SimTelFile` reads it as an independent cross-check.

## Reader

The reader is `src/camera/cpp/include/obdeect/camera/eventio_input.hpp` (C++, standard library
only). It reuses the stream component's framing: `EventioReader`, `parse_item_header`, `ByteReader`
and `require_payload_end` from `obdeect/stream/eventio.hpp`. The EventIO varint and the payload
decoders are in the camera reader. Python: `obdeect.camera.eventio.read(path)` returns a dictionary
with the run header (`run`), per telescope the description blocks (`telescopes`), the array events
(`events`, each with `mc` when the file holds MC truth of that event), `mc_without_event`, and the
counts of skipped and unsupported objects. Keys and units are described in the module docstring of
`src/camera/python/obdeect/camera/eventio.py`.

Objects read (version, hessio reference): run header 2000 v2; camera settings 2002 v4 and v5; camera
organisation 2003 v1 (with sector tables); pixel settings 2004 v1 and v3; disabled pixels 2005 v0;
camera software settings 2006 v0; pointing correction 2007 v0; tracking setup 2008 v0; central event
2009 v2 and v3; array event 2010 v0; telescope event container 2200+id v1; telescope event header 2011 v4;
ADC sums 2012 v3 (read; not written); ADC samples 2013 v3; pixel list 2027 v0 (code 0); tracking position 2100+id v0; telescope data 1204 v0 with
photo-electron lists 1208 v2 and v3; photo-electron sum 2026 v2; calibration event 2028 v0 (dark,
pedestal, LED and flat-field runs, with the array event 2010 it wraps). Layouts are in "Object layouts
read" below.

Rules:

- A top-level object or sub-object of a type that is not read (the MC run header 2001, MC
  shower and event 2020 and 2021, image parameters 2014, pixel lists 2027, calibration photo-electron
  lists 2034, monitoring 2022, 2023, 2033, and others) is skipped and counted in `skipped`.
- An object of a read type with a version that is not read is rejected (RuntimeError) with
  `skip_unsupported=False`, otherwise counted in `unsupported`. So is an object whose layout the
  reader does not decode: zero-suppressed or reduced ADC data, a pointing correction other than
  none, zero-suppression thresholds in the software settings. Camera settings with a curved focal
  surface (`curved_surface`, per-pixel `pixel_z`) or tilted pixels (`pixel_nx`, `pixel_ny`, when
  `pixels_parallel` is 0) are read and their heights and normals returned.
- Payloads that do not match their layout (counts beyond the payload, trailing bytes, per-pixel
  photo-electron counts that do not add up to the total, a pixel index out of range) are always
  errors.
- A calibration event (2028) is returned in `calibration_events`, not in `events`. Its payload must
  hold exactly one array event (2010).
- Files with more than one run header are rejected.
- MC truth (1204, 2026) is attached to the array event with the same event id (`mc`). MC truth
  without such an event is kept in `mc_without_event`.

## Calibration events (2028)

Calibration runs (dark with the lid closed, pedestal with the lid open, LED in the lid, flat-field laser
or LED sources) store their events in a calibration container, hessio's `IO_TYPE_SIMTEL_CALIBEVENT`
(2028, `hess/io_hess.c`, `write_simtel_calib_event`). Version 0, identifier = calibration type, payload
= one array event (2010 v0, `write_simtel_event`) with the same objects as an array event: the central
event (2009), the telescope containers (2200 + id, header 2011, ADC sums 2012 if written, ADC samples
2013) and the tracking positions (2100 + id).

Calibration types (hessio `extract_hess.c`, options `--dark`, `--pedestal`, `--led`, `--laser n`):

| Type | Name in `calibration_name` | Meaning |
| ---: | --- | --- |
| 0 | `dark` | pedestals, lid closed |
| 1 | `pedestal` | pedestals, lid open (night-sky background in the signal) |
| 2 | `led` | LED in the lid |
| 2 + n | `flatfield_laser_<n>` | flat-field laser or LED source n |

The reader decodes the array event of each calibration container with the array event reader and
returns it in `calibration_events` (per event: `calibration_type`, `calibration_name` and the keys of an
array event; `mc` is None). Calibration photo-electron lists (2034, a container of 1204 with the 1208
lists) are skipped and counted in `skipped`. The writer does not write calibration events
and the CLI does not either (see Command line). A test builds a calibration event as a container of an
array event, compares its bytes with the bytes built by hand from the layout above, and reads it back; another test reads a
type-0 and a type-3 event and a 2028 of an unsupported version (rejected, or counted with
`skip_unsupported`).

The reader decodes every supported object of the description block and of the array events of sim_telarray
EventIO files, including the optional trigger-sector lists, per-type trigger times and
photo-electron lists; unsupported objects are skipped or rejected as documented, and byte counts are checked exactly (`require_payload_end`).

## Objects written

Source references are to hessio (`hess/`, see [References](#references)). Field order, types,
version and flags of each object follow that code.

| Object | Type, version | Identifier | Content | Source |
| --- | --- | --- | --- | --- |
| History (metadata) | 75, v0 | -1 (global), telescope id | key and value strings of the simulation metadata (`--metadata`), written first, as sim_telarray's `HistoryMeta`; telescope ids 0 to 32767; absent without `--metadata` | sim_telarray `HistoryMeta`, eventio `HistoryMeta` |
| Run header | 2000, v2 | run number | run, time, MC run type (-1), tracking mode, reverse flag, direction (rad), zero fields, telescope ids and positions (m), target and observer strings | `io_hess.c`, `io_hess.h` |
| Camera settings | 2002, v5 | telescope id | pixel count, focal length (m), effective focal length (m, equal to the focal length), pixel x and y (m, rotated by -rotation), curved and parallel flags, one common shape code (3 hexagon, 2 square, 0 circle) with area and size (m, m^2), mirrors (zero) and camera rotation (cam_rot, rad) | `io_hess.c` (v5 at 956, cam_rot at 1018), `io_hess.h` |
| Camera organisation | 2003, v1 | telescope id | pixel count, drawers (module ids), gains, sectors (0), int16 card, chip, channel (zero), sector counts (zero) | `io_hess.c` |
| Camera monitoring | 2022, v0 | part mask (bits 8-23) and telescope id | pedestal sum over the readout samples and noise per gain and pixel (part 0x04 only) | `io_hess.c`, eventio `CameraMonitoring` |
| Laser calibration | 2023, v3 | telescope id | photoelectrons per summed count, time calibration, flat-fielding per gain and pixel | `io_hess.c`, eventio `LaserCalibration` |
| Pixel settings | 2004, v3 | telescope id | pixel count, zero HV DAC values, no drawer entries, time slice (ns), sum bins, reference pulse shape per gain, sum offset | `io_hess.c`, `io_hess.h` |
| Disabled pixels | 2005, v0 | telescope id | no trigger-disabled pixels, HV-disabled pixels (masked pixels of the model) | `io_hess.c`, `io_hess.h` |
| Camera software settings | 2006, v0 | telescope id | 15 int32 fields, all zero | `io_hess.c`, `io_hess.h` |
| Tracking setup | 2008, v0 | telescope id | int16 drive types, 12 float32 values (rad) | `io_hess.c`, `io_hess.h` |
| Pointing correction | 2007, v0 | telescope id | function type 0, no parameters (none) | `io_hess.c`, `io_hess.c` |
| Array event | 2010, v0 (container) | event number | central event, then telescope containers, then one tracking position per telescope of the array; written only when a telescope triggered (sim_telarray) | `io_hess.c`, `io_hess.c` |
| Central event | 2009, v3 | event number | cpu and gps time (zero), trigger pattern, data pattern (bits for the first 32 telescopes only; the lists are complete), triggered telescopes with times (relative to the earliest triggered telescope) and trigger type masks, telescopes with data, plane wavefront compensation (rad, rad, cm/ns) | `io_hess.c`, `io_hess.h` |
| Telescope event | 2200 + id % 100 + 1000 * (id / 100) (container, v1) | event number | telescope event header, ADC samples, pixel list (triggered telescopes with a majority trigger) | `io_hess.c`, `io_hess.c` |
| Telescope event header | 2011, v4 | telescope id | local and global counts, cpu and gps time (zero), trigger source 1 (internal), readout time (ns, photon frame), relative trigger time (ns), start sample | `io_hess.c`, `io_hess.h` |
| ADC sums (not written) | 2012, v3 | flags: telescope id << 12 | pixel count, gains; sum of the samples per gain and pixel, differential | sum-mode cameras only (sim_telarray readout modes 0 and 2 and up); the models have no sum mode, so none is written (`io_hess.c`) |
| ADC samples | 2013, v3 | flags: telescope id << 12 | pixel count, gains, samples per pixel; all gains, differential, not zero-suppressed | `io_hess.c`, `io_hess.c` |
| Pixel list (trigger pixels) | 2027, v0 | telescope id + 1000000 x code (code 0: trigger pixels) | int16 count, int16 pixel ids in ascending order; written inside a triggered telescope event whose trigger is majority and whose list is non-empty | `io_hess.c` (`write_simtel_pixel_list`) |
| Tracking position | 2100 + id % 100 + 1000 * (id / 100), v0 | telescope id, flag 0x100 | raw azimuth and altitude of the array (rad) | `io_hess.c`, `io_hess.h` |
| Input card (verbatim) | 1212, as in the input | as in the input | the CORSIKA input lines of the run, copied from the blob record of the stream; not rebuilt | input file (`obdeect stream from-corsika`) |
| Atmospheric profile (verbatim) | 1216, as in the input | profile number, as in the input | the CORSIKA atmosphere table, copied from the blob record of the stream; not rebuilt | input file (`obdeect stream from-corsika`) |

MC blocks (written with the MC truth of the stream, see "MC blocks" below): the MC run header 2001,
the MC shower 2020 and the MC event 2021 for each MC event, and the photo-electron sum 2026 with its
array event.

Telescope data 1204 v0 (identifier = MC event id) sits between the MC event 2021 and the photo-electron
sum 2026. It holds one photo-electron list 1208 v2 per telescope whose primary photo-electrons N satisfy
N >= max(min_photoelectrons, store_photoelectrons), as sim_telarray (`sim_telarray.c`, the
`store_photoelectrons` rule; output only when `store_photoelectrons` >= 0). Without such a telescope there is
no 1204 block. It is written for MC events without a triggered telescope too. See "Photo-electron lists".

Input blocks: the stream carries the InputCard 1212 and the AtmosphericProfile 1216 of the CORSIKA
file as blob records (`from-corsika` forwards them; see [](../stream/format.md)). The camera writes
them after the MC run header, InputCard first, each block byte for byte as the blob holds it (sync
tag, header and body). Written only when the stream has them. The input card holds the CORSIKA input
lines of the run (the card as CORSIKA wrote it). The four production IACT files checked
(`gamma-20deg-100-3000GeV*.iact`, `proton-20deg-300-10000GeV.iact`) have no USER or HOST lines in
their card, so the card carries no user or host of the run there. The profile of
`gamma-20deg-100-3000GeV.iact` is `atmprof1.dat` (50 levels, observation level 215600 cm), ident 1;
the sim_telarray reference file has a profile of 55 rows, ident 99 (not compared further).

Not written: per-type trigger times, trigger sector and physical-address lists, image pixel lists
(2027 code 1, after cleaning), image parameters and other analysis objects.

## MC blocks

As in sim_telarray, the file has the MC run header 2001 v4 once (when the shower energies are known:
number of showers, energy range in TeV and reuse factor `n_use`, the array reuses of a shower, which readers use to expect that many MC events per shower; the other fields are zero). For each stream event with MC
truth, the MC shower 2020 v1 (once per shower, with its first event) and the MC event 2021 v2 are
written. As in sim_telarray, every reuse of every shower has an MC event, also a reuse (or a whole
shower) without a telescope event: its MC shower and MC event come from the event record (one core
position per array index, `core_x_m`), and the reuses of a shower follow its MC shower. Readers of
the file, such as the reduced event lists of simtools, rely on one MC event per reuse. The header
has one `n_use`, so all event records must have the same number of core positions; otherwise the
writer raises an error. `n_use` must be at least 1. The
photo-electron sum 2026 v2 is written with the array event, so only for events with a
triggered telescope. Its entries are one per telescope of the array (configuration order); a telescope
without a telescope event has zeros.

Shower and event fields (hessio units, `io_hess.h`; the sim_telarray counterpart is `sim_conv2hess.c`):

- MC shower 2020: energy (TeV); azimuth N->E (rad) = 180 deg - (CORSIKA azimuth - array rotation)
  (`sim_skeleton.c:809`), the array rotation being EVTH word 93 (stream key `array_rotation_rad`, optional, 0 when absent);
  altitude (rad); first interaction height (m, absolute value of EVTH word 7, `h1int` in
  `sim_conv2hess.c`; NaN, "unknown" as in ctapipe, for a stream without `first_interaction_m`,
  such as one from CORSIKA 8). Depth, xmax, hmax, emax, cmax and the profiles are zero (not in the photon stream).
- MC event 2021: core x (north) and y (west) in m = -TELOFF (`sim_skeleton.c:1003`); the stream
  keeps TELOFF / 100 m as `core_x_m`, `core_y_m`, so the written sign is flipped. Weight 1. Version 2
  adds the weight (`aweight`, read as 1 when absent in version 1); the content is otherwise the same
  as sim_telarray's version 1 block.
- Event id: the MC event and the array event use sim_telarray's event number, 100 x shower number +
  array index (reuse, 0 to 99); an array index of 100 or more is an error.
- Without the primary (`primary_id` or `energy_gev`) in the event record of a stream event, it has
  no MC blocks (no 2020, 2021 or 2026); with it, a missing value other than `array_rotation_rad`
  and `first_interaction_m` is an error. A stream without `array_rotation_rad` (older producers) uses a
  rotation of 0, so its azimuth is 180 deg - CORSIKA azimuth.

Photo-electron sum fields (`write_simtel_mc_pe_sum`; the sim_telarray counterpart is
`convert_mc_pe_sum`, `sim_conv2hess.c`). "Exact" means the same quantity as sim_telarray; "approximate"
means a related quantity with a known difference; "zero" means not derived (written as 0, never
an invented value):

| Field | Written value | Source in the camera | Status |
| --- | --- | --- | --- |
| `num_pe` | primary photo-electrons of the telescope (no night-sky background) | `photoelectrons_primary` of the telescope event | exact (`photons_detected` in sim_telarray) |
| `num_pixels` | 0 | not written (per-pixel photo-electrons only on request in sim_telarray, `sum_pix_pe`) | zero |
| `photons` | photons at the fiducial sphere, before the atmosphere, mirrors and QE: the `photons_fiducial` of the stream (`telescope_end`); the weight sum of the photons entering the camera when the stream has none (light-source runs; 0 for pedestal events) | `EventResult::photons_fiducial` | exact definition (`photons_all`); the value depends on the stream |
| `photons_atm` | 0 | not derivable: the atmosphere is applied upstream and the camera does not keep the photon sum after it | zero |
| `photons_atm_3_6` | 0 | not derivable: no 300-600 nm sum in the camera; the camera photons are after the mirrors | zero |
| `photons_atm_400` | 0 | not derivable: no 350-450 nm sum in the camera | zero |
| `photons_atm_qe` | sum of w x QE(lambda) x collection efficiency x camera transmission x filter envelope over the photons reaching the camera (`weight_qe`) | `DetectionCounts::weight_qe` (also for skipped telescope events) | approximate: sim_telarray sums atmosphere x QE curve (`sim_telarray.c`, `photons_atm_qe += p1*p2`); here the atmosphere and the mirrors are applied upstream, and the model's collection, transmission and filter factors are added |

The pixel-level photo-electron counts of the sum are not written (`pix_pe`, `num_pixels` zero); the
per-photoelectron list is written in 1204 / 1208 (see "Photo-electron lists").

## Photo-electron lists

Written when the model sets `trigger.store_photoelectrons` >= 0 (default -1: none), for each telescope
event with N >= max(min_photoelectrons, store_photoelectrons) primary photo-electrons (no night-sky
background) and not skipped by `min_photons` (a photon-skipped event has no photo-electrons). Pixels are
the camera pixels, ascending; the times of the photo-electrons of a pixel are sorted.

Time frame: the time of a photo-electron is its absolute arrival time at the photosensor in the
photon frame, including the pixel time offset (`EventResult::pe_time`), as sim_telarray's list holds
its arrival times (`atime`). It is not relative to the event's time origin t0, which only sets the
trigger and readout window. sim_telarray adds the bunch delay (`ct_bunch`) and the telescope delay
(`tel_delay`) to its arrival times (`sim_telarray.c:3262-3265`); whether the photon frame of the
stream carries the same delays is not yet checked against a sim_telarray file of the same showers.

Memory: a stored list costs 8 bytes per photo-electron in the event result (pixel and time); lists are kept
only for the telescope events that pass the rule above.

## Byte layouts

All values are little-endian. The hessio primitives (`eventio_basic/eventio.c`): `put_int32` and
`put_long` are 4 bytes, `put_short` 2 bytes, `put_real` IEEE float32 (`put_real` at line 3201),
`put_string` an int16 length and the bytes (line 2933), `put_scount` and `put_scount32` the signed
variable-length integer (lines 1231 and 1251), `put_count32` the unsigned one (line 890). The
variable-length integer is the EventIO var_int: the number of leading one bits of the first byte
gives the length n, and n bytes carry 7 n bits, big-endian. Signed values store v >= 0 as 2 v and v
< 0 as -2 v - 1. Differential arrays store each element as the signed varint of its difference to
the previous element (the first to 0), as `put_adcsum_differential` (`io_hess.c`) and
`put_adcsample_differential` do.

- Run header v2: int32 run, time, run type (-1), tracking mode (0), reverse flag (0); float32
  direction (azimuth, altitude, rad), field-of-view offset (2, zero), convergence depth (zero),
  convergence reference position (2, zero); int32 n telescopes; int16 telescope ids; float32
  telescope positions (x, y, z per telescope); int32 minimum telescope trigger count (0), duration
  (0); string target; string observer.
- Camera settings v5 (hessio `io_hess.c`): int32 n pixels; float32 focal length; float32
  effective focal length (= focal length); float32 pixel x[n]; float32 pixel y[n], both rotated by
  -rotation (x' = cos x + sin y, y' = -sin x + cos y); signed varint curved (1 when a pixel is off the
  plane z = 0), parallel (1 when all normals are along +z); if curved, float32 pixel z[n] (m); if not
  parallel, float32 normal slopes nx/nz [n] and ny/nz [n]; signed varint common shape (1); signed varint shape code (3 for the hexagon); float32 area; float32 size (one value each
  for the common shape); int32 mirrors (0); float32 mirror area (0); float32 cam_rot (= rotation).
  Version 6 (separate x and y scales, `io_hess.c`) is not written.
- Camera organisation v1: int32 n pixels, drawers, gains, sectors (0); int16 module[n]; int16 card,
  chip, channel [n][gains] (zero); int16 sector count per pixel (0). Version 1 uses int16 (the
  varint form starts at version 2, for 32768 or more pixels or sectors; `io_hess.c`).
- Pixel settings v3: int32 setup id (0), trigger mode (0), minimum pixel multiplicity (0), n pixels;
  int32 pixel HV DAC[n] (0); int32 n drawers (0), int32 n drawers (0) (no threshold and ADC entries
  follow); float32 time slice (ns); int32 sum bins; varint number of reference shapes (one per gain),
  varint samples per shape, float32 step (0.1 ns), half-precision samples of every gain (the model
  pulse shape from the earliest first to the latest last x, zero outside a curve, peak 1);
  int32 sum offset (0). Readers such as ctapipe build the camera readout from the reference shapes.
- Camera monitoring v0, pedestal and noise part (part mask 0x04, in the identifier): int16 known and
  new parts (4), int32 monitor id (0), time (0); int16 n sectors (0), n pixels, n drawers, n gains;
  pedestal and noise time (0), int16 n pedestal slices (the readout samples), float32 pedestal
  [gain][pixel] (the model pedestal summed over the slices), float32 noise [gain][pixel]. Readers
  such as ctapipe divide the pedestal by the slices and subtract it.
- Laser calibration v3: int16 n pixels, n gains; int32 id (0); float32 factor [gain][pixel] =
  1 / (amplitude x gain_scale x pulse area (ns) x sampling rate (GHz)), the photoelectrons of the
  sum of the pedestal-subtracted samples; float32 maximum integration and pulse-time fractions per
  gain (1); float32 time calibration (0) and flat-fielding (1) [gain][pixel]. The blocks follow the
  pointing correction of each telescope, before the first event.
- Disabled pixels v0: int32 n trigger disabled (0); int32 n HV disabled, int32 HV disabled[n] (pixel
  indices of the masked pixels).
- Camera software settings v0: 15 int32, all zero: dynamic trigger mode, dynamic trigger threshold,
  dynamic HV mode, dynamic HV threshold, data reduction mode, zero suppression mode, number of
  zero-suppression thresholds (no thresholds follow), unbiased scale, dynamic pedestal mode, dynamic
  pedestal events, dynamic pedestal period, monitoring and report periods of the current and HV.
- Pointing correction v0: int32 function type (0), int32 n parameters (0).
- Tracking setup v0: int16 drive type az, alt (0); float32 zero point az, alt; float32 sign az, alt;
  float32 resolution az, alt; float32 range low az, alt; float32 range high az, alt; float32 park
  position az, alt.
- Central event v3: time blob cpu (int32 seconds, nanoseconds, zero), time blob gps (zero); int32
  trigger pattern, data pattern (bit i for config telescope i, i < 32); int16 n triggered, int16
  ids, float32 trigger times (ns); int16 n with data, int16 ids; unsigned varint type mask per
  triggered telescope; float32 azimuth (rad), altitude (rad), wavefront speed (cm/ns).
- Telescope event v1 (container): header (2011), then ADC samples (2013), then the pixel list (2027) of a
  triggered telescope with trigger pixels.
- Telescope event header v4: int32 local count, global count (event number), cpu time (zero), gps
  time (zero), int16 trigger source (1); float32 readout time (ns), relative trigger time (ns);
  int32 start sample.
- ADC sums v3: int32 n pixels; int16 n gains; differential array of n pixels, one per gain, gain
  major.
- ADC samples v3: int32 n pixels; int16 n gains; int16 n samples; differential arrays of n samples,
  one per gain and pixel, gain-major.
- Tracking position v0: float32 raw azimuth, raw altitude (rad).
- Pixel list v0 (2027): int16 n pixels, then int16 pixel ids, ascending and below 32768. Identifier
  telescope id + 1000000 x code; the writer uses code 0 (the trigger pixels: the discriminators that fired
  in a majority trigger, `trigger.hpp`).
- Telescope data 1204 v0: container of the photo-electron lists of one MC event; identifier = MC event id.
- Photo-electron list 1208 v2 (written): identifier 1000 x array + telescope index, the 0-based position of the
  telescope in the array (array 0). Entries: int32 npe (primary photo-electrons), int32 n pixels (camera), int16
  flags 0, int32 non-empty count, then per non-empty pixel (ascending): int16 pixel id, int32 count, count float32
  times (ns, sorted). Unverified: the reader of this repository takes the telescope id as index + 1 (the usual
  numbering); the identifier of a sim_telarray file uses the index (checked on the reference file with
  pyeventio: identifiers 0 to 12 for 13 telescopes).

Identifiers and flags. ADC flags (`io_hess.c`): zero-suppression mode bits
0-4 (0, none), data reduction bits 5-9 (0, none), list-known bit 10 (0), telescope id from bit 12.
Tracking ident: telescope id in bits 0-7, raw-known flag 0x100, corrected-known 0x200, id bits 8-13
from bit 24 (`io_hess.c`); the writer rejects ids above 255. Trigger type mask:
`teltrg_type_mask` (see Units).

## Units and conventions

- Positions in m. Telescope positions are in the hessio frame: x towards north, y towards west, z up
  (`io_hess.h`). The caller supplies positions in that frame; the writer does not rotate
  them. Pixels in the C frame. Focal length in m, pixel size and pixel area in m and m^2. The
  The file is in m as hessio's struct comments say (`io_hess.h`).
- Times in ns, in the frames of the events (`docs/camera/architecture.md`, timing conventions):
  - Readout time (2011) is the photon-frame start of the readout window: the time origin t0 of
    the telescope event plus the readout start on the trace grid. The clock offset of the array is
    zero, so this is the same frame as the central times before the sim_telarray time correction.
  - Relative trigger time (2011) is the local trigger time minus the readout start, both in the
    trace frame. The local trigger time in the photon frame is therefore readout time - t0 +
    relative trigger time.
  - Start sample (2011) is the readout start in samples from the trace grid origin.
  - Central trigger times (2009) are the central times of the triggered telescopes relative to the
    earliest triggered telescope of the array event, which is at 0 ns. A central time is t0 +
    local trigger time + telescope delay + the wavefront term (s . r) / c, with s from the pointing
    of the stream (`docs/camera/array-trigger.md`).
- Angles in rad: run direction (`io_hess.h`), central event azimuth and altitude (`io_hess.h`), tracking positions (`io_hess.h`), tracking setup (`io_hess.h`). The
  altitude is pi/2 minus the zenith distance. Wavefront speed in cm/ns (`ls_comp`, `io_hess.h`); the writer multiplies the config's m/ns by 100.
- Start sample (`start_readout`, `io_hess.h`): index of the readout start on the trace grid,
  from the model's trace start and sampling rate.
- Pixel shape codes (hessio convention): 0 circle,
  1 hexagon with flat sides towards +-x, 2 square, 3 hexagon with flat sides towards +-y. The model's
  hexagon at rotation 0 has vertices on the x axis (flat sides towards +-y,
  `docs/camera/model.md`), so it is code 3. The flat-to-flat width of a hexagon is the model's pixel size; the
  hexagon area is (size / 2)^2 * 6 / sqrt(3), as the hessio converter computes it.
- ADC sums are the raw sums of the samples per gain and pixel, pedestal included. The sim_telarray
  convention (EventIO interop) sums the FADC counts over the summing window and subtracts the pedestal only
  for the significance test. This writer integrates all samples and does
  not clip the sum at the maximum sum (`fadc_max_sum`), which is not in the model.
- Trigger type masks (`teltrg_type_mask`, `io_hess.h`): bit 0 (mostly analog) majority,
  bit 1 analog sum, bit 2 digital sum, bit 3 digital majority; bits 8-10 are modifiers (long event,
  mono). The writer's `TelescopeSummary::trigger_bits` is passed through, so an analog-sum trigger
  is written as 2. Bits 4-7 (reserved, they would need version 4 of the central event) and bits
  11-31 are rejected. A telescope with more than one of the bits 0-3 needs per-type times, which are
  not written.
- Run type -1 is an MC run (`io_hess.h`). Tracking mode 0 is azimuth and altitude; reverse
  flag 0 is normal tracking (`io_hess.h`).

## Fields set to zero or a neutral value

Each zero below is a value the file states about the simulation, or a field hessio does not need for
event analysis. None is a physics default of the camera.

- Run header: field-of-view offset (on axis), convergence depth 0 (parallel viewing; hessio:
  "typically 0 for parallel viewing", `io_hess.h`), convergence reference position (not used
  for parallel viewing), minimum telescope trigger count (not given: the array decision has no such
  count), duration (not given).
- Telescope event header: cpu and gps times (not known in the simulation), trigger source 1
  (internal, `io_hess.h`).
- Central event: cpu and gps times (zero, not known).
- Camera organisation: card, chip, channel and sector counts (the model has no electronics mapping).
- Pixel settings: setup id and trigger mode (always zero in hessio, `io_hess.h`), minimum
  pixel multiplicity (not modelled), HV DAC values (hardware settings the model does not have),
  drawer entries (per-drawer values not filled: `io_hess.h`, zero means not filled).
- Camera software settings: data reduction mode 0 (no data reduction) and zero suppression mode 0
  (no zero suppression), both verified against the hessio writer, which is what
  this file contains. The dynamic trigger, HV and pedestal modes, their thresholds and periods, and
  the unbiased scale have no definition in hessio at this revision, so they are written as zero and
  not verified against a sim_telarray file.
- Pointing correction: function type 0 with no parameters is "none" (`io_hess.c`).
- Tracking setup: drive types 0 ("0 for now", `io_hess.h`). The block is not needed for event
  analysis (`io_hess.h`). Zero points 0 (no offset), signs +1 (the simulation's axes; a real
  drive convention must be given by the caller, and only +1 or -1 is accepted), resolution, range
  and park position not given (0).
- Disabled pixels: no trigger-only mask in the model, so none is listed.

## Rejected, not dropped

The writer throws `std::invalid_argument` instead of writing an incomplete file for:

- telescope ids above 32767 (int16 lists), above 255 for tracking positions, and above 65535 for
  telescope events;
- a readout for a telescope the decision does not read out, a missing readout for a read-out
  telescope, and a readout whose sample count does not match the model;
- a telescope with more than one of the trigger type bits 0-3 set, and reserved trigger bits;
- a tracking sign other than +1 or -1, and a sampling rate that is not positive.

## Verification

Native tests decode the writer's bytes with independent decoders of the encodings and compare every
object with the values it was written from: variable-length and differential encodings at their
length boundaries, all description objects, central events, telescope containers, ADC sums and
samples, tracking positions, a rotated camera, the empty event and each rejected input. Hand-built
byte layouts cover the optional objects the writer does not produce. Python tests write a file from
known inputs and read it back, check that `obdeect camera run --eventio` equals the npz samples,
and compare Monte Carlo photo-electron sums with values computed from the stream, the QE table and
the filter cover. `test_pyeventio_cross_check` reads a written file with pyeventio; it is skipped
when pyeventio is not importable.

(references)=
## References

hessio, revision `604578331f4696703001e4af3b95a19cdcaa3852`
(`https://gitlab.cta-observatory.org/cta-computing/dpps/simpipe/simulation_software/hessio`).
Paths are relative to the repository:

- `hess/io_hess.c`: the writers and readers of the objects (`write_simtel_runheader`,
  `write_simtel_mcrunheader`, `write_simtel_camsettings`, `write_simtel_camorgan`,
  `write_simtel_pixelset`, `write_simtel_pixeldis`, `write_simtel_camsoftset`,
  `write_simtel_trackset`, `write_simtel_pointingcor` with `print_simtel_pointingcor` for the
  "none" case, `write_simtel_centralevent`, `write_simtel_trackevent`, `write_simtel_televt_head`,
  `write_simtel_teladc_sums` with `put_adcsum_differential`, `write_simtel_teladc_samples`,
  `write_simtel_televent`, `write_simtel_event`, `put_time_blob`).
- `hess/io_hess.h`: object types (`IO_TYPE_SIMTEL_BASE` 2000), run header, camera settings, pixel
  setting, disabled pixels, software settings, tracking setup, pointing correction, telescope event
  header, central event, tracking event, trigger type mask (`H_MAX_TRG_TYPES`).
- `eventio_basic/eventio.c`: the `put_*` primitives (`put_scount`, `put_scount32`, `put_count32`,
  `put_count`, and the others used by the writers).
- `hess/reconstruct.c`, `hess/rec_tools.c`, `hess/camera_image.c` (`cam_rot`).
- pyeventio 2.1.1 (`eventio/simtel/simtelfile.py`, `objects.py`, `pixelset.py`): the header loop
  needs the seven description blocks per telescope, and the parsers `PixelSettings` (version 1),
  `DisabledPixels`, `CameraSoftwareSettings`, `PointingCorrection`, `DriveSettings`,
  `TrackingPosition` and `CameraOrganization` v1.

## Object layouts read

Layouts as the reader decodes them; each line names the hessio writer and reader (`hess/io_hess.c`
unless stated; `corsika/io_simtel.c` for 1208). Counts are signed or unsigned varints where the
writer uses `put_scount32` or `put_count32` (`eventio_basic/eventio.c`).

- Camera settings v4 and v5 (`write_simtel_camsettings`): v5 carries the effective focal length after
  the focal length. Common shape (flag 1): one shape code, one area, one size (the individual case
  and the common one).
- Camera organisation v1 (`write_simtel_camorgan`): per pixel int16 count, int16 sector ids; then
  `n_sectors` entries of uint8 type, float32 threshold, float32 pixel threshold. Per-pixel lists are
  written before the entries.
- Pixel settings v1 and v3 (`write_simtel_pixelset`): drawer counts int32 (written twice), threshold
  DAC int32 per drawer, ADC start and count int16 per drawer (`put_vector_of_int`). v2 adds scount
  nref, scount length, float32 step and sfloat (IEEE half, `dbl_from_sfloat`) reference samples; v3
  adds an int32 sum offset.
- Central event v2 (`write_simtel_centralevent`, read only): the v3 layout without the wavefront
  trailer (azimuth, altitude, speed); hessio reads the trailer of v2 as zero.
- Calibration event 2028 v0 (`write_simtel_calib_event`, read only; see "Calibration events (2028)"):
  identifier = calibration type; payload = one array event 2010 v0.
- Central event v3 (`write_simtel_centralevent`): masks (`put_count32`) for all triggered telescopes
  first; then, for each telescope with more than one of bits 0-3, one float32 per set bit. The
  version 3 reader moves mask bits 4-7 to 8-11. Wavefront: float32 az, alt, speed.
- Telescope event header v4 (`write_simtel_televt_head`): trigger word int16: source in the low byte,
  bit 8 trigger-sector list (scount32 count and ids; with bit 10, one float32 per sector), bit 9
  physical-address list; then float32 readout time, float32 relative trigger time, int32 start sample.
- Photo-electron list 1208, v2 and v3 (`write_photo_electrons`, `corsika/io_simtel.c`): identifier
  1000 array + (telescope id - 1) (reader case IO_TYPE_MC_PE in `hess/io_hess.c`, `tel_id = itel_pe + 1`).
  Entries: int32 npe, int32 pixels, int16 flags (v2+), int32 non-empty count, then per pixel int16 (v2)
  or varint (v3) index, int32 count, float32 times, float32 amplitudes if flags bit 0; if flags bit 2 a
  photon-count section. The reader checks the per-pixel counts against npe.
- Photo-electron sum 2026 v2 (`write_simtel_mc_pe_sum`): shower int32, telescopes int32, int32 per
  telescope: npe and pixels; for telescopes with both positive: int16 count, int16 pixel indices,
  int32 counts; then five float32 vectors per telescope (photons, atm, atm 3-6, atm qe, atm 400).
- Telescope data 1204: container with the 1208 objects of one event (SIMTEL base types in
  `io_hess.h`, `corsika/mc_tel.h` for IO_TYPE_MC_PE = 1208).
- Telescope event header and the other types unchanged from the writer section.

## Limitations

- Only the camera settings have been compared with a sim_telarray file; the other objects are
  checked against the hessio writers and the test decoders (see Verification).
- The focal lengths are the model's `optics` section when it is given (flen = focal_length,
  eff_flen = effective_focal_length, or the focal length when that is 0). Without it the focal length
  must be given by the caller, and the effective focal length equals the focal length.
- Camera settings version 6 (separate x and y effective focal lengths and their displacements) is not
  read; trigger-sector and physical-address lists, per-type times and the other versions listed under
  Reader are read as documented there.
- The telescope frame (x north, y west) and the trigger-type bits are the caller's responsibility;
  the writer does not convert them.
- ADC sums are not written (sum-mode cameras only; none in the models), so the sum and the sum clipping
  are not relevant here. Sample overflow flags are not written.
- Pixel lists: only code 0 (trigger pixels). The photo-electron times of 1208 are unverified (see
  "Photo-electron lists").
- The photo-electron sum fields `photons_atm`, `photons_atm_3_6` and `photons_atm_400` are zero (see
  "MC blocks"); `photons_atm_qe` is approximate.
- Tracking positions are written for telescope ids below 256 only (hessio's id bits allow more).
- The per-type trigger times and the version-4 central event (more than four trigger types) are not
  written.

## Command line

`obdeect camera run [MODEL] STREAM --seed N --output OUT.npz --eventio OUT.simtel [--focal-length M]
[--telescope-model ID=FILE ...]` writes the read-out telescope events of the stream as EventIO.
`MODEL` is the camera model of the telescopes without a `--telescope-model` entry; repeat
`--telescope-model ID=FILE` for each telescope of a mixed array (one camera model per telescope).
At least one of the two is required. The file holds the run header, the camera and telescope
descriptions of each telescope and one array event per stream event with a triggered telescope (as
sim_telarray; a stream event without one writes its MC blocks only). A reuse of a shower (array index
> 0) is its own array event with its own event number, as in sim_telarray; the MC shower block (2020)
is written once per shower, with its first event. Event numbers are 100 x shower number + array index,
so the written array events have gaps where no telescope triggered or no event was written. Positions come from
the telescope records of the stream (`x_m`, `y_m`, `z_m`, ground frame) and the pointing is the telescope pointing (`--pointing-zenith-deg`/`--pointing-azimuth-deg`, the
array configuration or the run keys `telescope_pointing_*`; one pointing for all events). The shower
direction of the event records is not used.
`--array-config JSON` (format in [array trigger](array-trigger.md)) replaces them and sets the array
decision (`decide_array`). Without `--array-config` every telescope gets its own group, so each
triggered telescope is read out. The focal
lengths come from the model's `optics` section; without it `--focal-length M` is required, and it
must agree with the section when both are given. Pedestal events and
forced readouts are not written. The pixel positions and ADC samples of the file equal the npz
output of the same run (test_cli, read with `obdeect.camera.eventio.read`).

`--metadata FILE.json` (with `--eventio`) writes the simulation metadata as sim_telarray history
(object 75): `{"global": {key: value}, "telescopes": {telescope id: {key: value}}}`, with exactly
these two sections. Values are written as text; null values are left out. Telescope ids are 0 to
32767 (the EventIO small-id range), so none is the global identifier -1. The global values come
first, with identifier -1, then one block per telescope in ascending id order.
