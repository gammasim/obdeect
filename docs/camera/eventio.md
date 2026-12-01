# EventIO instrument output

The camera component writes EventIO objects in the hessio layout for selected events: run header, per
telescope the description blocks, and per array event the central event, the telescope events
(header, ADC sums, ADC samples) of the read-out telescopes, and their tracking positions. The writer
is `src/camera/cpp/include/obdeect/camera/eventio_output.hpp`. It is a pure function of its inputs
(`CameraModel`, `TelescopeReadout` from `readout()`, `TelescopeSummary`, `ArrayTriggerConfig`,
`ArrayDecision`, `RunInfo`, `TrackingSetup`) and writes to a `std::ostream`. Framing (sync tag, item
header, extended length, containers) comes from the stream component's `obdeect/stream/eventio.hpp`.
The EventIO code is this project's own; hessio is the reference for the layouts.

Status: development. Every object written here was checked against the hessio writers at the pinned
revision (see References). The native reader (next section) reads the output back, and the
pyeventio `SimTelFile` reader, used as an external cross-check, reads it too. The writer's files
have not been compared at the object level with a reference output file; the reader was run on one (see Reader).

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
ADC sums 2012 v3; ADC samples 2013 v3; tracking position 2100+id v0; telescope data 1204 v0 with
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
lists) are skipped and counted in `skipped`. The native writer `write_calibration_event`
(`eventio_output.hpp`) writes the container from the same inputs as `write_array_event`; the CLI does
not write calibration events (see Command line). A test writes a calibration event by the writer, compares
its bytes with the bytes built by hand from the layout above, and reads it back; another test reads a
type-0 and a type-3 event and a 2028 of an unsupported version (rejected, or counted with
`skip_unsupported`).

Reference check (not a test fixture): see "Calibration events in reference runs" below.

Checked on a reference EventIO file (LSTN-01, not a test fixture; provenance in the project notes;
200 events,
one telescope, 1,855 pixels, two gains, 40 samples, camera rotation 0.19011872 rad, 474 trigger
sectors, 265 drawers). Every object of the description block of the telescope and of the 200 array
events decodes without `skip_unsupported`: 2000 v2, 2002 v5, 2003 v1 (474 sectors), 2004 v3 (265
drawers, 2 reference shapes of 1640 samples, sum offset 9), 2005, 2006, 2007, 2008, 2009 v3 (single
trigger type, no per-type times), 2010, 2200, 2011 v4 (trigger-sector list of 474 with times, readout
time -7.34 ns, start sample 28), 2013 v3 (decoded, not compared), 2101, 1204 with 1208 v2 (flags 1: amplitudes), 2026 v2.
Skipped: 2001, 2014 (200), 2020 (200), 2021 (200), 2027 (200), 2022, 2023, 2033, 1212, 1216, and
the history objects. Photo-electron counts: 9,681,644 photo-electrons in 200 events; the per-pixel
counts, pixel indices and times equal pyeventio's `SimTelFile` values for all events, exactly
(0 mismatches; times compared as float32, maximum difference 0 ns). A spot check of the first
trigger-sector times and of the camera values agrees with pyeventio's printed values; the other
objects are decoded without error (byte counts are exact, `require_payload_end`).

A second reference file (2 events with ADC sums) decodes its
2012 v3 ADC sums; they equal pyeventio's `adc_sums` for both telescopes of event 1.

## Objects written

Source references are to hessio at revision `604578331f4696703001e4af3b95a19cdcaa3852` (`hess/`, see
References). "Verified" means the field order, types, version and flags of the writer were matched
against that code.

| Object | Type, version | Identifier | Content | Source |
| --- | --- | --- | --- | --- |
| Run header | 2000, v2 | run number | run, time, MC run type (-1), tracking mode, reverse flag, direction (rad), zero fields, telescope ids and positions (m), target and observer strings | `io_hess.c`, `io_hess.h` |
| Camera settings | 2002, v5 | telescope id | pixel count, focal length (m), effective focal length (m, equal to the focal length), pixel x and y (m, rotated by -rotation), curved and parallel flags, one common shape code (3 hexagon, 2 square, 0 circle) with area and size (m, m^2), mirrors (zero) and camera rotation (cam_rot, rad) | `io_hess.c` (v5 at 956, cam_rot at 1018), `io_hess.h` |
| Camera organisation | 2003, v1 | telescope id | pixel count, drawers (module ids), gains, sectors (0), int16 card, chip, channel (zero), sector counts (zero) | `io_hess.c` |
| Pixel settings | 2004, v1 | telescope id | pixel count, zero HV DAC values, no drawer entries, time slice (ns), sum bins | `io_hess.c`, `io_hess.h` |
| Disabled pixels | 2005, v0 | telescope id | no trigger-disabled pixels, HV-disabled pixels (masked pixels of the model) | `io_hess.c`, `io_hess.h` |
| Camera software settings | 2006, v0 | telescope id | 15 int32 fields, all zero | `io_hess.c`, `io_hess.h` |
| Tracking setup | 2008, v0 | telescope id | int16 drive types, 12 float32 values (rad) | `io_hess.c`, `io_hess.h` |
| Pointing correction | 2007, v0 | telescope id | function type 0, no parameters (none) | `io_hess.c`, `io_hess.c` |
| Array event | 2010, v0 (container) | event number | central event, then telescope containers, then tracking positions | `io_hess.c`, `io_hess.c` |
| Central event | 2009, v3 | event number | cpu and gps time (zero), trigger pattern, data pattern, triggered telescopes with times (relative to the earliest triggered telescope) and trigger type masks, telescopes with data, plane wavefront compensation (rad, rad, cm/ns) | `io_hess.c`, `io_hess.h` |
| Telescope event | 2200 + id % 100 + 1000 * (id / 100) (container, v1) | event number | telescope event header, ADC sums, ADC samples | `io_hess.c`, `io_hess.c` |
| Telescope event header | 2011, v4 | telescope id | local and global counts, cpu and gps time (zero), trigger source 1 (internal), readout time (ns, photon frame), relative trigger time (ns), start sample | `io_hess.c`, `io_hess.h` |
| ADC sums | 2012, v3 | flags: telescope id << 12 | pixel count, gains; sum of the samples per gain and pixel, differential | `io_hess.c` (mode 0), `io_hess.c` |
| ADC samples | 2013, v3 | flags: telescope id << 12 | pixel count, gains, samples per pixel; all gains, differential, not zero-suppressed | `io_hess.c`, `io_hess.c` |
| Tracking position | 2100 + id % 100 + 1000 * (id / 100), v0 | telescope id, flag 0x100 | raw azimuth and altitude of the array (rad) | `io_hess.c`, `io_hess.h` |

Not written: the MC run header 2001, MC shower and event (2020, 2021), per-type trigger times,
trigger sector and physical-address lists, pixel lists, image parameters and other analysis objects.
`SimTelFile` does not require 2001 (its `mc_run_headers` list is optional), so it is left out.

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
  -rotation (x' = cos x + sin y, y' = -sin x + cos y); signed varint curved (0), parallel (1), common
  shape (1); signed varint shape code (3 for the hexagon); float32 area; float32 size (one value each
  for the common shape); int32 mirrors (0); float32 mirror area (0); float32 cam_rot (= rotation).
  Version 6 (separate x and y scales, `io_hess.c`) is not written.
- Camera organisation v1: int32 n pixels, drawers, gains, sectors (0); int16 module[n]; int16 card,
  chip, channel [n][gains] (zero); int16 sector count per pixel (0). Version 1 uses int16 (the
  varint form starts at version 2, for 32768 or more pixels or sectors; `io_hess.c`).
- Pixel settings v1: int32 setup id (0), trigger mode (0), minimum pixel multiplicity (0), n pixels;
  int32 pixel HV DAC[n] (0); int32 n drawers (0), int32 n drawers (0) (no threshold and ADC entries
  follow); float32 time slice (ns); int32 sum bins.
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
- Telescope event v1 (container): header (2011), then ADC sums (2012), then ADC samples (2013).
- Telescope event header v4: int32 local count, global count (event number), cpu time (zero), gps
  time (zero), int16 trigger source (1); float32 readout time (ns), relative trigger time (ns);
  int32 start sample.
- ADC sums v3: int32 n pixels; int16 n gains; differential array of n pixels, one per gain, gain
  major.
- ADC samples v3: int32 n pixels; int16 n gains; int16 n samples; differential arrays of n samples,
  one per gain and pixel, gain-major.
- Tracking position v0: float32 raw azimuth, raw altitude (rad).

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
    zero, so this is the same frame as the central times before the reference correction.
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
  `docs/camera/model.md`), so it is code 3. The writer wrote code 1 before this change, which is the
  hexagon turned by 30 degrees. The flat-to-flat width of a hexagon is the model's pixel size; the
  hexagon area is (size / 2)^2 * 6 / sqrt(3), as the hessio converter computes it.
- ADC sums are the raw sums of the samples per gain and pixel, pedestal included. The reference
  convention sums the FADC counts over the summing window and subtracts the pedestal only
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
  not verified against a reference file.
- Pointing correction: function type 0 with no parameters is "none" (`io_hess.c`).
- Tracking setup: drive types 0 ("0 for now", `io_hess.h`). The block is not needed for event
  analysis (`io_hess.h`). Zero points 0 (no offset), signs +1 (the simulation's axes; a real
  drive convention must be given by the caller, and only +1 or -1 is accepted), resolution, range
  and park position not given (0).
- Disabled pixels: no trigger-only mask in the model, so none is listed.

## Rejected, not dropped

The writer throws `std::invalid_argument` instead of writing an incomplete file for:

- curved focal surfaces and pixel normals other than +z, because the flat camera layout (pixels
  parallel) has no per-pixel tilt field here;
- more than 32 telescopes in an array event (trigger pattern bits);
- telescope ids above 32767 (int16 lists), above 255 for tracking positions, and above 65535 for
  telescope events;
- a readout for a telescope the decision does not read out, a missing readout for a read-out
  telescope, and a readout whose sample count does not match the model;
- a telescope with more than one of the trigger type bits 0-3 set, and reserved trigger bits;
- a tracking sign other than +1 or -1, and a sampling rate that is not positive.

## Verification

Native test `obdeect_camera_test_eventio_output` (ctest `camera_eventio_output`) writes the two
events and decodes the bytes in the test, with the test's own readers of the encodings:

- varint and differential encodings at the length boundaries;
- run header (run type, direction, ids, positions, strings);
- camera settings and camera organisation;
- pixel settings, disabled pixels (with a masked pixel), software settings, tracking setup (with
  non-default values in the field order of hessio) and pointing correction;
- central event with trigger times, masks (analog sum = 2), tracking angles in rad and the wavefront
  speed;
- telescope containers (version 1), headers, ADC sums before ADC samples, and the sample and sum
  values;
- the empty event and the rejected inputs above (curved surface, a readout length mismatch, two
  trigger types, reserved trigger bits, a missing readout, a bad tracking sign);
- a rotated camera (pixel rotation 0.19 rad): positions R(-rotation) times the model's, cam_rot equal
  to the rotation, shape code 3, effective focal length equal to the focal length.

Hand-built layouts (`test_eventio_output.cpp`, bytes written from the hessio writers): the central
event with per-type times (two type bits give two times; the v3 bit 0x10 moves to 0x100), the
telescope event header with a trigger-sector list, per-sector times and a physical address, pixel
settings v3 (drawers, reference shapes in IEEE half precision, sum offset), photo-electron lists 1208
v2 and v3 (flags, amplitudes, photons, the variable-length pixel index), the photo-electron sum 2026,
a camera organisation with a sector table (and its rejection without the table), and the rejection
of a photo-electron list whose counts do not add up.

The reader decodes the bytes of the writer and the test compares every object with the values it
was written from: run header, camera settings, organisation, pixel settings, disabled pixels (with
a masked pixel), software settings, drive settings (non-default values), pointing correction,
central events, telescope headers, ADC samples and sums, tracking positions, and the empty event.
It also checks the reader's rules: unknown types skipped, unknown versions and unsupported layouts
rejected or counted, trailing bytes rejected. The test runs the real camera path (photons,
`local_trigger()`, `readout()`, `decide()`).

Python `src/camera/python/tests/test_eventio_output.py` writes a file with `EventioWriter` from
known inputs and reads it with `eventio.read`; `test_cli.py` checks that `obdeect camera run
--eventio` output equals the npz samples and the model's pixel positions. Both need no external
tool.

Optional cross-check: `test_pyeventio_cross_check` reads the same file with pyeventio's
`SimTelFile`. pyeventio is an external reference, not a dependency: the test is skipped when it is
not importable, also under `OBDEECT_REQUIRE_TOOLS=1`.

## Changes in this slice

Checked against hessio at the pinned revision; these differed and were corrected:

- Central event azimuth and altitude, and tracking positions: degrees written, hessio uses rad
  (`io_hess.h`). Now rad.
- Trigger type mask: the analog sum was written as 1 (majority in hessio); it is 2
  (`io_hess.h`).
- Telescope event: container version 0 written, hessio writes 1 (`io_hess.c`); ADC samples were
  written before ADC sums, hessio writes sums first (`io_hess.c`).
- Run header: run type 0 written, hessio's MC run is -1 (`io_hess.h`); the tracking
  direction is written from the caller (`io_hess.h`) instead of zero.

Verified without change: run header v2 field order and types, camera settings v4 and v5 (including the
varint flags and areas), camera organisation v1 (int16), central event v3 fields (the time blobs,
int16 lists, float32 trigger times, the varint masks), telescope event header v4, ADC sums and
samples v3 (flags, int32 and int16 counts, differential encoding), tracking position ident and
layout, and the array event container.

Changes in the reader and the rotated-camera writer (checked against the LSTN-01 reference file):

- Camera settings: version 5 is written (with the effective focal length equal to the focal length)
  and a rotated camera is written as the hessio layout stores it (rotated positions, cam_rot). Before, a
  non-zero pixel rotation was rejected.
- Hexagons are written with shape code 3, not 1 (the orientation of the model's hexagon).
- Camera organisation sector tables, pixel settings v3, telescope event headers with trigger-sector
  lists, per-type central event times, photo-electron lists and sums are read (and checked against
  that file where it has them).

## References

hessio at revision `604578331f4696703001e4af3b95a19cdcaa3852` (public repository
`https://gitlab.cta-observatory.org/cta-computing/dpps/simpipe/simulation_software/hessio`; the
read-only clone used here is kept outside the project). Paths are relative to the clone:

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

Numbers and line references of the comparisons are kept in the project notes, not here.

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
  The 36-byte 2026 of the reference file (no pixel lists) matches.
- Telescope data 1204: container with the 1208 objects of one event (SIMTEL base types in
  `io_hess.h`, `corsika/mc_tel.h` for IO_TYPE_MC_PE = 1208).
- Telescope event header and the other types unchanged from the writer section.

## Calibration events in reference runs

Three simulated files of the reference runs were read with `eventio.read` and compared with pyeventio
2.2.0 (`SimTelFile`, reference only; not a test fixture, and not a dependency). Each file has 200
calibration events of one telescope, read out by the calibration run; the telescope events have ADC
samples only (the runs did not request ADC sums, so `adc_sums` is None, as in pyeventio).

| File | Calibration type | Telescope, shape (gains, pixels, samples) | Samples equal (events) | Headers equal (events) | Per-pixel mean and RMS, max difference | Median per-pixel mean, RMS (ADC), gain 0 / gain 1 |
| --- | --- | --- | ---: | ---: | --- | --- |
| MSTN-02, pedestal, lid open, NSB on | 1 | 1, (2, 1855, 60) | 200 of 200 | 200 of 200 | 0.0 | 250.03 / 14.53; 250.03 / 3.75 |
| MSTS-02, pedestal, lid open, NSB on | 1 | 1, (1, 1764, 24) | 200 of 200 | 200 of 200 | 0.0 | 243.74 / 17.74 |
| LSTN-01, dark, lid closed | 0 | 1, (2, 1855, 40) | 200 of 200 | 200 of 200 | 0.0 | 399.98 / 6.72; 399.98 / 5.72 |

The samples are the uint16 ADC values of the file; the header fields compared are the local and global
counts, the trigger source, the readout time, the relative trigger time and the start sample. The
per-pixel statistics are the mean and the RMS over events and samples of each pixel and gain. The
LSTN-01 file also holds 5 ordinary array events. Skipped objects of the MSTN-02 file: 2001 (1), 2020
(200), 2021 (200), 2027 (200), 2022 (1), 2023 (1), 2033 (1), 1212 (1), 1216 (1), 70 (1), 75 (2), 100
(1); the calibration events are read, not skipped.

## Limits and open items

- The writer is compared with a reference file at the camera-settings level only (LSTN-01, below):
  positions to float precision, shape code, cam_rot, areas and sizes equal. The other objects are not
  compared with the writer's output at the object level; pyeventio is an independent reader, not a
  parity test.
- The focal lengths are the model's `optics` section when it is given (flen = focal_length,
  eff_flen = effective_focal_length, or the focal length when that is 0). Without it the focal length
  must be given by the caller. Models without `optics` write the focal length as the effective one, as
  before. For LSTN-01 the exported model gives 28.0 m and 29.237 m, as the reference file stores them.
- Camera settings version 6 (separate x and y effective focal lengths and their displacements) is not
  read; trigger-sector and physical-address lists, per-type times and the other versions listed under
  Reader are read as documented there.
- Writer for LSTN-01 against the reference file (`obdeect.camera.eventio.read` of a file written with
  `EventioWriter` from the model `LSTN-01-7.0.0`): pixel positions equal to 3e-17 m, shape code 3 in
  both, cam_rot 0.19011872 rad in both, pixel areas exact, pixel sizes 0.049 m in both.
- The telescope frame (x north, y west) and the trigger-type bits are the caller's responsibility;
  the writer does not convert them. The `TelescopeSummary::trigger_bits` documentation in
  `array_trigger.hpp` and the `simulate.py` docstring still describe the bits without the hessio
  meaning and should be updated with the hessio bit values.
- ADC sums are not clipped at `fadc_max_sum`, and sample overflow flags are not written.
- No MC run header, MC shower or event objects: `SimTelFile` returns the events as calibration
  events.
- Tracking positions are written for telescope ids below 256 only (hessio's id bits allow more).
- The per-type trigger times and the version-4 central event (more than four trigger types) are not
  written.

## Command line

`obdeect camera run MODEL STREAM --seed N --output OUT.npz --eventio OUT.simtel [--focal-length M]`
writes the read-out telescope events of the stream (array index 0) as EventIO. The file holds the
run header, the camera and telescope descriptions of each telescope and one array event per stream
event. Positions come from the telescope records of the stream (`x_m`, `y_m`, `z_m`, ground frame)
and the pointing is the telescope pointing (`--pointing-zenith-deg`/`--pointing-azimuth-deg`, the
array configuration or the run keys `telescope_pointing_*`; one pointing for all events). The shower
direction of the event records is not used.
`--array-config JSON` (format in [array trigger](array-trigger.md)) replaces them and sets the array
decision (`decide_array`). Without `--array-config` every telescope gets its own group, so each
triggered telescope is read out. The focal
lengths come from the model's `optics` section; without it `--focal-length M` is required, and it
must agree with the section when both are given. Pedestal events and
forced readouts are not written. The pixel positions and ADC samples of the file equal the npz
output of the same run (test_cli, read with `obdeect.camera.eventio.read`).
