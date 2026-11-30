# EventIO instrument output

The camera component writes sim_telarray-style EventIO objects for selected events: run header, per
telescope the description blocks, and per array event the central event, the telescope events
(header, ADC sums, ADC samples) of the read-out telescopes, and their tracking positions. The writer
is `src/camera/cpp/include/obdeect/camera/eventio_output.hpp`. It is a pure function of its inputs
(`CameraModel`, `TelescopeReadout` from `readout()`, `TelescopeSummary`, `ArrayTriggerConfig`,
`ArrayDecision`, `RunInfo`, `TrackingSetup`) and writes to a `std::ostream`. Framing (sync tag, item
header, extended length, containers) comes from the stream component's `obdeect/stream/eventio.hpp`.
The EventIO code is this project's own; sim_telarray and hessio are the reference.

Status: development. Every object written here was checked against the hessio writers at the pinned
revision (see References). The native reader (next section) reads the output back, and the
pyeventio `SimTelFile` reader, used as an external cross-check, reads it too. The writer's files
have not been compared with a sim_telarray output file; the reader was run on one (see Reader).

## Reader

The reader is `src/camera/cpp/include/obdeect/camera/eventio_input.hpp` (C++, standard library
only). It reuses the stream component's framing: `EventioReader`, `parse_item_header`, `ByteReader`
and `require_payload_end` from `obdeect/stream/eventio.hpp`. The EventIO varint and the payload
decoders are in the camera reader. Python: `obdeect.camera.eventio.read(path)` returns a dictionary
with the run header (`run`), per telescope the description blocks (`telescopes`: `camera` with pixel
x, y, size, area and shape, `organisation`, `pixel_settings`, `disabled_pixels`,
`software_settings`, `drive_settings`, `pointing_correction`), and the array events (`events`:
`central`, `telescopes` with `header`, `adc_sums` (gains, pixels) and `adc_samples` (gains, pixels,
samples) as NumPy arrays, and `tracking`). Keys and units are described in the module docstring of
`src/camera/python/obdeect/camera/eventio.py`.

Rules:

- A top-level object or sub-object of a type that is not read (sim_telarray's MC objects 2001,
  2020, 2021, 2014, ...) is skipped and counted in `skipped`.
- An object of a read type with a version that is not read is rejected (RuntimeError). So is an
  object whose layout the reader does not decode: a camera organisation with sectors, pixel
  settings with per-drawer entries, a curved focal surface or tilted pixels, zero-suppressed or
  reduced ADC data, a telescope event header with trigger-sector or physical-address lists (bits
  8-10 of the trigger-source word), pointing corrections other than none.
- With `skip_unsupported=True` such objects are skipped and counted in `unsupported` (type,
  version) instead. Payloads that do not match their layout (counts beyond the payload, trailing
  bytes, a header whose telescope differs from its container) are always errors.
- Files with more than one run header are rejected.

Reading a sim_telarray output file (reference only, not a test fixture): the sim_telarray build of
the mode-3 comparison (`sim_telarray` `b8f2494`, 200 events, one telescope LSTN-01 with 1,855 pixels
and two gains) decodes the run header (2000 v2), the central events (2009 v3), the ADC samples
(2013 v3) and the tracking positions (2101 v0), and the description blocks 2003 v1 with sectors
is skipped (unsupported layout), 2002 v5, 2004 v3 and 2011 v4 with trigger-sector lists are
unsupported versions or layouts. The ADC samples of the first 10 events are identical to the
pyeventio `SimTelFile` reading. Objects of other types (MC run header, shower and event objects,
2014, 2026, 1204) are skipped. Without `skip_unsupported` the file is rejected at 2002 v5.

## Objects written

Source references are to hessio at revision `604578331f4696703001e4af3b95a19cdcaa3852` (`hess/`, see
References). "Verified" means the field order, types, version and flags of the writer were matched
against that code.

| Object | Type, version | Identifier | Content | Source |
| --- | --- | --- | --- | --- |
| Run header | 2000, v2 | run number | run, time, MC run type (-1), tracking mode, reverse flag, direction (rad), zero fields, telescope ids and positions (m), target and observer strings | `io_hess.c:219-270`, `io_hess.h:660-700` |
| Camera settings | 2002, v4 | telescope id | pixel count, focal length (m), pixel x and y (m), curved and parallel flags, shape codes, pixel areas and sizes (m, m^2), mirrors and camera rotation (zero) | `io_hess.c:943-1020`, `io_hess.h:786-814` |
| Camera organisation | 2003, v1 | telescope id | pixel count, drawers (module ids), gains, sectors (0), int16 card, chip, channel (zero), sector counts (zero) | `io_hess.c:1382-1423` |
| Pixel settings | 2004, v1 | telescope id | pixel count, zero HV DAC values, no drawer entries, time slice (ns), sum bins | `io_hess.c:1822-1870`, `io_hess.h:843-870` |
| Disabled pixels | 2005, v0 | telescope id | no trigger-disabled pixels, HV-disabled pixels (masked pixels of the model) | `io_hess.c:2152-2170`, `io_hess.h:871-886` |
| Camera software settings | 2006, v0 | telescope id | 15 int32 fields, all zero | `io_hess.c:2292-2320`, `io_hess.h:887-912` |
| Tracking setup | 2008, v0 | telescope id | int16 drive types, 12 float32 values (rad) | `io_hess.c:2387-2415`, `io_hess.h:915-942` |
| Pointing correction | 2007, v0 | telescope id | function type 0, no parameters (none) | `io_hess.c:2531-2550`, `io_hess.c:2622` |
| Array event | 2010, v0 (container) | event number | central event, then telescope containers, then tracking positions | `io_hess.c:8176-8185`, `io_hess.c:8246-8248` |
| Central event | 2009, v3 | event number | cpu and gps time (zero), trigger pattern, data pattern, triggered telescopes with times and trigger type masks, telescopes with data, plane wavefront compensation (rad, rad, cm/ns) | `io_hess.c:2639-2735`, `io_hess.h:1200-1245` |
| Telescope event | 2200 + id % 100 + 1000 * (id / 100) (container, v1) | event number | telescope event header, ADC sums, ADC samples | `io_hess.c:7341-7357`, `io_hess.c:7405-7406` |
| Telescope event header | 2011, v4 | telescope id | local and global counts, cpu and gps time (zero), trigger source 1 (internal), readout time (ns), relative trigger time (ns), start sample | `io_hess.c:3264-3334`, `io_hess.h:1168-1182` |
| ADC sums | 2012, v3 | flags: telescope id << 12 | pixel count, gains; sum of the samples per gain and pixel, differential | `io_hess.c:3646-3815` (mode 0), `io_hess.c:3575-3590` |
| ADC samples | 2013, v3 | flags: telescope id << 12 | pixel count, gains, samples per pixel; all gains, differential, not zero-suppressed | `io_hess.c:5029-5052`, `io_hess.c:5191-5195` |
| Tracking position | 2100 + id % 100 + 1000 * (id / 100), v0 | telescope id, flag 0x100 | raw azimuth and altitude of the array (rad) | `io_hess.c:3115-3133`, `io_hess.h:1252-1263` |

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
the previous element (the first to 0), as `put_adcsum_differential` (`io_hess.c:3575`) and
`put_adcsample_differential` do.

- Run header v2: int32 run, time, run type (-1), tracking mode (0), reverse flag (0); float32
  direction (azimuth, altitude, rad), field-of-view offset (2, zero), convergence depth (zero),
  convergence reference position (2, zero); int32 n telescopes; int16 telescope ids; float32
  telescope positions (x, y, z per telescope); int32 minimum telescope trigger count (0), duration
  (0); string target; string observer.
- Camera settings v4: int32 n pixels; float32 focal length; float32 pixel x[n]; float32 pixel y[n];
  signed varint curved (0), parallel (1), common shape (0); signed varint shape code[n]; float32
  area[n]; float32 size[n]; int32 mirrors (0); float32 mirror area (0); float32 camera rotation (0).
- Camera organisation v1: int32 n pixels, drawers, gains, sectors (0); int16 module[n]; int16 card,
  chip, channel [n][gains] (zero); int16 sector count per pixel (0). Version 1 uses int16 (the
  varint form starts at version 2, for 32768 or more pixels or sectors; `io_hess.c:1402`).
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

Identifiers and flags. ADC flags (`io_hess.c:3741-3751`, `5072-5079`): zero-suppression mode bits
0-4 (0, none), data reduction bits 5-9 (0, none), list-known bit 10 (0), telescope id from bit 12.
Tracking ident: telescope id in bits 0-7, raw-known flag 0x100, corrected-known 0x200, id bits 8-13
from bit 24 (`io_hess.c:3125`); the writer rejects ids above 255. Trigger type mask:
`teltrg_type_mask` (see Units).

## Units and conventions

- Positions in m. Telescope positions are in the hessio frame: x towards north, y towards west, z up
  (`io_hess.h:692-694`). The caller supplies positions in that frame; the writer does not rotate
  them. Pixels in the C frame. Focal length in m, pixel size and pixel area in m and m^2. The
  sim_telarray checkout stores cm and converts to m in `sim_conv2hess.c:1691, 2049-2056`, so the
  file is in m as hessio's struct comments say (`io_hess.h:790-807`).
- Times in ns. Readout time is the start of the readout window on the camera model's time base
  (hessio: "+ array-wide arbitrary offset", `io_hess.h:1177`); relative trigger time is the trigger
  time minus the readout start (`io_hess.h:1178`). Central trigger times are the array-decision
  central times, after the nominal-delay correction (`io_hess.h:1218`).
- Angles in rad: run direction (`io_hess.h:675`), central event azimuth and altitude (`io_hess.h:
  1243-1244`), tracking positions (`io_hess.h:1255-1256`), tracking setup (`io_hess.h:915`). The
  altitude is pi/2 minus the zenith distance. Wavefront speed in cm/ns (`ls_comp`, `io_hess.h:
  1245`); the writer multiplies the config's m/ns by 100.
- Start sample (`start_readout`, `io_hess.h:1176`): index of the readout start on the trace grid,
  from the model's trace start and sampling rate.
- Pixel shape codes: 0 circle, 1 hexagon, 2 square (`io_hess.h:797`; the codes of
  `sim_conv2hess.c:1987-2004`). The flat-to-flat width of a hexagon is the model's pixel size; the
  hexagon area is (size / 2)^2 * 6 / sqrt(3), as `sim_conv2hess.c:2002-2004` computes it.
- ADC sums are the raw sums of the samples per gain and pixel, pedestal included. sim_telarray sums
  the FADC counts over the summing window (`sim_signal.c:4290-4317`) and subtracts the pedestal only
  for the significance test (`sim_conv2hess.c:4038`). This writer integrates all samples and does
  not clip the sum at `fadc_max_sum` (`sim_signal.c:4317-4318`), which is not in the model.
- Trigger type masks (`teltrg_type_mask`, `io_hess.h:1222-1231`): bit 0 (mostly analog) majority,
  bit 1 analog sum, bit 2 digital sum, bit 3 digital majority; bits 8-10 are modifiers (long event,
  mono). The writer's `TelescopeSummary::trigger_bits` is passed through, so an analog-sum trigger
  is written as 2. Bits 4-7 (reserved, they would need version 4 of the central event) and bits
  11-31 are rejected. A telescope with more than one of the bits 0-3 needs per-type times, which are
  not written.
- Run type -1 is an MC run (`io_hess.h:663-667`). Tracking mode 0 is azimuth and altitude; reverse
  flag 0 is normal tracking (`io_hess.h:671-674`).

## Fields set to zero or a neutral value

Each zero below is a value the file states about the simulation, or a field hessio does not need for
event analysis. None is a physics default of the camera.

- Run header: field-of-view offset (on axis), convergence depth 0 (parallel viewing; hessio:
  "typically 0 for parallel viewing", `io_hess.h:682-686`), convergence reference position (not used
  for parallel viewing), minimum telescope trigger count (not given: the array decision has no such
  count), duration (not given).
- Telescope event header: cpu and gps times (not known in the simulation), trigger source 1
  (internal, `io_hess.h:1179`).
- Central event: cpu and gps times (zero, not known).
- Camera organisation: card, chip, channel and sector counts (the model has no electronics mapping).
- Pixel settings: setup id and trigger mode (always zero in hessio, `io_hess.h:846-847`), minimum
  pixel multiplicity (not modelled), HV DAC values (hardware settings the model does not have),
  drawer entries (per-drawer values not filled: `io_hess.h:855-859`, zero means not filled).
- Camera software settings: data reduction mode 0 (no data reduction) and zero suppression mode 0
  (no zero suppression), both verified against `io_hess.c:3805` and `io_hess.c:3799`, which is what
  this file contains. The dynamic trigger, HV and pedestal modes, their thresholds and periods, and
  the unbiased scale have no definition in hessio at this revision, so they are written as zero and
  not verified against sim_telarray.
- Pointing correction: function type 0 with no parameters is "none" (`io_hess.c:2622`).
- Tracking setup: drive types 0 ("0 for now", `io_hess.h:925`). The block is not needed for event
  analysis (`io_hess.h:915-919`). Zero points 0 (no offset), signs +1 (the simulation's axes; a real
  drive convention must be given by the caller, and only +1 or -1 is accepted), resolution, range
  and park position not given (0).
- Disabled pixels: no trigger-only mask in the model, so none is listed.

## Rejected, not dropped

The writer throws `std::invalid_argument` instead of writing an incomplete file for:

- curved focal surfaces and pixel normals other than +z, because the flat camera layout (pixels
  parallel) has no per-pixel tilt field here;
- a non-zero pixel rotation. The model's `pixel_rotation` turns each pixel shape. hessio's `cam_rot`
  (`io_hess.h:798`, camera settings v3 and later) is a rotation of the camera's image frame, used in
  reconstruction and display (`reconstruct.c:3117-3118`, `rec_tools.c:70-73`, `camera_image.c:758`).
  It does not rotate pixel shapes, and hessio has no per-pixel orientation field. Writing `cam_rot`
  would therefore change the meaning, so the rejection stays;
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
- the empty event and the rejected inputs above (curved surface, pixel rotation, a readout length
  mismatch, two trigger types, reserved trigger bits, a missing readout, a bad tracking sign).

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
  (`io_hess.h:1243-1244`, `1255-1256`). Now rad.
- Trigger type mask: the analog sum was written as 1 (majority in hessio); it is 2
  (`io_hess.h:1222`).
- Telescope event: container version 0 written, hessio writes 1 (`io_hess.c:7357`); ADC samples were
  written before ADC sums, hessio writes sums first (`io_hess.c:7405-7406`).
- Run header: run type 0 written, hessio's MC run is -1 (`io_hess.h:663-667`); the tracking
  direction is written from the caller (`io_hess.h:675-677`) instead of zero.

Verified without change: run header v2 field order and types, camera settings v4 (including the
varint flags and areas), camera organisation v1 (int16), central event v3 fields (the time blobs,
int16 lists, float32 trigger times, the varint masks), telescope event header v4, ADC sums and
samples v3 (flags, int32 and int16 counts, differential encoding), tracking position ident and
layout, and the array event container.

## References

hessio at revision `604578331f4696703001e4af3b95a19cdcaa3852` (public repository
`https://gitlab.cta-observatory.org/cta-computing/dpps/simpipe/simulation_software/hessio`; the
read-only clone used here is kept outside the project). Paths are relative to the clone:

- `hess/io_hess.c`: `write_simtel_runheader` 219, `write_simtel_mcrunheader` 469,
  `write_simtel_camsettings` 943, `write_simtel_camorgan` 1382, `write_simtel_pixelset` 1822,
  `write_simtel_pixeldis` 2152, `write_simtel_camsoftset` 2292, `write_simtel_trackset` 2387,
  `write_simtel_pointingcor` 2531 (`print_simtel_pointingcor` 2622, the "none" case),
  `write_simtel_centralevent` 2639, `write_simtel_trackevent` 3115, `write_simtel_televt_head` 3264,
  `write_simtel_teladc_sums` 3646 (`put_adcsum_differential` 3575), `write_simtel_teladc_samples`
  5029, `write_simtel_televent` 7341, `write_simtel_event` 8176, `put_time_blob` 9725.
- `hess/io_hess.h`: object types 577-593 (`IO_TYPE_SIMTEL_BASE` 2000), run header 660-700, camera
  settings 785-812, pixel setting 843-870, disabled pixels 871-886, software settings 887-912,
  tracking setup 915-942, pointing correction 943-955, telescope event header 1168-1182, central
  event 1200-1245, tracking event 1252-1263, trigger type mask comment 1222-1231, `H_MAX_TRG_TYPES`
  518.
- `eventio_basic/eventio.c`: `put_short` 1790, `put_int32` 2179, `put_long` 2516, `put_string` 2933,
  `put_real` 3201, `put_scount` 1231, `put_scount32` 1251, `put_count32` 890, `put_count` 781.
- `hess/reconstruct.c:3117-3118`, `hess/rec_tools.c:70-73`, `hess/camera_image.c:758` (`cam_rot`).
- sim_telarray checkout (git `750b2ff`; `hess/sim_conv2hess.c`, `common/sim_signal.c`):
  `sim_conv2hess.c:1689-1691` (focal length in m), `1987-2004` (pixel shapes and areas), `2049-2056`
  (pixel positions, areas and sizes in m and m^2), `4038` (pedestal in the significance test),
  `sim_signal.c:4290-4317` (ADC sum window, clipping at `fadc_max_sum`), `3828` (speed of light in
  cm/ns).
- pyeventio 2.1.1 (`eventio/simtel/simtelfile.py`, `objects.py`, `pixelset.py`): the header loop
  needs the seven description blocks per telescope (`simtelfile.py:196-218`), and the parsers
  `PixelSettings` (version 1), `DisabledPixels`, `CameraSoftwareSettings`, `PointingCorrection`,
  `DriveSettings` (`objects.py:412-570`), `TrackingPosition` (`objects.py:664`),
  `CameraOrganization` v1 (`objects.py:280-346`).
- Array trigger semantics: `src/camera/cpp/include/obdeect/camera/array_trigger.hpp`, which follows
  sim_telarray `common/sim_signal.c`.

## Limits and open items

- Not compared with sim_telarray output at the object level for the writer (only the reader was
  run on a sim_telarray file, with the sample comparison above); pyeventio is an independent reader,
  not a parity test.
- The reader does not decode 2002 v5, 2004 v3, 2011 v4 lists and the other versions sim_telarray
  writes newer than the pinned hessio; they are rejected or skipped as described in Reader.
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

`obdeect camera run MODEL STREAM --seed N --output OUT.npz --eventio OUT.simtel --focal-length M`
writes the read-out telescope events of the stream (array index 0) as EventIO. The file holds the
run header, the camera and telescope descriptions of each telescope and one array event per stream
event. Positions come from the telescope records of the stream (`x_m`, `y_m`, `z_m`, ground frame)
and the pointing from the event records (`zenith_rad`, `azimuth_rad`, one pointing for all events).
`--array-config JSON` (format in [array trigger](array-trigger.md)) replaces them and sets the array
decision (`decide_array`). Without `--array-config` every telescope gets its own group, so each
triggered telescope is read out. The focal
length is not part of the camera model and is given with `--focal-length`. Pedestal events and
forced readouts are not written. The pixel positions and ADC samples of the file equal the npz
output of the same run (test_cli, read with `obdeect.camera.eventio.read`).
