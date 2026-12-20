# Random numbers

All camera draws use the Philox generator of the stream component with stage
`stage_camera` (`0x444C0004`). The key is (seed, event, telescope, reuse, stream, identity).
The reuse index occupies bits 4–15 of the Philox stream field, so up to 4096 reuses are
supported.

| Stream | Value | Identity |
| --- | --- | --- |
| detection | 1 | photon index (`first_index` + row) |
| single-photoelectron amplitude | 2 | (pixel, draw): primary photoelectron k of the pixel (its rank among the photoelectrons of that pixel) at draw k, NSB pulse j at 2^23 + j (NSB amplitudes from `spe.amplitude_pdf_nsb` when present) |
| night-sky background | 3 | (pixel, draw j): exponential gap of NSB pulse j |
| transit-time jitter | 4 | as the amplitude stream |
| electronic noise | 5 | (pixel, gain · 2^20 + absolute FADC grid index) |
| run-level channel variation | 6 | event = run, telescope as given, reuse 0; identity (pixel · 2^8 + parameter), Philox block = attempt of a truncated draw. Parameters: 0 QE, 1 gain, 2 voltage, 3 threshold, 4 gate length, 5 time over threshold, 6 transit-time error, 7 transit-time compensation error, 8 + gain sensitivity (shared draws use gain 0), 16 + gain pedestal, 24 discriminator output amplitude, 32 + gain pedestal calibration error |
| event pedestal offset | 7 | (pixel 0, draw = gain): one offset per event and gain, common to all pixels |
| event transit-time spread | 8 | (pixel, draw 0): one draw per pixel and event, applied to its primary photoelectrons |
| FADC clock phase | 9 | (pixel 0, draw 0): one draw per telescope event, `u` in (0, 1); phase = (u - 1/2) x sampling interval |

A per-pixel identity is pixel · 2^24 + (draw mod 2^24), and draw / 2^24 is the Philox block.
Run-level draws (stream 6) do not depend on the events of the run: `realize_run` keys them by
(seed, run, telescope) only, so they are fixed for every event of that run and telescope.
Primary photoelectrons are put in photon order before any per-pixel draw, so results do not
depend on chunking, task order or worker count. Noise is keyed on the absolute FADC grid of the
event (sample k at the grid origin + k / sampling rate), so the trigger path and the readout see
the same noise.

The FADC clock phase (stream 9) enters the time origin of the event: t0 = median - fadc_delay with
fadc_delay = base + phase, where base = (0.2 fadc_bins + 1.5) I + photon_delay (the latency term is a
modelling choice, see `architecture.md`) and phase = (u - 1/2) I, uniform in
[-1/2, 1/2) sampling interval. The FADC grid, the trigger grid and the readout window all start at
t0 + trace_start, so one realization gives all three. The phase is always on; there is no switch
for it. The model has one FADC per channel (the exporter rejects `fadc_per_channel` > 1).
