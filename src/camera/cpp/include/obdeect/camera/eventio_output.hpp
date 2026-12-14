#pragma once

// EventIO instrument output in the hessio layout (docs/camera/eventio.md).
//
// Written per file: run header 2000 (v2), and per telescope camera settings 2002 (v4), camera
// organisation 2003 (v1), pixel settings 2004 (v1), disabled pixels 2005 (v0), camera software
// settings 2006 (v0), tracking setup 2008 (v0) and pointing correction 2007 (v0). These are the
// description blocks that the high-level eventio.SimTelFile reader requires. Per selected array
// event: a container 2010 (array event, v0) holding the central event 2009 (trigger information,
// v3) and, for each read-out telescope, a container 2200 + telescope id (v1) holding the telescope
// event header 2011 (v4), ADC samples 2013 (v3, all gains, not zero-suppressed), the trigger pixel
// list 2027 (v0, code 0; triggered telescopes with a majority trigger only) and a tracking position
// 2100 + telescope id (v0). ADC sums 2012 are not written (no sum-mode camera). The framing is the
// stream component's EventIO code (obdeect/stream/eventio.hpp); only the payloads are encoded here.
// The MC run header 2001 (per file, when the shower energies are known) and the MC truth blocks
// (shower 2020, MC event 2021, telescope data 1204 with the photo-electron lists 1208 and the
// photo-electron sum 2026, see below) are written per array event.
//
// As sim_telarray (sim_conv2hess.c), an array event is written only when at least one telescope
// of it triggered: its array event 2010 (with the trigger information 2009), its photo-electron sum
// 2026 and its tracking positions. Its MC shower 2020 and MC event 2021 are written for every MC
// event. Every written array event has one tracking position per telescope of the array.
//
// Everything is little-endian and a pure function of its inputs (no clock, no random numbers).
// Units in the file (hessio io_hess.h, field comments): positions m, telescope positions in the
// hessio frame (x north, y west, z up), times ns, pixel sizes and areas m and m^2, focal length m,
// tracking angles rad, wavefront speed cm/ns (ls_comp).
// Pixel rotation is written in the hessio layout: the pixel positions are rotated by -rotation
// and cam_rot holds the rotation (camera settings v5).
// Not written yet, and rejected rather than dropped: trigger types with individual times (more
// than one type bit per telescope), and reserved trigger bits.

#include "obdeect/camera/array_trigger.hpp"
#include "obdeect/camera/electronics.hpp"
#include "obdeect/camera/model.hpp"
#include "obdeect/camera/telescope.hpp"

#include "obdeect/stream/eventio.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <numbers>
#include <optional>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace obdeect::camera::eventio_output {

using obdeect::stream::EventioBlock;
using obdeect::stream::make_block;

// Object types (hessio layout, see docs/camera/eventio.md for the references).
inline constexpr std::uint32_t run_header_type = 2000;
inline constexpr std::uint32_t camera_settings_type = 2002;
inline constexpr std::uint32_t camera_organisation_type = 2003;
inline constexpr std::uint32_t trigger_information_type = 2009;
inline constexpr std::uint32_t array_event_type = 2010;
inline constexpr std::uint32_t calibration_event_type = 2028;
inline constexpr std::uint32_t telescope_event_header_type = 2011;
inline constexpr std::uint32_t adc_sums_type = 2012;
inline constexpr std::uint32_t adc_samples_type = 2013;
inline constexpr std::uint32_t pixel_list_block_type = 2027;
inline constexpr std::uint32_t telescope_data_block_type = 1204;
inline constexpr std::uint32_t photoelectron_block_type = 1208;
inline constexpr std::uint32_t pixel_settings_type = 2004;
inline constexpr std::uint32_t disabled_pixels_type = 2005;
inline constexpr std::uint32_t camera_software_settings_type = 2006;
inline constexpr std::uint32_t pointing_correction_type = 2007;
inline constexpr std::uint32_t tracking_setup_type = 2008;
inline constexpr std::uint32_t camera_monitoring_type = 2022;
inline constexpr std::uint32_t laser_calibration_type = 2023;

// Versions written (the highest the pyeventio reader decodes for each type).
inline constexpr std::uint32_t run_header_version = 2;
inline constexpr std::uint32_t camera_settings_version = 5;
inline constexpr std::uint32_t camera_organisation_version = 1;
inline constexpr std::uint32_t pixel_settings_version = 3;
inline constexpr std::uint32_t camera_monitoring_version = 0;
inline constexpr std::uint32_t laser_calibration_version = 3;
inline constexpr std::uint32_t trigger_information_version = 3;
inline constexpr std::uint32_t telescope_event_version = 1;
inline constexpr std::uint32_t telescope_event_header_version = 4;
inline constexpr std::uint32_t adc_sums_version = 3;
inline constexpr std::uint32_t adc_samples_version = 3;
inline constexpr std::uint32_t pixel_list_block_version = 0;
inline constexpr std::uint32_t telescope_data_block_version = 0;
inline constexpr std::uint32_t photoelectron_block_version = 2;

// Container type of the telescope event of one telescope: 2200 + id % 100 + 1000 * (id / 100).
[[nodiscard]] inline std::uint32_t telescope_event_type(std::uint32_t telescope) {
  return 2200U + telescope % 100U + 1000U * (telescope / 100U);
}

// Run header contents. The run is a simulation (run type -1, hessio MC run). Tracking mode 0
// (azimuth and altitude), reverse flag 0 (normal tracking). The pointing direction is given by the
// caller. Fields without a model here are written as zero: field-of-view offset (on axis),
// convergence depth and reference position (parallel viewing, where hessio uses zero), minimum
// telescope trigger count (not defined by the array decision) and duration (not given).
struct RunInfo {
  std::int32_t run{1};
  std::int32_t time{0}; // unix seconds
  std::string target;
  std::string observer;
  std::vector<ArrayTelescope> telescopes; // ids and positions (m), hessio frame
  double direction_az{};                  // tracking direction, azimuth N->E (rad)
  double direction_alt{};                 // tracking direction, altitude (rad)
};

// Tracking setup of one telescope (object 2008, v0, angles in rad). hessio: "This block should not
// be needed for event analysis"; the event data above do not depend on it. The defaults are the
// neutral values: drive types 0 ("0 for now" in io_hess.h), no zero point (0), hardware counts as
// the simulation does (sign +1, which the caller must change for a different drive convention),
// and resolution, range and park position not given (0).
struct TrackingSetup {
  std::int16_t drive_type_az{0};
  std::int16_t drive_type_alt{0};
  double zeropoint_az{0.0};   // rad, subtracted from the hardware angles
  double zeropoint_alt{0.0};  // rad
  double sign_az{1.0};        // +1 or -1: -1 if the hardware counts the other way
  double sign_alt{1.0};       // +1 or -1
  double resolution_az{0.0};  // rad, typical resolution (0: not given)
  double resolution_alt{0.0}; // rad
  double range_low_az{0.0};   // rad (0: not given)
  double range_low_alt{0.0};  // rad
  double range_high_az{0.0};  // rad
  double range_high_alt{0.0}; // rad
  double park_pos_az{0.0};    // rad (0: not given)
  double park_pos_alt{0.0};   // rad
};

// Readout of one telescope in one event: the output of CompiledCamera readout() for the local
// trigger of that telescope, plus the times that the layout stores with it.
struct TelescopeReadout {
  std::uint32_t telescope{};
  std::uint32_t local_count{}; // per-telescope event counter (loc_count)
  std::uint32_t n_gains{};
  std::uint32_t n_pixels{};
  std::uint32_t n_samples{};
  std::uint32_t start_bin{};          // first sample on the trace grid (start_readout)
  double readout_time{};              // ns, start of the readout window (event time origin)
  double relative_trigger_time{};     // ns, trigger time minus readout start
  std::vector<std::uint16_t> samples; // [gain][pixel][sample], as CompiledCamera readout()
  // Trigger pixels (majority trigger): ascending ids of the pixels whose discriminator fired.
  // Written as the pixel list (2027, code 0) of a triggered telescope; empty: no list.
  std::vector<std::uint32_t> trigger_pixels;
};

// Photo-electrons of one telescope of an MC event (1208, v2, hessio sim_telarray
// convert_mc_pe_list): the array index of the telescope, the camera pixel count, the total number
// of photo-electrons and, per pixel with photo-electrons (ascending ids), the number and the
// arrival times (ns, sorted) of its photo-electrons.
struct PhotoelectronRecord {
  std::uint32_t index{}; // position of the telescope in the array (0-based)
  std::uint32_t n_pixels{};
  std::int32_t npe{};
  std::vector<std::uint32_t> pixels; // ascending, non-empty pixels only
  std::vector<std::uint32_t> counts; // photo-electrons per listed pixel
  std::vector<float> times;          // ns, pixel after pixel, sorted within each pixel
};

namespace encoding {

using obdeect::stream::ByteWriter;
using obdeect::stream::EventioBlock;
using obdeect::stream::make_block;
using obdeect::stream::make_container;

[[noreturn]] inline void fail(const std::string &what) {
  throw std::invalid_argument("EventIO output: " + what);
}

inline void require_finite(double value, const char *what) {
  if (!std::isfinite(value)) {
    fail(std::string(what) + " must be finite");
  }
}

inline void put_f32(ByteWriter &w, double value, const char *what) {
  require_finite(value, what);
  w.f32(static_cast<float>(value));
}

inline std::int16_t small_id(std::uint32_t value, const char *what) {
  if (value > 32767U) {
    fail(std::string(what) + " exceeds 15 bits");
  }
  return static_cast<std::int16_t>(value);
}

// Unsigned variable-length integer of the EventIO var_int format (var_int.pyx): the number of
// leading one bits of the first byte gives the length n; n bytes carry 7 n bits, big-endian.
inline void put_uvarint(ByteWriter &w, std::uint64_t u) {
  std::size_t n = 1;
  while (n < 8 && u >= (std::uint64_t{1} << (7 * n))) {
    ++n;
  }
  if (n == 8 && u >= (std::uint64_t{1} << 56)) {
    n = 9;
  }
  if (n == 9) {
    w.put(0xFF, 1);
    for (int shift = 56; shift >= 0; shift -= 8) {
      w.put((u >> shift) & 0xFFU, 1);
    }
    return;
  }
  const auto prefix = static_cast<std::uint8_t>((0xFFU << (9 - n)) & 0xFFU);
  const auto lead_mask = static_cast<std::uint64_t>((1U << (8 - n)) - 1U);
  w.put(prefix | ((u >> (8 * (n - 1))) & lead_mask), 1);
  for (std::size_t i = n - 1; i-- > 0;) {
    w.put((u >> (8 * i)) & 0xFFU, 1);
  }
}

// Signed variable-length integer: non-negative v as 2 v, negative v as -2 v - 1 (the low bit is
// the sign, as read_varint decodes it).
inline void put_svarint(ByteWriter &w, std::int64_t v) {
  const std::uint64_t u =
      v >= 0 ? 2U * static_cast<std::uint64_t>(v) : 2U * static_cast<std::uint64_t>(-(v + 1)) + 1U;
  put_uvarint(w, u);
}

// Differential array: each element as the signed difference to its predecessor (the first to 0).
// This is the encoding of ADC sums and samples (unsigned_varint_arrays_differential).
template <typename T> inline void put_differential(ByteWriter &w, const T *values, std::size_t n) {
  std::int64_t previous = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const auto value = static_cast<std::int64_t>(values[i]);
    put_svarint(w, value - previous);
    previous = value;
  }
}

// Short length followed by the bytes (no terminator), as pyeventio read_string reads it.
inline void put_string(ByteWriter &w, const std::string &s) {
  if (s.size() > 32767U) {
    fail("string exceeds 32767 bytes");
  }
  w.i16(static_cast<std::int16_t>(s.size()));
  for (const char c : s) {
    w.put(static_cast<std::uint8_t>(c), 1);
  }
}

// Variable-length integer length followed by the bytes, as pyeventio read_var_string reads it.
inline void put_var_string(ByteWriter &w, const std::string &s) {
  put_uvarint(w, s.size());
  for (const char c : s) {
    w.put(static_cast<std::uint8_t>(c), 1);
  }
}

// Pixel shape codes: 0 circle, 1 hexagon, 2 square (the PixelShape values).
// Pixel areas: circle pi d^2 / 4, square s^2, hexagon with
// flat-to-flat width s: (s / 2)^2 * 6 / sqrt(3).
inline double pixel_area(PixelShape shape, double size) {
  switch (shape) {
  case PixelShape::circle:
    return std::numbers::pi * size * size / 4.0;
  case PixelShape::square:
    return size * size;
  case PixelShape::hexagon:
    return (size / 2.0) * (size / 2.0) * 6.0 / std::sqrt(3.0);
  }
  fail("unknown pixel shape");
}

// Curved focal surface (any pixel off the plane z = 0) and tilted pixel normals (any normal not
// along +z), as hessio's camera settings: the flags, then the pixel heights (m) on a curved
// surface, then the normal slopes nx / nz and ny / nz for tilted pixels.
inline bool camera_is_curved(const CameraModel &m) {
  return std::any_of(m.pixels.z.begin(), m.pixels.z.end(), [](double z) { return z != 0.0; });
}

// Normals in the sim_telarray orientation (see make_camera_settings_block). Only exactly +z is
// parallel; other normals (including -z) are written as slopes, which reject nz <= 0 in the writer.
inline bool camera_has_tilted_pixels(const std::vector<double> &nx, const std::vector<double> &ny,
                                     const std::vector<double> &nz) {
  for (std::size_t i = 0; i < nx.size(); ++i) {
    if (nx[i] != 0.0 || ny[i] != 0.0 || nz[i] != 1.0) {
      return true;
    }
  }
  return false;
}

// Pixel shape codes in the file: 0 circle, 2 square, 3 hexagon with flat sides towards +-y. The
// model's hexagon at rotation 0 has vertices
// on the x axis (docs/camera/model.md), i.e. flat sides towards +-y, so it is code 3 (code 1 is
// the other orientation).
inline std::int64_t eventio_shape_code(PixelShape shape) {
  switch (shape) {
  case PixelShape::circle:
    return 0;
  case PixelShape::hexagon:
    return 3;
  case PixelShape::square:
    return 2;
  }
  fail("unknown pixel shape");
}

// Focal lengths of the camera settings (m). With the model's optics section, both values come from
// it: the focal length, and the effective focal length (0 = unknown, written as the focal length).
// A focal length given by the caller must then equal the model's (relative 1e-9), so that the file
// cannot disagree with the model. Without the section, the given focal length is written for both,
// since the model has no effective focal length of its own; it is then required.
struct FocalLengths {
  double focal_m{};
  double effective_m{};
};

inline FocalLengths resolve_focal_lengths(const CameraModel &m,
                                          std::optional<double> given_focal_m) {
  if (m.optics) {
    const double focal = m.optics->focal_length;
    if (given_focal_m && std::abs(*given_focal_m - focal) > 1e-9 * std::abs(focal)) {
      fail("focal length " + std::to_string(*given_focal_m) +
           " m disagrees with optics.focal_length " + std::to_string(focal) + " m of camera '" +
           m.name + "'");
    }
    const double effective = m.optics->effective_focal_length;
    return {focal, effective > 0.0 ? effective : focal};
  }
  if (!given_focal_m) {
    fail("camera '" + m.name + "' has no optics section: give the focal length (m)");
  }
  return {*given_focal_m, *given_focal_m};
}

// Camera settings (2002, v5). The model's pixel rotation is written the way the hessio layout
// stores rotated cameras: the pixel positions are the model's positions rotated by -rotation
// (x' = cos x + sin y, y' = -sin x + cos y), the shapes stay in the file frame (code 3 for
// hexagons), and cam_rot is the rotation. Checked against a reference EventIO camera file (rotation
// 0.19011872 rad: the file's pixel positions equal R(-cam_rot) times the model's to 5e-8 m).
// Version 5 carries the focal length and the effective focal length (resolve_focal_lengths).
inline EventioBlock make_camera_settings_block(std::uint32_t telescope, const CameraModel &m,
                                               std::optional<double> given_focal_m) {
  m.validate();
  const std::size_t n = m.pixels.size();
  const FocalLengths focal = resolve_focal_lengths(m, given_focal_m);
  if (!(focal.focal_m > 0.0) || !std::isfinite(focal.focal_m)) {
    fail("focal length must be a positive, finite length in m");
  }
  // A dual-mirror model given in the T frame is first converted to the sim_telarray orientation
  // by the 180 deg rotation about x: y, z, ny, nz and pixel_rotation are negated (exact in
  // floating point; nx is unchanged). The arithmetic below then runs on the same values as for a
  // model in the sim_telarray orientation, so the bytes match. A single-mirror model in the T
  // frame is already in the sim_telarray orientation.
  const bool to_sim_telarray = m.pixel_frame == PixelFrame::T && m.mirror_class.value_or(0) == 2;
  const auto orient = [to_sim_telarray](double v) { return to_sim_telarray ? -v : v; };
  const double rotation = orient(m.pixel_rotation);
  const double c = std::cos(rotation);
  const double s = std::sin(rotation);
  std::vector<double> y(n);
  std::vector<double> z(n);
  std::vector<double> nx(n);
  std::vector<double> ny(n);
  std::vector<double> nz(n);
  for (std::size_t i = 0; i < n; ++i) {
    y[i] = orient(m.pixels.y[i]);
    z[i] = orient(m.pixels.z[i]);
    nx[i] = m.pixels.nx[i];
    ny[i] = orient(m.pixels.ny[i]);
    nz[i] = orient(m.pixels.nz[i]);
  }
  std::vector<std::uint8_t> body;
  ByteWriter w{body};
  w.i32(static_cast<std::int32_t>(n));
  w.f32(static_cast<float>(focal.focal_m));
  w.f32(static_cast<float>(focal.effective_m));
  std::vector<double> px(n);
  std::vector<double> py(n);
  for (std::size_t i = 0; i < n; ++i) {
    px[i] = c * m.pixels.x[i] + s * y[i];
    py[i] = -s * m.pixels.x[i] + c * y[i];
  }
  for (std::size_t i = 0; i < n; ++i) {
    put_f32(w, px[i], "pixel x");
  }
  for (std::size_t i = 0; i < n; ++i) {
    put_f32(w, py[i], "pixel y");
  }
  const bool curved = camera_is_curved(m);
  const bool tilted = camera_has_tilted_pixels(nx, ny, nz);
  put_svarint(w, curved ? 1 : 0);
  put_svarint(w, tilted ? 0 : 1); // pixels_parallel: 1 when all normals are along +z
  if (curved) {
    for (std::size_t i = 0; i < n; ++i) {
      put_f32(w, z[i], "pixel height");
    }
  }
  if (tilted) {
    std::vector<double> sx(n), sy(n);
    for (std::size_t i = 0; i < n; ++i) {
      if (!(nz[i] > 0.0)) {
        fail("camera '" + m.name + "': tilted pixel " + std::to_string(i) + " needs nz > 0");
      }
      sx[i] = nx[i] / nz[i];
      sy[i] = ny[i] / nz[i];
    }
    for (std::size_t i = 0; i < n; ++i) {
      put_f32(w, sx[i], "pixel normal slope x");
    }
    for (std::size_t i = 0; i < n; ++i) {
      put_f32(w, sy[i], "pixel normal slope y");
    }
  }
  put_svarint(w, 1); // common_pixel_shape: one shape and size for all pixels
  put_svarint(w, eventio_shape_code(m.pixel_shape));
  put_f32(w, pixel_area(m.pixel_shape, m.pixel_size), "pixel area");
  put_f32(w, m.pixel_size, "pixel size");
  w.i32(0);                               // n_mirrors (not modelled)
  w.f32(0.0F);                            // mirror_area (not modelled)
  put_f32(w, rotation, "pixel rotation"); // cam_rot
  return make_block(camera_settings_type, camera_settings_version, telescope, std::move(body));
}

inline EventioBlock make_camera_organisation_block(std::uint32_t telescope, const CameraModel &m) {
  m.validate();
  const std::size_t n = m.pixels.size();
  const std::size_t n_gains = m.electronics.gains.size();
  std::uint32_t n_drawers = 0;
  for (const std::uint32_t module : m.pixels.module) {
    n_drawers = std::max(n_drawers, module + 1U);
  }
  std::vector<std::uint8_t> body;
  ByteWriter w{body};
  w.i32(static_cast<std::int32_t>(n));
  w.i32(static_cast<std::int32_t>(n_drawers));
  w.i32(static_cast<std::int32_t>(n_gains));
  w.i32(0); // n_sectors: no sector table
  for (const std::uint32_t module : m.pixels.module) {
    w.i16(small_id(module, "module id"));
  }
  // Card, chip and channel per pixel and gain: the camera model has no such mapping yet, so
  // they are written as zero. Drawers (modules) are the model's module ids.
  for (std::size_t i = 0; i < n * n_gains; ++i) {
    w.i16(0);
  }
  for (std::size_t i = 0; i < n * n_gains; ++i) {
    w.i16(0);
  }
  for (std::size_t i = 0; i < n * n_gains; ++i) {
    w.i16(0);
  }
  for (std::size_t i = 0; i < n; ++i) {
    w.i16(0); // sector count of the pixel
  }
  return make_block(camera_organisation_type, camera_organisation_version, telescope,
                    std::move(body));
}

// IEEE 754 half precision (hessio sfloat), rounded to nearest even; the inverse of float_of_half.
// Values beyond the half range are rejected rather than written as infinity.
inline std::uint16_t half_of_float(float value) {
  if (!std::isfinite(value) || std::fabs(value) > 65504.0F) {
    fail("reference pulse shape value is not representable in half precision");
  }
  const std::uint16_t sign = std::signbit(value) ? 0x8000U : 0U;
  const float a = std::fabs(value);
  if (a < std::ldexp(1.0F, -14)) { // subnormal half: multiples of 2^-24
    const auto steps = static_cast<std::uint32_t>(std::nearbyint(std::ldexp(a, 24)));
    return static_cast<std::uint16_t>(sign | steps);
  }
  int exponent = 0;
  const float fraction = std::frexp(a, &exponent); // a = fraction 2^exponent, fraction in [0.5, 1)
  // Mantissa with the implicit bit: 1024 to 2048.
  auto mantissa = static_cast<std::uint32_t>(std::nearbyint(std::ldexp(fraction, 11)));
  std::uint32_t biased = static_cast<std::uint32_t>(exponent - 1 + 15);
  if (mantissa == 2048U) { // rounded up to the next power of two
    mantissa = 1024U;
    ++biased;
  }
  return static_cast<std::uint16_t>(sign | (biased << 10U) | (mantissa - 1024U));
}

// Reference pulse shape step (ns) of the pixel settings: fine against the 1 ns sample of
// typical cameras, and one common step for all gains.
inline constexpr double reference_pulse_step = 0.1;

// Pixel settings (2004, v3). The file has no per-drawer settings: n_drawers is 0 (hessio: zero
// means the per-drawer values were not filled, io_hess.h `num_drawers`), so no threshold DAC or
// ADC start/count entries follow. Pixel HV DAC values are hardware settings the model does not
// have, so they are zero (not filled). setup_id and trigger_mode are always zero in hessio
// (io_hess.h). min_pixel_mult is not modelled (0). time_slice is one sample of the model (ns), and
// sum_bins is the number of samples, because the ADC sums of this file integrate every sample.
// Version 3 adds the reference pulse shape of every gain: the model pulse shape sampled at
// reference_pulse_step from the first x of the earliest curve to the last x of the latest curve
// (zero outside a curve), normalised to a peak of 1 and stored as half precision. The sum offset
// is 0: the sums start at the first sample.
inline EventioBlock make_pixel_settings_block(std::uint32_t telescope, const CameraModel &m) {
  std::vector<std::uint8_t> body;
  ByteWriter w{body};
  w.i32(0); // setup id
  w.i32(0); // trigger mode
  w.i32(0); // minimum pixel multiplicity (not modelled)
  w.i32(static_cast<std::int32_t>(m.pixels.size()));
  for (std::size_t i = 0; i < m.pixels.size(); ++i) {
    w.i32(0); // pixel HV DAC (not modelled)
  }
  w.i32(0); // number of drawers (per-drawer values not filled): no threshold DAC entries follow
  w.i32(0); // number of drawers, repeated before the ADC start and count entries (none)
  put_f32(w, 1.0 / m.electronics.sampling_rate, "time slice");
  w.i32(static_cast<std::int32_t>(m.electronics.n_samples));

  const auto &gains = m.electronics.gains;
  double first = gains.front().pulse_shape.x.front();
  double last = gains.front().pulse_shape.x.back();
  for (const auto &gain : gains) {
    first = std::min(first, gain.pulse_shape.x.front());
    last = std::max(last, gain.pulse_shape.x.back());
  }
  // The tolerance keeps (last - first) / step from rounding just below an integer.
  const auto length =
      static_cast<std::size_t>(std::floor((last - first) / reference_pulse_step + 1e-9)) + 1;
  put_svarint(w, static_cast<std::int64_t>(gains.size()));
  put_svarint(w, static_cast<std::int64_t>(length));
  put_f32(w, reference_pulse_step, "reference pulse step");
  for (const auto &gain : gains) {
    std::vector<double> shape(length);
    double peak = 0.0;
    for (std::size_t i = 0; i < length; ++i) {
      shape[i] = gain.pulse_shape.at(first + static_cast<double>(i) * reference_pulse_step);
      peak = std::max(peak, std::fabs(shape[i]));
    }
    if (!(peak > 0.0)) {
      fail("camera '" + m.name + "': a gain pulse shape is zero");
    }
    for (const double v : shape) {
      w.put(half_of_float(static_cast<float>(v / peak)), 2);
    }
  }
  w.i32(0); // sum offset
  return make_block(pixel_settings_type, pixel_settings_version, telescope, std::move(body));
}

// Disabled pixels (2005, v0). The model's masked pixels (enabled = 0) produce no signal and do not
// contribute to any trigger, which is hessio's HV_disabled. The model has no trigger-only mask, so
// trigger_disabled is empty. Pixel numbers are pixel indices of the camera model (the order of the
// ADC arrays).
inline EventioBlock make_disabled_pixels_block(std::uint32_t telescope, const CameraModel &m) {
  std::vector<std::int32_t> masked;
  for (std::size_t i = 0; i < m.pixels.size(); ++i) {
    if (m.pixels.enabled[i] == 0) {
      masked.push_back(static_cast<std::int32_t>(i));
    }
  }
  std::vector<std::uint8_t> body;
  ByteWriter w{body};
  w.i32(0); // number of pixels with trigger disabled
  w.i32(static_cast<std::int32_t>(masked.size()));
  for (const std::int32_t pixel : masked) {
    w.i32(pixel);
  }
  return make_block(disabled_pixels_type, 0, telescope, std::move(body));
}

// Camera software settings (2006, v0). Only the data-reduction and zero-suppression modes have a
// meaning fixed by hessio (0 is "no data reduction" and "no zero suppression" in the ADC writers,
// io_hess.c `write_simtel_teladc_sums`), and this file writes every sample and sum unreduced. The
// other fields are dynamic modes, thresholds and periods that the file does not use; hessio does
// not define their values, so they are written as zero (not verified against a reference file).
inline EventioBlock make_camera_software_settings_block(std::uint32_t telescope) {
  std::vector<std::uint8_t> body;
  ByteWriter w{body};
  w.i32(0); // dynamic trigger mode
  w.i32(0); // dynamic trigger threshold
  w.i32(0); // dynamic HV mode
  w.i32(0); // dynamic HV threshold
  w.i32(0); // data reduction mode: none
  w.i32(0); // zero suppression mode: none
  w.i32(0); // number of zero-suppression thresholds (the thresholds list is empty)
  w.i32(0); // unbiased scale
  w.i32(0); // dynamic pedestal mode
  w.i32(0); // dynamic pedestal events
  w.i32(0); // dynamic pedestal period
  w.i32(0); // monitoring period of the current
  w.i32(0); // report period of the current
  w.i32(0); // monitoring period of the HV
  w.i32(0); // report period of the HV
  return make_block(camera_software_settings_type, 0, telescope, std::move(body));
}

// Pointing correction (2007, v0): function type 0 with no parameters is "none" (io_hess.c
// `print_simtel_pointingcor`). The model has no pointing correction.
inline EventioBlock make_pointing_correction_block(std::uint32_t telescope) {
  std::vector<std::uint8_t> body;
  ByteWriter w{body};
  w.i32(0); // function type: none
  w.i32(0); // number of parameters
  return make_block(pointing_correction_type, 0, telescope, std::move(body));
}

// Tracking setup (2008, v0): int16 drive types, then 12 float32 values in hessio's order.
// hessio writes this block only when the tracking setup is known (io_hess.c
// `write_simtel_trackset`), so it is always written here.
inline EventioBlock make_tracking_setup_block(std::uint32_t telescope, const TrackingSetup &t) {
  if (t.sign_az != 1.0 && t.sign_az != -1.0) {
    fail("tracking sign_az must be +1 or -1");
  }
  if (t.sign_alt != 1.0 && t.sign_alt != -1.0) {
    fail("tracking sign_alt must be +1 or -1");
  }
  std::vector<std::uint8_t> body;
  ByteWriter w{body};
  w.i16(t.drive_type_az);
  w.i16(t.drive_type_alt);
  put_f32(w, t.zeropoint_az, "tracking zero point azimuth");
  put_f32(w, t.zeropoint_alt, "tracking zero point altitude");
  put_f32(w, t.sign_az, "tracking sign azimuth");
  put_f32(w, t.sign_alt, "tracking sign altitude");
  put_f32(w, t.resolution_az, "tracking resolution azimuth");
  put_f32(w, t.resolution_alt, "tracking resolution altitude");
  put_f32(w, t.range_low_az, "tracking range azimuth low");
  put_f32(w, t.range_low_alt, "tracking range altitude low");
  put_f32(w, t.range_high_az, "tracking range azimuth high");
  put_f32(w, t.range_high_alt, "tracking range altitude high");
  put_f32(w, t.park_pos_az, "tracking park position azimuth");
  put_f32(w, t.park_pos_alt, "tracking park position altitude");
  return make_block(tracking_setup_type, 0, telescope, std::move(body));
}

inline EventioBlock make_telescope_header_block(std::uint32_t event_id, const TelescopeReadout &r) {
  std::vector<std::uint8_t> body;
  ByteWriter w{body};
  w.i32(static_cast<std::int32_t>(r.local_count));
  w.i32(static_cast<std::int32_t>(event_id));
  w.i32(0); // cpu time, seconds
  w.i32(0); // cpu time, nanoseconds
  w.i32(0); // gps time, seconds (not modelled)
  w.i32(0); // gps time, nanoseconds
  w.i16(1); // trigger source: internal trigger, no trigger-sector or physical-address lists
  put_f32(w, r.readout_time, "readout time");
  put_f32(w, r.relative_trigger_time, "relative trigger time");
  w.i32(static_cast<std::int32_t>(r.start_bin));
  return make_block(telescope_event_header_type, telescope_event_header_version, r.telescope,
                    std::move(body));
}

// ADC flags in the object identifier: zero-suppression mode (bits 0-4), data reduction (5-9),
// list known (10) and the telescope id from bit 12 on. All zero except the telescope id.
inline std::int32_t adc_flags(std::uint32_t telescope) {
  return static_cast<std::int32_t>(telescope << 12);
}

inline EventioBlock make_adc_samples_block(const TelescopeReadout &r) {
  std::vector<std::uint8_t> body;
  ByteWriter w{body};
  w.i32(static_cast<std::int32_t>(r.n_pixels));
  w.i16(static_cast<std::int16_t>(r.n_gains));
  w.i16(static_cast<std::int16_t>(r.n_samples));
  const std::size_t per_array = r.n_samples;
  for (std::size_t array = 0; array < std::size_t{r.n_gains} * r.n_pixels; ++array) {
    put_differential(w, r.samples.data() + array * per_array, per_array);
  }
  return make_block(adc_samples_type, adc_samples_version, adc_flags(r.telescope), std::move(body));
}

inline EventioBlock make_adc_sums_block(const TelescopeReadout &r) {
  std::vector<std::uint8_t> body;
  ByteWriter w{body};
  w.i32(static_cast<std::int32_t>(r.n_pixels));
  w.i16(static_cast<std::int16_t>(r.n_gains));
  std::vector<std::int64_t> sums(r.n_pixels);
  for (std::size_t g = 0; g < r.n_gains; ++g) {
    for (std::size_t p = 0; p < r.n_pixels; ++p) {
      std::int64_t sum = 0;
      const std::size_t first = (g * r.n_pixels + p) * r.n_samples;
      for (std::size_t s = 0; s < r.n_samples; ++s) {
        sum += r.samples[first + s];
      }
      sums[p] = sum;
    }
    put_differential(w, sums.data(), r.n_pixels);
  }
  return make_block(adc_sums_type, adc_sums_version, adc_flags(r.telescope), std::move(body));
}

// Pixel list (2027, v0, hessio io_hess.c `write_simtel_pixel_list`) of a telescope, code 0: the
// trigger pixels. The identifier is telescope + 1000000 * code; the body is an int16 count and the
// int16 pixel ids, ascending.
inline EventioBlock make_pixel_list_block(std::uint32_t telescope,
                                          const std::vector<std::uint32_t> &pixels) {
  constexpr std::uint32_t code = 0;
  if (telescope > 999999U) {
    fail("telescope id exceeds the pixel list identifier");
  }
  if (pixels.size() > 32767U) {
    fail("pixel list has more than 32767 pixels");
  }
  std::vector<std::uint8_t> body;
  ByteWriter w{body};
  w.i16(static_cast<std::int16_t>(pixels.size()));
  std::uint32_t previous = 0;
  for (std::size_t i = 0; i < pixels.size(); ++i) {
    if (pixels[i] > 32767U || (i > 0 && pixels[i] <= previous)) {
      fail("pixel list of telescope " + std::to_string(telescope) +
           " must be ascending pixel ids below 32768");
    }
    previous = pixels[i];
    w.i16(static_cast<std::int16_t>(pixels[i]));
  }
  return make_block(pixel_list_block_type, pixel_list_block_version, telescope + 1000000U * code,
                    std::move(body));
}

// Telescope event: container 2200 + telescope (v1, hessio io_hess.c `write_simtel_televent`) with
// the header, the ADC samples and, for a triggered telescope with trigger pixels, the pixel list
// (2027). ADC sums (2012) are not written: they are written for sum-mode cameras only (sim_telarray
// readout mode 0 or 2 and up), and the camera models have no sum mode.
inline EventioBlock make_telescope_event(std::uint32_t event_id, const TelescopeReadout &r,
                                         bool triggered) {
  if (r.telescope > 65535U) {
    fail("telescope id exceeds 16 bits");
  }
  if (r.n_gains == 0 || r.n_pixels == 0 || r.n_samples == 0) {
    fail("readout needs at least one gain, pixel and sample");
  }
  const std::size_t expected = std::size_t{r.n_gains} * r.n_pixels * r.n_samples;
  if (r.samples.size() != expected) {
    fail("readout of telescope " + std::to_string(r.telescope) + " has " +
         std::to_string(r.samples.size()) + " samples, expected " + std::to_string(expected));
  }
  std::vector<EventioBlock> children = {make_telescope_header_block(event_id, r),
                                        make_adc_samples_block(r)};
  if (triggered && !r.trigger_pixels.empty()) {
    children.push_back(make_pixel_list_block(r.telescope, r.trigger_pixels));
  }
  return make_container(telescope_event_type(r.telescope), telescope_event_version, event_id,
                        children);
}

// Telescope data (1204, v0, container of the MC event): one photo-electron list (1208, v2) per
// telescope with photo-electrons kept. The identifier is the MC event id. Each list has the
// identifier 1000 * array + telescope index; the array number is 0 (one array). No block (nullopt)
// when no list is kept.
inline std::optional<EventioBlock>
make_telescope_data_block(std::uint32_t event_id, const std::vector<PhotoelectronRecord> &lists) {
  std::vector<EventioBlock> children;
  for (const PhotoelectronRecord &p : lists) {
    if (p.pixels.size() != p.counts.size()) {
      fail("photo-electron list: pixels and counts differ");
    }
    std::size_t total = 0;
    for (const std::uint32_t c : p.counts) {
      total += c;
    }
    if (total != p.times.size() || p.npe != static_cast<std::int32_t>(total)) {
      fail("photo-electron list of telescope index " + std::to_string(p.index) +
           ": npe, counts and times disagree");
    }
    if (p.index > 999U) {
      fail("telescope index exceeds the photo-electron list identifier");
    }
    std::vector<std::uint8_t> body;
    ByteWriter w{body};
    w.i32(p.npe);
    w.i32(static_cast<std::int32_t>(p.n_pixels));
    w.i16(0); // flags: no amplitudes, no NSB photo-electrons, no photon counts
    w.i32(static_cast<std::int32_t>(p.pixels.size()));
    std::size_t at = 0;
    for (std::size_t i = 0; i < p.pixels.size(); ++i) {
      if (p.pixels[i] > 32767U || p.pixels[i] >= p.n_pixels) {
        fail("photo-electron pixel id outside the camera");
      }
      w.i16(static_cast<std::int16_t>(p.pixels[i]));
      w.i32(static_cast<std::int32_t>(p.counts[i]));
      for (std::uint32_t k = 0; k < p.counts[i]; ++k) {
        put_f32(w, p.times[at++], "photo-electron time");
      }
    }
    constexpr std::uint32_t array = 0;
    children.push_back(make_block(photoelectron_block_type, photoelectron_block_version,
                                  1000U * array + p.index, std::move(body)));
  }
  if (children.empty()) {
    return std::nullopt;
  }
  return make_container(telescope_data_block_type, telescope_data_block_version, event_id,
                        children);
}

// Tracking position (2100 + telescope, v0, hessio `write_simtel_trackevent`): raw azimuth and
// altitude (rad) of a read-out telescope. The identifier holds the telescope id and flag 0x100
// (raw angles present).
inline EventioBlock make_tracking_block(std::uint32_t telescope, double azimuth_rad,
                                        double altitude_rad) {
  if (telescope > 255U) {
    fail("tracking positions are written for telescope ids below 256 only");
  }
  std::vector<std::uint8_t> body;
  ByteWriter w{body};
  put_f32(w, azimuth_rad, "tracking azimuth");
  put_f32(w, altitude_rad, "tracking altitude");
  return make_block(telescope_event_type(telescope) - 100U, 0,
                    static_cast<std::uint32_t>(telescope | 0x100U), std::move(body));
}

} // namespace encoding

// Builds one telescope readout from the camera's readout samples. `grid_origin` is the FADC grid
// origin of the event (PixelPulses::grid_origin) and `trigger_time` the local trigger time (ns) the
// window is anchored to, as passed to CompiledCamera readout().
[[nodiscard]] inline TelescopeReadout make_readout(std::uint32_t telescope, const CameraModel &m,
                                                   double grid_origin, double trigger_time,
                                                   std::uint32_t local_count,
                                                   std::vector<std::uint16_t> samples) {
  encoding::require_finite(trigger_time, "trigger time");
  encoding::require_finite(grid_origin, "grid origin");
  const Electronics &e = m.electronics;
  const double start = readout_start(e, grid_origin, trigger_time);
  TelescopeReadout r;
  r.telescope = telescope;
  r.local_count = local_count;
  r.n_gains = static_cast<std::uint32_t>(e.gains.size());
  r.n_pixels = static_cast<std::uint32_t>(m.pixels.size());
  r.n_samples = e.n_samples;
  r.start_bin = static_cast<std::uint32_t>(std::llround((start - grid_origin) * e.sampling_rate));
  r.readout_time = start;
  r.relative_trigger_time = trigger_time - start;
  const std::size_t expected = std::size_t{r.n_gains} * r.n_pixels * r.n_samples;
  if (samples.size() != expected) {
    encoding::fail("readout of telescope " + std::to_string(telescope) + " has " +
                   std::to_string(samples.size()) + " samples, expected " +
                   std::to_string(expected));
  }
  r.samples = std::move(samples);
  return r;
}

// Run header (2000, v2) with the telescope ids and positions of the array.
[[nodiscard]] inline obdeect::stream::EventioBlock make_run_header(const RunInfo &run) {
  if (run.telescopes.size() > 32767U) {
    encoding::fail("too many telescopes for the run header");
  }
  std::vector<std::uint8_t> body;
  obdeect::stream::ByteWriter w{body};
  w.i32(run.run);
  w.i32(run.time);
  w.i32(-1); // run type: MC run (io_hess.h simtel_run_header_struct)
  w.i32(0);  // tracking mode: azimuth and altitude
  w.i32(0);  // reverse flag: normal tracking
  encoding::put_f32(w, run.direction_az, "run direction azimuth");
  encoding::put_f32(w, run.direction_alt, "run direction altitude");
  w.f32(0.0F); // offset of the field of view (2): on axis
  w.f32(0.0F);
  w.f32(0.0F); // convergence depth: parallel viewing
  w.f32(0.0F); // convergence reference position (2): not used for parallel viewing
  w.f32(0.0F);
  w.i32(static_cast<std::int32_t>(run.telescopes.size()));
  for (const ArrayTelescope &t : run.telescopes) {
    w.i16(encoding::small_id(t.telescope, "telescope id"));
  }
  for (const ArrayTelescope &t : run.telescopes) {
    encoding::put_f32(w, t.x, "telescope x");
    encoding::put_f32(w, t.y, "telescope y");
    encoding::put_f32(w, t.z, "telescope z");
  }
  w.i32(0); // minimum telescope trigger count (not modelled)
  w.i32(0); // duration (not modelled)
  encoding::put_string(w, run.target);
  encoding::put_string(w, run.observer);
  return make_block(run_header_type, run_header_version, static_cast<std::uint32_t>(run.run),
                    std::move(body));
}

// Camera settings (2002) and camera organisation (2003) of one telescope.
[[nodiscard]] inline std::vector<obdeect::stream::EventioBlock>
make_camera_blocks(std::uint32_t telescope, const CameraModel &m,
                   std::optional<double> focal_length_m) {
  return {encoding::make_camera_settings_block(telescope, m, focal_length_m),
          encoding::make_camera_organisation_block(telescope, m)};
}

namespace encoding {

// Camera monitoring (2022, v0) with the pedestal and noise part only (what = 0x04). The identifier
// is the telescope id (low byte, and bits 8 to 13 in bits 24 to 29) with the part mask in bits 8 to
// 23 (eventio CameraMonitoring). The pedestal of a pixel and gain is the model pedestal (counts per
// sample) summed over n_ped_slices = the samples of the readout window, which is what readers such
// as ctapipe divide by; the noise is the model noise (counts). Monitoring times are 0 (not
// modelled).
inline EventioBlock make_camera_monitoring_block(std::uint32_t telescope, const CameraModel &m) {
  constexpr std::uint32_t pedestal_part = 0x04;
  if (telescope > 0x3FFFU) {
    fail("telescope id exceeds 14 bits");
  }
  const std::size_t n = m.pixels.size();
  const auto &gains = m.electronics.gains;
  std::uint32_t n_drawers = 0;
  for (const std::uint32_t module : m.pixels.module) {
    n_drawers = std::max(n_drawers, module + 1U);
  }
  const std::int16_t n_slices = small_id(m.electronics.n_samples, "number of samples");
  std::vector<std::uint8_t> body;
  ByteWriter w{body};
  w.i16(pedestal_part); // known parts
  w.i16(pedestal_part); // new parts
  w.i32(0);             // monitor id
  w.i32(0);             // monitoring time: seconds, nanoseconds
  w.i32(0);
  w.i16(0); // n_sectors
  w.i16(small_id(static_cast<std::uint32_t>(n), "pixel count"));
  w.i16(small_id(n_drawers, "drawer count"));
  w.i16(small_id(static_cast<std::uint32_t>(gains.size()), "gain count"));
  w.i32(0); // pedestal and noise time
  w.i32(0);
  w.i16(n_slices);
  for (const auto &gain : gains) {
    for (std::size_t i = 0; i < n; ++i) {
      put_f32(w, gain.pedestal * static_cast<double>(n_slices), "pedestal");
    }
  }
  for (const auto &gain : gains) {
    for (std::size_t i = 0; i < n; ++i) {
      put_f32(w, gain.noise, "noise");
    }
  }
  const std::uint32_t ident =
      (telescope & 0xFFU) | ((telescope & 0x3F00U) << 16U) | (pedestal_part << 8U);
  return make_block(camera_monitoring_type, camera_monitoring_version, ident, std::move(body));
}

// Laser calibration (2023, v3): the factor of a pixel and gain that converts the sum of the
// pedestal-subtracted samples to photoelectrons, 1 / (counts of one mean photoelectron summed over
// the samples) = 1 / (amplitude x gain_scale x pulse area (ns) x sampling rate (GHz)). Maximum
// integration and pulse-time fractions are 1 (the whole pulse is in the window), the time
// calibration is 0 ns and the flat-fielding 1 (the factor already includes gain_scale).
inline EventioBlock make_laser_calibration_block(std::uint32_t telescope, const CameraModel &m) {
  const std::size_t n = m.pixels.size();
  const auto &gains = m.electronics.gains;
  std::vector<std::uint8_t> body;
  ByteWriter w{body};
  w.i16(small_id(static_cast<std::uint32_t>(n), "pixel count"));
  w.i16(small_id(static_cast<std::uint32_t>(gains.size()), "gain count"));
  w.i32(0); // laser calibration id
  for (const auto &gain : gains) {
    const double sample_sum =
        gain.amplitude * pulse_area(gain.pulse_shape) * m.electronics.sampling_rate;
    if (!(sample_sum > 0.0)) {
      fail("camera '" + m.name + "': a gain pulse shape has no area");
    }
    for (std::size_t i = 0; i < n; ++i) {
      put_f32(w, 1.0 / (sample_sum * m.pixels.gain_scale[i]), "laser calibration factor");
    }
  }
  for (std::size_t i = 0; i < 2 * gains.size(); ++i) {
    w.f32(1.0F); // max integration fraction, max pulse time fraction (per gain)
  }
  for (std::size_t i = 0; i < gains.size() * n; ++i) {
    w.f32(0.0F); // time calibration
  }
  for (std::size_t i = 0; i < gains.size() * n; ++i) {
    w.f32(1.0F); // flat fielding
  }
  return make_block(laser_calibration_type, laser_calibration_version, telescope, std::move(body));
}

} // namespace encoding

// Description blocks 2004, 2005, 2006, 2008 and 2007 of one telescope, in the order of the
// SimTelFile docstring, followed by the camera monitoring 2022 and laser calibration 2023, which
// readers of simulated events (ctapipe) need for the pedestal and the photoelectron factor.
// Together with make_camera_blocks() they are the per-telescope header that
// eventio.SimTelFile requires. The model's masked pixels become the disabled-pixel list.
[[nodiscard]] inline std::vector<obdeect::stream::EventioBlock>
make_telescope_description_blocks(std::uint32_t telescope, const CameraModel &m,
                                  const TrackingSetup &tracking) {
  m.validate();
  if (!(m.electronics.sampling_rate > 0.0)) {
    encoding::fail("sampling_rate must be positive for the pixel settings");
  }
  return {encoding::make_pixel_settings_block(telescope, m),
          encoding::make_disabled_pixels_block(telescope, m),
          encoding::make_camera_software_settings_block(telescope),
          encoding::make_tracking_setup_block(telescope, tracking),
          encoding::make_pointing_correction_block(telescope),
          encoding::make_camera_monitoring_block(telescope, m),
          encoding::make_laser_calibration_block(telescope, m)};
}

// True when at least one telescope of the array event triggered: only such an array event is
// written (see the header comment).
[[nodiscard]] inline bool any_triggered(const std::vector<TelescopeSummary> &summaries) {
  return std::any_of(summaries.begin(), summaries.end(),
                     [](const TelescopeSummary &s) { return s.triggered; });
}

// Array event (2010) of one event: the central event 2009, the telescope events of the read-out
// telescopes (2200 + id) and one tracking position (2100 + id) per telescope of the array.
// `summaries` holds the telescope summaries the decision was made from; `readouts` holds one entry
// per telescope the decision reads out (config order is used). Throws std::invalid_argument on any
// mismatch between config, decision, summaries and readouts.
[[nodiscard]] inline obdeect::stream::EventioBlock
make_array_event(std::uint32_t event_id, const ArrayTriggerConfig &config,
                 const ArrayDecision &decision, const std::vector<TelescopeSummary> &summaries,
                 const std::vector<TelescopeReadout> &readouts) {
  const std::size_t n = config.telescopes.size();
  if (n == 0) {
    encoding::fail("an array event needs at least one telescope");
  }
  if (decision.central_time.size() != n || decision.readout.size() != n) {
    encoding::fail("decision does not match the telescope configuration");
  }
  std::map<std::uint32_t, const TelescopeSummary *> by_telescope;
  for (const TelescopeSummary &s : summaries) {
    by_telescope[s.telescope] = &s;
  }

  // Readouts in config order; each read-out telescope needs exactly one readout.
  std::vector<const TelescopeReadout *> read(n, nullptr);
  for (const TelescopeReadout &r : readouts) {
    std::size_t index = n;
    for (std::size_t i = 0; i < n; ++i) {
      if (config.telescopes[i].telescope == r.telescope) {
        index = i;
      }
    }
    if (index == n) {
      encoding::fail("readout of unknown telescope " + std::to_string(r.telescope));
    }
    if (decision.readout[index] == 0) {
      encoding::fail("readout of telescope " + std::to_string(r.telescope) +
                     " which the decision does not read out");
    }
    if (read[index] != nullptr) {
      encoding::fail("duplicate readout of telescope " + std::to_string(r.telescope));
    }
    read[index] = &r;
  }

  // Central event: triggered telescopes (local trigger), telescopes with data (read out).
  std::uint32_t trigger_pattern = 0;
  std::uint32_t data_pattern = 0;
  std::vector<std::int16_t> triggered;
  std::vector<float> trigger_times;
  std::vector<std::int16_t> with_data;
  std::vector<std::uint32_t> type_masks;
  for (std::size_t i = 0; i < n; ++i) {
    const std::uint32_t telescope = config.telescopes[i].telescope;
    if (!std::isnan(decision.central_time[i])) {
      const auto it = by_telescope.find(telescope);
      if (it == by_telescope.end() || !it->second->triggered) {
        encoding::fail("telescope " + std::to_string(telescope) +
                       " has a central time but no triggered summary");
      }
      // teltrg_type_mask (io_hess.h): bits 0-3 trigger types, bits 8-10 modifiers; bits 4-7 are
      // reserved (they would need the version-4 central event) and 11-31 are not defined.
      const std::uint32_t mask = it->second->trigger_bits;
      if ((mask & ~0x70FU) != 0) {
        encoding::fail("telescope " + std::to_string(telescope) +
                       ": trigger_bits outside the trigger type (bits 0-3) and modifier "
                       "(bits 8-10) bits of teltrg_type_mask");
      }
      if (std::popcount(mask & 0xFU) > 1) {
        encoding::fail("telescope " + std::to_string(telescope) +
                       ": trigger types with individual times are not written yet");
      }
      // The patterns are historical and only useful for small arrays (io_hess.h): bit i is the
      // i-th telescope, telescopes from 32 on appear in the lists only.
      if (i < 32) {
        trigger_pattern |= 1U << i;
      }
      triggered.push_back(encoding::small_id(telescope, "telescope id"));
      trigger_times.push_back(static_cast<float>(decision.central_time[i]));
      type_masks.push_back(mask);
    }
    if (decision.readout[i] != 0) {
      if (read[i] == nullptr) {
        encoding::fail("telescope " + std::to_string(telescope) +
                       " is read out but has no readout");
      }
      if (i < 32) {
        data_pattern |= 1U << i;
      }
      with_data.push_back(encoding::small_id(telescope, "telescope id"));
    }
  }

  std::vector<std::uint8_t> body;
  obdeect::stream::ByteWriter w{body};
  w.i32(0); // cpu time, seconds
  w.i32(0); // cpu time, nanoseconds
  w.i32(0); // gps time, seconds (not modelled)
  w.i32(0); // gps time, nanoseconds
  w.i32(static_cast<std::int32_t>(trigger_pattern));
  w.i32(static_cast<std::int32_t>(data_pattern));
  w.i16(static_cast<std::int16_t>(triggered.size()));
  for (const std::int16_t id : triggered) {
    w.i16(id);
  }
  for (const float t : trigger_times) {
    w.f32(t);
  }
  w.i16(static_cast<std::int16_t>(with_data.size()));
  for (const std::int16_t id : with_data) {
    w.i16(id);
  }
  for (const std::uint32_t mask : type_masks) {
    encoding::put_uvarint(w, mask);
  }
  // Plane wavefront compensation (az_comp, alt_comp in rad, ls_comp in cm/ns; io_hess.h). The
  // array pointing is the config's azimuth and zenith distance (rad); altitude = pi/2 - zenith.
  const double altitude = std::numbers::pi / 2.0 - config.pointing_zenith;
  w.f32(static_cast<float>(config.pointing_azimuth));
  w.f32(static_cast<float>(altitude));
  w.f32(static_cast<float>(config.wavefront_speed * 100.0));
  std::vector<EventioBlock> children;
  children.push_back(
      make_block(trigger_information_type, trigger_information_version, event_id, std::move(body)));
  for (std::size_t i = 0; i < n; ++i) {
    if (read[i] != nullptr) {
      const auto it = by_telescope.find(config.telescopes[i].telescope);
      const bool triggered = it != by_telescope.end() && it->second->triggered;
      children.push_back(encoding::make_telescope_event(event_id, *read[i], triggered));
    }
  }
  for (std::size_t i = 0; i < n; ++i) {
    children.push_back(encoding::make_tracking_block(config.telescopes[i].telescope,
                                                     config.pointing_azimuth, altitude));
  }
  return make_container(array_event_type, 0, event_id, children);
}

// Stream writers: each writes one top-level block.
inline void write_run_header(std::ostream &out, const RunInfo &run) {
  obdeect::stream::write_block(out, make_run_header(run));
}

inline void write_camera(std::ostream &out, std::uint32_t telescope, const CameraModel &m,
                         std::optional<double> focal_length_m) {
  for (const obdeect::stream::EventioBlock &block :
       make_camera_blocks(telescope, m, focal_length_m)) {
    obdeect::stream::write_block(out, block);
  }
}

inline void write_telescope_description(std::ostream &out, std::uint32_t telescope,
                                        const CameraModel &m, const TrackingSetup &tracking) {
  for (const obdeect::stream::EventioBlock &block :
       make_telescope_description_blocks(telescope, m, tracking)) {
    obdeect::stream::write_block(out, block);
  }
}

// MC truth of an event (hessio layout, read by eventio's SimTelFile): the shower (2020, v1) and
// the photo-electron sum (2026, v2). A file's event starts with its shower; an array event without
// a shower is read as a calibration event. Energies are in TeV (the stream carries GeV; the block
// is converted), angles in rad (azimuth N->E, as sim_telarray), heights and core positions in m
// (hessio io_hess.h). Depth, maximum and profile fields are zero: the photon stream does not carry
// them.
inline constexpr std::uint32_t mc_shower_type = 2020;
inline constexpr std::uint32_t mc_shower_version = 1;
inline constexpr std::uint32_t mc_pe_sum_type = 2026;
inline constexpr std::uint32_t mc_pe_sum_version = 2;
inline constexpr std::uint32_t mc_event_type = 2021;
inline constexpr std::uint32_t mc_event_version = 2;

// Shower azimuth N->E (hessio frame, sim_skeleton.c:809): 180 deg - (azimuth - array rotation),
// in [0, 2 pi). The CORSIKA azimuth (EVTH word 12) is in the array frame; the array rotation is
// EVTH word 93.
inline double hessio_azimuth(double corsika_azimuth, double array_rotation) {
  const double two_pi = 2.0 * std::numbers::pi;
  const double az = std::numbers::pi - (corsika_azimuth - array_rotation);
  return az - std::floor(az / two_pi) * two_pi;
}

struct McShower {
  std::uint32_t shower{};    // shower number (the identifier of the block)
  std::int32_t primary_id{}; // hessio primary id (gamma 0, proton 1, ...)
  double energy_gev{};
  double azimuth_rad{}; // N->E (hessio), not the CORSIKA frame
  double altitude_rad{};
  // Height a.s.l. of the first interaction (absolute value), core x (N) and y (W), all in m.
  double first_interaction_m{};
  double core_x_m{}; // -0.01 * TELOFF xoff (cm), hessio frame
  double core_y_m{}; // -0.01 * TELOFF yoff (cm), hessio frame
};

// Photo-electron sum of one telescope of the array: primary photo-electrons (npe, without the
// night-sky background, as sim_telarray's MC truth), photons at the telescope's fiducial sphere
// (photons, before the atmosphere, mirrors and QE: the photons_fiducial of the stream; the weight
// sum of the photons entering the camera when the stream gives none), and the efficiency-weighted
// photon sum (photons_atm_qe; see DetectionCounts::weight_qe). The other photon counts of the sum
// are zero (see below).
struct McPeSum {
  std::int32_t npe{};
  double photons{};
  double photons_atm_qe{};
};

// MC run header (hessio 2001, version 4): the simulated showers of the file. Only the shower count
// and the energy range (TeV) and the reuse factor are known to obdeect; the other fields are
// written as zero.
struct McRunHeader {
  std::int32_t n_showers{};
  double e_min_tev{};
  double e_max_tev{};
  std::int32_t n_use{1}; // reuse factor: array reuses (MC events) of each shower
};

inline constexpr std::uint32_t mc_run_header_type = 2001;
inline constexpr std::uint32_t mc_run_header_version = 4;

inline EventioBlock make_mc_run_header_block(const McRunHeader &h) {
  if (h.n_use < 1) {
    encoding::fail("MC run header n_use must be at least 1");
  }
  std::vector<std::uint8_t> body;
  obdeect::stream::ByteWriter w(body);
  w.i32(0); // shower_prog_id
  w.i32(0); // shower_prog_vers
  w.i32(0); // shower_prog_start
  w.i32(0); // detector_prog_id
  w.i32(0); // detector_prog_vers
  w.i32(0); // detector_prog_start
  encoding::put_f32(w, 0.0, "MC run header observation height");
  w.i32(h.n_showers);           // n_showers
  w.i32(h.n_use);               // n_use
  w.i32(0);                     // core_pos_mode
  for (int i = 0; i < 6; ++i) { // core_range, alt_range, az_range
    encoding::put_f32(w, 0.0, "MC run header range");
  }
  w.i32(0); // diffuse
  encoding::put_f32(w, 0.0, "MC run header viewcone");
  encoding::put_f32(w, 0.0, "MC run header viewcone");
  encoding::put_f32(w, h.e_min_tev, "MC run header energy range");
  encoding::put_f32(w, h.e_max_tev, "MC run header energy range");
  for (int i = 0; i < 5; ++i) { // spectral index and magnetic field
    encoding::put_f32(w, 0.0, "MC run header spectrum");
  }
  w.i32(0); // atmosphere
  w.i32(0); // corsika_iact_options
  w.i32(0); // corsika_low_E_model
  w.i32(0); // corsika_high_E_model
  encoding::put_f32(w, 0.0, "MC run header bunch size");
  encoding::put_f32(w, 0.0, "MC run header wavelength");
  encoding::put_f32(w, 0.0, "MC run header wavelength");
  w.i32(0); // corsika_low_E_detail
  w.i32(0); // corsika_high_E_detail
  return obdeect::stream::make_block(mc_run_header_type, mc_run_header_version, 0, body);
}

inline void write_mc_run_header(std::ostream &out, const McRunHeader &h) {
  obdeect::stream::write_block(out, make_mc_run_header_block(h));
}

// Simulation history (object 75, sim_telarray HistoryMeta, pyeventio HistoryMeta): key/value
// metadata of the simulation. The global block has identifier -1, a telescope block the telescope
// id. Payload: number of items (variable-length integer), then key and value as variable-length
// strings. Values are text, as sim_telarray writes them (metaparam set).
inline constexpr std::uint32_t history_meta_type = 75;
inline constexpr std::uint32_t history_meta_version = 0;
inline constexpr std::int32_t history_global_identifier = -1;

using HistoryValues = std::map<std::string, std::string>;

// Simulation metadata written to the file: global values and the values of each telescope.
struct HistoryMetadata {
  HistoryValues global;
  std::map<std::uint32_t, HistoryValues> telescopes;
};

[[nodiscard]] inline EventioBlock make_history_block(std::int32_t identifier,
                                                     const HistoryValues &values) {
  std::vector<std::uint8_t> body;
  obdeect::stream::ByteWriter w{body};
  encoding::put_uvarint(w, values.size());
  for (const auto &[key, value] : values) {
    if (key.empty()) {
      encoding::fail("history metadata key is empty");
    }
    encoding::put_var_string(w, key);
    encoding::put_var_string(w, value);
  }
  return make_block(history_meta_type, history_meta_version, static_cast<std::uint32_t>(identifier),
                    std::move(body));
}

// The history blocks: global first, then the telescopes in ascending id order. They are
// written as consecutive objects, as sim_telarray does.
inline void write_history(std::ostream &out, const HistoryMetadata &history) {
  obdeect::stream::write_block(out, make_history_block(history_global_identifier, history.global));
  for (const auto &[telescope, values] : history.telescopes) {
    // Telescope ids are 0 to 32767 (small ids): no id is the global identifier -1, none wraps.
    const auto identifier =
        static_cast<std::int32_t>(encoding::small_id(telescope, "telescope id"));
    obdeect::stream::write_block(out, make_history_block(identifier, values));
  }
}

inline EventioBlock make_mc_shower_block(const McShower &s) {
  encoding::require_finite(s.energy_gev, "MC shower energy");
  // hessio stores the primary energy in TeV (the stream carries GeV).
  encoding::require_finite(s.azimuth_rad, "MC shower azimuth");
  encoding::require_finite(s.altitude_rad, "MC shower altitude");
  encoding::require_finite(s.first_interaction_m, "MC shower first interaction height");
  std::vector<std::uint8_t> body;
  obdeect::stream::ByteWriter w(body);
  w.i32(s.primary_id);
  encoding::put_f32(w, s.energy_gev / 1000.0, "MC shower energy");
  encoding::put_f32(w, s.azimuth_rad, "MC shower azimuth");
  encoding::put_f32(w, s.altitude_rad, "MC shower altitude");
  encoding::put_f32(w, 0.0, "MC shower depth");
  encoding::put_f32(w, s.first_interaction_m, "MC shower first interaction height");
  encoding::put_f32(w, 0.0, "MC shower xmax");
  encoding::put_f32(w, 0.0, "MC shower hmax");
  encoding::put_f32(w, 0.0, "MC shower emax");
  encoding::put_f32(w, 0.0, "MC shower cmax");
  w.i16(0); // no longitudinal profiles
  return obdeect::stream::make_block(mc_shower_type, mc_shower_version, s.shower, body);
}

// MC event (2021, v2, hessio `write_simtel_mc_event`): the shower number, the core position (m,
// hessio frame) and the array weight (1: the event is one use of its shower). Identifier = event
// id. It starts the event for eventio's reader, so it comes after the shower and before the other
// MC blocks.
inline EventioBlock make_mc_event_block(std::uint32_t event_id, const McShower &s) {
  std::vector<std::uint8_t> body;
  obdeect::stream::ByteWriter w(body);
  w.i32(static_cast<std::int32_t>(s.shower));
  encoding::put_f32(w, s.core_x_m, "MC event core x");
  encoding::put_f32(w, s.core_y_m, "MC event core y");
  encoding::put_f32(w, 1.0, "MC event array weight");
  return obdeect::stream::make_block(mc_event_type, mc_event_version, event_id, body);
}

// One entry per telescope of the array, in the order of the array's telescopes (the reader maps
// the index to the telescope). The photons after the atmosphere (photons_atm), the 300-600 nm and
// the 400 nm photon counts are not derivable in the camera (the atmosphere is applied upstream and
// the camera does not keep the wavelength sums): zero. Pixel-level photo-electrons are not
// written (sim_telarray writes them on request only).
inline EventioBlock make_mc_pe_sum_block(std::uint32_t shower, std::uint32_t event_id,
                                         const std::vector<McPeSum> &telescopes) {
  const std::size_t n = telescopes.size();
  if (n > 0x7fffffffU) {
    encoding::fail("too many telescopes for a photo-electron sum");
  }
  std::vector<std::uint8_t> body;
  obdeect::stream::ByteWriter w(body);
  w.i32(static_cast<std::int32_t>(shower));
  w.i32(static_cast<std::int32_t>(n));
  for (const McPeSum &t : telescopes) {
    w.i32(t.npe);
  }
  for (std::size_t i = 0; i < n; ++i) {
    w.i32(0); // pixel-level data is not written
  }
  for (const McPeSum &t : telescopes) {
    encoding::put_f32(w, t.photons, "photons");
  }
  for (std::size_t i = 0; i < n; ++i) {
    encoding::put_f32(w, 0.0, "photons after the atmosphere (not derived)");
  }
  for (std::size_t i = 0; i < n; ++i) {
    encoding::put_f32(w, 0.0, "photons (3-6 eV)");
  }
  for (const McPeSum &t : telescopes) {
    encoding::put_f32(w, t.photons_atm_qe, "photons after QE");
  }
  for (std::size_t i = 0; i < n; ++i) {
    encoding::put_f32(w, 0.0, "photons (400 nm)");
  }
  return obdeect::stream::make_block(mc_pe_sum_type, mc_pe_sum_version, event_id, body);
}

// The MC shower block is written once per shower: a reused shower (its later array events)
// carries only the MC event and the photo-electron sum, as in sim_telarray. `pe_sum` is false for
// an event without a triggered telescope: its photo-electron sum is not written (sim_telarray).
inline void write_mc_event(std::ostream &out, std::uint32_t event_id, const McShower &shower,
                           const std::vector<McPeSum> &telescopes, bool shower_block,
                           bool pe_sum = true,
                           const std::vector<PhotoelectronRecord> &pe_lists = {}) {
  if (shower_block) {
    obdeect::stream::write_block(out, make_mc_shower_block(shower));
  }
  obdeect::stream::write_block(out, make_mc_event_block(event_id, shower));
  // Telescope data (1204) between the MC event and the photo-electron sum (sim_telarray order).
  if (const auto data = encoding::make_telescope_data_block(event_id, pe_lists); data) {
    obdeect::stream::write_block(out, *data);
  }
  if (pe_sum) {
    obdeect::stream::write_block(out, make_mc_pe_sum_block(shower.shower, event_id, telescopes));
  }
}

inline void write_array_event(std::ostream &out, std::uint32_t event_id,
                              const ArrayTriggerConfig &config, const ArrayDecision &decision,
                              const std::vector<TelescopeSummary> &summaries,
                              const std::vector<TelescopeReadout> &readouts) {
  obdeect::stream::write_block(out,
                               make_array_event(event_id, config, decision, summaries, readouts));
}

// Calibration event (2028, v0, hessio `write_simtel_calib_event`): the array event (2010) of a
// calibration run, wrapped in a container whose identifier is the calibration type (0 dark, 1
// pedestal, 2 LED in the lid, 2 + n flat-field source n; see docs/camera/eventio.md). The payload
// is the same array event as write_array_event writes.
inline EventioBlock make_calibration_event(std::uint32_t calibration_type, std::uint32_t event_id,
                                           const ArrayTriggerConfig &config,
                                           const ArrayDecision &decision,
                                           const std::vector<TelescopeSummary> &summaries,
                                           const std::vector<TelescopeReadout> &readouts) {
  return obdeect::stream::make_container(
      calibration_event_type, 0, calibration_type,
      {make_array_event(event_id, config, decision, summaries, readouts)});
}

inline void write_calibration_event(std::ostream &out, std::uint32_t calibration_type,
                                    std::uint32_t event_id, const ArrayTriggerConfig &config,
                                    const ArrayDecision &decision,
                                    const std::vector<TelescopeSummary> &summaries,
                                    const std::vector<TelescopeReadout> &readouts) {
  obdeect::stream::write_block(out, make_calibration_event(calibration_type, event_id, config,
                                                           decision, summaries, readouts));
}

} // namespace obdeect::camera::eventio_output
