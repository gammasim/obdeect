#pragma once

// Reader of the EventIO instrument objects in the hessio layout (docs/camera/eventio.md):
// run header, telescope descriptions (2002-2008, 2022, 2023), array events (2010) with the central
// event (2009), telescope events (2200 + id) with header (2011), ADC sums (2012) and ADC samples
// (2013), calibration events (2028: dark, pedestal, LED and flat-field laser runs, each wrapping
// one array event), tracking positions (2100 + id), and the MC truth of an event: telescope data
// (1204) with the photo-electron lists (1208) and the photo-electron sum (2026). Framing comes from
// the stream component (EventioReader, parse_item_header, ByteReader, require_payload_end in
// obdeect/stream/eventio.hpp); the payload decoders and the EventIO varint are here.
// Little-endian data, standard library only.
//
// Rules. A top-level object or a sub-object whose type is not decoded here is skipped and counted
// (InstrumentFile::skipped). A decoded object whose version is not one this reader knows is
// rejected with std::runtime_error. So is one whose layout this reader does not decode (zero-
// suppressed ADC data, curved focal surfaces, pointing corrections); with
// ReadOptions::skip_unsupported set, such objects are skipped and counted in
// InstrumentFile::unsupported instead. Payloads that do not match their layout (counts beyond the
// payload, trailing bytes, inconsistent sums) always throw std::runtime_error.
//
// Versions read and their sources are listed in docs/camera/eventio.md ("Objects read").

#include "obdeect/camera/eventio_output.hpp"

#include "obdeect/stream/eventio.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <istream>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace obdeect::camera::eventio_input {

using obdeect::stream::ByteReader;
using obdeect::stream::EventioBlock;
using obdeect::stream::EventioReader;

// Versions of the objects this reader decodes that are not written by eventio_output.hpp (the
// written ones are in eventio_output.hpp). Pixel settings v3, camera settings v4 and v5, telescope
// header v4 etc. are listed where they are checked (add_description and read_instrument).
inline constexpr std::uint32_t array_event_version = 0;
// Calibration event container (hessio IO_TYPE_SIMTEL_CALIBEVENT, 2028, v0): the identifier is the
// calibration type, the payload one array event (2010).
inline constexpr std::uint32_t calibration_event_type = 2028;
inline constexpr std::uint32_t calibration_event_version = 0;
inline constexpr std::uint32_t disabled_pixels_version = 0;
inline constexpr std::uint32_t software_settings_version = 0;
inline constexpr std::uint32_t pointing_correction_version = 0;
inline constexpr std::uint32_t drive_settings_version = 0;
inline constexpr std::uint32_t tracking_position_version = 0;
inline constexpr std::uint32_t telescope_data_version = 0;

// MC truth types (hessio io_hess.h `IO_TYPE_SIMTEL_MC_PE_SUM`, corsika/mc_tel.h `IO_TYPE_MC_PE`).
inline constexpr std::uint32_t telescope_data_type = 1204;
inline constexpr std::uint32_t photoelectron_list_type = 1208;
inline constexpr std::uint32_t pe_sum_type = 2026;
inline constexpr std::uint32_t pe_sum_version = 2;

// Containers: telescope events of 2200 + id and tracking positions of 2100 + id (the id is spread
// over the last two digits and the thousands, as eventio_output::telescope_event_type).
inline constexpr std::uint32_t telescope_event_base = 2200;
inline constexpr std::uint32_t tracking_base = 2100;

struct ReadOptions {
  // Skip and count (InstrumentFile::unsupported) the objects whose version or layout is not read,
  // instead of rejecting them.
  bool skip_unsupported{false};
};

struct RunHeader {
  std::int32_t run{};
  std::int32_t time{};          // unix seconds
  std::int32_t run_type{};      // -1: MC run
  std::int32_t tracking_mode{}; // 0: azimuth and altitude
  std::int32_t reverse_flag{};
  float direction_az{};  // rad
  float direction_alt{}; // rad
  float fov_offset_x{};
  float fov_offset_y{};
  float convergence_depth{};
  float convergence_x{};
  float convergence_y{};
  std::vector<std::uint32_t> telescopes;       // ids
  std::vector<std::array<float, 3>> positions; // x, y, z (m), hessio frame
  std::int32_t min_trigger_count{};
  std::int32_t duration{};
  std::string target;
  std::string observer;
};

// Camera settings (2002, v4 or v5). Pixel positions are as stored in the file (for a rotated
// camera, see camera_rotation); v5 adds the effective focal length (0 in v4).
struct CameraSettings {
  std::int32_t n_pixels{};
  float focal_length{};                  // m
  float effective_focal_length{};        // m (v5; 0 in v4)
  std::vector<float> pixel_x;            // m
  std::vector<float> pixel_y;            // m
  std::vector<float> pixel_area;         // m^2
  std::vector<float> pixel_size;         // m, flat-to-flat for hexagons
  std::vector<std::int32_t> pixel_shape; // codes: 0 circle, 2 square, 3 hexagon
  std::int32_t n_mirrors{};
  float mirror_area{};
  float camera_rotation{}; // cam_rot (rad): the pixel positions are rotated by -camera_rotation
  std::int32_t curved_surface{};   // 1: pixels on a curved focal surface
  std::int32_t pixels_parallel{1}; // 0: pixel normals given (pixel_nx, pixel_ny)
  std::vector<float> pixel_z;      // m, height of each pixel on a curved surface (0 otherwise)
  std::vector<float> pixel_nx, pixel_ny; // pixel normal slopes when not parallel (else empty)
};

// Camera organisation (2003, v1): electronics mapping and trigger sectors.
struct CameraOrganisation {
  std::int32_t n_pixels{};
  std::int32_t n_drawers{};
  std::int32_t n_gains{};
  std::int32_t n_sectors{};
  std::vector<std::int16_t> module;               // per pixel
  std::vector<std::int16_t> card;                 // [pixel][gain]
  std::vector<std::int16_t> chip;                 // [pixel][gain]
  std::vector<std::int16_t> channel;              // [pixel][gain]
  std::vector<std::vector<std::int16_t>> sectors; // per pixel: sector ids as written
  std::vector<std::uint8_t> sector_type;          // per sector
  std::vector<float> sector_threshold;            // per sector
  std::vector<float> sector_pixel_threshold;      // per sector
};

// Pixel settings (2004, v1 or v3). v3 adds the per-drawer threshold and ADC window entries, the
// reference pulse shapes (IEEE half precision, decoded to float) and the sum offset.
struct PixelSettings {
  std::int32_t setup_id{};
  std::int32_t trigger_mode{};
  std::int32_t min_pixel_multiplicity{};
  std::vector<std::int32_t> hv_dac;
  std::vector<std::int32_t> threshold_dac; // per drawer (v3)
  std::vector<std::int16_t> adc_start;     // per drawer (v3)
  std::vector<std::int16_t> adc_count;     // per drawer (v3)
  float time_slice{};                      // ns
  std::int32_t sum_bins{};
  float ref_step{};                // ns (v3)
  std::int32_t ref_shapes{};       // (v3)
  std::int32_t ref_shape_length{}; // samples per reference shape (v3)
  std::vector<float> ref_shape;    // [shape][sample] (v3)
  std::int32_t sum_offset{};       // (v3)
};

struct DisabledPixels {
  std::vector<std::int32_t> trigger_disabled;
  std::vector<std::int32_t> hv_disabled;
};

// The 15 int32 fields of camera software settings (2006), in file order.
struct SoftwareSettings {
  std::int32_t dynamic_trigger_mode{};
  std::int32_t dynamic_trigger_threshold{};
  std::int32_t dynamic_hv_mode{};
  std::int32_t dynamic_hv_threshold{};
  std::int32_t data_reduction_mode{};
  std::int32_t zero_suppression_mode{};
  std::int32_t zero_suppression_thresholds{}; // must be 0 (no thresholds are decoded)
  std::int32_t unbiased_scale{};
  std::int32_t dynamic_pedestal_mode{};
  std::int32_t dynamic_pedestal_events{};
  std::int32_t dynamic_pedestal_period{};
  std::int32_t current_monitoring_period{};
  std::int32_t current_report_period{};
  std::int32_t hv_monitoring_period{};
  std::int32_t hv_report_period{};

  bool operator==(const SoftwareSettings &) const = default;
};

// Tracking setup (2008, v0): drive types as int16, the rest as float32 (rad).
struct DriveSettings {
  std::int16_t drive_type_az{};
  std::int16_t drive_type_alt{};
  float zeropoint_az{};
  float zeropoint_alt{};
  float sign_az{};
  float sign_alt{};
  float resolution_az{};
  float resolution_alt{};
  float range_low_az{};
  float range_low_alt{};
  float range_high_az{};
  float range_high_alt{};
  float park_pos_az{};
  float park_pos_alt{};

  bool operator==(const DriveSettings &) const = default;
};

struct PointingCorrection {
  std::int32_t function_type{};
  std::int32_t n_parameters{};
};

// Central event (2009, v3): trigger pattern and data pattern are bit i for the config telescope i.
struct CentralEvent {
  std::int32_t cpu_seconds{};
  std::int32_t cpu_nanoseconds{};
  std::int32_t gps_seconds{};
  std::int32_t gps_nanoseconds{};
  std::uint32_t trigger_pattern{};
  std::uint32_t data_pattern{};
  std::vector<std::uint32_t> triggered_telescopes;
  std::vector<float> trigger_times; // ns, one per triggered telescope
  std::vector<std::uint32_t> telescopes_with_data;
  // Trigger type mask per triggered telescope (hessio teltrg_type_mask; bits 0-3 types, 8-10
  // modifiers; the v3 bits 4-7 are moved to 8-11 as hessio does for versions up to 3).
  std::vector<std::uint32_t> teltrg_type_mask;
  // Per triggered telescope: trigger time of each type (bit -> ns). Filled only when more than
  // one of the bits 0-3 is set, as the hessio layout writes it; otherwise empty.
  std::vector<std::map<std::uint32_t, float>> type_trigger_times;
  float azimuth{};         // rad
  float altitude{};        // rad
  float wavefront_speed{}; // cm/ns
};

// Telescope event header (2011, v4).
struct TelescopeHeader {
  std::int32_t local_count{};
  std::int32_t global_count{};
  std::int32_t cpu_seconds{};
  std::int32_t cpu_nanoseconds{};
  std::int32_t gps_seconds{};
  std::int32_t gps_nanoseconds{};
  std::uint8_t trigger_source{};                // low byte of the trigger word (1: internal)
  std::vector<std::int32_t> trigger_sectors;    // trigger sector ids (word bit 8)
  std::vector<float> trigger_sector_times;      // ns, one per sector (word bit 10 with bit 8)
  std::vector<std::int32_t> physical_addresses; // (word bit 9)
  float readout_time{};                         // ns
  float relative_trigger_time{};                // ns
  std::int32_t start_readout{};                 // sample index on the trace grid
};

// ADC sums (2012, v3): sums[gain * n_pixels + pixel], raw sums of the samples.
struct AdcSums {
  std::uint32_t n_gains{};
  std::uint32_t n_pixels{};
  std::vector<std::int64_t> sums;
};

// ADC samples (2013, v3): samples[(gain * n_pixels + pixel) * n_samples + sample].
struct AdcSamples {
  std::uint32_t n_gains{};
  std::uint32_t n_pixels{};
  std::uint32_t n_samples{};
  std::vector<std::uint16_t> samples;
};

struct TelescopeEvent {
  std::uint32_t telescope{};
  std::optional<TelescopeHeader> header;
  std::optional<AdcSums> adc_sums;
  std::optional<AdcSamples> adc_samples;
};

struct TrackingPosition {
  std::uint32_t telescope{};
  float azimuth{};  // rad, raw
  float altitude{}; // rad, raw
};

// Photo-electron list of one telescope (1208, v2 or v3; hessio corsika/io_simtel.c
// read_photo_electrons). The identifier is 1000 * array + (telescope id - 1). Times are the
// arrival times of the photo-electrons at the camera (ns), stored pixel after pixel in the order of
// `pixels`.
struct PhotoElectronList {
  std::uint32_t array{};
  std::uint32_t telescope{};
  std::int32_t npe{}; // total number of photo-electrons (negative: not filled)
  std::uint32_t n_pixels{};
  std::uint16_t flags{}; // bit 0 amplitudes, bit 1 NSB photo-electrons, bit 2 photon counts
  std::vector<std::uint32_t> pixels;        // pixels with photo-electrons, in file order
  std::vector<std::uint32_t> counts;        // photo-electrons per listed pixel
  std::vector<float> times;                 // ns, all photo-electrons (pixel after pixel)
  std::vector<float> amplitudes;            // mean photo-electron amplitudes (flags bit 0)
  std::vector<std::uint32_t> photon_pixels; // pixels with photons (flags bit 2)
  std::vector<std::uint32_t> photon_counts; // photons per listed pixel (flags bit 2)
};

// Photo-electron numbers per pixel of one telescope (2026, v2; hessio
// hess/io_hess.c write_simtel_mc_pe_sum). The telescope index is the position in the array's
// telescope list (the array index; telescope id = index + 1 for the usual numbering).
struct PixelCount {
  std::uint32_t pixel{};
  std::int32_t pe{};
};
struct PhotoElectronSum {
  std::int32_t shower_num{};
  std::vector<std::int32_t> num_pe;              // per telescope index
  std::vector<std::int32_t> num_pixels;          // per telescope index
  std::vector<std::vector<PixelCount>> pixel_pe; // per telescope index, non-empty pixels
  std::vector<float> photons;                    // per telescope index
  std::vector<float> photons_atm;
  std::vector<float> photons_atm_3_6;
  std::vector<float> photons_atm_qe;
  std::vector<float> photons_atm_400;
};

// MC truth of one array event: the photo-electron lists of its telescopes and the photo-electron
// sum.
struct McEvent {
  std::vector<PhotoElectronList> photoelectrons;
  std::optional<PhotoElectronSum> pe_sum;
};

struct ArrayEvent {
  std::uint32_t event_id{};
  std::optional<CentralEvent> central;
  std::vector<TelescopeEvent> telescopes;
  std::vector<TrackingPosition> tracking;
  std::optional<McEvent> mc; // MC truth with the same event id, if the file has it
};

// Calibration event (2028): an array event of a calibration run. calibration_type is the hessio
// type: 0 dark (lid closed), 1 pedestal (lid open), 2 LED in the lid, 2 + n flat-field laser or
// LED source n (hessio extract_hess.c, `--dark`, `--pedestal`, `--led`, `--laser n`).
struct CalibrationEvent {
  std::uint32_t calibration_type{};
  ArrayEvent event; // no MC truth: calibration photo-electron lists (2034) are skipped
};

// Camera monitoring (2022 v0): only the pedestal and noise part (part mask 0x04) is read.
// pedestal is the sum over n_ped_slices samples, [gain][pixel]; noise is in counts.
struct CameraMonitoring {
  std::int32_t n_pixels{};
  std::int32_t n_gains{};
  std::int32_t n_ped_slices{};
  std::vector<float> pedestal;
  std::vector<float> noise;
};

// Laser calibration (2023 v3): per gain and pixel the factor from the sum of the
// pedestal-subtracted samples to photoelectrons, the time calibration (ns) and the flat-fielding;
// per gain the maximum integration and pulse-time fractions.
struct LaserCalibration {
  std::int32_t n_pixels{};
  std::int32_t n_gains{};
  std::int32_t lascal_id{};
  std::vector<float> calib;
  std::vector<float> max_int_frac;
  std::vector<float> max_pixtm_frac;
  std::vector<float> tm_calib;
  std::vector<float> flat_fielding;
};

// Description blocks of one telescope (2002-2008, 2022, 2023).
struct TelescopeDescription {
  std::uint32_t telescope{};
  std::optional<CameraSettings> camera;
  std::optional<CameraOrganisation> organisation;
  std::optional<PixelSettings> pixel_settings;
  std::optional<DisabledPixels> disabled_pixels;
  std::optional<SoftwareSettings> software_settings;
  std::optional<DriveSettings> drive_settings;
  std::optional<PointingCorrection> pointing_correction;
  std::optional<CameraMonitoring> monitoring;
  std::optional<LaserCalibration> laser_calibration;
};

struct InstrumentFile {
  std::optional<RunHeader> run;
  std::map<std::uint32_t, TelescopeDescription> telescopes; // by telescope id
  std::vector<ArrayEvent> events;
  std::vector<CalibrationEvent> calibration_events;  // in file order
  std::map<std::uint32_t, McEvent> mc_without_event; // MC truth without an array event
  std::map<std::uint32_t, std::uint64_t> skipped;    // object type -> count
  std::map<std::pair<std::uint32_t, std::uint32_t>, std::uint64_t>
      unsupported; // (type, version) -> count, with ReadOptions::skip_unsupported
};

namespace detail {

[[noreturn]] inline void fail(const std::string &what) {
  throw std::runtime_error("EventIO input: " + what);
}

// An object of a known type whose version is read, but whose layout is not decoded (for example a
// zero-suppressed ADC block). Skipped with ReadOptions::skip_unsupported, otherwise an error.
struct UnsupportedLayout : std::runtime_error {
  using std::runtime_error::runtime_error;
};

[[noreturn]] inline void unsupported_layout(const std::string &what) {
  throw UnsupportedLayout("EventIO input: " + what + " is not decoded");
}

// A decoded-object view: header fields and the payload bytes (the stream's block, or a sub-object
// of a container, borrowed from the container's bytes).
struct Object {
  std::uint32_t type{};
  std::uint32_t version{};
  std::uint32_t ident{};
  const std::uint8_t *body{};
  std::size_t size{};
};

inline Object object_of(const EventioBlock &block) {
  return Object{block.type, block.version, block.ident, block.body.data(), block.body.size()};
}

// Sub-objects of a container payload, in file order. Uses the stream's item header parser.
inline std::vector<Object> items_of(const Object &container) {
  std::vector<Object> out;
  std::size_t pos = 0;
  while (pos < container.size) {
    const obdeect::stream::detail::ItemHeader h =
        obdeect::stream::detail::parse_item_header(container.body + pos, container.size - pos);
    if (h.length > container.size - pos - h.size) {
      fail("sub-object exceeds its container");
    }
    out.push_back(Object{h.type, h.version, h.ident, container.body + pos + h.size,
                         static_cast<std::size_t>(h.length)});
    pos += h.size + static_cast<std::size_t>(h.length);
  }
  return out;
}

// Unsigned EventIO varint (var_int): the leading one bits of the first byte give the length n in
// bytes, n bytes carry 7 n bits, big-endian; 0xFF is followed by eight bytes.
inline std::uint64_t read_uvarint(ByteReader &in) {
  const auto first = static_cast<std::uint8_t>(in.take(1));
  std::size_t ones = 0;
  while (ones < 8 && (first & (0x80U >> ones)) != 0) {
    ++ones;
  }
  if (ones == 8) {
    std::uint64_t value = 0;
    for (int i = 0; i < 8; ++i) {
      value = (value << 8) | in.take(1);
    }
    return value;
  }
  const std::size_t n = ones + 1;
  std::uint64_t value = first & ((1U << (8 - n)) - 1U);
  for (std::size_t i = 1; i < n; ++i) {
    value = (value << 8) | in.take(1);
  }
  return value;
}

// Signed varint: v >= 0 is stored as 2 v, v < 0 as -2 v - 1.
inline std::int64_t read_svarint(ByteReader &in) {
  const std::uint64_t u = read_uvarint(in);
  return (u & 1U) != 0 ? -static_cast<std::int64_t>(u >> 1) - 1 : static_cast<std::int64_t>(u >> 1);
}

// Differential array: each element is the signed varint difference to its predecessor.
inline void read_differential(ByteReader &in, std::size_t n, std::int64_t *out) {
  if (n > in.remaining()) {
    fail("differential array exceeds its payload");
  }
  std::int64_t value = 0;
  for (std::size_t i = 0; i < n; ++i) {
    value += read_svarint(in);
    out[i] = value;
  }
}

// Count from the payload, checked against the bytes that remain (each element takes at least
// bytes_each bytes).
inline std::size_t checked_count(std::int64_t n, std::size_t remaining, std::size_t bytes_each,
                                 const char *what) {
  if (n < 0 || static_cast<std::uint64_t>(n) * bytes_each > remaining) {
    fail(std::string(what) + " count does not match the payload");
  }
  return static_cast<std::size_t>(n);
}

inline std::string read_string(ByteReader &in) {
  const std::size_t n = checked_count(in.i16(), in.remaining(), 1, "string");
  std::string s;
  s.reserve(n);
  for (std::size_t i = 0; i < n; ++i) {
    s.push_back(static_cast<char>(in.take(1)));
  }
  return s;
}

// IEEE 754 half precision (hessio sfloat, eventio_basic/eventio.c dbl_from_sfloat) to float.
inline float float_of_half(std::uint16_t h) {
  const bool negative = (h & 0x8000U) != 0;
  const int exponent = (h >> 10) & 0x1F;
  const int mantissa = h & 0x3FF;
  float v = 0.0F;
  if (exponent == 0) {
    v = std::ldexp(static_cast<float>(mantissa), -24);
  } else if (exponent < 31) {
    v = std::ldexp(1.0F + static_cast<float>(mantissa) / 1024.0F, exponent - 15);
  } else {
    v = mantissa == 0 ? std::numeric_limits<float>::infinity()
                      : std::numeric_limits<float>::quiet_NaN();
  }
  return negative ? -v : v;
}

inline std::uint32_t unsigned_id(std::int64_t id, const char *what) {
  if (id < 0) {
    fail(std::string(what) + " is negative");
  }
  return static_cast<std::uint32_t>(id);
}

inline void require_end(const ByteReader &in, const char *what) {
  obdeect::stream::require_payload_end(in, what);
}

// Versions: a known version decodes; another one is rejected or, with skip_unsupported,
// counted and skipped.
inline bool version_in(const Object &o, std::initializer_list<std::uint32_t> expected,
                       const ReadOptions &options, InstrumentFile &file) {
  if (std::find(expected.begin(), expected.end(), o.version) != expected.end()) {
    return true;
  }
  if (!options.skip_unsupported) {
    fail("object " + std::to_string(o.type) + " version " + std::to_string(o.version) +
         " is not supported");
  }
  ++file.unsupported[{o.type, o.version}];
  return false;
}

inline bool version_ok(const Object &o, std::uint32_t expected, const ReadOptions &options,
                       InstrumentFile &file) {
  return version_in(o, {expected}, options, file);
}

// Telescope id of a container type: type = base + id % 100 + 1000 * (id / 100).
inline bool is_container_of(std::uint32_t type, std::uint32_t base) {
  return type >= base && (type - base) % 1000 < 100;
}
inline std::uint32_t id_of_container(std::uint32_t type, std::uint32_t base) {
  const std::uint32_t x = type - base;
  return (x / 1000) * 100 + x % 1000;
}

// Runs decode(); an UnsupportedLayout is counted and skipped with ReadOptions::skip_unsupported.
template <class Decode>
void decode_or_count(const Object &o, const ReadOptions &options, InstrumentFile &file,
                     Decode &&decode) {
  try {
    decode();
  } catch (const UnsupportedLayout &) {
    if (!options.skip_unsupported) {
      throw;
    }
    ++file.unsupported[{o.type, o.version}];
  }
}

RunHeader decode_run_header(const Object &o) {
  ByteReader in{o.body, o.size};
  RunHeader r;
  r.run = in.i32();
  r.time = in.i32();
  r.run_type = in.i32();
  r.tracking_mode = in.i32();
  r.reverse_flag = in.i32();
  r.direction_az = in.f32();
  r.direction_alt = in.f32();
  r.fov_offset_x = in.f32();
  r.fov_offset_y = in.f32();
  r.convergence_depth = in.f32();
  r.convergence_x = in.f32();
  r.convergence_y = in.f32();
  const std::size_t n = checked_count(in.i32(), in.remaining(), 14, "telescope");
  for (std::size_t i = 0; i < n; ++i) {
    r.telescopes.push_back(unsigned_id(in.i16(), "telescope id"));
  }
  for (std::size_t i = 0; i < n; ++i) {
    std::array<float, 3> p{};
    p[0] = in.f32();
    p[1] = in.f32();
    p[2] = in.f32();
    r.positions.push_back(p);
  }
  r.min_trigger_count = in.i32();
  r.duration = in.i32();
  r.target = read_string(in);
  r.observer = read_string(in);
  require_end(in, "run header");
  return r;
}

// Camera settings, v4 (no effective focal length) and v5 (hessio io_hess.c).
CameraSettings decode_camera_settings(const Object &o) {
  ByteReader in{o.body, o.size};
  CameraSettings c;
  c.n_pixels = in.i32();
  // Each pixel takes at least its x and y (a common shape adds no per-pixel bytes).
  const std::size_t n = checked_count(c.n_pixels, in.remaining(), 8, "pixel");
  c.focal_length = in.f32();
  if (o.version >= 5) {
    c.effective_focal_length = in.f32();
  }
  for (std::size_t i = 0; i < n; ++i) {
    c.pixel_x.push_back(in.f32());
  }
  for (std::size_t i = 0; i < n; ++i) {
    c.pixel_y.push_back(in.f32());
  }
  // hessio: curved surface and parallel-pixel flags (nonzero: parallel), then pixel heights on a
  // curved surface and pixel normal slopes for tilted pixels (eventio layout, simtel camera 2002).
  const std::int64_t curved = read_svarint(in);
  const std::int64_t parallel = read_svarint(in);
  c.curved_surface = curved != 0 ? 1 : 0;
  c.pixels_parallel = parallel != 0 ? 1 : 0;
  if (curved != 0) {
    for (std::size_t i = 0; i < n; ++i) {
      c.pixel_z.push_back(in.f32());
    }
  } else {
    c.pixel_z.assign(n, 0.0F);
  }
  if (parallel == 0) {
    for (std::size_t i = 0; i < n; ++i) {
      c.pixel_nx.push_back(in.f32());
    }
    for (std::size_t i = 0; i < n; ++i) {
      c.pixel_ny.push_back(in.f32());
    }
  }
  const std::int64_t common_shape = read_svarint(in);
  if (common_shape == 1) {
    // One shape, area and size for all pixels (hessio io_hess.c: one value each).
    const auto shape = static_cast<std::int32_t>(read_svarint(in));
    const float area = in.f32();
    const float size = in.f32();
    c.pixel_shape.assign(n, shape);
    c.pixel_area.assign(n, area);
    c.pixel_size.assign(n, size);
  } else if (common_shape == 0) {
    for (std::size_t i = 0; i < n; ++i) {
      c.pixel_shape.push_back(static_cast<std::int32_t>(read_svarint(in)));
    }
    for (std::size_t i = 0; i < n; ++i) {
      c.pixel_area.push_back(in.f32());
    }
    for (std::size_t i = 0; i < n; ++i) {
      c.pixel_size.push_back(in.f32());
    }
  } else {
    fail("camera settings: common pixel shape flag must be 0 or 1");
  }
  c.n_mirrors = in.i32();
  c.mirror_area = in.f32();
  c.camera_rotation = in.f32();
  require_end(in, "camera settings");
  return c;
}

// Camera organisation v1 (hessio io_hess.c writer and reader): int32 header,
// int16 electronics mapping, per pixel an int16 count and int16 sector ids, then the sector table
// (uint8 type, float32 threshold, float32 pixel threshold per sector).
CameraOrganisation decode_camera_organisation(const Object &o) {
  ByteReader in{o.body, o.size};
  CameraOrganisation c;
  c.n_pixels = in.i32();
  c.n_drawers = in.i32();
  c.n_gains = in.i32();
  c.n_sectors = in.i32();
  const std::size_t n = checked_count(c.n_pixels, in.remaining(), 4, "pixel");
  const std::size_t per_gain =
      checked_count(static_cast<std::int64_t>(n) * c.n_gains, in.remaining(), 6, "pixel and gain");
  for (std::size_t i = 0; i < n; ++i) {
    c.module.push_back(in.i16());
  }
  for (std::size_t i = 0; i < per_gain; ++i) {
    c.card.push_back(in.i16());
  }
  for (std::size_t i = 0; i < per_gain; ++i) {
    c.chip.push_back(in.i16());
  }
  for (std::size_t i = 0; i < per_gain; ++i) {
    c.channel.push_back(in.i16());
  }
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t k = checked_count(in.i16(), in.remaining(), 2, "sector of a pixel");
    std::vector<std::int16_t> ids;
    for (std::size_t j = 0; j < k; ++j) {
      ids.push_back(in.i16());
    }
    c.sectors.push_back(std::move(ids));
  }
  const std::size_t n_sectors = checked_count(c.n_sectors, in.remaining(), 9, "sector");
  for (std::size_t i = 0; i < n_sectors; ++i) {
    c.sector_type.push_back(static_cast<std::uint8_t>(in.take(1)));
    c.sector_threshold.push_back(in.f32());
    c.sector_pixel_threshold.push_back(in.f32());
  }
  require_end(in, "camera organisation");
  return c;
}

// Pixel settings v1 and v3 (hessio io_hess.c). Drawer entries (thresholds, ADC windows)
// are read for v1 and v3 alike; v3 adds the reference pulse shapes and the sum offset.
PixelSettings decode_pixel_settings(const Object &o) {
  ByteReader in{o.body, o.size};
  PixelSettings p;
  p.setup_id = in.i32();
  p.trigger_mode = in.i32();
  p.min_pixel_multiplicity = in.i32();
  const std::size_t n = checked_count(in.i32(), in.remaining(), 4, "pixel");
  for (std::size_t i = 0; i < n; ++i) {
    p.hv_dac.push_back(in.i32());
  }
  const std::size_t drawers = checked_count(in.i32(), in.remaining(), 4, "drawer");
  for (std::size_t i = 0; i < drawers; ++i) {
    p.threshold_dac.push_back(in.i32());
  }
  if (in.i32() != static_cast<std::int64_t>(drawers)) {
    fail("pixel settings: the drawer count of the ADC windows differs");
  }
  for (std::size_t i = 0; i < drawers; ++i) {
    p.adc_start.push_back(in.i16());
  }
  for (std::size_t i = 0; i < drawers; ++i) {
    p.adc_count.push_back(in.i16());
  }
  p.time_slice = in.f32();
  p.sum_bins = in.i32();
  if (o.version >= 3) {
    p.ref_shapes = static_cast<std::int32_t>(read_svarint(in));
    p.ref_shape_length = static_cast<std::int32_t>(read_svarint(in));
    p.ref_step = in.f32();
    if (p.ref_shapes < 0 || p.ref_shape_length < 0) {
      fail("pixel settings: negative reference pulse shape count");
    }
    const std::size_t nr =
        checked_count(static_cast<std::int64_t>(p.ref_shapes) * p.ref_shape_length, in.remaining(),
                      2, "reference pulse shape sample");
    for (std::size_t i = 0; i < nr; ++i) {
      p.ref_shape.push_back(float_of_half(static_cast<std::uint16_t>(in.take(2))));
    }
    p.sum_offset = in.i32();
  }
  require_end(in, "pixel settings");
  return p;
}

DisabledPixels decode_disabled_pixels(const Object &o) {
  ByteReader in{o.body, o.size};
  DisabledPixels d;
  std::size_t n = checked_count(in.i32(), in.remaining(), 4, "trigger disabled pixel");
  for (std::size_t i = 0; i < n; ++i) {
    d.trigger_disabled.push_back(in.i32());
  }
  n = checked_count(in.i32(), in.remaining(), 4, "HV disabled pixel");
  for (std::size_t i = 0; i < n; ++i) {
    d.hv_disabled.push_back(in.i32());
  }
  require_end(in, "disabled pixels");
  return d;
}

// Telescope id of a camera monitoring object: bits 0-7 and bits 24-29 (shifted down by 16); the
// part mask is in bits 8-23 (eventio CameraMonitoring).
std::uint32_t monitoring_telescope(const Object &o) {
  const auto id = static_cast<std::uint32_t>(o.ident);
  return (id & 0xFFU) | ((id & 0x3F000000U) >> 16U);
}

CameraMonitoring decode_camera_monitoring(const Object &o) {
  const std::uint32_t parts = (static_cast<std::uint32_t>(o.ident) >> 8U) & 0xFFFFU;
  if (parts != 0x04U) {
    unsupported_layout("camera monitoring parts other than pedestal and noise");
  }
  ByteReader in{o.body, o.size};
  CameraMonitoring m;
  static_cast<void>(in.i16()); // known parts
  static_cast<void>(in.i16()); // new parts
  static_cast<void>(in.i32()); // monitor id
  static_cast<void>(in.i32()); // time: seconds
  static_cast<void>(in.i32()); // time: nanoseconds
  static_cast<void>(in.i16()); // n_sectors
  m.n_pixels = in.i16();
  static_cast<void>(in.i16()); // n_drawers
  m.n_gains = in.i16();
  static_cast<void>(in.i32()); // pedestal time: seconds
  static_cast<void>(in.i32()); // nanoseconds
  m.n_ped_slices = in.i16();
  const std::size_t n = checked_count(static_cast<std::int64_t>(m.n_pixels) * m.n_gains,
                                      in.remaining(), 8, "pedestal value");
  for (std::size_t i = 0; i < n; ++i) {
    m.pedestal.push_back(in.f32());
  }
  for (std::size_t i = 0; i < n; ++i) {
    m.noise.push_back(in.f32());
  }
  require_end(in, "camera monitoring");
  return m;
}

LaserCalibration decode_laser_calibration(const Object &o) {
  ByteReader in{o.body, o.size};
  LaserCalibration c;
  c.n_pixels = static_cast<std::uint16_t>(in.i16());
  c.n_gains = in.i16();
  c.lascal_id = in.i32();
  const std::size_t n = checked_count(static_cast<std::int64_t>(c.n_pixels) * c.n_gains,
                                      in.remaining(), 12, "laser calibration value");
  const auto read = [&](std::vector<float> &v, std::size_t count) {
    for (std::size_t i = 0; i < count; ++i) {
      v.push_back(in.f32());
    }
  };
  read(c.calib, n);
  read(c.max_int_frac, static_cast<std::size_t>(c.n_gains));
  read(c.max_pixtm_frac, static_cast<std::size_t>(c.n_gains));
  read(c.tm_calib, n);
  read(c.flat_fielding, n);
  require_end(in, "laser calibration");
  return c;
}

SoftwareSettings decode_software_settings(const Object &o) {
  ByteReader in{o.body, o.size};
  SoftwareSettings s;
  s.dynamic_trigger_mode = in.i32();
  s.dynamic_trigger_threshold = in.i32();
  s.dynamic_hv_mode = in.i32();
  s.dynamic_hv_threshold = in.i32();
  s.data_reduction_mode = in.i32();
  s.zero_suppression_mode = in.i32();
  s.zero_suppression_thresholds = in.i32();
  if (s.zero_suppression_thresholds != 0) {
    unsupported_layout("camera software settings with zero-suppression thresholds");
  }
  s.unbiased_scale = in.i32();
  s.dynamic_pedestal_mode = in.i32();
  s.dynamic_pedestal_events = in.i32();
  s.dynamic_pedestal_period = in.i32();
  s.current_monitoring_period = in.i32();
  s.current_report_period = in.i32();
  s.hv_monitoring_period = in.i32();
  s.hv_report_period = in.i32();
  require_end(in, "camera software settings");
  return s;
}

DriveSettings decode_drive_settings(const Object &o) {
  ByteReader in{o.body, o.size};
  DriveSettings d;
  d.drive_type_az = in.i16();
  d.drive_type_alt = in.i16();
  d.zeropoint_az = in.f32();
  d.zeropoint_alt = in.f32();
  d.sign_az = in.f32();
  d.sign_alt = in.f32();
  d.resolution_az = in.f32();
  d.resolution_alt = in.f32();
  d.range_low_az = in.f32();
  d.range_low_alt = in.f32();
  d.range_high_az = in.f32();
  d.range_high_alt = in.f32();
  d.park_pos_az = in.f32();
  d.park_pos_alt = in.f32();
  require_end(in, "tracking setup");
  return d;
}

PointingCorrection decode_pointing_correction(const Object &o) {
  ByteReader in{o.body, o.size};
  PointingCorrection p;
  p.function_type = in.i32();
  p.n_parameters = in.i32();
  if (p.function_type != 0 || p.n_parameters != 0) {
    unsupported_layout("pointing correction other than 'none'");
  }
  require_end(in, "pointing correction");
  return p;
}

// Central event v3 (hessio io_hess.c writer and reader): the masks of all
// triggered telescopes come first, then, for each telescope with more than one of the type bits
// 0-3, one float32 per set type bit.
CentralEvent decode_central_event(const Object &o) {
  ByteReader in{o.body, o.size};
  CentralEvent e;
  e.cpu_seconds = in.i32();
  e.cpu_nanoseconds = in.i32();
  e.gps_seconds = in.i32();
  e.gps_nanoseconds = in.i32();
  e.trigger_pattern = static_cast<std::uint32_t>(in.i32());
  e.data_pattern = static_cast<std::uint32_t>(in.i32());
  const std::size_t n_triggered = checked_count(in.i16(), in.remaining(), 6, "triggered telescope");
  for (std::size_t i = 0; i < n_triggered; ++i) {
    e.triggered_telescopes.push_back(unsigned_id(in.i16(), "telescope id"));
  }
  for (std::size_t i = 0; i < n_triggered; ++i) {
    e.trigger_times.push_back(in.f32());
  }
  const std::size_t n_data = checked_count(in.i16(), in.remaining(), 2, "telescope with data");
  for (std::size_t i = 0; i < n_data; ++i) {
    e.telescopes_with_data.push_back(unsigned_id(in.i16(), "telescope id"));
  }
  for (std::size_t i = 0; i < n_triggered; ++i) {
    e.teltrg_type_mask.push_back(static_cast<std::uint32_t>(read_uvarint(in)));
  }
  // Versions up to 3: bits 4-7 are the bits 8-11 shifted by one hex order of magnitude
  // (hessio io_hess.c applies the same move).
  for (std::uint32_t &mask : e.teltrg_type_mask) {
    mask = (mask & ~0xF0U) | ((mask & 0xF0U) << 4);
  }
  for (const std::uint32_t mask : e.teltrg_type_mask) {
    std::map<std::uint32_t, float> times;
    if (std::popcount(mask & 0xFU) > 1) {
      for (std::uint32_t bit = 0; bit < 4; ++bit) {
        if ((mask & (1U << bit)) != 0) {
          times[bit] = in.f32();
        }
      }
    }
    e.type_trigger_times.push_back(std::move(times));
  }
  // Version 3 adds the wavefront compensation (azimuth, altitude, speed); version 2 does not, and
  // hessio reads it as zero (io_hess.c read_simtel_centralevent).
  if (o.version >= 3) {
    e.azimuth = in.f32();
    e.altitude = in.f32();
    e.wavefront_speed = in.f32();
  }
  require_end(in, "central event");
  return e;
}

// Telescope event header v4 (hessio io_hess.c). The trigger word holds the source in
// its low byte; bit 8: trigger-sector list (count, ids, and with bit 10 one time per sector),
// bit 9: physical-address list. Counts and ids are signed varints (put_scount32).
TelescopeHeader decode_telescope_header(const Object &o) {
  ByteReader in{o.body, o.size};
  TelescopeHeader h;
  h.local_count = in.i32();
  h.global_count = in.i32();
  h.cpu_seconds = in.i32();
  h.cpu_nanoseconds = in.i32();
  h.gps_seconds = in.i32();
  h.gps_nanoseconds = in.i32();
  const auto word = static_cast<std::uint16_t>(in.i16());
  if ((word & ~0x07FFU) != 0) {
    fail("telescope event header: unknown bits in the trigger word");
  }
  h.trigger_source = static_cast<std::uint8_t>(word & 0xFFU);
  if ((word & 0x100U) != 0) {
    const std::size_t n = checked_count(read_svarint(in), in.remaining(), 1, "trigger sector");
    for (std::size_t i = 0; i < n; ++i) {
      h.trigger_sectors.push_back(static_cast<std::int32_t>(read_svarint(in)));
    }
    if ((word & 0x400U) != 0) {
      for (std::size_t i = 0; i < n; ++i) {
        h.trigger_sector_times.push_back(in.f32());
      }
    }
  }
  if ((word & 0x200U) != 0) {
    const std::size_t n = checked_count(read_svarint(in), in.remaining(), 1, "physical address");
    for (std::size_t i = 0; i < n; ++i) {
      h.physical_addresses.push_back(static_cast<std::int32_t>(read_svarint(in)));
    }
  }
  h.readout_time = in.f32();
  h.relative_trigger_time = in.f32();
  h.start_readout = in.i32();
  require_end(in, "telescope event header");
  return h;
}

// The ADC flags of the identifier: zero suppression (bits 0-4), data reduction (5-9), list known
// (10). Only the telescope id (bits 12 and up) is decoded, so these flags must be zero.
std::uint32_t telescope_of_adc(const Object &o) {
  if ((o.ident & 0x7FFU) != 0) {
    unsupported_layout("ADC data with zero suppression, data reduction or a list of known pixels");
  }
  return o.ident >> 12;
}

AdcSums decode_adc_sums(const Object &o) {
  ByteReader in{o.body, o.size};
  AdcSums s;
  const std::size_t n_pixels = checked_count(in.i32(), in.remaining(), 1, "pixel");
  s.n_pixels = static_cast<std::uint32_t>(n_pixels);
  s.n_gains = static_cast<std::uint32_t>(checked_count(in.i16(), in.remaining(), 1, "gain"));
  checked_count(static_cast<std::int64_t>(s.n_gains) * static_cast<std::int64_t>(n_pixels),
                in.remaining(), 1, "gain and pixel");
  s.sums.resize(std::size_t{s.n_gains} * n_pixels);
  for (std::size_t g = 0; g < s.n_gains; ++g) {
    read_differential(in, n_pixels, s.sums.data() + g * n_pixels);
  }
  require_end(in, "ADC sums");
  return s;
}

AdcSamples decode_adc_samples(const Object &o) {
  ByteReader in{o.body, o.size};
  AdcSamples a;
  const std::size_t n_pixels = checked_count(in.i32(), in.remaining(), 1, "pixel");
  const auto n_gains = static_cast<std::size_t>(checked_count(in.i16(), in.remaining(), 1, "gain"));
  const auto n_samples =
      static_cast<std::size_t>(checked_count(in.i16(), in.remaining(), 1, "sample"));
  a.n_gains = static_cast<std::uint32_t>(n_gains);
  a.n_pixels = static_cast<std::uint32_t>(n_pixels);
  a.n_samples = static_cast<std::uint32_t>(n_samples);
  const std::size_t arrays = checked_count(static_cast<std::int64_t>(n_gains * n_pixels),
                                           in.remaining(), 1, "gain and pixel");
  checked_count(static_cast<std::int64_t>(arrays * n_samples), in.remaining(), 1, "sample");
  a.samples.reserve(arrays * n_samples);
  std::vector<std::int64_t> values(n_samples);
  for (std::size_t array = 0; array < arrays; ++array) {
    read_differential(in, n_samples, values.data());
    for (const std::int64_t v : values) {
      if (v < 0 || v > 65535) {
        fail("ADC sample out of the uint16 range");
      }
      a.samples.push_back(static_cast<std::uint16_t>(v));
    }
  }
  require_end(in, "ADC samples");
  return a;
}

TrackingPosition decode_tracking(const Object &o, std::uint32_t telescope) {
  ByteReader in{o.body, o.size};
  TrackingPosition t;
  t.telescope = telescope;
  t.azimuth = in.f32();
  t.altitude = in.f32();
  require_end(in, "tracking position");
  return t;
}

// Counts and stores a sub-object that the container does not decode.
void skip(const Object &o, InstrumentFile &file) { ++file.skipped[o.type]; }

// Pixel index of a photo-electron list: int16 (v2), variable-length count (v3).
std::uint32_t read_pixel_index(ByteReader &in, std::uint32_t version, std::uint32_t n_pixels) {
  std::uint64_t pixel = 0;
  if (version >= 3) {
    pixel = read_uvarint(in);
  } else {
    const std::int16_t v = in.i16();
    if (v < 0) {
      fail("photo-electron list: negative pixel index");
    }
    pixel = static_cast<std::uint64_t>(v);
  }
  if (pixel >= n_pixels) {
    fail("photo-electron list: pixel index out of range");
  }
  return static_cast<std::uint32_t>(pixel);
}

// Photo-electron list (1208, v2/v3; hessio corsika/io_simtel.c writer,
// 2890-3010 reader). Identifier: 1000 * array + (telescope id - 1).
PhotoElectronList decode_photoelectron_list(const Object &o) {
  ByteReader in{o.body, o.size};
  PhotoElectronList p;
  p.array = o.ident / 1000;
  p.telescope = o.ident % 1000 + 1;
  p.npe = in.i32();
  const std::int32_t pixels = in.i32();
  if (pixels < 0) {
    fail("photo-electron list: negative pixel count");
  }
  p.n_pixels = static_cast<std::uint32_t>(pixels);
  p.flags = o.version >= 2 ? static_cast<std::uint16_t>(in.i16()) : std::uint16_t{0};
  const std::size_t nonempty = checked_count(in.i32(), in.remaining(), 6, "photo-electron pixel");
  const std::size_t amplitude_bytes = (p.flags & 1U) != 0 ? 4 : 0;
  std::int64_t total = 0;
  for (std::size_t i = 0; i < nonempty; ++i) {
    const std::uint32_t pixel = read_pixel_index(in, o.version, p.n_pixels);
    const std::size_t count =
        checked_count(in.i32(), in.remaining(), 4 + amplitude_bytes, "photo-electrons of a pixel");
    p.pixels.push_back(pixel);
    p.counts.push_back(static_cast<std::uint32_t>(count));
    for (std::size_t k = 0; k < count; ++k) {
      p.times.push_back(in.f32());
    }
    if (amplitude_bytes != 0) {
      for (std::size_t k = 0; k < count; ++k) {
        p.amplitudes.push_back(in.f32());
      }
    }
    total += static_cast<std::int64_t>(count);
  }
  if (p.npe >= 0 && total != p.npe) {
    fail("photo-electron list: the per-pixel counts do not add up to the total");
  }
  if ((p.flags & 4U) != 0) {
    const std::size_t n_photon = checked_count(in.i32(), in.remaining(), 5, "photon pixel");
    for (std::size_t i = 0; i < n_photon; ++i) {
      p.photon_pixels.push_back(read_pixel_index(in, o.version, p.n_pixels));
      const std::int32_t photons = in.i32();
      if (photons < 0) {
        fail("photo-electron list: negative photon count");
      }
      p.photon_counts.push_back(static_cast<std::uint32_t>(photons));
    }
  }
  require_end(in, "photo-electron list");
  return p;
}

// Photo-electron sum (2026, v2; hessio hess/io_hess.c writer and reader).
PhotoElectronSum decode_photoelectron_sum(const Object &o) {
  ByteReader in{o.body, o.size};
  PhotoElectronSum s;
  s.shower_num = in.i32();
  const std::size_t n =
      checked_count(in.i32(), in.remaining(), 8, "telescope (photo-electron sum)");
  s.num_pe.resize(n);
  s.num_pixels.resize(n);
  s.pixel_pe.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    s.num_pe[i] = in.i32();
  }
  for (std::size_t i = 0; i < n; ++i) {
    s.num_pixels[i] = in.i32();
  }
  for (std::size_t i = 0; i < n; ++i) {
    if (s.num_pe[i] <= 0 || s.num_pixels[i] <= 0) {
      continue;
    }
    const std::size_t k = checked_count(in.i16(), in.remaining(), 6, "pixel (photo-electron sum)");
    std::vector<std::int16_t> ids;
    for (std::size_t j = 0; j < k; ++j) {
      ids.push_back(in.i16());
    }
    for (std::size_t j = 0; j < k; ++j) {
      const std::int32_t pe = in.i32();
      if (ids[j] < 0 || ids[j] >= s.num_pixels[i] || pe < 0) {
        fail("photo-electron sum: pixel or count out of range");
      }
      s.pixel_pe[i].push_back(PixelCount{static_cast<std::uint32_t>(ids[j]), pe});
    }
  }
  auto reals = [&in, n] {
    std::vector<float> v;
    for (std::size_t i = 0; i < n; ++i) {
      v.push_back(in.f32());
    }
    return v;
  };
  s.photons = reals();
  s.photons_atm = reals();
  s.photons_atm_3_6 = reals();
  s.photons_atm_qe = reals();
  s.photons_atm_400 = reals();
  require_end(in, "photo-electron sum");
  return s;
}

// Telescope data (1204, container) of one event: its photo-electron lists (1208); other
// sub-objects are skipped.
void add_telescope_data(const Object &container, const ReadOptions &options, InstrumentFile &file,
                        McEvent &mc) {
  for (const Object &o : items_of(container)) {
    if (o.type == photoelectron_list_type) {
      if (!version_in(o, {2, 3}, options, file)) {
        continue;
      }
      decode_or_count(o, options, file,
                      [&] { mc.photoelectrons.push_back(decode_photoelectron_list(o)); });
    } else {
      skip(o, file);
    }
  }
}

TelescopeEvent decode_telescope_event(const Object &container, const ReadOptions &options,
                                      InstrumentFile &file) {
  TelescopeEvent t;
  t.telescope = id_of_container(container.type, telescope_event_base);
  for (const Object &o : items_of(container)) {
    if (o.type == eventio_output::telescope_event_header_type) {
      if (!version_ok(o, eventio_output::telescope_event_header_version, options, file)) {
        continue;
      }
      if (t.header) {
        fail("telescope event with more than one header");
      }
      if (o.ident != t.telescope) {
        fail("telescope header of telescope " + std::to_string(o.ident) +
             " in the event of telescope " + std::to_string(t.telescope));
      }
      decode_or_count(o, options, file, [&] { t.header = decode_telescope_header(o); });
    } else if (o.type == eventio_output::adc_sums_type) {
      if (!version_ok(o, eventio_output::adc_sums_version, options, file)) {
        continue;
      }
      if (t.adc_sums) {
        fail("telescope event with more than one ADC sums block");
      }
      decode_or_count(o, options, file, [&] {
        if (telescope_of_adc(o) != t.telescope) {
          fail("ADC sums of another telescope in the event of telescope " +
               std::to_string(t.telescope));
        }
        t.adc_sums = decode_adc_sums(o);
      });
    } else if (o.type == eventio_output::adc_samples_type) {
      if (!version_ok(o, eventio_output::adc_samples_version, options, file)) {
        continue;
      }
      if (t.adc_samples) {
        fail("telescope event with more than one ADC samples block");
      }
      decode_or_count(o, options, file, [&] {
        if (telescope_of_adc(o) != t.telescope) {
          fail("ADC samples of another telescope in the event of telescope " +
               std::to_string(t.telescope));
        }
        t.adc_samples = decode_adc_samples(o);
      });
    } else {
      skip(o, file);
    }
  }
  return t;
}

ArrayEvent decode_array_event(const Object &container, const ReadOptions &options,
                              InstrumentFile &file) {
  ArrayEvent e;
  e.event_id = container.ident;
  for (const Object &o : items_of(container)) {
    if (o.type == eventio_output::trigger_information_type) {
      if (!version_in(o, {2, 3}, options, file)) {
        continue;
      }
      if (e.central) {
        fail("array event with more than one central event");
      }
      decode_or_count(o, options, file, [&] { e.central = decode_central_event(o); });
    } else if (is_container_of(o.type, telescope_event_base)) {
      if (!version_ok(o, eventio_output::telescope_event_version, options, file)) {
        continue;
      }
      e.telescopes.push_back(decode_telescope_event(o, options, file));
    } else if (is_container_of(o.type, tracking_base)) {
      if (!version_ok(o, tracking_position_version, options, file)) {
        continue;
      }
      decode_or_count(o, options, file, [&] {
        e.tracking.push_back(decode_tracking(o, id_of_container(o.type, tracking_base)));
      });
    } else {
      skip(o, file);
    }
  }
  return e;
}

// Calibration event (2028). The payload holds one array event (2010); other sub-objects are
// skipped. Returns nothing when that array event has a version that is not read (counted with
// ReadOptions::skip_unsupported).
std::optional<CalibrationEvent> decode_calibration_event(const Object &container,
                                                         const ReadOptions &options,
                                                         InstrumentFile &file) {
  CalibrationEvent c;
  c.calibration_type = container.ident;
  std::optional<ArrayEvent> event;
  for (const Object &o : items_of(container)) {
    if (o.type == eventio_output::array_event_type) {
      if (event) {
        fail("calibration event with more than one array event");
      }
      if (!version_ok(o, array_event_version, options, file)) {
        continue;
      }
      event = decode_array_event(o, options, file);
    } else {
      skip(o, file);
    }
  }
  if (!event) {
    if (!options.skip_unsupported) {
      fail("calibration event of type " + std::to_string(c.calibration_type) +
           " without a readable array event");
    }
    return std::nullopt;
  }
  c.event = std::move(*event);
  return c;
}

template <class T>
void set_description(std::optional<T> &slot, T value, std::uint32_t telescope, const char *what) {
  if (slot) {
    fail(std::string("more than one ") + what + " for telescope " + std::to_string(telescope));
  }
  slot = std::move(value);
}

// Description block (2002-2008, 2022, 2023) of one telescope; other types are skipped.
void add_description(const Object &o, const ReadOptions &options, InstrumentFile &file) {
  using namespace eventio_output;
  bool known = true;
  switch (o.type) {
  case camera_settings_type:
    known = version_in(o, {4, 5}, options, file);
    break;
  case camera_organisation_type:
    known = version_ok(o, 1, options, file);
    break;
  case pixel_settings_type:
    known = version_in(o, {1, 3}, options, file);
    break;
  case disabled_pixels_type:
    known = version_ok(o, disabled_pixels_version, options, file);
    break;
  case camera_software_settings_type:
    known = version_ok(o, software_settings_version, options, file);
    break;
  case tracking_setup_type:
    known = version_ok(o, drive_settings_version, options, file);
    break;
  case pointing_correction_type:
    known = version_ok(o, pointing_correction_version, options, file);
    break;
  case camera_monitoring_type:
    known = version_ok(o, camera_monitoring_version, options, file);
    break;
  case laser_calibration_type:
    known = version_ok(o, laser_calibration_version, options, file);
    break;
  default:
    skip(o, file);
    return;
  }
  if (!known) {
    return;
  }
  const std::uint32_t telescope =
      o.type == camera_monitoring_type ? monitoring_telescope(o) : o.ident;
  TelescopeDescription &d = file.telescopes[telescope];
  d.telescope = telescope;
  decode_or_count(o, options, file, [&] {
    switch (o.type) {
    case camera_settings_type:
      set_description(d.camera, decode_camera_settings(o), telescope, "camera settings");
      break;
    case camera_organisation_type:
      set_description(d.organisation, decode_camera_organisation(o), telescope,
                      "camera organisation");
      break;
    case pixel_settings_type:
      set_description(d.pixel_settings, decode_pixel_settings(o), telescope, "pixel settings");
      break;
    case disabled_pixels_type:
      set_description(d.disabled_pixels, decode_disabled_pixels(o), telescope, "disabled pixels");
      break;
    case camera_software_settings_type:
      set_description(d.software_settings, decode_software_settings(o), telescope,
                      "camera software settings");
      break;
    case tracking_setup_type:
      set_description(d.drive_settings, decode_drive_settings(o), telescope, "drive settings");
      break;
    case pointing_correction_type:
      set_description(d.pointing_correction, decode_pointing_correction(o), telescope,
                      "pointing correction");
      break;
    case camera_monitoring_type:
      set_description(d.monitoring, decode_camera_monitoring(o), telescope, "camera monitoring");
      break;
    case laser_calibration_type:
      set_description(d.laser_calibration, decode_laser_calibration(o), telescope,
                      "laser calibration");
      break;
    default:
      break;
    }
  });
  if (!d.camera && !d.organisation && !d.pixel_settings && !d.disabled_pixels &&
      !d.software_settings && !d.drive_settings && !d.pointing_correction && !d.monitoring &&
      !d.laser_calibration) {
    file.telescopes.erase(telescope);
  }
}

} // namespace detail

// Reads all objects of an EventIO instrument file. Throws std::runtime_error on framing errors,
// on payloads that do not match their layout and, unless options allow it, on unknown versions.
// MC truth (1204, 2026) is attached to the array event with the same event id; MC truth without
// an array event is kept in InstrumentFile::mc_without_event.
inline InstrumentFile read_instrument(std::istream &in, const ReadOptions &options = {}) {
  using namespace eventio_output;
  using namespace detail;
  InstrumentFile file;
  std::map<std::uint32_t, McEvent> mc;
  EventioReader reader{in};
  EventioBlock block;
  while (reader.next(block)) {
    const Object o = object_of(block);
    if (o.type == run_header_type) {
      if (!version_ok(o, run_header_version, options, file)) {
        continue;
      }
      if (file.run) {
        fail("more than one run header (files with several runs are not read)");
      }
      decode_or_count(o, options, file, [&] { file.run = decode_run_header(o); });
    } else if ((o.type >= camera_settings_type && o.type <= tracking_setup_type) ||
               o.type == camera_monitoring_type || o.type == laser_calibration_type) {
      add_description(o, options, file); // 2002-2008, 2022, 2023
    } else if (o.type == array_event_type) {
      if (!version_ok(o, array_event_version, options, file)) {
        continue;
      }
      file.events.push_back(decode_array_event(o, options, file));
    } else if (o.type == calibration_event_type) {
      if (!version_ok(o, calibration_event_version, options, file)) {
        continue;
      }
      if (std::optional<CalibrationEvent> c = decode_calibration_event(o, options, file)) {
        file.calibration_events.push_back(std::move(*c));
      }
    } else if (o.type == telescope_data_type) {
      if (!version_ok(o, telescope_data_version, options, file)) {
        continue;
      }
      add_telescope_data(o, options, file, mc[o.ident]);
    } else if (o.type == pe_sum_type) {
      if (!version_ok(o, pe_sum_version, options, file)) {
        continue;
      }
      McEvent &m = mc[o.ident];
      if (m.pe_sum) {
        fail("more than one photo-electron sum for event " + std::to_string(o.ident));
      }
      decode_or_count(o, options, file, [&] { m.pe_sum = decode_photoelectron_sum(o); });
    } else {
      skip(o, file);
    }
  }
  for (ArrayEvent &e : file.events) {
    const auto it = mc.find(e.event_id);
    if (it != mc.end()) {
      e.mc = std::move(it->second);
      mc.erase(it);
    }
  }
  file.mc_without_event = std::move(mc);
  return file;
}

} // namespace obdeect::camera::eventio_input
