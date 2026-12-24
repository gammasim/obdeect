#pragma once

// Adapters between the photon stream and the CORSIKA IACT EventIO world:
// CORSIKA output to a photon stream (obdeect stream from-corsika) and a photon stream to
// sim_telarray input (obdeect stream to-simtel). Header-only, standard library only.
//
// The receiving sim_telarray run sets its Bypass_Optics mode once for all telescopes; the mode is
// an option of the conversion (bypass_optics, obdeect stream to-simtel --bypass-optics 1, 2 or 3):
//   - 1 (single mirror): camera-frame telescopes of mirror class 1, and telescope-frame telescopes;
//   - 2 (dual mirror): camera-frame telescopes of mirror class 2;
//   - 3 (camera only): camera-frame telescopes of mirror class 1 and 2 (both mirrors bypassed,
//     mode 3 uses the single-mirror convention and keeps the telescope heights).
// A mode is required when the stream has camera-frame or telescope-frame photons, and is an error
// when the stream has none. Each converted telescope is reported with its mode.
// Camera-frame (C) photons are converted per telescope to the Bypass_Optics convention. C is the
// telescope frame T translated along z, so a photon keeps its natural direction: cz < 0 for a dual
// mirror (mirror class 2), cz > 0 for a single mirror. A chunk with a cz column is checked against
// the mirror class (any other sign is an error). The conversion is:
//   - single mirror (modes 1 and 3): (x, y) -> (x, -y), (cx, cy) -> (cx, -cy);
//   - dual mirror (mode 2): the camera rotation by camera_rotation_deg,
//     x' = x cos r + y sin r, y' = y cos r - x sin r (same for cx, cy);
//   - dual mirror in mode 3: no sign change (the single-mirror negation would undo the T frame;
//     the output is the same as before the T-aligned frame was introduced).
//
// Telescope-frame (T) photons are for dual-mirror telescopes only (camera map
// mirror_class 2), e.g. flashers at the camera firing onto the secondary mirror. Each photon
// is written as a bunch at the plane z = 0 of the T frame (through its origin): the
// crossing point of the photon's line with that plane (x, y), the direction (cx, cy), the
// arrival time t + s / c with s the signed path from the emission point to the plane (s < 0 for a
// photon that starts below the plane: the time of the back-extrapolated crossing is earlier), and
// the emission altitude zem (the photon's zem column when it has one, else observation_level_m +
// z). The receiving run needs Bypass_Optics=1. The camera rotation is not used.
//
// Ground (G) and telescope (T) photons must move downwards: cz < 0, or no cz column (cz =
// -sqrt(1 - cx^2 - cy^2)). sim_telarray and the CORSIKA 1205 bunch format do not store the sign
// of cz, so an upward (cz > 0), horizontal (cz = 0) or non-finite cz in these frames is rejected
// with std::invalid_argument naming the frame; such photons are never written as downward ones.
// Ground-frame (G) photons of a sphere run (ground_representation "sphere", docs/stream/format.md)
// start on or inside the telescope sphere of radius telescope_r_m. A downward photon that starts on
// the sphere is written as a plane bunch: its crossing of the plane z = 0 (x, y), the arrival time
// at the crossing, the emission altitude and the direction unchanged; the z and path columns are
// dropped. A downward photon starting inside the sphere cannot be represented and is rejected, as
// an upward one. The run header written is that of a plane run.
// Camera-frame (C) photons are already at the camera entrance. C is the telescope frame
// translated along z, so cz < 0 for a dual mirror and cz > 0 for a single mirror; a cz column is
// checked against the mirror class (require_camera_direction). sim_telarray stores no cz sign.
//
// Camera-frame (C) and telescope-frame (T) chunks without zem get zem = observation_level_m + z;
// a zem column that the photons carry is kept (sim_telarray uses it as the emission altitude).
// TELPOS (1201) heights of the camera-map telescopes (C and T photons) depend on the mode:
// mode 3 keeps the real heights, modes 1 and 2 set z = 0. The reason is the height delay of
// the photon times: in modes 1 and 2 sim_telarray adds it to the photon times itself, so a
// non-zero z moves the pulses out of the readout window; in mode 3 the height changes the
// central trigger time only, which the array trigger needs. Ground-frame telescopes keep their
// height in every mode. The TELPOS block is written unchanged when the stream has no camera map.
//
// A telescope is either listed in the camera map (camera-frame or telescope-frame
// photons) or ground-frame (not listed). Mixing ground frame with the others, or camera
// with telescope frame, for one telescope is rejected, because the TELPOS height and the
// Bypass_Optics mode are per telescope for the whole run.
//
// Streams without CORSIKA blobs (e.g. from light sources) get the headers RUNH, INPUTCFG
// (one line, NSHOW 0), TELPOS, EVTH, TELOFF, EVTE and RUNE synthesised from the run and event
// metadata. Each synthesised header is reported as a warning. The order follows CORSIKA:
// RUNH, INPUTCFG, [ATMPROF], TELPOS, then the events. ATMPROF (1216) is written only when a table
// is given (obdeect stream to-simtel --atmprof): before TELPOS and the first EVTH, with the profile
// number that EVTH names (99 for synthesised headers). INPUTCFG is written at the start of the run
// because the number of events is not known then; sim_telarray ignores NSHOW 0.
//
// Efficiency status (docs/stream/format.md): run efficiency status records apply to every
// telescope, a telescope efficiency status to its telescope and overrides the run efficiency status
// records per factor. A factor is accepted when its state is `applied` and sim_telarray does not
// apply it in the telescope's frame, or when its state is `pending` and sim_telarray applies it in
// that frame. `envelope` is an error for factors sim_telarray applies, because sim_telarray applies
// the full factor, not f/f_env. With camera- or telescope-frame photons `atmosphere` must be
// applied upstream: a status without the factor, or with it pending, is an error unless it is
// listed in `allow_pending`. With ground-frame photons `atmosphere` is accepted in any state:
// sim_telarray applies its transmission table, which must then be all-zero when
// the atmosphere was applied upstream. A factor listed in `scaled` must be in
// state `envelope` and applied by sim_telarray: its sim_telarray table then
// holds f/f_env (e.g. a QE table divided by the QE envelope). Any other factor is
// an error, unless it is listed in `allow_pending`.
// A factor listed in `unity` (camera_transmission or camera_filter) is set to 1 (none) in the
// sim_telarray configuration. camera_transmission must be `applied` in every camera-frame
// telescope. camera_filter is listed exactly when the trace applied `camera_window`, the other
// description of the same window, which sim_telarray cannot detect by itself. An applied
// factor that sim_telarray applies in the frame is never accepted through `allow_pending`. Streams
// without any efficiency status are converted as before.

#include "obdeect/stream/atmprof.hpp"
#include "obdeect/stream/constants.hpp"
#include "obdeect/stream/corsika.hpp"
#include "obdeect/stream/efficiency_policy.hpp"
#include "obdeect/stream/eventio.hpp"
#include "obdeect/stream/format.hpp"
#include "obdeect/stream/metadata.hpp"
#include "obdeect/stream/parse.hpp"
#include "obdeect/stream/photons.hpp"
#include "obdeect/stream/stream.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <istream>
#include <limits>
#include <map>
#include <numbers>
#include <optional>
#include <ostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>
#include <vector>

namespace obdeect::stream {

struct CameraTelescope {
  int mirror_class{1};      // 1: single mirror (Bypass_Optics=1), 2: dual mirror (Bypass_Optics=2)
  double rotation_deg{0.0}; // camera rotation, used for dual mirrors only
};

// Camera-frame telescopes by telescope id (1-based, sim_telarray numbering).
using CameraMap = std::map<std::uint32_t, CameraTelescope>;

// Bypass_Optics value for a mirror class.
[[nodiscard]] inline int bypass_optics_level(int mirror_class) {
  if (mirror_class != 1 && mirror_class != 2) {
    throw std::invalid_argument("mirror class must be 1 (single) or 2 (dual)");
  }
  return mirror_class == 2 ? 2 : 1;
}

// Parses the camera map: one line per telescope, "telescope_id mirror_class
// camera_rotation_deg"; '#' starts a comment. Throws std::invalid_argument with
// the line number on malformed input or a repeated telescope.
inline CameraMap read_camera_map(std::istream &in) {
  CameraMap map;
  std::string line;
  std::size_t number = 0;
  const auto fail = [&number](const std::string &what) {
    return std::invalid_argument("camera map line " + std::to_string(number) + ": " + what);
  };
  while (std::getline(in, line)) {
    ++number;
    const auto hash = line.find('#');
    if (hash != std::string::npos) {
      line.erase(hash);
    }
    std::istringstream fields(line);
    std::string id_text, class_text, rotation_text, extra;
    if (!(fields >> id_text)) {
      continue; // blank or comment line
    }
    if (!(fields >> class_text >> rotation_text) || (fields >> extra)) {
      throw fail("expected 'telescope_id mirror_class camera_rotation_deg'");
    }
    long long id_value = 0;
    long long class_value = 0;
    double rotation = 0.0;
    if (!parse::integer(id_text, id_value) || id_value < 1 ||
        id_value > std::numeric_limits<std::uint32_t>::max()) {
      throw fail("telescope_id must be an integer of 1 or larger");
    }
    if (!parse::integer(class_text, class_value) || (class_value != 1 && class_value != 2)) {
      throw fail("mirror_class must be 1 (single) or 2 (dual)");
    }
    if (!parse::finite_number(rotation_text, rotation)) {
      throw fail("camera_rotation_deg must be a finite number");
    }
    const auto id = static_cast<std::uint32_t>(id_value);
    if (!map.emplace(id, CameraTelescope{static_cast<int>(class_value), rotation}).second) {
      throw fail("telescope " + std::to_string(id) + " listed twice");
    }
  }
  return map;
}

// Throws std::invalid_argument, naming the mirror class and the expected sign, if the chunk has a
// cz column and a row does not have the sign of its mirror class (cz < 0 for a dual mirror, cz > 0
// for a single mirror; NaN fails both). A chunk without cz is not checked.
inline void require_camera_direction(const PhotonChunk &chunk, const CameraTelescope &camera) {
  if (!chunk.has(Column::cz)) {
    return;
  }
  const bool dual = camera.mirror_class == 2;
  for (const float cz : chunk[Column::cz]) {
    if (dual ? !(cz < 0.0F) : !(cz > 0.0F)) {
      throw std::invalid_argument(
          "camera-frame photon of mirror class " + std::to_string(camera.mirror_class) +
          " must have cz " +
          (dual ? "< 0 (dual mirror: the natural direction in the camera frame)"
                : "> 0 (single mirror)") +
          ", not cz = " + std::to_string(cz));
    }
  }
}

// Converts camera-frame positions and directions in place to the sim_telarray
// bypass convention (metres, as in the stream). The frame label is not changed.
// Arithmetic in double, rounded to float once.
inline void camera_to_bypass_convention(PhotonChunk &chunk, const CameraTelescope &camera,
                                        int mode) {
  if (!(chunk.has(Column::x) && chunk.has(Column::y) && chunk.has(Column::cx) &&
        chunk.has(Column::cy))) {
    throw std::invalid_argument("camera-frame chunk lacks x, y, cx or cy");
  }
  if (!std::isfinite(camera.rotation_deg)) {
    throw std::invalid_argument("camera rotation must be finite");
  }
  require_camera_direction(chunk, camera);
  const int level = mode == 2 ? 2 : 1;
  std::vector<float> &x = chunk[Column::x];
  std::vector<float> &y = chunk[Column::y];
  std::vector<float> &cx = chunk[Column::cx];
  std::vector<float> &cy = chunk[Column::cy];
  if (level == 1) {
    // Dual mirror in mode 3: the stored values already have the sim_telarray orientation of
    // the old (180 deg rotated) camera frame, so the negation is not applied.
    if (camera.mirror_class == 2) {
      return;
    }
    for (std::size_t i = 0; i < x.size(); ++i) {
      y[i] = -y[i];
      cy[i] = -cy[i];
    }
    return;
  }
  const double angle = camera.rotation_deg * std::numbers::pi / 180.0;
  const double c = std::cos(angle);
  const double s = std::sin(angle);
  // Dual mirror: the C frame is the telescope frame translated along z, so the input is used as it
  // is; the rotation is the one sim_telarray expects in mode 2.
  for (std::size_t i = 0; i < x.size(); ++i) {
    const double xi = x[i];
    const double yi = y[i];
    const double cxi = cx[i];
    const double cyi = cy[i];
    x[i] = static_cast<float>(xi * c + yi * s);
    y[i] = static_cast<float>(yi * c - xi * s);
    cx[i] = static_cast<float>(cxi * c + cyi * s);
    cy[i] = static_cast<float>(cyi * c - cxi * s);
  }
}

// sim_telarray re-intersects the focal surface of a dual mirror from its vertex plane.
inline void camera_to_vertex_plane(PhotonChunk &chunk, double group_index) {
  chunk.validate();
  const std::size_t n = chunk.rows();
  if (n == 0) {
    return;
  }
  if (!(group_index > 0.0) || !std::isfinite(group_index)) {
    throw std::invalid_argument("camera_focal_surface_group_index must be positive and finite");
  }
  if (!chunk.has(Column::z) || !chunk.has(Column::cz)) {
    throw std::invalid_argument("curved camera photons need z and cz");
  }
  const double inverse_speed = group_index / speed_of_light_m_per_ns;
  for (std::size_t i = 0; i < n; ++i) {
    const double cz = chunk[Column::cz][i];
    if (!(cz < 0.0) || !std::isfinite(cz)) {
      throw std::invalid_argument("curved camera photons of a dual mirror must have cz < 0");
    }
    const double step = -static_cast<double>(chunk[Column::z][i]) / cz;
    auto &x = chunk[Column::x][i];
    auto &y = chunk[Column::y][i];
    auto &t = chunk[Column::t][i];
    x = static_cast<float>(x + step * chunk[Column::cx][i]);
    y = static_cast<float>(y + step * chunk[Column::cy][i]);
    t = static_cast<float>(t + step * inverse_speed);
    if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(t)) {
      throw std::invalid_argument("curved camera photon converts to a value out of range");
    }
  }
  chunk[Column::z].clear();
}

// Adds the emission altitude zem = observation_level_m + z (z = 0 without a z column) to a
// camera-frame chunk that has none; a chunk with zem is left unchanged. Throws
// std::invalid_argument for a non-finite observation level or result.
inline void add_camera_zem(PhotonChunk &chunk, double observation_level_m) {
  if (chunk.has(Column::zem) || chunk.rows() == 0) {
    return;
  }
  if (!std::isfinite(observation_level_m)) {
    throw std::invalid_argument("observation level must be finite");
  }
  const std::size_t n = chunk.rows();
  std::vector<float> zem(n, static_cast<float>(observation_level_m));
  if (chunk.has(Column::z)) {
    const std::vector<float> &z = chunk[Column::z];
    for (std::size_t i = 0; i < n; ++i) {
      zem[i] = static_cast<float>(observation_level_m + static_cast<double>(z[i]));
    }
  }
  for (const float value : zem) {
    if (!std::isfinite(value)) {
      throw std::invalid_argument("camera-frame photon converts to a value out of range");
    }
  }
  chunk[Column::zem] = std::move(zem);
}

// Throws std::invalid_argument, naming the frame, if the cz column is present and a row is not
// downward (cz >= 0 or not finite). A chunk without cz is downward by definition.
inline void require_downward_cz(const PhotonChunk &chunk, const char *frame) {
  if (!chunk.has(Column::cz)) {
    return;
  }
  for (const float cz : chunk[Column::cz]) {
    if (!std::isfinite(cz) || !is_downward(cz)) {
      throw std::invalid_argument(std::string(frame) +
                                  "-frame photon must move downwards (cz < 0): sim_telarray does "
                                  "not store the sign of cz");
    }
  }
}

// Converts the ground-frame sphere rows of one telescope (radius radius_m) in place to plane
// bunches at z = 0 (see the file comment). The rows are validated first (validate_sphere_rows).
// Throws std::invalid_argument, leaving the chunk unchanged, for a row that does not move
// downwards or starts inside the sphere (|r| below R (1 - 1e-6) - 1e-4 m).
inline void sphere_to_plane_bunches(PhotonChunk &chunk, double radius_m) {
  validate_sphere_rows(chunk, radius_m);
  const std::size_t n = chunk.rows();
  const double on_sphere =
      radius_m * (1.0 - sphere_relative_tolerance) - sphere_absolute_tolerance_m;
  const std::vector<float> &x = chunk[Column::x];
  const std::vector<float> &y = chunk[Column::y];
  const std::vector<float> &z = chunk[Column::z];
  const std::vector<float> &cx = chunk[Column::cx];
  const std::vector<float> &cy = chunk[Column::cy];
  const std::vector<float> &cz = chunk[Column::cz];
  const std::vector<float> &t = chunk[Column::t];
  // The results are collected first, so a rejected chunk is left unchanged.
  std::vector<float> new_x(n);
  std::vector<float> new_y(n);
  std::vector<float> new_t(n);
  for (std::size_t i = 0; i < n; ++i) {
    const double czi = cz[i];
    if (!is_downward(czi)) {
      throw std::invalid_argument("ground-frame photon must move downwards (cz < 0): sim_telarray "
                                  "does not store the sign of cz");
    }
    const double xi = x[i];
    const double yi = y[i];
    const double zi = z[i];
    if (std::sqrt(xi * xi + yi * yi + zi * zi) < on_sphere) {
      throw std::invalid_argument("ground-frame photon emitted inside the telescope sphere: not "
                                  "representable for sim_telarray");
    }
    // Signed path to the plane: s >= -R / |cz| (the entry point is at most R from the centre).
    const double s = -zi / czi;
    new_x[i] = static_cast<float>(xi + s * cx[i]);
    new_y[i] = static_cast<float>(yi + s * cy[i]);
    new_t[i] = static_cast<float>(t[i] + s / speed_of_light_m_per_ns);
    if (!std::isfinite(new_x[i]) || !std::isfinite(new_y[i]) || !std::isfinite(new_t[i])) {
      throw std::invalid_argument("ground-frame photon converts to a value out of range");
    }
  }
  chunk[Column::x] = std::move(new_x);
  chunk[Column::y] = std::move(new_y);
  chunk[Column::t] = std::move(new_t);
  chunk[Column::z].clear();
  chunk[Column::path].clear();
}

// Converts telescope-frame (T) emission points and directions in place to bunches at the
// plane z = 0 (see the file comment): position (x, y) of the crossing, direction (cx, cy),
// time t + s / c (s the signed path to the plane: s < 0 for a photon below it) and emission
// altitude zem (the photon's zem column when it has one, else
// observation_level_m + z), all in metres and ns as in the stream. Without a cz column
// cz = -sqrt(1 - cx^2 - cy^2). Arithmetic in double, rounded to float once. Throws
// std::invalid_argument, leaving the chunk unchanged, for a photon with a non-finite value or
// result, with a direction that is not a unit vector, or that does not move downwards (cz >= 0,
// horizontal photons included).
inline void telescope_to_bypass_convention(PhotonChunk &chunk, double observation_level_m) {
  if (!(chunk.has(Column::x) && chunk.has(Column::y) && chunk.has(Column::z) &&
        chunk.has(Column::cx) && chunk.has(Column::cy) && chunk.has(Column::t))) {
    throw std::invalid_argument("telescope-frame chunk lacks x, y, z, cx, cy or t");
  }
  if (!std::isfinite(observation_level_m)) {
    throw std::invalid_argument("observation level must be finite");
  }
  const std::size_t n = chunk.rows();
  const std::vector<float> &x = chunk[Column::x];
  const std::vector<float> &y = chunk[Column::y];
  const std::vector<float> &t = chunk[Column::t];
  const std::vector<float> &z = chunk[Column::z];
  const std::vector<float> &cx = chunk[Column::cx];
  const std::vector<float> &cy = chunk[Column::cy];
  const bool has_cz = chunk.has(Column::cz);
  // Direction cosines are unit vectors to within the float32 rounding of the stream.
  constexpr double unit_tolerance = 1e-4;
  // The results are collected first, so a rejected chunk is left unchanged.
  std::vector<float> new_x(n);
  std::vector<float> new_y(n);
  std::vector<float> new_t(n);
  // A photon's own zem (e.g. a flasher's emission altitude, docs/stream/format.md) is kept.
  const bool has_zem = chunk.has(Column::zem);
  const std::vector<float> zem_given = has_zem ? chunk[Column::zem] : std::vector<float>();
  if (has_zem && zem_given.size() != n) {
    throw std::invalid_argument("telescope-frame chunk zem column has the wrong length");
  }
  std::vector<float> zem(n);
  for (std::size_t i = 0; i < n; ++i) {
    const double cxi = cx[i];
    const double cyi = cy[i];
    const double norm2 = cxi * cxi + cyi * cyi;
    const double czi =
        has_cz ? static_cast<double>(chunk[Column::cz][i]) : -std::sqrt(std::max(0.0, 1.0 - norm2));
    if (!std::isfinite(cxi) || !std::isfinite(cyi) || !std::isfinite(czi) || !std::isfinite(x[i]) ||
        !std::isfinite(y[i]) || !std::isfinite(z[i]) || !std::isfinite(t[i])) {
      throw std::invalid_argument("telescope-frame photon with a non-finite value");
    }
    if (std::abs(norm2 + czi * czi - 1.0) > unit_tolerance) {
      throw std::invalid_argument("telescope-frame photon direction (cx, cy, cz) is not a unit "
                                  "vector");
    }
    if (!is_downward(czi)) {
      throw std::invalid_argument("telescope-frame photon must move downwards (cz < 0): "
                                  "sim_telarray does not store the sign of cz");
    }
    const double path = -static_cast<double>(z[i]) / czi;
    new_x[i] = static_cast<float>(x[i] + path * cxi);
    new_y[i] = static_cast<float>(y[i] + path * cyi);
    new_t[i] = static_cast<float>(t[i] + path / speed_of_light_m_per_ns);
    zem[i] = has_zem ? zem_given[i] : static_cast<float>(observation_level_m + z[i]);
    if (!std::isfinite(new_x[i]) || !std::isfinite(new_y[i]) || !std::isfinite(new_t[i]) ||
        !std::isfinite(zem[i])) {
      throw std::invalid_argument("telescope-frame photon converts to a value out of range");
    }
  }
  chunk[Column::x] = std::move(new_x);
  chunk[Column::y] = std::move(new_y);
  chunk[Column::t] = std::move(new_t);
  chunk[Column::zem] = std::move(zem);
}

namespace simtel_detail {

// Words of the synthesised header blocks (1-based CORSIKA word numbers).
using Words = std::vector<std::pair<int, double>>;

inline constexpr std::size_t block_words = 273;
// Message suffix for a metadata key that a synthesised header needs (see the accessors in
// metadata.hpp).
inline constexpr const char *synthesis_needed = "needed to synthesise the CORSIKA run header";

// Fill values of the synthesised CORSIKA headers (RUNH 1200, EVTH 1202). The sim_telarray reader
// needs these words to be set. They are not physics inputs of the photon stream, which does not
// describe the primary particle or the run's energy range. Words that corsika.hpp (corsika_word)
// names are named by their role; the other words are fill values whose role is not documented in
// this repository. Run and event numbers, the observation level and the telescope
// positions come from the stream metadata, not from this list.
inline constexpr double fill_energy_gev = 1e-9;  // energy words (GeV)
inline constexpr double fill_date = 261022.0;    // date word (CORSIKA date format)
inline constexpr double corsika_version = 6.999; // CORSIKA version word
inline constexpr std::int64_t profile_id = 99;   // atmospheric profile of a synthesised header
// Word 77 bits other than the profile: a fixed set, with the atmospheric refraction bit
// (corsika_word::evth_flag_refraction_bit) set.
inline constexpr std::int64_t event_flags = 187;

// RUNH words that are constant (word 2 is the run number, words 6 the observation level).
inline constexpr double runh_word5_fill = 1.0;                 // word 5: fill value
inline constexpr double runh_energy_min_gev = fill_energy_gev; // word 17 (corsika_word)
inline constexpr double runh_energy_max_gev = fill_energy_gev; // word 18 (corsika_word)

// EVTH words that are constant. Words 2, 5, 7, 44 and 48 (event number, levels, run number) and
// word 77 (flags) follow the metadata and are written in event_header().
inline constexpr double evth_particle_fill = 1.0; // word 3 (corsika_word): CORSIKA code 1 (gamma)
inline constexpr double evth_word10_fill = -1.0;  // word 10: fill value
// Word 12 (corsika_word: azimuth, rad). A fill value; the event's azimuth is not written here.
inline constexpr double evth_azimuth_fill = std::numbers::pi;
inline constexpr double evth_word47_fill = 1.0; // word 47: fill value
// Words 62 and 63 are masses in GeV, kept as written: the PDG values are 0.1056584 (muon) and
// 0.000510999 (electron). The sim_telarray reader is not known to need the exact value, but a PDG
// electron mass would change the float32 bytes of the block (golden-byte tests), so the values
// stay here.
inline constexpr double evth_word62_mass_gev = 0.106;
inline constexpr double evth_word63_mass_gev = 0.000512;
inline constexpr double evth_word61_fill = 1.0;   // word 61: fill value
inline constexpr double evth_word71_fill = 20.0;  // word 71: fill value
inline constexpr double evth_word75_fill = 2.0;   // word 75: fill value
inline constexpr double evth_word76_fill = 3.0;   // word 76: fill value
inline constexpr double evth_word80_fill = 3.0;   // word 80: fill value
inline constexpr double evth_word83_fill = 180.0; // word 83: fill value
inline constexpr double evth_word84_fill = 180.0; // word 84: fill value
inline constexpr double evth_word85_fill = 1.0;   // word 85: fill value
inline constexpr double evth_word86_fill = 1.0;   // word 86: fill value
inline constexpr double evth_word87_fill = 1.0;   // word 87: fill value
inline constexpr double evth_word95_fill = 1.0;   // word 95: fill value
// Words 96 and 97 (corsika_word: wavelength range, nm).
inline constexpr double evth_wavelength_min_nm = 200.0;
inline constexpr double evth_wavelength_max_nm = 1000.0;
inline constexpr double evth_word98_fill = 1.0; // word 98: fill value

// Constant words of the event header (EVTH), in word order.
inline const Words event_constants = {
    {3, evth_particle_fill},      {4, fill_energy_gev},       {10, evth_word10_fill},
    {12, evth_azimuth_fill},      {46, corsika_version},      {45, fill_date},
    {47, evth_word47_fill},       {59, fill_energy_gev},      {60, fill_energy_gev},
    {61, evth_word61_fill},       {62, evth_word62_mass_gev}, {63, evth_word63_mass_gev},
    {64, fill_energy_gev},        {71, evth_word71_fill},     {75, evth_word75_fill},
    {76, evth_word76_fill},       {80, evth_word80_fill},     {83, evth_word83_fill},
    {84, evth_word84_fill},       {85, evth_word85_fill},     {86, evth_word86_fill},
    {87, evth_word87_fill},       {95, evth_word95_fill},     {96, evth_wavelength_min_nm},
    {97, evth_wavelength_max_nm}, {98, evth_word98_fill}};

// Parses a raw top-level EventIO block (as stored in a blob record).
inline EventioBlock parse_block(const std::vector<std::uint8_t> &raw) {
  std::istringstream in(std::string(raw.begin(), raw.end()));
  EventioReader reader{in};
  EventioBlock block;
  if (!reader.next(block)) {
    throw std::runtime_error("obdeect stream: blob holds no EventIO block");
  }
  return block;
}

// A 273-word float block with the block name in word 0 (write_tel_block layout).
inline EventioBlock named_block(std::uint32_t type, std::uint32_t ident, const char *name,
                                const Words &words) {
  std::vector<float> values(block_words, 0.0F);
  std::uint32_t name_bits = 0;
  for (std::size_t i = 0; i < 4; ++i) {
    name_bits |= std::uint32_t{static_cast<std::uint8_t>(name[i])} << (8 * i);
  }
  values[0] = std::bit_cast<float>(name_bits);
  for (const auto &[word, value] : words) {
    values[static_cast<std::size_t>(word - 1)] = static_cast<float>(value);
  }
  return make_float_block(type, ident, values);
}

// Telescope positions and radii from metres (run metadata) to the cm of TELPOS.
inline TelPos telpos_from_metres(const std::vector<double> &x, const std::vector<double> &y,
                                 const std::vector<double> &z, const std::vector<double> &r) {
  const std::size_t n = x.size();
  if (y.size() != n || z.size() != n || r.size() != n) {
    throw std::runtime_error("stream telescope position arrays differ in length");
  }
  TelPos pos;
  for (std::size_t i = 0; i < n; ++i) {
    pos.x.push_back(m_to_cm(x[i]));
    pos.y.push_back(m_to_cm(y[i]));
    pos.z.push_back(m_to_cm(z[i]));
    pos.r.push_back(m_to_cm(r[i]));
  }
  return pos;
}

// sim_telarray's own factor table: the factors it models and applies itself, in the frame of the
// telescope (docs/stream/efficiency-status.md). The frames and the light path are in
// efficiency_policy.hpp. Atmosphere and the camera window are not in this table: sim_telarray does
// not apply them.
inline bool sim_telarray_models(const std::string &factor) {
  static const std::set<std::string> models{"qe", "camera_transmission", "camera_filter",
                                            "mirror_reflectivity", "telescope_transmission"};
  return models.contains(factor);
}

// sim_telarray applies a factor in a frame when it models the factor and the factor acts on the
// photons of that frame.
inline bool sim_telarray_applies(const std::string &factor, bool camera_frame) {
  const std::optional<PathStage> stage = factor_stage(factor);
  return sim_telarray_models(factor) && stage.has_value() &&
         acts_downstream_of(camera_frame ? PhotonFrame::camera : PhotonFrame::ground, *stage);
}

// Checks the efficiency status of one telescope: run efficiency status records, then its telescope
// efficiency status records, which override the run efficiency status records per factor. Throws
// std::runtime_error naming the first factor that sim_telarray would apply twice, or would not
// apply at all.
inline void check_efficiency_status(const std::vector<Metadata> &run_efficiency_statuses,
                                    const std::vector<Metadata> &telescope_efficiency_statuses,
                                    std::uint32_t telescope_id, bool camera_frame,
                                    const std::set<std::string> &allow_pending,
                                    const std::set<std::string> &scaled = {},
                                    const std::set<std::string> &unity = {}) {
  EfficiencyStates states;
  for (const Metadata &efficiency_status : run_efficiency_statuses) {
    apply_efficiency_status_update(states, efficiency_status, "run status records");
  }
  EfficiencyStates own;
  for (const Metadata &efficiency_status : telescope_efficiency_statuses) {
    apply_efficiency_status_update(own, efficiency_status,
                                   "telescope " + std::to_string(telescope_id) + " status records");
  }
  for (const auto &[name, state] : own) {
    states[name] = state;
  }
  const std::string where = "telescope " + std::to_string(telescope_id) +
                            (camera_frame ? " (camera frame)" : " (ground frame)");
  const auto window = states.find("camera_window");
  const bool traced_window = camera_frame && window != states.end() && window->second == "applied";
  if (traced_window && !unity.contains("camera_filter")) {
    throw std::runtime_error("efficiency status of " + where +
                             ": camera_window is applied upstream, and sim_telarray would apply "
                             "the same window again as camera_filter; pass --unity-factor "
                             "camera_filter and set sim_telarray camera_filter = none, or trace "
                             "with the camera window 'flat'");
  }
  if (camera_frame && unity.contains("camera_filter")) {
    const auto filter = states.find("camera_filter");
    if (!traced_window || (filter != states.end() && filter->second != "pending")) {
      throw std::runtime_error("efficiency status of " + where +
                               ": --unity-factor camera_filter needs camera_window applied and "
                               "camera_filter pending");
    }
  }
  for (const auto &[name, state] : states) {
    // camera_filter as a unity factor is checked above, with camera_window.
    if (name == "camera_filter" && unity.contains(name)) {
      continue;
    }
    // Scaled factors are checked first, so no shortcut below accepts them in another state.
    if (scaled.contains(name)) {
      if (!sim_telarray_applies(name, camera_frame) || state != "envelope") {
        throw std::runtime_error("efficiency status of " + where + ": factor '" + name +
                                 "' is given as scaled (sim_telarray applies f/f_env), so it "
                                 "must be in state envelope and applied by sim_telarray in "
                                 "this frame; it is " +
                                 state);
      }
      continue;
    }
    // Unity factors are applied upstream and set to 1 in the sim_telarray configuration: the
    // photons must carry the factor as applied, and sim_telarray must not apply it again.
    if (unity.contains(name)) {
      if (state != "applied") {
        throw std::runtime_error("efficiency status of " + where + ": factor '" + name + "' is " +
                                 state + ", but --unity-factor " + name +
                                 " needs state applied (sim_telarray is set to " + name + " = 1)");
      }
      continue;
    }
    // An allowed factor is accepted as it is, but an applied factor that sim_telarray applies in
    // this frame would be applied twice: that is an error whatever the option says.
    const bool applied_twice = state == "applied" && sim_telarray_applies(name, camera_frame);
    if (!applied_twice &&
        (allow_pending.contains(name) || (name == "atmosphere" && !camera_frame))) {
      continue;
    }
    const std::string option =
        name == "atmosphere"
            ? "; pass --allow-pending-atmosphere if sim_telarray applies it in this frame"
            : "; pass --allow-pending " + name + " to accept it as it is";
    if (!known_factor(name)) {
      throw std::runtime_error("efficiency status of " + where + ": unknown factor '" + name + "'" +
                               option);
    }
    const bool sim_telarray = sim_telarray_applies(name, camera_frame);
    if (state == "applied") {
      if (sim_telarray) {
        const std::string hint = name == "camera_transmission"
                                     ? "; pass --unity-factor camera_transmission and set "
                                       "sim_telarray camera_transmission = 1"
                                     : option;
        throw std::runtime_error("efficiency status of " + where + ": factor '" + name +
                                 "' is already applied upstream, and sim_telarray applies it "
                                 "again in this frame" +
                                 hint);
      }
      continue;
    }
    if (sim_telarray && state == "envelope") {
      throw std::runtime_error("efficiency status of " + where + ": factor '" + name +
                               "' has only its envelope applied, but sim_telarray applies the "
                               "full factor, so the result would be too dim; pass "
                               "--scaled-factor " +
                               name + " if its sim_telarray table holds f/f_env" + option);
    }
    if (!sim_telarray) {
      throw std::runtime_error("efficiency status of " + where + ": factor '" + name + "' is " +
                               state +
                               ", but sim_telarray does not apply it in this frame; "
                               "apply it upstream (state applied)" +
                               option);
    }
  }
  for (const std::string &name : scaled) {
    if (!states.contains(name)) {
      throw std::runtime_error("efficiency status of " + where + ": scaled factor '" + name +
                               "' has no efficiency status (expected state envelope)");
    }
  }
  // Ground-frame telescopes have no traced photons of their own: a missing factor is not an error.
  for (const std::string &name : unity) {
    if (camera_frame && name != "camera_filter" && !states.contains(name)) {
      throw std::runtime_error("efficiency status of " + where + ": factor '" + name +
                               "' is missing, but --unity-factor " + name +
                               " needs it applied (sim_telarray is set to " + name + " = 1)");
    }
  }
  // sim_telarray does not apply the atmosphere in the camera or telescope frame, so a status
  // without the factor leaves it unapplied. A pending atmosphere is rejected above.
  if (camera_frame && !states.contains("atmosphere") && !allow_pending.contains("atmosphere")) {
    throw std::runtime_error("efficiency status of " + where +
                             ": factor 'atmosphere' is missing, but sim_telarray does not apply "
                             "it in this frame; apply it upstream (state applied), or pass "
                             "--allow-pending-atmosphere if sim_telarray is meant to apply it");
  }
}

} // namespace simtel_detail

// Options of the photon stream to sim_telarray conversion.
struct SimtelOptions {
  CameraMap camera;                       // camera-frame telescopes
  std::optional<AtmosphereTable> atmprof; // atmospheric table (ATMPROF block), see the file comment
  std::ostream *warnings{nullptr};        // reports synthesised headers; null: silent
  std::set<std::string> allow_pending;    // efficiency_status factors accepted as they are
  std::set<std::string> scaled; // efficiency_status factors whose camera table holds f/f_env
  // sim_telarray Bypass_Optics mode of the receiving run (1, 2 or 3); required for camera-frame
  // and telescope-frame photons, an error without them. See the file comment.
  std::optional<int> bypass_optics;
  // Factors applied upstream whose sim_telarray setting is 1 or none (camera_transmission,
  // camera_filter): sim_telarray then applies nothing for them. See the file comment.
  std::set<std::string> unity;
};

// Writes a photon stream as sim_telarray input (EventIO, normal mode: one 1204
// container per array). Records are read in stream order; see the file comment
// for the frame and header rules.
class PsToSimtel {
public:
  PsToSimtel(std::ostream &out, SimtelOptions options)
      : writer_{out}, camera_{std::move(options.camera)}, atmprof_{std::move(options.atmprof)},
        warnings_{options.warnings}, allow_pending_{std::move(options.allow_pending)},
        scaled_{std::move(options.scaled)}, unity_{std::move(options.unity)},
        bypass_optics_{options.bypass_optics} {
    if (bypass_optics_ && (*bypass_optics_ < 1 || *bypass_optics_ > 3)) {
      throw std::invalid_argument("Bypass_Optics mode must be 1, 2 or 3");
    }
    for (const std::string &name : unity_) {
      if (name != "camera_transmission" && name != "camera_filter") {
        throw std::invalid_argument(
            "--unity-factor accepts only camera_transmission and camera_filter, not '" + name + "'");
      }
      if (warnings_ != nullptr) {
        *warnings_ << "obdeect stream to-simtel: sim_telarray must run with -C " << name
                   << (name == "camera_filter" ? "=none" : "=1")
                   << ": the factor is applied upstream (ray tracing)\n";
      }
    }
    for (const auto &[id, telescope] : camera_) {
      if (id == 0) {
        throw std::invalid_argument("camera map telescope id must be at least 1");
      }
      static_cast<void>(bypass_optics_level(telescope.mirror_class));
      if (!std::isfinite(telescope.rotation_deg)) {
        throw std::invalid_argument("camera rotation must be finite");
      }
    }
  }

  // Converts the photons of the record in place: the record is consumed (its photon chunk may
  // change). Use the const overload to keep the record.
  void write(Record &record) {
    switch (record.type) {
    case RecordType::stream:
    case RecordType::stream_end:
      return; // not part of sim_telarray input
    case RecordType::efficiency_status:
      efficiency_status(record.metadata);
      return;
    case RecordType::run:
      end_run();
      begin_run(record.metadata);
      return;
    case RecordType::event:
      ensure_run_headers();
      begin_event(record.metadata);
      return;
    case RecordType::telescope:
      require_event("telescope record");
      ensure_event_headers();
      begin_telescope(record.metadata);
      writer_.write(record);
      return;
    case RecordType::photons:
      if (telescope_open_) {
        telescope_photons_ = true;
      }
      photons(record.chunk);
      return;
    case RecordType::telescope_end:
      end_telescope();
      writer_.write(record);
      return;
    case RecordType::event_end:
      end_event();
      return;
    case RecordType::run_end:
      end_run();
      return;
    case RecordType::blob:
      blob(record);
      return;
    }
  }

  // Closes the open run and array container, and writes the stream's end. A Bypass_Optics mode
  // given for a stream without camera-frame or telescope-frame photons is an error.
  void finish() {
    end_run();
    if (bypass_optics_ && !bypass_used_) {
      throw std::runtime_error("--bypass-optics " + std::to_string(*bypass_optics_) +
                               " given, but the stream has no camera-frame or telescope-frame "
                               "photons; drop the option");
    }
    writer_.finish();
  }

  // Record that is kept: its photons are converted on a copy.
  void write(const Record &record) {
    Record copy = record;
    write(copy);
  }

private:
  // Converts the chunk in place when its frame needs it (see the file comment).
  void photons(PhotonChunk &chunk) {
    if (camera_group_index_ && chunk.frame != Frame::camera) {
      throw std::invalid_argument("camera_focal_surface_group_index requires camera-frame photons");
    }
    switch (chunk.frame) {
    case Frame::sky:
      throw std::runtime_error(
          "photons in the sky frame cannot go to sim_telarray: convert them to the ground, "
          "telescope or camera frame first");
    case Frame::ground:
      if (camera_.contains(chunk.telescope_id)) {
        throw std::runtime_error("telescope " + std::to_string(chunk.telescope_id) +
                                 " is in the camera map but has ground-frame photons");
      }
      if (sphere_ground_) {
        sphere_to_plane_bunches(chunk, telescope_radius(chunk.telescope_id));
      } else {
        require_downward_cz(chunk, "ground");
      }
      writer_.write_chunk(chunk);
      return;
    case Frame::telescope: {
      const auto it = camera_.find(chunk.telescope_id);
      if (it == camera_.end()) {
        throw std::runtime_error("telescope " + std::to_string(chunk.telescope_id) +
                                 " has telescope-frame photons but no camera map entry");
      }
      if (it->second.mirror_class != 2) {
        throw std::runtime_error("telescope " + std::to_string(chunk.telescope_id) +
                                 " has telescope-frame photons but is not a dual-mirror "
                                 "telescope (mirror_class 2 in the camera map)");
      }
      require_downward_cz(chunk, "telescope");
      note_frame(chunk, it->second);
      telescope_to_bypass_convention(chunk, metadata_number(run_metadata_, "observation_level_m"));
      chunk.frame = Frame::ground;
      writer_.write_chunk(chunk);
      return;
    }
    case Frame::camera: {
      const auto it = camera_.find(chunk.telescope_id);
      if (it == camera_.end()) {
        throw std::runtime_error("telescope " + std::to_string(chunk.telescope_id) +
                                 " has camera-frame photons but no camera map entry");
      }
      note_frame(chunk, it->second);
      if (camera_group_index_) {
        if (it->second.mirror_class != 2 || telescope_id_ != chunk.telescope_id) {
          throw std::invalid_argument(
              "curved camera photons require a dual-mirror camera map entry");
        }
        camera_to_vertex_plane(chunk, *camera_group_index_);
      }
      camera_to_bypass_convention(chunk, it->second, *bypass_optics_);
      add_camera_zem(chunk, metadata_number(run_metadata_, "observation_level_m"));
      chunk.frame = Frame::ground; // sim_telarray input is written as ground-frame bunches
      writer_.write_chunk(chunk);
      return;
    }
    }
  }

  // Checks the Bypass_Optics mode against the telescope (see the file comment), remembers the
  // frame of a camera-map telescope, rejects a second frame, and reports the mode the first time.
  void note_frame(const PhotonChunk &chunk, const CameraTelescope &camera) {
    check_bypass_mode(chunk.telescope_id, chunk.frame, camera.mirror_class);
    const auto [it, inserted] = frames_.emplace(chunk.telescope_id, chunk.frame);
    if (!inserted) {
      if (it->second != chunk.frame) {
        throw std::runtime_error("telescope " + std::to_string(chunk.telescope_id) +
                                 " has photons in the camera and the telescope frame");
      }
      return;
    }
    if (warnings_ == nullptr) {
      return;
    }
    if (chunk.frame == Frame::telescope) {
      *warnings_ << "obdeect stream to-simtel: telescope " << chunk.telescope_id
                 << ": telescope frame, mirror class 2, Bypass_Optics=" << *bypass_optics_ << "\n";
    } else {
      *warnings_ << "obdeect stream to-simtel: telescope " << chunk.telescope_id
                 << ": camera frame, mirror class " << camera.mirror_class
                 << ", Bypass_Optics=" << *bypass_optics_ << ", camera rotation "
                 << camera.rotation_deg << " deg\n";
    }
  }

  // The mode must be the one the telescope's photons need: 1 for telescope frame, and for camera
  // frame 1 (mirror class 1), 2 (mirror class 2) or 3 (mirror class 1).
  void check_bypass_mode(std::uint32_t telescope_id, Frame frame, int mirror_class) {
    const std::string where = "telescope " + std::to_string(telescope_id);
    if (!bypass_optics_) {
      throw std::runtime_error(where + " has " +
                               (frame == Frame::telescope ? "telescope" : "camera") +
                               "-frame photons: give --bypass-optics 1, 2 or 3 (the sim_telarray "
                               "Bypass_Optics mode of the receiving run)");
    }
    const int mode = *bypass_optics_;
    bypass_used_ = true;
    if (frame == Frame::telescope) {
      if (mode != 1) {
        throw std::runtime_error(where +
                                 " has telescope-frame photons, which need "
                                 "--bypass-optics 1 (not " +
                                 std::to_string(mode) + ")");
      }
      return;
    }
    // Class 1 (single mirror) takes modes 1 and 3; class 2 (dual mirror) takes modes 2 and 3.
    const bool allowed = mirror_class == 2 ? (mode == 2 || mode == 3) : (mode == 1 || mode == 3);
    if (!allowed) {
      throw std::runtime_error(where + " has camera-frame photons of mirror class " +
                               std::to_string(mirror_class) + ", which need --bypass-optics " +
                               (mirror_class == 2 ? std::string{"2 or 3"} : std::string{"1 or 3"}) +
                               " (not " + std::to_string(mode) + ")");
    }
  }

  void blob(const Record &record) {
    switch (record.blob_eventio_type) {
    case iact::runh:
      have_runh_ = true;
      break;
    case iact::telpos:
      have_telpos_ = true;
      if (!camera_.empty()) {
        const EventioBlock telpos = simtel_detail::parse_block(record.blob);
        TelPos pos = decode_telpos(telpos);
        for (const auto &entry : camera_) {
          if (entry.first == 0 || entry.first > pos.z.size()) {
            throw std::runtime_error("camera map telescope " + std::to_string(entry.first) +
                                     " is not in the TELPOS block");
          }
          if (!keep_heights()) {
            pos.z[entry.first - 1] = 0.0;
          }
        }
        if (!keep_heights()) {
          Record zeroed = record;
          zeroed.blob = make_telpos_block(pos).raw();
          write_telpos(zeroed);
          return;
        }
      }
      write_telpos(record);
      return;
    case iact::atmprof:
      if (atmprof_) {
        throw std::runtime_error("the stream has its own ATMPROF block; drop --atmprof");
      }
      break;
    case iact::evth:
      have_evth_ = true;
      if (atmprof_pending_) {
        emit_atmprof(evth_profile(record.blob));
      }
      ensure_telpos();
      break;
    case iact::teloff:
      have_teloff_ = true;
      break;
    case iact::evte:
      have_evte_ = true;
      break;
    case iact::rune:
      have_rune_ = true;
      break;
    case iact::inputcfg:
      have_inputcfg_ = true;
      break;
    default:
      break;
    }
    writer_.write(record);
  }

  // A TELPOS of the stream waits for the --atmprof ATMPROF, which comes first in CORSIKA order.
  void write_telpos(const Record &record) {
    if (atmprof_pending_) {
      held_telpos_ = record;
      return;
    }
    writer_.write(record);
  }

  void require_event(const char *what) const {
    if (!event_open_) {
      throw std::runtime_error(std::string(what) + " outside an event");
    }
  }

  // Sphere radius [m] of a telescope (1-based id) from the run metadata (telescope_r_m).
  double telescope_radius(std::uint32_t telescope_id) const {
    const std::string key = "telescope_r_m"; // named: avoids GCC -Wdangling-reference
    const std::vector<double> &radii = array_field(run_metadata_, key);
    if (telescope_id == 0 || telescope_id > radii.size()) {
      throw std::runtime_error("telescope " + std::to_string(telescope_id) +
                               " is not in the run metadata (telescope_r_m)");
    }
    return radii[telescope_id - 1];
  }

  void begin_run(const Metadata &metadata) {
    run_open_ = true;
    sphere_ground_ = ground_representation(metadata) == GroundRepresentation::sphere;
    run_metadata_ = metadata;
    run_headers_done_ = false;
    atmprof_pending_ = atmprof_.has_value();
    have_runh_ = have_telpos_ = have_rune_ = have_inputcfg_ = false;
    telpos_done_ = false;
    held_telpos_.reset();
    events_ = 0;
    run_efficiency_statuses_.clear();
    telescope_efficiency_statuses_.clear();
    checked_statuses_.clear();
    telescope_open_ = false;
    frames_.clear();
  }

  // Efficiency status of the run (before the first event) or of the open telescope (before its
  // photons).
  void efficiency_status(const Metadata &metadata) {
    if (!run_open_) {
      throw std::runtime_error("efficiency status record outside a run");
    }
    if (telescope_open_) {
      if (telescope_photons_) {
        throw std::runtime_error("efficiency status for telescope " +
                                 std::to_string(telescope_id_) + " comes after its photons");
      }
      telescope_efficiency_statuses_.push_back(metadata);
      return;
    }
    if (events_ > 0) {
      throw std::runtime_error("run efficiency status comes after the first event");
    }
    run_efficiency_statuses_.push_back(metadata);
  }

  void begin_telescope(const Metadata &metadata) {
    telescope_open_ = true;
    telescope_photons_ = false;
    camera_group_index_.reset();
    if (metadata.contains(camera_focal_surface_group_index)) {
      camera_group_index_ = metadata_number(metadata, camera_focal_surface_group_index);
    }
    telescope_efficiency_statuses_.clear();
    const auto it = metadata.find("telescope_id");
    telescope_id_known_ = it != metadata.end() && std::holds_alternative<std::int64_t>(it->second);
    telescope_id_ =
        telescope_id_known_ ? static_cast<std::uint32_t>(std::get<std::int64_t>(it->second)) : 0;
  }

  // Checks the efficiency status of the telescope that ends here (no-op without efficiency status
  // records).
  void end_telescope() {
    if (!telescope_open_) {
      return;
    }
    telescope_open_ = false;
    camera_group_index_.reset();
    if (run_efficiency_statuses_.empty() && telescope_efficiency_statuses_.empty() &&
        scaled_.empty() && unity_.empty()) {
      return;
    }
    if (!telescope_id_known_ || telescope_id_ == 0) {
      throw std::runtime_error("telescope record lacks telescope_id, needed for the efficiency "
                               "status");
    }
    // The result depends on the run records (fixed once the first event starts), the telescope's
    // id and its own records. A telescope whose own records equal those already checked in this
    // run passed the check and is not parsed again.
    const auto checked = checked_statuses_.find(telescope_id_);
    if (checked != checked_statuses_.end() && checked->second == telescope_efficiency_statuses_) {
      return;
    }
    simtel_detail::check_efficiency_status(run_efficiency_statuses_, telescope_efficiency_statuses_,
                                           telescope_id_, camera_.contains(telescope_id_),
                                           allow_pending_, scaled_, unity_);
    checked_statuses_[telescope_id_] = telescope_efficiency_statuses_;
  }

  void begin_event(const Metadata &metadata) {
    writer_.begin_event();
    event_open_ = true;
    event_headers_done_ = false;
    have_evth_ = have_teloff_ = have_evte_ = false;
    ++events_;
    const auto it = metadata.find("event_number");
    event_number_ = it != metadata.end() && std::holds_alternative<std::int64_t>(it->second)
                        ? std::get<std::int64_t>(it->second)
                        : static_cast<std::int64_t>(events_);
  }

  // Run headers come before the first event; CORSIKA blobs have arrived by then.
  // INPUTCFG is written here, before ATMPROF and TELPOS (CORSIKA order).
  void ensure_run_headers() {
    if (!run_open_ || run_headers_done_) {
      return;
    }
    run_headers_done_ = true;
    if (!have_runh_) {
      note_synthesised("RUNH");
      emit(run_header());
    }
    if (!have_inputcfg_) {
      note_synthesised("INPUTCFG");
      emit(input_lines_block());
      have_inputcfg_ = true;
    }
  }

  // TELPOS, once per run, unless the stream has its own. Called after ATMPROF, before the
  // first EVTH.
  void ensure_telpos() {
    if (!run_open_ || have_telpos_ || telpos_done_) {
      return;
    }
    telpos_done_ = true;
    note_synthesised("TELPOS");
    emit(telescope_positions());
  }

  // Event headers come before the first telescope; the blobs of CORSIKA output
  // have arrived by then, and an event without them gets synthesised ones.
  void ensure_event_headers() {
    if (!event_open_ || event_headers_done_) {
      return;
    }
    event_headers_done_ = true;
    if (!have_evth_) {
      // Without a table the EVTH profile is not in the stream: say so.
      note_synthesised("EVTH");
      if (!atmprof_) {
        note_missing_atmprof();
      }
      emit_atmprof(custom_profile_id);
      ensure_telpos();
      emit(event_header());
    }
    if (!have_teloff_) {
      note_synthesised("TELOFF");
      emit(array_offsets());
    }
  }

  void end_event() {
    if (!event_open_) {
      return;
    }
    end_telescope();
    ensure_event_headers();
    if (!have_evte_) {
      note_synthesised("EVTE");
      emit(event_end_block());
    }
    event_open_ = false;
  }

  void end_run() {
    if (!run_open_) {
      return;
    }
    end_event();
    ensure_run_headers();
    emit_atmprof(custom_profile_id); // only a run without events still has it pending
    ensure_telpos();                 // a run without events still has its telescope positions
    if (!have_rune_) {
      note_synthesised("RUNE");
      emit(run_end_block());
    }
    run_open_ = false;
  }

  void note_synthesised(const char *name) {
    if (warnings_ == nullptr || !warned_.insert(name).second) {
      return;
    }
    *warnings_ << "obdeect stream to-simtel: warning: no CORSIKA " << name
               << " block in the stream; synthesised it from the run metadata\n";
  }

  void note_missing_atmprof() {
    if (warnings_ == nullptr || !warned_.insert("ATMPROF").second) {
      return;
    }
    *warnings_ << "obdeect stream to-simtel: warning: no atmospheric table; sim_telarray cannot "
                  "find profile "
               << custom_profile_id << " (use --atmprof FILE)\n";
  }

  // Profile number of an EVTH block (CORSIKA word 77, bits 10-19).
  static std::uint32_t evth_profile(const std::vector<std::uint8_t> &raw) {
    const std::vector<float> words = decode_float_block(simtel_detail::parse_block(raw));
    return detail::evth_profile_number(detail::evth_flags_value(words));
  }

  // Writes the ATMPROF block once per run, when a table was given, with `profile`
  // as its number and the run's observation level.
  void emit_atmprof(std::uint32_t profile) {
    if (!atmprof_pending_) {
      return;
    }
    atmprof_pending_ = false;
    AtmosphereTable table = *atmprof_;
    table.profile_id = profile;
    table.observation_level_cm = 100.0 * metadata_number(run_metadata_, "observation_level_m");
    emit(make_atmprof_block(table));
    if (held_telpos_) {
      writer_.write(*held_telpos_);
      held_telpos_.reset();
    }
  }

  void emit(const EventioBlock &block) {
    Record record;
    record.type = RecordType::blob;
    record.blob_eventio_type = block.type;
    record.blob_eventio_id = block.ident;
    record.blob = block.raw();
    writer_.write(record);
  }

  // RUNH: run number, date, version, observation level and the energy limits.
  EventioBlock run_header() const {
    using namespace simtel_detail;
    const auto run =
        static_cast<std::int64_t>(metadata_number(run_metadata_, "run_number", synthesis_needed));
    const double level_cm =
        100.0 * metadata_number(run_metadata_, "observation_level_m", synthesis_needed);
    const Words words = {{2, static_cast<double>(run)}, {3, fill_date}, {4, corsika_version},
                         {5, runh_word5_fill},          {6, level_cm},  {17, runh_energy_min_gev},
                         {18, runh_energy_max_gev}};
    return named_block(iact::runh, static_cast<std::uint32_t>(run), "RUNH", words);
  }

  // TELPOS: one entry per telescope id; the position in metres from run metadata.
  EventioBlock telescope_positions() const {
    using namespace simtel_detail;
    TelPos pos = telpos_from_metres(array_field(run_metadata_, "telescope_x_m", synthesis_needed),
                                    array_field(run_metadata_, "telescope_y_m", synthesis_needed),
                                    array_field(run_metadata_, "telescope_z_m", synthesis_needed),
                                    array_field(run_metadata_, "telescope_r_m", synthesis_needed));
    for (const auto &entry : camera_) {
      if (entry.first == 0 || entry.first > pos.z.size()) {
        throw std::runtime_error("camera map telescope " + std::to_string(entry.first) +
                                 " is not in the run metadata");
      }
      if (!keep_heights()) {
        pos.z[entry.first - 1] = 0.0;
      }
    }
    return make_telpos_block(pos);
  }

  // EVTH: the constant event words plus the event number, observation level, run number,
  // and the profile word (77) that refers to the ATMPROF block, which is not written.
  EventioBlock event_header() const {
    using namespace simtel_detail;
    const double level_cm =
        100.0 * metadata_number(run_metadata_, "observation_level_m", synthesis_needed);
    const auto run =
        static_cast<std::int64_t>(metadata_number(run_metadata_, "run_number", synthesis_needed));
    Words words = event_constants;
    words.push_back({2, static_cast<double>(event_number_)});
    words.push_back({5, level_cm});
    words.push_back({7, -level_cm});
    words.push_back({44, static_cast<double>(run)});
    words.push_back({48, level_cm});
    words.push_back({77, static_cast<double>(1024 * profile_id + event_flags)});
    return named_block(iact::evth, static_cast<std::uint32_t>(event_number_), "EVTH", words);
  }

  // TELOFF: one array at zero offset.
  EventioBlock array_offsets() const {
    TelOffset off;
    off.toff = 0.0;
    off.xoff = {0.0};
    off.yoff = {0.0};
    return make_teloff_block(off);
  }

  EventioBlock event_end_block() const {
    using namespace simtel_detail;
    return named_block(iact::evte, static_cast<std::uint32_t>(event_number_), "EVTE",
                       {{2, static_cast<double>(event_number_)}});
  }

  // INPUTCFG: the single input line `NSHOW 0`. The event count is not known when the run starts
  // (CORSIKA RUNH has no shower count, and the stream is written as it is read), and
  // sim_telarray only uses a positive NSHOW (multipipe_corsika.c sets CORSIKA_SHOWERS for n > 0).
  EventioBlock input_lines_block() const {
    std::vector<std::uint8_t> body;
    ByteWriter out{body};
    const std::string line = "NSHOW 0";
    out.i32(1);
    out.i16(static_cast<std::int16_t>(line.size()));
    body.insert(body.end(), line.begin(), line.end());
    return make_block(iact::inputcfg, 0, 0, std::move(body));
  }

  // RUNE: "RUNE", run number and number of showers.
  EventioBlock run_end_block() const {
    using namespace simtel_detail;
    const auto run =
        static_cast<std::int64_t>(metadata_number(run_metadata_, "run_number", synthesis_needed));
    std::vector<std::uint8_t> body;
    ByteWriter out{body};
    out.i32(3);
    for (const char c : std::string("RUNE")) {
      body.push_back(static_cast<std::uint8_t>(c));
    }
    out.f32(static_cast<float>(run));
    out.f32(static_cast<float>(events_));
    return make_block(iact::rune, 0, static_cast<std::uint32_t>(run), std::move(body));
  }

  // TELPOS heights of the camera-map telescopes are kept in mode 3 only (see the file comment).
  [[nodiscard]] bool keep_heights() const { return bypass_optics_ == 3; }

  SimtelWriter writer_;
  CameraMap camera_;
  std::map<std::uint32_t, Frame> frames_; // frame of each camera-map telescope, per run
  std::optional<AtmosphereTable> atmprof_;
  std::ostream *warnings_{};
  std::set<std::string> warned_;
  bool atmprof_pending_{};
  std::optional<Record> held_telpos_;
  Metadata run_metadata_;
  std::int64_t event_number_{};
  std::uint64_t events_{};
  bool run_open_{};
  bool run_headers_done_{};
  bool have_runh_{};
  bool have_telpos_{};
  bool have_rune_{};
  bool have_inputcfg_{};
  bool telpos_done_{};
  bool event_open_{};
  bool event_headers_done_{};
  bool have_evth_{};
  bool have_teloff_{};
  bool have_evte_{};
  std::set<std::string> allow_pending_;
  std::set<std::string> scaled_;
  std::set<std::string> unity_;
  std::optional<int> bypass_optics_;
  std::optional<double> camera_group_index_;
  bool bypass_used_{};   // a camera-frame or telescope-frame telescope was converted
  bool sphere_ground_{}; // the open run has ground_representation "sphere"
  std::vector<Metadata> run_efficiency_statuses_;
  std::vector<Metadata> telescope_efficiency_statuses_;
  // Own efficiency status records of each telescope that passed the check in the open run.
  std::map<std::uint32_t, std::vector<Metadata>> checked_statuses_;
  bool telescope_open_{};
  bool telescope_photons_{};
  bool telescope_id_known_{};
  std::uint32_t telescope_id_{};
};

// CORSIKA IACT EventIO (long, compact or split photon blocks) to a photon stream
// with producer `producer`, read from `in` and written to `out`.
inline void corsika_to_stream(std::istream &in, std::ostream &out, const std::string &producer) {
  Writer writer{out, producer};
  corsika_to_records(in, [&writer](const Record &record) { write_record(writer, record); });
  writer.finish();
}

// Photon stream from `in` to sim_telarray EventIO on `out`. Throws on a truncated
// stream or on a record the adapter cannot convert.
inline void stream_to_simtel(std::istream &in, std::ostream &out, SimtelOptions options) {
  PsToSimtel converter{out, std::move(options)};
  Reader reader{in};
  Record record;
  while (reader.next(record)) {
    converter.write(record);
  }
  reader.require_complete();
  converter.finish();
}

} // namespace obdeect::stream
