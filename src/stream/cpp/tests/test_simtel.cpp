#include "check.hpp"

#include "obdeect/stream/simtel.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace obdeect::stream;

namespace {

template <class Action> bool throws_error(Action action) {
  try {
    action();
  } catch (const std::exception &) {
    return true;
  }
  return false;
}

// Corsika-style float block with one value per CORSIKA word (word n at index n-1).
std::vector<float> words273() { return std::vector<float>(273, 0.0F); }

EventioBlock runh_block() {
  std::vector<float> w = words273();
  w[1] = 12345.0F;   // run number
  w[3] = 7.41F;      // version
  w[4] = 1.0F;       // number of observation levels
  w[5] = 2200000.0F; // observation level 1 [cm]
  w[15] = -2.0F;     // spectral slope
  w[16] = 10.0F;     // energy min [GeV]
  w[17] = 100000.0F; // energy max [GeV]
  return make_float_block(iact::runh, 12345, w);
}

EventioBlock evth_block(float event) {
  std::vector<float> w = words273();
  w[1] = event;
  w[2] = 14.0F;      // gamma
  w[3] = 1000.0F;    // energy [GeV]
  w[6] = 2500000.0F; // first interaction at 25 km [cm]
  w[10] = 0.3F;      // zenith [rad]
  w[11] = 1.2F;      // azimuth [rad]
  w[76] = 5136.0F;   // atmosphere 5, refraction on
  w[95] = 250.0F;    // Cherenkov wavelength range [nm]
  w[96] = 800.0F;
  return make_float_block(iact::evth, static_cast<std::uint32_t>(event), w);
}

EventioBlock evte_block(float event) {
  std::vector<float> w = words273();
  w[1] = event;
  return make_float_block(iact::evte, static_cast<std::uint32_t>(event), w);
}

EventioBlock rune_block() {
  std::vector<float> w = words273();
  w[1] = 12345.0F;
  w[2] = 1.0F;
  return make_float_block(iact::rune, 12345, w);
}

EventioBlock teloff_block() {
  TelOffset off;
  off.xoff = {0.0};
  off.yoff = {0.0};
  return make_teloff_block(off);
}

// Telescope positions in cm: x, y, z, r per telescope.
EventioBlock telpos_block(const std::vector<double> &z_cm) {
  TelPos pos;
  for (std::size_t i = 0; i < z_cm.size(); ++i) {
    pos.x.push_back(100.0 * static_cast<double>(i));
    pos.y.push_back(0.0);
    pos.z.push_back(z_cm[i]);
    pos.r.push_back(1200.0);
  }
  return make_telpos_block(pos);
}

// Long-format 1205 block with integer-cm positions, as CORSIKA writes them.
EventioBlock photons_block(int tel, const std::vector<float> &x_cm,
                           const std::vector<float> &y_cm) {
  TelPhotons p;
  p.array = 0;
  p.tel = tel;
  for (std::size_t i = 0; i < x_cm.size(); ++i) {
    Bunch b;
    b.x = x_cm[i];
    b.y = y_cm[i];
    b.cx = 0.125F * static_cast<float>(i % 8) - 0.25F;
    b.cy = 0.0625F * static_cast<float>(i % 5) - 0.125F;
    b.ctime = 0.5F * static_cast<float>(i);
    b.zem = 2000000.0F; // 20 km
    b.photons = (i % 3 == 0) ? 2.0F : 1.0F;
    b.lambda = 400.0F;
    p.photons += b.photons;
    p.bunches.push_back(b);
  }
  return make_photons_block(p);
}

std::vector<EventioBlock> read_blocks(const std::string &bytes) {
  std::istringstream in(bytes);
  EventioReader reader{in};
  std::vector<EventioBlock> blocks;
  EventioBlock block;
  while (reader.next(block)) {
    blocks.push_back(block);
  }
  return blocks;
}

// True when cm -> m (float) -> cm (float) returns the same float.
bool round_trips(float cm) { return corsika_m_to_cm(corsika_cm_to_m(cm)) == cm; }

// Two telescopes of one event in normal mode (one 1204 container), plus RUNH, TELPOS,
// EVTH, TELOFF and EVTE, as in CORSIKA output. Positions are integer cm that round-trip.
std::string corsika_file(int events) {
  const std::string nshow = "NSHOW " + std::to_string(events);
  std::vector<float> exact;
  for (int k = -60000; exact.size() < 400 && k <= 60000; k += 7) {
    if (round_trips(static_cast<float>(k))) {
      exact.push_back(static_cast<float>(k));
    }
  }
  std::string bytes;
  const auto add = [&bytes](const EventioBlock &block) {
    const std::vector<std::uint8_t> raw = block.raw();
    bytes.append(raw.begin(), raw.end());
  };
  add(runh_block());
  std::vector<std::uint8_t> cfg = {1, 0, 0, 0, static_cast<std::uint8_t>(nshow.size()), 0};
  cfg.insert(cfg.end(), nshow.begin(), nshow.end());
  add(make_block(iact::inputcfg, 0, 0, cfg));
  add(telpos_block({2000.0, 2100.0}));
  for (int e = 1; e <= events; ++e) {
    add(evth_block(static_cast<float>(e)));
    add(teloff_block());
    std::vector<EventioBlock> children;
    for (int tel = 0; tel < 2; ++tel) {
      std::vector<float> x;
      std::vector<float> y;
      for (std::size_t i = 0; i < 200; ++i) {
        x.push_back(exact[(i * 3 + static_cast<std::size_t>(tel) * 11) % exact.size()]);
        y.push_back(exact[(i * 5 + 1) % exact.size()]);
      }
      children.push_back(photons_block(tel, x, y));
    }
    add(make_container(iact::telarray, 0, 0, children));
    add(evte_block(static_cast<float>(e)));
  }
  add(rune_block());
  return bytes;
}

// Photon-stream records of one telescope in one frame.
PhotonChunk chunk_of(std::uint32_t telescope, Frame frame, const std::vector<double> &x,
                     const std::vector<double> &y, const std::vector<double> &cx,
                     const std::vector<double> &cy) {
  PhotonChunk chunk;
  chunk.telescope_id = telescope;
  chunk.frame = frame;
  const std::size_t n = x.size();
  chunk.resize(n, required_columns | column_bit(Column::zem) | column_bit(Column::wavelength));
  for (std::size_t i = 0; i < n; ++i) {
    chunk[Column::x][i] = static_cast<float>(x[i]);
    chunk[Column::y][i] = static_cast<float>(y[i]);
    chunk[Column::cx][i] = static_cast<float>(cx[i]);
    chunk[Column::cy][i] = static_cast<float>(cy[i]);
    chunk[Column::t][i] = 0.0F;
    chunk[Column::w][i] = 1.0F;
    chunk[Column::zem][i] = 20000.0F; // m
    chunk[Column::wavelength][i] = 400.0F;
  }
  return chunk;
}

Record record_of(RecordType type, Metadata metadata = {}) {
  Record record;
  record.type = type;
  record.metadata = std::move(metadata);
  return record;
}

Record photons_of(const PhotonChunk &chunk) {
  Record record;
  record.type = RecordType::photons;
  record.chunk = chunk;
  return record;
}

Record blob_of(const EventioBlock &block) {
  Record record;
  record.type = RecordType::blob;
  record.blob_eventio_type = block.type;
  record.blob_eventio_id = block.ident;
  record.blob = block.raw();
  return record;
}

// Run metadata of a stream without CORSIKA blobs: two telescopes at (0, 0) and (100, 0) m.
Metadata light_source_run() {
  Metadata m;
  m["run_number"] = std::int64_t{7};
  m["observation_level_m"] = 2200.0;
  m["telescope_x_m"] = std::vector<double>{0.0, 100.0};
  m["telescope_y_m"] = std::vector<double>{0.0, 0.0};
  m["telescope_z_m"] = std::vector<double>{0.0, 0.0};
  m["telescope_r_m"] = std::vector<double>{12.0, 12.0};
  return m;
}

// Bypass_Optics mode of the tests that do not test modes: 1 for telescope-frame photons and for
// camera-frame photons of single-mirror maps, 2 for camera-frame photons of dual-mirror maps, and
// none for streams without camera- or telescope-frame photons. Mode tests set it explicitly.
std::optional<int> implied_bypass(const std::vector<Record> &records, const CameraMap &camera) {
  bool telescope_frame = false;
  bool camera_frame = false;
  for (const Record &record : records) {
    if (record.type == RecordType::photons) {
      telescope_frame = telescope_frame || record.chunk.frame == Frame::telescope;
      camera_frame = camera_frame || record.chunk.frame == Frame::camera;
    }
  }
  if (telescope_frame) {
    return 1;
  }
  if (!camera_frame) {
    return std::nullopt;
  }
  for (const auto &entry : camera) {
    if (entry.second.mirror_class == 2) {
      return 2;
    }
  }
  return 1;
}

// Writes records through a PsToSimtel and returns the EventIO bytes.
std::string run_adapter(const std::vector<Record> &records, const CameraMap &camera,
                        const std::set<std::string> &allow_pending = {},
                        const std::set<std::string> &scaled = {},
                        const std::set<std::string> &unity = {}) {
  std::ostringstream out;
  SimtelOptions options;
  options.camera = camera;
  options.bypass_optics = implied_bypass(records, camera);
  options.allow_pending = allow_pending;
  options.scaled = scaled;
  options.unity = unity;
  PsToSimtel converter{out, std::move(options)};
  for (const Record &record : records) {
    converter.write(record);
  }
  converter.finish();
  return out.str();
}

void test_camera_map_parsing() {
  std::istringstream good("# comment\n1 1 0\n\n2 2 30.5  # dual\n");
  const CameraMap map = read_camera_map(good);
  CHECK(map.size() == 2);
  CHECK(map.at(2).mirror_class == 2);
  CHECK_NEAR(map.at(2).rotation_deg, 30.5, 1e-12);
  std::istringstream bad_class("1 3 0\n");
  CHECK(throws_error([&] { read_camera_map(bad_class); }));
  std::istringstream duplicate("1 1 0\n1 2 0\n");
  CHECK(throws_error([&] { read_camera_map(duplicate); }));
  std::istringstream extra("1 1 0 0\n");
  CHECK(throws_error([&] { read_camera_map(extra); }));
  std::istringstream nan("1 1 nan\n");
  CHECK(throws_error([&] { read_camera_map(nan); }));
  CHECK(bypass_optics_level(1) == 1);
  CHECK(bypass_optics_level(2) == 2);
}

void test_invalid_camera_map() {
  const CameraMap zero{{0, CameraTelescope{.mirror_class = 1, .rotation_deg = 0.0}}};
  const std::vector<Record> synthetic{record_of(RecordType::run, light_source_run()),
                                      record_of(RecordType::run_end)};
  const std::vector<Record> raw{record_of(RecordType::run, light_source_run()),
                                blob_of(telpos_block({2000.0, 2100.0}))};
  CHECK(throws_error([&] { run_adapter(synthetic, zero); }));
  CHECK(throws_error([&] { run_adapter(raw, zero); }));
  for (double rotation :
       {std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
    const CameraMap bad{{1, CameraTelescope{.mirror_class = 2, .rotation_deg = rotation}}};
    CHECK(throws_error([&] { run_adapter({}, bad); }));
    PhotonChunk chunk = chunk_of(1, Frame::camera, {0.5}, {0.2}, {0.1}, {-0.2});
    CHECK(throws_error([&] {
      camera_to_bypass_convention(chunk,
                                  CameraTelescope{.mirror_class = 2, .rotation_deg = rotation}, 2);
    }));
  }
}

// Hand-computed, input
// (x, y) = (0.5, 0.2) m, (cx, cy) = (0.1, -0.2), camera rotation 30 deg:
//   single mirror: y -> -y, cy -> -cy                 -> (0.5, -0.2), (0.1, 0.2)
//   dual mirror:   the input is the T-aligned camera frame: the photons of the dual-mirror input
//                  are (x, y) = (0.5, -0.2), (cx, cy) = (0.1, 0.2) (y and cy negated, the old
//                  180 deg convention), then x' = x cos r + y sin r = 0.3330127019
//                  y' = y cos r - x sin r = -0.4232050808
//                  cx' = cx cos r + cy sin r = 0.1866025404
//                  cy' = cy cos r - cx sin r = 0.1232050808
void test_camera_conversion() {
  PhotonChunk single = chunk_of(1, Frame::camera, {0.5}, {0.2}, {0.1}, {-0.2});
  camera_to_bypass_convention(single, CameraTelescope{.mirror_class = 1, .rotation_deg = 30.0}, 1);
  CHECK_NEAR(single[Column::x][0], 0.5, 1e-6);
  CHECK_NEAR(single[Column::y][0], -0.2, 1e-6);
  CHECK_NEAR(single[Column::cx][0], 0.1, 1e-6);
  CHECK_NEAR(single[Column::cy][0], 0.2, 1e-6);

  PhotonChunk dual = chunk_of(2, Frame::camera, {0.5}, {-0.2}, {0.1}, {0.2});
  camera_to_bypass_convention(dual, CameraTelescope{.mirror_class = 2, .rotation_deg = 30.0}, 2);
  CHECK_NEAR(dual[Column::x][0], 0.3330127019, 1e-6);
  CHECK_NEAR(dual[Column::y][0], -0.4232050808, 1e-6);
  CHECK_NEAR(dual[Column::cx][0], 0.1866025404, 1e-6);
  CHECK_NEAR(dual[Column::cy][0], 0.1232050808, 1e-6);

  // Dual mirror with no rotation: the output is the input (y = -0.2 and cy = 0.2 in the T frame).
  PhotonChunk identity = chunk_of(2, Frame::camera, {0.5}, {-0.2}, {0.1}, {0.2});
  camera_to_bypass_convention(identity, CameraTelescope{.mirror_class = 2, .rotation_deg = 0.0}, 2);
  CHECK_NEAR(identity[Column::x][0], 0.5, 1e-6);
  CHECK_NEAR(identity[Column::y][0], -0.2, 1e-6);
  CHECK_NEAR(identity[Column::cx][0], 0.1, 1e-6);
  CHECK_NEAR(identity[Column::cy][0], 0.2, 1e-6);
}

// Adapter output for a camera-frame telescope: cm, rotated, labelled ground for sim_telarray.
void test_camera_frame_through_adapter() {
  const CameraMap camera{{2, CameraTelescope{.mirror_class = 2, .rotation_deg = 30.0}}};
  const std::vector<Record> records = {
      record_of(RecordType::run, light_source_run()),
      record_of(RecordType::event, Metadata{{"event_number", std::int64_t{1}}}),
      record_of(RecordType::telescope,
                Metadata{{"telescope_id", std::int64_t{2}}, {"array_index", std::int64_t{0}}}),
      photons_of(chunk_of(2, Frame::camera, {0.5}, {-0.2}, {0.1}, {0.2})),
      record_of(RecordType::telescope_end, Metadata{{"telescope_id", std::int64_t{2}}}),
      record_of(RecordType::event_end),
      record_of(RecordType::run_end),
  };
  const std::vector<EventioBlock> blocks = read_blocks(run_adapter(records, camera));
  bool found = false;
  for (const EventioBlock &block : blocks) {
    if (block.type != iact::telarray) {
      continue;
    }
    for (const EventioBlock &child : subblocks(block)) {
      const TelPhotons p = decode_photons(child);
      CHECK(p.tel == 1);
      CHECK(p.bunches.size() == 1);
      if (p.bunches.size() == 1) {
        // The camera-frame input of a dual mirror is the T-aligned frame (see above).
        CHECK_NEAR(p.bunches[0].x, 33.30127, 1e-3);
        CHECK_NEAR(p.bunches[0].y, -42.320507, 1e-3);
        CHECK_NEAR(p.bunches[0].cx, 0.1866025404, 1e-6);
        CHECK_NEAR(p.bunches[0].cy, 0.1232050808, 1e-6);
        CHECK_NEAR(p.bunches[0].zem, 2000000.0, 1.0);
      }
      found = true;
    }
  }
  CHECK(found);
}

// Camera-frame chunks without zem (light sources) get zem = observation level + z; a chunk
// with zem keeps it.
void test_camera_zem_added() {
  PhotonChunk chunk = chunk_of(2, Frame::camera, {0.5, 0.1}, {0.2, 0.0}, {0.1, 0.0}, {-0.2, 0.0});
  chunk[Column::zem].clear();
  std::vector<float> z = {0.0F, 1.5F};
  chunk[Column::z] = z;
  add_camera_zem(chunk, 2200.0);
  CHECK(chunk.has(Column::zem));
  CHECK_NEAR(chunk[Column::zem][0], 2200.0, 1e-3);
  CHECK_NEAR(chunk[Column::zem][1], 2201.5, 1e-3);

  PhotonChunk no_z = chunk_of(2, Frame::camera, {0.5}, {0.2}, {0.1}, {-0.2});
  no_z[Column::zem].clear();
  add_camera_zem(no_z, 2200.0);
  CHECK_NEAR(no_z[Column::zem][0], 2200.0, 1e-3);

  PhotonChunk kept = chunk_of(2, Frame::camera, {0.5}, {0.2}, {0.1}, {-0.2});
  add_camera_zem(kept, 2200.0);
  CHECK_NEAR(kept[Column::zem][0], 20000.0, 1e-3);

  // Through the adapter: zem in cm in the bunch.
  PhotonChunk source = chunk_of(2, Frame::camera, {0.5}, {0.2}, {0.1}, {-0.2});
  source[Column::zem].clear();
  const CameraMap camera{{2, CameraTelescope{.mirror_class = 1, .rotation_deg = 0.0}}};
  const std::vector<Record> records = {
      record_of(RecordType::run, light_source_run()),
      record_of(RecordType::event, Metadata{{"event_number", std::int64_t{1}}}),
      record_of(RecordType::telescope,
                Metadata{{"telescope_id", std::int64_t{2}}, {"array_index", std::int64_t{0}}}),
      photons_of(source),
      record_of(RecordType::telescope_end, Metadata{{"telescope_id", std::int64_t{2}}}),
      record_of(RecordType::event_end),
      record_of(RecordType::run_end),
  };
  bool found = false;
  for (const EventioBlock &block : read_blocks(run_adapter(records, camera))) {
    if (block.type != iact::telarray) {
      continue;
    }
    for (const EventioBlock &child : subblocks(block)) {
      const TelPhotons p = decode_photons(child);
      CHECK(p.bunches.size() == 1);
      if (p.bunches.size() == 1) {
        CHECK_NEAR(p.bunches[0].zem, 220000.0, 1.0);
      }
      found = true;
    }
  }
  CHECK(found);
}

// TELPOS z is zeroed for camera-map telescopes in mode 1 (see simtel.hpp); ground frame keeps it.
void test_telpos_zeroed_for_camera_only() {
  const CameraMap camera{{1, CameraTelescope{.mirror_class = 1, .rotation_deg = 0.0}}};
  const std::vector<Record> records = {
      record_of(RecordType::run, light_source_run()),
      blob_of(telpos_block({2000.0, 2100.0})),
      record_of(RecordType::event, Metadata{{"event_number", std::int64_t{1}}}),
      record_of(RecordType::telescope,
                Metadata{{"telescope_id", std::int64_t{1}}, {"array_index", std::int64_t{0}}}),
      photons_of(chunk_of(1, Frame::camera, {0.5}, {0.2}, {0.1}, {-0.2})),
      record_of(RecordType::telescope_end, Metadata{{"telescope_id", std::int64_t{1}}}),
      record_of(RecordType::telescope,
                Metadata{{"telescope_id", std::int64_t{2}}, {"array_index", std::int64_t{0}}}),
      photons_of(chunk_of(2, Frame::ground, {0.5}, {0.2}, {0.1}, {-0.2})),
      record_of(RecordType::telescope_end, Metadata{{"telescope_id", std::int64_t{2}}}),
      record_of(RecordType::event_end),
      record_of(RecordType::run_end),
  };
  const std::vector<EventioBlock> blocks = read_blocks(run_adapter(records, camera));
  bool checked = false;
  for (const EventioBlock &block : blocks) {
    if (block.type == iact::telpos) {
      const TelPos pos = decode_telpos(block);
      CHECK(pos.z.size() == 2);
      if (pos.z.size() == 2) {
        CHECK_NEAR(pos.z[0], 0.0, 1e-9);    // camera-frame telescope 1
        CHECK_NEAR(pos.z[1], 2100.0, 1e-3); // ground-frame telescope 2 unchanged
        CHECK_NEAR(pos.r[0], 1200.0, 1e-3); // other columns kept
      }
      checked = true;
      break;
    }
  }
  CHECK(checked);

  // A telescope in the camera map must not carry ground-frame photons.
  const std::vector<Record> mixed = {
      record_of(RecordType::run, light_source_run()),
      record_of(RecordType::event, Metadata{{"event_number", std::int64_t{1}}}),
      record_of(RecordType::telescope,
                Metadata{{"telescope_id", std::int64_t{1}}, {"array_index", std::int64_t{0}}}),
      photons_of(chunk_of(1, Frame::ground, {0.5}, {0.2}, {0.1}, {-0.2})),
  };
  CHECK(throws_error([&] { run_adapter(mixed, camera); }));
  // ... and a camera-frame telescope needs a camera map entry.
  const std::vector<Record> unmapped = {
      record_of(RecordType::run, light_source_run()),
      record_of(RecordType::event, Metadata{{"event_number", std::int64_t{1}}}),
      record_of(RecordType::telescope,
                Metadata{{"telescope_id", std::int64_t{2}}, {"array_index", std::int64_t{0}}}),
      photons_of(chunk_of(2, Frame::camera, {0.5}, {0.2}, {0.1}, {-0.2})),
  };
  CHECK(throws_error([&] { run_adapter(unmapped, camera); }));
}

// Without CORSIKA blobs, RUNH, TELPOS, EVTH, TELOFF, EVTE and RUNE are synthesised.
// Writes records through a PsToSimtel with options and returns the EventIO bytes.
std::string run_adapter_with(const std::vector<Record> &records, SimtelOptions options) {
  std::ostringstream out;
  PsToSimtel converter{out, std::move(options)};
  for (const Record &record : records) {
    converter.write(record);
  }
  converter.finish();
  return out.str();
}

// Mode 3 (--bypass-optics 3): TELPOS heights of camera-map telescopes are kept, the check stays.
void test_telpos_height_kept_with_option() {
  const CameraMap camera{{1, CameraTelescope{.mirror_class = 1, .rotation_deg = 0.0}}};
  const std::vector<Record> records = {
      record_of(RecordType::run, light_source_run()),
      blob_of(telpos_block({2000.0, 2100.0})),
      record_of(RecordType::event, Metadata{{"event_number", std::int64_t{1}}}),
      record_of(RecordType::telescope,
                Metadata{{"telescope_id", std::int64_t{1}}, {"array_index", std::int64_t{0}}}),
      photons_of(chunk_of(1, Frame::camera, {0.5}, {0.2}, {0.1}, {-0.2})),
      record_of(RecordType::telescope_end, Metadata{{"telescope_id", std::int64_t{1}}}),
      record_of(RecordType::event_end),
      record_of(RecordType::run_end),
  };
  SimtelOptions options;
  options.camera = camera;
  options.bypass_optics = 3;
  const std::vector<EventioBlock> blocks = read_blocks(run_adapter_with(records, options));
  bool checked = false;
  for (const EventioBlock &block : blocks) {
    if (block.type == iact::telpos) {
      const TelPos pos = decode_telpos(block);
      CHECK(pos.z.size() == 2);
      if (pos.z.size() == 2) {
        CHECK_NEAR(pos.z[0], 2000.0, 1e-3); // camera-frame telescope 1 keeps its height
        CHECK_NEAR(pos.z[1], 2100.0, 1e-3);
      }
      checked = true;
      break;
    }
  }
  CHECK(checked);

  // A camera-map telescope missing from the TELPOS block is still an error.
  SimtelOptions missing_options;
  missing_options.camera = CameraMap{{3, CameraTelescope{.mirror_class = 1, .rotation_deg = 0.0}}};
  missing_options.bypass_optics = 3;
  const std::vector<Record> missing = {
      record_of(RecordType::run, light_source_run()),
      blob_of(telpos_block({2000.0, 2100.0})),
  };
  CHECK(throws_error([&] { run_adapter_with(missing, missing_options); }));
}

void test_synthesised_telpos_heights() {
  Metadata run = light_source_run();
  run["telescope_z_m"] = std::vector<double>{20.0, 21.0};
  const std::vector<Record> records{
      record_of(RecordType::run, run),
      record_of(RecordType::event, Metadata{{"event_number", std::int64_t{1}}}),
      record_of(RecordType::telescope,
                Metadata{{"telescope_id", std::int64_t{1}}, {"array_index", std::int64_t{0}}}),
      photons_of(chunk_of(1, Frame::camera, {0.5}, {0.2}, {0.1}, {-0.2})),
      record_of(RecordType::telescope_end, Metadata{{"telescope_id", std::int64_t{1}}}),
      record_of(RecordType::event_end),
      record_of(RecordType::run_end),
  };
  for (int mode : {1, 3}) {
    SimtelOptions options;
    options.camera = {{1, CameraTelescope{.mirror_class = 1, .rotation_deg = 0.0}}};
    options.bypass_optics = mode;
    bool checked = false;
    for (const EventioBlock &block : read_blocks(run_adapter_with(records, options))) {
      if (block.type == iact::telpos) {
        const TelPos pos = decode_telpos(block);
        CHECK(pos.z.size() == 2);
        if (pos.z.size() == 2) {
          CHECK_NEAR(pos.z[0], mode == 3 ? 2000.0 : 0.0, 1e-3);
          CHECK_NEAR(pos.z[1], 2100.0, 1e-3);
        }
        checked = true;
      }
    }
    CHECK(checked);
  }
}

PhotonChunk telescope_chunk(std::uint32_t telescope, const std::vector<double> &x,
                            const std::vector<double> &y, const std::vector<double> &z,
                            const std::vector<double> &cx, const std::vector<double> &cy,
                            const std::vector<double> &cz, const std::vector<double> &t) {
  PhotonChunk chunk;
  chunk.telescope_id = telescope;
  chunk.frame = Frame::telescope;
  const std::size_t n = x.size();
  chunk.resize(n, required_columns | column_bit(Column::z) | column_bit(Column::wavelength) |
                      (cz.empty() ? 0U : column_bit(Column::cz)));
  for (std::size_t i = 0; i < n; ++i) {
    chunk[Column::x][i] = static_cast<float>(x[i]);
    chunk[Column::y][i] = static_cast<float>(y[i]);
    chunk[Column::z][i] = static_cast<float>(z[i]);
    chunk[Column::cx][i] = static_cast<float>(cx[i]);
    chunk[Column::cy][i] = static_cast<float>(cy[i]);
    if (!cz.empty()) {
      chunk[Column::cz][i] = static_cast<float>(cz[i]);
    }
    chunk[Column::t][i] = static_cast<float>(t[i]);
    chunk[Column::w][i] = 1.0F;
    chunk[Column::wavelength][i] = 400.0F;
  }
  return chunk;
}

std::vector<Record> telescope_frame_records(std::uint32_t telescope, const PhotonChunk &chunk) {
  return {
      record_of(RecordType::run, light_source_run()),
      record_of(RecordType::event, Metadata{{"event_number", std::int64_t{1}}}),
      record_of(RecordType::telescope, Metadata{{"telescope_id", std::int64_t{telescope}},
                                                {"array_index", std::int64_t{0}}}),
      photons_of(chunk),
      record_of(RecordType::telescope_end, Metadata{{"telescope_id", std::int64_t{telescope}}}),
      record_of(RecordType::event_end),
      record_of(RecordType::run_end),
  };
}

// Bunches of the first telescope photon block of an adapter output.
std::vector<Bunch> first_bunches(const std::string &bytes) {
  for (const EventioBlock &block : read_blocks(bytes)) {
    if (block.type != iact::telarray) {
      continue;
    }
    for (const EventioBlock &child : subblocks(block)) {
      return decode_photons(child).bunches;
    }
  }
  return {};
}

// Telescope frame (dual mirror, Bypass_Optics=1), observation level 2200 m. Emission point
// (0.1, 0.2, 0.5) m, t = 3 ns, direction (0.6, 0, -0.8), towards the plane z = 0: path 0.625 m,
// crossing x = 0.1 + 0.625 * 0.6 = 0.475 m, y = 0.2 m, t = 3 + 0.625 / 0.299792458 ns,
// zem = 2200.5 m (bunch values in cm). An upward photon (cz = +0.8) is rejected.
// Telescope-frame photons keep their own zem (a flasher's emission altitude); without a zem column
// they get observation level + z.
void test_telescope_zem_kept() {
  PhotonChunk given = telescope_chunk(1, {0.1}, {0.2}, {0.5}, {0.0}, {0.0}, {-1.0}, {3.0});
  given[Column::zem] = std::vector<float>{2166.0F};
  telescope_to_bypass_convention(given, 2150.0);
  CHECK(given[Column::zem].size() == 1);
  CHECK_NEAR(given[Column::zem][0], 2166.0, 1e-3);

  PhotonChunk none = telescope_chunk(1, {0.1}, {0.2}, {0.5}, {0.0}, {0.0}, {-1.0}, {3.0});
  none[Column::zem].clear();
  telescope_to_bypass_convention(none, 2150.0);
  CHECK_NEAR(none[Column::zem][0], 2150.5, 1e-3);
}

// The time correction to the plane z = 0 uses the signed path s = -z / cz, as the sphere
// conversion does: a photon below the plane moving down (s < 0) arrives earlier, not later.
void test_telescope_time_uses_signed_path() {
  // z = -0.5 m, cz = -0.8: s = -0.625 m. z = +0.5 m: s = +0.625 m.
  PhotonChunk chunk = telescope_chunk(1, {0.1, 0.1}, {0.2, 0.2}, {-0.5, 0.5}, {0.6, 0.6},
                                      {0.0, 0.0}, {-0.8, -0.8}, {3.0, 3.0});
  telescope_to_bypass_convention(chunk, 2200.0);
  const double dt = 0.625 / 0.299792458;
  CHECK_NEAR(chunk[Column::t][0], 3.0 - dt, 1e-4);
  CHECK(chunk[Column::t][0] < 3.0);
  CHECK_NEAR(chunk[Column::t][1], 3.0 + dt, 1e-4);
  // The crossing point is the back-extrapolated one: x = 0.1 - 0.625 * 0.6.
  CHECK_NEAR(chunk[Column::x][0], 0.1 - 0.625 * 0.6, 1e-5);
}

void test_telescope_frame_through_adapter() {
  const CameraMap camera{{1, CameraTelescope{.mirror_class = 2, .rotation_deg = 30.0}}};
  const double t_out = 3.0 + 0.625 / 0.299792458;
  const std::vector<Bunch> down = first_bunches(
      run_adapter(telescope_frame_records(
                      1, telescope_chunk(1, {0.1}, {0.2}, {0.5}, {0.6}, {0.0}, {-0.8}, {3.0})),
                  camera));
  CHECK(down.size() == 1);
  if (down.size() == 1) {
    CHECK_NEAR(down[0].x, 47.5, 1e-3);
    CHECK_NEAR(down[0].y, 20.0, 1e-3);
    CHECK_NEAR(down[0].cx, 0.6, 1e-6);
    CHECK_NEAR(down[0].cy, 0.0, 1e-6);
    CHECK_NEAR(down[0].ctime, t_out, 1e-4);
    CHECK_NEAR(down[0].zem, 220050.0, 0.1);
    CHECK_NEAR(down[0].photons, 1.0, 1e-6);
    CHECK_NEAR(down[0].lambda, 400.0, 1e-6);
  }
  // An upward photon (cz = +0.8) is rejected, see test_non_downward_cz_rejected.
  CHECK(throws_error([&] {
    run_adapter(telescope_frame_records(
                    1, telescope_chunk(1, {0.1}, {0.2}, {0.5}, {0.6}, {0.0}, {0.8}, {3.0})),
                camera);
  }));
  // Without cz the photon moves downwards: same bunch as cz = -0.8.
  const std::vector<Bunch> implied = first_bunches(run_adapter(
      telescope_frame_records(1, telescope_chunk(1, {0.1}, {0.2}, {0.5}, {0.6}, {0.0}, {}, {3.0})),
      camera));
  CHECK(implied.size() == 1);
  if (implied.size() == 1 && down.size() == 1) {
    CHECK_NEAR(implied[0].x, down[0].x, 1e-4);
    CHECK_NEAR(implied[0].ctime, down[0].ctime, 1e-4);
  }
}

// Bypass_Optics=1 is reported for a telescope-frame telescope; the camera rotation is unused.
void test_telescope_frame_report_and_telpos() {
  const CameraMap camera{{1, CameraTelescope{.mirror_class = 2, .rotation_deg = 30.0}}};
  const std::vector<Record> records = telescope_frame_records(
      1, telescope_chunk(1, {0.1}, {0.2}, {0.5}, {0.6}, {0.0}, {-0.8}, {3.0}));
  std::ostringstream warnings;
  SimtelOptions options;
  options.camera = camera;
  options.bypass_optics = 1;
  options.warnings = &warnings;
  const std::string bytes = run_adapter_with(records, options);
  CHECK(
      warnings.str().find("obdeect stream to-simtel: telescope 1: telescope frame, mirror class 2, "
                          "Bypass_Optics=1\n") != std::string::npos);
  for (const EventioBlock &block : read_blocks(bytes)) {
    if (block.type == iact::telpos) {
      const TelPos pos = decode_telpos(block);
      CHECK(pos.z.size() == 2);
      if (pos.z.size() == 2) {
        CHECK_NEAR(pos.z[0], 0.0, 1e-9);
      }
    }
  }
  // Rotation 0 and 30 deg give the same bunches.
  const std::vector<Bunch> other = first_bunches(
      run_adapter(records, {{1, CameraTelescope{.mirror_class = 2, .rotation_deg = 0.0}}}));
  const std::vector<Bunch> rotated = first_bunches(bytes);
  CHECK(other.size() == 1 && rotated.size() == 1);
  if (other.size() == 1 && rotated.size() == 1) {
    CHECK_NEAR(other[0].x, rotated[0].x, 1e-6);
    CHECK_NEAR(other[0].cx, rotated[0].cx, 1e-6);
  }
}

// Message of a std::invalid_argument from run_adapter contains `fragment` (false if none).
bool rejected_with(const std::vector<Record> &records, const CameraMap &camera,
                   const std::string &fragment) {
  try {
    run_adapter(records, camera);
  } catch (const std::invalid_argument &error) {
    return std::string(error.what()).find(fragment) != std::string::npos;
  } catch (const std::exception &) {
    return false;
  }
  return false;
}

// Upward (cz > 0), horizontal (cz = 0) and non-finite cz are rejected in every frame, and the
// rejection names the frame. Downward cz is written as before.
void test_non_downward_cz_rejected() {
  const CameraMap dual{{1, CameraTelescope{.mirror_class = 2, .rotation_deg = 0.0}}};
  const CameraMap camera{{2, CameraTelescope{.mirror_class = 2, .rotation_deg = 30.0}}};
  const std::string telescope_msg = "telescope-frame photon must move downwards";
  const std::string ground_msg = "ground-frame photon must move downwards";
  // Telescope frame: upward (cx = 0.6, cz = 0.8), horizontal (cx = 1, cz = 0), NaN cz.
  CHECK(rejected_with(telescope_frame_records(
                          1, telescope_chunk(1, {0.1}, {0.2}, {0.5}, {0.6}, {0.0}, {0.8}, {3.0})),
                      dual, telescope_msg));
  CHECK(rejected_with(telescope_frame_records(
                          1, telescope_chunk(1, {0.1}, {0.2}, {0.5}, {1.0}, {0.0}, {0.0}, {3.0})),
                      dual, telescope_msg));
  CHECK(rejected_with(telescope_frame_records(1, telescope_chunk(1, {0.1}, {0.2}, {0.5}, {0.6},
                                                                 {0.0}, {std::nanf("")}, {3.0})),
                      dual, telescope_msg));
  // A rejected telescope-frame chunk is left unchanged.
  PhotonChunk upward = telescope_chunk(1, {0.1}, {0.2}, {0.5}, {0.6}, {0.0}, {0.8}, {3.0});
  CHECK(throws_error([&] { telescope_to_bypass_convention(upward, 2200.0); }));
  CHECK_NEAR(upward[Column::x][0], 0.1, 1e-6);
  CHECK_NEAR(upward[Column::t][0], 3.0, 1e-6);

  // Ground frame: upward cz column rejected, downward cz column accepted.
  PhotonChunk up_ground = chunk_of(1, Frame::ground, {0.5}, {0.2}, {0.1}, {-0.2});
  up_ground[Column::cz] = {0.9539F};
  CHECK(rejected_with(telescope_frame_records(1, up_ground), {}, ground_msg));
  PhotonChunk down_ground = chunk_of(1, Frame::ground, {0.5}, {0.2}, {0.1}, {-0.2});
  down_ground[Column::cz] = {-0.9539F};
  CHECK(!throws_error([&] { run_adapter(telescope_frame_records(1, down_ground), {}); }));

  // Camera frame: photons are at the camera entrance. The sign of cz follows the mirror class of
  // the telescope (dual mirror: cz < 0, the natural direction in the T-aligned frame), so a
  // dual-mirror camera photon with cz > 0 is rejected, and the natural one is accepted.
  PhotonChunk up_camera = chunk_of(2, Frame::camera, {0.5}, {-0.2}, {0.1}, {0.2});
  up_camera[Column::cz] = {0.9539F};
  CHECK(rejected_with(telescope_frame_records(2, up_camera), camera, "cz < 0"));
  PhotonChunk down_camera = chunk_of(2, Frame::camera, {0.5}, {-0.2}, {0.1}, {0.2});
  down_camera[Column::cz] = {-0.9539F};
  CHECK(!throws_error([&] { run_adapter(telescope_frame_records(2, down_camera), camera); }));
}

// Telescope-frame photons need a dual-mirror camera map entry and a single frame per telescope.
void test_telescope_frame_rejected() {
  const PhotonChunk tframe = telescope_chunk(1, {0.1}, {0.2}, {0.5}, {0.6}, {0.0}, {-0.8}, {3.0});
  const std::vector<Record> records = telescope_frame_records(1, tframe);
  CHECK(throws_error([&] { run_adapter(records, {}); })); // no entry
  CHECK(throws_error([&] {
    run_adapter(records, {{1, CameraTelescope{.mirror_class = 1, .rotation_deg = 0.0}}});
  })); // single
  CHECK(throws_error([&] {
    run_adapter(records, {{2, CameraTelescope{.mirror_class = 2, .rotation_deg = 0.0}}});
  })); // other id
  CHECK(!throws_error([&] {
    run_adapter(records, {{1, CameraTelescope{.mirror_class = 2, .rotation_deg = 0.0}}});
  }));

  // A photon parallel to the plane z = 0, and a chunk without z, are errors.
  const CameraMap dual{{1, CameraTelescope{.mirror_class = 2, .rotation_deg = 0.0}}};
  CHECK(throws_error([&] {
    run_adapter(telescope_frame_records(
                    1, telescope_chunk(1, {0.1}, {0.2}, {0.5}, {1.0}, {0.0}, {0.0}, {3.0})),
                dual);
  }));
  PhotonChunk no_z = tframe;
  no_z[Column::z].clear();
  CHECK(throws_error([&] { telescope_to_bypass_convention(no_z, 2200.0); }));
  for (const float bad : {std::nanf(""), INFINITY}) {
    PhotonChunk bad_direction = tframe; // with an explicit cz column
    bad_direction[Column::cx][0] = bad;
    CHECK(throws_error([&] { telescope_to_bypass_convention(bad_direction, 2200.0); }));
    PhotonChunk bad_cy = tframe;
    bad_cy[Column::cy][0] = bad;
    CHECK(throws_error([&] { telescope_to_bypass_convention(bad_cy, 2200.0); }));
  }
  // A direction that is not a unit vector, and results out of float range, are errors; the
  // chunk is left unchanged.
  PhotonChunk not_unit = tframe;
  not_unit[Column::cx][0] = 0.0F;
  not_unit[Column::cz][0] = -2.0F;
  CHECK(throws_error([&] { telescope_to_bypass_convention(not_unit, 2200.0); }));
  CHECK_NEAR(not_unit[Column::x][0], 0.1, 1e-6);
  PhotonChunk implied_not_unit = telescope_chunk(1, {0.1}, {0.2}, {0.5}, {0.9}, {0.9}, {}, {3.0});
  try {
    telescope_to_bypass_convention(implied_not_unit, 2200.0);
    CHECK(false);
  } catch (const std::invalid_argument &error) {
    CHECK(std::string(error.what()).find("unit vector") != std::string::npos);
  }
  PhotonChunk tiny_cz = telescope_chunk(1, {0.1}, {0.2}, {5.0}, {1.0}, {0.0}, {-1e-38}, {3.0});
  CHECK(throws_error([&] { telescope_to_bypass_convention(tiny_cz, 2200.0); }));
  CHECK_NEAR(tiny_cz[Column::t][0], 3.0, 1e-6);
  PhotonChunk bad_level = tframe;
  CHECK(throws_error([&] { telescope_to_bypass_convention(bad_level, std::nan("")); }));

  // Camera and telescope frame for one telescope in one run.
  for (const Frame first : {Frame::camera, Frame::telescope}) {
    std::vector<Record> mixed = telescope_frame_records(1, tframe);
    const PhotonChunk camera_chunk = chunk_of(1, Frame::camera, {0.5}, {0.2}, {0.1}, {-0.2});
    const PhotonChunk a = first == Frame::camera ? camera_chunk : tframe;
    const PhotonChunk b = first == Frame::camera ? tframe : camera_chunk;
    mixed[3] = photons_of(a);
    mixed.insert(mixed.begin() + 4, photons_of(b));
    CHECK(throws_error([&] { run_adapter(mixed, dual); }));
  }
  // Ground frame for a camera-map telescope is still an error.
  CHECK(throws_error([&] {
    run_adapter(telescope_frame_records(1, chunk_of(1, Frame::ground, {0.5}, {0.2}, {0.1}, {-0.2})),
                dual);
  }));
}

// Sphere runs (ground_representation "sphere", docs/stream/format.md). Telescope 1 is at the origin
// with radius 12 m (light_source_run).
Metadata sphere_run() {
  Metadata m = light_source_run();
  m["ground_representation"] = std::string("sphere");
  return m;
}

// Ground-frame sphere rows of telescope 1: x y z cx cy cz t zem w wavelength.
PhotonChunk sphere_chunk(const std::vector<double> &x, const std::vector<double> &y,
                         const std::vector<double> &z, const std::vector<double> &cx,
                         const std::vector<double> &cy, const std::vector<double> &cz,
                         const std::vector<double> &t) {
  PhotonChunk chunk;
  chunk.telescope_id = 1;
  chunk.frame = Frame::ground;
  const std::size_t n = x.size();
  chunk.resize(n, required_columns | column_bit(Column::z) | column_bit(Column::cz) |
                      column_bit(Column::zem) | column_bit(Column::wavelength));
  for (std::size_t i = 0; i < n; ++i) {
    chunk[Column::x][i] = static_cast<float>(x[i]);
    chunk[Column::y][i] = static_cast<float>(y[i]);
    chunk[Column::z][i] = static_cast<float>(z[i]);
    chunk[Column::cx][i] = static_cast<float>(cx[i]);
    chunk[Column::cy][i] = static_cast<float>(cy[i]);
    chunk[Column::cz][i] = static_cast<float>(cz[i]);
    chunk[Column::t][i] = static_cast<float>(t[i]);
    chunk[Column::w][i] = 1.0F;
    chunk[Column::zem][i] = 2200.0F;
    chunk[Column::wavelength][i] = 400.0F;
  }
  return chunk;
}

std::vector<Record> sphere_records(const Metadata &run, const PhotonChunk &chunk) {
  return {
      record_of(RecordType::run, run),
      record_of(RecordType::event, Metadata{{"event_number", std::int64_t{1}}}),
      record_of(RecordType::telescope,
                Metadata{{"telescope_id", std::int64_t{1}}, {"array_index", std::int64_t{0}}}),
      photons_of(chunk),
      record_of(RecordType::telescope_end, Metadata{{"telescope_id", std::int64_t{1}}}),
      record_of(RecordType::event_end),
      record_of(RecordType::run_end),
  };
}

// Downward rows on the sphere become the crossing of the plane z = 0 along their line, with the
// time of the crossing; rows starting inside the sphere, upward and horizontal rows are rejected.
void test_sphere_to_plane() {
  const double c = 0.299792458;
  const double xa = std::sqrt(108.0); // on the sphere (R = 12 m) at z = 6 m
  // Direction (0.6, 0, -0.8): s = -z / cz = 7.5 m, so the crossing is at x + 4.5 m.
  // The second row starts at z = -6 m: s = -7.5 m, the crossing lies at x - 4.5 m (behind it).
  PhotonChunk chunk = sphere_chunk({xa, xa}, {0.0, 0.0}, {6.0, -6.0}, {0.6, 0.6}, {0.0, 0.0},
                                   {-0.8, -0.8}, {1.0, 2.0});
  chunk[Column::path] = {0.5F, 0.5F};
  PhotonChunk converted = chunk;
  sphere_to_plane_bunches(converted, 12.0);
  CHECK(!converted.has(Column::z) && !converted.has(Column::path));
  CHECK(converted.has(Column::cz) && converted.has(Column::zem) && converted.has(Column::w));
  CHECK_NEAR(converted[Column::x][0], xa + 4.5, 1e-4);
  CHECK_NEAR(converted[Column::x][1], xa - 4.5, 1e-4);
  CHECK_NEAR(converted[Column::y][0], 0.0, 1e-6);
  CHECK_NEAR(converted[Column::cz][0], -0.8, 1e-6);
  CHECK_NEAR(converted[Column::t][0], 1.0 + 7.5 / c, 1e-3);
  CHECK_NEAR(converted[Column::t][1], 2.0 - 7.5 / c, 1e-3);
  CHECK_NEAR(converted[Column::zem][0], 2200.0, 1e-3);
  CHECK_NEAR(converted[Column::wavelength][1], 400.0, 1e-6);

  // The run is written as a plane run: the EventIO equals that of the converted plane rows
  // under a run without ground_representation.
  const std::string sphere_out = run_adapter(sphere_records(sphere_run(), chunk), {});
  const std::string plane_out = run_adapter(sphere_records(light_source_run(), converted), {});
  CHECK(!sphere_out.empty());
  CHECK(sphere_out == plane_out);

  // Rows starting inside the sphere (|r| = 3 m and |r| = 11.5 m) are rejected, chunk unchanged.
  for (const PhotonChunk &inside :
       {sphere_chunk({3.0}, {0.0}, {0.0}, {0.6}, {0.0}, {-0.8}, {1.0}),
        sphere_chunk({xa}, {0.0}, {-5.0}, {0.6}, {0.0}, {-0.8}, {1.0})}) {
    PhotonChunk unchanged = inside;
    CHECK(throws_error([&] { sphere_to_plane_bunches(unchanged, 12.0); }));
    CHECK(unchanged.columns == inside.columns);
    try {
      run_adapter(sphere_records(sphere_run(), inside), {});
      CHECK(false);
    } catch (const std::invalid_argument &error) {
      CHECK(std::string(error.what())
                .find("inside the telescope sphere: not representable for "
                      "sim_telarray") != std::string::npos);
    }
  }

  // Upward and horizontal rows on the sphere are rejected.
  const std::string downward_msg = "ground-frame photon must move downwards";
  CHECK(throws_error([&] {
    run_adapter(
        sphere_records(sphere_run(), sphere_chunk({xa}, {0.0}, {6.0}, {0.6}, {0.0}, {0.8}, {1.0})),
        {});
  }));
  CHECK(rejected_with(
      sphere_records(sphere_run(), sphere_chunk({12.0}, {0.0}, {0.0}, {1.0}, {0.0}, {0.0}, {1.0})),
      {}, downward_msg));

  // Rows outside the sphere, rows without z, and telescopes without a radius are rejected.
  CHECK(throws_error([&] {
    run_adapter(sphere_records(sphere_run(),
                               sphere_chunk({0.0}, {0.0}, {13.0}, {0.0}, {0.0}, {-1.0}, {1.0})),
                {});
  }));
  PhotonChunk no_z = sphere_chunk({xa}, {0.0}, {6.0}, {0.6}, {0.0}, {-0.8}, {1.0});
  no_z[Column::z].clear();
  CHECK(throws_error([&] { run_adapter(sphere_records(sphere_run(), no_z), {}); }));
  PhotonChunk no_radius = sphere_chunk({xa}, {0.0}, {6.0}, {0.6}, {0.0}, {-0.8}, {1.0});
  no_radius.telescope_id = 3; // the light-source run has two telescopes
  CHECK(throws_error([&] { run_adapter(sphere_records(sphere_run(), no_radius), {}); }));

  // Plane rows (no z column) in a sphere run are rejected: sphere rows need z and cz.
  CHECK(throws_error([&] {
    run_adapter(
        sphere_records(sphere_run(), chunk_of(1, Frame::ground, {0.5}, {0.2}, {0.1}, {-0.2})), {});
  }));
}

// A plane run is unchanged: downward ground rows with a z column are written as before.
void test_plane_run_unchanged() {
  const PhotonChunk plane = chunk_of(1, Frame::ground, {0.5}, {0.2}, {0.1}, {-0.2});
  CHECK(!throws_error([&] { run_adapter(sphere_records(light_source_run(), plane), {}); }));
  // An invalid run representation is rejected.
  Metadata flat = light_source_run();
  flat["ground_representation"] = std::string("flat");
  CHECK(throws_error([&] { run_adapter(sphere_records(flat, plane), {}); }));
}

// Atmospheric table of three levels (a stand-in for a CORSIKA atmprof file).
AtmosphereTable three_level_table() {
  AtmosphereTable table;
  table.profile_id = custom_profile_id;
  table.file_name = "test_atmprof.dat";
  table.alt_km = {0.0, 1.0, 5.0};
  table.rho = {1.2, 1.0, 0.5};
  table.thick = {1000.0, 900.0, 500.0};
  table.refidx_m1 = {2.9e-4, 2.7e-4, 2.2e-4};
  return table;
}

// Light-source records with one telescope: run, one event, end.
std::vector<Record> light_source_records() {
  return {
      record_of(RecordType::run, light_source_run()),
      record_of(RecordType::event, Metadata{{"event_number", std::int64_t{3}}}),
      record_of(RecordType::telescope,
                Metadata{{"telescope_id", std::int64_t{1}}, {"array_index", std::int64_t{0}}}),
      photons_of(chunk_of(1, Frame::ground, {0.5, 1.5}, {0.2, 0.0}, {0.1, 0.0}, {-0.2, 0.0})),
      record_of(RecordType::telescope_end, Metadata{{"telescope_id", std::int64_t{1}}}),
      record_of(RecordType::event_end),
      record_of(RecordType::run_end),
  };
}

// Table text, parsing and the rejected variants.
void test_atmprof_text() {
  std::istringstream text("# altitude_km density thickness n-1\n"
                          "0.0  1.2  1000.0 2.9e-4 extra ignored\n"
                          "\n"
                          "  1.0\t1.0\t900.0\t2.7e-4  # trailing comment\n"
                          "5.0 0.5 500.0 2.2e-4\n");
  const AtmosphereTable table = read_atmprof_text(text, "t.dat");
  CHECK(table.profile_id == custom_profile_id);
  CHECK(table.file_name == "t.dat");
  CHECK(table.alt_km == std::vector<double>({0.0, 1.0, 5.0}));
  CHECK(table.rho == std::vector<double>({1.2, 1.0, 0.5}));
  CHECK(table.thick == std::vector<double>({1000.0, 900.0, 500.0}));
  CHECK(table.refidx_m1 == std::vector<double>({2.9e-4, 2.7e-4, 2.2e-4}));

  const auto parse = [](const char *content) {
    std::istringstream in(content);
    return read_atmprof_text(in, "bad.dat");
  };
  CHECK(throws_error([&] { parse("0 1.2 1000\n1 1.0 900 2.7e-4\n"); }));  // 3 columns
  CHECK(throws_error([&] { parse("0 1.2 x 2.9e-4\n1 1 900 2e-4\n"); }));  // not a number
  CHECK(throws_error([&] { parse("0 1.2 1000 nan\n1 1 900 2e-4\n"); }));  // not finite
  CHECK(throws_error([&] { parse("1 1.2 1000 2e-4\n0 1 900 2e-4\n"); })); // descending
  CHECK(throws_error([&] { parse("0 1.2 1000 2e-4\n"); }));               // one level
  CHECK(throws_error([&] { parse("0 -1 1000 2e-4\n1 1 900 2e-4\n"); }));  // negative density
  std::string many;
  for (int i = 0; i < 121; ++i) {
    many += std::to_string(i) + " 1 1 1e-4\n";
  }
  CHECK(throws_error([&] { parse(many.c_str()); })); // 121 levels
}

// Without CORSIKA headers the table is written as ATMPROF 99 before the first EVTH, with the
// run's observation level; EVTH word 77 names the same profile.
void test_atmprof_synthesised() {
  SimtelOptions options;
  options.atmprof = three_level_table();
  std::ostringstream warnings;
  options.warnings = &warnings;
  const std::vector<EventioBlock> blocks =
      read_blocks(run_adapter_with(light_source_records(), options));
  std::vector<std::uint32_t> types;
  for (const EventioBlock &block : blocks) {
    types.push_back(block.type);
  }
  const std::vector<std::uint32_t> expected = {iact::runh,     iact::inputcfg, iact::atmprof,
                                               iact::telpos,   iact::evth,     iact::teloff,
                                               iact::telarray, iact::evte,     iact::rune};
  CHECK(types == expected);
  if (types != expected) {
    return;
  }
  const EventioBlock &atmprof = blocks[2]; // before TELPOS, as in CORSIKA
  CHECK(atmprof.ident == custom_profile_id);
  const AtmosphereTable table = decode_atmprof(atmprof);
  CHECK(table.observation_level_cm == 220000.0); // run metadata, 2200 m
  CHECK(table.alt_km == std::vector<double>({0.0, 1.0, 5.0}));
  CHECK(table.refidx_m1 == std::vector<double>({2.9e-4, 2.7e-4, 2.2e-4}));
  const std::vector<float> evth = decode_float_block(blocks[4]);
  const auto flags = static_cast<std::int64_t>(std::llround(evth[76]));
  CHECK(((flags >> 10) & 0x3FF) == custom_profile_id); // profile of EVTH word 77
  CHECK(warnings.str().find("EVTH") != std::string::npos);
  CHECK(warnings.str().find("ATMPROF") == std::string::npos); // table given: no note
}

// Without a table the output is unchanged, and each synthesised header is reported.
void test_synthesised_warnings() {
  std::ostringstream warnings;
  SimtelOptions options;
  options.warnings = &warnings;
  const std::vector<EventioBlock> blocks =
      read_blocks(run_adapter_with(light_source_records(), options));
  for (const EventioBlock &block : blocks) {
    CHECK(block.type != iact::atmprof);
  }
  const std::string text = warnings.str();
  for (const char *name : {"RUNH", "TELPOS", "EVTH", "TELOFF", "EVTE", "INPUTCFG", "RUNE"}) {
    CHECK(text.find(std::string("no CORSIKA ") + name + " block") != std::string::npos);
  }
  CHECK(text.find("--atmprof FILE") != std::string::npos);
  // The same stream without a warning stream gives the same bytes.
  CHECK(run_adapter_with(light_source_records(), SimtelOptions{}) ==
        run_adapter(light_source_records(), {}));
}

// A CORSIKA EVTH names its own profile: the ATMPROF block takes that number and comes before it.
void test_atmprof_takes_evth_profile() {
  std::vector<Record> records = light_source_records();
  records.insert(records.begin() + 2, blob_of(evth_block(3.0F)));
  records.insert(records.begin() + 2, blob_of(teloff_block()));
  SimtelOptions options;
  options.atmprof = three_level_table();
  const std::vector<EventioBlock> blocks = read_blocks(run_adapter_with(records, options));
  std::size_t atmprof_at = blocks.size();
  std::size_t evth_at = blocks.size();
  for (std::size_t i = 0; i < blocks.size(); ++i) {
    if (blocks[i].type == iact::atmprof) {
      atmprof_at = i;
    }
    if (blocks[i].type == iact::evth) {
      evth_at = i;
    }
  }
  CHECK(atmprof_at < evth_at);
  if (atmprof_at < blocks.size()) {
    CHECK(blocks[atmprof_at].ident == 5); // evth_block() names atmosphere 5 (word 77)
  }
}

// A stream with its own ATMPROF block cannot take --atmprof as well.
void test_atmprof_option_conflicts_with_stream() {
  std::vector<Record> records = light_source_records();
  records.insert(records.begin() + 1, blob_of(make_atmprof_block(three_level_table())));
  SimtelOptions options;
  options.atmprof = three_level_table();
  CHECK(throws_error([&] { run_adapter_with(records, options); }));
  // Without the option the block passes through unchanged.
  CHECK(!throws_error([&] { run_adapter_with(records, SimtelOptions{}); }));
}

// CORSIKA output carries all headers: no warnings, and the bytes are the input's.
void test_no_warnings_with_corsika_headers() {
  const std::string input = corsika_file(1);
  std::ostringstream stream_bytes;
  {
    Writer writer{stream_bytes, "test_simtel"};
    std::istringstream in(input);
    corsika_to_records(in, [&writer](const Record &record) { write_record(writer, record); });
    writer.finish();
  }
  std::istringstream stream_in(stream_bytes.str());
  std::ostringstream output;
  std::ostringstream warnings;
  stream_to_simtel(stream_in, output,
                   SimtelOptions{.camera = CameraMap{},
                                 .atmprof = std::nullopt,
                                 .warnings = &warnings,
                                 .allow_pending = {},
                                 .scaled = {},
                                 .bypass_optics = std::nullopt,
                                 .unity = {}});
  CHECK(output.str() == input);
  CHECK(warnings.str().empty());
}

void test_synthesised_headers() {
  const std::vector<Record> records = {
      record_of(RecordType::run, light_source_run()),
      record_of(RecordType::event, Metadata{{"event_number", std::int64_t{3}}}),
      record_of(RecordType::telescope,
                Metadata{{"telescope_id", std::int64_t{1}}, {"array_index", std::int64_t{0}}}),
      photons_of(chunk_of(1, Frame::ground, {0.5, 1.5}, {0.2, 0.0}, {0.1, 0.0}, {-0.2, 0.0})),
      record_of(RecordType::telescope_end, Metadata{{"telescope_id", std::int64_t{1}}}),
      record_of(RecordType::event_end),
      record_of(RecordType::run_end),
  };
  const std::vector<EventioBlock> blocks = read_blocks(run_adapter(records, {}));
  std::vector<std::uint32_t> types;
  for (const EventioBlock &block : blocks) {
    types.push_back(block.type);
  }
  const std::vector<std::uint32_t> expected = {iact::runh, iact::inputcfg, iact::telpos,
                                               iact::evth, iact::teloff,   iact::telarray,
                                               iact::evte, iact::rune};
  CHECK(types == expected);
  if (types == expected) {
    const std::vector<float> runh = decode_float_block(blocks[0]);
    CHECK_NEAR(runh[1], 7.0, 0.0);       // run number, word 2
    CHECK_NEAR(runh[5], 220000.0, 1e-3); // observation level, word 6 [cm]
    const TelPos pos = decode_telpos(blocks[2]);
    CHECK(pos.x.size() == 2);
    CHECK_NEAR(pos.x[1], 10000.0, 1e-3); // second telescope at 100 m
    CHECK_NEAR(pos.r[0], 1200.0, 1e-3);
    const std::vector<float> evth = decode_float_block(blocks[3]);
    CHECK_NEAR(evth[1], 3.0, 0.0);       // event number, word 2
    CHECK_NEAR(evth[43], 7.0, 0.0);      // run number, word 44
    CHECK_NEAR(evth[4], 220000.0, 1e-3); // word 5 [cm]
    const std::vector<float> evte = decode_float_block(blocks[6]);
    CHECK_NEAR(evte[1], 3.0, 0.0);
    // RUNE body: count 3, "RUNE", run number, number of showers.
    const std::vector<std::uint8_t> &body = blocks[7].body;
    CHECK(body.size() == 16);
    if (body.size() == 16) {
      CHECK(std::string(body.begin() + 4, body.begin() + 8) == "RUNE");
      float run_value = 0.0F;
      float showers = 0.0F;
      std::memcpy(&run_value, body.data() + 8, 4);
      std::memcpy(&showers, body.data() + 12, 4);
      CHECK_NEAR(run_value, 7.0, 0.0);
      CHECK_NEAR(showers, 1.0, 0.0);
    }
  }
}

// Records of a light-source run with `events` events of one telescope each.
std::vector<Record> light_source_events(int events) {
  std::vector<Record> records = {record_of(RecordType::run, light_source_run())};
  for (int i = 1; i <= events; ++i) {
    records.push_back(record_of(RecordType::event, Metadata{{"event_number", std::int64_t{i}}}));
    records.push_back(record_of(RecordType::telescope, Metadata{{"telescope_id", std::int64_t{1}},
                                                                {"array_index", std::int64_t{0}}}));
    records.push_back(
        photons_of(chunk_of(1, Frame::ground, {0.5, 1.5}, {0.2, 0.0}, {0.1, 0.0}, {-0.2, 0.0})));
    records.push_back(
        record_of(RecordType::telescope_end, Metadata{{"telescope_id", std::int64_t{1}}}));
    records.push_back(record_of(RecordType::event_end));
  }
  records.push_back(record_of(RecordType::run_end));
  return records;
}

// The synthesised run end counts the events written. The synthesised INPUTCFG comes right after
// RUNH with NSHOW 0 (the event count is not known at the start of the run).
void test_synthesised_run_end_counts_events() {
  for (const int events : {1, 4}) {
    const std::vector<EventioBlock> blocks =
        read_blocks(run_adapter(light_source_events(events), {}));
    const EventioBlock &rune = blocks.back();
    CHECK(blocks[0].type == iact::runh);
    CHECK(blocks[1].type == iact::inputcfg);
    CHECK(rune.type == iact::rune);
    if (rune.type != iact::rune || blocks[1].type != iact::inputcfg) {
      return;
    }
    // RUNE: count 3, "RUNE", run number, number of showers.
    CHECK(rune.body.size() == 16);
    float showers = 0.0F;
    std::memcpy(&showers, rune.body.data() + 12, 4);
    CHECK_NEAR(showers, static_cast<double>(events), 0.0);
    // INPUTCFG: int32 line count, then int16 length and text per line.
    const std::vector<std::uint8_t> &body = blocks[1].body;
    CHECK(body.size() >= 6);
    std::int32_t lines = 0;
    std::int16_t length = 0;
    std::memcpy(&lines, body.data(), 4);
    std::memcpy(&length, body.data() + 4, 2);
    CHECK(lines == 1);
    const std::string text(body.begin() + 6, body.begin() + 6 + length);
    CHECK(text == "NSHOW 0");
  }
  // A stream with its own INPUTCFG keeps it and gets no second one.
  std::vector<Record> records = light_source_events(2);
  std::vector<std::uint8_t> body = {1, 0, 0, 0, 7, 0};
  const std::string line = "NSHOW 2";
  body.insert(body.end(), line.begin(), line.end());
  records.insert(records.begin() + 1, blob_of(make_block(iact::inputcfg, 0, 0, body)));
  int count = 0;
  for (const EventioBlock &block : read_blocks(run_adapter(records, {}))) {
    count += block.type == iact::inputcfg ? 1 : 0;
  }
  CHECK(count == 1);
}

// A run without events still gets RUNH, INPUTCFG, TELPOS and RUNE, in that order.
void test_run_without_events() {
  std::vector<std::uint32_t> types;
  for (const EventioBlock &block : read_blocks(run_adapter(light_source_events(0), {}))) {
    types.push_back(block.type);
  }
  const std::vector<std::uint32_t> expected = {iact::runh, iact::inputcfg, iact::telpos,
                                               iact::rune};
  CHECK(types == expected);
}

// A TELPOS of the stream is held until the --atmprof ATMPROF is written.
void test_atmprof_before_stream_telpos() {
  std::vector<Record> records = light_source_events(1);
  records.insert(records.begin() + 1, blob_of(telpos_block({2000.0, 2100.0})));
  SimtelOptions options;
  options.atmprof = three_level_table();
  std::vector<std::uint32_t> types;
  for (const EventioBlock &block : read_blocks(run_adapter_with(records, options))) {
    types.push_back(block.type);
  }
  const std::vector<std::uint32_t> expected = {iact::runh,     iact::inputcfg, iact::atmprof,
                                               iact::telpos,   iact::evth,     iact::teloff,
                                               iact::telarray, iact::evte,     iact::rune};
  CHECK(types == expected);
}

// A stream without the metadata sim_telarray needs is rejected, not padded with defaults.
void test_missing_metadata_rejected() {
  Metadata run;
  run["run_number"] = std::int64_t{1};
  const std::vector<Record> records = {
      record_of(RecordType::run, run),
      record_of(RecordType::event, Metadata{{"event_number", std::int64_t{1}}}),
  };
  CHECK(throws_error([&] { run_adapter(records, {}); }));
}

// Sky and telescope frames must not reach sim_telarray.
void test_frames_rejected() {
  const std::vector<Record> sky = {
      record_of(RecordType::run, light_source_run()),
      record_of(RecordType::event, Metadata{{"event_number", std::int64_t{1}}}),
      record_of(RecordType::telescope,
                Metadata{{"telescope_id", std::int64_t{1}}, {"array_index", std::int64_t{0}}}),
      photons_of(chunk_of(1, Frame::sky, {0.5}, {0.2}, {0.1}, {-0.2})),
  };
  CHECK(throws_error([&] { run_adapter(sky, {}); }));
  std::vector<Record> telescope_frame = sky;
  telescope_frame.back() = photons_of(chunk_of(1, Frame::telescope, {0.5}, {0.2}, {0.1}, {-0.2}));
  CHECK(throws_error([&] { run_adapter(telescope_frame, {}); }));
}

Metadata efficiency_status_of(const std::string &factor, const std::string &state) {
  return Metadata{{"factors", factor}, {factor + ".state", state}};
}

// One event with telescope 2 in `frame`; the efficiency status records come before the event (run)
// or after the telescope record (telescope).
std::vector<Record>
efficiency_status_run(Frame frame, const std::vector<Metadata> &run_efficiency_statuses,
                      const std::vector<Metadata> &telescope_efficiency_statuses) {
  std::vector<Record> records = {record_of(RecordType::run, light_source_run())};
  for (const Metadata &efficiency_status : run_efficiency_statuses) {
    records.push_back(record_of(RecordType::efficiency_status, efficiency_status));
  }
  records.push_back(record_of(RecordType::event, Metadata{{"event_number", std::int64_t{1}}}));
  records.push_back(record_of(RecordType::telescope, Metadata{{"telescope_id", std::int64_t{2}},
                                                              {"array_index", std::int64_t{0}}}));
  for (const Metadata &efficiency_status : telescope_efficiency_statuses) {
    records.push_back(record_of(RecordType::efficiency_status, efficiency_status));
  }
  records.push_back(photons_of(chunk_of(2, frame, {0.5}, {0.2}, {0.1}, {-0.2})));
  records.push_back(
      record_of(RecordType::telescope_end, Metadata{{"telescope_id", std::int64_t{2}}}));
  records.push_back(record_of(RecordType::event_end));
  records.push_back(record_of(RecordType::run_end));
  return records;
}

// Efficiency status rules (docs/stream/efficiency-status.md): which factors sim_telarray may leave
// to itself in each frame, and which ones must be applied upstream. Camera-frame fixtures carry
// `atmosphere` applied, because sim_telarray does not apply the atmosphere in that frame.
void test_efficiency_status_rules() {
  const CameraMap camera{{2, CameraTelescope{.mirror_class = 1, .rotation_deg = 0.0}}};
  const std::set<std::string> constant_allowed{"telescope_transmission_constant"};
  const std::string constant = "telescope_transmission_constant";
  const Metadata atmosphere = efficiency_status_of("atmosphere", "applied");

  // Pending constant part of the telescope transmission (angular mode) in camera frame.
  const auto constant_run = efficiency_status_run(
      Frame::camera, {efficiency_status_of(constant, "pending"), atmosphere}, {});
  CHECK(throws_error([&] { run_adapter(constant_run, camera); }));
  CHECK(!throws_error([&] { run_adapter(constant_run, camera, constant_allowed); }));
  // Ground frame: the same factor is not in the sim_telarray list either.
  CHECK(throws_error([&] {
    run_adapter(
        efficiency_status_run(Frame::ground, {efficiency_status_of(constant, "pending")}, {}), {});
  }));

  // A traced camera window is already applied upstream.
  CHECK(!throws_error([&] {
    run_adapter(
        efficiency_status_run(Frame::camera,
                              {efficiency_status_of("camera_filter", "pending"), atmosphere}, {}),
        camera);
  }));
  // Telescope 2 inherits the traced window. Telescope 1 overrides it with a pending window.
  {
    auto records = efficiency_status_run(
        Frame::camera, {efficiency_status_of("camera_window", "applied"), atmosphere}, {});
    records.insert(
        records.end() - 2,
        {
            record_of(RecordType::telescope, Metadata{{"telescope_id", std::int64_t{1}},
                                                      {"array_index", std::int64_t{0}}}),
            record_of(RecordType::efficiency_status,
                      efficiency_status_of("camera_window", "pending")),
            photons_of(chunk_of(1, Frame::camera, {0.5}, {0.2}, {0.1}, {-0.2})),
            record_of(RecordType::telescope_end, Metadata{{"telescope_id", std::int64_t{1}}}),
        });
    std::ostringstream warnings;
    SimtelOptions options;
    options.camera = camera;
    options.camera.emplace(1, camera.at(2));
    options.allow_pending = {"camera_window"};
    options.warnings = &warnings;
    options.bypass_optics = 1;
    run_adapter_with(records, options);
    CHECK(warnings.str().find("telescope 2: a camera window was traced") != std::string::npos);
    CHECK(warnings.str().find("telescope 1: a camera window was traced") == std::string::npos);
    CHECK(warnings.str().find("camera_filter = none for this telescope only") != std::string::npos);
  }
  // The warning does not depend on the frame: sim_telarray applies camera_filter in both.
  {
    std::ostringstream warnings;
    SimtelOptions options;
    options.warnings = &warnings;
    run_adapter_with(efficiency_status_run(Frame::ground,
                                           {efficiency_status_of("camera_window", "applied")}, {}),
                     options);
    CHECK(warnings.str().find("telescope 2: a camera window was traced") != std::string::npos);
  }
  CHECK(throws_error([&] {
    run_adapter(
        efficiency_status_run(Frame::camera,
                              {efficiency_status_of("camera_window", "pending"), atmosphere}, {}),
        camera);
  }));

  // sim_telarray applies the camera efficiencies in camera frame: pending is accepted.
  CHECK(!throws_error([&] {
    run_adapter(efficiency_status_run(Frame::camera,
                                      {efficiency_status_of("qe", "pending"), atmosphere}, {}),
                camera);
  }));
  // An envelope on a factor sim_telarray applies in full would make the result too dim.
  CHECK(throws_error([&] {
    run_adapter(efficiency_status_run(Frame::camera,
                                      {efficiency_status_of("qe", "envelope"), atmosphere}, {}),
                camera);
  }));
  // Ground frame: atmosphere is accepted in any state (sim_telarray's table must then be zero).
  CHECK(!throws_error([&] {
    run_adapter(
        efficiency_status_run(Frame::ground, {efficiency_status_of("atmosphere", "applied")}, {}),
        {});
  }));
  CHECK(!throws_error([&] {
    run_adapter(
        efficiency_status_run(Frame::ground, {efficiency_status_of("atmosphere", "pending")}, {}),
        {});
  }));
  // Mirror reflectivity is applied by sim_telarray in ground frame only.
  CHECK(!throws_error([&] {
    run_adapter(efficiency_status_run(Frame::ground,
                                      {efficiency_status_of("mirror_reflectivity", "pending")}, {}),
                {});
  }));
  CHECK(throws_error([&] {
    run_adapter(efficiency_status_run(
                    Frame::camera,
                    {efficiency_status_of("mirror_reflectivity", "pending"), atmosphere}, {}),
                camera);
  }));

  // Applied upstream and not applied by sim_telarray in the frame: accepted.
  CHECK(!throws_error([&] {
    run_adapter(
        efficiency_status_run(Frame::camera, {efficiency_status_of("atmosphere", "applied")}, {}),
        camera);
  }));
  // obdeect propagation assigns wavelengths and may add scattered photons; both are upstream-only
  // factors.
  for (const char *factor : {"wavelength", "scattering"}) {
    CHECK(!throws_error([&] {
      run_adapter(
          efficiency_status_run(Frame::ground, {efficiency_status_of(factor, "applied")}, {}), {});
    }));
    CHECK(throws_error([&] {
      run_adapter(
          efficiency_status_run(Frame::ground, {efficiency_status_of(factor, "pending")}, {}), {});
    }));
  }
  // Status records describe ordered stage updates: pending -> envelope -> applied is valid;
  // moving backwards is not.
  CHECK(!throws_error([&] {
    run_adapter(efficiency_status_run(Frame::camera,
                                      {efficiency_status_of("wavelength", "pending"),
                                       efficiency_status_of("wavelength", "applied"), atmosphere},
                                      {}),
                camera);
  }));
  CHECK(throws_error([&] {
    run_adapter(efficiency_status_run(Frame::camera,
                                      {efficiency_status_of("wavelength", "applied"),
                                       efficiency_status_of("wavelength", "pending"), atmosphere},
                                      {}),
                camera);
  }));
  CHECK(!throws_error([&] {
    run_adapter(efficiency_status_run(Frame::camera, {atmosphere},
                                      {efficiency_status_of("qe", "pending"),
                                       efficiency_status_of("qe", "envelope")}),
                camera, {}, {"qe"});
  }));
  CHECK(throws_error([&] {
    run_adapter(efficiency_status_run(Frame::camera, {atmosphere},
                                      {efficiency_status_of("qe", "envelope"),
                                       efficiency_status_of("qe", "pending")}),
                camera, {}, {"qe"});
  }));
  // Applied upstream and applied again by sim_telarray: rejected.
  CHECK(throws_error([&] {
    run_adapter(efficiency_status_run(Frame::camera,
                                      {efficiency_status_of("qe", "applied"), atmosphere}, {}),
                camera);
  }));
  // Atmosphere pending is not applied by sim_telarray: rejected.
  CHECK(throws_error([&] {
    run_adapter(
        efficiency_status_run(Frame::camera, {efficiency_status_of("atmosphere", "pending")}, {}),
        camera);
  }));

  // Unknown factor names are rejected, also when applied; --allow-pending accepts them.
  CHECK(throws_error([&] {
    run_adapter(efficiency_status_run(Frame::camera,
                                      {efficiency_status_of("made_up", "applied"), atmosphere}, {}),
                camera);
  }));
  CHECK(!throws_error([&] {
    run_adapter(efficiency_status_run(Frame::camera,
                                      {efficiency_status_of("made_up", "applied"), atmosphere}, {}),
                camera, {"made_up"});
  }));
  CHECK(throws_error(
      [&] { run_adapter(efficiency_status_run(Frame::camera, {}, {}), camera, {}, {"qe"}); }));

  // Scaled factors (sim_telarray table holds f/f_env): only the envelope state of a factor
  // that sim_telarray applies in the frame is accepted.
  CHECK(throws_error([&] {
    run_adapter(efficiency_status_run(Frame::camera,
                                      {efficiency_status_of("qe", "envelope"), atmosphere}, {}),
                camera);
  }));
  CHECK(!throws_error([&] {
    run_adapter(efficiency_status_run(Frame::camera,
                                      {efficiency_status_of("qe", "envelope"), atmosphere}, {}),
                camera, {}, {"qe"});
  }));
  CHECK(throws_error([&] {
    run_adapter(efficiency_status_run(Frame::camera,
                                      {efficiency_status_of("qe", "pending"), atmosphere}, {}),
                camera, {}, {"qe"});
  }));
  CHECK(throws_error([&] {
    run_adapter(efficiency_status_run(
                    Frame::camera,
                    {efficiency_status_of("mirror_reflectivity", "envelope"), atmosphere}, {}),
                camera, {}, {"mirror_reflectivity"});
  }));
  // Ground frame: the atmosphere cannot be a scaled factor, in any state, although the
  // unscaled atmosphere is accepted in any state.
  for (const char *state : {"applied", "pending", "envelope"}) {
    CHECK(throws_error([&] {
      run_adapter(
          efficiency_status_run(Frame::ground, {efficiency_status_of("atmosphere", state)}, {}), {},
          {}, {"atmosphere"});
    }));
  }

  // Malformed efficiency status records: no factors list, no state, unknown state.
  CHECK(throws_error([&] {
    run_adapter(
        efficiency_status_run(Frame::camera, {Metadata{{"qe.state", std::string("pending")}}}, {}),
        camera);
  }));
  CHECK(throws_error([&] {
    run_adapter(
        efficiency_status_run(Frame::camera, {Metadata{{"factors", std::string("qe")}}}, {}),
        camera);
  }));
  CHECK(throws_error([&] {
    run_adapter(efficiency_status_run(Frame::camera, {efficiency_status_of("qe", "maybe")}, {}),
                camera);
  }));

  // A telescope efficiency status overrides the run efficiency status for its factor.
  CHECK(!throws_error([&] {
    run_adapter(efficiency_status_run(Frame::camera,
                                      {efficiency_status_of(constant, "pending"), atmosphere},
                                      {efficiency_status_of(constant, "applied")}),
                camera);
  }));

  // A telescope efficiency status after the photons of its telescope is rejected.
  std::vector<Record> late = efficiency_status_run(Frame::camera, {atmosphere}, {});
  late.insert(late.end() - 3,
              record_of(RecordType::efficiency_status, efficiency_status_of("qe", "pending")));
  CHECK(throws_error([&] { run_adapter(late, camera); }));
}

// The atmosphere must be applied upstream for camera- and telescope-frame photons, because
// sim_telarray does not apply it there. A status without the factor does not say so: rejected.
// Ground-frame photons, streams without any efficiency status and an allowed atmosphere
// (sim_telarray applies it) are accepted.
// --unity-factor camera_transmission: the ray tracing applied the factor and sim_telarray is set to
// camera_transmission = 1, so the factor must be applied in every telescope, in both frames.
// Without the option an applied camera_transmission is an error (sim_telarray would apply it
// again).
void test_unity_factor_rules() {
  const CameraMap camera{{2, CameraTelescope{.mirror_class = 1, .rotation_deg = 0.0}}};
  const std::set<std::string> unity{"camera_transmission"};
  const Metadata atmosphere = efficiency_status_of("atmosphere", "applied");
  const Metadata applied = efficiency_status_of("camera_transmission", "applied");

  CHECK(!throws_error([&] {
    run_adapter(efficiency_status_run(Frame::camera, {applied, atmosphere}, {}), camera, {}, {},
                unity);
  }));
  CHECK(!throws_error([&] {
    run_adapter(efficiency_status_run(Frame::ground, {applied}, {}), {}, {}, {}, unity);
  }));
  // A telescope status applied for the telescope in the run status pending: the telescope's state
  // is the one checked.
  CHECK(!throws_error([&] {
    run_adapter(efficiency_status_run(Frame::camera, {atmosphere}, {applied}), camera, {}, {},
                unity);
  }));
  // Without the option: sim_telarray would apply the factor again.
  CHECK(throws_error([&] {
    run_adapter(efficiency_status_run(Frame::camera, {applied, atmosphere}, {}), camera);
  }));
  // An allowed factor cannot be applied twice either: --allow-pending does not accept an applied
  // camera_transmission that sim_telarray applies in the frame.
  const std::set<std::string> allowed{"camera_transmission"};
  CHECK(throws_error([&] {
    run_adapter(efficiency_status_run(Frame::camera, {applied, atmosphere}, {}), camera, allowed);
  }));
  // The ground-frame factor needs no unity: the trace applied it, and the ground-frame run is
  // not checked for a missing factor.
  CHECK(!throws_error([&] {
    run_adapter(efficiency_status_run(Frame::ground, {atmosphere}, {}), {}, {}, {}, unity);
  }));
  // Pending (sim_telarray would apply the factor, but it is set to 1) and absent (nothing says it
  // was applied) are errors with the option.
  CHECK(throws_error([&] {
    run_adapter(efficiency_status_run(
                    Frame::camera,
                    {efficiency_status_of("camera_transmission", "pending"), atmosphere}, {}),
                camera, {}, {}, unity);
  }));
  CHECK(throws_error([&] {
    run_adapter(efficiency_status_run(Frame::camera, {atmosphere}, {}), camera, {}, {}, unity);
  }));
  CHECK(throws_error([&] {
    run_adapter(efficiency_status_run(Frame::camera, {applied, atmosphere}, {}), camera, {}, {},
                {"qe"});
  }));
}

void test_efficiency_status_atmosphere_missing() {
  const CameraMap camera{{2, CameraTelescope{.mirror_class = 1, .rotation_deg = 0.0}}};
  const CameraMap telescope_frame{{2, CameraTelescope{.mirror_class = 2, .rotation_deg = 0.0}}};
  const std::set<std::string> allow_atmosphere{"atmosphere"};
  // One event with telescope 2 (class 2) in telescope frame, with the given efficiency status.
  auto telescope_run = [](const std::vector<Metadata> &run_status) {
    std::vector<Record> records = efficiency_status_run(Frame::camera, run_status, {});
    for (Record &record : records) {
      if (record.type == RecordType::photons) {
        record = photons_of(telescope_chunk(2, {0.5}, {0.2}, {0.1}, {0.6}, {0.0}, {-0.8}, {0.0}));
      }
    }
    return records;
  };

  // Camera frame, status lacks the atmosphere: the error names the factor.
  const auto missing = efficiency_status_run(
      Frame::camera, {efficiency_status_of("mirror_reflectivity", "applied")}, {});
  bool named = false;
  try {
    run_adapter(missing, camera);
  } catch (const std::runtime_error &error) {
    named = std::string(error.what()).find("'atmosphere' is missing") != std::string::npos;
  }
  CHECK(named);
  // Pending quantum efficiency alone is not enough either.
  CHECK(throws_error([&] {
    run_adapter(efficiency_status_run(Frame::camera, {efficiency_status_of("qe", "pending")}, {}),
                camera);
  }));
  // Telescope frame (class 2 telescope, Bypass_Optics=1): the same rule.
  CHECK(throws_error([&] {
    run_adapter(telescope_run({efficiency_status_of("qe", "pending")}), telescope_frame);
  }));
  CHECK(!throws_error([&] {
    run_adapter(telescope_run({efficiency_status_of("qe", "pending"),
                               efficiency_status_of("atmosphere", "applied")}),
                telescope_frame);
  }));
  // Override: sim_telarray is meant to apply the atmosphere in this frame.
  CHECK(!throws_error([&] { run_adapter(missing, camera, allow_atmosphere); }));
  // A telescope status that makes the atmosphere pending overrides an applied run status: rejected.
  CHECK(throws_error([&] {
    run_adapter(efficiency_status_run(Frame::camera,
                                      {efficiency_status_of("atmosphere", "applied")},
                                      {efficiency_status_of("atmosphere", "pending")}),
                camera);
  }));
  // Ground frame: the atmosphere is not required.
  CHECK(!throws_error([&] {
    run_adapter(efficiency_status_run(Frame::ground, {efficiency_status_of("qe", "pending")}, {}),
                {});
  }));
  // No efficiency status at all: converted as before.
  CHECK(!throws_error([&] { run_adapter(efficiency_status_run(Frame::camera, {}, {}), camera); }));
}

// CORSIKA-style file -> corsika_to_records -> Writer -> Reader -> SimtelWriter gives the
// input back byte for byte, for positions that round-trip cm -> m -> cm.
void test_round_trip_byte_identical() {
  const std::string input = corsika_file(2);
  std::istringstream in(input);
  std::ostringstream stream_bytes;
  {
    Writer writer{stream_bytes, "test_simtel"};
    corsika_to_records(in, [&writer](const Record &record) { write_record(writer, record); });
    writer.finish();
  }
  std::istringstream stream_in(stream_bytes.str());
  Reader reader{stream_in};
  std::ostringstream output;
  SimtelWriter sim{output};
  Record record;
  while (reader.next(record)) {
    sim.write(record);
  }
  sim.finish();
  CHECK(reader.ended());
  CHECK(output.str() == input);
  CHECK(!input.empty());

  // Fraction of random float positions that survive cm -> m -> cm (not a pass criterion).
  std::mt19937 rng{20261107};
  std::uniform_real_distribution<float> uniform{-1.0e5F, 1.0e5F};
  int survived = 0;
  const int trials = 100000;
  for (int i = 0; i < trials; ++i) {
    survived += round_trips(uniform(rng)) ? 1 : 0;
  }
  std::printf("round trip cm->m->cm: %.2f%% of %d random float positions in +-1e5 cm\n",
              100.0 * survived / trials, trials);
}

// Camera-frame photons without the wavelength column are refused (sim_telarray would sample a
// Cherenkov spectrum); the zero column is accepted.
void test_missing_wavelength_rejected() {
  const CameraMap camera{{1, CameraTelescope{.mirror_class = 1, .rotation_deg = 0.0}}};
  const auto records_with = [](const PhotonChunk &chunk) {
    return std::vector<Record>{
        record_of(RecordType::run, light_source_run()),
        record_of(RecordType::event, Metadata{{"event_number", std::int64_t{1}}}),
        record_of(RecordType::telescope,
                  Metadata{{"telescope_id", std::int64_t{1}}, {"array_index", std::int64_t{0}}}),
        photons_of(chunk),
        record_of(RecordType::telescope_end, Metadata{{"telescope_id", std::int64_t{1}}}),
        record_of(RecordType::event_end),
        record_of(RecordType::run_end)};
  };
  PhotonChunk missing = chunk_of(1, Frame::camera, {0.5}, {0.2}, {0.1}, {-0.2});
  missing[Column::wavelength].clear();
  CHECK(throws_error([&] { run_adapter(records_with(missing), camera); }));
  PhotonChunk zeros = chunk_of(1, Frame::camera, {0.5}, {0.2}, {0.1}, {-0.2});
  zeros[Column::wavelength][0] = 0.0F;
  CHECK(!throws_error([&] { run_adapter(records_with(zeros), camera); }));
}

// The efficiency status of a telescope is checked in every event: when its own records change
// between events, the second check runs and refuses the factor that sim_telarray applies twice.
void test_efficiency_checked_in_every_event() {
  const CameraMap camera{{1, CameraTelescope{.mirror_class = 1, .rotation_deg = 0.0}}};
  const auto status = [](const std::string &state) {
    return record_of(RecordType::efficiency_status,
                     Metadata{{"factors", std::string("qe")}, {"qe.state", state}});
  };
  const auto event = [&](std::int64_t number, const std::string &state) {
    return std::vector<Record>{
        record_of(RecordType::event, Metadata{{"event_number", number}}),
        record_of(RecordType::telescope,
                  Metadata{{"telescope_id", std::int64_t{1}}, {"array_index", std::int64_t{0}}}),
        status(state),
        photons_of(chunk_of(1, Frame::camera, {0.5}, {0.2}, {0.1}, {-0.2})),
        record_of(RecordType::telescope_end, Metadata{{"telescope_id", std::int64_t{1}}}),
        record_of(RecordType::event_end)};
  };
  const auto stream_with = [&](const std::string &second_state) {
    std::vector<Record> records{record_of(RecordType::run, light_source_run()),
                                record_of(RecordType::efficiency_status,
                                          Metadata{{"factors", std::string("atmosphere")},
                                                   {"atmosphere.state", std::string("applied")}})};
    for (const Record &r : event(1, "pending")) {
      records.push_back(r);
    }
    for (const Record &r : event(2, second_state)) {
      records.push_back(r);
    }
    records.push_back(record_of(RecordType::run_end));
    return records;
  };
  CHECK(!throws_error([&] { run_adapter(stream_with("pending"), camera); }));
  CHECK(throws_error([&] { run_adapter(stream_with("applied"), camera); }));
}

} // namespace

// Records of one camera-frame telescope (1 or 2) in a run whose TELPOS gives z 2000 and 2100 cm.
std::vector<Record> camera_records(std::uint32_t telescope) {
  return {
      record_of(RecordType::run, light_source_run()),
      blob_of(telpos_block({2000.0, 2100.0})),
      record_of(RecordType::event, Metadata{{"event_number", std::int64_t{1}}}),
      record_of(RecordType::telescope, Metadata{{"telescope_id", std::int64_t{telescope}},
                                                {"array_index", std::int64_t{0}}}),
      photons_of(chunk_of(telescope, Frame::camera, {0.5}, {0.2}, {0.1}, {-0.2})),
      record_of(RecordType::telescope_end, Metadata{{"telescope_id", std::int64_t{telescope}}}),
      record_of(RecordType::event_end),
      record_of(RecordType::run_end),
  };
}

// camera_records with the T-aligned input of a dual mirror: y and cy negated (the same photons).
std::vector<Record> t_aligned_camera_records(std::uint32_t telescope) {
  std::vector<Record> records = camera_records(telescope);
  PhotonChunk &chunk = records[4].chunk;
  chunk[Column::y] = {-0.2F};
  chunk[Column::cy] = {0.2F};
  return records;
}

// Heights in cm (as in TELPOS) of the first TELPOS block of an adapter output.
std::vector<double> telpos_z(const std::string &bytes) {
  for (const EventioBlock &block : read_blocks(bytes)) {
    if (block.type == iact::telpos) {
      return decode_telpos(block).z;
    }
  }
  return {};
}

// Bypass_Optics modes: a mode is required with camera- or telescope-frame photons and must match
// each telescope; mode 3 keeps the TELPOS heights of the camera map, modes 1 and 2 set them to 0.
void test_bypass_optics_modes() {
  const CameraMap single{{1, CameraTelescope{.mirror_class = 1, .rotation_deg = 0.0}}};
  const CameraMap dual{{1, CameraTelescope{.mirror_class = 2, .rotation_deg = 30.0}}};
  const std::vector<Record> camera = camera_records(1);
  const std::vector<Record> telescope = telescope_frame_records(
      1, telescope_chunk(1, {0.1}, {0.2}, {0.5}, {0.6}, {0.0}, {-0.8}, {3.0}));
  const std::vector<Record> ground = {
      record_of(RecordType::run, light_source_run()),
      record_of(RecordType::event, Metadata{{"event_number", std::int64_t{1}}}),
      record_of(RecordType::telescope,
                Metadata{{"telescope_id", std::int64_t{2}}, {"array_index", std::int64_t{0}}}),
      photons_of(chunk_of(2, Frame::ground, {0.5}, {0.2}, {0.1}, {-0.2})),
      record_of(RecordType::telescope_end, Metadata{{"telescope_id", std::int64_t{2}}}),
      record_of(RecordType::event_end),
      record_of(RecordType::run_end),
  };
  auto convert = [](const std::vector<Record> &records, const CameraMap &map,
                    std::optional<int> mode, std::ostream *warnings = nullptr) {
    SimtelOptions options;
    options.camera = map;
    options.bypass_optics = mode;
    options.warnings = warnings;
    return run_adapter_with(records, options);
  };

  // Heights: mode 3 keeps them (telescope 1: 2000 cm), modes 1 and 2 set the map's to 0.
  const std::vector<double> kept = telpos_z(convert(camera, single, 3));
  CHECK(kept.size() == 2);
  if (kept.size() == 2) {
    CHECK_NEAR(kept[0], 2000.0, 1e-3);
    CHECK_NEAR(kept[1], 2100.0, 1e-3);
  }
  const std::vector<double> zero_single = telpos_z(convert(camera, single, 1));
  CHECK(zero_single.size() == 2);
  if (zero_single.size() == 2) {
    CHECK_NEAR(zero_single[0], 0.0, 1e-9);
    CHECK_NEAR(zero_single[1], 2100.0, 1e-3); // ground frame keeps its height
  }
  const std::vector<double> zero_dual = telpos_z(convert(camera, dual, 2));
  CHECK(zero_dual.size() == 2);
  if (zero_dual.size() == 2) {
    CHECK_NEAR(zero_dual[0], 0.0, 1e-9);
  }

  // The mode must match the photons: class 2 camera frame needs 2 or 3, class 1 needs 1 or 3,
  // telescope frame needs 1.
  CHECK(throws_error([&] { convert(camera, single, std::nullopt); }));
  CHECK(throws_error([&] { convert(camera, dual, 1); }));
  CHECK(!throws_error([&] { convert(camera, dual, 3); }));
  CHECK(throws_error([&] { convert(camera, single, 2); }));
  CHECK(throws_error([&] { convert(telescope, dual, 2); }));
  CHECK(throws_error([&] { convert(telescope, dual, 3); }));
  CHECK(throws_error([&] { convert(telescope, dual, std::nullopt); }));
  CHECK(!throws_error([&] { convert(telescope, dual, 1); }));
  CHECK(!throws_error([&] { convert(camera, dual, 2); }));
  CHECK(!throws_error([&] { convert(camera, single, 3); }));

  // A mode given without camera- or telescope-frame photons is an error; ground frame needs none.
  CHECK(throws_error([&] { convert(ground, {}, 1); }));
  CHECK(!throws_error([&] { convert(ground, {}, std::nullopt); }));

  // Modes other than 1, 2 and 3 are rejected by the converter.
  CHECK(throws_error([&] { convert(camera, single, 0); }));
  CHECK(throws_error([&] { convert(camera, single, 4); }));

  // Mode 3 with a dual-mirror map gives the bunches of the single-mirror convention for the
  // previous (180 deg rotated) frame; the input is the T-aligned frame of the same photons.
  const auto mode3_bunches = first_bunches(convert(t_aligned_camera_records(1), dual, 3));
  const auto mode1_bunches = first_bunches(convert(camera, single, 1));
  CHECK(mode3_bunches.size() == mode1_bunches.size());
  if (!mode3_bunches.empty() && mode1_bunches.size() == mode3_bunches.size()) {
    CHECK_NEAR(mode3_bunches[0].x, mode1_bunches[0].x, 1e-6);
    CHECK_NEAR(mode3_bunches[0].y, mode1_bunches[0].y, 1e-6);
    CHECK_NEAR(mode3_bunches[0].cx, mode1_bunches[0].cx, 1e-6);
    CHECK_NEAR(mode3_bunches[0].cy, mode1_bunches[0].cy, 1e-6);
  }

  // Mode 3 reports the mode per telescope.
  std::ostringstream warnings;
  convert(camera, single, 3, &warnings);
  CHECK(
      warnings.str().find("camera frame, mirror class 1, Bypass_Optics=3, camera rotation 0 deg") !=
      std::string::npos);
}

void test_curved_camera_rebased_to_vertex_plane() {
  auto records = camera_records(1);
  records[3].metadata["camera_focal_surface_group_index"] = 1.0003;
  auto &chunk = records[4].chunk;
  // T-aligned dual-mirror photon: z, cy and cz have the opposite sign of the old (180 deg rotated)
  // values z = 0.016, cy = -0.48, cz = 0.8, and y = 0.2 becomes -0.2 (the step is unchanged).
  chunk[Column::y] = {-0.2F};
  chunk[Column::z] = {-0.016F};
  chunk[Column::cx] = {0.36F};
  chunk[Column::cy] = {0.48F};
  chunk[Column::cz] = {-0.8F};
  chunk[Column::t] = {3.0F};

  SimtelOptions options;
  options.camera = {{1, CameraTelescope{.mirror_class = 2, .rotation_deg = 0.0}}};
  for (const int mode : {2, 3}) {
    options.bypass_optics = mode;
    const auto bunches = first_bunches(run_adapter_with(records, options));
    CHECK(bunches.size() == 1);
    if (!bunches.empty()) {
      // The signed step is -0.02 m. Convert metres to cm; the bypass y is the old one.
      CHECK_NEAR(bunches[0].x, 49.28, 1e-5);
      CHECK_NEAR(bunches[0].y, -20.96, 1e-5);
      CHECK_NEAR(bunches[0].ctime, 3.0 - 0.02 * 1.0003 / speed_of_light_m_per_ns, 1e-6);
    }
  }
  chunk[Column::z].clear();
  CHECK(throws_error([&] { run_adapter_with(records, options); }));
}

// Golden baseline of the sim_telarray bunch conversion (values recorded from the current code,
// not derived by hand). Five camera-frame photons at off-axis positions, converted for a single
// mirror (mode 1: y and cy negated, the camera rotation is not used) and for a dual mirror (mode 2:
// rotated by 37.5 deg). The dual-mirror input is the T-aligned camera frame: y and cy are the
// negated values of the single-mirror input (the previous 180 deg rotated frame), and the expected
// dual output is unchanged, so the sim_telarray input is bitwise the same. Three telescope-frame
// photons (plane bunches at z = 0 of T, observation level 2200 m, no zem column, cz computed from
// cx and cy). Every value is compared exactly: the stored values are float32 and the expected
// literals are their shortest round-trip decimal form. A change in these numbers is a change of the
// sim_telarray input.
void test_golden_bunch_conversion() {
  const std::vector<double> x{1.7, -2.4, 0.05, -0.8, 4.2};
  const std::vector<double> y{-0.9, 3.1, 0.6, -1.9, 2.6};
  const std::vector<double> cx{0.11, -0.2, 0.02, 0.15, -0.09};
  const std::vector<double> cy{-0.07, 0.05, 0.31, 0.12, -0.27};

  PhotonChunk single = chunk_of(2, Frame::camera, x, y, cx, cy);
  camera_to_bypass_convention(single, CameraTelescope{.mirror_class = 1, .rotation_deg = 37.5}, 1);
  const float single_expected[5][4] = {
      {1.70000005F, 0.899999976F, 0.109999999F, 0.0700000003F},
      {-2.4000001F, -3.0999999F, -0.200000003F, -0.0500000007F},
      {0.0500000007F, -0.600000024F, 0.0199999996F, -0.310000002F},
      {-0.800000012F, 1.89999998F, 0.150000006F, -0.119999997F},
      {4.19999981F, -2.5999999F, -0.0900000036F, 0.270000011F},
  };
  CHECK(single.rows() == 5);
  for (std::size_t i = 0; i < 5; ++i) {
    CHECK(single[Column::x][i] == single_expected[i][0]);
    CHECK(single[Column::y][i] == single_expected[i][1]);
    CHECK(single[Column::cx][i] == single_expected[i][2]);
    CHECK(single[Column::cy][i] == single_expected[i][3]);
  }

  std::vector<double> dual_y = y;
  std::vector<double> dual_cy = cy;
  for (std::size_t i = 0; i < y.size(); ++i) {
    dual_y[i] = -y[i];
    dual_cy[i] = -cy[i];
  }
  PhotonChunk dual = chunk_of(2, Frame::camera, x, dual_y, cx, dual_cy);
  camera_to_bypass_convention(dual, CameraTelescope{.mirror_class = 2, .rotation_deg = 37.5}, 2);
  const float dual_expected[5][4] = {
      {1.89658594F, -0.320876479F, 0.129882172F, -0.011429023F},
      {-3.79120851F, -0.998367786F, -0.189108744F, 0.0820846185F},
      {-0.32558921F, -0.506450117F, -0.172848985F, -0.258114755F},
      {0.521964014F, 1.99438047F, 0.0459516346F, -0.186516613F},
      {1.74930418F, -4.61951637F, 0.0929637924F, 0.268993944F},
  };
  CHECK(dual.rows() == 5);
  for (std::size_t i = 0; i < 5; ++i) {
    CHECK(dual[Column::x][i] == dual_expected[i][0]);
    CHECK(dual[Column::y][i] == dual_expected[i][1]);
    CHECK(dual[Column::cx][i] == dual_expected[i][2]);
    CHECK(dual[Column::cy][i] == dual_expected[i][3]);
  }

  // Telescope frame: z is the height above the plane z = 0 of T; the crossing point, the time and
  // zem = observation level + z are the outputs.
  const std::vector<double> tx{0.6, -1.3, 2.1};
  const std::vector<double> ty{-0.4, 0.9, 1.7};
  const std::vector<double> tz{0.8, 1.6, 2.5};
  const std::vector<double> tcx{0.1, -0.15, 0.22};
  const std::vector<double> tcy{0.05, 0.2, -0.1};
  PhotonChunk plane;
  plane.telescope_id = 3;
  plane.frame = Frame::telescope;
  plane.resize(tx.size(),
               required_columns | column_bit(Column::z) | column_bit(Column::wavelength));
  for (std::size_t i = 0; i < tx.size(); ++i) {
    plane[Column::x][i] = static_cast<float>(tx[i]);
    plane[Column::y][i] = static_cast<float>(ty[i]);
    plane[Column::z][i] = static_cast<float>(tz[i]);
    plane[Column::cx][i] = static_cast<float>(tcx[i]);
    plane[Column::cy][i] = static_cast<float>(tcy[i]);
    plane[Column::t][i] = static_cast<float>(10.0 + static_cast<double>(i));
    plane[Column::w][i] = 1.0F;
    plane[Column::wavelength][i] = 400.0F;
  }
  telescope_to_bypass_convention(plane, 2200.0);
  const float plane_expected[3][6] = {
      // x, y, cx, cy, t, zem
      {0.680504739F, -0.359747648F, 0.100000001F, 0.0500000007F, 12.6853495F, 2200.80005F},
      {-1.54787087F, 1.23049462F, -0.150000006F, 0.200000003F, 16.5120564F, 2201.6001F},
      {2.66679931F, 1.44236386F, 0.219999999F, -0.100000001F, 20.5938168F, 2202.5F},
  };
  CHECK(plane.rows() == 3);
  for (std::size_t i = 0; i < 3; ++i) {
    CHECK(plane[Column::x][i] == plane_expected[i][0]);
    CHECK(plane[Column::y][i] == plane_expected[i][1]);
    CHECK(plane[Column::cx][i] == plane_expected[i][2]);
    CHECK(plane[Column::cy][i] == plane_expected[i][3]);
    CHECK(plane[Column::t][i] == plane_expected[i][4]);
    CHECK(plane[Column::zem][i] == plane_expected[i][5]);
  }
}

// The camera-frame direction follows the mirror class: dual mirror cz < 0, single mirror cz > 0.
// A wrong sign is an error for the conversion and for curved camera photons
// (camera_to_vertex_plane).
void test_camera_direction_by_mirror_class() {
  const CameraMap dual{{1, CameraTelescope{.mirror_class = 2, .rotation_deg = 0.0}}};
  const CameraMap single{{1, CameraTelescope{.mirror_class = 1, .rotation_deg = 0.0}}};
  PhotonChunk toward = chunk_of(1, Frame::camera, {0.5}, {-0.2}, {0.1}, {0.2});
  toward[Column::cz] = {0.9539F};
  CHECK(throws_error([&] {
    camera_to_bypass_convention(toward, CameraTelescope{.mirror_class = 2, .rotation_deg = 0.0}, 2);
  }));
  CHECK(rejected_with(telescope_frame_records(1, toward), dual, "mirror class 2 must have cz < 0"));
  PhotonChunk away = chunk_of(1, Frame::camera, {0.5}, {0.2}, {0.1}, {-0.2});
  away[Column::cz] = {-0.9539F};
  CHECK(rejected_with(telescope_frame_records(1, away), single, "mirror class 1 must have cz > 0"));
  PhotonChunk horizontal = chunk_of(1, Frame::camera, {0.5}, {0.2}, {0.1}, {-0.2});
  horizontal[Column::cz] = {0.0F};
  CHECK(rejected_with(telescope_frame_records(1, horizontal), dual, "cz < 0"));
  PhotonChunk not_finite = chunk_of(1, Frame::camera, {0.5}, {-0.2}, {0.1}, {0.2});
  not_finite[Column::cz] = {std::numeric_limits<float>::quiet_NaN()};
  CHECK(rejected_with(telescope_frame_records(1, not_finite), dual, "cz < 0"));

  // Curved camera (camera_focal_surface_group_index): the photons must move towards the focal
  // surface, cz < 0, for the vertex-plane step.
  auto curved = camera_records(1);
  curved[3].metadata["camera_focal_surface_group_index"] = 1.0003;
  curved[4].chunk[Column::z] = {0.016F};
  curved[4].chunk[Column::cz] = {0.8F};
  CHECK(rejected_with(curved, dual, "cz < 0"));
}

int main() {
  return run_checks([] {
    test_golden_bunch_conversion();
    test_missing_wavelength_rejected();
    test_efficiency_checked_in_every_event();
    test_camera_map_parsing();
    test_invalid_camera_map();
    test_camera_conversion();
    test_camera_frame_through_adapter();
    test_camera_direction_by_mirror_class();
    test_camera_zem_added();
    test_telescope_zem_kept();
    test_telescope_time_uses_signed_path();
    test_telpos_zeroed_for_camera_only();
    test_telpos_height_kept_with_option();
    test_synthesised_telpos_heights();
    test_telescope_frame_through_adapter();
    test_telescope_frame_report_and_telpos();
    test_bypass_optics_modes();
    test_curved_camera_rebased_to_vertex_plane();
    test_telescope_frame_rejected();
    test_non_downward_cz_rejected();
    test_synthesised_headers();
    test_synthesised_run_end_counts_events();
    test_missing_metadata_rejected();
    test_frames_rejected();
    test_efficiency_status_rules();
    test_unity_factor_rules();
    test_efficiency_status_atmosphere_missing();
    test_round_trip_byte_identical();
    test_atmprof_text();
    test_atmprof_synthesised();
    test_synthesised_warnings();
    test_atmprof_takes_evth_profile();
    test_atmprof_before_stream_telpos();
    test_run_without_events();
    test_atmprof_option_conflicts_with_stream();
    test_no_warnings_with_corsika_headers();
    test_sphere_to_plane();
    test_plane_run_unchanged();
  });
}
