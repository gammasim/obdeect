// trace-stream run record: the output run record names the telescope pointing used, in rad
// (telescope_pointing_zenith_rad, telescope_pointing_azimuth_rad). The command line (settings)
// overrides the run keys of the input, as for the ground frame; without a pointing no key is
// written. A stream without events is enough: the keys are written with the run record.
// Sources inside the telescope (run key source_inside_telescope = 1): telescope-frame photons are
// traced from their own position with the direct path, and the efficiency status marks the
// factors that are not on their light path as applied.
#include "check.hpp"

#include "obdeect/ray_tracing/stream_trace.hpp"
#include "obdeect/stream/stream.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

using namespace obdeect::ray_tracing;
namespace st = obdeect::stream;

namespace {

constexpr double kPiValue = 3.141592653589793;

// Traces a stream holding one run record `run` (no events) with the segmented fixture model and
// the pointing `pointing_deg` (zenith, azimuth in deg; none: the settings have no pointing).
// Returns the metadata of the output run record.
st::Metadata traced_run(const st::Metadata &run,
                        const std::optional<std::pair<double, double>> &pointing_deg) {
  std::ostringstream input;
  {
    st::Writer writer(input, "test");
    writer.write_metadata(st::RecordType::run, run);
    writer.write_metadata(st::RecordType::run_end, {});
    writer.finish();
  }
  std::ifstream file(std::string(OBDEECT_RAY_TRACING_TEST_MODELS) + "/segmented.json");
  CHECK(file.good());
  std::stringstream text;
  text << file.rdbuf();
  auto run_optics =
      make_run_optics({ModelSource{.telescope = std::nullopt, .text = text.str()}}, std::nullopt,
                      stream_trace_detail::TransmissionPart::full, "test");
  StreamTraceSettings settings;
  settings.seed = 7;
  settings.version = "test";
  settings.pointing = pointing_deg;
  std::istringstream in(input.str());
  std::ostringstream out;
  static_cast<void>(trace_stream(in, out, std::move(run_optics.shared),
                                 std::move(run_optics.per_telescope), settings));
  std::istringstream out_in(out.str());
  st::Reader reader(out_in);
  st::Record record;
  st::Metadata result;
  bool found = false;
  while (reader.next(record)) {
    if (record.type == st::RecordType::run) {
      result = record.metadata;
      found = true;
    }
  }
  CHECK(found);
  return result;
}

st::Metadata run_keys(double zenith_rad, double azimuth_rad) {
  return {{"run_number", std::int64_t{1}},
          {"telescope_pointing_zenith_rad", zenith_rad},
          {"telescope_pointing_azimuth_rad", azimuth_rad}};
}

void test_run_keys_are_written_as_used() {
  // No command-line pointing: the run keys are the pointing used and pass through unchanged.
  const auto out = traced_run(run_keys(0.3, 1.1), std::nullopt);
  CHECK(std::get<double>(out.at("telescope_pointing_zenith_rad")) == 0.3);
  CHECK(std::get<double>(out.at("telescope_pointing_azimuth_rad")) == 1.1);
  CHECK(std::get<std::int64_t>(out.at("run_number")) == 1);
}

void test_command_line_overrides_run_keys() {
  // Settings given in deg (20, 40) override the run keys (0.3, 1.1 rad): the output holds the
  // settings in rad, the value used.
  const auto out = traced_run(run_keys(0.3, 1.1), std::pair{20.0, 40.0});
  CHECK_NEAR(std::get<double>(out.at("telescope_pointing_zenith_rad")), 20.0 * kPiValue / 180.0,
             1e-15);
  CHECK_NEAR(std::get<double>(out.at("telescope_pointing_azimuth_rad")), 40.0 * kPiValue / 180.0,
             1e-15);
}

void test_command_line_without_run_keys() {
  const auto out = traced_run(st::Metadata{{"run_number", std::int64_t{2}}}, std::pair{5.0, 0.0});
  CHECK(out.count("telescope_pointing_zenith_rad") == 1);
  CHECK_NEAR(std::get<double>(out.at("telescope_pointing_zenith_rad")), 5.0 * kPiValue / 180.0,
             1e-15);
  CHECK(std::get<double>(out.at("telescope_pointing_azimuth_rad")) == 0.0);
}

void test_no_pointing_writes_no_keys() {
  const auto out = traced_run(st::Metadata{{"run_number", std::int64_t{3}}}, std::nullopt);
  CHECK(out.count("telescope_pointing_zenith_rad") == 0);
  CHECK(out.count("telescope_pointing_azimuth_rad") == 0);
}

// Camera frame, hand-computed. A telescope-frame photon at (0.3, -0.2, 1.5) m moving with
// (0.1, 0.2, -0.97) (away from the sky, towards the optics) and the focal vertex at z = 0.5 m.
// Camera frame is T translated along z: the vertex shift acts on z only and the direction is kept.
// A dual-mirror photon keeps its natural direction (cz < 0): position (0.3, -0.2, 1.0) m (z
// relative to the vertex), direction (0.1, 0.2, -0.97).
void test_dual_mirror_camera_frame_oracle() {
  const std::array<double, 3> position{0.3, -0.2, 1.5};
  const std::array<double, 3> direction{0.1, 0.2, -0.97};
  const auto dual = stream_trace_detail::to_camera_frame(position, direction, 0.5);
  CHECK_NEAR(dual.position[0], 0.3, 1e-15);
  CHECK_NEAR(dual.position[1], -0.2, 1e-15);
  CHECK_NEAR(dual.position[2], 1.0, 1e-15);
  CHECK_NEAR(dual.direction[0], 0.1, 1e-15);
  CHECK_NEAR(dual.direction[1], 0.2, 1e-15);
  CHECK_NEAR(dual.direction[2], -0.97, 1e-15);
  CHECK(dual.direction[2] < 0.0);
}

void test_single_mirror_camera_frame_is_unchanged() {
  const std::array<double, 3> position{0.3, -0.2, 1.5};
  const std::array<double, 3> direction{0.1, 0.2, 0.97};
  const auto single = stream_trace_detail::to_camera_frame(position, direction, 0.0);
  for (std::size_t i = 0; i < 3; ++i) {
    CHECK_NEAR(single.position[i], position[i], 0.0);
    CHECK_NEAR(single.direction[i], direction[i], 0.0);
  }
}

// Golden baseline of to_camera_frame (values recorded from the current code, not derived by hand).
// Three telescope-frame photons at off-axis positions with a focal vertex at z = 0.5 m, converted
// for a single mirror and a dual mirror. Both are translations along z by the vertex; the
// directions are unchanged. Compared exactly: the arithmetic is one subtraction.
// The dual values are the previous (180 deg rotated) golden values with y, z, cy and cz negated.
void test_golden_camera_frame() {
  const std::array<std::array<double, 3>, 3> position{
      {{0.37, -0.52, 1.85}, {-1.21, 0.64, 2.40}, {2.05, 1.13, 0.95}}};
  const std::array<std::array<double, 3>, 3> direction{{{0.08, 0.31, -0.9486832980505138},
                                                        {-0.2, -0.11, -0.9746794344808963},
                                                        {0.14, -0.05, -0.9887}}};
  // Single mirror: position z = z - 0.5; direction unchanged.
  const std::array<std::array<double, 6>, 3> single_expected{{
      {0.37, -0.52000000000000002, 1.3500000000000001, 0.080000000000000002, 0.31,
       -0.94868329805051377},
      {-1.21, 0.64000000000000001, 1.8999999999999999, -0.20000000000000001, -0.11,
       -0.97467943448089633},
      {2.0499999999999998, 1.1299999999999999, 0.44999999999999996, 0.14000000000000001,
       -0.050000000000000003, -0.98870000000000002},
  }};
  // Dual mirror: the translation only, so the position equals the single-mirror one and the
  // direction is the input (cz < 0).
  const std::array<std::array<double, 6>, 3> dual_expected{{
      {0.37, -0.52000000000000002, 1.3500000000000001, 0.080000000000000002, 0.31,
       -0.94868329805051377},
      {-1.21, 0.64000000000000001, 1.8999999999999999, -0.20000000000000001, -0.11,
       -0.97467943448089633},
      {2.0499999999999998, 1.1299999999999999, 0.44999999999999996, 0.14000000000000001,
       -0.050000000000000003, -0.98870000000000002},
  }};
  for (std::size_t i = 0; i < 3; ++i) {
    const auto single = stream_trace_detail::to_camera_frame(position[i], direction[i], 0.5);
    const auto dual = stream_trace_detail::to_camera_frame(position[i], direction[i], 0.5);
    for (std::size_t c = 0; c < 3; ++c) {
      CHECK(single.position[c] == single_expected[i][c]);
      CHECK(single.direction[c] == single_expected[i][3 + c]);
      CHECK(dual.position[c] == dual_expected[i][c]);
      CHECK(dual.direction[c] == dual_expected[i][3 + c]);
    }
  }
}

// ---- Sources inside the telescope ----

std::string segmented_model_text() {
  std::ifstream file(std::string(OBDEECT_RAY_TRACING_TEST_MODELS) + "/segmented.json");
  CHECK(file.good());
  std::stringstream text;
  text << file.rdbuf();
  return text.str();
}

// Photons of a flasher between the dish and the camera of the segmented fixture (focal plane at
// z = 8.5 m): n rows at z = 4 m within 0.3 m of the axis, moving up with (0.01, -0.02, cz).
struct InsidePhotons {
  std::vector<float> x, y, z, cx, cy, cz;
};

InsidePhotons inside_photons(std::size_t n) {
  InsidePhotons p;
  const float cz = static_cast<float>(std::sqrt(1.0 - 0.01 * 0.01 - 0.02 * 0.02));
  for (std::size_t i = 0; i < n; ++i) {
    const double phi = 2.399963229728653 * static_cast<double>(i); // golden angle
    const double r = 0.3 * std::sqrt((static_cast<double>(i) + 0.5) / static_cast<double>(n));
    p.x.push_back(static_cast<float>(r * std::cos(phi)));
    p.y.push_back(static_cast<float>(r * std::sin(phi)));
    p.z.push_back(4.0F);
    p.cx.push_back(0.01F);
    p.cy.push_back(-0.02F);
    p.cz.push_back(cz);
  }
  return p;
}

// One event, one telescope block (id 1) of `frame` photons, in chunks of `chunk_rows` rows.
std::string inside_stream(const st::Metadata &run, st::Frame frame, const InsidePhotons &p,
                          std::size_t chunk_rows, const st::Metadata &run_status = {}) {
  std::ostringstream out;
  st::Writer writer(out, "test");
  writer.write_metadata(st::RecordType::run, run);
  if (!run_status.empty())
    writer.write_metadata(st::RecordType::efficiency_status, run_status);
  writer.write_metadata(st::RecordType::event, {{"event_number", std::int64_t{1}}});
  writer.write_metadata(st::RecordType::telescope, {{"telescope_id", std::int64_t{1}},
                                                    {"frame", static_cast<std::int64_t>(frame)}});
  using st::Column;
  std::uint32_t mask = 0;
  for (const Column c : {Column::x, Column::y, Column::z, Column::cx, Column::cy, Column::cz,
                         Column::t, Column::w, Column::wavelength})
    mask |= st::column_bit(c);
  const std::size_t n = p.x.size();
  for (std::size_t start = 0; start < n; start += chunk_rows) {
    const std::size_t rows = std::min(chunk_rows, n - start);
    st::PhotonChunk chunk;
    chunk.resize(rows, mask);
    chunk.telescope_id = 1;
    chunk.frame = frame;
    chunk.first_index = start;
    for (std::size_t k = 0; k < rows; ++k) {
      chunk[Column::x][k] = p.x[start + k];
      chunk[Column::y][k] = p.y[start + k];
      chunk[Column::z][k] = p.z[start + k];
      chunk[Column::cx][k] = p.cx[start + k];
      chunk[Column::cy][k] = p.cy[start + k];
      chunk[Column::cz][k] = p.cz[start + k];
      chunk[Column::t][k] = 0.0F;
      chunk[Column::w][k] = 1.0F;
      chunk[Column::wavelength][k] = 400.0F;
    }
    writer.write_chunk(chunk);
  }
  writer.write_metadata(st::RecordType::telescope_end,
                        {{"telescope_id", std::int64_t{1}}, {"photons", static_cast<double>(n)}});
  writer.write_metadata(st::RecordType::event_end, {});
  writer.write_metadata(st::RecordType::run_end, {});
  writer.finish();
  return out.str();
}

st::Metadata inside_run(st::Value key = std::int64_t{1}) {
  return {{"run_number", std::int64_t{1}},
          {"wavelength_min_nm", 400.0},
          {"wavelength_max_nm", 400.0},
          {"source_inside_telescope", std::move(key)}};
}

struct Traced {
  std::string bytes;
  StreamTraceCounts counts;
};

Traced trace_inside(const std::string &input, unsigned threads) {
  auto run_optics =
      make_run_optics({ModelSource{.telescope = std::nullopt, .text = segmented_model_text()}},
                      std::nullopt, stream_trace_detail::TransmissionPart::full, "test");
  StreamTraceSettings settings;
  settings.seed = 11;
  settings.threads = threads;
  settings.version = "test";
  std::istringstream in(input);
  std::ostringstream out;
  const auto counts = trace_stream(in, out, std::move(run_optics.shared),
                                   std::move(run_optics.per_telescope), settings);
  return {out.str(), counts};
}

// The message of the ModelError of a trace (empty: no error).
std::string inside_error(const std::string &input) {
  try {
    static_cast<void>(trace_inside(input, 1));
  } catch (const ModelError &error) {
    return error.what();
  }
  return {};
}

// The photon columns of a traced stream, concatenated over its chunks (in column order).
std::vector<std::vector<float>> camera_columns(const std::string &bytes) {
  std::istringstream in(bytes);
  st::Reader reader(in);
  st::Record record;
  std::vector<std::vector<float>> columns;
  while (reader.next(record)) {
    if (record.type != st::RecordType::photons)
      continue;
    std::size_t index = 0;
    for (const st::Column c : {st::Column::x, st::Column::y, st::Column::cx, st::Column::cy,
                               st::Column::cz, st::Column::t, st::Column::w}) {
      if (columns.size() <= index)
        columns.emplace_back();
      const auto &values = record.chunk[c];
      columns[index].insert(columns[index].end(), values.begin(), values.end());
      ++index;
    }
  }
  return columns;
}

bool has(const std::string &text, std::string_view part) {
  return text.find(part) != std::string::npos;
}

// The photons start at z = 4 m and move straight to the focal plane z = 8.5 m: no mirror, no
// transmission, no obscurer on that leg, so every photon is detected with weight 1 at its start
// plus (8.5 - 4) (cx, cy) / cz. The same photons without the key are moved to the input plane
// below the optics and blocked by the back of the primary. The output does not depend on the
// chunking or the thread count.
void test_inside_source_takes_the_direct_path() {
  const auto photons = inside_photons(200);
  const auto input = inside_stream(inside_run(), st::Frame::telescope, photons, 200);
  const auto traced = trace_inside(input, 1);
  CHECK(traced.counts.photons_in == 200);
  CHECK(traced.counts.photons_out == 200);
  CHECK(trace_inside(input, 4).bytes == traced.bytes);
  CHECK(
      camera_columns(
          trace_inside(inside_stream(inside_run(), st::Frame::telescope, photons, 37), 3).bytes) ==
      camera_columns(traced.bytes));

  std::istringstream out_in(traced.bytes);
  st::Reader reader(out_in);
  st::Record record;
  std::vector<st::Metadata> statuses;
  std::size_t row = 0;
  bool run_key = false;
  while (reader.next(record)) {
    if (record.type == st::RecordType::run)
      run_key = std::get<std::int64_t>(record.metadata.at("source_inside_telescope")) == 1;
    if (record.type == st::RecordType::efficiency_status)
      statuses.push_back(record.metadata);
    if (record.type != st::RecordType::photons)
      continue;
    CHECK(record.chunk.frame == st::Frame::camera);
    for (std::size_t k = 0; k < record.chunk.rows(); ++k, ++row) {
      const double s = 4.5 / static_cast<double>(photons.cz[row]);
      CHECK_NEAR(record.chunk[st::Column::x][k], photons.x[row] + s * 0.01F, 2e-6);
      CHECK_NEAR(record.chunk[st::Column::y][k], photons.y[row] - s * 0.02F, 2e-6);
      CHECK(record.chunk[st::Column::w][k] == 1.0F);
    }
  }
  CHECK(row == 200);
  CHECK(run_key);
  CHECK(statuses.size() == 1);
  const auto &status = statuses.front();
  CHECK(std::get<std::string>(status.at("factors")) ==
        "mirror_reflectivity,telescope_transmission,telescope_transmission_constant");
  for (const char *name :
       {"mirror_reflectivity", "telescope_transmission", "telescope_transmission_constant"}) {
    CHECK(std::get<std::string>(status.at(std::string(name) + ".state")) == "applied");
    CHECK(std::get<std::string>(status.at(std::string(name) + ".source")) ==
          "not on the light path (source inside the telescope)");
  }
  CHECK(status.count("telescope_transmission.part") == 0);

  st::Metadata outside = inside_run();
  outside.erase("source_inside_telescope");
  CHECK(trace_inside(inside_stream(outside, st::Frame::telescope, photons, 200), 1)
            .counts.photons_out == 0);
  // The key 0 is a source outside the telescope.
  CHECK(trace_inside(inside_stream(inside_run(std::int64_t{0}), st::Frame::telescope, photons, 200),
                     1)
            .counts.photons_out == 0);
}

// Inconsistent input is rejected with a message that names the key and the remedy.
void test_inside_source_rejects_inconsistent_input() {
  const auto photons = inside_photons(4);
  auto flat = photons;
  std::fill(flat.z.begin(), flat.z.end(), 0.0F);
  std::fill(flat.cz.begin(), flat.cz.end(), -flat.cz.front());
  const auto ground = inside_error(inside_stream(inside_run(), st::Frame::ground, flat, 4));
  CHECK(has(ground, "source_inside_telescope = 1") && has(ground, "telescope-frame"));
  const auto camera = inside_error(inside_stream(inside_run(), st::Frame::camera, photons, 4));
  CHECK(has(camera, "camera frame (3): they are already at the camera"));
  const auto value =
      inside_error(inside_stream(inside_run(std::int64_t{2}), st::Frame::telescope, photons, 4));
  CHECK(has(value, "source_inside_telescope must be the integer 1 (or 0), got 2"));
  CHECK(has(inside_error(inside_stream(inside_run(1.0), st::Frame::telescope, photons, 4)),
            "must be the integer 1"));
  const st::Metadata applied{{"factors", std::string("mirror_reflectivity")},
                             {"mirror_reflectivity.state", std::string("applied")}};
  CHECK(has(inside_error(inside_stream(inside_run(), st::Frame::telescope, photons, 4, applied)),
            "mirror_reflectivity is already applied; it is not on the light path"));
  const st::Metadata envelope{
      {"factors", std::string("telescope_transmission")},
      {"telescope_transmission.state", std::string("envelope")},
      {"telescope_transmission.wavelength_nm", std::vector<double>{300, 600}},
      {"telescope_transmission.value", std::vector<double>{0.9, 0.9}}};
  CHECK(has(inside_error(inside_stream(inside_run(), st::Frame::telescope, photons, 4, envelope)),
            "telescope_transmission is envelope; it is not on the light path"));
  // A pending factor that the run status names is marked applied by the own status record.
  const st::Metadata pending{{"factors", std::string("mirror_reflectivity")},
                             {"mirror_reflectivity.state", std::string("pending")}};
  CHECK(
      inside_error(inside_stream(inside_run(), st::Frame::telescope, photons, 4, pending)).empty());
}

void all_tests() {
  test_run_keys_are_written_as_used();
  test_command_line_overrides_run_keys();
  test_command_line_without_run_keys();
  test_no_pointing_writes_no_keys();
  test_dual_mirror_camera_frame_oracle();
  test_single_mirror_camera_frame_is_unchanged();
  test_golden_camera_frame();
  test_inside_source_takes_the_direct_path();
  test_inside_source_rejects_inconsistent_input();
}

} // namespace

int main() { return run_checks(all_tests); }
