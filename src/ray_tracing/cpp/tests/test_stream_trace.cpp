// trace-stream run record: the output run record names the telescope pointing used, in rad
// (telescope_pointing_zenith_rad, telescope_pointing_azimuth_rad). The command line (settings)
// overrides the run keys of the input, as for the ground frame; without a pointing no key is
// written. A stream without events is enough: the keys are written with the run record.
#include "check.hpp"

#include "obdeect/ray_tracing/stream_trace.hpp"
#include "obdeect/stream/stream.hpp"

#include <cmath>
#include <fstream>
#include <optional>
#include <sstream>
#include <string>
#include <utility>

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

void all_tests() {
  test_run_keys_are_written_as_used();
  test_command_line_overrides_run_keys();
  test_command_line_without_run_keys();
  test_no_pointing_writes_no_keys();
  test_dual_mirror_camera_frame_oracle();
  test_single_mirror_camera_frame_is_unchanged();
  test_golden_camera_frame();
}

} // namespace

int main() { return run_checks(all_tests); }
