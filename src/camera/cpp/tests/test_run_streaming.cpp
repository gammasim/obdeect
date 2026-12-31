#include "camera_fixtures.hpp"
#include "check.hpp"

#include "obdeect/camera/eventio_input.hpp"
#include "obdeect/camera/run_streaming.hpp"

#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// The streaming output (run_streaming.hpp) writes the files of the buffered path: EventIO
// (write_eventio) and npz (write_npz), also for showers without telescope events (an MC shower and
// an MC event for each reuse), for CORSIKA cards that follow the first event, with pedestal events;
// the temporary files are removed, also on an error.

using namespace obdeect::camera;
using namespace obdeect::camera::run;
namespace fs = std::filesystem;
using obdeect::stream::Column;

namespace {

std::string read_file(const fs::path &path) {
  std::ifstream in(path, std::ios::binary);
  return std::string((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
}

// A scratch directory of the test, removed at the end.
struct Scratch {
  fs::path path = fs::temp_directory_path() /
                  ("obdeect-test-streaming-" + std::to_string(std::random_device{}()));
  Scratch() {
    fs::remove_all(path);
    fs::create_directories(path);
  }
  ~Scratch() {
    std::error_code error;
    fs::remove_all(path, error);
  }
};

// n unit-weight photons on pixel 0 of hex7, normal incidence, 400 nm.
struct Light {
  std::vector<float> x, y, cx, cy, cz, t, w, wavelength;
  PhotonColumns cols;
  explicit Light(std::size_t n)
      : x(n, 0.0F), y(n, 0.0F), cx(n, 0.0F), cy(n, 0.0F), cz(n, 1.0F), t(n, 10.0F), w(n, 1.0F),
        wavelength(n, 400.0F) {
    cols.rows = n;
    const std::vector<std::pair<Column, std::vector<float> *>> items{
        {Column::x, &x},   {Column::y, &y}, {Column::cx, &cx}, {Column::cy, &cy},
        {Column::cz, &cz}, {Column::t, &t}, {Column::w, &w},   {Column::wavelength, &wavelength}};
    for (const auto &[column, values] : items) {
      cols.arrays.push_back({column, n == 0 ? nullptr : values->data()});
    }
  }
};

EventRecord simulate_record(const CompiledCamera &camera, std::uint32_t event,
                            std::uint32_t telescope, std::uint32_t reuse, std::size_t photons,
                            bool pedestal = false) {
  const Light light(pedestal ? 0 : photons);
  EventOptions eo;
  eo.seed = 11;
  eo.event = event;
  eo.telescope = telescope;
  eo.reuse = reuse;
  if (pedestal) {
    eo.calibration = true;
    eo.forced_readout_time = 0.0;
  }
  EventRecord record;
  record.event = event;
  record.telescope = telescope;
  record.reuse = reuse;
  record.pedestal = pedestal;
  record.calibration_type = pedestal ? 1U : 0U;
  record.result = simulate_event(camera, light.cols, eo);
  return record;
}

Metadata shower_record(double energy) {
  return {{"primary_id", std::int64_t{1}},
          {"energy_gev", energy},
          {"zenith_rad", 0.3},
          {"azimuth_rad", 0.5},
          {"first_interaction_m", 9000.0},
          {"core_x_m", std::vector<double>{3.0, 5.0}},
          {"core_y_m", std::vector<double>{4.0, 6.0}}};
}

ArrayConfig two_telescopes() {
  ArrayConfig array;
  array.decide.telescopes = {{1, 0.0, 0.0, 0.0}, {2, 100.0, 0.0, 0.0}};
  CoincidenceGroup group;
  group.telescopes = {1, 2};
  group.multiplicity = 2;
  group.window = 1000.0;
  group.hard_stereo = false;
  array.decide.groups.push_back(group);
  return array;
}

// Showers 1 and 3 have telescope events; shower 2 has none (an event record only). Two reuses each
// (n_use = 2). Shower 1: both telescopes trigger in reuse 0, one in reuse 1 (no array event).
// Shower 3: no trigger. Then two pedestal events.
std::vector<EventRecord> make_records(const CompiledCamera &camera, bool with_pedestals) {
  std::vector<EventRecord> records;
  records.push_back(simulate_record(camera, 1, 1, 0, 200));
  records.push_back(simulate_record(camera, 1, 2, 0, 200));
  records.push_back(simulate_record(camera, 1, 1, 1, 200));
  records.push_back(simulate_record(camera, 3, 1, 0, 0));
  records.push_back(simulate_record(camera, 3, 2, 0, 0));
  if (with_pedestals) {
    records.push_back(simulate_record(camera, 0, 1, 0, 0, true));
    records.push_back(simulate_record(camera, 1, 1, 0, 0, true));
  }
  return records;
}

struct Fixture {
  CameraModel model = camera_fixtures::hex7();
  CompiledCamera camera{model};
  ArrayConfig array = two_telescopes();
  Models models;
  RunInfo info;
  std::array<double, 2> pointing{0.3, 1.0};
  Fixture() {
    models.set_default({std::make_shared<const CameraModel>(model), "hex7"});
    info.run = 7;
    info.events = {
        {1, shower_record(2000.0)}, {2, shower_record(500.0)}, {3, shower_record(1000.0)}};
  }
};

// The buffered path of the tool: decisions, fields, mask, npz, EventIO.
void write_buffered(const Fixture &f, std::vector<EventRecord> records, const fs::path &npz_path,
                    const fs::path &simtel_path) {
  const std::size_t n_stream = records.size() - 2;
  const auto events = decide_events(f.array, records, n_stream, f.pointing);
  const ArrayFields fields = array_fields(f.array, records, events);
  apply_readout_mask(records, n_stream, fields);
  write_npz(npz_path, records, f.model, 5, false, f.info.run, &fields);
  write_eventio(simtel_path, records, events, f.array, f.pointing, f.info, f.models, 28.0);
}

void test_streaming_equals_buffered() {
  Scratch scratch;
  const Fixture f;
  write_buffered(f, make_records(f.camera, true), scratch.path / "buffered.npz",
                 scratch.path / "buffered.simtel");

  RunInfo info = f.info;
  info.input_cards.clear();
  {
    TempDir temp(scratch.path);
    NpzSpooler npz(scratch.path / "stream.npz", temp, f.model, 5);
    EventioStreamWriter writer(scratch.path / "stream.simtel", temp, f.array, f.models, 28.0,
                               nullptr);
    ShowerPipeline pipeline(
        f.array, [&f] { return std::optional<std::array<double, 2>>(f.pointing); }, info, &writer,
        &npz);
    for (EventRecord &record : make_records(f.camera, true)) {
      pipeline(std::move(record));
    }
    pipeline.finish();
    CHECK(pipeline.records() == 7U);
    npz.finish(false, info.run);
    CHECK(writer.finish(*pipeline.config(), info) == 2U);
    // The temporary files exist until the TempDir goes.
    CHECK(fs::exists(temp.path()));
  }
  CHECK(read_file(scratch.path / "stream.npz") == read_file(scratch.path / "buffered.npz"));
  const std::string simtel = read_file(scratch.path / "stream.simtel");
  CHECK(simtel == read_file(scratch.path / "buffered.simtel"));
  CHECK(!simtel.empty());
  // Only the two outputs are left.
  std::size_t files = 0;
  for (const auto &entry : fs::directory_iterator(scratch.path)) {
    (void)entry;
    ++files;
  }
  CHECK(files == 4U);

  // An MC shower and an MC event for each reuse of every shower, also those of shower 2, which has
  // no telescope event, and of the untriggered shower 3.
  std::istringstream in(simtel);
  const auto file = eventio_input::read_instrument(in);
  std::istringstream blocks(simtel);
  obdeect::stream::EventioReader reader(blocks);
  std::vector<std::uint32_t> types;
  obdeect::stream::EventioBlock block;
  while (reader.next(block)) {
    if (block.type == 2028U || block.type == 2020U) {
      types.push_back(block.type);
    }
  }
  CHECK((types == std::vector<std::uint32_t>{2028, 2028, 2020, 2020, 2020}));
  CHECK(file.skipped.at(2020) == 3U); // MC shower of shower 1, 2 and 3
  CHECK(file.skipped.at(2021) == 6U); // MC event of each of the two reuses of each shower
  // Array events: both reuses of shower 1 (reuse 1 has one triggered telescope).
  CHECK(file.events.size() == 2U && file.events[0].event_id == 100U &&
        file.events[1].event_id == 101U);

  // The two pedestal events are calibration events of type 1 before the events of the showers,
  // each with the samples of the one telescope and the tracking positions of the array.
  const std::vector<EventRecord> records = make_records(f.camera, true);
  CHECK(file.calibration_events.size() == 2U);
  if (file.calibration_events.size() == 2U) {
    for (std::size_t i = 0; i < 2; ++i) {
      const auto &c = file.calibration_events[i];
      CHECK(c.calibration_type == 1U && c.event.event_id == i + 1);
      CHECK(c.event.tracking.size() == 2U);
      CHECK(c.event.central && c.event.central->triggered_telescopes.empty());
      CHECK(c.event.central && c.event.central->telescopes_with_data.size() == 1U);
      CHECK(c.event.telescopes.size() == 1U);
      if (c.event.telescopes.size() == 1U) {
        const auto &telescope = c.event.telescopes[0];
        CHECK(telescope.telescope == 1U && telescope.header &&
              telescope.header->local_count == static_cast<std::int32_t>(i));
        CHECK(telescope.adc_samples &&
              telescope.adc_samples->samples == records[5 + i].result.samples);
      }
    }
  }
}

// The CORSIKA cards that follow the first event (or the last one) are in the head of the file.
void test_cards_after_the_first_event() {
  Scratch scratch;
  Fixture f;
  RunInfo late = f.info;
  late.input_cards = {{0x1F, 0x8A, 0x01, 0x02}};
  late.atmospheric_profiles = {{0x1F, 0x8A, 0x03, 0x04}};
  {
    const auto records = make_records(f.camera, false);
    const auto events = decide_events(f.array, records, records.size(), f.pointing);
    write_eventio(scratch.path / "buffered.simtel", records, events, f.array, f.pointing, late,
                  f.models, 28.0);
  }
  RunInfo info = f.info; // the cards are added while the stream is read
  {
    TempDir temp(scratch.path);
    EventioStreamWriter writer(scratch.path / "stream.simtel", temp, f.array, f.models, 28.0,
                               nullptr);
    ShowerPipeline pipeline(
        f.array, [&f] { return std::optional<std::array<double, 2>>(f.pointing); }, info, &writer,
        nullptr);
    auto records = make_records(f.camera, false);
    for (std::size_t i = 0; i < records.size(); ++i) {
      if (i == 3) {
        info.input_cards = late.input_cards;
        info.atmospheric_profiles = late.atmospheric_profiles;
      }
      pipeline(std::move(records[i]));
    }
    pipeline.finish();
    writer.finish(*pipeline.config(), info);
  }
  const std::string text = read_file(scratch.path / "stream.simtel");
  CHECK(text == read_file(scratch.path / "buffered.simtel"));
  CHECK(text.find(std::string("\x1F\x8A\x01\x02", 4)) != std::string::npos);
}

// Showers whose telescope events are not contiguous are rejected (the buffered path takes them);
// telescopes that are not in the array are reported as the buffered path does, after the run.
void test_errors_and_cleanup() {
  Scratch scratch;
  const Fixture f;
  const auto pointing = [&f] { return std::optional<std::array<double, 2>>(f.pointing); };
  {
    TempDir temp(scratch.path);
    EventioStreamWriter writer(scratch.path / "e.simtel", temp, f.array, f.models, 28.0, nullptr);
    ShowerPipeline pipeline(f.array, pointing, f.info, &writer, nullptr);
    pipeline(simulate_record(f.camera, 1, 1, 0, 200));
    pipeline(simulate_record(f.camera, 3, 1, 0, 0));
    CHECK(throws_with([&] { pipeline(simulate_record(f.camera, 1, 2, 0, 200)); },
                      "not contiguous in the stream; run with --buffered"));
  }
  {
    TempDir temp(scratch.path);
    EventioStreamWriter writer(scratch.path / "e.simtel", temp, f.array, f.models, 28.0, nullptr);
    ShowerPipeline pipeline(f.array, pointing, f.info, &writer, nullptr);
    pipeline(simulate_record(f.camera, 1, 9, 0, 200));
    pipeline(simulate_record(f.camera, 3, 8, 0, 0));
    CHECK(throws_with([&] { pipeline.finish(); },
                      "--array-config lacks telescopes [8, 9] of the stream"));
  }
  {
    // A temporary body file that cannot be read back is an error, not a truncated output.
    TempDir temp(scratch.path);
    EventioStreamWriter writer(scratch.path / "e.simtel", temp, f.array, f.models, 28.0, nullptr);
    ShowerPipeline pipeline(f.array, pointing, f.info, &writer, nullptr);
    pipeline(simulate_record(f.camera, 1, 1, 0, 200));
    pipeline.finish();
    fs::remove(temp.file("eventio-body"));
    CHECK(throws_with<std::runtime_error>([&] { writer.finish(*pipeline.config(), f.info); },
                                          "cannot read temporary file"));
  }
  {
    ShowerPipeline pipeline(
        f.array, [] { return std::optional<std::array<double, 2>>(); }, f.info, nullptr, nullptr);
    pipeline(simulate_record(f.camera, 1, 1, 0, 200));
    CHECK(throws_with([&] { pipeline.finish(); }, "needs the telescope pointing"));
  }
  // The directory of the temporary files is removed after an error as after a success, and the
  // output file is not created.
  std::size_t left = 0;
  for (const auto &entry : fs::directory_iterator(scratch.path)) {
    (void)entry;
    ++left;
  }
  CHECK(left == 0U);
}

void test_temp_dir() {
  Scratch scratch;
  fs::path inner;
  {
    TempDir temp(scratch.path);
    inner = temp.path();
    CHECK(fs::is_directory(inner) && inner.parent_path() == scratch.path);
    std::ofstream(temp.file("a")) << "x";
    TempDir other(scratch.path);
    CHECK(other.path() != inner);
  }
  CHECK(!fs::exists(inner));
  CHECK(throws_with<std::runtime_error>(
      [&] { TempDir bad(scratch.path / "no" / "such" / "directory"); },
      "cannot create a temporary directory"));
  // An exception unwinds through the destructor.
  bool unwound = false;
  try {
    TempDir temp(scratch.path);
    inner = temp.path();
    throw std::runtime_error("boom");
  } catch (const std::runtime_error &) {
    unwound = true;
  }
  CHECK(unwound);
  CHECK(!fs::exists(inner));
}

// add_file writes the member that add writes for the same elements.
void test_npz_add_file() {
  Scratch scratch;
  const std::vector<std::uint16_t> values{1, 2, 513, 65535, 7, 0};
  const bool flags[3] = {true, false, true};
  {
    std::ofstream out(scratch.path / "values", std::ios::binary);
    for (const std::uint16_t v : values) {
      const char bytes[2] = {static_cast<char>(v & 0xFFU), static_cast<char>(v >> 8)};
      out.write(bytes, 2);
    }
    std::ofstream flag_out(scratch.path / "flags", std::ios::binary);
    for (const bool b : flags) {
      flag_out.put(b ? 1 : 0);
    }
    std::ofstream(scratch.path / "empty", std::ios::binary);
  }
  {
    npz::Writer w(scratch.path / "a.npz");
    w.add("values", std::span<const std::uint16_t>(values), {2, 3});
    w.add("flags", std::span<const bool>(flags, 3), {3});
    w.add("empty", std::span<const double>(), {0, 4});
    w.finish();
    npz::Writer v(scratch.path / "b.npz");
    v.add_file<std::uint16_t>("values", scratch.path / "values", {2, 3});
    v.add_file<bool>("flags", scratch.path / "flags", {3});
    v.add_file<double>("empty", scratch.path / "empty", {0, 4});
    v.finish();
    CHECK(read_file(scratch.path / "a.npz") == read_file(scratch.path / "b.npz"));
  }
  npz::Writer w(scratch.path / "c.npz");
  CHECK(throws_with([&] { w.add_file<std::uint16_t>("v", scratch.path / "values", {7}); },
                    "shape does not match"));
  CHECK(throws_with<std::runtime_error>(
      [&] { w.add_file<std::uint16_t>("v", scratch.path / "missing", {1}); }, "cannot read"));
}

} // namespace

int main() {
  return run_checks([&] {
    test_temp_dir();
    test_npz_add_file();
    test_streaming_equals_buffered();
    test_cards_after_the_first_event();
    test_errors_and_cleanup();
  });
}
