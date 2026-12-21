#include "check.hpp"

#include "obdeect/stream/interop/grisu.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <random>
#include <sstream>
#include <string>
#include <string_view>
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

Record record_of(RecordType type, Metadata metadata = {}) {
  Record record;
  record.type = type;
  record.metadata = std::move(metadata);
  return record;
}

Record efficiency_status_of(const std::string &state) {
  return record_of(RecordType::efficiency_status,
                   Metadata{{"factors", std::string("atmosphere,qe")},
                            {"atmosphere.state", state},
                            {"atmosphere.source", std::string("test")},
                            {"qe.state", std::string("envelope")},
                            {"qe.source", std::string("test")}});
}

Record atmosphere_status_of(const std::string &state) {
  return record_of(RecordType::efficiency_status,
                   Metadata{{"factors", std::string("atmosphere")},
                            {"atmosphere.state", state},
                            {"atmosphere.source", std::string("test")}});
}

struct Photon {
  float x, y, cx, cy, t, w, zem, lambda;
};

Record photons_of(std::uint32_t telescope, const std::vector<Photon> &photons,
                  Frame frame = Frame::ground) {
  Record record;
  record.type = RecordType::photons;
  record.chunk.telescope_id = telescope;
  record.chunk.frame = frame;
  record.chunk.resize(photons.size(),
                      required_columns | column_bit(Column::zem) | column_bit(Column::wavelength));
  for (std::size_t i = 0; i < photons.size(); ++i) {
    record.chunk[Column::x][i] = photons[i].x;
    record.chunk[Column::y][i] = photons[i].y;
    record.chunk[Column::cx][i] = photons[i].cx;
    record.chunk[Column::cy][i] = photons[i].cy;
    record.chunk[Column::t][i] = photons[i].t;
    record.chunk[Column::w][i] = photons[i].w;
    record.chunk[Column::zem][i] = photons[i].zem;
    record.chunk[Column::wavelength][i] = photons[i].lambda;
  }
  return record;
}

Record telescope_of(std::int64_t id) {
  return record_of(RecordType::telescope,
                   Metadata{{"telescope_id", id}, {"array_index", std::int64_t{0}}});
}

Metadata run_metadata() {
  return Metadata{{"run_number", std::int64_t{5}},
                  {"observation_level_m", 2200.0},
                  {"energy_min_gev", 100.0},
                  {"energy_max_gev", 10000.0},
                  {"spectral_index", -2.0},
                  {"telescope_x_m", std::vector<double>{10.0, -30.0, 0.0}},
                  {"telescope_y_m", std::vector<double>{20.0, 40.0, 0.0}}};
}

Metadata event_metadata() {
  const double pi = std::numbers::pi;
  return Metadata{{"event_number", std::int64_t{1}},
                  {"primary_id", std::int64_t{14}},
                  {"energy_gev", 1000.0},
                  {"zenith_rad", pi / 2.0},
                  {"azimuth_rad", 0.0},
                  {"first_interaction_m", 25000.0},
                  {"core_x_m", std::vector<double>{100.0}},
                  {"core_y_m", std::vector<double>{50.0}}};
}

// Run with three telescopes: 1 and 2 carry one photon each (2 with weight `weight2`), 3 one.
std::vector<Record> stream_records(float weight2 = 1.0F, const std::string &atmosphere = "applied",
                                   float lambda = 400.0F) {
  std::vector<Record> records;
  records.push_back(record_of(RecordType::stream, Metadata{{"producer", std::string("test")}}));
  records.push_back(record_of(RecordType::run, run_metadata()));
  if (!atmosphere.empty()) {
    records.push_back(efficiency_status_of(atmosphere));
  }
  records.push_back(record_of(RecordType::event, event_metadata()));
  records.push_back(telescope_of(1));
  records.push_back(photons_of(1, {{1.5F, 0.5F, 0.0F, 0.5F, 12.5F, 1.0F, 20000.0F, lambda}}));
  records.push_back(
      record_of(RecordType::telescope_end, Metadata{{"telescope_id", std::int64_t{1}}}));
  records.push_back(telescope_of(2));
  records.push_back(photons_of(2, {{0.0F, 0.0F, 0.5F, 0.0F, 1.0F, weight2, 20000.0F, 500.0F}}));
  records.push_back(
      record_of(RecordType::telescope_end, Metadata{{"telescope_id", std::int64_t{2}}}));
  records.push_back(telescope_of(3));
  records.push_back(photons_of(3, {{0.0F, 0.0F, 0.0F, 0.0F, 1.0F, 1.0F, 20000.0F, 400.0F}}));
  records.push_back(
      record_of(RecordType::telescope_end, Metadata{{"telescope_id", std::int64_t{3}}}));
  records.push_back(record_of(RecordType::event_end));
  records.push_back(record_of(RecordType::run_end));
  return records;
}

std::string convert(const std::vector<Record> &records, GrisuOptions options,
                    std::string *warnings = nullptr) {
  std::ostringstream out;
  std::ostringstream warn;
  options.warnings = &warn;
  PsToGrisu converter{out, std::move(options)};
  for (const Record &record : records) {
    converter.write(record);
  }
  converter.finish();
  if (warnings != nullptr) {
    *warnings = warn.str();
  }
  return out.str();
}

std::vector<GrisuTelescope> tlloc_two() {
  std::istringstream in("# comment\n"
                        "* some free text\n"
                        "* TLLOC 7 -20.2 10.1 0 0 0 0\n"
                        "* TLLOC 8 -40.0 -30.0 5 0 0 0\n");
  return read_tlloc(in);
}

const char *const header_text = "* HEADF  <-- Start of header flag\n"
                                "* Produced by test-tool from a photon stream written by test\n"
                                "* CORSIKA run number: 5\n"
                                "* Energy range [TeV]: 0.1 10\n"
                                "* Spectral slope: -2\n"
                                "* Primary id: 14\n"
                                "* Primary zenith [deg]: 90\n"
                                "* Primary azimuth [deg, CORSIKA]: 0\n"
                                "* Observation height [m]: 2200\n"
                                "PTYPE: 14\n"
                                "* DATAF  <-- end of header flag\n";

void transform_round_trips() {
  std::mt19937_64 rng{7};
  std::uniform_real_distribution<double> position(-1e4, 1e4);
  std::uniform_real_distribution<double> cosine(-0.6, 0.6);
  for (int i = 0; i < 1000; ++i) {
    const double x = position(rng);
    const double y = position(rng);
    const auto [gx, gy] = corsika_to_grisu_position(x, y);
    CHECK_NEAR(gx, -y, 0.0);
    CHECK_NEAR(gy, -x, 0.0);
    const auto [bx, by] = corsika_to_grisu_position(gx, gy);
    CHECK_NEAR(bx, x, 0.0);
    CHECK_NEAR(by, y, 0.0);
    const double cx = cosine(rng);
    const double cy = cosine(rng);
    const auto [dcx, dcy] = corsika_to_grisu_direction(cx, cy);
    CHECK_NEAR(dcx, -cy, 1e-12);
    CHECK_NEAR(dcy, -cx, 1e-12);
    const auto [rx, ry] = grisu_to_corsika_direction(dcx, dcy);
    CHECK_NEAR(rx, cx, 1e-12);
    CHECK_NEAR(ry, cy, 1e-12);
  }
  // Primary: CORSIKA azimuth 0 (towards +x) at zenith 90 deg is -y in GrISU.
  const auto [pcos, psin] = grisu_direction_from_angles(std::numbers::pi / 2.0, 0.0);
  CHECK_NEAR(pcos, 0.0, 1e-12);
  CHECK_NEAR(psin, -1.0, 1e-12);
  // The primary and photon rules agree: zenith 30 deg, azimuth 40 deg.
  const double ze = 30.0 * std::numbers::pi / 180.0;
  const double az = 40.0 * std::numbers::pi / 180.0;
  const auto [a, b] = grisu_direction_from_angles(ze, az);
  const auto [c, d] =
      corsika_to_grisu_direction(std::sin(ze) * std::cos(az), std::sin(ze) * std::sin(az));
  CHECK_NEAR(a, c, 1e-12);
  CHECK_NEAR(b, d, 1e-12);
}

void exact_text() {
  GrisuOptions options;
  options.producer = "test-tool";
  options.telescopes = tlloc_two();
  options.qe = 0.25;
  std::string warnings;
  const std::string text = convert(stream_records(), options, &warnings);
  const std::string expected = std::string(header_text) +
                               "R 0.25\n"
                               "H 2200\n"
                               "S 1 -50 -100 0 -1 25000 -1 -1 -1\n"
                               "P -20.5 -11.5 -0.5 +0 +20000 +12.5 400 3 7\n"
                               "P -40 +30 +0 -0.5 +20000 +1 500 3 8\n";
  CHECK(text == expected);
  if (text != expected) {
    std::fprintf(stderr, "got:\n%s\n", text.c_str());
  }
  CHECK(warnings.find("skipped 1 telescope") != std::string::npos);
}

void without_config_the_stream_id_is_used() {
  const std::string text = convert(stream_records(), GrisuOptions{});
  CHECK(text.find(" 3 1\nP ") != std::string::npos);
  CHECK(text.find(" 3 2\n") != std::string::npos);
  CHECK(text.find(" 3 3\n") != std::string::npos);
  CHECK(text.find("R 1\n") != std::string::npos);
}

void event_details_line() {
  GrisuOptions options;
  options.event_details = true;
  const std::string text = convert(stream_records(), options);
  CHECK(text.find("S 1 -50 -100 0 -1 25000 -1 -1 -1\nC 25000 -1 1\nP ") != std::string::npos);
}

void bunches() {
  GrisuOptions options;
  CHECK(throws_error([&] { convert(stream_records(3.0F), options); }));
  CHECK(throws_error([&] { convert(stream_records(0.5F), options); }));
  options.expand_bunches = true;
  const std::string text = convert(stream_records(3.0F), options);
  std::size_t copies = 0;
  for (std::size_t at = text.find(" 500 3 2\n"); at != std::string::npos;
       at = text.find(" 500 3 2\n", at + 1)) {
    ++copies;
  }
  CHECK(copies == 3);
  CHECK(throws_error([&] { convert(stream_records(0.5F), options); })); // still below 1
}

// Copies of a bunch are whole photons: a fractional weight is an error with --expand-bunches.
void fractional_weights_are_rejected() {
  GrisuOptions options;
  options.expand_bunches = true;
  CHECK(throws_error([&] { convert(stream_records(2.5F), options); }));
  CHECK(throws_error([&] { convert(stream_records(3.25F), options); }));
  const std::string text = convert(stream_records(2.0F), options);
  std::size_t copies = 0;
  for (std::size_t at = text.find(" 500 3 2\n"); at != std::string::npos;
       at = text.find(" 500 3 2\n", at + 1)) {
    ++copies;
  }
  CHECK(copies == 2);
}

// A wavelength beyond the integer range is an error (the rounding of it is not defined).
void wavelength_must_be_in_range() {
  GrisuOptions options;
  std::vector<Record> huge = stream_records();
  huge[5].chunk[Column::wavelength][0] = 1e30F;
  CHECK(throws_error([&] { convert(huge, options); }));
}

// The `P` line numbers are those of printf "%+.9g" (the output is byte-identical to it).
void g9_fields_match_printf() {
  std::vector<double> values{0.0,
                             -0.0,
                             1.0,
                             -1.0,
                             0.1,
                             1.0 / 3.0,
                             1e-5,
                             1.23456789e-7,
                             123456789.0,
                             9.9999999995e8,
                             1e21,
                             -2.5e-300,
                             5e-324,
                             std::numeric_limits<double>::max(),
                             std::nan(""),
                             std::numeric_limits<double>::infinity(),
                             -std::numeric_limits<double>::infinity()};
  std::mt19937 rng{20261123};
  std::uniform_real_distribution<double> exponent(-30.0, 30.0);
  std::uniform_real_distribution<double> mantissa(-1.0, 1.0);
  for (int i = 0; i < 20000; ++i) {
    values.push_back(std::pow(10.0, exponent(rng)) * (i % 3 == 0 ? mantissa(rng) : 1.0));
    values.push_back(static_cast<double>(static_cast<float>(mantissa(rng) * 1e4)));
  }
  int mismatches = 0;
  for (const double value : values) {
    char expected[64];
    std::snprintf(expected, sizeof expected, " %+.9g", value);
    std::string got;
    grisu_detail::append_g9_field(got, value);
    if (got != expected) {
      if (mismatches < 5) {
        std::fprintf(stderr, "g9 mismatch: printf '%s', to_chars '%s'\n", expected, got.c_str());
      }
      ++mismatches;
    }
  }
  CHECK(mismatches == 0);
}

void tlloc_matching() {
  std::istringstream in("* TLLOC 1 -20.4 10.0 0 0 0 0\n* TLLOC 2 -20.1 10.0 0 0 0 0\n"
                        "* TLLOC 3 -40.6 -30 0 0 0 0\n"
                        "* TLLOC 4 -20.0 -10.0 0 0 0 0\n");
  GrisuOptions options;
  options.telescopes = read_tlloc(in);
  // TLLOC positions are x east, y north. Telescope 1 is at (-20, 10): ids 1 (0.4 m) and 2 (0.1 m)
  // are inside 0.5 m, 2 is closer; id 4 at (-20, -10) is its mirror image across the east-west line
  // (the P-line position, y south) and must not match. Telescope 2 is at (-40, -30): id 3 is 0.6 m
  // away, so it is skipped.
  const std::string text = convert(stream_records(), options);
  CHECK(text.find("-11.5 -0.5 +0 +20000 +12.5 400 3 2\n") != std::string::npos);
  CHECK(text.find(" 500 3 ") == std::string::npos);
  std::istringstream twice("* TLLOC 1 0 0 0 0 0 0\n* TLLOC 1 1 1 0 0 0 0\n");
  CHECK(throws_error([&] { read_tlloc(twice); }));
  std::istringstream short_line("* TLLOC 1 0 0\n");
  CHECK(throws_error([&] { read_tlloc(short_line); }));
}

void error_cases() {
  GrisuOptions options;
  CHECK(throws_error([&] { convert(stream_records(1.0F, "pending"), options); }));
  CHECK(throws_error([&] { convert(stream_records(1.0F, "envelope"), options); }));
  CHECK(throws_error([&] { convert(stream_records(1.0F, ""), options); }));
  CHECK(throws_error([&] { convert(stream_records(1.0F, "applied", 0.0F), options); }));
  // Photons in the camera frame.
  std::vector<Record> camera = stream_records();
  camera[5] = photons_of(1, {{0.F, 0.F, 0.F, 0.F, 0.F, 1.F, 1.F, 400.F}}, Frame::camera);
  CHECK(throws_error([&] { convert(camera, options); }));
  // Sphere runs are not converted (GrISU photon text is plane-based).
  std::vector<Record> sphere = stream_records();
  sphere[1].metadata["ground_representation"] = std::string("sphere"); // the run record
  CHECK(throws_error([&] { convert(sphere, options); }));
  // No observation height.
  std::vector<Record> no_height = stream_records();
  no_height[1].metadata.erase("observation_level_m");
  CHECK(throws_error([&] { convert(no_height, options); }));
  // No wavelength column.
  std::vector<Record> no_lambda = stream_records();
  no_lambda[5].chunk.resize(1, required_columns | column_bit(Column::zem));
  no_lambda[5].chunk[Column::w][0] = 1.0F;
  CHECK(throws_error([&] { convert(no_lambda, options); }));
  CHECK(throws_error([] {
    GrisuOptions bad;
    bad.qe = std::nan("");
    convert({}, bad);
  }));
  const float infinity = std::numeric_limits<float>::infinity();
  CHECK(throws_error([&] { convert(stream_records(1.0F, "applied", infinity), options); }));
  options.expand_bunches = true;
  CHECK(throws_error([&] { convert(stream_records(infinity), options); }));
  CHECK(throws_error([&] { convert(stream_records(1e9F), options); }));
  options.expand_bunches = false;
  // Telescope ids must be integers >= 1.
  for (const std::int64_t bad : {std::int64_t{0}, std::int64_t{-1}, std::int64_t{1} << 33}) {
    std::vector<Record> bad_id = stream_records();
    bad_id[4].metadata["telescope_id"] = bad;
    CHECK(throws_error([&] { convert(bad_id, options); }));
  }
  std::vector<Record> real_id = stream_records();
  real_id[4].metadata["telescope_id"] = 1.5;
  CHECK(throws_error([&] { convert(real_id, options); }));
  // A telescope efficiency status after the photons is rejected.
  std::vector<Record> late = stream_records();
  late.insert(late.begin() + 6, efficiency_status_of("pending"));
  CHECK(throws_error([&] { convert(late, options); }));
  // A telescope efficiency status overrides the run efficiency status.
  std::vector<Record> override_records = stream_records();
  override_records.insert(override_records.begin() + 5, efficiency_status_of("pending"));
  CHECK(throws_error([&] { convert(override_records, options); }));

  // Validate run and telescope transitions independently before applying the override.
  std::vector<Record> forward = stream_records(1.0F, "");
  forward.insert(forward.begin() + 2, atmosphere_status_of("applied"));
  forward.insert(forward.begin() + 2, atmosphere_status_of("envelope"));
  forward.insert(forward.begin() + 2, atmosphere_status_of("pending"));
  CHECK(!throws_error([&] { convert(forward, options); }));
  std::vector<Record> backward = stream_records(1.0F, "");
  backward.insert(backward.begin() + 2, atmosphere_status_of("pending"));
  backward.insert(backward.begin() + 2, atmosphere_status_of("envelope"));
  backward.insert(backward.begin() + 2, atmosphere_status_of("applied"));
  CHECK(throws_error([&] { convert(backward, options); }));
}

// Edges of the accepted photon wavelengths and weights.
void photon_value_limits() {
  const auto fails = [](const std::vector<Record> &records, const GrisuOptions &options,
                        std::string_view fragment) {
    return throws_with<std::runtime_error>([&] { (void)convert(records, options); }, fragment);
  };
  const auto copies_of = [](const std::string &text) {
    std::size_t copies = 0;
    for (std::size_t at = text.find(" 500 3 2\n"); at != std::string::npos;
         at = text.find(" 500 3 2\n", at + 1)) {
      ++copies;
    }
    return copies;
  };
  GrisuOptions options;

  // Wavelength: 0.5 nm is the smallest value that counts as assigned.
  (void)convert(stream_records(1.0F, "applied", 0.5F), options);
  CHECK(fails(stream_records(1.0F, "applied", std::nextafter(0.5F, 0.0F)), options,
              "wavelength is not assigned"));

  // Weight 1 within 1e-6 is a unit weight; just outside it is a bunch and needs --expand-bunches.
  (void)convert(stream_records(1.0F + 5e-7F), options);
  (void)convert(stream_records(1.0F - 5e-7F), options);
  CHECK(fails(stream_records(1.0F + 2.5e-6F), options, "is above 1"));
  CHECK(fails(stream_records(1.0F - 2.5e-6F), options, "is below 1"));
  CHECK(fails(stream_records(3.0F), options, "is above 1"));
  CHECK(fails(stream_records(0.5F), options, "is below 1"));

  // With --expand-bunches the weight must be a whole number to within 1e-6 of its size.
  options.expand_bunches = true;
  CHECK(fails(stream_records(0.5F), options, "is below 1"));
  CHECK(fails(stream_records(3.25F), options, "not an integer"));
  CHECK(fails(stream_records(1000.5F), options, "not an integer"));
  CHECK(fails(stream_records(2.0e6F), options, "too large to expand"));
  // One float step above 1000 is 6e-5, well inside 1e-6 of the weight: it is 1000 copies.
  CHECK(copies_of(convert(stream_records(std::nextafter(1000.0F, 2000.0F)), options)) == 1000);
}

// Several photons in one chunk are all written, in order.
void several_photons_in_one_chunk() {
  std::vector<Record> records = stream_records();
  records[8] = photons_of(2, {{0.0F, 0.0F, 0.5F, 0.0F, 1.0F, 1.0F, 20000.0F, 450.0F},
                              {0.0F, 0.0F, 0.5F, 0.0F, 2.0F, 1.0F, 20000.0F, 550.0F},
                              {0.0F, 0.0F, 0.5F, 0.0F, 3.0F, 1.0F, 20000.0F, 650.0F}});
  const std::string text = convert(records, GrisuOptions{});
  const std::size_t first = text.find(" 450 3 2\n");
  const std::size_t second = text.find(" 550 3 2\n");
  const std::size_t third = text.find(" 650 3 2\n");
  CHECK(first != std::string::npos && second != std::string::npos && third != std::string::npos);
  CHECK(first < second && second < third);
}

// Edges of the accepted option and TLLOC values.
void option_and_tlloc_limits() {
  const auto invalid = [](GrisuOptions options, std::string_view fragment) {
    return throws_with<std::invalid_argument>(
        [&] {
          std::ostringstream out;
          PsToGrisu converter{out, std::move(options)};
        },
        fragment);
  };
  const auto valid = [](GrisuOptions options) {
    std::ostringstream out;
    PsToGrisu converter{out, std::move(options)};
  };
  GrisuOptions energy;
  energy.energy_gev = 0.0;
  CHECK(invalid(energy, "energy must be positive"));
  energy.energy_gev = std::numeric_limits<double>::min();
  valid(energy);
  GrisuOptions zenith;
  for (const double ok : {0.0, 90.0}) {
    zenith.telescope_zenith_deg = ok;
    valid(zenith);
  }
  for (const double bad : {std::nextafter(0.0, -1.0), std::nextafter(90.0, 91.0)}) {
    zenith.telescope_zenith_deg = bad;
    CHECK(invalid(zenith, "pointing zenith"));
  }
  GrisuOptions primary;
  primary.primary_id = 0;
  valid(primary);
  primary.primary_id = -1;
  CHECK(invalid(primary, "primary id must not be negative"));

  // TLLOC telescope ids are integers from 1 to 2^32 - 1.
  const auto tlloc = [](const char *id) {
    std::istringstream in(std::string("* TLLOC ") + id + " 1 2 0 0 0 0\n");
    return read_tlloc(in);
  };
  CHECK(tlloc("1").size() == 1);
  CHECK(tlloc("4294967295").size() == 1);
  for (const char *bad : {"0", "-1", "4294967296"}) {
    CHECK(throws_with<std::runtime_error>([&] { (void)tlloc(bad); }, "TLLOC line 1"));
  }
  // `*TLLOC` without a space is the same line; other prefixes and a lone `*` are comments.
  std::istringstream forms("*TLLOC 9 1 2 0 0 0 0\nxTLLOC 8 1 2 0 0 0 0\n*\n*x 7 1 2 0 0 0 0\n");
  const std::vector<GrisuTelescope> parsed = read_tlloc(forms);
  CHECK(parsed.size() == 1 && parsed[0].id == 9);

  // A telescope id of a stream beyond 2^32 - 1 is rejected as an invalid id.
  std::vector<Record> too_large = stream_records();
  too_large[4].metadata["telescope_id"] = std::int64_t{0x100000000LL};
  CHECK(throws_with<std::runtime_error>([&] { (void)convert(too_large, GrisuOptions{}); },
                                        "integer telescope_id >= 1"));
}

// The array index of a telescope must address a core position in both coordinate lists: one past
// the end of either list is an error, the last entry of the shorter list is accepted.
void array_index_edges() {
  const auto with_cores = [](std::vector<double> xs, std::vector<double> ys, std::int64_t index) {
    std::vector<Record> records = stream_records();
    records[3].metadata["core_x_m"] = std::move(xs);
    records[3].metadata["core_y_m"] = std::move(ys);
    records[4].metadata["array_index"] = index;
    return records;
  };
  const auto fails = [&](const std::vector<Record> &records) {
    return throws_with<std::runtime_error>([&] { (void)convert(records, GrisuOptions{}); },
                                           "no core position for array index 1");
  };
  CHECK(fails(with_cores({100.0}, {50.0}, 1)));
  CHECK(fails(with_cores({100.0, 101.0}, {50.0}, 1)));
  CHECK(fails(with_cores({100.0}, {50.0, 51.0}, 1)));
  (void)convert(with_cores({100.0, 101.0}, {50.0, 51.0}, 1), GrisuOptions{});
}

} // namespace

// A stream without a shower (a light source) has no primary keys: the options supply them, a key
// of the stream wins, and without them the conversion is rejected as before.
void light_source_options() {
  std::vector<Record> records = stream_records();
  for (Record &record : records) {
    if (record.type == RecordType::event) {
      record.metadata = Metadata{{"event_number", std::int64_t{1}}};
    }
  }
  GrisuOptions plain;
  plain.producer = "test-tool";
  CHECK(throws_with<std::runtime_error>([&] { convert(records, plain); }, "energy_gev"));

  GrisuOptions options = plain;
  options.primary_id = 1;
  options.energy_gev = 1.0;
  options.telescope_zenith_deg = 15.0;
  options.telescope_azimuth_deg = 270.0;
  options.first_interaction_m = 0.0;
  const std::string text = convert(records, options);
  CHECK(text.find("* Primary id: 1\n") != std::string::npos);
  CHECK(text.find("* Primary zenith [deg]: 15\n") != std::string::npos);
  CHECK(text.find("* Primary azimuth [deg, CORSIKA]: 270\n") != std::string::npos);
  CHECK(text.find("PTYPE: 1\n* DATAF") != std::string::npos);
  // Zenith 15 deg, CORSIKA azimuth 270 deg: GrISU direction cosines (sin 15 deg, 0).
  CHECK(text.find("S 0.001 ") != std::string::npos);
  CHECK(text.find(" 0.258819045 0 0 -1 -1 -1\n") != std::string::npos);

  // Telescope azimuth 90 (east) is shower azimuth 90 (CORSIKA): the light travels
  options.telescope_azimuth_deg = 90.0;
  CHECK(convert(records, options).find("* Primary azimuth [deg, CORSIKA]: 90\n") !=
        std::string::npos);
  options.telescope_azimuth_deg = 270.0;

  // A key in the stream wins over the option.
  const std::string with_keys = convert(stream_records(), options);
  CHECK(with_keys.find("PTYPE: 14\n") != std::string::npos);
  CHECK(with_keys.find("S 1 -50 -100 0 -1 25000") != std::string::npos);

  GrisuOptions bad = plain;
  bad.telescope_zenith_deg = 120.0;
  CHECK(throws_with([&] { convert(records, bad); }, "zenith"));
  bad = plain;
  bad.energy_gev = -1.0;
  CHECK(throws_with([&] { convert(records, bad); }, "energy"));
}

// R line: --qe, else the run key photon_fraction (obdeect stream to-photons), else 1.
void r_line_from_photon_fraction() {
  std::vector<Record> records = stream_records();
  GrisuOptions options;
  CHECK(convert(records, options).find("\nR 1\n") != std::string::npos);
  for (Record &record : records) {
    if (record.type == RecordType::run) {
      record.metadata["photon_fraction"] = 0.5;
    }
  }
  CHECK(convert(records, options).find("\nR 0.5\n") != std::string::npos);
  options.qe = 0.25;
  CHECK(convert(records, options).find("\nR 0.25\n") != std::string::npos);
}

int main() {
  return run_checks([] {
    transform_round_trips();
    exact_text();
    without_config_the_stream_id_is_used();
    event_details_line();
    bunches();
    fractional_weights_are_rejected();
    wavelength_must_be_in_range();
    g9_fields_match_printf();
    tlloc_matching();
    error_cases();
    light_source_options();
    r_line_from_photon_fraction();
    photon_value_limits();
    several_photons_in_one_chunk();
    option_and_tlloc_limits();
    array_index_edges();
  });
}
