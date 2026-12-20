#include "check.hpp"

#include "obdeect/camera/run_eventio.hpp"

#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

// Event numbers of the array events as sim_telarray writes them: 100 * shower + array index
// (reuse), the index below 100 and the number below 2^31.

using obdeect::camera::run::EventRecord;
using obdeect::camera::run::mc_truth;
using obdeect::camera::run::sim_telarray_event_number;

namespace {

EventRecord record_with(double weight_in, double photons_fiducial) {
  EventRecord r;
  r.event = 1;
  r.telescope = 1;
  r.result.counts.weight_in = weight_in;
  r.result.photons_fiducial = photons_fiducial;
  return r;
}

// The photons of the MC truth: the photons_fiducial of the stream, else the weight sum of the
// photons entering the camera (zero for a pedestal event).
void test_mc_truth_photons() {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const std::map<std::uint32_t, obdeect::camera::run::Metadata> events{
      {1U,
       {{"primary_id", std::int64_t{14}},
        {"energy_gev", 2.5},
        {"zenith_rad", 0.3},
        {"azimuth_rad", 0.5},
        {"first_interaction_m", 9000.0},
        {"core_x_m", std::vector<double>{3.0}},
        {"core_y_m", std::vector<double>{4.0}}}}};
  const std::vector<EventRecord> records{record_with(12.5, nan), record_with(12.5, 30.0),
                                         record_with(0.0, nan)};
  const auto truth = mc_truth(1, records, {0, 1, 2}, events);
  CHECK(truth.has_value());
  CHECK(truth->photons.size() == 3U);
  CHECK(truth->photons[0] == 12.5); // no photons_fiducial: weight sum
  CHECK(truth->photons[1] == 30.0); // photons_fiducial takes precedence
  CHECK(truth->photons[2] == 0.0);  // pedestal event
}

// No MC truth keys at all: no MC truth. A partial set is an error naming the missing keys.
void test_mc_truth_partial_keys() {
  using Metadata = obdeect::camera::run::Metadata;
  const std::vector<EventRecord> records{record_with(1.0, 1.0)};
  const std::map<std::uint32_t, Metadata> none{{1U, {{"other", 1.0}}}};
  CHECK(!mc_truth(1, records, {0}, none).has_value());
  // Direction and core without the primary: event geometry, no MC truth.
  const std::map<std::uint32_t, Metadata> geometry{{1U,
                                                    {{"zenith_rad", 0.1},
                                                     {"azimuth_rad", 0.0},
                                                     {"first_interaction_m", 2.0e4},
                                                     {"core_x_m", std::vector<double>{3.0}},
                                                     {"core_y_m", std::vector<double>{0.0}}}}};
  CHECK(!mc_truth(1, records, {0}, geometry).has_value());
  const std::map<std::uint32_t, Metadata> energy_only{{1U, {{"energy_gev", 2.5}}}};
  CHECK(throws_with([&] { mc_truth(1, records, {0}, energy_only); }, "missing primary_id"));
  const std::map<std::uint32_t, Metadata> partial{{1U,
                                                   {{"primary_id", std::int64_t{14}},
                                                    {"energy_gev", 2.5},
                                                    {"core_x_m", std::vector<double>{3.0}}}}};
  CHECK(throws_with([&] { mc_truth(1, records, {0}, partial); },
                    "missing zenith_rad, azimuth_rad, core_y_m"));
}

// Without first_interaction_m (CORSIKA 8 has none) the MC truth keeps the other values and has the
// height NaN, "unknown".
void test_mc_truth_without_first_interaction() {
  const std::map<std::uint32_t, obdeect::camera::run::Metadata> events{
      {1U,
       {{"primary_id", std::int64_t{1}},
        {"energy_gev", 2.5},
        {"zenith_rad", 0.3},
        {"azimuth_rad", 0.5},
        {"core_x_m", std::vector<double>{3.0}},
        {"core_y_m", std::vector<double>{4.0}}}}};
  const std::vector<EventRecord> records{record_with(1.0, 1.0)};
  const auto truth = mc_truth(1, records, {0}, events);
  CHECK(truth.has_value());
  CHECK(std::isnan(truth->shower.first_interaction_m));
  CHECK(truth->shower.energy_gev == 2.5);
  CHECK(truth->shower.core_x_m == -3.0);
}

// A telescope event of the memory tests: with samples, trigger pixels, truth and group arrays;
// triggered at `time` (NaN: not triggered).
EventRecord full_record(std::uint32_t event, std::uint32_t telescope, bool triggered,
                        double time = 0.0) {
  EventRecord r;
  r.event = event;
  r.telescope = telescope;
  auto &e = r.result;
  e.local.trigger.triggered = triggered;
  e.local.trigger.time = triggered ? time : std::numeric_limits<double>::quiet_NaN();
  e.local.trigger.group_fired.assign(4, 1);
  e.local.trigger.group_time.assign(4, 1.0);
  e.local.trigger.pixel_fired.assign(8, 1);
  e.truth.primary.assign(8, 1);
  e.truth.nsb.assign(8, 1);
  e.truth.first_time.assign(8, 1.0);
  e.samples.assign(16, 400);
  e.read = true;
  e.readout_start = 5.0;
  e.pe_list = true;
  e.pe_pixel = {1, 2};
  e.pe_time = {1.0F, 2.0F};
  return r;
}

// keep_all_events false frees what no output reads; the EventIO output keeps the readout of
// triggered events and the photoelectron list, the counts and the read flag stay.
void test_release_unwritten() {
  EventRecord eventio = full_record(1, 1, true);
  obdeect::camera::run::release_unwritten(eventio.result, true);
  CHECK(eventio.result.truth.primary.empty() && eventio.result.truth.first_time.empty());
  CHECK(eventio.result.local.trigger.group_fired.empty());
  CHECK(eventio.result.local.trigger.group_time.empty());
  CHECK(eventio.result.samples.size() == 16U);
  CHECK(eventio.result.local.trigger.pixel_fired.size() == 8U);
  CHECK(eventio.result.pe_list && eventio.result.pe_pixel.size() == 2U);
  CHECK(eventio.result.local.trigger.triggered);

  EventRecord untriggered = full_record(1, 1, false);
  obdeect::camera::run::release_unwritten(untriggered.result, true);
  CHECK(untriggered.result.samples.empty() && untriggered.result.local.trigger.pixel_fired.empty());
  CHECK(untriggered.result.read && untriggered.result.readout_start == 5.0);
  CHECK(untriggered.result.pe_list && untriggered.result.pe_pixel.size() == 2U);

  EventRecord nothing = full_record(1, 1, true);
  obdeect::camera::run::release_unwritten(nothing.result, false);
  CHECK(nothing.result.samples.empty() && nothing.result.local.trigger.pixel_fired.empty());
  CHECK(!nothing.result.pe_list && nothing.result.pe_pixel.empty() &&
        nothing.result.pe_time.empty());
  CHECK(nothing.result.local.trigger.triggered && nothing.result.read);
}

using Metadata = obdeect::camera::run::Metadata;

Metadata shower_record() {
  return {{"primary_id", std::int64_t{14}},
          {"energy_gev", 2.5},
          {"zenith_rad", 0.3},
          {"azimuth_rad", 0.5},
          {"array_rotation_rad", 0.0},
          {"first_interaction_m", 9000.0},
          {"core_x_m", std::vector<double>{3.0, 5.0, -2.0}},
          {"core_y_m", std::vector<double>{4.0, 6.0, 8.0}}};
}

EventRecord reuse_record(std::uint32_t reuse) {
  EventRecord r = record_with(0.0, 0.0);
  r.reuse = reuse;
  return r;
}

// The core of an array event is the core at its reuse index with the sign of the hessio frame
// (-TELOFF); an index without a core is an error that names the key and the number of cores.
void test_mc_truth_core_of_the_reuse() {
  const std::map<std::uint32_t, Metadata> events{{7U, shower_record()}};
  const double expected_x[] = {-3.0, -5.0, 2.0};
  const double expected_y[] = {-4.0, -6.0, -8.0};
  for (std::uint32_t reuse = 0; reuse < 3; ++reuse) {
    const std::vector<EventRecord> records{reuse_record(reuse)};
    const auto truth = mc_truth(7, records, {0}, events);
    CHECK(truth.has_value());
    CHECK(truth->shower.core_x_m == expected_x[reuse]);
    CHECK(truth->shower.core_y_m == expected_y[reuse]);
  }
  const std::vector<EventRecord> beyond{reuse_record(3)};
  CHECK(throws_with([&] { mc_truth(7, beyond, {0}, events); },
                    "event 7: array index 3 has no core_x_m (the record has 3)"));
  // One list per key: the y list has two cores, so index 2 exists for x only.
  Metadata short_y = shower_record();
  short_y["core_y_m"] = std::vector<double>{4.0, 6.0};
  const std::map<std::uint32_t, Metadata> uneven{{7U, short_y}};
  const std::vector<EventRecord> second{reuse_record(1)};
  CHECK(mc_truth(7, second, {0}, uneven)->shower.core_y_m == -6.0);
  const std::vector<EventRecord> third{reuse_record(2)};
  CHECK(throws_with([&] { mc_truth(7, third, {0}, uneven); },
                    "event 7: array index 2 has no core_y_m (the record has 2)"));
  // A core that is not a list is an error.
  Metadata scalar = shower_record();
  scalar["core_x_m"] = 3.0;
  const std::map<std::uint32_t, Metadata> bad{{7U, scalar}};
  CHECK(throws_with([&] { mc_truth(7, second, {0}, bad); }, "core_x_m must be a list"));
}

// The azimuth is north to east (hessio: 180 deg - (azimuth - array rotation), in [0, 2 pi));
// a record without array_rotation_rad is read with rotation 0; an event without a record has no
// MC truth; a missing shower value is an error naming it.
void test_mc_truth_azimuth_and_record_keys() {
  const double pi = std::numbers::pi;
  const double cases[][3] = {{0.5, 0.0, pi - 0.5},
                             {0.5, 0.5, pi},
                             {-0.0753, -0.0753, pi},
                             {0.5, 1.0, pi + 0.5},
                             {-4.0, 0.0, pi + 4.0}};
  const std::vector<EventRecord> one{reuse_record(0)};
  for (const auto &c : cases) {
    Metadata record = shower_record();
    record["azimuth_rad"] = c[0];
    record["array_rotation_rad"] = c[1];
    const auto truth = mc_truth(7, one, {0}, {{7U, record}});
    const double azimuth = truth->shower.azimuth_rad;
    CHECK(azimuth >= 0.0 && azimuth < 2.0 * pi);
    CHECK_NEAR(azimuth, std::fmod(c[2], 2.0 * pi), 1e-12);
  }
  Metadata without_rotation = shower_record();
  without_rotation.erase("array_rotation_rad");
  CHECK_NEAR(mc_truth(7, one, {0}, {{7U, without_rotation}})->shower.azimuth_rad, pi - 0.5, 1e-12);
  CHECK(!mc_truth(3, one, {0}, {{7U, shower_record()}}).has_value());
  for (const char *key : {"primary_id", "energy_gev", "zenith_rad", "azimuth_rad", "core_x_m",
                          "core_y_m"}) {
    Metadata record = shower_record();
    record.erase(key);
    CHECK(
        throws_with([&] { mc_truth(7, one, {0}, {{7U, record}}); }, "missing " + std::string(key)));
  }
}

// The MC run header is written once, and only when every event record has its shower energy.
void test_mc_run_header_needs_every_shower_energy() {
  const auto written = [](const std::map<std::uint32_t, Metadata> &events) {
    std::ostringstream out;
    obdeect::camera::run::write_mc_run_header(out, events);
    return !out.str().empty();
  };
  CHECK(!written({}));
  CHECK(!written({{1U, {}}}));
  CHECK(!written({{1U, {{"energy_gev", 2.0}}}, {2U, {}}}));
  CHECK(written({{1U, {{"energy_gev", 2.0}}}, {2U, {{"energy_gev", 0.5}}}}));
  // One reuse factor for all showers.
  CHECK(throws_with(
      [&] {
        std::ostringstream out;
        obdeect::camera::run::write_mc_run_header(
            out, {{1U, {{"energy_gev", 2.0}, {"core_x_m", std::vector<double>{1.0, 2.0}}}},
                  {2U, {{"energy_gev", 2.0}, {"core_x_m", std::vector<double>{1.0}}}}});
      },
      "different numbers of core positions"));
}

// The text of the metadata values (--metadata) and the telescope ids of its sections.
void test_history_values_and_telescope_ids() {
  using obdeect::camera::run::history_telescope_id;
  using obdeect::camera::run::history_text;
  namespace json = obdeect::stream::json;
  const auto text = [](const char *literal) { return history_text(json::Parser::parse(literal)); };
  CHECK(text("\"A\"") == "A");
  CHECK(text("true") == "true");
  CHECK(text("false") == "false");
  CHECK(text("1.5") == "1.5");
  CHECK(text("0.1") == "0.1");
  CHECK(text("-9007199254740993") == "-9007199254740993"); // integers keep every digit
  CHECK(text("123456789012345678") == "123456789012345678");
  CHECK(std::stod(text("1e16")) == 1e16); // other numbers read back to the same value
  CHECK(std::stod(text("1.5e300")) == 1.5e300);
  CHECK(std::stod(text("-0.0")) == 0.0);
  CHECK(throws_with([&] { (void)text("[1]"); }, "must be a string, number or boolean"));

  CHECK(history_telescope_id("0") == 0U);
  CHECK(history_telescope_id("1") == 1U);
  CHECK(history_telescope_id("01") == 1U);
  CHECK(history_telescope_id("1000") == 1000U);
  CHECK(history_telescope_id("32767") == 32767U);
  for (const char *key : {"", " 5", "5 ", "+5", "-1", "1_0", "x", "\xd9\xa3"}) {
    CHECK(throws_with([&] { (void)history_telescope_id(key); }, "is not an integer"));
  }
  for (const char *key : {"32768", "4294967295", "99999999999999999999"}) {
    CHECK(throws_with([&] { (void)history_telescope_id(key); }, "outside 0 to 32767"));
  }
}

} // namespace

int main() {
  return run_checks([&] {
    test_mc_truth_photons();
    test_mc_truth_partial_keys();
    test_mc_truth_without_first_interaction();
    test_release_unwritten();
    test_mc_truth_core_of_the_reuse();
    test_mc_truth_azimuth_and_record_keys();
    test_mc_run_header_needs_every_shower_energy();
    test_history_values_and_telescope_ids();
    CHECK(sim_telarray_event_number(3, 2) == 302U);
    CHECK(sim_telarray_event_number(1, 0) == 100U);
    CHECK(sim_telarray_event_number(1, 1) == 101U);
    CHECK(sim_telarray_event_number(0, 0) == 0U);
    CHECK(sim_telarray_event_number(0, 99) == 99U);
    // Largest identifier: 100 * 21474836 + 47 = 2^31 - 1.
    CHECK(sim_telarray_event_number(21474836U, 47U) == 2147483647U);
    CHECK(throws_with([] { sim_telarray_event_number(3, 100); }, "not below 100"));
    CHECK(throws_with([] { sim_telarray_event_number(7, 150); }, "not below 100"));
    CHECK(throws_with([] { sim_telarray_event_number(21474836U, 48U); }, "exceeds 2^31"));
  });
}
