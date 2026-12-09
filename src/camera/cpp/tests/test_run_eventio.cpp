#include "check.hpp"

#include "obdeect/camera/run_eventio.hpp"

#include <cstdint>
#include <limits>
#include <map>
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

} // namespace

int main() {
  return run_checks([&] {
    test_mc_truth_photons();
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
