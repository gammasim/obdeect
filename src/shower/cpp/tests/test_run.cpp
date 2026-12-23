#include "check.hpp"
#include "obdeect/shower/run.hpp"

#include <sstream>

int main() {
  return run_checks([] {
    using namespace obdeect::shower;
    using namespace obdeect::stream;
    ShowerSamplingInput event{};
    event.event_id = 7;
    event.observation_level_m = 2156.;
    event.wavelength_min_nm = 300.;
    event.wavelength_max_nm = 600.;
    event.shower_axis = {0., 0., -1.};
    event.first_interaction_g_cm2 = 30.;
    event.primary_energy_mev = 1.e6;
    TelescopeTarget target{};
    target.telescope_id = 1;
    target.radius_m = 12.;
    const auto sample = [](const auto &, const auto &, auto emit) {
      for (const double weight : {2., 3., 4.})
        emit(CherenkovPhoton{.position_m = {0., 0., 100.},
                             .direction = {0., 0., -1.},
                             .emission_time_ns = -333.,
                             .wavelength_nm = 400.,
                             .weight_photons = weight});
    };

    std::stringstream buffer;
    write_run(buffer, {event}, {target},
              {"model", "atmosphere", "", "provenance text", false, {9000.}}, sample, 2);
    Reader reader(buffer);
    Record record;
    std::size_t rows = 0;
    while (reader.next(record)) {
      if (record.type == RecordType::run) {
        CHECK(!record.metadata.contains("ground_representation"));
        CHECK(std::get<std::int64_t>(record.metadata.at("shower_model_calibrated")) == 0);
        CHECK(std::get<std::string>(record.metadata.at("shower_model_provenance")) ==
              "provenance text");
      }
      if (record.type == RecordType::event) {
        // The keys the camera EventIO writer needs for the MC truth.
        for (const char *key : {"primary_id", "energy_gev", "zenith_rad", "azimuth_rad",
                                "first_interaction_m", "core_x_m", "core_y_m"})
          CHECK(record.metadata.contains(key));
        CHECK(std::get<double>(record.metadata.at("first_interaction_m")) == 9000.);
      }
      if (record.type == RecordType::photons) {
        const auto &chunk = record.chunk;
        CHECK(chunk.frame == Frame::sky);
        CHECK(chunk.first_index == rows);
        CHECK(chunk[Column::zem].front() == 2256.);
        rows += chunk.rows();
      }
    }
    CHECK(rows == 3);
    bool rejected = false;
    try {
      std::stringstream other;
      write_run(other, {event}, {target}, {"model", "atmosphere", "", "", false, {}}, sample, 2);
    } catch (const std::invalid_argument &) {
      rejected = true;
    }
    CHECK(rejected);
  });
}
