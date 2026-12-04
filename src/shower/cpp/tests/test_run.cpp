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
    write_run(buffer, {event}, {target}, {"model", "atmosphere", ""}, sample, 2);
    Reader reader(buffer);
    Record record;
    std::size_t rows = 0;
    while (reader.next(record)) {
      if (record.type == RecordType::run)
        CHECK(!record.metadata.contains("ground_representation"));
      if (record.type == RecordType::photons) {
        const auto &chunk = record.chunk;
        CHECK(chunk.frame == Frame::sky);
        CHECK(chunk.first_index == rows);
        CHECK(chunk[Column::zem].front() == 2256.);
        rows += chunk.rows();
      }
    }
    CHECK(rows == 3);
  });
}
