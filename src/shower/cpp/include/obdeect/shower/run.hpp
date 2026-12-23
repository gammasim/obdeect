#pragma once

#include "obdeect/shower/sampling.hpp"
#include "obdeect/stream/stream.hpp"

#include <array>
#include <cmath>
#include <ostream>
#include <stdexcept>

namespace obdeect::shower {

struct ShowerStreamMetadata {
  std::string model_sha256;
  std::string atmosphere_sha256;
  std::string first_interaction_sha256;
  // Model provenance text and calibration status, recorded in the run record.
  std::string model_provenance;
  bool model_calibrated{false};
  // Height a.s.l. [m] of the first interaction of each event (same order as the events); the
  // camera EventIO writer reads it as `first_interaction_m` (MC truth).
  std::vector<double> first_interaction_m;
};

template <class Sample>
void write_run(std::ostream &out, const std::vector<ShowerSamplingInput> &events,
               const std::vector<TelescopeTarget> &telescopes, const ShowerStreamMetadata &inputs,
               Sample sample, std::size_t chunk_rows = obdeect::stream::max_chunk_rows) {
  using namespace obdeect::stream;
  if (events.empty() || telescopes.empty() || chunk_rows == 0 || chunk_rows > max_chunk_rows) {
    throw std::invalid_argument("a shower run needs events, telescopes and a valid chunk size");
  }
  if (inputs.first_interaction_m.size() != events.size()) {
    throw std::invalid_argument("a shower run needs one first-interaction height per event");
  }
  const auto &first = events.front();
  std::vector<double> tx, ty, tz, tr;
  for (const auto &target : telescopes) {
    if (target.telescope_id != tx.size() + 1)
      throw std::invalid_argument("telescope IDs must be consecutive from one");
    tx.push_back(target.centre_m.x);
    ty.push_back(target.centre_m.y);
    tz.push_back(target.centre_m.z);
    tr.push_back(target.radius_m);
  }
  Writer writer(out, "obdeect-shower");
  writer.write_metadata(
      RecordType::run,
      {{"run_number", std::int64_t{1}},
       {"observation_level_m", first.observation_level_m},
       {"n_telescopes", static_cast<std::int64_t>(telescopes.size())},
       {"telescope_x_m", tx},
       {"telescope_y_m", ty},
       {"telescope_z_m", tz},
       {"telescope_r_m", tr},
       {"wavelength_min_nm", first.wavelength_min_nm},
       {"wavelength_max_nm", first.wavelength_max_nm},
       {"refraction_applied", std::int64_t{0}},
       {"curvature_applied", std::int64_t{0}},
       {"seed", std::to_string(first.seed)},
       {"shower_model_sha256", inputs.model_sha256},
       {"shower_model_calibrated", std::int64_t{inputs.model_calibrated ? 1 : 0}},
       {"shower_model_provenance", inputs.model_provenance},
       {"atmosphere_profile_sha256", inputs.atmosphere_sha256},
       {"first_interaction_distribution_sha256", inputs.first_interaction_sha256}});
  // As with obdeect sources, the absence of an efficiency status leaves all
  // factors pending. Propagation writes the first status after its effects.
  constexpr std::array columns{Column::x,  Column::y, Column::z,   Column::cx, Column::cy,
                               Column::cz, Column::t, Column::zem, Column::w,  Column::wavelength};
  constexpr auto mask = [columns] {
    std::uint32_t bits = 0;
    for (const auto col : columns)
      bits |= column_bit(col);
    return bits;
  }();
  PhotonChunk chunk;
  chunk.frame = Frame::sky;
  for (std::size_t event_index = 0; event_index < events.size(); ++event_index) {
    const auto &event = events[event_index];
    writer.write_metadata(RecordType::event,
                          {{"event_number", static_cast<std::int64_t>(event.event_id)},
                           {"primary_id", std::int64_t{1}},
                           {"energy_gev", event.primary_energy_mev / 1000.},
                           {"zenith_rad", std::acos(-event.shower_axis.z)},
                           {"azimuth_rad", std::atan2(event.shower_axis.y, event.shower_axis.x)},
                           {"first_interaction_m", inputs.first_interaction_m[event_index]},
                           {"first_interaction_slant_depth_g_cm2", event.first_interaction_g_cm2},
                           {"core_x_m", std::vector<double>{event.core_x_m}},
                           {"core_y_m", std::vector<double>{event.core_y_m}},
                           {"time_offset_ns", std::vector<double>{event.front_time_ns}}});
    for (const auto &target : telescopes) {
      const auto id = static_cast<std::int64_t>(target.telescope_id);
      writer.write_metadata(RecordType::telescope,
                            {{"telescope_id", id},
                             {"frame", static_cast<std::int64_t>(Frame::sky)},
                             {"x_m", target.centre_m.x},
                             {"y_m", target.centre_m.y},
                             {"z_m", target.centre_m.z},
                             {"r_m", target.radius_m}});
      chunk.telescope_id = target.telescope_id;
      chunk.first_index = 0;
      chunk.resize(chunk_rows, mask);
      std::size_t row = 0;
      double weight = 0.;
      sample(event, target, [&](const CherenkovPhoton &photon) {
        const auto &p = photon.position_m;
        const auto &d = photon.direction;
        const std::array values{p.x,
                                p.y,
                                p.z,
                                d.x,
                                d.y,
                                d.z,
                                photon.emission_time_ns,
                                p.z + event.observation_level_m,
                                photon.weight_photons,
                                photon.wavelength_nm};
        for (std::size_t i = 0; i < columns.size(); ++i)
          chunk[columns[i]][row] = static_cast<float>(values[i]);
        weight += chunk[Column::w][row];
        if (++row == chunk_rows) {
          writer.write_chunk(chunk);
          chunk.first_index += row;
          row = 0;
        }
      });
      if (row != 0) {
        chunk.truncate(row);
        writer.write_chunk(chunk);
      }
      writer.write_metadata(RecordType::telescope_end, {{"telescope_id", id}, {"photons", weight}});
    }
    writer.write_metadata(RecordType::event_end, {});
  }
  writer.write_metadata(RecordType::run_end, {});
  writer.finish();
}

} // namespace obdeect::shower
