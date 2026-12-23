#include <nanobind/nanobind.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include "obdeect/shower/run.hpp"
#include "obdeect/stream/constants.hpp"
#include "obdeect/stream/random.hpp"
#include "obdeect/stream/stages.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <optional>
#include <string>
#include <vector>

namespace nb = nanobind;

namespace {

using namespace obdeect::shower;
using obdeect::propagation::AtmosphereProfile;

void write_run_py(const nb::dict &config, const std::string &path) {
  using obdeect::stream::pi;
  const auto wl = nb::cast<std::array<double, 2>>(config["wavelength_nm"]);
  const auto seed = nb::cast<std::uint64_t>(config["seed"]);
  const auto observation_level = nb::cast<double>(config["observation_level_m"]);
  const auto depths = nb::cast<std::vector<double>>(config["first_interaction_values"]);
  const auto sampling = nb::cast<nb::dict>(config["sampling"]);
  const auto model = nb::cast<nb::dict>(config["model"]);
  const auto thresholds = nb::cast<std::vector<double>>(model["energy_thresholds_mev"]);
  std::vector<LateralXCdf::Point> points;
  for (const auto &point : nb::cast<std::vector<std::array<double, 2>>>(model["lateral_x_points"]))
    points.push_back({point[0], point[1]});

  const auto depth_strata = nb::cast<std::size_t>(sampling["depth_strata"]);
  const auto candidates = nb::cast<std::size_t>(sampling["candidates_per_band_stratum"]);
  const auto margin = nb::cast<double>(sampling["refraction_margin_rad"]);
  const auto minimum_axis_cosine = nb::cast<double>(sampling["minimum_axis_cosine"]);
  const auto angular_cutoff = nb::cast<double>(model["angular_log10_u_min"]);
  const auto atmosphere = nb::cast<std::string>(config["atmosphere"]);

  std::vector<TelescopeTarget> targets;
  for (const auto &telescope : nb::cast<std::vector<nb::dict>>(config["telescopes"])) {
    const auto centre = nb::cast<std::array<double, 3>>(telescope["centre_m"]);
    TelescopeTarget target{};
    target.centre_m = {centre[0], centre[1], centre[2]};
    target.telescope_id = nb::cast<std::uint32_t>(telescope["id"]);
    target.radius_m = nb::cast<double>(telescope["radius_m"]);
    targets.push_back(target);
  }

  std::vector<ShowerSamplingInput> events;
  for (const auto &event : nb::cast<std::vector<nb::dict>>(config["events"])) {
    ShowerSamplingInput input{};
    input.primary_energy_mev = nb::cast<double>(event["energy_gev"]) * 1000.;
    input.observation_level_m = observation_level;
    const auto core = nb::cast<std::array<double, 2>>(event["core_xy_m"]);
    input.core_x_m = core[0];
    input.core_y_m = core[1];
    const auto theta = nb::cast<double>(event["zenith_deg"]) * pi / 180.;
    const auto phi = nb::cast<double>(event["azimuth_deg"]) * pi / 180.;
    input.shower_axis = {std::sin(theta) * std::cos(phi), std::sin(theta) * std::sin(phi),
                         -std::cos(theta)};
    input.event_id = nb::cast<std::uint32_t>(event["id"]);
    input.seed = seed;
    input.wavelength_min_nm = wl[0];
    input.wavelength_max_nm = wl[1];
    input.depth_strata = depth_strata;
    input.candidates_per_band_stratum = candidates;
    input.refraction_margin_rad = margin;
    input.minimum_axis_cosine = minimum_axis_cosine;
    input.angular_min_log10_u = angular_cutoff;
    if (event.contains("first_interaction_g_cm2")) {
      input.first_interaction_g_cm2 = nb::cast<double>(event["first_interaction_g_cm2"]);
    } else {
      if (depths.empty())
        throw std::invalid_argument("missing empirical first-interaction depths");
      const double draw = obdeect::stream::uniform4(
          {seed, obdeect::stream::stage_shower, input.event_id, 0, 0, 65535})[0];
      const auto index = std::min(
          static_cast<std::size_t>(draw * static_cast<double>(depths.size())), depths.size() - 1);
      input.first_interaction_g_cm2 = depths[index];
    }
    events.push_back(input);
  }
  ShowerStreamMetadata metadata{nb::cast<std::string>(config["model_sha256"]),
                                nb::cast<std::string>(config["atmosphere_sha256"]),
                                nb::cast<std::string>(config["first_interaction_sha256"]),
                                nb::cast<std::string>(model["provenance"]),
                                nb::cast<bool>(model["calibrated"]),
                                {}};

  nb::gil_scoped_release release;
  const AtmosphereProfile profile(atmosphere);
  const LateralXCdf x_cdf(points);
  for (const auto &event : events)
    metadata.first_interaction_m.push_back(
        detail::altitude_for_slant_depth(event.first_interaction_g_cm2, event, profile));
  // Each cached band holds two angular tables of 4097 doubles. Keep large
  // configurations on the one-band-at-a-time path.
  constexpr std::size_t max_cached_bands = 1024;
  const bool reuse = targets.size() > 1 && !thresholds.empty() &&
                     depth_strata <= max_cached_bands / thresholds.size();
  const ShowerSamplingInput *cached_event = nullptr;
  std::optional<PreparedTargetedShower> prepared;
  const auto sample = [&](const auto &event, const auto &target, auto emit) {
    if (!reuse) {
      sample_targeted(event, profile, target, emit, thresholds, x_cdf);
      return;
    }
    // write_run emits all targets of a given event consecutively.
    if (cached_event != &event) {
      prepared.emplace(event, profile, thresholds);
      cached_event = &event;
    }
    prepared->sample(target, emit, x_cdf);
  };
  if (path == "-") {
    write_run(std::cout, events, targets, metadata, sample);
    std::cout.flush();
    if (!std::cout)
      throw std::runtime_error("writing shower stream to stdout failed");
  } else {
    std::ofstream out(path, std::ios::binary);
    if (!out)
      throw std::runtime_error("cannot open shower output " + path);
    write_run(out, events, targets, metadata, sample);
    out.close();
    if (!out)
      throw std::runtime_error("writing shower output " + path + " failed");
  }
}

} // namespace

NB_MODULE(_core, module) {
  module.def("write_run", &write_run_py, nb::arg("config"), nb::arg("path"));
}
