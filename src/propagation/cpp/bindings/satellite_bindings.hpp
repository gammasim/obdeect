#pragma once

#include <nanobind/stl/array.h>
#include <nanobind/stl/optional.h>

#include "extinction_bindings.hpp"
#include "obdeect/propagation/satellite_transport.hpp"

inline void bind_satellite_scattering(nanobind::module_ &module) {
  namespace satellite = obdeect::propagation::satellite;
  namespace stream = obdeect::stream;
  namespace nb = nanobind;
  using obdeect_propagation_bindings::FloatArray;
  using obdeect_propagation_bindings::to_numpy;
  using Triplet = std::array<double, 3>;

  module.def(
      "satellite_scatter",
      [](FloatArray cx, FloatArray cy, FloatArray cz, FloatArray time, FloatArray weight,
         FloatArray wavelength, const obdeect::propagation::ScatteringTable &table,
         const Triplet &origin, const std::optional<Triplet> &polarization, const Triplet &centre,
         const std::array<Triplet, 3> &local_axes, double receiver_radius, double earth_radius,
         std::uint64_t seed, std::uint32_t event, std::uint32_t telescope, std::uint64_t first,
         std::uint32_t points, const obdeect::propagation::AtmosphereProfile *air_profile) {
        const auto vec = [](const Triplet &a) { return satellite::Vec3{a[0], a[1], a[2]}; };
        const std::size_t size = cx.size();
        if (points < 1 || points > 1024 || size > stream::max_chunk_rows / points ||
            cy.size() != size || cz.size() != size || time.size() != size ||
            weight.size() != size || wavelength.size() != size) {
          throw std::invalid_argument("invalid satellite scatter batch dimensions");
        }
        if (polarization && table.rayleigh_gamma() != 0) {
          throw std::invalid_argument(
              "polarized scattering requires zero molecular depolarization");
        }
        const satellite::ReceiverSphere receiver{
            vec(centre),
            {vec(local_axes[0]), vec(local_axes[1]), vec(local_axes[2])},
            receiver_radius};
        constexpr std::array names{"x", "y",   "z", "cx",         "cy",  "cz",
                                   "t", "zem", "w", "wavelength", "path"};
        std::array<std::vector<float>, names.size()> columns;
        for (auto &column : columns) {
          column.reserve(size * points);
        }
        std::vector<double> air_heights;
        if (air_profile) {
          for (const double height : air_profile->table_altitude_cm()) {
            air_heights.push_back(height / 100.0);
          }
          // Integrate the profile's documented constant extrapolation below its bottom node.
          const double lower = satellite::wgs84_b_m - earth_radius;
          if (lower < air_heights.front()) {
            air_heights.insert(air_heights.begin(), lower);
          }
        }
        {
          nb::gil_scoped_release release;
          for (std::size_t i = 0; i < size; ++i) {
            const satellite::Vec3 direction{cx.data()[i], cy.data()[i], cz.data()[i]};
            const double lambda = wavelength.data()[i];
            if (!(lambda >= table.first_wavelength_nm() && lambda <= table.last_wavelength_nm())) {
              throw std::invalid_argument("satellite wavelength lies outside the scattering table");
            }
            const satellite::SatellitePrimary primary{
                vec(origin),    (1.0 / satellite::norm(direction)) * direction,
                time.data()[i], weight.data()[i],
                lambda,         polarization ? std::optional{vec(*polarization)} : std::nullopt};
            const stream::DrawKey key{seed,      stream::stage_atmosphere,
                                      event,     telescope,
                                      first + i, obdeect::propagation::stream_satellite_scattering};
            satellite::scatter_satellite(primary, receiver, table, earth_radius, points, key,
                                         air_profile, air_heights, [&](const auto &row) {
                                           for (std::size_t col = 0; col < row.size(); ++col) {
                                             columns[col].push_back(static_cast<float>(row[col]));
                                           }
                                         });
          }
        }
        nb::dict result;
        for (std::size_t col = 0; col < names.size(); ++col) {
          result[names[col]] = to_numpy(std::move(columns[col]));
        }
        return result;
      },
      nb::arg("cx"), nb::arg("cy"), nb::arg("cz"), nb::arg("time"), nb::arg("weight"),
      nb::arg("wavelength"), nb::arg("table"), nb::arg("origin"), nb::arg("polarization").none(),
      nb::arg("centre"), nb::arg("local_axes"), nb::arg("receiver_radius"), nb::arg("earth_radius"),
      nb::arg("seed"), nb::arg("event"), nb::arg("telescope"), nb::arg("first"), nb::arg("points"),
      nb::arg("air_profile").none());
}
