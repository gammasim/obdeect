#include "obdeect/propagation/satellite_scattering.hpp"
#include "obdeect/propagation/satellite_transport.hpp"
#include "obdeect/stream/random.hpp"

#include "check.hpp"

#include <array>
#include <cmath>

namespace {

using obdeect::propagation::ScatteringTable;
using obdeect::propagation::satellite::for_each_curved_segment_sample;
using obdeect::propagation::satellite::polarized_rayleigh_phase;
using obdeect::propagation::satellite::ReceiverSphere;
using obdeect::propagation::satellite::SatellitePrimary;
using obdeect::propagation::satellite::scatter_satellite;
using obdeect::propagation::satellite::Vec3;

constexpr double earth_a = obdeect::propagation::satellite::wgs84_a_m;

ScatteringTable molecular_table() {
  return ScatteringTable("400 0.1 0.30 0.05 0.9 0.5\n"
                         "400 10 0.08 0.01 0.9 0.5\n"
                         "400 100 0.001 0.0 0.9 0.5\n");
}

ReceiverSphere receiver_sphere(Vec3 centre, double radius) {
  return {centre, {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, radius};
}

void test_shell_clipped_constant_integral() {
  constexpr double earth_radius = 6.4e6;
  // Horizontal chord at 1 km above the reference sphere; only the 0.5--1.5 km shell is counted.
  const std::array<double, 2> shell{500.0, 1500.0};
  const Vec3 start{0.0, 0.0, earth_radius + 1000.0};
  const Vec3 direction{1.0, 0.0, 0.0};
  constexpr double length = 3000.0;
  double integral = 0.0;
  std::size_t samples = 0;
  for_each_curved_segment_sample(start, direction, length, earth_radius, shell,
                                 [&](const auto &sample) {
                                   integral += sample.quadrature_ds_m;
                                   ++samples;
                                 });
  CHECK(samples == 8);
  CHECK_NEAR(integral, length, 1e-10);
}

void test_shell_crossings_and_inner_clip() {
  constexpr double earth_radius = 6.4e6;
  // Vertical downward path from 3 km to -1 km; retain only heights 0.5--2.5 km.
  const std::array<double, 3> shell{500.0, 1500.0, 2500.0};
  const Vec3 start{0.0, 0.0, earth_radius + 3000.0};
  const Vec3 direction{0.0, 0.0, -1.0};
  double integral = 0.0;
  double min_h = 1e9, max_h = -1e9;
  for_each_curved_segment_sample(start, direction, 4000.0, earth_radius, shell,
                                 [&](const auto &sample) {
                                   integral += sample.quadrature_ds_m;
                                   min_h = std::min(min_h, sample.altitude_m);
                                   max_h = std::max(max_h, sample.altitude_m);
                                 });
  CHECK_NEAR(integral, 2000.0, 1e-9);
  CHECK(min_h > 500.0);
  CHECK(max_h < 2500.0);
}

void test_shell_crossings_on_both_sides_of_tangent() {
  constexpr double impact = earth_a + 1000.0;
  constexpr double outer = earth_a + 3000.0;
  constexpr double inner = earth_a + 2000.0;
  constexpr std::array heights{inner - earth_a, outer - earth_a};
  double integral = 0.0;
  for_each_curved_segment_sample({impact, -200000.0, 0.0}, {0.0, 1.0, 0.0}, 400000.0, earth_a,
                                 heights,
                                 [&](const auto &sample) { integral += sample.quadrature_ds_m; });
  const double expected =
      2 * (std::sqrt(outer * outer - impact * impact) - std::sqrt(inner * inner - impact * impact));
  CHECK_NEAR(integral, expected, 1e-8);
}

void test_polarized_phase() {
  const Vec3 k{0.0, 0.0, 1.0};
  const Vec3 e{1.0, 0.0, 0.0};
  const Vec3 q_parallel{1.0, 0.0, 0.0};
  const Vec3 q_orthogonal{0.0, 1.0, 0.0};
  CHECK_NEAR(polarized_rayleigh_phase(k, q_parallel, e), 0.0, 1e-15);
  const double peak = 3.0 / (8.0 * std::numbers::pi);
  CHECK_NEAR(polarized_rayleigh_phase(k, q_orthogonal, e), peak, 1e-15);
  CHECK_NEAR(polarized_rayleigh_phase(k, q_orthogonal, {-1.0, 0.0, 0.0}), peak, 1e-15);

  // Integrate over outgoing solid angle using Gauss-Legendre in cos(theta) and a uniform
  // midpoint rule in azimuth. The normalized phase integrates to one.
  double integral = 0.0;
  constexpr int azimuth_bins = 4096;
  for (std::size_t i = 0; i < obdeect::propagation::detail::gauss_points; ++i) {
    const double mu = obdeect::propagation::detail::gauss_nodes[i];
    const double radial = std::sqrt(1.0 - mu * mu);
    for (int j = 0; j < azimuth_bins; ++j) {
      const double phi = 2.0 * std::numbers::pi * (static_cast<double>(j) + 0.5) / azimuth_bins;
      const Vec3 q{radial * std::cos(phi), radial * std::sin(phi), mu};
      integral += obdeect::propagation::detail::gauss_weights[i] *
                  (2.0 * std::numbers::pi / azimuth_bins) * polarized_rayleigh_phase(k, q, e);
    }
  }
  CHECK_NEAR(integral, 1.0, 1e-12);
}

void test_radial_extinction_includes_both_table_components() {
  const auto table = molecular_table();
  const double entry_height = 100000.0;
  const double scatter_height = 50000.0;
  const double receiver_height = 20000.0;
  const auto depth = [&](double from, double to) {
    return obdeect::propagation::satellite::optical_depth(table, 400.0, {earth_a + from, 0.0, 0.0},
                                                          {-1, 0, 0}, from - to, earth_a);
  };
  const auto vertical = [&](double h) {
    const auto state = table.state(400.0, h);
    return state.tau_mol + state.tau_aer;
  };
  CHECK_NEAR(depth(entry_height, scatter_height), vertical(scatter_height) - vertical(entry_height),
             1e-12);
  CHECK_NEAR(depth(scatter_height, receiver_height),
             vertical(receiver_height) - vertical(scatter_height), 1e-12);
}

void test_complete_transport_and_phase_weight_ratio() {
  const auto table = molecular_table();
  const ReceiverSphere receiver = receiver_sphere({earth_a + 10000.0, 50000.0, 10000.0}, 100.0);
  const Vec3 k{0.0, 1.0, 0.0};
  const Vec3 polarization{0.0, 0.0, 1.0};
  const SatellitePrimary unpolarized{.origin = {earth_a + 10000.0, 0.0, 0.0},
                                     .direction = k,
                                     .emission_time_ns = 12.0,
                                     .weight = 3.0,
                                     .wavelength_nm = 400.0,
                                     .polarization = std::nullopt};
  const SatellitePrimary polarized{.origin = unpolarized.origin,
                                   .direction = k,
                                   .emission_time_ns = 12.0,
                                   .weight = 3.0,
                                   .wavelength_nm = 400.0,
                                   .polarization = polarization};
  const obdeect::stream::DrawKey key{0x12345678, 17, 4, 2, 99, 0};
  std::vector<std::array<double, 11>> averaged, linear;
  const auto capture = [](auto &out) { return [&out](const auto &row) { out.push_back(row); }; };
  scatter_satellite(unpolarized, receiver, table, earth_a, 512, key, nullptr, {},
                    capture(averaged));
  scatter_satellite(polarized, receiver, table, earth_a, 512, key, nullptr, {}, capture(linear));
  CHECK(!averaged.empty());
  CHECK(linear.size() == averaged.size());
  for (std::size_t i = 0; i < averaged.size(); ++i) {
    const auto &a = averaged[i];
    const auto &p = linear[i];
    CHECK(a[8] > 0.0);
    CHECK(p[8] >= 0.0);
    for (std::size_t column = 0; column < 8; ++column) {
      CHECK_NEAR(p[column], a[column], 1e-12);
    }
    CHECK_NEAR(p[9], a[9], 0.0);
    const Vec3 q{a[3], a[4], a[5]};
    const double expected_ratio =
        polarized_rayleigh_phase(k, q, polarization) /
        obdeect::propagation::rayleigh_phase(obdeect::propagation::satellite::dot(k, q), 0.0);
    CHECK_NEAR(p[8] / a[8], expected_ratio, 1e-12);
    const double hit_radius = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
    CHECK(hit_radius <= receiver.radius_m + 1e-8);
    CHECK(a[6] > unpolarized.emission_time_ns);
    CHECK(a[7] > table.min_altitude_m());
    CHECK(a[10] > 0.0); // outgoing path length
  }
}

void test_wgs84_occulted_outgoing_leg() {
  const auto table = molecular_table();
  const SatellitePrimary primary{.origin = {earth_a + 10000.0, 0.0, 0.0},
                                 .direction = {0.0, 1.0, 0.0},
                                 .emission_time_ns = 0.0,
                                 .weight = 1.0,
                                 .wavelength_nm = 400.0,
                                 .polarization = std::nullopt};
  const double incoming_entry =
      obdeect::propagation::satellite::ellipsoid_entry(primary.origin, {-1.0, 0.0, 0.0});
  CHECK_NEAR(incoming_entry, 10000.0, 1e-8);
  CHECK(std::isinf(
      obdeect::propagation::satellite::ellipsoid_entry(primary.origin, {1.0, 0.0, 0.0})));
  // This receiver is on the far side of Earth. Every source-to-receiver leg crosses the WGS84
  // ellipsoid, so the transport must reject all candidate scattered rays.
  const ReceiverSphere far_side = receiver_sphere({-earth_a - 10000.0, 50000.0, 0.0}, 100.0);
  const obdeect::stream::DrawKey key{123, 19, 0, 0, 0, 0};
  std::size_t emitted = 0;
  scatter_satellite(primary, far_side, table, earth_a, 512, key, nullptr, {},
                    [&](const auto &) { ++emitted; });
  CHECK(emitted == 0);
}

} // namespace

int main() {
  return run_checks([] {
    test_shell_clipped_constant_integral();
    test_shell_crossings_and_inner_clip();
    test_shell_crossings_on_both_sides_of_tangent();
    test_polarized_phase();
    test_radial_extinction_includes_both_table_components();
    test_complete_transport_and_phase_weight_ratio();
    test_wgs84_occulted_outgoing_leg();
  });
}
