#include "check.hpp"
#include "stream_fixtures.hpp"

#include "obdeect/propagation/scattering.hpp"
#include "obdeect/propagation/streams.hpp"
#include "obdeect/propagation/timing.hpp"
#include "obdeect/propagation/transmission.hpp"
#include "obdeect/stream/profile.hpp"

#include "obdeect/stream/photons.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <initializer_list>
#include <limits>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {

using namespace obdeect_test;

using obdeect::stream::Column;

constexpr std::uint64_t seed = 20261107;
constexpr double lambda_nm = 355.0;

// Vertical beam, one telescope on the ground at horizontal distance D: the test geometry of
// the analytic integral and the step sum. Observation level obs_m, emission at h0_m.
constexpr double obs_m = 2000.0;
constexpr double h0_m = 50000.0;
constexpr double distance_m = 3000.0;
constexpr double radius_m = 12.5;

std::uint32_t mask_of(std::initializer_list<Column> columns) {
  std::uint32_t mask = 0;
  for (const Column c : columns) {
    mask |= obdeect::stream::column_bit(c);
  }
  return mask;
}

// Exponential molecular-only table as in the step-sum comparison: tau(h) = k exp(-h/scale),
// h in m a.s.l., nodes every 500 m from 1 to 60 km, wavelengths 354..356 nm.
std::string exponential_table_text(double k, double scale_m) {
  std::ostringstream text;
  text.precision(17);
  text << "# test table\n";
  for (int wl = 354; wl <= 356; ++wl) {
    for (int i = 0; i <= 118; ++i) {
      const double h_km = 1.0 + 0.5 * i;
      const double tau = k * std::exp(-h_km * 1000.0 / scale_m);
      text << wl << ' ' << h_km << ' ' << tau << " 0 1 0\n";
    }
  }
  return text.str();
}

// Site transmission table (obs 2000 m) shipped with the tests.
obdeect::propagation::TransmissionTable site_transmission() {
  return obdeect::propagation::TransmissionTable::from_file(
      std::string(OBDEECT_PROPAGATION_TEST_DATA_DIR) + "/atm_trans_2000_1_10_0_0_2000.dat", obs_m,
      obdeect::propagation::WavelengthInterpolation::floor);
}

// Geometry of the single-scattering (lidar) integral for a vertical primary: telescope centre
// height h_c [m a.s.l.] at horizontal distance distance_m, the primary's direction (upward from h0,
// or downward) and the altitude range [h_lo, h_hi] of the integral [m a.s.l.].
struct LidarGeometry {
  double h_c = obs_m;
  bool upward = false;
  double h_lo = obs_m + 1e-3; // the integrand is 0/0 exactly at the observation level
  double h_hi = h0_m;
};

// Expected scattered weight per metre of altitude for a vertical primary of weight 1 emitted at
// h0, without sampling (the lidar equation):
//   f(h) = exp(-D(h)) [beta_mol p_R(mu) + omega beta_aer p_HG(mu)] Omega(h) T(h),
// with beta the extinction-free scattering per metre from the table (finite difference of the
// vertical optical depths), mu the cosine of the scattering angle, Omega the solid angle of the
// sphere, T the transmission of the table from the point to the telescope centre, and D the
// optical depth between emission and point (tau(h0) - tau(h) upward, tau(h) - tau(h0) downward).
// The aim point is the sphere centre. Vertical primary: the path length per metre is 1.
double lidar_density(const obdeect::propagation::ScatteringTable &table,
                     const obdeect::propagation::TransmissionTable &tr, double lambda, double h0,
                     const LidarGeometry &g, double h, bool attenuate) {
  using obdeect::propagation::henyey_greenstein_phase;
  using obdeect::propagation::rayleigh_phase;
  const double dist = std::hypot(distance_m, h - g.h_c);
  // Cosine of the angle between the primary's direction (up or down) and the direction to the
  // telescope centre, which lies above the point for h < h_c.
  const double mu = (g.upward ? 1.0 : -1.0) * (g.h_c - h) / dist;
  const auto s = table.state<double>(lambda, h);
  const auto up = table.state<double>(lambda, h + 0.5);
  const auto down = table.state<double>(lambda, h - 0.5);
  const double beta_mol = down.tau_mol - up.tau_mol;
  const double beta_aer = down.tau_aer - up.tau_aer;
  const double phase =
      beta_mol * rayleigh_phase(mu) + s.ssa * beta_aer * henyey_greenstein_phase(mu, s.asymmetry);
  const double ratio = radius_m / dist;
  const double solid = 2.0 * std::numbers::pi * (1.0 - std::sqrt(1.0 - ratio * ratio));
  const double od =
      std::abs(tr.optical_depth<double>(lambda, h) - tr.optical_depth<double>(lambda, g.h_c));
  const double transmitted = std::exp(-od * dist / std::abs(h - g.h_c));
  double attenuation = 1.0;
  if (attenuate) {
    const auto top = table.state<double>(lambda, h0);
    const double depth = g.upward ? (top.tau_mol + top.tau_aer) - (s.tau_mol + s.tau_aer)
                                  : (s.tau_mol + s.tau_aer) - (top.tau_mol + top.tau_aer);
    attenuation = std::exp(-depth);
  }
  return phase * solid * transmitted * attenuation;
}

// Simpson's rule of f on [a, b] with n (even) intervals.
template <class F> double simpson(const F &f, double a, double b, int n) {
  const double step = (b - a) / n;
  double sum = f(a) + f(b);
  for (int i = 1; i < n; ++i) {
    sum += (i % 2 == 1 ? 4.0 : 2.0) * f(a + i * step);
  }
  return sum * step / 3.0;
}

// Analytic single-scattering yield of the vertical primary over the altitude range of g.
double lidar_yield(const obdeect::propagation::ScatteringTable &table,
                   const obdeect::propagation::TransmissionTable &tr, double lambda, double h0,
                   const LidarGeometry &g, bool attenuate) {
  const auto integrand = [&](double h) {
    return lidar_density(table, tr, lambda, h0, g, h, attenuate);
  };
  return simpson(integrand, g.h_lo, g.h_hi, 20000);
}

// Analytic single-scattering integral (no sampling) for one downward photon of weight 1 from
// altitude h0 down to the observation level, into one telescope sphere on the ground (h_c = the
// observation level). See lidar_density.
double analytic_yield(const obdeect::propagation::ScatteringTable &table,
                      const obdeect::propagation::TransmissionTable &tr, double lambda, double h0,
                      bool attenuate) {
  LidarGeometry g;
  g.h_hi = h0;
  return lidar_yield(table, tr, lambda, h0, g, attenuate);
}

// Expected yield as a sum over beam steps (density hscale = exp(-z/7500 m), emission per step
// nphot_per_cm * hscale * steplength; Rayleigh angular distribution (3/16 pi)(1 + cos^2) of
// the same density; the sphere is hit with the solid angle Omega of the sphere). The sum
// neglects the attenuation of the beam before the scattering point. Per-step sum, 1 m steps,
// with q0 = w (K/H) exp(-obs/H) photons per metre at the observation level.
double step_sum_yield(double k, double scale_m, const obdeect::propagation::TransmissionTable &tr,
                      double lambda) {
  using obdeect::propagation::rayleigh_phase;
  const double q0 = (k / scale_m) * std::exp(-obs_m / scale_m);
  const double ds = 1.0;
  double sum = 0.0;
  for (double z = 0.0; z < h0_m - obs_m; z += ds) {
    const double z_mid = z + 0.5 * ds;
    const double h = obs_m + z_mid;
    const double hscale = std::exp(-z_mid / scale_m); // exp(-z/7500 m)
    const double dist = std::hypot(distance_m, z_mid);
    const double mu = z_mid / dist;
    const double ratio = radius_m / dist;
    const double solid = 2.0 * std::numbers::pi * (1.0 - std::sqrt(1.0 - ratio * ratio));
    const double od = tr.optical_depth<double>(lambda, h) - tr.optical_depth<double>(lambda, obs_m);
    const double transmitted = std::exp(-od * dist / z_mid);
    sum += q0 * hscale * ds * rayleigh_phase(mu) * solid * transmitted;
  }
  return sum;
}

// Per-primary scattered weight towards telescope 1: one vertical primary of weight 1 at
// altitude h0 for each first_index in [0, n).
std::vector<double> per_primary_totals(const obdeect::propagation::ScatteringTable &table,
                                       const obdeect::propagation::TransmissionTable &tr,
                                       double lambda, std::size_t n, std::uint32_t n_points) {
  obdeect::propagation::ScatteringConfig config;
  config.enabled = true;
  config.points_per_photon = n_points;
  const std::vector<obdeect::propagation::ScatterTelescope> sphere = {
      {1, distance_m, 0.0, 0.0, radius_m}};
  std::vector<double> totals(n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    obdeect::stream::PhotonChunk chunk;
    chunk.frame = obdeect::stream::Frame::sky;
    chunk.first_index = i;
    chunk.resize(1, mask_of({Column::x, Column::y, Column::z, Column::cx, Column::cy, Column::t,
                             Column::w, Column::wavelength}));
    chunk[Column::z][0] = static_cast<float>(h0_m - obs_m);
    chunk[Column::w][0] = 1.0F;
    chunk[Column::wavelength][0] = static_cast<float>(lambda);
    std::vector<std::vector<obdeect::stream::PhotonChunk>> lists;
    obdeect::propagation::scatter_chunk(config, table, tr, sphere, chunk, seed, 1, i, lists);
    for (const auto &piece : lists.at(0)) {
      for (const float w : piece[Column::w]) {
        totals[i] += w;
      }
    }
  }
  return totals;
}

void test_phase_functions() {
  // Normalisation over 4 pi: 2 pi int_{-1}^{1} p(mu) dmu = 1 (midpoint rule, 200000 steps).
  const int n = 200000;
  double norm_r = 0.0, norm_hg = 0.0, mean_hg = 0.0, mean_r = 0.0;
  const double g = 0.6;
  for (int i = 0; i < n; ++i) {
    const double mu = -1.0 + (i + 0.5) * 2.0 / n;
    const double dmu = 2.0 / n;
    norm_r += 2.0 * std::numbers::pi * obdeect::propagation::rayleigh_phase(mu) * dmu;
    mean_r += 2.0 * std::numbers::pi * mu * obdeect::propagation::rayleigh_phase(mu) * dmu;
    const double hg = obdeect::propagation::henyey_greenstein_phase(mu, g);
    norm_hg += 2.0 * std::numbers::pi * hg * dmu;
    mean_hg += 2.0 * std::numbers::pi * mu * hg * dmu;
  }
  CHECK_NEAR(norm_r, 1.0, 1e-8);
  CHECK_NEAR(norm_hg, 1.0, 1e-6); // peaked forward: midpoint rule converges more slowly
  CHECK_NEAR(mean_r, 0.0, 1e-8);
  CHECK_NEAR(mean_hg, g, 1e-5);
  // Mean cosine of the mixed phase with only aerosol scattering equals g.
  CHECK_NEAR(obdeect::propagation::mixed_phase_with_aerosol<double>(
                 0.3, 0.0, 1.0, 1.0, 0.0, obdeect::propagation::henyey_greenstein_phase(0.3, g)),
             obdeect::propagation::henyey_greenstein_phase(0.3, g), 1e-15);
}

void test_zero_optical_depth() {
  const obdeect::propagation::ScatteringTable table(exponential_table_text(0.0, 7500.0));
  const obdeect::propagation::TransmissionTable tr = site_transmission();
  obdeect::propagation::ScatteringConfig config;
  config.enabled = true;
  config.points_per_photon = 8;
  const std::vector<obdeect::propagation::ScatterTelescope> sphere = {{1, 3000.0, 0.0, 0.0, 12.5}};
  obdeect::stream::PhotonChunk chunk;
  chunk.frame = obdeect::stream::Frame::sky;
  chunk.resize(4, mask_of({Column::x, Column::y, Column::z, Column::cx, Column::cy, Column::t,
                           Column::w, Column::wavelength}));
  for (std::size_t r = 0; r < 4; ++r) {
    chunk[Column::z][r] = 40000.0F;
    chunk[Column::w][r] = 1.0F;
    chunk[Column::wavelength][r] = 355.0F;
  }
  std::vector<std::vector<obdeect::stream::PhotonChunk>> lists;
  obdeect::propagation::scatter_chunk(config, table, tr, sphere, chunk, seed, 1, 0, lists);
  std::size_t rows = 0;
  for (const auto &piece : lists.at(0)) {
    rows += piece.rows();
  }
  CHECK(rows == 0);
  // Off by default: nothing is produced.
  obdeect::propagation::ScatteringConfig off;
  std::vector<std::vector<obdeect::stream::PhotonChunk>> none;
  obdeect::propagation::scatter_chunk(off, table, tr, sphere, chunk, seed, 1, 0, none);
  CHECK(none.empty());
}

// Analytic single-scattering integral against the Monte Carlo estimate (per-primary totals,
// standard error from their spread), for the exponential Rayleigh table, and against the
// step sum with the beam attenuation neglected.
void test_vertical_beam_against_integral_and_step_sum() {
  const double k = 0.02;
  const double scale = 7500.0;
  const obdeect::propagation::ScatteringTable table(exponential_table_text(k, scale));
  const obdeect::propagation::TransmissionTable tr = site_transmission();

  // Monte Carlo: 2000 primaries, 32 points each.
  const std::size_t n = 2000;
  const auto totals = per_primary_totals(table, tr, lambda_nm, n, 32);
  double mean = 0.0, var = 0.0;
  for (const double t : totals) {
    mean += t;
  }
  mean /= static_cast<double>(n);
  for (const double t : totals) {
    var += (t - mean) * (t - mean);
  }
  const double std_error = std::sqrt(var / static_cast<double>(n - 1) / static_cast<double>(n));

  const double with_attenuation = analytic_yield(table, tr, lambda_nm, h0_m, true);
  const double no_attenuation = analytic_yield(table, tr, lambda_nm, h0_m, false);
  const double step_sum = step_sum_yield(k, scale, tr, lambda_nm);
  std::fprintf(stderr,
               "vertical beam: MC %.6e +- %.2e, analytic %.6e, analytic w/o beam attenuation %.6e, "
               "step sum %.6e\n",
               mean, std_error, with_attenuation, no_attenuation, step_sum);
  CHECK(std::abs(mean - with_attenuation) <= 4.0 * std_error);
  // Step sum against the same integral without beam attenuation (1 m steps vs Simpson).
  CHECK(std::abs(step_sum - no_attenuation) <= 1e-3 * no_attenuation);
  // The step sum neglects the beam attenuation (here a few percent).
  CHECK(with_attenuation < no_attenuation);
}

// Example table (exponential atmosphere with molecular and aerosol scattering, g = 0.65). The
// segment discretisation error falls about as N_s^-2 (32 points: 3e-4 relative; 128: 1e-5).
void test_example_table_against_integral() {
  const obdeect::propagation::ScatteringTable table([] {
    std::ifstream file(std::string(OBDEECT_PROPAGATION_TEST_DATA_DIR) +
                       "/scattering_exponential.dat");
    std::ostringstream buffer;
    buffer << file.rdbuf();
    return buffer.str();
  }());
  const obdeect::propagation::TransmissionTable tr = site_transmission();
  const std::size_t n = 2000;
  const auto totals = per_primary_totals(table, tr, lambda_nm, n, 128);
  double mean = 0.0, var = 0.0;
  for (const double t : totals) {
    mean += t;
  }
  mean /= static_cast<double>(n);
  for (const double t : totals) {
    var += (t - mean) * (t - mean);
  }
  const double std_error = std::sqrt(var / static_cast<double>(n - 1) / static_cast<double>(n));
  const double analytic = analytic_yield(table, tr, lambda_nm, h0_m, true);
  std::fprintf(stderr, "example table: MC %.6e +- %.2e, analytic %.6e\n", mean, std_error,
               analytic);
  CHECK(std::abs(mean - analytic) <= 4.0 * std_error);
}

// Chunk splits and telescope order do not change the output: bit-identical.
void test_determinism_across_chunk_splits() {
  const obdeect::propagation::ScatteringTable table(exponential_table_text(0.05, 7500.0));
  const obdeect::propagation::TransmissionTable tr = site_transmission();
  obdeect::propagation::ScatteringConfig config;
  config.enabled = true;
  config.points_per_photon = 8;
  const std::vector<obdeect::propagation::ScatterTelescope> sphere = {
      {3, 3000.0, 0.0, 0.0, 12.5}, {9, -800.0, 1200.0, 0.0, 6.0}};
  const std::size_t n = 300;
  obdeect::stream::PhotonChunk all;
  all.frame = obdeect::stream::Frame::sky;
  all.resize(n, mask_of({Column::x, Column::y, Column::z, Column::cx, Column::cy, Column::t,
                         Column::w, Column::wavelength}));
  for (std::size_t r = 0; r < n; ++r) {
    const double phi = 0.37 * static_cast<double>(r);
    all[Column::x][r] = static_cast<float>(200.0 * std::cos(phi));
    all[Column::y][r] = static_cast<float>(200.0 * std::sin(phi));
    all[Column::z][r] = static_cast<float>(5000.0 + 100.0 * static_cast<double>(r));
    all[Column::cx][r] = static_cast<float>(0.2 * std::cos(1.3 * phi));
    all[Column::cy][r] = static_cast<float>(0.2 * std::sin(1.3 * phi));
    all[Column::t][r] = static_cast<float>(r);
    all[Column::w][r] = 2.0F;
    all[Column::wavelength][r] = static_cast<float>(354 + static_cast<int>(r % 3));
  }

  const auto slice = [&](std::size_t begin, std::size_t end) {
    obdeect::stream::PhotonChunk part;
    part.frame = obdeect::stream::Frame::sky;
    part.first_index = begin;
    part.resize(end - begin, all.mask());
    for (std::uint32_t c = 0; c < obdeect::stream::n_columns; ++c) {
      if (all.has(static_cast<Column>(c))) {
        for (std::size_t r = begin; r < end; ++r) {
          part.columns[c][r - begin] = all.columns[c][r];
        }
      }
    }
    return part;
  };
  const auto flatten = [](const std::vector<std::vector<obdeect::stream::PhotonChunk>> &lists) {
    std::vector<std::vector<float>> out(lists.size());
    for (std::size_t t = 0; t < lists.size(); ++t) {
      for (const auto &piece : lists[t]) {
        // Row-major, so the layout does not depend on how the rows are split into chunks.
        for (std::size_t row = 0; row < piece.rows(); ++row) {
          for (const auto column : obdeect::propagation::scatter_output_columns) {
            out[t].push_back(piece[column][row]);
          }
        }
      }
    }
    return out;
  };

  std::vector<std::vector<obdeect::stream::PhotonChunk>> whole;
  obdeect::propagation::scatter_chunk(config, table, tr, sphere, all, seed, 4, 0, whole);
  std::vector<std::vector<obdeect::stream::PhotonChunk>> split;
  obdeect::propagation::scatter_chunk(config, table, tr, sphere, slice(0, 70), seed, 4, 0, split);
  obdeect::propagation::scatter_chunk(config, table, tr, sphere, slice(70, 300), seed, 4, 70,
                                      split);

  const auto a = flatten(whole);
  const auto b = flatten(split);
  CHECK(a.size() == b.size());
  std::size_t total = 0;
  for (std::size_t t = 0; t < a.size() && t < b.size(); ++t) {
    CHECK(a[t] == b[t]);
    total += a[t].size();
  }
  CHECK(total > 0);
  // Two telescopes, same scatter points: one list each, telescope_id set.
  CHECK(whole.size() == 2);
  CHECK(whole[0].front().telescope_id == 3);
  CHECK(whole[1].front().telescope_id == 9);

  // The draws are keyed on the telescope of the primary block: another block id gives another
  // result, the same id the same result.
  obdeect::stream::PhotonChunk other = all;
  other.telescope_id = all.telescope_id + 1;
  std::vector<std::vector<obdeect::stream::PhotonChunk>> moved;
  obdeect::propagation::scatter_chunk(config, table, tr, sphere, other, seed, 4, 0, moved);
  CHECK(flatten(moved) != a);
  std::vector<std::vector<obdeect::stream::PhotonChunk>> again;
  obdeect::propagation::scatter_chunk(config, table, tr, sphere, all, seed, 4, 0, again);
  CHECK(flatten(again) == a);
}

// Invalid input is rejected: decreasing tau_mol with altitude is an error; so is a wavelength
// outside the table.
void test_rejects_invalid_input() {
  bool rejected = false;
  try {
    obdeect::propagation::ScatteringTable bad("340 1.0 0.1 0.0 1 0\n340 2.0 0.2 0.0 1 0\n");
  } catch (const std::invalid_argument &) {
    rejected = true;
  }
  CHECK(rejected);

  const obdeect::propagation::ScatteringTable table(exponential_table_text(0.05, 7500.0));
  const obdeect::propagation::TransmissionTable tr = site_transmission();
  obdeect::propagation::ScatteringConfig config;
  config.enabled = true;
  const std::vector<obdeect::propagation::ScatterTelescope> sphere = {{1, 0.0, 0.0, 0.0, 12.5}};
  obdeect::stream::PhotonChunk chunk;
  chunk.frame = obdeect::stream::Frame::sky;
  chunk.resize(1, mask_of({Column::x, Column::y, Column::z, Column::cx, Column::cy, Column::t,
                           Column::w, Column::wavelength}));
  chunk[Column::z][0] = 5000.0F;
  chunk[Column::w][0] = 1.0F;
  chunk[Column::wavelength][0] = 900.0F;
  std::vector<std::vector<obdeect::stream::PhotonChunk>> lists;
  rejected = false;
  try {
    obdeect::propagation::scatter_chunk(config, table, tr, sphere, chunk, seed, 1, 0, lists);
  } catch (const std::invalid_argument &) {
    rejected = true;
  }
  CHECK(rejected);
}

// Scattered photons carry the time at their scattering point: t_emit + |emit - P| / c. The
// stage adds the rest of the path (checked in test_propagator.cpp).
void test_scattered_time_is_at_scattering_point() {
  const obdeect::propagation::ScatteringTable table(exponential_table_text(0.05, 7500.0));
  const obdeect::propagation::TransmissionTable tr = site_transmission();
  obdeect::propagation::ScatteringConfig config;
  config.enabled = true;
  config.points_per_photon = 16;
  const std::vector<obdeect::propagation::ScatterTelescope> sphere = {
      {1, distance_m, 0.0, 0.0, radius_m}};
  const double t_emit = 7.0;
  const double cx = 0.2;
  const double cy = 0.1;
  obdeect::stream::PhotonChunk chunk;
  chunk.frame = obdeect::stream::Frame::sky;
  chunk.resize(1, mask_of({Column::x, Column::y, Column::z, Column::cx, Column::cy, Column::t,
                           Column::w, Column::wavelength}));
  chunk[Column::z][0] = static_cast<float>(h0_m - obs_m);
  chunk[Column::cx][0] = static_cast<float>(cx);
  chunk[Column::cy][0] = static_cast<float>(cy);
  chunk[Column::t][0] = static_cast<float>(t_emit);
  chunk[Column::w][0] = 1.0F;
  chunk[Column::wavelength][0] = static_cast<float>(lambda_nm);
  std::vector<std::vector<obdeect::stream::PhotonChunk>> lists;
  obdeect::propagation::scatter_chunk(config, table, tr, sphere, chunk, seed, 1, 0, lists);

  // Emission point: origin in x, y, at h0 (z above the observation level).
  const double emit_z = h0_m - obs_m;
  std::size_t rows = 0;
  double worst = 0.0;
  for (const auto &piece : lists.at(0)) {
    for (std::size_t r = 0; r < piece.rows(); ++r) {
      const double px = piece[Column::x][r];
      const double py = piece[Column::y][r];
      const double pz = piece[Column::z][r];
      const double path = std::sqrt(px * px + py * py + (emit_z - pz) * (emit_z - pz));
      const double expected = t_emit + path / obdeect::propagation::speed_of_light_m_per_ns;
      worst = std::max(worst, std::abs(static_cast<double>(piece[Column::t][r]) - expected));
      ++rows;
    }
  }
  CHECK(rows > 0);
  // float32 time near 1e5 ns resolves about 0.01 ns.
  CHECK(worst < 0.05);
}

// The state lookup rejects altitudes that are not finite and positive, and wavelengths that are
// not finite; far out-of-range wavelengths are clamped to the table edges.
std::string read_text(const std::string &path);
std::string data_path(const std::string &name);

// The closed-form altitude solve (ScatteringTable::altitude_at_depth) agrees with the 64-step
// bisection it replaced to 1e-9 relative, over both fixture tables, several wavelengths, ranges
// and targets (depths of known altitudes and interpolations between them).
double bisection_altitude(const obdeect::propagation::ScatteringTable &table, double lambda,
                          double target, double lo, double hi) {
  for (int step = 0; step < 64; ++step) {
    const double mid = 0.5 * (lo + hi);
    const auto s = table.state<double>(lambda, mid);
    if (s.tau_mol + s.tau_aer > target) {
      lo = mid;
    } else {
      hi = mid;
    }
  }
  return 0.5 * (lo + hi);
}

void test_altitude_at_depth_against_bisection() {
  double worst = 0.0;
  std::size_t cases = 0;
  for (const char *name : {"scattering_exponential.dat", "scattering_tabulated.dat"}) {
    const obdeect::propagation::ScatteringTable table(read_text(data_path(name)));
    const double bottom = table.min_altitude_m();
    const double top = table.max_altitude_m();
    const double first = table.first_wavelength_nm();
    const double last = table.last_wavelength_nm();
    const auto depth = [&](double lambda, double h) {
      const auto s = table.state<double>(lambda, h);
      return s.tau_mol + s.tau_aer;
    };
    for (double lambda : {first, first + 0.37, 0.5 * (first + last), last}) {
      for (double lo : {bottom, 1500.0, 7000.0, 12000.0}) {
        for (double hi : {12000.0, 25000.0, top}) {
          if (!(hi > lo) || hi <= lo + 1.0) {
            continue;
          }
          for (int i = 0; i <= 40; ++i) {
            // Targets between the depths at the two ends, with a few exactly at known altitudes.
            const double f = i / 40.0;
            const double altitude = lo + f * (hi - lo);
            for (double target :
                 {depth(lambda, altitude), depth(lambda, lo) * (1.0 - f) + depth(lambda, hi) * f}) {
              if (!(target < depth(lambda, lo) && target > depth(lambda, hi))) {
                continue;
              }
              const double closed = table.altitude_at_depth(lambda, target, lo, hi);
              const double reference = bisection_altitude(table, lambda, target, lo, hi);
              worst = std::max(worst, std::fabs(closed - reference) / reference);
              ++cases;
            }
          }
        }
      }
    }
  }
  std::printf("altitude_at_depth vs bisection: %zu cases, max relative difference %.3g\n", cases,
              worst);
  CHECK(cases > 1000);
  CHECK(worst <= 1e-9);
  // Outside the range the nearer end is returned, as the bisection does.
  const obdeect::propagation::ScatteringTable table(
      read_text(data_path("scattering_exponential.dat")));
  CHECK(table.altitude_at_depth(355.0, 1e9, 2000.0, 9000.0) == 2000.0);
  CHECK(table.altitude_at_depth(355.0, 0.0, 2000.0, 9000.0) == 9000.0);
}

void test_state_rejects_bad_arguments() {
  const obdeect::propagation::ScatteringTable table(exponential_table_text(0.05, 7500.0));
  const auto throws = [](auto &&f) {
    try {
      f();
    } catch (const std::invalid_argument &) {
      return true;
    }
    return false;
  };
  const double nan = obdeect_test::kNan;
  const double inf = obdeect_test::kInf;
  CHECK(throws([&] { (void)table.state<double>(lambda_nm, -1000.0); }));
  CHECK(throws([&] { (void)table.state<double>(lambda_nm, 0.0); }));
  CHECK(throws([&] { (void)table.state<double>(lambda_nm, nan); }));
  CHECK(throws([&] { (void)table.state<double>(lambda_nm, inf); }));
  CHECK(throws([&] { (void)table.state<double>(nan, 5000.0); }));
  CHECK(!throws([&] { (void)table.state<double>(lambda_nm, 5000.0); }));

  // Out-of-range wavelengths (also huge ones, which overflow an integer cast) are clamped.
  const auto low = table.state<double>(-1e300, 5000.0);
  const auto first = table.state<double>(table.first_wavelength_nm(), 5000.0);
  const auto high = table.state<double>(1e300, 5000.0);
  const auto last = table.state<double>(table.last_wavelength_nm(), 5000.0);
  CHECK_NEAR(low.tau_mol, first.tau_mol, 0.0);
  CHECK_NEAR(high.tau_mol, last.tau_mol, 0.0);
}

// Missing documented columns and non-finite x, y, t are rejected.
void test_rejects_missing_and_non_finite_columns() {
  const obdeect::propagation::ScatteringTable table(exponential_table_text(0.05, 7500.0));
  const obdeect::propagation::TransmissionTable tr = site_transmission();
  obdeect::propagation::ScatteringConfig config;
  config.enabled = true;
  const std::vector<obdeect::propagation::ScatterTelescope> sphere = {
      {1, distance_m, 0.0, 0.0, radius_m}};
  const auto run = [&](std::initializer_list<Column> columns, Column poison, double value) {
    obdeect::stream::PhotonChunk chunk;
    chunk.frame = obdeect::stream::Frame::sky;
    chunk.resize(1, mask_of(columns));
    chunk[Column::z][0] = 5000.0F;
    chunk[Column::w][0] = 1.0F;
    chunk[Column::wavelength][0] = static_cast<float>(lambda_nm);
    if (chunk.has(poison)) {
      chunk[poison][0] = static_cast<float>(value);
    }
    std::vector<std::vector<obdeect::stream::PhotonChunk>> lists;
    try {
      obdeect::propagation::scatter_chunk(config, table, tr, sphere, chunk, seed, 1, 0, lists);
    } catch (const std::invalid_argument &) {
      return true;
    }
    return false;
  };
  const std::initializer_list<Column> all = {Column::x,  Column::y, Column::z, Column::cx,
                                             Column::cy, Column::t, Column::w, Column::wavelength};
  CHECK(!run(all, Column::x, 0.0));
  for (const Column missing :
       {Column::x, Column::y, Column::cx, Column::cy, Column::t, Column::w}) {
    std::vector<Column> columns;
    for (const Column c : all) {
      if (c != missing) {
        columns.push_back(c);
      }
    }
    obdeect::stream::PhotonChunk chunk;
    chunk.frame = obdeect::stream::Frame::sky;
    std::uint32_t mask = 0;
    for (const Column c : columns) {
      mask |= obdeect::stream::column_bit(c);
    }
    chunk.resize(1, mask);
    chunk[Column::z][0] = 5000.0F;
    chunk[Column::wavelength][0] = static_cast<float>(lambda_nm);
    std::vector<std::vector<obdeect::stream::PhotonChunk>> lists;
    bool rejected = false;
    try {
      obdeect::propagation::scatter_chunk(config, table, tr, sphere, chunk, seed, 1, 0, lists);
    } catch (const std::invalid_argument &) {
      rejected = true;
    }
    CHECK(rejected);
  }
  const double nan = obdeect_test::kNan;
  const double inf = obdeect_test::kInf;
  CHECK(run(all, Column::x, nan));
  CHECK(run(all, Column::y, inf));
  CHECK(run(all, Column::t, nan));
}

// Table wavelengths beyond int range are rejected before the integer conversion (1e300 is UB).
void test_rejects_huge_table_wavelength() {
  const auto throws_table = [](const std::string &text) {
    try {
      obdeect::propagation::ScatteringTable table(text);
    } catch (const std::invalid_argument &) {
      return true;
    }
    return false;
  };
  // Two altitudes, tau decreasing with altitude; only the wavelength differs.
  const auto table_at = [](const std::string &wavelength) {
    return wavelength + " 1.0 0.1 0.0 1 0\n" + wavelength + " 2.0 0.05 0.0 1 0\n";
  };
  CHECK(throws_table(table_at("1e300")));
  CHECK(throws_table(table_at("2147483648")));
  CHECK(!throws_table(table_at("2147483647")));
}

// A telescope with an infinite radius is rejected; so is a NaN cz or zem column.
void test_rejects_infinite_radius_and_nan_columns() {
  const obdeect::propagation::ScatteringTable table(exponential_table_text(0.05, 7500.0));
  const obdeect::propagation::TransmissionTable tr = site_transmission();
  obdeect::propagation::ScatteringConfig config;
  config.enabled = true;
  const double inf = obdeect_test::kInf;
  const double nan = obdeect_test::kNan;
  const std::initializer_list<Column> base = {Column::x,  Column::y, Column::z, Column::cx,
                                              Column::cy, Column::t, Column::w, Column::wavelength};
  // One photon at z = 5 km with the given extra column set to value (if it is not zero-size).
  const auto make_chunk = [&](Column extra, double value) {
    obdeect::stream::PhotonChunk chunk;
    chunk.frame = obdeect::stream::Frame::sky;
    chunk.resize(1, mask_of(base) | obdeect::stream::column_bit(extra));
    chunk[Column::z][0] = 5000.0F;
    chunk[Column::w][0] = 1.0F;
    chunk[Column::wavelength][0] = static_cast<float>(lambda_nm);
    chunk[extra][0] = static_cast<float>(value);
    return chunk;
  };
  std::vector<std::vector<obdeect::stream::PhotonChunk>> lists;

  const std::vector<obdeect::propagation::ScatterTelescope> infinite = {
      {1, distance_m, 0.0, 0.0, inf}};
  const obdeect::stream::PhotonChunk plain = make_chunk(Column::cz, -1.0);
  CHECK(throws_with(
      [&] {
        obdeect::propagation::scatter_chunk(config, table, tr, infinite, plain, seed, 1, 0, lists);
      },
      "telescope needs finite"));

  const std::vector<obdeect::propagation::ScatterTelescope> sphere = {
      {1, distance_m, 0.0, 0.0, radius_m}};
  CHECK(throws_with(
      [&] {
        obdeect::propagation::scatter_chunk(config, table, tr, sphere, make_chunk(Column::cz, nan),
                                            seed, 1, 0, lists);
      },
      "cz column must be finite"));
  CHECK(throws_with(
      [&] {
        obdeect::propagation::scatter_chunk(config, table, tr, sphere, make_chunk(Column::zem, nan),
                                            seed, 1, 0, lists);
      },
      "zem column must be finite"));
}

std::string read_text(const std::string &path) {
  std::ifstream file(path, std::ios::binary);
  if (!file) {
    throw std::runtime_error("cannot read " + path);
  }
  std::ostringstream buffer;
  buffer << file.rdbuf();
  return buffer.str();
}

std::string data_path(const std::string &name) {
  return std::string(OBDEECT_PROPAGATION_TEST_DATA_DIR) + "/" + name;
}

// The same table without its angles_deg and phase lines (Henyey-Greenstein only).
std::string without_phase_lines(const std::string &text) {
  std::istringstream in(text);
  std::ostringstream out;
  std::string line;
  while (std::getline(in, line)) {
    if (line.rfind("angles_deg", 0) != 0 && line.rfind("phase", 0) != 0) {
      out << line << '\n';
    }
  }
  return out.str();
}

// Error message of a rejected table text (empty if accepted). Other exceptions propagate.
std::string rejection(const std::string &text) {
  try {
    (void)obdeect::propagation::ScatteringTable(text);
  } catch (const std::invalid_argument &error) {
    return error.what();
  }
  return "";
}

// True if the table text is rejected and the error message contains fragment.
bool rejected_with(const std::string &text, const std::string &fragment) {
  const std::string message = rejection(text);
  return !message.empty() && message.find(fragment) != std::string::npos;
}

// Two wavelengths (354, 355 nm) at 1 and 2 km (valid main rows) followed by extra lines.
std::string small_table(const std::string &extra) {
  return "354 1 0.5 0.1 0.9 0.65\n354 2 0.3 0.05 0.9 0.65\n"
         "355 1 0.5 0.1 0.9 0.65\n355 2 0.3 0.05 0.9 0.65\n" +
         extra;
}

std::string phase_line(long wavelength, const std::string &altitude, const std::string &values) {
  return "phase " + std::to_string(wavelength) + " " + altitude + " " + values + "\n";
}

// n copies of v, separated by spaces.
std::string values_of(std::size_t n, double v) {
  std::ostringstream text;
  text.precision(17);
  for (std::size_t i = 0; i < n; ++i) {
    text << (i > 0 ? " " : "") << v;
  }
  return text.str();
}

// Constant phase function 1 / (4 pi) at the angles 0, 90, 180 deg: normalised exactly by the
// trapezoid rule for any scale of the angle nodes.
const double constant_phase = 1.0 / (4.0 * std::numbers::pi);
const std::string angles3 = "angles_deg 0 90 180\n";

void test_parsing_rules() {
  const std::string cv = values_of(3, constant_phase);
  const std::string all_pairs = phase_line(354, "1", cv) + phase_line(354, "2", cv) +
                                phase_line(355, "1", cv) + phase_line(355, "2", cv);
  // Controls: valid tabulated table and valid depolarization lines are accepted.
  CHECK(rejection(small_table(angles3 + all_pairs)).empty());
  CHECK(rejection(small_table("depolarization 0.2\n")).empty());
  CHECK(rejection(small_table("depolarization 0\n")).empty());
  // Normalisation within 5 %: 4 % high is accepted (then rescaled to 1), 20 % and 20 % low not.
  CHECK(rejection(small_table(angles3 + phase_line(354, "1", values_of(3, 1.04 * constant_phase)) +
                              phase_line(354, "2", values_of(3, 1.04 * constant_phase)) +
                              phase_line(355, "1", values_of(3, 1.04 * constant_phase)) +
                              phase_line(355, "2", values_of(3, 1.04 * constant_phase))))
            .empty());
  CHECK(
      rejected_with(small_table(angles3 + phase_line(354, "1", values_of(3, 1.2 * constant_phase))),
                    "normalisation"));
  CHECK(
      rejected_with(small_table(angles3 + phase_line(354, "1", values_of(3, 0.8 * constant_phase))),
                    "normalisation"));
  // Every (wavelength, altitude) pair exactly once.
  CHECK(rejected_with(small_table(angles3 + phase_line(354, "1", cv) + phase_line(354, "2", cv) +
                                  phase_line(355, "1", cv)),
                      "cover every"));
  CHECK(rejected_with(small_table(angles3 + all_pairs + phase_line(354, "1", cv)),
                      "duplicate phase"));
  CHECK(rejected_with(small_table(angles3 + phase_line(354, "1", cv) + phase_line(354, "2", cv) +
                                  phase_line(355, "1", cv) + phase_line(400, "2", cv)),
                      "wavelength is not in the table"));
  CHECK(rejected_with(small_table(angles3 + phase_line(354, "1", cv) + phase_line(354, "2", cv) +
                                  phase_line(355, "1", cv) + phase_line(355, "1.5", cv)),
                      "altitude is not in the table"));
  // K values per row: too few, too many; values positive and finite.
  CHECK(rejected_with(small_table(angles3 + phase_line(354, "1", values_of(2, constant_phase))),
                      "one value per angle"));
  CHECK(rejected_with(small_table(angles3 + phase_line(354, "1", values_of(4, constant_phase))),
                      "one value per angle"));
  CHECK(rejected_with(small_table(angles3 + phase_line(354, "1", "0 0.1 0.1")),
                      "phase values must be > 0"));
  CHECK(rejected_with(small_table(angles3 + phase_line(354, "1", "nan 0.1 0.1")),
                      "phase value 'nan' is not a finite number"));
  CHECK(rejected_with(small_table(phase_line(354, "1", cv)), "need angles_deg"));
  CHECK(rejected_with(small_table(angles3), "needs phase rows"));
  // Angles: at most once, 2 to 721 values, first 0, last 180, strictly ascending.
  CHECK(rejected_with(small_table("angles_deg 0\n"), "2 to 721"));
  std::string too_many = "angles_deg";
  for (int i = 0; i < 722; ++i) {
    too_many += " " + std::to_string(i);
  }
  CHECK(rejected_with(small_table(too_many + "\n"), "2 to 721"));
  CHECK(rejected_with(small_table("angles_deg 10 90 180\n"), "start at 0"));
  CHECK(rejected_with(small_table("angles_deg 0 90 170\n"), "start at 0"));
  CHECK(rejected_with(small_table("angles_deg 0 90 90 180\n"), "ascending"));
  CHECK(rejected_with(small_table(angles3 + angles3), "more than once"));
  // Depolarisation: at most once, 0 <= rho < 0.5, one value.
  CHECK(rejected_with(small_table("depolarization 0.5\n"), "rho must be"));
  CHECK(rejected_with(small_table("depolarization -0.1\n"), "rho must be"));
  CHECK(rejected_with(small_table("depolarization 0.2\ndepolarization 0.2\n"), "more than once"));
  CHECK(rejected_with(small_table("depolarization\n"), "one value"));
  CHECK(rejected_with(small_table("depolarization 0.1 0.2\n"), "one value"));
  // Unknown keyword.
  CHECK(rejected_with(small_table("phase_function 1 2 3\n"), "unknown keyword"));
}

// Tabulated phase function (scattering_tabulated.dat: Henyey-Greenstein g = 0.65 on 1 degree
// nodes) against the analytic Henyey-Greenstein result, and the scatter_chunk output with the
// tabulated phase against the same table without phase rows (HG). The sampling does not depend
// on the phase function, so with the same seed the two outputs differ only through the phase.
void test_tabulated_phase_matches_hg() {
  const std::string text = read_text(data_path("scattering_tabulated.dat"));
  const obdeect::propagation::ScatteringTable tab(text);
  const obdeect::propagation::ScatteringTable hg(without_phase_lines(text));
  CHECK(tab.has_phase());
  CHECK(!hg.has_phase());
  CHECK(tab.rayleigh_gamma() == 0.0);

  // 1. Interpolated phase vs analytic HG at 354.5 nm (halfway between the 354 and 355 nm rows),
  // altitudes
  //    between and at the nodes, cos(theta) on a grid of 4001 points.
  double worst_phase = 0.0;
  for (const double h_m : {1000.0, 1500.0, 7000.0, 30000.0, 60000.0}) {
    for (int i = 0; i <= 4000; ++i) {
      const double mu = -1.0 + 2.0 * i / 4000.0;
      const double analytic = obdeect::propagation::henyey_greenstein_phase(mu, 0.65);
      const double tabulated = tab.aerosol_phase<double>(354.5, h_m, mu);
      worst_phase = std::max(worst_phase, std::abs(tabulated / analytic - 1.0));
    }
  }
  std::fprintf(stderr, "tabulated phase: max relative error vs HG %.3e\n", worst_phase);
  // Linear interpolation in cos(theta) on 1 degree nodes: measured 4.3e-4 at worst (forward
  // peak); the bound has a margin of about 2.3 for the 8-digit values and the sampling of mu.
  CHECK(worst_phase <= 1e-3);

  // 2. scatter_chunk with the same seed: per-primary scattered weights.
  const obdeect::propagation::TransmissionTable tr = site_transmission();
  const std::size_t n = 2000;
  const auto totals_tab = per_primary_totals(tab, tr, 354.5, n, 32);
  const auto totals_hg = per_primary_totals(hg, tr, 354.5, n, 32);
  double worst_ratio = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    if (totals_hg[i] > 0.0) {
      worst_ratio = std::max(worst_ratio, std::abs(totals_tab[i] / totals_hg[i] - 1.0));
    } else {
      CHECK(totals_tab[i] == 0.0);
    }
  }
  // Analytic HG yield with 128 points per primary (as the example-table test).
  const auto totals_128 = per_primary_totals(tab, tr, 354.5, n, 128);
  double mean = 0.0, var = 0.0;
  for (const double t : totals_128) {
    mean += t;
  }
  mean /= static_cast<double>(n);
  for (const double t : totals_128) {
    var += (t - mean) * (t - mean);
  }
  const double std_error = std::sqrt(var / static_cast<double>(n - 1) / static_cast<double>(n));
  const double analytic = analytic_yield(hg, tr, 354.5, h0_m, true);
  std::fprintf(stderr,
               "tabulated scatter: worst per-primary ratio error %.3e (32 points), MC %.6e +- "
               "%.2e (128 points), analytic HG %.6e\n",
               worst_ratio, mean, std_error, analytic);
  // The aerosol bracket carries the phase error only in its aerosol share, so the per-primary
  // ratio is bounded by the phase error bound above.
  CHECK(worst_ratio <= 1e-3);
  // The analytic reference differs from the converged MC by about 5e-5 relative for the HG table
  // at every wavelength (measured; the example-table test shows the same size). The tabulated and
  // HG MC means differ by 7e-6 relative (measured), so the bound allows the reference offset.
  CHECK(std::abs(mean - analytic) <= 4.0 * std_error + 1e-4 * analytic);
}

// Rayleigh depolarisation: p_R(gamma) normalised over 4 pi, equal to the old function at gamma 0,
// and the table's gamma = rho / (2 - rho).
void test_depolarisation() {
  const double rho = 0.3;
  const double gamma = rho / (2.0 - rho);
  const int n = 200000;
  double norm = 0.0;
  for (int i = 0; i < n; ++i) {
    const double mu = -1.0 + (i + 0.5) * 2.0 / n;
    norm += 2.0 * std::numbers::pi * obdeect::propagation::rayleigh_phase(mu, gamma) * (2.0 / n);
  }
  CHECK_NEAR(norm, 1.0, 1e-9);
  for (const double mu : {-1.0, -0.4, 0.0, 0.3, 1.0}) {
    CHECK_NEAR(obdeect::propagation::rayleigh_phase(mu, 0.0),
               obdeect::propagation::rayleigh_phase(mu), 1e-16);
    // Analytic: p(mu) = 3 / (8 pi (2 + gamma)) [(1 + gamma) + (1 - gamma) mu^2].
    CHECK_NEAR(obdeect::propagation::rayleigh_phase(mu, gamma),
               3.0 / (8.0 * std::numbers::pi * (2.0 + gamma)) *
                   ((1.0 + gamma) + (1.0 - gamma) * mu * mu),
               1e-15);
  }
  const obdeect::propagation::ScatteringTable depolarised(small_table("depolarization 0.3\n"));
  CHECK_NEAR(depolarised.rayleigh_gamma(), gamma, 1e-15);
  const obdeect::propagation::ScatteringTable plain(small_table(""));
  CHECK(plain.rayleigh_gamma() == 0.0);
}

// Wavelength interpolation: linear between the integer rows, clamped at the table ends.
void test_wavelength_interpolation() {
  const obdeect::propagation::ScatteringTable table(
      "354 1 0.4 0.1 0.9 0.6\n354 2 0.2 0.05 0.9 0.6\n"
      "355 1 0.8 0.3 0.5 0.2\n355 2 0.6 0.15 0.5 0.2\n");
  // Halfway between the rows (354.5 nm): the mean of the two rows.
  const auto mid = table.state<double>(354.5, 1000.0);
  CHECK_NEAR(mid.tau_mol, 0.6, 1e-12);
  CHECK_NEAR(mid.tau_aer, 0.2, 1e-12);
  CHECK_NEAR(mid.ssa, 0.7, 1e-12);
  CHECK_NEAR(mid.asymmetry, 0.4, 1e-12);
  // Not truncated: 354.9 nm is 0.9 of the way from the 354 nm row to the 355 nm row.
  CHECK_NEAR(table.state<double>(354.9, 1000.0).tau_mol, 0.4 + 0.9 * 0.4, 1e-12);
  // Clamped at the table ends (exact row values).
  CHECK_NEAR(table.state<double>(300.0, 1000.0).tau_mol, 0.4, 0.0);
  CHECK_NEAR(table.state<double>(1e300, 1000.0).tau_mol, 0.8, 0.0);
  CHECK_NEAR(table.state<double>(355.0, 1000.0).tau_mol, 0.8, 0.0);
}

// Air timing: with an air profile the time at the scattering point exceeds the vacuum time by
// straight_path_air_delay_ns from the scattering point to the emission height at the primary's
// zenith angle. Same seed, so the photons correspond row by row.
void test_air_timing_adds_straight_path_delay() {
  const obdeect::propagation::AtmosphereProfile profile =
      obdeect::propagation::AtmosphereProfile::from_file(
          data_path("atmprof_ecmwf_north_winter_fixed.dat"));
  const obdeect::propagation::ScatteringTable table(exponential_table_text(0.05, 7500.0));
  const obdeect::propagation::TransmissionTable tr = site_transmission();
  const std::vector<obdeect::propagation::ScatterTelescope> sphere = {
      {1, distance_m, 0.0, 0.0, radius_m}};
  const double cx = 0.2;
  const double cy = 0.1;
  const double t_emit = 7.0;
  obdeect::stream::PhotonChunk chunk;
  chunk.frame = obdeect::stream::Frame::sky;
  chunk.resize(1, mask_of({Column::x, Column::y, Column::z, Column::cx, Column::cy, Column::t,
                           Column::w, Column::wavelength}));
  chunk[Column::z][0] = static_cast<float>(h0_m - obs_m);
  chunk[Column::cx][0] = static_cast<float>(cx);
  chunk[Column::cy][0] = static_cast<float>(cy);
  chunk[Column::t][0] = static_cast<float>(t_emit);
  chunk[Column::w][0] = 1.0F;
  chunk[Column::wavelength][0] = static_cast<float>(lambda_nm);

  obdeect::propagation::ScatteringConfig vacuum;
  vacuum.enabled = true;
  vacuum.points_per_photon = 16;
  obdeect::propagation::ScatteringConfig air = vacuum;
  air.air_profile = &profile;
  std::vector<std::vector<obdeect::stream::PhotonChunk>> lists_vacuum;
  std::vector<std::vector<obdeect::stream::PhotonChunk>> lists_air;
  obdeect::propagation::scatter_chunk(vacuum, table, tr, sphere, chunk, seed, 1, 0, lists_vacuum);
  obdeect::propagation::scatter_chunk(air, table, tr, sphere, chunk, seed, 1, 0, lists_air);

  const double abs_cz = std::sqrt(1.0 - cx * cx - cy * cy);
  const double zenith = std::acos(abs_cz);
  std::vector<double> t_vacuum;
  std::vector<double> t_air;
  std::vector<double> heights;
  for (const auto &piece : lists_vacuum.at(0)) {
    for (std::size_t r = 0; r < piece.rows(); ++r) {
      t_vacuum.push_back(piece[Column::t][r]);
      heights.push_back(piece[Column::zem][r]);
    }
  }
  for (const auto &piece : lists_air.at(0)) {
    for (std::size_t r = 0; r < piece.rows(); ++r) {
      t_air.push_back(piece[Column::t][r]);
    }
  }
  CHECK(!t_vacuum.empty());
  CHECK(t_air.size() == t_vacuum.size());
  double worst = 0.0;
  double smallest_delay = std::numeric_limits<double>::infinity();
  double largest_delay = 0.0;
  for (std::size_t i = 0; i < t_vacuum.size() && i < t_air.size(); ++i) {
    const double delay = t_air[i] - t_vacuum[i];
    const double expected =
        obdeect::propagation::straight_path_air_delay_ns(profile, heights[i], h0_m, zenith);
    worst = std::max(worst, std::abs(delay - expected));
    smallest_delay = std::min(smallest_delay, delay);
    largest_delay = std::max(largest_delay, delay);
  }
  std::fprintf(stderr,
               "air timing: delay range %.4f to %.4f ns, worst |delay - straight path| %.3e ns\n",
               smallest_delay, largest_delay, worst);
  // Points near the emission height have a small delay; the largest one spans the atmosphere.
  CHECK(smallest_delay >= 0.0);
  CHECK(largest_delay > 1.0);
  // float32 times near 1e5 ns resolve about 0.01 ns; two roundings.
  CHECK(worst < 0.05);
}

// |cz| below about 1e-16: acos(|cz|) rounds to pi/2, so the zenith form of the air delay cannot be
// used. The cos form is exact for any |cz| > 0 and the kernel uses it. Float32 columns give |cz| of
// at least about 3e-4 for a nonzero direction, so the kernel check uses such a photon.
void test_air_delay_near_horizontal() {
  const obdeect::propagation::AtmosphereProfile profile =
      obdeect::propagation::AtmosphereProfile::from_file(
          data_path("atmprof_ecmwf_north_winter_fixed.dat"));
  const double tiny = 1e-17;
  CHECK(std::acos(tiny) == std::numbers::pi / 2.0);
  const auto throws = [](auto &&f) {
    try {
      f();
    } catch (const std::invalid_argument &) {
      return true;
    }
    return false;
  };
  CHECK(throws([&] {
    static_cast<void>(obdeect::propagation::straight_path_air_delay_ns(profile, 2000.0, 12000.0,
                                                                       std::numbers::pi / 2.0));
  }));
  const double delay =
      obdeect::propagation::straight_path_air_delay_from_cos_ns(profile, 2000.0, 12000.0, tiny);
  const double reference =
      obdeect::propagation::straight_path_air_delay_from_cos_ns(profile, 2000.0, 12000.0, 0.5);
  CHECK(std::isfinite(delay) && delay > 0.0);
  CHECK_NEAR(delay * tiny, reference * 0.5, 1e-12 * reference);
  CHECK(throws([&] {
    static_cast<void>(
        obdeect::propagation::straight_path_air_delay_from_cos_ns(profile, 2000.0, 12000.0, 0.0));
  }));

  const obdeect::propagation::ScatteringTable table(exponential_table_text(0.05, 7500.0));
  const obdeect::propagation::TransmissionTable tr = site_transmission();
  const std::vector<obdeect::propagation::ScatterTelescope> sphere = {
      {1, distance_m, 0.0, 0.0, radius_m}};
  // cx just below 1 in float32: |cz| = sqrt(1 - cx^2) about 3.5e-4.
  const double cx = 1.0 - std::ldexp(1.0, -24);
  obdeect::stream::PhotonChunk chunk;
  chunk.frame = obdeect::stream::Frame::sky;
  chunk.resize(1, mask_of({Column::x, Column::y, Column::z, Column::cx, Column::cy, Column::t,
                           Column::w, Column::wavelength}));
  chunk[Column::z][0] = static_cast<float>(15000.0);
  chunk[Column::cx][0] = static_cast<float>(cx);
  chunk[Column::cy][0] = 0.0F;
  chunk[Column::t][0] = 0.0F;
  chunk[Column::w][0] = 1.0F;
  chunk[Column::wavelength][0] = 355.0F;
  obdeect::propagation::ScatteringConfig air;
  air.enabled = true;
  air.points_per_photon = 16;
  air.air_profile = &profile;
  std::vector<std::vector<obdeect::stream::PhotonChunk>> lists;
  obdeect::propagation::scatter_chunk(air, table, tr, sphere, chunk, 20261107, 1, 0, lists);
  std::size_t rows = 0;
  for (const auto &piece : lists.at(0)) {
    for (std::size_t r = 0; r < piece.rows(); ++r) {
      ++rows;
      CHECK(std::isfinite(piece[Column::t][r]));
    }
  }
  std::fprintf(stderr, "near-horizontal scattering: %zu scattered rows\n", rows);
}

// Telescope centre 500.7 m above the observation level: the sphere is above the ground, so
// scattered light from the part of the path below it travels upwards.
constexpr double telescope_z_m = 500.7;

// One vertical primary of weight 1 (index i) at z_m above the observation level, upward or
// downward (cz column given), at wavelength lambda.
obdeect::stream::PhotonChunk vertical_primary(std::uint64_t i, double z_m, bool upward,
                                              double lambda) {
  obdeect::stream::PhotonChunk chunk;
  chunk.frame = obdeect::stream::Frame::sky;
  chunk.first_index = i;
  chunk.resize(1, mask_of({Column::x, Column::y, Column::z, Column::cx, Column::cy, Column::cz,
                           Column::t, Column::w, Column::wavelength}));
  chunk[Column::z][0] = static_cast<float>(z_m);
  chunk[Column::cz][0] = upward ? 1.0F : -1.0F;
  chunk[Column::w][0] = 1.0F;
  chunk[Column::wavelength][0] = static_cast<float>(lambda);
  return chunk;
}

// Scattered photons of telescope 1 (one sphere) from n vertical primaries, one list per primary.
struct Sample {
  double zem;
  double t;
  double w;
  double cz;
};
std::vector<std::vector<Sample>> primary_samples(const obdeect::propagation::ScatteringTable &table,
                                                 const obdeect::propagation::TransmissionTable &tr,
                                                 double lambda, std::size_t n, bool upward,
                                                 double z_m, double telescope_z,
                                                 std::uint32_t n_points) {
  obdeect::propagation::ScatteringConfig config;
  config.enabled = true;
  config.points_per_photon = n_points;
  const std::vector<obdeect::propagation::ScatterTelescope> sphere = {
      {1, distance_m, 0.0, telescope_z, radius_m}};
  std::vector<std::vector<Sample>> samples(n);
  for (std::size_t i = 0; i < n; ++i) {
    std::vector<std::vector<obdeect::stream::PhotonChunk>> lists;
    obdeect::propagation::scatter_chunk(
        config, table, tr, sphere, vertical_primary(i, z_m, upward, lambda), seed, 1, i, lists);
    for (const auto &piece : lists.at(0)) {
      for (std::size_t r = 0; r < piece.rows(); ++r) {
        samples[i].push_back(
            {static_cast<double>(piece[Column::zem][r]), static_cast<double>(piece[Column::t][r]),
             static_cast<double>(piece[Column::w][r]), static_cast<double>(piece[Column::cz][r])});
      }
    }
  }
  return samples;
}

// Mean and standard error of the mean of per-primary values.
std::pair<double, double> mean_and_error(const std::vector<double> &values) {
  const auto n = static_cast<double>(values.size());
  double mean = 0.0;
  for (const double v : values) {
    mean += v;
  }
  mean /= n;
  double var = 0.0;
  for (const double v : values) {
    var += (v - mean) * (v - mean);
  }
  return {mean, std::sqrt(var / (n - 1.0) / n)};
}

// Upward primary (vertical laser from 1 m above the observation level) scattered into a sphere
// above the ground: total weight and time distribution against the lidar integral over the whole
// upward path, the scattering table's top included. Rayleigh-only table (the lidar integrand is
// then exact for the table's interpolation; the sphere is off-axis, no aim-disc averaging needed).
void test_upward_vertical_laser_against_lidar_integral() {
  const obdeect::propagation::ScatteringTable table(exponential_table_text(0.02, 7500.0));
  const obdeect::propagation::TransmissionTable tr = site_transmission();
  const double h0 = obs_m + 1.0;
  const double c = obdeect::propagation::speed_of_light_m_per_ns;
  const std::vector<double> edges_ns = {0.0,     2000.0,  5000.0,   10000.0,
                                        20000.0, 50000.0, 100000.0, 180000.0};
  const std::size_t n = 2000;
  const auto samples = primary_samples(table, tr, lambda_nm, n, true, 1.0, telescope_z_m, 32);

  // Rows below the sphere centre are the new upward scattered light; they must be present.
  std::size_t below = 0;
  std::size_t below_upward = 0;
  for (const auto &list : samples) {
    for (const Sample &sample : list) {
      if (sample.zem < obs_m + telescope_z_m) {
        ++below;
        below_upward += sample.cz > 0.0 ? 1 : 0;
      }
    }
  }
  CHECK(below > 0);
  CHECK(below_upward > 0);

  LidarGeometry whole;
  whole.h_c = obs_m + telescope_z_m;
  whole.upward = true;
  whole.h_lo = h0;
  whole.h_hi = 60000.0;
  const double analytic_total = lidar_yield(table, tr, lambda_nm, h0, whole, true);

  std::vector<double> totals(n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    for (const Sample &sample : samples[i]) {
      totals[i] += sample.w;
    }
  }
  const auto [mean, error] = mean_and_error(totals);
  std::fprintf(stderr, "upward laser: MC %.6e +- %.2e, lidar integral %.6e\n", mean, error,
               analytic_total);
  CHECK(std::abs(mean - analytic_total) <= 4.0 * error);

  // Time distribution: per bin of the time at the scattering point, altitude h = h0 + c t.
  for (std::size_t k = 0; k + 1 < edges_ns.size(); ++k) {
    std::vector<double> bin(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      for (const Sample &sample : samples[i]) {
        if (sample.t >= edges_ns[k] && sample.t < edges_ns[k + 1]) {
          bin[i] += sample.w;
        }
      }
    }
    LidarGeometry part = whole;
    part.h_lo = h0 + c * edges_ns[k];
    part.h_hi = h0 + c * edges_ns[k + 1];
    const double analytic_bin = lidar_yield(table, tr, lambda_nm, h0, part, true);
    const auto [bin_mean, bin_error] = mean_and_error(bin);
    std::fprintf(stderr, "upward laser bin %zu (%g to %g ns): MC %.6e +- %.2e, lidar %.6e\n", k,
                 edges_ns[k], edges_ns[k + 1], bin_mean, bin_error, analytic_bin);
    CHECK(std::abs(bin_mean - analytic_bin) <= 4.0 * bin_error + 1e-9 * analytic_total);
  }
}

// A laser on the ground (z = 0 above the observation level) pointing up is scattered on its whole
// path: the same lidar integral as for h0 = 1 m, from h0 = observation level. A downward primary
// at the observation level has no path and gives no photons.
void test_primaries_at_the_observation_level() {
  const obdeect::propagation::ScatteringTable table(exponential_table_text(0.02, 7500.0));
  const obdeect::propagation::TransmissionTable tr = site_transmission();
  const std::size_t n = 2000;
  const auto upward = primary_samples(table, tr, lambda_nm, n, true, 0.0, telescope_z_m, 32);
  const auto downward = primary_samples(table, tr, lambda_nm, n, false, 0.0, telescope_z_m, 32);

  std::vector<double> totals(n, 0.0);
  std::size_t below = 0;
  for (std::size_t i = 0; i < n; ++i) {
    for (const Sample &sample : upward[i]) {
      totals[i] += sample.w;
      below += sample.zem < obs_m + telescope_z_m ? 1 : 0;
    }
  }
  std::size_t downward_rows = 0;
  for (const auto &list : downward) {
    downward_rows += list.size();
  }
  CHECK(below > 0);
  CHECK(downward_rows == 0);

  LidarGeometry whole;
  whole.h_c = obs_m + telescope_z_m;
  whole.upward = true;
  whole.h_lo = obs_m;
  whole.h_hi = 60000.0;
  const double analytic_total = lidar_yield(table, tr, lambda_nm, obs_m, whole, true);
  const auto [mean, error] = mean_and_error(totals);
  std::fprintf(stderr, "upward laser at the observation level: MC %.6e +- %.2e, lidar %.6e\n", mean,
               error, analytic_total);
  CHECK(analytic_total > 0.0);
  CHECK(std::abs(mean - analytic_total) <= 4.0 * error);
}

// Downward primary (from 50 km) with scattering below the telescope centre: the upward scattered
// photons (zem below h_c) against the lidar integral over [observation level, h_c]. Then the
// whole path, with the part above the centre, against the same integral over the full path.
void test_downward_scattering_below_telescope() {
  const obdeect::propagation::ScatteringTable table(exponential_table_text(0.02, 7500.0));
  const obdeect::propagation::TransmissionTable tr = site_transmission();
  const std::size_t n = 2000;
  const auto samples =
      primary_samples(table, tr, lambda_nm, n, false, h0_m - obs_m, telescope_z_m, 32);
  const double h_c = obs_m + telescope_z_m;

  std::vector<double> below(n, 0.0);
  std::vector<double> all(n, 0.0);
  std::size_t upward_rows = 0;
  for (std::size_t i = 0; i < n; ++i) {
    for (const Sample &sample : samples[i]) {
      all[i] += sample.w;
      if (sample.zem < h_c) {
        below[i] += sample.w;
        upward_rows += sample.cz > 0.0 ? 1 : 0;
      }
    }
  }
  CHECK(upward_rows > 0);

  LidarGeometry lower;
  lower.h_c = h_c;
  lower.h_lo = obs_m + 1e-3;
  lower.h_hi = h_c - 1e-3; // stop 1 mm short of the centre (the integrand is 0/0 at h_c)
  const double analytic_below = lidar_yield(table, tr, lambda_nm, h0_m, lower, true);
  const auto [mean_below, error_below] = mean_and_error(below);
  std::fprintf(stderr, "downward, below telescope: MC %.6e +- %.2e, lidar [obs, h_c] %.6e\n",
               mean_below, error_below, analytic_below);
  CHECK(std::abs(mean_below - analytic_below) <= 4.0 * error_below);

  LidarGeometry full;
  full.h_c = h_c;
  full.h_lo = obs_m + 1e-3;
  full.h_hi = h0_m;
  const double analytic_full = lidar_yield(table, tr, lambda_nm, h0_m, full, true);
  const auto [mean_all, error_all] = mean_and_error(all);
  std::fprintf(stderr, "downward, whole path: MC %.6e +- %.2e, lidar %.6e\n", mean_all, error_all,
               analytic_full);
  CHECK(std::abs(mean_all - analytic_full) <= 4.0 * error_all);
  CHECK(mean_all > mean_below);
}

// Mixed chunks: upward, downward and horizontal primaries into two spheres (one above the
// ground). The output does not depend on the chunk size or on how the chunks are split (the
// draws are keyed on the index of the primary). Horizontal primaries give no scattered photons.
void test_mixed_directions_chunk_invariance() {
  const obdeect::propagation::ScatteringTable table(exponential_table_text(0.05, 7500.0));
  const obdeect::propagation::TransmissionTable tr = site_transmission();
  obdeect::propagation::ScatteringConfig config;
  config.enabled = true;
  config.points_per_photon = 8;
  const std::vector<obdeect::propagation::ScatterTelescope> sphere = {
      {3, distance_m, 0.0, telescope_z_m, radius_m}, {9, -800.0, 1200.0, 100.0, 6.0}};
  const std::size_t n = 300;
  obdeect::stream::PhotonChunk all;
  all.frame = obdeect::stream::Frame::sky;
  all.resize(n, mask_of({Column::x, Column::y, Column::z, Column::cx, Column::cy, Column::cz,
                         Column::t, Column::w, Column::wavelength}));
  for (std::size_t r = 0; r < n; ++r) {
    const double phi = 0.37 * static_cast<double>(r);
    const double cx = r % 3 == 2 ? 1.0 : 0.2 * std::cos(1.3 * phi);
    const double cy = r % 3 == 2 ? 0.0 : 0.2 * std::sin(1.3 * phi);
    const double cz_magnitude = std::sqrt(std::max(0.0, 1.0 - cx * cx - cy * cy));
    double cz = r % 3 == 0 ? cz_magnitude : -cz_magnitude;
    if (r % 3 == 2) {
      cz = 0.0; // horizontal
    }
    all[Column::x][r] = static_cast<float>(200.0 * std::cos(phi));
    all[Column::y][r] = static_cast<float>(200.0 * std::sin(phi));
    all[Column::z][r] = static_cast<float>(r % 3 == 0 ? 1000.0 + 50.0 * r : 5000.0 + 80.0 * r);
    all[Column::cx][r] = static_cast<float>(cx);
    all[Column::cy][r] = static_cast<float>(cy);
    all[Column::cz][r] = static_cast<float>(cz);
    all[Column::t][r] = static_cast<float>(r);
    all[Column::w][r] = 2.0F;
    all[Column::wavelength][r] = static_cast<float>(354 + static_cast<int>(r % 3));
  }

  const auto slice = [&](std::size_t begin, std::size_t end) {
    obdeect::stream::PhotonChunk part;
    part.frame = obdeect::stream::Frame::sky;
    part.first_index = begin;
    part.resize(end - begin, all.mask());
    for (std::uint32_t c = 0; c < obdeect::stream::n_columns; ++c) {
      if (all.has(static_cast<Column>(c))) {
        for (std::size_t r = begin; r < end; ++r) {
          part.columns[c][r - begin] = all.columns[c][r];
        }
      }
    }
    return part;
  };
  const auto flatten = [](const std::vector<std::vector<obdeect::stream::PhotonChunk>> &lists) {
    std::vector<std::vector<float>> out(lists.size());
    for (std::size_t t = 0; t < lists.size(); ++t) {
      for (const auto &piece : lists[t]) {
        for (std::size_t row = 0; row < piece.rows(); ++row) {
          for (const auto column : obdeect::propagation::scatter_output_columns) {
            out[t].push_back(piece[column][row]);
          }
        }
      }
    }
    return out;
  };
  const auto run_split = [&](const std::vector<std::size_t> &edges) {
    std::vector<std::vector<obdeect::stream::PhotonChunk>> lists;
    for (std::size_t k = 0; k + 1 < edges.size(); ++k) {
      obdeect::propagation::scatter_chunk(config, table, tr, sphere, slice(edges[k], edges[k + 1]),
                                          seed, 4, edges[k], lists);
    }
    return flatten(lists);
  };

  std::vector<std::vector<obdeect::stream::PhotonChunk>> whole;
  obdeect::propagation::scatter_chunk(config, table, tr, sphere, all, seed, 4, 0, whole);
  const auto reference = flatten(whole);
  std::size_t total = 0;
  for (const auto &list : reference) {
    total += list.size();
  }
  CHECK(total > 0);
  CHECK(run_split({0, 70, 300}) == reference);
  CHECK(run_split({0, 1, 2, 3, 50, 51, 300}) == reference);
  std::vector<std::size_t> rows_one;
  for (std::size_t r = 0; r <= n; ++r) {
    rows_one.push_back(r);
  }
  CHECK(run_split(rows_one) == reference);

  // Horizontal primaries alone: nothing is scattered.
  obdeect::stream::PhotonChunk horizontal = slice(2, 3);
  std::vector<std::vector<obdeect::stream::PhotonChunk>> none;
  obdeect::propagation::scatter_chunk(config, table, tr, sphere, horizontal, seed, 4, 2, none);
  std::size_t rows = 0;
  for (const auto &list : none) {
    for (const auto &piece : list) {
      rows += piece.rows();
    }
  }
  CHECK(rows == 0);
}

} // namespace

// Transmission table of the exponential atmosphere tau_T(h) = k (exp(-obs/scale) - exp(-h/scale)):
// the depth from the observation level up to h (the table's convention), with extinction
// coefficient k exp(-h/scale) / scale. Heights 3 to 60 km in 1 km steps, wavelengths 354..356 nm.
std::string exponential_transmission_text(double k, double scale_m) {
  std::ostringstream text;
  text.precision(17);
  text << "# H2= 2.000, H1=";
  for (int km = 3; km <= 60; ++km) {
    text << ' ' << km;
  }
  text << "\n";
  for (int wl = 354; wl <= 356; ++wl) {
    text << wl;
    for (int km = 3; km <= 60; ++km) {
      text << ' ' << k * (std::exp(-obs_m / scale_m) - std::exp(-1000.0 * km / scale_m));
    }
    text << "\n";
  }
  return text.str();
}

// Sphere runs, horizontal primaries (docs/propagation/scattering.md, "Next-event estimation"). A
// horizontal beam (weight 1) at the telescope's height h0, emitted at the origin along +x. Its
// extinction is the scattering table's (central difference at h0), alpha; the scattering
// probability per metre is alpha exp(-alpha s), truncated at exp(-D) = 1e-9. The scattered photon
// goes to the telescope centre at (3000, 2000) m, horizontal, so its transmission is the chord
// integral alpha_T d with alpha_T the transmission table's coefficient at h0. The expected weight
// per primary is
//   W = int_0^{s_end} alpha exp(-alpha s) P(cos theta) Omega(d) exp(-alpha_T d) ds,
// with P the Rayleigh phase (no aerosol), cos theta = (3000 - s) / d, d(s) the distance to the
// centre, Omega the solid angle of the sphere and s_end = 20.72 / alpha. The per-primary totals of
// scatter_chunk average to W (Monte Carlo, the standard error is reported in the check).
void test_horizontal_beam_against_integral() {
  constexpr double k = 0.3, scale = 8000.0;
  const double h0 = 10000.0;
  const double tel_x = 3000.0, tel_y = 2000.0, tel_z = h0 - obs_m;
  const obdeect::propagation::ScatteringTable table(exponential_table_text(k, scale));
  const obdeect::propagation::TransmissionTable tr(
      exponential_transmission_text(k, scale), obs_m,
      obdeect::propagation::WavelengthInterpolation::linear);
  const double lambda = lambda_nm;
  const double alpha = 0.5 * (table.state<double>(lambda, h0 - 1.0).tau_mol -
                              table.state<double>(lambda, h0 + 1.0).tau_mol);
  const double alpha_t = tr.extinction_coefficient<double>(lambda, h0);
  // Table nodes every 0.5 km (scattering) and 1 km (transmission): log-linear interpolation.
  CHECK_NEAR(alpha, k / scale * std::exp(-h0 / scale), 1e-3 * alpha);
  CHECK_NEAR(alpha_t, alpha, 3e-2 * alpha);
  const double s_end = -std::log(1e-9) / alpha;
  const auto integrand = [&](double s) {
    // The scattering point is at the telescope's height: the distance is horizontal.
    const double dx = tel_x - s, dy = tel_y;
    const double d = std::sqrt(dx * dx + dy * dy);
    const double cos_theta = dx / d;
    const double ratio = radius_m / d;
    const double solid = 2.0 * std::numbers::pi * (1.0 - std::sqrt(1.0 - ratio * ratio));
    return alpha * std::exp(-alpha * s) * obdeect::propagation::rayleigh_phase(cos_theta) * solid *
           std::exp(-alpha_t * d);
  };
  const double expected = simpson(integrand, 0.0, s_end, 200000);

  obdeect::propagation::ScatteringConfig config;
  config.enabled = true;
  config.points_per_photon = 8;
  config.sphere_geometry = true;
  const std::vector<obdeect::propagation::ScatterTelescope> sphere = {
      {1, tel_x, tel_y, tel_z, radius_m}};
  const std::size_t n = 100000;
  std::vector<double> totals(n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    obdeect::stream::PhotonChunk chunk;
    chunk.frame = obdeect::stream::Frame::sky;
    chunk.first_index = i;
    chunk.resize(1, mask_of({Column::x, Column::y, Column::z, Column::cx, Column::cy, Column::cz,
                             Column::t, Column::w, Column::wavelength}));
    chunk[Column::z][0] = static_cast<float>(tel_z);
    chunk[Column::cx][0] = 1.0F;
    chunk[Column::cz][0] = 0.0F;
    chunk[Column::w][0] = 1.0F;
    chunk[Column::wavelength][0] = static_cast<float>(lambda);
    std::vector<std::vector<obdeect::stream::PhotonChunk>> lists;
    obdeect::propagation::scatter_chunk(config, table, tr, sphere, chunk, seed, 1, i, lists);
    for (const auto &piece : lists.at(0)) {
      for (const float w : piece[Column::w]) {
        totals[i] += static_cast<double>(w);
      }
    }
  }
  double mean = 0.0;
  for (const double t : totals) {
    mean += t;
  }
  mean /= static_cast<double>(n);
  double var = 0.0;
  for (const double t : totals) {
    var += (t - mean) * (t - mean);
  }
  const double sem = std::sqrt(var / static_cast<double>(n - 1) / static_cast<double>(n));
  CHECK(expected > 0.0);
  CHECK(mean > 0.0);
  CHECK(std::abs(mean - expected) <= 4.0 * sem + 1e-12);
  std::fprintf(stderr, "horizontal beam: mean %.6g expected %.6g sem %.3g\n", mean, expected, sem);

  // Plane runs: horizontal primaries are not scattered (cz = 0 skipped, as before).
  obdeect::propagation::ScatteringConfig plane = config;
  plane.sphere_geometry = false;
  obdeect::stream::PhotonChunk chunk;
  chunk.frame = obdeect::stream::Frame::sky;
  chunk.resize(1, mask_of({Column::x, Column::y, Column::z, Column::cx, Column::cy, Column::cz,
                           Column::t, Column::w, Column::wavelength}));
  chunk[Column::z][0] = static_cast<float>(tel_z);
  chunk[Column::cx][0] = 1.0F;
  chunk[Column::w][0] = 1.0F;
  chunk[Column::wavelength][0] = static_cast<float>(lambda);
  std::vector<std::vector<obdeect::stream::PhotonChunk>> lists;
  obdeect::propagation::scatter_chunk(plane, table, tr, sphere, chunk, seed, 1, 0, lists);
  std::size_t rows = 0;
  for (const auto &piece : lists.at(0)) {
    rows += piece.rows();
  }
  CHECK(rows == 0);
}

// Sphere runs: the mixed population (horizontal, near-horizontal and steep, downward and upward,
// over several telescopes) gives the same photons for any split of the chunk and any first index
// offset of the pieces (the draws are keyed on the primary's index).
void test_horizontal_mixed_chunk_invariance() {
  const obdeect::propagation::ScatteringTable table(exponential_table_text(0.3, 8000.0));
  const obdeect::propagation::TransmissionTable tr(
      exponential_transmission_text(0.3, 8000.0), obs_m,
      obdeect::propagation::WavelengthInterpolation::linear);
  obdeect::propagation::ScatteringConfig config;
  config.enabled = true;
  config.points_per_photon = 6;
  config.sphere_geometry = true;
  const std::vector<obdeect::propagation::ScatterTelescope> sphere = {
      {1, 3000.0, 2000.0, 10000.0 - obs_m, radius_m}, {2, -4000.0, 0.0, 9000.0 - obs_m, radius_m}};
  const double cz_values[] = {0.0, 0.05, -0.05, -0.5, 0.7, -1.0, 0.0, 0.09};
  const std::size_t n = 40;
  obdeect::stream::PhotonChunk all;
  all.frame = obdeect::stream::Frame::sky;
  all.resize(n, mask_of({Column::x, Column::y, Column::z, Column::cx, Column::cy, Column::cz,
                         Column::t, Column::w, Column::wavelength}));
  for (std::size_t r = 0; r < n; ++r) {
    const double cz = cz_values[r % 8];
    const double c_xy = std::sqrt(std::max(0.0, 1.0 - cz * cz));
    const double phi = 0.3 * static_cast<double>(r);
    all[Column::x][r] = static_cast<float>(100.0 * static_cast<double>(r % 5));
    all[Column::y][r] = static_cast<float>(50.0 * static_cast<double>(r % 3));
    all[Column::z][r] = static_cast<float>(cz == 0.0 ? 10000.0 - obs_m : 30000.0 - obs_m);
    all[Column::cx][r] = static_cast<float>(c_xy * std::cos(phi));
    all[Column::cy][r] = static_cast<float>(c_xy * std::sin(phi));
    all[Column::cz][r] = static_cast<float>(cz);
    all[Column::w][r] = 1.0F + static_cast<float>(r % 4);
    all[Column::wavelength][r] = static_cast<float>(355.0 + static_cast<double>(r % 2));
  }
  // The cz column must match cx, cy: recompute cx, cy snapped to cz (stored float).
  for (std::size_t r = 0; r < n; ++r) {
    obdeect::stream::snap_direction_to_cz(all[Column::cx][r], all[Column::cy][r],
                                          all[Column::cz][r]);
  }
  // Photon by photon (all columns of a photon, then the next one): independent of the pieces.
  const auto flatten = [](const std::vector<std::vector<obdeect::stream::PhotonChunk>> &lists) {
    std::vector<float> values;
    for (const auto &list : lists) {
      for (const auto &piece : list) {
        for (std::size_t r = 0; r < piece.rows(); ++r) {
          for (const Column c : obdeect::propagation::scatter_output_columns) {
            values.push_back(piece[c][r]);
          }
        }
      }
    }
    return values;
  };
  std::vector<std::vector<obdeect::stream::PhotonChunk>> whole;
  obdeect::propagation::scatter_chunk(config, table, tr, sphere, all, seed, 3, 0, whole);
  // Pieces of 7 and 33 rows (first_index follows the rows).
  std::vector<std::vector<obdeect::stream::PhotonChunk>> split;
  std::size_t first = 0;
  for (const std::size_t size : {std::size_t{7}, std::size_t{33}}) {
    obdeect::stream::PhotonChunk piece;
    piece.frame = obdeect::stream::Frame::sky;
    piece.resize(size, all.mask());
    for (std::size_t r = 0; r < size; ++r) {
      for (std::uint32_t c = 0; c < obdeect::stream::n_columns; ++c) {
        if (all.has(static_cast<Column>(c))) {
          piece.columns[c][r] = all.columns[c][first + r];
        }
      }
    }
    obdeect::propagation::scatter_chunk(config, table, tr, sphere, piece, seed, 3, first, split);
    first += size;
  }
  const std::vector<float> a = flatten(whole);
  const std::vector<float> b = flatten(split);
  CHECK(!a.empty());
  CHECK(a == b);
}

// Sphere runs keep the steep primaries as in plane runs: the photons agree with the plane kernel
// (same draws; only the transmission of points within 0.1 of the horizontal differs, by the
// quadrature error of the chord).
void test_sphere_flag_matches_plane_for_steep_primaries() {
  const obdeect::propagation::ScatteringTable table(exponential_table_text(0.3, 8000.0));
  const obdeect::propagation::TransmissionTable tr(
      exponential_transmission_text(0.3, 8000.0), obs_m,
      obdeect::propagation::WavelengthInterpolation::linear);
  const std::vector<obdeect::propagation::ScatterTelescope> sphere = {
      {1, distance_m, 0.0, 0.0, radius_m}};
  obdeect::propagation::ScatteringConfig plane;
  plane.enabled = true;
  plane.points_per_photon = 8;
  obdeect::propagation::ScatteringConfig spherical = plane;
  spherical.sphere_geometry = true;
  double sum_plane = 0.0, sum_sphere = 0.0;
  std::size_t count_plane = 0, count_sphere = 0;
  for (std::size_t i = 0; i < 500; ++i) {
    obdeect::stream::PhotonChunk chunk = vertical_primary(i, 50000.0 - obs_m, false, lambda_nm);
    std::vector<std::vector<obdeect::stream::PhotonChunk>> a, b;
    obdeect::propagation::scatter_chunk(plane, table, tr, sphere, chunk, seed, 1, i, a);
    obdeect::propagation::scatter_chunk(spherical, table, tr, sphere, chunk, seed, 1, i, b);
    for (const auto &piece : a.at(0)) {
      count_plane += piece.rows();
      for (const float w : piece[Column::w]) {
        sum_plane += static_cast<double>(w);
      }
    }
    for (const auto &piece : b.at(0)) {
      count_sphere += piece.rows();
      for (const float w : piece[Column::w]) {
        sum_sphere += static_cast<double>(w);
      }
    }
  }
  CHECK(count_plane == count_sphere);
  CHECK(sum_plane > 0.0);
  CHECK_NEAR(sum_sphere, sum_plane, 1e-7 * sum_plane);
}

int main() {
  return run_checks([] {
    test_parsing_rules();
    test_tabulated_phase_matches_hg();
    test_depolarisation();
    test_wavelength_interpolation();
    test_air_timing_adds_straight_path_delay();
    test_air_delay_near_horizontal();
    test_phase_functions();
    test_zero_optical_depth();
    test_vertical_beam_against_integral_and_step_sum();
    test_example_table_against_integral();
    test_determinism_across_chunk_splits();
    test_rejects_invalid_input();
    test_scattered_time_is_at_scattering_point();
    test_altitude_at_depth_against_bisection();
    test_state_rejects_bad_arguments();
    test_rejects_missing_and_non_finite_columns();
    test_rejects_huge_table_wavelength();
    test_rejects_infinite_radius_and_nan_columns();
    test_upward_vertical_laser_against_lidar_integral();
    test_primaries_at_the_observation_level();
    test_downward_scattering_below_telescope();
    test_mixed_directions_chunk_invariance();
    test_horizontal_beam_against_integral();
    test_horizontal_mixed_chunk_invariance();
    test_sphere_flag_matches_plane_for_steep_primaries();
  });
}
