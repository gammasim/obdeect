#include "check.hpp"
#include "stream_fixtures.hpp"

#include "obdeect/propagation/pipeline.hpp"
#include "obdeect/propagation/streams.hpp"
#include "obdeect/propagation/thinning.hpp"
#include "obdeect/propagation/transmission.hpp"
#include "obdeect/propagation/wavelength.hpp"

#include "obdeect/stream/photons.hpp"
#include "obdeect/stream/random.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using namespace obdeect_test;

using obdeect::stream::Column;

constexpr std::uint64_t seed = 20261107;

std::uint32_t mask_of(std::initializer_list<Column> columns) {
  std::uint32_t mask = 0;
  for (const Column c : columns) {
    mask |= obdeect::stream::column_bit(c);
  }
  return mask;
}

void test_envelope() {
  const obdeect::propagation::Envelope envelope({300.0, 400.0, 500.0}, {0.0, 0.5, 1.0});
  CHECK_NEAR(envelope(300.0), 0.0, 0.0);
  CHECK_NEAR(envelope(350.0), 0.25, 1e-15);
  CHECK_NEAR(envelope(450.0), 0.75, 1e-15);
  CHECK_NEAR(envelope(500.0), 1.0, 0.0);
  CHECK(throws_with([] { obdeect::propagation::Envelope bad({300.0, 300.0}, {0.1, 0.2}); },
                    "envelope wavelengths must be strictly increasing"));
  CHECK(throws_with([] { obdeect::propagation::Envelope bad({300.0, 400.0}, {0.1, std::nan("")}); },
                    "envelope values must be finite and within [0, 1]"));
  CHECK(throws_with([] { obdeect::propagation::Envelope bad({300.0, std::nan("")}, {0.1, 0.2}); },
                    "envelope"));
  CHECK(throws_with([] { obdeect::propagation::Envelope bad({300.0, 400.0}, {0.1, 1.5}); },
                    "envelope values must be finite and within [0, 1]"));
}

// The wavelength range must be finite, with 1 <= lo <= hi <= 2^24.
void test_wavelength_range_validation() {
  obdeect::propagation::WavelengthRange{250.0, 700.0}.validate();
  obdeect::propagation::WavelengthRange{1.0, obdeect::propagation::max_exact_wavelength_nm}
      .validate();
  constexpr double inf = obdeect_test::kInf;
  CHECK(throws_with([] { (void)obdeect::propagation::WavelengthRange{250.0, inf}.validate(); },
                    "wavelength range needs finite 1 <= lo <= hi <= 2^24"));
  CHECK(throws_with(
      [] { (void)obdeect::propagation::WavelengthRange{std::nan(""), 700.0}.validate(); },
      "wavelength range needs finite 1 <= lo <= hi <= 2^24"));
  CHECK(throws_with([] { (void)obdeect::propagation::WavelengthRange{-inf, 700.0}.validate(); },
                    "wavelength range needs finite 1 <= lo <= hi <= 2^24"));
  CHECK(throws_with([] { (void)obdeect::propagation::WavelengthRange{0.5, 700.0}.validate(); },
                    "wavelength range needs finite 1 <= lo <= hi <= 2^24"));
  CHECK(throws_with([] { (void)obdeect::propagation::WavelengthRange{700.0, 699.0}.validate(); },
                    "wavelength range needs finite 1 <= lo <= hi <= 2^24"));
  // lo == hi: a fixed wavelength (monochromatic light source), assigned as lo.
  obdeect::propagation::WavelengthRange{355.0, 355.0}.validate();
  {
    obdeect::stream::PhotonChunk fixed;
    fixed.resize(16, mask_of({Column::x, Column::y, Column::cx, Column::cy, Column::t, Column::w,
                              Column::wavelength}));
    obdeect::propagation::assign_wavelengths(fixed, {355.0, 355.0}, seed, 0, 0);
    for (const float lambda : fixed[Column::wavelength])
      CHECK(lambda == 355.0F);
  }
  CHECK(throws_with([] { (void)obdeect::propagation::WavelengthRange{250.0, 1e10}.validate(); },
                    "wavelength range needs finite 1 <= lo <= hi <= 2^24"));
  // The largest allowed range draws wavelengths in [1, 2^24).
  obdeect::stream::PhotonChunk chunk;
  chunk.resize(4096, mask_of({Column::x, Column::y, Column::cx, Column::cy, Column::t, Column::w,
                              Column::wavelength}));
  obdeect::propagation::assign_wavelengths(
      chunk, {1.0, obdeect::propagation::max_exact_wavelength_nm}, seed, 0, 0);
  bool exact = true;
  for (const float lambda : chunk[Column::wavelength]) {
    exact = exact && lambda >= 1.0F &&
            lambda < static_cast<float>(obdeect::propagation::max_exact_wavelength_nm);
  }
  CHECK(exact);
}

// Non-finite or out-of-range probabilities and weights are rejected, never thinned to zero.
void test_non_finite_acceptance_rejected() {
  const double nan = std::nan("");
  obdeect::stream::PhotonChunk chunk;
  chunk.resize(3, mask_of({Column::x, Column::y, Column::cx, Column::cy, Column::t, Column::w,
                           Column::wavelength}));
  for (std::size_t r = 0; r < 3; ++r) {
    chunk[Column::w][r] = 2.0F;
  }
  CHECK(throws_with(
      [&] {
        (void)obdeect::propagation::thin_chunk(chunk, std::vector<double>{0.5, nan, 0.5}, seed, 0,
                                               0, 0, true);
      },
      "acceptance must be within [0, 1]"));
  CHECK(throws_with(
      [&] {
        (void)obdeect::propagation::thin_chunk(chunk, std::vector<double>{0.5, 0.5}, seed, 0, 0, 0,
                                               true);
      },
      "acceptance needs one value per row"));
  CHECK(throws_with(
      [&] {
        (void)obdeect::propagation::thin_chunk(chunk, std::vector<double>{0.5, 1.5, 0.5}, seed, 0,
                                               0, 0, true);
      },
      "acceptance must be within [0, 1]"));
  obdeect::stream::PhotonChunk weighted = chunk;
  CHECK(throws_with(
      [&] {
        (void)obdeect::propagation::weight_chunk(weighted, std::vector<double>{0.5, nan, 0.5},
                                                 true);
      },
      "acceptance must be within [0, 1]"));
  CHECK(throws_with(
      [&] {
        (void)obdeect::propagation::weight_chunk(weighted, std::vector<double>{0.5, 0.5}, true);
      },
      "acceptance needs one value per row"));
  // Nothing changed by the rejected calls.
  CHECK(weighted[Column::w][0] == 2.0F && weighted[Column::w][1] == 2.0F);
  CHECK(!weighted.has(Column::p));

  obdeect::stream::PhotonChunk bad_weight = chunk;
  bad_weight[Column::w][1] = std::numeric_limits<float>::quiet_NaN();
  CHECK(throws_with(
      [&] {
        (void)obdeect::propagation::weight_chunk(bad_weight, std::vector<double>{0.5, 0.5, 0.5},
                                                 false);
      },
      "bunch weight must be finite and non-negative"));
  bad_weight[Column::w][1] = std::numeric_limits<float>::infinity();
  CHECK(throws_with(
      [&] {
        (void)obdeect::propagation::weight_chunk(bad_weight, std::vector<double>{0.5, 0.5, 0.5},
                                                 false);
      },
      "bunch weight must be finite and non-negative"));
  CHECK(throws_with(
      [&] {
        (void)obdeect::propagation::thin_chunk(bad_weight, std::vector<double>{0.5, 0.5, 0.5}, seed,
                                               0, 0, 0, true);
      },
      "bunch weight must be within [0, max_bunch_photons]"));
}

// Wavelengths follow density ~ 1/lambda^2 on [lo, hi]: P(lambda < x) analytic.
void test_wavelength_distribution() {
  const obdeect::propagation::WavelengthRange range{200.0, 700.0};
  const std::size_t n = 65536;
  obdeect::stream::PhotonChunk chunk;
  chunk.first_index = 0;
  chunk.resize(n, mask_of({Column::x, Column::y, Column::cx, Column::cy, Column::t, Column::w,
                           Column::wavelength}));
  obdeect::propagation::assign_wavelengths(chunk, range, seed, 1, 2);
  std::size_t below = 0;
  bool inside = true;
  for (const float lambda : chunk[Column::wavelength]) {
    inside = inside && lambda >= 200.0F && lambda <= 700.0F;
    below += lambda < 300.0F ? 1U : 0U;
  }
  CHECK(inside);
  const double p = (1.0 / 200.0 - 1.0 / 300.0) / (1.0 / 200.0 - 1.0 / 700.0);
  const double sigma = std::sqrt(p * (1.0 - p) / static_cast<double>(n));
  CHECK_NEAR(static_cast<double>(below) / static_cast<double>(n), p, 4.0 * sigma);

  // Same keys, same wavelengths; existing wavelengths are kept.
  obdeect::stream::PhotonChunk again = chunk;
  again[Column::wavelength].assign(n, 0.0F);
  obdeect::propagation::assign_wavelengths(again, range, seed, 1, 2);
  CHECK(again[Column::wavelength] == chunk[Column::wavelength]);
  again[Column::wavelength][0] = 350.0F;
  obdeect::propagation::assign_wavelengths(again, range, seed, 1, 2);
  CHECK(again[Column::wavelength][0] == 350.0F);
}

// Draws that float32 would round up to the upper bound stay below it.
void test_wavelength_below_upper_bound() {
  obdeect::stream::PhotonChunk chunk;
  chunk.resize(4096, mask_of({Column::x, Column::y, Column::cx, Column::cy, Column::t, Column::w,
                              Column::wavelength}));
  // float32 spacing at 900 nm is 6e-5 nm: many draws of this range are nearest to 900.
  obdeect::propagation::assign_wavelengths(chunk, {899.9999, 900.0}, seed, 0, 0);
  bool below = true;
  for (const float lambda : chunk[Column::wavelength]) {
    below = below && lambda < 900.0F && lambda > 899.999F;
  }
  CHECK(below);
}

// Binomial(floor(w), p) + Bernoulli(frac(w) p): mean and variance from the draws.
void test_surviving_photons_moments() {
  const double w = 3.5;
  const double p = 0.3;
  const std::uint64_t n = 400000;
  double sum = 0.0;
  double sum_sq = 0.0;
  for (std::uint64_t i = 0; i < n; ++i) {
    const obdeect::stream::DrawKey key{seed, obdeect::propagation::stage_atmosphere, 7, 3,
                                       i,    obdeect::propagation::stream_thinning};
    const auto k = static_cast<double>(obdeect::propagation::surviving_photons(w, p, key));
    sum += k;
    sum_sq += k * k;
  }
  const double mean = sum / static_cast<double>(n);
  const double variance = sum_sq / static_cast<double>(n) - mean * mean;
  const double expected_mean = w * p;
  const double expected_variance = 3.0 * p * (1.0 - p) + 0.5 * p * (1.0 - 0.5 * p);
  CHECK_NEAR(mean, expected_mean, 4.0 * std::sqrt(expected_variance / static_cast<double>(n)));
  CHECK_NEAR(variance, expected_variance, 0.01);
  // At full acceptance the whole photons survive and the fractional trial keeps its lane.
  const obdeect::stream::DrawKey key{seed, obdeect::propagation::stage_atmosphere, 0, 0,
                                     0,    obdeect::propagation::stream_thinning};
  CHECK(obdeect::propagation::surviving_photons(5.0, 0.0, key) == 0);
  CHECK(obdeect::propagation::surviving_photons(5.0, 1.0, key) == 5);
  CHECK(obdeect::propagation::surviving_photons(5.5, 1.0, key) == 6);
  for (std::uint64_t whole = 0; whole < 9; ++whole) {
    for (double fraction : {0.25, 0.75}) {
      const auto draws = obdeect::stream::uniform4(key, static_cast<std::uint32_t>(whole / 4));
      const auto expected = whole + (draws[whole % 4] < fraction ? 1U : 0U);
      const double weight = static_cast<double>(whole) + fraction;
      CHECK(obdeect::propagation::surviving_photons(weight, 0.0, key) == 0);
      CHECK(obdeect::propagation::surviving_photons(weight, 1.0, key) == expected);
    }
  }
}

// Build a chunk of n photons with deterministic columns, starting at photon `offset`.
obdeect::stream::PhotonChunk make_input(std::size_t offset, std::size_t n) {
  obdeect::stream::PhotonChunk chunk;
  chunk.first_index = offset;
  chunk.resize(n, mask_of({Column::x, Column::y, Column::cx, Column::cy, Column::t, Column::w,
                           Column::zem, Column::wavelength}));
  for (std::size_t r = 0; r < n; ++r) {
    const std::size_t i = offset + r;
    chunk[Column::x][r] = static_cast<float>(i % 97);
    chunk[Column::y][r] = static_cast<float>(i % 89);
    chunk[Column::cx][r] = static_cast<float>(0.4 * std::sin(0.001 * static_cast<double>(i)));
    chunk[Column::cy][r] = static_cast<float>(0.4 * std::cos(0.0013 * static_cast<double>(i)));
    chunk[Column::t][r] = static_cast<float>(i % 13);
    chunk[Column::w][r] = static_cast<float>(1.0 + static_cast<double>(i % 4) * 2.5);
    chunk[Column::zem][r] = static_cast<float>(2500.0 + static_cast<double>(i % 7) * 1000.0);
    chunk[Column::wavelength][r] = 0.0F;
  }
  return chunk;
}

// Thinned mode on 10^6 rows: the number of output photons is Binomial-sum with analytic
// mean and variance. Weighted mode gives the same mean.
void test_thinning_statistics() {
  const std::size_t total = 1000000;
  const std::size_t chunk_rows = obdeect::stream::max_chunk_rows;
  double expected_mean = 0.0;
  double expected_variance = 0.0;
  std::uint64_t thinned_count = 0;
  double weighted_sum = 0.0;
  std::uint64_t out_index = 0;
  for (std::size_t offset = 0; offset < total; offset += chunk_rows) {
    const std::size_t rows = std::min(chunk_rows, total - offset);
    obdeect::stream::PhotonChunk in = make_input(offset, rows);
    std::vector<double> p(rows);
    for (std::size_t r = 0; r < rows; ++r) {
      const double x = std::fmod(static_cast<double>(offset + r) * 0.6180339887, 1.0);
      p[r] = 0.1 + 0.8 * x;
      const double w = in[Column::w][r];
      const double whole = std::floor(w);
      const double frac = w - whole;
      expected_mean += w * p[r];
      expected_variance += whole * p[r] * (1.0 - p[r]) + frac * p[r] * (1.0 - frac * p[r]);
    }
    obdeect::stream::PhotonChunk weighted = in;
    obdeect::propagation::weight_chunk(weighted, p, false);
    for (const float w : weighted[Column::w]) {
      weighted_sum += static_cast<double>(w);
    }
    for (const auto &chunk : obdeect::propagation::thin_chunk(in, p, seed, 3, 5, out_index, true)) {
      thinned_count += chunk.rows();
      out_index += chunk.rows();
      for (const float w : chunk[Column::w]) {
        CHECK(w == 1.0F);
      }
    }
  }
  const double sigma = std::sqrt(expected_variance);
  CHECK_NEAR(static_cast<double>(thinned_count), expected_mean, 4.0 * sigma);
  CHECK_NEAR(weighted_sum, expected_mean, 1e-3 * expected_mean);
  CHECK_NEAR(static_cast<double>(thinned_count), weighted_sum, 4.0 * sigma);
  std::fprintf(stderr, "thinned %llu, expected %.1f +- %.1f, weighted sum %.1f\n",
               static_cast<unsigned long long>(thinned_count), expected_mean, sigma, weighted_sum);
}

// The output does not depend on how the input is split into chunks.
void test_chunk_size_determinism() {
  const auto table = obdeect::propagation::TransmissionTable::from_file(
      std::string(OBDEECT_PROPAGATION_TEST_DATA_DIR) + "/atm_trans_2000_1_10_0_0_2000.dat", 2000.0,
      obdeect::propagation::WavelengthInterpolation::floor);
  const auto depths = table.telescope_depths(2030.0, 28.0);
  const obdeect::propagation::Envelope envelope({200.0, 800.0}, {0.9, 0.3});
  obdeect::propagation::ExtinctionSettings settings;
  settings.table = &table;
  settings.depths = &depths;
  settings.envelope = &envelope;
  settings.wavelengths = {250.0, 700.0};
  settings.seed = seed;
  settings.event = 11;
  settings.telescope = 4;
  settings.weighted = false;

  const std::size_t total = 200000;
  auto run = [&](std::size_t slice_rows) {
    std::vector<std::vector<float>> columns(obdeect::stream::n_columns);
    std::uint64_t out_index = 0;
    for (std::size_t offset = 0; offset < total; offset += slice_rows) {
      const std::size_t rows = std::min(slice_rows, total - offset);
      auto outputs = obdeect::propagation::apply_extinction_chunk(make_input(offset, rows),
                                                                  settings, out_index);
      for (const auto &chunk : outputs) {
        for (std::uint32_t c = 0; c < obdeect::stream::n_columns; ++c) {
          if (chunk.has(static_cast<Column>(c))) {
            columns[c].insert(columns[c].end(), chunk.columns[c].begin(), chunk.columns[c].end());
          }
        }
        out_index += chunk.rows();
      }
    }
    return columns;
  };
  const auto small = run(1000);
  const auto large = run(obdeect::stream::max_chunk_rows);
  CHECK(!small[static_cast<std::uint32_t>(Column::x)].empty());
  for (std::uint32_t c = 0; c < obdeect::stream::n_columns; ++c) {
    CHECK(small[c] == large[c]);
  }
}

} // namespace

int main() {
  return run_checks([] {
    test_envelope();
    test_wavelength_range_validation();
    test_non_finite_acceptance_rejected();
    test_wavelength_distribution();
    test_wavelength_below_upper_bound();
    test_surviving_photons_moments();
    test_thinning_statistics();
    test_chunk_size_determinism();
  });
}
