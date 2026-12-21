#include "check.hpp"
#include "stream_fixtures.hpp"

#include "obdeect/propagation/extinction.hpp"
#include "obdeect/propagation/pipeline.hpp"
#include "obdeect/propagation/streams.hpp"
#include "obdeect/propagation/thinning.hpp"
#include "obdeect/propagation/transmission.hpp"
#include "obdeect/propagation/wavelength.hpp"

#include "obdeect/stream/photons.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using namespace obdeect_test;

using obdeect::stream::Column;

constexpr std::uint64_t seed = 20261107;

// Constant optical depth 0.5 above 3 km, zero at the observation level (rows 200 to 999 nm: a
// wavelength outside them is an error).
obdeect::propagation::TransmissionTable constant_table() {
  std::string text = "# H2= 2.000, H1=    3.000     4.000\n";
  for (int wavelength = 200; wavelength < 1000; ++wavelength) {
    text += std::to_string(wavelength) + " 0.5 0.5\n";
  }
  return obdeect::propagation::TransmissionTable(
      text, 2000.0, obdeect::propagation::WavelengthInterpolation::floor);
}

// n photons, straight down (cx = cy = 0, cz = -1), zem 3500 m, weight 1, all at `wavelength`.
obdeect::stream::PhotonChunk photons(std::size_t n, float wavelength) {
  obdeect::stream::PhotonChunk chunk;
  chunk.first_index = 0;
  chunk.resize(
      n, obdeect::stream::column_bit(Column::x) | obdeect::stream::column_bit(Column::y) |
             obdeect::stream::column_bit(Column::cx) | obdeect::stream::column_bit(Column::cy) |
             obdeect::stream::column_bit(Column::t) | obdeect::stream::column_bit(Column::w) |
             obdeect::stream::column_bit(Column::zem) |
             obdeect::stream::column_bit(Column::wavelength));
  for (std::size_t r = 0; r < n; ++r) {
    chunk[Column::zem][r] = 3500.0F;
    chunk[Column::w][r] = 1.0F;
    chunk[Column::wavelength][r] = wavelength;
  }
  return chunk;
}

obdeect::propagation::ExtinctionSettings
settings_for(const obdeect::propagation::TransmissionTable &table,
             const obdeect::propagation::TelescopeDepths &depths,
             const obdeect::propagation::Envelope &envelope, bool weighted) {
  obdeect::propagation::ExtinctionSettings settings;
  settings.table = &table;
  settings.depths = &depths;
  settings.envelope = &envelope;
  settings.wavelengths = {250.0, 700.0};
  settings.seed = seed;
  settings.event = 1;
  settings.telescope = 2;
  settings.weighted = weighted;
  return settings;
}

std::size_t total_rows(const std::vector<obdeect::stream::PhotonChunk> &chunks) {
  std::size_t rows = 0;
  for (const auto &chunk : chunks) {
    rows += chunk.rows();
  }
  return rows;
}

// cz is checked for finiteness as well as consistency with cx, cy.
void test_cz_column_must_be_finite() {
  const auto table = constant_table();
  const auto depths = table.telescope_depths(2030.0, 28.0);
  const obdeect::propagation::Envelope envelope({200.0, 800.0}, {0.9, 0.3});
  const auto settings = settings_for(table, depths, envelope, true);

  auto consistent = photons(4, 400.0F);
  consistent[Column::cz].assign(4, -1.0F);
  CHECK(accepts(
      [&] { (void)obdeect::propagation::apply_extinction_chunk(consistent, settings, 0); }));

  for (const float bad :
       {std::numeric_limits<float>::quiet_NaN(), std::numeric_limits<float>::infinity(), 0.5F}) {
    auto chunk = photons(4, 400.0F);
    chunk[Column::cz].assign(4, -1.0F);
    chunk[Column::cz][2] = bad;
    CHECK(throws_with(
        [&] { (void)obdeect::propagation::apply_extinction_chunk(chunk, settings, 0); }, "cz"));
  }
}

// Near-horizontal float32 directions: cz rounds to a unit vector with cx and cy, but an absolute
// difference of cz from -sqrt(1 - cx^2 - cy^2) exceeds 1e-5 (the error is about 1e-7 / |cz|).
// Such photons are valid; a clearly wrong cz is still rejected.
void test_near_horizontal_direction_accepted() {
  const auto table = constant_table();
  const auto depths = table.telescope_depths(2030.0, 28.0);
  const obdeect::propagation::Envelope envelope({200.0, 800.0}, {0.9, 0.3});
  const auto settings = settings_for(table, depths, envelope, true);

  auto chunk = photons(1, 400.0F);
  chunk[Column::cx][0] = 0.989117742F;
  chunk[Column::cy][0] = -0.147124648F;
  chunk[Column::cz].assign(1, -0.000614837F);
  CHECK(accepts([&] { (void)obdeect::propagation::apply_extinction_chunk(chunk, settings, 0); }));

  chunk[Column::cz][0] = -0.05F;
  CHECK(throws_with([&] { (void)obdeect::propagation::apply_extinction_chunk(chunk, settings, 0); },
                    "cz"));
}

// A float32 direction with cx^2 + cy^2 slightly above 1 (rounding of a horizontal photon) is
// valid; a direction clearly outside the unit disc is rejected.
void test_direction_rounding_outside_unit_disc_accepted() {
  const auto table = constant_table();
  const auto depths = table.telescope_depths(2030.0, 28.0);
  const obdeect::propagation::Envelope envelope({200.0, 800.0}, {0.9, 0.3});
  const auto settings = settings_for(table, depths, envelope, true);

  auto chunk = photons(1, 400.0F);
  chunk[Column::cx][0] = 1.0000001F;
  chunk[Column::cy][0] = 0.0F;
  CHECK(accepts([&] { (void)obdeect::propagation::apply_extinction_chunk(chunk, settings, 0); }));

  chunk[Column::cx][0] = 1.001F;
  CHECK(throws_with([&] { (void)obdeect::propagation::apply_extinction_chunk(chunk, settings, 0); },
                    "direction cosines must satisfy"));
}

// A rounded over-unit direction takes the magnitude of its validated cz: cx^2 + cy^2 becomes
// 1 - cz^2, for either sign of cz. Directions inside the unit disc are left unchanged.
void test_snap_direction_to_cz() {
  float cx = 1.0000001F;
  float cy = 0.0F;
  obdeect::stream::snap_direction_to_cz(cx, cy, -0.0001);
  CHECK_NEAR(static_cast<double>(cx) * cx + static_cast<double>(cy) * cy, 1.0 - 1e-8, 1e-6);
  CHECK(cx > 0.0F && cy == 0.0F);

  float cx_in = 0.5F;
  float cy_in = 0.5F;
  obdeect::stream::snap_direction_to_cz(cx_in, cy_in, -0.7);
  CHECK(cx_in == 0.5F && cy_in == 0.5F);

  float cx_up = 1.0000001F;
  float cy_up = 0.0F;
  obdeect::stream::snap_direction_to_cz(cx_up, cy_up, 0.0001);
  CHECK_NEAR(static_cast<double>(cx_up) * cx_up + static_cast<double>(cy_up) * cy_up, 1.0 - 1e-8,
             1e-6);
  CHECK(cx_up > 0.0F && cy_up == 0.0F);
}

// Wavelengths are finite and non-negative (0 means not assigned). NaN, inf and negative values
// are rejected before any conversion to int.
void test_wavelength_must_be_finite() {
  const auto table = constant_table();
  const auto depths = table.telescope_depths(2030.0, 28.0);
  const obdeect::propagation::Envelope envelope({200.0, 800.0}, {0.9, 0.3});
  const auto settings = settings_for(table, depths, envelope, true);

  for (const float bad :
       {std::numeric_limits<float>::quiet_NaN(), std::numeric_limits<float>::infinity(), -1.0F}) {
    auto chunk = photons(3, 400.0F);
    chunk[Column::wavelength][1] = bad;
    CHECK(
        throws_with([&] { (void)obdeect::propagation::apply_extinction_chunk(chunk, settings, 0); },
                    "wavelength must be finite and non-negative"));
  }
  // Finite wavelengths and unassigned rows are accepted.
  auto valid = photons(3, 400.0F);
  valid[Column::wavelength][1] = 0.0F;
  CHECK(accepts([&] { (void)obdeect::propagation::apply_extinction_chunk(valid, settings, 0); }));
}

// Thinned mode needs weights <= max_bunch_photons; weighted mode keeps any finite weight >= 0
// (e.g. a lidar pulse of 1e17 photons in a few rows) and multiplies it by the acceptance.
void test_large_weights_only_weighted() {
  const auto table = constant_table();
  const auto depths = table.telescope_depths(2030.0, 28.0);
  const obdeect::propagation::Envelope envelope({200.0, 800.0}, {1.0, 1.0});
  auto chunk = photons(2, 400.0F);
  chunk[Column::w][0] = 1e13F;
  const auto thinned = settings_for(table, depths, envelope, false);
  CHECK(throws_with([&] { (void)obdeect::propagation::apply_extinction_chunk(chunk, thinned, 0); },
                    "cannot be thinned"));
  const auto weighted = settings_for(table, depths, envelope, true);
  const auto out = obdeect::propagation::apply_extinction_chunk(chunk, weighted, 0);
  CHECK(total_rows(out) == 2);
  if (total_rows(out) == 2) {
    const double ratio = static_cast<double>(out[0][Column::w][0]) / out[0][Column::w][1];
    CHECK(std::abs(ratio / 1e13 - 1.0) < 1e-6);
  }
  for (const float bad : {std::numeric_limits<float>::infinity(), -1.0F}) {
    auto invalid = photons(1, 400.0F);
    invalid[Column::w][0] = bad;
    CHECK(throws_with(
        [&] { (void)obdeect::propagation::apply_extinction_chunk(invalid, weighted, 0); },
        "bunch weight must be finite"));
  }
}

// Wavelengths at or above max_lambda_nm, including values beyond the int range, are dropped
// without any conversion to int: p = 0 and no thinned photon. A NaN or inf is rejected.
void test_wavelength_above_max_is_dropped() {
  const auto table = constant_table();
  const auto depths = table.telescope_depths(2030.0, 28.0);
  const obdeect::propagation::Envelope envelope({200.0, 2000.0}, {0.9, 0.9});
  for (const float lambda : {1000.0F, 1e10F, 3.0e38F}) {
    auto thinned = photons(50, lambda);
    CHECK(total_rows(obdeect::propagation::apply_extinction_chunk(
              thinned, settings_for(table, depths, envelope, false), 0)) == 0);

    auto weighted = photons(50, lambda);
    const auto out = obdeect::propagation::apply_extinction_chunk(
        weighted, settings_for(table, depths, envelope, true), 0);
    CHECK(out.size() == 1);
    for (const float w : out.front()[Column::w]) {
      CHECK(w == 0.0F);
    }
    for (const float p : out.front()[Column::p]) {
      CHECK(p == 0.0F);
    }
  }
  // 999 nm is still traced: the acceptance is not zero at the table edge.
  auto below = photons(50, 999.0F);
  CHECK(total_rows(obdeect::propagation::apply_extinction_chunk(
            below, settings_for(table, depths, envelope, false), 0)) > 0);
}

// A photon wavelength outside the table rows is an error (no clamping to the edge row), also
// without a run range; the first such photon fails.
void test_wavelength_outside_table_is_an_error() {
  const auto table = constant_table();
  const auto depths = table.telescope_depths(2030.0, 28.0);
  std::vector<double> p(2, -1.0);
  for (const float bad : {150.0F, 199.0F}) {
    auto chunk = photons(2, 400.0F);
    chunk[Column::wavelength][1] = bad;
    CHECK(throws_with(
        [&] {
          (void)obdeect::propagation::atmospheric_acceptance<double>(chunk, table, depths, p);
        },
        "outside the transmission table rows"));
  }
}

// The acceptance lookup applies the same rules directly.
void test_atmospheric_acceptance_wavelength() {
  const auto table = constant_table();
  const auto depths = table.telescope_depths(2030.0, 28.0);
  std::vector<double> p(2, -1.0);
  auto chunk = photons(2, 400.0F);
  chunk[Column::wavelength][1] = 1e10F;
  obdeect::propagation::atmospheric_acceptance<double>(chunk, table, depths, p);
  CHECK(p[0] > 0.0 && p[0] < 1.0);
  CHECK(p[1] == 0.0);

  // A non-integer wavelength looks up the table at its floor.
  chunk[Column::wavelength][1] = 400.5F;
  obdeect::propagation::atmospheric_acceptance<double>(chunk, table, depths, p);
  CHECK(p[1] == p[0]);
  chunk[Column::wavelength][1] = std::numeric_limits<float>::quiet_NaN();
  CHECK(throws_with(
      [&] { (void)obdeect::propagation::atmospheric_acceptance<double>(chunk, table, depths, p); },
      "wavelength must be finite"));
}

} // namespace

// Threads split the rows of a chunk into blocks; the output must be the same for any thread count:
// same rows, same columns, same bits. Rows span several blocks and mix assigned and given
// wavelengths, so the blocks differ from each other.
void test_threads_do_not_change_output() {
  const auto table = constant_table();
  const auto depths = table.telescope_depths(2030.0, 28.0);
  const obdeect::propagation::Envelope envelope({0.0, 5000.0}, {0.9, 0.7});
  const std::size_t rows = 3 * obdeect::propagation::row_block + 123;
  for (const bool weighted : {false, true}) {
    auto make = [&] {
      auto chunk = photons(rows, 0.0F);
      chunk.first_index = 1000;
      for (std::size_t r = 0; r < rows; ++r) {
        const double phi = 0.001 * static_cast<double>(r);
        chunk[Column::cx][r] = static_cast<float>(0.2 * std::sin(phi));
        chunk[Column::cy][r] = static_cast<float>(0.2 * std::cos(phi));
        chunk[Column::zem][r] = 3000.0F + static_cast<float>(r % 900);
        chunk[Column::w][r] = 1.0F + static_cast<float>(r % 5);
        if (r % 3 == 0) {
          chunk[Column::wavelength][r] = 300.0F + static_cast<float>(r % 400);
        }
      }
      return chunk;
    };
    const auto reference = obdeect::propagation::apply_extinction_chunk(
        make(), settings_for(table, depths, envelope, weighted), 77);
    for (const unsigned threads : {2U, 3U, 8U}) {
      auto settings = settings_for(table, depths, envelope, weighted);
      settings.threads = threads;
      const auto out = obdeect::propagation::apply_extinction_chunk(make(), settings, 77);
      CHECK(out.size() == reference.size());
      if (out.size() != reference.size()) {
        continue;
      }
      for (std::size_t c = 0; c < out.size(); ++c) {
        CHECK(out[c].first_index == reference[c].first_index);
        CHECK(out[c].rows() == reference[c].rows());
        for (std::uint32_t column = 0; column < obdeect::stream::n_columns; ++column) {
          const auto &a = out[c][static_cast<Column>(column)];
          const auto &b = reference[c][static_cast<Column>(column)];
          CHECK(a.size() == b.size());
          CHECK(a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(float)) == 0);
        }
      }
    }
  }
}

int main() {
  return run_checks([] {
    test_threads_do_not_change_output();
    test_cz_column_must_be_finite();
    test_near_horizontal_direction_accepted();
    test_direction_rounding_outside_unit_disc_accepted();
    test_snap_direction_to_cz();
    test_wavelength_must_be_finite();
    test_wavelength_above_max_is_dropped();
    test_atmospheric_acceptance_wavelength();
    test_wavelength_outside_table_is_an_error();
    test_large_weights_only_weighted();
  });
}
