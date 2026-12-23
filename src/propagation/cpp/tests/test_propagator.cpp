#include "check.hpp"
#include "stream_fixtures.hpp"

#include "obdeect/propagation/dispersion.hpp"
#include "obdeect/propagation/propagator.hpp"
#include "obdeect/propagation/refraction.hpp"
#include "obdeect/propagation/refraction_horizon.hpp"
#include "obdeect/propagation/scattering.hpp"
#include "obdeect/propagation/timing.hpp"
#include "obdeect/propagation/transmission.hpp"
#include "obdeect/stream/profile.hpp"

#include "obdeect/stream/photons.hpp"
#include "obdeect/stream/stream.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <variant>
#include <vector>

#ifndef OBDEECT_PROPAGATION_TEST_DATA_DIR
#error "OBDEECT_PROPAGATION_TEST_DATA_DIR must be defined by CMake"
#endif

namespace {

using namespace obdeect_test;

using obdeect::stream::Column;
using obdeect::stream::Frame;
using obdeect::stream::RecordType;

constexpr double site_m = 2000.0;

std::int64_t i64(std::int64_t value) { return value; }

// One photon of a synthetic chunk. Photons in the sky frame use z, cz and t; G photons use zem.
struct Row {
  double x = 0.0, y = 0.0, z = 0.0, cx = 0.0, cy = 0.0, cz = 0.0, t = 0.0, zem = 0.0, w = 1.0;
};

// Transmission without absorption (optical depth 0) for 200..last nm, at the site altitude.
obdeect::propagation::TransmissionTable zero_table(int last = 999) {
  std::string text = "# H2= 2.000, H1=    3.000     5.000\n";
  for (int nm = 200; nm <= last; ++nm) {
    text += std::to_string(nm) + " 0 0\n";
  }
  return obdeect::propagation::TransmissionTable(
      text, site_m, obdeect::propagation::WavelengthInterpolation::floor);
}

obdeect::propagation::TransmissionTable real_table() {
  return obdeect::propagation::TransmissionTable::from_file(
      std::string(OBDEECT_PROPAGATION_TEST_DATA_DIR) + "/atm_trans_2000_1_10_0_0_2000.dat", site_m,
      obdeect::propagation::WavelengthInterpolation::floor);
}

obdeect::propagation::AtmosphereProfile ecmwf_profile() {
  return obdeect::propagation::AtmosphereProfile::from_file(
      std::string(OBDEECT_PROPAGATION_TEST_DATA_DIR) + "/atmprof_ecmwf_north_winter_fixed.dat");
}

// Run keys: two telescopes at x = 100 m and x = -50 m; the observation level at 2000 m.
// refraction < 0: the key is absent.
obdeect::stream::Metadata run_keys(int refraction) {
  obdeect::stream::Metadata m;
  m["run_number"] = i64(1);
  m["observation_level_m"] = site_m;
  m["telescope_x_m"] = std::vector<double>{100.0, -50.0};
  m["telescope_y_m"] = std::vector<double>{0.0, 300.0};
  m["telescope_z_m"] = std::vector<double>{0.0, 0.0};
  m["telescope_r_m"] = std::vector<double>{12.0, 12.0};
  if (refraction >= 0) {
    m["refraction_applied"] = i64(refraction);
  }
  m["wavelength_min_nm"] = 250.0;
  m["wavelength_max_nm"] = 700.0;
  return m;
}

// Photons of one chunk: sky (x y z cx cy cz t w) or G (x y cx cy t zem w).
obdeect::stream::PhotonChunk make_chunk(Frame frame, std::uint32_t telescope, std::uint64_t first,
                                        std::size_t n,
                                        const std::function<Row(std::size_t)> &row_of) {
  obdeect::stream::PhotonChunk chunk;
  chunk.telescope_id = telescope;
  chunk.frame = frame;
  chunk.first_index = first;
  const bool sky = frame == Frame::sky;
  std::uint32_t mask =
      obdeect::stream::column_bit(Column::x) | obdeect::stream::column_bit(Column::y) |
      obdeect::stream::column_bit(Column::cx) | obdeect::stream::column_bit(Column::cy) |
      obdeect::stream::column_bit(Column::t) | obdeect::stream::column_bit(Column::w);
  mask |= sky ? obdeect::stream::column_bit(Column::z) | obdeect::stream::column_bit(Column::cz)
              : obdeect::stream::column_bit(Column::zem);
  chunk.resize(n, mask);
  for (std::size_t r = 0; r < n; ++r) {
    const Row row = row_of(static_cast<std::size_t>(first) + r);
    chunk[Column::x][r] = static_cast<float>(row.x);
    chunk[Column::y][r] = static_cast<float>(row.y);
    chunk[Column::cx][r] = static_cast<float>(row.cx);
    chunk[Column::cy][r] = static_cast<float>(row.cy);
    chunk[Column::t][r] = static_cast<float>(row.t);
    chunk[Column::w][r] = static_cast<float>(row.w);
    if (sky) {
      chunk[Column::z][r] = static_cast<float>(row.z);
      chunk[Column::cz][r] = static_cast<float>(row.cz);
    } else {
      chunk[Column::zem][r] = static_cast<float>(row.zem);
    }
  }
  return chunk;
}

// G-frame photons with a spread of positions, directions, emission altitudes and weights.
Row ground_row(std::size_t i) {
  Row row;
  row.x = 300.0 * std::sin(0.37 * static_cast<double>(i));
  row.y = 300.0 * std::cos(0.23 * static_cast<double>(i));
  row.cx = 0.4 * std::sin(0.001 * static_cast<double>(i));
  row.cy = 0.4 * std::cos(0.0013 * static_cast<double>(i));
  row.t = static_cast<double>(i % 13);
  row.zem = 2000.0 + 1000.0 * static_cast<double>(i % 7);
  row.w = 1.0 + static_cast<double>(i % 4);
  return row;
}

// Photons in the sky frame, emitted 3 to 23 km above the observation level, some moving upwards.
Row sky_row(std::size_t i) {
  Row row;
  row.x = 500.0 * std::sin(0.1 * static_cast<double>(i));
  row.y = 500.0 * std::cos(0.07 * static_cast<double>(i));
  row.z = 3000.0 + 5000.0 * static_cast<double>(i % 5);
  row.cx = 0.3 * std::sin(0.01 * static_cast<double>(i));
  row.cy = 0.3 * std::cos(0.013 * static_cast<double>(i));
  const double magnitude = std::sqrt(1.0 - row.cx * row.cx - row.cy * row.cy);
  row.cz = i % 17 == 0 ? magnitude : -magnitude;
  row.t = static_cast<double>(i % 11);
  row.w = 1.0 + static_cast<double>(i % 3);
  return row;
}

std::size_t photon_rows(const std::vector<obdeect::stream::Record> &records,
                        std::uint32_t telescope) {
  std::size_t rows = 0;
  for (const auto &record : records) {
    if (record.type == RecordType::photons && record.chunk.telescope_id == telescope) {
      rows += record.chunk.rows();
    }
  }
  return rows;
}

struct Result {
  std::string bytes;
  obdeect::propagation::PropagationSummary summary;
};

Result propagate(const std::string &input, const obdeect::propagation::PropagatorConfig &config) {
  std::istringstream in(input);
  std::ostringstream out;
  Result result;
  result.summary = obdeect::propagation::propagate_stream(in, out, config);
  result.bytes = out.str();
  return result;
}

obdeect::propagation::PropagatorConfig
config_for(const obdeect::propagation::TransmissionTable &table) {
  obdeect::propagation::PropagatorConfig config;
  config.transmission.emplace(table);
  config.transmission_source = "test table";
  config.site_altitude_m = site_m;
  config.seed = 20261107;
  return config;
}

obdeect::propagation::EnvelopeFactor constant_factor(const std::string &name, double value) {
  return obdeect::propagation::EnvelopeFactor{name, {200.0, 800.0}, {value, value}, name + ".dat"};
}

// Stream with telescopes 1 and 2 of one event: G-frame photons, n per telescope.
std::string ground_stream(std::size_t n, std::size_t chunk_rows, int refraction = 0) {
  return make_stream([&](obdeect::stream::Writer &writer) {
    writer.write_metadata(RecordType::run, run_keys(refraction));
    writer.write_metadata(RecordType::event, event_keys());
    for (const std::uint32_t telescope : {1U, 2U}) {
      writer.write_metadata(RecordType::telescope, telescope_keys(telescope, Frame::ground));
      for (std::size_t first = 0; first < n; first += chunk_rows) {
        const std::size_t rows = std::min(chunk_rows, n - first);
        writer.write_chunk(make_chunk(Frame::ground, telescope, first, rows, ground_row));
      }
      writer.write_metadata(RecordType::telescope_end, telescope_end_keys(telescope));
    }
    writer.write_metadata(RecordType::event_end, {});
    writer.write_metadata(RecordType::run_end, {});
  });
}

// Efficiency status record that follows the run record (first one), or nullptr.
const obdeect::stream::Metadata *
first_efficiency_status(const std::vector<obdeect::stream::Record> &records) {
  for (const auto &record : records) {
    if (record.type == RecordType::efficiency_status) {
      return &record.metadata;
    }
  }
  return nullptr;
}

std::string text_of(const obdeect::stream::Metadata &m, const std::string &key) {
  const auto it = m.find(key);
  if (it == m.end() || !std::holds_alternative<std::string>(it->second)) {
    return "<missing>";
  }
  return std::get<std::string>(it->second);
}

std::size_t array_size_of(const obdeect::stream::Metadata &m, const std::string &key) {
  const auto it = m.find(key);
  if (it == m.end() || !std::holds_alternative<std::vector<double>>(it->second)) {
    return 0;
  }
  return std::get<std::vector<double>>(it->second).size();
}

// Efficiency status keys and record order: stream, run, efficiency_status, event, ...
void test_efficiency_status_layout() {
  const auto input = ground_stream(1000, 1000);
  auto config = config_for(zero_table());
  config.envelope = {constant_factor("qe", 0.9), constant_factor("mirror", 0.5)};
  const auto result = propagate(input, config);
  const auto records = records_of(result.bytes);
  CHECK(records.size() > 3);
  if (records.size() <= 3) {
    return;
  }
  CHECK(records[0].type == RecordType::stream);
  CHECK(records[1].type == RecordType::run);
  CHECK(records[2].type == RecordType::efficiency_status);
  CHECK(records[3].type == RecordType::event);
  const auto *efficiency_status = first_efficiency_status(records);
  CHECK(efficiency_status != nullptr);
  if (efficiency_status == nullptr) {
    return;
  }
  CHECK(text_of(*efficiency_status, "factors") == "atmosphere,wavelength,qe,mirror");
  CHECK(text_of(*efficiency_status, "atmosphere.state") == "applied");
  CHECK(text_of(*efficiency_status, "atmosphere.source") == "test table");
  CHECK(text_of(*efficiency_status, "wavelength.state") == "applied");
  CHECK(text_of(*efficiency_status, "qe.state") == "envelope");
  CHECK(text_of(*efficiency_status, "qe.source") == "qe.dat");
  CHECK(array_size_of(*efficiency_status, "qe.wavelength_nm") == 2);
  CHECK(array_size_of(*efficiency_status, "mirror.value") == 2);
  CHECK(text_of(*efficiency_status, "mirror.state") == "envelope");
  // Run keys: no profile, so refraction_applied is passed through unchanged.
  CHECK(std::get<std::int64_t>(records[1].metadata.at("refraction_applied")) == 0);
  CHECK(result.summary.photons_in == 2000);
  CHECK(result.summary.dropped == 0);
  // Without store_p the output has no p column.
  CHECK(photon_column(records, 1, Column::p).empty());
}

// Thinned output count against the weighted expectation (same config, same wavelengths).
void test_expected_count() {
  const auto input = ground_stream(60000, 20000);
  auto config = config_for(real_table());
  config.store_p = true;
  config.mode = obdeect::propagation::OutputMode::thinned;
  const auto thinned = propagate(input, config);
  config.mode = obdeect::propagation::OutputMode::weighted;
  const auto weighted = propagate(input, config);
  const auto thinned_records = records_of(thinned.bytes);
  const auto weighted_records = records_of(weighted.bytes);

  for (const std::uint32_t telescope : {1U, 2U}) {
    const auto w = photon_column(weighted_records, telescope, Column::w);
    const auto p = photon_column(weighted_records, telescope, Column::p);
    CHECK(w.size() == p.size());
    double mean = 0.0;     // sum w p
    double variance = 0.0; // sum w p (1 - p)
    for (std::size_t i = 0; i < w.size(); ++i) {
      mean += static_cast<double>(w[i]);
      variance += static_cast<double>(w[i]) * (1.0 - static_cast<double>(p[i]));
    }
    // w in the weighted output is w_in * p, so w_out (1 - p) = w_in p (1 - p).
    const double sigma = std::sqrt(variance);
    const auto count = static_cast<double>(photon_rows(thinned_records, telescope));
    CHECK(sigma > 100.0);
    CHECK_NEAR(count, mean, 4.0 * sigma);
    std::fprintf(stderr, "telescope %u: thinned %.0f, expected %.1f +- %.1f\n", telescope, count,
                 mean, sigma);
  }
  CHECK(weighted.summary.photons_out == 120000);
}

// Constant envelope 0.9 * 0.5 = 0.45 on a zero-absorption table: p = 0.45 exactly.
void test_weighted_analytic() {
  const auto input = ground_stream(5000, 5000);
  auto config = config_for(zero_table());
  config.envelope = {constant_factor("qe", 0.5), constant_factor("mirror", 0.8)};
  config.store_p = true;
  config.mode = obdeect::propagation::OutputMode::weighted;
  const auto weighted = propagate(input, config);
  // Sum of the input weights of both telescopes (ground_stream writes telescopes 1 and 2).
  double expected_weight = 0.0;
  for (std::size_t i = 0; i < 5000; ++i) {
    expected_weight += 2.0 * ground_row(i).w;
  }
  CHECK_NEAR(weighted.summary.weight_out, 0.4 * expected_weight, 1e-6 * expected_weight);
  const auto records = records_of(weighted.bytes);
  for (const float p : photon_column(records, 1, Column::p)) {
    CHECK_NEAR(static_cast<double>(p), 0.4, 1e-6);
  }

  // Thinned: Binomial with p = 0.4; variance sum w p (1 - p).
  config.mode = obdeect::propagation::OutputMode::thinned;
  const auto thinned = propagate(input, config);
  const double sigma = std::sqrt(0.24 * expected_weight);
  CHECK_NEAR(static_cast<double>(thinned.summary.photons_out), 0.4 * expected_weight, 4.0 * sigma);
}

// The input efficiency status must not show a factor applied already; pending or absent is fine.
void test_never_apply_twice() {
  const auto table = zero_table();
  const auto run_then_efficiency_status = [](const obdeect::stream::Metadata &efficiency_status) {
    return make_stream([&](obdeect::stream::Writer &writer) {
      writer.write_metadata(RecordType::run, run_keys(0));
      writer.write_metadata(RecordType::efficiency_status, efficiency_status);
      writer.write_metadata(RecordType::event, event_keys());
      writer.write_metadata(RecordType::event_end, {});
      writer.write_metadata(RecordType::run_end, {});
    });
  };
  obdeect::stream::Metadata applied;
  applied["factors"] = std::string("atmosphere");
  applied["atmosphere.state"] = std::string("applied");
  CHECK(throws_with([&] { propagate(run_then_efficiency_status(applied), config_for(table)); },
                    "already applied"));

  obdeect::stream::Metadata qe_applied;
  qe_applied["factors"] = std::string("qe");
  qe_applied["qe.state"] = std::string("applied");
  auto config = config_for(table);
  config.envelope = {constant_factor("qe", 0.9)};
  CHECK(throws_with([&] { propagate(run_then_efficiency_status(qe_applied), config); },
                    "already applied"));

  obdeect::stream::Metadata pending;
  pending["factors"] = std::string("atmosphere,qe");
  pending["atmosphere.state"] = std::string("pending");
  pending["qe.state"] = std::string("pending");
  bool accepted = true;
  try {
    propagate(run_then_efficiency_status(pending), config);
  } catch (const std::exception &) {
    accepted = false;
  }
  CHECK(accepted);
}

// A run status of the input that already lists a factor of this stage is merged with the stage's
// own status into one record: the factor appears once, and it takes the stage's state.
void test_input_status_merged() {
  const auto table = zero_table();
  obdeect::stream::Metadata input_status;
  input_status["factors"] = std::string("atmosphere,qe");
  input_status["atmosphere.state"] = std::string("pending");
  input_status["qe.state"] = std::string("applied");
  input_status["qe.source"] = std::string("upstream");
  const std::string input = make_stream([&](obdeect::stream::Writer &writer) {
    writer.write_metadata(RecordType::run, run_keys(0));
    writer.write_metadata(RecordType::efficiency_status, input_status);
    writer.write_metadata(RecordType::event, event_keys());
    writer.write_metadata(RecordType::event_end, {});
    writer.write_metadata(RecordType::run_end, {});
  });
  const auto result = propagate(input, config_for(table));
  const auto records = records_of(result.bytes);
  int statuses = 0;
  for (const auto &record : records) {
    statuses += record.type == RecordType::efficiency_status ? 1 : 0;
  }
  CHECK(statuses == 1);
  const auto *status = first_efficiency_status(records);
  CHECK(status != nullptr);
  if (status == nullptr) {
    return;
  }
  CHECK(text_of(*status, "factors") == "atmosphere,qe,wavelength");
  CHECK(text_of(*status, "atmosphere.state") == "applied");
  CHECK(text_of(*status, "qe.state") == "applied");
  CHECK(text_of(*status, "qe.source") == "upstream");
  CHECK(text_of(*status, "wavelength.state") == "applied");
}

// Output does not depend on how the input is split into chunks.
void test_chunk_size_determinism() {
  const auto table = real_table();
  auto config = config_for(table);
  config.store_p = true;
  const std::vector<std::string> ground = {ground_stream(50000, 1000), ground_stream(50000, 333),
                                           ground_stream(50000, obdeect::stream::max_chunk_rows)};
  std::vector<std::vector<float>> reference;
  for (std::size_t k = 0; k < ground.size(); ++k) {
    const auto records = records_of(propagate(ground[k], config).bytes);
    std::size_t index = 0;
    for (const std::uint32_t telescope : {1U, 2U}) {
      for (const Column c : {Column::x, Column::t, Column::w, Column::zem, Column::p}) {
        auto values = photon_column(records, telescope, c);
        if (k == 0) {
          reference.push_back(std::move(values));
        } else {
          CHECK(values == reference[index]);
        }
        ++index;
      }
    }
  }
  CHECK(!reference.empty() && !reference[0].empty());

  // Photons in the sky frame (some upwards) with chunk sizes 777 and 2^16.
  const auto sky_stream = [](std::size_t n, std::size_t chunk_rows) {
    return make_stream([&](obdeect::stream::Writer &writer) {
      writer.write_metadata(RecordType::run, run_keys(0));
      writer.write_metadata(RecordType::event, event_keys());
      writer.write_metadata(RecordType::telescope, telescope_keys(2, Frame::sky));
      for (std::size_t first = 0; first < n; first += chunk_rows) {
        const std::size_t rows = std::min(chunk_rows, n - first);
        writer.write_chunk(make_chunk(Frame::sky, 2, first, rows, sky_row));
      }
      writer.write_metadata(RecordType::telescope_end, telescope_end_keys(2));
      writer.write_metadata(RecordType::event_end, {});
      writer.write_metadata(RecordType::run_end, {});
    });
  };
  const auto small = propagate(sky_stream(20000, 777), config);
  const auto large = propagate(sky_stream(20000, obdeect::stream::max_chunk_rows), config);
  CHECK(small.summary.dropped == large.summary.dropped);
  CHECK(small.summary.dropped > 1000);
  const auto small_records = records_of(small.bytes);
  const auto large_records = records_of(large.bytes);
  for (const Column c : {Column::x, Column::y, Column::cx, Column::t, Column::zem, Column::w}) {
    CHECK(photon_column(small_records, 2, c) == photon_column(large_records, 2, c));
  }
  CHECK(!photon_column(small_records, 2, Column::x).empty());
}

// Analytic kinematics: 10 km above telescope 1 (at x = 100 m), direction (0.2, -0.1, -cz),
// telescope plane at z = 0, no profile. The photon arrives at the straight-line position
// and time t_in + s / c, with s the path length to the plane.
void test_sky_analytic() {
  const double cx = 0.2;
  const double cy = -0.1;
  const double cz_magnitude = std::sqrt(1.0 - cx * cx - cy * cy);
  const double s = 10000.0 / cz_magnitude;
  const auto input = make_stream([&](obdeect::stream::Writer &writer) {
    writer.write_metadata(RecordType::run, run_keys(-1));
    writer.write_metadata(RecordType::event, event_keys());
    writer.write_metadata(RecordType::telescope, telescope_keys(1, Frame::sky));
    const std::function<Row(std::size_t)> rows = [&](std::size_t i) {
      Row row;
      if (i == 0) {
        row.x = 150.0;
        row.y = -40.0;
        row.z = 10000.0;
        row.cx = cx;
        row.cy = cy;
        row.cz = -cz_magnitude;
        row.t = 5.0;
      } else if (i == 1) { // upwards
        row = Row{.x = 0.0,
                  .y = 0.0,
                  .z = 10000.0,
                  .cx = 0.0,
                  .cy = 0.0,
                  .cz = 1.0,
                  .t = 0.0,
                  .zem = 0.0,
                  .w = 1.0};
      } else { // emitted below the telescope plane
        row = Row{.x = 0.0,
                  .y = 0.0,
                  .z = -1.0,
                  .cx = 0.0,
                  .cy = 0.0,
                  .cz = -1.0,
                  .t = 0.0,
                  .zem = 0.0,
                  .w = 1.0};
      }
      return row;
    };
    writer.write_chunk(make_chunk(Frame::sky, 1, 0, 3, rows));
    writer.write_metadata(RecordType::telescope_end, telescope_end_keys(1));
    writer.write_metadata(RecordType::event_end, {});
    writer.write_metadata(RecordType::run_end, {});
  });
  auto config = config_for(zero_table());
  const auto result = propagate(input, config);
  CHECK(result.summary.dropped == 2);
  const auto records = records_of(result.bytes);
  CHECK(photon_rows(records, 1) == 1);
  // Weighted output drops the dropped rows (w = 0) and keeps the arrived photon.
  config.mode = obdeect::propagation::OutputMode::weighted;
  CHECK(propagate(input, config).summary.photons_out == 1);
  const auto x = photon_column(records, 1, Column::x);
  const auto y = photon_column(records, 1, Column::y);
  const auto t = photon_column(records, 1, Column::t);
  const auto zem = photon_column(records, 1, Column::zem);
  const auto cz_column = photon_column(records, 1, Column::cz);
  CHECK(x.size() == 1 && y.size() == 1 && t.size() == 1 && zem.size() == 1);
  if (x.size() != 1 || y.size() != 1 || t.size() != 1 || zem.size() != 1) {
    return;
  }
  // Frame G: z is not written; cz is kept as the input had it (downward, not bent here).
  CHECK(cz_column.size() == 1 && std::abs(static_cast<double>(cz_column[0]) + cz_magnitude) < 1e-6);
  CHECK_NEAR(x[0], 150.0 + s * cx - 100.0, 1e-3);
  CHECK_NEAR(y[0], -40.0 + s * cy, 1e-3);
  CHECK_NEAR(t[0], 5.0 + s / obdeect::propagation::speed_of_light_m_per_ns, 1e-2);
  CHECK_NEAR(zem[0], 12000.0, 1e-3);
  // Frame of the output telescope record is G.
  bool ground_telescope = false;
  for (const auto &record : records) {
    if (record.type == RecordType::telescope) {
      ground_telescope = std::get<std::int64_t>(record.metadata.at("frame")) == 1;
    }
  }
  CHECK(ground_telescope);
}

// Refraction: the photon at 60 degrees zenith. Expected position and time are the refraction
// kernel's output (bend) at the telescope plane; without refraction the air delay is added.
void test_sky_refraction() {
  const double cx = std::sqrt(3.0) / 2.0; // cz = -1/2: 60 degrees zenith
  const double cz_magnitude = 0.5;
  const double s = 10000.0 / cz_magnitude;
  const auto profile = ecmwf_profile();
  const auto input = make_stream([&](obdeect::stream::Writer &writer) {
    writer.write_metadata(RecordType::run, run_keys(0));
    writer.write_metadata(RecordType::event, event_keys());
    writer.write_metadata(RecordType::telescope, telescope_keys(1, Frame::sky));
    writer.write_chunk(make_chunk(Frame::sky, 1, 0, 1, [&](std::size_t) {
      return Row{.x = 150.0,
                 .y = -40.0,
                 .z = 10000.0,
                 .cx = cx,
                 .cy = 0.0,
                 .cz = -cz_magnitude,
                 .t = 5.0,
                 .zem = 0.0,
                 .w = 1.0};
    }));
    writer.write_metadata(RecordType::telescope_end, telescope_end_keys(1));
    writer.write_metadata(RecordType::event_end, {});
    writer.write_metadata(RecordType::run_end, {});
  });
  auto config = config_for(zero_table());
  config.profile.emplace(profile);
  config.profile_source = "ecmwf";
  const auto result = propagate(input, config);
  const auto records = records_of(result.bytes);
  CHECK(photon_rows(records, 1) == 1);
  const auto x = photon_column(records, 1, Column::x);
  const auto y = photon_column(records, 1, Column::y);
  const auto t = photon_column(records, 1, Column::t);
  if (x.size() != 1 || t.size() != 1) {
    CHECK(false);
    return;
  }
  // Kernel reference: bend from the emission height to the plane at the site altitude.
  const obdeect::propagation::RefractionTables tables(profile, site_m);
  double dx = cx;
  double dy = 0.0;
  double xm = 150.0 + s * cx - 100.0;
  double ym = -40.0;
  double tb = 0.0;
  CHECK(obdeect::propagation::bend(tables, 12000.0, dx, dy, xm, ym, tb));
  const double analytic_x = 150.0 + s * cx - 100.0;
  CHECK(std::abs(xm - analytic_x) > 1.0); // about 3 m at 60 degrees
  // Columns are float32: at 17 km one ulp is about 2 mm.
  CHECK_NEAR(static_cast<double>(x[0]), xm, 5e-3);
  CHECK_NEAR(static_cast<double>(y[0]), ym, 1e-3);
  CHECK_NEAR(static_cast<double>(t[0]), 5.0 + tb, 2e-2);

  // The same photon with refraction already applied upstream: no bending, air delay added.
  auto applied_input = make_stream([&](obdeect::stream::Writer &writer) {
    writer.write_metadata(RecordType::run, run_keys(1));
    writer.write_metadata(RecordType::event, event_keys());
    writer.write_metadata(RecordType::telescope, telescope_keys(1, Frame::sky));
    writer.write_chunk(make_chunk(Frame::sky, 1, 0, 1, [&](std::size_t) {
      return Row{.x = 150.0,
                 .y = -40.0,
                 .z = 10000.0,
                 .cx = cx,
                 .cy = 0.0,
                 .cz = -cz_magnitude,
                 .t = 5.0,
                 .zem = 0.0,
                 .w = 1.0};
    }));
    writer.write_metadata(RecordType::telescope_end, telescope_end_keys(1));
    writer.write_metadata(RecordType::event_end, {});
    writer.write_metadata(RecordType::run_end, {});
  });
  const auto plain = records_of(propagate(applied_input, config).bytes);
  const double zenith = std::acos(cz_magnitude);
  const double air_ns =
      obdeect::propagation::straight_path_air_delay_ns(profile, site_m, 12000.0, zenith);
  CHECK_NEAR(static_cast<double>(photon_column(plain, 1, Column::x)[0]), analytic_x, 5e-3);
  CHECK_NEAR(static_cast<double>(photon_column(plain, 1, Column::t)[0]),
             5.0 + s / obdeect::propagation::speed_of_light_m_per_ns + air_ns, 2e-2);
  // The output run record now says refraction is applied.
  for (const auto &record : records) {
    if (record.type == RecordType::run) {
      CHECK(std::get<std::int64_t>(record.metadata.at("refraction_applied")) == 1);
    }
  }
}

// Photons in the sky frame need the z column; photons of an unknown telescope are rejected.
void test_rejects_invalid_input() {
  const auto no_z = make_stream([&](obdeect::stream::Writer &writer) {
    writer.write_metadata(RecordType::run, run_keys(0));
    writer.write_metadata(RecordType::event, event_keys());
    writer.write_metadata(RecordType::telescope, telescope_keys(1, Frame::sky));
    obdeect::stream::PhotonChunk chunk = make_chunk(Frame::sky, 1, 0, 2, sky_row);
    chunk.resize(2, obdeect::stream::required_columns);
    writer.write_chunk(chunk);
    writer.write_metadata(RecordType::telescope_end, telescope_end_keys(1));
    writer.write_metadata(RecordType::event_end, {});
    writer.write_metadata(RecordType::run_end, {});
  });
  CHECK(throws_with([&] { propagate(no_z, config_for(zero_table())); }, "need the z column"));

  const auto unknown = make_stream([&](obdeect::stream::Writer &writer) {
    writer.write_metadata(RecordType::run, run_keys(0));
    writer.write_metadata(RecordType::event, event_keys());
    writer.write_metadata(RecordType::telescope, telescope_keys(1, Frame::ground));
    writer.write_chunk(make_chunk(Frame::ground, 2, 0, 2, ground_row));
    writer.write_metadata(RecordType::telescope_end, telescope_end_keys(1));
    writer.write_metadata(RecordType::event_end, {});
    writer.write_metadata(RecordType::run_end, {});
  });
  CHECK(throws_with([&] { propagate(unknown, config_for(zero_table())); }, "not open"));
}

// ---- Wavelength interpolation, dispersion and the horizon
// ----------------------------------------

// The real table of the test data in the given wavelength mode.
obdeect::propagation::TransmissionTable
real_table_in(obdeect::propagation::WavelengthInterpolation mode) {
  return obdeect::propagation::TransmissionTable::from_file(
      std::string(OBDEECT_PROPAGATION_TEST_DATA_DIR) + "/atm_trans_2000_1_10_0_0_2000.dat", site_m,
      mode);
}

// G-frame photons of telescope 1, one per wavelength (nm), direction cx = 0.2, zem = 2300 m.
std::string ground_wavelength_stream(const std::vector<double> &lambda) {
  return make_stream([&](obdeect::stream::Writer &writer) {
    writer.write_metadata(RecordType::run, run_keys(0));
    writer.write_metadata(RecordType::event, event_keys());
    writer.write_metadata(RecordType::telescope, telescope_keys(1, Frame::ground));
    obdeect::stream::PhotonChunk chunk;
    chunk.telescope_id = 1;
    chunk.frame = Frame::ground;
    chunk.resize(
        lambda.size(),
        obdeect::stream::column_bit(Column::x) | obdeect::stream::column_bit(Column::y) |
            obdeect::stream::column_bit(Column::cx) | obdeect::stream::column_bit(Column::cy) |
            obdeect::stream::column_bit(Column::t) | obdeect::stream::column_bit(Column::w) |
            obdeect::stream::column_bit(Column::zem) |
            obdeect::stream::column_bit(Column::wavelength));
    for (std::size_t r = 0; r < lambda.size(); ++r) {
      chunk[Column::x][r] = 0.0F;
      chunk[Column::y][r] = 0.0F;
      chunk[Column::cx][r] = 0.2F;
      chunk[Column::cy][r] = 0.0F;
      chunk[Column::t][r] = 0.0F;
      chunk[Column::zem][r] = 2300.0F;
      chunk[Column::w][r] = 1.0F;
      chunk[Column::wavelength][r] = static_cast<float>(lambda[r]);
    }
    writer.write_chunk(chunk);
    writer.write_metadata(RecordType::telescope_end, telescope_end_keys(1));
    writer.write_metadata(RecordType::event_end, {});
    writer.write_metadata(RecordType::run_end, {});
  });
}

// Sky-frame photons of telescope 1 (emission 10 km above the telescope plane, at the zenith angle
// zenith_deg in the x-z plane), one per wavelength (nm; 0: assigned by the stage).
std::string sky_wavelength_stream(const std::vector<double> &lambda, int refraction,
                                  double zenith_deg = 60.0) {
  const double zenith = zenith_deg * obdeect::stream::pi / 180.0;
  const double cx = std::sin(zenith);
  const double cz = -std::cos(zenith);
  return make_stream([&](obdeect::stream::Writer &writer) {
    writer.write_metadata(RecordType::run, run_keys(refraction));
    writer.write_metadata(RecordType::event, event_keys());
    writer.write_metadata(RecordType::telescope, telescope_keys(1, Frame::sky));
    obdeect::stream::PhotonChunk chunk;
    chunk.telescope_id = 1;
    chunk.frame = Frame::sky;
    chunk.resize(
        lambda.size(),
        obdeect::stream::column_bit(Column::x) | obdeect::stream::column_bit(Column::y) |
            obdeect::stream::column_bit(Column::z) | obdeect::stream::column_bit(Column::cx) |
            obdeect::stream::column_bit(Column::cy) | obdeect::stream::column_bit(Column::cz) |
            obdeect::stream::column_bit(Column::t) | obdeect::stream::column_bit(Column::w) |
            obdeect::stream::column_bit(Column::wavelength));
    for (std::size_t r = 0; r < lambda.size(); ++r) {
      chunk[Column::x][r] = 150.0F;
      chunk[Column::y][r] = -40.0F;
      chunk[Column::z][r] = 10000.0F;
      chunk[Column::cx][r] = static_cast<float>(cx);
      chunk[Column::cy][r] = 0.0F;
      chunk[Column::cz][r] = static_cast<float>(cz);
      chunk[Column::t][r] = 5.0F;
      chunk[Column::w][r] = 1.0F;
      chunk[Column::wavelength][r] = static_cast<float>(lambda[r]);
    }
    writer.write_chunk(chunk);
    writer.write_metadata(RecordType::telescope_end, telescope_end_keys(1));
    writer.write_metadata(RecordType::event_end, {});
    writer.write_metadata(RecordType::run_end, {});
  });
}

// Linear and floor modes of the stage. Weighted output w = p (no envelope: E from the envelope
// factor below). Photons at 400.0, 400.25, 400.999 and 401.0 nm, path 28 m.
void test_wavelength_interpolation_stage() {
  using obdeect::propagation::EnvelopeFactor;
  using obdeect::propagation::WavelengthInterpolation;
  const std::vector<double> lambda{400.0, 400.25, 400.999, 401.0};
  const auto input = ground_wavelength_stream(lambda);
  // The envelope must cover the run's wavelength range (250 to 700 nm).
  const EnvelopeFactor envelope{
      .name = "eff", .wavelength_nm = {250.0, 700.0}, .value = {0.9, 0.5}, .source = "eff.dat"};
  const obdeect::propagation::Envelope efficiency(envelope.wavelength_nm, envelope.value);

  std::vector<float> linear_w;
  std::vector<float> floor_w;
  for (const auto mode : {WavelengthInterpolation::linear, WavelengthInterpolation::floor}) {
    const auto table = real_table_in(mode);
    auto config = config_for(table);
    config.mode = obdeect::propagation::OutputMode::weighted;
    config.default_pathlen_m = 28.0;
    config.envelope.push_back(envelope);
    const auto result = propagate(input, config);
    const auto records = records_of(result.bytes);
    const auto status = first_efficiency_status(records);
    CHECK(status != nullptr);
    if (status == nullptr) {
      return;
    }
    const std::string expected_mode = mode == WavelengthInterpolation::linear ? "linear" : "floor";
    CHECK(text_of(*status, "atmosphere.wavelength_interpolation") == expected_mode);
    const auto w = photon_column(records, 1, Column::w);
    CHECK(w.size() == lambda.size());
    if (w.size() != lambda.size()) {
      return;
    }
    // The stage's value: the acceptance at the row's wavelength with the mode's telescope depths
    // and the envelope at the continuous (linear) or integer (floor) wavelength.
    const auto depths = table.telescope_depths(site_m, 28.0);
    const double cx = 0.2;
    const double airmass = obdeect::propagation::airmass<double>(cx, 0.0);
    for (std::size_t r = 0; r < lambda.size(); ++r) {
      const auto od = table.telescope_depths_at(depths, lambda[r]);
      const double transmission =
          table.transmission2<double>(lambda[r], 2300.0, airmass, od.od_tel, od.od_focus);
      const double at = mode == WavelengthInterpolation::linear ? lambda[r] : std::floor(lambda[r]);
      CHECK_NEAR(static_cast<double>(w[r]), transmission * efficiency(at), 2e-6);
    }
    (mode == WavelengthInterpolation::linear ? linear_w : floor_w) = w;
  }
  // Floor: 400.25 and 400.999 use the row of 400 nm. Linear: continuous, close to 401 nm.
  CHECK(floor_w[1] == floor_w[0] && floor_w[2] == floor_w[0]);
  CHECK(std::abs(linear_w[2] - linear_w[3]) < 1e-3);
  CHECK(linear_w[1] != linear_w[0]);
  CHECK(std::abs(linear_w[0] - floor_w[0]) < 1e-6); // integer nm: both modes agree
  CHECK(std::abs(linear_w[3] - floor_w[3]) < 1e-6);
}

// A table ending at 899 nm covers up to 900 nm, excluded: a run range may end there, a fixed
// wavelength of 900 nm is refused at the start of the run.
void test_wavelength_range_at_table_end() {
  const auto input = sky_wavelength_stream({0.0, 0.0}, 0);
  auto config = config_for(zero_table(899));
  config.mode = obdeect::propagation::OutputMode::weighted;
  for (const double lo : {250.0, 899.5}) {
    config.wavelength_range = obdeect::propagation::WavelengthRange{lo, 900.0};
    CHECK(propagate(input, config).summary.photons_out == 2);
  }
  config.wavelength_range = obdeect::propagation::WavelengthRange{899.0, 899.0};
  CHECK(propagate(input, config).summary.photons_out == 2);
  for (const double fixed : {900.0, 899.99999999}) { // the second rounds to 900 in float32
    config.wavelength_range = obdeect::propagation::WavelengthRange{fixed, fixed};
    CHECK(throws_with([&] { propagate(input, config); }, "not covered by the transmission table"));
  }
}

// Dispersion: the bent photon at 300 nm (reference 600 nm) follows bend() with k and k_group; the
// 600 nm photon has k = 1, so its position is that of the dispersion-free run and only the time
// changes, by (k_group - 1) times the straight-path air delay. Records and rejections.
void test_dispersion_stage() {
  const auto profile = ecmwf_profile();
  const auto input = sky_wavelength_stream({300.0, 600.0}, 0);
  auto config = config_for(zero_table());
  config.mode = obdeect::propagation::OutputMode::weighted;
  config.profile = profile;
  const auto off_result = propagate(input, config);
  const auto off = records_of(off_result.bytes);
  CHECK(first_efficiency_status(off) != nullptr);
  CHECK(first_efficiency_status(off)->count("atmosphere.dispersion_reference_nm") == 0);

  config.dispersion_reference_nm = 600.0;
  const auto on_result = propagate(input, config);
  const auto on = records_of(on_result.bytes);
  CHECK(on_result.summary.dropped == 0);
  CHECK(first_efficiency_status(on) != nullptr);
  if (first_efficiency_status(on) == nullptr) {
    return;
  }
  CHECK(std::get<double>(first_efficiency_status(on)->at("atmosphere.dispersion_reference_nm")) ==
        600.0);

  const auto x_on = photon_column(on, 1, Column::x);
  const auto y_on = photon_column(on, 1, Column::y);
  const auto t_on = photon_column(on, 1, Column::t);
  const auto x_off = photon_column(off, 1, Column::x);
  const auto t_off = photon_column(off, 1, Column::t);
  CHECK(x_on.size() == 2 && x_off.size() == 2);
  if (x_on.size() != 2 || x_off.size() != 2) {
    return;
  }

  // 300 nm against bend() with the factors of the dispersion formulas.
  const obdeect::propagation::RefractionTables tables(profile, site_m);
  const double k = obdeect::propagation::refractivity_ratio(300.0, 600.0);
  const double k_group = obdeect::propagation::group_refractivity_ratio(300.0, 600.0);
  const double cx = std::sqrt(3.0) / 2.0;
  const double cz_magnitude = 0.5;
  const double path = 10000.0 / cz_magnitude;
  double dx = cx, dy = 0.0;
  double xb = 150.0 + path * cx - 100.0, yb = -40.0, tb = 0.0;
  CHECK(obdeect::propagation::bend(tables, 12000.0, dx, dy, xb, yb, tb, k, k_group));
  CHECK_NEAR(static_cast<double>(x_on[0]), xb, 5e-3);
  CHECK_NEAR(static_cast<double>(y_on[0]), yb, 1e-3);
  CHECK_NEAR(static_cast<double>(t_on[0]), 5.0 + tb, 2e-2);
  // The dispersion-free bend of the same photon differs from it by a few cm (the k - 1 effect).
  double dx0 = cx, dy0 = 0.0, xb0 = 150.0 + path * cx - 100.0, yb0 = -40.0, tb0 = 0.0;
  CHECK(obdeect::propagation::bend(tables, 12000.0, dx0, dy0, xb0, yb0, tb0));
  CHECK(std::abs(xb - xb0) > 1e-3);

  // 600 nm: k = 1 exactly, so the position is the dispersion-free one; the time differs by the
  // group term only.
  CHECK(x_on[1] == x_off[1]);
  CHECK(photon_column(on, 1, Column::y)[1] == photon_column(off, 1, Column::y)[1]);
  const double zenith = std::acos(cz_magnitude);
  const double air_ns =
      obdeect::propagation::straight_path_air_delay_ns(profile, site_m, 12000.0, zenith);
  const double k_group_600 = obdeect::propagation::group_refractivity_ratio(600.0, 600.0);
  CHECK_NEAR(static_cast<double>(t_on[1]) - static_cast<double>(t_off[1]),
             (k_group_600 - 1.0) * air_ns, 2e-2);

  // Rejections: refracted input, no profile, a wavelength range or reference outside the formulas.
  CHECK(throws_with([&] { propagate(sky_wavelength_stream({500.0}, 1), config); }, "refraction"));
  {
    auto no_profile = config;
    no_profile.profile.reset();
    CHECK(throws_with([&] { propagate(input, no_profile); }, "profile"));
  }
  {
    auto narrow = config;
    narrow.wavelength_range = obdeect::propagation::WavelengthRange{100.0, 700.0};
    CHECK(throws_with([&] { propagate(input, narrow); }, "wavelength"));
  }
  {
    auto bad_reference = config;
    bad_reference.dispersion_reference_nm = 150.0;
    CHECK(
        throws_with([&] { propagate(input, bad_reference); }, "finite and within 200 to 2000 nm"));
  }
}

// Near the horizon (zenith 88 degrees, beyond the series limit of bend()) the photon is bent by
// quadrature and not dropped; the position and time are those of bend_quadrature().
void test_horizon_photons_not_dropped() {
  const auto profile = ecmwf_profile();
  // The stage takes |cz| from the float32 cx: at 88 degrees the rounding of cx moves the path by
  // metres, so the expectation uses the same float32 direction.
  const double zenith = 88.0 * obdeect::stream::pi / 180.0;
  const double cx = static_cast<double>(static_cast<float>(std::sin(zenith)));
  const double cz_magnitude = std::sqrt(1.0 - cx * cx);
  const auto input = sky_wavelength_stream({500.0}, 0, 88.0);
  auto config = config_for(zero_table());
  config.mode = obdeect::propagation::OutputMode::weighted;
  config.profile = profile;
  const auto result = propagate(input, config);
  CHECK(result.summary.dropped == 0);
  CHECK(result.summary.photons_out == 1);
  const auto records = records_of(result.bytes);
  const auto x = photon_column(records, 1, Column::x);
  const auto t = photon_column(records, 1, Column::t);
  CHECK(x.size() == 1 && t.size() == 1);
  if (x.size() != 1 || t.size() != 1) {
    return;
  }
  const obdeect::propagation::RefractionTables tables(profile, site_m);
  const double path = 10000.0 / cz_magnitude;
  double dx = cx, dy = 0.0;
  double xb = 150.0 + path * cx - 100.0, yb = -40.0, tb = 0.0;
  CHECK(!obdeect::propagation::bend(tables, 12000.0, dx, dy, xb, yb, tb));
  CHECK(obdeect::propagation::bend_series_limit_exceeded(tables, 12000.0, cx, 0.0));
  CHECK(obdeect::propagation::bend_quadrature(tables, 12000.0, dx, dy, xb, yb, tb));
  // float32 columns at 3e5 m: about 0.03 m and 0.06 ns per ulp.
  CHECK_NEAR(static_cast<double>(x[0]), xb, 0.1);
  CHECK_NEAR(static_cast<double>(t[0]), 5.0 + tb, 0.2);
}

// ---- Single scattering -------------------------------------------------------------------

constexpr std::uint64_t scatter_seed = 20261107;

// Scattering table of the test data: 340 to 400 nm, exponential atmosphere
// (docs/propagation/scattering.md).
obdeect::propagation::ScatteringTable scattering_table() {
  return obdeect::propagation::ScatteringTable::from_file(
      std::string(OBDEECT_PROPAGATION_TEST_DATA_DIR) + "/scattering_exponential.dat");
}

// Telescope 1 at 3 km east of the beam, telescope 2 at 2.5 km south; spheres of 12 m radius.
obdeect::stream::Metadata scatter_run_keys() {
  obdeect::stream::Metadata m;
  m["run_number"] = i64(1);
  m["observation_level_m"] = site_m;
  m["telescope_x_m"] = std::vector<double>{3000.0, 0.0};
  m["telescope_y_m"] = std::vector<double>{0.0, -2500.0};
  m["telescope_z_m"] = std::vector<double>{0.0, 0.0};
  m["telescope_r_m"] = std::vector<double>{12.0, 12.0};
  m["refraction_applied"] = i64(0);
  m["wavelength_min_nm"] = 250.0;
  m["wavelength_max_nm"] = 700.0;
  return m;
}

// Vertical beam (cx = cy = 0) at x = offset_x, emitted 15 km above the observation level,
// wavelength 355 nm, weights 1 to 3.
obdeect::stream::PhotonChunk beam_chunk(std::uint32_t telescope, std::size_t first, std::size_t n,
                                        double offset_x) {
  obdeect::stream::PhotonChunk chunk;
  chunk.telescope_id = telescope;
  chunk.frame = Frame::sky;
  chunk.first_index = first;
  const std::uint32_t mask =
      obdeect::stream::column_bit(Column::x) | obdeect::stream::column_bit(Column::y) |
      obdeect::stream::column_bit(Column::z) | obdeect::stream::column_bit(Column::cx) |
      obdeect::stream::column_bit(Column::cy) | obdeect::stream::column_bit(Column::cz) |
      obdeect::stream::column_bit(Column::t) | obdeect::stream::column_bit(Column::w) |
      obdeect::stream::column_bit(Column::wavelength);
  chunk.resize(n, mask);
  for (std::size_t r = 0; r < n; ++r) {
    const std::size_t i = first + r;
    chunk[Column::x][r] = static_cast<float>(offset_x);
    chunk[Column::y][r] = 0.0F;
    chunk[Column::z][r] = 15000.0F;
    chunk[Column::cx][r] = 0.0F;
    chunk[Column::cy][r] = 0.0F;
    chunk[Column::cz][r] = -1.0F;
    chunk[Column::t][r] = 0.0F;
    chunk[Column::w][r] = static_cast<float>(1 + i % 3);
    chunk[Column::wavelength][r] = 355.0F;
  }
  return chunk;
}

// One event. With two_blocks, telescope 2 has its own beam (at x = 200 m) and primaries; else
// telescope 2 has no block and receives its scattered photons in a block of its own.
std::string beam_stream(std::size_t n, std::size_t chunk_rows, bool two_blocks,
                        obdeect::stream::Metadata run = scatter_run_keys()) {
  return make_stream([&](obdeect::stream::Writer &writer) {
    writer.write_metadata(RecordType::run, run);
    writer.write_metadata(RecordType::event, event_keys());
    writer.write_metadata(RecordType::telescope, telescope_keys(1, Frame::sky));
    for (std::size_t first = 0; first < n; first += chunk_rows) {
      writer.write_chunk(beam_chunk(1, first, std::min(chunk_rows, n - first), 0.0));
    }
    writer.write_metadata(RecordType::telescope_end, telescope_end_keys(1));
    if (two_blocks) {
      writer.write_metadata(RecordType::telescope, telescope_keys(2, Frame::sky));
      for (std::size_t first = 0; first < n; first += chunk_rows) {
        writer.write_chunk(beam_chunk(2, first, std::min(chunk_rows, n - first), 200.0));
      }
      writer.write_metadata(RecordType::telescope_end, telescope_end_keys(2));
    }
    writer.write_metadata(RecordType::event_end, {});
    writer.write_metadata(RecordType::run_end, {});
  });
}

obdeect::propagation::PropagatorConfig
scattering_config(const obdeect::propagation::TransmissionTable &table, bool weighted) {
  auto config = config_for(table);
  config.mode = weighted ? obdeect::propagation::OutputMode::weighted
                         : obdeect::propagation::OutputMode::thinned;
  config.envelope.push_back(constant_factor("qe", 0.5));
  config.scattering.enabled = true;
  config.scattering.points_per_photon = 8;
  config.scattering_table.emplace(scattering_table());
  config.scattering_source = "scattering_exponential.dat";
  return config;
}

// Sum of the telescope_end photons (sum of w) of one telescope; 0 without a block.
double telescope_photons(const std::vector<obdeect::stream::Record> &records,
                         std::uint32_t telescope) {
  double total = 0.0;
  for (const auto &record : records) {
    if (record.type == RecordType::telescope_end &&
        std::get<std::int64_t>(record.metadata.at("telescope_id")) == telescope) {
      total += std::get<double>(record.metadata.at("photons"));
    }
  }
  return total;
}

// first_index of the photon chunks of one telescope counts its rows from 0 without gaps.
bool contiguous_indices(const std::vector<obdeect::stream::Record> &records,
                        std::uint32_t telescope) {
  std::uint64_t next = 0;
  for (const auto &record : records) {
    if (record.type == RecordType::photons && record.chunk.telescope_id == telescope) {
      if (record.chunk.first_index != next) {
        return false;
      }
      next += record.chunk.rows();
    }
  }
  return true;
}

// Scattered weight per telescope from scatter_chunk called directly on the n beam photons.
std::vector<double> kernel_weights(const obdeect::propagation::TransmissionTable &table,
                                   std::size_t n) {
  obdeect::propagation::ScatteringConfig config;
  config.enabled = true;
  config.points_per_photon = 8;
  const std::vector<obdeect::propagation::ScatterTelescope> sphere = {{1, 3000.0, 0.0, 0.0, 12.0},
                                                                      {2, 0.0, -2500.0, 0.0, 12.0}};
  std::vector<std::vector<obdeect::stream::PhotonChunk>> lists(sphere.size());
  obdeect::propagation::scatter_chunk(config, scattering_table(), table, sphere,
                                      beam_chunk(1, 0, n, 0.0), scatter_seed, 7, 0, lists);
  std::vector<double> sums(sphere.size(), 0.0);
  for (std::size_t i = 0; i < sphere.size(); ++i) {
    for (const auto &chunk : lists[i]) {
      for (std::size_t r = 0; r < chunk.rows(); ++r) {
        if (chunk[Column::cz][r] < 0.0F) {
          sums[i] += static_cast<double>(chunk[Column::w][r]);
        }
      }
    }
  }
  return sums;
}

// Scattered photons equal the kernel result times the envelope (E = 0.5), added to the block of
// their telescope; the primaries are unchanged; first_index stays contiguous.
void test_scattering_weights() {
  const auto table = real_table();
  const std::size_t n = 400;
  const std::string input = beam_stream(n, n, false);
  auto off = scattering_config(table, true);
  off.scattering = obdeect::propagation::ScatteringConfig{};
  off.scattering_table.reset();
  const auto without = records_of(propagate(input, off).bytes);
  const auto with = records_of(propagate(input, scattering_config(table, true)).bytes);
  const auto expected = kernel_weights(table, n);
  CHECK(expected[0] > 0.0 && expected[1] > 0.0);
  for (const std::uint32_t telescope : {1U, 2U}) {
    const double added = telescope_photons(with, telescope) - telescope_photons(without, telescope);
    CHECK_NEAR(added, 0.5 * expected[telescope - 1], 1e-5 * expected[telescope - 1]);
    CHECK(contiguous_indices(with, telescope));
  }
  CHECK(photon_rows(with, 2) > 0); // block written for telescope 2 without input block
  CHECK(photon_rows(without, 2) == 0);
  CHECK(photon_column(with, 1, Column::x).size() > photon_column(without, 1, Column::x).size());
}

// Extinction disabled by an all-zero transmission table: the scattered weights are those of
// the kernel with that table times the envelope. The path transmission T(P -> C) of the kernel
// uses the same table (it is in w), so it is not compared with the real-table run.
void test_scattering_not_attenuated_twice() {
  const auto zero = zero_table();
  const std::size_t n = 300;
  const std::string input = beam_stream(n, n, false); // one block: the kernel reference is one beam
  auto off = scattering_config(zero, true);
  off.scattering = obdeect::propagation::ScatteringConfig{};
  off.scattering_table.reset();
  const auto without = records_of(propagate(input, off).bytes);
  const auto with = records_of(propagate(input, scattering_config(zero, true)).bytes);
  const auto expected = kernel_weights(zero, n);
  for (const std::uint32_t telescope : {1U, 2U}) {
    const double added = telescope_photons(with, telescope) - telescope_photons(without, telescope);
    CHECK_NEAR(added, 0.5 * expected[telescope - 1], 1e-5 * expected[telescope - 1]);
  }
}

// Scattered photons reach the plane at t_emit + |emit - P| / c + |P - plane| / c (no profile):
// the kernel stores the time at P, the stage adds the path from P to the plane. The scattered
// rows follow the primary rows of telescope 1's block, in kernel order.
void test_scattered_time_reaches_plane() {
  const auto table = real_table();
  const std::size_t n = 50;
  const std::string input = beam_stream(n, n, false);
  auto off = scattering_config(table, true);
  off.scattering = obdeect::propagation::ScatteringConfig{};
  off.scattering_table.reset();
  const auto without = records_of(propagate(input, off).bytes);
  const auto with = records_of(propagate(input, scattering_config(table, true)).bytes);

  obdeect::propagation::ScatteringConfig config;
  config.enabled = true;
  config.points_per_photon = 8;
  const std::vector<obdeect::propagation::ScatterTelescope> sphere = {{1, 3000.0, 0.0, 0.0, 12.0},
                                                                      {2, 0.0, -2500.0, 0.0, 12.0}};
  std::vector<std::vector<obdeect::stream::PhotonChunk>> lists(sphere.size());
  obdeect::propagation::scatter_chunk(config, scattering_table(), table, sphere,
                                      beam_chunk(1, 0, n, 0.0), scatter_seed, 7, 0, lists);
  std::vector<double> expected;
  for (const auto &piece : lists[0]) {
    for (std::size_t r = 0; r < piece.rows(); ++r) {
      const double cx = piece[Column::cx][r];
      const double cy = piece[Column::cy][r];
      const double cz = piece[Column::cz][r];
      if (cz >= 0.0) {
        continue;
      }
      const double to_plane = -piece[Column::z][r] / cz; // plane at z = 0
      const double norm = std::sqrt(cx * cx + cy * cy + cz * cz);
      expected.push_back(static_cast<double>(piece[Column::t][r]) +
                         to_plane * norm / obdeect::propagation::speed_of_light_m_per_ns);
    }
  }
  CHECK(!expected.empty());
  const auto t_without = photon_column(without, 1, Column::t);
  const auto t_with = photon_column(with, 1, Column::t);
  CHECK(t_with.size() == t_without.size() + expected.size());
  if (t_with.size() == t_without.size() + expected.size()) {
    for (std::size_t k = 0; k < expected.size(); ++k) {
      // float32 times near 5e4 ns resolve about 0.004 ns.
      CHECK(std::abs(static_cast<double>(t_with[t_without.size() + k]) - expected[k]) < 0.05);
    }
  }
}

void test_scattering_efficiency_status() {
  const auto table = real_table();
  const std::string input = beam_stream(100, 100, false);
  const auto on = records_of(propagate(input, scattering_config(table, false)).bytes);
  const auto *efficiency_status = first_efficiency_status(on);
  CHECK(efficiency_status != nullptr);
  CHECK(text_of(*efficiency_status, "factors") == "atmosphere,wavelength,scattering,qe");
  CHECK(text_of(*efficiency_status, "scattering.state") == "applied");
  CHECK(text_of(*efficiency_status, "scattering.source") == "scattering_exponential.dat");
  CHECK(std::get<std::int64_t>(efficiency_status->at("scattering.points_per_photon")) == 8);

  auto off = scattering_config(table, false);
  off.scattering = obdeect::propagation::ScatteringConfig{};
  off.scattering_table.reset();
  const auto plain_records = records_of(propagate(input, off).bytes);
  const auto *plain = first_efficiency_status(plain_records);
  CHECK(plain != nullptr);
  CHECK(plain == nullptr || text_of(*plain, "factors") == "atmosphere,wavelength,qe");
  CHECK(plain == nullptr || plain->count("scattering.state") == 0);
  CHECK(plain == nullptr || plain->count("scattering.points_per_photon") == 0);
}

// Thinned and weighted output do not depend on how the input is split into chunks, with
// primaries in two telescope blocks (the scatter index runs over both).
void test_scattering_chunk_determinism() {
  const auto table = real_table();
  for (const bool weighted : {false, true}) {
    const auto config = scattering_config(table, weighted);
    const auto reference = records_of(propagate(beam_stream(3000, 3000, true), config).bytes);
    CHECK(photon_rows(reference, 2) > 0);
    for (const std::size_t chunk_rows : {std::size_t{1000}, std::size_t{333}}) {
      const auto records = records_of(propagate(beam_stream(3000, chunk_rows, true), config).bytes);
      for (const std::uint32_t telescope : {1U, 2U}) {
        for (const Column c : {Column::x, Column::y, Column::t, Column::w, Column::zem}) {
          CHECK(photon_column(records, telescope, c) == photon_column(reference, telescope, c));
        }
        CHECK(contiguous_indices(records, telescope));
      }
    }
  }
}

void test_scattering_rejects() {
  const auto table = real_table();
  const std::string input = beam_stream(10, 10, false);
  auto no_table = scattering_config(table, false);
  no_table.scattering_table.reset();
  CHECK(throws_with([&] { propagate(input, no_table); }, "scattering table"));

  obdeect::stream::Metadata no_radius = scatter_run_keys();
  no_radius.erase("telescope_r_m");
  CHECK(throws_with(
      [&] { propagate(beam_stream(10, 10, false, no_radius), scattering_config(table, false)); },
      "telescope_r_m"));

  const std::string ground = ground_stream(100, 100);
  CHECK(throws_with([&] { propagate(ground, scattering_config(table, false)); }, "frame sky"));
}

// A sky chunk with cz (an upward row) but without w: rejected before the pre-pass writes w.
// The writer rejects such a chunk, so the records go to Propagator::process directly. The
// scattering pre-pass runs when the event ends.
void test_scattering_needs_w_column() {
  const auto table = real_table();
  obdeect::propagation::Propagator propagator(scattering_config(table, false));
  const auto sink = [](const obdeect::stream::Record &) {};
  const auto metadata_record = [](RecordType type, obdeect::stream::Metadata metadata) {
    obdeect::stream::Record record;
    record.type = type;
    record.metadata = std::move(metadata);
    return record;
  };
  propagator.process(metadata_record(RecordType::run, scatter_run_keys()), sink);
  propagator.process(metadata_record(RecordType::event, event_keys()), sink);
  propagator.process(metadata_record(RecordType::telescope, telescope_keys(1, Frame::sky)), sink);

  obdeect::stream::Record photons;
  photons.type = RecordType::photons;
  photons.chunk.telescope_id = 1;
  photons.chunk.frame = Frame::sky;
  photons.chunk.first_index = 0;
  photons.chunk.resize(
      2, obdeect::stream::column_bit(Column::x) | obdeect::stream::column_bit(Column::y) |
             obdeect::stream::column_bit(Column::z) | obdeect::stream::column_bit(Column::cx) |
             obdeect::stream::column_bit(Column::cy) | obdeect::stream::column_bit(Column::cz) |
             obdeect::stream::column_bit(Column::t));
  photons.chunk[Column::z][0] = 10000.0F;
  photons.chunk[Column::z][1] = 10000.0F;
  photons.chunk[Column::cz][0] = 0.5F; // upward: the pre-pass sets its w
  photons.chunk[Column::cz][1] = -1.0F;
  propagator.process(photons, sink);
  CHECK(throws_with([&] { propagator.process(metadata_record(RecordType::event_end, {}), sink); },
                    "needs the columns"));
}

// Stream of n sky-frame photons of telescope 1 with the given run keys.
std::string sky_stream(const obdeect::stream::Metadata &run, std::size_t n,
                       const std::function<Row(std::size_t)> &rows) {
  return make_stream([&](obdeect::stream::Writer &writer) {
    writer.write_metadata(RecordType::run, run);
    writer.write_metadata(RecordType::event, event_keys());
    writer.write_metadata(RecordType::telescope, telescope_keys(1, Frame::sky));
    writer.write_chunk(make_chunk(Frame::sky, 1, 0, n, rows));
    writer.write_metadata(RecordType::telescope_end, telescope_end_keys(1));
    writer.write_metadata(RecordType::event_end, {});
    writer.write_metadata(RecordType::run_end, {});
  });
}

// ---- Scattering selections: primaries, kept telescopes, array reuse ---------------------

// Telescopes 1 (3 km east), 2 (2.5 km south) and 3 (1.5 km west, 1 km north); spheres of 12 m.
obdeect::stream::Metadata scatter3_run_keys() {
  obdeect::stream::Metadata m = scatter_run_keys();
  m["telescope_x_m"] = std::vector<double>{3000.0, 0.0, -1500.0};
  m["telescope_y_m"] = std::vector<double>{0.0, -2500.0, 1000.0};
  m["telescope_z_m"] = std::vector<double>{0.0, 0.0, 0.0};
  m["telescope_r_m"] = std::vector<double>{12.0, 12.0, 12.0};
  return m;
}

// One telescope block of an event: id, number of beam photons (0: empty block), array_index
// (negative: no key).
struct Block {
  std::uint32_t id;
  std::size_t photons;
  std::int64_t array_index;
};

// One event with the blocks in the given order. Block i has vertical beams at x = 200 m (i - 1),
// in chunks of chunk_rows.
std::string scatter3_stream(const std::vector<Block> &blocks, std::size_t chunk_rows,
                            bool identical_photons = false) {
  return make_stream([&](obdeect::stream::Writer &writer) {
    auto run_keys_3 = scatter3_run_keys();
    if (identical_photons) {
      run_keys_3["telescope_photons_identical"] = i64(1); // as written by obdeect sources
    }
    writer.write_metadata(RecordType::run, run_keys_3);
    writer.write_metadata(RecordType::event, event_keys());
    for (const Block &block : blocks) {
      auto keys = telescope_keys(block.id, Frame::sky);
      if (block.array_index >= 0) {
        keys["array_index"] = i64(block.array_index);
      }
      writer.write_metadata(RecordType::telescope, keys);
      for (std::size_t first = 0; first < block.photons; first += chunk_rows) {
        writer.write_chunk(beam_chunk(block.id, first, std::min(chunk_rows, block.photons - first),
                                      200.0 * static_cast<double>(block.id - 1)));
      }
      writer.write_metadata(RecordType::telescope_end, telescope_end_keys(block.id));
    }
    writer.write_metadata(RecordType::event_end, {});
    writer.write_metadata(RecordType::run_end, {});
  });
}

bool has_block(const std::vector<obdeect::stream::Record> &records, std::uint32_t telescope) {
  for (const auto &record : records) {
    if (record.type == RecordType::telescope &&
        std::get<std::int64_t>(record.metadata.at("telescope_id")) == telescope) {
      return true;
    }
  }
  return false;
}

// Message of the std::invalid_argument thrown by fn; empty if fn does not throw it.
std::string message_of(const std::function<void()> &fn) {
  try {
    fn();
  } catch (const std::invalid_argument &error) {
    return error.what();
  }
  return "";
}

bool same_columns(const std::vector<obdeect::stream::Record> &a,
                  const std::vector<obdeect::stream::Record> &b, std::uint32_t telescope) {
  for (const Column c : {Column::x, Column::y, Column::cx, Column::t, Column::w, Column::zem}) {
    if (photon_column(a, telescope, c) != photon_column(b, telescope, c)) {
      return false;
    }
  }
  return true;
}

// Only the photons of the selected primaries are scattered: the targets 2 and 3 (empty blocks)
// get the same photons as in a run where telescope 1 is the only block; the draws do not depend
// on the other blocks (order, chunk size).
void test_scattering_primaries() {
  const auto table = real_table();
  const std::size_t n = 300;
  auto config = scattering_config(table, true);
  config.scattering_primaries = std::vector<std::uint32_t>{1};

  const auto with_targets =
      records_of(propagate(scatter3_stream({{1, n, -1}, {2, 0, -1}, {3, 0, -1}}, n), config).bytes);
  const auto only_primary = records_of(propagate(scatter3_stream({{1, n, -1}}, n), config).bytes);
  CHECK(photon_rows(with_targets, 2) > 0 && photon_rows(with_targets, 3) > 0);
  CHECK(same_columns(with_targets, only_primary, 2));
  CHECK(same_columns(with_targets, only_primary, 3));

  // Blocks 2 and 3 have their own photons (not scattered): reordered blocks and other chunk sizes
  // give the same output.
  const auto reference =
      records_of(propagate(scatter3_stream({{1, n, -1}, {2, n, -1}, {3, n, -1}}, n), config).bytes);
  const auto reordered = records_of(
      propagate(scatter3_stream({{1, n, -1}, {3, n, -1}, {2, n, -1}}, 77), config).bytes);
  CHECK(photon_rows(reference, 1) > 0);
  for (const std::uint32_t telescope : {1U, 2U, 3U}) {
    CHECK(same_columns(reference, reordered, telescope));
  }

  // Primary telescope 2 only: the same holds for the targets 1 and 3.
  auto config_2 = scattering_config(table, true);
  config_2.scattering_primaries = std::vector<std::uint32_t>{2};
  const auto primary_2 = records_of(
      propagate(scatter3_stream({{1, 0, -1}, {2, n, -1}, {3, 0, -1}}, n), config_2).bytes);
  const auto primary_2_only =
      records_of(propagate(scatter3_stream({{2, n, -1}}, n), config_2).bytes);
  CHECK(photon_rows(primary_2, 1) > 0);
  CHECK(same_columns(primary_2, primary_2_only, 1));
  CHECK(same_columns(primary_2, primary_2_only, 3));

  // Efficiency status: the selection is recorded; absent without the option.
  const auto *status = first_efficiency_status(with_targets);
  CHECK(status != nullptr);
  if (status != nullptr) {
    CHECK(std::get<std::vector<double>>(status->at("scattering.primaries")) ==
          std::vector<double>({1.0}));
  }
  const auto all =
      records_of(propagate(scatter3_stream({{1, n, -1}}, n), scattering_config(table, true)).bytes);
  const auto *all_status = first_efficiency_status(all);
  CHECK(all_status != nullptr && all_status->count("scattering.primaries") == 0);
}

// --telescopes 2,3 with scattering: no block of telescope 1; blocks 2 and 3 equal the blocks of
// the full run (the scattering targets are the kept telescopes). The summary counts the photons
// that are written.
void test_scattering_telescope_selection() {
  const auto table = real_table();
  const std::size_t n = 300;
  const std::string input = scatter3_stream({{1, n, -1}, {2, n, -1}, {3, n, -1}}, n);
  const auto full = records_of(propagate(input, scattering_config(table, true)).bytes);

  auto kept_config = scattering_config(table, true);
  kept_config.telescopes = std::vector<std::uint32_t>{3, 2};
  const auto kept_result = propagate(input, kept_config);
  const auto kept = records_of(kept_result.bytes);
  CHECK(!has_block(kept, 1));
  CHECK(has_block(kept, 2) && has_block(kept, 3));
  CHECK(photon_rows(full, 2) > 0 && photon_rows(full, 3) > 0);
  CHECK(same_columns(kept, full, 2));
  CHECK(same_columns(kept, full, 3));

  CHECK(kept_result.summary.photons_in == 2 * n);
  CHECK(kept_result.summary.photons_out == photon_rows(kept, 2) + photon_rows(kept, 3));
  CHECK_NEAR(kept_result.summary.weight_out,
             telescope_photons(kept, 2) + telescope_photons(kept, 3),
             1e-6 * kept_result.summary.weight_out);

  // Telescope 1 is not a target and has no own block here: no block at all for it.
  const auto only_1_primary = records_of(
      propagate(scatter3_stream({{1, n, -1}, {2, 0, -1}, {3, 0, -1}}, n), kept_config).bytes);
  CHECK(!has_block(only_1_primary, 1));
  CHECK(photon_rows(only_1_primary, 2) > 0);
}

// A CORSIKA array reuse (several array_index values in one event) is rejected with scattering;
// one array_index per event is accepted.
void test_scattering_array_index() {
  const auto table = real_table();
  const std::size_t n = 100;
  const auto config = scattering_config(table, true);
  CHECK(accepts([&] { propagate(scatter3_stream({{1, n, 4}, {2, n, 4}}, n), config); }));
  const std::string message =
      message_of([&] { propagate(scatter3_stream({{1, n, 0}, {2, n, 1}}, n), config); });
  CHECK(message.find("single scattering needs one array_index per event") != std::string::npos);
}

// A run whose blocks hold the same photons (telescope_photons_identical, written by the sources
// for more than one telescope) is not scattered without naming the primaries: all blocks would
// count each photon once per telescope. With one primary the scattered photons are the same as
// for a single block.
void test_scattering_identical_blocks() {
  const auto table = real_table();
  const std::size_t n = 100;
  const std::string input = scatter3_stream({{1, n, -1}, {2, n, -1}, {3, n, -1}}, n, true);
  const std::string message = message_of([&] { propagate(input, scattering_config(table, true)); });
  CHECK(message.find("telescope_photons_identical") != std::string::npos);
  CHECK(message.find("--scattering-primaries") != std::string::npos);

  auto config = scattering_config(table, true);
  config.scattering_primaries = std::vector<std::uint32_t>{1};
  CHECK(accepts([&] { propagate(input, config); }));
  config.scattering_primaries = std::vector<std::uint32_t>{1, 2};
  CHECK(throws_with([&] { propagate(input, config); }, "exactly one"));
  CHECK(accepts(
      [&] { propagate(scatter3_stream({{1, n, -1}, {2, n, -1}, {3, n, -1}}, n), config); }));

  // The key is only a marker: without scattering, and with the key absent, nothing changes.
  auto no_scattering = scattering_config(table, true);
  no_scattering.scattering = obdeect::propagation::ScatteringConfig{};
  no_scattering.scattering_table.reset();
  CHECK(accepts([&] { propagate(input, no_scattering); }));
  CHECK(accepts([&] {
    propagate(scatter3_stream({{1, n, -1}, {2, n, -1}, {3, n, -1}}, n),
              scattering_config(table, true));
  }));
}

// Invalid ids and combinations are rejected: id 0, an id the run does not have, an empty list,
// and the option without scattering.
void test_scattering_primaries_rejects() {
  const auto table = real_table();
  const std::size_t n = 10;
  const std::string input = scatter3_stream({{1, n, -1}, {2, n, -1}, {3, n, -1}}, n);
  const auto with_primaries = [&](std::vector<std::uint32_t> ids) {
    auto config = scattering_config(table, true);
    config.scattering_primaries = std::move(ids);
    return config;
  };
  CHECK(throws_with([&] { propagate(input, with_primaries({0})); }, "1-based"));
  CHECK(throws_with([&] { propagate(input, with_primaries({4})); }, "names telescope"));
  CHECK(throws_with([&] { propagate(input, with_primaries({1, 4})); }, "names telescope"));
  CHECK(throws_with([&] { propagate(input, with_primaries({})); }, "is empty"));
  auto no_scattering = config_for(table);
  no_scattering.scattering_primaries = std::vector<std::uint32_t>{1};
  CHECK(throws_with([&] { propagate(input, no_scattering); }, "needs scattering"));
}

// Same file, different spellings: the output must not truncate the input.
void test_same_file() {
  const std::string data = OBDEECT_PROPAGATION_TEST_DATA_DIR;
  const std::string table = data + "/atm_trans_2000_1_10_0_0_2000.dat";
  CHECK(obdeect::propagation::same_file(table, table));
  CHECK(obdeect::propagation::same_file(table, data + "/../data/atm_trans_2000_1_10_0_0_2000.dat"));
  CHECK(!obdeect::propagation::same_file(table, data + "/atmprof_ecmwf_north_winter_fixed.dat"));
  // An output that does not exist yet, named through "..".
  CHECK(
      obdeect::propagation::same_file(data + "/new_output.dat", data + "/../data/new_output.dat"));
  CHECK(!obdeect::propagation::same_file(table, data + "/new_output.dat"));
}

// The input must end with stream_end and nothing may follow it.
void test_rejects_incomplete_stream() {
  const auto input = ground_stream(4, 4);
  // The stream reader reports these as stream format errors, not as configuration errors.
  CHECK(throws_with<obdeect::stream::MalformedStreamError>(
      [&] { propagate(input + "trailing", config_for(zero_table())); }, "data after stream_end"));
  CHECK(throws_with<obdeect::stream::TruncatedStreamError>(
      [&] { propagate(input.substr(0, input.size() - 1), config_for(zero_table())); },
      "truncated"));
}

// The transmission table's H2 must match the configured site altitude (25 m tolerance).
void test_rejects_site_mismatch() {
  auto config = config_for(zero_table()); // H2 = 2000 m
  config.site_altitude_m = 2100.0;
  CHECK(throws_with([&] { propagate(ground_stream(4, 4), config); },
                    "does not match the site altitude"));
}

// telescope_end needs an open telescope with the same id.
void test_rejects_telescope_end_mismatch() {
  const obdeect::stream::Metadata header{
      {"format_major", std::int64_t{obdeect::stream::format_major}},
      {"format_minor", std::int64_t{obdeect::stream::format_minor}},
      {"producer", std::string("test")}};
  const auto no_open = raw_metadata(RecordType::stream, header) +
                       raw_metadata(RecordType::run, run_keys(0)) +
                       raw_metadata(RecordType::event, event_keys()) +
                       raw_metadata(RecordType::telescope_end, telescope_end_keys(1)) +
                       raw_record(RecordType::stream_end, "");
  CHECK(throws_with<std::runtime_error>([&] { propagate(no_open, config_for(zero_table())); },
                                        "telescope_end without telescope"));

  const auto other = make_stream([&](obdeect::stream::Writer &writer) {
    writer.write_metadata(RecordType::run, run_keys(0));
    writer.write_metadata(RecordType::event, event_keys());
    writer.write_metadata(RecordType::telescope, telescope_keys(1, Frame::ground));
    writer.write_metadata(RecordType::telescope_end, telescope_end_keys(2));
    writer.write_metadata(RecordType::event_end, {});
    writer.write_metadata(RecordType::run_end, {});
  });
  CHECK(throws_with([&] { propagate(other, config_for(zero_table())); }, "not open"));
}

// A run level 24 m above the site (inside the tolerance) is used for everything: the output
// equals the output of a configuration whose site is that level.
void test_run_observation_level() {
  const auto profile = ecmwf_profile();
  obdeect::stream::Metadata run = run_keys(0);
  run["observation_level_m"] = 2024.0;
  const auto input = sky_stream(run, 1, [](std::size_t) {
    return Row{.x = 150.0,
               .y = -40.0,
               .z = 10000.0,
               .cx = std::sqrt(3.0) / 2.0,
               .cy = 0.0,
               .cz = -0.5,
               .t = 5.0,
               .zem = 0.0,
               .w = 1.0};
  });
  auto run_level_only = config_for(zero_table()); // site 2000 m, run level 2024 m
  run_level_only.profile.emplace(profile);
  run_level_only.profile_source = "ecmwf";
  auto run_level_site = config_for(zero_table()); // site 2024 m, run level 2024 m
  run_level_site.site_altitude_m = 2024.0;
  run_level_site.profile.emplace(profile);
  run_level_site.profile_source = "ecmwf";
  const auto a = records_of(propagate(input, run_level_only).bytes);
  const auto b = records_of(propagate(input, run_level_site).bytes);
  CHECK(photon_rows(a, 1) == 1);
  CHECK(photon_column(a, 1, Column::x) == photon_column(b, 1, Column::x));
  CHECK(photon_column(a, 1, Column::y) == photon_column(b, 1, Column::y));
  CHECK(photon_column(a, 1, Column::t) == photon_column(b, 1, Column::t));
  CHECK(photon_column(a, 1, Column::zem) == photon_column(b, 1, Column::zem));
}

// Non-finite sky input (x, y, cz) and a non-finite run observation level are rejected.
void test_rejects_non_finite_input() {
  const double nan = obdeect_test::kNan;
  const double inf = obdeect_test::kInf;
  const auto with = [](std::function<void(Row &)> set) {
    return [set](std::size_t) {
      Row row{.x = 150.0,
              .y = -40.0,
              .z = 10000.0,
              .cx = 0.0,
              .cy = 0.0,
              .cz = -1.0,
              .t = 5.0,
              .zem = 0.0,
              .w = 1.0};
      set(row);
      return row;
    };
  };
  const obdeect::stream::Metadata run = run_keys(0);
  CHECK(throws_with<std::runtime_error>(
      [&] {
        propagate(sky_stream(run, 1, with([&](Row &r) { r.x = nan; })), config_for(zero_table()));
      },
      "not finite"));
  CHECK(throws_with<std::runtime_error>(
      [&] {
        propagate(sky_stream(run, 1, with([&](Row &r) { r.y = inf; })), config_for(zero_table()));
      },
      "not finite"));
  CHECK(throws_with<std::runtime_error>(
      [&] {
        propagate(sky_stream(run, 1, with([&](Row &r) { r.cz = nan; })), config_for(zero_table()));
      },
      "not finite"));

  obdeect::stream::Metadata nan_level = run_keys(0);
  nan_level["observation_level_m"] = nan;
  const auto only_run = make_stream([&](obdeect::stream::Writer &writer) {
    writer.write_metadata(RecordType::run, nan_level);
    writer.write_metadata(RecordType::run_end, {});
  });
  CHECK(throws_with([&] { propagate(only_run, config_for(zero_table())); }, "is not finite"));
}

// Acceptance of one photon with od_focus taken from the table as tau(h + pathlen) - tau(h)
// (telescope_depths), at the telescope altitude h.
double expected_acceptance(const obdeect::propagation::TransmissionTable &table, double lambda_nm,
                           double zem_m, double cx, double cy, double h_m, double pathlen_m) {
  const double od_tel = table.optical_depth(lambda_nm, h_m);
  const double od_focus = table.optical_depth(lambda_nm, h_m + pathlen_m) - od_tel;
  return table.transmission2<double>(
      lambda_nm, zem_m, obdeect::propagation::airmass<double>(cx, cy), od_tel, od_focus);
}

// Telescope 1 gets the default path (28 m), telescope 2 its override (0 m). The acceptance p of
// every output row matches the formula with that telescope's path, and the efficiency status lists
// both. A CORSIKA array reuse is another record of the same telescope in the event: the output
// first_index continues across the records and starts again at 0 in the next event.
void test_output_index_continues_across_array_reuses() {
  const std::size_t n = 100;
  const auto input = make_stream([&](obdeect::stream::Writer &writer) {
    writer.write_metadata(RecordType::run, run_keys(0));
    for (const std::int64_t event : {7, 8}) {
      auto event_meta = event_keys();
      event_meta["event_number"] = i64(event);
      writer.write_metadata(RecordType::event, event_meta);
      for (const std::int64_t array :
           event == 7 ? std::vector<std::int64_t>{0, 1} : std::vector<std::int64_t>{0}) {
        auto telescope = telescope_keys(1, Frame::ground);
        telescope["array_index"] = i64(array);
        writer.write_metadata(RecordType::telescope, telescope);
        writer.write_chunk(make_chunk(Frame::ground, 1, array * n, n, ground_row));
        writer.write_metadata(RecordType::telescope_end, telescope_end_keys(1));
      }
      writer.write_metadata(RecordType::event_end, {});
    }
    writer.write_metadata(RecordType::run_end, {});
  });
  auto config = config_for(zero_table());
  config.mode = obdeect::propagation::OutputMode::weighted;
  std::vector<std::uint64_t> firsts;
  for (const auto &record : records_of(propagate(input, config).bytes)) {
    if (record.type == RecordType::photons) {
      firsts.push_back(record.chunk.first_index);
    }
  }
  CHECK(firsts == std::vector<std::uint64_t>({0, n, 0}));
}

void test_pathlen_per_telescope() {
  const auto table = real_table();
  const auto input = ground_stream(3000, 3000);
  auto config = config_for(table);
  config.store_p = true;
  config.mode = obdeect::propagation::OutputMode::weighted;
  config.default_pathlen_m = 28.0;
  config.telescope_pathlen_m = {{2, 0.0}};
  const auto records = records_of(propagate(input, config).bytes);
  const auto *efficiency_status = first_efficiency_status(records);
  CHECK(efficiency_status != nullptr);
  if (efficiency_status != nullptr) {
    const auto it = efficiency_status->find("atmosphere.pathlen_m");
    CHECK(it != efficiency_status->end());
    if (it != efficiency_status->end()) {
      CHECK(std::get<std::vector<double>>(it->second) == std::vector<double>({28.0, 0.0}));
    }
  }
  // Without overrides the efficiency status holds the default for every telescope (0 unless set).
  auto plain = config_for(table);
  plain.store_p = true;
  plain.mode = obdeect::propagation::OutputMode::weighted;
  const auto plain_records = records_of(propagate(input, plain).bytes);
  const auto *plain_efficiency_status = first_efficiency_status(plain_records);
  CHECK(plain_efficiency_status != nullptr);
  if (plain_efficiency_status != nullptr) {
    CHECK(std::get<std::vector<double>>(plain_efficiency_status->at("atmosphere.pathlen_m")) ==
          std::vector<double>({0.0, 0.0}));
  }

  for (const std::uint32_t telescope : {1U, 2U}) {
    const double pathlen = telescope == 1 ? 28.0 : 0.0;
    const auto p = photon_column(records, telescope, Column::p);
    const auto lambda = photon_column(records, telescope, Column::wavelength);
    const auto zem = photon_column(records, telescope, Column::zem);
    const auto cx = photon_column(records, telescope, Column::cx);
    const auto cy = photon_column(records, telescope, Column::cy);
    CHECK(!p.empty());
    CHECK(p.size() == lambda.size() && p.size() == zem.size() && p.size() == cx.size() &&
          p.size() == cy.size());
    if (p.size() != lambda.size() || p.size() != zem.size() || p.size() != cx.size() ||
        p.size() != cy.size()) {
      continue;
    }
    double max_deviation = 0.0;
    for (std::size_t i = 0; i < p.size(); ++i) {
      const double expected =
          expected_acceptance(table, lambda[i], zem[i], cx[i], cy[i], site_m, pathlen);
      max_deviation = std::max(max_deviation, std::abs(static_cast<double>(p[i]) - expected));
    }
    CHECK(max_deviation <= 1e-6);
    std::fprintf(stderr, "telescope %u (pathlen %g m): max |p - reference| = %.3g\n", telescope,
                 pathlen, max_deviation);
  }

  // The 28 m path changes the acceptance (telescope 1 against the same photons with 0 m).
  const auto records_zero = records_of(propagate(input, plain).bytes);
  const auto p_28 = photon_column(records, 1, Column::p);
  const auto p_0 = photon_column(records_zero, 1, Column::p);
  double largest_change = 0.0;
  for (std::size_t i = 0; i < std::min(p_28.size(), p_0.size()); ++i) {
    largest_change = std::max(largest_change, std::abs(static_cast<double>(p_28[i] - p_0[i])));
  }
  CHECK(largest_change > 1e-5);
}

// Scattered photons of telescope 1 get the in-telescope factor exp(-od_focus(lambda)) of their
// telescope (path 28 m), in weighted mode per photon. Telescope 1 has no block: its output is
// scattered photons only, from the primaries of telescope 2 (same draws for both runs).
void test_scattered_pathlen() {
  const auto table = real_table();
  const std::size_t n = 400;
  const auto input = make_stream([&](obdeect::stream::Writer &writer) {
    writer.write_metadata(RecordType::run, scatter_run_keys());
    writer.write_metadata(RecordType::event, event_keys());
    writer.write_metadata(RecordType::telescope, telescope_keys(2, Frame::sky));
    writer.write_chunk(beam_chunk(2, 0, n, 200.0));
    writer.write_metadata(RecordType::telescope_end, telescope_end_keys(2));
    writer.write_metadata(RecordType::event_end, {});
    writer.write_metadata(RecordType::run_end, {});
  });
  auto zero = scattering_config(table, true);
  auto path = scattering_config(table, true);
  path.telescope_pathlen_m = {{1, 28.0}};
  const auto records_0 = records_of(propagate(input, zero).bytes);
  const auto records_28 = records_of(propagate(input, path).bytes);
  const auto w_0 = photon_column(records_0, 1, Column::w);
  const auto w_28 = photon_column(records_28, 1, Column::w);
  const auto lambda = photon_column(records_0, 1, Column::wavelength);
  CHECK(!w_0.empty());
  CHECK(w_0.size() == w_28.size() && w_0.size() == lambda.size());
  if (w_0.size() != w_28.size() || w_0.size() != lambda.size() || w_0.empty()) {
    return;
  }
  const auto depths = table.telescope_depths(site_m, 28.0); // telescope 1 at the site altitude
  double sum_0 = 0.0;
  double sum_28 = 0.0;
  double mean_factor = 0.0;
  double max_deviation = 0.0;
  for (std::size_t i = 0; i < w_0.size(); ++i) {
    const auto iwl = static_cast<std::size_t>(lambda[i]);
    const double factor = std::exp(-depths.od_focus[iwl]);
    max_deviation = std::max(max_deviation, std::abs(static_cast<double>(w_28[i]) -
                                                     static_cast<double>(w_0[i]) * factor) /
                                                static_cast<double>(w_0[i]));
    sum_0 += static_cast<double>(w_0[i]);
    sum_28 += static_cast<double>(w_28[i]);
    mean_factor += factor / static_cast<double>(w_0.size());
  }
  CHECK(max_deviation <= 1e-5);
  // The 28 m factor is not 1 here, so the check above is not vacuous.
  CHECK(std::abs(1.0 - mean_factor) > 1e-4);
  CHECK_NEAR(sum_28 / sum_0, mean_factor, 1e-5);
  std::fprintf(stderr,
               "scattered pathlen: weight ratio %.8g, mean factor %.8g, max rel. dev %.3g\n",
               sum_28 / sum_0, mean_factor, max_deviation);
}

// Invalid path lengths and ids are rejected: negative, NaN, infinite, id 0, and an id the run does
// not have (checked when the run record is read).
void test_pathlen_rejects() {
  const auto input = ground_stream(10, 10);
  const auto table = zero_table();
  const auto rejected =
      [&](const std::function<void(obdeect::propagation::PropagatorConfig &)> &edit,
          const char *fragment) {
        auto config = config_for(table);
        edit(config);
        return throws_with([&] { propagate(input, config); }, fragment);
      };
  CHECK(rejected([](obdeect::propagation::PropagatorConfig &c) { c.default_pathlen_m = -1.0; },
                 "pathlen must be finite and not negative"));
  CHECK(rejected(
      [](obdeect::propagation::PropagatorConfig &c) {
        c.default_pathlen_m = std::numeric_limits<double>::quiet_NaN();
      },
      "pathlen must be finite and not negative"));
  CHECK(rejected(
      [](obdeect::propagation::PropagatorConfig &c) {
        c.default_pathlen_m = std::numeric_limits<double>::infinity();
      },
      "pathlen must be finite and not negative"));
  CHECK(rejected(
      [](obdeect::propagation::PropagatorConfig &c) { c.telescope_pathlen_m = {{1, -0.5}}; },
      "pathlen must be finite and not negative"));
  CHECK(rejected(
      [](obdeect::propagation::PropagatorConfig &c) {
        c.telescope_pathlen_m = {{2, std::numeric_limits<double>::quiet_NaN()}};
      },
      "pathlen must be finite and not negative"));
  CHECK(rejected(
      [](obdeect::propagation::PropagatorConfig &c) { c.telescope_pathlen_m = {{0, 1.0}}; },
      "telescope ids are 1-based"));
  CHECK(rejected(
      [](obdeect::propagation::PropagatorConfig &c) { c.telescope_pathlen_m = {{3, 1.0}}; },
      "names telescope"));
  CHECK(accepts([&] {
    auto config = config_for(table);
    config.telescope_pathlen_m = {{2, 0.0}};
    propagate(input, config);
  }));
}

} // namespace

// Vertical upward primaries (cz = +1) 1 m above the observation level, wavelength 355 nm,
// weights 1 to 3, in chunks of chunk_rows rows, for telescope 1 (block) of the run.
obdeect::stream::PhotonChunk upward_chunk(std::uint32_t telescope, std::size_t first,
                                          std::size_t n) {
  obdeect::stream::PhotonChunk chunk;
  chunk.telescope_id = telescope;
  chunk.frame = Frame::sky;
  chunk.first_index = first;
  const std::uint32_t mask =
      obdeect::stream::column_bit(Column::x) | obdeect::stream::column_bit(Column::y) |
      obdeect::stream::column_bit(Column::z) | obdeect::stream::column_bit(Column::cx) |
      obdeect::stream::column_bit(Column::cy) | obdeect::stream::column_bit(Column::cz) |
      obdeect::stream::column_bit(Column::t) | obdeect::stream::column_bit(Column::w) |
      obdeect::stream::column_bit(Column::wavelength);
  chunk.resize(n, mask);
  for (std::size_t r = 0; r < n; ++r) {
    chunk[Column::x][r] = 0.0F;
    chunk[Column::y][r] = 0.0F;
    chunk[Column::z][r] = 1.0F;
    chunk[Column::cx][r] = 0.0F;
    chunk[Column::cy][r] = 0.0F;
    chunk[Column::cz][r] = 1.0F;
    chunk[Column::t][r] = 0.0F;
    chunk[Column::w][r] = static_cast<float>(1 + (first + r) % 3);
    chunk[Column::wavelength][r] = 355.0F;
  }
  return chunk;
}

// Stream of one event: upward primaries in telescope 1's block, telescopes 1 and 2 above the
// ground (centres at 500.7 m above the observation level).
std::string upward_stream(std::size_t n, std::size_t chunk_rows) {
  obdeect::stream::Metadata run = scatter_run_keys();
  run["telescope_z_m"] = std::vector<double>{500.7, 500.7};
  return make_stream([&](obdeect::stream::Writer &writer) {
    writer.write_metadata(RecordType::run, run);
    writer.write_metadata(RecordType::event, event_keys());
    writer.write_metadata(RecordType::telescope, telescope_keys(1, Frame::sky));
    for (std::size_t first = 0; first < n; first += chunk_rows) {
      writer.write_chunk(upward_chunk(1, first, std::min(chunk_rows, n - first)));
    }
    writer.write_metadata(RecordType::telescope_end, telescope_end_keys(1));
    writer.write_metadata(RecordType::event_end, {});
    writer.write_metadata(RecordType::run_end, {});
  });
}

// Sum of the weights of the photons of one telescope with cz > 0 (upward at the plane).
double upward_weight(const std::vector<obdeect::stream::Record> &records, std::uint32_t telescope) {
  const auto w = photon_column(records, telescope, Column::w);
  const auto cz = photon_column(records, telescope, Column::cz);
  CHECK(w.size() == cz.size());
  double total = 0.0;
  for (std::size_t i = 0; i < w.size() && i < cz.size(); ++i) {
    if (cz[i] > 0.0F) {
      total += static_cast<double>(w[i]);
    }
  }
  return total;
}

// Upward primaries: the scattered photons that go up to a telescope centre above their
// scattering point reach the plane with cz > 0 kept. Their weight is the kernel result for the
// rows with nz > 0 below the centre, times the envelope (0.5). The primaries are unchanged, so the
// upward weight added by scattering is that difference. Output does not depend on the chunk size
// or the thread count.
void test_upward_scattering_end_to_end() {
  const auto table = real_table();
  const std::size_t n = 400;
  const std::string input = upward_stream(n, n);
  auto off = scattering_config(table, true);
  off.scattering = obdeect::propagation::ScatteringConfig{};
  off.scattering_table.reset();
  const auto without = records_of(propagate(input, off).bytes);
  const auto with = records_of(propagate(input, scattering_config(table, true)).bytes);

  obdeect::propagation::ScatteringConfig config;
  config.enabled = true;
  config.points_per_photon = 8;
  const double telescope_z = 500.7;
  const std::vector<obdeect::propagation::ScatterTelescope> sphere = {
      {1, 3000.0, 0.0, telescope_z, 12.0}, {2, 0.0, -2500.0, telescope_z, 12.0}};
  // Same primaries as the run (vertical upward, z = 1 m above the observation level).
  std::vector<std::vector<obdeect::stream::PhotonChunk>> lists(sphere.size());
  obdeect::propagation::scatter_chunk(config, scattering_table(), table, sphere,
                                      upward_chunk(1, 0, n), scatter_seed, 7, 0, lists);
  const float h_c = static_cast<float>(site_m + telescope_z);
  for (std::size_t t = 0; t < sphere.size(); ++t) {
    double expected = 0.0;
    std::size_t rows = 0;
    for (const auto &piece : lists[t]) {
      for (std::size_t r = 0; r < piece.rows(); ++r) {
        if (piece[Column::cz][r] > 0.0F && piece[Column::zem][r] < h_c) {
          expected += static_cast<double>(piece[Column::w][r]);
          ++rows;
        }
      }
    }
    const auto telescope = static_cast<std::uint32_t>(t + 1);
    const double added = upward_weight(with, telescope) - upward_weight(without, telescope);
    CHECK(rows > 0);
    CHECK(expected > 0.0);
    CHECK_NEAR(added, 0.5 * expected, 1e-5 * expected);
  }

  // Chunk sizes and threads: the same output.
  for (const std::size_t chunk_rows : {std::size_t{77}, n}) {
    for (const unsigned threads : {1U, 3U}) {
      auto config_threads = scattering_config(table, true);
      config_threads.threads = threads;
      const auto records =
          records_of(propagate(upward_stream(n, chunk_rows), config_threads).bytes);
      for (const std::uint32_t telescope : {1U, 2U}) {
        for (const Column c : {Column::x, Column::y, Column::t, Column::w, Column::cz}) {
          CHECK(photon_column(records, telescope, c) == photon_column(with, telescope, c));
        }
      }
    }
  }
}

// ---- Accounting and input checks of the run ---------------------------------------------

// Photon blocks of a telescope must not repeat an index within an event (first_index + row keys the
// random draws): a block that restarts at 0 or overlaps an earlier one is rejected. Any order and
// gaps are allowed, and the result does not depend on the order of the blocks.
void test_first_index_must_not_repeat() {
  const std::size_t n = 10;
  const auto sky_unit = [](std::size_t i) {
    Row row = sky_row(i);
    row.w = 1.0;
    return row;
  };
  const auto stream_of = [&](const std::vector<std::uint64_t> &firsts) {
    return make_stream([&](obdeect::stream::Writer &writer) {
      writer.write_metadata(RecordType::run, run_keys(0));
      writer.write_metadata(RecordType::event, event_keys());
      writer.write_metadata(RecordType::telescope, telescope_keys(1, Frame::sky));
      for (const std::uint64_t first : firsts) {
        writer.write_chunk(make_chunk(Frame::sky, 1, first, n, sky_unit));
      }
      writer.write_metadata(RecordType::telescope_end, telescope_end_keys(1));
      writer.write_metadata(RecordType::event_end, {});
      writer.write_metadata(RecordType::run_end, {});
    });
  };
  const auto config = config_for(zero_table());
  CHECK(throws_with([&] { propagate(stream_of({0, 0}), config); }, "repeats photon indices"));
  CHECK(throws_with([&] { propagate(stream_of({0, n / 2}), config); }, "repeats photon indices"));
  CHECK(
      throws_with([&] { propagate(stream_of({n, 0, n / 2}), config); }, "repeats photon indices"));
  const auto result = propagate(stream_of({0, n}), config);
  CHECK(result.summary.photons_in == 2 * n);
  CHECK(propagate(stream_of({0, n + 1}), config).summary.photons_in == 2 * n); // a gap
  // The same photons in the other block order give the same summary.
  CHECK(propagate(stream_of({n, 0}), config).summary.photons_out == result.summary.photons_out);
}

// With scattering, one telescope block per telescope and event: the scattered photons of a
// telescope are written in its block, and a second block would need its own scattered photons.
void test_scattering_rejects_repeated_block() {
  const std::size_t n = 20;
  const auto config = scattering_config(real_table(), true);
  const std::string message =
      message_of([&] { propagate(scatter3_stream({{1, n, -1}, {1, n, -1}}, n), config); });
  CHECK(message.find("one telescope block per telescope") != std::string::npos);
}

// The propagator keeps pointers into its own configuration (config_.scattering.air_profile): it
// must not be copied or moved.
void test_propagator_not_copyable() {
  using obdeect::propagation::Propagator;
  static_assert(!std::is_copy_constructible_v<Propagator>);
  static_assert(!std::is_copy_assignable_v<Propagator>);
  static_assert(!std::is_move_constructible_v<Propagator>);
  static_assert(!std::is_move_assignable_v<Propagator>);
  CHECK(true);
}

// Thinned output: every photon has one fate. For rows of weight 1, photons_in = photons_out +
// dropped + thinned_out (thinned_out counts the photons removed by the acceptance draw).
void test_thinned_summary_closes() {
  const std::size_t n = 500;
  const auto sky_unit = [](std::size_t i) {
    Row row = sky_row(i);
    row.w = 1.0;
    return row;
  };
  const auto input = make_stream([&](obdeect::stream::Writer &writer) {
    writer.write_metadata(RecordType::run, run_keys(0));
    writer.write_metadata(RecordType::event, event_keys());
    writer.write_metadata(RecordType::telescope, telescope_keys(1, Frame::sky));
    writer.write_chunk(make_chunk(Frame::sky, 1, 0, n, sky_unit));
    writer.write_metadata(RecordType::telescope_end, telescope_end_keys(1));
    writer.write_metadata(RecordType::event_end, {});
    writer.write_metadata(RecordType::run_end, {});
  });
  const auto result = propagate(input, config_for(real_table()));
  const auto &summary = result.summary;
  CHECK(summary.photons_in == n);
  CHECK(summary.dropped > 0);
  CHECK(summary.thinned_out > 0.0);
  CHECK(std::abs(summary.thinned_out + static_cast<double>(summary.photons_out + summary.dropped) -
                 static_cast<double>(summary.photons_in)) < 1e-9);
  CHECK(std::abs(summary.weight_out - static_cast<double>(summary.photons_out)) < 1e-9);
}

// RowPool: the blocks cover the rows, the pool is reused by several runs, and the error of the
// lowest failing block is rethrown after every block has run.
void test_row_pool() {
  obdeect::propagation::RowPool pool(4);
  CHECK(pool.threads() >= 1 && pool.threads() <= 4);
  const std::size_t rows = 3 * obdeect::propagation::row_block + 17;
  for (int round = 0; round < 3; ++round) {
    std::vector<int> seen(rows, 0);
    pool.run(rows, [&](std::size_t begin, std::size_t end) {
      for (std::size_t row = begin; row < end; ++row) {
        seen[row] += 1;
      }
    });
    CHECK(std::all_of(seen.begin(), seen.end(), [](int count) { return count == 1; }));
  }
  std::vector<int> failed_blocks;
  std::string message;
  try {
    pool.run(4 * obdeect::propagation::row_block, [&](std::size_t begin, std::size_t) {
      const std::size_t block = begin / obdeect::propagation::row_block;
      if (block == 1 || block == 3) {
        throw std::runtime_error("block " + std::to_string(block));
      }
    });
  } catch (const std::runtime_error &error) {
    message = error.what();
  }
  CHECK(message == "block 1");
  // The pool still works after an error.
  std::size_t total = 0;
  std::mutex total_mutex;
  pool.run(rows, [&](std::size_t begin, std::size_t end) {
    const std::lock_guard<std::mutex> lock(total_mutex);
    total += end - begin;
  });
  CHECK(total == rows);
}

// telescope_end photons_fiducial passes through unchanged (123.5 for an input with photons 99.0);
// photons keeps its meaning (sum of w of the output). Without the key the output has none, also
// for a telescope with scattered photons but no input block.
void test_telescope_end_fiducial() {
  const std::size_t n = 300;
  // Vertical photons at the centre of telescope 1 (x = 100 m).
  const auto write_block = [&](obdeect::stream::Writer &writer, bool with_key) {
    writer.write_metadata(RecordType::telescope, telescope_keys(1, Frame::sky));
    writer.write_chunk(make_chunk(Frame::sky, 1, 0, n, [](std::size_t) {
      return Row{.x = 100.0,
                 .y = 0.0,
                 .z = 10000.0,
                 .cx = 0.0,
                 .cy = 0.0,
                 .cz = -1.0,
                 .t = 5.0,
                 .zem = 0.0,
                 .w = 1.0};
    }));
    obdeect::stream::Metadata end;
    end["telescope_id"] = i64(1);
    end["photons"] = 99.0; // not the sum of the output
    if (with_key) {
      end["photons_fiducial"] = 123.5;
    }
    writer.write_metadata(RecordType::telescope_end, end);
  };
  for (const bool with_key : {true, false}) {
    const auto input = make_stream([&](obdeect::stream::Writer &writer) {
      writer.write_metadata(RecordType::run, run_keys(0));
      writer.write_metadata(RecordType::event, event_keys());
      write_block(writer, with_key);
      writer.write_metadata(RecordType::event_end, {});
      writer.write_metadata(RecordType::run_end, {});
    });
    const auto records = records_of(propagate(input, config_for(zero_table())).bytes);
    const obdeect::stream::Metadata *end = nullptr;
    for (const auto &record : records) {
      if (record.type == RecordType::telescope_end) {
        end = &record.metadata;
      }
    }
    CHECK(end != nullptr);
    if (end == nullptr) {
      continue;
    }
    double sum_w = 0.0;
    for (float w : photon_column(records, 1, Column::w)) {
      sum_w += static_cast<double>(w);
    }
    CHECK(sum_w > 0.0);
    CHECK(std::abs(std::get<double>(end->at("photons")) - sum_w) < 1e-6 * sum_w);
    CHECK(sum_w != 99.0);
    if (with_key) {
      CHECK(std::get<double>(end->at("photons_fiducial")) == 123.5);
    } else {
      CHECK(end->count("photons_fiducial") == 0);
    }
  }

  // Scattered photons of telescopes 2 and 3 (no input block): their telescope_end has no key.
  // Telescope 1 keeps its photons_fiducial.
  const auto scattered = make_stream([&](obdeect::stream::Writer &writer) {
    writer.write_metadata(RecordType::run, scatter3_run_keys());
    writer.write_metadata(RecordType::event, event_keys());
    writer.write_metadata(RecordType::telescope, telescope_keys(1, Frame::sky));
    writer.write_chunk(beam_chunk(1, 0, n, 0.0));
    obdeect::stream::Metadata end = telescope_end_keys(1);
    end["photons_fiducial"] = 123.5;
    writer.write_metadata(RecordType::telescope_end, end);
    writer.write_metadata(RecordType::event_end, {});
    writer.write_metadata(RecordType::run_end, {});
  });
  auto config = scattering_config(real_table(), true);
  config.scattering_primaries = std::vector<std::uint32_t>{1};
  const auto records = records_of(propagate(scattered, config).bytes);
  std::size_t ends = 0;
  for (const auto &record : records) {
    if (record.type != RecordType::telescope_end) {
      continue;
    }
    ++ends;
    const auto id = std::get<std::int64_t>(record.metadata.at("telescope_id"));
    if (id == 1) {
      CHECK(std::get<double>(record.metadata.at("photons_fiducial")) == 123.5);
    } else {
      CHECK(record.metadata.count("photons_fiducial") == 0);
      CHECK(photon_rows(records, static_cast<std::uint32_t>(id)) > 0);
    }
  }
  CHECK(ends == 3);
}

int main() {
  return run_checks([] {
    test_output_index_continues_across_array_reuses();
    test_pathlen_per_telescope();
    test_scattered_pathlen();
    test_pathlen_rejects();
    test_efficiency_status_layout();
    test_expected_count();
    test_weighted_analytic();
    test_never_apply_twice();
    test_input_status_merged();
    test_chunk_size_determinism();
    test_sky_analytic();
    test_sky_refraction();
    test_wavelength_interpolation_stage();
    test_wavelength_range_at_table_end();
    test_dispersion_stage();
    test_horizon_photons_not_dropped();
    test_rejects_invalid_input();
    test_scattering_weights();
    test_scattering_not_attenuated_twice();
    test_scattered_time_reaches_plane();
    test_scattering_efficiency_status();
    test_scattering_chunk_determinism();
    test_scattering_rejects();
    test_scattering_needs_w_column();
    test_same_file();
    test_rejects_site_mismatch();
    test_rejects_incomplete_stream();
    test_rejects_telescope_end_mismatch();
    test_run_observation_level();
    test_rejects_non_finite_input();
    test_scattering_primaries();
    test_upward_scattering_end_to_end();
    test_scattering_telescope_selection();
    test_scattering_array_index();
    test_scattering_primaries_rejects();
    test_scattering_identical_blocks();
    test_first_index_must_not_repeat();
    test_scattering_rejects_repeated_block();
    test_propagator_not_copyable();
    test_thinned_summary_closes();
    test_row_pool();
    test_telescope_end_fiducial();
  });
}
