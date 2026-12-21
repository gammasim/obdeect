#include "check.hpp"

#include "obdeect/stream/unit_photons.hpp"

#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

using namespace obdeect::stream;

namespace {

struct Row {
  float x, y, cx, cy, cz, w;
};

// One run, one event, one telescope; the rows go in chunks of `chunk` rows.
std::string weighted_stream(const std::vector<Row> &rows, std::size_t chunk = 65536,
                            Frame frame = Frame::ground, Metadata run_keys = {},
                            Metadata end_keys = {}, bool with_cz = true) {
  std::ostringstream out;
  Writer writer(out, "test");
  run_keys["observation_level_m"] = 2000.0;
  writer.write_metadata(RecordType::run, run_keys);
  writer.write_metadata(RecordType::event, Metadata{{"event_number", std::int64_t{1}}});
  writer.write_metadata(RecordType::telescope, Metadata{{"telescope_id", std::int64_t{1}}});
  for (std::size_t first = 0; first < rows.size(); first += chunk) {
    const std::size_t n = std::min(chunk, rows.size() - first);
    PhotonChunk c;
    c.telescope_id = 1;
    c.frame = frame;
    c.first_index = first;
    c.resize(n, with_cz ? required_columns | column_bit(Column::cz) : required_columns);
    for (std::size_t i = 0; i < n; ++i) {
      const Row &r = rows[first + i];
      c[Column::x][i] = r.x;
      c[Column::y][i] = r.y;
      c[Column::cx][i] = r.cx;
      c[Column::cy][i] = r.cy;
      if (with_cz) {
        c[Column::cz][i] = r.cz;
      }
      c[Column::t][i] = static_cast<float>(first + i);
      c[Column::w][i] = r.w;
    }
    writer.write_chunk(c);
  }
  end_keys["telescope_id"] = std::int64_t{1};
  writer.write_metadata(RecordType::telescope_end, end_keys);
  writer.write_metadata(RecordType::event_end, {});
  writer.write_metadata(RecordType::run_end, {});
  writer.finish();
  return out.str();
}

struct Result {
  std::size_t rows{};
  bool all_unit{true};
  double photon_fraction{-1.0};
  double end_photons{-1.0};
  double end_fiducial{-1.0};
  std::vector<float> times;
};

Result convert(const std::string &input, const UnitPhotonOptions &options) {
  std::istringstream in(input);
  std::ostringstream out;
  stream_to_unit_photons(in, out, options);
  std::istringstream back(out.str());
  Reader reader{back};
  Record record;
  Result result;
  while (reader.next(record)) {
    if (record.type == RecordType::run) {
      const auto it = record.metadata.find("photon_fraction");
      if (it != record.metadata.end()) {
        result.photon_fraction = std::get<double>(it->second);
      }
    } else if (record.type == RecordType::telescope_end) {
      const auto photons = record.metadata.find("photons");
      if (photons != record.metadata.end()) {
        result.end_photons = std::get<double>(photons->second);
      }
      const auto fiducial = record.metadata.find("photons_fiducial");
      if (fiducial != record.metadata.end()) {
        result.end_fiducial = std::get<double>(fiducial->second);
      }
    } else if (record.type == RecordType::photons) {
      result.rows += record.chunk.rows();
      for (std::size_t i = 0; i < record.chunk.rows(); ++i) {
        result.all_unit = result.all_unit && record.chunk[Column::w][i] == 1.0F;
        result.times.push_back(record.chunk[Column::t][i]);
      }
    }
  }
  return result;
}

std::vector<Row> straight_down(std::size_t n, float w) {
  return std::vector<Row>(n, Row{1.0F, 2.0F, 0.0F, 0.0F, -1.0F, w});
}

void mean_is_weight_times_keep() {
  for (const float w : {0.3F, 5.0F, 400.0F}) {
    UnitPhotonOptions options;
    options.keep = 0.4;
    const std::size_t n = 20000;
    const Result result = convert(weighted_stream(straight_down(n, w)), options);
    const double expected = n * w * 0.4;
    CHECK_NEAR(static_cast<double>(result.rows), expected, 5.0 * std::sqrt(expected));
    CHECK(result.all_unit);
    CHECK_NEAR(result.photon_fraction, 0.4, 0.0);
  }
}

void field_of_view() {
  // The light travels along (0, -sin 15, -cos 15): the telescope points up to +y at zenith 15.
  const double ze = 15.0 * std::numbers::pi / 180.0;
  std::vector<Row> rows = {
      {0, 0, 0.0F, static_cast<float>(-std::sin(ze)), static_cast<float>(-std::cos(ze)), 1.0F},
      {0, 0, 0.0F, 0.0F, -1.0F, 1.0F}, // 15 degrees off the axis
  };
  rows.resize(2000, rows[0]);
  for (std::size_t i = 1; i < rows.size(); i += 2) {
    rows[i] = rows[1];
  }
  UnitPhotonOptions options;
  options.telescope_zenith_deg = 15.0;
  options.telescope_azimuth_deg = 270.0;
  options.keep = 1.0;
  options.fov_radius_deg = 10.0;
  const Result narrow = convert(weighted_stream(rows), options);
  options.fov_radius_deg = 20.0;
  const Result wide = convert(weighted_stream(rows), options);
  // Rows with w = 1 and keep = 1 give Poisson(1) copies: about one per row.
  CHECK_NEAR(static_cast<double>(narrow.rows), 1000.0, 5.0 * std::sqrt(1000.0));
  CHECK_NEAR(static_cast<double>(wide.rows), 2000.0, 5.0 * std::sqrt(2000.0));
  for (const float t : narrow.times) {
    CHECK(static_cast<std::size_t>(t) % 2 == 0); // only the on-axis rows
  }
}

// Azimuth is astronomical (clockwise from north, the direction the telescope points to). A
// telescope pointing north at zenith 30 sees light that travels towards -x (south) and down.
void azimuth_convention() {
  const float sz = 0.5F;
  const std::vector<Row> rows(400, Row{0, 0, -sz, 0.0F, -std::sqrt(1.0F - sz * sz), 4.0F});
  UnitPhotonOptions options;
  options.fov_radius_deg = 5.0;
  options.telescope_zenith_deg = 30.0;
  options.telescope_azimuth_deg = 0.0;
  CHECK(convert(weighted_stream(rows), options).rows > 1000);
  for (const double azimuth : {90.0, 180.0, 270.0}) {
    options.telescope_azimuth_deg = azimuth;
    CHECK(convert(weighted_stream(rows), options).rows == 0);
  }
}

void chunking_does_not_change_the_result() {
  std::vector<Row> rows = straight_down(500, 3.0F);
  UnitPhotonOptions options;
  options.seed = 9;
  const Result one = convert(weighted_stream(rows), options);
  const Result split = convert(weighted_stream(rows, 77), options);
  CHECK(one.rows == split.rows);
  CHECK(one.times == split.times);
  options.seed = 10;
  CHECK(convert(weighted_stream(rows), options).rows != one.rows);
}

void bookkeeping() {
  const std::vector<Row> rows = straight_down(1000, 2.0F);
  UnitPhotonOptions options;
  options.keep = 0.5;
  const Result result =
      convert(weighted_stream(rows, 65536, Frame::ground, {{"photon_fraction", 0.5}},
                              {{"photons", 2000.0}, {"photons_fiducial", 2000.0}}),
              options);
  CHECK_NEAR(result.photon_fraction, 0.25, 0.0); // successive steps multiply
  CHECK_NEAR(result.end_photons, static_cast<double>(result.rows), 0.0);
  CHECK_NEAR(result.end_fiducial, 2000.0, 0.0);
}

void limits_and_errors() {
  UnitPhotonOptions cut;
  cut.fov_radius_deg = 5.0;
  cut.telescope_zenith_deg = 30.0;
  cut.telescope_azimuth_deg = 0.0;
  CHECK(throws_with<std::invalid_argument>(
      [&] { convert(weighted_stream(straight_down(1, -1.0F)), cut); }, "weight"));
  // Non-finite column values are rejected by the stream reader before conversion.
  for (const float weight :
       {std::numeric_limits<float>::infinity(), -std::numeric_limits<float>::infinity(),
        std::numeric_limits<float>::quiet_NaN()}) {
    CHECK(throws_with<MalformedStreamError>(
        [&] { convert(weighted_stream(straight_down(1, weight)), cut); }, "not finite"));
  }
  CHECK(convert(weighted_stream(straight_down(1, 0.0F)), {}).rows == 0);
  // A mean beyond the range of an integer reaches the photon limit, it is not dropped.
  UnitPhotonOptions huge;
  CHECK(throws_with<std::runtime_error>(
      [&] { convert(weighted_stream(straight_down(1, 3.0e38F)), huge); }, "--max-photons"));
  // Photons in the camera frame have no sky axis: a field-of-view cut is refused.
  cut.fov_radius_deg = 5.0;
  cut.telescope_zenith_deg = 10.0;
  cut.telescope_azimuth_deg = 0.0;
  CHECK(throws_with(
      [&] { convert(weighted_stream(straight_down(1, 1.0F), 65536, Frame::camera), cut); },
      "frame"));
  cut.fov_radius_deg.reset();
  CHECK(convert(weighted_stream(straight_down(10, 1.0F), 65536, Frame::camera), cut).rows > 0);
  UnitPhotonOptions options;
  options.max_photons = 100.0;
  CHECK(throws_with<std::runtime_error>(
      [&] { convert(weighted_stream(straight_down(100, 50.0F)), options); }, "--max-photons"));
  options = {};
  options.keep = 0.0;
  CHECK(
      throws_with([&] { convert(weighted_stream(straight_down(1, 1.0F)), options); }, "fraction"));
  options = {};
  options.fov_radius_deg = 5.0;
  CHECK(
      throws_with([&] { convert(weighted_stream(straight_down(1, 1.0F)), options); }, "pointing"));
}

// The limits of every option are inclusive or exclusive exactly as documented in the messages.
void option_limits() {
  const std::string input = weighted_stream(straight_down(1, 1.0F));
  const auto accepted = [&](UnitPhotonOptions options) { (void)convert(input, options); };
  const auto rejected = [&](UnitPhotonOptions options, std::string_view fragment) {
    return throws_with([&] { (void)convert(input, options); }, fragment);
  };
  UnitPhotonOptions pointing;
  pointing.telescope_zenith_deg = 45.0;
  pointing.telescope_azimuth_deg = 0.0;

  // Kept fraction in (0, 1].
  UnitPhotonOptions keep;
  keep.keep = 1.0;
  accepted(keep);
  keep.keep = std::nextafter(1.0, 2.0);
  CHECK(rejected(keep, "kept fraction"));
  keep.keep = 0.0;
  CHECK(rejected(keep, "kept fraction"));

  // Field-of-view radius in (0, 180] degrees.
  UnitPhotonOptions fov = pointing;
  fov.fov_radius_deg = 180.0;
  accepted(fov);
  fov.fov_radius_deg = std::nextafter(180.0, 181.0);
  CHECK(rejected(fov, "field-of-view radius"));
  fov.fov_radius_deg = 0.0;
  CHECK(rejected(fov, "field-of-view radius"));
  fov.fov_radius_deg = std::numeric_limits<double>::min();
  accepted(fov);

  // Pointing zenith in [0, 90] degrees; the azimuth must be finite.
  UnitPhotonOptions zenith = pointing;
  zenith.fov_radius_deg = 10.0;
  for (const double ok : {0.0, 90.0}) {
    zenith.telescope_zenith_deg = ok;
    accepted(zenith);
  }
  for (const double bad : {std::nextafter(0.0, -1.0), std::nextafter(90.0, 91.0)}) {
    zenith.telescope_zenith_deg = bad;
    CHECK(rejected(zenith, "pointing zenith"));
  }
  zenith.telescope_zenith_deg = 45.0;
  zenith.telescope_azimuth_deg = std::numeric_limits<double>::infinity();
  CHECK(rejected(zenith, "pointing zenith"));

  // Photon limit: positive.
  UnitPhotonOptions limit;
  limit.max_photons = 0.0;
  CHECK(rejected(limit, "photon limit"));
  limit.max_photons = -1.0;
  CHECK(rejected(limit, "photon limit"));
  limit.max_photons = std::numeric_limits<double>::min();
  (void)convert(weighted_stream(straight_down(1, 0.0F)), limit); // no photon: within the limit
}

// The photon limit is inclusive: exactly as many photons as the limit are written, one fewer is an
// error. The total is measured first, so the test does not depend on the random draws.
void photon_limit_is_inclusive() {
  const std::string input = weighted_stream(straight_down(200, 3.0F));
  UnitPhotonOptions options;
  options.seed = 5;
  const double total = static_cast<double>(convert(input, options).rows);
  CHECK(total > 100.0);
  options.max_photons = total;
  CHECK(static_cast<double>(convert(input, options).rows) == total);
  options.max_photons = total - 1.0;
  CHECK(throws_with<std::runtime_error>([&] { (void)convert(input, options); }, "--max-photons"));
}

// Poisson draws: inversion below gaussian_from, the normal approximation from there on.
void poisson_switches_at_gaussian_from() {
  using unit_photons_detail::gaussian_from;
  using unit_photons_detail::poisson;
  CHECK(poisson(0.0, 0.5, 0.0) == 0.0);
  CHECK(poisson(-1.0, 0.5, 0.0) == 0.0);
  // u2 = 0: z = sqrt(-2 ln u1). For u1 = 0.5, z = 1.1774 and mean 20 gives floor(20 + 5.27 + 0.5).
  CHECK(poisson(gaussian_from, 0.5, 0.0) == 25.0);
  // Just below, the inversion returns the median of the distribution, about the mean.
  const double below = poisson(std::nextafter(gaussian_from, 0.0), 0.5, 0.0);
  CHECK(below >= 19.0 && below <= 21.0);
  // The normal approximation is clamped at zero: a large negative z does not give a count < 0.
  CHECK(poisson(gaussian_from, 1e-300, 0.5) == 0.0);
}

// Without a cz column the direction is completed as -sqrt(1 - cx^2 - cy^2): the field-of-view cut
// keeps the same rows as with an explicit cz.
void field_of_view_without_cz() {
  const double rad = std::numbers::pi / 180.0;
  std::vector<Row> rows;
  for (const double angle_deg : {0.0, 5.0, 9.0, 11.0, 25.0, 60.0}) {
    const double a = angle_deg * rad;
    rows.push_back(
        {0, 0, static_cast<float>(std::sin(a)), 0.0F, static_cast<float>(-std::cos(a)), 50.0F});
  }
  UnitPhotonOptions options;
  options.fov_radius_deg = 10.0;
  options.telescope_zenith_deg = 0.0; // straight down
  options.telescope_azimuth_deg = 0.0;
  options.keep = 1.0;
  const auto kept_rows = [](const Result &result) {
    std::vector<std::size_t> kept;
    for (const float t : result.times) {
      if (kept.empty() || kept.back() != static_cast<std::size_t>(t)) {
        kept.push_back(static_cast<std::size_t>(t));
      }
    }
    return kept;
  };
  const auto with_cz = kept_rows(convert(weighted_stream(rows), options));
  const auto without_cz =
      kept_rows(convert(weighted_stream(rows, 65536, Frame::ground, {}, {}, false), options));
  const std::vector<std::size_t> inside = {0, 1, 2};
  CHECK(with_cz == inside);
  CHECK(without_cz == inside);
}

} // namespace

int main() {
  return run_checks([] {
    mean_is_weight_times_keep();
    field_of_view();
    azimuth_convention();
    bookkeeping();
    chunking_does_not_change_the_result();
    limits_and_errors();
    option_limits();
    photon_limit_is_inclusive();
    poisson_switches_at_gaussian_from();
    field_of_view_without_cz();
  });
}
