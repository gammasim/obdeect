// Optical-model loading: valid documents load; every error names its path.
#include "check.hpp"

#include "obdeect/ray_tracing/bunches.hpp"
#include "obdeect/ray_tracing/model_hash.hpp"
#include "obdeect/ray_tracing/model_json.hpp"
#include "obdeect/ray_tracing/stream_trace.hpp"

#include <algorithm>
#include <array>
#include <clocale>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

using namespace obdeect::ray_tracing;

namespace {

const std::string kValid = R"({
  "schema": "obdeect.optical-model",
  "schema_version": "0.1.0",
  "sha256": "ignored by the loader",
  "provenance": {"model": "test"},
  "notes": [],
  "sampling": {"disk_radius_m": 1.2, "disk_z_m": 0.0, "start_z_m": 17.0},
  "optics": {
    "propagation_group_index": 1.0003,
    "telescope_transmission": {"on_axis": 0.9, "amplitude": 0.0, "angular_scale_rad": 0.1,
                               "power": 2.0, "outer_power": 1.0},
    "primary": {
      "facets": [{"id": 0, "centre_m": [0, 0, 0], "normal": [0, 0, 1], "tangent": [1, 0, 0],
                  "shape": "hexagon_flat_y", "diameter_m": 1.2, "radius_of_curvature_m": 32.0,
                  "reflectivity": {"wavelength_min_nm": 300, "wavelength_step_nm": 1,
                                   "incidence_deg": [0], "values": [[0.7]]},
                  "scatter": {"sigma1_rad": 0.0002, "fraction2": 0, "sigma2_rad": 0,
                              "method": "surface_slopes"}}],
      "reflectivity": {"wavelength_min_nm": 300, "wavelength_step_nm": 1, "incidence_deg": [0],
                       "values": [[0.8], [0.9]]},
      "scatter": {"sigma1_rad": 0.0001, "fraction2": 0.2, "sigma2_rad": 0.0004,
                  "method": "outgoing_angles"},
      "degradation": {"x_m": [-1, 1], "y_m": [-1, 1], "values": [[1, 1], [1, 0.9]], "outside": "clamp"}
    },
    "secondary": null,
    "secondary_blocks_incoming": false,
    "focal_surface": {"id": 1, "plane_z_m": 16.0},
    "obscurers": [
      {"id": 2, "name": "mast-0", "group": "camera_support", "legs": ["incoming", "after_primary"],
       "shape": "cylinder", "start_m": [3, 0, 0], "end_m": [0, 0, 16], "diameter_m": 0.2},
      {"id": 3, "name": "box", "group": "dish_structure", "legs": ["incoming"], "shape": "polyhedron",
       "vertices_m": [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]],
       "planes": [[0, 0, -1, 0], [0, -1, 0, 0], [-1, 0, 0, 0],
                  [0.5773502691896258, 0.5773502691896258, 0.5773502691896258, 0.5773502691896258]]},
      {"id": 4, "name": "camera", "group": "camera", "legs": ["incoming"], "shape": "plate",
       "centre_m": [0, 0, 16], "normal": [0, 0, 1], "tangent": [1, 0, 0], "aperture": "square",
       "diameter_m": 2.0}
    ]
  }
})";

// The document with its sha256 entry set to the hash of its canonical text. The entry is left out
// of that hash, so its old value does not matter. Text that is not JSON is returned unchanged.
std::string signed_text(std::string text) {
  const std::string key = "\"sha256\": \"";
  const auto at = text.find(key);
  if (at == std::string::npos)
    return text;
  const auto start = at + key.size();
  const auto end = text.find('"', start);
  try {
    const std::string hash = model_hash(text);
    text.replace(start, end - start, hash);
  } catch (const ModelError &) {
    return text; // Not hashable: returned unchanged, load_model reports the error.
  }
  return text;
}

// The error of loading `text` as it is (no hash fix-up), or "" if it loads.
std::string load_error(const std::string &text) {
  try {
    (void)load_model(text);
  } catch (const ModelError &error) {
    return error.what();
  }
  return "";
}

// Load `text` with `from` replaced by `to` (and its hash fixed); return the error message, if any.
std::string error_after(const std::string &from, const std::string &to) {
  std::string text = kValid;
  const auto at = text.find(from);
  if (at == std::string::npos)
    return "test error: '" + from + "' not found";
  text.replace(at, from.size(), to);
  return load_error(signed_text(text));
}

bool contains(const std::string &text, const std::string &part) {
  return text.find(part) != std::string::npos;
}

// Columns of one trace_bunches call without unweighting: positions and their row count.
struct Traced {
  std::vector<double> position;
  std::size_t rows{};
};

Traced trace_bunches_of(const OpticalModel &model, const BunchBlock &in, const BunchFrame &frame) {
  Traced out;
  ThreadPool pool(2);
  std::vector<double> direction, time, weight, wavelength;
  std::vector<std::uint64_t> bunch;
  std::vector<std::uint32_t> sub;
  const auto allocate = [&](std::size_t rows) {
    out.position.resize(3 * rows);
    direction.resize(3 * rows);
    time.resize(rows);
    weight.resize(rows);
    wavelength.resize(rows);
    bunch.resize(rows);
    sub.resize(rows);
    return BunchResult{.position_m = out.position.data(),
                       .direction = direction.data(),
                       .time_ns = time.data(),
                       .weight = weight.data(),
                       .wavelength_nm = wavelength.data(),
                       .bunch_index = bunch.data(),
                       .sub_photon = sub.data()};
  };
  out.rows = trace_bunches(model, in, frame, BunchOptions{}, 7, pool, allocate);
  return out;
}

// The loaded axes offset is applied by the tracer: a ground point P is traced at R P - O, the
// same as the model without offset and frame offset -O.
void axes_offset_is_applied_by_the_tracer() {
  const std::string key = "\"optics\": {";
  std::string text = kValid;
  text.insert(text.find(key) + key.size(), "\n    \"axes_offset_m\": [0.5, -0.2, 0.1],");
  auto shifted = load_model(signed_text(text));
  auto plain = load_model(signed_text(kValid));
  CHECK((shifted.axes_offset_m == std::array<double, 3>{0.5, -0.2, 0.1}));
  CHECK((plain.axes_offset_m == std::array<double, 3>{}));
  // Without the obscurers, which would shadow the photons, the photons reach the primary.
  shifted.obscurers = Obscurers(std::vector<Obscurer>{}, std::vector<Plane>{});
  plain.obscurers = Obscurers(std::vector<Obscurer>{}, std::vector<Plane>{});

  constexpr std::size_t n = 200;
  std::vector<float> x(n), y(n), zero(n, 0.0F), size(n, 1.0F), wavelength(n, 400.0F), time(n, 0.0F);
  std::vector<std::uint64_t> ids(n);
  for (std::size_t i = 0; i < n; ++i) {
    x[i] = static_cast<float>(0.2 + 0.6 * static_cast<double>(i) / n);
    y[i] = static_cast<float>(-0.4 + 0.8 * static_cast<double>((37 * i) % n) / n);
    ids[i] = i;
  }
  const BunchBlock in{.x = x.data(),
                      .y = y.data(),
                      .cx = zero.data(),
                      .cy = zero.data(),
                      .time_ns = time.data(),
                      .zem = zero.data(),
                      .size = size.data(),
                      .wavelength_nm = wavelength.data(),
                      .bunch_id = ids.data(),
                      .n = n};
  BunchFrame origin;
  origin.plane_z = 30.0;
  BunchFrame explicit_offset = origin;
  explicit_offset.offset_m[0] = -0.5;
  explicit_offset.offset_m[1] = 0.2;
  explicit_offset.offset_m[2] = -0.1;

  const Traced offset_model = trace_bunches_of(shifted, in, origin);
  const Traced reference = trace_bunches_of(plain, in, explicit_offset);
  CHECK(offset_model.rows > 0);
  CHECK(offset_model.rows == reference.rows);
  CHECK(offset_model.position.size() == reference.position.size());
  double largest = 0.0;
  for (std::size_t i = 0; i < std::min(offset_model.position.size(), reference.position.size());
       ++i)
    largest = std::max(largest, std::abs(offset_model.position[i] - reference.position[i]));
  CHECK(largest <= 1e-12);
  // The offset is not a no-op: the same model without it traces the photons elsewhere.
  const Traced unshifted = trace_bunches_of(plain, in, origin);
  CHECK(unshifted.position != offset_model.position);
}

void segment_alignment_is_loaded() {
  std::string text = kValid;
  const auto begin = text.find("\"primary\": {");
  const auto end = text.find("\"secondary\": null", begin);
  CHECK(begin != std::string::npos && end != std::string::npos);
  if (begin == std::string::npos || end == std::string::npos)
    return;
  text.replace(
      begin, end - begin,
      R"("primary": {"alignment": {"translation_m": [0.2, 0, 0], "rotation_xyz_deg": [0, 0, 0]},
                 "asphere_id": 5, "asphere": {"vertex_z_m": 0,
                 "inner_radius_m": 0, "outer_radius_m": 2, "radial_scale_m": 1,
                 "coefficients_m": [0]}, "segments": [{"id": 6, "shape": "circle",
                 "centre_xy_m": [1, 0], "diameter_m": 1, "rotation_deg": 0,
                 "alignment": {"translation_m": [0.1, 0, 0], "rotation_xyz_deg": [0, 1, 0]}}]},
    )");
  const std::string focal_plane = R"("plane_z_m": 16.0)";
  const auto focal_at = text.find(focal_plane);
  CHECK(focal_at != std::string::npos);
  if (focal_at != std::string::npos)
    text.replace(
        focal_at, focal_plane.size(),
        R"("plane_z_m": 16.0, "alignment": {"translation_m": [0, 0, 0.1], "rotation_xyz_deg": [0, 0, 0]})");
  const auto model = load_model(signed_text(text));
  CHECK(model.primary.alignment.enabled);
  CHECK_NEAR(model.primary.alignment.translation.x, 0.2, 0.0);
  CHECK(model.focal_surface.alignment.enabled);
  CHECK_NEAR(model.focal_surface.alignment.translation.z, 0.1, 0.0);
  CHECK(model.primary.segments.size() == 1);
  if (!model.primary.segments.empty()) {
    const auto &alignment = model.primary.segments[0].alignment;
    CHECK(alignment.enabled);
    CHECK_NEAR(alignment.translation.x, 0.1, 0.0);
    CHECK_NEAR(alignment.rotation[2], std::sin(obdeect::stream::pi / 180.0), 1e-15);
  }
  const std::string provenance = R"("provenance": {"model": "test"})";
  const auto provenance_at = text.find(provenance);
  CHECK(provenance_at != std::string::npos);
  if (provenance_at != std::string::npos)
    text.replace(provenance_at, provenance.size(),
                 R"("provenance": {"model": "test", "structure": false})");
  const std::string focal_alignment =
      R"("plane_z_m": 16.0, "alignment": {"translation_m": [0, 0, 0.1], "rotation_xyz_deg": [0, 0, 0]})";
  const auto focal_alignment_at = text.find(focal_alignment);
  CHECK(focal_alignment_at != std::string::npos);
  if (focal_alignment_at != std::string::npos)
    text.replace(focal_alignment_at, focal_alignment.size(),
                 R"("asphere": {"vertex_z_m": 16.0, "inner_radius_m": 0,
                   "outer_radius_m": 2.0, "radial_scale_m": 1, "coefficients_m": [0]},
                   "alignment": {"translation_m": [0, 0, 0.1], "rotation_xyz_deg": [0, 90, 0]})");
  const auto aligned_stream = stream_trace_detail::load_stream_model(signed_text(text));
  const auto &primary = stream_trace_detail::at(aligned_stream->optics(), "primary");
  CHECK(aligned_stream->aligned_mirror_support(primary, "primary", {1.0, 0.0, 0.0}) >=
        stream_trace_detail::mirror_support(primary, {1.0, 0.0, 0.0}) + 3.0);
  const auto focal_bounds = stream_trace_detail::enclosure_distances(*aligned_stream);
  CHECK(!focal_bounds.empty());
  if (!focal_bounds.empty())
    CHECK(focal_bounds.back().second >= 18.1);
}

void stream_trace_bounds_include_alignment() {
  std::string text = kValid;
  const std::string key = R"("primary": {)";
  const auto at = text.find(key);
  CHECK(at != std::string::npos);
  if (at == std::string::npos)
    return;
  text.replace(
      at, key.size(),
      R"("primary": {"alignment": {"translation_m": [1, 0, 10], "rotation_xyz_deg": [0, 0, 0]},)");
  const std::string provenance = R"("provenance": {"model": "test"})";
  const auto provenance_at = text.find(provenance);
  CHECK(provenance_at != std::string::npos);
  if (provenance_at != std::string::npos)
    text.replace(provenance_at, provenance.size(),
                 R"("provenance": {"model": "test", "structure": false})");
  std::string plain = kValid;
  const auto plain_provenance_at = plain.find(provenance);
  CHECK(plain_provenance_at != std::string::npos);
  if (plain_provenance_at != std::string::npos)
    plain.replace(plain_provenance_at, provenance.size(),
                  R"("provenance": {"model": "test", "structure": false})");
  const auto aligned = stream_trace_detail::load_stream_model(signed_text(text));
  const auto nominal = stream_trace_detail::load_stream_model(signed_text(plain));
  const auto aligned_bounds = stream_trace_detail::enclosure_distances(*aligned);
  const auto nominal_bounds = stream_trace_detail::enclosure_distances(*nominal);
  CHECK(aligned_bounds.size() == nominal_bounds.size());
  if (!aligned_bounds.empty() && !nominal_bounds.empty())
    CHECK(aligned_bounds.front().second >= nominal_bounds.front().second + 5.0);
  CHECK(stream_trace_detail::minimum_input_plane_height_m(*aligned, 0.0, 0.0) >=
        stream_trace_detail::minimum_input_plane_height_m(*nominal, 0.0, 0.0));
  std::string figure_text = plain;
  const auto primary_position = figure_text.find(R"("primary": {)");
  const auto segment_position = figure_text.find(R"("facets": [)", primary_position);
  const auto segment_end = figure_text.find(R"("secondary": null)", segment_position);
  figure_text.replace(
      primary_position, segment_end - primary_position,
      R"("primary": {"asphere_id": 0, "asphere": {"vertex_z_m": 0, "inner_radius_m": 0, "outer_radius_m": 1, "radial_scale_m": 1, "coefficients_m": [0]}, "segments": [{"id": 5, "shape": "circle", "centre_xy_m": [0, 0], "diameter_m": 1, "rotation_deg": 0, "zernike_noll_4_11_m": [1e-6, 0, 0, 0, 0, 0, 0, 0], "residual_map": {"x_m": [-1, 1], "y_m": [-1, 1], "values_m": [[1e-6, 1e-6], [1e-6, 1e-6]]}}]}, )");
  const auto figure_model = stream_trace_detail::load_stream_model(signed_text(figure_text));
  const auto &figure_primary = stream_trace_detail::at(figure_model->optics(), "primary");
  const double baseline_support = stream_trace_detail::asphere_support(
      stream_trace_detail::at(figure_primary, "asphere"), {0.0, 0.0, 1.0});
  const double figure_support =
      stream_trace_detail::mirror_support(figure_primary, {0.0, 0.0, 1.0});
  CHECK(figure_support >= baseline_support + 8.6e-6 + 4.0e-6);
  std::string lowered = text;
  const std::string raised_alignment = R"("translation_m": [1, 0, 10])";
  const auto raised_at = lowered.find(raised_alignment);
  CHECK(raised_at != std::string::npos);
  if (raised_at != std::string::npos)
    lowered.replace(raised_at, raised_alignment.size(), R"("translation_m": [1, 0, -10])");
  const auto lowered_model = stream_trace_detail::load_stream_model(signed_text(lowered));
  CHECK(stream_trace_detail::lower_input_plane_m(*lowered_model, {0.0, 0.0, 1.0}, {0.0, 0.0, 0.0}) <
        stream_trace_detail::lower_input_plane_m(*nominal, {0.0, 0.0, 1.0}, {0.0, 0.0, 0.0}));
}

// Numbers parse the same under a locale with a decimal comma. Without one installed the
// test cannot exercise the path: it is skipped, unless OBDEECT_RAY_TRACING_REQUIRE_COMMA_LOCALE is
// set (CI does), in which case a missing locale fails.
void decimal_comma_locale() {
  const std::string previous = std::setlocale(LC_NUMERIC, nullptr);
  bool comma = false;
  for (const char *name : {"de_DE.UTF-8", "de_DE.utf8", "de_DE", "fr_FR.UTF-8", "fr_FR.utf8"})
    if (std::setlocale(LC_NUMERIC, name)) {
      comma = true;
      break;
    }
  if (!comma) {
    CHECK(std::getenv("OBDEECT_RAY_TRACING_REQUIRE_COMMA_LOCALE") == nullptr);
    std::puts("decimal_comma_locale: no decimal-comma locale installed, skipped");
    return;
  }
  const auto value = json::Parser::parse(R"([1.5, -2.25e-3, 12345.678901234567, 0.1])");
  std::setlocale(LC_NUMERIC, previous.c_str());
  const auto &numbers = std::get<json::Value::Array>(value.data);
  CHECK(numbers.size() == 4);
  CHECK(std::get<double>(numbers[0].data) == 1.5);
  CHECK(std::get<double>(numbers[1].data) == -2.25e-3);
  CHECK(std::get<double>(numbers[2].data) == 12345.678901234567);
  CHECK(std::get<double>(numbers[3].data) == 0.1);
}

// A repeated key keeps its last value, as in Python's json.loads (the model hash relies on it).
void duplicate_keys_keep_the_last_value() {
  const auto value = json::Parser::parse(R"({"a": 1, "b": 2, "a": 3})");
  const auto *a = value.find("a");
  CHECK(a != nullptr && std::get<double>(a->data) == 3.0);
  CHECK(std::get<json::Value::Object>(value.data).names.size() == 2);
}

} // namespace

void all_tests() {
  decimal_comma_locale();
  duplicate_keys_keep_the_last_value();
  const auto model = load_model(signed_text(kValid));
  CHECK(model.primary.facets.size() == 1);
  CHECK_NEAR(model.primary.facets[0].half_width, 0.6, 0.0);
  std::string figure_text = kValid;
  const std::string radius_field = R"("radius_of_curvature_m": 32.0)";
  figure_text.replace(
      figure_text.find(radius_field), radius_field.size(),
      R"("radius_of_curvature_m": 32.0, "zernike_noll_4_11_m": [1e-6, 0, 0, 0, 0, 0, 0, 0], "residual_map": {"x_m": [-1, 1], "y_m": [-1, 1], "values_m": [[0, 1e-6], [2e-6, 3e-6]]})");
  const auto figure_model = load_model(signed_text(figure_text));
  CHECK_NEAR(figure_model.primary.facets[0].figure_error_m[0], 1e-6, 0.0);
  CHECK(figure_model.primary.facets[0].residual_map.has_value());
  std::string bad_map_text = figure_text;
  const std::string uniform_map =
      R"("x_m": [-1, 1], "y_m": [-1, 1], "values_m": [[0, 1e-6], [2e-6, 3e-6]])";
  bad_map_text.replace(
      bad_map_text.find(uniform_map), uniform_map.size(),
      R"("x_m": [-1, 0, 2], "y_m": [-1, 1], "values_m": [[0, 0.5e-6, 1e-6], [2e-6, 2.5e-6, 3e-6]])");
  CHECK(contains(load_error(signed_text(bad_map_text)),
                 "expected equally spaced residual-map coordinates"));
  CHECK(contains(error_after(R"("radius_of_curvature_m": 32.0)",
                             R"("radius_of_curvature_m": 32.0, "zernike_noll_4_11_m": [1e-6])"),
                 "expected eight Noll Z4-Z11 coefficients"));
  std::string segment_figure_text = kValid;
  const auto primary_position = segment_figure_text.find(R"("primary": {)");
  const auto segment_position = segment_figure_text.find(R"("facets": [)", primary_position);
  const auto segment_end = segment_figure_text.find(R"("secondary": null)", segment_position);
  segment_figure_text.replace(
      primary_position, segment_end - primary_position,
      R"("primary": {"asphere_id": 0, "asphere": {"vertex_z_m": 0, "inner_radius_m": 0, "outer_radius_m": 1, "radial_scale_m": 1, "coefficients_m": [0]}, "segments": [{"id": 5, "shape": "circle", "centre_xy_m": [0, 0], "diameter_m": 1, "rotation_deg": 0, "zernike_noll_4_11_m": [1e-6, 0, 0, 0, 0, 0, 0, 0]}]}, )");
  const auto segment_figure_model = load_model(signed_text(segment_figure_text));
  CHECK(segment_figure_model.primary.segments.size() == 1);
  CHECK_NEAR(segment_figure_model.primary.segments[0].figure_error_m[0], 1e-6, 0.0);
  CHECK(model.primary.reflectivity && model.primary.reflectivity->wavelength_count == 2);
  CHECK(model.primary.facets[0].optics.reflectivity &&
        model.primary.facets[0].optics.reflectivity->values[0] == 0.7);
  CHECK(model.primary.facets[0].optics.scatter &&
        model.primary.facets[0].optics.scatter->surface_slopes);
  {
    std::string text = kValid;
    const auto begin = text.find(R"("facets": [)");
    const auto end = text.find(R"(
      "reflectivity": {"wavelength_min_nm")",
                               begin);
    CHECK(begin != std::string::npos && end != std::string::npos);
    if (begin != std::string::npos && end != std::string::npos) {
      text.replace(begin, end - begin,
                   R"("asphere_id": 0, "asphere": {"vertex_z_m": 0, "inner_radius_m": 0,
      "outer_radius_m": 1, "radial_scale_m": 1, "coefficients_m": [0]},
      "segments": [{"id": 5, "shape": "circle", "centre_xy_m": [0, 0], "diameter_m": 1,
                    "rotation_deg": 0, "reflectivity": {"wavelength_min_nm": 300,
                    "wavelength_step_nm": 1, "incidence_deg": [0], "values": [[0.6]]},
                    "zernike_noll_4_11_m": [1e-6, 0, 0, 0, 0, 0, 0, 0],
                    "residual_map": {"x_m": [-1, 1], "y_m": [-1, 1],
                                     "values_m": [[0, 1e-6], [2e-6, 3e-6]]},
                    "alignment": {"translation_m": [0, 0, 0.1], "rotation_xyz_deg": [0, 0, 0]},
                    "scatter": {"sigma1_rad": 0.0003, "fraction2": 0,
                    "sigma2_rad": 0, "method": "outgoing_angles"}}],
      )");
      const auto segmented = load_model(signed_text(text));
      CHECK(segmented.primary.segments.size() == 1);
      CHECK(segmented.primary.segments[0].optics.reflectivity &&
            segmented.primary.segments[0].optics.reflectivity->values[0] == 0.6);
      CHECK(segmented.primary.segments[0].optics.scatter &&
            segmented.primary.segments[0].optics.scatter->sigma1_rad == 0.0003);
      CHECK_NEAR(segmented.primary.segments[0].figure_error_m[0], 1e-6, 0.0);
      CHECK(segmented.primary.segments[0].residual_map.has_value());
      CHECK(segmented.primary.segments[0].alignment.enabled);
    }
  }
  CHECK(model.obscurers.items().size() == 3 && model.obscurers.planes().size() == 4);
  CHECK(model.obscurers.items()[0].legs == (Leg::incoming | Leg::after_primary));
  CHECK(!model.secondary && model.telescope_transmission);
  CHECK(!model.camera_transmission);
  std::string with_camera = kValid;
  const std::string secondary = "\"secondary\": null,";
  with_camera.replace(with_camera.find(secondary), secondary.size(),
                      "\"camera_transmission\": 0.8, " + secondary);
  CHECK_NEAR(*load_model(signed_text(with_camera)).camera_transmission, 0.8, 0.0);
  CHECK(contains(
      error_after(R"("secondary": null,)", R"("camera_transmission": 0, "secondary": null,)"),
      "camera_transmission: expected a value in (0, 1]"));
  CHECK(contains(
      error_after(R"("secondary": null,)", R"("camera_transmission": 1.2, "secondary": null,)"),
      "camera_transmission: expected a value in [0, 1]"));

  CHECK(contains(
      error_after(R"("normal": [0, 0, 1], "tangent")", R"("normal": [0, 0, 2], "tangent")"),
      "model.optics.primary.facets[0].normal: expected a unit vector"));
  CHECK(contains(error_after(R"("schema": "obdeect.optical-model")",
                             R"("schema": "obdeect.optical-model.v2")"),
                 "model.schema: expected 'obdeect.optical-model'"));
  CHECK(contains(error_after(R"("schema_version": "0.1.0")", R"("schema_version": "1.0.0")"),
                 "model.schema_version: unsupported version '1.0.0'"));
  CHECK(contains(error_after(R"("schema_version": "0.1.0")", R"("schema_version": 0.1)"),
                 "model.schema_version"));
  CHECK(contains(error_after(R"("schema_version": "0.1.0",)", ""), "schema_version"));
  // A later minor or patch version of the same major is read.
  CHECK(error_after(R"("schema_version": "0.1.0")", R"("schema_version": "0.2.3")").empty());
  CHECK(contains(error_after(R"("notes": [],)", R"("notes": [], "extra": 1,)"),
                 "unknown key 'extra'"));
  CHECK(contains(error_after(R"("id": 3, "name": "box")", R"("id": 2, "name": "box")"),
                 "used twice"));
  CHECK(contains(error_after(R"("values": [[0.8], [0.9]])", R"("values": [[0.8], [1.9]])"),
                 "reflectivity.values[1][0]: expected a value in [0, 1]"));
  CHECK(contains(error_after(R"("values": [[0.7]]})", R"("values": [[1.7]]})"),
                 "primary.facets[0].reflectivity.values[0][0]: expected a value in [0, 1]"));
  CHECK(contains(error_after(R"("legs": ["incoming"], "shape": "plate")",
                             R"("legs": ["sideways"], "shape": "plate")"),
                 "obscurers[2].legs[0]: unknown leg"));
  CHECK(contains(error_after("0.5773502691896258]]", "0.1]]"), "vertex lies outside a face plane"));
  CHECK(contains(error_after(R"("plane_z_m": 16.0)", R"("asphere_x": 1)"),
                 "focal_surface: unknown key"));
  CHECK(contains(error_after("\"optics\": {", "\"optics\": {,"), "JSON syntax error"));
  CHECK(contains(error_after("\"optics\": {", "\"optics\": {\"axes_offset_m\": [1, 2],"),
                 "expected three components"));
  // Optional dish vertex of a facet mirror: loaded and kept.
  CHECK(!model.primary.vertex_z_m);
  {
    std::string text = kValid;
    const std::string key = R"(
      "reflectivity": {"wavelength_min_nm")";
    text.replace(text.find(key), key.size(), R"("vertex_z_m": -0.25, )" + key);
    const auto with_vertex = load_model(signed_text(text));
    CHECK(with_vertex.primary.vertex_z_m && *with_vertex.primary.vertex_z_m == -0.25);
  }
  CHECK(contains(error_after(R"(
      "reflectivity": {"wavelength_min_nm")",
                             R"(
      "vertex_z_m": "low", "reflectivity": {"wavelength_min_nm")"),
                 "vertex_z_m"));
  // The sha256 entry must be the hash of the canonical text (the placeholder is not).
  CHECK(contains(load_error(kValid), "model.sha256: does not match the document"));
  CHECK(contains(error_after(R"("disk_radius_m": 1.2)", R"("disk_radius_m": -1.2)"),
                 "model.sampling.disk_radius_m: expected a positive number"));
  CHECK(contains(error_after(R"("start_z_m": 17.0)", R"("start_z_m": 17.0, "x": 1)"),
                 "model.sampling: unknown key 'x'"));
  CHECK(contains(error_after(R"("provenance": {"model": "test"})", R"("provenance": 3)"),
                 "model.provenance: expected an object"));
  CHECK(contains(error_after(R"("notes": [],)", R"("notes": [1],)"),
                 "model.notes[0]: expected a string"));
  // Escapes: \u with a surrogate pair is accepted; a lone surrogate, a form feed as white space
  // and nesting beyond the depth limit are rejected (as by the canonical hash).
  CHECK(error_after(R"("model": "test")", R"("model": "\u00e9\ud83d\ude00")").empty());
  CHECK(contains(error_after(R"("model": "test")", R"("model": "\ud800")"), "unpaired surrogate"));
  CHECK(contains(error_after(R"("notes": [],)", "\"notes\":\f[],"), "JSON syntax error"));
  std::string nested;
  for (int i = 0; i < 70; ++i)
    nested += "[";
  nested += std::string(70, ']');
  CHECK(contains(error_after(R"("provenance": {"model": "test"})",
                             R"("provenance": {"model": "test", "deep": )" + nested + "}"),
                 "nesting too deep"));
  axes_offset_is_applied_by_the_tracer();
  segment_alignment_is_loaded();
  stream_trace_bounds_include_alignment();
}

int main() { return run_checks(all_tests); }
