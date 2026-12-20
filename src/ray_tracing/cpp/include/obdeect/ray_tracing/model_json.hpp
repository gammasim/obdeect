#pragma once

#include "obdeect/ray_tracing/json.hpp"
#include "obdeect/ray_tracing/model.hpp"
#include "obdeect/ray_tracing/model_hash.hpp"
#include "obdeect/stream/constants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_set>
#include <vector>

namespace obdeect::ray_tracing {

// Optical-model document: schema name and the version this reader writes. Readers accept the
// same major version only.
inline constexpr std::string_view kModelSchema = "obdeect.optical-model";
inline constexpr std::string_view kModelSchemaVersion = "0.1.0";

namespace detail {

// The path of a JSON value (model, .optics, .primary.facets[3]): a chain of parts, each one
// shared with the nodes below it. It is turned into text only when an error is reported, so
// validating a large array allocates no strings.
struct PathPart {
  std::shared_ptr<const PathPart> parent;
  std::string_view key; // A member name (it lives in the document) ...
  std::size_t index{};  // ... or an array index when `indexed`.
  bool indexed{};
};

inline std::string path_text(const PathPart &part) {
  if (!part.parent)
    return "model";
  const std::string text =
      part.indexed ? "[" + std::to_string(part.index) + "]" : "." + std::string(part.key);
  return path_text(*part.parent) + text;
}

// A JSON value together with its path, for precise error messages.
class Node {
public:
  Node(const json::Value &value, std::shared_ptr<const PathPart> path)
      : value_(&value), path_(std::move(path)) {}

  [[noreturn]] void fail(const std::string &what) const {
    throw ModelError(path_text(*path_) + ": " + what);
  }

  [[nodiscard]] bool is_null() const { return value_->kind() == json::Value::Kind::null; }
  [[nodiscard]] bool is_object() const { return value_->kind() == json::Value::Kind::object; }

  [[nodiscard]] const json::Value::Object &
  object(std::initializer_list<std::string_view> keys) const {
    if (value_->kind() != json::Value::Kind::object)
      fail("expected an object");
    const auto &members = std::get<json::Value::Object>(value_->data);
    for (const std::string &name : members.names)
      if (std::find(keys.begin(), keys.end(), name) == keys.end())
        fail("unknown key '" + name + "'");
    return members;
  }
  [[nodiscard]] Node operator[](std::string_view key) const {
    const json::Value *member = value_->find(key);
    if (member == nullptr)
      fail("missing key '" + std::string(key) + "'");
    return {*member, child(key, 0, false)};
  }
  [[nodiscard]] bool has(std::string_view key) const {
    const json::Value *member = value_->find(key);
    return member != nullptr && member->kind() != json::Value::Kind::null;
  }

  [[nodiscard]] std::vector<Node> array() const {
    if (value_->kind() != json::Value::Kind::array)
      fail("expected an array");
    std::vector<Node> items;
    const auto &values = std::get<json::Value::Array>(value_->data);
    items.reserve(values.size());
    for (std::size_t i = 0; i < values.size(); ++i)
      items.emplace_back(values[i], child({}, i, true));
    return items;
  }
  [[nodiscard]] double number() const {
    if (value_->kind() != json::Value::Kind::number)
      fail("expected a number");
    return std::get<double>(value_->data);
  }
  [[nodiscard]] double positive() const {
    const double value = number();
    if (!(value > 0.0))
      fail("expected a positive number");
    return value;
  }
  [[nodiscard]] double non_negative() const {
    const double value = number();
    if (!(value >= 0.0))
      fail("expected a non-negative number");
    return value;
  }
  [[nodiscard]] double fraction() const {
    const double value = number();
    if (!(value >= 0.0 && value <= 1.0))
      fail("expected a value in [0, 1]");
    return value;
  }
  [[nodiscard]] std::uint32_t id() const {
    const double value = number();
    if (!(value >= 0.0 && value < 4294967295.0) || std::floor(value) != value)
      fail("expected an unsigned 32-bit identifier");
    return static_cast<std::uint32_t>(value);
  }
  [[nodiscard]] bool boolean() const {
    if (value_->kind() != json::Value::Kind::boolean)
      fail("expected true or false");
    return std::get<bool>(value_->data);
  }
  [[nodiscard]] const std::string &string() const {
    if (value_->kind() != json::Value::Kind::string)
      fail("expected a string");
    return std::get<std::string>(value_->data);
  }
  [[nodiscard]] std::vector<double> numbers(std::size_t minimum = 1) const {
    std::vector<double> values;
    for (const auto &item : array())
      values.push_back(item.number());
    if (values.size() < minimum)
      fail("expected at least " + std::to_string(minimum) + " numbers");
    return values;
  }
  [[nodiscard]] std::vector<double> increasing() const {
    auto values = numbers();
    for (std::size_t i = 1; i < values.size(); ++i)
      if (!(values[i] > values[i - 1]))
        fail("expected strictly increasing values");
    return values;
  }
  [[nodiscard]] Vec3 vec3() const {
    const auto values = numbers(3);
    if (values.size() != 3)
      fail("expected three numbers");
    return {values[0], values[1], values[2]};
  }
  [[nodiscard]] Vec3 unit() const {
    const Vec3 value = vec3();
    if (std::abs(norm(value) - 1.0) > 1e-9)
      fail("expected a unit vector");
    return normalized(value);
  }
  // A 2-D table given as rows; checks the shape and the value range.
  [[nodiscard]] std::vector<double> matrix(std::size_t rows, std::size_t columns,
                                           bool fractions) const {
    const auto items = array();
    if (items.size() != rows)
      fail("expected " + std::to_string(rows) + " rows");
    std::vector<double> values;
    values.reserve(rows * columns);
    for (const auto &row : items) {
      const auto entries = row.array();
      if (entries.size() != columns)
        row.fail("expected " + std::to_string(columns) + " values");
      for (const auto &entry : entries)
        values.push_back(fractions ? entry.fraction() : entry.non_negative());
    }
    return values;
  }

private:
  [[nodiscard]] std::shared_ptr<const PathPart> child(std::string_view key, std::size_t index,
                                                      bool indexed) const {
    return std::make_shared<const PathPart>(PathPart{path_, key, index, indexed});
  }

  const json::Value *value_;
  std::shared_ptr<const PathPart> path_;
};

inline Aperture aperture(const Node &node) {
  const auto &name = node.string();
  if (name == "circle")
    return Aperture::circle;
  if (name == "square")
    return Aperture::square;
  if (name == "hexagon_flat_x")
    return Aperture::hexagon_flat_x;
  if (name == "hexagon_flat_y")
    return Aperture::hexagon_flat_y;
  node.fail("unknown aperture shape '" + name + "'");
}

// Unit tangent orthogonal to `normal`.
inline Vec3 tangent(const Node &node, const Vec3 &normal) {
  const Vec3 t = node.unit();
  if (std::abs(dot(t, normal)) > 1e-9)
    node.fail("tangent is not perpendicular to the normal");
  return normalized(t - normal * dot(t, normal));
}

inline Response response(const Node &node, bool fractions = true) {
  (void)node.object({"wavelength_min_nm", "wavelength_step_nm", "incidence_deg", "values"});
  Response r;
  r.wavelength_min_nm = node["wavelength_min_nm"].positive();
  r.wavelength_step_nm = node["wavelength_step_nm"].positive();
  r.incidence_deg = node["incidence_deg"].increasing();
  const auto rows = node["values"].array();
  r.wavelength_count = rows.size();
  if (r.wavelength_count < 1)
    node["values"].fail("expected at least one row");
  r.values = node["values"].matrix(r.wavelength_count, r.incidence_deg.size(), fractions);
  return r;
}

inline Map2D map2d(const Node &node) {
  (void)node.object({"x_m", "y_m", "values", "outside"});
  Map2D m;
  m.x_m = node["x_m"].increasing();
  m.y_m = node["y_m"].increasing();
  m.values = node["values"].matrix(m.x_m.size(), m.y_m.size(), true);
  const auto outside = node["outside"].string();
  if (outside != "clamp" && outside != "zero")
    node["outside"].fail("expected 'clamp' or 'zero'");
  m.zero_outside = outside == "zero";
  return m;
}

inline BicubicHeightMap bicubic_height_map(const Node &node) {
  (void)node.object({"x_m", "y_m", "values_m"});
  BicubicHeightMap map;
  map.x_m = node["x_m"].increasing();
  map.y_m = node["y_m"].increasing();
  if (map.x_m.size() < 2 || map.y_m.size() < 2)
    node.fail("residual map axes need at least two points each");
  const auto equally_spaced = [](const std::vector<double> &axis) {
    const double step = axis[1] - axis[0];
    const double tolerance =
        1e-10 * std::abs(step) +
        32.0 * std::numeric_limits<double>::epsilon() *
            std::max({std::abs(axis.front()), std::abs(axis.back()), std::abs(step), 1e-30});
    for (std::size_t i = 2; i < axis.size(); ++i)
      if (std::abs((axis[i] - axis[i - 1]) - step) > tolerance)
        return false;
    return true;
  };
  if (!equally_spaced(map.x_m))
    node["x_m"].fail("expected equally spaced residual-map coordinates");
  if (!equally_spaced(map.y_m))
    node["y_m"].fail("expected equally spaced residual-map coordinates");
  const auto rows = node["values_m"].array();
  if (rows.size() != map.y_m.size())
    node["values_m"].fail("expected one residual row per y coordinate");
  for (const Node &row : rows) {
    const auto values = row.numbers();
    if (values.size() != map.x_m.size())
      row.fail("expected one residual value per x coordinate");
    map.values_m.insert(map.values_m.end(), values.begin(), values.end());
  }
  return map;
}

inline Scatter scatter(const Node &node) {
  (void)node.object({"sigma1_rad", "fraction2", "sigma2_rad", "method"});
  Scatter s{node["sigma1_rad"].non_negative(), node["fraction2"].fraction(),
            node["sigma2_rad"].non_negative()};
  const auto method = node["method"].string();
  if (method != "outgoing_angles" && method != "surface_slopes")
    node["method"].fail("expected 'outgoing_angles' or 'surface_slopes'");
  s.surface_slopes = method == "surface_slopes";
  return s;
}

inline ElementOptics element_optics(const Node &node) {
  ElementOptics optics;
  if (node.has("reflectivity"))
    optics.reflectivity = response(node["reflectivity"]);
  if (node.has("scatter"))
    optics.scatter = scatter(node["scatter"]);
  return optics;
}

inline Asphere asphere(const Node &node, std::uint32_t id) {
  (void)node.object(
      {"vertex_z_m", "inner_radius_m", "outer_radius_m", "radial_scale_m", "coefficients_m"});
  Asphere a;
  a.id = id;
  a.vertex_z = node["vertex_z_m"].number();
  a.inner_radius = node["inner_radius_m"].non_negative();
  a.outer_radius = node["outer_radius_m"].positive();
  a.scale = node["radial_scale_m"].positive();
  a.coefficients = node["coefficients_m"].numbers();
  if (a.inner_radius >= a.outer_radius)
    node.fail("inner radius must be smaller than the outer radius");
  a.prepare();
  return a;
}

inline Alignment alignment(const Node &node) {
  constexpr double degree = obdeect::stream::pi / 180.0;
  (void)node.object({"translation_m", "rotation_xyz_deg"});
  Alignment alignment;
  alignment.translation = node["translation_m"].vec3();
  const Vec3 degrees = node["rotation_xyz_deg"].vec3();
  const double rx = degrees.x * degree, ry = degrees.y * degree, rz = degrees.z * degree;
  const double cx = std::cos(rx), sx = std::sin(rx), cy = std::cos(ry), sy = std::sin(ry),
               cz = std::cos(rz), sz = std::sin(rz);
  alignment.rotation = {cz * cy,
                        cz * sy * sx - sz * cx,
                        cz * sy * cx + sz * sx,
                        sz * cy,
                        sz * sy * sx + cz * cx,
                        sz * sy * cx - cz * sx,
                        -sy,
                        cy * sx,
                        cy * cx};
  alignment.enabled = alignment.translation.x != 0.0 || alignment.translation.y != 0.0 ||
                      alignment.translation.z != 0.0 || degrees.x != 0.0 || degrees.y != 0.0 ||
                      degrees.z != 0.0;
  return alignment;
}

inline Segment segment(const Node &node) {
  constexpr double degree = obdeect::stream::pi / 180.0;
  Segment s;
  if (node.has("alignment"))
    s.alignment = alignment(node["alignment"]);
  const auto shape = node["shape"].string();
  if (shape == "annular_sector") {
    (void)node.object({"id", "shape", "inner_radius_m", "outer_radius_m", "start_deg", "span_deg",
                       "gap_m", "gap_at_start", "diameter_m", "zernike_noll_4_11_m", "residual_map",
                       "reflectivity", "scatter", "alignment"});
    s.shape = Segment::Shape::annular_sector;
    s.inner_radius = node["inner_radius_m"].non_negative();
    s.outer_radius = node["outer_radius_m"].positive();
    s.start = node["start_deg"].number() * degree;
    s.span = node["span_deg"].positive() * degree;
    s.gap = node["gap_m"].non_negative();
    s.gap_at_start = node["gap_at_start"].boolean();
    if (node.has("diameter_m"))
      s.half_width = 0.5 * node["diameter_m"].positive();
  } else if (shape == "polygon") {
    (void)node.object({"id", "shape", "vertices_xy_m", "diameter_m", "zernike_noll_4_11_m",
                       "residual_map", "reflectivity", "scatter", "alignment"});
    s.shape = Segment::Shape::polygon;
    for (const auto &vertex : node["vertices_xy_m"].array()) {
      const auto xy = vertex.numbers(2);
      if (xy.size() != 2)
        vertex.fail("expected two numbers");
      s.vertices.push_back({xy[0], xy[1]});
    }
    if (s.vertices.size() < 3)
      node.fail("a polygon needs at least three vertices");
    if (node.has("diameter_m"))
      s.half_width = 0.5 * node["diameter_m"].positive();
  } else {
    (void)node.object({"id", "shape", "centre_xy_m", "diameter_m", "rotation_deg", "reflectivity",
                       "scatter", "alignment", "zernike_noll_4_11_m", "residual_map"});
    if (shape == "hexagon")
      s.shape = Segment::Shape::hexagon;
    else if (shape == "square")
      s.shape = Segment::Shape::square;
    else if (shape == "circle")
      s.shape = Segment::Shape::circle;
    else
      node["shape"].fail("unknown segment shape '" + shape + "'");
    const auto xy = node["centre_xy_m"].numbers(2);
    s.centre_x = xy[0];
    s.centre_y = xy[1];
    s.half_width = 0.5 * node["diameter_m"].positive();
    s.rotation = node["rotation_deg"].number() * degree;
  }
  if (node.has("zernike_noll_4_11_m")) {
    if (!(s.half_width > 0.0))
      node["zernike_noll_4_11_m"].fail("requires a positive diameter_m for Zernike normalization");
    const auto coefficients = node["zernike_noll_4_11_m"].numbers();
    if (coefficients.size() != s.figure_error_m.size())
      node["zernike_noll_4_11_m"].fail("expected eight Noll Z4-Z11 coefficients in metres");
    std::copy(coefficients.begin(), coefficients.end(), s.figure_error_m.begin());
  }
  if (node.has("residual_map"))
    s.residual_map = bicubic_height_map(node["residual_map"]);
  s.id = node["id"].id();
  s.optics = element_optics(node);
  return s;
}

inline Mirror mirror(const Node &node, std::vector<std::uint32_t> &ids) {
  (void)node.object({"facets", "asphere", "asphere_id", "segments", "reflectivity", "scatter",
                     "degradation", "vertex_z_m", "alignment"});
  Mirror m;
  if (node.has("alignment"))
    m.alignment = alignment(node["alignment"]);
  if (node.has("facets") == node.has("asphere"))
    node.fail("expected exactly one of 'facets' and 'asphere'");
  if (node.has("vertex_z_m")) {
    if (!node.has("facets"))
      node["vertex_z_m"].fail("vertex_z_m is for facet mirrors; an asphere has its own vertex_z_m");
    m.vertex_z_m = node["vertex_z_m"].number();
  }
  if (node.has("facets")) {
    for (const auto &f : node["facets"].array()) {
      (void)f.object({"id", "centre_m", "normal", "tangent", "map_tangent", "shape", "diameter_m",
                      "radius_of_curvature_m", "reflectivity", "scatter", "zernike_noll_4_11_m",
                      "residual_map"});
      Facet facet;
      facet.id = f["id"].id();
      facet.centre = f["centre_m"].vec3();
      facet.normal = f["normal"].unit();
      facet.u = tangent(f["tangent"], facet.normal);
      facet.v = cross(facet.normal, facet.u);
      facet.map_u = f.has("map_tangent") ? tangent(f["map_tangent"], facet.normal) : facet.u;
      facet.map_v = cross(facet.normal, facet.map_u);
      facet.shape = aperture(f["shape"]);
      facet.half_width = 0.5 * f["diameter_m"].positive();
      facet.radius = f["radius_of_curvature_m"].non_negative();
      facet.optics = element_optics(f);
      if (f.has("zernike_noll_4_11_m")) {
        const auto coefficients = f["zernike_noll_4_11_m"].numbers();
        if (coefficients.size() != facet.figure_error_m.size())
          f["zernike_noll_4_11_m"].fail("expected eight Noll Z4-Z11 coefficients in metres");
        std::copy(coefficients.begin(), coefficients.end(), facet.figure_error_m.begin());
      }
      if (f.has("residual_map"))
        facet.residual_map = bicubic_height_map(f["residual_map"]);
      facet.prepare();
      ids.push_back(facet.id);
      m.facets.push_back(facet);
    }
    if (m.facets.empty())
      node["facets"].fail("expected at least one facet");
    m.grid = FacetGrid(m.facets);
  } else {
    m.asphere = asphere(node["asphere"], node["asphere_id"].id());
    ids.push_back(m.asphere->id);
    if (node.has("segments"))
      for (const auto &s : node["segments"].array()) {
        m.segments.push_back(segment(s));
        m.segment_frames.push_back(m.segments.back().tangent_frame(*m.asphere));
        ids.push_back(m.segments.back().id);
      }
    m.segment_grid = SegmentGrid(m.segments, m.segment_frames, *m.asphere);
  }
  if (node.has("reflectivity"))
    m.reflectivity = response(node["reflectivity"]);
  if (node.has("scatter"))
    m.scatter = scatter(node["scatter"]);
  if (node.has("degradation"))
    m.degradation = map2d(node["degradation"]);
  return m;
}

inline bool has_non_nominal_alignment(const Mirror &mirror) {
  return mirror.alignment.enabled ||
         std::any_of(mirror.segments.begin(), mirror.segments.end(),
                     [](const Segment &segment) { return segment.alignment.enabled; });
}

inline std::uint8_t legs(const Node &node) {
  std::uint8_t mask = 0;
  for (const auto &item : node.array()) {
    const auto &name = item.string();
    if (name == "incoming")
      mask |= Leg::incoming;
    else if (name == "after_primary")
      mask |= Leg::after_primary;
    else if (name == "after_secondary")
      mask |= Leg::after_secondary;
    else
      item.fail("unknown leg '" + name + "'");
  }
  if (mask == 0)
    node.fail("expected at least one leg");
  return mask;
}

inline Obscurer obscurer(const Node &node, std::vector<Plane> &planes) {
  Obscurer o;
  const auto shape = node["shape"].string();
  if (shape == "cylinder") {
    (void)node.object({"id", "name", "group", "legs", "shape", "start_m", "end_m", "diameter_m"});
    o.kind = Obscurer::Kind::cylinder;
    o.a = node["start_m"].vec3();
    o.b = node["end_m"].vec3();
    o.radius_a = 0.5 * node["diameter_m"].positive();
    if (norm(o.b - o.a) == 0.0)
      node.fail("cylinder has zero length");
    o.bound_a = o.a;
    o.bound_b = o.b;
    o.bound_radius = o.radius_a;
    // The box of a closed cylinder: the end points widened by r sqrt(1 - n_i^2).
    const Vec3 n = normalized(o.b - o.a);
    const Vec3 e{o.radius_a * std::sqrt(std::max(0.0, 1.0 - n.x * n.x)),
                 o.radius_a * std::sqrt(std::max(0.0, 1.0 - n.y * n.y)),
                 o.radius_a * std::sqrt(std::max(0.0, 1.0 - n.z * n.z))};
    o.box_low = {std::min(o.a.x, o.b.x) - e.x, std::min(o.a.y, o.b.y) - e.y,
                 std::min(o.a.z, o.b.z) - e.z};
    o.box_high = {std::max(o.a.x, o.b.x) + e.x, std::max(o.a.y, o.b.y) + e.y,
                  std::max(o.a.z, o.b.z) + e.z};
    o.has_box = true;
  } else if (shape == "polyhedron") {
    (void)node.object({"id", "name", "group", "legs", "shape", "vertices_m", "planes"});
    o.kind = Obscurer::Kind::polyhedron;
    std::vector<Vec3> vertices;
    for (const auto &vertex : node["vertices_m"].array())
      vertices.push_back(vertex.vec3());
    if (vertices.size() < 4)
      node["vertices_m"].fail("expected at least four vertices");
    o.plane_begin = static_cast<std::uint32_t>(planes.size());
    for (const auto &plane : node["planes"].array()) {
      const auto values = plane.numbers(4);
      if (values.size() != 4)
        plane.fail("expected [nx, ny, nz, offset]");
      const Vec3 n{values[0], values[1], values[2]};
      if (std::abs(norm(n) - 1.0) > 1e-9)
        plane.fail("expected a unit normal");
      planes.push_back({normalized(n), values[3]});
    }
    o.plane_end = static_cast<std::uint32_t>(planes.size());
    if (o.plane_end - o.plane_begin < 4)
      node["planes"].fail("expected at least four planes");
    for (const auto &vertex : vertices)
      for (std::uint32_t i = o.plane_begin; i < o.plane_end; ++i)
        if (dot(planes[i].normal, vertex) > planes[i].offset + 1e-6)
          node.fail("vertex lies outside a face plane");
    bound_vertices(o, vertices);
  } else if (shape == "plate") {
    (void)node.object({"id", "name", "group", "legs", "shape", "centre_m", "normal", "tangent",
                       "aperture", "diameter_m"});
    o.kind = Obscurer::Kind::plate;
    o.centre = node["centre_m"].vec3();
    o.normal = node["normal"].unit();
    o.u = tangent(node["tangent"], o.normal);
    o.v = cross(o.normal, o.u);
    o.shape = aperture(node["aperture"]);
    o.half_width = 0.5 * node["diameter_m"].positive();
    o.bound_a = o.bound_b = o.centre;
    o.bound_radius = circumradius(o.shape, o.half_width);
  } else if (shape == "frustum") {
    (void)node.object({"id", "name", "group", "legs", "shape", "start_m", "end_m", "start_radius_m",
                       "end_radius_m", "thickness_m", "solid"});
    o.kind = Obscurer::Kind::frustum;
    o.a = node["start_m"].vec3();
    o.b = node["end_m"].vec3();
    o.radius_a = node["start_radius_m"].positive();
    o.radius_b = node["end_radius_m"].positive();
    o.thickness = node["thickness_m"].non_negative();
    o.solid = node["solid"].boolean();
    if (norm(o.b - o.a) == 0.0)
      node.fail("frustum has zero length");
    if (o.solid && o.thickness != 0.0)
      node.fail("a solid frustum has no wall thickness");
    o.bound_a = o.a;
    o.bound_b = o.b;
    o.bound_radius = std::max(o.radius_a, o.radius_b) + o.thickness;
  } else {
    node["shape"].fail("unknown obscurer shape '" + shape + "'");
  }
  o.id = node["id"].id();
  o.legs = legs(node["legs"]);
  (void)node["name"].string();
  (void)node["group"].string();
  return o;
}

} // namespace detail

// Validate an already structured optical model (schema obdeect.optical-model).
[[nodiscard]] inline OpticalModel load_model(json::Value root_value) {
  using detail::Node;
  using detail::PathPart;
  const Node root{root_value, std::make_shared<const PathPart>(PathPart{nullptr, "", 0, false})};
  (void)root.object(
      {"schema", "schema_version", "sha256", "provenance", "notes", "sampling", "optics"});
  if (root["schema"].string() != kModelSchema)
    root["schema"].fail("expected '" + std::string(kModelSchema) + "'");
  const std::string version = root["schema_version"].string();
  const std::string_view reader_major =
      kModelSchemaVersion.substr(0, kModelSchemaVersion.find('.'));
  if (std::string_view(version).substr(0, version.find('.')) != reader_major)
    root["schema_version"].fail("unsupported version '" + version + "' (reader " +
                                std::string(kModelSchemaVersion) + ")");
  // The sha256 entry is checked against the text by load_model(string_view); a structured
  // document carries no canonical text here (the Python caller checks it).
  if (!root["provenance"].is_object())
    root["provenance"].fail("expected an object");
  for (const auto &note : root["notes"].array())
    (void)note.string();
  const Node sampling = root["sampling"];
  (void)sampling.object({"disk_radius_m", "disk_z_m", "start_z_m"});
  // The star-light disk: a positive radius and finite heights (no zero-area sampling).
  (void)sampling["disk_radius_m"].positive();
  (void)sampling["disk_z_m"].number();
  (void)sampling["start_z_m"].number();
  const Node optics = root["optics"];
  (void)optics.object({"propagation_group_index", "telescope_transmission", "camera_transmission",
                       "primary", "secondary", "secondary_blocks_incoming", "focal_surface",
                       "camera_window", "obscurers", "axes_offset_m"});
  OpticalModel model;
  if (optics.has("axes_offset_m")) {
    const auto offset = optics["axes_offset_m"].array();
    if (offset.size() != 3)
      optics["axes_offset_m"].fail("expected three components");
    for (std::size_t i = 0; i < 3; ++i)
      model.axes_offset_m[i] = offset[i].number();
  }
  std::vector<std::uint32_t> ids;
  model.propagation_group_index = optics["propagation_group_index"].number();
  if (!(model.propagation_group_index >= 1.0))
    optics["propagation_group_index"].fail("expected a value >= 1");
  if (optics.has("telescope_transmission")) {
    const Node t = optics["telescope_transmission"];
    (void)t.object({"on_axis", "amplitude", "angular_scale_rad", "power", "outer_power"});
    model.telescope_transmission = TelescopeTransmission{
        t["on_axis"].fraction(), t["amplitude"].non_negative(), t["angular_scale_rad"].positive(),
        t["power"].positive(), t["outer_power"].positive()};
  }
  if (optics.has("camera_transmission")) {
    const double factor = optics["camera_transmission"].fraction();
    if (!(factor > 0.0))
      optics["camera_transmission"].fail("expected a value in (0, 1]");
    model.camera_transmission = factor;
  }
  model.primary = detail::mirror(optics["primary"], ids);
  if (optics.has("secondary")) {
    model.secondary = detail::mirror(optics["secondary"], ids);
    if (!model.secondary->asphere)
      optics["secondary"].fail("a secondary mirror must be an asphere");
  }
  model.secondary_blocks_incoming = optics["secondary_blocks_incoming"].boolean();
  if (model.secondary_blocks_incoming && !model.secondary)
    optics["secondary_blocks_incoming"].fail("there is no secondary mirror");
  const Node focal = optics["focal_surface"];
  (void)focal.object({"id", "plane_z_m", "asphere", "alignment"});
  model.focal_surface.id = focal["id"].id();
  if (focal.has("alignment"))
    model.focal_surface.alignment = detail::alignment(focal["alignment"]);
  ids.push_back(model.focal_surface.id);
  if (focal.has("plane_z_m") == focal.has("asphere"))
    focal.fail("expected exactly one of 'plane_z_m' and 'asphere'");
  if (focal.has("plane_z_m"))
    model.focal_surface.plane_z = focal["plane_z_m"].number();
  else
    model.focal_surface.asphere = detail::asphere(focal["asphere"], model.focal_surface.id);
  if (optics.has("camera_window")) {
    const Node w = optics["camera_window"];
    const auto shape = w["shape"].string();
    if (shape == "sphere")
      (void)w.object({"id", "shape", "outer_apex_z_m", "axis_direction", "radius_of_curvature_m",
                      "thickness_m", "aperture_radius_m", "outer_radius_m", "refractive_index",
                      "internal_transmittance", "opaque_rim", "flat_rim"});
    else if (shape == "flat")
      (void)w.object({"id", "shape", "outer_apex_z_m", "axis_direction", "thickness_m",
                      "aperture_radius_m", "outer_radius_m", "refractive_index",
                      "internal_transmittance", "opaque_rim"});
    else
      w["shape"].fail("expected 'flat' or 'sphere'");
    Window window;
    window.id = w["id"].id();
    window.shape = shape == "sphere" ? Window::Shape::sphere : Window::Shape::flat;
    window.outer_apex_z = w["outer_apex_z_m"].number();
    if (w.has("axis_direction")) {
      const auto direction = w["axis_direction"].string();
      if (direction == "negative_z")
        window.axis_direction = -1;
      else if (direction != "positive_z")
        w["axis_direction"].fail("expected 'positive_z' or 'negative_z'");
    }
    window.thickness = w["thickness_m"].positive();
    if (w.has("opaque_rim"))
      window.opaque_rim = w["opaque_rim"].boolean();
    if (w.has("flat_rim")) {
      window.flat_rim = w["flat_rim"].boolean();
      if (window.flat_rim && shape != "sphere")
        w["flat_rim"].fail("is only valid for a sphere");
      if (window.flat_rim && !w.has("opaque_rim"))
        window.opaque_rim = false;
      if (window.flat_rim && window.opaque_rim)
        w["flat_rim"].fail("excludes opaque_rim (the flat rim is transparent)");
    }
    window.aperture_radius = w["aperture_radius_m"].positive();
    window.outer_radius = w["outer_radius_m"].positive();
    if (window.outer_radius < window.aperture_radius)
      w["outer_radius_m"].fail("must be at least the aperture radius");
    if (window.shape == Window::Shape::sphere) {
      window.radius_of_curvature = w["radius_of_curvature_m"].positive();
      if (window.radius_of_curvature <= window.thickness)
        w["radius_of_curvature_m"].fail("must exceed the window thickness");
      // The spheres reach out to the aperture radius for a flat rim (the ring beyond is a plane),
      // otherwise out to the outer radius.
      const double sphere_reach = window.flat_rim ? window.aperture_radius : window.outer_radius;
      const char *reach_key = window.flat_rim ? "aperture_radius_m" : "outer_radius_m";
      if (sphere_reach > window.radius_of_curvature)
        w[reach_key].fail("must not exceed the spherical radius");
      if (sphere_reach > window.radius_of_curvature - window.thickness)
        w[reach_key].fail("must not exceed the inner spherical radius");
    }
    // The tracer reads the window tables at normal incidence only: an angular table would be
    // silently ignored, so it is rejected.
    window.refractive_index = detail::response(w["refractive_index"], false);
    for (const double n : window.refractive_index.values)
      if (!(n >= 1.0))
        w["refractive_index"].fail("values must be >= 1");
    if (window.refractive_index.incidence_deg != std::vector<double>{0.0})
      w["refractive_index"].fail("must not vary with incidence angle (only [0])");
    window.internal_transmittance = detail::response(w["internal_transmittance"]);
    if (window.internal_transmittance.incidence_deg != std::vector<double>{0.0})
      w["internal_transmittance"].fail("must not vary with incidence angle (only [0])");
    ids.push_back(window.id);
    model.camera_window = std::move(window);
    if (detail::has_non_nominal_alignment(model.primary) ||
        (model.secondary && detail::has_non_nominal_alignment(*model.secondary)) ||
        model.focal_surface.alignment.enabled)
      w.fail("camera window cannot be combined with moved mirrors or focal surface");
  }
  std::vector<Obscurer> obscurers;
  std::vector<Plane> planes;
  for (const auto &item : optics["obscurers"].array()) {
    obscurers.push_back(detail::obscurer(item, planes));
    ids.push_back(obscurers.back().id);
  }
  model.obscurers = Obscurers(std::move(obscurers), std::move(planes));
  std::unordered_set<std::uint32_t> unique;
  for (const auto id : ids)
    if (!unique.insert(id).second)
      throw ModelError("model.optics: surface id " + std::to_string(id) + " is used twice");
  return model;
}

// Parse an optical-model file: the same validation as structured inputs, and the sha256 entry must
// be the SHA-256 of the canonical text (see model_hash.hpp), as the Python loader checks.
[[nodiscard]] inline OpticalModel load_model(std::string_view text) {
  json::Value root_value;
  try {
    root_value = json::Parser::parse(text);
  } catch (const std::runtime_error &error) {
    throw ModelError(error.what());
  }
  const std::string expected = model_hash(text);
  const detail::Node root{root_value, std::make_shared<const detail::PathPart>(
                                          detail::PathPart{nullptr, "", 0, false})};
  // (The root's path is "model"; see detail::path_text.)
  if (root["sha256"].string() != expected)
    root["sha256"].fail("does not match the document (expected " + expected + ")");
  return load_model(std::move(root_value));
}

} // namespace obdeect::ray_tracing
