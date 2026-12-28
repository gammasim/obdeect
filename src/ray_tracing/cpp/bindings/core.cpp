// Python.h must precede all standard headers (it sets feature-test macros such as
// _POSIX_C_SOURCE), so the nanobind headers come first.
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

#include "obdeect/ray_tracing/bunches.hpp"
#include "obdeect/ray_tracing/model_json.hpp"
#include "obdeect/ray_tracing/source.hpp"
#include "obdeect/ray_tracing/stream_trace.hpp"
#include "obdeect/ray_tracing/trace.hpp"
#include "obdeect/stream/cli.hpp"

#include <algorithm>
#include <array>
#include <fstream>
#include <iterator>
#include <limits>
#include <memory>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

namespace nb = nanobind;
using namespace nb::literals;

namespace {

obdeect::ray_tracing::json::Value python_value(nb::handle value, unsigned depth = 0) {
  using obdeect::ray_tracing::json::Value;
  if (depth > 64)
    throw nb::value_error("optical model nesting exceeds 64 levels");
  if (value.is_none())
    return Value{std::monostate{}};
  if (nb::isinstance<nb::bool_>(value))
    return Value{nb::cast<bool>(value)};
  if (nb::isinstance<nb::int_>(value) || nb::isinstance<nb::float_>(value)) {
    const double number = nb::cast<double>(value);
    if (!std::isfinite(number))
      throw nb::value_error("optical model numbers must be finite");
    return Value{number};
  }
  if (nb::isinstance<nb::str>(value))
    return Value{nb::cast<std::string>(value)};
  if (nb::isinstance<nb::dict>(value)) {
    Value::Object object;
    Py_ssize_t position = 0;
    PyObject *key = nullptr;
    PyObject *item = nullptr;
    while (PyDict_Next(value.ptr(), &position, &key, &item)) {
      const nb::handle key_handle{key};
      const nb::handle item_handle{item};
      if (!nb::isinstance<nb::str>(key_handle))
        throw nb::type_error("optical model object keys must be strings");
      object.names.push_back(nb::cast<std::string>(key_handle));
      object.values.push_back(python_value(item_handle, depth + 1));
    }
    return Value{std::move(object)};
  }
  if (nb::isinstance<nb::list>(value) || nb::isinstance<nb::tuple>(value)) {
    Value::Array array;
    for (nb::handle item : nb::iter(value))
      array.push_back(python_value(item, depth + 1));
    return Value{std::move(array)};
  }
  throw nb::type_error("optical model values must be JSON-compatible scalars, lists, or dicts");
}

template <class T> using In1 = nb::ndarray<const T, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
template <class T> using In2 = nb::ndarray<const T, nb::ndim<2>, nb::c_contig, nb::device::cpu>;
using In3 = nb::ndarray<const double, nb::shape<-1, 3>, nb::c_contig, nb::device::cpu>;

// A NumPy array that owns its buffer, left uninitialised: the tracer writes
// every element.
template <class T> nb::object owned_array(std::size_t rows, std::size_t columns = 0) {
  auto *data = new T[rows * (columns ? columns : 1)];
  nb::capsule owner(data, [](void *p) noexcept { delete[] static_cast<T *>(p); });
  if (columns)
    return nb::ndarray<nb::numpy, T>(data, {rows, columns}, owner).cast();
  return nb::ndarray<nb::numpy, T>(data, {rows}, owner).cast();
}

template <class T> T *data_of(const nb::object &array) {
  return static_cast<T *>(nb::cast<nb::ndarray<nb::numpy, T>>(array).data());
}

unsigned thread_count(unsigned requested) {
  return requested ? requested : std::max(1U, std::thread::hardware_concurrency());
}

// Runs `function`, turning a ModelError into a ValueError.
template <class F> auto guarded(F &&function) {
  try {
    return function();
  } catch (const obdeect::ray_tracing::ModelError &error) {
    throw nb::value_error(error.what());
  }
}

class Model {
public:
  explicit Model(const std::string &json) {
    try {
      model_ = obdeect::ray_tracing::load_model(json);
      document_ = obdeect::ray_tracing::json::Parser::parse(json);
    } catch (const obdeect::ray_tracing::ModelError &error) {
      throw nb::value_error(error.what());
    } catch (const std::runtime_error &error) {
      throw nb::value_error(error.what());
    }
  }
  explicit Model(nb::dict document) {
    try {
      document_ = python_value(document);
      model_ = obdeect::ray_tracing::load_model(document_);
    } catch (const obdeect::ray_tracing::ModelError &error) {
      throw nb::value_error(error.what());
    }
  }

  // Supports of the optics record (stream_trace.hpp): the one implementation of the input-plane
  // and bound logic, also used by trace-stream.
  [[nodiscard]] std::vector<std::pair<std::string, double>>
  mirrors_support(In1<double> direction) const {
    return guarded([&] {
      return obdeect::ray_tracing::stream_trace_detail::mirrors_support_of(optics(),
                                                                           vec3(direction));
    });
  }

  [[nodiscard]] std::vector<std::pair<std::string, double>>
  optics_bottoms(In1<double> normal) const {
    return guarded([&] {
      return obdeect::ray_tracing::stream_trace_detail::optics_bottoms_of(optics(), vec3(normal));
    });
  }

  [[nodiscard]] std::optional<std::pair<double, std::string>> incoming_top() const {
    return guarded(
        [&] { return obdeect::ray_tracing::stream_trace_detail::incoming_top_of(optics()); });
  }

  // Throws ValueError if the input plane cuts an optic photons must not start below.
  void check_input_plane(In1<double> rotation, In1<double> offset_m, double plane_z,
                         double length_unit_m, bool lower) const {
    guarded([&] {
      namespace sd = obdeect::ray_tracing::stream_trace_detail;
      if (rotation.shape(0) != 9)
        throw nb::value_error("rotation must have nine elements");
      std::array<double, 9> matrix{};
      std::copy(rotation.data(), rotation.data() + 9, matrix.begin());
      if (lower)
        sd::check_lower_input_plane(optics(), matrix, vec3(offset_m), plane_z, length_unit_m);
      else
        sd::check_input_plane(optics(), matrix, vec3(offset_m), plane_z, length_unit_m);
      return 0;
    });
  }

  // Output columns of trace(): name, element type and values per row.
  static constexpr const char *kColumns[] = {"status",
                                             "terminal_surface",
                                             "position_m",
                                             "direction",
                                             "path_length_m",
                                             "time_ns",
                                             "weight",
                                             "primary_point_m",
                                             "primary_surface",
                                             "primary_incidence_deg",
                                             "secondary_point_m",
                                             "secondary_surface",
                                             "secondary_incidence_deg",
                                             "focal_incidence_deg",
                                             "reflections"};
  static constexpr const char *kOptionalColumns[] = {"window_incident_weight",
                                                     "window_transmission"};

  // The output columns of one trace: the Python arrays and the block that
  // points into them. Only the requested columns are allocated.
  struct Columns {
    nb::dict result;
    std::vector<std::string> requested;
    obdeect::ray_tracing::ResultBlock block;
  };

  static Columns allocate(std::size_t n, const std::optional<std::vector<std::string>> &outputs,
                          bool detected_only) {
    std::vector<std::string> valid(std::begin(kColumns), std::end(kColumns));
    valid.insert(valid.end(), std::begin(kOptionalColumns), std::end(kOptionalColumns));
    valid.emplace_back("index");
    Columns columns;
    if (outputs) {
      columns.requested = *outputs;
    } else {
      columns.requested.assign(std::begin(kColumns), std::end(kColumns));
    }
    const auto &requested = columns.requested;
    for (const auto &name : requested) {
      if (std::find(valid.begin(), valid.end(), name) == valid.end()) {
        std::string message = "unknown output column '" + name + "'; valid columns are:";
        for (const auto &v : valid)
          message += " " + v;
        throw nb::value_error(message.c_str());
      }
      if (name == "index" && !detected_only)
        throw nb::value_error("the output column 'index' needs detected_only=True");
    }
    const auto wants = [&](const char *name) {
      return std::find(requested.begin(), requested.end(), name) != requested.end();
    };
    nb::dict &result = columns.result;
    // The requested columns are allocated; the others stay null (not computed).
    const auto make = [&](const char *name, auto *null, std::size_t width = 0) {
      using T = std::remove_pointer_t<decltype(null)>;
      if (!wants(name))
        return static_cast<T *>(nullptr);
      nb::object array = owned_array<T>(n, width);
      result[name] = array;
      return data_of<T>(array);
    };
    constexpr std::uint8_t *u8 = nullptr;
    constexpr std::uint32_t *u32 = nullptr;
    constexpr std::uint64_t *u64 = nullptr;
    constexpr double *f64 = nullptr;
    const auto status = make("status", u8);
    const auto surface = make("terminal_surface", u32);
    const auto pos = make("position_m", f64, 3);
    const auto dir = make("direction", f64, 3);
    const auto path = make("path_length_m", f64);
    const auto time = make("time_ns", f64);
    const auto w = make("weight", f64);
    const auto window_incident_weight = make("window_incident_weight", f64);
    const auto window_transmission = make("window_transmission", f64);
    const auto m1 = make("primary_point_m", f64, 3);
    const auto m1_id = make("primary_surface", u32);
    const auto m1_angle = make("primary_incidence_deg", f64);
    const auto m2 = make("secondary_point_m", f64, 3);
    const auto m2_id = make("secondary_surface", u32);
    const auto m2_angle = make("secondary_incidence_deg", f64);
    const auto focal_angle = make("focal_incidence_deg", f64);
    const auto index = make("index", u64);
    const auto reflections = make("reflections", u8);
    columns.block = {status,
                     surface,
                     m1_id,
                     m2_id,
                     pos,
                     dir,
                     path,
                     time,
                     w,
                     m1,
                     m2,
                     m1_angle,
                     m2_angle,
                     focal_angle,
                     index,
                     reflections,
                     window_incident_weight,
                     window_transmission};
    return columns;
  }

  // With detected_only the arrays hold the first `count` rows: a view if most rows are kept,
  // otherwise an exact-size copy, so that the allocation for all input rows is released.
  static nb::dict finish(Columns &columns, std::size_t count, bool detected_only) {
    if (detected_only)
      for (const auto &name : columns.requested) {
        const nb::object array = columns.result[name.c_str()];
        columns.result[name.c_str()] = first_rows(array, count);
      }
    return columns.result;
  }

  // The first `count` rows of `array`: a view, or a copy when the view would keep an allocation
  // more than twice as large alive.
  static nb::object first_rows(const nb::object &array, std::size_t count) {
    const nb::object view =
        array[nb::slice(std::ptrdiff_t{0}, static_cast<std::ptrdiff_t>(count), std::ptrdiff_t{1})];
    return 2 * count < nb::len(array) ? view.attr("copy")() : view;
  }

  static obdeect::ray_tracing::PhotonBlock photons(const In3 &position, const In3 &direction,
                                                   const In1<double> &wavelength_nm,
                                                   const In1<double> &time_ns,
                                                   const In1<double> &weight,
                                                   const In1<std::uint64_t> &photon_id) {
    const std::size_t n = position.shape(0);
    if (direction.shape(0) != n || wavelength_nm.shape(0) != n || time_ns.shape(0) != n ||
        weight.shape(0) != n || photon_id.shape(0) != n)
      throw nb::value_error("photon arrays must have the same length");
    return {position.data(),
            direction.data(),
            wavelength_nm.data(),
            time_ns.data(),
            weight.data(),
            photon_id.data(),
            n};
  }

  // `pool`, if given, runs the chunks and `threads` is ignored.
  nb::dict trace(In3 position, In3 direction, In1<double> wavelength_nm, In1<double> time_ns,
                 In1<double> weight, In1<std::uint64_t> photon_id, std::uint64_t seed,
                 bool apply_responses, unsigned threads, bool direct,
                 std::optional<std::vector<std::string>> outputs, bool detected_only,
                 bool classify_losses, obdeect::ray_tracing::ThreadPool *pool) const {
    const obdeect::ray_tracing::PhotonBlock in =
        photons(position, direction, wavelength_nm, time_ns, weight, photon_id);
    Columns columns = allocate(in.size, outputs, detected_only);
    std::size_t count = 0;
    {
      nb::gil_scoped_release release;
      count =
          pool ? obdeect::ray_tracing::trace_block(model_, in, columns.block, seed, apply_responses,
                                                   *pool, direct, detected_only, classify_losses)
               : obdeect::ray_tracing::trace_block(model_, in, columns.block, seed, apply_responses,
                                                   thread_count(threads), direct, detected_only,
                                                   classify_losses);
    }
    return finish(columns, count, detected_only);
  }

  // Photon bunches (see obdeect::ray_tracing::trace_bunches). Acceptance and density are
  // given as arrays; the output arrays are views of the rows written.
  nb::dict
  trace_bunches(In1<float> x, In1<float> y, In1<float> cx, In1<float> cy, In1<float> time_ns,
                In1<float> zem, In1<float> size, In1<float> wavelength_nm,
                In1<std::uint64_t> bunch_id, In1<double> rotation, In1<double> offset_m,
                double length_unit_m, double plane_z, std::uint64_t seed, std::uint32_t event,
                std::uint32_t telescope,
                const std::optional<std::tuple<In1<double>, In1<double>, In1<double>>> &acceptance,
                const std::optional<std::tuple<In1<double>, In1<double>>> &density,
                const std::optional<std::tuple<double, double>> &wavelength_law, bool unweighting,
                bool classify_losses, bool normalise_transmission,
                const std::optional<In1<float>> &cz, std::optional<double> lower_plane_z,
                const std::optional<In1<float>> &z, const std::optional<In1<double>> &path,
                bool direct, obdeect::ray_tracing::ThreadPool &pool) const {
    const std::size_t n = x.shape(0);
    for (const std::size_t length :
         {y.shape(0), cx.shape(0), cy.shape(0), time_ns.shape(0), zem.shape(0), size.shape(0),
          wavelength_nm.shape(0), bunch_id.shape(0)})
      if (length != n)
        throw nb::value_error("bunch arrays must have the same length");
    if (cz && cz->shape(0) != n)
      throw nb::value_error("bunch arrays must have the same length");
    if (path && path->shape(0) != n)
      throw nb::value_error("bunch arrays must have the same length");
    if (z && z->shape(0) != n)
      throw nb::value_error("bunch arrays must have the same length");
    if (rotation.shape(0) != 9 || offset_m.shape(0) != 3)
      throw nb::value_error("rotation needs nine elements and offset_m three");
    obdeect::ray_tracing::BunchFrame frame;
    std::copy_n(rotation.data(), 9, frame.rotation);
    std::copy_n(offset_m.data(), 3, frame.offset_m);
    frame.length_unit_m = length_unit_m;
    frame.plane_z = plane_z;
    // Without a lower plane, bunches moving up are rejected by the tracer.
    frame.lower_plane_z = lower_plane_z ? *lower_plane_z : std::numeric_limits<double>::quiet_NaN();

    obdeect::ray_tracing::Map2D acceptance_map;
    obdeect::ray_tracing::LinearDensity wavelength_density;
    obdeect::ray_tracing::InverseSquareLaw law;
    obdeect::ray_tracing::BunchOptions options;
    options.unweighting = unweighting;
    options.classify_losses = classify_losses;
    options.normalise_transmission = normalise_transmission;
    options.direct = direct;
    try {
      if (acceptance) {
        const auto &[wavelengths, heights, values] = *acceptance;
        acceptance_map.x_m.assign(wavelengths.data(), wavelengths.data() + wavelengths.shape(0));
        acceptance_map.y_m.assign(heights.data(), heights.data() + heights.shape(0));
        acceptance_map.values.assign(values.data(), values.data() + values.shape(0));
        if (!std::is_sorted(acceptance_map.x_m.begin(), acceptance_map.x_m.end()) ||
            !std::is_sorted(acceptance_map.y_m.begin(), acceptance_map.y_m.end()))
          throw std::invalid_argument("bunch acceptance: axes must increase");
        options.acceptance = &acceptance_map;
      }
      if (density) {
        const auto &[nodes, weights] = *density;
        wavelength_density = obdeect::ray_tracing::LinearDensity(
            {nodes.data(), nodes.data() + nodes.shape(0)},
            {weights.data(), weights.data() + weights.shape(0)});
        options.wavelength_density = &wavelength_density;
      }
      if (wavelength_law) {
        const auto &[lo_nm, hi_nm] = *wavelength_law;
        law = {lo_nm, hi_nm};
        options.wavelength_law = &law;
      }
    } catch (const std::invalid_argument &error) {
      throw nb::value_error(error.what());
    }

    const obdeect::ray_tracing::BunchBlock block{x.data(),
                                                 y.data(),
                                                 cx.data(),
                                                 cy.data(),
                                                 time_ns.data(),
                                                 zem.data(),
                                                 size.data(),
                                                 wavelength_nm.data(),
                                                 bunch_id.data(),
                                                 n,
                                                 cz ? cz->data() : nullptr,
                                                 z ? z->data() : nullptr,
                                                 path ? path->data() : nullptr};
    static constexpr const char *names[] = {"position_m",    "direction",   "time_ns",   "weight",
                                            "wavelength_nm", "bunch_index", "sub_photon"};
    nb::dict result;
    std::size_t count = 0;
    try {
      nb::gil_scoped_release release;
      count = obdeect::ray_tracing::trace_bunches(
          model_, block, frame, options, {seed, event, telescope}, pool, [&](std::size_t rows) {
            nb::gil_scoped_acquire acquire; // The arrays are Python objects.
            const auto position = owned_array<double>(rows, 3);
            const auto direction = owned_array<double>(rows, 3);
            const auto time = owned_array<double>(rows), weight = owned_array<double>(rows);
            const auto wavelength = owned_array<double>(rows);
            const auto index = owned_array<std::uint64_t>(rows);
            const auto sub = owned_array<std::uint32_t>(rows);
            result["position_m"] = position;
            result["direction"] = direction;
            result["time_ns"] = time;
            result["weight"] = weight;
            result["wavelength_nm"] = wavelength;
            result["bunch_index"] = index;
            result["sub_photon"] = sub;
            double *path_out = nullptr;
            if (path) {
              const auto out = owned_array<double>(rows);
              result["path_m"] = out;
              path_out = data_of<double>(out);
            }
            return obdeect::ray_tracing::BunchResult{
                data_of<double>(position),   data_of<double>(direction),
                data_of<double>(time),       data_of<double>(weight),
                data_of<double>(wavelength), data_of<std::uint64_t>(index),
                data_of<std::uint32_t>(sub), path_out};
          });
    } catch (const obdeect::ray_tracing::ModelError &error) {
      throw nb::value_error(error.what());
    }
    for (const char *name : names)
      result[name] = first_rows(result[name], count);
    return result;
  }

  // Every obscurer met on the segments from start to end (row i on leg[i],
  // obdeect::ray_tracing::Leg bits): (rows, obscurer ids), one entry per crossing.
  [[nodiscard]] std::tuple<nb::object, nb::object> obscurer_crossings(In3 start, In3 end,
                                                                      In1<std::uint8_t> leg) const {
    const std::size_t n = start.shape(0);
    if (end.shape(0) != n || leg.shape(0) != n)
      throw nb::value_error("start, end and leg must have the same length");
    std::vector<std::uint64_t> rows;
    std::vector<std::uint32_t> ids;
    {
      nb::gil_scoped_release release;
      std::vector<std::uint32_t> crossed;
      for (std::size_t i = 0; i < n; ++i) {
        const obdeect::ray_tracing::Vec3 a{start(i, 0), start(i, 1), start(i, 2)};
        const obdeect::ray_tracing::Vec3 b{end(i, 0), end(i, 1), end(i, 2)};
        const double length = obdeect::ray_tracing::norm(b - a);
        if (!(length > 0.0) || !std::isfinite(length))
          continue;
        crossed.clear();
        model_.obscurers.crossed({a, (b - a) * (1.0 / length)},
                                 static_cast<obdeect::ray_tracing::Leg>(leg(i)), length, crossed);
        rows.insert(rows.end(), crossed.size(), i);
        ids.insert(ids.end(), crossed.begin(), crossed.end());
      }
    }
    const auto row_array = owned_array<std::uint64_t>(rows.size());
    const auto id_array = owned_array<std::uint32_t>(ids.size());
    std::copy(rows.begin(), rows.end(), data_of<std::uint64_t>(row_array));
    std::copy(ids.begin(), ids.end(), data_of<std::uint32_t>(id_array));
    return {row_array, id_array};
  }

  [[nodiscard]] const obdeect::ray_tracing::OpticalModel &optical_model() const { return model_; }

private:
  static obdeect::ray_tracing::stream_trace_detail::Vec vec3(In1<double> v) {
    if (v.shape(0) != 3)
      throw nb::value_error("expected three components");
    return {v.data()[0], v.data()[1], v.data()[2]};
  }

  [[nodiscard]] const obdeect::ray_tracing::json::Value &optics() const {
    return obdeect::ray_tracing::stream_trace_detail::at(document_, "optics");
  }

  obdeect::ray_tracing::OpticalModel model_;
  obdeect::ray_tracing::json::Value document_;
};

obdeect::ray_tracing::stream_trace_detail::Vec direction_of(In1<double> v) {
  if (v.shape(0) != 3)
    throw nb::value_error("direction must have three components");
  return {v.data()[0], v.data()[1], v.data()[2]};
}

// Photon arrays of `count` rows filled by photon(i) -> (ray, time, weight).
template <class Photon>
nb::dict photon_arrays(std::size_t count, std::uint64_t first_id, double wavelength_nm,
                       const Photon &photon) {
  obdeect::ray_tracing::check_photon_ids(first_id, count);
  const auto position = owned_array<double>(count, 3), direction = owned_array<double>(count, 3);
  const auto time = owned_array<double>(count), wavelength = owned_array<double>(count);
  const auto weight = owned_array<double>(count);
  const auto id = owned_array<std::uint64_t>(count);
  double *p = data_of<double>(position), *d = data_of<double>(direction),
         *t = data_of<double>(time);
  double *l = data_of<double>(wavelength), *w = data_of<double>(weight);
  std::uint64_t *k = data_of<std::uint64_t>(id);
  {
    nb::gil_scoped_release release;
    obdeect::ray_tracing::parallel_for(
        count, thread_count(0), [&](std::size_t begin, std::size_t end) {
          for (std::size_t i = begin; i < end; ++i) {
            const auto [ray, time_ns, photon_weight] = photon(first_id + i);
            p[3 * i] = ray.origin.x;
            p[3 * i + 1] = ray.origin.y;
            p[3 * i + 2] = ray.origin.z;
            d[3 * i] = ray.direction.x;
            d[3 * i + 1] = ray.direction.y;
            d[3 * i + 2] = ray.direction.z;
            t[i] = time_ns;
            l[i] = wavelength_nm;
            w[i] = photon_weight;
            k[i] = first_id + i;
          }
        });
  }
  nb::dict result;
  result["position_m"] = position;
  result["direction"] = direction;
  result["time_ns"] = time;
  result["wavelength_nm"] = wavelength;
  result["weight"] = weight;
  result["photon_id"] = id;
  return result;
}

obdeect::ray_tracing::Vec3 vec3(const In1<double> &v, const char *name) {
  if (v.shape(0) != 3)
    throw nb::value_error((std::string(name) + " must have three components").c_str());
  const obdeect::ray_tracing::Vec3 result{v(0), v(1), v(2)};
  if (!obdeect::ray_tracing::finite(result))
    throw nb::value_error((std::string(name) + " must be finite").c_str());
  return result;
}

nb::dict sample_source(In1<double> towards_source, double distance_m, double disk_radius_m,
                       double disk_z_m, double start_z_m, double wavelength_nm,
                       double propagation_group_index, std::uint64_t first_id, std::size_t count,
                       std::uint64_t seed) {
  if (towards_source.shape(0) != 3)
    throw nb::value_error("towards_source must have three components");
  const obdeect::ray_tracing::Vec3 towards{towards_source(0), towards_source(1), towards_source(2)};
  if (std::abs(obdeect::ray_tracing::norm(towards) - 1.0) > 1e-9 || towards.z == 0.0)
    throw nb::value_error("towards_source must be a unit vector with a nonzero z component");
  if (!(propagation_group_index > 0.0) || !std::isfinite(propagation_group_index))
    throw nb::value_error("propagation_group_index must be finite and positive");
  if (!(distance_m > 0.0) || !(disk_radius_m > 0.0) || !(wavelength_nm > 0.0) ||
      !std::isfinite(disk_z_m) || !std::isfinite(start_z_m))
    throw nb::value_error("distance, disk radius and wavelength must be positive; heights finite");
  const obdeect::ray_tracing::PointSource source{
      towards,   distance_m,    disk_radius_m,          disk_z_m,
      start_z_m, wavelength_nm, propagation_group_index};
  return photon_arrays(count, first_id, wavelength_nm, [&](std::uint64_t id) {
    const auto photon = obdeect::ray_tracing::sample_source(source, id, seed);
    return std::tuple{photon.ray, photon.time_ns, 1.0};
  });
}

nb::object sample_spectrum(In1<double> x, In1<double> y, std::uint64_t first_id, std::size_t count,
                           std::uint64_t seed) {
  obdeect::ray_tracing::check_photon_ids(first_id, count);
  if (x.shape(0) < 2 || x.shape(0) != y.shape(0) || !(x(0) > 0.0))
    throw nb::value_error("spectrum needs matching positive wavelength nodes and densities");
  const obdeect::ray_tracing::LinearDensity density({x.data(), x.data() + x.shape(0)},
                                                    {y.data(), y.data() + y.shape(0)});
  auto result = owned_array<double>(count);
  auto *out = data_of<double>(result);
  for (std::size_t i = 0; i < count; ++i)
    out[i] = density.sample(obdeect::ray_tracing::uniform4(
        seed, first_id + i, obdeect::ray_tracing::Stream::source_spectrum)[0]);
  return result;
}

// A point emitter (see obdeect::ray_tracing::Emitter).
class Emitter {
public:
  Emitter(In1<double> position_m, In1<double> axis, In1<double> intensity_u, In1<double> intensity,
          In1<double> pulse_time_ns, In1<double> pulse, In1<double> disk_centre_m,
          In1<double> disk_normal, double disk_radius_m, double wavelength_nm)
      : emitter_{vec3(position_m, "position_m"),
                 vec3(axis, "axis"),
                 density(intensity_u, intensity),
                 density(pulse_time_ns, pulse),
                 vec3(disk_centre_m, "disk_centre_m"),
                 vec3(disk_normal, "disk_normal"),
                 disk_radius_m,
                 wavelength_nm,
                 std::nullopt} {
    if (intensity_u.shape(0) == 0)
      throw nb::value_error("the intensity table must not be empty");
    check(disk_radius_m, wavelength_nm);
  }

  // A two-dimensional intensity: offsets theta_x_deg and theta_y_deg from the axis (beam frame) and
  // value[j, i] at (theta_x_deg[i], theta_y_deg[j]).
  Emitter(In1<double> position_m, In1<double> axis, In1<double> theta_x_deg,
          In1<double> theta_y_deg, In2<double> value, In1<double> pulse_time_ns, In1<double> pulse,
          In1<double> disk_centre_m, In1<double> disk_normal, double disk_radius_m,
          double wavelength_nm)
      : emitter_{vec3(position_m, "position_m"),
                 vec3(axis, "axis"),
                 {},
                 density(pulse_time_ns, pulse),
                 vec3(disk_centre_m, "disk_centre_m"),
                 vec3(disk_normal, "disk_normal"),
                 disk_radius_m,
                 wavelength_nm,
                 grid(theta_x_deg, theta_y_deg, value)} {
    check(disk_radius_m, wavelength_nm);
  }

  [[nodiscard]] double candidates_per_photon() const { return emitter_.candidates_per_photon(); }

  [[nodiscard]] std::uint64_t candidate_count(double emitted, std::uint64_t first_id,
                                              std::uint64_t seed) const {
    return emitter_.candidate_count(emitted, first_id, seed);
  }

  [[nodiscard]] nb::dict sample(std::uint64_t first_id, std::size_t count,
                                std::uint64_t seed) const {
    return photon_arrays(count, first_id, emitter_.wavelength_nm, [&](std::uint64_t id) {
      const auto photon = obdeect::ray_tracing::sample_emitter(emitter_, id, seed);
      return std::tuple{photon.ray, photon.time_ns, photon.weight};
    });
  }

private:
  void check(double disk_radius_m, double wavelength_nm) const {
    if (std::abs(obdeect::ray_tracing::norm(emitter_.axis) - 1.0) > 1e-9 ||
        std::abs(obdeect::ray_tracing::norm(emitter_.disk_normal) - 1.0) > 1e-9)
      throw nb::value_error("axis and disk_normal must be unit vectors");
    if (!(disk_radius_m > 0.0) || !(wavelength_nm > 0.0) || !(emitter_.disk_distance_m() > 0.0))
      throw nb::value_error(
          "disk radius and wavelength must be positive and the emitter off the disk plane");
  }

  static std::optional<obdeect::ray_tracing::AngularGrid>
  grid(const In1<double> &theta_x_deg, const In1<double> &theta_y_deg, const In2<double> &value) {
    if (value.shape(0) != theta_y_deg.shape(0) || value.shape(1) != theta_x_deg.shape(0))
      throw nb::value_error(
          "value needs one row per theta_y_deg entry and one column per theta_x_deg entry");
    const auto radians = [](const In1<double> &degrees) {
      std::vector<double> out(degrees.data(), degrees.data() + degrees.shape(0));
      for (double &v : out)
        v *= obdeect::stream::pi / 180.0;
      return out;
    };
    try {
      return obdeect::ray_tracing::AngularGrid(
          radians(theta_x_deg), radians(theta_y_deg),
          std::vector<double>(value.data(), value.data() + value.size()));
    } catch (const std::invalid_argument &error) {
      throw nb::value_error(error.what());
    }
  }

  static obdeect::ray_tracing::LinearDensity density(const In1<double> &x, const In1<double> &y) {
    if (x.shape(0) == 0 && y.shape(0) == 0)
      return {};
    try {
      return {{x.data(), x.data() + x.shape(0)}, {y.data(), y.data() + y.shape(0)}};
    } catch (const std::invalid_argument &error) {
      throw nb::value_error(error.what());
    }
  }

  obdeect::ray_tracing::Emitter emitter_;
};

// One request of trace_many: (Model, photons, apply_responses, direct, outputs,
// detected_only, classify_losses), where photons holds the contiguous arrays that
// Model.trace takes.
using ManyItem =
    std::tuple<Model *, nb::dict, bool, bool, std::optional<std::vector<std::string>>, bool, bool>;

nb::list trace_many(const std::vector<ManyItem> &items, std::uint64_t seed,
                    obdeect::ray_tracing::ThreadPool &pool) {
  struct Prepared {
    In3 position, direction;
    In1<double> wavelength_nm, time_ns, weight;
    In1<std::uint64_t> photon_id;
    Model::Columns columns;
    bool detected_only;
  };
  std::vector<Prepared> prepared;
  std::vector<obdeect::ray_tracing::BlockRequest> requests;
  prepared.reserve(items.size());
  for (const auto &[model, photon_dict, apply_responses, direct, outputs, detected_only,
                    classify_losses] : items) {
    const auto get = [&photon_dict](const char *name) { return photon_dict[name]; };
    Prepared p{nb::cast<In3>(get("position_m")),
               nb::cast<In3>(get("direction")),
               nb::cast<In1<double>>(get("wavelength_nm")),
               nb::cast<In1<double>>(get("time_ns")),
               nb::cast<In1<double>>(get("weight")),
               nb::cast<In1<std::uint64_t>>(get("photon_id")),
               {},
               detected_only};
    const obdeect::ray_tracing::PhotonBlock in =
        Model::photons(p.position, p.direction, p.wavelength_nm, p.time_ns, p.weight, p.photon_id);
    p.columns = Model::allocate(in.size, outputs, detected_only);
    requests.push_back({&model->optical_model(), in, p.columns.block, apply_responses, direct,
                        detected_only, classify_losses});
    prepared.push_back(std::move(p));
  }
  std::vector<std::size_t> rows;
  {
    nb::gil_scoped_release release;
    rows = obdeect::ray_tracing::trace_blocks(requests, seed, pool);
  }
  nb::list results;
  for (std::size_t i = 0; i < prepared.size(); ++i)
    results.append(Model::finish(prepared[i].columns, rows[i], prepared[i].detected_only));
  return results;
}

// Photon-stream tracing for the Python API: the code of obdeect-ray-tracing-trace-stream, on
// files. Models are the JSON texts of the optical models: one for every telescope (no id), or one
// for each telescope id. Streams are file paths.
std::tuple<std::uint64_t, std::uint64_t, std::uint64_t>
trace_stream_files(const std::string &input, const std::string &output,
                   const std::vector<std::tuple<std::optional<std::int64_t>, std::string>> &models,
                   std::uint64_t seed, unsigned threads,
                   const std::optional<std::vector<std::int64_t>> &telescopes,
                   const std::optional<std::tuple<double, double>> &pointing,
                   const std::string &telescope_transmission) {
  namespace rt = obdeect::ray_tracing;
  namespace sd = obdeect::ray_tracing::stream_trace_detail;
  if (threads > 256)
    throw nb::value_error("threads must lie in 0..256 (0 uses every core)");
  rt::StreamTraceSettings settings;
  settings.seed = seed;
  settings.threads = thread_count(threads);
  settings.version = obdeect::stream::cli::core_version();
  if (telescope_transmission == "full")
    settings.part = sd::TransmissionPart::full;
  else if (telescope_transmission == "angular")
    settings.part = sd::TransmissionPart::angular;
  else
    throw nb::value_error(
        ("telescope transmission must be full or angular: " + telescope_transmission).c_str());
  if (pointing) {
    const auto [zenith, azimuth] = *pointing;
    settings.pointing = std::pair{zenith, azimuth};
  }
  try {
    std::vector<rt::ModelSource> sources;
    for (const auto &[id, text] : models) {
      std::optional<std::uint32_t> telescope;
      if (id)
        telescope = rt::checked_telescope_id(*id);
      sources.push_back({telescope, text});
    }
    std::optional<std::set<std::uint32_t>> selected;
    if (telescopes) {
      std::set<std::uint32_t> ids;
      for (const std::int64_t id : *telescopes)
        ids.insert(rt::checked_telescope_id(id));
      if (ids.empty())
        throw rt::ModelError("give at least one telescope id");
      selected = std::move(ids);
    }
    auto run = rt::make_run_optics(sources, selected, settings.part, settings.version);
    settings.telescopes = run.telescopes;
    if (rt::same_file(input, output))
      throw rt::ModelError("input and output are the same file: " + output);
    std::ifstream in(input, std::ios::binary);
    if (!in)
      throw std::runtime_error("cannot open input stream: " + input);
    std::ofstream out(output, std::ios::binary);
    if (!out)
      throw std::runtime_error("cannot open output stream: " + output);
    rt::StreamTraceCounts counts;
    {
      nb::gil_scoped_release release;
      counts =
          rt::trace_stream(in, out, std::move(run.shared), std::move(run.per_telescope), settings);
      out.flush();
    }
    if (!out)
      throw std::runtime_error("write error on the output stream");
    return {counts.events, counts.photons_in, counts.photons_out};
  } catch (const rt::ModelError &error) {
    throw nb::value_error(error.what());
  }
}

// (upper, lower) input planes [m] of a ground-frame telescope pointing for an optical model text.
std::tuple<double, double> input_planes(const std::string &model_text, double zenith_deg,
                                        double azimuth_deg) {
  namespace sd = obdeect::ray_tracing::stream_trace_detail;
  try {
    const auto model = sd::load_stream_model(model_text);
    const auto planes = sd::ground_input_planes(*model, zenith_deg, azimuth_deg);
    return {planes.upper, planes.lower};
  } catch (const obdeect::ray_tracing::ModelError &error) {
    throw nb::value_error(error.what());
  }
}

nb::object ground_rotation(double zenith_deg, double azimuth_deg) {
  const auto rotation = obdeect::ray_tracing::stream_trace_detail::ground_to_telescope_rotation(
      zenith_deg, azimuth_deg);
  nb::object out = owned_array<double>(3, 3);
  std::copy(rotation.begin(), rotation.end(), data_of<double>(out));
  return out;
}

// Camera frame of telescope-frame photons (rows of position [m] and direction), the function
// trace-stream uses (stream_trace_detail::to_camera_frame). Returns (position, direction).
nb::tuple camera_frame(In3 position, In3 direction, double vertex_z) {
  if (position.shape(0) != direction.shape(0))
    throw nb::value_error("position_m and direction need the same number of rows");
  const std::size_t rows = position.shape(0);
  nb::object out_position = owned_array<double>(rows, 3);
  nb::object out_direction = owned_array<double>(rows, 3);
  double *out_p = data_of<double>(out_position);
  double *out_d = data_of<double>(out_direction);
  const double *in_p = position.data();
  const double *in_d = direction.data();
  for (std::size_t i = 0; i < rows; ++i) {
    const auto photon = obdeect::ray_tracing::stream_trace_detail::to_camera_frame(
        {in_p[3 * i], in_p[3 * i + 1], in_p[3 * i + 2]},
        {in_d[3 * i], in_d[3 * i + 1], in_d[3 * i + 2]}, vertex_z);
    std::copy(photon.position.begin(), photon.position.end(), out_p + 3 * i);
    std::copy(photon.direction.begin(), photon.direction.end(), out_d + 3 * i);
  }
  return nb::make_tuple(out_position, out_direction);
}

} // namespace

NB_MODULE(_core, module) {
  module.doc() = "obdeect ray tracing native optical transport";
  nb::class_<obdeect::ray_tracing::ThreadPool>(module, "ThreadPool")
      .def(
          "__init__",
          [](obdeect::ray_tracing::ThreadPool *self, unsigned threads) {
            new (self) obdeect::ray_tracing::ThreadPool(thread_count(threads));
          },
          "threads"_a = 0U)
      .def_prop_ro("size", &obdeect::ray_tracing::ThreadPool::size);
  nb::class_<Model>(module, "Model")
      .def(nb::init<const std::string &>(), "json"_a)
      .def(nb::init<nb::dict>(), "document"_a)
      .def("trace", &Model::trace, "position_m"_a, "direction"_a, "wavelength_nm"_a, "time_ns"_a,
           "weight"_a, "photon_id"_a, nb::kw_only(), "seed"_a, "apply_responses"_a = true,
           "threads"_a = 0U, "direct"_a = false, "outputs"_a = nb::none(),
           "detected_only"_a = false, "classify_losses"_a = true, "pool"_a = nb::none())
      .def("trace_bunches", &Model::trace_bunches, "x"_a, "y"_a, "cx"_a, "cy"_a, "time_ns"_a,
           "zem"_a, "size"_a, "wavelength_nm"_a, "bunch_id"_a, "rotation"_a, "offset_m"_a,
           "length_unit_m"_a, "plane_z"_a, nb::kw_only(), "seed"_a, "event"_a = 0,
           "telescope"_a = 0, "acceptance"_a = nb::none(), "wavelength_density"_a = nb::none(),
           "wavelength_law"_a = nb::none(), "unweighting"_a = true, "classify_losses"_a = true,
           "normalise_transmission"_a = false, "cz"_a = nb::none(), "lower_plane_z"_a = nb::none(),
           "z"_a = nb::none(), "path"_a = nb::none(), "direct"_a = false, "pool"_a)
      .def("obscurer_crossings", &Model::obscurer_crossings, "start"_a, "end"_a, "leg"_a)
      .def("mirrors_support", &Model::mirrors_support, "direction"_a)
      .def("optics_bottoms", &Model::optics_bottoms, "normal"_a)
      .def("incoming_top", &Model::incoming_top)
      .def("check_input_plane", &Model::check_input_plane, "rotation"_a, "offset_m"_a, "plane_z"_a,
           "length_unit_m"_a, "lower"_a);
  module.def("trace_many", &trace_many, "items"_a, nb::kw_only(), "seed"_a, "pool"_a);
  module.def("trace_stream", &trace_stream_files, "input"_a, "output"_a, "models"_a, nb::kw_only(),
             "seed"_a, "threads"_a = 0U, "telescopes"_a = nb::none(), "pointing"_a = nb::none(),
             "telescope_transmission"_a = std::string("full"));
  namespace sd = obdeect::ray_tracing::stream_trace_detail;
  module.def(
      "circumradius",
      [](const std::string &aperture, double diameter_m) {
        return guarded([&] { return sd::circumradius(aperture, diameter_m); });
      },
      "aperture"_a, "diameter_m"_a);
  module.def(
      "obscurer_top_z",
      [](nb::dict obscurer) {
        return guarded([&] { return sd::obscurer_top_z(python_value(obscurer)); });
      },
      "obscurer"_a);
  module.def(
      "obscurer_support",
      [](nb::dict obscurer, In1<double> direction) {
        return guarded(
            [&] { return sd::obscurer_support(python_value(obscurer), direction_of(direction)); });
      },
      "obscurer"_a, "direction"_a);
  module.def(
      "asphere_support",
      [](nb::dict asphere, In1<double> direction, bool margin) {
        return guarded([&] {
          return sd::asphere_support(python_value(asphere), direction_of(direction), margin);
        });
      },
      "asphere"_a, "direction"_a, nb::kw_only(), "margin"_a = true);
  module.def(
      "mirror_support",
      [](nb::dict mirror, In1<double> direction, bool margin) {
        return guarded([&] {
          return sd::aligned_mirror_support(python_value(mirror), direction_of(direction), margin);
        });
      },
      "mirror"_a, "direction"_a, nb::kw_only(), "margin"_a = true);
  module.def(
      "optics_top_z",
      [](nb::dict optics, bool margin) {
        return guarded([&] { return sd::optics_top_z(python_value(optics), margin); });
      },
      "optics"_a, nb::kw_only(), "margin"_a = true);
  module.def("input_planes", &input_planes, "model"_a, "zenith_deg"_a, "azimuth_deg"_a);
  module.def("ground_to_telescope_rotation", &ground_rotation, "zenith_deg"_a, "azimuth_deg"_a);
  module.def("camera_frame", &camera_frame, "position_m"_a, "direction"_a, nb::kw_only(),
             "vertex_z_m"_a = 0.0);
  nb::class_<Emitter>(module, "Emitter")
      .def(nb::init<In1<double>, In1<double>, In1<double>, In1<double>, In1<double>, In1<double>,
                    In1<double>, In1<double>, double, double>(),
           "position_m"_a, "axis"_a, "intensity_u"_a, "intensity"_a, "pulse_time_ns"_a, "pulse"_a,
           "disk_centre_m"_a, "disk_normal"_a, "disk_radius_m"_a, "wavelength_nm"_a)
      .def(nb::init<In1<double>, In1<double>, In1<double>, In1<double>, In2<double>, In1<double>,
                    In1<double>, In1<double>, In1<double>, double, double>(),
           "position_m"_a, "axis"_a, "theta_x_deg"_a, "theta_y_deg"_a, "value"_a, "pulse_time_ns"_a,
           "pulse"_a, "disk_centre_m"_a, "disk_normal"_a, "disk_radius_m"_a, "wavelength_nm"_a)
      .def("candidates_per_photon", &Emitter::candidates_per_photon)
      .def("candidate_count", &Emitter::candidate_count, "emitted"_a, "first_id"_a, "seed"_a)
      .def("sample", &Emitter::sample, "first_id"_a, "count"_a, "seed"_a);
  module.def("sample_spectrum", &sample_spectrum, "wavelength_nm"_a, "density"_a, "first_id"_a,
             "count"_a, "seed"_a);
  module.def("sample_source", &sample_source, "towards_source"_a, "distance_m"_a, "disk_radius_m"_a,
             "disk_z_m"_a, "start_z_m"_a, "wavelength_nm"_a, "propagation_group_index"_a,
             "first_id"_a, "count"_a, "seed"_a);
  nb::list names;
  for (std::size_t i = 0; i < obdeect::ray_tracing::kStatusCount; ++i)
    names.append(nb::str(
        std::string(obdeect::ray_tracing::to_string(static_cast<obdeect::ray_tracing::Status>(i)))
            .c_str()));
  module.attr("STATUS_NAMES") = nb::tuple(names);
  module.attr("MODEL_SCHEMA") = std::string(obdeect::ray_tracing::kModelSchema);
}
