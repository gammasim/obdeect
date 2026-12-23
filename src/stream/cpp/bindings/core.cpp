// Python.h must precede all standard headers (it sets feature-test macros such as
// _POSIX_C_SOURCE), so the nanobind headers come first.
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

#include "obdeect/stream/file_output.hpp"
#include "obdeect/stream/format.hpp"
#include "obdeect/stream/interop/grisu.hpp"
#include "obdeect/stream/photons.hpp"
#include "obdeect/stream/simtel.hpp"
#include "obdeect/stream/stdin_buffer.hpp"
#include "obdeect/stream/stream.hpp"
#include "obdeect/stream/unit_photons.hpp"
#include "obdeect/stream/version.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <memory>
#include <mutex>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <type_traits>
#include <variant>
#include <vector>

namespace nb = nanobind;

namespace {

// Copies n values into a new numpy array that owns its memory.
template <class T> nb::object to_numpy(const T *data, std::size_t n) {
  auto *owned = new T[n];
  if (n > 0) {
    std::memcpy(owned, data, n * sizeof(T));
  }
  nb::capsule owner(owned, [](void *p) noexcept { delete[] static_cast<T *>(p); });
  return nb::cast(nb::ndarray<nb::numpy, T, nb::ndim<1>>(owned, {n}, owner));
}

// Moves a column into a new numpy array (no copy): the array owns the vector.
nb::object to_numpy(std::vector<float> &&values) {
  auto *owned = new std::vector<float>(std::move(values));
  nb::capsule owner(owned, [](void *p) noexcept { delete static_cast<std::vector<float> *>(p); });
  return nb::cast(
      nb::ndarray<nb::numpy, float, nb::ndim<1>>(owned->data(), {owned->size()}, owner));
}

struct MetadataValueToPy {
  nb::object operator()(std::int64_t v) const { return nb::int_(v); }
  nb::object operator()(double v) const { return nb::float_(v); }
  nb::object operator()(const std::string &v) const { return nb::str(v.c_str(), v.size()); }
  nb::object operator()(const std::vector<double> &v) const { return to_numpy(v.data(), v.size()); }
};

nb::dict metadata_to_dict(const obdeect::stream::Metadata &metadata) {
  nb::dict out;
  for (const auto &[key, value] : metadata) {
    out[nb::str(key.c_str(), key.size())] = std::visit(MetadataValueToPy{}, value);
  }
  return out;
}

// Python values: bool/int -> int, float -> float, str -> str, list/tuple -> float array.
obdeect::stream::Metadata dict_to_metadata(const nb::dict &dict) {
  obdeect::stream::Metadata metadata;
  for (auto item : dict) {
    const auto key = nb::cast<std::string>(item.first);
    const nb::handle value = item.second;
    if (nb::isinstance<nb::int_>(value)) {
      metadata[key] = nb::cast<std::int64_t>(value);
    } else if (nb::isinstance<nb::float_>(value)) {
      metadata[key] = nb::cast<double>(value);
    } else if (nb::isinstance<nb::str>(value)) {
      metadata[key] = nb::cast<std::string>(value);
    } else if (nb::isinstance<nb::list>(value) || nb::isinstance<nb::tuple>(value)) {
      metadata[key] = nb::cast<std::vector<double>>(value);
    } else {
      throw nb::type_error(("unsupported metadata value for key '" + key + "'").c_str());
    }
  }
  return metadata;
}

std::optional<obdeect::stream::Column> column_from_name(const std::string &name) {
  for (std::uint32_t i = 0; i < obdeect::stream::n_columns; ++i) {
    const auto column = static_cast<obdeect::stream::Column>(i);
    if (name == obdeect::stream::column_name(column)) {
      return column;
    }
  }
  return std::nullopt;
}

obdeect::stream::RecordType metadata_type_from_name(const std::string &name) {
  using obdeect::stream::RecordType;
  for (const auto type :
       {RecordType::run, RecordType::event, RecordType::telescope, RecordType::telescope_end,
        RecordType::event_end, RecordType::run_end, RecordType::efficiency_status}) {
    if (name == obdeect::stream::record_name(type)) {
      return type;
    }
  }
  throw nb::value_error(("not a metadata record type: '" + name + "'").c_str());
}

// Input path or "-" (stdin) as a stream: the file in binary mode, or the buffered stdin.
class InputStream {
public:
  explicit InputStream(const std::string &path) {
    if (path == "-") {
      stream_ = &stdin_;
      return;
    }
    file_.open(path, std::ios::binary);
    if (!file_) {
      throw nb::value_error(("cannot open " + path).c_str());
    }
    stream_ = &file_;
  }
  std::istream &get() { return *stream_; }

private:
  obdeect::stream::StdinBuffer stdin_buffer_;
  std::istream stdin_{&stdin_buffer_};
  std::ifstream file_;
  std::istream *stream_{nullptr};
};

// Reads records of a stream file (or "-" for stdin) one call at a time.
class PyReader {
public:
  PyReader(const std::string &path,
           const std::optional<std::vector<std::uint32_t>> &photon_telescopes)
      : input_(std::make_unique<InputStream>(path)) {
    reader_ = std::make_unique<obdeect::stream::Reader>(input_->get());
    if (photon_telescopes) {
      reader_->keep_photons_of(*photon_telescopes);
    }
  }

  nb::dict next() {
    const auto lock = lock_without_gil();
    if (!reader_) {
      throw nb::value_error("obdeect stream: reader is closed");
    }
    bool more = false;
    {
      // The native reader touches no Python object, so the GIL is not needed while it reads.
      nb::gil_scoped_release release;
      more = reader_->next(record_);
    }
    if (!more) {
      reader_->require_complete();
      throw nb::stop_iteration();
    }
    nb::dict out;
    const obdeect::stream::RecordType type = record_.type;
    out["type"] = nb::str(obdeect::stream::record_name(type));
    switch (type) {
    case obdeect::stream::RecordType::photons: {
      auto &chunk = record_.chunk;
      out["telescope_id"] = nb::int_(chunk.telescope_id);
      out["frame"] = nb::int_(static_cast<std::uint32_t>(chunk.frame));
      out["first_index"] = nb::int_(chunk.first_index);
      out["rows"] = nb::int_(chunk.rows());
      const std::uint32_t mask = chunk.mask();
      nb::dict columns;
      for (std::uint32_t i = 0; i < obdeect::stream::n_columns; ++i) {
        if (mask & (1U << i)) {
          const auto column = static_cast<obdeect::stream::Column>(i);
          // The record is decoded again by the next call, so its columns can be moved out.
          columns[obdeect::stream::column_name(column)] = to_numpy(std::move(chunk.columns[i]));
        }
      }
      out["columns"] = columns;
      break;
    }
    case obdeect::stream::RecordType::blob:
      out["eventio_type"] = nb::int_(record_.blob_eventio_type);
      out["eventio_id"] = nb::int_(record_.blob_eventio_id);
      out["data"] =
          nb::bytes(reinterpret_cast<const char *>(record_.blob.data()), record_.blob.size());
      break;
    default:
      out["metadata"] = metadata_to_dict(record_.metadata);
      break;
    }
    return out;
  }

  // Releases the file. Further calls to next() raise ValueError. Waits for a next() running in
  // another thread.
  void close() {
    const auto lock = lock_without_gil();
    reader_.reset();
    input_.reset();
  }

private:
  // Takes the reader lock without holding the GIL: next() keeps the lock while it releases the GIL
  // to read, so a thread that waits for the lock while holding the GIL would deadlock it.
  [[nodiscard]] std::unique_lock<std::mutex> lock_without_gil() {
    nb::gil_scoped_release release;
    return std::unique_lock<std::mutex>(mutex_);
  }

  std::mutex mutex_; // serialises next() and close(); guards reader_, input_ and record_
  // The input is declared first, so the reader (which refers to it) is destroyed first.
  std::unique_ptr<InputStream> input_;
  std::unique_ptr<obdeect::stream::Reader> reader_;
  obdeect::stream::Record record_;
};

class PyWriter {
public:
  PyWriter(const std::string &path, const std::string &producer) {
    file_ = std::make_unique<std::ofstream>(path, std::ios::binary);
    if (!*file_) {
      throw std::runtime_error("cannot open " + path + " for writing");
    }
    writer_ = std::make_unique<obdeect::stream::Writer>(*file_, producer);
  }

  void write(const std::string &record_type, const nb::dict &metadata) {
    ensure_open();
    writer_->write_metadata(metadata_type_from_name(record_type), dict_to_metadata(metadata));
  }

  void write_photons(std::uint32_t telescope_id, std::uint32_t frame, std::uint64_t first_index,
                     const nb::dict &columns) {
    ensure_open();
    using Array = nb::ndarray<const float, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
    obdeect::stream::PhotonChunk chunk;
    if (frame > static_cast<std::uint32_t>(obdeect::stream::Frame::camera)) {
      throw nb::value_error("frame must be 0 (sky), 1 (ground), 2 (telescope) or 3 (camera)");
    }
    chunk.telescope_id = telescope_id;
    chunk.frame = static_cast<obdeect::stream::Frame>(frame);
    chunk.first_index = first_index;

    std::vector<std::pair<obdeect::stream::Column, Array>> items;
    std::size_t rows = 0;
    for (auto item : columns) {
      const auto name = nb::cast<std::string>(item.first);
      const auto column = column_from_name(name);
      if (!column) {
        throw nb::value_error(("unknown photon column '" + name + "'").c_str());
      }
      Array array;
      if (!nb::try_cast(nb::handle(item.second), array, false)) {
        throw nb::type_error(
            ("column '" + name + "' must be a 1-D C-contiguous numpy array of float32").c_str());
      }
      if (items.empty()) {
        rows = array.shape(0);
      } else if (array.shape(0) != rows) {
        throw nb::value_error("photon columns differ in length");
      }
      items.emplace_back(*column, array);
    }
    // Sets the row count and copies each column once (no zero fill). A chunk with no rows has no
    // columns, so the mask follows from the columns that were given.
    chunk.resize(rows, 0);
    for (const auto &[column, array] : items) {
      chunk[column].assign(array.data(), array.data() + rows);
    }
    writer_->write_chunk(chunk);
  }

  void write_blob(std::uint32_t eventio_type, std::uint32_t eventio_id, const nb::bytes &data) {
    ensure_open();
    const auto *begin = reinterpret_cast<const std::uint8_t *>(data.c_str());
    writer_->write_blob(eventio_type, eventio_id,
                        std::vector<std::uint8_t>(begin, begin + data.size()));
  }

  void close() {
    if (aborted_) {
      throw std::runtime_error("obdeect stream: writer is closed");
    }
    if (closed_) {
      return;
    }
    ensure_open();
    writer_->finish();
    if (file_->is_open()) {
      file_->close();
      if (file_->fail()) {
        throw std::runtime_error(
            "obdeect stream: writing the photon stream failed (e.g. disk full)");
      }
    }
    closed_ = true;
  }

  // Closes the file without writing stream_end, so a failed run stays an invalid stream.
  void abort() {
    aborted_ = true;
    closed_ = true;
    if (file_->is_open()) {
      file_->close();
    }
  }

private:
  void ensure_open() const {
    if (aborted_ || !file_->is_open()) {
      throw std::runtime_error("obdeect stream: writer is closed");
    }
  }

  bool aborted_{false};
  bool closed_{false};
  std::unique_ptr<std::ofstream> file_;
  std::unique_ptr<obdeect::stream::Writer> writer_;
};

std::string producer_name(const char *tool = "obdeect stream from-corsika") {
  return std::string(tool) + " " + std::to_string(obdeect::stream::version_major) + "." +
         std::to_string(obdeect::stream::version_minor) + "." +
         std::to_string(obdeect::stream::version_patch);
}

// Runs one conversion from the stream or EventIO file `input` ("-" is standard input) to the file
// `output`: refuses the same file for both, opens the input before the output (a missing input
// leaves the output alone) and publishes the output only when `convert(std::istream &,
// std::ostream &)` succeeded. Runs without the GIL: `convert` must not touch Python objects, and
// it must not throw Python exceptions that need the GIL to be created (nb::value_error is fine).
template <class Convert>
auto convert_file(const std::string &input, const std::string &output, Convert &&convert) {
  obdeect::stream::reject_same_file(input, output);
  InputStream in{input};
  obdeect::stream::FileOutput out{output};
  if constexpr (std::is_void_v<decltype(convert(in.get(), out.stream()))>) {
    convert(in.get(), out.stream());
    out.commit();
  } else {
    auto result = convert(in.get(), out.stream());
    out.commit();
    return result;
  }
}

using CameraEntries = std::vector<std::tuple<std::uint32_t, int, double>>;

} // namespace

NB_MODULE(_core, module) {
  module.doc() = "obdeect stream native core";
  module.def("core_version", [] {
    return std::make_tuple(obdeect::stream::version_major, obdeect::stream::version_minor,
                           obdeect::stream::version_patch);
  });
  module.def("column_names", [] {
    std::vector<std::string> names;
    for (std::uint32_t i = 0; i < obdeect::stream::n_columns; ++i) {
      names.emplace_back(obdeect::stream::column_name(static_cast<obdeect::stream::Column>(i)));
    }
    return names;
  });
  module.def("metadata_record_names", [] {
    std::vector<std::string> names;
    for (const auto type :
         {obdeect::stream::RecordType::run, obdeect::stream::RecordType::event,
          obdeect::stream::RecordType::telescope, obdeect::stream::RecordType::telescope_end,
          obdeect::stream::RecordType::event_end, obdeect::stream::RecordType::run_end,
          obdeect::stream::RecordType::efficiency_status}) {
      names.emplace_back(obdeect::stream::record_name(type));
    }
    return names;
  });
  module.attr("format_major") = obdeect::stream::format_major;
  module.attr("format_minor") = obdeect::stream::format_minor;
  module.attr("max_chunk_rows") = obdeect::stream::max_chunk_rows;
  module.attr("frame_ids") = [] {
    const std::array<std::pair<const char *, obdeect::stream::Frame>, 4> frames{{
        {"sky", obdeect::stream::Frame::sky},
        {"ground", obdeect::stream::Frame::ground},
        {"telescope", obdeect::stream::Frame::telescope},
        {"camera", obdeect::stream::Frame::camera},
    }};
    nb::dict out;
    for (const auto &[name, frame] : frames) {
      out[name] = static_cast<std::uint32_t>(frame);
    }
    return out;
  }();

  module.def(
      "corsika_to_stream",
      [](const std::string &input, const std::string &output) {
        convert_file(input, output, [](std::istream &in, std::ostream &out) {
          obdeect::stream::corsika_to_stream(in, out, producer_name());
        });
      },
      nb::arg("input_path"), nb::arg("output_path"), nb::call_guard<nb::gil_scoped_release>());
  module.def(
      "stream_to_simtel",
      [](const std::string &input, const std::string &output, const CameraEntries &camera,
         const std::vector<std::string> &allow_pending, const std::vector<std::string> &scaled,
         const std::vector<std::string> &unity, std::optional<int> bypass_optics) {
        obdeect::stream::CameraMap map;
        for (const auto &[id, mirror_class, rotation] : camera) {
          static_cast<void>(obdeect::stream::bypass_optics_level(mirror_class)); // validates
          if (!map.emplace(id, obdeect::stream::CameraTelescope{mirror_class, rotation}).second) {
            throw nb::value_error(("telescope " + std::to_string(id) + " listed twice").c_str());
          }
        }
        obdeect::stream::SimtelOptions options;
        options.camera = std::move(map);
        options.allow_pending = std::set<std::string>(allow_pending.begin(), allow_pending.end());
        options.scaled = std::set<std::string>(scaled.begin(), scaled.end());
        options.unity = std::set<std::string>(unity.begin(), unity.end());
        options.bypass_optics = bypass_optics;
        convert_file(input, output, [&options](std::istream &in, std::ostream &out) {
          obdeect::stream::stream_to_simtel(in, out, std::move(options));
        });
      },
      nb::arg("input_path"), nb::arg("output_path"), nb::arg("camera"), nb::arg("allow_pending"),
      nb::arg("scaled_factors"), nb::arg("unity_factors"), nb::arg("bypass_optics").none(),
      nb::call_guard<nb::gil_scoped_release>());
  module.def(
      "stream_to_grisu",
      [](const std::string &input, const std::string &output, const std::string &telescope_config,
         std::optional<double> qe, bool expand_bunches, bool event_details,
         std::optional<std::int64_t> primary_id, std::optional<double> energy_gev,
         std::optional<double> telescope_zenith_deg, std::optional<double> telescope_azimuth_deg,
         std::optional<double> first_interaction_m) {
        obdeect::stream::GrisuOptions options;
        options.qe = qe;
        options.primary_id = primary_id;
        options.energy_gev = energy_gev;
        options.telescope_zenith_deg = telescope_zenith_deg;
        options.telescope_azimuth_deg = telescope_azimuth_deg;
        options.first_interaction_m = first_interaction_m;
        options.expand_bunches = expand_bunches;
        options.event_details = event_details;
        options.producer = producer_name("obdeect stream to-grisu");
        if (!telescope_config.empty()) {
          std::ifstream config(telescope_config);
          if (!config) {
            throw nb::value_error(("cannot open " + telescope_config).c_str());
          }
          options.telescopes = obdeect::stream::read_tlloc(config);
        }
        std::ostringstream warnings;
        options.warnings = &warnings;
        convert_file(input, output, [&options](std::istream &in, std::ostream &out) {
          obdeect::stream::stream_to_grisu(in, out, std::move(options));
        });
        return warnings.str();
      },
      nb::arg("input_path"), nb::arg("output_path"), nb::arg("telescope_config"),
      nb::arg("qe").none(), nb::arg("expand_bunches"), nb::arg("event_details"),
      nb::arg("primary_id").none(), nb::arg("energy_gev").none(),
      nb::arg("telescope_zenith_deg").none(), nb::arg("telescope_azimuth_deg").none(),
      nb::arg("first_interaction_m").none(), nb::call_guard<nb::gil_scoped_release>());
  module.def(
      "stream_to_unit_photons",
      [](const std::string &input, const std::string &output, double keep,
         std::optional<double> fov_radius_deg, std::optional<double> telescope_zenith_deg,
         std::optional<double> telescope_azimuth_deg, std::uint64_t seed, double max_photons) {
        obdeect::stream::UnitPhotonOptions options;
        options.keep = keep;
        options.fov_radius_deg = fov_radius_deg;
        options.telescope_zenith_deg = telescope_zenith_deg;
        options.telescope_azimuth_deg = telescope_azimuth_deg;
        options.seed = seed;
        options.max_photons = max_photons;
        options.producer = producer_name("obdeect stream to-photons");
        const double n =
            convert_file(input, output, [&options](std::istream &in, std::ostream &out) {
              return obdeect::stream::stream_to_unit_photons(in, out, std::move(options));
            });
        return static_cast<std::uint64_t>(n);
      },
      nb::arg("input_path"), nb::arg("output_path"), nb::arg("keep"),
      nb::arg("fov_radius_deg").none(), nb::arg("telescope_zenith_deg").none(),
      nb::arg("telescope_azimuth_deg").none(), nb::arg("seed"), nb::arg("max_photons"),
      nb::call_guard<nb::gil_scoped_release>());
  module.def(
      "reject_same_file",
      [](const std::string &input, const std::string &output) {
        obdeect::stream::reject_same_file(input, output);
      },
      nb::arg("input_path"), nb::arg("output_path"));
  module.def(
      "parse_camera_map",
      [](const std::string &text) {
        std::istringstream in(text);
        CameraEntries entries;
        for (const auto &[id, telescope] : obdeect::stream::read_camera_map(in)) {
          entries.emplace_back(id, telescope.mirror_class, telescope.rotation_deg);
        }
        return entries;
      },
      nb::arg("text"));

  nb::class_<PyReader>(module, "Reader")
      .def(nb::init<const std::string &, const std::optional<std::vector<std::uint32_t>> &>(),
           nb::arg("path"), nb::arg("photon_telescopes") = nb::none())
      .def("__iter__", [](nb::object self) { return self; })
      .def("__next__", &PyReader::next)
      .def("close", &PyReader::close);

  nb::class_<PyWriter>(module, "Writer")
      .def(nb::init<const std::string &, const std::string &>(), nb::arg("path"),
           nb::arg("producer"))
      .def("write", &PyWriter::write, nb::arg("record_type"), nb::arg("metadata"))
      .def("write_photons", &PyWriter::write_photons, nb::arg("telescope_id"), nb::arg("frame"),
           nb::arg("first_index"), nb::arg("columns"))
      .def("write_blob", &PyWriter::write_blob, nb::arg("eventio_type"), nb::arg("eventio_id"),
           nb::arg("data"))
      .def("close", &PyWriter::close)
      .def("abort", &PyWriter::abort);
}
