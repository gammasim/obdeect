#pragma once

// Header-only writer for NumPy .npz archives, for standalone C++ tools that must write the
// arrays of the Python writer (np.savez_compressed in obdeect/camera/cli.py) without Python.
//
// Layout: a ZIP archive with one member "<name>.npy" per array, in the order added. Members are
// STORED (no compression), names are UTF-8 (general purpose flag 0x0800), the DOS time stamp is
// fixed at 1980-01-01 00:00, so the output is a pure function of its inputs. Each member is a
// NumPy format 1.0 .npy file: magic, a header dict padded with spaces and ending in '\n' so
// that the header block is a multiple of 64 bytes, then the data in C order, little-endian.
//
// ZIP64 (ZIP64 extra fields, the zip64 end of central directory record and its locator) is
// written only where the classic fields cannot hold the value: a member or a local header offset
// of at least 0xFFFFFFFF bytes, a central directory of at least 0xFFFFFFFF bytes or offset, or
// 0xFFFF or more members. Archives without these limits are classic ZIP files.
//
// Use: construct a Writer, add the arrays and scalars, then call finish(). Without finish() the
// file has no central directory and is not a valid archive. Each add() writes its member at
// once (the data is read in two passes, one for the CRC-32 and one for the output, in blocks
// of at most 64 KiB), so the archive is never held in memory.
//
// Types: bool is stored as '|b1' (one byte, 0 or 1); std::uint8_t as '|u1'; std::uint16_t as
// '<u2'; std::uint32_t as '<u4'; std::int64_t as '<i8'; std::uint64_t as '<u8'; float as '<f4';
// double as '<f8'. A std::string_view is a scalar unicode string stored as '<U<n>' (n code
// points, UTF-32LE, at least one), like numpy.array("text"); its input must be valid UTF-8.
// Scalars are 0-d arrays (shape ()).
//
// Errors: std::invalid_argument for bad arguments (shape not matching the data, an empty or
// duplicate name, a name too long for ZIP, bad UTF-8, a .npy header too long for version 1.0);
// std::logic_error for add() after finish(); std::runtime_error for I/O failures.

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <unordered_set>
#include <utility>
#include <vector>

namespace obdeect::camera::npz {

static_assert(std::numeric_limits<float>::is_iec559 && std::numeric_limits<double>::is_iec559,
              "npz: IEEE 754 floating point is required");

namespace detail {

// CRC-32 (IEEE 802.3, reflected polynomial 0xEDB88320), table driven.
constexpr std::array<std::uint32_t, 256> make_crc_table() {
  std::array<std::uint32_t, 256> table{};
  for (std::uint32_t i = 0; i < 256; ++i) {
    std::uint32_t c = i;
    for (int k = 0; k < 8; ++k) {
      c = (c & 1u) ? 0xEDB88320u ^ (c >> 1) : c >> 1;
    }
    table[i] = c;
  }
  return table;
}

inline constexpr std::array<std::uint32_t, 256> crc_table = make_crc_table();

inline std::uint32_t crc32_update(std::uint32_t crc, const unsigned char *data, std::size_t size) {
  crc = ~crc;
  for (std::size_t i = 0; i < size; ++i) {
    crc = crc_table[(crc ^ data[i]) & 0xFFu] ^ (crc >> 8);
  }
  return ~crc;
}

// Element type to .npy descriptor. Only the listed types are defined.
template <class T> struct NpyDtype;
template <> struct NpyDtype<bool> {
  static constexpr std::string_view descr = "|b1";
};
template <> struct NpyDtype<std::uint8_t> {
  static constexpr std::string_view descr = "|u1";
};
template <> struct NpyDtype<std::uint16_t> {
  static constexpr std::string_view descr = "<u2";
};
template <> struct NpyDtype<std::uint32_t> {
  static constexpr std::string_view descr = "<u4";
};
template <> struct NpyDtype<std::int64_t> {
  static constexpr std::string_view descr = "<i8";
};
template <> struct NpyDtype<std::uint64_t> {
  static constexpr std::string_view descr = "<u8";
};
template <> struct NpyDtype<float> {
  static constexpr std::string_view descr = "<f4";
};
template <> struct NpyDtype<double> {
  static constexpr std::string_view descr = "<f8";
};

template <std::size_t Size> struct UnsignedOfSize;
template <> struct UnsignedOfSize<1> {
  using type = std::uint8_t;
};
template <> struct UnsignedOfSize<2> {
  using type = std::uint16_t;
};
template <> struct UnsignedOfSize<4> {
  using type = std::uint32_t;
};
template <> struct UnsignedOfSize<8> {
  using type = std::uint64_t;
};

// Bit pattern of a value of T (bool, integers and IEEE floats).
template <class T> using bits_t = typename UnsignedOfSize<sizeof(T)>::type;

// Writes n elements of data, from index first, as little-endian bytes to out.
template <class T>
void encode_le(std::span<const T> data, std::uint64_t first, std::uint64_t n, unsigned char *out) {
  using Bits = bits_t<T>;
  for (std::uint64_t i = 0; i < n; ++i) {
    const Bits bits = std::bit_cast<Bits>(data[first + i]);
    for (std::size_t b = 0; b < sizeof(Bits); ++b) {
      out[i * sizeof(Bits) + b] = static_cast<unsigned char>((bits >> (8 * b)) & 0xFFu);
    }
  }
}

// Python repr of a shape tuple: (), (5,), (3, 4).
inline std::string shape_repr(const std::vector<std::size_t> &shape) {
  std::string text = "(";
  for (std::size_t i = 0; i < shape.size(); ++i) {
    if (i > 0) {
      text += ", ";
    }
    text += std::to_string(shape[i]);
  }
  if (shape.size() == 1) {
    text += ",";
  }
  return text + ")";
}

// The complete .npy header (magic, version 1.0, length, dict padded to a multiple of 64 bytes).
inline std::string npy_header(std::string_view descr, const std::string &shape_text) {
  std::string dict = "{'descr': '" + std::string(descr) +
                     "', 'fortran_order': False, 'shape': " + shape_text + ", }";
  // 10 bytes of prefix, then the dict and the final newline, padded to a multiple of 64.
  const std::size_t unpadded = 10 + dict.size() + 1;
  dict.append((64 - unpadded % 64) % 64, ' ');
  dict.push_back('\n');
  if (dict.size() > 0xFFFF) {
    throw std::invalid_argument("npz: array header too long for .npy format version 1.0");
  }
  std::string out("\x93NUMPY\x01\x00", 8);
  out.push_back(static_cast<char>(dict.size() & 0xFFu));
  out.push_back(static_cast<char>((dict.size() >> 8) & 0xFFu));
  return out + dict;
}

// Code points of a UTF-8 text; throws std::invalid_argument for invalid UTF-8.
inline std::vector<std::uint32_t> utf8_code_points(std::string_view text) {
  std::vector<std::uint32_t> out;
  std::size_t i = 0;
  while (i < text.size()) {
    const auto lead = static_cast<unsigned char>(text[i]);
    if (lead < 0x80) {
      out.push_back(lead);
      ++i;
      continue;
    }
    std::uint32_t cp = 0;
    std::size_t extra = 0;
    std::uint32_t minimum = 0;
    if ((lead & 0xE0u) == 0xC0u) {
      cp = lead & 0x1Fu;
      extra = 1;
      minimum = 0x80;
    } else if ((lead & 0xF0u) == 0xE0u) {
      cp = lead & 0x0Fu;
      extra = 2;
      minimum = 0x800;
    } else if ((lead & 0xF8u) == 0xF0u) {
      cp = lead & 0x07u;
      extra = 3;
      minimum = 0x10000;
    } else {
      throw std::invalid_argument("npz: text is not valid UTF-8");
    }
    if (i + extra >= text.size()) {
      throw std::invalid_argument("npz: text is not valid UTF-8");
    }
    for (std::size_t k = 1; k <= extra; ++k) {
      const auto next = static_cast<unsigned char>(text[i + k]);
      if ((next & 0xC0u) != 0x80u) {
        throw std::invalid_argument("npz: text is not valid UTF-8");
      }
      cp = (cp << 6) | (next & 0x3Fu);
    }
    if (cp < minimum || cp > 0x10FFFFu || (cp >= 0xD800u && cp <= 0xDFFFu)) {
      throw std::invalid_argument("npz: text is not valid UTF-8");
    }
    out.push_back(cp);
    i += extra + 1;
  }
  return out;
}

inline void put_le(std::vector<unsigned char> &out, std::uint64_t value, std::size_t bytes) {
  for (std::size_t i = 0; i < bytes; ++i) {
    out.push_back(static_cast<unsigned char>((value >> (8 * i)) & 0xFFu));
  }
}

inline void put_text(std::vector<unsigned char> &out, std::string_view text) {
  for (const char c : text) {
    out.push_back(static_cast<unsigned char>(c));
  }
}

} // namespace detail

// CRC-32 (ZIP, PNG, gzip) of a byte string. crc32("123456789") == 0xCBF43926.
inline std::uint32_t crc32(std::string_view bytes) {
  return detail::crc32_update(0, reinterpret_cast<const unsigned char *>(bytes.data()),
                              bytes.size());
}

class Writer {
public:
  // Creates (truncates) the archive file. Throws std::runtime_error if it cannot be created.
  explicit Writer(const std::filesystem::path &path)
      : path_(path), out_(path, std::ios::binary | std::ios::trunc) {
    if (!out_) {
      throw std::runtime_error("npz: cannot create " + path_.string());
    }
  }

  // Scalars (0-d arrays).
  void add(const std::string &name, bool value) {
    add_array<bool>(name, std::span<const bool>(&value, 1), {});
  }
  void add(const std::string &name, std::uint64_t value) {
    add_array<std::uint64_t>(name, std::span<const std::uint64_t>(&value, 1), {});
  }
  void add(const std::string &name, std::int64_t value) {
    add_array<std::int64_t>(name, std::span<const std::int64_t>(&value, 1), {});
  }
  void add(const std::string &name, double value) {
    add_array<double>(name, std::span<const double>(&value, 1), {});
  }
  // Unicode scalar, '<U<n>' (numpy.array(text)).
  void add(const std::string &name, std::string_view text) { add_text(name, text); }
  // Overload for string literals: without it, a const char* would convert to bool.
  void add(const std::string &name, const char *text) { add_text(name, std::string_view(text)); }

  // Arrays in C order: data.size() must equal the product of shape (an empty shape is a scalar).
  void add(const std::string &name, std::span<const bool> data,
           const std::vector<std::size_t> &shape) {
    add_array(name, data, shape);
  }
  void add(const std::string &name, std::span<const std::uint8_t> data,
           const std::vector<std::size_t> &shape) {
    add_array(name, data, shape);
  }
  void add(const std::string &name, std::span<const std::uint16_t> data,
           const std::vector<std::size_t> &shape) {
    add_array(name, data, shape);
  }
  void add(const std::string &name, std::span<const std::uint32_t> data,
           const std::vector<std::size_t> &shape) {
    add_array(name, data, shape);
  }
  void add(const std::string &name, std::span<const std::int64_t> data,
           const std::vector<std::size_t> &shape) {
    add_array(name, data, shape);
  }
  void add(const std::string &name, std::span<const std::uint64_t> data,
           const std::vector<std::size_t> &shape) {
    add_array(name, data, shape);
  }
  void add(const std::string &name, std::span<const float> data,
           const std::vector<std::size_t> &shape) {
    add_array(name, data, shape);
  }
  void add(const std::string &name, std::span<const double> data,
           const std::vector<std::size_t> &shape) {
    add_array(name, data, shape);
  }

  // An array whose elements are in `file`: the little-endian bytes of the elements of type T in C
  // order, as an add() of the same data writes them (the spool of a streaming writer). The file
  // size must be the number of elements of `shape` times sizeof(T). The file is read twice (CRC
  // and output) in blocks, so the array is never held in memory.
  template <class T>
  void add_file(const std::string &name, const std::filesystem::path &file,
                const std::vector<std::size_t> &shape) {
    check_name(name);
    std::error_code error;
    const std::uint64_t bytes = std::filesystem::file_size(file, error);
    if (error) {
      throw std::runtime_error("npz: cannot read " + file.string());
    }
    const std::uint64_t count = element_count(shape, bytes / sizeof(detail::bits_t<T>));
    if (bytes != count * sizeof(detail::bits_t<T>)) {
      throw std::invalid_argument("npz: file size does not match the shape of " + name);
    }
    const std::string header =
        detail::npy_header(detail::NpyDtype<T>::descr, detail::shape_repr(shape));
    std::ifstream in(file, std::ios::binary);
    if (!in) {
      throw std::runtime_error("npz: cannot read " + file.string());
    }
    put_member(name, header, count, sizeof(detail::bits_t<T>),
               [&in, &file](std::uint64_t first, std::uint64_t n, unsigned char *out) {
                 const auto size = static_cast<std::streamsize>(n * sizeof(detail::bits_t<T>));
                 in.clear();
                 in.seekg(static_cast<std::streamoff>(first * sizeof(detail::bits_t<T>)));
                 in.read(reinterpret_cast<char *>(out), size);
                 if (in.gcount() != size) {
                   throw std::runtime_error("npz: cannot read " + file.string());
                 }
               });
  }

  // Writes the central directory and the end records. Call once, after the last add().
  void finish() {
    if (finished_) {
      throw std::logic_error("npz: finish() called twice");
    }
    const std::uint64_t cd_offset = offset_;
    std::uint64_t pos = cd_offset;
    for (const Entry &entry : entries_) {
      const bool size_big = entry.size >= kMax32;
      const bool offset_big = entry.offset >= kMax32;
      std::vector<unsigned char> extra;
      if (size_big) {
        detail::put_le(extra, entry.size, 8); // uncompressed size
        detail::put_le(extra, entry.size, 8); // compressed size
      }
      if (offset_big) {
        detail::put_le(extra, entry.offset, 8);
      }
      std::vector<unsigned char> record;
      detail::put_le(record, 0x02014b50, 4);
      detail::put_le(record, 45, 2);                      // version made by
      detail::put_le(record, extra.empty() ? 20 : 45, 2); // version needed
      detail::put_le(record, kFlagUtf8, 2);
      detail::put_le(record, 0, 2); // method: stored
      detail::put_le(record, kDosTime, 2);
      detail::put_le(record, kDosDate, 2);
      detail::put_le(record, entry.crc, 4);
      detail::put_le(record, size_big ? kMax32 : entry.size, 4);
      detail::put_le(record, size_big ? kMax32 : entry.size, 4);
      detail::put_le(record, entry.name.size(), 2);
      detail::put_le(record, extra.empty() ? 0 : extra.size() + 4, 2);
      detail::put_le(record, 0, 2); // comment length
      detail::put_le(record, 0, 2); // disk number start
      detail::put_le(record, 0, 2); // internal attributes
      detail::put_le(record, 0, 4); // external attributes
      detail::put_le(record, offset_big ? kMax32 : entry.offset, 4);
      detail::put_text(record, entry.name);
      if (!extra.empty()) {
        detail::put_le(record, 0x0001, 2);
        detail::put_le(record, extra.size(), 2);
        record.insert(record.end(), extra.begin(), extra.end());
      }
      emit(record.data(), record.size());
      pos += record.size();
    }
    const std::uint64_t cd_size = pos - cd_offset;
    const std::uint64_t count = entries_.size();
    const bool zip64 = count >= 0xFFFF || cd_size >= kMax32 || cd_offset >= kMax32;
    if (zip64) {
      std::vector<unsigned char> end64;
      detail::put_le(end64, 0x06064b50, 4); // zip64 end of central directory record
      detail::put_le(end64, 44, 8);         // record size, excluding the first 12 bytes
      detail::put_le(end64, 45, 2);
      detail::put_le(end64, 45, 2);
      detail::put_le(end64, 0, 4);
      detail::put_le(end64, 0, 4);
      detail::put_le(end64, count, 8);
      detail::put_le(end64, count, 8);
      detail::put_le(end64, cd_size, 8);
      detail::put_le(end64, cd_offset, 8);
      const std::uint64_t end64_offset = pos;
      emit(end64.data(), end64.size());
      pos += end64.size();
      std::vector<unsigned char> locator;
      detail::put_le(locator, 0x07064b50, 4); // zip64 end of central directory locator
      detail::put_le(locator, 0, 4);
      detail::put_le(locator, end64_offset, 8);
      detail::put_le(locator, 1, 4);
      emit(locator.data(), locator.size());
      pos += locator.size();
    }
    std::vector<unsigned char> end;
    detail::put_le(end, 0x06054b50, 4); // end of central directory record
    detail::put_le(end, 0, 2);
    detail::put_le(end, 0, 2);
    detail::put_le(end, std::min<std::uint64_t>(count, 0xFFFF), 2);
    detail::put_le(end, std::min<std::uint64_t>(count, 0xFFFF), 2);
    detail::put_le(end, std::min<std::uint64_t>(cd_size, kMax32), 4);
    detail::put_le(end, std::min<std::uint64_t>(cd_offset, kMax32), 4);
    detail::put_le(end, 0, 2); // comment length
    emit(end.data(), end.size());
    out_.flush();
    out_.close();
    if (out_.fail()) {
      throw std::runtime_error("npz: write failed: " + path_.string());
    }
    finished_ = true;
  }

private:
  struct Entry {
    std::string name; // member name, "<name>.npy"
    std::uint32_t crc = 0;
    std::uint64_t size = 0;
    std::uint64_t offset = 0; // local header offset
  };

  static constexpr std::uint64_t kMax32 = 0xFFFFFFFFu;
  static constexpr std::uint64_t kFlagUtf8 = 0x0800;
  static constexpr std::uint64_t kDosTime = 0;                       // 00:00:00
  static constexpr std::uint64_t kDosDate = (0 << 9) | (1 << 5) | 1; // 1980-01-01
  static constexpr std::uint64_t kChunkBytes = 1u << 16;

  void emit(const void *data, std::size_t size) {
    out_.write(static_cast<const char *>(data), static_cast<std::streamsize>(size));
    if (!out_) {
      throw std::runtime_error("npz: write failed: " + path_.string());
    }
  }

  // Shape product check: data size must equal the number of elements of shape.
  static std::uint64_t element_count(const std::vector<std::size_t> &shape, std::size_t size) {
    std::uint64_t count = 1;
    for (const std::size_t dim : shape) {
      if (dim != 0 && count > std::numeric_limits<std::uint64_t>::max() / dim) {
        throw std::invalid_argument("npz: shape is too large");
      }
      count *= dim;
    }
    if (count != size) {
      throw std::invalid_argument("npz: shape does not match the number of data elements");
    }
    return count;
  }

  void check_name(const std::string &name) const {
    if (finished_) {
      throw std::logic_error("npz: add() after finish()");
    }
    if (name.empty()) {
      throw std::invalid_argument("npz: array name is empty");
    }
    if (members_.contains(name + ".npy")) {
      throw std::invalid_argument("npz: duplicate array name " + name);
    }
  }

  template <class T>
  void add_array(const std::string &name, std::span<const T> data,
                 const std::vector<std::size_t> &shape) {
    check_name(name);
    const std::uint64_t count = element_count(shape, data.size());
    const std::string header =
        detail::npy_header(detail::NpyDtype<T>::descr, detail::shape_repr(shape));
    put_member(name, header, count, sizeof(detail::bits_t<T>),
               [data](std::uint64_t first, std::uint64_t n, unsigned char *out) {
                 detail::encode_le(data, first, n, out);
               });
  }

  void add_text(const std::string &name, std::string_view text) {
    check_name(name);
    std::vector<std::uint32_t> points = detail::utf8_code_points(text);
    // numpy stores at least one character, so the empty string is '<U1' with a zero code point.
    const std::size_t length = std::max<std::size_t>(points.size(), 1);
    points.resize(length, 0);
    const std::string header = detail::npy_header("<U" + std::to_string(length), "()");
    put_member(name, header, length, sizeof(std::uint32_t),
               [points](std::uint64_t first, std::uint64_t n, unsigned char *out) {
                 detail::encode_le(std::span<const std::uint32_t>(points), first, n, out);
               });
  }

  // Writes one member: the .npy header, then count elements of elem_size bytes produced by
  // fill(first, n, out) (out receives n elements, little-endian). fill runs twice: once for the
  // CRC-32 and sizes (the local header precedes the data), once for the output.
  template <class Fill>
  void put_member(const std::string &name, const std::string &header, std::uint64_t count,
                  std::size_t elem_size, Fill fill) {
    const std::string member = name + ".npy";
    if (member.size() > 0xFFFF) {
      throw std::invalid_argument("npz: array name is too long");
    }
    if (count > (std::numeric_limits<std::uint64_t>::max() - header.size()) / elem_size) {
      throw std::invalid_argument("npz: array is too large");
    }
    const std::uint64_t size = header.size() + count * elem_size;

    std::uint64_t chunk = std::max<std::uint64_t>(1, kChunkBytes / elem_size);
    chunk = std::min(chunk, std::max<std::uint64_t>(count, 1));
    std::vector<unsigned char> buffer(chunk * elem_size);
    std::uint32_t crc = detail::crc32_update(
        0, reinterpret_cast<const unsigned char *>(header.data()), header.size());
    for (std::uint64_t first = 0; first < count; first += chunk) {
      const std::uint64_t n = std::min(chunk, count - first);
      fill(first, n, buffer.data());
      crc = detail::crc32_update(crc, buffer.data(), n * elem_size);
    }

    const bool zip64 = size >= kMax32;
    std::vector<unsigned char> local;
    detail::put_le(local, 0x04034b50, 4);
    detail::put_le(local, zip64 ? 45 : 20, 2);
    detail::put_le(local, kFlagUtf8, 2);
    detail::put_le(local, 0, 2); // method: stored
    detail::put_le(local, kDosTime, 2);
    detail::put_le(local, kDosDate, 2);
    detail::put_le(local, crc, 4);
    detail::put_le(local, zip64 ? kMax32 : size, 4); // compressed size
    detail::put_le(local, zip64 ? kMax32 : size, 4); // uncompressed size
    detail::put_le(local, member.size(), 2);
    detail::put_le(local, zip64 ? 20 : 0, 2);
    detail::put_text(local, member);
    if (zip64) {
      detail::put_le(local, 0x0001, 2);
      detail::put_le(local, 16, 2);
      detail::put_le(local, size, 8);
      detail::put_le(local, size, 8);
    }

    const std::uint64_t offset = offset_;
    emit(local.data(), local.size());
    emit(header.data(), header.size());
    for (std::uint64_t first = 0; first < count; first += chunk) {
      const std::uint64_t n = std::min(chunk, count - first);
      fill(first, n, buffer.data());
      emit(buffer.data(), n * elem_size);
    }
    offset_ += local.size() + size;
    members_.insert(member);
    entries_.push_back(Entry{member, crc, size, offset});
  }

  std::filesystem::path path_;
  std::ofstream out_;
  std::vector<Entry> entries_;
  std::unordered_set<std::string> members_;
  std::uint64_t offset_ = 0;
  bool finished_ = false;
};

} // namespace obdeect::camera::npz
