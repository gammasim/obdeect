#pragma once

// EventIO block container and the IACT payloads of CORSIKA output (types
// 1200-1217). Own little-endian code; only the formats needed by obdeect.stream.

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <istream>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace obdeect::stream {

// Sync tag bytes 37 8A 1F D4 read as little-endian. The swapped value 0x378A1FD4
// marks big-endian data.
inline constexpr std::uint32_t eventio_sync = 0xD41F8A37U;
inline constexpr std::uint32_t eventio_sync_swapped = 0x378A1FD4U;

// IACT item types.
namespace iact {
inline constexpr std::uint32_t runh = 1200;            // run header, float array
inline constexpr std::uint32_t telpos = 1201;          // telescope positions
inline constexpr std::uint32_t evth = 1202;            // event header, float array
inline constexpr std::uint32_t teloff = 1203;          // array offsets (and weights)
inline constexpr std::uint32_t telarray = 1204;        // container of 1205 blocks
inline constexpr std::uint32_t photons = 1205;         // photon bunches of one telescope
inline constexpr std::uint32_t evte = 1209;            // event end, float array
inline constexpr std::uint32_t rune = 1210;            // run end, float array
inline constexpr std::uint32_t inputcfg = 1212;        // CORSIKA input lines
inline constexpr std::uint32_t telarray_head = 1213;   // split mode: array start marker
inline constexpr std::uint32_t telarray_end = 1214;    // split mode: array end marker
inline constexpr std::uint32_t atmprof = 1216;         // atmospheric profile
inline constexpr std::uint32_t photons3d = 1217;       // 3D photon bunches (40 bytes each)
inline constexpr std::uint32_t compact_version = 1000; // photon version for compact bunches
} // namespace iact

struct EventioBlock {
  std::uint32_t type{};
  std::uint32_t version{};
  std::uint32_t ident{};
  bool user_flag{};
  bool only_subobjects{}; // length bit 30: the item consists of sub-items only
  // Bytes as stored in front of the body: the sync tag (top-level blocks only) and the item
  // header, incl. the extended length when present. Blocks read from a file and blocks built by
  // make_block hold them; sub-blocks of subblocks() hold their item header (no sync tag).
  std::vector<std::uint8_t> header;
  std::vector<std::uint8_t> body; // data, including padding to 4 bytes

  // Raw bytes as stored in a file: header followed by body.
  [[nodiscard]] std::vector<std::uint8_t> raw() const {
    std::vector<std::uint8_t> out(header);
    out.insert(out.end(), body.begin(), body.end());
    return out;
  }
};

// Little-endian reader and writer for payloads.
class ByteReader {
public:
  ByteReader(const std::uint8_t *data, std::size_t size) : data_{data}, size_{size} {}
  explicit ByteReader(const std::vector<std::uint8_t> &bytes)
      : ByteReader(bytes.data(), bytes.size()) {}

  // Little-endian unsigned value of n <= 8 bytes.
  [[nodiscard]] std::uint64_t take(std::size_t n) {
    if (n > 8) {
      throw std::invalid_argument("EventIO: take() reads at most 8 bytes");
    }
    if (n > size_ - pos_) {
      throw std::runtime_error("EventIO: payload truncated");
    }
    std::uint64_t value = 0;
    if constexpr (std::endian::native == std::endian::little) {
      std::memcpy(&value, data_ + pos_, n); // n <= 8: the upper bytes stay zero
    } else {
      for (std::size_t i = 0; i < n; ++i) {
        value |= std::uint64_t{data_[pos_ + i]} << (8 * i);
      }
    }
    pos_ += n;
    return value;
  }
  // The same with the size known at compile time (n <= 8): the copy is a plain load.
  template <std::size_t N> [[nodiscard]] std::uint64_t take_fixed() {
    static_assert(N <= 8);
    if (N > size_ - pos_) {
      throw std::runtime_error("EventIO: payload truncated");
    }
    std::uint64_t value = 0;
    if constexpr (std::endian::native == std::endian::little) {
      std::memcpy(&value, data_ + pos_, N);
    } else {
      for (std::size_t i = 0; i < N; ++i) {
        value |= std::uint64_t{data_[pos_ + i]} << (8 * i);
      }
    }
    pos_ += N;
    return value;
  }
  [[nodiscard]] std::uint32_t u32() { return static_cast<std::uint32_t>(take_fixed<4>()); }
  [[nodiscard]] std::int32_t i32() { return static_cast<std::int32_t>(take_fixed<4>()); }
  [[nodiscard]] std::int16_t i16() { return static_cast<std::int16_t>(take_fixed<2>()); }
  [[nodiscard]] float f32() { return std::bit_cast<float>(u32()); }
  [[nodiscard]] double f64() { return std::bit_cast<double>(take_fixed<8>()); }
  [[nodiscard]] std::size_t remaining() const { return size_ - pos_; }

private:
  const std::uint8_t *data_;
  std::size_t size_;
  std::size_t pos_{};
};

class ByteWriter {
public:
  explicit ByteWriter(std::vector<std::uint8_t> &out) : out_{out} {}

  // Appends n little-endian bytes with one resize (no push_back per byte).
  void put(std::uint64_t value, std::size_t n) {
    const std::size_t at = out_.size();
    out_.resize(at + n);
    std::uint8_t *dst = out_.data() + at;
    for (std::size_t i = 0; i < n; ++i) {
      dst[i] = static_cast<std::uint8_t>(value >> (8 * i));
    }
  }
  void u32(std::uint32_t value) { put(value, 4); }
  void i32(std::int32_t value) { put(static_cast<std::uint32_t>(value), 4); }
  void i16(std::int16_t value) { put(static_cast<std::uint16_t>(value), 2); }
  void f32(float value) { u32(std::bit_cast<std::uint32_t>(value)); }
  void f64(double value) { put(std::bit_cast<std::uint64_t>(value), 8); }

private:
  std::vector<std::uint8_t> &out_;
};

// Variable-length counts for values below 2^32.
// Big-endian: a lead byte with the high bits, then the remaining bytes.
inline void put_count(ByteWriter &out, std::uint64_t n) {
  if (n >= (std::uint64_t{1} << 32)) {
    throw std::out_of_range("EventIO: count exceeds 32 bits");
  }
  if (n < (1U << 7)) {
    out.put(static_cast<std::uint8_t>(n), 1);
  } else if (n < (1U << 14)) {
    out.put(static_cast<std::uint8_t>(0x80U | ((n >> 8) & 0x3FU)), 1);
    out.put(static_cast<std::uint8_t>(n), 1);
  } else if (n < (1U << 21)) {
    out.put(static_cast<std::uint8_t>(0xC0U | ((n >> 16) & 0x1FU)), 1);
    out.put(static_cast<std::uint8_t>(n >> 8), 1);
    out.put(static_cast<std::uint8_t>(n), 1);
  } else if (n < (1U << 28)) {
    out.put(static_cast<std::uint8_t>(0xE0U | ((n >> 24) & 0x0FU)), 1);
    out.put(static_cast<std::uint8_t>(n >> 16), 1);
    out.put(static_cast<std::uint8_t>(n >> 8), 1);
    out.put(static_cast<std::uint8_t>(n), 1);
  } else {
    out.put(0xF0U, 1);
    out.put(static_cast<std::uint8_t>(n >> 24), 1);
    out.put(static_cast<std::uint8_t>(n >> 16), 1);
    out.put(static_cast<std::uint8_t>(n >> 8), 1);
    out.put(static_cast<std::uint8_t>(n), 1);
  }
}

inline std::uint64_t take_count(ByteReader &in) {
  const std::uint64_t v0 = in.take(1);
  if ((v0 & 0x80) == 0) {
    return v0;
  }
  if ((v0 & 0xC0) == 0x80) {
    return ((v0 & 0x3F) << 8) | in.take(1);
  }
  if ((v0 & 0xE0) == 0xC0) {
    const std::uint64_t hi = in.take(1);
    return ((v0 & 0x1F) << 16) | (hi << 8) | in.take(1);
  }
  if ((v0 & 0xF0) == 0xE0) {
    const std::uint64_t b1 = in.take(1);
    const std::uint64_t b2 = in.take(1);
    return ((v0 & 0x0F) << 24) | (b1 << 16) | (b2 << 8) | in.take(1);
  }
  if ((v0 & 0xF8) == 0xF0 && (v0 & 0x07) == 0) {
    const std::uint64_t b1 = in.take(1);
    const std::uint64_t b2 = in.take(1);
    const std::uint64_t b3 = in.take(1);
    return (b1 << 24) | (b2 << 16) | (b3 << 8) | in.take(1);
  }
  throw std::runtime_error("EventIO: count too large or invalid");
}

namespace detail {

struct ItemHeader {
  std::uint32_t type{};
  std::uint32_t version{};
  std::uint32_t ident{};
  bool user_flag{};
  bool only_subobjects{};
  std::uint64_t length{};
  std::size_t size{}; // header bytes after the sync tag: 12, or 16 if extended
};

// Parse an item header (without sync tag) at p. Throws on truncation or on
// invalid fields.
inline ItemHeader parse_item_header(const std::uint8_t *p, std::size_t avail) {
  if (avail < 12) {
    throw std::runtime_error("EventIO: truncated item header");
  }
  ByteReader in{p, avail};
  const std::uint32_t type_version = in.u32();
  if ((type_version & 0x000C0000U) != 0) {
    throw std::runtime_error("EventIO: reserved bits set in type/version word");
  }
  ItemHeader h;
  h.type = type_version & 0xFFFFU;
  h.user_flag = (type_version & 0x00010000U) != 0;
  const bool extension_in_type = (type_version & 0x00020000U) != 0;
  h.version = (type_version >> 20) & 0xFFFU;
  if ((h.version & 0x800U) != 0) {
    throw std::runtime_error("EventIO: invalid version number (corrupt data)");
  }
  h.ident = in.u32();
  const std::uint32_t length_word = in.u32();
  h.only_subobjects = (length_word & 0x40000000U) != 0;
  // The length extension is flagged in type bit 17 and in length bit 31; blocks
  // where the two flags disagree are rejected.
  const bool extended = (length_word & 0x80000000U) != 0;
  if (extension_in_type != extended) {
    throw std::runtime_error("EventIO: inconsistent extension flags");
  }
  h.length = length_word & 0x3FFFFFFFU;
  h.size = 12;
  if (extended) {
    if (avail < 16) {
      throw std::runtime_error("EventIO: truncated item header");
    }
    const std::uint32_t extension = in.u32();
    if ((extension & ~0x0FFFU) != 0) {
      throw std::runtime_error("EventIO: reserved bits set in length extension");
    }
    h.length |= std::uint64_t{extension} << 30;
    h.size = 16;
  }
  return h;
}

inline void copy_fields(EventioBlock &block, const ItemHeader &h) {
  block.type = h.type;
  block.version = h.version;
  block.ident = h.ident;
  block.user_flag = h.user_flag;
  block.only_subobjects = h.only_subobjects;
}

// Header bytes for a block of `length` body bytes.
// top_level adds the sync tag.
inline std::vector<std::uint8_t> encode_header_fields(std::uint32_t type, std::uint32_t version,
                                                      std::uint32_t ident, std::uint64_t length,
                                                      bool user_flag, bool only_subobjects,
                                                      bool top_level) {
  if (type > 0xFFFFU) {
    throw std::invalid_argument("EventIO: type exceeds 16 bits");
  }
  if (version > 0x7FFU) {
    throw std::invalid_argument("EventIO: version exceeds 11 bits");
  }
  if (length % 4 != 0) {
    throw std::invalid_argument("EventIO: body is not padded to 4 bytes");
  }
  if ((length >> 42) != 0) {
    throw std::invalid_argument("EventIO: body too long");
  }
  const bool extended = length >= (std::uint64_t{1} << 30);
  std::vector<std::uint8_t> out;
  ByteWriter w{out};
  if (top_level) {
    w.u32(eventio_sync);
  }
  std::uint32_t type_version = (type & 0xFFFFU) | (version << 20);
  if (user_flag) {
    type_version |= 0x00010000U;
  }
  if (extended) {
    type_version |= 0x00020000U;
  }
  w.u32(type_version);
  w.u32(ident);
  std::uint32_t length_word = static_cast<std::uint32_t>(length & 0x3FFFFFFFU);
  if (only_subobjects) {
    length_word |= 0x40000000U;
  }
  if (extended) {
    length_word |= 0x80000000U;
  }
  w.u32(length_word);
  if (extended) {
    w.u32(static_cast<std::uint32_t>(length >> 30));
  }
  return out;
}

// Header bytes for a block. top_level adds the sync tag.
inline std::vector<std::uint8_t> encode_header(const EventioBlock &block, bool top_level) {
  return encode_header_fields(block.type, block.version, block.ident, block.body.size(),
                              block.user_flag, block.only_subobjects, top_level);
}

// Stores a float32 as four little-endian bytes at dst.
inline void store_f32_le(std::uint8_t *dst, float value) {
  if constexpr (std::endian::native == std::endian::little) {
    std::memcpy(dst, &value, sizeof value);
  } else {
    const auto bits = std::bit_cast<std::uint32_t>(value);
    for (std::size_t i = 0; i < 4; ++i) {
      dst[i] = static_cast<std::uint8_t>(bits >> (8 * i));
    }
  }
}

// One long-format photon bunch of a 1205 block (32 bytes, the encoder shared by make_photons_block
// and SimtelWriter): x, y, cx, cy, ctime, zem, photons and lambda as float32 little-endian, with
// x, y and zem in cm and ctime in ns, as CORSIKA writes them.
inline void store_bunch_long(std::uint8_t *dst, float x, float y, float cx, float cy, float ctime,
                             float zem, float photons, float lambda) {
  store_f32_le(dst, x);
  store_f32_le(dst + 4, y);
  store_f32_le(dst + 8, cx);
  store_f32_le(dst + 12, cy);
  store_f32_le(dst + 16, ctime);
  store_f32_le(dst + 20, zem);
  store_f32_le(dst + 24, photons);
  store_f32_le(dst + 28, lambda);
}

} // namespace detail

// Sub-item form of a block (no sync tag), as stored inside a container.
inline std::vector<std::uint8_t> encode_item(const EventioBlock &block) {
  std::vector<std::uint8_t> out = detail::encode_header(block, false);
  out.insert(out.end(), block.body.begin(), block.body.end());
  return out;
}

// Reads top-level blocks. Little-endian data only.
class EventioReader {
public:
  explicit EventioReader(std::istream &in) : in_{in} {}

  // Read the next top-level block. Returns false at a clean end of stream; a read error
  // (bad stream) throws, it is not an end of stream.
  bool next(EventioBlock &block) {
    std::uint8_t sync[4]{};
    in_.read(reinterpret_cast<char *>(sync), 4);
    const std::streamsize got = in_.gcount();
    if (in_.bad()) {
      throw std::runtime_error("EventIO: read error on the input");
    }
    if (got == 0) {
      return false;
    }
    if (got != 4) {
      throw std::runtime_error("EventIO: truncated sync tag");
    }
    const std::uint32_t tag = ByteReader{sync, 4}.u32();
    if (tag == eventio_sync_swapped) {
      throw std::runtime_error("EventIO: big-endian data is not supported");
    }
    if (tag != eventio_sync) {
      throw std::runtime_error("EventIO: bad sync tag");
    }

    std::vector<std::uint8_t> item(12);
    read_exact(item.data(), 12);
    const bool extended = (ByteReader{item.data() + 8, 4}.u32() & 0x80000000U) != 0;
    if (extended) {
      item.resize(16);
      read_exact(item.data() + 12, 4);
    }
    const detail::ItemHeader h = detail::parse_item_header(item.data(), item.size());

    block = EventioBlock{};
    detail::copy_fields(block, h);
    block.header.assign(sync, sync + 4);
    block.header.insert(block.header.end(), item.begin(),
                        item.begin() + static_cast<std::ptrdiff_t>(h.size));
    // Read the body in chunks: a corrupt length must not allocate its size.
    block.body.clear();
    for (std::uint64_t left = h.length; left > 0;) {
      const auto chunk = static_cast<std::size_t>(std::min<std::uint64_t>(left, 1U << 20));
      const std::size_t old_size = block.body.size();
      block.body.resize(old_size + chunk);
      read_exact(block.body.data() + old_size, chunk);
      left -= chunk;
    }
    return true;
  }

private:
  void read_exact(std::uint8_t *dst, std::size_t n) {
    if (n == 0) {
      return;
    }
    in_.read(reinterpret_cast<char *>(dst), static_cast<std::streamsize>(n));
    if (in_.bad()) {
      throw std::runtime_error("EventIO: read error on the input");
    }
    if (static_cast<std::size_t>(in_.gcount()) != n) {
      throw std::runtime_error("EventIO: truncated block");
    }
  }

  std::istream &in_;
};

// Sub-block of a container block, viewed in place: the header fields and the body bytes point
// into the container's body, which must outlive the view.
struct SubblockView {
  std::uint32_t type{};
  std::uint32_t version{};
  std::uint32_t ident{};
  bool user_flag{};
  bool only_subobjects{};
  const std::uint8_t *header{}; // item header (12 or 16 bytes, no sync tag)
  std::size_t header_size{};
  const std::uint8_t *body{};
  std::size_t body_size{};
};

// Sub-blocks of a container block (for example 1205 inside 1204) as views, without copies. The
// sub-blocks have no sync tag; their header holds 12 or 16 bytes.
inline std::vector<SubblockView> subblock_views(const EventioBlock &parent) {
  std::vector<SubblockView> out;
  const std::vector<std::uint8_t> &data = parent.body;
  std::size_t pos = 0;
  while (pos < data.size()) {
    const detail::ItemHeader h = detail::parse_item_header(data.data() + pos, data.size() - pos);
    if (h.length > data.size() - pos - h.size) {
      throw std::runtime_error("EventIO: sub-block exceeds its container");
    }
    SubblockView view;
    view.type = h.type;
    view.version = h.version;
    view.ident = h.ident;
    view.user_flag = h.user_flag;
    view.only_subobjects = h.only_subobjects;
    view.header = data.data() + pos;
    view.header_size = h.size;
    view.body = data.data() + pos + h.size;
    view.body_size = static_cast<std::size_t>(h.length);
    out.push_back(view);
    pos += h.size + static_cast<std::size_t>(h.length);
  }
  return out;
}

// Copying form of subblock_views: each sub-block as an EventioBlock (header and body copied).
inline std::vector<EventioBlock> subblocks(const EventioBlock &parent) {
  std::vector<EventioBlock> out;
  for (const SubblockView &view : subblock_views(parent)) {
    EventioBlock block;
    block.type = view.type;
    block.version = view.version;
    block.ident = view.ident;
    block.user_flag = view.user_flag;
    block.only_subobjects = view.only_subobjects;
    block.header.assign(view.header, view.header + view.header_size);
    block.body.assign(view.body, view.body + view.body_size);
    out.push_back(std::move(block));
  }
  return out;
}

// Build a block. The body is padded with zero bytes to 4 bytes. The header is
// computed from the fields (length word, extension when the body is 1 GiB or
// more).
inline EventioBlock make_block(std::uint32_t type, std::uint32_t version, std::uint32_t ident,
                               std::vector<std::uint8_t> body, bool only_subobjects = false) {
  while (body.size() % 4 != 0) {
    body.push_back(0);
  }
  EventioBlock block;
  block.type = type;
  block.version = version;
  block.ident = ident;
  block.only_subobjects = only_subobjects;
  block.body = std::move(body);
  block.header = detail::encode_header(block, true);
  return block;
}

// Container block holding the given sub-blocks (length bit 30 set).
inline EventioBlock make_container(std::uint32_t type, std::uint32_t version, std::uint32_t ident,
                                   const std::vector<EventioBlock> &children) {
  std::vector<std::uint8_t> body;
  for (const EventioBlock &child : children) {
    const std::vector<std::uint8_t> item = encode_item(child);
    body.insert(body.end(), item.begin(), item.end());
  }
  return make_block(type, version, ident, std::move(body), true);
}

// Writes the bytes of make_container(type, version, ident, children) to `out`
// without building the container body: header, then each child's header and body.
inline void write_container(std::ostream &out, std::uint32_t type, std::uint32_t version,
                            std::uint32_t ident, const std::vector<EventioBlock> &children) {
  std::vector<std::vector<std::uint8_t>> child_headers;
  child_headers.reserve(children.size());
  std::uint64_t length = 0;
  for (const EventioBlock &child : children) {
    child_headers.push_back(detail::encode_header(child, false));
    length += child_headers.back().size() + child.body.size();
  }
  const std::vector<std::uint8_t> header =
      detail::encode_header_fields(type, version, ident, length, false, true, true);
  out.write(reinterpret_cast<const char *>(header.data()),
            static_cast<std::streamsize>(header.size()));
  for (std::size_t i = 0; i < children.size(); ++i) {
    out.write(reinterpret_cast<const char *>(child_headers[i].data()),
              static_cast<std::streamsize>(child_headers[i].size()));
    out.write(reinterpret_cast<const char *>(children[i].body.data()),
              static_cast<std::streamsize>(children[i].body.size()));
  }
  if (!out) {
    throw std::runtime_error("EventIO: write failed");
  }
}

// Write a top-level block. The header is recomputed from the fields.
inline void write_block(std::ostream &out, const EventioBlock &block) {
  const std::vector<std::uint8_t> header = detail::encode_header(block, true);
  out.write(reinterpret_cast<const char *>(header.data()),
            static_cast<std::streamsize>(header.size()));
  out.write(reinterpret_cast<const char *>(block.body.data()),
            static_cast<std::streamsize>(block.body.size()));
  if (!out) {
    throw std::runtime_error("EventIO: write failed");
  }
}

// ---------------------------------------------------------------------------
// Float arrays: RUNH 1200, EVTH 1202, EVTE 1209, RUNE 1210. Body: int32 count, then count float32.
// The first value is stored as the bit pattern of a float (it holds the block name).

// The payload must end after its last field, apart from the zero bytes that pad the body to 4
// bytes (at most 3). Trailing data is rejected, as the sizes of the payload are exact.
inline void require_payload_end(const ByteReader &in, const char *what) {
  if (in.remaining() >= 4) {
    throw std::runtime_error(std::string("EventIO: trailing bytes after ") + what);
  }
}

inline std::vector<float> decode_float_block(const EventioBlock &block) {
  ByteReader in{block.body};
  const std::int32_t count = in.i32();
  if (count < 0 || static_cast<std::size_t>(count) * 4 > in.remaining()) {
    throw std::runtime_error("EventIO: float block count does not match its size");
  }
  std::vector<float> values(static_cast<std::size_t>(count));
  for (float &v : values) {
    v = in.f32();
  }
  require_payload_end(in, "float block");
  return values;
}

inline EventioBlock make_float_block(std::uint32_t type, std::uint32_t ident,
                                     const std::vector<float> &values) {
  std::vector<std::uint8_t> body;
  ByteWriter out{body};
  out.i32(static_cast<std::int32_t>(values.size()));
  for (const float v : values) {
    out.f32(v);
  }
  return make_block(type, 0, ident, std::move(body));
}

// ---------------------------------------------------------------------------
// Telescope positions, 1201. Values in cm.

struct TelPos {
  std::vector<double> x, y, z, r;
};

inline TelPos decode_telpos(const EventioBlock &block) {
  if (block.version != 0) {
    throw std::runtime_error("EventIO: unsupported TELPOS version");
  }
  ByteReader in{block.body};
  const std::int32_t ntel = in.i32();
  if (ntel < 0 || static_cast<std::size_t>(ntel) * 16 > in.remaining()) {
    throw std::runtime_error("EventIO: TELPOS count does not match its size");
  }
  TelPos pos;
  for (std::vector<double> *column : {&pos.x, &pos.y, &pos.z, &pos.r}) {
    column->resize(static_cast<std::size_t>(ntel));
    for (double &v : *column) {
      v = in.f32();
    }
  }
  require_payload_end(in, "TELPOS");
  return pos;
}

inline EventioBlock make_telpos_block(const TelPos &pos) {
  const std::size_t n = pos.x.size();
  if (pos.y.size() != n || pos.z.size() != n || pos.r.size() != n) {
    throw std::invalid_argument("TELPOS columns differ in length");
  }
  std::vector<std::uint8_t> body;
  ByteWriter out{body};
  out.i32(static_cast<std::int32_t>(n));
  for (const std::vector<double> *column : {&pos.x, &pos.y, &pos.z, &pos.r}) {
    for (const double v : *column) {
      out.f32(static_cast<float>(v));
    }
  }
  return make_block(iact::telpos, 0, 0, std::move(body));
}

// ---------------------------------------------------------------------------
// Array offsets, 1203. Version 1 adds
// one weight per array. Core offsets in cm, toff in ns.

struct TelOffset {
  double toff{};
  std::vector<double> xoff, yoff, weight;
  bool has_weight{};
};

inline TelOffset decode_teloff(const EventioBlock &block) {
  if (block.version > 1) {
    throw std::runtime_error("EventIO: unsupported TELOFF version");
  }
  ByteReader in{block.body};
  const std::int32_t narray = in.i32();
  const std::size_t columns = block.version == 1 ? 3 : 2;
  if (narray < 0 || static_cast<std::size_t>(narray) * 4 * columns + 4 > block.body.size()) {
    throw std::runtime_error("EventIO: TELOFF count does not match its size");
  }
  TelOffset off;
  off.has_weight = block.version == 1;
  off.toff = in.f32();
  const auto n = static_cast<std::size_t>(narray);
  off.xoff.resize(n);
  off.yoff.resize(n);
  for (double &v : off.xoff) {
    v = in.f32();
  }
  for (double &v : off.yoff) {
    v = in.f32();
  }
  if (off.has_weight) {
    off.weight.resize(n);
    for (double &v : off.weight) {
      v = in.f32();
    }
  }
  require_payload_end(in, "TELOFF");
  return off;
}

inline EventioBlock make_teloff_block(const TelOffset &off) {
  const std::size_t n = off.xoff.size();
  if (off.yoff.size() != n || (off.has_weight && off.weight.size() != n)) {
    throw std::invalid_argument("TELOFF columns differ in length");
  }
  std::vector<std::uint8_t> body;
  ByteWriter out{body};
  out.i32(static_cast<std::int32_t>(n));
  out.f32(static_cast<float>(off.toff));
  for (const double v : off.xoff) {
    out.f32(static_cast<float>(v));
  }
  for (const double v : off.yoff) {
    out.f32(static_cast<float>(v));
  }
  if (off.has_weight) {
    for (const double v : off.weight) {
      out.f32(static_cast<float>(v));
    }
  }
  return make_block(iact::teloff, off.has_weight ? 1 : 0, 0, std::move(body));
}

// ---------------------------------------------------------------------------
// Photon bunches, 1205 (long and compact variants). Header: int16 array, int16
// telescope, float32 photon sum, int32 bunch count. Units are CORSIKA's: cm,
// ns, cm a.s.l., nm.

struct Bunch {
  float x{}, y{}, cx{}, cy{}, ctime{}, zem{}, photons{}, lambda{};
};

struct TelPhotons {
  int array{};
  int tel{};       // 0-based index into TELPOS, as written in the block ident (1000*array+tel)
  float photons{}; // photon sum as stored in the header
  bool compact{};  // compact format (version 1000), decoded to the same units
  std::vector<Bunch> bunches;
};

// Header of a 1205 block: int16 array, int16 telescope, float32 photon sum, int32 bunch count.
inline constexpr std::size_t photons_header_size = 12;

// A checked 1205 payload whose bunches are decoded one at a time, so a converter need not hold a
// second copy of the bunches. It refers to the payload bytes, which must outlive it.
class PhotonsView {
public:
  int array{};
  int tel{};       // 0-based index into TELPOS, as written in the block ident (1000*array+tel)
  float photons{}; // photon sum as stored in the header
  bool compact{};  // compact format (version 1000), decoded to the same units

  // Checks the version, the header, the bunch count against the payload size and the end of the
  // payload (at most 3 padding bytes). Throws std::runtime_error.
  PhotonsView(std::uint32_t version, const std::uint8_t *data, std::size_t size) {
    if (version % iact::compact_version != 0 || version / iact::compact_version > 1) {
      throw std::runtime_error("EventIO: unsupported photon block version");
    }
    ByteReader in{data, size};
    array = in.i16();
    tel = in.i16();
    photons = in.f32();
    compact = version == iact::compact_version;
    const std::int32_t n = in.i32();
    const std::size_t bytes_per_bunch = compact ? 16 : 32;
    if (n < 0 || static_cast<std::size_t>(n) * bytes_per_bunch > in.remaining()) {
      throw std::runtime_error("EventIO: photon count does not match block size");
    }
    count_ = static_cast<std::size_t>(n);
    bunches_ = data + photons_header_size;
    if (in.remaining() - count_ * bytes_per_bunch >= 4) {
      throw std::runtime_error("EventIO: trailing bytes after photon block");
    }
  }

  [[nodiscard]] std::size_t size() const { return count_; }

  // Bunch i in CORSIKA units (cm, ns, cm a.s.l., nm).
  [[nodiscard]] Bunch bunch(std::size_t i) const {
    Bunch b;
    ByteReader in{bunches_ + i * (compact ? 16 : 32), compact ? std::size_t{16} : std::size_t{32}};
    if (!compact) {
      b.x = in.f32();
      b.y = in.f32();
      b.cx = in.f32();
      b.cy = in.f32();
      b.ctime = in.f32();
      b.zem = in.f32();
      b.photons = in.f32();
      b.lambda = in.f32();
      return b;
    }
    // Compact bunches store positions and directions as scaled int16.
    b.x = static_cast<float>(0.1 * in.i16());
    b.y = static_cast<float>(0.1 * in.i16());
    float cx = static_cast<float>(in.i16() / 30000.0);
    float cy = static_cast<float>(in.i16() / 30000.0);
    cx = cx > 1.0F ? 1.0F : (cx < -1.0F ? -1.0F : cx);
    cy = cy > 1.0F ? 1.0F : (cy < -1.0F ? -1.0F : cy);
    b.cx = cx;
    b.cy = cy;
    b.ctime = static_cast<float>(0.1 * in.i16());
    b.zem = static_cast<float>(std::pow(10.0, 0.001 * in.i16()));
    b.photons = static_cast<float>(0.01 * in.i16());
    b.lambda = static_cast<float>(in.i16());
    return b;
  }

private:
  std::size_t count_{};
  const std::uint8_t *bunches_{nullptr};
};

// Decodes a 1205 payload given as its version and bytes (a block body or a view into a container).
inline TelPhotons decode_photons(std::uint32_t version, const std::uint8_t *data,
                                 std::size_t size) {
  const PhotonsView view{version, data, size};
  TelPhotons p;
  p.array = view.array;
  p.tel = view.tel;
  p.photons = view.photons;
  p.compact = view.compact;
  p.bunches.resize(view.size());
  for (std::size_t i = 0; i < p.bunches.size(); ++i) {
    p.bunches[i] = view.bunch(i);
  }
  return p;
}

inline TelPhotons decode_photons(const EventioBlock &block) {
  return decode_photons(block.version, block.body.data(), block.body.size());
}

// Encode photon bunches as 1205. Long format: version 0. Compact format:
// version 1000 with fixed quantisation steps; values that do not fit
// throw std::out_of_range. The array and telescope indices are int16 on disk
// and must be 0..32767.
inline void put_photons_header(ByteWriter &out, int array, int tel, float photons,
                               std::int32_t count) {
  out.i16(static_cast<std::int16_t>(array));
  out.i16(static_cast<std::int16_t>(tel));
  out.f32(photons);
  out.i32(count);
}

inline EventioBlock make_photons_block(const TelPhotons &p, bool compact = false) {
  if (p.array < 0 || p.array > 32767 || p.tel < 0 || p.tel > 32767) {
    throw std::out_of_range("EventIO: photon block array and telescope index must be 0..32767");
  }
  if (p.bunches.size() > static_cast<std::size_t>(INT32_MAX)) {
    throw std::out_of_range("EventIO: photon block holds more than 2^31 - 1 bunches");
  }
  std::vector<std::uint8_t> body;
  body.reserve(photons_header_size + p.bunches.size() * (compact ? 16 : 32));
  ByteWriter out{body};
  put_photons_header(out, p.array, p.tel, p.photons, static_cast<std::int32_t>(p.bunches.size()));
  const auto quantise = [](double value, double scale) {
    const double q = std::round(value * scale);
    if (!(q >= -32768.0 && q <= 32767.0)) {
      throw std::out_of_range("EventIO: compact photon value out of range");
    }
    return static_cast<std::int16_t>(q);
  };
  for (const Bunch &b : p.bunches) {
    if (!compact) {
      const std::size_t at = body.size();
      body.resize(at + 32);
      detail::store_bunch_long(body.data() + at, b.x, b.y, b.cx, b.cy, b.ctime, b.zem, b.photons,
                               b.lambda);
      continue;
    }
    if (b.zem <= 0.0F) {
      throw std::out_of_range("EventIO: compact photon emission height must be positive");
    }
    out.i16(quantise(b.x, 10.0));
    out.i16(quantise(b.y, 10.0));
    out.i16(quantise(b.cx, 30000.0));
    out.i16(quantise(b.cy, 30000.0));
    out.i16(quantise(b.ctime, 10.0));
    out.i16(quantise(std::log10(b.zem), 1000.0));
    out.i16(quantise(b.photons, 100.0));
    out.i16(quantise(b.lambda, 1.0));
  }
  const std::uint32_t version = compact ? iact::compact_version : 0;
  const auto ident = static_cast<std::uint32_t>(1000 * p.array + p.tel);
  return make_block(iact::photons, version, ident, std::move(body));
}

// 3D photon bunches, 1217. Decoding only.
struct Bunch3d {
  float x{}, y{}, z{}, cx{}, cy{}, cz{}, ctime{}, dist{}, photons{}, lambda{};
};

struct TelPhotons3d {
  int array{};
  int tel{};
  float photons{};
  std::vector<Bunch3d> bunches;
};

// A checked 1217 payload whose bunches are decoded one at a time (see PhotonsView).
class Photons3dView {
public:
  int array{};
  int tel{};
  float photons{};

  Photons3dView(std::uint32_t version, const std::uint8_t *data, std::size_t size) {
    if (version != 0) {
      throw std::runtime_error("EventIO: unsupported 3D photon block version");
    }
    ByteReader in{data, size};
    array = in.i16();
    tel = in.i16();
    photons = in.f32();
    const std::int32_t n = in.i32();
    if (n < 0 || static_cast<std::size_t>(n) * bytes_per_bunch > in.remaining()) {
      throw std::runtime_error("EventIO: 3D photon count does not match block size");
    }
    count_ = static_cast<std::size_t>(n);
    bunches_ = data + header_size;
    if (in.remaining() - count_ * bytes_per_bunch >= 4) {
      throw std::runtime_error("EventIO: trailing bytes after 3D photon block");
    }
  }

  [[nodiscard]] std::size_t size() const { return count_; }

  [[nodiscard]] Bunch3d bunch(std::size_t i) const {
    ByteReader in{bunches_ + i * bytes_per_bunch, bytes_per_bunch};
    Bunch3d b;
    b.x = in.f32();
    b.y = in.f32();
    b.z = in.f32();
    b.cx = in.f32();
    b.cy = in.f32();
    b.cz = in.f32();
    b.ctime = in.f32();
    b.dist = in.f32();
    b.photons = in.f32();
    b.lambda = in.f32();
    return b;
  }

private:
  static constexpr std::size_t header_size = 12;
  static constexpr std::size_t bytes_per_bunch = 40;
  std::size_t count_{};
  const std::uint8_t *bunches_{nullptr};
};

// Decodes a 1217 payload given as its version and bytes (a block body or a view into a container).
inline TelPhotons3d decode_photons3d(std::uint32_t version, const std::uint8_t *data,
                                     std::size_t size) {
  const Photons3dView view{version, data, size};
  TelPhotons3d p;
  p.array = view.array;
  p.tel = view.tel;
  p.photons = view.photons;
  p.bunches.resize(view.size());
  for (std::size_t i = 0; i < p.bunches.size(); ++i) {
    p.bunches[i] = view.bunch(i);
  }
  return p;
}

inline TelPhotons3d decode_photons3d(const EventioBlock &block) {
  return decode_photons3d(block.version, block.body.data(), block.body.size());
}

// ---------------------------------------------------------------------------
// Atmospheric profile, 1216 (version 1). Layout: var string
// file name, double observation level [cm], count n, n times (altitude [km], density [g/cm^3],
// thickness [g/cm^2], n-1), count of 5-layer parameters (0 here). The block ident is the
// profile number that EVTH word 77 names (bits 10-19). Writing only; reading supports tables
// without 5-layer parameters.

struct AtmosphereTable {
  std::uint32_t profile_id{};
  std::string file_name;
  double observation_level_cm{};
  std::vector<double> alt_km, rho, thick, refidx_m1;
};

inline EventioBlock make_atmprof_block(const AtmosphereTable &table) {
  const std::size_t n = table.alt_km.size();
  if (table.rho.size() != n || table.thick.size() != n || table.refidx_m1.size() != n) {
    throw std::invalid_argument("ATMPROF columns differ in length");
  }
  std::vector<std::uint8_t> body;
  ByteWriter out{body};
  put_count(out, table.file_name.size());
  body.insert(body.end(), table.file_name.begin(), table.file_name.end());
  out.f64(table.observation_level_cm);
  put_count(out, n);
  for (std::size_t i = 0; i < n; ++i) {
    out.f64(table.alt_km[i]);
    out.f64(table.rho[i]);
    out.f64(table.thick[i]);
    out.f64(table.refidx_m1[i]);
  }
  put_count(out, 0); // no 5-layer parameters
  return make_block(iact::atmprof, 1, table.profile_id, std::move(body));
}

inline AtmosphereTable decode_atmprof(const EventioBlock &block) {
  if (block.type != iact::atmprof) {
    throw std::invalid_argument("EventIO: block is not an ATMPROF block");
  }
  if (block.version != 1) {
    throw std::runtime_error("EventIO: unsupported ATMPROF version");
  }
  ByteReader in{block.body};
  AtmosphereTable table;
  table.profile_id = block.ident;
  const std::uint64_t name_size = take_count(in);
  if (name_size > in.remaining()) {
    throw std::runtime_error("EventIO: ATMPROF file name exceeds its block");
  }
  for (std::uint64_t i = 0; i < name_size; ++i) {
    table.file_name.push_back(static_cast<char>(in.take(1)));
  }
  table.observation_level_cm = in.f64();
  const std::uint64_t n = take_count(in);
  if (n * 32 > in.remaining()) {
    throw std::runtime_error("EventIO: ATMPROF level count does not match its size");
  }
  for (std::uint64_t i = 0; i < n; ++i) {
    table.alt_km.push_back(in.f64());
    table.rho.push_back(in.f64());
    table.thick.push_back(in.f64());
    table.refidx_m1.push_back(in.f64());
  }
  if (take_count(in) != 0) {
    throw std::runtime_error("EventIO: ATMPROF 5-layer parameters are not supported");
  }
  if (in.remaining() >= 4) {
    throw std::runtime_error("EventIO: trailing bytes after ATMPROF");
  }
  return table;
}

} // namespace obdeect::stream
