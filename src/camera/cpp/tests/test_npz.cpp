#include "check.hpp"

#include "obdeect/camera/npz.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <iterator>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

using namespace obdeect::camera::npz;

namespace {

static_assert(std::endian::native == std::endian::little,
              "the expected bytes assume little-endian");

std::uint64_t read_le(const std::string &bytes, std::size_t pos, std::size_t size) {
  std::uint64_t value = 0;
  for (std::size_t i = 0; i < size; ++i) {
    value |= static_cast<std::uint64_t>(static_cast<unsigned char>(bytes.at(pos + i))) << (8 * i);
  }
  return value;
}

std::string raw(std::initializer_list<int> bytes) {
  std::string out;
  for (const int b : bytes) {
    out.push_back(static_cast<char>(b));
  }
  return out;
}

template <class T> std::string host_bytes(std::span<const T> values) {
  std::string out(values.size_bytes(), '\0');
  std::copy_n(reinterpret_cast<const char *>(values.data()), values.size_bytes(), out.data());
  return out;
}

// UTF-32LE of an ASCII text.
std::string utf32(std::string_view text) {
  std::string out;
  for (const char c : text) {
    out.push_back(c);
    out.append(3, '\0');
  }
  return out;
}

struct Member {
  std::string name; // member name, with ".npy"
  std::string dict; // the header dict, without padding
  std::string data; // the payload after the header
};

// Reads the archive from the bytes alone: end records (classic or ZIP64), central directory,
// local headers, CRC-32 and the .npy header of each member.
std::vector<Member> read_archive(const std::filesystem::path &path) {
  std::ifstream in(path, std::ios::binary);
  const std::string bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
  CHECK(bytes.size() >= 22);
  const std::size_t eocd = bytes.size() - 22;
  CHECK(read_le(bytes, eocd, 4) == 0x06054b50);
  std::uint64_t count = read_le(bytes, eocd + 10, 2);
  std::uint64_t cd_size = read_le(bytes, eocd + 12, 4);
  std::uint64_t cd_offset = read_le(bytes, eocd + 16, 4);
  if (count == 0xFFFF || cd_size == 0xFFFFFFFF || cd_offset == 0xFFFFFFFF) {
    const std::size_t locator = eocd - 20;
    CHECK(read_le(bytes, locator, 4) == 0x07064b50);
    const std::size_t end64 = read_le(bytes, locator + 8, 8);
    CHECK(read_le(bytes, end64, 4) == 0x06064b50);
    count = read_le(bytes, end64 + 32, 8);
    cd_size = read_le(bytes, end64 + 40, 8);
    cd_offset = read_le(bytes, end64 + 48, 8);
  }
  CHECK(cd_offset + cd_size <= bytes.size());

  std::vector<Member> members;
  std::size_t pos = cd_offset;
  for (std::uint64_t i = 0; i < count; ++i) {
    CHECK(read_le(bytes, pos, 4) == 0x02014b50);
    const std::uint32_t crc = static_cast<std::uint32_t>(read_le(bytes, pos + 16, 4));
    std::uint64_t compressed = read_le(bytes, pos + 20, 4);
    std::uint64_t uncompressed = read_le(bytes, pos + 24, 4);
    const std::size_t name_size = read_le(bytes, pos + 28, 2);
    const std::size_t extra_size = read_le(bytes, pos + 30, 2);
    const std::size_t comment_size = read_le(bytes, pos + 32, 2);
    std::uint64_t local = read_le(bytes, pos + 42, 4);
    const std::string name = bytes.substr(pos + 46, name_size);
    std::size_t x = pos + 46 + name_size;
    const std::size_t extra_end = x + extra_size;
    while (x < extra_end) {
      const std::uint64_t id = read_le(bytes, x, 2);
      const std::size_t size = read_le(bytes, x + 2, 2);
      if (id == 0x0001) {
        std::size_t field = x + 4;
        if (uncompressed == 0xFFFFFFFF) {
          uncompressed = read_le(bytes, field, 8);
          field += 8;
        }
        if (compressed == 0xFFFFFFFF) {
          compressed = read_le(bytes, field, 8);
          field += 8;
        }
        if (local == 0xFFFFFFFF) {
          local = read_le(bytes, field, 8);
        }
      }
      x += 4 + size;
    }
    pos = extra_end + comment_size;

    // Local header: same name and CRC, data sizes as in the central directory.
    const std::size_t lh = local;
    CHECK(read_le(bytes, lh, 4) == 0x04034b50);
    CHECK(read_le(bytes, lh + 8, 2) == 0);
    CHECK(read_le(bytes, lh + 14, 4) == crc);
    const std::size_t local_name = read_le(bytes, lh + 26, 2);
    const std::size_t local_extra = read_le(bytes, lh + 28, 2);
    CHECK(bytes.substr(lh + 30, local_name) == name);
    CHECK(compressed == uncompressed);
    const std::string payload = bytes.substr(lh + 30 + local_name + local_extra, uncompressed);
    CHECK(crc32(payload) == crc);

    // .npy: magic, version 1.0, header length with the total a multiple of 64, newline end.
    CHECK(payload.substr(0, 8) == raw({0x93, 'N', 'U', 'M', 'P', 'Y', 1, 0}));
    const std::size_t header_size = read_le(payload, 8, 2);
    CHECK((10 + header_size) % 64 == 0);
    CHECK(payload[10 + header_size - 1] == '\n');
    std::string dict = payload.substr(10, header_size - 1);
    CHECK(dict.empty() || dict.back() == ' ' || dict.back() == '}');
    while (!dict.empty() && dict.back() == ' ') {
      dict.pop_back();
    }
    members.push_back(Member{name, dict, payload.substr(10 + header_size)});
  }
  return members;
}

bool same_dict(const Member &member, const std::string &dict) { return member.dict == dict; }

} // namespace

int main() {
  return run_checks([] {
    // CRC-32 known vectors.
    CHECK(crc32("123456789") == 0xCBF43926u);
    CHECK(crc32("") == 0u);
    CHECK(crc32("The quick brown fox jumps over the lazy dog") == 0x414FA339u);

    const std::filesystem::path dir = std::filesystem::temp_directory_path();
    const std::filesystem::path path = dir / "obdeect_camera_test_npz.npz";

    // Every type, shape and the scalar forms, one archive.
    const std::array<double, 12> grid{0.0, 0.25, 0.5, 0.75, 1.0, 1.25,
                                      1.5, 1.75, 2.0, 2.25, 2.5, 2.75};
    const std::array<float, 2> single{1.5f, -2.0f};
    const std::array<std::uint16_t, 8> u2{258, 2, 3, 4, 5, 6, 7, 65535};
    const std::array<std::uint32_t, 6> u4{0, 1, 2, 3, 4, 4000000000u};
    const std::array<std::int64_t, 5> i8{-2, -1, 0, 1, 2};
    const std::array<std::uint64_t, 2> u8{0, 0xFFFFFFFFFFFFFFFFu};
    const std::array<bool, 4> flags{true, false, false, true};
    const std::array<std::uint8_t, 6> bytes{0, 1, 2, 3, 4, 255};
    const std::array<double, 0> none{};
    {
      Writer writer(path);
      writer.add("camera_name", "LSTN-01");
      writer.add("seed", std::uint64_t{123});
      writer.add("realized", true);
      writer.add("run", std::int64_t{-1});
      writer.add("scale", 0.5);
      writer.add("grid", std::span<const double>(grid), {3, 4});
      writer.add("single", std::span<const float>(single), {2});
      writer.add("u2", std::span<const std::uint16_t>(u2), {2, 2, 2});
      writer.add("u4", std::span<const std::uint32_t>(u4), {1, 2, 1, 3});
      writer.add("i8", std::span<const std::int64_t>(i8), {5});
      writer.add("u8", std::span<const std::uint64_t>(u8), {2});
      writer.add("flags", std::span<const bool>(flags), {2, 2});
      writer.add("bytes", std::span<const std::uint8_t>(bytes), {2, 3});
      writer.add("empty", std::span<const double>(none), {0, 3});
      writer.add("empty_text", "");
      writer.add("unicode", std::string_view("\xC3\xA9")); // e with acute accent
      writer.finish();
    }

    const std::vector<Member> members = read_archive(path);
    CHECK(members.size() == 16);
    const std::array<std::string, 16> names{
        "camera_name.npy", "seed.npy",  "realized.npy",   "run.npy",    "scale.npy", "grid.npy",
        "single.npy",      "u2.npy",    "u4.npy",         "i8.npy",     "u8.npy",    "flags.npy",
        "bytes.npy",       "empty.npy", "empty_text.npy", "unicode.npy"};
    CHECK(members.size() == names.size());
    for (std::size_t i = 0; i < members.size() && i < names.size(); ++i) {
      CHECK(members[i].name == names[i]);
    }
    if (members.size() == 16) {
      CHECK(same_dict(members[0], "{'descr': '<U7', 'fortran_order': False, 'shape': (), }"));
      CHECK(members[0].data == utf32("LSTN-01"));
      CHECK(same_dict(members[1], "{'descr': '<u8', 'fortran_order': False, 'shape': (), }"));
      CHECK(members[1].data ==
            host_bytes(std::span<const std::uint64_t>(std::array{std::uint64_t{123}})));
      CHECK(same_dict(members[2], "{'descr': '|b1', 'fortran_order': False, 'shape': (), }"));
      CHECK(members[2].data == raw({1}));
      CHECK(same_dict(members[3], "{'descr': '<i8', 'fortran_order': False, 'shape': (), }"));
      CHECK(members[3].data == raw({0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF}));
      CHECK(same_dict(members[4], "{'descr': '<f8', 'fortran_order': False, 'shape': (), }"));
      CHECK(members[4].data == raw({0, 0, 0, 0, 0, 0, 0xE0, 0x3F})); // 0.5
      CHECK(same_dict(members[5], "{'descr': '<f8', 'fortran_order': False, 'shape': (3, 4), }"));
      CHECK(members[5].data == host_bytes(std::span<const double>(grid)));
      CHECK(same_dict(members[6], "{'descr': '<f4', 'fortran_order': False, 'shape': (2,), }"));
      CHECK(members[6].data == host_bytes(std::span<const float>(single)));
      CHECK(
          same_dict(members[7], "{'descr': '<u2', 'fortran_order': False, 'shape': (2, 2, 2), }"));
      CHECK(members[7].data.substr(0, 2) == raw({0x02, 0x01})); // 258, little-endian
      CHECK(members[7].data == host_bytes(std::span<const std::uint16_t>(u2)));
      CHECK(same_dict(members[8],
                      "{'descr': '<u4', 'fortran_order': False, 'shape': (1, 2, 1, 3), }"));
      CHECK(members[8].data == host_bytes(std::span<const std::uint32_t>(u4)));
      CHECK(same_dict(members[9], "{'descr': '<i8', 'fortran_order': False, 'shape': (5,), }"));
      CHECK(members[9].data == host_bytes(std::span<const std::int64_t>(i8)));
      CHECK(same_dict(members[10], "{'descr': '<u8', 'fortran_order': False, 'shape': (2,), }"));
      CHECK(members[10].data == host_bytes(std::span<const std::uint64_t>(u8)));
      CHECK(same_dict(members[11], "{'descr': '|b1', 'fortran_order': False, 'shape': (2, 2), }"));
      CHECK(members[11].data == raw({1, 0, 0, 1}));
      CHECK(same_dict(members[12], "{'descr': '|u1', 'fortran_order': False, 'shape': (2, 3), }"));
      CHECK(members[12].data == host_bytes(std::span<const std::uint8_t>(bytes)));
      CHECK(same_dict(members[13], "{'descr': '<f8', 'fortran_order': False, 'shape': (0, 3), }"));
      CHECK(members[13].data.empty());
      CHECK(same_dict(members[14], "{'descr': '<U1', 'fortran_order': False, 'shape': (), }"));
      CHECK(members[14].data == std::string(4, '\0'));
      CHECK(same_dict(members[15], "{'descr': '<U1', 'fortran_order': False, 'shape': (), }"));
      CHECK(members[15].data == raw({0xE9, 0, 0, 0})); // U+00E9
    }

    // Errors: nothing is written for a rejected call, and the archive stays valid.
    {
      Writer writer(path);
      const std::array<double, 5> five{1, 2, 3, 4, 5};
      CHECK(throws_with<std::invalid_argument>(
          [&] { writer.add("bad", std::span<const double>(five), {2, 3}); }, "shape"));
      writer.add("ok", std::uint64_t{1});
      CHECK(throws_with<std::invalid_argument>([&] { writer.add("ok", std::uint64_t{2}); },
                                               "duplicate"));
      CHECK(throws_with<std::invalid_argument>([&] { writer.add("", std::uint64_t{2}); }, "empty"));
      CHECK(throws_with<std::invalid_argument>(
          [&] { writer.add("text", std::string_view("\xFF")); }, "UTF-8"));
      CHECK(throws_with<std::invalid_argument>(
          [&] { writer.add("text", std::string_view("\xC3")); }, "UTF-8"));
      writer.finish();
      CHECK(throws_with<std::logic_error>([&] { writer.add("late", std::uint64_t{3}); }, "finish"));
      CHECK(throws_with<std::logic_error>([&] { writer.finish(); }, "twice"));
      const std::vector<Member> small = read_archive(path);
      CHECK(small.size() == 1);
      CHECK(small.size() == 1 && small[0].name == "ok.npy");
    }
    CHECK(throws_with<std::runtime_error>(
        [&] { Writer writer(dir / "obdeect_no_such_directory" / "x.npz"); }, "cannot create"));

    // More than 65535 members: ZIP64 end records. The archive is read back fully.
    {
      constexpr std::uint64_t count = 70000;
      Writer writer(path);
      for (std::uint64_t i = 0; i < count; ++i) {
        writer.add("m" + std::to_string(i), i);
      }
      writer.finish();
      const std::vector<Member> many = read_archive(path);
      CHECK(many.size() == count);
      if (many.size() == count) {
        CHECK(many[0].name == "m0.npy");
        CHECK(many[69999].name == "m69999.npy");
        CHECK(many[69999].data == raw({0x6F, 0x11, 0x01, 0, 0, 0, 0, 0})); // 69999 = 0x1116F
      }
    }

    std::error_code ignored;
    std::filesystem::remove(path, ignored);
  });
}
