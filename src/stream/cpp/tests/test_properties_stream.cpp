// Changing chunk boundaries must preserve every column and the global photon index.
#include "check.hpp"
#include "obdeect/stream/stream.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <sstream>

using namespace obdeect::stream;

namespace {
constexpr std::size_t rows = 67;

// Distinct column values, including signed zero and non-integral float32 values.
std::array<float, n_columns> photon(std::size_t index) {
  const float x = static_cast<float>(index) / rows;
  return {x, -x, 2 + x, 0.6F, 0, -0.8F, 3 - x, 8000 + x, 1 + x, 400 + x, 1 - x, 50 + x};
}

void round_trip(std::uint32_t mask, std::size_t step) {
  std::stringstream buffer;
  Writer writer(buffer, "properties");
  writer.write_metadata(RecordType::run, {});
  writer.write_metadata(RecordType::event, {{"event_number", std::int64_t{1}}});
  writer.write_metadata(RecordType::telescope, {{"telescope_id", std::int64_t{7}}});
  for (std::size_t start = 0; start < rows; start += step) {
    PhotonChunk chunk;
    chunk.telescope_id = 7;
    chunk.frame = Frame::telescope;
    chunk.first_index = start;
    chunk.resize(std::min(step, rows - start), mask);
    for (std::size_t i = 0; i < chunk.rows(); ++i) {
      const auto values = photon(start + i);
      for (std::size_t j = 0; j < n_columns; ++j)
        if (!chunk.columns[j].empty())
          chunk.columns[j][i] = values[j];
    }
    writer.write_chunk(chunk);
  }
  writer.write_metadata(RecordType::telescope_end, {{"telescope_id", std::int64_t{7}}});
  writer.write_metadata(RecordType::event_end, {});
  writer.write_metadata(RecordType::run_end, {});
  writer.finish();

  Reader reader(buffer);
  Record record;
  std::size_t next = 0;
  while (reader.next(record)) {
    if (record.type != RecordType::photons)
      continue;
    const auto &chunk = record.chunk;
    CHECK(chunk.telescope_id == 7 && chunk.frame == Frame::telescope);
    CHECK(chunk.mask() == mask);
    CHECK(chunk.first_index == next);
    CHECK(chunk.rows() == std::min(step, rows - next));
    for (std::size_t i = 0; i < chunk.rows(); ++i) {
      const auto expected = photon(next++);
      for (std::size_t j = 0; j < n_columns; ++j) {
        if (!chunk.columns[j].empty())
          CHECK(std::bit_cast<std::uint32_t>(chunk.columns[j][i]) ==
                std::bit_cast<std::uint32_t>(expected[j]));
      }
    }
  }
  CHECK(next == rows);
}
} // namespace

int main() {
  return run_checks([] {
    // Exhaust all optional column combinations, including sparse masks.
    for (std::uint32_t mask = required_columns; mask < (1U << n_columns); ++mask) {
      if ((mask & required_columns) != required_columns)
        continue;
      for (std::size_t step : {1U, 13U, 64U, 67U}) {
        round_trip(mask, step);
        if (check_failures) {
          std::fprintf(stderr, "mask=%u step=%zu\n", mask, step);
          return;
        }
      }
    }
  });
}
