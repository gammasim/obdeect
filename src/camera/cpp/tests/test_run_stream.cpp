#include "check.hpp"

#include "obdeect/camera/run_stream.hpp"
#include "obdeect/stream/eventio.hpp"
#include "obdeect/stream/stream.hpp"

#include <cstdint>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace obdeect::stream;
namespace run = obdeect::camera::run;

namespace {

// A stream of one run with one event and one telescope without photons. `event_number` is the
// event's metadata value; `finish` writes stream_end (without it the stream is truncated).
std::string stream_text(const Value &event_number, bool finish, std::int64_t telescope = 1) {
  std::ostringstream out;
  Writer writer(out, "obdeect test");
  writer.write_metadata(RecordType::run, {});
  writer.write_metadata(RecordType::event, Metadata{{"event_number", event_number}});
  writer.write_metadata(RecordType::telescope, Metadata{{"telescope_id", telescope}});
  writer.write_metadata(RecordType::telescope_end, {});
  writer.write_metadata(RecordType::event_end, {});
  writer.write_metadata(RecordType::run_end, {});
  if (finish) {
    writer.finish();
  }
  return out.str();
}

// Reads a stream text; returns the number of telescope events handled.
int read_events(const std::string &text, run::RunInfo &info) {
  std::istringstream in(text);
  int blocks = 0;
  run::read_blocks(in, {}, info, [&](run::Block &&) { ++blocks; });
  return blocks;
}

} // namespace

int main() {
  return run_checks([] {
    // A complete stream reads; the event number is the metadata value.
    {
      run::RunInfo info;
      CHECK(read_events(stream_text(Value{std::int64_t{7}}, true), info) == 1);
      CHECK(info.events.count(7) == 1);
    }

    // The event number is an integer from 0 to 2^32 - 1: a fractional, negative or larger value
    // is rejected instead of being truncated or wrapped (it would change the random keys).
    {
      run::RunInfo info;
      CHECK(read_events(stream_text(Value{std::int64_t{4294967295}}, true), info) == 1);
      CHECK(throws_with([&] { read_events(stream_text(Value{2.5}, true), info); },
                        "event_number: must be an integer from 0 to 4294967295, not 2.5"));
      CHECK(throws_with([&] { read_events(stream_text(Value{std::int64_t{-1}}, true), info); },
                        "event_number: must be an integer from 0 to 4294967295"));
      CHECK(throws_with(
          [&] { read_events(stream_text(Value{std::int64_t{4294967296}}, true), info); },
          "event_number: must be an integer from 0 to 4294967295"));
      CHECK(throws_with([&] { read_events(stream_text(Value{4.0e9 + 0.5}, true), info); },
                        "event_number"));
    }

    // The telescope id is limited by the random-number key (16 bits): a larger id is rejected when
    // the stream is read, not from inside the first draw.
    {
      run::RunInfo info;
      CHECK(read_events(stream_text(Value{std::int64_t{1}}, true, 65535), info) == 1);
      CHECK(
          throws_with([&] { read_events(stream_text(Value{std::int64_t{1}}, true, 65536), info); },
                      "telescope_id: must be an integer from 0 to 65535, not 65536"));
    }

    // A truncated stream (no stream_end) is an error, not a shorter result.
    {
      run::RunInfo info;
      CHECK(throws_with<obdeect::stream::MalformedStreamError>(
          [&] { read_events(stream_text(Value{std::int64_t{1}}, false), info); },
          "no stream_end (truncated stream)"));
    }

    // Data after stream_end is an error.
    {
      run::RunInfo info;
      CHECK(throws_with<obdeect::stream::MalformedStreamError>(
          [&] { read_events(stream_text(Value{std::int64_t{1}}, true) + "trailing", info); },
          "data after stream_end"));
    }

    // Blob records of types 1212 (InputCard) and 1216 (AtmosphericProfile) are kept verbatim;
    // other blobs are not.
    {
      const std::vector<std::uint8_t> card = make_block(1212, 0, 0, {1, 2, 3, 4, 5, 6, 7, 8}).raw();
      const std::vector<std::uint8_t> profile =
          make_block(1216, 1, 1, {9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9}).raw();
      const std::vector<std::uint8_t> other = make_block(1204, 0, 0, {0, 0, 0, 0}).raw();
      std::ostringstream out;
      Writer writer(out, "obdeect test");
      writer.write_metadata(RecordType::run, {});
      writer.write_blob(1212, 0, card);
      writer.write_blob(1204, 0, other);
      writer.write_blob(1216, 1, profile);
      writer.write_metadata(RecordType::run_end, {});
      writer.finish();
      run::RunInfo info;
      std::istringstream in(out.str());
      run::read_blocks(in, {}, info, [](run::Block &&) {});
      CHECK(info.input_cards.size() == 1);
      CHECK(info.input_cards.at(0) == card);
      CHECK(info.atmospheric_profiles.size() == 1);
      CHECK(info.atmospheric_profiles.at(0) == profile);
    }

    // The run pointing keys come in pairs.
    {
      CHECK(!run::run_pointing({}).has_value());
      const auto both = run::run_pointing(
          {{"telescope_pointing_zenith_rad", 0.1}, {"telescope_pointing_azimuth_rad", 0.2}});
      CHECK(both.has_value() && (*both)[0] == 0.1 && (*both)[1] == 0.2);
      CHECK(throws_with([] { (void)run::run_pointing({{"telescope_pointing_zenith_rad", 0.1}}); },
                        "telescope_pointing_azimuth_rad"));
    }
  });
}
