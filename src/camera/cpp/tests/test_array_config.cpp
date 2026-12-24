#include "check.hpp"

#include "obdeect/camera/array_config.hpp"

#include <cstdio>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

using namespace obdeect::camera;

namespace {

// A labelled synthetic array: two telescopes 100 m apart, one hard stereo group, pointing, speed.
constexpr std::string_view kValid = R"JSON({
  "schema": "obdeect.camera.array_trigger",
  "schema_version": "0.1.0",
  "name": "test-array",
  "provenance": {"source": "test"},
  "wavefront_speed": 0.3,
  "pointing_zenith": 0.3,
  "pointing_azimuth": 3.1,
  "telescopes": [
    {"telescope": 1, "name": "A", "x": 0.0, "y": 0.0, "z": 0.0, "delay": 2.5},
    {"telescope": 2, "x": 100.0, "y": -5.0, "z": 1.0}
  ],
  "groups": [
    {"telescopes": [1, 2], "multiplicity": 2, "window": 10.0, "hard_stereo": true,
     "min_separation": 50.0}
  ]
})JSON";

// The valid document with one text replaced (it must occur in the document).
std::string with(std::string_view old_text, std::string_view new_text) {
  std::string text(kValid);
  const auto at = text.find(old_text);
  if (at == std::string::npos) {
    std::fprintf(stderr, "test setup: '%.*s' not in the document\n",
                 static_cast<int>(old_text.size()), old_text.data());
    ++check_failures;
    return text;
  }
  text.replace(at, old_text.size(), new_text);
  return text;
}

ArrayConfig parse(const std::string &text) { return parse_array_config(text, "array.json"); }

void test_valid() {
  const ArrayConfig c = parse(std::string(kValid));
  CHECK(c.decide.telescopes.size() == 2);
  CHECK(c.decide.telescopes[0].telescope == 1);
  CHECK_NEAR(c.decide.telescopes[1].x, 100.0, 0.0);
  CHECK_NEAR(c.decide.telescopes[1].y, -5.0, 0.0);
  CHECK_NEAR(c.decide.telescopes[1].z, 1.0, 0.0);
  CHECK_NEAR(c.delays.at(1), 2.5, 0.0);
  CHECK_NEAR(c.delays.at(2), 0.0, 0.0); // default delay
  CHECK(c.decide.groups.size() == 1);
  const CoincidenceGroup &g = c.decide.groups[0];
  CHECK(g.telescopes == std::vector<std::uint32_t>({1, 2}));
  CHECK(g.multiplicity == 2);
  CHECK_NEAR(g.window, 10.0, 0.0);
  CHECK(g.hard_stereo);
  CHECK_NEAR(g.min_separation, 50.0, 0.0);
  CHECK_NEAR(c.decide.wavefront_speed, 0.3, 0.0);
  CHECK(c.pointing.has_value());
  if (c.pointing) {
    CHECK_NEAR((*c.pointing)[0], 0.3, 0.0);
    CHECK_NEAR((*c.pointing)[1], 3.1, 0.0);
  }
}

// Optional keys absent: the defaults (speed of light, no pointing, 0 ns, false, 0 m).
void test_defaults() {
  const std::string text = R"JSON({
    "schema": "obdeect.camera.array_trigger", "schema_version": "0.1.0",
    "telescopes": [{"telescope": 7, "x": 1.0, "y": 2.0, "z": 3.0}],
    "groups": [{"telescopes": [7], "multiplicity": 1, "window": 1.5}]
  })JSON";
  const ArrayConfig c = parse(text);
  CHECK(!c.pointing.has_value());
  CHECK_NEAR(c.delays.at(7), 0.0, 0.0);
  CHECK(!c.decide.groups[0].hard_stereo);
  CHECK_NEAR(c.decide.groups[0].min_separation, 0.0, 0.0);
  CHECK_NEAR(c.decide.wavefront_speed, 0.299792458, 1e-12);
}

void test_invalid() {
  CHECK(throws_with([&] { (void)parse(with("\"name\": \"test-array\",", "\"extra\": 1,")); },
                    "unknown keys ['extra']"));
  CHECK(
      throws_with([&] { (void)parse(with("\"name\": \"A\",", "\"name\": \"A\", \"colour\": 1,")); },
                  "telescopes[0] has unknown keys ['colour']"));
  CHECK(throws_with(
      [&] { (void)parse(with("\"schema_version\": \"0.1.0\"", "\"schema_version\": \"1.0.0\"")); },
      "unsupported schema_version '1.0.0'"));
  CHECK(throws_with(
      [&] { (void)parse(with("\"schema_version\": \"0.1.0\"", "\"schema_version\": \"0.1.1\"")); },
      "unsupported schema_version '0.1.1'"));
  CHECK(throws_with(
      [&] { (void)parse(with("\"schema_version\": \"0.1.0\"", "\"schema_version\": 0")); },
      "unsupported schema_version '0'"));
  CHECK(throws_with([&] { (void)parse(with("\"obdeect.camera.array_trigger\"", "\"other\"")); },
                    "schema must be 'obdeect.camera.array_trigger'"));
  CHECK(throws_with([&] { (void)parse(with("\"x\": 100.0", "\"x\": \"100\"")); },
                    "telescopes[1]: 'x' must be a number, not '100'"));
  CHECK(throws_with([&] { (void)parse(with("\"telescope\": 2", "\"telescope\": 2.5")); },
                    "'telescope' must be an integer, not 2.5"));
  CHECK(throws_with([&] { (void)parse(with("\"telescope\": 2", "\"telescope\": -2")); },
                    "'telescope' must be an integer from 0 to 4294967295, not -2"));
  CHECK(throws_with([&] { (void)parse(with("\"hard_stereo\": true", "\"hard_stereo\": \"yes\"")); },
                    "'hard_stereo' must be true or false"));
  CHECK(
      throws_with([&] { (void)parse(with("\"window\": 10.0,", "")); }, "groups[0] lacks 'window'"));
  CHECK(throws_with([&] { (void)parse(with("\"pointing_azimuth\": 3.1,", "")); },
                    "pointing_zenith and pointing_azimuth must be given together"));
  CHECK(throws_with(
      [&] {
        (void)parse(R"JSON({"schema": "obdeect.camera.array_trigger", "schema_version": "0.1.0",
                            "telescopes": [], "groups": [{"telescopes": [1], "multiplicity": 1,
                            "window": 1.0}]})JSON");
      },
      "'telescopes' must be a non-empty list"));
  CHECK(throws_with([&] { (void)parse("{\"schema\": "); }, "not valid JSON"));
  CHECK(throws_with([&] { (void)parse("[1, 2]"); }, "must be a JSON object"));
  CHECK(throws_with<std::runtime_error>([&] { (void)load_array_config("/nonexistent/array.json"); },
                                        "cannot open array configuration"));
}

} // namespace

int main() {
  return run_checks([] {
    test_valid();
    test_defaults();
    test_invalid();
  });
}
