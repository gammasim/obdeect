#include "check.hpp"

#include "obdeect/camera/model_json.hpp"

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>

using namespace obdeect::camera;

namespace {

// A labelled synthetic model: two hexagonal pixels, one analog-sum trigger, two gains. Values
// are round numbers, not a real camera.
constexpr std::string_view kValid = R"JSON({
  "schema": "obdeect.camera.model",
  "schema_version": "0.1.0",
  "name": "test-json-2",
  "pixel_shape": "hexagon",
  "pixel_size": 0.05,
  "pixel_rotation": 0.0,
  "pixels": {
    "x": [0.0, 0.05],
    "y": [0.0, 0.0],
    "z": [0.0, 0.0],
    "nx": [0.0, 0.0],
    "ny": [0.0, 0.0],
    "nz": [1.0, 1.0],
    "id": [0, 1],
    "module": [0, 0],
    "enabled": [1, 0],
    "qe_scale": [1.0, 1.0],
    "gain_scale": [1.0, 1.0],
    "nsb_rate": [0.0, 0.0],
    "time_offset": [0.0, 0.0]
  },
  "detection": {
    "quantum_efficiency": {"x": [300.0, 400.0, 600.0], "y": [0.2, 0.3, 0.1]},
    "filter": null,
    "light_guide": null,
    "collection_efficiency": 1.0
  },
  "spe": {"amplitude_pdf": {"x": [0.0, 1.0, 2.0], "y": [0.0, 1.0, 0.0]}, "time_jitter": 0.0},
  "electronics": {
    "sampling_rate": 1.0,
    "n_samples": 40,
    "readout_offset": -10.0,
    "analog_step": 0.25,
    "trace_start": -20.0,
    "trace_length": 120.0,
    "gains": [
      {"pulse_shape": {"x": [0.0, 2.0], "y": [0.0, 1.0]}, "amplitude": 10.0,
       "pedestal": 400.0, "noise": 0.0, "max_signal": 4095.0},
      {"pulse_shape": {"x": [0.0, 2.0], "y": [0.0, 1.0]}, "amplitude": 0.5,
       "pedestal": 400.0, "noise": 0.0, "max_signal": 4095.0}
    ]
  },
  "trigger": {
    "kind": "analog_sum",
    "groups": [{"pixels": [0, 1], "required": [0, 0], "multiplicity": 2}],
    "pulse_shape": {"x": [0.0, 2.0], "y": [0.0, 1.0]},
    "amplitude": 2.0,
    "threshold": 20.0,
    "clipping": 0.0,
    "gate_length": 4.0,
    "hysteresis": 0.0,
    "time_step": 0.25,
    "delay": 0.0
  },
  "provenance": {"model_version": "test", "telescope": "TEST-02", "parameters": {}}
})JSON";

// Replaces the first occurrence of `from` in `text` (the fixture text is fixed, so it exists).
std::string edit(std::string text, std::string_view from, std::string_view to) {
  const auto at = text.find(from);
  if (at == std::string::npos)
    throw std::logic_error("fixture edit: text not found: " + std::string(from));
  text.replace(at, from.size(), to);
  return text;
}

// Reports whether load(text) throws std::invalid_argument with `fragment` in the message.
bool rejects(const std::string &text, std::string_view fragment) {
  return throws_with([&] { (void)load_camera_model_json(text); }, fragment);
}

// The model kValid describes, built by hand.
CameraModel expected_model() {
  CameraModel m;
  m.name = "test-json-2";
  m.pixel_shape = PixelShape::hexagon;
  m.pixel_size = 0.05;
  m.pixel_rotation = 0.0;
  Pixels &p = m.pixels;
  p.x = {0.0, 0.05};
  p.y = {0.0, 0.0};
  p.z = {0.0, 0.0};
  p.nx = {0.0, 0.0};
  p.ny = {0.0, 0.0};
  p.nz = {1.0, 1.0};
  p.id = {0, 1};
  p.module = {0, 0};
  p.enabled = {1, 0};
  p.qe_scale = {1.0, 1.0};
  p.gain_scale = {1.0, 1.0};
  p.nsb_rate = {0.0, 0.0};
  p.time_offset = {0.0, 0.0};
  m.detection.quantum_efficiency = Curve{.x = {300.0, 400.0, 600.0}, .y = {0.2, 0.3, 0.1}};
  m.detection.collection_efficiency = 1.0;
  m.spe.amplitude_pdf = Curve{.x = {0.0, 1.0, 2.0}, .y = {0.0, 1.0, 0.0}};
  m.spe.time_jitter = 0.0;
  Electronics &e = m.electronics;
  e.sampling_rate = 1.0;
  e.n_samples = 40;
  e.readout_offset = -10.0;
  e.analog_step = 0.25;
  e.trace_start = -20.0;
  e.trace_length = 120.0;
  const Curve pulse{.x = {0.0, 2.0}, .y = {0.0, 1.0}};
  e.gains = {GainChannel{.pulse_shape = pulse,
                         .amplitude = 10.0,
                         .pedestal = 400.0,
                         .noise = 0.0,
                         .max_signal = 4095.0},
             GainChannel{.pulse_shape = pulse,
                         .amplitude = 0.5,
                         .pedestal = 400.0,
                         .noise = 0.0,
                         .max_signal = 4095.0}};
  Trigger &t = m.trigger;
  t.kind = TriggerKind::analog_sum;
  TriggerGroup group;
  group.pixels = {0, 1};
  group.required = {0, 0};
  group.multiplicity = 2;
  t.groups = {group};
  t.pulse_shape = pulse;
  t.amplitude = 2.0;
  t.threshold = 20.0;
  t.clipping = 0.0;
  t.gate_length = 4.0;
  t.hysteresis = 0.0;
  t.time_step = 0.25;
  t.delay = 0.0;
  return m;
}

void check_same_model(const CameraModel &a, const CameraModel &b) {
  CHECK(a.name == b.name);
  CHECK(a.pixel_shape == b.pixel_shape);
  CHECK_NEAR(a.pixel_size, b.pixel_size, 0.0);
  CHECK_NEAR(a.pixel_rotation, b.pixel_rotation, 0.0);
  CHECK(a.pixels.x == b.pixels.x);
  CHECK(a.pixels.y == b.pixels.y);
  CHECK(a.pixels.z == b.pixels.z);
  CHECK(a.pixels.nx == b.pixels.nx);
  CHECK(a.pixels.ny == b.pixels.ny);
  CHECK(a.pixels.nz == b.pixels.nz);
  CHECK(a.pixels.id == b.pixels.id);
  CHECK(a.pixels.module == b.pixels.module);
  CHECK(a.pixels.enabled == b.pixels.enabled);
  CHECK(a.pixels.qe_scale == b.pixels.qe_scale);
  CHECK(a.pixels.gain_scale == b.pixels.gain_scale);
  CHECK(a.pixels.nsb_rate == b.pixels.nsb_rate);
  CHECK(a.pixels.time_offset == b.pixels.time_offset);
  CHECK(a.detection.quantum_efficiency.x == b.detection.quantum_efficiency.x);
  CHECK(a.detection.quantum_efficiency.y == b.detection.quantum_efficiency.y);
  CHECK_NEAR(a.detection.collection_efficiency, b.detection.collection_efficiency, 0.0);
  CHECK_NEAR(a.detection.camera_transmission, b.detection.camera_transmission, 0.0);
  CHECK(a.detection.pixel_cells == b.detection.pixel_cells);
  CHECK(a.detection.filter.values.empty() && b.detection.filter.values.empty());
  CHECK(a.detection.light_guide.x.empty() && b.detection.light_guide.x.empty());
  CHECK(a.spe.amplitude_pdf.x == b.spe.amplitude_pdf.x);
  CHECK(a.spe.amplitude_pdf.y == b.spe.amplitude_pdf.y);
  CHECK_NEAR(a.spe.time_jitter, b.spe.time_jitter, 0.0);
  CHECK_NEAR(a.electronics.sampling_rate, b.electronics.sampling_rate, 0.0);
  CHECK(a.electronics.n_samples == b.electronics.n_samples);
  CHECK_NEAR(a.electronics.readout_offset, b.electronics.readout_offset, 0.0);
  CHECK_NEAR(a.electronics.analog_step, b.electronics.analog_step, 0.0);
  CHECK_NEAR(a.electronics.trace_start, b.electronics.trace_start, 0.0);
  CHECK_NEAR(a.electronics.trace_length, b.electronics.trace_length, 0.0);
  CHECK_NEAR(a.electronics.saturation_grouping_window_ns,
             b.electronics.saturation_grouping_window_ns, 0.0);
  CHECK(a.electronics.gains.size() == b.electronics.gains.size());
  for (std::size_t g = 0; g < a.electronics.gains.size() && g < b.electronics.gains.size(); ++g) {
    const GainChannel &x = a.electronics.gains[g];
    const GainChannel &y = b.electronics.gains[g];
    CHECK(x.pulse_shape.x == y.pulse_shape.x);
    CHECK(x.pulse_shape.y == y.pulse_shape.y);
    CHECK_NEAR(x.amplitude, y.amplitude, 0.0);
    CHECK_NEAR(x.pedestal, y.pedestal, 0.0);
    CHECK_NEAR(x.noise, y.noise, 0.0);
    CHECK_NEAR(x.max_signal, y.max_signal, 0.0);
    CHECK_NEAR(x.saturation_grouping_window_ns, y.saturation_grouping_window_ns, 0.0);
  }
  CHECK(a.trigger.kind == b.trigger.kind);
  CHECK(a.trigger.groups.size() == b.trigger.groups.size());
  if (a.trigger.groups.size() == 1 && b.trigger.groups.size() == 1) {
    CHECK(a.trigger.groups[0].pixels == b.trigger.groups[0].pixels);
    CHECK(a.trigger.groups[0].required == b.trigger.groups[0].required);
    CHECK(a.trigger.groups[0].multiplicity == b.trigger.groups[0].multiplicity);
    CHECK(a.trigger.groups[0].presum_from.empty() && b.trigger.groups[0].presum_from.empty());
  }
  CHECK(a.trigger.pulse_shape.y == b.trigger.pulse_shape.y);
  CHECK_NEAR(a.trigger.amplitude, b.trigger.amplitude, 0.0);
  CHECK_NEAR(a.trigger.threshold, b.trigger.threshold, 0.0);
  CHECK_NEAR(a.trigger.clipping, b.trigger.clipping, 0.0);
  CHECK_NEAR(a.trigger.gate_length, b.trigger.gate_length, 0.0);
  CHECK_NEAR(a.trigger.hysteresis, b.trigger.hysteresis, 0.0);
  CHECK_NEAR(a.trigger.time_step, b.trigger.time_step, 0.0);
  CHECK_NEAR(a.trigger.delay, b.trigger.delay, 0.0);
  CHECK(a.trigger.gate_strict == b.trigger.gate_strict);
  CHECK(a.optics.has_value() == b.optics.has_value());
}

} // namespace

int main() {
  return run_checks([] {
    // The valid model loads and equals the hand-built model field by field.
    const CameraModel loaded = load_camera_model_json(kValid);
    check_same_model(loaded, expected_model());
    loaded.validate();
    CHECK(loaded.pixels.size() == 2);
    CHECK(!loaded.optics.has_value());

    // The grouping window is optional and independent of response templates.
    const CameraModel grouped = load_camera_model_json(
        edit(std::string(kValid), "\"trace_length\": 120.0,",
             "\"trace_length\": 120.0, \"saturation_grouping_window_ns\": 1.5,"));
    CHECK_NEAR(grouped.electronics.saturation_grouping_window_ns, 1.5, 0.0);
    CHECK(rejects(edit(std::string(kValid), "\"trace_length\": 120.0,",
                       "\"trace_length\": 120.0, \"saturation_grouping_window_ns\": 0.0,"),
                  "saturation_grouping_window_ns: expected a finite number > 0"));
    CHECK(rejects(edit(std::string(kValid), "\"trace_length\": 120.0,",
                       "\"trace_length\": 120.0, \"saturation_grouping_window_ns\": -1.0,"),
                  "saturation_grouping_window_ns: expected a finite number > 0"));
    CHECK(rejects(edit(std::string(kValid), "\"trace_length\": 120.0,",
                       "\"trace_length\": 120.0, \"saturation_grouping_window_ns\": 1e400,"),
                  "not valid JSON"));
    CameraModel invalid_grouping = loaded;
    invalid_grouping.electronics.saturation_grouping_window_ns = -1.0;
    CHECK(throws_with([&] { invalid_grouping.validate(); }, "saturation_grouping_window_ns"));
    invalid_grouping.electronics.saturation_grouping_window_ns =
        std::numeric_limits<double>::infinity();
    CHECK(throws_with([&] { invalid_grouping.validate(); }, "saturation_grouping_window_ns"));

    // Gain response templates load in order and retain their tabulated shapes.
    const std::string with_templates = edit(
        std::string(kValid), "\"pedestal\": 400.0, \"noise\": 0.0, \"max_signal\": 4095.0}",
        "\"pedestal\": 400.0, \"noise\": 0.0, \"max_signal\": 4095.0, "
        "\"response_templates\": ["
        "{\"intensity\": 1.0, \"pulse_shape\": {\"x\": [0.0, 1.0, 2.0], \"y\": [0.0, 1.0, 0.0]}},"
        "{\"intensity\": 2.0, \"pulse_shape\": {\"x\": [0.0, 1.0, 2.0], \"y\": [0.0, 0.8, "
        "0.0]}}]} ");
    const auto gain_window = [&](const std::string &value) {
      return edit(with_templates, "\"response_templates\":",
                  "\"saturation_grouping_window_ns\": " + value + ", \"response_templates\":");
    };
    const auto per_gain = load_camera_model_json(gain_window("2.27"));
    CHECK_NEAR(per_gain.electronics.gains.front().saturation_grouping_window_ns, 2.27, 0.0);
    CHECK(rejects(gain_window("0"), "saturation_grouping_window_ns: expected a finite number > 0"));
    CHECK(
        rejects(gain_window("-1"), "saturation_grouping_window_ns: expected a finite number > 0"));
    CHECK(rejects(edit(gain_window("2.27"), "\"trace_length\": 120.0,",
                       "\"trace_length\": 120.0, \"saturation_grouping_window_ns\": 1.5,"),
                  "cannot combine shared and gain-specific"));
    const CameraModel templated = load_camera_model_json(with_templates);
    const auto &responses = templated.electronics.gains.front().response_templates;
    CHECK(responses.size() == 2);
    CHECK_NEAR(responses[0].intensity, 1.0, 0.0);
    CHECK(responses[0].pulse_shape.x == std::vector<double>({0.0, 1.0, 2.0}));
    CHECK_NEAR(responses[1].intensity, 2.0, 0.0);
    CHECK_NEAR(responses[1].pulse_shape.y[1], 0.8, 0.0);
    CHECK(rejects(edit(with_templates, "\"intensity\": 2.0", "\"intensity\": 1.0"),
                  "intensity must be finite, positive and strictly increasing"));
    CHECK(rejects(edit(with_templates, "\"intensity\": 1.0", "\"intensity\": 0.0"),
                  "intensity must be finite, positive and strictly increasing"));
    CHECK(rejects(edit(with_templates, "[0.0, 1.0, 2.0], \"y\": [0.0, 0.8, 0.0]",
                       "[0.0, 1.5, 2.0], \"y\": [0.0, 0.8, 0.0]"),
                  "pulse shapes must use the same time grid"));
    CHECK(rejects(edit(with_templates, "[0.0, 1.0, 2.0], \"y\": [0.0, 0.8, 0.0]",
                       "[0.0, 2.0], \"y\": [0.0, 0.8]"),
                  "needs at least three points"));
    CHECK(rejects(edit(with_templates, "[0.0, 0.8, 0.0]", "[0.0, 0.0, 0.0]"),
                  "must have a positive peak"));
    CHECK(rejects(edit(with_templates,
                       ",{\"intensity\": 2.0, \"pulse_shape\": {\"x\": [0.0, 1.0, 2.0], "
                       "\"y\": [0.0, 0.8, 0.0]}}",
                       ""),
                  "expected at least two templates"));
    CHECK(rejects(edit(with_templates, "\"collection_efficiency\": 1.0",
                       "\"collection_efficiency\": 1.0, \"pixel_cells\": 10"),
                  "cannot be combined with detection.pixel_cells"));

    // Optional sections that are null count as absent; optional sections given are read.
    const std::string with_optics =
        edit(std::string(kValid), "\"provenance\"",
             "\"optics\": {\"focal_length\": 16.0, \"effective_focal_length\": 17.0},\n"
             "  \"provenance\"");
    const CameraModel optical = load_camera_model_json(with_optics);
    CHECK(optical.optics.has_value());
    if (optical.optics) {
      CHECK_NEAR(optical.optics->focal_length, 16.0, 0.0);
      CHECK_NEAR(optical.optics->effective_focal_length, 17.0, 0.0);
    }

    // Pixel frame and mirror class (optional): mirror_class is required with pixel_frame "T".
    {
      // A dual-mirror camera in the T frame has its pixel normals along -z.
      const std::string dual_text = edit(
          edit(std::string(kValid), "\"nz\": [1.0, 1.0]", "\"nz\": [-1.0, -1.0]"), "\"provenance\"",
          "\"pixel_frame\": \"T\",\n  \"mirror_class\": 2,\n  \"provenance\"");
      const CameraModel dual = load_camera_model_json(dual_text);
      CHECK(dual.pixel_frame == PixelFrame::T);
      CHECK(dual.mirror_class.has_value() && *dual.mirror_class == 2);
      CHECK(loaded.pixel_frame == PixelFrame::sim_telarray);
      CHECK(!loaded.mirror_class.has_value());
      CHECK(rejects(
          edit(std::string(kValid), "\"provenance\"", "\"pixel_frame\": \"T\",\n  \"provenance\""),
          "pixel_frame \"T\" needs mirror_class"));
      CHECK(rejects(
          edit(std::string(kValid), "\"provenance\"", "\"mirror_class\": 2,\n  \"provenance\""),
          "mirror_class is given with pixel_frame"));
      CHECK(rejects(edit(std::string(kValid), "\"provenance\"",
                         "\"pixel_frame\": \"t\",\n  \"mirror_class\": 2,\n  \"provenance\""),
                    "unknown pixel frame 't'"));
      CHECK(rejects(edit(std::string(kValid), "\"provenance\"",
                         "\"pixel_frame\": \"T\",\n  \"mirror_class\": 3,\n  \"provenance\""),
                    "model.mirror_class: expected 1 or 2, not 3"));
      CHECK(rejects(edit(std::string(kValid), "\"provenance\"",
                         "\"pixel_frame\": \"T\",\n  \"mirror_class\": 2.0,\n  \"provenance\""),
                    "model.mirror_class"));
      // The sign of nz must follow the mirror class: -z for class 2, +z for class 1.
      CHECK(rejects(edit(std::string(kValid), "\"provenance\"",
                         "\"pixel_frame\": \"T\",\n  \"mirror_class\": 2,\n  \"provenance\""),
                    "mirror_class 2 needs nz < 0"));
      CHECK(rejects(edit(dual_text, "\"mirror_class\": 2", "\"mirror_class\": 1"),
                    "mirror_class 1 needs nz > 0"));
      const CameraModel single = load_camera_model_json(
          edit(std::string(kValid), "\"provenance\"",
               "\"pixel_frame\": \"T\",\n  \"mirror_class\": 1,\n  \"provenance\""));
      CHECK(single.mirror_class.has_value() && *single.mirror_class == 1);
    }

    // Key errors, as the Python check reports them.
    CHECK(rejects(edit(std::string(kValid), "\"provenance\"", "\"extra\": 1, \"provenance\""),
                  "model: unknown extra"));
    CHECK(rejects(edit(std::string(kValid), "\"trace_length\": 120.0,", ""),
                  "model.electronics: missing trace_length"));
    CHECK(rejects(edit(std::string(kValid), "\"trigger\": {", "\"trigger2\": {"),
                  "model: missing trigger"));
    CHECK(rejects(edit(std::string(kValid), "\"delay\": 0.0", "\"delay\": 0.0, \"x\": 1"),
                  "model.trigger: unknown x"));
    CHECK(rejects(edit(std::string(kValid), "\"time_offset\": [0.0, 0.0]",
                       "\"time_offset\": [0.0, 0.0], \"nsb\": [1]"),
                  "model.pixels: unknown nsb"));

    // Schema name and version.
    CHECK(rejects(edit(std::string(kValid), "\"obdeect.camera.model\"", "\"other\""),
                  "model: schema must be 'obdeect.camera.model', not 'other'"));
    CHECK(rejects(
        edit(std::string(kValid), "\"schema_version\": \"0.1.0\"", "\"schema_version\": \"1.0.0\""),
        "unsupported schema_version 1.0.0"));
    CHECK(rejects(
        edit(std::string(kValid), "\"schema_version\": \"0.1.0\"", "\"schema_version\": \"0.1.1\""),
        "unsupported schema_version 0.1.1"));
    CHECK(
        rejects(edit(std::string(kValid), "\"schema_version\": \"0.1.0\"", "\"schema_version\": 0"),
                "unsupported schema_version 0"));

    // Wrong types are reported with the key path.
    CHECK(rejects(edit(std::string(kValid), "\"n_samples\": 40", "\"n_samples\": \"40\""),
                  "model.electronics.n_samples: expected an integer"));
    CHECK(rejects(edit(std::string(kValid), "\"n_samples\": 40", "\"n_samples\": 40.5"),
                  "model.electronics.n_samples: expected an integer"));
    CHECK(rejects(edit(std::string(kValid), "\"n_samples\": 40", "\"n_samples\": true"),
                  "model.electronics.n_samples: expected an integer"));
    CHECK(rejects(edit(std::string(kValid), "\"name\": \"test-json-2\"", "\"name\": 3"),
                  "model.name: expected a string"));
    CHECK(rejects(edit(std::string(kValid), "\"time_jitter\": 0.0", "\"time_jitter\": true"),
                  "model.spe.time_jitter: expected a number"));
    CHECK(rejects(
        edit(std::string(kValid), "\"pixel_shape\": \"hexagon\"", "\"pixel_shape\": \"octagon\""),
        "model.pixel_shape: expected one of circle, hexagon, square"));
    CHECK(rejects(edit(std::string(kValid), "\"enabled\": [1, 0]", "\"enabled\": [1, 2]"),
                  "model.pixels.enabled: expected 0 or 1"));

    // Non-finite values: JSON has no NaN or Infinity, and 1e400 overflows the parser.
    CHECK(rejects(edit(std::string(kValid), "\"time_jitter\": 0.0", "\"time_jitter\": 1e400"),
                  "not valid JSON"));
    CHECK(rejects(edit(std::string(kValid), "\"time_jitter\": 0.0", "\"time_jitter\": NaN"),
                  "not valid JSON"));

    // Syntax errors are rejected too.
    CHECK(rejects(std::string(kValid) + " x", "not valid JSON"));
    CHECK(rejects("[1, 2]", "model: expected an object"));

    // Integer fields take integer literals only, as in Python: 40.0 is a float there.
    CHECK(rejects(edit(std::string(kValid), "\"n_samples\": 40", "\"n_samples\": 40.0"),
                  "model.electronics.n_samples: expected an integer"));
    CHECK(rejects(edit(std::string(kValid), "\"n_samples\": 40", "\"n_samples\": 4e1"),
                  "model.electronics.n_samples: expected an integer"));
    CHECK(rejects(edit(std::string(kValid), "\"id\": [0, 1]", "\"id\": [0.0, 1]"),
                  "model.pixels.id: expected an integer"));

    // Canonical text: layout and key order do not change it; a changed value does; a float 1.0
    // is not the integer 1 (Python's json.dumps(sort_keys=True) differs too).
    const std::string canonical = json_model::canonical_text(json::Parser::parse(kValid));
    const std::string reformatted =
        edit(std::string(kValid), "\"pixel_size\": 0.05,", "\"pixel_size\":0.05,");
    const std::string reordered =
        edit(std::string(kValid), "\"pixel_size\": 0.05,\n  \"pixel_rotation\": 0.0,",
             "\"pixel_rotation\": 0.0,\n  \"pixel_size\": 0.05,");
    CHECK(json_model::canonical_text(json::Parser::parse(reformatted)) == canonical);
    CHECK(json_model::canonical_text(json::Parser::parse(reordered)) == canonical);
    CHECK(json_model::canonical_text(json::Parser::parse(edit(
              std::string(kValid), "\"pixel_size\": 0.05", "\"pixel_size\": 0.5"))) != canonical);
    CHECK(json_model::canonical_text(
              json::Parser::parse(edit(std::string(kValid), "\"collection_efficiency\": 1.0",
                                       "\"collection_efficiency\": 1"))) !=
          json_model::canonical_text(json::Parser::parse(kValid)));

    // Files: the same loader; a missing file is an error.
    const std::filesystem::path dir =
        std::filesystem::temp_directory_path() / "obdeect_test_model_json";
    std::filesystem::create_directories(dir);
    const std::filesystem::path good = dir / "valid.json";
    {
      std::ofstream out(good);
      out << kValid;
    }
    check_same_model(load_camera_model_file(good), expected_model());
    const CameraModelFile document = load_camera_model_document(good);
    check_same_model(document.model, expected_model());
    CHECK(document.canonical == canonical);
    const std::filesystem::path bad = dir / "bad.json";
    {
      std::ofstream out(bad);
      out << edit(std::string(kValid), "\"n_samples\": 40", "\"n_samples\": 40,");
    }
    CHECK(throws_with([&] { (void)load_camera_model_file(bad); }, "bad.json: not valid JSON"));
    CHECK(throws_with<std::runtime_error>(
        [&] { (void)load_camera_model_file(dir / "missing.json"); }, "cannot open"));
    std::error_code ignored;
    std::filesystem::remove_all(dir, ignored);
  });
}
